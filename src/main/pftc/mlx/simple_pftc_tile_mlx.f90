!@descr: one tile of the polar calculator on the GPU: its particles' terms and the rows scored against the resident references
! Made by the device's open_tile. A submit packs the particles' terms on the host in whole engine tiles (the
! last one padded with zero particles), uploads them and evaluates every engine tile against every reference tile
! that holds a reference asked for, one product at a time, which is what the tile's capacity counted
! (pftc_device_mlx's tile_capacity); a collect copies each pair's drawn distance, drawn rotation and row minimum out. A pair's value depends on its place in
! its engine tile only. A submit resets MLX's peak memory and the collect records it in the pass's traffic, so
! that the pass's peak is the largest of any one tile.
module simple_pftc_tile_mlx
use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
use mlxf,                          only: mlx_array, mlx_from, mlx_to, mlx_slice, mlx_eval, mlx_peak_memory, mlx_active_memory, &
    &mlx_reset_peak_memory, mlx_last_error, reshape
use simple_defs_pftc,              only: REF_EVEN, REF_ODD
use simple_error,                  only: simple_exception
use simple_pftc_device,            only: pftc_tile
use simple_gpu_traffic,            only: gpu_traffic, GPU_SENT_PTCLS, GPU_SENT_VARIATES, GPU_FETCHED_DENSE
use simple_pftc_refs_mlx,          only: pftc_refs_mlx, REFS_TILE
use simple_pftc_rows_mlx,          only: pftc_rows_mlx, ROWS_TILE
implicit none

public :: pftc_tile_mlx
private
#include "simple_local_flags.inc"

type, extends(pftc_tile) :: pftc_tile_mlx
    private
    type(pftc_refs_mlx), pointer     :: refs    => null() !< the device's resident references
    type(pftc_rows_mlx), pointer     :: rows    => null() !< the device's engine of the dense rows
    type(gpu_traffic),   pointer     :: traffic => null() !< the pass's counters
    type(mlx_array),     allocatable :: dists(:,:), irots(:,:), dmins(:,:) !< the results of each reference tile by engine tile (REFS_TILE, ROWS_TILE)
    integer,             allocatable :: irefs(:)          !< the references asked for
    logical,             allocatable :: needed(:)         !< the reference tiles that hold one of them: the others are not scored
    integer                          :: ihalf  = 1
    integer                          :: nptcls = 0
    integer                          :: rpad   = 0, bpad = 0
  contains
    procedure :: new
    procedure :: scores_against
    procedure :: submit_rows
    procedure :: collect_rows
    procedure :: kill
    procedure, private :: release_results
    procedure, private :: assign_tile
    generic            :: assignment(=) => assign_tile
end type pftc_tile_mlx

contains

    subroutine new( self, refs, rows, traffic, l_even )
        class(pftc_tile_mlx),         intent(inout) :: self
        type(pftc_refs_mlx), pointer, intent(in)    :: refs
        type(pftc_rows_mlx), pointer, intent(in)    :: rows
        type(gpu_traffic), pointer,   intent(in)    :: traffic
        logical,                      intent(in)    :: l_even
        call self%kill
        self%refs    => refs
        self%rows    => rows
        self%traffic => traffic
        self%ihalf   = merge(REF_EVEN, REF_ODD, l_even)
    end subroutine new

    !> whether the tile was opened against these resident references
    logical function scores_against( self, refs )
        class(pftc_tile_mlx),         intent(in) :: self
        type(pftc_refs_mlx), pointer, intent(in) :: refs
        scores_against = associated(self%refs, refs)
    end function scores_against

    subroutine submit_rows( self, nptcls, iptcls, nrefs, irefs, pftsz, nk, ptcl_terms, norms, temps, variates )
        class(pftc_tile_mlx), intent(inout) :: self
        integer,              intent(in)    :: nptcls, nrefs, pftsz, nk
        integer,              intent(in)    :: iptcls(nptcls), irefs(nrefs)
        complex,              intent(in)    :: ptcl_terms(2*nk,pftsz+1,nptcls)
        double precision,     intent(in)    :: norms(nptcls)
        real,                 intent(in)    :: temps(nptcls), variates(nrefs,nptcls)
        real(real32), allocatable :: packed(:,:,:,:), iw(:,:), tm(:,:), u(:,:)
        type(mlx_array) :: pall, iwall, tmall, uall, section, pt, iwj, tmj, uj, g
        character(len=:), allocatable :: failure
        integer :: n1, nk2, ntl, nbt, j, t, b, bb, p, ir, r0, b0, st, ncalls
        if( .not. associated(self%refs) ) THROW_HARD('the tile was not opened; pftc_tile_mlx%submit_rows')
        if( pftsz /= self%refs%get_pftsz() .or. nk /= self%refs%get_nk() ) THROW_HARD('the particles'' terms do not match the references on the device; pftc_tile_mlx%submit_rows')
        if( maxval(irefs) > self%refs%get_nrefs() ) THROW_HARD('a reference the device does not hold; pftc_tile_mlx%submit_rows')
        n1   = pftsz + 1
        nk2  = 2 * nk
        ntl  = self%refs%get_ntiles()
        nbt  = (nptcls + ROWS_TILE - 1) / ROWS_TILE
        self%nptcls = nptcls
        self%rpad   = ntl * REFS_TILE
        self%bpad   = nbt * ROWS_TILE
        self%irefs  = irefs
        allocate(self%needed(ntl))
        self%needed = .false.
        do ir = 1, nrefs
            self%needed((irefs(ir) - 1) / REFS_TILE + 1) = .true.
        end do
        ! each engine tile's particles as the real (4nk, pftsz+1, ROWS_TILE) of their real and imaginary parts, so
        ! that one real product with a reference tile gives both parts of every sum; padded particles score zero
        allocate(packed(2*nk2,n1,ROWS_TILE,nbt), iw(ROWS_TILE,nbt), tm(ROWS_TILE,nbt), u(self%rpad,self%bpad))
        packed = 0._real32
        iw     = 0._real32
        tm     = 0._real32
        u      = 0._real32
        !$omp parallel do default(shared) private(b,j,bb,p,ir) proc_bind(close) schedule(static)
        do b = 1, nptcls
            j  = (b - 1) / ROWS_TILE + 1
            bb = b - (j - 1) * ROWS_TILE
            do p = 1, n1
                packed(1:nk2,p,bb,j)       = real(ptcl_terms(:,p,b))
                packed(nk2+1:2*nk2,p,bb,j) = aimag(ptcl_terms(:,p,b))
            end do
            ! the transform on the device is normalised by the rotations: the host's normalisation times them
            iw(bb,j) = real(real(2*pftsz, real64) / norms(b), real32)
            tm(bb,j) = max(0._real32, temps(b))
            do ir = 1, nrefs
                u(irefs(ir),b) = variates(ir,b)
            end do
        end do
        !$omp end parallel do
        ! MLX's peak from here to the collect is this tile's
        call mlx_reset_peak_memory()
        pall  = mlx_from(packed)
        iwall = mlx_from(iw)
        tmall = mlx_from(tm)
        uall  = mlx_from(u)
        ncalls = 5
        call self%traffic%add_sent(GPU_SENT_PTCLS, 4_int64 * (size(packed, kind=int64) + size(iw, kind=int64) + size(tm, kind=int64)))
        call self%traffic%add_sent(GPU_SENT_VARIATES, 4_int64 * size(u, kind=int64))
        deallocate(packed, iw, tm, u)
        allocate(self%dists(ntl,nbt), self%irots(ntl,nbt), self%dmins(ntl,nbt))
        do j = 1, nbt
            b0 = (j - 1) * ROWS_TILE + 1
            section = mlx_slice(pall, 4, j, j)
            pt      = reshape(section, [1, 2*nk2, n1, ROWS_TILE])
            call section%kill()
            section = mlx_slice(iwall, 2, j, j)
            iwj     = reshape(section, [1, 1, ROWS_TILE])
            call section%kill()
            section = mlx_slice(tmall, 2, j, j)
            tmj     = reshape(section, [1, 1, ROWS_TILE])
            call section%kill()
            do t = 1, ntl
                if( .not. self%needed(t) ) cycle
                r0 = (t - 1) * REFS_TILE + 1
                g  = self%refs%tile(self%ihalf, t)
                uj = mlx_slice(uall, [r0, b0], [r0 + REFS_TILE - 1, b0 + ROWS_TILE - 1])
                call self%rows%score(pt, g, iwj, tmj, uj, self%dists(t,j), self%irots(t,j), self%dmins(t,j), st)
                ! one product in evaluation at a time: what the tile's capacity counted
                if( st == 0 ) call mlx_eval([self%dists(t,j), self%irots(t,j), self%dmins(t,j)], status=st)
                if( st /= 0 )then
                    ! the route is taken: a tile that fails after the load's trial stops the pass, with the library's reason
                    failure = 'the dense rows failed on a submitted tile: '//mlx_last_error()
                    THROW_HARD(failure)
                endif
                call g%kill()
                call uj%kill()
                ncalls = ncalls + 8
            end do
            call pt%kill()
            call iwj%kill()
            call tmj%kill()
        end do
        call pall%kill()
        call iwall%kill()
        call tmall%kill()
        call uall%kill()
        call self%traffic%called(ncalls)
    end subroutine submit_rows

    subroutine collect_rows( self, nrefs, nptcls, dists, irots, dmins )
        class(pftc_tile_mlx), intent(inout) :: self
        integer,              intent(in)    :: nrefs, nptcls
        real,                 intent(out)   :: dists(nrefs,nptcls), dmins(nrefs,nptcls)
        integer,              intent(out)   :: irots(nrefs,nptcls)
        real(real32),   allocatable :: d(:,:), m(:,:), dp(:,:), mp(:,:)
        integer(int32), allocatable :: i(:,:), ip(:,:)
        integer :: b, ir, t, j, r0, b0, nfetched
        if( nptcls /= self%nptcls .or. nrefs /= size(self%irefs) ) THROW_HARD('not the rows that were submitted; pftc_tile_mlx%collect_rows')
        allocate(d(self%rpad,self%bpad), m(self%rpad,self%bpad), i(self%rpad,self%bpad))
        allocate(dp(REFS_TILE,ROWS_TILE), mp(REFS_TILE,ROWS_TILE), ip(REFS_TILE,ROWS_TILE))
        nfetched = count(self%needed) * size(self%dists, 2)
        do j = 1, size(self%dists, 2)
            b0 = (j - 1) * ROWS_TILE
            do t = 1, size(self%dists, 1)
                ! a reference tile that was not scored holds none of the references gathered below
                if( .not. self%needed(t) ) cycle
                r0 = (t - 1) * REFS_TILE
                call mlx_to(dp, self%dists(t,j))
                call mlx_to(ip, self%irots(t,j))
                call mlx_to(mp, self%dmins(t,j))
                d(r0+1:r0+REFS_TILE,b0+1:b0+ROWS_TILE) = dp
                i(r0+1:r0+REFS_TILE,b0+1:b0+ROWS_TILE) = ip
                m(r0+1:r0+REFS_TILE,b0+1:b0+ROWS_TILE) = mp
            end do
        end do
        call self%traffic%called(3 * nfetched)
        call self%traffic%add_fetched(GPU_FETCHED_DENSE, 12_int64 * int(nfetched, int64) * int(REFS_TILE, int64) * int(ROWS_TILE, int64))
        ! the tile's peak (the pass keeps the largest) and what MLX holds with the tile's results still on the device
        call self%traffic%note_memory(mlx_peak_memory(), mlx_active_memory())
        call self%traffic%called(2)
        deallocate(dp, mp, ip)
        do b = 1, nptcls
            do ir = 1, nrefs
                dists(ir,b) = d(self%irefs(ir),b)
                irots(ir,b) = i(self%irefs(ir),b)
                dmins(ir,b) = m(self%irefs(ir),b)
            end do
        end do
        deallocate(d, m, i)
        call self%release_results
    end subroutine collect_rows

    !> A tile is the device's state of one submit and is never copied: the defined assignment the library's binding
    !! contract asks of a type with allocatable handle components refuses (the port's state of the tile, its
    !! generation and step, could not be copied with it)
    subroutine assign_tile( lhs, rhs )
        class(pftc_tile_mlx), intent(inout) :: lhs
        class(pftc_tile_mlx), intent(in)    :: rhs
        THROW_HARD('a tile is not copied; pftc_tile_mlx')
    end subroutine assign_tile

    !> the results' arrays on the device
    subroutine release_results( self )
        class(pftc_tile_mlx), intent(inout) :: self
        integer :: t, j
        if( .not. allocated(self%dists) ) return
        do j = 1, size(self%dists, 2)
            do t = 1, size(self%dists, 1)
                call self%dists(t,j)%kill()
                call self%irots(t,j)%kill()
                call self%dmins(t,j)%kill()
            end do
        end do
        deallocate(self%dists, self%irots, self%dmins)
    end subroutine release_results

    subroutine kill( self )
        class(pftc_tile_mlx), intent(inout) :: self
        call self%release_results
        if( allocated(self%irefs)  ) deallocate(self%irefs)
        if( allocated(self%needed) ) deallocate(self%needed)
        self%refs    => null()
        self%rows    => null()
        self%traffic => null()
        self%nptcls  = 0
        self%rpad    = 0
        self%bpad    = 0
    end subroutine kill

end module simple_pftc_tile_mlx
