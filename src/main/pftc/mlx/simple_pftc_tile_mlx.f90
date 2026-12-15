!@descr: one tile of the polar calculator on the GPU: its particles' terms and the rows scored against the resident references
! Made by the device's open_tile. A submit packs the particles' terms on the host in whole engine tiles (the
! last one padded with zero particles), uploads them and evaluates every engine tile against every reference tile
! that holds a reference asked for, one product at a time, which is what the tile's capacity counted
! (pftc_device_mlx's tile_capacity); a collect copies each pair's drawn distance, drawn rotation and row minimum out. A pair's value depends on its place in
! its engine tile only. The joint in-plane screen's submit cuts the candidate pairs into chunks of one map that fit the budget's tile
! and evaluates them one at a time; its collect copies each pair's mode and width out. A submit resets MLX's peak
! memory and its collect records it in the pass's traffic, so that the pass's peak is the largest of any one step.
module simple_pftc_tile_mlx
use, intrinsic :: iso_fortran_env,     only: int32, int64, real32, real64
use omp_lib,                           only: omp_get_wtime
use mlxf,                              only: mlx_array, mlx_from, mlx_to, mlx_slice, mlx_eval, mlx_peak_memory, mlx_active_memory, &
    &mlx_cache_memory, mlx_reset_peak_memory, mlx_last_error, mlx_synchronize, reshape
use simple_defs_pftc,                  only: REF_EVEN, REF_ODD
use simple_error,                      only: simple_exception
use simple_pftc_device,                only: pftc_tile
use simple_gpu_traffic,                only: gpu_traffic, GPU_SENT_REFS, GPU_SENT_PTCLS, GPU_SENT_PAIRS, GPU_SENT_VARIATES, GPU_FETCHED_DENSE,&
    &GPU_FETCHED_JOINT_INPL_SCREEN
use simple_pftc_refs_mlx,              only: pftc_refs_mlx, REFS_TILE
use simple_pftc_rows_mlx,              only: pftc_rows_mlx, ROWS_TILE
use simple_pftc_joint_inpl_screen_mlx, only: pftc_joint_inpl_screen_mlx
implicit none

public :: pftc_tile_mlx
private
#include "simple_local_flags.inc"

type, extends(pftc_tile) :: pftc_tile_mlx
    private
    type(pftc_refs_mlx),              pointer     :: refs              => null()            !< the device's resident references
    type(pftc_rows_mlx),              pointer     :: rows              => null()            !< the device's engine of the dense rows
    type(pftc_joint_inpl_screen_mlx), pointer     :: joint_inpl_screen => null()            !< and of the joint in-plane screen
    type(gpu_traffic),                pointer     :: traffic           => null()            !< the pass's counters
    type(mlx_array),                  allocatable :: dists(:,:), irots(:,:), dmins(:,:)     !< the results of each reference tile by engine tile (REFS_TILE, ROWS_TILE)
    integer,                          allocatable :: irefs(:)                               !< the references asked for
    logical,                          allocatable :: needed(:)                              !< the reference tiles that hold one of them: the others are not scored
    type(mlx_array),                  allocatable :: smode(:), sirot(:), sloss(:), ssdev(:) !< the joint in-plane screen's results by chunk
    integer,                          allocatable :: sorder(:)                              !< the screened pairs by chunk: each chunk's pairs of one map in turn
    integer,                          allocatable :: sfirst(:), snp(:), smap(:)             !< a chunk's first place in sorder, its pairs and its map
    real(real32),                     allocatable :: sxys(:,:,:,:)                          !< each map's copy shifts in the reference's frame at every rotation
    integer(int64)                                :: room   = 0_int64                       !< the budget's tile: a joint in-plane screen chunk is cut to it
    integer                                       :: ihalf  = 1
    integer                                       :: nptcls = 0
    integer                                       :: npairs = -1                            !< the screened pairs (-1: none submitted)
    integer                                       :: rpad   = 0, bpad = 0
  contains
    procedure :: new
    procedure :: scores_against
    procedure :: submit_rows
    procedure :: collect_rows
    procedure :: submit_joint_inpl_screen
    procedure :: collect_joint_inpl_screen
    procedure :: kill
    procedure, private :: release_results
    procedure, private :: release_joint_inpl_screen
    procedure, private :: assign_tile
    generic            :: assignment(=) => assign_tile
end type pftc_tile_mlx

contains

    !> a tile of one half against the device's references and engines; room is the budget's tile in bytes
    subroutine new( self, refs, rows, joint_inpl_screen, traffic, l_even, room )
        class(pftc_tile_mlx),                      intent(inout) :: self
        type(pftc_refs_mlx),              pointer, intent(in)    :: refs
        type(pftc_rows_mlx),              pointer, intent(in)    :: rows
        type(pftc_joint_inpl_screen_mlx), pointer, intent(in)    :: joint_inpl_screen
        type(gpu_traffic),                pointer, intent(in)    :: traffic
        logical,                                   intent(in)    :: l_even
        integer(int64),                            intent(in)    :: room
        call self%kill
        self%refs    => refs
        self%rows    => rows
        self%joint_inpl_screen  => joint_inpl_screen
        self%traffic => traffic
        self%ihalf   = merge(REF_EVEN, REF_ODD, l_even)
        self%room    = room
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
        integer      :: n1, nk2, ntl, nbt, j, t, b, bb, p, ir, r0, b0, st, ncalls
        real(real64) :: t_wait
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
                t_wait = omp_get_wtime()
                if( st == 0 ) call mlx_eval([self%dists(t,j), self%irots(t,j), self%dmins(t,j)], status=st)
                if( st /= 0 )then
                    ! the route is taken: a tile that fails after the load's trial stops the pass, with the library's reason
                    failure = 'the dense rows failed on a submitted tile: '//mlx_last_error()
                    THROW_HARD(failure)
                endif
                call g%kill()
                call uj%kill()
                ! the device has released the product before the next is made, however busy the host's cores are
                call mlx_synchronize()
                call self%traffic%add_wait(omp_get_wtime() - t_wait)
                ncalls = ncalls + 9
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
        ! the tile's peak (the pass keeps the largest), what MLX holds with the tile's results still on the device and
        ! its cache of freed buffers
        call self%traffic%note_memory(mlx_peak_memory(), mlx_active_memory(), cache=mlx_cache_memory())
        call self%traffic%called(3)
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

    !> the largest count not above n with at most four leading bits: chunk sizes that recur from tile to tile
    pure integer function recurring_count( n )
        integer, intent(in) :: n
        integer :: step
        step = 1
        do while( n / step >= 16 )
            step = 2 * step
        end do
        recurring_count = (n / step) * step
    end function recurring_count

    !> The candidate pairs, a map at a time, in chunks that fit the budget's tile beside what the tile holds for all
    !! of them: its particles' shared rows and transforms, the half's weights and each map's shift phases and measures,
    !! uploaded once. A chunk uploads each pair's labels and parameters; its copies are made, summed, transformed and
    !! reduced on the device, and the chunk is evaluated before the next one is made, which is what chunk_bytes counted
    subroutine submit_joint_inpl_screen( self, nptcls, iptcls, imaps, rnorms, temps, centres, npairs, pair_ptcl, irefs, nkb, pftsz, shared,&
        &ptcl_ctf, weights, nsh_max, nmaps, nshs, phases, geo, nrots, xys )
        class(pftc_tile_mlx), intent(inout) :: self
        integer,              intent(in)    :: nptcls, npairs, nkb, pftsz, nsh_max, nmaps, nrots
        integer,              intent(in)    :: iptcls(nptcls), imaps(nptcls), pair_ptcl(npairs), irefs(npairs)
        integer,              intent(in)    :: nshs(nmaps)
        real,                 intent(in)    :: rnorms(nptcls), weights(nkb), geo(5,nsh_max,nmaps), xys(2,nrots,nsh_max,nmaps)
        real,                 intent(in)    :: centres(2,nptcls)
        double precision,     intent(in)    :: temps(3,nptcls)
        complex,              intent(in)    :: shared(nkb,pftsz+1,nptcls), ptcl_ctf(pftsz,nkb,nptcls)
        complex,              intent(in)    :: phases(pftsz,nkb,nsh_max,nmaps)
        real(real32),    allocatable :: sh(:,:,:,:), tp(:,:,:,:), shp(:,:,:,:), pw(:), pt(:), pp(:), ph(:), pc(:,:)
        integer(int32),  allocatable :: gb(:), gq0(:), gnp(:), pref(:)
        integer,         allocatable :: firstc(:), mapc(:), npc(:)
        type(mlx_array), allocatable :: ashp(:), agm(:)
        type(mlx_array) :: g, ash, atp, awb, agb, agq0, agnp, apref, apw, apt, app, aph, apc
        character(len=:), allocatable :: failure
        integer(int64) :: room, base, per
        integer        :: imap, q, j, nc, c, np, npf, nsh, b, bprev, m, p, k, st, ncalls, jfirst, ng, nsh_tile
        real(real64)   :: t_wait
        if( .not. associated(self%refs) ) THROW_HARD('the tile was not opened; pftc_tile_mlx%submit_joint_inpl_screen')
        if( pftsz /= self%refs%get_pftsz() ) THROW_HARD('the particles do not match the references on the device; pftc_tile_mlx%submit_joint_inpl_screen')
        if( nkb > self%refs%get_nk() .or. nkb < 1 ) THROW_HARD('the particles'' band is not the references''; pftc_tile_mlx%submit_joint_inpl_screen')
        if( nrots /= 2 * pftsz ) THROW_HARD('the rotations are not the references''; pftc_tile_mlx%submit_joint_inpl_screen')
        if( npairs > 0 )then
            if( minval(irefs) < 1 .or. maxval(irefs) > self%refs%get_nrefs() ) THROW_HARD('a reference the device does not hold; pftc_tile_mlx%submit_joint_inpl_screen')
        endif
        call self%release_joint_inpl_screen
        self%npairs = npairs
        self%sxys   = xys
        ! what the tile holds on the device for all its chunks leaves the rest of the budget's tile to a chunk
        nsh_tile = 0
        do imap = 1, nmaps
            if( any(imaps == imap) ) nsh_tile = nsh_tile + nshs(imap)
        end do
        room = self%room - self%joint_inpl_screen%tile_bytes(nptcls, nsh_tile, nkb)
        ! the pairs a map at a time, in submitted order, cut into chunks of one count of pairs a map (the last takes
        ! the rest): the library reuses a buffer only for an array of the same size and allocates any other afresh
        allocate(self%sorder(npairs), firstc(npairs+nmaps), mapc(npairs+nmaps), npc(npairs+nmaps))
        j  = 0
        nc = 0
        do imap = 1, nmaps
            jfirst = j + 1
            do q = 1, npairs
                if( imaps(pair_ptcl(q)) == imap )then
                    j = j + 1
                    self%sorder(j) = q
                endif
            end do
            if( j < jfirst ) cycle
            nsh  = nshs(imap)
            ! the most pairs of one particle that fit, then the largest recurring count whose chunks all fit
            base = self%joint_inpl_screen%chunk_bytes(1, nsh, 1, nsh, nkb) + 16_int64 * int(jfirst-1, int64)
            per  = self%joint_inpl_screen%chunk_bytes(2, nsh, 1, nsh, nkb) - self%joint_inpl_screen%chunk_bytes(1, nsh, 1, nsh, nkb)
            npf  = 1
            if( room > base ) npf = int(min(int(j-jfirst+1, int64), 1_int64 + (room - base) / per))
            npf  = recurring_count(npf)
            do while( .not. chunks_fit(npf) )
                if( npf == 1 ) THROW_HARD('one pair of the joint in-plane screen does not fit the budget''s tile; pftc_tile_mlx%submit_joint_inpl_screen')
                npf = recurring_count(npf - 1)
            end do
            do q = jfirst, j, npf
                nc         = nc + 1
                firstc(nc) = q
                mapc(nc)   = imap
                npc(nc)    = min(npf, j - q + 1)
            end do
        end do
        if( j /= npairs ) THROW_HARD('a pair of a particle on no map of the tile; pftc_tile_mlx%submit_joint_inpl_screen')
        self%sfirst = firstc(1:nc)
        self%snp    = npc(1:nc)
        self%smap   = mapc(1:nc)
        allocate(self%smode(nc), self%sirot(nc), self%sloss(nc), self%ssdev(nc))
        ! MLX's peak from here to the collect is the joint in-plane screen's
        call mlx_reset_peak_memory()
        g      = self%refs%half(self%ihalf)
        ncalls = 2
        ! the tile's particles once: the rows their copies share and their transforms, as float32 pairs
        allocate(sh(2,nkb,nptcls,pftsz+1), tp(2,nkb,pftsz,nptcls))
        !$omp parallel do default(shared) private(b,p,k) proc_bind(close) schedule(static)
        do b = 1, nptcls
            do p = 1, pftsz + 1
                do k = 1, nkb
                    sh(1,k,b,p) = real(shared(k,p,b), real32)
                    sh(2,k,b,p) = aimag(shared(k,p,b))
                end do
            end do
            do p = 1, pftsz
                do k = 1, nkb
                    tp(1,k,p,b) = real(ptcl_ctf(p,k,b), real32)
                    tp(2,k,p,b) = aimag(ptcl_ctf(p,k,b))
                end do
            end do
        end do
        !$omp end parallel do
        ash = mlx_from(sh)
        atp = mlx_from(tp)
        awb = mlx_from(real(weights, real32))
        call self%traffic%add_sent(GPU_SENT_PTCLS, 4_int64 * (size(sh, kind=int64) + size(tp, kind=int64) + int(nkb, int64)))
        deallocate(sh, tp)
        ncalls = ncalls + 3
        ! each map the tile's particles take once: its copies' shift phases and measures
        allocate(ashp(nmaps), agm(nmaps))
        do imap = 1, nmaps
            if( .not. any(imaps == imap) ) cycle
            nsh = nshs(imap)
            allocate(shp(2,nkb,pftsz,nsh))
            !$omp parallel do default(shared) private(m,p,k) proc_bind(close) schedule(static)
            do m = 1, nsh
                do p = 1, pftsz
                    do k = 1, nkb
                        shp(1,k,p,m) = real(phases(p,k,m,imap), real32)
                        shp(2,k,p,m) = aimag(phases(p,k,m,imap))
                    end do
                end do
            end do
            !$omp end parallel do
            ashp(imap) = mlx_from(shp)
            agm(imap)  = mlx_from(geo(:,1:nsh,imap))
            call self%traffic%add_sent(GPU_SENT_REFS, 4_int64 * size(shp, kind=int64))
            call self%traffic%add_sent(GPU_SENT_PAIRS, 20_int64 * int(nsh, int64))
            deallocate(shp)
            ncalls = ncalls + 2
        end do
        do c = 1, nc
            imap = self%smap(c)
            nsh  = nshs(imap)
            np   = self%snp(c)
            ! the chunk's pairs grouped by particle
            ng    = 0
            bprev = 0
            do q = self%sfirst(c), self%sfirst(c) + np - 1
                b = pair_ptcl(self%sorder(q))
                if( b /= bprev ) ng = ng + 1
                bprev = b
            end do
            allocate(gb(ng), gq0(ng), gnp(ng), pref(np), pw(np), pt(np), pp(np), ph(np), pc(2,np))
            ng    = 0
            bprev = 0
            do j = 1, np
                q = self%sorder(self%sfirst(c) + j - 1)
                b = pair_ptcl(q)
                if( b /= bprev )then
                    ng      = ng + 1
                    gb(ng)  = int(b - 1, int32)
                    gq0(ng) = int(j - 1, int32)
                    gnp(ng) = 0_int32
                endif
                bprev   = b
                gnp(ng) = gnp(ng) + 1_int32
                pref(j) = int(irefs(q) - 1, int32)
                ! the transform on the device is normalised by the rotations: the host's normalisation times them
                pw(j)   = rnorms(b) * real(nrots, real32)
                pt(j)   = real(temps(1,b), real32)
                pp(j)   = real(temps(2,b), real32)
                ph(j)   = real(temps(3,b), real32)
                pc(:,j) = real(centres(:,b), real32)
            end do
            agb   = mlx_from(gb)
            agq0  = mlx_from(gq0)
            agnp  = mlx_from(gnp)
            apref = mlx_from(pref)
            apw   = mlx_from(pw)
            apt   = mlx_from(pt)
            app   = mlx_from(pp)
            aph   = mlx_from(ph)
            apc   = mlx_from(pc)
            call self%traffic%add_sent(GPU_SENT_PAIRS, 28_int64 * int(np, int64) + 12_int64 * int(ng, int64))
            call self%joint_inpl_screen%joint_inpl_screen(np, nsh, ng, int(maxval(gnp)), ash, atp, ashp(imap), awb, agb, agq0, agnp, apref, g,&
                &apw, apt, app, aph, apc, agm(imap), self%smode(c), self%sirot(c), self%sloss(c), self%ssdev(c), st)
            deallocate(gb, gq0, gnp, pref, pw, pt, pp, ph, pc)
            ! one chunk in evaluation at a time: what chunk_bytes counted
            t_wait = omp_get_wtime()
            if( st == 0 ) call mlx_eval([self%smode(c), self%sirot(c), self%sloss(c), self%ssdev(c)], status=st)
            if( st /= 0 )then
                ! the route is taken: a joint in-plane screen that fails after the load's trial stops the pass, with the library's reason
                failure = 'the joint in-plane screen failed on a submitted tile: '//mlx_last_error()
                THROW_HARD(failure)
            endif
            call agb%kill()
            call agq0%kill()
            call agnp%kill()
            call apref%kill()
            call apw%kill()
            call apt%kill()
            call app%kill()
            call aph%kill()
            call apc%kill()
            ! the device has released the chunk before the next is made, however busy the host's cores are: the
            ! releases lag behind the evaluation when every core is taken, and two chunks would be alive at once
            call mlx_synchronize()
            call self%traffic%add_wait(omp_get_wtime() - t_wait)
            ncalls = ncalls + 43
        end do
        do imap = 1, nmaps
            call ashp(imap)%kill()
            call agm(imap)%kill()
        end do
        deallocate(ashp, agm)
        call ash%kill()
        call atp%kill()
        call awb%kill()
        call g%kill()
        call self%traffic%called(ncalls)
        deallocate(firstc, mapc, npc)

    contains

        !> whether the map's pairs jfirst to j, cut into chunks of n, each fit the room beside the results before it
        logical function chunks_fit( n )
            integer, intent(in) :: n
            integer :: q0, q1, qq, ngc, bp
            chunks_fit = .true.
            do q0 = jfirst, j, n
                q1  = min(q0 + n - 1, j)
                ngc = 0
                bp  = 0
                do qq = q0, q1
                    if( pair_ptcl(self%sorder(qq)) /= bp ) ngc = ngc + 1
                    bp = pair_ptcl(self%sorder(qq))
                end do
                if( self%joint_inpl_screen%chunk_bytes(q1-q0+1, nsh, ngc, ngc*nsh, nkb) + 16_int64 * int(q1-1, int64) > room )then
                    chunks_fit = .false.
                    return
                endif
            end do
        end function chunks_fit

    end subroutine submit_joint_inpl_screen

    subroutine collect_joint_inpl_screen( self, npairs, irots, xys, losses, sdevs )
        class(pftc_tile_mlx), intent(inout) :: self
        integer,              intent(in)    :: npairs
        integer,              intent(out)   :: irots(npairs)
        real,                 intent(out)   :: xys(2,npairs), losses(npairs), sdevs(npairs)
        integer(int32), allocatable :: mo(:), ir(:)
        real(real32),   allocatable :: lo(:), sd(:)
        integer :: c, j, q, np
        if( npairs /= self%npairs ) THROW_HARD('not the pairs that were screened; pftc_tile_mlx%collect_joint_inpl_screen')
        do c = 1, size(self%snp)
            np = self%snp(c)
            allocate(mo(np), ir(np), lo(np), sd(np))
            call mlx_to(mo, self%smode(c))
            call mlx_to(ir, self%sirot(c))
            call mlx_to(lo, self%sloss(c))
            call mlx_to(sd, self%ssdev(c))
            do j = 1, np
                q = self%sorder(self%sfirst(c) + j - 1)
                irots(q)  = 0
                xys(:,q)  = 0.
                losses(q) = lo(j)
                sdevs(q)  = sd(j)
                ! a pair without a finite loss comes back without a rotation
                if( mo(j) < 1 .or. ir(j) < 1 ) cycle
                irots(q) = ir(j)
                xys(:,q) = self%sxys(:,ir(j),mo(j),self%smap(c))
            end do
            call self%traffic%add_fetched(GPU_FETCHED_JOINT_INPL_SCREEN, 16_int64 * int(np, int64))
            deallocate(mo, ir, lo, sd)
        end do
        call self%traffic%called(4 * size(self%snp))
        ! the joint in-plane screen's peak (the pass keeps the largest), what MLX holds with its results still on the
        ! device and its cache of freed buffers
        call self%traffic%note_memory(mlx_peak_memory(), mlx_active_memory(), cache=mlx_cache_memory())
        call self%traffic%called(3)
        call self%release_joint_inpl_screen
    end subroutine collect_joint_inpl_screen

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

    !> the joint in-plane screen's results on the device and its bookkeeping
    subroutine release_joint_inpl_screen( self )
        class(pftc_tile_mlx), intent(inout) :: self
        integer :: c
        if( allocated(self%smode) )then
            do c = 1, size(self%smode)
                call self%smode(c)%kill()
                call self%sirot(c)%kill()
                call self%sloss(c)%kill()
                call self%ssdev(c)%kill()
            end do
            deallocate(self%smode, self%sirot, self%sloss, self%ssdev)
        endif
        if( allocated(self%sorder) ) deallocate(self%sorder)
        if( allocated(self%sfirst) ) deallocate(self%sfirst, self%snp, self%smap)
        if( allocated(self%sxys)   ) deallocate(self%sxys)
        self%npairs = -1
    end subroutine release_joint_inpl_screen

    subroutine kill( self )
        class(pftc_tile_mlx), intent(inout) :: self
        call self%release_results
        call self%release_joint_inpl_screen
        if( allocated(self%irefs)  ) deallocate(self%irefs)
        if( allocated(self%needed) ) deallocate(self%needed)
        self%refs    => null()
        self%rows    => null()
        self%joint_inpl_screen  => null()
        self%traffic => null()
        self%room    = 0_int64
        self%nptcls  = 0
        self%rpad    = 0
        self%bpad    = 0
    end subroutine kill

end module simple_pftc_tile_mlx
