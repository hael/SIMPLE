!@descr: the polar calculator's references on the GPU: both halves' memoised terms as resident packed tiles
! A tile holds the conjugated terms of REFS_TILE references as the real block [[Re G, Im G], [-Im G, Re G]], so
! that a tile's complex sums over the shells with a block of particles are one real product; (4nk, 2 rt,
! pftsz+1, tiles) a half, the last tile's missing columns zero. Packed on the host, so that MLX's cache holds
! no intermediate of the packing.
module simple_pftc_refs_mlx
use, intrinsic :: iso_fortran_env, only: int64, real32
use mlxf,                          only: mlx_array, mlx_from_checked, mlx_eval, mlx_last_error, mlx_slice, reshape
use simple_defs_pftc,              only: N_REF_PARITIES
implicit none

public :: pftc_refs_mlx, REFS_TILE
private

integer, parameter :: REFS_TILE = 250 !< references a tile

type :: pftc_refs_mlx
    private
    type(mlx_array) :: tiles(N_REF_PARITIES)
    integer         :: pftsz  = 0
    integer         :: nk     = 0
    integer         :: nrefs  = 0
    integer         :: ntiles = 0
    logical         :: loaded = .false.
  contains
    procedure :: new
    procedure :: is_loaded
    procedure :: nbytes
    procedure :: get_nrefs
    procedure :: get_ntiles
    procedure :: get_pftsz
    procedure :: get_nk
    procedure :: tile
    procedure :: half
    procedure :: kill
end type pftc_refs_mlx

contains

    !> Uploads the terms (2nk, pftsz+1, nrefs, 2) as tiles and evaluates them. largest is the device's largest
    !! buffer in bytes (-1: unknown). status 0: resident; otherwise nothing is held and message says why. ncalls
    !! counts the calls made into the library
    subroutine new( self, pftsz, nk, nrefs, ref_terms, largest, status, message, ncalls )
        class(pftc_refs_mlx),          intent(inout) :: self
        integer,                       intent(in)    :: pftsz, nk, nrefs
        complex(real32),               intent(in)    :: ref_terms(2*nk,pftsz+1,nrefs,N_REF_PARITIES)
        integer(int64),                intent(in)    :: largest
        integer,                       intent(out)   :: status, ncalls
        character(len=:), allocatable, intent(out)   :: message
        real(real32),    allocatable :: rtiles(:,:,:,:)
        complex(real32), allocatable :: g(:)
        integer(int64) :: tile_bytes
        integer        :: n1, nk2, ntiles, ih, t, c, r, p, ierr
        call self%kill
        status  = 1
        ncalls  = 0
        message = ''
        if( pftsz < 1 .or. nk < 1 .or. nrefs < 1 )then
            message = 'the references have no size'
            return
        endif
        n1     = pftsz + 1
        nk2    = 2 * nk
        ntiles = (nrefs + REFS_TILE - 1) / REFS_TILE
        tile_bytes = 4_int64 * int(2*nk2, int64) * int(2*REFS_TILE, int64) * int(n1, int64) * int(ntiles, int64)
        if( largest > 0 .and. tile_bytes > largest )then
            message = 'the reference tiles of a half exceed the device''s largest buffer'
            return
        endif
        allocate(rtiles(2*nk2,2*REFS_TILE,n1,ntiles), g(nk2), stat=ierr)
        if( ierr /= 0 )then
            message = 'the host staging of the reference tiles could not be allocated'
            return
        endif
        do ih = 1, N_REF_PARITIES
            do t = 1, ntiles
                do p = 1, n1
                    do c = 1, REFS_TILE
                        r = (t - 1) * REFS_TILE + c
                        if( r <= nrefs )then
                            g = conjg(ref_terms(:,p,r,ih))
                        else
                            g = cmplx(0._real32, 0._real32, real32)
                        endif
                        rtiles(1:nk2,c,p,t)                 = real(g)
                        rtiles(1:nk2,REFS_TILE+c,p,t)       = aimag(g)
                        rtiles(nk2+1:2*nk2,c,p,t)           = -aimag(g)
                        rtiles(nk2+1:2*nk2,REFS_TILE+c,p,t) = real(g)
                    end do
                end do
            end do
            ! the one step that allocates on the device at once: a refusal is a status here
            call mlx_from_checked(rtiles, self%tiles(ih), ierr)
            ncalls = ncalls + 1
            if( ierr /= 0 )then
                message = 'the reference tiles could not be uploaded: '//mlx_last_error()
                call self%kill
                return
            endif
        end do
        deallocate(rtiles, g)
        call mlx_eval(self%tiles, status=ierr)
        ncalls = ncalls + 1
        if( ierr /= 0 )then
            message = 'the reference tiles could not be evaluated: '//mlx_last_error()
            call self%kill
            return
        endif
        self%pftsz  = pftsz
        self%nk     = nk
        self%nrefs  = nrefs
        self%ntiles = ntiles
        self%loaded = .true.
        status      = 0
    end subroutine new

    logical function is_loaded( self )
        class(pftc_refs_mlx), intent(in) :: self
        is_loaded = self%loaded
    end function is_loaded

    !> the bytes both halves' tiles hold on the device
    integer(int64) function nbytes( self )
        class(pftc_refs_mlx), intent(in) :: self
        nbytes = 0_int64
        if( self%loaded ) nbytes = int(N_REF_PARITIES, int64) * 4_int64 * int(4*self%nk, int64) * int(2*REFS_TILE, int64) *&
            &int(self%pftsz+1, int64) * int(self%ntiles, int64)
    end function nbytes

    integer function get_nrefs( self )
        class(pftc_refs_mlx), intent(in) :: self
        get_nrefs = self%nrefs
    end function get_nrefs

    integer function get_ntiles( self )
        class(pftc_refs_mlx), intent(in) :: self
        get_ntiles = self%ntiles
    end function get_ntiles

    integer function get_pftsz( self )
        class(pftc_refs_mlx), intent(in) :: self
        get_pftsz = self%pftsz
    end function get_pftsz

    integer function get_nk( self )
        class(pftc_refs_mlx), intent(in) :: self
        get_nk = self%nk
    end function get_nk

    !> tile t of half ih (1: even), (4nk, 2 rt, pftsz+1): a view of the resident tiles
    function tile( self, ih, t ) result( g )
        class(pftc_refs_mlx), intent(in) :: self
        integer,              intent(in) :: ih, t
        type(mlx_array) :: g, section
        section = mlx_slice(self%tiles(ih), 4, t, t)
        g       = reshape(section, [4*self%nk, 2*REFS_TILE, self%pftsz+1])
        call section%kill()
    end function tile

    !> every tile of half ih (1: even), (4nk, 2 rt, pftsz+1, tiles): the resident array
    function half( self, ih ) result( g )
        class(pftc_refs_mlx), intent(in) :: self
        integer,              intent(in) :: ih
        type(mlx_array) :: g
        g = self%tiles(ih)
    end function half

    subroutine kill( self )
        class(pftc_refs_mlx), intent(inout) :: self
        integer :: ih
        do ih = 1, N_REF_PARITIES
            call self%tiles(ih)%kill()
        end do
        self%pftsz  = 0
        self%nk     = 0
        self%nrefs  = 0
        self%ntiles = 0
        self%loaded = .false.
    end subroutine kill

end module simple_pftc_refs_mlx
