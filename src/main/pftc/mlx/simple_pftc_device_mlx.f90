!@descr: the polar calculator's device on the GPU through mlx-fortran: owns the resident references, counts on the pass's budget and traffic
! Made by the calculator's factory and held behind the port. It knows arrays and labels, never the calculator.
! One thread calls it, outside every parallel region.
module simple_pftc_device_mlx
use, intrinsic :: iso_fortran_env, only: int64, real64
use omp_lib,                       only: omp_get_wtime
use mlxf,                          only: mlx_set_default_device, mlx_default_device, mlx_set_cache_limit, mlx_active_memory, &
    &mlx_last_error, MLX_DEVICES
use simple_pftc_device,            only: pftc_device, pftc_tile
use simple_gpu_budget,             only: gpu_budget
use simple_gpu_traffic,            only: gpu_traffic, GPU_SENT_REFS, GPU_START_DEVICE, GPU_START_REFS
use simple_pftc_refs_mlx,          only: pftc_refs_mlx, REFS_TILE
use simple_pftc_rows_mlx,          only: pftc_rows_mlx, ROWS_TILE
use simple_pftc_tile_mlx,          only: pftc_tile_mlx
implicit none

public :: pftc_device_mlx
private

type, extends(pftc_device) :: pftc_device_mlx
    private
    type(pftc_refs_mlx), pointer :: refs            => null() !< the references on the device (tiles point at them)
    type(pftc_rows_mlx), pointer :: rows            => null() !< the dense rows' engine, made with the references' sizes
    type(gpu_budget),    pointer :: budget          => null() !< the pass's: this part's share of the device
    type(gpu_traffic),   pointer :: traffic         => null() !< the pass's: what crosses is counted there
    integer                      :: previous_device = -1      !< MLX's default device before this one took the GPU
    logical                      :: exists          = .false.
  contains
    procedure :: new
    procedure :: load_refs
    procedure :: tile_capacity
    procedure :: open_tile
    procedure :: describe
    procedure :: kill
    procedure, private :: hold
    procedure, private :: note_active
end type pftc_device_mlx

contains

    !> takes the GPU as MLX's default device for this process; status 0, or the library's message
    subroutine new( self, budget, traffic, status, message )
        class(pftc_device_mlx),        intent(inout) :: self
        type(gpu_budget), target,      intent(inout) :: budget
        type(gpu_traffic), target,     intent(inout) :: traffic
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        real(real64) :: t0
        call self%kill
        t0 = omp_get_wtime()
        message = ''
        self%budget  => budget
        self%traffic => traffic
        allocate(self%refs, self%rows)
        self%previous_device = mlx_default_device()
        call mlx_set_default_device(MLX_DEVICES%gpu, status=status)
        call traffic%called(2)
        if( status /= 0 )then
            message = 'the GPU cannot be selected: '//mlx_last_error()
            self%previous_device = -1
            call self%kill
            return
        endif
        self%exists = .true.
        ! the cache's cap with nothing resident, and MLX's active memory before the device's first upload
        call self%hold(0_int64)
        call self%note_active
        call traffic%add_startup(GPU_START_DEVICE, omp_get_wtime() - t0)
    end subroutine new

    !> nbytes more are resident (negative: released): the budget counts them, and MLX's cache is capped at what
    !! the budget leaves it
    subroutine hold( self, nbytes )
        class(pftc_device_mlx), intent(inout) :: self
        integer(int64),         intent(in)    :: nbytes
        call self%budget%hold_resident(nbytes)
        call mlx_set_cache_limit(self%budget%cache_bytes())
        call self%traffic%called(1)
    end subroutine hold

    !> MLX's active memory now, into the pass's traffic: when the device is made, after a load and after its release
    subroutine note_active( self )
        class(pftc_device_mlx), intent(inout) :: self
        call self%traffic%note_memory(-1_int64, mlx_active_memory())
        call self%traffic%called(1)
    end subroutine note_active

    subroutine load_refs( self, pftsz, nk, nrefs, ref_terms, status, message )
        class(pftc_device_mlx),        intent(inout) :: self
        integer,                       intent(in)    :: pftsz, nk, nrefs
        complex,                       intent(in)    :: ref_terms(2*nk,pftsz+1,nrefs,2)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        real(real64) :: t0
        integer      :: ncalls
        if( .not. self%exists )then
            status  = 1
            message = 'the device was not made'
            return
        endif
        t0 = omp_get_wtime()
        ! what was resident is released before the new tiles are counted
        call self%hold(-self%refs%nbytes())
        call self%refs%new(pftsz, nk, nrefs, ref_terms, self%budget%largest_buffer(), status, message, ncalls)
        call self%traffic%called(ncalls)
        if( status /= 0 ) return
        call self%hold(self%refs%nbytes())
        call self%traffic%add_sent(GPU_SENT_REFS, self%refs%nbytes())
        call self%traffic%add_startup(GPU_START_REFS, omp_get_wtime() - t0)
        ! the engine's kernel is shaped by the references' bins: a refusal of it is a refusal of the load
        t0 = omp_get_wtime()
        call self%rows%new(pftsz, REFS_TILE, status, message, ncalls)
        call self%traffic%called(ncalls)
        call self%traffic%add_startup(GPU_START_DEVICE, omp_get_wtime() - t0)
        if( status /= 0 )then
            call self%hold(-self%refs%nbytes())
            call self%refs%kill
            return
        endif
        call self%note_active
    end subroutine load_refs

    !> the particles of one half a tile holds: what the budget's tile leaves beside one engine tile in evaluation,
    !! over a particle's bytes on the device (its packed terms, its variates and its three results a reference),
    !! in whole engine tiles
    integer function tile_capacity( self )
        class(pftc_device_mlx), intent(in) :: self
        integer, parameter :: MAX_ENGINE_TILES = 64
        integer(int64) :: per_ptcl, room
        tile_capacity = ROWS_TILE
        if( .not. self%refs%is_loaded() ) return
        per_ptcl = 16_int64 * int(self%refs%get_nk(), int64) * int(self%refs%get_pftsz() + 1, int64) +&
            &16_int64 * int(self%refs%get_ntiles(), int64) * int(REFS_TILE, int64) + 8_int64
        room = self%budget%tile_bytes() - self%rows%transient_bytes(self%refs%get_nk())
        tile_capacity = ROWS_TILE * int(min(int(MAX_ENGINE_TILES, int64), max(1_int64, room / (per_ptcl * int(ROWS_TILE, int64)))))
    end function tile_capacity

    subroutine open_tile( self, l_even, tile )
        class(pftc_device_mlx),        intent(inout) :: self
        logical,                       intent(in)    :: l_even
        class(pftc_tile), allocatable, intent(out)   :: tile
        allocate(pftc_tile_mlx :: tile)
        select type( t => tile )
            type is( pftc_tile_mlx )
                call t%new(self%refs, self%rows, self%traffic, l_even)
        end select
    end subroutine open_tile

    function describe( self ) result( line )
        class(pftc_device_mlx), intent(in) :: self
        character(len=:), allocatable :: line
        character(len=128) :: buf
        if( .not. self%exists )then
            line = 'MLX device, not made'
        else if( .not. self%refs%is_loaded() )then
            line = 'MLX device, no references loaded'
        else
            write(buf,'(I0,A,I0,A,F0.3,A)') self%refs%get_nrefs(), ' references a half in ', self%refs%get_ntiles(),&
                &' tile(s), ', real(self%refs%nbytes(), real64) / 1024._real64**3, ' GiB resident'
            line = 'MLX device, '//trim(buf)
        endif
    end function describe

    subroutine kill( self )
        class(pftc_device_mlx), intent(inout) :: self
        integer :: st
        if( associated(self%refs) )then
            if( self%exists ) call self%hold(-self%refs%nbytes())
            call self%refs%kill
            deallocate(self%refs)
        endif
        if( associated(self%rows) )then
            call self%rows%kill
            deallocate(self%rows)
        endif
        ! what MLX still holds once the device's own is released
        if( self%exists ) call self%note_active
        if( self%previous_device >= 0 )then
            call mlx_set_default_device(self%previous_device, status=st)
            if( associated(self%traffic) ) call self%traffic%called(1)
        endif
        self%previous_device = -1
        self%budget  => null()
        self%traffic => null()
        self%exists  = .false.
    end subroutine kill

end module simple_pftc_device_mlx
