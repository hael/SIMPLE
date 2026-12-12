!@descr: makes the batch projector's device behind its port; the one file of this folder that knows the build option
module simple_projector_device_factory
use, intrinsic :: iso_fortran_env, only: int64
use simple_projector_device,       only: projector_device
use simple_gpu_traffic,            only: gpu_traffic
#ifdef USE_MLX
use simple_projector_device_mlx, only: projector_device_mlx
#endif
implicit none

public :: make_projector_device
private

contains

    !> The projector's device on the GPU for the interpolation window of half-width winsz and oversampling alpha,
    !! a tile of directions taking at most tile_bytes there and a volume at most largest_buffer (negative: unknown);
    !! it counts on traffic, which must outlive it. status 0: device is allocated; otherwise it is not and message
    !! says why (a build without MLX, a window without a device form, or the library's refusal)
    subroutine make_projector_device( winsz, alpha, tile_bytes, largest_buffer, traffic, device, status, message )
        real,                                 intent(in)    :: winsz, alpha
        integer(int64),                       intent(in)    :: tile_bytes, largest_buffer
        type(gpu_traffic),       target,      intent(inout) :: traffic
        class(projector_device), allocatable, intent(out)   :: device
        integer,                              intent(out)   :: status
        character(len=:),        allocatable, intent(out)   :: message
#ifdef USE_MLX
        type(projector_device_mlx), allocatable :: made
        allocate(made)
        call made%new(winsz, alpha, tile_bytes, largest_buffer, traffic, status, message)
        if( status == 0 )then
            call move_alloc(made, device)
        else
            call made%kill
            deallocate(made)
        endif
#else
        status  = 1
        message = 'built without MLX'
#endif
    end subroutine make_projector_device

end module simple_projector_device_factory
