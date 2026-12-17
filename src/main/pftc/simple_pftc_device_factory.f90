!@descr: makes the polar calculator's matching device behind its port; the one file of this folder that knows the build option
module simple_pftc_device_factory
use simple_pftc_device, only: pftc_match_device
use simple_gpu_budget,  only: gpu_budget
use simple_gpu_traffic, only: gpu_traffic
#ifdef USE_MLX
use simple_pftc_match_device_mlx, only: pftc_match_device_mlx
#endif
implicit none

public :: make_pftc_match_device
private

contains

    ! The calculator's matching device on the GPU, counting on the pass's budget and traffic, which must outlive it.
    ! status 0: device is allocated; otherwise it is not and message says why (a build without MLX, or the
    ! library's refusal)
    subroutine make_pftc_match_device( budget, traffic, device, status, message )
        type(gpu_budget),         target,      intent(inout) :: budget
        type(gpu_traffic),        target,      intent(inout) :: traffic
        class(pftc_match_device), allocatable, intent(out)   :: device
        integer,                               intent(out)   :: status
        character(len=:),         allocatable, intent(out)   :: message
#ifdef USE_MLX
        type(pftc_match_device_mlx), allocatable :: made
        allocate(made)
        call made%new(budget, traffic, status, message)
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
    end subroutine make_pftc_match_device

end module simple_pftc_device_factory
