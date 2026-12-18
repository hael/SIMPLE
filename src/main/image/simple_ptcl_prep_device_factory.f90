!@descr: makes the particle preparation's device behind its port; the one file of the preparation that knows the build option
module simple_ptcl_prep_device_factory
use simple_ptcl_prep_device, only: ptcl_prep_device
use simple_gpu_budget,       only: gpu_budget
use simple_gpu_traffic,      only: gpu_traffic
#ifdef USE_MLX
use simple_ptcl_prep_device_mlx, only: ptcl_prep_device_mlx
#endif
implicit none

public :: make_ptcl_prep_device
private

contains

    ! The preparation's device on the GPU, within budget's share and counting on traffic, which both outlive it.
    ! status 0: device is allocated; otherwise it is not and message says why (a build without MLX, or the
    ! library's refusal)
    subroutine make_ptcl_prep_device( budget, traffic, device, status, message )
        type(gpu_budget),        target,      intent(inout) :: budget
        type(gpu_traffic),       target,      intent(inout) :: traffic
        class(ptcl_prep_device), allocatable, intent(out)   :: device
        integer,                              intent(out)   :: status
        character(len=:),        allocatable, intent(out)   :: message
#ifdef USE_MLX
        type(ptcl_prep_device_mlx), allocatable :: made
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
    end subroutine make_ptcl_prep_device

end module simple_ptcl_prep_device_factory
