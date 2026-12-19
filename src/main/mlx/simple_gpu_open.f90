!@descr: a step's GPU route opened in one place: the key's route, the look at the node, the budget of its share of the GPU
! Every step with a GPU route opens it here, in this order: the route from the key mlx and the build; where the key
! asks, one look at the node's GPU, its calls and seconds counted on the step's traffic; on the GPU route, the budget
! of the device shared by the parts that run at once (gpu_share_count). A distributed master decides here, once, the
! route its parts receive (parts_mlx_key): a part never looks for itself under auto.
module simple_gpu_open
use, intrinsic :: iso_fortran_env, only: int64, real64
use simple_defs,                   only: logfhandle
use simple_error,                  only: simple_exception
use simple_compute_route,          only: compute_route, gpu_route_built
use simple_gpu_budget,             only: gpu_budget
use simple_gpu_device,             only: gpu_device
use simple_gpu_traffic,            only: gpu_traffic, GPU_START_LOOK
use simple_timer,                  only: timer_int_kind, tic, toc
implicit none

public :: open_gpu_route, parts_mlx_key
private
#include "simple_local_flags.inc"

contains

    ! The route of a step under key (no, yes or auto) and, where the key asks, one look at the node's GPU:
    ! needs_kernels, the step's GPU form is custom kernels. On the GPU route, budget is the share of a device that
    ! nshare parts use at once, MLX's cache capped at cache_cap where it is not negative. no_form: the step has no
    ! GPU form here (what it is): the CPU route under any key, without a look. kernel_cache: the look's line for the
    ! kernels' cache, empty without a look. A route the key requires and cannot have is left refused: the caller stops
    subroutine open_gpu_route( key, needs_kernels, nshare, route, budget, traffic, cache_cap, no_form, kernel_cache )
        character(len=*),                        intent(in)    :: key
        logical,                                 intent(in)    :: needs_kernels
        integer,                                 intent(in)    :: nshare
        type(compute_route),                     intent(inout) :: route
        type(gpu_budget),                        intent(inout) :: budget
        type(gpu_traffic),                       intent(inout) :: traffic
        integer(int64),   optional,              intent(in)    :: cache_cap
        character(len=*), optional,              intent(in)    :: no_form
        character(len=:), allocatable, optional, intent(out)   :: kernel_cache
        type(gpu_device)        :: gpu
        integer(timer_int_kind) :: t_look
        call budget%kill
        if( present(kernel_cache) ) kernel_cache = ''
        call route%new(trim(key), gpu_route_built())
        if( .not. route%needs_look() ) return
        if( present(no_form) )then
            call route%no_gpu_form(no_form)
            return
        endif
        t_look = tic()
        call gpu%new
        call traffic%called_by_look(gpu%library_calls())
        call route%look(gpu%is_usable(), gpu%has_kernels(), needs_kernels, gpu%why_not())
        call traffic%add_startup(GPU_START_LOOK, real(toc(t_look), real64))
        if( present(kernel_cache) ) kernel_cache = gpu%kernel_cache_line()
        if( route%on_gpu() )then
            call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), nshare, gpu%shares_host_memory())
            if( present(cache_cap) )then
                if( cache_cap >= 0_int64 ) call budget%cap_cache(cache_cap)
            endif
        endif
        call gpu%kill
    end subroutine open_gpu_route

    ! The key a distributed master hands every part, decided once for the run: no and yes as given; auto by the plan
    ! where there is one (planned_gpu: its lanes are on the GPU), otherwise by one look of the master's own at the
    ! node for the steps the parts run on the card (custom kernels). A part that receives yes and cannot take the
    ! GPU route stops, and the run with it
    function parts_mlx_key( key, planned_gpu ) result( parts_key )
        character(len=*),  intent(in) :: key
        logical, optional, intent(in) :: planned_gpu
        character(len=:), allocatable :: parts_key
        type(compute_route) :: route
        type(gpu_budget)    :: budget
        type(gpu_traffic)   :: traffic
        character(len=:), allocatable :: why
        select case( trim(key) )
            case( 'no', 'yes' )
                parts_key = trim(key)
                why       = 'mlx='//parts_key
            case( 'auto' )
                if( present(planned_gpu) )then
                    parts_key = merge('yes', 'no ', planned_gpu)
                    why       = 'mlx=auto: the plan''s lanes are on the '//merge('GPU', 'CPU', planned_gpu)
                else
                    call traffic%new
                    call open_gpu_route(key, .true., 1, route, budget, traffic)
                    parts_key = merge('yes', 'no ', route%on_gpu())
                    why       = 'the master''s look: '//route%describe()
                    call route%kill
                    call budget%kill
                    call traffic%kill
                endif
            case DEFAULT
                THROW_HARD('mlx must be no, yes or auto; parts_mlx_key')
        end select
        parts_key = trim(parts_key)
        write(logfhandle,'(A)') '>>> PARTS COMPUTE ROUTE mlx='//parts_key//' ('//why//')'
    end function parts_mlx_key

end module simple_gpu_open
