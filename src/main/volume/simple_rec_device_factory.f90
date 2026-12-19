!@descr: constructs the reconstruction master's device behind the PCG port within the route and budget opened for it
module simple_rec_device_factory
use, intrinsic :: iso_fortran_env, only: int64
use simple_defs,                   only: logfhandle
use simple_defs_volume,            only: REC_COMPLEX_BYTES
use simple_compute_route,          only: compute_route
use simple_gpu_traffic,            only: gpu_traffic
use simple_gpu_budget,             only: gpu_budget
use simple_rec_device,             only: rec_device, rec_device_peak_bytes, rec_device_resident_bytes, rec_device_cache_bytes
#ifdef USE_MLX
use simple_rec_device_mlx, only: rec_device_mlx
#endif
implicit none
private
public :: make_rec_device, plan_rec_fft

contains

    ! The device of a padded lattice of padded voxels a side, on a GPU route opened for the master (open_gpu_route)
    ! within its budget, counting on traffic, which must outlive it. A padded set that the budget does not hold, or a
    ! device the library refuses, falls back (a refusal under mlx=yes): device is then not allocated
    subroutine make_rec_device( route, budget, padded, traffic, device )
        type(compute_route),            intent(inout) :: route
        type(gpu_budget),               intent(inout) :: budget
        integer,                        intent(in)    :: padded
        type(gpu_traffic), target,      intent(inout) :: traffic
        class(rec_device), allocatable, intent(out)   :: device
#ifdef USE_MLX
        type(rec_device_mlx), allocatable :: made
        character(len=:),     allocatable :: message
        integer(int64) :: cache
        integer        :: status
#endif
        if( .not. route%on_gpu() ) return
#ifdef USE_MLX
        call plan_rec_fft(padded, budget, route, cache)
        if( .not. route%on_gpu() ) return
        allocate(made)
        call made%new(padded, cache, traffic, status, message)
        if( status == 0 )then
            call move_alloc(made, device)
            write(logfhandle,'(A,I0,A,I0)') '>>> PCG GPU padded FFT side=', padded, ' cache bytes=', cache
        else
            call made%kill()
            call route%fall_back(message)
        endif
#else
        call route%fall_back('built without MLX')
#endif
    end subroutine make_rec_device

    ! A single half on the budget: the device's live allowance within the share, its resident vectors held, and the
    ! cap of the cache it keeps; the route falls back where the padded set does not fit
    subroutine plan_rec_fft( padded, budget, route, cache )
        integer,             intent(in)    :: padded
        type(gpu_budget),    intent(inout) :: budget
        type(compute_route), intent(inout) :: route
        integer(int64),      intent(out)   :: cache
        integer(int64) :: m, peak
        m     = padded
        cache = 0
        if( m < 1 )then
            call route%fall_back('invalid padded FFT size')
            return
        endif
        if( m > huge(peak) / m / m / rec_device_cache_bytes(1) )then
            call route%fall_back('padded FFT working set exceeds the byte counter')
            return
        endif
        peak = rec_device_peak_bytes(padded)
        if( budget%largest_buffer() > 0 .and. REC_COMPLEX_BYTES * m**3 > budget%largest_buffer() )then
            call route%fall_back('padded FFT exceeds the maximum GPU buffer size')
        else if( budget%device_memory() > 0 .and. peak > budget%share_bytes() )then
            call route%fall_back('padded reconstruction exceeds the GPU memory budget')
        else
            call budget%hold_resident(rec_device_resident_bytes(padded))
            cache = min(rec_device_cache_bytes(padded), budget%cache_bytes())
            if( budget%device_memory() > 0 ) cache = min(cache, budget%share_bytes() - peak)
        endif
    end subroutine plan_rec_fft

end module simple_rec_device_factory
