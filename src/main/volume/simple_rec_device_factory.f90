!@descr: selects the reconstruction master's compute route and constructs its device behind the PCG port
module simple_rec_device_factory
use, intrinsic :: iso_fortran_env, only: int64
use simple_defs,                   only: OSMPL_PAD_FAC, logfhandle
use simple_defs_volume,            only: REC_COMPLEX_BYTES, REC_REAL_BYTES, REC_FFT_PEAK_BYTES, REC_CACHE_SETS, &
    &REC_NATIVE_VECTORS, REC_PACKED_DIAGONALS
use simple_compute_route,          only: compute_route, gpu_route_built
use simple_gpu_device,             only: gpu_device
use simple_gpu_traffic,            only: gpu_traffic
use simple_gpu_budget,             only: gpu_budget
use simple_rec_device,             only: rec_device
#ifdef USE_MLX
use simple_rec_device_mlx, only: rec_device_mlx
#endif
implicit none
private
public :: make_rec_device, plan_rec_fft

contains

    subroutine make_rec_device(key, padded, device, route, traffic)
        character(len=*),               intent(in)    :: key
        integer,                        intent(in)    :: padded
        class(rec_device), allocatable, intent(out)   :: device
        type(compute_route),            intent(out)   :: route
        type(gpu_traffic), target,      intent(inout) :: traffic
        type(gpu_device) :: gpu
#ifdef USE_MLX
        type(rec_device_mlx), allocatable :: made
        integer(int64) :: cache
        integer        :: status
        character(len=:), allocatable :: message
#endif
        call route%new(key, gpu_route_built())
        if( .not. route%needs_look() ) return
        call gpu%new()
        call traffic%called_by_look(gpu%library_calls())
        call route%look(gpu%is_usable(), gpu%has_kernels(), .false., gpu%why_not())
#ifdef USE_MLX
        if( route%on_gpu() )then
            call plan_rec_fft(padded, gpu%memory_bytes(), gpu%largest_buffer_bytes(), gpu%shares_host_memory(), route, cache)
            if( route%on_gpu() )then
                allocate(made)
                call made%new(padded, cache, traffic, status, message)
                if( status == 0 )then
                    call move_alloc(made, device)
                    write(logfhandle,'(A,I0,A,I0)') '>>> PCG GPU padded FFT side=', padded, ' cache bytes=', cache
                else
                    call made%kill()
                    call route%fall_back(message)
                endif
            endif
        endif
#else
        call route%fall_back('built without MLX')
#endif
        call gpu%kill()
    end subroutine

    ! Budget a single half. The live allowance includes resident vectors, FFT scratch and transient graphs.
    subroutine plan_rec_fft(padded, device_bytes, buffer_bytes, shares_host, route, cache)
        integer,             intent(in)    :: padded
        integer(int64),      intent(in)    :: device_bytes, buffer_bytes
        logical,             intent(in)    :: shares_host
        type(compute_route), intent(inout) :: route
        integer(int64),      intent(out)   :: cache
        type(gpu_budget) :: budget
        integer(int64)   :: m, voxels, peak, resident
        m = padded
        cache = 0
        if( m < 1 )then
            call route%fall_back('invalid padded FFT size')
            return
        endif
        if( m > huge(peak) / m / m / REC_FFT_PEAK_BYTES / REC_CACHE_SETS )then
            call route%fall_back('padded FFT working set exceeds the byte counter')
            return
        endif
        voxels = m**3
        peak = REC_FFT_PEAK_BYTES * voxels
        call budget%new(device_bytes, buffer_bytes, 1, shares_host)
        if( buffer_bytes > 0 .and. REC_COMPLEX_BYTES * voxels > buffer_bytes )then
            call route%fall_back('padded FFT exceeds the maximum GPU buffer size')
        else if( device_bytes > 0 .and. peak > budget%share_bytes() )then
            call route%fall_back('padded reconstruction exceeds the GPU memory budget')
        else
            resident = REC_REAL_BYTES * (REC_NATIVE_VECTORS * (m / OSMPL_PAD_FAC)**3 + &
                &REC_PACKED_DIAGONALS * (m/2+1) * m**2)
            call budget%hold_resident(resident)
            cache = min(REC_CACHE_SETS * peak, budget%cache_bytes())
            if( device_bytes > 0 ) cache = min(cache, budget%share_bytes() - peak)
        endif
    end subroutine
end module simple_rec_device_factory
