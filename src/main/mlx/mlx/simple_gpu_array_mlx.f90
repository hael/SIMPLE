!@descr: the array holder on the GPU through mlx-fortran: the one device module that every class's device may import
module simple_gpu_array_mlx
use, intrinsic :: iso_fortran_env, only: int64
use mlxf,                          only: mlx_array
use simple_gpu_array_device,       only: gpu_array
implicit none

public :: gpu_array_mlx, hold_array, held_array, GPU_KERNEL_PLAIN
private

character(len=1), parameter :: NL = achar(10)
! Before a kernel written without vector types: Metal's precise functions under K_ names, or for CUDA the same names
! and Metal's words for a group's threads in a plain form (a group of 32 threads is a warp, a reduction a shuffle)
character(len=*), parameter :: GPU_KERNEL_PLAIN = &
    &'#ifdef __METAL_VERSION__'//NL// &
    &'#define K_COS(a) metal::precise::cos(a)'//NL// &
    &'#define K_SIN(a) metal::precise::sin(a)'//NL// &
    &'#define K_SQRT(a) metal::precise::sqrt(a)'//NL// &
    &'#define K_ATAN2(a, b) metal::precise::atan2(a, b)'//NL// &
    &'#define K_FLOOR(a) metal::floor(a)'//NL// &
    &'#define K_CEIL(a) metal::ceil(a)'//NL// &
    &'#define K_ROUND(a) metal::round(a)'//NL// &
    &'#define K_ABS(a) metal::fabs(a)'//NL// &
    &'#else'//NL// &
    &'typedef unsigned int uint;'//NL// &
    &'typedef decltype(sizeof(0)) size_t;'//NL// &
    &'#define device'//NL// &
    &'#define threadgroup __shared__'//NL// &
    &'#define thread_index_in_threadgroup (threadIdx.x)'//NL// &
    &'#define threads_per_threadgroup blockDim'//NL// &
    &'#define threadgroup_position_in_grid blockIdx'//NL// &
    &'#define simdgroup_index_in_threadgroup (threadIdx.x / 32u)'//NL// &
    &'#define thread_index_in_simdgroup (threadIdx.x % 32u)'//NL// &
    &'#define threadgroup_barrier(flags) __syncthreads()'//NL// &
    &'struct simple_gridpos { uint x; };'//NL// &
    &'#define thread_position_in_grid (simple_gridpos{blockIdx.x * blockDim.x + threadIdx.x})'//NL// &
    &'inline float simd_sum(float v) {'//NL// &
    &'  for (int d = 16; d > 0; d >>= 1) v += __shfl_xor_sync(0xffffffffu, v, d);'//NL// &
    &'  return v;'//NL// &
    &'}'//NL// &
    &'inline uint simd_or(uint v) {'//NL// &
    &'  for (int d = 16; d > 0; d >>= 1) v |= __shfl_xor_sync(0xffffffffu, v, d);'//NL// &
    &'  return v;'//NL// &
    &'}'//NL// &
    &'#define K_COS(a) cosf(a)'//NL// &
    &'#define K_SIN(a) sinf(a)'//NL// &
    &'#define K_SQRT(a) sqrtf(a)'//NL// &
    &'#define K_ATAN2(a, b) atan2f(a, b)'//NL// &
    &'#define K_FLOOR(a) floorf(a)'//NL// &
    &'#define K_CEIL(a) ceilf(a)'//NL// &
    &'#define K_ROUND(a) roundf(a)'//NL// &
    &'#define K_ABS(a) fabsf(a)'//NL// &
    &'#endif'//NL

type, extends(gpu_array) :: gpu_array_mlx
    type(mlx_array) :: a
    logical         :: held = .false.
  contains
    procedure :: kill
end type gpu_array_mlx

contains

    ! a holder of array a with count items in nbytes bytes; holder's former array is released
    subroutine hold_array( holder, a, count, nbytes )
        class(gpu_array), allocatable, intent(inout) :: holder
        type(mlx_array),               intent(in)    :: a
        integer,                       intent(in)    :: count
        integer(int64),                intent(in)    :: nbytes
        if( allocated(holder) )then
            call holder%kill
            deallocate(holder)
        endif
        allocate(gpu_array_mlx :: holder)
        select type( h => holder )
            type is( gpu_array_mlx )
                h%a      = a
                h%held   = .true.
                h%count  = count
                h%nbytes = nbytes
        end select
    end subroutine hold_array

    ! the array a holder of this device holds; ok is false for another holder or an empty one
    subroutine held_array( holder, a, ok )
        class(gpu_array), intent(in)    :: holder
        type(mlx_array),  intent(inout) :: a
        logical,          intent(out)   :: ok
        ok = .false.
        select type( h => holder )
            type is( gpu_array_mlx )
                if( h%held )then
                    a  = h%a
                    ok = .true.
                endif
        end select
    end subroutine held_array

    subroutine kill( self )
        class(gpu_array_mlx), intent(inout) :: self
        if( self%held ) call self%a%kill()
        self%held   = .false.
        self%count  = 0
        self%nbytes = 0_int64
    end subroutine kill

end module simple_gpu_array_mlx
