!@descr: the text every device's kernels begin with: CUDA's spelling of Metal's words and the precise functions
module simple_gpu_kernel_text
implicit none

public :: GPU_KERNEL_CUDA_PLAIN, GPU_KERNEL_PLAIN
private

character(len=1), parameter :: NL = achar(10)
! For CUDA, Metal's words for the grid and a group's threads in a plain form: a group of 32 threads is a warp, a
! reduction a shuffle, a thread's place in the grid its block's offset and its index in the block
character(len=*), parameter :: GPU_KERNEL_CUDA_PLAIN = &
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
    &'struct simple_gridpos { uint x, y; };'//NL// &
    &'#define thread_position_in_grid (simple_gridpos{blockIdx.x * blockDim.x + threadIdx.x, '// &
    &'blockIdx.y * blockDim.y + threadIdx.y})'//NL// &
    &'inline float simd_sum(float v) {'//NL// &
    &'  for (int d = 16; d > 0; d >>= 1) v += __shfl_xor_sync(0xffffffffu, v, d);'//NL// &
    &'  return v;'//NL// &
    &'}'//NL
! Before a kernel written without vector types: Metal's precise functions under K_ names, or for CUDA the plain
! form, the same names and a group's reduction by or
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
    &GPU_KERNEL_CUDA_PLAIN// &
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

end module simple_gpu_kernel_text
