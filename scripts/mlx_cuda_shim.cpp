// What a custom kernel's source expects around it, for scripts/mlx_cuda_text.py: no CUDA toolkit is needed.
//
// Under clang's CUDA front end (-x cuda --cuda-device-only -nocudainc -nocudalib -fsyntax-only) it declares what
// the toolkit's headers and MLX's device header give a kernel: the attribute macros, the thread and block indices,
// Shape and Strides, the complex type, the device's mathematics, the warp shuffles.
//
// As plain C++ (SIMPLE_KERNEL_ON_CPU) it runs a kernel's text on the host. A block's threads are threads of the
// host that run one at a time and meet where the text makes them: at a barrier, and at a shuffle or a reduction
// of their group of 32. A buffer is a checked view (an index outside it ends the run with its name); a launch
// covers whole blocks, as CUDA's does. SIMPLE_KERNEL_METAL adds Metal's spellings, with the group matrices as
// whole 8 by 8 matrices and a launch of exactly the grid, so that the Metal reading of a kernel runs on the same
// inputs as its CUDA reading.
#pragma once

#ifndef SIMPLE_KERNEL_ON_CPU

#define __global__ __attribute__((global))
#define __device__ __attribute__((device))
#define __host__ __attribute__((host))
#define __shared__ __attribute__((shared))
#define __grid_constant__
typedef unsigned char uint8_t;
typedef unsigned short uint16_t;
typedef unsigned int uint32_t;
typedef unsigned long long uint64_t;
typedef signed char int8_t;
typedef short int16_t;
typedef int int32_t;
typedef long long int64_t;
// the toolkit's vector types (vector_types.h) that a kernel's text must not declare again
struct ulong2 { unsigned long x, y; };
struct __simple_dim3 { unsigned int x, y, z; };
__device__ extern const __simple_dim3 threadIdx, blockIdx, blockDim, gridDim;
__device__ float fmaf(float, float, float);
__device__ float expf(float);
__device__ float logf(float);
__device__ float sqrtf(float);
__device__ float fabsf(float);
__device__ float floorf(float);
__device__ float ceilf(float);
__device__ float roundf(float);
__device__ float truncf(float);
__device__ float fmaxf(float, float);
__device__ float fminf(float, float);
__device__ float fmodf(float, float);
__device__ float sinf(float);
__device__ float cosf(float);
__device__ float atan2f(float, float);
__device__ float copysignf(float, float);
__device__ void sincosf(float, float*, float*);
__device__ bool isfinite(float);
__device__ bool isnan(float);
__device__ bool isinf(float);
__device__ void __syncthreads();
__device__ float __int_as_float(int);
__device__ float __shfl_xor_sync(unsigned int, float, int);
__device__ unsigned int __shfl_xor_sync(unsigned int, unsigned int, int);
__device__ int __shfl_xor_sync(unsigned int, int, int);
__device__ float __shfl_up_sync(unsigned int, float, unsigned int);
__device__ float atomicAdd(float*, float);
__device__ int atomicAdd(int*, int);
__device__ inline unsigned int min(unsigned int a, unsigned int b) { return a < b ? a : b; }
__device__ inline unsigned int max(unsigned int a, unsigned int b) { return a > b ? a : b; }
__device__ inline int min(int a, int b) { return a < b ? a : b; }
__device__ inline int max(int a, int b) { return a > b ? a : b; }
__device__ inline float min(float a, float b) { return a < b ? a : b; }
__device__ inline float max(float a, float b) { return a > b ? a : b; }
namespace cooperative_groups {}
namespace mlx::core::cu {
struct Shape {
  int32_t data_[10];
  __device__ int32_t operator[](int i) const { return data_[i]; }
};
struct Strides {
  int64_t data_[10];
  __device__ int64_t operator[](int i) const { return data_[i]; }
};
struct complex64_t {
  float re, im;
  __device__ complex64_t() : re(0.0f), im(0.0f) {}
  __device__ complex64_t(float r, float i) : re(r), im(i) {}
  __device__ float real() const { return re; }
  __device__ float imag() const { return im; }
};
__device__ inline complex64_t operator+(complex64_t a, complex64_t b) { return complex64_t(a.re + b.re, a.im + b.im); }
__device__ inline complex64_t operator-(complex64_t a, complex64_t b) { return complex64_t(a.re - b.re, a.im - b.im); }
__device__ inline complex64_t operator*(complex64_t a, complex64_t b) {
  return complex64_t(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}
template <typename T> using In = const T*;
template <typename T> using Out = T*;
}  // namespace mlx::core::cu

#else  // SIMPLE_KERNEL_ON_CPU

#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#define __global__
#define __device__
#define __host__
#define __grid_constant__
#define __shared__ static
typedef unsigned int uint;
typedef unsigned short ushort;
struct __simple_dim3 { unsigned int x, y, z; };
static thread_local __simple_dim3 threadIdx, blockIdx, blockDim, gridDim;

// A block's threads on the host. One runs at a time (each holds the lock while it runs); a barrier lets all of
// them through once every live one waits at it, a group of 32 exchanges one value a thread once all its live
// threads have given theirs. Threads that wait on each other for ever end the run.
namespace simple_block {
struct Warp {
  unsigned alive = 0, given = 0;
  unsigned long round = 0;
  uint32_t slot[32], result[32];
};
static std::mutex lock;
static std::condition_variable moved;
static unsigned alive = 0, at_barrier = 0, in_exchange = 0;
static unsigned long barrier_round = 0;
static std::vector<Warp> warps;
static thread_local std::unique_lock<std::mutex>* held = nullptr;

inline void stuck() {
  if (alive > 0 && at_barrier + in_exchange == alive) {
    std::fprintf(stderr, "kernel threads wait on each other: %u at a barrier, %u in a group's exchange (block %u)\n",
                 at_barrier, in_exchange, blockIdx.x);
    std::exit(4);
  }
}
inline void finish(Warp& w) {
  std::memcpy(w.result, w.slot, sizeof(w.slot));
  in_exchange -= w.given;
  w.given = 0;
  ++w.round;
  moved.notify_all();
}
inline void barrier() {
  ++at_barrier;
  if (at_barrier == alive) {
    at_barrier = 0;
    ++barrier_round;
    moved.notify_all();
    return;
  }
  stuck();
  const unsigned long r = barrier_round;
  moved.wait(*held, [&] { return barrier_round != r; });
}
// the 32 values of the caller's group, by thread
inline void exchange(uint32_t mine, uint32_t all[32]) {
  Warp& w = warps[threadIdx.x / 32u];
  if (w.alive != 32) {
    std::fprintf(stderr, "a group of %u threads exchanges values: a group is 32 (block %u)\n", w.alive, blockIdx.x);
    std::exit(4);
  }
  w.slot[threadIdx.x % 32u] = mine;
  ++w.given;
  ++in_exchange;
  if (w.given == w.alive) {
    finish(w);
  } else {
    stuck();
    const unsigned long r = w.round;
    moved.wait(*held, [&] { return w.round != r; });
  }
  std::memcpy(all, w.result, sizeof(w.result));
}
inline void leave() {
  Warp& w = warps[threadIdx.x / 32u];
  --alive;
  --w.alive;
  if (alive > 0 && at_barrier == alive) {
    at_barrier = 0;
    ++barrier_round;
    moved.notify_all();
  } else if (w.given > 0) {
    std::fprintf(stderr, "a thread left its group during an exchange (block %u)\n", blockIdx.x);
    std::exit(4);
  } else {
    stuck();
  }
}
template <typename T> inline uint32_t bits(T v) { uint32_t b; std::memcpy(&b, &v, 4); return b; }
template <typename T> inline T from_bits(uint32_t b) { T v; std::memcpy(&v, &b, 4); return v; }
}  // namespace simple_block

inline void __syncthreads() { simple_block::barrier(); }
template <typename T> inline T __shfl_xor_sync(unsigned int, T v, int d) {
  uint32_t all[32];
  simple_block::exchange(simple_block::bits(v), all);
  return simple_block::from_bits<T>(all[(threadIdx.x % 32u) ^ (unsigned)d]);
}
template <typename T> inline T __shfl_up_sync(unsigned int, T v, unsigned int d) {
  uint32_t all[32];
  simple_block::exchange(simple_block::bits(v), all);
  const unsigned lane = threadIdx.x % 32u;
  return lane >= d ? simple_block::from_bits<T>(all[lane - d]) : v;
}
inline float __int_as_float(int b) { return simple_block::from_bits<float>((uint32_t)b); }

using std::isfinite;
using std::isinf;
using std::isnan;
inline void sincosf(float a, float* s, float* c) { *s = std::sinf(a); *c = std::cosf(a); }
inline unsigned int min(unsigned int a, unsigned int b) { return a < b ? a : b; }
inline unsigned int max(unsigned int a, unsigned int b) { return a > b ? a : b; }
inline int min(int a, int b) { return a < b ? a : b; }
inline int max(int a, int b) { return a > b ? a : b; }
inline float min(float a, float b) { return a < b ? a : b; }
inline float max(float a, float b) { return a > b ? a : b; }

#ifdef SIMPLE_KERNEL_METAL
// Metal's spellings. The kernels' prefix takes its Metal side, whose include is an empty file of the run.
#define __METAL_VERSION__ 310
#define device
#define threadgroup static
#define thread_index_in_threadgroup (threadIdx.x)
#define threads_per_threadgroup blockDim
#define threadgroup_position_in_grid blockIdx
#define simdgroup_index_in_threadgroup (threadIdx.x / 32u)
#define thread_index_in_simdgroup (threadIdx.x % 32u)
#define threadgroup_barrier(flags) simple_block::barrier()
static thread_local __simple_dim3 thread_position_in_grid, thread_position_in_threadgroup;
struct float2 {
  float x, y;
  float2() : x(0.0f), y(0.0f) {}
  explicit float2(float a) : x(a), y(a) {}
  float2(float a, float b) : x(a), y(b) {}
};
struct float3 {
  float x, y, z;
  float3(float a, float b, float c) : x(a), y(b), z(c) {}
};
struct float4 {
  float x, y, z, w;
  float4() : x(0.0f), y(0.0f), z(0.0f), w(0.0f) {}
  explicit float4(float a) : x(a), y(a), z(a), w(a) {}
  float4(float a, float b, float c, float d) : x(a), y(b), z(c), w(d) {}
  float operator[](unsigned i) const { return i == 0 ? x : i == 1 ? y : i == 2 ? z : w; }
};
inline float2 operator+(float2 a, float2 b) { return float2(a.x + b.x, a.y + b.y); }
inline float2 operator-(float2 a, float b) { return float2(a.x - b, a.y - b); }
inline float2 operator+(float2 a, float b) { return float2(a.x + b, a.y + b); }
inline float2 operator*(float a, float2 b) { return float2(a * b.x, a * b.y); }
inline float2 operator*(float2 a, float b) { return float2(a.x * b, a.y * b); }
inline float2 operator/(float2 a, float b) { return float2(a.x / b, a.y / b); }
inline float2& operator+=(float2& a, float2 b) { a.x += b.x; a.y += b.y; return a; }
inline float2& operator*=(float2& a, float b) { a.x *= b; a.y *= b; return a; }
inline float dot(float2 a, float2 b) { return a.x * b.x + a.y * b.y; }
inline float length(float2 a) { return std::sqrt(a.x * a.x + a.y * a.y); }
inline float2 clamp(float2 a, float2 lo, float2 hi) {
  return float2(std::fmin(std::fmax(a.x, lo.x), hi.x), std::fmin(std::fmax(a.y, lo.y), hi.y));
}
inline float4 operator+(float4 a, float4 b) { return float4(a.x + b.x, a.y + b.y, a.z + b.z, a.w + b.w); }
inline float4 operator+(float a, float4 b) { return float4(a + b.x, a + b.y, a + b.z, a + b.w); }
inline float4 operator-(float a, float4 b) { return float4(a - b.x, a - b.y, a - b.z, a - b.w); }
inline float4 operator*(float a, float4 b) { return float4(a * b.x, a * b.y, a * b.z, a * b.w); }
inline float4 operator*(float4 a, float b) { return float4(a.x * b, a.y * b, a.z * b, a.w * b); }
inline float4& operator+=(float4& a, float4 b) { a.x += b.x; a.y += b.y; a.z += b.z; a.w += b.w; return a; }
namespace metal {
inline float fma(float a, float b, float c) { return std::fmaf(a, b, c); }
inline float max(float a, float b) { return std::fmaxf(a, b); }
inline float min(float a, float b) { return std::fminf(a, b); }
inline float exp(float a) { return std::expf(a); }
inline float sqrt(float a) { return std::sqrtf(a); }
inline float sincos(float a, float& c) { c = std::cosf(a); return std::sinf(a); }
inline float4 exp(float4 a) { return float4(std::expf(a.x), std::expf(a.y), std::expf(a.z), std::expf(a.w)); }
inline float floor(float a) { return std::floorf(a); }
inline float ceil(float a) { return std::ceilf(a); }
inline float round(float a) { return std::roundf(a); }
inline float fabs(float a) { return std::fabsf(a); }
inline float fmin(float a, float b) { return std::fminf(a, b); }
inline float fmax(float a, float b) { return std::fmaxf(a, b); }
inline float cos(float a) { return std::cosf(a); }
inline float sin(float a) { return std::sinf(a); }
namespace precise {
inline float exp(float a) { return std::expf(a); }
inline float sin(float a) { return std::sinf(a); }
inline float cos(float a) { return std::cosf(a); }
inline float sqrt(float a) { return std::sqrtf(a); }
inline float atan2(float a, float b) { return std::atan2f(a, b); }
}  // namespace precise
}  // namespace metal
inline unsigned int simd_or(unsigned int v) {
  uint32_t all[32];
  simple_block::exchange(simple_block::bits(v), all);
  unsigned int m = 0u;
  for (int i = 0; i < 32; ++i) m |= all[i];
  return m;
}
// a group's reductions, over its 32 threads in their order
inline float simd_sum(float v) {
  uint32_t all[32];
  simple_block::exchange(simple_block::bits(v), all);
  float s = 0.0f;
  for (int i = 0; i < 32; ++i) s += simple_block::from_bits<float>(all[i]);
  return s;
}
template <typename T> inline T simd_min(T v) {
  uint32_t all[32];
  simple_block::exchange(simple_block::bits(v), all);
  T m = simple_block::from_bits<T>(all[0]);
  for (int i = 1; i < 32; ++i) { const T o = simple_block::from_bits<T>(all[i]); if (o < m) m = o; }
  return m;
}
inline float simd_prefix_inclusive_sum(float v) {
  uint32_t all[32];
  simple_block::exchange(simple_block::bits(v), all);
  float s = 0.0f;
  for (unsigned i = 0; i <= threadIdx.x % 32u; ++i) s += simple_block::from_bits<float>(all[i]);
  return s;
}
// A group's matrix: every thread of the group holds the whole of it and does the same work.
struct ulong2 { explicit ulong2(int) {} };
struct simdgroup_float8x8 {
  float m[8][8];
  simdgroup_float8x8() { std::memset(m, 0, sizeof(m)); }
  explicit simdgroup_float8x8(float d) {
    std::memset(m, 0, sizeof(m));
    for (int i = 0; i < 8; ++i) m[i][i] = d;
  }
};
inline void simdgroup_load(simdgroup_float8x8& a, const float* p, size_t stride, ulong2 = ulong2(0), bool transposed = false) {
  for (size_t i = 0; i < 8; ++i)
    for (size_t j = 0; j < 8; ++j) a.m[i][j] = transposed ? p[j * stride + i] : p[i * stride + j];
}
inline void simdgroup_multiply_accumulate(simdgroup_float8x8& d, const simdgroup_float8x8& a, const simdgroup_float8x8& b,
                                          const simdgroup_float8x8& c) {
  simdgroup_float8x8 r;
  for (int i = 0; i < 8; ++i)
    for (int j = 0; j < 8; ++j) {
      float v = c.m[i][j];
      for (int k = 0; k < 8; ++k) v += a.m[i][k] * b.m[k][j];
      r.m[i][j] = v;
    }
  d = r;
}
inline void simdgroup_store(const simdgroup_float8x8& a, float* p, size_t stride, ulong2 = ulong2(0), bool transposed = false) {
  for (size_t i = 0; i < 8; ++i)
    for (size_t j = 0; j < 8; ++j) {
      if (transposed) p[j * stride + i] = a.m[i][j];
      else p[i * stride + j] = a.m[i][j];
    }
}
#endif  // SIMPLE_KERNEL_METAL

namespace cooperative_groups {}
namespace mlx::core::cu {
struct Shape {
  int32_t data_[10];
  int32_t operator[](int i) const { return data_[i]; }
};
struct Strides {
  int64_t data_[10];
  int64_t operator[](int i) const { return data_[i]; }
};
struct complex64_t {
  float re, im;
  complex64_t() : re(0.0f), im(0.0f) {}
  complex64_t(float r, float i) : re(r), im(i) {}
  float real() const { return re; }
  float imag() const { return im; }
};
inline complex64_t operator+(complex64_t a, complex64_t b) { return complex64_t(a.re + b.re, a.im + b.im); }
inline complex64_t operator-(complex64_t a, complex64_t b) { return complex64_t(a.re - b.re, a.im - b.im); }
inline complex64_t operator*(complex64_t a, complex64_t b) {
  return complex64_t(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}

// A buffer as the kernel sees it: element i of n, or the end of the run with the buffer's name. As a plain
// pointer (a text that casts it, or hands it on) it is checked by the address sanitizer the run is built with.
template <typename T> struct View {
  T* p;
  long n;
  long off;
  const char* name;
  T& operator[](long i) const {
    long j = off + i;
    if (j < 0 || j >= n) {
      std::fprintf(stderr, "kernel index outside its buffer: %s[%ld] of %ld (block %u, thread %u)\n", name, j, n,
                   blockIdx.x, threadIdx.x);
      std::exit(3);
    }
    return p[j];
  }
  View operator+(long d) const { return View{p, n, off + d, name}; }
  operator T*() const { return p + off; }
  template <typename U> explicit operator U*() const { return reinterpret_cast<U*>(p + off); }
};
template <typename T> using In = View<const T>;
template <typename T> using Out = View<T>;

// One array of a case: its values in a file of raw bytes, its shape in MLX's order.
template <typename T> struct Buffer {
  std::vector<T> v;
  Shape shape;
  std::string name;
  Buffer(const char* nm, const char* path, long n, const std::vector<int>& dims, bool read) : v(n), name(nm) {
    for (int i = 0; i < 10; ++i) shape.data_[i] = i < (int)dims.size() ? dims[i] : 1;
    if (!read) return;
    FILE* f = std::fopen(path, "rb");
    if (!f || (long)std::fread(v.data(), sizeof(T), n, f) != n) {
      std::fprintf(stderr, "cannot read %ld elements of %s\n", n, path);
      std::exit(2);
    }
    std::fclose(f);
  }
  void write(const char* path) const {
    FILE* f = std::fopen(path, "wb");
    if (!f || std::fwrite(v.data(), sizeof(T), v.size(), f) != v.size()) {
      std::fprintf(stderr, "cannot write %s\n", path);
      std::exit(2);
    }
    std::fclose(f);
  }
  In<T> in() const { return In<T>{v.data(), (long)v.size(), 0, name.c_str()}; }
  Out<T> out() { return Out<T>{v.data(), (long)v.size(), 0, name.c_str()}; }
};
}  // namespace mlx::core::cu

// The blocks that cover grid, one after another, each block's threads together: CUDA launches whole blocks, Metal
// the grid's threads and no more.
template <typename F> void simple_launch(unsigned int grid, unsigned int group, F&& kernel) {
  const unsigned int nblocks = (grid + group - 1) / group;
  for (unsigned int b = 0; b < nblocks; ++b) {
    unsigned int n = group;
#ifdef SIMPLE_KERNEL_METAL
    n = b * group + group <= grid ? group : grid - b * group;
#endif
    simple_block::alive = n;
    simple_block::at_barrier = 0;
    simple_block::in_exchange = 0;
    simple_block::warps.assign((group + 31) / 32, simple_block::Warp());
    for (unsigned int t = 0; t < n; ++t) ++simple_block::warps[t / 32].alive;
    std::vector<std::thread> threads;
    threads.reserve(n);
    for (unsigned int t = 0; t < n; ++t) {
      threads.emplace_back([&, t]() {
        std::unique_lock<std::mutex> mine(simple_block::lock);
        simple_block::held = &mine;
        blockDim = {group, 1, 1};
        gridDim = {nblocks, 1, 1};
        blockIdx = {b, 0, 0};
        threadIdx = {t, 0, 0};
#ifdef SIMPLE_KERNEL_METAL
        thread_position_in_grid = {b * group + t, 0, 0};
        thread_position_in_threadgroup = {t, 0, 0};
#endif
        kernel();
        simple_block::leave();
      });
    }
    for (auto& th : threads) th.join();
  }
}

#endif  // SIMPLE_KERNEL_ON_CPU
