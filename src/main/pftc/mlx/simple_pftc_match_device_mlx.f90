!@descr: the polar calculator's match on the GPU through mlx-fortran: rows, pools, shifted copies, their screen and the best pairs' fit
! A tile of particles goes up once. Its rows with their drawn rotations, each particle's pool, the copies of the
! particle at the shifts of its lattice, their screen (on the centring lattice first where asked), the best of the
! screen and their fit all run on the device; the drawn rows and the fitted pairs come back. Nothing waits for a
! tile: the next tile's rows are queued before this one's pools are read, and a few chunks of the screen are in
! flight at once. One thread calls it, outside every parallel region or as the primary thread of one.
module simple_pftc_match_device_mlx
use, intrinsic :: iso_fortran_env, only: real32, real64, int32, int64
use omp_lib,                       only: omp_get_wtime
use mlxf,                          only: mlx_array, mlx_custom_kernel, mlx_custom_kernel_spec, mlx_from, mlx_to, mlx_eval,&
    &mlx_async_eval, mlx_last_error, mlx_set_default_device, mlx_default_device, mlx_set_cache_limit, mlx_peak_memory,&
    &mlx_active_memory, mlx_cache_memory, mlx_reset_peak_memory, mlx_synchronize, MLX_DTYPES, MLX_DEVICES
use simple_defs_pftc,              only: PFTC_MATCH_TILE, PFTC_TILE_HALF, PFTC_TILE_MAP, PFTC_TILE_CENTRING, PFTC_TILE_COUNT,&
    &PFTC_NSCALARS, PFTC_NPAIR, PFTC_PAIR_NODE_BASE, PFTC_NMAPS, PFTC_SCREEN_ROT_STRIDE, PFTC_FIT_NODE_STEP, PFTC_FIT_QUAD_REACH,&
    &PFTC_FIT_STEP_REACH, PFTC_FIT_NPASS, PFTC_ORDER_TAIL
use simple_gpu_array_device,       only: gpu_array
use simple_gpu_array_mlx,          only: hold_array, held_array
use simple_gpu_budget,             only: gpu_budget
use simple_gpu_traffic,            only: gpu_traffic, GPU_SENT_REFS, GPU_SENT_PTCLS, GPU_SENT_PAIRS, GPU_SENT_VARIATES,&
    &GPU_FETCHED_DENSE, GPU_FETCHED_JOINT_INPL_SCREEN, GPU_START_DEVICE, GPU_START_REFS, GPU_SENT_POSES,&
    &GPU_FETCHED_RESIDUALS
use simple_pftc_device,            only: pftc_match_device, pftc_match_setup, pftc_match_source, pftc_shift_lattice,&
    &PFTC_POOL_STATE_CAP
implicit none

public :: pftc_match_device_mlx
private

character(len=1), parameter :: NL = achar(10)
! Before every kernel: Metal's group matrices, or for CUDA the same names in a plain form: a group of 32 threads is a warp,
! each thread holds two elements of a matrix product and reads its operands where they lie, a reduction is a shuffle
character(len=*), parameter :: HDR = &
    &'#ifdef __METAL_VERSION__'//NL// &
    &'#include <metal_simdgroup_matrix>'//NL// &
    &'#else'//NL// &
    &'typedef unsigned int uint;'//NL// &
    &'typedef unsigned short ushort;'//NL// &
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
    &'#ifndef INFINITY'//NL// &
    &'#define INFINITY __int_as_float(0x7f800000)'//NL// &
    &'#endif'//NL// &
    &'#define float2 simple_f2'//NL// &
    &'#define float3 simple_f3'//NL// &
    &'#define float4 simple_f4'//NL// &
    &'struct simple_f2 {'//NL// &
    &'  float x, y;'//NL// &
    &'  simple_f2() = default;'//NL// &
    &'  explicit simple_f2(float a) : x(a), y(a) {}'//NL// &
    &'  simple_f2(float a, float b) : x(a), y(b) {}'//NL// &
    &'};'//NL// &
    &'struct simple_f3 {'//NL// &
    &'  float x, y, z;'//NL// &
    &'  simple_f3(float a, float b, float c) : x(a), y(b), z(c) {}'//NL// &
    &'};'//NL// &
    &'struct simple_f4 {'//NL// &
    &'  float x, y, z, w;'//NL// &
    &'  simple_f4() = default;'//NL// &
    &'  explicit simple_f4(float a) : x(a), y(a), z(a), w(a) {}'//NL// &
    &'  simple_f4(float a, float b, float c, float d) : x(a), y(b), z(c), w(d) {}'//NL// &
    &'  float operator[](uint i) const { return i == 0 ? x : i == 1 ? y : i == 2 ? z : w; }'//NL// &
    &'};'//NL// &
    &'inline simple_f2 operator+(simple_f2 a, simple_f2 b) { return simple_f2(a.x + b.x, a.y + b.y); }'//NL// &
    &'inline simple_f2 operator-(simple_f2 a, float b) { return simple_f2(a.x - b, a.y - b); }'//NL// &
    &'inline simple_f2 operator+(simple_f2 a, float b) { return simple_f2(a.x + b, a.y + b); }'//NL// &
    &'inline simple_f2 operator*(float a, simple_f2 b) { return simple_f2(a * b.x, a * b.y); }'//NL// &
    &'inline simple_f2 operator*(simple_f2 a, float b) { return simple_f2(a.x * b, a.y * b); }'//NL// &
    &'inline simple_f2 operator/(simple_f2 a, float b) { return simple_f2(a.x / b, a.y / b); }'//NL// &
    &'inline simple_f2& operator+=(simple_f2& a, simple_f2 b) { a.x += b.x; a.y += b.y; return a; }'//NL// &
    &'inline simple_f2& operator*=(simple_f2& a, float b) { a.x *= b; a.y *= b; return a; }'//NL// &
    &'inline float dot(simple_f2 a, simple_f2 b) { return a.x * b.x + a.y * b.y; }'//NL// &
    &'inline float length(simple_f2 a) { return sqrtf(a.x * a.x + a.y * a.y); }'//NL// &
    &'inline simple_f2 clamp(simple_f2 a, simple_f2 lo, simple_f2 hi) {'//NL// &
    &'  return simple_f2(a.x < lo.x ? lo.x : a.x > hi.x ? hi.x : a.x, a.y < lo.y ? lo.y : a.y > hi.y ? hi.y : a.y);'//NL// &
    &'}'//NL// &
    &'inline simple_f4 operator+(simple_f4 a, simple_f4 b) { return simple_f4(a.x + b.x, a.y + b.y, a.z + b.z, a.w + b.w); }'//NL// &
    &'inline simple_f4 operator+(float a, simple_f4 b) { return simple_f4(a + b.x, a + b.y, a + b.z, a + b.w); }'//NL// &
    &'inline simple_f4 operator-(float a, simple_f4 b) { return simple_f4(a - b.x, a - b.y, a - b.z, a - b.w); }'//NL// &
    &'inline simple_f4 operator*(float a, simple_f4 b) { return simple_f4(a * b.x, a * b.y, a * b.z, a * b.w); }'//NL// &
    &'inline simple_f4 operator*(simple_f4 a, float b) { return simple_f4(a.x * b, a.y * b, a.z * b, a.w * b); }'//NL// &
    &'inline simple_f4& operator+=(simple_f4& a, simple_f4 b) { a.x += b.x; a.y += b.y; a.z += b.z; a.w += b.w; return a; }'//NL// &
    &'namespace metal {'//NL// &
    &'inline float exp(float a) { return expf(a); }'//NL// &
    &'inline float sqrt(float a) { return sqrtf(a); }'//NL// &
    &'inline float sincos(float a, float& c) { float s; sincosf(a, &s, &c); return s; }'//NL// &
    &'inline simple_f4 exp(simple_f4 a) { return simple_f4(expf(a.x), expf(a.y), expf(a.z), expf(a.w)); }'//NL// &
    &'}'//NL// &
    &'inline float simd_sum(float v) {'//NL// &
    &'  for (int d = 16; d > 0; d >>= 1) v += __shfl_xor_sync(0xffffffffu, v, d);'//NL// &
    &'  return v;'//NL// &
    &'}'//NL// &
    &'inline float simd_min(float v) {'//NL// &
    &'  for (int d = 16; d > 0; d >>= 1) { const float o = __shfl_xor_sync(0xffffffffu, v, d); v = o < v ? o : v; }'//NL// &
    &'  return v;'//NL// &
    &'}'//NL// &
    &'inline uint simd_min(uint v) {'//NL// &
    &'  for (int d = 16; d > 0; d >>= 1) { const uint o = __shfl_xor_sync(0xffffffffu, v, d); v = o < v ? o : v; }'//NL// &
    &'  return v;'//NL// &
    &'}'//NL// &
    &'inline float simd_prefix_inclusive_sum(float v) {'//NL// &
    &'  for (uint d = 1; d < 32u; d <<= 1) { const float o = __shfl_up_sync(0xffffffffu, v, d); if (threadIdx.x % 32u >= d) v += o; }'//NL// &
    &'  return v;'//NL// &
    &'}'//NL// &
    &'// CUDA defines ulong2 itself: the origin argument below takes a type of its own'//NL// &
    &'#define ulong2 simple_ulong2'//NL// &
    &'struct simple_ulong2 { explicit simple_ulong2(int) {} };'//NL// &
    &'struct simdgroup_float8x8 {'//NL// &
    &'  const float* p; size_t s; bool t; float e[2];'//NL// &
    &'  simdgroup_float8x8() : p(0), s(0), t(false) { e[0] = 0.0f; e[1] = 0.0f; }'//NL// &
    &'  explicit simdgroup_float8x8(float) : p(0), s(0), t(false) { e[0] = 0.0f; e[1] = 0.0f; }'//NL// &
    &'  float at(uint i, uint j) const { return t ? p[j * s + i] : p[i * s + j]; }'//NL// &
    &'};'//NL// &
    &'inline void simdgroup_load(simdgroup_float8x8& m, const float* p, size_t s, ulong2 o = ulong2(0), bool t = false) {'//NL// &
    &'  m.p = p; m.s = s; m.t = t;'//NL// &
    &'}'//NL// &
    &'inline void simdgroup_multiply_accumulate(simdgroup_float8x8& d, const simdgroup_float8x8& a, const simdgroup_float8x8& b,'//NL// &
    &'                                          const simdgroup_float8x8& c) {'//NL// &
    &'  for (uint h = 0; h < 2; ++h) {'//NL// &
    &'    const uint i = (threadIdx.x % 32u + 32u * h) / 8u, j = (threadIdx.x % 32u + 32u * h) % 8u;'//NL// &
    &'    float v = c.e[h];'//NL// &
    &'    for (uint k = 0; k < 8; ++k) v += a.at(i, k) * b.at(k, j);'//NL// &
    &'    d.e[h] = v;'//NL// &
    &'  }'//NL// &
    &'}'//NL// &
    &'inline void simdgroup_store(const simdgroup_float8x8& m, float* p, size_t s, ulong2 o = ulong2(0), bool t = false) {'//NL// &
    &'  for (uint h = 0; h < 2; ++h) {'//NL// &
    &'    const uint i = (threadIdx.x % 32u + 32u * h) / 8u, j = (threadIdx.x % 32u + 32u * h) % 8u;'//NL// &
    &'    if (t) p[j * s + i] = m.e[h]; else p[i * s + j] = m.e[h];'//NL// &
    &'  }'//NL// &
    &'}'//NL// &
    &'#endif'//NL
integer,          parameter :: TM = 32                                   ! particles a block of the rows' sums
integer,          parameter :: RN = 32                                   ! references a block of any sums
! by the rotations a ring holds: the columns a group of the transforms, and the parts each is made in
integer,          parameter :: NROTS_TIER(3) = [508, 1020, 2040], NC_TIER(3) = [16, 8, 8], NPART_TIER(3) = [1, 1, 2]
integer,          parameter :: TILE             = PFTC_MATCH_TILE        ! particles a tile
integer,          parameter :: NPB              = 9                      ! even orders of the power term: 0, 2 .. 16
integer,          parameter :: POOL_CHUNKS_MAX  = 16                     ! chunks of a state's row in the pools' sort at most
integer,          parameter :: QCAP             = 32                     ! particles a chunk of the screen at most
integer,          parameter :: NQ               = PFTC_NSCALARS          ! numbers a particle
integer,          parameter :: JS               = PFTC_SCREEN_ROT_STRIDE ! the screen's rotations: every JS-th one
integer,          parameter :: NFLIGHT_MAX      = 3                      ! chunks of the screen in flight at most
integer,          parameter :: NRING            = 8                      ! chunks the ring of those in flight holds
! the bytes of a chunk's rows the blocks of a chunk are cut to
integer(int64),   parameter :: CHUNK_SPEC_BYTES = 64000000_int64

! ---------------------------------------------------------------- spectra over the truncated domain
! x (2, pf, nk, N) polar transforms, N a multiple of 16: out[entry][n] = conj-or-not FT over the full ring, bins' shells from kmin
character(len=*), parameter :: SPEC_SRC = &
    &'const uint N = dims[0], PF = dims[1], NK = dims[2], NB = dims[3], NM = dims[4];'//NL// &
    &'const uint tg = threadgroup_position_in_grid.x, nnb = N / NC;'//NL// &
    &'const uint k = tg % NK, qb = tg / NK;'//NL// &
    &'if (qb >= nnb) return;'//NL// &
    &'const uint lid = thread_index_in_threadgroup, nth = threads_per_threadgroup.x;'//NL// &
    &'const uint sg = simdgroup_index_in_threadgroup, h = PF / 2;'//NL// &
    &'const float sgn = par[0];'//NL// &
    &'threadgroup float F[4/NH][NJO][NC];'//NL// &
    &'const uint m0 = sg * 16;'//NL// &
    &'for (uint hp = 0; hp < NH; ++hp) {'//NL// &
    &'  for (uint i = lid; i < NJP * NC; i += nth) {'//NL// &
    &'    uint m = i % NC, j = i / NC;'//NL// &
    &'    float4 f = float4(0.0f);'//NL// &
    &'    if (j <= h) {'//NL// &
    &'      const device float2* X = (const device float2*)x + (size_t(qb * NC + m) * NK + k) * PF;'//NL// &
    &'      float2 v = j < PF ? X[j] : float2(0.0f), w = float2(0.0f);'//NL// &
    &'      uint jm = PF - j;'//NL// &
    &'      if (j > 0 && jm != j) w = X[jm];'//NL// &
    &'      f = 2.0f * float4(v.x + w.x, v.y - w.y, v.x - w.x, v.y + w.y);'//NL// &
    &'    }'//NL// &
    &'    for (uint c = 0; c < 4/NH; ++c) F[c][j][m] = f[hp + c*NH];'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  simdgroup_float8x8 acc[4/NH][2][NC/8];'//NL// &
    &'  for (uint c = 0; c < 4/NH; ++c) for (uint i = 0; i < 2; ++i) for (uint p = 0; p < NC/8; ++p) acc[c][i][p] = simdgroup_float8x8(0.0f);'//NL// &
    &'  if (2 * m0 < NB && k >= uint(kmin[min(2 * m0, NB - 1)])) {'//NL// &
    &'    for (uint j = 0; j < NJP; j += 8) for (uint c = 0; c < 4/NH; ++c) {'//NL// &
    &'      simdgroup_float8x8 w[2], f[NC/8];'//NL// &
    &'      for (uint i = 0; i < 2; ++i) simdgroup_load(w[i], tab + ((hp + c*NH)*NJP + j)*NM + m0 + i*8, NM, ulong2(0), true);'//NL// &
    &'      for (uint p = 0; p < NC/8; ++p) simdgroup_load(f[p], &F[c][j][p*8], NC);'//NL// &
    &'      for (uint i = 0; i < 2; ++i) for (uint p = 0; p < NC/8; ++p)'//NL// &
    &'        simdgroup_multiply_accumulate(acc[c][i][p], w[i], f[p], acc[c][i][p]);'//NL// &
    &'    }'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  for (uint c = 0; c < 4/NH; ++c) for (uint i = 0; i < 2; ++i) for (uint p = 0; p < NC/8; ++p)'//NL// &
    &'    simdgroup_store(acc[c][i][p], &F[c][m0 + i*8][p*8], NC);'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  for (uint i = lid; i < NB * NC; i += nth) {'//NL// &
    &'    uint m = i % NC, b = i / NC, k0 = uint(kmin[b]);'//NL// &
    &'    if (k < k0 || (NH == 2 && (b & 1) != hp)) continue;'//NL// &
    &'    float2 z = (b & 1) ? float2(F[3/NH][b/2][m], F[1/NH][b/2][m]) : float2(F[0][b/2][m], -F[2/NH][b/2][m]);'//NL// &
    &'    z.y *= sgn;'//NL// &
    &'    ((device float2*)out)[size_t(uint(koff[b]) + k - k0) * N + qb * NC + m] = z;'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'}'//NL

! the even orders of a real ring's transform: out[(bb * nk + k) * N + n], LOAD the ring's value from the input
character(len=*), parameter :: POW_A = &
    &'const uint N = dims[0], PF = dims[1], NK = dims[2];'//NL// &
    &'const uint e = thread_position_in_grid.x, n = e % N, k = (e / N) % NK, bb = e / (N * NK);'//NL// &
    &'if (bb >= NPB) return;'//NL// &
    &'const size_t at = (size_t(n) * NK + k) * PF;'//NL// &
    &'const device float2* C = (const device float2*)cs + bb * PF;'//NL// &
    &'float2 s = float2(0.0f);'//NL// &
    &'for (uint j = 0; j < PF; ++j) {'//NL
character(len=*), parameter :: POW_REAL = '  s += x[at + j] * C[j];'//NL
character(len=*), parameter :: POW_CPLX = '  float2 z = ((const device float2*)x)[at + j]; s += dot(z, z) * C[j];'//NL
character(len=*), parameter :: POW_B = &
    &'}'//NL// &
    &'((device float2*)out)[e] = float2(2.0f * s.x, -2.0f * par[0] * s.y);'//NL

! the references' screen copy: [r][entry], the cross entries of the half band, then its power entries
character(len=*), parameter :: HALF_SRC = &
    &'const uint e = thread_position_in_grid.x, E = dims[0], R = dims[1], r = e / E, i = e % E;'//NL// &
    &'if (r >= R) return;'//NL// &
    &'const int at = map[i];'//NL// &
    &'((device float2*)out)[e] = at >= 0 ? ((const device float2*)gc)[size_t(at) * R + r] : ((const device float2*)gp)[size_t(-at - 1) * R + r];'//NL

! ---------------------------------------------------------------- rows
! one bin's sums over its shells (cross entries, then the power entries of the even bins up to 2 NPB - 2): TM particles by RN
! references: spec[b][t][re|im][r]
character(len=*), parameter :: SUMS_SRC = &
    &'const uint T = dims[0], R = dims[1], NK = dims[2], NPT = dims[3];'//NL// &
    &'const uint nrb = R / RN, ntb = T / TM;'//NL// &
    &'const uint tg = threadgroup_position_in_grid.x;'//NL// &
    &'const uint rb = tg % nrb, tb = (tg / nrb) % ntb, b = tg / (nrb * ntb);'//NL// &
    &'if (tb * TM >= NPT) return;'//NL// &
    &'const uint k0 = uint(koff[b]), K1 = uint(koff[b+1]) - k0;'//NL// &
    &'const bool pw = (b & 1) == 0 && b / 2 < NPB;'//NL// &
    &'const uint K = K1 + (pw ? NK : 0), p0 = (b / 2) * NK;'//NL// &
    &'const uint lid = thread_index_in_threadgroup, nth = threads_per_threadgroup.x;'//NL// &
    &'const uint sg = simdgroup_index_in_threadgroup;'//NL// &
    &'const uint SGN = RN / 8;'//NL// &
    &'const uint sm = sg / SGN, sn = sg % SGN;'//NL// &
    &'const device float2* PC = (const device float2*)pc;'//NL// &
    &'const device float2* PP = (const device float2*)pp;'//NL// &
    &'const device float2* GC = (const device float2*)gc;'//NL// &
    &'const device float2* GP = (const device float2*)gp;'//NL// &
    &'threadgroup float A[TM*16];'//NL// &
    &'threadgroup float B[16*2*RN];'//NL// &
    &'simdgroup_float8x8 acc[2][2];'//NL// &
    &'for (uint m = 0; m < 2; ++m) for (uint n = 0; n < 2; ++n) acc[m][n] = simdgroup_float8x8(0.0f);'//NL// &
    &'for (uint kc = 0; kc < K; kc += 8) {'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  for (uint i = lid; i < TM*8; i += nth) {'//NL// &
    &'    uint t = i % TM, k = kc + i / TM;'//NL// &
    &'    float2 v = k < K1 ? PC[(k0 + k) * T + tb * TM + t] : k < K ? PP[(p0 + k - K1) * T + tb * TM + t] : float2(0.0f);'//NL// &
    &'    A[t*16 + 2*(k-kc)] = v.x; A[t*16 + 2*(k-kc) + 1] = v.y;'//NL// &
    &'  }'//NL// &
    &'  for (uint i = lid; i < RN*8; i += nth) {'//NL// &
    &'    uint r = i % RN, k = kc + i / RN, kk = i / RN;'//NL// &
    &'    float2 v = k < K1 ? GC[size_t(k0 + k) * R + rb * RN + r] : k < K ? GP[size_t(p0 + k - K1) * R + rb * RN + r] : float2(0.0f);'//NL// &
    &'    B[(2*kk)*2*RN + r] = v.x;  B[(2*kk)*2*RN + RN + r] = v.y;'//NL// &
    &'    B[(2*kk+1)*2*RN + r] = -v.y; B[(2*kk+1)*2*RN + RN + r] = v.x;'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  for (uint q = 0; q < 2; ++q) {'//NL// &
    &'    simdgroup_float8x8 a0, a1, b0, b1;'//NL// &
    &'    simdgroup_load(a0, A + (sm*2)*8*16 + q*8, 16);'//NL// &
    &'    simdgroup_load(a1, A + (sm*2+1)*8*16 + q*8, 16);'//NL// &
    &'    simdgroup_load(b0, B + q*8*2*RN + (sn*2)*8, 2*RN);'//NL// &
    &'    simdgroup_load(b1, B + q*8*2*RN + (sn*2+1)*8, 2*RN);'//NL// &
    &'    simdgroup_multiply_accumulate(acc[0][0], a0, b0, acc[0][0]);'//NL// &
    &'    simdgroup_multiply_accumulate(acc[0][1], a0, b1, acc[0][1]);'//NL// &
    &'    simdgroup_multiply_accumulate(acc[1][0], a1, b0, acc[1][0]);'//NL// &
    &'    simdgroup_multiply_accumulate(acc[1][1], a1, b1, acc[1][1]);'//NL// &
    &'  }'//NL// &
    &'}'//NL// &
    &'for (uint m = 0; m < 2; ++m) for (uint n = 0; n < 2; ++n) {'//NL// &
    &'  uint col = (sn*2+n)*8;'//NL// &
    &'  uint c = col < RN ? rb*RN + col : R + rb*RN + col - RN;'//NL// &
    &'  device float* o = spec + size_t(b*T + tb*TM + (sm*2+m)*8) * (2*R) + c;'//NL// &
    &'  simdgroup_store(acc[m][n], o, 2*R);'//NL// &
    &'}'//NL

! the transform of NC pairs' rows over all rotations in quarter-turn parts, shared by the rows' and the screen's tails:
! c 0..3 the partial sums cos even, cos odd, sin even, sin odd; then in place the rows at j, N-j, N/2-j, N/2+j
character(len=*), parameter :: ROWAT = &
    &'inline uint row_at(uint r, uint p, uint NJP_, uint W, uint q4, uint N) {'//NL// &
    &'  uint c, j, h = N / 2;'//NL// &
    &'  if (r <= q4) { c = 0; j = r; } else if (r <= h) { c = 2; j = h - r; }'//NL// &
    &'  else if (r < h + q4) { c = 3; j = r - h; } else { c = 1; j = N - r; }'//NL// &
    &'  return (c * NJP_ + j) * W + p;'//NL// &
    &'}'//NL

! each pair's drawn rotation and its loss, and its least loss: dist[t][r], irot[t][r], low[t][r]
character(len=*), parameter :: RTAIL_SRC = &
    &'const uint T = dims[0], R = dims[1], NPT = dims[3], NJ = dims[4], NM = dims[5], NROT = dims[6];'//NL// &
    &'const uint tg = threadgroup_position_in_grid.x;'//NL// &
    &'const uint npb = R / NC, pb = tg % npb, t = tg / npb;'//NL// &
    &'if (t >= NPT) return;'//NL// &
    &'const uint lid = thread_index_in_threadgroup, nth = threads_per_threadgroup.x;'//NL// &
    &'const uint sg = simdgroup_index_in_threadgroup, lane = thread_index_in_simdgroup, nsg = nth / 32;'//NL// &
    &'const size_t row = 2 * size_t(R) * T;'//NL// &
    &'const device float* S = spec + size_t(t) * 2 * R + pb * NC;'//NL// &
    &'threadgroup float Y[4*NJP*NC];'//NL// &
    &'simdgroup_float8x8 acc[4][2][NC/8];'//NL// &
    &'for (uint c = 0; c < 4; ++c) for (uint i = 0; i < 2; ++i) for (uint p = 0; p < NC/8; ++p) acc[c][i][p] = simdgroup_float8x8(0.0f);'//NL// &
    &'for (uint m = 0; m < NM; m += 8) {'//NL// &
    &'  for (uint c = 0; c < 4; ++c) {'//NL// &
    &'    simdgroup_float8x8 w[2], x[NC/8];'//NL// &
    &'    for (uint i = 0; i < 2; ++i) simdgroup_load(w[i], tab + (c*NJP + sg*16 + i*8)*NM + m, NM);'//NL// &
    &'    const device float* s = S + (2*m + (c & 1)) * row + (c >= 2 ? R : 0);'//NL// &
    &'    for (uint p = 0; p < NC/8; ++p) simdgroup_load(x[p], s + p*8, 2*row);'//NL// &
    &'    for (uint i = 0; i < 2; ++i) for (uint p = 0; p < NC/8; ++p)'//NL// &
    &'      simdgroup_multiply_accumulate(acc[c][i][p], w[i], x[p], acc[c][i][p]);'//NL// &
    &'  }'//NL// &
    &'}'//NL// &
    &'for (uint c = 0; c < 4; ++c) for (uint i = 0; i < 2; ++i) for (uint p = 0; p < NC/8; ++p)'//NL// &
    &'  simdgroup_store(acc[c][i][p], Y + (c*NJP + sg*16 + i*8)*NC + p*8, NC);'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'for (uint i = lid; i < NJ * NC; i += nth) {'//NL// &
    &'  float ee = Y[i], eo = Y[NJP*NC + i], oe = Y[2*NJP*NC + i], oo = Y[3*NJP*NC + i];'//NL// &
    &'  float a = ee + eo, s = oe + oo, u = ee - eo, v = oe - oo;'//NL// &
    &'  Y[i] = a - s; Y[NJP*NC + i] = a + s; Y[2*NJP*NC + i] = u + v; Y[3*NJP*NC + i] = u - v;'//NL// &
    &'}'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'const uint q4 = NROT / 4;'//NL// &
    &'const float rn = pq[t*NQ], kt = rn * pq[t*NQ+1];'//NL// &
    &'for (uint p = sg; p < NC; p += nsg) {'//NL// &
    &'  const uint e = t*R + pb*NC + p;'//NL// &
    &'  float v[NV], w[NV], sv[NV];'//NL// &
    &'  float lo = INFINITY;'//NL// &
    &'  for (uint c = 0; c < NV; ++c) { uint r = c*32 + lane; v[c] = r < NROT ? Y[row_at(r, p, NJP, NC, q4, NROT)] : INFINITY; lo = min(lo, v[c]); }'//NL// &
    &'  lo = simd_min(lo);'//NL// &
    &'  float tot = 0.0f;'//NL// &
    &'  for (uint c = 0; c < NV; ++c) { float a = (v[c] - lo) * kt; w[c] = a < 80.0f ? metal::exp(-a) : 0.0f; sv[c] = simd_sum(w[c]); tot += sv[c]; }'//NL// &
    &'  const float tgt = max(u[e] * tot, 1.17549435e-38f);'//NL// &
    &'  float cum = 0.0f; uint pick = NROT;'//NL// &
    &'  for (uint c = 0; c < NV; ++c) {'//NL// &
    &'    if (cum + sv[c] >= tgt) {'//NL// &
    &'      float pre = cum + simd_prefix_inclusive_sum(w[c]);'//NL// &
    &'      pick = simd_min(w[c] > 0.0f && pre >= tgt ? c*32 + lane : NROT);'//NL// &
    &'      if (pick < NROT) break;'//NL// &
    &'    }'//NL// &
    &'    cum += sv[c];'//NL// &
    &'  }'//NL// &
    &'  if (pick >= NROT) for (uint c = 0; c < NV; ++c) { uint f = simd_min(v[c] == lo ? c*32 + lane : NROT); if (f < NROT) { pick = f; break; } }'//NL// &
    &'  if (lane == 0) {'//NL// &
    &'    bool ok = pick < NROT && isfinite(lo) && u[e] >= 0.0f;'//NL// &
    &'    dist[e] = ok ? 1.0f + rn * Y[row_at(pick, p, NJP, NC, q4, NROT)] : INFINITY;'//NL// &
    &'    irot[e] = ok ? int(pick) + 1 : 1;'//NL// &
    &'    low[e] = ok ? 1.0f + rn * lo : INFINITY;'//NL// &
    &'  }'//NL// &
    &'}'//NL

! the same of a ring too large for a group's memory: the quarter turn in two halves, each made in turn. A row in the order
! of its rotations is eight runs, a half's four parts; the first two passes take each half's least loss and its runs'
! masses, the draw falls in a run of the half in hand after the second or the third. A pair is drawn by a group of 32
! threads of its own: a block holds at least NC of them
character(len=*), parameter :: RTAIL_WIDE_SRC = &
    &'const uint T = dims[0], R = dims[1], NPT = dims[3], NM = dims[5], NROT = dims[6];'//NL// &
    &'const uint tg = threadgroup_position_in_grid.x;'//NL// &
    &'const uint npb = R / NC, pb = tg % npb, t = tg / npb;'//NL// &
    &'if (t >= NPT) return;'//NL// &
    &'const uint lid = thread_index_in_threadgroup, nth = threads_per_threadgroup.x;'//NL// &
    &'const uint sg = simdgroup_index_in_threadgroup, lane = thread_index_in_simdgroup;'//NL// &
    &'const size_t row = 2 * size_t(R) * T;'//NL// &
    &'const device float* S = spec + size_t(t) * 2 * R + pb * NC;'//NL// &
    &'const uint NJH = NJP / 2, NCH = NJH / 32, q4 = NROT / 4, h = NROT / 2;'//NL// &
    &'const uint p = min(sg, uint(NC - 1)), e = t*R + pb*NC + p;'//NL// &
    &'const float rn = pq[t*NQ], kt = rn * pq[t*NQ+1];'//NL// &
    &'const uint OH[8] = {0, 1, 1, 0, 0, 1, 1, 0}, OK[8] = {0, 0, 1, 1, 2, 2, 3, 3}, PART[4] = {0, 2, 3, 1};'//NL// &
    &'threadgroup float Y[4*NJH*NC];'//NL// &
    &'float lo2[2] = {INFINITY, INFINITY}, seg[2][4], tl = 0.0f, vp = INFINITY;'//NL// &
    &'uint rlo[2] = {NROT, NROT}, pick = NROT, hs = 2, ks = 0;'//NL// &
    &'for (uint pass = 0; pass < 3; ++pass) {'//NL// &
    &'  const uint jh = pass == 1 ? 1u : 0u, j0 = jh * NJH;'//NL// &
    &'  simdgroup_float8x8 acc[4][2];'//NL// &
    &'  for (uint c = 0; c < 4; ++c) for (uint i = 0; i < 2; ++i) acc[c][i] = simdgroup_float8x8(0.0f);'//NL// &
    &'  for (uint m = 0; m < NM; m += 8) for (uint c = 0; c < 4; ++c) {'//NL// &
    &'    simdgroup_float8x8 w[2], x;'//NL// &
    &'    for (uint i = 0; i < 2; ++i) simdgroup_load(w[i], tab + (c*NJP + j0 + sg*16 + i*8)*NM + m, NM);'//NL// &
    &'    simdgroup_load(x, S + (2*m + (c & 1)) * row + (c >= 2 ? R : 0), 2*row);'//NL// &
    &'    for (uint i = 0; i < 2; ++i) simdgroup_multiply_accumulate(acc[c][i], w[i], x, acc[c][i]);'//NL// &
    &'  }'//NL// &
    &'  for (uint c = 0; c < 4; ++c) for (uint i = 0; i < 2; ++i) simdgroup_store(acc[c][i], Y + (c*NJH + sg*16 + i*8)*NC, NC);'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  for (uint i = lid; i < NJH * NC; i += nth) {'//NL// &
    &'    float ee = Y[i], eo = Y[NJH*NC + i], oe = Y[2*NJH*NC + i], oo = Y[3*NJH*NC + i];'//NL// &
    &'    float a = ee + eo, s = oe + oo, u = ee - eo, v = oe - oo;'//NL// &
    &'    Y[i] = a - s; Y[NJH*NC + i] = a + s; Y[2*NJH*NC + i] = u + v; Y[3*NJH*NC + i] = u - v;'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  if (sg < NC) {'//NL// &
    &'    float v[4][NCH]; uint rot[4][NCH];'//NL// &
    &'    for (uint k = 0; k < 4; ++k) for (uint c = 0; c < NCH; ++c) {'//NL// &
    &'      const uint tt = c*32 + lane, jj = (k & 1) ? NJH - 1 - tt : tt, j = j0 + jj;'//NL// &
    &'      const bool in = k == 0 ? j <= q4 : k == 1 ? j < q4 : k == 2 ? (j >= 1 && j < q4) : (j >= 1 && j <= q4);'//NL// &
    &'      rot[k][c] = in ? (k == 0 ? j : k == 1 ? h - j : k == 2 ? h + j : NROT - j) : NROT;'//NL// &
    &'      v[k][c] = in ? Y[(PART[k]*NJH + jj)*NC + p] : INFINITY;'//NL// &
    &'    }'//NL// &
    &'    if (pass < 2) {'//NL// &
    &'      float lo = INFINITY;'//NL// &
    &'      for (uint k = 0; k < 4; ++k) for (uint c = 0; c < NCH; ++c) lo = min(lo, v[k][c]);'//NL// &
    &'      lo = simd_min(lo);'//NL// &
    &'      uint rm = NROT;'//NL// &
    &'      for (uint k = 0; k < 4; ++k) for (uint c = 0; c < NCH; ++c) if (v[k][c] == lo) rm = min(rm, rot[k][c]);'//NL// &
    &'      lo2[jh] = lo; rlo[jh] = simd_min(rm);'//NL// &
    &'      for (uint k = 0; k < 4; ++k) {'//NL// &
    &'        float sk = 0.0f;'//NL// &
    &'        for (uint c = 0; c < NCH; ++c) { float a = (v[k][c] - lo) * kt; sk += simd_sum(a < 80.0f ? metal::exp(-a) : 0.0f); }'//NL// &
    &'        seg[jh][k] = sk;'//NL// &
    &'      }'//NL// &
    &'    }'//NL// &
    &'    if (pass == 1) {'//NL// &
    &'      const float lo = min(lo2[0], lo2[1]);'//NL// &
    &'      float f[2];'//NL// &
    &'      for (uint i = 0; i < 2; ++i) { float a = (lo2[i] - lo) * kt; f[i] = a < 80.0f ? metal::exp(-a) : 0.0f; }'//NL// &
    &'      float tot = 0.0f;'//NL// &
    &'      for (uint i = 0; i < 8; ++i) tot += seg[OH[i]][OK[i]] * f[OH[i]];'//NL// &
    &'      const float tgt = max(u[e] * tot, 1.17549435e-38f);'//NL// &
    &'      float cum = 0.0f;'//NL// &
    &'      for (uint i = 0; i < 8; ++i) {'//NL// &
    &'        const float sk = seg[OH[i]][OK[i]] * f[OH[i]];'//NL// &
    &'        if (sk > 0.0f && cum + sk >= tgt) { hs = OH[i]; ks = OK[i]; tl = min((tgt - cum) / f[hs], seg[hs][ks]); break; }'//NL// &
    &'        cum += sk;'//NL// &
    &'      }'//NL// &
    &'    }'//NL// &
    &'    if (pass >= 1 && hs == jh) {'//NL// &
    &'      float cum = 0.0f;'//NL// &
    &'      for (uint c = 0; c < NCH; ++c) {'//NL// &
    &'        const float a = (v[ks][c] - lo2[hs]) * kt, w = a < 80.0f ? metal::exp(-a) : 0.0f, sv = simd_sum(w);'//NL// &
    &'        if (cum + sv >= tl) {'//NL// &
    &'          const float pre = cum + simd_prefix_inclusive_sum(w);'//NL// &
    &'          pick = simd_min(w > 0.0f && pre >= tl ? rot[ks][c] : NROT);'//NL// &
    &'          if (pick < NROT) { vp = simd_min(rot[ks][c] == pick ? v[ks][c] : INFINITY); break; }'//NL// &
    &'        }'//NL// &
    &'        cum += sv;'//NL// &
    &'      }'//NL// &
    &'      hs = 2;'//NL// &
    &'    }'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'}'//NL// &
    &'if (sg < NC && lane == 0) {'//NL// &
    &'  const float lo = min(lo2[0], lo2[1]);'//NL// &
    &'  if (pick >= NROT) { pick = lo2[0] < lo2[1] ? rlo[0] : lo2[1] < lo2[0] ? rlo[1] : min(rlo[0], rlo[1]); vp = lo; }'//NL// &
    &'  const bool ok = pick < NROT && isfinite(lo) && u[e] >= 0.0f;'//NL// &
    &'  dist[e] = ok ? 1.0f + rn * vp : INFINITY;'//NL// &
    &'  irot[e] = ok ? int(pick) + 1 : 1;'//NL// &
    &'  low[e] = ok ? 1.0f + rn * lo : INFINITY;'//NL// &
    &'}'//NL

! the sort of n2 values V with their places I, in place: rising, the lower place first of equals
character(len=*), parameter :: SORT_BODY = &
    &'for (uint k = 2; k <= n2; k <<= 1) for (uint j = k >> 1; j > 0; j >>= 1) {'//NL// &
    &'  for (uint i = lid; i < n2/2; i += nth) {'//NL// &
    &'    uint lo = ((i / j) * 2 * j) + (i % j);'//NL// &
    &'    uint hi = (j == (k >> 1)) ? ((i / j) * 2 * j + 2 * j - 1 - (i % j)) : lo + j;'//NL// &
    &'    float a = V[lo], b = V[hi]; ushort ia = I[lo], ib = I[hi];'//NL// &
    &'    if (b < a || (b == a && ib < ia)) { V[lo] = b; V[hi] = a; I[lo] = ib; I[hi] = ia; }'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'}'//NL
! a particle's references of one state by rising drawn loss, a chunk of NS references at a time (ord, from 0 within
! the state, each chunk's stretch sorted), the chunk's least loss and its mass exp(-(loss - least) T):
! stat[particle][state][chunk] of two
character(len=*), parameter :: POOLSORT_SRC = &
    &'const uint R = dims[1], NPT = dims[3], NSP = dims[9], NST = dims[10];'//NL// &
    &'const uint g = threadgroup_position_in_grid.x, q = g / (NST * NCH), s = (g / NCH) % NST, off = (g % NCH) * NS;'//NL// &
    &'const uint lid = thread_index_in_threadgroup, nth = threads_per_threadgroup.x;'//NL// &
    &'const uint sg = simdgroup_index_in_threadgroup, lane = thread_index_in_simdgroup, nsg = nth / 32;'//NL// &
    &'if (q >= NPT) return;'//NL// &
    &'threadgroup float V[NS]; threadgroup ushort I[NS]; threadgroup float B32[NS/32];'//NL// &
    &'const uint n2 = NS, n = NSP > off ? min(uint(NS), NSP - off) : 0u;'//NL// &
    &'const size_t at = size_t(q) * R + s * NSP + off;'//NL// &
    &'for (uint i = lid; i < NS; i += nth) { V[i] = i < n ? dist[at + i] : INFINITY; I[i] = ushort(i); }'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &SORT_BODY// &
    &'for (uint i = lid; i < n; i += nth) ord[at + i] = int(off + I[i]);'//NL// &
    &'const float tt = pq[q*NQ+1], v0 = V[0];'//NL// &
    &'for (uint c = sg; c < NS/32; c += nsg) { float v = V[c*32 + lane]; float sm = simd_sum(isfinite(v) ? metal::exp(-(v - v0) * tt) : 0.0f); if (lane == 0) B32[c] = sm; }'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'if (lid == 0) { float tot = 0.0f; for (uint c = 0; c < NS/32; ++c) tot += B32[c]; stat[2*g] = v0; stat[2*g+1] = tot; }'//NL
! a particle's pool: the references by rising loss over all states that hold 0.99 of the row's mass, at least MINP;
! with several states that count divided over them, each state's best; never more a state than the references with a
! row in every state, nor than a chunk of the sort. The sorted chunks are merged, the lower place first of equals.
! pool[particle][rank] the references from 0, a state after the other; npool[particle][state] a state's count
character(len=*), parameter :: POOLCOUNT_SRC = &
    &'const uint R = dims[1], NPT = dims[3], R0 = dims[7], MINP = dims[8], NSP = dims[9], NST = dims[10];'//NL// &
    &'const uint q = thread_position_in_grid.x, NH = NST * NCH;'//NL// &
    &'for (uint s = 0; s < NST; ++s) npool[q*NST + s] = 0;'//NL// &
    &'if (q >= NPT) return;'//NL// &
    &'const float tt = pq[q*NQ+1];'//NL// &
    &'float v0 = INFINITY;'//NL// &
    &'for (uint h = 0; h < NH; ++h) v0 = min(v0, stat[2*(q*NH + h)]);'//NL// &
    &'if (!isfinite(v0)) return;'//NL// &
    &'float tot = 0.0f;'//NL// &
    &'for (uint h = 0; h < NH; ++h) { float a = stat[2*(q*NH + h)]; if (isfinite(a)) tot += stat[2*(q*NH + h) + 1] * metal::exp(-(a - v0) * tt); }'//NL// &
    &'const float tgt = 0.99f * tot;'//NL// &
    &'uint at[NSTMAX*NCH];'//NL// &
    &'for (uint h = 0; h < NH; ++h) at[h] = 0;'//NL// &
    &'float cum = 0.0f; uint n = 0;'//NL// &
    &'while (n < R0) {'//NL// &
    &'  float best = INFINITY; uint hb = 0;'//NL// &
    &'  for (uint h = 0; h < NH; ++h) {'//NL// &
    &'    const uint s = h / NCH, off = (h % NCH) * NS;'//NL// &
    &'    if (off + at[h] < min(NSP, off + uint(NS))) {'//NL// &
    &'      float v = dist[size_t(q)*R + s*NSP + uint(ord[size_t(q)*R + s*NSP + off + at[h]])];'//NL// &
    &'      if (v < best) { best = v; hb = h; }'//NL// &
    &'    }'//NL// &
    &'  }'//NL// &
    &'  if (!isfinite(best)) break;'//NL// &
    &'  cum += metal::exp(-(best - v0) * tt); at[hb] += 1; n += 1;'//NL// &
    &'  if (cum >= tgt) break;'//NL// &
    &'}'//NL// &
    &'uint nf = NSP;'//NL// &
    &'for (uint s = 0; s < NST; ++s) {'//NL// &
    &'  uint c = 0;'//NL// &
    &'  for (uint j = 0; j < NSP; ++j) c += isfinite(dist[size_t(q)*R + s*NSP + j]) ? 1u : 0u;'//NL// &
    &'  nf = min(nf, c);'//NL// &
    &'}'//NL// &
    &'const uint ncand = min(R0, max(n, MINP));'//NL// &
    &'const uint nblk = min(min(NST > 1 ? min(NSP, (ncand + NST - 1) / NST) : ncand, nf), uint(NS));'//NL// &
    &'for (uint s = 0; s < NST; ++s) {'//NL// &
    &'  npool[q*NST + s] = int(nblk);'//NL// &
    &'  for (uint c = 0; c < NCH; ++c) at[s*NCH + c] = 0;'//NL// &
    &'  for (uint j = 0; j < nblk; ++j) {'//NL// &
    &'    float best = INFINITY; uint cb = 0, rb = 0;'//NL// &
    &'    for (uint c = 0; c < NCH; ++c) {'//NL// &
    &'      const uint off = c * NS;'//NL// &
    &'      if (off + at[s*NCH + c] < min(NSP, off + uint(NS))) {'//NL// &
    &'        const uint r = uint(ord[size_t(q)*R + s*NSP + off + at[s*NCH + c]]);'//NL// &
    &'        const float v = dist[size_t(q)*R + s*NSP + r];'//NL// &
    &'        if (v < best) { best = v; cb = c; rb = r; }'//NL// &
    &'      }'//NL// &
    &'    }'//NL// &
    &'    at[s*NCH + cb] += 1;'//NL// &
    &'    pool[size_t(q)*R + s*nblk + j] = int(s*NSP + rb);'//NL// &
    &'  }'//NL// &
    &'}'//NL

! ---------------------------------------------------------------- the screen, a chunk of particles
! part (4, QCAP): the particle in its tile (-1: none), its first block, its pool over all states, its pool a state;
! blk (4, nblk): the chunk's particle (-1: none), its particle in the tile, its first rank in the pool, the block's pairs

! the particles' copies over the truncated domain of the screen's band: out[entry][qc][m]
character(len=*), parameter :: COPIES_SRC = &
    &'const uint S = dims[0], PF = dims[1], NK = dims[2], NKB = dims[3], NB = dims[4], NM = dims[5];'//NL// &
    &'const uint tg = threadgroup_position_in_grid.x;'//NL// &
    &'const uint nmb = S / NC;'//NL// &
    &'const uint mb = tg % nmb, k = (tg / nmb) % NKB, qc = tg / (nmb * NKB);'//NL// &
    &'const int qt = part[4*qc];'//NL// &
    &'if (qt < 0) return;'//NL// &
    &'const uint lid = thread_index_in_threadgroup, nth = threads_per_threadgroup.x;'//NL// &
    &'const uint sg = simdgroup_index_in_threadgroup;'//NL// &
    &'const uint h = PF / 2;'//NL// &
    &'const device float2* X = (const device float2*)x + (size_t(qt) * NK + k) * PF;'//NL// &
    &'const device float2* A = (const device float2*)ang + k * PF;'//NL// &
    &'const float2 c0 = float2(cen[2*qc], cen[2*qc+1]);'//NL// &
    &'threadgroup float F[4/NH][NJO][NC];'//NL// &
    &'const uint m0 = sg * 16;'//NL// &
    &'for (uint hp = 0; hp < NH; ++hp) {'//NL// &
    &'  for (uint i = lid; i < NJP * NC; i += nth) {'//NL// &
    &'    uint m = i % NC, j = i / NC;'//NL// &
    &'    float4 f = float4(0.0f);'//NL// &
    &'    if (j <= h) {'//NL// &
    &'      const float4 s4 = ((const device float4*)shm)[mb * NC + m];'//NL// &
    &'      float2 s = float2(s4.x, s4.y) + c0;'//NL// &
    &'      float2 v = float2(0.0f), w = float2(0.0f);'//NL// &
    &'      if (j < PF) { float a = dot(A[j], s); float c, sn = metal::sincos(a, c); float2 z = X[j];'//NL// &
    &'        v = float2(z.x*c + z.y*sn, z.y*c - z.x*sn); }'//NL// &
    &'      uint jm = PF - j;'//NL// &
    &'      if (j > 0 && jm != j) { float a = dot(A[jm], s); float c, sn = metal::sincos(a, c); float2 z = X[jm];'//NL// &
    &'        w = float2(z.x*c + z.y*sn, z.y*c - z.x*sn); }'//NL// &
    &'      f = 2.0f * float4(v.x + w.x, v.y - w.y, v.x - w.x, v.y + w.y);'//NL// &
    &'    }'//NL// &
    &'    for (uint c = 0; c < 4/NH; ++c) F[c][j][m] = f[hp + c*NH];'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  simdgroup_float8x8 acc[4/NH][2][NC/8];'//NL// &
    &'  for (uint c = 0; c < 4/NH; ++c) for (uint i = 0; i < 2; ++i) for (uint p = 0; p < NC/8; ++p) acc[c][i][p] = simdgroup_float8x8(0.0f);'//NL// &
    &'  if (2 * m0 < NB && k >= uint(kmin[min(2 * m0, NB - 1)])) {'//NL// &
    &'    for (uint j = 0; j < NJP; j += 8) for (uint c = 0; c < 4/NH; ++c) {'//NL// &
    &'      simdgroup_float8x8 w[2], f[NC/8];'//NL// &
    &'      for (uint i = 0; i < 2; ++i) simdgroup_load(w[i], tab + ((hp + c*NH)*NJP + j)*NM + m0 + i*8, NM, ulong2(0), true);'//NL// &
    &'      for (uint p = 0; p < NC/8; ++p) simdgroup_load(f[p], &F[c][j][p*8], NC);'//NL// &
    &'      for (uint i = 0; i < 2; ++i) for (uint p = 0; p < NC/8; ++p)'//NL// &
    &'        simdgroup_multiply_accumulate(acc[c][i][p], w[i], f[p], acc[c][i][p]);'//NL// &
    &'    }'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  for (uint c = 0; c < 4/NH; ++c) for (uint i = 0; i < 2; ++i) for (uint p = 0; p < NC/8; ++p)'//NL// &
    &'    simdgroup_store(acc[c][i][p], &F[c][m0 + i*8][p*8], NC);'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  for (uint i = lid; i < NB * NC; i += nth) {'//NL// &
    &'    uint m = i % NC, b = i / NC, k0 = uint(kmin[b]);'//NL// &
    &'    if (k < k0 || (NH == 2 && (b & 1) != hp)) continue;'//NL// &
    &'    float2 z = (b & 1) ? float2(F[3/NH][b/2][m], F[1/NH][b/2][m]) : float2(F[0][b/2][m], -F[2/NH][b/2][m]);'//NL// &
    &'    ((device float2*)out)[(size_t(uint(koff[b]) + k - k0) * QCAP + qc) * S + mb * NC + m] = z;'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'}'//NL

! the power term of each pooled pair, the same for every copy: pw[pair][bb]
character(len=*), parameter :: PSUM_SRC = &
    &'const uint NK = dims[2], NKB = dims[3], EH = dims[6], E1 = dims[7], R = dims[8], T = dims[10], NKH = dims[11];'//NL// &
    &'const uint e = thread_position_in_grid.x, bb = e % NPB, P = e / NPB, bl = P / RN, i = P % RN;'//NL// &
    &'if (bl >= dims[9]) return;'//NL// &
    &'if (blk[4*bl] < 0 || i >= uint(blk[4*bl+3])) return;'//NL// &
    &'const uint q = uint(blk[4*bl+1]), r = uint(ord[q*R + uint(blk[4*bl+2]) + i]);'//NL// &
    &'const device float2* G = (const device float2*)gh + size_t(r) * EH + E1 + bb * NKH;'//NL// &
    &'const device float2* W = (const device float2*)pp + (bb * NK) * T + q;'//NL// &
    &'float2 s = float2(0.0f);'//NL// &
    &'for (uint k = 0; k < NKB; ++k) { float2 a = W[k*T], g = G[k]; s += float2(a.x*g.x - a.y*g.y, a.x*g.y + a.y*g.x); }'//NL// &
    &'((device float2*)pw)[e] = s;'//NL

! the rows' sums: spec[b][pair][re|im][m]
character(len=*), parameter :: SSUMS_SRC = &
    &'const uint S = dims[0], EH = dims[6], R = dims[8], NBLK = dims[9];'//NL// &
    &'const uint ncb = (S + CB - 1) / CB;'//NL// &
    &'const uint tg = threadgroup_position_in_grid.x;'//NL// &
    &'const uint cb = tg % ncb, bl = (tg / ncb) % NBLK, b = tg / (ncb * NBLK);'//NL// &
    &'const int qi = blk[4*bl];'//NL// &
    &'if (qi < 0) return;'//NL// &
    &'const uint qc = uint(qi), q = uint(blk[4*bl+1]), fr = uint(blk[4*bl+2]), np = uint(blk[4*bl+3]);'//NL// &
    &'const uint k0 = uint(koff[b]), K = uint(koff[b+1]) - k0, g0 = uint(gs[b]);'//NL// &
    &'const uint lid = thread_index_in_threadgroup, nth = threads_per_threadgroup.x;'//NL// &
    &'const uint sg = simdgroup_index_in_threadgroup;'//NL// &
    &'const uint SGN = RN / 8;'//NL// &
    &'const uint sm = sg / SGN, sn = sg % SGN;'//NL// &
    &'const bool live = cb * CB + sm * 16 < S;'//NL// &
    &'const device float2* PC = (const device float2*)pc;'//NL// &
    &'const device float2* G = (const device float2*)gh;'//NL// &
    &'threadgroup uint rr[RN];'//NL// &
    &'for (uint i = lid; i < RN; i += nth) rr[i] = i < np ? uint(ord[q*R + fr + i]) : 0u;'//NL// &
    &'threadgroup float A[CB*16];'//NL// &
    &'threadgroup float B[16*2*RN];'//NL// &
    &'simdgroup_float8x8 acc[2][2];'//NL// &
    &'for (uint m = 0; m < 2; ++m) for (uint n = 0; n < 2; ++n) acc[m][n] = simdgroup_float8x8(0.0f);'//NL// &
    &'for (uint kc = 0; kc < K; kc += 8) {'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  for (uint i = lid; i < CB*8; i += nth) {'//NL// &
    &'    uint t = i % CB, k = i / CB;'//NL// &
    &'    float2 v = (kc + k < K && cb*CB + t < S) ? PC[(size_t(k0 + kc + k) * QCAP + qc) * S + cb * CB + t] : float2(0.0f);'//NL// &
    &'    A[t*16 + 2*k] = v.x; A[t*16 + 2*k + 1] = v.y;'//NL// &
    &'  }'//NL// &
    &'  for (uint i = lid; i < RN*8; i += nth) {'//NL// &
    &'    uint k = i % 8, r = i / 8;'//NL// &
    &'    float2 v = (kc + k < K && r < np) ? G[size_t(rr[r]) * EH + g0 + kc + k] : float2(0.0f);'//NL// &
    &'    B[(2*k)*2*RN + r] = v.x;  B[(2*k)*2*RN + RN + r] = v.y;'//NL// &
    &'    B[(2*k+1)*2*RN + r] = -v.y; B[(2*k+1)*2*RN + RN + r] = v.x;'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  if (live) for (uint c = 0; c < 2; ++c) {'//NL// &
    &'    simdgroup_float8x8 a0, a1, b0, b1;'//NL// &
    &'    simdgroup_load(a0, A + (sm*2)*8*16 + c*8, 16);'//NL// &
    &'    simdgroup_load(a1, A + (sm*2+1)*8*16 + c*8, 16);'//NL// &
    &'    simdgroup_load(b0, B + c*8*2*RN + (sn*2)*8, 2*RN);'//NL// &
    &'    simdgroup_load(b1, B + c*8*2*RN + (sn*2+1)*8, 2*RN);'//NL// &
    &'    simdgroup_multiply_accumulate(acc[0][0], a0, b0, acc[0][0]);'//NL// &
    &'    simdgroup_multiply_accumulate(acc[0][1], a0, b1, acc[0][1]);'//NL// &
    &'    simdgroup_multiply_accumulate(acc[1][0], a1, b0, acc[1][0]);'//NL// &
    &'    simdgroup_multiply_accumulate(acc[1][1], a1, b1, acc[1][1]);'//NL// &
    &'  }'//NL// &
    &'}'//NL// &
    &'if (!live) return;'//NL// &
    &'for (uint m = 0; m < 2; ++m) for (uint n = 0; n < 2; ++n) {'//NL// &
    &'  uint col = (sn*2+n)*8;'//NL// &
    &'  uint ri = col / RN, r = col % RN;'//NL// &
    &'  device float* o = spec + (((size_t(b) * NBLK + bl) * RN + r) * 2 + ri) * S + cb * CB + (sm*2+m)*8;'//NL// &
    &'  simdgroup_store(acc[m][n], o, 2*S, ulong2(0), true);'//NL// &
    &'}'//NL

! one pair: its rows at every JS-th rotation over all copies, the mode under the cell's weight and the prior, the spread of the
! shift: res[pair] of eight: the mode's loss, copy, rotation (0 based, of the full grid), width
! shm (4, S): shift x, y, log of the cell's area, log of its multiplicity (padding: area -inf); pq: see NQ
character(len=*), parameter :: STAIL_SRC = &
    &'const uint S = dims[0], NBLK = dims[9], NJ = dims[12], NM = dims[13], NROT = dims[14], IQ = dims[15];'//NL// &
    &'const uint P = threadgroup_position_in_grid.x, bl = P / RN, i = P % RN;'//NL// &
    &'if (blk[4*bl] < 0 || i >= uint(blk[4*bl+3])) return;'//NL// &
    &'const uint q = uint(blk[4*bl+1]);'//NL// &
    &'const uint lid = thread_index_in_threadgroup, nth = threads_per_threadgroup.x;'//NL// &
    &'const uint sg = simdgroup_index_in_threadgroup, nsg = nth / 32;'//NL// &
    &'const size_t row = 2 * size_t(S) * RN * NBLK;'//NL// &
    &'const device float* Z = spec + size_t(P) * 2 * S;'//NL// &
    &'const device float2* PW = (const device float2*)pw + P * NPB;'//NL// &
    &'const float rn = pq[q*NQ+IQ], T = pq[q*NQ+IQ+1], TP = pq[q*NQ+IQ+2], pri = pq[q*NQ+IQ+3];'//NL// &
    &'const float2 c0 = float2(cen[2*blk[4*bl]], cen[2*blk[4*bl]+1]);'//NL// &
    &'threadgroup float PE[NJP], PO[NJP];'//NL// &
    &'for (uint j = lid; j < NJ; j += nth) {'//NL// &
    &'  float e = 0.0f, o = 0.0f;'//NL// &
    &'  for (uint bb = 0; bb < min(uint(NPB), NM); ++bb) { e += tab[j*NM + bb] * PW[bb].x; o += tab[(2*NJP + j)*NM + bb] * PW[bb].y; }'//NL// &
    &'  PE[j] = e; PO[j] = o;'//NL// &
    &'}'//NL// &
    &'threadgroup float Y[4][NJP/JH][NC];'//NL// &
    &'threadgroup float4 M[NJP/16]; threadgroup float4 W[NJP/16]; threadgroup float L[NJP/16];'//NL// &
    &'float4 best = float4(INFINITY, 0.0f, 0.0f, 0.0f); float base = INFINITY; float4 mom = float4(0.0f);'//NL// &
    &'const uint nsl = nth / NC, p = lid % NC, sl = lid / NC, h = NROT / 2;'//NL// &
    &'for (uint mb = 0; mb < S / NC; ++mb) for (uint jh = 0; jh < JH; ++jh) {'//NL// &
    &'  const uint j0 = jh * (NJP/JH);'//NL// &
    &'  simdgroup_float8x8 acc[4][2][NC/8];'//NL// &
    &'  for (uint c = 0; c < 4; ++c) for (uint j = 0; j < 2; ++j) for (uint u = 0; u < NC/8; ++u) acc[c][j][u] = simdgroup_float8x8(0.0f);'//NL// &
    &'  for (uint m = 0; m < NM; m += 8) for (uint c = 0; c < 4; ++c) {'//NL// &
    &'    simdgroup_float8x8 w[2], x[NC/8];'//NL// &
    &'    for (uint j = 0; j < 2; ++j) simdgroup_load(w[j], tab + (c*NJP + j0 + sg*16 + j*8)*NM + m, NM);'//NL// &
    &'    const device float* s = Z + (2*m + (c & 1)) * row + (c >= 2 ? S : 0) + mb * NC;'//NL// &
    &'    for (uint u = 0; u < NC/8; ++u) simdgroup_load(x[u], s + u*8, 2*row);'//NL// &
    &'    for (uint j = 0; j < 2; ++j) for (uint u = 0; u < NC/8; ++u)'//NL// &
    &'      simdgroup_multiply_accumulate(acc[c][j][u], w[j], x[u], acc[c][j][u]);'//NL// &
    &'  }'//NL// &
    &'  for (uint c = 0; c < 4; ++c) for (uint j = 0; j < 2; ++j) for (uint u = 0; u < NC/8; ++u)'//NL// &
    &'    simdgroup_store(acc[c][j][u], &Y[c][sg*16 + j*8][u*8], NC);'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  const float4 sh = ((const device float4*)shm)[mb * NC + p];'//NL// &
    &'  const float2 sc = float2(sh.x, sh.y) + c0;'//NL// &
    &'  const float ct = sh.z - pri * dot(sc, sc);'//NL// &
    &'  float lo = INFINITY; uint ib = 0;'//NL// &
    &'  for (uint jj = sl; jj < NJP/JH; jj += nsl) {'//NL// &
    &'    const uint j = j0 + jj;'//NL// &
    &'    if (j >= NJ) break;'//NL// &
    &'    float ee = Y[0][jj][p] + PE[j], eo = Y[1][jj][p], oe = Y[2][jj][p] + PO[j], oo = Y[3][jj][p];'//NL// &
    &'    float a = ee + eo, s = oe + oo, u = ee - eo, v = oe - oo;'//NL// &
    &'    float y0 = a - s, y1 = a + s, y2 = u + v, y3 = u - v;'//NL// &
    &'    if (y0 < lo) { lo = y0; ib = j; }'//NL// &
    &'    if (j > 0 && y1 < lo) { lo = y1; ib = NROT - j; }'//NL// &
    &'    if (2 * j < h) { if (y2 < lo) { lo = y2; ib = h - j; } if (j > 0 && y3 < lo) { lo = y3; ib = h + j; } }'//NL// &
    &'  }'//NL// &
    &'  const float l = 1.0f + lo * rn, d0 = l - ct / T, ds = simd_min(d0), ph = simd_min(l - ct / TP);'//NL// &
    &'  const uint who = simd_min(d0 == ds ? uint(thread_index_in_simdgroup) : 99u);'//NL// &
    &'  if (thread_index_in_simdgroup == who) M[sg] = float4(ds, float(mb * NC + p), float(ib), l);'//NL// &
    &'  if (thread_index_in_simdgroup == 0) L[sg] = ph;'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  float phb = L[0];'//NL// &
    &'  for (uint g = 0; g < nsg; ++g) { if (M[g].x < best.x) best = M[g]; phb = min(phb, L[g]); }'//NL// &
    &'  if (isfinite(phb) && (phb - base) * TP < 40.0f) {'//NL// &
    &'    float w = 0.0f;'//NL// &
    &'    for (uint jj = sl; jj < NJP/JH; jj += nsl) {'//NL// &
    &'      const uint j = j0 + jj;'//NL// &
    &'      if (j >= NJ) break;'//NL// &
    &'      float ee = Y[0][jj][p] + PE[j], eo = Y[1][jj][p], oe = Y[2][jj][p] + PO[j], oo = Y[3][jj][p];'//NL// &
    &'      float a = ee + eo, s = oe + oo, u = ee - eo, v = oe - oo;'//NL// &
    &'      float4 e = metal::exp(ct + sh.w - (1.0f - phb + rn * float4(a - s, a + s, u + v, u - v)) * TP);'//NL// &
    &'      w += e.x; if (j > 0) w += e.y; if (2 * j < h) { w += e.z; if (j > 0) w += e.w; }'//NL// &
    &'    }'//NL// &
    &'    float4 t = float4(simd_sum(w), simd_sum(w * sh.x), simd_sum(w * sh.y), simd_sum(w * (sh.x * sh.x + sh.y * sh.y)));'//NL// &
    &'    if (thread_index_in_simdgroup == 0) W[sg] = t;'//NL// &
    &'    threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'    t = float4(0.0f); for (uint g = 0; g < nsg; ++g) t += W[g];'//NL// &
    &'    if (phb < base) { mom = (isfinite(base) ? mom * metal::exp((phb - base) * TP) : float4(0.0f)) + t; base = phb; }'//NL// &
    &'    else mom += t * metal::exp((base - phb) * TP);'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'}'//NL// &
    &'if (lid == 0) {'//NL// &
    &'  float2 mu = float2(mom.y, mom.z) / mom.x;'//NL// &
    &'  res[P*8] = best.w; res[P*8+1] = best.y; res[P*8+2] = best.z * float(JSTEP); res[P*8+3] = mom.x > 0.0f ? metal::sqrt(max(0.0f, mom.w / mom.x - dot(mu, mu))) : 0.0f;'//NL// &
    &'  res[P*8+4] = best.x; res[P*8+5] = mom.x; res[P*8+6] = base; res[P*8+7] = 0.0f;'//NL// &
    &'}'//NL

! a centring particle's centre: the shift of its pool's least loss, drawn in to cmax
character(len=*), parameter :: CENTRE_SRC = &
    &'const uint qc = thread_position_in_grid.x;'//NL// &
    &'float2 c = float2(0.0f);'//NL// &
    &'if (part[4*qc] >= 0) {'//NL// &
    &'  const uint f = uint(part[4*qc+1]) * RN, n = uint(part[4*qc+2]);'//NL// &
    &'  float lo = INFINITY; uint m = 0;'//NL// &
    &'  for (uint i = 0; i < n; ++i) if (res[(f+i)*8] < lo) { lo = res[(f+i)*8]; m = uint(res[(f+i)*8+1]); }'//NL// &
    &'  const float4 s4 = ((const device float4*)shm)[m];'//NL// &
    &'  c = float2(s4.x, s4.y);'//NL// &
    &'  const float len = length(c), cmax = par[0];'//NL// &
    &'  if (len > cmax) c *= cmax / len;'//NL// &
    &'}'//NL// &
    &'cen[2*qc] = c.x; cen[2*qc+1] = c.y;'//NL

! the NPER least losses of each particle's screened pairs of a state: lst[qc][state][k] the pair, -1 past the pool
character(len=*), parameter :: BEST_SRC = &
    &'const uint NST = dims[18], NPER = dims[17];'//NL// &
    &'const uint g = threadgroup_position_in_grid.x, qc = g / NST, s = g % NST;'//NL// &
    &'const uint lid = thread_index_in_threadgroup, nth = threads_per_threadgroup.x;'//NL// &
    &'const int qt = part[4*qc];'//NL// &
    &'const uint n = qt < 0 ? 0u : uint(part[4*qc+3]);'//NL// &
    &'const uint f = qt < 0 ? 0u : uint(part[4*qc+1]) * RN + s * n;'//NL// &
    &'if (n == 0) { for (uint i = lid; i < NPER; i += nth) lst[g*NPER + i] = -1; return; }'//NL// &
    &'threadgroup float V[NS]; threadgroup ushort I[NS];'//NL// &
    &'uint n2 = 2; while (n2 < n) n2 <<= 1;'//NL// &
    &'for (uint i = lid; i < n2; i += nth) { V[i] = i < n ? res[(f+i)*8] : INFINITY; I[i] = ushort(i); }'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &SORT_BODY// &
    &'for (uint i = lid; i < NPER; i += nth) lst[g*NPER + i] = i < n ? int(f + I[i]) : -1;'//NL

! ---------------------------------------------------------------- a tile's terms from particles held on the device
! x (2, PF, NK, T) = -2 w X C and wc (PF, NK, T) = w C^2 for the particles in places sel (from 0, negative: none) of
! pft (2, PF, NKH, :) and ctf (PF, NKH, :); w (NK) the shells' weights
character(len=*), parameter :: TERMS_SRC = &
    &'const int PF = dims[0], NK = dims[1], NKH = dims[2], NT = dims[3];'//NL// &
    &'const int i = int(thread_position_in_grid.x), j = i % PF, k = (i / PF) % NK, t = i / (PF * NK);'//NL// &
    &'if (t >= NT) return;'//NL// &
    &'const int b = sel[t];'//NL// &
    &'float ar = 0.0f, ai = 0.0f, c = 0.0f;'//NL// &
    &'if (b >= 0) {'//NL// &
    &'  const size_t at = size_t(j) + size_t(PF)*(size_t(k) + size_t(NKH)*size_t(b));'//NL// &
    &'  const device float* P = (const device float*)pft;'//NL// &
    &'  c = ctf[at];'//NL// &
    &'  ar = -2.0f*w[k]*c*P[2*at]; ai = -2.0f*w[k]*c*P[2*at + 1];'//NL// &
    &'  c = w[k]*c*c;'//NL// &
    &'}'//NL// &
    &'x[2*size_t(i)] = ar; x[2*size_t(i) + 1] = ai; wc[i] = c;'//NL

! ---------------------------------------------------------------- residuals at grid poses
! a pose and shell: pz (8, poses) the particle's place, its reference, its grid rotation from 0, the reference's
! shift; x (2, PF, NKH, :) and c (PF, NKH, :) the held particles, ref (2, PF, NK, R), ang (2, PF, NK) the phase a pixel
! of shift; res (NK, poses) = sum over the ring of |c Rot(S a) - x|^2 / (2 PF)
character(len=*), parameter :: RESID_SRC = &
    &'const int PF = dims[0], NK = dims[1], NKH = dims[2], NE = dims[3], NROT = 2*PF;'//NL// &
    &'const int i = int(thread_position_in_grid.x), k = i % NK, e = i / NK;'//NL// &
    &'if (e >= NE) return;'//NL// &
    &'const device float* z = pz + 8*e;'//NL// &
    &'const int slot = int(z[0]), r = int(z[1]), irot = int(z[2]);'//NL// &
    &'const device float* X = (const device float*)x + 2*size_t(PF)*(size_t(k) + size_t(NKH)*size_t(slot));'//NL// &
    &'const device float* C = c + size_t(PF)*(size_t(k) + size_t(NKH)*size_t(slot));'//NL// &
    &'const device float* G = (const device float*)ref + 2*size_t(PF)*(size_t(k) + size_t(NK)*size_t(r));'//NL// &
    &'const device float* A = (const device float*)ang + 2*size_t(PF)*size_t(k);'//NL// &
    &'float sum = 0.0f;'//NL// &
    &'for (int p = 0; p < PF; ++p) {'//NL// &
    &'  const int t = (p - irot + 2*NROT) % NROT;'//NL// &
    &'  const bool f = t >= PF;'//NL// &
    &'  const int q = f ? t - PF : t;'//NL// &
    &'  const float arg = A[2*q]*z[3] + A[2*q+1]*z[4];'//NL// &
    &'  float cs, sn = metal::sincos(arg, cs);'//NL// &
    &'  float ar = G[2*q]*cs - G[2*q+1]*sn, ai = G[2*q]*sn + G[2*q+1]*cs;'//NL// &
    &'  if (f) ai = -ai;'//NL// &
    &'  const float dr = C[p]*ar - X[2*p], di = C[p]*ai - X[2*p+1];'//NL// &
    &'  sum += dr*dr + di*di;'//NL// &
    &'}'//NL// &
    &'res[i] = sum / float(NROT);'//NL

! ---------------------------------------------------------------- the fit of a pair at full band by direct sums
! One: nine nodes of step h at five rotations NG times over, the best node's rotation, a least-squares quadratic over the nine. Two, NPASS times:
! value, slope and curvature at three rotations, one bounded step from the best. Then the value at the end. The shift stays within rad.
character(len=*), parameter :: FIT_SRC = &
    &'const uint PF = dims[1], NK = dims[2], NROT = 2 * dims[1], R = dims[8], PN = dims[16];'//NL// &
    &'const uint e = threadgroup_position_in_grid.x, qc = e / PN;'//NL// &
    &'const uint lid = thread_index_in_threadgroup, nth = threads_per_threadgroup.x;'//NL// &
    &'const uint sg = simdgroup_index_in_threadgroup, nsg = nth / 32;'//NL// &
    &'const int P = lst[e];'//NL// &
    &'if (P < 0) { if (lid == 0) { for (uint i = 0; i < 8; ++i) fit[8*e+i] = 0.0f; fit[8*e] = INFINITY; } return; }'//NL// &
    &'const uint q = uint(part[4*qc]), r = uint(ord[q*R + uint(P) - uint(part[4*qc+1]) * RN]);'//NL// &
    &'const uint N = PF * NK;'//NL// &
    &'const device float2* X = (const device float2*)x + size_t(q) * N;'//NL// &
    &'const device float* W = wc + size_t(q) * N;'//NL// &
    &'const device float2* G = (const device float2*)ref + size_t(r) * N;'//NL// &
    &'const device float2* A = (const device float2*)ang;'//NL// &
    &'const float rn = pq[q*NQ+2], h = par[0], rad = par[1], QREACH = par[2], SREACH = par[3];'//NL// &
    &'const float4 s4 = ((const device float4*)shm)[uint(res[P*8+1])];'//NL// &
    &'float2 s = float2(s4.x, s4.y) + float2(cen[2*qc], cen[2*qc+1]);'//NL// &
    &'int jc = int(res[P*8+2]);'//NL// &
    &'threadgroup float T[8][50];'//NL// &
    &'float fin = 0.0f;'//NL// &
    &'float best1 = INFINITY; int bj = jc; float b9[9];'//NL// &
    &'const int half_w = (5 * int(NG) - 1) / 2;'//NL// &
    &'for (int ig = 0; ig < int(NG); ++ig) {'//NL// &
    &'  const int j0 = jc - half_w + 5 * ig;'//NL// &
    &'  float a[5][10];'//NL// &
    &'  for (uint d = 0; d < 5; ++d) for (uint i = 0; i < 10; ++i) a[d][i] = 0.0f;'//NL// &
    &'  for (uint n = lid; n < N; n += nth) {'//NL// &
    &'    uint phi = n % PF, k0 = n - phi;'//NL// &
    &'    float2 ag = A[n], z = X[n]; float w = W[n];'//NL// &
    &'    float c0, sn0 = metal::sincos(dot(ag, s), c0);'//NL// &
    &'    float cu, su = metal::sincos(ag.x * h, cu), cv, sv = metal::sincos(ag.y * h, cv);'//NL// &
    &'    float2 v = float2(z.x*c0 + z.y*sn0, z.y*c0 - z.x*sn0);'//NL// &
    &'    float cc = cu*cv, ss = su*sv, sc = su*cv, cs = cu*sv;'//NL// &
    &'    for (int d = 0; d < 5; ++d) {'//NL// &
    &'      uint t = uint(int(phi) - j0 - d + 4 * int(NROT)) % NROT;'//NL// &
    &'      bool f = t >= PF; float2 g = G[k0 + (f ? t - PF : t)]; if (f) g.y = -g.y;'//NL// &
    &'      float cr = v.x*g.x + v.y*g.y, ci = v.y*g.x - v.x*g.y;'//NL// &
    &'      a[d][0] += w * dot(g, g) + cr; a[d][9] += w * dot(g, g);'//NL// &
    &'      a[d][1] += cr*cu; a[d][2] += cr*cv; a[d][3] += cr*cc; a[d][4] += cr*ss;'//NL// &
    &'      a[d][5] += ci*su; a[d][6] += ci*sv; a[d][7] += ci*sc; a[d][8] += ci*cs;'//NL// &
    &'    }'//NL// &
    &'  }'//NL// &
    &'  for (uint d = 0; d < 5; ++d) for (uint i = 0; i < 10; ++i) { float t = simd_sum(a[d][i]); if (thread_index_in_simdgroup == 0) T[sg][d*10+i] = t; }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  for (int d = 0; d < 5; ++d) {'//NL// &
    &'    float m[10];'//NL// &
    &'    for (uint i = 0; i < 10; ++i) { m[i] = 0.0f; for (uint g = 0; g < nsg; ++g) m[i] += T[g][d*10+i]; }'//NL// &
    &'    float pwr = m[9]; float f9[9];'//NL// &
    &'    f9[4] = m[0];'//NL// &
    &'    f9[5] = pwr + m[1] + m[5]; f9[3] = pwr + m[1] - m[5];'//NL// &
    &'    f9[7] = pwr + m[2] + m[6]; f9[1] = pwr + m[2] - m[6];'//NL// &
    &'    f9[8] = pwr + m[3] - m[4] + m[7] + m[8]; f9[0] = pwr + m[3] - m[4] - m[7] - m[8];'//NL// &
    &'    f9[2] = pwr + m[3] + m[4] + m[7] - m[8]; f9[6] = pwr + m[3] + m[4] - m[7] + m[8];'//NL// &
    &'    float lo = f9[0]; for (uint i = 1; i < 9; ++i) lo = min(lo, f9[i]);'//NL// &
    &'    if (lo < best1) { best1 = lo; bj = j0 + d; for (uint i = 0; i < 9; ++i) b9[i] = f9[i]; }'//NL// &
    &'  }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'}'//NL// &
    &'{'//NL// &
    &'  jc = bj;'//NL// &
    &'  float gx = (b9[2]+b9[5]+b9[8]-b9[0]-b9[3]-b9[6])/6.0f, gy = (b9[6]+b9[7]+b9[8]-b9[0]-b9[1]-b9[2])/6.0f;'//NL// &
    &'  float xx = (b9[0]+b9[2]+b9[3]+b9[5]+b9[6]+b9[8]-2.0f*(b9[1]+b9[4]+b9[7]))/3.0f;'//NL// &
    &'  float yy = (b9[0]+b9[1]+b9[2]+b9[6]+b9[7]+b9[8]-2.0f*(b9[3]+b9[4]+b9[5]))/3.0f;'//NL// &
    &'  float xy = (b9[8]+b9[0]-b9[2]-b9[6])/4.0f;'//NL// &
    &'  float det = xx*yy - xy*xy; float2 dl;'//NL// &
    &'  uint ib = 0; for (uint i = 1; i < 9; ++i) if (b9[i] < b9[ib]) ib = i;'//NL// &
    &'  float2 nd = float2(float(ib % 3) - 1.0f, float(ib / 3) - 1.0f);'//NL// &
    &'  if (det > 0.0f && xx > 0.0f) dl = float2(-(yy*gx - xy*gy), -(xx*gy - xy*gx)) / det; else dl = nd;'//NL// &
    &'  dl = clamp(dl, nd - QREACH, nd + QREACH);'//NL// &
    &'  s += h * dl;'//NL// &
    &'  float len = length(s); if (len > rad) s *= rad / len;'//NL// &
    &'}'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'for (uint pass = 0; pass < NPASS; ++pass) {'//NL// &
    &'  float a[3][6];'//NL// &
    &'  for (uint d = 0; d < 3; ++d) for (uint i = 0; i < 6; ++i) a[d][i] = 0.0f;'//NL// &
    &'  for (uint n = lid; n < N; n += nth) {'//NL// &
    &'    uint phi = n % PF, k0 = n - phi;'//NL// &
    &'    float2 ag = A[n], z = X[n]; float w = W[n];'//NL// &
    &'    float c0, sn0 = metal::sincos(dot(ag, s), c0);'//NL// &
    &'    float2 v = float2(z.x*c0 + z.y*sn0, z.y*c0 - z.x*sn0);'//NL// &
    &'    float3 ah = float3(ag.x*ag.x, ag.x*ag.y, ag.y*ag.y);'//NL// &
    &'    for (int d = 0; d < 3; ++d) {'//NL// &
    &'      uint t = uint(int(phi) - jc - (d - 1) + 2 * int(NROT)) % NROT;'//NL// &
    &'      bool f = t >= PF; float2 g = G[k0 + (f ? t - PF : t)]; if (f) g.y = -g.y;'//NL// &
    &'      float cr = v.x*g.x + v.y*g.y, ci = v.y*g.x - v.x*g.y;'//NL// &
    &'      a[d][0] += w * dot(g, g) + cr; a[d][1] += ci*ag.x; a[d][2] += ci*ag.y;'//NL// &
    &'      a[d][3] -= cr*ah.x; a[d][4] -= cr*ah.y; a[d][5] -= cr*ah.z;'//NL// &
    &'    }'//NL// &
    &'  }'//NL// &
    &'  for (uint d = 0; d < 3; ++d) for (uint i = 0; i < 6; ++i) { float t = simd_sum(a[d][i]); if (thread_index_in_simdgroup == 0) T[sg][d*6+i] = t; }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  float best = INFINITY; int bd = 1; float2 bs = float2(0.0f);'//NL// &
    &'  for (int d = 0; d < 3; ++d) {'//NL// &
    &'    float m[6];'//NL// &
    &'    for (uint i = 0; i < 6; ++i) { m[i] = 0.0f; for (uint g = 0; g < nsg; ++g) m[i] += T[g][d*6+i]; }'//NL// &
    &'    float det = m[3]*m[5] - m[4]*m[4]; float2 dl = float2(0.0f);'//NL// &
    &'    if (det > 0.0f && m[3] > 0.0f) dl = float2(-(m[5]*m[1] - m[4]*m[2]), -(m[3]*m[2] - m[4]*m[1])) / det;'//NL// &
    &'    float len = length(dl), cap = SREACH * h; if (len > cap) dl *= cap / len;'//NL// &
    &'    float pv = m[0] + dot(dl, float2(m[1], m[2])) + 0.5f * (m[3]*dl.x*dl.x + 2.0f*m[4]*dl.x*dl.y + m[5]*dl.y*dl.y);'//NL// &
    &'    if (pv < best) { best = pv; bd = d; bs = dl; }'//NL// &
    &'  }'//NL// &
    &'  jc += bd - 1; s += bs;'//NL// &
    &'  float len = length(s); if (len > rad) s *= rad / len;'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'}'//NL// &
    &'{'//NL// &
    &'  float a = 0.0f;'//NL// &
    &'  for (uint n = lid; n < N; n += nth) {'//NL// &
    &'    uint phi = n % PF, k0 = n - phi;'//NL// &
    &'    float2 z = X[n]; float c0, sn0 = metal::sincos(dot(A[n], s), c0);'//NL// &
    &'    float2 v = float2(z.x*c0 + z.y*sn0, z.y*c0 - z.x*sn0);'//NL// &
    &'    uint t = uint(int(phi) - jc + 4 * int(NROT)) % NROT;'//NL// &
    &'    bool f = t >= PF; float2 g = G[k0 + (f ? t - PF : t)]; if (f) g.y = -g.y;'//NL// &
    &'    a += W[n] * dot(g, g) + v.x*g.x + v.y*g.y;'//NL// &
    &'  }'//NL// &
    &'  float t = simd_sum(a); if (thread_index_in_simdgroup == 0) T[sg][0] = t;'//NL// &
    &'}'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'if (lid == 0) {'//NL// &
    &'  for (uint g = 0; g < nsg; ++g) fin += T[g][0];'//NL// &
    &'  device float* o = fit + 8 * e;'//NL// &
    &'  o[0] = 1.0f + rn * fin; o[1] = float((jc + 4 * int(NROT)) % int(NROT)) + 1.0f; o[2] = s.x; o[3] = s.y;'//NL// &
    &'  o[4] = float(r) + 1.0f; o[5] = res[P*8+3]; o[6] = res[P*8+2] * float(NODEBASE) + res[P*8+1]; o[7] = res[P*8];'//NL// &
    &'}'//NL
! a shift lattice on the device with its band's tables and its kernels
type :: match_map_mlx
    type(mlx_array)         :: koff, kmin, gs, shm, tabc, tabs, dims, fitpar
    type(mlx_custom_kernel) :: copies, psum, ssums, stail, centre, fit
    integer                 :: nkb = 0, nsh = 0, s = 0, nb = 0, ne = 0, nmc = 0, nms = 0, nblk = 0
    logical                 :: exists = .false.
end type match_map_mlx

! a tile whose rows are queued or done
type :: match_tile_mlx
    type(mlx_array) :: x, wc, pq, pp, dist, irot, low, pool, npool
    integer         :: jt = 0, ih = 0, imap = 0, icen = 0, n = 0
end type match_tile_mlx

! a chunk of a tile's particles whose fits are queued
type :: match_chunk_mlx
    type(mlx_array) :: fit
    integer         :: n = 0, jt = 0, ip(QCAP) = 0
end type match_chunk_mlx

type, extends(pftc_match_device) :: pftc_match_device_mlx
    private
    type(gpu_budget),    pointer     :: budget  => null()  ! the pass's: this part's share of the device
    type(gpu_traffic),   pointer     :: traffic => null()  ! the pass's: what crosses is counted there
    type(match_map_mlx), allocatable :: maps(:)
    integer,             allocatable :: koff(:), kmin(:), gs(:)
    type(mlx_array)                  :: mkoff, mkmin, tabc, tabr, cs, plus, minus, ang, half_map, dimsh, zero_cen
    type(mlx_array)                  :: gc(2), gp(2), gh(2), ref(2)
    type(mlx_custom_kernel)          :: kspec_t, kpow_t, kspec_r, kpow_r, khalf, ksums, krtail, kpoolsort, kpoolcount, kbest
    integer(int64)                   :: resident = 0_int64 ! the bytes the loaded pass holds
    integer(int64)                   :: rows_bytes = 0_int64, chunk_bytes = 0_int64
    integer                          :: pftsz = 0, nrots = 0, nk = 0, kfrom = 0, nrefs = 0, r = 0, nb = 0, ne = 0, nm = 0, nmc = 0
    integer                          :: nkh = 0, eh1 = 0, eh = 0, ns = 0, nch = 1, nper = 0, npair = 0, minp = 0, nspace = 0, nstates = 1
    integer                          :: nflight = NFLIGHT_MAX
    integer                          :: nc = 16, npart = 1 ! the transforms' columns a group and the parts each is made in
    integer                          :: previous_device = -1
    real                             :: box2 = 0., rim = 0.
    logical                          :: exists = .false., loaded = .false.
  contains
    procedure          :: new
    procedure          :: load
    procedure          :: match
    procedure          :: describe
    procedure          :: kill
    procedure          :: hold
    procedure          :: residuals
    procedure, private :: drop
    procedure, private :: domain
    procedure, private :: top_order
    procedure, private :: new_kernels
    procedure, private :: load_refs
    procedure, private :: new_map
    procedure, private :: screen
end type pftc_match_device_mlx

contains

    ! takes the GPU as MLX's default device for this process; status 0, or the library's message
    subroutine new( self, budget, traffic, status, message )
        class(pftc_match_device_mlx),   intent(inout) :: self
        type(gpu_budget),  target,      intent(inout) :: budget
        type(gpu_traffic), target,      intent(inout) :: traffic
        integer,                        intent(out)   :: status
        character(len=:),  allocatable, intent(out)   :: message
        real(real64) :: t0
        call self%kill
        t0      = omp_get_wtime()
        message = ''
        self%budget  => budget
        self%traffic => traffic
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
        call mlx_set_cache_limit(self%budget%cache_bytes())
        call traffic%called(1)
        call traffic%add_startup(GPU_START_DEVICE, omp_get_wtime() - t0)
    end subroutine new

    integer function pad( n, m )
        integer, intent(in) :: n, m
        pad = m * ((n + m - 1) / m)
    end function pad

    ! whether a call of the library failed; then status and message say which
    logical function failed( st, what, status, message )
        integer,                       intent(in)    :: st
        character(len=*),              intent(in)    :: what
        integer,                       intent(inout) :: status
        character(len=:), allocatable, intent(inout) :: message
        failed = st /= 0
        if( failed .and. status == 0 )then
            status  = st
            message = what//': '//mlx_last_error()
        endif
    end function failed

    ! the highest angular order kept on shell k: a density within the rim has the orders up to its rim's phase
    ! there, and past them falls off as an Airy function
    pure integer function top_order( self, k )
        class(pftc_match_device_mlx), intent(in) :: self
        integer,                      intent(in) :: k
        real :: x
        x         = acos(-1.) * real(k) * self%rim / self%box2
        top_order = min(self%pftsz, int(x + PFTC_ORDER_TAIL * (0.5*x)**(1./3.)) + 1)
    end function top_order

    ! the truncated domain of the first nkb shells: each bin's first shell (from 0) and its entries' start
    subroutine domain( self, nkb, nb, koff, kmin )
        class(pftc_match_device_mlx), intent(in)  :: self
        integer,                      intent(in)  :: nkb
        integer,                      intent(out) :: nb
        integer, allocatable,         intent(out) :: koff(:), kmin(:)
        integer :: b, k, n
        nb = self%top_order(self%kfrom + nkb - 1) + 1
        allocate(koff(nb+1), kmin(nb))
        koff(1) = 0
        do b = 0, nb - 1
            n         = 0
            kmin(b+1) = nkb
            do k = 0, nkb - 1
                if( b <= self%top_order(self%kfrom + k) )then
                    if( n == 0 ) kmin(b+1) = k
                    n = n + 1
                endif
            enddo
            koff(b+2) = koff(b+1) + n
        enddo
    end subroutine domain

    ! The pass replaces what the device holds: its kernels are shaped by the set-up, its references' spectra are
    ! made on the device, and every lattice gets its tables and kernels. A refusal leaves the device empty
    subroutine load( self, setup, ang, refs, status, message )
        class(pftc_match_device_mlx),  intent(inout) :: self
        type(pftc_match_setup),        intent(in)    :: setup
        real,                          intent(in)    :: ang(:,:,:)
        complex,                       intent(in)    :: refs(:,:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        character(len=64) :: need, room
        real(real64)      :: t0
        integer           :: ih, imap, nkh, ncalls, itier
        status  = 0
        message = ''
        if( .not. self%exists )then
            status  = 1
            message = 'the device was not made'
            return
        endif
        call self%drop
        t0 = omp_get_wtime()
        self%pftsz   = setup%pftsz
        self%nrots   = 2 * setup%pftsz
        self%kfrom   = setup%kfromto(1)
        self%nk      = setup%kfromto(2) - setup%kfromto(1) + 1
        self%nspace  = setup%nspace
        self%nstates = setup%nstates
        self%nrefs   = setup%nspace * setup%nstates
        self%r       = pad(self%nrefs, RN)
        self%box2    = real(setup%box / 2)
        self%rim     = setup%rim
        self%nper    = setup%nper
        self%npair   = setup%nper * setup%nstates
        self%minp    = min(self%nrefs, 2 * setup%projs_ns)
        ! a group's on-chip memory is fixed: a larger ring takes fewer columns a group, the largest come in two parts
        do itier = size(NROTS_TIER), 1, -1
            if( self%nrots > NROTS_TIER(itier) ) exit
            self%nc    = NC_TIER(itier)
            self%npart = NPART_TIER(itier)
        enddo
        if( modulo(self%nrots, 4) /= 0 )then
            status  = 1
            message = 'the rotations are not divisible by four'
        else if( self%nrots > NROTS_TIER(size(NROTS_TIER)) )then
            status  = 1
            write(need,'(I0)') self%nrots
            message = trim(need)//' rotations are more than the kernels hold'
        else if( self%nspace > POOL_CHUNKS_MAX * PFTC_POOL_STATE_CAP )then
            status  = 1
            write(need,'(I0)') self%nspace
            message = trim(need)//' references a state are more than the pools'' kernels hold'
        else if( size(refs,1) /= self%pftsz .or. size(refs,2) /= self%nk .or. size(refs,3) /= self%nrefs .or. size(refs,4) /= 2 )then
            status  = 1
            message = 'the references do not have the set-up''s shape'
        else if( size(setup%maps) /= PFTC_NMAPS )then
            status  = 1
            message = 'the set-up does not hold the pass''s lattices'
        endif
        if( status /= 0 ) return
        ! the screen's references are kept on the widest band a lattice screens
        nkh = 1
        do imap = 1, PFTC_NMAPS
            if( setup%maps(imap)%nsh > 0 ) nkh = max(nkh, setup%maps(imap)%kstop - self%kfrom + 1)
        enddo
        self%nkh = min(nkh, self%nk)
        call self%new_kernels(ang, status, message, ncalls)
        call self%traffic%called(ncalls)
        call self%traffic%add_startup(GPU_START_DEVICE, omp_get_wtime() - t0)
        if( status /= 0 )then
            call self%drop
            return
        endif
        t0 = omp_get_wtime()
        do ih = 1, 2
            call self%load_refs(ih, refs(:,:,:,ih), status, message)
            if( status /= 0 ) exit
        enddo
        if( status == 0 )then
            self%resident = 2_int64 * 8_int64 * int(self%r, int64) * (int(self%pftsz, int64) * int(self%nk, int64) +&
                &int(self%ne, int64) + int(self%nk * NPB, int64) + int(self%eh, int64))
            call self%budget%hold_resident(self%resident)
            call mlx_set_cache_limit(self%budget%cache_bytes())
            call self%traffic%called(1)
            call self%traffic%add_sent(GPU_SENT_REFS, 2_int64 * 8_int64 * int(self%r, int64) * int(self%pftsz, int64) * int(self%nk, int64))
        endif
        call self%traffic%add_startup(GPU_START_REFS, omp_get_wtime() - t0)
        if( status /= 0 )then
            call self%drop
            return
        endif
        t0 = omp_get_wtime()
        allocate(self%maps(PFTC_NMAPS))
        self%chunk_bytes = 0_int64
        do imap = 1, PFTC_NMAPS
            if( setup%maps(imap)%nsh < 1 ) cycle
            call self%new_map(imap, setup%maps(imap), status, message)
            if( status /= 0 ) exit
        enddo
        call self%traffic%add_startup(GPU_START_DEVICE, omp_get_wtime() - t0)
        if( status /= 0 )then
            call self%drop
            return
        endif
        ! two tiles' rows and the chunks in flight are alive at once: fewer chunks where the budget's work share is small
        self%rows_bytes = int(TILE, int64) * (12_int64 * int(self%pftsz, int64) * int(self%nk, int64) + 8_int64 * int(self%ne, int64) +&
            &8_int64 * int(self%nk * NPB, int64) + 16_int64 * int(self%r, int64) * int(self%nm, int64) + 28_int64 * int(self%r, int64))
        self%nflight = NFLIGHT_MAX
        do while( self%nflight > 1 .and. 2_int64 * self%rows_bytes + int(self%nflight, int64) * self%chunk_bytes > self%budget%work_bytes() )
            self%nflight = self%nflight - 1
        enddo
        if( 2_int64 * self%rows_bytes + int(self%nflight, int64) * self%chunk_bytes > self%budget%work_bytes() )then
            write(need,'(I0)') 2_int64 * self%rows_bytes + self%chunk_bytes
            write(room,'(I0)') self%budget%work_bytes()
            status  = 1
            message = 'two tiles of rows and one chunk of the screen take '//trim(need)//' bytes, the budget''s work share is '//trim(room)
            call self%drop
            return
        endif
        self%loaded = .true.
    end subroutine load

    ! the tables and the kernels that do not depend on a lattice
    subroutine new_kernels( self, ang, status, message, ncalls )
        class(pftc_match_device_mlx),  intent(inout) :: self
        real(real32),                  intent(in)    :: ang(2,self%pftsz,self%nk)
        integer,                       intent(inout) :: status
        character(len=:), allocatable, intent(inout) :: message
        integer,                       intent(out)   :: ncalls
        type(mlx_custom_kernel_spec) :: s
        real(real32), allocatable :: tab(:,:,:), cs(:,:,:)
        integer,      allocatable :: hm(:), kh(:), km(:)
        integer      :: st, njp, nth, b, k, j, i, nbh, nmp
        real(real64) :: th
        real(real64), parameter :: PI = acos(-1.d0)
        ncalls = 0
        call self%domain(self%nk, self%nb, self%koff, self%kmin)
        self%ne    = self%koff(self%nb+1)
        self%mkmin = mlx_from(self%kmin)
        call fold_table(self%nrots, self%nb, 1, 16*self%npart**2, .false., self%nmc, tab)
        self%tabc = mlx_from(tab)
        deallocate(tab)
        call fold_table(self%nrots, self%nb, 1, 16*self%npart**2, .true., self%nm, tab)
        self%tabr = mlx_from(tab)
        deallocate(tab)
        self%mkoff = mlx_from(padded_offsets(self%koff, 2*self%nm))
        allocate(cs(2,self%pftsz,NPB))
        do b = 0, NPB-1
            do j = 0, self%pftsz-1
                th = 2.d0 * PI * real(modulo(2*b*j, self%nrots), real64) / real(self%nrots, real64)
                cs(1,j+1,b+1) = real(cos(th), real32)
                cs(2,j+1,b+1) = real(sin(th), real32)
            enddo
        enddo
        self%cs    = mlx_from(cs)
        self%ang   = mlx_from(ang)
        self%plus  = mlx_from([1., 0., 0., 0., 0., 0., 0., 0.])
        self%minus = mlx_from([-1., 0., 0., 0., 0., 0., 0., 0.])
        ! the references' copy for the screen: the cross entries of the first nkh shells bin by bin, then the power entries
        call self%domain(self%nkh, nbh, kh, km)
        self%eh1 = kh(nbh+1)
        self%eh  = self%eh1 + NPB * self%nkh
        allocate(hm(self%eh), self%gs(nbh))
        i = 0
        do b = 0, nbh-1
            self%gs(b+1) = i
            do k = km(b+1), self%nkh-1
                i     = i + 1
                hm(i) = self%koff(b+1) + k - self%kmin(b+1)
            enddo
        enddo
        do b = 0, NPB-1
            do k = 0, self%nkh-1
                i     = i + 1
                hm(i) = -(b*self%nk + k) - 1
            enddo
        enddo
        self%half_map = mlx_from(hm)
        self%dimsh    = mlx_from([self%eh, self%r, 0, 0, 0, 0, 0, 0])
        self%zero_cen = mlx_from(reshape([(0., i=1,2*QCAP)], [2,QCAP]))
        ncalls = 11
        ! spectra
        njp = pad(self%pftsz/2 + 1, 16*self%npart**2)
        nmp = pad(self%nmc, 16)
        nth = (nmp/16) * 32
        s%name               = 'simple_match_spec'
        s%source             = SPEC_SRC
        s%cuda_source        = SPEC_SRC
        s%header             = HDR
        s%input_names        = [character(len=4) :: 'x', 'tab', 'kmin', 'koff', 'par', 'dims']
        s%output_names       = [character(len=3) :: 'out']
        s%threadgroup        = [nth, 1, 1]
        s%output_ranks       = [3]
        s%output_dtypes      = [MLX_DTYPES%float32]
        s%template_int_names = [character(len=3) :: 'NJP', 'NJO', 'NC', 'NH']
        s%template_ints      = [njp, max(njp,nmp), self%nc, self%npart]
        s%grid               = [(TILE/self%nc)*self%nk*nth, 1, 1]
        s%output_shapes      = [2, TILE, self%ne]
        call self%kspec_t%new(s, status=st)
        if( failed(st, 'the particles'' spectra kernel', status, message) ) return
        s%grid          = [(self%r/self%nc)*self%nk*nth, 1, 1]
        s%output_shapes = [2, self%r, self%ne]
        call self%kspec_r%new(s, status=st)
        if( failed(st, 'the references'' spectra kernel', status, message) ) return
        s = mlx_custom_kernel_spec()
        s%name               = 'simple_match_pow_real'
        s%source             = POW_A//POW_REAL//POW_B
        s%cuda_source        = POW_A//POW_REAL//POW_B
        s%header             = HDR
        s%input_names        = [character(len=4) :: 'x', 'cs', 'par', 'dims']
        s%output_names       = [character(len=3) :: 'out']
        s%threadgroup        = [64, 1, 1]
        s%output_ranks       = [3]
        s%output_dtypes      = [MLX_DTYPES%float32]
        s%template_int_names = [character(len=3) :: 'NPB']
        s%template_ints      = [NPB]
        s%grid               = [TILE*self%nk*NPB, 1, 1]
        s%output_shapes      = [2, TILE, self%nk*NPB]
        call self%kpow_t%new(s, status=st)
        if( failed(st, 'the particles'' power kernel', status, message) ) return
        s%name          = 'simple_match_pow_cplx'
        s%source        = POW_A//POW_CPLX//POW_B
        s%cuda_source   = POW_A//POW_CPLX//POW_B
        s%header        = HDR
        s%grid          = [self%r*self%nk*NPB, 1, 1]
        s%output_shapes = [2, self%r, self%nk*NPB]
        call self%kpow_r%new(s, status=st)
        if( failed(st, 'the references'' power kernel', status, message) ) return
        s = mlx_custom_kernel_spec()
        s%name          = 'simple_match_half'
        s%source        = HALF_SRC
        s%cuda_source   = HALF_SRC
        s%header        = HDR
        s%input_names   = [character(len=4) :: 'gc', 'gp', 'map', 'dims']
        s%output_names  = [character(len=3) :: 'out']
        s%grid          = [self%eh*self%r, 1, 1]
        s%threadgroup   = [64, 1, 1]
        s%output_shapes = [2, self%eh, self%r]
        s%output_ranks  = [3]
        s%output_dtypes = [MLX_DTYPES%float32]
        call self%khalf%new(s, status=st)
        if( failed(st, 'the references'' screen copy kernel', status, message) ) return
        ! rows
        s = mlx_custom_kernel_spec()
        nth = (TM/16) * (RN/8) * 32
        s%name               = 'simple_match_sums'
        s%source             = SUMS_SRC
        s%cuda_source        = SUMS_SRC
        s%header             = HDR
        s%input_names        = [character(len=4) :: 'pc', 'pp', 'gc', 'gp', 'koff', 'dims']
        s%output_names       = [character(len=4) :: 'spec']
        s%grid               = [(self%r/RN)*(TILE/TM)*2*self%nm*nth, 1, 1]
        s%threadgroup        = [nth, 1, 1]
        s%output_shapes      = [2*self%r, TILE, 2*self%nm]
        s%output_ranks       = [3]
        s%output_dtypes      = [MLX_DTYPES%float32]
        s%template_int_names = [character(len=3) :: 'TM', 'RN', 'NPB']
        s%template_ints      = [TM, RN, NPB]
        call self%ksums%new(s, status=st)
        if( failed(st, 'the rows'' sums kernel', status, message) ) return
        s = mlx_custom_kernel_spec()
        njp = pad(self%nrots/4 + 1, 16*self%npart**2)
        nth = (njp/(16*self%npart)) * 32
        s%input_names        = [character(len=4) :: 'spec', 'tab', 'pq', 'u', 'dims']
        s%output_names       = [character(len=4) :: 'dist', 'irot', 'low']
        s%grid               = [(self%r/self%nc)*TILE*nth, 1, 1]
        s%threadgroup        = [nth, 1, 1]
        s%output_shapes      = [self%r, TILE, self%r, TILE, self%r, TILE]
        s%output_ranks       = [2, 2, 2]
        s%output_dtypes      = [MLX_DTYPES%float32, MLX_DTYPES%int32, MLX_DTYPES%float32]
        s%template_int_names = [character(len=3) :: 'NC', 'NJP', 'NV', 'NQ']
        s%template_ints      = [self%nc, njp, (self%nrots+31)/32, NQ]
        if( self%npart == 1 )then
            s%name        = 'simple_match_rows'
            s%source      = RTAIL_SRC
            s%cuda_source = RTAIL_SRC
            s%header      = HDR//ROWAT
            call self%krtail%new(s, status=st)
        else
            s%name        = 'simple_match_rows_wide'
            s%source      = RTAIL_WIDE_SRC
            s%cuda_source = RTAIL_WIDE_SRC
            s%header      = HDR
            call self%krtail%new(s, status=st)
        endif
        if( failed(st, 'the rows'' draw kernel', status, message) ) return
        ! pools: the sort of a state's row, then the count over the states
        s = mlx_custom_kernel_spec()
        ! a group's on-chip memory holds a sort of PFTC_POOL_STATE_CAP references: a longer row is sorted in chunks
        self%ns = 64
        do while( self%ns < min(self%nspace, PFTC_POOL_STATE_CAP) )
            self%ns = 2 * self%ns
        end do
        self%nch = (self%nspace + self%ns - 1) / self%ns
        s%name               = 'simple_match_pool_sort'
        s%source             = POOLSORT_SRC
        s%cuda_source        = POOLSORT_SRC
        s%header             = HDR
        s%input_names        = [character(len=4) :: 'dist', 'pq', 'dims']
        s%output_names       = [character(len=4) :: 'ord', 'stat']
        s%grid               = [TILE*self%nstates*self%nch*512, 1, 1]
        s%threadgroup        = [512, 1, 1]
        s%output_shapes      = [self%r, TILE, 2, self%nstates*self%nch*TILE]
        s%output_ranks       = [2, 2]
        s%output_dtypes      = [MLX_DTYPES%int32, MLX_DTYPES%float32]
        s%template_int_names = [character(len=3) :: 'NS', 'NQ', 'NCH']
        s%template_ints      = [self%ns, NQ, self%nch]
        call self%kpoolsort%new(s, status=st)
        if( failed(st, 'the pools'' sort kernel', status, message) ) return
        s = mlx_custom_kernel_spec()
        s%name               = 'simple_match_pool_count'
        s%source             = POOLCOUNT_SRC
        s%cuda_source        = POOLCOUNT_SRC
        s%header             = HDR
        s%input_names        = [character(len=4) :: 'dist', 'ord', 'stat', 'pq', 'dims']
        s%output_names       = [character(len=5) :: 'pool', 'npool']
        s%grid               = [TILE, 1, 1]
        s%threadgroup        = [TILE, 1, 1]
        s%output_shapes      = [self%r, TILE, self%nstates, TILE]
        s%output_ranks       = [2, 2]
        s%output_dtypes      = [MLX_DTYPES%int32, MLX_DTYPES%int32]
        s%template_int_names = [character(len=6) :: 'NQ', 'NSTMAX', 'NS', 'NCH']
        s%template_ints      = [NQ, self%nstates, self%ns, self%nch]
        call self%kpoolcount%new(s, status=st)
        if( failed(st, 'the pools'' count kernel', status, message) ) return
        ! each state's best of the screen
        s = mlx_custom_kernel_spec()
        s%name               = 'simple_match_best'
        s%source             = BEST_SRC
        s%cuda_source        = BEST_SRC
        s%header             = HDR
        s%input_names        = [character(len=4) :: 'res', 'part', 'dims']
        s%output_names       = [character(len=3) :: 'lst']
        s%grid               = [QCAP*self%nstates*256, 1, 1]
        s%threadgroup        = [256, 1, 1]
        s%output_shapes      = [max(1,self%npair), QCAP]
        s%output_ranks       = [2]
        s%output_dtypes      = [MLX_DTYPES%int32]
        s%template_int_names = [character(len=2) :: 'NS', 'RN']
        s%template_ints      = [self%ns, RN]
        call self%kbest%new(s, status=st)
        if( failed(st, 'the best pairs'' kernel', status, message) ) return
        ncalls = ncalls + 10
    end subroutine new_kernels

    ! one half's polar references (pftsz, nk, nrefs): the device makes their spectra
    subroutine load_refs( self, ih, refs, status, message )
        class(pftc_match_device_mlx),  intent(inout) :: self
        integer,                       intent(in)    :: ih
        complex(real32),               intent(in)    :: refs(self%pftsz,self%nk,self%nrefs)
        integer,                       intent(inout) :: status
        character(len=:), allocatable, intent(inout) :: message
        real(real32),    allocatable :: buf(:,:,:,:)
        type(mlx_array), allocatable :: a(:), b(:), c(:)
        type(mlx_array) :: d
        integer         :: st, r, k
        allocate(buf(2,self%pftsz,self%nk,self%r))
        !$omp parallel do default(shared) private(r,k) proc_bind(close) schedule(static)
        do r = 1, self%r
            if( r > self%nrefs )then
                buf(:,:,:,r) = 0.
            else
                do k = 1, self%nk
                    buf(1,:,k,r) = real(refs(:,k,r))
                    buf(2,:,k,r) = aimag(refs(:,k,r))
                enddo
            endif
        enddo
        !$omp end parallel do
        self%ref(ih) = mlx_from(buf)
        deallocate(buf)
        d = mlx_from([self%r, self%pftsz, self%nk, self%nb, self%nmc, 0, 0, 0])
        call self%kspec_r%apply([self%ref(ih), self%tabc, self%mkmin, self%mkoff, self%minus, d], a, st)
        if( .not. failed(st, 'the references'' spectra', status, message) )then
            call self%kpow_r%apply([self%ref(ih), self%cs, self%minus, d], b, st)
            if( .not. failed(st, 'the references'' power', status, message) )then
                call self%khalf%apply([a(1), b(1), self%half_map, self%dimsh], c, st)
                if( .not. failed(st, 'the references'' screen copy', status, message) )then
                    self%gc(ih) = a(1)
                    self%gp(ih) = b(1)
                    self%gh(ih) = c(1)
                    call mlx_eval([self%ref(ih), self%gc(ih), self%gp(ih), self%gh(ih)], status=st)
                    if( failed(st, 'the references'' evaluation', status, message) ) continue
                    call c(1)%kill()
                endif
                call b(1)%kill()
            endif
            call a(1)%kill()
        endif
        call d%kill()
        call self%traffic%called(10)
    end subroutine load_refs

    ! lattice imap on the device: its shifts with their cells' weights, the tables of its band and its kernels
    subroutine new_map( self, imap, lat, status, message )
        class(pftc_match_device_mlx),  intent(inout) :: self
        integer,                       intent(in)    :: imap
        type(pftc_shift_lattice),      intent(in)    :: lat
        integer,                       intent(inout) :: status
        character(len=:), allocatable, intent(inout) :: message
        type(mlx_custom_kernel_spec) :: s
        real(real32), allocatable :: tab(:,:,:), shm(:,:)
        integer,      allocatable :: koff(:), kmin(:)
        real(real32) :: fitpar(8)
        integer      :: st, njp, nmp, nth, cb, iq
        associate( m => self%maps(imap) )
            m%nkb = lat%kstop - self%kfrom + 1
            m%nsh = lat%nsh
            m%s   = pad(lat%nsh, 16)
            if( m%nkb < 1 .or. m%nkb > self%nkh .or. lat%nsh >= PFTC_PAIR_NODE_BASE )then
                status  = 1
                message = 'a lattice''s band or count is outside what the device holds'
                return
            endif
            call self%domain(m%nkb, m%nb, koff, kmin)
            m%ne   = koff(m%nb+1)
            m%kmin = mlx_from(kmin)
            call fold_table(self%nrots, m%nb, 1, 16*self%npart**2, .false., m%nmc, tab)
            m%tabc = mlx_from(tab)
            deallocate(tab)
            call fold_table(self%nrots, m%nb, JS, 16*self%npart**2, .true., m%nms, tab)
            m%tabs = mlx_from(tab)
            deallocate(tab)
            m%koff = mlx_from(padded_offsets(koff, 2*m%nms))
            m%gs   = mlx_from([self%gs(1:m%nb), (0, st=m%nb+1,2*m%nms)])
            allocate(shm(4,m%s))
            shm                = 0.
            shm(1:2,1:lat%nsh) = lat%sh
            shm(3,1:lat%nsh)   = lat%logarea
            shm(4,1:lat%nsh)   = lat%logmult
            if( m%s > lat%nsh ) shm(3,lat%nsh+1:) = -1.e9
            m%shm = mlx_from(shm)
            deallocate(shm)
            ! the blocks of a chunk: a whole pool of all references always fits
            m%nblk = max(self%r/RN, min(512, int(CHUNK_SPEC_BYTES / (16_int64 * int(m%s, int64) * int(RN, int64) * int(m%nms, int64)))))
            self%chunk_bytes = max(self%chunk_bytes, 8_int64 * int(m%s, int64) * int(QCAP, int64) * int(m%ne, int64) +&
                &16_int64 * int(m%s, int64) * int(m%nblk * RN, int64) * int(m%nms, int64) + int(m%nblk * RN, int64) * int(8 * NPB + 32, int64) +&
                &32_int64 * int(max(1,self%npair), int64) * int(QCAP, int64))
            iq     = merge(8, 4, lat%centre_max >= 0.)
            m%dims = mlx_from([m%s, self%pftsz, self%nk, m%nkb, m%nb, m%nmc, self%eh, self%eh1, self%r, m%nblk, TILE, self%nkh,&
                &self%nrots/(4*JS) + 1, m%nms, self%nrots/JS, iq, max(1,self%npair), max(1,self%nper), self%nstates, 0])
            fitpar = 0.
            if( lat%centre_max >= 0. )then
                fitpar(1) = lat%centre_max
            else
                fitpar(1:4) = [PFTC_FIT_NODE_STEP * lat%step, lat%fit_radius, PFTC_FIT_QUAD_REACH, PFTC_FIT_STEP_REACH]
            endif
            m%fitpar = mlx_from(fitpar)
            njp = pad(self%pftsz/2 + 1, 16*self%npart**2)
            nmp = pad(m%nmc, 16)
            nth = (nmp/16) * 32
            s%name               = 'simple_match_copies'
            s%source             = COPIES_SRC
            s%cuda_source        = COPIES_SRC
            s%header             = HDR
            s%input_names        = [character(len=4) :: 'x', 'ang', 'shm', 'cen', 'tab', 'kmin', 'koff', 'part', 'dims']
            s%output_names       = [character(len=3) :: 'out']
            s%grid               = [(m%s/self%nc)*m%nkb*QCAP*nth, 1, 1]
            s%threadgroup        = [nth, 1, 1]
            s%output_shapes      = [2*m%s, QCAP, m%ne]
            s%output_ranks       = [3]
            s%output_dtypes      = [MLX_DTYPES%float32]
            s%template_int_names = [character(len=4) :: 'NC', 'NJP', 'NJO', 'QCAP', 'NH']
            s%template_ints      = [self%nc, njp, max(njp,nmp), QCAP, self%npart]
            call m%copies%new(s, status=st)
            if( failed(st, 'the copies'' kernel', status, message) ) return
            s = mlx_custom_kernel_spec()
            s%name               = 'simple_match_psum'
            s%source             = PSUM_SRC
            s%cuda_source        = PSUM_SRC
            s%header             = HDR
            s%input_names        = [character(len=4) :: 'gh', 'pp', 'ord', 'blk', 'dims']
            s%output_names       = [character(len=2) :: 'pw']
            s%grid               = [m%nblk*RN*NPB, 1, 1]
            s%threadgroup        = [NPB*7, 1, 1]
            s%output_shapes      = [2*NPB, m%nblk*RN]
            s%output_ranks       = [2]
            s%output_dtypes      = [MLX_DTYPES%float32]
            s%template_int_names = [character(len=3) :: 'NPB', 'RN']
            s%template_ints      = [NPB, RN]
            call m%psum%new(s, status=st)
            if( failed(st, 'the screen''s power kernel', status, message) ) return
            s = mlx_custom_kernel_spec()
            cb  = merge(16, 32, m%s <= 16)
            nth = (cb/16) * (RN/8) * 32
            s%name               = 'simple_match_ssums'
            s%source             = SSUMS_SRC
            s%cuda_source        = SSUMS_SRC
            s%header             = HDR
            s%input_names        = [character(len=4) :: 'pc', 'gh', 'ord', 'blk', 'koff', 'gs', 'dims']
            s%output_names       = [character(len=4) :: 'spec']
            s%grid               = [((m%s+cb-1)/cb)*m%nblk*2*m%nms*nth, 1, 1]
            s%threadgroup        = [nth, 1, 1]
            s%output_shapes      = [2*m%s, m%nblk*RN, 2*m%nms]
            s%output_ranks       = [3]
            s%output_dtypes      = [MLX_DTYPES%float32]
            s%template_int_names = [character(len=4) :: 'RN', 'CB', 'QCAP']
            s%template_ints      = [RN, cb, QCAP]
            call m%ssums%new(s, status=st)
            if( failed(st, 'the screen''s sums kernel', status, message) ) return
            s = mlx_custom_kernel_spec()
            njp = pad(self%nrots/(4*JS) + 1, 16*self%npart**2)
            nth = (njp/(16*self%npart)) * 32
            s%name               = 'simple_match_screen'
            s%source             = STAIL_SRC
            s%cuda_source        = STAIL_SRC
            s%header             = HDR
            s%input_names        = [character(len=4) :: 'spec', 'pw', 'tab', 'blk', 'pq', 'shm', 'cen', 'dims']
            s%output_names       = [character(len=3) :: 'res']
            s%grid               = [m%nblk*RN*nth, 1, 1]
            s%threadgroup        = [nth, 1, 1]
            s%output_shapes      = [8, m%nblk*RN]
            s%output_ranks       = [2]
            s%output_dtypes      = [MLX_DTYPES%float32]
            s%template_int_names = [character(len=5) :: 'NC', 'NJP', 'NPB', 'RN', 'NQ', 'JSTEP', 'JH']
            s%template_ints      = [self%nc, njp, NPB, RN, NQ, JS, self%npart]
            call m%stail%new(s, status=st)
            if( failed(st, 'the screen''s kernel', status, message) ) return
            s = mlx_custom_kernel_spec()
            s%name               = 'simple_match_centre'
            s%source             = CENTRE_SRC
            s%cuda_source        = CENTRE_SRC
            s%header             = HDR
            s%input_names        = [character(len=4) :: 'res', 'part', 'shm', 'par']
            s%output_names       = [character(len=3) :: 'cen']
            s%grid               = [QCAP, 1, 1]
            s%threadgroup        = [QCAP, 1, 1]
            s%output_shapes      = [2, QCAP]
            s%output_ranks       = [2]
            s%output_dtypes      = [MLX_DTYPES%float32]
            s%template_int_names = [character(len=2) :: 'RN']
            s%template_ints      = [RN]
            call m%centre%new(s, status=st)
            if( failed(st, 'the centre''s kernel', status, message) ) return
            s = mlx_custom_kernel_spec()
            s%name               = 'simple_match_fit'
            s%source             = FIT_SRC
            s%cuda_source        = FIT_SRC
            s%header             = HDR
            s%input_names        = [character(len=4) :: 'x', 'wc', 'ang', 'ref', 'res', 'lst', 'ord', 'part', 'shm', 'cen', 'pq', 'par', 'dims']
            s%output_names       = [character(len=3) :: 'fit']
            s%grid               = [QCAP*max(1,self%npair)*64, 1, 1]
            s%threadgroup        = [64, 1, 1]
            s%output_shapes      = [PFTC_NPAIR, max(1,self%npair), QCAP]
            s%output_ranks       = [3]
            s%output_dtypes      = [MLX_DTYPES%float32]
            s%template_int_names = [character(len=8) :: 'RN', 'NQ', 'NPASS', 'NG', 'NODEBASE']
            s%template_ints      = [RN, NQ, PFTC_FIT_NPASS, max(1,lat%nfives), PFTC_PAIR_NODE_BASE]
            call m%fit%new(s, status=st)
            if( failed(st, 'the fit''s kernel', status, message) ) return
            m%exists = .true.
        end associate
        call self%traffic%called(13)
    end subroutine new_map

    ! The source's tiles straight through. The next tile's rows are queued before this one's pools are read; a
    ! tile's particles go to the screen in chunks cut by the pools' sizes, a few of them in flight
    subroutine match( self, ntiles, tiles, source, status, message )
        class(pftc_match_device_mlx),  intent(inout) :: self
        integer,                       intent(in)    :: ntiles, tiles(:,:)
        class(pftc_match_source),      intent(inout) :: source
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(match_tile_mlx)  :: tl(2)
        type(match_chunk_mlx) :: ch(0:NRING-1)
        real(real32),     allocatable :: fbuf(:,:,:), dbuf(:,:), lbuf(:,:), xb(:,:,:,:), wb(:,:,:), qb(:,:), ub(:,:)
        real(real32),     allocatable :: xnone(:,:,:,:), wnone(:,:,:), wk(:)
        class(gpu_array), pointer     :: hpft, hctf
        integer :: hslots(TILE), hsel(TILE), nkh
        logical :: l_rows
        integer, allocatable :: ibuf(:,:), cnt(:,:)
        integer      :: it, head, tail, kt, st
        real(real64) :: t1
        status  = 0
        message = ''
        if( .not. self%loaded )then
            status  = 1
            message = 'the device holds no pass'
            return
        endif
        call mlx_reset_peak_memory()
        ! a pass of rows alone hands back every pair's least loss too
        l_rows = self%npair < 1
        allocate(fbuf(PFTC_NPAIR,max(1,self%npair),QCAP), dbuf(self%r,TILE), ibuf(self%r,TILE), cnt(self%nstates,TILE))
        allocate(lbuf(self%r,merge(TILE, 0, l_rows)))
        allocate(xb(2,self%pftsz,self%nk,TILE), wb(self%pftsz,self%nk,TILE), qb(NQ,TILE), ub(self%r,TILE))
        allocate(xnone(2,self%pftsz,self%nk,0), wnone(self%pftsz,self%nk,0), wk(max(8,self%nk)))
        head = 0
        tail = 0
        if( ntiles > 0 ) call submit_rows(1, tl(1))
        do it = 1, ntiles
            if( status /= 0 ) exit
            kt = 2 - modulo(it, 2)
            if( it < ntiles ) call submit_rows(it+1, tl(3-kt))
            if( status /= 0 ) exit
            t1  = omp_get_wtime()
            cnt = 0
            call mlx_to(cnt, tl(kt)%npool, status=st)
            call self%traffic%add_wait(omp_get_wtime() - t1)
            if( failed(st, 'the pools'' sizes', status, message) ) exit
            call mlx_to(dbuf, tl(kt)%dist, status=st)
            if( failed(st, 'the rows'' losses', status, message) ) exit
            call mlx_to(ibuf, tl(kt)%irot, status=st)
            if( failed(st, 'the rows'' rotations', status, message) ) exit
            if( l_rows )then
                call mlx_to(lbuf, tl(kt)%low, status=st)
                if( failed(st, 'the rows'' least losses', status, message) ) exit
                call self%traffic%add_fetched(GPU_FETCHED_DENSE, int(TILE, int64) * int(4 * self%r, int64))
            endif
            call self%traffic%called(merge(4, 3, l_rows))
            call self%traffic%add_fetched(GPU_FETCHED_DENSE, int(TILE, int64) * int(8 * self%r + 4 * self%nstates, int64))
            call source%take_rows(tl(kt)%jt, tl(kt)%n, dbuf, ibuf, lbuf, cnt)
            if( tl(kt)%imap > 0 ) call submit_chunks(tl(kt))
            if( status /= 0 ) exit
            call kill_tile(tl(kt))
        enddo
        do while( tail < head )
            call collect
        enddo
        call kill_tile(tl(1))
        call kill_tile(tl(2))
        call mlx_synchronize(status=st)
        call self%traffic%note_memory(mlx_peak_memory(), mlx_active_memory(), cache=mlx_cache_memory())
        call self%traffic%called(5)
        deallocate(fbuf, dbuf, lbuf, ibuf, cnt, xb, wb, qb, ub)

    contains

        ! the tile's terms from the holders hpft and hctf, for the places hsel under the weights wk
        subroutine held_terms( t, st )
            type(match_tile_mlx), intent(inout) :: t
            integer,              intent(out)   :: st
            type(mlx_custom_kernel)      :: kterms
            type(mlx_custom_kernel_spec) :: sp
            type(mlx_array), allocatable :: o(:)
            type(mlx_array) :: ap, ac, ms, mw, dt
            logical         :: ok
            call held_array(hpft, ap, ok)
            if( ok ) call held_array(hctf, ac, ok)
            if( .not. ok .or. nkh < self%nk .or. any(hsel(1:t%n) < 0) .or. any(hsel(1:t%n) >= hpft%count) )then
                st = 1
                return
            endif
            sp = mlx_custom_kernel_spec()
            sp%name          = 'simple_match_terms'
            sp%source        = TERMS_SRC
            sp%cuda_source   = TERMS_SRC
            sp%header        = HDR
            sp%input_names   = [character(len=4) :: 'pft', 'ctf', 'sel', 'w', 'dims']
            sp%output_names  = [character(len=2) :: 'x', 'wc']
            sp%grid          = [256 * ((self%pftsz * self%nk * TILE + 255) / 256), 1, 1]
            sp%threadgroup   = [256, 1, 1]
            sp%output_shapes = [2, self%pftsz, self%nk, TILE, self%pftsz, self%nk, TILE]
            sp%output_ranks  = [4, 3]
            sp%output_dtypes = [MLX_DTYPES%float32, MLX_DTYPES%float32]
            call kterms%new(sp, status=st)
            if( st /= 0 ) return
            ms = mlx_from(hsel)
            mw = mlx_from(wk)
            dt = mlx_from([self%pftsz, self%nk, nkh, TILE, 0, 0, 0, 0])
            call kterms%apply([ap, ac, ms, mw, dt], o, st)
            if( st == 0 )then
                t%x  = o(1)
                t%wc = o(2)
                call o(1)%kill()
                call o(2)%kill()
            endif
            call self%traffic%called(6)
            call ap%kill()
            call ac%kill()
            call ms%kill()
            call mw%kill()
            call dt%kill()
            call kterms%kill()
        end subroutine held_terms

        subroutine submit_rows( jt, t )
            integer,              intent(in)    :: jt
            type(match_tile_mlx), intent(inout) :: t
            type(mlx_array), allocatable :: a(:), b(:), c(:), d(:), e(:), f(:)
            type(mlx_array) :: mu, ds, dr
            integer         :: st2
            t%jt   = jt
            t%ih   = tiles(PFTC_TILE_HALF,jt)
            t%imap = tiles(PFTC_TILE_MAP,jt)
            t%icen = tiles(PFTC_TILE_CENTRING,jt)
            t%n    = tiles(PFTC_TILE_COUNT,jt)
            if( t%n < 1 .or. t%n > TILE .or. t%ih < 1 .or. t%ih > 2 .or. t%imap < 0 .or. t%imap > PFTC_NMAPS .or. t%icen < 0 .or.&
                &t%icen > PFTC_NMAPS )then
                status  = 1
                message = 'a tile''s record is outside the device''s tiles, halves or lattices'
                return
            endif
            if( l_rows .neqv. (t%imap == 0) )then
                status  = 1
                message = 'a tile without a lattice in a pass that refines pairs, or with one in a pass of rows alone'
                return
            endif
            if( t%imap > 0 )then
                if( .not. self%maps(t%imap)%exists )then
                    status  = 1
                    message = 'a tile names a lattice the pass does not hold'
                    return
                endif
            endif
            if( t%icen > 0 )then
                if( .not. self%maps(t%icen)%exists )then
                    status  = 1
                    message = 'a tile names a centring lattice the pass does not hold'
                    return
                endif
            endif
            ! particles a device left here take their terms where they are
            wk = 0.
            call source%held(jt, t%n, hpft, hctf, nkh, hslots(1:t%n), wk(1:self%nk))
            if( associated(hpft) )then
                call source%gather(jt, t%n, xnone, wnone, qb, ub)
            else
                call source%gather(jt, t%n, xb, wb, qb, ub)
            endif
            if( t%n < TILE )then
                xb(:,:,:,t%n+1:) = 0.
                wb(:,:,t%n+1:)   = 0.
                qb(:,t%n+1:)     = 0.
                ub(:,t%n+1:)     = 0.5
            endif
            if( self%r > self%nrefs ) ub(self%nrefs+1:,:) = 0.5
            if( associated(hpft) )then
                hsel        = -1
                hsel(1:t%n) = hslots(1:t%n) - 1
                call held_terms(t, st2)
                if( failed(st2, 'the held particles'' terms', status, message) ) return
            else
                t%x  = mlx_from(xb)
                t%wc = mlx_from(wb)
                call self%traffic%add_sent(GPU_SENT_PTCLS, int(TILE, int64) * int(12 * self%pftsz * self%nk, int64))
            endif
            t%pq = mlx_from(qb)
            mu   = mlx_from(ub)
            ds   = mlx_from([TILE, self%pftsz, self%nk, self%nb, self%nmc, 0, 0, 0])
            dr   = mlx_from([TILE, self%r, self%nk, t%n, self%nrots/4 + 1, self%nm, self%nrots, self%nrefs, self%minp, self%nspace,&
                &self%nstates, 0])
            call self%traffic%add_sent(GPU_SENT_PTCLS, int(TILE, int64) * int(4 * NQ, int64))
            call self%traffic%add_sent(GPU_SENT_VARIATES, int(TILE, int64) * int(4 * self%r, int64))
            call self%kspec_t%apply([t%x, self%tabc, self%mkmin, self%mkoff, self%plus, ds], a, st2)
            if( failed(st2, 'the particles'' spectra', status, message) ) return
            call self%kpow_t%apply([t%wc, self%cs, self%plus, ds], b, st2)
            if( failed(st2, 'the particles'' power', status, message) ) return
            call self%ksums%apply([a(1), b(1), self%gc(t%ih), self%gp(t%ih), self%mkoff, dr], c, st2)
            if( failed(st2, 'the rows'' sums', status, message) ) return
            call self%krtail%apply([c(1), self%tabr, t%pq, mu, dr], d, st2)
            if( failed(st2, 'the rows'' draws', status, message) ) return
            call self%kpoolsort%apply([d(1), t%pq, dr], e, st2)
            if( failed(st2, 'the pools'' sorts', status, message) ) return
            call self%kpoolcount%apply([d(1), e(1), e(2), t%pq, dr], f, st2)
            if( failed(st2, 'the pools'' counts', status, message) ) return
            t%pp    = b(1)
            t%dist  = d(1)
            t%irot  = d(2)
            t%low   = d(3)
            t%pool  = f(1)
            t%npool = f(2)
            if( l_rows )then
                call mlx_async_eval([t%dist, t%irot, t%low, t%npool], status=st2)
            else
                call mlx_async_eval([t%dist, t%irot, t%pool, t%npool, t%pp], status=st2)
            endif
            if( failed(st2, 'the rows'' evaluation', status, message) ) return
            call a(1)%kill()
            call b(1)%kill()
            call c(1)%kill()
            call d(1)%kill()
            call d(2)%kill()
            call d(3)%kill()
            call e(1)%kill()
            call e(2)%kill()
            call f(1)%kill()
            call f(2)%kill()
            call mu%kill()
            call ds%kill()
            call dr%kill()
            call self%traffic%called(27)
        end subroutine submit_rows

        ! the tile's particles in chunks: as many as a chunk's blocks and slots hold, their pools in whole blocks
        subroutine submit_chunks( t )
            type(match_tile_mlx), intent(inout) :: t
            integer, allocatable :: part(:,:), blk(:,:)
            integer :: i, nb, nq1, f, n, nblk, ntot
            nblk = self%maps(t%imap)%nblk
            if( t%icen > 0 ) nblk = min(nblk, self%maps(t%icen)%nblk)
            allocate(part(4,QCAP), blk(4,nblk))
            i = 1
            do while( i <= t%n )
                part = -1
                blk  = -1
                nb   = 0
                nq1  = 0
                do while( i <= t%n )
                    ntot = sum(cnt(:,i))
                    n    = (ntot + RN - 1) / RN
                    if( nq1 == QCAP .or. nb + n > nblk ) exit
                    nq1         = nq1 + 1
                    part(:,nq1) = [i-1, nb, ntot, cnt(1,i)]
                    do f = 0, n-1
                        blk(:,nb+f+1) = [nq1-1, i-1, f*RN, min(RN, ntot - f*RN)]
                    enddo
                    nb = nb + n
                    i  = i + 1
                enddo
                if( head - tail >= self%nflight ) call collect
                if( status /= 0 ) return
                call submit_chunk(t, part, blk, nq1)
                if( status /= 0 ) return
            enddo
        end subroutine submit_chunks

        subroutine submit_chunk( t, part, blk, nq1 )
            type(match_tile_mlx), intent(inout) :: t
            integer,              intent(in)    :: part(:,:), blk(:,:), nq1
            type(mlx_array), allocatable :: a(:), f(:)
            type(mlx_array) :: mpart, mblk, res, cen
            integer         :: st2
            mpart = mlx_from(part)
            call self%traffic%add_sent(GPU_SENT_PAIRS, int(16 * (QCAP + size(blk,2)), int64))
            if( t%icen > 0 )then
                mblk = mlx_from(pad_blk(blk, self%maps(t%icen)%nblk))
                call self%screen(self%maps(t%icen), t%ih, t%x, t%pp, t%pool, t%pq, mpart, mblk, self%zero_cen, res, status, message)
                if( status /= 0 ) return
                call self%maps(t%icen)%centre%apply([res, mpart, self%maps(t%icen)%shm, self%maps(t%icen)%fitpar], a, st2)
                if( failed(st2, 'the centres', status, message) ) return
                cen = a(1)
                call a(1)%kill()
                call res%kill()
                call mblk%kill()
            else
                cen = self%zero_cen
            endif
            mblk = mlx_from(pad_blk(blk, self%maps(t%imap)%nblk))
            associate( m => self%maps(t%imap) )
                call self%screen(m, t%ih, t%x, t%pp, t%pool, t%pq, mpart, mblk, cen, res, status, message)
                if( status /= 0 ) return
                call self%kbest%apply([res, mpart, m%dims], a, st2)
                if( failed(st2, 'the best pairs', status, message) ) return
                call m%fit%apply([t%x, t%wc, self%ang, self%ref(t%ih), res, a(1), t%pool, mpart, m%shm, cen, t%pq, m%fitpar, m%dims], f, st2)
                if( failed(st2, 'the fits', status, message) ) return
            end associate
            associate( c => ch(modulo(head, NRING)) )
                c%fit         = f(1)
                c%n           = nq1
                c%jt          = t%jt
                c%ip(1:nq1)   = part(1,1:nq1) + 1
                call mlx_async_eval(c%fit, status=st2)
                if( failed(st2, 'a chunk''s evaluation', status, message) ) return
            end associate
            head = head + 1
            call a(1)%kill()
            call f(1)%kill()
            call res%kill()
            call cen%kill()
            call mpart%kill()
            call mblk%kill()
            call self%traffic%called(24)
        end subroutine submit_chunk

        ! the oldest chunk in flight: its fits fetched and handed to the source
        subroutine collect
            real(real64) :: t2
            integer      :: st2
            t2 = omp_get_wtime()
            associate( c => ch(modulo(tail, NRING)) )
                call mlx_to(fbuf, c%fit, status=st2)
                call self%traffic%add_wait(omp_get_wtime() - t2)
                call self%traffic%called(2)
                if( .not. failed(st2, 'a chunk''s fits', status, message) )then
                    call self%traffic%add_fetched(GPU_FETCHED_JOINT_INPL_SCREEN, int(4 * PFTC_NPAIR, int64) * int(max(1,self%npair), int64) * int(c%n, int64))
                    call source%take_pairs(c%jt, c%n, c%ip, fbuf)
                endif
                call c%fit%kill()
            end associate
            tail = tail + 1
        end subroutine collect

        subroutine kill_tile( t )
            type(match_tile_mlx), intent(inout) :: t
            call t%x%kill()
            call t%wc%kill()
            call t%pq%kill()
            call t%pp%kill()
            call t%dist%kill()
            call t%irot%kill()
            call t%low%kill()
            call t%pool%kill()
            call t%npool%kill()
        end subroutine kill_tile

    end subroutine match

    ! one screen of a chunk on a lattice about the centres c: the pairs' modes and widths, queued
    subroutine screen( self, m, ih, x, pp, pool, pq, part, blk, c, res, status, message )
        class(pftc_match_device_mlx),  intent(inout) :: self
        type(match_map_mlx),           intent(inout) :: m
        integer,                       intent(in)    :: ih
        type(mlx_array),               intent(in)    :: x, pp, pool, pq, part, blk, c
        type(mlx_array),               intent(inout) :: res
        integer,                       intent(inout) :: status
        character(len=:), allocatable, intent(inout) :: message
        type(mlx_array), allocatable :: s1(:), s2(:), s3(:), s4(:)
        integer :: st
        call m%copies%apply([x, self%ang, m%shm, c, m%tabc, m%kmin, m%koff, part, m%dims], s1, st)
        if( failed(st, 'the copies', status, message) ) return
        call m%psum%apply([self%gh(ih), pp, pool, blk, m%dims], s2, st)
        if( failed(st, 'the screen''s power', status, message) ) return
        call m%ssums%apply([s1(1), self%gh(ih), pool, blk, m%koff, m%gs, m%dims], s3, st)
        if( failed(st, 'the screen''s sums', status, message) ) return
        call m%stail%apply([s3(1), s2(1), m%tabs, blk, pq, m%shm, c, m%dims], s4, st)
        if( failed(st, 'the screen', status, message) ) return
        res = s4(1)
        call s1(1)%kill()
        call s2(1)%kill()
        call s3(1)%kill()
        call s4(1)%kill()
    end subroutine screen

    ! the entries' starts of the bins for n of them, the added ones empty
    function padded_offsets( koff, n ) result( o )
        integer, intent(in) :: koff(:), n
        integer :: o(n+1), m
        m      = min(size(koff), n+1)
        o      = koff(size(koff))
        o(1:m) = koff(1:m)
    end function padded_offsets

    function pad_blk( blk, n ) result( b )
        integer, intent(in) :: blk(:,:), n
        integer :: b(4,n)
        b                   = -1
        b(:,1:size(blk,2)) = blk
    end function pad_blk

    ! the folded tables over the quarter turn in steps of js grid rotations: (nm, njp, 4), the bins' weights in or not
    subroutine fold_table( nrots, nb, js, mult, weighted, nm, tab )
        integer,                   intent(in)  :: nrots, nb, js, mult
        logical,                   intent(in)  :: weighted
        integer,                   intent(out) :: nm
        real(real32), allocatable, intent(out) :: tab(:,:,:)
        real(real64), parameter :: TWOPI_ = 2.d0 * acos(-1.d0)
        real(real64) :: th, w
        integer      :: njp, j, m, b, c, nq
        nq  = nrots / (4*js)
        njp = pad(nq + 1, mult)
        nm  = pad((nb + 1)/2, 8)
        if( .not. weighted ) nm = pad(nm, 16)
        allocate(tab(nm,njp,4), source=0.)
        do c = 1, 4
            do j = 0, nq
                do m = 0, nm - 1
                    b = 2*m + merge(1, 0, c == 2 .or. c == 4)
                    if( b >= nb ) cycle
                    w = 1.d0
                    if( weighted ) w = merge(1.d0, 2.d0, b == 0 .or. b == nrots/2)
                    th = TWOPI_ * real(modulo(int(b,int64)*j*js, int(nrots,int64)), real64) / real(nrots, real64)
                    tab(m+1,j+1,c) = real(w * merge(cos(th), sin(th), c <= 2), real32)
                end do
            end do
        end do
    end subroutine fold_table

    function describe( self ) result( line )
        class(pftc_match_device_mlx), intent(in) :: self
        character(len=:), allocatable :: line
        character(len=160) :: buf
        if( .not. self%exists )then
            line = 'MLX matching device, not made'
        else if( .not. self%loaded )then
            line = 'MLX matching device, no pass loaded'
        else
            write(buf,'(I0,A,I0,A,I0,A,F0.3,A,I0,A)') self%nrefs, ' references a half, ', self%nrots, ' rotations, ', self%nk,&
                &' shells, ', real(self%resident, real64) / 1024._real64**3, ' GiB resident, ', self%nflight, ' chunk(s) in flight'
            line = 'MLX matching device, '//trim(buf)
        endif
    end function describe

    ! the loaded pass released: its arrays, its kernels and its count on the budget
    subroutine drop( self )
        class(pftc_match_device_mlx), intent(inout) :: self
        integer :: ih, imap
        if( allocated(self%maps) )then
            do imap = 1, size(self%maps)
                associate( m => self%maps(imap) )
                    call m%koff%kill()
                    call m%kmin%kill()
                    call m%gs%kill()
                    call m%shm%kill()
                    call m%tabc%kill()
                    call m%tabs%kill()
                    call m%dims%kill()
                    call m%fitpar%kill()
                    call m%copies%kill()
                    call m%psum%kill()
                    call m%ssums%kill()
                    call m%stail%kill()
                    call m%centre%kill()
                    call m%fit%kill()
                end associate
            enddo
            deallocate(self%maps)
        endif
        do ih = 1, 2
            call self%gc(ih)%kill()
            call self%gp(ih)%kill()
            call self%gh(ih)%kill()
            call self%ref(ih)%kill()
        enddo
        call self%mkoff%kill()
        call self%mkmin%kill()
        call self%tabc%kill()
        call self%tabr%kill()
        call self%cs%kill()
        call self%plus%kill()
        call self%minus%kill()
        call self%ang%kill()
        call self%half_map%kill()
        call self%dimsh%kill()
        call self%zero_cen%kill()
        call self%kspec_t%kill()
        call self%kpow_t%kill()
        call self%kspec_r%kill()
        call self%kpow_r%kill()
        call self%khalf%kill()
        call self%ksums%kill()
        call self%krtail%kill()
        call self%kpoolsort%kill()
        call self%kpoolcount%kill()
        call self%kbest%kill()
        if( allocated(self%koff) ) deallocate(self%koff)
        if( allocated(self%kmin) ) deallocate(self%kmin)
        if( allocated(self%gs)   ) deallocate(self%gs)
        if( self%resident > 0_int64 .and. associated(self%budget) )then
            call self%budget%hold_resident(-self%resident)
            call mlx_set_cache_limit(self%budget%cache_bytes())
        endif
        self%resident    = 0_int64
        self%rows_bytes  = 0_int64
        self%chunk_bytes = 0_int64
        self%loaded      = .false.
    end subroutine drop

    subroutine kill( self )
        class(pftc_match_device_mlx), intent(inout) :: self
        integer :: st
        if( self%exists ) call self%drop
        if( self%previous_device >= 0 )then
            call mlx_set_default_device(self%previous_device, status=st)
            if( associated(self%traffic) ) call self%traffic%called(1)
        endif
        self%previous_device = -1
        self%budget  => null()
        self%traffic => null()
        self%exists  = .false.
    end subroutine kill

    subroutine hold( self, n, pfts, ctfs, pft, ctf, status, message )
        class(pftc_match_device_mlx),  intent(inout) :: self
        integer,                       intent(in)    :: n
        complex,                       intent(in)    :: pfts(:,:,:)
        real,                          intent(in)    :: ctfs(:,:,:)
        class(gpu_array), allocatable, intent(inout) :: pft, ctf
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        real(real32), allocatable :: buf(:,:,:,:)
        type(mlx_array) :: a, b
        integer         :: i, k, pf, nkh
        status  = 0
        message = ''
        pf  = size(pfts,1)
        nkh = size(pfts,2)
        if( .not. self%exists .or. n < 1 .or. size(pfts,3) < n .or. any(shape(ctfs) /= shape(pfts)) )then
            status  = 1
            message = 'the particles to hold do not have one shape'
            return
        endif
        allocate(buf(2,pf,nkh,n))
        !$omp parallel do default(shared) private(i,k) proc_bind(close) schedule(static)
        do i = 1, n
            do k = 1, nkh
                buf(1,:,k,i) = real(pfts(:,k,i))
                buf(2,:,k,i) = aimag(pfts(:,k,i))
            enddo
        enddo
        !$omp end parallel do
        a = mlx_from(buf)
        b = mlx_from(ctfs(:,:,1:n))
        call self%traffic%called(2)
        call self%traffic%add_sent(GPU_SENT_PTCLS, int(n, int64) * int(12 * pf * nkh, int64))
        call hold_array(pft, a, n, 8_int64 * int(pf, int64) * int(nkh, int64) * int(n, int64))
        call hold_array(ctf, b, n, 4_int64 * int(pf, int64) * int(nkh, int64) * int(n, int64))
        call a%kill()
        call b%kill()
    end subroutine hold

    subroutine residuals( self, pft, ctf, nkh, n, slots, halves, irefs, irots, shifts, resid, status, message )
        class(pftc_match_device_mlx),  intent(inout) :: self
        class(gpu_array),              intent(in)    :: pft, ctf
        integer,                       intent(in)    :: nkh, n, slots(n), halves(n), irefs(n), irots(n)
        real,                          intent(in)    :: shifts(2,n)
        real,                          intent(out)   :: resid(:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_custom_kernel)      :: kres
        type(mlx_custom_kernel_spec) :: s
        type(mlx_array), allocatable :: a(:)
        type(mlx_array) :: ax, ac, mz, d
        real(real32), allocatable :: pz(:,:), out(:,:)
        integer,      allocatable :: which(:)
        integer :: st, ih, i, m, ne
        logical :: ok
        status  = 0
        message = ''
        resid   = 0.
        if( n < 1 ) return
        call held_array(pft, ax, ok)
        if( ok ) call held_array(ctf, ac, ok)
        if( .not. ok .or. .not. self%loaded .or. nkh < self%nk .or. size(resid,1) /= self%nk .or. size(resid,2) < n )then
            status  = 1
            message = 'residuals need a loaded pass and particles held on this device on its band'
            return
        endif
        if( any(slots < 1) .or. any(slots > pft%count) .or. any(irefs < 1) .or. any(irefs > self%nrefs) .or. any(halves < 1) .or.&
            &any(halves > 2) )then
            status  = 1
            message = 'a residual''s pose names no held particle or no loaded reference'
            return
        endif
        ! a half at a time: the poses of one half read that half's references
        do ih = 1, 2
            which = pack([(i, i=1,n)], halves == ih)
            m     = size(which)
            if( m < 1 ) cycle
            ne = max(2, m)
            allocate(pz(8,ne), source=0.)
            do i = 1, m
                pz(1,i)   = real(slots(which(i)) - 1)
                pz(2,i)   = real(irefs(which(i)) - 1)
                pz(3,i)   = real(modulo(irots(which(i)) - 1, self%nrots))
                pz(4:5,i) = shifts(:,which(i))
            enddo
            mz = mlx_from(pz)
            d  = mlx_from([self%pftsz, self%nk, nkh, m, 0, 0, 0, 0])
            s  = mlx_custom_kernel_spec()
            s%name          = 'simple_match_resid'
            s%source        = RESID_SRC
            s%cuda_source   = RESID_SRC
            s%header        = HDR
            s%input_names   = [character(len=4) :: 'x', 'c', 'ref', 'ang', 'pz', 'dims']
            s%output_names  = [character(len=3) :: 'res']
            s%grid          = [256 * ((self%nk * ne + 255) / 256), 1, 1]
            s%threadgroup   = [256, 1, 1]
            s%output_shapes = [self%nk, ne]
            s%output_ranks  = [2]
            s%output_dtypes = [MLX_DTYPES%float32]
            call kres%new(s, status=st)
            if( failed(st, 'the residuals'' kernel', status, message) ) return
            call kres%apply([ax, ac, self%ref(ih), self%ang, mz, d], a, st)
            if( failed(st, 'the residuals', status, message) ) return
            allocate(out(self%nk,ne))
            call mlx_to(out, a(1), status=st)
            if( failed(st, 'the residuals'' fetch', status, message) ) return
            call self%traffic%called(5)
            call self%traffic%add_sent(GPU_SENT_POSES, int(m, int64) * 32_int64)
            call self%traffic%add_fetched(GPU_FETCHED_RESIDUALS, int(m, int64) * 4_int64 * int(self%nk, int64))
            do i = 1, m
                resid(:,which(i)) = out(:,i)
            enddo
            call a(1)%kill()
            call mz%kill()
            call d%kill()
            call kres%kill()
            deallocate(pz, out)
        enddo
        call ax%kill()
        call ac%kill()
    end subroutine residuals

end module simple_pftc_match_device_mlx
