!@descr: the continuous view cost's device on the GPU through mlx-fortran: one kernel cuts the sections of a tile of entries in their particles' frames and sums their residual terms a shell
! Made by the view cost's factory and held behind the port. It knows arrays, never a calculator. One thread calls
! it, outside every parallel region. The kernel is the host's arithmetic in float32, a thread a shell of an entry:
! over the ring's samples the quadratic B-spline value and gradient of the reference at the turned position, the
! section's three pose derivatives, the shifted and transferred model against the particle, and the sums of the
! squared residual, the gradient and the Gauss-Newton matrix. One text is the Metal and the CUDA source.
module simple_pftc_view_device_mlx
use, intrinsic :: iso_c_binding,   only: c_loc, c_f_pointer
use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
use omp_lib,                       only: omp_get_wtime
use mlxf,                          only: mlx_array, mlx_custom_kernel, mlx_custom_kernel_spec, mlx_from_checked, mlx_to, mlx_eval, &
    &mlx_from, mlx_take, &
    &mlx_set_default_device, mlx_default_device, mlx_set_cache_limit, mlx_active_memory, mlx_synchronize, mlx_last_error, &
    &mlx_slice, mlx_peak_memory, mlx_reset_peak_memory, mlx_cache_memory, MLX_DEVICES, MLX_DTYPES
use simple_pftc_view_device,       only: pftc_view_device, VIEW_NGEOM, VIEW_NSUMS, VIEW_NLANE, VIEW_NSOL
use simple_gpu_array_device,       only: gpu_array
use simple_gpu_array_mlx,          only: held_array, GPU_KERNEL_PLAIN
use simple_gpu_budget,             only: gpu_budget
use simple_gpu_traffic,            only: gpu_traffic, GPU_SENT_VOLUMES, GPU_SENT_PTCLS, GPU_SENT_PAIRS, GPU_FETCHED_VIEW_SUMS, &
    &GPU_START_DEVICE
implicit none

public :: pftc_view_device_mlx
private

integer,          parameter :: THREADGROUP   = 64
integer,          parameter :: TILE_MAX      = 1024             ! the most entries of one kernel call
integer,          parameter :: NPAR          = 7
integer,          parameter :: NSTATE        = 44               ! a solve's numbers
integer,          parameter :: ST_PHASE      = 38               ! among them: 0 ended, 1 a trial waits for its terms, 2 the start does
integer,          parameter :: SOLVE_THREADS = 128              ! the threads of a solve's group
integer(int64),   parameter :: INDEX_MAX     = 4294967295_int64 ! the kernel indexes with 32 unsigned bits
real(real32),     parameter :: TRIAL_TOL     = 1.e-4_real32
character(len=1), parameter :: NL            = achar(10)
! Metal's and CUDA's spellings: the shell ik and the entry e of a thread, rounding with halves away from zero (the
! host's nint), a value held between two bounds (a NaN goes to a bound), the cosine and the sine
character(len=*), parameter :: METAL_PREFIX = &
    &'uint ik = thread_position_in_grid.x;'//NL// &
    &'uint e = thread_position_in_grid.y;'//NL// &
    &'#define RNDF(x) metal::round(x)'//NL// &
    &'#define HOLDF(x, a, b) metal::fmin(metal::fmax(x, a), b)'//NL// &
    &'#define COSF(x) metal::cos(x)'//NL// &
    &'#define SINF(x) metal::sin(x)'//NL
character(len=*), parameter :: CUDA_PREFIX = &
    &'typedef unsigned int uint;'//NL// &
    &'uint ik = blockIdx.x * blockDim.x + threadIdx.x;'//NL// &
    &'uint e = blockIdx.y * blockDim.y + threadIdx.y;'//NL// &
    &'#define RNDF(x) roundf(x)'//NL// &
    &'#define HOLDF(x, a, b) fminf(fmaxf(x, a), b)'//NL// &
    &'#define COSF(x) cosf(x)'//NL// &
    &'#define SINF(x) sinf(x)'//NL
! The buffers, indexed as the host's arrays in column order from zero: cube (2, lw+1, 2lw+1, 2lw+1, nrefs) the
! references' real and imaginary parts, ptcl (2, pftsz, nk, n) and ctf (pftsz, nk, n) the particles, ring
! (2, pftsz), geom (19, tile) and idx (2, tile) the entries, par the first shell, the lattice's points a unit, lw,
! the shift phase's two factors, the ring's step and the entries in this call; sums is (21, nk, tile). A sample's
! nearest lattice point is held inside the window, so no pose reads outside the cube
! The view cost's sizes from the buffers, and one ring sample of one shell: the quadratic B-spline value and
! gradient of the reference at the turned position, the section's pose derivatives, the shifted and transferred
! model against the particle, added to acc (21); gq is the entry's geometry
character(len=*), parameter :: VIEW_PARAMS = &
    &'uint pftsz = ring_shape[0];'//NL// &
    &'uint nk = ctf_shape[1];'//NL// &
    &'float padf = par[1];'//NL// &
    &'int lw = int(par[2]);'//NL// &
    &'float ax = par[3];'//NL// &
    &'float ay = par[4];'//NL// &
    &'float dang = par[5];'//NL// &
    &'float rhi = float(lw - 1);'//NL// &
    &'float rlo = -rhi;'//NL// &
    &'uint n1 = uint(lw + 1);'//NL// &
    &'uint n2 = uint(2 * lw + 1);'//NL
character(len=*), parameter :: VIEW_SAMPLE = &
    &'  float u1 = ring[2 * p];'//NL// &
    &'  float u2 = ring[2 * p + 1];'//NL// &
    &'  float q1 = kk * (ct * u1 + st * u2);'//NL// &
    &'  float q2 = kk * (ct * u2 - st * u1);'//NL// &
    &'  int i0[3];'//NL// &
    &'  float w[3][3];'//NL// &
    &'  float d[3][3];'//NL// &
    &'  for (int a = 0; a < 3; ++a) {'//NL// &
    &'    float loc = padf * (q1 * gq[a] + q2 * gq[3 + a]);'//NL// &
    &'    float r = HOLDF(RNDF(loc), rlo, rhi);'//NL// &
    &'    float t = loc - r;'//NL// &
    &'    i0[a] = int(r) - 1;'//NL// &
    &'    w[a][0] = 0.5f * (t - 0.5f) * (t - 0.5f);'//NL// &
    &'    w[a][1] = 0.75f - t * t;'//NL// &
    &'    w[a][2] = 0.5f * (t + 0.5f) * (t + 0.5f);'//NL// &
    &'    d[a][0] = t - 0.5f;'//NL// &
    &'    d[a][1] = -2.0f * t;'//NL// &
    &'    d[a][2] = t + 0.5f;'//NL// &
    &'  }'//NL// &
    &'  float ar = 0.0f;'//NL// &
    &'  float ai = 0.0f;'//NL// &
    &'  {'//NL// &
    &'    int th = i0[0] + 1;'//NL// &
    &'    int tk = i0[1] + 1;'//NL// &
    &'    int tm = i0[2] + 1;'//NL// &
    &'    float sg = 1.0f;'//NL// &
    &'    if (th < 0) { th = -th; tk = -tk; tm = -tm; sg = -1.0f; }'//NL// &
    &'    uint pos = 2 * (cbase + uint(th) + n1 * (uint(tk + lw) + n2 * uint(tm + lw)));'//NL// &
    &'    ar = cube[pos];'//NL// &
    &'    ai = sg * cube[pos + 1];'//NL// &
    &'  }'//NL// &
    &'  float vr = 0.0f; float vi = 0.0f;'//NL// &
    &'  float gr[3]; float gi[3];'//NL// &
    &'  for (int a = 0; a < 3; ++a) { gr[a] = 0.0f; gi[a] = 0.0f; }'//NL// &
    &'  for (int l = 0; l < 3; ++l) {'//NL// &
    &'    for (int j = 0; j < 3; ++j) {'//NL// &
    &'      float wyz = w[1][j] * w[2][l];'//NL// &
    &'      float dyz = d[1][j] * w[2][l];'//NL// &
    &'      float wdz = w[1][j] * d[2][l];'//NL// &
    &'      for (int i = 0; i < 3; ++i) {'//NL// &
    &'        int th = i0[0] + i;'//NL// &
    &'        int tk = i0[1] + j;'//NL// &
    &'        int tm = i0[2] + l;'//NL// &
    &'        float sg = 1.0f;'//NL// &
    &'        if (th < 0) { th = -th; tk = -tk; tm = -tm; sg = -1.0f; }'//NL// &
    &'        uint pos = 2 * (cbase + uint(th) + n1 * (uint(tk + lw) + n2 * uint(tm + lw)));'//NL// &
    &'        float fr = cube[pos] - ar;'//NL// &
    &'        float fi = sg * cube[pos + 1] - ai;'//NL// &
    &'        float c0 = w[0][i] * wyz;'//NL// &
    &'        float c1 = d[0][i] * wyz;'//NL// &
    &'        float c2 = w[0][i] * dyz;'//NL// &
    &'        float c3 = w[0][i] * wdz;'//NL// &
    &'        vr += c0 * fr; vi += c0 * fi;'//NL// &
    &'        gr[0] += c1 * fr; gi[0] += c1 * fi;'//NL// &
    &'        gr[1] += c2 * fr; gi[1] += c2 * fi;'//NL// &
    &'        gr[2] += c3 * fr; gi[2] += c3 * fi;'//NL// &
    &'      }'//NL// &
    &'    }'//NL// &
    &'  }'//NL// &
    &'  vr += ar;'//NL// &
    &'  vi += ai;'//NL// &
    &'  float sr[3]; float si[3];'//NL// &
    &'  for (int a = 0; a < 3; ++a) {'//NL// &
    &'    sr[a] = padf * (gq[3 * a] * gr[0] + gq[3 * a + 1] * gr[1] + gq[3 * a + 2] * gr[2]);'//NL// &
    &'    si[a] = padf * (gq[3 * a] * gi[0] + gq[3 * a + 1] * gi[1] + gq[3 * a + 2] * gi[2]);'//NL// &
    &'  }'//NL// &
    &'  float crr = q1 * sr[1] - q2 * sr[0];'//NL// &
    &'  float cri = q1 * si[1] - q2 * si[0];'//NL// &
    &'  float phi = ax * q1 * sx + ay * q2 * sy;'//NL// &
    &'  float dphi = dang * (ax * q2 * sx - ay * q1 * sy);'//NL// &
    &'  float jr[5]; float ji[5];'//NL// &
    &'  jr[0] = -ax * q1 * vi; ji[0] = ax * q1 * vr;'//NL// &
    &'  jr[1] = -ay * q2 * vi; ji[1] = ay * q2 * vr;'//NL// &
    &'  jr[2] = -dphi * vi - dang * crr; ji[2] = dphi * vr - dang * cri;'//NL// &
    &'  for (int a = 0; a < 2; ++a) {'//NL// &
    &'    float s = gq[9 + 3 * a] * q2 - gq[10 + 3 * a] * q1;'//NL// &
    &'    jr[3 + a] = -(gq[11 + 3 * a] * crr + s * sr[2]);'//NL// &
    &'    ji[3 + a] = -(gq[11 + 3 * a] * cri + s * si[2]);'//NL// &
    &'  }'//NL// &
    &'  float pc = COSF(phi);'//NL// &
    &'  float ps = SINF(phi);'//NL// &
    &'  float c = ctf[pbase + p];'//NL// &
    &'  float er = c * (pc * vr - ps * vi) - ptcl[2 * (pbase + p)];'//NL// &
    &'  float ei = c * (pc * vi + ps * vr) - ptcl[2 * (pbase + p) + 1];'//NL// &
    &'  float tr = c * (er * pc + ei * ps);'//NL// &
    &'  float ti = c * (er * ps - ei * pc);'//NL// &
    &'  acc[0] += er * er + ei * ei;'//NL// &
    &'  for (int a = 0; a < 5; ++a) acc[1 + a] += tr * jr[a] - ti * ji[a];'//NL// &
    &'  float cc = c * c;'//NL// &
    &'  int o = 6;'//NL// &
    &'  for (int b = 0; b < 5; ++b) {'//NL// &
    &'    for (int a = 0; a <= b; ++a) {'//NL// &
    &'      acc[o] += cc * (jr[a] * jr[b] + ji[a] * ji[b]);'//NL// &
    &'      ++o;'//NL// &
    &'    }'//NL// &
    &'  }'//NL
character(len=*), parameter :: KERNEL_BODY = VIEW_PARAMS// &
    &'if (ik >= nk || e >= uint(par[6])) return;'//NL// &
    &'float kk = par[0] + float(ik);'//NL// &
    &'uint slot = uint(idx[2 * e]);'//NL// &
    &'float gq[19];'//NL// &
    &'for (int j = 0; j < 19; ++j) gq[j] = geom[19 * e + j];'//NL// &
    &'float ct = gq[15];'//NL// &
    &'float st = gq[16];'//NL// &
    &'float sx = gq[17];'//NL// &
    &'float sy = gq[18];'//NL// &
    &'uint pbase = pftsz * (ik + nk * slot);'//NL// &
    &'uint cbase = n1 * n2 * n2 * uint(idx[2 * e + 1]);'//NL// &
    &'float acc[21];'//NL// &
    &'for (int j = 0; j < 21; ++j) acc[j] = 0.0f;'//NL// &
    &'for (uint p = 0; p < pftsz; ++p) {'//NL// &
    &VIEW_SAMPLE// &
    &'}'//NL// &
    &'uint ob = 21 * (ik + nk * e);'//NL// &
    &'for (int j = 0; j < 21; ++j) sums[ob + j] = acc[j];'//NL
! A solve's whole loop, a threadgroup a solve: each round every thread sums its share of the ring samples of all
! shells under the half's weights and the threads meet; thread 0 reduces (compensated), adds the shift prior and
! takes the host solver's step in float32 (the trial taken or refused, the damping, the stops, the free
! coordinates of the box, the damped system by Cholesky, the step held in the box, the predicted reduction); the
! next point's geometry goes to the threads through threadgroup memory. A solve leaves the loop at its end.
! state and so (44, tile): the point (5), the trial (5), the cost, the gradient (5), the matrix's upper triangle
! (15), the damping and its multiplier, the rejections in a row, the iterations, the accepted steps, whether a
! step met the box, the phase, the predicted reduction, the cost it is measured from, the evaluations, the
! start's cost, the status, whether the start was evaluated
character(len=*), parameter :: SOLVE_HEADER = GPU_KERNEL_PLAIN// &
    &'#ifdef __METAL_VERSION__'//NL// &
    &'#define RNDF(x) metal::round(x)'//NL// &
    &'#define HOLDF(x, a, b) metal::fmin(metal::fmax(x, a), b)'//NL// &
    &'#define COSF(x) metal::cos(x)'//NL// &
    &'#define SINF(x) metal::sin(x)'//NL// &
    &'#else'//NL// &
    &'#define RNDF(x) roundf(x)'//NL// &
    &'#define HOLDF(x, a, b) fminf(fmaxf(x, a), b)'//NL// &
    &'#define COSF(x) cosf(x)'//NL// &
    &'#define SINF(x) sinf(x)'//NL// &
    &'#endif'//NL
character(len=*), parameter :: SOLVE_BODY = &
    &'const int NS = 44, NL = 31;'//NL// &
    &VIEW_PARAMS// &
    &'threadgroup float part[TG * 21];'//NL// &
    &'threadgroup float gsh[20];'//NL// &
    &'const uint e = threadgroup_position_in_grid.x, lid = thread_index_in_threadgroup;'//NL// &
    &'const uint tile = idx_shape[0];'//NL// &
    &'if (e >= tile) return;'//NL// &
    &'const uint sb = NS * e, lb = NL * e;'//NL// &
    &'float S[NS];'//NL// &
    &'for (int j = 0; j < NS; ++j) S[j] = state[sb + j];'//NL// &
    &'if (e >= uint(par[6]) || S[37] == 0.0f) {'//NL// &
    &'  if (lid == 0) { for (int j = 0; j < NS; ++j) so[sb + j] = S[j]; so[sb + 37] = 0.0f; }'//NL// &
    &'  return;'//NL// &
    &'}'//NL// &
    &'const uint slot = uint(idx[2 * e]);'//NL// &
    &'const uint cbase = n1 * n2 * n2 * uint(idx[2 * e + 1]);'//NL// &
    &'const float eps = 1.1920929e-7f, tiny = 1.4210855e-14f, maxdamp = 8388608.0f, dfloor = 1.4901161e-8f, pfloor = 1.9073486e-6f;'//NL// &
    &'const float ptol = lane[lb + 28], atol = lane[lb + 29], stol = lane[lb + 30];'//NL// &
    &'const int maxits = int(lane[lb + 27]);'//NL// &
    &'const uint ih = uint(lane[lb + 26]) - 1u;'//NL// &
    &'const uint nq = nk * pftsz;'//NL// &
    &'float gq[19];'//NL// &
    &'for (int j = 0; j < 19; ++j) gq[j] = geom[19 * e + j];'//NL// &
    &'for (int r = 0; r < maxits + 2; ++r) {'//NL// &
    &'  if (lid == 0) { for (int j = 0; j < 19; ++j) gsh[j] = gq[j]; gsh[19] = S[37]; }'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  if (gsh[19] == 0.0f) break;'//NL// &
    &'  for (int j = 0; j < 19; ++j) gq[j] = gsh[j];'//NL// &
    &'  const float ct = gq[15], st = gq[16], sx = gq[17], sy = gq[18];'//NL// &
    &'  float tacc[21];'//NL// &
    &'  for (int j = 0; j < 21; ++j) tacc[j] = 0.0f;'//NL// &
    &'  for (uint q = lid; q < nq; q += uint(TG)) {'//NL// &
    &'    const uint ik = q / pftsz, p = q % pftsz;'//NL// &
    &'    const float kk = par[0] + float(ik);'//NL// &
    &'    const float wsh = wk[ik + nk * ih];'//NL// &
    &'    const uint pbase = pftsz * (ik + nk * slot);'//NL// &
    &'    float acc[21];'//NL// &
    &'    for (int j = 0; j < 21; ++j) acc[j] = 0.0f;'//NL// &
    &'    {'//NL// &
    &VIEW_SAMPLE// &
    &'    }'//NL// &
    &'    for (int j = 0; j < 21; ++j) tacc[j] += wsh * acc[j];'//NL// &
    &'  }'//NL// &
    &'  for (int j = 0; j < 21; ++j) part[21 * lid + j] = tacc[j];'//NL// &
    &'  threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'  if (lid == 0) {'//NL// &
    &'    float acc[21], cmp[21];'//NL// &
    &'    for (int j = 0; j < 21; ++j) { acc[j] = 0.0f; cmp[j] = 0.0f; }'//NL// &
    &'    for (int t = 0; t < TG; ++t) {'//NL// &
    &'      for (int j = 0; j < 21; ++j) {'//NL// &
    &'        const float y = part[21 * t + j] - cmp[j];'//NL// &
    &'        const float u = acc[j] + y;'//NL// &
    &'        cmp[j] = (u - acc[j]) - y;'//NL// &
    &'        acc[j] = u;'//NL// &
    &'      }'//NL// &
    &'    }'//NL// &
    &'    const float inv = lane[lb + 25];'//NL// &
    &'    float ft = acc[0] * inv, gt[5], ct[15];'//NL// &
    &'    for (int a = 0; a < 5; ++a) gt[a] = 2.0f * acc[1 + a] * inv;'//NL// &
    &'    for (int a = 0; a < 15; ++a) ct[a] = 2.0f * acc[6 + a] * inv;'//NL// &
    &'    const float pw = lane[lb + 24];'//NL// &
    &'    if (pw > 0.0f) {'//NL// &
    &'      ft += pw * (S[5] * S[5] + S[6] * S[6]);'//NL// &
    &'      gt[0] += 2.0f * pw * S[5]; gt[1] += 2.0f * pw * S[6];'//NL// &
    &'      ct[0] += 2.0f * pw; ct[2] += 2.0f * pw;'//NL// &
    &'    }'//NL// &
    &'    bool fin = K_ABS(ft) < 3.0e38f;'//NL// &
    &'    for (int a = 0; a < 5; ++a) fin = fin && (K_ABS(gt[a]) < 3.0e38f);'//NL// &
    &'    for (int a = 0; a < 15; ++a) fin = fin && (K_ABS(ct[a]) < 3.0e38f);'//NL// &
    &'    float mu = S[31], rm = S[32], consec = S[33], niter = S[34], nacc = S[35], bt = S[36], stat = S[42];'//NL// &
    &'    bool done = false;'//NL// &
    &'    if (S[37] == 2.0f) {'//NL// &
    &'      S[40] = 1.0f; S[41] = ft; S[43] = 1.0f; S[10] = ft;'//NL// &
    &'      if (!fin) { stat = 5.0f; done = true; }'//NL// &
    &'      else {'//NL// &
    &'        for (int a = 0; a < 5; ++a) S[11 + a] = gt[a];'//NL// &
    &'        for (int a = 0; a < 15; ++a) S[16 + a] = ct[a];'//NL// &
    &'        mu = 1.0e-3f; rm = 4.0f; consec = 0.0f; niter = 0.0f; nacc = 0.0f; bt = 0.0f; stat = 6.0f;'//NL// &
    &'      }'//NL// &
    &'    } else {'//NL// &
    &'      S[40] += 1.0f;'//NL// &
    &'      if (!fin) {'//NL// &
    &'        consec += 1.0f; mu = (mu * rm < maxdamp) ? mu * rm : maxdamp; rm = (2.0f * rm < maxdamp) ? 2.0f * rm : maxdamp;'//NL// &
    &'        stat = (nacc > 0.0f) ? 1.0f : 5.0f;'//NL// &
    &'        if (consec >= 8.0f) done = true;'//NL// &
    &'      } else {'//NL// &
    &'        const float actual = S[39] - ft, ratio = actual / S[38];'//NL// &
    &'        if (!(actual > 0.0f && ratio >= 0.25f)) {'//NL// &
    &'          consec += 1.0f; mu = (mu * rm < maxdamp) ? mu * rm : maxdamp; rm = (2.0f * rm < maxdamp) ? 2.0f * rm : maxdamp;'//NL// &
    &'          if (consec >= 8.0f) { stat = (nacc > 0.0f) ? 1.0f : ((bt > 0.0f) ? 4.0f : 2.0f); done = true; }'//NL// &
    &'        } else {'//NL// &
    &'          const float af = K_ABS(S[39]);'//NL// &
    &'          const float relred = actual / ((af > tiny) ? af : tiny);'//NL// &
    &'          S[10] = ft;'//NL// &
    &'          for (int a = 0; a < 5; ++a) { S[11 + a] = gt[a]; S[a] = S[5 + a]; }'//NL// &
    &'          for (int a = 0; a < 15; ++a) S[16 + a] = ct[a];'//NL// &
    &'          if (ratio > 0.75f) mu = (0.5f * mu > eps) ? 0.5f * mu : eps;'//NL// &
    &'          nacc += 1.0f; consec = 0.0f; rm = 4.0f; stat = 1.0f;'//NL// &
    &'          if (relred < atol) done = true;'//NL// &
    &'        }'//NL// &
    &'      }'//NL// &
    &'    }'//NL// &
    &'    float lo[5], up[5], g[5], C[5][5];'//NL// &
    &'    for (int a = 0; a < 5; ++a) { lo[a] = lane[lb + 14 + a]; up[a] = lane[lb + 19 + a]; g[a] = S[11 + a]; }'//NL// &
    &'    { int o = 0; for (int b = 0; b < 5; ++b) for (int a = 0; a <= b; ++a) { C[a][b] = S[16 + o]; C[b][a] = S[16 + o]; ++o; } }'//NL// &
    &'    bool have = false;'//NL// &
    &'    float pred = 0.0f;'//NL// &
    &'    const float totf = S[10];'//NL// &
    &'    while (!done && niter < float(maxits)) {'//NL// &
    &'      niter += 1.0f;'//NL// &
    &'      bool fr[5];'//NL// &
    &'      float sg[5], M[5][5];'//NL// &
    &'      float gn = 0.0f;'//NL// &
    &'      for (int a = 0; a < 5; ++a) {'//NL// &
    &'        fr[a] = !((S[a] <= lo[a] && g[a] > 0.0f) || (S[a] >= up[a] && g[a] < 0.0f));'//NL// &
    &'        sg[a] = fr[a] ? g[a] : 0.0f;'//NL// &
    &'        gn += sg[a] * sg[a];'//NL// &
    &'      }'//NL// &
    &'      if (K_SQRT(gn) < stol) { stat = (nacc > 0.0f) ? 1.0f : 2.0f; done = true; break; }'//NL// &
    &'      float cs = 0.0f;'//NL// &
    &'      for (int a = 0; a < 5; ++a) for (int b = 0; b < 5; ++b) {'//NL// &
    &'        float v = (fr[a] && fr[b]) ? C[a][b] : ((a == b) ? 1.0f : 0.0f);'//NL// &
    &'        M[a][b] = v;'//NL// &
    &'      }'//NL// &
    &'      for (int a = 0; a < 5; ++a) if (sg[a] == 0.0f && M[a][a] == 0.0f) {'//NL// &
    &'        for (int b = 0; b < 5; ++b) { M[a][b] = 0.0f; M[b][a] = 0.0f; }'//NL// &
    &'        M[a][a] = 1.0f;'//NL// &
    &'      }'//NL// &
    &'      for (int a = 0; a < 5; ++a) for (int b = 0; b < 5; ++b) { const float v = K_ABS(M[a][b]); if (v > cs) cs = v; }'//NL// &
    &'      if (cs < tiny) cs = tiny;'//NL// &
    &'      for (int a = 0; a < 5; ++a) {'//NL// &
    &'        float d = M[a][a];'//NL// &
    &'        if (dfloor * cs > d) d = dfloor * cs;'//NL// &
    &'        if (tiny > d) d = tiny;'//NL// &
    &'        M[a][a] += mu * d;'//NL// &
    &'      }'//NL// &
    &'      float ms = 0.0f;'//NL// &
    &'      for (int a = 0; a < 5; ++a) for (int b = 0; b < 5; ++b) { const float v = K_ABS(M[a][b]); if (v > ms) ms = v; }'//NL// &
    &'      bool ok = ms > tiny;'//NL// &
    &'      float Lw[5][5], y[5], s[5];'//NL// &
    &'      const float pf = pfloor * ms;'//NL// &
    &'      for (int i = 0; i < 5 && ok; ++i) {'//NL// &
    &'        for (int j = 0; j < i; ++j) {'//NL// &
    &'          float v = M[i][j];'//NL// &
    &'          for (int q = 0; q < j; ++q) v -= Lw[i][q] * Lw[j][q];'//NL// &
    &'          Lw[i][j] = v / Lw[j][j];'//NL// &
    &'        }'//NL// &
    &'        float p = M[i][i];'//NL// &
    &'        for (int q = 0; q < i; ++q) p -= Lw[i][q] * Lw[i][q];'//NL// &
    &'        if (!(p > pf) || !(K_ABS(p) < 3.0e38f)) ok = false; else Lw[i][i] = K_SQRT(p);'//NL// &
    &'      }'//NL// &
    &'      if (ok) {'//NL// &
    &'        for (int i = 0; i < 5; ++i) {'//NL// &
    &'          float v = -sg[i];'//NL// &
    &'          for (int q = 0; q < i; ++q) v -= Lw[i][q] * y[q];'//NL// &
    &'          y[i] = v / Lw[i][i];'//NL// &
    &'        }'//NL// &
    &'        for (int i = 4; i >= 0; --i) {'//NL// &
    &'          float v = y[i];'//NL// &
    &'          for (int q = i + 1; q < 5; ++q) v -= Lw[q][i] * s[q];'//NL// &
    &'          s[i] = v / Lw[i][i];'//NL// &
    &'        }'//NL// &
    &'        for (int i = 0; i < 5; ++i) ok = ok && (K_ABS(s[i]) < 3.0e38f);'//NL// &
    &'      }'//NL// &
    &'      if (!ok) {'//NL// &
    &'        consec += 1.0f; mu = (mu * rm < maxdamp) ? mu * rm : maxdamp; rm = (2.0f * rm < maxdamp) ? 2.0f * rm : maxdamp;'//NL// &
    &'        if (consec >= 8.0f) { stat = (nacc > 0.0f) ? 1.0f : ((bt > 0.0f) ? 4.0f : 2.0f); done = true; break; }'//NL// &
    &'        continue;'//NL// &
    &'      }'//NL// &
    &'      bool bounded = false;'//NL// &
    &'      for (int a = 0; a < 5; ++a) {'//NL// &
    &'        if (S[a] + s[a] < lo[a]) { s[a] = lo[a] - S[a]; bounded = true; }'//NL// &
    &'        else if (S[a] + s[a] > up[a]) { s[a] = up[a] - S[a]; bounded = true; }'//NL// &
    &'      }'//NL// &
    &'      if (bounded) bt = 1.0f;'//NL// &
    &'      pred = 0.0f;'//NL// &
    &'      for (int a = 0; a < 5; ++a) {'//NL// &
    &'        float cv = 0.0f;'//NL// &
    &'        for (int b = 0; b < 5; ++b) cv += C[a][b] * s[b];'//NL// &
    &'        pred -= g[a] * s[a] + 0.5f * s[a] * cv;'//NL// &
    &'      }'//NL// &
    &'      if (!(K_ABS(pred) < 3.0e38f)) { stat = (nacc > 0.0f) ? 1.0f : 5.0f; done = true; break; }'//NL// &
    &'      if (pred <= 0.0f) {'//NL// &
    &'        consec += 1.0f; mu = (mu * rm < maxdamp) ? mu * rm : maxdamp; rm = (2.0f * rm < maxdamp) ? 2.0f * rm : maxdamp;'//NL// &
    &'        if (consec >= 8.0f) { stat = (nacc > 0.0f) ? 1.0f : ((bt > 0.0f) ? 4.0f : 2.0f); done = true; break; }'//NL// &
    &'        continue;'//NL// &
    &'      }'//NL// &
    &'      const float at = K_ABS(totf);'//NL// &
    &'      if (pred < ptol * ((at > tiny) ? at : tiny)) { stat = (nacc > 0.0f) ? 1.0f : ((bt > 0.0f) ? 4.0f : 2.0f); done = true; break; }'//NL// &
    &'      for (int a = 0; a < 5; ++a) {'//NL// &
    &'        float v = S[a] + s[a];'//NL// &
    &'        if (v < lo[a]) v = lo[a];'//NL// &
    &'        if (v > up[a]) v = up[a];'//NL// &
    &'        S[5 + a] = v;'//NL// &
    &'      }'//NL// &
    &'      have = true;'//NL// &
    &'      break;'//NL// &
    &'    }'//NL// &
    &'    if (!have) done = true;'//NL// &
    &'    S[31] = mu; S[32] = rm; S[33] = consec; S[34] = niter; S[35] = nacc; S[36] = bt; S[42] = stat;'//NL// &
    &'    S[37] = done ? 0.0f : 1.0f; S[38] = pred; S[39] = totf;'//NL// &
    &'    float G[19];'//NL// &
    &'    for (int j = 0; j < 19; ++j) G[j] = 0.0f;'//NL// &
    &'    if (!done) {'//NL// &
    &'      const float w1 = S[8], w2 = S[9];'//NL// &
    &'      const float t2 = w1 * w1 + w2 * w2, t = K_SQRT(t2);'//NL// &
    &'      float s1, c1, a1;'//NL// &
    &'      if (t < 0.5f) {'//NL// &
    &'        s1 = 1.0f + t2 * (-1.0f / 6.0f + t2 * (1.0f / 120.0f + t2 * (-1.0f / 5040.0f + t2 / 362880.0f)));'//NL// &
    &'        c1 = 0.5f + t2 * (-1.0f / 24.0f + t2 * (1.0f / 720.0f + t2 * (-1.0f / 40320.0f + t2 / 3628800.0f)));'//NL// &
    &'        a1 = 1.0f / 6.0f + t2 * (-1.0f / 120.0f + t2 * (1.0f / 5040.0f + t2 * (-1.0f / 362880.0f + t2 / 39916800.0f)));'//NL// &
    &'      } else {'//NL// &
    &'        const float sh = K_SIN(0.5f * t);'//NL// &
    &'        s1 = K_SIN(t) / t; c1 = 2.0f * sh * sh / t2; a1 = (t - K_SIN(t)) / (t2 * t);'//NL// &
    &'      }'//NL// &
    &'      float wx[3][3], wx2[3][3], E[3][3], J[3][3];'//NL// &
    &'      wx[0][0] = 0.0f; wx[0][1] = 0.0f; wx[0][2] = w2;'//NL// &
    &'      wx[1][0] = 0.0f; wx[1][1] = 0.0f; wx[1][2] = -w1;'//NL// &
    &'      wx[2][0] = -w2;  wx[2][1] = w1;   wx[2][2] = 0.0f;'//NL// &
    &'      for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {'//NL// &
    &'        float v = 0.0f;'//NL// &
    &'        for (int q = 0; q < 3; ++q) v += wx[i][q] * wx[q][j];'//NL// &
    &'        wx2[i][j] = v;'//NL// &
    &'      }'//NL// &
    &'      for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {'//NL// &
    &'        E[i][j] = s1 * wx[i][j] + c1 * wx2[i][j] + ((i == j) ? 1.0f : 0.0f);'//NL// &
    &'        J[i][j] = c1 * wx[i][j] + a1 * wx2[i][j] + ((i == j) ? 1.0f : 0.0f);'//NL// &
    &'      }'//NL// &
    &'      for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {'//NL// &
    &'        float v = 0.0f;'//NL// &
    &'        for (int q = 0; q < 3; ++q) v += E[i][q] * lane[lb + q + 3 * j];'//NL// &
    &'        G[3 * i + j] = v;'//NL// &
    &'      }'//NL// &
    &'      for (int a = 0; a < 2; ++a) for (int i = 0; i < 3; ++i) G[9 + 3 * a + i] = J[i][a];'//NL// &
    &'      const float ang = (S[7] - 1.0f) * par[5];'//NL// &
    &'      G[15] = K_COS(ang); G[16] = K_SIN(ang);'//NL// &
    &'      G[17] = S[5]; G[18] = S[6];'//NL// &
    &'    }'//NL// &
    &'    for (int j = 0; j < 19; ++j) gq[j] = G[j];'//NL// &
    &'  }'//NL// &
    &'}'//NL// &
    &'if (lid == 0) { for (int j = 0; j < NS; ++j) so[sb + j] = S[j]; }'//NL

type, extends(pftc_view_device) :: pftc_view_device_mlx
    private
    type(mlx_custom_kernel)        :: kernel
    type(mlx_custom_kernel)        :: ksolve                 ! a solve's whole loop
    integer                        :: kernel_shape(2) = 0    ! the shells and the tile the kernel was made for
    type(mlx_array)                :: cube                   ! the references' lattices
    type(mlx_array)                :: ptcl, ctf, ring        ! a batch's particles and the ring
    type(gpu_budget),  pointer     :: budget  => null()      ! the pass's: this part's share of the device
    type(gpu_traffic), pointer     :: traffic => null()      ! the pass's: what crosses is counted there
    real(real32),      allocatable :: geom_tile(:,:)         ! (VIEW_NGEOM, tile) a call's geometry
    integer(int32),    allocatable :: idx_tile(:,:)          ! (2, tile) a call's particle slots and references, from zero
    real(real32),      allocatable :: sums_tile(:,:,:)       ! (VIEW_NSUMS, nk, tile) a call's fetched sums
    real(real32)                   :: par(NPAR)  = 0._real32
    integer(int64)                 :: ref_bytes  = 0_int64   ! resident: the references
    integer(int64)                 :: ptcl_bytes = 0_int64   ! resident: the batch's particles
    integer(int64)                 :: nentries   = 0_int64
    integer(int64)                 :: ncalls     = 0_int64
    real(real64)                   :: seconds(3) = 0._real64 ! the uploads, the kernels, the fetches
    integer                        :: lw = 0, nrefs = 0, pftsz = 0, nk = 0, nptcls = 0, tile = 0
    integer                        :: previous_device = -1   ! MLX's default device before this one took the GPU
    logical                        :: exists          = .false.
  contains
    procedure :: new
    procedure :: check_refs
    procedure :: load_refs
    procedure :: load_ptcls
    procedure          :: load_held
    procedure, private :: loaded_batch
    procedure :: capacity
    procedure :: eval
    procedure :: solve
    procedure :: describe
    procedure :: kill
    procedure, private :: eval_tile
    procedure, private :: solve_tiles
    procedure, private :: hold
    procedure, private :: drop_refs
    procedure, private :: drop_ptcls
end type pftc_view_device_mlx

contains

    ! Takes the GPU as MLX's default device and proves the kernel on a trial of one entry; status 0, or the
    ! library's message
    subroutine new( self, budget, traffic, status, message )
        class(pftc_view_device_mlx),    intent(inout) :: self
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
        call self%hold(0_int64)
        call mlx_reset_peak_memory()
        call traffic%called(1)
        call trial(self, status, message)
        if( status /= 0 )then
            call self%kill
            return
        endif
        ! the trial is not an evaluation of the owner's
        self%nentries = 0_int64
        self%ncalls   = 0_int64
        self%seconds  = 0._real64
        call traffic%add_startup(GPU_START_DEVICE, omp_get_wtime() - t0)
    end subroutine new

    ! One entry on a constant real reference (its own Friedel mate) and a zero particle: the kernel's source is
    ! compiled at its first evaluation, so a back end that refuses it says so here; the spline's weights sum to
    ! one and its slopes to zero, so the squared residual is the constant's over the ring and the gradient is zero
    subroutine trial( self, status, message )
        class(pftc_view_device_mlx),   intent(inout) :: self
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        integer,         parameter :: LW = 4, PFTSZ = 3
        complex(real32), parameter :: VALUE = (1.5_real32, 0._real32)
        complex(real32), target    :: cube(0:LW,-LW:LW,-LW:LW,1), pfts(PFTSZ,1,1)
        real(real32) :: ctfs(PFTSZ,1,1), ring(2,PFTSZ), geom(VIEW_NGEOM,1), sums(VIEW_NSUMS,1,1), expected
        integer      :: p
        cube = VALUE
        pfts = cmplx(0._real32, 0._real32, kind=real32)
        ctfs = 1._real32
        do p = 1, PFTSZ
            ring(:,p) = [sin(real(p - 1, real32)), -cos(real(p - 1, real32))]
        end do
        geom       = 0._real32
        geom(1,1)  = 1._real32
        geom(5,1)  = 1._real32
        geom(9,1)  = 1._real32
        geom(16,1) = 1._real32
        call self%load_refs(LW, 1, cube, 1, status, message)
        if( status == 0 ) call self%load_ptcls(PFTSZ, 1, 1, 1, pfts, ctfs, ring, [0.1_real32, 0.1_real32], 0.1_real32, status, message)
        if( status == 0 ) call self%eval(1, [1], [1], geom, sums, status, message)
        expected = real(PFTSZ, real32) * real(VALUE * conjg(VALUE))
        if( status /= 0 )then
            message = 'the view cost''s kernel does not compile or run: '//message
        else if( .not. abs(sums(1,1,1) - expected) <= TRIAL_TOL * expected .or. .not. all(abs(sums(2:6,1,1)) <= TRIAL_TOL) )then
            status  = 1
            message = 'the view cost''s kernel gives wrong sums on its trial'
        endif
        call self%drop_ptcls
        call self%drop_refs
    end subroutine trial

    ! nbytes more are resident (negative: released): the budget counts them, and MLX's cache is capped at what
    ! the budget leaves it
    subroutine hold( self, nbytes )
        class(pftc_view_device_mlx), intent(inout) :: self
        integer(int64),              intent(in)    :: nbytes
        call self%budget%hold_resident(nbytes)
        call mlx_set_cache_limit(self%budget%cache_bytes())
        call self%traffic%called(1)
    end subroutine hold

    subroutine drop_refs( self )
        class(pftc_view_device_mlx), intent(inout) :: self
        call self%cube%kill()
        if( self%ref_bytes > 0_int64 ) call self%hold(-self%ref_bytes)
        self%ref_bytes = 0_int64
        self%lw        = 0
        self%nrefs     = 0
    end subroutine drop_refs

    subroutine drop_ptcls( self )
        class(pftc_view_device_mlx), intent(inout) :: self
        call self%ptcl%kill()
        call self%ctf%kill()
        call self%ring%kill()
        if( self%ptcl_bytes > 0_int64 ) call self%hold(-self%ptcl_bytes)
        self%ptcl_bytes = 0_int64
        self%nptcls     = 0
    end subroutine drop_ptcls

    subroutine check_refs( self, lw, nrefs, padf, status, message )
        class(pftc_view_device_mlx),   intent(in)  :: self
        integer,                       intent(in)  :: lw, nrefs, padf
        integer,                       intent(out) :: status
        character(len=:), allocatable, intent(out) :: message
        integer(int64) :: side, max_plane, nbytes
        status  = 1
        message = ''
        if( .not. self%exists )then
            message = 'the device was not made'
            return
        endif
        if( lw < 2 .or. nrefs < 1 .or. padf < 1 )then
            message = 'the references'' lattice needs a window, a reference and a positive padding'
            return
        endif
        side = 2_int64 * lw + 1_int64
        max_plane = INDEX_MAX / (2_int64 * nrefs) / (int(lw,int64) + 1_int64)
        if( side > max_plane / side )then
            message = 'the references do not fit the kernel''s 32-bit index'
            return
        endif
        nbytes = 8_int64 * (int(lw,int64) + 1_int64) * side**2 * nrefs
        if( self%budget%largest_buffer() >= 0_int64 .and. nbytes > self%budget%largest_buffer() )then
            message = 'the references are larger than the device''s largest buffer'
            return
        endif
        if( nbytes > self%budget%share_bytes() - self%budget%tile_bytes() - (self%budget%resident_bytes() - self%ref_bytes) )then
            message = 'the references do not fit this part''s share of the device'
            return
        endif
        status = 0
    end subroutine check_refs

    subroutine load_refs( self, lw, nrefs, cube, padf, status, message )
        class(pftc_view_device_mlx),   intent(inout) :: self
        integer,                       intent(in)    :: lw, nrefs, padf
        complex,          target,      intent(in)    :: cube(0:lw,-lw:lw,-lw:lw,nrefs)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        real(real32), pointer, contiguous :: parts(:,:,:,:,:)
        integer(int64) :: nbytes
        real(real64)   :: t0
        call self%check_refs(lw, nrefs, padf, status, message)
        call self%drop_refs
        if( status /= 0 ) return
        nbytes = 8_int64 * size(cube, kind=int64)
        t0 = omp_get_wtime()
        call c_f_pointer(c_loc(cube), parts, [2, lw + 1, 2*lw + 1, 2*lw + 1, nrefs])
        call mlx_from_checked(parts, self%cube, status)
        call self%traffic%called(1)
        if( status == 0 )then
            call mlx_eval(self%cube, status=status)
            call self%traffic%called(1)
        endif
        if( status /= 0 )then
            message = 'the upload of the references failed: '//mlx_last_error()
            call self%cube%kill()
            return
        endif
        self%lw        = lw
        self%nrefs     = nrefs
        self%par(2)    = real(padf, real32)
        self%par(3)    = real(lw, real32)
        self%ref_bytes = nbytes
        call self%hold(nbytes)
        call self%traffic%add_sent(GPU_SENT_VOLUMES, nbytes)
        self%seconds(1) = self%seconds(1) + (omp_get_wtime() - t0)
    end subroutine load_refs

    subroutine load_ptcls( self, pftsz, nk, n, kfrom, pfts, ctfs, ring, axy, dang, status, message )
        class(pftc_view_device_mlx),   intent(inout) :: self
        integer,                       intent(in)    :: pftsz, nk, n, kfrom
        complex,          target,      intent(in)    :: pfts(pftsz,nk,n)
        real,                          intent(in)    :: ctfs(pftsz,nk,n), ring(2,pftsz), axy(2), dang
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        real(real32), pointer, contiguous :: parts(:,:,:,:)
        integer(int64) :: nbytes
        real(real64)   :: t0
        integer        :: tile
        status  = 1
        message = ''
        if( .not. self%exists )then
            message = 'the device was not made'
            return
        endif
        call self%drop_ptcls
        if( pftsz < 1 .or. nk < 1 .or. n < 1 )then
            message = 'a batch needs at least one rotation, shell and particle'
            return
        endif
        nbytes = 12_int64 * int(pftsz, int64) * int(nk, int64) * int(n, int64)
        tile   = int(min(int(TILE_MAX, int64), self%budget%tile_bytes() / (8_int64 * int(VIEW_NSUMS * nk, int64))))
        if( tile < 1 .or. 2_int64 * int(pftsz, int64) * int(nk, int64) * int(n, int64) > INDEX_MAX )then
            message = 'a tile of entries or the batch does not fit the device'
            return
        endif
        if( nbytes > self%budget%share_bytes() - self%budget%tile_bytes() - self%budget%resident_bytes() )then
            message = 'the batch''s particles do not fit this part''s share of the device'
            return
        endif
        t0 = omp_get_wtime()
        call c_f_pointer(c_loc(pfts), parts, [2, pftsz, nk, n])
        call mlx_from_checked(parts, self%ptcl, status)
        call self%traffic%called(1)
        if( status == 0 )then
            call mlx_from_checked(ctfs, self%ctf, status)
            call self%traffic%called(1)
        endif
        if( status == 0 )then
            call mlx_from_checked(ring, self%ring, status)
            call self%traffic%called(1)
        endif
        if( status == 0 )then
            call mlx_eval([self%ptcl, self%ctf, self%ring], status=status)
            call self%traffic%called(1)
        endif
        if( status /= 0 )then
            message = 'the upload of the batch''s particles failed: '//mlx_last_error()
            call self%drop_ptcls
            return
        endif
        call self%traffic%add_sent(GPU_SENT_PTCLS, nbytes + 8_int64 * int(pftsz, int64))
        call self%loaded_batch(pftsz, nk, n, kfrom, axy, dang, nbytes, tile, t0, status, message)
    end subroutine load_ptcls

    subroutine load_held( self, pft, ctf, nkh, pftsz, nk, n, kfrom, ring, axy, dang, status, message )
        class(pftc_view_device_mlx),   intent(inout) :: self
        class(gpu_array),              intent(in)    :: pft, ctf
        integer,                       intent(in)    :: nkh, pftsz, nk, n, kfrom
        real,                          intent(in)    :: ring(2,pftsz), axy(2), dang
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_array) :: ap, ac, shells
        integer(int64)  :: nbytes
        real(real64)    :: t0
        integer         :: tile, k
        logical         :: ok
        status  = 1
        message = ''
        if( .not. self%exists )then
            message = 'the device was not made'
            return
        endif
        call self%drop_ptcls
        call held_array(pft, ap, ok)
        if( ok ) call held_array(ctf, ac, ok)
        if( .not. ok .or. pftsz < 1 .or. nk < 1 .or. n < 1 .or. nkh < nk .or. pft%count < n )then
            message = 'the holders are not a batch of this band on this device'
            return
        endif
        nbytes = 12_int64 * int(pftsz, int64) * int(nk, int64) * int(n, int64)
        tile   = int(min(int(TILE_MAX, int64), self%budget%tile_bytes() / (8_int64 * int(VIEW_NSUMS * nk, int64))))
        if( tile < 1 .or. 2_int64 * int(pftsz, int64) * int(nk, int64) * int(n, int64) > INDEX_MAX )then
            message = 'a tile of entries or the batch does not fit the device'
            return
        endif
        if( nbytes > self%budget%share_bytes() - self%budget%tile_bytes() - self%budget%resident_bytes() )then
            message = 'the batch''s particles do not fit this part''s share of the device'
            return
        endif
        t0 = omp_get_wtime()
        ! the band's shells of what the holders hold
        if( nkh == nk )then
            self%ptcl = ap
            self%ctf  = ac
        else
            shells    = mlx_from([(k, k=1,nk)])
            self%ptcl = mlx_take(ap, shells, 3)
            self%ctf  = mlx_take(ac, shells, 2)
            call shells%kill()
            call self%traffic%called(3)
        endif
        call ap%kill()
        call ac%kill()
        call mlx_from_checked(ring, self%ring, status)
        call self%traffic%called(1)
        if( status == 0 )then
            call mlx_eval([self%ptcl, self%ctf, self%ring], status=status)
            call self%traffic%called(1)
        endif
        if( status /= 0 )then
            message = 'the held particles could not be taken: '//mlx_last_error()
            call self%drop_ptcls
            return
        endif
        call self%traffic%add_sent(GPU_SENT_PTCLS, 8_int64 * int(pftsz, int64))
        call self%loaded_batch(pftsz, nk, n, kfrom, axy, dang, nbytes, tile, t0, status, message)
    end subroutine load_held

    ! what a loaded batch leaves in the device's state, and the kernel of its shape
    subroutine loaded_batch( self, pftsz, nk, n, kfrom, axy, dang, nbytes, tile, t0, status, message )
        class(pftc_view_device_mlx),   intent(inout) :: self
        integer,                       intent(in)    :: pftsz, nk, n, kfrom, tile
        real,                          intent(in)    :: axy(2), dang
        integer(int64),                intent(in)    :: nbytes
        real(real64),                  intent(in)    :: t0
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(inout) :: message
        type(mlx_custom_kernel_spec) :: spec
        status          = 0
        self%pftsz      = pftsz
        self%nk         = nk
        self%nptcls     = n
        self%par(1)     = real(kfrom, real32)
        self%par(4:5)   = axy
        self%par(6)     = dang
        self%ptcl_bytes = nbytes
        call self%hold(nbytes)
        self%seconds(1) = self%seconds(1) + (omp_get_wtime() - t0)
        if( any(self%kernel_shape /= [nk, tile]) )then
            call self%kernel%kill()
            self%kernel_shape  = 0
            spec%name          = 'simple_view_cost_sums'
            spec%source        = METAL_PREFIX//KERNEL_BODY
            spec%cuda_source   = CUDA_PREFIX//KERNEL_BODY
            spec%input_names   = [character(len=4) :: 'cube', 'ptcl', 'ctf', 'ring', 'geom', 'idx', 'par']
            spec%output_names  = [character(len=4) :: 'sums']
            spec%grid          = [nk, tile, 1]
            spec%threadgroup   = [min(THREADGROUP, nk), 1, 1]
            spec%output_shapes = [VIEW_NSUMS, nk, tile]
            spec%output_ranks  = [3]
            spec%output_dtypes = [MLX_DTYPES%float32]
            call self%kernel%new(spec, status=status)
            call self%traffic%called(1)
            if( status /= 0 )then
                message = 'the view cost''s kernel was refused: '//mlx_last_error()
                call self%drop_ptcls
                return
            endif
            call self%ksolve%kill()
            spec = mlx_custom_kernel_spec()
            spec%name               = 'simple_view_solve'
            spec%source             = SOLVE_BODY
            spec%cuda_source        = SOLVE_BODY
            spec%header             = SOLVE_HEADER
            spec%input_names        = [character(len=5) :: 'cube', 'ptcl', 'ctf', 'ring', 'geom', 'idx', 'par', 'state', 'lane', 'wk']
            spec%output_names       = [character(len=2) :: 'so']
            spec%grid               = [SOLVE_THREADS * tile, 1, 1]
            spec%threadgroup        = [SOLVE_THREADS, 1, 1]
            spec%output_shapes      = [NSTATE, tile]
            spec%output_ranks       = [2]
            spec%output_dtypes      = [MLX_DTYPES%float32]
            spec%template_int_names = [character(len=2) :: 'TG']
            spec%template_ints      = [SOLVE_THREADS]
            call self%ksolve%new(spec, status=status)
            call self%traffic%called(1)
            if( status /= 0 )then
                message = 'the view solves'' kernel was refused: '//mlx_last_error()
                call self%drop_ptcls
                return
            endif
            self%kernel_shape = [nk, tile]
            if( allocated(self%geom_tile) ) deallocate(self%geom_tile, self%idx_tile, self%sums_tile)
            allocate(self%geom_tile(VIEW_NGEOM,tile), self%idx_tile(2,tile), self%sums_tile(VIEW_NSUMS,nk,tile))
        endif
        self%tile = tile
        status    = 0
    end subroutine loaded_batch

    integer function capacity( self )
        class(pftc_view_device_mlx), intent(in) :: self
        capacity = max(1, self%tile)
    end function capacity

    subroutine eval( self, n, slots, refs, geom, sums, status, message )
        class(pftc_view_device_mlx),   intent(inout) :: self
        integer,                       intent(in)    :: n, slots(n), refs(n)
        real,                          intent(in)    :: geom(VIEW_NGEOM,n)
        real,                          intent(out)   :: sums(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_array), allocatable :: outs(:)
        type(mlx_array) :: g, ix, par, part
        real(real64)    :: t0, t1
        integer         :: e0, tn, j
        status  = 1
        message = ''
        if( .not. self%exists .or. self%nrefs < 1 .or. self%nptcls < 1 )then
            message = 'the device holds no references or no particles'
            return
        endif
        if( n < 1 .or. size(sums,1) /= VIEW_NSUMS .or. size(sums,2) /= self%nk .or. size(sums,3) < n )then
            message = 'the sums do not hold the entries asked for'
            return
        endif
        if( any(slots < 1) .or. any(slots > self%nptcls) .or. any(refs < 1) .or. any(refs > self%nrefs) )then
            message = 'an entry names a particle or a reference the device does not hold'
            return
        endif
        do e0 = 1, n, self%tile
            tn = min(self%tile, n - e0 + 1)
            t0 = omp_get_wtime()
            self%geom_tile(:,1:tn)  = geom(:,e0:e0+tn-1)
            self%geom_tile(:,tn+1:) = 0._real32
            self%idx_tile(1,1:tn)   = int(slots(e0:e0+tn-1) - 1, int32)
            self%idx_tile(2,1:tn)   = int(refs(e0:e0+tn-1) - 1, int32)
            self%idx_tile(:,tn+1:)  = 0_int32
            self%par(7)             = real(tn, real32)
            call self%eval_tile(tn, g, ix, par, part, outs, t1, status)
            if( status /= 0 ) message = 'the evaluation of a tile of view entries failed: '//mlx_last_error()
            call part%kill()
            call g%kill()
            call ix%kill()
            call par%kill()
            if( allocated(outs) )then
                do j = 1, size(outs)
                    call outs(j)%kill()
                end do
                deallocate(outs)
            endif
            if( status /= 0 ) return
            sums(:,:,e0:e0+tn-1) = self%sums_tile(:,:,1:tn)
            self%seconds(2) = self%seconds(2) + (t1 - t0)
            self%seconds(3) = self%seconds(3) + (omp_get_wtime() - t1)
            self%ncalls     = self%ncalls + 1_int64
            call self%traffic%add_sent(GPU_SENT_PAIRS, int(4 * (VIEW_NGEOM + 2) * self%tile + 4 * NPAR, int64))
            call self%traffic%add_fetched(GPU_FETCHED_VIEW_SUMS, 4_int64 * int(VIEW_NSUMS * self%nk, int64) * int(tn, int64))
        end do
        self%nentries = self%nentries + int(n, int64)
        status = 0
    end subroutine eval

    ! one tile's entries: sent, evaluated and fetched; a failure leaves it at once and the caller releases the arrays
    subroutine eval_tile( self, tn, g, ix, par, part, outs, t1, status )
        class(pftc_view_device_mlx),  intent(inout) :: self
        integer,                      intent(in)    :: tn
        type(mlx_array),              intent(inout) :: g, ix, par, part
        type(mlx_array), allocatable, intent(inout) :: outs(:)
        real(real64),                 intent(inout) :: t1
        integer,                      intent(out)   :: status
        real(real64) :: t_wait
        call self%traffic%called(1)
        call mlx_from_checked(self%geom_tile, g, status)
        if( status /= 0 ) return
        call self%traffic%called(1)
        call mlx_from_checked(self%idx_tile, ix, status)
        if( status /= 0 ) return
        call self%traffic%called(1)
        call mlx_from_checked(self%par, par, status)
        if( status /= 0 ) return
        call self%traffic%called(1)
        call self%kernel%apply([self%cube, self%ptcl, self%ctf, self%ring, g, ix, par], outs, status)
        if( status /= 0 ) return
        ! only the call's entries are fetched
        call self%traffic%called(2)
        part = mlx_slice(outs(1), 3, 1, tn)
        t_wait = omp_get_wtime()
        call mlx_eval(part, status=status)
        if( status /= 0 ) return
        t1 = omp_get_wtime()
        call self%traffic%add_wait(t1 - t_wait)
        call self%traffic%called(1)
        call mlx_to(self%sums_tile(:,:,1:tn), part, status=status)
    end subroutine eval_tile

    ! The solves in tiles, each tile one call of the solves' kernel; the tiles are queued and their numbers fetched
    ! together. nrounds is the most evaluations a solve took
    subroutine solve( self, n, slots, refs, geom, lanes, wk, sols, nrounds, status, message )
        class(pftc_view_device_mlx),   intent(inout) :: self
        integer,                       intent(in)    :: n, slots(n), refs(n)
        real,                          intent(in)    :: geom(VIEW_NGEOM,n), lanes(VIEW_NLANE,n), wk(:,:)
        real,                          intent(out)   :: sols(VIEW_NSOL,n)
        integer,                       intent(out)   :: nrounds, status
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_array), allocatable :: mso(:), outs(:)
        real(real32),    allocatable :: state(:,:), lane(:,:)
        type(mlx_array) :: mwk, mgm, mix, mln, mst, mpar
        real(real64)    :: t0
        integer         :: nch, c, j
        sols    = 0.
        nrounds = 0
        status  = 1
        message = ''
        if( .not. self%exists .or. self%nrefs < 1 .or. self%nptcls < 1 )then
            message = 'the device holds no references or no particles'
            return
        endif
        if( n < 1 .or. size(wk,1) /= self%nk .or. size(wk,2) /= 2 )then
            message = 'the solves or the shells'' weights do not have the loaded batch''s shape'
            return
        endif
        if( any(slots < 1) .or. any(slots > self%nptcls) .or. any(refs < 1) .or. any(refs > self%nrefs) )then
            message = 'a solve names a particle or a reference the device does not hold'
            return
        endif
        t0  = omp_get_wtime()
        nch = (n + self%tile - 1) / self%tile
        allocate(mso(nch), state(NSTATE,self%tile), lane(VIEW_NLANE,self%tile))
        call self%solve_tiles(n, slots, refs, geom, lanes, wk, nch, mso, state, lane, mwk, mgm, mix, mln, mst, mpar, outs, &
            &sols, nrounds, status, message)
        if( status /= 0 .and. len(message) == 0 ) message = 'the view solves failed: '//mlx_last_error()
        call mwk%kill()
        call mgm%kill()
        call mix%kill()
        call mln%kill()
        call mst%kill()
        call mpar%kill()
        do c = 1, nch
            call mso(c)%kill()
        end do
        if( allocated(outs) )then
            do j = 1, size(outs)
                call outs(j)%kill()
            end do
        endif
        self%seconds(2) = self%seconds(2) + (omp_get_wtime() - t0)
        self%ncalls     = self%ncalls + int(nch, int64)
    end subroutine solve

    ! the solves of every tile: queued, evaluated together and fetched; a failure leaves it at once and the caller
    ! releases the arrays
    subroutine solve_tiles( self, n, slots, refs, geom, lanes, wk, nch, mso, state, lane, mwk, mgm, mix, mln, mst, mpar, outs, &
        &sols, nrounds, status, message )
        class(pftc_view_device_mlx),   intent(inout) :: self
        integer,                       intent(in)    :: n, slots(n), refs(n), nch
        real,                          intent(in)    :: geom(VIEW_NGEOM,n), lanes(VIEW_NLANE,n), wk(:,:)
        type(mlx_array),               intent(inout) :: mso(nch), mwk, mgm, mix, mln, mst, mpar
        real(real32),                  intent(inout) :: state(:,:), lane(:,:)
        type(mlx_array),  allocatable, intent(inout) :: outs(:)
        real,                          intent(inout) :: sols(VIEW_NSOL,n)
        integer,                       intent(inout) :: nrounds, status
        character(len=:), allocatable, intent(inout) :: message
        real(real64) :: t_wait
        integer      :: c, e0, tn
        call mlx_from_checked(real(wk, real32), mwk, status)
        if( status /= 0 ) return
        do c = 1, nch
            e0 = (c - 1) * self%tile + 1
            tn = min(self%tile, n - e0 + 1)
            self%geom_tile(:,1:tn)  = geom(:,e0:e0+tn-1)
            self%geom_tile(:,tn+1:) = 0._real32
            self%idx_tile(1,1:tn)   = int(slots(e0:e0+tn-1) - 1, int32)
            self%idx_tile(2,1:tn)   = int(refs(e0:e0+tn-1) - 1, int32)
            self%idx_tile(:,tn+1:)  = 0_int32
            lane                    = 0._real32
            lane(:,1:tn)            = lanes(:,e0:e0+tn-1)
            state                   = 0._real32
            state(1:5,1:tn)         = lanes(10:14,e0:e0+tn-1)
            state(6:10,1:tn)        = lanes(10:14,e0:e0+tn-1)
            state(ST_PHASE,1:tn)    = 2._real32
            self%par(7)             = real(tn, real32)
            call mlx_from_checked(self%geom_tile, mgm, status)
            if( status == 0 ) call mlx_from_checked(self%idx_tile, mix, status)
            if( status == 0 ) call mlx_from_checked(lane, mln, status)
            if( status == 0 ) call mlx_from_checked(state, mst, status)
            if( status == 0 ) call mlx_from_checked(self%par, mpar, status)
            if( status == 0 ) call self%ksolve%apply([self%cube, self%ptcl, self%ctf, self%ring, mgm, mix, mpar, mst, mln, mwk], outs, status)
            call self%traffic%called(6)
            if( status /= 0 ) return
            mso(c) = outs(1)
            call outs(1)%kill()
            deallocate(outs)
            call mgm%kill()
            call mix%kill()
            call mln%kill()
            call mst%kill()
            call mpar%kill()
            call self%traffic%add_sent(GPU_SENT_PAIRS, int(4 * (VIEW_NGEOM + 2 + VIEW_NLANE + NSTATE) * self%tile + 4 * NPAR, int64))
        end do
        t_wait = omp_get_wtime()
        call mlx_eval(mso, status=status)
        if( status /= 0 ) return
        call self%traffic%add_wait(omp_get_wtime() - t_wait)
        call self%traffic%called(1)
        do c = 1, nch
            e0 = (c - 1) * self%tile + 1
            tn = min(self%tile, n - e0 + 1)
            call mlx_to(state, mso(c), status=status)
            if( status /= 0 ) return
            call self%traffic%called(1)
            call self%traffic%add_fetched(GPU_FETCHED_VIEW_SUMS, 4_int64 * int(NSTATE, int64) * int(tn, int64))
            if( any(state(ST_PHASE,1:tn) /= 0._real32) )then
                status  = 1
                message = 'solves that did not end'
                return
            endif
            sols(1:5,e0:e0+tn-1) = state(1:5,1:tn)
            sols(6,e0:e0+tn-1)   = state(11,1:tn)
            sols(7,e0:e0+tn-1)   = state(42,1:tn)
            sols(8,e0:e0+tn-1)   = state(41,1:tn)
            sols(9,e0:e0+tn-1)   = state(44,1:tn)
            nrounds       = max(nrounds, nint(maxval(state(41,1:tn))))
            self%nentries = self%nentries + int(sum(nint(state(41,1:tn))), int64)
        end do
    end subroutine solve_tiles

    function describe( self ) result( line )
        class(pftc_view_device_mlx), intent(in) :: self
        character(len=:), allocatable :: line
        character(len=256) :: buf
        if( .not. self%exists )then
            line = 'MLX view cost device, not made'
            return
        endif
        write(buf,'(I0,A,I0,A,F0.4,A,F0.4,A,F0.4,A)') self%nentries, ' evaluation(s) in ', self%ncalls, ' call(s), uploads ',&
            &self%seconds(1), ' s, kernels ', self%seconds(2), ' s, fetches ', self%seconds(3), ' s'
        line = 'MLX view cost device, '//trim(buf)
    end function describe

    ! Releases everything the device holds, gives its resident bytes back to the budget and notes MLX's active
    ! memory, which is then what others hold
    subroutine kill( self )
        class(pftc_view_device_mlx), intent(inout) :: self
        integer :: st
        call self%kernel%kill()
        call self%ksolve%kill()
        self%kernel_shape = 0
        if( self%exists )then
            call self%drop_ptcls
            call self%drop_refs
            call mlx_synchronize(status=st)
            call self%traffic%note_memory(mlx_peak_memory(), mlx_active_memory(), cache=mlx_cache_memory())
            call self%traffic%called(4)
        endif
        if( allocated(self%geom_tile) ) deallocate(self%geom_tile, self%idx_tile, self%sums_tile)
        if( self%previous_device >= 0 )then
            call mlx_set_default_device(self%previous_device, status=st)
            if( associated(self%traffic) ) call self%traffic%called(1)
        endif
        self%previous_device = -1
        self%budget   => null()
        self%traffic  => null()
        self%par      = 0._real32
        self%pftsz    = 0
        self%nk       = 0
        self%tile     = 0
        self%nentries = 0_int64
        self%ncalls   = 0_int64
        self%seconds  = 0._real64
        self%exists   = .false.
    end subroutine kill

end module simple_pftc_view_device_mlx
