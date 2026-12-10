!@descr: the engine of the polar calculator's joint in-plane screen on the GPU: the rows of a candidate pair's shifted copies and their reduction to its mode and width
! A chunk is candidate pairs of one map, each a particle's copies (the host's own, one a shift of the map's lattice)
! against one resident reference. A custom kernel sums every copy's terms with the reference's over the band (each
! sum in float32, in a fixed order), the complex inverse transform of the half spectrum gives each copy's row over
! the rotations, and a second kernel reduces a pair's rows: the first copy and rotation of its tempered mode, and the
! physical width of the shift about the copy of the physical peak, points and rows below the cut weighing nothing.
! Both kernels are Metal and CUDA sources of one text; the library's matrix product is not used.
module simple_pftc_joint_inpl_screen_mlx
use, intrinsic :: iso_fortran_env, only: int32, int64, real32
use mlxf,                          only: mlx_array, mlx_custom_kernel, mlx_custom_kernel_spec, mlx_from, mlx_ifft, mlx_eval,&
    &mlx_last_error, cmplx, real, MLX_DTYPES
use simple_defs,                   only: EXP_NEG_XCUT
use simple_defs_pftc,              only: PFTC_JOINT_INPL_SCREEN_CUT
implicit none

public :: pftc_joint_inpl_screen_mlx
private

integer,          parameter :: THREADGROUP = 64
integer,          parameter :: REDUCE_TG   = 64 !< threads a pair in the reduction (a power of two)
character(len=1), parameter :: NL          = achar(10)

! Each backend's spellings: the fused multiply-add, the exponential, the smaller and larger of two, the square root
! and the finite test; and the grid's thread
character(len=*), parameter :: METAL_MATH = '#define FMA(x, y, z) metal::fma(x, y, z)'//NL//&
    &'#define EXPF(x) metal::precise::exp(x)'//NL//'#define MINF(x, y) metal::min(x, y)'//NL//&
    &'#define MAXF(x, y) metal::max(x, y)'//NL//'#define SQRTF(x) metal::precise::sqrt(x)'//NL//&
    &'#define FINITE(x) metal::isfinite(x)'//NL
character(len=*), parameter :: CUDA_MATH  = 'typedef unsigned int uint;'//NL//'#define FMA(x, y, z) fmaf(x, y, z)'//NL//&
    &'#define EXPF(x) expf(x)'//NL//'#define MINF(x, y) fminf(x, y)'//NL//'#define MAXF(x, y) fmaxf(x, y)'//NL//&
    &'#define SQRTF(x) sqrtf(x)'//NL//'#define FINITE(x) isfinite(x)'//NL
character(len=*), parameter :: METAL_E = 'uint e = thread_position_in_grid.x;'//NL
character(len=*), parameter :: CUDA_E  = 'uint e = blockIdx.x * blockDim.x + threadIdx.x;'//NL
! The sums: cp (n1, ncp, K, 2) the copies, K = 2nkb the band's memo rows, g (ntiles, n1, 2 rt, 4nk) the resident
! references of one half, a group the pairs of one particle (gq0 its first pair, gnp its pairs, gc0 its first copy),
! pref a pair's reference, dm the copies a pair and the largest group (MLX's orders). A thread sums a block of 4
! copies by 4 pairs of one group and one bin against their references, each sum over K in order with fused
! multiply-adds, and writes the bins weighted as the half spectrum counts them in the real transform: re and im
! (np, nsh, n1), the pairs' conjugated sums as the host's rows transform them. Neighbouring threads take
! neighbouring blocks of copies: they read the same references and adjacent copies
character(len=*), parameter :: SRC_SUMS = &
    &'uint nsh = uint(dm[0]);'//NL// &
    &'uint npmax = uint(dm[1]);'//NL// &
    &'uint n1 = cp_shape[0];'//NL// &
    &'uint ncp = cp_shape[1];'//NL// &
    &'uint K = cp_shape[2];'//NL// &
    &'uint ng = gq0_shape[0];'//NL// &
    &'uint nmb = (nsh + 3) / 4;'//NL// &
    &'uint nrb = (npmax + 3) / 4;'//NL// &
    &'if (e >= ng * n1 * nmb * nrb) return;'//NL// &
    &'uint mb = e % nmb;'//NL// &
    &'uint rb = (e / nmb) % nrb;'//NL// &
    &'uint p = (e / (nmb * nrb)) % n1;'//NL// &
    &'uint b = e / (nmb * nrb * n1);'//NL// &
    &'uint npb = uint(gnp[b]);'//NL// &
    &'if (rb * 4 >= npb) return;'//NL// &
    &'uint q0 = uint(gq0[b]);'//NL// &
    &'uint c0 = uint(gc0[b]);'//NL// &
    &'uint rt2 = g_shape[2];'//NL// &
    &'uint nk4 = g_shape[3];'//NL// &
    &'uint nk = nk4 / 4;'//NL// &
    &'uint nkb = K / 2;'//NL// &
    &'uint ia[4];'//NL// &
    &'uint ib[4];'//NL// &
    &'for (uint i = 0; i < 4; ++i) {'//NL// &
    &'  uint m = min(mb * 4 + i, nsh - 1);'//NL// &
    &'  ia[i] = (p * ncp + c0 + m) * K * 2;'//NL// &
    &'  uint r = uint(pref[q0 + min(rb * 4 + i, npb - 1)]);'//NL// &
    &'  ib[i] = (((r / (rt2 / 2)) * n1 + p) * rt2 + r % (rt2 / 2)) * nk4;'//NL// &
    &'}'//NL// &
    &'float ar[4][4];'//NL// &
    &'float ai[4][4];'//NL// &
    &'for (uint i = 0; i < 4; ++i) for (uint j = 0; j < 4; ++j) { ar[i][j] = 0.0f; ai[i][j] = 0.0f; }'//NL// &
    &'for (uint kk = 0; kk < K; ++kk) {'//NL// &
    &'  uint k = kk < nkb ? kk : nk + kk - nkb;'//NL// &
    &'  float cr[4]; float ci[4]; float gr[4]; float gi[4];'//NL// &
    &'  for (uint i = 0; i < 4; ++i) {'//NL// &
    &'    cr[i] = cp[ia[i] + 2 * kk]; ci[i] = cp[ia[i] + 2 * kk + 1];'//NL// &
    &'    gr[i] = g[ib[i] + k]; gi[i] = g[ib[i] + 2 * nk + k];'//NL// &
    &'  }'//NL// &
    &'  for (uint i = 0; i < 4; ++i) for (uint j = 0; j < 4; ++j) {'//NL// &
    &'    ar[i][j] = FMA(cr[i], gr[j], ar[i][j]);'//NL// &
    &'    ar[i][j] = FMA(ci[i], gi[j], ar[i][j]);'//NL// &
    &'    ai[i][j] = FMA(ci[i], gr[j], ai[i][j]);'//NL// &
    &'    ai[i][j] = FMA(-cr[i], gi[j], ai[i][j]);'//NL// &
    &'  }'//NL// &
    &'}'//NL// &
    &'float hw = (p == 0 || p == n1 - 1) ? 1.0f : 2.0f;'//NL// &
    &'for (uint i = 0; i < 4; ++i) {'//NL// &
    &'  uint m = mb * 4 + i;'//NL// &
    &'  if (m >= nsh) break;'//NL// &
    &'  for (uint j = 0; j < 4; ++j) {'//NL// &
    &'    uint r = rb * 4 + j;'//NL// &
    &'    if (r >= npb) break;'//NL// &
    &'    uint o = ((q0 + r) * nsh + m) * n1 + p;'//NL// &
    &'    re[o] = hw * ar[i][j];'//NL// &
    &'    im[o] = hw * ai[i][j];'//NL// &
    &'  }'//NL// &
    &'}'//NL
! The reduction of a pair's rows raw (np, nsh, nrots), MLX's order, by a threadgroup of TG threads a pair, a
! thread a share of its copies: a row's loss at a rotation is 1 + raw w, w the pair's normalisation; the mode is the
! largest of a copy's measure less the temperature times its row's least loss, the first copy and the first
! rotation of it; the width is the physical posterior's spread of the copies' shifts, its moments about the
! physical peak's copy, each row's points weighed as the host's rows weigh them. The threads' parts are combined in
! a fixed order (the larger value, the first copy on a tie; the sums pairwise), so a pair's result has the same bits
! whatever its neighbours
character(len=*), parameter :: METAL_GROUP = 'uint lane = thread_position_in_threadgroup.x;'//NL//&
    &'uint q = threadgroup_position_in_grid.x;'//NL//'#define SHARED threadgroup'//NL//&
    &'#define BARRIER() threadgroup_barrier(metal::mem_flags::mem_threadgroup)'//NL
character(len=*), parameter :: CUDA_GROUP  = 'uint lane = threadIdx.x;'//NL//'uint q = blockIdx.x;'//NL//&
    &'#define SHARED __shared__'//NL//'#define BARRIER() __syncthreads()'//NL
character(len=*), parameter :: SRC_REDUCE = &
    &'uint nsh = raw_shape[1];'//NL// &
    &'uint nr = raw_shape[2];'//NL// &
    &'float w = pw[q];'//NL// &
    &'float tmp = pt[q];'//NL// &
    &'float pri = pp[q];'//NL// &
    &'float tph = ph[q];'//NL// &
    &'float wcut = par[0];'//NL// &
    &'float xcut = par[1];'//NL// &
    &'SHARED float s_lw[TG];'//NL// &
    &'SHARED int s_m[TG];'//NL// &
    &'SHARED uint s_p[TG];'//NL// &
    &'SHARED float s_lm[TG];'//NL// &
    &'SHARED float s_ph[TG];'//NL// &
    &'SHARED int s_k[TG];'//NL// &
    &'SHARED float s_w[TG];'//NL// &
    &'SHARED float s_x[TG];'//NL// &
    &'SHARED float s_y[TG];'//NL// &
    &'SHARED float s_r[TG];'//NL// &
    &'int mb = -1;'//NL// &
    &'uint pb = 0;'//NL// &
    &'float lb = 0.0f;'//NL// &
    &'float best = 0.0f;'//NL// &
    &'int mk = -1;'//NL// &
    &'float peak = 0.0f;'//NL// &
    &'for (uint m = lane; m < nsh; m += TG) {'//NL// &
    &'  uint base = (q * nsh + m) * nr;'//NL// &
    &'  float om = 0.0f;'//NL// &
    &'  uint pm = 0;'//NL// &
    &'  bool got = false;'//NL// &
    &'  for (uint p = 0; p < nr; ++p) {'//NL// &
    &'    float v = raw[base + p];'//NL// &
    &'    if (FINITE(v) && (!got || v < om)) { om = v; pm = p; got = true; }'//NL// &
    &'  }'//NL// &
    &'  if (!got) continue;'//NL// &
    &'  float lm = FMA(om, w, 1.0f);'//NL// &
    &'  float ct = geo[m * 5] - pri * geo[m * 5 + 2];'//NL// &
    &'  float lw = ct - tmp * lm;'//NL// &
    &'  if (mb < 0 || lw > best) { best = lw; mb = int(m); pb = pm; lb = lm; }'//NL// &
    &'  float lph = ct - tph * lm;'//NL// &
    &'  if (mk < 0 || lph > peak) { peak = lph; mk = int(m); }'//NL// &
    &'}'//NL// &
    &'s_lw[lane] = best; s_m[lane] = mb; s_p[lane] = pb; s_lm[lane] = lb; s_ph[lane] = peak; s_k[lane] = mk;'//NL// &
    &'BARRIER();'//NL// &
    &'for (uint st = TG / 2; st > 0; st >>= 1) {'//NL// &
    &'  if (lane < st) {'//NL// &
    &'    uint o = lane + st;'//NL// &
    &'    if (s_m[o] >= 0 && (s_m[lane] < 0 || s_lw[o] > s_lw[lane] || (s_lw[o] == s_lw[lane] && s_m[o] < s_m[lane]))) {'//NL// &
    &'      s_lw[lane] = s_lw[o]; s_m[lane] = s_m[o]; s_p[lane] = s_p[o]; s_lm[lane] = s_lm[o];'//NL// &
    &'    }'//NL// &
    &'    if (s_k[o] >= 0 && (s_k[lane] < 0 || s_ph[o] > s_ph[lane] || (s_ph[o] == s_ph[lane] && s_k[o] < s_k[lane]))) {'//NL// &
    &'      s_ph[lane] = s_ph[o]; s_k[lane] = s_k[o];'//NL// &
    &'    }'//NL// &
    &'  }'//NL// &
    &'  BARRIER();'//NL// &
    &'}'//NL// &
    &'int mbest = s_m[0];'//NL// &
    &'uint pbest = s_p[0];'//NL// &
    &'float lbest = s_lm[0];'//NL// &
    &'float pk = s_ph[0];'//NL// &
    &'int mpk = s_k[0];'//NL// &
    &'if (mbest < 0) {'//NL// &
    &'  if (lane == 0) { mode[q] = 0; irot[q] = 0; loss[q] = 0.0f; sdev[q] = 0.0f; }'//NL// &
    &'  return;'//NL// &
    &'}'//NL// &
    &'float x0 = geo[mpk * 5 + 3];'//NL// &
    &'float y0 = geo[mpk * 5 + 4];'//NL// &
    &'float sw = 0.0f, cw = 0.0f, sx = 0.0f, cx = 0.0f, sy = 0.0f, cy = 0.0f, s2 = 0.0f, c2 = 0.0f;'//NL// &
    &'for (uint m = lane; m < nsh; m += TG) {'//NL// &
    &'  uint base = (q * nsh + m) * nr;'//NL// &
    &'  float om = 0.0f;'//NL// &
    &'  bool got = false;'//NL// &
    &'  for (uint p = 0; p < nr; ++p) {'//NL// &
    &'    float v = raw[base + p];'//NL// &
    &'    if (FINITE(v) && (!got || v < om)) { om = v; got = true; }'//NL// &
    &'  }'//NL// &
    &'  if (!got) continue;'//NL// &
    &'  float lm = FMA(om, w, 1.0f);'//NL// &
    &'  float ct = geo[m * 5] - pri * geo[m * 5 + 2];'//NL// &
    &'  float lph = ct - tph * lm;'//NL// &
    &'  if (!(lph > pk - wcut)) continue;'//NL// &
    &'  float srow = 0.0f, crow = 0.0f;'//NL// &
    &'  for (uint p = 0; p < nr; ++p) {'//NL// &
    &'    float a = MINF(xcut, tph * (FMA(raw[base + p], w, 1.0f) - lm));'//NL// &
    &'    if (!(a < wcut)) continue;'//NL// &
    &'    float y = EXPF(-a) - crow;'//NL// &
    &'    float tt = srow + y;'//NL// &
    &'    crow = (tt - srow) - y;'//NL// &
    &'    srow = tt;'//NL// &
    &'  }'//NL// &
    &'  float wt = srow * EXPF(lph - pk + geo[m * 5 + 1]);'//NL// &
    &'  float dx = geo[m * 5 + 3] - x0;'//NL// &
    &'  float dy = geo[m * 5 + 4] - y0;'//NL// &
    &'  float y0s = wt - cw; float t0s = sw + y0s; cw = (t0s - sw) - y0s; sw = t0s;'//NL// &
    &'  float y1s = wt * dx - cx; float t1s = sx + y1s; cx = (t1s - sx) - y1s; sx = t1s;'//NL// &
    &'  float y2s = wt * dy - cy; float t2s = sy + y2s; cy = (t2s - sy) - y2s; sy = t2s;'//NL// &
    &'  float y3s = wt * (dx * dx + dy * dy) - c2; float t3s = s2 + y3s; c2 = (t3s - s2) - y3s; s2 = t3s;'//NL// &
    &'}'//NL// &
    &'s_w[lane] = sw; s_x[lane] = sx; s_y[lane] = sy; s_r[lane] = s2;'//NL// &
    &'BARRIER();'//NL// &
    &'for (uint st = TG / 2; st > 0; st >>= 1) {'//NL// &
    &'  if (lane < st) {'//NL// &
    &'    s_w[lane] += s_w[lane + st]; s_x[lane] += s_x[lane + st]; s_y[lane] += s_y[lane + st]; s_r[lane] += s_r[lane + st];'//NL// &
    &'  }'//NL// &
    &'  BARRIER();'//NL// &
    &'}'//NL// &
    &'if (lane == 0) {'//NL// &
    &'  float sd = 0.0f;'//NL// &
    &'  if (s_w[0] > 0.0f) {'//NL// &
    &'    float mx = s_x[0] / s_w[0];'//NL// &
    &'    float my = s_y[0] / s_w[0];'//NL// &
    &'    sd = SQRTF(MAXF(0.0f, s_r[0] / s_w[0] - mx * mx - my * my));'//NL// &
    &'  }'//NL// &
    &'  mode[q] = mbest + 1;'//NL// &
    &'  irot[q] = int(pbest) + 1;'//NL// &
    &'  loss[q] = lbest;'//NL// &
    &'  sdev[q] = sd;'//NL// &
    &'}'//NL

type :: pftc_joint_inpl_screen_mlx
    private
    type(mlx_array) :: par !< the reduction's constants: the cut, the weights' argument bound
    integer         :: pftsz  = 0
    integer         :: nrots  = 0
    logical         :: exists = .false.
  contains
    procedure :: new
    procedure :: prove
    procedure :: joint_inpl_screen
    procedure :: chunk_bytes
    procedure :: kill
end type pftc_joint_inpl_screen_mlx

contains

    !> the engine for rows of 2 pftsz rotations; status 0, or the library's refusal
    subroutine new( self, pftsz, status, message, ncalls )
        class(pftc_joint_inpl_screen_mlx), intent(inout) :: self
        integer,                           intent(in)    :: pftsz
        integer,                           intent(out)   :: status, ncalls
        character(len=:), allocatable,     intent(out)   :: message
        call self%kill
        message     = ''
        self%par    = mlx_from([real(PFTC_JOINT_INPL_SCREEN_CUT, real32), real(EXP_NEG_XCUT, real32)])
        ncalls      = 1
        status      = 0
        self%pftsz  = pftsz
        self%nrots  = 2 * pftsz
        self%exists = .true.
    end subroutine new

    !> One pair of one zero copy against the first reference of the resident half g, evaluated: the
    !! kernels' sources are compiled at their first evaluation, so a driver that refuses one says so here. status 0,
    !! or the library's message; nothing of the trial stays on the device
    subroutine prove( self, g, status, message, ncalls )
        class(pftc_joint_inpl_screen_mlx), intent(inout) :: self
        type(mlx_array),                   intent(in)    :: g
        integer,                           intent(out)   :: status, ncalls
        character(len=:), allocatable,     intent(out)   :: message
        real(real32), allocatable :: copies(:,:,:,:), geo(:,:)
        type(mlx_array) :: cp, gq0, gnp, gc0, pref, pw, pt, pp, ph, gm, mode, irot, loss, sdev
        message = ''
        allocate(copies(2,2,1,self%pftsz+1), geo(5,1), source=0._real32)
        cp   = mlx_from(copies)
        gq0  = mlx_from([0_int32])
        gnp  = mlx_from([1_int32])
        gc0  = mlx_from([0_int32])
        pref = mlx_from([0_int32])
        pw   = mlx_from([0._real32])
        pt   = mlx_from([0._real32])
        pp   = mlx_from([0._real32])
        ph   = mlx_from([0._real32])
        gm   = mlx_from(geo)
        deallocate(copies, geo)
        call self%joint_inpl_screen(1, 1, 1, 1, cp, gq0, gnp, gc0, pref, g, pw, pt, pp, ph, gm, mode, irot, loss, sdev, status)
        if( status == 0 ) call mlx_eval([mode, irot, loss, sdev], status=status)
        if( status /= 0 ) message = 'the joint in-plane screen''s kernels do not compile or run: '//mlx_last_error()
        ncalls = 22
        call cp%kill()
        call gq0%kill()
        call gnp%kill()
        call gc0%kill()
        call pref%kill()
        call pw%kill()
        call pt%kill()
        call pp%kill()
        call ph%kill()
        call gm%kill()
        call mode%kill()
        call irot%kill()
        call loss%kill()
        call sdev%kill()
    end subroutine prove

    !> One chunk of np pairs of nsh copies each, queued on the device: cp the copies (2, 2nkb, ncp, pftsz+1), in
    !! groups of one particle's pairs (gq0 a group's first pair, gnp its pairs, gc0 its first copy, all 0-based; npmax
    !! the largest group), pref a pair's reference in the resident half g, pw its rows' normalisation times
    !! the rotations, pt, pp and ph its mode's temperature, the map's prior weight and the physical temperature, gm the
    !! map's copies' log measure, log multiplicity, squared radius and shift (5, nsh). Each result is (np): the mode's
    !! copy and rotation (1-based; 0 for a pair without a finite loss), its loss and the pair's physical width
    subroutine joint_inpl_screen( self, np, nsh, ng, npmax, cp, gq0, gnp, gc0, pref, g, pw, pt, pp, ph, gm, mode, irot, loss, sdev, status )
        class(pftc_joint_inpl_screen_mlx), intent(inout) :: self
        integer,                           intent(in)    :: np, nsh, ng, npmax
        type(mlx_array),                   intent(in)    :: cp, gq0, gnp, gc0, pref, g, pw, pt, pp, ph, gm
        type(mlx_array),                   intent(inout) :: mode, irot, loss, sdev
        integer,                           intent(out)   :: status
        type(mlx_custom_kernel)      :: ksums, kreduce
        type(mlx_custom_kernel_spec) :: spec
        type(mlx_array), allocatable :: souts(:), routs(:)
        type(mlx_array) :: dm, cplx, full, raw
        integer         :: n1, nsums, i
        n1    = self%pftsz + 1
        nsums = ng * n1 * ((nsh + 3) / 4) * ((npmax + 3) / 4)
        dm    = mlx_from([int(nsh, int32), int(npmax, int32)])
        spec%name          = 'simple_pftc_joint_inpl_screen_sums'
        spec%source        = METAL_MATH//METAL_E//SRC_SUMS
        spec%cuda_source   = CUDA_MATH//CUDA_E//SRC_SUMS
        spec%input_names   = [character(len=4) :: 'cp', 'gq0', 'gnp', 'gc0', 'pref', 'g', 'dm']
        spec%output_names  = [character(len=2) :: 're', 'im']
        spec%grid          = [nsums, 1, 1]
        spec%threadgroup   = [min(THREADGROUP, nsums), 1, 1]
        spec%output_shapes = [n1, nsh, np, n1, nsh, np]
        spec%output_ranks  = [3, 3]
        spec%output_dtypes = [MLX_DTYPES%float32, MLX_DTYPES%float32]
        call ksums%new(spec, status=status)
        if( status == 0 ) call ksums%apply([cp, gq0, gnp, gc0, pref, g, dm], souts, status)
        if( status == 0 )then
            ! each copy's row over the rotations: the complex inverse transform of its weighted half spectrum, padded
            cplx = cmplx(souts(1), souts(2))
            full = mlx_ifft(cplx, 1, n=self%nrots)
            raw  = real(full)
            spec%name          = 'simple_pftc_joint_inpl_screen_reduce'
            spec%source        = reduce_defs(METAL_MATH, METAL_GROUP)//SRC_REDUCE
            spec%cuda_source   = reduce_defs(CUDA_MATH, CUDA_GROUP)//SRC_REDUCE
            spec%input_names   = [character(len=3) :: 'raw', 'pw', 'pt', 'pp', 'ph', 'geo', 'par']
            spec%output_names  = [character(len=4) :: 'mode', 'irot', 'loss', 'sdev']
            spec%grid          = [np * REDUCE_TG, 1, 1]
            spec%threadgroup   = [REDUCE_TG, 1, 1]
            spec%output_shapes = [np, np, np, np]
            spec%output_ranks  = [1, 1, 1, 1]
            spec%output_dtypes = [MLX_DTYPES%int32, MLX_DTYPES%int32, MLX_DTYPES%float32, MLX_DTYPES%float32]
            call kreduce%new(spec, status=status)
            if( status == 0 ) call kreduce%apply([raw, pw, pt, pp, ph, gm, self%par], routs, status)
            if( status == 0 )then
                mode = routs(1)
                irot = routs(2)
                loss = routs(3)
                sdev = routs(4)
            endif
        endif
        call dm%kill()
        call cplx%kill()
        call full%kill()
        call raw%kill()
        call ksums%kill()
        call kreduce%kill()
        if( allocated(souts) )then
            do i = 1, size(souts)
                call souts(i)%kill()
            end do
        endif
        if( allocated(routs) )then
            do i = 1, size(routs)
                call routs(i)%kill()
            end do
        endif
    end subroutine joint_inpl_screen

    !> a backend's spellings for the reduction: its arithmetic, the threadgroup's size, its thread and its pair
    function reduce_defs( math, group ) result( src )
        character(len=*), intent(in) :: math, group
        character(len=:), allocatable :: src
        character(len=16) :: tg
        write(tg,'(I0)') REDUCE_TG
        src = math//'#define TG '//trim(tg)//NL//group
    end function reduce_defs

    !> the bytes a chunk of np pairs of nsh copies in ng groups and ncp copies of 2nkb memo rows may hold on the
    !! device while it is evaluated, every array of joint in-plane screen counted as if all were alive at once: the copies and a
    !! contiguous copy of them, a pair's sums (8 a bin), their complex bins and a contiguous copy (16 a bin), the
    !! transform's zero-padded input, its output and two buffers of its own for a length that is no power of two
    !! (32 a rotation), its real part and a contiguous copy (8 a rotation), a pair's parameters and results (36), a
    !! group's labels (12) and the map's measures (20 a copy)
    pure integer(int64) function chunk_bytes( self, np, nsh, ng, ncp, nkb )
        class(pftc_joint_inpl_screen_mlx), intent(in) :: self
        integer,                           intent(in) :: np, nsh, ng, ncp, nkb
        integer(int64) :: n1
        n1 = int(self%pftsz + 1, int64)
        chunk_bytes = 2_int64 * 8_int64 * int(2*nkb, int64) * n1 * int(ncp, int64) +&
            &int(np, int64) * (int(nsh, int64) * (24_int64 * n1 + 40_int64 * int(self%nrots, int64)) + 36_int64) +&
            &12_int64 * int(ng, int64) + 20_int64 * int(nsh, int64)
    end function chunk_bytes

    subroutine kill( self )
        class(pftc_joint_inpl_screen_mlx), intent(inout) :: self
        call self%par%kill()
        self%pftsz  = 0
        self%nrots  = 0
        self%exists = .false.
    end subroutine kill

end module simple_pftc_joint_inpl_screen_mlx
