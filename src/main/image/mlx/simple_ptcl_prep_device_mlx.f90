!@descr: the particle preparation on the GPU through mlx-fortran: noise normalisation, crop, shift, CTF sign, mask, rings, |CTF|, observations
! A batch's raw images go up once, in chunks. A chunk's transform gives the alignment image (shifted, its transfer
! function's sign taken out, masked, padded, sampled on the rings) and the observation (unshifted, tapered,
! transformed). Both stay on the device in holders; each particle's power a shell comes back.
module simple_ptcl_prep_device_mlx
use, intrinsic :: iso_fortran_env, only: real32, real64, int64
use omp_lib,                       only: omp_get_wtime
use mlxf,                          only: mlx_array, mlx_custom_kernel, mlx_custom_kernel_spec, mlx_from, mlx_to, mlx_eval,&
    &mlx_async_eval, mlx_last_error, mlx_set_default_device, mlx_default_device, mlx_rfft2, mlx_irfft2, mlx_concatenate,&
    &mlx_peak_memory, mlx_active_memory, mlx_cache_memory,&
    &MLX_DTYPES, MLX_DEVICES, MLX_FFT_NORMS
use simple_gpu_array_device,       only: gpu_array
use simple_gpu_array_mlx,          only: hold_array, held_array
use simple_gpu_kernel_text,        only: GPU_KERNEL_PLAIN
use simple_gpu_budget,             only: gpu_budget
use simple_gpu_traffic,            only: gpu_traffic, GPU_SENT_IMAGES, GPU_SENT_PTCL_NUMBERS, GPU_FETCHED_POWERS, GPU_FETCHED_PTCLS,&
    &GPU_FETCHED_OBS
use simple_ptcl_prep_device,       only: ptcl_prep_device, ptcl_prep_setup, PREP_NSCALARS, ptcl_prep_pft_bytes,&
    &ptcl_prep_ctf_bytes, ptcl_prep_held_bytes
implicit none

public :: ptcl_prep_device_mlx
private

character(len=1), parameter :: NL      = achar(10)
integer,          parameter :: TG      = 512 ! threads of a particle's group
integer,          parameter :: NQ      = PREP_NSCALARS
integer,          parameter :: NB_MAX  = 64  ! particles a chunk at most
integer,          parameter :: NFLIGHT = 3   ! chunks queued before one is waited for

! the transfer function at squared frequency s2 and angle ang; a clipped coefficient with its shift's phase and,
! where the image still holds it, without the transfer function's sign; the soft mask against the mean outside
character(len=*), parameter :: HELP = GPU_KERNEL_PLAIN// &
    &'inline float prep_ctf(const device float* q, float s2, float ang) {'//NL// &
    &'  const float ct = K_COS(2.0f*(ang - q[6]));'//NL// &
    &'  const float df = 0.5f*(q[4] + ct*q[5]);'//NL// &
    &'  return K_SIN(3.14159265358979f*q[2]*s2*(df - q[3]*s2) + q[7] + q[8]);'//NL// &
    &'}'//NL// &
    &'struct prep_coeff { float re, im; };'//NL// &
    &'inline prep_coeff prep_clipped(const device float* F, const device float* q, int h, int k, int N, int n) {'//NL// &
    &'  const size_t at = 2*(size_t(h) + size_t(N/2 + 1)*size_t(k < 0 ? k + N : k));'//NL// &
    &'  const float fr = F[at], fi = F[at + 1];'//NL// &
    &'  const float a = float(h)*q[0] + float(k)*q[1], c = K_COS(a), s = K_SIN(a);'//NL// &
    &'  float sg = 1.0f;'//NL// &
    &'  if (q[9] == 1.0f) {'//NL// &
    &'    const float x = float(h)/float(n), y = float(k)/float(n);'//NL// &
    &'    const float ang = (h == 0 && k == 0) ? 0.0f : K_ATAN2(float(k), float(h));'//NL// &
    &'    if (prep_ctf(q, x*x + y*y, ang) < 0.0f) sg = -1.0f;'//NL// &
    &'  }'//NL// &
    &'  return prep_coeff{sg*(c*fr - s*fi), sg*(c*fi + s*fr)};'//NL// &
    &'}'//NL// &
    &'inline float prep_masked(float v, float r2, float ave, float mr2, float r0, float width) {'//NL// &
    &'  float e = 1.0f;'//NL// &
    &'  if (r2 >= mr2) e = 0.0f;'//NL// &
    &'  else if (r2 > r0*r0) e = 0.5f*(K_COS((K_SQRT(r2) - r0)/width*3.14159265358979f) + 1.0f);'//NL// &
    &'  return e < 1.0e-4f ? ave : (e < 1.0f - 1.0e-4f ? e*v + (1.0f - e)*ave : v);'//NL// &
    &'}'//NL

! a group a particle: y (NP, B) less its noise region's mean over its standard deviation; o (NP, 2) the regions
character(len=*), parameter :: NORM_SRC = &
    &'const uint NP = dims[0], b = threadgroup_position_in_grid.x, lid = thread_index_in_threadgroup, T = threads_per_threadgroup.x;'//NL// &
    &'const uint sg = simdgroup_index_in_threadgroup, nsg = T / 32, lane = thread_index_in_simdgroup;'//NL// &
    &'const device float* Y = y + size_t(b)*NP;'//NL// &
    &'const device float* O = o + size_t(ps[NQ*b + 11])*NP;'//NL// &
    &'threadgroup float G0[64]; threadgroup float G1[64];'//NL// &
    &'float s = 0.0f, c = 0.0f;'//NL// &
    &'for (uint p = lid; p < NP; p += T) if (O[p] > 0.5f) { s += Y[p]; c += 1.0f; }'//NL// &
    &'s = simd_sum(s); c = simd_sum(c);'//NL// &
    &'if (lane == 0) { G0[sg] = s; G1[sg] = c; }'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'float S = 0.0f, C = 0.0f;'//NL// &
    &'for (uint i = 0; i < nsg; ++i) { S += G0[i]; C += G1[i]; }'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'const float m0 = C > 0.0f ? S/C : 0.0f;'//NL// &
    &'float d = 0.0f, e = 0.0f;'//NL// &
    &'for (uint p = lid; p < NP; p += T) if (O[p] > 0.5f) { const float v = Y[p] - m0; d += v; e += v*v; }'//NL// &
    &'d = simd_sum(d); e = simd_sum(e);'//NL// &
    &'if (lane == 0) { G0[sg] = d; G1[sg] = e; }'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'float D = 0.0f, E = 0.0f;'//NL// &
    &'for (uint i = 0; i < nsg; ++i) { D += G0[i]; E += G1[i]; }'//NL// &
    &'float mean = 0.0f, inv = 1.0f;'//NL// &
    &'if (C > 1.0f) {'//NL// &
    &'  mean = D/C;'//NL// &
    &'  const float var = (E - D*D/C)/(C - 1.0f);'//NL// &
    &'  if (var > 0.0f) inv = 1.0f/K_SQRT(var);'//NL// &
    &'}'//NL// &
    &'const float base = C > 1.0f ? m0 : 0.0f;'//NL// &
    &'for (uint p = lid; p < NP; p += T) out[size_t(b)*NP + p] = ((Y[p] - base) - mean)*inv;'//NL

! f (N/2+1, N, B) to out (n/2+1, n, 2B), complex: the alignment spectra, then the observations'. The two self-mated
! columns are made Hermitian, as a complex-to-real transform reads them
character(len=*), parameter :: CLIP_SRC = &
    &'const int N = dims[0], n = dims[1], B = dims[2], nh = n/2 + 1;'//NL// &
    &'const int i = int(thread_position_in_grid.x), h = i % nh, kp = (i/nh) % n, b = i/(nh*n), k = kp < n/2 ? kp : kp - n;'//NL// &
    &'if (b >= B) return;'//NL// &
    &'const device float* F = (const device float*)f + 2*size_t(b)*size_t(N/2 + 1)*size_t(N);'//NL// &
    &'const device float* q = ps + NQ*b;'//NL// &
    &'const prep_coeff a = prep_clipped(F, q, h, k, N, n);'//NL// &
    &'float ar = a.re, ai = a.im, orr, oi;'//NL// &
    &'{ const size_t at = 2*(size_t(h) + size_t(N/2 + 1)*size_t(k < 0 ? k + N : k)); orr = F[at]; oi = F[at + 1]; }'//NL// &
    &'if (h == 0 || h == n/2) {'//NL// &
    &'  const int m = k == -n/2 ? k : -k;'//NL// &
    &'  const prep_coeff b_mate = prep_clipped(F, q, h, m, N, n);'//NL// &
    &'  const size_t at = 2*(size_t(h) + size_t(N/2 + 1)*size_t(m < 0 ? m + N : m));'//NL// &
    &'  ar = 0.5f*(ar + b_mate.re); ai = 0.5f*(ai - b_mate.im); orr = 0.5f*(orr + F[at]); oi = 0.5f*(oi - F[at + 1]);'//NL// &
    &'}'//NL// &
    &'device float* R = (device float*)out;'//NL// &
    &'const size_t ob = 2*(size_t(i) + size_t(nh)*size_t(n)*size_t(B));'//NL// &
    &'R[2*size_t(i)] = ar; R[2*size_t(i) + 1] = ai; R[ob] = orr; R[ob + 1] = oi;'//NL

! a group a particle: the soft mask against the mean outside it, less the masked border's mean, in the corner of
! the padded box
character(len=*), parameter :: MASK_SRC = &
    &'const uint n = dims[0], M = dims[1], b = threadgroup_position_in_grid.x, lid = thread_index_in_threadgroup, T = threads_per_threadgroup.x;'//NL// &
    &'const uint sg = simdgroup_index_in_threadgroup, nsg = T / 32, lane = thread_index_in_simdgroup;'//NL// &
    &'const device float* V = im + size_t(b)*n*n;'//NL// &
    &'const float rad = ps[NQ*b + 10], maxrad = 0.5f*min(K_FLOOR(2.0f*(rad + float(dims[2])) + 0.5f), float(n));'//NL// &
    &'const float width = 2.0f*(maxrad - rad), r0 = maxrad - width, mr2 = maxrad*maxrad, hn = 0.5f*float(n);'//NL// &
    &'const uint W = uint(max(1, dims[2]/2));'//NL// &
    &'threadgroup float G0[64]; threadgroup float G1[64];'//NL// &
    &'float s = 0.0f, c = 0.0f;'//NL// &
    &'for (uint p = lid; p < n*n; p += T) {'//NL// &
    &'  const float x = float(p % n) - hn, y = float(p / n) - hn;'//NL// &
    &'  if (x*x + y*y > rad*rad) { s += V[p]; c += 1.0f; }'//NL// &
    &'}'//NL// &
    &'s = simd_sum(s); c = simd_sum(c);'//NL// &
    &'if (lane == 0) { G0[sg] = s; G1[sg] = c; }'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'float S = 0.0f, C = 0.0f;'//NL// &
    &'for (uint i = 0; i < nsg; ++i) { S += G0[i]; C += G1[i]; }'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'const float ave = C > 0.0f ? S/C : 0.0f;'//NL// &
    &'s = 0.0f; c = 0.0f;'//NL// &
    &'for (uint p = lid; p < n*n; p += T) {'//NL// &
    &'  const uint i = p % n, j = p / n;'//NL// &
    &'  if (i >= W && i < n - W && j >= W && j < n - W) continue;'//NL// &
    &'  const float x = float(i) - hn, y = float(j) - hn;'//NL// &
    &'  s += prep_masked(V[p], x*x + y*y, ave, mr2, r0, width) - ave; c += 1.0f;'//NL// &
    &'}'//NL// &
    &'s = simd_sum(s); c = simd_sum(c);'//NL// &
    &'if (lane == 0) { G0[sg] = s; G1[sg] = c; }'//NL// &
    &'threadgroup_barrier(mem_flags::mem_threadgroup);'//NL// &
    &'S = 0.0f; C = 0.0f;'//NL// &
    &'for (uint i = 0; i < nsg; ++i) { S += G0[i]; C += G1[i]; }'//NL// &
    &'const float edge = ave + S/C;'//NL// &
    &'for (uint p = lid; p < M*M; p += T) {'//NL// &
    &'  const uint i = p % M, j = p / M;'//NL// &
    &'  float v = 0.0f;'//NL// &
    &'  if (i < n && j < n) {'//NL// &
    &'    const float x = float(i) - hn, y = float(j) - hn;'//NL// &
    &'    v = prep_masked(V[i + n*j], x*x + y*y, ave, mr2, r0, width) - edge;'//NL// &
    &'  }'//NL// &
    &'  out[size_t(b)*M*M + p] = v;'//NL// &
    &'}'//NL

! f (M/2+1, M, B) on the rings: pft (2, PF, NK, B), ctf (PF, NK, B); tab (8, PF, NK) a sample's window, ctab (2, PF,
! NK) its squared frequency and angle. The image sits in the padded box's corner, so a step of h or k turns the
! phase by a quarter. Past the last shell h wraps over M+1 values, as the host's window does
character(len=*), parameter :: POLAR_SRC = &
    &'const int NS = dims[0]*dims[1], M = dims[2], HM = M/2 + 1;'//NL// &
    &'const int i = int(thread_position_in_grid.x), s = i % NS, b = i / NS;'//NL// &
    &'if (b >= dims[3]) return;'//NL// &
    &'const device float* T = tab + 8*s;'//NL// &
    &'const device float* F = (const device float*)f + 2*size_t(b)*size_t(HM)*size_t(M);'//NL// &
    &'const int ix = int(T[0]), iy = int(T[1]);'//NL// &
    &'float ar = 0.0f, ai = 0.0f;'//NL// &
    &'for (int m = 0; m < 3; ++m) for (int l = 0; l < 3; ++l) {'//NL// &
    &'  int h = ix + l, k = iy + m;'//NL// &
    &'  if (h > M/2) h -= M + 1;'//NL// &
    &'  if (h < -M/2) h += M + 1;'//NL// &
    &'  if (k > M/2) k -= M;'//NL// &
    &'  if (k < -M/2) k += M;'//NL// &
    &'  const bool c = h < 0;'//NL// &
    &'  const int kk = c ? -k : k;'//NL// &
    &'  const size_t at = 2*(size_t(c ? -h : h) + size_t(HM)*size_t(kk < 0 ? kk + M : kk));'//NL// &
    &'  float zr = F[at], zi = c ? -F[at + 1] : F[at + 1];'//NL// &
    &'  const int q = (h + k) & 3;'//NL// &
    &'  const float wr = q == 0 ? zr : (q == 1 ? -zi : (q == 2 ? -zr : zi));'//NL// &
    &'  const float wi = q == 0 ? zi : (q == 1 ? zr : (q == 2 ? -zi : -zr));'//NL// &
    &'  const float w = T[2 + l]*T[5 + m];'//NL// &
    &'  ar += w*wr; ai += w*wi;'//NL// &
    &'}'//NL// &
    &'pft[2*size_t(i)] = 4.0f*ar; pft[2*size_t(i) + 1] = 4.0f*ai;'//NL// &
    &'const device float* q = ps + NQ*b;'//NL// &
    &'ctf[i] = q[9] > 0.5f ? K_ABS(prep_ctf(q, ctab[2*s], ctab[2*s + 1])) : 1.0f;'//NL

! a particle's power a shell: pw (NK, B), the ring's sum of the squared transform
character(len=*), parameter :: POWER_SRC = &
    &'const int PF = dims[0], NK = dims[1];'//NL// &
    &'const int i = int(thread_position_in_grid.x);'//NL// &
    &'if (i >= NK*dims[3]) return;'//NL// &
    &'const device float* P = pft + 2*size_t(i)*size_t(PF);'//NL// &
    &'float s = 0.0f;'//NL// &
    &'for (int j = 0; j < PF; ++j) s += P[2*j]*P[2*j] + P[2*j + 1]*P[2*j + 1];'//NL// &
    &'pw[i] = s;'//NL

! the observations (n, n, B), the second half of im: half the opposite edges' difference taken off either edge
! over W pixels, rows first
character(len=*), parameter :: TAPER_SRC = &
    &'const int n = dims[0], W = dims[1], B = dims[2];'//NL// &
    &'const int p = int(thread_position_in_grid.x), i = p % n, j = (p / n) % n, b = p / (n*n);'//NL// &
    &'if (b >= dims[3]) return;'//NL// &
    &'const device float* V = im + size_t(B + b)*size_t(n)*size_t(n);'//NL// &
    &'float v = V[i + n*j];'//NL// &
    &'const float w = 1.0f/float(W);'//NL// &
    &'const float ai = i < W ? float(W - i)*w : (i >= n - W ? -float(W + i + 1 - n)*w : 0.0f);'//NL// &
    &'const float aj = j < W ? float(W - j)*w : (j >= n - W ? -float(W + j + 1 - n)*w : 0.0f);'//NL// &
    &'if (ai != 0.0f) {'//NL// &
    &'  float s = 0.0f, c = 0.0f;'//NL// &
    &'  for (int m = max(0, j-1); m <= min(n-1, j+1); ++m) { s += V[n*m] - V[n-1 + n*m]; c += 1.0f; }'//NL// &
    &'  v -= ai*0.5f*s/c;'//NL// &
    &'}'//NL// &
    &'if (aj != 0.0f) {'//NL// &
    &'  const float s0 = 0.25f*((V[0] - V[n-1]) + (V[n] - V[2*n-1]));'//NL// &
    &'  const float s1 = 0.25f*((V[n*(n-2)] - V[n-1 + n*(n-2)]) + (V[n*(n-1)] - V[n*n-1]));'//NL// &
    &'  float s = 0.0f, c = 0.0f;'//NL// &
    &'  for (int m = max(0, i-1); m <= min(n-1, i+1); ++m) {'//NL// &
    &'    const float am = m < W ? float(W - m)*w : (m >= n - W ? -float(W + m + 1 - n)*w : 0.0f);'//NL// &
    &'    s += (V[m] - am*s0) - (V[m + n*(n-1)] - am*s1); c += 1.0f;'//NL// &
    &'  }'//NL// &
    &'  v -= aj*0.5f*s/c;'//NL// &
    &'}'//NL// &
    &'out[p] = v;'//NL

type, extends(ptcl_prep_device) :: ptcl_prep_device_mlx
    private
    type(gpu_budget),  pointer :: budget  => null()
    type(gpu_traffic), pointer :: traffic => null()
    type(mlx_array)            :: mnoise, mtab, mctab, d1, d2, d3, d4, d5
    type(mlx_custom_kernel)    :: knorm, kclip, kmask, kpolar, kpower, ktaper
    logical                    :: l_raw_taper = .false. ! an uncropped observation: tapered raw, normalised after
    integer                    :: box = 0, boxc = 0, boxpd = 0, pftsz = 0, nk = 0, kfrom = 0, edge = 0, nb = 0
    integer                    :: previous_device = -1
    logical                    :: exists = .false., loaded = .false.
  contains
    procedure          :: new
    procedure          :: load
    procedure          :: prepare
    procedure          :: fetch
    procedure          :: fetch_obs
    procedure          :: held_bytes
    procedure          :: describe
    procedure          :: kill
    procedure, private :: drop
end type ptcl_prep_device_mlx

contains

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

    ! takes the GPU as MLX's default device for this process; status 0, or the library's message
    subroutine new( self, budget, traffic, status, message )
        class(ptcl_prep_device_mlx),    intent(inout) :: self
        type(gpu_budget),  target,      intent(inout) :: budget
        type(gpu_traffic), target,      intent(inout) :: traffic
        integer,                        intent(out)   :: status
        character(len=:),  allocatable, intent(out)   :: message
        call self%kill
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
    end subroutine new

    ! the three-tap window as the host evaluates it at oversampling 2
    pure real(real32) function window( x )
        real(real32), intent(in) :: x
        real(real32), parameter :: c(0:14) = [1.0000000, 1.0517297e1, 2.7653385e1, 3.2315430e1, 2.1241936e1, 8.9363103, 2.6107175,&
            &5.6036106e-1, 9.2085685e-2, 1.1956698e-2, 1.2575214e-3, 1.0930353e-4, 7.9831782e-6, 4.9681336e-7, 2.6658846e-8]
        real(real32) :: u
        integer      :: i
        window = 0.
        if( abs(x) > 1.5 ) return
        u      = max(0., 1. - (x/1.5)*(x/1.5))
        window = c(14)
        do i = 13, 0, -1
            window = window*u + c(i)
        enddo
        window = window/3.
    end function window

    ! the bytes a chunk of nb particles takes while it is prepared
    pure integer(int64) function chunk_bytes( box, nc, pftsz, nk, nb ) result( b )
        integer, intent(in) :: box, nc, pftsz, nk, nb
        integer(int64) :: n2, c2, p2
        n2 = int(box, int64)**2
        c2 = int(nc, int64)**2
        p2 = 4_int64 * c2
        b  = int(nb, int64) * (4_int64*n2 + 4_int64*n2 + 4_int64*(n2 + 2*box) + 2_int64*4_int64*(c2 + 2*nc) + 8_int64*c2 +&
            &4_int64*p2 + 4_int64*(p2 + 4*nc) + 12_int64*int(pftsz, int64)*int(nk, int64) + 4_int64*c2 + 4_int64*(c2 + 2*nc))
    end function chunk_bytes

    subroutine load( self, setup, status, message )
        class(ptcl_prep_device_mlx),   intent(inout) :: self
        type(ptcl_prep_setup),         intent(in)    :: setup
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_custom_kernel_spec) :: s
        real(real32), allocatable :: tab(:,:,:), ctab(:,:,:)
        real(real32)   :: p(2), w(3), q(2)
        integer        :: i, k, l, d, lo, st, nc, np, nb
        integer(int64) :: one
        status  = 0
        message = ''
        if( .not. self%exists )then
            status  = 1
            message = 'the device was not made'
            return
        endif
        call self%drop
        if( setup%kfrom < 2 .or. setup%box_crop > setup%box .or. modulo(setup%box, 2) /= 0 .or. modulo(setup%box_crop, 2) /= 0 )then
            status  = 1
            message = 'the preparation takes even boxes, a crop no larger than the box and rings from the second shell'
            return
        endif
        if( size(setup%rings,1) /= 2 .or. size(setup%noise,1) /= setup%box**2 .or. size(setup%noise,2) /= 2 )then
            status  = 1
            message = 'the rings or the noise regions do not have the set-up''s shape'
            return
        endif
        self%box   = setup%box
        self%boxc  = setup%box_crop
        self%boxpd = 2 * setup%box_crop
        self%pftsz = size(setup%rings,2)
        self%nk    = size(setup%rings,3)
        self%kfrom = setup%kfrom
        self%edge  = setup%edge
        ! a chunk and the two queued behind it within a quarter of the work share
        one     = chunk_bytes(self%box, self%boxc, self%pftsz, self%nk, 1)
        self%nb = int(max(1_int64, min(int(NB_MAX, int64), self%budget%work_bytes() / (4_int64 * NFLIGHT * one))))
        nb = self%nb
        nc = self%boxc
        np = self%boxpd
        allocate(tab(8,self%pftsz,self%nk), ctab(2,self%pftsz,self%nk))
        !$omp parallel do default(shared) private(i,k,l,d,lo,p,w,q) schedule(static)
        do k = 1, self%nk
            do i = 1, self%pftsz
                p = 2. * setup%rings(:,i,k)
                do d = 1, 2
                    lo = nint(p(d)) - 1
                    do l = 1, 3
                        w(l) = window(real(lo+l-1) - p(d))
                    enddo
                    tab(d,i,k)         = real(lo)
                    tab(3*d:3*d+2,i,k) = w * (1. / sum(w))
                enddo
                q = setup%rings(:,i,k) / real(nc)
                ctab(1,i,k) = q(1)*q(1) + q(2)*q(2)
                ctab(2,i,k) = atan2(setup%rings(2,i,k), setup%rings(1,i,k))
            enddo
        enddo
        !$omp end parallel do
        self%mtab   = mlx_from(tab)
        self%mctab  = mlx_from(ctab)
        self%mnoise = mlx_from(setup%noise)
        self%d1     = mlx_from([self%box**2, 0, 0, 0, 0, 0, 0, 0])
        self%d2     = mlx_from([self%box, nc, nb, 0, 0, 0, 0, 0])
        self%d3     = mlx_from([nc, np, self%edge, 0, 0, 0, 0, 0])
        self%d4     = mlx_from([self%pftsz, self%nk, np, nb, 0, 0, 0, 0])
        self%l_raw_taper = nc == self%box
        self%d5     = mlx_from([nc, self%edge, merge(0, nb, self%l_raw_taper), nb, 0, 0, 0, 0])
        call self%traffic%called(8)
        self%loaded = .true.
        s = mlx_custom_kernel_spec()
        s%name               = 'simple_prep_norm'
        s%source             = NORM_SRC
        s%cuda_source        = NORM_SRC
        s%header             = HELP
        s%input_names        = [character(len=4) :: 'y', 'o', 'ps', 'dims']
        s%output_names       = [character(len=3) :: 'out']
        s%grid               = [TG*nb, 1, 1]
        s%threadgroup        = [TG, 1, 1]
        s%output_shapes      = [self%box, self%box, nb]
        s%output_ranks       = [3]
        s%output_dtypes      = [MLX_DTYPES%float32]
        s%template_int_names = [character(len=2) :: 'NQ']
        s%template_ints      = [NQ]
        call self%knorm%new(s, status=st)
        if( failed(st, 'the normalisation''s kernel', status, message) ) return
        s%name          = 'simple_prep_clip'
        s%source        = CLIP_SRC
        s%cuda_source   = CLIP_SRC
        s%input_names   = [character(len=4) :: 'f', 'ps', 'dims']
        s%grid          = [(nc/2+1)*nc*nb, 1, 1]
        s%threadgroup   = [256, 1, 1]
        s%output_shapes = [nc/2+1, nc, 2*nb]
        s%output_dtypes = [MLX_DTYPES%complex64]
        call self%kclip%new(s, status=st)
        if( failed(st, 'the crop''s kernel', status, message) ) return
        s%name          = 'simple_prep_mask'
        s%source        = MASK_SRC
        s%cuda_source   = MASK_SRC
        s%input_names   = [character(len=4) :: 'im', 'ps', 'dims']
        s%grid          = [TG*nb, 1, 1]
        s%threadgroup   = [TG, 1, 1]
        s%output_shapes = [np, np, nb]
        s%output_dtypes = [MLX_DTYPES%float32]
        call self%kmask%new(s, status=st)
        if( failed(st, 'the mask''s kernel', status, message) ) return
        s%name          = 'simple_prep_taper'
        s%source        = TAPER_SRC
        s%cuda_source   = TAPER_SRC
        s%input_names   = [character(len=4) :: 'im', 'dims']
        s%grid          = [nc*nc*nb, 1, 1]
        s%threadgroup   = [256, 1, 1]
        s%output_shapes = [nc, nc, nb]
        call self%ktaper%new(s, status=st)
        if( failed(st, 'the taper''s kernel', status, message) ) return
        s = mlx_custom_kernel_spec()
        s%name               = 'simple_prep_polar'
        s%source             = POLAR_SRC
        s%cuda_source        = POLAR_SRC
        s%header             = HELP
        s%input_names        = [character(len=4) :: 'f', 'tab', 'ctab', 'ps', 'dims']
        s%output_names       = [character(len=3) :: 'pft', 'ctf']
        s%grid               = [pad256(self%pftsz*self%nk*nb), 1, 1]
        s%threadgroup        = [256, 1, 1]
        s%output_shapes      = [2, self%pftsz, self%nk, nb, self%pftsz, self%nk, nb]
        s%output_ranks       = [4, 3]
        s%output_dtypes      = [MLX_DTYPES%float32, MLX_DTYPES%float32]
        s%template_int_names = [character(len=2) :: 'NQ']
        s%template_ints      = [NQ]
        call self%kpolar%new(s, status=st)
        if( failed(st, 'the rings'' kernel', status, message) ) return
        s = mlx_custom_kernel_spec()
        s%name          = 'simple_prep_power'
        s%source        = POWER_SRC
        s%cuda_source   = POWER_SRC
        s%header        = HELP
        s%input_names   = [character(len=4) :: 'pft', 'dims']
        s%output_names  = [character(len=2) :: 'pw']
        s%grid          = [self%nk*nb, 1, 1]
        s%threadgroup   = [1, 1, 1]
        s%output_shapes = [self%nk, nb]
        s%output_ranks  = [2]
        s%output_dtypes = [MLX_DTYPES%float32]
        call self%kpower%new(s, status=st)
        if( failed(st, 'the powers'' kernel', status, message) ) return
        call self%traffic%called(6)
    end subroutine load

    pure integer function pad256( n )
        integer, intent(in) :: n
        pad256 = 256 * ((n + 255) / 256)
    end function pad256

    subroutine prepare( self, n, imgs, scalars, l_obs, pft, ctf, obs, powers, status, message )
        class(ptcl_prep_device_mlx),   intent(inout) :: self
        integer,                       intent(in)    :: n
        real,                          intent(in)    :: imgs(:,:,:), scalars(:,:)
        logical,                       intent(in)    :: l_obs
        class(gpu_array), allocatable, intent(inout) :: pft, ctf, obs
        real,                          intent(out)   :: powers(:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_array), allocatable :: a(:), b(:), c(:), d(:), e(:), g(:), t(:), cpft(:), cctf(:), cobs(:), cpw(:)
        type(mlx_array) :: my, mps, f1, f2, f3, apft, actf, aobs, apw
        real(real32), allocatable :: yb(:,:,:), qb(:,:), pw(:,:)
        integer        :: nch, ic, i0, m, st, nb, nc, npend, j
        integer(int64) :: nhc
        status  = 0
        message = ''
        if( .not. self%loaded )then
            status  = 1
            message = 'no pass is loaded on the preparation''s device'
            return
        endif
        if( n < 1 .or. size(imgs,1) /= self%box .or. size(imgs,2) /= self%box .or. size(imgs,3) < n .or.&
            &size(scalars,1) /= NQ .or. size(scalars,2) < n .or. size(powers,1) /= self%nk .or. size(powers,2) < n )then
            status  = 1
            message = 'the batch does not have the loaded pass''s shape'
            return
        endif
        nb    = self%nb
        nc    = self%boxc
        nch   = (n + nb - 1) / nb
        nhc   = int(nc/2 + 1, int64) * int(nc, int64)
        npend = 0
        allocate(cpft(nch), cctf(nch), cpw(nch), yb(self%box,self%box,nb), qb(NQ,nb))
        if( l_obs ) allocate(cobs(nch))
        do ic = 1, nch
            i0 = (ic - 1) * nb
            m  = min(nb, n - i0)
            yb(:,:,1:m) = imgs(:,:,i0+1:i0+m)
            qb(:,1:m)   = scalars(:,i0+1:i0+m)
            if( m < nb )then
                yb(:,:,m+1:) = 0.
                qb(:,m+1:)   = 0.
            endif
            my  = mlx_from(yb)
            mps = mlx_from(qb)
            call self%traffic%add_sent(GPU_SENT_IMAGES, int(m, int64) * 4_int64 * int(self%box, int64)**2)
            call self%traffic%add_sent(GPU_SENT_PTCL_NUMBERS, int(m, int64) * 4_int64 * NQ)
            call self%knorm%apply([my, self%mnoise, mps, self%d1], a, st)
            if( failed(st, 'the normalisation', status, message) ) return
            f1 = mlx_rfft2(a(1), [1,2], norm=MLX_FFT_NORMS%forward)
            call self%kclip%apply([f1, mps, self%d2], b, st)
            if( failed(st, 'the crop', status, message) ) return
            f2 = mlx_irfft2(b(1), [1,2], norm=MLX_FFT_NORMS%forward)
            call self%kmask%apply([f2, mps, self%d3], c, st)
            if( failed(st, 'the mask', status, message) ) return
            f3 = mlx_rfft2(c(1), [1,2], norm=MLX_FFT_NORMS%forward)
            call self%kpolar%apply([f3, self%mtab, self%mctab, mps, self%d4], d, st)
            if( failed(st, 'the rings', status, message) ) return
            call self%kpower%apply([d(1), self%d4], g, st)
            if( failed(st, 'the powers', status, message) ) return
            cpft(ic) = d(1)
            cctf(ic) = d(2)
            cpw(ic)  = g(1)
            if( l_obs )then
                if( self%l_raw_taper )then
                    call self%ktaper%apply([my, self%d5], t, st)
                    if( failed(st, 'the taper', status, message) ) return
                    call self%knorm%apply([t(1), self%mnoise, mps, self%d1], e, st)
                    call t(1)%kill()
                else
                    call self%ktaper%apply([f2, self%d5], e, st)
                endif
                if( failed(st, 'the taper', status, message) ) return
                cobs(ic) = mlx_rfft2(e(1), [1,2], norm=MLX_FFT_NORMS%forward)
                call e(1)%kill()
                call mlx_async_eval([cpft(ic), cctf(ic), cpw(ic), cobs(ic)], status=st)
            else
                call mlx_async_eval([cpft(ic), cctf(ic), cpw(ic)], status=st)
            endif
            if( failed(st, 'a chunk''s evaluation', status, message) ) return
            call self%traffic%called(merge(16, 13, l_obs))
            call a(1)%kill()
            call b(1)%kill()
            call c(1)%kill()
            call d(1)%kill()
            call d(2)%kill()
            call g(1)%kill()
            call f1%kill()
            call f2%kill()
            call f3%kill()
            call my%kill()
            call mps%kill()
            ! a chunk's work stays on the device until it is done: no more than a few wait
            npend = npend + 1
            if( npend >= NFLIGHT )then
                call mlx_eval([cpw(ic)], status=st)
                if( failed(st, 'a chunk''s evaluation', status, message) ) return
                call self%traffic%called(1)
                npend = 0
            endif
        enddo
        if( nch == 1 )then
            apft = cpft(1)
            actf = cctf(1)
            apw  = cpw(1)
            if( l_obs ) aobs = cobs(1)
        else
            apft = mlx_concatenate(cpft, 4)
            actf = mlx_concatenate(cctf, 3)
            apw  = mlx_concatenate(cpw, 2)
            if( l_obs ) aobs = mlx_concatenate(cobs, 3)
            call self%traffic%called(merge(4, 3, l_obs))
        endif
        allocate(pw(self%nk,nch*nb))
        call mlx_to(pw, apw, status=st)
        if( failed(st, 'the powers'' fetch', status, message) ) return
        call self%traffic%called(1)
        call self%traffic%add_fetched(GPU_FETCHED_POWERS, int(n, int64) * 4_int64 * int(self%nk, int64))
        powers(:,1:n) = pw(:,1:n)
        call self%traffic%note_memory(mlx_peak_memory(), mlx_active_memory(), cache=mlx_cache_memory())
        call hold_array(pft, apft, n, ptcl_prep_pft_bytes(self%pftsz, self%nk, nch*nb))
        call hold_array(ctf, actf, n, ptcl_prep_ctf_bytes(self%pftsz, self%nk, nch*nb))
        if( l_obs ) call hold_array(obs, aobs, n, 8_int64 * nhc * int(nch*nb, int64))
        do j = 1, nch
            call cpft(j)%kill()
            call cctf(j)%kill()
            call cpw(j)%kill()
            if( l_obs ) call cobs(j)%kill()
        enddo
        call apft%kill()
        call actf%kill()
        call apw%kill()
        if( l_obs ) call aobs%kill()
    end subroutine prepare

    subroutine fetch( self, pft, ctf, n, pfts, ctfs, status, message )
        class(ptcl_prep_device_mlx),   intent(inout) :: self
        class(gpu_array),              intent(in)    :: pft, ctf
        integer,                       intent(in)    :: n
        complex,                       intent(out)   :: pfts(:,:,:)
        real,                          intent(out)   :: ctfs(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_array) :: ap, ac
        real(real32), allocatable :: p(:,:,:,:), c(:,:,:)
        integer :: st, i, k
        logical :: ok
        status  = 0
        message = ''
        call held_array(pft, ap, ok)
        if( ok ) call held_array(ctf, ac, ok)
        if( .not. ok .or. n > pft%count .or. size(pfts,1) /= self%pftsz .or. size(pfts,2) /= self%nk )then
            status  = 1
            message = 'the holders are not a prepared batch of this device'
            return
        endif
        allocate(p(2,self%pftsz,self%nk,pft%nbytes / (8_int64 * self%pftsz * self%nk)),&
            &c(self%pftsz,self%nk,ctf%nbytes / (4_int64 * self%pftsz * self%nk)))
        call mlx_to(p, ap, status=st)
        if( failed(st, 'the transforms'' fetch', status, message) ) return
        call mlx_to(c, ac, status=st)
        if( failed(st, 'the transfer functions'' fetch', status, message) ) return
        call self%traffic%called(2)
        call self%traffic%add_fetched(GPU_FETCHED_PTCLS, int(n, int64) * 12_int64 * int(self%pftsz, int64) * int(self%nk, int64))
        !$omp parallel do default(shared) private(i,k) schedule(static)
        do i = 1, n
            do k = 1, self%nk
                pfts(:,k,i) = cmplx(p(1,:,k,i), p(2,:,k,i))
                ctfs(:,k,i) = c(:,k,i)
            enddo
        enddo
        !$omp end parallel do
        call ap%kill()
        call ac%kill()
    end subroutine fetch

    subroutine fetch_obs( self, obs, n, planes, status, message )
        class(ptcl_prep_device_mlx),   intent(inout) :: self
        class(gpu_array),              intent(in)    :: obs
        integer,                       intent(in)    :: n
        complex,                       intent(out)   :: planes(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_array) :: ao
        complex(real32), allocatable :: f(:,:,:)
        integer :: st, i, h, k, kp, nc
        logical :: ok
        status  = 0
        message = ''
        nc = self%boxc
        call held_array(obs, ao, ok)
        if( .not. ok .or. n > obs%count .or. size(planes,1) /= nc/2 + 1 .or. size(planes,2) /= nc )then
            status  = 1
            message = 'the holder is not a prepared batch''s observations of this device'
            return
        endif
        allocate(f(nc/2+1,nc,obs%nbytes / (8_int64 * (nc/2 + 1) * nc)))
        call mlx_to(f, ao, status=st)
        if( failed(st, 'the observations'' fetch', status, message) ) return
        call self%traffic%called(1)
        call self%traffic%add_fetched(GPU_FETCHED_OBS, int(n, int64) * 8_int64 * int(nc/2 + 1, int64) * int(nc, int64))
        ! the image's centre goes to the origin: the sign alternates with h + k
        !$omp parallel do default(shared) private(i,h,k,kp) schedule(static)
        do i = 1, n
            do k = -nc/2, nc/2 - 1
                kp = merge(k + nc, k, k < 0) + 1
                do h = 0, nc/2
                    planes(h+1,k+nc/2+1,i) = merge(-f(h+1,kp,i), f(h+1,kp,i), modulo(h + k, 2) == 1)
                enddo
            enddo
        enddo
        !$omp end parallel do
        call ao%kill()
    end subroutine fetch_obs

    pure integer(int64) function held_bytes( self, n )
        class(ptcl_prep_device_mlx), intent(in) :: self
        integer,                     intent(in) :: n
        integer :: nb
        nb         = max(1, self%nb)
        held_bytes = ptcl_prep_held_bytes(self%pftsz, self%nk, nb * ((max(0, n) + nb - 1) / nb))
    end function held_bytes

    function describe( self ) result( line )
        class(ptcl_prep_device_mlx), intent(in) :: self
        character(len=:), allocatable :: line
        character(len=160) :: buf
        write(buf,'(a,i0,a,i0,a,i0,a,i0,a,i0,a)') 'MLX preparation device, box ', self%box, ' cropped to ', self%boxc, ', ',&
            &self%pftsz, ' angles by ', self%nk, ' shells, ', self%nb, ' particles a chunk'
        line = trim(buf)
    end function describe

    ! releases the loaded pass
    subroutine drop( self )
        class(ptcl_prep_device_mlx), intent(inout) :: self
        if( .not. self%loaded ) return
        call self%mnoise%kill()
        call self%mtab%kill()
        call self%mctab%kill()
        call self%d1%kill()
        call self%d2%kill()
        call self%d3%kill()
        call self%d4%kill()
        call self%d5%kill()
        call self%knorm%kill()
        call self%kclip%kill()
        call self%kmask%kill()
        call self%kpolar%kill()
        call self%kpower%kill()
        call self%ktaper%kill()
        self%loaded = .false.
    end subroutine drop

    subroutine kill( self )
        class(ptcl_prep_device_mlx), intent(inout) :: self
        integer :: st
        call self%drop
        if( self%previous_device >= 0 ) call mlx_set_default_device(self%previous_device, status=st)
        self%previous_device = -1
        self%budget  => null()
        self%traffic => null()
        self%exists  = .false.
    end subroutine kill

end module simple_ptcl_prep_device_mlx
