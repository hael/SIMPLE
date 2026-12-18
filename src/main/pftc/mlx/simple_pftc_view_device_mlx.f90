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
use simple_pftc_view_device,       only: pftc_view_device, VIEW_NGEOM, VIEW_NSUMS
use simple_gpu_array_device,       only: gpu_array
use simple_gpu_array_mlx,          only: held_array
use simple_gpu_budget,             only: gpu_budget
use simple_gpu_traffic,            only: gpu_traffic, GPU_SENT_VOLUMES, GPU_SENT_PTCLS, GPU_SENT_PAIRS, GPU_FETCHED_VIEW_SUMS, &
    &GPU_START_DEVICE
implicit none

public :: pftc_view_device_mlx
private

integer,          parameter :: THREADGROUP = 64
integer,          parameter :: TILE_MAX    = 1024             ! the most entries of one kernel call
integer,          parameter :: NPAR        = 7
integer(int64),   parameter :: INDEX_MAX   = 4294967295_int64 ! the kernel indexes with 32 unsigned bits
real(real32),     parameter :: TRIAL_TOL   = 1.e-4_real32
character(len=1), parameter :: NL          = achar(10)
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
character(len=*), parameter :: KERNEL_BODY = &
    &'uint pftsz = ring_shape[0];'//NL// &
    &'uint nk = ctf_shape[1];'//NL// &
    &'if (ik >= nk || e >= uint(par[6])) return;'//NL// &
    &'float kk = par[0] + float(ik);'//NL// &
    &'float padf = par[1];'//NL// &
    &'int lw = int(par[2]);'//NL// &
    &'float ax = par[3];'//NL// &
    &'float ay = par[4];'//NL// &
    &'float dang = par[5];'//NL// &
    &'float rhi = float(lw - 1);'//NL// &
    &'float rlo = -rhi;'//NL// &
    &'uint n1 = uint(lw + 1);'//NL// &
    &'uint n2 = uint(2 * lw + 1);'//NL// &
    &'uint slot = uint(idx[2 * e]);'//NL// &
    &'uint g0 = 19 * e;'//NL// &
    &'float ct = geom[g0 + 15];'//NL// &
    &'float st = geom[g0 + 16];'//NL// &
    &'float sx = geom[g0 + 17];'//NL// &
    &'float sy = geom[g0 + 18];'//NL// &
    &'uint pbase = pftsz * (ik + nk * slot);'//NL// &
    &'uint cbase = n1 * n2 * n2 * uint(idx[2 * e + 1]);'//NL// &
    &'float acc[21];'//NL// &
    &'for (int j = 0; j < 21; ++j) acc[j] = 0.0f;'//NL// &
    &'for (uint p = 0; p < pftsz; ++p) {'//NL// &
    &'  float u1 = ring[2 * p];'//NL// &
    &'  float u2 = ring[2 * p + 1];'//NL// &
    &'  float q1 = kk * (ct * u1 + st * u2);'//NL// &
    &'  float q2 = kk * (ct * u2 - st * u1);'//NL// &
    &'  int i0[3];'//NL// &
    &'  float w[3][3];'//NL// &
    &'  float d[3][3];'//NL// &
    &'  for (int a = 0; a < 3; ++a) {'//NL// &
    &'    float loc = padf * (q1 * geom[g0 + a] + q2 * geom[g0 + 3 + a]);'//NL// &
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
    &'    sr[a] = padf * (geom[g0 + 3 * a] * gr[0] + geom[g0 + 3 * a + 1] * gr[1] + geom[g0 + 3 * a + 2] * gr[2]);'//NL// &
    &'    si[a] = padf * (geom[g0 + 3 * a] * gi[0] + geom[g0 + 3 * a + 1] * gi[1] + geom[g0 + 3 * a + 2] * gi[2]);'//NL// &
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
    &'    float s = geom[g0 + 9 + 3 * a] * q2 - geom[g0 + 10 + 3 * a] * q1;'//NL// &
    &'    jr[3 + a] = -(geom[g0 + 11 + 3 * a] * crr + s * sr[2]);'//NL// &
    &'    ji[3 + a] = -(geom[g0 + 11 + 3 * a] * cri + s * si[2]);'//NL// &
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
    &'  }'//NL// &
    &'}'//NL// &
    &'uint ob = 21 * (ik + nk * e);'//NL// &
    &'for (int j = 0; j < 21; ++j) sums[ob + j] = acc[j];'//NL

type, extends(pftc_view_device) :: pftc_view_device_mlx
    private
    type(mlx_custom_kernel)        :: kernel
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
    procedure :: describe
    procedure :: kill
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
        real(real64)    :: t0, t1, t_wait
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
            evaluate_tile: block
                call self%traffic%called(1)
                call mlx_from_checked(self%geom_tile, g, status)
                if( status /= 0 ) exit evaluate_tile
                call self%traffic%called(1)
                call mlx_from_checked(self%idx_tile, ix, status)
                if( status /= 0 ) exit evaluate_tile
                call self%traffic%called(1)
                call mlx_from_checked(self%par, par, status)
                if( status /= 0 ) exit evaluate_tile
                call self%traffic%called(1)
                call self%kernel%apply([self%cube, self%ptcl, self%ctf, self%ring, g, ix, par], outs, status)
                if( status /= 0 ) exit evaluate_tile
                ! only the call's entries are fetched
                call self%traffic%called(2)
                part = mlx_slice(outs(1), 3, 1, tn)
                t_wait = omp_get_wtime()
                call mlx_eval(part, status=status)
                if( status /= 0 ) exit evaluate_tile
                t1 = omp_get_wtime()
                call self%traffic%add_wait(t1 - t_wait)
                call self%traffic%called(1)
                call mlx_to(self%sums_tile(:,:,1:tn), part, status=status)
            end block evaluate_tile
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
