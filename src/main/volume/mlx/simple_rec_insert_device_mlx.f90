!@descr: the insertion on the GPU through mlx-fortran: a thread a voxel of a padded half lattice gathers the samples whose window reaches it
! The planes' weighted values are made on the device from the observations. A voxel sums the samples of every pose
! whose three-tap window holds it; the lattice lives in blocks of 8 by 8 by 4 voxels inside the sphere the planes
! reach. The point group's operators that map the lattice onto itself are applied to the finished grid, so a plane
! goes in once a coset of their subgroup.
module simple_rec_insert_device_mlx
use, intrinsic :: iso_fortran_env, only: real32, real64, int64
use mlxf,                          only: mlx_array, mlx_custom_kernel, mlx_custom_kernel_spec, mlx_from, mlx_to, mlx_eval,&
    &mlx_async_eval, mlx_last_error, mlx_set_default_device, mlx_default_device, mlx_peak_memory, mlx_active_memory,&
    &mlx_cache_memory, MLX_DTYPES, MLX_DEVICES
use simple_gpu_array_device,       only: gpu_array
use simple_gpu_array_mlx,          only: held_array, GPU_KERNEL_PLAIN
use simple_gpu_budget,             only: gpu_budget
use simple_gpu_traffic,            only: gpu_traffic, GPU_SENT_POSES, GPU_SENT_PLANES, GPU_FETCHED_ACCUMS
use simple_rec_insert_device,      only: rec_insert_device, rec_insert_setup, INSERT_NPOSE
implicit none

public :: rec_insert_device_mlx
private

character(len=1), parameter :: NL      = achar(10)
integer,          parameter :: NPS     = INSERT_NPOSE
integer,          parameter :: NCHUNK  = 512   ! poses a chunk at most
integer,          parameter :: NFLIGHT = 3     ! chunks queued before one is waited for
real(real32),     parameter :: OP_TOL  = 1.e-4 ! an operator's entries are whole numbers within this

! y (2, R+1, 2R+1, planes) with h first, or with dims[2] = n the transforms (n/2+1, n, planes) of images centred
! in their box; lut (4, 2R+1, R+1) with k first; ps (NPS, poses); out (3, 2R+1, R+1, poses) with k first: the
! weighted value and the squared transfer's weight of every sample with h from 0
character(len=*), parameter :: PLANES_SRC = &
    &'const int R = dims[0], NK = 2*R + 1, NH = R + 1, NR = NK*NH;'//NL// &
    &'const int i = int(thread_position_in_grid.x), r = i % NR, ip = i / NR, h = r / NK, k = r % NK - R;'//NL// &
    &'if (ip >= dims[4]) return;'//NL// &
    &'float ox = 0.0f, oy = 0.0f, oz = 0.0f;'//NL// &
    &'if (ip < dims[3] && h*h + k*k <= dims[1]) {'//NL// &
    &'  const device float* q = ps + NPS*ip;'//NL// &
    &'  const device float* L = lut + 4*r;'//NL// &
    &'  const int n = dims[2];'//NL// &
    &'  const size_t at = n > 0 ? size_t(h) + size_t(n/2 + 1)*(size_t(k < 0 ? k + n : k) + size_t(n)*size_t(q[11]))'//NL// &
    &'                          : size_t(h) + size_t(NH)*(size_t(k + R) + size_t(NK)*size_t(q[11]));'//NL// &
    &'  const device float* Y = (const device float*)y;'//NL// &
    &'  float yr = Y[2*at], yi = Y[2*at + 1];'//NL// &
    &'  if (n > 0 && ((h + k) & 1)) { yr = -yr; yi = -yi; }'//NL// &
    &'  float c = 1.0f;'//NL// &
    &'  if (q[9] > 0.5f) {'//NL// &
    &'    const float ct = K_COS(2.0f*(L[1] - q[6]));'//NL// &
    &'    const float df = 0.5f*(q[4] + ct*q[5]);'//NL// &
    &'    c = K_SIN(3.14159265358979f*q[2]*L[0]*(df - q[3]*L[0]) + q[7] + q[8]);'//NL// &
    &'    if (q[9] > 1.5f) c = K_ABS(c);'//NL// &
    &'  }'//NL// &
    &'  const float a = float(h)*q[0] + float(k)*q[1], ca = K_COS(a), sa = K_SIN(a);'//NL// &
    &'  const float s = c*q[10]*L[2];'//NL// &
    &'  ox = s*(ca*yr + sa*yi); oy = s*(ca*yi - sa*yr); oz = c*c*q[10]*L[3];'//NL// &
    &'}'//NL// &
    &'out[3*size_t(i)] = ox; out[3*size_t(i)+1] = oy; out[3*size_t(i)+2] = oz;'//NL

! acc, out (3, 256, blocks); bl (4, blocks) the blocks' origins; a pose and coset c has r1 (4, c) the plane's first
! axis and 0.751 of its 1-norm, r2 its second axis, rn its normal and 1.501 of the normal's 1-norm, i2 half the
! reciprocal of the second axis; pv the planes' values. A group of 32 threads holds 4 by 4 by 2 voxels and looks
! only at the poses whose plane passes within a window of them. w3 is the window: the outer tap's normalised
! weight at offset t of a sample from its lattice point is E(t^2) + t O(t^2), the centre's what is left of one
character(len=*), parameter :: INSERT_SRC = &
    &'const uint tg = threadgroup_position_in_grid.x, lt = thread_index_in_threadgroup;'//NL// &
    &'const uint l = lt & 31u, s = lt >> 5;'//NL// &
    &'const int NC = dims[0], R = dims[1], NS = dims[2], R2 = dims[3];'//NL// &
    &'const int NK = 2*R + 1, NH = R + 1;'//NL// &
    &'const int sox = bl[4*tg] + 4*int(s & 1u), soy = bl[4*tg+1] + 4*int((s >> 1) & 1u), soz = bl[4*tg+2] + 2*int(s >> 2);'//NL// &
    &'const float vx = float(sox + int(l & 3u)), vy = float(soy + int((l >> 2) & 3u)), vz = float(soz + int(l >> 4));'//NL// &
    &'const float cx = float(sox) + 1.5f, cy = float(soy) + 1.5f, cz = float(soz) + 0.5f;'//NL// &
    &'float sumx = 0.0f, sumy = 0.0f, sumz = 0.0f;'//NL// &
    &'for (int w = 0; w < NC; w += 32) {'//NL// &
    &'  bool near = false;'//NL// &
    &'  if (w + int(l) < NC) {'//NL// &
    &'    const device float* n = rn + 4*(w + int(l));'//NL// &
    &'    near = K_ABS(cx*n[0] + cy*n[1] + cz*n[2]) <= 3.002f*K_ABS(n[0]) + 3.002f*K_ABS(n[1]) + 2.002f*K_ABS(n[2]);'//NL// &
    &'  }'//NL// &
    &'  uint m = simd_or(near ? (1u << l) : 0u);'//NL// &
    &'  for (int b = 0; b < 32 && m != 0u; ++b) {'//NL// &
    &'    if (((m >> b) & 1u) == 0u) continue;'//NL// &
    &'    m &= ~(1u << b);'//NL// &
    &'    const int c = w + b;'//NL// &
    &'    const device float* nn = rn + 4*c;'//NL// &
    &'    if (K_ABS(vx*nn[0] + vy*nn[1] + vz*nn[2]) > nn[3]) continue;'//NL// &
    &'    const device float* a1 = r1 + 4*c;'//NL// &
    &'    const device float* b2 = r2 + 4*c;'//NL// &
    &'    const device float* iv = i2 + 4*c;'//NL// &
    &'    const float hc = 0.5f*(vx*a1[0] + vy*a1[1] + vz*a1[2]);'//NL// &
    &'    const int h1 = int(K_FLOOR(hc + a1[3]));'//NL// &
    &'    const int ip = c / NS;'//NL// &
    &'    for (int h = int(K_CEIL(hc - a1[3])); h <= h1; ++h) {'//NL// &
    &'      const float Ax = vx - 2.0f*float(h)*a1[0], Ay = vy - 2.0f*float(h)*a1[1], Az = vz - 2.0f*float(h)*a1[2];'//NL// &
    &'      const float px = (Ax - 1.501f)*iv[0], qx = (Ax + 1.501f)*iv[0];'//NL// &
    &'      const float py = (Ay - 1.501f)*iv[1], qy = (Ay + 1.501f)*iv[1];'//NL// &
    &'      const float pz = (Az - 1.501f)*iv[2], qz = (Az + 1.501f)*iv[2];'//NL// &
    &'      const float lo = max(max(min(px, qx), min(py, qy)), max(min(pz, qz), float(-R)));'//NL// &
    &'      const float hi = min(min(max(px, qx), max(py, qy)), min(max(pz, qz), float(R)));'//NL// &
    &'      const int k1 = int(K_FLOOR(hi));'//NL// &
    &'      for (int k = int(K_CEIL(lo)); k <= k1; ++k) {'//NL// &
    &'        if (h*h + k*k > R2) continue;'//NL// &
    &'        const float lx = 2.0f*(float(h)*a1[0] + float(k)*b2[0]);'//NL// &
    &'        const float ly = 2.0f*(float(h)*a1[1] + float(k)*b2[1]);'//NL// &
    &'        const float lz = 2.0f*(float(h)*a1[2] + float(k)*b2[2]);'//NL// &
    &'        const float ix = K_ROUND(lx), iy = K_ROUND(ly), iz = K_ROUND(lz);'//NL// &
    &'        const float jx = vx - ix, jy = vy - iy, jz = vz - iz;'//NL// &
    &'        if (K_ABS(jx) > 1.5f || K_ABS(jy) > 1.5f || K_ABS(jz) > 1.5f) continue;'//NL// &
    &'        const float g = insert_tap(w3, jx, lx - ix)*insert_tap(w3, jy, ly - iy)*insert_tap(w3, jz, lz - iz);'//NL// &
    &'        const int sg = h < 0 ? -1 : 1;'//NL// &
    &'        const device float* P = pv + 3*(size_t(sg*k + R) + size_t(NK)*(size_t(sg*h) + size_t(NH)*size_t(ip)));'//NL// &
    &'        sumx += g*P[0]; sumy += g*float(sg)*P[1]; sumz += g*P[2];'//NL// &
    &'      }'//NL// &
    &'    }'//NL// &
    &'  }'//NL// &
    &'}'//NL// &
    &'const size_t at = 3*(size_t(tg)*256 + lt);'//NL// &
    &'out[at] = acc[at] + sumx; out[at+1] = acc[at+1] + sumy; out[at+2] = acc[at+2] + sumz;'//NL

character(len=*), parameter :: INSERT_HELP = GPU_KERNEL_PLAIN// &
    &'inline float insert_tap(const device float* w3, float j, float t) {'//NL// &
    &'  const float u = t*t;'//NL// &
    &'  const float E = ((((w3[5]*u + w3[4])*u + w3[3])*u + w3[2])*u + w3[1])*u + w3[0];'//NL// &
    &'  const float O = ((((w3[13]*u + w3[12])*u + w3[11])*u + w3[10])*u + w3[9])*u + w3[8];'//NL// &
    &'  return j == 0.0f ? 1.0f - 2.0f*E : E + j*t*O;'//NL// &
    &'}'//NL

! the finished grid wrapped into the period box and summed over the lattice's own operators lat (9, operators):
! out (3, H+1, N, N), rows h = 0 to H (the last the Nyquist mate's), the other two indices from -N/2
character(len=*), parameter :: FOLD_SRC = &
    &'const int H = dims[0], N = dims[1], X = dims[2], NQ = dims[3], BX = dims[4], BY = dims[5], BZ = dims[6], OY = dims[7], OZ = dims[8];'//NL// &
    &'const int i = int(thread_position_in_grid.x);'//NL// &
    &'const int h = i % (H + 1), k = (i / (H + 1)) % N - N/2, m = i / ((H + 1)*N) - N/2;'//NL// &
    &'if (m >= N - N/2) return;'//NL// &
    &'float sx = 0.0f, sy = 0.0f, sz = 0.0f;'//NL// &
    &'{'//NL// &
    &'for (int ix = 0; ix < 2; ++ix) { const int x = h - ix*N; if (x < -X) continue;'//NL// &
    &' for (int iy = -1; iy <= 1; ++iy) { const int y = k + iy*N; if (y > X || y < -X) continue;'//NL// &
    &'  for (int iz = -1; iz <= 1; ++iz) { const int z = m + iz*N; if (z > X || z < -X) continue;'//NL// &
    &'   if (x*x + y*y + z*z > dims[9]) continue;'//NL// &
    &'   for (int q = 0; q < NQ; ++q) {'//NL// &
    &'     const device int* S = lat + 9*q;'//NL// &
    &'     int wx = S[0]*x + S[3]*y + S[6]*z, wy = S[1]*x + S[4]*y + S[7]*z, wz = S[2]*x + S[5]*y + S[8]*z;'//NL// &
    &'     float sg = 1.0f;'//NL// &
    &'     if (wx < 0) { wx = -wx; wy = -wy; wz = -wz; sg = -1.0f; }'//NL// &
    &'     if (wx > X || wy > X || wy < -X || wz > X || wz < -X) continue;'//NL// &
    &'     const int b = look[(wx >> 3) + BX*(((wy + OY) >> 3) + BY*((wz + OZ) >> 2))];'//NL// &
    &'     if (b < 0) continue;'//NL// &
    &'     const int lx = wx & 7, ly = (wy + OY) & 7, lz = (wz + OZ) & 3;'//NL// &
    &'     const device float* P = acc + 3*(size_t(b)*256 + size_t(32*((lx >> 2) + 2*(ly >> 2) + 4*(lz >> 1)) + (lx & 3) + 4*(ly & 3) + 16*(lz & 1)));'//NL// &
    &'     sx += P[0]; sy += sg*P[1]; sz += P[2];'//NL// &
    &'   } } } }'//NL// &
    &'}'//NL// &
    &'out[3*size_t(i)] = sx; out[3*size_t(i)+1] = sy; out[3*size_t(i)+2] = sz;'//NL

type, extends(rec_insert_device) :: rec_insert_device_mlx
    private
    type(gpu_budget),  pointer     :: budget  => null()
    type(gpu_traffic), pointer     :: traffic => null()
    real(real32),      allocatable :: cosets(:,:,:) ! the operators a plane is inserted with
    integer,           allocatable :: lat(:,:,:)    ! the operators applied to the finished grid
    type(mlx_array)                :: grid, mbl, mlook, mw3, mlut, mlat
    type(mlx_custom_kernel)        :: kinsert
    integer                        :: r = 0, sqlp = 0, n = 0, nb = 0, ncos = 0, nlat = 0, x = 0, oy = 0, oz = 0
    integer                        :: nbx = 0, nby = 0, nbz = 0, npending = 0
    integer                        :: previous_device = -1
    logical                        :: exists = .false., opened = .false.
  contains
    procedure          :: new
    procedure          :: open
    procedure          :: add
    procedure          :: add_held
    procedure          :: fetch
    procedure          :: describe
    procedure          :: kill
    procedure, private :: add_array
    procedure, private :: drop
end type rec_insert_device_mlx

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
        class(rec_insert_device_mlx),   intent(inout) :: self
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

    subroutine open( self, setup, status, message )
        class(rec_insert_device_mlx),  intent(inout) :: self
        type(rec_insert_setup),        intent(in)    :: setup
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_custom_kernel_spec) :: s
        integer,      allocatable :: bl(:,:), look(:,:,:)
        real(real32), allocatable :: zero(:,:,:)
        real(real32) :: w3(16)
        real(real64) :: d
        integer      :: i, x, y, z, nb, r, st
        status  = 0
        message = ''
        if( .not. self%exists )then
            status  = 1
            message = 'the device was not made'
            return
        endif
        call self%drop
        r = setup%r
        if( r < 1 .or. setup%boxpd /= 4 * r .or. size(setup%lut,1) /= 4 .or. size(setup%lut,2) /= 2*r + 1 .or.&
            &size(setup%lut,3) /= r + 1 .or. size(setup%symmats,1) /= 3 .or. size(setup%symmats,2) /= 3 )then
            status  = 1
            message = 'the insertion takes planes of radius r on a lattice of four times r with their table'
            return
        endif
        call split_group(setup%symmats, self%cosets, self%lat, st)
        if( st /= 0 )then
            status  = 1
            message = 'the point group''s operators do not divide into cosets of those on the lattice'
            return
        endif
        self%r    = r
        self%sqlp = setup%sqlp
        self%n    = setup%boxpd
        self%x    = 2*r + 3
        self%oy   = (2*r + 8) / 8 * 8
        self%oz   = (2*r + 4) / 4 * 4
        self%nbx  = self%x / 8 + 1
        self%nby  = (self%oy + self%x) / 8 + 1
        self%nbz  = (self%oz + self%x) / 4 + 1
        self%ncos = size(self%cosets,3)
        self%nlat = size(self%lat,3)
        ! the blocks that reach into the sphere of the planes' samples and their windows
        allocate(look(0:self%nbx-1,0:self%nby-1,0:self%nbz-1), source=-1)
        do i = 1, 2
            nb = 0
            do z = -self%oz, 2*r + 3, 4
                do y = -self%oy, 2*r + 3, 8
                    do x = 0, 2*r + 3, 8
                        d = real(nearest(x, x+7), real64)**2 + real(nearest(y, y+7), real64)**2 + real(nearest(z, z+3), real64)**2
                        if( d > (2.d0 * r + 2.7d0)**2 ) cycle
                        nb = nb + 1
                        if( i == 1 ) cycle
                        bl(:,nb) = [x, y, z, 0]
                        look(x/8,(y + self%oy)/8,(z + self%oz)/4) = nb - 1
                    enddo
                enddo
            enddo
            if( i == 1 ) allocate(bl(4,max(2,nb)), source=0)
        enddo
        self%nb = nb
        if( 12_int64 * 256_int64 * int(nb, int64) * 3_int64 > self%budget%work_bytes() )then
            status  = 1
            message = 'the lattice does not fit the device''s work share'
            return
        endif
        call window_fit(w3)
        allocate(zero(3,256,nb), source=0._real32)
        self%grid  = mlx_from(zero)
        self%mbl   = mlx_from(bl)
        self%mlook = mlx_from(look)
        self%mw3   = mlx_from(w3)
        self%mlut  = mlx_from(setup%lut)
        self%mlat  = mlx_from(reshape(self%lat, [9, self%nlat]))
        call self%traffic%called(6)
        self%npending = 0
        self%opened   = .true.
        s = mlx_custom_kernel_spec()
        s%name          = 'simple_rec_insert'
        s%source        = INSERT_SRC
        s%cuda_source   = INSERT_SRC
        s%header        = INSERT_HELP
        s%input_names   = [character(len=4) :: 'acc', 'bl', 'r1', 'r2', 'rn', 'i2', 'pv', 'w3', 'dims']
        s%output_names  = [character(len=3) :: 'out']
        s%grid          = [self%nb*256, 1, 1]
        s%threadgroup   = [256, 1, 1]
        s%output_shapes = [3, 256, self%nb]
        s%output_ranks  = [3]
        s%output_dtypes = [MLX_DTYPES%float32]
        call self%kinsert%new(s, status=st)
        if( failed(st, 'the insertion''s kernel', status, message) ) return
        call self%traffic%called(1)

    contains

        pure integer function nearest( a, b )
            integer, intent(in) :: a, b
            nearest = 0
            if( a > 0 ) nearest = a
            if( b < 0 ) nearest = -b
        end function nearest

    end subroutine open

    subroutine add( self, nplanes, y, np, ps, rots, status, message )
        class(rec_insert_device_mlx),  intent(inout) :: self
        integer,                       intent(in)    :: nplanes, np
        complex,                       intent(in)    :: y(:,:,:)
        real,                          intent(in)    :: ps(:,:), rots(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        real(real32), allocatable :: yr(:,:,:,:)
        type(mlx_array) :: my
        integer         :: ib, k
        status  = 0
        message = ''
        if( np < 1 ) return
        if( .not. self%opened .or. size(y,1) /= self%r + 1 .or. size(y,2) /= 2*self%r + 1 .or. size(y,3) < nplanes )then
            status  = 1
            message = 'the planes do not have the open accumulation''s shape'
            return
        endif
        allocate(yr(2,self%r+1,2*self%r+1,max(1,nplanes)))
        !$omp parallel do default(shared) private(ib,k) schedule(static)
        do ib = 1, nplanes
            do k = 1, 2*self%r + 1
                yr(1,:,k,ib) = real(y(:,k,ib))
                yr(2,:,k,ib) = aimag(y(:,k,ib))
            enddo
        enddo
        !$omp end parallel do
        my = mlx_from(yr)
        call self%traffic%called(1)
        call self%traffic%add_sent(GPU_SENT_PLANES, 8_int64 * int(self%r + 1, int64) * int(2*self%r + 1, int64) * int(nplanes, int64))
        call self%add_array(my, 0, np, ps, rots, status, message)
        call my%kill()
    end subroutine add

    subroutine add_held( self, obs, box, np, ps, rots, status, message )
        class(rec_insert_device_mlx),  intent(inout) :: self
        class(gpu_array),              intent(in)    :: obs
        integer,                       intent(in)    :: box, np
        real,                          intent(in)    :: ps(:,:), rots(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_array) :: my
        logical         :: ok
        status  = 0
        message = ''
        if( np < 1 ) return
        call held_array(obs, my, ok)
        if( .not. ok .or. .not. self%opened .or. box /= 2 * self%r )then
            status  = 1
            message = 'the holder is not a batch of observations of the open accumulation''s box'
            return
        endif
        call self%add_array(my, box, np, ps, rots, status, message)
        call my%kill()
    end subroutine add_held

    ! poses of planes on the device: box 0 for add's layout, else the transforms of images centred in the box
    subroutine add_array( self, my, box, np, ps, rots, status, message )
        class(rec_insert_device_mlx),  intent(inout) :: self
        type(mlx_array),               intent(in)    :: my
        integer,                       intent(in)    :: box, np
        real,                          intent(in)    :: ps(:,:), rots(:,:,:)
        integer,                       intent(inout) :: status
        character(len=:), allocatable, intent(inout) :: message
        type(mlx_custom_kernel)      :: kplanes
        type(mlx_custom_kernel_spec) :: s
        type(mlx_array), allocatable :: a(:), b(:)
        type(mlx_array) :: mps, mr1, mr2, mrn, mi2, dp, di
        real(real32), allocatable :: r1(:,:), r2(:,:), rn(:,:), i2(:,:), pb(:,:)
        real(real32) :: m(3,3), n1(3)
        integer      :: i0, n, st, ic, ip, g, nc
        if( size(ps,1) /= NPS .or. size(ps,2) < np .or. size(rots,3) < np )then
            status  = 1
            message = 'the poses do not have their numbers'
            return
        endif
        ! every chunk is cut to the same count of poses, the last one's rest without weight
        n  = min(NCHUNK, max(2, np))
        nc = n * self%ncos
        s = mlx_custom_kernel_spec()
        s%name               = 'simple_rec_planes'
        s%source             = PLANES_SRC
        s%cuda_source        = PLANES_SRC
        s%header             = GPU_KERNEL_PLAIN
        s%input_names        = [character(len=4) :: 'y', 'lut', 'ps', 'dims']
        s%output_names       = [character(len=3) :: 'out']
        s%grid               = [256 * ((n*(2*self%r+1)*(self%r+1) + 255) / 256), 1, 1]
        s%threadgroup        = [256, 1, 1]
        s%output_shapes      = [3, 2*self%r+1, self%r+1, n]
        s%output_ranks       = [4]
        s%output_dtypes      = [MLX_DTYPES%float32]
        s%template_int_names = [character(len=3) :: 'NPS']
        s%template_ints      = [NPS]
        call kplanes%new(s, status=st)
        if( failed(st, 'the planes'' kernel', status, message) ) return
        allocate(r1(4,nc), r2(4,nc), rn(4,nc), i2(4,nc), pb(NPS,n))
        do i0 = 0, np - 1, n
            r1 = 0.
            r2 = 0.
            rn = 0.
            i2 = 0.
            pb = 0.
            ic = 0
            do ip = i0 + 1, min(np, i0 + n)
                pb(:,ip-i0) = ps(:,ip)
                do g = 1, self%ncos
                    m  = matmul(rots(:,:,ip), self%cosets(:,:,g))
                    ic = ic + 1
                    r1(1:3,ic) = m(1,:)
                    r2(1:3,ic) = m(2,:)
                    n1 = [m(1,2)*m(2,3) - m(1,3)*m(2,2), m(1,3)*m(2,1) - m(1,1)*m(2,3), m(1,1)*m(2,2) - m(1,2)*m(2,1)]
                    rn(1:3,ic) = n1
                    rn(4,ic)   = 1.501 * sum(abs(n1))
                    r1(4,ic)   = 0.751 * sum(abs(m(1,:)))
                    i2(1:3,ic) = 0.5 / sign(max(abs(m(2,:)), 1.e-7), m(2,:))
                enddo
            enddo
            mps = mlx_from(pb)
            mr1 = mlx_from(r1)
            mr2 = mlx_from(r2)
            mrn = mlx_from(rn)
            mi2 = mlx_from(i2)
            dp  = mlx_from([self%r, self%sqlp, box, min(n, np - i0), n, 0, 0, 0])
            di  = mlx_from([ic, self%r, self%ncos, self%sqlp, 0, 0, 0, 0])
            call self%traffic%add_sent(GPU_SENT_POSES, int(min(n, np - i0), int64) * 4_int64 * int(NPS + 16 * self%ncos, int64))
            call kplanes%apply([my, self%mlut, mps, dp], b, st)
            if( failed(st, 'the planes'' values', status, message) ) return
            call self%kinsert%apply([self%grid, self%mbl, mr1, mr2, mrn, mi2, b(1), self%mw3, di], a, st)
            if( failed(st, 'the insertion', status, message) ) return
            call self%grid%kill()
            self%grid = a(1)
            call a(1)%kill()
            call b(1)%kill()
            call mr1%kill()
            call mr2%kill()
            call mrn%kill()
            call mi2%kill()
            call mps%kill()
            call dp%kill()
            call di%kill()
            call mlx_async_eval(self%grid, status=st)
            if( failed(st, 'the insertion''s evaluation', status, message) ) return
            call self%traffic%called(10)
            ! a chunk's planes stay on the device until it is done: no more than a few wait
            self%npending = self%npending + 1
            if( self%npending >= NFLIGHT )then
                call mlx_eval([self%grid], status=st)
                if( failed(st, 'the insertion''s evaluation', status, message) ) return
                call self%traffic%called(1)
                self%npending = 0
            endif
        enddo
        call kplanes%kill()
    end subroutine add_array

    subroutine fetch( self, half, status, message )
        class(rec_insert_device_mlx),  intent(inout) :: self
        real,                          intent(out)   :: half(:,:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_custom_kernel)      :: kfold
        type(mlx_custom_kernel_spec) :: s
        type(mlx_array), allocatable :: a(:)
        type(mlx_array) :: d
        integer         :: st, n
        status  = 0
        message = ''
        n = self%n
        if( .not. self%opened .or. size(half,1) /= 3 .or. size(half,2) /= n/2 + 1 .or. size(half,3) /= n .or. size(half,4) /= n )then
            status  = 1
            message = 'no accumulation is open, or the half lattice has another shape'
            return
        endif
        d = mlx_from([n/2, n, self%x, self%nlat, self%nbx, self%nby, self%nbz, self%oy, self%oz, int((2.d0 * self%r + 2.7d0)**2)])
        s = mlx_custom_kernel_spec()
        s%name          = 'simple_rec_fold'
        s%source        = FOLD_SRC
        s%cuda_source   = FOLD_SRC
        s%header        = GPU_KERNEL_PLAIN
        s%input_names   = [character(len=4) :: 'acc', 'look', 'lat', 'dims']
        s%output_names  = [character(len=3) :: 'out']
        s%grid          = [256 * (((n/2 + 1) * n * n + 255) / 256), 1, 1]
        s%threadgroup   = [256, 1, 1]
        s%output_shapes = [3, n/2 + 1, n, n]
        s%output_ranks  = [4]
        s%output_dtypes = [MLX_DTYPES%float32]
        call kfold%new(s, status=st)
        if( failed(st, 'the fold''s kernel', status, message) ) return
        call kfold%apply([self%grid, self%mlook, self%mlat, d], a, st)
        if( failed(st, 'the fold', status, message) ) return
        call mlx_to(half, a(1), status=st)
        if( failed(st, 'the half lattice''s fetch', status, message) ) return
        call self%traffic%called(4)
        call self%traffic%add_fetched(GPU_FETCHED_ACCUMS, 12_int64 * int(n/2 + 1, int64) * int(n, int64)**2)
        call self%traffic%note_memory(mlx_peak_memory(), mlx_active_memory(), cache=mlx_cache_memory())
        call a(1)%kill()
        call d%kill()
        call kfold%kill()
        call self%drop
    end subroutine fetch

    function describe( self ) result( line )
        class(rec_insert_device_mlx), intent(in) :: self
        character(len=:), allocatable :: line
        character(len=160) :: buf
        write(buf,'(a,i0,a,i0,a,i0,a,i0,a)') 'MLX insertion device, planes of radius ', self%r, ', ', self%nb, ' blocks, ', self%ncos,&
            &' coset(s), ', self%nlat, ' lattice operator(s)'
        line = trim(buf)
    end function describe

    ! releases the open accumulation
    subroutine drop( self )
        class(rec_insert_device_mlx), intent(inout) :: self
        if( .not. self%opened ) return
        call self%grid%kill()
        call self%mbl%kill()
        call self%mlook%kill()
        call self%mw3%kill()
        call self%mlut%kill()
        call self%mlat%kill()
        call self%kinsert%kill()
        if( allocated(self%cosets) ) deallocate(self%cosets)
        if( allocated(self%lat)    ) deallocate(self%lat)
        self%opened = .false.
    end subroutine drop

    subroutine kill( self )
        class(rec_insert_device_mlx), intent(inout) :: self
        integer :: st
        call self%drop
        if( self%previous_device >= 0 ) call mlx_set_default_device(self%previous_device, status=st)
        self%previous_device = -1
        self%budget  => null()
        self%traffic => null()
        self%exists  = .false.
    end subroutine kill

    ! the group's operators that permute the axes and their signs, and one operator a coset of the others
    subroutine split_group( syms, cosets, lat, status )
        real,                      intent(in)  :: syms(:,:,:)
        real(real32), allocatable, intent(out) :: cosets(:,:,:)
        integer,      allocatable, intent(out) :: lat(:,:,:)
        integer,                   intent(out) :: status
        logical, allocatable :: taken(:), on_lattice(:)
        real(real32) :: m(3,3)
        integer      :: g, i, j, n, nc, nl
        status = 0
        n = size(syms,3)
        allocate(taken(n), on_lattice(n), source=.false.)
        do g = 1, n
            on_lattice(g) = all(abs(syms(:,:,g) - anint(syms(:,:,g))) < OP_TOL)
        enddo
        nl = count(on_lattice)
        allocate(lat(3,3,max(1,nl)), cosets(3,3,n))
        i = 0
        do g = 1, n
            if( .not. on_lattice(g) ) cycle
            i = i + 1
            lat(:,:,i) = nint(syms(:,:,g))
        enddo
        nc = 0
        do g = 1, n
            if( taken(g) ) cycle
            nc = nc + 1
            cosets(:,:,nc) = syms(:,:,g)
            do i = 1, nl
                m = matmul(syms(:,:,g), real(lat(:,:,i)))
                do j = 1, n
                    if( all(abs(syms(:,:,j) - m) < 10. * OP_TOL) ) taken(j) = .true.
                enddo
            enddo
        enddo
        cosets = cosets(:,:,1:nc)
        if( nl < 1 .or. nc * nl /= n ) status = 1
    end subroutine split_group

    ! the window as the host evaluates it (three taps, oversampling 2)
    pure real(real64) function apod( x )
        real(real64), intent(in) :: x
        real(real64), parameter :: c(0:14) = [1.0000000d0, 1.0517297d1, 2.7653385d1, 3.2315430d1, 2.1241936d1, 8.9363103d0,&
            &2.6107175d0, 5.6036106d-1, 9.2085685d-2, 1.1956698d-2, 1.2575214d-3, 1.0930353d-4, 7.9831782d-6, 4.9681336d-7, 2.6658846d-8]
        real(real64) :: u
        integer      :: i
        apod = 0.d0
        if( abs(x) > 1.5d0 ) return
        u    = max(0.d0, 1.d0 - (x/1.5d0)**2)
        apod = c(14)
        do i = 13, 0, -1
            apod = apod*u + c(i)
        enddo
        apod = apod/3.d0
    end function apod

    pure real(real64) function w1( t )
        real(real64), intent(in) :: t
        w1 = apod(1.d0 - t)/(apod(1.d0 - t) + apod(-t) + apod(-1.d0 - t))
    end function w1

    ! the outer tap's normalised weight at offset t of the sample from its lattice point, E(t^2) + t O(t^2): six
    ! numbers of E from the first place, six of O from the ninth
    subroutine window_fit( w3 )
        real(real32), intent(out) :: w3(16)
        real(real64) :: a(6,6), b(6,2), t, u, e
        integer      :: i, j, k
        do i = 1, 6
            u = 0.125d0*(1.d0 + cos(acos(-1.d0)*(2*i - 1)/12.d0))
            t = sqrt(u)
            do j = 1, 6
                a(i,j) = u**(j-1)
            enddo
            b(i,1) = 0.5d0*(w1(t) + w1(-t))
            b(i,2) = (w1(t) - w1(-t))/(2.d0*t)
        enddo
        do k = 1, 6
            do i = k + 1, 6
                e      = a(i,k)/a(k,k)
                a(i,:) = a(i,:) - e*a(k,:)
                b(i,:) = b(i,:) - e*b(k,:)
            enddo
        enddo
        do k = 6, 1, -1
            do i = 1, 2
                b(k,i) = (b(k,i) - dot_product(a(k,k+1:), b(k+1:,i)))/a(k,k)
            enddo
        enddo
        w3       = 0.
        w3(1:6)  = real(b(:,1), real32)
        w3(9:14) = real(b(:,2), real32)
    end subroutine window_fit

end module simple_rec_insert_device_mlx
