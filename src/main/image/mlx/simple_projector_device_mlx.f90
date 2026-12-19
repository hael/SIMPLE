!@descr: the batch projector's device on the GPU through mlx-fortran: one kernel interpolates a tile of directions from an uploaded volume
! Made by the projector's factory and held behind the port. It knows arrays, never the projector or the polar
! calculator. One thread calls it, outside every parallel region. The kernel is the host loop's arithmetic in
! float32, a thread a sample: the rotated coordinate, three window weights an axis divided by their sum, 27 terms
! with the last axis outermost. One text is the Metal and the CUDA source, after the shared kernel text.
module simple_projector_device_mlx
use, intrinsic :: iso_c_binding,   only: c_loc, c_f_pointer
use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
use omp_lib,                       only: omp_get_wtime
use mlxf,                          only: mlx_array, mlx_custom_kernel, mlx_custom_kernel_spec, mlx_from, mlx_to, mlx_eval, &
    &mlx_set_default_device, mlx_default_device, mlx_active_memory, mlx_peak_memory, mlx_reset_peak_memory, mlx_clear_cache, &
    &mlx_synchronize, mlx_last_error, MLX_DEVICES, MLX_DTYPES
use simple_defs,                   only: KBWINSZ, KBALPHA, OSMPL_PAD_FAC
use simple_projector_device,       only: projector_device
use simple_gpu_traffic,            only: gpu_traffic, GPU_SENT_VOLUMES, GPU_FETCHED_BANKS, GPU_START_DEVICE
use simple_gpu_kernel_text,        only: GPU_KERNEL_PLAIN
implicit none

public :: projector_device_mlx
private

integer,          parameter :: THREADGROUP = 64
integer,          parameter :: NCOEF       = 15               ! the terms of the window's polynomial
integer,          parameter :: IWINSZ      = 1                ! the window reaches this many samples either side of the nearest one
integer(int64),   parameter :: INDEX_MAX   = 4294967295_int64 ! the kernel indexes with 32 unsigned bits
real(real32),     parameter :: TRIAL_TOL   = 1.e-4_real32
character(len=1), parameter :: NL          = achar(10)
! the window's polynomial in u = 1 - (2x/W)**2, the host's literals of the default window
real(real32),     parameter :: WINDOW_COEFFS(0:NCOEF-1) = [&
    &1.0000000_real32, 1.0517297e1_real32, 2.7653385e1_real32, 3.2315430e1_real32, 2.1241936e1_real32,&
    &8.9363103_real32, 2.6107175_real32, 5.6036106e-1_real32, 9.2085685e-2_real32, 1.1956698e-2_real32,&
    &1.2575214e-3_real32, 1.0930353e-4_real32, 7.9831782e-6_real32, 4.9681336e-7_real32, 2.6658846e-8_real32]
! Before the kernel: the shared plain form, and Metal's and CUDA's spellings of rounding with halves away from zero
! (the host's nint), the absolute value and the larger of two
character(len=*), parameter :: PROJECTOR_HEADER = GPU_KERNEL_PLAIN// &
    &'#ifdef __METAL_VERSION__'//NL// &
    &'#define RNDF(x) metal::round(x)'//NL// &
    &'#define ABSF(x) metal::fabs(x)'//NL// &
    &'#define MAXF(x, y) metal::max(x, y)'//NL// &
    &'#else'//NL// &
    &'#define RNDF(x) roundf(x)'//NL// &
    &'#define ABSF(x) fabsf(x)'//NL// &
    &'#define MAXF(x, y) fmaxf(x, y)'//NL// &
    &'#endif'//NL
! the sample's point p and direction d of a thread
character(len=*), parameter :: THREAD_PLACE = &
    &'uint p = thread_position_in_grid.x;'//NL// &
    &'uint d = thread_position_in_grid.y;'//NL
! The buffers in MLX's order: cube [n3, n2, n1, 2] the volume's real and imaginary parts, hk [nk, pftsz, 2] the
! padded coordinates, rot [tn, 3, 2] the directions' rotation rows, off the volume's index of coordinate zero an
! axis, coef the polynomial then 2/W and 1/W, par the window's half-width and the scale; bank is [tn, nk, pftsz, 2]
character(len=*), parameter :: KERNEL_BODY = &
    &'uint npts = hk_shape[0] * hk_shape[1];'//NL// &
    &'if (p >= npts || d >= rot_shape[0]) return;'//NL// &
    &'float px = hk[2 * p];'//NL// &
    &'float py = hk[2 * p + 1];'//NL// &
    &'float twoow = coef[15];'//NL// &
    &'float oneow = coef[16];'//NL// &
    &'float whalf = par[0];'//NL// &
    &'int i0[3];'//NL// &
    &'float w[3][3];'//NL// &
    &'for (int a = 0; a < 3; ++a) {'//NL// &
    &'  float loc = px * rot[6 * d + 2 * a] + py * rot[6 * d + 2 * a + 1];'//NL// &
    &'  i0[a] = int(RNDF(loc)) - 1;'//NL// &
    &'  float base = float(i0[a]) - loc;'//NL// &
    &'  float s = 0.0f;'//NL// &
    &'  for (int i = 0; i < 3; ++i) {'//NL// &
    &'    float x = base + float(i);'//NL// &
    &'    float r = 0.0f;'//NL// &
    &'    if (!(ABSF(x) > whalf)) {'//NL// &
    &'      float q = twoow * x;'//NL// &
    &'      float u = MAXF(0.0f, 1.0f - q * q);'//NL// &
    &'      float pp = coef[14];'//NL// &
    &'      for (int c = 13; c >= 0; --c) pp = pp * u + coef[c];'//NL// &
    &'      r = oneow * pp;'//NL// &
    &'    }'//NL// &
    &'    w[a][i] = r;'//NL// &
    &'    s += r;'//NL// &
    &'  }'//NL// &
    &'  for (int i = 0; i < 3; ++i) w[a][i] = w[a][i] / s;'//NL// &
    &'}'//NL// &
    &'uint n1 = cube_shape[2];'//NL// &
    &'uint n2 = cube_shape[1];'//NL// &
    &'float fr = 0.0f;'//NL// &
    &'float fi = 0.0f;'//NL// &
    &'for (int l = 0; l < 3; ++l) {'//NL// &
    &'  for (int j = 0; j < 3; ++j) {'//NL// &
    &'    for (int i = 0; i < 3; ++i) {'//NL// &
    &'      float ww = w[0][i] * w[1][j] * w[2][l];'//NL// &
    &'      uint pos = uint(i0[0] + i + off[0]) + n1 * (uint(i0[1] + j + off[1]) + n2 * uint(i0[2] + l + off[2]));'//NL// &
    &'      fr += ww * cube[2 * pos];'//NL// &
    &'      fi += ww * cube[2 * pos + 1];'//NL// &
    &'    }'//NL// &
    &'  }'//NL// &
    &'}'//NL// &
    &'uint o = 2 * (p + npts * d);'//NL// &
    &'bank[o] = fr * par[1];'//NL// &
    &'bank[o + 1] = fi * par[1];'//NL

type, extends(projector_device) :: projector_device_mlx
    private
    type(mlx_custom_kernel)        :: kernels(2)                  ! the kernel of a full tile and of a model's last, shorter one
    integer                        :: kernel_shapes(3,2) = 0      ! the rotations, shells and directions each was made for
    type(mlx_array)                :: coef                        ! the window's polynomial, 2/W and 1/W
    type(mlx_array)                :: par                         ! the window's half-width and the scale of a sample
    type(gpu_traffic), pointer     :: traffic => null()           ! the owner's: what crosses is counted there
    real(real32),      allocatable :: tile(:,:,:,:)               ! a fetched tile's real and imaginary parts
    integer(int64)                 :: tile_bytes      = 0_int64   ! the bytes a tile's bank may take on the device
    integer(int64)                 :: largest         = -1_int64  ! the largest buffer the device allocates; negative unknown
    integer(int64)                 :: nbanks          = 0_int64
    integer(int64)                 :: sent            = 0_int64
    integer(int64)                 :: fetched         = 0_int64
    real(real64)                   :: seconds(4)      = 0._real64 ! the uploads, the kernels, the fetches, the host's copies
    integer                        :: previous_device = -1        ! MLX's default device before this one took the GPU
    logical                        :: exists          = .false.
  contains
    procedure :: new
    procedure :: project
    procedure :: describe
    procedure :: kill
    procedure, private :: kernel_for
end type projector_device_mlx

contains

    ! Takes the GPU as MLX's default device, uploads the window's constants and proves the kernel on a trial of
    ! one sample; status 0, or why not: a window without a device form, or the library's message
    subroutine new( self, winsz, alpha, tile_bytes, largest_buffer, traffic, status, message )
        class(projector_device_mlx),    intent(inout) :: self
        real,                           intent(in)    :: winsz, alpha
        integer(int64),                 intent(in)    :: tile_bytes, largest_buffer
        type(gpu_traffic), target,      intent(inout) :: traffic
        integer,                        intent(out)   :: status
        character(len=:),  allocatable, intent(out)   :: message
        real(real32) :: coef(0:NCOEF+1), w
        real(real64) :: t0
        call self%kill
        t0      = omp_get_wtime()
        status  = 1
        message = ''
        if( .not. default_window(winsz, alpha) )then
            message = 'the interpolation window has no device form'
            return
        endif
        if( tile_bytes < 1_int64 )then
            message = 'a tile of the projector''s device needs a positive size'
            return
        endif
        self%traffic         => traffic
        self%tile_bytes      = tile_bytes
        self%largest         = largest_buffer
        self%previous_device = mlx_default_device()
        call mlx_set_default_device(MLX_DEVICES%gpu, status=status)
        call traffic%called(2)
        if( status /= 0 )then
            message = 'the GPU cannot be selected: '//mlx_last_error()
            self%previous_device = -1
            call self%kill
            return
        endif
        call mlx_reset_peak_memory()
        w                 = 2._real32 * KBWINSZ
        coef(0:NCOEF-1)   = WINDOW_COEFFS
        coef(NCOEF)       = 2._real32 / w
        coef(NCOEF+1)     = 1._real32 / w
        self%coef         = mlx_from(coef)
        self%par          = mlx_from([KBWINSZ, real(OSMPL_PAD_FAC**3, real32)])
        call traffic%called(3)
        self%exists       = .true.
        call trial(self, status, message)
        if( status /= 0 )then
            call self%kill
            return
        endif
        ! the trial is not a bank of the owner's
        self%nbanks  = 0_int64
        self%sent    = 0_int64
        self%fetched = 0_int64
        self%seconds = 0._real64
        call traffic%add_startup(GPU_START_DEVICE, omp_get_wtime() - t0)
    end subroutine new

    ! whether the window is the one the kernel's polynomial was fitted to
    pure logical function default_window( winsz, alpha )
        real, intent(in) :: winsz, alpha
        default_window = abs(winsz - KBWINSZ) <= 1.e-6 .and. abs(alpha - KBALPHA) <= 1.e-6
    end function default_window

    ! One sample of a constant volume through project: the kernel's source is compiled at its first evaluation, so
    ! a back end that refuses it says so here; the weights sum to one, so the sample is the constant times the scale
    subroutine trial( self, status, message )
        class(projector_device_mlx),   intent(inout) :: self
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        complex(real32), parameter :: VALUE = (1._real32, -0.5_real32)
        complex(real32), target    :: cube(-2:2,-2:2,-2:2)
        complex(real32) :: refs(1,1,1), expected
        real(real32)    :: hk(2,1,1), rot(2,3,1)
        cube     = VALUE
        hk(:,1,1) = [0.3_real32, -0.2_real32]
        rot      = 0._real32
        rot(1,1,1) = 1._real32
        rot(2,2,1) = 1._real32
        refs     = cmplx(0._real32, 0._real32, kind=real32)
        expected = VALUE * real(OSMPL_PAD_FAC**3, real32)
        call self%project([-2,-2,-2], [2,2,2], cube, KBWINSZ, KBALPHA, 1, 1, hk, 1, rot, refs, status, message)
        if( status /= 0 )then
            message = 'the projector''s kernel does not compile or run: '//message
        else if( .not. abs(refs(1,1,1) - expected) <= TRIAL_TOL )then
            status  = 1
            message = 'the projector''s kernel gives a wrong sample on its trial'
        endif
    end subroutine trial

    subroutine project( self, lb, ub, cmat_exp, winsz, alpha, pftsz, nk, hkcoords, nproj, rotmats, refs, status, message )
        class(projector_device_mlx),   intent(inout) :: self
        integer,                       intent(in)    :: lb(3), ub(3), pftsz, nk, nproj
        complex,          target,      intent(in)    :: cmat_exp(lb(1):ub(1),lb(2):ub(2),lb(3):ub(3))
        real,                          intent(in)    :: winsz, alpha, hkcoords(2,pftsz,nk), rotmats(2,3,nproj)
        complex,                       intent(inout) :: refs(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        real(real32),    pointer, contiguous :: parts(:,:,:,:)
        type(mlx_array), allocatable         :: outs(:)
        type(mlx_array) :: cube, hk, off, rot
        integer(int64)  :: nvox, npts, vol_bytes
        real(real64)    :: t0, t1
        integer         :: dims(3), reach, tn_full, tn, d0, slot, i, k, d
        status  = 1
        message = ''
        if( .not. self%exists )then
            message = 'the device was not made'
            return
        endif
        if( .not. default_window(winsz, alpha) )then
            message = 'the interpolation window has no device form'
            return
        endif
        if( pftsz < 1 .or. nk < 1 .or. nproj < 1 )then
            message = 'a bank needs at least one rotation, shell and direction'
            return
        endif
        if( size(refs,1) /= pftsz .or. size(refs,2) /= nk .or. size(refs,3) < nproj )then
            message = 'the bank does not hold the sections asked for'
            return
        endif
        ! every tap of every sample lies in the volume: a rotation does not lengthen a coordinate
        reach = ceiling(sqrt(maxval(hkcoords(1,:,:)**2 + hkcoords(2,:,:)**2))) + IWINSZ
        if( any(lb > -reach) .or. any(ub < reach) )then
            message = 'a direction reaches beyond the expanded volume'
            return
        endif
        dims      = ub - lb + 1
        nvox      = product(int(dims, int64))
        npts      = int(pftsz, int64) * int(nk, int64)
        vol_bytes = 8_int64 * nvox
        if( self%largest >= 0_int64 .and. vol_bytes > self%largest )then
            message = 'the expanded volume is larger than the device''s largest buffer'
            return
        endif
        tn_full = int(min(int(nproj, int64), max(1_int64, self%tile_bytes / (8_int64 * npts))))
        if( 2_int64 * nvox > INDEX_MAX .or. 2_int64 * npts * int(tn_full, int64) > INDEX_MAX )then
            message = 'the volume or a tile does not fit the kernel''s 32-bit index'
            return
        endif
        ! the upload: the volume as its real and imaginary parts, the coordinates, the index of coordinate zero
        t0 = omp_get_wtime()
        call c_f_pointer(c_loc(cmat_exp), parts, [2, dims(1), dims(2), dims(3)])
        cube = mlx_from(parts)
        hk   = mlx_from(hkcoords)
        off  = mlx_from(int(-lb, int32))
        call mlx_eval([cube, hk, off], status=status)
        call self%traffic%called(4)
        if( status /= 0 )then
            message = 'the upload of the expanded volume failed: '//mlx_last_error()
            call release
            return
        endif
        self%seconds(1) = self%seconds(1) + (omp_get_wtime() - t0)
        self%sent       = self%sent + vol_bytes + 8_int64 * npts + 12_int64
        call self%traffic%add_sent(GPU_SENT_VOLUMES, vol_bytes + 8_int64 * npts + 12_int64)
        if( allocated(self%tile) )then
            if( any(shape(self%tile) /= [2, pftsz, nk, tn_full]) ) deallocate(self%tile)
        endif
        if( .not. allocated(self%tile) ) allocate(self%tile(2,pftsz,nk,tn_full))
        do d0 = 1, nproj, tn_full
            tn = min(tn_full, nproj - d0 + 1)
            t0 = omp_get_wtime()
            call self%kernel_for(pftsz, nk, tn, slot, status)
            if( status == 0 )then
                rot = mlx_from(rotmats(:,:,d0:d0+tn-1))
                call self%kernels(slot)%apply([cube, hk, rot, off, self%coef, self%par], outs, status)
            endif
            if( status == 0 ) call mlx_eval(outs(1), status=status)
            call self%traffic%called(4)
            t1 = omp_get_wtime()
            if( status == 0 ) call mlx_to(self%tile(:,:,:,1:tn), outs(1), status=status)
            call self%traffic%called(1)
            if( status /= 0 )then
                message = 'the projection of a tile of directions failed: '//mlx_last_error()
                call release
                return
            endif
            self%seconds(2) = self%seconds(2) + (t1 - t0)
            t0 = omp_get_wtime()
            self%seconds(3) = self%seconds(3) + (t0 - t1)
            !$omp parallel do collapse(2) default(shared) private(d,k,i) schedule(static) proc_bind(close)
            do d = 1, tn
                do k = 1, nk
                    do i = 1, pftsz
                        refs(i,k,d0+d-1) = cmplx(self%tile(1,i,k,d), self%tile(2,i,k,d), kind=real32)
                    end do
                end do
            end do
            !$omp end parallel do
            self%seconds(4) = self%seconds(4) + (omp_get_wtime() - t0)
            self%sent       = self%sent + 24_int64 * int(tn, int64)
            self%fetched    = self%fetched + 8_int64 * npts * int(tn, int64)
            call self%traffic%add_sent(GPU_SENT_VOLUMES, 24_int64 * int(tn, int64))
            call self%traffic%add_fetched(GPU_FETCHED_BANKS, 8_int64 * npts * int(tn, int64))
            call release_tile
        end do
        self%nbanks = self%nbanks + 1_int64
        call release
        status = 0

    contains

        subroutine release_tile
            integer :: j
            call rot%kill()
            if( allocated(outs) )then
                do j = 1, size(outs)
                    call outs(j)%kill()
                end do
                deallocate(outs)
            endif
        end subroutine release_tile

        subroutine release
            call release_tile
            call cube%kill()
            call hk%kill()
            call off%kill()
        end subroutine release

    end subroutine project

    ! The kernel that writes a tile of tn directions of pftsz rotations by nk shells: the first slot keeps a
    ! model's full tile, the second its last, shorter one; either is made again when the sizes change
    subroutine kernel_for( self, pftsz, nk, tn, slot, status )
        class(projector_device_mlx), intent(inout) :: self
        integer,                     intent(in)    :: pftsz, nk, tn
        integer,                     intent(out)   :: slot, status
        type(mlx_custom_kernel_spec) :: spec
        integer                      :: npts
        status = 0
        do slot = 1, 2
            if( all(self%kernel_shapes(:,slot) == [pftsz, nk, tn]) ) return
        end do
        slot = 1
        if( self%kernel_shapes(1,1) == pftsz .and. self%kernel_shapes(2,1) == nk ) slot = 2
        npts               = pftsz * nk
        spec%name          = 'simple_projector_polar_sections'
        spec%source        = THREAD_PLACE//KERNEL_BODY
        spec%cuda_source   = THREAD_PLACE//KERNEL_BODY
        spec%header        = PROJECTOR_HEADER
        spec%input_names   = [character(len=4) :: 'cube', 'hk', 'rot', 'off', 'coef', 'par']
        spec%output_names  = [character(len=4) :: 'bank']
        spec%grid          = [npts, tn, 1]
        spec%threadgroup   = [min(THREADGROUP, npts), 1, 1]
        spec%output_shapes = [2, pftsz, nk, tn]
        spec%output_ranks  = [4]
        spec%output_dtypes = [MLX_DTYPES%float32]
        self%kernel_shapes(:,slot) = 0
        call self%kernels(slot)%new(spec, status=status)
        call self%traffic%called(1)
        if( status == 0 ) self%kernel_shapes(:,slot) = [pftsz, nk, tn]
    end subroutine kernel_for

    function describe( self ) result( line )
        class(projector_device_mlx), intent(in) :: self
        character(len=:), allocatable :: line
        character(len=256) :: buf
        if( .not. self%exists )then
            line = 'MLX projector device, not made'
            return
        endif
        write(buf,'(I0,A,I0,A,F0.4,A,F0.4,A,I0,A,F0.4,A,F0.4,A)') self%nbanks, ' bank(s), ', self%sent, ' bytes sent in ',&
            &self%seconds(1), ' s, kernels ', self%seconds(2), ' s, ', self%fetched, ' bytes fetched in ', self%seconds(3),&
            &' s, host copies ', self%seconds(4), ' s'
        line = 'MLX projector device, '//trim(buf)
    end function describe

    ! Releases everything the device holds and MLX's cache, and notes MLX's peak and its active memory, which is
    ! then what others hold
    subroutine kill( self )
        class(projector_device_mlx), intent(inout) :: self
        integer :: slot, st
        do slot = 1, 2
            call self%kernels(slot)%kill()
        end do
        self%kernel_shapes = 0
        call self%coef%kill()
        call self%par%kill()
        if( allocated(self%tile) ) deallocate(self%tile)
        if( self%exists )then
            call mlx_synchronize(status=st)
            call mlx_clear_cache()
            call self%traffic%note_memory(mlx_peak_memory(), mlx_active_memory())
            call self%traffic%called(4)
        endif
        if( self%previous_device >= 0 )then
            call mlx_set_default_device(self%previous_device, status=st)
            if( associated(self%traffic) ) call self%traffic%called(1)
        endif
        self%previous_device = -1
        self%traffic    => null()
        self%tile_bytes = 0_int64
        self%largest    = -1_int64
        self%nbanks     = 0_int64
        self%sent       = 0_int64
        self%fetched    = 0_int64
        self%seconds    = 0._real64
        self%exists     = .false.
    end subroutine kill

end module simple_projector_device_mlx
