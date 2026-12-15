!@descr: padded reconstruction transforms and PCG vectors resident on the MLX GPU for one half at a time
module simple_rec_device_mlx
use, intrinsic :: iso_fortran_env, only: int64, real64
use simple_gpu_traffic,            only: gpu_traffic
use simple_rec_device,             only: rec_device, pcg_step_norms
use mlxf,                          only: mlx_array, mlx_from, mlx_to, mlx_eval, mlx_rfftn, mlx_irfftn, mlx_slice, mlx_zeros_like, &
    &mlx_default_device, mlx_set_default_device, mlx_set_cache_limit, mlx_last_error, MLX_DEVICES, MLX_FFT_NORMS, &
    &mlx_reset_peak_memory, mlx_peak_memory, mlx_active_memory, mlx_cache_memory, &
    &mlx_fftshift, mlx_is_live, sum, real, cmplx, reshape, abs, merge
implicit none
private
public :: rec_device_mlx

type, extends(rec_device) :: rec_device_mlx
    private
    type(gpu_traffic), pointer :: traffic         => null()
    integer                    :: previous_device = -1
    integer(int64)             :: previous_cache  = -1_int64
    integer                    :: n, m
    real                       :: lambda
    type(mlx_array)            :: b, x, khat, env, pre, mask, r, p, hp, z
  contains
    procedure :: new
    procedure :: fold_rhs
    procedure :: finalize_kernel
    procedure :: filter
    procedure :: load
    procedure :: set_weights
    procedure :: norms
    procedure :: residual
    procedure :: zero_start
    procedure :: rescale
    procedure :: precondition
    procedure :: first_direction
    procedure :: direction
    procedure :: curvature
    procedure :: advance
    procedure :: finish
    procedure :: kill
    procedure, private :: apply_normal
    procedure, private :: apply_precond
    procedure, private :: clear_vectors
end type

contains

    subroutine new(self, padded, cache, traffic, status, message)
        class(rec_device_mlx),          intent(inout) :: self
        integer,                        intent(in)    :: padded
        integer(int64),                 intent(in)    :: cache
        integer,                        intent(out)   :: status
        character(len=:),  allocatable, intent(out)   :: message
        type(gpu_traffic), target,      intent(inout) :: traffic
        type(mlx_array) :: seed, spectrum, trial
        self%previous_device = mlx_default_device()
        call mlx_set_default_device(MLX_DEVICES%gpu, status=status)
        if( status /= 0 )then
            self%previous_device = -1
            message = 'selecting the GPU: '//mlx_last_error()
            return
        endif
        self%traffic => traffic
        call mlx_reset_peak_memory()
        call mlx_set_cache_limit(cache, previous=self%previous_cache)
        ! Exercise both transforms at the requested size while auto can still take the host route.
        seed     = mlx_from(reshape([1.0], [1,1,1]))
        spectrum = mlx_rfftn(seed, n=[padded,padded,padded])
        trial    = mlx_irfftn(spectrum, n=[padded,padded,padded])
        call mlx_eval(trial, status=status)
        message = ''
        if( status /= 0 ) message = 'padded reconstruction FFT: '//mlx_last_error()
    end subroutine

    subroutine fold_rhs(self, packed, rhs)
        class(rec_device_mlx), intent(inout) :: self
        complex, contiguous,   intent(in)    :: packed(:,:,:)
        real,    contiguous,   intent(out)   :: rhs(:,:,:)
        type(mlx_array) :: spectrum, volume, centered, crop
        integer         :: m, lo(3)
        m        = size(packed,2)
        lo       = (m - shape(rhs)) / 2 + 1
        spectrum = mlx_from(packed)
        volume   = mlx_irfftn(spectrum, n=[m,m,m], norm=MLX_FFT_NORMS%forward)
        centered = mlx_fftshift(volume)
        crop     = mlx_slice(centered, lo, lo + shape(rhs) - 1)
        call mlx_to(rhs, crop)
    end subroutine

    subroutine finalize_kernel(self, kernel, dep, floor)
        class(rec_device_mlx), intent(inout) :: self
        real, contiguous,      intent(inout) :: kernel(:,:,:)
        real,                  intent(in)    :: dep(:), floor
        type(mlx_array) :: d, line, envelope, psf, divided, spectrum, result
        integer         :: m
        m = size(dep)
        d = mlx_from(kernel)
        psf = mlx_irfftn(cmplx(d, mlx_zeros_like(d)), n=[m,m,m])
        ! SIMPLE tabulates its envelope around the central voxel. The MLX inverse starts at the origin.
        line = mlx_from(cshift(dep, m/2))
        envelope = reshape(line,[m,1,1]) * reshape(line,[1,m,1]) * reshape(line,[1,1,m])
        divided = merge(psf / envelope, mlx_zeros_like(psf), abs(envelope) > floor)
        spectrum = mlx_rfftn(divided)
        result = real(spectrum)
        call mlx_to(kernel, result)
    end subroutine

    subroutine load(self, b, x, khat, lambda, ml_prior)
        class(rec_device_mlx),      intent(inout) :: self
        real, contiguous,           intent(in)    :: b(:,:,:), x(:,:,:), khat(:,:,:)
        real,                       intent(in)    :: lambda
        real, optional, contiguous, intent(in)    :: ml_prior(:,:,:)
        call self%clear_vectors()
        self%n = size(b,1)
        self%m = size(khat,2)
        self%lambda = lambda
        self%b = mlx_from(b)
        self%x = mlx_from(x)
        self%khat = mlx_from(khat)
        if( present(ml_prior) ) self%khat = self%khat + mlx_from(ml_prior)
    end subroutine

    subroutine set_weights(self, env, precond, mask)
        class(rec_device_mlx),      intent(inout) :: self
        real, contiguous,           intent(in)    :: env(:,:,:)
        real, optional, contiguous, intent(in)    :: precond(:,:,:), mask(:,:,:)
        if( present(precond) )then
            self%env = mlx_from(env)
            self%pre = mlx_from(precond)
        endif
        if( present(mask) ) self%mask = mlx_from(mask)
    end subroutine

    ! A translation of both the embedding and crop commutes with the Fourier multiplier.
    function convolve(v, diagonal, n, m) result(crop)
        type(mlx_array), intent(in) :: v, diagonal
        integer,         intent(in) :: n, m
        type(mlx_array) :: spectrum, padded, crop
        spectrum = mlx_rfftn(v, n=[m,m,m])
        padded   = mlx_irfftn(spectrum * diagonal, n=[m,m,m])
        crop     = mlx_slice(padded, [1,1,1], [n,n,n])
    end function

    subroutine filter(self, x, diagonal)
        class(rec_device_mlx), intent(inout) :: self
        real, contiguous,      intent(inout) :: x(:,:,:)
        real, contiguous,      intent(in)    :: diagonal(:,:,:)
        type(mlx_array) :: result
        result = convolve(mlx_from(x), mlx_from(diagonal), size(x,1), size(diagonal,2))
        call mlx_to(x, result)
    end subroutine

    function apply_normal(self, v) result(hv)
        class(rec_device_mlx), intent(in) :: self
        type(mlx_array),       intent(in) :: v
        type(mlx_array) :: u, hv
        u = v
        if( mlx_is_live(self%mask) ) u = v * self%mask
        hv = convolve(u, self%khat, self%n, self%m) + self%lambda * u
        if( mlx_is_live(self%mask) ) hv = hv * self%mask
    end function

    subroutine apply_precond(self)
        class(rec_device_mlx), intent(inout) :: self
        if( mlx_is_live(self%pre) )then
            self%z = convolve(self%env * self%r, self%pre, self%n, self%m) * self%env
        else
            self%z = self%r
        endif
        if( mlx_is_live(self%mask) ) self%z = self%z * self%mask
    end subroutine

    ! One float32 sum per x-line. Only those partials cross to the host for the double sum.
    function lines(a,b) result(d)
        type(mlx_array), intent(in) :: a, b
        type(mlx_array) :: d
        d = sum(a*b, dim=1)
    end function

    function total(d) result(value)
        type(mlx_array), intent(in) :: d
        real(real64) :: value
        real, allocatable :: partials(:)
        allocate(partials(d%size()))
        call mlx_to(partials, d)
        value = sum(real(partials, real64))
    end function

    subroutine norms(self, bb, xx)
        class(rec_device_mlx), intent(inout) :: self
        real(real64),          intent(out)   :: bb, xx
        type(mlx_array) :: db, dx
        db = lines(self%b,self%b)
        dx = lines(self%x,self%x)
        call mlx_eval([db,dx])
        bb = total(db)
        xx = total(dx)
    end subroutine

    subroutine residual(self, warm, rr, hh, bh)
        class(rec_device_mlx), intent(inout) :: self
        logical,               intent(in)    :: warm
        real(real64),          intent(out)   :: rr, hh, bh
        type(mlx_array) :: dr, dh, dbh
        if( warm )then
            self%hp = self%apply_normal(self%x)
            self%r  = self%b - self%hp
            dh  = lines(self%hp,self%hp)
            dbh = lines(self%b,self%hp)
            dr  = lines(self%r,self%r)
            call mlx_eval([self%hp,self%r,dh,dbh,dr])
            hh = total(dh)
            bh = total(dbh)
        else
            self%r = self%b
            dr = lines(self%r,self%r)
            hh = 0.0_real64
            bh = 0.0_real64
        endif
        rr = total(dr)
    end subroutine

    subroutine zero_start(self)
        class(rec_device_mlx), intent(inout) :: self
        self%x = mlx_zeros_like(self%b)
        self%r = self%b
    end subroutine

    subroutine rescale(self, scale, rr, xx)
        class(rec_device_mlx), intent(inout) :: self
        real,                  intent(in)    :: scale
        real(real64),          intent(out)   :: rr, xx
        type(mlx_array) :: dr, dx
        self%x  = scale * self%x
        self%hp = scale * self%hp
        self%r  = self%b - self%hp
        dr = lines(self%r,self%r)
        dx = lines(self%x,self%x)
        call mlx_eval([self%x,self%r,dr,dx])
        rr = total(dr)
        xx = total(dx)
    end subroutine

    function precondition(self) result(value)
        class(rec_device_mlx), intent(inout) :: self
        real(real64)    :: value
        type(mlx_array) :: d
        call self%apply_precond()
        d = lines(self%r,self%z)
        call mlx_eval([self%z,d])
        value = total(d)
    end function

    subroutine first_direction(self)
        class(rec_device_mlx), intent(inout) :: self
        self%p = self%z
    end subroutine

    subroutine direction(self, beta)
        class(rec_device_mlx), intent(inout) :: self
        real,                  intent(in)    :: beta
        self%p = self%z + beta * self%p
    end subroutine

    function curvature(self) result(value)
        class(rec_device_mlx), intent(inout) :: self
        real(real64)    :: value
        type(mlx_array) :: d
        self%hp = self%apply_normal(self%p)
        d = lines(self%p,self%hp)
        call mlx_eval([self%p,self%hp,d])
        value = total(d)
    end function

    subroutine advance(self, alpha, replace, need_z, norms)
        class(rec_device_mlx), intent(inout) :: self
        real,                  intent(in)    :: alpha
        logical,               intent(in)    :: replace, need_z
        type(pcg_step_norms),  intent(out)   :: norms
        type(mlx_array) :: dr, dx, dp, dz
        self%x = self%x + alpha * self%p
        if( replace )then
            self%r = self%b - self%apply_normal(self%x)
        else
            self%r = self%r - alpha * self%hp
        endif
        dr = lines(self%r,self%r)
        dx = lines(self%x,self%x)
        dp = lines(self%p,self%p)
        if( need_z )then
            call self%apply_precond()
            dz = lines(self%r,self%z)
            call mlx_eval([self%x,self%r,self%z,dr,dx,dp,dz])
            norms%rz = total(dz)
        else
            call mlx_eval([self%x,self%r,dr,dx,dp])
            norms%rz = 0.0_real64
        endif
        norms%rr = total(dr)
        norms%xx = total(dx)
        norms%pp = total(dp)
    end subroutine

    subroutine finish(self, x)
        class(rec_device_mlx), intent(inout) :: self
        real, contiguous,      intent(out)   :: x(:,:,:)
        call mlx_to(x, self%x)
        call self%clear_vectors()
    end subroutine

    subroutine clear_vectors(self)
        class(rec_device_mlx), intent(inout) :: self
        call self%b%kill()
        call self%x%kill()
        call self%khat%kill()
        call self%env%kill()
        call self%pre%kill()
        call self%mask%kill()
        call self%r%kill()
        call self%p%kill()
        call self%hp%kill()
        call self%z%kill()
    end subroutine

    subroutine kill(self)
        class(rec_device_mlx), intent(inout) :: self
        if( associated(self%traffic) )then
            call self%traffic%note_memory(mlx_peak_memory(), mlx_active_memory(), cache=mlx_cache_memory())
            nullify(self%traffic)
        endif
        call self%clear_vectors()
        if( self%previous_cache >= 0 ) call mlx_set_cache_limit(self%previous_cache)
        if( self%previous_device >= 0 ) call mlx_set_default_device(self%previous_device)
        self%previous_device = -1
        self%previous_cache  = -1_int64
    end subroutine
end module simple_rec_device_mlx
