!@descr: wave-model Fourier prior and preconditioner from the Gauss-Newton curvature at the flat start
module simple_wave_regularizer
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use, intrinsic :: iso_c_binding,   only: c_float_complex
use simple_defs,                   only: dp, DTWOPI
use simple_error,                  only: simple_exception
use simple_image,                  only: image
use simple_rnd,                    only: rnd_key, rnd_keyed, rnd_draw_key, rnd_keyed_partial_shuffle, RND_FAM_SAMPLE, RND_FAM_PROBE
use simple_wave_projector,         only: wave_projector
implicit none

public :: wave_regularizer, wave_start_inv_ssnr, wave_particle_subsets
private
#include "simple_local_flags.inc"

integer, parameter :: MAX_BANDS = 45, BAND_DRAWS = 2, LAST_LOW_SHELL = 8
integer, parameter :: FSC_SMOOTH_RADIUS = 2
integer, parameter :: STEP_SUBSET_MIN = 256, STEP_SUBSET_MAX = 1000, BAND_SUBSET_MAX = 256
real,    parameter :: STEP_SUBSET_FRAC = 0.05, LOW_SUBSET_FRAC = 0.02
real,    parameter :: FSC_MIN = 0.001, FSC_MAX = 0.999

type :: wave_regularizer
    private
    real(dp), allocatable :: bands(:), low(:)
    type(image)           :: work
    real,     allocatable :: prior(:,:,:), precondition(:,:,:), inv_ssnr(:)
  contains
    procedure :: new => regularizer_new
    procedure :: apply_prior
    procedure :: apply_preconditioner
    procedure :: write_spectrum
    procedure :: unshrink
    procedure :: kill => regularizer_kill
end type wave_regularizer

contains

    ! Both priors use the independently solved, prior-free half maps.
    function wave_start_inv_ssnr( fsc, tau ) result( inv_ssnr )
        real, intent(in) :: fsc(:), tau
        real, allocatable :: inv_ssnr(:)
        real    :: smoothed
        integer :: k, j, last
        last = size(fsc)
        allocate(inv_ssnr(0:last))
        do k = 1, last
            smoothed = 0.0
            do j = -FSC_SMOOTH_RADIUS, FSC_SMOOTH_RADIUS
                smoothed = smoothed + fsc(max(1,min(k+j,last)))
            end do
            smoothed = smoothed / real(2*FSC_SMOOTH_RADIUS+1)
            smoothed = min(FSC_MAX, max(FSC_MIN, smoothed))
            inv_ssnr(k) = (1.0 - smoothed) / (smoothed * tau)
        end do
        inv_ssnr(0) = inv_ssnr(1)
    end function wave_start_inv_ssnr

    ! Every probe uses a prefix of the same shuffled step sample.
    subroutine wave_particle_subsets( scope, particles, nstep, nband, nlow )
        type(rnd_key), intent(in)    :: scope
        integer,       intent(inout) :: particles(:)
        integer,       intent(out)   :: nstep, nband, nlow
        integer :: n
        n = size(particles)
        nstep = min(n, STEP_SUBSET_MAX, max(STEP_SUBSET_MIN, nint(STEP_SUBSET_FRAC * real(n))))
        nband = min(nstep, BAND_SUBSET_MAX)
        nlow = min(nstep, max(BAND_SUBSET_MAX, nint(LOW_SUBSET_FRAC * real(n))))
        if( nband < n ) call rnd_keyed_partial_shuffle(rnd_draw_key(scope, 0, RND_FAM_SAMPLE), particles, nstep)
    end subroutine wave_particle_subsets

    subroutine regularizer_new( self, wp, start, support, inv_ssnr, smpd, nthr, nptcls, nprobe, nlow, scope )
        class(wave_regularizer), intent(inout) :: self
        type(wave_projector),    intent(inout) :: wp
        real,                    intent(in)    :: start(:,:,:), support(:,:,:), inv_ssnr(0:), smpd
        integer,                 intent(in)    :: nthr, nptcls, nprobe, nlow
        type(rnd_key),           intent(in)    :: scope
        real, allocatable :: direction(:,:,:)
        type(rnd_key) :: probe_key
        real(dp)      :: width, curvature_floor, radius, position, measured, weight
        integer       :: n, last, nb, b, draw, serial, h, k, l, k2_l2, r2, sh, left
        call self%kill
        n    = size(start,1)
        last = n/2
        if( size(inv_ssnr) /= last+1 ) THROW_HARD('wave regularizer needs one inverse SSNR per shell from DC through Nyquist')
        nb   = min(MAX_BANDS, last)
        width = real(last,dp) / real(nb,dp)
        allocate(self%inv_ssnr(0:last), source=inv_ssnr)
        call self%work%new([n,n,n], smpd, wthreads=.true., fft_nthreads=nthr)
        allocate(direction(n,n,n), self%bands(nb), self%low(0:min(LAST_LOW_SHELL,last)))
        call wp%set_volume(start)
        probe_key = rnd_draw_key(scope, 0, RND_FAM_PROBE)
        serial = 0
        do b = 1, nb
            measured = 0.0_dp
            do draw = 1, BAND_DRAWS
                measured = measured + probe((b-1)*width, b*width, nprobe)
            end do
            self%bands(b) = measured / real(BAND_DRAWS,dp)
        end do
        do sh = 0, ubound(self%low,1)
            self%low(sh) = probe(max(0.0_dp,sh-0.5_dp), sh+0.5_dp, nlow)
        end do
        if( .not. all(ieee_is_finite(self%bands)) .or. .not. all(ieee_is_finite(self%low)) ) &
            &THROW_HARD('wave curvature probes returned a non-finite value')
        if( maxval(self%bands) <= 0.0_dp ) THROW_HARD('wave curvature probes measured no data curvature')
        curvature_floor = maxval(self%bands) * real(epsilon(1.0),dp)
        allocate(self%prior(last+1,n,n), self%precondition(last+1,n,n))
        !$omp parallel do collapse(2) default(shared) private(k,l,k2_l2,h,r2,radius,sh,position,left,measured,weight) &
        !$omp schedule(static) proc_bind(close)
        do l = 0, n-1
            do k = 0, n-1
                k2_l2 = min(k,n-k)**2 + min(l,n-l)**2
                do h = 0, last
                    r2 = h*h + k2_l2
                    radius = sqrt(real(r2,dp))
                    sh = min(last,nint(radius))
                    position = min(real(nb,dp), max(1.0_dp, radius/width + 0.5_dp))
                    left = int(position)
                    measured = self%bands(left) + (position-left) * (self%bands(min(nb,left+1)) - self%bands(left))
                    weight = max(curvature_floor, measured) * self%inv_ssnr(sh)
                    self%prior(h+1,k+1,l+1) = real(weight)
                    if( sh <= ubound(self%low,1) ) measured = self%low(sh)
                    self%precondition(h+1,k+1,l+1) = 0.0
                    if( r2 <= last**2 ) self%precondition(h+1,k+1,l+1) = &
                        &real(1.0_dp / (max(curvature_floor, measured) + weight))
                end do
            end do
        end do
        !$omp end parallel do

    contains

        real(dp) function probe( rmin, rmax, count ) result( curv )
            real(dp), intent(in) :: rmin, rmax
            integer,  intent(in) :: count
            real(dp) :: norm
            serial = serial + 1
            call random_band(self%work, n, rmin, rmax, serial, probe_key)
            call self%work%get_rmat_sub(direction)
            direction = support * direction
            norm = sqrt(sum(real(direction,dp)**2))
            if( norm <= 0.0_dp ) THROW_HARD('wave curvature probe has empty support')
            direction = direction / real(norm)
            call wp%set_direction(direction)
            curv = wp%curvature(count, 1) * real(nptcls,dp) / real(count,dp)
        end function probe

    end subroutine regularizer_new

    ! Keyed Fourier noise leaves the reconstruction's random stream alone. The DC and
    ! Nyquist planes are Hermitian so the inverse transform is a real direction.
    subroutine random_band( work, n, rmin, rmax, serial, probe_key )
        type(image), intent(inout) :: work
        integer,     intent(in)    :: n, serial
        real(dp),    intent(in)    :: rmin, rmax
        complex(c_float_complex), pointer :: coeff(:,:,:)
        type(rnd_key), intent(in) :: probe_key
        type(rnd_key) :: key
        integer       :: h, k, l, kc, lc, index, mirrored, first_h, last_h, r2, min_r2, max_r2
        real(dp)      :: amp, angle
        call work%zero_and_flag_ft
        call work%get_cmat_ptr(coeff)
        min_r2 = ceiling(rmin**2)
        max_r2 = ceiling(rmax**2) - 1
        !$omp parallel do collapse(2) default(shared) &
        !$omp private(k,l,r2,first_h,last_h,h,kc,lc,index,mirrored,key,amp,angle) schedule(static) proc_bind(close)
        do l = 0, n-1
            do k = 0, n-1
                r2 = min(k,n-k)**2 + min(l,n-l)**2
                if( r2 > max_r2 ) cycle
                first_h = ceiling(sqrt(real(max(0,min_r2-r2),dp)))
                last_h  = min(n/2, int(sqrt(real(max_r2-r2,dp))))
                key = probe_key
                do h = first_h, last_h
                    kc = k
                    lc = l
                    if( h == 0 .or. 2*h == n )then
                        kc = modulo(-k,n)
                        lc = modulo(-l,n)
                    endif
                    index    = k + n*l
                    mirrored = kc + n*lc
                    key%particle  = min(index,mirrored)
                    key%reference = h
                    key%ordinal   = 2*serial-1
                    amp = sqrt(-2.0_dp * log(max(tiny(1.0_dp), rnd_keyed(key))))
                    key%ordinal = 2*serial
                    angle = DTWOPI * rnd_keyed(key)
                    if( index > mirrored ) angle = -angle
                    coeff(h+1,k+1,l+1) = cmplx(real(amp*cos(angle)), real(amp*sin(angle)))
                    if( (h == 0 .or. 2*h == n) .and. index == mirrored ) &
                        &coeff(h+1,k+1,l+1) = cmplx(real(amp*cos(angle)), 0.0)
                end do
            end do
        end do
        !$omp end parallel do
        call work%ifft
    end subroutine random_band

    function apply_prior( self, field ) result( filtered )
        class(wave_regularizer), intent(inout) :: self
        real,                    intent(in)    :: field(:,:,:)
        real, allocatable :: filtered(:,:,:)
        filtered = apply_diagonal(self%work, field, self%prior)
    end function apply_prior

    function apply_preconditioner( self, field ) result( filtered )
        class(wave_regularizer), intent(inout) :: self
        real,                    intent(in)    :: field(:,:,:)
        real, allocatable :: filtered(:,:,:)
        filtered = apply_diagonal(self%work, field, self%precondition)
    end function apply_preconditioner

    function apply_diagonal( work, field, diagonal ) result( filtered )
        type(image), intent(inout) :: work
        real,        intent(in)    :: field(:,:,:), diagonal(:,:,:)
        real,                     allocatable :: filtered(:,:,:)
        complex(c_float_complex), pointer     :: coeff(:,:,:)
        integer :: l
        call work%set_rmat(field, .false.)
        call work%fft
        call work%get_cmat_ptr(coeff)
        !$omp parallel do default(shared) private(l) schedule(static) proc_bind(close)
        do l = 1, size(diagonal,3)
            coeff(:,:,l) = coeff(:,:,l) * diagonal(:,:,l)
        end do
        !$omp end parallel do
        call work%ifft
        filtered = work%get_rmat()
    end function apply_diagonal

    subroutine unshrink( self, field )
        class(wave_regularizer), intent(inout) :: self
        real,                    intent(inout) :: field(:,:,:)
        complex(c_float_complex), pointer :: coeff(:,:,:)
        integer :: n, last, h, k, l, k2_l2, sh
        n = size(field,1)
        last = n/2
        call self%work%set_rmat(field, .false.)
        call self%work%fft
        call self%work%get_cmat_ptr(coeff)
        !$omp parallel do collapse(2) default(shared) private(k,l,k2_l2,h,sh) schedule(static) proc_bind(close)
        do l = 0, n-1
            do k = 0, n-1
                k2_l2 = min(k,n-k)**2 + min(l,n-l)**2
                do h = 0, last
                    if( h*h+k2_l2 > last**2 )then
                        coeff(h+1,k+1,l+1) = cmplx(0.,0.)
                        cycle
                    endif
                    sh = nint(sqrt(real(h*h+k2_l2,dp)))
                    coeff(h+1,k+1,l+1) = coeff(h+1,k+1,l+1) * (1.0 + self%inv_ssnr(sh))
                end do
            end do
        end do
        !$omp end parallel do
        call self%work%ifft
        call self%work%get_rmat_sub(field)
    end subroutine unshrink

    subroutine write_spectrum( self, unit, base_fsc, nprobe, nlow )
        class(wave_regularizer), intent(in) :: self
        integer,                 intent(in) :: unit, nprobe, nlow
        real,                    intent(in) :: base_fsc(:)
        integer  :: k
        real(dp) :: width
        width = real(size(base_fsc),dp) / real(size(self%bands),dp)
        write(unit,'(A,I0)') 'curvature_particle_evaluations=', BAND_DRAWS*size(self%bands)*nprobe + size(self%low)*nlow
        do k = 0, size(base_fsc)
            write(unit,'(A,I0,2(A,ES16.8))') 'shell=', k, ' base_fsc=', base_fsc(max(1,k)), &
                &' effective_ssnr=', 1.0_dp / real(self%inv_ssnr(k),dp)
        end do
        do k = 1, size(self%bands)
            write(unit,'(A,I0,3(A,ES16.8))') 'band=', k, ' radius_min=', (k-1)*width, ' radius_max=', k*width, &
                &' curvature=', self%bands(k)
        end do
        do k = 0, ubound(self%low,1)
            write(unit,'(A,I0,A,ES16.8)') 'low_shell=', k, ' curvature=', self%low(k)
        end do
    end subroutine write_spectrum

    subroutine regularizer_kill( self )
        class(wave_regularizer), intent(inout) :: self
        call self%work%kill
        if( allocated(self%bands) ) deallocate(self%bands, self%low)
        if( allocated(self%prior) )        deallocate(self%prior)
        if( allocated(self%precondition) ) deallocate(self%precondition)
        if( allocated(self%inv_ssnr) )     deallocate(self%inv_ssnr)
    end subroutine regularizer_kill

end module simple_wave_regularizer
