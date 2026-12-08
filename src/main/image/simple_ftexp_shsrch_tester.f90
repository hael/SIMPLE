!@descr: unit tests for the expanded-Fourier shift search (simple_ftexp_shsrch): correlator peak, gradients and optimiser
! Replaces the in-module test_ftexp_shsrch and test_ftexp_shsrch2 (called private cost functions,
! stopped at the first failure; the optimiser test never looked at the shift it found). The
! callbacks are reached through the public ospec, as the optimiser reaches them: costfun_8 returns
! minus the normalised correlation, fdfcostfun_8 minus the correlation times 1e8 (the scale L-BFGS-B
! works in) and its gradient. Convention pinned: with the reference as the unshifted image and the
! particle shifted by image%shift(s), the cost is lowest at vec = s, and minimize returns s.
module simple_ftexp_shsrch_tester
use simple_test_utils
use simple_test_image_fixture, only: draw_square
use simple_defs
use simple_rnd,          only: ran3
use simple_image,        only: image, unmemoize_mask_coords
use simple_ft_expanded,  only: ft_expanded, ftexp_transfmat, ftexp_transfmat_init, ftexp_transfmat_kill
use simple_ftexp_shsrch, only: ftexp_shsrch
implicit none
private
public :: run_all_ftexp_shsrch_tests

real(dp), parameter :: COST_SCALE       = 1.d8 ! fdfcostfun_8 works in the correlation times this
integer,  parameter :: NTST_OPT         = 100
real                :: opt_shifts(2,NTST_OPT)  ! test_optimiser's shifts, drawn once: both solvers see the same
logical             :: opt_shifts_drawn = .false.

contains

    subroutine run_all_ftexp_shsrch_tests()
        write(*,'(A)') '**** running all ftexp_shsrch tests ****'
        call test_rectangular_storage()
        call test_complex_product_precision([64,64,1])
        call test_complex_product_precision([96,64,1])
        call test_complex_product_precision([64,96,1])
        call test_norm_precision()
        call test_undefined_pairs('lbfgsb')
        call test_undefined_pairs('lm')
        call test_invalid_denominators()
        call test_correlator()
        call test_curvature_oracle()
        call test_optimiser('lbfgsb')
        call test_optimiser('lm')
        call ftexp_transfmat_kill
    end subroutine run_all_ftexp_shsrch_tests

    subroutine test_rectangular_storage()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer, parameter :: NX(8) = [96,64,64,96,64,95,96,4]
        integer, parameter :: NY(8) = [64,96,64,64,96,63,8,2]
        integer, parameter :: LP(8) = [2,2,2,4,4,2,2,2]
        integer, parameter :: NH(8) = [49,33,33,25,17,48,49,3]
        integer, parameter :: NK(8) = [65,65,65,49,33,63,9,3]
        ! Full integer-disk counts, with the existing one/two column weights.
        integer, parameter   :: ENERGY(8) = [5712,3208,3208,1792,796,5432,856,10]
        complex, pointer     :: cmat(:,:,:)
        real,    allocatable :: serial_phase(:,:,:)
        type(image)       :: img
        type(ft_expanded) :: expanded
        integer           :: i, team, flims(3,2)
        !$ integer :: nthr_saved
        write(*,'(A)') 'test_rectangular_storage'
        !$ nthr_saved = omp_get_max_threads()
        do i = 1,size(NX)
            call img%new([NX(i),NY(i),1],1.,wthreads=.false.)
            call img%zero_and_flag_ft
            call img%get_cmat_ptr(cmat)
            cmat = cmplx(1.,0.)
            do team = 1,3,2
                !$ call omp_set_num_threads(team)
                call ftexp_transfmat_init(img,real(LP(i)))
                call expanded%new(img,1000.,real(LP(i)),.true.)
                flims = expanded%get_flims()
                call assert_true(all(flims(:,1) == 1) .and. all(flims(:,2) == [NH(i),NK(i),1]), &
                    &'expanded bounds fit each side while retaining the legacy index bandwidth')
                call assert_true(all(shape(ftexp_transfmat) == [NH(i),NK(i),2]), &
                    &'transfer storage has the same independently clipped axis extents')
                call assert_double(real(ENERGY(i),dp),expanded%get_sumsq(), &
                    &'rectangular energy matches the external legacy disk count, including unchanged Nyquist weights')
                if( team == 1 )then
                    serial_phase = ftexp_transfmat
                else
                    call assert_true(all(serial_phase == ftexp_transfmat), &
                        &'transfer geometry is identical with a forced three-thread team')
                endif
                call expanded%kill
                call ftexp_transfmat_kill
            enddo
            call img%kill
        enddo
        !$ call omp_set_num_threads(nthr_saved)
    end subroutine test_rectangular_storage

    subroutine test_complex_product_precision( ldim )
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer, intent(in) :: ldim(3)
        real,              parameter :: SCALES(3) = [2.**(-80),1.,2.**80]
        real(dp),          parameter :: REL_TOL   = 64.d0*epsilon(1.d0)
        real(dp),          parameter :: SHIFT(2)  = [0.031d0,-0.027d0]
        type(ft_expanded), target    :: ref, ptcl
        complex,           pointer   :: cmat(:,:,:)
        type(image)        :: img
        type(ftexp_shsrch) :: srch
        real(dp)           :: ar, ai, br, bi, ea, eb, dot, cross_im, normalizer, phase_step(2), phase
        real(dp)           :: expected, f, grad(2), curv(2,2), denominator, max_error, expected_grad(2), expected_curv(2,2)
        integer            :: i, phys(3)
        !$ integer :: nthr_saved
        write(*,'(A)') 'test_complex_product_precision'
        call img%new(LDIM, 1., wthreads=.false.)
        call img%zero_and_flag_ft
        call img%get_cmat_ptr(cmat)
        phys = img%comp_addr_phys(1,1,0)
        call ftexp_transfmat_init(img, 4.)
        ! Match the existing SP phase factor; only correlation arithmetic changes.
        phase_step = real(PI/(real(ldim(1:2))/2.),dp)
        phase = sum(phase_step*SHIFT)
        max_error = 0.d0
        !$ nthr_saved = omp_get_max_threads()
        do i = 1,size(SCALES)
            ar = real(0.7*SCALES(i),dp)
            ai = real(0.13*SCALES(i),dp)
            br = real(-0.33*SCALES(i),dp)
            bi = real(0.91*SCALES(i),dp)
            ! One stored non-self-conjugate coefficient represents a Friedel pair.
            ea = ar*ar+ai*ai
            eb = br*br+bi*bi
            dot = ar*br+ai*bi
            cross_im = ai*br-ar*bi
            normalizer = sqrt(ea*eb)
            cmat = cmplx(0.,0.)
            cmat(phys(1),phys(2),1) = cmplx(ar,ai,kind=sp)
            call ref%new(img, 64., 4., .true.)
            cmat(phys(1),phys(2),1) = cmplx(br,bi,kind=sp)
            call ptcl%new(img, 64., 4., .true.)
            max_error = max(max_error,abs(ref%get_sumsq()/(2.d0*ea)-1.d0))
            call assert_true(abs(ref%get_sumsq()/(2.d0*ea)-1.d0) < REL_TOL, 'constructor norm matches analytic complex energy at each amplitude scale')
            call assert_true(abs(ptcl%get_sumsq()/(2.d0*eb)-1.d0) < REL_TOL, 'particle norm retains DP range beyond SP squared amplitudes')
            call assert_true(abs(ref%corr_unnorm_serial(ptcl)/(2.d0*dot)-1.d0) < REL_TOL, 'serial complex product agrees with analytic dot product')
            !$ call omp_set_num_threads(3)
            call assert_true(abs(ref%corr_unnorm(ptcl)/(2.d0*dot)-1.d0) < REL_TOL, 'three-thread complex product agrees with analytic dot product')
            !$ call omp_set_num_threads(nthr_saved)
            call assert_real(real(dot/normalizer), ref%corr(ptcl), 4.*epsilon(1.), 'normalized public correlation retains its SP result type')
            call ptcl%alloc_and_calc_tmp_cmat12(ref,denominator)
            call ptcl%corr_fdfshifted_cost_8(SHIFT,denominator,f,grad)
            expected = COST_SCALE*(dot*cos(phase)+cross_im*sin(phase))/normalizer
            call assert_true(abs(f/expected-1.d0) < REL_TOL, 'combined Fourier cost uses the analytic DP cross product')
            expected_grad = COST_SCALE*(cross_im*cos(phase)-dot*sin(phase))*phase_step/normalizer
            call assert_true(maxval(abs(grad/expected_grad-1.d0)) < REL_TOL, 'both Fourier gradient components use the analytic DP cross product')
            call ptcl%corr_shifted_curv_8(denominator,curv)
            expected_curv = COST_SCALE*reshape([phase_step(1)**2,phase_step(1)*phase_step(2), &
                &phase_step(1)*phase_step(2),phase_step(2)**2],[2,2])
            call assert_true(maxval(abs(curv/expected_curv-1.d0)) < REL_TOL, 'Fourier curvature uses the analytic complex-product magnitude')
            call srch%new(ref,ptcl,2.)
            expected = (dot*cos(phase)+cross_im*sin(phase))/normalizer
            call assert_true(abs(srch%corr_shifted_8(SHIFT)-expected) < REL_TOL, 'continuous normalized correlation retains DP product accuracy')
            call srch%kill
            call ptcl%kill
            call ref%kill
        enddo
        write(*,'(A,ES12.4)') 'complex energy oracle: maximum relative error ', max_error
        call img%kill
        call ftexp_transfmat_kill
    end subroutine test_complex_product_precision

    subroutine test_norm_precision()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer, parameter :: LDIM(3) = [512,512,1], RADIUS = 128
        real,    parameter :: AMP = 0.003, HP = 512., LP = 4.
        ! A linear DP sum over this band has an O(N*epsilon) rounding bound.
        real(dp),          parameter   :: REL_TOL = 1.d-11
        type(ft_expanded), target      :: ref, ptcl
        complex,           allocatable :: cmat(:,:)
        type(image)        :: img
        type(ftexp_shsrch) :: srch
        real(dp)           :: energy, count_full
        integer            :: h, k, flims(3,2)
        !$ integer :: nthr_saved
        write(*,'(A)') 'test_norm_precision'
        call img%new(LDIM, 1., wthreads=.false.)
        call ref%new(img, HP, LP, .false.)
        call ptcl%new(img, HP, LP, .false.)
        flims = ref%get_flims()
        allocate(cmat(flims(1,2),flims(2,2)), source=cmplx(0.,0.))
        count_full = 0.d0
        do k = -RADIUS,RADIUS
            do h = -RADIUS,RADIUS
                if( h*h+k*k < 1 .or. h*h+k*k > RADIUS*RADIUS ) cycle
                count_full = count_full+1.d0
                if( h >= 0 ) cmat(h+1,k+RADIUS+1) = cmplx(AMP,0.)
            enddo
        enddo
        cmat(2,RADIUS+1) = cmplx(1.,0.)
        energy = 2.d0+(count_full-2.d0)*real(AMP,dp)**2
        call ref%set_cmat(cmat)
        call ptcl%set_cmat(cmat)
        call assert_true(abs(ref%get_sumsq()/energy-1.d0) < REL_TOL, 'cached Fourier norm retains DP large-band energy')
        call assert_true(abs(ref%corr_unnorm_serial(ptcl)/energy-1.d0) < REL_TOL, 'serial Fourier reduction matches closed-form large-band energy')
        !$ nthr_saved = omp_get_max_threads()
        !$ call omp_set_num_threads(3)
        call assert_true(abs(ref%corr_unnorm(ptcl)/energy-1.d0) < REL_TOL, 'three-thread Fourier reduction matches closed-form large-band energy')
        !$ call omp_set_num_threads(nthr_saved)
        call assert_real(1., ref%corr(ptcl), epsilon(1.), 'identical Fourier bands correlate at one')
        call ftexp_transfmat_init(img,LP)
        call srch%new(ref,ptcl,1.)
        call assert_true(abs(srch%corr_shifted_8([0.d0,0.d0])-1.d0) < REL_TOL, 'continuous zero-shift correlation agrees with the DP norm')
        call srch%kill
        call ptcl%set_cmat(-cmat)
        call assert_real(-1., ref%corr(ptcl), epsilon(1.), 'opposite Fourier bands correlate at minus one')
        call ptcl%div(8.)
        call assert_true(abs(ptcl%get_sumsq()/(energy/64.d0)-1.d0) < REL_TOL, 'division preserves DP cached energy')
        call ptcl%copy(ref)
        call ptcl%add(ref)
        call assert_true(abs(ptcl%get_sumsq()/(4.d0*energy)-1.d0) < REL_TOL, 'addition preserves DP cached energy')
        call ptcl%subtr(ref)
        call assert_true(abs(ptcl%get_sumsq()/energy-1.d0) < REL_TOL, 'subtraction preserves DP cached energy')
        call ref%shift([0.,0.],ptcl)
        call assert_true(abs(ptcl%get_sumsq()/energy-1.d0) < REL_TOL, 'zero shift preserves DP cached energy')
        call ptcl%zero
        call ref%shift_and_add([0.,0.],1.,ptcl)
        call assert_true(abs(ptcl%get_sumsq()/energy-1.d0) < REL_TOL, 'shift-and-add preserves DP cached energy')
        call ptcl%normalize_mat
        call assert_true(abs(ptcl%corr_unnorm_serial(ptcl)-1.d0) < 4.d0*epsilon(1.), 'DP normalization retains unit energy after SP coefficient storage')
        write(*,'(A,ES12.4)') 'large-band energy oracle: relative error ', abs(ref%get_sumsq()/energy-1.d0)
        call ptcl%kill
        call ref%kill
        call img%kill
        call ftexp_transfmat_kill
    end subroutine test_norm_precision

    subroutine test_undefined_pairs( solver )
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        character(len=*), intent(in) :: solver
        type(ft_expanded), target  :: ref, ptcl
        complex,           pointer :: cmat(:,:,:)
        type(image)        :: img
        type(ftexp_shsrch) :: srch
        real               :: cxy(3), hp, lp
        real(dp)           :: f, grad(2), curv(2,2), vec(2)
        integer            :: icase
        write(*,'(A)') 'test_undefined_pairs '//solver
        call img%new([64,64,1], 1., wthreads=.false.)
        call img%zero_and_flag_ft
        call img%get_cmat_ptr(cmat)
        call ftexp_transfmat_init(img, 4.)
        do icase = 1,5
            cmat = cmplx(1.,0.)
            hp = 64.
            lp = 4.
            if( icase == 4 )then
                hp = 2000.
                lp = 1000.
            endif
            call ref%new(img, hp, lp, .true.)
            call ptcl%new(img, hp, lp, .true.)
            if( icase == 1 )then
                call assert_true(ref%get_sumsq() > 0., 'reuse fixture starts with positive cached energy')
                call ref%new(img, hp, lp, .false.)
                call assert_double(0.d0, ref%get_sumsq(), 'empty reconstruction of an expanded transform clears its cached norm')
            endif
            if( icase == 2 .or. icase == 3 ) call ptcl%zero
            if( icase == 3 ) call ref%zero
            if( icase == 5 )then
                cmat = cmplx(ieee_value(0.,ieee_quiet_nan),0.)
                call ptcl%new(img, hp, lp, .true.)
            endif
            call ptcl%normalize_mat
            if( icase >= 2 .and. icase <= 4 )then
                call assert_double(0.d0, ptcl%corr_unnorm_serial(ptcl), 'normalization leaves an empty transform zero')
            endif
            call assert_real(0., ref%corr(ptcl), 0., 'undefined energy gives zero normalized correlation')
            call srch%new(ref, ptcl, 2., solver=solver)
            srch%ospec%converged = .true.
            srch%ospec%nevals = 7
            srch%ospec%ngevals = 5
            srch%ospec%niter = 3
            cxy = srch%minimize(prev_corr=0.4)
            call assert_true(all(ieee_is_finite(cxy)), 'undefined pair returns finite score and shifts')
            call assert_real(0., cxy(1), 0., 'undefined pair does not reuse a previous positive score')
            call assert_true(all(cxy(2:) == 0.), 'skipped incremental search retains its zero start')
            call assert_int(0, srch%ospec%nevals, 'undefined pair clears stale cost evaluation count')
            call assert_int(0, srch%ospec%ngevals, 'undefined pair clears stale gradient evaluation count')
            call assert_int(0, srch%ospec%niter, 'undefined pair clears stale iteration count')
            call assert_false(srch%ospec%converged, 'undefined pair does not report convergence')
            cxy = srch%minimize()
            call assert_true(all(cxy == 0.), 'skipped incremental search retains its zero default start')
            vec = [0.3d0,-0.2d0]
            f = srch%ospec%costfun_8(srch, vec, 2)
            call srch%ospec%gcostfun_8(srch, vec, grad, 2)
            call assert_true(f == 0.d0 .and. all(grad == 0.d0), 'undefined pair has zero scalar cost and separate gradient')
            call srch%ospec%fdfcurvfun_8(srch, vec, f, grad, curv, 2)
            call assert_true(f == 0.d0 .and. all(grad == 0.d0) .and. all(curv == 0.d0), &
                &'undefined pair has zero combined cost, gradient and curvature')
            call srch%kill
            call ptcl%kill
            call ref%kill
        enddo
        call img%kill
        call ftexp_transfmat_kill
    end subroutine test_undefined_pairs

    subroutine test_invalid_denominators()
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf
        complex,  pointer   :: cmat(:,:,:)
        real(dp), parameter :: VEC(2) = [0.03d0,-0.02d0]
        type(image)       :: img
        type(ft_expanded) :: ref, ptcl
        real(dp)          :: bad(5), denominator, f, grad(2), curv(2,2)
        integer           :: i
        write(*,'(A)') 'test_invalid_denominators'
        call img%new([64,64,1], 1., wthreads=.false.)
        call img%zero_and_flag_ft
        call img%get_cmat_ptr(cmat)
        cmat = cmplx(1.,0.)
        call ref%new(img, 64., 4., .true.)
        call ptcl%new(img, 64., 4., .true.)
        call ftexp_transfmat_init(img, 4.)
        call ptcl%alloc_and_calc_tmp_cmat12(ref, denominator)
        call assert_int(dp, kind(ref%get_sumsq()), 'expanded-transform norm API retains double precision')
        call assert_true(ptcl%corr_shifted_cost_8(VEC,denominator) > 0.d0, 'direct guard fixture has nonzero Fourier correlation')
        bad = [0.d0,-1.d0,ieee_value(0.d0,ieee_quiet_nan), &
            &ieee_value(0.d0,ieee_positive_inf),ieee_value(0.d0,ieee_negative_inf)]
        do i = 1,size(bad)
            f = ptcl%corr_shifted_cost_8(VEC,bad(i))
            call ptcl%corr_gshifted_cost_8(VEC,bad(i),grad)
            call assert_true(f == 0.d0 .and. all(grad == 0.d0), 'invalid denominator gives zero direct scalar cost and gradient')
            call ptcl%corr_fdfshifted_cost_8(VEC,bad(i),f,grad)
            call ptcl%corr_shifted_curv_8(bad(i),curv)
            call assert_true(f == 0.d0 .and. all(grad == 0.d0) .and. all(curv == 0.d0), &
                &'invalid denominator gives zero direct combined cost, gradient and curvature')
        enddo
        call ptcl%kill
        call ref%kill
        call img%kill
        call ftexp_transfmat_kill
    end subroutine test_invalid_denominators

    ! a square of half-width 32 in a 128 box, shifted by integer (x,y) within +/-10: an exhaustive
    ! integer search of the cost finds (x,y), where the correlation is 1, the fdf callback agrees with
    ! the cost callback and the gradient vanishes; off the peak the analytic gradient matches central
    ! differences
    subroutine test_correlator()
        integer,  parameter :: LDIM(3) = [128,128,1], SQRAD = 32, NTST = 10, ITRS = 10
        real,     parameter :: SMPD    = 1.77, TRS = real(ITRS), HP = 100., LP = 8.
        real(dp), parameter :: FD_STEP = 1.d-3
        type(image)        :: img, img_shifted
        type(ft_expanded)  :: ftexp_ref, ftexp_ptcl
        type(ftexp_shsrch) :: srch
        real(dp)           :: vec(2), cost, cost_best, f, fp, fm, grad(2), grad_fd(2), gp(2)
        real(dp)           :: corr_min, fdf_diff_max, grad_mag_avg, fd_err_max
        integer            :: itst, x, y, xsh, ysh, xbest, ybest, nwrong, d
        write(*,'(A)') 'test_correlator'
        call img%new(LDIM, SMPD)
        call draw_square(img, SQRAD)
        call ftexp_ref%new(img, HP, LP, .true.)
        call ftexp_transfmat_init(img, LP)
        call img_shifted%new(LDIM, SMPD)
        nwrong       = 0
        corr_min     = huge(corr_min)
        fdf_diff_max = 0.d0
        grad_mag_avg = 0.d0
        fd_err_max   = 0.d0
        do itst = 1,NTST
            x = nint(ran3() * 2. * TRS - TRS)
            y = nint(ran3() * 2. * TRS - TRS)
            img_shifted = img
            call img_shifted%shift([real(x), real(y), 0.])
            call ftexp_ptcl%new(img_shifted, HP, LP, .true.)
            call srch%new(ftexp_ref, ftexp_ptcl, TRS)
            cost_best = huge(cost_best)
            xbest     = 0
            ybest     = 0
            do xsh = -ITRS,ITRS
                do ysh = -ITRS,ITRS
                    vec  = real([xsh, ysh], dp)
                    cost = srch%ospec%costfun_8(srch, vec, 2)
                    if( cost < cost_best )then
                        cost_best = cost
                        xbest     = xsh
                        ybest     = ysh
                    endif
                end do
            end do
            if( xbest /= x .or. ybest /= y ) nwrong = nwrong + 1
            corr_min = min(corr_min, -cost_best)
            ! the fdf callback at the peak
            vec = real([xbest, ybest], dp)
            call srch%ospec%fdfcostfun_8(srch, vec, f, grad, 2)
            fdf_diff_max = max(fdf_diff_max, abs(f / COST_SCALE - cost_best))
            grad_mag_avg = grad_mag_avg + sqrt(sum((grad / COST_SCALE)**2)) / real(NTST, dp)
            ! off the peak: central differences of the fdf cost
            vec = real([x, y], dp) + [0.3d0, -0.4d0]
            call srch%ospec%fdfcostfun_8(srch, vec, f, grad, 2)
            do d = 1,2
                vec(d) = vec(d) + FD_STEP
                call srch%ospec%fdfcostfun_8(srch, vec, fp, gp, 2)
                vec(d) = vec(d) - 2.d0 * FD_STEP
                call srch%ospec%fdfcostfun_8(srch, vec, fm, gp, 2)
                vec(d) = vec(d) + FD_STEP
                grad_fd(d) = (fp - fm) / (2.d0 * FD_STEP)
            end do
            fd_err_max = max(fd_err_max, sqrt(sum((grad - grad_fd)**2)) / sqrt(sum(grad**2)))
            call srch%kill
            call ftexp_ptcl%kill
        end do
        call assert_int(0, nwrong, 'the cost is lowest at the applied integer shift in every trial')
        call assert_true(corr_min > 0.999d0, 'the correlation at the peak is 1 (above 0.999)')
        call assert_true(fdf_diff_max < 1.d-5, 'fdfcostfun_8 / 1e8 equals costfun_8 at the peak')
        call assert_true(grad_mag_avg < 1.d-6, 'the gradient vanishes at the peak (mean magnitude below 1e-6)')
        call assert_true(fd_err_max < 1.d-3, 'off the peak the analytic gradient matches central differences (relative 1e-3)')
        call ftexp_ref%kill
        call img%kill
        call img_shifted%kill
    end subroutine test_correlator

    ! the Levenberg-Marquardt curvature at the peak of an integer-shifted square (zero residual): the central
    ! difference of the analytic gradient within the gradient check's relative 1e-3, and positive semi-definite
    subroutine test_curvature_oracle()
        integer,  parameter :: LDIM(3) = [128,128,1], SQRAD = 32
        real,     parameter :: SMPD    = 1.77, TRS = 10., HP = 100., LP = 8.
        real(dp), parameter :: FD_STEP = 1.d-3
        type(image)        :: img, img_shifted
        type(ft_expanded)  :: ftexp_ref, ftexp_ptcl
        type(ftexp_shsrch) :: srch
        real(dp)           :: vec(2), f, grad(2), gp(2), gm(2), curv(2,2), hfd(2,2), rel_err
        real               :: cxy(3)
        integer            :: d
        write(*,'(A)') 'test_curvature_oracle'
        call img%new(LDIM, SMPD)
        call draw_square(img, SQRAD)
        call ftexp_ref%new(img, HP, LP, .true.)
        call ftexp_transfmat_init(img, LP)
        call img_shifted%new(LDIM, SMPD)
        img_shifted = img
        call img_shifted%shift([3., -4., 0.])
        call ftexp_ptcl%new(img_shifted, HP, LP, .true.)
        call srch%new(ftexp_ref, ftexp_ptcl, TRS, solver='lm')
        cxy = srch%minimize()          ! prepares the solve's terms, the curvature among them
        vec = [3.d0, -4.d0]
        call srch%ospec%fdfcurvfun_8(srch, vec, f, grad, curv, 2)
        do d = 1,2
            vec(d) = vec(d) + FD_STEP
            call srch%ospec%fdfcostfun_8(srch, vec, f, gp, 2)
            vec(d) = vec(d) - 2.d0 * FD_STEP
            call srch%ospec%fdfcostfun_8(srch, vec, f, gm, 2)
            vec(d) = vec(d) + FD_STEP
            hfd(:,d) = (gp - gm) / (2.d0 * FD_STEP)
        end do
        rel_err = sqrt(sum((curv - hfd)**2)) / sqrt(sum(hfd**2))
        write(logfhandle,'(A,ES10.3,A,2ES12.4)') 'curvature oracle: relative difference to the Hessian ', rel_err, &
            &', diagonal ', curv(1,1), curv(2,2)
        call assert_true(rel_err < 1.d-3, 'at zero residual the curvature is the Hessian of the cost (relative 1e-3)')
        call assert_true(curv(1,1) >= 0.d0 .and. curv(2,2) >= 0.d0 .and. &
            &curv(1,1)*curv(2,2) - curv(1,2)*curv(2,1) >= 0.d0, 'the curvature is positive semi-definite')
        call assert_true(curv(1,2) == curv(2,1), 'the curvature is symmetric')
        call srch%kill
        call ftexp_ptcl%kill
        call ftexp_ref%kill
        call img%kill
        call img_shifted%kill
    end subroutine test_curvature_oracle

    ! a soft disc of radius 8 in a 32 box, shifted by random sub-pixel amounts within +/-5 in Fourier
    ! space: minimize finds the shift and a correlation of 1, under either solver; a comparison row per solver
    subroutine test_optimiser( solver )
        use simple_stat, only: median
        character(len=*), intent(in) :: solver
        integer, parameter :: NTST = NTST_OPT
        real,    parameter :: TRS  = 5., LP = 6., HP = 100.
        type(image)        :: img_ref, img_ptcl
        type(ft_expanded)  :: ftexp_ref, ftexp_ptcl
        type(ftexp_shsrch) :: srch
        real               :: cxy(3), x, y, corr_min, sh_err_max
        integer            :: i, nevals, niter
        integer(kind=8)    :: c0, c1, crate, csum
        real(kind=8)       :: times(NTST)
        write(*,'(A)') 'test_optimiser '//solver
        call img_ref%new([32,32,1], 2.)
        call img_ptcl%new([32,32,1], 2.)
        img_ref = 1.
        call img_ref%memoize_mask_coords
        call img_ref%mask2D_soft(8., backgr=0.)
        call img_ref%fft()
        call ftexp_ref%new(img_ref, HP, LP, .true.)
        call ftexp_ptcl%new(img_ptcl, HP, LP, .false.)
        call srch%new(ftexp_ref, ftexp_ptcl, TRS, solver=solver)
        call ftexp_transfmat_init(img_ref, LP)
        corr_min   = huge(corr_min)
        sh_err_max = 0.
        nevals     = 0
        niter      = 0
        csum       = 0
        do i = 1,NTST
            if( .not. opt_shifts_drawn )then
                opt_shifts(1,i) = ran3() * 2. * TRS - TRS
                opt_shifts(2,i) = ran3() * 2. * TRS - TRS
            endif
            x = opt_shifts(1,i)
            y = opt_shifts(2,i)
            img_ptcl = img_ref
            call img_ptcl%shift([x, y, 0.])
            call ftexp_ptcl%new(img_ptcl, HP, LP, .true.)
            call system_clock(c0, crate)
            cxy        = srch%minimize()
            call system_clock(c1)
            csum       = csum + (c1 - c0)
            times(i)   = real(c1 - c0, 8) / real(crate, 8)
            nevals     = nevals + srch%ospec%nevals
            niter      = niter  + srch%ospec%niter
            corr_min   = min(corr_min, cxy(1))
            sh_err_max = max(sh_err_max, maxval(abs(cxy(2:3) - [x, y])))
        end do
        opt_shifts_drawn = .true.
        write(logfhandle,'(A,F8.5,A,ES10.3)') 'optimiser: lowest correlation ', corr_min, ', largest shift error ', sh_err_max
        write(logfhandle,'(A,A6,A,F7.2,A,F6.2,A,ES10.3,A,ES10.3,A,F8.5,A,ES10.3)') '  LM_COMPARE ftexp_shsrch ', solver, &
            &' evals/solve ', real(nevals)/real(NTST), ' iters/solve ', real(niter)/real(NTST), ' s/solve median ', &
            &median(times), ' mean ', real(csum, 8)/real(crate, 8)/real(NTST, 8), ' corr_min ', corr_min, &
            &' sh_err_max ', sh_err_max
        call assert_true(corr_min >= 0.999, 'minimize reaches a correlation of 1 (at least 0.999) in every trial')
        call assert_true(sh_err_max < 0.05, 'minimize returns the applied sub-pixel shift (within 0.05 px)')
        call srch%kill
        call ftexp_ref%kill
        call ftexp_ptcl%kill
        call img_ref%kill
        call img_ptcl%kill
        call unmemoize_mask_coords
    end subroutine test_optimiser

end module simple_ftexp_shsrch_tester
