!@descr: unit tests for the neutral Cartesian Fourier layer (simple_cartesian_fourier, simple_kbinterpol)
! The KB machinery of the PCG operator and the polar branch (the fast polynomial and its derivative
! against the ideal window, the stencil's switch discontinuity), the continuous B-spline gather of the
! Cartesian pose refiner (against the generic gather, across stencil switches), and the extracted
! neutral operations against retained oracles.
module simple_cartesian_fourier_tester
use ieee_arithmetic,          only: ieee_is_finite
use simple_defs,              only: dp, sp, KBALPHA, KBWINSZ, KB_BETA_KB15_A2
use simple_cartesian_fourier, only: center_embed_real3d, center_crop_real3d, &
    &extract_native_fourier_plane, gather_packed_window, gather_packed_window_grad, &
    &gather_packed_bspline3_window_grad, gather_packed_bspline3_window_grad_n
use simple_gridding,          only: kb_stencil_envelope_1d, kb_stencil_centered_crop_inv_envelope_1d
use simple_image,             only: image
use simple_kbinterpol,        only: kbinterpol
use simple_rec_lattice,       only: rec_lattice
use simple_test_utils
implicit none
private
public :: run_all_cartesian_fourier_tests

! KB derivative
real(sp), parameter :: FD_STEP         = 5.e-3_sp
integer,  parameter :: N_IDEAL_SAMPLES = 281
integer,  parameter :: N_VALUE_SAMPLES = 321
real(sp), parameter :: SWITCH_OFFSET   = 1.e-4_sp
real(sp), parameter :: FD_POINTS(7)    = [-1.20_sp, -0.75_sp, -0.27_sp, 0._sp, 0.36_sp, 0.81_sp, 1.19_sp]
! neutral extraction (box 8 padded to 16)
integer,  parameter :: BOX             = 8
integer,  parameter :: BOXPD           = 16
integer,  parameter :: WDIM            = 3
real,     parameter :: ENVELOPE_TOL    = 2.e-6

contains

    subroutine run_all_cartesian_fourier_tests()
        write(*,'(A)') '**** running all Cartesian Fourier tests ****'
        write(*,'(A)') 'test_kb_derivative'
        call run_kb_derivative()
        write(*,'(A)') 'test_fused_bspline3_gather_oracle'
        call test_fused_bspline3_gather_oracle()
        write(*,'(A)') 'test_array_bspline3_gather'
        call test_array_bspline3_gather()
        write(*,'(A)') 'test_bspline3_constant_offset'
        call test_bspline3_constant_offset()
        write(*,'(A)') 'test_neutral_extract'
        call run_neutral_extract()
    end subroutine run_all_cartesian_fourier_tests

    !> The fused B-spline gather against the generic gather given the B-spline stencil, built here
    !! from the spline's piecewise form; then its value and derivatives across half-grid stencil
    !! switches, which the KB stencil jumps at (test_stencil_switch)
    subroutine test_fused_bspline3_gather_oracle()
        integer,  parameter :: NCASES = 9, NSWITCH = 4
        real(sp), parameter :: OFFSET = 1.e-4_sp
        ! Exercise ordinary signs, periodic edges, both sides of half-grid cell
        ! switches, an integer location, and one point outside wrap support.
        real(sp), parameter :: LOCS(3,NCASES) = reshape([&
            & 2.17_sp,       -1.23_sp,  0.31_sp, &
            &-3.37_sp,        2.18_sp, -0.29_sp, &
            & 7.45_sp,       -7.49_sp,  6.20_sp, &
            & 0.5_sp-OFFSET,  1.20_sp, -2.10_sp, &
            & 0.5_sp+OFFSET,  1.20_sp, -2.10_sp, &
            &-0.5_sp-OFFSET, -1.20_sp,  2.10_sp, &
            &-0.5_sp+OFFSET, -1.20_sp,  2.10_sp, &
            & 0.00_sp,        1.00_sp, -2.00_sp, &
            &20.00_sp,        0.00_sp,  0.00_sp], [3,NCASES])
        ! switch points: one coordinate at a half-integer, the others off grid
        real(sp), parameter :: SWITCHES(3,NSWITCH) = reshape([&
            & 2.5_sp,  -1.23_sp,  0.31_sp, &
            &-3.37_sp,  1.5_sp,  -0.29_sp, &
            & 0.21_sp,  1.34_sp, -2.5_sp,  &
            &-1.5_sp,   0.5_sp,   3.5_sp], [3,NSWITCH])
        ! over 2*OFFSET a continuous gather moves by 2*OFFSET times its derivative, and its derivative by at
        ! most 2*OFFSET times the spline's second differences (1, -2, 1 per axis) of the field: ratios to
        ! these bounds stay near one or below it; the KB stencil's jump is a hundred times the first
        real(dp), parameter :: VALUE_RATIO_TOL = 2._dp, GRADIENT_RATIO_TOL = 1._dp
        complex  :: cmat(BOXPD/2+1,BOXPD,BOXPD)
        complex  :: fused_gradient(3), fused_value, oracle_gradient(3), oracle_value
        complex  :: below_value, above_value, below_gradient(3), above_gradient(3)
        real(sp) :: derivatives(WDIM,WDIM,WDIM,3), weights(WDIM,WDIM,WDIM), loc(3)
        real(sp) :: w1(WDIM,3), dw1(WDIM,3), d
        real(dp) :: max_gradient_error, max_value_error, max_value_ratio, max_gradient_ratio, tolerance, scale
        integer  :: i, j, k, icase, axis, i0(3), wrap(-BOXPD-2:BOXPD+2)
        logical  :: fused_inside, oracle_inside, inside_below, inside_above

        ! An asymmetric complex field exposes axis-order, wrapping, and Friedel
        ! conjugation errors that a symmetric fixture could hide.
        do k = 1, BOXPD
            do j = 1, BOXPD
                do i = 1, BOXPD/2+1
                    cmat(i,j,k) = cmplx(real(100*i+3*j+k), real(-2*i+j-4*k))
                enddo
            enddo
        enddo
        do i = lbound(wrap,1), ubound(wrap,1)
            wrap(i) = modulo(i+BOXPD/2,BOXPD)-BOXPD/2
        enddo
        ! The two paths form the single-precision weights by different formulas and sum in different orders
        ! (per tap; per axis), a few ulp each, over 27 taps of coefficients up to the field's largest: errors
        ! in units of that coefficient
        scale     = maxval(abs(cmplx(cmat, kind=dp)))
        tolerance = 32._dp*real(epsilon(1._sp),dp)
        max_value_error = 0._dp
        max_gradient_error = 0._dp
        do icase = 1, NCASES
            loc = LOCS(:,icase)
            i0  = nint(loc) - 1
            ! the quadratic B-spline at each tap's distance d: 3/4 - d^2 inside 1/2, (|d| - 3/2)^2/2 to 3/2
            do axis = 1, 3
                do i = 1, WDIM
                    d = real(i0(axis) + i - 1) - loc(axis)
                    if( abs(d) <= 0.5_sp )then
                        w1(i,axis)  = 0.75_sp - d*d
                        dw1(i,axis) = 2._sp*d
                    else
                        w1(i,axis)  = 0.5_sp*(abs(d) - 1.5_sp)**2
                        dw1(i,axis) = -sign(1._sp, d)*(abs(d) - 1.5_sp)
                    endif
                enddo
            enddo
            do k = 1, WDIM
                do j = 1, WDIM
                    do i = 1, WDIM
                        weights(i,j,k)       = w1(i,1)*w1(j,2)*w1(k,3)
                        derivatives(i,j,k,1) = dw1(i,1)*w1(j,2)*w1(k,3)
                        derivatives(i,j,k,2) = w1(i,1)*dw1(j,2)*w1(k,3)
                        derivatives(i,j,k,3) = w1(i,1)*w1(j,2)*dw1(k,3)
                    enddo
                enddo
            enddo
            oracle_inside = .not.(any(i0 < lbound(wrap,1)) .or. any(i0+WDIM-1 > ubound(wrap,1)))
            oracle_value = cmplx(0.,0.)
            oracle_gradient = cmplx(0.,0.)
            if( oracle_inside ) call gather_packed_window_grad(cmat,lbound(wrap,1),wrap,i0, &
                &weights,derivatives,oracle_value,oracle_gradient)
            call gather_packed_bspline3_window_grad(cmat,lbound(wrap,1),wrap,loc,fused_value,fused_gradient,fused_inside)
            call assert_true(fused_inside .eqv. oracle_inside, &
                &'fused B-spline gather changed the wrap-table support decision')
            call assert_true(complex_is_finite(fused_value) .and. complex_vector_is_finite(fused_gradient), &
                &'fused B-spline gather returned a non-finite value or derivative')
            max_value_error    = max(max_value_error, real(abs(fused_value - oracle_value),dp)/scale)
            max_gradient_error = max(max_gradient_error, real(maxval(abs(fused_gradient - oracle_gradient)),dp)/scale)
        enddo
        call assert_true(max_value_error <= tolerance, &
            &'fused B-spline gather value differs from the generic gather with the B-spline stencil')
        call assert_true(max_gradient_error <= tolerance, &
            &'fused B-spline gather derivative differs from the generic gather with the B-spline stencil')
        ! continuity across stencil switches
        max_value_ratio    = 0._dp
        max_gradient_ratio = 0._dp
        do icase = 1, NSWITCH
            do axis = 1, 3
                if( abs(SWITCHES(axis,icase) - real(nint(SWITCHES(axis,icase)),sp)) /= 0.5_sp ) cycle
                loc = SWITCHES(:,icase)
                loc(axis) = loc(axis) - OFFSET
                call gather_packed_bspline3_window_grad(cmat,lbound(wrap,1),wrap,loc,below_value,below_gradient,inside_below)
                loc(axis) = loc(axis) + 2._sp*OFFSET
                call gather_packed_bspline3_window_grad(cmat,lbound(wrap,1),wrap,loc,above_value,above_gradient,inside_above)
                call assert_true(inside_below .and. inside_above, 'B-spline switch probe left the wrap table')
                max_value_ratio = max(max_value_ratio, real(abs(above_value - below_value),dp)/&
                    &(2._dp*real(OFFSET,dp)*real(max(abs(below_gradient(axis)), abs(above_gradient(axis))),dp)))
                max_gradient_ratio = max(max_gradient_ratio, real(maxval(abs(above_gradient - below_gradient)),dp)/&
                    &(2._dp*real(OFFSET,dp)*4._dp*scale))
            enddo
        enddo
        write(*,'(a,4(es14.6,1x))') 'CARTESIAN_FOURIER_BSPLINE fused value/derivative error, switch value/derivative ratio: ', &
            &max_value_error, max_gradient_error, max_value_ratio, max_gradient_ratio
        call assert_true(max_value_ratio <= VALUE_RATIO_TOL .and. max_gradient_ratio <= GRADIENT_RATIO_TOL, &
            &'the B-spline gather is discontinuous across a stencil switch')
    end subroutine test_fused_bspline3_gather_oracle

    !> The B-spline gather over many points in one call against the same gather one point at a time, value for value:
    !! signs, periodic edges, both sides of stencil switches, an integer location, a dense run of locations, and the
    !! support decision with one point off the wrap table
    subroutine test_array_bspline3_gather()
        integer,  parameter :: NFIX = 8, NRUN = 40, N = NFIX + NRUN
        real(sp), parameter :: OFFSET = 1.e-4_sp
        real(sp), parameter :: LOCS(3,NFIX) = reshape([&
            & 2.17_sp,       -1.23_sp,  0.31_sp, &
            &-3.37_sp,        2.18_sp, -0.29_sp, &
            & 7.45_sp,       -7.49_sp,  6.20_sp, &
            & 0.5_sp-OFFSET,  1.20_sp, -2.10_sp, &
            & 0.5_sp+OFFSET,  1.20_sp, -2.10_sp, &
            &-0.5_sp-OFFSET, -1.20_sp,  2.10_sp, &
            &-0.5_sp+OFFSET, -1.20_sp,  2.10_sp, &
            & 0.00_sp,        1.00_sp, -2.00_sp], [3,NFIX])
        complex  :: cmat(BOXPD/2+1,BOXPD,BOXPD), point_value, point_gradient(3)
        complex  :: values(N), dx(N), dy(N), dz(N)
        real(sp) :: locx(N), locy(N), locz(N)
        integer  :: i, j, k, wrap(-BOXPD-2:BOXPD+2), ndiff
        logical  :: inside, point_inside
        do k = 1, BOXPD
            do j = 1, BOXPD
                do i = 1, BOXPD/2+1
                    cmat(i,j,k) = cmplx(real(100*i+3*j+k), real(-2*i+j-4*k))
                enddo
            enddo
        enddo
        do i = lbound(wrap,1), ubound(wrap,1)
            wrap(i) = modulo(i+BOXPD/2,BOXPD)-BOXPD/2
        enddo
        locx(1:NFIX) = LOCS(1,:)
        locy(1:NFIX) = LOCS(2,:)
        locz(1:NFIX) = LOCS(3,:)
        ! a run along a rotated line, as a plane's pixels sample the reference
        do i = 1, NRUN
            locx(NFIX+i) = -7.3_sp + 0.37_sp*real(i)
            locy(NFIX+i) =  5.1_sp - 0.29_sp*real(i)
            locz(NFIX+i) = -2.2_sp + 0.13_sp*real(i)
        enddo
        call gather_packed_bspline3_window_grad_n(cmat, lbound(wrap,1), wrap, N, locx, locy, locz, values, dx, dy, dz, inside)
        call assert_true(inside, 'the array B-spline gather finds every location inside the wrap table')
        ndiff = 0
        do i = 1, N
            call gather_packed_bspline3_window_grad(cmat, lbound(wrap,1), wrap, [locx(i), locy(i), locz(i)], point_value,&
                &point_gradient, point_inside)
            if( values(i) /= point_value .or. dx(i) /= point_gradient(1) .or. dy(i) /= point_gradient(2) .or.&
                &dz(i) /= point_gradient(3) ) ndiff = ndiff + 1
        enddo
        call assert_int(0, ndiff, 'the B-spline gather over many points equals it point by point, value for value')
        ! one location off the table: the support decision and its zero entries
        locx(NFIX+1) = 20._sp
        call gather_packed_bspline3_window_grad_n(cmat, lbound(wrap,1), wrap, N, locx, locy, locz, values, dx, dy, dz, inside)
        call assert_true(.not. inside, 'the array B-spline gather reports a location off the wrap table')
        call assert_true(values(NFIX+1) == cmplx(0.,0.) .and. dx(NFIX+1) == cmplx(0.,0.), &
            &'the array B-spline gather gives zeros off the wrap table')
    end subroutine test_array_bspline3_gather

    !> A constant has zero derivative; adding a representable real offset preserves every stencil difference.
    subroutine test_bspline3_constant_offset()
        integer,  parameter :: NLOCS = 7
        real(sp), parameter :: LEVELS(3) = [3.1e-6_sp, 1._sp, 2.7e5_sp], BACKGROUND = 1048576._sp
        real(sp), parameter :: LOCS(3,NLOCS) = reshape([&
            & 2.17_sp, -1.23_sp,  0.31_sp, &
            &-3.37_sp,  2.18_sp, -0.29_sp, &
            & 7.45_sp, -7.49_sp,  6.20_sp, &
            & 0.4999_sp, 1.20_sp, -2.10_sp, &
            & 0.5001_sp, 1.20_sp, -2.10_sp, &
            &-0.5001_sp,-1.20_sp,  2.10_sp, &
            & 0.00_sp,  1.00_sp, -2.00_sp], [3,NLOCS])
        complex :: cmat(BOXPD/2+1,BOXPD,BOXPD), shifted(BOXPD/2+1,BOXPD,BOXPD)
        complex :: value, gradient(3), shifted_value, shifted_gradient(3)
        integer :: i, j, k, ilevel, iloc, wrap(-BOXPD-2:BOXPD+2)
        logical :: inside, shifted_inside
        do i = lbound(wrap,1), ubound(wrap,1)
            wrap(i) = modulo(i+BOXPD/2,BOXPD)-BOXPD/2
        enddo
        do ilevel = 1, size(LEVELS)
            cmat = cmplx(LEVELS(ilevel),0._sp)
            do iloc = 1, NLOCS
                call gather_packed_bspline3_window_grad(cmat,lbound(wrap,1),wrap,LOCS(:,iloc),value,gradient,inside)
                call assert_true(inside, 'the constant B-spline fixture is inside the wrap table')
                call assert_true(value == cmplx(LEVELS(ilevel),0._sp), 'the B-spline gather preserves a constant exactly')
                call assert_true(all(gradient == cmplx(0._sp,0._sp)), 'a constant B-spline field has exactly zero gradient')
            enddo
        enddo
        ! Integer coefficients retain their differences exactly after adding BACKGROUND, including Friedel mates.
        do k = 1, BOXPD
            do j = 1, BOXPD
                do i = 1, BOXPD/2+1
                    cmat(i,j,k) = cmplx(real(100*i+3*j+k),real(-2*i+j-4*k))
                enddo
            enddo
        enddo
        shifted = cmat + BACKGROUND
        do iloc = 1, NLOCS
            call gather_packed_bspline3_window_grad(cmat,lbound(wrap,1),wrap,LOCS(:,iloc),value,gradient,inside)
            call gather_packed_bspline3_window_grad(shifted,lbound(wrap,1),wrap,LOCS(:,iloc),&
                &shifted_value,shifted_gradient,shifted_inside)
            call assert_true(inside .and. shifted_inside, 'both offset B-spline fixtures are inside the wrap table')
            call assert_true(all(gradient == shifted_gradient), 'a common real offset leaves the B-spline gradient unchanged')
            call assert_true(abs(shifted_value - value - BACKGROUND) <= spacing(BACKGROUND),&
                &'a common real offset is restored to the B-spline value within one ulp')
        enddo
    end subroutine test_bspline3_constant_offset

    !> Report whether all real and imaginary vector components are finite.
    pure logical function complex_vector_is_finite(values) result(finite)
        complex, intent(in) :: values(:)
        finite = all(ieee_is_finite(real(values))) .and. all(ieee_is_finite(aimag(values)))
    end function complex_vector_is_finite

    !> Report whether both components of one complex value are finite.
    pure logical function complex_is_finite(value) result(finite)
        complex, intent(in) :: value
        finite = ieee_is_finite(real(value)) .and. ieee_is_finite(aimag(value))
    end function complex_is_finite

    !> Verify the executed fast KB polynomial and its derivative, and the stencil switch.
    subroutine run_kb_derivative()
        type(kbinterpol) :: kbwin
        integer          :: iwinsz, wdim

        kbwin  = kbinterpol(KBWINSZ, KBALPHA)
        iwinsz = ceiling(KBWINSZ - 0.5_sp)
        wdim   = 2 * iwinsz + 1
        call assert_true(wdim == 3, 'KB derivative test requires the standard three-tap stencil')

        call test_fast_polynomial(kbwin)
        call test_stencil_switch(kbwin, iwinsz, wdim)
    end subroutine run_kb_derivative

    !> Compare the fast polynomial derivative with fixed-cell finite differences.
    subroutine test_fast_polynomial(kbwin)
        type(kbinterpol), intent(in) :: kbwin
        real(dp) :: ideal_deriv, ideal_value, max_ideal_deriv_error
        real(dp) :: max_ideal_value_error, max_fd_error, xdp
        real(sp) :: derivative, fd_derivative, outside_derivative, outside_value
        real(sp) :: value, value_minus, value_plus, x
        logical  :: values_match
        integer  :: i

        values_match = .true.
        do i = 0, N_VALUE_SAMPLES - 1
            x = -1.6_sp + 3.2_sp * real(i,sp) / real(N_VALUE_SAMPLES-1,sp)
            call kbwin%apod_fast_value_deriv(x, value, derivative)
            values_match = values_match .and. value == kbwin%apod_fast(x)
            call assert_true(ieee_is_finite(value) .and. ieee_is_finite(derivative), &
                &'joint fast KB evaluator returned a non-finite value')
        enddo
        call assert_true(values_match, 'joint fast KB value is not bit-identical to apod_fast')

        max_fd_error = 0._dp
        do i = 0, 6
            x = FD_POINTS(i+1)
            call kbwin%apod_fast_value_deriv(x, value, derivative)
            value_plus  = kbwin%apod_fast(x + FD_STEP)
            value_minus = kbwin%apod_fast(x - FD_STEP)
            fd_derivative = (value_plus - value_minus) / (2._sp * FD_STEP)
            max_fd_error = max(max_fd_error, abs(real(fd_derivative-derivative,dp)))
        enddo
        call assert_true(max_fd_error < 1.5e-3_dp, &
            &'fast KB analytic derivative disagrees with fixed-support finite differences')

        max_ideal_value_error = 0._dp
        max_ideal_deriv_error = 0._dp
        do i = 0, N_IDEAL_SAMPLES - 1
            xdp = -1.4_dp + 2.8_dp * real(i,dp) / real(N_IDEAL_SAMPLES-1,dp)
            x   = real(xdp,sp)
            call kbwin%apod_fast_value_deriv(x, value, derivative)
            call ideal_kb_reference(xdp, ideal_value, ideal_deriv)
            max_ideal_value_error = max(max_ideal_value_error, abs(real(value,dp)-ideal_value))
            max_ideal_deriv_error = max(max_ideal_deriv_error, abs(real(derivative,dp)-ideal_deriv))
        enddo
        call assert_true(max_ideal_value_error < 1.e-4_dp, &
            &'fast KB value differs excessively from the ideal Bessel reference')
        call assert_true(max_ideal_deriv_error < 2.e-4_dp, &
            &'fast KB derivative differs excessively from the ideal Bessel reference')

        call kbwin%apod_fast_value_deriv(KBWINSZ, value, derivative)
        call kbwin%apod_fast_value_deriv(KBWINSZ+SWITCH_OFFSET, outside_value, outside_derivative)
        call assert_true(value > 0._sp, 'fast KB endpoint should be nonzero inside hard support')
        call assert_true(outside_value == 0._sp .and. outside_derivative == 0._sp, &
            &'fast KB value and derivative should be zero outside hard support')

        write(*,'(a,3(es14.6,1x))') 'CARTESIAN_FOURIER_KB fast fd/ideal-value/ideal-derivative max abs: ', &
            &max_fd_error, max_ideal_value_error, max_ideal_deriv_error
        write(*,'(a,3(es14.6,1x))') 'CARTESIAN_FOURIER_KB support inside-value/inside-derivative/outside-value: ', &
            &real(value,dp), real(derivative,dp), real(outside_value,dp)
    end subroutine test_fast_polynomial

    !> Measure the discontinuity when nearest-grid stencil ownership changes.
    subroutine test_stencil_switch(kbwin, iwinsz, wdim)
        type(kbinterpol), intent(in) :: kbwin
        integer,          intent(in) :: iwinsz, wdim
        real(sp) :: loc_left(3), loc_right(3)
        real(sp) :: w_left(wdim,wdim,wdim), w_right(wdim,wdim,wdim)
        real(dp) :: jump, value_left, value_right
        integer  :: i0_left(3), i0_right(3)

        loc_left  = [0.5_sp-SWITCH_OFFSET, 0.13_sp, -0.21_sp]
        loc_right = [0.5_sp+SWITCH_OFFSET, 0.13_sp, -0.21_sp]
        i0_left   = nint(loc_left)  - iwinsz
        i0_right  = nint(loc_right) - iwinsz
        call assert_true(all(i0_right == i0_left + [1,0,0]), &
            &'the two switch probes did not select adjacent x stencils')
        call kbwin%apod_mat_3d_fast(loc_left,  iwinsz, wdim, w_left)
        call kbwin%apod_mat_3d_fast(loc_right, iwinsz, wdim, w_right)

        value_left  = gather_synthetic_field(w_left, i0_left)
        value_right = gather_synthetic_field(w_right, i0_right)
        jump = value_right - value_left
        call assert_true(all(ieee_is_finite([value_left,value_right,jump])), &
            &'stencil-switch measurement produced a non-finite value')
        call assert_true(abs(jump) > 1.e-6_dp, &
            &'asymmetric synthetic field did not expose the expected stencil-switch jump')

        write(*,'(a,3(i0,1x),a,3(i0,1x))') 'CARTESIAN_FOURIER_KB switch i0 left/right: ', &
            &i0_left, '/ ', i0_right
        write(*,'(a,3(es14.6,1x))') 'CARTESIAN_FOURIER_KB switch left/right/jump: ', &
            &value_left, value_right, jump
    end subroutine test_stencil_switch

    !> Evaluate the ideal Bessel KB value and derivative only as an accuracy reference.
    pure subroutine ideal_kb_reference(x, value, derivative)
        real(dp), intent(in)  :: x
        real(dp), intent(out) :: value, derivative
        integer, parameter :: REFERENCE_DEGREE = 40
        real(dp) :: coeff(0:REFERENCE_DEGREE), dpdu, p, scale, u, width
        integer  :: k

        ! Independently generate a double-precision I0 power series rather than
        ! reusing the production's 15 stored single-precision coefficients.
        width    = 2._dp * real(KBWINSZ,dp)
        scale    = real(KB_BETA_KB15_A2,dp)**2 / 4._dp
        u        = 1._dp - (2._dp*x/width)**2
        coeff(0) = 1._dp
        do k = 1, REFERENCE_DEGREE
            coeff(k) = coeff(k-1) * scale / real(k*k,dp)
        enddo
        p    = coeff(REFERENCE_DEGREE)
        dpdu = 0._dp
        do k = REFERENCE_DEGREE-1, 0, -1
            dpdu = dpdu*u + p
            p    = p*u + coeff(k)
        enddo
        value      = p / width
        derivative = dpdu * (-8._dp*x/width**2) / width
    end subroutine ideal_kb_reference

    !> Gather the analytic synthetic field with one normalized KB stencil.
    pure real(dp) function gather_synthetic_field(weights, i0) result(value)
        real(sp), intent(in) :: weights(:,:,:)
        integer,  intent(in) :: i0(3)
        real(dp) :: sample
        integer  :: i, ix, iy, iz, j, k

        value = 0._dp
        do k = 1, size(weights,3)
            iz = i0(3) + k - 1
            do j = 1, size(weights,2)
                iy = i0(2) + j - 1
                do i = 1, size(weights,1)
                    ix = i0(1) + i - 1
                    sample = real(ix*ix,dp) + 0.3_dp*real(ix,dp) + &
                        &0.07_dp*real(iy,dp) - 0.11_dp*real(iz,dp)
                    value = value + real(weights(i,j,k),dp) * sample
                enddo
            enddo
        enddo
    end function gather_synthetic_field

    !> Compare each neutral operation with the pre-extraction algorithm.
    !! The hypothesis is behavioral parity after moving state-independent Cartesian
    !! operations out of PCG. Exact index operations must match bit for bit; the
    !! separable envelope may differ only by declared single-precision roundoff.
    subroutine run_neutral_extract()
        call test_centered_embed_crop()
        call test_centered_crop_envelope()
        call test_packed_gathers()
        call test_native_plane_extraction()
        write (*, '(a)') 'CONTINUOUS_3D_NEUTRAL_EXTRACT: PASS'
    end subroutine run_neutral_extract

    !> Verify exact centered indices and the embed/crop adjoint pair.
    subroutine test_centered_embed_crop()
        real, allocatable :: legacy_crop(:, :, :), legacy_embed(:, :, :)
        real, allocatable :: neutral_crop(:, :, :), neutral_embed(:, :, :)
        real    :: native(BOX, BOX, BOX), arbitrary_padded(BOXPD, BOXPD, BOXPD)
        integer :: i, j, k

        do k = 1, BOX
            do j = 1, BOX
                do i = 1, BOX
                    native(i, j, k) = real(100*i + 10*j + k)
                end do
            end do
        end do
        do k = 1, BOXPD
            do j = 1, BOXPD
                do i = 1, BOXPD
                    arbitrary_padded(i, j, k) = real(10000*i + 100*j + k)
                end do
            end do
        end do

        neutral_embed = center_embed_real3d(native, BOXPD)
        legacy_embed = legacy_center_embed(native, BOXPD)
        call assert_true(all(neutral_embed == legacy_embed), &
            &'neutral centered embed changed an index or value')
        neutral_crop = center_crop_real3d(neutral_embed, BOX)
        call assert_true(all(neutral_crop == native), &
            &'neutral crop did not invert the centered embed')
        neutral_crop = center_crop_real3d(arbitrary_padded, BOX)
        legacy_crop = legacy_center_crop(arbitrary_padded, BOX)
        call assert_true(all(neutral_crop == legacy_crop), &
            &'neutral centered crop changed an index or value')

        write (*, '(a)') 'CONTINUOUS_3D_NEUTRAL centered embed/crop: exact'
    end subroutine test_centered_embed_crop

    !> Verify padded-period native factors and the PCG 3-D envelope (build_env's: the lattice's
    !! deposition envelope normalised at the centre, its inverse the product of the inverse factors).
    subroutine test_centered_crop_envelope()
        class(rec_lattice), allocatable :: lat
        real,               allocatable :: env_padded(:), inv1d(:), legacy_inv1d(:)
        real,               allocatable :: legacy_env3(:, :, :), legacy_invenv3(:, :, :)
        real,               allocatable :: rec_env(:, :, :), rec_invenv(:, :, :)
        type(kbinterpol) :: kbwin
        real             :: center_value, max_env_error, max_factor_error, max_invenv_error
        integer          :: i, j, k, offset

        kbwin = kbinterpol(KBWINSZ, KBALPHA)
        call kb_stencil_envelope_1d(kbwin, BOXPD, env_padded)
        call kb_stencil_centered_crop_inv_envelope_1d(kbwin, BOXPD, BOX, inv1d)
        offset = (BOXPD - BOX)/2
        allocate (legacy_inv1d(BOX), source=0.0)
        do i = 1, BOX
            if (abs(env_padded(offset + i)) >= 1.e-8) legacy_inv1d(i) = 1.0/env_padded(offset + i)
        end do
        max_factor_error = maxval(abs(inv1d - legacy_inv1d))
        call assert_true(max_factor_error == 0.0, &
            &'centered-crop inverse-envelope factors changed the old calculation')

        allocate (legacy_env3(BOX, BOX, BOX), legacy_invenv3(BOX, BOX, BOX))
        ! The 3-D KB envelope is the separable product E(i,j,k)=e(i)e(j)e(k).
        do k = 1, BOX
            do j = 1, BOX
                do i = 1, BOX
                    legacy_env3(i, j, k) = env_padded(offset + i)*env_padded(offset + j)*env_padded(offset + k)
                end do
            end do
        end do
        center_value = legacy_env3(BOX/2 + 1, BOX/2 + 1, BOX/2 + 1)
        if (abs(center_value) < 1.e-8) center_value = 1.0
        legacy_env3 = legacy_env3/center_value
        legacy_invenv3 = 1.0
        ! Guard the reciprocal so unsupported envelope values cannot amplify noise.
        where (abs(legacy_env3) < 1.e-8)
            legacy_invenv3 = 0.0
        elsewhere
            legacy_invenv3 = 1.0/legacy_env3
        end where

        allocate(lat)
        call lat%new_lattice(BOX, 1.0)
        rec_env = lat%native_deposition_envelope()
        rec_env = rec_env/rec_env(BOX/2 + 1, BOX/2 + 1, BOX/2 + 1)
        allocate (rec_invenv(BOX, BOX, BOX))
        do k = 1, BOX
            do j = 1, BOX
                do i = 1, BOX
                    rec_invenv(i, j, k) = inv1d(i)*inv1d(j)*inv1d(k)
                end do
            end do
        end do
        max_env_error = maxval(abs(rec_env - legacy_env3))
        max_invenv_error = maxval(abs(rec_invenv - legacy_invenv3)/max(1.0, abs(legacy_invenv3)))
        call assert_true(max_env_error <= ENVELOPE_TOL, &
            &'PCG envelope changed after the neutral extraction')
        call assert_true(max_invenv_error <= ENVELOPE_TOL, &
            &'PCG inverse envelope changed beyond single-precision roundoff')

        write (*, '(a,3(es14.6,1x))') 'CONTINUOUS_3D_NEUTRAL factor/env-abs/invenv-rel max: ', &
            &max_factor_error, max_env_error, max_invenv_error
        call lat%kill_lattice
        deallocate(lat)
    end subroutine test_centered_crop_envelope

    !> Verify the 27-tap order, packed/Friedel map, and negative wrap-table bound.
    subroutine test_packed_gathers()
        complex :: cmat(BOXPD/2 + 1, BOXPD, BOXPD)
        complex :: legacy_gradient(3), legacy_value, neutral_gradient(3), neutral_value
        complex :: neutral_value_only
        real    :: dw(WDIM, WDIM, WDIM, 3), w(WDIM, WDIM, WDIM)
        integer :: i, j, k, axis, i0(3), wrap(-BOXPD - 2:BOXPD + 2)

        do k = 1, BOXPD
            do j = 1, BOXPD
                do i = 1, BOXPD/2 + 1
                    cmat(i, j, k) = cmplx(real(100*i + 3*j + k), real(-2*i + j - 4*k))
                end do
            end do
        end do
        do i = lbound(wrap, 1), ubound(wrap, 1)
            wrap(i) = modulo(i + BOXPD/2, BOXPD) - BOXPD/2
        end do
        do k = 1, WDIM
            do j = 1, WDIM
                do i = 1, WDIM
                    w(i, j, k) = real(i + 2*j + 3*k)/324.0
                    do axis = 1, 3
                        dw(i, j, k, axis) = real((i - axis)*(j + axis) - k)/1000.0
                    end do
                end do
            end do
        end do
        i0 = [-9, 6, -2]

        ! Compare the identical 27-tap sum and its three spatial derivatives.
        neutral_value_only = gather_packed_window(cmat, lbound(wrap, 1), wrap, i0, w)
        call gather_packed_window_grad(cmat, lbound(wrap, 1), wrap, i0, w, dw, &
            &neutral_value, neutral_gradient)
        call legacy_packed_gather(cmat, lbound(wrap, 1), wrap, i0, w, dw, &
            &legacy_value, legacy_gradient)
        call assert_true(neutral_value_only == legacy_value .and. neutral_value == legacy_value, &
            &'neutral packed value gather changed the old traversal')
        call assert_true(all(neutral_gradient == legacy_gradient), &
            &'neutral packed gradient gather changed the old traversal')

        write (*, '(a,i0,a,i0)') 'CONTINUOUS_3D_NEUTRAL packed gather wrap bounds: ', &
            &lbound(wrap, 1), ':', ubound(wrap, 1)
    end subroutine test_packed_gathers

    !> Verify the neutral extraction against old code.
    subroutine test_native_plane_extraction()
        complex, allocatable :: legacy_plane(:, :), neutral_plane(:, :)
        type(image) :: img2d
        real        :: pixels(BOX, BOX, 1)
        integer     :: i, j, lims2(2, 2), sqlp

        do j = 1, BOX
            do i = 1, BOX
                pixels(i, j, 1) = real(3*i*i + 5*j + 2*i*j)
            end do
        end do
        call img2d%new([BOX, BOX, 1], 1.0)
        call img2d%set_rmat(pixels, .false.)
        call img2d%fft()
        ! the PCG plane disk: both signs of h, radius box/2
        lims2(1, :) = [-BOX/2, BOX/2]
        lims2(2, :) = [-BOX/2, BOX/2]
        sqlp = (BOX/2)**2
        neutral_plane = extract_native_fourier_plane(img2d, lims2, sqlp)
        legacy_plane = legacy_native_plane(img2d, lims2, sqlp)
        call assert_true(all(neutral_plane == legacy_plane), &
            &'neutral native-plane extraction changed the old result')

        write (*, '(a)') 'CONTINUOUS_3D_NEUTRAL native plane: exact'
        call img2d%kill
    end subroutine test_native_plane_extraction

    !> Pre-extraction centered embedding retained as a direct comparison oracle.
    function legacy_center_embed(native, padded_box) result(padded)
        real,    intent(in) :: native(:, :, :)
        integer, intent(in) :: padded_box
        real, allocatable :: padded(:, :, :)
        integer :: native_box, offset
        native_box = size(native, 1)
        offset = (padded_box - native_box)/2
        allocate (padded(padded_box, padded_box, padded_box), source=0.0)
        padded(offset + 1:offset + native_box, offset + 1:offset + native_box, &
            &offset + 1:offset + native_box) = native
    end function legacy_center_embed

    !> Pre-extraction centered crop retained as a direct comparison oracle.
    function legacy_center_crop(padded, native_box) result(native)
        real,    intent(in) :: padded(:, :, :)
        integer, intent(in) :: native_box
        real, allocatable :: native(:, :, :)
        integer :: offset
        offset = (size(padded, 1) - native_box)/2
        allocate (native(native_box, native_box, native_box), &
            &source=padded(offset + 1:offset + native_box, offset + 1:offset + native_box, &
            &offset + 1:offset + native_box))
    end function legacy_center_crop

    !> Pre-extraction packed gather retained as a direct comparison oracle.
    pure subroutine legacy_packed_gather(cmat, wrap_lower, wrap, i0, w, dw, value, gradient)
        complex, intent(in)  :: cmat(:, :, :)
        integer, intent(in)  :: wrap_lower, wrap(wrap_lower:), i0(3)
        real,    intent(in)  :: w(:, :, :), dw(:, :, :, :)
        complex, intent(out) :: value, gradient(3)
        complex :: fcomp
        integer :: di, dj, dk, hh, kk, mm, ph, pk, pm, ny, nz
        ny = size(cmat, 2)
        nz = size(cmat, 3)
        value = cmplx(0., 0.)
        gradient = cmplx(0., 0.)
        do dk = 1, size(w, 3)
            mm = wrap(i0(3) + dk - 1)
            do dj = 1, size(w, 2)
                kk = wrap(i0(2) + dj - 1)
                do di = 1, size(w, 1)
                    hh = wrap(i0(1) + di - 1)
                    if (hh >= 0) then
                        ph = hh + 1
                        pk = kk + 1; if (kk < 0) pk = pk + ny
                        pm = mm + 1; if (mm < 0) pm = pm + nz
                        fcomp = cmat(ph, pk, pm)
                    else
                        ph = -hh + 1
                        pk = -kk + 1; if (-kk < 0) pk = pk + ny
                        pm = -mm + 1; if (-mm < 0) pm = pm + nz
                        fcomp = conjg(cmat(ph, pk, pm))
                    end if
                    value = value + w(di, dj, dk)*fcomp
                    gradient = gradient + dw(di, dj, dk, :)*fcomp
                end do
            end do
        end do
    end subroutine legacy_packed_gather

    !> Pre-extraction native-plane loop retained as a direct comparison oracle.
    function legacy_native_plane(img2d, lims2, sqlp) result(plane)
        class(image), intent(in) :: img2d
        integer,      intent(in) :: lims2(2, 2), sqlp
        complex :: plane(lims2(1, 1):lims2(1, 2), lims2(2, 1):lims2(2, 2))
        integer :: h, k, phys(3)
        plane = cmplx(0., 0.)
        do k = lims2(2, 1), lims2(2, 2)
            do h = lims2(1, 1), lims2(1, 2)
                if (h*h + k*k > sqlp) cycle
                phys = img2d%comp_addr_phys(h, k, 0)
                plane(h, k) = img2d%get_fcomp([h, k, 0], phys)
            end do
        end do
    end function legacy_native_plane

end module simple_cartesian_fourier_tester
