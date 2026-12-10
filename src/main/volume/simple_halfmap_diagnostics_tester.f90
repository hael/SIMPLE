!@descr: the iteration's mask-corrected FSC against phase_rand_fsc, its mask selection, seed, guard and the curve's record
module simple_halfmap_diagnostics_tester
use iso_fortran_env,            only: int64
use simple_string,              only: string
use simple_image,               only: image
use simple_defs,                only: dp, PI
use simple_fsc,                 only: phase_rand_fsc
use simple_defs_fsc,            only: FSC_PHASE_SEED, FSC_CORR_PHASE_RANDOMIZATION
use simple_estimate_ssnr,       only: get_resolution
use simple_halfmap_diagnostics, only: halfmap_diagnostics_result, evaluate_halfmap_pair, correct_iteration_fsc, &
    &certify_spherical_fsc, spherical_fsc_valid, iteration_fsc_convention, fsc_conventions_match
use simple_test_utils,          only: assert_true, assert_false, assert_real, assert_int, assert_char, enter_fixture, &
    &leave_fixture, tests_failed
implicit none
private
public :: run_all_halfmap_diagnostics_tests
! named apart from the record's fields, which the record test declares as locals
integer, parameter :: FIX_BOX = 48, NSH = FIX_BOX/2, ITER = 3
real,    parameter :: FIX_SMPD = 1., TOL = 2.e-6, FIX_DIAM = 20., FIX_RAD = 10.

contains

    subroutine run_all_halfmap_diagnostics_tests()
        class(image), allocatable :: even, odd, window, envelope, small
        type(halfmap_diagnostics_result) :: direct
        type(string)                     :: cwd_saved, fixture_root
        integer                          :: nfail_before
        write(*,'(A)') '**** running all iteration FSC correction tests ****'
        nfail_before = tests_failed
        call enter_fixture('tmp_iteration_fsc', cwd_saved, fixture_root)
        allocate(even, odd, window, envelope, small)
        call make_pair(even, odd)
        call soft_sphere(window,   [0., 0., 0.], 13., 4.)
        call soft_sphere(envelope, [3.,-2., 0.], 10., 3.)
        call soft_sphere(small,    [0., 0.,19.],  3., 2.)
        call evaluate_halfmap_pair(1, even, odd, direct, 'sphere', with_cfar=.false.)
        direct%cfar = 0.5
        call test_density_oracle(even, odd, window, direct)
        call test_nu_selection(even, odd, window, envelope, direct)
        call test_iteration_seed(even, odd, window, direct)
        call test_guard_invariant(even, odd, small, direct)
        call test_record_conventions()
        call test_convention_rules()
        call direct%kill
        call even%kill
        call odd%kill
        call window%kill
        call envelope%kill
        call small%kill
        deallocate(even, odd, window, envelope, small)
        call leave_fixture(cwd_saved, fixture_root, nfail_before)
    end subroutine run_all_halfmap_diagnostics_tests

    !> automsk=density: the installed curve, both resolutions and FSC MODE are those of phase_rand_fsc of the
    !! pair in the window with the iteration's seed; cFAR and the direct crossing stay
    subroutine test_density_oracle( even, odd, window, direct )
        class(image),                     intent(in) :: even, odd, window
        type(halfmap_diagnostics_result), intent(in) :: direct
        type(halfmap_diagnostics_result) :: diag
        real, allocatable :: c(:), t(:), n(:), u(:)
        real    :: r05, r0143
        integer :: onset, status
        logical :: warn
        write(*,'(A)') 'test_density_oracle'
        diag = direct
        call correct_iteration_fsc(diag, even, odd, 1, ITER, 'density', 'test window', density_window=window)
        call phase_rand_fsc(even, odd, window, 1, FSC_PHASE_SEED + int(ITER,int64), NSH, c, t, n, u, onset, status, warn)
        call assert_int(FSC_CORR_PHASE_RANDOMIZATION, status, 'the fixture takes the phase-randomization correction')
        call assert_real(0., maxval(abs(diag%fsc - c)), TOL, 'density: the curve is phase_rand_fsc of the pair in the window')
        call assert_true(maxval(abs(diag%fsc - direct%fsc)) > 1.e-3, 'density: the correction changes the direct curve')
        call assert_real(0., maxval(abs(u - direct%fsc)), TOL, 'the unmasked curve is the direct FSC of the same pair')
        call get_resolution(c, diag%res, r05, r0143)
        call assert_real(max(r05,   2.*FIX_SMPD), diag%res_fsc05,   1.e-6, 'density: FSC=0.5 of the corrected curve')
        call assert_real(max(r0143, 2.*FIX_SMPD), diag%res_fsc0143, 1.e-6, 'density: FSC=0.143 of the corrected curve')
        call assert_real(direct%res_fsc0143, diag%raw_res_fsc0143, 0., 'the direct FSC=0.143 resolution is kept')
        call assert_real(direct%cfar, diag%cfar, 0., 'cFAR stays the spherical pair''s')
        call assert_char('density', diag%fsc_mask, 'density: the curve records its mask')
        call assert_true(index(diag%fsc_mode, 'support=sphere; corrected in density mask (test window), onset ') == 1, &
            &'density: FSC MODE names the mask, its source and the onset')
        call assert_true(index(diag%fsc_mode, ', phase_randomization') > 0, 'density: FSC MODE names the outcome')
        call assert_true(diag%res_fsc0143 <= diag%raw_res_fsc0143 + 1.e-6, &
            &'density: the reported crossing is never coarser than the direct one')
        call diag%kill
    end subroutine test_density_oracle

    !> automsk=nu takes the nu envelope, not the density window; without an envelope the direct curve stays
    subroutine test_nu_selection( even, odd, window, envelope, direct )
        class(image),                     intent(in) :: even, odd, window, envelope
        type(halfmap_diagnostics_result), intent(in) :: direct
        type(halfmap_diagnostics_result) :: diag
        real, allocatable :: c(:), t(:), n(:), u(:), cw(:)
        integer :: onset, status
        logical :: warn
        write(*,'(A)') 'test_nu_selection'
        call phase_rand_fsc(even, odd, envelope, 1, FSC_PHASE_SEED + int(ITER,int64), NSH, c, t, n, u, onset, status, warn)
        call phase_rand_fsc(even, odd, window, 1, FSC_PHASE_SEED + int(ITER,int64), NSH, cw, t, n, u, onset, status, warn)
        call assert_true(maxval(abs(c - cw)) > 1.e-4, 'the two masks give different corrected curves')
        diag = direct
        call correct_iteration_fsc(diag, even, odd, 1, ITER, 'nu', 'test envelope', density_window=window, &
            &nu_envelope=envelope)
        call assert_real(0., maxval(abs(diag%fsc - c)), TOL, 'nu: the curve is phase_rand_fsc of the pair in the envelope')
        call assert_char('nu', diag%fsc_mask, 'nu: the curve records its mask')
        call assert_true(index(diag%fsc_mode, 'corrected in nu mask (test envelope)') > 0, 'nu: FSC MODE names the envelope')
        diag = direct
        call correct_iteration_fsc(diag, even, odd, 1, ITER, 'density', 'test window', density_window=window, &
            &nu_envelope=envelope)
        call assert_real(0., maxval(abs(diag%fsc - cw)), TOL, 'density takes the window when both masks exist')
        diag = direct
        call correct_iteration_fsc(diag, even, odd, 1, ITER, 'nu', '', density_window=window)
        call assert_real(0., maxval(abs(diag%fsc - direct%fsc)), 0., 'nu without an envelope: the direct curve stays')
        call assert_char('none', diag%fsc_mask, 'nu without an envelope: no mask is recorded')
        call assert_char(direct%fsc_mode, diag%fsc_mode, 'nu without an envelope: FSC MODE is the direct one')
        call assert_real(direct%res_fsc0143, diag%res_fsc0143, 0., 'nu without an envelope: the direct crossing')
        call diag%kill
    end subroutine test_nu_selection

    !> each iteration draws its own phases, reproducibly: the seed is FSC_PHASE_SEED plus the iteration
    subroutine test_iteration_seed( even, odd, window, direct )
        class(image),                     intent(in) :: even, odd, window
        type(halfmap_diagnostics_result), intent(in) :: direct
        type(halfmap_diagnostics_result) :: diag, again
        real, allocatable :: c(:), t(:), n(:), u(:), n_this(:)
        integer :: onset, status
        logical :: warn
        write(*,'(A)') 'test_iteration_seed'
        call phase_rand_fsc(even, odd, window, 1, FSC_PHASE_SEED + int(ITER,int64), NSH, c, t, n_this, u, onset, &
            &status, warn)
        call phase_rand_fsc(even, odd, window, 1, FSC_PHASE_SEED + int(ITER+1,int64), NSH, c, t, n, u, onset, status, warn)
        call assert_true(maxval(abs(n - n_this)) > 1.e-5, 'the next iteration draws other phases')
        diag  = direct
        again = direct
        call correct_iteration_fsc(diag,  even, odd, 1, ITER+1, 'density', 'test window', density_window=window)
        call correct_iteration_fsc(again, even, odd, 1, ITER+1, 'density', 'test window', density_window=window)
        call assert_real(0., maxval(abs(diag%fsc - c)), TOL, 'the next iteration''s curve is its own seed''s')
        call assert_real(0., maxval(abs(diag%fsc - again%fsc)), 0., 'an iteration''s correction repeats exactly')
        call diag%kill
        call again%kill
    end subroutine test_iteration_seed

    !> a mask over empty solvent: the scorer keeps the direct curve, recorded as the masked measurement's outcome,
    !! and the reported crossing is the direct one
    subroutine test_guard_invariant( even, odd, small, direct )
        class(image),                     intent(in) :: even, odd, small
        type(halfmap_diagnostics_result), intent(in) :: direct
        type(halfmap_diagnostics_result) :: diag
        write(*,'(A)') 'test_guard_invariant'
        diag = direct
        call correct_iteration_fsc(diag, even, odd, 1, ITER, 'density', 'solvent window', density_window=small)
        call assert_true(index(diag%fsc_mode, ', none_unmasked_finer') > 0, 'the guard is the logged outcome')
        call assert_char('density', diag%fsc_mask, 'a guarded measurement keeps its mask convention')
        call assert_real(0., maxval(abs(diag%fsc - direct%fsc)), 0., 'the guard installs the direct curve')
        call assert_true(diag%res_fsc0143 <= diag%raw_res_fsc0143 + 1.e-6, &
            &'guard: the reported crossing is never coarser than the direct one')
        call diag%kill
    end subroutine test_guard_invariant

    !> the record of the curve names the mask it was corrected in; the earlier records name none
    subroutine test_record_conventions()
        use simple_fileio,      only: arr2file, fopen, fclose
        use simple_file_digest, only: file_digest
        character(len=8), parameter :: CONVENTIONS(3) = [character(len=8) :: 'none', 'density', 'nu']
        type(string)     :: curve, record
        character(len=8) :: recorded, mask
        integer          :: i, unit, state, box, iteration
        integer(int64)   :: curve_digest
        real             :: smpd, diameter, radius, nu_handoff
        logical          :: valid
        namelist /sphere_pcg_v2/ state,box,smpd,diameter,radius,iteration,nu_handoff,curve_digest
        namelist /sphere_pcg_v3/ state,box,smpd,diameter,radius,iteration,nu_handoff,curve_digest,mask
        write(*,'(A)') 'test_record_conventions'
        curve  = 'record_fsc.bin'
        record = curve//'.sphere'
        call arr2file([(1. - real(i)/real(NSH), i=1,NSH)], curve)
        do i = 1,size(CONVENTIONS)
            call certify_spherical_fsc(curve, 1, FIX_BOX, FIX_SMPD, FIX_DIAM, ITER, FIX_RAD, CONVENTIONS(i))
            valid = spherical_fsc_valid(curve, 1, FIX_BOX, FIX_SMPD, FIX_DIAM, FIX_RAD, fsc_mask=recorded)
            call assert_true(valid, 'v3: the certified curve is valid')
            call assert_char(CONVENTIONS(i), recorded, 'v3: the record returns the mask it was corrected in')
        enddo
        state        = 1
        box          = FIX_BOX
        smpd         = FIX_SMPD
        diameter     = FIX_DIAM
        radius       = FIX_RAD
        iteration    = ITER
        nu_handoff   = 0.
        curve_digest = file_digest(curve)
        call fopen(unit, file=record, status='replace', action='write')
        write(unit, nml=sphere_pcg_v2)
        call fclose(unit)
        valid = spherical_fsc_valid(curve, 1, FIX_BOX, FIX_SMPD, FIX_DIAM, FIX_RAD, fsc_mask=recorded)
        call assert_true(valid .and. trim(recorded) == 'none', 'a v2 record is a direct measurement')
        call fopen(unit, file=record, status='replace', action='write')
        write(unit,'(A,1X,I0,1X,I0,3(1X,F12.6),1X,I0,1X,F8.3,1X,I0)') 'sphere-pcg-v1', state, box, smpd, &
            &diameter, radius, iteration, nu_handoff, curve_digest
        call fclose(unit)
        valid = spherical_fsc_valid(curve, 1, FIX_BOX, FIX_SMPD, FIX_DIAM, FIX_RAD, fsc_mask=recorded)
        call assert_true(valid .and. trim(recorded) == 'none', 'a v1 record is a direct measurement')
        mask = 'elliptic'
        call fopen(unit, file=record, status='replace', action='write')
        write(unit, nml=sphere_pcg_v3)
        call fclose(unit)
        valid = spherical_fsc_valid(curve, 1, FIX_BOX, FIX_SMPD, FIX_DIAM, FIX_RAD, fsc_mask=recorded)
        call assert_false(valid, 'a record of an unknown mask does not bind the curve')
        call assert_char('', recorded, 'an invalid record returns no mask')
        call certify_spherical_fsc(curve, 1, FIX_BOX, FIX_SMPD, FIX_DIAM, ITER, FIX_RAD, 'density')
        call arr2file([(0.5, i=1,NSH)], curve)
        valid = spherical_fsc_valid(curve, 1, FIX_BOX, FIX_SMPD, FIX_DIAM, FIX_RAD, fsc_mask=recorded)
        call assert_false(valid, 'a changed curve invalidates its record whatever its mask')
    end subroutine test_record_conventions

    !> what a run reuses: a recorded curve on its own mask convention; its own startup also takes a direct seed
    subroutine test_convention_rules()
        write(*,'(A)') 'test_convention_rules'
        call assert_char('none',    iteration_fsc_convention(.false., 'density'), 'envfsc=no measures directly')
        call assert_char('density', iteration_fsc_convention(.true.,  'density'), 'envfsc=yes under density')
        call assert_char('nu',      iteration_fsc_convention(.true.,  'nu'),      'envfsc=yes under nu')
        call assert_char('none',    iteration_fsc_convention(.true.,  'no'),      'no automask: no mask')
        call assert_true(fsc_conventions_match('density', 'density', .false.), 'density to density is reused')
        call assert_true(fsc_conventions_match('nu', 'nu', .false.), 'nu to nu is reused')
        call assert_true(fsc_conventions_match('none', 'none', .false.), 'direct to direct is reused')
        call assert_false(fsc_conventions_match('density', 'nu', .false.), 'density to nu is declined')
        call assert_false(fsc_conventions_match('nu', 'density', .false.), 'nu to density is declined')
        call assert_false(fsc_conventions_match('none', 'density', .false.), 'direct to masked is declined')
        call assert_false(fsc_conventions_match('density', 'none', .false.), 'a masked curve is declined by a direct run')
        call assert_true(fsc_conventions_match('none', 'nu', .true.), 'a startup takes its direct seed')
        call assert_false(fsc_conventions_match('density', 'none', .true.), 'a startup declines a masked curve when direct')
        call assert_false(fsc_conventions_match('density', 'nu', .true.), 'a startup declines another mask')
        call assert_false(fsc_conventions_match('', 'none', .true.), 'an unbound record is never reused')
    end subroutine test_convention_rules

    ! a band-limited particle in independent noise per half
    subroutine make_pair( even, odd )
        class(image), intent(inout) :: even, odd
        real, pointer :: ep(:,:,:), op(:,:,:)
        real    :: x, y, z, signal
        integer :: i, j, k
        call even%new([FIX_BOX,FIX_BOX,FIX_BOX], FIX_SMPD, wthreads=.false.)
        call odd%new([FIX_BOX,FIX_BOX,FIX_BOX],  FIX_SMPD, wthreads=.false.)
        call even%get_rmat_ptr(ep)
        call odd%get_rmat_ptr(op)
        do k = 1,FIX_BOX
            do j = 1,FIX_BOX
                do i = 1,FIX_BOX
                    x = real(i) - 0.5*real(FIX_BOX+1)
                    y = real(j) - 0.5*real(FIX_BOX+1)
                    z = real(k) - 0.5*real(FIX_BOX+1)
                    signal = 2.*exp(-(x*x+y*y+z*z)/36.) + exp(-((x-6.)**2+(y+3.)**2+z*z)/12.) + &
                        &2.*exp(-((x+5.)**2+(y-4.)**2+(z+2.)**2)/4.)
                    ep(i,j,k) = signal + 0.35*noise(i,j,k,17)
                    op(i,j,k) = signal + 0.35*noise(i,j,k,7919)
                enddo
            enddo
        enddo
    end subroutine make_pair

    ! a sphere of radius r about centre (voxels from the box centre) with a raised-cosine edge of width w
    subroutine soft_sphere( img, centre, r, w )
        class(image), intent(inout) :: img
        real,         intent(in)    :: centre(3), r, w
        real, pointer :: mp(:,:,:)
        real    :: d
        integer :: i, j, k
        call img%new([FIX_BOX,FIX_BOX,FIX_BOX], FIX_SMPD, wthreads=.false.)
        call img%get_rmat_ptr(mp)
        do k = 1,FIX_BOX
            do j = 1,FIX_BOX
                do i = 1,FIX_BOX
                    d = norm2([real(i),real(j),real(k)] - 0.5*real(FIX_BOX+1) - centre)
                    mp(i,j,k) = 0.
                    if( d < r )then
                        mp(i,j,k) = 1.
                    else if( d < r + w )then
                        mp(i,j,k) = 0.5*(1. + cos(PI*(d - r)/w))
                    endif
                enddo
            enddo
        enddo
    end subroutine soft_sphere

    pure real function noise( i, j, k, offset ) result( value )
        integer, intent(in) :: i, j, k, offset
        integer(int64) :: m
        m = modulo(104729_int64*i + 13007_int64*j + 8191_int64*k + 16381_int64*offset, 2147483647_int64)
        m = modulo(m*m + 104729_int64, 2147483647_int64)
        m = modulo(m*48271_int64, 2147483647_int64)
        value = real(real(m,dp)/2147483647._dp) - 0.5
    end function noise

end module simple_halfmap_diagnostics_tester
