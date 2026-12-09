!@descr: unit tests for geometry and undefined-energy handling in hybrid motion alignment
module simple_motion_align_hybrid_tester
use simple_type_defs,           only: CORRW_CRIT, UNIFORM_CRIT
use simple_parameters,          only: parameters
use simple_image,               only: image
use simple_ft_expanded,         only: ftexp_transfmat_init, ftexp_transfmat_kill
use simple_motion_align_hybrid, only: motion_align_hybrid
use simple_test_utils
implicit none
private
public :: run_all_motion_align_hybrid_tests

contains

    subroutine run_all_motion_align_hybrid_tests()
        write(*,'(A)') '**** running all motion alignment tests ****'
        call test_fitting_frame_threshold()
        call test_undefined_energy_tracks()
        call test_crop_units([160,94,1])
        call test_crop_units([94,160,1])
        call test_crop_units([4,2,1])
        call test_crop_units([160,2,1])
        call test_rectangular_tracks([160,94,1])
        call test_rectangular_tracks([94,160,1])
        call test_rectangular_tracks([96,96,1])
        call test_search_edges([96,24,1])
        call test_search_edges([24,96,1])
    end subroutine run_all_motion_align_hybrid_tests

    subroutine test_undefined_energy_tracks()
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        !$ use omp_lib,                    only: omp_get_max_threads, omp_set_num_threads
        class(parameters),          allocatable         :: params
        class(motion_align_hybrid), allocatable         :: aligner
        type(image),                allocatable, target :: frames(:)
        complex,                    pointer             :: cmat(:,:,:)
        real,                       allocatable         :: shifts(:,:), corrs(:), weights(:)
        type(image) :: base
        real        :: saved_shifts(4,2), saved_corrs(4), saved_weights(4), supplied(4)
        ! Allow SP FFT/reduction rounding in the mixed-signal threaded controls.
        real, parameter :: SHIFT_TOL = 2.e-5, CORR_TOL = 2.e-6
        integer :: icase, team, i
        !$ integer :: nthr_saved
        write(*,'(A)') 'test_undefined_energy_tracks'
        allocate(params,aligner,frames(4))
        params%hp = 16.
        params%lpstart = 8.
        params%lpstop = 5.
        params%trs = 4.
        params%scale_movies = 1.
        params%wcrit_enum = CORRW_CRIT
        call set_fixed_seed(20261130)
        call base%new([64,64,1], 1., wthreads=.false.)
        call base%gauran(0.,1.)
        call base%fft
        supplied = 0.25
        !$ nthr_saved = omp_get_max_threads()
        do icase = 1,7
            do team = 1,3,2
                !$ call omp_set_num_threads(team)
                do i = 1,4
                    call frames(i)%new([64,64,1], 1., wthreads=.false.)
                    call frames(i)%zero_and_flag_ft
                    if( icase == 2 .and. i == 2 ) call frames(i)%copy_fast(base)
                    if( icase == 3 .and. i > 1 ) call frames(i)%copy_fast(base)
                    if( icase == 6 .and. i < 4 ) call frames(i)%copy_fast(base)
                    if( icase == 7 ) call frames(i)%copy_fast(base)
                enddo
                if( icase == 6 ) call frames(3)%mul(-1.)
                if( icase == 7 )then
                    call frames(1)%get_cmat_ptr(cmat)
                    cmat = cmplx(ieee_value(0.,ieee_quiet_nan),0.)
                endif
                call ftexp_transfmat_init(frames(1), params%lpstop)
                call aligner%new(params, frames)
                call aligner%set_fixed_frame(2)
                call set_fixed_seed(20261130)
                call aligner%set_rand_init_shifts(icase == 5)
                call aligner%set_fitshifts(.true.)
                if( icase >= 4 .and. icase <= 6 )then
                    call aligner%align(frameweights=supplied)
                else
                    call aligner%align
                endif
                call aligner%get_opt_shifts(shifts)
                call aligner%get_corrs(corrs)
                call aligner%get_weights(weights)
                call assert_true(all(ieee_is_finite(shifts)) .and. all(ieee_is_finite(corrs)) &
                    &.and. all(ieee_is_finite(weights)), 'undefined movie pairs leave finite alignment state')
                call assert_true(ieee_is_finite(aligner%get_corr()), 'undefined movie pairs leave finite mean correlation')
                if( icase <= 2 .or. icase == 7 )then
                    call assert_true(all(shifts == 0.) .and. all(corrs == 0.) .and. all(weights == 0.), &
                        &'no measurable inter-frame signal retains zero starts and learns zero weights')
                endif
                if( icase == 3 )then
                    call assert_real(0., corrs(1), 0., 'blank frame among valid frames has zero score')
                    call assert_real(0., weights(1), 0., 'blank frame among valid frames has zero learned weight')
                    call assert_true(sum(weights(2:)) > 0., 'valid frames retain positive learned weights')
                endif
                if( icase == 4 .or. icase == 5 )then
                    call assert_true(all(corrs == 0.) .and. all(weights == supplied), &
                        &'undefined patch retains supplied weights and returns zero scores')
                    if( icase == 4 ) call assert_true(all(shifts == 0.), 'undefined patch retains zero starting shifts')
                endif
                if( team == 1 )then
                    saved_shifts = shifts
                    saved_corrs = corrs
                    saved_weights = weights
                else
                    call assert_true(maxval(abs(saved_shifts-shifts)) <= SHIFT_TOL &
                        &.and. maxval(abs(saved_corrs-corrs)) <= CORR_TOL &
                        &.and. maxval(abs(saved_weights-weights)) <= CORR_TOL, &
                        &'undefined-pair handling agrees with a forced three-thread team within SP rounding')
                endif
                call aligner%kill
                call ftexp_transfmat_kill
                do i = 1,4
                    call frames(i)%kill
                enddo
            enddo
        enddo
        !$ call omp_set_num_threads(nthr_saved)
        call base%kill
    end subroutine test_undefined_energy_tracks

    subroutine test_fitting_frame_threshold()
        integer,                    parameter           :: COUNTS(3) = [11,12,13]
        class(parameters),          allocatable         :: params
        class(motion_align_hybrid), allocatable         :: aligner
        type(image),                allocatable, target :: frames(:)
        real,                       allocatable         :: weights(:), found(:,:)
        type(image) :: base
        integer     :: icase, nframes, request, mode, i
        write(*,'(A)') 'test_fitting_frame_threshold'
        allocate(params,aligner)
        params%hp = 16.
        params%lpstart = 8.
        params%lpstop = 5.
        params%trs = 4.
        params%scale_movies = 1.
        params%wcrit_enum = UNIFORM_CRIT
        call set_fixed_seed(20261130)
        call base%new([64,64,1],1.,wthreads=.false.)
        call base%gauran(0.,1.)
        call base%fft
        do icase = 1,size(COUNTS)
            nframes = COUNTS(icase)
            allocate(frames(nframes),weights(nframes))
            weights = 1./real(nframes)
            do i = 1,nframes
                call frames(i)%copy(base)
            enddo
            do request = 1,2
                do mode = 1,2
                    call ftexp_transfmat_init(frames(1),params%lpstop)
                    call aligner%new(params,frames)
                    call aligner%set_rand_init_shifts(.false.)
                    call aligner%set_fitshifts(request == 1)
                    if( mode == 1 )then
                        call aligner%align_discrete(frameweights=weights)
                    else
                        call aligner%align(frameweights=weights)
                    endif
                    call assert_true(aligner%is_fitshifts() .eqv. (request == 1 .and. nframes >= 12), &
                        &'cubic trajectory fitting requires twelve frames and remains opt-in in both drivers')
                    call aligner%get_opt_shifts(found)
                    call assert_true(maxval(abs(found)) < 2.e-5, &
                        &'threshold and fitted cubic paths preserve identical-frame zero-motion truth')
                    call aligner%kill
                    call ftexp_transfmat_kill
                enddo
            enddo
            do i = 1,nframes
                call frames(i)%kill
            enddo
            deallocate(frames,weights)
        enddo
        call base%kill
    end subroutine test_fitting_frame_threshold

    subroutine test_crop_units( ldim )
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer, intent(in) :: ldim(3)
        class(parameters),          allocatable         :: params
        class(motion_align_hybrid), allocatable         :: aligner
        type(image),                allocatable, target :: frames(:)
        real,                       allocatable         :: found(:,:)
        real,                       parameter           :: UNIT_TOL = 64.*epsilon(1.)
        real    :: truth(4,2), weights(4), expected(4,2)
        integer :: i, team, mode, repeat
        !$ integer :: nthr_saved
        write(*,'(A)') 'test_crop_units'
        allocate(params,aligner,frames(4))
        params%hp = 64.
        params%lpstart = 8.
        params%lpstop = 5.3
        params%trs = 8.
        params%scale_movies = 1.
        params%wcrit_enum = UNIFORM_CRIT
        truth(:,1) = [-1.25,0.5,2.75,-0.75]
        truth(:,2) = [2.5,-0.5,1.25,3.25]
        expected(:,1) = truth(:,1)-truth(2,1)
        expected(:,2) = truth(:,2)-truth(2,2)
        weights = 0.25
        do i = 1,4
            call frames(i)%new(ldim,1.,wthreads=.false.)
            call frames(i)%zero_and_flag_ft
        enddo
        !$ nthr_saved = omp_get_max_threads()
        do team = 1,3,2
            !$ call omp_set_num_threads(team)
            do mode = 1,2
                call ftexp_transfmat_init(frames(1),params%lpstop)
                call aligner%new(params,frames)
                call aligner%set_fixed_frame(2)
                call aligner%set_rand_init_shifts(.false.)
                call aligner%set_fitshifts(.false.)
                do repeat = 1,2
                    if( mode == 1 )then
                        call aligner%align_discrete(ini_shifts=truth,frameweights=weights)
                    else
                        call aligner%align(ini_shifts=truth,frameweights=weights)
                    endif
                    call aligner%get_opt_shifts(found)
                    call assert_true(maxval(abs(found-expected)) <= UNIT_TOL, &
                        &'blank-frame priors remain in original pixels through rounded crops and repeated alignment')
                enddo
                call aligner%kill
                call ftexp_transfmat_kill
            enddo
        enddo
        !$ call omp_set_num_threads(nthr_saved)
        do i = 1,4
            call frames(i)%kill
        enddo
    end subroutine test_crop_units

    subroutine test_search_edges( ldim )
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        integer, intent(in) :: ldim(3)
        class(parameters),          allocatable         :: params
        class(motion_align_hybrid), allocatable         :: aligner
        type(image),                allocatable, target :: frames(:)
        real,                       allocatable         :: found(:,:)
        type(image) :: base
        real        :: weights(4)
        integer     :: i
        write(*,'(A)') 'test_search_edges'
        allocate(params,aligner,frames(4))
        params%hp = 24.
        params%lpstart = 4.
        params%lpstop = 4.
        params%trs = 10000.
        params%scale_movies = 1.
        params%wcrit_enum = UNIFORM_CRIT
        call set_fixed_seed(20261130)
        call base%new(ldim,1.,wthreads=.false.)
        call base%gauran(0.,1.)
        call base%fft
        weights = 0.25
        do i = 1,4
            call frames(i)%copy(base)
        enddo
        call aligner%new(params,frames)
        call aligner%set_rand_init_shifts(.false.)
        call aligner%set_fitshifts(.false.)
        call aligner%align_discrete(frameweights=weights)
        call aligner%get_opt_shifts(found)
        call assert_true(ieee_is_finite(aligner%get_corr()) .and. aligner%get_corr() > 0., &
            &'oversized rectangular search has usable signal and a finite correlation')
        call assert_true(maxval(abs(found)) < 2.e-5, &
            &'oversized rectangular search retains zero displacement for identical frames')
        call aligner%kill
        do i = 1,4
            call frames(i)%kill
        enddo
        call base%kill
    end subroutine test_search_edges

    subroutine test_rectangular_tracks( ldim )
        integer, intent(in) :: ldim(3)
        integer,                    parameter           :: NFRAMES = 13, FIXED = 7
        real,                       parameter           :: COARSE_TOL = 2.e-4, CONT_TOL = 0.03
        class(parameters),          allocatable         :: params
        class(motion_align_hybrid), allocatable         :: aligner
        type(image),                allocatable, target :: frames(:)
        real,                       allocatable         :: found(:,:)
        type(image) :: base
        real        :: truth(NFRAMES,2), weights(NFRAMES)
        integer     :: i
        write(*,'(A)') 'test_rectangular_tracks'
        allocate(params, aligner, frames(NFRAMES))
        params%hp = 60.
        params%lpstart = 8.
        params%lpstop = 5.3
        params%trs = 8.
        params%scale_movies = 1.
        params%wcrit_enum = UNIFORM_CRIT
        call set_fixed_seed(20261127)
        call base%new(ldim, 1., wthreads=.false.)
        call base%gauran(0., 1.)
        call base%fft
        weights = 1./real(NFRAMES)
        do i = 1,NFRAMES
            truth(i,:) = [0.47*real(i-FIXED), -0.31*real(i-FIXED)]
            call frames(i)%new(ldim, 1., wthreads=.false.)
            call frames(i)%zero_and_flag_ft
            call base%shift2Dserial(truth(i,:), frames(i))
        enddo
        call aligner%new(params, frames)
        call aligner%set_rand_init_shifts(.false.)
        call aligner%set_fitshifts(.false.)
        call aligner%set_fixed_frame(FIXED)
        call aligner%align_discrete(ini_shifts=truth, frameweights=weights)
        call aligner%get_opt_shifts(found)
        call assert_true(maxval(abs(found-truth)) < COARSE_TOL, 'rectangular coarse alignment preserves original-pixel initial shifts')
        call aligner%kill
        call ftexp_transfmat_init(frames(1), params%lpstop)
        call aligner%new(params, frames)
        call aligner%set_rand_init_shifts(.false.)
        call aligner%set_fitshifts(.false.)
        call aligner%set_fixed_frame(FIXED)
        call aligner%align(frameweights=weights)
        call aligner%get_opt_shifts(found)
        call assert_true(maxval(abs(found-truth)) < CONT_TOL, 'rectangular hybrid alignment recovers known subpixel shifts')
        call assert_true(maxval(abs(found(FIXED,:))) == 0., 'rectangular alignment is centered on the fixed frame')
        call aligner%kill
        call ftexp_transfmat_kill
        do i = 1,NFRAMES
            call frames(i)%kill
        enddo
        call base%kill
    end subroutine test_rectangular_tracks

end module simple_motion_align_hybrid_tester
