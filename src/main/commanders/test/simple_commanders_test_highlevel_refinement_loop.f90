!@descr: known-pose polar refinement loops with frozen orientations or frozen shifts and gridding/sigma feedback
submodule (simple_commanders_test_highlevel) simple_commanders_test_highlevel_refinement_loop
implicit none
#include "simple_local_flags.inc"

contains

    module subroutine run_polar_refinement_loop( cline )
        use simple_builder,                   only: builder
        use simple_refine3D_strategy,         only: refine3D_strategy, create_refine3D_strategy
        use simple_refine3D_fnames,           only: refine3D_state_vol_fname
        use simple_test_flex_phantom_fixture, only: write_phantom_truths
        use simple_test_gate,                 only: test_gate
        use simple_test_utils,                only: offset_seed
        use simple_cartft_pose_opt,           only: right_increment_rotation
        use simple_ori_utils,                 only: dm2euler
        use simple_stat,                      only: median
        use simple_sym,                       only: sym
        use simple_oris,                      only: oris
        use simple_image,                     only: image
        use simple_type_defs,                 only: ctfparams, CTFFLAG_YES
        use simple_sigma2_state_file,         only: sigma2_state_header, sigma2_state_read_header, SIGMA2_STATE_COMMITTED
        use, intrinsic :: ieee_arithmetic,    only: ieee_is_finite
        class(cmdline), intent(inout) :: cline
        integer,           parameter :: BOX = 64, NSPACE = 128, NPTCLS = 512, NITER = 5, ROOT_SEED = 20261201
        real,              parameter :: SMPD = 2., MSKDIAM = 100., LP = 8., SHIFT_ERROR = 2., ANGLE_ERROR = 12.
        integer,           parameter :: CROPS(2) = [BOX, 44]
        character(len=13), parameter :: CASES(5) = [character(len=13) :: &
            &'shifts', 'orientations', 'coupled', 'coupled_state', 'orient_state']
        ! 20 seeds, four threads, 2026-12-01:
        ! worst shift median .11360 px, required ceiling .11920; worst rotation median
        ! .91514 deg, required ceiling .93041. Shuffled medians >=1.416 px and 41.803 deg.
        ! Worst-minus-spread basin limits across both boxes: geom orientations .9723,
        ! geom coupled .9352, state coupled .8239, state orientations .9762.
        real,                     parameter   :: SHIFT_CEILING = 0.20, ROTATION_CEILING = 1.25
        real,                     parameter   :: BASIN_FLOORS(5) = [1., 0.97, 0.93, 0.80, 0.97]
        class(parameters),        allocatable :: p
        class(builder),           allocatable :: b
        class(cmdline),           allocatable :: cl
        class(sp_project),        allocatable :: base, seeded
        class(refine3D_strategy), allocatable :: strategy
        real,                     allocatable :: planted_shift(:,:), planted_euler(:,:), prev_shift(:,:)
        real,                     allocatable :: frozen_shift(:,:), frozen_euler(:,:)
        real,                     allocatable :: shifts(:), rotations(:), moves(:), shuffled(:), shuffled_shifts(:)
        character(len=:),         allocatable :: tag, row
        type(commander_simulate_particles) :: simulator
        type(test_gate)                    :: gate
        type(oris)                         :: truth, views, poses
        type(sym)                          :: symmetry
        type(ctfparams)                    :: ctfvars
        type(sigma2_state_header)          :: sigma_header
        type(image)                        :: truth_vol, truth_crop, result_vol
        type(string)                       :: cwd, root, case_dir, project_file, stack_file, truth_file, mean_file, diff_file
        type(string)                       :: truth_files(1)
        type(string)                       :: sigma_path, trace_file
        real                               :: u(3), euler(3), axis(3), rot(3,3), rel(3,3), angle, score, seed_shift, seed_rot
        real(dp)                           :: perturbed(3,3)
        integer                            :: i, icase, icrop, iter, nthr, status, trace_unit, previous_generation
        character(len=512)                 :: sigma_message
        logical                            :: converged, ok, frozen, fixed_shifts, found

        allocate(p, b, cl, base, seeded)
        nthr = 1
        if( cline%defined('nthr') ) nthr = cline%get_iarg('nthr')
        call simple_getcwd(cwd)
        root = filepath(cwd, 'test_refinement_loop_'//int2str(get_process_id()))
        call simple_mkdir(root)
        call simple_chdir(root, status)
        if( status /= 0 ) THROW_HARD('Cannot enter refinement-loop fixture')
        call gate%new(filepath(cwd, 'metrics.tsv'))
        trace_file = filepath(cwd,'pose_errors.tsv')
        open(newunit=trace_unit, file=trace_file%to_char(), status='replace', action='write')
        write(trace_unit,'(a)') 'case'//achar(9)//'iteration'//achar(9)//'particle'//achar(9)//'half'//achar(9)//&
            &'shift_error_px'//achar(9)//'rotation_error_deg'//achar(9)//'shift_move_px'
        write(logfhandle,'(a,i0)') '>>> REFINEMENT LOOP ROOT SEED: ', offset_seed(ROOT_SEED)
        call write_phantom_truths(root, 1, truth_files, mean_file, diff_file)
        truth_file = truth_files(1)
        call truth_vol%new([BOX,BOX,BOX], SMPD, wthreads=.false.)
        call truth_vol%read(truth_file)
        call truth_vol%mask3D_soft(MSKDIAM/(2.*SMPD), backgr=0.)
        call truth_vol%write(truth_file, del_if_exists=.true.)
        ! Independent truth: a real-space Gaussian phantom and simulator observations,
        ! never a volume reconstructed by the algorithm being tested. Exact bank views
        ! remove out-of-plane discretization from the translation-only control.
        call symmetry%new('c1')
        call views%new(NSPACE, is_ptcl=.false.)
        call symmetry%build_refspiral(views)
        call poses%new(NPTCLS, is_ptcl=.true.)
        call set_fixed_seed(ROOT_SEED, propagate=.true.)
        do i = 1, NPTCLS
            euler = views%get_euler(modulo(i-1,NSPACE)+1)
            euler(3) = modulo(real(37*i),360.) + 0.3
            call random_number(u)
            call poses%set_euler(i, euler)
            call poses%set_shift(i, 1.5*(2.*u(1:2)-1.))
        enddo
        call poses%write(string('input_poses.txt'), [1,NPTCLS])
        call cl%set('prg',      'simulate_particles')
        call cl%set('vol1',     truth_file)
        call cl%set('oritab',   'input_poses.txt')
        call cl%set('smpd',     SMPD)
        call cl%set('mskdiam',  MSKDIAM)
        call cl%set('nptcls',   NPTCLS)
        call cl%set('nthr',     nthr)
        call cl%set('snr',      1.)
        call cl%set('ctf',      'yes')
        call cl%set('kv',       300.)
        call cl%set('cs',       2.7)
        call cl%set('fraca',    0.1)
        call cl%set('defocus',  1.5)
        call cl%set('dferr',    0.5)
        call cl%set('astigerr', 0.1)
        call cl%set('bfac',     0.)
        call cl%set('outstk',   'particles.mrcs')
        call cl%set('outfile',  'truth.txt')
        call simulator%execute(cl)
        call cl%kill
        call truth%new(NPTCLS, is_ptcl=.true.)
        call truth%read(string('truth.txt'), [1,NPTCLS])
        stack_file = simple_abspath(string('particles.mrcs'))
        ctfvars%smpd = SMPD
        ctfvars%kv = 300.
        ctfvars%cs = 2.7
        ctfvars%fraca = 0.1
        ctfvars%ctfflag = CTFFLAG_YES
        call base%add_stk(stack_file, ctfvars)
        call base%os_cls2D%new(1, is_ptcl=.false.)
        call base%os_cls2D%set_all2single('state',1.)
        do i = 1, NPTCLS
            call base%os_ptcl3D%set_euler(i, truth%get_euler(i))
            call base%os_ptcl3D%set_shift(i, truth%get_2Dshift(i))
            call base%os_ptcl3D%set_state(i, 1)
            call base%os_ptcl3D%set(i, 'eo', real(modulo(i,2)))
            call base%os_ptcl3D%set(i, 'proj', real(modulo(i-1,NSPACE)+1))
            call base%os_ptcl3D%set(i, 'dfx', truth%get(i,'dfx'))
            call base%os_ptcl3D%set(i, 'dfy', truth%get(i,'dfy'))
            call base%os_ptcl3D%set(i, 'angast', truth%get(i,'angast'))
            call base%os_ptcl2D%set_state(i, 1)
            call base%os_ptcl2D%set(i, 'class', 1.)
            call base%os_ptcl2D%set(i, 'corr', 1.)
            call base%os_ptcl2D%set(i, 'eo', real(modulo(i,2)))
        enddo
        call base%write(string('base.simple'))
        allocate(planted_shift(2,NPTCLS), planted_euler(3,NPTCLS), prev_shift(2,NPTCLS))
        allocate(frozen_shift(2,NPTCLS), frozen_euler(3,NPTCLS))
        allocate(shifts(NPTCLS), rotations(NPTCLS), moves(NPTCLS), shuffled(NPTCLS), shuffled_shifts(NPTCLS))
        ! The same perturbations in every native/cropped pair. Rotation is a true
        ! SO(3) increment, so the planted angular error does not depend on Euler poles.
        call set_fixed_seed(ROOT_SEED+1)
        do i = 1, NPTCLS
            call random_number(u)
            angle = 2.*PI*u(1)
            planted_shift(:,i) = truth%get_2Dshift(i) + SHIFT_ERROR*[cos(angle),sin(angle)]
            axis = 2.*u-1.
            axis = axis / max(norm2(axis),1.e-6)
            perturbed = right_increment_rotation(real(truth%get_mat(i),dp), real(axis*ANGLE_ERROR*PI/180.,dp))
            euler = real(dm2euler(perturbed))
            planted_euler(:,i) = euler
        enddo

        do icrop = 1, size(CROPS)
            call truth_crop%new([CROPS(icrop),CROPS(icrop),CROPS(icrop)], SMPD*real(BOX)/real(CROPS(icrop)))
            call truth_vol%fft
            call truth_vol%clip(truth_crop)
            call truth_crop%ifft
            call truth_vol%ifft
            call result_vol%new([CROPS(icrop),CROPS(icrop),CROPS(icrop)], SMPD*real(BOX)/real(CROPS(icrop)))
            do icase = 1, size(CASES)
                fixed_shifts = icase == 2 .or. icase == 5
                tag = trim(CASES(icase))//'_box'//int2str(CROPS(icrop))
                case_dir = filepath(root, tag)
                call simple_mkdir(case_dir)
                call simple_chdir(case_dir, status)
                if( status /= 0 ) THROW_HARD('Cannot enter refinement-loop case')
                call seeded%read(filepath(root,'base.simple'))
                do i = 1, NPTCLS
                    if( .not. fixed_shifts ) call seeded%os_ptcl3D%set_shift(i, planted_shift(:,i))
                    if( icase /= 1 ) call seeded%os_ptcl3D%set_euler(i, planted_euler(:,i))
                    ! Geometric neighbourhood search preserves the caller's centring state.
                    ! Start the coupled case on the disk, as solve3D does when shifts turn on.
                    if( icase >= 3 ) call seeded%os_ptcl3D%set(i, 'shsig', -1.)
                enddo
                project_file = filepath(case_dir, 'loop.simple')
                call seeded%update_projinfo(project_file)
                call seeded%write(project_file)
                call cl%set('prg',       'refine3D')
                call cl%set('projfile',  project_file)
                call cl%set('mkdir',     'no')
                call cl%set('oritype',   'ptcl3D')
                call cl%set('vol1',      truth_file)
                call cl%set('pgrp',      'c1')
                call cl%set('nspace',    NSPACE)
                call cl%set('nspace_sub',NSPACE)
                call cl%set('box_crop',  CROPS(icrop))
                call cl%set('mskdiam',   MSKDIAM)
                call cl%set('lp',        LP)
                call cl%set('center',    'no')
                call cl%set('automsk',   'no')
                call cl%set('objfun',    'euclid')
                call cl%set('ml_reg',    'yes')
                call cl%set('maxits',    NITER)
                call cl%set('minits',    NITER)
                call cl%set('nthr',      nthr)
                call cl%copy_arg(cline, 'mlx')
                call cl%set('trs',       5.)
                call cl%set('shift_sigma',0.)
                select case(icase)
                    case(1)
                        call cl%set('refine', 'shift')
                    case(2,5)
                        call cl%set('refine', 'prob_neigh')
                        call cl%set('trs', 0.)
                    case(3,4)
                        call cl%set('refine', 'prob_neigh')
                        call cl%set('shift_sigma', 10.)
                end select
                if( icase /= 1 )then
                    call cl%set('prob_neigh_mode', 'geom')
                    call cl%set('athres_cont', 25.)
                endif
                if( icase == 4 .or. icase == 5 ) call cl%set('prob_neigh_mode', 'state')
                call set_fixed_seed(ROOT_SEED+2, propagate=.true.)
                strategy = create_refine3D_strategy(cl)
                call strategy%initialize(p, b, cl)
                previous_generation = -1
                call measure(0)
                seed_shift = median(shifts)
                seed_rot   = median(rotations)
                if( .not. fixed_shifts ) call gate%check(tag//'_planted_shift_error', abs(seed_shift-SHIFT_ERROR) < 1.e-5)
                if( icase /= 1 ) call gate%check(tag//'_planted_rotation_error', abs(seed_rot-ANGLE_ERROR) < 0.005)
                do iter = 1, NITER
                    p%which_iter = iter
                    p%extr_iter  = iter
                    call strategy%execute_iteration(p, b, cl, converged)
                    call strategy%finalize_iteration(p, b)
                    call measure(iter)
                    call result_vol%read(refine3D_state_vol_fname(1))
                    score = result_vol%corr(truth_crop, lp_dyn=LP)
                    call gate%report(tag//'_it'//int2str(iter)//'_map_truth_corr', score)
                enddo
                if( .not. fixed_shifts )then
                    call gate%report(tag//'_shift_recovery_ratio', median(shifts)/seed_shift)
                    call gate%metric(tag//'_final_shift_median_px', median(shifts), SHIFT_CEILING, &
                        &median(shifts) <= SHIFT_CEILING, upper=.true.)
                    call gate%check(tag//'_shuffled_shifts_fail_recovery', median(shuffled_shifts) > SHIFT_CEILING)
                endif
                if( icase /= 1 )then
                    call gate%report(tag//'_rotation_recovery_ratio', median(rotations)/seed_rot)
                    call gate%metric(tag//'_final_rotation_median_deg', median(rotations), ROTATION_CEILING, &
                        &median(rotations) <= ROTATION_CEILING, upper=.true.)
                    score = real(count(rotations < 5.))/real(NPTCLS)
                    call gate%metric(tag//'_final_rotation_within_5deg_fraction', score, BASIN_FLOORS(icase), &
                        &score >= BASIN_FLOORS(icase))
                    call gate%check(tag//'_shuffled_rotations_fail_recovery', median(shuffled) > ROTATION_CEILING)
                    score = real(count(shuffled < 5.))/real(NPTCLS)
                    call gate%report(tag//'_shuffled_rotation_within_5deg_fraction', score)
                    call gate%check(tag//'_shuffled_rotations_fail_basin', score < BASIN_FLOORS(icase))
                endif
                call strategy%finalize_run(p, b, cl)
                call strategy%cleanup(p)
                deallocate(strategy)
                call b%kill_strategy3D_tbox
                call b%kill_general_tbox
                call b%pftc%kill
                call seeded%kill
                call cl%kill
                call simple_chdir(root, status)
            enddo
            call result_vol%kill
            call truth_crop%kill
        enddo
        ok = gate%passed()
        call gate%kill
        close(trace_unit)
        call truth_vol%kill
        call truth%kill
        call views%kill
        call poses%kill
        call symmetry%kill
        call base%kill
        call simple_chdir(cwd, status)
        if( status /= 0 ) THROW_HARD('Cannot leave refinement-loop fixture')
        if( .not. ok ) THROW_HARD('Known-pose refinement-loop contract failed; inspect metrics.tsv')
        call simple_rmdir(root)
        call simple_end('**** SIMPLE_REFINEMENT_LOOP NORMAL STOP ****')

    contains

        subroutine measure( iteration )
            integer, intent(in) :: iteration
            real    :: sh(2), tr(3,3), cs, max_frozen
            integer :: j
            row = tag//'_it'//int2str(iteration)
            ok = b%spproj_field%get_noris() == NPTCLS
            frozen = .true.
            max_frozen = 0.
            do j = 1, NPTCLS
                sh = b%spproj_field%get_2Dshift(j)
                euler = b%spproj_field%get_euler(j)
                rot = b%spproj_field%get_mat(j)
                tr = truth%get_mat(j)
                rel = matmul(rot,transpose(tr))
                cs = max(-1.,min(1.,(rel(1,1)+rel(2,2)+rel(3,3)-1.)/2.))
                rotations(j) = acos(cs)*180./PI
                shifts(j) = norm2(sh - truth%get_2Dshift(j))
                rel = matmul(rot,transpose(truth%get_mat(modulo(j,NPTCLS)+1)))
                shuffled(j) = acos(max(-1.,min(1.,(rel(1,1)+rel(2,2)+rel(3,3)-1.)/2.)))*180./PI
                shuffled_shifts(j) = norm2(sh-truth%get_2Dshift(modulo(j,NPTCLS)+1))
                ok = ok .and. all(ieee_is_finite(sh)) .and. all(ieee_is_finite(euler))
                ok = ok .and. b%spproj_field%get_state(j) == 1
                if( iteration == 0 )then
                    frozen_euler(:,j) = euler
                    frozen_shift(:,j) = sh
                endif
                if( icase == 1 ) max_frozen = max(max_frozen,maxval(abs(euler-frozen_euler(:,j))))
                if( fixed_shifts ) max_frozen = max(max_frozen,maxval(abs(sh-frozen_shift(:,j))))
                moves(j) = 0.
                if( iteration > 0 ) moves(j) = norm2(sh-prev_shift(:,j))
                prev_shift(:,j) = sh
                write(trace_unit,'(a,3(a,i0),3(a,es16.8))') tag, achar(9), iteration, achar(9), j, &
                    &achar(9), b%spproj_field%get_eo(j), achar(9), shifts(j), achar(9), rotations(j), achar(9), moves(j)
            enddo
            flush(trace_unit)
            frozen = max_frozen < 1.e-6
            call gate%check(row//'_finite_poses_and_population', ok)
            call gate%report(row//'_frozen_coordinate_max_change', max_frozen)
            call gate%check(row//'_frozen_coordinates', frozen)
            call gate%report(row//'_shift_median_px', median(shifts))
            call gate%report(row//'_shift_rms_px', sqrt(sum(shifts**2)/real(NPTCLS)))
            call gate%report(row//'_rotation_median_deg', median(rotations))
            call gate%report(row//'_rotation_rms_deg', sqrt(sum(rotations**2)/real(NPTCLS)))
            call gate%report(row//'_rotation_within_5deg_fraction', real(count(rotations < 5.))/real(NPTCLS))
            call gate%report(row//'_shift_move_median_px', median(moves))
            call gate%report(row//'_shuffled_rotation_median_deg', median(shuffled))
            call gate%report(row//'_shuffled_shift_median_px', median(shuffled_shifts))
            call b%spproj%get_sigma2_state_path(sigma_path, found)
            call gate%check(row//'_sigma_store_registered', found)
            if( found )then
                call sigma2_state_read_header(sigma_path%to_char(), sigma_header, status, sigma_message)
                call gate%check(row//'_sigma_store_readable', status == 0)
                if( status == 0 )then
                    call gate%check(row//'_sigma_committed', sigma_header%state == SIGMA2_STATE_COMMITTED)
                    call gate%report(row//'_sigma_generation', real(sigma_header%generation))
                    if( iteration > 0 ) call gate%check(row//'_sigma_feedback_advanced', &
                        &sigma_header%generation == previous_generation+1)
                    previous_generation = int(sigma_header%generation)
                endif
            endif
            if( iteration > 0 )then
                call gate%check(row//'_reference_feedback', simple_abspath(p%vols(1)) /= truth_file)
            endif
        end subroutine measure

    end subroutine run_polar_refinement_loop

end submodule simple_commanders_test_highlevel_refinement_loop
