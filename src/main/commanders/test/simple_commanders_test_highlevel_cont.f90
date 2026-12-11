!@descr: continuous 3D pose refinement gate and benchmark of simple_commanders_test_highlevel
submodule (simple_commanders_test_highlevel) simple_commanders_test_highlevel_cont
implicit none
#include "simple_local_flags.inc"

! the benchmark workload:
! E25's 1JYX extent on a 256 native grid, at a typical particle SNR (realistic data is 0.02 or better)
character(len=*), parameter :: CONT_BENCH_DIR     = 'cont_refine3D_bench'
integer,          parameter :: CONT_BENCH_BOX     = 256
real,             parameter :: CONT_BENCH_EXTENT  = 187.2 !< Angstroms, E25's box 144 at 1.3 A
integer,          parameter :: CONT_BENCH_NPTCLS  = 10000
real,             parameter :: CONT_BENCH_SNR     = 0.05
! the final's workload (A4): E25's 1JYX fixture, 2 500 particles per half
integer,          parameter :: FINAL_BENCH_NPTCLS = 5000
real,             parameter :: FINAL_BENCH_SNR    = 1.

contains

    module subroutine exec_test_cont_refine3D_1jxy( self, cline )
        class(commander_test_cont_refine3D_1jxy), intent(inout) :: self
        class(cmdline),                           intent(inout) :: cline
        class(parameters), allocatable :: params
        type(string)      :: cwd_saved, fixture_root
        integer           :: status
        logical           :: all_ok
        character(len=16) :: suite
        character(len=8)  :: stage_automsk, stage_envfsc
        type(string)      :: key_value
        allocate(params)
        ! the masked stages' automsk and envfsc (the orientation measurement); they configure those stages, not this
        ! commander
        stage_automsk = ''
        stage_envfsc  = ''
        if( cline%defined('automsk') )then
            key_value     = cline%get_carg('automsk')
            stage_automsk = key_value%to_char()
            call cline%delete('automsk')
        endif
        if( cline%defined('envfsc') )then
            key_value    = cline%get_carg('envfsc')
            stage_envfsc = key_value%to_char()
            call cline%delete('envfsc')
        endif
        call simple_getcwd(cwd_saved)
        fixture_root = filepath(cwd_saved, 'test_cont_refine3D_1jxy_'//int2str(get_process_id()))
        if( dir_exists(fixture_root) ) call simple_rmdir(fixture_root)
        call simple_mkdir(fixture_root)
        call simple_chdir(fixture_root, status)
        if( status /= 0 ) THROW_HARD('TEST_CONT_REFINE3D_1JXY FAILED: could not enter fixture directory')
        call params%new(cline)
        select case(trim(params%suite))
            case('', 'all')
                suite = 'all'
            case('nu_handoff', 'envfsc')
                suite = trim(params%suite)
            case default
                THROW_HARD('cont_refine3D_1jxy supports suite=all|nu_handoff|envfsc')
        end select
        write(logfhandle,'(A)') '>>> CONT_REFINE3D_1JXY SELECTED SUITE: '//trim(suite)
        all_ok = .true.
        call run_cont_refine3D_gate(params%nthr, filepath(cwd_saved, 'metrics.tsv'), all_ok, suite, stage_automsk, stage_envfsc)
        call simple_chdir(cwd_saved, status)
        if( status /= 0 ) THROW_HARD('TEST_CONT_REFINE3D_1JXY FAILED: could not restore original directory')
        if( all_ok )then
            call simple_rmdir(fixture_root)
            select case(trim(suite))
                case('nu_handoff')
                    write(logfhandle,'(A)') 'PASS: focused NU-bundle handoff integration'
                case('envfsc')
                    write(logfhandle,'(A)') 'PASS: mask-corrected iteration FSC'
                case default
                    write(logfhandle,'(A)') 'PASS: complete refine=cont gate, in-place continuation and NU handoff'
            end select
            call simple_end('**** SIMPLE_TEST_CONT_REFINE3D_1JXY NORMAL STOP ****')
        else
            THROW_HARD('TEST_CONT_REFINE3D_1JXY FAILED')
        endif
    end subroutine exec_test_cont_refine3D_1jxy

    !> The end-to-end gate of continuous Cartesian pose refinement (N20). Fixture: the
    !  recipe of E25 (the embedded 1JYX model, box 144, 1.3 A, 1 000 particles, the CTF spread of
    !  E25, SNR 1, no simulated shift), simulated by simulate_particles under the fixed test seed,
    !  in a project whose ptcl3D poses are the truth perturbed by exactly 15 degrees about a random
    !  axis and 2 pixels in a random direction (the seed of a discrete workflow: state, half-set,
    !  projection direction 1). Correctness is measured against the truth orientations:
    !  per-particle rotation and shift error, fraction inside the basin width, and the frame- and
    !  hand-independent pair metric where a run builds its own reference.
    !  a  refine3D refine=cont objfun=euclid, shared memory, one pass against the truth reference
    !     at lp 8 A with the E25 bounds (trs 5, athres_cont 15); no polar in-plane route runs
    !  b  the same with objfun=cc
    !  c  stage a distributed over two parts: poses agree with stage a
    !  d  a-c (and e): no polar reprojection model or probability table in the run directory, and
    !     the projection direction no discrete pass would leave alone is the seed's in every particle
    !  e  refine3D_local from the perturbed project: with no saved chain it makes one full
    !     update, then samples nsample particles; it runs no pose initialization or registration pass and reduces
    !     the pose error
    !  f  refine3D refine=neigh against the truth reference with pose_cont=yes and with no, two
    !     trailing iterations over 30% samples: with the continuous pass the error over the updated particles
    !     is no worse; the continuous pass refines exactly the sample (corr_cart on the updated particles only,
    !     the others keep their seeds) after the discrete pass's polar in-plane route; the discrete
    !     iteration after a continuous pass scores finite; the last assembly represents the final project's N
    !  g  refine3D_auto pose_cont=yes from the perturbed project (ref_pose_init=cc as in h):
    !     completes, the continuous pass follows the last main-loop iteration over its whole sample, and the
    !     error is no worse than h's polar run without the continuous pass
    !  h  the normal entry: a polar refine3D_auto from the perturbed project, its poses first
    !     initialized against the independent truth map (ref_pose_init=cc, the polar workflow's path
    !     for poor input poses), then refine3D_local on its output: the polar run
    !     improves on the seeds (the precondition of the stage), and the continuation accepts its
    !     poses and leaves the pose error no worse. 1JYX is D2-symmetric and the gate runs in c1, so
    !     the global searches of the polar workflow assign any of the four symmetry-related poses;
    !     stages f, g and h measure the error up to them: the smallest over the
    !     operators of D2, declared from the model's chain arrangement (betagal_frame), never learnt
    !     from the poses, in the truth map's frame, which the refinements share
    !  k  verified NU bundle from one base iteration, then one local iteration in a new directory
    !  The negative control of every E25 stage (a, b, c): its rotation error and basin fraction
    !  against the truth shuffled among the particles fail the floors. The simulation has no shift,
    !  which shuffling keeps, so the shift error has no such control. Every metric goes to metrics.tsv.
    subroutine run_cont_refine3D_gate( nthr, metrics_file, all_ok, suite, stage_automsk, stage_envfsc )
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use simple_atoms,                  only: atoms
        use simple_molecule_data,          only: molecule_data
        use simple_test_molecule_fixture,  only: betagal_1jyx
        use simple_ui,                     only: make_ui
        use simple_image,                  only: image
        use simple_commanders_refine3D,    only: commander_refine3D, commander_refine3D_auto, commander_refine3D_local
        use simple_cartft_pose_opt,        only: right_increment_rotation
        use simple_refine3D_fnames,        only: refine3D_reproj_model_fname, refine3D_rec_trail_manifest_fname
        use simple_trail_chain_manifest,   only: trail_chain_manifest, TRAIL_MANIFEST_OK
        use simple_test_gate,              only: test_gate, NO_FLOOR
        use simple_test_truth_metrics,     only: pair_pose_error, group_errors, axis_operator
        use simple_test_state_fixture,     only: betagal_frame
        integer,          intent(in)    :: nthr
        class(string),    intent(in)    :: metrics_file
        logical,          intent(inout) :: all_ok
        character(len=*), intent(in)    :: suite
        character(len=*), intent(in)    :: stage_automsk, stage_envfsc !< blank: the stages' defaults
        character(len=*), parameter :: GATE_DIR   = 'cont_refine3D_gate'
        character(len=*), parameter :: ATOM_VOL   = '1JYX_atoms.mrc'
        character(len=*), parameter :: TRUTH_VOL  = '1JYX.mrc'
        character(len=*), parameter :: PTCL_STK   = 'simulated_particles.mrc'
        character(len=*), parameter :: TRUTH_ORIS = 'simulated_oris.txt'
        character(len=*), parameter :: PROJNAME   = 'cont_gate'
        integer,          parameter :: BOX        = 144
        integer,          parameter :: NPTCLS     = 1000
        real,             parameter :: SMPD       = 1.3
        real,             parameter :: MSKDIAM    = 120.
        real,             parameter :: MSKRAD     = 46.        !< pixels, the soft mask of the truth reference (E25)
        real,             parameter :: SNR        = 1.
        real,             parameter :: LP         = 8.
        real,             parameter :: TRS                  = 5., ATHRES_CONT = 15. !< the bounds of E25
        real,             parameter :: ROT_ERR           = 15. !< injected rotation (deg)
        real,             parameter :: SH_ERR            = 2.  !< injected shift (pixels)
        integer,          parameter :: PERTURBATION_SEED = 20260915
        integer,          parameter :: NPAIRS            = 20000
        integer,          parameter :: GATE_SEED         = 20260930
        integer,          parameter :: AUTO_MAXITS          = 4, AUTO_NSAMPLE = 500, CONT_MAXITS = 2
        integer,          parameter :: FOLLOWUP_MAXITS      = 2
        real,             parameter :: FOLLOWUP_UPDATE_FRAC = 0.3
        ! Floors, declared before the first run (no map or FSC floor).
        ! Stages a-c run E25 through the production path: E25's floors at 8 A apply, F1 a tenth of
        ! the injected error (median rotation <= 1.5 deg, median shift <= 0.2 px) and F2 the
        ! fraction inside the basin width lp/(mskdiam/2) = 7.64 deg >= 0.95.
        real, parameter :: MAX_MED_ROT = 0.1*ROT_ERR, MAX_MED_SH = 0.1*SH_ERR, MIN_BASIN = 0.95
        ! Stage c: the distributed run prepares the same references and particles; it differs from
        ! stage a only at the rounding level of threaded evaluation (E25 differs between threaded
        ! runs in the third decimal of a degree): median difference <= 0.01 deg, at most 1% of the
        ! particles differing by more than 0.1 deg.
        real, parameter :: MAX_MED_DIFF = 0.01, DIFF_LIM = 0.1, MAX_FRAC_DIFF = 0.01
        ! Stage e refines from a reference reconstructed from the perturbed seeds, each particle in
        ! 2 of the 4 iterations: the floor is half the injected error
        ! (median rotation <= 7.5 deg, median shift <= 1 px), and below the seed's error.
        real, parameter :: MAX_MED_ROT_E = 0.5*ROT_ERR, MAX_MED_SH_E = 0.5*SH_ERR
        ! Stage h: the continuation leaves the pair pose error no worse than the polar run's, within
        ! 0.1 deg (the rounding-level variation of a 20 000-pair median)
        real, parameter :: MAX_PAIR_GAIN_LOSS = 0.1
        ! Stages f and g (declared before their first run): the continuous pass leaves the error
        ! (symmetry-aware, over the particles the passes updated) no worse than the same run without
        ! it, within the 0.1 deg of stage h
        ! Profiles of the merged code (2026-10-19: scratch/keep/profiles/phase8/main
        ! at 8 threads and t1_cont at one thread, the speed week's one-thread case; 20 seed offsets each,
        ! every run passing): every floor admissible on both, far from its bound. Worst and the bound of the
        ! floor rule (8 threads; one thread): stage a/c rotation 0.997 deg from 1.03, shift 0.077 px from
        ! 0.080, basin 0.983 to 0.978 (both); stage b rotation 0.248 from 0.254; stage c against a: 0 deg and
        ! no particle differing by 0.1 deg; stage e rotation 2.22 from 2.39 and 2.38, shift 0.137 from 0.150
        ! and 0.149; the polar stage h 1.49 and 1.50 deg against its seed; the relative stages f, g and h
        ! never lost more than their 0.1 deg. Stages i and j and the controls (2026-10-20,
        ! 20 seed offsets at 8 threads, every run passing): i rotation worst 1.009 deg from 1.04,
        ! shift 0.072 px from 0.074, basin 1.000 (both bounds 1.000); j rotation 0.237 deg from 0.239, shift
        ! 0.060 px from 0.061, basin 1.000; the shuffled controls at 128.8-135.2 deg and basin at most 0.001.
        ! Re-profiled with the continuous gather (same day, 20 of 20): every floor admissible, stage a
        ! rotation worst 1.016 deg, stage i 0.991 deg
        class(cmdline),    allocatable :: cl
        class(sp_project), allocatable :: seeded, out_a, out_c, run_proj
        integer,           allocatable :: inds(:), before_updates(:)
        class(sp_project), allocatable :: out_f
        type(commander_simulate_particles) :: xsim
        type(commander_new_project)        :: xnew_project
        type(commander_refine3D)           :: xrefine3D
        type(commander_refine3D_auto)      :: xauto
        type(commander_refine3D_local)     :: xlocal
        type(atoms)                        :: molecule
        type(molecule_data)                :: mol
        type(image)                        :: vol
        type(oris)                         :: truth, shuffled, stats
        type(ori)                          :: o_shuffled
        type(ctfparams)                    :: ctfvars
        type(test_gate)                    :: gate
        type(string)                       :: root, gate_root, stk_abs, truth_abs, proj_dir
        real                               :: med_rot, med_sh, basin, seed_rot, seed_sh, pair_seed, pair_before, pair_after, frac5
        real                               :: sym_seed, sym_before, sym_after, sym_nofollowup, sym_followup, d2ops(3,3,4), o(3), f(3,3)
        real                               :: corr_mean
        logical                            :: updated(NPTCLS), l_sample_ok, l_finite
        real                               :: diffs(NPTCLS)
        integer                            :: i, status, fsc_bytes
        allocate(cl, seeded, out_a, out_c, run_proj, out_f)
        call make_ui
        write(logfhandle,'(a)') '>>> TEST_CONT_REFINE3D_1JXY: refine=cont gate'
        call simple_getcwd(root)
        if( file_exists(GATE_DIR) ) call simple_rmdir(GATE_DIR, status)
        call simple_mkdir(GATE_DIR)
        call simple_chdir(GATE_DIR, status)
        if( status /= 0 ) THROW_HARD('Could not enter '//GATE_DIR)
        call simple_getcwd(gate_root)
        call gate%new(metrics_file)
        ! the masked stages' settings, when given (the orientation measurement)
        if( len_trim(stage_automsk) > 0 ) call gate%report('setting_stage_automsk_nu', merge(1., 0., trim(stage_automsk) == 'nu'))
        if( len_trim(stage_envfsc)  > 0 ) call gate%report('setting_stage_envfsc_yes', merge(1., 0., trim(stage_envfsc) == 'yes'))
        ! ---- the truth: 1JYX centred; the reference is its soft-masked copy (E25) ----
        mol = betagal_1jyx()
        call molecule%pdb2mrc(volfile=string(ATOM_VOL), smpd=SMPD, mol=mol, center_pdb=.true., vol_dim=[BOX,BOX,BOX])
        call molecule%kill
        ! the declared D2 of 1JYX: the identity and the 180 degree turns about the axes of its frame
        call betagal_frame(mol, o, f)
        d2ops(:,:,1) = axis_operator([0.,0.,1.], 0.)
        do i = 1, 3
            d2ops(:,:,i+1) = axis_operator(f(i,:), 180.)
        enddo
        call vol%new([BOX,BOX,BOX], SMPD)
        call vol%read(string(ATOM_VOL))
        call vol%mask3D_soft(MSKRAD, backgr=0.)
        call vol%write(string(TRUTH_VOL))
        ! the half-maps of an external reference of independent provenance (ref_pose_init=cc, stage h)
        call vol%write(string('1JYX_even.mrc'))
        call vol%write(string('1JYX_odd.mrc'))
        call vol%kill
        truth_abs = simple_abspath(string(TRUTH_VOL))
        ! ---- particles: the CTF spread and noise of E25, no simulated shift ----
        call cl%set('prg',      'simulate_particles')
        call cl%set('vol1',     ATOM_VOL)
        call cl%set('smpd',     SMPD)
        call cl%set('mskdiam',  MSKDIAM)
        call cl%set('nthr',     nthr)
        call cl%set('nptcls',   NPTCLS)
        call cl%set('pgrp',     'c1')
        call cl%set('snr',      SNR)
        call cl%set('ctf',      'yes')
        call cl%set('kv',       300.)
        call cl%set('cs',       2.7)
        call cl%set('fraca',    0.1)
        call cl%set('defocus',  1.5)
        call cl%set('dferr',    0.5)
        call cl%set('astigerr', 0.1)
        call cl%set('bfac',     0.)
        call cl%set('sherr',    0.)
        call xsim%execute(cl)
        call cl%kill
        stk_abs = simple_abspath(string(PTCL_STK))
        call truth%new(NPTCLS, is_ptcl=.true.)
        call truth%read(string(TRUTH_ORIS), [1,NPTCLS])
        ! the negative control's truth: every particle's pose is its successor's
        call shuffled%new(NPTCLS, is_ptcl=.true.)
        do i = 1, NPTCLS
            call truth%get_ori(mod(i, NPTCLS) + 1, o_shuffled)
            call shuffled%set_ori(i, o_shuffled)
        enddo
        call o_shuffled%kill
        ! ---- the seeded project: truth CTF, perturbed poses, the fields of a discrete workflow ----
        call cl%set('projname',  PROJNAME)
        call cl%set('qsys_name', 'local')
        call xnew_project%execute(cl) ! creates and enters PROJNAME/
        call cl%kill
        call simple_getcwd(proj_dir)
        call seeded%read(simple_abspath(string(PROJNAME//'.simple')))
        ctfvars%smpd    = SMPD
        ctfvars%kv      = 300.
        ctfvars%cs      = 2.7
        ctfvars%fraca   = 0.1
        ctfvars%ctfflag = CTFFLAG_YES
        call seeded%add_stk(stk_abs, ctfvars)
        call seeded%os_cls2D%new(1, is_ptcl=.false.)
        call seeded%os_cls2D%set_all2single('state', 1.)
        call set_fixed_seed(PERTURBATION_SEED)
        do i = 1, NPTCLS
            call seeded%os_ptcl3D%set(i, 'dfx',    truth%get(i, 'dfx'))
            call seeded%os_ptcl3D%set(i, 'dfy',    truth%get(i, 'dfy'))
            call seeded%os_ptcl3D%set(i, 'angast', truth%get(i, 'angast'))
            call seeded%os_ptcl3D%set_state(i, 1)
            call seeded%os_ptcl3D%set(i, 'eo',   real(mod(i,2)))
            call seeded%os_ptcl3D%set(i, 'proj', 1.)
            call perturb(i)
            call seeded%os_ptcl2D%set(i, 'class', 1.)
            call seeded%os_ptcl2D%set(i, 'corr',  0.5)
            call seeded%os_ptcl2D%set(i, 'dfx',    truth%get(i, 'dfx'))
            call seeded%os_ptcl2D%set(i, 'dfy',    truth%get(i, 'dfy'))
            call seeded%os_ptcl2D%set(i, 'angast', truth%get(i, 'angast'))
            call seeded%os_ptcl2D%set_state(i, 1)
        enddo
        allocate(inds(NPTCLS))
        inds = [(i, i=1,NPTCLS)]
        call pose_errors(seeded%os_ptcl3D, seed_rot, seed_sh, basin)
        pair_seed = pair_pose_error(seeded%os_ptcl3D, truth, inds, inds, NPAIRS, GATE_SEED, frac5)
        call gate%report('seed_pair_pose_error_deg',       pair_seed)
        sym_seed = sym_err(seeded%os_ptcl3D)
        call gate%report('seed_sym_pose_error_deg',        sym_seed)
        call gate%report('seed_median_rotation_error_deg', seed_rot)
        call gate%report('seed_median_shift_error_px',     seed_sh)
        call simple_chdir(gate_root, status)
        if( trim(suite) == 'nu_handoff' )then
            call run_nu_handoff('density')
            call run_nu_handoff('nu')
            call finish_gate()
            return
        endif
        if( trim(suite) == 'envfsc' )then
            call run_envfsc_cases()
            call finish_gate()
            return
        endif
        ! ---- a, b, c: refine3D refine=cont against the truth reference ----
        call run_refine3D_cont('a_euclid', 'euclid', 0, out_a)
        call gate_e25('a', out_a)
        ! a pure Cartesian pass runs no separate polar in-plane refinement (inpl_cont=no)
        call gate%check('a_no_polar_inplane_route', all(out_a%os_ptcl3D%get_all('cont_inpl_attempted') <= 0.5))
        call run_refine3D_cont('b_cc', 'cc', 0, run_proj)
        call gate_e25('b', run_proj)
        call run_refine3D_cont('c_distr', 'euclid', 2, out_c)
        call gate_e25('c', out_c)
        do i = 1, NPTCLS
            diffs(i) = rad2deg(geodesic_angle(out_a%os_ptcl3D, out_c%os_ptcl3D, i))
        enddo
        call gate%metric('c_median_rotation_difference_to_a_deg', median_nocopy(diffs), MAX_MED_DIFF, &
            &median_nocopy(diffs) <= MAX_MED_DIFF, upper=.true.)
        ! a non-finite difference counts as differing
        call gate%metric('c_fraction_differing_by_more_than_0.1deg', real(count(.not. (diffs <= DIFF_LIM)))/real(NPTCLS), &
            &MAX_FRAC_DIFF, real(count(.not. (diffs <= DIFF_LIM)))/real(NPTCLS) <= MAX_FRAC_DIFF, upper=.true.)
        ! ---- e: refine3D_local from the perturbed project ----
        call enter_stage('e_auto')
        call cl%set('prg',       'refine3D_local')
        call cl%set('vol1',      truth_abs)
        call cl%set('projfile',  simple_abspath(string(PROJNAME//'.simple')))
        call cl%set('mkdir',     'no')
        call cl%set('pgrp',      'c1')
        call cl%set('mskdiam',   MSKDIAM)
        call cl%set('nsample',   AUTO_NSAMPLE)
        call cl%set('maxits',    AUTO_MAXITS)
        call cl%set('nthr',      nthr)
        call set_stage_mask(cl)
        call xlocal%execute(cl)
        call cl%kill
        call run_proj%read(simple_abspath(string(PROJNAME//'.simple')))
        call gate%check('e_first_full_update_reached_every_particle', &
            &minval(run_proj%os_ptcl3D%get_all('updatecnt')) >= 1.)
        call stats%new(1, is_ptcl=.false.)
        call stats%read(string(STATS_FILE))
        call gate%check('e_ran_to_maxits', nint(stats%get(1, 'ITERATION')) == AUTO_MAXITS)
        ! the 0.01 on an exact percentage is slack, not derived
        call gate%check('e_nsample_particles_per_iteration', &
            &abs(stats%get(1, 'PERCEN_PARTICLES_SAMPLED') - 100.*real(AUTO_NSAMPLE)/real(NPTCLS)) < 0.01)
        ! the refine=cont convergence rule's stable fraction of the last iteration (maxits sets minits here)
        call gate%report('e_cont_stable_pct', stats%get(1, 'CONT_STABLE_PCT'))
        call stats%kill
        call check_no_polar('e', run_proj)
        call pose_errors(run_proj%os_ptcl3D, med_rot, med_sh, basin)
        call gate%metric('e_median_rotation_error_deg', med_rot, MAX_MED_ROT_E, med_rot <= MAX_MED_ROT_E .and. med_rot < seed_rot, &
            &upper=.true.)
        call gate%metric('e_median_shift_error_px',     med_sh,  MAX_MED_SH_E,  med_sh  <= MAX_MED_SH_E  .and. med_sh  < seed_sh, &
            &upper=.true.)
        call gate%report('e_fraction_in_basin_8A', basin)
        call simple_chdir(gate_root, status)
        ! ---- f: a discrete refine3D with and without the continuous pass ----
        write(logfhandle,'(a)') '>>> CONT_REFINE3D_1JXY STAGE f: pose_cont=no'
        call run_refine3D_discrete('f_nofollowup', 'no', out_f)
        updated = out_f%os_ptcl3D%get_all('updatecnt') > 0.5
        sym_nofollowup = sym_err(out_f%os_ptcl3D, updated)
        call gate%report('f_nofollowup_sym_pose_error_deg', sym_nofollowup)
        write(logfhandle,'(a)') '>>> CONT_REFINE3D_1JXY STAGE f: pose_cont=yes'
        call run_refine3D_discrete('f_followup', 'yes', out_f)
        updated = out_f%os_ptcl3D%get_all('updatecnt') > 0.5
        call gate%report('f_updated_particles', real(count(updated)))
        sym_followup = sym_err(out_f%os_ptcl3D, updated)
        call gate%metric('f_followup_sym_pose_error_deg', sym_followup, sym_nofollowup + MAX_PAIR_GAIN_LOSS, &
            &sym_followup <= sym_nofollowup + MAX_PAIR_GAIN_LOSS, upper=.true.)
        ! the continuous pass refines the sample of its discrete pass and nothing else
        l_sample_ok = count(updated) > 0 .and. count(updated) < NPTCLS
        do i = 1, NPTCLS
            if( updated(i) )then
                if( .not. out_f%os_ptcl3D%get(i, 'corr_cart') > 0. ) l_sample_ok = .false.
            else
                if( out_f%os_ptcl3D%get(i, 'corr_cart') /= 0. ) l_sample_ok = .false.
                if( any(out_f%os_ptcl3D%get_euler(i) /= seeded%os_ptcl3D%get_euler(i)) ) l_sample_ok = .false.
            endif
        enddo
        call gate%check('f_followup_refines_exactly_the_sample', l_sample_ok)
        ! the discrete pass before the continuous pass ran its polar in-plane route (inpl_cont=yes); the
        ! continuous pass runs with inpl_cont=no and leaves cont_inpl_attempted as the discrete pass set it
        call gate%check('f_discrete_pass_ran_the_polar_inplane_route', &
            &any(out_f%os_ptcl3D%get_all('cont_inpl_attempted') > 0.5 .and. updated))
        ! the discrete iteration after a continuous pass ran and scored its particles
        l_finite  = .true.
        corr_mean = 0.
        do i = 1, NPTCLS
            if( .not. updated(i) ) cycle
            if( .not. ieee_is_finite(out_f%os_ptcl3D%get(i, 'corr')) ) l_finite = .false.
            corr_mean = corr_mean + out_f%os_ptcl3D%get(i, 'corr')
        enddo
        corr_mean = corr_mean / real(max(1, count(updated)))
        call gate%check('f_discrete_scores_finite_after_followup', l_finite .and. corr_mean > 0.)
        call gate%report('f_followup_mean_corr', corr_mean)
        ! ---- h: a polar refine3D_auto, then the continuation on its output ----
        call enter_stage('h_continuation')
        call cl%set('prg',       'refine3D_auto')
        call cl%set('projfile',  simple_abspath(string(PROJNAME//'.simple')))
        call cl%set('mkdir',     'no')
        call cl%set('vol1',      truth_abs)
        call cl%set('ref_pose_init', 'cc')
        call cl%set('pgrp',      'c1')
        call cl%set('mskdiam',   MSKDIAM)
        call cl%set('nthr',      nthr)
        call set_stage_mask(cl)
        call xauto%execute(cl)
        call cl%kill
        call run_proj%read(simple_abspath(string(PROJNAME//'.simple')))
        pair_before = pair_pose_error(run_proj%os_ptcl3D, truth, inds, inds, NPAIRS, GATE_SEED, frac5)
        call gate%report('h_polar_pair_pose_error_deg', pair_before)
        sym_before = sym_err(run_proj%os_ptcl3D)
        call gate%metric('h_polar_sym_pose_error_deg', sym_before, sym_seed, sym_before < sym_seed, upper=.true.)
        call pose_errors(run_proj%os_ptcl3D, med_rot, med_sh, basin)
        call gate%report('h_polar_median_rotation_error_deg', med_rot)
        call cl%set('prg',       'refine3D_local')
        call cl%set('projfile',  simple_abspath(string(PROJNAME//'.simple')))
        call cl%set('mkdir',     'no')
        call cl%set('pgrp',      'c1')
        call cl%set('mskdiam',   MSKDIAM)
        call cl%set('maxits',    CONT_MAXITS)
        call cl%set('nthr',      nthr)
        call set_stage_mask(cl)
        call xlocal%execute(cl)
        call cl%kill
        call run_proj%read(simple_abspath(string(PROJNAME//'.simple')))
        pair_after = pair_pose_error(run_proj%os_ptcl3D, truth, inds, inds, NPAIRS, GATE_SEED, frac5)
        call gate%report('h_continued_pair_pose_error_deg', pair_after)
        sym_after = sym_err(run_proj%os_ptcl3D)
        call gate%metric('h_continued_sym_pose_error_deg', sym_after, sym_before + MAX_PAIR_GAIN_LOSS, &
            &sym_after <= sym_before + MAX_PAIR_GAIN_LOSS, upper=.true.)
        call pose_errors(run_proj%os_ptcl3D, med_rot, med_sh, basin)
        call gate%report('h_continued_median_rotation_error_deg', med_rot)
        call gate%report('h_continued_median_shift_error_px',     med_sh)
        call simple_chdir(gate_root, status)
        ! ---- g: refine3D_auto pose_cont=yes, as h's polar run with the continuous pass ----
        write(logfhandle,'(a)') '>>> CONT_REFINE3D_1JXY STAGE g'
        call enter_stage('g_auto_followup')
        call cl%set('prg',           'refine3D_auto')
        call cl%set('projfile',      simple_abspath(string(PROJNAME//'.simple')))
        call cl%set('mkdir',         'no')
        call cl%set('vol1',          truth_abs)
        call cl%set('ref_pose_init', 'cc')
        call cl%set('pose_cont',     'yes')
        call cl%set('pgrp',          'c1')
        call cl%set('mskdiam',       MSKDIAM)
        call cl%set('nthr',          nthr)
        call set_stage_mask(cl)
        call xauto%execute(cl)
        call cl%kill
        call run_proj%read(simple_abspath(string(PROJNAME//'.simple')))
        call stats%new(1, is_ptcl=.false.)
        call stats%read(string(STATS_FILE))
        call gate%check('g_followup_followed_the_last_iteration_over_its_sample', &
            &nint(stats%get(1, 'POSE_CONT_ATTEMPTS')) == nint(stats%get(1, 'PERCEN_PARTICLES_SAMPLED')*real(NPTCLS)/100.))
        call gate%report('g_last_followup_improved_pct', stats%get(1, 'POSE_CONT_IMPROVED_PCT'))
        call stats%kill
        call gate%check('g_every_particle_refined', all(run_proj%os_ptcl3D%get_all('corr_cart') > 0.))
        sym_followup = sym_err(run_proj%os_ptcl3D)
        call gate%metric('g_sym_pose_error_deg', sym_followup, sym_before + MAX_PAIR_GAIN_LOSS, &
            &sym_followup <= sym_before + MAX_PAIR_GAIN_LOSS, upper=.true.)
        call simple_chdir(gate_root, status)
        ! Continue stage e's saved project; the preceding stages leave other projects in run_proj.
        write(logfhandle,'(a)') '>>> CONT_REFINE3D_1JXY STAGE local_inplace'
        call simple_chdir(filepath(gate_root, 'e_auto'), status)
        if( status /= 0 ) THROW_HARD('Could not enter the local continuation fixture')
        call run_proj%read(simple_abspath(string(PROJNAME//'.simple')))
        before_updates = nint(run_proj%os_ptcl3D%get_all('updatecnt'))
        call cl%set('prg',       'refine3D_local')
        call cl%set('projfile',  simple_abspath(string(PROJNAME//'.simple')))
        call cl%set('mkdir',     'no')
        call cl%set('pgrp',      'c1')
        call cl%set('mskdiam',   MSKDIAM)
        call cl%set('maxits',    CONT_MAXITS)
        call cl%set('nsample',   AUTO_NSAMPLE)
        call cl%set('nthr',      nthr)
        call set_stage_mask(cl)
        call xlocal%execute(cl)
        call cl%kill
        call run_proj%read(simple_abspath(string(PROJNAME//'.simple')))
        call gate%check('local_inplace_particle_count', run_proj%os_ptcl3D%get_noris() == NPTCLS)
        call gate%check('local_inplace_preserved_update_history', &
            &all(nint(run_proj%os_ptcl3D%get_all('updatecnt')) >= before_updates))
        call pose_errors(run_proj%os_ptcl3D, med_rot, med_sh, basin)
        call gate%check('local_inplace_finite_pose_errors', ieee_is_finite(med_rot) .and. ieee_is_finite(med_sh))
        call stats%new(1, is_ptcl=.false.)
        call stats%read(string(STATS_FILE))
        call gate%check('local_inplace_ran_to_maxits', nint(stats%get(1, 'ITERATION')) == CONT_MAXITS)
        call gate%check('local_inplace_fractional_sample', &
            &nint(stats%get(1, 'PERCEN_PARTICLES_SAMPLED')*real(NPTCLS)/100.) == AUTO_NSAMPLE)
        call stats%kill
        fsc_bytes = 0
        inquire(file='fsc_state01.bin', size=fsc_bytes, iostat=status)
        call gate%check('local_inplace_nonempty_fsc', status == 0 .and. fsc_bytes > 0)
        call simple_chdir(gate_root, status)
        call run_nu_handoff('density')
        call run_nu_handoff('nu')
        call finish_gate()

    contains

        !> the masked stages (e, g, h and the in-place continuation) under the automsk and envfsc given, if any
        subroutine set_stage_mask( cl_here )
            class(cmdline), intent(inout) :: cl_here
            if( len_trim(stage_automsk) > 0 ) call cl_here%set('automsk', trim(stage_automsk))
            if( len_trim(stage_envfsc)  > 0 ) call cl_here%set('envfsc',  trim(stage_envfsc))
        end subroutine set_stage_mask

        subroutine finish_gate()
            all_ok = all_ok .and. gate%passed()
            call gate%kill
            call seeded%kill
            call out_f%kill
            call out_a%kill
            call out_c%kill
            call run_proj%kill
            call truth%kill
            call shuffled%kill
            call simple_chdir(root, status)
        end subroutine finish_gate

        !> envfsc=yes on the fixture: density corrected in the base solve's window on the same reads; nu in the recorded
        !! or staged envelope, a damaged one stopping the run; continuation only on its own convention; the nu final in
        !! the last envelope, in shared memory and over two parts; one reconstruction curve over modes and threads
        subroutine run_envfsc_cases()
            use simple_file_digest,         only: file_digest
            use simple_halfmap_diagnostics, only: spherical_fsc_valid
            use simple_refine3D_fnames,     only: refine3D_fsc_fname, refine3D_nu_envmask_fname, refine3D_state_vol_fname
            use simple_string_utils,        only: posix_quote
            character(len=24) :: digest
            type(string)      :: envelope, vol
            type(image)       :: changed
            write(logfhandle,'(A)') '>>> CONT_REFINE3D_1JXY STAGE envfsc'
            envelope = refine3D_nu_envmask_fname(1)
            ! density: one pass direct, one corrected, on the same observations
            call enter_stage('m_direct')
            call run_envfsc_refine('density', 'no', truth_abs, 1)
            call check_iteration('direct_', 1, 'none', 'support=sphere')
            call simple_chdir(gate_root, status)
            call enter_stage('m_density')
            call run_envfsc_refine('density', 'yes', truth_abs, 1)
            call check_iteration('density_', 1, 'density', 'support=sphere; corrected in density mask (window of the base solve)')
            call gate%check('envfsc_same_raw_reads', &
                &bench_number('.', 'raw files read') == bench_number('../m_direct', 'raw files read'))
            call gate%check('envfsc_same_even_solve_iterations', &
                &bench_number('.', 'base solve iters even') == bench_number('../m_direct', 'base solve iters even'))
            call gate%check('envfsc_same_odd_solve_iterations', &
                &bench_number('.', 'base solve iters odd') == bench_number('../m_direct', 'base solve iters odd'))
            call gate%report('envfsc_density_correction_s', bench_number('.', 'fsc mask correction'))
            call gate%report('envfsc_density_correction_pct_of_solve', 100. * bench_number('.', 'fsc mask correction') / &
                &max(TINY, bench_number('.', 'base solve') + bench_number('.', 'ml solve')))
            call simple_chdir(gate_root, status)
            ! nu: a fresh start seeds directly and publishes its envelope; the next iteration measures in it
            call enter_stage('n_seed')
            call run_envfsc_refine('nu', 'yes', truth_abs, 1)
            call check_iteration('nu_seed_', 1, 'none', 'support=sphere')
            call gate%check('envfsc_nu_seed_published_envelope', file_exists(envelope))
            write(digest,'(I0)') file_digest(envelope)
            call run_envfsc_refine('nu', 'yes', simple_abspath(refine3D_state_vol_fname(1)), 2)
            call check_iteration('nu_next_', 2, 'nu', 'corrected in nu mask (nu_envmask3D_state01.mrc recorded with '// &
                &'recvol_state01.mrc, digest '//trim(digest)//')')
            call simple_chdir(gate_root, status)
            ! A grid change rebuilds the startup FSC in place. The producer's recorded fallback envelope still verifies.
            call enter_stage('n_fallback')
            call envfsc_refine_cline('nu', 'yes', truth_abs, 1, 'nu_msk_sig', '1000000')
            call cl%set('box_crop', BOX/2)
            call xrefine3D%execute(cl)
            call gate%check('envfsc_nu_fallback_coarse_grid', &
                &spherical_fsc_valid(refine3D_fsc_fname(1), 1, BOX/2, 2.*SMPD, MSKDIAM))
            call cl%kill
            write(digest,'(I0)') file_digest(envelope)
            call run_envfsc_refine('nu', 'yes', simple_abspath(refine3D_state_vol_fname(1)), 2, 'nu_msk_sig', '1000000')
            call check_iteration('nu_fallback_', 2, 'nu', 'recorded with recvol_state01.mrc, digest '//trim(digest)//')')
            call simple_chdir(gate_root, status)
            ! refine3D_local from the seed: the direct FSC is declined, the verified envelope is staged and used
            call simple_chdir(string('n_seed'), status)
            write(digest,'(I0)') file_digest(envelope)
            call simple_chdir(gate_root, status)
            call run_nu_local('n_local', 0)
            call check_iteration('nu_local_', 1, 'nu', 'staged with startvol_state01.mrc, digest '//trim(digest)//')', &
                &l_final_after=.true.)
            call check_nu_final('nu_local_')
            call simple_chdir(gate_root, status)
            ! the same over two parts: the final's workers accumulate under automsk=nu without NU filtering
            call run_nu_local('n_local_par2', 2)
            call check_nu_final('nu_local_par2_')
            call simple_chdir(gate_root, status)
            ! a recorded envelope changed or removed after publication stops the next iteration (its own process)
            call enter_stage('n_integrity')
            call run_envfsc_refine('nu', 'yes', truth_abs, 1)
            ! the same grid with other voxels: only its recorded digest can tell
            call changed%new([BOX,BOX,BOX], SMPD)
            call changed%read(envelope)
            call changed%mul(0.5)
            call changed%write(envelope, del_if_exists=.true.)
            call changed%kill
            vol = refine3D_state_vol_fname(1)
            call gate%check('envfsc_changed_envelope_stops', &
                &envfsc_process('changed_envelope', 'nu', 'yes', ' vol1='//posix_quote(vol%to_char())) /= 0)
            call del_file(envelope)
            call gate%check('envfsc_missing_envelope_stops', &
                &envfsc_process('missing_envelope', 'nu', 'yes', ' vol1='//posix_quote(vol%to_char())) /= 0)
            call simple_chdir(gate_root, status)
            ! a distributed continuation carries a curve measured on its own mask convention only; a declined one
            ! is rebuilt from the particles by the startup reconstruction
            call continuation_case('density_density', 'm_density', 'density', 'yes', .false.)
            call continuation_case('density_direct',  'm_density', 'density', 'no',  .true.)
            call continuation_case('density_nu',      'm_density', 'nu',      'yes', .true.)
            call continuation_case('nu_density',      'n_seed',    'density', 'yes', .true.)
            call continuation_case('direct_density',  'm_direct',  'density', 'yes', .true.)
            call check_modes()
        end subroutine run_envfsc_cases

        !> refine3D_local from the nu seed in a directory of its own (over nparts > 1), one iteration and its final
        subroutine run_nu_local( dir, nparts )
            character(len=*), intent(in) :: dir
            integer,          intent(in) :: nparts
            call simple_mkdir(dir)
            call simple_chdir(string(dir), status)
            if( status /= 0 ) THROW_HARD('Could not enter '//dir)
            call cl%set('prg',      'refine3D_local')
            call cl%set('projfile', simple_abspath(filepath(gate_root, 'n_seed/'//PROJNAME//'.simple')))
            call cl%set('automsk',  'nu')
            call cl%set('envfsc',   'yes')
            call cl%set('mkdir',    'yes')
            call cl%set('pgrp',     'c1')
            call cl%set('mskdiam',  MSKDIAM)
            call cl%set('maxits',   1)
            call cl%set('nthr',     nthr)
            if( nparts > 1 ) call cl%set('nparts', nparts)
            call xlocal%execute(cl)
            call cl%kill
        end subroutine run_nu_local

        !> the particle final of an nu refinement here: a valid record whose FSC mask is the last iteration's nu
        !! envelope, kept beside the final and resampled to the native grid
        subroutine check_nu_final( prefix )
            use simple_final_halfmaps,     only: final_fsc_valid, final_voxel_digest
            use simple_defs_fsc,           only: FINAL_NU_ENVELOPE_FBODY
            use simple_test_truth_metrics, only: final_record_field
            use simple_refine3D_fnames,    only: refine3D_nu_envmask_fname
            use simple_fileio,             only: files_identical
            character(len=*), intent(in) :: prefix
            real, allocatable :: vals(:,:,:)
            type(image)       :: kept
            type(string)      :: field, kept_name
            character(len=24) :: digest
            kept_name = FINAL_NU_ENVELOPE_FBODY//'01'//MRC_EXT
            call gate%check('envfsc_'//prefix//'final_record_valid', final_fsc_valid(string('.'), 1, BOX, SMPD))
            field = final_record_field(string('.'), 1, 'mask_origin')
            call gate%check('envfsc_'//prefix//'final_nu_mask', field == 'nu_envelope')
            call gate%check('envfsc_'//prefix//'final_kept_last_envelope', &
                &files_identical(kept_name, refine3D_nu_envmask_fname(1)))
            digest = 'none'
            if( file_exists(kept_name) )then
                call kept%read_and_crop(kept_name, SMPD, BOX, SMPD)
                vals = kept%get_rmat()
                vals = min(1., max(0., vals))
                call kept%set_rmat(vals, .false.)
                write(digest,'(I0)') final_voxel_digest(kept)
                call kept%kill
            endif
            field = final_record_field(string('.'), 1, 'mask_digest')
            call gate%check('envfsc_'//prefix//'final_mask_is_the_resampled_envelope', field == trim(digest))
        end subroutine check_nu_final

        !> continue=yes over two parts from a producer's project, in a directory of its own
        subroutine continuation_case( tag, producer, automsk, envfsc, l_declined )
            character(len=*), intent(in) :: tag, producer, automsk, envfsc
            logical,          intent(in) :: l_declined
            logical :: l_rebuilt
            call simple_mkdir('c_'//tag)
            call simple_chdir(string('c_'//tag), status)
            if( status /= 0 ) THROW_HARD('Could not enter c_'//tag)
            call simple_copy_file(filepath(gate_root, producer//'/'//PROJNAME//'.simple'), string(PROJNAME//'.simple'))
            call gate%check('envfsc_cont_'//tag//'_runs', &
                &envfsc_process('cont_'//tag, automsk, envfsc, ' continue=yes nparts=2') == 0)
            l_rebuilt = log_has('envfsc_cont_'//tag//'.log', 'STARTUP FSC: rebuilding')
            if( l_declined )then
                call gate%check('envfsc_cont_'//tag//'_declined', l_rebuilt)
            else
                call gate%check('envfsc_cont_'//tag//'_carried', .not. l_rebuilt)
            endif
            call simple_chdir(gate_root, status)
        end subroutine continuation_case

        !> the exit status of one refine3D iteration of this directory's project, run as its own process
        integer function envfsc_process( tag, automsk, envfsc, keys ) result( exitstat )
            use simple_string_utils, only: posix_quote
            character(len=*), intent(in) :: tag, automsk, envfsc, keys
            character(len=4096) :: simple_path
            type(string)        :: cmd
            integer             :: plen
            call get_environment_variable('SIMPLE_PATH', simple_path, length=plen)
            cmd = posix_quote(trim(simple_path)//'/bin/simple_exec')//' prg=refine3D projfile='// &
                &posix_quote(PROJNAME//'.simple')//' mkdir=no'//keys// &
                &' refine=cont objfun=euclid pgrp=c1'// &
                &' mskdiam='//real2str(MSKDIAM)//' lp='//real2str(LP)//' trs='//real2str(TRS)// &
                &' athres_cont='//real2str(ATHRES_CONT)//' filt_mode=nonuniform ml_reg=yes automsk='//automsk// &
                &' envfsc='//envfsc//' postprocess=no startit=2 maxits=1 nthr='//int2str(nthr)// &
                &' > '//posix_quote('envfsc_'//tag//'.log')//' 2>&1'
            call exec_cmdline(cmd, exitstat=exitstat)
            write(logfhandle,'(A,I0)') '>>> CONT_REFINE3D_1JXY ENVFSC '//tag//' exit status: ', exitstat
        end function envfsc_process

        !> whether a line of the text file holds text
        logical function log_has( fname, text ) result( found )
            character(len=*), intent(in) :: fname, text
            character(len=1024) :: line
            integer             :: unit, ios
            found = .false.
            call fopen(unit, file=string(fname), status='old', action='read', iostat=ios)
            if( ios /= 0 ) return
            do
                read(unit,'(A)',iostat=ios) line
                if( ios /= 0 ) exit
                if( index(line, text) == 0 ) cycle
                found = .true.
                exit
            enddo
            call fclose(unit)
        end function log_has

        !> refine3D refine=cont with ML and NU filtering under automsk, from vol1, numbered from startit
        subroutine run_envfsc_refine( automsk, envfsc, vol1, startit, key, val )
            character(len=*),           intent(in) :: automsk, envfsc
            class(string),              intent(in) :: vol1
            integer,                    intent(in) :: startit
            character(len=*), optional, intent(in) :: key, val
            call envfsc_refine_cline(automsk, envfsc, vol1, startit, key, val)
            call xrefine3D%execute(cl)
            call cl%kill
        end subroutine run_envfsc_refine

        subroutine envfsc_refine_cline( automsk, envfsc, vol1, startit, key, val )
            character(len=*),           intent(in) :: automsk, envfsc
            class(string),              intent(in) :: vol1
            integer,                    intent(in) :: startit
            character(len=*), optional, intent(in) :: key, val
            call cl%kill
            call cl%set('prg',         'refine3D')
            call cl%set('projfile',    simple_abspath(string(PROJNAME//'.simple')))
            call cl%set('mkdir',       'no')
            call cl%set('vol1',        vol1)
            call cl%set('refine',      'cont')
            call cl%set('objfun',      'euclid')
            call cl%set('pgrp',        'c1')
            call cl%set('mskdiam',     MSKDIAM)
            call cl%set('lp',          LP)
            call cl%set('trs',         TRS)
            call cl%set('athres_cont', ATHRES_CONT)
            call cl%set('filt_mode',   'nonuniform')
            call cl%set('ml_reg',      'yes')
            call cl%set('automsk',     automsk)
            call cl%set('envfsc',      envfsc)
            call cl%set('postprocess', 'no')
            call cl%set('startit',     startit)
            call cl%set('maxits',      1)
            call cl%set('nthr',        nthr)
            if( present(key) ) call cl%set_from_text(key, val)
        end subroutine envfsc_refine_cline

        !> the iteration's resolution text names its measurement; unless a final replaced them since, its curve's
        !! record names the mask and the reported FSC=0.143 resolution is never coarser than the direct one
        subroutine check_iteration( prefix, iter, mask, mode, l_final_after )
            use simple_halfmap_diagnostics, only: spherical_fsc_valid
            use simple_refine3D_fnames,     only: refine3D_resolution_txt_fbody, refine3D_fsc_fname
            character(len=*),  intent(in) :: prefix, mask, mode
            integer,           intent(in) :: iter
            logical, optional, intent(in) :: l_final_after
            character(len=8)   :: recorded
            character(len=256) :: line, found_mode
            real               :: direct, reported
            integer            :: unit, ios
            found_mode = ''
            call fopen(unit, file=refine3D_resolution_txt_fbody(1, iter), status='old', action='read', iostat=ios)
            if( ios == 0 )then
                do
                    read(unit,'(A)',iostat=ios) line
                    if( ios /= 0 ) exit
                    if( index(line, '>>> FSC MODE') == 1 ) found_mode = adjustl(line(index(line, ':')+1:))
                enddo
                call fclose(unit)
            endif
            write(logfhandle,'(A)') '>>> CONT_REFINE3D_1JXY ENVFSC '//prefix//' FSC MODE: '//trim(found_mode)
            call gate%check('envfsc_'//prefix//'fsc_mode', index(found_mode, mode) > 0)
            if( present(l_final_after) )then
                if( l_final_after ) return
            endif
            call gate%check('envfsc_'//prefix//'record', &
                &spherical_fsc_valid(refine3D_fsc_fname(1), 1, BOX, SMPD, MSKDIAM, fsc_mask=recorded) .and. &
                &trim(recorded) == mask)
            if( mask == 'none' ) return
            direct   = diagnostics_value('direct_fsc0143_A=')
            reported = diagnostics_value('reported_fsc0143_A=')
            call gate%report('envfsc_'//prefix//'direct_fsc0143_A',   direct)
            call gate%report('envfsc_'//prefix//'reported_fsc0143_A', reported)
            call gate%check('envfsc_'//prefix//'never_coarser', direct > 0. .and. reported > 0. .and. &
                &reported <= direct + 1.e-4)
        end subroutine check_iteration

        !> a value of the state's output diagnostics, -1 without it
        real function diagnostics_value( key ) result( val )
            character(len=*), intent(in) :: key
            character(len=128) :: line
            integer            :: unit, ios
            val = -1.
            call fopen(unit, file=string('reconstruct3D_rec_state01_output_diagnostics.txt'), status='old', &
                &action='read', iostat=ios)
            if( ios /= 0 ) return
            do
                read(unit,'(A)',iostat=ios) line
                if( ios /= 0 ) exit
                if( index(line, key) == 1 ) read(line(len(key)+1:),*,iostat=ios) val
            enddo
            call fclose(unit)
        end function diagnostics_value

        !> a timing or count of the iteration's assembly record in dir/BENCH, -1 without it
        real function bench_number( dir, key ) result( val )
            character(len=*), intent(in) :: dir, key
            character(len=256) :: line
            integer            :: unit, ios, ipos
            val = -1.
            call fopen(unit, file=string(dir//'/BENCH/REC_ASSEMBLE_BENCH.txt'), status='old', action='read', iostat=ios)
            if( ios /= 0 ) return
            do
                read(unit,'(A)',iostat=ios) line
                if( ios /= 0 ) exit
                if( index(line, 'rec_assemble '//key) /= 1 ) cycle
                ipos = index(line, ':')
                if( ipos > 0 ) read(line(ipos+1:),*,iostat=ios) val
                exit
            enddo
            call fclose(unit)
        end function bench_number

        !> reconstruct3D at the seeded poses, the iteration's request (sphere_fsc) on the density window of the truth:
        !! the corrected curve in shared memory and over two parts, at one and eight threads
        subroutine check_modes()
            use simple_commanders_rec,  only: commander_rec3D
            use simple_refine3D_fnames, only: refine3D_fsc_fname
            use simple_fileio,          only: file2rarr
            use simple_math_ft,         only: get_resarr
            character(len=*), parameter :: TAGS(4) = [character(len=8) :: 'shm_t1', 'shm_t8', 'par2_t1', 'par2_t4']
            integer,          parameter :: NPARTS(4) = [0, 0, 2, 2], NTHRS(4) = [1, 8, 1, 4]
            type(commander_rec3D) :: xrec
            real, allocatable :: curves(:,:), curve(:), res(:)
            real    :: r05, r0143, crossings(2,4), maxdiff
            integer :: i
            do i = 1,size(TAGS)
                call enter_stage('o_'//trim(TAGS(i)))
                call cl%set('prg',         'reconstruct3D')
                call cl%set('projfile',    simple_abspath(string(PROJNAME//'.simple')))
                call cl%set('mkdir',       'no')
                call cl%set('pgrp',        'c1')
                call cl%set('mskdiam',     MSKDIAM)
                call cl%set('nstates',     1)
                call cl%set('objfun',      'cc')
                call cl%set('ml_reg',      'no')
                call cl%set('automsk',     'density')
                call cl%set('envfsc',      'yes')
                call cl%set('vol1',        truth_abs)
                call cl%set('sphere_fsc',  'yes')
                call cl%set('which_iter',  1)
                call cl%set('postprocess', 'no')
                call cl%set('nthr',        NTHRS(i))
                if( NPARTS(i) > 1 ) call cl%set('nparts', NPARTS(i))
                call xrec%execute(cl)
                call cl%kill
                curve = file2rarr(refine3D_fsc_fname(1))
                if( .not. allocated(curves) ) allocate(curves(size(curve),size(TAGS)), source=0.)
                if( size(curve) == size(curves,1) ) curves(:,i) = curve
                res = get_resarr(BOX, SMPD)
                call get_resolution(curve, res(:size(curve)), r05, r0143)
                crossings(:,i) = [r05, r0143]
                call simple_chdir(gate_root, status)
            enddo
            maxdiff = 0.
            do i = 2,size(TAGS)
                maxdiff = max(maxdiff, maxval(abs(curves(:,i) - curves(:,1))))
            enddo
            call gate%report('envfsc_modes_max_curve_difference', maxdiff)
            call gate%check('envfsc_modes_curves_within_2e-6', maxdiff <= 2.e-6)
            call gate%check('envfsc_modes_same_crossings', all(crossings(1,:) == crossings(1,1)) .and. &
                &all(crossings(2,:) == crossings(2,1)))
        end subroutine check_modes

        ! A base iteration keeps its assembly-owned NU products; a workflow ending replaces them.
        subroutine run_nu_handoff( automsk )
            use, intrinsic :: iso_fortran_env, only: int64
            use simple_defs_fname,             only: NUFILT_SUFFIX, NULOCRES_SUFFIX, PPROC_SUFFIX
            use simple_postprocess_strategy,   only: run_postprocess
            use simple_vol_pproc_policy,       only: state_envelope_fname
            use simple_refine3D_fnames,        only: refine3D_startvol_fname, refine3D_iter_vol_fname, SPHERE_AVG_SUFFIX, &
                &refine3D_nu_envmask_fname
            use simple_refine3D_provenance,    only: refine3D_provenance, provenance_file, local_import_marker, REFSET_OK
            use simple_halfmap_diagnostics,    only: spherical_fsc_valid
            use simple_sigma2_state_file,      only: sigma2_state_digest_file
            use simple_fileio,                 only: file2rarr
            use simple_test_truth_metrics,     only: final_record_field
            character(len=*), intent(in) :: automsk
            character(len=:), allocatable :: prefix, producer, consumer
            class(image),     allocatable :: base_even, base_odd
            real,             allocatable :: base_fsc(:), reported_fsc(:)
            type(refine3D_provenance) :: source_reference
            type(cmdline)             :: replay
            type(string)              :: live_name, replay_name
            type(string)              :: source_files(12+merge(1,0,automsk == 'nu')), staged_files(4), staged_base, producer_dir
            integer(int64)            :: digests(size(source_files))
            integer                   :: j, ref_status, vol_box, halves(NPTCLS)
            real                      :: vol_smpd, saved_lp, used_lp, expected_lp
            logical                   :: support_verified, sigma_found, sphere_avg_recorded
            character(len=STDLEN)     :: message
            type(string)              :: final_bfac
            call simple_chdir(gate_root)
            prefix = ''
            producer = 'k_nu_producer'
            consumer = 'k_nu_local'
            if( automsk == 'nu' )then
                prefix = 'soft_'
                producer = 'l_nu_producer'
                consumer = 'l_nu_local'
            endif
            write(logfhandle,'(A)') '>>> CONT_REFINE3D_1JXY STAGE nu_handoff automsk='//automsk
            call run_refine3D_cont(producer, 'euclid', 0, run_proj, producer_automsk=automsk)
            producer_dir = filepath(gate_root, producer)
            call simple_chdir(producer_dir, status)
            if( status /= 0 ) THROW_HARD('Could not enter the NU producer fixture')
            source_files(1) = simple_abspath(string(PROJNAME//'.simple'))
            call run_proj%get_vol('vol', 1, source_files(2), vol_smpd, vol_box)
            source_files(2) = simple_abspath(source_files(2))
            source_files(3) = add2fbody(source_files(2), MRC_EXT, '_even')
            source_files(4) = add2fbody(source_files(2), MRC_EXT, '_odd')
            call source_reference%new(source_files(2), 'reference', message)
            ref_status = source_reference%validate_reference_set(source_files(5), support_verified, message)
            sphere_avg_recorded = source_reference%contains_file(add2fbody(source_files(2), MRC_EXT, SPHERE_AVG_SUFFIX))
            call source_reference%kill
            call gate%check(prefix//'nu_handoff_producer_reference_set', ref_status == REFSET_OK)
            if( ref_status /= REFSET_OK ) return
            ! the reference is solved on the density window: its display source is the recorded average on the sphere
            call gate%check(prefix//'nu_producer_sphere_average_recorded', sphere_avg_recorded)
            allocate(base_even, base_odd)
            call base_even%new([vol_box,vol_box,vol_box], vol_smpd)
            call base_odd%new([vol_box,vol_box,vol_box], vol_smpd)
            call base_even%read(add2fbody(source_files(3), MRC_EXT, '_unfil'))
            call base_odd%read(add2fbody(source_files(4), MRC_EXT, '_unfil'))
            call base_even%fft()
            call base_odd%fft()
            allocate(base_fsc(base_even%get_filtsz()))
            call base_even%fsc(base_odd, base_fsc)
            reported_fsc = file2rarr(source_files(5))
            call gate%check(prefix//'nu_handoff_base_fsc_shells', size(base_fsc) == size(reported_fsc))
            if( size(base_fsc) == size(reported_fsc) ) &
                &call gate%check(prefix//'nu_handoff_density_fsc_excluded', maxval(abs(base_fsc - reported_fsc)) > 1.e-5)
            call gate%check(prefix//'nu_handoff_spherical_fsc', spherical_fsc_valid(source_files(5),1,vol_box,vol_smpd,MSKDIAM))
            call replay%set('prg','postprocess')
            call replay%set('projfile',source_files(1))
            call replay%set('vol1',source_files(2))
            call replay%set('mkdir','no')
            call replay%set('mirr','no')
            call replay%set('nthr',nthr)
            call run_postprocess(replay)
            call replay%kill
            live_name   = add2fbody(refine3D_iter_vol_fname(1,1),MRC_EXT,PPROC_SUFFIX)
            replay_name = add2fbody(source_files(2),MRC_EXT,PPROC_SUFFIX)
            call gate%check(prefix//'nu_producer_display_present', file_exists(live_name) .and. file_exists(replay_name))
            if( file_exists(live_name) .and. file_exists(replay_name) )then
                call base_even%read(live_name)
                call base_odd%read(replay_name)
                call gate%check(prefix//'nu_producer_display_replay', all(base_even%get_rmat() == base_odd%get_rmat()))
            endif
            if( automsk == 'density' )then
                call base_even%read(state_envelope_fname(1))
                call base_odd%read(add2fbody(source_files(2), MRC_EXT, NULOCRES_SUFFIX))
                expected_lp = calc_lowpass_lim(calc_fourier_index(20.,vol_box,vol_smpd),vol_box,vol_smpd)
                call gate%check('density_cutoff_background_present', any(base_even%get_rmat() == 0.))
                call gate%check('density_cutoff_background_at_rung_one', &
                    &all(base_even%get_rmat() /= 0. .or. base_odd%get_rmat() == expected_lp))
                call gate%check('density_cutoff_core_keeps_finer_rungs', &
                    &any(base_even%get_rmat() == 1. .and. base_odd%get_rmat() < expected_lp))
            endif
            call base_even%kill()
            call base_odd%kill()
            source_files(6) = provenance_file(source_files(2))
            source_files(7) = add2fbody(source_files(2), MRC_EXT, NUFILT_SUFFIX)
            source_files(8) = add2fbody(source_files(3), MRC_EXT, NUFILT_SUFFIX)
            source_files(9) = add2fbody(source_files(4), MRC_EXT, NUFILT_SUFFIX)
            source_files(10) = add2fbody(source_files(2), MRC_EXT, NULOCRES_SUFFIX)
            call run_proj%get_sigma2_state_path(source_files(11), sigma_found)
            call gate%check(prefix//'nu_handoff_producer_committed_sigma', sigma_found)
            if( .not. sigma_found ) return
            source_files(11) = simple_abspath(source_files(11))
            source_files(12) = provenance_file(source_files(11))
            if( automsk == 'nu' ) source_files(13) = filepath(producer_dir, refine3D_nu_envmask_fname(1))
            call gate%check(prefix//'nu_handoff_envelope_membership', &
                &file_exists(filepath(producer_dir, refine3D_nu_envmask_fname(1))) .eqv. (automsk == 'nu'))
            do j = 1,size(source_files)
                digests(j) = sigma2_state_digest_file(source_files(j))
            enddo
            call gate%check(prefix//'nu_handoff_complete_source_bundle', all(digests /= 0_int64))
            if( any(digests == 0_int64) ) return
            call stats%new(1, is_ptcl=.false.)
            call stats%read(string(STATS_FILE))
            saved_lp = stats%get(1, 'LP_NU_HANDOFF')
            call stats%kill
            call gate%check(prefix//'nu_handoff_positive_producer_lp', ieee_is_finite(saved_lp) .and. saved_lp > 0.)
            if( .not. ieee_is_finite(saved_lp) ) return
            if( saved_lp <= 0. ) return
            halves = run_proj%os_ptcl3D%get_all_asint('eo')
            call simple_chdir(gate_root, status)
            call simple_mkdir(consumer)
            call simple_chdir(string(consumer), status)
            if( status /= 0 ) THROW_HARD('Could not enter the NU consumer fixture')
            ! Pass the original project so preflight captures its stores before creating the run directory.
            call cl%set('prg',       'refine3D_local')
            ! A positive handoff consumes the producer's mask policy and its direct spherical FSC.
            call cl%set('automsk',   automsk)
            call cl%set('envfsc',    'no')
            call cl%set('projfile',  source_files(1))
            call cl%set('mkdir',     'yes')
            call cl%set('pgrp',      'c1')
            call cl%set('mskdiam',   MSKDIAM)
            call cl%set('maxits',    1)
            call cl%set('bfac',      0.)
            call cl%set('nthr',      nthr)
            call xlocal%execute(cl)
            call cl%kill
            call gate%check(prefix//'zero_B_consumer_iteration_display', file_exists(refine3D_iter_vol_fname(1,1,PPROC_SUFFIX)))
            final_bfac = final_record_field(string('.'), 1, 'bfac_A2')
            call gate%check(prefix//'zero_B_consumer_final_record_B', final_bfac%to_real() == 0. .and. &
                &final_record_field(string('.'), 1, 'bfac_source') == 'command line')
            call gate%check(prefix//'zero_B_consumer_final_display', file_exists(string('rec_final_state01_pproc.mrc')))
            staged_base = refine3D_startvol_fname(1)
            staged_files(1) = add2fbody(staged_base, MRC_EXT, NUFILT_SUFFIX)
            staged_base = add2fbody(refine3D_startvol_fname(1), MRC_EXT, '_even')
            staged_files(2) = add2fbody(staged_base, MRC_EXT, NUFILT_SUFFIX)
            staged_base = add2fbody(refine3D_startvol_fname(1), MRC_EXT, '_odd')
            staged_files(3) = add2fbody(staged_base, MRC_EXT, NUFILT_SUFFIX)
            staged_base = refine3D_startvol_fname(1)
            staged_files(4) = add2fbody(staged_base, MRC_EXT, NULOCRES_SUFFIX)
            call gate%check(prefix//'nu_handoff_did_not_take_import_fallback', .not. file_exists(local_import_marker(staged_base)))
            do j = 1,size(staged_files)
                call gate%check(prefix//'nu_handoff_staged_constituent_'//int2str(j), &
                    &sigma2_state_digest_file(staged_files(j)) == digests(j+6))
            enddo
            call stats%new(1, is_ptcl=.false.)
            call stats%read(string(STATS_FILE))
            used_lp = stats%get(1, 'LP_MATCHING')
            expected_lp = calc_lowpass_lim(calc_fourier_index(saved_lp, BOX, SMPD), BOX, SMPD)
            ! 1.e-3: slack, not derived
            call gate%check(prefix//'nu_handoff_first_matching_band', ieee_is_finite(used_lp) .and. abs(used_lp-expected_lp) < 1.e-3)
            call gate%check(prefix//'nu_handoff_completed_one_local_iteration', nint(stats%get(1, 'ITERATION')) == 1)
            call gate%check(prefix//'nu_handoff_continuous_work', nint(stats%get(1, 'POSE_CONT_ATTEMPTS')) == NPTCLS)
            call gate%report(prefix//'nu_handoff_producer_lp', saved_lp)
            call gate%report(prefix//'nu_handoff_first_matching_lp', used_lp)
            call stats%kill
            call run_proj%read(simple_abspath(string(PROJNAME//'.simple')))
            call check_no_polar(prefix//'nu_handoff', run_proj)
            call gate%check(prefix//'nu_handoff_half_labels_preserved', all(run_proj%os_ptcl3D%get_all_asint('eo') == halves))
            do j = 1,size(source_files)
                call gate%check(prefix//'nu_handoff_source_preserved_'//int2str(j), &
                    &sigma2_state_digest_file(source_files(j)) == digests(j))
            enddo
            call source_reference%new(source_files(2), 'reference', message)
            ref_status = source_reference%validate_reference_set(source_files(5), support_verified, message)
            call gate%check(prefix//'nu_handoff_source_record_still_valid', ref_status == REFSET_OK)
            call source_reference%kill
            call simple_chdir(gate_root, status)
        end subroutine run_nu_handoff

        !> the truth pose of particle i perturbed by exactly ROT_ERR about a random axis and
        !! SH_ERR in a random direction (as E25 perturbs its seeds)
        subroutine perturb( iptcl )
            integer, intent(in) :: iptcl
            real(dp) :: rotmat(3,3), axis(3), z, azimuth, radial
            real     :: uniform(3)
            call random_number(uniform)
            z       = 2._dp*real(uniform(1),dp) - 1._dp
            azimuth = 2._dp*DPI*real(uniform(2),dp)
            radial  = sqrt(max(0._dp, 1._dp - z*z))
            axis    = [radial*cos(azimuth), radial*sin(azimuth), z]
            rotmat  = right_increment_rotation(real(truth%get_mat(iptcl),dp), real(deg2rad(ROT_ERR),dp)*axis)
            call seeded%os_ptcl3D%set_euler(iptcl, real(dm2euler(rotmat)))
            azimuth = 2._dp*DPI*real(uniform(3),dp)
            call seeded%os_ptcl3D%set_shift(iptcl, truth%get_2Dshift(iptcl) + SH_ERR*real([cos(azimuth), sin(azimuth)]))
        end subroutine perturb

        !> the rotation angle (radians) between the poses of particle i in two fields
        real function geodesic_angle( os1, os2, iptcl )
            class(oris), intent(in) :: os1, os2
            integer,     intent(in) :: iptcl
            real :: m1(3,3), m2(3,3)
            m1 = os1%get_mat(iptcl)
            m2 = os2%get_mat(iptcl)
            geodesic_angle = acos(max(-1., min(1., (sum(m1*m2) - 1.)/2.)))
        end function geodesic_angle

        !> median rotation (deg) and shift (pixels) errors against the truth (or against ref), and the
        !! fraction of particles inside the basin width at LP
        subroutine pose_errors( os, med_rot_out, med_sh_out, basin_out, ref )
            class(oris),           intent(in)  :: os
            real,                  intent(out) :: med_rot_out, med_sh_out, basin_out
            class(oris), optional, intent(in)  :: ref
            real    :: rot(NPTCLS), sh(NPTCLS)
            integer :: j
            do j = 1, NPTCLS
                if( present(ref) )then
                    rot(j) = geodesic_angle(os, ref, j)
                    sh(j)  = norm2(os%get_2Dshift(j) - ref%get_2Dshift(j))
                else
                    rot(j) = geodesic_angle(os, truth, j)
                    sh(j)  = norm2(os%get_2Dshift(j) - truth%get_2Dshift(j))
                endif
            enddo
            basin_out   = real(count(rot <= LP/(MSKDIAM/2.)))/real(NPTCLS)
            med_rot_out = rad2deg(median_nocopy(rot))
            med_sh_out  = median_nocopy(sh)
        end subroutine pose_errors

        !> The median rotation error (deg) against the truth up to the declared D2 of 1JYX, over the
        !! particles sel (all by default)
        real function sym_err( os, sel )
            class(oris),       intent(in) :: os
            logical, optional, intent(in) :: sel(NPTCLS)
            real    :: re(3,3,NPTCLS), rt(3,3,NPTCLS), errs(NPTCLS)
            logical :: lsel(NPTCLS)
            integer :: j
            lsel = .true.
            if( present(sel) ) lsel = sel
            do j = 1, NPTCLS
                re(:,:,j) = os%get_mat(j)
                rt(:,:,j) = truth%get_mat(j)
            enddo
            errs    = group_errors(re, rt, d2ops)
            sym_err = median(pack(errs, lsel))
        end function sym_err

        !> a run directory under the gate holding a copy of the seeded project; entered
        subroutine enter_stage( dir )
            character(len=*), intent(in) :: dir
            call simple_mkdir(dir)
            call simple_chdir(string(dir), status)
            if( status /= 0 ) THROW_HARD('Could not enter '//dir)
            call seeded%write(simple_abspath(string(PROJNAME//'.simple'), check_exists=.false.))
        end subroutine enter_stage

        !> one refine3D refine=cont pass against the truth reference with the E25 bounds;
        !! nparts > 0 distributes it
        subroutine run_refine3D_cont( dir, objfun, nparts, out, producer_automsk )
            use simple_defs_fname,      only: PPROC_SUFFIX
            use simple_refine3D_fnames, only: refine3D_state_vol_fname, refine3D_iter_vol_fname
            use simple_syslib,          only: simple_list_files
            character(len=*),           intent(in)    :: dir, objfun
            integer,                    intent(in)    :: nparts
            class(sp_project),          intent(inout) :: out
            character(len=*), optional, intent(in)    :: producer_automsk
            type(string), allocatable :: bench_parts(:)
            call enter_stage(dir)
            call cl%set('prg',      'refine3D')
            call cl%set('projfile', simple_abspath(string(PROJNAME//'.simple')))
            call cl%set('mkdir',    'no')
            call cl%set('vol1',     truth_abs)
            call cl%set('refine',   'cont')
            call cl%set('objfun',   objfun)
            call cl%set('pgrp',     'c1')
            call cl%set('mskdiam',  MSKDIAM)
            call cl%set('lp',       LP)
            call cl%set('trs',      TRS)
            call cl%set('athres_cont', ATHRES_CONT)
            if( present(producer_automsk) )then
                call cl%set('filt_mode', 'nonuniform')
                call cl%set('ml_reg',    'yes')
                call cl%set('automsk',   producer_automsk)
                call cl%set('envfsc',    'no')
                call cl%set('postprocess','yes')
            endif
            call cl%set('maxits',   1)
            if( nparts > 0 )then
                call cl%set('nparts', nparts)
                call cl%set('nthr',   max(1, nthr/nparts))
            else
                call cl%set('nthr',   nthr)
            endif
            call xrefine3D%execute(cl)
            call cl%kill
            ! the iteration's display carries its number
            call gate%check(dir(1:1)//'_one_iteration_display', &
                &file_exists(add2fbody(refine3D_iter_vol_fname(1,1), MRC_EXT, PPROC_SUFFIX)))
            call gate%check(dir(1:1)//'_no_unnumbered_display', &
                &.not. file_exists(add2fbody(refine3D_state_vol_fname(1), MRC_EXT, PPROC_SUFFIX)))
            ! the path: a distributed run recorded its last part, so it ran as nparts worker jobs
            if( nparts > 0 )then
                call simple_list_files('BENCH/*PART'//int2str(nparts)//'*', bench_parts)
                call gate%check(dir(1:1)//'_ran_'//int2str(nparts)//'_parts', size(bench_parts) > 0)
            endif
            call out%read(simple_abspath(string(PROJNAME//'.simple')))
            call check_no_polar(dir(1:1), out)
            call simple_chdir(gate_root, status)
        end subroutine run_refine3D_cont

        !> two trailing refine3D refine=neigh iterations over 30% samples, with or without the continuous pass
        !! (stage f); the last assembly must represent the N of the final project (C1 of the aftermath)
        subroutine run_refine3D_discrete( dir, pose_cont, out )
            character(len=*),  intent(in)    :: dir, pose_cont
            class(sp_project), intent(inout) :: out
            integer, allocatable :: nrep(:), nsmp(:)
            type(trail_chain_manifest) :: manifest
            integer                    :: mstatus
            call enter_stage(dir)
            call cl%set('prg',         'refine3D')
            call cl%set('projfile',    simple_abspath(string(PROJNAME//'.simple')))
            call cl%set('mkdir',       'no')
            call cl%set('vol1',        truth_abs)
            call cl%set('refine',      'neigh')
            call cl%set('pose_cont',   pose_cont)
            call cl%set('objfun',      'euclid')
            call cl%set('pgrp',        'c1')
            call cl%set('mskdiam',     MSKDIAM)
            call cl%set('lp',          LP)
            call cl%set('trs',         TRS)
            call cl%set('athres_cont', ATHRES_CONT)
            call cl%set('update_frac', FOLLOWUP_UPDATE_FRAC)
            call cl%set('trail_rec',   'yes')
            call cl%set('maxits',      FOLLOWUP_MAXITS)
            call cl%set('nthr',        nthr)
            call xrefine3D%execute(cl)
            call cl%kill
            call out%read(simple_abspath(string(PROJNAME//'.simple')))
            call manifest%read(refine3D_rec_trail_manifest_fname(1), mstatus)
            call out%os_ptcl3D%get_group_update_counts('state', 1, nrep, nsmp)
            call gate%check(dir//'_trailing_population_of_the_current_sample', &
                &mstatus == TRAIL_MANIFEST_OK .and. nint(manifest%get_mrep()) == nrep(1))
            call gate%report(dir//'_trailing_represented_population', manifest%get_mrep())
            call manifest%kill
            call simple_chdir(gate_root, status)
        end subroutine run_refine3D_discrete

        !> the floors of E25 at 8 A on the poses of a refine3D refine=cont pass, and its negative
        !! control: the same poses against the shuffled truth fail the rotation and basin floors
        subroutine gate_e25( tag, out )
            character(len=*),  intent(in)    :: tag
            class(sp_project), intent(inout) :: out
            call pose_errors(out%os_ptcl3D, med_rot, med_sh, basin)
            call gate%metric(tag//'_median_rotation_error_deg', med_rot, MAX_MED_ROT, med_rot <= MAX_MED_ROT, upper=.true.)
            call gate%metric(tag//'_median_shift_error_px',     med_sh,  MAX_MED_SH,  med_sh  <= MAX_MED_SH, upper=.true.)
            call gate%metric(tag//'_fraction_in_basin_8A',      basin,   MIN_BASIN,   basin   >= MIN_BASIN)
            call gate%report(tag//'_mean_corr_cart', out%os_ptcl3D%get_avg('corr_cart'))
            call pose_errors(out%os_ptcl3D, med_rot, med_sh, basin, ref=shuffled)
            call gate%report(tag//'_control_shuffled_median_rotation_error_deg', med_rot)
            call gate%report(tag//'_control_shuffled_fraction_in_basin_8A', basin)
            call gate%check(tag//'_control_shuffled_fails_the_rotation_ceiling', .not. (med_rot <= MAX_MED_ROT))
            call gate%check(tag//'_control_shuffled_fails_the_basin_floor', .not. (basin >= MIN_BASIN))
        end subroutine gate_e25

        !> stage d: no polar reprojection model, no readout record of a probabilistic part, and the seed's
        !! projection direction in every particle (a discrete pass would assign its own)
        subroutine check_no_polar( tag, out )
            character(len=*),  intent(in) :: tag
            class(sp_project), intent(in) :: out
            type(string), allocatable :: files(:)
            integer :: j, npolar
            logical :: l_seed_proj
            npolar = 0
            if( file_exists(refine3D_reproj_model_fname('even')) ) npolar = npolar + 1
            if( file_exists(refine3D_reproj_model_fname('odd'))  ) npolar = npolar + 1
            call simple_list_files('prob_readout_part*', files)
            npolar = npolar + size(files)
            call gate%check('d_'//tag//'_no_polar_model_or_probability_table', npolar == 0)
            l_seed_proj = .true.
            do j = 1, NPTCLS
                if( out%os_ptcl3D%get_proj(j) /= 1 ) l_seed_proj = .false.
            enddo
            call gate%check('d_'//tag//'_no_discrete_pass_assigned_a_projection', l_seed_proj)
            call simple_list_files('*', files)
            call gate%report('d_'//tag//'_files_in_run_directory', real(size(files)))
        end subroutine check_no_polar

    end subroutine run_cont_refine3D_gate

    !> simple_test_exec test=cont_refine3D_bench [suite=local|capture|final|final_planted|calibration|nu_planted|list]
    !! [nptcls=<n>] [snr=<x>] [nparts=<n>] [nthr=<n>]: a measurement, no assertion; outputs stay in a new
    !! ./cont_refine3D_bench. The final suites take the stage's mask, ML, filter, crop and postprocess keys, projfile=.
    module subroutine exec_test_cont_refine3D_bench( self, cline )
        use simple_ui, only: make_ui
        class(commander_test_cont_refine3D_bench), intent(inout) :: self
        class(cmdline),                            intent(inout) :: cline
        character(len=12), parameter   :: STAGE_KEYS(6) = [character(len=12) :: 'automsk', 'mskfile', 'ml_reg', &
            &'filt_mode', 'box_crop', 'postprocess']
        class(parameters), allocatable :: params
        class(cmdline),    allocatable :: stage
        type(string) :: cwd_saved, root, suite, objfun, projfile_in
        integer      :: nthr, nparts, nptcls, status, i
        real         :: snr
        logical      :: l_final
        suite       = ''
        objfun      = ''
        projfile_in = ''
        nparts      = 0
        if( cline%defined('suite')  ) suite  = cline%get_carg('suite')
        l_final = suite == 'final' .or. suite == 'final_planted' .or. suite == 'calibration' .or. suite == 'nu_planted'
        nptcls = CONT_BENCH_NPTCLS
        snr    = CONT_BENCH_SNR
        if( l_final )then
            nptcls = FINAL_BENCH_NPTCLS
            snr    = FINAL_BENCH_SNR
        endif
        if( cline%defined('objfun') ) objfun = cline%get_carg('objfun')
        if( cline%defined('nparts') ) nparts = cline%get_iarg('nparts')
        if( cline%defined('nptcls') ) nptcls = cline%get_iarg('nptcls')
        if( cline%defined('snr')    ) snr    = cline%get_rarg('snr')
        select case(suite%to_char())
            case('list')
                write(logfhandle,'(a)') 'Available suites for cont_refine3D_bench: local, capture, final, final_planted, '//&
                    &'calibration, nu_planted'
                return
            case('', 'local', 'capture', 'final', 'final_planted', 'calibration', 'nu_planted')
            case default
                THROW_HARD('no sub-suite '//suite%to_char()//' in cont_refine3D_bench; use suite=list')
        end select
        if( l_final )then
            ! the stage the final continues from; the keys configure calc_final_rec, not this commander
            allocate(stage)
            do i = 1, size(STAGE_KEYS)
                if( .not. cline%defined(trim(STAGE_KEYS(i))) ) cycle
                select case(trim(STAGE_KEYS(i)))
                    case('box_crop')
                        call stage%set('box_crop', cline%get_iarg('box_crop'))
                    case('mskfile')
                        call stage%set('mskfile', simple_abspath(cline%get_carg('mskfile')))
                    case default
                        call stage%set(trim(STAGE_KEYS(i)), cline%get_carg(trim(STAGE_KEYS(i))))
                end select
                call cline%delete(trim(STAGE_KEYS(i)))
            enddo
            if( cline%defined('projfile') )then
                projfile_in = simple_abspath(cline%get_carg('projfile'))
                call cline%delete('projfile')
            endif
        endif
        select case(objfun%to_char())
            case('', 'euclid', 'cc')
            case default
                THROW_HARD('cont_refine3D_bench runs objfun=euclid or objfun=cc')
        end select
        if( nparts < 0 .or. nptcls < 1 .or. .not. snr > 0. ) THROW_HARD('cont_refine3D_bench needs nparts >= 0, nptcls >= 1, snr > 0')
        ! these configure the child programs, not this commander
        call cline%delete('suite')
        call cline%delete('objfun')
        call cline%delete('nparts')
        call cline%delete('nptcls')
        call cline%delete('snr')
        call make_ui
        call simple_getcwd(cwd_saved)
        allocate(params)
        call params%new(cline)
        nthr = params%nthr
        deallocate(params)
        root = filepath(cwd_saved, CONT_BENCH_DIR)
        ! a benchmark never replaces an earlier one
        if( dir_exists(root) ) THROW_HARD('move the previous '//CONT_BENCH_DIR//' away before a new benchmark')
        call simple_mkdir(root)
        call simple_chdir(root, status)
        if( status /= 0 ) THROW_HARD('could not enter '//CONT_BENCH_DIR)
        if( l_final )then
            call run_final_bench(suite%to_char(), stage, projfile_in, nthr, nparts, nptcls, snr)
            call stage%kill
            deallocate(stage)
        else
            call run_cont_refine3D_bench(suite%to_char(), objfun%to_char(), nthr, nparts, nptcls, snr)
        endif
        call simple_chdir(cwd_saved, status)
        if( status /= 0 ) THROW_HARD('could not return to '//cwd_saved%to_char())
        CWD_GLOB = cwd_saved%to_char()
        write(logfhandle,'(a)') '>>> CONT_REFINE3D_BENCH: run directories, BENCH/ and metrics.tsv in '//root%to_char()
        call simple_end('**** SIMPLE_TEST_CONT_REFINE3D_BENCH NORMAL STOP ****')
    end subroutine exec_test_cont_refine3D_bench

    !> The benchmark's cases: per regime, the truth perturbed by the regime's error, then one refine3D
    !! refine=cont pass per objective on the native grid and the production joint route, against the
    !! reconstruction at the truth poses: the reference a converged refinement leaves, on the particles'
    !! scale, which euclid's Gauss-Newton matrix assumes. local covers the error a discrete search leaves, in a
    !! finishing band; capture is E25's error and band under a wider rotation bound. Pose errors against
    !! the truth go to metrics.tsv as reports.
    subroutine run_cont_refine3D_bench( suite, objfun, nthr, nparts, nptcls, snr )
        use simple_atoms,                 only: atoms
        use simple_molecule_data,         only: molecule_data
        use simple_test_molecule_fixture, only: betagal_1jyx
        use simple_commanders_rec,        only: commander_rec3D
        use simple_commanders_refine3D,   only: commander_refine3D
        use simple_refine3D_fnames,       only: refine3D_state_vol_fname
        use simple_cartft_pose_opt,       only: right_increment_rotation
        use simple_test_gate,             only: test_gate
        character(len=*), intent(in) :: suite, objfun
        integer,          intent(in) :: nthr, nparts, nptcls
        real,             intent(in) :: snr
        character(len=*), parameter :: ATOM_VOL   = '1JYX_atoms.mrc'
        character(len=*), parameter :: PTCL_STK   = 'simulated_particles.mrc'
        character(len=*), parameter :: TRUTH_ORIS = 'simulated_oris.txt'
        character(len=*), parameter :: PROJNAME   = 'cont_bench'
        character(len=*), parameter :: REF_DIR    = 'reference'
        real,             parameter :: MSKDIAM    = 120. !< Angstroms, as E25
        real,             parameter :: TRS_A      = 6.5  !< Angstroms, E25's 5 pixels
        real,             parameter :: LOCAL_ROT  = 2.,  LOCAL_SH_A  = 1.,  LOCAL_LP  = 3.
        ! the capture bound clears the seed error, so no particle's optimum lies against it
        real,              parameter   :: CAPTURE_ROT       = 15., CAPTURE_SH_A = 2.6, CAPTURE_LP = 8., CAPTURE_ATHRES = 20.
        integer,           parameter   :: PERTURBATION_SEED = 20260915
        class(cmdline),    allocatable :: cl
        class(sp_project), allocatable :: seeded, out
        type(commander_simulate_particles) :: xsim
        type(commander_new_project)        :: xnew_project
        type(commander_rec3D)              :: xrec
        type(commander_refine3D)           :: xrefine3D
        type(atoms)                        :: molecule
        type(molecule_data)                :: mol
        type(oris)                         :: truth
        type(ctfparams)                    :: ctfvars
        type(test_gate)                    :: gate
        type(string)                       :: bench_root, stk_abs, ref_abs
        real                               :: smpd, med_rot, med_sh, basin
        integer                            :: i, status
        allocate(cl, seeded, out)
        smpd = CONT_BENCH_EXTENT/real(CONT_BENCH_BOX)
        write(logfhandle,'(a)') '>>> CONT_REFINE3D_BENCH: refine=cont benchmark'
        call simple_getcwd(bench_root)
        call gate%new(filepath(bench_root, 'metrics.tsv'))
        call gate%report('setting_box',    real(CONT_BENCH_BOX))
        call gate%report('setting_smpd',   smpd)
        call gate%report('setting_nptcls', real(nptcls))
        call gate%report('setting_snr',    snr)
        call gate%report('setting_nthr',   real(nthr))
        call gate%report('setting_nparts', real(nparts))
        ! ---- the truth: 1JYX centred ----
        mol = betagal_1jyx()
        call molecule%pdb2mrc(volfile=string(ATOM_VOL), smpd=smpd, mol=mol, center_pdb=.true., &
            &vol_dim=[CONT_BENCH_BOX,CONT_BENCH_BOX,CONT_BENCH_BOX])
        call molecule%kill
        ! ---- particles: the CTF spread of E25, no simulated shift ----
        call cl%set('prg',      'simulate_particles')
        call cl%set('vol1',     ATOM_VOL)
        call cl%set('smpd',     smpd)
        call cl%set('mskdiam',  MSKDIAM)
        call cl%set('nthr',     nthr)
        call cl%set('nptcls',   nptcls)
        call cl%set('pgrp',     'c1')
        call cl%set('snr',      snr)
        call cl%set('ctf',      'yes')
        call cl%set('kv',       300.)
        call cl%set('cs',       2.7)
        call cl%set('fraca',    0.1)
        call cl%set('defocus',  1.5)
        call cl%set('dferr',    0.5)
        call cl%set('astigerr', 0.1)
        call cl%set('bfac',     0.)
        call cl%set('sherr',    0.)
        call xsim%execute(cl)
        call cl%kill
        stk_abs = simple_abspath(string(PTCL_STK))
        call truth%new(nptcls, is_ptcl=.true.)
        call truth%read(string(TRUTH_ORIS), [1,nptcls])
        ! ---- the project: truth CTF and poses, the fields of a discrete workflow ----
        call cl%set('projname',  PROJNAME)
        call cl%set('qsys_name', 'local')
        call xnew_project%execute(cl) ! creates and enters PROJNAME/
        call cl%kill
        call seeded%read(simple_abspath(string(PROJNAME//'.simple')))
        ctfvars%smpd    = smpd
        ctfvars%kv      = 300.
        ctfvars%cs      = 2.7
        ctfvars%fraca   = 0.1
        ctfvars%ctfflag = CTFFLAG_YES
        call seeded%add_stk(stk_abs, ctfvars)
        call seeded%os_cls2D%new(1, is_ptcl=.false.)
        call seeded%os_cls2D%set_all2single('state', 1.)
        do i = 1, nptcls
            call seeded%os_ptcl3D%set(i, 'dfx',    truth%get(i, 'dfx'))
            call seeded%os_ptcl3D%set(i, 'dfy',    truth%get(i, 'dfy'))
            call seeded%os_ptcl3D%set(i, 'angast', truth%get(i, 'angast'))
            call seeded%os_ptcl3D%set_state(i, 1)
            call seeded%os_ptcl3D%set(i, 'eo',   real(mod(i,2)))
            call seeded%os_ptcl3D%set(i, 'proj', 1.)
            call seeded%os_ptcl3D%set_euler(i, truth%get_euler(i))
            call seeded%os_ptcl3D%set_shift(i, truth%get_2Dshift(i))
            call seeded%os_ptcl2D%set(i, 'class', 1.)
            call seeded%os_ptcl2D%set(i, 'corr',  0.5)
            call seeded%os_ptcl2D%set(i, 'dfx',    truth%get(i, 'dfx'))
            call seeded%os_ptcl2D%set(i, 'dfy',    truth%get(i, 'dfy'))
            call seeded%os_ptcl2D%set(i, 'angast', truth%get(i, 'angast'))
            call seeded%os_ptcl2D%set_state(i, 1)
        enddo
        call simple_chdir(bench_root, status)
        if( status /= 0 ) THROW_HARD('could not return to the benchmark directory')
        ! ---- the reference: the reconstruction at the truth poses, with its own halves ----
        call simple_mkdir(REF_DIR)
        call simple_chdir(string(REF_DIR), status)
        if( status /= 0 ) THROW_HARD('could not enter '//REF_DIR)
        call seeded%write(simple_abspath(string(PROJNAME//'.simple'), check_exists=.false.))
        call cl%set('prg',      'reconstruct3D')
        call cl%set('projfile', simple_abspath(string(PROJNAME//'.simple')))
        call cl%set('mkdir',    'no')
        call cl%set('oritype',  'ptcl3D')
        call cl%set('nstates',  1)
        call cl%set('pgrp',     'c1')
        call cl%set('mskdiam',  MSKDIAM)
        call cl%set('nthr',     nthr)
        call xrec%execute(cl)
        call cl%kill
        ref_abs = simple_abspath(refine3D_state_vol_fname(1))
        call simple_chdir(bench_root, status)
        if( status /= 0 ) THROW_HARD('could not return to the benchmark directory')
        ! ---- the cases: poses per regime ----
        if( suite /= 'capture' ) call run_regime('local',  LOCAL_ROT,  LOCAL_SH_A,  LOCAL_LP,  0.)
        if( suite /= 'local'  ) call run_regime('capture', CAPTURE_ROT, CAPTURE_SH_A, CAPTURE_LP, CAPTURE_ATHRES)
        call gate%kill
        call seeded%kill
        call out%kill
        call truth%kill

    contains

        !> the seeds of one regime, the truth perturbed by exactly rot_err (deg) and sh_err_a (A), and its
        !! cases; athres_cont 0 keeps the production default
        subroutine run_regime( regime, rot_err, sh_err_a, lp, athres_cont )
            character(len=*), intent(in) :: regime
            real,             intent(in) :: rot_err, sh_err_a, lp, athres_cont
            call set_fixed_seed(PERTURBATION_SEED)
            do i = 1, nptcls
                call perturb(i, rot_err, sh_err_a/smpd)
            enddo
            call pose_errors(seeded%os_ptcl3D, lp, med_rot, med_sh, basin)
            call gate%report(regime//'_seed_median_rotation_error_deg', med_rot)
            call gate%report(regime//'_seed_median_shift_error_A',      med_sh)
            if( objfun /= 'cc'     ) call run_case(regime//'_euclid', 'euclid', lp, athres_cont)
            if( objfun /= 'euclid' ) call run_case(regime//'_cc',     'cc',     lp, athres_cont)
        end subroutine run_regime

        !> one refine3D refine=cont pass in bench_root/tag; nparts > 0 distributes it
        subroutine run_case( tag, case_objfun, lp, athres_cont )
            character(len=*), intent(in) :: tag, case_objfun
            real,             intent(in) :: lp, athres_cont
            write(logfhandle,'(a)') '>>> CONT_REFINE3D_BENCH CASE '//tag
            call simple_mkdir(tag)
            call simple_chdir(string(tag), status)
            if( status /= 0 ) THROW_HARD('could not enter '//tag)
            call seeded%write(simple_abspath(string(PROJNAME//'.simple'), check_exists=.false.))
            call cl%set('prg',      'refine3D')
            call cl%set('projfile', simple_abspath(string(PROJNAME//'.simple')))
            call cl%set('mkdir',    'no')
            call cl%set('vol1',     ref_abs)
            call cl%set('refine',   'cont')
            call cl%set('objfun',   case_objfun)
            call cl%set('pgrp',     'c1')
            call cl%set('mskdiam',  MSKDIAM)
            call cl%set('lp',       lp)
            call cl%set('trs',      TRS_A/smpd)
            if( athres_cont > 0. ) call cl%set('athres_cont', athres_cont)
            call cl%set('maxits',   1)
            if( nparts > 0 )then
                call cl%set('nparts', nparts)
                call cl%set('nthr',   max(1, nthr/nparts))
            else
                call cl%set('nthr',   nthr)
            endif
            call xrefine3D%execute(cl)
            call cl%kill
            call out%read(simple_abspath(string(PROJNAME//'.simple')))
            call pose_errors(out%os_ptcl3D, lp, med_rot, med_sh, basin)
            call gate%report(tag//'_median_rotation_error_deg', med_rot)
            call gate%report(tag//'_median_shift_error_A',      med_sh)
            call gate%report(tag//'_fraction_in_basin',         basin)
            call gate%report(tag//'_mean_corr_cart',            out%os_ptcl3D%get_avg('corr_cart'))
            call gate%report(tag//'_improved_fraction',         out%os_ptcl3D%get_avg('pose_cont_improved'))
            call simple_chdir(bench_root, status)
            if( status /= 0 ) THROW_HARD('could not return to the benchmark directory')
        end subroutine run_case

        !> the truth pose of particle iptcl perturbed by exactly rot_err (deg) about a random axis and
        !! sh_err (pixels) in a random direction, as E25 perturbs its seeds
        subroutine perturb( iptcl, rot_err, sh_err )
            integer, intent(in) :: iptcl
            real,    intent(in) :: rot_err, sh_err
            real(dp) :: rotmat(3,3), axis(3), z, azimuth, radial
            real     :: uniform(3)
            call random_number(uniform)
            z       = 2._dp*real(uniform(1),dp) - 1._dp
            azimuth = 2._dp*DPI*real(uniform(2),dp)
            radial  = sqrt(max(0._dp, 1._dp - z*z))
            axis    = [radial*cos(azimuth), radial*sin(azimuth), z]
            rotmat  = right_increment_rotation(real(truth%get_mat(iptcl),dp), real(deg2rad(rot_err),dp)*axis)
            call seeded%os_ptcl3D%set_euler(iptcl, real(dm2euler(rotmat)))
            azimuth = 2._dp*DPI*real(uniform(3),dp)
            call seeded%os_ptcl3D%set_shift(iptcl, truth%get_2Dshift(iptcl) + sh_err*real([cos(azimuth), sin(azimuth)]))
        end subroutine perturb

        !> median rotation (deg) and shift (A) errors against the truth, and the fraction of particles
        !! inside the basin width at lp
        subroutine pose_errors( os, lp, med_rot_out, med_sh_out, basin_out )
            class(oris), intent(in)  :: os
            real,        intent(in)  :: lp
            real,        intent(out) :: med_rot_out, med_sh_out, basin_out
            real, allocatable :: rot(:), sh(:)
            real(dp) :: m1(3,3), m2(3,3)
            integer  :: j
            allocate(rot(nptcls), sh(nptcls))
            do j = 1, nptcls
                m1 = real(os%get_mat(j), dp)
                m2 = real(truth%get_mat(j), dp)
                ! the chord form: acos of a single-precision trace resolves only about 0.002 degrees near zero
                rot(j) = real(2._dp*asin(min(1._dp, sqrt(sum((m1 - m2)**2))/(2._dp*sqrt(2._dp)))))
                sh(j)  = smpd*norm2(os%get_2Dshift(j) - truth%get_2Dshift(j))
            enddo
            basin_out   = real(count(rot <= lp/(MSKDIAM/2.)))/real(nptcls)
            med_rot_out = rad2deg(median_nocopy(rot))
            med_sh_out  = median_nocopy(sh)
        end subroutine pose_errors

    end subroutine run_cont_refine3D_bench

    !> The A4 fixture (the simulated 1JYX stack at its generating poses; *_planted: phases random beyond shell 31) or
    !! projfile's particles, a lag-one reference, then calc_final_rec (final*), the iteration FSC corrected in each
    !! mask against the truth (calibration) or an NU refinement under envfsc=yes (nu_planted); numbers to metrics.tsv.
    subroutine run_final_bench( mode, stage, projfile_in, nthr, nparts, nptcls, snr )
        use simple_atoms,                 only: atoms
        use simple_molecule_data,         only: molecule_data
        use simple_test_molecule_fixture, only: betagal_1jyx
        use simple_commanders_rec,        only: commander_rec3D
        use simple_final_rec,             only: calc_final_rec
        use simple_refine3D_fnames,       only: refine3D_fsc_fname, refine3D_state_vol_fname
        use simple_test_gate,             only: test_gate
        use simple_test_utils,            only: offset_seed
        use simple_image,                 only: image
        use simple_image_msk,             only: image_msk
        use simple_estimate_ssnr,         only: get_resolution
        use simple_math_ft,               only: get_resarr
        use simple_fileio,                only: file2rarr
        use simple_syslib,                only: simple_list_files, get_current_rss_bytes
        use simple_rnd,                   only: rnd_key, rnd_scope, RND_PROG_FSC, RND_PASS_DIAG
        use simple_bench_io,              only: BENCH_DIR
        use simple_defs_solve3D,          only: FINAL_FSC_SUFFIX
        use simple_test_truth_metrics,    only: published_final_fsc_matches, final_record_field, compare_to_truth
        character(len=*), intent(in)    :: mode
        class(cmdline),   intent(inout) :: stage
        class(string),    intent(in)    :: projfile_in
        integer,          intent(in)    :: nthr, nparts, nptcls
        real,             intent(in)    :: snr
        character(len=*),  parameter   :: ATOM_VOL    = '1JYX_atoms.mrc'
        character(len=*),  parameter   :: PTCL_STK    = 'simulated_particles.mrc'
        character(len=*),  parameter   :: PLANTED_STK = 'planted_particles.mrc'
        character(len=*),  parameter   :: TRUTH_ORIS  = 'simulated_oris.txt'
        character(len=*),  parameter   :: PROJNAME    = 'final_bench'
        character(len=*),  parameter   :: FINAL_DIR   = 'final'
        character(len=*),  parameter   :: FINAL_LOG   = 'final_bench.log'
        integer,           parameter   :: BOX = 144, PLANTED_SHELL = 31, PLANT_SEED = 20261207
        real,              parameter   :: SMPD = 1.3, MSKDIAM = 120., LP_SNAPSHOT = 8.
        class(cmdline),    allocatable :: cl
        class(sp_project), allocatable :: spproj
        class(parameters), allocatable :: params
        type(string),      allocatable :: bench_files(:)
        real,              allocatable :: fsc(:), res(:)
        type(commander_simulate_particles) :: xsim
        type(commander_new_project)        :: xnew_project
        type(commander_rec3D)              :: xrec
        type(atoms)                        :: molecule
        type(molecule_data)                :: mol
        type(oris)                         :: truth
        type(ctfparams)                    :: ctfvars
        type(test_gate)                    :: gate
        type(string)                       :: bench_root, stk_abs, projfile, truth_abs, final_root, postprocess
        integer(timer_int_kind)            :: t0
        real(timer_int_kind)               :: rt_final
        integer(int64)                     :: rss_before, rss_peak
        integer                            :: i, status, ldim(3), n, box_native, box_stage, saved_log, funit
        integer(int64)                     :: nrecords, nrequests, nbytes, ninserted
        real                               :: smpd_native, bfac, rt_assembly
        logical                            :: l_bfac, l_ml, l_record, l_planted
        allocate(cl, spproj, params)
        l_planted = mode == 'final_planted' .or. mode == 'nu_planted'
        write(logfhandle,'(a)') '>>> CONT_REFINE3D_BENCH: final reconstruction'
        call simple_getcwd(bench_root)
        call gate%new(filepath(bench_root, 'metrics.tsv'))
        call simple_mkdir(FINAL_DIR)
        final_root = simple_abspath(string(FINAL_DIR))
        projfile   = filepath(final_root, string(PROJNAME//'.simple'))
        truth_abs  = ''
        if( projfile_in%is_blank() )then
            ! ---- the truth: 1JYX centred; particles with the CTF spread of E25, no simulated shift ----
            mol = betagal_1jyx()
            call molecule%pdb2mrc(volfile=string(ATOM_VOL), smpd=SMPD, mol=mol, center_pdb=.true., vol_dim=[BOX,BOX,BOX])
            call molecule%kill
            truth_abs = simple_abspath(string(ATOM_VOL))
            call cl%set('prg',      'simulate_particles')
            call cl%set('vol1',     ATOM_VOL)
            call cl%set('smpd',     SMPD)
            call cl%set('mskdiam',  MSKDIAM)
            call cl%set('nthr',     nthr)
            call cl%set('nptcls',   nptcls)
            call cl%set('pgrp',     'c1')
            call cl%set('snr',      snr)
            call cl%set('ctf',      'yes')
            call cl%set('kv',       300.)
            call cl%set('cs',       2.7)
            call cl%set('fraca',    0.1)
            call cl%set('defocus',  1.5)
            call cl%set('dferr',    0.5)
            call cl%set('astigerr', 0.1)
            call cl%set('bfac',     0.)
            call cl%set('sherr',    0.)
            call xsim%execute(cl)
            call cl%kill
            stk_abs = simple_abspath(string(PTCL_STK))
            if( l_planted )then
                call plant_cutoff(stk_abs, string(PLANTED_STK))
                call del_file(stk_abs)
                stk_abs = simple_abspath(string(PLANTED_STK))
            endif
            call truth%new(nptcls, is_ptcl=.true.)
            call truth%read(string(TRUTH_ORIS), [1,nptcls])
            ! ---- the project: the generating CTF and poses, two halves ----
            call cl%set('projname',  PROJNAME)
            call cl%set('qsys_name', 'local')
            call xnew_project%execute(cl) ! creates and enters PROJNAME/
            call cl%kill
            call spproj%read(simple_abspath(string(PROJNAME//'.simple')))
            ctfvars%smpd    = SMPD
            ctfvars%kv      = 300.
            ctfvars%cs      = 2.7
            ctfvars%fraca   = 0.1
            ctfvars%ctfflag = CTFFLAG_YES
            call spproj%add_stk(stk_abs, ctfvars)
            call spproj%os_cls2D%new(1, is_ptcl=.false.)
            call spproj%os_cls2D%set_all2single('state', 1.)
            do i = 1, nptcls
                call spproj%os_ptcl3D%set(i, 'dfx',    truth%get(i, 'dfx'))
                call spproj%os_ptcl3D%set(i, 'dfy',    truth%get(i, 'dfy'))
                call spproj%os_ptcl3D%set(i, 'angast', truth%get(i, 'angast'))
                call spproj%os_ptcl3D%set_state(i, 1)
                call spproj%os_ptcl3D%set(i, 'eo',   real(mod(i,2)))
                call spproj%os_ptcl3D%set(i, 'proj', 1.)
                call spproj%os_ptcl3D%set_euler(i, truth%get_euler(i))
                call spproj%os_ptcl3D%set_shift(i, truth%get_2Dshift(i))
                call spproj%os_ptcl2D%set(i, 'class', 1.)
                call spproj%os_ptcl2D%set(i, 'corr',  0.5)
                call spproj%os_ptcl2D%set(i, 'dfx',    truth%get(i, 'dfx'))
                call spproj%os_ptcl2D%set(i, 'dfy',    truth%get(i, 'dfy'))
                call spproj%os_ptcl2D%set(i, 'angast', truth%get(i, 'angast'))
                call spproj%os_ptcl2D%set_state(i, 1)
            enddo
            call truth%kill
        else
            ! ---- an existing project at its stored poses; its stacks resolved against its own directory ----
            call spproj%read(projfile_in)
            call simple_chdir(get_fpath(projfile_in), status)
            if( status /= 0 ) THROW_HARD('could not enter the directory of '//projfile_in%to_char())
            do i = 1, spproj%os_stk%get_noris()
                call spproj%os_stk%set(i, 'stk', simple_abspath(spproj%os_stk%get_str(i, 'stk')))
            enddo
        endif
        call simple_chdir(final_root, status)
        if( status /= 0 ) THROW_HARD('could not enter '//FINAL_DIR)
        call spproj%write(projfile)
        call find_ldim_nptcls(spproj%os_stk%get_str(1, 'stk'), ldim, n)
        box_native  = ldim(1)
        smpd_native = spproj%os_stk%get(1, 'smpd')
        box_stage   = box_native
        if( stage%defined('box_crop') ) box_stage = stage%get_iarg('box_crop')
        ! ---- the stage: ML on euclid or off on cc ----
        l_ml = .false.
        if( stage%defined('ml_reg') ) l_ml = stage%get_carg('ml_reg') == 'yes'
        if( l_ml )then
            call stage%set('objfun', 'euclid')
        else
            call stage%set('ml_reg', 'no')
            call stage%set('objfun', 'cc')
        endif
        call gate%report('setting_box',        real(box_native))
        call gate%report('setting_smpd',       smpd_native)
        call gate%report('setting_box_stage',  real(box_stage))
        call gate%report('setting_nptcls',     real(spproj%os_ptcl3D%get_noris()))
        call gate%report('setting_snr',        snr)
        call gate%report('setting_planted',    merge(real(PLANTED_SHELL), 0., l_planted))
        call gate%report('setting_ml_reg',     merge(1., 0., l_ml))
        call gate%report('setting_nthr',       real(nthr))
        call gate%report('setting_nparts',     real(nparts))
        ! ---- the lag-one reference: the stage's spherical reconstruction at the stored poses ----
        call cl%set('prg',         'reconstruct3D')
        call cl%set('projfile',    projfile)
        call cl%set('mkdir',       'no')
        call cl%set('oritype',     'ptcl3D')
        call cl%set('nstates',     1)
        call cl%set('pgrp',        'c1')
        call cl%set('mskdiam',     MSKDIAM)
        call cl%set('nthr',        nthr)
        call cl%set('automsk',     'no')
        call cl%set('postprocess', 'no')
        call cl%set('ml_reg',      stage%get_carg('ml_reg'))
        call cl%set('objfun',      stage%get_carg('objfun'))
        if( box_stage /= box_native ) call cl%set('box_crop', box_stage)
        if( nparts > 1 ) call cl%set('nparts', nparts)
        call xrec%execute(cl)
        call cl%kill
        if( mode == 'calibration' .or. mode == 'nu_planted' )then
            res = get_resarr(box_native, smpd_native)
            if( mode == 'calibration' ) call run_calibration
            if( mode == 'nu_planted'  ) call run_nu_planted
            call gate%kill
            call spproj%kill
            call simple_chdir(bench_root, status)
            if( status /= 0 ) THROW_HARD('could not return to the benchmark directory')
            deallocate(cl, spproj, params)
            return
        endif
        ! ---- the final: the particle reads and the master's records of this call only ----
        if( dir_exists(string(BENCH_DIR)) ) call simple_rmdir(string(BENCH_DIR))
        params%nstates   = 1
        params%pgrp      = 'c1'
        params%nthr      = nthr
        if( nparts > 1 ) params%nparts = nparts
        params%mskdiam   = MSKDIAM
        params%box       = box_native
        params%smpd      = smpd_native
        params%box_crop  = box_stage
        params%smpd_crop = smpd_native * real(box_native) / real(box_stage)
        ! the envelope's dilation as params%new derives it for a density envelope at the stage's sampling
        params%binwidth  = max(1, ceiling(ENVMSKWIDTH_A_MIN / params%smpd_crop - 1.e-4))
        if( stage%defined('postprocess') )then
            postprocess = stage%get_carg('postprocess')
            params%postprocess = postprocess%to_char()
        endif
        call gate%report('final_load1_before', load1())
        rss_before = get_current_rss_bytes()
        call reset_peak_rss
        ! the final's log goes to a file first: its B-factor is read from it
        saved_log = logfhandle
        call fopen(funit, string(FINAL_LOG), status='replace', action='write')
        logfhandle = funit
        t0 = tic()
        call calc_final_rec(params, spproj, projfile, stage, xrec, .true., LP_SNAPSHOT, particle_final=.true.)
        rt_final = toc(t0)
        rss_peak = vm_hwm_bytes()
        call fclose(funit)
        logfhandle = saved_log
        call echo_final_log(l_bfac, bfac)
        call gate%report('final_wall_s',          real(rt_final))
        call gate%report('final_rss_before_GiB',  real(rss_before)/1024.**3)
        call gate%report('final_peak_rss_GiB',    real(rss_peak)/1024.**3)
        call gate%report('final_active_particles', real(count(spproj%os_ptcl3D%get_all_asint('state') > 0)))
        ! the worker records count read requests (batches) and bytes; an image is box*box float32 voxels
        call read_bench_records(nrecords, nrequests, nbytes, ninserted, rt_assembly)
        call gate%report('final_rec3D_records',   real(nrecords))
        call gate%report('final_read_requests',   real(nrequests))
        call gate%report('final_images_read',     real(real(nbytes,dp) / real(4*box_native**2,dp)))
        call gate%report('final_images_inserted', real(ninserted))
        if( rt_assembly >= 0. ) call gate%report('final_last_assembly_s', rt_assembly)
        if( l_bfac ) call gate%report('final_bfac_A2', bfac)
        ! ---- the operational curve and the delivered average against the truth ----
        fsc = file2rarr(refine3D_fsc_fname(1))
        res = get_resarr(box_native, smpd_native)
        n   = min(size(fsc), size(res))
        call report_crossings('fsc', fsc(:n))
        if( n >= 34 ) call gate%report('fsc_mean_34_71', sum(fsc(34:min(71,n))) / real(min(71,n) - 33))
        l_record = file_exists(FINAL_STATE_FBODY//int2str_pad(1,2)//FINAL_FSC_SUFFIX)
        if( l_record ) call gate%report('final_record_matches_A2', &
            &merge(1., 0., published_final_fsc_matches(string('.'), 1, box_native, smpd_native)))
        if( .not. truth_abs%is_blank() ) call report_truth
        call gate%kill
        call spproj%kill
        call simple_chdir(bench_root, status)
        if( status /= 0 ) THROW_HARD('could not return to the benchmark directory')
        deallocate(cl, spproj, params)

    contains

        !> At the generating poses, the iteration's FSC corrected in the density window of the lag-one reference and in
        !! the nu envelope an NU iteration published from half-map evidence, each scored against the shell where the
        !! average of the spherical pair it was measured on crosses FSC=0.5 to the truth in the particle sphere
        subroutine run_calibration
            type(string) :: lagged
            lagged = filepath(final_root, refine3D_state_vol_fname(1))
            call simple_mkdir('calib_density')
            call simple_chdir(string('calib_density'), status)
            if( status /= 0 ) THROW_HARD('could not enter calib_density')
            call calib_rec('density', 'none', 'yes', lagged, 2, '')
            call report_calibration('density')
            call simple_chdir(final_root, status)
            call simple_mkdir('calib_nu')
            call simple_chdir(string('calib_nu'), status)
            if( status /= 0 ) THROW_HARD('could not enter calib_nu')
            ! one NU iteration publishes its envelope, the next is measured in it
            call calib_rec('nu', 'nonuniform', 'no', lagged, 2, 'calib_nu_publisher.log')
            call gate%report('calib_nu_envelope_from_evidence', &
                &merge(1., 0., log_has_line('calib_nu_publisher.log', 'NU CUTOFF ENVELOPE', 'from half-map evidence')))
            call calib_rec('nu', 'nonuniform', 'yes', simple_abspath(refine3D_state_vol_fname(1)), 3, '')
            call report_calibration('nu')
            call simple_chdir(final_root, status)
        end subroutine run_calibration

        !> one iteration's reconstruction at the generating poses (cc, no ML), its log to logname when given
        subroutine calib_rec( automsk, filt_mode, envfsc, vol1, which_iter, logname )
            character(len=*), intent(in) :: automsk, filt_mode, envfsc, logname
            class(string),    intent(in) :: vol1
            integer,          intent(in) :: which_iter
            integer :: saved, unit
            call cl%set('prg',         'reconstruct3D')
            call cl%set('projfile',    projfile)
            call cl%set('mkdir',       'no')
            call cl%set('oritype',     'ptcl3D')
            call cl%set('nstates',     1)
            call cl%set('pgrp',        'c1')
            call cl%set('mskdiam',     MSKDIAM)
            call cl%set('nthr',        nthr)
            call cl%set('postprocess', 'no')
            call cl%set('ml_reg',      'no')
            call cl%set('objfun',      'cc')
            call cl%set('automsk',     automsk)
            call cl%set('filt_mode',   filt_mode)
            call cl%set('envfsc',      envfsc)
            call cl%set('sphere_fsc',  'yes')
            call cl%set('which_iter',  which_iter)
            call cl%set('vol1',        vol1)
            if( nparts > 1 ) call cl%set('nparts', nparts)
            saved = logfhandle
            if( len_trim(logname) > 0 )then
                call fopen(unit, string(logname), status='replace', action='write')
                logfhandle = unit
            endif
            call xrec%execute(cl)
            if( len_trim(logname) > 0 )then
                call fclose(unit)
                logfhandle = saved
            endif
            call cl%kill
        end subroutine calib_rec

        !> the corrected crossing of this directory's iteration, its direct one, the mask it was measured in and the
        !! truth crossing of its spherical pair's average; kc - kT in shells
        subroutine report_calibration( mask )
            character(len=*), intent(in) :: mask
            real, allocatable :: curve(:)
            real    :: r05, r0143, corr, t05, t0143, direct
            integer :: kc, kt
            curve = file2rarr(refine3D_fsc_fname(1))
            call get_resolution(curve, res(:size(curve)), r05, r0143)
            kc = shell_of(r0143)
            call compare_to_truth(truth_abs, string('recvol_state01_sphere.mrc'), MSKDIAM, corr, t05, t0143)
            kt = shell_of(t05)
            direct = output_diagnostic('direct_fsc0143_A')
            call gate%report('calib_'//mask//'_in_mask', merge(1., 0., output_diagnostic_text('fsc_mask') == mask))
            call gate%report('calib_'//mask//'_direct_FSC0.143_shell', real(shell_of(direct)))
            call gate%report('calib_'//mask//'_corrected_FSC0.143_A', r0143)
            call gate%report('calib_'//mask//'_corrected_FSC0.143_shell', real(kc))
            call gate%report('calib_'//mask//'_truth_FSC0.500_A', t05)
            call gate%report('calib_'//mask//'_truth_FSC0.500_shell', real(kt))
            call gate%report('calib_'//mask//'_kc_minus_kT', real(kc - kt))
        end subroutine report_calibration

        !> A three-iteration NU refinement of the planted stack from its generating poses under automsk=nu, envfsc=yes:
        !! per iteration whether it measured in the envelope the one before published from half-map evidence and its
        !! crossing; the last corrected curve beyond the planted shell and its two guard shells
        subroutine run_nu_planted
            use simple_commanders_refine3D, only: commander_refine3D
            use simple_refine3D_fnames,     only: refine3D_resolution_txt_fbody
            integer,          parameter :: NITERS = 3, NGUARD = 2
            real,             parameter :: LP_ALIGN = 8. !< the matching low-pass, coarser than the planted cutoff
            character(len=*), parameter :: NU_LOG   = 'nu_planted.log'
            type(commander_refine3D) :: xrefine
            real, allocatable :: curve(:)
            logical            :: l_evidence(NITERS), l_measured(NITERS), l_consumed
            character(len=512) :: line
            real               :: r05, r0143, excess_sum, excess_max
            integer            :: saved, unit, ios, iter, k, k0, nexcess, run, longest
            call simple_mkdir('nu_planted')
            call simple_chdir(string('nu_planted'), status)
            if( status /= 0 ) THROW_HARD('could not enter nu_planted')
            call cl%set('prg',         'refine3D')
            call cl%set('projfile',    projfile)
            call cl%set('mkdir',       'no')
            call cl%set('vol1',        filepath(final_root, refine3D_state_vol_fname(1)))
            call cl%set('refine',      'cont')
            call cl%set('objfun',      'euclid')
            call cl%set('ml_reg',      'yes')
            call cl%set('filt_mode',   'nonuniform')
            call cl%set('automsk',     'nu')
            call cl%set('envfsc',      'yes')
            call cl%set('pgrp',        'c1')
            call cl%set('mskdiam',     MSKDIAM)
            call cl%set('lp',          LP_ALIGN)
            call cl%set('trs',         2.)
            call cl%set('maxits',      NITERS)
            call cl%set('nthr',        nthr)
            call cl%set('postprocess', 'no')
            if( nparts > 1 ) call cl%set('nparts', nparts)
            saved = logfhandle
            call fopen(unit, string(NU_LOG), status='replace', action='write')
            logfhandle = unit
            call xrefine%execute(cl)
            call fclose(unit)
            logfhandle = saved
            call cl%kill
            ! the NU step of each iteration and the source of the envelope it published
            l_evidence = .false.
            iter = 0
            call fopen(unit, string(NU_LOG), status='old', action='read')
            do
                read(unit,'(A)',iostat=ios) line
                if( ios /= 0 ) exit
                if( index(line, '>>> ITERATION ') == 1 ) read(line(15:),*,iostat=ios) iter
                if( iter < 1 .or. iter > NITERS ) cycle
                if( index(line, 'NU CUTOFF ENVELOPE') > 0 .and. index(line, 'from half-map evidence') > 0 ) &
                    &l_evidence(iter) = .true.
            enddo
            call fclose(unit)
            l_consumed = .false.
            do iter = 1, NITERS
                l_measured(iter) = index(fsc_mode_of(refine3D_resolution_txt_fbody(1, iter)), &
                    &'corrected in nu mask (nu_envmask3D_state01.mrc recorded with') > 0
                if( iter > 1 )then
                    if( l_measured(iter) .and. l_evidence(iter-1) ) l_consumed = .true.
                endif
                call gate%report('nu_planted_iter'//int2str(iter)//'_envelope_from_evidence', merge(1., 0., l_evidence(iter)))
                call gate%report('nu_planted_iter'//int2str(iter)//'_measured_in_nu_envelope', merge(1., 0., l_measured(iter)))
                call gate%report('nu_planted_iter'//int2str(iter)//'_FSC0.143_shell', &
                    &real(shell_of(resolution_of(refine3D_resolution_txt_fbody(1, iter)))))
            enddo
            call gate%report('nu_planted_consumes_evidence_envelope', merge(1., 0., l_consumed))
            ! the last corrected curve beyond the planted shell and its guard shells
            curve = file2rarr(refine3D_fsc_fname(1))
            call get_resolution(curve, res(:size(curve)), r05, r0143)
            call gate%report('nu_planted_last_FSC0.143_shell', real(shell_of(r0143)))
            k0 = PLANTED_SHELL + NGUARD + 1
            excess_sum = 0.
            excess_max = -1.
            nexcess    = 0
            run        = 0
            longest    = 0
            do k = k0, size(curve)
                excess_sum = excess_sum + curve(k)
                excess_max = max(excess_max, curve(k))
                nexcess    = nexcess + 1
                if( curve(k) > 0.143 )then
                    run = run + 1
                    longest = max(longest, run)
                else
                    run = 0
                endif
            enddo
            call gate%report('nu_planted_beyond_guard_first_shell', real(k0))
            call gate%report('nu_planted_beyond_guard_mean_fsc', excess_sum / real(max(1, nexcess)))
            call gate%report('nu_planted_beyond_guard_max_fsc', excess_max)
            call gate%report('nu_planted_beyond_guard_longest_run_above_0.143', real(longest))
            call simple_chdir(final_root, status)
        end subroutine run_nu_planted

        !> a key of this directory's output diagnostics, -1 when absent
        real function output_diagnostic( key ) result( val )
            character(len=*), intent(in) :: key
            character(len=64) :: text
            integer           :: ios
            val  = -1.
            text = output_diagnostic_text(key)
            if( len_trim(text) == 0 ) return
            read(text,*,iostat=ios) val
            if( ios /= 0 ) val = -1.
        end function output_diagnostic

        function output_diagnostic_text( key ) result( text )
            character(len=*), intent(in) :: key
            character(len=64)  :: text
            character(len=256) :: line
            integer            :: unit, ios
            text = ''
            call fopen(unit, string('reconstruct3D_rec_state01_output_diagnostics.txt'), status='old', action='read', &
                &iostat=ios)
            if( ios /= 0 ) return
            do
                read(unit,'(A)',iostat=ios) line
                if( ios /= 0 ) exit
                if( index(line, key//'=') == 1 ) text = adjustl(line(len(key)+2:))
            enddo
            call fclose(unit)
        end function output_diagnostic_text

        !> whether a line of a log file holds both texts
        logical function log_has_line( fname, text1, text2 ) result( found )
            character(len=*), intent(in) :: fname, text1, text2
            character(len=512) :: line
            integer            :: unit, ios
            found = .false.
            call fopen(unit, string(fname), status='old', action='read', iostat=ios)
            if( ios /= 0 ) return
            do
                read(unit,'(A)',iostat=ios) line
                if( ios /= 0 ) exit
                if( index(line, text1) > 0 .and. index(line, text2) > 0 )then
                    found = .true.
                    exit
                endif
            enddo
            call fclose(unit)
        end function log_has_line

        !> the FSC MODE of a resolution text, blank without one
        function fsc_mode_of( fname ) result( mode_text )
            class(string), intent(in) :: fname
            character(len=256) :: mode_text, line
            integer            :: unit, ios
            mode_text = ''
            call fopen(unit, fname, status='old', action='read', iostat=ios)
            if( ios /= 0 ) return
            do
                read(unit,'(A)',iostat=ios) line
                if( ios /= 0 ) exit
                if( index(line, '>>> FSC MODE') == 1 ) mode_text = adjustl(line(index(line, ':')+1:))
            enddo
            call fclose(unit)
        end function fsc_mode_of

        !> the FSC=0.143 resolution a resolution text reports, 0 without one
        real function resolution_of( fname ) result( res0143 )
            class(string), intent(in) :: fname
            character(len=256) :: line
            integer            :: unit, ios
            res0143 = 0.
            call fopen(unit, fname, status='old', action='read', iostat=ios)
            if( ios /= 0 ) return
            do
                read(unit,'(A)',iostat=ios) line
                if( ios /= 0 ) exit
                if( index(line, '>>> RESOLUTION AT FSC=0.143 DETERMINED TO:') == 1 ) &
                    &read(line(index(line, ':')+1:),*,iostat=ios) res0143
            enddo
            call fclose(unit)
        end function resolution_of

        !> every particle of stk_in with its phases random beyond PLANTED_SHELL (keyed per particle), to stk_out
        subroutine plant_cutoff( stk_in, stk_out )
            class(string), intent(in) :: stk_in, stk_out
            type(image)   :: img
            type(rnd_key) :: key
            integer       :: iptcl, ldim_stk(3), nstk
            real          :: lp_plant
            call find_ldim_nptcls(stk_in, ldim_stk, nstk)
            ldim_stk(3) = 1
            ! the cutoff index of phase_rand is the integer part of box*smpd/lp
            lp_plant  = real(ldim_stk(1)) * SMPD / (real(PLANTED_SHELL) + 0.5)
            key%seed  = offset_seed(PLANT_SEED)
            key%scope = rnd_scope(RND_PROG_FSC, RND_PASS_DIAG)
            key%family = 3
            call img%new(ldim_stk, SMPD)
            do iptcl = 1, nstk
                call img%read(stk_in, iptcl)
                key%reference = iptcl
                call img%phase_rand(lp_plant, key)
                call img%write(stk_out, iptcl)
            enddo
            call img%kill
            write(logfhandle,'(a,i0,a,f6.2,a)') '>>> CONT_REFINE3D_BENCH: phases random beyond shell ', PLANTED_SHELL, &
                &' (', lp_plant, ' A cutoff argument)'
        end subroutine plant_cutoff

        !> the FSC=0.5 and FSC=0.143 crossings of a curve by get_resolution, with their shells
        subroutine report_crossings( tag, curve )
            character(len=*), intent(in) :: tag
            real,             intent(in) :: curve(:)
            real :: r05, r0143
            call get_resolution(curve, res(:size(curve)), r05, r0143)
            call gate%report(tag//'_FSC0.500_A',     r05)
            call gate%report(tag//'_FSC0.143_A',     r0143)
            call gate%report(tag//'_FSC0.500_shell', real(shell_of(r05)))
            call gate%report(tag//'_FSC0.143_shell', real(shell_of(r0143)))
        end subroutine report_crossings

        integer function shell_of( r )
            real, intent(in) :: r
            shell_of = 0
            if( r > 0. ) shell_of = nint(real(box_native) * smpd_native / r)
        end function shell_of

        !> A4's truth: M*A against M*generating volume, A and M bound by the final's record; without a record (the
        !! base) the delivered average times the density envelope built here from it
        subroutine report_truth
            real, allocatable :: corrs(:), voxels(:,:,:)
            type(image)     :: avg, gen, odd
            type(image_msk) :: envelope
            type(string)    :: avg_fname
            real            :: r05, r0143, k_c
            call avg%new([box_native,box_native,box_native], smpd_native)
            call gen%new([box_native,box_native,box_native], smpd_native)
            call gen%read(truth_abs)
            if( l_record )then
                call odd%new([box_native,box_native,box_native], smpd_native)
                call avg%read(final_record_field(string('.'), 1, 'even'))
                call odd%read(final_record_field(string('.'), 1, 'odd'))
                call avg%add(odd)
                call avg%mul(0.5)
                call odd%kill
                if( final_record_field(string('.'), 1, 'mask') == 'none' )then
                    call envelope%new([box_native,box_native,box_native], smpd_native)
                    envelope = 1.
                else
                    call envelope%new([box_native,box_native,box_native], smpd_native)
                    call envelope%read(final_record_field(string('.'), 1, 'mask'))
                endif
            else
                avg_fname = FINAL_STATE_FBODY//int2str_pad(1,2)//MRC_EXT
                if( .not. file_exists(avg_fname) ) avg_fname = refine3D_state_vol_fname(1)
                call avg%read(avg_fname)
                call envelope%automask3D(params, avg, .false., lp_override=params%envmsklp, l_report=.false.)
            endif
            voxels = envelope%get_rmat()
            call gate%report('truth_mask_fraction', real(count(voxels > 0.5)) / real(size(voxels)))
            call avg%mul(envelope)
            call gen%mul(envelope)
            call avg%fft()
            call gen%fft()
            allocate(corrs(n))
            call avg%fsc(gen, corrs)
            call report_crossings('truth', corrs)
            call get_resolution(fsc(:n), res(:n), r05, r0143)
            k_c = real(shell_of(r0143))
            call get_resolution(corrs, res(:n), r05, r0143)
            call gate%report('kc_minus_kT', k_c - real(shell_of(r05)))
            call avg%kill
            call gen%kill
            call envelope%kill_bimg
            call envelope%kill
        end subroutine report_truth

        !> the final's log into the run's log; the last logged B-factor of a display
        subroutine echo_final_log( found, b )
            logical, intent(out) :: found
            real,    intent(out) :: b
            character(len=XLONGSTRLEN) :: line
            integer                    :: unit, ios, ipos
            real                       :: val
            found = .false.
            b     = 0.
            call fopen(unit, string(FINAL_LOG), status='old', action='read')
            do
                read(unit, '(a)', iostat=ios) line
                if( ios /= 0 ) exit
                write(logfhandle,'(a)') trim(line)
                ipos = index(line, 'B-factor ')
                if( ipos == 0 ) cycle
                read(line(ipos+9:), *, iostat=ios) val
                if( ios /= 0 ) cycle
                found = .true.
                b     = val
            enddo
            call fclose(unit)
        end subroutine echo_final_log

        !> the worker records of the final's reconstruction commands and the last assembly time (-1 without one)
        subroutine read_bench_records( nrec, nreq, nbyt, nins, rt_asm )
            integer(int64), intent(out) :: nrec, nreq, nbyt, nins
            real,           intent(out) :: rt_asm
            character(len=XLONGSTRLEN) :: line
            integer                    :: j, unit, ios
            nrec   = 0_int64
            nreq   = 0_int64
            nbyt   = 0_int64
            nins   = 0_int64
            rt_asm = -1.
            call simple_list_files(BENCH_DIR//'/REC3D_BENCH_PART*.txt', bench_files)
            if( allocated(bench_files) )then
                do j = 1, size(bench_files)
                    call fopen(unit, bench_files(j), status='old', action='read')
                    do
                        read(unit, '(a)', iostat=ios) line
                        if( ios /= 0 ) exit
                        if( index(line, '*** BENCHMARK RECORD ***') == 1 ) nrec = nrec + 1_int64
                        if( index(line, 'rec3D particle read requests') == 1 ) nreq = nreq + field_int(line)
                        if( index(line, 'rec3D particle bytes requested') == 1 ) nbyt = nbyt + field_int(line)
                        if( index(line, 'rec3D particle images inserted') == 1 ) nins = nins + field_int(line)
                    enddo
                    call fclose(unit)
                enddo
            endif
            if( .not. file_exists(string(BENCH_DIR//'/REC_ASSEMBLE_BENCH.txt')) ) return
            call fopen(unit, string(BENCH_DIR//'/REC_ASSEMBLE_BENCH.txt'), status='old', action='read')
            do
                read(unit, '(a)', iostat=ios) line
                if( ios /= 0 ) exit
                if( index(line, 'rec3D assembly total time') /= 1 ) cycle
                read(line(index(line, ':')+1:), *, iostat=ios) rt_asm
            enddo
            call fclose(unit)
        end subroutine read_bench_records

        integer(int64) function field_int( line )
            character(len=*), intent(in) :: line
            integer :: ios
            field_int = 0_int64
            read(line(index(line, ':')+1:), *, iostat=ios) field_int
            if( ios /= 0 ) field_int = 0_int64
        end function field_int

        ! The process peak RSS of the final alone: Linux resets VmHWM on writing 5 to clear_refs. The library's
        ! get_peak_rss_bytes (getrusage) never resets, and the bench must build on the base's library.
        subroutine reset_peak_rss
            integer :: unit, ios
            open(newunit=unit, file='/proc/self/clear_refs', action='write', iostat=ios)
            if( ios /= 0 ) return
            write(unit, '(a)', iostat=ios) '5'
            close(unit)
        end subroutine reset_peak_rss

        integer(int64) function vm_hwm_bytes()
            character(len=256) :: line
            integer(int64)     :: kb
            integer            :: unit, ios
            vm_hwm_bytes = 0_int64
            open(newunit=unit, file='/proc/self/status', action='read', iostat=ios)
            if( ios /= 0 ) return
            do
                read(unit, '(a)', iostat=ios) line
                if( ios /= 0 ) exit
                if( index(line, 'VmHWM:') /= 1 ) cycle
                read(line(7:), *, iostat=ios) kb
                if( ios == 0 ) vm_hwm_bytes = kb * 1024_int64
            enddo
            close(unit)
        end function vm_hwm_bytes

        real function load1()
            integer :: unit, ios
            load1 = -1.
            open(newunit=unit, file='/proc/loadavg', action='read', iostat=ios)
            if( ios /= 0 ) return
            read(unit, *, iostat=ios) load1
            close(unit)
        end function load1

    end subroutine run_final_bench

end submodule simple_commanders_test_highlevel_cont
