!@descr: chained tests of the stream stages without the master: particle sieving to multistate 3D from simulated particles, and preprocessing to multistate 3D from simulated movies
!==============================================================================
! MODULE: simple_stream_chain_tester
!
! PURPOSE:
!   Each test drives the
!   production stage types in one process, without the master: every stage is
!   made with its own new(), on its commander's command-line defaults (the
!   commanders' set_*_cline routines), in a folder of its own in the fixture.
!   The stages run under program names outside every UI table, so params%new
!   makes no folder of its own, and the driver enters a stage's folder before
!   each of its passes. Outside the master the stages' pipes are closed, so
!   they report to no one. A loop gives every stage a pass in turn until the
!   last stage has a result or a time limit passes; then each stage is
!   finalised, which cancels its jobs.
!
!   The stages submit their jobs (2D chunks, the pool's iterations, the 3D
!   runs, preprocessing, picking) to the local queue, so the SIMPLE
!   executables must be installed and SIMPLE_PATH set, as for the
!   stream_preproc workflow test. Each test takes tens of minutes.
!
!   - sieve to 3D (stream_chains, "sieve to 3D"): simulated particle stacks in
!     completed reference-picking sets, with the picking references' mask
!     diameter and reference picking's finished marker; p05, p06, p07
!     assigns the final publication using saved fixture references.
!   - movies to 3D (stream_chains, "movies to 3D"): simulated movies; p01 and
!     p02, p03 through real picking and extraction, then p04-p07 with
!     deterministic fixture references. Preprocessing is finalised once every
!     movie is processed, so its finished marker ends the intake downstream.
!==============================================================================
module simple_stream_chain_tester
use simple_type_defs,                                only: ctfparams, CTFFLAG_YES
use simple_defs,                                     only: CWD_GLOB
use simple_defs_stream,                              only: DIR_STREAM, DIR_STREAM_COMPLETED, STREAM_FINISHED_MARKER
use simple_string_utils,                             only: int2str_pad
use simple_defs_fname,                               only: METADATA_EXT, MRC_EXT, STREAM_MOLDIAM
use simple_ori,                                      only: ori
use simple_oris,                                     only: oris
use simple_timer,                                    only: timer_int_kind, simple_gettime
use simple_string,                                   only: string
use simple_syslib,                                   only: file_exists, simple_abspath, simple_chdir, simple_mkdir, simple_rename
use simple_fileio,                                   only: get_fpath, simple_copy_file, simple_touch
use simple_cmdline,                                  only: cmdline
use simple_sp_project,                               only: sp_project
use simple_image,                                    only: image
use simple_test_utils,                               only: assert_false, assert_true, enter_fixture, leave_fixture, set_fixed_seed, tests_failed
use simple_ui,                                       only: make_ui
use simple_commanders_sim,                           only: commander_simulate_particles, commander_simulate_movie
use simple_commanders_reproject,                     only: commander_reproject
use simple_stream_stage_preprocess,                  only: stream_stage_preprocess
use simple_stream_stage_optics,                      only: stream_stage_optics
use simple_stream_stage_initial_analysis,            only: stream_stage_initial_analysis
use simple_stream_stage_refpick,                     only: stream_stage_refpick
use simple_stream_stage_sieve,                       only: stream_stage_sieve
use simple_stream_stage_pool2D,                      only: stream_stage_pool2D
use simple_stream_stage_solve3D,                     only: stream_stage_solve3D
use simple_state_assignment,                         only: REFS_DIR, REFS_RECORD
use simple_commanders_stream_p01_preprocess,         only: set_preprocess_stream_cline
use simple_commanders_stream_p03_initial_analysis,   only: set_initial_analysis_cline
use simple_commanders_stream_p04_refpick_extract,    only: set_refpick_cline
use simple_commanders_stream_p05_sieve_cavgs,        only: set_sieve_cline
use simple_commanders_stream_p06_pool2D,             only: set_pool2D_cline
use simple_commanders_stream_p07_solve3D_multistate, only: set_solve3D_cline
use simple_test_truth_metrics,                       only: dock_both_hands
implicit none
private
public :: run_all_stream_chain_sieve_tests, run_all_stream_chain_movie_tests

! the particles
integer, parameter :: BOX            = 64       ! sieve working and movie projection box (px)
integer, parameter :: BOX_DIRECT     = 108      ! direct fixture's native particle box (px)
real,    parameter :: SMPD           = 2.0      ! A
real,    parameter :: MSKDIAM        = 100.     ! A
real,    parameter :: KV             = 300.
real,    parameter :: CS             = 2.7
real,    parameter :: FRACA          = 0.1
real,    parameter :: DEFOCUS        = 1.5      ! microns
! the driver
integer, parameter :: PASS_WAIT_S    = 5        ! between passes
integer, parameter :: TIME_LIMIT_S   = 3 * 3600 ! a test that has not finished by then fails
! the stages' work, small enough for a test
integer, parameter :: NCLS2D         = 10
integer, parameter :: NPTCLS_COARSE  = 300
integer, parameter :: NPTCLS_FINE    = 600
integer, parameter :: NSTATES3D      = 2
integer, parameter :: NTHR_JOBS      = 4
integer, parameter :: MIN_PTCLS_3D   = 5 * NSTATES3D
real,    parameter :: SIM_SNR        = 0.5
real,    parameter :: TRUTH_CORR_MIN = 0.10

contains

    subroutine run_all_stream_chain_sieve_tests()
        write(*,'(A)') '**** running all stream chain tests: sieve to 3D ****'
        call test_sieve_to_solve3D()
    end subroutine run_all_stream_chain_sieve_tests

    subroutine run_all_stream_chain_movie_tests()
        write(*,'(A)') '**** running all stream chain tests: movies to 3D ****'
        call test_movies_to_solve3D()
    end subroutine run_all_stream_chain_movie_tests

    ! simulated particle stacks, in completed reference-picking sets, through particle sieving,
    ! pool 2D and multistate 3D: the sieve accepts particles and hands on its final set, the pool
    ! runs to its final iteration and publishes, and 3D assigns that publication
    subroutine test_sieve_to_solve3D()
        integer,                     parameter   :: NMICS = 40, NPTCLS_MIC = 30, NMICS_SET = 5, NPOSES_STATE = 12
        class(stream_stage_sieve),   allocatable :: sieve
        class(stream_stage_pool2D),  allocatable :: pool
        class(stream_stage_solve3D), allocatable :: s3D
        class(cmdline),              allocatable :: cline
        type(string)            :: cwd_saved, root, dir_refpick, dir_sieve, dir_pool, dir_3D
        type(string)            :: truth1, truth2, oritab, all_stk, stk1, stk2
        integer                 :: nfail0
        integer(timer_int_kind) :: t0
        logical                 :: l_done, l_cannot_start_3D, l_have_refs
        allocate(cline)
        write(*,'(A)') 'test_sieve_to_solve3D'
        nfail0 = tests_failed
        call enter_fixture('test_stream_chain_sieve', cwd_saved, root)
        call make_ui
        call set_fixed_seed(20261005)
        dir_refpick = stage_dir(root, 'reference_based_picking')
        dir_sieve   = stage_dir(root, 'particle_sieving')
        dir_pool    = stage_dir(root, 'classification_2D')
        dir_3D      = stage_dir(root, 'solve3D_multistate')
        call simple_mkdir(dir_refpick//'/'//DIR_STREAM_COMPLETED)
        ! the two-state particles, and reference picking's completed output
        call enter(root)
        truth1 = 'truth_state1.mrc'
        truth2 = 'truth_state2.mrc'
        call write_truth_volume(truth1, 1, BOX_DIRECT)
        call write_truth_volume(truth2, 2, BOX_DIRECT)
        truth1 = simple_abspath(truth1)
        truth2 = simple_abspath(truth2)
        oritab = 'simulated_particle_orientations.txt'
        call write_repeated_orientations(oritab, NMICS * NPTCLS_MIC / 2, NPOSES_STATE)
        stk1 = simulate_particle_stack(truth1, oritab, string('simulated_particles_state1.mrcs'), NMICS * NPTCLS_MIC / 2)
        stk2 = simulate_particle_stack(truth2, oritab, string('simulated_particles_state2.mrcs'), NMICS * NPTCLS_MIC / 2)
        all_stk = interleave_stacks(stk1, stk2, NMICS * NPTCLS_MIC / 2, NPOSES_STATE, BOX_DIRECT,&
            &string('simulated_particles.mrcs'))
        call write_picking_sets(all_stk, dir_refpick, NMICS, NPTCLS_MIC, NMICS_SET, BOX_DIRECT)
        call write_moldiam(dir_refpick, BOX_DIRECT)
        call simple_touch(dir_refpick//'/'//STREAM_FINISHED_MARKER)
        ! the stages
        allocate(sieve, pool, s3D)
        call enter(dir_sieve)
        call sieve_cline(cline, dir_refpick)
        call sieve%new(cline)
        sieve%wait_s = 0
        call cline%kill
        call enter(dir_pool)
        call pool_cline(cline, dir_sieve)
        call pool%new(cline)
        pool%wait_s = 0
        call cline%kill
        call write_sieve_state_refs(dir_3D)
        call enter(dir_3D)
        call solve3D_cline(cline, dir_pool)
        call s3D%new(cline)
        l_have_refs = .false.
        if( allocated(s3D%ref_vols) ) l_have_refs = size(s3D%ref_vols) == NSTATES3D
        call assert_true(l_have_refs, 'chain: 3D restores both fixture references')
        s3D%wait_s = 0
        call cline%kill
        ! the passes
        t0                  = simple_gettime()
        l_done              = .false.
        l_cannot_start_3D   = .false.
        do while( l_have_refs )
            call enter(dir_sieve)
            call sieve%iterate()
            call enter(dir_pool)
            call pool%iterate()
            if( pool%l_final_published )then
                call enter(dir_3D)
                call s3D%iterate()
            endif
            l_done = s3D%l_final_seen .and. s3D%result_projfile%strlen() > 0
            if( l_done ) l_done = get_fpath(s3D%result_projfile) == s3D%assign_dir//'/'
            l_cannot_start_3D = .not. l_done .and. s3D%l_final_seen .and. s3D%nptcls_selected < MIN_PTCLS_3D
            if( l_done .or. l_cannot_start_3D ) exit
            if( simple_gettime() - t0 > TIME_LIMIT_S ) exit
            call sleep(PASS_WAIT_S)
        enddo
        ! what each stage made
        call assert_true(allocated(sieve%sieve), 'chain: the sieve is made')
        if( allocated(sieve%sieve) ) call assert_true(sieve%sieve%get_n_accepted_ptcls() > 0, 'chain: the sieve accepts particles')
        call assert_true(sieve%l_final,          'chain: reference picking''s finished marker sets final ingestion')
        call assert_true(pool%l_sieve_final,     'chain: the pool takes the sieve''s final set')
        call assert_true(pool%l_final_published .and. pool%last_export_id > 1, 'chain: the pool publishes its final set for 3D')
        call assert_false(l_cannot_start_3D,      'chain: the final publication has enough selected particles for 3D')
        call assert_true(l_done,                 'chain: 3D reconstructs the final publication within the time limit')
        if( allocated(s3D%state_res) ) call assert_true(any(s3D%state_res > 0.), 'chain: a state has a resolution')
        if( l_done ) call assert_multistate_truth(s3D%result_projfile, truth1, truth2, 'sieve chain')
        ! stop, cancelling what still runs
        call enter(dir_3D)
        call s3D%finalize()
        call s3D%kill()
        call enter(dir_pool)
        call pool%finalize()
        call pool%kill()
        call enter(dir_sieve)
        call sieve%finalize()
        call sieve%kill()
        deallocate(sieve, pool, s3D)
        call leave_fixture(cwd_saved, root, nfail0)
    end subroutine test_sieve_to_solve3D

    ! simulated movies through preprocessing, optics assignment, reference picking (with picking
    ! references reprojected from both truths), particle sieving, pool 2D and multistate 3D
    subroutine test_movies_to_solve3D()
        integer,                              parameter   :: NMOVIES = 40, NPTCLS_MIC = 24, MIC_BOX = 512, NFRAMES = 8, NREFS = 20
        class(stream_stage_preprocess),       allocatable :: pre
        class(stream_stage_optics),           allocatable :: optics
        class(stream_stage_initial_analysis), allocatable :: initial
        class(stream_stage_refpick),          allocatable :: refpick
        class(stream_stage_sieve),            allocatable :: sieve
        class(stream_stage_pool2D),           allocatable :: pool
        class(stream_stage_solve3D),          allocatable :: s3D
        class(cmdline),                       allocatable :: cline
        type(string)            :: cwd_saved, root, dir_movies, dir_pre, dir_optics, dir_initial_input, dir_initial, &
            &dir_refpick, dir_sieve, dir_pool, dir_3D
        type(string)            :: truth1, truth2, truth1_cmp, truth2_cmp, pickrefs, pickrefs1, pickrefs2, &
            &ptcl_stk, ptcl_stk1, ptcl_stk2
        integer                 :: nfail0, nprocessed
        integer(timer_int_kind) :: t0
        logical                 :: l_done, l_pre_active, l_initial_input_ready, l_initial_active, l_cannot_start_3D
        allocate(cline)
        write(*,'(A)') 'test_movies_to_solve3D'
        nfail0 = tests_failed
        call enter_fixture('test_stream_chain_movies', cwd_saved, root)
        call make_ui
        call set_fixed_seed(20261006)
        dir_movies  = stage_dir(root, 'movies')
        dir_pre     = stage_dir(root, 'preprocessing')
        dir_optics  = stage_dir(root, 'optics_assignment')
        dir_initial_input = stage_dir(root, 'initial_analysis_input')
        dir_initial = stage_dir(root, 'initial_analysis')
        dir_refpick = stage_dir(root, 'reference_based_picking')
        dir_sieve   = stage_dir(root, 'particle_sieving')
        dir_pool    = stage_dir(root, 'classification_2D')
        dir_3D      = stage_dir(root, 'solve3D_multistate')
        call simple_mkdir(dir_initial_input//'/'//DIR_STREAM)
        call simple_mkdir(dir_initial_input//'/'//DIR_STREAM_COMPLETED)
        ! the two truths, their reprojections for the movies and deterministic picking
        ! references, and the movies
        call enter(root)
        truth1 = 'truth_state1.mrc'
        truth2 = 'truth_state2.mrc'
        call write_truth_volume(truth1, 1, BOX)
        call write_truth_volume(truth2, 2, BOX)
        truth1 = simple_abspath(truth1)
        truth2 = simple_abspath(truth2)
        ptcl_stk1 = reproject_truth(truth1, string('movie_particles_state1.mrcs'), NPTCLS_MIC / 2)
        ptcl_stk2 = reproject_truth(truth2, string('movie_particles_state2.mrcs'), NPTCLS_MIC / 2)
        ptcl_stk  = interleave_stacks(ptcl_stk1, ptcl_stk2, NPTCLS_MIC / 2, NPTCLS_MIC / 2, BOX,&
            &string('movie_particles.mrcs'))
        pickrefs1 = reproject_truth(truth1, string('pickrefs_state1.mrcs'), NREFS / 2)
        pickrefs2 = reproject_truth(truth2, string('pickrefs_state2.mrcs'), NREFS / 2)
        pickrefs  = interleave_stacks(pickrefs1, pickrefs2, NREFS / 2, NREFS / 2, BOX, string('pickrefs.mrcs'))
        call simulate_movies(ptcl_stk, dir_movies, NMOVIES, MIC_BOX, NFRAMES)
        ! the stages (each in its folder)
        allocate(pre, optics, initial, refpick, sieve, pool, s3D)
        call enter(dir_pre)
        call preprocess_cline(cline, dir_movies)
        call pre%new(cline)
        pre%wait_s = 0
        call cline%kill
        call enter(dir_optics)
        call optics_cline(cline, dir_pre)
        call optics%new(cline)
        optics%wait_s = 0
        call cline%kill
        call enter(dir_initial)
        call initial_analysis_cline(cline, dir_initial_input, dir_optics)
        call initial%new(cline)
        initial%settle_s = -1
        initial%wait_s   = 0
        call cline%kill
        call enter(dir_refpick)
        call refpick_cline(cline, dir_pre, dir_optics, pickrefs)
        call refpick%new(cline)
        refpick%wait_s = 0
        call cline%kill
        call enter(dir_sieve)
        call sieve_cline(cline, dir_refpick, dir_optics)
        call sieve%new(cline)
        sieve%wait_s = 0
        call cline%kill
        call enter(dir_pool)
        call pool_cline(cline, dir_sieve, dir_optics)
        call pool%new(cline)
        pool%wait_s = 0
        call cline%kill
        call enter(dir_3D)
        call solve3D_cline(cline, dir_pool)
        call s3D%new(cline)
        s3D%wait_s = 0
        call cline%kill
        ! the passes; preprocessing stops once every movie is processed, and its finished marker
        ! ends the intake downstream
        t0                  = simple_gettime()
        l_done              = .false.
        l_pre_active        = .true.
        l_initial_input_ready = .false.
        l_initial_active    = .true.
        l_cannot_start_3D   = .false.
        do
            if( l_pre_active )then
                call enter(dir_pre)
                call pre%iterate()
                nprocessed = pre%spproj_glob%os_mic%get_noris() + pre%n_failed_jobs
                if( nprocessed >= NMOVIES )then
                    call pre%finalize()
                    l_pre_active = .false.
                endif
            endif
            call enter(dir_optics)
            call optics%iterate()
            if( .not. l_initial_input_ready .and. optics%map_id > 0 .and. &
                &file_exists(dir_pre//'/'//DIR_STREAM_COMPLETED//'/00001.simple') )then
                call simple_copy_file(dir_pre//'/'//DIR_STREAM_COMPLETED//'/00001.simple', &
                    &dir_initial_input//'/'//DIR_STREAM_COMPLETED//'/00001.simple')
                call simple_touch(dir_initial_input//'/'//STREAM_FINISHED_MARKER)
                l_initial_input_ready = .true.
            endif
            if( l_initial_active )then
                call enter(dir_initial)
                call initial%iterate()
                ! The full p03 plan contains two production solve2D runs and solve3D_cavgs and
                ! takes hours on a CI runner. Its nightly contract ends after the real picker and
                ! extractor have populated the cycle-1 project; unit tests cover the later state
                ! machine, while this checkpoint covers the external-job integration and sampling.
                if( initial%spproj%os_ptcl2D%get_noris() > 0 )then
                    call initial%finalize()
                    l_initial_active = .false.
                endif
            endif
            call enter(dir_refpick)
            call refpick%iterate()
            call enter(dir_sieve)
            call sieve%iterate()
            call enter(dir_pool)
            call pool%iterate()
            call enter(dir_3D)
            call s3D%iterate()
            l_done = s3D%result_projfile%strlen() > 0
            l_cannot_start_3D = .not. l_done .and. s3D%l_final_seen .and. s3D%nptcls_selected < MIN_PTCLS_3D
            if( (l_done .and. .not. l_initial_active) .or. l_cannot_start_3D ) exit
            if( simple_gettime() - t0 > TIME_LIMIT_S ) exit
            call sleep(PASS_WAIT_S)
        enddo
        ! what each stage made
        call assert_false(l_pre_active,               'chain: preprocessing processes every movie')
        call assert_true(file_exists(dir_pre//'/'//STREAM_FINISHED_MARKER), 'chain: and leaves its finished marker')
        call assert_true(optics%map_id > 0,           'chain: optics assignment publishes a map')
        call assert_true(l_initial_input_ready,        'chain: a real preprocessing batch feeds initial analysis')
        call assert_false(l_initial_active,             'chain: initial analysis reaches particle extraction')
        call assert_true(initial%spproj%os_ptcl2D%get_noris() > 0,&
            &'chain: initial analysis extracts particles')
        call assert_true(abs(initial%spproj%get_smpd() - SMPD) < 1.e-4,&
            &'chain: initial analysis preserves the input sampling')
        call assert_true(refpick%nptcls_glob > 0,     'chain: reference picking extracts particles')
        call assert_true(sieve%l_final,               'chain: the sieve''s intake ends')
        if( allocated(sieve%sieve) ) call assert_true(sieve%sieve%get_n_accepted_ptcls() > 0, 'chain: the sieve accepts particles')
        call assert_true(pool%last_export_id > 1,     'chain: the pool publishes for 3D')
        call assert_false(l_cannot_start_3D,          'chain: the final publication has enough selected particles for 3D')
        call assert_true(l_done,                      'chain: 3D reconstructs its first assignment within the time limit')
        if( l_done )then
            ! Reference picking extracts into its 108-pixel working box. Build the same planted
            ! objects in that box for docking; the original movie truths are only 64 pixels.
            truth1_cmp = root//'/truth_state1_compare.mrc'
            truth2_cmp = root//'/truth_state2_compare.mrc'
            call write_truth_volume(truth1_cmp, 1, BOX_DIRECT)
            call write_truth_volume(truth2_cmp, 2, BOX_DIRECT)
            call assert_multistate_truth(s3D%result_projfile, truth1_cmp, truth2_cmp, 'movie chain')
        endif
        ! stop, cancelling what still runs
        call enter(dir_3D)
        call s3D%finalize()
        call s3D%kill()
        call enter(dir_pool)
        call pool%finalize()
        call pool%kill()
        call enter(dir_sieve)
        call sieve%finalize()
        call sieve%kill()
        call enter(dir_refpick)
        call refpick%finalize()
        call refpick%kill()
        call enter(dir_initial)
        if( l_initial_active ) call initial%finalize()
        call initial%kill()
        call enter(dir_optics)
        call optics%finalize()
        call optics%kill()
        call enter(dir_pre)
        if( l_pre_active ) call pre%finalize()
        call pre%kill()
        deallocate(pre, optics, initial, refpick, sieve, pool, s3D)
        call leave_fixture(cwd_saved, root, nfail0)
    end subroutine test_movies_to_solve3D

    ! ---- the stages' command lines: the commanders' defaults, the test's sizes ------------------

    ! common to every stage: a program name outside every UI table (params%new makes no folder),
    ! no output folder, the local queue
    subroutine base_cline( cline, prg, projfile )
        type(cmdline),    intent(inout) :: cline
        character(len=*), intent(in)    :: prg, projfile
        call cline%set('prg',       prg)
        call cline%set('projfile',  projfile)
        call cline%set('qsys_name', 'local')
        call cline%set('walltime',  3600)
    end subroutine base_cline

    ! after a commander's defaults, which ask for an output folder of the stage's own
    subroutine no_folder( cline )
        type(cmdline), intent(inout) :: cline
        call cline%set('mkdir',  'no')
        call cline%set('outdir', '')
    end subroutine no_folder

    subroutine preprocess_cline( cline, dir_movies )
        type(cmdline), intent(inout) :: cline
        class(string), intent(in)    :: dir_movies
        call base_cline(cline, 'stream_chain_preprocess', 'preprocessing.simple')
        call cline%set('dir_movies', dir_movies)
        call cline%set('smpd',       SMPD)
        call cline%set('kv',         KV)
        call cline%set('cs',         CS)
        call cline%set('fraca',      FRACA)
        call cline%set('nthr',       NTHR_JOBS)
        call cline%set('nparts',     2)
        call cline%set('pspecsz',    256)
        call set_preprocess_stream_cline(cline)
        call no_folder(cline)
    end subroutine preprocess_cline

    subroutine optics_cline( cline, dir_pre )
        type(cmdline), intent(inout) :: cline
        class(string), intent(in)    :: dir_pre
        call base_cline(cline, 'stream_chain_optics', 'optics_assignment.simple')
        call cline%set('dir_target', dir_pre)
        call cline%set('nthr',       1)
        call no_folder(cline)
    end subroutine optics_cline

    subroutine initial_analysis_cline( cline, dir_pre, dir_optics )
        type(cmdline), intent(inout) :: cline
        class(string), intent(in)    :: dir_pre, dir_optics
        call base_cline(cline, 'stream_chain_initial_analysis', 'initial_analysis.simple')
        call cline%set('dir_target',        dir_pre)
        call cline%set('optics_dir',        dir_optics)
        call cline%set('smpd',              SMPD)
        call cline%set('nthr',              1)
        call cline%set('nthr2D',            NTHR_JOBS)
        call cline%set('nparts',            1)
        call cline%set('nchunks',           1)
        call cline%set('nptcls_per_cls',    20)
        call cline%set('pick_roi',          'no')
        call cline%set('nstates_pickrefs',  NSTATES3D)
        call cline%set('nstages_pickrefs',  1)
        call cline%set('nspace_pickrefs',   20)
        call cline%set('nthr3D_pickrefs',   NTHR_JOBS)
        call cline%set('nrestarts_collapse', 1)
        call set_initial_analysis_cline(cline)
        ! The standalone default is eight persistent workers. This gate owns one four-thread
        ! worker, matching the downstream stages and the registry's CPU reservation.
        call cline%set('workers',     1)
        call cline%set('worker_nthr', NTHR_JOBS)
        call no_folder(cline)
    end subroutine initial_analysis_cline

    subroutine refpick_cline( cline, dir_pre, dir_optics, pickrefs )
        type(cmdline), intent(inout) :: cline
        class(string), intent(in)    :: dir_pre, dir_optics, pickrefs
        call base_cline(cline, 'stream_chain_refpick', 'reference_based_picking.simple')
        call cline%set('dir_target', dir_pre)
        call cline%set('optics_dir', dir_optics)
        call cline%set('pickrefs',   pickrefs)
        call cline%set('nthr',       NTHR_JOBS)
        call cline%set('nparts',     2)
        call set_refpick_cline(cline)
        call no_folder(cline)
    end subroutine refpick_cline

    subroutine sieve_cline( cline, dir_refpick, dir_optics )
        type(cmdline),           intent(inout) :: cline
        class(string),           intent(in)    :: dir_refpick
        class(string), optional, intent(in)    :: dir_optics
        call base_cline(cline, 'stream_chain_sieve', 'particle_sieving.simple')
        call cline%set('dir_target',     dir_refpick)
        if( present(dir_optics) ) call cline%set('optics_dir', dir_optics)
        call cline%set('nthr',           NTHR_JOBS)
        call cline%set('nparts',         1)
        call cline%set('nchunks',        2)
        call cline%set('nptcls_coarse',  NPTCLS_COARSE)
        call cline%set('nptcls_fine',    NPTCLS_FINE)
        call cline%set('nsample_coarse', NPTCLS_COARSE)
        call cline%set('nsample_fine',   NPTCLS_FINE)
        call cline%set('box_coarse',     BOX)
        call cline%set('box_fine',       BOX)
        call cline%set('ncls_coarse',    NCLS2D)
        call cline%set('ncls_fine',      NCLS2D)
        ! the hard gates only: the learned model was not trained on synthetic class averages
        call cline%set('use_model',      'no')
        call set_sieve_cline(cline)
        call no_folder(cline)
    end subroutine sieve_cline

    subroutine pool_cline( cline, dir_sieve, dir_optics )
        type(cmdline),           intent(inout) :: cline
        class(string),           intent(in)    :: dir_sieve
        class(string), optional, intent(in)    :: dir_optics
        call base_cline(cline, 'stream_chain_pool2D', 'classification_2D.simple')
        call cline%set('dir_target', dir_sieve)
        if( present(dir_optics) ) call cline%set('optics_dir', dir_optics)
        call cline%set('ncls',       NCLS2D)
        call cline%set('nthr',       NTHR_JOBS)
        call cline%set('nparts',     1)
        call set_pool2D_cline(cline)
        call no_folder(cline)
    end subroutine pool_cline

    subroutine solve3D_cline( cline, dir_pool )
        type(cmdline), intent(inout) :: cline
        class(string), intent(in)    :: dir_pool
        call base_cline(cline, 'stream_chain_solve3D', 'solve3D_multistate.simple')
        call cline%set('dir_target', dir_pool)
        call cline%set('nthr',       NTHR_JOBS)
        call cline%set('nparts',     1)
        call cline%set('nstates',    NSTATES3D)
        call cline%set('nthr3D',     NTHR_JOBS)
        call cline%set('nparts3D',   1)
        call set_solve3D_cline(cline)
        call no_folder(cline)
    end subroutine solve3D_cline

    ! Dock both recovered states against both planted truths. State numbering is arbitrary, so
    ! accept the better of the two one-to-one assignments and require the map matched to each
    ! planted truth to clear a small signal floor.
    subroutine assert_multistate_truth( projfile, truth1, truth2, tag )
        class(string),    intent(in) :: projfile, truth1, truth2
        character(len=*), intent(in) :: tag
        class(sp_project), allocatable :: result
        type(string) :: map, docked, stem, truths(2)
        real         :: corr(2,2), corr_direct, corr_mirrored, eulers(3), shifts(3), smpd
        real         :: direct_score, swapped_score, matched_by_truth(2)
        integer      :: state, itruth, box
        logical      :: mirrored, has_map(2)
        allocate(result)
        corr    = -1.
        has_map = .false.
        truths  = [truth1, truth2]
        call result%read(projfile)
        do state = 1, NSTATES3D
            if( .not. result%isthere_in_osout('vol', state) ) cycle
            call result%get_vol('vol', state, map, smpd, box)
            if( .not. file_exists(map) ) cycle
            has_map(state) = .true.
            do itruth = 1, 2
                stem = 'truth_dock_state'//int2str_pad(state, 2)//'_truth'//int2str_pad(itruth, 2)
                docked = stem//MRC_EXT
                call dock_both_hands(truths(itruth), map, MSKDIAM, 100., 10., stem%to_char(), docked, &
                    &corr_direct, corr_mirrored, eulers, shifts, mirrored)
                corr(state, itruth) = max(corr_direct, corr_mirrored)
            enddo
        enddo
        call assert_true(all(has_map), tag//': both recovered states have maps')
        if( all(has_map) )then
            direct_score  = corr(1,1) + corr(2,2)
            swapped_score = corr(1,2) + corr(2,1)
            if( direct_score >= swapped_score )then
                matched_by_truth = [corr(1,1), corr(2,2)]
            else
                matched_by_truth = [corr(2,1), corr(1,2)]
            endif
            call assert_true(matched_by_truth(1) >= TRUTH_CORR_MIN, &
                &tag//': a recovered state correlates with planted truth 1')
            call assert_true(matched_by_truth(2) >= TRUTH_CORR_MIN, &
                &tag//': a different recovered state correlates with planted truth 2')
        endif
        call result%kill
        deallocate(result)
    end subroutine assert_multistate_truth

    ! ---- fixtures -----------------------------------------------------------------------------

    ! Seed p07 through its saved-reference record with low-pass versions of
    ! the planted volumes. The worker assigns and reconstructs the particles.
    subroutine write_sieve_state_refs( dir_3D )
        class(string), intent(in) :: dir_3D
        real, parameter :: SEED_REF_LP = 12.
        type(string) :: refdir, name
        integer      :: funit, state
        refdir = stage_dir(dir_3D, REFS_DIR)
        open(newunit=funit, file=refdir%to_char()//'/'//REFS_RECORD, status='new', action='write')
        write(funit,*) NSTATES3D, BOX_DIRECT, SMPD
        write(funit,*) -1., -1., -1. ! no measured even/odd or docking statistics for fixture references
        do state = 1, NSTATES3D
            name = 'ref_state'//int2str_pad(state, 2)//MRC_EXT
            call write_truth_volume(refdir//'/'//name, state, BOX_DIRECT, lp=SEED_REF_LP)
            write(funit,'(A)') name%to_char()
        enddo
        close(funit)
    end subroutine write_sieve_state_refs

    ! `root`/`name`, made; its absolute path
    function stage_dir( root, name ) result( dir )
        class(string),    intent(in) :: root
        character(len=*), intent(in) :: name
        type(string) :: dir
        dir = root//'/'//name
        call simple_mkdir(dir)
    end function stage_dir

    ! enters `dir`, where the stage it belongs to works, for the queue's scripts too
    subroutine enter( dir )
        class(string), intent(in) :: dir
        call simple_chdir(dir)
        CWD_GLOB = dir%to_char()
    end subroutine enter

    ! one of two distinct asymmetric multi-lobed objects in a `box`^3 volume
    subroutine write_truth_volume( fname, state, box, lp )
        class(string),  intent(in) :: fname
        integer,        intent(in) :: state, box
        real, optional, intent(in) :: lp
        integer, parameter   :: NBLOBS = 9
        real,    allocatable :: rmat(:,:,:)
        type(image) :: vol
        integer     :: i, j, k, iblob
        real        :: x(3), c, cen(3,NBLOBS), sig(NBLOBS), weight(NBLOBS)
        if( state == 1 )then
            cen = reshape([0.,0.,0.,  7.,0.,0.,  -7.,0.,0.,  0.,7.,0.,  0.,-7.,0.,  0.,0.,7.,  0.,0.,-7.,&
                &12.,8.,-5.,  -11.,9.,6.], [3,NBLOBS])
            sig    = [3.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2., 2.]
            weight = [1., 0.8, 0.7, 0.75, 0.65, 0.8, 0.7, 0.6, 0.55]
        else
            cen = reshape([-14.,-5.,-4.,  -9.,-1.,1.,  -4.,4.,5.,  2.,8.,1.,  7.,4.,-5.,  12.,-1.,-1.,&
                &15.,-7.,5.,  0.,-10.,8.,  -8.,10.,-7.], [3,NBLOBS])
            sig    = [2.5, 2.8, 2.5, 2.5, 2.5, 2.8, 2.2, 2.2, 2.2]
            weight = [0.65, 0.8, 0.7, 0.9, 0.75, 1., 0.6, 0.55, 0.5]
        endif
        allocate(rmat(box,box,box), source=0.)
        c = real(box / 2 + 1)
        do k = 1,box
            do j = 1,box
                do i = 1,box
                    x = [real(i), real(j), real(k)] - c
                    do iblob = 1,NBLOBS
                        rmat(i,j,k) = rmat(i,j,k) + WEIGHT(iblob) * exp(-sum((x - CEN(:,iblob))**2) / (2. * SIG(iblob)**2))
                    enddo
                enddo
            enddo
        enddo
        call vol%new([box,box,box], SMPD, wthreads=.false.)
        call vol%set_rmat(rmat, .false.)
        if( present(lp) ) call vol%bp(0., lp)
        call vol%write(fname)
        call vol%kill
    end subroutine write_truth_volume

    ! nptcls simulated particle images of `vol`, with CTF (one defocus) and noise; the stack's
    ! absolute path
    function simulate_particle_stack( vol, oritab, outstk, nptcls ) result( stk )
        class(string), intent(in) :: vol, oritab, outstk
        integer,       intent(in) :: nptcls
        class(cmdline), allocatable :: cline
        type(string)                       :: stk
        type(commander_simulate_particles) :: xsim
        allocate(cline)
        call cline%set('prg',      'simulate_particles')
        call cline%set('mkdir',    'no')
        call cline%set('vol1',     vol)
        call cline%set('oritab',   oritab)
        call cline%set('outstk',   outstk)
        call cline%set('outfile',  outstk//'.txt')
        call cline%set('nptcls',   nptcls)
        call cline%set('nthr',     NTHR_JOBS)
        call cline%set('smpd',     SMPD)
        call cline%set('mskdiam',  MSKDIAM)
        call cline%set('pgrp',     'c1')
        call cline%set('ctf',      'yes')
        call cline%set('snr',      SIM_SNR)
        call cline%set('kv',       KV)
        call cline%set('cs',       CS)
        call cline%set('fraca',    FRACA)
        call cline%set('defocus',  DEFOCUS)
        call cline%set('dferr',    0.)
        call cline%set('astigerr', 0.)
        call cline%set('bfac',     0.)
        call cline%set('bfacerr',  0.)
        call cline%set('sherr',    2.)
        call xsim%execute(cline)
        call cline%kill
        stk = simple_abspath(outstk)
    end function simulate_particle_stack

    ! repeat a finite spiral so every pose has enough particles to make a coherent class average
    subroutine write_repeated_orientations( fname, nptcls, nposes )
        class(string), intent(in) :: fname
        integer,       intent(in) :: nptcls, nposes
        type(oris) :: poses, particles
        type(ori)  :: pose
        integer    :: i
        call poses%new(nposes, is_ptcl=.false.)
        call poses%spiral()
        call particles%new(nptcls, is_ptcl=.true.)
        do i = 1,nptcls
            call poses%get_ori(mod(i - 1, nposes) + 1, pose)
            call particles%set_ori(i, pose)
        enddo
        call particles%write(fname, [1,nptcls])
        call pose%kill
        call particles%kill
        call poses%kill
    end subroutine write_repeated_orientations

    ! interleave two equal-size stacks, flipping their order every swap_stride pairs
    function interleave_stacks( stk1, stk2, n_each, swap_stride, box, outstk ) result( stk )
        class(string), intent(in) :: stk1, stk2, outstk
        integer,       intent(in) :: n_each, swap_stride, box
        type(string) :: stk
        type(image)  :: img
        integer      :: i
        call img%new([box,box,1], SMPD, wthreads=.false.)
        do i = 1,n_each
            if( mod((i - 1) / swap_stride, 2) == 0 )then
                call img%read(stk1, i)
                call img%write(outstk, 2 * i - 1)
                call img%read(stk2, i)
                call img%write(outstk, 2 * i)
            else
                call img%read(stk2, i)
                call img%write(outstk, 2 * i - 1)
                call img%read(stk1, i)
                call img%write(outstk, 2 * i)
            endif
        enddo
        call img%kill
        stk = simple_abspath(outstk)
    end function interleave_stacks

    ! reference picking's completed sets in dir_refpick: the particles of all_stk split into
    ! nmics stacks of nptcls_mic, one per micrograph, nmics_set micrographs per set
    subroutine write_picking_sets( all_stk, dir_refpick, nmics, nptcls_mic, nmics_set, box )
        class(string), intent(in) :: all_stk, dir_refpick
        integer,       intent(in) :: nmics, nptcls_mic, nmics_set, box
        class(sp_project), allocatable :: set
        type(image)     :: img
        type(ctfparams) :: ctfvars
        type(string)    :: stk, fname
        integer         :: imic, iset, j, jmic, nsets
        allocate(set)
        ctfvars%ctfflag = CTFFLAG_YES
        ctfvars%smpd    = SMPD
        ctfvars%kv      = KV
        ctfvars%cs      = CS
        ctfvars%fraca   = FRACA
        ctfvars%dfx     = DEFOCUS
        ctfvars%dfy     = DEFOCUS
        call img%new([box,box,1], SMPD, wthreads=.false.)
        nsets = nmics / nmics_set
        imic  = 0
        do iset = 1,nsets
            call set%os_mic%new(nmics_set, is_ptcl=.false.)
            do jmic = 1,nmics_set
                imic = imic + 1
                stk  = dir_refpick//'/mic_'//int2str_pad(imic,3)//'.mrcs'
                do j = 1,nptcls_mic
                    call img%read(all_stk, (imic - 1) * nptcls_mic + j)
                    call img%write(stk, j)
                enddo
                call set%add_stk(stk, ctfvars)
                call set%os_mic%set(jmic, 'intg',      dir_refpick//'/mic_'//int2str_pad(imic,3)//'_intg.mrc')
                call set%os_mic%set(jmic, 'imgkind',   'mic')
                call set%os_mic%set(jmic, 'state',     1)
                call set%os_mic%set(jmic, 'nptcls',    nptcls_mic)
                call set%os_mic%set(jmic, 'importind', imic)
                call set%os_mic%set(jmic, 'smpd',      SMPD)
                call set%os_mic%set(jmic, 'kv',        KV)
                call set%os_mic%set(jmic, 'cs',        CS)
                call set%os_mic%set(jmic, 'fraca',     FRACA)
                call set%os_mic%set(jmic, 'dfx',       DEFOCUS)
                call set%os_mic%set(jmic, 'dfy',       DEFOCUS)
                call set%os_mic%set(jmic, 'angast',    0.)
                call set%os_mic%set(jmic, 'ctf',       'yes')
                call set%os_mic%set(jmic, 'xdim',      1024)
                call set%os_mic%set(jmic, 'ydim',      1024)
            enddo
            fname = dir_refpick//'/'//DIR_STREAM_COMPLETED//int2str_pad(iset, 5)//METADATA_EXT
            call set%update_projinfo(fname)
            call set%write(fname)
            call set%kill
        enddo
        call img%kill
    end subroutine write_picking_sets

    ! the moldiam.txt make_pickrefs writes beside the picking references
    subroutine write_moldiam( dir_refpick, box )
        class(string), intent(in) :: dir_refpick
        integer,       intent(in) :: box
        type(oris) :: moldiam
        call moldiam%new(1, is_ptcl=.false.)
        call moldiam%set(1, 'mskdiam',         MSKDIAM)
        call moldiam%set(1, 'moldiam',         MSKDIAM / 1.2)
        call moldiam%set(1, 'box_for_extract', box)
        call moldiam%write(dir_refpick//'/'//STREAM_MOLDIAM)
        call moldiam%kill
    end subroutine write_moldiam

    ! n reprojections of `vol` in stk (no CTF); the stack's absolute path
    function reproject_truth( vol, stk, n ) result( stk_abs )
        class(string), intent(in) :: vol, stk
        integer,       intent(in) :: n
        class(cmdline), allocatable :: cline
        type(string)              :: stk_abs
        type(commander_reproject) :: xreproject
        allocate(cline)
        call cline%set('prg',     'reproject')
        call cline%set('mkdir',   'no')
        call cline%set('vol1',    vol)
        call cline%set('outstk',  stk)
        call cline%set('smpd',    SMPD)
        call cline%set('pgrp',    'c1')
        call cline%set('mskdiam', MSKDIAM)
        call cline%set('nspace',  n)
        call cline%set('nthr',    1)
        call xreproject%execute(cline)
        call cline%kill
        stk_abs = simple_abspath(stk)
    end function reproject_truth

    ! nmovies movies of nframes frames of mic_box pixels in dir_movies, each with the
    ! particles of ptcl_stk under a CTF (defocus varying over the movies) and noise
    subroutine simulate_movies( ptcl_stk, dir_movies, nmovies, mic_box, nframes )
        class(string), intent(in) :: ptcl_stk, dir_movies
        integer,       intent(in) :: nmovies, mic_box, nframes
        character(len=*), parameter   :: MOVIE_FILE = 'simulate_movie.mrc'
        class(cmdline),   allocatable :: cline
        type(commander_simulate_movie) :: xsim
        type(string)                   :: simdir
        integer                        :: i
        allocate(cline)
        simdir = stage_dir(string(CWD_GLOB), 'simulate_movies')
        call enter(simdir)
        do i = 1,nmovies
            call cline%set('prg',     'simulate_movie')
            call cline%set('mkdir',   'no')
            call cline%set('stk',     ptcl_stk)
            call cline%set('xdim',    mic_box)
            call cline%set('ydim',    mic_box)
            call cline%set('nframes', nframes)
            call cline%set('smpd',    SMPD)
            call cline%set('snr',     SIM_SNR)
            call cline%set('kv',      KV)
            call cline%set('cs',      CS)
            call cline%set('fraca',   FRACA)
            call cline%set('defocus', DEFOCUS + 0.05 * real(mod(i - 1, 10)))
            call cline%set('trs',     1.0)
            call cline%set('nthr',    1)
            call xsim%execute(cline)
            call cline%kill
            call simple_rename(MOVIE_FILE, dir_movies//'/movie_'//int2str_pad(i,3)//MRC_EXT)
        enddo
    end subroutine simulate_movies

end module simple_stream_chain_tester
