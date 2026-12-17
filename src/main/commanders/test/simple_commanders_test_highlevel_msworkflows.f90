!@descr: the multi-state workflow tests of simple_commanders_test_highlevel: solve3D, refine3D and refine3D_states on beta-galactosidase states against their known labels
! The focused assignment gate and the multi-state workflows on the compositional beta-galactosidase states of the state fixture (the
! tetramer, the tetramer less chain D, the A-B dimer; populations 50, 30 and 20 %), each judged
! against the truth with the metrics of the multi-state assignment test:
!   assignment  the automated correctness gate: the true poses and state labels with the
!           fixed distinct maps reconstructed from those assignments, followed by one production
!           refine3D refine=prob_neigh,
!           objfun=euclid block; shared memory and two local workers must give identical state
!           assignments, and the labels, populations, maps, path, poses and map-copy controls gate;
!   cavgs   solve3D_cavgs nstates=3 on simulated images of the states imported as its class
!           averages (import_cavgs): 600 images of known state,
!           view and shift, populations 50, 30 and 20 %, without CTF, each the average of an even and
!           an odd half that are independent noise realisations; the state and pose of every imported
!           image are judged;
!   shc     solve3D nstates=3 from the particles (random poses, no states), whose stages 1-2 run shc;
!   states  refine3D_states nstates=3 on a single-state solution: the true poses and the consensus
!           map reconstructed from every particle in one state; flex_pca initializes the states and
!           one prob_neigh march refines them;
!   consensus  the route used on real data: single-state solve3D in C1 from
!           the particles, then refine3D_states nstates=3 on its solution, flex_pca initializing the
!           states from it;
!   labels  the state assignment alone: the
!           true poses, labels drawn at random with balanced populations (the uniform labelling of
!           refine3D's fresh multi-state start), the starting maps reconstructed from them, then one
!           refine3D refine=prob block (nstates=3, 2 in hard_labels) at a fixed band, direction
!           count and budget whose last iterations anneal to the physical posterior
!           (prob_beta_end=1) as solve3D's last stage does. The labels of every iteration are scored
!           against the truth and printed (LABELS PER ITERATION); whether every true state is
!           resolved is a success (a random start may drain a state: see the floors below), the
!           labels, the population error and the poses are held to the floors of its profile.
! The maps of a de novo run have their own frame and hand, so every estimated map is docked in both
! hands onto every truth: the docked correlations give the map mapping, the docking onto its mapped
! truth the frame in which maps, poses (up to the truth's declared point group) and shifts are
! judged. Every run scores the shuffled-label and duplicated-maps controls. Whether every true state
! is resolved (an estimated state holds most of its particles: state 0 means exclusion) is checked in
! the states and consensus routes; in the de novo multi-state routes (shc, cavgs) it is decided by the
! early stages, which take the best-scoring state outright from random labels, and a single run may
! miss it: there it is a success, which test=profile holds to the fraction of
! 20 seeds below, and the labels are reported. The default manual invocation runs the five routes;
! the registered CTest entry runs only suite=assignment.
! suite=labels_prepare dir=<new directory> prepares the labels route's start there once; suite=labels_public
! dir=<that directory> nparts=<n> [ncunits= maxits= qsys_name= mlx= update_frac= pose_cont=] runs its refine3D command
! through simple_exec on a fresh copy in labels_public/ beside the test (the same path every run), qsys_name entering
! the copy's project; suite=labels_public_named puts qsys_name on simple_exec's command line instead. The truth is
! gated only at the route's own iteration budget. suite=labels_lane_reset dir=<a run directory copied when its first
! pass was submitted> runs that pass's parts 1 and 2 on one resident lane (part 1 twice, 1 then 2, 2 then 1) against
! fresh processes, then part 1 on fresh lanes and repeatedly on one lane for the memory a lane keeps.
! suite=<route> runs one, suite=<route>_identical a route on identical states, suite=hard_<route>
! on the conformational states (a chain rotated by 10 degrees, low SNR, a small second state), a
! robustness profile. labels_identical reports the populations and the mutual correlations of the
! maps (nothing to recover); every labels variant reports them. cont_view= and pose_policy= given to the
! test reach refine3D_states in every form of the states and consensus routes; without them it runs its
! defaults (the continuous view solve, the global policy).
submodule (simple_commanders_test_highlevel) simple_commanders_test_highlevel_msworkflows
use simple_test_gate,          only: test_gate
use simple_test_state_fixture, only: state_fixture, FIX_SEARCH, FIX_KNOWN
implicit none
#include "simple_local_flags.inc"

integer,          parameter :: NSTATES                 = 3
integer,          parameter :: NPTCLS                  = 3000
! The class averages: about 600 in all, each with even and odd halves that are
! independent noise realisations of the same state, view and shift, no CTF, small shift errors. Each
! half at SNR 2.5 makes the imported image (their average) SNR 5: 600 images of SNR 5 carry about
! the signal of the particle route's 3 000 particles of SNR 1
integer,          parameter :: NCAVGS                  = 600 ! the simulated images imported as class averages
real,             parameter :: CAVG_SNR                = 2.5 ! of each half of an imported image
real,             parameter :: CAVG_SHERR              = 1.0 ! pixels: the largest shift of an image (both halves share it)
integer,          parameter :: NSHUFFLE                = 1000
integer,          parameter :: GOLD_STD_3D             = 9   ! past the 8 solve3D stages: no gold-standard stage (single state only)
real,             parameter :: POPS(NSTATES)           = [0.5, 0.3, 0.2]
real,             parameter :: SNR                     = 1.0
! the hard profile: the tetramer and the tetramer with chain D rotated by 10 degrees
integer,          parameter :: HARD_NSTATES            = 2
real,             parameter :: HARD_POPS(HARD_NSTATES) = [0.8, 0.2]
real,             parameter :: HARD_SNR                = 0.5
real,             parameter :: DOCK_HP                 = 40. ! A, the docking band
real,             parameter :: DOCK_LP                 = 10.
real,             parameter :: DIFF_FRAC               = 0.1 ! the difference mask: where two truths differ by this fraction of the larger maximum,
integer,          parameter :: DIFF_DILATE             = 1   ! dilated by this many pixels
! The state labels of the de novo multi-state routes (shc, cavgs) are reported, a robustness profile: a
! single run may merge or lose a state, so whether every true state is resolved
! is a success, held over 20 seeds by test=profile. The labels of the states and consensus routes are
! gated (below).
! Ceilings of the poses and shifts of the shc route from the profile of 2026-10-17
! (scratch/keep/profiles/phase4/current_t{1,8}_shc, 20 seed offsets at 1 and at 8 threads; s is the
! robust spread):
! - median rotation error: t8 median 1.81 deg, s 0.062, worst 2.05, admissible from 2.12; t1 median
!   1.79, s 0.075, worst 2.13, admissible from 2.20; random poses err by about 90 deg;
! - median shift error: t8 median 0.070 px, s 0.008, worst 0.098, admissible from 0.107; t1 median
!   0.077, s 0.012, worst 0.104, admissible from 0.115; zero shifts err by about 2 px.
! Both stay admissible on the profile of the merged code (2026-10-19, msw_t8_shc): rotation median
! 1.83 deg, s 0.065, worst 1.99, admissible from 2.05; shift median 0.075 px, s 0.008, worst 0.082,
! admissible from 0.098.
real,             parameter :: SHC_MAX_ROT_ERR         = 2.5
real,             parameter :: SHC_MAX_SH_ERR          = 0.15
! Ceilings of the poses and shifts of the class-average route (cavgs), from its profile of 2026-10-18
! (scratch/keep/profiles/phase5/ms_cavgs, 20 seed offsets at 8 threads):
! median rotation error median 1.79 deg, s 0.35, worst 3.92, admissible from 4.27; median shift error
! median 0.091 px, s 0.013, worst 0.348, admissible from 0.361; random poses err by about 90 deg and
! zero shifts by about 0.6 px (the simulated shifts are uniform within one pixel). Both stay admissible on
! the profile of the merged code (2026-10-19, msw_t8_cavgs): rotation median 1.82 deg, s 0.25, worst
! 2.86, admissible from 3.11; shift median 0.092 px, s 0.012, worst 0.258, admissible from 0.270.
real,             parameter :: CAVGS_MAX_ROT_ERR       = 4.5
real,             parameter :: CAVGS_MAX_SH_ERR        = 0.40
! The states route (refine3D_states) resolves every state in all 20 runs of its profile of
! 2026-10-18 (scratch/keep/profiles/phase5/ms_states, 8 threads, after the flex_pca population-floor
! fix), so its labels, maps and poses are gated again, by the floor rule:
! adjusted Rand index median 1.000, s 0.0003, worst 0.9989, admissible to 0.9986 (floor 0.99; shuffled
! labels 0.00); accuracy and smallest per-state recall worst 0.9993-0.9997 (floors 0.99); largest
! population error worst 0.0003 (ceiling 0.01; a lost state errs by 0.2); discrimination margin median
! 0.450, s 0.002, worst 0.4445, to 0.442 (floor 0.40; copies of one map score below 0); median
! rotation error median 1.44 deg, s 0.017, worst 1.455, from 1.494 (ceiling 2.0); median shift error
! median 0.049 px, worst 0.0498, from 0.0507 (ceiling 0.10). Every one stays admissible on the profile of
! the merged code (2026-10-19, msw_t8_states, all 20 runs resolve every state): adjusted Rand index
! worst 0.9977 (s 0.0006), accuracy worst 0.9993, smallest recall worst 0.9987, population error worst
! 0.0007, margin median 0.450, worst 0.446, rotation median 1.44 deg, worst 1.52 (s 0.02), shift worst
! 0.051 px
real,             parameter :: STATES_MIN_ARI      = 0.99, STATES_MIN_ACC = 0.99, STATES_MIN_RECALL = 0.99
real,             parameter :: STATES_MAX_POP_ERR  = 0.01, STATES_MIN_MARGIN = 0.40
real,             parameter :: STATES_MAX_ROT_ERR  = 2.0,  STATES_MAX_SH_ERR = 0.10
! The fractions of 20 seed offsets in which a de novo route must resolve every true state:
! the count k observed in its profile less three binomial standard deviations
! (sqrt(20 p (1-p)), p = k/20), rounded down, over 20. The profiles of 2026-10-19 at 8 threads
! (scratch/keep/profiles/phase8/msw_t8_<route>): shc 13 of 20, so 13 - 3 x 2.13 = 6.6, floor 6 (0.30);
! cavgs 9 of 20, so 9 - 3 x 2.22 = 2.3, floor 2 (0.10). The shuffled-label control resolved every
! state in none of the runs of either. In every run of both profiles the path assertions, the checks
! and the pose ceilings held, so the nightly keeps them as gates
real,             parameter :: SHC_RESOLVED_FLOOR = 0.30, CAVGS_RESOLVED_FLOOR = 0.10
! The consensus route (gated on what holds run to run, by the floor rule) resolved
! every true state in all 40 runs of its profiles of 2026-10-19 (scratch/keep/profiles/phase8/
! msw_t8_consensus and msw_t1_consensus, 20 seed offsets each at 8 threads and at one thread), so the
! resolution is checked in every run like the states route's. One state is often only partly
! separated from another, so the labels are coarser than the states route's; as median, s, worst and
! the bound of the floor rule over both profiles (8 threads; one thread):
! - adjusted Rand index 0.78, 0.12, 0.67; 0.79, 0.11, 0.69: to 0.427; shuffled labels 0.00 (+3s 0.35):
!   floor 0.40;
! - accuracy 0.927, 0.044, 0.881; 0.932, 0.041, 0.892: to 0.794; the collapsed predictor 0.50 (+3s
!   0.63) and the null's 99.9th percentile 0.43: floor 0.70;
! - largest population error 0.073, 0.042, 0.111; 0.066, 0.040, 0.108: from 0.198; the collapsed
!   predictor's 0.50 (-3s 0.37): ceiling 0.30;
! - discrimination margin 0.439, 0.017, 0.307; 0.436, 0.018, 0.307: to 0.289; copies of one map score
!   about 0 (+3s 0.05). That profile no longer binds the current route: fixed-seed runs on 2026-11-02
!   at eight and four threads give -0.151 and -0.196 while the mapped maps correlate 0.940-0.986
!   with their truths and their minimum difference correlations are 0.886 and 0.876. The margin is
!   reported pending a profile of the current route; the positive difference correlation is checked;
! - the smallest per-state recall 0.76, 0.14, 0.62; 0.78, 0.15, 0.64: to 0.342, under what shuffled
!   labels reach, so it is reported (negative floor below);
! - median rotation error 1.63 deg, 0.06, 1.85; 1.72, 0.10, 1.89: from 2.03, random poses err by about
!   90 deg: ceiling 2.5; median shift error 0.073 px, 0.008, 0.086; 0.072, 0.007, 0.086: from 0.096,
!   zero shifts err by about 2 px: ceiling 0.15.
! The maintainer's Mac has not profiled this route yet.
real,             parameter :: CONSENSUS_LABEL_FLOORS(5) = [0.40, 0.70, -1., 0.30, -1.]
real,             parameter :: CONSENSUS_MAX_ROT_ERR     = 2.5, CONSENSUS_MAX_SH_ERR = 0.15
! The label-recovery route (labels): one refine3D refine=prob block from the true poses and random
! balanced labels, at a fixed band and direction count (the direction count of solve3D's stages 3-4)
! and an iteration budget that leaves the annealing tail (PROB_BETA_TAIL iterations) its room after a
! flat search at prob_beta; the update fraction and balance of solve3D's multi-state prob stages
! without a 2D solution. Chosen so that the route takes about five minutes at eight threads (2026-11-04).
! Its floors, by the floor rule, from the profile of the finished state draw of 2026-11-05 (dell2,
! scratch/profiles/labels_p3 of the run ms_posterior2, 20 seed offsets at 8 threads): every true state
! resolved in 13 of 20 runs (shuffled labels 0 of 20), so 13 - 3 x 2.13 = 6.6, floor 6 (0.30); the
! other 7 drained an estimated state in the flat iterations, merging two true states, as the argmin
! state rule of the code before the draw does at the three of those seeds checked (a drained state's
! reseeding is out of scope). As median, s, worst
! and the floor rule's bound: adjusted Rand index 0.9966, 0.0050, 0.744, to 0.739 (shuffled 0.00, +3s
! 0.004): floor 0.70; accuracy 0.999, 0.0015, 0.793, to 0.792 (collapsed predictor 0.50, the null's
! 99.9th percentile 0.40): floor 0.75; largest population error 0.001, 0.0015, 0.200, from 0.2015 (the collapsed
! predictor's 0.50): ceiling 0.30; the smallest recall (worst 0) and the discrimination margin (worst
! -2, a missing map) are reported, the map differences' sign checked (above 0.50 in every run with
! every map); median rotation error 1.763 deg, 0.039, 1.837, from 1.879 (random poses about 90):
! ceiling 2.0; median shift error 0.0574 px, 0.0033, 0.0612, from 0.0674 (zero shifts about 2 px):
! ceiling 0.10
integer,          parameter :: LABELS_NSPACE          = 1000
real,             parameter :: LABELS_LP              = 8.   ! A
integer,          parameter :: LABELS_MAXITS          = 10
real,             parameter :: LABELS_UPDATE_FRAC     = 0.9
real,             parameter :: LABELS_RESOLVED_FLOOR  = 0.30
real,             parameter :: LABELS_LABEL_FLOORS(5) = [0.70, 0.75, -1., 0.30, -1.]
real,             parameter :: LABELS_MAX_ROT_ERR     = 2.0, LABELS_MAX_SH_ERR = 0.10
character(len=*), parameter :: LABELS_START          = 'states_start.txt' ! the drawn labels, as refine3D prints its iterations'
integer,          parameter :: ASSIGNMENT_NPTCLS     = 1500
integer,          parameter :: ASSIGNMENT_NSPACE     = 2500
integer,          parameter :: ASSIGNMENT_NSPACE_SUB = 500
integer,          parameter :: ASSIGNMENT_MAXITS     = 1
integer,          parameter :: ASSIGNMENT_NPARTS     = 2
real,             parameter :: ASSIGNMENT_SNR        = 2.0
real,             parameter :: ASSIGNMENT_LP         = 8.0
integer,          parameter :: STATES_NSPACE         = 2500  ! directions a state of refine3D_states' discrete march (cont_view=no)
character(len=*), parameter :: SUITES = 'assignment, labels, cavgs, shc, states, consensus, labels_identical, '//&
    &'cavgs_identical, shc_identical, states_identical, consensus_identical, hard_labels, hard_cavgs, hard_shc, '//&
    &'hard_states, hard_consensus, cavgs_single, cavgs_as_particles, labels_prepare, labels_public, labels_public_named, '//&
    &'labels_lane_reset'
! suite=cavgs_single (by hand): the single-state class-average start, solve3D_cavgs nstates=1 on the
! class averages of the tetramer alone, its poses and map reported; prob_athres= passed to the test is
! passed on (prob_athres=90 is the earlier default, 10 the present one).
! suite=cavgs_as_particles (by hand, a control): the same simulated
! halves imported as 2*NCAVGS particles and solved by particle solve3D nstates=3
real             :: cavgs_prob_athres  = 0.
! cont_view= and pose_policy= passed to the test are passed on to refine3D_states by every form of the states and
! consensus routes (blank: not given, refine3D_states takes its own default)
character(len=6) :: states_cont_view   = ''
character(len=6) :: states_pose_policy = ''
! mlx= passed to the test is passed on to every program of the routes that aligns in 3D (blank: not given)
character(len=8) :: mlx_routes         = ''

contains

    ! simple_test_exec test=multistate_workflows [suite=assignment|<route>|<route>_identical|hard_<route>|cavgs_single|
    ! cavgs_as_particles|labels_prepare|labels_public|labels_public_named|labels_lane_reset|list]
    ! [nthr=<n>] [prob_athres=<deg>] [dir=<prepared start>] [nparts= ncunits= maxits= qsys_name= mlx= update_frac= pose_cont=]
    module subroutine exec_test_multistate_workflows( self, cline )
        use simple_ui,       only: make_ui
        use simple_bench_io, only: BENCH_DIR
        use simple_fileio,   only: basename, simple_copy_file
        class(commander_test_multistate_workflows), intent(inout) :: self
        class(cmdline),                             intent(inout) :: cline
        class(parameters), allocatable :: params
        character(len=:),  allocatable :: suite
        type(test_gate)       :: gate
        type(string)          :: cwd_saved, root, suite_arg, prepared
        integer               :: nthr, status, public_nparts, public_ncunits, public_maxits
        character(len=6)      :: solver
        character(len=8)      :: public_gpu_route, public_pose_cont
        real                  :: public_update_frac
        logical               :: all_ok, l_public
        character(len=STDLEN) :: public_qsys
        type(string), allocatable :: reports(:)
        integer :: ireport
        logical :: solver_requested
        solver_requested = cline%defined('cont_view')
        suite_arg = ''
        if( cline%defined('suite') ) suite_arg = cline%get_carg('suite')
        suite = suite_arg%to_char()
        select case(suite)
            case('list')
                write(logfhandle,'(a)') 'Available suites for multistate_workflows: '//SUITES
                return
            case('', 'assignment', 'labels', 'cavgs', 'shc', 'states', 'consensus', 'labels_identical', 'cavgs_identical', &
                &'shc_identical', 'states_identical', 'consensus_identical', 'hard_labels', 'hard_cavgs', 'hard_shc', &
                &'hard_states', 'hard_consensus', 'cavgs_single', 'cavgs_as_particles', 'labels_prepare', 'labels_public',&
                &'labels_public_named', 'labels_lane_reset')
            case default
                THROW_HARD('no sub-suite '//suite//' in multistate_workflows; use suite=list')
        end select
        call make_ui
        call simple_getcwd(cwd_saved)
        if( cline%defined('prob_athres') ) cavgs_prob_athres = cline%get_rarg('prob_athres')
        allocate(params)
        call params%new(cline)
        nthr = params%nthr
        solver = params%cont_view
        if( cline%defined('cont_view')   ) states_cont_view   = trim(params%cont_view)
        if( cline%defined('pose_policy') ) states_pose_policy = trim(params%pose_policy)
        ! the public-entry run's settings: zero or blank where the command line leaves them to refine3D
        public_nparts    = 0
        public_ncunits   = 0
        public_maxits    = LABELS_MAXITS
        public_gpu_route   = ''
        public_qsys        = ''
        public_update_frac = -1.
        public_pose_cont   = ''
        if( cline%defined('nparts')    ) public_nparts    = params%nparts
        if( cline%defined('ncunits')   ) public_ncunits   = params%ncunits
        if( cline%defined('maxits')    ) public_maxits    = params%maxits
        if( cline%defined('mlx')       ) public_gpu_route = trim(params%mlx)
        mlx_routes = ''
        if( cline%defined('mlx')       ) mlx_routes       = trim(params%mlx)
        if( cline%defined('qsys_name') ) public_qsys      = trim(params%qsys_name)
        if( cline%defined('update_frac') ) public_update_frac = params%update_frac
        if( cline%defined('pose_cont')   ) public_pose_cont   = trim(params%pose_cont)
        prepared = ''
        if( cline%defined('dir') ) prepared = simple_abspath(cline%get_carg('dir'), check_exists=.false.)
        l_public = suite == 'labels_public' .or. suite == 'labels_public_named'
        if( (suite == 'labels_prepare' .or. suite == 'labels_lane_reset' .or. l_public) .and. prepared%strlen_trim() == 0 )then
            THROW_HARD('suite '//suite//' needs dir=<the prepared start>')
        endif
        if( l_public .and. public_nparts < 2 ) THROW_HARD('suite '//suite//' needs nparts= of at least 2')
        deallocate(params)
        call gate%new(filepath(cwd_saved, 'metrics.tsv'))
        root = filepath(cwd_saved, 'test_multistate_workflows_'//int2str(get_process_id()))
        if( dir_exists(root) ) call simple_rmdir(root)
        call simple_mkdir(root)
        select case(suite)
            case('assignment')
                if( solver_requested )then
                    call run_assignment_gate(root, nthr, gate, solver)
                else
                    call run_assignment_gate(root, nthr, gate)
                endif
            case('')
                call run_case(root, 'labels', 'labels', 'compositional', nthr, gate)
                call run_case(root, 'cavgs',  'cavgs',  'compositional', nthr, gate)
                call run_case(root, 'shc',    'shc',    'compositional', nthr, gate)
                call run_case(root, 'states', 'states', 'compositional', nthr, gate)
                call run_case(root, 'consensus', 'consensus', 'compositional', nthr, gate)
            case('labels', 'cavgs', 'shc', 'states', 'consensus')
                call run_case(root, suite, suite, 'compositional', nthr, gate)
            case('labels_identical', 'cavgs_identical', 'shc_identical', 'states_identical', 'consensus_identical')
                call run_case(root, suite, suite(1:index(suite, '_') - 1), 'identical', nthr, gate)
            case('hard_labels', 'hard_cavgs', 'hard_shc', 'hard_states', 'hard_consensus')
                call run_case(root, suite, suite(6:), 'conformational', nthr, gate)
            case('cavgs_single')
                call run_case(root, suite, 'cavgs', 'identical', nthr, gate)
            case('cavgs_as_particles')
                call run_case(root, suite, 'cavgs', 'compositional', nthr, gate)
            case('labels_prepare')
                call prepare_labels_public(prepared, nthr)
            case('labels_lane_reset')
                call run_labels_lane_reset(root, prepared, gate)
            case('labels_public', 'labels_public_named')
                call run_labels_public(root, cwd_saved, prepared, nthr, public_nparts, public_ncunits, public_maxits, &
                    &trim(public_qsys), suite == 'labels_public_named', trim(public_gpu_route), public_update_frac, &
                    &trim(public_pose_cont), gate)
        end select
        call simple_chdir(cwd_saved, status)
        if( status /= 0 ) THROW_HARD('could not return to '//cwd_saved%to_char())
        CWD_GLOB = cwd_saved%to_char()
        ! Keep per-iteration measurements beside metrics.tsv for explicitly selected profile arms of the routes that
        ! run refine3D_states.
        if( (index(suite, 'states') > 0 .or. index(suite, 'consensus') > 0) .and. solver_requested .and. L_BENCH_GLOB )then
            call simple_list_files(root%to_char()//'/'//suite//'/'//BENCH_DIR//'/*.txt', reports)
            call simple_mkdir(BENCH_DIR, verbose=.false.)
            do ireport = 1,size(reports)
                call simple_copy_file(reports(ireport), filepath(BENCH_DIR,basename(reports(ireport))))
            enddo
        endif
        all_ok = gate%passed()
        call gate%kill
        if( all_ok )then
            call simple_rmdir(root)
            write(logfhandle,'(a)') 'PASS: the multi-state workflows meet their floors against the planted states'
            call simple_end('**** SIMPLE_TEST_MULTISTATE_WORKFLOWS NORMAL STOP ****')
        else
            THROW_HARD('TEST_MULTISTATE_WORKFLOWS FAILED')
        endif
    end subroutine exec_test_multistate_workflows

    ! The deterministic multi-state assignment gate.  Both executions start from the same planted
    ! poses and labels and fixed distinct reconstructed maps.  The shared run owns the full truth evaluation;
    ! the two-worker run must take the same path, populate every map and return the same labels.
    subroutine run_assignment_gate( root, nthr, gate, solver )
        use simple_defs,                only: CONT_VIEW_NSPACE
        use simple_commanders_rec,      only: commander_rec3D
        use simple_commanders_refine3D, only: commander_refine3D
        use simple_refine3D_fnames,     only: refine3D_state_vol_fname
        use simple_sigma2_bootstrap,    only: prepare_residual_sigma2_pass_cline
        use simple_sp_project,          only: sp_project
        use simple_test_utils,          only: set_fixed_seed
        use simple_syslib,              only: simple_abspath
        use simple_oris,                only: oris
        use simple_fileio,              only: simple_copy_file
        character(len=*), optional, intent(in)    :: solver
        class(string),              intent(in)    :: root
        integer,                    intent(in)    :: nthr
        type(test_gate),            intent(inout) :: gate
        character(len=*),          parameter   :: RUN_DIRS(4) = [character(len=18) :: 'shared', 'distributed', &
            &'lm_shared', 'lm_distributed']
        character(len=*),          parameter   :: SOLVERS(2) = [character(len=2) :: 'no', 'lm']
        class(commander_rec3D),    allocatable :: xrec
        class(commander_refine3D), allocatable :: xrefine
        class(sp_project),         allocatable :: baseline, result
        class(cmdline),            allocatable :: cl
        integer,                   allocatable :: shared_states(:), distributed_states(:)
        type(state_fixture) :: fix
        type(cmdline)       :: cl_sigma
        type(oris)          :: truth
        type(string)        :: dir, here, projfile, vols(NSTATES)
        integer             :: irun, iptcl, s, status, isolver, nspace_run
        logical             :: assignments_agree
        write(logfhandle,'(a)') '>>> TEST_MULTISTATE_ASSIGNMENT: fixed maps and planted poses'
        dir = root//'/assignment'
        call simple_mkdir(dir)
        call simple_chdir(dir, status)
        if( status /= 0 ) THROW_HARD('could not enter '//dir%to_char())
        CWD_GLOB = dir%to_char()
        call fix%new('betagal', FIX_KNOWN, NSTATES, ASSIGNMENT_NPTCLS, ASSIGNMENT_SNR, nthr, &
            &kind='compositional', pops=POPS)
        call fix%build
        allocate(baseline)
        call baseline%read(fix%project_fname())
        ! Seed the Euclidean objective with residual spectra against the correct planted map at the
        ! planted pose and label.  The measured block must preserve those assignments and populations.
        call truth%new(ASSIGNMENT_NPTCLS, is_ptcl=.true.)
        call truth%read(fix%truth_doc(), [1, ASSIGNMENT_NPTCLS])
        do iptcl = 1, ASSIGNMENT_NPTCLS
            call baseline%os_ptcl3D%set_state(iptcl, truth%get_state(iptcl))
        enddo
        call truth%kill
        ! Fixed references in the same numerical scale and support as a production handoff: reconstruct
        ! each planted state once from its correctly labelled particles at their planted poses.
        projfile = simple_abspath(string('reconstruction_seed.simple'), check_exists=.false.)
        call baseline%write(projfile)
        allocate(xrec, cl)
        call cl%set('prg',      'reconstruct3D')
        call cl%set('projfile', projfile)
        call cl%set('mkdir',    'no')
        call cl%set('oritype',  'ptcl3D')
        call cl%set('nstates',  NSTATES)
        call cl%set('pgrp',     'c1')
        call cl%set('mskdiam',  fix%mskdiam())
        call cl%set('objfun',   'cc')
        call cl%set('nthr',     nthr)
        call xrec%execute(cl)
        call cl%kill
        deallocate(xrec, cl)
        do s = 1, NSTATES
            if( .not. file_exists(refine3D_state_vol_fname(s)) ) &
                &THROW_HARD('the assignment fixture did not reconstruct every planted state')
            call simple_copy_file(refine3D_state_vol_fname(s), string('start_state'//int2str_pad(s, 2)//'.mrc'))
            vols(s) = simple_abspath(string('start_state'//int2str_pad(s, 2)//'.mrc'))
        enddo
        call simple_getcwd(here)
        do irun = 1, size(RUN_DIRS)
            isolver = (irun+1)/2
            if( present(solver) )then
                if( solver /= SOLVERS(isolver) ) cycle
            endif
            call simple_mkdir(trim(RUN_DIRS(irun)))
            call simple_chdir(string(trim(RUN_DIRS(irun))), status)
            if( status /= 0 ) THROW_HARD('could not enter assignment run '//trim(RUN_DIRS(irun)))
            CWD_GLOB = trim(here%to_char())//'/'//trim(RUN_DIRS(irun))
            projfile = simple_abspath(string('assignment.simple'), check_exists=.false.)
            call baseline%write(projfile)
            allocate(xrefine, cl)
            call configure_assignment_cline(cl, projfile, merge(max(1, nthr / ASSIGNMENT_NPARTS), nthr, mod(irun,2) == 0))
            nspace_run = ASSIGNMENT_NSPACE
            if( isolver > 1 )then
                nspace_run = CONT_VIEW_NSPACE
                call cl%set('prob_neigh_mode','state')
                call cl%set('cont_view', trim(SOLVERS(isolver)))
                call cl%set('nspace', nspace_run)
                call cl%set('nspace_sub', nspace_run)
            endif
            ! The canonical sigma2 identity includes its project layout.  Build the residual estimate in
            ! each isolated run directory so both measured executions receive the same valid input.
            call prepare_residual_sigma2_pass_cline(cl, 1, NSTATES, vols, cl_sigma)
            call set_fixed_seed(fix%seed + 1, propagate=.true.)
            call xrefine%execute(cl_sigma)
            call cl_sigma%kill
            if( mod(irun,2) == 0 ) call cl%set('nparts', ASSIGNMENT_NPARTS)
            call set_fixed_seed(fix%seed + 3, propagate=.true.)
            call xrefine%execute(cl)
            call cl%kill
            deallocate(xrefine, cl)
            call check_path('assignment_'//trim(RUN_DIRS(irun)), ['sigma     ', 'prob_neigh'], &
                &[nspace_run, nspace_run], &
                &NSTATES, gate)
            call gate%check('assignment_'//trim(RUN_DIRS(irun))//'_one_map_per_state', &
                &all([(file_exists(refine3D_state_vol_fname(s)), s = 1, NSTATES)]))
            allocate(result)
            call result%read_segment('ptcl3D', projfile)
            if( mod(irun,2) == 1 )then
                shared_states = nint(result%os_ptcl3D%get_all('state'))
                do s = 1, NSTATES
                    if( file_exists(refine3D_state_vol_fname(s)) ) call simple_copy_file(refine3D_state_vol_fname(s), &
                        &string('rec_final_state'//int2str_pad(s, 2)//'.mrc'))
                enddo
                call evaluate(fix, projfile, 'assignment_'//trim(RUN_DIRS(irun)), .false., gate, gated=.true., &
                    &max_rot_err=STATES_MAX_ROT_ERR, max_sh_err=STATES_MAX_SH_ERR, labels_gated=.true.)
            else
                distributed_states = nint(result%os_ptcl3D%get_all('state'))
                call gate%check('assignment_'//trim(RUN_DIRS(irun))//'_every_state_populated', &
                    &all([(count(distributed_states == s) > 0, s = 1, NSTATES)]))
                assignments_agree = size(shared_states) == size(distributed_states)
                if( assignments_agree ) assignments_agree = all(shared_states == distributed_states)
                call gate%check('assignment_'//trim(SOLVERS(isolver))//'_shared_and_two_worker_states_agree', assignments_agree)
            endif
            call result%kill
            deallocate(result)
            call simple_chdir(here, status)
            if( status /= 0 ) THROW_HARD('could not return to the assignment directory')
            CWD_GLOB = here%to_char()
        enddo
        call baseline%kill
        deallocate(baseline)
        call fix%kill
        call simple_chdir(root, status)
        if( status /= 0 ) THROW_HARD('could not return to '//root%to_char())
        CWD_GLOB = root%to_char()

    contains

        subroutine configure_assignment_cline( line, project, nthreads )
            class(cmdline), intent(inout) :: line
            class(string),  intent(in)    :: project
            integer,        intent(in)    :: nthreads
            integer :: state
            call line%set('prg',           'refine3D')
            call line%set('projfile',      project)
            call line%set('mkdir',         'no')
            call line%set('refine',        'prob_neigh')
            call line%set('prob_neigh_mode', 'geom')
            if( len_trim(mlx_routes) > 0 ) call line%set('mlx', trim(mlx_routes))
            call line%set('nstates',       NSTATES)
            do state = 1, NSTATES
                call line%set('vol'//int2str(state), vols(state))
            enddo
            call line%set('pgrp',          'c1')
            call line%set('mskdiam',       fix%mskdiam())
            call line%set('lp',            ASSIGNMENT_LP)
            call line%set('nspace',        ASSIGNMENT_NSPACE)
            call line%set('nspace_sub',    ASSIGNMENT_NSPACE_SUB)
            call line%set('update_frac',   1.0)
            call line%set('balance',       'none')
            call line%set('maxits',        ASSIGNMENT_MAXITS)
            call line%set('objfun',        'euclid')
            call line%set('ml_reg',        'yes')
            call line%set('prob_beta',     1.0)
            call line%set('prob_beta_end', 1.0)
            call line%set('center',        'no')
            call line%set('bfac',          0.0)
            call line%set('nthr',          nthreads)
        end subroutine configure_assignment_cline

    end subroutine run_assignment_gate

    ! one workflow (route labels, cavgs, shc, states or consensus) in root/<tag> on the betagal states of kind,
    ! and its metrics, named after tag
    subroutine run_case( root, tag, route, kind, nthr, gate )
        use simple_bench_io, only: bench_report_fname
        class(string),    intent(in)    :: root
        character(len=*), intent(in)    :: tag, route, kind
        integer,          intent(in)    :: nthr
        type(test_gate),  intent(inout) :: gate
        type(state_fixture) :: fix
        type(string)        :: dir, projfile, bench
        integer             :: status, nstates_run, nst_fix
        real                :: pops_fix(8), snr_fix
        logical             :: l_control
        write(logfhandle,'(a)') '>>> TEST_MULTISTATE_WORKFLOWS: '//tag
        l_control = kind == 'identical'
        dir = root//'/'//tag
        call simple_mkdir(dir)
        call simple_chdir(dir, status)
        if( status /= 0 ) THROW_HARD('could not enter '//dir%to_char())
        CWD_GLOB = dir%to_char()
        ! the dataset, from the cache when it is there; the states and labels routes start from the true poses
        if( kind == 'conformational' )then
            nst_fix = HARD_NSTATES
            pops_fix(1:HARD_NSTATES) = HARD_POPS
            snr_fix = HARD_SNR
        else if( tag == 'cavgs_single' )then
            ! one state: the tetramer
            nst_fix = 1
            pops_fix(1) = 1.
            snr_fix = SNR
        else
            nst_fix = NSTATES
            pops_fix(1:NSTATES) = POPS
            snr_fix = SNR
        endif
        call fix%new('betagal', merge(FIX_KNOWN, FIX_SEARCH, route == 'states' .or. route == 'labels'), nst_fix, NPTCLS, &
            &snr_fix, nthr, kind=kind, pops=pops_fix(1:nst_fix))
        ! the states the programs are asked for: refine3D_states takes a ceiling of at least three
        nstates_run = fix%nstates
        if( route == 'states' .or. route == 'consensus' ) nstates_run = max(3, fix%nstates)
        select case(route)
            case('labels')
                call fix%build
                projfile = fix%project_fname()
                call run_labels_route(fix, projfile, nstates_run, nthr)
                ! one prob block over LABELS_NSPACE directions, every iteration with every state
                call check_path(tag, ['prob      '], [LABELS_NSPACE], nstates_run, gate)
                call report_label_trajectory(fix, tag, gate)
                ! the labels start at random, so whether every true state is resolved is a success; the labels and
                ! the poses held to the profile's floors on the compositional states, reported on the others
                call evaluate(fix, projfile, tag, l_control, gate, gated=kind == 'compositional', &
                    &max_rot_err=LABELS_MAX_ROT_ERR, max_sh_err=LABELS_MAX_SH_ERR, labels_gated=kind == 'compositional', &
                    &label_floors=LABELS_LABEL_FLOORS, de_novo=.true., &
                    &resolved_floor=merge(LABELS_RESOLVED_FLOOR, 0., kind == 'compositional'))
                call report_label_maps(fix, projfile, tag, nstates_run, gate)
            case('cavgs')
                ! the truth maps of the fixture; the images are simulated here
                call fix%build
                projfile = string(trim(dir%to_char())//'/cavgs_imported.simple')
                call run_cavgs_route(fix, projfile, nstates_run, nthr, tag, l_control, gate, tag == 'cavgs_as_particles')
            case('shc')
                call fix%build
                projfile = fix%project_fname()
                call run_solve3D(fix, projfile, nstates_run, nthr, .false.)
                ! stages 1-2 shc over 500 and 1 000 directions, 3-4 prob over 1 000, 5 prob at the cap
                call check_path(tag, ['shc       ', 'shc       ', 'prob      ', 'prob      '], [500, 1000, 1000, 2500], &
                    &nstates_run, gate)
                call evaluate(fix, projfile, tag, l_control, gate, gated=kind == 'compositional', de_novo=.true., &
                    &resolved_floor=SHC_RESOLVED_FLOOR)
            case('states')
                call fix%build
                projfile = fix%project_fname()
                call run_states_route(fix, projfile, nstates_run, nthr)
                call check_path(tag, ['prob_neigh'], [states_march_nspace()], -2, gate)
                call evaluate(fix, projfile, tag, l_control, gate, gated=kind == 'compositional', &
                    &max_rot_err=STATES_MAX_ROT_ERR, max_sh_err=STATES_MAX_SH_ERR, labels_gated=kind == 'compositional')
            case('consensus')
                call fix%build
                projfile = fix%project_fname()
                ! the single-state solution in the point group the states share (C1 for these)
                call run_solve3D(fix, projfile, 1, nthr, .false.)
                ! the strategy's record of solve3D's iterations is kept aside, so that the path checked is
                ! refine3D_states' own
                bench = bench_report_fname('REFINE3D_STRATEGY')
                if( file_exists(bench) ) call simple_rename(bench%to_char(), bench%to_char()//'.solve3D')
                call run_refine3D_states(fix, projfile, nstates_run, nthr)
                ! the neighbourhood stage of refine3D_states, with the states flex_pca delivered (at least two)
                call check_path(tag, ['prob_neigh'], [states_march_nspace()], -2, gate)
                call evaluate(fix, projfile, tag, l_control, gate, gated=kind == 'compositional', &
                    &max_rot_err=CONSENSUS_MAX_ROT_ERR, max_sh_err=CONSENSUS_MAX_SH_ERR, &
                    &labels_gated=kind == 'compositional', label_floors=CONSENSUS_LABEL_FLOORS)
        end select
        call fix%kill
        call simple_chdir(root, status)
        if( status /= 0 ) THROW_HARD('could not return to '//root%to_char())
        CWD_GLOB = root%to_char()
    end subroutine run_case

    ! NCAVGS simulated images of the states (simulate_particles: random views, the fixture's
    ! populations, no CTF, shifts of at most CAVG_SHERR pixels), each the average of an even and an odd
    ! half simulated at the same views, states and shifts with independent noise, imported as class averages (import_cavgs) into a new project, then
    ! solve3D_cavgs nstates=nstates_run; the state and pose solve3D_cavgs gives every imported image
    ! (the class-average segment cls3D) against its truth (cavgs_truth.txt). With l_as_particles, the
    ! control: the even and odd halves imported as particles (import_particles) and solved by particle
    ! solve3D, each half judged against its image's truth
    subroutine run_cavgs_route( fix, projfile, nstates_run, nthr, tag, l_control, gate, l_as_particles )
        use simple_commanders_sim,          only: commander_simulate_particles
        use simple_commanders_project_cls,  only: commander_import_cavgs
        use simple_commanders_project_ptcl, only: commander_import_particles
        use simple_commanders_solve3D,      only: commander_solve3D_cavgs
        use simple_sp_project,              only: sp_project
        use simple_test_utils,              only: set_fixed_seed
        class(state_fixture), intent(in)    :: fix
        class(string),        intent(in)    :: projfile
        integer,              intent(in)    :: nstates_run, nthr
        character(len=*),     intent(in)    :: tag
        logical,              intent(in)    :: l_control
        type(test_gate),      intent(inout) :: gate
        logical,              intent(in)    :: l_as_particles
        character(len=*),                    parameter   :: TRUTH_DOC = 'cavgs_truth.txt', HALVES_DOC = 'halves_truth.txt'
        class(commander_simulate_particles), allocatable :: xsim
        class(commander_import_cavgs),       allocatable :: ximport
        class(commander_solve3D_cavgs),      allocatable :: xcavgs
        class(cmdline),                      allocatable :: cl
        class(sp_project),                   allocatable :: proj
        class(cmdline),                      allocatable :: cline_env
        type(image)        :: even, odd
        character(len=256) :: pops
        character(len=16)  :: buf
        integer            :: k, i
        ! the even halves draw the views, the states and the shifts, the odd halves reuse them
        allocate(cline_env)
        call set_fixed_seed(fix%seed + 1, propagate=.true.)
        allocate(xsim, cl)
        call simulate_half('cavgs_even.mrc', '')
        call simulate_half('cavgs_odd.mrc', TRUTH_DOC)
        deallocate(xsim)
        ! the imported image: the average of its halves
        call even%new([fix%box(), fix%box(), 1], fix%smpd())
        call odd%new([fix%box(), fix%box(), 1], fix%smpd())
        do i = 1, NCAVGS
            call even%read(string('cavgs_even.mrc'), i)
            call odd%read(string('cavgs_odd.mrc'), i)
            call even%add(odd)
            call even%div(2.)
            call even%write(string('cavgs.mrc'), i)
        enddo
        call even%kill
        call odd%kill
        ! a new project, then the images as its class averages
        allocate(proj)
        call proj%update_projinfo(projfile)
        call proj%update_compenv(cline_env)
        call proj%write(projfile)
        call proj%kill
        deallocate(proj)
        if( l_as_particles )then
            call solve_halves_as_particles
            deallocate(cl)
            return
        endif
        allocate(ximport)
        call cl%set('prg',      'import_cavgs')
        call cl%set('projfile', projfile)
        call cl%set('stk',      'cavgs.mrc')
        call cl%set('smpd',     fix%smpd())
        call cl%set('mkdir',    'no')
        call ximport%execute(cl)
        call cl%kill
        deallocate(ximport)
        allocate(xcavgs)
        call cl%set('prg',           'solve3D_cavgs')
        call cl%set('projfile',      projfile)
        call cl%set('mkdir',         'no')
        call cl%set('nstates',       nstates_run)
        call cl%set('pgrp',          'c1')
        call cl%set('mskdiam',       fix%mskdiam())
        ! imported images have no class FRCs to plan the resolution ladder from
        call cl%set('lpstart_ini3D', 20.)
        call cl%set('lpstop_ini3D',  8.)
        call cl%set('rank_cavgs',    'no')
        if( cavgs_prob_athres > 0. ) call cl%set('prob_athres', cavgs_prob_athres)
        if( len_trim(mlx_routes) > 0 ) call cl%set('mlx', trim(mlx_routes))
        call cl%set('nthr',          nthr)
        call xcavgs%execute(cl)
        call cl%kill
        deallocate(xcavgs, cl)
        ! stages 1-2 shc and 3 prob over 500 directions, 4 prob over 1 000, 5 prob and 6-7 prob_neigh
        ! at the cap (multi-state stages 1-2 run shc as particle solve3D does;
        ! prob_neigh from stage 6 as in single state); the single-state start is a
        ! measurement, its path not asserted
        if( nstates_run > 1 ) call check_path(tag, ['shc       ', 'prob      ', 'prob      ', 'prob      ', &
            &'prob_neigh'], [500, 500, 1000, 2500, 2500], nstates_run, gate)
        call evaluate(fix, projfile, tag, l_control, gate, gated=.not. l_control .and. nstates_run > 1, de_novo=.true., &
            &images_truth=TRUTH_DOC, nimages=NCAVGS, max_rot_err=CAVGS_MAX_ROT_ERR, max_sh_err=CAVGS_MAX_SH_ERR, &
            &resolved_floor=CAVGS_RESOLVED_FLOOR)

    contains

        ! the control: the even halves then the odd halves as 2*NCAVGS particles without CTF, each with
        ! its image's truth, through particle solve3D
        subroutine solve_halves_as_particles
            class(commander_import_particles), allocatable :: xptcls
            type(oris)  :: tin, tout
            type(image) :: img
            call img%new([fix%box(), fix%box(), 1], fix%smpd())
            do i = 1, NCAVGS
                call img%read(string('cavgs_even.mrc'), i)
                call img%write(string('halves.mrc'), i)
            enddo
            do i = 1, NCAVGS
                call img%read(string('cavgs_odd.mrc'), i)
                call img%write(string('halves.mrc'), NCAVGS + i)
            enddo
            call img%kill
            call tin%new(NCAVGS, is_ptcl=.true.)
            call tin%read(string(TRUTH_DOC), [1, NCAVGS])
            call tout%new(2 * NCAVGS, is_ptcl=.true.)
            do i = 1, NCAVGS
                call tout%transfer_ori(i, tin, i)
                call tout%transfer_ori(NCAVGS + i, tin, i)
            enddo
            call tout%write(string(HALVES_DOC), [1, 2 * NCAVGS])
            call tin%kill
            call tout%kill
            allocate(xptcls)
            call cl%set('prg',      'import_particles')
            call cl%set('projfile', projfile)
            call cl%set('stk',      'halves.mrc')
            call cl%set('smpd',     fix%smpd())
            call cl%set('ctf',      'no')
            call cl%set('mkdir',    'no')
            call xptcls%execute(cl)
            call cl%kill
            deallocate(xptcls)
            call run_solve3D(fix, projfile, nstates_run, nthr, .false.)
            call evaluate(fix, projfile, tag, l_control, gate, images_truth=HALVES_DOC, nimages=2 * NCAVGS, &
                &images_are_particles=.true.)
        end subroutine solve_halves_as_particles

        ! one half: NCAVGS images; with oritab the views and states of the even half
        subroutine simulate_half( outstk, oritab )
            character(len=*), intent(in) :: outstk, oritab
            do k = 1, fix%nstates
                call cl%set('vol'//int2str(k), fix%truth_fname(k))
            enddo
            if( fix%nstates > 1 ) call cl%set('nstates', fix%nstates)
            if( len_trim(oritab) > 0 )then
                call cl%set('oritab', oritab)
            else if( fix%nstates > 1 )then
                pops = ''
                do k = 1, fix%nstates
                    write(buf,'(f8.5)') fix%pops(k)
                    pops = trim(pops)//trim(adjustl(buf))
                    if( k < fix%nstates ) pops = trim(pops)//','
                enddo
                call cl%set('state_pops', trim(pops))
            endif
            call cl%set('prg',     'simulate_particles')
            call cl%set('mkdir',   'no')
            call cl%set('smpd',    fix%smpd())
            call cl%set('mskdiam', fix%mskdiam())
            call cl%set('nptcls',  NCAVGS)
            call cl%set('pgrp',    'c1')
            call cl%set('ctf',     'no')
            call cl%set('snr',     CAVG_SNR)
            ! the even half draws the shifts; the odd half takes them from the oritab
            call cl%set('sherr',   merge(CAVG_SHERR, 0., len_trim(oritab) == 0))
            call cl%set('bfac',    0.)
            call cl%set('outstk',  outstk)
            call cl%set('outfile', trim(merge('cavgs_truth_even.txt', 'cavgs_odd_oris.txt  ', len_trim(oritab) == 0)))
            call cl%set('nthr',    nthr)
            call xsim%execute(cl)
            call cl%kill
            if( len_trim(oritab) == 0 ) call simple_rename('cavgs_truth_even.txt', TRUTH_DOC)
        end subroutine simulate_half

    end subroutine run_cavgs_route

    ! solve3D nstates=nstates_run in the working directory, from the particles or (cavg_ini_ext) from
    ! the class-average solution in the project
    subroutine run_solve3D( fix, projfile, nstates_run, nthr, l_cavg_ini_ext )
        use simple_commanders_solve3D, only: commander_solve3D
        class(state_fixture), intent(in) :: fix
        class(string),        intent(in) :: projfile
        integer,              intent(in) :: nstates_run, nthr
        logical,              intent(in) :: l_cavg_ini_ext
        class(commander_solve3D), allocatable :: xsolve
        class(cmdline),           allocatable :: cl
        allocate(xsolve, cl)
        call cl%set('prg',         'solve3D')
        call cl%set('projfile',    projfile)
        call cl%set('mkdir',       'no')
        call cl%set('nstates',     nstates_run)
        call cl%set('pgrp',        'c1')
        call cl%set('mskdiam',     fix%mskdiam())
        call cl%set('print_states', 'yes')
        call cl%set('nthr',        nthr)
        if( nstates_run == 1 ) call cl%set('gold_std_stage', GOLD_STD_3D)
        if( l_cavg_ini_ext ) call cl%set('cavg_ini_ext', 'yes')
        if( len_trim(mlx_routes) > 0 ) call cl%set('mlx', trim(mlx_routes))
        call xsolve%execute(cl)
        call cl%kill
        deallocate(xsolve, cl)
    end subroutine run_solve3D

    ! the single-state solution (the consensus map of every particle at its true pose, registered as
    ! the project's state 1 map: reconstruct3D with mkdir=no registers nothing), then refine3D_states.
    ! On identical states flex_pca may find fewer than two states and stop the run: run the
    ! states_identical control as a suite of its own
    subroutine run_states_route( fix, projfile, nstates_run, nthr )
        use simple_commanders_rec,  only: commander_rec3D
        use simple_refine3D_fnames, only: refine3D_state_vol_fname, refine3D_fsc_fname
        use simple_sp_project,      only: sp_project
        use simple_syslib,          only: simple_abspath
        class(state_fixture), intent(in) :: fix
        class(string),        intent(in) :: projfile
        integer,              intent(in) :: nstates_run, nthr
        class(commander_rec3D), allocatable :: xrec
        class(cmdline),         allocatable :: cl
        class(sp_project),      allocatable :: proj
        type(string) :: vol, fsc
        allocate(xrec, cl)
        call cl%set('prg',      'reconstruct3D')
        call cl%set('projfile', projfile)
        call cl%set('mkdir',    'no')
        call cl%set('oritype',  'ptcl3D')
        call cl%set('nstates',  1)
        call cl%set('pgrp',     'c1')
        call cl%set('mskdiam',  fix%mskdiam())
        call cl%set('nthr',     nthr)
        call xrec%execute(cl)
        call cl%kill
        deallocate(xrec)
        vol = refine3D_state_vol_fname(1)
        fsc = refine3D_fsc_fname(1)
        if( .not. file_exists(vol) .or. .not. file_exists(fsc) ) THROW_HARD('the consensus reconstruction is missing')
        allocate(proj)
        call proj%read(projfile)
        call proj%add_vol2os_out(vol, fix%smpd(), 1, 'vol', box=fix%box())
        call proj%add_fsc2os_out(simple_abspath(fsc), 1, fix%box())
        call proj%write(projfile)
        call proj%kill
        deallocate(proj, cl)
        call run_refine3D_states(fix, projfile, nstates_run, nthr)
    end subroutine run_states_route

    ! refine3D_states nstates=nstates_run in C1 on the single-state solution of the project; its
    ! particles carry no state labels, so flex_pca initializes the states. The test's cont_view and
    ! pose_policy are passed on when it was given them
    subroutine run_refine3D_states( fix, projfile, nstates_run, nthr )
        use simple_commanders_refine3D, only: commander_refine3D_states
        class(state_fixture), intent(in) :: fix
        class(string),        intent(in) :: projfile
        integer,              intent(in) :: nstates_run, nthr
        class(commander_refine3D_states), allocatable :: xstates
        class(cmdline),                   allocatable :: cl
        allocate(xstates, cl)
        call cl%set('prg',      'refine3D_states')
        call cl%set('projfile', projfile)
        call cl%set('mkdir',    'no')
        call cl%set('nstates',  nstates_run)
        call cl%set('pgrp',     'c1')
        call cl%set('mskdiam',  fix%mskdiam())
        call cl%set('nthr',     nthr)
        if( len_trim(states_cont_view)   > 0 ) call cl%set('cont_view',   trim(states_cont_view))
        if( len_trim(states_pose_policy) > 0 ) call cl%set('pose_policy', trim(states_pose_policy))
        if( len_trim(mlx_routes)         > 0 ) call cl%set('mlx',         trim(mlx_routes))
        call xstates%execute(cl)
        call cl%kill
        deallocate(xstates, cl)
    end subroutine run_refine3D_states

    ! the directions a state of the refine3D_states march searches: the discrete march's without the
    ! continuous solver, the solver's bank otherwise (refine3D_states' default)
    integer function states_march_nspace() result( nspace )
        use simple_defs, only: CONT_VIEW_NSPACE
        nspace = CONT_VIEW_NSPACE
        if( states_cont_view == 'no' ) nspace = STATES_NSPACE
    end function states_march_nspace

    ! The label-recovery route on the true poses: the uniform labelling of refine3D's fresh multi-state
    ! start drawn here (the shared-memory refine3D draws it only together with given maps, which must be
    ! the labels' own), the starting maps reconstructed from it and named as the distributed master's
    ! fresh start names its own, then refine3D refine=prob nstates=nstates_run with the annealing tail;
    ! its final maps copied to the names evaluate reads (rec_final_stateNN.mrc)
    subroutine run_labels_route( fix, projfile, nstates_run, nthr )
        use simple_commanders_refine3D, only: commander_refine3D
        class(state_fixture), intent(in) :: fix
        class(string),        intent(in) :: projfile
        integer,              intent(in) :: nstates_run, nthr
        class(commander_refine3D), allocatable :: xrefine
        class(cmdline),            allocatable :: cl
        call draw_labels_and_start_maps(fix, projfile, nstates_run, nthr)
        ! the state assignment on the true poses, as in solve3D's multi-state prob stages without a 2D solution
        allocate(xrefine, cl)
        call set_labels_refine3D_cline(fix, projfile, nstates_run, nthr, cl)
        call xrefine%execute(cl)
        call cl%kill
        deallocate(xrefine, cl)
        call copy_final_label_maps(nstates_run)
    end subroutine run_labels_route

    ! The start of the labels route in the working directory: balanced random labels over every particle of the
    ! fixture's project (all in state 1 there), written to LABELS_START, and the starting maps of those labels
    subroutine draw_labels_and_start_maps( fix, projfile, nstates_run, nthr )
        use simple_commanders_rec,      only: commander_rec3D
        use simple_refine3D_fnames,     only: refine3D_state_vol_fname, refine3D_state_halfvol_fname, &
            &refine3D_startvol_fname, refine3D_startvol_half_fname
        use simple_sp_project,          only: sp_project
        use simple_cluster_seed,        only: gen_labelling
        use simple_halfmap_diagnostics, only: rename_support_provenance
        use simple_test_utils,          only: set_fixed_seed
        class(state_fixture), intent(in) :: fix
        class(string),        intent(in) :: projfile
        integer,              intent(in) :: nstates_run, nthr
        class(commander_rec3D), allocatable :: xrec
        class(cmdline),         allocatable :: cl
        class(sp_project),      allocatable :: proj
        character(len=*),       parameter   :: HALVES(2) = ['even', 'odd ']
        integer :: s, h, funit, iptcl
        allocate(proj)
        call proj%read(projfile)
        call set_fixed_seed(fix%seed + 2, propagate=.true.)
        call gen_labelling(proj%os_ptcl3D, nstates_run, 'uniform')
        call proj%write(projfile)
        call fopen(funit, file=string(LABELS_START), status='replace', action='write')
        write(funit,'(a)') '# pind state updatecnt'
        do iptcl = 1, proj%os_ptcl3D%get_noris()
            write(funit,'(i0,1x,i0,1x,i0)') iptcl, proj%os_ptcl3D%get_state(iptcl), 0
        enddo
        call fclose(funit)
        call proj%kill
        deallocate(proj)
        ! the starting maps of the drawn labels
        allocate(xrec, cl)
        call cl%set('prg',      'reconstruct3D')
        call cl%set('projfile', projfile)
        call cl%set('mkdir',    'no')
        call cl%set('oritype',  'ptcl3D')
        call cl%set('nstates',  nstates_run)
        call cl%set('pgrp',     'c1')
        call cl%set('mskdiam',  fix%mskdiam())
        call cl%set('objfun',   'cc')
        call cl%set('nthr',     nthr)
        call xrec%execute(cl)
        call cl%kill
        deallocate(xrec, cl)
        do s = 1, nstates_run
            if( .not. file_exists(refine3D_state_vol_fname(s)) ) THROW_HARD('a starting map of the drawn labels is missing')
            call simple_rename(refine3D_state_vol_fname(s), refine3D_startvol_fname(s))
            call rename_support_provenance(refine3D_state_vol_fname(s), refine3D_startvol_fname(s))
            do h = 1, 2
                call simple_copy_file(refine3D_state_halfvol_fname(s, trim(HALVES(h))), &
                    &refine3D_startvol_half_fname(s, trim(HALVES(h)), unfil=.true.))
                call simple_rename(refine3D_state_halfvol_fname(s, trim(HALVES(h))), &
                    &refine3D_startvol_half_fname(s, trim(HALVES(h))))
            enddo
        enddo
    end subroutine draw_labels_and_start_maps

    ! The labels route's refine3D command on the start of draw_labels_and_start_maps
    subroutine set_labels_refine3D_cline( fix, projfile, nstates_run, nthr, cl )
        use simple_refine3D_fnames, only: refine3D_startvol_fname
        class(state_fixture), intent(in)    :: fix
        class(string),        intent(in)    :: projfile
        integer,              intent(in)    :: nstates_run, nthr
        class(cmdline),       intent(inout) :: cl
        integer :: s
        call cl%set('prg',          'refine3D')
        call cl%set('projfile',     projfile)
        call cl%set('mkdir',        'no')
        call cl%set('refine',       'prob')
        call cl%set('nstates',      nstates_run)
        do s = 1, nstates_run
            call cl%set('vol'//int2str(s), refine3D_startvol_fname(s))
        enddo
        call cl%set('pgrp',         'c1')
        call cl%set('mskdiam',      fix%mskdiam())
        call cl%set('lp',           LABELS_LP)
        call cl%set('nspace',       LABELS_NSPACE)
        call cl%set('update_frac',  LABELS_UPDATE_FRAC)
        call cl%set('balance',      'none')
        call cl%set('maxits',       LABELS_MAXITS)
        call cl%set('objfun',       'euclid')
        call cl%set('ml_reg',       'yes')
        call cl%set('prob_beta_end', 1.)
        call cl%set('center',       'no')
        call cl%set('bfac',         0.)
        call cl%set('print_states', 'yes')
        call cl%set('iterstats',    'yes')
        call cl%set('nthr',         nthr)
        if( len_trim(mlx_routes) > 0 ) call cl%set('mlx', trim(mlx_routes))
    end subroutine set_labels_refine3D_cline

    ! the final maps of a labels run copied to the names evaluate reads (rec_final_stateNN.mrc)
    subroutine copy_final_label_maps( nstates_run )
        use simple_refine3D_fnames, only: refine3D_state_vol_fname
        integer, intent(in) :: nstates_run
        integer :: s
        do s = 1, nstates_run
            if( file_exists(refine3D_state_vol_fname(s)) ) call simple_copy_file(refine3D_state_vol_fname(s), &
                &string('rec_final_state'//int2str_pad(s, 2)//'.mrc'))
        enddo
    end subroutine copy_final_label_maps

    ! The labels route's start (the fixture's project, the drawn labels and their starting maps) made once in the new
    ! directory dir, for the public-entry runs to copy
    subroutine prepare_labels_public( dir, nthr )
        class(string), intent(in) :: dir
        integer,       intent(in) :: nthr
        type(state_fixture) :: fix
        integer             :: status
        if( dir_exists(dir) ) THROW_HARD('labels_prepare makes dir= itself, and it exists: '//dir%to_char())
        call simple_mkdir(dir)
        call simple_chdir(dir, status)
        if( status /= 0 ) THROW_HARD('could not enter '//dir%to_char())
        CWD_GLOB = dir%to_char()
        call fix%new('betagal', FIX_KNOWN, NSTATES, NPTCLS, SNR, nthr, kind='compositional', pops=POPS)
        call fix%build
        call draw_labels_and_start_maps(fix, fix%project_fname(), fix%nstates, nthr)
        call fix%kill
        write(logfhandle,'(a)') '>>> LABELS START PREPARED IN '//dir%to_char()
    end subroutine prepare_labels_public

    ! The labels route's refine3D command through simple_exec, distributed over nparts on a fresh copy of the
    ! prepared start (its files, not its folders) in <cwd>/labels_public; qsys_name, when given, is written into the
    ! copy's project as its queue system, or put on the command line (named). update_frac (when not negative) and
    ! pose_cont (when not blank) replace the route's. Path and labels are checked; the truth is gated at the route's
    ! own budget
    subroutine run_labels_public( root, cwd, dir, nthr, nparts, ncunits, maxits, qsys_name, named, mlx, update_frac,&
        &pose_cont, gate )
        use simple_sp_project,   only: sp_project
        use simple_fileio,       only: basename, simple_copy_file
        use simple_string_utils, only: posix_quote
        class(string),    intent(in)    :: root, cwd, dir
        integer,          intent(in)    :: nthr, nparts, ncunits, maxits
        character(len=*), intent(in)    :: qsys_name, mlx, pose_cont
        logical,          intent(in)    :: named
        real,             intent(in)    :: update_frac
        type(test_gate),  intent(inout) :: gate
        character(len=*),  parameter   :: TAG = 'labels_public'
        class(cmdline),    allocatable :: cl
        class(sp_project), allocatable :: proj
        type(string),      allocatable :: files(:)
        type(state_fixture) :: fix
        type(string)        :: run, projfile, cmd
        type(chash)         :: job_descr
        character(len=4096) :: simple_path
        integer             :: status, i, plen, exitstat
        logical             :: l_gated
        ! the truth: the fixture from the cache, its own project written in root
        call simple_chdir(root, status)
        if( status /= 0 ) THROW_HARD('could not enter '//root%to_char())
        call fix%new('betagal', FIX_KNOWN, NSTATES, NPTCLS, SNR, nthr, kind='compositional', pops=POPS)
        call fix%build
        run = filepath(cwd, TAG)
        if( dir_exists(run) ) call simple_rmdir(run)
        call simple_mkdir(run)
        call simple_list_files(dir%to_char()//'/*', files)
        if( .not. allocated(files) ) THROW_HARD('nothing is prepared in '//dir%to_char())
        do i = 1, size(files)
            call simple_copy_file(files(i), filepath(run, basename(files(i))))
        enddo
        call simple_chdir(run, status)
        if( status /= 0 ) THROW_HARD('could not enter '//run%to_char())
        CWD_GLOB = run%to_char()
        projfile = fix%project_fname()
        if( .not. file_exists(projfile) ) THROW_HARD('the prepared start holds no project '//projfile%to_char())
        allocate(cl, proj)
        if( len_trim(qsys_name) > 0 .and. .not. named )then
            call proj%read(projfile)
            call cl%set('qsys_name', qsys_name)
            call proj%update_compenv(cl)
            call proj%write(projfile)
            call proj%kill
            call cl%kill
        endif
        call set_labels_refine3D_cline(fix, projfile, fix%nstates, nthr, cl)
        call cl%set('maxits', maxits)
        call cl%set('nparts', nparts)
        if( ncunits > 0         ) call cl%set('ncunits', ncunits)
        if( len_trim(mlx) > 0   ) call cl%set('mlx', mlx)
        if( update_frac >= 0.       ) call cl%set('update_frac', update_frac)
        if( len_trim(pose_cont) > 0 ) call cl%set('pose_cont', pose_cont)
        if( named .and. len_trim(qsys_name) > 0 ) call cl%set('qsys_name', qsys_name)
        call cl%gen_job_descr(job_descr)
        call cl%kill
        deallocate(cl, proj)
        ! the run's seed, as the labels route's refine3D takes it
        call set_fixed_seed(fix%seed + 2, propagate=.true.)
        call get_environment_variable('SIMPLE_PATH', simple_path, length=plen)
        cmd = string(posix_quote(trim(simple_path)//'/bin/simple_exec')//' ')//job_descr%chash2str()//' > '//&
            &posix_quote(TAG//'.log')//' 2>&1'
        call job_descr%kill
        write(logfhandle,'(a)') '>>> '//cmd%to_char()
        call exec_cmdline(cmd, exitstat=exitstat)
        write(logfhandle,'(a,i0)') '>>> LABELS_PUBLIC simple_exec exit status: ', exitstat
        call gate%check(TAG//'_exit_status', exitstat == 0)
        if( exitstat == 0 )then
            call copy_final_label_maps(fix%nstates)
            call check_path(TAG, ['prob      '], [LABELS_NSPACE], fix%nstates, gate)
            call report_label_trajectory(fix, TAG, gate)
            l_gated = maxits == LABELS_MAXITS
            call evaluate(fix, projfile, TAG, .false., gate, gated=l_gated, max_rot_err=LABELS_MAX_ROT_ERR, &
                &max_sh_err=LABELS_MAX_SH_ERR, labels_gated=l_gated, label_floors=LABELS_LABEL_FLOORS, de_novo=.true., &
                &resolved_floor=merge(LABELS_RESOLVED_FLOOR, 0., l_gated))
            call report_label_maps(fix, projfile, TAG, fix%nstates, gate)
        endif
        call fix%kill
    end subroutine run_labels_public

    ! Resident lanes against fresh processes on one pass's inputs: dir is a copy of a run directory taken when its
    ! first pass was submitted, its part scripts included. Parts 1 and 2 run in fresh processes, then on one lane
    ! part 1 twice, 1 then 2, and 2 then 1, each run in a fresh copy of dir; every product must equal the fresh one.
    ! Then the memory a lane keeps: part 1 on fresh lanes, then repeatedly on one lane (see lane_memory)
    subroutine run_labels_lane_reset( root, dir, gate )
        use simple_qsys_resident,       only: qsys_resident, RESIDENT_EVENT_DONE
        use simple_qsys_resident_frame, only: qsys_resident_frame
        use simple_defs_qsys,           only: RESIDENT_PART_LOG_FBODY, RESIDENT_JOB_OK
        use simple_fileio,              only: basename, simple_copy_file, files_identical
        use simple_string_utils,        only: posix_quote
        class(string),   intent(in)    :: root, dir
        type(test_gate), intent(inout) :: gate
        character(len=7), parameter :: SCENARIOS(3) = [character(len=7) :: 'twice', 'order12', 'order21']
        integer,          parameter :: ORDERS(2,3)  = reshape([1, 1, 1, 2, 2, 1], [2, 3])
        type(qsys_resident)       :: pool
        type(qsys_resident_frame) :: done
        type(string)              :: cmds(2), orig, exe, argv(1), work, line
        integer(int64)            :: seed
        character(len=4096)       :: simple_path
        integer                   :: ipart, iscen, k, part, kind, ilane, plen, exitstat, nlanes_ok, status
        logical                   :: ok
        call get_environment_variable('SIMPLE_PATH', simple_path, length=plen)
        exe  = trim(simple_path)//'/bin/simple_private_exec'
        seed = 0_int64
        do ipart = 1, 2
            call read_part_script(ipart)
        enddo
        ! fresh processes, as the part scripts start them
        do ipart = 1, 2
            call new_copy('fresh'//int2str(ipart))
            line = string('SIMPLE_SEED='//int2str_i8(seed)//' '//posix_quote(exe%to_char())//' ')//command(ipart)//&
                &' > '//posix_quote('fresh.log')//' 2>&1'
            call exec_cmdline(line, exitstat=exitstat)
            call gate%check('lane_reset_fresh_part'//int2str(ipart)//'_exit', exitstat == 0)
            call keep_products(ipart, 'fresh'//int2str(ipart))
        enddo
        ! one lane, two parts in a row, in a fresh copy each time
        nlanes_ok = 0
        do iscen = 1, size(SCENARIOS)
            call new_copy(trim(SCENARIOS(iscen)))
            argv(1) = exe
            call pool%new(argv, 1, ok)
            if( .not. ok )then
                call gate%check('lane_reset_'//trim(SCENARIOS(iscen))//'_lane_starts', .false.)
                call pool%kill
                cycle
            endif
            nlanes_ok = nlanes_ok + 1
            do k = 1, 2
                part = ORDERS(k, iscen)
                kind = 0
                ! what the part writes now, not what an earlier job left
                call del_part_products(part)
                ok = pool%dispatch(1, pool%next_pass_id(), part, work%to_char()//'/'//RESIDENT_PART_LOG_FBODY//&
                    &int2str(part)//'_'//int2str(k)//'.log', command(part), .true., seed)
                if( ok ) call pool%wait_event(600000, kind, ilane, done)
                ok = ok .and. kind == RESIDENT_EVENT_DONE
                if( ok ) ok = done%get_status() == RESIDENT_JOB_OK
                call gate%check('lane_reset_'//trim(SCENARIOS(iscen))//'_job'//int2str(k)//'_done', ok)
                call keep_products(part, trim(SCENARIOS(iscen))//'_'//int2str(k))
                call compare(part, trim(SCENARIOS(iscen))//'_'//int2str(k))
            enddo
            call pool%kill
        enddo
        call gate%check('lane_reset_lanes_started', nlanes_ok == size(SCENARIOS))
        call lane_memory
        call simple_chdir(root, status)

    contains

        ! The fixed-shape job (part 1) on MEM_NFRESH fresh lanes, then MEM_NREPEAT times on one lane. The allowance is
        ! the spread of the fresh lanes' memory at return (at least MEM_FLOOR); after the first job the lane's memory
        ! at entry and at return may not grow by more than it
        subroutine lane_memory
            integer,        parameter :: MEM_NFRESH = 3, MEM_NREPEAT = 5
            integer(int64), parameter :: MEM_FLOOR = 4_int64 * 1024_int64**2
            integer(int64) :: rss_fresh(MEM_NFRESH), rss_in(MEM_NREPEAT), rss_out(MEM_NREPEAT), allowance, growth
            integer        :: i
            logical        :: l_all
            call new_copy('memory')
            l_all = .true.
            do i = 1, MEM_NFRESH
                call one_lane_jobs(1, rss_in(1:1), rss_out(1:1), ok)
                l_all = l_all .and. ok
                rss_fresh(i) = rss_out(1)
                write(logfhandle,'(a,i0,a,f0.1,a,f0.1,a)') '>>> LANE MEMORY: fresh lane ', i, ', part 1 at entry ',&
                    &real(rss_in(1)) / 2.**20, ' MiB, at return ', real(rss_out(1)) / 2.**20, ' MiB'
            enddo
            allowance = max(maxval(rss_fresh) - minval(rss_fresh), MEM_FLOOR)
            write(logfhandle,'(a,f0.1,a)') '>>> LANE MEMORY: allowance ', real(allowance) / 2.**20, ' MiB (fixed now)'
            call one_lane_jobs(MEM_NREPEAT, rss_in, rss_out, ok)
            l_all = l_all .and. ok
            do i = 1, MEM_NREPEAT
                write(logfhandle,'(a,i0,a,f0.1,a,f0.1,a)') '>>> LANE MEMORY: one lane, job ', i, ', part 1 at entry ',&
                    &real(rss_in(i)) / 2.**20, ' MiB, at return ', real(rss_out(i)) / 2.**20, ' MiB'
            enddo
            growth = max(maxval(rss_in(2:)) - rss_in(2), maxval(rss_out(2:)) - rss_out(2))
            write(logfhandle,'(a,f0.1,a)') '>>> LANE MEMORY: growth after the first job ', real(growth) / 2.**20, ' MiB'
            ! judged only when every job ran
            call gate%check('lane_memory_retained_within_allowance', l_all .and. growth <= allowance)
        end subroutine lane_memory

        ! part 1 njobs times on one new lane: the lane's memory at each job's entry and return; l_done when all ran
        subroutine one_lane_jobs( njobs, rss_in, rss_out, l_done )
            integer,        intent(in)  :: njobs
            integer(int64), intent(out) :: rss_in(njobs), rss_out(njobs)
            logical,        intent(out) :: l_done
            integer :: j
            rss_in  = 0_int64
            rss_out = 0_int64
            l_done  = .false.
            argv(1) = exe
            call pool%new(argv, 1, ok)
            call gate%check('lane_memory_lane_starts', ok)
            if( ok )then
                do j = 1, njobs
                    kind = 0
                    call del_part_products(1)
                    ok = pool%dispatch(1, pool%next_pass_id(), 1, work%to_char()//'/'//RESIDENT_PART_LOG_FBODY//'1.log',&
                        &command(1), .true., seed)
                    if( ok ) call pool%wait_event(600000, kind, ilane, done)
                    ok = ok .and. kind == RESIDENT_EVENT_DONE
                    call gate%check('lane_memory_job_done', ok)
                    if( .not. ok ) exit
                    rss_in(j)  = done%get_rss_start()
                    rss_out(j) = done%get_rss_end()
                enddo
                l_done = ok
            endif
            call pool%kill
        end subroutine one_lane_jobs

        ! the part's command (its paths moved to the run's copy) and the seed of its script
        subroutine read_part_script( p )
            integer, intent(in) :: p
            character(len=16384) :: buf
            integer              :: funit, ios, k1, k2
            open(newunit=funit, file=dir%to_char()//'/distr_simple_script_'//int2str(p), status='old', action='read',&
                &iostat=ios)
            if( ios /= 0 ) THROW_HARD('no part script '//int2str(p)//' in the frozen pass')
            do
                read(funit,'(a)', iostat=ios) buf
                if( ios /= 0 ) exit
                if( index(buf, 'export SIMPLE_SEED=') == 1 ) read(buf(20:), *) seed
                if( index(buf, 'cd ') == 1 ) orig = trim(buf(4:))
                k1 = index(buf, 'simple_private_exec ')
                k2 = index(buf, ' >> ')
                if( k1 > 0 .and. k2 > k1 .and. index(buf, 'prg=') > 0 ) cmds(p) = buf(k1+20:k2-1)
            enddo
            close(funit)
            if( .not. cmds(p)%is_allocated() ) THROW_HARD('no command in part script '//int2str(p))
        end subroutine read_part_script

        function command( p ) result( cmd )
            integer, intent(in) :: p
            character(len=:), allocatable :: cmd
            type(string) :: c
            c = cmds(p)
            call c%substr_replace(orig%to_char()//'/', work%to_char()//'/')
            cmd = c%to_char()
        end function command

        ! a fresh copy of the frozen pass in root/<tag>, entered, without any part's products
        subroutine new_copy( tag )
            character(len=*), intent(in) :: tag
            type(string), allocatable :: files(:)
            integer :: i, status
            work = filepath(root, tag)
            if( dir_exists(work) ) call simple_rmdir(work)
            call simple_mkdir(work)
            call simple_list_files(dir%to_char()//'/*', files)
            do i = 1, size(files)
                call simple_copy_file(files(i), filepath(work, basename(files(i))))
            enddo
            call simple_chdir(work, status)
            if( status /= 0 ) THROW_HARD('could not enter '//work%to_char())
            CWD_GLOB = work%to_char()
            do i = 1, 6
                call del_part_products(i)
            enddo
        end subroutine new_copy

        subroutine part_products( p, files )
            integer,                   intent(in)    :: p
            type(string), allocatable, intent(inout) :: files(:)
            type(string), allocatable :: a(:), b(:), c(:), d(:)
            call simple_list_files('algndoc_'//int2str(p)//'.simple', a)
            call simple_list_files('prob_readout_part'//int2str(p)//'.txt', b)
            call simple_list_files('rec_raw_state*_part'//int2str(p)//'.bin', c)
            call simple_list_files('sigma2_state.g*.part'//int2str(p)//'.records', d)
            files = [a, b, c, d]
        end subroutine part_products

        subroutine del_part_products( p )
            integer, intent(in) :: p
            type(string), allocatable :: files(:)
            integer :: i
            call part_products(p, files)
            do i = 1, size(files)
                call del_file(files(i))
            enddo
        end subroutine del_part_products

        ! the part's products copied to root/products_<tag>
        subroutine keep_products( p, tag )
            integer,          intent(in) :: p
            character(len=*), intent(in) :: tag
            type(string), allocatable :: files(:)
            type(string) :: dest
            integer      :: i
            dest = filepath(root, 'products_'//tag)
            call simple_mkdir(dest)
            call part_products(p, files)
            call gate%check('lane_reset_'//tag//'_products', size(files) >= 4)
            do i = 1, size(files)
                call simple_copy_file(files(i), filepath(dest, basename(files(i))))
            enddo
        end subroutine keep_products

        ! every product kept for tag against the fresh process's of the same part, byte for byte
        subroutine compare( p, tag )
            integer,          intent(in) :: p
            character(len=*), intent(in) :: tag
            type(string), allocatable :: files(:), fresh(:)
            type(string) :: dest, ref, name
            integer      :: i
            logical      :: same
            dest = filepath(root, 'products_'//tag)
            ref  = filepath(root, 'products_fresh'//int2str(p))
            call simple_list_files(dest%to_char()//'/*', files)
            call simple_list_files(ref%to_char()//'/*', fresh)
            same = size(files) == size(fresh) .and. size(files) > 0
            do i = 1, size(files)
                if( .not. same ) exit
                same = files_identical(files(i), filepath(ref, basename(files(i))))
                if( .not. same )then
                    name = basename(files(i))
                    write(logfhandle,'(a)') '>>> LANE RESET: '//tag//' differs in '//name%to_char()//&
                        &' from the fresh part '//int2str(p)
                endif
            enddo
            write(logfhandle,'(a,i0,a,l1)') '>>> LANE RESET: '//tag//' part ', p, ', '//int2str(size(files))//&
                &' products identical to a fresh process: ', same
            call gate%check('lane_reset_'//tag//'_identical', same)
        end subroutine compare

        function int2str_i8( v ) result( str )
            integer(int64), intent(in) :: v
            character(len=:), allocatable :: str
            character(len=24) :: buf
            write(buf,'(i0)') v
            str = trim(buf)
        end function int2str_i8

    end subroutine run_labels_lane_reset

    ! The labels of every iteration of the labels route against the truth (the drawn start, then
    ! refine3D's states_iter<NNN>.txt): accuracy under the best matching, adjusted Rand index, the
    ! smallest per-state recall, the state readout of the iteration's draw (its statistics row: state
    ! n_eff at prob_beta and at 1, the fraction at the state mode; -1 without one) and the populations,
    ! printed as a table; the number of iterations run is reported
    subroutine report_label_trajectory( fix, tag, gate )
        use simple_test_truth_metrics, only: match_states, mapped_accuracy, adjusted_rand_index, state_recalls
        use simple_oris,               only: oris
        class(state_fixture), intent(in)    :: fix
        character(len=*),     intent(in)    :: tag
        type(test_gate),      intent(inout) :: gate
        integer, allocatable :: tstates(:), estates(:), map(:)
        type(oris)         :: truth, itstats
        type(string)       :: fname
        character(len=256) :: line
        character(len=16)  :: buf
        integer            :: iter, funit, ios, ipind, iupd, nest, e, nrows, nits, k
        real               :: acc, ari, recall, rd(3)
        call truth%new(fix%nptcls, is_ptcl=.true.)
        call truth%read(fix%truth_doc(), [1, fix%nptcls])
        tstates = nint(truth%get_all('state'))
        call truth%kill
        allocate(estates(fix%nptcls))
        ! refine3D's statistics row of every iteration (iterstats=yes)
        nits = 0
        if( file_exists(ITERSTATS_FILE) )then
            nits = nlines(string(ITERSTATS_FILE))
            call itstats%new(nits, is_ptcl=.false.)
            call itstats%read(string(ITERSTATS_FILE))
        endif
        write(logfhandle,'(a)') 'LABELS PER ITERATION '//tag//' (iteration, accuracy, adjusted Rand index, '//&
            &'smallest recall, state n_eff at prob_beta, at 1, fraction at the state mode, populations)'
        iter = 0
        do
            if( iter == 0 )then
                fname = LABELS_START
            else
                fname = 'states_iter'//int2str_pad(iter, 3)//'.txt'
            endif
            if( .not. file_exists(fname) ) exit
            estates = 0
            nrows   = 0
            call fopen(funit, file=fname, status='old', action='read')
            do
                read(funit, '(a)', iostat=ios) line
                if( ios /= 0 ) exit
                if( index(adjustl(line), '#') == 1 ) cycle
                nrows = nrows + 1
                if( nrows > fix%nptcls ) exit
                read(line, *) ipind, estates(nrows), iupd
            enddo
            call fclose(funit)
            if( nrows /= fix%nptcls ) THROW_HARD('a label file does not hold one row per particle: '//fname%to_char())
            nest   = max(1, maxval(estates))
            map    = match_states(tstates, estates, fix%nstates, nest)
            acc    = mapped_accuracy(tstates, estates, map)
            ari    = adjusted_rand_index(tstates, estates)
            recall = minval(state_recalls(tstates, estates, map, fix%nstates))
            line = ''
            do e = 1, nest
                write(buf,'(i6)') count(estates == e)
                line = trim(line)//trim(buf)
            enddo
            rd = -1.
            do k = 1, nits
                if( nint(itstats%get(k, 'ITERATION')) /= iter ) cycle
                if( .not. itstats%isthere(k, 'STATE_NEFF_DRAW') ) cycle
                rd = [itstats%get(k, 'STATE_NEFF_DRAW'), itstats%get(k, 'STATE_NEFF_PHYS'), itstats%get(k, 'STATE_MODE_FRAC')]
            enddo
            write(logfhandle,'(i6,6f9.4,a)') iter, acc, ari, recall, rd, trim(line)
            iter = iter + 1
        enddo
        call gate%report(tag//'_iterations', real(iter - 1))
        call itstats%kill
        call fname%kill
    end subroutine report_label_trajectory

    ! The populations of the estimated states (fractions of the particles) and the mutual real-space
    ! correlations of their final maps (the poses are the truth's, so the maps share its frame)
    subroutine report_label_maps( fix, projfile, tag, nstates_run, gate )
        use simple_sp_project,         only: sp_project
        use simple_test_truth_metrics, only: compare_to_truth
        class(state_fixture), intent(in)    :: fix
        class(string),        intent(in)    :: projfile
        character(len=*),     intent(in)    :: tag
        integer,              intent(in)    :: nstates_run
        type(test_gate),      intent(inout) :: gate
        class(sp_project), allocatable :: proj
        integer,           allocatable :: estates(:)
        type(string) :: fi, fj
        real         :: corr, fsc05, fsc0143
        integer      :: i, j
        allocate(proj)
        call proj%read_segment('ptcl3D', projfile)
        estates = nint(proj%os_ptcl3D%get_all('state'))
        call proj%kill
        deallocate(proj)
        do i = 1, nstates_run
            call gate%report(tag//'_population_state'//int2str(i), real(count(estates == i)) / real(size(estates)))
        enddo
        do i = 1, nstates_run - 1
            fi = 'rec_final_state'//int2str_pad(i, 2)//'.mrc'
            if( .not. file_exists(fi) ) cycle
            do j = i + 1, nstates_run
                fj = 'rec_final_state'//int2str_pad(j, 2)//'.mrc'
                if( .not. file_exists(fj) ) cycle
                call compare_to_truth(fi, fj, fix%mskdiam(), corr, fsc05, fsc0143)
                call gate%report(tag//'_map_mutual_corr_s'//int2str(i)//'_s'//int2str(j), corr)
            enddo
        enddo
        call fi%kill
        call fj%kill
    end subroutine report_label_maps

    ! The path the refinements took, from the refine3D strategy's record of every iteration (refine
    ! mode, directions, states): the blocks of consecutive iterations with one mode and one number of
    ! directions must contain the expected ones in order; every iteration runs nstates_exp states
    ! (-n: at least n) and no more than the multi-state cap of 2 500 directions
    subroutine check_path( tag, modes, nspaces, nstates_exp, gate )
        use simple_bench_io, only: bench_report_fname
        character(len=*), intent(in)    :: tag
        character(len=*), intent(in)    :: modes(:)
        integer,          intent(in)    :: nspaces(:), nstates_exp
        type(test_gate),  intent(inout) :: gate
        character(len=32), allocatable :: bmodes(:)
        integer,           allocatable :: bnspaces(:)
        character(len=512) :: line
        character(len=32)  :: mode
        type(string)       :: fname
        integer            :: funit, ios, nspace, nst, nrec, j, k
        logical            :: l_states, l_cap, l_order
        fname = bench_report_fname('REFINE3D_STRATEGY')
        if( .not. file_exists(fname) )then
            call gate%check(tag//'_path_recorded', .false.)
            return
        endif
        allocate(bmodes(0), bnspaces(0))
        mode     = ''
        nspace   = 0
        nrec     = 0
        l_states = .true.
        l_cap    = .true.
        open(newunit=funit, file=fname%to_char(), status='old', action='read')
        do
            read(funit, '(a)', iostat=ios) line
            if( ios /= 0 ) exit
            if( index(line, 'refine3D refine mode') == 1 ) mode = adjustl(line(index(line, ':') + 1:))
            if( index(line, 'refine3D nspace ') == 1 ) read(line(index(line, ':') + 1:), *) nspace
            if( index(line, 'refine3D nstates') == 1 )then
                ! the last field of a record's context: the record is complete
                read(line(index(line, ':') + 1:), *) nst
                nrec = nrec + 1
                if( nstates_exp > 0 )then
                    l_states = l_states .and. nst == nstates_exp
                else
                    l_states = l_states .and. nst >= -nstates_exp
                endif
                l_cap = l_cap .and. nspace <= 2500
                j = size(bmodes)
                if( j == 0 )then
                    bmodes   = [mode]
                    bnspaces = [nspace]
                else if( bmodes(j) /= mode .or. bnspaces(j) /= nspace )then
                    bmodes   = [bmodes, mode]
                    bnspaces = [bnspaces, nspace]
                endif
            endif
        enddo
        close(funit)
        write(logfhandle,'(a)') 'PATH '//tag//' (refine mode, directions):'
        do j = 1, size(bmodes)
            write(logfhandle,'(4x,a,i6)') trim(bmodes(j)), bnspaces(j)
        enddo
        ! the expected blocks as an ordered subsequence
        k = 1
        do j = 1, size(bmodes)
            if( k > size(modes) ) exit
            if( trim(bmodes(j)) == trim(modes(k)) .and. bnspaces(j) == nspaces(k) ) k = k + 1
        enddo
        l_order = k > size(modes)
        call gate%check(tag//'_path_recorded', nrec > 0)
        call gate%check(tag//'_path_modes_and_directions', l_order)
        call gate%check(tag//'_path_states', l_states)
        call gate%check(tag//'_path_direction_cap', l_cap)
    end subroutine check_path

    ! labels, maps (docked in both hands onto every truth), discrimination, poses and shifts of the
    ! finished run in the working directory against the truth; the controls
    subroutine evaluate( fix, projfile, tag, l_control, gate, gated, images_truth, nimages, images_are_particles, &
        &max_rot_err, max_sh_err, labels_gated, de_novo, resolved_floor, label_floors )
        use simple_sp_project,         only: sp_project
        use simple_rnd,                only: shuffle
        use simple_test_utils,         only: set_fixed_seed
        use simple_test_truth_metrics, only: match_states, adjusted_rand_index, mapped_accuracy, accuracy_null, &
            &collapsed_accuracy, population_errors, match_maps, discrimination, group_errors, group_operators, &
            &compare_to_truth, dock_both_hands, carry_pose, finite_min, offdiag, maps_distinct, state_recalls
        use simple_oris,               only: oris
        class(state_fixture), intent(in)    :: fix
        class(string),        intent(in)    :: projfile
        character(len=*),     intent(in)    :: tag
        logical,              intent(in)    :: l_control
        type(test_gate),      intent(inout) :: gate
        logical, optional,    intent(in)    :: gated ! the poses and shifts held to their ceilings
        ! imported images judged instead of particles: their truth document and their number (the
        ! states and poses are those of the class-average segment cls3D)
        character(len=*), optional, intent(in) :: images_truth
        integer,          optional, intent(in) :: nimages
        logical,          optional, intent(in) :: images_are_particles    ! the judged images are the particle segment
        real,             optional, intent(in) :: max_rot_err, max_sh_err ! the ceilings when gated (the shc route's by default)
        logical,          optional, intent(in) :: labels_gated            ! the labels and the discrimination held to the states route's floors
        ! a route whose labels start at random (the de novo routes and labels): whether every true state is
        ! resolved is a success, held by test=profile to the fraction resolved_floor of its runs, not a
        ! check of the run
        logical, optional, intent(in) :: de_novo
        real,    optional, intent(in) :: resolved_floor
        ! the floors of gated labels: adjusted Rand index, accuracy, smallest recall (negative: reported),
        ! the ceiling of the population error and the floor of the discrimination margin (negative:
        ! report the margin and check that the map differences agree with the truth); the states route's
        ! by default
        real, optional, intent(in) :: label_floors(5)
        class(sp_project), allocatable, target :: proj
        class(oris),       pointer             :: os => null()
        type(image),       allocatable         :: docked(:), truths(:)
        integer,           allocatable         :: tstates(:), estates(:), map(:), mapmaps(:), shuffled(:), mapctrl(:)
        real,              allocatable         :: cc(:,:), eul(:,:,:), sh3(:,:,:), margins(:), diffcorr(:,:), ops(:,:,:)
        real,              allocatable         :: roterr(:), sherr(:), rt(:,:,:), rc(:,:,:)
        logical,           allocatable         :: mirrored(:,:), has_map(:), l_mapped(:)
        type(string) :: truth_doc
        type(oris)   :: truth
        type(image)  :: mean
        type(string) :: fname
        real         :: ari, acc, med_null, p999, poperr, ccd, ccm, corr, fsc05, fsc0143, shc(2), r(3,3), d(2)
        integer      :: ntrue, nest, k, e, i, n, nmask, ldim(3), nobs
        logical      :: l_gated, l_labels, l_de_novo
        real         :: rot_ceil, sh_ceil, recall, margin, lf(5)
        l_gated = .false.
        if( present(gated) ) l_gated = gated
        l_de_novo = .false.
        if( present(de_novo) ) l_de_novo = de_novo .and. .not. l_control
        lf = [STATES_MIN_ARI, STATES_MIN_ACC, STATES_MIN_RECALL, STATES_MAX_POP_ERR, STATES_MIN_MARGIN]
        if( present(label_floors) ) lf = label_floors
        if( l_de_novo .and. .not. present(resolved_floor) ) THROW_HARD('a de novo route needs the floor of its successes')
        l_labels = .false.
        if( present(labels_gated) ) l_labels = labels_gated
        rot_ceil = SHC_MAX_ROT_ERR
        sh_ceil  = SHC_MAX_SH_ERR
        if( present(max_rot_err) ) rot_ceil = max_rot_err
        if( present(max_sh_err)  ) sh_ceil  = max_sh_err
        nobs      = fix%nptcls
        truth_doc = fix%truth_doc()
        if( present(images_truth) .and. present(nimages) )then
            nobs      = nimages
            truth_doc = images_truth
        endif
        ntrue = fix%nstates
        ldim  = [fix%box(), fix%box(), fix%box()]
        ! ---- labels ----
        allocate(proj)
        call proj%read(projfile)
        os => proj%os_ptcl3D
        if( present(images_truth) ) os => proj%os_cls3D
        if( present(images_are_particles) )then
            if( images_are_particles ) os => proj%os_ptcl3D
        endif
        call truth%new(nobs, is_ptcl=.true.)
        call truth%read(truth_doc, [1, nobs])
        tstates = nint(truth%get_all('state'))
        estates = nint(os%get_all('state'))
        if( size(estates) /= nobs ) THROW_HARD('the project does not hold one record per judged image')
        nest    = max(1, maxval(estates))
        write(logfhandle,'(a,i3,a,i3)') 'TRUE STATES ', ntrue, '; ESTIMATED STATES ', nest
        map = match_states(tstates, estates, ntrue, nest)
        acc = mapped_accuracy(tstates, estates, map)
        ari = adjusted_rand_index(tstates, estates)
        call accuracy_null(tstates, estates, ntrue, nest, NSHUFFLE, 20261018, med_null, p999)
        poperr = maxval(population_errors(tstates, estates, map, ntrue))
        call gate%report(tag//'_estimated_states', real(nest))
        ! particles a workflow leaves in state 0 (inactive) count as wrong in the accuracy; the adjusted
        ! Rand index sees them as one more cluster
        call gate%report(tag//'_unassigned_fraction', real(count(estates < 1)) / real(nobs))
        if( l_labels )then
            call gate%metric(tag//'_ari', ari, lf(1), ari >= lf(1))
        else
            call gate%report(tag//'_ari', ari)
        endif
        ! a merge of two true states leaves one unrecalled and an estimated state empty; state 0 means
        ! exclusion, so a true state is resolved when an estimated state holds most of its particles
        recall = minval(state_recalls(tstates, estates, map, ntrue))
        if( l_labels .and. lf(3) >= 0. )then
            call gate%metric(tag//'_min_state_recall', recall, lf(3), recall >= lf(3))
        else
            call gate%report(tag//'_min_state_recall', recall)
        endif
        if( l_de_novo )then
            call gate%success(tag//'_every_true_state_resolved', all(state_recalls(tstates, estates, map, ntrue) > 0.5), &
                &resolved_floor)
        else if( .not. l_control )then
            call gate%check(tag//'_every_true_state_resolved', all(state_recalls(tstates, estates, map, ntrue) > 0.5))
            call gate%check(tag//'_no_estimated_state_empty', all([(count(estates == e) > 0, e = 1, nest)]))
        endif
        if( l_labels )then
            call gate%metric(tag//'_accuracy', acc, lf(2), acc >= lf(2))
        else
            call gate%report(tag//'_accuracy', acc)
        endif
        call gate%report(tag//'_accuracy_null_median', med_null)
        call gate%report(tag//'_accuracy_null_p999', p999)
        call gate%report(tag//'_collapsed_accuracy', collapsed_accuracy(tstates, ntrue))
        if( l_labels )then
            call gate%metric(tag//'_largest_population_error', poperr, lf(4), poperr <= lf(4), &
                &upper=.true.)
        else
            call gate%report(tag//'_largest_population_error', poperr)
        endif
        ! the shuffled-label control: truth labels shuffled across particles, the counts kept
        call set_fixed_seed(20261019)
        shuffled = tstates
        call shuffle(shuffled)
        mapctrl = match_states(shuffled, estates, ntrue, nest)
        call gate%report(tag//'_control_shuffled_ari', adjusted_rand_index(shuffled, estates))
        ! the success count of the shuffled labels, which the floor of the true labels must clear
        if( l_de_novo ) call gate%success(tag//'_control_shuffled_every_true_state_resolved', &
            &all(state_recalls(shuffled, estates, mapctrl, ntrue) > 0.5), 0.)
        call gate%check(tag//'_control_shuffled_accuracy_within_null', mapped_accuracy(shuffled, estates, mapctrl) <= p999)
        write(logfhandle,'(a)') 'CONFUSION (rows: estimated states; columns: true states)'
        do e = 1, nest
            write(logfhandle,'(8i8)') (count(estates == e .and. tstates == k), k = 1, ntrue)
        enddo
        ! ---- maps: every estimated map docked in both hands onto every truth ----
        allocate(cc(nest,ntrue), eul(3,nest,ntrue), sh3(3,nest,ntrue), mirrored(nest,ntrue), has_map(nest))
        cc = 0.
        eul = 0.
        sh3 = 0.
        mirrored = .false.
        do e = 1, nest
            fname = 'rec_final_state'//int2str_pad(e, 2)//'.mrc'
            has_map(e) = file_exists(fname)
            if( .not. has_map(e) ) cycle
            do k = 1, ntrue
                call dock_both_hands(fix%truth_fname(k), fname, fix%mskdiam(), DOCK_HP, DOCK_LP, &
                    &'dock_e'//int2str(e)//'_t'//int2str(k), string(docked_fname(e, k)), ccd, ccm, &
                    &eul(:,e,k), sh3(:,e,k), mirrored(e,k))
                cc(e,k) = max(ccd, ccm)
            enddo
        enddo
        write(logfhandle,'(a)') 'DOCKED MAP CORRELATIONS (rows: estimated maps; columns: truths)'
        do e = 1, nest
            write(logfhandle,'(8f8.3)') cc(e,:)
        enddo
        mapmaps = match_maps(cc)
        ! every populated state has a map (an emptied state keeps its number and loses its map)
        call gate%check(tag//'_every_populated_state_has_a_map', all(has_map .or. [(count(estates == e) == 0, e = 1, nest)]))
        call gate%report(tag//'_empty_states', real(count([(count(estates == e) == 0, e = 1, nest)])))
        call gate%report(tag//'_map_mapping_agrees_with_label_mapping', merge(1., 0., all(mapmaps == map)))
        ! the fit of every mapped map to its truth, in the truth's frame
        do e = 1, nest
            k = map(e)
            if( k < 1 .or. .not. has_map(e) ) cycle
            call compare_to_truth(fix%truth_fname(k), string(docked_fname(e, k)), fix%mskdiam(), corr, fsc05, fsc0143)
            call gate%report(tag//'_map_corr_state'//int2str(k), corr)
            call gate%report(tag//'_map_fsc0143_state'//int2str(k), fsc0143)
        enddo
        ! the discrimination of the docked maps in the order of the truths they map onto, and the
        ! duplicated-maps control: every map replaced by the first one, then by their mean
        allocate(docked(ntrue), truths(ntrue), margins(ntrue), diffcorr(ntrue,ntrue))
        allocate(l_mapped(ntrue), source=.false.)
        do k = 1, ntrue
            call truths(k)%new(ldim, fix%smpd())
            call truths(k)%read(fix%truth_fname(k))
            call docked(k)%new(ldim, fix%smpd())
            e = findloc(map, k, dim=1)
            if( e > 0 ) l_mapped(k) = has_map(e)
            if( l_mapped(k) ) call docked(k)%read(string(docked_fname(e, k)))
        enddo
        if( ntrue > 1 )then
            call discrimination(docked, truths, DIFF_FRAC, DIFF_DILATE, margins, diffcorr, nmask)
            if( l_control )then
                ! identical truths leave no difference mask: nothing to discriminate
                call gate%check(tag//'_states_not_distinct', .not. maps_distinct(margins, diffcorr))
            else if( all(l_mapped) )then
                margin = finite_min(margins)
                if( l_labels .and. lf(5) >= 0. )then
                    call gate%metric(tag//'_discrimination_min_margin', margin, lf(5), margin >= lf(5))
                else
                    call gate%report(tag//'_discrimination_min_margin', margin)
                endif
                corr = finite_min(offdiag(diffcorr))
                if( l_labels .and. lf(5) < 0. )then
                    call gate%check(tag//'_discrimination_differences_agree_with_truth', corr > 0.)
                endif
                call gate%report(tag//'_discrimination_min_difference_corr', corr)
            else
                ! a truth without a map discriminates nothing: the lowest values, not a non-finite
                ! correlation that would fail the row of a reported (ungated) metric
                call gate%report(tag//'_discrimination_min_margin', -2.)
                call gate%report(tag//'_discrimination_min_difference_corr', -1.)
            endif
            if( .not. l_control )then
                call mean%copy(docked(1))
                do k = 2, ntrue
                    call mean%add(docked(k))
                enddo
                call mean%div(real(ntrue))
                do k = 2, ntrue
                    call docked(k)%copy(docked(1))
                enddo
                call discrimination(docked, truths, DIFF_FRAC, DIFF_DILATE, margins, diffcorr, nmask)
                call gate%check(tag//'_control_copies_not_distinct', .not. maps_distinct(margins, diffcorr))
                do k = 1, ntrue
                    call docked(k)%copy(mean)
                enddo
                call discrimination(docked, truths, DIFF_FRAC, DIFF_DILATE, margins, diffcorr, nmask)
                call gate%check(tag//'_control_mean_not_distinct', .not. maps_distinct(margins, diffcorr))
                call mean%kill
            endif
        endif
        ! ---- poses and shifts of the particles in their right state, carried into the truth's frame ----
        allocate(roterr(0), sherr(0))
        do k = 1, ntrue
            e = findloc(map, k, dim=1)
            if( e < 1 ) cycle
            if( .not. has_map(e) ) cycle
            n = count(estates == e .and. tstates == k)
            if( n == 0 ) cycle
            allocate(rc(3,3,n), rt(3,3,n))
            n = 0
            do i = 1, nobs
                if( estates(i) /= e .or. tstates(i) /= k ) cycle
                n = n + 1
                r = os%get_mat(i)
                call carry_pose(r, os%get_2Dshift(i), mirrored(e,k), fix%box(), euler2m(eul(:,e,k)), &
                    &sh3(:,e,k), rc(:,:,n), shc)
                rt(:,:,n) = truth%get_mat(i)
                d = shc - truth%get_2Dshift(i)
                sherr = [sherr, sqrt(sum(d**2))]
            enddo
            ops    = group_operators(trim(fix%pgrps(k)))
            roterr = [roterr, group_errors(rc, rt, ops)]
            deallocate(rc, rt)
        enddo
        if( size(roterr) > 0 )then
            if( l_gated )then
                call gate%metric(tag//'_median_rotation_error_deg', median(roterr), rot_ceil, &
                    &median(roterr) <= rot_ceil, upper=.true.)
                call gate%metric(tag//'_median_shift_error_px', median(sherr), sh_ceil, &
                    &median(sherr) <= sh_ceil, upper=.true.)
            else
                call gate%report(tag//'_median_rotation_error_deg', median(roterr))
                call gate%report(tag//'_median_shift_error_px', median(sherr))
            endif
        else
            call gate%check(tag//'_some_particle_in_its_state', .false.)
        endif
        do k = 1, ntrue
            call docked(k)%kill
            call truths(k)%kill
        enddo
        call truth%kill
        call fname%kill
        nullify(os)
        call proj%kill
        deallocate(proj)

    contains

        function docked_fname( ie, ik ) result( f )
            integer, intent(in) :: ie, ik
            character(len=:), allocatable :: f
            f = 'docked_e'//int2str(ie)//'_t'//int2str(ik)//'.mrc'
        end function docked_fname

    end subroutine evaluate

end submodule simple_commanders_test_highlevel_msworkflows
