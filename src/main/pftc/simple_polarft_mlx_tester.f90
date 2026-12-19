!@descr: unit tests of the polar calculator's matching device: its contract behind the port on the host stand-in, its stages on the GPU
! Host code: the GPU device comes from the calculator's factory and memory is read through the traffic, so the
! tester builds without MLX, where the GPU's tests report that they were skipped.
module simple_polarft_mlx_tester
use, intrinsic :: iso_fortran_env,  only: int64
use simple_defs,                    only: dp, GIB
use simple_defs_pftc,               only: PFTC_MAP_WINDOW, PFTC_MAP_DISK, PFTC_MAP_CENTRED, PFTC_MAP_CENTRING, PFTC_PAIR_REF,&
    &PFTC_NMAPS
use simple_cmdline,                 only: cmdline
use simple_compute_route,           only: gpu_route_built
use simple_forked_process,          only: forked_process, FORK_STATUS_FAILED, FORK_STATUS_STOPPED
use simple_gpu_budget,              only: gpu_budget, gpu_runtime_reserve
use simple_gpu_device,              only: gpu_device
use simple_gpu_traffic,             only: gpu_traffic
use simple_gpu_array_device,        only: gpu_array
use simple_pftc_device,             only: pftc_match_device, pftc_shift_lattice, pftc_match_setup, pftc_match_rim,&
    &pftc_match_work_bytes, pftc_match_resident_bytes
use simple_polarft_calc,            only: match_work_bytes, match_resident_bytes
use simple_pftc_device_factory,     only: make_pftc_match_device
use simple_rnd,                     only: rnd_key, rnd_scope_key, RND_PROG_REFINE3D, RND_PASS_ALIGN
use simple_string,                  only: string
use simple_string_utils,            only: int2str
use simple_test_pftc_match_fixture, only: pftc_match_device_host, match_record, match_agreement, compare_match_records,&
    &pftc_match_device_plant, MATCH_PLANT_NONE, MATCH_PLANT_CUTOFF, MATCH_PLANT_SPACING, MATCH_PLANT_SHIFT_SCALE
use simple_test_pftc_ref_fixture,   only: pftc_planted, pftc_planted_spec, PFTC_REF_PLANT_NONE,&
    &pftc_reference, PFTC_REF_PLANT_ROTATION_OFF,&
    &PFTC_REF_PLANT_OTHER_HALF_WEIGHTS, PFTC_REF_PLANT_SCREEN_ROTATIONS
use simple_test_utils,              only: assert_true, assert_int, assert_char
implicit none
private
public :: run_all_polarft_mlx_tests, run_all_polarft_match_device_tests, run_all_polarft_match_device_matrix_tests

! the scenarios of the device's contract a child runs
integer,          parameter :: SCENARIO_LIFECYCLE = 1     ! adopts, loads, matches and kills as the pass does: it ends normally
integer,          parameter :: SCENARIO_TWO       = 2     ! adopts a second device: it stops
integer,          parameter :: SCENARIO_UNLOADED  = 3     ! matches before a pass is loaded: it stops
integer,          parameter :: SCENARIO_STALE     = 4     ! matches after the references were memoised again: it stops
integer,          parameter :: SCENARIO_REFUSED   = 5     ! matches after the device refused the pass: it stops
! The matching device's stages against the double-precision reference. Rows: the drawn losses' root mean square
! in nats, and the changed-draw rule's cap. Pool, screen and fit: how many particles or pairs may differ in a count,
! a mode or a rotation; a mode's loss over max(1, loss) and its width in pixels; the fitted losses' root mean
! square in nats and a fitted shift in pixels
double precision, parameter :: ROWS_RMS_NATS      = 6.d-4
! a particle's residual a shell on the device against the reference at the same pose, relative rms
double precision, parameter :: RESID_TOL          = 6.d-7
! held particles against the same handed over: the drawn losses, rms in nats
double precision, parameter :: HELD_ROWS_NATS     = 6.5d-5
double precision, parameter :: LOWS_MAX_NATS      = 4.d-4 ! a pair's least loss over the rotations, largest difference in nats
integer,          parameter :: CHANGED_PER_10000 = 10, CHANGED_SMALL = 2
integer,          parameter :: POOL_SMALL = 0, SCREEN_SMALL = 0
integer,          parameter :: CONTRACT_PROJS_NS = 4      ! the pairs the contract's passes refine a particle
! what a test's pass asks of the device: rows, pools, screens and fits; rows alone with their least losses; all of it with
! a third of every particle's pairs without a row
integer,          parameter :: MATCH_FORM_ALL = 0, MATCH_FORM_ROWS = 1, MATCH_FORM_NOROW = 2
! the same two forms with an error planted in the stand-in's record: every pair scored; the drawn loss as the least
integer,          parameter :: MATCH_FORM_NOROW_PLANT = 3, MATCH_FORM_ROWS_PLANT = 4
double precision, parameter :: SCREEN_LOSS_TOL = 4.d-7, SCREEN_WIDTH_TOL = 3.d-3
double precision, parameter :: FIT_RMS_NATS = 1.d-4, FIT_SHIFT_TOL = 2.d-5

! one scenario of the device's contract in a process of its own: all but the first must stop, and a stop here
! would end the tester
type, extends(forked_process) :: pftc_contract_child
    integer :: scenario = SCENARIO_LIFECYCLE
  contains
    procedure :: execute => run_scenario
end type pftc_contract_child

contains

    subroutine run_all_polarft_mlx_tests()
        write(*,'(A)') '**** running all polar calculator device tests ****'
        call test_host_lifecycle()
        call test_host_refusal()
        call test_stops()
        call test_factory_without_gpu_build()
    end subroutine run_all_polarft_mlx_tests

    ! a planted calculator with a stand-in device adopted, refusing its loads or not, and the pass's numbers
    subroutine standin_calc( fx, refuse, scope )
        class(pftc_planted), target, intent(inout) :: fx
        logical,                     intent(in)    :: refuse
        type(rnd_key),               intent(out)   :: scope
        class(pftc_match_device), allocatable :: device
        call fx%new(contract_spec(), 1)
        scope = rnd_scope_key(20261217_int64, RND_PROG_REFINE3D, RND_PASS_ALIGN, 1)
        call fx%calc%set_rnd_scope(scope)
        allocate(pftc_match_device_host :: device)
        select type( d => device )
            type is( pftc_match_device_host )
                call d%new(fx%calc, refuse)
        end select
        call fx%calc%adopt_matcher(device)
    end subroutine standin_calc

    ! the load of the fixture's pass on the calculator's device
    subroutine load_pass( fx, status, message )
        class(pftc_planted),           intent(inout) :: fx
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        integer :: i
        call fx%calc%load_matcher(fx%p%nspace, [(i, i=1,fx%p%nspace)], fx%p%nspace, 1, CONTRACT_PROJS_NS, CONTRACT_PROJS_NS,&
            &fx%p%shift_sigma / fx%p%smpd, 3. * fx%p%shift_sigma / fx%p%smpd, status, message)
    end subroutine load_pass

    ! a match of the fixture's particles on the window's lattice
    subroutine match_pass( fx )
        class(pftc_planted), intent(inout) :: fx
        class(match_record), allocatable :: rec
        integer,             allocatable :: kinds(:)
        real(dp),            allocatable :: priors(:)
        allocate(rec, kinds(fx%p%nptcls), priors(fx%p%nptcls))
        kinds  = PFTC_MAP_WINDOW
        priors = 0._dp
        call rec%run(fx%calc, fx%p%nspace, 1, CONTRACT_PROJS_NS, kinds, priors)
        deallocate(rec, kinds, priors)
    end subroutine match_pass

    ! The lifecycle on the stand-in, twice: the calculator takes the device, the pass is loaded after the references
    ! are memoised, a batch is matched, and the device is dropped
    subroutine test_host_lifecycle()
        class(pftc_planted), allocatable, target :: fx
        character(len=:),    allocatable         :: message
        type(rnd_key) :: scope
        integer       :: status, pass
        write(*,'(A)') 'test_host_lifecycle'
        allocate(fx)
        do pass = 1, 2
            call standin_calc(fx, .false., scope)
            call assert_true(fx%calc%describe_matcher() /= 'no device', 'the calculator holds its matching device')
            call load_pass(fx, status, message)
            call assert_int(0, status, 'the stand-in takes the pass')
            call match_pass(fx)
            call fx%calc%drop_matcher
            call assert_true(fx%calc%describe_matcher() == 'no device', 'the dropped device leaves the calculator on the host')
            call fx%kill
        enddo
        deallocate(fx)
    end subroutine test_host_lifecycle

    ! a device that refuses the pass says so by status: the calculator keeps it, the pass decides the route
    subroutine test_host_refusal()
        class(pftc_planted), allocatable, target :: fx
        character(len=:),    allocatable         :: message
        type(rnd_key) :: scope
        integer       :: status
        write(*,'(A)') 'test_host_refusal'
        allocate(fx)
        call standin_calc(fx, .true., scope)
        call load_pass(fx, status, message)
        call assert_true(status /= 0, 'a refused pass is a status')
        call assert_char('the stand-in refuses', message, 'with the device''s reason')
        call fx%calc%drop_matcher
        call assert_true(fx%calc%describe_matcher() == 'no device', 'the dropped device leaves the calculator on the host')
        call fx%kill
        deallocate(fx)
    end subroutine test_host_refusal

    ! The device's contract, a scenario a process of its own: the lifecycle in its order ends normally, and the four
    ! breaches stop (a second device, a match before a load, after the references changed, after a refused load)
    subroutine test_stops()
        integer,           parameter :: NSCENARIOS = 5
        integer,           parameter :: SCENARIOS(NSCENARIOS) = [SCENARIO_LIFECYCLE, SCENARIO_TWO, SCENARIO_UNLOADED,&
            &SCENARIO_STALE, SCENARIO_REFUSED]
        integer,           parameter :: EXPECTED(NSCENARIOS) = [FORK_STATUS_STOPPED, FORK_STATUS_FAILED,&
            &FORK_STATUS_FAILED, FORK_STATUS_FAILED, FORK_STATUS_FAILED]
        character(len=20), parameter :: NAMES(NSCENARIOS) = [character(len=20) :: 'PFTC_MATCH_LIFECYCLE',&
            &'PFTC_MATCH_TWO', 'PFTC_MATCH_UNLOADED', 'PFTC_MATCH_STALE', 'PFTC_MATCH_REFUSED']
        character(len=64), parameter :: SAYS(NSCENARIOS) = [character(len=64) ::&
            &'the lifecycle in its order ends normally',&
            &'a second device stops at its adoption',&
            &'a match before a pass is loaded stops',&
            &'a match after the references were memoised again stops',&
            &'a match after a refused load stops']
        type(pftc_contract_child) :: children(NSCENARIOS)
        class(cmdline), allocatable :: cline
        integer :: i
        write(*,'(A)') 'test_stops'
        allocate(cline)
        do i = 1, NSCENARIOS
            children(i)%scenario = SCENARIOS(i)
            call children(i)%start(name=string(trim(NAMES(i))), cline=cline)
            call children(i)%await_final_status()
            call assert_int(EXPECTED(i), children(i)%status(), trim(SAYS(i)))
            call children(i)%destroy
        enddo
        call cline%kill
    end subroutine test_stops

    ! the child's scenario, each with its own order of the calls
    subroutine run_scenario( self, cline )
        class(pftc_contract_child), intent(inout) :: self
        class(cmdline),             intent(inout) :: cline
        class(pftc_planted),      allocatable, target :: fx
        class(pftc_match_device), allocatable         :: second
        character(len=:),         allocatable         :: message
        type(rnd_key) :: scope
        integer       :: status
        allocate(fx)
        select case( self%scenario )
            case( SCENARIO_LIFECYCLE )
                call standin_calc(fx, .false., scope)
                call load_pass(fx, status, message)
                call match_pass(fx)
                call fx%kill
            case( SCENARIO_TWO )
                call standin_calc(fx, .false., scope)
                allocate(pftc_match_device_host :: second)
                call fx%calc%adopt_matcher(second)
            case( SCENARIO_UNLOADED )
                call standin_calc(fx, .false., scope)
                call match_pass(fx)
            case( SCENARIO_STALE )
                call standin_calc(fx, .false., scope)
                call load_pass(fx, status, message)
                call fx%calc%memoize_refs
                call match_pass(fx)
            case( SCENARIO_REFUSED )
                call standin_calc(fx, .true., scope)
                call load_pass(fx, status, message)
                call match_pass(fx)
            case default
                error stop 'pftc_contract_child: a scenario it does not know'
        end select
    end subroutine run_scenario

    ! a build without MLX: the factory makes no device and says why
    subroutine test_factory_without_gpu_build()
        type(gpu_budget),         target      :: budget
        type(gpu_traffic),        target      :: traffic
        class(pftc_match_device), allocatable :: device
        character(len=:),         allocatable :: message
        integer :: status
        if( gpu_route_built() ) return
        write(*,'(A)') 'test_factory_without_gpu_build'
        call traffic%new
        call make_pftc_match_device(budget, traffic, device, status, message)
        call assert_true(status /= 0 .and. .not. allocated(device), 'without MLX the factory makes no device')
        call assert_char('built without MLX', message, 'and says why')
    end subroutine test_factory_without_gpu_build

    ! the matching device on the GPU against its stand-in of the double-precision reference, stage by stage, and
    ! the planted errors each stage's comparison must see
    subroutine run_all_polarft_match_device_tests()
        type(pftc_planted_spec) :: spec
        write(*,'(A)') '**** running all polar matching device tests ****'
        spec = match_spec(36., 80, 96, 1, 'yes ')
        call test_gpu_match(spec, 'cropped, one state, 224 rotations', MATCH_FORM_ALL)
        spec = match_spec(36., 80, 96, 2, 'yes ')
        call test_gpu_match(spec, 'cropped, two states, 224 rotations', MATCH_FORM_ALL)
        call test_gpu_match_plants()
        call test_gpu_residuals(match_spec(36., 80, 96, 2, 'yes '), 'cropped, two states')
        call test_gpu_residuals(match_spec(36., 80, 80, 1, 'flip'), 'uncropped, one state')
        call test_gpu_match_held(match_spec(36., 80, 96, 2, 'yes '), 'cropped, two states')
        call test_gpu_match_work(match_spec(36., 80, 96, 1, 'yes '), 'box 96 cropped to 80, one state')
        spec = match_spec(52., 112, 128, 2, 'yes ')
        spec%kfromto = [2, 40]
        call test_gpu_match_work(spec, 'box 128 cropped to 112, two states')
    end subroutine run_all_polarft_match_device_tests

    ! The port's work in flight is the device's own: a work share of exactly that many bytes holds every chunk of the
    ! screen in flight, one byte less holds one chunk fewer. The planner's estimate from the parameters is the same
    ! count with the centring lattice taken as the disk's and every direction a refined pair
    subroutine test_gpu_match_work( spec, label )
        type(pftc_planted_spec), intent(in) :: spec
        character(len=*),        intent(in) :: label
        integer,                  parameter           :: PROJS_NS      = 4
        character(len=*),         parameter           :: INFLIGHT(0:1) = [' 3 chunk(s) in flight', ' 2 chunk(s) in flight']
        class(pftc_planted),      allocatable, target :: fx
        class(pftc_match_device), allocatable         :: device
        type(pftc_match_setup) :: setup, planned
        type(gpu_device)       :: gpu
        type(gpu_budget),  target      :: budget
        type(gpu_traffic), target      :: traffic
        character(len=:),  allocatable :: message, line
        integer(int64) :: work
        integer        :: status, i, imap, ishort, nrefs, nper
        real           :: sigma_px, radius_disk
        write(*,'(A)') 'test_gpu_match_work: '//label
        call traffic%new
        if( .not. gpu_here(gpu, 'the matching device''s work') ) return
        allocate(fx)
        call fx%new(spec, 1)
        call fx%calc%set_rnd_scope(rnd_scope_key(20261218_int64, RND_PROG_REFINE3D, RND_PASS_ALIGN, 1))
        nrefs = spec%nspace * spec%nstates
        nper  = PROJS_NS
        if( spec%nstates > 1 ) nper = min(spec%nspace, (PROJS_NS + spec%nstates - 1) / spec%nstates)
        sigma_px    = fx%p%shift_sigma / fx%p%smpd
        radius_disk = min(3. * sigma_px, 0.5 * real(spec%box) - 1.)
        ! the pass's set-up as the calculator makes it, its lattices from a load on the stand-in
        allocate(pftc_match_device_host :: device)
        select type( d => device )
            type is( pftc_match_device_host )
                call d%new(fx%calc, .false.)
        end select
        call fx%calc%adopt_matcher(device)
        call fx%calc%load_matcher(nrefs, [(i, i=1,nrefs)], spec%nspace, spec%nstates, nper, PROJS_NS, sigma_px, radius_disk,&
            &status, message)
        call assert_int(0, status, 'the stand-in takes the pass; '//label)
        allocate(setup%maps(PFTC_NMAPS))
        do imap = 1, PFTC_NMAPS
            setup%maps(imap) = fx%calc%match_lattice(imap)
        enddo
        call fx%calc%drop_matcher
        setup%pftsz    = fx%calc%get_pftsz()
        setup%kfromto  = fx%calc%get_kfromto()
        setup%box      = spec%box
        setup%nspace   = spec%nspace
        setup%nstates  = spec%nstates
        setup%nper     = nper
        setup%projs_ns = PROJS_NS
        setup%rim      = pftc_match_rim(fx%p%msk_crop, spec%box_crop, spec%box)
        work = pftc_match_work_bytes(setup)
        write(*,'(A,I0,A)') '    work in flight ', work, ' bytes'
        call assert_true(work > GIB / 16 .and. work < 4 * GIB, 'the work lies between the work share''s floor and cap; '//label)
        do ishort = 0, 1
            call budget%new(2_int64 * (work - ishort) + gpu_runtime_reserve(gpu%shares_host_memory()), gpu%largest_buffer_bytes(),&
                &1, gpu%shares_host_memory())
            call make_pftc_match_device(budget, traffic, device, status, message)
            call assert_int(0, status, 'the GPU matching device is made; '//label)
            call fx%calc%adopt_matcher(device)
            call fx%calc%load_matcher(nrefs, [(i, i=1,nrefs)], spec%nspace, spec%nstates, nper, PROJS_NS, sigma_px,&
                &radius_disk, status, message)
            call assert_int(0, status, 'the GPU matching device takes the pass; '//label)
            line = fx%calc%describe_matcher()
            write(*,'(A)') '    '//line
            call assert_true(index(line, INFLIGHT(ishort)) > 0, 'a work share of the work less '//int2str(ishort)//&
                &' byte(s) holds'//INFLIGHT(ishort)//'; '//label)
            if( ishort == 0 ) call assert_true(budget%resident_bytes() == pftc_match_resident_bytes(setup),&
                &'the device holds the pass''s resident bytes by the port''s size function; '//label)
            call fx%calc%drop_matcher
            call budget%kill
        enddo
        ! a batch held on the device that leaves no room for one chunk beside the rows is refused at the load
        call budget%new(2_int64 * work + gpu_runtime_reserve(gpu%shares_host_memory()), gpu%largest_buffer_bytes(), 1,&
            &gpu%shares_host_memory())
        call make_pftc_match_device(budget, traffic, device, status, message)
        call fx%calc%adopt_matcher(device)
        call fx%calc%expect_held(fx%calc%get_nptcls(), budget%work_bytes())
        call fx%calc%load_matcher(nrefs, [(i, i=1,nrefs)], spec%nspace, spec%nstates, nper, PROJS_NS, sigma_px,&
            &radius_disk, status, message)
        call assert_true(status /= 0, 'a held batch of the work share leaves no room and is refused; '//label)
        if( status /= 0 ) write(*,'(A)') '    '//message
        call fx%calc%drop_matcher
        call fx%calc%expect_held(0, 0_int64)
        call budget%kill
        planned = setup
        planned%maps(PFTC_MAP_CENTRING) = setup%maps(PFTC_MAP_DISK)
        planned%nper = spec%nspace
        call assert_true(match_work_bytes(setup%pftsz, setup%kfromto, spec%box, spec%box_crop, fx%p%msk_crop, fx%p%trs,&
            &radius_disk, spec%nspace, spec%nstates) == pftc_match_work_bytes(planned),&
            &'the planner''s estimate from the parameters is the count of the pass''s set-up; '//label)
        call assert_true(pftc_match_work_bytes(planned) >= work, 'and no less than the pass''s work; '//label)
        call assert_true(match_resident_bytes(setup%pftsz, setup%kfromto, spec%box, spec%box_crop, fx%p%msk_crop, fx%p%trs,&
            &radius_disk, spec%nspace, spec%nstates) == pftc_match_resident_bytes(setup),&
            &'the planner''s resident bytes from the parameters are the device''s; '//label)
        call gpu%kill
        call fx%kill
        deallocate(fx)
    end subroutine test_gpu_match_work

    ! cropped and not, one to three states, the three transfer-function modes, and the rotation counts the kernels
    ! hold, one of them no multiple of eight
    subroutine run_all_polarft_match_device_matrix_tests()
        real,             parameter :: MSK(3)       = [36., 48., 52.]
        integer,          parameter :: BOXES(3)     = [80, 104, 112]
        character(len=4), parameter :: CTFS(3)      = ['yes ', 'flip', 'no  ']
        real,             parameter :: MSK_LARGE(4) = [108., 112., 172., 324.]
        integer,          parameter :: BOX_LARGE(4) = [224, 232, 352, 656]
        type(pftc_planted_spec) :: spec
        character(len=64)       :: label
        integer                 :: im, icrop, ns, ic
        write(*,'(A)') '**** running all polar matching device matrix tests ****'
        do im = 1, size(MSK)
            do icrop = 0, 1
                do ns = 1, 3
                    ic = 1 + mod(im + icrop + ns, 3)
                    write(label,'(F4.0,A,I0,A,I0,A,I0,A,A)') MSK(im), ' px mask, box ', BOXES(im) + 16 * icrop, ' crop ', BOXES(im),&
                        &', ', ns, ' states, ctf ', trim(CTFS(ic))
                    call test_gpu_match(match_spec(MSK(im), BOXES(im), BOXES(im) + 16 * icrop, ns, CTFS(ic)), trim(label), MATCH_FORM_ALL)
                enddo
            enddo
        enddo
        ! the larger rings: fewer columns a group of the transforms, then smaller matrices, up to the largest ring
        do im = 1, size(MSK_LARGE)
            spec        = match_spec(MSK_LARGE(im), BOX_LARGE(im), BOX_LARGE(im) + 16 * mod(im, 2), 1 + mod(im, 2), CTFS(1 + mod(im, 3)))
            spec%nspace = 8
            spec%nptcls = 6
            write(label,'(F4.0,A,I0,A,I0,A)') MSK_LARGE(im), ' px mask, box ', spec%box, ' crop ', spec%box_crop, ', a large ring'
            call test_gpu_match(spec, trim(label), MATCH_FORM_ALL)
        enddo
        ! a pass of rows alone, and pairs without a row, on a narrow ring and on one made in two parts
        do ns = 1, 3
            write(label,'(I0,A)') ns, ' states, 224 rotations'
            call test_gpu_match(match_spec(MSK(1), BOXES(1), BOXES(1) + 16, ns, CTFS(1)), 'rows alone, '//trim(label), MATCH_FORM_ROWS)
            call test_gpu_match(match_spec(MSK(1), BOXES(1), BOXES(1) + 16, ns, CTFS(1)), 'pairs without a row, '//trim(label), MATCH_FORM_NOROW)
        enddo
        spec        = match_spec(MSK_LARGE(3), BOX_LARGE(3), BOX_LARGE(3), 2, CTFS(1))
        spec%nspace = 8
        spec%nptcls = 6
        call test_gpu_match(spec, 'rows alone, 2 states, a ring in two parts', MATCH_FORM_ROWS)
        call test_gpu_match(spec, 'pairs without a row, 2 states, a ring in two parts', MATCH_FORM_NOROW)
        ! rows longer than a chunk of the pools' sort: the chunks merged
        spec        = match_spec(MSK(1), BOXES(1), BOXES(1) + 16, 1, CTFS(1))
        spec%nspace = 4200
        spec%nptcls = 2
        call test_gpu_match(spec, 'rows of 4200 references', MATCH_FORM_ALL)
        call test_gpu_match_ring_refusal()
    end subroutine run_all_polarft_match_device_matrix_tests

    ! a ring of more rotations than the kernels hold is refused at the load, by status
    subroutine test_gpu_match_ring_refusal()
        class(pftc_planted),      allocatable, target :: fx
        class(pftc_match_device), allocatable         :: device
        type(pftc_planted_spec) :: spec
        type(gpu_device)        :: gpu
        type(gpu_budget),  target      :: budget
        type(gpu_traffic), target      :: traffic
        character(len=:),  allocatable :: message
        integer :: status
        write(*,'(A)') 'test_gpu_match_ring_refusal'
        call traffic%new
        if( .not. gpu_here(gpu, 'the matching device') ) return
        spec        = match_spec(330., 680, 680, 1, 'no  ')
        spec%nspace = 6
        spec%nptcls = 6
        allocate(fx)
        call fx%new(spec, 1)
        call assert_true(fx%calc%get_nrots() > 2040, 'the fixture''s ring is larger than the kernels hold')
        call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1, gpu%shares_host_memory())
        call make_pftc_match_device(budget, traffic, device, status, message)
        call assert_int(0, status, 'the factory makes the device')
        if( status == 0 )then
            call fx%calc%adopt_matcher(device)
            call fx%calc%load_matcher(6, [1, 2, 3, 4, 5, 6], 6, 1, 4, 4, fx%p%shift_sigma / fx%p%smpd, 3. * fx%p%shift_sigma / fx%p%smpd, status, message)
            call assert_true(status /= 0, 'a ring of more than 2,040 rotations is refused at the load')
            if( status /= 0 ) call assert_true(index(message, 'rotations') > 0, 'the refusal names the rotations')
            call fx%calc%drop_matcher
        endif
        call budget%kill
        call gpu%kill
        call fx%kill
        deallocate(fx)
    end subroutine test_gpu_match_ring_refusal

    ! the contract's fixture: the smallest planted calculator a pass loads and matches on, since the contract reads
    ! the device's states and stops, not the pass's numbers
    function contract_spec() result( spec )
        type(pftc_planted_spec) :: spec
        spec%msk_crop = 18.
        spec%box_crop = 40
        spec%box      = 48
        spec%nstates  = 1
        spec%ctf      = 'yes '
        spec%kfromto  = [2, 8]
        spec%nspace   = 4
        spec%nptcls   = 2
    end function contract_spec

    ! a planted calculator for the matching device: a band wide enough for a centring lattice
    function match_spec( msk_crop, box_crop, box, nstates, ctf ) result( spec )
        real,             intent(in) :: msk_crop
        integer,          intent(in) :: box_crop, box, nstates
        character(len=4), intent(in) :: ctf
        type(pftc_planted_spec) :: spec
        spec%msk_crop = msk_crop
        spec%box_crop = box_crop
        spec%box      = box
        spec%nstates  = nstates
        spec%ctf      = ctf
        spec%kfromto  = [2, 24]
        spec%nspace   = 24
        spec%nptcls   = 12
    end function match_spec

    ! One planted calculator matched on the stand-in (with ref_plant planted in its reference) and on the GPU device
    ! (with port_plant planted at its load): a third of the particles on the window, a third on the disk under the
    ! prior, a third centred first. l_ran is false where this process cannot use a GPU or the device refused
    subroutine run_gpu_match( spec, form, ref_plant, port_plant, agree, l_ran, over_tile )
        type(pftc_planted_spec), intent(in)  :: spec
        integer,                 intent(in)  :: form, ref_plant, port_plant
        type(match_agreement),   intent(out) :: agree
        logical,                 intent(out) :: l_ran
        real(dp),                intent(out) :: over_tile ! MLX's peak less the resident bytes over the budget's work share
        integer,                  parameter           :: PROJS_NS = 4
        class(pftc_planted),      allocatable, target :: fx
        class(match_record),      allocatable         :: rec_gpu, rec_host
        class(pftc_match_device), allocatable         :: device, wrapped
        type(pftc_shift_lattice) :: centring
        type(gpu_device)         :: gpu
        type(gpu_budget),  target :: budget
        type(gpu_traffic), target :: traffic
        type(rnd_key) :: scope
        character(len=:), allocatable :: message
        integer,          allocatable :: kinds(:), irefs(:)
        real(dp),         allocatable :: priors(:), temps(:)
        logical,          allocatable :: norow(:,:)
        real    :: sigma_px, radius_disk
        integer :: status, i, r, l, nrefs, nper, nrefine
        l_ran     = .false.
        over_tile = 0._dp
        call traffic%new
        if( .not. gpu_here(gpu, 'the matching device') ) return
        allocate(fx, rec_gpu, rec_host)
        call fx%new(spec, 1)
        scope = rnd_scope_key(20261217_int64, RND_PROG_REFINE3D, RND_PASS_ALIGN, 1)
        call fx%calc%set_rnd_scope(scope)
        nrefs       = spec%nspace * spec%nstates
        nper        = PROJS_NS
        if( spec%nstates > 1 ) nper = min(spec%nspace, (PROJS_NS + spec%nstates - 1) / spec%nstates)
        nrefine    = PROJS_NS
        if( form == MATCH_FORM_ROWS .or. form == MATCH_FORM_ROWS_PLANT )then
            nper     = 0
            nrefine = 0
        endif
        ! a third of the directions of every state without a row for a particle, another third for the next
        allocate(norow(nrefs,spec%nptcls), source=.false.)
        if( form == MATCH_FORM_NOROW .or. form == MATCH_FORM_NOROW_PLANT )then
            do i = 1, spec%nptcls
                do r = 1, nrefs
                    norow(r,i) = mod(mod(r - 1, spec%nspace) + i, 3) == 0
                enddo
            enddo
        endif
        irefs       = [(i, i=1,nrefs)]
        sigma_px    = fx%p%shift_sigma / fx%p%smpd
        radius_disk = min(3. * sigma_px, 0.5 * real(spec%box) - 1.)
        allocate(kinds(spec%nptcls), priors(spec%nptcls), temps(spec%nptcls))
        ! the stand-in first: the load makes the pass's lattices
        allocate(pftc_match_device_host :: device)
        select type( d => device )
            type is( pftc_match_device_host )
                call d%new(fx%calc, .false.)
                call d%set_ref_plant(ref_plant)
        end select
        call fx%calc%adopt_matcher(device)
        call fx%calc%load_matcher(nrefs, irefs, spec%nspace, spec%nstates, nper, nrefine, sigma_px, radius_disk, status, message)
        call assert_int(0, status, 'the stand-in takes the pass')
        centring = fx%calc%match_lattice(PFTC_MAP_CENTRING)
        do i = 1, spec%nptcls
            kinds(i)  = 1 + mod((i - 1) / 2, 3)
            if( kinds(i) == PFTC_MAP_CENTRED .and. centring%nsh < 1 ) kinds(i) = PFTC_MAP_DISK
            priors(i) = merge(0.d0, 1.d0 / (2.d0 * real(sigma_px, dp)**2), kinds(i) == PFTC_MAP_WINDOW)
            if( form == MATCH_FORM_ROWS .or. form == MATCH_FORM_ROWS_PLANT )then
                kinds(i)  = 0
                priors(i) = 0.d0
            endif
            temps(i)  = real(fx%calc%ptcl_posterior_temp(i), dp) / real(fx%p%prob_beta, dp)
        enddo
        if( form == MATCH_FORM_NOROW_PLANT )then
            call rec_host%run(fx%calc, nrefs, spec%nstates, nper * spec%nstates, kinds, priors)
        else
            call rec_host%run(fx%calc, nrefs, spec%nstates, nper * spec%nstates, kinds, priors, norow)
        endif
        if( form == MATCH_FORM_ROWS_PLANT ) rec_host%lows = rec_host%dists
        call fx%calc%drop_matcher
        call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1, gpu%shares_host_memory())
        call make_pftc_match_device(budget, traffic, device, status, message)
        if( status == 0 )then
            if( port_plant /= MATCH_PLANT_NONE )then
                allocate(pftc_match_device_plant :: wrapped)
                select type( w => wrapped )
                    type is( pftc_match_device_plant )
                        call w%new(device, port_plant, real(spec%box_crop) / real(spec%box))
                end select
                call move_alloc(wrapped, device)
            endif
            call fx%calc%adopt_matcher(device)
            call fx%calc%load_matcher(nrefs, irefs, spec%nspace, spec%nstates, nper, nrefine, sigma_px, radius_disk, status, message)
        endif
        if( status == 0 )then
            call rec_gpu%run(fx%calc, nrefs, spec%nstates, nper * spec%nstates, kinds, priors, norow)
            call compare_match_records(rec_gpu, rec_host, temps, agree)
            ! a refined pair without a row counts with the pairs that have a row on one side only
            do i = 1, spec%nptcls
                do l = 1, size(rec_gpu%pairs,2)
                    r = nint(rec_gpu%pairs(PFTC_PAIR_REF,l,i))
                    if( r >= 1 .and. r <= nrefs )then
                        if( norow(r,i) ) agree%norow = agree%norow + 1
                    endif
                enddo
            enddo
            over_tile = real(traffic%peak_bytes() - budget%resident_bytes(), dp) / real(budget%work_bytes(), dp)
            l_ran     = .true.
        else
            write(*,'(A)') '    the GPU matching device is not used: '//message
            call assert_int(0, status, 'the GPU matching device takes the pass')
        endif
        call fx%calc%drop_matcher
        call budget%kill
        call gpu%kill
        call fx%kill
        deallocate(fx, rec_gpu, rec_host, kinds, priors, temps, irefs, norow)
    end subroutine run_gpu_match

    ! the device's stages within their bounds of the reference
    subroutine test_gpu_match( spec, label, form )
        type(pftc_planted_spec), intent(in) :: spec
        character(len=*),        intent(in) :: label
        integer,                 intent(in) :: form
        type(match_agreement) :: agree
        real(dp)              :: over_tile
        logical               :: l_ran
        write(*,'(A)') 'test_gpu_match: '//label
        call run_gpu_match(spec, form, PFTC_REF_PLANT_NONE, MATCH_PLANT_NONE, agree, l_ran, over_tile)
        if( .not. l_ran ) return
        write(*,'(A,I0,A,I0,A,2(1X,ES9.2),A,I0)') '    rows ', agree%npairs, ', other draws ', agree%nchanged, '; drawn loss rms, max (nats)',&
            &agree%rows_rms, agree%rows_max, '; particles of another pool ', agree%npool
        write(*,'(A,I0,A,I0,A,I0,A,I0,A,2(1X,ES9.2))') '    refined ', agree%nrefined, ', not by the reference ', agree%nmissing,&
            &', other mode ', agree%nnode, ', other rotation ', agree%nrot, '; screen loss, width (px)', agree%screen_max, agree%width_max
        write(*,'(A,3(1X,ES9.2),A,F6.3)') '    fitted loss rms, max (nats), shift (px)', agree%fit_rms, agree%fit_max, agree%shift_max,&
            &'; peak less resident over the work share ', over_tile
        write(*,'(A,I0,A,ES9.2)') '    pairs with a row on one side only, or refined without one ', agree%norow,&
            &'; least losses, largest difference (nats) ', agree%lows_max
        call assert_true(agree%npairs > 0 .and. (agree%nrefined > 0 .or. form == MATCH_FORM_ROWS),&
            &'rows were drawn and pairs refined on the GPU; '//label)
        if( form == MATCH_FORM_ROWS ) call assert_int(0, agree%nrefined, 'a pass of rows alone refines no pair; '//label)
        call assert_int(0, agree%norow, 'a pair without a row has none on the GPU, and is not refined; '//label)
        call assert_true(agree%lows_max <= LOWS_MAX_NATS, 'rows alone: a pair''s least loss is the reference''s within its bound; '//label)
        call assert_true(agree%rows_rms <= ROWS_RMS_NATS, 'rows: the drawn losses are the reference''s within their bound; '//label)
        call assert_true(10000 * (agree%nchanged - CHANGED_SMALL) <= CHANGED_PER_10000 * (agree%npairs + agree%nchanged),&
            &'rows: the draws are the reference''s but for the changed-draw rule; '//label)
        call assert_true(agree%npool <= POOL_SMALL, 'pool: its sizes are the reference''s; '//label)
        call assert_true(agree%nmissing + agree%nnode <= SCREEN_SMALL,&
            &'screen: the refined pairs and their modes are the reference''s; '//label)
        call assert_true(agree%screen_max <= SCREEN_LOSS_TOL .and. agree%width_max <= SCREEN_WIDTH_TOL,&
            &'screen: a mode''s loss and width are the reference''s within their bounds; '//label)
        call assert_true(agree%nrot <= SCREEN_SMALL .and. agree%fit_rms <= FIT_RMS_NATS .and. agree%shift_max <= FIT_SHIFT_TOL,&
            &'fit: its rotation, loss and shift are the reference''s within their bounds; '//label)
        call assert_true(over_tile <= 1._dp, 'MLX''s peak less the resident bytes is within the budget''s work share; '//label)
    end subroutine test_gpu_match

    ! Each planted error turns the comparison of its stage red: in the reference the other half's noise weights
    ! (rows) and two rotations left out of the screen (at a rotation count that is no multiple of eight); at the
    ! device's load the cut-off from the uncropped box (rows), a doubled lattice spacing (screen) and a shift not
    ! scaled to the crop (screen and fit); in the stand-in's record every pair scored where some get no row, and the
    ! drawn loss in place of the least
    subroutine test_gpu_match_plants()
        type(match_agreement) :: agree
        real(dp)              :: over_tile
        logical               :: l_ran
        write(*,'(A)') 'test_gpu_match_plants'
        call run_gpu_match(match_spec(36., 80, 96, 1, 'yes '), MATCH_FORM_ALL, PFTC_REF_PLANT_OTHER_HALF_WEIGHTS, MATCH_PLANT_NONE, agree, l_ran, over_tile)
        if( .not. l_ran ) return
        call assert_true(agree%rows_rms > ROWS_RMS_NATS, 'the other half''s noise weights put the rows outside their bound')
        call run_gpu_match(match_spec(48., 104, 120, 1, 'yes '), MATCH_FORM_ALL, PFTC_REF_PLANT_SCREEN_ROTATIONS, MATCH_PLANT_NONE, agree, l_ran, over_tile)
        call assert_true(agree%nmissing + agree%nnode > SCREEN_SMALL .or. agree%screen_max > SCREEN_LOSS_TOL,&
            &'two rotations left out of the screen change its modes')
        call run_gpu_match(match_spec(36., 80, 160, 1, 'yes '), MATCH_FORM_ALL, PFTC_REF_PLANT_NONE, MATCH_PLANT_CUTOFF, agree, l_ran, over_tile)
        call assert_true(agree%rows_rms > ROWS_RMS_NATS, 'the cut-off from the uncropped box puts the rows outside their bound')
        call run_gpu_match(match_spec(36., 80, 96, 1, 'yes '), MATCH_FORM_ALL, PFTC_REF_PLANT_NONE, MATCH_PLANT_SPACING, agree, l_ran, over_tile)
        call assert_true(agree%nmissing + agree%nnode > SCREEN_SMALL .or. agree%screen_max > SCREEN_LOSS_TOL,&
            &'a doubled lattice spacing changes the screen''s modes')
        call run_gpu_match(match_spec(36., 80, 96, 1, 'yes '), MATCH_FORM_ALL, PFTC_REF_PLANT_NONE, MATCH_PLANT_SHIFT_SCALE, agree, l_ran, over_tile)
        call assert_true(agree%nmissing + agree%nnode > SCREEN_SMALL .or. agree%screen_max > SCREEN_LOSS_TOL .or. agree%fit_rms > FIT_RMS_NATS,&
            &'a shift not scaled to the crop changes the screen and the fit')
        call run_gpu_match(match_spec(36., 80, 96, 1, 'yes '), MATCH_FORM_NOROW_PLANT, PFTC_REF_PLANT_NONE, MATCH_PLANT_NONE, agree, l_ran, over_tile)
        call assert_true(agree%norow > 0, 'pairs scored that get no row are seen')
        call run_gpu_match(match_spec(36., 80, 96, 1, 'yes '), MATCH_FORM_ROWS_PLANT, PFTC_REF_PLANT_NONE, MATCH_PLANT_NONE, agree, l_ran, over_tile)
        call assert_true(agree%lows_max > LOWS_MAX_NATS, 'the drawn loss given as the least puts the least losses outside their bound')
    end subroutine test_gpu_match_plants

    ! A batch whose particles are held on the device matches as the same batch whose terms the host hands over: the
    ! terms made on the device are the host's, the norms come from the powers a shell
    subroutine test_gpu_match_held( spec, label )
        type(pftc_planted_spec), intent(in) :: spec
        character(len=*),        intent(in) :: label
        integer,                  parameter           :: PROJS_NS = 4
        class(pftc_planted),      allocatable, target :: fx
        class(match_record),      allocatable         :: rec_host, rec_held
        class(pftc_match_device), allocatable         :: device
        class(gpu_array),         allocatable         :: hpft, hctf
        type(match_agreement) :: agree
        type(gpu_device)      :: gpu
        type(gpu_budget),  target :: budget
        type(gpu_traffic), target :: traffic
        type(rnd_key) :: scope
        character(len=:), allocatable :: message
        integer,          allocatable :: irefs(:), iptcls(:), kinds(:)
        real(dp),         allocatable :: priors(:), temps(:)
        real,             allocatable :: powers(:,:)
        complex,          allocatable :: pft(:,:)
        real    :: sigma_px, radius_disk
        integer :: status, i, k, nrefs, n, nper, kf(2)
        write(*,'(A)') 'test_gpu_match_held: '//label
        call traffic%new
        if( .not. gpu_here(gpu, 'the match of held particles') ) return
        allocate(fx, rec_host, rec_held)
        call fx%new(spec, 1)
        scope = rnd_scope_key(20261217_int64, RND_PROG_REFINE3D, RND_PASS_ALIGN, 1)
        call fx%calc%set_rnd_scope(scope)
        nrefs       = spec%nspace * spec%nstates
        n           = spec%nptcls
        nper        = min(spec%nspace, (PROJS_NS + spec%nstates - 1) / spec%nstates)
        irefs       = [(i, i=1,nrefs)]
        iptcls      = [(i, i=1,n)]
        sigma_px    = fx%p%shift_sigma / fx%p%smpd
        radius_disk = min(3. * sigma_px, 0.5 * real(spec%box) - 1.)
        kf          = fx%calc%get_kfromto()
        call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1, gpu%shares_host_memory())
        call make_pftc_match_device(budget, traffic, device, status, message)
        call assert_int(0, status, 'the matching device is made; '//label)
        if( status /= 0 ) return
        call fx%calc%adopt_matcher(device)
        call fx%calc%load_matcher(nrefs, irefs, spec%nspace, spec%nstates, nper, PROJS_NS, sigma_px, radius_disk, status, message)
        call assert_int(0, status, 'the matching device takes the pass; '//label)
        if( status /= 0 ) return
        allocate(kinds(n), priors(n), temps(n), powers(kf(2)-kf(1)+1,n), pft(fx%calc%get_pftsz(),kf(1):kf(2)))
        kinds  = PFTC_MAP_WINDOW
        priors = 0.d0
        do i = 1, n
            temps(i) = real(fx%calc%ptcl_posterior_temp(i), dp) / real(fx%p%prob_beta, dp)
            call fx%calc%get_ptcl_pft(i, pft)
            do k = kf(1), kf(2)
                powers(k-kf(1)+1,i) = sum(real(pft(:,k) * conjg(pft(:,k))))
            enddo
        enddo
        ! the host hands the terms over; then the same particles held, their norms from the powers
        call rec_host%run(fx%calc, nrefs, spec%nstates, nper * spec%nstates, kinds, priors)
        call fx%calc%match_hold(n, iptcls, hpft, hctf)
        call fx%calc%set_ptcls_held(n, iptcls, powers, hpft, hctf, kf(2) - kf(1) + 1)
        call rec_held%run(fx%calc, nrefs, spec%nstates, nper * spec%nstates, kinds, priors)
        call compare_match_records(rec_held, rec_host, temps, agree)
        write(*,'(A,I0,A,I0,A,2(1X,ES9.2),A,I0,A,I0,A,I0)') '    rows ', agree%npairs, ', other draws ', agree%nchanged,&
            &'; drawn loss rms, max (nats)', agree%rows_rms, agree%rows_max, '; particles of another pool ', agree%npool,&
            &'; refined ', agree%nrefined, ', not by the other ', agree%nmissing
        call assert_true(agree%npairs > 0 .and. agree%nrefined > 0, 'held particles are matched and refined; '//label)
        call assert_true(agree%rows_rms <= HELD_ROWS_NATS .and. 10000 * (agree%nchanged - CHANGED_SMALL) <= CHANGED_PER_10000 * (agree%npairs + agree%nchanged) .and.&
            &agree%npool == 0 .and. agree%nmissing == 0, 'held particles match as the same particles handed over; '//label)
        call hpft%kill
        call hctf%kill
        call fx%calc%drop_matcher
        call budget%kill
        call traffic%kill
        call fx%kill
    end subroutine test_gpu_match_held

    ! The residuals a shell of poses on grid rotations, of particles held on the device: against the reference in
    ! double at the same pose, and against the host's. Planted: the reference one rotation off must show
    subroutine test_gpu_residuals( spec, label )
        type(pftc_planted_spec), intent(in) :: spec
        character(len=*),        intent(in) :: label
        class(pftc_planted),      allocatable, target :: fx
        class(pftc_match_device), allocatable         :: device
        class(gpu_array),         allocatable         :: hpft, hctf
        type(pftc_reference) :: ref
        type(gpu_device)     :: gpu
        type(gpu_budget),  target :: budget
        type(gpu_traffic), target :: traffic
        type(rnd_key) :: scope
        character(len=:), allocatable :: message
        integer,          allocatable :: irefs(:), slots(:), iptcls(:), prefs(:), irots(:)
        real,             allocatable :: shifts(:,:), resid(:,:), host(:)
        real(dp),         allocatable :: sig(:)
        real(dp) :: num, den, worst, worst_host, worst_plant, hn, hd
        real     :: sigma_px, radius_disk
        integer  :: status, i, nrefs, n, kf(2), nrots, iplant
        write(*,'(A)') 'test_gpu_residuals: '//label
        call traffic%new
        if( .not. gpu_here(gpu, 'the residuals on the device') ) return
        allocate(fx)
        call fx%new(spec, 1)
        scope = rnd_scope_key(20261217_int64, RND_PROG_REFINE3D, RND_PASS_ALIGN, 1)
        call fx%calc%set_rnd_scope(scope)
        nrefs       = spec%nspace * spec%nstates
        n           = spec%nptcls
        irefs       = [(i, i=1,nrefs)]
        sigma_px    = fx%p%shift_sigma / fx%p%smpd
        radius_disk = min(3. * sigma_px, 0.5 * real(spec%box) - 1.)
        kf          = fx%calc%get_kfromto()
        nrots       = fx%calc%get_nrots()
        call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1, gpu%shares_host_memory())
        call make_pftc_match_device(budget, traffic, device, status, message)
        call assert_int(0, status, 'the matching device is made; '//label)
        if( status /= 0 ) return
        call fx%calc%adopt_matcher(device)
        call fx%calc%load_matcher(nrefs, irefs, spec%nspace, spec%nstates, 0, 0, sigma_px, radius_disk, status, message)
        call assert_int(0, status, 'the matching device takes the pass; '//label)
        if( status /= 0 ) return
        ! every particle held, each at a pose of its own: a reference, a grid rotation, a shift of the reference
        allocate(slots(n), iptcls(n), prefs(n), irots(n), shifts(2,n), resid(kf(1):kf(2),n), host(kf(1):kf(2)), sig(kf(1):kf(2)))
        do i = 1, n
            slots(i)    = i
            iptcls(i)   = i
            prefs(i)    = 1 + modulo(7 * i, nrefs)
            irots(i)    = 1 + modulo(31 * i, nrots)
            shifts(:,i) = [0.37 * real(modulo(i, 5) - 2), -0.21 * real(modulo(i, 7) - 3)]
        enddo
        call fx%calc%match_hold(n, iptcls, hpft, hctf)
        call fx%calc%match_residuals(hpft, hctf, kf(2) - kf(1) + 1, n, slots, iptcls, prefs, irots, shifts, resid)
        call ref%new(fx%calc, fx%sigma2, spec%box)
        worst       = 0._dp
        worst_host  = 0._dp
        worst_plant = huge(worst_plant)
        do iplant = 0, 1
            if( iplant == 1 ) call ref%set_plant(PFTC_REF_PLANT_ROTATION_OFF)
            do i = 1, n
                call ref%residual(prefs(i), i, irots(i), real(shifts(:,i), dp), sig)
                num = sum((real(resid(:,i), dp) - sig)**2)
                den = sum(sig**2)
                if( iplant == 0 )then
                    worst = max(worst, sqrt(num / den))
                    call fx%calc%gen_sigma_contrib(prefs(i), i, shifts(:,i), irots(i), host)
                    hn = sum((real(host, dp) - sig)**2)
                    hd = sum(sig**2)
                    worst_host = max(worst_host, sqrt(hn / hd))
                else
                    worst_plant = min(worst_plant, sqrt(num / den))
                endif
            enddo
        enddo
        write(*,'(A,3(1X,ES9.2))') '    residual a particle, relative rms: device against the reference, host against it, least with the rotation off:',&
            &worst, worst_host, worst_plant
        call assert_true(worst <= RESID_TOL, 'the device''s residuals are the reference''s at the same pose; '//label)
        call assert_true(worst_plant > 30._dp * RESID_TOL, 'a residual one rotation off is seen; '//label)
        call hpft%kill
        call hctf%kill
        call ref%kill
        call fx%calc%drop_matcher
        call budget%kill
        call traffic%kill
        call fx%kill
    end subroutine test_gpu_residuals

    ! whether the GPU's tests run here: a build with MLX on a node whose GPU this process can use
    logical function gpu_here( gpu, what )
        type(gpu_device), intent(inout) :: gpu
        character(len=*), intent(in)    :: what
        gpu_here = .false.
        if( .not. gpu_route_built() )then
            write(*,'(A)') what//': skipped, built without MLX'
            return
        endif
        call gpu%new
        gpu_here = gpu%is_usable()
        if( .not. gpu_here ) write(*,'(A)') what//': skipped, '//gpu%why_not()
    end function gpu_here

end module simple_polarft_mlx_tester
