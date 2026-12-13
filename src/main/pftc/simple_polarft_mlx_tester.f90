!@descr: unit tests of the polar calculator's device: its lifecycle behind the port, on the host stand-in and on the GPU
! Host code: the GPU device comes from the calculator's factory and memory is read through the traffic, so the
! tester builds without MLX, where the GPU's tests report that they were skipped.
module simple_polarft_mlx_tester
use, intrinsic :: iso_fortran_env,        only: int64
use, intrinsic :: ieee_arithmetic,        only: ieee_value, ieee_quiet_nan, ieee_is_finite
use simple_defs,                          only: sp
use simple_cmdline,                       only: cmdline
use simple_compute_route,                 only: gpu_route_built
use simple_forked_process,                only: forked_process, FORK_STATUS_FAILED, FORK_STATUS_STOPPED
use simple_gpu_budget,                    only: gpu_budget
use simple_gpu_device,                    only: gpu_device
use simple_gpu_traffic,                   only: gpu_traffic, GPU_SENT_REFS, GPU_SENT_PTCLS, GPU_SENT_VARIATES, GPU_FETCHED_DENSE,&
    &GPU_FETCHED_JOINT_INPL_SCREEN
use simple_parameters,                    only: parameters
use simple_pftc_device,                   only: pftc_device, pftc_tile
use simple_pftc_device_factory,           only: make_pftc_device
use simple_polarft_calc,                  only: polarft_calc
use simple_polar_matching_bench,          only: polar_matching_bench, PMB_ROUTE_3D_DENSE, PMB_DEVICE_GPU
use simple_rnd,                           only: rnd_key, rnd_scope_key, RND_PROG_REFINE3D, RND_PASS_ALIGN
use simple_string,                        only: string
use simple_test_pftc_host_device_fixture, only: pftc_device_host, make_random_pftc, kill_random_pftc, &
    &set_host_tile_capacity, device_rows_agreement, compare_device_rows, device_joint_inpl_screen_agreement
use simple_test_utils,                    only: assert_true, assert_false, assert_int, assert_char
implicit none
private
public :: run_all_polarft_mlx_tests, run_all_polarft_mlx_joint_inpl_screen_tests

integer,        parameter :: NREFS = 6, NPTCLS = 4
! both halves of NREFS references in one tile of 250: 2 x 4 bytes x 4 nk x 500 x (pftsz + 1), nk 9, pftsz 16
integer(int64), parameter :: REF_TILE_BYTES = 2448000_int64

! the scenarios of the device's contract a child runs
integer,          parameter :: SCENARIO_LIFECYCLE        = 1 !< adopts, loads and kills as the pass does: it ends normally
integer,          parameter :: SCENARIO_LATE_ADOPTION    = 2 !< adopts a stand-in device after the references are memoised: it stops
integer,          parameter :: SCENARIO_REQUIRED_REFUSAL = 3 !< its required stand-in device refuses the references: it stops
integer,          parameter :: SCENARIO_STALE_TILE       = 4 !< submits a tile opened before the references were memoised again: it stops
integer,          parameter :: SCENARIO_UNSUBMITTED_TILE = 5 !< collects a tile whose rows were never submitted: it stops
integer,          parameter :: SCENARIO_FOREIGN_TILE     = 6 !< submits a tile another calculator's device opened: it stops
integer,          parameter :: SCENARIO_TEARDOWN_TILE    = 7 !< submits a tile opened before the calculator was killed and made again: it stops
! the joint in-plane screen's harness on the GPU: its directions, particles, team and candidate pool, and the bounds of the joint in-plane screen's acceptance
integer,          parameter :: JOINT_INPL_SCREEN_NSPACE = 40, JOINT_INPL_SCREEN_NPTCLS = 24, JOINT_INPL_SCREEN_NTHR = 4, JOINT_INPL_SCREEN_NCANDIDATES = 12
double precision, parameter :: JOINT_INPL_SCREEN_LOSS_TOL = 2.d-6, JOINT_INPL_SCREEN_SDEV_TOL = 1.d-3

!> one scenario of the device's contract in a process of its own: all but the first must stop, and a stop here
!! would end the tester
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
        call test_host_tile()
        call test_stops()
        call test_factory_without_gpu_build()
        call test_gpu_lifecycle()
        call test_gpu_refusal()
        call test_gpu_rows()
        call test_gpu_small_budget()
    end subroutine run_all_polarft_mlx_tests

    !> a stand-in device behind the calculator's port, refusing its loads or not
    subroutine host_device( calc, refuse, device )
        class(polarft_calc), target,      intent(in)  :: calc
        logical,                          intent(in)  :: refuse
        class(pftc_device),  allocatable, intent(out) :: device
        allocate(pftc_device_host :: device)
        select type( d => device )
            type is( pftc_device_host )
                call d%new(calc, refuse)
        end select
    end subroutine host_device

    !> The lifecycle on the stand-in, twice: the calculator takes the device, memoize_refs loads it (again at every
    !! memoisation), kill releases it; without a device the calculator is on the CPU route
    subroutine test_host_lifecycle()
        class(parameters),   allocatable         :: p
        class(polarft_calc), allocatable, target :: calc
        class(pftc_device),  allocatable         :: device
        integer :: irep
        write(*,'(A)') 'test_host_lifecycle'
        allocate(p, calc)
        do irep = 1, 2
            call make_random_pftc(p, calc, NREFS, NPTCLS, 1)
            call assert_false(calc%on_device(), 'a new calculator holds no device')
            call assert_char('no device', calc%describe_device(), 'and says so')
            call host_device(calc, .false., device)
            call calc%adopt_device(device, .true.)
            call assert_false(allocated(device), 'the calculator takes the device given')
            call assert_true(calc%on_device(), 'the calculator holding a device is on the device route')
            call assert_char('host stand-in, 0 load(s), 0 references', calc%describe_device(), 'adoption loads nothing')
            call calc%memoize_refs
            call assert_char('host stand-in, 1 load(s), 6 references', calc%describe_device(), 'memoize_refs loads the device')
            call calc%memoize_refs
            call assert_char('host stand-in, 2 load(s), 6 references', calc%describe_device(), 'references memoised again are loaded again')
            call kill_random_pftc(calc)
            call assert_false(calc%on_device(), 'kill releases the device')
        end do
        deallocate(p, calc)
    end subroutine test_host_lifecycle

    !> a device that is not required and refuses the references is dropped: the calculator is on the CPU route
    subroutine test_host_refusal()
        class(parameters),   allocatable         :: p
        class(polarft_calc), allocatable, target :: calc
        class(pftc_device),  allocatable         :: device
        write(*,'(A)') 'test_host_refusal'
        allocate(p, calc)
        call make_random_pftc(p, calc, NREFS, NPTCLS, 1)
        call host_device(calc, .true., device)
        call calc%adopt_device(device, .false.)
        call assert_true(calc%on_device(), 'the refusing device is held until the load')
        call calc%memoize_refs
        call assert_false(calc%on_device(), 'a refused load leaves the calculator without a device')
        call kill_random_pftc(calc)
        deallocate(p, calc)
    end subroutine test_host_refusal

    !> The device's contract, a scenario a process of its own: the lifecycle in its order ends normally, and the six
    !! breaches stop (adoption after memoize_refs, a required device that refuses the references, a tile submitted
    !! against older references, collected before its submit, opened by another calculator's device, or opened
    !! before the calculator was killed and made again)
    subroutine test_stops()
        integer,           parameter :: NSCENARIOS = 7
        integer,           parameter :: SCENARIOS(NSCENARIOS) = [SCENARIO_LIFECYCLE, SCENARIO_LATE_ADOPTION,&
            &SCENARIO_REQUIRED_REFUSAL, SCENARIO_STALE_TILE, SCENARIO_UNSUBMITTED_TILE, SCENARIO_FOREIGN_TILE,&
            &SCENARIO_TEARDOWN_TILE]
        integer,           parameter :: EXPECTED(NSCENARIOS) = [FORK_STATUS_STOPPED, FORK_STATUS_FAILED,&
            &FORK_STATUS_FAILED, FORK_STATUS_FAILED, FORK_STATUS_FAILED, FORK_STATUS_FAILED, FORK_STATUS_FAILED]
        character(len=21), parameter :: NAMES(NSCENARIOS) = [character(len=21) :: 'PFTC_DEVICE_LIFECYCLE',&
            &'PFTC_DEVICE_LATE', 'PFTC_DEVICE_REQUIRED', 'PFTC_TILE_STALE', 'PFTC_TILE_UNSUBMITTED', 'PFTC_TILE_FOREIGN',&
            &'PFTC_TILE_TEARDOWN']
        character(len=64), parameter :: SAYS(NSCENARIOS) = [character(len=64) ::&
            &'the lifecycle in its order ends normally',&
            &'adoption after memoize_refs stops',&
            &'a required device that refuses the references stops',&
            &'a tile opened against older references stops at its submit',&
            &'a tile collected before its submit stops',&
            &'a tile of another calculator''s device stops at its submit',&
            &'a tile opened before the calculator was made again stops']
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

    !> the calculator scored and ready for a tile: the references and particles memoised, the weights, the draws' scope
    subroutine ready_to_score( calc, scope )
        class(polarft_calc), intent(inout) :: calc
        type(rnd_key),       intent(out)   :: scope
        call calc%memoize_refs
        call calc%memoize_ptcls
        call calc%memoize_sigma2_weights
        scope = rnd_scope_key(20261208_int64, RND_PROG_REFINE3D, RND_PASS_ALIGN, 1)
        call calc%set_rnd_scope(scope)
    end subroutine ready_to_score

    !> the particles of one half of the fixture calculator (odd indices are even-half particles)
    function half_particles( nptcls, l_even ) result( iptcls )
        integer, intent(in) :: nptcls
        logical, intent(in) :: l_even
        integer, allocatable :: iptcls(:)
        integer :: i
        iptcls = pack([(i, i=1,nptcls)], [(mod(i,2) == 1, i=1,nptcls)] .eqv. l_even)
    end function half_particles

    !> The tile calls on the stand-in: the calculator gathers a tile's labels, the port's tile answers with the
    !! block kernel, and the rows are score_block_posterior's bit for bit at tile sizes of 1, 7 and the whole half
    subroutine test_host_tile()
        integer,             parameter           :: NR = 40, NP = 46, SIZES(3) = [1, 7, 23]
        class(parameters),   allocatable         :: p
        class(polarft_calc), allocatable, target :: calc
        class(pftc_device),  allocatable         :: device
        type(device_rows_agreement) :: agree
        type(rnd_key)               :: scope
        integer,  allocatable :: iptcls(:), di(:,:)
        real(sp), allocatable :: dd(:,:), dm(:,:)
        integer :: isz, ih, i
        write(*,'(A)') 'test_host_tile'
        allocate(p, calc)
        call make_random_pftc(p, calc, NR, NP, 1)
        call host_device(calc, .false., device)
        call calc%adopt_device(device, .true.)
        call ready_to_score(calc, scope)
        call set_host_tile_capacity(7)
        call assert_int(7, calc%tile_capacity(), 'the calculator asks its device for the tile''s capacity')
        do ih = 1, 2
            iptcls = half_particles(NP, ih == 1)
            allocate(dd(NR,size(iptcls)), dm(NR,size(iptcls)), di(NR,size(iptcls)))
            do isz = 1, size(SIZES)
                call compare_device_rows(calc, scope, ih == 1, size(iptcls), iptcls, NR, [(i, i=1,NR)], SIZES(isz), agree, dd, di, dm)
                call assert_true(agree%npairs == NR * size(iptcls) .and. agree%nchanged == 0 .and. agree%nkind == 0 .and.&
                    &agree%max_rel == 0.d0, 'the stand-in''s tile gives the block kernel''s rows bit for bit')
            end do
            deallocate(dd, dm, di, iptcls)
        end do
        call kill_random_pftc(calc)
        deallocate(p, calc)
    end subroutine test_host_tile

    !> The child's scenario, each with its own order of the calls; the calculator is the fixture's
    subroutine run_scenario( self, cline )
        class(pftc_contract_child), intent(inout) :: self
        class(cmdline),             intent(inout) :: cline
        class(parameters),   allocatable         :: p, p_other
        class(polarft_calc), allocatable, target :: calc, other
        class(pftc_device),  allocatable         :: device
        class(pftc_tile),    allocatable         :: tile
        type(rnd_key) :: scope
        real(sp)      :: temps(1), dists(NREFS,1), dmins(NREFS,1)
        integer       :: irots(NREFS,1)
        allocate(p, calc)
        call make_random_pftc(p, calc, NREFS, NPTCLS, 1)
        select case( self%scenario )
            case( SCENARIO_LIFECYCLE )
                call host_device(calc, .false., device)
                call calc%adopt_device(device, .true.)
                call calc%memoize_refs
                call kill_random_pftc(calc)
            case( SCENARIO_LATE_ADOPTION )
                call calc%memoize_refs
                call host_device(calc, .false., device)
                call calc%adopt_device(device, .false.)
            case( SCENARIO_REQUIRED_REFUSAL )
                call host_device(calc, .true., device)
                call calc%adopt_device(device, .true.)
                call calc%memoize_refs
            case( SCENARIO_STALE_TILE )
                call host_device(calc, .false., device)
                call calc%adopt_device(device, .true.)
                call ready_to_score(calc, scope)
                call calc%open_tile(.true., tile)
                call calc%memoize_refs
                temps = calc%ptcl_posterior_temp(1)
                call calc%submit_tile_rows(tile, 1, [1], NREFS, [1,2,3,4,5,6], temps)
            case( SCENARIO_UNSUBMITTED_TILE )
                call host_device(calc, .false., device)
                call calc%adopt_device(device, .true.)
                call ready_to_score(calc, scope)
                call calc%open_tile(.true., tile)
                call calc%collect_tile_rows(tile, NREFS, 1, dists, irots, dmins)
            case( SCENARIO_FOREIGN_TILE )
                call host_device(calc, .false., device)
                call calc%adopt_device(device, .true.)
                call ready_to_score(calc, scope)
                call calc%open_tile(.true., tile)
                ! a second calculator with a device of its own, at the same generation
                allocate(p_other, other)
                call make_random_pftc(p_other, other, NREFS, NPTCLS, 1)
                call host_device(other, .false., device)
                call other%adopt_device(device, .true.)
                call ready_to_score(other, scope)
                temps = other%ptcl_posterior_temp(1)
                call other%submit_tile_rows(tile, 1, [1], NREFS, [1,2,3,4,5,6], temps)
            case( SCENARIO_TEARDOWN_TILE )
                call host_device(calc, .false., device)
                call calc%adopt_device(device, .true.)
                call ready_to_score(calc, scope)
                call calc%open_tile(.true., tile)
                ! the calculator made again: its references are at their first generation, as the tile's were
                call kill_random_pftc(calc)
                call make_random_pftc(p, calc, NREFS, NPTCLS, 1)
                call host_device(calc, .false., device)
                call calc%adopt_device(device, .true.)
                call ready_to_score(calc, scope)
                temps = calc%ptcl_posterior_temp(1)
                call calc%submit_tile_rows(tile, 1, [1], NREFS, [1,2,3,4,5,6], temps)
            case default
                error stop 'pftc_contract_child: a scenario it does not know'
        end select
    end subroutine run_scenario

    !> the joint in-plane screen on the GPU: test=gpu_route's suite, too long for the fast gate's entry
    subroutine run_all_polarft_mlx_joint_inpl_screen_tests()
        write(*,'(A)') '**** running all polar calculator device joint in-plane screen tests ****'
        call test_gpu_joint_inpl_screen(1)
        call test_gpu_joint_inpl_screen(2)
        call test_gpu_joint_inpl_screen_kinds()
    end subroutine run_all_polarft_mlx_joint_inpl_screen_tests

    !> The joint in-plane screen on the GPU, nstates states: every particle's candidate pool of JOINT_INPL_SCREEN_NCANDIDATES references screened through the
    !! calculator's device (odd particles on the disk, even ones on the window, every fourth about a centre under the prior) against the host's rows on the same
    !! pairs: a mode's loss within JOINT_INPL_SCREEN_LOSS_TOL of max(1, the loss) and its width within JOINT_INPL_SCREEN_SDEV_TOL pixels,
    !! the same bytes again and in tiles of one particle, MLX's peak less the resident references within the budget's
    !! tile; the changed modes are reported
    subroutine test_gpu_joint_inpl_screen( nstates )
        integer, intent(in) :: nstates
        class(polar_matching_bench), allocatable, target :: bench
        type(device_joint_inpl_screen_agreement) :: agree(2)
        type(gpu_device)                         :: gpu
        logical                                  :: l_repeat(2), l_tile(2)
        double precision                         :: us_host, us_dev
        integer(int64)                           :: over_refs, tile_b
        integer                                  :: ih
        if( .not. gpu_here(gpu, 'test_gpu_joint_inpl_screen') ) return
        call gpu%kill
        write(*,'(A,I0,A)') 'test_gpu_joint_inpl_screen, ', nstates, ' state(s)'
        allocate(bench)
        call bench%new(JOINT_INPL_SCREEN_NSPACE, nstates, JOINT_INPL_SCREEN_NPTCLS, JOINT_INPL_SCREEN_NTHR, .true., .false., .false., 0,&
            &fills_route=PMB_ROUTE_3D_DENSE, device=PMB_DEVICE_GPU)
        call bench%check_device_joint_inpl_screen(JOINT_INPL_SCREEN_NCANDIDATES, 1, agree, l_repeat, l_tile, us_host, us_dev, over_refs, tile_b)
        do ih = 1, 2
            write(*,'(A,I0,A,I0,A,ES10.3,A,ES10.3)') 'GPU joint in-plane screen, pairs ', agree(ih)%npairs, ', modes changed ',&
                &agree(ih)%nmode, ', largest loss difference ', agree(ih)%max_loss, ', width ', agree(ih)%max_sdev
            call assert_true(agree(ih)%npairs > 0, 'the GPU screened pairs of each half')
            call assert_true(agree(ih)%max_loss <= JOINT_INPL_SCREEN_LOSS_TOL, 'the GPU''s modes'' losses are the host''s within 2e-6')
            call assert_true(agree(ih)%max_sdev <= JOINT_INPL_SCREEN_SDEV_TOL, 'the GPU''s widths are the host''s within 1e-3 pixels')
            call assert_true(l_repeat(ih) .and. l_tile(ih), 'the GPU''s joint in-plane screen repeats, in tiles of one particle too')
        end do
        call assert_true(over_refs >= 0_int64 .and. over_refs <= tile_b,&
            &'MLX''s peak less the resident references stays within the budget''s tile')
        call bench%kill
        deallocate(bench)
    end subroutine test_gpu_joint_inpl_screen

    !> The kinds of a joint in-plane screen on the GPU, through the port: of one tile's three pairs, one of a particle with finite
    !! copies against a reference of the second reference tile only, two of a particle whose copies are not finite,
    !! the first comes back with a rotation and a finite loss and the other two without a rotation, which the
    !! calculator turns into the host's stop; what is fetched is the pairs' results, whatever the reference tiles
    subroutine test_gpu_joint_inpl_screen_kinds()
        integer,             parameter           :: NR = 300, NP = 8, NKB = 2
        class(parameters),   allocatable         :: p
        class(polarft_calc), allocatable, target :: calc
        class(pftc_device),  allocatable         :: device
        class(pftc_tile),    allocatable         :: tile
        type(gpu_device) :: gpu
        type(gpu_budget),  target :: budget
        type(gpu_traffic), target :: traffic
        type(rnd_key) :: scope
        character(len=:), allocatable :: message
        complex(sp),      allocatable :: shared(:,:,:), ptcl_ctf(:,:,:), phases(:,:,:,:)
        real(sp),         allocatable :: dists(:,:), dmins(:,:), geo(:,:,:), xys(:,:,:,:)
        integer,          allocatable :: irots(:,:)
        real(sp)       :: sxy(2,3), sloss(3), ssdev(3), temps_r(2)
        integer        :: sirot(3), status, pftsz, i
        integer(int64) :: fetched0
        if( .not. gpu_here(gpu, 'test_gpu_joint_inpl_screen_kinds') ) return
        write(*,'(A)') 'test_gpu_joint_inpl_screen_kinds'
        allocate(p, calc)
        call traffic%new
        call make_random_pftc(p, calc, NR, NP, 1)
        call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1)
        call make_pftc_device(budget, traffic, device, status, message)
        call assert_true(status == 0, 'the factory makes the GPU device')
        if( status == 0 )then
            call calc%adopt_device(device, .true.)
            call ready_to_score(calc, scope)
            pftsz = calc%get_pftsz()
            allocate(dists(NR,2), dmins(NR,2), irots(NR,2), shared(NKB,pftsz+1,2), ptcl_ctf(pftsz,NKB,2), phases(pftsz,NKB,1,1), geo(5,1,1), xys(2,2*pftsz,1,1))
            temps_r = [calc%ptcl_posterior_temp(1), calc%ptcl_posterior_temp(3)]
            call calc%open_tile(.true., tile)
            call calc%submit_tile_rows(tile, 2, [1,3], NR, [(i, i=1,NR)], temps_r)
            call calc%collect_tile_rows(tile, NR, 2, dists, irots, dmins)
            shared(:,:,1) = cmplx(1._sp, 0.5_sp, kind=sp)
            shared(:,:,2) = cmplx(ieee_value(1._sp, ieee_quiet_nan), 0._sp, kind=sp)
            ptcl_ctf(:,:,1) = cmplx(1._sp, 0.5_sp, kind=sp)
            ptcl_ctf(:,:,2) = cmplx(ieee_value(1._sp, ieee_quiet_nan), 0._sp, kind=sp)
            phases = cmplx(1._sp, 0._sp, kind=sp)
            geo = 0._sp
            xys = 0._sp
            fetched0 = traffic%bytes_fetched(GPU_FETCHED_JOINT_INPL_SCREEN)
            call tile%submit_joint_inpl_screen(2, [1,3], [1,1], [1._sp,1._sp], reshape([1.d0,0.d0,1.d0,1.d0,0.d0,1.d0], [3,2]),&
                &reshape([0._sp,0._sp,0._sp,0._sp], [2,2]), 3,&
                &[1,2,2], [260,260,1], NKB, pftsz, shared, ptcl_ctf, [(-2._sp, i=1,NKB)], 1, 1, [1], phases, geo, 2*pftsz, xys)
            call tile%collect_joint_inpl_screen(3, sirot, sxy, sloss, ssdev)
            call assert_true(sirot(1) >= 1 .and. ieee_is_finite(sloss(1)), 'a pair with finite rows has a mode')
            call assert_true(sirot(2) == 0 .and. sirot(3) == 0, 'a pair without a finite loss comes back without a rotation')
            call assert_true(traffic%bytes_fetched(GPU_FETCHED_JOINT_INPL_SCREEN) - fetched0 == 48_int64,&
                &'the joint in-plane screen fetches its pairs'' results and nothing of a reference tile')
            call tile%kill
            deallocate(tile, dists, dmins, irots, shared, ptcl_ctf, phases, geo, xys)
        endif
        call kill_random_pftc(calc)
        call budget%kill
        call gpu%kill
        deallocate(p, calc)
    end subroutine test_gpu_joint_inpl_screen_kinds

    !> a build without MLX: the factory makes no device and says why
    subroutine test_factory_without_gpu_build()
        type(gpu_budget),   target      :: budget
        type(gpu_traffic),  target      :: traffic
        class(pftc_device), allocatable :: device
        character(len=:),   allocatable :: message
        integer :: status
        if( gpu_route_built() ) return
        write(*,'(A)') 'test_factory_without_gpu_build'
        call traffic%new
        call make_pftc_device(budget, traffic, device, status, message)
        call assert_true(status /= 0 .and. .not. allocated(device), 'without MLX the factory makes no device')
        call assert_char('built without MLX', message, 'and says why')
    end subroutine test_factory_without_gpu_build

    !> whether the GPU's tests run here: a build with MLX on a node whose GPU this process can use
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

    !> The lifecycle on the GPU, twice: the factory's device adopted, the references' tiles uploaded at
    !! memoize_refs and counted by the traffic, the device released at kill with MLX's active memory back where
    !! it was
    subroutine test_gpu_lifecycle()
        class(parameters),   allocatable         :: p
        class(polarft_calc), allocatable, target :: calc
        class(pftc_device),  allocatable         :: device
        type(gpu_device) :: gpu
        type(gpu_budget),  target      :: budget
        type(gpu_traffic), target      :: traffic
        character(len=:),  allocatable :: message
        integer(int64) :: mem0
        integer        :: irep, status
        call traffic%new
        if( .not. gpu_here(gpu, 'test_gpu_lifecycle') ) return
        write(*,'(A)') 'test_gpu_lifecycle'
        allocate(p, calc)
        do irep = 1, 2
            call make_random_pftc(p, calc, NREFS, NPTCLS, 1)
            call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1)
            call make_pftc_device(budget, traffic, device, status, message)
            call assert_true(status == 0 .and. allocated(device), 'the factory makes the GPU device')
            if( status /= 0 ) exit
            ! the baseline: MLX's active memory as the device recorded it when it was made, before any upload
            mem0 = traffic%active_bytes()
            call assert_true(mem0 >= 0_int64, 'the device records MLX''s active memory when it is made')
            call calc%adopt_device(device, .false.)
            call assert_true(calc%on_device(), 'the calculator holds the GPU device')
            call calc%memoize_refs
            call assert_true(calc%on_device(), 'the references load on the GPU')
            call assert_true(index(calc%describe_device(), 'MLX device, 6 references a half in 1 tile(s)') == 1, &
                &'the device names what it holds')
            call assert_true(traffic%bytes_sent(GPU_SENT_REFS) == int(irep, int64) * REF_TILE_BYTES, &
                &'the traffic counts the reference tiles'' bytes')
            call assert_true(traffic%active_bytes() - mem0 >= REF_TILE_BYTES, 'the tiles are resident')
            call kill_random_pftc(calc)
            call assert_false(calc%on_device(), 'kill releases the GPU device')
            call assert_int(0, int(traffic%active_bytes() - mem0), 'MLX''s active memory is back at its start (bytes)')
            call budget%kill
        end do
        call assert_true(traffic%calls() > 0_int64, 'the traffic counted the calls into the library')
        call gpu%kill
        deallocate(p, calc)
    end subroutine test_gpu_lifecycle

    !> a load the GPU device refuses (tiles beyond the largest buffer the budget knows of) leaves a calculator that
    !! does not require its device on the CPU route, with nothing left on the GPU
    subroutine test_gpu_refusal()
        class(parameters),   allocatable         :: p
        class(polarft_calc), allocatable, target :: calc
        class(pftc_device),  allocatable         :: device
        type(gpu_device) :: gpu
        type(gpu_budget),  target      :: budget
        type(gpu_traffic), target      :: traffic
        character(len=:),  allocatable :: message
        integer(int64) :: mem0
        integer        :: status
        call traffic%new
        if( .not. gpu_here(gpu, 'test_gpu_refusal') ) return
        write(*,'(A)') 'test_gpu_refusal'
        allocate(p, calc)
        call make_random_pftc(p, calc, NREFS, NPTCLS, 1)
        ! a device whose largest buffer is below one half's tiles
        call budget%new(gpu%memory_bytes(), REF_TILE_BYTES / 4_int64, 1)
        call make_pftc_device(budget, traffic, device, status, message)
        call assert_true(status == 0 .and. allocated(device), 'the factory makes the GPU device')
        if( status == 0 )then
            ! the baseline: MLX's active memory as the device recorded it when it was made
            mem0 = traffic%active_bytes()
            call calc%adopt_device(device, .false.)
            call calc%memoize_refs
            call assert_false(calc%on_device(), 'a refused upload leaves the calculator without a device')
            call assert_true(traffic%bytes_sent(GPU_SENT_REFS) == 0_int64, 'nothing was sent')
            call assert_int(0, int(traffic%active_bytes() - mem0), 'and nothing is left on the GPU (bytes)')
        endif
        call kill_random_pftc(calc)
        call budget%kill
        call gpu%kill
        deallocate(p, calc)
    end subroutine test_gpu_refusal

    !> The dense rows on the GPU against the block kernel's, on random references and particles that cross a
    !! reference tile and an engine tile, both halves, one particle's image not a number: the row minima and the
    !! distances drawn at the same rotation within 2e-6 of the row's largest distance, the changed draws at the rate
    !! of the host's own two kernels, invalid entries invalid on both sides; the same bytes from a
    !! second run and from tiles of another size
    subroutine test_gpu_rows()
        integer,             parameter           :: NR = 300, NP = 180
        class(parameters),   allocatable         :: p
        class(polarft_calc), allocatable, target :: calc
        class(pftc_device),  allocatable         :: device
        type(gpu_device) :: gpu
        type(gpu_budget),  target :: budget
        type(gpu_traffic), target :: traffic
        type(device_rows_agreement) :: agree, again
        type(rnd_key)               :: scope
        character(len=:), allocatable :: message
        complex(sp),      allocatable :: pft(:,:)
        integer,          allocatable :: iptcls(:), di(:,:), di2(:,:)
        real(sp),         allocatable :: dd(:,:), dm(:,:), dd2(:,:), dm2(:,:)
        integer(int64) :: fetched0, fetched_all
        integer        :: status, ih, i, pdim(3), nh
        if( .not. gpu_here(gpu, 'test_gpu_rows') ) return
        write(*,'(A)') 'test_gpu_rows'
        allocate(p, calc)
        call traffic%new
        call make_random_pftc(p, calc, NR, NP, 1)
        ! particle 3's prepared image is not a number: its rows are invalid
        pdim = calc%get_pdim_interp()
        allocate(pft(pdim(1),pdim(2):pdim(3)), source=cmplx(ieee_value(1._sp, ieee_quiet_nan), 0._sp, kind=sp))
        call calc%set_ptcl_pft(3, pft)
        ! particle 5's is so small that its normalisation overflows float32: its distances are not finite
        pft = cmplx(1.e-25_sp, -1.e-25_sp, kind=sp)
        pft(1::2,:) = -pft(1::2,:)
        call calc%set_ptcl_pft(5, pft)
        deallocate(pft)
        call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1)
        call make_pftc_device(budget, traffic, device, status, message)
        call assert_true(status == 0, 'the factory makes the GPU device')
        if( status == 0 )then
            call calc%adopt_device(device, .true.)
            call ready_to_score(calc, scope)
            call calc%memoize_sqsum_ptcl(3)
            call calc%memoize_sqsum_ptcl(5)
            call assert_true(calc%tile_capacity() >= 64, 'the device''s tile holds an engine tile or more')
            do ih = 1, 2
                iptcls = half_particles(NP, ih == 1)
                nh     = size(iptcls)
                allocate(dd(NR,nh), dm(NR,nh), di(NR,nh), dd2(NR,nh), dm2(NR,nh), di2(NR,nh))
                call compare_device_rows(calc, scope, ih == 1, nh, iptcls, NR, [(i, i=1,NR)], nh, agree, dd, di, dm,&
                    &l_control=.true.)
                write(*,'(A,I0,A,I0,A,I0)') '    changed draws: device ', agree%nchanged, ', control ', agree%nchanged_host,&
                    &', pairs ', agree%npairs
                call assert_int(0, agree%nkind, 'invalid rows and entries are invalid on both sides')
                call assert_true(agree%max_rel <= 2.d-6, 'the row minima and the same-rotation distances agree within 2e-6 of the row''s largest')
                call assert_true(agree%draws_within_rate(), 'the changed draws: at most twice the control''s plus two, at most 10 in 10,000 pairs')
                if( ih == 1 ) call assert_true(all(dd(:,2) >= 0.1 * huge(1._sp)), 'the broken particle''s rows are invalid on the device')
                if( ih == 1 ) call assert_true(all(dd(:,3) >= 0.1 * huge(1._sp)) .and. all(dm(:,3) >= 0.1 * huge(1._sp)),&
                    &'distances that are not finite are invalid on the device, drawn and least')
                call compare_device_rows(calc, scope, ih == 1, nh, iptcls, NR, [(i, i=1,NR)], nh, again, dd2, di2, dm2)
                call assert_true(all(dd2 == dd) .and. all(di2 == di) .and. all(dm2 == dm), 'a second run gives the same bytes')
                ! the same pairs in tiles of another size, at other places of their engine tiles
                call compare_device_rows(calc, scope, ih == 1, nh, iptcls, NR, [(i, i=1,NR)], 7, again, dd2, di2, dm2)
                call assert_true(all(dd2 == dd) .and. all(di2 == di) .and. all(dm2 == dm), 'a pair''s row does not depend on its tile')
                deallocate(dd, dm, di, dd2, dm2, di2, iptcls)
            end do
            call assert_true(traffic%bytes_sent(GPU_SENT_PTCLS) > 0_int64 .and. traffic%bytes_sent(GPU_SENT_VARIATES) > 0_int64 .and.&
                &traffic%bytes_fetched(GPU_FETCHED_DENSE) > 0_int64, 'the traffic counts what crossed')
            ! references of the second reference tile only: the first is neither scored nor fetched
            iptcls = half_particles(NP, .true.)
            nh     = size(iptcls)
            allocate(dd(NR,nh), dm(NR,nh), di(NR,nh), dd2(NR-250,nh), dm2(NR-250,nh), di2(NR-250,nh))
            fetched0 = traffic%bytes_fetched(GPU_FETCHED_DENSE)
            call compare_device_rows(calc, scope, .true., nh, iptcls, NR, [(i, i=1,NR)], nh, agree, dd, di, dm)
            fetched_all = traffic%bytes_fetched(GPU_FETCHED_DENSE) - fetched0
            fetched0    = traffic%bytes_fetched(GPU_FETCHED_DENSE)
            call compare_device_rows(calc, scope, .true., nh, iptcls, NR-250, [(i, i=251,NR)], nh, again, dd2, di2, dm2)
            call assert_true(all(dd2 == dd(251:,:)) .and. all(di2 == di(251:,:)) .and. all(dm2 == dm(251:,:)),&
                &'references of one reference tile score as they do among all')
            call assert_true(2_int64 * (traffic%bytes_fetched(GPU_FETCHED_DENSE) - fetched0) == fetched_all,&
                &'a reference tile without a requested reference is not fetched')
            deallocate(dd, dm, di, dd2, dm2, di2, iptcls)
        endif
        call kill_random_pftc(calc)
        call budget%kill
        call gpu%kill
        deallocate(p, calc)
    end subroutine test_gpu_rows

    !> A part whose share of the device leaves its tiles the budget's least: the device scores within it (MLX's
    !! peak above the resident references is at most the budget's tile); at rows too long for one tile of that
    !! budget the load is refused before anything is sent, and the calculator is on the CPU route
    subroutine test_gpu_small_budget()
        integer,             parameter           :: NR = 300, NP = 180
        class(parameters),   allocatable         :: p
        class(polarft_calc), allocatable, target :: calc
        class(pftc_device),  allocatable         :: device
        type(gpu_device) :: gpu
        type(gpu_budget),  target :: budget
        type(gpu_traffic), target :: traffic
        type(device_rows_agreement) :: agree
        type(rnd_key)               :: scope
        character(len=:), allocatable :: message
        integer,          allocatable :: iptcls(:), di(:,:)
        real(sp),         allocatable :: dd(:,:), dm(:,:)
        integer,          parameter   :: NBINS_LONG = 96 !< one tile of rows this long takes more than the least budget
        integer(int64) :: over, mem0
        integer        :: status, i, nh
        if( .not. gpu_here(gpu, 'test_gpu_small_budget') ) return
        write(*,'(A)') 'test_gpu_small_budget'
        allocate(p, calc)
        ! a device of 8 GiB shared by two parts: no share is left beside the runtime's reserve, the tile is the least
        call traffic%new
        call make_random_pftc(p, calc, NR, NP, 1)
        call budget%new(8_int64 * 1024_int64**3, gpu%largest_buffer_bytes(), 2)
        call make_pftc_device(budget, traffic, device, status, message)
        call assert_true(status == 0, 'the factory makes the GPU device')
        if( status == 0 )then
            call calc%adopt_device(device, .false.)
            call ready_to_score(calc, scope)
            call assert_true(calc%on_device(), 'the fixture''s tile fits the least budget')
            if( calc%on_device() )then
                iptcls = half_particles(NP, .true.)
                nh     = size(iptcls)
                allocate(dd(NR,nh), dm(NR,nh), di(NR,nh))
                call compare_device_rows(calc, scope, .true., nh, iptcls, NR, [(i, i=1,NR)], calc%tile_capacity(), agree, dd, di, dm)
                over = traffic%peak_bytes() - budget%resident_bytes() - budget%tile_bytes()
                write(*,'(A,I0,A,I0,A,I0)') '    tile capacity ', calc%tile_capacity(), ', budget''s tile ', budget%tile_bytes(),&
                    &' B, peak above the resident references ', traffic%peak_bytes() - budget%resident_bytes()
                call assert_true(over <= 0_int64, 'MLX''s peak above the resident references is within the least budget''s tile')
                deallocate(dd, dm, di, iptcls)
            endif
        endif
        call kill_random_pftc(calc)
        call budget%kill
        ! the same budget at longer rows: one tile does not fit
        call traffic%new
        call make_random_pftc(p, calc, NREFS, NPTCLS, 1, nbins=NBINS_LONG)
        call budget%new(8_int64 * 1024_int64**3, gpu%largest_buffer_bytes(), 2)
        call make_pftc_device(budget, traffic, device, status, message)
        call assert_true(status == 0, 'the factory makes the GPU device')
        if( status == 0 )then
            mem0 = traffic%active_bytes()
            call calc%adopt_device(device, .false.)
            call calc%memoize_refs
            call assert_false(calc%on_device(), 'a tile beyond the budget is a refused load: the CPU route')
            call assert_true(traffic%bytes_sent(GPU_SENT_REFS) == 0_int64, 'nothing was sent')
            call assert_int(0, int(traffic%active_bytes() - mem0), 'and nothing is left on the GPU (bytes)')
        endif
        call kill_random_pftc(calc)
        call budget%kill
        call gpu%kill
        deallocate(p, calc)
    end subroutine test_gpu_small_budget

end module simple_polarft_mlx_tester
