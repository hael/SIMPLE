!@descr: unit tests of the dense table's fill: the tile fill on the host stand-in against the block fill
! The benchmark's fill harness (synthetic references and particles at production polar sizes, the map path) runs
! the batch pipeline twice: through the block fill, and through the tile fill with the calculator's port
! implemented on the host. Both must give the same table, selection and extras, bit for bit.
module simple_eul_prob_fill_tester
use omp_lib,                              only: omp_get_max_active_levels, omp_set_max_active_levels
use simple_compute_route,                 only: gpu_route_built
use simple_gpu_device,                    only: gpu_device
use simple_polar_matching_bench,          only: polar_matching_bench, pmb_fill_result, compare_fill_results, kill_fill_result, &
    &pmb_fill_closeness, fill_results_closeness, PMB_ROUTE_3D_DENSE, PMB_DEVICE_HOST, PMB_DEVICE_GPU, PMB_NDIFF
use simple_test_pftc_host_device_fixture, only: set_host_tile_capacity, host_tiles_opened, device_joint_inpl_screen_agreement
use simple_test_utils,                    only: assert_true, assert_int
use, intrinsic :: iso_fortran_env,        only: int64
implicit none
private
public :: run_all_eul_prob_fill_tests, run_all_eul_prob_fill_matrix_tests

! six particles a state at four states: the table counts a state populated from five
integer,          parameter :: NSPACE = 20, NPTCLS = 24, NTHR_TEAM = 4
! the changed-draw rule's cap a table
integer,          parameter :: CHANGED_PER_10000 = 10, CHANGED_SMALL = 2
! the joint in-plane screen's candidate pool a particle in the port's tests, and the stand-in's tile there
integer,          parameter :: NCANDIDATES_PORT = 8, CAP_PORT = 7
! float32 on two routes: the bound of the device's rows against the block kernel's, and of its joint in-plane screen's widths in
! pixels against the host's rows'
double precision, parameter :: CLOSE_TOL = 2.d-6, WIDTH_TOL = 1.d-3

contains

    !> the fast gate's case: two states, tile capacity 7, the tile fill at a team against the block fill at one thread
    subroutine run_all_eul_prob_fill_tests()
        write(*,'(A)') '**** running all fill tests ****'
        call test_tile_fill_identity(2, [7], [NTHR_TEAM])
    end subroutine run_all_eul_prob_fill_tests

    !> the nightly matrix: one, two and four states, capacities 1, 7 and a whole half, one thread and a team; the
    !! tile fill on the GPU where this process can use one
    subroutine run_all_eul_prob_fill_matrix_tests()
        write(*,'(A)') '**** running all fill matrix tests ****'
        call test_tile_fill_identity(1, [1, 7, NPTCLS], [1, NTHR_TEAM])
        call test_tile_fill_identity(2, [1, 7, NPTCLS], [1, NTHR_TEAM])
        call test_tile_fill_identity(4, [1, 7, NPTCLS], [1, NTHR_TEAM])
        call test_tile_fill_nested(4)
        call test_joint_inpl_screen_port_identity(1)
        call test_joint_inpl_screen_port_identity(2)
        call test_joint_inpl_screen_port_identity(4)
        call test_tile_fill_gpu(1)
        call test_tile_fill_gpu(2)
    end subroutine run_all_eul_prob_fill_matrix_tests

    !> The tile fill on the GPU, nstates states (skipped where this process cannot use one): the table at one
    !! thread, the same again, and at a team of four are the same bytes; against the block fill's table the rows are
    !! float32-close, and a draw at a boundary of its distribution may change an in-plane index: at most
    !! CHANGED_PER_10000 of 10,000 entries (the cap of the changed-draw rule) and CHANGED_SMALL more in a table
    !! this small. The entries refined, the assigned poses and the extras are the same but for CHANGED_SMALL of
    !! each, their distances, shifts and weights agree within CLOSE_TOL of max(1, their size), and an assignment's
    !! shift width, which the device's joint in-plane screen gives, within WIDTH_TOL
    subroutine test_tile_fill_gpu( nstates )
        integer, intent(in) :: nstates
        class(polar_matching_bench), allocatable, target :: bench
        type(pmb_fill_result)    :: cpu, one, again, team
        type(gpu_device)         :: gpu
        type(pmb_fill_closeness) :: close
        integer                  :: ndiff(PMB_NDIFF)
        if( .not. gpu_route_built() )then
            write(*,'(A)') 'test_tile_fill_gpu: skipped, built without MLX'
            return
        endif
        call gpu%new
        if( .not. gpu%is_usable() )then
            write(*,'(A)') 'test_tile_fill_gpu: skipped, '//gpu%why_not()
            return
        endif
        call gpu%kill
        write(*,'(A,I0,A)') 'test_tile_fill_gpu, ', nstates, ' state(s)'
        allocate(bench)
        call bench%new(NSPACE, nstates, NPTCLS, NTHR_TEAM, .true., .false., .false., 0, fills_route=PMB_ROUTE_3D_DENSE,&
            &device=PMB_DEVICE_GPU)
        call bench%run_fill(1, NPTCLS, 1, cpu)
        call bench%run_fill(1, NPTCLS, 1, one, l_tiles=.true.)
        call bench%run_fill(1, NPTCLS, 1, again, l_tiles=.true.)
        call bench%run_fill(NTHR_TEAM, NPTCLS, 1, team, l_tiles=.true.)
        call compare_fill_results(one, again, ndiff)
        call assert_true(all(ndiff == 0), 'the GPU route''s table is the same bytes when run again')
        call compare_fill_results(one, team, ndiff)
        call assert_true(all(ndiff == 0), 'the GPU route''s table is the same bytes at one thread and at a team')
        call compare_fill_results(cpu, one, ndiff)
        write(*,'(A,7(1X,I0),A,I0)') 'GPU against CPU, entries differing (dists inpls shifts temps seeds assignment extras):', ndiff,&
            &' of ', cpu%nentries
        call assert_true(ndiff(4) == 0 .and. ndiff(5) == 0, 'temperatures and seeds are the host''s on either route')
        call assert_true(ndiff(2) <= CHANGED_SMALL + (CHANGED_PER_10000 * cpu%nentries) / 10000,&
            &'the in-plane indices that differ between the routes are within the changed-draw rule''s cap')
        call fill_results_closeness(cpu, one, close)
        write(*,'(A,5(1X,ES9.2))') 'GPU against CPU, largest differences (row distance, refined shift, assignment, extras,&
            & width):', close%dist, close%shift, close%assign, close%extras, close%width
        call assert_true(close%nrows_refine <= CHANGED_SMALL, 'the routes refine the same entries, but for a draw at a boundary')
        call assert_true(close%nassign_ref + close%nassign_inpl <= CHANGED_SMALL,&
            &'the routes assign the same reference and in-plane index, but for a draw at a boundary')
        call assert_true(close%nextras_id <= CHANGED_SMALL, 'the routes'' extras are the same poses, but for a draw at a boundary')
        call assert_true(max(close%dist, close%shift, close%assign, close%extras) <= CLOSE_TOL,&
            &'distances, refined shifts, assignments and extras of the same pose agree within 2e-6')
        call assert_true(close%width <= WIDTH_TOL, 'the assignments'' shift widths of the same pose agree within 1e-3 pixels')
        call kill_fill_result(cpu)
        call kill_fill_result(one)
        call kill_fill_result(again)
        call kill_fill_result(team)
        call bench%kill
        deallocate(bench)
    end subroutine test_tile_fill_gpu

    !> nstates states: the joint in-plane screen of every particle's candidate pool through the calculator's port on the host stand-in, the
    !! disk's maps and the window's, against the host's rows on the same pairs: every mode, shift, loss and width the
    !! same bits, again and in tiles of one particle
    subroutine test_joint_inpl_screen_port_identity( nstates )
        integer, intent(in) :: nstates
        class(polar_matching_bench), allocatable, target :: bench
        type(device_joint_inpl_screen_agreement) :: agree(2)
        logical                                  :: l_repeat(2), l_tile(2)
        double precision                         :: us_host, us_dev
        integer(int64)                           :: over_refs, tile_b
        integer                                  :: ih
        write(*,'(A,I0,A)') 'test_joint_inpl_screen_port_identity, ', nstates, ' state(s)'
        allocate(bench)
        call bench%new(NSPACE, nstates, NPTCLS, NTHR_TEAM, .true., .false., .false., 0, fills_route=PMB_ROUTE_3D_DENSE,&
            &device=PMB_DEVICE_HOST)
        call set_host_tile_capacity(CAP_PORT)
        call bench%check_device_joint_inpl_screen(NCANDIDATES_PORT, 1, agree, l_repeat, l_tile, us_host, us_dev, over_refs, tile_b)
        do ih = 1, 2
            call assert_true(agree(ih)%npairs > 0, 'the port screened pairs of each half')
            call assert_true(agree(ih)%nmode == 0 .and. agree(ih)%max_loss == 0.d0 .and. agree(ih)%max_sdev == 0.d0 .and.&
                &agree(ih)%max_xy == 0.d0, 'the stand-in''s joint in-plane screen through the port is the host''s rows, bit for bit')
            call assert_true(l_repeat(ih) .and. l_tile(ih), 'the stand-in''s joint in-plane screen repeats, in tiles of one particle too')
        end do
        call bench%kill
        deallocate(bench)
    end subroutine test_joint_inpl_screen_port_identity

    !> the tile fill at a team with OpenMP nesting allowed: a tile's device lane beside the searches stays on its one
    !! thread, so the table is still the block fill's on the stand-in, and on the GPU the same bytes at one thread and
    !! at a team
    subroutine test_tile_fill_nested( nstates )
        integer, intent(in) :: nstates
        integer :: levels_saved
        write(*,'(A)') 'test_tile_fill_nested'
        levels_saved = omp_get_max_active_levels()
        call omp_set_max_active_levels(2)
        call test_tile_fill_identity(nstates, [7], [NTHR_TEAM])
        call test_tile_fill_gpu(2)
        call omp_set_max_active_levels(levels_saved)
    end subroutine test_tile_fill_nested

    !> nstates states: the tile fill's table at each tile capacity of caps and each team of teams, against the block
    !! fill's at one thread: every row's distance and in-plane index, every refined shift, temperature, seed,
    !! assignment and extra pose the same
    subroutine test_tile_fill_identity( nstates, caps, teams )
        integer, intent(in) :: nstates, caps(:), teams(:)
        class(polar_matching_bench), allocatable, target :: bench
        type(pmb_fill_result) :: ref, res
        character(len=64)     :: what
        integer               :: ndiff(PMB_NDIFF), icap, iteam, ntiles0, ntiles
        write(*,'(A,I0,A)') 'test_tile_fill_identity, ', nstates, ' state(s)'
        allocate(bench)
        call bench%new(NSPACE, nstates, NPTCLS, NTHR_TEAM, .true., .false., .false., 0, fills_route=PMB_ROUTE_3D_DENSE,&
            &device=PMB_DEVICE_HOST)
        ntiles0 = host_tiles_opened()
        call bench%run_fill(1, NPTCLS, 1, ref)
        call assert_int(ntiles0, host_tiles_opened(), 'the block fill opens no tile')
        call assert_true(ref%nentries == NPTCLS * NSPACE * nstates, 'the block fill fills every row')
        call assert_true(ref%ncentring > 0_int64, 'the particles not yet centred are screened on the centring disk first')
        do iteam = 1, size(teams)
            do icap = 1, size(caps)
                write(what,'(I0,A,I0,A,I0,A)') nstates, ' state(s), capacity ', caps(icap), ', ', teams(iteam), ' thread(s)'
                call set_host_tile_capacity(caps(icap))
                ntiles0 = host_tiles_opened()
                call bench%run_fill(teams(iteam), NPTCLS, 1, res, l_tiles=.true.)
                ntiles = host_tiles_opened() - ntiles0
                call compare_fill_results(ref, res, ndiff)
                if( any(ndiff /= 0) ) write(*,'(A,7(1X,I0))') 'differing (dists inpls shifts temps seeds assignment extras):', ndiff
                call assert_true(all(ndiff == 0), 'the tile fill gives the block fill''s table: '//trim(what))
                call assert_true(res%ncentring == ref%ncentring, 'the tile fill screens the same pairs on the centring disk: '//trim(what))
                ! each half's particles in tiles of the capacity
                call assert_int(2 * ((NPTCLS/2 + caps(icap) - 1) / caps(icap)), ntiles, 'the tiles are cut by the capacity: '//trim(what))
            end do
        end do
        call kill_fill_result(ref)
        call kill_fill_result(res)
        call bench%kill
        deallocate(bench)
    end subroutine test_tile_fill_identity

end module simple_eul_prob_fill_tester
