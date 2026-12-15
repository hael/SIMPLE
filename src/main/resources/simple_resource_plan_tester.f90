!@descr: tests of the survey, the demands, the resource plan on synthetic nodes, the lane table and the allocation records
submodule (simple_resource_plan) simple_resource_plan_tester
use simple_core_module_api
use simple_test_utils
use simple_node,            only: node
use simple_resource_demand, only: DEMAND_FIXED, DEMAND_PER_PTCL, DEMAND_PER_THREAD
implicit none

integer(int64), parameter :: GB = 1000000000_int64

contains

    module subroutine run_all_resource_plan_tests()
        write(*,'(A)') '**** running all resource plan tests ****'
        call test_survey
        call test_demand
        call test_sizes
        call test_plan_table
        call test_mutations
        call test_admission
        call test_allocation_records
    end subroutine run_all_resource_plan_tests

    !> the survey of this machine without the GPU, and the caps of its allowance
    subroutine test_survey()
        type(node)      :: survey
        type(allowance) :: allowed
        write(*,'(A)') 'test_survey'
        call survey%new(look_gpu=.false.)
        call assert_true(survey%ncpus() >= 1, 'the survey counts at least one processor')
        call assert_true(.not. survey%looked_at_gpu(), 'a survey without the look makes no GPU device')
        call assert_int(0, survey%gpus_usable(), 'and counts no GPU')
        if( survey%mem_total_bytes() > 0_int64 .and. survey%headroom_bytes() >= 0_int64 )then
            call assert_true(survey%headroom_bytes() <= 2_int64 * survey%mem_total_bytes(), 'the headroom is of the node''s size')
        endif
        call allowed%new(survey, 1, -1)
        call assert_int(1, allowed%cores(), 'ncpus=1 caps the allowance at one core')
        call allowed%new(survey, 0, 0)
        call assert_int(survey%ncpus(), allowed%cores(), 'no ncpus: every processor')
        call assert_int(0, allowed%gpus(), 'ngpus=0: no GPU')
        call allowed%kill
        call survey%kill
    end subroutine test_survey

    !> a demand adds its terms by their scaling; its largest term is named
    subroutine test_demand()
        type(demand) :: d
        character(len=:), allocatable :: name
        integer(int64) :: nbytes
        logical        :: l_device
        write(*,'(A)') 'test_demand'
        call d%new('part')
        call d%add_host('fixed', 1000_int64, DEMAND_FIXED)
        call d%add_host('per particle', 10_int64, DEMAND_PER_PTCL)
        call d%add_host('per thread', 100_int64, DEMAND_PER_THREAD)
        call d%add_device('device', 7_int64, DEMAND_PER_PTCL)
        call assert_true(d%host_bytes(50, 4) == 1000_int64 + 500_int64 + 400_int64, 'host bytes add each term by its scaling')
        call assert_true(d%device_bytes(50) == 350_int64, 'device bytes add only the device terms')
        call assert_true(d%largest_term(50, 4) == 'fixed', 'the largest term at 50 particles is the fixed one')
        call assert_true(d%largest_term(500, 4) == 'per particle', 'at 500 particles the per-particle term leads')
        call d%term(4, 50, 4, name, nbytes, l_device)
        call assert_true(l_device .and. nbytes == 350_int64 .and. name == 'device', 'a term reads back scaled')
        call d%kill
    end subroutine test_demand

    !> the sizes whose allocations are locals or buffers of another language, against their allocation statements
    subroutine test_sizes()
        use simple_sigma2_state,       only: sigma2_commit_bytes
        use simple_pcg_solver,         only: pcg_host_bytes
        use simple_stack_read_session, only: prefetch_held_bytes, PREFETCH_WINDOW_BYTES
        use simple_rec3D_exec,         only: rec_obs_batch_bytes
        write(*,'(A)') 'test_sizes'
        ! global(nshell,2) real32, rows and records(nband) per record, src and pos per row, sums(nband,2) real64
        call assert_true(sigma2_commit_bytes(64, 30, 1000, 400) == 8_int64*64 + 400_int64*(4 + 4*30) + 8_int64*1000 + &
            &16_int64*30, 'sigma2_commit_bytes adds the commit''s arrays')
        call assert_true(pcg_host_bytes(1000) == 16000_int64, 'a solve holds four real work vectors')
        call assert_true(prefetch_held_bytes(1000_int64) == 1000_int64, 'a small prefetch window is what it asks')
        call assert_true(prefetch_held_bytes(huge(1_int64)) == PREFETCH_WINDOW_BYTES, 'a large one stops at the cap')
        ! planes (2*(box/2)+1)^2 complex per batch image, one in-place image per thread
        call assert_true(rec_obs_batch_bytes(64, 4) == 8_int64*65*65*MAXIMGBATCHSZ + 8_int64*4*33*64, &
            &'rec_obs_batch_bytes is the batch planes and the threads'' images, box 64')
        call assert_true(rec_obs_batch_bytes(100, 1) == 8_int64*101*101*MAXIMGBATCHSZ + 8_int64*51*100, &
            &'rec_obs_batch_bytes, box 100')
    end subroutine test_sizes

    !> the lanes, their threads and the GPU lanes among them on the three synthetic nodes, each also capped to eight
    !! cores, without the GPU and with half its memory in use; expected values worked out by hand from the rule (a
    !! part is charged 20 GB and 1 MB per particle of its batch of 50 per thread, 2 GB more on a GPU lane's device,
    !! the master 4 GB, against the headroom less a tenth of the node)
    subroutine test_plan_table()
        integer(int64), parameter :: M5_MEM = 103079215104_int64, BW_MEM = 256_int64 * GB, LX_MEM = 64_int64 * GB
        integer(int64), parameter :: M5_GPU = 77800000000_int64, BW_GPU = 51324859187_int64
        write(*,'(A)') 'test_plan_table'
        ! M5: 30 cores, unified memory. Six lanes of 5 and five of 6 exceed 88.8 GB; four of 7 fit as CPU lanes
        ! (81.4 GB) and three of them hold a GPU lane's 2 GB more (87.4 GB)
        call check_case('M5',          30, M5_MEM, 0_int64,    1, M5_GPU, .true.,  0, -1,  4,  7, 3)
        call check_case('M5 ncpus=8',  30, M5_MEM, 0_int64,    1, M5_GPU, .true.,  8, -1,  1,  8, 1)
        call check_case('M5 ngpus=0',  30, M5_MEM, 0_int64,    1, M5_GPU, .true.,  0,  0,  4,  7, 0)
        call check_case('M5 half',     30, M5_MEM, M5_MEM / 2, 1, M5_GPU, .true.,  0, -1,  1, 30, 1)
        ! Blackwell workstation: 96 cores, a 47.8 GiB card. Eleven lanes of 8 fit 226.4 GB (224.4 GB); the card
        ! holds eight shares of 2 GB beside each one's 4 GiB reserve
        call check_case('BW',          96, BW_MEM, 0_int64,    1, BW_GPU, .false., 0, -1, 11,  8, 8)
        call check_case('BW ncpus=8',  96, BW_MEM, 0_int64,    1, BW_GPU, .false., 8, -1,  1,  8, 1)
        call check_case('BW ngpus=0',  96, BW_MEM, 0_int64,    1, BW_GPU, .false., 0,  0, 11,  8, 0)
        call check_case('BW half',     96, BW_MEM, BW_MEM / 2, 1, BW_GPU, .false., 0, -1,  4, 24, 4)
        ! Linux: 16 cores, no GPU. Three lanes of 5 exceed 53.6 GB; two of 8 fit
        call check_case('LX',          16, LX_MEM, 0_int64,    0, 0_int64, .false., 0, -1,  2,  8, 0)
        call check_case('LX ncpus=8',  16, LX_MEM, 0_int64,    0, 0_int64, .false., 8, -1,  1,  8, 0)
        call check_case('LX ngpus=0',  16, LX_MEM, 0_int64,    0, 0_int64, .false., 0,  0,  2,  8, 0)
        call check_case('LX half',     16, LX_MEM, LX_MEM / 2, 0, 0_int64, .false., 0, -1,  1, 16, 0)
    end subroutine test_plan_table

    !> a plant of each kind of breach makes the checks fail: a wrong lane count, a team too large for the cores, a
    !! GPU lane outside the lanes, a device share below its demand, a share above the headroom; the unplanted plan
    !! passes
    subroutine test_mutations()
        type(resource_plan), allocatable :: plan, planted
        type(allowance) :: allowed
        type(demand)    :: part, master
        character(len=:), allocatable :: why
        write(*,'(A)') 'test_mutations'
        allocate(plan, planted)
        call make_case(30, 103079215104_int64, 0_int64, 1, 77800000000_int64, .true., 0, -1, allowed, part, master)
        call plan_most(plan, allowed, part, master, .true.)
        call assert_true(plan%consistent(allowed, why), 'the M5 plan holds together')
        planted = plan
        planted%nlanes = planted%nlanes + 1
        call assert_false(planted%consistent(allowed, why), 'a planted extra lane is caught: '//why)
        planted = plan
        planted%team = planted%team + 1
        call assert_false(planted%consistent(allowed, why), 'a planted thread on every team is caught: '//why)
        planted = plan
        planted%ngpu = planted%nlanes + 1
        call assert_false(planted%consistent(allowed, why), 'a planted GPU lane outside the lanes is caught: '//why)
        planted = plan
        planted%device_share = 0_int64
        call assert_false(planted%consistent(allowed, why), 'a planted empty device share is caught: '//why)
        planted = plan
        planted%spare = allowed%host_bytes()
        call assert_false(planted%consistent(allowed, why), 'a planted share above the headroom is caught: '//why)
        call plan%kill
        call planted%kill
        call part%kill
        call master%kill
        call allowed%kill
        deallocate(plan, planted)
    end subroutine test_mutations

    !> an iteration admits as many lanes as its headroom holds, the GPU lanes first, never more than at the start,
    !! none below one part
    subroutine test_admission()
        type(resource_plan) :: plan
        type(allowance)     :: allowed
        type(demand)        :: part, master
        integer             :: n
        write(*,'(A)') 'test_admission'
        call make_case(96, 256_int64 * GB, 0_int64, 0, 0_int64, .false., 0, -1, allowed, part, master)
        call plan_most(plan, allowed, part, master, .false.)
        call assert_int(11, plan%lanes(), 'eleven CPU lanes on 96 cores')
        ! a part is charged 20.4 GB at a batch of 400 and the master 4 GB
        n = plan%admit(100_int64 * GB, part, part, master, 1.0, 1.0)
        call assert_int(4, n, '100 GB of headroom admits four lanes')
        call assert_int(4, plan%admitted(), 'and the plan holds four admitted')
        n = plan%admit(1000_int64 * GB, part, part, master, 1.0, 1.0)
        call assert_int(11, n, 'more headroom admits no more than the plan''s lanes')
        n = plan%admit(10_int64 * GB, part, part, master, 1.0, 1.0)
        call assert_int(0, n, 'a headroom below one part admits none')
        n = plan%admit(100_int64 * GB, part, part, master, 2.0, 1.0)
        call assert_int(2, n, 'twice the safety factor halves what fits')
        call plan%kill
        call part%kill
        call master%kill
        call allowed%kill
        ! the M5's three GPU lanes (22.35 GB each on shared memory) and one CPU lane (20.35 GB): 60 GB holds the
        ! master and two GPU lanes
        call make_case(30, 103079215104_int64, 0_int64, 1, 77800000000_int64, .true., 0, -1, allowed, part, master)
        call plan_most(plan, allowed, part, master, .true.)
        n = plan%admit(60_int64 * GB, part, part, master, 1.0, 1.0)
        call assert_int(2, n, '60 GB of headroom admits two of the M5''s lanes')
        call assert_true(plan%lane_on_gpu(1) .and. plan%lane_on_gpu(2), 'and both are GPU lanes')
        call plan%kill
        ! a layout of cores alone (no bytes demanded) fits a headroom too small for any demand
        call part%kill
        call master%kill
        call allowed%kill
        call make_case(96, 2_int64 * GB, 0_int64, 0, 0_int64, .false., 0, -1, allowed, part, master)
        call part%kill
        call master%kill
        call part%new('part')
        call master%new('master')
        call plan%new(allowed, most_lanes(allowed), part, part, master, 1.0, 1.0, 1000, .false.)
        call assert_true(plan%fits(), 'a layout of cores alone fits 2 GB of headroom')
        call assert_int(19, plan%lanes(), 'and takes its lanes from the cores, one per five')
        call assert_int(5, plan%lane_threads(), 'each with a team of five')
        ! more lanes than cores fit nothing
        call plan%new(allowed, 97, part, part, master, 1.0, 1.0, 1000, .false.)
        call assert_false(plan%fits(), 'more lanes than cores do not fit')
        call plan%kill
        call part%kill
        call master%kill
        call allowed%kill
    end subroutine test_admission

    !> the controller submits parts only to free admitted lanes and writes each one's allocation record beside its
    !! script; a finished part frees its lane; a record reads back as the plan wrote it
    subroutine test_allocation_records()
        use simple_qsys_local, only: qsys_local
        use simple_qsys_ctrl,  only: qsys_ctrl
        use simple_qsys_lanes, only: qsys_lanes
        use simple_map_reduce, only: split_nobjs_even
        use simple_chash,      only: chash
        integer,          parameter   :: NPARTS = 4, NPTCLS = 100, WAIT_S = 30
        type(qsys_lanes), pointer     :: lanes
        integer,          allocatable :: parts(:,:), failed(:)
        character(len=:), allocatable :: cwd_glob_saved
        type(resource_plan)     :: plan
        type(allowance)         :: allowed
        type(demand)            :: part, master
        type(allocation_record) :: expected, got
        type(qsys_local)        :: qsys_obj
        type(qsys_ctrl)         :: ctrl
        type(chash)             :: job_descr, q_descr
        type(string)            :: cwd_saved, root
        integer                 :: nfail0, status, it, ipart
        write(*,'(A)') 'test_allocation_records'
        nfail0 = tests_failed
        call enter_fixture('resource_plan_records', cwd_saved, root)
        cwd_glob_saved = trim(CWD_GLOB)
        CWD_GLOB = root%to_char()
        ! ten of the M5's cores: two GPU lanes of five threads
        call make_case(30, 103079215104_int64, 0_int64, 1, 77800000000_int64, .true., 10, -1, allowed, part, master)
        call plan_most(plan, allowed, part, master, .true.)
        allocate(lanes)
        call plan%fill_lanes(lanes, 7)
        call assert_int(2, lanes%admitted(), 'the table admits the plan''s two lanes')
        call assert_true(lanes%lane_label(1) == 'gpu' .and. lanes%lane_label(2) == 'gpu', 'both are GPU lanes')
        call qsys_obj%new()
        parts = split_nobjs_even(NPTCLS, NPARTS)
        call ctrl%new(string('false'), qsys_obj, parts, [1, NPARTS], NPARTS, .false.)
        call ctrl%set_lanes(lanes)
        call job_descr%new(10)
        call job_descr%set('prg', 'none')
        call q_descr%new(10)
        call q_descr%set('qsys_name', 'local')
        call ctrl%prep_part_jobs(job_descr, string('.mrc'), q_descr)
        call ctrl%submit_scripts
        call assert_true(file_exists(lanes%record_fname(1, 1)) .and. file_exists(lanes%record_fname(2, 1)), &
            &'the first two parts got a lane and a record')
        call assert_false(file_exists(lanes%record_fname(3, 1)), 'a third part waits for a free lane')
        do ipart = 1, 2
            call plan%allocation(ipart, expected)
            call got%read(lanes%record_fname(ipart, 1), status)
            call assert_int(0, status, 'a record reads back whole')
            call assert_true(got%same(expected), 'a part''s record is its lane''s allocation')
        end do
        ! the parts fail at once; their lanes free and the next two parts take them
        allocate(failed(0))
        do it = 1, WAIT_S
            failed = ctrl%failed_parts()
            if( size(failed) == 2 ) exit
            call sleep(1)
        end do
        call assert_int(2, size(failed), 'both submitted parts are seen to have ended')
        call assert_int(0, lanes%lane_of(1), 'an ended part holds no lane')
        call ctrl%submit_scripts
        call assert_true(file_exists(lanes%record_fname(3, 1)) .and. file_exists(lanes%record_fname(4, 1)), &
            &'the freed lanes take the next parts')
        CWD_GLOB = cwd_glob_saved
        call job_descr%kill
        call q_descr%kill
        call ctrl%kill
        call qsys_obj%kill
        call lanes%kill
        deallocate(lanes)
        call plan%kill
        call part%kill
        call master%kill
        call allowed%kill
        call leave_fixture(cwd_saved, root, nfail0)
    end subroutine test_allocation_records

    ! ---- fixtures ----

    ! a described node under the caps, a part of 20 GB fixed and 1 MB per particle (1 GB on the device) and a master
    ! of 4 GB
    subroutine make_case( ncores, mem, in_use, ngpus_node, gpu_mem, unified, ncpus, ngpus, allowed, part, master )
        integer,         intent(in)    :: ncores, ngpus_node, ncpus, ngpus
        integer(int64),  intent(in)    :: mem, in_use, gpu_mem
        logical,         intent(in)    :: unified
        type(allowance), intent(inout) :: allowed
        type(demand),    intent(inout) :: part, master
        type(node) :: described
        call described%new_described(ncores, mem, in_use, ngpus_node, gpu_mem, unified)
        call allowed%new(described, ncpus, ngpus)
        call described%kill
        call part%new('part')
        call part%add_host('fixed', 20_int64 * GB, DEMAND_FIXED)
        call part%add_host('per particle', 1000000_int64, DEMAND_PER_PTCL)
        call part%add_device('device', GB, DEMAND_FIXED)
        call master%new('master')
        call master%add_host('fixed', 4_int64 * GB, DEMAND_FIXED)
    end subroutine make_case

    ! the plan of the most lanes that fit, from one per RES_LANE_MIN_NTHR cores down, at 1000 particles a part and
    ! safety factors of one (the fixture's demands hold at any team)
    subroutine plan_most( plan, allowed, part, master, l_gpu_route )
        type(resource_plan), intent(inout) :: plan
        type(allowance),     intent(in)    :: allowed
        type(demand),        intent(in)    :: part, master
        logical,             intent(in)    :: l_gpu_route
        integer :: nlanes
        do nlanes = most_lanes(allowed), 1, -1
            call plan%new(allowed, nlanes, part, part, master, 1.0, 1.0, 1000, l_gpu_route)
            if( plan%fits() ) exit
        end do
    end subroutine plan_most

    subroutine check_case( label, ncores, mem, in_use, ngpus_node, gpu_mem, unified, ncpus, ngpus, nlanes, team, ngpu )
        character(len=*), intent(in) :: label
        integer,          intent(in) :: ncores, ngpus_node, ncpus, ngpus, nlanes, team, ngpu
        integer(int64),   intent(in) :: mem, in_use, gpu_mem
        logical,          intent(in) :: unified
        type(resource_plan)     :: plan
        type(allowance)         :: allowed
        type(demand)            :: part, master
        type(allocation_record) :: rec
        character(len=:), allocatable :: why
        integer :: i
        call make_case(ncores, mem, in_use, ngpus_node, gpu_mem, unified, ncpus, ngpus, allowed, part, master)
        call plan_most(plan, allowed, part, master, .true.)
        call assert_int(nlanes, plan%lanes(), label//': lanes')
        call assert_int(team, plan%lane_threads(), label//': threads of a lane')
        call assert_int(ngpu, plan%gpu_lanes(), label//': GPU lanes')
        call assert_int(allowed%cores(), plan%master_threads(), label//': the master has every core')
        call assert_int(nlanes, plan%parts(), label//': one part per lane')
        call assert_true(plan%on_gpu() .eqv. (ngpu > 0), label//': whether the plan has a GPU lane')
        call assert_true(plan%consistent(allowed, why), label//': the plan holds together '//why)
        do i = 1, plan%lanes()
            call assert_int((i - 1) * team, plan%lane_core_first(i), label//': lane cores follow each other from core 0')
            call plan%allocation(i, rec)
            call assert_true(rec%is_gpu() .eqv. (i <= ngpu), label//': the GPU lanes are the first lanes')
            call assert_int(merge(ngpu, 0, i <= ngpu), rec%gpu_lanes(), label//': a GPU lane''s record names the GPU lanes')
        end do
        call rec%kill
        call plan%kill
        call part%kill
        call master%kill
        call allowed%kill
    end subroutine check_case

end submodule simple_resource_plan_tester
