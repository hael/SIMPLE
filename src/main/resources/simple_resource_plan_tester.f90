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
        call test_given_team
        call test_planned_iteration
        call test_mutations
        call test_admission
        call test_allocation_records
    end subroutine run_all_resource_plan_tests

    ! the survey of this machine without the GPU, and the caps of its allowance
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
        ! the cores divided evenly over the lanes: every lane the same team, the remainder unused, at least one thread
        call survey%new_described(30, 64_int64 * GB, 0_int64, 0, 0_int64, .false.)
        call allowed%new(survey, 0, -1)
        call assert_int(10, allowed%team(3), '30 cores over 3 lanes: 10 each')
        call assert_int(7, allowed%team(4), '30 cores over 4 lanes: 7 each, 2 unused')
        call assert_int(1, allowed%team(64), 'more lanes than cores: one thread each')
        call assert_true(survey%gpu_why_not() == 'the node has none', 'a node without a GPU says so')
        call allowed%kill
        call survey%kill
    end subroutine test_survey

    ! a demand adds its terms by their scaling; its largest term is named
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

    ! the sizes whose allocations are locals or buffers of another language, against their allocation statements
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

    ! the lanes, their threads and whether they are GPU lanes on the three synthetic nodes, each also capped to eight
    ! cores, without the GPU and with half its memory in use, on the GPU route where the allowance has a GPU;
    ! expected values worked out by hand from the rule (a part is charged 20 GB and 1 MB per particle of its batch
    ! of 50 per thread, 2 GB more on a GPU lane's device, the master 4 GB, against the headroom less a tenth of the
    ! node)
    subroutine test_plan_table()
        integer(int64), parameter :: M5_MEM = 103079215104_int64, BW_MEM = 256_int64 * GB, LX_MEM = 64_int64 * GB
        integer(int64), parameter :: M5_GPU = 77800000000_int64, BW_GPU = 51324859187_int64
        integer(int64), parameter :: BW_SMALL = 17179869184_int64
        write(*,'(A)') 'test_plan_table'
        ! M5: 30 cores, unified memory. Four GPU lanes of 7 (89.4 GB) exceed 88.8 GB, three of 10 fit (67.5 GB); without
        ! the GPU four lanes of 7 do (81.4 GB)
        call check_case('M5',          30, M5_MEM, 0_int64,    1, M5_GPU, .true.,  0, -1,  3, 10, 3)
        call check_case('M5 ncpus=8',  30, M5_MEM, 0_int64,    1, M5_GPU, .true.,  8, -1,  1,  8, 1)
        call check_case('M5 ngpus=0',  30, M5_MEM, 0_int64,    1, M5_GPU, .true.,  0,  0,  4,  7, 0)
        call check_case('M5 half',     30, M5_MEM, M5_MEM / 2, 1, M5_GPU, .true.,  0, -1,  1, 30, 1)
        ! Blackwell workstation: 96 cores, a 47.8 GiB card of its own memory. The host fits eleven lanes of 8 in
        ! 226.4 GB (224.4 GB); the card would hold sixteen shares of 2 GB beside each one's 1 GiB reserve
        call check_case('BW',          96, BW_MEM, 0_int64,    1, BW_GPU, .false., 0, -1, 11,  8, 11)
        call check_case('BW ncpus=8',  96, BW_MEM, 0_int64,    1, BW_GPU, .false., 8, -1,  1,  8, 1)
        call check_case('BW ngpus=0',  96, BW_MEM, 0_int64,    1, BW_GPU, .false., 0,  0, 11,  8, 0)
        call check_case('BW half',     96, BW_MEM, BW_MEM / 2, 1, BW_GPU, .false., 0, -1,  4, 24, 4)
        ! the same with a card of 16 GiB: it holds five shares of 2 GB beside each one's 1 GiB reserve (two beside a
        ! reserve of 4 GiB): five lanes of 19, one core unused
        call check_case('BW 16 GiB',   96, BW_MEM, 0_int64,    1, BW_SMALL, .false., 0, -1,  5, 19, 5)
        ! Linux: 16 cores, no GPU. Three lanes of 5 exceed 53.6 GB; two of 8 fit
        call check_case('LX',          16, LX_MEM, 0_int64,    0, 0_int64, .false., 0, -1,  2,  8, 0)
        call check_case('LX ncpus=8',  16, LX_MEM, 0_int64,    0, 0_int64, .false., 8, -1,  1,  8, 0)
        call check_case('LX ngpus=0',  16, LX_MEM, 0_int64,    0, 0_int64, .false., 0,  0,  2,  8, 0)
        call check_case('LX half',     16, LX_MEM, LX_MEM / 2, 0, 0_int64, .false., 0, -1,  1, 16, 0)
    end subroutine test_plan_table

    ! the threads the command line gives are a lane's team, and the lanes are the most of that team that memory
    ! holds; without them the cores are divided evenly. On the M5's 30 cores and CPU lanes (a part 20 GB and 1 MB
    ! per particle of its batch of 50 per thread, the master 4 GB, against 88.8 GB): four lanes of 7 by division
    ! (81.4 GB); three lanes of the 10 given; four lanes of the 4 given (80.8 GB, five take 101 GB), 14 cores
    ! unused; one lane of the 64 given, more than the node has
    subroutine test_given_team()
        integer(int64), parameter :: M5_MEM = 103079215104_int64
        type(resource_plan)     :: plan
        type(allowance)         :: allowed
        type(demand)            :: part, master
        type(allocation_record) :: rec
        character(len=:), allocatable :: why
        integer :: given(4), lanes(4), teams(4), i, ilane
        write(*,'(A)') 'test_given_team'
        given = [0, 10, 4, 64]
        lanes = [4,  3, 4,  1]
        teams = [7, 10, 4, 64]
        call make_case(30, M5_MEM, 0_int64, 0, 0_int64, .false., 0, -1, allowed, part, master)
        call assert_int(6, most_lanes(allowed), 'no team given: at most one lane per five cores')
        call assert_int(3, most_lanes(allowed, 10), 'a team of 10 given: at most three lanes on 30 cores')
        call assert_int(1, most_lanes(allowed, 64), 'a team above the cores: one lane')
        do i = 1, 4
            call plan_most(plan, allowed, part, master, .false., given(i))
            call assert_true(plan%fits(), 'a team of '//int2str(given(i))//' given: a plan')
            call assert_int(lanes(i), plan%lanes(), 'a team of '//int2str(given(i))//' given: lanes')
            call assert_int(teams(i), plan%lane_threads(), 'a team of '//int2str(given(i))//' given: threads of a lane')
            call assert_true(plan%consistent(allowed, why), 'a team of '//int2str(given(i))//' given: the plan holds together '//why)
            do ilane = 1, plan%lanes()
                call plan%allocation(ilane, rec)
                call assert_int(teams(i), rec%threads(), 'every lane has the same team')
            end do
        end do
        ! the GPU route on a node without a GPU is no plan
        call plan%new(allowed, 2, part, part, master, 1.0, 1.0, 1000, .true.)
        call assert_false(plan%fits(), 'the GPU route without a GPU does not fit')
        call rec%kill
        call plan%kill
        call part%kill
        call master%kill
        call allowed%kill
    end subroutine test_given_team

    ! A refine3D iteration at the sizes of a box of 300 on a described workstation of 112 processors with a card of
    ! 47.8 GiB, one of 8 GiB, too small for a part, and none. The mlx key names the route of every lane: no the CPU
    ! whatever the card; yes the GPU, and no plan without a card that holds a part; auto the GPU where the card holds
    ! a part and the CPU otherwise. CPU lanes are one per five processors; nthr, where given, is a lane's team
    subroutine test_planned_iteration()
        use simple_parameters,      only: parameters
        use simple_refine3D_demand, only: plan_allowed
        class(parameters), allocatable :: params
        type(node)          :: described
        type(allowance)     :: allowed
        type(resource_plan) :: plan
        integer(int64)      :: cards(3)
        character(len=4)    :: keys(3)
        integer             :: icard, ikey
        write(*,'(A)') 'test_planned_iteration'
        allocate(params)
        params%nptcls     = 16832
        params%nspace     = 5000
        params%box        = 300
        params%smpd       = 1.035
        params%box_crop   = 160
        params%box_croppd = 320
        params%smpd_crop  = 1.940625
        params%pftsz      = 132
        params%kfromto    = [2,78]
        params%msk_crop    = 41.2
        params%trs         = 8.
        params%shift_sigma = 3.
        params%fromp      = 1
        params%top        = params%nptcls
        params%pgrp       = 'c1'
        params%refine     = 'prob_neigh'
        ! no nthr on the command line
        params%l_nthr_absent = .true.
        cards = [51324859187_int64, 8589934592_int64, 0_int64]
        keys  = [character(len=4) :: 'no', 'auto', 'yes']
        do ikey = 1, 3
            params%mlx = keys(ikey)
            do icard = 1, 3
                call described%new_described(112, 256_int64 * GB, 0_int64, merge(1, 0, cards(icard) > 0_int64), cards(icard), .false.)
                call allowed%new(described, 0, -1)
                call plan_allowed(params, allowed, 2_int64 * GB, .true., plan, described%gpu_why_not())
                if( plan%fits() )then
                    write(*,'(A)') 'mlx='//trim(keys(ikey))//' '//plan%describe(icard)
                else
                    write(*,'(A)') 'mlx='//trim(keys(ikey))//' no plan: '//plan%why_not()
                endif
                if( trim(keys(ikey)) == 'no' .or. (trim(keys(ikey)) == 'auto' .and. icard > 1) )then
                    call assert_true(plan%fits(), 'mlx='//trim(keys(ikey))//': the workstation holds the iteration')
                    call assert_int(0, plan%gpu_lanes(), 'mlx='//trim(keys(ikey))//': no lane on the GPU')
                    call assert_int(22, plan%lanes(), 'mlx='//trim(keys(ikey))//': CPU lanes are one per five processors')
                    call assert_int(5, plan%lane_threads(), 'mlx='//trim(keys(ikey))//': of five threads each')
                else if( icard == 1 )then
                    call assert_true(plan%fits(), 'mlx='//trim(keys(ikey))//': the card holds the iteration')
                    call assert_true(plan%gpu_lanes() >= 2, 'mlx='//trim(keys(ikey))//': the card holds two parts or more')
                    call assert_int(plan%lanes(), plan%gpu_lanes(), 'mlx='//trim(keys(ikey))//': every lane is on the GPU')
                    call assert_int(112 / plan%lanes(), plan%lane_threads(), &
                        &'mlx='//trim(keys(ikey))//': the processors are divided evenly over the lanes')
                else
                    call assert_false(plan%fits(), 'mlx=yes without a card that holds a part: no plan')
                    call assert_true(index(plan%why_not(), 'GPU') > 0, 'and the reason names the GPU: '//plan%why_not())
                endif
                call plan%kill
                call allowed%kill
                call described%kill
            end do
        end do
        ! nthr on the command line is every lane's team: eleven CPU lanes of 10 on 112 processors, two unused
        params%mlx           = 'no'
        params%nthr          = 10
        params%l_nthr_absent = .false.
        call described%new_described(112, 256_int64 * GB, 0_int64, 0, 0_int64, .false.)
        call allowed%new(described, 0, -1)
        call plan_allowed(params, allowed, 2_int64 * GB, .true., plan)
        write(*,'(A)') 'nthr=10 '//plan%describe(1)
        call assert_true(plan%fits(), 'nthr=10: the workstation holds the iteration')
        call assert_int(11, plan%lanes(), 'nthr=10: eleven lanes')
        call assert_int(10, plan%lane_threads(), 'nthr=10: of the ten threads given')
        call plan%kill
        call allowed%kill
        call described%kill
    end subroutine test_planned_iteration

    ! a plant of each kind of breach makes the checks fail: a wrong lane count, a team too large for the cores, a
    ! GPU lane outside the lanes, a CPU lane among GPU lanes, a device share below its demand, a share above the
    ! headroom; the unplanted plan passes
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
        planted%team = planted%team - 1
        call assert_false(planted%consistent(allowed, why), 'a planted team below the even division is caught: '//why)
        planted = plan
        planted%ngpu = planted%nlanes + 1
        call assert_false(planted%consistent(allowed, why), 'a planted GPU lane outside the lanes is caught: '//why)
        planted = plan
        planted%ngpu = planted%nlanes - 1
        call assert_false(planted%consistent(allowed, why), 'a planted CPU lane among GPU lanes is caught: '//why)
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

    ! an iteration admits as many lanes as its headroom holds, never more than at the start, none below one part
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
        ! the M5's three GPU lanes (22.5 GB each on shared memory): 60 GB holds the master and two of them
        call make_case(30, 103079215104_int64, 0_int64, 1, 77800000000_int64, .true., 0, -1, allowed, part, master)
        call plan_most(plan, allowed, part, master, .true.)
        n = plan%admit(60_int64 * GB, part, part, master, 1.0, 1.0)
        call assert_int(2, n, '60 GB of headroom admits two of the M5''s three lanes')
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

    ! A synthetic plan fills the lane table and the records its lanes' JOBs carry.
    subroutine test_allocation_records()
        use simple_qsys_lanes, only: qsys_lanes
        type(qsys_lanes)        :: lanes
        type(resource_plan)     :: plan
        type(allowance)         :: allowed
        type(demand)            :: part, master
        type(allocation_record) :: expected, got
        type(string)            :: cwd_saved, root
        integer                 :: nfail0, status, lane
        write(*,'(A)') 'test_allocation_records'
        nfail0 = tests_failed
        call enter_fixture('resource_plan_records', cwd_saved, root)
        ! ten of the M5's cores: two GPU lanes of five threads
        call make_case(30, 103079215104_int64, 0_int64, 1, 77800000000_int64, .true., 10, -1, allowed, part, master)
        call plan_most(plan, allowed, part, master, .true.)
        call plan%fill_lanes(lanes)
        call assert_int(2, lanes%admitted(), 'the table admits the plan''s two lanes')
        call assert_true(lanes%lane_label(1) == 'gpu' .and. lanes%lane_label(2) == 'gpu', 'both are GPU lanes')
        do lane = 1, 2
            ! the text a resident lane's JOB carries reads back to the lane's allocation
            call plan%allocation(lane, expected)
            call got%read_text(lanes%lane_record(lane), status)
            call assert_int(0, status, 'a lane''s record text reads back whole')
            call assert_true(got%same(expected), 'and is the lane''s allocation')
        end do
        call got%read_text('kind: cpu'//new_line('a')//'threads: 4', status)
        call assert_int(1, status, 'a record text with fields missing does not read')
        call got%kill
        call expected%kill
        call lanes%kill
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

    ! the plan of the most lanes that fit, from one per RES_LANE_MIN_NTHR cores (or per team threads, where given)
    ! down, at 1000 particles a part and safety factors of one (the fixture's demands hold at any team)
    subroutine plan_most( plan, allowed, part, master, l_gpu_route, team )
        type(resource_plan), intent(inout) :: plan
        type(allowance),     intent(in)    :: allowed
        type(demand),        intent(in)    :: part, master
        logical,             intent(in)    :: l_gpu_route
        integer, optional,   intent(in)    :: team
        integer :: nlanes
        do nlanes = most_lanes(allowed, team), 1, -1
            call plan%new(allowed, nlanes, part, part, master, 1.0, 1.0, 1000, l_gpu_route, team)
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
        call plan_most(plan, allowed, part, master, allowed%gpus() > 0)
        call assert_int(nlanes, plan%lanes(), label//': lanes')
        call assert_int(team, plan%lane_threads(), label//': threads of a lane')
        call assert_int(ngpu, plan%gpu_lanes(), label//': GPU lanes')
        call assert_int(allowed%cores(), plan%master_threads(), label//': the master has every core')
        call assert_int(nlanes, plan%parts(), label//': one part per lane')
        call assert_true(plan%on_gpu() .eqv. (ngpu > 0), label//': whether the plan has a GPU lane')
        call assert_true(plan%consistent(allowed, why), label//': the plan holds together '//why)
        do i = 1, plan%lanes()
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
