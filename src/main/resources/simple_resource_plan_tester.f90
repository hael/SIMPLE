!@descr: tests of the survey, the demands, the resource plan on synthetic nodes, the lane table and the allocation records
submodule (simple_resource_plan) simple_resource_plan_tester
use simple_core_module_api
use simple_test_utils
use simple_node,            only: node
use simple_master_layout,   only: run_master_threads => master_threads, ptcl_buffer_share
use simple_syslib,          only: get_node_mem_total_bytes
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
        call test_planned_children
        call test_admission
        call test_allocation_records
        call test_master_layout
    end subroutine run_all_resource_plan_tests

    ! the master's team is every core of the allowance under ncpus; a process's particle buffer is its lane's host
    ! share under a plan, half the task memory a cluster queue grants, or the node's memory over twice its processes
    subroutine test_master_layout()
        type(node)              :: survey
        type(allocation_record) :: alloc
        integer(int64)          :: mem
        integer                 :: nprocs
        write(*,'(A)') 'test_master_layout'
        call survey%new(look_gpu=.false.)
        nprocs = survey%ncpus()
        call survey%kill
        call assert_int(nprocs, run_master_threads(0), 'no ncpus: the master takes every processor')
        call assert_int(min(2, nprocs), run_master_threads(2), 'ncpus=2 caps the master''s team')
        call alloc%new(.false., 4, 3_int64 * GB, 0_int64, 0_int64, 0, 64)
        call assert_true(ptcl_buffer_share(4, 'slurm', 8192, alloc) == 3_int64 * GB, 'a planned part takes its lane''s share')
        call alloc%kill
        call assert_true(ptcl_buffer_share(4, 'slurm', 8192) == 4_int64 * 1024_int64**3, 'a cluster part half its task''s memory')
        mem = max(0_int64, get_node_mem_total_bytes())
        call assert_true(ptcl_buffer_share(4, 'local', 8192) == mem / 10_int64,&
            &'four local parts and their master: the node''s memory over ten')
        call assert_true(ptcl_buffer_share(4, 'slurm', 0) == mem / 10_int64, 'a cluster queue that grants no memory: the same')
        call assert_true(ptcl_buffer_share(1, 'local', 0) == mem / 2_int64, 'one process: half the node''s memory')
    end subroutine test_master_layout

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
        integer                 :: given(4), lanes(4), teams(4), i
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
            call assert_shares_fit(plan, allowed, 'a team of '//int2str(given(i))//' given')
            call plan%allocation(rec)
            call assert_true(index(rec%to_text(), 'threads: '//int2str(teams(i))//new_line('a')) > 0, &
                &'a team of '//int2str(given(i))//' given: the parts'' record names the team')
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
                call plan_allowed(params, allowed, 2_int64 * GB, .false., plan, described%gpu_why_not())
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
        call plan_allowed(params, allowed, 2_int64 * GB, .false., plan)
        write(*,'(A)') 'nthr=10 '//plan%describe(1)
        call assert_true(plan%fits(), 'nthr=10: the workstation holds the iteration')
        call assert_int(11, plan%lanes(), 'nthr=10: eleven lanes')
        call assert_int(10, plan%lane_threads(), 'nthr=10: of the ten threads given')
        call plan%kill
        call allowed%kill
        call described%kill
    end subroutine test_planned_iteration

    ! solve3D's children on the GPU at a box of 240 on a described workstation of 112 processors with a card of
    ! 47.8 GiB: the insertion's work counts the blocks of its half lattice that the planes' sphere reaches (counted
    ! here voxel by voxel), and every planned part's work share, as its budget makes it, holds that work
    subroutine test_planned_children()
        use simple_parameters,        only: parameters
        use simple_refine3D_demand,   only: plan_allowed
        use simple_rec_insert_device, only: rec_insert_work_bytes
        use simple_gpu_budget,        only: gpu_budget
        integer(int64),    parameter   :: CARD = 51324859187_int64
        class(parameters), allocatable :: params
        type(node)          :: described
        type(allowance)     :: allowed
        type(resource_plan) :: plan
        type(gpu_budget)    :: budget
        integer             :: ir, r
        write(*,'(A)') 'test_planned_children'
        do ir = 1, 2
            r = merge(4, 13, ir == 1)
            call assert_true(rec_insert_work_bytes(2 * r) == 9216_int64 * reached_blocks(r), &
                &'the insertion''s work at radius '//int2str(r)//' is three grids of the blocks the sphere reaches')
        end do
        allocate(params)
        params%nptcls        = 150000
        params%box           = 240
        params%smpd          = 1.3
        params%box_crop      = 240
        params%smpd_crop     = 1.3
        params%pgrp          = 'c1'
        params%mlx           = 'yes'
        params%l_nthr_absent = .true.
        call described%new_described(112, 256_int64 * GB, 0_int64, 1, CARD, .false.)
        call allowed%new(described, 0, -1)
        call plan_allowed(params, allowed, 2_int64 * GB, .true., plan, described%gpu_why_not())
        write(*,'(A)') 'children '//plan%describe(1)
        call assert_true(plan%fits(), 'the card holds the children''s reconstruction')
        call assert_int(plan%lanes(), plan%gpu_lanes(), 'every child lane is on the GPU')
        call budget%new(CARD, -1_int64, plan%gpu_lanes(), .false.)
        call assert_true(budget%work_bytes() >= rec_insert_work_bytes(params%box), &
            &'a planned child part''s work share holds the insertion at the particles'' box')
        call budget%kill
        call plan%kill
        call allowed%kill
        call described%kill

    contains

        ! the blocks of 8 by 8 by 4 voxels (x from 0, y and z from below the sphere) holding a voxel within 2r+2.7
        integer(int64) function reached_blocks( r ) result( n )
            integer, intent(in) :: r
            logical, allocatable :: hit(:,:,:)
            integer :: x, y, z, lo, hi
            lo = -(2*r + 8)
            hi = 2*r + 11
            allocate(hit(0:hi/8, floor(real(lo)/8.):hi/8, floor(real(lo)/4.):hi/4), source=.false.)
            do z = lo, hi
                do y = lo, hi
                    do x = 0, hi
                        if( real(x)**2 + real(y)**2 + real(z)**2 > (2. * r + 2.7)**2 ) cycle
                        hit(x/8, floor(real(y)/8.), floor(real(z)/4.)) = .true.
                    end do
                end do
            end do
            n = count(hit)
        end function reached_blocks

    end subroutine test_planned_children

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
        integer                 :: nfail0, status
        write(*,'(A)') 'test_allocation_records'
        nfail0 = tests_failed
        call enter_fixture('resource_plan_records', cwd_saved, root)
        ! ten of the M5's cores: two GPU lanes of five threads
        call make_case(30, 103079215104_int64, 0_int64, 1, 77800000000_int64, .true., 10, -1, allowed, part, master)
        call plan_most(plan, allowed, part, master, .true.)
        call plan%fill_lanes(lanes)
        call assert_int(2, lanes%admitted(), 'the table admits the plan''s two lanes')
        call assert_int(5, lanes%threads(), 'of five threads each')
        ! the text a resident lane's JOB carries reads back to the parts' allocation
        call plan%allocation(expected)
        call got%read_text(lanes%lane_record(), status)
        call assert_int(0, status, 'the record text reads back whole')
        call assert_true(got%to_text() == expected%to_text(), 'and is the parts'' allocation')
        call assert_true(got%is_gpu() .and. got%gpu_lanes() == 2, 'on the GPU, which the two lanes share')
        call got%read_text('GPU: no'//new_line('a')//'threads: 4', status)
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
        call make_case(ncores, mem, in_use, ngpus_node, gpu_mem, unified, ncpus, ngpus, allowed, part, master)
        call plan_most(plan, allowed, part, master, allowed%gpus() > 0)
        call assert_int(nlanes, plan%lanes(), label//': lanes')
        call assert_int(team, plan%lane_threads(), label//': threads of a lane')
        call assert_int(ngpu, plan%gpu_lanes(), label//': GPU lanes')
        call assert_int(allowed%cores(), plan%master_threads(), label//': the master has every core')
        call assert_int(nlanes, plan%parts(), label//': one part per lane')
        call assert_true(plan%on_gpu() .eqv. (ngpu > 0), label//': whether the plan is on the GPU')
        call assert_shares_fit(plan, allowed, label)
        call plan%allocation(rec)
        call assert_true(rec%is_gpu() .eqv. (ngpu > 0), label//': the parts'' record names the route')
        call assert_int(ngpu, rec%gpu_lanes(), label//': and the lanes that share the device')
        call rec%kill
        call plan%kill
        call part%kill
        call master%kill
        call allowed%kill
    end subroutine check_case

    ! the host shares of a layout that fits lie within the headroom beside the master's, and on the GPU each device share
    ! holds a part's charged device demand and the shares lie within the device
    subroutine assert_shares_fit( plan, allowed, label )
        use simple_gpu_budget, only: gpu_runtime_reserve
        type(resource_plan), intent(in) :: plan
        type(allowance),     intent(in) :: allowed
        character(len=*),    intent(in) :: label
        call assert_true(plan%charged_master + int(plan%nlanes, int64) * plan%lane_host_bytes() <= allowed%host_bytes(),&
            &label//': the host shares fit the headroom')
        if( .not. plan%l_gpu ) return
        call assert_true(plan%device_share >= plan%charged_device, label//': a device share holds a part')
        call assert_true(int(plan%nlanes, int64) * (plan%device_share + gpu_runtime_reserve(allowed%shares_host())) <=&
            &allowed%device_bytes(), label//': the device shares fit the device')
    end subroutine assert_shares_fit

end submodule simple_resource_plan_tester
