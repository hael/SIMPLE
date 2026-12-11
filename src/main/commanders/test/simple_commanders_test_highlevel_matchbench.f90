!@descr: polar matching layout benchmark of simple_commanders_test_highlevel (measure only, no CTest entry)
submodule (simple_commanders_test_highlevel) simple_commanders_test_highlevel_matchbench
use simple_polar_matching_bench, only: polar_matching_bench, PMB_PER_PAIR, PMB_REPLICA, PMB_BLOCKED, PMB_STATES_INNER,&
    &PMB_MATRIX, PMB_MATRIX_T, PMB_PER_PAIR_CC, PMB_BLOCK_PROD, PMB_SHSRCH, PMB_NKINDS, pmb_fill_result, PMB_NROUTES, PMB_NDIFF,&
    &PMB_DIFF_NAMES,&
    &pmb_route_name, kill_fill_result, compare_fill_results, PMB_ROUTE_3D_DENSE, PMB_ROUTE_3D_SEEDED,&
    &polar_neigh_bench, pnb_pass, PNB_PATH_REPS, PNB_PATH_MEMBERS, PNB_PATH_CONE, PNB_NPATHS, PMB_JOINT_INPL_SCREEN_MAP,&
    &PMB_JOINT_INPL_SCREEN_ROWS
use simple_polarft_calc,         only: SHIFTMAP_JOINT_INPL_SCREEN, SHIFTMAP_WINDOW, PFTC_BLOCK_NB, PFTC_BLOCK_NR
use simple_bench_io,             only: load_average
implicit none
#include "simple_local_flags.inc"

character(len=*), parameter :: MATCHBENCH_TSV                       = 'polar_matching_bench.tsv'
character(len=*), parameter :: MATCHCHECK_TSV                       = 'polar_matching_check.tsv'
character(len=*), parameter :: BLOCKCHECK_TSV                       = 'polar_block_check.tsv'
character(len=*), parameter :: IDENTITY_TSV                         = 'polar_kernel_identity.tsv'
character(len=*), parameter :: FILLS_TSV                            = 'polar_fill_identity.tsv'
character(len=*), parameter :: NEIGH_TSV                            = 'polar_neigh_bench.tsv'
character(len=*), parameter :: NEIGHCHECK_TSV                       = 'polar_neigh_check.tsv'
character(len=*), parameter :: SHIFTMAP_TSV                         = 'polar_shiftmap_bench.tsv'
character(len=*), parameter :: ROWS_TSV                             = 'polar_rows_bench.tsv'
character(len=*), parameter :: ROWSCHECK_TSV                        = 'polar_rows_check.tsv'
character(len=*), parameter :: DEVICECHECK_TSV                      = 'polar_mlx_check.tsv'
character(len=*), parameter :: JOINT_INPL_SCREENCHECK_TSV           = 'polar_mlx_joint_inpl_screen_check.tsv'
integer,          parameter :: DEVICE_JOINT_INPL_SCREEN_NCANDIDATES = 110          !< the joint in-plane screen's candidate pool in suite mlx: the dense fill's least at the real data's refined count
real(dp),         parameter :: JOINT_INPL_SCREEN_LOSS_TOL           = 2.d-6        !< a mode's loss, the device's against the host's rows (frozen)
real(dp),         parameter :: JOINT_INPL_SCREEN_SDEV_TOL           = 1.d-3        !< a width in pixels, the same (frozen)
integer,          parameter :: NPTCLS_DEVICE                        = 256          !< particles of suite mlx unless nptcls is given
integer,          parameter :: NSPACE_FILLS                         = 200          !< directions of suite fills unless nspace is given
integer,          parameter :: NSTATES_FILLS(2)                     = [1, 2]       !< its states unless nstates is given
integer,          parameter :: NPTCLS_FILLS                         = 64           !< its particles unless nptcls is given
integer,          parameter :: NKEEP_IDENTITY                       = 32           !< particles of suite identity unless nptcls is given
integer,          parameter :: NREPS                                = 3            !< timing: best of three after one warm-up
integer,          parameter :: NREPS_CHECK                          = 5            !< identity: repeats at the full team
integer,          parameter :: NPTCLS_ONE_THREAD                    = 200
integer,          parameter :: BLOCKED_BSZ(4)                       = [4, 8, 16, 32]
integer,          parameter :: BLOCKED_RSZ                          = 8            !< 8 references of one half: 1.4 MB, within a performance core's share of L2
integer,          parameter :: MATRIX_RSZ(3)                        = [32, 64, 128]
integer,          parameter :: MATRIX_BSZ(4)                        = [4, 8, 16, 32]
integer,          parameter :: BLOCK_BSZ(3)                         = [4, 8, 16]   !< the block kernel's blocks (at most PFTC_BLOCK_NB)
integer,          parameter :: BLOCK_RSZ                            = 32           !< its tile (PFTC_BLOCK_NR, fixed in the kernel)
real,             parameter :: BLOCK_FLIP_RATE                      = 2.e-5        !< its drawn rotations may differ in max(1, this share) of pairs
real,             parameter :: BLOCK_RTOL                           = 1.e-6        !< its drawn losses within this relative difference
real,             parameter :: BLOCK_TSCALES(2)                     = [1.e25, 0.1] !< the draws' temperature scales of the sensitivity check
integer,          parameter :: BLOCK_BSZ_SENS                       = 16           !< the block of the sensitivity check
integer,          parameter :: NSPACE_NEIGH                         = 5000         !< suite neigh: the late stages' directions unless nspace is given
integer,          parameter :: NSTATES_NEIGH(2)                     = [1, 2]       !< its states unless nstates is given
character(len=2), parameter :: NEIGH_PGRPS(2)                       = ['c1', 'd2']
integer,          parameter :: NEIGH_NREPS                          = 2            !< timed repeats per team
integer,          parameter :: NEIGH_TEAM_ID                        = 4            !< the team of the identity pass
integer,          parameter :: NSPACE_MAPS                          = 2500         !< suite shiftmap: directions unless nspace is given (block_prod's largest case)
integer,          parameter :: NSTATES_MAPS(1)                      = [4]          !< its states unless nstates is given
integer,          parameter :: NCAND_MAPS                           = 16           !< its candidate references per particle (at most nrefs)
integer,          parameter :: NCHECK_MAPS                          = 64           !< its team identity: particles compared at one thread and the full team
integer,          parameter :: NSTATES_ROWS(2)                      = [1, 4]       !< suite rows: its states unless nstates is given
integer,          parameter :: ROWS_CANDIDATE_POOLS(4)              = [16, 64, 80, 256] !< its candidate pools
integer,          parameter :: ROWS_CANDIDATE_POOL_VERDICT          = 80                !< the candidate pool of the verdict, the agreement's and the outcome's
integer,          parameter :: ROWS_PAIRS_THREAD                    = 1100              !< candidate pairs a thread per timed joint in-plane screen
integer,          parameter :: NCHECK_ROWS                          = 32                !< particles of the agreement and of the team identity
integer,          parameter :: NOUTCOME_ROWS                        = 192               !< particles of the refinement's outcome
real(dp),         parameter :: ROWS_AGREE_TOL                       = 1.d-4             !< the agreement at whole direction steps (frozen)
real(dp),         parameter :: ROWS_OUTCOME_LOGP                    = 0.01d0            !< the outcome's resolution in log-probability (frozen)

contains

    module subroutine exec_test_polar_matching_bench( self, cline )
        use simple_polarft_cont_calc, only: run_view_fill_tests
        use simple_test_utils,        only: tests_failed
        !$ use omp_lib,               only: omp_get_num_procs
        class(commander_test_polar_matching_bench), intent(inout) :: self
        class(cmdline),                             intent(inout) :: cline
        integer, parameter   :: NSPACE_ALL(2) = [1000, 2500], NSTATES_ALL(3) = [1, 2, 4]
        integer, allocatable :: nspaces(:), nstates_list(:), nthrs(:), layouts(:)
        type(string) :: suite, fftw_plans
        integer      :: nptcls, nthr_max, ispace, istate
        logical      :: l_check, l_identity, l_fills, l_neigh, l_maps, l_measure, l_planner, l_rows, l_device
        integer      :: ipg, device_failures
        suite    = ''
        nptcls   = 2000
        nthr_max = 1
        device_failures = 0
        !$ nthr_max = omp_get_num_procs()
        if( cline%defined('suite')  ) suite    = cline%get_carg('suite')
        if( cline%defined('nptcls') ) nptcls   = cline%get_iarg('nptcls')
        if( cline%defined('nthr')   ) nthr_max = cline%get_iarg('nthr')
        nspaces      = NSPACE_ALL
        nstates_list = NSTATES_ALL
        if( cline%defined('nspace')  ) nspaces      = [cline%get_iarg('nspace')]
        if( cline%defined('nstates') ) nstates_list = [cline%get_iarg('nstates')]
        l_check    = .false.
        l_identity = .false.
        l_fills    = .false.
        l_neigh    = .false.
        l_maps     = .false.
        l_rows     = .false.
        l_device   = .false.
        select case(suite%to_char())
            case('list')
                write(logfhandle,'(a)') 'Available suites for polar_matching_bench: per_pair, replica, blocked, states_inner,&
                & matrix, matrix_t, block_prod, per_pair_cc, shsrch, check, identity, fills, neigh, shiftmap, rows, mlx'
                return
            case('')
                layouts = [PMB_PER_PAIR, PMB_REPLICA, PMB_BLOCKED, PMB_STATES_INNER, PMB_MATRIX, PMB_MATRIX_T, PMB_BLOCK_PROD]
            case('per_pair')
                layouts = [PMB_PER_PAIR]
            case('replica')
                layouts = [PMB_REPLICA]
            case('blocked')
                layouts = [PMB_BLOCKED]
            case('states_inner')
                layouts = [PMB_STATES_INNER]
            case('matrix')
                layouts = [PMB_MATRIX]
            case('matrix_t')
                layouts = [PMB_MATRIX_T]
            case('block_prod')
                layouts = [PMB_BLOCK_PROD]
            case('per_pair_cc')
                layouts = [PMB_PER_PAIR_CC]
            case('shsrch')
                ! the dense table's shift search per pair (the harness of the dense fill holds the calculator it needs)
                layouts = [PMB_SHSRCH]
            case('check')
                l_check = .true.
            case('identity')
                l_identity = .true.
            case('fills')
                l_fills = .true.
                if( .not. cline%defined('nspace')  ) nspaces      = [NSPACE_FILLS]
                if( .not. cline%defined('nstates') ) nstates_list = NSTATES_FILLS
                if( .not. cline%defined('nptcls')  ) nptcls       = NPTCLS_FILLS
            case('neigh')
                ! the matcher's batch at the full team (BATCHTHRSZ particles per thread)
                l_neigh = .true.
                if( .not. cline%defined('nspace')  ) nspaces      = [NSPACE_NEIGH]
                if( .not. cline%defined('nstates') ) nstates_list = NSTATES_NEIGH
                if( .not. cline%defined('nptcls')  ) nptcls       = nthr_max * BATCHTHRSZ
            case('shiftmap')
                ! the dense fill's joint in-plane screen and window maps, by default on block_prod's largest case, so that both
                ! suites run on the same data and reference memo
                l_maps = .true.
                if( .not. cline%defined('nspace')  ) nspaces      = [NSPACE_MAPS]
                if( .not. cline%defined('nstates') ) nstates_list = NSTATES_MAPS
            case('rows')
                ! the maps' joint in-plane screen against the rows of shifted particles on the maps' case
                l_rows = .true.
                if( .not. cline%defined('nspace')  ) nspaces      = [NSPACE_MAPS]
                if( .not. cline%defined('nstates') ) nstates_list = NSTATES_ROWS
            case('mlx')
                ! the dense rows on the GPU against the block kernel's, on the benchmark's cases
                l_device = .true.
                if( .not. cline%defined('nptcls') ) nptcls = NPTCLS_DEVICE
            case default
                THROW_HARD('no suite '//suite%to_char()//' in polar_matching_bench; use suite=list')
        end select
        ! block_prod and shiftmap plan the calculator's FFTs as production does, measured, unless fftw_plans=estimate
        ! asks for the estimated plans, whose output is reproducible for comparing builds; the other suites estimate
        l_planner  = suite%to_char() == 'block_prod' .or. suite%to_char() == 'shiftmap' .or. suite%to_char() == 'rows'
        fftw_plans = 'estimate'
        if( l_planner ) fftw_plans = 'measure'
        if( cline%defined('fftw_plans') )then
            if( .not. l_planner ) THROW_HARD('fftw_plans is supported only for block_prod, shiftmap and rows')
            fftw_plans = cline%get_carg('fftw_plans')
        endif
        select case(fftw_plans%to_char())
            case('estimate')
                l_measure = .false.
            case('measure')
                l_measure = .true.
            case default
                THROW_HARD('fftw_plans must be estimate or measure')
        end select
        if( nptcls < 1 .or. nthr_max < 1 .or. any(nspaces < 1) .or. any(nstates_list < 1) )then
            THROW_HARD('polar_matching_bench needs nptcls, nthr, nspace and nstates >= 1')
        endif
        ! the teams, the full one first (the tile sweeps run there): all threads, half of them, one thread
        ! (half of 11 is the Mac's five performance cores, half of 24 the Dell's 12)
        nthrs = [nthr_max]
        if( nthr_max > 3 ) nthrs = [nthrs, nthr_max / 2]
        if( nthr_max > 1 ) nthrs = [nthrs, 1]
        if( l_fills )then
            call run_view_fill_tests()
            if( tests_failed > 0 ) THROW_HARD('continuous view fill identity checks failed')
        endif
        do ispace = 1,size(nspaces)
            do istate = 1,size(nstates_list)
                if( l_check )then
                    call check_case(nspaces(ispace), nstates_list(istate), nthr_max)
                else if( l_neigh )then
                    do ipg = 1,size(NEIGH_PGRPS)
                        call neigh_case(nspaces(ispace), nstates_list(istate), NEIGH_PGRPS(ipg), nptcls, nthr_max)
                    enddo
                else if( l_fills )then
                    call fills_case(nspaces(ispace), nstates_list(istate), nptcls, nthr_max)
                else if( l_maps )then
                    call shiftmap_case(nspaces(ispace), nstates_list(istate), nptcls, nthrs, l_measure)
                else if( l_rows )then
                    call rows_case(nspaces(ispace), nstates_list(istate), nptcls, nthrs, l_measure)
                else if( l_device )then
                    call device_case(nspaces(ispace), nstates_list(istate), nptcls, nthr_max, device_failures)
                    if( ispace == size(nspaces) .and. istate == size(nstates_list) .and. device_failures > 0 )&
                        &THROW_HARD('the device fails its acceptance; see '//DEVICECHECK_TSV//' and '//JOINT_INPL_SCREENCHECK_TSV)
                else if( l_identity )then
                    if( cline%defined('nptcls') )then
                        call identity_case(nspaces(ispace), nstates_list(istate), nptcls, nthr_max)
                    else
                        call identity_case(nspaces(ispace), nstates_list(istate), NKEEP_IDENTITY, nthr_max)
                    endif
                else
                    call time_case(nspaces(ispace), nstates_list(istate), nptcls, nthrs, layouts, l_measure)
                endif
            enddo
        enddo
        call simple_end('**** SIMPLE_TEST_POLAR_MATCHING_BENCH NORMAL STOP ****')
    end subroutine exec_test_polar_matching_bench

    !> The timings of one case: per layout and team, best of NREPS after a warm-up; the tile sizes of layouts 2 and 4
    !! are swept at the full team and the fastest is timed at the others
    subroutine time_case( nspace, nstates, nptcls, nthrs, layouts, l_measure )
        use simple_rnd, only: has_global_seed
        integer, intent(in) :: nspace, nstates, nptcls, nthrs(:), layouts(:)
        logical, intent(in) :: l_measure
        class(polar_matching_bench), allocatable, target :: bench
        character(len=:),            allocatable         :: plans
        integer,                     allocatable         :: bszs(:), rszs(:)
        real(dp) :: wall, wall_best
        integer  :: ilay, it, nt, best_b, best_r, ib, ir
        logical  :: l_prod, l_memo, l_gmat, l_cc
        ! the planner of the calculator's FFTs, for the TSV
        plans = 'measure'
        if( has_global_seed() .and. .not. l_measure ) plans = 'estimate'
        l_prod = any(layouts == PMB_PER_PAIR) .or. any(layouts == PMB_PER_PAIR_CC) .or. any(layouts == PMB_BLOCK_PROD) .or.&
            &any(layouts == PMB_SHSRCH)
        l_cc   = any(layouts == PMB_PER_PAIR_CC)
        if( l_cc .and. size(layouts) > 1 ) THROW_HARD('per_pair_cc is timed on its own')
        if( any(layouts == PMB_SHSRCH) .and. size(layouts) > 1 ) THROW_HARD('shsrch is timed on its own')
        l_memo = any(layouts == PMB_REPLICA) .or. any(layouts == PMB_BLOCKED) .or. any(layouts == PMB_STATES_INNER)
        l_gmat = any(layouts == PMB_MATRIX) .or. any(layouts == PMB_MATRIX_T)
        allocate(bench)
        if( l_cc )then
            call bench%new(nspace, nstates, nptcls, maxval(nthrs), l_prod, l_memo, l_gmat, 0, objfun='cc', fftw_measure=l_measure)
        else if( any(layouts == PMB_SHSRCH) )then
            call bench%new(nspace, nstates, nptcls, maxval(nthrs), l_prod, l_memo, l_gmat, 0, fills_route=PMB_ROUTE_3D_DENSE,&
                &fftw_measure=l_measure)
        else
            call bench%new(nspace, nstates, nptcls, maxval(nthrs), l_prod, l_memo, l_gmat, 0, fftw_measure=l_measure)
        endif
        call report_case(bench, nspace, nstates)
        do ilay = 1,size(layouts)
            select case(layouts(ilay))
                case(PMB_BLOCKED)
                    bszs = BLOCKED_BSZ
                    rszs = [BLOCKED_RSZ]
                case(PMB_MATRIX, PMB_MATRIX_T)
                    bszs = MATRIX_BSZ
                    rszs = MATRIX_RSZ
                case(PMB_BLOCK_PROD)
                    bszs = BLOCK_BSZ
                    rszs = [BLOCK_RSZ]
                case DEFAULT
                    bszs = [1]
                    rszs = [1]
            end select
            best_b = bszs(1)
            best_r = rszs(1)
            do it = 1,size(nthrs)
                nt = nthrs(it)
                if( it == 1 )then
                    wall_best = huge(wall_best)
                    do ir = 1,size(rszs)
                        do ib = 1,size(bszs)
                            wall = time_one(bench, layouts(ilay), nspace, nstates, nptcls, nt, bszs(ib), rszs(ir), plans)
                            if( wall < wall_best )then
                                wall_best = wall
                                best_b    = bszs(ib)
                                best_r    = rszs(ir)
                            endif
                        enddo
                    enddo
                else
                    wall = time_one(bench, layouts(ilay), nspace, nstates, nptcls, nt, best_b, best_r, plans)
                endif
            enddo
        enddo
        call bench%kill
        deallocate(bench)
    end subroutine time_case

    !> one timing row: warm-up, best of NREPS, appended to the TSV with the calculator's FFTW planner; returns the best
    !! wall time. Under estimated plans the drawn entries of per_pair and block_prod go to polar_matching_draws_*.bin,
    !! the shift searches' records of shsrch to polar_matching_shsrch_*.bin
    function time_one( bench, layout, nspace, nstates, nptcls, nthr, bsz, rsz, plans ) result( wall_best )
        class(polar_matching_bench), intent(inout) :: bench
        integer,                     intent(in)    :: layout, nspace, nstates, nptcls, nthr, bsz, rsz
        character(len=*),            intent(in)    :: plans
        real(sp), allocatable :: dists(:,:)
        integer,  allocatable :: irots(:,:)
        real(dp), allocatable :: shres(:,:,:)
        real(dp) :: wall_best, walls(NREPS), pairs, us_pair, pairs_per_s, ref_gbps, parts(3)
        real     :: load1
        integer  :: nptcls_use, nwarm, irep, funit, pftsz, nrots, kfromto(2), nrefs
        logical  :: l_new
        call bench%get_sizes(pftsz, nrots, kfromto, nrefs)
        nptcls_use = nptcls
        if( nthr == 1 ) nptcls_use = min(nptcls, NPTCLS_ONE_THREAD)
        nwarm = min(nptcls_use, max(2*nthr, nptcls_use/10))
        load1 = load_average()
        walls(1) = bench%score(layout, nthr, nwarm, bsz, rsz)
        do irep = 1,NREPS
            walls(irep) = bench%score(layout, nthr, nptcls_use, bsz, rsz)
        enddo
        parts       = bench%get_parts() * 1.e6_dp / (real(nptcls_use,dp) * real(nrefs,dp))
        wall_best   = minval(walls)
        pairs       = real(nptcls_use,dp) * real(nrefs,dp)
        us_pair     = wall_best * real(nthr,dp) * 1.e6_dp / pairs
        pairs_per_s = pairs / wall_best
        ref_gbps    = pairs_per_s * bench%ref_bytes_per_pair() / 1.e9_dp
        inquire(file=MATCHBENCH_TSV, exist=l_new)
        l_new = .not. l_new
        open(newunit=funit, file=MATCHBENCH_TSV, position='append', action='write', status='unknown')
        if( l_new ) write(funit,'(a)') 'layout'//achar(9)//'nspace'//achar(9)//'nstates'//achar(9)//'nrefs'//achar(9)//&
            &'nptcls'//achar(9)//'nthr'//achar(9)//'B'//achar(9)//'R'//achar(9)//'pftsz'//achar(9)//'nrots'//achar(9)//&
            &'kfrom'//achar(9)//'kto'//achar(9)//'load1'//achar(9)//'wall_s'//achar(9)//&
            &'wall_rep1'//achar(9)//'wall_rep2'//achar(9)//'wall_rep3'//achar(9)//'us_pair_thread'//achar(9)//&
            &'pairs_per_s'//achar(9)//'ref_GBps'//achar(9)//'memo_GB'//achar(9)//'check'//achar(9)//&
            &'us_sums'//achar(9)//'us_fft'//achar(9)//'us_draw'//achar(9)//'fftw_plans'
        write(funit,'(a,11(a,i0),a,f6.2,4(a,f10.4),a,f9.3,a,es12.5,a,f8.3,a,f8.3,a,a,3(a,f9.3),a,a)') layout_name(layout),&
            &achar(9), nspace, achar(9), nstates, achar(9), nrefs, achar(9), nptcls_use, achar(9), nthr, achar(9), bsz,&
            &achar(9), rsz, achar(9), pftsz, achar(9), nrots, achar(9), kfromto(1), achar(9), kfromto(2),&
            &achar(9), load1, achar(9), wall_best, achar(9), walls(1), achar(9), walls(2), achar(9), walls(3), achar(9),&
            &us_pair, achar(9), pairs_per_s, achar(9), ref_gbps, achar(9), bench%memo_gbytes(), achar(9), '-',&
            &achar(9), parts(1), achar(9), parts(2), achar(9), parts(3), achar(9), plans
        close(funit)
        write(logfhandle,'(4x,a,a,i0,a,i0,a,i0,a,i0,a,f6.2,a,f9.3,a,f8.2,a,f8.2,a)') layout_name(layout), ' nthr=', nthr,&
            &' B=', bsz, ' R=', rsz, ' nptcls=', nptcls_use, ' load=', load1, ' wall=', wall_best, ' s, ', us_pair,&
            &' us/pair/thread, ', ref_gbps, ' GB/s'
        ! the production kernels' drawn entries, reproducible under estimated plans, for comparing builds
        if( (layout == PMB_PER_PAIR .or. layout == PMB_BLOCK_PROD) .and. plans == 'estimate' )then
            call bench%get_entries(dists, irots)
            open(newunit=funit, file='polar_matching_draws_'//trim(layout_name(layout))//'_t'//int2str(nthr)//'.bin',&
                &access='stream', form='unformatted', status='replace', action='write')
            write(funit) nrefs, nptcls_use, dists(:,1:nptcls_use), irots(:,1:nptcls_use)
            close(funit)
        endif
        ! the shift searches' records (cost, shift, rotation, evaluations, alternations), for comparing builds
        if( layout == PMB_SHSRCH .and. plans == 'estimate' )then
            call bench%get_shsrch_results(shres)
            open(newunit=funit, file='polar_matching_shsrch_t'//int2str(nthr)//'.bin', access='stream',&
                &form='unformatted', status='replace', action='write')
            write(funit) shres
            close(funit)
        endif
    end function time_one

    !> The shift maps of one case: the window and the joint in-plane screen map, per team, best of NREPS after a warm-up; then each
    !! map's results on NCHECK_MAPS particles at one thread, held to the full team's and, under estimated plans, written
    !! for comparing builds
    subroutine shiftmap_case( nspace, nstates, nptcls, nthrs, l_measure )
        integer, intent(in) :: nspace, nstates, nptcls, nthrs(:)
        logical, intent(in) :: l_measure
        class(polar_matching_bench), allocatable, target :: bench
        integer,                     parameter           :: MAPS(2)     = [SHIFTMAP_WINDOW, SHIFTMAP_JOINT_INPL_SCREEN]
        character(len=*),            parameter           :: MAPNAMES(2) = [character(len=17) :: 'window', 'joint_inpl_screen']
        real(dp),                    allocatable         :: res_one(:,:,:), res_team(:,:,:)
        real(dp) :: wall
        integer  :: imap, it, pftsz, nrots, kfromto(2), nrefs, ncand, nchk, ndiff, funit
        allocate(bench)
        call bench%new(nspace, nstates, nptcls, maxval(nthrs), .true., .false., .false., 0, fftw_measure=l_measure)
        call report_case(bench, nspace, nstates)
        call bench%get_sizes(pftsz, nrots, kfromto, nrefs)
        ncand = min(NCAND_MAPS, nrefs)
        nchk  = min(NCHECK_MAPS, nptcls)
        do imap = 1,size(MAPS)
            do it = 1,size(nthrs)
                call time_maps(bench, MAPS(imap), nspace, nstates, nptcls, nthrs(it), l_measure)
            enddo
            ! the one-thread results (loss, width, rotation, radius, direction per map) for comparing builds byte for
            ! byte; measured plans may differ between runs in the last bits, so only estimated plans write the file
            wall = bench%score_maps(MAPS(imap), 1, nchk, ncand)
            call bench%get_map_results(res_one)
            if( l_measure )then
                write(logfhandle,'(4x,a,a,a)') 'shiftmap ', trim(MAPNAMES(imap)),&
                    &' identity file not written under measured plans; fftw_plans=estimate writes it'
            else
                open(newunit=funit, file='polar_shiftmap_identity_'//trim(MAPNAMES(imap))//'.bin', access='stream',&
                    &form='unformatted', status='replace', action='write')
                write(funit) res_one
                close(funit)
            endif
            if( maxval(nthrs) > 1 )then
                wall = bench%score_maps(MAPS(imap), maxval(nthrs), nchk, ncand)
                call bench%get_map_results(res_team)
                ndiff = count(any(abs(res_one - res_team) > 0._dp, dim=1))
                write(logfhandle,'(4x,a,a,a,i0,a,i0,a,i0,a,i0,a)') 'shiftmap ', trim(MAPNAMES(imap)), ' team identity: ', nchk,&
                    &' particles x ', ncand, ' candidates, 1 against ', maxval(nthrs), ' threads: ', ndiff, ' maps differ'
            endif
        enddo
        call bench%kill
        deallocate(bench)
    end subroutine shiftmap_case

    !> one shift-map row: warm-up, best of NREPS, appended to the TSV with the map's geometry and the last repeat's
    !! thread microseconds per map of construction, cell selection and posterior reduction
    subroutine time_maps( bench, imap, nspace, nstates, nptcls, nthr, l_measure )
        use simple_rnd, only: has_global_seed
        class(polar_matching_bench), intent(inout) :: bench
        integer,                     intent(in)    :: imap, nspace, nstates, nptcls, nthr
        logical,                     intent(in)    :: l_measure
        character(len=:), allocatable :: mapname, plans
        real(dp) :: walls(NREPS), wall_best, nmaps, us_map, maps_per_s, parts(3), rho_max, prior_w
        real     :: load1
        integer  :: nptcls_use, nwarm, ncand, irep, funit, pftsz, nrots, kfromto(2), nrefs, geom(4)
        logical  :: l_new
        call bench%get_sizes(pftsz, nrots, kfromto, nrefs)
        mapname = 'window'
        if( imap == SHIFTMAP_JOINT_INPL_SCREEN ) mapname = 'joint_inpl_screen'
        ! report the planner used for this run
        plans = 'measure'
        if( has_global_seed() .and. .not. l_measure ) plans = 'estimate'
        ncand      = min(NCAND_MAPS, nrefs)
        nptcls_use = nptcls
        if( nthr == 1 ) nptcls_use = min(nptcls, NPTCLS_ONE_THREAD)
        nwarm = min(nptcls_use, max(2*nthr, nptcls_use/10))
        load1 = load_average()
        walls(1) = bench%score_maps(imap, nthr, nwarm, ncand)
        do irep = 1,NREPS
            walls(irep) = bench%score_maps(imap, nthr, nptcls_use, ncand)
        enddo
        nmaps      = real(nptcls_use,dp) * real(ncand,dp)
        parts      = bench%get_map_parts() * 1.e6_dp / nmaps
        wall_best  = minval(walls)
        us_map     = wall_best * real(nthr,dp) * 1.e6_dp / nmaps
        maps_per_s = nmaps / wall_best
        call bench%get_map_geometry(imap, geom, rho_max, prior_w)
        inquire(file=SHIFTMAP_TSV, exist=l_new)
        l_new = .not. l_new
        open(newunit=funit, file=SHIFTMAP_TSV, position='append', action='write', status='unknown')
        if( l_new ) write(funit,'(a)') 'map'//achar(9)//'nspace'//achar(9)//'nstates'//achar(9)//'nrefs'//achar(9)//&
            &'nptcls'//achar(9)//'ncand'//achar(9)//'nthr'//achar(9)//'pftsz'//achar(9)//'nrots'//achar(9)//&
            &'kfrom'//achar(9)//'k_joint_inpl_screen'//achar(9)//'nrho'//achar(9)//'nalpha'//achar(9)//'norder'//achar(9)//&
            &'rho_max_px'//achar(9)//'prior_w'//achar(9)//'load1'//achar(9)//'wall_s'//achar(9)//&
            &'wall_rep1'//achar(9)//'wall_rep2'//achar(9)//'wall_rep3'//achar(9)//'us_map_thread'//achar(9)//&
            &'maps_per_s'//achar(9)//'us_construct'//achar(9)//'us_select'//achar(9)//'us_reduce'//achar(9)//'fftw_plans'
        write(funit,'(a,13(a,i0),a,f10.4,a,es12.5,a,f6.2,4(a,f10.4),a,f10.3,a,es12.5,3(a,f10.3),a,a)') mapname,&
            &achar(9), nspace, achar(9), nstates, achar(9), nrefs, achar(9), nptcls_use,&
            &achar(9), ncand, achar(9), nthr, achar(9), pftsz, achar(9), nrots, achar(9), kfromto(1), achar(9), geom(4),&
            &achar(9), geom(1), achar(9), geom(2), achar(9), geom(3), achar(9), rho_max, achar(9), prior_w,&
            &achar(9), load1, achar(9), wall_best, achar(9), walls(1), achar(9), walls(2), achar(9), walls(3),&
            &achar(9), us_map, achar(9), maps_per_s, achar(9), parts(1), achar(9), parts(2), achar(9), parts(3),&
            &achar(9), plans
        close(funit)
        write(logfhandle,'(4x,a,a,a,i0,a,i0,a,i0,a,f6.2,a,f9.3,a,f10.2,a,es12.5,a)') 'shiftmap ', mapname, ' nthr=', nthr,&
            &' nptcls=', nptcls_use, ' ncand=', ncand, ' load=', load1, ' wall=', wall_best, ' s, ', us_map,&
            &' us/map/thread, ', maps_per_s, ' maps/s'
    end subroutine time_maps

    !> The maps' joint in-plane screen against the rows of shifted particles on one case: per
    !! map and candidate pool both forms on the same particles and candidate pools, interleaved per team (best of NREPS); at the verdict's candidate pool
    !! the agreement at whole direction steps, the rows' team identity and the refinement's outcome under either joint in-plane screen
    subroutine rows_case( nspace, nstates, nptcls, nthrs, l_measure )
        use simple_rnd, only: has_global_seed
        integer, intent(in) :: nspace, nstates, nptcls, nthrs(:)
        logical, intent(in) :: l_measure
        class(polar_matching_bench), allocatable, target :: bench
        integer,                     parameter           :: MAPS(2)     = [SHIFTMAP_WINDOW, SHIFTMAP_JOINT_INPL_SCREEN]
        character(len=*),            parameter           :: MAPNAMES(2) = [character(len=17) :: 'window', 'joint_inpl_screen']
        real(dp),                    allocatable         :: res_one(:,:,:), res_team(:,:,:), tph(:)
        real(sp),                    allocatable         :: e_map(:,:), e_rows(:,:), e_rows1(:,:)
        logical,                     allocatable         :: f_map(:,:), f_rows(:,:), f_rows1(:,:)
        character(len=:),            allocatable         :: plans
        real(dp) :: wall, wmap(NREPS), wrows(NREPS), pmap(4), prows(4), maxdiff, us_map, us_rows
        real(dp) :: dlogp, bound
        real     :: load1
        integer  :: imap, ip, it, nt, ncandidates, nuse, irep, funit, pftsz, nrots, kfromto(2)
        integer  :: nrefs, ncells, ncoin, ndiff, nworse, nbetter, nchk, i, k, nrefined
        logical  :: l_new
        plans = 'measure'
        if( has_global_seed() .and. .not. l_measure ) plans = 'estimate'
        allocate(bench)
        call bench%new(nspace, nstates, nptcls, maxval(nthrs), .true., .false., .false., 0, fills_route=PMB_ROUTE_3D_DENSE,&
            &fftw_measure=l_measure)
        call report_case(bench, nspace, nstates)
        call bench%get_sizes(pftsz, nrots, kfromto, nrefs)
        ! the table's rows at the stored shift, the candidate pools' source
        wall = bench%score(PMB_BLOCK_PROD, maxval(nthrs), nptcls, PFTC_BLOCK_NB, PFTC_BLOCK_NR)
        call bench%setup_rows
        do imap = 1,size(MAPS)
            do ip = 1,size(ROWS_CANDIDATE_POOLS)
                ncandidates = ROWS_CANDIDATE_POOLS(ip)
                call bench%make_candidate_pools(ncandidates)
                do it = 1,size(nthrs)
                    nt   = nthrs(it)
                    nuse = min(nptcls, nt * ((ROWS_PAIRS_THREAD + ncandidates - 1) / ncandidates))
                    load1 = load_average()
                    wall = bench%score_joint_inpl_screen(MAPS(imap), PMB_JOINT_INPL_SCREEN_MAP,  nt, min(nuse, 2*nt))
                    wall = bench%score_joint_inpl_screen(MAPS(imap), PMB_JOINT_INPL_SCREEN_ROWS, nt, min(nuse, 2*nt))
                    do irep = 1,NREPS
                        wmap(irep)  = bench%score_joint_inpl_screen(MAPS(imap), PMB_JOINT_INPL_SCREEN_MAP,  nt, nuse)
                        pmap        = bench%get_joint_inpl_screen_parts()
                        wrows(irep) = bench%score_joint_inpl_screen(MAPS(imap), PMB_JOINT_INPL_SCREEN_ROWS, nt, nuse)
                        prows       = bench%get_joint_inpl_screen_parts()
                    enddo
                    us_map  = minval(wmap)  * real(nt,dp) * 1.e6_dp / (real(nuse,dp) * real(ncandidates,dp))
                    us_rows = minval(wrows) * real(nt,dp) * 1.e6_dp / (real(nuse,dp) * real(ncandidates,dp))
                    pmap  = pmap  * 1.e6_dp / (real(nuse,dp) * real(ncandidates,dp))
                    prows = prows * 1.e6_dp / (real(nuse,dp) * real(ncandidates,dp))
                    inquire(file=ROWS_TSV, exist=l_new)
                    l_new = .not. l_new
                    open(newunit=funit, file=ROWS_TSV, position='append', action='write', status='unknown')
                    if( l_new ) write(funit,'(a)') 'map'//achar(9)//'nspace'//achar(9)//'nstates'//achar(9)//'nrefs'//achar(9)//&
                        &'ncandidates'//achar(9)//'nptcls'//achar(9)//'nthr'//achar(9)//'nrots'//achar(9)//'kfrom'//achar(9)//'kto'//&
                        &achar(9)//'load1'//achar(9)//'us_map'//achar(9)//'us_rows'//achar(9)//'gain'//achar(9)//&
                        &'map_rep1'//achar(9)//'map_rep2'//achar(9)//'map_rep3'//achar(9)//'rows_rep1'//achar(9)//&
                        &'rows_rep2'//achar(9)//'rows_rep3'//achar(9)//'us_construct'//achar(9)//'us_select'//achar(9)//&
                        &'us_reduce'//achar(9)//'us_copies'//achar(9)//'us_products'//achar(9)//'us_transforms'//achar(9)//&
                        &'us_reductions'//achar(9)//'fftw_plans'
                    write(funit,'(a,9(a,i0),a,f6.2,3(a,f10.3),6(a,f9.4),7(a,f10.3),a,a)') trim(MAPNAMES(imap)), achar(9), nspace,&
                        &achar(9), nstates, achar(9), nrefs, achar(9), bench%get_joint_inpl_screen_ncandidates(), achar(9), nuse, achar(9), nt,&
                        &achar(9), nrots, achar(9), kfromto(1), achar(9), kfromto(2), achar(9), load1, achar(9), us_map,&
                        &achar(9), us_rows, achar(9), us_map / us_rows, achar(9), wmap(1), achar(9), wmap(2), achar(9), wmap(3),&
                        &achar(9), wrows(1), achar(9), wrows(2), achar(9), wrows(3), achar(9), pmap(1), achar(9), pmap(2),&
                        &achar(9), pmap(3), achar(9), prows(1), achar(9), prows(2), achar(9), prows(3), achar(9), prows(4),&
                        &achar(9), plans
                    close(funit)
                    write(logfhandle,'(4x,a,a,a,i0,a,i0,a,i0,a,f6.2,a,f10.2,a,f10.2,a,f7.3)') 'rows ', trim(MAPNAMES(imap)), ' candidate pool=',&
                        &bench%get_joint_inpl_screen_ncandidates(), ' nthr=', nt, ' nptcls=', nuse, ' load=', load1, ' us/pair: map ', us_map,&
                        &' rows ', us_rows, ' gain ', us_map / us_rows
                enddo
                if( ncandidates /= ROWS_CANDIDATE_POOL_VERDICT ) cycle
                ! the agreement at whole direction steps and the rows' team identity, at the verdict's candidate pool
                call bench%rows_agreement(MAPS(imap), NCHECK_ROWS, maxdiff, ncells, ncoin)
                call write_rows_check(trim(MAPNAMES(imap)), nspace, nstates, ncandidates, 'agreement', ncells, maxdiff, ROWS_AGREE_TOL,&
                    &maxdiff <= ROWS_AGREE_TOL)
                nchk = min(NCHECK_ROWS, nptcls)
                if( maxval(nthrs) > 1 )then
                    wall = bench%score_joint_inpl_screen(MAPS(imap), PMB_JOINT_INPL_SCREEN_ROWS, 1, nchk)
                    call bench%get_joint_inpl_screen_results(res_one)
                    wall = bench%score_joint_inpl_screen(MAPS(imap), PMB_JOINT_INPL_SCREEN_ROWS, maxval(nthrs), nchk)
                    call bench%get_joint_inpl_screen_results(res_team)
                    ndiff = count(any(abs(res_one - res_team) > 0._dp, dim=1))
                    call write_rows_check(trim(MAPNAMES(imap)), nspace, nstates, ncandidates, 'rows_team_identity', nchk*ncandidates,&
                        &real(ndiff,dp), 0._dp, ndiff == 0)
                endif
                ! the refinement's outcome under either joint in-plane screen (the sign rule) and its team identity
                nuse = min(NOUTCOME_ROWS, nptcls)
                call bench%joint_inpl_screen_outcome(MAPS(imap), PMB_JOINT_INPL_SCREEN_MAP,  maxval(nthrs), nuse, ncandidates, e_map,  f_map,  tph)
                call bench%joint_inpl_screen_outcome(MAPS(imap), PMB_JOINT_INPL_SCREEN_ROWS, maxval(nthrs), nuse, ncandidates, e_rows, f_rows, tph)
                nworse   = 0
                nbetter  = 0
                nrefined = 0
                do i = 1,nuse
                    do k = 1,size(e_map,1)
                        if( f_map(k,i) .or. f_rows(k,i) ) nrefined = nrefined + 1
                        dlogp = tph(i) * (real(e_rows(k,i),dp) - real(e_map(k,i),dp))
                        if( dlogp >  ROWS_OUTCOME_LOGP ) nworse  = nworse  + 1
                        if( dlogp < -ROWS_OUTCOME_LOGP ) nbetter = nbetter + 1
                    enddo
                enddo
                bound = 2._dp * sqrt(real(nworse + nbetter, dp)) + 1._dp
                write(logfhandle,'(4x,a,a,a,i0,a,i0,a,i0,a,i0,a,f8.2)') 'rows ', trim(MAPNAMES(imap)), ' outcome: pairs refined ',&
                    &nrefined, ', worse under the rows ', nworse, ', better ', nbetter, ' of ', nuse*size(e_map,1), ', bound ', bound
                call write_rows_check(trim(MAPNAMES(imap)), nspace, nstates, ncandidates, 'outcome_worse_less_better', nrefined,&
                    &real(nworse - nbetter,dp), bound, real(nworse - nbetter,dp) <= bound)
                if( maxval(nthrs) > 1 )then
                    call bench%joint_inpl_screen_outcome(MAPS(imap), PMB_JOINT_INPL_SCREEN_ROWS, 1, nuse, ncandidates, e_rows1, f_rows1, tph)
                    ndiff = count(e_rows1 /= e_rows .or. (f_rows1 .neqv. f_rows))
                    call write_rows_check(trim(MAPNAMES(imap)), nspace, nstates, ncandidates, 'outcome_team_identity', size(e_rows),&
                        &real(ndiff,dp), 0._dp, ndiff == 0)
                endif
            enddo
        enddo
        call bench%kill
        deallocate(bench)
    end subroutine rows_case

    !> one row of the rows suite's checks: the check, its count, its value, the bound and whether it passed
    subroutine write_rows_check( mapname, nspace, nstates, ncandidates, check, n, val, bound, l_pass )
        character(len=*), intent(in) :: mapname, check
        integer,          intent(in) :: nspace, nstates, ncandidates, n
        real(dp),         intent(in) :: val, bound
        logical,          intent(in) :: l_pass
        integer :: funit
        logical :: l_new
        inquire(file=ROWSCHECK_TSV, exist=l_new)
        l_new = .not. l_new
        open(newunit=funit, file=ROWSCHECK_TSV, position='append', action='write', status='unknown')
        if( l_new ) write(funit,'(a)') 'map'//achar(9)//'nspace'//achar(9)//'nstates'//achar(9)//'ncandidates'//achar(9)//'check'//&
            &achar(9)//'n'//achar(9)//'value'//achar(9)//'bound'//achar(9)//'pass'
        write(funit,'(a,3(a,i0),a,a,a,i0,2(a,es12.5),a,a)') mapname, achar(9), nspace, achar(9), nstates, achar(9), ncandidates,&
            &achar(9), check, achar(9), n, achar(9), val, achar(9), bound, achar(9), merge('yes', 'no ', l_pass)
        close(funit)
        write(logfhandle,'(4x,a,a,a,a,a,i0,a,es12.5,a,es12.5,a,a)') 'rows ', mapname, ' check ', check, ': n ', n, ', value ',&
            &val, ', bound ', bound, ', pass ', merge('yes', 'no ', l_pass)
    end subroutine write_rows_check

    !> The identity checks of one case on nkeep particles, on the full rows over the rotations (the losses the posterior
    !! draws run over): production (layout 1) at one thread is the reference every layout is held to byte for byte, the
    !! replica at one thread a second reference for layouts 2-4, and each layout's own one-thread run its thread identity.
    !! Production's block kernel is held to production's per-pair draws (rows of polar_block_check.tsv).
    subroutine check_case( nspace, nstates, nthr_max )
        integer, intent(in) :: nspace, nstates, nthr_max
        class(polar_matching_bench), allocatable, target :: bench
        real(sp),                    allocatable         :: vecs_prod(:,:,:), vecs_ref(:,:,:), vecs_one(:,:,:), dists_pp(:,:), dists_first(:,:), temps(:)
        integer,                     allocatable         :: irots_pp(:,:), irots_first(:,:)
        real(dp) :: wall_pp
        integer  :: nkeep, irep, ib, itemp
        nkeep = 64
        if( nspace * nstates > 5000 ) nkeep = 32
        allocate(bench)
        ! production
        call bench%new(nspace, nstates, nkeep, nthr_max, .true., .false., .false., nkeep)
        call report_case(bench, nspace, nstates)
        call check_run(PMB_PER_PAIR, 1, 0, 1, 1, .true.)
        do irep = 1,NREPS_CHECK
            call check_run(PMB_PER_PAIR, nthr_max, irep, 1, 1, .false.)
        enddo
        ! production's block kernel against production's per-pair draws (the same keyed variates), its thread identity
        ! and its independence of the block size, on the same calculator
        wall_pp = bench%score(PMB_PER_PAIR, 1, nkeep, 1, 1)
        call bench%get_entries(dists_pp, irots_pp)
        temps = bench%get_temps()
        write(logfhandle,'(a,3es11.3)') '    posterior temperatures min/median/max: ', minval(temps), median_nocopy(temps),&
            &maxval(temps)
        do ib = 1,size(BLOCK_BSZ)
            call block_run(1, 0, BLOCK_BSZ(ib), 1.)
            do irep = 1,NREPS_CHECK
                call block_run(nthr_max, irep, BLOCK_BSZ(ib), 1.)
            enddo
        enddo
        ! the draws' sensitivity to the last bits of the losses: the argmin (a huge temperature) and a ten times cooler draw
        do itemp = 1,size(BLOCK_TSCALES)
            call bench%scale_temps(BLOCK_TSCALES(itemp))
            wall_pp = bench%score(PMB_PER_PAIR, 1, nkeep, 1, 1)
            call bench%get_entries(dists_pp, irots_pp)
            deallocate(dists_first, irots_first)
            call block_run(1, 0, BLOCK_BSZ_SENS, BLOCK_TSCALES(itemp))
            call block_run(nthr_max, 1, BLOCK_BSZ_SENS, BLOCK_TSCALES(itemp))
        enddo
        call bench%scale_temps(1.)
        call bench%kill
        ! the same data in the benchmark memo
        call bench%new(nspace, nstates, nkeep, nthr_max, .false., .true., .true., nkeep)
        write(logfhandle,'(a,f8.3,a)') '    bin-major copy built in ', bench%get_gmat_build_time(), ' s'
        call check_run(PMB_REPLICA, 1, 0, 1, 1, .true.)
        do irep = 1,NREPS_CHECK
            call check_run(PMB_REPLICA, nthr_max, irep, 1, 1, .false.)
        enddo
        do ib = 1,size(BLOCKED_BSZ)
            call check_run(PMB_BLOCKED, 1, 0, BLOCKED_BSZ(ib), BLOCKED_RSZ, .false.)
            do irep = 1,NREPS_CHECK
                call check_run(PMB_BLOCKED, nthr_max, irep, BLOCKED_BSZ(ib), BLOCKED_RSZ, .false.)
            enddo
        enddo
        call check_run(PMB_STATES_INNER, 1, 0, 1, 1, .false.)
        do irep = 1,NREPS_CHECK
            call check_run(PMB_STATES_INNER, nthr_max, irep, 1, 1, .false.)
        enddo
        do ib = 1,size(MATRIX_BSZ)
            call check_run(PMB_MATRIX, 1, 0, MATRIX_BSZ(ib), 64, .false.)
            do irep = 1,NREPS_CHECK
                call check_run(PMB_MATRIX, nthr_max, irep, MATRIX_BSZ(ib), 64, .false.)
            enddo
            call check_run(PMB_MATRIX_T, 1, 0, MATRIX_BSZ(ib), 64, .false.)
            do irep = 1,NREPS_CHECK
                call check_run(PMB_MATRIX_T, nthr_max, irep, MATRIX_BSZ(ib), 64, .false.)
            enddo
        enddo
        call bench%kill
        deallocate(bench)

    contains

        ! one scoring of the kept particles, compared with the references (or made the reference)
        subroutine check_run( layout, nthr, irep, bsz, rsz, l_make_ref )
            integer, intent(in) :: layout, nthr, irep, bsz, rsz
            logical, intent(in) :: l_make_ref
            real(sp), allocatable :: vecs(:,:,:)
            real(dp) :: wall, max_abs, max_rel, d, max_prod_abs
            integer  :: nrefs, p, iref, i, n_vec_diff, n_argmin_diff, n_prod_diff, n_prod_ptcls, n_vec_diff_one, funit
            logical  :: l_ptcl_diff
            logical  :: l_new
            wall = bench%score(layout, nthr, nkeep, bsz, rsz)
            call bench%get_vecs(vecs)
            nrefs = size(vecs,2)
            if( l_make_ref )then
                if( layout == PMB_PER_PAIR )then
                    vecs_prod = vecs
                else
                    vecs_ref = vecs
                endif
            endif
            ! the rows against production's, byte for byte
            n_prod_diff  = 0
            n_prod_ptcls = 0
            max_prod_abs = 0._dp
            do i = 1,nkeep
                l_ptcl_diff = .false.
                do iref = 1,nrefs
                    if( any(vecs(:,iref,i) /= vecs_prod(:,iref,i)) )then
                        n_prod_diff = n_prod_diff + 1
                        l_ptcl_diff = .true.
                    endif
                    max_prod_abs = max(max_prod_abs, maxval(abs(real(vecs(:,iref,i),dp) - real(vecs_prod(:,iref,i),dp))))
                enddo
                if( l_ptcl_diff ) n_prod_ptcls = n_prod_ptcls + 1
            enddo
            ! the rows against this layout's own one-thread run (irep 0), thread identity
            n_vec_diff_one = -1
            if( irep == 0 )then
                vecs_one = vecs
            else
                n_vec_diff_one = 0
                do i = 1,nkeep
                    do iref = 1,nrefs
                        if( any(vecs(:,iref,i) /= vecs_one(:,iref,i)) ) n_vec_diff_one = n_vec_diff_one + 1
                    enddo
                enddo
            endif
            ! the rows against the replica's (layouts 2-4)
            n_vec_diff    = -1
            n_argmin_diff = -1
            max_abs       = -1._dp
            max_rel       = -1._dp
            if( layout /= PMB_PER_PAIR .and. allocated(vecs_ref) )then
                n_vec_diff    = 0
                n_argmin_diff = 0
                max_abs       = 0._dp
                max_rel       = 0._dp
                do i = 1,nkeep
                    do iref = 1,nrefs
                        if( any(vecs(:,iref,i) /= vecs_ref(:,iref,i)) ) n_vec_diff = n_vec_diff + 1
                        if( minloc(vecs(:,iref,i),dim=1) /= minloc(vecs_ref(:,iref,i),dim=1) ) n_argmin_diff = n_argmin_diff + 1
                        do p = 1,size(vecs,1)
                            d       = abs(real(vecs(p,iref,i),dp) - real(vecs_ref(p,iref,i),dp))
                            max_abs = max(max_abs, d)
                            max_rel = max(max_rel, d / max(abs(real(vecs_ref(p,iref,i),dp)), 1.e-30_dp))
                        enddo
                    enddo
                enddo
            endif
            inquire(file=MATCHCHECK_TSV, exist=l_new)
            l_new = .not. l_new
            open(newunit=funit, file=MATCHCHECK_TSV, position='append', action='write', status='unknown')
            if( l_new ) write(funit,'(a)') 'layout'//achar(9)//'nspace'//achar(9)//'nstates'//achar(9)//'nrefs'//achar(9)//&
                &'nptcls'//achar(9)//'nthr'//achar(9)//'rep'//achar(9)//'B'//achar(9)//'R'//achar(9)//'pairs'//achar(9)//&
                &'vec_diff_vs_prod'//achar(9)//'vec_diff_vs_replica'//achar(9)//'argmin_diff_vs_replica'//achar(9)//&
                &'max_abs_diff'//achar(9)//'max_rel_diff'//achar(9)//'wall_s'//achar(9)//'vec_diff_ptcls_vs_prod'//achar(9)//&
                &'max_abs_diff_vs_prod'//achar(9)//'vec_diff_vs_own_1thr'
            write(funit,'(a,12(a,i0),2(a,es12.5),a,f10.4,a,i0,a,es12.5,a,i0)') layout_name(layout), achar(9), nspace, achar(9), nstates,&
                &achar(9), nrefs, achar(9), nkeep, achar(9), nthr, achar(9), irep, achar(9), bsz, achar(9), rsz, achar(9),&
                &nrefs*nkeep, achar(9), n_prod_diff, achar(9), n_vec_diff, achar(9), n_argmin_diff, achar(9), max_abs,&
                &achar(9), max_rel, achar(9), wall, achar(9), n_prod_ptcls, achar(9), max_prod_abs, achar(9), n_vec_diff_one
            close(funit)
            write(logfhandle,'(4x,a,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,es10.3)') layout_name(layout), ' nthr=', nthr,&
                &' rep=', irep, ' B=', bsz, ' R=', rsz, ' vec_diff_vs_prod=', n_prod_diff, ' vec_diff=', n_vec_diff,&
                &' argmin_diff=', n_argmin_diff, ' max_rel=', max_rel
        end subroutine check_run

        ! one scoring of the kept particles by production's block kernel against the per-pair draws: rotations differing,
        ! the largest relative difference of the drawn loss where the rotation agrees, and the entries against the first
        ! one-thread block run (thread identity; independence of the block size)
        subroutine block_run( nthr, irep, bsz, tscale )
            integer, intent(in) :: nthr, irep, bsz
            real,    intent(in) :: tscale
            real(sp), allocatable :: dists(:,:)
            integer,  allocatable :: irots(:,:)
            real(dp) :: wall, max_rel, d
            integer  :: nrefs, iref, i, nrot_diff, ninvalid, ndiff_first, nallowed, funit
            logical  :: l_new, l_ok
            wall = bench%score(PMB_BLOCK_PROD, nthr, nkeep, bsz, BLOCK_RSZ)
            call bench%get_entries(dists, irots)
            nrefs     = size(dists,1)
            nrot_diff = 0
            ninvalid  = 0
            max_rel   = 0._dp
            do i = 1,nkeep
                do iref = 1,nrefs
                    if( irots(iref,i) /= irots_pp(iref,i) )then
                        nrot_diff = nrot_diff + 1
                    else if( dists_pp(iref,i) > 0.5 * huge(1.) )then
                        if( .not. (dists(iref,i) > 0.5 * huge(1.)) ) ninvalid = ninvalid + 1
                    else
                        d       = abs(real(dists(iref,i),dp) - real(dists_pp(iref,i),dp))
                        max_rel = max(max_rel, d / max(abs(real(dists_pp(iref,i),dp)), 1.e-30_dp))
                    endif
                enddo
            enddo
            ndiff_first = 0
            if( .not. allocated(dists_first) )then
                dists_first = dists
                irots_first = irots
            else
                ndiff_first = count(dists /= dists_first) + count(irots /= irots_first)
            endif
            nallowed = max(1, int(BLOCK_FLIP_RATE * real(nrefs*nkeep)))
            l_ok     = nrot_diff <= nallowed .and. max_rel <= real(BLOCK_RTOL,dp) .and. ninvalid == 0 .and. ndiff_first == 0
            inquire(file=BLOCKCHECK_TSV, exist=l_new)
            l_new = .not. l_new
            open(newunit=funit, file=BLOCKCHECK_TSV, position='append', action='write', status='unknown')
            if( l_new ) write(funit,'(a)') 'layout'//achar(9)//'nspace'//achar(9)//'nstates'//achar(9)//'nrefs'//achar(9)//&
                &'nptcls'//achar(9)//'nthr'//achar(9)//'rep'//achar(9)//'B'//achar(9)//'pairs'//achar(9)//&
                &'rot_diff_vs_per_pair'//achar(9)//'rot_diff_allowed'//achar(9)//'max_rel_diff_vs_per_pair'//achar(9)//&
                &'invalid_mismatch'//achar(9)//'entries_diff_vs_first_1thr'//achar(9)//'wall_s'//achar(9)//'within_tolerance'//&
                &achar(9)//'temp_scale'
            write(funit,'(a,10(a,i0),a,es12.5,2(a,i0),a,f10.4,a,a,a,es10.3)') layout_name(PMB_BLOCK_PROD), achar(9), nspace,&
                &achar(9), nstates, achar(9), nrefs, achar(9), nkeep, achar(9), nthr, achar(9), irep, achar(9), bsz, achar(9),&
                &nrefs*nkeep, achar(9), nrot_diff, achar(9), nallowed, achar(9), max_rel, achar(9), ninvalid, achar(9),&
                &ndiff_first, achar(9), wall, achar(9), trim(merge('yes','no ',l_ok)), achar(9), tscale
            close(funit)
            write(logfhandle,'(4x,a,a,i0,a,i0,a,i0,a,i0,a,i0,a,es10.3,a,i0,a,es10.3)') layout_name(PMB_BLOCK_PROD), ' nthr=', nthr,&
                &' rep=', irep, ' B=', bsz, ' rot_diff_vs_per_pair=', nrot_diff, ' of ', nrefs*nkeep, ' max_rel=', max_rel,&
                &' entries_diff_vs_first_1thr=', ndiff_first, ' temp_scale=', tscale
        end subroutine block_run

    end subroutine check_case

    !> The production kernels of one case on nkeep particles, euclid and cc (prod_kernels): the one-thread result is
    !! written to polar_kernel_identity_<objfun>_<nspace>x<nstates>.bin for a comparison between builds, and NREPS_CHECK
    !! runs at the full team are compared with it byte for byte (rows of polar_kernel_identity.tsv)
    subroutine identity_case( nspace, nstates, nkeep, nthr_max )
        !$ use omp_lib, only: omp_get_wtime
        integer, intent(in) :: nspace, nstates, nkeep, nthr_max
        character(len=*),            parameter           :: OBJFUNS(2) = ['euclid', 'cc    ']
        class(polar_matching_bench), allocatable, target :: bench
        real(sp),                    allocatable         :: v1(:,:,:,:), bd1(:,:), v(:,:,:,:), bd(:,:)
        integer,                     allocatable         :: bi1(:,:), bi(:,:)
        character(len=:),            allocatable         :: fname
        character(len=32) :: casestr
        real(dp)          :: wall
        integer           :: iobj, irep, funit, ikind, iref, i, ndiff(PMB_NKINDS), ndiff_best
        integer           :: pftsz, nrots, kfromto(2), nrefs
        logical           :: l_new
        allocate(bench)
        write(casestr,'(i0,a,i0)') nspace, 'x', nstates
        do iobj = 1,size(OBJFUNS)
            call bench%new(nspace, nstates, nkeep, nthr_max, .true., .false., .false., 0, objfun=trim(OBJFUNS(iobj)))
            call report_case(bench, nspace, nstates)
            call bench%get_sizes(pftsz, nrots, kfromto, nrefs)
            call bench%prod_kernels(1, nkeep, v1, bd1, bi1)
            fname = 'polar_kernel_identity_'//trim(OBJFUNS(iobj))//'_'//trim(casestr)//'.bin'
            open(newunit=funit, file=fname, access='stream', form='unformatted', action='write', status='replace')
            write(funit) nrots, nrefs, nkeep, PMB_NKINDS
            write(funit) v1, bd1, bi1
            close(funit)
            write(logfhandle,'(4x,a,a)') 'one-thread kernels written to ', fname
            do irep = 1,NREPS_CHECK
                wall = 0._dp
                !$ wall = omp_get_wtime()
                call bench%prod_kernels(nthr_max, nkeep, v, bd, bi)
                !$ wall = omp_get_wtime() - wall
                ndiff      = 0
                ndiff_best = 0
                do i = 1,nkeep
                    do iref = 1,nrefs
                        do ikind = 1,PMB_NKINDS
                            if( any(v(:,iref,i,ikind) /= v1(:,iref,i,ikind)) ) ndiff(ikind) = ndiff(ikind) + 1
                        enddo
                        if( bd(iref,i) /= bd1(iref,i) .or. bi(iref,i) /= bi1(iref,i) ) ndiff_best = ndiff_best + 1
                    enddo
                enddo
                inquire(file=IDENTITY_TSV, exist=l_new)
                l_new = .not. l_new
                open(newunit=funit, file=IDENTITY_TSV, position='append', action='write', status='unknown')
                if( l_new ) write(funit,'(a)') 'objfun'//achar(9)//'nspace'//achar(9)//'nstates'//achar(9)//'nrefs'//&
                    &achar(9)//'nptcls'//achar(9)//'nthr'//achar(9)//'rep'//achar(9)//'pairs'//achar(9)//&
                    &'diff_unshifted'//achar(9)//'diff_shifted'//achar(9)//'diff_bank_row'//achar(9)//&
                    &'diff_bank_vals'//achar(9)//'diff_best'//achar(9)//'wall_s'
                write(funit,'(a,12(a,i0),a,f10.4)') trim(OBJFUNS(iobj)), achar(9), nspace, achar(9), nstates, achar(9),&
                    &nrefs, achar(9), nkeep, achar(9), nthr_max, achar(9), irep, achar(9), nrefs*nkeep, achar(9), ndiff(1),&
                    &achar(9), ndiff(2), achar(9), ndiff(3), achar(9), ndiff(4), achar(9), ndiff_best, achar(9), wall
                close(funit)
                write(logfhandle,'(4x,a,a,i0,a,i0,a,4(1x,i0),a,i0)') trim(OBJFUNS(iobj)), ' nthr=', nthr_max,&
                    &' rep=', irep, ' rows differing from one thread:', ndiff, ' best: ', ndiff_best
            enddo
            call bench%kill
        enddo
        deallocate(bench)
    end subroutine identity_case

    !> The dense rows on the GPU (the calculator's device through its port) against score_block_posterior's on the
    !! same pairs, both halves: the row minima and the distances drawn at the same rotation within 2e-6 of the row's
    !! largest distance, the changed draws at most twice the control's (the host's per-pair kernel against its block
    !! kernel on the same pairs, keys and temperatures) plus two and at most 10 in 10,000 pairs, invalid entries
    !! invalid on both sides, the same bytes from a second run and from tiles of another size. Rows of
    !! polar_mlx_check.tsv; the run fails on any of them, and on MLX's peak memory less the resident references
    !! above the budget's tile. The times are reported, never judged
    subroutine device_case( nspace, nstates, nptcls, nthr_max, nfailed )
        use, intrinsic :: iso_fortran_env,        only: int64
        use simple_polar_matching_bench,          only: PMB_DEVICE_GPU
        use simple_test_pftc_host_device_fixture, only: device_rows_agreement
        integer, intent(in)    :: nspace, nstates, nptcls, nthr_max
        integer, intent(inout) :: nfailed !< the suite's halves that failed, over its cases
        integer,                     parameter           :: TILE_OTHER = 7
        class(polar_matching_bench), allocatable, target :: bench
        type(device_rows_agreement) :: agree(2)
        logical                     :: l_repeat(2), l_tile(2), l_new, l_pass
        real(dp)                    :: us_host, us_dev
        integer(int64)              :: over_refs, tile
        integer                     :: capacity, ih, funit, nfail, nfail_joint_inpl_screen
        logical                     :: l_mem
        allocate(bench)
        call bench%new(nspace, nstates, nptcls, nthr_max, .true., .false., .false., 0, fills_route=PMB_ROUTE_3D_DENSE,&
            &device=PMB_DEVICE_GPU)
        call report_case(bench, nspace, nstates)
        call bench%check_device_rows(TILE_OTHER, agree, l_repeat, l_tile, us_host, us_dev, capacity, over_refs, tile)
        l_mem = over_refs <= tile
        call joint_inpl_screen_check(bench, nspace, nstates, nptcls, nthr_max, TILE_OTHER, nfail_joint_inpl_screen)
        nfail = 0
        inquire(file=DEVICECHECK_TSV, exist=l_new)
        l_new = .not. l_new
        open(newunit=funit, file=DEVICECHECK_TSV, position='append', action='write', status='unknown')
        if( l_new ) write(funit,'(a)') 'nspace'//achar(9)//'nstates'//achar(9)//'half'//achar(9)//'pairs'//achar(9)//&
            &'max_rel'//achar(9)//'bound_rel'//achar(9)//'changed_draws'//achar(9)//'changed_per_10000'//achar(9)//&
            &'control_changed'//achar(9)//'rate_rule'//achar(9)//'kind_mismatch'//achar(9)//'outside_1e-6'//achar(9)//&
            &'repeat_same'//achar(9)//'tile_same'//achar(9)//'tile_capacity'//achar(9)//'us_pair_host'//achar(9)//&
            &'us_pair_device'//achar(9)//'nthr'//achar(9)//'pass'//achar(9)//'peak_less_refs'//achar(9)//'tile_bytes'//&
            &achar(9)//'memory_rule'
        do ih = 1,2
            l_pass = agree(ih)%max_rel <= 2.e-6_dp .and. agree(ih)%draws_within_rate() .and. agree(ih)%nkind == 0 .and.&
                &l_repeat(ih) .and. l_tile(ih) .and. l_mem
            if( .not. l_pass ) nfail = nfail + 1
            write(funit,'(i0,a,i0,a,a,a,i0,a,es11.4,a,es11.4,a,i0,a,f0.3,a,i0,a,l1,a,i0,a,i0,a,l1,a,l1,a,i0,a,f0.4,a,f0.4,a,i0,a,l1,a,i0,a,i0,a,l1)')&
                &nspace, achar(9), nstates, achar(9), merge('even', 'odd ', ih == 1), achar(9), agree(ih)%npairs, achar(9),&
                &agree(ih)%max_rel, achar(9), 2.e-6_dp, achar(9), agree(ih)%nchanged, achar(9),&
                &1.e4_dp * real(agree(ih)%nchanged, dp) / real(max(1, agree(ih)%npairs), dp), achar(9),&
                &agree(ih)%nchanged_host, achar(9), agree(ih)%draws_within_rate(), achar(9), agree(ih)%nkind, achar(9),&
                &agree(ih)%ncells, achar(9), l_repeat(ih), achar(9), l_tile(ih), achar(9), capacity, achar(9), us_host,&
                &achar(9), us_dev, achar(9), nthr_max, achar(9), l_pass, achar(9), over_refs, achar(9), tile, achar(9), l_mem
            write(logfhandle,'(4x,a,a,i0,a,es10.3,a,i0,a,i0,a,l1,a,i0,a,i0,a,l1,a,l1)') merge('even', 'odd ', ih == 1),&
                &' half: pairs ', agree(ih)%npairs, ', largest relative difference ', agree(ih)%max_rel, ', changed draws ',&
                &agree(ih)%nchanged, ' (control ', agree(ih)%nchanged_host, ', within the rate rule ',&
                &agree(ih)%draws_within_rate(), '), kind mismatches ', agree(ih)%nkind, ', outside 1e-6 ', agree(ih)%ncells,&
                &', repeatable ', l_repeat(ih), ', independent of the tile ', l_tile(ih)
        enddo
        close(funit)
        write(logfhandle,'(4x,a,i0,a,f0.4,a,i0,a,f0.4)') 'tile capacity ', capacity, ' particles; block kernel ', us_host,&
            &' us a pair at ', nthr_max, ' threads, device ', us_dev
        write(logfhandle,'(4x,a,i0,a,i0,a,l1)') 'MLX''s peak less the resident references ', over_refs,&
            &' bytes against the tile''s ', tile, ': within ', l_mem
        call bench%kill
        deallocate(bench)
        ! every case is run and written before the suite fails
        nfailed = nfailed + nfail + nfail_joint_inpl_screen
    end subroutine device_case

    !> The joint in-plane screen on the GPU (the calculator's device through its port) against the host's rows on the same candidate
    !! pairs (check_device_joint_inpl_screen), both halves, odd particles on the disk and even ones on the window: a mode's loss
    !! within JOINT_INPL_SCREEN_LOSS_TOL of max(1, the loss) and its width within JOINT_INPL_SCREEN_SDEV_TOL pixels where the mode is the
    !! same, the changed modes counted, the same bytes from a second run and from tiles of another size, MLX's peak
    !! less the resident references within the budget's tile; then what the refinement ends with after either joint in-plane screen
    !! on each map: the pairs worse under the device's joint in-plane screen less those better, beyond ROWS_OUTCOME_LOGP, within
    !! twice the root of their sum plus one. Rows of polar_mlx_joint_inpl_screen_check.tsv; nfail counts the failed checks
    subroutine joint_inpl_screen_check( bench, nspace, nstates, nptcls, nthr_max, tile_other, nfail )
        use, intrinsic :: iso_fortran_env,        only: int64
        use simple_polar_matching_bench,          only: PMB_JOINT_INPL_SCREEN_DEVICE, PMB_JOINT_INPL_SCREEN_ROWS
        use simple_test_pftc_host_device_fixture, only: device_joint_inpl_screen_agreement
        class(polar_matching_bench), intent(inout) :: bench
        integer,                     intent(in)    :: nspace, nstates, nptcls, nthr_max, tile_other
        integer,                     intent(out)   :: nfail
        integer,          parameter :: MAPS(2)     = [SHIFTMAP_WINDOW, SHIFTMAP_JOINT_INPL_SCREEN]
        character(len=*), parameter :: MAPNAMES(2) = [character(len=17) :: 'window', 'joint_inpl_screen']
        type(device_joint_inpl_screen_agreement) :: sagree(2)
        real(sp), allocatable :: e_rows(:,:), e_dev(:,:)
        logical,  allocatable :: f_rows(:,:), f_dev(:,:)
        real(dp), allocatable :: tph(:)
        logical        :: l_repeat(2), l_tile(2), l_pass, l_mem
        real(dp)       :: us_host, us_dev, dlogp, bound
        integer(int64) :: over_refs, tile
        integer        :: ih, imap, nuse, i, k, nworse, nbetter, nrefined
        nfail = 0
        call bench%check_device_joint_inpl_screen(DEVICE_JOINT_INPL_SCREEN_NCANDIDATES, tile_other, sagree, l_repeat, l_tile, us_host, us_dev, over_refs, tile)
        l_mem = over_refs <= tile
        do ih = 1, 2
            l_pass = sagree(ih)%max_loss <= JOINT_INPL_SCREEN_LOSS_TOL .and. sagree(ih)%max_sdev <= JOINT_INPL_SCREEN_SDEV_TOL .and. l_repeat(ih) .and.&
                &l_tile(ih) .and. l_mem
            if( .not. l_pass ) nfail = nfail + 1
            call write_joint_inpl_screen_row(merge('even', 'odd ', ih == 1), sagree(ih)%npairs, sagree(ih)%nmode, sagree(ih)%max_loss,&
                &sagree(ih)%max_sdev, sagree(ih)%max_xy, l_repeat(ih) .and. l_tile(ih), over_refs, tile, us_host, us_dev, l_pass)
        end do
        nuse = min(NOUTCOME_ROWS, nptcls)
        do imap = 1, 2
            call bench%joint_inpl_screen_outcome(MAPS(imap), PMB_JOINT_INPL_SCREEN_ROWS,   nthr_max, nuse, DEVICE_JOINT_INPL_SCREEN_NCANDIDATES, e_rows, f_rows, tph)
            call bench%joint_inpl_screen_outcome(MAPS(imap), PMB_JOINT_INPL_SCREEN_DEVICE, nthr_max, nuse, DEVICE_JOINT_INPL_SCREEN_NCANDIDATES, e_dev,  f_dev,  tph)
            nworse   = 0
            nbetter  = 0
            nrefined = 0
            do i = 1, nuse
                do k = 1, size(e_rows,1)
                    if( f_rows(k,i) .or. f_dev(k,i) ) nrefined = nrefined + 1
                    dlogp = tph(i) * (real(e_dev(k,i),dp) - real(e_rows(k,i),dp))
                    if( dlogp >  ROWS_OUTCOME_LOGP ) nworse  = nworse  + 1
                    if( dlogp < -ROWS_OUTCOME_LOGP ) nbetter = nbetter + 1
                end do
            end do
            bound  = 2._dp * sqrt(real(nworse + nbetter, dp)) + 1._dp
            l_pass = real(nworse - nbetter, dp) <= bound
            if( .not. l_pass ) nfail = nfail + 1
            write(logfhandle,'(4x,a,a,a,i0,a,i0,a,i0,a,i0,a,f8.2,a,l1)') 'joint in-plane screen ', trim(MAPNAMES(imap)), ' outcome: pairs refined ',&
                &nrefined, ', worse under the device ', nworse, ', better ', nbetter, ' of ', nuse*size(e_rows,1), ', bound ', bound,&
                &', pass ', l_pass
            call write_joint_inpl_screen_row('outcome_'//trim(MAPNAMES(imap)), nrefined, nworse - nbetter, 0._dp, bound, 0._dp, .true., -1_int64,&
                &-1_int64, 0._dp, 0._dp, l_pass)
        end do

    contains

        subroutine write_joint_inpl_screen_row( what, n, nmode, max_loss, max_sdev, max_xy, l_same, over, tile_b, ush, usd, l_ok )
            character(len=*), intent(in) :: what
            integer,          intent(in) :: n, nmode
            real(dp),         intent(in) :: max_loss, max_sdev, max_xy, ush, usd
            logical,          intent(in) :: l_same, l_ok
            integer(int64),   intent(in) :: over, tile_b
            integer :: funit
            logical :: l_new
            inquire(file=JOINT_INPL_SCREENCHECK_TSV, exist=l_new)
            l_new = .not. l_new
            open(newunit=funit, file=JOINT_INPL_SCREENCHECK_TSV, position='append', action='write', status='unknown')
            if( l_new ) write(funit,'(a)') 'nspace'//achar(9)//'nstates'//achar(9)//'what'//achar(9)//'n'//achar(9)//&
                &'modes_changed_or_worse_less_better'//achar(9)//'max_loss'//achar(9)//'max_sdev_or_bound'//achar(9)//'max_xy'//&
                &achar(9)//'repeat_and_tile_same'//achar(9)//'peak_less_refs'//achar(9)//'tile_bytes'//achar(9)//&
                &'us_pair_host'//achar(9)//'us_pair_device'//achar(9)//'nthr'//achar(9)//'pass'
            write(funit,'(i0,a,i0,a,a,a,i0,a,i0,3(a,es11.4),a,l1,2(a,i0),2(a,f0.4),a,i0,a,l1)') nspace, achar(9), nstates,&
                &achar(9), what, achar(9), n, achar(9), nmode, achar(9), max_loss, achar(9), max_sdev, achar(9), max_xy,&
                &achar(9), l_same, achar(9), over, achar(9), tile_b, achar(9), ush, achar(9), usd, achar(9), nthr_max,&
                &achar(9), l_ok
            close(funit)
            write(logfhandle,'(4x,a,a,a,i0,a,i0,a,es10.3,a,es10.3,a,es10.3,a,l1,a,i0,a,i0,a,f0.4,a,f0.4,a,l1)') 'joint in-plane screen ', what,&
                &': n ', n, ', modes changed (or worse less better) ', nmode, ', largest loss difference ', max_loss,&
                &', width (or bound) ', max_sdev, ', shift ', max_xy, ', repeatable and tile-independent ', l_same,&
                &', peak less references ', over, ' of the tile ', tile_b, ', us a pair host ', ush, ' device ', usd, ', pass ', l_ok
        end subroutine write_joint_inpl_screen_row

    end subroutine joint_inpl_screen_check

    !> The frozen-input harness of the probabilistic routes: each
    !! route's batch pipeline (the fill, the selection and the extras the matchers run, in parts as the distributed
    !! parts run it) on the bench's synthetic references and particles at one thread, one batch and one part (the
    !! reference), then repeated as it is, at the full team, in batches of a third, in three parts, all three together,
    !! and in three parts with the earlier parts' committed outputs perturbed before the later parts' fills (the
    !! input-boundary regression of the iteration's model); the entries differing from the reference are counted by
    !! particle and reference identity per category (rows of polar_fill_identity.tsv: the rows' distances, in-plane
    !! indices, refined shifts, temperatures, seeds, assignments, extras). Every draw is keyed on the run, the pass,
    !! the iteration, the particle and the draw, so every configuration must give the reference's entries: the run
    !! fails on any differing entry.
    subroutine fills_case( nspace, nstates, nptcls, nthr_max )
        !$ use omp_lib, only: omp_get_wtime
        integer, intent(in) :: nspace, nstates, nptcls, nthr_max
        integer,                     parameter           :: NCONF = 6
        class(polar_matching_bench), allocatable, target :: bench
        character(len=:),            allocatable         :: route
        type(pmb_fill_result) :: ref, res
        integer               :: conf_nthr(NCONF), conf_bsz(NCONF), conf_nparts(NCONF)
        logical               :: conf_pert(NCONF)
        integer               :: iroute, iconf, ndiff(PMB_NDIFF), nfail, funit, bsz3, nparts3, idiff
        real(dp)              :: wall
        logical               :: l_new
        bsz3        = max(1, (nptcls + 2) / 3)
        nparts3     = min(3, nptcls)
        ! the pipeline at one and nthr_max threads, two batch sizes, one and three parts, the earlier parts perturbed
        conf_nthr   = [1,       nthr_max, 1,       1,       nthr_max, 1      ]
        conf_bsz    = [nptcls,  nptcls,   bsz3,    nptcls,  bsz3,     nptcls ]
        conf_nparts = [1,       1,        1,       nparts3, nparts3,  nparts3]
        conf_pert   = [.false., .false.,  .false., .false., .false.,  .true. ]
        nfail = 0
        allocate(bench)
        do iroute = 1,PMB_NROUTES
            route = pmb_route_name(iroute)
            call bench%new(nspace, nstates, nptcls, nthr_max, .true., .false., .false., 0, fills_route=iroute)
            call report_case(bench, nspace, nstates)
            write(logfhandle,'(4x,a)') 'route '//route//': the reference fill at one thread, one batch, one part'
            call bench%run_fill(1, nptcls, 1, ref)
            if( iroute == PMB_ROUTE_3D_DENSE .or. iroute == PMB_ROUTE_3D_SEEDED ) call check_dense_refinement(ref, nspace, nstates)
            do iconf = 1,NCONF
                wall = 0._dp
                !$ wall = omp_get_wtime()
                call bench%run_fill(conf_nthr(iconf), conf_bsz(iconf), conf_nparts(iconf), res, l_perturb=conf_pert(iconf))
                !$ wall = omp_get_wtime() - wall
                call compare_fill_results(ref, res, ndiff)
                inquire(file=FILLS_TSV, exist=l_new)
                l_new = .not. l_new
                open(newunit=funit, file=FILLS_TSV, position='append', action='write', status='unknown')
                if( l_new )then
                    write(funit,'(a)',advance='no') 'route'//achar(9)//'nspace'//achar(9)//'nstates'//achar(9)//'nptcls'//&
                        &achar(9)//'nthr'//achar(9)//'batchsz'//achar(9)//'nparts'//achar(9)//'perturbed'//achar(9)//'entries'
                    do idiff = 1,PMB_NDIFF
                        write(funit,'(a)',advance='no') achar(9)//'diff_'//trim(PMB_DIFF_NAMES(idiff))
                    enddo
                    write(funit,'(a)') achar(9)//'wall_s'
                endif
                write(funit,'(a,8(a,i0))',advance='no') route, achar(9), nspace, achar(9), nstates, achar(9), nptcls,&
                    &achar(9), conf_nthr(iconf), achar(9), conf_bsz(iconf), achar(9), conf_nparts(iconf), achar(9), &
                    &merge(1, 0, conf_pert(iconf)), achar(9), res%nentries
                do idiff = 1,PMB_NDIFF
                    write(funit,'(a,i0)',advance='no') achar(9), ndiff(idiff)
                enddo
                write(funit,'(a,f10.4)') achar(9), wall
                close(funit)
                write(logfhandle,'(4x,a,a,i0,a,i0,a,i0,a,l1,a,i0,a,7(1x,i0),a,f8.3,a)') route, ' nthr=', conf_nthr(iconf),&
                    &' batchsz=', conf_bsz(iconf), ' nparts=', conf_nparts(iconf), ' perturbed=', conf_pert(iconf),&
                    &' entries=', res%nentries,&
                    &' differing from the reference (dists inpls shifts temps seeds assignment extras):', ndiff, ' in ', wall, ' s'
                if( any(ndiff /= 0) )then
                    nfail = nfail + 1
                    write(logfhandle,'(4x,a)') 'FAIL: a configuration of route '//route//' differs from its reference'
                endif
            enddo
            call bench%kill
        enddo
        call kill_fill_result(ref)
        call kill_fill_result(res)
        deallocate(bench)
        if( nfail > 0 ) THROW_HARD('the fill harness differs between configurations; see '//FILLS_TSV)
        write(logfhandle,'(a)') '>>> the fill harness gives identical rows, selections and extras in every configuration'
    end subroutine fills_case

    !> the dense 3D fill's refinement on the reference fill: the budget projs_ns split over the states' blocks, so no block
    !! holds more refined entries than its share (ceil(projs_ns / nstates)) and no particle more than projs_ns up to
    !! rounding; the shift map records a refinement only where it beats the stored shift, so the particles left without a
    !! refined entry in some block are reported, not held to zero
    subroutine check_dense_refinement( res, nspace, nstates )
        type(pmb_fill_result), intent(in) :: res
        integer,               intent(in) :: nspace, nstates
        integer :: i, s, nlack, nover, nref_s, ntot, nmax, nper, nmax_blk
        nper = res%projs_ns
        if( nstates > 1 ) nper = min(nspace, (res%projs_ns + nstates - 1) / nstates)
        nlack    = 0
        nover    = 0
        nmax     = 0
        nmax_blk = 0
        do i = 1,res%nptcls
            ntot = 0
            do s = 1,nstates
                nref_s = count(res%shifts(1,(s-1)*nspace+1:s*nspace,i) < 0.5 * huge(1._sp))
                if( nref_s == 0 ) nlack = nlack + 1
                if( nref_s > nper ) nover = nover + 1
                nmax_blk = max(nmax_blk, nref_s)
                ntot = ntot + nref_s
            enddo
            nmax = max(nmax, ntot)
            if( ntot > res%projs_ns + nstates - 1 ) nover = nover + 1
        enddo
        write(logfhandle,'(4x,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') '3D_dense refinement: budget ', res%projs_ns, &
            &', states ', nstates, ', share per state ', nper, ', most refined per particle ', nmax, ' and per state ', &
            &nmax_blk, ', over the share or budget ', nover, ', particles without a refined entry in a state ', nlack
        if( nover > 0 ) THROW_HARD('the dense fill refines more than a state''s share or the budget')
    end subroutine check_dense_refinement

    !> The neighbourhood route of one case: per path and team (the full one,
    !! then one thread), NEIGH_NREPS repeats of the per-pair routine and of the block path at the particles' temperatures
    !! (timed; their entries against the first repeat at the full team), and the per-pair routine over the blocks of
    !! the cell order (reported: how a fill in blocks would score a path left per pair); the block path once at a
    !! team of NEIGH_TEAM_ID (identity); then the check: at the temperature scale that makes the draw the best
    !! rotation, the best rotations differ in at most max(1, BLOCK_FLIP_RATE of the pairs) and the distances lie
    !! within BLOCK_RTOL where they agree; the drawn rotations' differences at the particles' temperatures are reported
    subroutine neigh_case( nspace, nstates, pgrp, nptcls, nthr_max )
        use, intrinsic :: iso_fortran_env, only: int64
        integer,          intent(in) :: nspace, nstates, nptcls, nthr_max
        character(len=*), intent(in) :: pgrp
        class(polar_neigh_bench), allocatable :: bench
        type(pnb_pass),           allocatable :: pp, bk, po, pp_first, bk_first, bk_team, pp_best, bk_best
        integer,                  allocatable :: teams(:)
        real(dp) :: best_rel, drawn_rel
        real     :: cone, load
        integer  :: nsubs, path, it, irep, pftsz, nrots, kfromto(2), ncap, maxcell, ndiff_pp, ndiff_bk, ndiff_team
        integer  :: best_rot, drawn_rot, nallowed, npooled_diff, funit, npairs
        logical  :: l_new, l_ok, l_ident
        ! solve3D's subspace: 126 representatives per 2,500 directions, even
        nsubs = max(2, round2even(real(nint(126. * real(nspace) / 2500.))))
        allocate(bench, pp, bk, po, pp_first, bk_first, bk_team, pp_best, bk_best)
        call bench%new(nspace, nstates, nsubs, pgrp, nptcls, nthr_max)
        call bench%get_neigh_sizes(pftsz, nrots, kfromto, nsubs, ncap, maxcell, cone)
        write(logfhandle,'(a,a,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,f5.1,a,3(1x,f7.1))') '>>> POLAR_NEIGH_BENCH case pgrp=',&
            &trim(pgrp), ' nspace=', nspace, ' nstates=', nstates, ' nsubs=', nsubs, ' nptcls=', nptcls, ' pftsz=', pftsz,&
            &' k=', kfromto(1), '..', kfromto(2), ' candidate pool<=', ncap, ' cell<=', maxcell, ' cone=', cone,&
            &' pairs/particle (reps, members, cone):', real(bench%npairs(PNB_PATH_REPS)) / real(nptcls),&
            &real(bench%npairs(PNB_PATH_MEMBERS)) / real(nptcls), real(bench%npairs(PNB_PATH_CONE)) / real(nptcls)
        teams = [nthr_max]
        if( nthr_max > 1 ) teams = [teams, 1]
        do path = 1,PNB_NPATHS
            npairs  = bench%npairs(path)
            l_ident = .true.
            do it = 1,size(teams)
                do irep = 1,NEIGH_NREPS
                    load = load_average()
                    call bench%score_path(path, .false., teams(it), 1., pp)
                    call bench%score_path(path, .true.,  teams(it), 1., bk)
                    call bench%score_path(path, .false., teams(it), 1., po, l_cellorder=.true.)
                    ndiff_pp = 0
                    ndiff_bk = 0
                    if( it == 1 .and. irep == 1 )then
                        pp_first = pp
                        bk_first = bk
                    else
                        ndiff_pp = ndiff_pass(pp, pp_first)
                        ndiff_bk = ndiff_pass(bk, bk_first)
                    endif
                    ndiff_pp = ndiff_pp + ndiff_pass(po, pp_first)
                    l_ident = l_ident .and. ndiff_pp == 0 .and. ndiff_bk == 0
                    inquire(file=NEIGH_TSV, exist=l_new)
                    l_new = .not. l_new
                    open(newunit=funit, file=NEIGH_TSV, position='append', action='write', status='unknown')
                    if( l_new ) write(funit,'(a)') 'path'//achar(9)//'pgrp'//achar(9)//'nspace'//achar(9)//'nstates'//&
                        &achar(9)//'nsubs'//achar(9)//'nptcls'//achar(9)//'nthr'//achar(9)//'rep'//achar(9)//'B_even'//&
                        &achar(9)//'B_odd'//achar(9)//'needed_pairs'//achar(9)//'scored_pairs'//achar(9)//'wasted_pairs'//&
                        &achar(9)//'calls'//achar(9)//'rows_per_call'//achar(9)//'refs_per_call'//achar(9)//'slot_fill'//&
                        &achar(9)//'per_pair_tsec'//achar(9)//'per_pair_wall'//achar(9)//'block_tsec'//achar(9)//&
                        &'block_wall'//achar(9)//'ratio_tsec'//achar(9)//'ratio_wall'//achar(9)//'per_pair_us'//achar(9)//&
                        &'block_us'//achar(9)//'load'//achar(9)//'per_pair_diff_vs_first'//achar(9)//'block_diff_vs_first'//&
                        &achar(9)//'per_pair_cellorder_tsec'//achar(9)//'ratio_cellorder'
                    write(funit,'(a,a,a,9(a,i0),3(a,i0),3(a,f10.4),4(a,es12.5),4(a,f10.4),a,f6.2,2(a,i0),a,es12.5,a,f10.4)')&
                        &path_name(path),&
                        &achar(9), trim(pgrp), achar(9), nspace, achar(9), nstates, achar(9), nsubs, achar(9), nptcls,&
                        &achar(9), teams(it), achar(9), irep, achar(9), bk%bsz(1), achar(9), bk%bsz(2), achar(9), npairs,&
                        &achar(9), bk%nscored, achar(9), bk%nwasted, achar(9), bk%ncalls,&
                        &achar(9), real(bk%nrows) / real(max(1_int64,bk%ncalls)),&
                        &achar(9), real(bk%ncols) / real(max(1_int64,bk%ncalls)),&
                        &achar(9), real(bk%nscored) / real(max(1_int64,bk%nslots)),&
                        &achar(9), pp%tsec, achar(9), pp%wall, achar(9), bk%tsec, achar(9), bk%wall,&
                        &achar(9), bk%tsec / max(pp%tsec, 1.e-12_dp), achar(9), bk%wall / max(pp%wall, 1.e-12_dp),&
                        &achar(9), 1.e6_dp * pp%tsec / real(npairs,dp), achar(9), 1.e6_dp * bk%tsec / real(npairs,dp),&
                        &achar(9), load, achar(9), ndiff_pp, achar(9), ndiff_bk, achar(9), po%tsec,&
                        &achar(9), po%tsec / max(pp%tsec, 1.e-12_dp)
                    close(funit)
                    write(logfhandle,'(4x,a,a,i0,a,i0,a,f8.3,a,f8.3,a,f6.3,a,i0,a,i0)') path_name(path), ' nthr=', teams(it),&
                        &' rep=', irep, ' per_pair_tsec=', pp%tsec, ' block_tsec=', bk%tsec, ' ratio=',&
                        &bk%tsec / max(pp%tsec, 1.e-12_dp), ' diff_vs_first=', ndiff_pp, '/', ndiff_bk
                enddo
            enddo
            ndiff_team = -1
            if( nthr_max > NEIGH_TEAM_ID )then
                call bench%score_path(path, .true., NEIGH_TEAM_ID, 1., bk_team)
                ndiff_team = ndiff_pass(bk_team, bk_first)
                l_ident    = l_ident .and. ndiff_team == 0
            endif
            ! the check: the best rotations and their distances, then the drawn rotations at the particles' temperatures
            call bench%score_path(path, .false., nthr_max, BLOCK_TSCALES(1), pp_best)
            call bench%score_path(path, .true.,  nthr_max, BLOCK_TSCALES(1), bk_best)
            call compare_pass(bk_best,  pp_best,  best_rot,  best_rel)
            call compare_pass(bk_first, pp_first, drawn_rot, drawn_rel)
            npooled_diff = -1
            if( path == PNB_PATH_REPS ) npooled_diff = bench%pooled_changes(bk_first%dists)
            nallowed = max(1, int(BLOCK_FLIP_RATE * real(npairs)))
            l_ok     = best_rot <= nallowed .and. best_rel <= real(BLOCK_RTOL,dp)
            inquire(file=NEIGHCHECK_TSV, exist=l_new)
            l_new = .not. l_new
            open(newunit=funit, file=NEIGHCHECK_TSV, position='append', action='write', status='unknown')
            if( l_new ) write(funit,'(a)') 'path'//achar(9)//'pgrp'//achar(9)//'nspace'//achar(9)//'nstates'//achar(9)//&
                &'nptcls'//achar(9)//'nthr'//achar(9)//'pairs'//achar(9)//'best_rot_diff'//achar(9)//'allowed'//achar(9)//&
                &'best_max_rel'//achar(9)//'drawn_rot_diff'//achar(9)//'drawn_max_rel'//achar(9)//'team4_diff_vs_first'//&
                &achar(9)//'pooled_changes'//achar(9)//'within_tolerance'//achar(9)//'identical'
            write(funit,'(a,a,a,7(a,i0),a,es12.5,a,i0,a,es12.5,2(a,i0),2(a,a))') path_name(path), achar(9), trim(pgrp),&
                &achar(9), nspace, achar(9), nstates, achar(9), nptcls, achar(9), nthr_max, achar(9), npairs, achar(9),&
                &best_rot, achar(9), nallowed, achar(9), best_rel, achar(9), drawn_rot, achar(9), drawn_rel, achar(9),&
                &ndiff_team, achar(9), npooled_diff, achar(9), trim(merge('yes','no ',l_ok)), achar(9),&
                &trim(merge('yes','no ',l_ident))
            close(funit)
            write(logfhandle,'(4x,a,a,i0,a,i0,a,es10.3,a,i0,a,es10.3,a,i0,a,i0,a,a,a,a)') path_name(path), ' best_rot_diff=',&
                &best_rot, ' of ', npairs, ' best_max_rel=', best_rel, ' drawn_rot_diff=', drawn_rot, ' drawn_max_rel=',&
                &drawn_rel, ' team4_diff=', ndiff_team, ' pooled_changes=', npooled_diff, ' within_tolerance=',&
                &trim(merge('yes','no ',l_ok)), ' identical=', trim(merge('yes','no ',l_ident))
        enddo
        call bench%kill
        deallocate(bench, pp, bk, po, pp_first, bk_first, bk_team, pp_best, bk_best)

    contains

        ! entries differing bit for bit
        integer function ndiff_pass( a, b )
            type(pnb_pass), intent(in) :: a, b
            ndiff_pass = count(a%dists /= b%dists) + count(a%irots /= b%irots)
        end function ndiff_pass

        ! the block path against the per-pair routine: rotations differing; the largest relative difference of the
        ! distance where they agree
        subroutine compare_pass( a, ref, nrot, max_rel )
            type(pnb_pass), intent(in)  :: a, ref
            integer,        intent(out) :: nrot
            real(dp),       intent(out) :: max_rel
            integer :: j
            nrot    = 0
            max_rel = 0._dp
            do j = 1,size(ref%dists)
                if( a%irots(j) /= ref%irots(j) )then
                    nrot = nrot + 1
                else
                    max_rel = max(max_rel, abs(real(a%dists(j),dp) - real(ref%dists(j),dp)) /&
                        &max(abs(real(ref%dists(j),dp)), 1.e-30_dp))
                endif
            enddo
        end subroutine compare_pass

        function path_name( path_here ) result( name )
            integer, intent(in) :: path_here
            character(len=:), allocatable :: name
            select case(path_here)
                case(PNB_PATH_REPS)
                    name = 'a_reps'
                case(PNB_PATH_MEMBERS)
                    name = 'b_members'
                case(PNB_PATH_CONE)
                    name = 'c_cone'
                case DEFAULT
                    name = 'unknown'
            end select
        end function path_name

    end subroutine neigh_case

    subroutine report_case( bench, nspace, nstates )
        class(polar_matching_bench), intent(in) :: bench
        integer,                     intent(in) :: nspace, nstates
        integer :: pftsz, nrots, kfromto(2), nrefs
        call bench%get_sizes(pftsz, nrots, kfromto, nrefs)
        write(logfhandle,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') '>>> POLAR_MATCHING_BENCH case nspace=', nspace,&
            &' nstates=', nstates, ' nrefs=', nrefs, ' pftsz=', pftsz, ' nrots=', nrots, ' k=', kfromto(1), '..',&
            &kfromto(2)
    end subroutine report_case

    function layout_name( layout ) result( name )
        integer, intent(in) :: layout
        character(len=:), allocatable :: name
        select case(layout)
            case(PMB_PER_PAIR)
                name = 'per_pair'
            case(PMB_PER_PAIR_CC)
                name = 'per_pair_cc'
            case(PMB_REPLICA)
                name = 'replica'
            case(PMB_BLOCKED)
                name = 'blocked'
            case(PMB_STATES_INNER)
                name = 'states_inner'
            case(PMB_MATRIX)
                name = 'matrix'
            case(PMB_BLOCK_PROD)
                name = 'block_prod'
            case(PMB_MATRIX_T)
                name = 'matrix_t'
            case(PMB_SHSRCH)
                name = 'shsrch'
            case DEFAULT
                name = 'unknown'
        end select
    end function layout_name

end submodule simple_commanders_test_highlevel_matchbench
