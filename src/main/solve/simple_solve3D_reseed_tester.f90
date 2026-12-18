!@descr: unit tests of solve3D stage rules, symmetry randomization, and solve3D_cavgs state reseeding
! In-memory labels and scores of the even (1..ncavgs) and odd (ncavgs+1..2*ncavgs) halves of the
! class averages; no volume or job. The symmetry randomization and sticky-release tests each write one
! small project file.
module simple_solve3D_reseed_tester
use simple_solve3D_utils, only: reseed_state_labels, solve3D_symsrch_stage, solve3D_stage_skipping, &
    &symmetry_randomize_poses, solve3D_size_lplims
use simple_test_utils
implicit none
private
public :: run_all_solve3D_reseed_tests

contains

    subroutine run_all_solve3D_reseed_tests()
        write(*,'(A)') '**** running all solve3D_cavgs stage rule tests ****'
        call test_symsrch_stage()
        call test_stage_skipping()
        call test_size_lplims()
        call test_ptcl_lplims()
        call test_gold_standard_stages()
        call test_symmetry_randomize()
        call test_no_weak_state()
        call test_one_empty_state()
        call test_all_in_one_state()
        call test_weak_by_fraction()
        call test_too_few_to_reseed()
        call test_final_layout()
    end subroutine run_all_solve3D_reseed_tests

    ! the symmetry axis search: after stage 4 in a run that searches an axis, stage 3 otherwise
    subroutine test_symsrch_stage()
        write(*,'(A)') 'test_symsrch_stage'
        call assert_int(3, solve3D_symsrch_stage(.false.), 'no axis search: stage 3')
        call assert_int(4, solve3D_symsrch_stage(.true.),  'axis search after stage 4')
    end subroutine test_symsrch_stage

    ! the class-average route's size limits: mskdiam/8 within 10-30 A, mskdiam/26.7 within 4.5-6 A
    subroutine test_size_lplims()
        real :: lims(2)
        write(*,'(A)') 'test_size_lplims'
        lims = solve3D_size_lplims(160.)
        call assert_real(20.,    lims(1), 1.e-4, '160 A mask (PfCRT): starts at 20 A')
        call assert_real(6.,     lims(2), 1.e-4, '160 A mask: ends at 6 A')
        lims = solve3D_size_lplims(80.)
        call assert_real(10.,    lims(1), 1.e-4, '80 A mask (streptavidin): starts at 10 A')
        call assert_real(4.5,    lims(2), 1.e-4, '80 A mask: the 4.5 A bound')
        lims = solve3D_size_lplims(100.)
        call assert_real(12.5,   lims(1), 1.e-4, '100 A mask: mskdiam/8')
        lims = solve3D_size_lplims(50.)
        call assert_real(10.,    lims(1), 1.e-4, '50 A mask: the 10 A floor')
        lims = solve3D_size_lplims(300.)
        call assert_real(30.,    lims(1), 1.e-4, '300 A mask: the 30 A cap')
        call assert_real(6.,     lims(2), 1.e-4, '300 A mask: the 6 A bound')
    end subroutine test_size_lplims

    ! the particle ladder: linear in A from mskdiam/8 within 10-30 A to mskdiam/26.7 within 4.5-6 A over the
    ! stages; an explicit lpstart replaces the first limit, an explicit lpstop only coarsens the last
    subroutine test_ptcl_lplims()
        use simple_solve3D_utils, only: lpinfo, nstages_refine3D, l_cavgs_mode, l_refine3D_trs_override, &
            &set_lplims_from_size
        use simple_parameters,    only: parameters
        use simple_sp_project,    only: sp_project
        use simple_type_defs,     only: lp_crop_inf
        use simple_string_utils,  only: int2str
        real,              parameter   :: LPS_EXPORT_GATE(8) = [19.375, 17.4375, 15.5, 13.5625, 11.625, 9.6875, 7.75, 5.8125]
        real,              parameter   :: LPS_PFCRT(8)       = [20., 18., 16., 14., 12., 10., 8., 6.]
        real,              parameter   :: LPS_PORF(5)        = [21.25, 19.071429, 16.892857, 14.714286, 12.535714]
        real,              parameter   :: LPS_STREPT(5)      = [10., 9.214286, 8.428571, 7.642857, 6.857143]
        class(parameters), allocatable :: params
        class(sp_project), allocatable :: proj
        type(lp_crop_inf), allocatable :: saved_lpinfo(:)
        integer :: saved_nstages, i
        logical :: saved_cavgs_mode, saved_trs_override
        write(*,'(A)') 'test_ptcl_lplims'
        allocate(params, proj)
        saved_nstages      = nstages_refine3D
        saved_cavgs_mode   = l_cavgs_mode
        saved_trs_override = l_refine3D_trs_override
        if( allocated(lpinfo) ) call move_alloc(lpinfo, saved_lpinfo)
        l_refine3D_trs_override = .false.
        params%box     = 288
        params%smpd    = 0.822
        params%mskdiam = 155.
        nstages_refine3D = 8
        l_cavgs_mode     = .true.
        call set_lplims_from_size(params, proj, l_cavgs=.false.)
        call assert_false(l_cavgs_mode, 'the particle ladder clears the class-average mode')
        call assert_int(8, size(lpinfo), 'one rung per stage')
        do i = 1,8
            call assert_real(LPS_EXPORT_GATE(i), lpinfo(i)%lp, 1.e-4, 'export gate, stage '//int2str(i)//': linear in A')
        end do
        params%mskdiam = 160.
        call set_lplims_from_size(params, proj, l_cavgs=.false.)
        do i = 1,8
            call assert_real(LPS_PFCRT(i), lpinfo(i)%lp, 1.e-4, 'PfCRT, stage '//int2str(i)//': linear in A')
        end do
        params%mskdiam = 170.
        call set_lplims_from_size(params, proj, l_cavgs=.false.)
        do i = 1,5
            call assert_real(LPS_PORF(i), lpinfo(i)%lp, 1.e-4, 'PorF, stage '//int2str(i)//': linear in A')
        end do
        call assert_real(6., lpinfo(8)%lp, 1.e-4, 'PorF: the 6 A bound')
        params%mskdiam = 80.
        call set_lplims_from_size(params, proj, l_cavgs=.false.)
        do i = 1,5
            call assert_real(LPS_STREPT(i), lpinfo(i)%lp, 1.e-4, 'streptavidin, stage '//int2str(i)//': linear in A')
        end do
        call assert_real(4.5, lpinfo(8)%lp, 1.e-4, 'streptavidin: the 4.5 A bound')
        ! an explicit lpstart replaces the first limit; an explicit lpstop only coarsens the last
        params%mskdiam = 155.
        call set_lplims_from_size(params, proj, l_cavgs=.false., lpstart=25.)
        call assert_real(25.,    lpinfo(1)%lp, 1.e-4, 'lpstart 25: the first rung as given')
        call assert_real(5.8125, lpinfo(8)%lp, 1.e-4, 'lpstart 25: the last rung from the size rule')
        call set_lplims_from_size(params, proj, l_cavgs=.false., lpstop=3.8)
        call assert_real(5.8125, lpinfo(8)%lp, 1.e-4, 'a finer lpstop leaves the last rung (it caps the FSC limits)')
        call set_lplims_from_size(params, proj, l_cavgs=.false., lpstop=8.)
        call assert_real(19.375, lpinfo(1)%lp, 1.e-4, 'lpstop 8: the first rung from the size rule')
        call assert_real(8.,     lpinfo(8)%lp, 1.e-4, 'a coarser lpstop sets the last rung')
        call set_lplims_from_size(params, proj, l_cavgs=.false., lpstart=8., lpstop=12.)
        call assert_true(all(abs(lpinfo(:)%lp - 12.) < 1.e-4), 'a start finer than the stop: flat at the stop')
        ! fewer stages: the same two ends over the stages the run executes
        nstages_refine3D = 5
        call set_lplims_from_size(params, proj, l_cavgs=.false.)
        call assert_int(5, size(lpinfo), 'five stages: five rungs')
        call assert_real(19.375, lpinfo(1)%lp, 1.e-4, 'five stages: starts at mskdiam/8')
        call assert_real(5.8125, lpinfo(5)%lp, 1.e-4, 'five stages: ends at mskdiam/26.7')
        deallocate(lpinfo)
        if( allocated(saved_lpinfo) ) call move_alloc(saved_lpinfo, lpinfo)
        nstages_refine3D        = saved_nstages
        l_cavgs_mode            = saved_cavgs_mode
        l_refine3D_trs_override = saved_trs_override
        deallocate(params, proj)
    end subroutine test_ptcl_lplims

    ! stage omission and the mid-stage resolution exit: single-state runs only
    subroutine test_stage_skipping()
        write(*,'(A)') 'test_stage_skipping'
        call assert_true(solve3D_stage_skipping(1),        'single state: stages may be skipped')
        call assert_false(solve3D_stage_skipping(2),       'two states: no stage skipped')
        call assert_false(solve3D_stage_skipping(4),       'four states: no stage skipped')
    end subroutine test_stage_skipping

    ! Exercise emitted stage commands, including a skipped transition, stale matching limits and the sampling.
    subroutine test_gold_standard_stages()
        use simple_solve3D_utils, only: lpinfo, cline_refine3D, set_cline_refine3D, solve3D_addon_ctx, &
            &l_nonuniform, l_srch4symaxis, l_cavg_ini, l_state_continue_mode, &
            &l_refine3D_mode_override, l_refine3D_lp_override, l_refine3D_lpstop_override, &
            &l_refine3D_trs_override, l_prob_beta_end_override, update_frac, nptcls_eff, nstages_refine3D, &
            &set_lplims_from_size, l_cavgs_mode, strip_refine3D_planning_keys
        use simple_parameters,    only: parameters
        use simple_cmdline,       only: cmdline
        use simple_type_defs,     only: lp_crop_inf
        use simple_sp_project,    only: sp_project
        use simple_string,        only: string
        use simple_defs_conv,     only: OVERLAP_3D, OVERLAP_3D_STAGE
        use simple_defs,          only: logfhandle
        use simple_final_rec,     only: final_rec_mask_settings
        class(parameters), allocatable :: params
        class(cmdline),    allocatable :: saved_cline, rec_child
        class(sp_project), allocatable :: proj
        type(lp_crop_inf), allocatable :: saved_lpinfo(:), base_lpinfo(:)
        type(solve3D_addon_ctx) :: addon
        type(string)            :: cwd, root, final_automsk
        logical                 :: saved_flags(10)
        real                    :: saved_update_frac, planned_lp(8)
        ! the first five rungs of the eight-stage size ladder for these masks (A)
        real,             parameter :: START_DIAMS(6) = [50., 80., 155., 160., 170., 400.]
        real,             parameter :: P1_LPS(6)      = [10.,       10.,       19.375,  20., 21.25,     30.]
        real,             parameter :: P2_LPS(6)      = [9.214286,  9.214286,  17.4375, 18., 19.071429, 26.571429]
        real,             parameter :: P3_LPS(6)      = [8.428571,  8.428571,  15.5,    16., 16.892857, 23.142857]
        real,             parameter :: P4_LPS(6)      = [7.642857,  7.642857,  13.5625, 14., 14.714286, 19.714286]
        real,             parameter :: P5_LPS(6)      = [6.857143,  6.857143,  11.625,  12., 12.535714, 16.285714]
        character(len=7), parameter :: mask_modes(3)  = [character(len=7) :: 'no', 'density', 'nu']
        integer :: saved_nptcls_eff, saved_nstages, nfail0, istage, imode, i
        integer :: saved_logfhandle, log_unit
        write(*,'(A)') 'test_gold_standard_stages'
        nfail0 = tests_failed
        call enter_fixture('solve3D_gold_standard', cwd, root)
        allocate(params, saved_cline, proj)
        saved_cline = cline_refine3D
        saved_flags = [l_nonuniform, l_srch4symaxis, l_cavg_ini, l_state_continue_mode, &
            &l_refine3D_mode_override, l_refine3D_lp_override, l_refine3D_lpstop_override, &
            &l_refine3D_trs_override, l_prob_beta_end_override, l_cavgs_mode]
        saved_update_frac = update_frac
        saved_nptcls_eff  = nptcls_eff
        saved_nstages     = nstages_refine3D
        call move_alloc(lpinfo, saved_lpinfo)
        allocate(lpinfo(8))
        lpinfo%lp = [20., 16., 12., 10., 8., 6., 5., 4.5]
        lpinfo%box_crop = 64
        lpinfo%trslim   = 2.
        base_lpinfo = lpinfo
        l_nonuniform = .true.
        l_srch4symaxis = .false.
        l_cavg_ini = .false.
        l_state_continue_mode = .false.
        l_refine3D_mode_override = .false.
        l_refine3D_lp_override = .false.
        l_refine3D_lpstop_override = .false.
        l_refine3D_trs_override = .false.
        l_prob_beta_end_override = .false.
        update_frac = 0.25
        nptcls_eff = 10000
        nstages_refine3D = 8
        params%nsample = 1000
        params%nstates = 1
        params%box = 64
        params%smpd = 2.
        params%gold_std_stage = 0
        params%automsk = 'density'
        params%projfile = 'stages.simple'
        call proj%os_ptcl3D%new(2, is_ptcl=.true.)
        call proj%os_ptcl3D%set_all2single('state', 1.)
        call proj%os_ptcl3D%set_all2single('res05', 5.3)
        call proj%update_projinfo(params%projfile)
        call proj%write(params%projfile)
        ! Size ladder: stages 1-2 match at their rungs whatever the FSC; from stage 3 a FSC=0.5 finer than the rung
        ! advances the stage, a coarser one never holds it back.
        saved_logfhandle = logfhandle
        open(newunit=log_unit, status='scratch', action='write')
        logfhandle = log_unit
        params%box  = 240
        params%smpd = 1.3
        call write_res05(40.)
        do i = 1,size(START_DIAMS)
            params%mskdiam = START_DIAMS(i)
            call set_lplims_from_size(params, proj, l_cavgs=.false.)
            planned_lp = lpinfo%lp
            call set_cline_refine3D(params, 1, 1, .false.)
            call assert_real(P1_LPS(i), cline_refine3D%get_rarg('lp'), 1.e-4, 'stage 1 matches at its rung')
            call assert_real(P1_LPS(i), cline_refine3D%get_rarg('lpstop'), 1.e-4, 'stage 1 ceiling is its rung')
            call assert_real(P1_LPS(i), cline_refine3D%get_rarg('gaufreq'), 1.e-4, 'stage 1 Gaussian is its rung')
            call assert_string_eq('yes', cline_refine3D%get_carg('gauref'), 'stage 1 filters references')
            call assert_int(lpinfo(1)%box_crop, cline_refine3D%get_iarg('box_crop'), 'stage 1 keeps the ladder crop')
            call set_cline_refine3D(params, 2, 1, .false.)
            call assert_real(P2_LPS(i), cline_refine3D%get_rarg('lp'), 1.e-4, 'stage 2 matches at its rung')
            call assert_real(P2_LPS(i), cline_refine3D%get_rarg('lpstop'), 1.e-4, 'stage 2 ceiling is its rung')
            call assert_real(P2_LPS(i), cline_refine3D%get_rarg('gaufreq'), 1.e-4, 'stage 2 Gaussian is its rung')
            call assert_int(lpinfo(2)%box_crop, cline_refine3D%get_iarg('box_crop'), 'stage 2 keeps the ladder crop')
            call set_cline_refine3D(params, 3, 1, .false.)
            call assert_real(P3_LPS(i), cline_refine3D%get_rarg('lp'), 1.e-4, 'a coarse FSC=0.5 keeps stage 3 at its rung')
            call assert_false(cline_refine3D%defined('gaufreq'), 'stage 3 filters no references')
            call set_cline_refine3D(params, 4, 1, .false.)
            call assert_real(P4_LPS(i), cline_refine3D%get_rarg('lp'), 1.e-4, 'a coarse FSC=0.5 keeps stage 4 at its rung')
            call assert_real(P4_LPS(i), cline_refine3D%get_rarg('lpstop'), 1.e-4, 'stage 4 ceiling is its rung')
            call assert_real(P5_LPS(i), cline_refine3D%get_rarg('lpexit'), 1.e-4, 'stage 4 exits past stage 5''s rung')
            call assert_true(all(abs(lpinfo%lp-planned_lp) < 1.e-6), 'the stages do not mutate the ladder')
        enddo
        ! PorF's ladder: a FSC finer than the rung is ignored before stage 3 and advances from stage 3
        params%mskdiam = 170.
        call set_lplims_from_size(params, proj, l_cavgs=.false.)
        call write_res05(9.148)
        call set_cline_refine3D(params, 2, 1, .false.)
        call assert_real(P2_LPS(5), cline_refine3D%get_rarg('lp'), 1.e-4, 'stage 2 ignores a finer FSC=0.5')
        call assert_real(P2_LPS(5), cline_refine3D%get_rarg('gaufreq'), 1.e-4, 'stage 2 Gaussian ignores it too')
        call write_res05(8.)
        call set_cline_refine3D(params, 3, 1, .false.)
        call assert_real(8., cline_refine3D%get_rarg('lp'), 1.e-4, 'a finer FSC=0.5 advances stage 3')
        call assert_real(8., cline_refine3D%get_rarg('lpstop'), 1.e-4, 'the advanced stage 3 ceiling follows')
        call write_res05(3.)
        call set_cline_refine3D(params, 3, 1, .false.)
        call assert_real(4.5, cline_refine3D%get_rarg('lp'), 1.e-4, 'the 4.5 A cap bounds the advance')
        l_refine3D_lpstop_override = .true.
        params%lpstop = 3.8
        call set_lplims_from_size(params, proj, l_cavgs=.false., lpstop=3.8)
        call set_cline_refine3D(params, 3, 1, .false.)
        call assert_real(3.8, cline_refine3D%get_rarg('lp'), 1.e-4, 'a finer explicit lpstop replaces the cap')
        l_refine3D_lpstop_override = .false.
        call set_lplims_from_size(params, proj, l_cavgs=.false.)
        call write_res05(0.)
        call set_cline_refine3D(params, 3, 1, .false.)
        call assert_real(P3_LPS(5), cline_refine3D%get_rarg('lp'), 1.e-4, 'missing FSC keeps the rung')
        call write_res05(9.)
        params%nstates = 2
        call set_cline_refine3D(params, 3, 1, .false.)
        call assert_real(P4_LPS(5), cline_refine3D%get_rarg('lp'), 1.e-4, 'multi-state stage 3 advances one rung')
        call set_cline_refine3D(params, 2, 1, .false.)
        call assert_real(P2_LPS(5), cline_refine3D%get_rarg('lp'), 1.e-4, 'multi-state stage 2 keeps its rung')
        params%nstates = 1
        addon%active = .true.
        addon%l_register = .false.
        addon%frozen_rec = 'frozen_context_for_fsc_rule'
        call set_cline_refine3D(params, 3, 1, .false., addon=addon)
        call assert_real(312./35., cline_refine3D%get_rarg('lp'), 1.e-4, 'an add-on stage 3 follows the single-state rule')
        addon%active = .false.
        call addon%frozen_rec%kill
        call set_cline_refine3D(params, 1, 1, .true.)
        call assert_real(P1_LPS(5), cline_refine3D%get_rarg('lp'), 1.e-4, 'class-average stage 1 at its rung')
        call assert_real(P1_LPS(5), cline_refine3D%get_rarg('gaufreq'), 1.e-4, 'class-average Gaussian at its rung')
        call set_cline_refine3D(params, 2, 1, .true.)
        call assert_real(P2_LPS(5), cline_refine3D%get_rarg('lp'), 1.e-4, 'class-average stage 2 at its rung')
        logfhandle = saved_logfhandle
        close(log_unit)
        lpinfo = base_lpinfo
        deallocate(base_lpinfo)
        params%box     = 64
        params%smpd    = 2.
        params%smpd = 1.5
        params%mskdiam = 80.
        call write_res05(5.3)
        ! no stage is skipped: every stage runs 3 iterations, then its exits decide
        call set_cline_refine3D(params, 4, 1, .false.)
        call assert_int(15, cline_refine3D%get_iarg('maxits'), 'stage 4 keeps its budget behind FSC=0.5')
        call assert_int(3,  cline_refine3D%get_iarg('minits'), 'stage 4 runs at least 3 iterations')
        ! the resolution exit from stage 3 on aims at the next stage's limit
        call set_cline_refine3D(params, 3, 1, .false.)
        call assert_real(10., cline_refine3D%get_rarg('lpexit'), 1.e-6, 'stage 3 exits past stage 4''s limit')
        call set_cline_refine3D(params, 5, 1, .false.)
        call assert_real(6., cline_refine3D%get_rarg('lpexit'), 1.e-6, 'stage 5 exits past stage 6''s limit')
        ! single state, from stage 3 until gold standard: a finer FSC=0.5 at stage entry sets the limit, a coarser
        ! one keeps the rung
        call set_cline_refine3D(params, 1, 1, .false.)
        call assert_real(20., cline_refine3D%get_rarg('lp'), 1.e-6, 'stage 1 keeps its planned limit')
        call set_cline_refine3D(params, 2, 1, .false.)
        call assert_real(16., cline_refine3D%get_rarg('lp'),      1.e-6, 'stage 2 keeps its planned limit')
        call assert_real(16., cline_refine3D%get_rarg('gaufreq'), 1.e-6, 'stage 2''s Gaussian keeps its rung')
        call set_cline_refine3D(params, 3, 1, .false.)
        call assert_real(96./18., cline_refine3D%get_rarg('lp'),     1.e-6, 'stage 3 matches at FSC=0.5')
        call assert_real(96./18., cline_refine3D%get_rarg('lpstop'), 1.e-6, 'stage 3''s ceiling is its limit')
        call write_res05(15.)
        call set_cline_refine3D(params, 4, 1, .false.)
        call assert_real(10., cline_refine3D%get_rarg('lp'),     1.e-6, 'a coarser FSC=0.5 than planned keeps stage 4''s rung')
        call assert_real(10., cline_refine3D%get_rarg('lpstop'), 1.e-6, 'stage 4''s ceiling stays at its rung')
        call write_res05(0.)
        call set_cline_refine3D(params, 4, 1, .false.)
        call assert_real(10., cline_refine3D%get_rarg('lp'), 1.e-6, 'missing FSC keeps the planned rung')
        call write_res05(9.)
        l_refine3D_lpstop_override = .true.
        params%lpstop = 13.
        call set_cline_refine3D(params, 4, 1, .false.)
        call assert_real(10., cline_refine3D%get_rarg('lp'),     1.e-6, 'a command-line lpstop coarser than the rung keeps it')
        call assert_real(13., cline_refine3D%get_rarg('lpstop'), 1.e-6, 'the command-line ceiling survives')
        l_refine3D_lpstop_override = .false.
        call set_cline_refine3D(params, 4, 1, .false.)
        call assert_real(96./11., cline_refine3D%get_rarg('lp'), 1.e-6, 'a finer FSC=0.5 than planned sets stage 4''s limit')
        call write_res05(3.)
        call set_cline_refine3D(params, 4, 1, .false.)
        call assert_real(4.5, cline_refine3D%get_rarg('lp'), 1.e-6, 'the ladder cap bounds the FSC=0.5 limit')
        l_refine3D_lpstop_override = .true.
        params%lpstop = 3.8
        call set_cline_refine3D(params, 4, 1, .false.)
        call assert_real(3.8, cline_refine3D%get_rarg('lp'), 1.e-6, 'a finer command-line lpstop replaces the cap')
        l_refine3D_lpstop_override = .false.
        call write_res05(5.3)
        params%nstates = 2
        call set_cline_refine3D(params, 4, 1, .false.)
        call assert_real(8., cline_refine3D%get_rarg('lp'), 1.e-6, 'multi-state stages keep the one-rung advance')
        params%nstates = 1
        l_nonuniform = .false.
        call set_cline_refine3D(params, 5, 1, .false.)
        call assert_real(96./18., cline_refine3D%get_rarg('lp'), 1.e-6, 'without NU, stage 5 matches at FSC=0.5')
        l_nonuniform = .true.
        params%filt_mode = 'nonuniform_lpset'
        call set_cline_refine3D(params, 5, 1, .false.)
        call assert_string_eq('nonuniform_lpset', cline_refine3D%get_carg('filt_mode'), 'stage 5 uses merged NU references')
        call assert_real(96./18., cline_refine3D%get_rarg('lp'), 1.e-6, 'FSC=0.5 sets NU stage 5''s limit')
        call assert_false(cline_refine3D%defined('lpstop'), 'NU stage 5 has no added stage ceiling')
        ! Stage 6 is passed over here: stage 7 must clear the preceding LP-set command.
        call set_cline_refine3D(params, 7, 1, .false.)
        call assert_string_eq('nonuniform', cline_refine3D%get_carg('filt_mode'), 'stage 7 uses half-specific NU references')
        call assert_false(cline_refine3D%defined('lp'), 'transition clears the preceding scheduled lp')
        call assert_false(cline_refine3D%defined('lpstop'), 'gold-standard stage has no scheduled ceiling')
        call assert_real(0.25, cline_refine3D%get_rarg('update_frac'), 1.e-6, 'the transition keeps fractional updates')
        call assert_string_eq('yes', cline_refine3D%get_carg('trail_rec'), 'the transition keeps trailing reconstruction')
        call assert_string_eq('density', cline_refine3D%get_carg('automsk'), 'automsk=density: stage 7 masks by the density envelope')
        l_refine3D_lpstop_override = .true.
        params%lpstop = 7.5
        call set_cline_refine3D(params, 8, 1, .false.)
        call assert_false(cline_refine3D%defined('lp'), 'stage 8 still selects its matching band adaptively')
        call assert_real(7.5, cline_refine3D%get_rarg('lpstop'), 1.e-6, 'explicit user ceiling survives')
        call assert_string_eq('density', cline_refine3D%get_carg('automsk'), 'automsk=density: stage 8 masks by the density envelope')
        params%automsk = 'no'
        call set_cline_refine3D(params, 8, 1, .false.)
        call assert_string_eq('no', cline_refine3D%get_carg('automsk'), 'automsk=no: stage 8 keeps spherical support')
        params%automsk = 'density'
        l_refine3D_lpstop_override = .false.
        ! envfsc=yes goes only to a stage with a mask to correct its FSC in
        params%envfsc   = 'yes'
        params%l_envfsc = .true.
        do imode = 1, size(mask_modes)
            params%automsk = mask_modes(imode)
            do istage = 1, 8
                call set_cline_refine3D(params, istage, 1, .false.)
                if( istage < 7 .or. trim(mask_modes(imode)) == 'no' )then
                    call assert_string_eq('no', cline_refine3D%get_carg('automsk'), 'early or default stage has no mask')
                    call assert_false(cline_refine3D%defined('envfsc'), 'a stage without a mask does not carry envfsc')
                else
                    call assert_string_eq(trim(mask_modes(imode)), cline_refine3D%get_carg('automsk'), &
                        &'late stage forwards the requested mask')
                    call assert_string_eq('yes', cline_refine3D%get_carg('envfsc'), 'a masked stage forwards envfsc=yes')
                    params%l_envfsc = .false.
                    call set_cline_refine3D(params, istage, 1, .false.)
                    call assert_false(cline_refine3D%defined('envfsc'), 'envfsc=no is not forwarded')
                    params%l_envfsc = .true.
                endif
            enddo
        enddo
        ! a reconstruction child loses envfsc with automsk: it solves no spherical pair of an iteration
        allocate(rec_child)
        call rec_child%set('automsk', 'density')
        call rec_child%set('envfsc',  'yes')
        call strip_refine3D_planning_keys(rec_child)
        call assert_false(rec_child%defined('automsk'), 'a reconstruction child is stripped of automsk')
        call assert_false(rec_child%defined('envfsc'), 'a reconstruction child is stripped of envfsc with automsk')
        call rec_child%kill
        deallocate(rec_child)
        params%envfsc   = 'no'
        params%l_envfsc = .false.
        params%automsk = 'nu'
        params%nu_stage = 8
        call set_cline_refine3D(params, 7, 1, .false.)
        call assert_string_eq('density', cline_refine3D%get_carg('automsk'), 'delayed NU keeps density support at stage 7')
        call set_cline_refine3D(params, 8, 1, .false.)
        call assert_string_eq('nu', cline_refine3D%get_carg('automsk'), 'the cutoff envelope starts with the delayed bank')
        call final_rec_mask_settings(cline_refine3D, final_automsk)
        call assert_string_eq('density', final_automsk, 'the final inherits the NU stage PCG support')
        call final_rec_mask_settings(cline_refine3D, final_automsk, cline_refine3D%get_carg('filt_mode'))
        call assert_string_eq('nu', final_automsk, 'the filtered initial map retains the stage cutoff envelope')
        call final_rec_mask_settings(cline_refine3D, final_automsk, string('none'))
        call assert_string_eq('density', final_automsk, 'the unfiltered map retains only the stage PCG support')
        params%nu_stage = 0
        ! the final reconstruction takes its mask settings from the last stage's command line only: a run
        ! that ends before stage 7 ships unmasked although automsk was requested, one that reaches it masked
        params%automsk   = 'density'
        params%filt_mode = 'nonuniform'
        call set_cline_refine3D(params, 5, 1, .false.)
        call final_rec_mask_settings(cline_refine3D, final_automsk)
        call assert_string_eq('no', final_automsk, 'a run ending at stage 5 ships without the requested mask')
        call set_cline_refine3D(params, 8, 1, .false.)
        call final_rec_mask_settings(cline_refine3D, final_automsk)
        call assert_string_eq('density', final_automsk, 'a run ending at stage 8 ships with the density mask')
        call set_cline_refine3D(params, 6, 1, .false.)
        call assert_false(cline_refine3D%defined('lp'), 'stage 6 removes scheduled lp with plain NU input')
        call assert_string_eq('nonuniform', cline_refine3D%get_carg('filt_mode'), 'stage 6 keeps plain NU half references')
        call assert_string_eq('no', cline_refine3D%get_carg('automsk'), 'automsk=density: stage 6 keeps spherical support')
        addon%active = .true.
        addon%l_register = .true.
        addon%frozen_rec = 'frozen_context.txt'
        call set_cline_refine3D(params, 7, 1, .false., addon)
        call assert_true(cline_refine3D%defined('lp'), 'add-on registration keeps its fixed matching band')
        call assert_string_eq('none', cline_refine3D%get_carg('filt_mode'), 'add-on registration remains unfiltered')
        call assert_string_eq('no', cline_refine3D%get_carg('automsk'), 'add-on registration keeps spherical support')
        addon%l_register = .false.
        call set_cline_refine3D(params, 7, 1, .false., addon)
        call assert_false(cline_refine3D%defined('lp'), 'the add-on stage proper restores half-specific matching')
        call assert_string_eq('nonuniform', cline_refine3D%get_carg('filt_mode'), 'the add-on stage uses plain NU')
        call assert_string_eq('density', cline_refine3D%get_carg('automsk'), 'the add-on stage replays automsk=density')
        call addon%frozen_rec%kill
        params%gold_std_stage = 9
        call set_cline_refine3D(params, 7, 1, .false.)
        call assert_true(cline_refine3D%defined('lp'), 'a later switch retains scheduled LP-set matching')
        call assert_string_eq('nonuniform_lpset', cline_refine3D%get_carg('filt_mode'), 'a later switch retains merged NU references')
        params%gold_std_stage = 0
        params%nstates = 2
        call set_cline_refine3D(params, 7, 1, .false.)
        call assert_true(cline_refine3D%defined('lp'), 'extended multi-state schedule retains LP-set matching')
        call assert_string_eq('nonuniform_lpset', cline_refine3D%get_carg('filt_mode'), 'state count guards the switch')
        params%cont_view = 'lm'
        params%nspace = 600
        call set_cline_refine3D(params, 7, 1, .false.)
        call assert_string_eq('lm', cline_refine3D%get_carg('cont_view'), 'multi-state neighborhood stage uses the view solver')
        call assert_int(600, cline_refine3D%get_iarg('nspace'), 'view stage uses the requested bank')
        call assert_int(600, cline_refine3D%get_iarg('nspace_sub'), 'every view direction is a seed cell')
        call set_cline_refine3D(params, 5, 1, .false.)
        call assert_false(cline_refine3D%defined('cont_view'), 'global prob stage clears the view solver')
        call set_cline_refine3D(params, 7, 1, .true.)
        call assert_false(cline_refine3D%defined('cont_view'), 'class average stage uses its scheduled discrete bank')
        params%cont_view = 'no'
        params%nstates = 1
        call set_cline_refine3D(params, 7, 1, .true.)
        call assert_true(cline_refine3D%defined('lp'), 'class-average route retains its scheduled matching band')
        call assert_string_eq('none', cline_refine3D%get_carg('filt_mode'), 'class-average route keeps NU off')
        params%filt_mode = 'none'
        l_nonuniform = .false.
        call set_cline_refine3D(params, 7, 1, .false.)
        call assert_false(cline_refine3D%defined('lp'), 'without NU, gold-standard matching uses the half-map FSC')
        call assert_false(cline_refine3D%defined('lpstop'), 'without NU, gold-standard matching still has no stage ceiling')
        ! no stage passes a score-based sampling control: one state and several draw from the whole class;
        ! one state refines one sticky subset through stage 4: drawn in stage 1 by the 2D objective, best first,
        ! kept in stages 2-4, free from stage 5, where trailing reconstruction starts
        do istage = 1, 8
            call set_cline_refine3D(params, istage, 1, .false.)
            call assert_int(min(3, cline_refine3D%get_iarg('maxits')), cline_refine3D%get_iarg('minits'), &
                &'ordinary stages run the three-iteration minimum, then early-stop')
            call assert_false(cline_refine3D%defined('greedy_sampling'), 'one state: no greedy sampling control')
            call assert_false(cline_refine3D%defined('frac_best'),       'one state: no best-fraction control')
            select case(istage)
                case(1)
                    call assert_string_eq('best', cline_refine3D%get_carg('sticky_sampling'), 'one state: stage 1 draws the sticky subset best first')
                case(2:4)
                    call assert_string_eq('keep', cline_refine3D%get_carg('sticky_sampling'), 'one state: stages 2-4 keep it')
                case DEFAULT
                    call assert_false(cline_refine3D%defined('sticky_sampling'), 'one state: free sampling from stage 5')
            end select
            ! an intermediate stage from stage 3 moves on at overlap 0.95; stages 1-2 and the last keep 0.99
            if( istage >= 3 .and. istage < 8 )then
                call assert_real(OVERLAP_3D_STAGE, cline_refine3D%get_rarg('overlap'), 1.e-6, 'one state: an intermediate stage moves on at 0.95')
            else
                call assert_real(OVERLAP_3D, cline_refine3D%get_rarg('overlap'), 1.e-6, 'one state: stages 1-2 and the last keep 0.99')
            endif
            ! trailing reconstruction starts with the free sampling
            if( istage <= 4 )then
                call assert_string_eq('no',  cline_refine3D%get_carg('trail_rec'), 'one state: no trailing over the sticky subset')
            else
                call assert_string_eq('yes', cline_refine3D%get_carg('trail_rec'), 'one state: trailing from stage 5')
            endif
        end do
        l_srch4symaxis = .true.
        call set_cline_refine3D(params, 4, 1, .false.)
        call assert_int(cline_refine3D%get_iarg('maxits'), cline_refine3D%get_iarg('minits'), 'the axis-search stage runs its full budget')
        call assert_real(OVERLAP_3D, cline_refine3D%get_rarg('overlap'), 1.e-6, 'the axis-search stage keeps the strict overlap')
        call assert_false(cline_refine3D%defined('lpexit'), 'the axis-search stage has no resolution exit')
        call set_cline_refine3D(params, 5, 1, .false.)
        call assert_int(3, cline_refine3D%get_iarg('minits'), 'the stage after the axis search returns to the three-iteration minimum')
        nstages_refine3D = 4
        call set_cline_refine3D(params, 4, 1, .true.)
        call assert_int(cline_refine3D%get_iarg('maxits'), cline_refine3D%get_iarg('minits'), 'the class-average axis-search stage keeps its actual budget')
        nstages_refine3D = 8
        l_srch4symaxis = .false.
        l_cavg_ini = .true.
        call set_cline_refine3D(params, 4, 4, .false.)
        call assert_int(cline_refine3D%get_iarg('maxits'), cline_refine3D%get_iarg('minits'), 'the particle entry after class averages runs its full budget')
        call assert_real(OVERLAP_3D, cline_refine3D%get_rarg('overlap'), 1.e-6, 'the particle entry keeps the strict overlap')
        call assert_string_eq('best', cline_refine3D%get_carg('sticky_sampling'), 'the particle entry after class averages holds a sticky subset')
        call set_cline_refine3D(params, 5, 4, .false.)
        call assert_int(3, cline_refine3D%get_iarg('minits'), 'the stage after particle entry returns to the three-iteration minimum')
        addon%active = .true.
        addon%l_register = .false.
        addon%frozen_rec = 'frozen_context_for_stage_rule'
        call set_cline_refine3D(params, 4, 4, .false., addon=addon)
        call assert_int(3, cline_refine3D%get_iarg('minits'), 'an add-on has no full-budget stage, only the three-iteration minimum')
        call assert_false(cline_refine3D%defined('sticky_sampling'), 'an add-on keeps its cohort''s sampling: no sticky subset')
        addon%active = .false.
        call addon%frozen_rec%kill
        l_cavg_ini = .false.
        ! a run that starts at stage 2 has no sticky subset to keep: it draws one and holds it through stage 4
        call set_cline_refine3D(params, 2, 2, .false.)
        call assert_string_eq('best', cline_refine3D%get_carg('sticky_sampling'), 'one state: a stage-2 start draws its sticky subset')
        call set_cline_refine3D(params, 4, 2, .false.)
        call assert_string_eq('keep', cline_refine3D%get_carg('sticky_sampling'), 'one state: a stage-2 start keeps it in stage 4')
        ! a run that enters at stage 4 (supplied volumes, cavg_ini_ext) holds a sticky subset for that stage and
        ! trails from stage 5
        call set_cline_refine3D(params, 4, 4, .false.)
        call assert_string_eq('best', cline_refine3D%get_carg('sticky_sampling'), 'one state: a stage-4 entry draws its sticky subset')
        call assert_string_eq('no', cline_refine3D%get_carg('trail_rec'), 'one state: a stage-4 entry does not trail over it')
        call set_cline_refine3D(params, 5, 4, .false.)
        call assert_false(cline_refine3D%defined('sticky_sampling'), 'one state: a stage-4 entry samples freely from stage 5')
        call assert_string_eq('yes', cline_refine3D%get_carg('trail_rec'), 'one state: a stage-4 entry trails from stage 5')
        ! a run that enters after the sticky stages samples freely and trails from its first stage
        call set_cline_refine3D(params, 5, 5, .false.)
        call assert_false(cline_refine3D%defined('sticky_sampling'), 'one state: a stage-5 entry has no sticky subset')
        call assert_string_eq('yes', cline_refine3D%get_carg('trail_rec'), 'one state: a stage-5 entry trails from its first stage')
        ! full sampling and the class-average route hold none
        params%nsample = 9500
        call set_cline_refine3D(params, 1, 1, .false.)
        call assert_false(cline_refine3D%defined('sticky_sampling'), 'full sampling: no sticky subset')
        call set_cline_refine3D(params, 5, 1, .false.)
        call assert_string_eq('no', cline_refine3D%get_carg('trail_rec'), 'full sampling: no trailing')
        params%nsample = 1000
        call set_cline_refine3D(params, 1, 1, .true.)
        call assert_false(cline_refine3D%defined('sticky_sampling'), 'class-average route: no sticky subset')
        call check_early_stage_sticky(params, 1, 1)
        call check_early_stage_sticky(params, 2, 1)
        call check_early_stage_sticky(params, 2, 2)
        call check_early_stage_sticky(params, 4, 1)
        call check_early_stage_sticky(params, 4, 2)
        call check_early_stage_sticky(params, 4, 4)
        call check_sticky_release(params, 'none',  .true.)
        call check_sticky_release(params, 'none',  .false.)
        call check_sticky_release(params, 'class', .true.)
        call check_sticky_release(params, 'class', .false.)
        call check_sticky_release(params, 'cavg',  .true.)
        call check_sticky_release(params, 'cavg',  .false.)
        nstages_refine3D = 8
        params%nstates = 3
        do istage = 1, 8
            call set_cline_refine3D(params, istage, 1, .false.)
            call assert_false(cline_refine3D%defined('greedy_sampling'), 'several states: no greedy sampling control')
            call assert_false(cline_refine3D%defined('frac_best'),       'several states: no best-fraction control')
            call assert_false(cline_refine3D%defined('sticky_sampling'), 'several states: no sticky subset')
            if( istage < 8 )then
                call assert_string_eq('no',  cline_refine3D%get_carg('trail_rec'), 'several states: no trailing before stage 8')
            else
                call assert_string_eq('yes', cline_refine3D%get_carg('trail_rec'), 'several states: trailing from stage 8')
            endif
        end do
        call check_sigma2_schedules(params)
        params%nstates = 1
        call cline_refine3D%kill
        cline_refine3D = saved_cline
        deallocate(lpinfo)
        call move_alloc(saved_lpinfo, lpinfo)
        l_nonuniform = saved_flags(1)
        l_srch4symaxis = saved_flags(2)
        l_cavg_ini = saved_flags(3)
        l_state_continue_mode = saved_flags(4)
        l_refine3D_mode_override = saved_flags(5)
        l_refine3D_lp_override = saved_flags(6)
        l_refine3D_lpstop_override = saved_flags(7)
        l_refine3D_trs_override = saved_flags(8)
        l_prob_beta_end_override = saved_flags(9)
        l_cavgs_mode = saved_flags(10)
        update_frac = saved_update_frac
        nptcls_eff = saved_nptcls_eff
        nstages_refine3D = saved_nstages
        call saved_cline%kill
        call proj%kill
        deallocate(params, saved_cline, proj)
        call leave_fixture(cwd, root, nfail0)

    contains

        subroutine write_res05( res05 )
            use simple_halfmap_diagnostics, only: certify_spherical_fsc
            use simple_fileio,              only: arr2file
            real, intent(in) :: res05
            real         :: curve(params%box/2)
            type(string) :: file
            integer      :: shell
            file = 'stage_fsc.bin'
            curve = 0.
            if( res05 > 0. )then
                shell = min(size(curve),nint(params%box*params%smpd/res05))
                curve(1:shell) = 1.
            endif
            call arr2file(curve,file)
            call certify_spherical_fsc(file,1,params%box,params%smpd,params%mskdiam,1,16.,'none')
            call proj%add_fsc2os_out(file,1,params%box)
            call proj%os_ptcl3D%set_all2single('res05', 1.) ! stale scalar must not set the stage limit
            call proj%write(params%projfile)
        end subroutine write_res05

    end subroutine test_gold_standard_stages

    ! Hand-planned boundaries: short runs reserve two measured stages; full sampling and states share the schedule.
    subroutine check_sigma2_schedules( params )
        use simple_solve3D_utils, only: cline_refine3D, set_cline_refine3D, nstages_refine3D
        use simple_parameters,    only: parameters
        class(parameters), intent(inout) :: params
        real    :: bounds(0:8)
        integer :: nstages, stage, mode
        write(*,'(A)') 'check_sigma2_schedules'
        params%sigma2_anneal = 'yes'
        do mode=1,3
            params%nstates = 1
            params%nsample = 1000
            if( mode == 2 ) params%nsample = 100000
            if( mode == 3 ) params%nstates = 2
            do nstages=1,8
                nstages_refine3D = nstages
                bounds = 1.
                select case(nstages)
                    case(3)
                        bounds(0:1) = [-1.,1.]
                    case(4)
                        bounds(0:2) = [-1.,0.,1.]
                    case(5)
                        bounds(0:3) = [-1.,-0.5,0.,1.]
                    case(6)
                        bounds(0:4) = [-1.,-2./3.,-1./3.,0.,1.]
                    case(7)
                        bounds(0:5) = [-1.,-0.75,-0.5,-0.25,0.,1.]
                    case(8)
                        bounds(0:6) = [-1.,-0.75,-0.5,-0.25,0.,0.5,1.]
                end select
                do stage=1,nstages
                    call set_cline_refine3D(params, stage, 1, .false.)
                    call assert_string_eq('yes',cline_refine3D%get_carg('sigma2_anneal'),'stage enables scoring annealing')
                    call assert_real(bounds(stage-1),cline_refine3D%get_rarg('sigma2_weight_start'),1.e-6, &
                        &'stage starts at its planned annealing boundary')
                    call assert_real(bounds(stage),cline_refine3D%get_rarg('sigma2_weight_end'),1.e-6, &
                        &'stage ends at its planned annealing boundary')
                enddo
            enddo
        enddo
        params%nstates = 1
        params%nsample = 1000
        nstages_refine3D = 8
        bounds(3:8) = [-1.,0.,0.5,1.,1.,1.]
        do stage=4,8
            call set_cline_refine3D(params,stage,4,.false.)
            call assert_real(bounds(stage-1),cline_refine3D%get_rarg('sigma2_weight_start'),1.e-6,'late entry ramp start')
            call assert_real(bounds(stage),cline_refine3D%get_rarg('sigma2_weight_end'),1.e-6,'late entry ramp end')
        enddo
        bounds(2:8) = [-1.,-0.5,0.,0.5,1.,1.,1.]
        do stage=3,5
            call set_cline_refine3D(params,stage,3,.false.)
            call assert_real(bounds(stage-1),cline_refine3D%get_rarg('sigma2_weight_start'),1.e-6,'stage-3 entry ramp start')
            call assert_real(bounds(stage),cline_refine3D%get_rarg('sigma2_weight_end'),1.e-6,'stage-3 entry ramp end')
        enddo
        call set_cline_refine3D(params,6,6,.false.)
        call assert_real(-1.,cline_refine3D%get_rarg('sigma2_weight_start'),0.,'one pre-final stage starts white')
        call assert_real(1.,cline_refine3D%get_rarg('sigma2_weight_end'),0.,'one pre-final stage completes both ramps')
        call set_cline_refine3D(params,7,7,.false.)
        call assert_real(1.,cline_refine3D%get_rarg('sigma2_weight_start'),0.,'two-stage entry is model based')
        call set_cline_refine3D(params,4,1,.true.)
        call assert_false(cline_refine3D%defined('sigma2_anneal'),'class-average initialization keeps its scoring')
        params%sigma2_anneal = 'no'
        call cline_refine3D%set('sigma2_anneal','yes')
        call cline_refine3D%set('sigma2_weight',-1.)
        call set_cline_refine3D(params,1,1,.false.)
        call assert_false(cline_refine3D%defined('sigma2_anneal'),'disabled schedule removes an inherited switch')
        call assert_false(cline_refine3D%defined('sigma2_weight'),'disabled schedule removes a stale worker weight')
        call assert_false(cline_refine3D%defined('sigma2_weight_start'),'disabled schedule adds no stage bounds')
    end subroutine check_sigma2_schedules

    ! Run emitted early-stop settings through the owner's sampler, over several iterations and the stage handoff.
    subroutine check_early_stage_sticky( params, last_stage, first_stage )
        use simple_solve3D_utils,           only: cline_refine3D, set_cline_refine3D, nstages_refine3D
        use simple_matcher_smpl_and_lplims, only: sample_ptcls4prob3D
        use simple_parameters,              only: parameters
        use simple_builder,                 only: builder
        use simple_string,                  only: string
        class(parameters), intent(in) :: params
        integer,           intent(in) :: last_stage, first_stage
        integer,           parameter           :: NPTCLS = 16, NITER = 6
        class(builder),    allocatable, target :: build
        class(parameters), allocatable         :: sampling
        integer,           allocatable         :: inds(:), expected(:)
        type(string) :: balance
        integer      :: istage, iter, nsamp, nround, i
        write(*,'(A,2I3)') 'check_early_stage_sticky', first_stage, last_stage
        allocate(build, sampling)
        call build%spproj%os_ptcl3D%new(NPTCLS, is_ptcl=.true.)
        build%spproj_field => build%spproj%os_ptcl3D
        call build%spproj_field%set_all2single('state', 1.)
        sampling%nptcls = NPTCLS
        sampling%l_prob_align_mode = .true.
        sampling%l_update_frac = .true.
        sampling%l_centring = .false.
        nstages_refine3D = last_stage
        nround = 0
        call cline_refine3D%kill
        do istage = first_stage, last_stage
            call set_cline_refine3D(params, istage, first_stage, .false.)
            sampling%startit = cline_refine3D%get_iarg('startit')
            sampling%update_frac = cline_refine3D%get_rarg('update_frac')
            balance = cline_refine3D%get_carg('balance')
            sampling%balance = balance%to_char()
            sampling%l_sticky_sampling = cline_refine3D%defined('sticky_sampling')
            sampling%l_sticky_keep = cline_refine3D%get_carg('sticky_sampling') == 'keep'
            ! no ptcl2D field: the best-first draw falls back to a random one
            sampling%l_sticky_best = cline_refine3D%get_carg('sticky_sampling') == 'best'
            do iter = sampling%startit, sampling%startit + NITER - 1
                sampling%which_iter = iter
                call sample_ptcls4prob3D(sampling, build, nsamp, inds)
                nround = nround + 1
                call assert_int(4, nsamp, 'an early-stop sticky subset keeps its requested size')
                if( .not. allocated(expected) ) expected = inds
                if( size(inds) == size(expected) )then
                    call assert_true(all(inds == expected), 'an early-stop sticky subset survives every iteration and the stage handoff')
                endif
                call assert_int(4, count(build%spproj_field%get_all_asint('updatecnt') > 0), &
                    &'only the original sticky subset acquires update history')
                call assert_int(nround, maxval(build%spproj_field%get_all_asint('sampled')), 'each sticky iteration stamps a new round')
                call assert_true(all([(build%spproj_field%get_updatecnt(expected(i)) == nround, i=1,size(expected))]), &
                    &'each sticky iteration increments every selected particle once')
            end do
            call cline_refine3D%set('endit', sampling%startit + NITER - 1)
        end do
        call build%spproj%os_ptcl3D%kill
        nullify(build%spproj_field)
    end subroutine check_early_stage_sticky

    ! Stages 1-5 through the owner's sampler under one balance mode (none, class or cavg), with the commander's
    ! boundary call before every stage on a project file. Stage 1 draws the sticky subset by the 2D objective,
    ! best first within every unit's quota; stages 2-4 keep it and nothing is released; at stage 5 every update
    ! count restarts and the first free sweep reaches the sticky subset. Without the release (the negative
    ! control) that sweep skips the subset.
    subroutine check_sticky_release( params, mode, l_release )
        use simple_solve3D_utils,           only: cline_refine3D, set_cline_refine3D, nstages_refine3D, &
            &release_sticky_subset
        use simple_matcher_smpl_and_lplims, only: sample_ptcls4prob3D
        use simple_parameters,              only: parameters
        use simple_builder,                 only: builder
        use simple_string,                  only: string
        use simple_type_defs,               only: class_sample
        use simple_class_sample_io,         only: write_class_samples, deallocate_class_samples
        use simple_defs_fname,              only: CLASS_SAMPLING_FILE
        use simple_oris,                    only: class_sample_sweep
        class(parameters), intent(in) :: params
        character(len=*),  intent(in) :: mode
        logical,           intent(in) :: l_release
        integer,            parameter           :: NPTCLS = 16, NITER = 3, NSTICKY = 4
        class(builder),     allocatable, target :: build
        class(parameters),  allocatable         :: sampling
        type(class_sample), allocatable         :: units(:)
        integer,            allocatable         :: inds(:), sticky(:), best(:)
        type(string) :: projfile
        logical      :: drawn(NPTCLS), l_sticky(NPTCLS), l_sticky_prev
        integer      :: istage, iter, nsamp, nits, nupdated, i
        write(*,'(A,A,L2)') 'check_sticky_release ', mode, l_release
        allocate(build, sampling)
        call build%spproj%os_ptcl3D%new(NPTCLS, is_ptcl=.true.)
        build%spproj_field => build%spproj%os_ptcl3D
        call build%spproj_field%set_all2single('state', 1.)
        ! the 2D objective of rows 1-16: 5 10 15 3 8 13 1 6 | 31 36 24 29 34 22 27 32
        call build%spproj%os_ptcl2D%new(NPTCLS, is_ptcl=.true.)
        call build%spproj%os_ptcl2D%set_all2single('state', 1.)
        do i = 1, NPTCLS
            call build%spproj%os_ptcl2D%set(i, 'corr', real(mod(5*i, 17)) + merge(20., 0., i > 8))
        end do
        ! the units and the best rows of every unit's quota (4 of 16 drawn)
        select case(mode)
            case('none')
                best = [9,10,13,16] ! the four best rows
            case('class')
                call make_units([8,8], [0,0]) ! 2 per unit
                best = [3,6,10,13]
            case('cavg')
                call make_units([4,4,8], [1,2,2]) ! group quotas 2 and 2: 2 from rows 1-4, 1 from each other unit
                best = [2,3,6,10]
        end select
        projfile = 'sticky_release.simple'
        call build%spproj%update_projinfo(projfile)
        sampling%nptcls = NPTCLS
        sampling%l_prob_align_mode = .true.
        sampling%l_update_frac = .true.
        sampling%l_centring = .false.
        nstages_refine3D = NSTICKY + 1
        drawn = .false.
        l_sticky_prev = .false.
        call cline_refine3D%kill
        do istage = 1, NSTICKY + 1
            call set_cline_refine3D(params, istage, 1, .false.)
            sampling%startit = cline_refine3D%get_iarg('startit')
            sampling%update_frac = cline_refine3D%get_rarg('update_frac')
            sampling%balance = mode
            sampling%l_sticky_sampling = cline_refine3D%defined('sticky_sampling')
            sampling%l_sticky_keep = .false.
            sampling%l_sticky_best = .false.
            if( sampling%l_sticky_sampling )then
                sampling%l_sticky_keep = cline_refine3D%get_carg('sticky_sampling') == 'keep'
                sampling%l_sticky_best = cline_refine3D%get_carg('sticky_sampling') == 'best'
            endif
            if( l_release )then
                ! the commander's stage boundary, on the project file the stage starts from
                call build%spproj%write(projfile)
                nupdated = count(build%spproj_field%get_all_asint('updatecnt') > 0)
                call release_sticky_subset(build%spproj, projfile, l_sticky_prev)
                if( istage <= NSTICKY )then
                    call assert_int(nupdated, count(build%spproj_field%get_all_asint('updatecnt') > 0), &
                        &'no release while the stages are sticky')
                else
                    call assert_int(0, count(build%spproj_field%get_all_asint('updatecnt') > 0), &
                        &'the first free stage restarts every update count')
                    call build%spproj%read_segment('ptcl3D', projfile)
                    call assert_int(0, count(build%spproj_field%get_all_asint('updatecnt') > 0), &
                        &'the released counts are in the project file')
                endif
            endif
            nits = NITER
            if( istage == 1 ) call assert_true(sampling%l_sticky_best, 'stage 1 draws the sticky subset best first')
            if( istage > NSTICKY )then
                call assert_false(sampling%l_sticky_sampling, 'stage 5 samples freely')
                ! one free sweep: every particle once, if the draws start from a common count
                if( allocated(units) )then
                    nits = class_sample_sweep(units, nint(sampling%update_frac * real(NPTCLS)))
                else
                    nits = NPTCLS / nint(sampling%update_frac * real(NPTCLS))
                endif
            endif
            do iter = sampling%startit, sampling%startit + nits - 1
                sampling%which_iter = iter
                call sample_ptcls4prob3D(sampling, build, nsamp, inds)
                if( istage <= NSTICKY )then
                    sticky = inds
                    call assert_int(size(best), size(sticky), 'the sticky subset keeps its size')
                    if( size(sticky) == size(best) )then
                        call assert_true(all(sticky == best), 'the sticky subset is every unit''s best rows by the 2D objective')
                    endif
                else
                    drawn(inds) = .true.
                endif
            end do
            call cline_refine3D%set('endit', sampling%startit + nits - 1)
        end do
        l_sticky = [(any(sticky == i), i = 1, NPTCLS)]
        if( l_release )then
            call assert_true(all(drawn), 'after the release the first free sweep reaches every particle')
        else
            call assert_false(any(drawn .and. l_sticky), 'without the release the first free sweep skips the sticky subset')
            call assert_true(all(drawn .neqv. l_sticky), 'without the release the first free sweep takes every other particle')
        endif
        if( allocated(units) ) call deallocate_class_samples(units)
        call build%spproj%os_ptcl2D%kill
        call build%spproj%os_ptcl3D%kill
        nullify(build%spproj_field)

    contains

        ! consecutive rows per unit, written as the run's sampling units
        subroutine make_units( pops, groups )
            integer, intent(in) :: pops(:), groups(:)
            integer :: k, j, first
            allocate(units(size(pops)))
            first = 1
            do k = 1, size(pops)
                units(k)%clsind  = k
                units(k)%pop     = pops(k)
                units(k)%group   = groups(k)
                units(k)%nsample = 0
                allocate(units(k)%pinds(pops(k)), source=[(j, j=first,first+pops(k)-1)])
                first = first + pops(k)
            end do
            call write_class_samples(units, string(CLASS_SAMPLING_FILE))
        end subroutine make_units

    end subroutine check_sticky_release

    ! the randomization acts on the poses the stage wrote into the project file, not on the in-memory
    ! copy of the previous stage: every pose in the file ends as itself or its c2 mate
    subroutine test_symmetry_randomize()
        use simple_sp_project, only: sp_project
        use simple_sym,        only: sym
        use simple_ori,        only: ori
        use simple_string,     only: string
        integer,           parameter   :: NPTCLS   = 12
        character(len=*),  parameter   :: PROJFILE = 'symrand.simple'
        class(sp_project), allocatable :: proj_file, proj_stale, proj_back
        type(sym)    :: symobj
        type(ori)    :: o_ref, o_mate, o_back, o_stale
        type(string) :: cwd, root
        integer      :: i, nfail0, nkept, nmoved, nstale
        real         :: mat_back(3,3), mat_stale(3,3,NPTCLS)
        write(*,'(A)') 'test_symmetry_randomize'
        nfail0 = tests_failed
        call enter_fixture('symrand', cwd, root)
        allocate(proj_file, proj_stale, proj_back)
        call proj_file%os_ptcl3D%new(NPTCLS, is_ptcl=.true.)
        do i = 1, NPTCLS
            call proj_file%os_ptcl3D%set_euler(i, [real(mod(37*i,360)), 20.+6.*real(i), real(mod(53*i,360))])
        enddo
        call proj_file%update_projinfo(string(PROJFILE))
        call proj_file%write(string(PROJFILE))
        ! the in-memory project is the previous stage's: other poses than the file's
        call proj_stale%read(string(PROJFILE))
        do i = 1, NPTCLS
            call proj_stale%os_ptcl3D%set_euler(i, [real(mod(91*i+7,360)), 100.-5.*real(i), real(mod(29*i+3,360))])
        enddo
        do i = 1, NPTCLS
            call proj_stale%os_ptcl3D%get_ori(i, o_stale)
            mat_stale(:,:,i) = o_stale%get_mat()
        enddo
        call symobj%new('c2')
        call symmetry_randomize_poses(symobj, proj_stale, string(PROJFILE))
        call proj_back%read(string(PROJFILE))
        nkept = 0; nmoved = 0; nstale = 0
        do i = 1, NPTCLS
            call proj_file%os_ptcl3D%get_ori(i, o_ref)
            call symobj%apply(o_ref, 2, o_mate)
            call proj_back%os_ptcl3D%get_ori(i, o_back)
            mat_back = o_back%get_mat()
            if( maxval(abs(mat_back - o_ref%get_mat())) < 1.e-4 )  nkept  = nkept  + 1
            if( maxval(abs(mat_back - o_mate%get_mat())) < 1.e-4 ) nmoved = nmoved + 1
            if( maxval(abs(mat_back - mat_stale(:,:,i))) < 1.e-4 ) nstale = nstale + 1
        enddo
        call assert_int(NPTCLS, nkept + nmoved, 'each pose of the file ends as itself or its mate')
        call assert_int(0, nstale, 'the in-memory poses of the previous stage do not reach the file')
        call proj_file%kill; call proj_stale%kill; call proj_back%kill
        deallocate(proj_file, proj_stale, proj_back)
        call symobj%kill
        call leave_fixture(cwd, root, nfail0)
    end subroutine test_symmetry_randomize

    ! populated states, and a single state, are left as they are
    subroutine test_no_weak_state()
        integer, parameter :: NCAVGS = 12
        integer :: states(2*NCAVGS), nmoved
        real    :: scores(2*NCAVGS)
        integer :: i
        write(*,'(A)') 'test_no_weak_state'
        do i = 1, NCAVGS
            states(i)        = mod(i - 1, 3) + 1
            states(NCAVGS+i) = states(i)
            scores(i)        = real(i) / 100.
            scores(NCAVGS+i) = scores(i)
        enddo
        call reseed_state_labels(states, scores, NCAVGS, 3, nmoved)
        call assert_int(0, nmoved, 'three populated states: nothing moves')
        states = 1
        call reseed_state_labels(states, scores, NCAVGS, 1, nmoved)
        call assert_int(0, nmoved, 'one state: nothing to reseed')
    end subroutine test_no_weak_state

    ! an empty state takes the donor's worst-fitting classes, both halves together, up to half
    ! the donor; deselected classes and the other state stay as they are
    subroutine test_one_empty_state()
        integer, parameter :: NCAVGS     = 12
        real,    parameter :: SCORES1(6) = [0.9, 0.2, 0.8, 0.1, 0.7, 0.3] ! classes 4, 2 and 6 fit worst
        integer :: states(2*NCAVGS), expected(2*NCAVGS), nmoved, i
        real    :: scores(2*NCAVGS)
        write(*,'(A)') 'test_one_empty_state'
        ! classes 1-6 in state 1, 7-11 in state 2, 12 deselected, state 3 empty
        states(1:6)   = 1
        states(7:11)  = 2
        states(12)    = 0
        states(NCAVGS+1:2*NCAVGS) = states(1:NCAVGS)
        scores        = 0.5
        scores(1:6)   = SCORES1
        scores(NCAVGS+1:NCAVGS+6) = SCORES1
        expected = states
        do i = 1, NCAVGS
            if( any(i == [2, 4, 6]) )then
                expected(i)        = 3
                expected(NCAVGS+i) = 3
            endif
        enddo
        ! 22 selected halves: an equal share is 7, half the donor's 12 is 6
        call reseed_state_labels(states, scores, NCAVGS, 3, nmoved)
        call assert_int(6, nmoved, 'half the donor moves')
        call assert_true(all(states == expected), 'the three worst-fitting classes of state 1, both halves')
        call assert_true(states(12) == 0 .and. states(2*NCAVGS) == 0, 'the deselected class stays deselected')
    end subroutine test_one_empty_state

    ! every class in one state: the two empty states each take an equal share, the worst-fitting first
    subroutine test_all_in_one_state()
        integer, parameter :: NCAVGS = 12
        integer :: states(2*NCAVGS), nmoved, i
        real    :: scores(2*NCAVGS)
        write(*,'(A)') 'test_all_in_one_state'
        states = 1
        do i = 1, NCAVGS
            scores(i)        = real(i) / 100.
            scores(NCAVGS+i) = scores(i)
        enddo
        call reseed_state_labels(states, scores, NCAVGS, 3, nmoved)
        call assert_int(16, nmoved, 'two equal shares of 8 move')
        call assert_true(all(states(1:4) == 2) .and. all(states(NCAVGS+1:NCAVGS+4) == 2),&
            &'state 2 takes the four worst-fitting classes')
        call assert_true(all(states(5:8) == 3) .and. all(states(NCAVGS+5:NCAVGS+8) == 3),&
            &'state 3 the next four')
        call assert_true(all(states(9:12) == 1) .and. all(states(NCAVGS+9:NCAVGS+12) == 1),&
            &'state 1 keeps the best-fitting four')
    end subroutine test_all_in_one_state

    ! a state above the search's floor but under 2% of the selected halves is reseeded
    subroutine test_weak_by_fraction()
        integer, parameter :: NCAVGS = 200
        integer :: states(2*NCAVGS), nmoved, i
        real    :: scores(2*NCAVGS)
        write(*,'(A)') 'test_weak_by_fraction'
        states(1:100)   = 1
        states(101:197) = 2
        states(198:200) = 3 ! 6 halves of 400
        states(NCAVGS+1:2*NCAVGS) = states(1:NCAVGS)
        do i = 1, NCAVGS
            scores(i)        = 0.5 + real(i) / 1000.
            scores(NCAVGS+i) = scores(i)
        enddo
        ! an equal share is 133, half the donor's 200 is 100
        call reseed_state_labels(states, scores, NCAVGS, 3, nmoved)
        call assert_int(100, nmoved, 'half the donor moves')
        call assert_int(106, count(states == 3), 'state 3 holds its own and the moved halves')
        call assert_true(all(states(1:50) == 3) .and. all(states(51:100) == 1),&
            &'the worst-fitting 50 classes of state 1 move')
    end subroutine test_weak_by_fraction

    ! too few classes to leave a reseeded state above the search's floor: nothing moves, so no
    ! state is left empty while another is relabelled
    subroutine test_too_few_to_reseed()
        integer, parameter :: NCAVGS = 4
        integer :: states(2*NCAVGS), states_in(2*NCAVGS), nmoved, i
        real    :: scores(2*NCAVGS)
        write(*,'(A)') 'test_too_few_to_reseed'
        states = 1
        do i = 1, NCAVGS
            scores(i)        = real(i) / 100.
            scores(NCAVGS+i) = scores(i)
        enddo
        states_in = states
        call reseed_state_labels(states, scores, NCAVGS, 3, nmoved)
        call assert_int(0, nmoved, 'nothing moves')
        call assert_true(all(states == states_in), 'the labels are unchanged')
    end subroutine test_too_few_to_reseed

    ! the final's command line: the threads that were given, 0 for a count left out when it has parts (it then
    ! divides the cores as the refinement did, under the same cap), and the run's own threads without parts
    subroutine test_final_layout()
        use simple_parameters, only: parameters
        use simple_cmdline,    only: cmdline
        use simple_final_rec,  only: final_rec_layout
        class(parameters), allocatable :: params
        class(cmdline),    allocatable :: child
        write(*,'(A)') 'test_final_layout'
        allocate(params, child)
        params%nparts        = 3
        params%nthr          = 30
        params%l_nthr_absent = .true.
        call final_rec_layout(params, child)
        call assert_int(0, child%get_iarg('nthr'), 'parts and no thread count given: the final divides the cores itself')
        call assert_int(3, child%get_iarg('nparts'), 'with the run''s parts')
        call assert_false(child%defined('ncpus'), 'and no cap where the run has none')
        call child%kill
        params%ncpus = 8
        call final_rec_layout(params, child)
        call assert_int(8, child%get_iarg('ncpus'), 'the run''s cap goes with a count left out')
        call child%kill
        params%nthr          = 10
        params%l_nthr_absent = .false.
        call final_rec_layout(params, child)
        call assert_int(10, child%get_iarg('nthr'), 'the threads that were given are the final''s')
        call assert_false(child%defined('ncpus'), 'which needs no cap beside them')
        call child%kill
        params%nparts        = 1
        params%nthr          = 30
        params%l_nthr_absent = .true.
        call final_rec_layout(params, child)
        call assert_int(30, child%get_iarg('nthr'), 'without parts the final runs the threads of the run')
        call assert_false(child%defined('nparts'), 'and is given no parts')
        call child%kill
        deallocate(params, child)
    end subroutine test_final_layout

end module simple_solve3D_reseed_tester
