!@descr: portable reference, FSC and accumulator staging checks for the refine3D startup strategy
submodule (simple_refine3D_strategy) simple_refine3D_strategy_tester
use simple_image,          only: image
use simple_test_utils,     only: assert_true, assert_false, assert_int, assert_char, enter_fixture, leave_fixture, tests_failed
use simple_forked_process, only: forked_process, FORK_STATUS_STOPPED
implicit none
integer, parameter :: BOX  = 16
real,    parameter :: SMPD = 1.5

!> a process that builds refine3D parameters from its command line and rebuilds the startup FSC from particles
type, extends(forked_process) :: startup_run
  contains
    procedure :: execute => run_spherical_startup
end type startup_run

contains

    module subroutine run_all_refine3D_staging_tests()
        type(string) :: saved, root
        integer      :: nfail0
        write(*,'(A)') '**** running all refine3D staging tests ****'
        nfail0 = tests_failed
        call enter_fixture('local_staging', saved, root)
        call test_prior_child_scope()
        call test_startup_staging()
        call test_reference_transition()
        call test_startup_child_envfsc()
        call test_staging_conventions()
        call leave_fixture(saved, root, nfail0)
    end subroutine run_all_refine3D_staging_tests

    !> A fresh refinement under envfsc=yes rebuilds its startup FSC on the sphere: the reconstruction child
    !! runs automsk=no, which validation accepts only with envfsc=no
    subroutine test_startup_child_envfsc()
        use simple_test_flex_phantom_fixture, only: create_flex_pca_phantom_fixture, build_flex_pca_phantom_project, &
            &FLEX_PHANTOM_BOX, FLEX_PHANTOM_SMPD, FLEX_PHANTOM_MSKDIAM
        integer,        parameter   :: NPHANTOM = 40, CROP = 32
        class(cmdline), allocatable :: cline
        type(startup_run) :: child
        type(string)      :: saved, root, truth_a, truth_b, truth_mean, truth_diff, oritab, stack, curve
        integer           :: status
        write(*,'(A)') 'test_startup_child_envfsc'
        allocate(cline)
        call simple_getcwd(saved)
        call simple_mkdir(string('startup_envfsc'))
        call simple_chdir(string('startup_envfsc'), status)
        call simple_getcwd(root)
        call create_flex_pca_phantom_fixture(root, 1, truth_a, truth_b, truth_mean, truth_diff, oritab, stack, &
            &nptcls=NPHANTOM)
        call build_flex_pca_phantom_project(root//'/phantom.simple', stack, oritab, nptcls=NPHANTOM)
        call cline%set('prg',        'refine3D')
        call cline%set('projfile',   'phantom.simple')
        call cline%set('mkdir',      'no')
        call cline%set('oritype',    'ptcl3D')
        call cline%set('pgrp',       'c1')
        call cline%set('nstates',    1)
        call cline%set('nthr',       1)
        call cline%set('mskdiam',    FLEX_PHANTOM_MSKDIAM)
        call cline%set('box_crop',   CROP)
        call cline%set('objfun',     'cc')
        call cline%set('maxits_rec', 2)
        call cline%set('automsk',    'density')
        call cline%set('envfsc',     'yes')
        call child%start(name=string('STARTUP_ENVFSC'), cline=cline)
        call child%await_final_status()
        call assert_int(FORK_STATUS_STOPPED, child%status(), 'envfsc=yes: the spherical startup child validates and runs')
        call child%destroy
        curve = refine3D_fsc_fname(1)
        call assert_true(spherical_fsc_valid(curve, 1, CROP, FLEX_PHANTOM_SMPD*real(FLEX_PHANTOM_BOX)/real(CROP), &
            &FLEX_PHANTOM_MSKDIAM), 'envfsc=yes: the startup FSC is the certified spherical curve')
        call cline%kill
        call simple_chdir(saved, status)
    end subroutine test_startup_child_envfsc

    !> Local staging reuses a saved FSC only on the run's own mask convention: a direct certificate (a legacy one
    !! included) serves envfsc=no, a masked one (a guarded outcome records its mask too) only that mask; the producer's
    !! verified nu envelope is staged even when its FSC is declined, and an unverified one is removed
    subroutine test_staging_conventions()
        use simple_halfmap_diagnostics, only: certify_spherical_fsc
        use simple_refine3D_provenance, only: begin_reference_set, publish_reference_set, refine3D_provenance
        use simple_sigma2_state_file,   only: sigma2_state_digest_file
        use simple_file_digest,         only: file_digest
        class(parameters), allocatable :: params
        class(sp_project), allocatable :: project
        class(image),      allocatable :: volume
        type(refine3D_provenance) :: record
        type(string)              :: merged, halves(2), fsc, target, staged_envelope, nu_products(5)
        character(len=256)        :: message
        integer                   :: i, unit
        logical                   :: reused
        write(*,'(A)') 'test_staging_conventions'
        allocate(params, project, volume)
        params%projfile     = 'conventions_not_written.simple'
        params%oritype      = 'ptcl3D'
        params%box_crop     = BOX
        params%smpd_crop    = SMPD
        params%mskdiam      = 16.
        params%l_nonuniform = .false.
        params%l_ml_reg     = .false.
        merged    = 'conv_ref.mrc'
        halves(1) = 'conv_ref_even.mrc'
        halves(2) = 'conv_ref_odd.mrc'
        fsc       = 'conv_fsc.bin'
        call volume%new([BOX,BOX,BOX], SMPD)
        call volume%set_rmat_at(2, 2, 2, 1.)
        call volume%write(merged)
        call volume%write(halves(1))
        call volume%write(halves(2))
        call arr2file([(1. - real(i)/real(BOX), i=1,BOX/2)], fsc)
        call project%os_ptcl3D%new(1, is_ptcl=.true.)
        call staging_case('none',    .false., 'density', .true.,  'a direct certificate serves a direct run')
        call staging_case('none',    .true.,  'density', .false., 'direct to masked is declined')
        call staging_case('density', .true.,  'density', .true.,  'a density-corrected FSC serves a density run')
        call staging_case('density', .false., 'density', .false., 'a masked curve is declined by a direct run')
        call staging_case('density', .true.,  'nu',      .false., 'density to nu is declined')
        call staging_case('nu',      .true.,  'density', .false., 'nu to density is declined')
        call staging_case('nu',      .true.,  'nu',      .true.,  'an nu-corrected FSC serves an nu run')
        ! a legacy certificate records no mask: a direct measurement
        call fopen(unit, file=fsc//'.sphere', status='replace', action='write')
        write(unit,'(A)')    '&SPHERE_PCG_V2'
        write(unit,'(A)')    ' STATE=1, BOX='//int2str(BOX)//', SMPD=1.5, DIAMETER=16., RADIUS=4., ITERATION=1, NU_HANDOFF=0.,'
        write(unit,'(A,I0)') ' CURVE_DIGEST=', file_digest(fsc)
        write(unit,'(A)')    ' /'
        call fclose(unit)
        call legacy_case(.false., .true.,  'a legacy direct certificate serves a direct run')
        call legacy_case(.true.,  .false., 'a legacy direct certificate is declined by a masked run')
        ! the producer's verified nu envelope (producer state 2) travels without its FSC
        nu_products(1) = add2fbody(merged,    MRC_EXT, NUFILT_SUFFIX)
        nu_products(2) = add2fbody(halves(1), MRC_EXT, NUFILT_SUFFIX)
        nu_products(3) = add2fbody(halves(2), MRC_EXT, NUFILT_SUFFIX)
        nu_products(4) = add2fbody(merged,    MRC_EXT, NULOCRES_SUFFIX)
        nu_products(5) = refine3D_nu_envmask_fname(2)
        do i = 1,size(nu_products)
            call volume%set_rmat_at(3, 3, 3, real(i))
            call del_file(nu_products(i))
            call volume%write(nu_products(i))
        enddo
        params%l_nonuniform = .true.
        params%automsk      = 'nu'
        params%envfsc       = 'no'
        params%l_envfsc     = .false.
        call certify_spherical_fsc(fsc, 1, BOX, SMPD, 16., 1, 4., 'none')
        call begin_reference_set(merged)
        call publish_reference_set(params, project, project%os_ptcl3D, 2, merged, halves, fsc, 8.)
        params%l_nonuniform = .false.
        params%envfsc       = 'yes'
        params%l_envfsc     = .true.
        staged_envelope = refine3D_nu_envmask_fname(1)
        call del_file(staged_envelope)
        call record%new(merged, 'reference', message)
        call stage_refine3D_local_references(params, project, record, fsc, .false., target, reused)
        call assert_false(project%isthere_in_osout('fsc',1), 'the direct producer''s FSC is declined by an nu run')
        call assert_true(file_exists(staged_envelope), 'the verified nu envelope is staged without its FSC')
        if( file_exists(staged_envelope) ) call assert_true(sigma2_state_digest_file(staged_envelope) == &
            &sigma2_state_digest_file(nu_products(5)), 'the staged envelope is the producer''s, byte for byte')
        call begin_reference_set(merged)
        call publish_reference_set(params, project, project%os_ptcl3D, 2, merged, halves, fsc, 8.)
        call record%new(merged, 'reference', message)
        call stage_refine3D_local_references(params, project, record, fsc, .false., target, reused)
        call assert_false(file_exists(staged_envelope), 'an envelope the producer did not record is removed')
        call record%kill
        call project%kill()
        call volume%kill()
        deallocate(params, project, volume)
    contains
        subroutine staging_case( recorded, l_envfsc, automsk, l_expect, label )
            character(len=*), intent(in) :: recorded, automsk, label
            logical,          intent(in) :: l_envfsc, l_expect
            call certify_spherical_fsc(fsc, 1, BOX, SMPD, 16., 1, 4., recorded)
            call consumer_case(l_envfsc, automsk, l_expect, label)
        end subroutine staging_case

        subroutine legacy_case( l_envfsc, l_expect, label )
            logical,          intent(in) :: l_envfsc, l_expect
            character(len=*), intent(in) :: label
            call consumer_case(l_envfsc, 'density', l_expect, label)
        end subroutine legacy_case

        subroutine consumer_case( l_envfsc, automsk, l_expect, label )
            logical,          intent(in) :: l_envfsc, l_expect
            character(len=*), intent(in) :: automsk, label
            params%l_envfsc = l_envfsc
            params%envfsc   = merge('yes', 'no ', l_envfsc)
            params%automsk  = automsk
            call record%new(merged, 'reference', message)
            call stage_refine3D_local_references(params, project, record, fsc, .false., target, reused)
            call assert_true(project%isthere_in_osout('fsc',1) .eqv. l_expect, label)
        end subroutine consumer_case
    end subroutine test_staging_conventions

    subroutine run_spherical_startup( self, cline )
        class(startup_run), intent(inout) :: self
        class(cmdline),     intent(inout) :: cline
        class(parameters), allocatable :: params
        class(sp_project), allocatable :: project
        allocate(params, project)
        call params%new(cline, silent=.true.)
        call project%read(params%projfile)
        call ensure_spherical_startup(params, cline, project, params%box_crop, params%smpd_crop)
        call project%kill
    end subroutine run_spherical_startup

    !> Reconstruction children must not inherit pose regularization controls.
    subroutine test_prior_child_scope()
        use simple_chash, only: chash
        class(cmdline), allocatable :: cline
        class(chash),   allocatable :: job
        allocate(cline, job)
        call cline%set('refine', 'prob_neigh')
        call cline%set('cont_prior', 'shift')
        call cline%set('cont_prior_rot_sigma', 5.)
        call cline%set('cont_prior_shift_sigma', 2.)
        call cline%set('pose_cont', 'no')
        call cline%set('objfun', 'euclid')
        call cline%gen_job_descr(job)
        call assert_true(job%isthere('cont_prior'), 'matcher worker serialization retains Cartesian prior')
        call assert_true(job%isthere('cont_prior_rot_sigma'), 'matcher worker retains rotation prior width')
        call assert_true(job%isthere('cont_prior_shift_sigma'), 'matcher worker retains fixed shift prior width')
        call job%kill
        call strip_refine3D_search_only_args(cline)
        call assert_false(cline%defined('refine'), 'assembly child skips the polar neighbourhood table')
        call assert_false(cline%defined('cont_prior'), 'assembly child removes Cartesian prior')
        call assert_false(cline%defined('cont_prior_rot_sigma'), 'assembly child removes rotation prior width')
        call assert_false(cline%defined('cont_prior_shift_sigma'), 'assembly child removes fixed shift prior width')
        call assert_false(cline%defined('pose_cont'), 'assembly child removes continuous-pose control')
        call assert_true(cline%defined('objfun'), 'assembly child retains reconstruction objective')
        call cline%kill()
    end subroutine test_prior_child_scope

    ! Legacy halves can stage matching references but cannot certify an FSC.
    subroutine test_startup_staging()
        use simple_halfmap_diagnostics, only: certify_spherical_fsc, spherical_fsc_valid
        use simple_refine3D_provenance, only: refine3D_provenance
        use simple_sigma2_state_file,   only: sigma2_state_digest_file
        class(parameters), allocatable :: params
        class(sp_project), allocatable :: project
        class(image),      allocatable :: volume
        real,              allocatable :: fsc(:)
        type(refine3D_provenance) :: reference_record
        type(string)              :: source(3), target, target_path, fsc_file, missing_fsc, registered
        integer(int64)            :: digests(3)
        real                      :: registered_smpd
        integer                   :: i, registered_box
        character(len=256)        :: message
        logical                   :: reused
        write(*,'(A)') 'test_startup_staging'
        allocate(params, project, volume)
        params%projfile = 'ownership_not_written.simple'
        params%l_nonuniform = .false.
        source = [string('ownership.mrc'), string('ownership_even.mrc'), string('ownership_odd.mrc')]
        fsc_file = 'ownership_fsc.bin'
        missing_fsc = 'ownership_missing_fsc.bin'
        call volume%new([BOX,BOX,BOX], SMPD)
        call volume%set_rmat_at(1, 1, 1, 1.)
        do i = 1,3
            call volume%write(source(i))
        enddo
        allocate(fsc(BOX/2),source=1.)
        call arr2file(fsc,fsc_file)
        call assert_false(spherical_fsc_valid(fsc_file,1,BOX,SMPD,16.), 'a legacy curve has no solve provenance')
        call certify_spherical_fsc(fsc_file,1,BOX,SMPD,16.,1,4.,'none')
        call assert_true(spherical_fsc_valid(fsc_file,1,BOX,SMPD,16.), 'the certified spherical curve is reusable')
        call assert_false(spherical_fsc_valid(fsc_file,1,BOX,SMPD,16.,require_nu=.true.), &
            &'the published curve is usable before NU finishes and carries no NU handoff')
        call certify_spherical_fsc(fsc_file,1,BOX,SMPD,16.,1,4.,'none',8.)
        call assert_true(spherical_fsc_valid(fsc_file,1,BOX,SMPD,16.,4.,.true.,registered_smpd), &
            &'the completed NU handoff is bound to the curve')
        call assert_true(registered_smpd == 8.,'the certificate returns the selected NU bandwidth')
        call assert_false(spherical_fsc_valid(fsc_file,2,BOX,SMPD,16.), 'another state cannot consume the curve')
        call assert_false(spherical_fsc_valid(fsc_file,1,BOX,SMPD,20.), 'a different sphere requires a new solve')
        call arr2file(-fsc,fsc_file)
        call assert_false(spherical_fsc_valid(fsc_file,1,BOX,SMPD,16.), 'a replaced curve invalidates its digest')
        call volume%set_rmat_at(1, 1, 1, -1.)
        call volume%write(source(3))
        do i = 1,3
            digests(i) = sigma2_state_digest_file(source(i))
        enddo
        ! the prior-free pair (the PCG support's source) travels with the halves; a lone _base half does not
        call volume%write(string('ownership_even_unfil.mrc'))
        call volume%write(string('ownership_odd_unfil.mrc'))
        call volume%write(string('ownership_even_base.mrc'))
        ! as does the average on the sphere, the support's first source
        call volume%write(add2fbody(source(1), MRC_EXT, SPHERE_AVG_SUFFIX))
        ! No project file exists: staging must use and update the supplied project in memory.
        call project%os_ptcl3D%new(1, is_ptcl=.true.)
        call reference_record%new(source(1), 'reference', message)
        call stage_refine3D_local_references(params, project, reference_record, missing_fsc, .false., target, reused)
        call assert_false(reused, 'startup staging: legacy pair takes the base-half fallback')
        call assert_true(file_exists(add2fbody(add2fbody(target, MRC_EXT, '_even'), MRC_EXT, '_unfil')) .and. &
            &file_exists(add2fbody(add2fbody(target, MRC_EXT, '_odd'), MRC_EXT, '_unfil')), &
            &'startup staging: the prior-free _unfil pair is staged with the halves')
        call assert_false(file_exists(add2fbody(add2fbody(target, MRC_EXT, '_even'), MRC_EXT, '_base')), &
            &'startup staging: an incomplete _base pair is not staged')
        call assert_true(file_exists(add2fbody(target, MRC_EXT, SPHERE_AVG_SUFFIX)), &
            &'startup staging: the average on the sphere is staged with the volume')
        call assert_true(project%isthere_in_osout('vol', 1), 'startup staging: caller receives the volume registration')
        call project%get_vol('vol', 1, registered, registered_smpd, registered_box)
        target_path = simple_abspath(target)
        call assert_char(target_path%to_char(), registered%to_char(), 'startup staging: caller volume is the staged volume')
        call assert_int(BOX, registered_box, 'startup staging: registered native box')
        call assert_true(abs(registered_smpd-SMPD) < 1.e-6, 'startup staging: registered native sampling')
        call assert_false(project%isthere_in_osout('fsc',1), 'legacy halves cannot provide an iteration FSC')
        do i = 1,3
            call assert_true(sigma2_state_digest_file(source(i)) == digests(i), 'startup staging: source map bytes unchanged')
        enddo
        call assert_false(file_exists(params%projfile), 'startup staging: project publication remains with the caller')
        call test_chain_staging(params, project)
        params%l_ml_reg = .false.
        call test_reference_derivatives(params, project)
        call reference_record%kill
        call project%kill()
        call volume%kill()
    end subroutine test_startup_staging

    subroutine test_reference_derivatives( params, project )
        use simple_refine3D_provenance, only: begin_reference_set, publish_reference_set, refine3D_provenance
        use simple_refine3D_fnames,     only: refine3D_nu_envmask_fname
        use simple_sigma2_state_file,   only: sigma2_state_digest_file
        class(parameters), intent(inout) :: params
        class(sp_project), intent(in)    :: project
        real, allocatable :: values(:)
        type(refine3D_provenance) :: reference_record
        type(string)              :: merged, halves(2), fsc, source(6), staged(6), target, name
        integer(int64)            :: digests(6)
        real                      :: align_lp
        integer                   :: i
        logical                   :: reused
        character(len=256)        :: message
        write(*,'(A)') 'test_reference_derivatives'
        merged = 'nu_reference.mrc'
        halves = [string('nu_reference_even.mrc'), string('nu_reference_odd.mrc')]
        fsc = 'nu_fsc.bin'
        target = 'staged_reference.mrc'
        call arr2file([1.,0.], merged)
        do i = 1,2
            call arr2file([real(i),0.], halves(i))
        enddo
        call arr2file([1.,0.5], fsc)
        source(1) = add2fbody(merged, MRC_EXT, NUFILT_SUFFIX)
        source(2) = add2fbody(halves(1), MRC_EXT, NUFILT_SUFFIX)
        source(3) = add2fbody(halves(2), MRC_EXT, NUFILT_SUFFIX)
        source(4) = add2fbody(merged, MRC_EXT, NULOCRES_SUFFIX)
        source(5) = AUTOMASK_FBODY//'02'//MRC_EXT
        source(6) = refine3D_nu_envmask_fname(2)
        staged(1) = add2fbody(target, MRC_EXT, NUFILT_SUFFIX)
        name = add2fbody(target, MRC_EXT, '_even')
        staged(2) = add2fbody(name, MRC_EXT, NUFILT_SUFFIX)
        name = add2fbody(target, MRC_EXT, '_odd')
        staged(3) = add2fbody(name, MRC_EXT, NUFILT_SUFFIX)
        staged(4) = add2fbody(target, MRC_EXT, NULOCRES_SUFFIX)
        staged(5) = AUTOMASK_FBODY//'01'//MRC_EXT
        staged(6) = refine3D_nu_envmask_fname(1)
        do i = 1,size(source)
            call arr2file([real(i),0.], source(i))
            digests(i) = sigma2_state_digest_file(source(i))
        enddo
        params%l_nonuniform = .true.
        params%filt_mode = 'nonuniform'
        params%automsk = 'nu'
        params%lp = 9.
        call begin_reference_set(merged)
        call publish_reference_set(params, project, project%os_ptcl3D, 2, merged, halves, fsc, 8.)
        ! The live LP is an output of matching, not a fixed preparation setting.
        params%lp = 20.
        call reference_record%new(merged, 'reference', message)
        reused = stage_reference_derivatives(params, reference_record, target, align_lp, message)
        call assert_true(reused, 'NU bundle: verified derivatives are staged')
        call assert_true(abs(align_lp - 8.) < 1.e-6, 'NU bundle: recorded matching LP is restored')
        do i = 1,size(source)
            call assert_true(file_exists(staged(i)), 'NU bundle: recorded derivative exists at destination')
            if( .not. file_exists(staged(i)) ) cycle
            values = file2rarr(staged(i))
            call assert_true(size(values) == 2, 'NU bundle: destination shape')
            if( size(values) == 2 ) call assert_true(all(values == [real(i),0.]), 'NU bundle: copied independent values')
            call assert_true(sigma2_state_digest_file(source(i)) == digests(i), 'NU bundle: source bytes preserved')
        enddo
        call reference_record%new(merged, 'reference', message)
        reused = stage_reference_derivatives(params, reference_record, merged, align_lp, message)
        call assert_true(reused, 'NU bundle: in-place map copies are accepted')
        do i = 1,size(source)
            call assert_true(sigma2_state_digest_file(source(i)) == digests(i), 'NU bundle: in-place copies preserve bytes')
        enddo
        params%nu_msk_sig = params%nu_msk_sig + 1.
        reused = stage_reference_derivatives(params, reference_record, target, align_lp, message)
        call assert_false(reused, 'a change to the NU evidence threshold invalidates the prepared references')
        params%nu_msk_sig = params%nu_msk_sig - 1.
        params%automsk = 'no'
        call assert_true(file_exists(staged(5)), 'NU bundle: old destination mask exists before staging')
        call del_file(source(5))
        call begin_reference_set(merged)
        call publish_reference_set(params, project, project%os_ptcl3D, 2, merged, halves, fsc, 8.)
        call reference_record%new(merged, 'reference', message)
        reused = stage_reference_derivatives(params, reference_record, target, align_lp, message)
        call assert_true(reused, 'untapered NU stages its verified constituents without an envelope')
        call assert_false(file_exists(staged(5)), 'untapered NU removes the stale density window')
        call assert_false(file_exists(staged(6)), 'untapered NU removes the stale evidence envelope')
        params%automsk = 'density'
        call arr2file([21.,0.],source(5))
        call begin_reference_set(merged)
        call publish_reference_set(params, project, project%os_ptcl3D, 2, merged, halves, fsc, 8.)
        call reference_record%new(merged, 'reference', message)
        reused = stage_reference_derivatives(params, reference_record, target, align_lp, message)
        call assert_true(reused, 'density-tapered NU stages its prepared references')
        call assert_true(sigma2_state_digest_file(staged(5)) == sigma2_state_digest_file(source(5)), &
            &'the staged density window matches the window of the tapered references')
        call assert_false(file_exists(staged(6)), 'density taper needs only its density window')
        params%envmsklp = params%envmsklp + 1.
        call reference_record%new(merged, 'reference', message)
        reused = stage_reference_derivatives(params, reference_record, string('incompatible.mrc'), align_lp, message)
        call assert_false(reused, 'NU bundle: changed preparation settings use the fallback')
        name = add2fbody(string('incompatible.mrc'), MRC_EXT, NUFILT_SUFFIX)
        call assert_false(file_exists(name), 'NU bundle: rejected derivatives are not copied')
        params%envmsklp = params%envmsklp - 1.
        call begin_reference_set(merged)
        call publish_reference_set(params, project, project%os_ptcl3D, 2, merged, halves, fsc, 0.)
        call reference_record%new(merged, 'reference', message)
        reused = stage_reference_derivatives(params, reference_record, target, align_lp, message)
        call assert_false(reused, 'NU bundle: absent matching LP uses the fallback')
        params%l_nonuniform = .false.
        call begin_reference_set(merged)
        call publish_reference_set(params, project, project%os_ptcl3D, 2, merged, halves, fsc, 8.)
        params%l_nonuniform = .true.
        call reference_record%new(merged, 'reference', message)
        reused = stage_reference_derivatives(params, reference_record, target, align_lp, message)
        call assert_false(reused, 'NU bundle: unrecorded existing derivatives are not trusted')
        call reference_record%new(string('legacy.mrc'), 'reference', message)
        reused = stage_reference_derivatives(params, reference_record, target, align_lp, message)
        call assert_false(reused, 'NU bundle: absent provenance uses the fallback')
        call reference_record%kill
    end subroutine test_reference_derivatives

    subroutine test_chain_staging( params, project )
        use simple_trail_chain_manifest, only: trail_chain_manifest
        use simple_refine3D_provenance,  only: publish_reuse_provenance, reuse_provenance_matches
        use simple_sigma2_state_file,    only: sigma2_state_digest_file
        class(parameters), intent(inout) :: params
        class(sp_project), intent(inout) :: project
        type(trail_chain_manifest) :: manifest
        type(string)               :: files(3), anchor
        integer(int64)             :: sizes(4), digests(3)
        integer                    :: ncomponents, i, status
        logical                    :: valid
        character(len=256)         :: message
        write(*,'(A)') 'test_chain_staging'
        params%l_update_frac = .true.
        params%l_trail_rec = .true.
        params%l_m_estimator_flex = .false.
        params%oritype = 'ptcl3D'
        params%box_crop = BOX
        params%smpd_crop = SMPD
        call project%projinfo%new(1, is_ptcl=.false.)
        call project%projinfo%set(1, 'projname', 'ownership')
        call project%os_stk%new(1, is_ptcl=.false.)
        call project%os_stk%set(1, 'stk', 'ownership_particles.mrc')
        call project%os_ptcl3D%set(1, 'stkind', 1)
        call project%os_ptcl3D%set(1, 'indstk', 1)
        call project%os_ptcl3D%set_state(1, 1)
        call project%os_ptcl3D%set(1, 'eo', 0)
        call project%os_ptcl3D%set(1, 'updatecnt', 1)
        call project%os_ptcl3D%set_euler(1, [0.,0.,0.])
        call project%os_ptcl3D%set_shift(1, [0.,0.])
        files(1) = refine3D_rec_trail_manifest_fname(1)
        files(2) = refine3D_rec_trail_accum_fname(1, 'even')
        files(3) = refine3D_rec_trail_accum_fname(1, 'odd')
        ncomponents = 2
        sizes = 0_int64
        do i = 1,ncomponents
            call arr2file([real(i),0.], files(i+1))
            inquire(file=files(i+1)%to_char(), size=sizes(i))
        enddo
        call manifest%new(BOX, SMPD, 1, 1, 1, 1, sizes, 1., 1, [0_int64,0_int64])
        call manifest%write(files(1), status)
        call assert_int(0, status, 'startup chain: fixture manifest published')
        call publish_reuse_provenance(params, project, project%os_ptcl3D, 'chain', files(1), files(:ncomponents+1))
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'chain', &
            &files(1), files(:ncomponents+1), message)
        call assert_true(valid, 'startup chain: fixture provenance is consumable: '//trim(message))
        do i = 1,ncomponents+1
            digests(i) = sigma2_state_digest_file(files(i))
        enddo
        anchor = 'ownership.mrc'
        valid = stage_refine3D_local_chain(params, project, anchor, BOX, SMPD)
        call assert_true(valid, 'startup chain: compatible in-place chain accepted')
        do i = 1,ncomponents+1
            call assert_true(sigma2_state_digest_file(files(i)) == digests(i), 'startup chain: in-place file bytes unchanged')
        enddo
        call project%os_ptcl3D%set_euler(1, [1.,0.,0.])
        valid = stage_refine3D_local_chain(params, project, anchor, BOX, SMPD)
        call assert_false(valid, 'startup chain: changed producer poses reject reuse')
        call project%os_ptcl3D%set_euler(1, [0.,0.,0.])
        call assert_false(file_exists(params%projfile), 'startup chain: no project file read or write needed')
        call manifest%kill()
    end subroutine test_chain_staging

    ! Known impulses distinguish startup maps, assembled raw halves and assembled NU halves.
    subroutine test_reference_transition()
        class(parameters), allocatable         :: params
        class(cmdline),    allocatable         :: cline
        class(builder),    allocatable, target :: build
        class(image),      allocatable         :: volume
        type(string) :: merged, even, odd, nu_even, nu_odd, active
        integer      :: generation, center
        real         :: expected(BOX,BOX,BOX), even_value, odd_value
        write(*,'(A)') 'test_reference_transition'
        allocate(params, cline, build, volume)
        params%box               = BOX
        params%box_crop          = BOX
        params%smpd              = SMPD
        params%smpd_crop         = SMPD
        params%nstates           = 1
        params%msk_crop          = real(BOX/2-2)
        params%mskdiam           = 2.*SMPD*params%msk_crop
        params%kfromto           = [1,BOX/2-1]
        params%lp                = 6.
        params%center            = 'no'
        params%automsk           = 'no'
        params%filt_mode         = 'nonuniform'
        params%l_nonuniform      = .true.
        params%l_nonuniform_lpset= .false.
        params%l_cart_refine     = .true.
        params%l_lpset           = .true.
        params%l_noise_reg       = .false.
        params%l_ml_reg          = .true.
        call build%spproj%os_ptcl3D%new(1, is_ptcl=.true.)
        call build%spproj%os_ptcl3D%set(1, 'state', 1.)
        call build%spproj%os_ptcl3D%set(1, 'res', 6.)
        build%spproj_field => build%spproj%os_ptcl3D
        allocate(build%fsc(1,BOX/2), source=1.)
        call build%new_vols(params)
        call volume%new([BOX,BOX,BOX], SMPD)
        center = BOX/2+1
        merged = 'transition_startvol.mrc'
        call write_triplet(-10., -11.)
        params%vols(1)           = merged
        params%vols_even(1)      = even
        params%vols_odd(1)       = odd
        params%vols(2)           = 'untouched_state.mrc'
        call cline%set('vol_even', even)
        call cline%set('vol_odd', odd)
        do generation = 1,2
            if( generation == 1 )then
                merged = 'transition_recvol.mrc'
            else
                merged = 'transition_next_recvol.mrc'
            endif
            even_value = real(2*generation)
            odd_value  = even_value+1.
            call write_triplet(even_value, odd_value)
            call adopt_refine3D_reference(params, cline, 1, merged)
            call assert_char(merged%to_char(), params%vols(1)%to_char(), 'reference transition: active merged map')
            call assert_char(even%to_char(), params%vols_even(1)%to_char(), 'reference transition: active even map')
            call assert_char(odd%to_char(), params%vols_odd(1)%to_char(), 'reference transition: active odd map')
            active = cline%get_carg('vol1')
            call assert_char(merged%to_char(), active%to_char(), 'reference transition: child volume matches master')
            call assert_false(cline%defined('vol_even'), 'reference transition: obsolete explicit even input removed')
            call assert_false(cline%defined('vol_odd'), 'reference transition: obsolete explicit odd input removed')
            call assert_char('untouched_state.mrc', params%vols(2)%to_char(), 'reference transition: other state unchanged')
            ! Exercise the reader of the next iteration, with no parameter reconstruction.
            call read_filter_reproject_refvols(params, build, cline, map_shift=.false.)
            expected = 0.
            expected(center,center,center) = even_value
            call assert_true(maxval(abs(build%vol%get_rmat()-expected)) < 1.e-5, &
                &'reference transition: next iteration consumes assembled even NU content')
            expected(center,center,center) = odd_value
            call assert_true(maxval(abs(build%vol_odd%get_rmat()-expected)) < 1.e-5, &
                &'reference transition: next iteration consumes assembled odd NU content')
            call build%cftc%kill()
        enddo
        call volume%kill()
        call build%vol%kill()
        call build%vol_odd%kill()
        call build%vol2%kill()
        nullify(build%spproj_field)
        call build%spproj%kill()
        call cline%kill()
    contains
        subroutine write_triplet( even_amplitude, odd_amplitude )
            use simple_halfmap_diagnostics, only: certify_spherical_fsc
            real, intent(in) :: even_amplitude, odd_amplitude
            type(string) :: curve
            curve = refine3D_fsc_fname(1)
            call arr2file(build%fsc(1,:),curve)
            call certify_spherical_fsc(curve,1,BOX,SMPD,params%mskdiam,1,params%msk_crop,'none',params%lp)
            even    = add2fbody(merged, MRC_EXT, '_even')
            odd     = add2fbody(merged, MRC_EXT, '_odd')
            nu_even = add2fbody(even, MRC_EXT, NUFILT_SUFFIX)
            nu_odd  = add2fbody(odd, MRC_EXT, NUFILT_SUFFIX)
            call volume%zero()
            call volume%set_rmat_at(center, center, center, 40.)
            call volume%write(merged)
            call volume%write(even)
            call volume%set_rmat_at(center, center, center, 50.)
            call volume%write(odd)
            call volume%set_rmat_at(center, center, center, even_amplitude)
            call volume%write(nu_even)
            call volume%set_rmat_at(center, center, center, odd_amplitude)
            call volume%write(nu_odd)
        end subroutine write_triplet
    end subroutine test_reference_transition

end submodule simple_refine3D_strategy_tester
