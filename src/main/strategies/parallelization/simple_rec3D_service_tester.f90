!@descr: library tests of fractional reconstruction through reconstruct3D and the reconstruction service
! On FLEX's two-conformer phantom (simple_test_flex_phantom_fixture): fractional state weights that
! are not a function of the true conformer alone reconstruct each state as the weight mixture of the
! truth maps (same frame, 8 A low-pass), at least as well as the hard reconstruction of the same
! particles matches its truth, minus 0.01; 0/1 weights equal to the labels reproduce the hard maps
! byte for byte, also with weights outside a particle's 95% of energy beside them (nothing inserts
! them); a trailing seed represents the applied mass; a trailing chain of
! another weight set generation is re-seeded, one of the same is blended; a
! state left without particles is dropped and its previous maps are carried forward.
module simple_rec3D_service_tester
use simple_defs,                        only: logfhandle
use simple_string,                      only: string
use simple_string_utils,                only: int2str_pad
use simple_syslib,                      only: simple_mkdir, simple_chdir, simple_rename
use simple_fileio,                      only: files_identical, simple_copy_file
use simple_image,                       only: image
use simple_cmdline,                     only: cmdline
use simple_sp_project,                  only: sp_project
use simple_commanders_rec,              only: commander_rec3D
use simple_state_weight_set,            only: state_weight_set
use simple_trail_chain_manifest,        only: trail_chain_manifest, TRAIL_MANIFEST_OK
use simple_refine3D_fnames,             only: refine3D_state_vol_fname, refine3D_rec_trail_manifest_fname
use simple_test_truth_metrics,          only: compare_to_truth, published_final_fsc_matches
use simple_test_flex_phantom_fixture, only: create_flex_pca_phantom_fixture, build_flex_pca_phantom_project, &
    &FLEX_PHANTOM_BOX, FLEX_PHANTOM_NPTCLS, FLEX_PHANTOM_SMPD, FLEX_PHANTOM_MSKDIAM
use simple_error,                       only: simple_exception
use simple_test_utils,                  only: assert_false, assert_int, assert_true, enter_fixture, leave_fixture, tests_failed
implicit none
#include "simple_local_flags.inc"
private
public :: run_all_rec3D_service_lib_tests

integer, parameter :: NTHR       = 4
integer, parameter :: NSTATES    = 2
real,    parameter :: CORR_LP    = 8.0   !< same-frame low-pass of the map correlations (A)
! the margin of the flex-on-SIMPLE plan, measured weighted minus hard -0.0001 to +0.0004; MASS_RELTOL is not derived
real,    parameter :: CORR_MARGIN = 0.01
real,    parameter :: MASS_RELTOL = 1.e-5
! beside a weight of one, a weight outside the particle's 95% of energy: it makes no member
real,    parameter :: W_OUTSIDE   = 0.2

type(string) :: root, truth(NSTATES), oritab, stack

contains

    subroutine run_all_rec3D_service_lib_tests()
        type(string) :: cwd_saved, truth_mean, truth_diff
        integer      :: nfail0
        write(*,'(A)') '**** running fractional reconstruction library tests ****'
        nfail0 = tests_failed
        call enter_fixture('rec3D_service', cwd_saved, root)
        call create_flex_pca_phantom_fixture(root, NTHR, truth(1), truth(2), truth_mean, truth_diff, oritab, stack)
        call test_labels_equal_hard('eq', 0.)
        call test_labels_equal_hard('out', W_OUTSIDE)
        call test_fractional_phantom()
        call test_trailing_weight_identity()
        call test_empty_state_carried()
        call test_request_settings()
        call test_final_shell_geometry()
        call test_native_final_support()
        call simple_chdir(root)
        call leave_fixture(cwd_saved, root, nfail0)
    end subroutine run_all_rec3D_service_lib_tests

    !> conformer A (odd rows, state 1) or B (even rows, state 2) of the phantom
    pure integer function conformer( i )
        integer, intent(in) :: i
        conformer = merge(1, 2, mod(i,2) == 1)
    end function conformer

    !> the fixed fractional rule: mostly the particle's conformer, modulated by its index, so a
    !! state's expected map is a mixture of both truth maps rather than either of them
    subroutine fractional_weights( weights, labels )
        real,    intent(out) :: weights(FLEX_PHANTOM_NPTCLS,NSTATES)
        integer, intent(out) :: labels(FLEX_PHANTOM_NPTCLS)
        integer :: i
        do i = 1, FLEX_PHANTOM_NPTCLS
            weights(i,1) = merge(0.75, 0.30, conformer(i) == 1) + 0.1 * cos(0.37 * real(i))
            weights(i,2) = 1. - weights(i,1)
            labels(i)    = maxloc(weights(i,:), dim=1)
        enddo
    end subroutine fractional_weights

    !> a fresh phantom project in dir (entered), states set to labels
    subroutine make_project( dir, labels )
        character(len=*), intent(in) :: dir
        integer,          intent(in) :: labels(FLEX_PHANTOM_NPTCLS)
        class(sp_project), allocatable :: project
        integer                        :: i
        allocate(project)
        call simple_chdir(root)
        call simple_mkdir(string(dir))
        call build_flex_pca_phantom_project(root//'/'//dir//'/phantom.simple', stack, oritab)
        call simple_chdir(string(dir))
        call project%read(string('phantom.simple'))
        do i = 1, FLEX_PHANTOM_NPTCLS
            call project%os_ptcl3D%set_state(i, labels(i))
        enddo
        call project%write(string('phantom.simple'))
        call project%kill
    end subroutine make_project

    !> the weights the reconstruction applies: the members' weights of the published set, zero elsewhere
    subroutine read_applied_weights( applied )
        use, intrinsic :: iso_fortran_env, only: real32
        real, intent(out) :: applied(FLEX_PHANTOM_NPTCLS,NSTATES)
        class(sp_project), allocatable :: project
        type(state_weight_set)         :: wset
        real(real32),      allocatable :: column(:)
        integer                        :: s
        allocate(project)
        call project%read(string('phantom.simple'))
        call wset%new(project, project%os_ptcl3D)
        do s = 1, NSTATES
            call wset%get_applied_weights(s, column)
            applied(:,s) = column
        enddo
        call wset%kill
        call project%kill
    end subroutine read_applied_weights

    subroutine publish_weights( weights, labels )
        real,    intent(in) :: weights(FLEX_PHANTOM_NPTCLS,NSTATES)
        integer, intent(in) :: labels(FLEX_PHANTOM_NPTCLS)
        class(sp_project), allocatable :: project
        type(state_weight_set)         :: wset
        integer                        :: i
        allocate(project)
        call project%read(string('phantom.simple'))
        call wset%publish(project, project%os_ptcl3D, string('phantom.simple'), &
            &[(i, i = 1, FLEX_PHANTOM_NPTCLS)], weights, labels, 'tester')
        call wset%kill
        call project%kill
    end subroutine publish_weights

    !> a request's settings (states, one part, no filter, every state) replace the caller's parameters for the
    !! reconstruction only: one weight column reconstructs one state under a caller of two states and state=2,
    !! whose parameters come back unchanged
    subroutine test_request_settings()
        use simple_rec3D_service, only: rec3D_service, rec3D_request, REC3D_WEIGHTS_TABLE, REC3D_OUTPUT_RAW, &
            &REC3D_DISPATCH_INPROC
        use simple_parameters,    only: parameters
        use simple_builder,       only: builder
        use simple_eo_partition,  only: ensure_field_halves
        use simple_fileio,        only: file_exists
        class(parameters),   allocatable :: params
        class(builder),      allocatable :: build
        class(cmdline),      allocatable :: cline, cline_rec
        type(rec3D_service), allocatable :: service
        type(rec3D_request)              :: request
        integer                          :: truth_labels(FLEX_PHANTOM_NPTCLS), i
        write(*,'(A)') 'test_request_settings'
        truth_labels = [(conformer(i), i = 1, FLEX_PHANTOM_NPTCLS)]
        call make_project('request', truth_labels)
        allocate(params, build, cline, cline_rec, service)
        call cline%set('prg',         'reconstruct3D')
        call cline%set('projfile',    'phantom.simple')
        call cline%set('mkdir',       'no')
        call cline%set('nstates',     NSTATES)
        call cline%set('state',       2)
        call cline%set('mskdiam',     FLEX_PHANTOM_MSKDIAM)
        call cline%set('pgrp',        'c1')
        call cline%set('postprocess', 'no')
        call cline%set('oritype',     'ptcl3D')
        call cline%set('objfun',      'cc')
        call cline%set('nthr',        NTHR)
        call build%init_params_and_build_general_tbox(cline, params)
        call build%build_strategy3D_tbox(params)
        call ensure_field_halves(build%spproj, params%oritype, params%projfile)
        ! the command line the reconstruction takes, as the FLEX caller gives it
        cline_rec = cline
        call cline_rec%set('nstates',   1)
        call cline_rec%set('filt_mode', 'none')
        call cline_rec%set('automsk',   'no')
        call cline_rec%delete('state')
        request%pinds = [(i, i = 1, FLEX_PHANTOM_NPTCLS)]
        allocate(request%weights_table(FLEX_PHANTOM_NPTCLS,1), source=1.)
        request%weights       = REC3D_WEIGHTS_TABLE
        request%output        = REC3D_OUTPUT_RAW
        request%prefix        = 'request'
        request%register      = .false.
        request%dispatch      = REC3D_DISPATCH_INPROC
        request%nstates       = 1
        request%one_part      = .true.
        request%no_nonuniform = .true.
        request%no_trail_rec  = .true.
        request%all_states    = .true.
        request%no_automsk    = .true.
        call service%new(params, build, cline_rec, REC3D_DISPATCH_INPROC)
        call service%execute(params, build, cline_rec, request)
        call service%kill
        call assert_true(file_exists(string('request_state01_even.mrc')), 'the request''s one state is reconstructed')
        call assert_false(file_exists(string('request_state02_even.mrc')), 'no second state is reconstructed')
        call assert_int(NSTATES, params%nstates, 'the caller''s state count comes back')
        call assert_true(params%l_state_defined, 'the caller''s state selection comes back')
        call assert_int(2, params%state, 'the caller''s selected state comes back')
        call build%kill_strategy3D_tbox
        call build%kill_general_tbox
        call cline_rec%kill
        call cline%kill
    end subroutine test_request_settings

    !> reconstruct3D in this process and directory
    subroutine run_rec3D( l_weighted, extra_key, extra_val )
        logical,                    intent(in)           :: l_weighted
        character(len=*),           optional, intent(in) :: extra_key(:), extra_val(:)
        type(commander_rec3D)       :: xrec3D
        class(cmdline), allocatable :: cline
        integer                     :: i
        allocate(cline)
        call cline%set('prg',         'reconstruct3D')
        call cline%set('projfile',    'phantom.simple')
        call cline%set('mkdir',       'no')
        call cline%set('nstates',     NSTATES)
        call cline%set('mskdiam',     FLEX_PHANTOM_MSKDIAM)
        call cline%set('pgrp',        'c1')
        call cline%set('postprocess', 'no')
        call cline%set('nthr',        NTHR)
        if( l_weighted ) call cline%set('m_estimator', 'flex')
        if( present(extra_key) )then
            do i = 1, size(extra_key)
                call cline%set_from_text(trim(extra_key(i)), trim(extra_val(i)))
            enddo
        endif
        call xrec3D%execute(cline)
        call cline%kill
    end subroutine run_rec3D

    ! A real cosine at each of the independent axial frequencies gives one exact
    ! correlation per shell. Flip the sign beyond shell 16 to plant the crossing.
    subroutine test_final_shell_geometry()
        use simple_halfmap_diagnostics, only: evaluate_halfmap_pair, halfmap_diagnostics_result
        class(image), allocatable :: even,odd
        type(halfmap_diagnostics_result) :: diag
        complex, allocatable :: spectrum(:,:,:)
        integer :: box,k
        real :: smpd
        allocate(even,odd)
        do box=24,48,24
            smpd = 48./real(box)
            allocate(spectrum(box/2+1,box,box),source=(0.,0.))
            spectrum(:,1,1) = (1.,0.)
            call even%new([box,box,box],smpd)
            call even%set_cmat(spectrum)
            call even%ifft
            do k=17,box/2
                spectrum(k+1,1,1) = (-1.,0.)
            enddo
            call odd%new([box,box,box],smpd)
            call odd%set_cmat(spectrum)
            call odd%ifft
            call evaluate_halfmap_pair(1,even,odd,diag,with_cfar=.false.)
            call assert_int(box/2,size(diag%fsc),'FSC contains every measured shell')
            call assert_true(abs(diag%res(box/2)-2.*smpd) < 1.e-6,'finest shell is the measured Nyquist')
            call assert_true(all(abs(diag%threshold_res-48./min(16,box/2)) < 1.e-6),&
                &'both thresholds use the planted crossing, or the last shell if above through Nyquist')
            call odd%copy(even)
            call odd%mul(-1.)
            call evaluate_halfmap_pair(1,even,odd,diag,with_cfar=.false.)
            call assert_true(all(diag%threshold_res == 0.),'neither threshold reached is recorded as absent')
            deallocate(spectrum)
        enddo
        call even%kill
        call odd%kill
        call diag%kill
    end subroutine test_final_shell_geometry

    !> No-ML ending on a native grid: each state's native mask must reproduce its
    !! prior-free halves when installed explicitly on an independent reconstruction.
    subroutine test_native_final_support()
        use simple_parameters, only: parameters
        use simple_final_rec, only: calc_final_rec
        use simple_final_halfmaps, only: final_fsc_valid
        use simple_fileio, only: file_exists
        class(parameters), allocatable :: params
        class(sp_project), allocatable :: project
        class(cmdline), allocatable    :: stage
        type(commander_rec3D)          :: rec
        class(image), allocatable      :: ones
        type(string)                   :: mask, half, stem
        character(len=2)               :: state_id
        character(len=16)              :: args(5)
        integer :: i, state
        call make_project('native_support', [(conformer(i),i=1,FLEX_PHANTOM_NPTCLS)])
        allocate(params, project, stage)
        params%pgrp     = 'c1'
        params%nstates  = NSTATES
        params%nthr     = NTHR
        params%mskdiam  = FLEX_PHANTOM_MSKDIAM
        params%box = FLEX_PHANTOM_BOX
        params%smpd = FLEX_PHANTOM_SMPD
        params%box_crop = FLEX_PHANTOM_BOX / 2
        params%smpd_crop = 2. * FLEX_PHANTOM_SMPD
        params%postprocess = 'no'
        call stage%set('automsk', 'nu')
        call stage%set('filt_mode', 'nonuniform')
        call stage%set('ml_reg', 'no')
        call calc_final_rec(params, project, string('phantom.simple'), stage, rec, .true., CORR_LP, particle_final=.true.)
        call assert_false(final_fsc_valid(string('.'),1,params%box_crop,params%smpd_crop), &
            &'cropped geometry cannot validate a native final report')
        call assert_false(final_fsc_valid(string('.'),1,params%box,params%smpd_crop), &
            &'equal dimensions with the wrong pixel size cannot validate a native final report')
        allocate(ones)
        call ones%new([params%box,params%box,params%box],params%smpd)
        ones = 1.
        call ones%write(string('ones.mrc'))
        call ones%kill
        args = [character(len=16) :: '1','oracle_mask.mrc','cc','no','5']
        do state = 1, NSTATES
            write(state_id,'(I2.2)') state
            stem = 'rec_final_state'//state_id
            call assert_true(published_final_fsc_matches(string('.'),state,params%box,params%smpd), &
                &'three final FSCs agree with independent shell sums from the published native halves')
            ! Other state replays can replace public envelope files. Use the installed window saved for this state.
            if( file_exists(stem//'_automsk_window.mrc') )then
                mask = stem//'_automsk_window.mrc'
            else
                mask = stem//'_fsc_density_mask.mrc'
            endif
            call simple_copy_file(mask, string('oracle_mask.mrc'))
            args(1) = state_id
            args(2) = 'oracle_mask.mrc'
            call run_rec3D(.false., [character(len=12) :: 'state','mskfile','objfun','ml_reg','maxits_rec','automsk'], &
                &[args,'no              '])
            half = state_map_fname(state,'_odd_unfil')
            call assert_true(files_identical(half,stem//'_odd_unfil.mrc'),'published native odd matches explicit-mask solve')
            half = state_map_fname(state,'_even_unfil')
            call assert_true(files_identical(half,stem//'_even_unfil.mrc'),'published native even matches explicit-mask solve')
            args(2) = 'ones.mrc'
            call run_rec3D(.false., [character(len=12) :: 'state','mskfile','objfun','ml_reg','maxits_rec','automsk'], &
                &[args,'no              '])
            call assert_true(files_identical(half,stem//'_fullbox_even_unfil.mrc'),'full-box even equals CLI all-ones solve')
            half = state_map_fname(state,'_odd_unfil')
            call assert_true(files_identical(half,stem//'_fullbox_odd_unfil.mrc'),'full-box odd equals CLI all-ones solve')
        enddo
        ! The ordinary automsk=no sphere and the full-box inverse differ outside the sphere.
        call stage%set('automsk','no')
        call stage%set('filt_mode','none')
        call calc_final_rec(params, project, string('phantom.simple'), stage, rec, .true., CORR_LP, particle_final=.true.)
        call assert_true(published_final_fsc_matches(string('.'),1,params%box,params%smpd), &
            &'sphere final publishes three reproducible FSCs')
        block
            real, allocatable :: voxels(:,:,:)
            call ones%new([params%box,params%box,params%box],params%smpd)
            do i=1,2
                half = string('rec_final_state01')//trim(merge('_even','_odd ',i==1))//'_unfil.mrc'
                call ones%read(half)
                voxels = ones%get_rmat()
                call assert_true(all(voxels(1:3,1:3,1:3) == 0.),'sphere excludes the corner')
                half = string('rec_final_state01_fullbox')//trim(merge('_even','_odd ',i==1))//'_unfil.mrc'
                call ones%read(half)
                voxels = ones%get_rmat()
                call assert_true(maxval(abs(voxels(1:3,1:3,1:3))) > 1.e-9,'full-box solve retains exterior density')
            enddo
            call ones%kill
        end block
        ! With ML and no lagged map the primary base bootstraps on a sphere, while
        ! the replay acquires a density envelope. Cold-solve the third FSC's pair on it.
        call make_project('bootstrap_density', [(conformer(i),i=1,FLEX_PHANTOM_NPTCLS)])
        params%box_crop = params%box
        call stage%set('automsk','density')
        call stage%set('ml_reg','yes')
        call stage%set('objfun','euclid')
        call calc_final_rec(params, project, string('phantom.simple'), stage, rec, .true., CORR_LP, particle_final=.true.)
        stem = 'rec_final_state01'
        call assert_true(published_final_fsc_matches(string('.'),1,params%box,params%smpd), &
            &'bootstrap density FSC uses the separate supported pair')
        call simple_copy_file(stem//'_fsc_density_mask.mrc',string('oracle_mask.mrc'))
        args = [character(len=16) :: '1','oracle_mask.mrc','euclid','yes','5']
        call run_rec3D(.false., [character(len=12) :: 'state','mskfile','objfun','ml_reg','maxits_rec','automsk'], &
            &[args,'no              '])
        do i=1,2
            half = trim(merge('_even','_odd ',i==1))//'_unfil'
            call assert_true(files_identical(state_map_fname(1,half%to_char()),stem//'_automsk'//half//'.mrc'), &
                &'separately published density half matches its explicit-mask cold solve')
        enddo
        call stage%kill
        call project%kill
    end subroutine test_native_final_support

    !> 0/1 weights equal to the hard labels give the hard run's state maps and half maps byte for byte, also
    !! when every third particle carries w_other for the other state: a weight outside the particle's 95% of
    !! energy is as absent
    subroutine test_labels_equal_hard( dir, w_other )
        use simple_fileio,            only: file_exists
        use simple_sigma2_state_file, only: SIGMA2_STATE_FNAME
        character(len=*), intent(in) :: dir
        real,             intent(in) :: w_other
        character(len=5), parameter :: SUFFIXES(3) = [character(len=5) :: '', '_even', '_odd']
        real                        :: weights(FLEX_PHANTOM_NPTCLS,NSTATES)
        integer                     :: truth_labels(FLEX_PHANTOM_NPTCLS), i, s, k
        type(string)                :: fname, fname_hard
        logical                     :: l_equal
        write(*,'(A)') 'test_labels_equal_hard '//dir
        truth_labels = [(conformer(i), i = 1, FLEX_PHANTOM_NPTCLS)]
        call make_project(dir, truth_labels)
        call run_rec3D(.false.)
        call assert_false(file_exists(SIGMA2_STATE_FNAME), 'standalone Euclidean reconstruction leaves sigma2 absent')
        do s = 1, NSTATES
            do k = 1, size(SUFFIXES)
                fname      = state_map_fname(s, trim(SUFFIXES(k)))
                fname_hard = fname//'.hard'
                call simple_rename(fname, fname_hard)
            enddo
        enddo
        weights = 0.
        do i = 1, FLEX_PHANTOM_NPTCLS
            weights(i,truth_labels(i)) = 1.
            if( mod(i,3) == 0 ) weights(i,3-truth_labels(i)) = w_other
        enddo
        call publish_weights(weights, truth_labels)
        call run_rec3D(.true.)
        l_equal = .true.
        do s = 1, NSTATES
            do k = 1, size(SUFFIXES)
                fname      = state_map_fname(s, trim(SUFFIXES(k)))
                fname_hard = fname//'.hard'
                l_equal = l_equal .and. files_identical(fname, fname_hard)
            enddo
        enddo
        call assert_true(l_equal, dir//': 0/1 weights equal to the labels reproduce the hard maps bit for bit')
        call fname%kill
        call fname_hard%kill
    end subroutine test_labels_equal_hard

    !> A state that lost every particle while the other has them: the
    !! run completes, the empty state's previous maps stay byte for byte, the other state is rewritten
    subroutine test_empty_state_carried()
        character(len=5),  parameter   :: SUFFIXES(3) = [character(len=5) :: '', '_even', '_odd']
        class(sp_project), allocatable :: project
        type(string)                   :: fname, fname_prev
        integer                        :: truth_labels(FLEX_PHANTOM_NPTCLS), i, k, status
        logical                        :: l_kept
        allocate(project)
        write(*,'(A)') 'test_empty_state_carried'
        truth_labels = [(conformer(i), i = 1, FLEX_PHANTOM_NPTCLS)]
        call make_project('empty_rec', truth_labels)
        call run_rec3D(.false.)
        do k = 1, size(SUFFIXES)
            fname      = state_map_fname(2, trim(SUFFIXES(k)))
            fname_prev = fname//'.prev'
            call simple_copy_file(fname, fname_prev, status)
            if( status /= 0 ) THROW_HARD('could not keep '//fname%to_char())
        enddo
        fname      = state_map_fname(1, '')
        fname_prev = fname//'.prev'
        call simple_copy_file(fname, fname_prev, status)
        if( status /= 0 ) THROW_HARD('could not keep '//fname%to_char())
        ! every particle to state 1: state 2 has none
        call project%read(string('phantom.simple'))
        do i = 1, FLEX_PHANTOM_NPTCLS
            call project%os_ptcl3D%set_state(i, 1)
        enddo
        call project%write(string('phantom.simple'))
        call project%kill
        call run_rec3D(.false.)
        l_kept = .true.
        do k = 1, size(SUFFIXES)
            fname      = state_map_fname(2, trim(SUFFIXES(k)))
            fname_prev = fname//'.prev'
            l_kept = l_kept .and. files_identical(fname, fname_prev)
        enddo
        call assert_true(l_kept, 'pcg: the empty state keeps its previous maps byte for byte')
        fname      = state_map_fname(1, '')
        fname_prev = fname//'.prev'
        call assert_false(files_identical(fname, fname_prev), 'pcg: the populated state is reconstructed again')
        call fname%kill
        call fname_prev%kill
    end subroutine test_empty_state_carried

    function state_map_fname( s, suffix ) result( fname )
        integer,          intent(in) :: s
        character(len=*), intent(in) :: suffix
        type(string) :: fname
        fname = string('recvol_state')//int2str_pad(s,2)//suffix//'.mrc'
    end function state_map_fname

    !> per state: the weighted map against its expected mixture, the hard map against its truth
    subroutine test_fractional_phantom()
        real         :: weights(FLEX_PHANTOM_NPTCLS,NSTATES), applied(FLEX_PHANTOM_NPTCLS,NSTATES)
        real         :: corr_frac(NSTATES), corr_hard(NSTATES), masses(2,NSTATES), f05, f0143
        integer      :: labels(FLEX_PHANTOM_NPTCLS), truth_labels(FLEX_PHANTOM_NPTCLS), i, s
        type(string) :: mixture
        write(*,'(A)') 'test_fractional_phantom'
        call fractional_weights(weights, labels)
        truth_labels = [(conformer(i), i = 1, FLEX_PHANTOM_NPTCLS)]
        ! hard: the same particles labelled by their conformer
        call make_project('hard', truth_labels)
        call run_rec3D(.false.)
        do s = 1, NSTATES
            call compare_to_truth(truth(s), refine3D_state_vol_fname(s), FLEX_PHANTOM_MSKDIAM, corr_hard(s), &
                &f05, f0143, corr_lp=CORR_LP)
        enddo
        ! fractional
        call make_project('frac', labels)
        call publish_weights(weights, labels)
        call run_rec3D(.true.)
        ! the expected mixture is that of the applied weights: the set drops what lies outside a particle's 95%
        call read_applied_weights(applied)
        call assert_true(count(applied > 0.) < count(weights > 0.) .and. any(applied > 0. .and. applied < 1.), &
            &'the fixture has weights outside the 95% and fractional members')
        masses = 0.
        do i = 1, FLEX_PHANTOM_NPTCLS
            masses(conformer(i),:) = masses(conformer(i),:) + applied(i,:)
        enddo
        do s = 1, NSTATES
            mixture = string('mixture_state')//int2str_pad(s,2)//'.mrc'
            call write_mixture(mixture, masses(:,s))
            call compare_to_truth(mixture, refine3D_state_vol_fname(s), FLEX_PHANTOM_MSKDIAM, corr_frac(s), &
                &f05, f0143, corr_lp=CORR_LP)
            write(logfhandle,'(A,I0,A,2F9.1,A,F7.4,A,F7.4)') '>>> FRACTIONAL PHANTOM STATE ', s, &
                &' MASS A/B', masses(:,s), ' CORR(WEIGHTED, MIXTURE)=', corr_frac(s), ' CORR(HARD, TRUTH)=', corr_hard(s)
            call assert_true(corr_frac(s) >= corr_hard(s) - CORR_MARGIN, &
                &': a weighted state map matches its expected mixture as well as the hard map its truth')
        enddo
        call mixture%kill
    end subroutine test_fractional_phantom

    !> the expected map of a state: the truth maps mixed by the state's mass from each conformer
    subroutine write_mixture( fname, masses )
        class(string), intent(in) :: fname
        real,          intent(in) :: masses(2)
        type(image) :: a, b
        integer     :: ldim(3)
        ldim = [FLEX_PHANTOM_BOX, FLEX_PHANTOM_BOX, FLEX_PHANTOM_BOX]
        call a%new(ldim, FLEX_PHANTOM_SMPD, wthreads=.false.)
        call b%new(ldim, FLEX_PHANTOM_SMPD, wthreads=.false.)
        call a%read(truth(1))
        call b%read(truth(2))
        call a%mul(masses(1) / sum(masses))
        call b%mul(masses(2) / sum(masses))
        call a%add(b)
        call a%write(fname)
        call a%kill
        call b%kill
    end subroutine write_mixture

    !> trailing chains under fractional weights: the seed represents the applied mass, and a chain of another
    !! weight set generation is re-seeded (generation 1) while one of the same generation is blended (generation 2)
    subroutine test_trailing_weight_identity()
        type(trail_chain_manifest) :: man
        real                       :: weights(FLEX_PHANTOM_NPTCLS,NSTATES), applied(FLEX_PHANTOM_NPTCLS,NSTATES)
        real                       :: mass_seed, mass_expected
        integer                    :: labels(FLEX_PHANTOM_NPTCLS), status
        integer(kind=8)            :: id_first(2), id_second(2)
        write(*,'(A)') 'test_trailing_weight_identity'
        call fractional_weights(weights, labels)
        call make_project('trail', labels)
        call publish_weights(weights, labels)
        call read_applied_weights(applied)
        mass_expected = sum(applied(:,1))
        call run_rec3D(.true., [character(len=16) :: 'trail_seed'], [character(len=16) :: 'yes'])
        call man%read(refine3D_rec_trail_manifest_fname(1), status)
        call assert_int(TRAIL_MANIFEST_OK, status, 'the trailing seed publishes a manifest')
        mass_seed = man%get_mrep()
        id_first  = man%get_wset_id()
        write(logfhandle,'(A,2F12.3)') '>>> TRAILING SEED MASS EXPECTED/CHAIN ', mass_expected, mass_seed
        call assert_true(abs(mass_seed - mass_expected) <= MASS_RELTOL * mass_expected, &
            &'the chain represents the applied mass of the state')
        ! a fractional update of half the rows under a NEW weight set generation: re-seeded, not blended
        call fractional_update_then_new_generation(weights, labels)
        call run_rec3D(.true., [character(len=16) :: 'update_frac', 'trail_rec'], [character(len=16) :: '0.5', 'yes'])
        call man%read(refine3D_rec_trail_manifest_fname(1), status)
        id_second = man%get_wset_id()
        call assert_true(any(id_second /= id_first), 'the new weight set generation is recorded with the chain')
        call assert_int(1, man%get_gen(), 'a chain of another weight set generation is re-seeded, never blended')
        ! the same update under the same generation: blended
        call run_rec3D(.true., [character(len=16) :: 'update_frac', 'trail_rec'], [character(len=16) :: '0.5', 'yes'])
        call man%read(refine3D_rec_trail_manifest_fname(1), status)
        call assert_int(2, man%get_gen(), 'a chain of the same weight set generation is blended')
        call assert_true(all(man%get_wset_id() == id_second), 'the blended chain keeps its weight set identity')
        call man%kill
    end subroutine test_trailing_weight_identity

    !> every row updated once, half of them in the current sample; then the weights republished, so the
    !! set's generation (its identity) changes
    subroutine fractional_update_then_new_generation( weights, labels )
        real,    intent(in) :: weights(FLEX_PHANTOM_NPTCLS,NSTATES)
        integer, intent(in) :: labels(FLEX_PHANTOM_NPTCLS)
        class(sp_project), allocatable :: project
        integer                        :: i
        allocate(project)
        call project%read(string('phantom.simple'))
        do i = 1, FLEX_PHANTOM_NPTCLS
            call project%os_ptcl3D%set(i, 'updatecnt', 1.)
            call project%os_ptcl3D%set(i, 'sampled', merge(1., 0., mod(i,4) < 2))
        enddo
        call project%write(string('phantom.simple'))
        call project%kill
        call publish_weights(weights, labels)
    end subroutine fractional_update_then_new_generation

end module simple_rec3D_service_tester
