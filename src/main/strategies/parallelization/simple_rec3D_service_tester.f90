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
use simple_defs,                      only: logfhandle
use simple_string,                    only: string
use simple_string_utils,              only: int2str_pad
use simple_syslib,                    only: simple_mkdir, simple_chdir, simple_rename
use simple_fileio,                    only: files_identical, simple_copy_file
use simple_image,                     only: image
use simple_cmdline,                   only: cmdline
use simple_sp_project,                only: sp_project
use simple_commanders_rec,            only: commander_rec3D
use simple_state_weight_set,          only: state_weight_set
use simple_trail_chain_manifest,      only: trail_chain_manifest, TRAIL_MANIFEST_OK
use simple_refine3D_fnames,           only: refine3D_state_vol_fname, refine3D_rec_trail_manifest_fname
use simple_test_truth_metrics,        only: compare_to_truth, published_final_fsc_matches, final_record_field
use simple_test_flex_phantom_fixture, only: create_flex_pca_phantom_fixture, build_flex_pca_phantom_project, &
    &FLEX_PHANTOM_BOX, FLEX_PHANTOM_NPTCLS, FLEX_PHANTOM_SMPD, FLEX_PHANTOM_MSKDIAM
use simple_error,                     only: simple_exception
use simple_test_utils,                only: assert_false, assert_int, assert_true, enter_fixture, leave_fixture, tests_failed
implicit none
#include "simple_local_flags.inc"
private
public :: run_all_rec3D_service_lib_tests, test_rec_gpu

integer, parameter :: NTHR        = 4
integer, parameter :: NSTATES     = 2
real,    parameter :: CORR_LP     = 8.0 ! same-frame low-pass of the map correlations (A)
! the weighted map may correlate CORR_MARGIN below the hard one; MASS_RELTOL is not derived
real,    parameter :: CORR_MARGIN = 0.01
real,    parameter :: MASS_RELTOL = 1.e-5
! beside a weight of one, a weight outside the particle's 95% of energy: it makes no member
real,    parameter :: W_OUTSIDE   = 0.2

! Observe the filtered bootstrap before the second reconstruction replaces its working products.
type, extends(commander_rec3D) :: initial_map_probe
    integer :: calls = 0
  contains
    procedure :: execute => observe_initial_map
end type initial_map_probe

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
        call test_iteration_fsc('no',      .false., .false.)
        call test_iteration_fsc('density', .false., .false.)
        call test_iteration_fsc('density', .true.,  .false.)
        call test_iteration_fsc('density', .false., .true.)
        call test_iteration_fsc('density', .true.,  .true.)
        call test_iteration_fsc_corrected(.false.)
        call test_iteration_fsc_corrected(.true.)
        call test_final_shell_geometry()
        call test_native_final_support()
        call test_nu_final()
        call test_final_replay()
        call simple_chdir(root)
        call leave_fixture(cwd_saved, root, nfail0)
    end subroutine run_all_rec3D_service_lib_tests

    subroutine test_rec_gpu(key)
        use simple_compute_route,      only: compute_route
        use simple_memory_monitor,     only: mem_monitor_is_enabled
        use simple_gpu_traffic,        only: gpu_traffic
        use simple_rec_device,         only: rec_device
        use simple_rec_device_factory, only: make_rec_device
        use simple_reconstructor,      only: test_rec_device_operators
        use simple_defs,               only: OSMPL_PAD_FAC
        use simple_gpu_budget,         only: gpu_budget
        use simple_gpu_open,           only: open_gpu_route
        character(len=*), intent(in) :: key
        class(rec_device), allocatable :: device
        type(compute_route) :: route
        type(gpu_budget)    :: budget
        type(gpu_traffic), target :: traffic
        call test_rec_cache()
        call open_gpu_route(key, .false., 1, route, budget, traffic)
        call make_rec_device(route, budget, OSMPL_PAD_FAC*FLEX_PHANTOM_BOX, traffic, device)
        if( .not. allocated(device) )then
            if( key == 'no' ) call assert_true(traffic%all_calls() == 0, 'CPU reconstruction made no GPU calls')
            write(*,'(A)') 'PCG GPU fixture: '//route%describe()
            call assert_false(route%refused(), 'the requested reconstruction GPU is available')
            if( key == 'auto' ) call test_gpu_phantom(key, 'CPU')
            return
        endif
#ifdef MACOSX
        if( mem_monitor_is_enabled() )then
            call test_unified_memory_footprint(device, traffic)
            deallocate(device)
            call traffic%new()
            call open_gpu_route(key, .false., 1, route, budget, traffic)
            call make_rec_device(route, budget, OSMPL_PAD_FAC*FLEX_PHANTOM_BOX, traffic, device)
            call assert_true(allocated(device), 'PCG device can be reopened after the footprint measurement')
            if( .not. allocated(device) ) return
        endif
#endif
        call test_rec_device_operators(device)
        call test_manufactured_pcg(device)
        call device%kill()
        call assert_true(traffic%peak_bytes() > 0, 'PCG device records its allocator peak before teardown')
        deallocate(device)
        call test_gpu_phantom(key, 'GPU')
        call test_obs_without_room()
    end subroutine

    ! A pass keeps its batches' observations on the device for the insertion while its share has room. With room
    ! for one batch of four, the three others are prepared again from their images at the insertion, and the
    ! maps are those of a pass that kept every batch. A batch is more than one chunk of the preparation
    subroutine test_obs_without_room()
        use, intrinsic :: iso_fortran_env, only: int64
        integer,           parameter :: NP = 384, NB = 96
        real,              parameter :: ROOM_MAP_RTOL = 2.2e-6
        character(len=12), parameter :: PRODUCTS(*)   = [character(len=12) :: '_even','_odd','']
        type(string) :: saved, truth_mean, truth_diff, fname
        class(image), allocatable :: img
        real,         allocatable :: expected(:,:,:), actual(:,:,:)
        integer(int64) :: batch_bytes
        real           :: rel, worst
        integer        :: nfail0, labels(NP), i, s, nkept, nrefused
        logical        :: l_ran
        write(*,'(A)') 'test_obs_without_room'
        nfail0 = tests_failed
        call enter_fixture('rec_obs_room', saved, root)
        call create_flex_pca_phantom_fixture(root,NTHR,truth(1),truth(2),truth_mean,truth_diff,oritab,stack,nptcls=NP)
        labels = [(conformer(i),i=1,NP)]
        batch_bytes = 0_int64
        call card_pass('kept', labels, NB, .false., batch_bytes, nkept, nrefused, l_ran)
        call assert_true(l_ran, 'the particles'' devices take the pass')
        if( l_ran )then
            call assert_true(nkept == NP / NB .and. nrefused == 0, 'a share with room keeps every batch''s observations')
            call card_pass('room', labels, NB, .true., batch_bytes, nkept, nrefused, l_ran)
            call assert_true(nkept == 1 .and. nrefused == NP / NB - 1, 'a share with room for one batch keeps one')
            allocate(img)
            call img%new([FLEX_PHANTOM_BOX,FLEX_PHANTOM_BOX,FLEX_PHANTOM_BOX],FLEX_PHANTOM_SMPD)
            worst = 0.
            do s = 1, NSTATES
                do i = 1, size(PRODUCTS)
                    fname = state_map_fname(s,trim(PRODUCTS(i)))
                    call img%read(root//'/kept/'//fname)
                    expected = img%get_rmat()
                    call img%read(fname)
                    actual = img%get_rmat()
                    rel    = norm2(expected-actual)/max(tiny(1.), norm2(expected))
                    worst  = max(worst,rel)
                    call assert_true(rel < ROOM_MAP_RTOL, 'observations prepared again give the kept ones'' '//fname%to_char())
                enddo
            enddo
            write(*,'(A,ES12.4)') 'largest map relative L2 difference, observations kept and prepared again: ', worst
            call img%kill()
        endif
        call simple_chdir(root)
        call leave_fixture(saved,root,nfail0)
    end subroutine test_obs_without_room

    ! One pass in directory dir: the particles prepared on the device in batches of nb that keep their
    ! observations, inserted there, and the maps solved on the host. l_tight leaves room for one batch and a half
    ! of batch_bytes, which the pass without it reports. l_ran false: no device took the pass
    subroutine card_pass( dir, labels, nb, l_tight, batch_bytes, nkept, nrefused, l_ran )
        use, intrinsic :: iso_fortran_env, only: int64
        use simple_parameters,             only: parameters
        use simple_builder,                only: builder
        use simple_eo_partition,           only: ensure_field_halves
        use simple_gpu_budget,             only: gpu_budget
        use simple_gpu_device,             only: gpu_device
        use simple_gpu_traffic,            only: gpu_traffic
        use simple_matcher_gpu_ptcls,      only: gpu_ptcl_flow
        use simple_matcher_ptcl_io,        only: prepimgbatch, killimgbatch, ptcl_read_session
        use simple_rec3D_exec,             only: rec3D_worker_exec, rec3D_master_exec, rec_assemble_bench
        character(len=*), intent(in)    :: dir
        integer,          intent(in)    :: labels(:), nb
        logical,          intent(in)    :: l_tight
        integer(int64),   intent(inout) :: batch_bytes
        integer,          intent(out)   :: nkept, nrefused
        logical,          intent(out)   :: l_ran
        class(parameters),    allocatable         :: params
        class(builder),       allocatable         :: build
        class(cmdline),       allocatable         :: cline
        class(gpu_ptcl_flow), allocatable         :: flow
        type(gpu_budget),     allocatable, target :: budget
        type(gpu_traffic),    allocatable, target :: traffic
        character(len=:),     allocatable         :: message
        real,                 allocatable         :: powers(:,:)
        integer,              allocatable         :: pinds(:)
        type(rec_assemble_bench) :: bench
        type(ptcl_read_session)  :: rsess
        type(gpu_device)         :: gpu
        integer(int64)           :: room, nbytes
        real                     :: ring(2,4,1)
        integer                  :: status, i0, i
        nkept    = 0
        nrefused = 0
        call make_project(dir, labels)
        allocate(params, build, cline, flow, budget, traffic)
        call cline%set('prg',         'reconstruct3D')
        call cline%set('projfile',    'phantom.simple')
        call cline%set('mkdir',       'no')
        call cline%set('nstates',     NSTATES)
        call cline%set('mskdiam',     FLEX_PHANTOM_MSKDIAM)
        call cline%set('pgrp',        'c1')
        call cline%set('postprocess', 'no')
        call cline%set('oritype',     'ptcl3D')
        call cline%set('objfun',      'cc')
        call cline%set('automsk',     'no')
        call cline%set('filt_mode',   'none')
        call cline%set('mlx',         'no')
        call cline%set('nthr',        NTHR)
        call build%init_params_and_build_general_tbox(cline, params)
        call build%build_strategy3D_tbox(params)
        call ensure_field_halves(build%spproj, params%oritype, params%projfile)
        call gpu%new
        call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1, gpu%shares_host_memory())
        call gpu%kill
        call traffic%new
        call flow%new(budget, traffic, status, message)
        if( status == 0 )then
            ! no rings are read: one shell of four angles
            ring = reshape([0., -2., 2., 0., 0., 2., -2., 0.], [2,4,1])
            call flow%load(params, build, 2, ring, status, message)
        endif
        l_ran = status == 0
        if( l_ran )then
            if( l_tight )then
                ! another tenant of the share
                room = budget%share_bytes() - budget%resident_bytes() - budget%work_bytes()
                call budget%hold_resident(room - (3_int64 * batch_bytes) / 2_int64)
            endif
            pinds = [(i, i=1,size(labels))]
            allocate(powers(1,nb))
            call prepimgbatch(params, build, nb)
            call rsess%new(params)
            do i0 = 1, size(pinds), nb
                call rsess%read(params, build, nb, pinds(i0:i0+nb-1), [1,nb])
                call flow%prepare_batch(params, build, nb, pinds(i0:i0+nb-1), build%imgbatch(:nb), .true., powers)
            enddo
            call rsess%kill
            call killimgbatch(build)
            call flow%kept_count(nkept, nrefused, nbytes)
            if( .not. l_tight ) batch_bytes = nbytes / int(max(1, nkept), int64)
            call rec3D_worker_exec(params, build, cline, pinds, ptcls=flow)
            call rec3D_master_exec(params, build, cline, bench, .false.)
        endif
        call flow%kill
        call budget%kill
        call traffic%kill
        call build%kill_strategy3D_tbox
        call build%kill_general_tbox
        call cline%kill
    end subroutine card_pass

#ifdef MACOSX
    ! The host arrays are resident at both markers. The three copies between them belong to MLX.
    subroutine test_unified_memory_footprint(device, traffic)
        use, intrinsic :: iso_fortran_env, only: int64
        use simple_rec_device,             only: rec_device
        use simple_gpu_traffic,            only: gpu_traffic
        use simple_memory_monitor,         only: mem_report, memory_sample
        class(rec_device),         intent(inout) :: device
        type(gpu_traffic), target, intent(inout) :: traffic
        integer, parameter   :: N = 192
        real,    allocatable :: volume(:,:,:), diagonal(:,:,:)
        type(memory_sample) :: before, live
        integer(int64)      :: planted, delta
        logical             :: verified
        allocate(volume(N,N,N), source=1.)
        allocate(diagonal(N+1,2*N,2*N), source=1.)
        planted = (2_int64*size(volume) + size(diagonal)) * (storage_size(1.) / 8)
        call mem_report('pcg.plant.begin', boundary=.true., sample=before)
        call device%load(volume, volume, diagonal, 0.)
        call mem_report('pcg.plant.live', sample=live)
        call device%kill()
        call mem_report('pcg.plant.end', boundary=.true.)
        write(*,'(A,I0,A,I0)') 'MLX planted bytes=', planted, ' allocator active bytes=', traffic%active_bytes()
        call assert_true(traffic%active_bytes() >= planted, 'the allocator saw all three PCG buffers')
        delta = live%footprint - before%footprint
        verified = before%footprint >= 0 .and. live%footprint >= 0 .and. abs(delta - planted) <= planted/20
        if( verified )then
            write(*,'(A,I0)') 'MLX footprint inclusion verified, delta bytes=', delta
        else
            write(*,'(A,2(1X,I0))') 'MLX footprint inclusion unverified, before/live bytes=', before%footprint, live%footprint
        endif
    end subroutine
#endif

    subroutine test_rec_cache()
        use, intrinsic :: iso_fortran_env, only: int64
        use simple_compute_route,          only: compute_route
        use simple_defs,                   only: GIB
        use simple_gpu_budget,             only: gpu_budget
        use simple_rec_device_factory,     only: plan_rec_fft
        type(compute_route) :: route
        type(gpu_budget)    :: budget
        integer(int64)      :: cache
        call route%new('auto',.true.)
        call route%look(.true.,.false.,.false.,'')
        call plan(256,128*GIB,64*GIB)
        call assert_true(route%on_gpu() .and. cache == 4*GIB, '256-cubed FFT retains a 4 GiB cache')
        call plan(512,128*GIB,64*GIB)
        call assert_true(route%on_gpu() .and. cache == 32*GIB, '512-cubed FFT retains a 32 GiB cache')
        call plan(512,24*GIB,8*GIB)
        call assert_true(cache == 4*GIB, 'live FFT and runtime leave 4 GiB for reuse')
        call plan(512,20*GIB,8*GIB)
        call assert_true(route%on_gpu() .and. cache == 0, 'a fitting FFT can run without caching freed buffers')
        call plan(512,-1_int64,-1_int64)
        call assert_true(cache == GIB/4, 'unreported device capacity uses the shared conservative cache floor')
        call plan(512,19*GIB,8*GIB)
        call assert_true(.not.route%on_gpu() .and. .not.route%refused(), 'auto accepts CPU when the working set exceeds its share')
        call route%new('yes',.true.)
        call route%look(.true.,.false.,.false.,'')
        call plan(512,128*GIB,GIB/2)
        call assert_true(route%refused(), 'required reconstruction rejects an oversized individual FFT buffer')
        call budget%kill

    contains

        ! the plan on a budget of one part on a device of unified memory
        subroutine plan( padded, device_bytes, buffer_bytes )
            integer,        intent(in) :: padded
            integer(int64), intent(in) :: device_bytes, buffer_bytes
            call budget%new(device_bytes, buffer_bytes, 1, .true.)
            call plan_rec_fft(padded, budget, route, cache)
        end subroutine plan

    end subroutine

    ! Constant spectra make H = (2 + 3 + 1) I on the hard support, M = E^2 / 4 there.
    ! E alternates between 1 and 1/2, so two conjugate directions span the exact solution.
    subroutine test_manufactured_pcg(device)
        use simple_rec_device, only: rec_device
        use simple_pcg_solver, only: pcg_iterate, pcg_solver_options, pcg_solver_outcome
        class(rec_device), intent(inout) :: device
        integer, parameter :: N = 30, M = 2*N
        real,    parameter :: TOL = 80*epsilon(1.)
        real                     :: b(N,N,N), x(N,N,N), mask(N,N,N), env(N,N,N)
        real                     :: khat(M/2+1,M,M), pre(M/2+1,M,M), prior(M/2+1,M,M)
        type(pcg_solver_options) :: opts
        type(pcg_solver_outcome) :: result
        integer                  :: i
        write(*,'(A)') 'test_manufactured_pcg'
        khat = 2.
        prior = 3.
        pre = 0.25
        env = 1.
        env(1::2,:,:) = 0.5
        mask = 1.
        mask(:,:,1) = 0.
        b = reshape([(sin(real(i)), i=1,N**3)],shape(b)) * mask
        x = -10. * b
        opts%maxits = 5
        opts%rtol = TOL
        opts%residual_replace = 2
        opts%start_max_rel_residual = 1.
        call device%load(b,x,khat,1.,prior)
        call device%set_weights(env,pre,mask)
        call pcg_iterate(device, opts, result)
        call device%finish(x)
        call assert_true(result%start_rejected, 'a warm start with residual greater than one is discarded')
        call assert_int(2, result%iteration_count, 'two eigenvalues converge in two iterations')
        call assert_true(result%stop_reason == 'rtol', 'the replaced residual meets the stopping tolerance')
        call assert_true(maxval(abs(6.*x-b)) < TOL, 'the two-eigenvalue solution satisfies 6x=b on support')
        call assert_true(all(x(:,:,1) == 0.), 'the solution stays zero outside the hard support')
        call assert_int(2, result%final_rel_residual_m_iter, 'the exit residual belongs to the converged iterate')
        x = 0.
        opts%maxits = 2
        opts%rtol = 0.
        opts%mres_at_exit = .false.
        call device%load(b,x,khat,1.,prior)
        call device%set_weights(env,pre,mask)
        call pcg_iterate(device, opts, result)
        call device%finish(x)
        call assert_true(result%stop_reason == 'fixed_iterations', 'fixed-iteration stop is preserved')
        call assert_int(1, result%final_rel_residual_m_iter, 'skipping the exit preconditioner reports iteration one')
        call assert_true(maxval(abs(6.*x-b)) < TOL, 'skipping the exit preconditioner preserves the iterate')
        ! Reload the same device on the full box with an identity preconditioner and no Fourier prior.
        b(:,:,1) = 1.
        x = 0.
        opts%maxits = 1
        call device%load(b,x,khat,1.)
        call pcg_iterate(device, opts, result)
        call device%finish(x)
        call assert_true(maxval(abs(3.*x-b)) < TOL, 'a full-box reload releases the previous mask, prior and preconditioner')
        x = 0.
        khat = -2.
        call device%load(b,x,khat,1.)
        call pcg_iterate(device, opts, result)
        call device%finish(x)
        call assert_true(result%stop_reason == 'indefinite' .and. result%failure_iteration == 1, &
            &'negative curvature reaches the reconstruction failure handler')
        call assert_true(all(x == 0.), 'the indefinite first step leaves the start intact')
    end subroutine

    ! Both production routes reconstruct exactly the same CTF-corrupted observations and even/odd labels.
    subroutine test_gpu_phantom(key, expected_route)
        character(len=*), intent(in) :: key, expected_route
        integer,           parameter :: NP       = 256
        real,              parameter :: MAP_RTOL = 6.e-6 ! about 3x the observed Metal relative L2 error
        character(len=12), parameter :: KEYS(*) = [character(len=12) :: 'mlx','maxits_rec','ml_reg','maxits_ml', &
            &'objfun','automsk','filt_mode']
        character(len=12) :: args(size(KEYS))
        character(len=12), parameter :: PRODUCTS(*) = [character(len=12) :: '_even_unfil','_odd_unfil','_even','_odd','']
        type(string) :: saved, truth_mean, truth_diff, fname
        class(image), allocatable :: img
        real,         allocatable :: expected(:,:,:), actual(:,:,:)
        real    :: corr, f05, f0143, rel, worst
        integer :: nfail0, labels(NP), i, s
        write(*,'(A)') 'test_gpu_phantom'
        nfail0 = tests_failed
        call enter_fixture('rec_gpu',saved,root)
        call create_flex_pca_phantom_fixture(root,NTHR,truth(1),truth(2),truth_mean,truth_diff,oritab,stack,nptcls=NP)
        labels = [(conformer(i),i=1,NP)]
        args = [character(len=12) :: 'no','5','yes','2','euclid','no','none']
        call make_project('cpu',labels)
        call run_rec3D(.false.,KEYS,args)
        call make_project(key,labels)
        args(1) = key
        call run_rec3D(.false.,KEYS,args)
        allocate(img)
        call img%new([FLEX_PHANTOM_BOX,FLEX_PHANTOM_BOX,FLEX_PHANTOM_BOX],FLEX_PHANTOM_SMPD)
        worst = 0.
        do s=1,NSTATES
            call compare_to_truth(truth(s),state_map_fname(s,''),FLEX_PHANTOM_MSKDIAM,corr,f05,f0143,corr_lp=CORR_LP)
            call assert_true(corr > 0.8, 'reconstruct3D with mlx='//key//' recovers the planted conformer')
            call assert_true(diag_value(s,'even','compute_route',solve_kind='base') == expected_route .and. &
                &diag_value(s,'odd','compute_route',solve_kind='base') == expected_route, &
                &'mlx='//key//' solved both base maps on '//expected_route)
            call assert_true(diag_value(s,'even','compute_route') == expected_route .and. &
                &diag_value(s,'odd','compute_route') == expected_route, 'mlx='//key//' solved both regularized maps on '//expected_route)
            do i=1,size(PRODUCTS)
                fname = state_map_fname(s,trim(PRODUCTS(i)))
                call img%read(root//'/cpu/'//fname)
                expected = img%get_rmat()
                call img%read(fname)
                actual = img%get_rmat()
                rel = norm2(expected-actual)/max(tiny(1.), norm2(expected))
                worst = max(worst,rel)
                call assert_true(rel < MAP_RTOL, 'CPU and mlx='//key//' agree on '//fname%to_char())
            enddo
        enddo
        write(*,'(A,ES12.4)') 'largest map relative L2 difference: ', worst
        call img%kill()
        call simple_chdir(root)
        call leave_fixture(saved,root,nfail0)
    end subroutine

    ! conformer A (odd rows, state 1) or B (even rows, state 2) of the phantom
    pure integer function conformer( i )
        integer, intent(in) :: i
        conformer = merge(1, 2, mod(i,2) == 1)
    end function conformer

    ! the fixed fractional rule: mostly the particle's conformer, modulated by its index, so a
    ! state's expected map is a mixture of both truth maps rather than either of them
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

    ! a fresh phantom project in dir (entered), states set to labels
    subroutine make_project( dir, labels )
        character(len=*), intent(in) :: dir
        integer,          intent(in) :: labels(:)
        class(sp_project), allocatable :: project
        integer :: i
        allocate(project)
        call simple_chdir(root)
        call simple_mkdir(string(dir))
        call build_flex_pca_phantom_project(root//'/'//dir//'/phantom.simple', stack, oritab, nptcls=size(labels))
        call simple_chdir(string(dir))
        call project%read(string('phantom.simple'))
        do i = 1, size(labels)
            call project%os_ptcl3D%set_state(i, labels(i))
        enddo
        call project%write(string('phantom.simple'))
        call project%kill
    end subroutine make_project

    ! the weights the reconstruction applies: the members' weights of the published set, zero elsewhere
    subroutine read_applied_weights( applied )
        use, intrinsic :: iso_fortran_env, only: real32
        real, intent(out) :: applied(FLEX_PHANTOM_NPTCLS,NSTATES)
        class(sp_project), allocatable :: project
        real(real32),      allocatable :: column(:)
        type(state_weight_set) :: wset
        integer                :: s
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
        type(state_weight_set) :: wset
        integer                :: i
        allocate(project)
        call project%read(string('phantom.simple'))
        call wset%publish(project, project%os_ptcl3D, string('phantom.simple'), &
            &[(i, i = 1, FLEX_PHANTOM_NPTCLS)], weights, labels, 'tester')
        call wset%kill
        call project%kill
    end subroutine publish_weights

    ! a request's settings (states, one part, no filter, every state) replace the caller's parameters for the
    ! reconstruction only: one weight column reconstructs one state under a caller of two states and state=2,
    ! whose parameters come back unchanged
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
        type(rec3D_request) :: request
        integer             :: truth_labels(FLEX_PHANTOM_NPTCLS), i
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

    ! reconstruct3D in this process and directory
    subroutine run_rec3D( l_weighted, extra_key, extra_val )
        logical,                    intent(in) :: l_weighted
        character(len=*), optional, intent(in) :: extra_key(:), extra_val(:)
        class(cmdline), allocatable :: cline
        type(commander_rec3D) :: xrec3D
        integer               :: i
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

    ! Replay the same cropped particle observations with a focus window and with
    ! a sphere. Only the latter half-map pair may provide the operational curve.
    subroutine test_iteration_fsc(mode,ml,nu)
        use simple_fileio,              only: file2rarr, arr2file
        use simple_refine3D_strategy,   only: ensure_spherical_startup
        use simple_parameters,          only: parameters
        use simple_halfmap_diagnostics, only: spherical_fsc_valid, certify_spherical_fsc
        use simple_refine3D_fnames,     only: refine3D_fsc_fname
        use simple_sigma2_bootstrap,    only: ensure_sigma2_for_iteration
        character(len=*), intent(in) :: mode
        logical,          intent(in) :: ml, nu
        integer,           parameter   :: BOX  = 32
        real,              parameter   :: SMPD = FLEX_PHANTOM_SMPD*FLEX_PHANTOM_BOX/BOX
        character(len=12), parameter   :: KEYS(*) = [character(len=12) :: 'automsk','objfun','state','box_crop','maxits_rec', &
            &'ml_reg','filt_mode']
        character(len=*),  parameter   :: SUFFIX(2) = [character(len=11) :: '_even_unfil','_odd_unfil']
        class(image),      allocatable :: even,odd
        class(cmdline),    allocatable :: restart
        class(parameters), allocatable :: params,default_params
        class(sp_project), allocatable :: project
        real,              allocatable :: oracle(:),measured(:),focused(:)
        character(len=12) :: args(size(KEYS)), window_key, window_file
        logical           :: seeded
        type(string)      :: curve,half
        integer           :: i
        allocate(even,odd,restart)
        args = [character(len=12) :: 'no','cc','1','32','2','no','none']
        if( ml )then
            args(2) = 'euclid'
            args(6) = 'yes'
        endif
        call make_project('sphere_fsc_'//mode//'_'//trim(args(6))//trim(merge('_nu','   ',nu)), [(conformer(i), i=1,FLEX_PHANTOM_NPTCLS)])
        if( ml )then
            call restart%set('nthr',NTHR)
            call ensure_sigma2_for_iteration(restart,string('phantom.simple'),'ptcl3D',1,FLEX_PHANTOM_BOX, &
                &FLEX_PHANTOM_SMPD,'ITERATION FSC TEST',seeded)
        endif
        call run_rec3D(.false.,KEYS,args)
        call even%new([BOX,BOX,BOX],SMPD)
        call odd%new([BOX,BOX,BOX],SMPD)
        half = state_map_fname(1,'_even_unfil')
        call even%read(half)
        call odd%read(state_map_fname(1,'_odd_unfil'))
        call even%fft
        call odd%fft
        allocate(oracle(BOX/2))
        call even%fsc(odd,oracle)
        if( mode == 'no' )then
            window_key = 'mskfile'
            window_file = 'window.mrc'
            call even%new([FLEX_PHANTOM_BOX,FLEX_PHANTOM_BOX,FLEX_PHANTOM_BOX],FLEX_PHANTOM_SMPD)
            even = 1.
            call even%write(string(trim(window_file)))
        else
            ! Freeze the lagged density. Each reconstruction derives the same support from it.
            window_key = 'vol1'
            window_file = 'lagged.mrc'
            call simple_copy_file(truth(1),string(trim(window_file)))
        endif
        args(1) = mode
        if( nu ) args(7) = 'nonuniform'
        call run_rec3D(.false.,[KEYS,window_key],[args,window_file])
        curve = refine3D_fsc_fname(1)
        focused = file2rarr(curve)
        call assert_true(maxval(abs(focused-oracle)) > 1.e-3,mode//' supported negative control differs from spherical FSC')
        call assert_false(spherical_fsc_valid(curve,1,BOX,SMPD,FLEX_PHANTOM_MSKDIAM),'focused FSC is ineligible for restart')
        do i=1,2
            call simple_copy_file(state_map_fname(1,trim(SUFFIX(i))),string('fresh'//trim(SUFFIX(i))//'.mrc'))
        enddo
        call run_rec3D(.false.,[KEYS,window_key,'sphere_fsc  '],[args,window_file,'yes         '])
        measured = file2rarr(curve)
        call assert_true(all(abs(measured-oracle) < 1.e-5),'every iteration FSC shell agrees with a separate spherical solve')
        do i=1,2
            call assert_true(files_identical(state_map_fname(1,trim(SUFFIX(i))),string('fresh'//trim(SUFFIX(i))//'.mrc')), &
                &mode//' '//trim(SUFFIX(i))//' equals a fresh cold solve on its support')
        enddo
        if( ml .and. mode == 'density' )then
            call assert_false(files_identical(half,state_map_fname(1,'_even')), 'ML replay produces a regularized half')
        endif
        call even%kill
        call odd%kill
        if( mode /= 'no' ) return
        ! Replace the certified bytes with the focused curve, keeping its length,
        ! state name and the old certificate. Exercise the actual restart decision.
        call arr2file(focused,curve)
        allocate(params,project)
        call restart%set('prg','refine3D')
        call restart%set('projfile','phantom.simple')
        call restart%set('mkdir','no')
        call restart%set('pgrp','c1')
        call restart%set('nthr',NTHR)
        call restart%set('nstates',NSTATES)
        call restart%set('box_crop',BOX)
        call restart%set('maxits_rec',2)
        call restart%set('mskdiam',FLEX_PHANTOM_MSKDIAM)
        call restart%set('objfun','cc')
        call restart%set('oritype','ptcl3D')
        call params%new(restart)
        call project%read(params%projfile)
        call ensure_spherical_startup(params,restart,project,BOX,SMPD)
        measured = file2rarr(curve)
        call assert_true(all(abs(measured-oracle) < 1.e-5),'startup reconstructs every spherical FSC shell')
        call assert_true(files_identical(half,string('fresh_even_unfil.mrc')),'startup preserves the saved reference half')
        ! The auto wrapper can request the native grid from parameters initialized on a crop.
        ! CLI zero resolves to the box default. Certify wrong-radius curves with otherwise matching metadata.
        allocate(default_params)
        call restart%set('mskdiam',0.)
        call default_params%new(restart)
        call assert_true(default_params%mskdiam > 0.,'zero CLI diameter resolves to the native box default')
        do i=1,NSTATES
            curve = refine3D_fsc_fname(i)
            call certify_spherical_fsc(curve,i,FLEX_PHANTOM_BOX,FLEX_PHANTOM_SMPD,default_params%mskdiam, &
                &1,default_params%msk_crop,'none')
        enddo
        call ensure_spherical_startup(default_params,restart,project,FLEX_PHANTOM_BOX,FLEX_PHANTOM_SMPD)
        do i=1,NSTATES
            curve = refine3D_fsc_fname(i)
            call assert_true(spherical_fsc_valid(curve,i,FLEX_PHANTOM_BOX,FLEX_PHANTOM_SMPD,default_params%mskdiam, &
                &default_params%msk),'startup replaces a wrong-radius certificate on the native grid')
            measured = file2rarr(curve)
            call assert_int(FLEX_PHANTOM_BOX/2,size(measured),'zero-diameter startup writes every native shell')
        enddo
        call project%kill
        call restart%kill
    end subroutine test_iteration_fsc

    ! envfsc=yes: the iteration's FSC is phase_rand_fsc of a separate spherical solve of the same observations in
    ! the density window the base solve used (lagged), with the iteration's seed; at a bootstrap the window is the
    ! density envelope of the pair just solved on the sphere, and with ML it is the replay's window too
    subroutine test_iteration_fsc_corrected( ml )
        use simple_fileio,                 only: file2rarr
        use simple_parameters,             only: parameters
        use simple_image_msk,              only: image_msk
        use simple_fsc,                    only: phase_rand_fsc
        use simple_defs_fsc,               only: FSC_PHASE_SEED
        use simple_halfmap_diagnostics,    only: spherical_fsc_valid
        use simple_refine3D_fnames,        only: refine3D_fsc_fname
        use simple_sigma2_bootstrap,       only: ensure_sigma2_for_iteration
        use, intrinsic :: iso_fortran_env, only: int64
        logical, intent(in) :: ml
        integer,           parameter   :: BOX = 32, LAGGED_ITER = 3, BOOT_ITER = 4
        real,              parameter   :: SMPD = FLEX_PHANTOM_SMPD*FLEX_PHANTOM_BOX/BOX
        character(len=12), parameter   :: KEYS(*) = [character(len=12) :: 'automsk','objfun','state','box_crop', &
            &'maxits_rec','ml_reg','filt_mode']
        class(image),      allocatable :: even, odd, window
        class(image_msk),  allocatable :: envelope
        class(cmdline),    allocatable :: cl
        class(parameters), allocatable :: params
        real,              allocatable :: measured(:), c(:), t(:), n(:), u(:)
        character(len=12) :: args(size(KEYS))
        character(len=8)  :: recorded
        type(string)      :: curve
        integer           :: i, onset, status
        logical           :: warn, seeded
        write(*,'(A)') 'test_iteration_fsc_corrected '//trim(merge('ml   ','no ml',ml))
        allocate(even, odd, window, envelope, cl)
        args = [character(len=12) :: 'no','cc','1','32','2','no','none']
        if( ml )then
            args(2) = 'euclid'
            args(6) = 'yes'
        endif
        call make_project('envfsc_'//trim(merge('ml   ','no_ml',ml)), [(conformer(i), i=1,FLEX_PHANTOM_NPTCLS)])
        if( ml )then
            call cl%set('nthr',NTHR)
            call ensure_sigma2_for_iteration(cl,string('phantom.simple'),'ptcl3D',1,FLEX_PHANTOM_BOX, &
                &FLEX_PHANTOM_SMPD,'ITERATION FSC TEST',seeded)
            call cl%kill
        endif
        curve = refine3D_fsc_fname(1)
        ! the spherical pair of the observations, solved apart
        call run_rec3D(.false.,KEYS,args)
        call simple_copy_file(state_map_fname(1,'_even_unfil'), string('sphere_even.mrc'))
        call simple_copy_file(state_map_fname(1,'_odd_unfil'),  string('sphere_odd.mrc'))
        ! the iteration on the lagged density window, corrected in it
        call simple_copy_file(truth(1),string('lagged.mrc'))
        args(1) = 'density'
        call run_rec3D(.false.,[KEYS,'vol1        ','sphere_fsc  ','envfsc      ','which_iter  '], &
            &[args,'lagged.mrc  ','yes         ','yes         ','3           '])
        measured = file2rarr(curve)
        call read_pair(string('sphere_even.mrc'), string('sphere_odd.mrc'))
        call window%new([BOX,BOX,BOX],SMPD)
        call window%read(string('automask3D_state01.mrc'))
        call phase_rand_fsc(even,odd,window,1,FSC_PHASE_SEED+int(LAGGED_ITER,int64),BOX/2,c,t,n,u,onset,status,warn)
        call assert_true(size(measured) == size(c), 'envfsc: the iteration curve has every shell')
        if( size(measured) == size(c) ) call assert_true(maxval(abs(measured-c)) < 2.e-6, &
            &'envfsc: the iteration FSC is phase_rand_fsc of a separate spherical solve in the base solve''s window')
        call assert_true(spherical_fsc_valid(curve,1,BOX,SMPD,FLEX_PHANTOM_MSKDIAM,fsc_mask=recorded), &
            &'envfsc: the corrected curve is certified')
        call assert_true(trim(recorded) == 'density', 'envfsc: its record names the density mask')
        ! a bootstrap: no reference, the pair is solved on the sphere and corrected in its own density envelope
        call run_rec3D(.false.,[KEYS,'sphere_fsc  ','envfsc      ','which_iter  '], &
            &[args,'yes         ','yes         ','4           '])
        measured = file2rarr(curve)
        call read_pair(state_map_fname(1,'_even_unfil'), state_map_fname(1,'_odd_unfil'))
        allocate(params)
        call cl%set('prg','reconstruct3D')
        call cl%set('projfile','phantom.simple')
        call cl%set('mkdir','no')
        call cl%set('nstates',NSTATES)
        call cl%set('mskdiam',FLEX_PHANTOM_MSKDIAM)
        call cl%set('pgrp','c1')
        call cl%set('nthr',NTHR)
        do i = 1,size(KEYS)
            call cl%set_from_text(trim(KEYS(i)), trim(args(i)))
        enddo
        call cl%set('sphere_fsc','yes')
        call cl%set('envfsc','yes')
        call params%new(cl, silent=.true.)
        call window%copy(even)
        call window%add(odd)
        call window%mul(0.5)
        call envelope%automask3D(params, window, .false., lp_override=params%envmsklp, l_report=.false.)
        if( ml )then
            call window%read(string('automask3D_state01.mrc'))
            call assert_true(all(window%get_rmat() == envelope%get_rmat()), &
                &'bootstrap: the replay window is the density envelope of the pair solved on the sphere')
        endif
        call phase_rand_fsc(even,odd,envelope,1,FSC_PHASE_SEED+int(BOOT_ITER,int64),BOX/2,c,t,n,u,onset,status,warn)
        call assert_true(size(measured) == size(c), 'bootstrap: the iteration curve has every shell')
        if( size(measured) == size(c) ) call assert_true(maxval(abs(measured-c)) < 2.e-6, &
            &'bootstrap: the FSC is phase_rand_fsc of the spherical pair in its own density envelope')
        call envelope%kill_bimg
        call envelope%kill
        call even%kill
        call odd%kill
        call window%kill
        call cl%kill
        deallocate(even, odd, window, envelope, cl, params)
    contains
        subroutine read_pair( fe, fo )
            class(string), intent(in) :: fe, fo
            call even%new([BOX,BOX,BOX],SMPD)
            call odd%new([BOX,BOX,BOX],SMPD)
            call even%read(fe)
            call odd%read(fo)
        end subroutine read_pair
    end subroutine test_iteration_fsc_corrected

    ! A real cosine at each of the independent axial frequencies gives one exact
    ! correlation per shell. Flip the sign beyond shell 16 to plant the crossing.
    subroutine test_final_shell_geometry()
        use simple_halfmap_diagnostics, only: evaluate_halfmap_pair, halfmap_diagnostics_result
        class(image), allocatable :: even,odd
        complex,      allocatable :: spectrum(:,:,:)
        type(halfmap_diagnostics_result) :: diag
        integer                          :: box,k
        real                             :: smpd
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

    subroutine observe_initial_map( self, cline )
        use simple_refine3D_fnames, only: refine3D_nu_envmask_fname
        use simple_syslib,          only: file_exists
        class(initial_map_probe), intent(inout) :: self
        class(cmdline),           intent(inout) :: cline
        self%calls = self%calls + 1
        if( self%calls == 1 )then
            call assert_true(cline%get_carg('automsk') == 'nu', 'the filtered bootstrap requests the NU envelope')
            call assert_true(cline%get_carg('filt_mode') == 'nonuniform', 'the bootstrap inherits the last stage filter')
            call assert_true(cline%defined('amsklp') .and. cline%defined('nu_msk_sig'), 'bootstrap forwards evidence settings')
            if( cline%defined('amsklp') ) call assert_true(cline%get_rarg('amsklp') == 6.5, 'stage evidence smoothing survives')
            if( cline%defined('nu_msk_sig') ) call assert_true(cline%get_rarg('nu_msk_sig') == 2.75, 'stage threshold survives')
        else
            call assert_true(cline%get_carg('automsk') == 'density', 'the shipped map keeps density support')
            call assert_true(cline%get_carg('filt_mode') == 'none', 'the shipped map runs without NU filtering')
        endif
        call self%commander_rec3D%execute(cline)
        if( self%calls == 1 ) call assert_true(file_exists(refine3D_nu_envmask_fname(1)), 'the initial map produced its NU envelope')
    end subroutine observe_initial_map

    ! Native finals after a cropped stage: the sphere route publishes reproducible FSCs and each state's
    ! full-box halves equal an independent all-ones explicit-mask solve; an nu stage's final takes the density
    ! route and leaves none of the last iteration's NU products; the ML bootstrap solves its third pair on density.
    subroutine test_native_final_support()
        use simple_parameters,          only: parameters
        use simple_final_rec,           only: calc_final_rec
        use simple_final_halfmaps,      only: final_fsc_valid
        use simple_fileio,              only: file_exists
        use simple_halfmap_diagnostics, only: read_support_provenance
        class(parameters), allocatable :: params
        class(sp_project), allocatable :: project
        class(cmdline),    allocatable :: stage
        class(image),      allocatable :: ones
        type(initial_map_probe) :: probe
        type(commander_rec3D)   :: rec
        type(string)            :: half, stem, stale(4)
        character(len=2)        :: state_id
        character(len=16)       :: args(5), support_kind
        logical                 :: constrained, found
        integer                 :: i, state
        call make_project('native_final', [(conformer(i),i=1,FLEX_PHANTOM_NPTCLS)])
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
        call stage%set('automsk', 'no')
        call stage%set('filt_mode', 'none')
        call stage%set('ml_reg', 'no')
        call calc_final_rec(params, project, string('phantom.simple'), stage, rec, .true., CORR_LP, particle_final=.true.)
        call assert_false(final_fsc_valid(string('.'),1,params%box_crop,params%smpd_crop), &
            &'cropped geometry cannot validate a native final report')
        call assert_false(final_fsc_valid(string('.'),1,params%box,params%smpd_crop), &
            &'equal dimensions with the wrong pixel size cannot validate a native final report')
        call test_invalid_pending_report(params%box,params%smpd)
        ! the sphere route's working halves, before the all-ones oracle below overwrites them
        call simple_copy_file(state_map_fname(1,'_even_unfil'), string('sphere_even_unfil.mrc'))
        call simple_copy_file(state_map_fname(1,'_odd_unfil'), string('sphere_odd_unfil.mrc'))
        do state = 1, NSTATES
            call assert_true(final_set_is(state, .not. (final_record_field(string('.'),state,'mask') == 'none'), &
                &.false.), 'A8: a postprocess=no final leaves exactly decision 20''s set, no display')
            call assert_true(final_record_field(string('.'),state,'bfac_A2') == 'NA', &
                &'postprocess=no: the record''s bfac_A2 is NA')
        enddo
        allocate(ones)
        call ones%new([params%box,params%box,params%box],params%smpd)
        ones = 1.
        call ones%write(string('ones.mrc'))
        call ones%kill
        args = [character(len=16) :: '1','ones.mrc','cc','no','5']
        do state = 1, NSTATES
            write(state_id,'(I2.2)') state
            stem = 'rec_final_state'//state_id
            call assert_true(published_final_fsc_matches(string('.'),state,params%box,params%smpd), &
                &'three final FSCs agree with independent shell sums from the published native halves')
            args(1) = state_id
            call run_rec3D(.false., [character(len=12) :: 'state','mskfile','objfun','ml_reg','maxits_rec','automsk'], &
                &[args,'no              '])
            half = state_map_fname(state,'_even_unfil')
            call assert_true(files_identical(half,stem//'_even.mrc'),'full-box even equals CLI all-ones solve')
            half = state_map_fname(state,'_odd_unfil')
            call assert_true(files_identical(half,stem//'_odd.mrc'),'full-box odd equals CLI all-ones solve')
        enddo
        ! The ordinary automsk=no sphere and the full-box inverse differ outside the sphere.
        block
            real, allocatable :: voxels(:,:,:)
            call ones%new([params%box,params%box,params%box],params%smpd)
            do i=1,2
                half = string('sphere')//trim(merge('_even','_odd ',i==1))//'_unfil.mrc'
                call ones%read(half)
                voxels = ones%get_rmat()
                call assert_true(all(voxels(1:3,1:3,1:3) == 0.),'sphere excludes the corner')
                half = string('rec_final_state01')//trim(merge('_even','_odd ',i==1))//'.mrc'
                call ones%read(half)
                voxels = ones%get_rmat()
                call assert_true(maxval(abs(voxels(1:3,1:3,1:3))) > 1.e-9,'full-box solve retains exterior density')
            enddo
            call ones%kill
        end block
        ! An NU stage's final solves on the density route of the lag-one maps above, runs no NU filter, and
        ! removes the NU products a last iteration left beside the state's maps.
        do state = 1, NSTATES
            stale(1) = state_map_fname(state,'_nu_filt')
            stale(2) = state_map_fname(state,'_even_nu_filt')
            stale(3) = state_map_fname(state,'_odd_nu_filt')
            stale(4) = state_map_fname(state,'_nu_locres')
            do i = 1, size(stale)
                call simple_copy_file(string('ones.mrc'), stale(i))
            enddo
        enddo
        call stage%set('automsk','density')
        call stage%set('filt_mode','nonuniform')
        call calc_final_rec(params, project, string('phantom.simple'), stage, rec, .true., CORR_LP, particle_final=.true.)
        do state = 1, NSTATES
            write(state_id,'(I2.2)') state
            stale(1) = state_map_fname(state,'_nu_filt')
            stale(2) = state_map_fname(state,'_even_nu_filt')
            stale(3) = state_map_fname(state,'_odd_nu_filt')
            stale(4) = state_map_fname(state,'_nu_locres')
            do i = 1, size(stale)
                call assert_false(file_exists(stale(i)), 'NU-stage final leaves no NU product: '//stale(i)%to_char())
            enddo
            call read_support_provenance(state_map_fname(state,''), constrained, found, support_kind=support_kind)
            call assert_true(found .and. trim(support_kind) == 'density', 'NU-stage final solved on the lag-one density envelope')
            call assert_true(published_final_fsc_matches(string('.'),state,params%box,params%smpd), &
                &'NU-stage final publishes three reproducible FSCs')
            call assert_true(file_exists(string('automask3D_state')//state_id//'.mrc'), 'NU-stage final keeps the density envelope')
        enddo
        ! A density final with ML: the base and regularized pairs are solved on M, the published mask of the
        ! full-box pair: the base pair equals the CLI's cold solve on that mask as mskfile.
        call make_project('final_density_ml', [(conformer(i),i=1,FLEX_PHANTOM_NPTCLS)])
        params%box_crop = params%box
        call stage%set('automsk','density')
        call stage%set('filt_mode','none')
        call stage%set('ml_reg','yes')
        call stage%set('objfun','euclid')
        call calc_final_rec(params, project, string('phantom.simple'), stage, rec, .true., CORR_LP, particle_final=.true.)
        stem = 'rec_final_state01'
        call assert_true(published_final_fsc_matches(string('.'),1,params%box,params%smpd), &
            &'density final: the four curves agree with independent shell sums and the library')
        call read_support_provenance(state_map_fname(1,''), constrained, found, support_kind=support_kind)
        call assert_true(found .and. trim(support_kind) == 'density', 'density final: the working pair records M')
        call simple_copy_file(stem//'_mask.mrc',string('oracle_mask.mrc'))
        call simple_copy_file(state_map_fname(1,'_even_unfil'),string('final_even_unfil.mrc'))
        call simple_copy_file(state_map_fname(1,'_odd_unfil'),string('final_odd_unfil.mrc'))
        args = [character(len=16) :: '1','oracle_mask.mrc','euclid','yes','5']
        call run_rec3D(.false., [character(len=12) :: 'state','mskfile','objfun','ml_reg','maxits_rec','automsk'], &
            &[args,'no              '])
        call assert_true(files_identical(state_map_fname(1,'_even_unfil'),string('final_even_unfil.mrc')), &
            &'density final: the base even half equals the cold solve on the published mask')
        call assert_true(files_identical(state_map_fname(1,'_odd_unfil'),string('final_odd_unfil.mrc')), &
            &'density final: the base odd half equals the cold solve on the published mask')
        call test_final_decisions(params)
        call make_project('filtered_initial_map', [(conformer(i),i=1,FLEX_PHANTOM_NPTCLS)])
        params%box_crop = params%box / 2
        call stage%set('box_crop', params%box_crop)
        call stage%set('automsk','nu')
        call stage%set('filt_mode','nonuniform')
        call stage%set('amsklp',6.5)
        call stage%set('nu_msk_sig',2.75)
        call calc_final_rec(params, project, string('phantom.simple'), stage, probe, .false., CORR_LP, particle_final=.false.)
        call assert_int(2, probe%calls, 'the cropped ML stage builds an initial map before the shipped map')
        call stage%kill
        call project%kill
    end subroutine test_native_final_support

    ! automsk=nu particle finals after an NU iteration at half the native box, at one thread: the iteration's nu
    ! envelope resampled to the native grid is the FSC mask (origin nu_envelope, its digest and source recorded),
    ! the working solve keeps the density support (the density final's M on the same inputs), both regularized
    ! halves take the recorded curve, envfsc=yes on the stage changes nothing; on the sphere (automsk=no, ML) the
    ! halves take the recorded curve too; without a recorded envelope the FSC is measured in the density envelope
    subroutine test_nu_final()
        use simple_parameters,          only: parameters
        use simple_final_rec,           only: calc_final_rec
        use simple_final_halfmaps,      only: final_fsc_valid, final_voxel_digest, fsc_curve_digest
        use simple_fileio,              only: file2rarr
        use simple_file_digest,         only: file_digest
        use simple_refine3D_fnames,     only: refine3D_fsc_fname, refine3D_nu_envmask_fname
        use simple_sigma2_bootstrap,    only: ensure_sigma2_for_iteration
        use simple_defs_fsc,            only: FINAL_NU_ENVELOPE_FBODY
        use simple_halfmap_diagnostics, only: read_support_provenance
        use simple_syslib,              only: simple_getcwd
        use simple_string_utils,        only: int2str
        !$ use omp_lib,                 only: omp_set_num_threads
        character(len=12), parameter   :: KEYS(*) = [character(len=12) :: 'automsk','objfun','box_crop','ml_reg', &
            &'filt_mode','sphere_fsc','which_iter']
        integer,           parameter   :: STAGE_BOX = FLEX_PHANTOM_BOX / 2
        class(parameters), allocatable :: params
        class(sp_project), allocatable :: project
        class(cmdline),    allocatable :: stage
        class(image),      allocatable :: envelope
        real,              allocatable :: vals(:,:,:)
        type(commander_rec3D) :: rec
        type(string)          :: tag, origin, dir_a
        character(len=24)     :: expected(NSTATES), file_dig(NSTATES)
        character(len=16)     :: support_kind
        integer               :: i, s
        logical               :: constrained, found, l_same
        allocate(params, project, stage, envelope)
        params%pgrp        = 'c1'
        params%nstates     = NSTATES
        params%nthr        = 1
        params%mskdiam     = FLEX_PHANTOM_MSKDIAM
        params%box         = FLEX_PHANTOM_BOX
        params%smpd        = FLEX_PHANTOM_SMPD
        params%box_crop    = STAGE_BOX
        params%smpd_crop   = FLEX_PHANTOM_SMPD * real(FLEX_PHANTOM_BOX) / real(STAGE_BOX)
        params%postprocess = 'no'
        ! A: the nu final under envfsc=no
        call make_nu_iteration('nu_final_a')
        call simple_getcwd(dir_a)
        do s = 1, NSTATES
            tag = int2str_pad(s,2)
            call envelope%read_and_crop(refine3D_nu_envmask_fname(s), FLEX_PHANTOM_SMPD, FLEX_PHANTOM_BOX, &
                &FLEX_PHANTOM_SMPD)
            vals = envelope%get_rmat()
            vals = min(1., max(0., vals))
            call envelope%set_rmat(vals, .false.)
            write(expected(s),'(I0)') final_voxel_digest(envelope)
            write(file_dig(s),'(I0)') file_digest(refine3D_nu_envmask_fname(s))
        enddo
        call final_stage('nu', 'no')
        do s = 1, NSTATES
            tag = int2str_pad(s,2)
            call assert_true(final_fsc_valid(string('.'),s,params%box,params%smpd), 'nu final: the record validates')
            call assert_true(published_final_fsc_matches(string('.'),s,params%box,params%smpd), &
                &'nu final: the four curves agree with independent shell sums and the library')
            origin = final_record_field(string('.'),s,'mask_origin')
            call assert_true(origin == 'nu_envelope', 'nu final: the FSC mask is the nu envelope')
            origin = final_record_field(string('.'),s,'mask_digest')
            call assert_true(origin == trim(expected(s)), &
                &'nu final: the mask is the iteration''s nu envelope resampled to the native grid')
            origin = final_record_field(string('.'),s,'mask_source')
            call assert_true(index(origin%to_char(), 'file digest '//trim(file_dig(s))) > 0, &
                &'nu final: the record names the iteration envelope''s digest')
            call assert_false(files_identical(string('automask3D_state'//tag%to_char()//'.mrc'), &
                &string('rec_final_state'//tag%to_char()//'_mask.mrc')), 'nu final: the support is not the FSC mask')
            call read_support_provenance(state_map_fname(s,''), constrained, found, support_kind=support_kind)
            call assert_true(found .and. trim(support_kind) == 'density', 'nu final: the working pair is on density support')
            call assert_true(prior_is_recorded_curve(s), 'nu final: both regularized halves take the recorded curve')
            call assert_true(files_identical(string(FINAL_NU_ENVELOPE_FBODY//tag%to_char()//'.mrc'), &
                &refine3D_nu_envmask_fname(s)), 'nu final: the envelope kept beside the final is the iteration''s')
        enddo
        ! B: the same inputs, envfsc=yes on the stage: the same final
        call make_nu_iteration('nu_final_b')
        do s = 1, NSTATES
            call assert_true(files_identical(refine3D_nu_envmask_fname(s), dir_a//'/'//refine3D_nu_envmask_fname(s)), &
                &'envfsc: the second final starts from the same envelope')
        enddo
        call final_stage('nu', 'yes')
        do s = 1, NSTATES
            tag = int2str_pad(s,2)
            l_same = files_identical(refine3D_fsc_fname(s), dir_a//'/'//refine3D_fsc_fname(s))
            call assert_true(l_same, 'envfsc: the final curve is the same under both values')
            l_same = diag_value(s,'even','ml_prior_fsc_digest') == diag_value(s,'even','ml_prior_fsc_digest',dir_a) .and. &
                &diag_value(s,'odd','ml_prior_fsc_digest') == diag_value(s,'odd','ml_prior_fsc_digest',dir_a)
            call assert_true(l_same, 'envfsc: the ML prior is the same under both values')
            do i = 1, 3
                select case(i)
                    case(1)
                        origin = 'rec_final_state'//tag%to_char()//'_fsc.tsv'
                    case(2)
                        origin = state_map_fname(s,'_even')
                    case(3)
                        origin = state_map_fname(s,'_odd')
                end select
                call assert_true(files_identical(origin, dir_a//'/'//origin), &
                    &'envfsc: the same final record and regularized halves under both values: '//origin%to_char())
            enddo
        enddo
        ! C: the same inputs, a density final: its M is the nu final's support
        call make_nu_iteration('nu_final_c')
        call final_stage('density', 'no')
        do s = 1, NSTATES
            tag = int2str_pad(s,2)
            call assert_true(final_record_field(string('.'),s,'mask_origin') == 'density_envelope', &
                &'density final: the FSC mask is the density envelope')
            call assert_true(files_identical(string('rec_final_state'//tag%to_char()//'_mask.mrc'), &
                &dir_a//'/automask3D_state'//tag%to_char()//'.mrc'), &
                &'nu final: its support is the density final''s M on the same inputs')
            call assert_true(prior_is_recorded_curve(s), 'density final: both regularized halves take the recorded curve')
        enddo
        ! on the sphere: an ML final under automsk=no takes the recorded curve
        call final_stage('no', 'no')
        do s = 1, NSTATES
            call read_support_provenance(state_map_fname(s,''), constrained, found, support_kind=support_kind)
            call assert_true(found .and. .not. constrained, 'automsk=no final: the working pair is on the sphere')
            call assert_true(prior_is_recorded_curve(s), 'automsk=no final: both regularized halves take the recorded curve')
        enddo
        ! the last reference above was made without NU filtering: no recorded envelope, the density envelope
        call final_stage('nu', 'no')
        do s = 1, NSTATES
            call assert_true(final_fsc_valid(string('.'),s,params%box,params%smpd), 'nu final without envelope: valid')
            call assert_true(final_record_field(string('.'),s,'mask_origin') == 'density_envelope', &
                &'nu final without a recorded envelope: the FSC is measured in the density envelope')
        enddo
        !$ call omp_set_num_threads(NTHR)
        call envelope%kill
        call stage%kill
        call project%kill
        deallocate(params, project, stage, envelope)
    contains

        ! a fresh phantom project in dir and one ML iteration under automsk=nu with NU filtering at the stage box
        subroutine make_nu_iteration( dir )
            character(len=*), intent(in) :: dir
            class(cmdline), allocatable :: cl
            logical :: seeded
            call make_project(dir, [(conformer(i), i=1,FLEX_PHANTOM_NPTCLS)])
            allocate(cl)
            call cl%set('nthr', NTHR)
            call ensure_sigma2_for_iteration(cl, string('phantom.simple'), 'ptcl3D', 1, FLEX_PHANTOM_BOX, &
                &FLEX_PHANTOM_SMPD, 'NU FINAL TEST', seeded)
            call cl%kill
            deallocate(cl)
            call run_rec3D(.false., KEYS, [character(len=12) :: 'nu', 'euclid', int2str(STAGE_BOX), 'yes', &
                &'nonuniform', 'yes', '3'])
        end subroutine make_nu_iteration

        ! the particle final at one thread from this directory's last iteration, the stage's automsk and envfsc
        subroutine final_stage( automsk, envfsc )
            character(len=*), intent(in) :: automsk, envfsc
            call stage%kill
            call stage%set('automsk',   automsk)
            call stage%set('filt_mode', trim(merge('nonuniform', 'none      ', automsk /= 'no')))
            call stage%set('ml_reg',    'yes')
            call stage%set('objfun',    'euclid')
            call stage%set('box_crop',  STAGE_BOX)
            if( envfsc == 'yes' ) call stage%set('envfsc', 'yes')
            !$ call omp_set_num_threads(1)
            call calc_final_rec(params, project, string('phantom.simple'), stage, rec, .true., CORR_LP, particle_final=.true.)
        end subroutine final_stage

        ! both regularized halves of state s logged the digest of the curve written for the state
        logical function prior_is_recorded_curve( state ) result( ok )
            integer, intent(in) :: state
            real, allocatable :: curve(:)
            character(len=24) :: digest
            curve = file2rarr(refine3D_fsc_fname(state))
            write(digest,'(I0)') fsc_curve_digest(curve)
            ok = diag_value(state,'even','ml_prior_fsc_digest') == trim(digest) .and. &
                &diag_value(state,'odd','ml_prior_fsc_digest') == trim(digest)
        end function prior_is_recorded_curve

    end subroutine test_nu_final

    ! a key of a regularized half's diagnostics, in dir (default here)
    function diag_value( state, half, key, dir, solve_kind ) result( value )
        use simple_fileio, only: fopen, fclose
        integer,                    intent(in) :: state
        character(len=*),           intent(in) :: half, key
        class(string),    optional, intent(in) :: dir
        character(len=*), optional, intent(in) :: solve_kind
        character(len=16)  :: kind
        character(len=64)  :: value
        character(len=256) :: line
        type(string)       :: fname
        integer            :: u, io
        value = '<missing>'
        kind = 'ml'
        if( present(solve_kind) ) kind = solve_kind
        fname = 'reconstruct3D_rec_state'//int2str_pad(state,2)//'_'//half//'_'//trim(kind)//'_diagnostics.txt'
        if( present(dir) ) fname = dir//'/'//fname
        call fopen(u, file=fname, status='old', action='read', iostat=io)
        if( io /= 0 ) return
        do
            read(u,'(A)',iostat=io) line
            if( io /= 0 ) exit
            if( index(line, key//'=') == 1 ) value = adjustl(line(len(key)+2:))
        enddo
        call fclose(u)
    end function diag_value

    ! A7: standalone postprocess, given the project and the state alone, writes a postprocess=yes final's displays
    ! byte for byte into its execution directory under the requested state, with the fitted B and with the record's
    ! command-line B and sphere (a mskdiam= on the command line changes nothing); an altered record binds nothing
    subroutine test_final_replay()
        use simple_parameters,       only: parameters
        use simple_final_rec,        only: calc_final_rec
        use simple_final_halfmaps,   only: find_final_record, final_fsc_valid, read_final_record
        use simple_vol_pproc_policy, only: write_final_displays
        use simple_fileio,           only: file_exists, fopen, fclose, del_file
        use simple_defs,             only: COSMSKHALFWIDTH
        use simple_defs_solve3D,     only: FINAL_FSC_SUFFIX
        class(parameters), allocatable :: params
        class(sp_project), allocatable :: project
        class(cmdline),    allocatable :: stage
        class(image),      allocatable :: vol, even, odd
        real,              allocatable :: fsc(:)
        type(commander_rec3D) :: rec
        type(string)          :: report, copied, source, b_source
        character(len=512)    :: line
        real                  :: default_mskdiam, record_mskdiam, record_bfac, bfac, fit_from, fit_to
        integer               :: i, state, in, out, io
        logical               :: l_explicit
        default_mskdiam = (real(FLEX_PHANTOM_BOX) - COSMSKHALFWIDTH) * FLEX_PHANTOM_SMPD
        allocate(params, project, stage)
        params%pgrp        = 'c1'
        params%nstates     = NSTATES
        params%nthr        = NTHR
        params%box         = FLEX_PHANTOM_BOX
        params%smpd        = FLEX_PHANTOM_SMPD
        params%box_crop    = FLEX_PHANTOM_BOX
        params%smpd_crop   = FLEX_PHANTOM_SMPD
        params%postprocess = 'yes'
        call stage%set('automsk', 'density')
        call stage%set('filt_mode', 'none')
        call stage%set('ml_reg', 'no')
        ! the fixture's own final, at the mskdiam standalone postprocess derives, with RELION's B
        call make_project('final_replay', [(conformer(i),i=1,FLEX_PHANTOM_NPTCLS)])
        params%mskdiam = default_mskdiam
        call calc_final_rec(params, project, string('phantom.simple'), stage, rec, .true., CORR_LP, particle_final=.true.)
        do state = 1, NSTATES
            b_source = final_record_field(string('.'),state,'bfac_source')
            write(logfhandle,'(A,I0,2A)') 'FINAL_REPLAY state ', state, ' B source: ', b_source%to_char()
            call assert_true(final_set_is(state, .true., .true.), &
                &'A8: a postprocess=yes final with its mask leaves exactly the display set')
            call replay_state(state, 0., 'own final')
        enddo
        ! a second final, at another mskdiam and with an explicit B: the replay takes the record's sphere and B
        call make_project('final_replay_bfac', [(conformer(i),i=1,FLEX_PHANTOM_NPTCLS)])
        params%mskdiam = FLEX_PHANTOM_MSKDIAM
        call stage%set('bfac', -50.)
        call calc_final_rec(params, project, string('phantom.simple'), stage, rec, .true., CORR_LP, particle_final=.true.)
        do state = 1, NSTATES
            call assert_true(final_set_is(state, .true., .true.), &
                &'A8: an explicit-B final with its mask leaves exactly the display set')
        enddo
        call simple_copy_file(string('rec_final_state01.mrc'), string('rec_final_state01_raw_lp.mrc'))
        call assert_false(final_set_is(1, .true., .true.), 'A8: a planted retired name fails the set check')
        call del_file(string('rec_final_state01_raw_lp.mrc'))
        call replay_state(1, 0., 'final at another mskdiam')
        call replay_state(1, 0.6 * FLEX_PHANTOM_MSKDIAM, 'final at another mskdiam, mskdiam= given')
        call replay_in_exec_dir(1, 1)
        call replay_in_exec_dir(1, 2)
        ! the control: the same pair in the default sphere gives another display
        allocate(even, odd)
        call read_final_record(string('.'), 1, params%box, params%smpd, even, odd, fsc, record_mskdiam, l_explicit, &
            &record_bfac)
        call assert_true(abs(record_mskdiam - FLEX_PHANTOM_MSKDIAM) < 1.e-4, 'replay: the record carries the final''s mskdiam')
        call write_final_displays(string('control_state01'), even, odd, default_mskdiam, fsc, l_explicit, record_bfac, &
            &.false., bfac, source, fit_from, fit_to)
        call assert_false(files_identical(string('control_state01_pproc.mrc'), string('rec_final_state01_pproc.mrc')), &
            &'replay: the display depends on its sphere')
        call del_file(string('control_state01_pproc.mrc'))
        call even%kill
        call odd%kill
        ! refusals: an altered working map digest; state 1's record beside state 2's map
        allocate(vol)
        call vol%new([params%box,params%box,params%box], params%smpd)
        call vol%read(state_map_fname(1,''))
        call assert_int(1, find_final_record(string('.'), vol), 'replay: the record binds the working map')
        report = 'rec_final_state01'//FINAL_FSC_SUFFIX
        call simple_rename(report, report//'.saved')
        call fopen(in, file=report//'.saved', status='old', action='read')
        call fopen(out, file=report, status='replace', action='write')
        do
            read(in,'(A)',iostat=io) line
            if( io /= 0 ) exit
            if( index(line,'# working_map_digest=') == 1 ) line = '# working_map_digest=12345'
            write(out,'(A)') trim(line)
        enddo
        call fclose(in)
        call fclose(out)
        call assert_int(0, find_final_record(string('.'), vol), 'replay: an altered working map digest is refused')
        call simple_rename(report//'.saved', report)
        call vol%read(state_map_fname(2,''))
        call assert_int(2, find_final_record(string('.'), vol), 'replay: state 2''s record binds its map')
        copied = 'rec_final_state02'//FINAL_FSC_SUFFIX
        call simple_rename(copied, copied//'.saved')
        call simple_copy_file(report, copied)
        call assert_int(0, find_final_record(string('.'), vol), 'replay: a record copied beside another state''s map is refused')
        call assert_false(final_fsc_valid(string('.'),2,params%box,params%smpd), 'replay: the copied record does not validate')
        call del_file(copied)
        call simple_rename(copied//'.saved', copied)
        call assert_int(2, find_final_record(string('.'), vol), 'replay: the restored record binds again')
        call vol%kill
        call test_final_set_stale(params, project, stage, rec)
        call stage%kill
        call project%kill
    contains
        ! moves the final's displays aside, replays postprocess on the project's state, compares name for name
        subroutine replay_state( s, mskdiam, label )
            use simple_postprocess_strategy, only: run_postprocess
            integer,          intent(in) :: s
            real,             intent(in) :: mskdiam
            character(len=*), intent(in) :: label
            type(cmdline) :: cline
            type(string)  :: names(2)
            logical       :: had(2), same
            integer       :: j
            call final_display_names(s, names)
            do j = 1, size(names)
                had(j) = file_exists(names(j))
                if( had(j) ) call simple_rename(names(j), names(j)//'.final')
            enddo
            call assert_true(all(had), 'replay '//label//': the final wrote its display and the mirror')
            call cline%set('prg', 'postprocess')
            call cline%set('projfile', 'phantom.simple')
            call cline%set('state', s)
            if( mskdiam > 0. ) call cline%set('mskdiam', mskdiam)
            call cline%set('mkdir', 'no')
            call cline%set('nthr', NTHR)
            call run_postprocess(cline)
            call cline%kill
            same = .true.
            do j = 1, size(names)
                if( had(j) .neqv. file_exists(names(j)) )then
                    same = .false.
                    write(logfhandle,'(2A)') 'replay differs in existence: ', names(j)%to_char()
                else if( had(j) )then
                    if( .not. files_identical(names(j), names(j)//'.final') )then
                        same = .false.
                        write(logfhandle,'(2A)') 'replay differs: ', names(j)%to_char()
                    endif
                    call del_file(names(j)//'.final')
                endif
            enddo
            call assert_true(same, 'replay '//label//': postprocess rewrites the final''s displays byte for byte')
        end subroutine replay_state

        ! postprocess run in another directory on the final of state rec_s, as state req_s (another number: the
        ! volume override): the displays go to that execution directory under req_s, none beside the record
        subroutine replay_in_exec_dir( rec_s, req_s )
            use simple_postprocess_strategy, only: run_postprocess
            use simple_defs,                 only: CWD_GLOB
            use simple_syslib,               only: simple_getcwd
            use simple_string_utils,         only: int2str
            integer, intent(in) :: rec_s, req_s
            character(len=:), allocatable :: label
            type(cmdline) :: cline
            type(string)  :: names(2), delivered(2), final_dir, exec_dir
            logical       :: had(2), same, untouched
            integer       :: j
            label = 'replay elsewhere, state '//int2str(rec_s)//' as '//int2str(req_s)
            call final_display_names(req_s, names)
            call final_display_names(rec_s, delivered)
            call simple_getcwd(final_dir)
            do j = 1, size(names)
                delivered(j) = final_dir//'/'//delivered(j)
                had(j)       = file_exists(delivered(j))
                if( had(j) ) call simple_rename(delivered(j), delivered(j)//'.final')
            enddo
            call assert_true(all(had), label//': the final wrote its display and the mirror')
            exec_dir = final_dir//'/replay_as_state'//int2str_pad(req_s,2)
            call simple_mkdir(exec_dir)
            call simple_chdir(exec_dir)
            call cline%set('prg', 'postprocess')
            call cline%set('projfile', final_dir//'/phantom.simple')
            call cline%set('state', req_s)
            if( req_s /= rec_s ) call cline%set('vol'//int2str(req_s), final_dir//'/rec_final_state'//int2str_pad(rec_s,2)//'.mrc')
            call cline%set('mkdir', 'no')
            call cline%set('nthr', NTHR)
            call run_postprocess(cline)
            call cline%kill
            same      = .true.
            untouched = .true.
            do j = 1, size(names)
                if( file_exists(delivered(j)) ) untouched = .false.
                if( .not. had(j) ) cycle
                if( file_exists(names(j)) )then
                    if( .not. files_identical(names(j), delivered(j)//'.final') ) same = .false.
                else
                    same = .false.
                endif
            enddo
            call assert_true(same, label//': the displays are in the execution directory under the requested state')
            call assert_true(untouched, label//': nothing is written beside the record')
            call simple_chdir(final_dir)
            CWD_GLOB = final_dir%to_char()
            do j = 1, size(names)
                if( had(j) ) call simple_rename(delivered(j)//'.final', delivered(j))
            enddo
        end subroutine replay_in_exec_dir
    end subroutine test_final_replay

    ! the display names of a final: the display and its mirror
    subroutine final_display_names( s, names )
        use simple_defs_fname, only: PPROC_SUFFIX, MIRR_SUFFIX
        integer,      intent(in)  :: s
        type(string), intent(out) :: names(2)
        type(string) :: stem
        stem = 'rec_final_state'//int2str_pad(s,2)
        names(1) = stem//PPROC_SUFFIX//'.mrc'
        names(2) = stem//PPROC_SUFFIX//MIRR_SUFFIX//'.mrc'
    end subroutine final_display_names

    ! A8, stale names, on the explicit-B final above: postprocess=no after postprocess=yes leaves the set without
    ! displays and NA B fields, postprocess=yes again the full set; the state restaged with an envelope at most 0.4
    ! (no usable mask) and its display leaves the no-mask set and record
    subroutine test_final_set_stale( params, project, stage, rec )
        use simple_parameters,       only: parameters
        use simple_final_rec,        only: calc_final_rec
        use simple_final_halfmaps,   only: final_measurement, final_fsc_valid, remove_stale_final_names, &
            &publish_final_fsc, read_final_record
        use simple_vol_pproc_policy, only: write_final_displays
        class(parameters),     intent(inout) :: params
        class(sp_project),     intent(inout) :: project
        class(cmdline),        intent(inout) :: stage
        type(commander_rec3D), intent(inout) :: rec
        class(image), allocatable :: even, odd, mask, working, e, o
        real,         allocatable :: fsc(:), envelope(:,:,:)
        type(final_measurement) :: meas
        type(string)            :: source
        real                    :: mskdiam, record_bfac, bfac, fit_from, fit_to
        integer                 :: state
        logical                 :: l_explicit
        params%postprocess = 'no'
        call calc_final_rec(params, project, string('phantom.simple'), stage, rec, .true., CORR_LP, particle_final=.true.)
        do state = 1, NSTATES
            call assert_true(final_set_is(state, .true., .false.), &
                &'A8: postprocess=no after postprocess=yes leaves the set without displays')
            call assert_true(final_record_field(string('.'),state,'bfac_A2') == 'NA', &
                &'A8: postprocess=no after postprocess=yes writes bfac_A2=NA')
        enddo
        params%postprocess = 'yes'
        call calc_final_rec(params, project, string('phantom.simple'), stage, rec, .true., CORR_LP, particle_final=.true.)
        do state = 1, NSTATES
            call assert_true(final_set_is(state, .true., .true.), 'A8: postprocess=yes again leaves the full set')
        enddo
        ! state 1 restaged as the master stages it, its envelope without a voxel above 0.5
        allocate(even, odd, mask, working, e, o)
        call read_final_record(string('.'), 1, params%box, params%smpd, even, odd, fsc, mskdiam, l_explicit, record_bfac)
        call mask%new([params%box,params%box,params%box], params%smpd)
        call mask%read(string('rec_final_state01_mask.mrc'))
        envelope = 0.4 * mask%get_rmat()
        call mask%set_rmat(envelope, .false.)
        call meas%measure(params, 1, even, odd, mask, 'density_envelope')
        call assert_false(meas%has_support(), 'A8: the restaged envelope is no usable mask')
        call meas%display_inputs(e, o, mskdiam)
        call write_final_displays(string('rec_final_state01'), e, o, mskdiam, meas%get_corrected(), &
            &.true., record_bfac, .true., bfac, source, fit_from, fit_to)
        call meas%set_display(bfac, source, fit_from, fit_to)
        call working%new([params%box,params%box,params%box], params%smpd)
        call working%read(state_map_fname(1,''))
        call meas%stage(state_map_fname(1,''), working)
        call remove_stale_final_names(1, .true.)
        call publish_final_fsc(1, params%box, params%smpd)
        call assert_true(final_fsc_valid(string('.'),1,params%box,params%smpd), 'A8: the no-mask record validates')
        call assert_true(final_record_field(string('.'),1,'mask') == 'none' .and. &
            &final_record_field(string('.'),1,'correction') == 'none_no_mask', 'A8: the no-mask record says so')
        call assert_true(final_set_is(1, .false., .true.), &
            &'A8: restaged without a usable mask, the no-mask set and nothing of the first staging')
        call meas%kill
        call even%kill
        call odd%kill
        call mask%kill
        call working%kill
        call e%kill
        call o%kill
    end subroutine test_final_set_stale

    ! A8: the rec_final_stateSS* names in the working directory are exactly the set for a final with
    ! (l_mask) a usable mask and (l_pp) postprocess=yes, mirror on (the display needs no mask); and no retired
    ! name exists
    logical function final_set_is( s, l_mask, l_pp ) result( ok )
        use simple_syslib,       only: simple_list_files
        use simple_fileio,       only: file_exists, basename
        use simple_defs_solve3D, only: FINAL_RESOLUTION_FBODY
        integer, intent(in) :: s
        logical, intent(in) :: l_mask, l_pp
        type(string), allocatable :: found(:)
        character(len=24) :: expected(7)
        character(len=32) :: retired(5)
        type(string)      :: stem, name, tag
        integer           :: n, i, k
        logical           :: hit
        tag  = int2str_pad(s,2)
        stem = 'rec_final_state'//tag%to_char()
        n = 0
        call add('.mrc')
        call add('_even.mrc')
        call add('_odd.mrc')
        call add('_fsc.tsv')
        if( l_mask ) call add('_mask.mrc')
        if( l_pp )then
            call add('_pproc.mrc')
            call add('_pproc_mirr.mrc')
        endif
        ok = .true.
        call simple_list_files(stem%to_char()//'*', found)
        do i = 1, size(found)
            name = basename(found(i))
            hit  = .false.
            do k = 1, n
                if( name == stem//trim(expected(k)) ) hit = .true.
            enddo
            if( .not. hit )then
                ok = .false.
                write(logfhandle,'(2A)') 'A8: not in the set: ', name%to_char()
            endif
        enddo
        do k = 1, n
            if( .not. file_exists(stem//trim(expected(k))) )then
                ok = .false.
                write(logfhandle,'(3A)') 'A8: missing from the set: ', stem%to_char(), trim(expected(k))
            endif
        enddo
        retired(1) = FINAL_RESOLUTION_FBODY//'_STATE'//tag%to_char()
        retired(2) = 'recvol_state'//tag%to_char()//'_nu_filt.mrc'
        retired(3) = 'recvol_state'//tag%to_char()//'_even_nu_filt.mrc'
        retired(4) = 'recvol_state'//tag%to_char()//'_odd_nu_filt.mrc'
        retired(5) = 'recvol_state'//tag%to_char()//'_nu_locres.mrc'
        do k = 1, size(retired)
            if( file_exists(string(trim(retired(k)))) )then
                ok = .false.
                write(logfhandle,'(2A)') 'A8: a retired name exists: ', trim(retired(k))
            endif
        enddo
    contains
        subroutine add( suffix )
            character(len=*), intent(in) :: suffix
            n = n + 1
            expected(n) = suffix
        end subroutine add
    end function final_set_is

    ! On the full-box pair and mask of the density final above: the window check accepts M as the support and
    ! refuses a planted window (the master stops when a regularized pair is on it) and the sphere; an envelope
    ! without a voxel above 0.5 (forced here: no fixture's automatic envelope comes out empty) gives none_no_mask,
    ! the sphere for the working solve and the no-mask record
    subroutine test_final_decisions( params )
        use simple_parameters,     only: parameters
        use simple_final_halfmaps, only: final_measurement, final_window_on_mask
        use simple_fileio,         only: fopen, fclose, del_file
        class(parameters), intent(in) :: params
        class(image), allocatable :: even, odd, mask
        real,         allocatable :: window(:,:,:), nowindow(:,:,:)
        type(final_measurement) :: meas
        character(len=512)      :: line
        integer                 :: box, u, io
        logical                 :: l_none, l_record_none, l_na
        box = params%box
        allocate(even, odd, mask)
        call even%new([box,box,box], params%smpd)
        call odd%new([box,box,box], params%smpd)
        call mask%new([box,box,box], params%smpd)
        call even%read(string('rec_final_state01_even.mrc'))
        call odd%read(string('rec_final_state01_odd.mrc'))
        call mask%read(string('rec_final_state01_mask.mrc'))
        call meas%measure(params, 1, even, odd, mask, 'density_envelope')
        call assert_true(meas%has_support(), 'decisions: the published mask is usable')
        window = mask%get_rmat()
        call assert_true(meas%window_is_support(window), 'decisions: a window equal to M is the support')
        window(box/2,box/2,box/2) = 0.5 * window(box/2,box/2,box/2)
        call assert_false(meas%window_is_support(window), 'decisions: a planted window that differs from M is refused')
        call assert_false(meas%window_is_support(nowindow), 'decisions: the sphere (no window) is not M')
        ! the no-mask fallback, forced by an envelope at most 0.4
        window = 0.4 * mask%get_rmat()
        call mask%set_rmat(window, .false.)
        call meas%measure(params, 1, even, odd, mask, 'density_envelope')
        call assert_false(meas%has_support(), 'no-mask fallback: an envelope without a voxel above 0.5 is no mask')
        call assert_false(final_window_on_mask('density', 'none', meas%has_support()), &
            &'no-mask fallback: the working solve takes the sphere')
        call assert_true(maxval(abs(meas%get_corrected())) > 0., 'no-mask fallback: the unmasked curve is kept')
        call meas%stage(string('recvol_state01.mrc'), even)
        l_none = .false.
        l_record_none = .false.
        l_na = .true.
        call fopen(u, file=string('rec_final_state01_fsc.tsv.pending'), status='old', action='read')
        do
            read(u,'(A)',iostat=io) line
            if( io /= 0 ) exit
            if( trim(line) == '# correction=none_no_mask' ) l_none = .true.
            if( trim(line) == '# mask=none' ) l_record_none = .true.
            if( line(1:1) /= '#' .and. index(line,'frequency_A^-1') /= 1 ) &
                &l_na = l_na .and. index(line, achar(9)//'NA'//achar(9)//'NA'//achar(9)) > 0
        enddo
        call fclose(u)
        call assert_true(l_none .and. l_record_none, 'no-mask fallback: the record says none_no_mask and mask=none')
        call assert_true(l_na, 'no-mask fallback: the masked and randomized columns are NA on every row')
        call del_file(string('rec_final_state01_fsc.tsv.pending'))
        call meas%kill
        call even%kill
        call odd%kill
        call mask%kill
    end subroutine test_final_decisions

    ! Exercise the record's validation against a real native set, without changing the published TSV:
    ! each planted fault, a changed mask file among them, fails it
    subroutine test_invalid_pending_report(box,smpd)
        use simple_final_halfmaps, only: final_fsc_valid
        use simple_fileio,         only: fopen, fclose, del_file
        use simple_defs_solve3D,   only: FINAL_FSC_SUFFIX
        integer, intent(in) :: box
        real,    intent(in) :: smpd
        class(image),      allocatable :: vol
        character(len=28), parameter   :: faults(4) = [character(len=28) :: 'invalid mask digest', &
            &'truncated shell table', 'missing FSC in a shell row', 'swapped masked, unmasked']
        real,              allocatable :: voxels(:,:,:)
        type(string)       :: report, mask
        character(len=512) :: line, swapped
        integer            :: original, pending, status, trial, t(5)
        report = 'rec_final_state01'//FINAL_FSC_SUFFIX
        call assert_true(final_fsc_valid(string('.'),1,box,smpd), 'the published record validates')
        do trial = 1,4
            call fopen(original,file=report,status='old',action='read')
            call fopen(pending,file=report//'.pending',status='replace',action='write')
            do
                read(original,'(A)',iostat=status) line
                if( status /= 0 ) exit
                if( trial == 1 .and. index(line,'# mask_digest=') == 1 ) line = '# mask_digest=12345'
                if( line(1:1) /= '#' .and. index(line,'frequency_A^-1') /= 1 )then
                    if( trial == 3 ) line = line(:index(line,achar(9),back=.true.))//'/'
                    if( trial == 4 )then
                        call tab_positions(line, t)
                        swapped = line(:t(2))//line(t(3)+1:t(4)-1)//achar(9)//line(t(2)+1:t(3)-1)//line(t(4):)
                        line = swapped
                    endif
                endif
                write(pending,'(A)') trim(line)
                if( trial == 2 .and. index(line,'frequency_A^-1') == 1 ) exit ! truncated at the header
            enddo
            call fclose(original)
            call fclose(pending)
            call assert_false(final_fsc_valid(string('.'),1,box,smpd,pending=.true.), &
                &trim(faults(trial))//' prevents publication')
        enddo
        call del_file(report//'.pending')
        ! a mask file changed after the record was written
        mask = 'rec_final_state01_mask.mrc'
        call simple_copy_file(mask, mask//'.saved')
        allocate(vol)
        call vol%new([box,box,box],smpd)
        call vol%read(mask)
        voxels = vol%get_rmat()
        voxels(box/2,box/2,box/2) = 0.5 * voxels(box/2,box/2,box/2)
        call vol%set_rmat(voxels,.false.)
        call vol%write(mask, del_if_exists=.true.)
        call assert_false(final_fsc_valid(string('.'),1,box,smpd), 'a changed mask fails the record')
        call vol%kill
        call simple_rename(mask//'.saved', mask)
        call assert_true(final_fsc_valid(string('.'),1,box,smpd), 'the restored mask validates again')
    contains
        subroutine tab_positions(text, pos)
            character(len=*), intent(in)  :: text
            integer,          intent(out) :: pos(5)
            integer :: i, n
            n = 0
            do i = 1,len_trim(text)
                if( text(i:i) == achar(9) )then
                    n = n + 1
                    pos(n) = i
                    if( n == 5 ) return
                endif
            enddo
        end subroutine tab_positions
    end subroutine test_invalid_pending_report

    ! 0/1 weights equal to the hard labels give the hard run's state maps and half maps byte for byte, also
    ! when every third particle carries w_other for the other state: a weight outside the particle's 95% of
    ! energy is as absent
    subroutine test_labels_equal_hard( dir, w_other )
        use simple_fileio,            only: file_exists
        use simple_sigma2_state_file, only: SIGMA2_STATE_FNAME
        character(len=*), intent(in) :: dir
        real,             intent(in) :: w_other
        character(len=5), parameter :: SUFFIXES(3) = [character(len=5) :: '', '_even', '_odd']
        real         :: weights(FLEX_PHANTOM_NPTCLS,NSTATES)
        integer      :: truth_labels(FLEX_PHANTOM_NPTCLS), i, s, k
        type(string) :: fname, fname_hard
        logical      :: l_equal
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

    ! A state that lost every particle while the other has them: the
    ! run completes, the empty state's previous maps stay byte for byte, the other state is rewritten
    subroutine test_empty_state_carried()
        character(len=5),  parameter   :: SUFFIXES(3) = [character(len=5) :: '', '_even', '_odd']
        class(sp_project), allocatable :: project
        type(string) :: fname, fname_prev
        integer      :: truth_labels(FLEX_PHANTOM_NPTCLS), i, k, status
        logical      :: l_kept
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

    ! per state: the weighted map against its expected mixture, the hard map against its truth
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

    ! the expected map of a state: the truth maps mixed by the state's mass from each conformer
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

    ! trailing chains under fractional weights: the seed represents the applied mass, and a chain of another
    ! weight set generation is re-seeded (generation 1) while one of the same generation is blended (generation 2)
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

    ! every row updated once, half of them in the current sample; then the weights republished, so the
    ! set's generation (its identity) changes
    subroutine fractional_update_then_new_generation( weights, labels )
        real,    intent(in) :: weights(FLEX_PHANTOM_NPTCLS,NSTATES)
        integer, intent(in) :: labels(FLEX_PHANTOM_NPTCLS)
        class(sp_project), allocatable :: project
        integer :: i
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
