!@descr: kernel PCG reconstruct3D routes: shared-memory solve, distributed worker accumulation and master reduction and solve
module simple_rec3D_exec
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use simple_core_module_api
use simple_string_utils,         only: log_item, fmt_dec, fmt_sci
use simple_builder,              only: builder
use simple_cmdline,              only: cmdline
use simple_parameters,           only: parameters
use simple_timer,                only: clock_count, clock_seconds_since
use simple_rec_device,           only: rec_device
use simple_reconstructor,        only: reconstructor, pcg_solver_outcome, REC_OP_KERNEL, REC_LAMBDA, &
    &rec_raw_accum_compatible, measure_closed_form_agreement, handle_cold_restart_outcome, report_rec_solve, &
    &report_closed_form_agreement, write_closed_form_diagnostics, validate_solved_map, read_rec_raw_accum_header
use simple_matcher_ptcl_io,      only: prepimgbatch, ptcl_read_session, killimgbatch, &
    &ptcl_read_counts, ptcl_read_counts_now, ptcl_read_counts_since, rec_state_half, rec_obs_arrays, &
    &read_rec_obs_batch, write_ptcl_read_bench_context, write_mem_bench_context
use simple_matcher_gpu_ptcls,    only: gpu_ptcl_flow
use simple_gpu_device,           only: release_gpu_cache
use simple_matcher_3Drec,        only: count_inserted_poses
use simple_image,                only: image
use simple_imgarr_utils,         only: alloc_imgarr, dealloc_imgarr
use simple_refine3D_provenance,  only: begin_reference_set, preserve_reference_fsc, publish_reference_set, &
    &publish_reuse_provenance, provenance_stamp, stamp_reuse_provenance
use simple_halfmap_diagnostics,  only: halfmap_diagnostics_result, evaluate_halfmap_pair, write_halfmap_diagnostics, &
    &write_support_provenance, certify_spherical_fsc, correct_iteration_fsc
use simple_image_msk,            only: image_msk
use simple_nu_state_filter,      only: nonuniform_filter_state, nu_aux_member, nu_state_filter_timings
use simple_refine3D_fnames,      only: refine3D_iter_vol_fname, refine3D_state_halfvol_fname, refine3D_state_vol_fname, &
    &refine3D_state_vol_fbody, &
    &refine3D_fsc_fname, refine3D_resolution_txt_fbody, refine3D_rec_raw_accum_fname, &
    &refine3D_rec_trail_accum_fname, refine3D_rec_trail_manifest_fname
use simple_trail_chain_manifest, only: trail_chain_manifest, TRAIL_MANIFEST_OK
use simple_rec_trail_store,      only: rec_trail_store
use simple_oris,                 only: population_blend_weights
use simple_state_weight_set,     only: state_weight_set, STATE_WEIGHT_FLOOR
use simple_rec_atomic_prior,     only: rec_atomic_prior, rec_atomic_prior_stats
use simple_atoms,                only: atoms
use simple_eul_prob_tab_utils,   only: prob_insert_poses
!$ use omp_lib,                  only: omp_get_max_threads, omp_get_max_active_levels, &
!$     &omp_set_max_active_levels, omp_set_num_threads, omp_get_thread_limit
implicit none

public :: rec3D_worker_exec, rec3D_master_exec
public :: rec3D_master_nthr, validate_rec_common, rec_obs_batch_bytes
public :: build_rec_state_support, set_rec_solve_support, calculate_rec_state_diagnostics, accumulate_rec_state_half
public :: rec_extra_entries, accumulate_rec_extras
public :: rec_assemble_bench, write_rec_assemble_bench
public :: remove_rec_raw_files, filter_rec_nonuniform_maps
private
#include "simple_local_flags.inc"

integer, parameter :: REC_MASTER_NTHR_CAP = 32 ! master-phase thread-boost ceiling
logical, parameter :: DEBUG               = .false.
! atomicity prior: fitted B/occupancy/posterior intensity with a species table; otherwise free amplitudes
integer, parameter :: ATM_AMP_MAXITS      = 30
real,    parameter :: ATM_AMP_RTOL        = 1.0e-3

! wall-clock phases of one distributed PCG master assembly (BENCH/REC_ASSEMBLE_BENCH.txt); index
! 1 of the pairs is the base solve kind, 2 the regularized (ml); the caller times the handoff and total
type :: rec_assemble_bench
    real(dp)                      :: rt_init            = 0._dp, rt_support = 0._dp, rt_op_setup = 0._dp, rt_chain = 0._dp
    real(dp)                      :: rt_read            = 0._dp, rt_sum = 0._dp, rt_finalize(2) = 0._dp, rt_solve(2) = 0._dp
    real(dp)                      :: rt_prior_resolve   = 0._dp, rt_finish = 0._dp
    real(dp)                      :: rt_fsc             = 0._dp, rt_map_output = 0._dp, rt_nu_filter = 0._dp
    real(dp)                      :: rt_fsc_correct     = 0._dp ! the iteration's mask-corrected FSC: mask, draw, curves
    real(dp)                      :: rt_proj_write      = 0._dp, rt_cleanup = 0._dp, rt_nu_handoff = 0._dp, rt_tot = 0._dp
    real(dp)                      :: rt_chain_check     = 0._dp ! stale-chain check, chain lookup and blend weights
    real(dp)                      :: rt_display_clear   = 0._dp, rt_display = 0._dp, rt_support_write = 0._dp
    real(dp)                      :: rt_pair_avg        = 0._dp ! the half-map averages of the shipped and sphere maps
    real(dp)                      :: rt_refset          = 0._dp, rt_out_diag = 0._dp, rt_state_close = 0._dp
    real(dp)                      :: rt_final_measure   = 0._dp ! a final's mask, measurement and record staging
    real(dp)                      :: rt_final_snapshot  = 0._dp ! a final's full-box raw snapshot write
    real(dp)                      :: rt_half_solve(2,2) = 0._dp ! (even/odd, kind): each half's own solve time
    type(nu_state_filter_timings) :: nu
    integer(int64)                :: allocator_peak_bytes     = -1_int64
    integer(int64)                :: allocator_cache_bytes    = -1_int64
    integer(int64)                :: final_pair_scratch_bytes = 0_int64
    integer                       :: final_replay_pairs       = 0
    integer(int64)                :: raw_bytes                = 0_int64
    integer                       :: nraw = 0, niters(2,2) = 0, nstates_solved = 0, nthr_master = 0, nthr_half = 0
end type rec_assemble_bench

! one reconstruction pass of a part (BENCH/REC3D_BENCH_PART*.txt)
type :: rec_worker_bench
    integer                :: nptcls = 0, nimgs = 0, largest_batch = 0
    integer(int64)         :: nposes = 0
    type(ptcl_read_counts) :: reads
    real(timer_int_kind)   :: rt_init = 0., rt_prep = 0., rt_setup = 0., rt_accum = 0., rt_write = 0., rt_tot = 0.
  contains
    procedure :: write => write_rec3D_bench
end type rec_worker_bench

type :: distributed_half_job
    type(reconstructor),      allocatable :: recop
    type(pcg_solver_outcome), allocatable :: result
    real,                     allocatable :: x(:,:,:), x_cf(:,:,:), rel_res_hist(:)
    ! the base operator kept for the regularized pair, with its raw density and the count and mass it represents
    real,                     allocatable :: d_raw(:,:,:)
    integer                               :: nptcls_raw = 0
    real(dp)                              :: mass_raw   = 0.0_dp
    logical                               :: l_keep_op  = .false.
    integer                               :: state              = 0, eo = 0, nptcls = 0, niters = 0
    real(dp)                              :: mass            = 0.0_dp     ! applied weight mass of the reduction (nptcls under hard labels)
    integer                               :: nfrozen         = 0          ! solve3D_addon: contributors of the frozen term added
    real(dp)                              :: mass_frozen     = 0.0_dp     ! solve3D_addon: applied mass of the frozen term added
    integer                               :: band_shell      = 0          ! the pair's FSC=0.143 shell (regularized solve; agreement diagnostic)
    integer                               :: prior_npositive = 0
    character(len=8)                      :: half               = '', solve_kind = ''
    real(dp)                              :: time_reduce        = 0.0_dp, time_finalize = 0.0_dp, time_solve = 0.0_dp
    real(dp)                              :: time_sum  = 0.0_dp           ! the reduction's slice summation; the rest is read I/O
    integer(int64)                        :: raw_bytes = 0_int64          ! bench: the raw bytes the reduction read
    integer                               :: nraw      = 0                ! bench: the raw files the reduction read
    real                                  :: prior_positive_min = 0.0, prior_positive_max = 0.0
    real                                  :: prior_to_khat_l1   = 0.0, prior_to_khat_rms = 0.0
    integer(int64)                        :: prior_digest       = 0_int64 ! the digest of the curve the ML prior took
    logical                               :: l_ml_solve         = .false., ready = .false., l_concurrent = .false.
    logical                               :: used_device = .false.
    logical                               :: l_nonzero   = .false.        ! nonzero initial guess: eligible for the cold restart
    logical                               :: l_atm_solve = .false.        ! the atomicity-prior re-solve: maxits_atm/rtol_atm budget
end type distributed_half_job

! Each task borrows one prepared job until the master joins both halves.
type :: half_task
    type(distributed_half_job), pointer     :: job
    type(parameters),           pointer     :: params
    type(rec_atomic_prior),     pointer     :: fit_prior => null()
    real(dp),                   allocatable :: amplitudes(:)
    integer                                 :: fit_niters, nthr
    real                                    :: fit_resid
    logical                                 :: refinement
end type half_task

contains

    ! Solve contract: the base solve starts from zero every iteration
    ! (reconstructor%solve_with_cold_restart); the regularized half is the
    ! closed-form shrink of the base solution followed by maxits_ml coupled
    ! iterations from it (reconstructor%solve_regularized).

    ! Report diagnostics of the pair on the support used for its solve.
    subroutine calculate_rec_state_diagnostics( state_here, context, even, odd, diagnostics, support_kind )
        integer,                          intent(in)  :: state_here
        character(len=*),                 intent(in)  :: context, support_kind
        class(image),                     intent(in)  :: even, odd
        type(halfmap_diagnostics_result), intent(out) :: diagnostics
        call evaluate_halfmap_pair(state_here, even, odd, diagnostics, support_kind)
        write(logfhandle,'(A)') log_item('PCG '//trim(context), 'state '//int2str(state_here)//', resolution '//&
            &fmt_dec(diagnostics%res_fsc05, 2)//' A at FSC=0.5, '//fmt_dec(diagnostics%res_fsc0143, 2)//' A at FSC=0.143')
    end subroutine calculate_rec_state_diagnostics

    ! The resolution document's name: an explicit outfile, else the state name tagged with which_iter.
    function resolve_rec_fsc_txt_fname( params, cline, state ) result( fname )
        class(parameters), intent(in) :: params
        class(cmdline),    intent(in) :: cline
        integer,           intent(in) :: state
        type(string) :: fname, ext
        if( cline%defined('outfile') )then
            fname = params%outfile
            ext   = fname2ext(fname)
            select case(ext%to_char())
                case('txt','simple')
                    fname = get_fbody(fname, ext)
            end select
            fname = fname//'_STATE'//int2str_pad(state,2)
            call ext%kill
        else if( cline%defined('which_iter') )then
            fname = refine3D_resolution_txt_fbody(state, params%which_iter)
        else
            fname = refine3D_resolution_txt_fbody(state)
        endif
    end function resolve_rec_fsc_txt_fname

    ! Install the support selected for the state on a half-map operator.
    subroutine set_rec_solve_support( recop, params, state_support, l_state_support )
        class(reconstructor), intent(inout) :: recop
        class(parameters),    intent(in)    :: params
        class(image),         intent(in)    :: state_support
        logical,              intent(in)    :: l_state_support
        if( l_state_support )then
            call recop%set_window_volume(state_support)
        else
            call recop%set_window_sphere(params%msk_crop)
        endif
    end subroutine set_rec_solve_support

    ! Active automasking uses the lagged density envelope and bootstraps on the sphere.
    ! With automsk=no, mskfile replaces the sphere for focused reconstruction.
    subroutine build_rec_state_support( params, state_here, support, l_have, support_kind )
        class(parameters), intent(in)    :: params
        integer,           intent(in)    :: state_here
        type(image_msk),   intent(inout) :: support
        logical,           intent(out)   :: l_have
        character(len=*),  intent(out)   :: support_kind
        type(image)  :: vol_prev
        type(string) :: source
        l_have = .false.
        support_kind = 'sphere'
        call support%kill_bimg
        if( .not. rec_density_support_enabled(params) )then
            if( .not. params%mskfile%is_blank() )then
                call support%read_and_crop(params%mskfile, params%smpd, params%box_crop, params%smpd_crop)
                write(logfhandle,'(A)') log_item('PCG SUPPORT', 'state '//int2str(state_here)//&
                    &', explicit mskfile '//params%mskfile%to_char()//' constrains base and replay')
                l_have = .true.
                support_kind = 'explicit'
                return
            endif
            write(logfhandle,'(A)') log_item('PCG SUPPORT', 'state '//int2str(state_here)//&
                &', spherical support for base and replay (automsk=no; density envelope disabled)')
            return
        endif
        if( state_here < 1 .or. state_here > size(params%vols) ) then
            call handle_missing_reference('no reference volume slot')
            return
        endif
        if( len_trim(params%vols(state_here)%to_char()) == 0 )then
            call handle_missing_reference('no reference volume recorded')
            return
        endif
        if( .not. file_exists(params%vols(state_here)) )then
            call handle_missing_reference('missing reference volume')
            return
        endif
        call read_support_source(params, state_here, vol_prev, source)
        call build_rec_density_support(params, state_here, vol_prev, support, source%to_char())
        call vol_prev%kill
        call source%kill
        l_have = .true.
        support_kind = 'density'

    contains

        subroutine handle_missing_reference( why )
            character(len=*), intent(in) :: why
            write(logfhandle,'(A)') log_item('PCG SUPPORT', 'state '//int2str(state_here)//&
                &' has '//trim(why)//'; bootstrap base uses the sphere and replay support derives from its density fallback')
        end subroutine handle_missing_reference

    end subroutine build_rec_state_support

    ! The density source of the lag-one support, prior-free and on the sphere so that no earlier support or prior
    ! carries its removals into the next one: the _sphere average beside a reference solved on another window, else
    ! the prior-free pair (_unfil under ml_reg, _base under atm_prior, else the halves), else the reference volume
    subroutine read_support_source( params, state_here, vol, source )
        use simple_refine3D_fnames, only: SPHERE_AVG_SUFFIX
        class(parameters), intent(in)    :: params
        integer,           intent(in)    :: state_here
        type(image),       intent(inout) :: vol
        type(string),      intent(inout) :: source
        type(image)  :: odd
        type(string) :: fe, fo
        fe = add2fbody(params%vols(state_here), MRC_EXT, SPHERE_AVG_SUFFIX)
        if( file_exists(fe) )then
            call vol%read_and_crop(fe, params%smpd, params%box_crop, params%smpd_crop)
            source = 'lag-one prior-free average on the sphere '//fe%to_char()
            call fe%kill
            return
        endif
        fe = add2fbody(params%vols(state_here), MRC_EXT, '_even')
        fo = add2fbody(params%vols(state_here), MRC_EXT, '_odd')
        if( params%l_ml_reg )then
            fe = add2fbody(fe, MRC_EXT, '_unfil')
            fo = add2fbody(fo, MRC_EXT, '_unfil')
        else if( params%l_atm_prior )then
            fe = add2fbody(fe, MRC_EXT, '_base')
            fo = add2fbody(fo, MRC_EXT, '_base')
        endif
        if( file_exists(fe) .and. file_exists(fo) )then
            call vol%read_and_crop(fe, params%smpd, params%box_crop, params%smpd_crop)
            call odd%read_and_crop(fo, params%smpd, params%box_crop, params%smpd_crop)
            call vol%add(odd)
            call vol%mul(0.5)
            call odd%kill
            source = 'lag-one prior-free pair '//fe%to_char()//' + odd'
        else
            call vol%read_and_crop(params%vols(state_here), params%smpd, params%box_crop, params%smpd_crop)
            source = 'lag-one reference (no prior-free pair '//fe%to_char()//')'
        endif
        call fe%kill
        call fo%kill
    end subroutine read_support_source

    ! Both density and NU evidence modes constrain the global solve to the lag-one density envelope.
    logical function rec_density_support_enabled( params ) result( l_enabled )
        class(parameters), intent(in) :: params
        l_enabled = trim(params%automsk) .ne. 'no'
    end function rec_density_support_enabled

    ! The conservative density support from a volume: the lag-one reference,
    ! or the completed base pair when no reference exists yet.
    subroutine build_rec_density_support( params, state_here, volume, support, source )
        class(parameters), intent(in)    :: params
        integer,           intent(in)    :: state_here
        class(image),      intent(in)    :: volume
        type(image_msk),   intent(inout) :: support
        character(len=*),  intent(in)    :: source
        call support%automask3D(params, volume, .false., lp_override=params%envmsklp, l_report=.false.)
        write(logfhandle,'(A)') log_item('PCG SUPPORT', 'state '//int2str(state_here)//&
            &', conservative density envelope at '//fmt_dec(params%envmsklp, 1)//' A from '//trim(source)//&
            &' (replaces the spherical support)')
    end subroutine build_rec_density_support

    ! The master phase's threads: a distributed master's team (master_threads) while its parts are idle, at most
    ! REC_MASTER_NTHR_CAP and never fewer than nthr; nthr in shared memory
    integer function rec3D_master_nthr( params ) result( nthr )
        use simple_master_layout, only: master_threads
        class(parameters), intent(in) :: params
        nthr = params%nthr
        if( params%nparts > 1 ) nthr = max(params%nthr, min(REC_MASTER_NTHR_CAP, master_threads(params%ncpus)))
    end function rec3D_master_nthr

    ! the bytes accumulate_rec_state_half allocates for its batches at the cropped box: the batch's Fourier planes
    ! and one observation image per thread
    integer(int64) function rec_obs_batch_bytes( box_crop, nthr )
        integer, intent(in) :: box_crop, nthr
        rec_obs_batch_bytes = 8_int64 * int(2 * (box_crop / 2) + 1, int64)**2 * int(MAXIMGBATCHSZ, int64) + &
            &8_int64 * int(max(1, nthr), int64) * int(box_crop / 2 + 1, int64) * int(box_crop, int64)
    end function rec_obs_batch_bytes

    ! Distributed worker: accumulate and atomically publish raw full-range B
    ! and real D for every local (state,half). Workers never call end_accum;
    ! folding and every nonlinear finalization step belong to the master.
    ! With a state weight set, a particle enters every state the set makes it a member of
    ! (a caller's table: every weight above STATE_WEIGHT_FLOOR), weighted by w.
    subroutine rec3D_worker_exec( params, build, cline, selected_pinds, wset, wtab, extra, ptcls )
        use simple_memory_monitor, only: mem_report
        type(parameters),                          intent(inout) :: params
        type(builder),                             intent(inout) :: build
        class(cmdline),                            intent(inout) :: cline
        integer,                                   intent(in)    :: selected_pinds(:)
        class(state_weight_set), optional,         intent(inout) :: wset
        real,                    optional,         intent(in)    :: wtab(:,:) ! caller's weight table, rows of selected_pinds
        type(prob_insert_poses), optional,         intent(in)    :: extra     ! the weighted insertion's poses (topk > 1)
        class(gpu_ptcl_flow),    optional, target, intent(inout) :: ptcls     ! present: the pass's particles on the card insert there
        class(gpu_ptcl_flow), allocatable, target :: own_flow
        class(gpu_ptcl_flow), pointer             :: flow
        character(len=:),     allocatable         :: flow_message
        integer        :: flow_status
        integer(int64) :: flow_cache_active, flow_cache_left
        integer, allocatable :: half_pinds(:)
        real,    allocatable :: half_w(:)
        logical                 :: l_weighted
        character(len=256)      :: provenance
        integer(int64)          :: wset_id(2)
        integer                 :: state, eo, n_half
        type(rec_worker_bench)  :: bench
        type(ptcl_read_counts)  :: reads0
        type(ptcl_read_session) :: rsess
        integer(timer_int_kind) :: t0, t_ph

        if( L_BENCH_GLOB )then
            t0       = tic()
            reads0   = ptcl_read_counts_now()
        endif
        call validate_rec_common(params, check_solver=.false.)
        provenance = rec_raw_provenance(params)
        if( size(selected_pinds) > 0 )then
            call prepimgbatch(params, build, MAXIMGBATCHSZ)
        endif
        call rsess%new(params)
        ! the insertion's flow on the card: the pass's, or one of this reconstruction's own where the key asks
        flow => null()
        if( present(ptcls) )then
            flow => ptcls
        else
            allocate(gpu_ptcl_flow :: own_flow)
            call own_flow%new_alone(params, build, flow_status, flow_message)
            if( flow_status == 0 )then
                flow => own_flow
            else
                if( len(flow_message) > 0 ) write(logfhandle,'(A)') '>>> RECONSTRUCTION ON THE HOST: '//flow_message
                deallocate(own_flow)
            endif
        endif
        wset_id = 0_int64
        if( present(wset) )then
            if( wset%get_nstates() /= params%nstates ) THROW_HARD('nstates differs from the state weight set; PCG worker')
            wset_id = [wset%get_generation(), wset%get_layout_digest()]
        endif
        if( present(wtab) )then
            if( size(wtab,1) /= size(selected_pinds) .or. size(wtab,2) /= params%nstates ) THROW_HARD('weight table shape; PCG worker')
        endif
        l_weighted = present(wset) .or. present(wtab)
        if( L_BENCH_GLOB ) bench%rt_init = toc(t0)
        do state = 1, params%nstates
            do eo = 0, 1
                if( l_weighted )then
                    call collect_weighted_state_half(state, eo, selected_pinds, half_pinds, half_w)
                else
                    call rec_state_half(build, state, eo, selected_pinds, half_pinds)
                endif
                n_half = size(half_pinds)
                bench%largest_batch = max(bench%largest_batch, min(n_half, MAXIMGBATCHSZ))
                bench%nimgs  = bench%nimgs + n_half
                bench%nposes = bench%nposes + count_inserted_poses(half_pinds, extra)
                call accumulate_worker_state_half(state, eo, half_pinds, provenance)
                deallocate(half_pinds)
                if( allocated(half_w) ) deallocate(half_w)
                if( DEBUG )then
                    write(logfhandle,'(A)') log_item('PCG RAW WORKER', 'part '//int2str(params%part)//' state '//&
                        &int2str(state)//' half '//int2str(eo)//', '//int2str(n_half)//' particles')
                endif
            enddo
        enddo
        call rsess%kill
        if( size(selected_pinds) > 0 ) call killimgbatch(build)
        ! the record reads the flow's budget and traffic: written before the flow goes
        if( L_BENCH_GLOB )then
            bench%reads  = ptcl_read_counts_since(reads0)
            bench%nptcls = size(selected_pinds)
            bench%rt_tot = toc(t0)
            if( allocated(own_flow) )then
                call bench%write(params, own_flow)
            else
                call bench%write(params)
            endif
        endif
        if( allocated(own_flow) )then
            call own_flow%kill
            deallocate(own_flow)
            ! a resident lane returns the library's cache when its part is done; elsewhere it goes back here
            if( .not. params%l_distr_worker ) call release_gpu_cache(flow_cache_active, flow_cache_left)
        endif

    contains

        ! the state's weighted members of one half (only params%state when state= was given)
        subroutine collect_weighted_state_half( state_here, eo_here, pinds, selected, weights )
            integer,              intent(in)  :: state_here, eo_here, pinds(:)
            integer, allocatable, intent(out) :: selected(:)
            real,    allocatable, intent(out) :: weights(:)
            integer, allocatable :: members(:)
            real,    allocatable :: wmem(:)
            logical, allocatable :: l_half(:)
            integer :: i
            if( params%l_state_defined .and. state_here /= params%state )then
                allocate(selected(0), weights(0))
                return
            endif
            if( present(wset) )then
                call wset%get_members(state_here, pinds, members, wmem)
            else
                members = pack(pinds,              wtab(:,state_here) > STATE_WEIGHT_FLOOR)
                wmem    = pack(wtab(:,state_here), wtab(:,state_here) > STATE_WEIGHT_FLOOR)
            endif
            allocate(l_half(size(members)))
            do i = 1, size(members)
                l_half(i) = build%spproj_field%get_half(members(i)) == eo_here
            enddo
            selected = pack(members, l_half)
            weights  = pack(wmem,    l_half)
            deallocate(members, wmem, l_half)
        end subroutine collect_weighted_state_half

        subroutine accumulate_worker_state_half( state_here, eo_here, pinds, provenance_here )
            integer,          intent(in) :: state_here, eo_here, pinds(:)
            character(len=*), intent(in) :: provenance_here
            type(reconstructor) :: recop
            type(string)        :: fname
            if( L_BENCH_GLOB ) t_ph = tic()
            call recop%new(params%box_crop, params%smpd_crop, REC_LAMBDA)
            if( L_BENCH_GLOB ) bench%rt_setup = bench%rt_setup + toc(t_ph)
            fname = refine3D_rec_raw_accum_fname(state_here, params%part, params%numlen, &
                &merge('odd ', 'even', eo_here == 1))
            if( size(pinds) > 0 )then
                if( l_weighted )then
                    call accumulate_rec_state_half(params, build, rsess, pinds, recop, bench%rt_prep, half_w, &
                        &extra=extra, rt_setup=bench%rt_setup, rt_accum=bench%rt_accum, ptcls=flow)
                else
                    call accumulate_rec_state_half(params, build, rsess, pinds, recop, bench%rt_prep, &
                        &extra=extra, rt_setup=bench%rt_setup, rt_accum=bench%rt_accum, ptcls=flow)
                endif
            endif
            ! the half's peak: its accumulators beside the batch's planes and images
            call mem_report('rec.half.accumulated')
            if( L_BENCH_GLOB ) t_ph = tic()
            if( size(pinds) == 0 )then
                call recop%write_raw_accum(fname, state_here, eo_here, params%part, &
                    &params%nparts, 0, provenance_here, mass=0._dp, wset_id=wset_id)
            else if( l_weighted )then
                call recop%write_raw_accum(fname, state_here, eo_here, params%part, &
                    &params%nparts, size(pinds), provenance_here, mass=sum(real(half_w,dp)), wset_id=wset_id)
            else
                call recop%write_raw_accum(fname, state_here, eo_here, params%part, &
                    &params%nparts, size(pinds), provenance_here)
            endif
            if( L_BENCH_GLOB )then
                bench%rt_write = bench%rt_write + toc(t_ph)
                t_ph     = tic()
            endif
            call recop%kill
            call mem_report('rec.half.released', boundary=.true.)
            if( L_BENCH_GLOB ) bench%rt_setup = bench%rt_setup + toc(t_ph)
            call fname%kill
        end subroutine accumulate_worker_state_half

    end subroutine rec3D_worker_exec

    ! The accumulation of the particles pinds of one half into recop (made by the caller): the point group,
    ! the particles' orientations and CTF at the cropped box, and one pass over their observation batches
    ! through rsess, with no shell weights. The frame the
    ! PCG worker publishes and reconstruct3D_wave's start finalizes. weights: the state weights, an inverse
    ! noise scale that multiplies the B term and |T|^2 alike. extra (the weighted insertion, topk > 1): a particle
    ! with an entry enters at its committed pose with its committed weight and at each extra pose as one more
    ! entry from the same observation (rec_extra_entries). rt_setup, rt_accum
    ! (L_BENCH_GLOB): the wall time before the first batch and of the insertions (less the plane values: rt_prep)
    subroutine accumulate_rec_state_half( params, build, rsess, pinds, recop, rt_prep, weights, extra, &
        &rt_setup, rt_accum, ptcls )
        class(parameters),                 intent(in)    :: params
        class(builder),                    intent(inout) :: build
        class(ptcl_read_session),          intent(inout) :: rsess
        integer,                           intent(in)    :: pinds(:)
        class(reconstructor),              intent(inout) :: recop
        real(timer_int_kind),              intent(inout) :: rt_prep
        real,                    optional, intent(in)    :: weights(:)
        type(prob_insert_poses), optional, intent(in)    :: extra
        real(timer_int_kind),    optional, intent(inout) :: rt_setup, rt_accum
        class(gpu_ptcl_flow),    optional, intent(inout) :: ptcls ! present: the insertion runs on the card
        type(image),     allocatable :: obs(:)
        complex,         allocatable :: y_batch(:,:,:), y_x(:,:,:)
        real,            allocatable :: wbase(:), wts(:), rotmats(:,:,:), shifts(:,:)
        integer,         allocatable :: xptcl(:), xfirst(:), pose_ptcl(:)
        type(ctfparams), allocatable :: ctfparms(:)
        integer                 :: lims2(2,2), R, batchlims(2), batchsz, ibatch, nthr, n, nxmax
        integer(timer_int_kind) :: t_ph
        real(timer_int_kind)    :: rt_pv
        logical                 :: l_extra, l_time
        l_time = L_BENCH_GLOB .and. present(rt_setup) .and. present(rt_accum)
        if( l_time ) t_ph = tic()
        ! a plane goes in once a coset of the operators that map the lattice onto itself, which close the accumulation;
        ! a device divides the group itself
        if( present(ptcls) )then
            call recop%set_sym(build%pgrpsyms)
        else
            call recop%set_sym(build%pgrpsyms, .true.)
        endif
        lims2 = recop%get_lims2()
        R     = lims2(1,2)
        n     = size(pinds)
        allocate(rotmats(3,3,n), shifts(2,n), ctfparms(n))
        call rec_obs_arrays(params, build, pinds, rotmats, ctfparms, shifts)
        l_extra = .false.
        if( present(extra) ) l_extra = extra%nptcls > 0
        if( l_extra )then
            allocate(wbase(n), source=1.)
            if( present(weights) ) wbase = weights
            call rec_extra_entries(pinds, wbase, extra, real(params%box_crop) / real(params%box), rotmats, ctfparms, &
                &shifts, wts, xptcl, xfirst)
            call recop%set_particles(rotmats, ctfparms, shifts, .true., weights=wts)
            ! the extra entries of a batch's particles, at most
            nxmax = 1
            do ibatch = 1, n, MAXIMGBATCHSZ
                nxmax = max(nxmax, xfirst(min(n, ibatch+MAXIMGBATCHSZ-1)+1) - xfirst(ibatch))
            enddo
            allocate(y_x(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2), nxmax))
        else if( present(weights) )then
            call recop%set_particles(rotmats, ctfparms, shifts, .true., weights=weights)
        else
            call recop%set_particles(rotmats, ctfparms, shifts, .true.)
        endif
        deallocate(rotmats, shifts, ctfparms)
        if( present(ptcls) )then
            ! every pose's particle: the committed ones in order, then the extra entries'
            if( l_extra )then
                pose_ptcl = [[(ibatch, ibatch=1,n)], xptcl]
            else
                pose_ptcl = [(ibatch, ibatch=1,n)]
            endif
            call recop%begin_accum
            if( l_time )then
                rt_setup = rt_setup + toc(t_ph)
                t_ph     = tic()
            endif
            call ptcls%insert_half(params, build, rsess, pinds, pose_ptcl, recop)
            if( l_time ) rt_accum = rt_accum + toc(t_ph)
            if( allocated(y_x) ) deallocate(y_x, wbase, wts, xptcl, xfirst)
            return
        endif
        allocate(y_batch(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2), MAXIMGBATCHSZ))
        call recop%begin_accum
        ! one observation work image per thread of the batch preparation
        nthr = 1
        !$ nthr = omp_get_max_threads()
        call alloc_imgarr(nthr, [params%box_crop,params%box_crop,1], params%smpd_crop, obs)
        if( l_time ) rt_setup = rt_setup + toc(t_ph)
        do ibatch = 1, size(pinds), MAXIMGBATCHSZ
            batchlims = [ibatch, min(size(pinds),ibatch+MAXIMGBATCHSZ-1)]
            batchsz   = batchlims(2) - batchlims(1) + 1
            ! the search's records of a cropped pass are the batch's observations, else the batch is read
            call read_rec_obs_batch(params, build, rsess, pinds, batchlims, obs, lims2, R*R, y_batch, rt_prep)
            if( l_time ) t_ph = tic()
            call recop%accumulate_batch(y_batch, batchsz, batchlims(1))
            if( l_extra ) call accumulate_rec_extras(recop, y_batch, batchlims, n, xptcl, xfirst, y_x)
            if( l_time ) rt_accum = rt_accum + toc(t_ph)
        enddo
        if( l_time ) t_ph = tic()
        call recop%apply_lattice_ops
        if( l_time ) rt_accum = rt_accum + toc(t_ph)
        if( l_time )then
            ! the plane-value step is particle preparation in the bench record
            rt_pv    = real(recop%get_plane_value_seconds(), timer_int_kind)
            rt_prep  = rt_prep  + rt_pv
            rt_accum = rt_accum - rt_pv
        endif
        call dealloc_imgarr(obs)
        deallocate(y_batch)
        if( allocated(y_x) ) deallocate(y_x, wbase, wts, xptcl, xfirst)
    end subroutine accumulate_rec_state_half

    ! The PCG entries of the weighted insertion (topk > 1) for the particles pinds: rotmats, ctfparms and shifts hold
    ! the n committed poses at the cropped box on entry; on return each extra pose of positive weight follows in
    ! particle order, with its particle's CTF, its Euler triplet as an ori stores it and its absolute stored shift times
    ! crop_factor. wts: wbase times the committed weight for a particle with an insertion entry, then wbase times each
    ! extra pose's weight. xptcl: each extra entry's particle; xfirst(i): the first extra entry of particle i
    ! (xfirst(n+1) one past the last), both counted within the extras
    subroutine rec_extra_entries( pinds, wbase, extra, crop_factor, rotmats, ctfparms, shifts, wts, xptcl, xfirst )
        use simple_ori_utils, only: euler2m, m2euler
        integer,                      intent(in)    :: pinds(:)
        real,                         intent(in)    :: wbase(:), crop_factor
        type(prob_insert_poses),      intent(in)    :: extra
        real,            allocatable, intent(inout) :: rotmats(:,:,:), shifts(:,:)
        type(ctfparams), allocatable, intent(inout) :: ctfparms(:)
        real,            allocatable, intent(out)   :: wts(:)
        integer,         allocatable, intent(out)   :: xptcl(:), xfirst(:)
        real,            allocatable :: xrot(:,:,:), xsh(:,:)
        type(ctfparams), allocatable :: xctf(:)
        integer :: n, nx, i, k, iloc, ipose, ix
        n = size(pinds)
        if( size(rotmats,3) /= n .or. size(wbase) /= n ) THROW_HARD('one committed pose and weight per particle; rec_extra_entries')
        allocate(xfirst(n+1))
        nx = 0
        do i = 1, n
            xfirst(i) = nx + 1
            if( .not. extra%has(pinds(i)) ) cycle
            iloc = extra%loc(pinds(i))
            do k = 1, extra%nextra(iloc)
                if( extra%w(extra%first(iloc) + k - 1) > 0. ) nx = nx + 1
            enddo
        enddo
        xfirst(n+1) = nx + 1
        allocate(wts(n+nx), xptcl(nx), xrot(3,3,n+nx), xsh(2,n+nx), xctf(n+nx))
        xrot(:,:,1:n) = rotmats
        xsh(:,1:n)    = shifts
        xctf(1:n)     = ctfparms
        ix = 0
        do i = 1, n
            wts(i) = wbase(i)
            if( .not. extra%has(pinds(i)) ) cycle
            iloc   = extra%loc(pinds(i))
            wts(i) = wbase(i) * extra%wc(iloc)
            do k = 1, extra%nextra(iloc)
                ipose = extra%first(iloc) + k - 1
                if( .not. (extra%w(ipose) > 0.) ) cycle
                ix = ix + 1
                ! an ori stores the triplet of the triplet's rotation matrix
                xrot(:,:,n+ix) = euler2m(m2euler(euler2m(extra%euler(:,ipose))))
                xsh(:,n+ix)    = extra%shift(:,ipose) * crop_factor
                xctf(n+ix)     = ctfparms(i)
                wts(n+ix)      = wbase(i) * extra%w(ipose)
                xptcl(ix)      = i
            enddo
        enddo
        call move_alloc(xrot, rotmats)
        call move_alloc(xsh,  shifts)
        call move_alloc(xctf, ctfparms)
    end subroutine rec_extra_entries

    ! the extra entries of the particles batchlims(1):batchlims(2) (rec_extra_entries' layout after the n committed
    ! ones), each from its particle's observation in y_batch; y_x the scratch planes
    subroutine accumulate_rec_extras( recop, y_batch, batchlims, n, xptcl, xfirst, y_x )
        class(reconstructor), intent(inout) :: recop
        complex,              intent(in)    :: y_batch(:,:,:)
        integer,              intent(in)    :: batchlims(2), n, xptcl(:), xfirst(:)
        complex,              intent(inout) :: y_x(:,:,:)
        integer :: e1, e2, e
        e1 = xfirst(batchlims(1))
        e2 = xfirst(batchlims(2) + 1) - 1
        if( e2 < e1 ) return
        if( e2 - e1 + 1 > size(y_x,3) ) THROW_HARD('the scratch planes are fewer than the batch''s extra poses; accumulate_rec_extras')
        do e = e1, e2
            y_x(:,:,e - e1 + 1) = y_batch(:,:,xptcl(e) - batchlims(1) + 1)
        enddo
        call recop%accumulate_batch(y_x(:,:,1:e2-e1+1), e2 - e1 + 1, n + e1)
    end subroutine accumulate_rec_extras

    ! every numbered iteration display of a state (_iterNNN_pproc*), before the current iteration writes its own
    subroutine remove_iteration_displays( state )
        integer, intent(in) :: state
        type(string), allocatable :: list(:)
        type(string) :: fbody
        integer      :: i
        fbody = refine3D_state_vol_fbody(state)
        call simple_list_files(fbody%to_char()//'_iter*'//PPROC_SUFFIX//'*'//MRC_EXT, list)
        do i = 1,size(list)
            call del_file(list(i))
        enddo
        if( allocated(list) ) deallocate(list)
    end subroutine remove_iteration_displays

    ! Distributed master: reduce raw worker B,D artifacts in ascending part
    ! order, then perform all folding, finalization and PCG locally. For each
    ! even/odd pair, set-up, finalization and teardown stay serial while the two
    ! halves' raw reductions, and then their fully prepared PCG solves, execute
    ! concurrently (the solves with disjoint thread budgets).
    ! refinement: a solve at fixed iterations skips the exit iteration's preconditioner application, which
    ! only serves MRES (reported for the iteration before); the final reconstruction calls without it.
    subroutine rec3D_master_exec( params, build, cline, bench, deliver_display, nu_align_lps, refinement, trail_store )
        use simple_memory_monitor,       only: mem_report, mem_monitor_is_enabled
        use simple_gpu_traffic,          only: gpu_traffic
        use simple_rec_device_factory,   only: make_rec_device
        use simple_compute_route,        only: compute_route
        use simple_gpu_budget,           only: gpu_budget
        use simple_gpu_open,             only: open_gpu_route
        use simple_final_halfmaps,       only: final_measurement, build_final_mask, final_window_on_mask, fsc_curve_digest
        use simple_frozen_accum,         only: frozen_accum
        use simple_postprocess_strategy, only: write_state_display
        use simple_vol_pproc_policy,     only: remove_display_products, state_envelope_fname
        use simple_refine3D_fnames,      only: SPHERE_AVG_SUFFIX, refine3D_nu_envmask_fname
        type(parameters),       target,   intent(inout) :: params
        type(builder),                    intent(inout) :: build
        class(cmdline),                   intent(inout) :: cline
        type(rec_assemble_bench),         intent(inout) :: bench
        logical,                          intent(in)    :: deliver_display
        real,                   optional, intent(out)   :: nu_align_lps(:)
        logical,                optional, intent(in)    :: refinement
        class(rec_trail_store), optional, intent(inout) :: trail_store ! a refine3D run's chain, held for the run
        real,              allocatable :: fsc(:), fsc_base(:), res0143s(:), res05s(:), cfars(:), align_lps(:)
        real,              allocatable :: realized_fractions(:), update_weights(:), chain_weights(:), current_scales(:)
        integer,           allocatable :: nrep(:), nsmp(:), rep_rows(:), smp_rows(:), rec_rows(:)
        real,              allocatable :: rnrep(:), rnsmp(:) ! N(s), n(s) of the population rule: applied masses
        logical,           allocatable :: state_written(:), state_carried(:), state_empty(:)
        character(len=:),  allocatable :: errmsg
        class(rec_device), allocatable :: device
        type(gpu_traffic), target      :: rec_traffic
        type(compute_route) :: rec_route
        type(gpu_budget)    :: rec_budget
        type(distributed_half_job), target :: even_job, odd_job
        ! prior_free_*: the pair without a prior on the reference's window; regularized_*: its ML replay;
        ! sphere_avg: the prior-free average on the sphere, the source of the display
        type(image)                      :: prior_free_even, prior_free_odd, regularized_even, regularized_odd, merged, atm_even, atm_odd
        type(image)                      :: sphere_avg
        type(string)                     :: fname_even, fname_odd, fname_even_unfil, fname_odd_unfil, fname_vol, fname_fsc, raw_fname
        type(string)                     :: fname_restxt, fname_sphere_avg, eonames(2)
        logical                          :: l_display
        type(string)                     :: display_stem
        type(halfmap_diagnostics_result) :: hm_diag
        type(final_measurement)          :: final_meas
        type(state_weight_set)           :: wset
        integer(int64)                   :: wset_id(2)
        real(dp)                         :: chain_mass(2)
        integer                          :: chain_contrib(2), chain_gen_prev
        logical                          :: chain_written(2), l_weighted
        character(len=256)               :: provenance, chain_provenance, frozen_provenance
        type(frozen_accum)               :: frozen_ctx, carry_ctx
        logical                          :: l_frozen_rec, l_frozen_seed, l_frozen_carry
        integer                          :: state, part, eo, n_even, n_odd, iptcl, istate
        real                             :: n_active_state, n_sampled_state
        integer                          :: rec_master_nthreads, rec_half_nthreads
        type(image_msk), target :: state_support_msk
        type(image_msk) :: density_mask
        class(image), pointer :: nu_density_window
        logical :: iteration_fsc, startup_fsc, sphere_replay, certify_curve, l_correct_fsc
        logical :: l_final_snapshot
        logical :: l_state_support, l_base_support_constrained
        logical :: l_has_updates, l_sample_seed, l_chain_carry, l_even_chain, l_odd_chain
        logical :: l_store, l_chain_in_store ! the run's store is in use; it holds this state's pair
        logical :: l_shipped_support_constrained, l_final_halfmaps
        ! atm_prior=yes: the prior shared by both half operators, its strength and the products of the current state
        type(rec_atomic_prior), target      :: atm_prior
        real(dp),               allocatable :: atm_c(:,:) ! (natoms,2) amplitudes fitted per half
        type(image)              :: atm_res
        real                     :: atm_lambda_rel, atm_lambda_abs(2), atm_amp_rres(2), atm_resid(2), atm_mres(2)
        integer                  :: atm_amp_nits(2), atm_nits(2)
        logical                  :: l_atm_resolved, l_refinement
        character(len=16)        :: state_support_kind, base_support_kind, shipped_support_kind
        integer(timer_int_kind)  :: t_state_phase, t_bench, t_extra
        real(dp)                 :: time_map_output, time_fsc_output, time_nu_filter
        type(rec_assemble_bench) :: bt ! this assembly's phases, handed to bench
        ! the iteration's mask-corrected FSC: its time in this state, the part of it inside the FSC phase, the raw crossing
        real(dp)         :: time_fsc_correct, time_fsc_excluded, time_last_correct
        real             :: raw_res0143_here
        character(len=8) :: fsc_mask_here

        if( L_BENCH_GLOB ) t_bench = tic()
        allocate(even_job%recop, odd_job%recop, even_job%result, odd_job%result)
        l_final_halfmaps = .false.
        if( cline%defined('final_halfmaps') ) l_final_halfmaps = cline%get_carg('final_halfmaps') == 'yes'
        l_refinement = .false.
        if( present(refinement) ) l_refinement = refinement
        startup_fsc = .false.
        if( cline%defined('sphere_fsc') ) startup_fsc = cline%get_carg('sphere_fsc') == 'startup'
        iteration_fsc = params%oritype == 'ptcl3D' .and. (l_refinement .or. cline%defined('sphere_fsc')) &
            &.and. .not. l_final_halfmaps
        sphere_replay = .false.
        ! the iteration's curve corrected in its mask; a startup seed and class averages keep the direct curve
        l_correct_fsc = iteration_fsc .and. .not. startup_fsc .and. params%l_envfsc .and. &
            &(params%automsk == 'density' .or. params%automsk == 'nu')
        l_display = deliver_display .and. params%postprocess == 'yes'
        call validate_rec_common(params)
        l_store = .false.
        if( present(trail_store) ) l_store = params%l_trail_rec
        l_chain_in_store = .false.
        ! m_estimator=flex: masses come from the state weight set (its members)
        l_weighted = params%l_m_estimator_flex
        wset_id    = 0_int64
        if( l_weighted )then
            call wset%new(build%spproj, build%spproj_field)
            if( wset%get_nstates() /= params%nstates ) THROW_HARD('nstates differs from the state weight set; PCG master')
            wset_id = [wset%get_generation(), wset%get_layout_digest()]
        endif
        ! solve3D_addon handshakes (in-process only): consume or produce the frozen term named by the run context
        l_frozen_rec   = cline%defined('frozen_rec')
        l_frozen_seed  = cline%defined('frozen_seed')
        l_frozen_carry = cline%defined('frozen_carry')
        if( l_frozen_rec .and. l_frozen_seed ) THROW_HARD('a reconstruction cannot both produce and consume a frozen set')
        if( l_frozen_rec ) call frozen_ctx%load(cline%get_carg('frozen_rec'), &
            &params%nstates, build%spproj_field%get_noris(), params%cc_objfun, producer=.false., wset_id=wset_id)
        if( l_frozen_seed ) call frozen_ctx%load(cline%get_carg('frozen_seed'), &
            &params%nstates, build%spproj_field%get_noris(), params%cc_objfun, producer=.true., wset_id=wset_id)
        ! the carried sums are the union's full raw sums: written beside a consumed frozen term, never trailing
        if( l_frozen_carry )then
            if( .not. l_frozen_rec ) THROW_HARD('carried sums are written only beside a consumed frozen term')
            if( params%l_trail_rec ) THROW_HARD('carried sums are full raw sums: no trailing reconstruction')
            call carry_ctx%load(cline%get_carg('frozen_carry'), params%nstates, build%spproj_field%get_noris(), &
                &params%cc_objfun, producer=.false., wset_id=wset_id, carried=.true.)
        endif
        ! master phase: the master's team while the workers are idle (rec3D_master_nthr), restored to nthr before
        ! returning
        !$ call omp_set_num_threads(rec3D_master_nthr(params))
        rec_master_nthreads = 1
        !$ rec_master_nthreads = omp_get_max_threads()
#ifdef MACOSX
        ! The two independent OpenMP roots must share the process's thread budget.
        !$ rec_master_nthreads = min(rec_master_nthreads, omp_get_thread_limit())
#endif
        ! the master solves alone: no part shares the device then; the PCG device runs no custom kernel
        call open_gpu_route(params%mlx, .false., 1, rec_route, rec_budget, rec_traffic)
        call make_rec_device(rec_route, rec_budget, OSMPL_PAD_FAC*params%box_crop, rec_traffic, device)
        if( rec_route%refused() ) THROW_HARD(rec_route%why())
        write(logfhandle,'(A)') '>>> PCG COMPUTE ROUTE '//rec_route%describe()
        rec_half_nthreads = max(1, rec_master_nthreads / 2)
        if( allocated(device) )then
            write(logfhandle,'(A)') log_item('PCG THREADS', 'GPU half-map solves run in sequence on the master')
        else if( rec_master_nthreads >= 2 )then
            write(logfhandle,'(A)') log_item('PCG THREADS', 'even and odd solves run concurrently, '//&
                &int2str(rec_half_nthreads)//' threads per half of '//int2str(rec_master_nthreads)//' master threads')
        endif
        if( present(nu_align_lps) )then
            if( size(nu_align_lps) /= params%nstates ) &
                &THROW_HARD('PCG NU matching low-pass output has invalid size')
            nu_align_lps = 0.0
        endif
        allocate(align_lps(params%nstates), source=0.0)
        provenance = rec_raw_provenance(params)
        chain_provenance = rec_chain_provenance(params)
        frozen_provenance = rec_frozen_provenance(params)
        l_has_updates = .false.
        do iptcl = params%fromp, params%top
            if( build%spproj_field%get_updatecnt(iptcl) > 0 )then
                l_has_updates = .true.
                exit
            endif
        enddo
        allocate(realized_fractions(params%nstates), source=1.0)
        allocate(update_weights(params%nstates), source=1.0)
        allocate(chain_weights(params%nstates),  source=0.0)
        allocate(current_scales(params%nstates), source=1.0)
        allocate(rnrep(params%nstates), rnsmp(params%nstates), source=0.)
        if( params%l_trail_rec )then
            ! N(s) and n(s) of the population rule; f = n/N
            if( l_weighted )then
                call build%spproj%os_ptcl3D%get_update_rows(rep_rows, smp_rows, rec_rows)
                do istate = 1, params%nstates
                    rnrep(istate) = real(wset%applied_mass(istate, rep_rows))
                    rnsmp(istate) = real(wset%applied_mass(istate, smp_rows))
                    realized_fractions(istate) = 0.
                    if( rnrep(istate) > 0. ) realized_fractions(istate) = rnsmp(istate) / rnrep(istate)
                enddo
            else
                call build%spproj%os_ptcl3D%get_group_update_counts('state', params%nstates, nrep, nsmp)
                call build%spproj%os_ptcl3D%get_state_update_fracs(params%nstates, realized_fractions)
                rnrep = real(nrep)
                rnsmp = real(nsmp)
            endif
            update_weights = realized_fractions
            if( params%l_ufrac_trec_defined )then
                if( params%nstates == 1 )then
                    update_weights(1) = params%ufrac_trec
                else
                    THROW_WARN('ufrac_trec ignored for multi-state PCG; using realized state update fractions')
                endif
            endif
        endif
        allocate(res0143s(params%nstates), source=0.0)
        allocate(res05s(params%nstates),   source=0.0)
        allocate(cfars(params%nstates),    source=0.0)
        allocate(state_written(params%nstates), source=.false.)
        allocate(state_carried(params%nstates), source=.false.)
        call find_empty_states(state_empty)
        if( L_BENCH_GLOB )then
            bt%rt_init     = toc(t_bench)
            bt%nthr_master = rec_master_nthreads
            bt%nthr_half   = rec_half_nthreads
        endif
        do state = 1, params%nstates
            ! state= reconstructs that state alone: the other states' parts are empty by construction
            if( params%l_state_defined .and. state /= params%state ) cycle
            ! A refinement iteration writes its display under its numbered stem (_iterNNN_pproc), a reconstruction
            ! on its own under the state map's.
            display_stem = refine3D_state_vol_fname(state)
            if( l_refinement ) display_stem = refine3D_iter_vol_fname(state,params%which_iter)
            ! dropped states: a state without particles, while
            ! another state has some, is dropped for this iteration and its previous maps are
            ! carried forward; a trailing chain it still has is carried by the chain path below
            if( startup_fsc .and. state_empty(state) ) cycle
            if( state_empty(state) )then
                l_even_chain = .false.
                if( params%l_trail_rec )then
                    if( L_BENCH_GLOB ) t_extra = tic()
                    call find_chain_pair(state, l_even_chain, l_odd_chain)
                    if( L_BENCH_GLOB ) bt%rt_chain_check = bt%rt_chain_check + toc(t_extra)
                endif
                if( .not. l_even_chain )then
                    if( .not. previous_state_maps_exist(state) )then
                        errmsg = 'state '//int2str(state)//' has no particles and no previous maps in this '//&
                            &'directory to carry forward; distributed PCG'
                        THROW_HARD(errmsg)
                    endif
                    write(logfhandle,'(A)') log_item('PCG', 'state '//int2str(state)//&
                        &' has no particles; dropped, previous volume carried forward')
                    state_carried(state) = .true.
                    cycle
                endif
            endif
            ! a rebuilt state gets a new display; a dropped state above keeps the one carried with its maps.
            ! keepvol=yes keeps the earlier iterations' displays.
            if( l_refinement )then
                if( L_BENCH_GLOB ) t_extra = tic()
                if( params%keepvol == 'no' ) call remove_iteration_displays(state)
                call remove_display_products(display_stem)
                if( L_BENCH_GLOB ) bt%rt_display_clear = bt%rt_display_clear + toc(t_extra)
            endif
            ! l_sample_seed: no chain yet, so the chain is seeded from the current
            ! sample at full mass and this iteration ships the current sample's map;
            ! l_chain_carry: a sample below 0.001 of the state, so the chain carries
            ! unchanged and this iteration is solved from it
            l_sample_seed = .false.
            l_chain_carry = .false.
            chain_gen_prev = 0
            if( params%l_trail_rec )then
                ! a chain pair of another identity is discarded and re-seeded
                if( L_BENCH_GLOB ) t_extra = tic()
                call find_chain_pair(state, l_even_chain, l_odd_chain)
                if( L_BENCH_GLOB ) bt%rt_chain_check = bt%rt_chain_check + toc(t_extra)
                if( l_even_chain .neqv. l_odd_chain ) THROW_HARD('PCG trailing chain pair is incomplete')
                l_sample_seed = .not. l_even_chain
                n_active_state  = rnrep(state)
                n_sampled_state = rnsmp(state)
                ! add-on mode never seeds from its cohort sample: the stage boundary seeds the cohort chain
                if( l_frozen_rec .and. l_sample_seed ) &
                    &THROW_HARD('solve3D_addon trailing assembly requires a seeded cohort chain')
                if( (n_sampled_state > 0 .or. l_frozen_rec) .and. realized_fractions(state) < 0.001 )then
                    if( .not. l_sample_seed )then
                        l_chain_carry = .true.
                        write(logfhandle,'(A)') log_item('PCG', 'state '//int2str(state)//&
                            &' has no sample; trailing chain carried unchanged')
                    else if( previous_state_maps_exist(state) )then
                        ! nothing to restore: the previous maps stay as they are on disk
                        write(logfhandle,'(A)') log_item('PCG', 'state '//int2str(state)//&
                            &' has no sample and no trailing chain; previous volume carried forward')
                        state_carried(state) = .true.
                        cycle
                    else
                        ! a map of the sample alone would be degenerate
                        errmsg = 'state '//int2str(state)//': realized update fraction below 0.001, no trailing '// &
                            &'chain and no previous volume in this directory; nothing to restore (raise update_frac)'
                        THROW_HARD(errmsg)
                    endif
                else if( .not. l_sample_seed )then
                    if( L_BENCH_GLOB ) t_extra = tic()
                    call set_chain_blend_weights(state)
                    if( L_BENCH_GLOB ) bt%rt_chain_check = bt%rt_chain_check + toc(t_extra)
                endif
                if( l_sample_seed .and. n_sampled_state > 0 )then
                    write(logfhandle,'(A)') log_item('PCG', 'state '//int2str(state)//&
                        &', trailing chain seeded at full mass, represented population '//fmt_dec(rnrep(state), 2)//&
                        &'; this iteration uses the current sample only')
                endif
            endif
            chain_written = .false.
            chain_mass    = 0.0_dp
            chain_contrib = 0
            l_atm_resolved = .false.
            if( startup_fsc .or. l_final_halfmaps )then
                ! a final's window is chosen once the full-box pair exists (solve_final_pairs); its reduction is window-free
                l_state_support = .false.
                state_support_kind = 'sphere'
            else
                if( L_BENCH_GLOB ) t_bench = tic()
                call build_rec_state_support(params, state, state_support_msk, l_state_support, state_support_kind)
                if( L_BENCH_GLOB ) bt%rt_support = bt%rt_support + toc(t_bench)
            endif
            l_base_support_constrained = l_state_support
            base_support_kind = state_support_kind
            l_final_snapshot = .false.
            sphere_replay = iteration_fsc .and. l_base_support_constrained
            time_fsc_correct  = 0._dp
            time_fsc_excluded = 0._dp
            call sphere_avg%kill
            call reduce_solve_state_pair(state, prior_free_even, prior_free_odd, n_even, n_odd, 'base', &
                &atm_even=atm_even, atm_odd=atm_odd)
            ! the chain pair written by the base reductions is published by its manifest, last
            if( all(chain_written) ) call write_chain_manifest(state)
            if( params%l_trail_rec .and. .not. l_chain_carry )then
                if( l_weighted )then
                    if( abs(real(even_job%mass+odd_job%mass) - n_sampled_state) > 1.0e-3*max(1.,n_sampled_state) ) &
                        &THROW_HARD('PCG raw applied mass does not match the latest sampled cohort')
                else
                    if( real(even_job%nptcls+odd_job%nptcls) /= n_sampled_state ) &
                        &THROW_HARD('PCG raw particles do not match the latest sampled cohort')
                    if( n_active_state > 0. )then
                        if( abs(n_sampled_state/n_active_state-realized_fractions(state)) > 1.0e-6 )then
                            THROW_HARD('PCG realized fraction disagrees with the sampling bookkeeping')
                        endif
                    endif
                endif
            endif
            if( n_even == 0 .and. n_odd == 0 )then
                write(logfhandle,'(A)') log_item('PCG', 'state '//int2str(state)//&
                    &' has no selected particles; skipped')
                cycle
            endif
            if( n_even < 1 .or. n_odd < 1 )then
                ! a state left with members in one halfset only (the halves of class averages are
                ! assigned independently): its previous maps are carried forward, as for an empty
                ! state
                if( params%l_trail_rec .or. .not. previous_state_maps_exist(state) )&
                    &THROW_HARD('distributed PCG requires both halfsets')
                write(logfhandle,'(A)') log_item('PCG', 'state '//int2str(state)//&
                    &' has particles in one halfset only; previous volume carried forward')
                state_carried(state) = .true.
                cycle
            endif
            if( l_final_halfmaps ) call solve_final_pairs()
            fname_fsc = refine3D_fsc_fname(state)
            t_state_phase = tic()
            if( .not. sphere_replay ) call calculate_rec_state_diagnostics(state, 'DISTRIBUTED', prior_free_even, &
                &prior_free_odd, hm_diag, base_support_kind)
            ! a pair solved on the sphere is corrected here; the spherical replay's pair was corrected before its release
            if( l_correct_fsc .and. .not. sphere_replay )then
                call bootstrap_replay_window()
                call correct_pair_fsc(prior_free_even, prior_free_odd)
                time_fsc_excluded = time_fsc_excluded + time_last_correct
            endif
            raw_res0143_here = hm_diag%raw_res_fsc0143
            fsc_mask_here    = hm_diag%fsc_mask
            fsc_base        = hm_diag%fsc
            fsc             = hm_diag%fsc
            res0143s(state) = hm_diag%res_fsc0143
            res05s(state)   = hm_diag%res_fsc05
            cfars(state)    = hm_diag%cfar
            if( l_final_halfmaps )then
                ! the corrected curve of the full-box pair is the final's curve; cfar stays the base pair's
                fsc = final_meas%get_corrected()
                call get_resolution(fsc, hm_diag%res, res05s(state), res0143s(state))
                ! absent crossings take the half-map diagnostics' floor, as the iterations' do
                res05s(state)   = max(res05s(state),   2. * params%smpd_crop)
                res0143s(state) = max(res0143s(state), 2. * params%smpd_crop)
                call final_meas%log_check(fsc_base)
            endif
            if( startup_fsc )then
                call preserve_reference_fsc(refine3D_state_vol_fname(state), fname_fsc)
            else if( params%oritype == 'ptcl3D' )then
                call begin_reference_set(refine3D_state_vol_fname(state))
            endif
            call del_file(fname_fsc//'.sphere')
            call arr2file(fsc,fname_fsc)
            certify_curve = params%oritype == 'ptcl3D' .and. .not. l_final_halfmaps .and. &
                &(sphere_replay .or. base_support_kind == 'sphere')
            if( certify_curve ) call certify_spherical_fsc(fname_fsc,state,params%box_crop,params%smpd_crop, &
                &params%mskdiam,params%which_iter,params%msk_crop,hm_diag%fsc_mask)
            if( startup_fsc )then
                state_written(state) = .true.
                call prior_free_even%kill
                call prior_free_odd%kill
                if( L_BENCH_GLOB ) bt%rt_fsc = bt%rt_fsc + real(toc(t_state_phase),dp) - time_fsc_excluded
                cycle
            endif
            if( .not. l_final_halfmaps )then
                fname_restxt = resolve_rec_fsc_txt_fname(params, cline, state)
                call write_halfmap_diagnostics(hm_diag, fname_restxt)
                call fname_restxt%kill
            endif
            time_fsc_output = real(toc(t_state_phase),dp) - time_fsc_excluded
            if( deliver_display .and. .not. l_refinement )then
                if( L_BENCH_GLOB ) t_extra = tic()
                call remove_display_products(display_stem)
                if( L_BENCH_GLOB ) bt%rt_display_clear = bt%rt_display_clear + toc(t_extra)
            endif
            fname_even = refine3D_state_halfvol_fname(state, 'even')
            fname_odd  = refine3D_state_halfvol_fname(state, 'odd')
            fname_vol  = refine3D_state_vol_fname(state)
            if( L_BENCH_GLOB ) t_extra = tic()
            call merged%copy(prior_free_even)
            call merged%add(prior_free_odd)
            call merged%mul(0.5)
            ! a prior-free pair on the sphere is the display's source itself; else the spherical replay left it
            if( .not. l_final_halfmaps .and. .not. l_base_support_constrained ) call sphere_avg%copy(merged)
            if( L_BENCH_GLOB ) bt%rt_pair_avg = bt%rt_pair_avg + toc(t_extra)
            if( l_final_halfmaps )then
                ! the working set's density mask is its support (absent without a usable one, and under automsk=no)
                if( L_BENCH_GLOB ) t_extra = tic()
                if( rec_density_support_enabled(params) .and. final_meas%has_support() )then
                    call final_meas%get_support(density_mask)
                    call density_mask%write(state_envelope_fname(state), del_if_exists=.true.)
                    call density_mask%kill
                else
                    call del_file(state_envelope_fname(state))
                endif
                if( L_BENCH_GLOB ) bt%rt_support_write = bt%rt_support_write + toc(t_extra)
            else if( rec_density_support_enabled(params) )then
                if( params%l_ml_reg .and. .not. l_state_support )then
                    ! bootstrap: the pair solved on the sphere supplies the density window of its regularized replay
                    if( L_BENCH_GLOB ) t_bench = tic()
                    call build_rec_density_support(params, state, merged, state_support_msk, 'current prior-free pair')
                    if( L_BENCH_GLOB ) bt%rt_support = bt%rt_support + toc(t_bench)
                    l_state_support = .true.
                    state_support_kind = 'density'
                endif
                ! the density window PCG installed on this state's reference, beside its maps for inspection
                if( L_BENCH_GLOB ) t_extra = tic()
                if( l_state_support )then
                    call state_support_msk%write(state_envelope_fname(state), del_if_exists=.true.)
                else
                    call del_file(state_envelope_fname(state))
                endif
                if( L_BENCH_GLOB ) bt%rt_support_write = bt%rt_support_write + toc(t_extra)
            endif
            time_map_output = 0.0_dp
            time_nu_filter  = 0.0_dp
            ! the prior-free pair on the reference's window, as the _unfil pair its readers take (start volumes,
            ! fractionate_model, the next support when no average on the sphere is beside it) whatever the regularization
            fname_even_unfil = refine3D_state_halfvol_fname(state, 'even', unfil=.true.)
            fname_odd_unfil  = refine3D_state_halfvol_fname(state, 'odd',  unfil=.true.)
            t_state_phase = tic()
            call prior_free_even%write(fname_even_unfil, del_if_exists=.true.)
            call prior_free_odd%write(fname_odd_unfil, del_if_exists=.true.)
            time_map_output = real(toc(t_state_phase),dp)
            if( params%l_ml_reg )then
                ! The ordinary global-ML replay starts from the prior-free pair.
                ! a final's regularized pair takes its recorded curve too, on whichever window it is solved
                call reduce_solve_state_pair(state, regularized_even, regularized_odd, n_even, n_odd, 'ml', fsc, &
                    &prior_free_even, prior_free_odd)
                if( L_BENCH_GLOB ) t_extra = tic()
                call merged%kill
                call merged%copy(regularized_even)
                call merged%add(regularized_odd)
                call merged%mul(0.5)
                if( L_BENCH_GLOB ) bt%rt_pair_avg = bt%rt_pair_avg + toc(t_extra)
            endif
            t_state_phase = tic()
            l_shipped_support_constrained = merge(l_state_support, l_base_support_constrained, params%l_ml_reg)
            shipped_support_kind = base_support_kind
            if( params%l_ml_reg ) shipped_support_kind = state_support_kind
            if( params%l_ml_reg )then
                call regularized_even%write(fname_even, del_if_exists=.true.)
                call regularized_odd%write(fname_odd, del_if_exists=.true.)
            else if( l_atm_resolved )then
                ! the prior-free pair keeps its products under _base, the prior'd pair ships
                call write_atomic_prior_products(state)
                call atm_even%write(fname_even, del_if_exists=.true.)
                call atm_odd%write(fname_odd, del_if_exists=.true.)
                call merged%kill
                call merged%copy(atm_even)
                call merged%add(atm_odd)
                call merged%mul(0.5)
            else
                call prior_free_even%write(fname_even, del_if_exists=.true.)
                call prior_free_odd%write(fname_odd, del_if_exists=.true.)
            endif
            call merged%write(fname_vol, del_if_exists=.true.)
            ! the sidecar follows the published map, never precedes it
            if( params%l_ml_reg )then
                call write_support_provenance(fname_vol, l_shipped_support_constrained, 'regularized', shipped_support_kind)
            else if( l_atm_resolved )then
                call write_support_provenance(fname_vol, l_shipped_support_constrained, 'base', shipped_support_kind, &
                    &atomic_prior=atomic_prior_provenance())
            else
                call write_support_provenance(fname_vol, l_shipped_support_constrained, 'base', shipped_support_kind)
            endif
            ! beside a reference on another window: the average on the sphere, the source of a later display
            fname_sphere_avg = add2fbody(fname_vol, MRC_EXT, SPHERE_AVG_SUFFIX)
            if( l_shipped_support_constrained .and. sphere_avg%exists() )then
                call sphere_avg%write(fname_sphere_avg, del_if_exists=.true.)
            else
                call del_file(fname_sphere_avg)
            endif
            time_map_output = time_map_output + real(toc(t_state_phase),dp)
            if( params%l_nonuniform )then
                ! NU competition: the bank from the current base pair, the ML pair as the
                ! auxiliary member
                t_state_phase = tic()
                eonames(1) = fname_even
                eonames(2) = fname_odd
                ! Density also uses a bootstrap replay window. Evidence calibration uses the base solve window.
                nullify(nu_density_window)
                if( l_base_support_constrained .or. (params%automsk == 'density' .and. l_state_support) ) &
                    &nu_density_window => state_support_msk
                call mem_report('assembly.nu.begin', boundary=.true.)
                call nonuniform_filter_state(params, state, prior_free_even, prior_free_odd, &
                    &regularized_even, regularized_odd, nu_aux_member(params), &
                    &res0143s(state), fname_vol, eonames, align_lps(state), timings=bt%nu, density_window=nu_density_window)
                call mem_report('assembly.nu.end', boundary=.true.)
                time_nu_filter = real(toc(t_state_phase),dp)
            endif
            ! A final keeps the last matching envelope for inspection at its refinement sampling.
            if( L_BENCH_GLOB ) t_extra = tic()
            if( .not. l_final_halfmaps .and. params%automsk /= 'nu' ) call del_file(refine3D_nu_envmask_fname(state))
            if( certify_curve .and. align_lps(state) > TINY ) &
                &call certify_spherical_fsc(fname_fsc,state,params%box_crop,params%smpd_crop,params%mskdiam, &
                    &params%which_iter,params%msk_crop,hm_diag%fsc_mask,align_lps(state))
            call hm_diag%kill
            if( L_BENCH_GLOB )then
                bt%rt_fsc = bt%rt_fsc + toc(t_extra)
                t_extra   = tic()
            endif
            eonames(1) = fname_even
            eonames(2) = fname_odd
            if( l_final_halfmaps ) call remove_iteration_nu_products()
            call publish_reference_set(params, build%spproj, build%spproj_field, state, fname_vol, &
                &eonames, fname_fsc, align_lps(state))
            if( L_BENCH_GLOB )then
                bt%rt_refset = bt%rt_refset + toc(t_extra)
                t_extra      = tic()
            endif
            if( l_display )then
                if( l_final_halfmaps )then
                    call write_final_state_displays()
                else if( sphere_avg%exists() )then
                    ! no mask and no low-pass companion; no mirror in a refinement iteration
                    call write_state_display(display_stem, sphere_avg, params, cline, state, .not. l_refinement .and. &
                        &(.not. cline%defined('mirr') .or. params%mirr /= 'no'), .false., .false., fsc)
                else
                    write(logfhandle,'(A)') log_item('POSTPROCESS', 'state '//int2str(state)//': no display, the '//&
                        &trim(base_support_kind)//' window was solved without a pair on the sphere')
                endif
            endif
            if( L_BENCH_GLOB )then
                bt%rt_display = bt%rt_display + toc(t_extra)
                t_extra       = tic()
            endif
            ! the record binds the products above: staged last
            if( l_final_halfmaps )then
                call final_meas%stage(fname_vol, merged)
                call final_meas%kill
            endif
            if( L_BENCH_GLOB )then
                bt%rt_final_measure = bt%rt_final_measure + toc(t_extra)
                t_extra             = tic()
            endif
            if( l_correct_fsc )then
                call write_output_diagnostics(state, 'distributed', time_map_output, time_fsc_output, time_nu_filter, &
                    &fsc_mask_here, raw_res0143_here, res0143s(state), time_fsc_correct)
            else
                call write_output_diagnostics(state, 'distributed', time_map_output, time_fsc_output, time_nu_filter)
            endif
            if( L_BENCH_GLOB )then
                bt%rt_out_diag    = bt%rt_out_diag   + toc(t_extra)
                bt%rt_map_output  = bt%rt_map_output + time_map_output
                bt%rt_fsc         = bt%rt_fsc        + time_fsc_output
                bt%rt_nu_filter   = bt%rt_nu_filter  + time_nu_filter
                bt%nstates_solved = bt%nstates_solved + 1
                t_extra           = tic()
            endif
            params%vols(state)      = fname_vol
            params%vols_even(state) = fname_even
            params%vols_odd(state)  = fname_odd
            call cline%set('vol'//int2str(state), fname_vol)
            state_written(state) = .true.
            call prior_free_even%kill
            call prior_free_odd%kill
            call sphere_avg%kill
            call fname_sphere_avg%kill
            call atm_even%kill
            call atm_odd%kill
            call atm_res%kill
            call atm_prior%kill
            if( allocated(atm_c) ) deallocate(atm_c)
            if( params%l_ml_reg )then
                call regularized_even%kill
                call regularized_odd%kill
            endif
            call fname_even_unfil%kill
            call fname_odd_unfil%kill
            call merged%kill
            call fname_even%kill
            call fname_odd%kill
            call fname_vol%kill
            call fname_fsc%kill
            if( allocated(fsc) ) deallocate(fsc)
            if( L_BENCH_GLOB ) bt%rt_state_close = bt%rt_state_close + toc(t_extra)
        enddo
        if( present(nu_align_lps) ) nu_align_lps = align_lps
        if( .not. any(state_written .or. state_carried) ) THROW_HARD('distributed PCG produced no populated states')
        if( L_BENCH_GLOB ) t_bench = tic()
        if( params%nstates == 1 )then
            call build%spproj_field%set_all2single('res',   res0143s(1))
            call build%spproj_field%set_all2single('res05', res05s(1))
            call build%spproj_field%set_all2single('cfar',  cfars(1))
        else
            do iptcl = 1, build%spproj_field%get_noris()
                istate = build%spproj_field%get_state(iptcl)
                if( istate > 0 .and. istate <= params%nstates )then
                    if( state_written(istate) )then
                        call build%spproj_field%set(iptcl, 'res',   res0143s(istate))
                        call build%spproj_field%set(iptcl, 'res05', res05s(istate))
                        call build%spproj_field%set(iptcl, 'cfar',  cfars(istate))
                    endif
                endif
            enddo
        endif
        call build%spproj%write_segment_inside(params%oritype, params%projfile)
        if( L_BENCH_GLOB )then
            bt%rt_proj_write = toc(t_bench)
            t_bench = tic()
        endif
        ! raw artifacts are deleted as they are reduced; this removes those of states that were not
        do state = 1, params%nstates
            do eo = 0, 1
                if( l_final_halfmaps ) call del_file(final_raw_file(state,merge('odd ', 'even', eo == 1)))
                do part = 1, params%nparts
                    raw_fname = refine3D_rec_raw_accum_fname(state, part, params%numlen, &
                        &merge('odd ', 'even', eo == 1))
                    call del_file(raw_fname)
                enddo
            enddo
        enddo
        ! the trailing chain pair outlives a reconstruction without trailing (the final one): a continuation
        ! reuses it, and its manifest discards it when it no longer matches
        call raw_fname%kill
        call state_support_msk%kill_bimg
        call wset%kill
        call frozen_ctx%kill
        call carry_ctx%kill
        ! operators a skipped state kept for its regularized pair
        call even_job%recop%kill
        call odd_job%recop%kill
        deallocate(res0143s, res05s, cfars, state_written, state_carried, state_empty, realized_fractions, update_weights,&
            &align_lps)
        deallocate(chain_weights, current_scales)
        if( allocated(nrep) ) deallocate(nrep, nsmp)
        !$ call omp_set_num_threads(params%nthr)
        if( L_BENCH_GLOB ) bt%rt_cleanup = toc(t_bench)
        if( allocated(device) ) call device%kill()
        call rec_budget%kill
        if( mem_monitor_is_enabled() ) write(logfhandle,'(A,I0,A,I0,A,I0,A,I0)') &
            &'>>> PCG ALLOCATOR PEAK iter=', params%which_iter, ' box=', params%box_crop, &
            &' allocator_peak_bytes=', rec_traffic%peak_bytes(), ' cache_bytes=', rec_traffic%cache_bytes()
        bt%allocator_peak_bytes  = rec_traffic%peak_bytes()
        bt%allocator_cache_bytes = rec_traffic%cache_bytes()
        bench = bt

    contains

        ! A particle final's displays from the inputs its record binds, under the final stem;
        ! their B goes to the record
        subroutine write_final_state_displays()
            use simple_vol_pproc_policy, only: write_final_displays
            type(image)  :: e, o
            type(string) :: source
            real         :: b, fit_from, fit_to, mskdiam
            call final_meas%display_inputs(e, o, mskdiam)
            call write_final_displays(string(FINAL_STATE_FBODY//int2str_pad(state,2)), e, o, mskdiam, &
                &fsc, cline%defined('bfac'), params%bfac, .not. cline%defined('mirr') .or. params%mirr /= 'no', &
                &b, source, fit_from, fit_to)
            call final_meas%set_display(b, source, fit_from, fit_to)
            call e%kill
            call o%kill
        end subroutine write_final_state_displays

        ! A particle final: the full-box pair from the base reduction's snapshot, M and the four
        ! curves of the full-box pair, the window (the support, or the sphere), then the base pair from the same
        ! snapshot on that window. No particle is read again.
        subroutine solve_final_pairs()
            use simple_final_halfmaps, only: read_final_nu_envelope
            type(image)             :: full_even, full_odd, avg, support, nu_mask
            type(string)            :: nu_source
            character(len=16)       :: support_origin
            integer(timer_int_kind) :: t_measure
            integer                 :: ne, no
            logical                 :: l_nu
            call reduce_solve_state_pair(state, full_even, full_odd, ne, no, 'fullbox')
            if( ne /= n_even .or. no /= n_odd ) THROW_HARD('full-box final pair populations differ from the reduction')
            if( L_BENCH_GLOB ) t_measure = tic()
            call avg%copy(full_even)
            call avg%add(full_odd)
            call avg%mul(0.5)
            call build_final_mask(params, avg, support, support_origin)
            call avg%kill
            ! under automsk=nu the FSC is measured in the last refinement's nu envelope; PCG keeps the density support
            l_nu = .false.
            if( trim(params%automsk) == 'nu' .and. trim(support_origin) /= 'explicit' ) &
                &call read_final_nu_envelope(state, params%box_crop, params%smpd_crop, nu_mask, nu_source, l_nu)
            if( l_nu )then
                call final_meas%measure(params, state, full_even, full_odd, nu_mask, 'nu_envelope', support=support, &
                    &support_origin=support_origin, mask_source=nu_source%to_char())
            else
                if( trim(params%automsk) == 'nu' ) write(logfhandle,'(A)') log_item('FINAL MASK', 'state '// &
                    &int2str(state)//': no nu envelope of the last refinement; the FSC is measured in the '// &
                    &trim(support_origin)//' mask')
                call final_meas%measure(params, state, full_even, full_odd, support, support_origin)
            endif
            call full_even%kill
            call full_odd%kill
            call support%kill
            call nu_mask%kill
            call state_support_msk%kill_bimg
            if( final_window_on_mask(params%automsk, final_meas%get_support_origin(), final_meas%has_support()) )then
                call final_meas%get_support(state_support_msk)
                l_state_support    = .true.
                state_support_kind = 'density'
                if( trim(final_meas%get_support_origin()) == 'explicit' ) state_support_kind = 'explicit'
            else
                l_state_support    = .false.
                state_support_kind = 'sphere'
            endif
            l_base_support_constrained = l_state_support
            base_support_kind = state_support_kind
            write(logfhandle,'(A)') log_item('FINAL PCG SUPPORT', 'state '//int2str(state)//', '// &
                &trim(state_support_kind)//' window for the base and regularized pairs')
            if( L_BENCH_GLOB ) bt%rt_final_measure = bt%rt_final_measure + toc(t_measure)
            call reduce_solve_state_pair(state, prior_free_even, prior_free_odd, n_even, n_odd, 'base', &
                &atm_even=atm_even, atm_odd=atm_odd)
            call del_file(final_raw_file(state,'even'))
            call del_file(final_raw_file(state,'odd'))
        end subroutine solve_final_pairs

        ! A final runs no NU filter: the NU references and cutoff map the last iteration left beside
        ! the state's maps would otherwise pass for the final's
        subroutine remove_iteration_nu_products()
            type(string) :: stale(4)
            integer      :: i
            stale(1) = add2fbody(fname_vol,  MRC_EXT, NUFILT_SUFFIX)
            stale(2) = add2fbody(fname_even, MRC_EXT, NUFILT_SUFFIX)
            stale(3) = add2fbody(fname_odd,  MRC_EXT, NUFILT_SUFFIX)
            stale(4) = add2fbody(fname_vol,  MRC_EXT, NULOCRES_SUFFIX)
            do i = 1,size(stale)
                if( file_exists(stale(i)) ) call del_file(stale(i))
            enddo
        end subroutine remove_iteration_nu_products

        function final_raw_file(s,half) result(fname)
            integer,          intent(in) :: s
            character(len=*), intent(in) :: half
            type(string) :: fname
            fname = refine3D_state_vol_fbody(s)//'_final_'//trim(half)//'.raw'
        end function final_raw_file

        ! the state's chain pair, held by the run's store (dropped there when it no longer matches) or on disk, where
        ! a pair of another identity is discarded; chain_gen_prev becomes the held pair's generation
        subroutine find_chain_pair( state_here, l_even_here, l_odd_here )
            integer, intent(in)  :: state_here
            logical, intent(out) :: l_even_here, l_odd_here
            type(string) :: fname
            l_chain_in_store = .false.
            if( l_store )then
                if( trail_store%holds(state_here) )then
                    if( trail_store%compatible(state_here, params%box_crop, params%smpd_crop, chain_provenance, wset_id, &
                        &params%nstates) )then
                        l_chain_in_store = .true.
                        chain_gen_prev   = trail_store%get_gen(state_here)
                    else
                        call trail_store%drop(state_here)
                        write(logfhandle,'(A)') log_item('PCG', 'state '//int2str(state_here)//&
                            &', stale trailing chain discarded (geometry or identity change); re-seeding from the current sample')
                    endif
                endif
            endif
            if( l_chain_in_store )then
                l_even_here = .true.
                l_odd_here  = .true.
                return
            endif
            call discard_stale_trail_chain_pair(state_here)
            fname       = refine3D_rec_trail_accum_fname(state_here, 'even')
            l_even_here = file_exists(fname)
            fname       = refine3D_rec_trail_accum_fname(state_here, 'odd')
            l_odd_here  = file_exists(fname)
            call fname%kill
        end subroutine find_chain_pair

        ! Population-rule weights of one state's chain pair. The chain's represented
        ! population M(s) is read from the pair's manifest (a mass under a state
        ! weight set); with N(s) active
        ! updated rows and n(s) in the current sample, current *= s = u/f and
        ! chain *= w = (1-u)*N/M, so the blended mass is N whatever joined or left
        ! the state, and the current-map coefficient stays u. With N = M this is
        ! the former chain weight 1 - u.
        subroutine set_chain_blend_weights( state_here )
            integer, intent(in) :: state_here
            type(trail_chain_manifest) :: man
            type(string)               :: manifest
            real                       :: mnew, mrep
            integer                    :: status, nnew
            ! M: the mass the chain pair represents, held with the pair or read from its manifest (validated by
            ! discard_stale_trail_chain_pair)
            if( l_chain_in_store )then
                mrep = trail_store%get_mrep(state_here)
            else
                manifest = refine3D_rec_trail_manifest_fname(state_here)
                call man%read(manifest, status)
                if( status /= TRAIL_MANIFEST_OK ) THROW_HARD('unreadable PCG trailing chain manifest')
                mrep = man%get_mrep()
                call man%kill
                call manifest%kill
            endif
            call population_blend_weights(rnrep(state_here), rnsmp(state_here), mrep, &
                &current_scales(state_here), chain_weights(state_here), mnew, ufrac=update_weights(state_here))
            nnew = count_first_time(state_here)
            write(logfhandle,'(A)') log_item('PCG TRAIL BLEND', 'state '//int2str(state_here)//', '//&
                &fmt_dec(rnsmp(state_here), 0)//' of '//fmt_dec(rnrep(state_here), 0)//' sampled (U '//&
                &fmt_dec(update_weights(state_here), 4)//', '//int2str(nnew)//' first-time), chain mass '//&
                &fmt_dec(mrep, 0)//' weight '//fmt_dec(chain_weights(state_here), 4)//', current scale '//&
                &fmt_dec(current_scales(state_here), 4))
        end subroutine set_chain_blend_weights

        ! first-time rows (updatecnt = 1) of the current sample of a state
        integer function count_first_time( state_here ) result( nnew )
            integer, intent(in) :: state_here
            integer :: p, sample_ind
            sample_ind = 0
            do p = 1, build%spproj_field%get_noris()
                sample_ind = max(sample_ind, build%spproj_field%get_sampled(p))
            enddo
            nnew = 0
            do p = 1, build%spproj_field%get_noris()
                if( build%spproj_field%get_state(p) /= state_here ) cycle
                if( build%spproj_field%get_sampled(p) /= sample_ind ) cycle
                if( build%spproj_field%get_updatecnt(p) == 1 ) nnew = nnew + 1
            enddo
        end function count_first_time

        ! Discard a chain pair of another identity: provenance, field of view, a
        ! larger crop than the current, or an unreadable or old format; constant-
        ! FOV crop growth is not stale (zero-extension on read). Both halves go
        ! together; the caller re-seeds the chain from the current sample.
        subroutine discard_stale_trail_chain_pair( state_here )
            integer, intent(in) :: state_here
            type(string) :: even_fname, odd_fname
            logical      :: l_even_here, l_odd_here, l_stale
            even_fname  = refine3D_rec_trail_accum_fname(state_here, 'even')
            odd_fname   = refine3D_rec_trail_accum_fname(state_here, 'odd')
            l_even_here = file_exists(even_fname)
            l_odd_here  = file_exists(odd_fname)
            l_stale     = .false.
            if( l_even_here ) l_stale = .not. rec_raw_accum_compatible(even_fname, &
                &params%box_crop, params%smpd_crop, chain_provenance)
            if( .not. l_stale .and. l_odd_here ) l_stale = .not. rec_raw_accum_compatible(odd_fname, &
                &params%box_crop, params%smpd_crop, chain_provenance)
            ! the manifest publishes the pair: missing, unreadable, of another weight set or of other sizes = stale
            if( .not. l_stale .and. (l_even_here .or. l_odd_here) ) l_stale = .not. chain_manifest_valid(state_here)
            if( l_stale )then
                if( l_even_here ) call del_file(even_fname)
                if( l_odd_here  ) call del_file(odd_fname)
                even_fname = refine3D_rec_trail_manifest_fname(state_here)
                call del_file(even_fname)
                write(logfhandle,'(A)') log_item('PCG', 'state '//int2str(state_here)//&
                    &', stale trailing chain discarded (geometry or identity change); re-seeding from the current sample')
            endif
            call even_fname%kill
            call odd_fname%kill
        end subroutine discard_stale_trail_chain_pair

        ! The states without particles in this iteration (no particle in the raw accumulator headers
        ! of any part, either half) while another state has some. None in a single-state run or a
        ! state= run.
        subroutine find_empty_states( l_empty )
            logical, allocatable, intent(out) :: l_empty(:)
            integer            :: nptcls_state(params%nstates), istate_here, part_here, eo_here, status
            integer            :: hstate, heo, hpart, hnparts, hnptcls, hbox
            real               :: hsmpd
            character(len=256) :: hprov
            type(string)       :: fname
            allocate(l_empty(params%nstates), source=.false.)
            if( params%nstates <= 1 .or. params%l_state_defined ) return
            ! every inherited state of an add-on run carries its frozen term: never dropped
            if( l_frozen_rec ) return
            nptcls_state = 0
            do istate_here = 1, params%nstates
                do eo_here = 0, 1
                    do part_here = 1, params%nparts
                        fname = refine3D_rec_raw_accum_fname(istate_here, part_here, params%numlen, &
                            &merge('odd ', 'even', eo_here == 1))
                        call read_rec_raw_accum_header(fname, hstate, heo, hpart, hnparts, hnptcls, hbox, hsmpd, &
                            &hprov, status)
                        if( status == 0 ) nptcls_state(istate_here) = nptcls_state(istate_here) + max(0, hnptcls)
                    enddo
                enddo
            enddo
            call fname%kill
            if( .not. any(nptcls_state > 0) ) return
            l_empty = nptcls_state == 0
        end subroutine find_empty_states

        ! the shipped volume and half maps a carried-forward state keeps on disk
        logical function previous_state_maps_exist( state_here ) result( l_exists )
            integer, intent(in) :: state_here
            l_exists = file_exists(refine3D_state_vol_fname(state_here)) .and. &
                &file_exists(refine3D_state_halfvol_fname(state_here, 'even')) .and. &
                &file_exists(refine3D_state_halfvol_fname(state_here, 'odd')) .and. &
                &file_exists(refine3D_fsc_fname(state_here))
        end function previous_state_maps_exist

        ! contributors of the full population of a state half (the rows a chain represents)
        integer function count_full_state_half( state_here, eo_here ) result(n)
            integer, intent(in) :: state_here, eo_here
            real(dp) :: mass
            call full_state_half(state_here, eo_here, n, mass)
        end function count_full_state_half

        ! contributors and applied mass of the full population of a state half: the rows of the half with
        ! the state (label, or a member of the weight set), updated once any row was updated
        subroutine full_state_half( state_here, eo_here, n, mass )
            integer,  intent(in)  :: state_here, eo_here
            integer,  intent(out) :: n
            real(dp), intent(out) :: mass
            integer, allocatable :: rows(:), members(:)
            real,    allocatable :: wmem(:)
            logical, allocatable :: l_row(:)
            integer :: p
            n    = 0
            mass = 0.0_dp
            if( l_weighted )then
                allocate(l_row(params%fromp:params%top), source=.false.)
                do p = params%fromp, params%top
                    if( build%spproj_field%get_state(p) <= 0 ) cycle
                    if( l_has_updates .and. build%spproj_field%get_updatecnt(p) < 1 ) cycle
                    if( build%spproj_field%get_half(p) /= eo_here ) cycle
                    l_row(p) = .true.
                enddo
                rows = pack([(p, p = params%fromp, params%top)], l_row)
                call wset%get_members(state_here, rows, members, wmem)
                n    = size(members)
                mass = sum(real(wmem,dp))
                deallocate(rows, members, wmem, l_row)
                return
            endif
            do p = params%fromp, params%top
                if( build%spproj_field%get_state(p) /= state_here ) cycle
                if( l_has_updates .and. build%spproj_field%get_updatecnt(p) < 1 ) cycle
                if( build%spproj_field%get_half(p) /= eo_here ) cycle
                n = n + 1
            enddo
            mass = real(n, dp)
        end subroutine full_state_half

        ! write one half of the chain pair at the full population's contributors and mass; the first half
        ! deletes the pair's manifest so an interrupted write never validates
        subroutine write_chain_half( recop, fname, state_here, eo_here )
            class(reconstructor), intent(inout) :: recop
            class(string),        intent(in)    :: fname
            integer,              intent(in)    :: state_here, eo_here
            type(string) :: manifest
            integer      :: n
            real(dp)     :: mass
            if( .not. any(chain_written) )then
                manifest = refine3D_rec_trail_manifest_fname(state_here)
                call del_file(manifest)
                call manifest%kill
            endif
            call full_state_half(state_here, eo_here, n, mass)
            if( l_store )then
                call trail_store%put_half(state_here, eo_here, recop, n, mass, wset_id, chain_provenance)
            else
                call recop%write_raw_accum(fname, state_here, eo_here, 1, 1, n, chain_provenance, mass=mass, wset_id=wset_id)
            endif
            chain_written(eo_here+1) = .true.
            chain_contrib(eo_here+1) = n
            chain_mass(eo_here+1)    = mass
        end subroutine write_chain_half

        ! publish the chain pair of a state: represented mass, contributors, identity and component sizes
        subroutine write_chain_manifest( state_here )
            integer, intent(in) :: state_here
            type(trail_chain_manifest) :: man
            type(provenance_stamp)     :: stamp
            type(string)               :: manifest, half_fname, files(3)
            integer(int64)             :: sizes(4)
            integer                    :: io_stat, gen
            integer(timer_int_kind)    :: t_manifest
            if( L_BENCH_GLOB ) t_manifest = tic()
            if( l_store )then
                ! the run's end writes the pair, this manifest and this record from the store
                call stamp_reuse_provenance(params, build%spproj, build%spproj_field, 'chain', stamp)
                call trail_store%publish(state_here, chain_gen_prev + 1, params%box_crop, params%smpd_crop, &
                    &build%spproj_field%get_noris(), params%nstates, real(sum(chain_mass)), sum(chain_contrib), wset_id, &
                    &stamp)
                call stamp%kill
                if( L_BENCH_GLOB ) bt%rt_chain = bt%rt_chain + toc(t_manifest)
                return
            endif
            sizes = 0_int64
            half_fname = refine3D_rec_trail_accum_fname(state_here, 'even')
            inquire(file=half_fname%to_char(), size=sizes(1))
            half_fname = refine3D_rec_trail_accum_fname(state_here, 'odd')
            inquire(file=half_fname%to_char(), size=sizes(2))
            call half_fname%kill
            manifest = refine3D_rec_trail_manifest_fname(state_here)
            gen = chain_gen_prev + 1
            call man%new(params%box_crop, params%smpd_crop, build%spproj_field%get_noris(), params%nstates, state_here, &
                &gen, sizes, real(sum(chain_mass)), sum(chain_contrib), wset_id)
            call man%write(manifest, io_stat)
            if( io_stat /= 0 ) THROW_WARN('failed to write the PCG trailing chain manifest; the chain will be re-seeded')
            if( io_stat == 0 )then
                files(1) = manifest
                files(2) = refine3D_rec_trail_accum_fname(state_here, 'even')
                files(3) = refine3D_rec_trail_accum_fname(state_here, 'odd')
                call publish_reuse_provenance(params, build%spproj, build%spproj_field, 'chain', manifest, files)
            endif
            call man%kill
            call manifest%kill
            if( L_BENCH_GLOB ) bt%rt_chain = bt%rt_chain + toc(t_manifest)
        end subroutine write_chain_manifest

        ! the pair's manifest exists, parses, belongs to this weight set and state layout, and matches both sizes
        logical function chain_manifest_valid( state_here ) result( l_valid )
            integer, intent(in) :: state_here
            type(trail_chain_manifest) :: man
            type(string)               :: manifest, half_fname
            integer(int64)             :: sz_even, sz_odd
            integer                    :: status
            l_valid  = .false.
            manifest = refine3D_rec_trail_manifest_fname(state_here)
            call man%read(manifest, status)
            call manifest%kill
            if( status /= TRAIL_MANIFEST_OK ) return
            sz_even = -1_int64
            sz_odd  = -1_int64
            half_fname = refine3D_rec_trail_accum_fname(state_here, 'even')
            if( file_exists(half_fname) ) inquire(file=half_fname%to_char(), size=sz_even)
            half_fname = refine3D_rec_trail_accum_fname(state_here, 'odd')
            if( file_exists(half_fname) ) inquire(file=half_fname%to_char(), size=sz_odd)
            call half_fname%kill
            l_valid = all(man%get_wset_id() == wset_id) .and. man%get_state() == state_here .and. &
                &man%get_nstates() == params%nstates .and. man%get_size(1) == sz_even .and. man%get_size(2) == sz_odd
            ! a blended chain continues the generation count of the chain it replaces; a re-seed restarts at one
            if( l_valid ) chain_gen_prev = man%get_gen()
            call man%kill
        end function chain_manifest_valid

        ! atm_prior=yes, between the prior-free base solve and its re-solve: the model of pdbfile on the solve support,
        ! its kernel width fitted on the merged base map (or bfac_data), the strength from the base pair's moments (or
        ! lambda_atm), amplitudes fitted per half through that half's operator, then the prior on both operators
        subroutine prepare_atomic_prior_on_pair( state_here )
            integer, intent(in) :: state_here
            real, allocatable :: pos(:,:), supp(:,:,:), xb(:,:,:), model_map(:,:,:)
            real, allocatable :: atom_bfac(:), atom_occ(:), atom_prior_intensity(:), t_shells(:)
            type(atoms)                  :: model
            type(rec_atomic_prior_stats) :: astats
            real                         :: bdata, lambda_rel_est, shift_a, t_ds
            integer                      :: i, nsh
            logical                      :: l_widths, l_fitted_model
            call model%new(params%pdbfile)
            if( model%get_n() < 1 ) THROW_HARD('the atom model pdbfile holds no atoms; atm_prior')
            ! PDB A = 0-based native voxel * smpd; the crop keeps the box centre and the field of view
            shift_a = real(params%box/2) * params%smpd
            allocate(pos(3,model%get_n()))
            do i = 1, model%get_n()
                pos(:,i) = (model%get_coord(i) - shift_a) / params%smpd_crop + real(params%box_crop/2 + 1)
            end do
            call read_species_prior_fields(model%get_n(), atom_bfac, atom_occ, atom_prior_intensity, l_widths, l_fitted_model)
            if( l_widths ) call read_model_transfer(t_ds, t_shells)
            call model%kill
            call even_job%recop%get_solve_support(supp)
            if( l_fitted_model )then
                call atm_prior%new(params%box_crop, params%smpd_crop, pos, supp, bfacs=atom_bfac, t_ds=t_ds,&
                    &t_shells=t_shells, occupancies=atom_occ, intensities=atom_prior_intensity)
            elseif( l_widths )then
                call atm_prior%new(params%box_crop, params%smpd_crop, pos, supp, bfacs=atom_bfac, t_ds=t_ds,&
                    &t_shells=t_shells)
            else
                call atm_prior%new(params%box_crop, params%smpd_crop, pos, supp)
            endif
            deallocate(pos, supp)
            xb  = 0.5 * (even_job%x + odd_job%x)
            nsh = 0
            if( l_widths )then
                bdata = 0.
            elseif( params%l_bfac_data_fit )then
                call atm_prior%fit_width(xb, bdata, nsh)
            else
                bdata = params%bfac_data
            endif
            if( .not. l_widths )then
                if( bdata > 0. ) call atm_prior%build(atm_prior%get_bfac_min() + bdata)
            endif
            lambda_rel_est = atm_prior%estimate_lambda(xb, even_job%x, odd_job%x)
            atm_lambda_rel = lambda_rel_est
            if( params%lambda_atm > 0. ) atm_lambda_rel = params%lambda_atm
            astats = atm_prior%get_stats()
            write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', 'state '//int2str(state_here)//', '//&
                &int2str(astats%natoms)//' of '//int2str(astats%natoms_in)//' atoms ('//int2str(astats%ndup)//&
                &' duplicates, '//int2str(astats%noutside)//' off the support)')
            if( astats%fitted_model )then
                write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', 'fitted B min/mean/max '//&
                    &fmt_dec(astats%bfac_model_min, 3)//' '//fmt_dec(astats%bfac_model_mean, 3)//' '//&
                    &fmt_dec(astats%bfac_model_max, 3)//' A^2, mean occupancy '//fmt_dec(astats%occupancy_mean, 4)//&
                    &', mean posterior intensity '//fmt_sci(astats%intensity_mean, 3))
            elseif( astats%atom_widths )then
                write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', 'per-atom B min/mean/max '//&
                    &fmt_dec(astats%bfac_model_min, 3)//' '//fmt_dec(astats%bfac_model_mean, 3)//' '//&
                    &fmt_dec(astats%bfac_model_max, 3)//' A^2 through the measured transfer (reach '//&
                    &fmt_dec(astats%foot_reach, 2)//' A, footprint radius '//int2str(astats%foot_rad)//'), amplitudes free')
            else
                write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', 'B_min '//fmt_dec(astats%bfac_min, 3)//&
                    &' A^2 + B_data '//fmt_dec(astats%bfac_data, 3)//' A^2 (fit over '//int2str(nsh)//&
                    &' shells), sigma '//fmt_dec(astats%sigma_vox, 3)//' voxels, footprint radius '//&
                    &int2str(astats%foot_rad))
            endif
            write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', 'N S E C^2 '//fmt_sci(astats%noise, 3)//' '//&
                &fmt_sci(astats%signal, 3)//' '//fmt_sci(astats%explained, 3)//' '//fmt_dec(astats%c2, 4)//&
                &' -> lambda_rel estimate '//fmt_dec(astats%lambda_rel_est, 5)//' (merged-map ratio '//&
                &fmt_dec(astats%lambda_rel_merged, 5)//')')
            ! amplitudes per half through its own operator, before the prior is attached (it vanishes on span(G))
            allocate(atm_c(atm_prior%get_natoms(),2), source=0._dp)
            call run_half_pair(fit_prior=atm_prior)
            if( atm_prior%uses_fitted_model() )then
                model_map = atm_prior%project(xb)
            else
                model_map = 0.5 * (even_job%recop%atomic_model_map(atm_prior, atm_c(:,1)) + &
                    &odd_job%recop%atomic_model_map(atm_prior, atm_c(:,2)))
            endif
            call atm_res%new([params%box_crop,params%box_crop,params%box_crop], params%smpd_crop)
            call atm_res%set_rmat(xb - model_map, .false.)
            deallocate(xb, model_map)
            write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', 'free amplitudes fitted for diagnostics, even '//&
                &int2str(atm_amp_nits(1))//' iterations (residual '//fmt_sci(atm_amp_rres(1), 3)//'), odd '//&
                &int2str(atm_amp_nits(2))//' iterations (residual '//fmt_sci(atm_amp_rres(2), 3)//')')
            call even_job%recop%set_atomic_prior(atm_prior, atm_lambda_rel)
            call odd_job%recop%set_atomic_prior(atm_prior, atm_lambda_rel)
            atm_lambda_abs = [even_job%recop%get_atomic_lambda(), odd_job%recop%get_atomic_lambda()]
            write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', 'lambda_rel '//fmt_dec(atm_lambda_rel, 5)//&
                &', lambda_A even/odd '//fmt_sci(atm_lambda_abs(1), 3)//' '//fmt_sci(atm_lambda_abs(2), 3)//&
                &', realspace diagonal even/odd '//fmt_sci(even_job%recop%get_realspace_diagonal(), 3)//' '//&
                &fmt_sci(odd_job%recop%get_realspace_diagonal(), 3))
        end subroutine prepare_atomic_prior_on_pair

        ! The per-atom table beside the PDB carries the density model of detect_atoms: for
        ! <fbody>_ATMS.pdb it is <fbody>_atoms.csv, whose widths (BFAC) shape the kernels while the amplitudes stay
        ! free (the loop's prior); for <fbody>_species.pdb it is
        ! <fbody>_species.csv, whose species-posterior intensity (POSTERIOR_INTENSITY) with BFAC and OCCUPANCY fixes
        ! the fitted model up to one scale. Columns are found by name; a PDB without a table keeps the position-only
        ! prior at one width
        subroutine read_species_prior_fields( natoms, bfacs, occupancies, prior_intensities, found_widths, found_model )
            integer,           intent(in)  :: natoms
            real, allocatable, intent(out) :: bfacs(:), occupancies(:), prior_intensities(:)
            logical,           intent(out) :: found_widths, found_model
            character(len=*), parameter   :: ATMS_TAG = '_ATMS'
            character(len=:), allocatable :: stem
            type(string)              :: csvfile, stem_str
            character(len=LONGSTRLEN) :: line
            integer                   :: funit, io_stat, i, ncol, col_b, col_int, col_occ, nzero, lstem
            found_widths = .false.
            found_model  = .false.
            stem_str = get_fbody(params%pdbfile, 'pdb')
            stem     = stem_str%to_char()
            lstem    = len(stem)
            csvfile = string(stem//'.csv')
            if( .not. file_exists(csvfile) )then
                if( lstem > len(ATMS_TAG) )then
                    if( stem(lstem-len(ATMS_TAG)+1:) == ATMS_TAG ) csvfile = string(stem(:lstem-len(ATMS_TAG))//'_atoms.csv')
                endif
            endif
            if( .not. file_exists(csvfile) ) return
            call fopen(funit, file=csvfile, status='old', action='read', iostat=io_stat)
            call fileiochk('atomic prior opening fitted model table '//csvfile%to_char(), io_stat)
            read(funit,'(A)',iostat=io_stat) line
            call fileiochk('atomic prior reading fitted model table header', io_stat)
            ncol    = nfields(line)
            col_b   = column_of(line, 'BFAC')
            col_int = column_of(line, 'POSTERIOR_INTENSITY')
            col_occ = column_of(line, 'OCCUPANCY')
            if( col_b == 0 )then
                call fclose(funit)
                return
            endif
            allocate(bfacs(natoms), occupancies(natoms), prior_intensities(natoms), source=1.)
            nzero = 0
            do i = 1, natoms
                read(funit,'(A)',iostat=io_stat) line
                call fileiochk('atomic prior reading fitted model table row '//int2str(i)//' of '//csvfile%to_char(), io_stat)
                if( nfields(line) /= ncol ) THROW_HARD('fitted model table row '//int2str(i)//' has not the header''s columns; atomic prior')
                bfacs(i) = field_value(line, col_b)
                if( col_occ > 0 ) occupancies(i) = field_value(line, col_occ)
                if( col_int > 0 )then
                    prior_intensities(i) = field_value(line, col_int)
                    ! an atom fitted to zero intensity keeps its kernel at vanishing weight rather than stopping the solve
                    if( .not. prior_intensities(i) > 0. )then
                        prior_intensities(i) = TINY
                        nzero = nzero + 1
                    endif
                endif
            enddo
            read(funit,'(A)',iostat=io_stat) line
            if( io_stat == 0 ) THROW_HARD('fitted model table has more rows than its PDB; atomic prior')
            call fclose(funit)
            if( any(.not. ieee_is_finite(bfacs)) .or. any(.not. ieee_is_finite(occupancies)) .or. &
                &any(.not. ieee_is_finite(prior_intensities)) ) THROW_HARD('fitted atomic model fields must be finite')
            if( nzero > 0 ) write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', int2str(nzero)//&
                &' atoms of the table have zero fitted intensity')
            found_widths = .true.
            found_model  = col_int > 0
            if( found_model )then
                write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', 'fitted model read from '//csvfile%to_char())
            else
                write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', 'per-atom widths read from '//csvfile%to_char())
            endif
        end subroutine read_species_prior_fields

        ! the transfer the density model was fitted through: <fbody>_transfer.tsv beside <fbody>_ATMS.pdb or
        ! <fbody>_species.pdb
        subroutine read_model_transfer( ds, t )
            use simple_nano_density, only: read_transfer_tsv
            real,              intent(out) :: ds
            real, allocatable, intent(out) :: t(:)
            character(len=*), parameter   :: TAGS(2) = [character(len=8) :: '_ATMS', '_species']
            character(len=:), allocatable :: stem
            type(string) :: stem_str, tsvfile
            integer      :: it, lt
            stem_str = get_fbody(params%pdbfile, 'pdb')
            stem     = stem_str%to_char()
            do it = 1, size(TAGS)
                lt = len_trim(TAGS(it))
                if( len(stem) > lt )then
                    if( stem(len(stem)-lt+1:) == trim(TAGS(it)) )then
                        stem = stem(:len(stem)-lt)
                        exit
                    endif
                endif
            enddo
            tsvfile = string(stem//'_transfer.tsv')
            if( .not. file_exists(tsvfile) ) THROW_HARD('the transfer of the density model is missing beside pdbfile: '//tsvfile%to_char())
            call read_transfer_tsv(tsvfile, ds, t)
            write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', 'transfer read from '//tsvfile%to_char())
        end subroutine read_model_transfer

        integer function nfields( line )
            character(len=*), intent(in) :: line
            integer :: j
            nfields = 1
            do j = 1, len_trim(line)
                if( line(j:j) == ',' ) nfields = nfields + 1
            enddo
        end function nfields

        ! 1-based index of the comma-separated header field equal to name, 0 when absent
        integer function column_of( header, name )
            character(len=*), intent(in) :: header, name
            integer :: j, start, icol
            column_of = 0
            icol  = 1
            start = 1
            do j = 1, len_trim(header) + 1
                if( j > len_trim(header) .or. header(j:j) == ',' )then
                    if( trim(adjustl(header(start:j-1))) == name )then
                        column_of = icol
                        return
                    endif
                    icol  = icol + 1
                    start = j + 1
                endif
            enddo
        end function column_of

        ! the real value of comma-separated field icol of line
        real function field_value( line, icol )
            character(len=*), intent(in) :: line
            integer,          intent(in) :: icol
            integer :: j, start, jcol, io_stat
            field_value = 0.
            jcol  = 1
            start = 1
            do j = 1, len_trim(line) + 1
                if( j > len_trim(line) .or. line(j:j) == ',' )then
                    if( jcol == icol )then
                        read(line(start:j-1),*,iostat=io_stat) field_value
                        call fileiochk('atomic prior parsing fitted model table field '//int2str(icol), io_stat)
                        return
                    endif
                    jcol  = jcol + 1
                    start = j + 1
                endif
            enddo
            THROW_HARD('fitted model table field '//int2str(icol)//' is missing; atomic prior')
        end function field_value

        ! atm_prior=yes: the prior-free pair and its average under _base, the residual to the active atom model under _res, the
        ! sidecar _atmprior.txt; prior_free_even/prior_free_odd and merged still hold the base pair here
        subroutine write_atomic_prior_products( state_here )
            integer, intent(in) :: state_here
            type(rec_atomic_prior_stats) :: astats
            type(string)                 :: fname
            integer                      :: funit
            fname = add2fbody(refine3D_state_halfvol_fname(state_here, 'even'), MRC_EXT, '_base')
            call prior_free_even%write(fname, del_if_exists=.true.)
            fname = add2fbody(refine3D_state_halfvol_fname(state_here, 'odd'), MRC_EXT, '_base')
            call prior_free_odd%write(fname, del_if_exists=.true.)
            fname = add2fbody(refine3D_state_vol_fname(state_here), MRC_EXT, '_base')
            call merged%write(fname, del_if_exists=.true.)
            fname = add2fbody(refine3D_state_vol_fname(state_here), MRC_EXT, '_res')
            call atm_res%write(fname, del_if_exists=.true.)
            astats = atm_prior%get_stats()
            fname  = get_fbody(refine3D_state_vol_fname(state_here), 'mrc')//'_atmprior.txt'
            call fopen(funit, file=fname, status='replace', action='write')
            write(funit,'(A,A)')      'pdbfile=',            params%pdbfile%to_char()
            write(funit,'(A,I0)')     'natoms_in=',          astats%natoms_in
            write(funit,'(A,I0)')     'natoms=',             astats%natoms
            write(funit,'(A,I0)')     'natoms_duplicate=',   astats%ndup
            write(funit,'(A,I0)')     'natoms_off_support=', astats%noutside
            write(funit,'(A,I0)')     'support_voxels=',     astats%nsupport
            write(funit,'(A,F10.4)')  'bfac_min=',           astats%bfac_min
            write(funit,'(A,F10.4)')  'bfac_data=',          astats%bfac_data
            write(funit,'(A,L1)')     'bfac_data_fitted=',   params%l_bfac_data_fit .and. .not. astats%atom_widths
            write(funit,'(A,L1)')     'atom_widths=',        astats%atom_widths
            write(funit,'(A,L1)')     'fitted_model=',       astats%fitted_model
            write(funit,'(A,L1)')     'atom_transfer=',      astats%transfer
            write(funit,'(A,F10.4)')  'atom_reach=',         astats%foot_reach
            write(funit,'(A,F10.4)')  'bfac_model_min=',     astats%bfac_model_min
            write(funit,'(A,F10.4)')  'bfac_model_mean=',    astats%bfac_model_mean
            write(funit,'(A,F10.4)')  'bfac_model_max=',     astats%bfac_model_max
            write(funit,'(A,F10.6)')  'occupancy_mean=',     astats%occupancy_mean
            write(funit,'(A,ES14.6)') 'posterior_intensity_mean=', astats%intensity_mean
            write(funit,'(A,I0)')     'width_fit_shells=',   astats%nshells_fit
            write(funit,'(A,F10.4)')  'sigma_voxels=',       astats%sigma_vox
            write(funit,'(A,I0)')     'footprint_radius=',   astats%foot_rad
            write(funit,'(A,I0)')     'gram_nnz=',           astats%gram_nnz
            write(funit,'(A,ES14.6)') 'N=',                  astats%noise
            write(funit,'(A,ES14.6)') 'S=',                  astats%signal
            write(funit,'(A,ES14.6)') 'E=',                  astats%explained
            write(funit,'(A,F10.6)')  'C2=',                 astats%c2
            write(funit,'(A,F12.6)')  'lambda_rel_merged=',  astats%lambda_rel_merged
            write(funit,'(A,F12.6)')  'lambda_rel_estimate=', astats%lambda_rel_est
            write(funit,'(A,F12.6)')  'lambda_rel=',         atm_lambda_rel
            write(funit,'(A,L1)')     'lambda_rel_given=',   params%lambda_atm > 0.
            write(funit,'(A,2ES14.6)') 'lambda_A_even_odd=', atm_lambda_abs
            write(funit,'(A,2I6)')    'amplitude_its_even_odd=',   atm_amp_nits
            write(funit,'(A,2ES14.6)') 'amplitude_resid_even_odd=', atm_amp_rres
            write(funit,'(A,2I6)')    'solve_its_even_odd=',       atm_nits
            write(funit,'(A,2ES14.6)') 'solve_resid_l2_even_odd=',  atm_resid
            write(funit,'(A,2ES14.6)') 'solve_resid_m_even_odd=',   atm_mres
            write(funit,'(A,I0)')     'maxits_atm=',         params%maxits_atm
            write(funit,'(A,ES14.6)') 'rtol_atm=',           params%rtol_atm
            call fclose(funit)
            call fname%kill
            write(logfhandle,'(A)') log_item('PCG ATOMIC PRIOR', 'state '//int2str(state_here)//&
                &', prior-free pair written under _base (the FSC is theirs), residual to the active atom model '//&
                &'under _res, prior''d pair ships')
        end subroutine write_atomic_prior_products

        function atomic_prior_provenance() result( prov )
            character(len=:), allocatable :: prov
            prov = 'lambda_rel='//trim(real2str(atm_lambda_rel))//' natoms='//int2str(atm_prior%get_natoms())//&
                &' bfac='//trim(real2str(atm_prior%get_bfac()))//' fitted_model='//&
                &merge('yes','no ',atm_prior%uses_fitted_model())
        end function atomic_prior_provenance

        ! A bootstrap's regularized replay is windowed by the density envelope of the pair just solved on the
        ! sphere, built before that pair's FSC so that the same window masks it under automsk=density
        subroutine bootstrap_replay_window()
            type(image)             :: avg
            integer(timer_int_kind) :: t_window
            real(dp)                :: rt_window
            if( .not. params%l_ml_reg .or. l_state_support ) return
            t_window = tic()
            call avg%copy(prior_free_even)
            call avg%add(prior_free_odd)
            call avg%mul(0.5)
            call build_rec_density_support(params, state, avg, state_support_msk, 'current prior-free pair')
            call avg%kill
            l_state_support    = .true.
            state_support_kind = 'density'
            rt_window = real(toc(t_window),dp)
            if( L_BENCH_GLOB ) bt%rt_support = bt%rt_support + rt_window
            time_fsc_excluded = time_fsc_excluded + rt_window
        end subroutine bootstrap_replay_window

        ! The FSC of a spherical pair of this state corrected in the iteration's mask: the density window of the base
        ! solve, or at a bootstrap the envelope of the pair itself; under automsk=nu the previous iteration's envelope
        subroutine correct_pair_fsc( even, odd )
            type(image), intent(in) :: even, odd
            type(image_msk)         :: window
            type(image)             :: avg, envelope
            type(string)            :: source
            integer(timer_int_kind) :: t_correct
            logical                 :: l_envelope
            t_correct = tic()
            select case(trim(params%automsk))
                case('density')
                    if( l_state_support )then
                        source = 'window of the base solve'
                        if( .not. sphere_replay ) source = 'envelope of this pair, the replay window'
                        call correct_iteration_fsc(hm_diag, even, odd, state, params%which_iter, 'density', &
                            &source%to_char(), density_window=state_support_msk)
                    else
                        ! no replay to window: the envelope of this pair serves the FSC alone
                        call avg%copy(even)
                        call avg%add(odd)
                        call avg%mul(0.5)
                        call window%automask3D(params, avg, .false., lp_override=params%envmsklp, l_report=.false.)
                        call avg%kill
                        call correct_iteration_fsc(hm_diag, even, odd, state, params%which_iter, 'density', &
                            &'envelope of this pair', density_window=window)
                        call window%kill_bimg
                        call window%kill
                    endif
                case('nu')
                    call iteration_nu_envelope(envelope, l_envelope, source)
                    if( l_envelope )then
                        call correct_iteration_fsc(hm_diag, even, odd, state, params%which_iter, 'nu', &
                            &source%to_char(), nu_envelope=envelope)
                    else
                        call correct_iteration_fsc(hm_diag, even, odd, state, params%which_iter, 'nu', '')
                    endif
                    call envelope%kill
            end select
            call source%kill
            time_last_correct = real(toc(t_correct),dp)
            time_fsc_correct  = time_fsc_correct + time_last_correct
            if( L_BENCH_GLOB ) bt%rt_fsc_correct = bt%rt_fsc_correct + time_last_correct
        end subroutine correct_pair_fsc

        ! This state's nu envelope of the previous iteration, read before the NU step replaces it: the one the
        ! reference's recorded set holds, or one staged beside an unrecorded start volume. A recorded set with a
        ! missing or changed constituent stops the run.
        subroutine iteration_nu_envelope( envelope, l_have, source )
            use simple_refine3D_provenance, only: refine3D_provenance, REFSET_OK, REFSET_LEGACY
            use simple_refine3D_fnames,     only: refine3D_startvol_fname
            use simple_file_digest,         only: file_digest
            type(image),  intent(inout) :: envelope
            logical,      intent(out)   :: l_have
            type(string), intent(inout) :: source
            type(refine3D_provenance) :: record
            type(string)              :: anchor, fname, path, dir, recorded_fsc, staged
            character(len=STDLEN)     :: message
            character(len=24)         :: digest
            integer                   :: status
            logical                   :: l_support_verified
            l_have = .false.
            source = ''
            if( state > size(params%vols) ) return
            ! the parsed name may carry trailing blanks, which the record's name must not
            anchor = params%vols(state)%to_char()
            if( anchor%is_blank() ) return
            if( .not. file_exists(anchor) ) return
            fname = refine3D_nu_envmask_fname(state)
            call record%new(anchor, 'reference', message)
            status = record%validate_reference_set(recorded_fsc, l_support_verified, message)
            if( status == REFSET_OK )then
                if( record%contains_file(fname) )then
                    dir = get_fpath(anchor)
                    if( .not. dir%is_allocated() ) dir = './'
                    path   = dir//fname
                    source = basename(fname)//' recorded with '//basename(anchor)
                    l_have = .true.
                endif
            else if( status == REFSET_LEGACY )then
                ! staging or the run's own start reconstruction left it beside the start volume
                staged = refine3D_startvol_fname(state)
                if( basename(anchor) == basename(staged) .or. &
                    &basename(anchor) == basename(add2fbody(staged, MRC_EXT, '_local')) )then
                    if( file_exists(fname) )then
                        path   = fname
                        source = basename(fname)//' staged with '//basename(anchor)
                        l_have = .true.
                    endif
                endif
            else
                errmsg = 'reference integrity failure of '//anchor%to_char()//': '//trim(message)
                THROW_HARD(errmsg)
            endif
            call record%kill
            if( .not. l_have ) return
            ! the file digest names the voxels the measurement used
            write(digest,'(I0)') file_digest(path)
            source = source//', digest '//trim(digest)
            call envelope%read_and_crop(path, params%smpd, params%box_crop, params%smpd_crop)
        end subroutine iteration_nu_envelope

        ! Solve the prior-free base pair or the regularized replay.
        subroutine reduce_solve_state_pair( state_here, even, odd, n_even_here, n_odd_here, solve_kind, &
            &fsc_prior, warm_even, warm_odd, atm_even, atm_odd )
            integer,               intent(in)    :: state_here
            character(len=*),      intent(in)    :: solve_kind
            type(image),           intent(inout) :: even, odd
            integer,               intent(out)   :: n_even_here, n_odd_here
            real,        optional, intent(in)    :: fsc_prior(:)
            type(image), optional, intent(in)    :: warm_even, warm_odd
            type(image), optional, intent(inout) :: atm_even, atm_odd ! atm_prior=yes: the prior'd pair
            type(image)             :: sphere_even, sphere_odd
            integer(timer_int_kind) :: t_pair
            real(dp)                :: rt_corr_pair
            integer                 :: ikind
            ikind = merge(2, 1, present(fsc_prior))
            rt_corr_pair = 0._dp
            if( present(fsc_prior) )then
                ! regularized pair: closed form of the base pair (warm_even/odd
                ! are the base solutions it is derived from)
                if( .not. present(warm_even) .or. .not. present(warm_odd) ) &
                    &THROW_HARD('distributed PCG regularized pair requires both base half maps')
                call prepare_distributed_half_job(state_here, 0, 'even', solve_kind, even_job, &
                    &fsc_prior, warm_even)
                call prepare_distributed_half_job(state_here, 1, 'odd', solve_kind, odd_job, &
                    &fsc_prior, warm_odd)
            else
                if( present(warm_even) .or. present(warm_odd) ) &
                    &THROW_HARD('distributed PCG base solve cannot take replay warm starts')
                call prepare_distributed_half_job(state_here, 0, 'even', solve_kind, even_job)
                call prepare_distributed_half_job(state_here, 1, 'odd', solve_kind, odd_job)
                if( solve_kind == 'fullbox' .or. (solve_kind == 'base' .and. l_final_snapshot) )then
                    ! a final's pairs replay the base reduction's snapshot (solve_final_pairs)
                    call restore_final_half(even_job, solve_kind == 'base' .and. params%l_ml_reg)
                    call restore_final_half(odd_job,  solve_kind == 'base' .and. params%l_ml_reg)
                    if( L_BENCH_GLOB )then
                        bt%final_replay_pairs = bt%final_replay_pairs + 1
                        bt%final_pair_scratch_bytes = max(bt%final_pair_scratch_bytes,even_job%raw_bytes+odd_job%raw_bytes)
                    endif
                else
                    call reduce_distributed_half_pair(even_job, odd_job)
                    call mem_report('assembly.accumulators.live')
                    call close_distributed_half_job(even_job)
                    call close_distributed_half_job(odd_job)
                    if( solve_kind == 'base' .and. l_frozen_seed .and. .not. params%l_trail_rec ) &
                        &call frozen_ctx%publish_set(state_here, params%box_crop, params%smpd_crop)
                    if( solve_kind == 'base' .and. l_frozen_carry ) call carry_ctx%publish_set(state_here, params%box_crop, params%smpd_crop)
                    if( l_final_halfmaps .and. solve_kind == 'base' )then
                        ! a final's base reduction stops at its snapshot; its pairs are solved by solve_final_pairs
                        l_final_snapshot = .true.
                        n_even_here = even_job%nptcls + even_job%nfrozen
                        n_odd_here  = odd_job%nptcls  + odd_job%nfrozen
                        return
                    endif
                endif
            endif
            ! with a frozen term: the union's contributors
            n_even_here = even_job%nptcls + even_job%nfrozen
            n_odd_here  = odd_job%nptcls  + odd_job%nfrozen
            if( L_BENCH_GLOB ) t_pair = tic()
            if( solve_kind == 'base' .and. sphere_replay .and. even_job%ready .and. odd_job%ready )then
                ! the same observations on the sphere first: the iteration's FSC and the display's source
                call run_half_pair()
                call take_spherical_half(even_job, sphere_even)
                call take_spherical_half(odd_job, sphere_odd)
                call calculate_rec_state_diagnostics(state_here, 'ITERATION', sphere_even, sphere_odd, hm_diag, 'sphere')
                ! corrected while the spherical pair exists: it is released below
                if( l_correct_fsc )then
                    call correct_pair_fsc(sphere_even, sphere_odd)
                    rt_corr_pair = time_last_correct
                endif
                call sphere_avg%copy(sphere_even)
                call sphere_avg%add(sphere_odd)
                call sphere_avg%mul(0.5)
                call sphere_even%kill
                call sphere_odd%kill
            endif
            call run_half_pair()
            if( L_BENCH_GLOB )then
                bt%rt_solve(ikind) = bt%rt_solve(ikind) + toc(t_pair) - rt_corr_pair
                if( even_job%ready ) bt%rt_half_solve(1,ikind) = bt%rt_half_solve(1,ikind) + even_job%time_solve
                if( odd_job%ready  ) bt%rt_half_solve(2,ikind) = bt%rt_half_solve(2,ikind) + odd_job%time_solve
                if( solve_kind == 'base' .or. solve_kind == 'ml' ) &
                    &bt%niters(:,ikind) = bt%niters(:,ikind) + [even_job%niters, odd_job%niters]
                t_pair = tic()
            endif

            if( solve_kind == 'base' .and. params%l_atm_prior )then
                ! atm_prior=yes: the model on the prior-free pair, the prior on both operators, the cold solve
                ! again into the atm pair; the prior-free pair is the base pair (FSC, products under _base)
                if( even_job%ready .and. odd_job%ready )then
                    if( .not.(present(atm_even) .and. present(atm_odd)) ) &
                        &THROW_HARD('the atomicity-prior re-solve needs its output pair; reduce_solve_state_pair')
                    call validate_solved_map(even_job%x, 'distributed', state_here, 'even', 'base')
                    call validate_solved_map(odd_job%x,  'distributed', state_here, 'odd',  'base')
                    call report_rec_solve('DISTRIBUTED', state_here, 'even', 'base', even_job%nptcls, even_job%time_solve)
                    call report_rec_solve('DISTRIBUTED', state_here, 'odd',  'base', odd_job%nptcls,  odd_job%time_solve)
                    call write_distributed_diagnostics(even_job)
                    call write_distributed_diagnostics(odd_job)
                    call even%new([params%box_crop,params%box_crop,params%box_crop], params%smpd_crop)
                    call odd%new( [params%box_crop,params%box_crop,params%box_crop], params%smpd_crop)
                    call even%set_rmat(even_job%x, .false.)
                    call odd%set_rmat( odd_job%x,  .false.)
                    call prepare_atomic_prior_on_pair(state_here)
                    even_job%x = 0.0
                    odd_job%x  = 0.0
                    even_job%l_nonzero  = .false.
                    odd_job%l_nonzero   = .false.
                    even_job%l_atm_solve = .true.
                    odd_job%l_atm_solve  = .true.
                    even_job%solve_kind = 'atm'
                    odd_job%solve_kind  = 'atm'
                    call run_half_pair()
                    atm_nits  = [even_job%niters, odd_job%niters]
                    atm_resid = [even_job%result%final_rel_residual, odd_job%result%final_rel_residual]
                    atm_mres  = [even_job%result%final_rel_residual_m, odd_job%result%final_rel_residual_m]
                    call finish_distributed_half_job(even_job, atm_even)
                    call finish_distributed_half_job(odd_job, atm_odd)
                    l_atm_resolved = .true.
                    if( L_BENCH_GLOB ) bt%rt_prior_resolve = bt%rt_prior_resolve + toc(t_pair)
                    return
                endif
            endif
            if( L_BENCH_GLOB )then
                bt%rt_prior_resolve = bt%rt_prior_resolve + toc(t_pair)
                t_pair = tic()
            endif
            if( present(fsc_prior) )then
                call finish_distributed_half_job(even_job, even, warm_even)
                call finish_distributed_half_job(odd_job, odd, warm_odd)
            else
                call finish_distributed_half_job(even_job, even)
                call finish_distributed_half_job(odd_job, odd)
            endif
            if( L_BENCH_GLOB ) bt%rt_finish = bt%rt_finish + toc(t_pair)
        end subroutine reduce_solve_state_pair

        ! Set-up, trail writes, finalization, prior attachment and initial-guess construction are deliberately
        ! serial: they own mask memoization, FFTW planning and the log. Only the raw reduction of the base pair
        ! (reduce_distributed_half_pair) and fully prepared, half-owned operators cross an OpenMP sections
        ! boundary. The regularized pair is prepared whole here; the base pair is set up here, reduced, then
        ! closed by close_distributed_half_job.
        subroutine prepare_distributed_half_job( state_here, eo_here, half, solve_kind, job, &
            &fsc_prior, warm_start )
            integer,                    intent(in)    :: state_here, eo_here
            character(len=*),           intent(in)    :: half, solve_kind
            type(distributed_half_job), intent(inout) :: job
            real,        optional,      intent(in)    :: fsc_prior(:)
            type(image), optional,      intent(in)    :: warm_start
            integer(timer_int_kind) :: t_bench_half
            job%state = state_here
            job%eo = eo_here
            job%half = half
            job%solve_kind = solve_kind
            job%nptcls = 0
            job%mass = 0.0_dp
            job%nfrozen = 0
            job%mass_frozen = 0.0_dp
            job%niters = 0
            job%ready = .false.
            job%l_atm_solve = .false.
            job%l_ml_solve = present(fsc_prior)
            if( job%l_ml_solve .neqv. present(warm_start) ) &
                &THROW_HARD('distributed PCG regularized pair requires both FSC and base map')
            if( allocated(job%x) ) deallocate(job%x)
            if( allocated(job%rel_res_hist) ) deallocate(job%rel_res_hist)
            job%prior_npositive = 0
            job%prior_positive_min = 0.0
            job%prior_positive_max = 0.0
            job%prior_to_khat_l1 = 0.0
            job%prior_to_khat_rms = 0.0
            if( job%l_ml_solve )then
                call prepare_regularized_half_job(job, fsc_prior, warm_start)
                return
            endif
            ! an operator kept by a state without a regularized pair is stale (new kills it)
            if( allocated(job%d_raw) ) deallocate(job%d_raw)
            job%l_keep_op = .false.
            if( L_BENCH_GLOB ) t_bench_half = tic()
            call job%recop%new(params%box_crop, params%smpd_crop, REC_LAMBDA, &
                &fft_nthreads=rec_half_nthreads)
            ! serial: the spherical mask memoizes coordinates at module scope
            if( solve_kind == 'base' .and. sphere_replay )then
                call job%recop%set_window_sphere(params%msk_crop)
            else if( solve_kind == 'fullbox' )then
                call job%recop%set_window_sphere(0.)
            else
                call set_rec_solve_support(job%recop, params, state_support_msk, l_state_support)
            endif
            call job%recop%begin_reduction
            if( L_BENCH_GLOB ) bt%rt_op_setup = bt%rt_op_setup + toc(t_bench_half)
        end subroutine prepare_distributed_half_job

        ! Save the diagnostic half, then cold-start the ordinary map on its own support.
        subroutine take_spherical_half(job, volume)
            type(distributed_half_job), intent(inout) :: job
            type(image),                intent(inout) :: volume
            call handle_cold_restart_outcome(job%result, 'iteration', job%half, 'sphere')
            call validate_solved_map(job%x, 'iteration', job%state, job%half, 'sphere')
            call volume%new([params%box_crop,params%box_crop,params%box_crop], params%smpd_crop)
            call volume%set_rmat(job%x,.false.)
            call job%recop%set_window_volume(state_support_msk)
            call job%recop%project_finalized_rhs(params%l_ml_reg)
            job%x = 0.
            job%l_nonzero = .false.
        end subroutine take_spherical_half

        ! the base pair's raw reductions, the two halves concurrently when the master has the threads: each
        ! reads its own artifacts into its own accumulators in ascending part order, so the sums do not change
        subroutine reduce_distributed_half_pair( even, odd )
            type(distributed_half_job), intent(inout) :: even, odd
            integer(timer_int_kind) :: t_pair
            real(dp)                :: rt_pair, rt_busy
            if( L_BENCH_GLOB ) t_pair = tic()
            if( rec_master_nthreads >= 2 )then
                !$omp parallel sections num_threads(2) default(shared)
                !$omp section
                call reduce_distributed_half_job(even)
                !$omp section
                call reduce_distributed_half_job(odd)
                !$omp end parallel sections
            else
                call reduce_distributed_half_job(even)
                call reduce_distributed_half_job(odd)
            endif
            if( L_BENCH_GLOB )then
                rt_pair = real(toc(t_pair),dp)
                ! the pair's wall time, split between summation and read I/O as the halves spent theirs
                rt_busy = even%time_reduce + odd%time_reduce
                if( rt_busy > 0._dp )then
                    bt%rt_sum  = bt%rt_sum  + rt_pair * (even%time_sum + odd%time_sum) / rt_busy
                    bt%rt_read = bt%rt_read + rt_pair * max(0._dp, 1._dp - (even%time_sum + odd%time_sum) / rt_busy)
                endif
                bt%raw_bytes = bt%raw_bytes + even%raw_bytes + odd%raw_bytes
                bt%nraw      = bt%nraw      + even%nraw      + odd%nraw
            endif
        end subroutine reduce_distributed_half_pair

        ! One half's raw reduction (a carried chain, else the parts' artifacts). File lookup and unit changes
        ! share the raw reader's lock; each half streams and sums its payload on its own unit.
        subroutine reduce_distributed_half_job( job )
            type(distributed_half_job), intent(inout) :: job
            type(string)            :: fname
            integer                 :: part_here, n_part
            real(dp)                :: part_mass, rt_sum_part
            integer(int64)          :: part_wset_id(2)
            integer(timer_int_kind) :: t_phase
            ! the reduction's summation and scaling are timed apart from its read I/O
            job%time_sum  = 0._dp
            job%raw_bytes = 0_int64
            job%nraw      = 0
            t_phase = clock_count()
            if( params%l_trail_rec .and. l_chain_carry .and. l_chain_in_store )then
                ! a carried chain is the whole of this iteration's data
                call trail_store%add_half(job%state, job%eo, job%recop, 1.0, job%nptcls, mass=job%mass, rt_sum=job%time_sum)
            else if( params%l_trail_rec .and. l_chain_carry )then
                ! a carried chain is the whole of this iteration's data
                !$omp critical(rec_raw_file_access)
                fname = refine3D_rec_trail_accum_fname(job%state, job%half)
                if( L_BENCH_GLOB ) call add_raw_read_size(fname, job)
                !$omp end critical(rec_raw_file_access)
                call job%recop%add_raw_accum_weighted(fname, job%state, job%eo, 1, 1, &
                    &chain_provenance, 1.0, job%nptcls, mass=job%mass, rt_sum=job%time_sum)
                call fname%kill
            else
                do part_here = 1, params%nparts
                    !$omp critical(rec_raw_file_access)
                    fname = refine3D_rec_raw_accum_fname(job%state, part_here, params%numlen, job%half)
                    if( L_BENCH_GLOB ) call add_raw_read_size(fname, job)
                    !$omp end critical(rec_raw_file_access)
                    call job%recop%add_raw_accum(fname, job%state, job%eo, part_here, params%nparts, &
                        &provenance, n_part, mass=part_mass, wset_id=part_wset_id, rt_sum=rt_sum_part)
                    if( any(part_wset_id /= wset_id) ) THROW_HARD('a raw PCG part belongs to another state weight set')
                    !$omp critical(rec_raw_file_access)
                    call del_file(fname)
                    !$omp end critical(rec_raw_file_access)
                    job%nptcls   = job%nptcls   + n_part
                    job%mass     = job%mass     + part_mass
                    job%time_sum = job%time_sum + rt_sum_part
                    call fname%kill
                enddo
            endif
            job%time_reduce = clock_seconds_since(t_phase)
        end subroutine reduce_distributed_half_job

        ! the base half after its reduction: the trailing chain, finalization and the zero start
        subroutine close_distributed_half_job( job )
            type(distributed_half_job), intent(inout) :: job
            type(string)            :: fname
            integer                 :: n_part, n_full_half, state_here, eo_here
            integer(timer_int_kind) :: t_bench_half
            real                    :: realized_fraction, update_weight, current_scale
            logical                 :: l_chain_exists, l_seed_chain
            state_here = job%state
            eo_here    = job%eo
            if( L_BENCH_GLOB ) t_bench_half = tic()
            ! an add-on half without cohort contributors is solved from its frozen term
            if( job%nptcls == 0 .and. .not. l_frozen_rec )then
                if( job%solve_kind == 'base' .and. l_frozen_seed .and. .not. params%l_trail_rec ) &
                    &call frozen_ctx%write_set_half(state_here, params%box_crop, eo_here, job%recop, 0, 0.0_dp, frozen_provenance)
                call job%recop%kill
                return
            endif
            if( .not. l_chain_carry )then
                realized_fraction = realized_fractions(state_here)
                update_weight = update_weights(state_here)
                l_seed_chain = rec_trail_seed_requested(cline)
                ! the full population is what a chain represents: checked where a chain is written (a
                ! caller-owned weight table reconstructs without one, and the project cannot count it)
                if( params%l_trail_rec .or. l_seed_chain )then
                    n_full_half = count_full_state_half(state_here, eo_here)
                    if( n_full_half < job%nptcls ) &
                        &THROW_HARD('PCG current half population exceeds its full population')
                endif
                fname = refine3D_rec_trail_accum_fname(state_here, job%half)
                if( l_chain_in_store )then
                    l_chain_exists = .true.
                else
                    l_chain_exists = file_exists(fname)
                endif
                if( params%l_trail_rec )then
                    if( realized_fraction <= 0.0 ) &
                        &THROW_HARD('PCG trailing update has zero realized state fraction')
                    if( l_chain_exists .and. 1.0-update_weight > 0.01 )then
                        ! population rule: set_chain_blend_weights
                        current_scale = current_scales(state_here)
                        call job%recop%scale_raw_accum(current_scale)
                        if( l_chain_in_store )then
                            call trail_store%add_half(state_here, eo_here, job%recop, chain_weights(state_here), n_part)
                        else
                            call job%recop%add_raw_accum_weighted(fname, state_here, eo_here, 1, 1, &
                                &chain_provenance, chain_weights(state_here), n_part)
                        endif
                    else
                        current_scale = 1.0 / realized_fraction
                        call job%recop%scale_raw_accum(current_scale)
                    endif
                    call write_chain_half(job%recop, fname, state_here, eo_here)
                    if( .not. l_chain_exists .or. 1.0-update_weight <= 0.01 ) &
                        &call job%recop%scale_raw_accum(realized_fraction)
                    write(logfhandle,'(A)') log_item('PCG TRAIL', 'state '//int2str(state_here)//' '//&
                        &(trim(job%half)//',')//repeat(' ', max(0, 4-len_trim(job%half)))//&
                        &' realized fraction '//fmt_dec(realized_fraction, 4)//', update weight '//fmt_dec(update_weight, 4))
                else if( l_seed_chain )then
                    call write_chain_half(job%recop, fname, state_here, eo_here)
                endif
                call fname%kill
            endif
            if( L_BENCH_GLOB ) bt%rt_chain = bt%rt_chain + toc(t_bench_half)
            ! solve3D_addon: the producer publishes the frozen particles' reduction; a consumer adds the frozen
            ! term after the cohort chain is written and before any finalization or prior, so FSC,
            ! regularization and NU describe the union and the chain the cohort; a carrier publishes the union
            if( job%solve_kind == 'base' .and. l_frozen_seed .and. .not. params%l_trail_rec ) call frozen_ctx%write_set_half(state_here, &
                &params%box_crop, eo_here, job%recop, job%nptcls, job%mass, frozen_provenance)
            if( l_frozen_rec )then
                call frozen_ctx%add_set_half(state_here, params%box_crop, params%smpd_crop, eo_here, job%recop, &
                    &frozen_provenance, job%nfrozen, job%mass_frozen)
                write(logfhandle,'(A)') log_item('PCG', 'state '//int2str(state_here)//' '//trim(job%half)//&
                    &', frozen term added ('//int2str(job%nfrozen)//' frozen particles)')
                if( job%solve_kind == 'base' .and. l_frozen_carry ) call carry_ctx%write_set_half(state_here, params%box_crop, eo_here, job%recop, &
                    &job%nptcls + job%nfrozen, job%mass + job%mass_frozen, frozen_provenance)
                if( job%nptcls + job%nfrozen == 0 )then
                    call job%recop%kill
                    return
                endif
            endif

            if( l_final_halfmaps .and. job%solve_kind == 'base' )then
                if( L_BENCH_GLOB ) t_bench_half = tic()
                call job%recop%write_raw_accum(final_raw_file(state_here,job%half),state_here,eo_here,1,1,&
                    &job%nptcls + job%nfrozen,provenance,mass=job%mass + job%mass_frozen,wset_id=wset_id)
                call job%recop%kill
                if( L_BENCH_GLOB ) bt%rt_final_snapshot = bt%rt_final_snapshot + toc(t_bench_half)
                return
            endif
            call finalize_cold_half(job, params%l_ml_reg)
        end subroutine close_distributed_half_job

        subroutine restore_final_half(job, keep_for_ml)
            type(distributed_half_job), intent(inout) :: job
            logical,                    intent(in)    :: keep_for_ml
            type(string)            :: fname
            integer(int64)          :: saved_id(2)
            integer(timer_int_kind) :: start
            start = clock_count()
            fname = final_raw_file(job%state,job%half)
            call job%recop%add_raw_accum(fname,job%state,job%eo,1,1,provenance,job%nptcls,&
                &mass=job%mass,wset_id=saved_id,rt_sum=job%time_sum)
            if( any(saved_id /= wset_id) ) THROW_HARD('final half belongs to another state weight set')
            job%time_reduce = clock_seconds_since(start)
            if( L_BENCH_GLOB )then
                job%raw_bytes = 0_int64
                job%nraw = 0
                call add_raw_read_size(fname,job)
                bt%nraw = bt%nraw + job%nraw
                bt%raw_bytes = bt%raw_bytes + job%raw_bytes
                bt%rt_sum = bt%rt_sum + job%time_sum
                bt%rt_read = bt%rt_read + max(0._dp,job%time_reduce-job%time_sum)
            endif
            call finalize_cold_half(job,keep_for_ml)
        end subroutine restore_final_half

        subroutine finalize_cold_half(job,keep_for_ml)
            type(distributed_half_job), intent(inout) :: job
            logical,                    intent(in)    :: keep_for_ml
            integer(timer_int_kind) :: t_phase
            integer                 :: eo_here
            eo_here = job%eo
            t_phase = tic()
            if( keep_for_ml )then
                ! the regularized pair that follows is this operator, regularized (prepare_regularized_half_job)
                call job%recop%end_accum(.true., job%d_raw, device=device)
                job%l_keep_op = .true.
                ! what the reduction represents: the chain half written above, else the base reduction
                job%nptcls_raw = job%nptcls
                job%mass_raw   = job%mass
                if( params%l_trail_rec .and. chain_written(eo_here+1) )then
                    job%nptcls_raw = chain_contrib(eo_here+1)
                    job%mass_raw   = chain_mass(eo_here+1)
                endif
            else
                call job%recop%end_accum(.true., keep_rhs=sphere_replay .and. job%solve_kind == 'base', device=device)
            endif
            call job%recop%set_op_mode(REC_OP_KERNEL)
            job%time_finalize = real(toc(t_phase),dp)
            if( L_BENCH_GLOB ) bt%rt_finalize(1) = bt%rt_finalize(1) + job%time_finalize
            ! the base solve starts from zero
            allocate(job%x(params%box_crop,params%box_crop,params%box_crop), source=0.0)
            job%l_nonzero = .false.
            job%ready = .true.
        end subroutine finalize_cold_half

        ! The regularized pair is its base pair's operator, kept by finish_distributed_half_job and
        ! regularized: the support in force now, P_tau from the base pair's FSC, the preconditioner
        ! rebuilt from the base reduction's raw density. Neither the raw artifacts nor the trailing
        ! chain are read again, and the RHS fold and Khat are not rebuilt
        subroutine prepare_regularized_half_job( job, fsc_prior, warm_start )
            type(distributed_half_job), intent(inout) :: job
            real,                       intent(in)    :: fsc_prior(:)
            type(image),                intent(in)    :: warm_start
            integer(timer_int_kind) :: t_phase
            if( .not. job%l_keep_op .or. .not. allocated(job%d_raw) ) &
                &THROW_HARD('the regularized pair needs the finalized operator of its base pair')
            job%l_keep_op   = .false.
            job%nptcls      = job%nptcls_raw
            job%mass        = job%mass_raw
            job%time_reduce = 0.0_dp
            if( L_BENCH_GLOB ) t_phase = tic()
            call set_rec_solve_support(job%recop, params, state_support_msk, l_state_support)
            if( L_BENCH_GLOB ) bt%rt_op_setup = bt%rt_op_setup + toc(t_phase)
            if( l_final_halfmaps ) call check_final_prior_window(job)
            t_phase = tic()
            call job%recop%set_ml_prior(fsc_prior, params%tau, params%hp)
            job%prior_digest = fsc_curve_digest(fsc_prior)
            job%band_shell = get_find_at_crit(fsc_prior, 0.143)
            call job%recop%regularize_finalized(job%d_raw)
            call job%recop%set_op_mode(REC_OP_KERNEL)
            job%time_finalize = real(toc(t_phase),dp)
            if( L_BENCH_GLOB ) bt%rt_finalize(2) = bt%rt_finalize(2) + job%time_finalize
            call job%recop%get_ml_prior_stats(job%prior_npositive, job%prior_positive_min, &
                &job%prior_positive_max, job%prior_to_khat_l1, job%prior_to_khat_rms)
            ! the regularized map is the closed-form P_tau optimum of the
            ! current base solution (shrink_by_ml_prior); nothing is solved
            job%x = warm_start%get_rmat()
            job%l_nonzero = .false.
            job%ready = .true.
        end subroutine prepare_regularized_half_job

        ! A final's regularized pair takes the recorded curve on any window; the window must be its designated
        ! support (else the sphere), logged with the support's and the FSC mask's digests
        subroutine check_final_prior_window( job )
            use simple_final_halfmaps, only: final_voxel_digest
            type(distributed_half_job), intent(inout) :: job
            real, allocatable :: window(:,:,:)
            type(image)       :: win
            character(len=24) :: wdigest
            window = job%recop%get_window()
            if( l_state_support )then
                if( .not. final_meas%window_is_support(window) ) &
                    &THROW_HARD('a final regularized pair is solved on another window than its support')
            endif
            wdigest = 'none'
            if( allocated(window) )then
                call win%new([params%box_crop,params%box_crop,params%box_crop], params%smpd_crop)
                call win%set_rmat(window, .false.)
                write(wdigest,'(I0)') final_voxel_digest(win)
                call win%kill
            endif
            write(logfhandle,'(A)') log_item('FINAL ML PRIOR', 'state '//int2str(job%state)//' '//trim(job%half)// &
                &': recorded curve, '//trim(state_support_kind)//' window digest '//trim(wdigest)//', support digest '// &
                &trim(final_meas%support_digest_text())//', mask digest '//trim(final_meas%mask_digest_text()))
        end subroutine check_final_prior_window

        ! bench: one raw accumulator about to be read into job's reduction, and its size
        subroutine add_raw_read_size( fname, job )
            class(string),              intent(in)    :: fname
            type(distributed_half_job), intent(inout) :: job
            integer(int64) :: nbytes
            nbytes = -1_int64
            inquire(file=fname%to_char(), size=nbytes)
            job%raw_bytes = job%raw_bytes + max(0_int64, nbytes)
            job%nraw      = job%nraw + 1
        end subroutine add_raw_read_size

        ! Run the prepared half solves, or fit amplitudes against their common atomic prior.
        subroutine run_half_pair( fit_prior )
#ifdef MACOSX
            use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_funptr, c_funloc, c_loc
#endif
            type(rec_atomic_prior), optional, target, intent(in) :: fit_prior
            type(half_task), target :: tasks(2)
            integer :: h
#ifdef MACOSX
            interface
                function simple_run_thread_pair(work, first, second) bind(c) result(rc)
                    import :: c_int, c_funptr, c_ptr
                    type(c_funptr), value :: work
                    type(c_ptr),    value :: first, second
                    integer(c_int) :: rc
                end function
            end interface
            integer(c_int) :: rc
#else
            integer :: previous_max_active_levels
#endif
            logical :: concurrent, gpu_solve
            gpu_solve = allocated(device) .and. .not. present(fit_prior) .and. .not. even_job%l_atm_solve &
                &.and. .not. odd_job%l_atm_solve
            concurrent = .not. gpu_solve .and. even_job%ready .and. odd_job%ready .and. rec_master_nthreads >= 2
            if( allocated(device) .and. .not. gpu_solve ) write(logfhandle,'(A)') &
                &'>>> PCG COMPUTE ROUTE CPU (atomicity-prior operator)'
            even_job%l_concurrent = concurrent
            odd_job%l_concurrent  = concurrent
            tasks(1)%job => even_job
            tasks(2)%job => odd_job
            do h = 1, 2
                tasks(h)%params     => params
                tasks(h)%refinement = l_refinement
                tasks(h)%nthr       = merge(rec_half_nthreads, rec_master_nthreads, concurrent)
                if( present(fit_prior) ) tasks(h)%fit_prior => fit_prior
            enddo
            if( concurrent )then
#ifdef MACOSX
                ! Independent host threads give libgomp a top-level team per half. Nested team
                ! teardown can deadlock in the Darwin runtime during the parallel PCG kernels.
                rc = simple_run_thread_pair(c_funloc(run_half_thread), c_loc(tasks(1)), c_loc(tasks(2)))
                if( rc /= 0 ) THROW_HARD('could not run the half-map pair, pthread status '//int2str(rc))
#else
                previous_max_active_levels = 1
                !$ previous_max_active_levels = omp_get_max_active_levels()
                !$ call omp_set_max_active_levels(max(2, previous_max_active_levels))
                !$omp parallel sections num_threads(2) default(shared)
                !$omp section
                call run_half_task(tasks(1))
                !$omp section
                call run_half_task(tasks(2))
                !$omp end parallel sections
                !$ call omp_set_max_active_levels(previous_max_active_levels)
#endif
                !$ call omp_set_num_threads(rec_master_nthreads)
            else if( gpu_solve )then
                call run_half_task(tasks(1), device)
                call run_half_task(tasks(2), device)
            else
                call run_half_task(tasks(1))
                call run_half_task(tasks(2))
            endif
            if( present(fit_prior) )then
                do h = 1, 2
                    atm_c(:,h)      = tasks(h)%amplitudes
                    atm_amp_nits(h) = tasks(h)%fit_niters
                    atm_amp_rres(h) = tasks(h)%fit_resid
                enddo
            endif
        end subroutine run_half_pair

        ! Finalization is serial for deterministic logging, diagnostics and
        ! image/FFTW lifecycle management.
        subroutine finish_distributed_half_job( job, volume, warm_start )
            type(distributed_half_job), intent(inout) :: job
            type(image),                intent(inout) :: volume
            type(image), optional,      intent(in)    :: warm_start
            if( .not. job%ready ) return
            call handle_cold_restart_outcome(job%result, 'distributed', job%half, job%solve_kind)
            call validate_solved_map(job%x, 'distributed', job%state, job%half, job%solve_kind)
            if( allocated(job%x_cf) )then
                call measure_closed_form_agreement(job%x_cf, job%x, params%box_crop, params%smpd_crop, &
                    &job%band_shell, job%result)
                deallocate(job%x_cf)
            endif
            call volume%new([params%box_crop,params%box_crop,params%box_crop], params%smpd_crop)
            call volume%set_rmat(job%x, .false.)
            call report_beyond_band_excess(volume, params, job%state, job%half, job%solve_kind)
            call write_distributed_diagnostics(job)
            call report_rec_solve('DISTRIBUTED', job%state, job%half, job%solve_kind, job%nptcls, job%time_solve)
            call report_closed_form_agreement('DISTRIBUTED', job%state, job%half, job%result)
            if( .not. job%l_keep_op ) call job%recop%kill
            if( allocated(job%x) ) deallocate(job%x)
            if( allocated(job%x_cf) ) deallocate(job%x_cf)
            if( allocated(job%rel_res_hist) ) deallocate(job%rel_res_hist)
            job%ready = .false.
        end subroutine finish_distributed_half_job

        subroutine write_distributed_diagnostics(job)
            type(distributed_half_job), intent(in) :: job
            type(string) :: fname
            integer      :: funit, i
            fname = 'reconstruct3D_rec_state'//int2str_pad(job%state,2)//'_'//trim(job%half)//'_'// &
                &trim(job%solve_kind)//'_diagnostics.txt'
            call fopen(funit, file=fname, status='replace', action='write')
            write(funit,'(A,A)')      'execution_mode=',        'distributed'
            write(funit,'(A,A)')      'compute_route=',         merge('GPU','CPU',job%used_device)
            write(funit,'(A,A)')      'solve_kind=',             trim(job%solve_kind)
            write(funit,'(A,L1)')     'half_pair_parallel=',     job%l_concurrent
            write(funit,'(A,I0)')     'threads_per_half=',       merge(rec_half_nthreads, rec_master_nthreads, job%l_concurrent)
            write(funit,'(A,I0)')     'nparts=',                params%nparts
            write(funit,'(A,I0)')     'nptcls=',                job%nptcls
            write(funit,'(A,I0)')     'requested_maxits=',      job%result%requested_maxits
            write(funit,'(A,ES14.6)') 'requested_rtol=',        merge(params%rtol_atm, params%rtol, trim(job%solve_kind) == 'atm')
            write(funit,'(A,I0)')     'iteration_count=',       job%result%iteration_count
            write(funit,'(A,A)')      'stop_reason=',           trim(job%result%stop_reason)
            write(funit,'(A,L1)')     'converged=',             job%result%converged
            write(funit,'(A,L1)')     'cold_restart_used=',     job%result%cold_restart_used
            if( job%result%cold_restart_used )then
                write(funit,'(A,I0)')     'restart_trigger_iteration=', job%result%restart_trigger_iteration
                write(funit,'(A,ES14.6)') 'restart_trigger_curvature=', job%result%restart_trigger_curvature
            endif
            write(funit,'(A,ES14.6)') 'initial_rel_resid_l2=',  job%result%initial_rel_residual
            write(funit,'(A,ES14.6)') 'final_rel_resid_l2=',    job%result%final_rel_residual
            write(funit,'(A,ES14.6)') 'final_rel_resid_m=',     job%result%final_rel_residual_m
            write(funit,'(A,I0)')     'final_rel_resid_m_iter=', job%result%final_rel_residual_m_iter
            write(funit,'(A,ES14.6)') 'final_rel_update=',      job%result%final_rel_update
            call write_closed_form_diagnostics(funit, job%result)
            write(funit,'(A,ES14.6)') 'rec_data_scale=',        job%recop%get_data_scale()
            write(funit,'(A,ES14.6)') 'rec_lambda_effective=',  job%recop%get_effective_lambda()
            if( job%l_ml_solve )then
                write(funit,'(A,I0)')     'ml_prior_nonzero_bins=',       job%prior_npositive
                write(funit,'(A,ES14.6)') 'ml_prior_positive_min=',       job%prior_positive_min
                write(funit,'(A,ES14.6)') 'ml_prior_positive_max=',       job%prior_positive_max
                write(funit,'(A,ES14.6)') 'ml_prior_to_data_khat_l1=',    job%prior_to_khat_l1
                write(funit,'(A,ES14.6)') 'ml_prior_to_data_khat_rms=',   job%prior_to_khat_rms
                write(funit,'(A,I0)')     'ml_prior_fsc_digest=',         job%prior_digest
            endif
            write(funit,'(A,F12.6)')  'raw_reduce_seconds=',    job%time_reduce
            write(funit,'(A,F12.6)')  'master_finalize_seconds=', job%time_finalize
            write(funit,'(A,F12.6)')  'solve_seconds=',         job%time_solve
            do i = 1, size(job%rel_res_hist)
                write(funit,'(A,I0,A,ES14.6)') 'iter', i, '_rel_resid_l2=', job%rel_res_hist(i)
                write(funit,'(A,I0,A,ES14.6)') 'iter', i, '_rel_update=', job%result%rel_update_history(i)
                if( job%result%preconditioned_residual_history(i) >= 0.0 )then
                    write(funit,'(A,I0,A,ES14.6)') 'iter', i, '_preconditioned_resid=', &
                        &job%result%preconditioned_residual_history(i)
                endif
                write(funit,'(A,I0,A,F12.6)') 'iter', i, '_seconds=', job%result%iteration_seconds(i)
            enddo
            call job%recop%report_finalize_profile(funit)
            call job%recop%report_profile(job%result%iteration_count, funit)
            call fclose(funit)
            call fname%kill
        end subroutine write_distributed_diagnostics

    end subroutine rec3D_master_exec

#ifdef MACOSX
    recursive function run_half_thread( arg ) bind(c, name='simple_rec3d_run_half') result(retval)
        use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer, c_null_ptr
        type(c_ptr),     value   :: arg
        type(half_task), pointer :: task
        type(c_ptr) :: retval
        call c_f_pointer(arg, task)
        call run_half_task(task)
        retval = c_null_ptr
    end function run_half_thread
#endif

    recursive subroutine run_half_task( task, device )
        class(rec_device), optional, intent(inout) :: device
        type(half_task),             intent(inout) :: task
        integer(timer_int_kind) :: t_phase
        if( .not. task%job%ready ) return
        !$ call omp_set_num_threads(task%nthr)
        associate( job => task%job, params => task%params, refinement => task%refinement )
            if( associated(task%fit_prior) )then
                call job%recop%fit_atom_amplitudes(task%fit_prior, task%amplitudes, ATM_AMP_MAXITS, ATM_AMP_RTOL, &
                    &task%fit_niters, task%fit_resid)
                return
            endif
            job%used_device = present(device)
            t_phase = clock_count()
            if( job%l_ml_solve )then
                call job%recop%solve_regularized(job%x, params%maxits_ml, job%rel_res_hist, &
                    &job%niters, job%result, job%x_cf, mres_at_exit=.not. refinement, cf_residuals=.not. refinement, device=device)
            else if( job%l_atm_solve )then
                call job%recop%solve_with_cold_restart(job%x, job%l_nonzero, params%maxits_atm, params%rtol_atm, &
                    &job%rel_res_hist, job%niters, job%result, mres_at_exit=.not.(refinement .and. params%rtol_atm <= 0.))
            else
                call job%recop%solve_with_cold_restart(job%x, job%l_nonzero, params%maxits_rec, params%rtol, &
                    &job%rel_res_hist, job%niters, job%result, mres_at_exit=.not.(refinement .and. params%rtol <= 0.), device=device)
            endif
            job%time_solve = clock_seconds_since(t_phase)
        end associate
    end subroutine run_half_task

    ! The current matching band in native crop-box shells (params%kfromto(2)),
    ! or 0 when it does not describe a usable band of this volume.
    integer function matched_band_kstop( params, volume ) result( kstop )
        type(parameters), intent(in) :: params
        type(image),      intent(in) :: volume
        kstop = params%kfromto(2)
        if( kstop < 1 .or. kstop >= volume%get_filtsz() ) kstop = 0
    end function matched_band_kstop

    ! Diagnostic only: report when the shells beyond the matching band carry
    ! more RMS amplitude than the band-edge shell, the regression signal of
    ! the fixed-iteration solve's beyond-band excess. Silent without a matching band.
    subroutine report_beyond_band_excess( volume, params, state, half, solve_kind )
        type(image),      intent(in) :: volume
        type(parameters), intent(in) :: params
        integer,          intent(in) :: state
        character(len=*), intent(in) :: half, solve_kind
        real, parameter :: EXCESS_REPORT_RATIO = 10.
        type(image) :: tmpvol
        complex     :: comp
        real(dp)    :: sumsq_edge, sumsq_beyond
        real        :: ratio
        integer     :: lims(3,2), phys(3), h, k, l, sh, n_edge, n_beyond, kstop
        kstop = matched_band_kstop(params, volume)
        if( kstop < 1 ) return
        call tmpvol%copy(volume)
        call tmpvol%fft()
        lims         = tmpvol%loop_lims(2)
        sumsq_edge   = 0.0_dp
        sumsq_beyond = 0.0_dp
        n_edge       = 0
        n_beyond     = 0
        !$omp parallel do collapse(3) default(shared) private(h,k,l,sh,phys,comp) &
        !$omp reduction(+:sumsq_edge,sumsq_beyond,n_edge,n_beyond) schedule(static) proc_bind(close)
        do h = lims(1,1),lims(1,2)
            do k = lims(2,1),lims(2,2)
                do l = lims(3,1),lims(3,2)
                    sh = nint(sqrt(real(h*h + k*k + l*l)))
                    if( sh < kstop ) cycle
                    phys = tmpvol%comp_addr_phys(h,k,l)
                    comp = tmpvol%get_cmat_at(phys(1),phys(2),phys(3))
                    if( sh == kstop )then
                        sumsq_edge = sumsq_edge + real(comp,dp)**2 + real(aimag(comp),dp)**2
                        n_edge     = n_edge + 1
                    else
                        sumsq_beyond = sumsq_beyond + real(comp,dp)**2 + real(aimag(comp),dp)**2
                        n_beyond     = n_beyond + 1
                    endif
                end do
            end do
        end do
        !$omp end parallel do
        call tmpvol%kill
        if( n_edge < 1 .or. n_beyond < 1 .or. sumsq_edge <= 0.0_dp ) return
        ratio = real(sqrt( (sumsq_beyond / real(n_beyond,dp)) / (sumsq_edge / real(n_edge,dp)) ))
        if( ratio >= EXCESS_REPORT_RATIO )then
            write(logfhandle,'(A)') log_item('PCG BAND EXCESS', 'state '//int2str(state)//' '//trim(half)//' '//trim(solve_kind)//&
                &', beyond/edge rms ratio '//fmt_dec(ratio, 1)//' at band edge k='//int2str(kstop))
        endif
    end subroutine report_beyond_band_excess

    ! fsc_mask and what follows it: an iteration's mask-corrected FSC, the direct and reported FSC=0.143
    ! resolutions of its spherical pair (A) and the correction's seconds
    subroutine write_output_diagnostics( state, execution_mode, map_time, fsc_time, nu_filter_time, &
        &fsc_mask, raw_res0143, res0143, correction_time )
        integer,                    intent(in) :: state
        character(len=*),           intent(in) :: execution_mode
        real(dp),                   intent(in) :: map_time, fsc_time
        real(dp),         optional, intent(in) :: nu_filter_time
        character(len=*), optional, intent(in) :: fsc_mask
        real,             optional, intent(in) :: raw_res0143, res0143
        real(dp),         optional, intent(in) :: correction_time
        type(string) :: fname
        integer      :: funit
        fname = 'reconstruct3D_rec_state'//int2str_pad(state,2)//'_output_diagnostics.txt'
        call fopen(funit, file=fname, status='replace', action='write')
        write(funit,'(A,A)')     'execution_mode=', trim(execution_mode)
        write(funit,'(A,F12.6)') 'halfmap_merged_output_seconds=', map_time
        write(funit,'(A,F12.6)') 'fsc_cfar_summary_seconds=', fsc_time
        if( present(nu_filter_time) ) write(funit,'(A,F12.6)') 'nu_filter_seconds=', nu_filter_time
        if( present(fsc_mask) )then
            write(funit,'(A,A)') 'fsc_mask=', trim(fsc_mask)
            if( present(raw_res0143) )     write(funit,'(A,F12.6)') 'direct_fsc0143_A=', raw_res0143
            if( present(res0143) )         write(funit,'(A,F12.6)') 'reported_fsc0143_A=', res0143
            if( present(correction_time) ) write(funit,'(A,F12.6)') 'fsc_mask_correction_seconds=', correction_time
        endif
        call fclose(funit)
        call fname%kill
    end subroutine write_output_diagnostics

    ! Appends one reconstruction pass to the partition's REC3D bench file:
    ! reading, preparation, the accumulators' set-up and tear-down, the insertion alone (accumulation) and the
    ! write of the part's accumulators, with the pass's read counts
    subroutine write_rec3D_bench( self, params, flow )
        use simple_bench_io, only: open_bench_report
        class(rec_worker_bench),        intent(in) :: self
        class(parameters),              intent(in) :: params
        class(gpu_ptcl_flow), optional, intent(in) :: flow ! a reconstruction's own flow on the card
        integer :: fnr
        call open_bench_report(fnr, 'REC3D', iter=params%which_iter, part=params%part, numlen=params%numlen)
        write(fnr,'(a)') '*** BENCHMARK CONTEXT ***'
        write(fnr,'(a,a)')  'rec3D program                       : ', params%prg%to_char()
        write(fnr,'(a,i0)') 'rec3D process partition             : ', params%part
        write(fnr,'(a,i0)') 'rec3D process pid                   : ', params%pid
        write(fnr,'(a,i0)') 'rec3D worker threads                : ', params%nthr
        write(fnr,'(a,i0)') 'rec3D nparts                        : ', params%nparts
        write(fnr,'(a,a)')  'rec3D requested mlx                 : ', trim(params%mlx)
        write(fnr,'(a,i0)') 'rec3D largest batch (particles)     : ', self%largest_batch
        write(fnr,'(a,i0)') 'rec3D nstates                       : ', params%nstates
        write(fnr,'(a,i0)') 'rec3D box                           : ', params%box
        write(fnr,'(a,i0)') 'rec3D box_crop                      : ', params%box_crop
        write(fnr,'(a,i0)') 'rec3D particles                     : ', self%nptcls
        write(fnr,'(a,i0)') 'rec3D particle images inserted      : ', self%nimgs
        write(fnr,'(a,i0)') 'rec3D poses inserted                : ', self%nposes
        if( present(flow) ) call flow%write_bench(fnr, 'rec3D')
        call write_mem_bench_context(fnr, 'rec3D')
        call write_ptcl_read_bench_context(fnr, 'rec3D', self%reads)
        write(fnr,'(a)') ''
        write(fnr,'(a)') '*** TIMINGS (s) ***'
        write(fnr,'(a,1x,f0.3)') 'rec3D initialisation                :', self%rt_init
        write(fnr,'(a,1x,f0.3)') 'rec3D particle reading              :', self%reads%rt_read
        write(fnr,'(a,1x,f0.3)') 'rec3D particle preparation          :', self%rt_prep
        write(fnr,'(a,1x,f0.3)') 'rec3D accumulator set-up            :', self%rt_setup
        write(fnr,'(a,1x,f0.3)') 'rec3D accumulation                  :', self%rt_accum
        write(fnr,'(a,1x,f0.3)') 'rec3D partial write                 :', self%rt_write
        write(fnr,'(a,1x,f0.3)') 'rec3D total time                    :', self%rt_tot
        if( self%rt_tot > 0. )then
            write(fnr,'(a,1x,f0.2)') 'rec3D % accounted for               :', &
                &((self%rt_init + self%reads%rt_read + self%rt_prep + self%rt_setup + self%rt_accum + self%rt_write) / self%rt_tot) * 100.
        endif
        call fclose(fnr)
    end subroutine write_rec3D_bench

    ! one record per distributed PCG master assembly in BENCH/REC_ASSEMBLE_BENCH.txt: the phases are
    ! wall-clock and disjoint, the split timings are parts of them
    subroutine write_rec_assemble_bench( params, bench )
        use simple_bench_io, only: open_bench_report, write_rec3D_assembly_common
        type(parameters),         intent(in) :: params
        type(rec_assemble_bench), intent(in) :: bench
        real(dp) :: rt_accounted
        integer  :: fnr
        if( .not. L_BENCH_GLOB ) return
        rt_accounted = 0._dp
        if( bench%rt_tot > TINY ) rt_accounted = 100._dp * (bench%rt_init + bench%rt_support + bench%rt_op_setup + &
            &bench%rt_read + bench%rt_sum + bench%rt_chain + sum(bench%rt_finalize) + sum(bench%rt_solve) + &
            &bench%rt_prior_resolve + bench%rt_finish + bench%rt_fsc + bench%rt_fsc_correct + bench%rt_map_output + &
            &bench%rt_nu_filter + bench%rt_proj_write + bench%rt_cleanup + bench%rt_nu_handoff + &
            &bench%rt_chain_check + bench%rt_display_clear + bench%rt_display + bench%rt_support_write + &
            &bench%rt_pair_avg + bench%rt_refset + bench%rt_out_diag + bench%rt_state_close + &
            &bench%rt_final_measure + bench%rt_final_snapshot) / bench%rt_tot
        call open_bench_report(fnr, 'REC_ASSEMBLE', iter=params%which_iter)
        write(fnr,'(a)') '*** BENCHMARK CONTEXT ***'
        write(fnr,'(a)')    'rec_assemble execution mode             : distributed'
        write(fnr,'(a,i0)') 'rec_assemble box_crop                   : ', params%box_crop
        write(fnr,'(a,i0)') 'rec_assemble nstates                    : ', params%nstates
        write(fnr,'(a,i0)') 'rec_assemble GPU allocator peak (bytes) : ', bench%allocator_peak_bytes
        write(fnr,'(a,i0)') 'rec_assemble GPU cache memory (bytes)   : ', bench%allocator_cache_bytes
        write(fnr,'(a,i0)') 'rec_assemble states solved              : ', bench%nstates_solved
        write(fnr,'(a,i0)') 'rec_assemble nparts                     : ', params%nparts
        write(fnr,'(a,i0)') 'rec_assemble master threads             : ', bench%nthr_master
        write(fnr,'(a,i0)') 'rec_assemble threads per half           : ', bench%nthr_half
        write(fnr,'(a,a)')  'rec_assemble ml_reg                     : ', trim(merge('yes','no ',params%l_ml_reg))
        write(fnr,'(a,a)')  'rec_assemble trail_rec                  : ', trim(merge('yes','no ',params%l_trail_rec))
        write(fnr,'(a,a)')  'rec_assemble nonuniform                 : ', trim(merge('yes','no ',params%l_nonuniform))
        write(fnr,'(a,i0)') 'rec_assemble maxits_rec                 : ', params%maxits_rec
        write(fnr,'(a,i0)') 'rec_assemble maxits_ml                  : ', params%maxits_ml
        write(fnr,'(a,i0)') 'rec_assemble raw files read             : ', bench%nraw
        write(fnr,'(a,i0)') 'rec_assemble raw bytes read             : ', bench%raw_bytes
        if( bench%final_replay_pairs > 0 )then
            write(fnr,'(a,i0)') 'rec_assemble final cold replay pairs    : ', bench%final_replay_pairs
            write(fnr,'(a,i0)') 'rec_assemble peak replay scratch bytes  : ', bench%final_pair_scratch_bytes
        endif
        write(fnr,'(a,i0)') 'rec_assemble base solve iters even      : ', bench%niters(1,1)
        write(fnr,'(a,i0)') 'rec_assemble base solve iters odd       : ', bench%niters(2,1)
        write(fnr,'(a,i0)') 'rec_assemble ml solve iters even        : ', bench%niters(1,2)
        write(fnr,'(a,i0)') 'rec_assemble ml solve iters odd         : ', bench%niters(2,2)
        write(fnr,'(a)') ''
        write(fnr,'(a)') '*** TIMINGS (s) ***'
        write(fnr,'(a,1x,f0.3)') 'rec_assemble init                       :', bench%rt_init
        write(fnr,'(a,1x,f0.3)') 'rec_assemble solve support              :', bench%rt_support
        write(fnr,'(a,1x,f0.3)') 'rec_assemble operator setup             :', bench%rt_op_setup
        write(fnr,'(a,1x,f0.3)') 'rec_assemble raw read                   :', bench%rt_read
        write(fnr,'(a,1x,f0.3)') 'rec_assemble raw summation              :', bench%rt_sum
        write(fnr,'(a,1x,f0.3)') 'rec_assemble trailing chain             :', bench%rt_chain
        write(fnr,'(a,1x,f0.3)') 'rec_assemble operator finalize          :', sum(bench%rt_finalize)
        write(fnr,'(a,1x,f0.3)') 'rec_assemble base solve                 :', bench%rt_solve(1)
        write(fnr,'(a,1x,f0.3)') 'rec_assemble prior re-solve             :', bench%rt_prior_resolve
        write(fnr,'(a,1x,f0.3)') 'rec_assemble ml solve                   :', bench%rt_solve(2)
        write(fnr,'(a,1x,f0.3)') 'rec_assemble solve finish               :', bench%rt_finish
        write(fnr,'(a,1x,f0.3)') 'rec_assemble fsc and cfar               :', bench%rt_fsc
        if( bench%rt_fsc_correct > 0._dp ) &
            &write(fnr,'(a,1x,f0.3)') 'rec_assemble fsc mask correction        :', bench%rt_fsc_correct
        write(fnr,'(a,1x,f0.3)') 'rec_assemble map output                 :', bench%rt_map_output
        write(fnr,'(a,1x,f0.3)') 'rec_assemble nonuniform filter          :', bench%rt_nu_filter
        write(fnr,'(a,1x,f0.3)') 'rec_assemble project write              :', bench%rt_proj_write
        write(fnr,'(a,1x,f0.3)') 'rec_assemble cleanup                    :', bench%rt_cleanup
        write(fnr,'(a,1x,f0.3)') 'rec_assemble nu lp handoff              :', bench%rt_nu_handoff
        write(fnr,'(a,1x,f0.3)') 'rec_assemble trailing chain check       :', bench%rt_chain_check
        write(fnr,'(a,1x,f0.3)') 'rec_assemble display removal            :', bench%rt_display_clear
        write(fnr,'(a,1x,f0.3)') 'rec_assemble display                    :', bench%rt_display
        write(fnr,'(a,1x,f0.3)') 'rec_assemble support write              :', bench%rt_support_write
        write(fnr,'(a,1x,f0.3)') 'rec_assemble pair averages              :', bench%rt_pair_avg
        write(fnr,'(a,1x,f0.3)') 'rec_assemble reference set publish      :', bench%rt_refset
        write(fnr,'(a,1x,f0.3)') 'rec_assemble output diagnostics         :', bench%rt_out_diag
        write(fnr,'(a,1x,f0.3)') 'rec_assemble state teardown             :', bench%rt_state_close
        write(fnr,'(a,1x,f0.3)') 'rec_assemble final measurement          :', bench%rt_final_measure
        write(fnr,'(a,1x,f0.3)') 'rec_assemble final snapshot write       :', bench%rt_final_snapshot
        write(fnr,'(a,1x,f0.3)') 'rec_assemble total time                 :', bench%rt_tot
        write(fnr,'(a,1x,f0.2)') 'rec_assemble % accounted for            :', rt_accounted
        write(fnr,'(a)') ''
        write(fnr,'(a)') '*** SPLIT TIMINGS (S) ***'
        write(fnr,'(a,1x,f0.3)') 'rec_assemble base operator finalize     :', bench%rt_finalize(1)
        write(fnr,'(a,1x,f0.3)') 'rec_assemble ml operator finalize       :', bench%rt_finalize(2)
        write(fnr,'(a,1x,f0.3)') 'rec_assemble base solve even half       :', bench%rt_half_solve(1,1)
        write(fnr,'(a,1x,f0.3)') 'rec_assemble base solve odd half        :', bench%rt_half_solve(2,1)
        write(fnr,'(a,1x,f0.3)') 'rec_assemble ml solve even half         :', bench%rt_half_solve(1,2)
        write(fnr,'(a,1x,f0.3)') 'rec_assemble ml solve odd half          :', bench%rt_half_solve(2,2)
        write(fnr,'(a,1x,f0.3)') 'rec_assemble nu filter candidate filter :', bench%nu%filtering
        write(fnr,'(a,1x,f0.3)') 'rec_assemble nu filter objective        :', bench%nu%objective
        write(fnr,'(a,1x,f0.3)') 'rec_assemble nu filter optimisation     :', bench%nu%optimise
        write(fnr,'(a,1x,f0.3)') 'rec_assemble nu filter composition      :', bench%nu%compose
        write(fnr,'(a,1x,f0.3)') 'rec_assemble nu filter envelope         :', bench%nu%envmask
        call write_rec3D_assembly_common(fnr, bench%rt_read + bench%rt_sum, bench%rt_chain + bench%rt_chain_check, &
            &bench%rt_support + bench%rt_op_setup + sum(bench%rt_finalize) + sum(bench%rt_solve) + &
            &bench%rt_prior_resolve + bench%rt_finish + bench%rt_fsc + bench%rt_map_output, &
            &bench%rt_nu_filter + bench%rt_nu_handoff, bench%rt_proj_write, bench%rt_tot)
        call fclose(fnr)
    end subroutine write_rec_assemble_bench

    logical function rec_trail_seed_requested( cline ) result(l_seed)
        class(cmdline), intent(in) :: cline
        type(string) :: value
        l_seed = .false.
        if( .not. cline%defined('trail_seed') ) return
        value = cline%get_carg('trail_seed')
        l_seed = trim(value%to_char()) == 'yes'
        call value%kill
    end function rec_trail_seed_requested

    subroutine validate_rec_common( params, check_solver )
        type(parameters),  intent(in) :: params
        logical, optional, intent(in) :: check_solver
        logical :: l_check_solver
        l_check_solver = .true.
        if( present(check_solver) ) l_check_solver = check_solver
        if( l_check_solver )then
            if( params%maxits_rec < 1 .or. params%maxits_rec > 100 ) &
                &THROW_HARD('PCG requires 1<=maxits_rec<=100')
            if( params%maxits_ml < 0 .or. params%maxits_ml > 100 ) &
                &THROW_HARD('PCG requires 0<=maxits_ml<=100 (0: closed-form regularized pair only)')
            if( params%maxits_rec > 8 )then
                THROW_WARN('maxits_rec exceeds the production refinement budget (8); appropriate for offline converged solves only')
            endif
        endif
        if( params%automsk == 'tight' ) THROW_HARD('PCG automsk must be no, density or nu')
        if( params%automsk /= 'no' .and. .not. params%mskfile%is_blank() ) &
            &THROW_HARD('An explicit PCG support (mskfile) requires automsk=no')
        if( abs(real(params%box)*params%smpd - real(params%box_crop)*params%smpd_crop) > &
            &1.0e-5*real(params%box)*params%smpd )then
            THROW_HARD('PCG crop must preserve the native physical box extent')
        endif
        if( params%msk <= 0.5 .or. params%msk_crop <= 0.5 ) THROW_HARD('reconstruction requires mskdiam')
        if( .not. ieee_is_finite(params%rtol) ) THROW_HARD('PCG rtol must be finite')
    end subroutine validate_rec_common

    function rec_raw_provenance( params ) result(provenance)
        type(parameters), intent(in) :: params
        character(len=256) :: provenance
        provenance = 'recraw-v2|pgrp='//trim(params%pgrp)//'|objfun='//trim(params%objfun)// &
            &'|iter='//trim(int2str(params%which_iter))// &
            &'|box='//trim(int2str(params%box))//'|smpd='//trim(real2str(params%smpd))// &
            &'|box_crop='//trim(int2str(params%box_crop))// &
            &'|smpd_crop='//trim(real2str(params%smpd_crop))// &
            &'|msk='//trim(real2str(params%msk))//'|ctf='//trim(params%ctf)
    end function rec_raw_provenance

    ! Chain identity: native geometry and objective; neither
    ! the iteration nor the crop, so the chain survives stage transitions.
    ! The represented population M(s) of the population rule is in the pair's
    ! manifest; an older chain is discarded and re-seeded
    function rec_chain_provenance( params ) result(provenance)
        type(parameters), intent(in) :: params
        character(len=256) :: provenance
        provenance = 'rectrail-v3|pgrp='//trim(params%pgrp)//'|objfun='//trim(params%objfun)// &
            &'|box='//trim(int2str(params%box))// &
            &'|smpd='//trim(real2str(params%smpd))// &
            &'|msk='//trim(real2str(params%msk))//'|ctf='//trim(params%ctf)
    end function rec_chain_provenance

    ! Frozen-set identity: native geometry and objective, neither the crop (one set per box) nor the
    ! mask, which an add-on may override from its frozen run
    function rec_frozen_provenance( params ) result(provenance)
        type(parameters), intent(in) :: params
        character(len=256) :: provenance
        provenance = 'frozen|pgrp='//trim(params%pgrp)//'|objfun='//trim(params%objfun)// &
            &'|box='//trim(int2str(params%box))//'|smpd='//trim(real2str(params%smpd))//'|ctf='//trim(params%ctf)
    end function rec_frozen_provenance

    ! Project handoff of the NU matching low-pass; the _nu_filt products themselves are written by
    ! nonuniform_filter_state inside the master.
    subroutine filter_rec_nonuniform_maps( params, build, nu_align_lps, write )
        type(parameters),  intent(in)    :: params
        type(builder),     intent(inout) :: build
        real,    optional, intent(in)    :: nu_align_lps(:)
        logical, optional, intent(in)    :: write ! write the particle field to the project file{.true.}
        integer, allocatable :: state_pops(:), rep_rows(:), smp_rows(:), rec_rows(:)
        logical, allocatable :: l_included(:)
        type(state_weight_set) :: wset
        integer                :: state
        real                   :: align_lp
        logical                :: l_write
        if( .not. params%l_nonuniform ) return
        l_write = .true.
        if( present(write) ) l_write = write
        if( .not. present(nu_align_lps) ) &
            &THROW_HARD('NU requires the matching low-pass handoff from the NU filter')
        if( size(nu_align_lps) /= params%nstates ) &
            &THROW_HARD('NU matching low-pass handoff has invalid size')
        allocate(state_pops(params%nstates), l_included(params%nstates))
        if( params%l_m_estimator_flex )then
            ! weighted: a state is populated by the effective sample size of its members
            call wset%new(build%spproj, build%spproj_field)
            call build%spproj_field%get_update_rows(rep_rows, smp_rows, rec_rows)
            do state = 1, params%nstates
                state_pops(state) = nint(wset%applied_ess(state, rec_rows))
            enddo
            call wset%kill
        else
            do state = 1, params%nstates
                state_pops(state) = build%spproj_field%get_pop(state, 'state')
            enddo
        endif
        l_included = state_pops > 0 .and. nu_align_lps > TINY
        if( any(l_included) )then
            align_lp = minval(nu_align_lps, mask=l_included)
            ! one state's limit is its NU HANDOFF line; several states match at the finest of theirs
            if( count(l_included) > 1 ) &
                &write(logfhandle,'(A,F8.3,A)') '>>> NU filter project matching low-pass limit: ', align_lp, ' A'
            call build%spproj_field%set_all2single('lp',     align_lp)
            call build%spproj_field%set_all2single('lp_est', align_lp)
            if( l_write ) call build%spproj%write_segment_inside(params%oritype, params%projfile)
        else
            write(logfhandle,'(A)') '>>> WARNING: no populated state has a valid NU filter matching low-pass limit'
        endif
        deallocate(state_pops, l_included)
    end subroutine filter_rec_nonuniform_maps

    ! Deletes every raw PCG accumulator of a launch (nstates states, both halves, nparts parts,
    ! part tags numlen wide) and its .tmp companion: a stale accumulator must never pass for a
    ! completed worker of this launch, as workers publish through .tmp and an atomic rename.
    subroutine remove_rec_raw_files( nstates, nparts, numlen )
        integer, intent(in) :: nstates, nparts, numlen
        type(string) :: fname
        integer      :: state, part, eo
        do state = 1, nstates
            do eo = 0, 1
                do part = 1, nparts
                    fname = refine3D_rec_raw_accum_fname(state, part, numlen, merge('odd ', 'even', eo == 1))
                    call del_file(fname)
                    call del_file(fname//'.tmp')
                enddo
            enddo
        enddo
        call fname%kill
    end subroutine remove_rec_raw_files

end module simple_rec3D_exec
