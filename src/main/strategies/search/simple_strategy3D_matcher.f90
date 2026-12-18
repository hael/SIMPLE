!@descr: high-level particle matching and partial-reconstruction orchestration for refine3D workers
module simple_strategy3D_matcher
use, intrinsic :: iso_fortran_env, only: int64, real64
use simple_pftc_srch_api
use simple_matcher_refvol_utils
use simple_matcher_ptcl_batch
use simple_strategy3D_alloc,        only: clean_strategy3D, prep_strategy3D, closest_direction
use simple_matcher_gpu_ptcls,       only: gpu_ptcl_flow
use simple_gpu_array_device,        only: gpu_array
use simple_gpu_device,              only: release_gpu_cache
use simple_binoris_io,              only: binwrite_oritab
use simple_builder,                 only: builder
use simple_eo_partition,            only: ensure_field_halves
use simple_eul_prob_tab,            only: eul_prob_tab
use simple_eul_prob_tab_neigh,      only: eul_prob_tab_neigh, neigh_match_form, NEIGH_MATCH_NONE
use simple_eul_prob_tab_utils,      only: prob_insert_poses, insert_cone_from_fsc, prob_readout, prob_readout_fname, &
    &prob_fill_profile, write_fill_profile_bench, &
    &write_prob_readout, PROB_READOUT_3D_DENSE, PROB_READOUT_3D_NEIGH
use simple_rec3D_exec,              only: rec3D_worker_exec
use simple_matcher_smpl_and_lplims, only: sample_ptcls4iter3D, master_draws_sample3D, sample_ptcls4prob3D
use simple_qsys_funs,               only: qsys_declare_part_finished
use simple_bench_io,                only: open_bench_report
use simple_matcher_gpu_pass,        only: matcher_gpu_pass
use simple_syslib,                  only: get_peak_rss_bytes, get_current_rss_bytes, get_node_mem_in_use_bytes, &
    &memory_sample, cpu_list, get_current_footprint_bytes
use simple_matcher_ptcl_io,         only: ptcl_read_counts, ptcl_read_counts_now, ptcl_read_counts_since, &
    &write_ptcl_read_bench_context, ptcl_read_session, ptcl_buffer_budget, fill_pass_buffer, release_pass_buffer, &
    &pass_buffer_status_name, pass_buffer_bytes, open_record_buffer, seal_record_buffer
use simple_strategy3D_eval,         only: strategy3D_eval
use simple_allocation_record,       only: allocation_record
use simple_strategy3D_greedy_sub,   only: strategy3D_greedy_sub
use simple_strategy3D_greedy,       only: strategy3D_greedy
use simple_strategy3D_greedy_inpl,  only: strategy3D_greedy_inpl
use simple_strategy3D_prob,         only: strategy3D_prob
use simple_strategy3D_cont,         only: strategy3D_cont
use simple_cartft_pose_opt,         only: cartft_pose_work
use simple_strategy3D_shc,          only: strategy3D_shc
use simple_strategy3D_srch,         only: strategy3D_spec, view_solve
use simple_shiftmap_srch,           only: setup_shiftmap_srch
use simple_matcher_2Dprep,          only: ptcl_on_disk
use simple_strategy3D,              only: strategy3D
use simple_type_defs,               only: OBJFUN_EUCLID
use simple_matcher_memory,          only: matcher_memory_terms, matcher_batch_capacity, matcher_block_kernel_bytes,&
    &matcher_shiftmap_bytes
implicit none

public :: refine3D_exec
private
#include "simple_local_flags.inc"

type :: refine3D_ctrl
    character(len=:), allocatable :: refine_mode
    character(len=:), allocatable :: oritype
    logical                       :: do_write_partial_recs
    logical                       :: do_prob_align
    logical                       :: do_sigma_mode
    logical                       :: do_emit_sigma
    logical                       :: do_write_oris
    logical                       :: do_bench
    logical                       :: do_buffer_records
    logical                       :: do_pipeline ! the probabilistic pipeline: the fill and the selection per batch, in this process
  contains
    procedure :: print_flags
end type refine3D_ctrl

contains

    ! readout: the probabilistic assignment's readout record (the caller stores the state readout for the statistics
    ! file); empty in the other modes
    subroutine refine3D_exec( params, build, cline, which_iter, converged, l_write_partial_recs, readout )
        use simple_cartft_calc,    only: cartft_calc
        use simple_memory_monitor, only: mem_report
        class(parameters),  target,   intent(inout) :: params
        class(builder),     target,   intent(inout) :: build
        class(cmdline),               intent(inout) :: cline
        integer,                      intent(in)    :: which_iter
        logical,                      intent(inout) :: converged
        logical,                      intent(in)    :: l_write_partial_recs
        type(prob_readout), optional, intent(out)   :: readout
        class(parameters),       pointer             :: p_ptr
        class(builder),          pointer             :: b_ptr
        class(eul_prob_tab),     allocatable, target :: eulprob_obj_part ! the part's assignment (a neighbourhood table on the pipeline's prob_neigh route)
        type(prob_insert_poses), target              :: extra_poses      ! the weighted insertion's poses of this part (topk > 1)
        type(matcher_gpu_pass),  target              :: gpu_pass         ! the pass's route, budget and traffic, and its steps on the card
        logical        :: l_match_step, l_view_step, l_card_resid, l_card_view_resid
        integer(int64) :: gpu_cache_active, gpu_cache_left
        type :: strategy3D_per_ptcl
            class(strategy3D), pointer :: ptr => null()
        end type strategy3D_per_ptcl
        type(strategy3D_per_ptcl), allocatable :: strategy3Dsrch(:)
        type(strategy3D_spec),     allocatable :: strategy3Dspecs(:)
        type(image),               allocatable :: ptcl_match_imgs(:), ptcl_match_imgs_pad(:)
        integer,                   allocatable :: batches(:,:), cnt_greedy(:), cnt_all(:), pinds(:)
        real,                      allocatable :: incr_shifts(:,:)
        ! the committed poses' view solves (cont_view): a valid solve's point gives the sigma2 residual on its own section;
        type(view_solve),  allocatable         :: view_sol(:)
        integer,           allocatable         :: disk_njoint_b(:) ! per particle of the batch: continuous solves the disk demoted
        type(cartft_calc), allocatable, target :: cftc_view        ! the B-spline references of the view refinement (cont_view)
        integer(int64)          :: view_counts(4) ! view solves, sections cut, cost evaluations, those on the device
        integer(int64)          :: disk_njoint
        type(ori)               :: orientation
        type(refine3D_ctrl)     :: ctrl
        real                    :: frac_greedy
        integer                 :: nbatches, batchsz_max, batch_start, batch_end, batchsz
        integer                 :: iptcl, fnr, ithr, iptcl_batch, iptcl_map, ibatch, nptcls2update, alloc_status
        type(memory_sample)     :: rec_sample
        type(allocation_record) :: alloc          ! a planned part's allocation
        character(len=:), allocatable :: launch_cores ! the cores the process may run on before its first region
        logical        :: l_alloc
        integer        :: band_used(2)
        integer(int64) :: held_start ! the process's footprint when the pass starts
        logical        :: has_been_searched
        logical        :: l_map_classic
        ! benchmarking
        integer(int64)          :: peak_rss, rss_after_teardown, rss_after_reconstruction
        real(real64)            :: peak_rss_gib, rss_after_teardown_gib, rss_after_reconstruction_gib
        integer(timer_int_kind) :: t_startup, t_build_batch_ptcls, t_prep_orisrch, t_align, t_rec, t_tot, t_projio
        integer(timer_int_kind) :: t_alloc_ptcl_imgs
        integer(timer_int_kind) :: t_prep_refs, t_memoize_refs, t_sigma2_write
        real(timer_int_kind)    :: rt_startup, rt_build_batch_ptcls, rt_prep_orisrch, rt_align, rt_rec, rt_tot, rt_projio
        real(timer_int_kind)    :: rt_alloc_ptcl_imgs
        real(timer_int_kind)    :: rt_prep_refs, rt_memoize_refs, rt_rec_accum, rt_rec_write, rt_sigma2_write
        type(ptcl_read_counts)  :: reads0, reads_srch, reads_rec, reads_fill
        type(ptcl_read_session) :: reads
        integer(int64)          :: buffer_budget, buffer_bytes
        integer(int64)          :: gpu_resident ! the device's resident bytes once the references are loaded
        integer                 :: buffer_status
        integer(timer_int_kind) :: t_fill, t_cart_refs
        real(timer_int_kind)    :: rt_fill, rt_cart_refs
        ! busy time of the search per thread, and the Cartesian solves' work per thread
        type(cartft_pose_work), allocatable :: cont_work(:)
        real(dp),               allocatable :: ts_thr(:)
        integer,                allocatable :: pinds_glob(:)
        type(cartft_pose_work)  :: cont_work_sum
        real(dp)                :: ts_search, wall_search, t_region, t_ptcl
        integer(int64)          :: cart_ref_bytes, pipeline_bytes, pipeline_budget, fixed_bytes, particle_bytes
        integer                 :: nthr_team
        real(timer_int_kind)    :: rt_fill_tab, rt_assign
        type(prob_fill_profile) :: fill_prof
        integer(timer_int_kind) :: t_fill_tab, t_assign
        real                    :: lp_cone
        integer                 :: neff_nglob, neff_rank0
        p_ptr => params
        b_ptr => build
        call check_pass_team('refine3D_exec')
        ! the weighted insertion's cone bounds its rim displacement by the matching low-pass limit when the command
        ! line sets one (the stage entries); without one the pre-step's own parameters held the default limit, which
        ! never bound a cone, while the strategy's lp at a later iteration is the previous iteration's adopted band
        lp_cone = 0.
        if( cline%defined('lp') ) lp_cone = cline%get_rarg('lp')
        rss_after_teardown      = -1_int64
        rss_after_reconstruction = -1_int64
        rt_cart_refs   = 0.
        cart_ref_bytes = 0_int64
        held_start = get_current_footprint_bytes()
        call init_ctrl()
        converged = .false.
        l_card_resid = .false.
        l_card_view_resid = .false.
        ! a part of a planned layout takes its budgets, threads and GPU share from its allocation record
        l_alloc = .false.
        if( p_ptr%l_distr_worker )then
            call alloc%read_part(alloc_status)
            l_alloc = alloc_status == 0
            if( l_alloc ) launch_cores = cpu_list(.false.)
        endif
        if( ctrl%do_bench )then
            t_startup = tic()
            t_tot     = t_startup
        endif
        call ensure_even_odd_partition()
        has_been_searched = .not. b_ptr%spproj%is_virgin_field(p_ptr%oritype)
        ! the band limit of the pass travels with its references (6.6): a Cartesian pass reads
        ! its reference volumes here, before an empty partition's sigma2 output needs it
        if( p_ptr%l_cart_refine )then
            if( ctrl%do_bench ) t_cart_refs = tic()
            call read_cart_refvols(p_ptr, b_ptr)
            if( ctrl%do_bench )then
                rt_cart_refs   = toc(t_cart_refs)
                cart_ref_bytes = b_ptr%cftc%get_ref_bytes()
            endif
        else
            call adopt_reprojection_model_range(p_ptr, b_ptr)
        endif
        call sample_particles_for_update( pinds, nptcls2update )
        if( nptcls2update < 1 )then
            ! An empty partition: no missing particle to update, or (in a
            ! distributed worker only) no active particle in the range or none
            ! of a sample drawn over the whole project. Partitions balance the
            ! active particles, so this is rare, but it is valid.
            ! The master still expects every partition's outputs, so emit the
            ! unchanged committed sigma2 slice (canonical consolidation needs
            ! one range per partition), the range's orientations
            ! (merge_algndocs), zero PCG raw accumulators when partial
            ! reconstructions are written (gridding partials may be absent),
            ! and JOB_FINISHED: an empty update is a valid transaction rather
            ! than a missing-file failure.
            if( p_ptr%l_update_missing )then
                write(logfhandle,'(A)') '>>> MATCH3D: no missing particles selected for update'
            else
                write(logfhandle,'(A)') '>>> MATCH3D: no particles of this partition selected for update'
            endif
            if( ctrl%do_emit_sigma )then
                call prep_sigmas_objfun(p_ptr, b_ptr)
                call b_ptr%esig%write_sigma2
            endif
            call maybe_write_orientations()
            if( ctrl%do_write_partial_recs ) call write_partial_recs(params, build, cline, pinds)
            ! the master merges every part's readout record: an empty part's is zero
            if( ctrl%do_pipeline .and. p_ptr%l_distr_worker ) call write_empty_readout()
            converged = .true.
            call b_ptr%cftc%kill
            call qsys_declare_part_finished(p_ptr, string('simple_strategy3D_matcher :: refine3D_exec'))
            return
        endif
        call prepare_particles_batches( nptcls2update )
        if( ctrl%do_bench )then
            ! the Cartesian reference read is reported as reference preparation
            rt_startup = toc(t_startup) - rt_cart_refs
            rt_build_batch_ptcls = 0.0
            rt_alloc_ptcl_imgs   = 0.0
            rt_prep_refs = 0.0
            rt_memoize_refs      = 0.0
            rt_prep_orisrch      = 0.0
            rt_align             = 0.0
            rt_projio            = 0.0
            rt_rec               = 0.0
            rt_rec_accum         = 0.0
            rt_rec_write         = 0.0
        endif
        call prepare_refs_sigmas_and_pftc()
        ! the band the pass allocates for: the reprojection model's, which a stage's first iteration may widen
        band_used = p_ptr%kfromto
        if( .not. p_ptr%l_cart_refine ) band_used = b_ptr%pftc%get_kfromto()
        if( ctrl%do_bench ) t_memoize_refs = tic()
        ! the memoized reference terms: the fill of the pipeline scores with them
        gpu_resident = 0_int64
        if( .not. p_ptr%l_cart_refine ) call build%pftc%memoize_refs(eulspace=build%eulspace)
        ! the view cost's device loaded its references when it was adopted; the matching device loads with the pipeline
        call gpu_pass%note_resident
        gpu_resident = gpu_pass%resident
        ! the phase peaks: references (with the device upload), alignment, partial reconstruction
        call mem_report('match.refs.end', boundary=.true.)
        if( ctrl%do_bench )then
            rt_memoize_refs = toc(t_memoize_refs)
            t_prep_orisrch  = tic()
        endif
        call prep_strategy3D(p_ptr, b_ptr)
        ! the polar shift map of the classic modes under the key
        l_map_classic = p_ptr%l_centring .and. p_ptr%l_doshift .and. .not. str_has_substr(p_ptr%refine, 'prob')
        if( l_map_classic ) call setup_shiftmap_srch(p_ptr, b_ptr)
        allocate(strategy3Dspecs(batchsz_max), strategy3Dsrch(batchsz_max))
        if( ctrl%do_pipeline ) call begin_pipeline()
        if( ctrl%do_bench )then
            rt_prep_orisrch     = toc(t_prep_orisrch)
            rt_build_batch_ptcls= 0.0
            rt_align            = 0.0
            rt_fill_tab         = 0.0
            rt_assign           = 0.0
        endif
        ! per-thread counters of the team the search runs on
        nthr_team = omp_get_max_threads()
        allocate(cnt_greedy(nthr_team), cnt_all(nthr_team), source=0)
        allocate(cont_work(nthr_team), ts_thr(nthr_team))
        ts_thr      = 0._dp
        wall_search = 0._dp
        if( .not. p_ptr%l_cart_refine )then
            call b_ptr%spproj_field%set_all2single('cont_inpl_attempted', 0.)
            call b_ptr%spproj_field%set_all2single('cont_inpl_improved',  0.)
        endif
        allocate(incr_shifts(2,batchsz_max), source=0.0)
        allocate(view_sol(batchsz_max))
        allocate(disk_njoint_b(batchsz_max), source=0)
        disk_njoint     = 0_int64
        view_counts     = 0_int64
        call reads%new(p_ptr)
        call reads%expect(pinds(1:nptcls2update))
        ! the share read once into the particle buffer, for the batches and the reconstruction below; a cropped
        ! reconstruction keeps the records the batches make instead, and the batches read the stacks
        if( ctrl%do_bench )then
            t_fill     = tic()
            reads_fill = ptcl_read_counts_now()
        endif
        ! the alignment context takes its estimated share of the budget first; the buffer gets the remainder
        buffer_budget = pipeline_budget
        if( ctrl%do_pipeline ) buffer_budget = max(0_int64,buffer_budget-pipeline_bytes)
        if( ctrl%do_buffer_records )then
            buffer_status = open_record_buffer(p_ptr, nptcls2update, pinds, buffer_budget)
        else
            buffer_status = fill_pass_buffer(p_ptr, b_ptr, reads, nptcls2update, pinds, buffer_budget)
        endif
        buffer_bytes  = pass_buffer_bytes()
        if( ctrl%do_bench )then
            rt_fill    = toc(t_fill)
            reads_fill = ptcl_read_counts_since(reads_fill)
            reads0     = ptcl_read_counts_now()
        endif
        do ibatch = 1, nbatches
            batch_start = batches(ibatch,1)
            batch_end   = batches(ibatch,2)
            batchsz     = batch_end - batch_start + 1
            incr_shifts(:,1:batchsz) = 0.0
            call build_batch_particles_local()
            if( ctrl%do_pipeline ) call pipeline_batch()
            if( ctrl%do_bench ) t_align = tic()
            t_region = omp_get_wtime()
            ! a particle's cost varies, so the schedule is dynamic: a particle is searched whole by one thread, so the
            ! order changes only which thread, and so which random draws, it meets
            disk_njoint_b = 0
            !$omp parallel do default(shared) private(iptcl,iptcl_batch,iptcl_map,ithr,t_ptcl) firstprivate(orientation) &
            !$omp schedule(dynamic) proc_bind(close)
            do iptcl_batch = 1, batchsz
                t_ptcl        = omp_get_wtime()
                iptcl_map     = batch_start + iptcl_batch - 1
                iptcl         = pinds(iptcl_map)
                ithr          = omp_get_thread_num() + 1
                cnt_all(ithr) = cnt_all(ithr) + 1
                strategy3Dspecs(iptcl_batch)%iptcl     = iptcl
                strategy3Dspecs(iptcl_batch)%iptcl_map = iptcl_map
                if( ctrl%do_prob_align )then
                    strategy3Dspecs(iptcl_batch)%eulprob_obj_part => eulprob_obj_part
                    if( extra_poses%nptcls > 0 ) strategy3Dspecs(iptcl_batch)%extra_poses => extra_poses
                endif
                call choose_and_run_strategy(iptcl, iptcl_batch, ithr, has_been_searched)
                if( ctrl%do_emit_sigma .and. .not. p_ptr%l_cart_refine )then
                    if( view_sol(iptcl_batch)%evaluated )then
                        ! a valid view solve: the residual at its point on its own section (the seed when it did not improve);
                        ! where the view device holds the batch, after the loop in one call
                        if( .not. l_card_view_resid )then
                            call b_ptr%esig%calc_sigma2(b_ptr%pcont, iptcl, view_sol(iptcl_batch)%state, &
                                &b_ptr%pftc%ptcl_iseven(iptcl), view_sol(iptcl_batch)%rref, view_sol(iptcl_batch)%x)
                        endif
                    else if( .not. l_card_resid )then
                        call b_ptr%spproj_field%get_ori(iptcl, orientation)
                        call orientation%set_shift(incr_shifts(:,iptcl_batch))
                        call b_ptr%esig%calc_sigma2(b_ptr%pftc, iptcl, orientation, 'proj', eulspace=b_ptr%eulspace)
                    endif
                endif
                ts_thr(ithr) = ts_thr(ithr) + (omp_get_wtime() - t_ptcl)
            enddo
            !$omp end parallel do
            if( l_card_resid .and. ctrl%do_emit_sigma ) call batch_residuals_on_card()
            if( l_card_view_resid .and. ctrl%do_emit_sigma ) call batch_view_residuals_on_card()
            disk_njoint = disk_njoint + int(sum(disk_njoint_b(1:batchsz)),int64)
            wall_search = wall_search + (omp_get_wtime() - t_region)
            if( ctrl%do_bench ) rt_align = rt_align + toc(t_align)
        enddo
        ts_search = sum(ts_thr)
        do ithr = 1, nthr_team
            call cont_work_sum%add(cont_work(ithr))
        enddo
        if( ctrl%do_pipeline )then
            call eulprob_obj_part%set_disk_readout(disk_njoint)
            call eulprob_obj_part%close_assignment
            if( present(readout) ) readout = eulprob_obj_part%get_readout()
            if( ctrl%do_bench ) fill_prof = eulprob_obj_part%get_fill_profile()
        endif
        call reads%kill
        call seal_record_buffer
        if( ctrl%do_bench ) reads_srch = ptcl_read_counts_since(reads0)
        frac_greedy = 0.0
        if( any(cnt_greedy > 0) .and. any(cnt_all > 0) )then
            frac_greedy = real(sum(cnt_greedy)) / real(sum(cnt_all))
        endif
        ! a continuous followup pass leaves the greedy fraction of the discrete search it follows
        if( .not. p_ptr%l_cont_followup ) call b_ptr%spproj_field%set_all2single('frac_greedy', frac_greedy)
        rt_sigma2_write = 0.0
        if( ctrl%do_emit_sigma )then
            if( ctrl%do_bench ) t_sigma2_write = tic()
            call b_ptr%esig%write_sigma2
            if( ctrl%do_bench ) rt_sigma2_write = toc(t_sigma2_write)
        endif
        call maybe_write_orientations()
        do iptcl_batch = 1, batchsz_max
            nullify(strategy3Dsrch(iptcl_batch)%ptr)
        enddo
        deallocate(strategy3Dsrch, strategy3Dspecs, batches)
        deallocate(cnt_greedy, cnt_all, incr_shifts, cont_work, ts_thr)
        if( allocated(eulprob_obj_part) )then
            call eulprob_obj_part%kill
            deallocate(eulprob_obj_part)
        endif
        call clean_strategy3D
        call b_ptr%kill_strategy3D_tbox
        call b_ptr%vol%kill
        call orientation%kill
        call clean_batch_particles3D(b_ptr, ptcl_match_imgs, ptcl_match_imgs_pad)
        if( allocated(b_ptr%pcont) )then
            call b_ptr%pcont%get_counts(view_counts(1), view_counts(2), view_counts(3), view_counts(4))
            if( b_ptr%pcont%on_device() ) write(logfhandle,'(A)') '>>> GPU DEVICE       '//b_ptr%pcont%describe_device()
            call b_ptr%pcont%kill
            deallocate(b_ptr%pcont)
        endif
        if( allocated(cftc_view) )then
            call cftc_view%kill
            deallocate(cftc_view)
        endif
        call b_ptr%cftc%kill
        call mem_report('match.align.end', boundary=.true.)
        ! Registration is complete.  Release the all-state reprojection model,
        ! particle PFTs, memoized correlations, and PFTC thread workspaces
        ! before constructing the first state reconstruction.
        call b_ptr%pftc%kill
        if( b_ptr%pftc%exists() ) THROW_HARD('PFTC still allocated at reconstruction phase boundary')
        if( p_ptr%l_distr_worker ) call mem_report('worker.alignment.end', boundary=.true.)
        if( ctrl%do_bench ) rss_after_teardown = get_current_rss_bytes()
        if( ctrl%do_write_partial_recs )then
            if( ctrl%do_bench )then
                t_rec  = tic()
                reads0 = ptcl_read_counts_now()
            endif
            call write_partial_recs(params, build, cline, pinds, extra_poses, gpu_pass%ptcls)
            call gpu_pass%drop_particles
            gpu_resident = max(gpu_resident, gpu_pass%resident)
            if( ctrl%do_bench )then
                rt_rec_write = rt_rec_write + toc(t_rec)
                reads_rec    = ptcl_read_counts_since(reads0)
            endif
        endif
        call extra_poses%kill
        call release_pass_buffer
        call b_ptr%esig%kill
        ! a resident lane returns the library's cache when its part is done; a pass no lane runs returns it here
        if( .not. p_ptr%l_distr_worker .and. gpu_pass%on_gpu() ) call release_gpu_cache(gpu_cache_active, gpu_cache_left)
        call mem_report('match.rec.end', boundary=.true., sample=rec_sample)
        if( p_ptr%l_distr_worker ) call write_part_resources
        if( ctrl%do_bench ) rss_after_reconstruction = get_current_rss_bytes()
        call qsys_declare_part_finished(p_ptr, string('simple_strategy3D_matcher :: refine3D_exec'))
        if( ctrl%do_bench )then
            rt_rec = rt_rec_accum + rt_rec_write
            rt_tot = toc(t_tot)
            peak_rss = get_peak_rss_bytes()
            peak_rss_gib = -1.0_real64
            if( peak_rss >= 0_int64 ) peak_rss_gib = real(peak_rss,real64) / real(GIB,real64)
            rss_after_teardown_gib = -1.0_real64
            if( rss_after_teardown >= 0_int64 )then
                rss_after_teardown_gib = real(rss_after_teardown,real64) / real(GIB,real64)
            endif
            rss_after_reconstruction_gib = -1.0_real64
            if( rss_after_reconstruction >= 0_int64 )then
                rss_after_reconstruction_gib = real(rss_after_reconstruction,real64) / real(GIB,real64)
            endif
            ! every partition writes its own collision-free record so worker time,
            ! load imbalance and memory can be aggregated
            call write_bench_file
        endif

    contains

        ! the part's RESOURCES record: its iteration's demand beside its process's peak, before the master may go on
        subroutine write_part_resources
            use simple_refine3D_demand,  only: refine3D_part_demand
            use simple_resource_records, only: write_resources_record, measured_kind, write_resources_cores
            use simple_resource_demand,  only: demand
            use simple_defs_resources,   only: RES_SAFETY_PART
            type(demand)   :: d
            integer(int64) :: res, work, cache
            integer        :: band_cmd(2)
            logical        :: l_neigh
            ! a part that made a GPU budget is charged its work share and cache also after a refused device fell back to the
            ! CPU route; the references' bytes are those held while they were resident
            res   = gpu_resident
            work  = gpu_pass%budget%work_bytes()
            cache = gpu_pass%budget%cache_bytes()
            l_neigh = trim(ctrl%refine_mode) == 'prob_neigh'
            ! the estimate at the band the pass allocated for, the command's band restored after
            band_cmd       = p_ptr%kfromto
            p_ptr%kfromto  = band_used
            call refine3D_part_demand(p_ptr, nptcls2update, batchsz_max, nbatches, nthr_team, ctrl%do_pipeline .and. &
                &(.not. l_neigh .or. trim(p_ptr%prob_neigh_mode) == 'state'), .not. l_neigh, ctrl%do_buffer_records, &
                &res, work, cache, max(0_int64, held_start), gpu_pass%l_particles, d)
            p_ptr%kfromto = band_cmd
            if( .not. l_alloc )then
                call write_resources_record(d, p_ptr%which_iter, batchsz_max, nthr_team, &
                    &trim(ctrl%refine_mode)//'/'//int2str(p_ptr%box_crop), rec_sample%lifetime, &
                    &measured_kind(rec_sample, .true.), RES_SAFETY_PART, gpu_pass%traffic%peak_bytes(), gpu_pass%traffic%cache_bytes(), &
                    &part=p_ptr%part, numlen=p_ptr%numlen)
            else
                call write_resources_record(d, p_ptr%which_iter, batchsz_max, nthr_team, &
                    &trim(ctrl%refine_mode)//'/'//int2str(p_ptr%box_crop), rec_sample%lifetime, &
                    &measured_kind(rec_sample, .true.), RES_SAFETY_PART, gpu_pass%traffic%peak_bytes(), gpu_pass%traffic%cache_bytes(), &
                    &part=p_ptr%part, numlen=p_ptr%numlen, allocation=alloc%to_text())
                call write_resources_cores(p_ptr%which_iter, 'process at launch', launch_cores, part=p_ptr%part, &
                    &numlen=p_ptr%numlen)
                call write_resources_cores(p_ptr%which_iter, 'threads', cpu_list(.true.), part=p_ptr%part, &
                    &numlen=p_ptr%numlen)
            endif
            call d%kill
        end subroutine write_part_resources

        subroutine write_bench_file
            call open_bench_report(fnr, 'REFINE3D', iter=which_iter, part=p_ptr%part, numlen=p_ptr%numlen)
            write(fnr,'(a)') '*** BENCHMARK CONTEXT ***'
            write(fnr,'(a,a)')  'match3D refine mode                 : ', trim(ctrl%refine_mode)
            write(fnr,'(a,l1)') 'match3D write partial outputs       : ', ctrl%do_write_partial_recs
            write(fnr,'(a,i0)') 'match3D nspace                      : ', p_ptr%nspace
            write(fnr,'(a,i0)') 'match3D nstates                     : ', p_ptr%nstates
            write(fnr,'(a,i0)') 'match3D kfrom                       : ', p_ptr%kfromto(1)
            write(fnr,'(a,i0)') 'match3D kto                         : ', p_ptr%kfromto(2)
            write(fnr,'(a,i0)') 'match3D process partition           : ', p_ptr%part
            write(fnr,'(a,i0)') 'match3D process pid                 : ', p_ptr%pid
            write(fnr,'(a,i0)') 'match3D nparts                      : ', p_ptr%nparts
            write(fnr,'(a,i0)') 'match3D worker threads              : ', p_ptr%nthr
            write(fnr,'(a,i0)') 'match3D batches                     : ', nbatches
            write(fnr,'(a,i0)') 'match3D largest batch (particles)   : ', batchsz_max
            write(fnr,'(a,i0)') 'match3D box                         : ', p_ptr%box
            write(fnr,'(a,i0)') 'match3D box_crop                    : ', p_ptr%box_crop
            write(fnr,'(a,i0)') 'match3D maxits_rec                  : ', p_ptr%maxits_rec
            write(fnr,'(a,es12.4)') 'match3D rtol                        : ', p_ptr%rtol
            write(fnr,'(a,i0)') 'match3D peak RSS (bytes)            : ', peak_rss
            write(fnr,'(a,f0.3)') 'match3D peak RSS (GiB)              : ', peak_rss_gib
            write(fnr,'(a,i0)') 'match3D RSS after align teardown (bytes): ', rss_after_teardown
            write(fnr,'(a,f0.3)') 'match3D RSS after align teardown (GiB)  : ', rss_after_teardown_gib
            write(fnr,'(a,i0)') 'match3D RSS after reconstruction (bytes): ', rss_after_reconstruction
            write(fnr,'(a,f0.3)') 'match3D RSS after reconstruction (GiB)  : ', rss_after_reconstruction_gib
            write(fnr,'(a,i0)') 'match3D node memory in use (bytes)  : ', get_node_mem_in_use_bytes()
            call write_sigma2_bench_context(fnr, 'match3D', nptcls2update)
            write(fnr,'(a,a)') 'match3D compute route               : ', gpu_pass%route%describe()
            if( gpu_pass%on_gpu() )then
                write(fnr,'(a,a)') 'match3D GPU budget                  : ', gpu_pass%budget%describe()
                write(fnr,'(a,i0)') 'match3D GPU share (bytes)           : ', gpu_pass%budget%share_bytes()
                ! what the memory rule reads: the peak less the resident references against the work share
                write(fnr,'(a,i0)') 'match3D GPU tile (bytes)            : ', gpu_pass%budget%tile_bytes()
                write(fnr,'(a,i0)') 'match3D GPU work share (bytes)      : ', gpu_pass%budget%work_bytes()
                write(fnr,'(a,i0)') 'match3D GPU resident (bytes)        : ', gpu_resident
                write(fnr,'(a,i0)') 'match3D GPU kept observations (bytes): ', gpu_pass%kept_bytes
                write(fnr,'(a,i0)') 'match3D GPU batches with kept observations: ', gpu_pass%kept_batches
                write(fnr,'(a,i0)') 'match3D GPU batches prepared again  : ', gpu_pass%kept_refused
            endif
            ! the device works inside the table fill of a pass with a table and inside the searches of one without:
            ! its busy fraction is of that wall
            call gpu_pass%traffic%write_bench(fnr, 'match3D', wall=real(merge(rt_fill_tab, rt_align, ctrl%do_pipeline), real64))
            write(fnr,'(a,i0)') 'match3D particle buffer budget (bytes): ', buffer_budget
            write(fnr,'(a,i0)') 'match3D particle buffer (bytes)     : ', buffer_bytes
            write(fnr,'(a,a)')  'match3D particle buffer             : ', pass_buffer_status_name(buffer_status)
            call write_ptcl_read_bench_context(fnr, 'match3D buffer fill', reads_fill)
            call write_ptcl_read_bench_context(fnr, 'match3D search', reads_srch)
            call write_ptcl_read_bench_context(fnr, 'match3D reconstruction', reads_rec)
            if( p_ptr%l_cart_refine .or. p_ptr%l_cont_view ) &
                &write(fnr,'(a,i0)') 'match3D Cartesian reference bytes   : ', cart_ref_bytes
            if( p_ptr%l_cont_view )then
                write(fnr,'(a,a)')  'match3D continuous view solver      : ', trim(p_ptr%cont_view)
                write(fnr,'(a,f0.3)') 'match3D view pass wall seconds      : ', fill_prof%view_wall
                write(fnr,'(a,f0.3)') 'match3D view pass thread seconds    : ', fill_prof%view_thread_seconds
                write(fnr,'(a,f0.3)') 'match3D view solves per particle    : ', real(view_counts(1),dp)/max(1,nptcls2update)
                write(fnr,'(a,i0)') 'match3D view solves                 : ', view_counts(1)
                write(fnr,'(a,i0)') 'match3D view sections cut           : ', view_counts(2)
                write(fnr,'(a,i0)') 'match3D view cost evaluations       : ', view_counts(3)
                write(fnr,'(a,i0)') 'match3D view evaluations on the GPU : ', view_counts(4)
                write(fnr,'(a,i0)') 'match3D view evaluation rounds      : ', fill_prof%view_rounds
                write(fnr,'(a,f0.3)') 'match3D view evaluation wall seconds: ', fill_prof%view_eval_wall
                if( view_counts(1) > 0_int64 )then
                    write(fnr,'(a,f0.3)') 'match3D view improved solve fraction: ', real(fill_prof%view_improved,dp)/real(view_counts(1),dp)
                    write(fnr,'(a,f0.3)') 'match3D view sections per solve     : ', real(view_counts(2),dp)/real(view_counts(1),dp)
                    write(fnr,'(a,f0.3)') 'match3D view evaluations per solve  : ', real(view_counts(3),dp)/real(view_counts(1),dp)
                endif
            endif
            write(fnr,'(a)') ''
            write(fnr,'(a)') '*** TIMINGS (s) ***'
            write(fnr,'(a,1x,f0.2)') 'match3D startup/setup              :', rt_startup
            write(fnr,'(a,1x,f0.2)') 'match3D particle buffer fill       :', rt_fill
            write(fnr,'(a,1x,f0.2)') 'match3D particle reading           :', reads_srch%rt_read
            write(fnr,'(a,1x,f0.2)') 'match3D particle preparation       :', &
                &rt_build_batch_ptcls + rt_alloc_ptcl_imgs - reads_srch%rt_read
            write(fnr,'(a,1x,f0.2)') 'match3D reference preparation      :', rt_prep_refs + rt_memoize_refs + rt_cart_refs
            if( ctrl%do_pipeline )then
                write(fnr,'(a,i0)') 'match3D pipeline context (bytes)    : ', pipeline_bytes
                write(fnr,'(a,i0)') 'match3D pipeline budget (bytes)     : ', pipeline_budget
                write(fnr,'(a,1x,f0.2)') 'match3D table fill                 :', rt_fill_tab
                write(fnr,'(a,1x,f0.2)') 'match3D assignment                 :', rt_assign
                call write_fill_profile_bench(fnr, 'match3D', fill_prof, p_ptr%nstates)
            endif
            write(fnr,'(a,1x,f0.2)') 'match3D orientation search         :', rt_prep_orisrch + rt_align
            write(fnr,'(a,1x,f0.2)') 'match3D project metadata I/O       :', rt_projio
            write(fnr,'(a,1x,f0.2)') 'match3D partial reconstruction     :', rt_rec
            write(fnr,'(a,1x,f0.2)') 'match3D partial rec particle reading:', reads_rec%rt_read
            write(fnr,'(a,1x,f0.2)') 'match3D partial reconstruction thread-s:', rt_rec * real(p_ptr%nthr, kind(rt_rec))
            call write_sigma2_bench_timings(fnr, 'match3D', rt_sigma2_write)
            write(fnr,'(a,1x,f0.2)') 'match3D total time                 :', rt_tot
            write(fnr,'(a,1x,f0.2)') 'match3D total thread-s             :', rt_tot * real(p_ptr%nthr, kind(rt_tot))
            write(fnr,'(a,1x,f0.2)') 'match3D % accounted for            :', &
                &((rt_startup + rt_fill + rt_build_batch_ptcls + rt_alloc_ptcl_imgs + rt_prep_refs + rt_cart_refs + &
                &  rt_memoize_refs + rt_prep_orisrch + rt_fill_tab + rt_assign + rt_align + rt_projio + rt_rec + &
                &  rt_sigma2_write) / rt_tot) * 100.
            write(fnr,'(a)') ''
            write(fnr,'(a)') '*** THREAD-SECONDS (summed over threads; not wall time) ***'
            write(fnr,'(a,1x,f0.2)') 'match3D search                     :', ts_search
            write(fnr,'(a,1x,f0.2)') 'match3D search region wall time    :', wall_search
            write(fnr,'(a,1x,i0)')   'match3D search threads             :', nthr_team
            if( wall_search > 0._dp )then
                write(fnr,'(a,1x,f0.3)') 'match3D search load balance        :', ts_search / (wall_search * real(nthr_team,dp))
            endif
            if( p_ptr%l_cart_refine )then
                write(fnr,'(a)') ''
                call cont_work_sum%write_bench(fnr, 'match3D', ts_search)
            endif
            call fclose(fnr)
        end subroutine write_bench_file

        subroutine init_ctrl()
            ctrl%refine_mode   = trim(p_ptr%refine)
            ctrl%oritype       = trim(p_ptr%oritype)
            ctrl%do_prob_align = p_ptr%l_prob_align_mode
            ctrl%do_bench      = L_BENCH_GLOB
            ctrl%do_sigma_mode = (ctrl%refine_mode == 'sigma')
            ctrl%do_emit_sigma = p_ptr%cc_objfun == OBJFUN_EUCLID .or. trim(p_ptr%cc_emit_sigma) == 'yes'
            ctrl%do_write_oris = .not. ctrl%do_sigma_mode
            select case(ctrl%refine_mode)
                case('eval','sigma')
                    ctrl%do_write_partial_recs = .false.
                case default
                    ctrl%do_write_partial_recs = l_write_partial_recs
            end select
            ! the polar batches make the cropped reconstruction's observations from their own transforms
            ctrl%do_buffer_records = ctrl%do_write_partial_recs .and. p_ptr%box_crop < p_ptr%box .and. &
                &.not. p_ptr%l_cart_refine
            ! the probabilistic pipeline runs on the caller's project, in shared memory and in every distributed part
            ! alike (the master draws the sample, a part reproduces its share and publishes its readouts)
            ctrl%do_pipeline = ctrl%do_prob_align
        end subroutine init_ctrl

        ! a worker stops without halves; shared memory makes the project's partition
        subroutine ensure_even_odd_partition()
            call ensure_field_halves(b_ptr%spproj, p_ptr%oritype, p_ptr%projfile)
        end subroutine ensure_even_odd_partition

        ! a part without a sampled particle publishes a zero readout record (the master merges every part's and takes
        ! the reference count and topk from the parts that assigned)
        subroutine write_empty_readout()
            type(prob_readout) :: rec
            rec%route = merge(PROB_READOUT_3D_NEIGH, PROB_READOUT_3D_DENSE, trim(ctrl%refine_mode) == 'prob_neigh')
            call write_prob_readout(rec, prob_readout_fname(p_ptr%part, p_ptr%numlen))
        end subroutine write_empty_readout

        subroutine sample_particles_for_update( pinds_local, nptcls )
            integer, allocatable, intent(out) :: pinds_local(:)
            integer,              intent(out) :: nptcls
            if( allocated(pinds_local) ) deallocate(pinds_local)
            if( p_ptr%l_cont_followup )then
                ! the continuous followup pass refines the particle sample of the discrete pass it follows
                call b_ptr%spproj_field%sample4update_reprod([p_ptr%fromp,p_ptr%top], nptcls, pinds_local, &
                    &allow_empty=p_ptr%l_distr_worker)
            else if( ctrl%do_prob_align )then
                if( p_ptr%l_update_missing )then
                    THROW_HARD('update_missing requires matcher-owned assignment; use a non-probabilistic refine mode')
                endif
                if( p_ptr%l_distr_worker )then
                    ! the distributed master drew this iteration's sample over the whole project (keyed); the part
                    ! reproduces its share (a partition may hold none of it) and notes its place in the sample for
                    ! the n_eff readout's rows, chosen by global rank
                    call b_ptr%spproj_field%sample4update_reprod([p_ptr%fromp,p_ptr%top], nptcls, pinds_local, &
                        &allow_empty=.true.)
                    call b_ptr%spproj_field%sample4update_reprod([1,p_ptr%nptcls], neff_nglob, pinds_glob, &
                        &allow_empty=.true.)
                    neff_rank0 = count(pinds_glob < p_ptr%fromp)
                    deallocate(pinds_glob)
                else
                    ! the project owner draws the iteration's sample (keyed) and prints the disk set
                    call sample_ptcls4prob3D(p_ptr, b_ptr, nptcls, pinds_local)
                    neff_nglob = nptcls
                    neff_rank0 = 0
                endif
            else if( p_ptr%l_distr_worker .and. master_draws_sample3D(p_ptr) )then
                ! the distributed master drew this iteration's sample over the whole project
                call b_ptr%spproj_field%sample4update_reprod([p_ptr%fromp,p_ptr%top], nptcls, pinds_local, &
                    &allow_empty=.true.)
            else
                call sample_ptcls4iter3D(p_ptr, b_ptr, [p_ptr%fromp,p_ptr%top], nptcls, pinds_local, &
                    &allow_empty=p_ptr%l_distr_worker)
            endif
        end subroutine sample_particles_for_update

        ! the batches; the pipeline's capacity is planned from the parameters as they are here: the band is the
        ! command's (the model's, adopted in prepare_refs_sigmas_and_pftc, may differ) and the diagnostic's second
        ! model is assumed whenever it could be read, so the estimate is conservative, not exact
        subroutine prepare_particles_batches( nptcls )
            integer, intent(in) :: nptcls
            integer :: nrefs, nthreads, preferred
            batchsz_max     = min(nptcls, p_ptr%nthr * BATCHTHRSZ)
            if( l_alloc )then
                pipeline_budget = ptcl_buffer_budget(p_ptr, b_ptr, alloc)
            else
                pipeline_budget = ptcl_buffer_budget(p_ptr, b_ptr)
            endif
            if( ctrl%do_pipeline )then
                nrefs = p_ptr%nspace * p_ptr%nstates
                if( p_ptr%l_prob_post_diag .and. trim(p_ptr%mirr_proj) == 'no' ) nrefs = 2*nrefs
                nthreads = 1
                !$ nthreads = omp_get_max_threads()
                call matcher_memory_terms(p_ptr, nrefs, nptcls, nthreads, 0, fixed_bytes, particle_bytes)
                ! the dense table and the neighbourhood table's state mode (its representatives) score with the block
                ! kernel: its per-thread work
                if( trim(ctrl%refine_mode) /= 'prob_neigh' .or. trim(p_ptr%prob_neigh_mode) == 'state' )&
                    &fixed_bytes = fixed_bytes + matcher_block_kernel_bytes(p_ptr, nthreads)
                ! a pass that centres: the shift maps, and the dense fill's rows of them
                fixed_bytes = fixed_bytes + matcher_shiftmap_bytes(p_ptr, nthreads, trim(ctrl%refine_mode) /= 'prob_neigh')
                preferred   = batchsz_max
                batchsz_max = matcher_batch_capacity(nptcls, preferred, nthreads, pipeline_budget, fixed_bytes, particle_bytes)
                if( batchsz_max < preferred ) write(logfhandle,'(A,I0,A,I0,A,I0,A)') &
                    &'>>> MEMORY BUDGET: alignment batch reduced from ', preferred, ' to ', batchsz_max, &
                    &' particles (', pipeline_budget, ' bytes); refine3D_exec'
            endif
            nbatches    = 1 + (nptcls - 1) / batchsz_max
            batches     = split_nobjs_even(nptcls, nbatches)
            batchsz_max = maxval(batches(:,2)-batches(:,1)+1)
            if( ctrl%do_pipeline ) pipeline_bytes = fixed_bytes + int(batchsz_max,int64)*particle_bytes
        end subroutine prepare_particles_batches

        subroutine prepare_refs_sigmas_and_pftc()
            if( ctrl%do_bench ) t_prep_refs = tic()
            ! a Cartesian pass read its references at entry (build%cftc) and builds no polar data
            if( .not. p_ptr%l_cart_refine )then
                if( ctrl%do_pipeline )then
                    call read_reprojection_model(p_ptr, b_ptr, batchsz_max, diag_halves=p_ptr%l_prob_post_diag)
                else
                    call read_reprojection_model(p_ptr, b_ptr, batchsz_max)
                endif
                ! the continuous view refinement cuts B-spline sections from the Cartesian references
                if( p_ptr%l_cont_view )then
                    allocate(cftc_view)
                    call read_cart_refvols_view(p_ptr, b_ptr, cftc_view)
                    if( ctrl%do_bench ) cart_ref_bytes = cftc_view%get_ref_bytes()
                endif
            endif
            call prep_sigmas_objfun(p_ptr, b_ptr)
            ! the GPU form of this pass: the dense table's fill on the map path, the neighbourhood table's fill where it
            ! has one, and its continuous view solves
            l_match_step = .false.
            l_view_step  = .false.
            if( ctrl%do_pipeline .and. p_ptr%cc_objfun == OBJFUN_EUCLID .and. .not. p_ptr%l_cart_refine )then
                l_match_step = trim(ctrl%refine_mode) == 'prob' .and. p_ptr%l_centring .and. p_ptr%l_doshift .and.&
                    &.not. p_ptr%l_prob_post_diag
                l_view_step  = trim(ctrl%refine_mode) == 'prob_neigh' .and. p_ptr%l_cont_view
                if( trim(ctrl%refine_mode) == 'prob_neigh' ) l_match_step = neigh_match_form(p_ptr) /= NEIGH_MATCH_NONE
            endif
            if( l_alloc )then
                call gpu_pass%new(p_ptr, b_ptr, l_match_step, l_view_step, alloc)
            else
                call gpu_pass%new(p_ptr, b_ptr, l_match_step, l_view_step)
            endif
            ! particles prepared on the card keep their observations there: the host makes no records
            if( allocated(gpu_pass%ptcls) )then
                call gpu_pass%ptcls%keep_obs(ctrl%do_write_partial_recs)
                ctrl%do_buffer_records = .false.
            endif
            if( ctrl%do_bench ) rt_prep_refs = toc(t_prep_refs)
            if( ctrl%do_bench ) t_alloc_ptcl_imgs = tic()
            call alloc_ptcl_imgs(p_ptr, b_ptr, ptcl_match_imgs, ptcl_match_imgs_pad, batchsz_max)
            ! the Cartesian particle slots are those of one batch
            if( p_ptr%l_cart_refine ) call b_ptr%cftc%new_ptcls(batchsz_max)
            if( ctrl%do_bench ) rt_alloc_ptcl_imgs = toc(t_alloc_ptcl_imgs)
            call build%vol%kill
            call build%vol_odd%kill
            call build%vol2%kill
        end subroutine prepare_refs_sigmas_and_pftc

        ! the alignment context of the probabilistic pipeline: the part's table (dense or neighbourhood), the
        ! iteration's model from the complete incoming field, the weighted insertion's cone (topk > 1), the
        ! assignment opened; the context's memory against the budget, reported in the bench file
        subroutine begin_pipeline()
            if( trim(ctrl%refine_mode) == 'prob_neigh' )then
                allocate(eul_prob_tab_neigh :: eulprob_obj_part)
                select type( tab => eulprob_obj_part )
                    type is( eul_prob_tab_neigh )
                        call tab%new_neigh_pipeline(p_ptr, b_ptr, pinds)
                end select
            else
                allocate(eul_prob_tab :: eulprob_obj_part)
                call eulprob_obj_part%new_pipeline(p_ptr, b_ptr, pinds)
            endif
            call eulprob_obj_part%set_model_from_field
            ! the GPU route of the table: the pass loaded on the calculator's matching device, the fill the device's
            call gpu_pass%load_match(b_ptr, eulprob_obj_part)
            ! the residuals at grid poses come from the card where it holds the particles and the table's references
            ! a table left to the host reads the particles there: they are prepared and inserted on the host
            if( allocated(gpu_pass%ptcls) .and. .not. gpu_pass%l_match ) call gpu_pass%drop_particles
            l_card_resid      = allocated(gpu_pass%ptcls)
            l_card_view_resid = gpu_pass%l_view
            gpu_resident = gpu_pass%resident
            if( p_ptr%topk > 1 .and. .not. p_ptr%l_cont_view ) call eulprob_obj_part%set_insert_cone(insert_cone_from_fsc(p_ptr, lp_cone, l_report=.not. p_ptr%l_distr_worker))
            call eulprob_obj_part%open_assignment(nglob=neff_nglob, rank0=neff_rank0)
            if( pipeline_bytes > pipeline_budget )then
                write(logfhandle,'(A,I0,A,I0,A)') 'WARNING: the alignment context (', pipeline_bytes, &
                    &' bytes) exceeds the memory budget (', pipeline_budget, ' bytes); refine3D_exec'
            endif
        end subroutine begin_pipeline

        ! the batch's fill and selection: its rows filled on the prepared batch, each particle's pose drawn from its
        ! row, the extras laid out for the search to resolve
        subroutine pipeline_batch()
            if( ctrl%do_bench ) t_fill_tab = tic()
            call eulprob_obj_part%fill_tab_range(batch_start, batch_end)
            if( ctrl%do_bench )then
                rt_fill_tab = rt_fill_tab + toc(t_fill_tab)
                t_assign    = tic()
            endif
            call eulprob_obj_part%assign_batch(batch_start, batch_end)
            if( p_ptr%topk > 1 .and. .not. p_ptr%l_cont_view ) call extra_poses%setup_range(eulprob_obj_part%insert_tab, pinds, batch_start, batch_end)
            if( ctrl%do_bench ) rt_assign = rt_assign + toc(t_assign)
        end subroutine pipeline_batch

        ! The residuals of the batch's particles without a view solve, at their committed grid poses, in one call of
        ! the matching device on the particles the card holds; a pose whose reference the loaded table lacks is the host's
        subroutine batch_residuals_on_card()
            class(gpu_array), pointer :: hpft, hctf
            type(ori) :: o
            integer, allocatable :: slots(:), ips(:), irefs(:), irots(:)
            real,    allocatable :: shifts(:,:), resid(:,:)
            integer :: ib, ip, n, nheld, nkh, iref, irot
            real    :: shvec(2)
            call gpu_pass%ptcls%batch_in_hand(hpft, hctf, nheld, nkh)
            if( .not. associated(hpft) .or. nheld /= batchsz ) THROW_HARD('the card holds another batch; batch_residuals_on_card')
            allocate(slots(batchsz), ips(batchsz), irefs(batchsz), irots(batchsz), shifts(2,batchsz))
            n = 0
            do ib = 1, batchsz
                if( view_sol(ib)%evaluated ) cycle
                ip = pinds(batch_start + ib - 1)
                call b_ptr%spproj_field%get_ori(ip, o)
                if( o%isstatezero() ) cycle
                call o%set_shift(incr_shifts(:,ib))
                call b_ptr%esig%residual_pose(b_ptr%pftc, o, 'proj', iref, irot, shvec, b_ptr%eulspace)
                if( .not. b_ptr%pftc%match_has_ref(iref) )then
                    call b_ptr%esig%calc_sigma2(b_ptr%pftc, ip, o, 'proj', eulspace=b_ptr%eulspace)
                    cycle
                endif
                n           = n + 1
                slots(n)    = ib
                ips(n)      = ip
                irefs(n)    = iref
                irots(n)    = irot
                shifts(:,n) = shvec
            enddo
            call o%kill
            if( n < 1 ) return
            allocate(resid(band_used(1):band_used(2),n))
            call b_ptr%pftc%match_residuals(hpft, hctf, nkh, n, slots(1:n), ips(1:n), irefs(1:n), irots(1:n), shifts(:,1:n), resid)
            do ib = 1, n
                call b_ptr%esig%take_residual(ips(ib), resid(:,ib))
            enddo
        end subroutine batch_residuals_on_card

        ! The residuals of the batch's view-solved particles at their committed poses, in one call of the view device;
        ! the host's where the device no longer holds the batch
        subroutine batch_view_residuals_on_card()
            integer,  allocatable :: ips(:), states(:), ibs(:)
            real(dp), allocatable :: rrefs(:,:,:), xs(:,:)
            real,     allocatable :: resid(:,:)
            integer :: ib, n
            logical :: l_done
            n = count(view_sol(1:batchsz)%evaluated)
            if( n < 1 ) return
            allocate(ips(n), states(n), ibs(n), rrefs(3,3,n), xs(5,n), resid(band_used(1):band_used(2),n))
            n = 0
            do ib = 1, batchsz
                if( .not. view_sol(ib)%evaluated ) cycle
                n            = n + 1
                ibs(n)       = ib
                ips(n)       = pinds(batch_start + ib - 1)
                states(n)    = view_sol(ib)%state
                rrefs(:,:,n) = view_sol(ib)%rref
                xs(:,n)      = view_sol(ib)%x
            enddo
            call b_ptr%pcont%residuals_many(n, ips, states, rrefs, xs, resid, l_done)
            do ib = 1, n
                if( l_done )then
                    call b_ptr%esig%take_residual(ips(ib), resid(:,ib))
                else
                    call b_ptr%esig%calc_sigma2(b_ptr%pcont, ips(ib), states(ib), b_ptr%pftc%ptcl_iseven(ips(ib)), rrefs(:,:,ib), xs(:,ib))
                endif
            enddo
        end subroutine batch_view_residuals_on_card

        subroutine build_batch_particles_local()
            if( ctrl%do_bench ) t_build_batch_ptcls = tic()
            ! one read prepares the particles of the pass's representation(s)
            call build_batch_particles3D(p_ptr, b_ptr, batchsz, pinds(batch_start:batch_end), &
                ptcl_match_imgs, ptcl_match_imgs_pad, reads, gpu_pass%ptcls)
            ! a Cartesian strategy finds its particle's slot by particle index
            if( p_ptr%l_cart_refine ) call b_ptr%cftc%set_ptcl_inds(pinds(batch_start:batch_end))
            if( ctrl%do_bench ) rt_build_batch_ptcls = rt_build_batch_ptcls + toc(t_build_batch_ptcls)
        end subroutine build_batch_particles_local

        subroutine choose_and_run_strategy(iptcl, iptcl_batch, ithr, has_been_searched)
            integer, intent(in) :: iptcl, iptcl_batch, ithr
            logical, intent(in) :: has_been_searched
            type(ori) :: o_sigma ! procedure-local: thread-safe, unlike the host's orientation
            real      :: shift_before(2)
            ! a Cartesian pass refines continuously; the discrete modes search the polar grid
            if( p_ptr%l_cart_refine )then
                allocate(strategy3D_cont :: strategy3Dsrch(iptcl_batch)%ptr)
            else
                select case(ctrl%refine_mode)
                    case('shc')
                        ! under the key a particle that needs the disk scores every reference
                        if( .not. has_been_searched .or. on_disk_classic(iptcl) )then
                            allocate(strategy3D_greedy :: strategy3Dsrch(iptcl_batch)%ptr)
                            cnt_greedy(ithr) = cnt_greedy(ithr) + 1
                        else
                            if( ran3() < GREEDY_FREQ )then
                                allocate(strategy3D_greedy :: strategy3Dsrch(iptcl_batch)%ptr)
                                cnt_greedy(ithr) = cnt_greedy(ithr) + 1
                            else
                                allocate(strategy3D_shc :: strategy3Dsrch(iptcl_batch)%ptr)
                            endif
                        endif
                    case('eval')
                        allocate(strategy3D_eval               :: strategy3Dsrch(iptcl_batch)%ptr)
                    case('neigh')
                        allocate(strategy3D_greedy_sub         :: strategy3Dsrch(iptcl_batch)%ptr)
                    case('greedy')
                        allocate(strategy3D_greedy             :: strategy3Dsrch(iptcl_batch)%ptr)
                    case('greedy_inpl','shift')
                        allocate(strategy3D_greedy_inpl        :: strategy3Dsrch(iptcl_batch)%ptr)
                    case('prob','prob_neigh')
                        allocate(strategy3D_prob               :: strategy3Dsrch(iptcl_batch)%ptr)
                    case('sigma')
                        ! residual-only pass: no search, the particle's projection
                        ! direction is the closest one to its stored orientation.
                        ! A contained procedure reaches the HOST's orientation, not
                        ! the caller's OpenMP-private copy, so a procedure-local
                        ! ori is mandatory here (a shared ori is double-freed)
                        call b_ptr%spproj_field%get_ori(iptcl, o_sigma)
                        call b_ptr%spproj_field%set(iptcl, 'proj', closest_direction(b_ptr%eulspace, o_sigma))
                        call o_sigma%kill
                    case default
                        THROW_HARD('refinement mode: '//trim(ctrl%refine_mode)//' unsupported')
                end select
            endif
            if( associated(strategy3Dsrch(iptcl_batch)%ptr) )then
                call strategy3Dsrch(iptcl_batch)%ptr%new(p_ptr, strategy3Dspecs(iptcl_batch), b_ptr)
                ! the shift stored before the search: the origin of the increment the sigma2
                ! update needs (the shift the polar search object records as its previous shift)
                shift_before = b_ptr%spproj_field%get_2Dshift(iptcl)
                call strategy3Dsrch(iptcl_batch)%ptr%srch(b_ptr%spproj_field, ithr)
                ! the committed pose's view solve (cont_view): its point for the sigma2 residual
                view_sol(iptcl_batch)     = view_solve()
                select type( prob_srch => strategy3Dsrch(iptcl_batch)%ptr )
                    type is( strategy3D_prob )
                        disk_njoint_b(iptcl_batch) = prob_srch%s%get_disk_rejects()
                end select
                if( p_ptr%l_cont_view )then
                    select type( prob_srch => strategy3Dsrch(iptcl_batch)%ptr )
                        type is( strategy3D_prob )
                            call prob_srch%s%get_view_solution(view_sol(iptcl_batch))
                    end select
                endif
                if( p_ptr%l_cart_refine )then
                    select type( cont_srch => strategy3Dsrch(iptcl_batch)%ptr )
                        type is( strategy3D_cont )
                            call cont_srch%add_work(cont_work(ithr))
                    end select
                else
                    incr_shifts(:,iptcl_batch) = b_ptr%spproj_field%get_2Dshift(iptcl) - shift_before
                endif
                call strategy3Dsrch(iptcl_batch)%ptr%kill
                deallocate(strategy3Dsrch(iptcl_batch)%ptr)
                nullify(strategy3Dsrch(iptcl_batch)%ptr)
            endif
        end subroutine choose_and_run_strategy

        logical function on_disk_classic( iptcl )
            integer, intent(in) :: iptcl
            on_disk_classic = .false.
            if( l_map_classic ) on_disk_classic = ptcl_on_disk(p_ptr, b_ptr, iptcl)
        end function on_disk_classic

        subroutine maybe_write_orientations()
            if( .not. ctrl%do_write_oris ) return
            if( ctrl%do_bench ) t_projio = tic()
            if( p_ptr%top < p_ptr%fromp )then
                THROW_HARD('invalid output write range in refine3D_exec: TOP < FROMP')
            endif
            select case(ctrl%oritype)
                case('ptcl3D')
                    call binwrite_oritab(p_ptr%outfile, b_ptr%spproj, b_ptr%spproj_field, &
                        [p_ptr%fromp,p_ptr%top], isegment=PTCL3D_SEG)
                case('cls3D')
                    call binwrite_oritab(p_ptr%outfile, b_ptr%spproj, b_ptr%spproj_field, &
                        [p_ptr%fromp,p_ptr%top], isegment=CLS3D_SEG)
                case default
                    THROW_HARD('unsupported oritype: '//trim(ctrl%oritype)//'; refine3D_exec')
            end select
            p_ptr%oritab = p_ptr%outfile
            if( ctrl%do_bench ) rt_projio = toc(t_projio)
        end subroutine maybe_write_orientations

    end subroutine refine3D_exec

    ! debugging convenience function
    subroutine print_flags( ctrl )
        class(refine3D_ctrl), intent(in) :: ctrl
        write(logfhandle,*) 'refine_mode           : ', ctrl%refine_mode
        write(logfhandle,*) 'oritype               : ', ctrl%oritype
        write(logfhandle,*) 'do_write_partial_recs : ', ctrl%do_write_partial_recs
        write(logfhandle,*) 'do_prob_align         : ', ctrl%do_prob_align
        write(logfhandle,*) 'do_sigma_mode         : ', ctrl%do_sigma_mode
        write(logfhandle,*) 'do_write_oris         : ', ctrl%do_write_oris
        write(logfhandle,*) 'do_bench              : ', ctrl%do_bench
        write(logfhandle,*) 'do_buffer_records     : ', ctrl%do_buffer_records
    end subroutine print_flags

    ! This part's partial reconstructions of the updated particles: by hard state labels, or with
    ! m_estimator=flex by the frozen weights of the project's state weight set
    subroutine write_partial_recs( params, build, cline, pinds, extra, ptcls )
        use simple_state_weight_set, only: state_weight_set
        class(parameters),                 intent(inout) :: params
        class(builder),                    intent(inout) :: build
        class(cmdline),                    intent(inout) :: cline
        integer,                           intent(in)    :: pinds(:)
        type(prob_insert_poses), optional, intent(in)    :: extra ! the weighted insertion's poses (topk > 1)
        class(gpu_ptcl_flow),    optional, intent(inout) :: ptcls ! present: the insertion runs on the card
        type(state_weight_set) :: wset
        if( params%l_m_estimator_flex )then
            call wset%new(build%spproj, build%spproj_field)
            call rec3D_worker_exec(params, build, cline, pinds, wset, extra=extra, ptcls=ptcls)
            call wset%kill
        else
            call rec3D_worker_exec(params, build, cline, pinds, extra=extra, ptcls=ptcls)
        endif
    end subroutine write_partial_recs

end module simple_strategy3D_matcher
