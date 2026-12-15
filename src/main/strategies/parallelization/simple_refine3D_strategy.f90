!@descr: refine3D execution strategies: shared memory and distributed master
module simple_refine3D_strategy
use, intrinsic :: iso_fortran_env, only: int64, real64
use simple_core_module_api
use simple_refine3D_fnames
use simple_matcher_refvol_utils
use simple_builder,             only: builder
use simple_parameters,          only: parameters
use simple_cmdline,             only: cmdline
use simple_sp_project,          only: sp_project
use simple_eo_partition,        only: ensure_field_halves
use simple_qsys_env,            only: qsys_env
use simple_qsys_lanes,          only: qsys_lanes
use simple_resource_plan,       only: resource_plan
use simple_convergence,         only: convergence
use simple_decay_funs,          only: inv_cos_decay, cos_decay
use simple_cluster_seed,        only: gen_labelling
use simple_strategy_sigma2,     only: prepare_canonical_sigma_update, prepare_canonical_sigma_anchor, &
    &report_sigma2_anchor, read_sigma2_bench_counts, commit_sigma2_exec
use simple_rec3D_exec,          only: rec3D_master_exec, rec3D_master_nthr, &
    &rec_assemble_bench, write_rec_assemble_bench, remove_rec_raw_files
use simple_rec_trail_store,     only: rec_trail_store
use simple_halfmap_diagnostics, only: rename_support_provenance, spherical_fsc_valid, iteration_fsc_convention, &
    &fsc_conventions_match
use simple_syslib,              only: get_peak_rss_bytes
use simple_strategy3D_cont,     only: check_cont_seeds
use simple_refine3D_startup,    only: refine3D_startup
use simple_string_utils,        only: log_item
use simple_gpu_traffic,         only: gpu_traffic
use simple_projector_device,    only: projector_device
implicit none

public :: refine3D_strategy, refine3D_inmem_strategy, refine3D_distr_strategy
public :: create_refine3D_strategy
public :: ensure_spherical_startup, strip_refine3D_search_only_args
public :: stage_refine3D_local_references, stage_refine3D_local_chain, stage_refine3D_local_sigma2
public :: select_refine3D_state_rows
public :: run_all_refine3D_staging_tests
public :: adopt_refine3D_reference, stage_reference_derivatives

private
#include "simple_local_flags.inc"

integer, parameter :: PROB_MULTISTATE_MIN_POP = 5

!> Minimal strategy interface - only divergent operations
type, abstract :: refine3D_strategy
    type(refine3D_startup), private              :: startup
    type(rec_trail_store),  allocatable, private :: trail_store !< the run's trailing chain, written by finalize_run
  contains
    procedure(init_interface),          deferred :: initialize
    procedure(exec_iter_interface),     deferred :: execute_iteration
    procedure(finalize_iter_interface), deferred :: finalize_iteration
    procedure(finalize_run_interface),  deferred :: finalize_run
    procedure(cleanup_interface),       deferred :: cleanup
    procedure(prep_tail_interface),     deferred :: prep_anneal_tail
end type refine3D_strategy

type :: refine3D_bench_state
    integer(timer_int_kind) :: t_init               = 0
    integer(timer_int_kind) :: t_model              = 0
    integer(timer_int_kind) :: t_sigma              = 0
    integer(timer_int_kind) :: t_sigma_prep         = 0
    integer(timer_int_kind) :: t_prob               = 0
    integer(timer_int_kind) :: t_sched              = 0
    integer(timer_int_kind) :: t_assemble           = 0
    integer(timer_int_kind) :: t_tot                = 0
    real(timer_int_kind)    :: rt_init              = 0.
    real(timer_int_kind)    :: rt_model             = 0.
    real(timer_int_kind)    :: rt_sigma             = 0.
    real(timer_int_kind)    :: rt_sigma_prep        = 0.
    real(timer_int_kind)    :: rt_prob              = 0.
    real(timer_int_kind)    :: rt_sched             = 0.
    real(timer_int_kind)    :: rt_assemble          = 0.
    real(timer_int_kind)    :: rt_tot               = 0.
    ! the canonical sigma2 store this iteration updated, and the rows its update replaced
    integer                 :: sigma2_nptcls        = 0
    integer                 :: sigma2_nshells       = 0
    integer(int64)          :: sigma2_nbytes        = 0_int64
    integer                 :: sigma2_nrows_updated = 0
    ! mean % of the search space scanned, as the convergence check reports it; negative without a check
    real                    :: frac_srch            = -1.
end type refine3D_bench_state

! ======================================================================
! SHARED-MEMORY IMPLEMENTATION
! ======================================================================

type, extends(refine3D_strategy) :: refine3D_inmem_strategy
    type(refine3D_bench_state), private     :: bench
    type(convergence)                       :: conv
    type(parameters),           allocatable :: params_followup !< the parameters of the continuous followup pass (pose_cont=yes)
    real,                       private     :: requested_trs     = 0.
    logical,                    private     :: requested_doshift = .false.
    logical                                 :: l_sigma
  contains
    procedure :: initialize         => inmem_initialize
    procedure :: execute_iteration  => inmem_execute_iteration
    procedure :: finalize_iteration => inmem_finalize_iteration
    procedure :: finalize_run       => inmem_finalize_run
    procedure :: cleanup            => inmem_cleanup
    procedure :: prep_anneal_tail   => inmem_prep_anneal_tail
end type refine3D_inmem_strategy

! ======================================================================
! DISTRIBUTED MASTER IMPLEMENTATION
! ======================================================================

type, extends(refine3D_strategy) :: refine3D_distr_strategy
    type(refine3D_bench_state), private     :: bench
    type(qsys_env)                          :: qenv
    type(chash)                             :: job_descr
    integer                                 :: nthr_master
    type(resource_plan),        allocatable :: plan            !< a planned layout's plan (nparts=0)
    type(qsys_lanes),           pointer     :: lanes => null() !< its lane table, which the controller submits to
    logical                                 :: l_multistates
    logical                                 :: l_combine_eo
    ! Prototypes / persistent command lines
    type(cmdline)                           :: cline_rec3D
    type(cmdline)                           :: cline_commit_sigma2
    type(convergence)                       :: conv
    ! the master's general toolbox, made on its builder at the first iteration's reprojection model
    logical                                 :: l_master_tbox = .false.
  contains
    procedure :: initialize         => distr_initialize
    procedure :: execute_iteration  => distr_execute_iteration
    procedure :: finalize_iteration => distr_finalize_iteration
    procedure :: finalize_run       => distr_finalize_run
    procedure :: cleanup            => distr_cleanup
    procedure :: prep_anneal_tail   => distr_prep_anneal_tail
end type refine3D_distr_strategy

abstract interface
    subroutine init_interface(self, params, build, cline)
        import :: refine3D_strategy, parameters, builder, cmdline
        class(refine3D_strategy), intent(inout) :: self
        type(parameters),         intent(inout) :: params
        type(builder),            intent(inout) :: build
        type(cmdline),            intent(inout) :: cline
    end subroutine init_interface

    subroutine exec_iter_interface(self, params, build, cline, converged)
        import :: refine3D_strategy, parameters, builder, cmdline
        class(refine3D_strategy), intent(inout) :: self
        type(parameters),         intent(inout) :: params
        type(builder),            intent(inout) :: build
        type(cmdline),            intent(inout) :: cline
        logical,                  intent(out)   :: converged
    end subroutine exec_iter_interface

    subroutine finalize_iter_interface(self, params, build)
        import :: refine3D_strategy, parameters, builder
        class(refine3D_strategy), intent(inout) :: self
        type(parameters),         intent(in)    :: params
        type(builder),            intent(inout) :: build
    end subroutine finalize_iter_interface

    subroutine finalize_run_interface(self, params, build, cline)
        import :: refine3D_strategy, parameters, builder, cmdline
        class(refine3D_strategy), intent(inout) :: self
        type(parameters),         intent(in)    :: params
        type(builder),            intent(inout) :: build
        type(cmdline),            intent(inout) :: cline
    end subroutine finalize_run_interface

    !> before the draws of iteration which_iter: the budget's start of the probability tables' annealing tail
    !! (convergence%start_budget_tail), then the tail's first iteration into it (0: none yet)
    subroutine prep_tail_interface(self, params, it)
        import :: refine3D_strategy, parameters
        class(refine3D_strategy), intent(inout) :: self
        type(parameters),         intent(in)    :: params
        integer,                  intent(out)   :: it
    end subroutine prep_tail_interface

    subroutine cleanup_interface(self, params)
        import :: refine3D_strategy, parameters
        class(refine3D_strategy), intent(inout) :: self
        type(parameters),         intent(in)    :: params
    end subroutine cleanup_interface
end interface

interface
    !> white-box tests (submodule simple_refine3D_strategy_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_refine3D_staging_tests()
    end subroutine run_all_refine3D_staging_tests
end interface

contains

    !> Adopt an assembled reference triplet; no project or map files are written.
    subroutine adopt_refine3D_reference( params, cline, state, volume )
        class(parameters), intent(inout) :: params
        class(cmdline),    intent(inout) :: cline
        integer,           intent(in)    :: state
        class(string),     intent(in)    :: volume
        type(string) :: even, odd
        even = add2fbody(volume, MRC_EXT, '_even')
        odd  = add2fbody(volume, MRC_EXT, '_odd')
        if( .not. file_exists(volume) .or. .not. file_exists(even) .or. .not. file_exists(odd) )then
            THROW_HARD('assembled reference triplet is incomplete')
        endif
        ! The master prepares the next model from parameters without reparsing cline.
        params%vols(state)      = volume
        params%vols_even(state) = even
        params%vols_odd(state)  = odd
        call cline%delete('vol_even')
        call cline%delete('vol_odd')
        call cline%set('vol'//int2str(state), volume)
    end subroutine adopt_refine3D_reference

    ! Select rows by hard labels or, with use_flex, the members the frozen state weight set gives the state
    ! (the rows alignment refines and both reconstruction backends insert); no project-file writes.
    subroutine select_refine3D_state_rows( project, state, use_flex, selected, weights )
        use, intrinsic :: iso_fortran_env, only: real32
        use simple_state_weight_set,       only: state_weight_set
        use simple_sp_project,             only: sp_project
        use simple_error,                  only: simple_exception
        class(sp_project),       intent(in)    :: project
        integer,                 intent(in)    :: state
        logical,                 intent(in)    :: use_flex
        logical, allocatable,    intent(out)   :: selected(:)
        class(state_weight_set), intent(inout) :: weights
        real(real32), allocatable :: column(:)
        integer :: i
        allocate(selected(project%os_ptcl3D%get_noris()))
        if( use_flex )then
            call weights%new(project, project%os_ptcl3D)
            if( state > weights%get_nstates() ) THROW_HARD('Requested state is outside the frozen weight set')
            call weights%get_applied_weights(state, column)
            selected = column > 0._real32
        else
            do i = 1, size(selected)
                selected(i) = project%os_ptcl3D%get_state(i) == state
            enddo
        endif
        if( .not. any(selected) ) THROW_HARD('No particle is selected for the requested state')
    end subroutine select_refine3D_state_rows

    ! Stage only a committed store validated against the selected work-project rows.
    ! The controller publishes the updated projinfo.
    subroutine stage_refine3D_local_sigma2( params, project, source_sigma_state )
        use simple_syslib,              only: simple_abspath, file_exists, del_file
        use simple_fileio,              only: basename, simple_copy_file
        use simple_oris,                only: oris
        use simple_sigma2_files,        only: canonical_sigma2_consumable
        use simple_refine3D_provenance, only: reuse_provenance_matches, provenance_file, provenance_pending_file
        class(parameters), intent(in)    :: params
        class(string),     intent(in)    :: source_sigma_state
        class(sp_project), intent(inout) :: project
        class(oris), pointer :: os
        type(string)          :: state_path, staged_path, source_record, staged_record
        logical               :: valid
        character(len=STDLEN) :: message

        ! Remove inherited registration so a rejected store cannot bypass the bootstrap gate.
        call project%projinfo%delete_entry(1, 'sigma2_state')
        if( .not. source_sigma_state%is_allocated() )then
            write(logfhandle,'(A)') '>>> REFINE3D_AUTO HAS NO COMPATIBLE SOURCE SIGMA2; PARTICLE-POWER BOOTSTRAP WILL RUN'
            return
        endif
        ! Keep the array-constructor element nonpolymorphic for compiler lowering.
        state_path = source_sigma_state
        call project%set_sigma2_state_path(source_sigma_state)
        call project%ptr2oritype('ptcl3D', os)
        valid = canonical_sigma2_consumable(project, os, params%box, params%smpd, message)
        if( valid ) valid = reuse_provenance_matches(params, project, os, 'sigma', &
            &source_sigma_state, [state_path], message)
        if( valid )then
            staged_path = basename(state_path)
            if( simple_abspath(state_path) /= simple_abspath(staged_path, check_exists=.false.) ) &
                &call simple_copy_file(state_path, staged_path)
            source_record = provenance_file(state_path)
            staged_record = provenance_file(staged_path)
            if( simple_abspath(source_record) /= simple_abspath(staged_record, check_exists=.false.) ) &
                &call simple_copy_file(source_record, staged_record)
            staged_record = provenance_pending_file(staged_path)
            if( file_exists(staged_record) ) call del_file(staged_record)
            call project%set_sigma2_state_path(staged_path)
            valid = canonical_sigma2_consumable(project, os, params%box, params%smpd, message)
            if( valid ) valid = reuse_provenance_matches(params, project, os, 'sigma', &
                &staged_path, [staged_path], message)
        endif
        if( valid )then
            write(logfhandle,'(A)') '>>> REFINE3D_AUTO REUSING A STAGED COMMITTED SIGMA2 STATE'
        else
            call project%projinfo%delete_entry(1, 'sigma2_state')
            write(logfhandle,'(A)') '>>> REFINE3D_AUTO SIGMA2 REUSE REJECTED: '//trim(message)
            write(logfhandle,'(A)') '>>> REFINE3D_AUTO PARTICLE-POWER BOOTSTRAP WILL RUN'
        endif
        nullify(os)
        call state_path%kill
        call staged_path%kill
    end subroutine stage_refine3D_local_sigma2

    ! Stages reference files and updates the caller's out/particle fields; no project-file I/O.
    subroutine stage_refine3D_local_references( params, project, reference, source_fsc_fname, &
        &support_verified, staged_vol, reused_derivatives )
        use simple_refine3D_fnames,     only: refine3D_startvol_fname, SPHERE_AVG_SUFFIX
        use simple_imghead,             only: find_ldim_nptcls, find_img_smpd
        use simple_halfmap_diagnostics, only: copy_support_provenance, remove_support_provenance
        use simple_refine3D_provenance, only: provenance_file, provenance_pending_file, local_import_marker, refine3D_provenance
        class(parameters),          intent(in)    :: params
        class(sp_project),          intent(inout) :: project
        class(refine3D_provenance), intent(in)    :: reference
        class(string),              intent(in)    :: source_fsc_fname
        logical,                    intent(in)    :: support_verified
        type(string),               intent(out)   :: staged_vol
        logical,                    intent(out)   :: reused_derivatives
        character(len=6), parameter :: PRIOR_FREE_SUFFIXES(2) = ['_unfil', '_base ']
        type(string)          :: source_vol, source_even, source_odd, staged_even, staged_odd
        type(string)          :: staged_fsc, stale, bases(3), source_sphere, staged_sphere
        real                  :: source_smpd, align_lp
        character(len=STDLEN) :: message
        character(len=8)      :: recorded, requested
        integer               :: n, dims(3), i
        logical               :: l_fsc
        source_vol = reference%get_anchor()
        source_even = add2fbody(source_vol, MRC_EXT, '_even')
        source_odd  = add2fbody(source_vol, MRC_EXT, '_odd')
        staged_vol  = refine3D_startvol_fname(1)
        if( simple_abspath(source_vol) == simple_abspath(staged_vol, check_exists=.false.) ) &
            &staged_vol = add2fbody(staged_vol, MRC_EXT, '_local')
        staged_even = add2fbody(staged_vol, MRC_EXT, '_even')
        staged_odd  = add2fbody(staged_vol, MRC_EXT, '_odd')
        if( .not. file_exists(source_even) .or. .not. file_exists(source_odd) ) &
            &THROW_HARD('REFINE3D_AUTO cannot stage an incomplete half-map pair')
        if( simple_abspath(source_vol) /= simple_abspath(staged_vol, check_exists=.false.) )then
            call simple_copy_file(source_vol, staged_vol)
            call simple_copy_file(source_even, staged_even)
            call simple_copy_file(source_odd, staged_odd)
            if( support_verified )then
                call copy_support_provenance(source_vol, staged_vol)
            else
                call remove_support_provenance(staged_vol)
            endif
            ! the prior-free pair travels with the halves: the PCG solve support is built from it
            do i = 1,size(PRIOR_FREE_SUFFIXES)
                call stage_pair_variant(trim(PRIOR_FREE_SUFFIXES(i)))
            enddo
            ! and the average on the sphere beside a reference on another window, the support's first source
            source_sphere = add2fbody(source_vol, MRC_EXT, SPHERE_AVG_SUFFIX)
            staged_sphere = add2fbody(staged_vol, MRC_EXT, SPHERE_AVG_SUFFIX)
            if( file_exists(source_sphere) )then
                call simple_copy_file(source_sphere, staged_sphere)
            else if( file_exists(staged_sphere) )then
                call del_file(staged_sphere)
            endif
        endif
        ! Clear run-owned derivatives before choosing verified reuse or the base-half fallback.
        bases = [staged_vol, staged_even, staged_odd]
        do i = 1,3
            stale = add2fbody(bases(i), MRC_EXT, NUFILT_SUFFIX)
            if( file_exists(stale) ) call del_file(stale)
        enddo
        stale = add2fbody(staged_vol, MRC_EXT, NULOCRES_SUFFIX)
        if( file_exists(stale) ) call del_file(stale)
        stale = provenance_file(staged_vol)
        if( file_exists(stale) ) call del_file(stale)
        stale = provenance_pending_file(staged_vol)
        if( file_exists(stale) ) call del_file(stale)
        stale = local_import_marker(staged_vol)
        if( file_exists(stale) ) call del_file(stale)
        call find_ldim_nptcls(source_vol, dims, n)
        source_smpd = find_img_smpd(source_vol)
        reused_derivatives = .false.
        staged_fsc = refine3D_fsc_fname(1)
        requested  = iteration_fsc_convention(params%l_envfsc, params%automsk)
        l_fsc = spherical_fsc_valid(source_fsc_fname,1,dims(1),source_smpd,params%mskdiam,fsc_mask=recorded)
        ! a completed measurement serves only a run on its own mask convention
        if( l_fsc ) l_fsc = fsc_conventions_match(recorded, requested, .false.)
        if( l_fsc )then
            if( simple_abspath(source_fsc_fname) /= simple_abspath(staged_fsc,check_exists=.false.) )then
                call simple_copy_file(source_fsc_fname,staged_fsc)
                call simple_copy_file(source_fsc_fname//'.sphere',staged_fsc//'.sphere')
            endif
            call project%add_fsc2os_out(staged_fsc,1,dims(1))
            reused_derivatives = stage_reference_derivatives(params, reference, staged_vol, align_lp, message)
        else
            call del_file(staged_fsc//'.sphere')
            call project%remove_entry_from_osout('fsc',1)
            message = 'startup requires a spherical particle solve'
            if( len_trim(recorded) > 0 ) message = 'the saved FSC convention ('//trim(recorded)// &
                &') is not this run''s ('//trim(requested)//')'
        endif
        ! the producer's verified nu envelope is the first iteration's FSC mask, with or without its NU bundle
        if( params%l_envfsc .and. params%automsk == 'nu' .and. .not. reused_derivatives ) call stage_nu_envelope()
        if( reused_derivatives )then
            call project%os_ptcl3D%set_all2single('lp', align_lp)
            call project%os_ptcl3D%set_all2single('lp_est', align_lp)
            write(logfhandle,'(A,F8.3)') '>>> REFINE3D_AUTO STAGED VERIFIED NU REFERENCES; MATCHING LP: ', align_lp
        else
            call simple_touch(local_import_marker(staged_vol))
            write(logfhandle,'(A)') '>>> REFINE3D_AUTO BASE-HALF FALLBACK: '//trim(message)
        endif
        call project%add_vol2os_out(staged_vol, source_smpd, 1, 'vol', box=dims(1))
        call source_even%kill
        call source_odd%kill
        call staged_even%kill
        call staged_odd%kill
        call staged_fsc%kill

    contains

        !> a variant of the half pair (<half><suffix>) copied beside the staged halves when the source has both,
        !! else a stale staged copy removed
        subroutine stage_pair_variant( suffix )
            character(len=*), intent(in) :: suffix
            type(string) :: src(2), dst(2)
            integer      :: j
            src(1) = add2fbody(source_even, MRC_EXT, suffix)
            src(2) = add2fbody(source_odd,  MRC_EXT, suffix)
            dst(1) = add2fbody(staged_even, MRC_EXT, suffix)
            dst(2) = add2fbody(staged_odd,  MRC_EXT, suffix)
            do j = 1,2
                if( file_exists(src(1)) .and. file_exists(src(2)) )then
                    call simple_copy_file(src(j), dst(j))
                else if( file_exists(dst(j)) )then
                    call del_file(dst(j))
                endif
            enddo
        end subroutine stage_pair_variant

        !> the envelope the producer's verified reference set records, beside the staged volume; else none there
        subroutine stage_nu_envelope()
            type(string) :: dir, src, dst
            integer      :: s
            dst = refine3D_nu_envmask_fname(1)
            dir = get_fpath(source_vol)
            if( .not. dir%is_allocated() ) dir = './'
            do s = 1,size(params%vols)
                if( .not. reference%contains_file(refine3D_nu_envmask_fname(s)) ) cycle
                src = dir//refine3D_nu_envmask_fname(s)
                if( simple_abspath(src) /= simple_abspath(dst, check_exists=.false.) ) call simple_copy_file(src, dst)
                write(logfhandle,'(A)') '>>> REFINE3D_AUTO STAGED THE VERIFIED NU ENVELOPE '//src%to_char()
                return
            enddo
            if( file_exists(dst) ) call del_file(dst)
        end subroutine stage_nu_envelope

    end subroutine stage_refine3D_local_references

    ! Only recorded, compatible derivatives travel; embedded NU support needs no matcher remasking.
    logical function stage_reference_derivatives( params, reference, staged, align_lp, message ) result(reused)
        use simple_refine3D_provenance, only: refine3D_provenance
        use simple_parameters,          only: parameters
        use simple_string,              only: string
        use simple_refine3D_fnames,     only: refine3D_nu_envmask_fname
        use simple_defs_fname,          only: MRC_EXT, NUFILT_SUFFIX, NULOCRES_SUFFIX, AUTOMASK_FBODY
        use simple_fileio,              only: add2fbody, get_fpath, simple_copy_file
        use simple_syslib,              only: file_exists, del_file, simple_abspath
        class(parameters),          intent(in)  :: params
        class(refine3D_provenance), intent(in)  :: reference
        class(string),              intent(in)  :: staged
        real,                       intent(out) :: align_lp
        character(len=*),           intent(out) :: message
        type(string) :: volume, sources(6), destinations(6), bases(3), targets(3), name, dir
        integer      :: producer_state, i, n
        logical      :: valid
        reused = .false.
        align_lp = 0.
        message = 'NU reference bundle is not requested'
        if( .not. params%l_nonuniform ) return
        valid = reference%reference_derivatives_match(params, producer_state, align_lp, message)
        if( .not. valid ) return
        volume = reference%get_anchor()
        bases(1) = volume
        bases(2) = add2fbody(volume, MRC_EXT, '_even')
        bases(3) = add2fbody(volume, MRC_EXT, '_odd')
        targets(1) = staged
        targets(2) = add2fbody(staged, MRC_EXT, '_even')
        targets(3) = add2fbody(staged, MRC_EXT, '_odd')
        n = 4
        do i = 1,3
            sources(i) = add2fbody(bases(i), MRC_EXT, NUFILT_SUFFIX)
            destinations(i) = add2fbody(targets(i), MRC_EXT, NUFILT_SUFFIX)
        enddo
        sources(4) = add2fbody(volume, MRC_EXT, NULOCRES_SUFFIX)
        destinations(4) = add2fbody(staged, MRC_EXT, NULOCRES_SUFFIX)
        message = 'NU reference constituents are not recorded'
        do i = 1,n
            if( .not. reference%contains_file(sources(i)) ) return
        enddo
        dir = get_fpath(volume)
        if( .not. dir%is_allocated() ) dir = './'
        name = dir//AUTOMASK_FBODY//int2str_pad(producer_state,2)//MRC_EXT
        if( params%automsk == 'density' .and. .not. reference%contains_file(name) ) return
        if( params%automsk == 'nu' )then
            n = n + 1
            sources(n) = dir//refine3D_nu_envmask_fname(producer_state)
            destinations(n) = refine3D_nu_envmask_fname(1)
            if( .not. reference%contains_file(sources(n)) ) return
        else
            call del_file(refine3D_nu_envmask_fname(1))
        endif
        if( reference%contains_file(name) )then
            n = n + 1
            sources(n) = name
            destinations(n) = AUTOMASK_FBODY//'01'//MRC_EXT
        else
            name = AUTOMASK_FBODY//'01'//MRC_EXT
            if( file_exists(name) ) call del_file(name)
        endif
        do i = 1,n
            if( simple_abspath(sources(i)) /= simple_abspath(destinations(i), check_exists=.false.) ) &
                &call simple_copy_file(sources(i), destinations(i))
        enddo
        message = ''
        reused = .true.
    end function stage_reference_derivatives

    ! Validates/stages accumulator files using the caller's project; no project-file I/O.
    logical function stage_refine3D_local_chain( params, project, source_vol, box_crop, smpd_crop ) result(valid)
        use simple_refine3D_fnames,        only: refine3D_rec_trail_accum_fname, refine3D_rec_trail_manifest_fname
        use simple_trail_chain_manifest,   only: trail_chain_manifest, TRAIL_MANIFEST_OK
        use simple_state_weight_set,       only: state_weight_set
        use simple_refine3D_provenance,    only: reuse_provenance_matches, provenance_file, provenance_pending_file
        use, intrinsic :: iso_fortran_env, only: int64
        class(parameters),         intent(in)    :: params
        class(sp_project), target, intent(inout) :: project
        type(string),              intent(in)    :: source_vol
        integer,                   intent(in)    :: box_crop
        real,                      intent(in)    :: smpd_crop
        class(oris),             pointer     :: os
        class(state_weight_set), allocatable :: weights
        type(trail_chain_manifest) :: manifest
        type(string)               :: source_dir, src_manifest, dst_manifest, source_file
        type(string)               :: components(2), files(3), src_record, dst_record
        integer(int64)             :: actual_sizes(2), actual_size
        integer(int64)             :: wset_id(2)
        integer                    :: ncomponents, i, status
        character(len=STDLEN)      :: message
        valid = .false.
        if( .not. params%l_update_frac .or. .not. params%l_trail_rec ) return
        call project%ptr2oritype('ptcl3D', os)
        wset_id = 0_int64
        if( params%l_m_estimator_flex )then
            allocate(weights)
            call weights%new(project, os)
            wset_id = [weights%get_generation(), weights%get_layout_digest()]
        endif
        source_dir = get_fpath(source_vol)
        if( .not. source_dir%is_allocated() ) source_dir = './'
        components(1) = refine3D_rec_trail_accum_fname(1, 'even')
        components(2) = refine3D_rec_trail_accum_fname(1, 'odd')
        ncomponents = 2
        dst_manifest = refine3D_rec_trail_manifest_fname(1)
        src_manifest = source_dir//basename(dst_manifest)
        valid = file_exists(src_manifest)
        do i = 1, ncomponents
            source_file = source_dir//basename(components(i))
            if( .not. file_exists(source_file) ) valid = .false.
        enddo
        if( valid )then
            call manifest%read(src_manifest, status)
            valid = status == TRAIL_MANIFEST_OK
        endif
        if( valid )then
            actual_sizes = 0_int64
            do i = 1,ncomponents
                source_file = source_dir//basename(components(i))
                actual_size = -1_int64
                if( file_exists(source_file) ) inquire(file=source_file%to_char(), size=actual_size)
                actual_sizes(i) = actual_size
            enddo
            valid = manifest%compatible(project%os_ptcl3D%get_noris(), 1, 1, box_crop, smpd_crop, &
                &actual_sizes(:ncomponents), wset_id, message)
        endif
        if( valid )then
            files(1) = src_manifest
            do i = 1,ncomponents
                files(i+1) = source_dir//basename(components(i))
            enddo
            valid = reuse_provenance_matches(params, project, os, 'chain', src_manifest, files(:ncomponents+1), message)
            if( .not. valid ) write(logfhandle,'(A)') '>>> REFINE3D_AUTO CHAIN REUSE REJECTED: '//trim(message)
        endif
        if( valid )then
            do i = 1, ncomponents
                source_file = source_dir//basename(components(i))
                if( simple_abspath(source_file) /= simple_abspath(components(i), check_exists=.false.) ) &
                    &call simple_copy_file(source_file, components(i))
            enddo
            src_record = provenance_file(src_manifest)
            dst_record = provenance_file(dst_manifest)
            if( simple_abspath(src_record) /= simple_abspath(dst_record, check_exists=.false.) ) &
                &call simple_copy_file(src_record, dst_record)
            if( simple_abspath(src_manifest) /= simple_abspath(dst_manifest, check_exists=.false.) ) &
                &call simple_copy_file(src_manifest, dst_manifest)
            dst_record = provenance_pending_file(dst_manifest)
            if( file_exists(dst_record) ) call del_file(dst_record)
            files(1) = dst_manifest
            files(2:ncomponents+1) = components(:ncomponents)
            valid = reuse_provenance_matches(params, project, os, 'chain', dst_manifest, files(:ncomponents+1), message)
        endif
        nullify(os)
        if( allocated(weights) ) call weights%kill
        call manifest%kill
        call source_dir%kill
        call src_manifest%kill
        call dst_manifest%kill
        do i = 1, ncomponents
            call components(i)%kill
        enddo
    end function stage_refine3D_local_chain

    !> The continuous pass (pose_cont=yes) is a refine=cont pass this strategy schedules
    !! after every discrete pass over the same particle sample: refine=cont with pose_cont=yes
    !! on the command line of refine3D names that internal pass.
    subroutine check_followup_request( params )
        type(parameters), intent(in) :: params
        if( params%l_cont_followup ) &
            &THROW_HARD('pose_cont=yes follows a discrete refine mode with a continuous pass; refine=cont runs the continuous pass alone')
    end subroutine check_followup_request

    !> Whether a continuous followup pass follows the discrete pass of this iteration: pose_cont=yes in a
    !! mode that searches (a residual-only sigma pass and an evaluation search nothing).
    logical function continuous_pass_follows( params )
        type(parameters), intent(in) :: params
        continuous_pass_follows = trim(params%pose_cont) == 'yes' .and. .not. params%l_cart_refine
        select case(trim(params%refine))
            case('eval','sigma')
                continuous_pass_follows = .false.
        end select
    end function continuous_pass_follows

    !> Remove refine3D matcher-only options before invoking child workflows.
    !! The parent and distributed matcher workers retain these options.
    subroutine strip_refine3D_search_only_args( cline )
        use simple_default_clines, only: strip_sigma2_anneal_args
        type(cmdline), intent(inout) :: cline
        ! A non-matching child would otherwise build the discrete neighbourhood table.
        if( cline%defined('refine') )then
            if( cline%get_carg('refine') == 'prob_neigh' ) call cline%delete('refine')
        endif
        call cline%delete('pose_cont')
        call cline%delete('cont_view')
        call cline%delete('prob_neigh_mode')
        call cline%delete('cont_prior')
        call cline%delete('cont_prior_rot_sigma')
        call cline%delete('cont_prior_shift_sigma')
        call strip_sigma2_anneal_args(cline)
    end subroutine strip_refine3D_search_only_args

    !> Resolve the operational FSC before a master or worker can use one. A legacy
    !! or final curve is rebuilt with particle weights and a cold spherical PCG solve.
    subroutine ensure_spherical_startup(params,cline,project,box,smpd,require_curve)
        use simple_magic_boxes,      only: cropped_mask_radius
        use simple_commanders_rec,   only: commander_rec3D
        use simple_sigma2_bootstrap, only: ensure_sigma2_for_iteration
        class(parameters), intent(in)    :: params
        class(cmdline),    intent(in)    :: cline
        class(sp_project), intent(inout) :: project
        integer,           intent(in)    :: box
        real,              intent(in)    :: smpd
        logical, optional, intent(in)    :: require_curve
        type(cmdline)         :: child
        type(commander_rec3D) :: rec
        integer               :: s
        real                  :: radius
        logical               :: rebuild,rebuilt_sigma,need_curve
        type(string)          :: curve
        character(len=8)      :: recorded, requested
        if( params%oritype /= 'ptcl3D' ) return
        need_curve = .not. cline%defined('lp') .or. params%continue == 'yes'
        if( present(require_curve) ) need_curve = need_curve .or. require_curve
        ! The auto wrapper chooses its working grid after constructing params.
        radius = params%msk_crop
        if( box /= params%box_crop .and. .not. cline%defined('msk_crop') ) &
            &radius = cropped_mask_radius(params%msk,params%box,box)
        rebuild = .false.
        requested = iteration_fsc_convention(params%l_envfsc, params%automsk)
        do s = 1,params%nstates
            curve = refine3D_fsc_fname(s)
            ! a curve on another mask convention is no seed; the run's own direct seed is
            if( spherical_fsc_valid(curve,s,box,smpd,params%mskdiam,radius,fsc_mask=recorded) )then
                if( fsc_conventions_match(recorded, requested, .true.) ) cycle
            endif
            if( .not. need_curve .and. .not. file_exists(curve) ) cycle
            if( project%os_ptcl3D%get_pop(s,'state') == 0 .and. .not. params%l_m_estimator_flex ) cycle
            rebuild = .true.
        enddo
        if( .not. rebuild ) return
        write(logfhandle,'(A)') '>>> STARTUP FSC: rebuilding from particles with spherical PCG support'
        child = cline
        call strip_refine3D_search_only_args(child)
        call child%set('prg','reconstruct3D')
        call child%set('sphere_fsc','startup')
        call child%set('mkdir','no')
        call child%set('automsk','no')
        call child%set('envfsc','no')
        call child%set('objfun',trim(params%objfun))
        call child%set('ml_reg','no')
        call child%set('atm_prior','no')
        call child%set('filt_mode','none')
        call child%set('postprocess','no')
        call child%set('box_crop',box)
        call child%set('smpd_crop',smpd)
        call child%set('maxits_rec',params%maxits_rec)
        call child%set('rtol',params%rtol)
        call child%delete('mskfile')
        call child%delete('continue')
        call child%delete('trail_rec')
        call child%delete('trail_seed')
        call child%delete('frozen_seed')
        call child%delete('frozen_carry')
        call child%delete('update_frac')
        call child%delete('part')
        if( params%cc_objfun == OBJFUN_EUCLID )then
            call ensure_sigma2_for_iteration(child,params%projfile,params%oritype,max(1,params%which_iter), &
                &params%box,params%smpd,'SPHERICAL STARTUP',rebuilt_sigma)
            if( rebuilt_sigma ) call project%read_segment('projinfo',params%projfile)
        endif
        call rec%execute(child)
        call project%read_segment('ptcl3D',params%projfile)
        do s = 1,params%nstates
            curve = refine3D_fsc_fname(s)
            if( spherical_fsc_valid(curve,s,box,smpd,params%mskdiam,radius) )then
                call project%add_fsc2os_out(curve,s,box)
            else if( project%os_ptcl3D%get_pop(s,'state') > 0 )then
                THROW_HARD('missing spherical startup FSC for state '//int2str(s))
            endif
        enddo
        call project%write_segment_inside('out',params%projfile)
        call child%kill
    end subroutine ensure_spherical_startup

    !> Strategy selection based on command-line shape.
    function create_refine3D_strategy(cline) result(strategy)
        class(cmdline), intent(inout) :: cline
        class(refine3D_strategy), allocatable :: strategy
        if( cline%defined('nparts') .and. (.not. cline%defined('part')) )then
            allocate(refine3D_distr_strategy :: strategy)
            if( L_VERBOSE_GLOB ) write(logfhandle,'(A)') '>>> DISTRIBUTED EXECUTION'
        else
            allocate(refine3D_inmem_strategy :: strategy)
            if( L_VERBOSE_GLOB ) write(logfhandle,'(A)') '>>> SHARED-MEMORY EXECUTION'
        endif
        call strategy%startup%read_cline(cline)
    end function create_refine3D_strategy

    !> write: the NU matching low-pass handoff goes to the project file as well{.true.}; trail_store: the run's
    !! trailing chain, blended in memory
    subroutine assemble_refine3D_rec( cline, params, build, write, trail_store )
        use simple_rec3D_exec, only: filter_rec_nonuniform_maps
        type(cmdline),                    intent(inout) :: cline
        type(parameters),                 intent(inout) :: params
        type(builder),                    intent(inout) :: build
        logical,                optional, intent(in)    :: write
        class(rec_trail_store), optional, intent(inout) :: trail_store
        type(rec_assemble_bench) :: bench
        integer(timer_int_kind)  :: t_tot, t_handoff
        real                     :: nu_align_lps(params%nstates)
        if( L_BENCH_GLOB ) t_tot = tic()
        ! the PCG master runs the assembly-owned NU competition and hands off the matching low-pass
        call rec3D_master_exec(params, build, cline, bench, .true., nu_align_lps=nu_align_lps, &
            &refinement=.true., trail_store=trail_store)
        if( L_BENCH_GLOB ) t_handoff = tic()
        call filter_rec_nonuniform_maps(params, build, nu_align_lps, write=write)
        if( L_BENCH_GLOB )then
            bench%rt_nu_handoff = toc(t_handoff)
            bench%rt_tot        = toc(t_tot)
            call write_rec_assemble_bench(params, bench)
        endif
    end subroutine assemble_refine3D_rec

    subroutine invalidate_fresh_start_refs_from_volumes( params, cline, startit )
        type(parameters), intent(in) :: params
        type(cmdline),    intent(in) :: cline
        integer,          intent(in) :: startit
        if( trim(params%continue) == 'yes' ) return
        if( startit /= 1 ) return
        if( complete_volume_source_defined(cline, params%nstates) )then
            call remove_ref_section_files
        endif
    end subroutine invalidate_fresh_start_refs_from_volumes

    ! Project I/O: none; read assembled FSCs and write per-state iteration plots.
    subroutine plot_refine3D_state_fsc( params, state, iter )
        use simple_fsc, only: plot_fsc
        type(parameters), intent(in) :: params
        integer,          intent(in) :: state, iter
        real, allocatable :: res(:), fsc(:)
        type(string) :: fsc_file, fsc_templ
        fsc_file = refine3D_fsc_fname(state)
        if( .not. file_exists(fsc_file) ) return
        if( params%oritype == 'ptcl3D' )then
            if( .not. spherical_fsc_valid(fsc_file,state,params%box_crop,params%smpd_crop,params%mskdiam,params%msk_crop) ) return
        endif
        res = get_resarr(params%box_crop, params%smpd_crop)
        fsc = file2rarr(fsc_file)
        if( size(fsc) == 0 .or. size(fsc) > size(res) )then
            THROW_WARN('FSC plot skipped: incompatible shell count for state '//int2str(state))
            return
        endif
        fsc_templ = refine3D_fsc_plot_fbody(state, iter)
        call plot_fsc(size(fsc), fsc, res, params%smpd_crop, fsc_templ%to_char())
    end subroutine plot_refine3D_state_fsc

    subroutine refresh_resolution_fields_from_fsc( params, build )
        type(parameters), intent(in)    :: params
        type(builder),    intent(inout) :: build
        real,    allocatable :: fsc(:), res(:), res0143s(:), res05s(:)
        logical, allocatable :: has_fsc(:)
        type(string) :: fsc_file
        real         :: fsc05, fsc0143
        integer      :: state, iptcl, istate
        allocate(res0143s(params%nstates), source=0.)
        allocate(res05s(params%nstates),   source=0.)
        allocate(has_fsc(params%nstates), source=.false.)
        res = get_resarr(params%box_crop, params%smpd_crop)
        do state = 1, params%nstates
            fsc_file = refine3D_fsc_fname(state)
            if( .not. file_exists(fsc_file) ) cycle
            if( params%oritype == 'ptcl3D' )then
                if( .not. spherical_fsc_valid(fsc_file,state,params%box_crop,params%smpd_crop,params%mskdiam,params%msk_crop) ) cycle
            endif
            fsc = file2rarr(fsc_file)
            call get_resolution(fsc, res, fsc05, fsc0143)
            res0143s(state) = fsc0143
            res05s(state)   = fsc05
            has_fsc(state)  = .true.
            deallocate(fsc)
        end do
        if( any(has_fsc) )then
            if( params%nstates == 1 )then
                if( has_fsc(1) )then
                    call build%spproj_field%set_all2single('res',   res0143s(1))
                    call build%spproj_field%set_all2single('res05', res05s(1))
                endif
            else
                do iptcl = 1, build%spproj_field%get_noris()
                    istate = build%spproj_field%get_state(iptcl)
                    if( istate > 0 .and. istate <= params%nstates )then
                        if( has_fsc(istate) )then
                            call build%spproj_field%set(iptcl, 'res',   res0143s(istate))
                            call build%spproj_field%set(iptcl, 'res05', res05s(istate))
                        endif
                    endif
                end do
            endif
        endif
        call fsc_file%kill
        if( allocated(fsc)      ) deallocate(fsc)
        if( allocated(res)      ) deallocate(res)
        if( allocated(res0143s) ) deallocate(res0143s)
        if( allocated(res05s)   ) deallocate(res05s)
        if( allocated(has_fsc)  ) deallocate(has_fsc)
    end subroutine refresh_resolution_fields_from_fsc

    !> l_memory: the builder's project holds what volume assembly wrote (its own), read instead of the file
    subroutine refresh_matching_lp_from_project( params, build, cline, l_memory )
        type(parameters),  intent(inout) :: params
        type(builder),     intent(inout) :: build
        type(cmdline),     intent(inout) :: cline
        logical, optional, intent(in)    :: l_memory
        type(sp_project) :: lp_project
        type(binoris)    :: bos
        type(oris)       :: os_rec
        real             :: project_lp, promoted_lp
        integer          :: project_find, lpstop_find
        logical          :: l_has_lp, l_log_promotion, l_mem
        if( .not. params%l_nonuniform ) return
        if( .not. file_exists(params%projfile) ) return
        project_lp = 0.
        l_has_lp   = .false.
        l_mem      = .false.
        if( present(l_memory) ) l_mem = l_memory
        if( l_mem )then
            select case(trim(params%oritype))
                case('cls3D')
                    if( build%spproj%os_cls3D%get_noris() >= params%fromp )then
                        l_has_lp = build%spproj%os_cls3D%isthere(params%fromp, 'lp')
                        if( l_has_lp ) project_lp = build%spproj%os_cls3D%get(params%fromp, 'lp')
                    endif
                case DEFAULT
                    if( build%spproj%os_ptcl3D%get_noris() >= params%fromp )then
                        l_has_lp = build%spproj%os_ptcl3D%isthere(params%fromp, 'lp')
                        if( l_has_lp ) project_lp = build%spproj%os_ptcl3D%get(params%fromp, 'lp')
                    endif
            end select
        else
            select case(trim(params%oritype))
                case('cls3D')
                    call lp_project%read_segment(params%oritype, params%projfile)
                    if( lp_project%os_cls3D%get_noris() >= params%fromp )then
                        l_has_lp = lp_project%os_cls3D%isthere(params%fromp, 'lp')
                        if( l_has_lp ) project_lp = lp_project%os_cls3D%get(params%fromp, 'lp')
                    endif
                case('ptcl3D')
                    ! the particle record fromp alone: the whole segment of a large project would be read for it
                    call bos%open(params%projfile)
                    if( bos%get_n_records(PTCL3D_SEG) >= params%fromp )then
                        call os_rec%new(params%fromp, is_ptcl=.true.)
                        call bos%read_segment(PTCL3D_SEG, os_rec, fromto=[params%fromp,params%fromp])
                        l_has_lp = os_rec%isthere(params%fromp, 'lp')
                        if( l_has_lp ) project_lp = os_rec%get(params%fromp, 'lp')
                        call os_rec%kill
                    endif
                    call bos%close
                case DEFAULT
                    call lp_project%read_segment(params%oritype, params%projfile)
                    if( lp_project%os_ptcl3D%get_noris() >= params%fromp )then
                        l_has_lp = lp_project%os_ptcl3D%isthere(params%fromp, 'lp')
                        if( l_has_lp ) project_lp = lp_project%os_ptcl3D%get(params%fromp, 'lp')
                    endif
            end select
        endif
        if( l_has_lp .and. project_lp > TINY )then
            call build%spproj_field%set_all2single('lp', project_lp)
            if( params%l_nonuniform_lpset )then
                project_find = calc_fourier_index(project_lp, params%box, params%smpd)
                if( cline%defined('lpstop') )then
                    lpstop_find  = calc_fourier_index(params%lpstop, params%box, params%smpd)
                    project_find = min(project_find, lpstop_find)
                endif
                promoted_lp     = calc_lowpass_lim(project_find, params%box, params%smpd)
                l_log_promotion = (.not. cline%defined('lp')) .or. abs(params%lp - promoted_lp) > 1.e-3
                params%kfromto(2) = project_find
                params%lp         = promoted_lp
                params%l_lpset    = .true.
                call cline%set('lp', params%lp)
                ! Persist the effective value after applying lpstop, not the
                ! potentially finer raw NU handoff read from the project.
                call build%spproj_field%set_all2single('lp', params%lp)
                if( l_log_promotion )then
                    write(logfhandle,'(A,F8.3,A)') &
                        &'>>> NU filter promoted matching low-pass to command line: ', params%lp, ' A'
                endif
            endif
        endif
        call lp_project%kill
    end subroutine refresh_matching_lp_from_project

    !> Copy a previous run's trailing accumulator chains into the current directory as complete artifact sets
    !! only: the paired raw (B,D) artifacts, since a halfmap cannot reconstruct those sufficient statistics
    subroutine carry_over_trail_rec_chains( params, prev_refine_path )
        use simple_refine3D_provenance, only: provenance_file
        type(parameters), intent(in) :: params
        class(string),    intent(in) :: prev_refine_path
        type(string) :: chain_files(2), manifest, record
        integer      :: state, ifile
        logical      :: l_complete
        do state = 1, params%nstates
            chain_files(1) = refine3D_rec_trail_accum_fname(state, 'even')
            chain_files(2) = refine3D_rec_trail_accum_fname(state, 'odd')
            manifest = refine3D_rec_trail_manifest_fname(state)
            if( simple_abspath(prev_refine_path//manifest, check_exists=.false.) == &
                &simple_abspath(manifest, check_exists=.false.) ) cycle
            record = provenance_file(manifest)
            if( file_exists(manifest) ) call del_file(manifest)
            if( file_exists(record) ) call del_file(record)
            do ifile = 1, 2
                if( file_exists(chain_files(ifile)) ) call del_file(chain_files(ifile))
            enddo
            l_complete = file_exists(prev_refine_path//chain_files(1)) .and. &
                &file_exists(prev_refine_path//chain_files(2)) .and. file_exists(prev_refine_path//manifest)
            if( .not. l_complete )then
                ! a run that ended before writing its chain leaves no manifest: re-seeded from the first sample
                write(logfhandle,'(A)') log_item('PCG TRAIL', 'state '//int2str(state)//&
                    &', no complete trailing chain to continue from; it is re-seeded')
                cycle
            endif
            call simple_copy_file(prev_refine_path//chain_files(1), chain_files(1))
            call simple_copy_file(prev_refine_path//chain_files(2), chain_files(2))
            if( file_exists(prev_refine_path//record) ) call simple_copy_file(prev_refine_path//record, record)
            call simple_copy_file(prev_refine_path//manifest, manifest)
            call chain_files(1)%kill
            call chain_files(2)%kill
        enddo
    end subroutine carry_over_trail_rec_chains

    subroutine activate_ptcl3D_states_from_selection( build, params )
        type(builder),    intent(inout) :: build
        type(parameters), intent(in)    :: params
        integer :: iptcl, nptcls2D, nptcls3D, nactive
        if( trim(params%oritype) /= 'ptcl3D' ) return
        if( build%spproj_field%count_state_gt_zero() > 0 ) return
        nptcls3D = build%spproj_field%get_noris()
        nptcls2D = build%spproj%os_ptcl2D%get_noris()
        nactive  = 0
        if( nptcls2D == nptcls3D .and. nptcls2D > 0 .and. build%spproj%os_ptcl2D%isthere('state') )then
            do iptcl = 1,nptcls3D
                if( build%spproj%os_ptcl2D%get_state(iptcl) > 0 )then
                    call build%spproj_field%set_state(iptcl, 1)
                    nactive = nactive + 1
                else
                    call build%spproj_field%set_state(iptcl, 0)
                endif
            end do
        endif
        if( nactive == 0 )then
            call build%spproj_field%set_all2single('state', 1.0)
        endif
    end subroutine activate_ptcl3D_states_from_selection

    subroutine seed_multistate_startup_labels( build, params, cline )
        type(builder),    intent(inout) :: build
        type(parameters), intent(in)    :: params
        type(cmdline),    intent(in)    :: cline
        logical :: l_any_vols, l_complete_vols
        integer :: n_state_bins
        if( params%nstates <= 1 ) return
        ! a pass that searches no state (refine=sigma, eval, cont) leaves the particle field as it
        ! is: a collapsed multi-state project, all in one state, must not be relabelled at random
        if( .not. labels_may_change(params) ) return
        l_any_vols      = any_volume_source_defined(cline, params%nstates)
        l_complete_vols = complete_volume_source_defined(cline, params%nstates)
        if( l_any_vols .and. .not.l_complete_vols )then
            THROW_HARD('multi-state refine3D requires either all vol1..volN inputs or none')
        endif
        n_state_bins = build%spproj_field%get_n('state')
        if( n_state_bins == params%nstates ) return
        if( n_state_bins > 1 )then
            write(logfhandle,*) 'nstates requested, state bins found: ', params%nstates, n_state_bins
            THROW_HARD('multi-state refine3D found inconsistent existing state assignments')
        endif
        call activate_ptcl3D_states_from_selection(build, params)
        call gen_labelling(build%spproj_field, params%nstates, 'uniform')
    end subroutine seed_multistate_startup_labels

    !> .false. for a refine3D pass that searches no state (refine=sigma, eval, cont): it neither
    !! seeds nor writes state labels, and leaves the particles' states as it found them (refine=cont
    !! refines each pose against its own state, so an empty state is no inconsistency).
    pure logical function labels_may_change( params ) result( l_may )
        type(parameters), intent(in) :: params
        select case(trim(params%refine))
            case('sigma','eval','cont','shift')
                l_may = .false.
            case DEFAULT
                l_may = .true.
        end select
    end function labels_may_change

    subroutine assert_multistate_populations( build, params )
        type(builder),    intent(inout) :: build
        type(parameters), intent(in)    :: params
        integer :: state, pop
        if( params%nstates <= 1 ) return
        if( .not. params%l_prob_align_mode ) return
        do state = 1,params%nstates
            pop = build%spproj_field%get_pop(state, 'state')
            if( pop <= PROB_MULTISTATE_MIN_POP )then
                write(logfhandle,*) 'state, population, required minimum: ', state, pop, PROB_MULTISTATE_MIN_POP + 1
                THROW_HARD('refine3D refine=prob multi-state startup has an insufficient state population')
            endif
        end do
    end subroutine assert_multistate_populations

    subroutine materialize_reprojection_model( params, cline, build )
        use simple_matcher_smpl_and_lplims, only: set_bp_range3D
        type(parameters), intent(inout) :: params
        type(cmdline),    intent(inout) :: cline
        type(builder),    intent(inout) :: build
        class(projector_device), allocatable :: device
        type(gpu_traffic),       target      :: traffic
        call set_bp_range3D(params, build, cline)
        call open_model_projector(params, traffic, device)
        ! a device that was not made is an absent argument: the host's loop projects
        call materialize_reprojection_model_from_volumes(params, build, cline, cleanup_pftc=.true., device=device)
        call close_model_projector(traffic, device)
    end subroutine materialize_reprojection_model

    !> The device that interpolates an iteration's polar model, made when the key mlx asks for the GPU and this node
    !! has one; none on the CPU route, where no call of the GPU library is made. A required route that cannot be
    !! had stops. traffic must live until close_model_projector.
    subroutine open_model_projector( params, traffic, device )
        use simple_compute_route,            only: compute_route, gpu_route_built
        use simple_gpu_device,               only: gpu_device
        use simple_projector_device,         only: PROJECTOR_DEVICE_TILE_BYTES
        use simple_projector_device_factory, only: make_projector_device
        type(parameters),                     intent(in)    :: params
        type(gpu_traffic),       target,      intent(inout) :: traffic
        class(projector_device), allocatable, intent(out)   :: device
        character(len=:), allocatable :: message
        type(compute_route) :: route
        type(gpu_device)    :: gpu
        integer             :: status
        call traffic%new
        call route%new(trim(params%mlx), gpu_route_built())
        if( route%needs_look() )then
            if( params%l_cart_refine )then
                call route%no_gpu_form('a Cartesian pass''s model')
            else
                call gpu%new
                ! the projection on the device is one custom kernel
                call route%look(gpu%is_usable(), gpu%has_kernels(), .true., gpu%why_not())
                if( route%on_gpu() )then
                    call make_projector_device(KBWINSZ, KBALPHA, PROJECTOR_DEVICE_TILE_BYTES, gpu%largest_buffer_bytes(),&
                        &traffic, device, status, message)
                    if( status /= 0 ) call route%fall_back(message)
                endif
                call gpu%kill
            endif
        endif
        if( route%refused() ) THROW_HARD(route%why())
        write(logfhandle,'(A)') '>>> REPROJECTION COMPUTE ROUTE '//route%describe()
        call route%kill
    end subroutine open_model_projector

    !> Logs what the model's device did and releases it and its memory on the GPU.
    subroutine close_model_projector( traffic, device )
        type(gpu_traffic),                    intent(inout) :: traffic
        class(projector_device), allocatable, intent(inout) :: device
        if( allocated(device) )then
            write(logfhandle,'(A)') '>>> REPROJECTION DEVICE '//device%describe()
            call device%kill
            deallocate(device)
        endif
        call traffic%kill
    end subroutine close_model_projector

    !> The distributed master's reprojection model on its own builder: the general toolbox is made at the first
    !! iteration (crop, directions and masks are fixed for one refine3D run), its volumes made again on later ones;
    !! the search toolbox, the band and the model every iteration. The first iteration reads the segments the model uses
    !! as the file holds them (the start reconstruction may have written them); the master then holds its project and
    !! writes the particle field before the workers start and at the end of every iteration.
    subroutine materialize_reprojection_model_master( self, params, cline, build )
        use simple_matcher_smpl_and_lplims, only: set_bp_range3D
        class(refine3D_distr_strategy), intent(inout) :: self
        type(parameters),               intent(inout) :: params
        type(cmdline),                  intent(inout) :: cline
        type(builder),                  intent(inout) :: build
        class(projector_device), allocatable :: device
        type(gpu_traffic),       target      :: traffic
        type(cmdline) :: cline_ref
        cline_ref = cline
        call cline_ref%set('nthr', self%nthr_master)
        if( self%l_master_tbox )then
            ! the previous model's clean-up released the volumes the general toolbox makes
            call build%new_vols(params)
        else
            call build%spproj%read_non_data_segments(params%projfile)
            call build%spproj%read_segment('out',    params%projfile)
            call build%spproj%read_segment('optics', params%projfile)
            call build%spproj%read_segment(params%oritype, params%projfile)
            ! projinfo names this file, as a full read leaves it (a project copied from another directory names its
            ! source)
            call build%spproj%update_projinfo(params%projfile)
            call build%build_general_tbox(params, cline_ref, do3d=.true.)
            self%l_master_tbox = .true.
        endif
        call build%build_strategy3D_tbox(params)
        call set_bp_range3D(params, build, cline_ref)
        if( params%l_nonuniform_lpset .and. params%l_lpset .and. cline_ref%defined('lp') )then
            call cline%set('lp', params%lp)
        endif
        call open_model_projector(params, traffic, device)
        ! a device that was not made is an absent argument: the host's loop projects
        call materialize_reprojection_model_from_volumes(params, build, cline_ref, cleanup_pftc=.true., device=device)
        call close_model_projector(traffic, device)
        call cline_ref%kill
    end subroutine materialize_reprojection_model_master

    subroutine reset_refine3D_bench( bench )
        type(refine3D_bench_state), intent(inout) :: bench
        bench%t_init      = 0
        bench%t_model     = 0
        bench%t_sigma     = 0
        bench%t_sigma_prep = 0
        bench%t_prob      = 0
        bench%t_sched     = 0
        bench%t_assemble  = 0
        bench%t_tot       = 0
        bench%rt_init     = 0.
        bench%rt_model    = 0.
        bench%rt_sigma    = 0.
        bench%rt_sigma_prep = 0.
        bench%rt_prob     = 0.
        bench%rt_sched    = 0.
        bench%rt_assemble = 0.
        bench%rt_tot      = 0.
        bench%sigma2_nptcls  = 0
        bench%sigma2_nshells = 0
        bench%sigma2_nbytes  = 0_int64
        bench%sigma2_nrows_updated = 0
        bench%frac_srch      = -1.
    end subroutine reset_refine3D_bench

    !> Context of the sigma2 transaction for the strategy bench file: the committed store's
    !! dimensions and the active rows carrying the current sampling marker (updated this iteration)

    subroutine write_strategy_bench_report( params, bench, execution_mode )
        use simple_matcher_ptcl_io, only: write_mem_bench_context
        use simple_bench_io,        only: open_bench_report
        type(parameters),           intent(in) :: params
        type(refine3D_bench_state), intent(in) :: bench
        character(len=*),           intent(in) :: execution_mode
        integer              :: fnr
        real(timer_int_kind) :: rt_accounted
        if( .not. L_BENCH_GLOB ) return
        rt_accounted = 0.
        if( bench%rt_tot > TINY )then
            rt_accounted = 100. * (bench%rt_init + bench%rt_prob + bench%rt_sched + bench%rt_assemble) / bench%rt_tot
        endif
        call open_bench_report(fnr, 'REFINE3D_STRATEGY', iter=params%which_iter)
        write(fnr,'(a)') '*** BENCHMARK CONTEXT ***'
        write(fnr,'(a,a)')  'refine3D execution mode             : ', trim(execution_mode)
        write(fnr,'(a,a)')  'refine3D refine mode                : ', trim(params%refine)
        write(fnr,'(a,i0)') 'refine3D nspace                     : ', params%nspace
        write(fnr,'(a,i0)') 'refine3D nstates                    : ', params%nstates
        write(fnr,'(a,i0)') 'refine3D kfrom                      : ', params%kfromto(1)
        write(fnr,'(a,i0)') 'refine3D kto                        : ', params%kfromto(2)
        write(fnr,'(a,i0)') 'refine3D sigma2 store particles     : ', bench%sigma2_nptcls
        write(fnr,'(a,i0)') 'refine3D sigma2 store shells        : ', bench%sigma2_nshells
        write(fnr,'(a,i0)') 'refine3D sigma2 store bytes         : ', bench%sigma2_nbytes
        write(fnr,'(a,i0)') 'refine3D sigma2 rows updated        : ', bench%sigma2_nrows_updated
        if( bench%frac_srch >= 0. ) write(fnr,'(a,f0.3)') 'refine3D % search space scanned     : ', bench%frac_srch
        call write_mem_bench_context(fnr, 'refine3D')
        write(fnr,'(a)') ''
        write(fnr,'(a)') '*** TIMINGS (s) ***'
        write(fnr,'(a,1x,f0.2)') 'refine3D strategy setup/init        :', bench%rt_init
        write(fnr,'(a,1x,f0.2)') 'refine3D reprojection model         :', bench%rt_model
        write(fnr,'(a,1x,f0.3)') 'refine3D sigma2 candidate prep      :', bench%rt_sigma_prep
        write(fnr,'(a,1x,f0.3)') 'refine3D sigma2 commit              :', bench%rt_sigma
        write(fnr,'(a,1x,f0.2)') 'refine3D sample draw                :', bench%rt_prob
        write(fnr,'(a,1x,f0.2)') 'refine3D matcher/scheduler          :', bench%rt_sched
        write(fnr,'(a,1x,f0.2)') 'refine3D assembly/postprocess       :', bench%rt_assemble
        write(fnr,'(a,1x,f0.2)') 'refine3D total time                 :', bench%rt_tot
        write(fnr,'(a,1x,f0.2)') 'refine3D % accounted for            :', rt_accounted
        call fclose(fnr)
    end subroutine write_strategy_bench_report

    !> the probabilistic assignment's state readout (more than one state drawn) on the convergence object, for the
    !! statistics file of this iteration's check_conv3D; from as many rows as the log line needs
    subroutine store_state_readout( conv, rec )
        use simple_eul_prob_tab_utils, only: prob_readout, PROB_NEFF_MIN_ROWS
        type(convergence),  intent(inout) :: conv
        type(prob_readout), intent(in)    :: rec
        real, allocatable :: share(:)
        integer :: s
        if( rec%states%nstates < 2 .or. rec%states%nrows < PROB_NEFF_MIN_ROWS ) return
        allocate(share(rec%states%nstates))
        do s = 1, rec%states%nstates
            share(s) = rec%states%unref_share(s)
        enddo
        call conv%set_state_readout(rec%states%neff_draw(), rec%states%neff_phys(), rec%states%mode_frac(), share)
        deallocate(share)
    end subroutine store_state_readout

    subroutine write_iteration_states( params, build )
        type(parameters), intent(in) :: params
        type(builder),    intent(in) :: build
        type(string) :: fname
        integer      :: fnr, iptcl
        if( params%print_states /= 'yes' ) return
        fname = 'states_iter'//int2str_pad(params%which_iter, 3)//'.txt'
        call fopen(fnr, file=fname, status='replace', action='write')
        write(fnr,'(a)') '# pind state updatecnt'
        do iptcl = 1, build%spproj_field%get_noris()
            write(fnr,'(i0,1x,i0,1x,i0)') build%spproj_field%get_int(iptcl, 'pind'), &
                &build%spproj_field%get_state(iptcl), &
                &build%spproj_field%get_updatecnt(iptcl)
        enddo
        call fclose(fnr)
        call fname%kill
    end subroutine write_iteration_states

    ! ======================================================================
    ! SHARED-MEMORY STRATEGY METHODS
    ! ======================================================================

    !> oritype=cls3D refines the class-average field: it must hold one entry per class average registered in out
    subroutine check_cls3D_field( params, build )
        type(parameters), intent(in) :: params
        type(builder),    intent(in) :: build
        type(string) :: errmsg
        if( trim(params%oritype) /= 'cls3D' ) return
        if( build%spproj%os_cls3D%get_noris() == params%nptcls ) return
        errmsg = 'refine3D oritype=cls3D: the cls3D field holds '//int2str(build%spproj%os_cls3D%get_noris())//&
            &' entries for '//int2str(params%nptcls)//' class averages in '//params%projfile%to_char()
        THROW_HARD(errmsg%to_char())
    end subroutine check_cls3D_field

    subroutine inmem_initialize(self, params, build, cline)
        use simple_matcher_smpl_and_lplims, only: adopt_run_seed
        use simple_eul_prob_tab_utils,      only: start_shift_state
        class(refine3D_inmem_strategy), intent(inout) :: self
        type(parameters),               intent(inout) :: params
        type(builder),                  intent(inout) :: build
        type(cmdline),                  intent(inout) :: cline
        integer :: startit
        logical :: l_proj_dirty
        ! Full in-memory toolbox build (required for refine3D_exec)
        call build%init_params_and_build_strategy3D_tbox(cline, params)
        self%requested_trs = params%trs
        self%requested_doshift = params%l_doshift
        ! Child command lines stay in the execution directory owned by this run.
        call cline%set('mkdir', 'no')
        call check_followup_request(params)
        call check_cls3D_field(params, build)
        ! startit
        startit = 1
        if( cline%defined('startit') ) startit = params%startit
        l_proj_dirty = .false.
        ! Some refine modes manage sampling/updatecnt internally
        if( params%l_prob_align_mode )then
            ! the sample and updatecnt are the master's draw's (sample_ptcls4prob3D)
        else if( trim(params%refine) == 'sigma' )then
            ! a residual-only sigma2 pass leaves the update history as it is
        else
            if( startit == 1 .and. .not. self%startup%preserves_history() )then
                call build%spproj_field%clean_entry('updatecnt', 'sampled')
                l_proj_dirty = .true.
            endif
        endif
        if( trim(params%continue) == 'yes' )then
            THROW_HARD('shared-memory implementation of refine3D does not support continue=yes')
        endif
        ! the run's seed of the keyed draws (the probabilistic routes), before any draw of the run
        if( params%l_prob_align_mode ) call adopt_run_seed(params, build)
        ! Input reference validation
        if( .not. file_exists(params%vols(1)) ) then
            THROW_HARD('shared-memory implementation of refine3D needs starting volume input')
        endif
        call invalidate_fresh_start_refs_from_volumes(params, cline, startit)
        ! the dynamic centring's state (shift_sigma > 0): a workflow's first run marks every particle as not yet
        ! centred (the sentinel), whatever the key's state in this run; a search about the stored poses, or
        ! keep_centring=yes (refine3D_auto on a native project), keeps the widths the workflow before left
        if( startit == 1 )then
            call start_shift_state(build%spproj_field, keeps_shift_state(params))
            l_proj_dirty = .true.
        endif
        ! STATE LABEL INIT, as the distributed master: a fresh multi-state start (the first
        ! iteration) on a project whose particles are all in one state draws uniform labels (none in
        ! a pass that searches no state). A later stage of a workflow, whose states may have emptied,
        ! continues from its labels as before
        if( params%nstates > 1 .and. startit == 1 .and. labels_may_change(params) .and. &
            &build%spproj_field%get_n('state') <= 1 )then
            call seed_multistate_startup_labels(build, params, cline)
            call assert_multistate_populations(build, params)
            l_proj_dirty = .true.
        endif
        ! Initial orientation parameters; a Cartesian pass continues from existing poses (C11)
        if( params%l_cart_refine ) call check_cont_seeds(build%spproj_field)
        if( build%spproj%is_virgin_field(params%oritype) )then
            if( trim(params%refine) == 'shift' ) THROW_HARD('refine=shift requires stored orientations')
            call build%spproj_field%rnd_oris
            l_proj_dirty = .true.
        endif
        if( l_proj_dirty ) call build%spproj%write_segment_inside(params%oritype)
        ! objfun=euclid initialisation
        self%l_sigma = sigma_update_enabled(params)
        if( self%l_sigma )then
            ! Ensure e/o partitioning prior to calc_pspec
            call ensure_field_halves(build%spproj, params%oritype, params%projfile)
            call ensure_canonical_sigma2(params, build, cline, startit)
        endif
        call ensure_spherical_startup(params,cline,build%spproj,params%box_crop,params%smpd_crop)
        ! Keep run-time counters consistent with the new high-level loop
        params%startit    = startit
        params%which_iter = params%startit
        if( .not.cline%defined('extr_iter') ) params%extr_iter = params%startit
        params%outfile    = 'algndoc'//METADATA_EXT
        call start_trail_store(self, params)
    end subroutine inmem_initialize

    subroutine inmem_execute_iteration(self, params, build, cline, converged)
        use simple_strategy3D_matcher, only: refine3D_exec
        use simple_rnd,                only: seed_rnd
        use simple_eul_prob_tab_utils, only: prob_readout
        class(refine3D_inmem_strategy), intent(inout) :: self
        type(parameters),               intent(inout) :: params
        type(builder),                  intent(inout) :: build
        type(cmdline),                  intent(inout) :: cline
        logical,                        intent(out)   :: converged
        type(prob_readout)      :: readout
        type(cmdline)           :: cline_followup
        integer(timer_int_kind) :: t_recphase
        integer                 :: state, iter, extr_iter
        logical                 :: l_write_partial_recs, l_followup, l_force_full_first
        type(string)            :: volname
        601 format(A,1X,F12.3)
        if( L_BENCH_GLOB )then
            call reset_refine3D_bench(self%bench)
            self%bench%t_init = tic()
            self%bench%t_tot  = self%bench%t_init
        endif
        iter      = params%which_iter
        extr_iter = params%extr_iter
        l_force_full_first = self%startup%begin_iteration(params, cline)
        call self%conv%print_iteration(params%which_iter)
        ! Geometry and the authoritative project live for the command; model payloads live for a pass.
        ! Keep the shared-memory alignment phase's intrinsic random stream explicit.
        call seed_rnd
        !$ call omp_set_num_threads(params%nthr)
        nthr_glob = params%nthr
        ! The run's requested bounds are separate from convergence's next-step proposal.
        params%trs = self%requested_trs
        params%l_doshift = self%requested_doshift
        call build%new_vols(params)
        call build%build_strategy3D_tbox(params)
        params%outfile    = 'algndoc'//METADATA_EXT
        ! communicate iteration counters
        call cline%set('startit',    params%startit)
        call cline%set('which_iter', params%which_iter)
        call cline%set('extr_iter',  params%extr_iter)
        ! noise regularization / annealing
        if( params%l_noise_reg )then
            params%eps = inv_cos_decay(params%which_iter, params%maxits_glob, params%eps_bounds)
            write(logfhandle,601) '>>> SNR, WHITE NOISE REGULARIZATION           ', params%eps
        endif
        if( params%l_lam_anneal )then
            params%lambda = cos_decay(params%which_iter, params%maxits_glob, params%lam_bounds)
            write(logfhandle,601) '>>> LAMBDA, MAP CONNECTIVITY ANNEALING        ', params%lambda
        endif
        if( L_BENCH_GLOB ) self%bench%t_model = tic()
        call materialize_reprojection_model(params, cline, build)
        if( L_BENCH_GLOB ) self%bench%rt_model = toc(self%bench%t_model)
        ! the probabilistic modes run their pipeline inside refine3D_exec on this project (the sample, the fill, the
        ! draws, the continuous pass); the matching low-pass limit the matcher starts from is the command line's, as it was
        ! when the pre-step ran on its own parameters
        if( L_BENCH_GLOB )then
            self%bench%rt_init = toc(self%bench%t_init)
            self%bench%t_prob  = tic()
        endif
        if( params%l_prob_align_mode )then
            if( cline%defined('lp') ) params%lp = cline%get_rarg('lp')
        endif
        if( L_BENCH_GLOB )then
            self%bench%rt_prob = toc(self%bench%t_prob)
            self%bench%t_sched = tic()
        endif
        ! main refinement step
        l_write_partial_recs = trim(params%volrec) .eq. 'yes'
        if( l_write_partial_recs )then
            call remove_rec_raw_files(params%nstates, params%nparts, params%numlen)
        endif
        if( self%l_sigma )then
            if( L_BENCH_GLOB ) self%bench%t_sigma_prep = tic()
            call prepare_canonical_sigma_update(params, build)
            if( L_BENCH_GLOB ) self%bench%rt_sigma_prep = toc(self%bench%t_sigma_prep)
        endif
        ! with the continuous pass (pose_cont=yes) one reconstruction per iteration comes from the refined
        ! poses: the discrete pass writes no partial reconstructions
        l_followup = continuous_pass_follows(params)
        call refine3D_exec(params, build, cline, params%which_iter, converged, l_write_partial_recs .and. .not. l_followup, &
            &readout=readout)
        call store_state_readout(self%conv, readout)
        call report_sigma2_anchor(params, build, params%kfromto)
        if( l_followup )then
            ! The continuous pass consumes the committed poses and sample on this same project.
            cline_followup = cline
            call cline_followup%set('refine',    'cont')
            call cline_followup%set('pose_cont', 'yes')
            call cline_followup%set('shift_sigma', 0.) ! the map does not run in the Cartesian pass
            if( .not. allocated(self%params_followup) )then
                allocate(self%params_followup)
                call self%params_followup%new(cline_followup)
            else
                call seed_rnd
            endif
            self%params_followup%which_iter    = iter
            self%params_followup%extr_iter     = extr_iter
            self%params_followup%outfile       = params%outfile
            self%params_followup%update_frac   = params%update_frac
            self%params_followup%l_update_frac = params%l_update_frac
            self%params_followup%l_trail_rec   = params%l_trail_rec
            self%params_followup%sigma2_weight = params%sigma2_weight
            call build%build_strategy3D_tbox(self%params_followup)
            ! no new sigma2 transaction: the continuous pass rewrites the discrete pass's ranges from them
            call refine3D_exec(self%params_followup, build, cline_followup, iter, converged, l_write_partial_recs)
            call cline_followup%kill
        endif

        call write_iteration_states(params, build)
        if( L_BENCH_GLOB )then
            self%bench%rt_sched   = toc(self%bench%t_sched)
            self%bench%t_assemble = tic()
        endif
        ! A residual-only sigma pass does not own orientation artifacts.
        if( trim(params%refine) /= 'sigma' )then
            do state = 1, params%nstates
                call build%spproj_field%write_projdir_heatmap(state, params%nspace, refine3D_oris_heatmap_fname(state))
            enddo
        endif
        if( l_write_partial_recs )then
            t_recphase = tic()
            call assemble_refine3D_rec(cline, params, build, trail_store=self%trail_store)
            call report_rec_master_phase(params, t_recphase, params%nthr)
            if( trim(params%volrec) .eq. 'yes' )then
                do state = 1, params%nstates
                    volname = refine3D_state_vol_fname(state)
                    if( .not. file_exists(volname) ) cycle
                    call plot_refine3D_state_fsc(params, state, iter)
                    call adopt_refine3D_reference(params, cline, state, volname)
                end do
            endif
        endif
        if( l_write_partial_recs ) call refresh_resolution_fields_from_fsc(params, build)
        converged = .false.
        select case(trim(params%refine))
            case('sigma')
                ! no convergence report for sigma-only updates
            case default
                converged = self%conv%check_conv3D(params, cline, build%spproj_field, params%msk)
                if( L_BENCH_GLOB ) self%bench%frac_srch = self%conv%get('frac_srch')
        end select
        ! after the report: under nonuniform_lpset the refresh replaces params%lp, the band this iteration matched
        if( l_write_partial_recs ) call refresh_matching_lp_from_project(params, build, cline, l_memory=.true.)
        if( L_BENCH_GLOB ) self%bench%rt_assemble = toc(self%bench%t_assemble)
        if( self%l_sigma )then
            if( canonical_sigma_commit_deferred(params, converged) )then
                write(logfhandle,'(A)') '>>> SIGMA2 UPDATE: deferring final canonical commit to the stage owner'
            else
                if( L_BENCH_GLOB ) self%bench%t_sigma = tic()
                call seed_rnd
                call commit_sigma2_exec(params, build, params%which_iter, params%nthr)
                if( L_BENCH_GLOB ) self%bench%rt_sigma = toc(self%bench%t_sigma)
            endif
            if( L_BENCH_GLOB ) call read_sigma2_bench_counts(build, self%bench%sigma2_nptcls, self%bench%sigma2_nshells,&
                &self%bench%sigma2_nbytes, self%bench%sigma2_nrows_updated)
        endif
        if( l_force_full_first ) call self%startup%finish_iteration(params, cline)
        if( L_BENCH_GLOB ) self%bench%rt_tot = toc(self%bench%t_tot)
    end subroutine inmem_execute_iteration

    subroutine inmem_finalize_iteration(self, params, build)
        class(refine3D_inmem_strategy), intent(inout) :: self
        type(parameters),               intent(in)    :: params
        type(builder),                  intent(inout) :: build
        ! Publish the completed iteration; the next iteration consumes this same project in memory.
        if( trim(params%refine) /= 'sigma' ) call build%spproj%write_segment_inside(params%oritype)
        call write_strategy_bench_report(params, self%bench, 'shared-memory')
    end subroutine inmem_finalize_iteration

    subroutine inmem_finalize_run(self, params, build, cline)
        class(refine3D_inmem_strategy), intent(inout) :: self
        type(parameters),               intent(in)    :: params
        type(builder),                  intent(inout) :: build
        type(cmdline),                  intent(inout) :: cline
        integer, allocatable :: state_pops(:)
        type(string) :: fsc_file, vol, vol_iter
        integer      :: state
        call write_trail_store(self)
        ! report last iteration
        call cline%delete( 'startit' )
        call cline%set('endit', real(params%which_iter))
        ! update project with new orientations; a residual-only sigma2 pass
        ! (refine=sigma) has none: its sampling bookkeeping (updatecnt,
        ! sampled, cleared search statistics) is not an update and is not kept
        if( trim(params%refine) /= 'sigma' ) call build%spproj%write_segment_inside(params%oritype)
        call del_file(params%outfile)
        if( trim(params%volrec) .eq. 'yes' )then
            call get_state_pops(params, build, state_pops)
            do state = 1, params%nstates
                if( state_pops(state) == 0 )then
                    ! cleanup empty state
                    if( trim(params%oritype).eq.'cls3D' )then
                        call build%spproj%remove_entry_from_osout('vol_cavg', state)
                    else
                        call build%spproj%remove_entry_from_osout('vol', state)
                    endif
                    call build%spproj%remove_entry_from_osout('fsc', state)
                else
                    ! add state volume, fsc to os_out; a state that holds particles but was
                    ! never reconstructed has no map to register
                    fsc_file  = refine3D_fsc_fname(state)
                    vol       = refine3D_state_vol_fname(state)
                    if( file_exists(vol) .and. file_exists(fsc_file) )then
                        call build%spproj%add_fsc2os_out(fsc_file, state, params%box_crop)
                        vol_iter  = vol
                        if( trim(params%oritype).eq.'cls3D' )then
                            call build%spproj%add_vol2os_out(vol_iter, params%smpd_crop, state, 'vol_cavg')
                        else
                            call build%spproj%add_vol2os_out(vol_iter, params%smpd_crop, state, 'vol')
                        endif
                    endif
                endif
            end do
            call build%spproj%write_segment_inside('out')
        endif
        call simple_touch(JOB_FINISHED_FBODY)
        call fsc_file%kill
        call vol%kill
        call vol_iter%kill
    end subroutine inmem_finalize_run

    !> Per-state populations that decide whether a state's map is registered or carried forward: the
    !! hard labels, or with m_estimator=flex whether the state's frozen weights have applied mass (the
    !! states the reconstruction assembled); a weighted populated state reports its rounded effective
    !! sample size, at least 1
    subroutine get_state_pops( params, build, state_pops )
        use simple_state_weight_set, only: state_weight_set
        class(parameters),    intent(in)    :: params
        class(builder),       intent(inout) :: build
        integer, allocatable, intent(inout) :: state_pops(:)
        type(state_weight_set) :: wset
        integer                :: state
        if( allocated(state_pops) ) deallocate(state_pops)
        allocate(state_pops(params%nstates), source=0)
        if( params%l_m_estimator_flex )then
            call wset%new(build%spproj, build%spproj_field)
            if( wset%get_nstates() /= params%nstates ) THROW_HARD('state weight set and nstates disagree; get_state_pops')
            do state = 1, params%nstates
                if( wset%get_mass(state) > 0.d0 ) state_pops(state) = max(1, nint(wset%get_ess(state)))
            enddo
            call wset%kill
        else
            do state = 1, params%nstates
                state_pops(state) = build%spproj_field%get_pop(state, 'state')
            enddo
        endif
    end subroutine get_state_pops

    subroutine inmem_cleanup(self, params)
        class(refine3D_inmem_strategy), intent(inout) :: self
        type(parameters),               intent(in)    :: params
        if( allocated(self%params_followup) ) deallocate(self%params_followup)
        call self%startup%kill
        call kill_trail_store(self)
    end subroutine inmem_cleanup

    !> the run's trailing chain is held from its first trailing assembly to finalize_run
    subroutine start_trail_store( self, params )
        class(refine3D_strategy), intent(inout) :: self
        class(parameters),        intent(in)    :: params
        call kill_trail_store(self)
        if( .not. params%l_trail_rec ) return
        allocate(self%trail_store)
        call self%trail_store%new(params%nstates)
    end subroutine start_trail_store

    !> the chain pairs the run holds, written as the iteration that last published each would have left it
    subroutine write_trail_store( self )
        class(refine3D_strategy), intent(inout) :: self
        if( allocated(self%trail_store) ) call self%trail_store%write
    end subroutine write_trail_store

    subroutine kill_trail_store( self )
        class(refine3D_strategy), intent(inout) :: self
        if( .not. allocated(self%trail_store) ) return
        call self%trail_store%kill
        deallocate(self%trail_store)
    end subroutine kill_trail_store

    ! ======================================================================
    ! DISTRIBUTED STRATEGY METHODS
    ! ======================================================================

    subroutine distr_initialize(self, params, build, cline)
        use simple_exec_helpers,            only: set_master_num_threads
        use simple_commanders_rec,          only: commander_rec3D
        use simple_matcher_smpl_and_lplims, only: adopt_run_seed
        use simple_eul_prob_tab_utils,      only: start_shift_state
        use simple_resource_records,        only: write_resources_survey
        class(refine3D_distr_strategy), intent(inout) :: self
        type(parameters),               intent(inout) :: params
        type(builder),                  intent(inout) :: build
        type(cmdline),                  intent(inout) :: cline
        type(commander_rec3D) :: xrec3D
        type(cmdline)         :: cline_tmp
        type(string)          :: prev_refine_path, fname_vol, vol, fsc_file, chain_files(2), manifest
        real                  :: smpd
        integer               :: state, box
        logical               :: fall_over, vol_defined
        character(len=8)      :: recorded
        ! deal with #threads for the master process
        call set_master_num_threads(self%nthr_master, string('REFINE3D'))
        ! Local options / flags
        self%l_multistates = cline%defined('nstates')
        ! init project
        call build%init_params_and_build_spproj(cline, params)
        ! a planned layout resolves the run's parts, units, threads and route before anything reads them
        if( params%nparts == 0 ) call apply_plan(self, params, cline)
        call check_followup_request(params)
        ! sanity check
        fall_over = .false.
        select case(trim(params%oritype))
            case('ptcl3D')
                fall_over = build%spproj%get_nptcls() == 0
            case('cls3D')
                fall_over = build%spproj%os_out%get_noris() == 0
            case DEFAULT
                write(logfhandle,*)'Unsupported ORITYPE; simple_refine3D_strategy :: distr_initialize'
        end select
        if( fall_over ) THROW_HARD('no particles found! refine3D distributed master')
        call check_cls3D_field(params, build)
        ! the node and the run's allowance, once, beside the iterations' records
        call write_resources_survey(params%ncpus, params%ngpus)
        ! the run's seed of the keyed draws (the probabilistic routes), before any part is scheduled: continue=yes
        ! reuses the recorded one
        if( params%l_prob_align_mode ) call adopt_run_seed(params, build)
        if( .not. self%l_multistates .and. params%nstates > 1 )then
            THROW_HARD('nstates > 1 but refine mode is single')
        endif
        ! final iteration with combined e/o
        self%l_combine_eo = .false.
        if( trim(params%combine_eo).eq.'yes' )then
            self%l_combine_eo = .true.
            call cline%set('combine_eo','no')
            params%combine_eo = 'no'
        endif
        ! set mkdir to no (to avoid nested directory structure in scheduled parts)
        call cline%set('mkdir', 'no')
        ! distributed environment: partitions balance the particles with state > 0; a queue the command line names
        ! decides over the project's saved one, and local_resident, named or saved, runs the parts on resident lanes
        if( cline%defined('qsys_name') )then
            call self%qenv%new(params, params%nparts, l_active=build%spproj_field%included(),&
                &qsys_request=string(trim(params%qsys_name)))
        else
            call self%qenv%new(params, params%nparts, l_active=build%spproj_field%included())
        endif
        if( allocated(self%plan) )then
            ! a resident lane takes no allocation record yet: a planned part would run without its lane's route,
            ! threads and budgets
            if( self%qenv%runs_resident() ) THROW_HARD('nparts=0 plans a layout for part scripts; resident lanes (qsys_name=local_resident) do not take one yet')
            call self%qenv%qscripts%set_lanes(self%lanes)
        endif
        ! prepare prototype command lines
        self%cline_rec3D = cline
        self%cline_commit_sigma2   = cline
        call strip_refine3D_search_only_args(self%cline_rec3D)
        call strip_refine3D_search_only_args(self%cline_commit_sigma2)
        call self%cline_rec3D%set('sphere_fsc','yes')
        call self%cline_rec3D%set( 'prg', 'reconstruct3D' )
        call self%cline_commit_sigma2%set(   'prg', 'commit_sigma2' )
        ! E/O PARTITIONING (required for consistent e/o reconstructions)
        call ensure_field_halves(build%spproj, params%oritype, params%projfile)
        ! CONTINUE / STARTUP
        if( params%continue .eq. 'yes' )then
            ! Continuing from previous refinement round
            do state=1,params%nstates
                vol = 'vol' // int2str(state)
                if( trim(params%oritype).eq.'cls3D' )then
                    call build%spproj%get_vol('vol_cavg', state, fname_vol, smpd, box)
                else
                    call build%spproj%get_vol('vol', state, fname_vol, smpd, box)
                endif
                call cline%set(vol%to_char(), fname_vol)
                params%vols(state) = fname_vol
            end do
            prev_refine_path = get_fpath(fname_vol)
            if( simple_abspath(prev_refine_path,check_exists=.false.) .eq. CWD_GLOB )then
                do state=1,params%nstates
                    fsc_file  = refine3D_fsc_fname(state)
                    if( params%oritype == 'ptcl3D' ) cycle
                    if( .not.file_exists(fsc_file)) THROW_HARD('Missing file: '//fsc_file%to_char())
                end do
                if( params%l_trail_rec )then
                    do state = 1, params%nstates
                        chain_files(1) = refine3D_rec_trail_accum_fname(state, 'even')
                        chain_files(2) = refine3D_rec_trail_accum_fname(state, 'odd')
                        ! a run that ended before writing its chain left none, or no manifest: re-seeded from the first sample
                        manifest = refine3D_rec_trail_manifest_fname(state)
                        if( .not. file_exists(chain_files(1)) .or. .not. file_exists(chain_files(2)) .or. &
                            &.not. file_exists(manifest) )then
                            write(logfhandle,'(A)') log_item('PCG TRAIL', 'state '//int2str(state)//&
                                &', no complete trailing chain to continue from; it is re-seeded')
                        endif
                        call chain_files(1)%kill
                        call chain_files(2)%kill
                    enddo
                endif
            else
                ! carry over FSCs
                do state=1,params%nstates
                    fsc_file  = refine3D_fsc_fname(state)
                    if( params%oritype == 'ptcl3D' )then
                        call del_file(fsc_file//'.sphere')
                        if( .not. spherical_fsc_valid(prev_refine_path//fsc_file,state,params%box_crop, &
                            &params%smpd_crop,params%mskdiam,params%msk_crop,fsc_mask=recorded) ) cycle
                        ! a measurement on another mask convention is not continued
                        if( .not. fsc_conventions_match(recorded, iteration_fsc_convention(params%l_envfsc, &
                            &params%automsk), .false.) ) cycle
                        call simple_copy_file(prev_refine_path//fsc_file//'.sphere',fsc_file//'.sphere')
                    endif
                    call simple_copy_file(prev_refine_path//fsc_file, fsc_file)
                end do
                ! carry over the trailing accumulator chains when present, so a
                ! continued run keeps its trailed statistics instead of
                ! re-seeding from the previous halfmaps
                if( params%l_trail_rec ) call carry_over_trail_rec_chains(params, prev_refine_path)
            endif
            if( sigma_update_enabled(params) )then
                call ensure_canonical_sigma2(params, build, cline, params%startit)
            endif
        else
            ! STATE LABEL INIT at a fresh multi-state start (the first iteration; none in a pass that searches no state),
            ! as the shared-memory strategy: a later stage or pass, whose states may have emptied, continues from its labels
            if( self%l_multistates .and. params%startit == 1 .and. labels_may_change(params) )then
                call seed_multistate_startup_labels(build, params, cline)
                call assert_multistate_populations(build, params)
                call build%spproj%write_segment_inside(params%oritype)
            endif
            ! Base objfun=cc never reads sigmas. Wrapper-owned external-reference
            ! transitions bootstrap before entering this strategy.
            if( sigma_update_enabled(params) )then
                call ensure_canonical_sigma2(params, build, cline, params%startit)
            endif
            ! check if we have input volume(s) and/or 3D orientations
            vol_defined = .true.
            do state = 1,params%nstates
                if( .not. cline%defined('vol'//int2str(state)) ) vol_defined = .false.
            enddo
            ! a Cartesian pass continues from existing poses (C11)
            if( params%l_cart_refine ) call check_cont_seeds(build%spproj_field)
            if( build%spproj%is_virgin_field(params%oritype) )then
                if( trim(params%refine) == 'shift' ) THROW_HARD('refine=shift requires stored orientations')
                call build%spproj_field%rnd_oris
                call build%spproj%write_segment_inside(params%oritype)
            endif
            if( .not. build%spproj_field%isthere('proj') )then
                call build%spproj_field%set_projs(build%eulspace)
                call build%spproj%write_segment_inside(params%oritype)
            endif
            if( .not. vol_defined )then
                ! reconstructions needed
                cline_tmp = self%cline_rec3D
                call cline_tmp%delete('trail_rec')
                if( params%l_trail_rec .and. params%cc_objfun == OBJFUN_CC ) call cline_tmp%set('trail_seed', 'yes')
                call cline_tmp%delete('objfun')
                call cline_tmp%set('objfun', 'cc')
                call xrec3D%execute( cline_tmp )
                do state = 1,params%nstates
                    ! rename volumes and update cline/params
                    call simple_rename(refine3D_state_vol_fname(state), refine3D_startvol_fname(state))
                    call rename_support_provenance(refine3D_state_vol_fname(state), refine3D_startvol_fname(state))
                    params%vols(state) = refine3D_startvol_fname(state)
                    vol = 'vol'//int2str(state)
                    call cline%set(vol%to_char(), params%vols(state))
                    ! keep unfiltered copies
                    call simple_copy_file(refine3D_state_halfvol_fname(state, 'even'), &
                        &refine3D_startvol_half_fname(state, 'even', unfil=.true.))
                    call simple_rename(refine3D_state_halfvol_fname(state, 'even'), &
                        &refine3D_startvol_half_fname(state, 'even'))
                    call simple_copy_file(refine3D_state_halfvol_fname(state, 'odd'), &
                        &refine3D_startvol_half_fname(state, 'odd', unfil=.true.))
                    call simple_rename(refine3D_state_halfvol_fname(state, 'odd'), &
                        &refine3D_startvol_half_fname(state, 'odd'))
                enddo
                call remove_ref_section_files
                vol_defined = .true.
            endif
            call invalidate_fresh_start_refs_from_volumes(params, cline, params%startit)
            ! euclid first-sigmas
            if( sigma_update_enabled(params) )then
                call self%cline_commit_sigma2%set('nthr', self%nthr_master)
            endif
        endif
        ! the dynamic centring's state (shift_sigma > 0): a workflow's first run marks every particle as not yet
        ! centred (the sentinel), which the workers read from the project; a search about the stored poses, or
        ! keep_centring=yes, keeps the widths the workflow before left
        if( params%startit == 1 )then
            call start_shift_state(build%spproj_field, keeps_shift_state(params))
            call build%spproj%write_segment_inside(params%oritype)
        endif
        call ensure_spherical_startup(params,cline,build%spproj,params%box_crop,params%smpd_crop)
        ! prepare job description
        call cline%gen_job_descr(self%job_descr)
        call self%job_descr%set('prg', 'refine3D')
        ! Keep consistent iteration counters
        if( .not.cline%defined('extr_iter') ) params%extr_iter = params%startit
        call start_trail_store(self, params)
        ! resident lanes, when selected, after the startup's nested steps, which keep their scripts
        call self%qenv%start_resident_pool(min(params%ncunits, params%nparts), params%nthr)
        call prev_refine_path%kill
        call fname_vol%kill
        call vol%kill
        call fsc_file%kill
    end subroutine distr_initialize

    !> a planned layout (nparts=0): the plan on this node under the caps sets the run's parts, units (one per lane),
    !! the lanes' threads and route on params and on the command line the parts and children inherit (a part on a
    !! CPU lane of a layout with GPU lanes takes its route from its allocation record); the master takes every core
    !! of the allowance: it computes only while no lane does
    subroutine apply_plan( self, params, cline )
        use simple_refine3D_demand,  only: plan_refine3D
        use simple_resource_records, only: write_resources_plan
        class(refine3D_distr_strategy), intent(inout) :: self
        type(parameters),               intent(inout) :: params
        class(cmdline),                 intent(inout) :: cline
        character(len=:), allocatable :: why
        allocate(self%plan)
        call plan_refine3D(params, self%plan)
        if( .not. self%plan%fits() )then
            why = self%plan%why_not()
            THROW_HARD(why)
        endif
        params%nparts  = self%plan%parts()
        params%ncunits = self%plan%lanes()
        params%numlen  = len(int2str(params%nparts))
        params%nthr    = self%plan%lane_threads()
        params%mlx     = merge('auto', 'no  ', self%plan%on_gpu())
        call cline%set('nparts',  params%nparts)
        call cline%set('ncunits', params%ncunits)
        call cline%set('nthr',    params%nthr)
        call cline%set('mlx',     trim(params%mlx))
        self%nthr_master = self%plan%master_threads()
        !$ call omp_set_num_threads(self%nthr_master)
        nthr_glob = self%nthr_master
        allocate(self%lanes)
        call self%plan%fill_lanes(self%lanes, params%startit)
        write(logfhandle,'(A)') '>>> '//self%plan%describe(params%startit)
        call write_resources_plan(params%startit, self%plan%describe(params%startit), self%plan%master_threads())
    end subroutine apply_plan

    !> the lanes of iteration iter: as many as its demands fit in the node's headroom now, never more than at the
    !! start; none stops the run with the estimates, the headroom and the largest term
    subroutine admit_lanes( self, params, iter )
        use simple_refine3D_demand,  only: admit_refine3D
        use simple_resource_records, only: write_resources_plan
        class(refine3D_distr_strategy), intent(inout) :: self
        type(parameters),               intent(in)    :: params
        integer,                        intent(in)    :: iter
        character(len=:), allocatable :: why
        if( admit_refine3D(params, self%plan, why) < 1 )then
            THROW_HARD(why)
        endif
        call self%plan%fill_lanes(self%lanes, iter)
        write(logfhandle,'(A)') '>>> '//self%plan%describe(iter)
        call write_resources_plan(iter, self%plan%describe(iter), self%plan%master_threads())
    end subroutine admit_lanes

    !> The canonical sigma2 state at refinement entry, through the one rebuild entry; a rebuild
    !! registers the state in the project file, so projinfo is re-read
    subroutine ensure_canonical_sigma2(params, build, cline, iter)
        use simple_sigma2_bootstrap, only: ensure_sigma2_for_iteration
        type(parameters), intent(in)    :: params
        type(builder),    intent(inout) :: build
        type(cmdline),    intent(in)    :: cline
        integer,          intent(in)    :: iter
        logical :: l_rebuilt
        if( trim(params%oritype) /= 'ptcl3D' ) &
            &THROW_HARD('canonical sigma2 currently requires oritype=ptcl3D')
        call ensure_sigma2_for_iteration(cline, params%projfile, params%oritype, iter, params%box, params%smpd, &
            &'SIGMA2 INIT', l_rebuilt)
        if( l_rebuilt )then
            call build%spproj%read_segment('projinfo', params%projfile)
        else
            write(logfhandle,'(A)') '>>> SIGMA2 INIT: reusing committed canonical state'
        endif
        call prepare_canonical_sigma_anchor(params, build)
    end subroutine ensure_canonical_sigma2

    subroutine distr_execute_iteration(self, params, build, cline, converged)
        use simple_memory_monitor,          only: mem_report, mem_monitor_is_enabled, memory_sample
        use simple_resource_records,        only: measured_kind
        use simple_syslib,                  only: get_current_footprint_bytes
        use simple_eul_prob_tab_utils,      only: merge_prob_readouts, prob_insert_cone, insert_cone_from_fsc, prob_readout
        !$ use omp_lib,                     only: omp_get_max_threads, omp_set_num_threads
        use simple_matcher_smpl_and_lplims, only: sample_ptcls4iter3D, master_draws_sample3D, sample_ptcls4prob3D
        class(refine3D_distr_strategy), intent(inout) :: self
        type(parameters),               intent(inout) :: params
        type(builder),                  intent(inout) :: build
        type(cmdline),                  intent(inout) :: cline
        logical,                        intent(out)   :: converged
        integer, allocatable :: state_pops(:), pinds_smpl(:)
        logical, allocatable :: l_no_new_map(:)
        type(string)            :: str
        integer(timer_int_kind) :: t_recphase
        type(string)            :: vol, vol_iter, fsc_file
        type(string)            :: fname_vol
        type(chash)             :: job_descr_pass
        type(prob_insert_cone)  :: insert_cone
        type(prob_readout)      :: readout
        real                    :: lp_cone
        integer                 :: state, iter, nptcls_smpl, nthr_here, nthr_glob_here, nthr_commit
        logical                 :: l_followup, l_force_full_first
        type(memory_sample)     :: smp
        integer(int64)          :: iter_peak, iter_held
        if( L_BENCH_GLOB )then
            call reset_refine3D_bench(self%bench)
            self%bench%t_init = tic()
            self%bench%t_tot  = self%bench%t_init
        endif
        601 format(A,1X,F12.3)
        iter     = params%which_iter
        l_force_full_first = self%startup%begin_iteration(params, cline)
        if( l_force_full_first ) call self%job_descr%set('update_frac', real2str(params%update_frac))
        call self%conv%print_iteration(iter)
        ! annealing
        if( params%l_noise_reg )then
            params%eps = inv_cos_decay(iter, params%maxits_glob, params%eps_bounds)
            write(logfhandle,601) '>>> SNR, WHITE NOISE REGULARIZATION           ', params%eps
        endif
        if( params%l_lam_anneal )then
            params%lambda = cos_decay(iter, params%maxits_glob, params%lam_bounds)
            write(logfhandle,601) '>>> LAMBDA, MAP CONNECTIVITY ANNEALING        ', params%lambda
        endif
        if( L_BENCH_GLOB ) self%bench%t_model = tic()
        if( mem_monitor_is_enabled() ) call mem_report('iter.'//int2str(iter)//'.reprojection.begin', boundary=.true.)
        iter_peak = -1_int64
        iter_held = get_current_footprint_bytes()
        call materialize_reprojection_model_master(self, params, cline, build)
        if( L_BENCH_GLOB ) self%bench%rt_model = toc(self%bench%t_model)
        call mem_report('reprojection.end.sample.begin', boundary=.true., sample=smp)
        iter_peak = max(iter_peak, smp%interval)
        ! the iteration's sample
        if( L_BENCH_GLOB )then
            self%bench%rt_init = toc(self%bench%t_init)
            self%bench%t_prob  = tic()
        endif
        if( params%l_prob_align_mode )then
            ! the probabilistic modes: the master draws the iteration's sample (keyed) in its particle field and
            ! prints the disk set; the parts reproduce their share and run the pipeline (one scheduling phase)
            call sample_ptcls4prob3D(params, build, nptcls_smpl, pinds_smpl)
            call build%spproj%write_segment_inside(params%oritype)
            if( allocated(pinds_smpl) ) deallocate(pinds_smpl)
            if( params%topk > 1 .and. .not. params%l_cont_view )then
                ! the weighted insertion's cone of the iteration, reported here: the parts open the same cone from
                ! the same FSC files, bounded by the command line's limit, into logs the next schedule wipes; the
                ! continuous view solve inserts one pose and opens none
                lp_cone = 0.
                if( cline%defined('lp') ) lp_cone = cline%get_rarg('lp')
                insert_cone = insert_cone_from_fsc(params, lp_cone)
                call insert_cone%kill
            endif
        else if( master_draws_sample3D(params) )then
            ! one fractional-update sample over the whole project; the workers reproduce it
            call sample_ptcls4iter3D(params, build, [1,params%nptcls], nptcls_smpl, pinds_smpl)
            call build%spproj%write_segment_inside(params%oritype)
            if( allocated(pinds_smpl) ) deallocate(pinds_smpl)
        else
            ! the particle field the workers read, as the model left it
            call build%spproj%write_segment_inside(params%oritype)
        endif
        call mem_report('sample.end', boundary=.true., sample=smp)
        iter_peak = max(iter_peak, smp%interval)
        if( L_BENCH_GLOB )then
            self%bench%rt_prob = toc(self%bench%t_prob)
            self%bench%t_sched = tic()
        endif
        ! update job description
        call self%job_descr%set( 'which_iter', int2str(iter))
        call cline%set(          'which_iter', iter)
        call self%job_descr%set( 'extr_iter',  int2str(params%extr_iter))
        call cline%set(          'extr_iter',  params%extr_iter)
        call self%job_descr%set( 'startit',    int2str(params%startit))
        call cline%set(          'startit',    params%startit)
        if( params%l_prob_align_mode ) call self%job_descr%set('prob_beta', real2str(params%prob_beta))
        if( params%sigma2_anneal == 'yes' ) &
            &call self%job_descr%set('sigma2_weight', real2str(params%sigma2_weight))
        if( params%l_nonuniform_lpset .and. params%l_lpset ) call self%job_descr%set('lp', real2str(params%lp))
        if( trim(params%volrec).eq.'yes' )then
            call remove_rec_raw_files(params%nstates, params%nparts, params%numlen)
        endif
        ! a planned layout admits the lanes this iteration's demands fit in the headroom now
        if( allocated(self%plan) ) call admit_lanes(self, params, iter)
        if( sigma_update_enabled(params) )then
            if( L_BENCH_GLOB ) self%bench%t_sigma_prep = tic()
            call mem_report('sigma.prepare.begin', boundary=.true., sample=smp)
            iter_peak = max(iter_peak, smp%interval)
            call prepare_canonical_sigma_update(params, build)
            call mem_report('sigma.prepare.end', boundary=.true., sample=smp)
            iter_peak = max(iter_peak, smp%interval)
            if( L_BENCH_GLOB ) self%bench%rt_sigma_prep = toc(self%bench%t_sigma_prep)
        endif
        ! schedule distributed jobs; with the continuous pass (pose_cont=yes) one reconstruction per
        ! iteration comes from the refined poses, so the discrete pass writes no partial
        ! reconstructions
        l_followup     = continuous_pass_follows(params)
        job_descr_pass = self%job_descr
        if( l_followup ) call job_descr_pass%set('volrec', 'no')
        call mem_report('wait.begin', boundary=.true., sample=smp)
        iter_peak = max(iter_peak, smp%interval)
        call self%qenv%gen_scripts_and_schedule_jobs( job_descr_pass, algnfbody=string(ALGN_FBODY), array=L_USE_SLURM_ARR, extra_params=params)
        call mem_report('wait.end.merge.begin', boundary=.true., sample=smp)
        iter_peak = max(iter_peak, smp%interval)
        ! the parts' readouts of the probabilistic assignment, merged in part order and reported as the owner's
        if( params%l_prob_align_mode )then
            call merge_prob_readouts(params%nparts, params%numlen, params%prob_beta, merged=readout)
            call store_state_readout(self%conv, readout)
        endif
        ! merge alignment docs (a residual-only sigma pass, refine=sigma,
        ! searches nothing and writes none)
        if( trim(params%refine) /= 'sigma' ) call build%spproj%merge_algndocs(params%nptcls, params%nparts, &
            &params%oritype, ALGN_FBODY, write=l_followup)
        ! the spectra this iteration scored against, before its residual commit
        call report_sigma2_anchor(params, build, params%kfromto)
        if( l_followup )then
            ! the continuous followup pass (C8, C19): refine=cont over the discrete pass's particle sample (the
            ! workers reproduce it from the merged project), from the poses it committed, against
            ! the Cartesian references this iteration materialized; it writes the partial
            ! reconstructions and, under euclid, rewrites the discrete pass's sigma2 ranges of the
            ! open transaction from them (no new transaction)
            job_descr_pass = self%job_descr
            call job_descr_pass%set('refine',    'cont')
            call job_descr_pass%set('pose_cont', 'yes')
            call job_descr_pass%set('shift_sigma', '0')
            call mem_report('followup.wait.begin', boundary=.true., sample=smp)
            iter_peak = max(iter_peak, smp%interval)
            call self%qenv%gen_scripts_and_schedule_jobs( job_descr_pass, algnfbody=string(ALGN_FBODY), &
                &array=L_USE_SLURM_ARR, extra_params=params)
            call mem_report('followup.wait.end.merge.begin', boundary=.true., sample=smp)
            iter_peak = max(iter_peak, smp%interval)
            call build%spproj%merge_algndocs(params%nptcls, params%nparts, params%oritype, ALGN_FBODY, write=.false.)
        endif
        call write_iteration_states(params, build)
        call job_descr_pass%kill
        ! A residual-only sigma pass does not own orientation artifacts.
        if( trim(params%refine) /= 'sigma' )then
            do state = 1, params%nstates
                call build%spproj_field%write_projdir_heatmap(state, params%nspace, refine3D_oris_heatmap_fname(state))
            enddo
        endif
        call mem_report('merge.end', boundary=.true., sample=smp)
        iter_peak = max(iter_peak, smp%interval)
        ! assemble volumes, postprocess, automask
        if( L_BENCH_GLOB )then
            self%bench%rt_sched   = toc(self%bench%t_sched)
            self%bench%t_assemble = tic()
        endif
        if( trim(params%volrec).eq.'yes' )then
            select case(trim(params%refine))
                case('eval')
                    ! nothing
                case DEFAULT
                    ! one wall-clock line per iteration for the master-side reconstruction phase
                    t_recphase = tic()
                    call mem_report('assembly.begin', boundary=.true., sample=smp)
                    iter_peak = max(iter_peak, smp%interval)
                    call assemble_refine3D_rec(cline, params, build, write=.false., trail_store=self%trail_store)
                    call mem_report('assembly.end', boundary=.true., sample=smp)
                    iter_peak = max(iter_peak, smp%interval)
                    call report_rec_master_phase(params, t_recphase, rec3D_master_nthr(params, self%nthr_master))
                    if( trim(params%volrec).eq.'yes' )then
                        ! rename & add volumes to project & update job_descr
                        call get_state_pops(params, build, state_pops)
                        allocate(l_no_new_map(params%nstates), source=.false.)
                        do state = 1,params%nstates
                            if( state_pops(state) == 0 )then
                                vol_iter = refine3D_state_vol_fname(state)
                                if( .not. file_exists(vol_iter) ) &
                                    &THROW_HARD('carried-forward state volume is missing for state '//int2str(state))
                            else
                                vol_iter  = refine3D_state_vol_fname(state)
                                fsc_file  = refine3D_fsc_fname(state)
                                if( .not. file_exists(vol_iter) .or. .not. file_exists(fsc_file) )then
                                    ! The project holds particles in this state (those not sampled this
                                    ! iteration keep their labels) but the assembly reconstructed none of
                                    ! them, and no earlier map exists to carry forward (iteration 1 of a
                                    ! run started from input volumes). The input volume stays the
                                    ! reference: vol<state> in the command line and the job description
                                    ! is left as it is, and no FSC, plot or postprocessing is made.
                                    l_no_new_map(state) = .true.
                                    write(logfhandle,'(A,I0,A)') '>>> STATE ', state, &
                                        &' HAS NO RECONSTRUCTION AND NO EARLIER MAP; KEEPING ITS INPUT VOLUME AS REFERENCE'
                                    cycle
                                endif
                                call build%spproj%add_fsc2os_out(fsc_file, state, params%box_crop)
                                call plot_refine3D_state_fsc(params, state, iter)
                                if( trim(params%oritype).eq.'cls3D' )then
                                    call build%spproj%add_vol2os_out(vol_iter, params%smpd_crop, state, 'vol_cavg')
                                else
                                    call build%spproj%add_vol2os_out(vol_iter, params%smpd_crop, state, 'vol')
                                endif
                            endif
                            call adopt_refine3D_reference(params, cline, state, vol_iter)
                            vol = 'vol'//int2str(state)
                            call self%job_descr%delete('vol_even')
                            call self%job_descr%delete('vol_odd')
                            call self%job_descr%set(vol, vol_iter)
                        enddo
                        call build%spproj%write_segment_inside('out')
                    endif
            end select
        endif
        ! convergence
        ! For strict same-iteration metrics, evaluate convergence after assembly
        ! and refresh the FSC-derived resolution fields in the active table.
        converged = .false.
        select case(trim(params%refine))
            case('eval')
                ! nothing
            case('sigma')
                ! no convergence report for a residual-only pass: it merges
                ! no alignment documents, so the master's field would be
                ! reported against itself (stale sampled flags, zero pose update)
            case DEFAULT
                if( trim(params%volrec).eq.'yes' ) call refresh_resolution_fields_from_fsc(params, build)
                converged = self%conv%check_conv3D(params, cline, build%spproj_field, params%msk)
                if( L_BENCH_GLOB ) self%bench%frac_srch = self%conv%get('frac_srch')
                converged = converged .and. (iter >= params%startit + 2)
        end select
        ! after the report: under nonuniform_lpset the refresh replaces params%lp, the band this iteration matched
        if( trim(params%volrec).eq.'yes' )then
            call refresh_matching_lp_from_project(params, build, cline, l_memory=.true.)
            if( params%l_nonuniform_lpset .and. params%l_lpset ) call self%job_descr%set('lp', real2str(params%lp))
        endif
        ! Force termination at requested number of iterations (maxits is run-length)
        if( (iter - params%startit + 1) >= params%maxits ) converged = .true.
        if( L_BENCH_GLOB ) self%bench%rt_assemble = toc(self%bench%t_assemble)
        ! combine even/odd final iteration
        if ( self%l_combine_eo .and. converged )then
            converged            = .false.
            self%l_combine_eo    = .false.
            params%maxits = (iter - params%startit + 1) + 1
            call cline%set("maxits", params%maxits)
            call self%job_descr%set("maxits", int2str(params%maxits))
            params%combine_eo    = 'yes'
            params%l_update_frac = .false.
            params%update_frac   = 1.0
            params%lplim_crit    = min(0.143,params%lplim_crit)
            call cline%set('combine_eo',  'yes')
            call cline%set('lplim_crit',  params%lplim_crit)
            call cline%set('update_frac', 1.0)
            call self%job_descr%set('combine_eo',  'yes')
            call self%job_descr%set('lplim_crit',  real2str(params%lplim_crit))
            call self%job_descr%set('update_frac', real2str(1.0))
            write(logfhandle,'(A)')'>>>'
            write(logfhandle,'(A)')'>>> PERFORMING FINAL ITERATION WITH COMBINED EVEN/ODD VOLUMES'
        endif
        if( sigma_update_enabled(params) )then
            if( canonical_sigma_commit_deferred(params, converged) )then
                write(logfhandle,'(A)') '>>> SIGMA2 UPDATE: deferring final canonical commit to the stage owner'
            else
                call self%cline_commit_sigma2%set('which_iter', params%which_iter)
                if( L_BENCH_GLOB ) self%bench%t_sigma = tic()
                ! on the master's parameters and builder: the commit reads the particles' states and halves and the
                ! sigma2 path, which volume assembly leaves as they are; it runs on the thread count its command line
                ! gives and the master's own is restored after
                nthr_here      = params%nthr
                !$ nthr_here   = omp_get_max_threads()
                nthr_glob_here = nthr_glob
                nthr_commit    = nthr_here
                if( self%cline_commit_sigma2%defined('nthr') ) nthr_commit = self%cline_commit_sigma2%get_iarg('nthr')
                call mem_report('sigma.commit.begin', boundary=.true., sample=smp)
                iter_peak = max(iter_peak, smp%interval)
                call commit_sigma2_exec(params, build, params%which_iter, nthr_commit)
                call mem_report('sigma.commit.end', boundary=.true., sample=smp)
                iter_peak = max(iter_peak, smp%interval)
                !$ call omp_set_num_threads(nthr_here)
                nthr_glob = nthr_glob_here
                if( L_BENCH_GLOB ) self%bench%rt_sigma = toc(self%bench%t_sigma)
            endif
            if( L_BENCH_GLOB ) call read_sigma2_bench_counts(build, self%bench%sigma2_nptcls, self%bench%sigma2_nshells,&
                &self%bench%sigma2_nbytes, self%bench%sigma2_nrows_updated)
        endif
        ! iteration-dependent updates
        if( params%l_doshift .and. .not.self%job_descr%isthere('trs') )then
            str = real2str(params%trs)
            call self%job_descr%set( 'trs', str )
            call cline%set( 'trs', params%trs )
        endif
        call str%kill
        call vol%kill
        call vol_iter%kill
        call fsc_file%kill
        call fname_vol%kill
        if( allocated(state_pops) ) deallocate(state_pops)
        if( allocated(l_no_new_map) ) deallocate(l_no_new_map)
        ! the iteration's particle field, once (its out segment went to the file before postprocessing)
        call build%spproj%write_segment_inside(params%oritype)
        if( l_force_full_first )then
            call self%startup%finish_iteration(params, cline)
            call self%job_descr%set('update_frac', real2str(params%update_frac))
        endif
        call mem_report('iteration.end', boundary=.true., sample=smp)
        iter_peak = max(iter_peak, smp%interval)
        call write_master_resources(params, self%nthr_master, iter_held, iter_peak, measured_kind(smp, .false.))
        if( L_BENCH_GLOB ) self%bench%rt_tot = toc(self%bench%t_tot)
    end subroutine distr_execute_iteration

    !> the master's RESOURCES record of an iteration: its demand beside the largest interval peak of its phases
    subroutine write_master_resources( params, nthr_master, held, peak, kind )
        use simple_refine3D_demand,  only: refine3D_master_demand
        use simple_resource_records, only: write_resources_record
        use simple_resource_demand,  only: demand
        use simple_defs_resources,   only: RES_SAFETY_MASTER
        use simple_compute_route,    only: gpu_route_built
        type(parameters), intent(in) :: params
        integer,          intent(in) :: nthr_master
        integer(int64),   intent(in) :: held, peak
        character(len=*), intent(in) :: kind
        type(demand) :: d
        logical      :: l_gpu
        l_gpu = trim(params%mlx) /= 'no' .and. gpu_route_built()
        call refine3D_master_demand(params, params%nptcls, l_gpu, params%l_trail_rec, max(0_int64, held), d)
        call write_resources_record(d, params%which_iter, params%nptcls, rec3D_master_nthr(params, nthr_master), &
            &trim(params%refine)//'/'//int2str(params%box_crop), peak, kind, RES_SAFETY_MASTER, -1_int64, -1_int64)
        call d%kill
    end subroutine write_master_resources

    pure logical function sigma_update_enabled(params) result(enabled)
        type(parameters), intent(in) :: params
        enabled = params%cc_objfun == OBJFUN_EUCLID .or. trim(params%cc_emit_sigma) == 'yes'
    end function sigma_update_enabled

    pure logical function canonical_sigma_commit_deferred(params, converged) result(deferred)
        type(parameters), intent(in) :: params
        logical,          intent(in) :: converged
        logical :: final_iteration
        final_iteration = converged .or. (params%which_iter - params%startit + 1 >= params%maxits)
        deferred = trim(params%sigma_commit_deferred) == 'yes' .and. final_iteration
    end function canonical_sigma_commit_deferred

    subroutine distr_finalize_iteration(self, params, build)
        class(refine3D_distr_strategy), intent(inout) :: self
        type(parameters),               intent(in)    :: params
        type(builder),                  intent(inout) :: build
        call write_strategy_bench_report(params, self%bench, 'distributed')
    end subroutine distr_finalize_iteration

    subroutine distr_finalize_run(self, params, build, cline)
        class(refine3D_distr_strategy), intent(inout) :: self
        type(parameters),               intent(in)    :: params
        type(builder),                  intent(inout) :: build
        type(cmdline),                  intent(inout) :: cline
        call write_trail_store(self)
        if( trim(params%refine) == 'sigma' )then
            ! a residual-only sigma2 pass (refine=sigma) leaves the orientation
            ! field as it found it: the field on disk replaces the master's
            ! copy before the whole project is written
            call build%spproj%read_segment(params%oritype, params%projfile)
        else if( trim(params%oritype).eq.'cls3D' )then
            call build%spproj%map2ptcls
        endif
        ! safest to write the whole thing here as multiple fields updated
        call build%spproj%write
        ! report last iteration on exit
        call cline%delete( 'startit' )
        call cline%set('endit', real(params%which_iter))
    end subroutine distr_finalize_run

    subroutine distr_cleanup(self, params)
        use simple_qsys_funs, only: qsys_cleanup
        class(refine3D_distr_strategy), intent(inout) :: self
        type(parameters),               intent(in)    :: params
        type(qsys_lanes), pointer :: lanes_none
        call qsys_cleanup(params)
        ! stops and reaps the resident lanes
        call self%qenv%kill
        call self%job_descr%kill
        self%l_master_tbox = .false.
        call self%startup%kill
        call kill_trail_store(self)
        if( associated(self%lanes) )then
            nullify(lanes_none)
            call self%qenv%qscripts%set_lanes(lanes_none)
            call self%lanes%kill
            deallocate(self%lanes)
        endif
        if( allocated(self%plan) )then
            call self%plan%kill
            deallocate(self%plan)
        endif
    end subroutine distr_cleanup

    !> one line per iteration with the master reconstruction wall time, its
    !! thread budget, the thread-seconds product and the master's peak RSS, so
    !! wall time, compute cost and memory read as separate quantities on both
    !! backends
    !> a search about the stored poses (prob_neigh_mode=geom), or keep_centring=yes, trusts their shifts: a run's first
    !! iteration keeps the centring widths the workflow before left
    pure logical function keeps_shift_state( params )
        class(parameters), intent(in) :: params
        keeps_shift_state = trim(params%keep_centring) == 'yes' .or. &
            &(trim(params%refine) == 'prob_neigh' .and. trim(params%prob_neigh_mode) == 'geom')
    end function keeps_shift_state

    subroutine report_rec_master_phase( params, t_start, nthr )
        class(parameters),       intent(in) :: params
        integer(timer_int_kind), intent(in) :: t_start
        integer,                 intent(in) :: nthr
        real              :: secs
        integer(int64)    :: peak_rss
        real(real64)      :: peak_gib
        character(len=32) :: elapsed, rss
        secs     = real(toc(t_start))
        peak_rss = get_peak_rss_bytes()
        peak_gib = -1.0_real64
        if( peak_rss >= 0_int64 ) peak_gib = real(peak_rss,real64) / real(GIB,real64)
        write(elapsed,'(F32.1)') secs
        write(rss,'(F32.2)') peak_gib
        write(logfhandle,'(A)') log_item('MASTER PHASE', trim(adjustl(elapsed))//' s on '//int2str(nthr)//&
            &trim(merge(' thread ', ' threads', nthr == 1))//', peak RSS '//trim(adjustl(rss))//' GiB')
    end subroutine report_rec_master_phase

    subroutine inmem_prep_anneal_tail(self, params, it)
        class(refine3D_inmem_strategy), intent(inout) :: self
        type(parameters),               intent(in)    :: params
        integer,                        intent(out)   :: it
        call self%conv%start_budget_tail(params)
        it = self%conv%anneal_tail_start()
    end subroutine inmem_prep_anneal_tail

    subroutine distr_prep_anneal_tail(self, params, it)
        class(refine3D_distr_strategy), intent(inout) :: self
        type(parameters),               intent(in)    :: params
        integer,                        intent(out)   :: it
        call self%conv%start_budget_tail(params)
        it = self%conv%anneal_tail_start()
    end subroutine distr_prep_anneal_tail

end module simple_refine3D_strategy
