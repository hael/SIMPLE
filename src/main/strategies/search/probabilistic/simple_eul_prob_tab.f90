!@descr: the core probability table routines used for probabilistic 3D search
module simple_eul_prob_tab
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use, intrinsic :: iso_fortran_env, only: int64
use omp_lib,                       only: omp_get_max_threads
use simple_pftc_srch_api
use simple_builder,            only: builder
use simple_eul_prob_tab_utils, only: record_seed_shift, &
    &prob_candidate, prob_dense_entry, prob_refined_entry, prob_fill_profile, &
    &prob_posterior_stat, posterior_row_stats, draw_posterior_row, &
    &prob_neff_readout, PROB_NEFF_ROWS, PROB_NEFF_NMIN, top_posterior_extras, temperature_or_argmin, &
    &prob_insert_table, prob_insert_cone, insert_pose_loss, &
    &prob_rnd_scope, calc_num2sample, shift_prior_sigma2, prob_readout, prob_readout_fname, write_prob_readout, &
    &report_prob_readout, PROB_READOUT_3D_DENSE, prob_state_readout, prob_row_record
use simple_rnd,                only: rnd_key, rnd_keyed, rnd_draw_key, RND_FAM_ASSIGN
use simple_type_defs,          only: OBJFUN_EUCLID
use simple_defs,               only: PROB_INSERT_WMIN
use simple_defs_pftc,          only: PFTC_DIST_VALID_BELOW
use simple_pftc_shsrch_grad,   only: pftc_shsrch_grad
use simple_polarft_calc,       only: polarft_calc, shift_ptcl2ref
implicit none

public :: eul_prob_tab, eul_prob_fill_base, seeded_window_refine
private
#include "simple_local_flags.inc"

!> the table's port for its fill: the fill of a range of the table's particles by one route; the extensions hold
!! the fill's data (simple_eul_prob_fill) and their route's
type, abstract :: eul_prob_fill_base
  contains
    procedure(run_fill),        deferred :: run
    procedure(route_name_fill), deferred :: route_name
    procedure(kill_fill),       deferred :: kill
end type eul_prob_fill_base

type :: eul_prob_tab
    class(builder),            pointer     :: b_ptr => null()
    class(parameters),         pointer     :: p_ptr => null()
    type(ptcl_ref),            allocatable :: assgn_map(:)     !< assignment map                  (nptcls)
    real,                      allocatable :: seed_shifts(:,:) !< per-particle seeded shift       (2,nptcls)
    real,                      allocatable :: temps(:)         !< per-particle posterior temperature pi wsqsum / (2 pftsz) (nptcls; the fill writes it, the selection draws at it)
    logical,                   allocatable :: seed_has_sh(:)   !< per-particle seeded shift flag  (nptcls)
    integer                                :: seed_nrots = 0   !< rotation grid of the table (checked when the parts are read)
    integer,                   allocatable :: pinds(:)         !< particle indices for processing
    integer,                   allocatable :: ssinds(:)        !< non-empty state indices
    integer,                   allocatable :: state_to_active_rank(:)        !< requested state -> compact active-state rank
    logical,                   allocatable :: state_exists(:)
    integer                                :: post_unit            = -1      !< the pose-posterior diagnostic file (prob_post_diag=yes)
    logical                                :: post_is_open         = .false.
    logical                                :: post_slots_identical = .false. !< the two reference slots hold the same sections (header)
    logical                                :: post_has_halves      = .false. !< the real halves are loaded beside the references (header)
    integer                                :: post_ref_offset      = 0       !< the diagnostic model's first reference minus one: the full production model's size nspace*nstates (not nrefs, which counts the active states only)
    integer                                :: nptcls                         !< size of pinds array
    integer                                :: nstates                        !< states number
    integer                                :: nrefs                          !< reference number
    type(prob_fill_profile)                :: fill_profile                   !< accumulated cost record of fill_tab_range (bench file)
    type(prob_insert_table)                :: insert_tab                     !< the weighted insertion's extra poses of the assignment (topk > 1)
    type(prob_insert_cone)                 :: insert_cone                    !< the weighted insertion's cone about the committed pose (set_insert_cone; unset: no extras)
    type(rnd_key)                          :: rnd_scope                      !< the keyed draws' scope of the iteration (prob_rnd_scope), taken at every fill and assignment
    integer                                :: projs_ns_model     = 0         !< the iteration's refined-reference budget (calc_num2sample), set by the fill's caller
    real                                   :: sigma2_prior_model = 0.        !< the iteration's shift prior variance per axis (shift_prior_sigma2), set by the fill's caller
    logical                                :: l_model_set        = .false.   !< set_iteration_model called
    ! the batch's rows, kept by the fill for the batch's own selection
    type(prob_dense_entry),    allocatable :: batch_rows(:,:)                !< (nrefs, i_first:i_last) the batch's rows
    type(prob_refined_entry),  allocatable :: batch_refined(:,:)             !< (max(1,projs_ns), i_first:i_last) its refined entries
    integer,                   allocatable :: batch_nrefined(:)              !< (i_first:i_last)
    ! the assignment across the batches (open_assignment .. close_assignment): the readout and the counts
    type(prob_neff_readout)                :: neff
    type(prob_state_readout)               :: state_rd                       !< the state readout of the joint draw (more than one active state)
    type(prob_readout)                     :: rec_last                       !< the last closed assignment's readout record (get_readout)
    integer                                :: view_nptcls   = 0, view_npose = 0, view_nmerged = 0 !< the extras after the view solves (set_view_readout)
    real(dp)                               :: view_wc_sum   = 0.d0
    integer(int64)                         :: disk_ntable   = 0_int64        !< table cell refinements the disk rejected (the fills)
    integer(int64)                         :: disk_njoint   = 0_int64        !< continuous solves the disk demoted (set_disk_readout)
    logical                                :: l_assign_open = .false.
    logical                                :: l_extras      = .false.        !< the weighted insertion's extras are selected (topk > 1, a cone)
    integer                                :: kmax          = 1              !< poses per particle of the weighted insertion
    integer                                :: nmode         = 0, ntemp_missing = 0, nbad = 0, nflat = 0
    class(eul_prob_fill_base), allocatable :: fill                           !< the fill of a range (new_pipeline: the CPU route's blocks)
  contains
    ! CONSTRUCTOR
    procedure          :: new_pipeline
    procedure, private :: new_common
    procedure, private :: initialize_storage
    procedure, private :: unassign
    ! PARTITION-WISE PROCEDURES (used only by partition-wise eul_prob_tab objects)
    procedure          :: set_iteration_model
    procedure          :: set_model_from_field
    procedure          :: fill_tab_range
    procedure          :: set_fill
    procedure, private :: set_default_fill
    procedure          :: keep_batch_rows
    procedure          :: open_assignment
    procedure          :: assign_batch
    procedure          :: close_assignment
    procedure, private :: assign_rows
    procedure, private :: get_row
    procedure          :: get_posterior_row
    procedure, private :: max_refined
    procedure          :: write_posterior_diag
    procedure          :: get_fill_profile
    procedure          :: get_readout
    ! GLOBAL PROCEDURES (used only by the global eul_prob_tab object)
    procedure          :: set_insert_cone
    procedure          :: set_view_readout
    procedure          :: set_disk_readout
    procedure          :: put_disk_readout
    ! REFERENCE INDEX MAPPING
    procedure          :: ref_state
    procedure          :: ref_proj
    procedure          :: ref_full
    procedure          :: full_to_compact_ref
    procedure          :: assign_candidate
    ! DESTRUCTOR
    procedure          :: kill
end type eul_prob_tab

abstract interface
    subroutine run_fill( self, tab, i_first, i_last )
        import :: eul_prob_fill_base, eul_prob_tab
        class(eul_prob_fill_base), intent(inout) :: self
        class(eul_prob_tab),       intent(inout) :: tab
        integer,                   intent(in)    :: i_first, i_last
    end subroutine run_fill
    function route_name_fill( self ) result( name )
        import :: eul_prob_fill_base
        class(eul_prob_fill_base), intent(in) :: self
        character(len=:), allocatable :: name
    end function route_name_fill
    subroutine kill_fill( self )
        import :: eul_prob_fill_base
        class(eul_prob_fill_base), intent(inout) :: self
    end subroutine kill_fill
end interface

! bodies in the submodule simple_eul_prob_tab_fill, which may import the default fill
interface
    module subroutine fill_tab_range( self, i_first, i_last )
        class(eul_prob_tab), intent(inout) :: self
        integer,             intent(in)    :: i_first, i_last
    end subroutine fill_tab_range
    module subroutine set_default_fill( self )
        class(eul_prob_tab), intent(inout) :: self
    end subroutine set_default_fill
end interface

contains

    ! CONSTRUCTORS

    subroutine new_common( self, params, build, pinds )
        class(eul_prob_tab),       intent(inout) :: self
        class(parameters), target, intent(in)    :: params
        class(builder), target,    intent(in)    :: build
        integer,                   intent(in)    :: pinds(:)
        integer, parameter :: MIN_POP = 5 ! ignoring cavgs with less than 5 particles
        integer :: istate, si
        call self%kill
        self%p_ptr => params
        self%b_ptr  => build
        ! the posterior is defined by the Euclidean objective (the particle temperature is its noise scale)
        if( params%cc_objfun /= OBJFUN_EUCLID )&
            &THROW_HARD('the probability tables draw from the tempered posterior: refine=prob|prob_neigh needs objfun=euclid')
        self%nptcls       = size(pinds)
        self%state_exists = self%b_ptr%spproj_field%states_exist(self%p_ptr%nstates, thres=MIN_POP)
        ! weighted: a state is populated by the effective sample size of its frozen weights
        if( self%p_ptr%l_m_estimator_flex ) call weighted_states_exist
        self%nstates      = count(self%state_exists .eqv. .true.)
        self%nrefs = self%p_ptr%nspace * self%nstates
        allocate(self%ssinds(self%nstates), self%state_to_active_rank(self%p_ptr%nstates), source=0)
        si = 0
        do istate = 1, self%p_ptr%nstates
            if( .not. self%state_exists(istate) )cycle
            si                                = si + 1
            self%ssinds(si)                   = istate
            self%state_to_active_rank(istate) = si
        enddo
        allocate(self%pinds(self%nptcls), source=pinds)
        allocate(self%seed_shifts(2,self%nptcls), source=0.)
        allocate(self%seed_has_sh(self%nptcls), source=.false.)
        allocate(self%temps(self%nptcls), source=0.)

    contains

        subroutine weighted_states_exist
            use simple_state_weight_set, only: state_weight_set
            type(state_weight_set) :: wset
            call wset%new(self%b_ptr%spproj, self%b_ptr%spproj_field)
            if( wset%get_nstates() /= self%p_ptr%nstates ) THROW_HARD('state weight set and nstates disagree; eul_prob_tab')
            do istate = 1, self%p_ptr%nstates
                self%state_exists(istate) = wset%get_ess(istate) > real(MIN_POP)
            enddo
            call wset%kill
        end subroutine weighted_states_exist

    end subroutine new_common

    subroutine initialize_storage( self )
        class(eul_prob_tab), intent(inout) :: self
        integer :: i
        !$omp parallel do default(shared) private(i) proc_bind(close) schedule(static)
        do i = 1,self%nptcls
            call self%unassign(i)
        end do
        !$omp end parallel do
    end subroutine initialize_storage

    !> particle i's entry without an assignment: its particle index and the default record with the distance at
    !! huge (no state, direction, in-plane index or shift), so the search leaves the particle's pose as stored
    subroutine unassign( self, i )
        class(eul_prob_tab), intent(inout) :: self
        integer,             intent(in)    :: i
        self%assgn_map(i) = ptcl_ref(pind=self%pinds(i), dist=huge(1.))
    end subroutine unassign

    !> the table of a part (the matcher's, in shared memory and in a distributed part alike): the assignment map and,
    !! batch by batch, the rows the fill keeps for the batch's own selection (fill_tab_range, assign_batch)
    subroutine new_pipeline( self, params, build, pinds )
        class(eul_prob_tab),       intent(inout) :: self
        class(parameters), target, intent(in)    :: params
        class(builder), target,    intent(in)    :: build
        integer,                   intent(in)    :: pinds(:)
        call self%new_common(params,build,pinds)
        allocate(self%assgn_map(self%nptcls))
        call self%initialize_storage
        self%seed_nrots = build%pftc%get_nrots()
        call self%set_default_fill
    end subroutine new_pipeline

    !> replaces the table's fill; the table takes ownership
    subroutine set_fill( self, fill )
        class(eul_prob_tab),                    intent(inout) :: self
        class(eul_prob_fill_base), allocatable, intent(inout) :: fill
        if( .not. allocated(fill) ) THROW_HARD('no fill given; eul_prob_tab%set_fill')
        if( allocated(self%fill) )then
            call self%fill%kill
            deallocate(self%fill)
        endif
        call move_alloc(fill, self%fill)
    end subroutine set_fill

    !> the iteration's model from the complete incoming field: the refined-reference
    !! budget, the largest calc_num2sample over the active states, and the shift prior's width (shift_prior=yes)
    subroutine set_model_from_field( self )
        class(eul_prob_tab), intent(inout) :: self
        integer :: si, n, projs_ns
        real    :: sigma2_prior
        projs_ns = 0
        do si = 1, self%nstates
            call calc_num2sample(self%b_ptr%spproj_field, self%p_ptr%nspace, 'dist', n, self%p_ptr%prob_athres, &
                &state=self%ssinds(si))
            projs_ns = max(projs_ns, n)
        enddo
        sigma2_prior = 0.
        if( self%p_ptr%l_shift_prior ) sigma2_prior = shift_prior_sigma2(self%b_ptr%spproj_field, self%p_ptr%lp / self%p_ptr%smpd)
        call self%set_iteration_model(projs_ns, sigma2_prior)
    end subroutine set_model_from_field

    !> The iteration's model the fill reads instead of the particle field: the refined-reference budget projs_ns
    !! (the largest calc_num2sample over the active states) and the shift prior's variance per axis
    !! (shift_prior_sigma2), both computed once per iteration by the fill's caller from the complete incoming
    !! field, so that a batch's rows never depend on what earlier batches committed
    subroutine set_iteration_model( self, projs_ns, sigma2_prior )
        class(eul_prob_tab), intent(inout) :: self
        integer,             intent(in)    :: projs_ns
        real,                intent(in)    :: sigma2_prior
        self%projs_ns_model     = projs_ns
        self%sigma2_prior_model = sigma2_prior
        self%l_model_set        = .true.
    end subroutine set_iteration_model

    !> One line per particle of the batch to the part's pose-posterior file, prob_posterior_iterNNN_partNN.txt
    !! (no iteration tag when which_iter is unset), opened at the first batch and closed by kill. The
    !! columns are the fields of prob_posterior_stat, after header lines saying whether the matcher's two
    !! reference slots hold the same sections and whether the real halves are loaded beside them (the
    !! _h, _x and self-test columns are zero otherwise); nvalid 0 marks a particle without a valid distance.
    subroutine write_posterior_diag( self, i_first, i_last, post_batch )
        class(eul_prob_tab),       intent(inout) :: self
        integer,                   intent(in)    :: i_first, i_last
        type(prob_posterior_stat), intent(in)    :: post_batch(i_first:i_last)
        type(string) :: fname
        integer      :: i, io_stat
        if( .not. self%post_is_open )then
            fname = string('prob_posterior_')
            if( self%p_ptr%which_iter > 0 ) fname = fname//'iter'//int2str_pad(self%p_ptr%which_iter,3)//'_'
            fname = fname//'part'//int2str_pad(self%p_ptr%part,self%p_ptr%numlen)//'.txt'
            call fopen(self%post_unit, fname, status='replace', action='write', iostat=io_stat)
            call fileiochk('eul_prob_tab%write_posterior_diag; open '//fname%to_char(), io_stat)
            write(self%post_unit,'(A)') '# iptcl istate iproj nvalid lmin temp pmax neff k99 spread_deg '//&
                &'null_a_nats null_b_nats '//&
                &'iproj_d lmin_d pmax_d neff_d k99_d spread_d_deg dist_d_deg rank_d '//&
                &'iproj_h lmin_h pmax_h neff_h k99_h spread_h_deg dist_h_deg rank_h '//&
                &'iproj_x lmin_x pmax_x neff_x k99_x spread_x_deg dist_x_deg rank_x '//&
                &'iproj_p self_nats ctrl_nats mode_src'
            if( self%post_slots_identical )then
                write(self%post_unit,'(A)') '# slots_identical yes'
            else
                write(self%post_unit,'(A)') '# slots_identical no'
            endif
            if( self%post_has_halves )then
                write(self%post_unit,'(A)') '# halves yes'
            else
                write(self%post_unit,'(A)') '# halves no'
            endif
            self%post_is_open = .true.
            call fname%kill
        endif
        do i = i_first,i_last
            write(self%post_unit,'(I0,1X,I0,1X,I0,1X,I0,1X,ES13.6,1X,ES13.6,1X,F8.5,1X,F10.3,1X,I0,1X,F8.3,'//&
                &'1X,ES13.6,1X,ES13.6,'//&
                &'1X,I0,1X,ES13.6,1X,F8.5,1X,F10.3,1X,I0,1X,F8.3,1X,F8.3,1X,I0,'//&
                &'1X,I0,1X,ES13.6,1X,F8.5,1X,F10.3,1X,I0,1X,F8.3,1X,F8.3,1X,I0,'//&
                &'1X,I0,1X,ES13.6,1X,F8.5,1X,F10.3,1X,I0,1X,F8.3,1X,F8.3,1X,I0,'//&
                &'1X,I0,1X,ES13.6,1X,ES13.6,1X,I0)') &
                &post_batch(i)%iptcl, post_batch(i)%istate, post_batch(i)%iproj, post_batch(i)%nvalid, &
                &post_batch(i)%lmin, post_batch(i)%temp, post_batch(i)%pmax, post_batch(i)%neff, &
                &post_batch(i)%k99, post_batch(i)%spread, &
                &post_batch(i)%null_a, post_batch(i)%null_b, &
                &post_batch(i)%iproj_d, post_batch(i)%lmin_d, post_batch(i)%pmax_d, post_batch(i)%neff_d, &
                &post_batch(i)%k99_d, post_batch(i)%spread_d, post_batch(i)%dist_d, post_batch(i)%rank_d, &
                &post_batch(i)%iproj_h, post_batch(i)%lmin_h, post_batch(i)%pmax_h, post_batch(i)%neff_h, &
                &post_batch(i)%k99_h, post_batch(i)%spread_h, post_batch(i)%dist_h, post_batch(i)%rank_h, &
                &post_batch(i)%iproj_x, post_batch(i)%lmin_x, post_batch(i)%pmax_x, post_batch(i)%neff_x, &
                &post_batch(i)%k99_x, post_batch(i)%spread_x, post_batch(i)%dist_x, post_batch(i)%rank_x, &
                &post_batch(i)%iproj_p, post_batch(i)%self_nats, post_batch(i)%ctrl_nats, post_batch(i)%mode_src
        end do
    end subroutine write_posterior_diag

    !> the cost record of fill_tab_range since new, read before kill
    function get_fill_profile( self ) result( profile )
        class(eul_prob_tab), intent(in) :: self
        type(prob_fill_profile) :: profile
        profile = self%fill_profile
        if( associated(self%b_ptr) )then
            call self%b_ptr%pftc%get_shiftmap_profile(profile%map_times, profile%map_counts, profile%map_geometry)
            call self%b_ptr%pftc%get_shiftrows_profile(profile%rows_times, profile%rows_counts, profile%rows_map_pairs)
        endif
    end function get_fill_profile

    !> the readout record of the last closed assignment (the state readout travels to the statistics file in it)
    function get_readout( self ) result( rec )
        class(eul_prob_tab), intent(in) :: self
        type(prob_readout) :: rec
        rec = self%rec_last
    end function get_readout

    !> the batch's rows and refined entries, kept for assign_batch; the fill's arrays move in
    subroutine keep_batch_rows( self, rows, refined, nrefined )
        class(eul_prob_tab),                   intent(inout) :: self
        type(prob_dense_entry), allocatable,   intent(inout) :: rows(:,:)
        type(prob_refined_entry), allocatable, intent(inout) :: refined(:,:)
        integer, allocatable,                  intent(inout) :: nrefined(:)
        if( allocated(self%batch_rows) ) THROW_HARD('the previous batch is not assigned yet; eul_prob_tab%keep_batch_rows')
        call move_alloc(rows,     self%batch_rows)
        call move_alloc(refined,  self%batch_refined)
        call move_alloc(nrefined, self%batch_nrefined)
    end subroutine keep_batch_rows

    !> the row of particle i over the compact references and its refined entries (nrefined of them), from the batch
    !! the fill kept
    subroutine get_row( self, i, row, refined, nrefined )
        class(eul_prob_tab),      intent(in)    :: self
        integer,                  intent(in)    :: i
        type(prob_dense_entry),   intent(inout) :: row(:)
        type(prob_refined_entry), intent(inout) :: refined(:)
        integer,                  intent(out)   :: nrefined
        integer :: j
        row(1:self%nrefs) = self%batch_rows(:,i)
        nrefined = self%batch_nrefined(i)
        do j = 1,nrefined
            refined(j) = self%batch_refined(j,i)
        enddo
    end subroutine get_row

    !> The posterior of row i of the batch the fill kept (read between fill_tab_range and assign_batch) at beta times
    !! the particle's own temperature, the factor the table draws at: the nkept entries of largest mass, at most kmax,
    !! in descending mass with their compact references, the tail's mass (what the kept entries leave of the row), the
    !! row's statistics over every valid entry (posterior_row_stats), the mode's drawn in-plane rotation and the shift
    !! the fill refined it at, when it did; the optional dists return the whole row's losses. A row without a
    !! temperature (a particle without a scale) is read at its argmin, as the assignment draws it
    subroutine get_posterior_row( self, i, beta, kmax, rec, dists )
        class(eul_prob_tab),   intent(in)    :: self
        integer,               intent(in)    :: i, kmax
        real,                  intent(in)    :: beta
        type(prob_row_record), intent(inout) :: rec
        real, optional,        intent(inout) :: dists(:)
        real,    allocatable :: w(:)
        integer, allocatable :: inds(:)
        real(dp) :: tot
        integer  :: j, k, n
        if( .not. allocated(self%batch_rows) ) THROW_HARD('no rows kept; eul_prob_tab%get_posterior_row')
        if( i < lbound(self%batch_rows,2) .or. i > ubound(self%batch_rows,2) )&
            &THROW_HARD('the row is not in the kept batch; eul_prob_tab%get_posterior_row')
        if( kmax < 1 ) THROW_HARD('kmax must be positive; eul_prob_tab%get_posterior_row')
        call rec%kill
        n = self%nrefs
        allocate(w(n), inds(n))
        rec%iptcl = self%pinds(i)
        rec%temp  = beta * self%temps(i)
        call posterior_row_stats(n, self%batch_rows(:,i)%dist, temperature_or_argmin(rec%temp), w, inds, &
            &rec%imin, rec%pmax, rec%neff, rec%k99, rec%nvalid)
        ! w ascending with its references in inds: the mass sits at the top
        rec%nkept = min(kmax, rec%nvalid)
        if( rec%nkept > 0 )then
            allocate(rec%inds(rec%nkept), rec%w(rec%nkept))
            do j = 1,rec%nkept
                k = n - j + 1
                rec%inds(j) = inds(k)
                rec%w(j)    = w(k)
            enddo
            tot = sum(real(rec%w,dp))
            rec%wtail = real(max(0.d0, 1.d0 - tot))
        endif
        if( rec%imin > 0 )then
            rec%lmin      = self%batch_rows(rec%imin,i)%dist
            rec%inpl_mode = self%batch_rows(rec%imin,i)%inpl
            do j = 1,self%batch_nrefined(i)
                if( self%batch_refined(j,i)%ri == rec%imin )then
                    rec%x_mode = self%batch_refined(j,i)%x
                    rec%y_mode = self%batch_refined(j,i)%y
                    rec%has_sh = .true.
                    exit
                endif
            enddo
        endif
        if( present(dists) )then
            if( size(dists) < n ) THROW_HARD('the row buffer is shorter than nrefs; eul_prob_tab%get_posterior_row')
            dists(1:n) = self%batch_rows(:,i)%dist
        endif
        deallocate(w, inds)
    end subroutine get_posterior_row

    !> the most refined entries any row of the batch holds: the fill's budget
    integer function max_refined( self )
        class(eul_prob_tab), intent(in) :: self
        max_refined = 0
        if( allocated(self%batch_refined) ) max_refined = size(self%batch_refined,1)
    end function max_refined

    !> the entry of compact reference ri of a row, with the shift of its search if the row refined it
    function entry_candidate( self, ri, row, refined, nrefined ) result( candidate )
        class(eul_prob_tab),      intent(in) :: self
        integer,                  intent(in) :: ri, nrefined
        type(prob_dense_entry),   intent(in) :: row(:)
        type(prob_refined_entry), intent(in) :: refined(:)
        type(prob_candidate) :: candidate
        integer              :: j
        candidate%iref = self%ref_full(ri)
        candidate%inpl = row(ri)%inpl
        candidate%dist = row(ri)%dist
        do j = 1,nrefined
            if( refined(j)%ri == ri )then
                candidate%x      = refined(j)%x
                candidate%y      = refined(j)%y
                candidate%sdev   = refined(j)%sdev
                candidate%has_sh = .true.
                return
            endif
        enddo
    end function entry_candidate

    !> the assignment opened (the batches' assign_batch run between it and close_assignment): the insertion table, the cone's geometry, the n_eff readout over the rows of the global
    !! sample (nglob its size, rank0 the rank before this table's first row: a part's offset), the draws' scope, the
    !! counts; by default the table's own rows are the sample
    subroutine open_assignment( self, nglob, rank0 )
        class(eul_prob_tab), intent(inout) :: self
        integer, optional,   intent(in)    :: nglob, rank0
        integer :: nglob_here, rank0_here
        if( self%l_assign_open ) THROW_HARD('the assignment is open; eul_prob_tab%open_assignment')
        nglob_here = self%nptcls
        rank0_here = 0
        if( present(nglob) ) nglob_here = nglob
        if( present(rank0) ) rank0_here = rank0
        self%kmax = max(1, self%p_ptr%topk)
        call self%insert_tab%new(self%nptcls, self%pinds, self%kmax)
        self%l_extras = self%kmax > 1 .and. self%insert_cone%is_open()
        if( self%l_extras )then
            if( self%b_ptr%eulspace%get_noris() /= self%p_ptr%nspace ) THROW_HARD('the direction space is not built; the weighted insertion needs it; open_assignment')
            if( self%seed_nrots < 1 ) THROW_HARD('the table carries no rotation grid; the weighted insertion needs it; open_assignment')
            call self%insert_cone%set_space(self%b_ptr%eulspace, self%b_ptr%pgrpsyms, self%seed_nrots)
        endif
        call self%neff%new(nglob_here, PROB_NEFF_ROWS, PROB_NEFF_NMIN, rank0=rank0_here)
        call self%state_rd%kill
        if( self%nstates > 1 ) call self%state_rd%new(self%p_ptr%nstates)
        ! the draw over the row, keyed on the particle
        self%rnd_scope     = prob_rnd_scope(self%p_ptr%which_iter, .false.)
        self%nmode         = 0
        self%ntemp_missing = 0
        self%nbad          = 0
        self%nflat         = 0
        self%l_assign_open = .true.
    end subroutine open_assignment

    !> the batch's selection (the pipeline): the rows the fill kept are assigned and released
    subroutine assign_batch( self, i_first, i_last )
        class(eul_prob_tab), intent(inout) :: self
        integer,             intent(in)    :: i_first, i_last
        if( .not. allocated(self%batch_rows) ) THROW_HARD('no rows kept for this batch; eul_prob_tab%assign_batch')
        if( lbound(self%batch_rows,2) /= i_first .or. ubound(self%batch_rows,2) /= i_last )&
            &THROW_HARD('the rows kept are not this batch''s; eul_prob_tab%assign_batch')
        call self%assign_rows(i_first, i_last)
        deallocate(self%batch_rows, self%batch_refined, self%batch_nrefined)
    end subroutine assign_batch

    !> the assignment closed: its readouts as a record, published by a distributed part (the master merges the parts'
    !! records in part order and reports) or reported here by the project owner; the invalid and flat rows are
    !! counted per row and reported here
    subroutine close_assignment( self )
        class(eul_prob_tab), intent(inout) :: self
        type(prob_readout) :: rec
        if( .not. self%l_assign_open ) THROW_HARD('no open assignment; eul_prob_tab%close_assignment')
        rec%route         = PROB_READOUT_3D_DENSE
        rec%nptcls        = self%nptcls
        rec%nrefs         = self%nrefs
        rec%nmode         = self%nmode
        rec%ntemp_missing = self%ntemp_missing
        rec%kmax          = self%kmax
        rec%l_extras      = self%l_extras
        rec%nbad  = self%nbad
        rec%nflat = self%nflat
        rec%nkept = self%nbad ! a row without a valid distance commits nothing: its particle keeps its pose
        rec%view_nptcls  = self%view_nptcls
        rec%view_npose   = self%view_npose
        rec%view_nmerged = self%view_nmerged
        rec%view_wc_sum  = self%view_wc_sum
        call self%put_disk_readout(rec)
        if( self%l_extras ) call self%insert_tab%counts(rec%ins_nptcls, rec%ins_npose, rec%ins_wc_sum, rec%ins_nelig, &
            &rec%ins_ncapped, rec%kmax)
        rec%neff_nrows    = self%neff%nkept()
        rec%neff_sum_draw = self%neff%sum_neff(self%p_ptr%prob_beta)
        rec%neff_sum_phys = self%neff%sum_neff(1.)
        rec%states        = self%state_rd
        call self%neff%kill
        call self%state_rd%kill
        if( self%p_ptr%l_distr_worker )then
            call write_prob_readout(rec, prob_readout_fname(self%p_ptr%part, self%p_ptr%numlen))
        else
            call report_prob_readout(rec, self%p_ptr%prob_beta)
        endif
        self%rec_last      = rec
        self%l_assign_open = .false.
        self%view_nptcls   = 0
        self%view_npose    = 0
        self%view_nmerged  = 0
        self%view_wc_sum   = 0.d0
    end subroutine close_assignment

    !> the selection over the rows i_first..i_last of the batch: per particle one draw from the tempered posterior
    !! over the whole row, every active state's block, so the state and the direction are drawn together; the drawn
    !! entry committed with its refined shift (the seed shift otherwise), then the extras of the weighted insertion
    !! from the drawn state's block over the same rows; a row without a valid distance commits nothing (unassign)
    subroutine assign_rows( self, i_first, i_last )
        class(eul_prob_tab), intent(inout) :: self
        integer,             intent(in)    :: i_first, i_last
        type(prob_dense_entry),   allocatable :: row(:)
        type(prob_refined_entry), allocatable :: refined(:)
        logical,                  allocatable :: l_refined(:), l_ref_entry(:)
        integer,                  allocatable :: ref_states(:)
        real,                     allocatable :: w(:), row_dist(:)
        type(prob_candidate) :: candidate
        integer              :: i, j, iref, iref_best, which, assigned_iref, nrefined, maxref
        real                 :: score, score_best, dist, temp
        logical              :: l_neff_row
        if( .not. self%l_assign_open ) THROW_HARD('no open assignment; eul_prob_tab%assign_rows')
        maxref = self%max_refined()
        allocate(row(self%nrefs), refined(max(1,maxref)), w(self%nrefs), row_dist(self%nrefs), &
            &l_refined(i_first:i_last), l_ref_entry(self%nrefs))
        allocate(ref_states(self%nrefs))
        do iref = 1,self%nrefs
            ref_states(iref) = self%ref_state(iref)
        enddo
        l_refined = .false.
        do i = i_first,i_last
            call self%get_row(i, row, refined, nrefined)
            row_dist = row%dist ! contiguous, for the callees' explicit-shape dummies
            ! the row mode over all states: the readouts' mode
            iref_best  = 1
            score_best = valid_score(row_dist(1))
            do iref = 2,self%nrefs
                score = valid_score(row_dist(iref))
                if( score < score_best )then
                    score_best = score
                    iref_best  = iref
                endif
            enddo
            call count_row_validity
            ! the n_eff readout takes the rows it wants in particle order
            l_neff_row = self%neff%wanted(i)
            if( l_neff_row ) call self%neff%offer(self%nrefs, row_dist, self%temps(i))
            temp = self%p_ptr%prob_beta * self%temps(i)
            if( .not. (temp > 0.) )then
                ! no temperature from the fill: the argmin, as the particle has no scale to draw at
                self%ntemp_missing = self%ntemp_missing + 1
                temp = huge(temp)
            endif
            call draw_posterior_row(self%nrefs, row_dist, temp, w, &
                &rnd_keyed(rnd_draw_key(self%rnd_scope, self%pinds(i), RND_FAM_ASSIGN)), which, dist)
            if( which < 1 )then
                ! no valid distance in the row: the particle's own prepared image is not finite against any
                ! reference, which says nothing about its pose, so nothing is committed and the search keeps the
                ! stored pose; the row is counted as kept (nbad) and stays out of the mode, the state readout and
                ! the extras
                call self%unassign(i)
                cycle
            endif
            assigned_iref = which
            if( assigned_iref == iref_best ) self%nmode = self%nmode + 1
            if( self%nstates > 1 )then
                call self%state_rd%count_draw(self%ref_state(assigned_iref) == self%ref_state(iref_best))
                if( l_neff_row )then
                    l_ref_entry = .false.
                    do j = 1,nrefined
                        l_ref_entry(refined(j)%ri) = .true.
                    enddo
                    call self%state_rd%offer(self%nrefs, ref_states, row_dist, l_ref_entry, self%temps(i), &
                        &self%p_ptr%prob_beta)
                endif
            endif
            candidate = entry_candidate(self, assigned_iref, row, refined, nrefined)
            ! the extras of the weighted insertion are weighed against the committed entry's distance, so the
            ! committed entry must be a refined one too (an unrefined entry's distance is at the seed shift)
            if( self%l_extras ) l_refined(i) = candidate%has_sh
            call self%assign_candidate(i, candidate)
            call record_seed_shift(self%assgn_map(i), self%seed_shifts(:,i), self%seed_has_sh(i), self%p_ptr%l_doshift)
            self%assgn_map(i)%frac = 100.
        enddo
        if( self%l_extras ) call select_extras
        deallocate(row, refined, w, l_refined, l_ref_entry, ref_states)

    contains

        !> the distance, or the invalid marker when it is not finite or at the marker
        real function valid_score( d ) result( score )
            real, intent(in) :: d
            score = d
            if( .not.(ieee_is_finite(score) .and. score < PFTC_DIST_VALID_BELOW) ) score = PFTC_DIST_VALID_BELOW
        end function valid_score

        !> the rows the readout warns of: a row without a valid distance, a flat one
        subroutine count_row_validity
            real    :: d, min_dist, max_dist
            integer :: nvalid, iref_loc
            nvalid   = 0
            min_dist = huge(min_dist)
            max_dist = -huge(max_dist)
            do iref_loc = 1,self%nrefs
                d = row(iref_loc)%dist
                if( ieee_is_finite(d) .and. d < PFTC_DIST_VALID_BELOW )then
                    min_dist = min(min_dist, d)
                    max_dist = max(max_dist, d)
                    nvalid   = nvalid + 1
                endif
            enddo
            if( nvalid == 0 )then
                self%nbad = self%nbad + 1
            else if( max_dist - min_dist <= 0. )then
                self%nflat = self%nflat + 1
            endif
        end subroutine count_row_validity

        !> the extras of the weighted insertion: for every particle whose committed entry is refined, the refined
        !! entries of its state's block whose pose lies within the insertion cone of the committed one (the rotation
        !! modulo the point group and the shift together moving the rim by less than the map resolves), the kmax - 1 of
        !! highest posterior at the particle's own temperature over the refined poses' own losses (the row's distance
        !! under the window search, the insertion loss with the map's prior under the map: insert_pose_loss), with the
        !! weights that posterior renormalised over the kept set (top_posterior_extras): the draw decides the
        !! hypothesis, the extras only spread the particle over the poses the map resolves alike. Deterministic given
        !! the committed poses, so the particles run in parallel after the draws, each thread on its own row and
        !! eligibility mask; the table takes the result in particle order
        subroutine select_extras
            type(prob_dense_entry),   allocatable :: rowt(:,:)
            type(prob_refined_entry), allocatable :: refinedt(:,:)
            integer,                  allocatable :: kinds(:,:), nkept(:), nelig(:), nreft(:)
            real,                     allocatable :: kw(:,:), pose_loss(:,:)
            logical,                  allocatable :: eligible(:,:)
            type(prob_candidate) :: cands(self%kmax)
            integer              :: i_loc, si_loc, ifirst_loc, ilast_loc, istate_loc, j, k, ithr, nthr_team
            nthr_team = omp_get_max_threads() ! the per-thread rows and masks are sized by the team the region runs
            allocate(kinds(self%kmax,i_first:i_last), nkept(i_first:i_last), nelig(i_first:i_last), source=0)
            allocate(kw(self%kmax,i_first:i_last), source=0.)
            allocate(eligible(self%p_ptr%nspace,nthr_team), source=.false.)
            allocate(pose_loss(self%p_ptr%nspace,nthr_team), source=0.)
            allocate(rowt(self%nrefs,nthr_team), refinedt(max(1,maxref),nthr_team), nreft(nthr_team))
            !$omp parallel do default(shared) proc_bind(close) schedule(static) &
            !$omp private(i_loc,si_loc,ifirst_loc,ilast_loc,istate_loc,j,k,ithr)
            do i_loc = i_first,i_last
                nkept(i_loc) = 1
                kw(1,i_loc)  = 1.
                if( .not. l_refined(i_loc) ) cycle
                ithr       = omp_get_thread_num() + 1
                call self%get_row(i_loc, rowt(:,ithr), refinedt(:,ithr), nreft(ithr))
                istate_loc = self%assgn_map(i_loc)%istate
                si_loc     = self%state_to_active_rank(istate_loc)
                ifirst_loc = (si_loc - 1) * self%p_ptr%nspace + 1
                ilast_loc  = si_loc * self%p_ptr%nspace
                eligible(:,ithr)  = .false.
                pose_loss(:,ithr) = rowt(ifirst_loc:ilast_loc,ithr)%dist
                do j = 1,nreft(ithr)
                    if( refinedt(j,ithr)%ri < ifirst_loc .or. refinedt(j,ithr)%ri > ilast_loc ) cycle
                    k = refinedt(j,ithr)%ri - ifirst_loc + 1
                    pose_loss(k,ithr) = refinedt(j,ithr)%loss
                    if( self%p_ptr%l_cont_view )then
                        ! the view solves decide the basins afterwards (strategy3D_prob): every refined entry is a candidate
                        eligible(k,ithr) = .true.
                    else
                        eligible(k,ithr) = self%insert_cone%within(istate_loc, self%assgn_map(i_loc)%iproj, &
                            &self%assgn_map(i_loc)%inpl, [self%assgn_map(i_loc)%x, self%assgn_map(i_loc)%y], &
                            &k, rowt(refinedt(j,ithr)%ri,ithr)%inpl, [refinedt(j,ithr)%x, refinedt(j,ithr)%y])
                    endif
                enddo
                call top_posterior_extras(self%p_ptr%nspace, pose_loss(:,ithr), &
                    &temperature_or_argmin(self%temps(i_loc)), eligible(:,ithr), self%assgn_map(i_loc)%iproj, self%kmax, &
                    &PROB_INSERT_WMIN, nkept(i_loc), kinds(:,i_loc), kw(:,i_loc), nelig(i_loc))
            enddo
            !$omp end parallel do
            do i_loc = i_first,i_last
                ! a kept row (no assignment) keeps the committed pose alone at weight 1, as the table starts
                if( self%assgn_map(i_loc)%istate < 1 ) cycle
                si_loc     = self%state_to_active_rank(self%assgn_map(i_loc)%istate)
                ifirst_loc = (si_loc - 1) * self%p_ptr%nspace + 1
                if( nkept(i_loc) > 1 )then
                    call self%get_row(i_loc, rowt(:,1), refinedt(:,1), nreft(1))
                    do k = 2,nkept(i_loc)
                        cands(k-1) = entry_candidate(self, ifirst_loc - 1 + kinds(k,i_loc), rowt(:,1), refinedt(:,1), nreft(1))
                    enddo
                endif
                call self%insert_tab%add(i_loc, kw(1,i_loc), nkept(i_loc) - 1, cands(1:nkept(i_loc)-1), &
                    &kw(2:nkept(i_loc),i_loc), nelig(i_loc))
            enddo
            deallocate(kinds, nkept, nelig, kw, eligible, pose_loss, rowt, refinedt, nreft)
        end subroutine select_extras

    end subroutine assign_rows

    ! ptcl -> state (using assigned iproj or previous iproj) assignment
    pure integer function ref_state( self, iref ) result( state )
        class(eul_prob_tab), intent(in) :: self
        integer,             intent(in) :: iref
        integer :: active_rank
        active_rank = (iref - 1) / self%p_ptr%nspace + 1
        state = self%ssinds(active_rank)
    end function ref_state

    pure integer function ref_proj( self, iref ) result( proj )
        class(eul_prob_tab), intent(in) :: self
        integer,             intent(in) :: iref
        proj = modulo(iref - 1, self%p_ptr%nspace) + 1
    end function ref_proj

    pure integer function ref_full( self, iref ) result( full_ref )
        class(eul_prob_tab), intent(in) :: self
        integer,             intent(in) :: iref
        full_ref = (self%ref_state(iref) - 1) * self%p_ptr%nspace + self%ref_proj(iref)
    end function ref_full

    pure integer function full_to_compact_ref( self, full_ref ) result( iref )
        class(eul_prob_tab), intent(in) :: self
        integer,             intent(in) :: full_ref
        integer :: state, proj, active_rank
        iref = 0
        if( full_ref < 1 .or. full_ref > self%p_ptr%nspace * self%p_ptr%nstates ) return
        state = (full_ref - 1) / self%p_ptr%nspace + 1
        proj  = modulo(full_ref - 1, self%p_ptr%nspace) + 1
        active_rank = self%state_to_active_rank(state)
        if( active_rank < 1 ) return
        iref = (active_rank - 1) * self%p_ptr%nspace + proj
    end function full_to_compact_ref

    subroutine assign_candidate( self, iptcl_map, candidate )
        class(eul_prob_tab),  intent(inout) :: self
        integer,              intent(in)    :: iptcl_map
        type(prob_candidate), intent(in)    :: candidate
        integer :: state, proj
        if( candidate%iref < 1 .or. candidate%iref > self%p_ptr%nspace * self%p_ptr%nstates )then
            THROW_HARD('candidate reference is out of range in assign_candidate')
        endif
        state = (candidate%iref - 1) / self%p_ptr%nspace + 1
        proj  = modulo(candidate%iref - 1, self%p_ptr%nspace) + 1
        self%assgn_map(iptcl_map)%pind   = self%pinds(iptcl_map)
        self%assgn_map(iptcl_map)%istate = state
        self%assgn_map(iptcl_map)%iproj  = proj
        self%assgn_map(iptcl_map)%inpl   = candidate%inpl
        self%assgn_map(iptcl_map)%dist   = candidate%dist
        self%assgn_map(iptcl_map)%x      = candidate%x
        self%assgn_map(iptcl_map)%y      = candidate%y
        self%assgn_map(iptcl_map)%sdev   = candidate%sdev
        self%assgn_map(iptcl_map)%has_sh = candidate%has_sh
    end subroutine assign_candidate

    ! FILE IO

    ! write a global assignment map to binary file

    !> the weighted insertion's cone about the committed pose (per state the resolution that bounds the rim
    !! displacement); unset, no extra pose is selected. The geometry (direction space, point group, rotation grid)
    !! is this table's and is set at the assignment
    subroutine set_insert_cone( self, cone )
        class(eul_prob_tab),     intent(inout) :: self
        class(prob_insert_cone), intent(in)    :: cone
        self%insert_cone = cone
    end subroutine set_insert_cone

    !> the extras' outcome after the view solves (cont_view; the matcher, before close_assignment): the particles whose
    !! extras were resolved, the basins inserted, the extras merged and the committed basins' weights' sum
    subroutine set_view_readout( self, nptcls, npose, nmerged, wc_sum )
        class(eul_prob_tab), intent(inout) :: self
        integer,             intent(in)    :: nptcls, npose, nmerged
        real(dp),            intent(in)    :: wc_sum
        self%view_nptcls  = nptcls
        self%view_npose   = npose
        self%view_nmerged = nmerged
        self%view_wc_sum  = wc_sum
    end subroutine set_view_readout

    !> the continuous solves the disk demoted over the assignment's particles (the matcher, before close_assignment)
    subroutine set_disk_readout( self, njoint )
        class(eul_prob_tab), intent(inout) :: self
        integer(int64),      intent(in)    :: njoint
        self%disk_njoint = njoint
    end subroutine set_disk_readout

    !> the disk's counts into the closing assignment's record, then cleared for the next
    subroutine put_disk_readout( self, rec )
        class(eul_prob_tab), intent(inout) :: self
        type(prob_readout),  intent(inout) :: rec
        rec%l_disk       = self%p_ptr%l_centring
        rec%disk_ntable  = self%disk_ntable
        rec%disk_njoint  = self%disk_njoint
        self%disk_ntable = 0_int64
        self%disk_njoint = 0_int64
    end subroutine put_disk_readout

    ! read from the global assignment map to local partition for shift search and further refinement

    !> A seeded window refinement of a table entry (the single-state seed, both tables): the particle-frame seed as the
    !! shift at the starting rotation irot, clipped to the window, starts the search
    function seeded_window_refine( gso, pftc, seed, irot, trs ) result( cxy )
        class(pftc_shsrch_grad), intent(inout) :: gso
        class(polarft_calc),     intent(in)    :: pftc
        real,                    intent(in)    :: seed(2), trs
        integer,                 intent(inout) :: irot
        real :: cxy(3), xy_start(2)
        xy_start = seed
        if( irot > 0 ) xy_start = shift_ptcl2ref(seed, pftc%get_rot(irot))
        xy_start = max(-trs, min(trs, xy_start))
        cxy = gso%minimize(irot=irot, sh_rot=.true., xy_in=xy_start)
    end function seeded_window_refine

    ! DESTRUCTOR

    subroutine kill( self )
        class(eul_prob_tab), intent(inout) :: self
        self%l_model_set        = .false.
        self%projs_ns_model     = 0
        self%sigma2_prior_model = 0.
        if( self%post_is_open ) call fclose(self%post_unit)
        self%post_unit      = -1
        self%post_is_open   = .false.
        self%post_slots_identical = .false.
        self%post_has_halves = .false.
        self%post_ref_offset = 0
        if( allocated(self%assgn_map)      ) deallocate(self%assgn_map)
        if( allocated(self%batch_rows)     ) deallocate(self%batch_rows)
        if( allocated(self%batch_refined)  ) deallocate(self%batch_refined)
        if( allocated(self%batch_nrefined) ) deallocate(self%batch_nrefined)
        call self%neff%kill
        call self%state_rd%kill
        self%rec_last      = prob_readout()
        self%l_assign_open = .false.
        self%l_extras      = .false.
        self%kmax          = 1
        self%view_nptcls   = 0
        self%view_npose    = 0
        self%view_nmerged  = 0
        self%view_wc_sum   = 0.d0
        self%nmode         = 0
        self%ntemp_missing = 0
        self%nbad          = 0
        self%nflat         = 0
        call self%insert_tab%kill
        call self%insert_cone%kill
        if( allocated(self%seed_shifts)  ) deallocate(self%seed_shifts)
        if( allocated(self%seed_has_sh)  ) deallocate(self%seed_has_sh)
        if( allocated(self%temps)        ) deallocate(self%temps)
        if( allocated(self%pinds)        ) deallocate(self%pinds)
        if( allocated(self%ssinds)       ) deallocate(self%ssinds)
        if( allocated(self%state_to_active_rank) ) deallocate(self%state_to_active_rank)
        if( allocated(self%state_exists) ) deallocate(self%state_exists)
        if( allocated(self%fill) )then
            call self%fill%kill
            deallocate(self%fill)
        endif
        self%seed_nrots = 0
        self%fill_profile = prob_fill_profile()
        self%b_ptr => null()
        self%p_ptr => null()
    end subroutine kill

end module simple_eul_prob_tab
