!@descr: neighborhood extension of probabilistic 3D search table.
! The sparse neighborhood is geometrically sparse and searched independently per state.
module simple_eul_prob_tab_neigh
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use, intrinsic :: iso_fortran_env, only: int64
use omp_lib,                       only: omp_get_max_threads
use simple_pftc_srch_api
use simple_builder,            only: builder
use simple_eul_prob_tab,       only: eul_prob_tab, seeded_window_refine
use simple_eul_prob_tab_utils, only: update_joint_inpl_screen_best, eulprob_dist_switch, eulprob_corr_switch, &
    &record_seed_shift, prob_candidate, &
    &prob_candidate_buffer, prob_candidate_store, prob_dense_entry, prob_refined_entry, posterior_temperature, &
    &draw_posterior_row, prob_neff_readout, PROB_NEFF_ROWS, PROB_NEFF_NMIN, top_posterior_extras, &
    &temperature_or_argmin, prob_rnd_scope, keyed_candidate_order, prob_readout, prob_readout_fname, &
    &write_prob_readout, report_prob_readout, PROB_READOUT_3D_NEIGH
use simple_rnd,                only: rnd_keyed, rnd_draw_key, RND_FAM_ASSIGN
use simple_decay_funs,         only: extremal_decay
use simple_pftc_shsrch_grad,   only: pftc_shsrch_grad
use simple_pftc_view_lane,     only: pftc_view_lane
use simple_eul_prob_tab_utils, only: shift_needs_disk, disk_radius_px, candidate_pool_size, map_prior_weight, insert_pose_loss, &
    &shift_prior_sigma2, cone_view_dist, cone_cell_radii, cone_reachable_cells
use simple_defs,               only: PROB_INSERT_WMIN
use simple_defs_pftc,          only: PFTC_DIST_INVALID
use simple_polarft_calc,       only: SHERRSQ, SHIFTMAP_JOINT_INPL_SCREEN, SHIFTMAP_WINDOW, shift_ptcl2ref, shift_ref2ptcl, PFTC_BLOCK_NB
use simple_ori,                only: ori
use simple_ori_utils,          only: euler_mirror, euler_about_cell
use simple_strategy3D_srch,    only: strategy3D_srch, strategy3D_spec, view_solve
use simple_strategy3D_alloc,   only: closest_direction
use simple_eul_prob_tab_utils, only: nearest_cone_views
use simple_eul_prob_fill_flow, only: flow_batch
use simple_defs_pftc,          only: PFTC_MAP_WINDOW, PFTC_MAP_DISK, PFTC_PAIR_LOSS, PFTC_PAIR_ROT, PFTC_PAIR_X, PFTC_PAIR_Y, PFTC_PAIR_REF, PFTC_PAIR_WIDTH
implicit none

public :: eul_prob_tab_neigh, neigh_match_form, NEIGH_MATCH_NONE
private
#include "simple_local_flags.inc"

! Every direct stochastic search contributes this many active fine-reference
! candidates before its stochastic stopping rule may take effect.  When fewer
! active references exist, all of them are searched.
integer, parameter :: MIN_STOCH_FINE_REFS = 5
! how a neighbourhood pass uses the calculator's matching device: not at all; for every reference's row, which the
! host then walks in its keyed order (shc, snhc without shifts); for rows, pools, screens and fits (state, geom)
integer, parameter :: NEIGH_MATCH_NONE = 0, NEIGH_MATCH_WALK = 1, NEIGH_MATCH_FLOW = 2
! a drawn row this many tempered units above the particle's best weighs below 2e-8 of it: not a candidate
real,    parameter :: NEIGH_MATCH_ROW_CUT = 18.

type, extends(eul_prob_tab) :: eul_prob_tab_neigh
    type(prob_candidate_store)               :: candidate_store
    type(prob_candidate_buffer), allocatable :: candidate_buffers(:)     ! per thread; the batch's store at the assignment
    integer,                     allocatable :: candidate_fill_counts(:)
    real,                        allocatable :: cell_radius(:)           ! geom: degrees from each subspace's representative to its farthest member
    type(view_solve),            allocatable :: view_solves(:,:)         ! the solve of each active state's drawn seed, in the seed's slot
    integer,                     allocatable :: view_refs(:,:), view_inpls(:,:)
    integer,                     allocatable :: view_pick(:)             ! the committed solve's slot, 0 when the particle keeps its pose
    integer,                     allocatable :: view_grid_state(:)
    real,                        allocatable :: view_coords(:,:), view_shifts(:,:,:), view_sdev(:,:)
    logical                                  :: l_direct_stoch_neigh = .false.
    integer                                  :: match_form           = NEIGH_MATCH_NONE ! the fill's use of the matching device, once loaded
    integer                                  :: nkept                = 0 ! particles without a valid candidate, orientation kept (the assignment's count)
  contains
    procedure          :: new_neigh_pipeline
    procedure          :: load_match
    procedure          :: set_model_from_field => set_model_from_field_neigh
    procedure          :: fill_tab_range       => fill_tab_neigh_range
    procedure          :: open_assignment      => open_assignment_neigh
    procedure          :: assign_batch         => assign_batch_neigh
    procedure          :: close_assignment     => close_assignment_neigh
    procedure, private :: assign_rows_neigh
    procedure, private :: batch_store_from_buffers
    procedure          :: kill                 => kill_neigh
end type eul_prob_tab_neigh

! Workspace for per-thread arrays for both the stochastic and subspace paths
type :: eval_ws
    integer, allocatable :: evaluated_ref_ids(:,:)   ! [nrefs,nthr]
    integer, allocatable :: best_evals(:,:)          ! [max_refine,nthr]
    integer, allocatable :: fullref_to_sparse_ref(:) ! [nstates*nspace]
    real,    allocatable :: evaluated_ref_dists(:,:) ! [nrefs,nthr]
    real,    allocatable :: evaluated_ref_dmins(:,:) ! [nrefs,nthr] each candidate's least loss over the rotations
    real,    allocatable :: state_eval_dists(:,:)    ! [nrefs,nthr]
    ! Subspace-path only:
    integer, allocatable :: sub_ref_counts(:,:)      ! [nsubs,nstates]
    integer, allocatable :: sub_ref_offsets(:,:)     ! [nsubs,nstates]
    integer, allocatable :: sub_ref_list(:)          ! [nrefs]
  contains
    procedure, private :: alloc_eval_stoch_ws
    procedure, private :: alloc_eval_subspace_ws
    procedure          :: init_eval_stoch_ws
    procedure          :: init_eval_subspace_ws
    procedure          :: dealloc_eval_ws
end type eval_ws

! Workspace for coarse subspaces used by the geom/state path
type :: coarse_search_ws
    real,    allocatable :: peak_subspace_dists(:,:,:) ! [npeak,nstates,nthr]
    integer, allocatable :: peak_subspace_inds(:,:,:)  ! [npeak,nstates,nthr]
    integer, allocatable :: peak_subspace_count(:,:)   ! [nstates,nthr]
    integer, allocatable :: pooled_sub_inds(:,:,:)     ! [npooled,nstates,nthr]
    integer, allocatable :: pooled_sub_count(:,:)      ! [nstates,nthr]
  contains
    procedure :: alloc_coarse_ws
    procedure :: dealloc_coarse_ws
end type coarse_search_ws

contains

    ! the pipeline's neighbourhood table of a part (the shared-memory matcher): the assignment map, the thread
    ! buffers the fill keeps for the batch's own selection (assign_batch); no part file. The state mode scores the
    ! subspace representatives with the block kernel
    subroutine new_neigh_pipeline( self, params, build, pinds )
        class(eul_prob_tab_neigh), intent(inout) :: self
        class(parameters), target, intent(in)    :: params
        class(builder),    target, intent(in)    :: build
        integer,                   intent(in)    :: pinds(:)
        call self%eul_prob_tab%new_pipeline(params, build, pinds)
        allocate(self%candidate_buffers(nthr_glob))
        call validate_neigh_mode(self)
        if( self%p_ptr%prob_neigh_mode == 'geom' .and. .not. self%p_ptr%l_cont_view ) call set_cell_radii(self)
    end subroutine new_neigh_pipeline

    ! geom's cone prefilter: per subspace, the view distance from its representative to its farthest member
    subroutine set_cell_radii( self )
        class(eul_prob_tab_neigh), intent(inout) :: self
        call cone_cell_radii(self%b_ptr%eulspace, self%b_ptr%pgrpsyms, self%b_ptr%subspace_inds, &
            &self%b_ptr%subspace_full2sub_map, self%cell_radius)
    end subroutine set_cell_radii

    ! the neighbourhood fill has no refined-reference budget; the shift prior's width from the complete incoming field
    subroutine set_model_from_field_neigh( self )
        class(eul_prob_tab_neigh), intent(inout) :: self
        real :: sigma2_prior
        sigma2_prior = 0.
        if( self%p_ptr%l_shift_prior ) sigma2_prior = shift_prior_sigma2(self%b_ptr%spproj_field, self%p_ptr%lp / self%p_ptr%smpd)
        call self%set_iteration_model(0, sigma2_prior)
    end subroutine set_model_from_field_neigh

    subroutine validate_neigh_mode( self )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer :: nsubs
        select case(trim(self%p_ptr%prob_neigh_mode))
            case('shc','snhc')
                self%l_direct_stoch_neigh = .true.
            case('geom','state')
                self%l_direct_stoch_neigh = .false.
                if( .not. allocated(self%b_ptr%subspace_inds) )then
                    THROW_HARD('simple_eul_prob_tab_neigh::new_neigh; missing subspace indices')
                endif
                nsubs = size(self%b_ptr%subspace_inds)
                if( nsubs < 1 )then
                    THROW_HARD('simple_eul_prob_tab_neigh::new_neigh; empty subspace indices')
                endif
            case DEFAULT
                THROW_HARD('simple_eul_prob_tab_neigh::new_neigh; unsupported prob_neigh_mode')
        end select
    end subroutine validate_neigh_mode

    ! Dispatches to the stochastic (shc/snhc) or subspace (geom/state) path
    subroutine fill_tab_neigh_range( self, i_first, i_last )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i_first, i_last
        if( self%p_ptr%l_cont_view .and. self%p_ptr%prob_neigh_mode == 'geom' )then
            call fill_batch_views(self, i_first, i_last)
            return
        endif
        if( self%p_ptr%l_cont_view .and. self%nstates == 0 ) return
        if( self%match_form /= NEIGH_MATCH_NONE )then
            call fill_tab_match_range(self, i_first, i_last)
            return
        endif
        ! the polar shift map lives in the dense fill; this fill's increments are the window search's
        ! Search paths
        select case(trim(self%p_ptr%prob_neigh_mode))
            case('shc','snhc')
                call fill_tab_stoch_range(self, i_first, i_last)
            case('geom','state')
                if( .not. allocated(self%b_ptr%subspace_inds) )&
                    &THROW_HARD('simple_eul_prob_tab_neigh::fill_tab_subspace_range; missing subspace indices')
                call fill_tab_subspace_range(self, i_first, i_last)
            case DEFAULT
                THROW_HARD('simple_eul_prob_tab_neigh::fill_tab_neigh_range; unsupported prob_neigh_mode')
        end select
    end subroutine fill_tab_neigh_range

    ! How a neighbourhood pass of these keys uses the matching device. The stochastic modes without shifts take every
    ! reference's row from it; the state mode and the cone mode on the map path take rows, pools, screens and fits.
    ! The cone mode under the continuous view solve scores nothing, and every other pass stays on the host
    pure integer function neigh_match_form( params ) result( form )
        class(parameters), intent(in) :: params
        form = NEIGH_MATCH_NONE
        if( params%cc_objfun /= OBJFUN_EUCLID ) return
        select case(trim(params%prob_neigh_mode))
            case('shc','snhc')
                if( .not. params%l_doshift ) form = NEIGH_MATCH_WALK
            case('state')
                if( params%l_doshift .and. params%l_centring ) form = NEIGH_MATCH_FLOW
            case('geom')
                if( params%l_doshift .and. params%l_centring .and. .not. params%l_cont_view ) form = NEIGH_MATCH_FLOW
        end select
    end function neigh_match_form

    ! Loads the pass on the calculator's matching device, once the iteration's model is set: the table's references,
    ! and where pairs are refined the lattices and the refined pairs a state. status 0: the fill matches there;
    ! otherwise message says what the device refused and the fill stays the host's
    subroutine load_match( self, status, message )
        class(eul_prob_tab_neigh),     intent(inout) :: self
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        integer, allocatable :: irefs(:)
        integer :: ri, form, nper
        self%match_form = NEIGH_MATCH_NONE
        form = neigh_match_form(self%p_ptr)
        if( form == NEIGH_MATCH_NONE .or. self%nrefs < 1 )then
            status  = 1
            message = 'this neighbourhood pass has no form on the matching device'
            return
        endif
        if( .not. self%l_model_set ) THROW_HARD('the iteration model is set before the load; eul_prob_tab_neigh%load_match')
        allocate(irefs(self%nrefs))
        do ri = 1, self%nrefs
            irefs(ri) = self%ref_full(ri)
        enddo
        if( form == NEIGH_MATCH_WALK )then
            call self%b_ptr%pftc%load_matcher(self%nrefs, irefs, self%p_ptr%nspace, self%nstates, 0, 0, 0., 0., status, message)
        else
            nper = min(self%p_ptr%nspace, max(1, self%p_ptr%npeaks_inpl))
            call self%b_ptr%pftc%load_matcher(self%nrefs, irefs, self%p_ptr%nspace, self%nstates, nper, nper * self%nstates,&
                &self%p_ptr%shift_sigma / self%p_ptr%smpd, disk_radius_px(self%p_ptr%shift_sigma, self%p_ptr%smpd, self%p_ptr%box),&
                &status, message)
        endif
        deallocate(irefs)
        if( status == 0 ) self%match_form = form
    end subroutine load_match

    ! The fill of particles i_first:i_last on the matching device. Every reference of every state is scored there
    ! with its keyed draw; in the cone mode a reference outside the particle's cone gets no row. The stochastic
    ! modes then walk the keyed order on the host, with its stop rule, over those rows. The other modes take each
    ! state's refined pairs: a particle's candidates are the pairs that beat their rows and the drawn rows of
    ! weight in its posterior; under the continuous view solve every refined pair and nothing else, as its seeds
    subroutine fill_tab_match_range( self, i_first, i_last )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i_first, i_last
        class(flow_batch), allocatable :: batch
        type(ori),         allocatable :: o_thr(:)
        integer,           allocatable :: kinds(:), order(:,:), kept(:,:)
        real(dp),          allocatable :: priors(:)
        logical,           allocatable :: fitted(:,:)
        real(dp) :: t0, prior_w
        real     :: shsig, cone, lowest, best, beta
        integer  :: i, j, k, l, ri, ithr, np, nteam, nfull, nbound, nmin, nper, ncap, prev_state, prev_proj, iprev, nkept
        logical  :: l_walk, l_geom, l_shc, l_stop, l_disk, l_view, l_short
        t0 = omp_get_wtime()
        if( .not. self%l_model_set ) THROW_HARD('the iteration model is set by the caller before the fill; eul_prob_tab_neigh%fill_tab_match_range')
        if( i_last < i_first ) return
        self%seed_nrots = self%b_ptr%pftc%get_nrots()
        self%rnd_scope  = prob_rnd_scope(self%p_ptr%which_iter, .false.)
        call self%b_ptr%pftc%set_rnd_scope(self%rnd_scope)
        l_walk  = self%match_form == NEIGH_MATCH_WALK
        l_geom  = trim(self%p_ptr%prob_neigh_mode) == 'geom'
        l_shc   = trim(self%p_ptr%prob_neigh_mode) == 'shc'
        l_view  = self%p_ptr%l_cont_view
        np      = i_last - i_first + 1
        nteam   = omp_get_max_threads()
        nfull   = self%p_ptr%nstates * self%p_ptr%nspace
        nper    = 0
        if( .not. l_walk ) nper = min(self%p_ptr%nspace, max(1, self%p_ptr%npeaks_inpl))
        ncap    = nper * self%nstates
        prior_w = 0.d0
        if( .not. l_walk ) prior_w = 1.d0 / (2.d0 * (real(self%p_ptr%shift_sigma, dp) / real(self%p_ptr%smpd, dp))**2)
        allocate(batch)
        allocate(batch%irefs(self%nrefs), kinds(i_first:i_last), priors(i_first:i_last), o_thr(nteam))
        do ri = 1, self%nrefs
            batch%irefs(ri) = self%ref_full(ri)
        enddo
        if( l_geom ) allocate(batch%norow(self%nrefs,np))
        if( l_view )then
            if( allocated(self%view_grid_state) ) deallocate(self%view_grid_state)
            allocate(self%view_grid_state(i_first:i_last), source=0)
        endif
        ! each particle's lattice and prior as the host's fill chooses its map, its temperature, and its cone
        !$omp parallel do default(shared) private(i,ithr,shsig,cone,l_disk) proc_bind(close) schedule(static)
        do i = i_first, i_last
            ithr          = omp_get_thread_num() + 1
            kinds(i)      = 0
            priors(i)     = 0.d0
            self%temps(i) = posterior_temperature(self%b_ptr%pftc%wsqsum_ptcl_now(self%pinds(i)), self%b_ptr%pftc%get_pftsz())
            if( l_walk ) cycle
            shsig    = self%b_ptr%spproj_field%get(self%pinds(i), 'shsig')
            l_disk   = shift_needs_disk(shsig, self%p_ptr%trs)
            kinds(i) = merge(PFTC_MAP_DISK, PFTC_MAP_WINDOW, l_disk)
            if( l_disk .and. shsig < 0. ) priors(i) = prior_w
            self%seed_shifts(:,i) = 0.
            self%seed_has_sh(i)   = .false.
            if( .not. l_geom ) cycle
            call self%b_ptr%spproj_field%get_ori(self%pinds(i), o_thr(ithr))
            cone = self%b_ptr%spproj_field%get(self%pinds(i), 'cone')
            if( cone > 0. )then
                call cone_members(self, o_thr(ithr), cone, .true., batch%norow(:,i-i_first+1))
            else
                call cone_members(self, o_thr(ithr), self%p_ptr%athres_cont, .false., batch%norow(:,i-i_first+1))
            endif
            batch%norow(:,i-i_first+1) = .not. batch%norow(:,i-i_first+1)
        enddo
        !$omp end parallel do
        call batch%cut(self%b_ptr%pftc, self%pinds(i_first:i_last), kinds, priors, ncap)
        call self%b_ptr%pftc%match(batch%ntiles, batch%tiles(:,1:batch%ntiles), batch)
        self%fill_profile%match_time  = self%fill_profile%match_time + (omp_get_wtime() - t0)
        self%fill_profile%match_tiles = self%fill_profile%match_tiles + int(batch%ntiles, int64)
        nmin   = min(MIN_STOCH_FINE_REFS, self%nrefs)
        nbound = nfull
        if( l_walk .and. .not. l_shc ) nbound = max(2, min(nfull, nint(real(nfull) * (1. - extremal_decay(self%p_ptr%extr_iter,&
            &self%p_ptr%extr_lim)))))
        beta = min(1., self%p_ptr%prob_beta)
        if( l_walk )then
            allocate(order(nfull,nteam), kept(self%nrefs+1,nteam))
        else
            allocate(fitted(self%nrefs,nteam))
        endif
        l_short = .false.
        !$omp parallel do default(shared) private(i,j,k,l,ri,ithr,prev_state,prev_proj,iprev,nkept,l_stop,lowest,best)&
        !$omp proc_bind(close) schedule(static) reduction(.or.:l_short)
        do j = 1, np
            ithr = omp_get_thread_num() + 1
            i    = i_first + batch%order(j) - 1
            if( l_walk )then
                call get_particle_context(self, self%pinds(i), o_thr(ithr), prev_state, prev_proj)
                iprev = 0
                if( prev_state >= 1 .and. prev_state <= self%p_ptr%nstates .and. prev_proj >= 1 .and. prev_proj <= self%p_ptr%nspace )&
                    &iprev = (prev_state - 1) * self%p_ptr%nspace + prev_proj
                call keyed_candidate_order(self%rnd_scope, self%pinds(i), nfull, iprev, order(:,ithr))
                ! a particle never searched has no pose to beat: every reference
                l_stop = l_shc
                if( l_stop ) l_stop = self%b_ptr%spproj_field%has_been_searched(self%pinds(i))
                ! without a scored current pose the first of enough references is accepted
                lowest = huge(lowest)
                ri     = 0
                if( iprev > 0 ) ri = self%full_to_compact_ref(iprev)
                if( ri > 0 ) lowest = batch%lows(ri,j)
                call walk(order(:,ithr), iprev, l_stop, lowest, batch%dists(:,j), kept(:,ithr), nkept)
                if( nkept < nmin ) l_short = .true.
                do k = 1, nkept
                    ri = kept(k,ithr)
                    call self%candidate_buffers(ithr)%append(i, prob_candidate(iref=batch%irefs(ri), inpl=batch%irots(ri,j),&
                        &dist=batch%dists(ri,j)))
                enddo
                cycle
            endif
            if( l_view )then
                ! the state of the least drawn row, for the readout of the states the view solves change
                self%view_grid_state(i) = self%ref_state(minloc(batch%dists(:,j), dim=1))
                if( .not. (self%temps(i) > 0.) .or. .not. ieee_is_finite(self%temps(i)) ) cycle
            endif
            fitted(:,ithr) = .false.
            best = minval(batch%dists(:,j))
            do l = 1, ncap
                if( nint(batch%pairs(PFTC_PAIR_REF,l,j)) >= 1 ) best = min(best, batch%pairs(PFTC_PAIR_LOSS,l,j))
            enddo
            do l = 1, ncap
                ri = nint(batch%pairs(PFTC_PAIR_REF,l,j))
                if( ri < 1 .or. ri > self%nrefs ) cycle
                ! the view solve starts from a refined pair whatever its row drew; a candidate must beat its row
                if( .not. l_view .and. .not. (batch%pairs(PFTC_PAIR_LOSS,l,j) < batch%dists(ri,j)) ) cycle
                fitted(ri,ithr) = .true.
                call self%candidate_buffers(ithr)%append(i, prob_candidate(iref=batch%irefs(ri), inpl=nint(batch%pairs(PFTC_PAIR_ROT,l,j)),&
                    &dist=batch%pairs(PFTC_PAIR_LOSS,l,j), x=batch%pairs(PFTC_PAIR_X,l,j), y=batch%pairs(PFTC_PAIR_Y,l,j), has_sh=.true.,&
                    &sdev=batch%pairs(PFTC_PAIR_WIDTH,l,j)))
            enddo
            if( l_view ) cycle
            do ri = 1, self%nrefs
                if( fitted(ri,ithr) ) cycle
                if( .not. (beta * self%temps(i) * (batch%dists(ri,j) - best) <= NEIGH_MATCH_ROW_CUT) ) cycle
                call self%candidate_buffers(ithr)%append(i, prob_candidate(iref=batch%irefs(ri), inpl=batch%irots(ri,j),&
                    &dist=batch%dists(ri,j)))
            enddo
        enddo
        !$omp end parallel do
        do ithr = 1, nteam
            call o_thr(ithr)%kill
        enddo
        if( l_short ) THROW_HARD('direct stochastic neighborhood search did not meet the minimum active-reference count')
        self%fill_profile%wall_region = self%fill_profile%wall_region + (omp_get_wtime() - t0)
        self%fill_profile%nthr        = nthr_glob
        self%fill_profile%nrots       = self%seed_nrots
        self%fill_profile%nptcls      = self%fill_profile%nptcls  + int(np, int64)
        self%fill_profile%nscored     = self%fill_profile%nscored + int(np, int64) * int(self%nrefs, int64)
        deallocate(batch, kinds, priors, o_thr)

    contains

        ! the references a walk in this order keeps: up to the first below the current pose's least loss once the
        ! least number is kept (the stochastic bound ends the others), and the current pose's where the walk did not
        ! pass it
        subroutine walk( ord, iprev_loc, l_stop_loc, limit, d, list, nlist )
            integer, intent(in)    :: ord(:), iprev_loc
            logical, intent(in)    :: l_stop_loc
            real,    intent(in)    :: limit, d(:)
            integer, intent(inout) :: list(:)
            integer, intent(out)   :: nlist
            integer :: is, ir
            logical :: l_prev
            nlist  = 0
            l_prev = .false.
            do is = 1, nfull
                if( .not. l_shc .and. is > nbound .and. nlist >= nmin ) exit
                if( ord(is) < 1 .or. ord(is) > nfull ) cycle
                ir = self%full_to_compact_ref(ord(is))
                if( ir < 1 ) cycle
                nlist       = nlist + 1
                list(nlist) = ir
                if( ord(is) == iprev_loc ) l_prev = .true.
                if( l_stop_loc .and. nlist >= nmin .and. d(ir) < limit ) exit
            enddo
            if( iprev_loc < 1 .or. l_prev ) return
            ir = self%full_to_compact_ref(iprev_loc)
            if( ir < 1 ) return
            nlist       = nlist + 1
            list(nlist) = ir
        end subroutine walk

    end subroutine fill_tab_match_range

    ! The cone mode's members: the table's references whose direction lies within cone degrees of the orientation
    ! o_prev under the point group, with l_mirror also of its antipode (the mirror view); cells out of reach are
    ! skipped. An empty cone without the mirror takes, under a local bound, the nearest direction of every state
    subroutine cone_members( self, o_prev, cone, l_mirror, l_in )
        class(eul_prob_tab_neigh), intent(in)  :: self
        type(ori),                 intent(in)  :: o_prev
        real,                      intent(in)  :: cone
        logical,                   intent(in)  :: l_mirror
        logical,                   intent(out) :: l_in(self%nrefs)
        logical :: l_reach(size(self%b_ptr%subspace_inds))
        integer :: si, istate, ri, isub, near_ref(1), nnear, nsubs
        real    :: euls_seed(3), euls_mirr(3), near_euler(3,1)
        nsubs     = size(self%b_ptr%subspace_inds)
        l_in      = .false.
        euls_seed = o_prev%get_euler()
        euls_mirr = euls_seed
        if( l_mirror ) call euler_mirror(euls_seed, euls_mirr)
        call cone_reachable_cells(self%b_ptr%eulspace, self%b_ptr%pgrpsyms, self%b_ptr%subspace_inds, &
            &self%cell_radius, euls_seed, euls_mirr, l_mirror, cone, l_reach)
        do si = 1,self%nstates
            istate = self%ssinds(si)
            do ri = 1,self%nrefs
                if( self%ref_state(ri) /= istate ) cycle
                isub = self%b_ptr%subspace_full2sub_map(self%ref_proj(ri))
                if( isub >= 1 .and. isub <= nsubs )then
                    if( .not. l_reach(isub) ) cycle
                endif
                if( cone_view_dist(self%b_ptr%pgrpsyms, euls_seed, euls_mirr, l_mirror, &
                    &self%b_ptr%eulspace%get_euler(self%ref_proj(ri))) > cone ) cycle
                l_in(ri) = .true.
            enddo
        enddo
        if( any(l_in) .or. l_mirror .or. .not. (self%p_ptr%local_ang_bound >= 0.) ) return
        call nearest_cone_views(self%b_ptr%eulspace, self%b_ptr%pgrpsyms, euls_seed, cone, .false., &
            &1, near_ref, near_euler, nnear, nearest_if_empty=.true.)
        if( nnear /= 1 ) return
        do si = 1,self%nstates
            l_in((si-1)*self%p_ptr%nspace + near_ref(1)) = .true.
        enddo
    end subroutine cone_members

    ! Solve one proposal per active state on the prepared batch, using the particle's own half-map: the seed is one
    ! keyed draw among the state's up to topk seeds. With the view cost's device the batch's solves run as lanes:
    ! begun by the team, evaluated together round by round on the device, ended by the team.
    subroutine fill_batch_views( self, i_first, i_last )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i_first, i_last
        class(strategy3D_srch), allocatable :: srch(:)
        type(pftc_view_lane),   allocatable :: lanes(:,:)
        integer,                allocatable :: refs(:,:)
        real,                   allocatable :: seeds(:,:,:), losses(:,:,:)
        type(strategy3D_spec) :: spec
        integer               :: i, iptcl, ithr, nteam, kcap, cap, k, nseed, inpl, si, slot
        real                  :: seed(3), cone, corr, sh(2), coord, refined_coord
        logical               :: valid_coord, mirror, geom, l_lanes, started
        real(dp)              :: t0, temp, sigma2
        real(dp)              :: t_particle, thread_seconds, power
        if( .not. self%l_model_set ) THROW_HARD('continuous view fill requires the iteration model')
        kcap = min(self%p_ptr%topk, self%p_ptr%nspace)
        cap = kcap * self%nstates
        geom = self%p_ptr%prob_neigh_mode == 'geom'
        nteam = omp_get_max_threads()
        call kill_batch_views(self)
        allocate(self%view_solves(cap,i_first:i_last))
        allocate(self%view_refs(cap,i_first:i_last), self%view_inpls(cap,i_first:i_last), self%view_pick(i_first:i_last), source=0)
        allocate(self%view_coords(cap,i_first:i_last), self%view_shifts(2,cap,i_first:i_last), source=0.)
        allocate(self%view_sdev(cap,i_first:i_last), source=-1.)
        allocate(srch(nteam), refs(kcap,nteam), seeds(3,kcap,nteam), losses(kcap,self%nstates,nteam))
        do ithr = 1,nteam
            call srch(ithr)%new(self%p_ptr, spec, self%b_ptr)
            srch(ithr)%ithr = ithr
        enddo
        t0 = omp_get_wtime()
        ! the device takes the batch's particles; a refusal leaves the host's solves
        if( cap > 0 ) call self%b_ptr%pcont%load_device_ptcls(self%pinds(i_first:i_last))
        l_lanes = self%b_ptr%pcont%on_device()
        if( l_lanes ) allocate(lanes(cap,i_first:i_last))
        thread_seconds = 0.d0
        !$omp parallel do default(shared) schedule(dynamic) proc_bind(close) reduction(+:thread_seconds) private(t_particle,power) &
        !$omp private(i,iptcl,ithr,k,si,slot,nseed,inpl,seed,cone,corr,sh,coord,refined_coord,valid_coord,mirror,temp,sigma2,started)
        do i = i_first,i_last
            iptcl = self%pinds(i)
            if( self%b_ptr%spproj_field%get_state(iptcl) <= 0 .or. cap == 0 ) cycle
            ithr = omp_get_thread_num() + 1
            power = self%b_ptr%pftc%wsqsum_ptcl_now(iptcl)
            temp = real(posterior_temperature(power, self%b_ptr%pftc%get_pftsz()),dp)
            self%temps(i) = real(temp)
            ! The normalized section residual divides by the particle power.
            if( .not. (temp > 0.d0) .or. .not. ieee_is_finite(temp) )then
                self%temps(i) = 0.
                cycle
            endif
            t_particle = omp_get_wtime()
            if( geom )then
                seed = self%b_ptr%spproj_field%get_euler(iptcl)
                cone = self%b_ptr%spproj_field%get(iptcl, 'cone')
                mirror = cone > 0.
                if( .not. mirror ) cone = self%p_ptr%athres_cont
                call nearest_cone_views(self%b_ptr%eulspace, self%b_ptr%pgrpsyms, seed, cone, mirror, &
                    &kcap, refs(:,ithr), seeds(:,:,ithr), nseed, nearest_if_empty=.not.mirror)
                do si = 1,self%nstates
                    do k = 1,nseed
                        slot = (si-1)*kcap + k
                        self%view_refs(slot,i) = (self%ssinds(si)-1)*self%p_ptr%nspace + refs(k,ithr)
                        self%view_coords(slot,i) = 1. + modulo(360. - seeds(3,k,ithr), 360.) / self%b_ptr%pftc%get_dang()
                        self%view_inpls(slot,i) = self%b_ptr%pftc%get_roind(360. - seeds(3,k,ithr))
                    enddo
                enddo
                ! no image score ranks a cone's directions: the draw among them is uniform
                losses(:,:,ithr) = PFTC_DIST_INVALID
                losses(:nseed,:,ithr) = 0.
            else
                call select_state_view_seeds(self, i, kcap, losses(:,:,ithr))
            endif
            call draw_state_view_seeds(self, i, kcap, losses(:,:,ithr), self%p_ptr%prob_beta * real(temp))
            srch(ithr)%iptcl = iptcl
            sigma2 = real(self%sigma2_prior_model,dp)
            if( self%p_ptr%l_centring ) sigma2 = (real(self%p_ptr%shift_sigma,dp) / real(self%p_ptr%smpd,dp))**2
            if( sigma2 > 0.d0 ) call srch(ithr)%view_optimizer%set_shift_prior(real(sigma2), real(temp))
            do k = 1,cap
                if( self%view_refs(k,i) == 0 ) cycle
                coord = self%view_coords(k,i)
                inpl = self%view_inpls(k,i)
                corr = 0.
                sh = self%view_shifts(:,k,i)
                if( l_lanes )then
                    ! a candidate without a solve is final here; the others keep their seed until their lane ends
                    call srch(ithr)%begin_view_lane(lanes(k,i), self%view_refs(k,i), inpl, corr, sh, &
                        &refined_coord, valid_coord, self%view_solves(k,i), coord, started)
                    if( .not. started ) self%view_coords(k,i) = refined_coord
                    cycle
                endif
                call srch(ithr)%refine_extra_pose_continuously(self%view_refs(k,i), inpl, corr, sh, &
                    &refined_coord, valid_coord, self%view_solves(k,i), seed_coord=coord)
                self%view_inpls(k,i) = inpl
                self%view_coords(k,i) = refined_coord
                self%view_shifts(:,k,i) = sh
            enddo
            thread_seconds = thread_seconds + (omp_get_wtime() - t_particle)
        enddo
        !$omp end parallel do
        if( l_lanes )then
            call solve_view_lanes(self, lanes)
            !$omp parallel do default(shared) schedule(static) proc_bind(close) reduction(+:thread_seconds) private(t_particle) &
            !$omp private(i,ithr,k,inpl,corr,sh,coord,refined_coord,valid_coord)
            do i = i_first,i_last
                ithr = omp_get_thread_num() + 1
                t_particle = omp_get_wtime()
                do k = 1,cap
                    if( .not. lanes(k,i)%has_solve() ) cycle
                    coord = self%view_coords(k,i)
                    inpl  = self%view_inpls(k,i)
                    corr  = 0.
                    sh    = self%view_shifts(:,k,i)
                    call srch(ithr)%finish_view_lane(lanes(k,i), inpl, corr, sh, refined_coord, valid_coord, &
                        &self%view_solves(k,i), coord)
                    self%view_inpls(k,i) = inpl
                    self%view_coords(k,i) = refined_coord
                    self%view_shifts(:,k,i) = sh
                enddo
                thread_seconds = thread_seconds + (omp_get_wtime() - t_particle)
            enddo
            !$omp end parallel do
            deallocate(lanes)
        endif
        self%fill_profile%view_improved = self%fill_profile%view_improved + count(self%view_solves%committed,kind=int64)
        self%fill_profile%view_wall = self%fill_profile%view_wall + (omp_get_wtime() - t0)
        self%fill_profile%view_thread_seconds = self%fill_profile%view_thread_seconds + thread_seconds
        do ithr = 1,nteam
            call srch(ithr)%kill
        enddo
    end subroutine fill_batch_views

    ! The lanes' solves. The view calculator's device runs them whole, its rounds queued on the device. Where it
    ! does not, they go round by round: every lane that waits for terms is evaluated in one call of the calculator
    ! (its team, once the device failed) and moves to its next point or its end
    subroutine solve_view_lanes( self, lanes )
        class(eul_prob_tab_neigh), intent(inout) :: self
        type(pftc_view_lane),      intent(inout) :: lanes(:,:)
        integer,  allocatable :: live(:,:), iptcls(:), states(:), nevals(:)
        real(dp), allocatable :: rrefs(:,:,:), x(:,:), f(:), g(:,:), curv(:,:,:)
        real(dp), allocatable :: x0(:,:), lower(:,:), upper(:,:), prior_w(:), opts(:,:), initial(:)
        logical,  allocatable :: seeded(:)
        real(dp) :: t0
        integer  :: n, j, k, i, nmax, maxits, nrounds
        logical  :: l_done
        nmax = size(lanes)
        if( nmax == 0 ) return
        allocate(live(2,nmax), iptcls(nmax), states(nmax), rrefs(3,3,nmax), x(5,nmax), f(nmax), g(5,nmax), curv(5,5,nmax))
        n = 0
        do i = 1, size(lanes,2)
            do k = 1, size(lanes,1)
                if( .not. lanes(k,i)%is_live() ) cycle
                n = n + 1
                live(:,n) = [k, i]
            enddo
        enddo
        if( n == 0 ) return
        allocate(x0(5,n), lower(5,n), upper(5,n), prior_w(n), opts(4,n), initial(n), nevals(n), seeded(n))
        do j = 1, n
            call lanes(live(1,j),live(2,j))%get_entry(iptcls(j), states(j), rrefs(:,:,j), x(:,j))
            call lanes(live(1,j),live(2,j))%get_start(x0(:,j), lower(:,j), upper(:,j), prior_w(j), maxits, opts(2,j), &
                &opts(3,j), opts(4,j))
            opts(1,j) = real(maxits, dp)
        enddo
        t0 = omp_get_wtime()
        call self%b_ptr%pcont%solve_many(n, iptcls, states, rrefs, x0, lower, upper, prior_w, opts, x, f, initial, nevals, &
            &seeded, nrounds, l_done)
        if( l_done )then
            self%fill_profile%view_eval_wall = self%fill_profile%view_eval_wall + (omp_get_wtime() - t0)
            self%fill_profile%view_rounds    = self%fill_profile%view_rounds + int(nrounds, int64)
            do j = 1, n
                call lanes(live(1,j),live(2,j))%take_solution(x(:,j), f(j), nevals(j), initial(j), seeded(j))
            enddo
            return
        endif
        do
            n = 0
            do i = 1, size(lanes,2)
                do k = 1, size(lanes,1)
                    if( .not. lanes(k,i)%is_live() ) cycle
                    n = n + 1
                    live(:,n) = [k, i]
                enddo
            enddo
            if( n == 0 ) exit
            !$omp parallel do default(shared) private(j) schedule(static) proc_bind(close)
            do j = 1, n
                call lanes(live(1,j),live(2,j))%get_entry(iptcls(j), states(j), rrefs(:,:,j), x(:,j))
            enddo
            !$omp end parallel do
            t0 = omp_get_wtime()
            call self%b_ptr%pcont%eval_many(n, iptcls, states, rrefs, x, f, g, curv)
            self%fill_profile%view_eval_wall = self%fill_profile%view_eval_wall + (omp_get_wtime() - t0)
            self%fill_profile%view_rounds    = self%fill_profile%view_rounds + 1_int64
            !$omp parallel do default(shared) private(j) schedule(static) proc_bind(close)
            do j = 1, n
                call lanes(live(1,j),live(2,j))%supply(f(j), g(:,j), curv(:,:,j))
            enddo
            !$omp end parallel do
        enddo
    end subroutine solve_view_lanes

    ! Rank the image-scored candidates separately in each state's contiguous block of solve slots.
    subroutine select_state_view_seeds( self, i, kcap, losses )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i, kcap
        real,                      intent(out)   :: losses(kcap,self%nstates)
        type(prob_candidate) :: cand
        integer              :: pos, ri, si, worst, slot
        losses = PFTC_DIST_INVALID
        do pos = int(self%candidate_store%offsets(i)),int(self%candidate_store%offsets(i+1))-1
            cand = self%candidate_store%candidates(pos)
            if( self%p_ptr%l_doshift .and. .not. cand%has_sh ) cycle
            if( cand%inpl <= 0 ) cycle
            ri = self%full_to_compact_ref(cand%iref)
            if( ri == 0 ) cycle
            si = (ri-1)/self%p_ptr%nspace + 1
            worst = maxloc(losses(:,si), dim=1)
            if( .not. (cand%dist < losses(worst,si)) ) cycle
            losses(worst,si) = cand%dist
            slot = (si-1)*kcap + worst
            self%view_refs(slot,i) = cand%iref
            self%view_inpls(slot,i) = cand%inpl
            self%view_coords(slot,i) = real(cand%inpl)
            self%view_shifts(:,slot,i) = [cand%x,cand%y]
            self%view_sdev(slot,i) = cand%sdev
        enddo
    end subroutine select_state_view_seeds

    ! One keyed draw per state among its seeds, from the posterior of their losses at temperature temp (equal
    ! losses draw uniformly). Every state draws with the particle's one variate over its seeds ranked by loss
    ! (ties in slot order): states whose seeds rank alike start from seeds of the same rank, so the state draw
    ! that follows weighs the states rather than the luck of independent seed draws. Each state's own seed law
    ! is unchanged. The seeds not drawn are cleared, so each state gets one solve.
    subroutine draw_state_view_seeds( self, i, kcap, losses, temp )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i, kcap
        real,                      intent(in)    :: losses(kcap,self%nstates), temp
        real     :: w(kcap), dist
        real(dp) :: u
        integer  :: si, k, j, which, order(kcap), tmp
        ! ordinal 1: the assignment's draw over the states takes ordinal 0 of the family
        u = rnd_keyed(rnd_draw_key(self%rnd_scope, self%pinds(i), RND_FAM_ASSIGN, ordinal=1))
        do si = 1,self%nstates
            ! a stable insertion sort of the state's (at most topk) slots by loss
            order = [(k, k=1,kcap)]
            do k = 2,kcap
                do j = k,2,-1
                    if( .not. (losses(order(j),si) < losses(order(j-1),si)) ) exit
                    tmp        = order(j)
                    order(j)   = order(j-1)
                    order(j-1) = tmp
                enddo
            enddo
            call draw_posterior_row(kcap, losses(order,si), temp, w, u, which, dist)
            if( which > 0 ) which = order(which)
            do k = 1,kcap
                if( k /= which ) self%view_refs((si-1)*kcap + k,i) = 0
            enddo
        enddo
    end subroutine draw_state_view_seeds

    subroutine kill_batch_views( self )
        class(eul_prob_tab_neigh), intent(inout) :: self
        if( allocated(self%view_solves) ) deallocate(self%view_solves, self%view_refs, self%view_inpls, &
            &self%view_pick, self%view_coords, self%view_shifts, self%view_sdev)
    end subroutine kill_batch_views

    ! STOCHASTIC NEIGHBORHOOD BRANCH

    subroutine fill_tab_stoch_range( self, i_first, i_last )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i_first, i_last
        type(pftc_shsrch_grad), target      :: grad_shsrch_obj(nthr_glob)
        type(pftc_shsrch_grad), target      :: grad_shsrch_disk(nthr_glob) ! the disk's (shift_sigma > 0)
        integer,                allocatable :: direct_srch_order(:,:)
        real,                   allocatable :: corrs_inpl(:,:)
        complex(sp),            allocatable :: seed_bank(:,:,:)            ! per thread: the seed-shifted particle memo
        type(eval_ws)  :: eval_work
        integer        :: i, ithr, max_refs_to_refine, nfull_refs
        real           :: sigma2_prior ! the shift prior's variance per axis (shift_prior=yes)
        integer        :: iptcl, i_from, i_to, nrots
        real           :: lims(2,2), lims_init(2,2), shift_seed(3)
        logical        :: l_shc_neigh, l_snhc_neigh, l_seed_sh_first, l_bank(nthr_glob), l_map
        real(dp)       :: ts_seed(nthr_glob), ts_score(nthr_glob), ts_refine(nthr_glob), t_region
        real(dp)       :: prior_w
        real           :: step_win, step_disk, lims_disk(2,2)
        integer        :: k_joint_inpl_screen
        integer(int64) :: nscored(nthr_glob), nbank(nthr_glob)
        nrots = self%b_ptr%pftc%get_nrots()
        self%seed_nrots = nrots
        l_shc_neigh     = (trim(self%p_ptr%prob_neigh_mode) == 'shc')
        l_snhc_neigh    = (trim(self%p_ptr%prob_neigh_mode) == 'snhc')
        ! under the polar shift map's key the window map initialises every refinement and there is no seed
        l_map           = self%p_ptr%l_centring
        l_seed_sh_first = self%p_ptr%l_doshift .and. l_shc_neigh .and. .not. l_map
        prior_w         = 0.d0
        k_joint_inpl_screen         = 0
        step_win        = 0.
        step_disk       = 0.
        i_from = max(1, i_first)
        i_to   = min(self%nptcls, i_last)
        if( i_to < i_from ) return
        ts_seed   = 0.d0
        ts_score  = 0.d0
        ts_refine = 0.d0
        nscored   = 0_int64
        nbank     = 0_int64
        l_bank    = .false.
        sigma2_prior = 0.
        if( .not. self%l_model_set ) THROW_HARD('the iteration model is set by the caller before the fill (set_iteration_model); eul_prob_tab_neigh%fill_tab_range')
        ! the keyed draws of this fill: the candidate order per particle and the in-plane draw per scored reference
        self%rnd_scope = prob_rnd_scope(self%p_ptr%which_iter, .false.)
        call self%b_ptr%pftc%set_rnd_scope(self%rnd_scope)
        call alloc_seed_bank(self, seed_bank)
        nfull_refs = self%p_ptr%nstates * self%p_ptr%nspace
        allocate(corrs_inpl(nrots,nthr_glob))
        max_refs_to_refine = max(1, self%p_ptr%npeaks_inpl)
        call eval_work%init_eval_stoch_ws(self, max_refs_to_refine)
        allocate(direct_srch_order(nfull_refs,nthr_glob))
        t_region = omp_get_wtime()
        if( self%p_ptr%l_doshift )then
            lims(:,1)      = -self%p_ptr%trs
            lims(:,2)      =  self%p_ptr%trs
            lims_init(:,1) = -SHC_INPL_TRSHWDTH
            lims_init(:,2) =  SHC_INPL_TRSHWDTH
            do ithr = 1,nthr_glob
                call grad_shsrch_obj(ithr)%new_alternating(self%b_ptr, lims, lims_init=lims_init, &
                    &maxits=self%p_ptr%maxits_sh, coarse_init=.true.)
            end do
            ! the shift prior's width of the iteration (set per particle below)
            if( self%p_ptr%l_shift_prior ) sigma2_prior = self%sigma2_prior_model
            if( l_map )then
                call setup_shiftmap_neigh(self, prior_w, k_joint_inpl_screen, step_win, step_disk)
                ! the disk's own search objects: the refinement box clamps to the object's limits
                lims_disk(:,1) = -disk_radius_px(self%p_ptr%shift_sigma, self%p_ptr%smpd, self%p_ptr%box)
                lims_disk(:,2) = -lims_disk(:,1)
                do ithr = 1,nthr_glob
                    call grad_shsrch_disk(ithr)%new_alternating(self%b_ptr, lims_disk, lims_init=lims_init, &
                        &maxits=self%p_ptr%maxits_sh, coarse_init=.true.)
                end do
            endif
            ! dynamic: particles differ in cost (stopping rule, shift searches); each is processed
            ! whole by one thread with its own search object; its draws are keyed on the particle
            !$omp parallel do default(shared) private(i,iptcl,ithr,shift_seed)&
            !$omp proc_bind(close) schedule(dynamic)
            do i = i_from, i_to
                iptcl = self%pinds(i)
                ithr  = omp_get_thread_num() + 1
                call process_particle_stoch(i, iptcl, ithr, .true., shift_seed)
                self%seed_shifts(:,i) = shift_seed(2:3)
                self%seed_has_sh(i)   = l_seed_sh_first
            enddo
            !$omp end parallel do
        else
            !$omp parallel do default(shared) private(i,iptcl,ithr,shift_seed)&
            !$omp proc_bind(close) schedule(dynamic)
            do i = i_from, i_to
                iptcl = self%pinds(i)
                ithr  = omp_get_thread_num() + 1
                shift_seed = 0.
                call process_particle_stoch(i, iptcl, ithr, .false., shift_seed)
            enddo
            !$omp end parallel do
        endif
        call record_neigh_fill_profile(self, grad_shsrch_obj, omp_get_wtime() - t_region, ts_seed, ts_score, ts_refine,&
            &nscored, nbank, i_to - i_from + 1, grad_disk=grad_shsrch_disk)
        ! cleanup
        call eval_work%dealloc_eval_ws
        do ithr = 1,nthr_glob
            call grad_shsrch_obj(ithr)%kill
            if( l_map ) call grad_shsrch_disk(ithr)%kill
        end do
        deallocate(direct_srch_order)
        deallocate(corrs_inpl, seed_bank)

    contains

        ! One particle evaluation in the stochastic path
        subroutine process_particle_stoch(i_loc, iptcl_loc, ithr_loc, l_with_shift, shift_seed)
            integer, intent(in)    :: i_loc, iptcl_loc, ithr_loc
            logical, intent(in)    :: l_with_shift
            real,    intent(inout) :: shift_seed(3)
            type(ori) :: o_prev
            integer   :: prev_state_loc, prev_proj_loc, neval_loc
            real(dp)  :: t0
            logical   :: l_disk, l_prior
            real      :: shsig
            call get_particle_context(self, iptcl_loc, o_prev, prev_state_loc, prev_proj_loc)
            l_disk  = .false.
            l_prior = .false.
            if( l_map )then
                shsig   = self%b_ptr%spproj_field%get(iptcl_loc, 'shsig')
                l_disk  = shift_needs_disk(shsig, self%p_ptr%trs)
                l_prior = shsig < 0.
            endif
            t0 = omp_get_wtime()
            if( self%p_ptr%l_shift_prior .and. l_with_shift ) call grad_shsrch_obj(ithr_loc)%set_shift_prior(sigma2_prior,&
                &posterior_temperature(self%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), self%b_ptr%pftc%get_pftsz()))
            call estimate_shift_seed(self, grad_shsrch_obj, ithr_loc, iptcl_loc, prev_state_loc, prev_proj_loc, o_prev,&
                &l_seed_sh_first, shift_seed)
            call memoize_seed_bank(self, iptcl_loc, shift_seed, seed_bank(:,:,ithr_loc), l_bank(ithr_loc), nbank(ithr_loc))
            self%temps(i_loc) = posterior_temperature(self%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), self%b_ptr%pftc%get_pftsz())
            ts_seed(ithr_loc) = ts_seed(ithr_loc) + (omp_get_wtime() - t0)
            t0 = omp_get_wtime()
            call evaluate_direct_stochastic_refs(i_loc, ithr_loc, iptcl_loc, prev_state_loc, prev_proj_loc,&
                &shift_seed, l_with_shift, neval_loc)
            ts_score(ithr_loc) = ts_score(ithr_loc) + (omp_get_wtime() - t0)
            nscored(ithr_loc)  = nscored(ithr_loc) + int(neval_loc, int64)
            if( l_with_shift )then
                t0 = omp_get_wtime()
                call refine_best_neighbors(self, eval_work, grad_shsrch_obj, l_seed_sh_first, max_refs_to_refine,&
                    &i_loc, ithr_loc, iptcl_loc, shift_seed, neval_loc, l_map, k_joint_inpl_screen, step_win, step_disk, l_disk,&
                    &l_prior, grad_shsrch_disk, prior_w)
                ts_refine(ithr_loc) = ts_refine(ithr_loc) + (omp_get_wtime() - t0)
            endif
            call o_prev%kill
        end subroutine process_particle_stoch

        ! Scores references drawn in random order
        subroutine evaluate_direct_stochastic_refs(i_loc, ithr_loc, iptcl_loc, prev_state_loc, prev_proj_loc,&
            &shift_seed, l_with_shift, neval_loc)
            integer, intent(in)  :: i_loc, ithr_loc, iptcl_loc, prev_state_loc, prev_proj_loc
            real,    intent(in)  :: shift_seed(3)
            logical, intent(in)  :: l_with_shift
            integer, intent(out) :: neval_loc
            integer :: full_ref_loc, prev_full_ref_loc, isample, ri_loc, irot_loc
            integer :: nrefs_bound, nmin_refs
            real    :: dist_loc, corr_loc, prev_corr_loc, neigh_frac, dmin_loc
            logical :: l_greedy_first, l_prev_scored
            neval_loc     = 0
            l_prev_scored = .false.
            prev_full_ref_loc = 0
            if( prev_state_loc >= 1 .and. prev_state_loc <= self%p_ptr%nstates .and.&
                &prev_proj_loc >= 1 .and. prev_proj_loc <= self%p_ptr%nspace )then
                prev_full_ref_loc = (prev_state_loc - 1) * self%p_ptr%nspace + prev_proj_loc
            endif
            ! the candidate order: the previous reference last, the others keyed on the particle
            call keyed_candidate_order(self%rnd_scope, iptcl_loc, nfull_refs, prev_full_ref_loc, direct_srch_order(:,ithr_loc))
            ! has_been_searched counts the random start orientation as a search, so no solve3D particle takes the
            ! dense first pass: the sticky subset climbs from its random start and is searched at every shc iteration.
            ! A policy that adds particles during the shc stages needs its own first-pass rule.
            l_greedy_first = l_shc_neigh .and. (.not. self%b_ptr%spproj_field%has_been_searched(iptcl_loc))
            nrefs_bound    = nfull_refs
            if( self%nrefs < 1 ) THROW_HARD('direct stochastic neighborhood search has no active references')
            nmin_refs      = min(MIN_STOCH_FINE_REFS,self%nrefs)
            if( l_snhc_neigh )then
                neigh_frac  = extremal_decay(self%p_ptr%extr_iter, self%p_ptr%extr_lim)
                nrefs_bound = max(2, min(nfull_refs, nint(real(nfull_refs) * (1. - neigh_frac))))
            endif
            prev_corr_loc = -huge(1.0)
            if( (l_shc_neigh .and. (.not. l_greedy_first)) )then
                call calc_previous_corr(ithr_loc, iptcl_loc, prev_full_ref_loc, prev_corr_loc)
            endif
            do isample = 1,nfull_refs
                ! SNHC may leave its stochastic neighbourhood only after the
                ! particle has the minimum number of active fine candidates.
                if( l_snhc_neigh .and. isample > nrefs_bound .and. neval_loc >= nmin_refs ) exit
                full_ref_loc = direct_srch_order(isample,ithr_loc)
                if( full_ref_loc < 1 .or. full_ref_loc > size(eval_work%fullref_to_sparse_ref) ) cycle
                ri_loc = eval_work%fullref_to_sparse_ref(full_ref_loc)
                if( ri_loc < 1 ) cycle
                call score_direct_ref(full_ref_loc, ithr_loc, iptcl_loc, shift_seed, l_with_shift, dist_loc, corr_loc, irot_loc,&
                    &dmin_loc)
                call record_sparse_eval(self, i_loc, ithr_loc, ri_loc, dist_loc, irot_loc, 0., 0., .false.)
                neval_loc = neval_loc + 1
                eval_work%evaluated_ref_ids(neval_loc,ithr_loc)   = ri_loc
                eval_work%evaluated_ref_dists(neval_loc,ithr_loc) = dist_loc
                eval_work%evaluated_ref_dmins(neval_loc,ithr_loc) = dmin_loc
                if( full_ref_loc == prev_full_ref_loc ) l_prev_scored = .true.
                ! SHC acceptance is likewise deferred until the candidate
                ! floor has been established for this sampled particle.
                if( l_shc_neigh .and. (.not. l_greedy_first) .and. corr_loc > prev_corr_loc .and. &
                    &neval_loc >= nmin_refs ) exit
            enddo
            if( neval_loc < nmin_refs )then
                THROW_HARD('direct stochastic neighborhood search did not meet the minimum active-reference count')
            endif
            ! the current pose is a candidate: the posterior draw over the store is then an acceptance step over
            ! the proposals and the incumbent, not a forced move (the stop rule above leaves a set of references
            ! worse than the current pose plus the one that beat it; 2026-10-24)
            if( prev_full_ref_loc > 0 .and. .not. l_prev_scored )then
                ri_loc = eval_work%fullref_to_sparse_ref(prev_full_ref_loc)
                if( ri_loc > 0 )then
                    call score_direct_ref(prev_full_ref_loc, ithr_loc, iptcl_loc, shift_seed, l_with_shift,&
                        &dist_loc, corr_loc, irot_loc, dmin_loc)
                    call record_sparse_eval(self, i_loc, ithr_loc, ri_loc, dist_loc, irot_loc, 0., 0., .false.)
                    neval_loc = neval_loc + 1
                    eval_work%evaluated_ref_ids(neval_loc,ithr_loc)   = ri_loc
                    eval_work%evaluated_ref_dists(neval_loc,ithr_loc) = dist_loc
                    eval_work%evaluated_ref_dmins(neval_loc,ithr_loc) = dmin_loc
                endif
            endif
        end subroutine evaluate_direct_stochastic_refs

        ! Computes the maximum correlation of the previous orientation without shift
        subroutine calc_previous_corr(ithr_loc, iptcl_loc, prev_full_ref_loc, prev_corr_loc)
            integer, intent(in)  :: ithr_loc, iptcl_loc, prev_full_ref_loc
            real,    intent(out) :: prev_corr_loc
            prev_corr_loc = -huge(1.0)
            if( prev_full_ref_loc < 1 .or. prev_full_ref_loc > size(eval_work%fullref_to_sparse_ref) ) return
            if( eval_work%fullref_to_sparse_ref(prev_full_ref_loc) < 1 ) return
            call self%b_ptr%pftc%gen_objfun_vals(prev_full_ref_loc, iptcl_loc, [0.,0.], corrs_inpl(:,ithr_loc))
            prev_corr_loc = max(0., maxval(corrs_inpl(:,ithr_loc)))
        end subroutine calc_previous_corr

        ! Scores a single reference at the seed shift
        subroutine score_direct_ref(full_ref_loc, ithr_loc, iptcl_loc, shift_seed_loc, l_with_shift, dist_loc, corr_loc,&
            &irot_loc, dmin_loc)
            integer, intent(in)  :: full_ref_loc, ithr_loc, iptcl_loc
            real,    intent(in)  :: shift_seed_loc(3)
            logical, intent(in)  :: l_with_shift
            real,    intent(out) :: dist_loc, corr_loc, dmin_loc
            integer, intent(out) :: irot_loc
            real :: sh_loc(2)
            sh_loc = 0.
            if( l_with_shift .and. l_seed_sh_first ) sh_loc = shift_seed_loc(2:3)
            call score_seeded_ref(self, full_ref_loc, iptcl_loc, sh_loc, seed_bank(:,:,ithr_loc), l_bank(ithr_loc),&
                &dist_loc, corr_loc, irot_loc, dmin_loc)
        end subroutine score_direct_ref

    end subroutine fill_tab_stoch_range

    ! NEIGHBORHOOD SUBSPACES BRANCH

    ! Identifies peak subspaces via coarse scoring, builds a pooled neighborhoo
    ! and evaluates all fine refs & refines the best. The state mode runs in blocks of particles of one half: the
    ! block's representatives scored at once by the block kernel, the rest per particle; geom per particle
    subroutine fill_tab_subspace_range( self, i_first, i_last )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i_first, i_last
        type(pftc_shsrch_grad), target      :: grad_shsrch_obj(nthr_glob)
        type(pftc_shsrch_grad), target      :: grad_shsrch_disk(nthr_glob)            ! the disk's (shift_sigma > 0)
        complex(sp),            allocatable :: seed_bank(:,:,:,:)                     ! per thread: the seed-shifted particle memos of a block's slots
        logical,                allocatable :: l_bank(:,:)                            ! per thread: which slots hold one
        real(sp),               allocatable :: dists_blk(:,:)                         ! per thread: the block kernel's drawn distances (representatives x block)
        integer,                allocatable :: irots_blk(:,:)                         ! per thread: its drawn in-plane indices
        integer,                allocatable :: rep_full(:), rep_isub(:), rep_state(:) ! the representatives the state mode scores, in order
        integer,                allocatable :: prev_projs(:)                          ! the batch's previous directions (state mode)
        integer,                allocatable :: porder(:), blocks(:,:)                 ! the batch by half and previous cell, its blocks in porder
        type(coarse_search_ws) :: coarse_ws
        type(eval_ws)          :: eval_work
        integer                :: i, ithr, max_refs_to_refine, nsubs, npeak_target, npooled_capacity, nteam, nrep, nblocks, ib, nslots
        real                   :: sigma2_prior ! the shift prior's variance per axis (shift_prior=yes)
        integer                :: iptcl, i_from, i_to, nrots, kfromto_loc(2)
        real                   :: lims(2,2), lims_init(2,2), shift_seed(3)
        logical                :: l_state_neigh, l_seed_sh_first, l_map
        real(dp)               :: ts_seed(nthr_glob), ts_score(nthr_glob), ts_refine(nthr_glob), t_region
        real(dp)               :: prior_w
        real                   :: step_win, step_disk, lims_disk(2,2)
        integer                :: k_joint_inpl_screen
        integer(int64)         :: nscored(nthr_glob), nbank(nthr_glob)
        nrots = self%b_ptr%pftc%get_nrots()
        self%seed_nrots = nrots
        l_state_neigh   = (trim(self%p_ptr%prob_neigh_mode) == 'state')
        ! Keep shift-first seeding single-state only. In multi-state runs this
        ! can bias all states toward the same previous-state shift basin. Under the polar shift map's key the
        ! window map initialises every refinement and there is no seed
        l_map           = self%p_ptr%l_centring
        l_seed_sh_first = self%p_ptr%l_doshift .and. self%p_ptr%nstates <= 1 .and. .not. l_map
        prior_w         = 0.d0
        k_joint_inpl_screen         = 0
        step_win        = 0.
        step_disk       = 0.
        i_from = max(1, i_first)
        i_to   = min(self%nptcls, i_last)
        if( i_to < i_from ) return
        ts_seed   = 0.d0
        ts_score  = 0.d0
        ts_refine = 0.d0
        nscored   = 0_int64
        nbank     = 0_int64
        sigma2_prior = 0.
        if( .not. self%l_model_set ) THROW_HARD('the iteration model is set by the caller before the fill (set_iteration_model); eul_prob_tab_neigh%fill_tab_subspace_range')
        self%rnd_scope = prob_rnd_scope(self%p_ptr%which_iter, .false.)
        call self%b_ptr%pftc%set_rnd_scope(self%rnd_scope)
        nteam = omp_get_max_threads()
        kfromto_loc = self%b_ptr%pftc%get_kfromto()
        ! the state mode's blocks hold a bank per slot, geom's particles one
        nslots = 1
        if( l_state_neigh ) nslots = PFTC_BLOCK_NB
        allocate(seed_bank(2*(kfromto_loc(2)-kfromto_loc(1)+1), self%b_ptr%pftc%get_pftsz()+1, nslots, nteam))
        allocate(l_bank(nslots,nteam), source=.false.)
        nsubs        = size(self%b_ptr%subspace_inds)
        npeak_target = min(max(1, self%p_ptr%npeaks), nsubs)
        npooled_capacity = min(nsubs, max(1, npeak_target * max(1, self%nstates)))
        max_refs_to_refine = max(1, self%p_ptr%npeaks_inpl)
        call eval_work%init_eval_subspace_ws(self, nsubs, max_refs_to_refine)
        call coarse_ws%alloc_coarse_ws(npeak_target, npooled_capacity, self%p_ptr%nstates, nthr_glob)
        if( l_state_neigh )then
            if( self%p_ptr%l_cont_view )then
                if( allocated(self%view_grid_state) ) deallocate(self%view_grid_state)
                allocate(self%view_grid_state(i_from:i_to), source=0)
            endif
            ! every active state's representatives in subspace order, the block kernel's list and its outputs
            nrep = 0
            do i = 1,self%nstates
                if( self%state_exists(self%ssinds(i)) ) nrep = nrep + nsubs
            enddo
            allocate(rep_full(nrep), rep_isub(nrep), rep_state(nrep))
            nrep = 0
            do i = 1,self%nstates
                if( .not. self%state_exists(self%ssinds(i)) ) cycle
                do ib = 1,nsubs
                    nrep = nrep + 1
                    rep_state(nrep) = self%ssinds(i)
                    rep_isub(nrep)  = ib
                    rep_full(nrep)  = (self%ssinds(i)-1)*self%p_ptr%nspace + self%b_ptr%subspace_inds(ib)
                enddo
            enddo
            allocate(dists_blk(max(1,nrep)*PFTC_BLOCK_NB,nteam), irots_blk(max(1,nrep)*PFTC_BLOCK_NB,nteam))
        endif
        t_region = omp_get_wtime()
        if( l_state_neigh ) call cut_blocks_state
        if( self%p_ptr%l_doshift )then
            lims(:,1)      = -self%p_ptr%trs
            lims(:,2)      =  self%p_ptr%trs
            lims_init(:,1) = -SHC_INPL_TRSHWDTH
            lims_init(:,2) =  SHC_INPL_TRSHWDTH
            do ithr = 1,nthr_glob
                call grad_shsrch_obj(ithr)%new_alternating(self%b_ptr, lims, lims_init=lims_init, &
                    &maxits=self%p_ptr%maxits_sh, coarse_init=.true.)
            end do
            ! the shift prior's width of the iteration (set per particle below)
            if( self%p_ptr%l_shift_prior ) sigma2_prior = self%sigma2_prior_model
            if( l_map )then
                call setup_shiftmap_neigh(self, prior_w, k_joint_inpl_screen, step_win, step_disk)
                ! the disk's own search objects: the refinement box clamps to the object's limits
                lims_disk(:,1) = -disk_radius_px(self%p_ptr%shift_sigma, self%p_ptr%smpd, self%p_ptr%box)
                lims_disk(:,2) = -lims_disk(:,1)
                do ithr = 1,nthr_glob
                    call grad_shsrch_disk(ithr)%new_alternating(self%b_ptr, lims_disk, lims_init=lims_init, &
                        &maxits=self%p_ptr%maxits_sh, coarse_init=.true.)
                end do
            endif
        endif
        if( l_state_neigh )then
            ! dynamic: blocks differ in cost (shift searches, the members); a block is processed whole by one thread
            ! with its own search objects; every draw is keyed on the particle and the reference
            !$omp parallel do default(shared) private(ib,ithr) proc_bind(close) schedule(dynamic)
            do ib = 1,nblocks
                ithr = omp_get_thread_num() + 1
                call process_block_state(blocks(1,ib), blocks(2,ib), ithr)
            enddo
            !$omp end parallel do
        else if( self%p_ptr%l_doshift )then
            ! dynamic: particles differ in cost (stopping rule, shift searches); each is processed
            ! whole by one thread with its own search object; its draws are keyed on the particle
            !$omp parallel do default(shared) private(i,iptcl,ithr,shift_seed) proc_bind(close) schedule(dynamic)
            do i = i_from, i_to
                iptcl = self%pinds(i)
                ithr  = omp_get_thread_num() + 1
                call process_particle_subspace(i, iptcl, ithr, .true., shift_seed)
                self%seed_shifts(:,i) = shift_seed(2:3)
                self%seed_has_sh(i)   = l_seed_sh_first
            enddo
            !$omp end parallel do
        else
            !$omp parallel do default(shared) private(i,iptcl,ithr,shift_seed) proc_bind(close) schedule(dynamic)
            do i = i_from, i_to
                iptcl      = self%pinds(i)
                ithr       = omp_get_thread_num() + 1
                shift_seed = 0.
                call process_particle_subspace(i, iptcl, ithr, .false., shift_seed)
            enddo
            !$omp end parallel do
        endif
        call record_neigh_fill_profile(self, grad_shsrch_obj, omp_get_wtime() - t_region, ts_seed, ts_score, ts_refine,&
            &nscored, nbank, i_to - i_from + 1, grad_disk=grad_shsrch_disk)
        do ithr = 1,nthr_glob
            call grad_shsrch_obj(ithr)%kill
            if( l_map ) call grad_shsrch_disk(ithr)%kill
        end do
        call coarse_ws%dealloc_coarse_ws
        call eval_work%dealloc_eval_ws
        deallocate(seed_bank, l_bank)
        if( allocated(dists_blk) ) deallocate(dists_blk, irots_blk, rep_full, rep_isub, rep_state)
        if( allocated(porder)    ) deallocate(porder, blocks, prev_projs)

    contains

        ! the state mode's blocks: the batch's previous directions (in parallel, as each particle's seed reads them),
        ! its particles by half and then by the subspace cell of the previous direction, so that a block's particles
        ! share pooled cells whose members one thread then scores in turn, each half in blocks of
        ! min(PFTC_BLOCK_NB, max(4, n_half / (2 nteam)))
        subroutine cut_blocks_state
            type(ori), allocatable :: o_thr(:)
            integer,   allocatable :: cell(:)
            integer :: ih_loc, n_loc, j0_loc, j_loc, bsz_loc, i_loc, c_loc, ithr_loc
            logical :: l_even
            allocate(prev_projs(i_from:i_to), cell(i_from:i_to), o_thr(nteam))
            !$omp parallel do default(shared) private(i_loc,ithr_loc) proc_bind(close) schedule(static)
            do i_loc = i_from,i_to
                ithr_loc = omp_get_thread_num() + 1
                call self%b_ptr%spproj_field%get_ori(self%pinds(i_loc), o_thr(ithr_loc))
                prev_projs(i_loc) = closest_direction(self%b_ptr%eulspace, o_thr(ithr_loc))
            enddo
            !$omp end parallel do
            do ithr_loc = 1,nteam
                call o_thr(ithr_loc)%kill
            enddo
            do i_loc = i_from,i_to
                cell(i_loc) = self%b_ptr%subspace_full2sub_map(max(1, min(self%p_ptr%nspace, prev_projs(i_loc))))
                if( self%p_ptr%l_cont_view )then
                    self%temps(i_loc) = posterior_temperature(self%b_ptr%pftc%wsqsum_ptcl_now(self%pinds(i_loc)), &
                        &self%b_ptr%pftc%get_pftsz())
                    if( .not. (self%temps(i_loc) > 0.) .or. .not. ieee_is_finite(self%temps(i_loc)) ) cell(i_loc) = 0
                endif
            enddo
            allocate(porder(i_to-i_from+1), blocks(2,i_to-i_from+1))
            n_loc   = 0
            nblocks = 0
            do ih_loc = 1,2
                l_even = ih_loc == 1
                j0_loc = n_loc + 1
                do c_loc = max(1,minval(cell)),maxval(cell)
                    do i_loc = i_from,i_to
                        if( cell(i_loc) /= c_loc ) cycle
                        if( self%b_ptr%pftc%ptcl_iseven(self%pinds(i_loc)) .eqv. l_even )then
                            n_loc = n_loc + 1
                            porder(n_loc) = i_loc
                        endif
                    enddo
                enddo
                if( n_loc < j0_loc ) cycle
                bsz_loc = min(PFTC_BLOCK_NB, max(4, (n_loc - j0_loc + 1) / (2 * nteam)))
                do j_loc = j0_loc,n_loc,bsz_loc
                    nblocks = nblocks + 1
                    blocks(:,nblocks) = [j_loc, min(j_loc + bsz_loc - 1, n_loc)]
                enddo
            enddo
            deallocate(cell, o_thr)
        end subroutine cut_blocks_state

        ! one block of the state mode, porder(j0:j1): each particle's seed and seed bank (in the block's slots), every
        ! active state's representatives scored for the block at once (score_block_posterior: the keyed in-plane draw
        ! of every pair over every grid rotation, through the particle's bank where it has one), then each particle in
        ! turn: the representatives' entries and its peaks, its pool, its members per pair, its refinement
        subroutine process_block_state( j0, j1, ithr_loc )
            integer, intent(in) :: j0, j1, ithr_loc
            real     :: shift_seed_b(3,PFTC_BLOCK_NB)
            real(sp) :: temps_b(PFTC_BLOCK_NB)
            integer  :: iptcls_b(PFTC_BLOCK_NB), nb_loc, b, i_loc
            logical  :: l_disk_b(PFTC_BLOCK_NB), l_prior_b(PFTC_BLOCK_NB)
            real(dp) :: t0
            nb_loc       = j1 - j0 + 1
            shift_seed_b = 0.
            l_disk_b     = .false.
            l_prior_b    = .false.
            do b = 1,nb_loc
                i_loc       = porder(j0+b-1)
                iptcls_b(b) = self%pinds(i_loc)
                call seed_particle_state(b, i_loc, iptcls_b(b), ithr_loc, shift_seed_b(:,b), l_disk_b(b), l_prior_b(b))
                temps_b(b)  = self%b_ptr%pftc%ptcl_posterior_temp(iptcls_b(b))
            enddo
            t0 = omp_get_wtime()
            if( any(l_bank(1:nb_loc,ithr_loc)) )then
                call self%b_ptr%pftc%score_block_posterior(nb_loc, iptcls_b(1:nb_loc), nrep, rep_full, temps_b(1:nb_loc),&
                    &dists_blk(:,ithr_loc), irots_blk(:,ithr_loc), banks=seed_bank(:,:,1:nb_loc,ithr_loc),&
                    &l_bank=l_bank(1:nb_loc,ithr_loc))
            else
                call self%b_ptr%pftc%score_block_posterior(nb_loc, iptcls_b(1:nb_loc), nrep, rep_full, temps_b(1:nb_loc),&
                    &dists_blk(:,ithr_loc), irots_blk(:,ithr_loc))
            endif
            ts_score(ithr_loc) = ts_score(ithr_loc) + (omp_get_wtime() - t0)
            nscored(ithr_loc)  = nscored(ithr_loc) + int(nb_loc, int64) * int(nrep, int64)
            do b = 1,nb_loc
                i_loc = porder(j0+b-1)
                call finish_particle_state(b, i_loc, iptcls_b(b), ithr_loc, shift_seed_b(:,b), l_disk_b(b), l_prior_b(b))
                if( self%p_ptr%l_doshift )then
                    self%seed_shifts(:,i_loc) = shift_seed_b(2:3,b)
                    self%seed_has_sh(i_loc)   = l_seed_sh_first
                endif
            enddo
        end subroutine process_block_state

        ! a state-mode particle's seed: the shift seed from the previous pose and, when it moves the particle, its
        ! seed bank in the block's slot ib_loc; the particle's temperature; its polar shift map's flags
        subroutine seed_particle_state( ib_loc, i_loc, iptcl_loc, ithr_loc, shift_seed_loc, l_disk, l_prior )
            integer, intent(in)  :: ib_loc, i_loc, iptcl_loc, ithr_loc
            real,    intent(out) :: shift_seed_loc(3)
            logical, intent(out) :: l_disk, l_prior
            type(ori) :: o_prev
            integer   :: prev_state
            real(dp)  :: t0
            real      :: shsig
            call self%b_ptr%spproj_field%get_ori(iptcl_loc, o_prev)
            prev_state = o_prev%get_state()
            l_disk  = .false.
            l_prior = .false.
            if( l_map )then
                shsig   = self%b_ptr%spproj_field%get(iptcl_loc, 'shsig')
                l_disk  = shift_needs_disk(shsig, self%p_ptr%trs)
                l_prior = shsig < 0.
            endif
            t0 = omp_get_wtime()
            if( self%p_ptr%l_shift_prior .and. self%p_ptr%l_doshift ) call grad_shsrch_obj(ithr_loc)%set_shift_prior(&
                &sigma2_prior, posterior_temperature(self%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), self%b_ptr%pftc%get_pftsz()))
            call estimate_shift_seed(self, grad_shsrch_obj, ithr_loc, iptcl_loc, prev_state, prev_projs(i_loc), o_prev,&
                &l_seed_sh_first, shift_seed_loc)
            call memoize_seed_bank(self, iptcl_loc, shift_seed_loc, seed_bank(:,:,ib_loc,ithr_loc), l_bank(ib_loc,ithr_loc),&
                &nbank(ithr_loc))
            self%temps(i_loc) = posterior_temperature(self%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), self%b_ptr%pftc%get_pftsz())
            ts_seed(ithr_loc) = ts_seed(ithr_loc) + (omp_get_wtime() - t0)
            call o_prev%kill
        end subroutine seed_particle_state

        ! a state-mode particle after its block's scores: the representatives' entries recorded and the top npeaks of
        ! each active state kept, in subspace order, the pool, the members of the pooled cells per pair, the refinement
        subroutine finish_particle_state( ib_loc, i_loc, iptcl_loc, ithr_loc, shift_seed_loc, l_disk, l_prior )
            integer, intent(in) :: ib_loc, i_loc, iptcl_loc, ithr_loc
            real,    intent(in) :: shift_seed_loc(3)
            logical, intent(in) :: l_disk, l_prior
            integer  :: r_loc, k_loc, ri_loc, neval
            real(dp) :: t0
            t0 = omp_get_wtime()
            coarse_ws%peak_subspace_dists(:,:,ithr_loc) = huge(1.0)
            coarse_ws%peak_subspace_inds(:,:,ithr_loc)  = 0
            coarse_ws%peak_subspace_count(:,ithr_loc)   = 0
            if( self%p_ptr%l_cont_view )then
                k_loc = (ib_loc-1)*nrep
                r_loc = minloc(dists_blk(k_loc+1:k_loc+nrep,ithr_loc),dim=1)
                self%view_grid_state(i_loc) = rep_state(r_loc)
            endif
            do r_loc = 1,nrep
                k_loc = (ib_loc - 1) * nrep + r_loc
                call consider_peak_subspace(rep_isub(r_loc), rep_state(r_loc), ithr_loc, dists_blk(k_loc,ithr_loc))
                if( self%p_ptr%l_cont_view .and. self%p_ptr%l_doshift ) cycle
                ri_loc = eval_work%fullref_to_sparse_ref(rep_full(r_loc))
                if( ri_loc > 0 ) call record_sparse_eval(self, i_loc, ithr_loc, ri_loc, dists_blk(k_loc,ithr_loc),&
                    &irots_blk(k_loc,ithr_loc), 0., 0., .false.)
            enddo
            call build_pooled_neighborhood(ithr_loc, prev_projs(i_loc))
            call evaluate_neighborhood(ib_loc, i_loc, ithr_loc, iptcl_loc, shift_seed_loc, self%p_ptr%l_doshift, neval)
            ts_score(ithr_loc) = ts_score(ithr_loc) + (omp_get_wtime() - t0)
            nscored(ithr_loc)  = nscored(ithr_loc) + int(neval, int64)
            if( self%p_ptr%l_doshift )then
                t0 = omp_get_wtime()
                ! the particle's own shift prior again (the block's later seeds set theirs on the thread's search object)
                if( self%p_ptr%l_shift_prior ) call grad_shsrch_obj(ithr_loc)%set_shift_prior(sigma2_prior,&
                    &posterior_temperature(self%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), self%b_ptr%pftc%get_pftsz()))
                call refine_best_neighbors(self, eval_work, grad_shsrch_obj, l_seed_sh_first, max_refs_to_refine,&
                    &i_loc, ithr_loc, iptcl_loc, shift_seed_loc, neval, l_map, k_joint_inpl_screen, step_win, step_disk, l_disk,&
                    &l_prior, grad_shsrch_disk, prior_w)
                ts_refine(ithr_loc) = ts_refine(ithr_loc) + (omp_get_wtime() - t0)
            endif
        end subroutine finish_particle_state

        ! One particle evaluation: geom's cone (the state mode runs in blocks, process_block_state)
        subroutine process_particle_subspace(i_loc, iptcl_loc, ithr_loc, l_with_shift, shift_seed_loc)
            integer, intent(in)    :: i_loc, iptcl_loc, ithr_loc
            logical, intent(in)    :: l_with_shift
            real,    intent(inout) :: shift_seed_loc(3)
            type(ori) :: o_prev
            integer   :: prev_state, prev_proj, neval
            real(dp)  :: t0
            logical   :: l_disk, l_prior
            real      :: shsig, cone
            call get_particle_context(self, iptcl_loc, o_prev, prev_state, prev_proj)
            ! the directions within athres_cont of the particle's orientation, refine=cont's bound; the pose
            ! student's cone (slot 'cone', degrees) replaces it for a particle that carries one, with its mirror view
            cone    = self%b_ptr%spproj_field%get(iptcl_loc, 'cone')
            l_disk  = .false.
            l_prior = .false.
            if( l_map )then
                shsig   = self%b_ptr%spproj_field%get(iptcl_loc, 'shsig')
                l_disk  = shift_needs_disk(shsig, self%p_ptr%trs)
                l_prior = shsig < 0.
            endif
            t0 = omp_get_wtime()
            if( self%p_ptr%l_shift_prior .and. l_with_shift ) call grad_shsrch_obj(ithr_loc)%set_shift_prior(sigma2_prior,&
                &posterior_temperature(self%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), self%b_ptr%pftc%get_pftsz()))
            call estimate_shift_seed(self, grad_shsrch_obj, ithr_loc, iptcl_loc, prev_state, prev_proj, o_prev,&
                &l_seed_sh_first, shift_seed_loc)
            call memoize_seed_bank(self, iptcl_loc, shift_seed_loc, seed_bank(:,:,1,ithr_loc), l_bank(1,ithr_loc),&
                &nbank(ithr_loc))
            self%temps(i_loc) = posterior_temperature(self%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), self%b_ptr%pftc%get_pftsz())
            ts_seed(ithr_loc) = ts_seed(ithr_loc) + (omp_get_wtime() - t0)
            t0 = omp_get_wtime()
            if( cone > 0. )then
                call evaluate_cone(i_loc, ithr_loc, iptcl_loc, shift_seed_loc, l_with_shift, o_prev, cone, .true., neval)
            else
                call evaluate_cone(i_loc, ithr_loc, iptcl_loc, shift_seed_loc, l_with_shift, o_prev, &
                    &self%p_ptr%athres_cont, .false., neval)
            endif
            ts_score(ithr_loc) = ts_score(ithr_loc) + (omp_get_wtime() - t0)
            nscored(ithr_loc)  = nscored(ithr_loc) + int(neval, int64)
            if( l_with_shift )then
                t0 = omp_get_wtime()
                call refine_best_neighbors(self, eval_work, grad_shsrch_obj, l_seed_sh_first, max_refs_to_refine,&
                    &i_loc, ithr_loc, iptcl_loc, shift_seed_loc, neval, l_map, k_joint_inpl_screen, step_win, step_disk, l_disk,&
                    &l_prior, grad_shsrch_disk, prior_w)
                ts_refine(ithr_loc) = ts_refine(ithr_loc) + (omp_get_wtime() - t0)
            endif
            call o_prev%kill
        end subroutine process_particle_subspace

        ! Maintains a sorted top-npeak_target list of subspace indices per state; prob_neigh_mode=state
        subroutine consider_peak_subspace(isub_loc, istate_loc, ithr_loc, dist)
            integer, intent(in) :: isub_loc, istate_loc, ithr_loc
            real,    intent(in) :: dist
            integer :: nfound_loc, insert_loc, k_loc
            nfound_loc = coarse_ws%peak_subspace_count(istate_loc,ithr_loc)
            if( nfound_loc >= npeak_target )then
                if( dist >= coarse_ws%peak_subspace_dists(npeak_target,istate_loc,ithr_loc) ) return
                insert_loc = npeak_target
            else
                nfound_loc = nfound_loc + 1
                coarse_ws%peak_subspace_count(istate_loc,ithr_loc) = nfound_loc
                insert_loc = nfound_loc
            endif
            do k_loc = 1, nfound_loc
                if( dist < coarse_ws%peak_subspace_dists(k_loc,istate_loc,ithr_loc) )then
                    insert_loc = k_loc
                    exit
                endif
            enddo
            do k_loc = nfound_loc, insert_loc + 1, -1
                coarse_ws%peak_subspace_dists(k_loc,istate_loc,ithr_loc) =&
                    &coarse_ws%peak_subspace_dists(k_loc-1,istate_loc,ithr_loc)
                coarse_ws%peak_subspace_inds(k_loc,istate_loc,ithr_loc) =&
                    &coarse_ws%peak_subspace_inds(k_loc-1,istate_loc,ithr_loc)
            enddo
            coarse_ws%peak_subspace_dists(insert_loc,istate_loc,ithr_loc) = dist
            coarse_ws%peak_subspace_inds(insert_loc,istate_loc,ithr_loc)  = isub_loc
        end subroutine consider_peak_subspace

        ! Merges per-state peak subspace lists into one shared pooled set, always including
        ! the subspace of the previous best orientation. The same pooled directions are
        ! evaluated for every active state so state assignment compares like with like.
        subroutine build_pooled_neighborhood(ithr_loc, prev_proj_loc)
            integer, intent(in) :: ithr_loc, prev_proj_loc
            integer :: si_loc, istate_loc, src_state, npeak_found, ncopy
            integer :: prev_isub_loc, k_loc, pooled_count, candidate_isub
            logical :: state_has_prev
            coarse_ws%pooled_sub_count(:,ithr_loc) = 0
            pooled_count = 0
            prev_isub_loc = self%b_ptr%subspace_full2sub_map(max(1, min(self%p_ptr%nspace, prev_proj_loc)))
            if( prev_isub_loc < 1 .or. prev_isub_loc > nsubs ) prev_isub_loc = 1
            do si_loc = 1, self%nstates
                src_state = self%ssinds(si_loc)
                npeak_found = coarse_ws%peak_subspace_count(src_state,ithr_loc)
                state_has_prev = .false.
                do k_loc = 1, npeak_found
                    if( coarse_ws%peak_subspace_inds(k_loc,src_state,ithr_loc) == prev_isub_loc )then
                        state_has_prev = .true.
                        exit
                    endif
                enddo
                ncopy = npeak_found
                if( (.not. state_has_prev) .and. npeak_found >= npeak_target ) ncopy = max(0, npeak_target - 1)
                do k_loc = 1, ncopy
                    candidate_isub = coarse_ws%peak_subspace_inds(k_loc,src_state,ithr_loc)
                    call add_pooled_subspace(candidate_isub, ithr_loc, pooled_count)
                enddo
                if( .not. state_has_prev ) call add_pooled_subspace(prev_isub_loc, ithr_loc, pooled_count)
            enddo
            do si_loc = 1, self%nstates
                istate_loc = self%ssinds(si_loc)
                if( pooled_count > 0 )then
                    coarse_ws%pooled_sub_inds(1:pooled_count,istate_loc,ithr_loc) =&
                        &coarse_ws%pooled_sub_inds(1:pooled_count,1,ithr_loc)
                    coarse_ws%pooled_sub_count(istate_loc,ithr_loc) = pooled_count
                endif
            enddo
        end subroutine build_pooled_neighborhood

        subroutine add_pooled_subspace(isub_loc, ithr_loc, pooled_count)
            integer, intent(in)    :: isub_loc, ithr_loc
            integer, intent(inout) :: pooled_count
            integer :: k_loc
            if( isub_loc < 1 .or. isub_loc > nsubs ) return
            do k_loc = 1, pooled_count
                if( coarse_ws%pooled_sub_inds(k_loc,1,ithr_loc) == isub_loc ) return
            enddo
            if( pooled_count >= size(coarse_ws%pooled_sub_inds,1) ) return
            pooled_count = pooled_count + 1
            coarse_ws%pooled_sub_inds(pooled_count,1,ithr_loc) = isub_loc
        end subroutine add_pooled_subspace

        ! Pass over fine references of the pooled neighborhoods (the particle's seed bank in the block's slot ib_loc)
        subroutine evaluate_neighborhood(ib_loc, i_loc, ithr_loc, iptcl_loc, shift_seed_loc, l_with_shift, neval)
            integer, intent(in)  :: ib_loc, i_loc, ithr_loc, iptcl_loc
            real,    intent(in)  :: shift_seed_loc(3)
            logical, intent(in)  :: l_with_shift
            integer, intent(out) :: neval
            integer :: jsub, kref_loc, nrefs_sub_loc, offset_loc
            integer :: si_loc, ri_loc, istate_loc, iproj_loc, irot_loc, iref_loc, isub_loc
            real    :: dist, corr_loc, sh_loc(2), dmin_loc
            neval  = 0
            sh_loc = 0.
            if( l_with_shift ) sh_loc = shift_seed_loc(2:3)
            do si_loc = 1,self%nstates
                istate_loc = self%ssinds(si_loc)
                do jsub = 1,coarse_ws%pooled_sub_count(istate_loc,ithr_loc)
                    isub_loc = coarse_ws%pooled_sub_inds(jsub, istate_loc, ithr_loc)
                    if( isub_loc < 1 .or. isub_loc > nsubs ) cycle
                    offset_loc    = eval_work%sub_ref_offsets(isub_loc,istate_loc)
                    nrefs_sub_loc = eval_work%sub_ref_counts(isub_loc,istate_loc)
                    do kref_loc = 1,nrefs_sub_loc
                        ri_loc = eval_work%sub_ref_list(offset_loc + kref_loc - 1)
                        if( ri_loc < 1 ) cycle
                        iproj_loc = self%ref_proj(ri_loc)
                        iref_loc  = self%ref_full(ri_loc)
                        call score_seeded_ref(self, iref_loc, iptcl_loc, sh_loc, seed_bank(:,:,ib_loc,ithr_loc),&
                            &l_bank(ib_loc,ithr_loc), dist, corr_loc, irot_loc, dmin_loc)
                        call record_sparse_eval(self, i_loc, ithr_loc, ri_loc, dist, irot_loc, 0., 0., .false.)
                        neval = neval + 1
                        eval_work%evaluated_ref_ids(neval,ithr_loc)   = ri_loc
                        eval_work%evaluated_ref_dists(neval,ithr_loc) = dist
                        eval_work%evaluated_ref_dmins(neval,ithr_loc) = dmin_loc
                    enddo
                enddo
            enddo
        end subroutine evaluate_neighborhood

        ! prob_neigh_mode=geom: every active state's references whose direction lies within cone_loc degrees of the
        ! particle's orientation under the point group (with l_mirror, the pose student's cone, also of its antipode:
        ! the mirror view, one class to the Friedel-symmetric student), scored as the pooled
        ! neighbourhood's members are; subspaces out of reach are skipped (set_cell_radii); an empty cone gives the
        ! particle no candidate, so it keeps its orientation
        subroutine evaluate_cone(i_loc, ithr_loc, iptcl_loc, shift_seed_loc, l_with_shift, o_prev_loc, cone_loc, &
            &l_mirror, neval)
            integer,   intent(in)  :: i_loc, ithr_loc, iptcl_loc
            real,      intent(in)  :: shift_seed_loc(3), cone_loc
            logical,   intent(in)  :: l_with_shift, l_mirror
            type(ori), intent(in)  :: o_prev_loc
            integer,   intent(out) :: neval
            logical :: l_in(self%nrefs)
            integer :: ri_loc
            real    :: sh_loc(2)
            neval  = 0
            sh_loc = 0.
            if( l_with_shift ) sh_loc = shift_seed_loc(2:3)
            call cone_members(self, o_prev_loc, cone_loc, l_mirror, l_in)
            do ri_loc = 1,self%nrefs
                if( l_in(ri_loc) ) call score_cone_member(i_loc, ithr_loc, iptcl_loc, sh_loc, ri_loc, neval)
            enddo
        end subroutine evaluate_cone

        subroutine score_cone_member(i_loc, ithr_loc, iptcl_loc, sh_loc, ri_loc, neval)
            integer, intent(in)    :: i_loc, ithr_loc, iptcl_loc, ri_loc
            real,    intent(in)    :: sh_loc(2)
            integer, intent(inout) :: neval
            integer :: iref_loc, irot_loc
            real    :: corr_loc, dist, dmin_loc
            iref_loc = self%ref_full(ri_loc)
            call score_seeded_ref(self, iref_loc, iptcl_loc, sh_loc, seed_bank(:,:,1,ithr_loc),&
                &l_bank(1,ithr_loc), dist, corr_loc, irot_loc, dmin_loc)
            call record_sparse_eval(self, i_loc, ithr_loc, ri_loc, dist, irot_loc, 0., 0., .false.)
            neval = neval + 1
            eval_work%evaluated_ref_ids(neval,ithr_loc)   = ri_loc
            eval_work%evaluated_ref_dists(neval,ithr_loc) = dist
            eval_work%evaluated_ref_dmins(neval,ithr_loc) = dmin_loc
        end subroutine score_cone_member

    end subroutine fill_tab_subspace_range

    ! ASSIGNMENT SUBROUTINES

    ! Sparse graph traversal on-the-fly for reference assignment

    ! the assignment opened: the weighted insertion's table and its cone's geometry (topk > 1, the modes whose
    ! candidates are shift-refined), the n_eff readout over the rows of the global sample (nglob its size, rank0 the
    ! rank before this table's first row: a part's offset), the draws' scope on the table and the calculator (the
    ! fallback's in-plane draw), the counts close_assignment reports
    subroutine open_assignment_neigh( self, nglob, rank0 )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer, optional,         intent(in)    :: nglob, rank0
        integer :: nglob_here, rank0_here
        nglob_here = self%nptcls
        rank0_here = 0
        if( present(nglob) ) nglob_here = nglob
        if( present(rank0) ) rank0_here = rank0
        if( self%l_assign_open ) THROW_HARD('the assignment is open; eul_prob_tab_neigh%open_assignment')
        ! the weighted insertion's extras (topk > 1): from the refined candidates of the state's row, in the
        ! modes whose candidates are shift-refined (state, geom); the shc/snhc neighbourhoods of the early
        ! stages insert the committed pose alone, their candidates being the hill climb's unrefined proposals
        self%kmax = max(1, self%p_ptr%topk)
        ! the continuous view solve commits one pose with the particle's whole weight
        if( self%p_ptr%l_cont_view ) self%kmax = 1
        select case(trim(self%p_ptr%prob_neigh_mode))
            case('shc','snhc')
                self%l_extras = .false.
            case DEFAULT
                self%l_extras = self%kmax > 1
        end select
        ! the insertion cone's geometry: the direction space, the point group and the rotation grid of the table
        self%l_extras = self%l_extras .and. self%insert_cone%is_open()
        if( self%l_extras )then
            if( self%b_ptr%eulspace%get_noris() /= self%p_ptr%nspace ) THROW_HARD('the direction space is not built; the weighted insertion needs it; open_assignment_neigh')
            if( self%seed_nrots < 1 ) THROW_HARD('the table carries no rotation grid; the weighted insertion needs it; open_assignment_neigh')
            call self%insert_cone%set_space(self%b_ptr%eulspace, self%b_ptr%pgrpsyms, self%seed_nrots)
        endif
        call self%insert_tab%new(self%nptcls, self%pinds, merge(self%kmax, 1, self%l_extras))
        call self%neff%new(nglob_here, PROB_NEFF_ROWS, PROB_NEFF_NMIN, rank0=rank0_here)
        call self%state_rd%kill
        if( self%nstates > 1 ) call self%state_rd%new(self%p_ptr%nstates)
        ! the keyed draws of the assignment: the fallback's in-plane draw on the calculator, the draw per particle
        self%rnd_scope = prob_rnd_scope(self%p_ptr%which_iter, .false.)
        call self%b_ptr%pftc%set_rnd_scope(self%rnd_scope)
        self%nmode         = 0
        self%ntemp_missing = 0
        self%nkept         = 0
        self%l_assign_open = .true.
    end subroutine open_assignment_neigh

    ! the batch's selection: the candidates the fill kept in its thread buffers become the batch's store, in their
    ! append order, then the rows are assigned and the store released
    subroutine assign_batch_neigh( self, i_first, i_last )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i_first, i_last
        if( self%p_ptr%l_cont_view .and. self%p_ptr%prob_neigh_mode == 'geom' )then
            call assign_batch_views(self, i_first, i_last)
            return
        endif
        call self%batch_store_from_buffers(i_first, i_last)
        if( self%p_ptr%l_cont_view )then
            call fill_batch_views(self, i_first, i_last)
            call assign_batch_views(self, i_first, i_last)
        else
            call self%assign_rows_neigh(i_first, i_last)
        endif
        call self%candidate_store%kill
    end subroutine assign_batch_neigh

    ! One keyed draw per particle over its states' solutions, from their posterior at the tempered temperature. The
    ! drawn solution is committed with the particle's whole weight; a particle without a solution keeps its pose.
    subroutine assign_batch_views( self, i_first, i_last )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i_first, i_last
        type(prob_candidate) :: cand
        real,    allocatable :: losses(:), w(:)
        integer, allocatable :: pos(:), states(:)
        logical, allocatable :: valid(:)
        integer :: i, k, nv, cap, which, imode
        real    :: temp, dist
        if( .not. self%l_assign_open ) THROW_HARD('continuous view assignment is not open')
        cap = size(self%view_solves,1)
        allocate(losses(cap), w(cap), pos(cap), states(cap), valid(cap))
        do i = i_first,i_last
            nv = 0
            do k = 1,cap
                if( .not. self%view_solves(k,i)%evaluated ) cycle
                nv = nv + 1
                pos(nv)    = k
                states(nv) = self%view_solves(k,i)%state
                losses(nv) = -log(max(self%view_solves(k,i)%score, 1.e-30))
            enddo
            if( self%b_ptr%spproj_field%get_state(self%pinds(i)) > 0 .and. .not.(self%temps(i) > 0.) ) &
                &self%ntemp_missing = self%ntemp_missing + 1
            if( nv == 0 )then
                self%nkept = self%nkept + 1
                cycle ! preserve the input pose; never fall back to an exhaustive bank scan
            endif
            if( self%neff%wanted(i) ) call self%neff%offer(nv, losses(:nv), self%temps(i))
            temp = temperature_or_argmin(self%temps(i))
            temp = real(min(real(huge(temp),dp), real(self%p_ptr%prob_beta,dp) * real(temp,dp)))
            call draw_posterior_row(nv, losses(:nv), temp, w, &
                &rnd_keyed(rnd_draw_key(self%rnd_scope, self%pinds(i), RND_FAM_ASSIGN)), which, dist)
            imode = minloc(losses(:nv), dim=1)
            if( which < 1 ) which = imode
            if( which == imode ) self%nmode = self%nmode + 1
            if( self%nstates > 1 )then
                call self%state_rd%count_draw(states(which) == states(imode))
                if( allocated(self%view_grid_state) )then
                    self%state_rd%grid_checked = self%state_rd%grid_checked + 1
                    if( self%view_grid_state(i) /= states(imode) ) self%state_rd%grid_flips = self%state_rd%grid_flips + 1
                endif
                if( self%neff%wanted(i) )then
                    valid(:nv) = .true.
                    call self%state_rd%offer(nv, states(:nv), losses(:nv), valid(:nv), self%temps(i), self%p_ptr%prob_beta)
                endif
            endif
            k = pos(which)
            self%view_pick(i) = k
            cand%iref   = self%view_refs(k,i)
            cand%inpl   = self%view_inpls(k,i)
            cand%dist   = eulprob_dist_switch(self%view_solves(k,i)%score, self%p_ptr%cc_objfun)
            cand%x      = self%view_shifts(1,k,i)
            cand%y      = self%view_shifts(2,k,i)
            cand%sdev   = self%view_sdev(k,i)
            cand%has_sh = self%p_ptr%l_doshift
            call self%assign_candidate(i, cand)
            self%assgn_map(i)%frac = 100.
            if( self%p_ptr%prob_neigh_mode == 'geom' ) &
                &self%assgn_map(i)%frac = 100. * real(count(self%view_refs(:,i) > 0)) / real(self%nrefs)
        enddo
    end subroutine assign_batch_views

    ! the thread buffers of the batch as the candidate store of the part: the particles outside the batch hold no
    ! candidate; a particle's candidates come in its thread's append order
    subroutine batch_store_from_buffers( self, i_first, i_last )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i_first, i_last
        integer, allocatable :: counts(:), filled(:)
        integer :: ithr, j, i_loc, pos
        allocate(counts(self%nptcls), filled(self%nptcls), source=0)
        do ithr = 1,size(self%candidate_buffers)
            do j = 1,self%candidate_buffers(ithr)%nused
                i_loc = self%candidate_buffers(ithr)%particle_indices(j)
                if( i_loc < i_first .or. i_loc > i_last ) THROW_HARD('a candidate of another batch in the buffers; eul_prob_tab_neigh%batch_store_from_buffers')
                counts(i_loc) = counts(i_loc) + 1
            enddo
        enddo
        call self%candidate_store%new_ragged(self%pinds, counts)
        do ithr = 1,size(self%candidate_buffers)
            do j = 1,self%candidate_buffers(ithr)%nused
                i_loc = self%candidate_buffers(ithr)%particle_indices(j)
                filled(i_loc) = filled(i_loc) + 1
                pos = int(self%candidate_store%offsets(i_loc)) + filled(i_loc) - 1
                self%candidate_store%candidates(pos) = self%candidate_buffers(ithr)%candidates(j)
            enddo
            call self%candidate_buffers(ithr)%kill
        enddo
        do i_loc = i_first,i_last
            self%candidate_store%seed_shifts(:,i_loc) = self%seed_shifts(:,i_loc)
            self%candidate_store%seed_has_sh(i_loc)   = self%seed_has_sh(i_loc)
        enddo
        deallocate(counts, filled)
    end subroutine batch_store_from_buffers

    ! the assignment closed: its readouts as a record, published by a distributed part or reported by the owner (the
    ! "no FSC yet" line only when no cone is open: the shc/snhc neighbourhood stages insert the committed pose alone)
    subroutine close_assignment_neigh( self )
        class(eul_prob_tab_neigh), intent(inout) :: self
        type(prob_readout) :: rec
        if( .not. self%l_assign_open ) THROW_HARD('no open assignment; eul_prob_tab_neigh%close_assignment')
        rec%route         = PROB_READOUT_3D_NEIGH
        rec%nptcls        = self%nptcls
        rec%nrefs         = self%nrefs
        rec%nmode         = self%nmode
        rec%ntemp_missing = self%ntemp_missing
        rec%nkept         = self%nkept
        rec%kmax          = self%kmax
        rec%l_extras      = self%l_extras
        call self%put_disk_readout(rec)
        if( .not. self%l_extras .and. self%insert_cone%is_open() ) rec%kmax = 1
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
    end subroutine close_assignment_neigh

    ! ptcl -> (proj, state) over the rows i_first..i_last of the batch's candidate store, by one draw per particle
    ! from its tempered posterior over its valid candidates of every state (an active reference with an in-plane
    ! index), p_c proportional to exp(-T_i (L_c - L_min)), T_i the particle's temperature from the fill scaled by
    ! prob_beta: the state and the direction are drawn together, as the dense table draws them. The drawn candidate is
    ! committed with its shift, the seed shift recorded, frac the evaluated fraction; the extras come from the drawn
    ! state's candidates. A particle whose candidates are all invalid is first re-seeded at its previous orientation
    ! when its state is active; one whose state emptied mid-run, or without any candidate (an empty cone), keeps its
    ! orientation; one without a temperature (none expected) takes its argmin. The draws are keyed on the particle.
    subroutine assign_rows_neigh( self, i_first, i_last )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i_first, i_last
        integer :: i, candidate_pos
        logical :: l_seed_fallback_shift
        if( .not. self%l_assign_open ) THROW_HARD('no open assignment; eul_prob_tab_neigh%assign_rows_neigh')
        l_seed_fallback_shift = self%p_ptr%l_doshift .and. self%p_ptr%nstates <= 1 .and. &
            &trim(self%p_ptr%prob_neigh_mode) /= 'snhc'
        do i = i_first,i_last
            call seed_fallback_if_empty(i)
        enddo
        call assign_particles_posterior()

    contains

        ! ptcl -> (proj, state) by one draw per particle from its tempered posterior over its pooled row (the valid
        ! candidates of every state, in store order); the mean n_eff of a subsample of the rows at the draw's factor
        ! and at beta 1 is logged (prob_neff_readout), beside the state readout of the draw. The extras' selection
        ! takes the committed candidate by its store position. A particle without a valid candidate (a state emptied
        ! mid-run, an empty cone) keeps its orientation; one without a temperature (none expected) takes its argmin
        ! with a warning
        subroutine assign_particles_posterior()
            real,    allocatable :: w(:), dists_c(:)
            integer, allocatable :: pos_c(:), which_pos(:), states_c(:)
            logical, allocatable :: l_refined(:), l_ref_c(:)
            integer :: i_loc, n_loc, which, ibest, maxcand, r_loc
            real    :: temp, dist
            logical :: l_neff_row
            maxcand = 0
            do i_loc = i_first,i_last
                maxcand = max(maxcand, int(self%candidate_store%offsets(i_loc+1) - self%candidate_store%offsets(i_loc)))
            enddo
            allocate(w(max(1,maxcand)), dists_c(max(1,maxcand)), pos_c(max(1,maxcand)), states_c(max(1,maxcand)), &
                &l_ref_c(max(1,maxcand)))
            if( self%l_extras )then
                allocate(l_refined(i_first:i_last), source=.false.)
                allocate(which_pos(i_first:i_last), source=0)
            endif
            do i_loc = i_first,i_last
                call gather_pooled_row(i_loc, dists_c, pos_c, n_loc, ibest)
                ! no valid candidate with a finite distance
                if( ibest == 0 )then
                    self%nkept = self%nkept + 1
                    cycle
                endif
                ! the n_eff readout takes the rows it wants in particle order
                l_neff_row = self%neff%wanted(i_loc)
                if( l_neff_row ) call self%neff%offer(n_loc, dists_c(1:n_loc), self%temps(i_loc))
                temp = self%p_ptr%prob_beta * self%temps(i_loc)
                if( .not. (temp > 0.) )then
                    self%ntemp_missing = self%ntemp_missing + 1
                    temp = huge(temp)
                endif
                call draw_posterior_row(n_loc, dists_c(1:n_loc), temp, w, &
                    &rnd_keyed(rnd_draw_key(self%rnd_scope, self%pinds(i_loc), RND_FAM_ASSIGN)), which, dist)
                if( which < 1 ) which = ibest
                if( which == ibest ) self%nmode = self%nmode + 1
                if( self%nstates > 1 )then
                    do r_loc = 1,n_loc
                        states_c(r_loc) = self%ref_state(valid_compact_ref(pos_c(r_loc)))
                        l_ref_c(r_loc)  = self%candidate_store%candidates(pos_c(r_loc))%has_sh
                    enddo
                    call self%state_rd%count_draw(states_c(which) == states_c(ibest))
                    if( l_neff_row ) call self%state_rd%offer(n_loc, states_c(1:n_loc), dists_c(1:n_loc), &
                        &l_ref_c(1:n_loc), self%temps(i_loc), self%p_ptr%prob_beta)
                endif
                call self%assign_candidate(i_loc, self%candidate_store%candidates(pos_c(which)))
                if( self%l_extras )then
                    ! the extras of the weighted insertion are weighed against the committed candidate's distance,
                    ! so the committed candidate must be a refined one too (an unrefined one's distance is at the
                    ! seed shift); its store position identifies it in the committed state's row
                    l_refined(i_loc) = self%candidate_store%candidates(pos_c(which))%has_sh
                    which_pos(i_loc) = pos_c(which)
                endif
                call record_seed_shift(self%assgn_map(i_loc), self%seed_shifts(:,i_loc), self%seed_has_sh(i_loc),&
                    &self%p_ptr%l_doshift)
                self%assgn_map(i_loc)%frac = search_frac(i_loc)
            enddo
            if( self%l_extras ) call select_extras(self%kmax, l_refined, which_pos, maxcand)
            deallocate(w, dists_c, pos_c, states_c, l_ref_c)
            if( allocated(l_refined) ) deallocate(l_refined, which_pos)
        end subroutine assign_particles_posterior

        ! the extras of the weighted insertion: for every particle whose committed candidate (which_pos, its store
        ! position) is refined, the refined candidates of the committed state's row whose pose lies within the
        ! insertion cone of the committed one (the rotation
        ! modulo the point group and the shift together moving the rim by less than the map resolves), the kmax - 1 of
        ! highest posterior at the particle's own temperature, with the weights that posterior renormalised over the
        ! kept set (top_posterior_extras): the draw decides the hypothesis, the extras only spread the particle over
        ! the poses the map resolves alike. Under the map the refined candidates are weighed by the dense table's
        ! insertion loss (insert_pose_loss: the map's prior on the pose's increment), not their data term alone.
        ! Deterministic given the committed poses, so the particles run in parallel after the draws, each thread
        ! gathering the row again on its own arrays; the table takes the result in particle order
        subroutine select_extras( kmax, l_refined, which_pos, maxcand )
            integer, intent(in) :: kmax, maxcand
            integer, intent(in) :: which_pos(i_first:i_last)
            logical, intent(in) :: l_refined(i_first:i_last)
            integer, allocatable :: kpos(:,:), kinds(:,:), nkeep(:), nelig(:), pos_c(:,:)
            real,    allocatable :: kw(:,:), dists_c(:,:)
            logical, allocatable :: eligible(:,:)
            type(prob_candidate) :: cands(kmax)
            integer              :: i_loc, n_loc, ibest, istate_com, r_loc, proj_r, k, ithr, nthr_team, rcom
            real(dp)             :: prior_w_ins
            logical              :: l_prior_ins
            l_prior_ins = self%p_ptr%l_centring
            prior_w_ins = 0.d0
            if( l_prior_ins ) prior_w_ins = map_prior_weight(self%p_ptr%shift_sigma, self%p_ptr%smpd)
            nthr_team = omp_get_max_threads() ! the per-thread rows and masks are sized by the team the region runs
            allocate(kpos(kmax,i_first:i_last), nkeep(i_first:i_last), nelig(i_first:i_last), source=0)
            allocate(kw(kmax,i_first:i_last), source=0.)
            allocate(pos_c(max(1,maxcand),nthr_team), kinds(kmax,nthr_team), source=0)
            allocate(dists_c(max(1,maxcand),nthr_team), source=0.)
            allocate(eligible(max(1,maxcand),nthr_team), source=.false.)
            !$omp parallel do default(shared) proc_bind(close) schedule(static) &
            !$omp private(i_loc,n_loc,ibest,istate_com,r_loc,proj_r,k,ithr,rcom)
            do i_loc = i_first,i_last
                nkeep(i_loc) = 1
                kw(1,i_loc)  = 1.
                if( .not. l_refined(i_loc) ) cycle
                ithr = omp_get_thread_num() + 1
                istate_com = self%assgn_map(i_loc)%istate
                call gather_state_row(i_loc, istate_com, dists_c(:,ithr), pos_c(:,ithr), n_loc, ibest)
                ! the committed candidate's position in its state's row
                rcom = 0
                do r_loc = 1,n_loc
                    if( pos_c(r_loc,ithr) == which_pos(i_loc) ) rcom = r_loc
                enddo
                if( rcom == 0 ) cycle
                do r_loc = 1,n_loc
                    eligible(r_loc,ithr) = self%candidate_store%candidates(pos_c(r_loc,ithr))%has_sh
                    if( .not. eligible(r_loc,ithr) ) cycle
                    if( l_prior_ins ) dists_c(r_loc,ithr) = insert_pose_loss(dists_c(r_loc,ithr),&
                        &real([self%candidate_store%candidates(pos_c(r_loc,ithr))%x,&
                        &self%candidate_store%candidates(pos_c(r_loc,ithr))%y], dp), prior_w_ins, self%temps(i_loc))
                    proj_r = modulo(self%candidate_store%candidates(pos_c(r_loc,ithr))%iref - 1, self%p_ptr%nspace) + 1
                    eligible(r_loc,ithr) = self%insert_cone%within(istate_com, self%assgn_map(i_loc)%iproj, &
                        &self%assgn_map(i_loc)%inpl, [self%assgn_map(i_loc)%x, self%assgn_map(i_loc)%y], proj_r, &
                        &self%candidate_store%candidates(pos_c(r_loc,ithr))%inpl, &
                        &[self%candidate_store%candidates(pos_c(r_loc,ithr))%x, self%candidate_store%candidates(pos_c(r_loc,ithr))%y])
                enddo
                call top_posterior_extras(n_loc, dists_c(1:n_loc,ithr), temperature_or_argmin(self%temps(i_loc)), &
                    &eligible(1:n_loc,ithr), rcom, kmax, PROB_INSERT_WMIN, nkeep(i_loc), kinds(:,ithr), &
                    &kw(:,i_loc), nelig(i_loc))
                ! the extras as store positions, which the serial pass reads without gathering the row again
                do k = 2,nkeep(i_loc)
                    kpos(k,i_loc) = pos_c(kinds(k,ithr),ithr)
                enddo
            enddo
            !$omp end parallel do
            do i_loc = i_first,i_last
                do k = 2,nkeep(i_loc)
                    cands(k-1) = self%candidate_store%candidates(kpos(k,i_loc))
                enddo
                call self%insert_tab%add(i_loc, kw(1,i_loc), nkeep(i_loc) - 1, cands(1:nkeep(i_loc)-1), &
                    &kw(2:nkeep(i_loc),i_loc), nelig(i_loc))
            enddo
            deallocate(kpos, kinds, nkeep, nelig, pos_c, kw, dists_c, eligible)
        end subroutine select_extras

        ! the particle's pooled row: into dists_row/pos_row its valid candidates of every state in store order, with
        ! the position of the best (the first of equal minima); none without a valid candidate
        subroutine gather_pooled_row( i_row, dists_row, pos_row, n_row, ibest_row )
            integer, intent(in)    :: i_row
            real,    intent(inout) :: dists_row(:)
            integer, intent(inout) :: pos_row(:)
            integer, intent(out)   :: n_row, ibest_row
            call gather_row(i_row, 0, dists_row, pos_row, n_row, ibest_row)
        end subroutine gather_pooled_row

        ! the particle's row of state istate_row: its valid candidates of that state in store order, with the position
        ! of the best
        subroutine gather_state_row( i_row, istate_row, dists_row, pos_row, n_row, ibest_row )
            integer, intent(in)    :: i_row, istate_row
            real,    intent(inout) :: dists_row(:)
            integer, intent(inout) :: pos_row(:)
            integer, intent(out)   :: n_row, ibest_row
            call gather_row(i_row, istate_row, dists_row, pos_row, n_row, ibest_row)
        end subroutine gather_state_row

        ! the valid candidates of the particle's store of state istate_row (0: every state)
        subroutine gather_row( i_row, istate_row, dists_row, pos_row, n_row, ibest_row )
            integer, intent(in)    :: i_row, istate_row
            real,    intent(inout) :: dists_row(:)
            integer, intent(inout) :: pos_row(:)
            integer, intent(out)   :: n_row, ibest_row
            integer :: pos_loc, ri_loc
            real    :: best_loc
            n_row     = 0
            ibest_row = 0
            best_loc  = huge(1.0)
            do pos_loc = int(self%candidate_store%offsets(i_row)), int(self%candidate_store%offsets(i_row+1))-1
                ri_loc = valid_compact_ref(pos_loc)
                if( ri_loc < 1 ) cycle
                if( istate_row > 0 )then
                    if( self%ref_state(ri_loc) /= istate_row ) cycle
                endif
                n_row            = n_row + 1
                dists_row(n_row) = self%candidate_store%candidates(pos_loc)%dist
                pos_row(n_row)   = pos_loc
                if( dists_row(n_row) < best_loc )then
                    best_loc  = dists_row(n_row)
                    ibest_row = n_row
                endif
            enddo
        end subroutine gather_row

        ! the compact reference of a store entry when it is a valid candidate (an active reference with an
        ! in-plane index), 0 otherwise
        integer function valid_compact_ref( pos_loc ) result(ri_loc)
            integer, intent(in) :: pos_loc
            ri_loc = self%full_to_compact_ref(self%candidate_store%candidates(pos_loc)%iref)
            if( ri_loc < 1 .or. ri_loc > self%nrefs )then
                ri_loc = 0
                return
            endif
            if( self%candidate_store%candidates(pos_loc)%inpl <= 0 ) ri_loc = 0
        end function valid_compact_ref

        ! the particle holds at least one valid candidate
        logical function has_valid_candidate( iptcl_loc ) result( l_valid )
            integer, intent(in) :: iptcl_loc
            integer :: pos_loc
            l_valid = .false.
            do pos_loc = int(self%candidate_store%offsets(iptcl_loc)), int(self%candidate_store%offsets(iptcl_loc+1))-1
                if( valid_compact_ref(pos_loc) > 0 )then
                    l_valid = .true.
                    return
                endif
            enddo
        end function has_valid_candidate

        real function search_frac(iptcl_loc)
            integer, intent(in) :: iptcl_loc
            if( self%l_direct_stoch_neigh .and. self%nrefs > 0 )then
                search_frac = 100.0 * real(particle_evaluated_count(iptcl_loc)) / real(self%nrefs)
            else
                search_frac = 100.0
            endif
        end function search_frac

        integer function particle_evaluated_count(iptcl_loc) result(nevaluated)
            integer, intent(in) :: iptcl_loc
            integer :: pos_loc
            nevaluated = 0
            do pos_loc = int(self%candidate_store%offsets(iptcl_loc)),&
                &int(self%candidate_store%offsets(iptcl_loc+1))-1
                if( self%candidate_store%candidates(pos_loc)%inpl > 0 ) nevaluated = nevaluated + 1
            enddo
        end function particle_evaluated_count

        integer function find_candidate_position(iptcl_loc, iref_loc) result(pos_found)
            integer, intent(in) :: iptcl_loc, iref_loc
            integer :: pos_loc, first_loc, last_loc
            pos_found = 0
            first_loc = int(self%candidate_store%offsets(iptcl_loc))
            last_loc  = int(self%candidate_store%offsets(iptcl_loc+1)) - 1
            do pos_loc = first_loc,last_loc
                if( self%full_to_compact_ref(self%candidate_store%candidates(pos_loc)%iref) == iref_loc )then
                    pos_found = pos_loc
                    return
                endif
            enddo
        end function find_candidate_position

        ! a particle without a valid candidate is re-seeded at its previous orientation (its state's reference
        ! at its closest direction), scored at the seed shift with the posterior in-plane draw of the fill. A
        ! particle whose row is empty (no reference within its cone) has no slot of its own and keeps its orientation
        subroutine seed_fallback_if_empty(iptcl_loc)
            integer, intent(in) :: iptcl_loc
            type(ori) :: o_prev
            integer   :: istate_loc, iproj_loc, irot_loc, fallback_state, fallback_proj, fallback_ref_full
            integer   :: ri_loc, fallback_ref_loc
            real      :: sh_seed(2), dist
            if( has_valid_candidate(iptcl_loc) ) return
            if( self%candidate_store%offsets(iptcl_loc+1) <= self%candidate_store%offsets(iptcl_loc) ) return
            call self%b_ptr%spproj_field%get_ori(self%pinds(iptcl_loc), o_prev)
            istate_loc = o_prev%get_state()
            if( istate_loc < 1 .or. istate_loc > self%p_ptr%nstates ) istate_loc = 1
            iproj_loc = closest_direction(self%b_ptr%eulspace, o_prev)
            iproj_loc = max(1, min(self%p_ptr%nspace, iproj_loc))
            fallback_ref_loc = 0
            do ri_loc = 1, self%nrefs
                if( self%ref_state(ri_loc) == istate_loc .and. self%ref_proj(ri_loc) == iproj_loc )then
                    fallback_ref_loc = ri_loc
                    exit
                endif
            enddo
            if( fallback_ref_loc == 0 )then
                do ri_loc = 1, self%nrefs
                    if( self%ref_state(ri_loc) == istate_loc )then
                        fallback_ref_loc = ri_loc
                        exit
                    endif
                enddo
            endif
            if( fallback_ref_loc == 0 )then
                ! previous state is no longer active (e.g. a state emptied mid-run);
                ! leave this particle unseeded so its orientation is kept unchanged
                call o_prev%kill
                return
            endif
            candidate_pos = find_candidate_position(iptcl_loc, fallback_ref_loc)
            if( candidate_pos < 1 ) candidate_pos = int(self%candidate_store%offsets(iptcl_loc))
            if( self%candidate_store%candidates(candidate_pos)%inpl <= 0 )then
                fallback_state    = self%ref_state(fallback_ref_loc)
                fallback_proj     = self%ref_proj(fallback_ref_loc)
                fallback_ref_full = (fallback_state-1)*self%p_ptr%nspace + fallback_proj
                sh_seed = 0.
                if( l_seed_fallback_shift ) sh_seed = o_prev%get_2Dshift()
                call self%b_ptr%pftc%gen_posterior_val(fallback_ref_full, self%pinds(iptcl_loc), sh_seed,&
                    &self%b_ptr%pftc%ptcl_posterior_temp(self%pinds(iptcl_loc)), dist, irot_loc)
                if( irot_loc < 1 .or. irot_loc > self%b_ptr%pftc%get_nrots() ) irot_loc = 1
                self%candidate_store%candidates(candidate_pos)%iref   = self%ref_full(fallback_ref_loc)
                self%candidate_store%candidates(candidate_pos)%dist   = dist
                self%candidate_store%candidates(candidate_pos)%inpl   = irot_loc
                self%candidate_store%candidates(candidate_pos)%x      = sh_seed(1)
                self%candidate_store%candidates(candidate_pos)%y      = sh_seed(2)
                self%candidate_store%candidates(candidate_pos)%has_sh = self%p_ptr%l_doshift
            endif
            call o_prev%kill
        end subroutine seed_fallback_if_empty

    end subroutine assign_rows_neigh

    ! COMMON STOCHASTIC/SUBSPACE ROUTINES

    ! Reads the previous orientation metadata for one particle
    subroutine get_particle_context( self, iptcl, o_prev, prev_state, prev_proj )
        class(eul_prob_tab_neigh), intent(in)    :: self
        integer,                   intent(in)    :: iptcl
        type(ori),                 intent(inout) :: o_prev
        integer,                   intent(out)   :: prev_state, prev_proj
        call self%b_ptr%spproj_field%get_ori(iptcl, o_prev)
        prev_state = o_prev%get_state()
        prev_proj  = closest_direction(self%b_ptr%eulspace, o_prev)
    end subroutine get_particle_context

    ! Records one particle vs. ref evaluation result in its thread-owned buffer.
    subroutine record_sparse_eval( self, i, ithr, ri, dist, irot, x, y, has_sh, sdev )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer,                   intent(in)    :: i, ithr, ri, irot
        real,                      intent(in)    :: dist, x, y
        logical,                   intent(in)    :: has_sh
        real, optional,            intent(in)    :: sdev
        type(prob_candidate) :: candidate
        candidate%iref   = self%ref_full(ri)
        candidate%dist   = dist
        candidate%inpl   = irot
        candidate%x      = x
        candidate%y      = y
        candidate%has_sh = has_sh
        if( present(sdev) ) candidate%sdev = sdev
        call self%candidate_buffers(ithr)%append_or_replace(i, candidate)
    end subroutine record_sparse_eval

    ! Minimizes shift at the previous best orientation
    ! the cost record of one neighbourhood fill (bench file): the wall time of the parallel region, thread-seconds of
    ! the seed, the score loop and the refinement, references scored, shifted particle memos built, and the search
    ! objects' counters
    subroutine record_neigh_fill_profile( self, grad_obj, wall, ts_seed, ts_score, ts_refine, nscored, nbank, nfilled,&
        &grad_disk )
        class(eul_prob_tab_neigh),        intent(inout) :: self
        type(pftc_shsrch_grad),           intent(inout) :: grad_obj(:)
        type(pftc_shsrch_grad), optional, intent(inout) :: grad_disk(:)
        real(dp),                         intent(in)    :: wall, ts_seed(:), ts_score(:), ts_refine(:)
        integer(int64),                   intent(in)    :: nscored(:), nbank(:)
        integer,                          intent(in)    :: nfilled
        integer(int64) :: obj_ithr, grad_ithr, alt_ithr, grid_ithr, min_ithr, scans_ithr(2)
        real(dp)       :: secs_ithr(3)
        integer        :: ithr
        self%fill_profile%wall_region = self%fill_profile%wall_region + wall
        self%fill_profile%ts_seed     = self%fill_profile%ts_seed     + sum(ts_seed)
        self%fill_profile%ts_score    = self%fill_profile%ts_score    + sum(ts_score)
        self%fill_profile%ts_refine   = self%fill_profile%ts_refine   + sum(ts_refine)
        self%fill_profile%nthr        = nthr_glob
        self%fill_profile%nrots       = self%b_ptr%pftc%get_nrots()
        self%fill_profile%nptcls      = self%fill_profile%nptcls  + int(nfilled, int64)
        self%fill_profile%nscored     = self%fill_profile%nscored + sum(nscored)
        self%fill_profile%bank_builds = self%fill_profile%bank_builds + sum(nbank)
        if( .not. self%p_ptr%l_doshift ) return
        do ithr = 1,size(grad_obj)
            call grad_obj(ithr)%get_profile(obj_ithr, grad_ithr, alt_ithr, grid_ithr, min_ithr)
            self%fill_profile%objective_evals = self%fill_profile%objective_evals + obj_ithr
            self%fill_profile%gradient_evals  = self%fill_profile%gradient_evals  + grad_ithr
            self%fill_profile%alternations    = self%fill_profile%alternations    + alt_ithr
            self%fill_profile%grid_points     = self%fill_profile%grid_points     + grid_ithr
            self%fill_profile%minimize_calls  = self%fill_profile%minimize_calls  + min_ithr
            call grad_obj(ithr)%get_scan_profile(scans_ithr, secs_ithr)
            self%fill_profile%scans      = self%fill_profile%scans      + scans_ithr
            self%fill_profile%scan_times = self%fill_profile%scan_times + secs_ithr
            self%disk_ntable = self%disk_ntable + grad_obj(ithr)%get_disk_rejects()
        enddo
        if( .not. present(grad_disk) ) return
        if( .not. self%p_ptr%l_centring ) return
        do ithr = 1,size(grad_disk)
            call grad_disk(ithr)%get_profile(obj_ithr, grad_ithr, alt_ithr, grid_ithr, min_ithr)
            self%fill_profile%objective_evals = self%fill_profile%objective_evals + obj_ithr
            self%fill_profile%gradient_evals  = self%fill_profile%gradient_evals  + grad_ithr
            self%fill_profile%alternations    = self%fill_profile%alternations    + alt_ithr
            self%fill_profile%grid_points     = self%fill_profile%grid_points     + grid_ithr
            self%fill_profile%minimize_calls  = self%fill_profile%minimize_calls  + min_ithr
            call grad_disk(ithr)%get_scan_profile(scans_ithr, secs_ithr)
            self%fill_profile%scans      = self%fill_profile%scans      + scans_ithr
            self%fill_profile%scan_times = self%fill_profile%scan_times + secs_ithr
            self%disk_ntable = self%disk_ntable + grad_disk(ithr)%get_disk_rejects()
        enddo
    end subroutine record_neigh_fill_profile

    subroutine estimate_shift_seed( self, grad_obj, ithr, iptcl, prev_state, prev_proj, o_prev, l_with_shift, shift_seed )
        class(eul_prob_tab_neigh), intent(inout) :: self
        type(pftc_shsrch_grad),    intent(inout) :: grad_obj(:)
        integer,                   intent(in)    :: ithr, iptcl, prev_state, prev_proj
        type(ori),                 intent(inout) :: o_prev
        logical,                   intent(in)    :: l_with_shift
        real,                      intent(inout) :: shift_seed(3)
        integer :: irot, iref
        real    :: euls_prev(3)
        shift_seed = 0.
        if( .not. l_with_shift ) return
        if( prev_state >= 1 .and. prev_state <= self%p_ptr%nstates .and.&
            &prev_proj >= 1 .and. prev_proj <= self%p_ptr%nspace )then
            if( self%state_exists(prev_state) )then
                ! the previous in-plane rotation about the previous direction (the angle sits in e1 at a pole)
                euls_prev = euler_about_cell(o_prev%get_euler(), self%b_ptr%eulspace%get_euler(prev_proj))
                irot = self%b_ptr%pftc%get_roind(360. - euls_prev(3))
                iref = (prev_state-1)*self%p_ptr%nspace + prev_proj
                call grad_obj(ithr)%set_indices(iref, iptcl)
                shift_seed = grad_obj(ithr)%minimize(irot=irot, sh_rot=.false.)
                if( irot == 0 )then
                    shift_seed(2:3) = 0.
                else
                    ! one particle-frame shift from here on: the estimate converted at the rotation it ended at
                    shift_seed(2:3) = shift_ref2ptcl(shift_seed(2:3), self%b_ptr%pftc%get_rot(irot))
                endif
            endif
        endif
    end subroutine estimate_shift_seed

    ! the per-thread memo of the particle shifted by its particle-frame seed, which every reference of the particle is
    ! scored against (a seed below SHERRSQ scores against the plain particle memo)
    ! the coarse maps of a fill (shift_sigma > 0): the disk of three sigma (disk_radius_px) and the window of trs,
    ! with each map's radial step, the box of the refinement about a cell
    subroutine setup_shiftmap_neigh( self, prior_w, k_joint_inpl_screen, step_win, step_disk )
        class(eul_prob_tab_neigh), intent(inout) :: self
        real(dp),                  intent(out)   :: prior_w
        integer,                   intent(out)   :: k_joint_inpl_screen
        real,                      intent(out)   :: step_win, step_disk
        real(dp) :: sigma_px
        if( .not. (self%p_ptr%prob_beta > 0.) ) THROW_HARD('the shift map draws at prob_beta x T: prob_beta must be positive')
        sigma_px = real(self%p_ptr%shift_sigma, dp) / real(self%p_ptr%smpd, dp)
        call self%b_ptr%pftc%setup_shiftmaps(sigma_px, real(disk_radius_px(self%p_ptr%shift_sigma, self%p_ptr%smpd,&
            &self%p_ptr%box), dp), real(self%p_ptr%trs, dp), prior_w, k_joint_inpl_screen)
        step_win  = real(norm2(self%b_ptr%pftc%shiftmap_shift(SHIFTMAP_WINDOW, 2, 1) -&
            &self%b_ptr%pftc%shiftmap_shift(SHIFTMAP_WINDOW, 1, 1)))
        step_disk = real(norm2(self%b_ptr%pftc%shiftmap_shift(SHIFTMAP_JOINT_INPL_SCREEN, 2, 1) -&
            &self%b_ptr%pftc%shiftmap_shift(SHIFTMAP_JOINT_INPL_SCREEN, 1, 1)))
    end subroutine setup_shiftmap_neigh

    subroutine alloc_seed_bank( self, seed_bank )
        class(eul_prob_tab_neigh), intent(in)    :: self
        complex(sp), allocatable,  intent(inout) :: seed_bank(:,:,:)
        integer :: kfromto(2)
        kfromto = self%b_ptr%pftc%get_kfromto()
        allocate(seed_bank(2*(kfromto(2)-kfromto(1)+1), self%b_ptr%pftc%get_pftsz()+1, nthr_glob))
    end subroutine alloc_seed_bank

    ! shifts the particle once by its seed (l_bank: the bank holds it) and counts the memos built
    subroutine memoize_seed_bank( self, iptcl, shift_seed, bank, l_bank, nbank )
        class(eul_prob_tab_neigh), intent(in)    :: self
        integer,                   intent(in)    :: iptcl
        real,                      intent(in)    :: shift_seed(3)
        complex(sp),               intent(inout) :: bank(:,:)
        logical,                   intent(out)   :: l_bank
        integer(int64),            intent(inout) :: nbank
        l_bank = sum(shift_seed(2:3)**2) > SHERRSQ
        if( .not. l_bank ) return
        call self%b_ptr%pftc%memoize_shifted_ptcl(iptcl, shift_seed(2:3), bank)
        nbank = nbank + 1_int64
    end subroutine memoize_seed_bank

    ! one reference scored against the particle shifted by shift_xy (particle frame): from the seed bank when it holds
    ! the shifted particle, with the angular Nyquist bin, otherwise by the shifted-reference kernel. The in-plane
    ! rotation is drawn from the row's tempered posterior at the particle's temperature over every grid rotation;
    ! corr is exp(-dist); dmin is the row's least loss over the rotations (under the map path, where the particle is
    ! not shifted, the stored shift's best that minimize_in_cell compares with: its origin_corr)
    subroutine score_seeded_ref( self, full_ref, iptcl, shift_xy, bank, l_bank, dist, corr, irot, dmin )
        class(eul_prob_tab_neigh), intent(in)  :: self
        integer,                   intent(in)  :: full_ref, iptcl
        real,                      intent(in)  :: shift_xy(2)
        complex(sp),               intent(in)  :: bank(:,:)
        logical,                   intent(in)  :: l_bank
        real,                      intent(out) :: dist, corr
        integer,                   intent(out) :: irot
        real,                      intent(out) :: dmin
        if( l_bank )then
            call self%b_ptr%pftc%gen_posterior_val_bank(full_ref, iptcl, bank,&
                &self%b_ptr%pftc%ptcl_posterior_temp(iptcl), dist, irot, dmin=dmin)
        else
            call self%b_ptr%pftc%gen_posterior_val(full_ref, iptcl, shift_xy,&
                &self%b_ptr%pftc%ptcl_posterior_temp(iptcl), dist, irot, dmin=dmin)
        endif
        corr = eulprob_corr_switch(dist, self%p_ptr%cc_objfun)
    end subroutine score_seeded_ref

    ! Optimizes shift & rotation on the top-npeaks_inpl references
    ! the shifts of the best candidates per state: the windowed refinement from the seed, or under the key (l_map)
    ! the refinement in a box about a coarse map's optimum (kept if it beat the origin, or the cell if it beats the
    ! candidate's row): the window map at the best candidates; for a particle on the disk (l_disk) the joint in-plane screen of the
    ! state's candidates holding JOINT_INPL_SCREEN_QUANTILE of its posterior at the origin with the disk map under the prior,
    ! the best of the joint in-plane screen refined in the disk's search object
    subroutine refine_best_neighbors( self, ew, grad_obj, l_seed_sh_first, max_refs_to_refine,&
        &i, ithr, iptcl, shift_seed, neval, l_map, k_joint_inpl_screen, step_win, step_disk, l_disk, l_prior, grad_disk, prior_w)
        class(eul_prob_tab_neigh),      intent(inout) :: self
        type(eval_ws),                  intent(inout) :: ew
        type(pftc_shsrch_grad), target, intent(inout) :: grad_obj(:), grad_disk(:)
        logical,                        intent(in)    :: l_seed_sh_first
        integer,                        intent(in)    :: max_refs_to_refine, i, ithr, iptcl, neval
        real,                           intent(in)    :: shift_seed(3)
        logical,                        intent(in)    :: l_map, l_disk, l_prior
        integer,                        intent(in)    :: k_joint_inpl_screen
        real,                           intent(in)    :: step_win, step_disk
        real(dp),                       intent(in)    :: prior_w
        type(pftc_shsrch_grad), pointer :: gso
        integer  :: nrefs_to_refine, nstate_eval, j, k, eval_slot, ri, istate, iproj, irot, irho, ialpha, imap, ncandidates
        integer  :: si, state_eval, candidate_pool(neval), scr_irot(neval), loc(1)
        real     :: refined_shift(3), xy_start(2), loss_cell, dist, sdev, step, dists_sorted(neval)
        real     :: scr_xy(2,neval), scr_loss(neval), scr_sdev(neval), width_best(max(1,max_refs_to_refine))
        real(dp) :: temp_s, temp_i, prior_w_map
        logical  :: l_cont_refined
        ew%best_evals(:,ithr) = 0
        if( neval <= 0 ) return
        gso         => grad_obj(ithr)
        imap        = SHIFTMAP_WINDOW
        prior_w_map = 0.d0
        step        = step_win
        if( l_map )then
            temp_s = real(self%p_ptr%prob_beta, dp) * real(posterior_temperature(&
                &self%b_ptr%pftc%wsqsum_ptcl_band(iptcl, k_joint_inpl_screen), self%b_ptr%pftc%get_pftsz()), dp)
            temp_i = real(self%p_ptr%prob_beta, dp) * real(self%temps(i), dp)
            if( l_disk )then
                imap        = SHIFTMAP_JOINT_INPL_SCREEN
                if( l_prior ) prior_w_map = prior_w
                step        = step_disk
                gso         => grad_disk(ithr)
            endif
        endif
        do si = 1, self%nstates
            state_eval = self%ssinds(si)
            ew%state_eval_dists(1:neval,ithr) = huge(1.0)
            nstate_eval = 0
            do j = 1, neval
                ri = ew%evaluated_ref_ids(j,ithr)
                if( ri < 1 ) cycle
                if( self%ref_state(ri) /= state_eval ) cycle
                nstate_eval = nstate_eval + 1
                ew%state_eval_dists(j,ithr) = ew%evaluated_ref_dists(j,ithr)
            enddo
            nrefs_to_refine = min(max_refs_to_refine, nstate_eval)
            if( nrefs_to_refine < 1 ) cycle
            if( l_map .and. l_disk )then
                ! the joint in-plane screen over the state's candidates (their slots), then the best of the joint in-plane screen
                candidate_pool(1:nstate_eval)         = minnloc(ew%state_eval_dists(1:neval,ithr), nstate_eval)
                dists_sorted(1:nstate_eval) = ew%state_eval_dists(candidate_pool(1:nstate_eval),ithr)
                ncandidates = min(nstate_eval, max(2 * nrefs_to_refine,&
                    &candidate_pool_size(dists_sorted(1:nstate_eval), nstate_eval, temp_i)))
                scr_loss = huge(1.0)
                width_best = huge(1.)
                do k = 1, ncandidates
                    eval_slot = candidate_pool(k)
                    if( eval_slot < 1 ) cycle
                    ri = ew%evaluated_ref_ids(eval_slot,ithr)
                    if( ri < 1 ) cycle
                    call self%b_ptr%pftc%gen_shiftmap(imap, self%ref_full(ri), iptcl)
                    call self%b_ptr%pftc%shiftmap_mode(imap, temp_s, prior_w_map, &
                        &irot, irho, ialpha, loss_cell, &
                        &temp_phys=temp_s / real(self%p_ptr%prob_beta, dp), sdev=scr_sdev(eval_slot), &
                        &width_cutoff=maxval(width_best(1:nrefs_to_refine)))
                    call update_joint_inpl_screen_best(loss_cell, width_best(1:nrefs_to_refine))
                    scr_irot(eval_slot) = irot
                    scr_xy(:,eval_slot) = real(self%b_ptr%pftc%shiftmap_shift(imap, irho, ialpha))
                    scr_loss(eval_slot) = loss_cell
                enddo
                do j = 1, nrefs_to_refine
                    loc       = minloc(scr_loss)
                    eval_slot = loc(1)
                    if( scr_loss(eval_slot) >= huge(1.0)/2. ) exit
                    ri = ew%evaluated_ref_ids(eval_slot,ithr)
                    call gso%set_indices(self%ref_full(ri), iptcl)
                    irot = scr_irot(eval_slot)
                    call gso%minimize_in_cell(irot, scr_xy(:,eval_slot), step, refined_shift, l_cont_refined,&
                        &disk_radius=disk_radius_px(self%p_ptr%shift_sigma, self%p_ptr%smpd, self%p_ptr%box),&
                        &origin_corr=origin_best(eval_slot))
                    dist = eulprob_dist_switch(refined_shift(1), self%p_ptr%cc_objfun)
                    if( self%p_ptr%l_cont_view .or. l_cont_refined .or. dist < ew%evaluated_ref_dists(eval_slot,ithr) )then
                        call record_sparse_eval(self, i, ithr, ri, dist, irot, refined_shift(2), refined_shift(3), .true.,&
                            &scr_sdev(eval_slot))
                    endif
                    scr_loss(eval_slot) = huge(1.0)
                enddo
                cycle
            endif
            ew%best_evals(1:nrefs_to_refine,ithr) = &
                &minnloc(ew%state_eval_dists(1:neval,ithr), nrefs_to_refine)
            do j = 1, nrefs_to_refine
                eval_slot = ew%best_evals(j,ithr)
                if( eval_slot < 1 ) cycle
                ri = ew%evaluated_ref_ids(eval_slot,ithr)
                if( ri < 1 ) cycle
                istate = self%ref_state(ri)
                iproj  = self%ref_proj(ri)
                call gso%set_indices(self%ref_full(ri), iptcl)
                irot = self%candidate_buffers(ithr)%get_inpl(i, self%ref_full(ri))
                if( l_map )then
                    call self%b_ptr%pftc%gen_shiftmap(SHIFTMAP_WINDOW, self%ref_full(ri), iptcl)
                    call self%b_ptr%pftc%shiftmap_mode(SHIFTMAP_WINDOW, temp_s, 0.d0, &
                        &irot, irho, ialpha, loss_cell, &
                        &temp_phys=temp_s / real(self%p_ptr%prob_beta, dp), sdev=sdev)
                    xy_start = real(self%b_ptr%pftc%shiftmap_shift(SHIFTMAP_WINDOW, irho, ialpha))
                    call gso%minimize_in_cell(irot, xy_start, step_win, refined_shift, l_cont_refined,&
                        &origin_corr=origin_best(eval_slot))
                    dist = eulprob_dist_switch(refined_shift(1), self%p_ptr%cc_objfun)
                    if( self%p_ptr%l_cont_view .or. l_cont_refined .or. dist < ew%evaluated_ref_dists(eval_slot,ithr) )then
                        call record_sparse_eval(self, i, ithr, ri, dist, irot, refined_shift(2), refined_shift(3), .true., sdev)
                    endif
                    cycle
                endif
                if( l_seed_sh_first )then
                    refined_shift = seeded_window_refine(gso, self%b_ptr%pftc, shift_seed(2:3), irot, self%p_ptr%trs)
                else
                    refined_shift = gso%minimize(irot=irot, sh_rot=.true.)
                endif
                if( irot > 0 )then
                    call record_sparse_eval(self, i, ithr, ri, &
                        &eulprob_dist_switch(refined_shift(1), self%p_ptr%cc_objfun), &
                        &irot, refined_shift(2), refined_shift(3), .true.)
                endif
            enddo
        enddo

    contains

        ! the stored shift's best over the rotations of an evaluated candidate, from the row its scoring kept (under
        ! the map path the candidates are scored unshifted: no seed): exp(-loss) as minimize_in_cell's scan gives it,
        ! a negative loss being rounding
        real function origin_best( slot )
            integer, intent(in) :: slot
            origin_best = eulprob_corr_switch(max(0., ew%evaluated_ref_dmins(slot,ithr)), self%p_ptr%cc_objfun)
        end function origin_best

    end subroutine refine_best_neighbors

    ! DESTRUCTOR

    subroutine kill_neigh( self )
        class(eul_prob_tab_neigh), intent(inout) :: self
        integer :: ithr
        if( allocated(self%candidate_buffers) )then
            do ithr = 1,size(self%candidate_buffers)
                call self%candidate_buffers(ithr)%kill
            enddo
            deallocate(self%candidate_buffers)
        endif
        call self%candidate_store%kill
        if( allocated(self%candidate_fill_counts) ) deallocate(self%candidate_fill_counts)
        if( allocated(self%cell_radius)           ) deallocate(self%cell_radius)
        call kill_batch_views(self)
        if( allocated(self%view_grid_state) ) deallocate(self%view_grid_state)
        self%l_direct_stoch_neigh = .false.
        self%match_form = NEIGH_MATCH_NONE
        self%nkept = 0
        call self%eul_prob_tab%kill
    end subroutine kill_neigh

    ! EVAL_WS bound procedures

    ! Allocates all stochastic-path arrays
    subroutine alloc_eval_stoch_ws( self, nrefs, nstates, nspace, max_refine, nthr )
        class(eval_ws), intent(inout) :: self
        integer,        intent(in)    :: nrefs, nstates, nspace, max_refine, nthr
        call self%dealloc_eval_ws
        allocate(self%best_evals(max(1,max_refine),nthr), self%evaluated_ref_ids(nrefs,nthr), source=0)
        allocate(self%fullref_to_sparse_ref(nstates*nspace), source=0)
        allocate(self%evaluated_ref_dists(nrefs,nthr), source=huge(1.0))
        allocate(self%evaluated_ref_dmins(nrefs,nthr), source=huge(1.0))
        allocate(self%state_eval_dists(nrefs,nthr),    source=huge(1.0))
    end subroutine alloc_eval_stoch_ws

    ! Allocates all subspace-path arrays
    subroutine alloc_eval_subspace_ws( self, nrefs, nstates, nspace, nsubs, max_refine, nthr )
        class(eval_ws), intent(inout) :: self
        integer,        intent(in)    :: nrefs, nstates, nspace, nsubs, max_refine, nthr
        call self%dealloc_eval_ws
        allocate(self%best_evals(max(1,max_refine),nthr), self%evaluated_ref_ids(nrefs,nthr), source=0)
        allocate(self%fullref_to_sparse_ref(nstates*nspace), source=0)
        allocate(self%sub_ref_counts(nsubs,nstates), self%sub_ref_offsets(nsubs,nstates),&
            &self%sub_ref_list(nrefs), source=0)
        allocate(self%evaluated_ref_dists(nrefs,nthr), source=huge(1.0))
        allocate(self%evaluated_ref_dmins(nrefs,nthr), source=huge(1.0))
        allocate(self%state_eval_dists(nrefs,nthr),    source=huge(1.0))
    end subroutine alloc_eval_subspace_ws

    ! Allocates and initialises eval_ws arrays required by the direct stochastic path.
    subroutine init_eval_stoch_ws( self, tabneigh, max_refs_to_refine )
        class(eval_ws),            intent(inout) :: self
        class(eul_prob_tab_neigh), intent(in)    :: tabneigh
        integer,                   intent(in)    :: max_refs_to_refine
        integer :: iref, iref_full
        call self%alloc_eval_stoch_ws(tabneigh%nrefs, tabneigh%p_ptr%nstates, tabneigh%p_ptr%nspace, max_refs_to_refine, nthr_glob)
        do iref = 1, tabneigh%nrefs
            iref_full = tabneigh%ref_full(iref)
            if( iref_full >= 1 .and. iref_full <= size(self%fullref_to_sparse_ref) )&
                &self%fullref_to_sparse_ref(iref_full) = iref
        enddo
    end subroutine init_eval_stoch_ws

    ! Allocates and initialises eval_ws arrays required by the subspace neighborhood path.
    subroutine init_eval_subspace_ws( self, tabneigh, nsubs, max_refs_to_refine )
        class(eval_ws),            intent(inout) :: self
        class(eul_prob_tab_neigh), intent(in)    :: tabneigh
        integer,                   intent(in)    :: nsubs, max_refs_to_refine
        integer :: i, ri, istate, isub, iref, iref_full
        call self%alloc_eval_subspace_ws(tabneigh%nrefs, tabneigh%p_ptr%nstates, tabneigh%p_ptr%nspace,&
            &nsubs, max_refs_to_refine, nthr_glob)
        do iref = 1, tabneigh%nrefs
            iref_full = tabneigh%ref_full(iref)
            if( iref_full >= 1 .and. iref_full <= size(self%fullref_to_sparse_ref) )&
                &self%fullref_to_sparse_ref(iref_full) = iref
        enddo
        do ri = 1,tabneigh%nrefs
            istate = tabneigh%ref_state(ri)
            isub   = tabneigh%b_ptr%subspace_full2sub_map(tabneigh%ref_proj(ri))
            if( isub < 1 .or. isub > nsubs ) cycle
            self%sub_ref_counts(isub,istate) = self%sub_ref_counts(isub,istate) + 1
        enddo
        i = 1
        do istate = 1,tabneigh%p_ptr%nstates
            do isub = 1,nsubs
                self%sub_ref_offsets(isub,istate) = i
                i = i + self%sub_ref_counts(isub,istate)
            enddo
        enddo
        self%sub_ref_counts = 0
        do ri = 1,tabneigh%nrefs
            istate = tabneigh%ref_state(ri)
            isub   = tabneigh%b_ptr%subspace_full2sub_map(tabneigh%ref_proj(ri))
            if( isub < 1 .or. isub > nsubs ) cycle
            i = self%sub_ref_offsets(isub,istate) + self%sub_ref_counts(isub,istate)
            self%sub_ref_list(i) = ri
            self%sub_ref_counts(isub,istate) = self%sub_ref_counts(isub,istate) + 1
        enddo
    end subroutine init_eval_subspace_ws

    ! Deallocates all allocatable fields of an eval_ws workspace
    subroutine dealloc_eval_ws( self )
        class(eval_ws), intent(inout) :: self
        if( allocated(self%evaluated_ref_ids)     ) deallocate(self%evaluated_ref_ids)
        if( allocated(self%best_evals)            ) deallocate(self%best_evals)
        if( allocated(self%fullref_to_sparse_ref) ) deallocate(self%fullref_to_sparse_ref)
        if( allocated(self%evaluated_ref_dists)   ) deallocate(self%evaluated_ref_dists)
        if( allocated(self%evaluated_ref_dmins)   ) deallocate(self%evaluated_ref_dmins)
        if( allocated(self%state_eval_dists)      ) deallocate(self%state_eval_dists)
        if( allocated(self%sub_ref_counts)        ) deallocate(self%sub_ref_counts)
        if( allocated(self%sub_ref_offsets)       ) deallocate(self%sub_ref_offsets)
        if( allocated(self%sub_ref_list)          ) deallocate(self%sub_ref_list)
    end subroutine dealloc_eval_ws

    ! COARSE_SEARCH_WS bound procedures

    ! Allocates all arrays of a coarse_search_ws workspace for the subspace path.
    subroutine alloc_coarse_ws( self, npeak_target, npooled_capacity, nstates, nthr )
        class(coarse_search_ws), intent(inout) :: self
        integer,                 intent(in)    :: npeak_target, npooled_capacity, nstates, nthr
        call self%dealloc_coarse_ws
        allocate(self%peak_subspace_dists(npeak_target,nstates,nthr), source=huge(1.0))
        allocate(self%peak_subspace_inds(npeak_target,nstates,nthr),  source=0)
        allocate(self%pooled_sub_inds(npooled_capacity,nstates,nthr), source=0)
        allocate(self%pooled_sub_count(nstates,nthr),                 source=0)
        allocate(self%peak_subspace_count(nstates,nthr),              source=0)
    end subroutine alloc_coarse_ws

    ! Safely deallocates all allocatable fields of a coarse_search_ws workspace.
    subroutine dealloc_coarse_ws( self )
        class(coarse_search_ws), intent(inout) :: self
        if( allocated(self%peak_subspace_count) ) deallocate(self%peak_subspace_count)
        if( allocated(self%pooled_sub_count)    ) deallocate(self%pooled_sub_count)
        if( allocated(self%pooled_sub_inds)     ) deallocate(self%pooled_sub_inds)
        if( allocated(self%peak_subspace_inds)  ) deallocate(self%peak_subspace_inds)
        if( allocated(self%peak_subspace_dists) ) deallocate(self%peak_subspace_dists)
    end subroutine dealloc_coarse_ws

end module simple_eul_prob_tab_neigh
