!@descr: the dense 3D probability table's fill: the data of a range's fill, its set-up, the stages, its counters
! A route (eul_prob_fill's extensions: the CPU route's blocks, the device's tiles) sets the fill up for a range of
! the table's particles, runs the stages in its order with a slot per unit of work, hands the rows to the table and
! releases what the range sized.
module simple_eul_prob_fill
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use, intrinsic :: iso_fortran_env, only: int64
use omp_lib,                       only: omp_get_max_threads, omp_get_wtime
use simple_defs,                   only: sp, dp, nthr_glob, SHC_INPL_TRSHWDTH
use simple_defs_pftc,              only: PFTC_DIST_VALID_BELOW
use simple_error,                  only: simple_exception
use simple_eul_prob_tab,           only: eul_prob_tab, eul_prob_fill_base, seeded_window_refine
use simple_eul_prob_tab_utils,     only: update_joint_inpl_screen_best, eulprob_dist_switch, eulprob_corr_switch, prob_dense_entry,&
    &prob_refined_entry, prob_posterior_stat, posterior_temperature, posterior_row_stats, candidate_pool_size,&
    &shift_needs_disk, disk_radius_px, insert_pose_loss, prob_rnd_scope
use simple_ori,                    only: ori
use simple_pftc_device,            only: pftc_tile
use simple_ori_utils,              only: euler_about_cell
use simple_pftc_shsrch_grad,       only: pftc_shsrch_grad
use simple_polarft_calc,           only: SHERRSQ, SHIFTMAP_JOINT_INPL_SCREEN, SHIFTMAP_WINDOW, SHIFTMAP_CENTRE, NSHIFTMAPS, shift_ptcl2ref, shift_ref2ptcl,&
    &PFTC_BLOCK_NB
use simple_srch_sort_loc,          only: minnloc
use simple_type_defs,              only: OBJFUN_EUCLID
implicit none

public :: eul_prob_fill, eul_prob_slot, eul_prob_candidates
private
#include "simple_local_flags.inc"

!> what the map path's stages pass on for one particle across a device call: its candidate pool and its joint in-plane screen's records; a
!! route keeps one a thread (the CPU's) or one a particle of a tile (the device's)
type :: eul_prob_candidates
    private
    integer,  allocatable :: rw_ref(:), rw_ri(:), rw_irot(:)    !< the candidate pool's calculator and table references, the rows' modes' rotations
    real(sp), allocatable :: rw_xy(:,:), rw_loss(:), rw_sdev(:) !< and their shifts, losses and widths, in the candidate pool's order
    real(dp)              :: temp_s = 0.d0, prior_w_map = 0.d0
    real(sp)              :: centre(2) = 0.                     !< the shift its window lies about, in the particle's axes
    integer               :: imap = 0, ncandidates = 0, nblk = 0, nrw = 0
    logical               :: l_live = .false.                   !< the particle's row has a valid distance
  contains
    procedure :: new  => new_candidates
    procedure :: kill => kill_candidates
end type eul_prob_candidates

!> the work of the thread that runs a particle's map path stages
type :: eul_prob_slot
    private
    integer, allocatable :: candidate_pool(:)         !< the row's references, best first
    real,    allocatable :: scr_xy(:,:), scr_loss(:)  !< the joint in-plane screen's coarse optima and losses
    real,    allocatable :: scr_sdev(:)               !< the joint in-plane screen's posterior widths
    real,    allocatable :: scr_dist(:), scr_pdist(:) !< the origin row's distances, and in the candidate pool's order
    integer, allocatable :: scr_irot(:)
    real,    allocatable :: width_best(:,:)           !< each state's budget of best losses so far
    integer, allocatable :: locn(:)                   !< the references to refine
  contains
    procedure :: new  => new_slot
    procedure :: kill => kill_slot
end type eul_prob_slot

!> the fill of a range of the table's particles: its data and its stages; the route is the extension's run
type, abstract, extends(eul_prob_fill_base) :: eul_prob_fill
    private
    integer                                :: i_first = 0, i_last = 0
    type(pftc_shsrch_grad),    pointer     :: grad_shsrch_obj(:)  => null() !< the shift search object, L-BFGS with gradient
    type(pftc_shsrch_grad),    pointer     :: grad_shsrch_disk(:) => null() !< the disk's (shift_sigma > 0): its limits bound the refinement box
    type(prob_dense_entry),    allocatable :: rows_batch(:,:)    !< the batch's rows (nrefs,i_first:i_last)
    type(prob_refined_entry),  allocatable :: refined_batch(:,:) !< refined entries per particle (projs_ns,i_first:i_last)
    integer,                   allocatable :: nrefined_batch(:)
    type(prob_posterior_stat), allocatable :: post_batch(:)      !< pose-posterior statistics per particle (prob_post_diag=yes)
    real,                      allocatable :: post_w(:,:)        !< per thread: the posterior over the row, sorted
    integer,                   allocatable :: post_inds(:,:)     !< per thread: its reference order
    real,                      allocatable :: post_d(:,:)        !< per thread: the deterministic row, own slot
    real,                      allocatable :: post_wd(:,:)       !< per thread: its posterior, sorted
    integer,                   allocatable :: post_indsd(:,:)    !< per thread: its reference order
    real,                      allocatable :: post_h(:,:)        !< per thread: the deterministic row, own real half
    real,                      allocatable :: post_wh(:,:)       !< per thread: its posterior, sorted
    integer,                   allocatable :: post_indsh(:,:)    !< per thread: its reference order
    real,                      allocatable :: post_x(:,:)        !< per thread: the deterministic row, other real half
    real,                      allocatable :: post_wx(:,:)       !< per thread: its posterior, sorted
    integer,                   allocatable :: post_indsx(:,:)    !< per thread: its reference order
    logical                                :: l_post = .false.
    integer                                :: projs_ns = 0, nper = 0, ncap = 0, nteam = 0
    logical                                :: l_sh_first = .false., l_grid = .false.
    real                                   :: sigma2_prior = 0.  !< the shift prior's variance per axis (shift_prior=yes)
    complex(sp),               allocatable :: seed_bank(:,:,:,:) !< per thread: the block's seed-shifted particle memos (single state)
    real(sp),                  allocatable :: dists_blk(:,:)     !< per lane: the block kernel's drawn distances (references x particles in work)
    integer,                   allocatable :: irots_blk(:,:)     !< per lane: its drawn in-plane indices
    real(sp),                  allocatable :: dmins_blk(:,:)     !< per lane, the map's path: each pair's least distance at the stored shift
    integer,                   allocatable :: locn(:,:)          !< per thread, the seeded path: the references to refine
    integer,                   allocatable :: irefs_tab(:)       !< the calculator's reference of every table reference
    integer,                   allocatable :: porder(:)          !< the batch's particles by half
    integer                                :: nhalf(2)    = 0    !< their count per half, even first
    integer(int64)                         :: seed_builds = 0_int64
    integer(int64),            allocatable :: rank_ithr(:,:)     !< per thread: the refined argmin's unrefined rank (bench, prob_fill_profile%rank_counts)
    real(dp),                  allocatable :: ts_seed(:), ts_score(:), ts_refine(:)
    integer(int64),            allocatable :: ndisk_thr(:), n_joint_inpl_screens_thr(:)
    real(dp)                               :: prior_w = 0.d0, radius_disk = 0.d0
    real                                   :: step_map(NSHIFTMAPS) = 0.
    integer                                :: k_joint_inpl_screen  = 0
    integer                                :: k_centre             = 0 !< the centring disk's last shell, 0 without one
    logical                                :: l_map                = .false.
  contains
    procedure          :: new
    procedure          :: new_work
    procedure          :: half_range
    procedure          :: particle_at
    procedure          :: on_map_path
    procedure          :: new_slot => new_slot_of_fill
    procedure          :: new_candidates => new_candidates_of_fill
    ! the stages
    procedure          :: seed
    procedure          :: score
    procedure          :: submit_tile
    procedure          :: collect_tile
    procedure          :: candidate_pool
    procedure          :: joint_inpl_screen
    procedure          :: joint_inpl_screen_tile
    procedure          :: keep
    procedure          :: refine
    procedure          :: refine_seeded
    procedure          :: diagnose
    procedure          :: temper
    procedure, private :: seed_particle
    procedure, private :: seed_particle_map
    procedure, private :: window_about_centre
    procedure, private :: submit_joint_inpl_screen
    procedure, private :: collect_joint_inpl_screen
    procedure, private :: get_particle_context
    procedure, private :: estimate_shift_seed
    procedure, private :: refine_best_refs
    procedure, private :: deterministic_best
    procedure, private :: spread_about
    ! the end
    procedure          :: deliver
    procedure          :: kill
    !> the fill's own release, which a route's kill calls after its own
    procedure, non_overridable :: kill_fill => kill
end type eul_prob_fill

contains

    ! THE SLOT

    subroutine new_candidates( self, nrefs )
        class(eul_prob_candidates), intent(inout) :: self
        integer,                    intent(in)    :: nrefs
        call self%kill
        allocate(self%rw_ref(nrefs), self%rw_ri(nrefs), self%rw_irot(nrefs), self%rw_xy(2,nrefs), self%rw_loss(nrefs),&
            &self%rw_sdev(nrefs))
    end subroutine new_candidates

    subroutine kill_candidates( self )
        class(eul_prob_candidates), intent(inout) :: self
        if( allocated(self%rw_ref) ) deallocate(self%rw_ref, self%rw_ri, self%rw_irot, self%rw_xy, self%rw_loss, self%rw_sdev)
        self%l_live = .false.
        self%nrw    = 0
    end subroutine kill_candidates

    subroutine new_slot( self, nrefs, ncap, nper, nstates )
        class(eul_prob_slot), intent(inout) :: self
        integer,              intent(in)    :: nrefs, ncap, nper, nstates
        call self%kill
        allocate(self%scr_xy(2,nrefs), self%scr_loss(nrefs), self%scr_sdev(nrefs), self%scr_dist(nrefs), self%scr_pdist(nrefs),&
            &self%scr_irot(nrefs), self%width_best(max(1,nper),nstates))
        allocate(self%locn(ncap), source=0)
    end subroutine new_slot

    subroutine kill_slot( self )
        class(eul_prob_slot), intent(inout) :: self
        if( allocated(self%candidate_pool)   ) deallocate(self%candidate_pool)
        if( allocated(self%scr_xy) ) deallocate(self%scr_xy, self%scr_loss, self%scr_sdev, self%scr_dist, self%scr_pdist,&
            &self%scr_irot, self%width_best, self%locn)
    end subroutine kill_slot

    ! THE SESSION

    !> the set-up of the fill of particles i_first:i_last of the table: the budget, the batch by half, the kernel's
    !! and the stages' per-thread work, the search objects, the maps and rows of the map path
    subroutine new( self, tab, i_first, i_last )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: i_first, i_last
        integer  :: i, ithr, kfromto_loc(2)
        real     :: lims(2,2), lims_init(2,2), lims_disk(2,2)
        real(dp) :: sigma_px
        if( i_first < 1 .or. i_last > tab%nptcls .or. i_last < i_first )then
            THROW_HARD('invalid particle range in eul_prob_tab%fill_tab_range')
        endif
        self%i_first = i_first
        self%i_last  = i_last
        allocate(self%ts_seed(nthr_glob), self%ts_score(nthr_glob), self%ts_refine(nthr_glob), source=0.d0)
        allocate(self%rank_ithr(0:11,nthr_glob), self%ndisk_thr(nthr_glob), self%n_joint_inpl_screens_thr(nthr_glob), source=0_int64)
        self%sigma2_prior = 0.
        tab%seed_nrots  = tab%b_ptr%pftc%get_nrots()
        self%l_sh_first = tab%p_ptr%l_doshift .and. tab%p_ptr%nstates <= 1
        ! the particle-frame grid and its quadratic step in the multi-state table, the particle-frame seed in the
        ! seeded single-state table
        self%l_grid      = tab%p_ptr%nstates > 1
        self%seed_builds = 0_int64
        self%l_map       = tab%p_ptr%l_centring
        self%prior_w     = 0.d0
        self%k_joint_inpl_screen     = 0
        self%step_map    = 0.
        if( .not. tab%l_model_set ) THROW_HARD('the iteration model is set by the caller before the fill (set_iteration_model); eul_prob_tab%fill_tab_range')
        ! the keyed draws of this fill: the in-plane draw of every scored reference on the calculator
        tab%rnd_scope = prob_rnd_scope(tab%p_ptr%which_iter, .false.)
        call tab%b_ptr%pftc%set_rnd_scope(tab%rnd_scope)
        self%projs_ns = tab%projs_ns_model
        ! the refined-reference budget split over the active states' blocks: nper per block, ncap in all (projs_ns
        ! up to rounding), so that no block of the joint draw's row is left without refined entries
        self%nper = self%projs_ns
        self%ncap = self%projs_ns
        if( tab%nstates > 1 )then
            self%nper = min(tab%p_ptr%nspace, (self%projs_ns + tab%nstates - 1) / tab%nstates)
            self%ncap = self%nper * tab%nstates
        endif
        allocate(self%locn(self%ncap,nthr_glob), source=0)
        allocate(self%rows_batch(tab%nrefs,i_first:i_last), self%refined_batch(max(1,self%ncap),i_first:i_last))
        allocate(self%nrefined_batch(i_first:i_last), source=0)
        ! the block kernel's frame: the batch by half, the calculator's index of every table reference,
        ! the kernel's per-thread outputs
        self%nteam = omp_get_max_threads()
        call order_by_half
        allocate(self%irefs_tab(tab%nrefs))
        do i = 1,tab%nrefs
            self%irefs_tab(i) = tab%ref_full(i)
        enddo
        ! the pose posterior is defined by the Euclidean objective only
        self%l_post = tab%p_ptr%l_prob_post_diag .and. tab%p_ptr%cc_objfun == OBJFUN_EUCLID
        if( self%l_post )then
            allocate(self%post_batch(i_first:i_last), self%post_w(tab%nrefs,nthr_glob), self%post_inds(tab%nrefs,nthr_glob), &
                &self%post_d(tab%nrefs,nthr_glob), self%post_wd(tab%nrefs,nthr_glob), self%post_indsd(tab%nrefs,nthr_glob), &
                &self%post_h(tab%nrefs,nthr_glob), self%post_wh(tab%nrefs,nthr_glob), self%post_indsh(tab%nrefs,nthr_glob), &
                &self%post_x(tab%nrefs,nthr_glob), self%post_wx(tab%nrefs,nthr_glob), self%post_indsx(tab%nrefs,nthr_glob))
            ! solve3D's LP-set stages put one merged map in both of the matcher's slots (recorded in the header);
            ! the real halves are the diagnostic model loaded after the matcher's references, when there is one
            tab%post_slots_identical = tab%b_ptr%pftc%ref_slots_identical(tab%ref_full(1))
            ! the calculator holds the full production model (every requested state) and, in diagnostic mode,
            ! the halves' model after it, so the second block starts at nspace*nstates whatever the active
            ! states, and it is there exactly when the calculator holds twice that
            tab%post_ref_offset = tab%p_ptr%nspace * tab%p_ptr%nstates
            tab%post_has_halves = tab%b_ptr%pftc%get_nrefs() == 2 * tab%post_ref_offset
        endif
        if( tab%p_ptr%l_doshift )then
            ! make shift search objects
            lims(:,1)      = -tab%p_ptr%trs
            lims(:,2)      =  tab%p_ptr%trs
            lims_init(:,1) = -SHC_INPL_TRSHWDTH
            lims_init(:,2) =  SHC_INPL_TRSHWDTH
            allocate(self%grad_shsrch_obj(nthr_glob))
            do ithr = 1,nthr_glob
                call self%grad_shsrch_obj(ithr)%new_alternating(tab%b_ptr, lims, lims_init=lims_init, &
                    &maxits=tab%p_ptr%maxits_sh, coarse_init=.true., grid_fit=self%l_grid, grid_ptcl=self%l_grid)
            end do
            ! the shift prior's width of the iteration (the stages set it per particle)
            if( tab%p_ptr%l_shift_prior ) self%sigma2_prior = tab%sigma2_prior_model
            if( self%l_sh_first )then
                kfromto_loc = tab%b_ptr%pftc%get_kfromto()
                allocate(self%seed_bank(2*(kfromto_loc(2)-kfromto_loc(1)+1), tab%b_ptr%pftc%get_pftsz()+1, PFTC_BLOCK_NB, self%nteam))
            endif
            ! the polar shift map (shift_sigma > 0): the joint in-plane screen over a particle's box (the coarse map's lattice, scored as
            ! rows of the particle's shifted copies) at its likely references, the refinement at full resolution from its
            ! optimum. The box is the disk of three sigma under the prior for a
            ! particle not yet centred in this workflow or whose prior width exceeds a third of the window (the
            ! dynamic centring: shift_needs_disk), the window of trs for the others. A particle not yet centred
            ! takes the disk on the centring band first, where there is one, then the window about its optimum
            if( self%l_map )then
                if( .not. (tab%p_ptr%prob_beta > 0.) ) THROW_HARD('the shift map draws at prob_beta x T: prob_beta must be positive')
                if( self%l_post ) THROW_HARD('prob_post_diag=yes is not implemented for the polar shift map (shift_sigma)')
                sigma_px         = real(tab%p_ptr%shift_sigma, dp) / real(tab%p_ptr%smpd, dp)
                self%radius_disk = real(disk_radius_px(tab%p_ptr%shift_sigma, tab%p_ptr%smpd, tab%p_ptr%box), dp)
                call tab%b_ptr%pftc%setup_shiftmaps(sigma_px, self%radius_disk, real(tab%p_ptr%trs, dp), self%prior_w, self%k_joint_inpl_screen,&
                    &self%k_centre)
                ! the joint in-plane screen of the maps as rows of the particle's shifted copies
                if( self%k_centre > 0 ) call tab%b_ptr%pftc%setup_shiftrows(SHIFTMAP_CENTRE)
                call tab%b_ptr%pftc%setup_shiftrows(SHIFTMAP_JOINT_INPL_SCREEN)
                call tab%b_ptr%pftc%setup_shiftrows(SHIFTMAP_WINDOW)
                ! each map's radial step: the box the refinement starts in and stays in, about the coarse optimum
                self%step_map(SHIFTMAP_JOINT_INPL_SCREEN) = real(norm2(tab%b_ptr%pftc%shiftmap_shift(SHIFTMAP_JOINT_INPL_SCREEN, 2, 1) -&
                    &tab%b_ptr%pftc%shiftmap_shift(SHIFTMAP_JOINT_INPL_SCREEN, 1, 1)))
                self%step_map(SHIFTMAP_WINDOW) = real(norm2(tab%b_ptr%pftc%shiftmap_shift(SHIFTMAP_WINDOW, 2, 1) -&
                    &tab%b_ptr%pftc%shiftmap_shift(SHIFTMAP_WINDOW, 1, 1)))
                ! the disk's own search object: the refinement box clamps to the object's limits
                lims_disk(:,1) = -real(self%radius_disk)
                lims_disk(:,2) =  real(self%radius_disk)
                allocate(self%grad_shsrch_disk(nthr_glob))
                do ithr = 1,nthr_glob
                    call self%grad_shsrch_disk(ithr)%new_alternating(tab%b_ptr, lims_disk, lims_init=lims_init, &
                        &maxits=tab%p_ptr%maxits_sh, coarse_init=.true., grid_fit=self%l_grid, grid_ptcl=self%l_grid)
                end do
            endif
        endif

    contains

        !> the batch's particles by half (porder), the even ones first
        subroutine order_by_half
            integer :: ih_loc, n_loc, j0_loc, i_loc
            logical :: l_even
            allocate(self%porder(i_last-i_first+1))
            n_loc = 0
            do ih_loc = 1,2
                l_even = ih_loc == 1
                j0_loc = n_loc + 1
                do i_loc = i_first,i_last
                    if( tab%b_ptr%pftc%ptcl_iseven(tab%pinds(i_loc)) .eqv. l_even )then
                        n_loc = n_loc + 1
                        self%porder(n_loc) = i_loc
                    endif
                enddo
                self%nhalf(ih_loc) = n_loc - j0_loc + 1
            enddo
        end subroutine order_by_half

    end subroutine new

    !> The route's work of the dense rows, after new: lanes of nwork particles, a lane a thread of the team
    !! (l_team), one lane, or nlanes_route of them. The map path's row minima, and with l_blocks the block kernel's
    !! drawn distances and rotations: a route that scores elsewhere allocates neither
    subroutine new_work( self, tab, nwork, l_team, l_blocks, nlanes_route )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(in)    :: tab
        integer,              intent(in)    :: nwork
        logical,              intent(in)    :: l_team, l_blocks
        integer, optional,    intent(in)    :: nlanes_route
        integer :: nlanes
        nlanes = merge(self%nteam, 1, l_team)
        if( present(nlanes_route) ) nlanes = nlanes_route
        if( l_blocks ) allocate(self%dists_blk(tab%nrefs*nwork,nlanes), self%irots_blk(tab%nrefs*nwork,nlanes))
        if( self%l_map ) allocate(self%dmins_blk(tab%nrefs*nwork,nlanes))
    end subroutine new_work

    !> the positions j0:j1 in the batch's order of the particles of half ih (1: even, 2: odd); j1 < j0 when it has none
    subroutine half_range( self, ih, j0, j1 )
        class(eul_prob_fill), intent(in)  :: self
        integer,              intent(in)  :: ih
        integer,              intent(out) :: j0, j1
        j0 = 1
        if( ih == 2 ) j0 = self%nhalf(1) + 1
        j1 = j0 + self%nhalf(ih) - 1
    end subroutine half_range

    !> the table's particle at position j of the batch's order by half
    pure integer function particle_at( self, j ) result( i )
        class(eul_prob_fill), intent(in) :: self
        integer,              intent(in) :: j
        i = self%porder(j)
    end function particle_at

    !> whether the fill takes the map path: the joint in-plane screen of the shift map's lattice, then the cell refinements
    pure logical function on_map_path( self )
        class(eul_prob_fill), intent(in) :: self
        on_map_path = self%l_map
    end function on_map_path

    !> a slot of this fill's sizes
    subroutine new_slot_of_fill( self, tab, slot )
        class(eul_prob_fill), intent(in)    :: self
        class(eul_prob_tab),  intent(in)    :: tab
        type(eul_prob_slot),  intent(inout) :: slot
        call slot%new(tab%nrefs, self%ncap, self%nper, tab%nstates)
    end subroutine new_slot_of_fill

    !> a particle's record of this fill's sizes
    subroutine new_candidates_of_fill( self, tab, candidates )
        class(eul_prob_fill),      intent(in)    :: self
        class(eul_prob_tab),       intent(in)    :: tab
        type(eul_prob_candidates), intent(inout) :: candidates
        call candidates%new(tab%nrefs)
    end subroutine new_candidates_of_fill

    ! THE STAGES

    !> stage seed of the particle in slot b of its block, before the block's scores: the map path's choice of the
    !! disk or the window, or the seeded path's shift seed and its bank
    subroutine seed( self, tab, b, i_loc, iptcl_loc, ithr_loc, shift_seed, l_bank_seed, l_disk, l_prior )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: b, i_loc, iptcl_loc, ithr_loc
        real,                 intent(inout) :: shift_seed(3)
        logical,              intent(inout) :: l_bank_seed, l_disk, l_prior
        if( self%l_map )then
            call self%seed_particle_map(tab, i_loc, iptcl_loc, ithr_loc, l_disk, l_prior)
        else
            call self%seed_particle(tab, b, i_loc, iptcl_loc, ithr_loc, shift_seed, l_bank_seed)
        endif
    end subroutine seed

    !> the seeded path's seed (shift_sigma = 0): the shift seed from the previous pose and, when it moves the
    !! particle, its seed bank in the block's slot ib_loc (the particle-frame seed in the single-state table)
    subroutine seed_particle( self, tab, ib_loc, i_loc, iptcl_loc, ithr_loc, shift_seed, l_bank_seed )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: ib_loc, i_loc, iptcl_loc, ithr_loc
        real,                 intent(out)   :: shift_seed(3)
        logical,              intent(out)   :: l_bank_seed
        type(ori) :: o_prev_loc
        integer   :: prev_state, prev_proj, irot_seed
        real(dp)  :: t0
        call self%get_particle_context(tab, iptcl_loc, o_prev_loc, prev_state, prev_proj)
        t0 = omp_get_wtime()
        ! the shift prior at the particle's own temperature: the seed estimate and every refinement of the particle
        if( tab%p_ptr%l_shift_prior ) call self%grad_shsrch_obj(ithr_loc)%set_shift_prior(self%sigma2_prior,&
            &posterior_temperature(tab%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), tab%b_ptr%pftc%get_pftsz()))
        call self%estimate_shift_seed(tab, iptcl_loc, ithr_loc, prev_state, prev_proj, o_prev_loc, shift_seed, irot_seed)
        ! the seed is one particle-frame shift from here on: the estimate converted at its rotation (a zero seed
        ! without the single-state seeding)
        if( irot_seed > 0 ) shift_seed(2:3) = shift_ref2ptcl(shift_seed(2:3), tab%b_ptr%pftc%get_rot(irot_seed))
        l_bank_seed = sum(shift_seed(2:3)**2) > SHERRSQ
        if( l_bank_seed )then
            call tab%b_ptr%pftc%memoize_shifted_ptcl(iptcl_loc, shift_seed(2:3), self%seed_bank(:,:,ib_loc,ithr_loc))
            !$omp atomic
            self%seed_builds = self%seed_builds + 1_int64
        endif
        self%ts_seed(ithr_loc) = self%ts_seed(ithr_loc) + (omp_get_wtime() - t0)
        tab%seed_shifts(:,i_loc) = shift_seed(2:3)
        tab%seed_has_sh(i_loc)   = self%l_sh_first
        call o_prev_loc%kill
    end subroutine seed_particle

    !> the map's path before the block's scores: the disk for a particle not yet centred in this workflow (under
    !! the map's prior) or whose prior width exceeds a third of the window (the data's alone), the window for the
    !! others; the temperature; no seed (the map initialises every refinement)
    subroutine seed_particle_map( self, tab, i_loc, iptcl_loc, ithr_loc, l_disk, l_prior )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: i_loc, iptcl_loc, ithr_loc
        logical,              intent(out)   :: l_disk, l_prior
        real     :: shsig_loc
        real(dp) :: t0
        shsig_loc = tab%b_ptr%spproj_field%get(iptcl_loc, 'shsig')
        l_disk    = shift_needs_disk(shsig_loc, tab%p_ptr%trs)
        l_prior   = shsig_loc < 0.
        t0 = omp_get_wtime()
        tab%temps(i_loc) = posterior_temperature(tab%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), tab%b_ptr%pftc%get_pftsz())
        tab%seed_shifts(:,i_loc) = 0.
        tab%seed_has_sh(i_loc)   = .true.
        self%ts_seed(ithr_loc) = self%ts_seed(ithr_loc) + (omp_get_wtime() - t0)
    end subroutine seed_particle_map

    !> stage score of one block, porder(j0:j1): the block's rows scored at once (score_block_posterior, the keyed
    !! in-plane draw of every reference over every grid rotation, through the particle's seed bank where it has one)
    subroutine score( self, tab, j0, j1, ithr_loc, iptcls_b, temps_b, l_bank_b )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: j0, j1, ithr_loc
        integer,              intent(in)    :: iptcls_b(PFTC_BLOCK_NB)
        real,                 intent(in)    :: temps_b(PFTC_BLOCK_NB)
        logical,              intent(in)    :: l_bank_b(PFTC_BLOCK_NB)
        integer  :: nb_loc, b, i_loc, ri_loc, k_loc
        real(dp) :: t0
        nb_loc = j1 - j0 + 1
        t0 = omp_get_wtime()
        if( any(l_bank_b(1:nb_loc)) )then
            call tab%b_ptr%pftc%score_block_posterior(nb_loc, iptcls_b(1:nb_loc), tab%nrefs, self%irefs_tab,&
                &temps_b(1:nb_loc), self%dists_blk(:,ithr_loc), self%irots_blk(:,ithr_loc), banks=self%seed_bank(:,:,1:nb_loc,ithr_loc),&
                &l_bank=l_bank_b(1:nb_loc))
        else if( self%l_map )then
            ! the map's path keeps each pair's best at the stored shift for its cell refinements
            call tab%b_ptr%pftc%score_block_posterior(nb_loc, iptcls_b(1:nb_loc), tab%nrefs, self%irefs_tab,&
                &temps_b(1:nb_loc), self%dists_blk(:,ithr_loc), self%irots_blk(:,ithr_loc), dmins=self%dmins_blk(:,ithr_loc))
        else
            call tab%b_ptr%pftc%score_block_posterior(nb_loc, iptcls_b(1:nb_loc), tab%nrefs, self%irefs_tab,&
                &temps_b(1:nb_loc), self%dists_blk(:,ithr_loc), self%irots_blk(:,ithr_loc))
        endif
        do b = 1,nb_loc
            i_loc = self%porder(j0+b-1)
            do ri_loc = 1,tab%nrefs
                k_loc = (b - 1) * tab%nrefs + ri_loc
                self%rows_batch(ri_loc,i_loc) = prob_dense_entry(self%dists_blk(k_loc,ithr_loc), self%irots_blk(k_loc,ithr_loc))
            enddo
        enddo
        self%ts_score(ithr_loc) = self%ts_score(ithr_loc) + (omp_get_wtime() - t0)
    end subroutine score

    !> Stage score of one tile, porder(j0:j1) of one half, on the calculator's device; the rows stay there until
    !! collect_tile. One thread: the primary thread of a parallel region, or outside every region
    subroutine submit_tile( self, tab, tile, j0, j1 )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        class(pftc_tile),     intent(inout) :: tile
        integer,              intent(in)    :: j0, j1
        integer, allocatable :: iptcls(:)
        real,    allocatable :: temps(:)
        real(dp) :: t0
        integer  :: n, b
        t0 = omp_get_wtime()
        n  = j1 - j0 + 1
        allocate(iptcls(n), temps(n))
        do b = 1,n
            iptcls(b) = tab%pinds(self%porder(j0+b-1))
            temps(b)  = tab%b_ptr%pftc%ptcl_posterior_temp(iptcls(b))
        enddo
        call tab%b_ptr%pftc%submit_tile_rows(tile, n, iptcls, tab%nrefs, self%irefs_tab, temps)
        deallocate(iptcls, temps)
        tab%fill_profile%tiles         = tab%fill_profile%tiles + 1_int64
        tab%fill_profile%tile_times(1) = tab%fill_profile%tile_times(1) + (omp_get_wtime() - t0)
        self%ts_score(1) = self%ts_score(1) + (omp_get_wtime() - t0)
    end subroutine submit_tile

    !> the tile's rows fetched from the device into the batch's, and its row minima into lane ilane
    subroutine collect_tile( self, tab, tile, j0, j1, ilane )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        class(pftc_tile),     intent(inout) :: tile
        integer,              intent(in)    :: j0, j1, ilane
        real,    allocatable :: dists(:,:)
        integer, allocatable :: irots(:,:)
        real(dp) :: t0
        integer  :: n, b, i_loc, ri_loc
        t0 = omp_get_wtime()
        n  = j1 - j0 + 1
        allocate(dists(tab%nrefs,n), irots(tab%nrefs,n))
        ! the row minima straight into the tile's lane, a particle after the other
        call tab%b_ptr%pftc%collect_tile_rows(tile, tab%nrefs, n, dists, irots, self%dmins_blk(1:tab%nrefs*n,ilane))
        do b = 1,n
            i_loc = self%porder(j0+b-1)
            do ri_loc = 1,tab%nrefs
                self%rows_batch(ri_loc,i_loc) = prob_dense_entry(dists(ri_loc,b), irots(ri_loc,b))
            enddo
        enddo
        deallocate(dists, irots)
        tab%fill_profile%tile_times(2) = tab%fill_profile%tile_times(2) + (omp_get_wtime() - t0)
        self%ts_score(1) = self%ts_score(1) + (omp_get_wtime() - t0)
    end subroutine collect_tile

    !> Stage candidate pool of the map's path, after the scores: the references holding JOINT_INPL_SCREEN_QUANTILE of the posterior at the
    !! origin, at least twice the refined count, split over the active states; the disk (l_disk, under the map's
    !! prior when l_prior: the centring disk where there is one) or the window. A particle without a valid distance
    !! is not live: no later stage touches it
    subroutine candidate_pool( self, tab, slot, candidates, i_loc, iptcl_loc, ithr_loc, l_disk, l_prior )
        class(eul_prob_fill),      intent(inout) :: self
        class(eul_prob_tab),       intent(inout) :: tab
        type(eul_prob_slot),       intent(inout) :: slot
        type(eul_prob_candidates), intent(inout) :: candidates
        integer,                   intent(in)    :: i_loc, iptcl_loc, ithr_loc
        logical,                   intent(in)    :: l_disk, l_prior
        real(dp) :: t0, temp_i
        integer  :: ri_loc, k_loc, si_loc, k_band
        candidates%nrw    = 0
        candidates%l_live = any(ieee_is_finite(self%rows_batch(:,i_loc)%dist) .and. self%rows_batch(:,i_loc)%dist < PFTC_DIST_VALID_BELOW)
        if( .not. candidates%l_live ) return
        candidates%imap        = SHIFTMAP_WINDOW
        candidates%prior_w_map = 0.d0
        candidates%centre      = 0.
        k_band                 = self%k_joint_inpl_screen
        if( l_disk )then
            candidates%imap = SHIFTMAP_JOINT_INPL_SCREEN
            if( l_prior )then
                candidates%prior_w_map = self%prior_w
                if( self%k_centre > 0 )then
                    candidates%imap = SHIFTMAP_CENTRE
                    k_band          = self%k_centre
                endif
            endif
            self%ndisk_thr(ithr_loc) = self%ndisk_thr(ithr_loc) + 1_int64
        endif
        temp_i        = real(tab%p_ptr%prob_beta, dp) * real(tab%temps(i_loc), dp)
        candidates%temp_s = real(tab%p_ptr%prob_beta, dp) * real(posterior_temperature(&
            &tab%b_ptr%pftc%wsqsum_ptcl_band(iptcl_loc, k_band), tab%b_ptr%pftc%get_pftsz()), dp)
        t0 = omp_get_wtime()
        ! the joint in-plane screen's candidate pool: the origin's best references
        slot%scr_dist(:) = self%rows_batch(:,i_loc)%dist
        slot%candidate_pool = minnloc(slot%scr_dist(:), tab%nrefs)
        do k_loc = 1, tab%nrefs
            slot%scr_pdist(k_loc) = slot%scr_dist(slot%candidate_pool(k_loc))
        enddo
        candidates%ncandidates = min(tab%nrefs, max(2 * self%projs_ns, candidate_pool_size(slot%scr_pdist(:), tab%nrefs, temp_i)))
        if( tab%nstates > 1 )then
            ! the candidate pool's size divided over the blocks, each block's best at the origin
            candidates%nblk = min(tab%p_ptr%nspace, (candidates%ncandidates + tab%nstates - 1) / tab%nstates)
            deallocate(slot%candidate_pool)
            allocate(slot%candidate_pool(candidates%nblk * tab%nstates))
            do si_loc = 1, tab%nstates
                slot%candidate_pool((si_loc-1)*candidates%nblk+1:si_loc*candidates%nblk) = minnloc(slot%scr_dist((si_loc-1)*tab%p_ptr%nspace+1:&
                    &si_loc*tab%p_ptr%nspace), candidates%nblk) + (si_loc - 1) * tab%p_ptr%nspace
            enddo
            candidates%ncandidates = candidates%nblk * tab%nstates
        endif
        do k_loc = 1, candidates%ncandidates
            ri_loc = slot%candidate_pool(k_loc)
            if( ri_loc < 1 ) cycle
            candidates%nrw = candidates%nrw + 1
            candidates%rw_ri(candidates%nrw)  = ri_loc
            candidates%rw_ref(candidates%nrw) = tab%ref_full(ri_loc)
        enddo
        deallocate(slot%candidate_pool)
        self%ts_refine(ithr_loc) = self%ts_refine(ithr_loc) + (omp_get_wtime() - t0)
    end subroutine candidate_pool

    !> stage joint in-plane screen: every candidate pair's mode and physical width from the rows of the particle's copies;
    !! a particle on the centring disk is screened there, then over the window about its optimum
    subroutine joint_inpl_screen( self, tab, candidates, iptcl_loc, ithr_loc )
        class(eul_prob_fill),      intent(inout) :: self
        class(eul_prob_tab),       intent(inout) :: tab
        type(eul_prob_candidates), intent(inout) :: candidates
        integer,                   intent(in)    :: iptcl_loc, ithr_loc
        real(dp) :: t0
        if( .not. candidates%l_live ) return
        t0 = omp_get_wtime()
        if( candidates%nrw > 0 )then
            call tab%b_ptr%pftc%shiftrows_copies(candidates%imap, iptcl_loc)
            call screen_rows
            if( candidates%imap == SHIFTMAP_CENTRE )then
                call self%window_about_centre(tab, candidates, iptcl_loc)
                call tab%b_ptr%pftc%shiftrows_copies(candidates%imap, iptcl_loc, candidates%centre)
                call screen_rows
                call add_centre(tab, candidates)
            endif
        endif
        self%ts_refine(ithr_loc) = self%ts_refine(ithr_loc) + (omp_get_wtime() - t0)

    contains

        subroutine screen_rows
            call tab%b_ptr%pftc%shiftrows_joint_inpl_screen(candidates%imap, iptcl_loc, candidates%nrw, candidates%rw_ref(1:candidates%nrw), candidates%temp_s,&
                &candidates%prior_w_map, candidates%temp_s / real(tab%p_ptr%prob_beta, dp), candidates%rw_irot(1:candidates%nrw),&
                &candidates%rw_xy(:,1:candidates%nrw), candidates%rw_loss(1:candidates%nrw), candidates%rw_sdev(1:candidates%nrw))
        end subroutine screen_rows

    end subroutine joint_inpl_screen

    !> A particle screened on the centring disk moves to the window: its centre is the best pair's shift, in the
    !! particle's axes, drawn in so far that the window stays in the disk, and its temperature is the window band's
    subroutine window_about_centre( self, tab, candidates, iptcl_loc )
        class(eul_prob_fill),      intent(in)    :: self
        class(eul_prob_tab),       intent(in)    :: tab
        type(eul_prob_candidates), intent(inout) :: candidates
        integer,                   intent(in)    :: iptcl_loc
        real(sp) :: cmax, cnorm
        integer  :: kbest
        kbest             = minloc(candidates%rw_loss(1:candidates%nrw), 1)
        candidates%centre = shift_ref2ptcl(candidates%rw_xy(:,kbest), tab%b_ptr%pftc%get_rot(candidates%rw_irot(kbest)))
        cmax              = max(0., real(self%radius_disk) - tab%p_ptr%trs)
        cnorm             = norm2(candidates%centre)
        if( cnorm > cmax ) candidates%centre = candidates%centre * (cmax / cnorm)
        candidates%imap   = SHIFTMAP_WINDOW
        candidates%temp_s = real(tab%p_ptr%prob_beta, dp) * real(posterior_temperature(&
            &tab%b_ptr%pftc%wsqsum_ptcl_band(iptcl_loc, self%k_joint_inpl_screen), tab%b_ptr%pftc%get_pftsz()), dp)
    end subroutine window_about_centre

    !> the window's shifts, screened from the particle's centre, counted from its stored shift
    subroutine add_centre( tab, candidates )
        class(eul_prob_tab),       intent(in)    :: tab
        type(eul_prob_candidates), intent(inout) :: candidates
        integer :: k
        if( all(candidates%centre == 0.) ) return
        do k = 1, candidates%nrw
            candidates%rw_xy(:,k) = candidates%rw_xy(:,k) + shift_ptcl2ref(candidates%centre, tab%b_ptr%pftc%get_rot(candidates%rw_irot(k)))
        enddo
    end subroutine add_centre

    !> Stage joint in-plane screen of one tile on the calculator's device, porder(j0:j1) with their records
    !! candidates(1:j1-j0+1): the particles on the centring disk first, where there are any, each then moved to the
    !! window about its optimum; then every live particle's box. One thread, as for submit_tile
    subroutine joint_inpl_screen_tile( self, tab, tile, candidates, j0, j1 )
        class(eul_prob_fill),      intent(inout) :: self
        class(eul_prob_tab),       intent(inout) :: tab
        class(pftc_tile),          intent(inout) :: tile
        type(eul_prob_candidates), intent(inout) :: candidates(:)
        integer,                   intent(in)    :: j0, j1
        integer :: b
        if( any(candidates(1:j1-j0+1)%l_live .and. candidates(1:j1-j0+1)%nrw > 0 .and. candidates(1:j1-j0+1)%imap == SHIFTMAP_CENTRE) )then
            call self%submit_joint_inpl_screen(tab, tile, candidates, j0, j1, .true.)
            call self%collect_joint_inpl_screen(tab, tile, candidates, j0, j1, .true.)
            do b = 1, j1 - j0 + 1
                if( .not. candidates(b)%l_live .or. candidates(b)%nrw < 1 ) cycle
                if( candidates(b)%imap == SHIFTMAP_CENTRE ) call self%window_about_centre(tab, candidates(b), tab%pinds(self%porder(j0+b-1)))
            enddo
        endif
        call self%submit_joint_inpl_screen(tab, tile, candidates, j0, j1, .false.)
        call self%collect_joint_inpl_screen(tab, tile, candidates, j0, j1, .false.)
        do b = 1, j1 - j0 + 1
            if( candidates(b)%l_live ) call add_centre(tab, candidates(b))
        enddo
    end subroutine joint_inpl_screen_tile

    !> One screen of the tile submitted: every live particle's candidate pairs, a particle after the other in the
    !! candidate pool's order, or only those of the particles on the centring disk (l_centring). The results stay
    !! on the device until collect_joint_inpl_screen
    subroutine submit_joint_inpl_screen( self, tab, tile, candidates, j0, j1, l_centring )
        class(eul_prob_fill),      intent(inout) :: self
        class(eul_prob_tab),       intent(inout) :: tab
        class(pftc_tile),          intent(inout) :: tile
        type(eul_prob_candidates), intent(in)    :: candidates(:)
        integer,                   intent(in)    :: j0, j1
        logical,                   intent(in)    :: l_centring
        integer,  allocatable :: iptcls(:), imaps(:), pair_ptcl(:), irefs(:)
        real(dp), allocatable :: temps(:,:)
        real(sp), allocatable :: centres(:,:)
        logical,  allocatable :: l_take(:)
        real(dp) :: t0
        integer  :: b, n, np, k
        t0 = omp_get_wtime()
        l_take = screened_now(candidates(1:j1-j0+1), l_centring)
        n  = count(l_take)
        np = sum(candidates(1:j1-j0+1)%nrw, mask=l_take)
        allocate(iptcls(n), imaps(n), temps(3,n), centres(2,n), pair_ptcl(np), irefs(np))
        n  = 0
        np = 0
        do b = 1, j1 - j0 + 1
            if( .not. l_take(b) ) cycle
            n = n + 1
            iptcls(n)    = tab%pinds(self%porder(j0+b-1))
            imaps(n)     = candidates(b)%imap
            centres(:,n) = candidates(b)%centre
            temps(:,n) = [candidates(b)%temp_s, candidates(b)%prior_w_map, candidates(b)%temp_s / real(tab%p_ptr%prob_beta, dp)]
            do k = 1, candidates(b)%nrw
                np = np + 1
                pair_ptcl(np) = n
                irefs(np)     = candidates(b)%rw_ref(k)
            enddo
        enddo
        call tab%b_ptr%pftc%submit_tile_joint_inpl_screen(tile, n, iptcls, imaps, temps, centres, np, pair_ptcl, irefs)
        deallocate(iptcls, imaps, temps, centres, pair_ptcl, irefs, l_take)
        tab%fill_profile%tile_times(3) = tab%fill_profile%tile_times(3) + (omp_get_wtime() - t0)
        self%ts_refine(1) = self%ts_refine(1) + (omp_get_wtime() - t0)
    end subroutine submit_joint_inpl_screen

    !> the submitted screen's pairs fetched from the device into the records of its particles, in the order submitted
    subroutine collect_joint_inpl_screen( self, tab, tile, candidates, j0, j1, l_centring )
        class(eul_prob_fill),      intent(inout) :: self
        class(eul_prob_tab),       intent(inout) :: tab
        class(pftc_tile),          intent(inout) :: tile
        type(eul_prob_candidates), intent(inout) :: candidates(:)
        integer,                   intent(in)    :: j0, j1
        logical,                   intent(in)    :: l_centring
        integer,  allocatable :: irots(:)
        real(sp), allocatable :: xys(:,:), losses(:), sdevs(:)
        logical,  allocatable :: l_take(:)
        real(dp) :: t0
        integer  :: b, np, q, nr
        t0 = omp_get_wtime()
        l_take = screened_now(candidates(1:j1-j0+1), l_centring)
        np = sum(candidates(1:j1-j0+1)%nrw, mask=l_take)
        allocate(irots(np), xys(2,np), losses(np), sdevs(np))
        call tab%b_ptr%pftc%collect_tile_joint_inpl_screen(tile, np, irots, xys, losses, sdevs)
        q = 0
        do b = 1, j1 - j0 + 1
            if( .not. l_take(b) ) cycle
            nr = candidates(b)%nrw
            candidates(b)%rw_irot(1:nr) = irots(q+1:q+nr)
            candidates(b)%rw_xy(:,1:nr) = xys(:,q+1:q+nr)
            candidates(b)%rw_loss(1:nr) = losses(q+1:q+nr)
            candidates(b)%rw_sdev(1:nr) = sdevs(q+1:q+nr)
            q = q + nr
        enddo
        deallocate(irots, xys, losses, sdevs, l_take)
        tab%fill_profile%tile_times(4) = tab%fill_profile%tile_times(4) + (omp_get_wtime() - t0)
        self%ts_refine(1) = self%ts_refine(1) + (omp_get_wtime() - t0)
    end subroutine collect_joint_inpl_screen

    !> the particles a screen of the tile takes: the live ones with candidate pairs, of them only those on the
    !! centring disk when l_centring
    pure function screened_now( candidates, l_centring ) result( l_take )
        type(eul_prob_candidates), intent(in) :: candidates(:)
        logical,                   intent(in) :: l_centring
        logical :: l_take(size(candidates))
        l_take = candidates%l_live .and. candidates%nrw > 0
        if( l_centring ) l_take = l_take .and. candidates%imap == SHIFTMAP_CENTRE
    end function screened_now

    !> stage keep: the joint in-plane screen's records by table reference, a width kept only for a loss within its state's budget
    !! of best losses so far, in the candidate pool's order
    subroutine keep( self, tab, slot, candidates, ithr_loc )
        class(eul_prob_fill),      intent(inout) :: self
        class(eul_prob_tab),       intent(inout) :: tab
        type(eul_prob_slot),       intent(inout) :: slot
        type(eul_prob_candidates), intent(in)    :: candidates
        integer,                   intent(in)    :: ithr_loc
        real(dp) :: t0
        real     :: loss_cell
        integer  :: ri_loc, k_loc, si_loc
        if( .not. candidates%l_live ) return
        t0 = omp_get_wtime()
        slot%scr_loss(:) = huge(1.0)
        slot%width_best  = huge(1.)
        do k_loc = 1, candidates%nrw
            ri_loc    = candidates%rw_ri(k_loc)
            si_loc    = (ri_loc - 1) / tab%p_ptr%nspace + 1
            loss_cell = candidates%rw_loss(k_loc)
            slot%scr_sdev(ri_loc) = candidates%rw_sdev(k_loc)
            if( loss_cell > maxval(slot%width_best(:,si_loc)) ) slot%scr_sdev(ri_loc) = -1.
            call update_joint_inpl_screen_best(loss_cell, slot%width_best(:,si_loc))
            slot%scr_irot(ri_loc) = candidates%rw_irot(k_loc)
            slot%scr_xy(:,ri_loc) = candidates%rw_xy(:,k_loc)
            slot%scr_loss(ri_loc) = loss_cell
            self%n_joint_inpl_screens_thr(ithr_loc) = self%n_joint_inpl_screens_thr(ithr_loc) + 1_int64
        enddo
        self%ts_refine(ithr_loc) = self%ts_refine(ithr_loc) + (omp_get_wtime() - t0)
    end subroutine keep

    !> Stage refine: the projs_ns best of the joint in-plane screen refined at full resolution about their coarse optima
    !! (minimize_in_cell), with several active states each block's nper best. Each refinement compares with the
    !! pair's best at the stored shift that the stage score kept, not with a scan of its own: the particle is the
    !! kwork-th of lane ilane of the route's row minima
    subroutine refine( self, tab, slot, candidates, i_loc, iptcl_loc, ithr_loc, l_disk, kwork, ilane )
        class(eul_prob_fill),      intent(inout) :: self
        class(eul_prob_tab),       intent(inout) :: tab
        type(eul_prob_slot),       intent(inout) :: slot
        type(eul_prob_candidates), intent(in)    :: candidates
        integer,                   intent(in)    :: i_loc, iptcl_loc, ithr_loc, kwork, ilane
        logical,                   intent(in)    :: l_disk
        type(pftc_shsrch_grad), pointer :: gso
        real(dp) :: t0, xcell(2)
        real     :: loss_pose, dist_loc, cxy(3)
        integer  :: ri_loc, irot_loc, j_loc, nbest, si_loc, nb_loc
        logical  :: l_cont_refined
        if( .not. candidates%l_live ) return
        t0 = omp_get_wtime()
        ! the thread's search object of the particle's box: the window's or the disk's
        gso => self%grad_shsrch_obj(ithr_loc)
        if( l_disk ) gso => self%grad_shsrch_disk(ithr_loc)
        ! the refinement of the joint in-plane screen's best: the box's optimum if it beat the origin, minimize's baseline; else the
        ! coarse optimum, scored at full resolution, if it beats the origin's row; else that row stands
        slot%locn(:) = 0
        if( tab%nstates > 1 )then
            ! each block's nper best of its joint in-plane screen
            nb_loc = min(self%nper, candidates%nblk)
            nbest  = 0
            do si_loc = 1, tab%nstates
                slot%locn(nbest+1:nbest+nb_loc) = minnloc(slot%scr_loss((si_loc-1)*tab%p_ptr%nspace+1:&
                    &si_loc*tab%p_ptr%nspace), nb_loc) + (si_loc - 1) * tab%p_ptr%nspace
                nbest = nbest + nb_loc
            enddo
        else
            nbest = min(self%projs_ns, candidates%ncandidates)
            slot%locn(1:nbest) = minnloc(slot%scr_loss(:), nbest)
        endif
        do j_loc = 1, nbest
            ri_loc = slot%locn(j_loc)
            if( ri_loc < 1 ) cycle
            if( slot%scr_loss(ri_loc) >= huge(1.0)/2. ) cycle
            call gso%set_indices(tab%ref_full(ri_loc), iptcl_loc)
            irot_loc = slot%scr_irot(ri_loc)
            ! the origin's best from the block's row: exp(-loss) as the scan gives it, a negative loss being rounding
            call gso%minimize_in_cell(irot_loc, slot%scr_xy(:,ri_loc), self%step_map(candidates%imap), cxy, l_cont_refined,&
                &disk_radius=merge(real(self%radius_disk), 0., l_disk),&
                &origin_corr=eulprob_corr_switch(max(0., self%dmins_blk((kwork-1)*tab%nrefs+ri_loc,ilane)), OBJFUN_EUCLID))
            dist_loc = eulprob_dist_switch(cxy(1), tab%p_ptr%cc_objfun)
            if( .not. l_cont_refined .and. .not. (dist_loc < self%rows_batch(ri_loc,i_loc)%dist) ) cycle
            self%rows_batch(ri_loc,i_loc) = prob_dense_entry(dist_loc, irot_loc)
            xcell = real(cxy(2:3), dp)
            self%nrefined_batch(i_loc) = self%nrefined_batch(i_loc) + 1
            ! the pose's loss for the insertion: the data term with the map's prior on the increment at the physical
            ! temperature
            loss_pose = insert_pose_loss(dist_loc, xcell, self%prior_w, tab%temps(i_loc))
            self%refined_batch(self%nrefined_batch(i_loc),i_loc) = prob_refined_entry(i_loc, ri_loc, real(xcell(1)), real(xcell(2)), loss_pose,&
                &slot%scr_sdev(ri_loc))
        enddo
        self%ts_refine(ithr_loc) = self%ts_refine(ithr_loc) + (omp_get_wtime() - t0)
    end subroutine refine

    !> stage refine_seeded, the seeded path after the block's scores: the refinement of the row's best, the temperature
    subroutine refine_seeded( self, tab, i_loc, iptcl_loc, ithr_loc, shift_seed )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: i_loc, iptcl_loc, ithr_loc
        real,                 intent(in)    :: shift_seed(3)
        real(dp) :: t0
        t0 = omp_get_wtime()
        ! the particle's own shift prior again (the block's later seeds set theirs on the thread's search object)
        if( tab%p_ptr%l_shift_prior ) call self%grad_shsrch_obj(ithr_loc)%set_shift_prior(self%sigma2_prior,&
            &posterior_temperature(tab%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), tab%b_ptr%pftc%get_pftsz()))
        call self%refine_best_refs(tab, i_loc, iptcl_loc, ithr_loc, shift_seed)
        self%ts_refine(ithr_loc) = self%ts_refine(ithr_loc) + (omp_get_wtime() - t0)
        tab%temps(i_loc) = posterior_temperature(tab%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), tab%b_ptr%pftc%get_pftsz())
    end subroutine refine_seeded

    !> the path without shifts after the block's scores: the particle's temperature
    subroutine temper( self, tab, i_loc, iptcl_loc )
        class(eul_prob_fill), intent(in)    :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: i_loc, iptcl_loc
        tab%temps(i_loc) = posterior_temperature(tab%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc),&
            &tab%b_ptr%pftc%get_pftsz())
    end subroutine temper

    !> Stage diagnose (prob_post_diag=yes; nothing otherwise).
    !! The pose posterior over the particle's finished production row (posterior-drawn in-plane,
    !! the best projs_ns shift-refined) at the temperature of its weighted power, with the angular
    !! spread of the references holding 99% of the mass about the mode (the mode's state, across the
    !! symmetry operations). Then the controls: the identical-pose null test, the kernel re-scored at the production mode's
    !! exact (reference, shift, grid rotation) against the stored loss, with the kernel the stored value
    !! came from (the shift search's shifted-reference kernel at the frame-converted stored shift, or the
    !! seed bank); the deterministic row on the matcher's references (best grid rotation at the
    !! particle-frame seed, through the bank when the particle has one, no sampling, no refinement), the
    !! search test; and, when the real halves are loaded beside the references, the same deterministic
    !! row on the particle's own real half and on the other one, the reference test, with the
    !! self-reinforcement test at the pose the particle went into its half with.
    subroutine diagnose( self, tab, ib_loc, i_loc, iptcl_loc, ithr_loc, shift_xy, l_bank )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: ib_loc, i_loc, iptcl_loc, ithr_loc
        real,                 intent(in)    :: shift_xy(2)
        logical,              intent(in)    :: l_bank
        type(ori) :: o_prev_loc
        logical   :: l_refined
        real      :: temp, pmax, neff, euls_min(3), euls_d(3), euls_h(3), euls_x(3), euls_sym(3), euldist, inpldist
        real      :: sh_mode(2), sh_kernel(2), dist_loc, dist_at, dist_own, dist_other, euls_prev(3)
        integer   :: imin, k99, nvalid, ri_loc, istate_min, iproj_min, irot_loc, irot_min, j_loc
        integer   :: imin_d, k99_d, nvalid_d, imin_h, k99_h, nvalid_h, imin_x, k99_x, nvalid_x
        integer   :: prev_state, prev_proj, irot_prev, irot_ctrl, iref_prev, nrots_loc
        if( .not. self%l_post ) return
        temp = posterior_temperature(tab%b_ptr%pftc%wsqsum_ptcl_now(iptcl_loc), tab%b_ptr%pftc%get_pftsz())
        call posterior_row_stats(tab%nrefs, self%rows_batch(:,i_loc)%dist, temp, self%post_w(:,ithr_loc), &
            &self%post_inds(:,ithr_loc), imin, pmax, neff, k99, nvalid)
        self%post_batch(i_loc)%iptcl  = iptcl_loc
        self%post_batch(i_loc)%nvalid = nvalid
        self%post_batch(i_loc)%temp   = temp
        self%post_batch(i_loc)%pmax   = pmax
        self%post_batch(i_loc)%neff   = neff
        self%post_batch(i_loc)%k99    = k99
        if( nvalid == 0 ) return
        istate_min = tab%ref_state(imin)
        iproj_min  = tab%ref_proj(imin)
        irot_min   = self%rows_batch(imin,i_loc)%inpl
        self%post_batch(i_loc)%istate = istate_min
        self%post_batch(i_loc)%iproj  = iproj_min
        self%post_batch(i_loc)%lmin   = self%rows_batch(imin,i_loc)%dist
        euls_min = tab%b_ptr%eulspace%get_euler(iproj_min)
        self%post_batch(i_loc)%spread = self%spread_about(tab, istate_min, euls_min, k99, self%post_w(:,ithr_loc), self%post_inds(:,ithr_loc))
        ! the null test, with the kernel the stored value came from. A refined mode: the shift search's
        ! shifted-reference kernel (gen_euclids) at the stored shift, which the search returns in the
        ! particle frame (shift_ref2ptcl of the kernel-frame minimizer), converted back with shift_ptcl2ref;
        ! null_b is the stored shift fed to the kernel as it is, the wrong frame. An unrefined mode with a
        ! seed bank: the bank kernel at the stored rotation; null_b the shifted-reference kernel at the
        ! frame-converted seed, which differs by the angular Nyquist bin the latter drops. Neither: the
        ! unshifted kernel for both.
        l_refined = .false.
        sh_mode   = shift_xy
        do j_loc = 1,self%nrefined_batch(i_loc)
            if( self%refined_batch(j_loc,i_loc)%ri == imin )then
                sh_mode   = [self%refined_batch(j_loc,i_loc)%x, self%refined_batch(j_loc,i_loc)%y]
                l_refined = .true.
                exit
            endif
        end do
        if( irot_min >= 1 )then
            if( l_refined )then
                self%post_batch(i_loc)%mode_src = 1
                sh_kernel = shift_ptcl2ref(sh_mode, tab%b_ptr%pftc%get_rot(irot_min))
                call tab%b_ptr%pftc%gen_euclid_val_at(tab%ref_full(imin), iptcl_loc, sh_kernel, irot_min, dist_at)
                self%post_batch(i_loc)%null_a = temp * (dist_at - self%rows_batch(imin,i_loc)%dist)
                call tab%b_ptr%pftc%gen_euclid_val_at(tab%ref_full(imin), iptcl_loc, sh_mode, irot_min, dist_at)
                self%post_batch(i_loc)%null_b = temp * (dist_at - self%rows_batch(imin,i_loc)%dist)
            else if( l_bank )then
                self%post_batch(i_loc)%mode_src = 2
                call tab%b_ptr%pftc%gen_euclid_val_at_bank(tab%ref_full(imin), iptcl_loc, self%seed_bank(:,:,ib_loc,ithr_loc), irot_min,&
                    &dist_at)
                self%post_batch(i_loc)%null_a = temp * (dist_at - self%rows_batch(imin,i_loc)%dist)
                sh_kernel = shift_ptcl2ref(shift_xy, tab%b_ptr%pftc%get_rot(irot_min))
                call tab%b_ptr%pftc%gen_euclid_val_at(tab%ref_full(imin), iptcl_loc, sh_kernel, irot_min, dist_at)
                self%post_batch(i_loc)%null_b = temp * (dist_at - self%rows_batch(imin,i_loc)%dist)
            else
                self%post_batch(i_loc)%mode_src = 3
                call tab%b_ptr%pftc%gen_euclid_val_at(tab%ref_full(imin), iptcl_loc, [0.,0.], irot_min, dist_at)
                self%post_batch(i_loc)%null_a = temp * (dist_at - self%rows_batch(imin,i_loc)%dist)
                self%post_batch(i_loc)%null_b = self%post_batch(i_loc)%null_a
            endif
        endif
        ! the deterministic row on the matcher's references: the search test. The production search scored
        ! every reference at the particle-frame seed through the bank (a reference shift is one frame per
        ! rotation, so the seed cannot be fed to the shifted-reference kernel); without a bank the seed is
        ! below the shift tolerance and the unshifted kernel is the production's
        do ri_loc = 1,tab%nrefs
            call self%deterministic_best(tab, tab%ref_full(ri_loc), iptcl_loc, ib_loc, ithr_loc, l_bank, .false., dist_loc, irot_loc)
            self%post_d(ri_loc,ithr_loc) = dist_loc
        end do
        call posterior_row_stats(tab%nrefs, self%post_d(:,ithr_loc), temp, self%post_wd(:,ithr_loc), &
            &self%post_indsd(:,ithr_loc), imin_d, pmax, neff, k99_d, nvalid_d)
        if( nvalid_d == 0 ) return
        self%post_batch(i_loc)%iproj_d = tab%ref_proj(imin_d)
        self%post_batch(i_loc)%lmin_d  = self%post_d(imin_d,ithr_loc)
        self%post_batch(i_loc)%pmax_d  = pmax
        self%post_batch(i_loc)%neff_d  = neff
        self%post_batch(i_loc)%k99_d   = k99_d
        euls_d = tab%b_ptr%eulspace%get_euler(tab%ref_proj(imin_d))
        self%post_batch(i_loc)%spread_d = self%spread_about(tab, tab%ref_state(imin_d), euls_d, k99_d, self%post_wd(:,ithr_loc), self%post_indsd(:,ithr_loc))
        ! sym_dists returns degrees
        call tab%b_ptr%pgrpsyms%sym_dists(euls_min, euls_d, euls_sym, euldist, inpldist)
        self%post_batch(i_loc)%dist_d = euldist
        self%post_batch(i_loc)%rank_d = rank_in_row(self%post_d(:,ithr_loc), imin)
        if( .not. tab%post_has_halves ) return
        ! the deterministic row on the particle's own real half: the references of the diagnostic model
        ! follow the matcher's, direction for direction
        do ri_loc = 1,tab%nrefs
            call self%deterministic_best(tab, tab%ref_full(ri_loc) + tab%post_ref_offset, iptcl_loc, ib_loc, ithr_loc, l_bank, .false.,&
                &dist_loc, irot_loc)
            self%post_h(ri_loc,ithr_loc) = dist_loc
        end do
        call posterior_row_stats(tab%nrefs, self%post_h(:,ithr_loc), temp, self%post_wh(:,ithr_loc), &
            &self%post_indsh(:,ithr_loc), imin_h, pmax, neff, k99_h, nvalid_h)
        if( nvalid_h == 0 ) return
        self%post_batch(i_loc)%iproj_h = tab%ref_proj(imin_h)
        self%post_batch(i_loc)%lmin_h  = self%post_h(imin_h,ithr_loc)
        self%post_batch(i_loc)%pmax_h  = pmax
        self%post_batch(i_loc)%neff_h  = neff
        self%post_batch(i_loc)%k99_h   = k99_h
        euls_h = tab%b_ptr%eulspace%get_euler(tab%ref_proj(imin_h))
        self%post_batch(i_loc)%spread_h = self%spread_about(tab, tab%ref_state(imin_h), euls_h, k99_h, self%post_wh(:,ithr_loc), self%post_indsh(:,ithr_loc))
        call tab%b_ptr%pgrpsyms%sym_dists(euls_d, euls_h, euls_sym, euldist, inpldist)
        self%post_batch(i_loc)%dist_h = euldist
        self%post_batch(i_loc)%rank_h = rank_in_row(self%post_h(:,ithr_loc), imin_d)
        ! the same row on the other real half: the reference test
        do ri_loc = 1,tab%nrefs
            call self%deterministic_best(tab, tab%ref_full(ri_loc) + tab%post_ref_offset, iptcl_loc, ib_loc, ithr_loc, l_bank, .true.,&
                &dist_loc, irot_loc)
            self%post_x(ri_loc,ithr_loc) = dist_loc
        end do
        call posterior_row_stats(tab%nrefs, self%post_x(:,ithr_loc), temp, self%post_wx(:,ithr_loc), &
            &self%post_indsx(:,ithr_loc), imin_x, pmax, neff, k99_x, nvalid_x)
        if( nvalid_x == 0 ) return
        self%post_batch(i_loc)%iproj_x = tab%ref_proj(imin_x)
        self%post_batch(i_loc)%lmin_x  = self%post_x(imin_x,ithr_loc)
        self%post_batch(i_loc)%pmax_x  = pmax
        self%post_batch(i_loc)%neff_x  = neff
        self%post_batch(i_loc)%k99_x   = k99_x
        euls_x = tab%b_ptr%eulspace%get_euler(tab%ref_proj(imin_x))
        self%post_batch(i_loc)%spread_x = self%spread_about(tab, tab%ref_state(imin_x), euls_x, k99_x, self%post_wx(:,ithr_loc), self%post_indsx(:,ithr_loc))
        call tab%b_ptr%pgrpsyms%sym_dists(euls_h, euls_x, euls_sym, euldist, inpldist)
        self%post_batch(i_loc)%dist_x = euldist
        self%post_batch(i_loc)%rank_x = rank_in_row(self%post_x(:,ithr_loc), imin_h)
        ! the self-reinforcement test at the pose the particle went into its half with: its previous
        ! direction on the current grid, its previous in-plane rotation, no residual shift (the image is
        ! shifted by its stored shift when it is prepared); the control a half turn away in-plane
        call self%get_particle_context(tab, iptcl_loc, o_prev_loc, prev_state, prev_proj)
        if( prev_state >= 1 .and. prev_state <= tab%p_ptr%nstates .and. &
            &prev_proj >= 1 .and. prev_proj <= tab%p_ptr%nspace )then
            if( tab%state_exists(prev_state) )then
                nrots_loc = tab%b_ptr%pftc%get_nrots()
                iref_prev = (prev_state-1)*tab%p_ptr%nspace + prev_proj + tab%post_ref_offset
                ! the previous in-plane rotation about the previous direction (the angle sits in e1 at a pole)
                euls_prev = euler_about_cell(o_prev_loc%get_euler(), tab%b_ptr%eulspace%get_euler(prev_proj))
                irot_prev = tab%b_ptr%pftc%get_roind(360. - euls_prev(3))
                if( irot_prev >= 1 .and. irot_prev <= nrots_loc )then
                    irot_ctrl = irot_prev + nrots_loc/2
                    if( irot_ctrl > nrots_loc ) irot_ctrl = irot_ctrl - nrots_loc
                    call tab%b_ptr%pftc%gen_euclid_val_at(iref_prev, iptcl_loc, [0.,0.], irot_prev, dist_own)
                    call tab%b_ptr%pftc%gen_euclid_val_at(iref_prev, iptcl_loc, [0.,0.], irot_prev, dist_other, cross=.true.)
                    self%post_batch(i_loc)%iproj_p   = prev_proj
                    self%post_batch(i_loc)%self_nats = temp * (dist_other - dist_own)
                    call tab%b_ptr%pftc%gen_euclid_val_at(iref_prev, iptcl_loc, [0.,0.], irot_ctrl, dist_own)
                    call tab%b_ptr%pftc%gen_euclid_val_at(iref_prev, iptcl_loc, [0.,0.], irot_ctrl, dist_other, cross=.true.)
                    self%post_batch(i_loc)%ctrl_nats = temp * (dist_other - dist_own)
                endif
            endif
        endif
        call o_prev_loc%kill
    end subroutine diagnose

    !> the Euclidean loss of reference iref (the calculator's index) at its best grid rotation, at the
    !! particle-frame seed through the bank when the particle has one, unshifted otherwise; own slot or,
    !! with cross, the other half's
    subroutine deterministic_best( self, tab, iref, iptcl_loc, ib_loc, ithr_loc, l_bank_loc, cross, dist_loc, irot_loc )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: iref, iptcl_loc, ib_loc, ithr_loc
        logical,              intent(in)    :: l_bank_loc, cross
        real,                 intent(out)   :: dist_loc
        integer,              intent(out)   :: irot_loc
        if( l_bank_loc )then
            call tab%b_ptr%pftc%gen_best_euclid_val_bank(iref, iptcl_loc, self%seed_bank(:,:,ib_loc,ithr_loc), dist_loc, irot_loc,&
                &cross=cross)
        else if( cross )then
            call tab%b_ptr%pftc%gen_best_euclid_val_cross(iref, iptcl_loc, [0.,0.], dist_loc, irot_loc)
        else
            call tab%b_ptr%pftc%gen_best_objfun_val(iref, iptcl_loc, [0.,0.], dist_loc, irot_loc)
        endif
    end subroutine deterministic_best

    !> the rank of reference iref in a row of losses (1: the lowest)
    integer function rank_in_row( row, iref ) result( rank )
        real,    intent(in) :: row(:)
        integer, intent(in) :: iref
        integer :: ri_loc
        rank = 1
        do ri_loc = 1,size(row)
            if( row(ri_loc) < row(iref) ) rank = rank + 1
        end do
    end function rank_in_row

    !> the posterior-weighted mean angular distance (degrees) of the k99 references holding 99% of
    !! the mass from the mode's direction, in the mode's state, across the symmetry operations;
    !! w ascending with its reference order inds, as posterior_row_stats leaves them
    real function spread_about( self, tab, istate_mode, euls_mode, k99_loc, w, inds ) result( spread )
        class(eul_prob_fill), intent(in)    :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: istate_mode, k99_loc
        real,                 intent(in)    :: euls_mode(3), w(:)
        integer,              intent(in)    :: inds(:)
        real(dp) :: wsum, dsum
        real     :: euls(3), euls_sym(3), euldist, inpldist
        integer  :: j_loc, ri_loc
        spread = 0.
        wsum   = 0.d0
        dsum   = 0.d0
        do j_loc = tab%nrefs, tab%nrefs - k99_loc + 1, -1
            ri_loc = inds(j_loc)
            if( tab%ref_state(ri_loc) /= istate_mode ) cycle
            euls = tab%b_ptr%eulspace%get_euler(tab%ref_proj(ri_loc))
            ! sym_dists returns degrees
            call tab%b_ptr%pgrpsyms%sym_dists(euls_mode, euls, euls_sym, euldist, inpldist)
            wsum = wsum + real(w(j_loc),dp)
            dsum = dsum + real(w(j_loc),dp) * real(euldist,dp)
        end do
        if( wsum > 0.d0 ) spread = real(dsum / wsum)
    end function spread_about

    subroutine get_particle_context( self, tab, iptcl_loc, o_prev_loc, prev_state, prev_proj )
        class(eul_prob_fill), intent(in)    :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: iptcl_loc
        type(ori),            intent(inout) :: o_prev_loc
        integer,              intent(out)   :: prev_state, prev_proj
        call tab%b_ptr%spproj_field%get_ori(iptcl_loc, o_prev_loc)
        prev_state = o_prev_loc%get_state()
        prev_proj  = tab%b_ptr%eulspace%find_closest_proj(o_prev_loc)
    end subroutine get_particle_context

    subroutine estimate_shift_seed( self, tab, iptcl_loc, ithr_loc, prev_state, prev_proj, o_prev_loc, shift_seed, irot_seed )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: iptcl_loc, ithr_loc, prev_state, prev_proj
        type(ori),            intent(inout) :: o_prev_loc
        real,                 intent(out)   :: shift_seed(3)
        integer,              intent(out)   :: irot_seed !< in-plane rotation the estimate ends at (0: zero shift)
        integer :: irot, iref
        real    :: euls_prev(3)
        shift_seed = 0.
        irot_seed  = 0
        if( .not. self%l_sh_first ) return
        if( prev_state < 1 .or. prev_state > tab%p_ptr%nstates ) return
        if( prev_proj  < 1 .or. prev_proj  > tab%p_ptr%nspace  ) return
        if( .not. tab%state_exists(prev_state) ) return
        iref = (prev_state-1)*tab%p_ptr%nspace + prev_proj
        ! the previous in-plane rotation about the previous direction (the angle sits in e1 at a pole)
        euls_prev = euler_about_cell(o_prev_loc%get_euler(), tab%b_ptr%eulspace%get_euler(prev_proj))
        irot      = tab%b_ptr%pftc%get_roind(360. - euls_prev(3))
        call self%grad_shsrch_obj(ithr_loc)%set_indices(iref, iptcl_loc)
        shift_seed = self%grad_shsrch_obj(ithr_loc)%minimize(irot=irot, sh_rot=.false.)
        if( irot == 0 ) shift_seed(2:3) = 0.
        irot_seed = irot
    end subroutine estimate_shift_seed

    !> the projs_ns best references of the row refined; with several active states each state's block its nper
    !! best (locn holds the blocks' lists one after the other, each ascending)
    subroutine refine_best_refs( self, tab, i_loc, iptcl_loc, ithr_loc, shift_seed )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer,              intent(in)    :: i_loc, iptcl_loc, ithr_loc
        real,                 intent(in)    :: shift_seed(3)
        integer :: j_loc, ri_loc, istate_loc, iproj_loc, irot_loc, jbest, si_loc, rank_loc
        real    :: refined_shift(3), dbest
        if( tab%nstates > 1 )then
            do si_loc = 1, tab%nstates
                self%locn((si_loc-1)*self%nper+1:si_loc*self%nper,ithr_loc) = minnloc(self%rows_batch((si_loc-1)*tab%p_ptr%nspace+1:&
                    &si_loc*tab%p_ptr%nspace,i_loc)%dist, self%nper) + (si_loc - 1) * tab%p_ptr%nspace
            enddo
        else
            self%locn(:,ithr_loc) = minnloc(self%rows_batch(:,i_loc)%dist, self%projs_ns) ! ascending: j is the unrefined rank
        endif
        do j_loc = 1,self%ncap
            ri_loc     = self%locn(j_loc,ithr_loc)
            istate_loc = tab%ref_state(ri_loc)
            iproj_loc  = tab%ref_proj(ri_loc)
            call self%grad_shsrch_obj(ithr_loc)%set_indices(tab%ref_full(ri_loc), iptcl_loc)
            ! the drawn rotation of the unrefined row (the loop refines each reference of locn once)
            irot_loc = self%rows_batch(ri_loc,i_loc)%inpl
            if( self%l_sh_first )then
                refined_shift = seeded_window_refine(self%grad_shsrch_obj(ithr_loc), tab%b_ptr%pftc, shift_seed(2:3), &
                    &irot_loc, tab%p_ptr%trs)
            else
                refined_shift = self%grad_shsrch_obj(ithr_loc)%minimize(irot=irot_loc, sh_rot=.true.)
            endif
            if( irot_loc > 0 )then
                self%rows_batch(ri_loc,i_loc) = prob_dense_entry(eulprob_dist_switch(refined_shift(1),&
                    &tab%p_ptr%cc_objfun), irot_loc)
                self%nrefined_batch(i_loc) = self%nrefined_batch(i_loc) + 1
                self%refined_batch(self%nrefined_batch(i_loc),i_loc) = prob_refined_entry(i_loc, ri_loc,&
                    &refined_shift(2), refined_shift(3), self%rows_batch(ri_loc,i_loc)%dist, -1.)
            endif
        enddo
        ! the bench record of whether the budget binds: the unrefined rank of the entry lowest after refinement
        ! (within its state's block)
        jbest = 0
        dbest = huge(dbest)
        do j_loc = 1,self%ncap
            if( self%rows_batch(self%locn(j_loc,ithr_loc),i_loc)%dist < dbest )then
                dbest = self%rows_batch(self%locn(j_loc,ithr_loc),i_loc)%dist
                jbest = j_loc
            endif
        enddo
        if( jbest < 1 .or. minval(self%rows_batch(:,i_loc)%dist) < dbest )then
            self%rank_ithr(11,ithr_loc) = self%rank_ithr(11,ithr_loc) + 1_int64
        else
            rank_loc = mod(jbest - 1, self%nper) + 1
            if( rank_loc == 1 ) self%rank_ithr(0,ithr_loc) = self%rank_ithr(0,ithr_loc) + 1_int64
            j_loc = min(10, (rank_loc - 1) * 10 / self%nper + 1)
            self%rank_ithr(j_loc,ithr_loc) = self%rank_ithr(j_loc,ithr_loc) + 1_int64
        endif
    end subroutine refine_best_refs

    ! THE END

    !> the batch's rows to the table (they move), the diagnostic's lines to its file, and the range's counters into
    !! the table's cost record (the search objects' are read before kill resets them)
    subroutine deliver( self, tab )
        class(eul_prob_fill), intent(inout) :: self
        class(eul_prob_tab),  intent(inout) :: tab
        integer :: ithr
        call tab%keep_batch_rows(self%rows_batch, self%refined_batch, self%nrefined_batch)
        if( self%l_post )then
            call tab%write_posterior_diag(self%i_first, self%i_last, self%post_batch)
        endif
        if( allocated(self%ts_seed) )then
            tab%fill_profile%ts_seed   = tab%fill_profile%ts_seed   + sum(self%ts_seed)
            tab%fill_profile%ts_score  = tab%fill_profile%ts_score  + sum(self%ts_score)
            tab%fill_profile%ts_refine = tab%fill_profile%ts_refine + sum(self%ts_refine)
            tab%fill_profile%nthr      = nthr_glob
            tab%fill_profile%nrefs     = tab%nrefs
            tab%fill_profile%nrots     = tab%b_ptr%pftc%get_nrots()
            tab%fill_profile%nptcls    = tab%fill_profile%nptcls + int(self%i_last - self%i_first + 1, int64)
            if( tab%p_ptr%l_doshift )then
                tab%fill_profile%projs_ns = max(tab%fill_profile%projs_ns, self%ncap)
                tab%fill_profile%nrefined = tab%fill_profile%nrefined + int(self%i_last - self%i_first + 1, int64) * int(self%ncap, int64)
                tab%fill_profile%rank_counts = tab%fill_profile%rank_counts + sum(self%rank_ithr, dim=2)
            endif
            do ithr = 1,nthr_glob
                if( associated(self%grad_shsrch_obj)  ) call add_counters(self%grad_shsrch_obj(ithr))
                if( associated(self%grad_shsrch_disk) ) call add_counters(self%grad_shsrch_disk(ithr))
            end do
            tab%fill_profile%bank_builds = tab%fill_profile%bank_builds + self%seed_builds
            tab%fill_profile%joint_inpl_screens     = tab%fill_profile%joint_inpl_screens    + sum(self%n_joint_inpl_screens_thr)
            tab%fill_profile%disk_ptcls  = tab%fill_profile%disk_ptcls + sum(self%ndisk_thr)
            deallocate(self%ts_seed, self%ts_score, self%ts_refine, self%rank_ithr, self%ndisk_thr, self%n_joint_inpl_screens_thr)
        endif

    contains

        !> one search object's counters into the cost record (read before kill resets them)
        subroutine add_counters( gso )
            type(pftc_shsrch_grad), intent(inout) :: gso
            integer(int64) :: scans_ithr(2), fit_ithr(0:5), bank_ithr
            integer(int64) :: obj_ithr, grad_ithr, alt_ithr, grid_ithr, min_ithr
            real(dp)       :: secs_ithr(3)
            call gso%get_scan_profile(scans_ithr, secs_ithr)
            tab%fill_profile%scans      = tab%fill_profile%scans      + scans_ithr
            tab%fill_profile%scan_times = tab%fill_profile%scan_times + secs_ithr
            call gso%get_profile(obj_ithr, grad_ithr, alt_ithr, grid_ithr, min_ithr)
            tab%fill_profile%objective_evals = tab%fill_profile%objective_evals + obj_ithr
            tab%fill_profile%gradient_evals  = tab%fill_profile%gradient_evals  + grad_ithr
            tab%fill_profile%alternations    = tab%fill_profile%alternations    + alt_ithr
            tab%fill_profile%grid_points     = tab%fill_profile%grid_points     + grid_ithr
            tab%fill_profile%minimize_calls  = tab%fill_profile%minimize_calls  + min_ithr
            call gso%get_fit_profile(fit_ithr)
            bank_ithr = gso%get_bank_builds()
            tab%fill_profile%bank_builds = tab%fill_profile%bank_builds + bank_ithr
            tab%fill_profile%fit_counts  = tab%fill_profile%fit_counts  + fit_ithr
            tab%disk_ntable = tab%disk_ntable + gso%get_disk_rejects()
        end subroutine add_counters

    end subroutine deliver

    !> what the range sized, released (the counters went with deliver); a fill that never ran holds nothing
    subroutine kill( self )
        class(eul_prob_fill), intent(inout) :: self
        integer :: ithr
        if( allocated(self%ts_seed) )then
            deallocate(self%ts_seed, self%ts_score, self%ts_refine, self%rank_ithr, self%ndisk_thr, self%n_joint_inpl_screens_thr)
        endif
        if( associated(self%grad_shsrch_obj) )then
            do ithr = 1,size(self%grad_shsrch_obj)
                call self%grad_shsrch_obj(ithr)%kill
            end do
            deallocate(self%grad_shsrch_obj)
        endif
        if( associated(self%grad_shsrch_disk) )then
            do ithr = 1,size(self%grad_shsrch_disk)
                call self%grad_shsrch_disk(ithr)%kill
            end do
            deallocate(self%grad_shsrch_disk)
        endif
        if( allocated(self%seed_bank)      ) deallocate(self%seed_bank)
        if( allocated(self%dists_blk)      ) deallocate(self%dists_blk, self%irots_blk)
        if( allocated(self%irefs_tab)      ) deallocate(self%irefs_tab, self%porder)
        if( allocated(self%dmins_blk)      ) deallocate(self%dmins_blk)
        if( allocated(self%locn)           ) deallocate(self%locn)
        if( allocated(self%rows_batch)     ) deallocate(self%rows_batch)
        if( allocated(self%refined_batch)  ) deallocate(self%refined_batch)
        if( allocated(self%nrefined_batch) ) deallocate(self%nrefined_batch)
        if( allocated(self%post_batch) )then
            deallocate(self%post_batch, self%post_w, self%post_inds, self%post_d, self%post_wd, self%post_indsd, self%post_h,&
                &self%post_wh, self%post_indsh, self%post_x, self%post_wx, self%post_indsx)
        endif
        self%seed_builds = 0_int64
        self%nhalf       = 0
    end subroutine kill

end module simple_eul_prob_fill
