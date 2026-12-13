!@descr: rotational origin shift alignment of band-pass limited polar projections in the Fourier domain, gradient based minimizer
module simple_pftc_shsrch_grad
use iso_fortran_env,               only: int64
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use simple_core_module_api
use simple_opt_spec,       only: opt_spec
use simple_optimizer,      only: optimizer
use simple_builder,        only: builder
use simple_polarft_calc,   only: shift_ptcl2ref, shift_ref2ptcl
use simple_pftc_view_lane, only: pftc_view_lane, view_prior_terms
implicit none

public :: pftc_shsrch_grad
public :: fit_quadratic_step, grid_stencil_exists
public :: FIT_EDGE, FIT_CURVATURE, FIT_STEP, FIT_LIMITS, FIT_VALUE, FIT_NREASONS
public :: shsrch_lm_terms, shsrch_callback_profile
private
#include "simple_local_flags.inc"

integer,          parameter :: coarse_num_steps = 5             ! no. of coarse search steps in x AND y (hence real no. is its square)
integer,          parameter :: SHSRCH_SHIFT     = 1, SHSRCH_JOINT = 2, SHSRCH_JOINT_VIEW = 3 !< _VIEW: joint + two view tilts
! reasons the quadratic grid step falls back to the L-BFGS-B alternations
integer,          parameter :: FIT_EDGE           = 1, FIT_CURVATURE = 2, FIT_STEP = 3, FIT_LIMITS = 4, FIT_VALUE = 5, FIT_NREASONS = 5
real(dp),         parameter :: FIT_MIN_CURV_RATIO    = 0.01d0   ! smallest accepted ratio of the Hessian's eigenvalues
! the joint and view routes' 'lm' stops (euclid): a step gaining less than this in the draw's log-probability (loss x prob_beta x T)
real(dp),         parameter :: SHSRCH_JOINT_LOGP_TOL = 0.01d0
! a joint solve's judgement: a final cost this far outside its physical range is a series artifact (invalid solve), a
! gain must be material and not solver noise, and a solution this near a bound (of its range) never displaces the start
real(dp),         parameter :: JOINT_NEG_COST_TOL    = 1.d-2
real(dp),         parameter :: JOINT_IMPROVE_REL_TOL = 1.d-4
real(dp),         parameter :: JOINT_BOUND_TOL       = 1.d-3
! the optimiser of each mode (R6, one per client); testers pass either to the constructors
character(len=*), parameter :: SHSRCH_SOLVER         = 'lbfgsb' !< the shift mode (alternating and fixed angle)
character(len=*), parameter :: SHSRCH_JOINT_SOLVER   = 'lbfgsb' !< the joint shift and in-plane mode

type :: pftc_shsrch_grad
    private
    type(opt_spec)                :: ospec                                    !< optimizer specification object
    class(optimizer), pointer     :: opt_obj                  => null()       !< optimizer object
    class(builder),   pointer     :: b_ptr                    => null()       !< pointer to polarft_calc object for cost function evaluations
    integer                       :: reference                = 0             !< reference pft
    integer                       :: particle                 = 0             !< particle pft
    integer                       :: nrots                    = 0             !< # rotations
    integer                       :: maxits                   = 100           !< max # iterations
    integer                       :: cur_inpl_idx             = 0             !< index of inplane angle for shift search
    real                          :: cur_inpl_rotind          = 0.            !< continuous in-plane rotation index
    integer                       :: max_evals                = 5             !< max # inplrot/shsrch cycles
    logical                       :: opt_angle                = .true.        !< alternate discrete in-plane and shift optimization
    integer                       :: search_mode              = SHSRCH_SHIFT  !< configured numerical algorithm
    real(dp)                      :: joint_initial_cost       = 0.d0          !< first optimizer evaluation for monotonic acceptance
    logical                       :: joint_initial_cost_valid = .false.
    logical                       :: joint_cc                 = .false.       !< joint objective is cc (loss = -cc)
    character(len=8)              :: solver                   = SHSRCH_SOLVER !< 'lm' minimises the euclid shift loss L/W + w|d|^2, not -exp(-loss)
    real(dp)                      :: factr0                   = 0.d0          !< the joint mode's factr as specified (the 'lm' stop resets to it)
    real(dp)                      :: shift_curv(2,2)          = 0.d0          !< 'lm' shift mode: the curvature at grid rotation shift_curv_irot,
    integer                       :: shift_curv_irot          = 0             !< shift-independent, so formed once per rotation of a solve (0: none)
    logical                       :: coarse_init              = .false.       !< whether to perform an intial coarse search over the range
    integer(int64)                :: profile_objective_evals  = 0_int64
    integer(int64)                :: profile_gradient_evals   = 0_int64
    integer(int64)                :: profile_alternations     = 0_int64       !< L-BFGS-B / discrete in-plane alternations
    integer(int64)                :: profile_grid_points      = 0_int64       !< coarse-grid points scored
    integer(int64)                :: profile_minimize_calls   = 0_int64       !< calls of minimize
    integer(int64)                :: profile_disk_rejects     = 0_int64       !< refinements the disk bound sent back to their seed
    ! the discrete-angle callback: its calls, the rotation changes, and the 'lm' re-evaluations at a changed rotation
    integer(int64)                :: profile_callbacks        = 0_int64
    integer(int64)                :: profile_angle_changes    = 0_int64
    integer(int64)                :: profile_reevals          = 0_int64
    logical                       :: reeval_pending           = .false.       !< a rotation change awaits its evaluation at reeval_x
    real(dp)                      :: reeval_x(2)              = 0.d0
    ! the cost split of the searches: the all-rotation scans of objfun_vals and the optimiser's seconds
    integer(int64)                :: profile_scans(2)         = 0_int64       !< (1) all, (2) those the optimiser's callback asks for
    real(dp)                      :: profile_secs(3)          = 0.d0          !< (1) the scans, (2) the callback's, (3) the optimiser with them
    logical                       :: in_solver                = .false.       !< the optimiser is running
    ! quadratic step from the coarse grid (the multi-state probabilistic table)
    logical                       :: grid_fit                 = .false.       !< quadratic step from the coarse grid before the alternations
    real,             allocatable :: grid_corrs(:,:)                          !< objective of every grid point over all rotations (nrots, points)
    integer                       :: grid_ix_star                = 0          !< grid point of the lowest cost, x index
    integer                       :: grid_iy_star                = 0          !< grid point of the lowest cost, y index
    integer(int64)                :: profile_fit(0:FIT_NREASONS) = 0_int64    !< (0) fits kept, (1:5) fallbacks per FIT_* reason
    ! particle-frame coarse grid (the multi-state probabilistic table)
    logical                       :: grid_ptcl                   = .false.    !< the grid is the lattice of particle-frame shifts, scored from a bank
    complex(sp),      allocatable :: grid_bank(:,:,:)                         !< shifted particle banks (2nk, pftsz+1, lattice points + 1 scratch)
    integer                       :: grid_bank_ptcl      = 0                  !< particle the bank was built for (0: none)
    real(dp)                      :: grid_u_star(2)      = 0.d0               !< lattice shift of the grid minimum
    integer(int64)                :: profile_bank_builds = 0_int64            !< shifted particle memos built
    ! the last all-rotation objective of minimize and its shift: L-BFGS-B's callback scores every accepted point and
    ! minimize scores the point it ends on, the same vector when the shifts are bitwise equal
    real,             allocatable :: vals_cache(:)
    real                          :: vals_cache_xy(2) = 0.
    logical                       :: vals_cache_on    = .false.               !< only within minimize: the pftc may change between calls
    logical                       :: vals_cache_valid = .false.
    ! the shift prior (shift_prior=yes, the probability tables): a Gaussian on the displacement of the STORED shift
    ! from the start of the minimisation, folded into the objective as the factor exp(-prior_w |u - u0|^2) on the
    ! correlation exp(-L), so the search and the row hold the MAP loss L + |u - u0|^2 / (2 sigma^2 T);
    ! prior_w = 1 / (2 sigma^2 T) with sigma^2 the previous iteration's shift variance per axis and T the
    ! particle's temperature (set_shift_prior). 0: no prior. The frame: the optimizer's shift x at rotation irot
    ! is the stored (particle-frame) shift u rotated into the reference's frame, x = R(irot) u (shift_ptcl2ref),
    ! so the same x is a different stored shift at every rotation. The centre is therefore kept as the stored
    ! shift u0 (set_prior_centre: the start converted back at the rotation it was expressed at) and the penalty
    ! at rotation irot is |x - R(irot) u0|^2 = |u - u0|^2: a rotation change at a fixed x moves the stored shift
    ! and pays for it, a rotation of x that keeps the stored shift pays nothing. (Until 2026-10-28 the centre was
    ! the start x itself, which held only at the start's rotation: with a nonzero seed a rotation change moved
    ! the stored shift unpenalised.) The joint route (the refinement of the committed pose) adds the same term to
    ! its raw Euclidean loss with the centre at its continuous angle; cc has no loss scale for it
    real(dp)                      :: prior_w          = 0.d0
    real(dp)                      :: prior_u0(2)      = 0.d0                  !< the centre: the start as a stored (particle-frame) shift
    real(dp),         allocatable :: rot_cs(:,:)                              !< cos and sin of every grid rotation (2, nrots): R(irot) u0
  contains
    procedure          :: new_alternating      => grad_shsrch_new_alternating
    procedure          :: new_fixed            => grad_shsrch_new_fixed
    procedure          :: new_joint            => grad_shsrch_new_joint
    procedure          :: new_joint_view       => grad_shsrch_new_joint_view
    procedure          :: set_indices          => grad_shsrch_set_indices
    procedure          :: minimize             => grad_shsrch_minimize
    procedure          :: minimize_joint       => grad_shsrch_minimize_joint
    procedure          :: begin_view_lane
    procedure          :: finish_view_lane
    procedure          :: select_best_discrete_angle
    procedure          :: kill                 => grad_shsrch_kill
    procedure          :: does_opt_angle
    procedure          :: set_limits
    procedure          :: minimize_in_cell
    procedure          :: set_shift_prior
    procedure          :: set_prior_centre
    procedure, private :: prior_centre_rot
    procedure, private :: prior_centre_angle
    procedure, private :: prior_factor
    procedure, private :: prior_factors
    procedure, private :: prior_factor_ptcl
    procedure, private :: build_rot_table
    procedure, private :: coarse_search
    procedure, private :: coarse_search_opt_angle
    procedure          :: reset_profile        => grad_shsrch_reset_profile
    procedure          :: get_profile          => grad_shsrch_get_profile
    procedure          :: get_fit_profile      => grad_shsrch_get_fit_profile
    procedure          :: get_bank_builds      => grad_shsrch_get_bank_builds
    procedure          :: get_disk_rejects     => grad_shsrch_get_disk_rejects
    procedure          :: get_scan_profile     => grad_shsrch_get_scan_profile
    procedure, private :: run_optimizer
    procedure, private :: try_grid_fit
    procedure, private :: build_grid_bank
    procedure, private :: objfun_vals
end type pftc_shsrch_grad

interface
    !> the 'lm' callback's objective, gradient and curvature at vec (shift mode at grid rotation irot), for the
    !! testers' curvature oracles (submodule simple_pftc_shsrch_grad_tester, built only with BUILD_TESTS=ON)
    module subroutine shsrch_lm_terms( srch, vec, f, grad, curv, irot )
        class(pftc_shsrch_grad), intent(inout) :: srch
        real(dp),                intent(inout) :: vec(:)
        real(dp),                intent(out)   :: f, grad(:), curv(:,:)
        integer, optional,       intent(in)    :: irot
    end subroutine shsrch_lm_terms

    !> the discrete-angle callback's profile: calls, rotation changes and evaluations at a changed rotation's point
    module subroutine shsrch_callback_profile( srch, callbacks, angle_changes, reevals )
        class(pftc_shsrch_grad), intent(in)  :: srch
        integer(int64),          intent(out) :: callbacks, angle_changes, reevals
    end subroutine shsrch_callback_profile
end interface

contains

    subroutine grad_shsrch_new_alternating( self, build, lims, lims_init, maxits, coarse_init, grid_fit, grid_ptcl, solver )
        class(pftc_shsrch_grad),    intent(inout) :: self
        class(builder),   target,   intent(in)    :: build
        real,                       intent(in)    :: lims(:,:)
        real,             optional, intent(in)    :: lims_init(:,:)
        integer,          optional, intent(in)    :: maxits
        logical,          optional, intent(in)    :: coarse_init
        logical,          optional, intent(in)    :: grid_fit  !< quadratic step from the coarse grid, needs coarse_init
        logical,          optional, intent(in)    :: grid_ptcl !< particle-frame coarse grid, needs coarse_init
        character(len=*), optional, intent(in)    :: solver    !< testers only: 'lbfgsb' or 'lm'
        call grad_shsrch_new_mode(self, build, lims, .true., lims_init, maxits, coarse_init, grid_fit, grid_ptcl,&
            &solver)
    end subroutine grad_shsrch_new_alternating

    subroutine grad_shsrch_new_fixed( self, build, lims, lims_init, maxits, coarse_init, solver )
        class(pftc_shsrch_grad),    intent(inout) :: self
        class(builder),   target,   intent(in)    :: build
        real,                       intent(in)    :: lims(:,:)
        real,             optional, intent(in)    :: lims_init(:,:)
        integer,          optional, intent(in)    :: maxits
        logical,          optional, intent(in)    :: coarse_init
        character(len=*), optional, intent(in)    :: solver !< testers only: 'lbfgsb' or 'lm'
        call grad_shsrch_new_mode(self, build, lims, .false., lims_init, maxits, coarse_init, solver=solver)
    end subroutine grad_shsrch_new_fixed

    subroutine grad_shsrch_new_mode( self, build, lims, opt_angle, lims_init, maxits, coarse_init, grid_fit, grid_ptcl, solver )
        use simple_opt_factory, only: opt_factory
        class(pftc_shsrch_grad),    intent(inout) :: self           !< instance
        class(builder),   target,   intent(in)    :: build          !< builder object for pftc access
        real,                       intent(in)    :: lims(:,:)      !< limits for barrier constraint
        logical,                    intent(in)    :: opt_angle      !< alternate discrete in-plane and shift optimization
        real,             optional, intent(in)    :: lims_init(:,:) !< limits for simplex initialisation by randomised bounds
        integer,          optional, intent(in)    :: maxits         !< maximum iterations
        logical,          optional, intent(in)    :: coarse_init    !< coarse inital search
        logical,          optional, intent(in)    :: grid_fit       !< quadratic step from the coarse grid
        logical,          optional, intent(in)    :: grid_ptcl      !< particle-frame coarse grid
        character(len=*), optional, intent(in)    :: solver         !< 'lbfgsb' (default, SHSRCH_SOLVER) or 'lm'
        type(opt_factory) :: opt_fact
        integer           :: kfromto(2)
        call self%kill
        self%solver = SHSRCH_SOLVER
        if( present(solver) ) self%solver = solver
        self%cur_inpl_rotind = 0.
        ! set pointer to pftc instance for cost function evaluations
        self%b_ptr => build
        self%maxits = 100
        if( present(maxits) ) self%maxits = maxits
        self%opt_angle = opt_angle
        self%coarse_init = .false.
        if( present(coarse_init) ) self%coarse_init = coarse_init
        self%search_mode = SHSRCH_SHIFT
        ! make optimizer spec
        call self%ospec%specify(trim(self%solver), 2, ftol=1e-5, gtol=1e-5, factr=1.0d+7, pgtol=1.0d-5, limits=lims,&
            max_step=0.01, limits_init=lims_init, maxits=self%maxits)
        ! generate the optimizer object ('lm' needs its callback first)
        self%ospec%fdfcurvfun_8 => grad_shsrch_fdfcurvfun
        call opt_fact%new(self%ospec, self%opt_obj)
        ! get # rotations
        self%nrots = self%b_ptr%pftc%get_nrots()
        call self%build_rot_table
        ! the quadratic step reads the all-rotation grid of the alternating search
        self%grid_fit = .false.
        if( present(grid_fit) ) self%grid_fit = grid_fit .and. self%opt_angle .and. self%coarse_init
        if( self%grid_fit ) allocate(self%grid_corrs(self%nrots, coarse_num_steps*coarse_num_steps), source=0.)
        ! the bank holds one shifted particle memo per lattice point and a scratch entry for the fitted shift
        self%grid_ptcl = .false.
        if( present(grid_ptcl) ) self%grid_ptcl = grid_ptcl .and. self%opt_angle .and. self%coarse_init
        if( self%grid_ptcl )then
            kfromto = self%b_ptr%pftc%get_kfromto()
            allocate(self%grid_bank(2*(kfromto(2)-kfromto(1)+1), self%b_ptr%pftc%get_pftsz()+1, &
                &coarse_num_steps*coarse_num_steps+1))
        endif
        self%grid_bank_ptcl = 0
        allocate(self%vals_cache(self%nrots))
        ! set costfun pointers
        self%ospec%costfun_8    => grad_shsrch_costfun
        self%ospec%gcostfun_8   => grad_shsrch_gcostfun
        self%ospec%fdfcostfun_8 => grad_shsrch_fdfcostfun
        if( self%opt_angle ) self%ospec%opt_callback => grad_shsrch_update_discrete_angle_wrapper
    end subroutine grad_shsrch_new_mode

    subroutine grad_shsrch_new_joint( self, build, lims, maxits, solver )
        use simple_opt_factory, only: opt_factory
        class(pftc_shsrch_grad),    intent(inout) :: self
        class(builder),   target,   intent(in)    :: build
        real,                       intent(in)    :: lims(3,2)
        integer,                    intent(in)    :: maxits
        character(len=*), optional, intent(in)    :: solver !< testers only: 'lbfgsb' or 'lm'
        type(opt_factory) :: opt_fact
        call self%kill
        self%solver = SHSRCH_JOINT_SOLVER
        if( present(solver) ) self%solver = solver
        self%b_ptr => build
        if( .not. self%b_ptr%pftc%is_joint_grad_objfun() )then
            THROW_HARD('joint angle path requires a supported Euclidean or cc objective')
        endif
        self%joint_cc       = self%b_ptr%pftc%is_cc_objfun()
        self%nrots          = self%b_ptr%pftc%get_nrots()
        call self%build_rot_table
        self%maxits         = maxits
        self%opt_angle      = .false.
        self%search_mode     = SHSRCH_JOINT
        self%coarse_init     = .false.
        call self%ospec%specify(trim(self%solver), 3, ftol=1e-5, gtol=1e-5, factr=1.0d+7, pgtol=1.0d-5, limits=lims, &
            &max_step=0.01, maxits=self%maxits)
        self%ospec%fdfcurvfun_8 => grad_shsrch_fdfcurvfun
        call opt_fact%new(self%ospec, self%opt_obj)
        self%factr0 = self%ospec%factr
        self%ospec%costfun_8    => grad_shsrch_costfun
        self%ospec%gcostfun_8   => grad_shsrch_gcostfun
        self%ospec%fdfcostfun_8 => grad_shsrch_fdfcostfun
    end subroutine grad_shsrch_new_joint

    !> The joint mode with the drawn pose's view: (shift x, shift y, rotation index, tilt x,
    !! tilt y) on the B-spline sections of build%pcont, raw Euclidean loss with the joint mode's shift prior.
    !! The caller sets the drawn reference (pcont%set_view_ref) before minimize_joint.
    subroutine grad_shsrch_new_joint_view( self, build, lims, maxits )
        use simple_opt_factory, only: opt_factory
        class(pftc_shsrch_grad), intent(inout) :: self
        class(builder), target,  intent(in)    :: build
        real,                    intent(in)    :: lims(5,2)
        integer,                 intent(in)    :: maxits
        type(opt_factory) :: opt_fact
        call self%kill
        self%solver = 'lm'
        self%b_ptr => build
        if( .not. allocated(self%b_ptr%pcont) ) THROW_HARD('the view mode requires the polar continuous calculator')
        if( .not. self%b_ptr%pftc%is_euclid_objfun() ) THROW_HARD('the view mode requires objfun=euclid')
        self%joint_cc    = .false.
        self%nrots       = self%b_ptr%pftc%get_nrots()
        call self%build_rot_table
        self%maxits      = maxits
        self%opt_angle   = .false.
        self%search_mode = SHSRCH_JOINT_VIEW
        self%coarse_init = .false.
        call self%ospec%specify(trim(self%solver), 5, factr=1.0d+7, pgtol=1.0d-5, limits=lims, maxits=self%maxits)
        self%ospec%fdfcurvfun_8 => grad_shsrch_fdfcurvfun
        call opt_fact%new(self%ospec, self%opt_obj)
        self%factr0 = self%ospec%factr
    end subroutine grad_shsrch_new_joint_view

    pure logical function does_opt_angle( self )
        class(pftc_shsrch_grad), intent(in) :: self
        does_opt_angle = self%opt_angle
    end function does_opt_angle

    subroutine set_limits( self, lims )
        class(pftc_shsrch_grad), intent(inout) :: self      !< instance
        real,                    intent(in)    :: lims(:,:) !< new limits (ndim,2)
        call self%ospec%set_limits(lims)
    end subroutine set_limits

    !> The refinement from a coarse map's cell (the map initialises the search): the L-BFGS from the cell's shift (in the
    !! reference's axes at irot) in a box of one map step about it, within the object's limits; the shift prior, when
    !! set, stays centred at the stored shift. cxy is (correlation, the shift rotated into the particle's axes) of the
    !! better of the refinement and the cell at its best rotation; l_cont_refined says it beat the stored shift's best
    !! rotation, else the caller keeps its stored-shift row unless cxy beats it. origin_corr, when present, is that best
    !! (the objective at the stored shift's best rotation, as objfun_vals gives it) from the caller's row, in place of
    !! the scan at the origin: the dense table's map path holds it from the block kernel (score_block_posterior's
    !! dmins). The shift prior is centred at the stored shift, so its factor there is one.
    subroutine minimize_in_cell( self, irot, xy_cell, step, cxy, l_cont_refined, disk_radius, origin_corr )
        class(pftc_shsrch_grad), intent(inout) :: self
        integer,                 intent(inout) :: irot
        real,                    intent(in)    :: xy_cell(2), step
        real,                    intent(out)   :: cxy(3)
        logical,                 intent(out)   :: l_cont_refined
        real, optional,          intent(in)    :: disk_radius !< positive: bound the increment from the stored shift
        real, optional,          intent(in)    :: origin_corr !< the stored shift's best over the rotations
        real :: lims_orig(2,2), lims_box(2,2), corrs(self%nrots)
        if( self%search_mode /= SHSRCH_SHIFT ) THROW_HARD('the cell refinement needs a shift search object; minimize_in_cell')
        lims_orig     = self%ospec%limits(1:2,1:2)
        lims_box(:,1) = max(lims_orig(:,1), xy_cell - step)
        lims_box(:,2) = min(lims_orig(:,2), xy_cell + step)
        call self%ospec%set_limits(lims_box)
        cxy = self%minimize(irot=irot, sh_rot=.true., xy_in=xy_cell, prior_origin=.true.)
        call self%ospec%set_limits(lims_orig)
        if( irot > 0 )then
            if( .not. shift_inside_disk(cxy(2:3), disk_radius) )then
                irot = 0
                self%profile_disk_rejects = self%profile_disk_rejects + 1_int64
            endif
        endif
        if( irot < 1 )then
            ! A rejected refinement retains the valid cell, scored at its own best rotation.
            call self%objfun_vals(xy_cell, corrs)
            irot     = maxloc(corrs, dim=1)
            cxy(1)   = corrs(irot)
            cxy(2:3) = shift_ref2ptcl(xy_cell, self%b_ptr%pftc%get_rot(irot))
        endif
        ! the stored shift at its best rotation, the prior's centre
        if( present(origin_corr) )then
            l_cont_refined = cxy(1) > origin_corr
        else
            call self%objfun_vals([0.,0.], corrs)
            l_cont_refined = cxy(1) > maxval(corrs)
        endif
    end subroutine minimize_in_cell

    !> A disk constrains the increment in either rotated frame; absent or zero retains rectangular windows.
    pure logical function shift_inside_disk( xy, radius ) result( inside )
        real,           intent(in) :: xy(2)
        real, optional, intent(in) :: radius
        real(dp) :: bound
        inside = .true.
        if( .not. present(radius) ) return
        if( radius <= 0. ) return
        ! Allow only rounding of a single-precision rotation at the rim.
        bound  = real(radius, dp) * (1.d0 + 8.d0 * real(epsilon(1.), dp))
        inside = all(ieee_is_finite(xy))
        if( inside ) inside = sum(real(xy, dp)**2) <= bound**2
    end function shift_inside_disk

    !> A shift within rel_tol of the disk's diameter from its rim, or beyond it, is pinned by the disk as a box bound
    !! pins a coordinate; absent or zero radius pins nothing.
    pure logical function shift_pinned_at_disk( xy, rel_tol, radius ) result( pinned )
        real,           intent(in) :: xy(2)
        real(dp),       intent(in) :: rel_tol
        real, optional, intent(in) :: radius
        pinned = .false.
        if( .not. present(radius) ) return
        if( radius <= 0. ) return
        pinned = sqrt(sum(real(xy, dp)**2)) > real(radius, dp) * (1.d0 - 2.d0 * rel_tol)
    end function shift_pinned_at_disk

    !> The shift prior of the next minimisations: sigma2 the shift variance per axis (pixels^2, from the previous
    !! iteration's shift increments), temp the particle's temperature (posterior_temperature, untempered: the prior
    !! is part of the loss the tempering acts on). Shift and joint in-plane solves centre on their starting shift.
    !! View proposals share the particle's stored-shift centre.
    subroutine set_shift_prior( self, sigma2, temp )
        class(pftc_shsrch_grad), intent(inout) :: self
        real,                    intent(in)    :: sigma2, temp
        if( self%search_mode == SHSRCH_JOINT .and. self%joint_cc ) THROW_HARD('the shift prior is a Euclidean loss term; no cc joint route')
        if( .not. (sigma2 > 0. .and. temp > 0.) ) THROW_HARD('set_shift_prior needs a positive variance and temperature')
        self%prior_w = 1.d0 / (2.d0 * real(sigma2,dp) * real(temp,dp))
    end subroutine set_shift_prior

    !> cos and sin of every grid rotation, for the prior's centre at a rotation (R(irot) u0)
    subroutine build_rot_table( self )
        class(pftc_shsrch_grad), intent(inout) :: self
        real(dp) :: ang
        integer  :: irot
        if( allocated(self%rot_cs) ) deallocate(self%rot_cs)
        allocate(self%rot_cs(2,max(1,self%nrots)), source=0.d0)
        do irot = 1,self%nrots
            ang = real(self%b_ptr%pftc%get_rot(irot),dp) * DPI / 180.d0
            self%rot_cs(1,irot) = cos(ang)
            self%rot_cs(2,irot) = sin(ang)
        enddo
    end subroutine build_rot_table

    !> The prior's centre from a minimisation's start: xy_start the start in the optimizer's frame at grid rotation
    !! irot (the rotation the caller converted its seed at: minimize's irot on entry, minimize_joint's irot_in),
    !! kept as the stored shift u0 = R(irot)^T xy_start; irot outside the grid takes xy_start as the stored shift
    !! itself (a zero start is the same in every frame). minimize and minimize_joint call it; public for the tests
    subroutine set_prior_centre( self, xy_start, irot )
        class(pftc_shsrch_grad), intent(inout) :: self
        real(dp),                intent(in)    :: xy_start(2)
        integer,                 intent(in)    :: irot
        real(dp) :: c, s
        self%prior_u0 = xy_start
        if( irot < 1 .or. irot > self%nrots ) return
        c = self%rot_cs(1,irot)
        s = self%rot_cs(2,irot)
        ! R = [[c, s], [-s, c]] (rotmat2d), u0 = R^T x
        self%prior_u0(1) = c * xy_start(1) - s * xy_start(2)
        self%prior_u0(2) = s * xy_start(1) + c * xy_start(2)
    end subroutine set_prior_centre

    !> the prior's centre in the optimizer's frame at grid rotation irot: R(irot) u0
    pure function prior_centre_rot( self, irot ) result( xy0 )
        class(pftc_shsrch_grad), intent(in) :: self
        integer,                 intent(in) :: irot
        real(dp) :: xy0(2)
        xy0(1) =  self%rot_cs(1,irot) * self%prior_u0(1) + self%rot_cs(2,irot) * self%prior_u0(2)
        xy0(2) = -self%rot_cs(2,irot) * self%prior_u0(1) + self%rot_cs(1,irot) * self%prior_u0(2)
    end function prior_centre_rot

    !> the prior's centre in the optimizer's frame at in-plane angle ang (degrees, continuous: the joint route),
    !! c0 = R(ang) u0, and its derivative dc0 per unit of the rotation index (the joint optimizer's third variable,
    !! one unit = dang degrees)
    pure subroutine prior_centre_angle( self, ang, dang, c0, dc0 )
        class(pftc_shsrch_grad), intent(in)  :: self
        real(dp),                intent(in)  :: ang, dang
        real(dp),                intent(out) :: c0(2), dc0(2)
        real(dp) :: a, c, s
        a = ang * DPI / 180.d0
        c = cos(a)
        s = sin(a)
        c0(1)  =  c * self%prior_u0(1) + s * self%prior_u0(2)
        c0(2)  = -s * self%prior_u0(1) + c * self%prior_u0(2)
        ! d/da of R(a) u0, times da per rotation-index unit
        dc0(1) = (-s * self%prior_u0(1) + c * self%prior_u0(2)) * dang * DPI / 180.d0
        dc0(2) = (-c * self%prior_u0(1) - s * self%prior_u0(2)) * dang * DPI / 180.d0
    end subroutine prior_centre_angle

    !> the prior's factor on the correlation at the optimizer-frame shift xy evaluated at grid rotation irot:
    !! exp(-prior_w |xy - R(irot) u0|^2), 1 without a prior
    pure real(dp) function prior_factor( self, xy, irot )
        class(pftc_shsrch_grad), intent(in) :: self
        real(dp),                intent(in) :: xy(2)
        integer,                 intent(in) :: irot
        prior_factor = 1.d0
        if( self%prior_w > 0.d0 ) prior_factor = exp(-self%prior_w * sum((xy - self%prior_centre_rot(irot))**2))
    end function prior_factor

    !> the prior's factor at the optimizer-frame shift xy over every grid rotation
    pure subroutine prior_factors( self, xy, f )
        class(pftc_shsrch_grad), intent(in)  :: self
        real(dp),                intent(in)  :: xy(2)
        real,                    intent(out) :: f(self%nrots)
        integer :: irot
        f = 1.
        if( .not. (self%prior_w > 0.d0) ) return
        do irot = 1,self%nrots
            f(irot) = real(exp(-self%prior_w * sum((xy - self%prior_centre_rot(irot))**2)))
        enddo
    end subroutine prior_factors

    !> the prior's factor at a stored (particle-frame) shift u, the same at every rotation: exp(-prior_w |u - u0|^2)
    pure real(dp) function prior_factor_ptcl( self, u )
        class(pftc_shsrch_grad), intent(in) :: self
        real(dp),                intent(in) :: u(2)
        prior_factor_ptcl = 1.d0
        if( self%prior_w > 0.d0 ) prior_factor_ptcl = exp(-self%prior_w * sum((u - self%prior_u0)**2))
    end function prior_factor_ptcl

    ! Objective dispatch for the joint continuous route. Evaluators return a
    ! quantity to minimize: raw Euclidean loss or -cc.
    subroutine joint_grad_at_angle( self, vec, cost, grad )
        class(pftc_shsrch_grad), intent(inout) :: self
        real(dp),                intent(in)    :: vec(3)
        real(dp),                intent(out)   :: cost, grad(3)
        real(dp) :: c0(2), dc0(2), d(2), dang
        if( self%joint_cc )then
            call self%b_ptr%pftc%gen_corr_grad_at_angle(self%reference, self%particle, &
                &vec(1:2), vec(3), cost, grad)
        else
            call self%b_ptr%pftc%gen_raw_euclid_grad_at_angle(self%reference, self%particle, &
                &vec(1:2), vec(3), cost, grad)
            if( self%prior_w > 0.d0 )then
                ! the MAP loss: L + w |xy - c0(ang)|^2 with c0 the stored centre at the continuous angle
                ! ang = (vec(3) - 1) dang; its shift gradient + 2w (xy - c0), its angle gradient - 2w (xy - c0) . dc0
                dang = real(self%b_ptr%pftc%get_dang(),dp)
                call self%prior_centre_angle((vec(3) - 1.d0) * dang, dang, c0, dc0)
                d         = vec(1:2) - c0
                cost      = cost      + self%prior_w * sum(d**2)
                grad(1:2) = grad(1:2) + 2.d0 * self%prior_w * d
                grad(3)   = grad(3)   - 2.d0 * self%prior_w * sum(d * dc0)
            endif
        endif
    end subroutine joint_grad_at_angle

    !> The view mode's cost at vec = (shift x, shift y, rotation index, tilt x, tilt y): build%pcont's raw Euclidean
    !! loss with the particle's shift prior, its gradient and its Gauss-Newton matrix
    subroutine joint_view_terms( self, vec, cost, grad, curv )
        class(pftc_shsrch_grad), intent(inout) :: self
        real(dp),                intent(in)    :: vec(5)
        real(dp),                intent(out)   :: cost, grad(5)
        real(dp),                intent(out)   :: curv(5,5)
        call self%b_ptr%pcont%eval(self%particle, vec, cost, grad, curv)
        call view_prior_terms(self%prior_w, vec, cost, grad, curv)
    end subroutine joint_view_terms

    ! Map a joint cost to the matcher score: exp(-loss) in [0,1] for
    ! raw Euclidean, or -cost clamped to [-1,1] for cc (benign series
    ! overshoot must not mint an invalid score).
    real function joint_cost_to_score( self, cost )
        class(pftc_shsrch_grad), intent(in) :: self
        real(dp),                intent(in) :: cost
        if( self%joint_cc )then
            joint_cost_to_score = real(min(1.d0, max(-1.d0, -cost)))
        else
            joint_cost_to_score = real(exp(-max(0.d0, cost)))
        endif
    end function joint_cost_to_score

    function grad_shsrch_costfun( self, vec, D ) result( cost )
        class(*), intent(inout) :: self
        integer,  intent(in)    :: D
        real(dp), intent(in)    :: vec(D)
        real(dp) :: cost
        select type(self)
            class is (pftc_shsrch_grad)
                self%profile_objective_evals = self%profile_objective_evals + 1_int64
                if( self%search_mode == SHSRCH_JOINT )then
                    block
                        real(dp) :: joint_grad(3)
                        call joint_grad_at_angle(self, vec(1:3), cost, joint_grad)
                    end block
                    if( .not. self%joint_initial_cost_valid )then
                        self%joint_initial_cost = cost
                        self%joint_initial_cost_valid = .true.
                    endif
                else
                    cost = - self%b_ptr%pftc%gen_corr_for_rot_8_aln(self%reference, self%particle, vec, self%cur_inpl_idx)
                    if( self%prior_w > 0.d0 ) cost = cost * self%prior_factor(vec(1:2), self%cur_inpl_idx)
                endif
            class default
                THROW_HARD('error in grad_shsrch_costfun: unknown type; grad_shsrch_costfun')
        end select
    end function grad_shsrch_costfun

    subroutine grad_shsrch_gcostfun( self, vec, grad, D )
        class(*), intent(inout) :: self
        integer,  intent(in)    :: D
        real(dp), intent(inout) :: vec(D)
        real(dp), intent(out)   :: grad(D)
        real(dp) :: corrs, corrs_grad(2), joint_grad(3), joint_loss, g
        grad = 0.
        select type(self)
            class is (pftc_shsrch_grad)
                self%profile_gradient_evals = self%profile_gradient_evals + 1_int64
                if( self%search_mode == SHSRCH_JOINT )then
                    call joint_grad_at_angle(self, vec(1:3), joint_loss, joint_grad)
                    grad = joint_grad
                else
                    call self%b_ptr%pftc%gen_corr_grad_for_rot_8_aln(self%reference, self%particle, vec, self%cur_inpl_idx, corrs, corrs_grad)
                    grad = - corrs_grad
                    if( self%prior_w > 0.d0 )then
                        ! d/dxy of -(c g): -(dc) g + c g 2w (xy - xy0), xy0 the centre at this rotation
                        g    = self%prior_factor(vec(1:2), self%cur_inpl_idx)
                        grad = grad * g + corrs * g * 2.d0 * self%prior_w * (vec(1:2) - self%prior_centre_rot(self%cur_inpl_idx))
                    endif
                endif
            class default
                THROW_HARD('error in grad_shsrch_gcostfun: unknown type; grad_shsrch_gcostfun')
        end select
    end subroutine grad_shsrch_gcostfun

    subroutine grad_shsrch_fdfcostfun( self, vec, f, grad, D )
        class(*), intent(inout) :: self
        integer,  intent(in)    :: D
        real(dp), intent(inout) :: vec(D)
        real(dp), intent(out)   :: f, grad(D)
        real(dp) :: corrs, g
        real(dp) :: corrs_grad(2), joint_grad(3)
        f    = 0.
        grad = 0.
        select type(self)
            class is (pftc_shsrch_grad)
                self%profile_objective_evals = self%profile_objective_evals + 1_int64
                self%profile_gradient_evals  = self%profile_gradient_evals  + 1_int64
                if( self%search_mode == SHSRCH_JOINT )then
                    call joint_grad_at_angle(self, vec(1:3), f, joint_grad)
                    grad = joint_grad
                    if( .not. self%joint_initial_cost_valid )then
                        self%joint_initial_cost = f
                        self%joint_initial_cost_valid = .true.
                    endif
                else
                    call self%b_ptr%pftc%gen_corr_grad_for_rot_8_aln(self%reference, self%particle, vec, self%cur_inpl_idx, corrs, corrs_grad)
                    f    = - corrs
                    grad = - corrs_grad
                    if( self%prior_w > 0.d0 )then
                        g    = self%prior_factor(vec(1:2), self%cur_inpl_idx)
                        f    = f * g
                        grad = grad * g + corrs * g * 2.d0 * self%prior_w * (vec(1:2) - self%prior_centre_rot(self%cur_inpl_idx))
                    endif
                endif
            class default
                THROW_HARD('error in grad_shsrch_fdfcostfun: unknown type; grad_shsrch_fdfcostfun')
        end select
    end subroutine grad_shsrch_fdfcostfun

    !> the Levenberg-Marquardt callback ('lm'): the objective, gradient and Gauss-Newton matrix. Shift mode: euclid
    !! minimises L/W + w|xy - c|^2 (the log of the score with its prior: the minimiser of the L-BFGS-B cost), cc
    !! minimises -cc; joint mode the L-BFGS-B objective, with the prior's curvature 2w [I,-c']^T [I,-c'].
    subroutine grad_shsrch_fdfcurvfun( self, vec, f, grad, curv, D )
        class(*), intent(inout) :: self
        integer,  intent(in)    :: D
        real(dp), intent(inout) :: vec(D)
        real(dp), intent(out)   :: f, grad(D), curv(D,D)
        real(dp) :: dprior(2), c0(2), dc0(2), dang, jprior(2,3)
        integer  :: axis
        select type(self)
            class is (pftc_shsrch_grad)
                self%profile_objective_evals = self%profile_objective_evals + 1_int64
                self%profile_gradient_evals  = self%profile_gradient_evals  + 1_int64
                if( self%search_mode == SHSRCH_JOINT_VIEW )then
                    call joint_view_terms(self, vec(1:5), f, grad(1:5), curv(1:5,1:5))
                    if( .not. self%joint_initial_cost_valid )then
                        self%joint_initial_cost = f
                        self%joint_initial_cost_valid = .true.
                    endif
                else if( self%search_mode == SHSRCH_JOINT )then
                    call joint_grad_at_angle(self, vec(1:3), f, grad)
                    call self%b_ptr%pftc%gen_joint_curv_at_angle(self%reference, self%particle, vec(1:2), vec(3), curv)
                    if( .not. self%joint_cc .and. self%prior_w > 0.d0 )then
                        dang = real(self%b_ptr%pftc%get_dang(),dp)
                        call self%prior_centre_angle((vec(3) - 1.d0) * dang, dang, c0, dc0)
                        jprior      = 0.d0
                        jprior(1,1) = 1.d0
                        jprior(2,2) = 1.d0
                        jprior(:,3) = -dc0
                        curv = curv + 2.d0 * self%prior_w * matmul(transpose(jprior), jprior)
                    endif
                    if( .not. self%joint_initial_cost_valid )then
                        self%joint_initial_cost = f
                        self%joint_initial_cost_valid = .true.
                    endif
                else
                    if( self%reeval_pending )then
                        if( all(vec(1:2) == self%reeval_x) ) self%profile_reevals = self%profile_reevals + 1_int64
                        self%reeval_pending = .false.
                    endif
                    if( self%shift_curv_irot /= self%cur_inpl_idx )then
                        call self%b_ptr%pftc%gen_shift_curv_for_rot_8_aln(self%reference, self%particle, vec(1:2), &
                            &self%cur_inpl_idx, f, grad, self%shift_curv)
                        self%shift_curv_irot = self%cur_inpl_idx
                    else
                        call self%b_ptr%pftc%gen_shift_curv_for_rot_8_aln(self%reference, self%particle, vec(1:2), &
                            &self%cur_inpl_idx, f, grad)
                    endif
                    curv = self%shift_curv
                    if( self%prior_w > 0.d0 )then
                        if( self%b_ptr%pftc%is_cc_objfun() ) THROW_HARD('the lm shift search has no cc shift prior')
                        dprior = vec(1:2) - self%prior_centre_rot(self%cur_inpl_idx)
                        f      = f    + self%prior_w * sum(dprior**2)
                        grad   = grad + 2.d0 * self%prior_w * dprior
                        do axis = 1, 2
                            curv(axis,axis) = curv(axis,axis) + 2.d0 * self%prior_w
                        enddo
                    endif
                endif
            class default
                THROW_HARD('error in grad_shsrch_fdfcurvfun: unknown type')
        end select
    end subroutine grad_shsrch_fdfcurvfun

    !> the shift mode's 'lm' cost (the euclid loss with its prior) as the L-BFGS-B cost the search compares: -exp(-loss)
    subroutine lm_cost_to_score_cost( self, cost )
        class(pftc_shsrch_grad), intent(in)    :: self
        real,                    intent(inout) :: cost
        if( trim(self%solver) /= 'lm' ) return
        if( self%b_ptr%pftc%is_cc_objfun() ) return
        cost = -real(exp(-real(cost,dp)))
    end subroutine lm_cost_to_score_cost

    subroutine grad_shsrch_update_discrete_angle( self )
        class(pftc_shsrch_grad), intent(inout) :: self
        real    :: corr
        integer :: prev_idx
        prev_idx = self%cur_inpl_idx
        call self%select_best_discrete_angle(self%ospec%x(1:2), self%cur_inpl_idx, corr)
        self%cur_inpl_rotind = real(self%cur_inpl_idx)
        self%profile_callbacks = self%profile_callbacks + 1_int64
        ! 'lm' evaluates again only when the rotation, hence the objective, changed (L-BFGS-B ignores the flag)
        if( self%cur_inpl_idx == prev_idx )then
            self%ospec%callback_changed = .false.
        else
            self%profile_angle_changes = self%profile_angle_changes + 1_int64
            self%reeval_pending        = .true.
            self%reeval_x              = self%ospec%x_8(1:2)
        endif
    end subroutine grad_shsrch_update_discrete_angle

    !> Apply discrete all-angle selection once at a caller-supplied
    !! native-frame shift without searching alternative shifts.
    subroutine select_best_discrete_angle( self, xy, irot, corr )
        class(pftc_shsrch_grad), intent(inout) :: self
        real,                    intent(in)    :: xy(2)
        integer,                 intent(out)   :: irot
        real,                    intent(out)   :: corr
        real :: objective(self%nrots)

        call self%objfun_vals(xy, objective)
        irot = maxloc(objective, dim=1)
        corr = objective(irot)
    end subroutine select_best_discrete_angle

    !> the objective over all rotations at shift xy; within minimize the last vector is reused at a bitwise equal shift
    subroutine objfun_vals( self, xy, vals )
        class(pftc_shsrch_grad), intent(inout) :: self
        real,                    intent(in)    :: xy(2)
        real,                    intent(out)   :: vals(self%nrots)
        real     :: f(self%nrots)
        real(dp) :: t0
        if( self%vals_cache_valid )then
            if( all(transfer(xy, 0, 2) == transfer(self%vals_cache_xy, 0, 2)) )then
                vals = self%vals_cache
                return
            endif
        endif
        t0 = omp_get_wtime()
        self%profile_objective_evals = self%profile_objective_evals + int(self%nrots,int64)
        call self%b_ptr%pftc%gen_objfun_vals(self%reference, self%particle, xy, vals)
        if( self%prior_w > 0.d0 )then
            ! the prior's factor per rotation: the same xy is a different stored shift at every rotation
            call self%prior_factors(real(xy,dp), f)
            vals = vals * f
        endif
        if( self%vals_cache_on )then
            self%vals_cache       = vals
            self%vals_cache_xy    = xy
            self%vals_cache_valid = .true.
        endif
        t0 = omp_get_wtime() - t0
        self%profile_scans(1) = self%profile_scans(1) + 1_int64
        self%profile_secs(1)  = self%profile_secs(1)  + t0
        if( self%in_solver )then
            self%profile_scans(2) = self%profile_scans(2) + 1_int64
            self%profile_secs(2)  = self%profile_secs(2)  + t0
        endif
    end subroutine objfun_vals

    !> the optimiser's solve from ospec%x, timed with the scans its callback asks for
    subroutine run_optimizer( self, lowest_cost )
        class(pftc_shsrch_grad), intent(inout) :: self
        real,                    intent(out)   :: lowest_cost
        real(dp) :: t0
        t0 = omp_get_wtime()
        self%in_solver = .true.
        call self%opt_obj%minimize(self%ospec, self, lowest_cost)
        self%in_solver = .false.
        self%profile_secs(3) = self%profile_secs(3) + (omp_get_wtime() - t0)
    end subroutine run_optimizer

    real function grad_shsrch_get_angle( self ) result(angle)
        class(pftc_shsrch_grad), intent(in) :: self
        angle = (self%cur_inpl_rotind - 1.) * self%b_ptr%pftc%get_dang()
    end function grad_shsrch_get_angle

    subroutine grad_shsrch_update_discrete_angle_wrapper( self )
        class(*), intent(inout) :: self
        select type(self)
            class is (pftc_shsrch_grad)
                call grad_shsrch_update_discrete_angle(self)
            class DEFAULT
                THROW_HARD('unknown type in discrete angle update; simple_pftc_shsrch_grad')
        end select
    end subroutine grad_shsrch_update_discrete_angle_wrapper

    !> set indicies for shift search
    subroutine grad_shsrch_set_indices( self, ref, ptcl )
        class(pftc_shsrch_grad), intent(inout) :: self
        integer,                 intent(in)    :: ref, ptcl
        self%reference = ref
        self%particle  = ptcl
    end subroutine grad_shsrch_set_indices

    !> minimisation routine
    function grad_shsrch_minimize( self, irot, sh_rot, xy_in, prior_origin ) result( cxy )
        class(pftc_shsrch_grad), intent(inout) :: self
        integer,                 intent(inout) :: irot
        logical, optional,       intent(in)    :: sh_rot
        real,    optional,       intent(in)    :: xy_in(2)
        logical, optional,       intent(in)    :: prior_origin !< the prior centred at the stored shift, not the start
        real     :: corrs(self%nrots), rotmat(2,2), cxy(3), lowest_shift(2), lowest_cost
        real(dp) :: init_xy(2), lowest_cost_overall, coarse_cost
        integer  :: loc, i, lowest_rot, init_rot
        logical  :: found_better, l_sh_rot, coarse_init_orig, l_fitted, l_prior_origin
        if( self%search_mode /= SHSRCH_SHIFT )then
            THROW_HARD('shift minimization requested from a joint search object')
        endif
        l_sh_rot = .true.
        if( present(sh_rot)  ) l_sh_rot = sh_rot
        if( present(xy_in)   )then
            coarse_init_orig = self%coarse_init
            self%coarse_init = .false.
            self%ospec%x     = xy_in
        else
            self%ospec%x     = [0.,0.]
        endif
        self%ospec%x_8 = dble(self%ospec%x)
        ! the prior is centred at the start, the seed or zero, kept as the stored shift: xy_in is expressed at
        ! irot on entry (the rotation the caller converted its seed at); a zero start is zero in every frame.
        ! prior_origin keeps it at the stored shift whatever the start (the map's cell)
        l_prior_origin = .false.
        if( present(prior_origin) ) l_prior_origin = prior_origin
        if( l_prior_origin )then
            call self%set_prior_centre([0.d0, 0.d0], irot)
        else
            call self%set_prior_centre(self%ospec%x_8, irot)
        endif
        found_better   = .false.
        self%profile_minimize_calls = self%profile_minimize_calls + 1_int64
        ! the objective's double-precision reference, copied once per minimisation
        call self%b_ptr%pftc%load_ref_aln_8(self%reference, self%particle)
        self%shift_curv_irot = 0
        if( self%opt_angle )then
            self%vals_cache_on    = .true.
            self%vals_cache_valid = .false.
            call self%objfun_vals(self%ospec%x, corrs)
            self%cur_inpl_idx = maxloc(corrs, dim=1)
            self%cur_inpl_rotind = real(self%cur_inpl_idx)
            lowest_cost_overall = -corrs(self%cur_inpl_idx)
            l_fitted = .false.
            if( self%coarse_init )then
                call self%coarse_search_opt_angle(init_xy, init_rot)
                if( init_rot /= 0 )then
                    self%ospec%x_8      = init_xy
                    self%ospec%x        = real(init_xy)
                    self%cur_inpl_idx   = init_rot
                    self%cur_inpl_rotind = real(init_rot)
                    ! no fit: the alternations below run from the grid minimum as before
                    if( self%grid_fit ) call self%try_grid_fit(corrs, l_fitted)
                endif
            end if
            ! shift search / in-plane rot update
            if( .not. l_fitted )then
                do i = 1,self%max_evals
                    self%profile_alternations = self%profile_alternations + 1_int64
                    call self%run_optimizer(lowest_cost)
                    call lm_cost_to_score_cost(self, lowest_cost)
                    loc = self%cur_inpl_idx
                    call self%objfun_vals(self%ospec%x, corrs)
                    self%cur_inpl_idx = maxloc(corrs, dim=1)
                    self%cur_inpl_rotind = real(self%cur_inpl_idx)
                    if( self%cur_inpl_idx == loc ) exit
                end do
            endif
            ! update best
            lowest_cost = -corrs(self%cur_inpl_idx)
            if( lowest_cost < lowest_cost_overall )then
                found_better        = .true.
                lowest_cost_overall = lowest_cost
                lowest_rot          = self%cur_inpl_idx
                lowest_shift        = self%ospec%x
            endif
            if( found_better )then
                irot    =   lowest_rot ! in-plane index
                cxy(1) = - real(lowest_cost_overall) ! correlation
                cxy(2:) =   real(lowest_shift) ! shift
                if( l_sh_rot )then
                    ! rotate the shift vector to the frame of reference
                    call rotmat2d(self%b_ptr%pftc%get_rot(irot), rotmat)
                    cxy(2:) = matmul(cxy(2:), rotmat)
                endif
            else
                irot = 0 ! to communicate that a better solution was not found
            endif
        else
            self%cur_inpl_idx   = irot
            self%cur_inpl_rotind = real(irot)
            self%profile_objective_evals = self%profile_objective_evals + 1_int64
            lowest_cost_overall = -self%b_ptr%pftc%gen_corr_for_rot_8_aln(self%reference, self%particle, self%ospec%x_8, self%cur_inpl_idx)
            if( self%coarse_init )then
                call self%coarse_search(coarse_cost, init_xy)
                if( coarse_cost < lowest_cost_overall )then
                    lowest_cost_overall = coarse_cost
                    self%ospec%x_8      = init_xy
                    self%ospec%x        = real(init_xy)
                endif
            end if
            ! shift search
            call self%run_optimizer(lowest_cost)
            call lm_cost_to_score_cost(self, lowest_cost)
            if( lowest_cost < lowest_cost_overall )then
                found_better        = .true.
                lowest_cost_overall = lowest_cost
                lowest_shift        = self%ospec%x
            endif
            if( found_better )then
                cxy(1)  = - real(lowest_cost_overall) ! correlation
                cxy(2:) =   lowest_shift ! shift
                if( l_sh_rot )then
                    ! rotate the shift vector to the frame of reference
                    call rotmat2d(self%b_ptr%pftc%get_rot(irot), rotmat)
                    cxy(2:) = matmul(cxy(2:), rotmat)
                endif
            else
                irot = 0 ! to communicate that a better solution was not found
            endif
        end if
        self%vals_cache_on    = .false.
        self%vals_cache_valid = .false.
        if( present(xy_in) ) self%coarse_init = coarse_init_orig
    end function grad_shsrch_minimize

    !> Refine the caller's pose over (sx,sy,rotind_frac) within +/-2 cells of irot_in (euclid, cc);
    !! irot_in is authoritative, there is no all-angle rescan. An invalid or non-material solve returns the
    !! seed cell re-scored at xy_in (irot never 0, always committable); evaluation_valid/improved say which.
    function grad_shsrch_minimize_joint( self, irot, xy_in, sh_rot, rotind_frac, irot_in, &
        &evaluation_valid, improved, initial_cost_out, xsol, rotind_seed, disk_radius ) result(cxy)
        class(pftc_shsrch_grad), intent(inout) :: self
        integer,                 intent(out)   :: irot
        real,                    intent(in)    :: xy_in(2)
        logical,                 intent(in)    :: sh_rot
        real(dp),                intent(out)   :: rotind_frac
        integer,                 intent(in)    :: irot_in
        logical,  optional,      intent(out)   :: evaluation_valid, improved
        real(dp), optional,      intent(out)   :: initial_cost_out
        real(dp), optional,      intent(out)   :: xsol(:)     !< the result's point: the solution when improved, else the seed (shift in the reference frame, rotation index[, tilts])
        real,     optional,      intent(in)    :: rotind_seed !< geometric proposal's exact stored in-plane coordinate
        real,     optional,      intent(in)    :: disk_radius !< positive: a solution pinned at this disk about the stored shift is not an improvement
        real :: cxy(3), lowest_cost
        call joint_setup(self, xy_in, irot_in, rotind_seed)
        ! the seed, replaced by the solution when the solve improves
        if( present(xsol) ) xsol = self%ospec%x_8(1:size(xsol))
        call self%run_optimizer(lowest_cost)
        cxy = joint_outcome(self, lowest_cost, irot, xy_in, sh_rot, rotind_frac, irot_in, evaluation_valid, improved, &
            &initial_cost_out, xsol, rotind_seed, disk_radius)
    end function grad_shsrch_minimize_joint

    !> minimize_joint's start in the view mode as a lane a driver evaluates with those of other solves: the object's
    !! indices, limits and shift prior as set for this solve, the drawn reference's state and rotation
    subroutine begin_view_lane( self, lane, xy_in, irot_in, rotind_seed, disk_radius, state, rref )
        class(pftc_shsrch_grad), intent(inout) :: self
        type(pftc_view_lane),    intent(inout) :: lane
        real,                    intent(in)    :: xy_in(2), rotind_seed, disk_radius
        integer,                 intent(in)    :: irot_in, state
        real(dp),                intent(in)    :: rref(3,3)
        if( self%search_mode /= SHSRCH_JOINT_VIEW ) THROW_HARD('a view lane begins on a view search object')
        call joint_setup(self, xy_in, irot_in, rotind_seed)
        call lane%begin(self%particle, self%reference, state, rref, self%ospec%x, self%ospec%limits, self%prior_w, &
            &self%ospec%maxits, self%ospec%factr, self%ospec%pgtol, irot_in, xy_in, rotind_seed, disk_radius)
    end subroutine begin_view_lane

    !> minimize_joint's result of a lane that ran to its end, judged as the blocking solve's
    function finish_view_lane( self, lane, irot, sh_rot, rotind_frac, evaluation_valid, improved, xsol ) result( cxy )
        class(pftc_shsrch_grad), intent(inout) :: self
        type(pftc_view_lane),    intent(in)    :: lane
        integer,                 intent(out)   :: irot
        logical,                 intent(in)    :: sh_rot
        real(dp),                intent(out)   :: rotind_frac
        logical,                 intent(out)   :: evaluation_valid, improved
        real(dp),                intent(out)   :: xsol(5)
        real     :: cxy(3), xy_in(2), seed_coord, disk_radius, lims(5,2)
        real(dp) :: x(5), f
        integer  :: irot_in, nevals
        if( self%search_mode /= SHSRCH_JOINT_VIEW ) THROW_HARD('a view lane ends on a view search object')
        if( lane%is_live() ) THROW_HARD('a view lane is judged after its last evaluation')
        call lane%get_seed(self%particle, self%reference, irot_in, xy_in, seed_coord, disk_radius, lims)
        call lane%get_solution(x, f, nevals, self%joint_initial_cost, self%joint_initial_cost_valid)
        call self%set_limits(lims)
        self%cur_inpl_idx    = irot_in
        self%cur_inpl_rotind = seed_coord
        ! the start, replaced by the solution when the solve improves
        xsol           = real([xy_in, seed_coord, 0., 0.], dp)
        self%ospec%x_8 = x
        self%ospec%x   = real(x)
        self%profile_objective_evals = self%profile_objective_evals + int(nevals, int64)
        self%profile_gradient_evals  = self%profile_gradient_evals  + int(nevals, int64)
        cxy = joint_outcome(self, real(f), irot, xy_in, sh_rot, rotind_frac, irot_in, evaluation_valid, improved, &
            &xsol=xsol, rotind_seed=seed_coord, disk_radius=disk_radius)
    end function finish_view_lane

    !> the start's rotation index and angle: the caller's cell, or the exact stored coordinate when it gives one
    subroutine joint_seed( self, irot_in, seed_coord, seed_angle, rotind_seed )
        class(pftc_shsrch_grad), intent(in)  :: self
        integer,                 intent(in)  :: irot_in
        real,                    intent(out) :: seed_coord, seed_angle
        real, optional,          intent(in)  :: rotind_seed
        seed_coord = real(irot_in)
        seed_angle = self%b_ptr%pftc%get_rot(irot_in)
        if( present(rotind_seed) )then
            seed_coord = rotind_seed
            seed_angle = (seed_coord - 1.) * self%b_ptr%pftc%get_dang()
        endif
    end subroutine joint_seed

    !> A joint solve's start: the rotation's window about the caller's cell, the point, the prior's centre, the stops
    subroutine joint_setup( self, xy_in, irot_in, rotind_seed )
        class(pftc_shsrch_grad), intent(inout) :: self
        real,                    intent(in)    :: xy_in(2)
        integer,                 intent(in)    :: irot_in
        real, optional,          intent(in)    :: rotind_seed
        real     :: joint_lims(5,2), seed_coord, seed_angle
        real(dp) :: beta_temp, rel_tol
        integer  :: ndim
        if( self%search_mode /= SHSRCH_JOINT .and. self%search_mode /= SHSRCH_JOINT_VIEW )then
            THROW_HARD('joint minimization requested from a non-joint search object')
        endif
        ndim = self%ospec%ndim
        if( .not. self%b_ptr%pftc%is_joint_grad_objfun() )then
            THROW_HARD('joint minimization requires a supported Euclidean or cc objective')
        endif
        if( irot_in < 1 .or. irot_in > self%nrots )then
            THROW_HARD('minimize_joint requires the selected in-plane cell as irot_in seed')
        endif
        ! seed at the caller's authoritative assignment, never rescan
        call joint_seed(self, irot_in, seed_coord, seed_angle, rotind_seed)
        self%cur_inpl_idx    = irot_in
        self%cur_inpl_rotind = seed_coord
        joint_lims(1:ndim,:) = self%ospec%limits
        ! A collapsed angular domain explicitly requests translation-only refinement.
        ! Otherwise keep the selected cell's usual local angular neighbourhood.
        if( joint_lims(3,1) == joint_lims(3,2) )then
            joint_lims(3,:) = seed_coord
        else
            joint_lims(3,:) = [seed_coord-2., seed_coord+2.]
        endif
        call self%set_limits(joint_lims(1:ndim,:))
        if( self%search_mode == SHSRCH_JOINT_VIEW )then
            ! the drawn pose: its cell, its shift and the reference's own view
            self%ospec%x = [xy_in, seed_coord, 0., 0.]
        else
            self%ospec%x = [xy_in, seed_coord]
        endif
        self%ospec%x_8 = dble(self%ospec%x)
        if( self%search_mode == SHSRCH_JOINT )then
            call self%set_prior_centre(self%ospec%x_8(1:2), irot_in)
            if( present(rotind_seed) ) self%prior_u0 = real(shift_ref2ptcl(xy_in, seed_angle), dp)
        endif
        self%joint_initial_cost = 0.d0
        self%joint_initial_cost_valid = .false.
        ! 'lm': the curvature's shift-independent terms of this reference, once per solve
        if( trim(self%solver) == 'lm' .and. self%search_mode == SHSRCH_JOINT ) &
            &call self%b_ptr%pftc%load_ref_joint_curv_8(self%reference, self%particle)
        ! 'lm', euclid, the joint and the view mode: both relative stops (factr machine epsilons of |f|, the loss about 1)
        ! at the draw's resolution, SHSRCH_JOINT_LOGP_TOL over prob_beta x T, at most a tenth of a material gain; GN's
        ! slow tail gains below it
        self%ospec%factr = self%factr0
        if( trim(self%solver) == 'lm' .and. .not. self%joint_cc )then
            rel_tol   = 0.1d0 * JOINT_IMPROVE_REL_TOL
            beta_temp = real(self%b_ptr%pftc%ptcl_posterior_temp(self%particle), dp)
            if( beta_temp > 0.d0 ) rel_tol = min(rel_tol, SHSRCH_JOINT_LOGP_TOL / beta_temp)
            self%ospec%factr = max(self%factr0, rel_tol / epsilon(1.d0))
        endif
    end subroutine joint_setup

    !> A joint solve's result from the optimiser's point (ospec%x) and lowest cost: the solution when it is valid,
    !! materially better than the start and off every bound, else the start's cell re-scored at xy_in
    function joint_outcome( self, lowest_cost, irot, xy_in, sh_rot, rotind_frac, irot_in, evaluation_valid, improved, &
        &initial_cost_out, xsol, rotind_seed, disk_radius ) result( cxy )
        class(pftc_shsrch_grad), intent(inout) :: self
        real,                    intent(in)    :: lowest_cost
        integer,                 intent(out)   :: irot
        real,                    intent(in)    :: xy_in(2)
        logical,                 intent(in)    :: sh_rot
        real(dp),                intent(out)   :: rotind_frac
        integer,                 intent(in)    :: irot_in
        logical,  optional,      intent(out)   :: evaluation_valid, improved
        real(dp), optional,      intent(out)   :: initial_cost_out
        real(dp), optional,      intent(inout) :: xsol(:)
        real,     optional,      intent(in)    :: rotind_seed
        real,     optional,      intent(in)    :: disk_radius
        real     :: cxy(3), rotmat(2,2), seed_corr, seed_coord, seed_angle
        real(dp) :: initial_cost, final_cost, improve_tol, coordinate_tol(5), brange
        integer  :: idim, ndim
        logical  :: valid_result, improved_result, valid_coordinates
        ndim = self%ospec%ndim
        ! the start's cell is what an invalid or non-material solve returns, scored by the start's cost at xy_in
        irot      = irot_in
        seed_corr = 0.0
        call joint_seed(self, irot_in, seed_coord, seed_angle, rotind_seed)
        initial_cost = self%joint_initial_cost
        final_cost = real(lowest_cost,dp)
        if( present(initial_cost_out) ) initial_cost_out = initial_cost
        if( self%joint_initial_cost_valid .and. ieee_is_finite(initial_cost) )then
            ! the incoming cell re-scored at xy_in, same mapping as the improved path
            seed_corr = joint_cost_to_score(self, initial_cost)
        endif
        if( self%joint_cc )then
            ! Correlation costs can approach or cross zero, where a
            ! purely relative guard is toothless; floor the material scale at
            ! a 1% score change.
            improve_tol = max(64.d0 * epsilon(1.d0), &
                &JOINT_IMPROVE_REL_TOL * max(abs(initial_cost), 1.d-2))
        else
            improve_tol = max(64.d0 * epsilon(1.d0) * max(1.d0, abs(initial_cost), abs(final_cost)), &
                &JOINT_IMPROVE_REL_TOL * abs(initial_cost))
        endif
        coordinate_tol(1:ndim) = 64.d0 * real(epsilon(1.0),dp) * &
            &max(1.d0, max(abs(real(self%ospec%limits(:,1),dp)), &
            &abs(real(self%ospec%limits(:,2),dp))))
        valid_coordinates = all(ieee_is_finite(self%ospec%x))
        if( valid_coordinates )then
            valid_coordinates = all(real(self%ospec%x,dp) >= &
                &real(self%ospec%limits(:,1),dp)-coordinate_tol(1:ndim)) .and. &
                &all(real(self%ospec%x,dp) <= &
                &real(self%ospec%limits(:,2),dp)+coordinate_tol(1:ndim))
        endif
        valid_result = self%joint_initial_cost_valid .and. ieee_is_finite(initial_cost) .and. &
            &ieee_is_finite(final_cost) .and. valid_coordinates
        if( valid_result )then
            if( self%joint_cc )then
                ! a correlation materially beyond +/-1 is an unphysical
                ! interpolation artifact; the pose found by descending into it
                ! cannot be trusted
                if( abs(final_cost) > 1.d0 + JOINT_NEG_COST_TOL ) valid_result = .false.
            else
                ! a materially negative loss invalidates the solve:
                ! exponentiating it would mint a score > 1 that corrupts
                ! probability-table distances and downstream weighting, and
                ! the pose itself is a descent into series artifact, not signal
                if( final_cost < -JOINT_NEG_COST_TOL ) valid_result = .false.
            endif
        endif
        improved_result = valid_result .and. final_cost < initial_cost - improve_tol
        if( present(rotind_seed) )then
            ! A failed geometric solve may still contribute its independently evaluated seed.
            if( .not. valid_result .and. self%joint_initial_cost_valid .and. ieee_is_finite(initial_cost) )then
                if( initial_cost >= -JOINT_NEG_COST_TOL ) valid_result = .true.
            endif
        endif
        ! demote bound-pinned solutions to the discrete floor: collapsed
        ! dimensions (doshift=no) have zero range and are skipped
        if( improved_result )then
            do idim = 1, ndim
                brange = real(self%ospec%limits(idim,2), dp) - real(self%ospec%limits(idim,1), dp)
                if( brange <= 0.d0 ) cycle
                if( real(self%ospec%x(idim),dp) - real(self%ospec%limits(idim,1),dp) < JOINT_BOUND_TOL * brange .or. &
                    &real(self%ospec%limits(idim,2),dp) - real(self%ospec%x(idim),dp) < JOINT_BOUND_TOL * brange )then
                    improved_result = .false.
                    exit
                endif
            end do
        endif
        ! the disk is a bound like the box's: a solution at or beyond its rim is demoted to the seed
        if( improved_result )then
            if( shift_pinned_at_disk(self%ospec%x(1:2), JOINT_BOUND_TOL, disk_radius) )then
                improved_result = .false.
                self%profile_disk_rejects = self%profile_disk_rejects + 1_int64
            endif
        endif
        if( .not. valid_result )then
            ! return the incoming seed cell (irot = irot_in) and its score
            if( present(evaluation_valid) ) evaluation_valid = .false.
            if( present(improved) ) improved = .false.
            rotind_frac = real(seed_coord,dp)
            cxy(1)  = seed_corr
            cxy(2:) = xy_in
            if( sh_rot )then
                call rotmat2d(seed_angle, rotmat)
                cxy(2:) = matmul(cxy(2:), rotmat)
            endif
            return
        endif
        if( present(evaluation_valid) ) evaluation_valid = valid_result
        if( present(improved) ) improved = improved_result
        if( .not. improved_result )then
            rotind_frac = real(seed_coord,dp)
            cxy(1)  = seed_corr
            cxy(2:) = xy_in
            if( sh_rot )then
                call rotmat2d(seed_angle, rotmat)
                cxy(2:) = matmul(cxy(2:), rotmat)
            endif
            return
        endif
        self%cur_inpl_rotind = self%ospec%x(3)
        self%cur_inpl_idx = modulo(nint(self%cur_inpl_rotind)-1,self%nrots)+1
        irot = self%cur_inpl_idx
        ! clamp benign sub-tolerance series artifacts so the score keeps the
        ! matcher normalization contract ([0,1] Euclidean, [-1,1] cc)
        cxy(1) = joint_cost_to_score(self, final_cost)
        cxy(2:) = self%ospec%x(1:2)
        rotind_frac = self%cur_inpl_rotind
        if( present(xsol) ) xsol = self%ospec%x_8(1:size(xsol))
        if( sh_rot )then
            call rotmat2d(grad_shsrch_get_angle(self), rotmat)
            cxy(2:) = matmul(cxy(2:), rotmat)
        endif
    end function joint_outcome

    subroutine coarse_search(self, lowest_cost, init_xy)
        class(pftc_shsrch_grad), intent(inout) :: self
        real(dp),                intent(out)   :: lowest_cost, init_xy(2)
        real(dp) :: x, y, cost, stepx, stepy
        integer  :: ix, iy
        lowest_cost = huge(lowest_cost)
        init_xy     = 0.d0
        if (coarse_num_steps .le. 1) return
        stepx = real(self%ospec%limits(1,2)-self%ospec%limits(1,1),dp)/real(coarse_num_steps,dp)
        stepy = real(self%ospec%limits(2,2)-self%ospec%limits(2,1),dp)/real(coarse_num_steps,dp)
        do ix = 1,coarse_num_steps
            x = self%ospec%limits(1,1)+stepx/2. + real(ix-1,dp)*stepx
            do iy = 1,coarse_num_steps
                y    = self%ospec%limits(2,1)+stepy/2. + real(iy-1,dp)*stepy
                self%profile_objective_evals = self%profile_objective_evals + 1_int64
                self%profile_grid_points     = self%profile_grid_points + 1_int64
                cost = -self%b_ptr%pftc%gen_corr_for_rot_8_aln(self%reference, self%particle, [x,y], self%cur_inpl_idx)
                if( self%prior_w > 0.d0 ) cost = cost * self%prior_factor([x,y], self%cur_inpl_idx)
                if (cost < lowest_cost) then
                    lowest_cost = cost
                    init_xy     = [x,y]
                end if
            enddo
        enddo
    end subroutine coarse_search

    subroutine coarse_search_opt_angle(self, init_xy, irot)
        class(pftc_shsrch_grad), intent(inout) :: self
        real(dp),                intent(out)   :: init_xy(2)
        integer,                 intent(out)   :: irot
        real(dp) :: x, y, stepx,stepy
        real     :: corrs(self%nrots), f(self%nrots), lowest_cost, cost
        integer  :: loc, ix,iy
        init_xy = 0.d0
        irot    = 0
        self%grid_ix_star = 0
        self%grid_iy_star = 0
        if (coarse_num_steps .le. 1) return
        if( self%grid_ptcl .and. self%grid_bank_ptcl /= self%particle ) call self%build_grid_bank
        lowest_cost = huge(lowest_cost)
        stepx = real(self%ospec%limits(1,2)-self%ospec%limits(1,1),dp)/real(coarse_num_steps,dp)
        stepy = real(self%ospec%limits(2,2)-self%ospec%limits(2,1),dp)/real(coarse_num_steps,dp)
        do ix = 1,coarse_num_steps
            x = self%ospec%limits(1,1)+stepx/2. + real(ix-1,dp)*stepx
            do iy = 1,coarse_num_steps
                y = self%ospec%limits(2,1)+stepy/2. + real(iy-1,dp)*stepy
                self%profile_objective_evals = self%profile_objective_evals + int(self%nrots,int64)
                self%profile_grid_points     = self%profile_grid_points + 1_int64
                if( self%grid_ptcl )then
                    call self%b_ptr%pftc%gen_objfun_vals_bank(self%reference, self%particle, &
                        &self%grid_bank(:,:,(ix-1)*coarse_num_steps+iy), corrs)
                    ! the lattice point is a stored (particle-frame) shift: one factor for every rotation
                    if( self%prior_w > 0.d0 ) corrs = corrs * real(self%prior_factor_ptcl([x,y]))
                else
                    call self%b_ptr%pftc%gen_objfun_vals(self%reference, self%particle, real([x,y]), corrs)
                    ! the lattice point is an optimizer-frame shift: the factor per rotation
                    if( self%prior_w > 0.d0 )then
                        call self%prior_factors([x,y], f)
                        corrs = corrs * f
                    endif
                endif
                if( self%grid_fit ) self%grid_corrs(:,(ix-1)*coarse_num_steps+iy) = corrs
                loc  = maxloc(corrs,dim=1)
                cost = - corrs(loc)
                if (cost < lowest_cost) then
                    lowest_cost = cost
                    irot        = loc
                    init_xy(1)  = x
                    init_xy(2)  = y
                    self%grid_ix_star = ix
                    self%grid_iy_star = iy
                end if
            end do
        end do
        if( self%grid_ptcl .and. irot /= 0 )then
            ! the lattice point is a particle-frame shift: the search starts from it in the reference frame at irot
            self%grid_u_star = init_xy
            init_xy = real(shift_ptcl2ref(real(init_xy), self%b_ptr%pftc%get_rot(irot)), dp)
            init_xy(1) = max(real(self%ospec%limits(1,1),dp), min(real(self%ospec%limits(1,2),dp), init_xy(1)))
            init_xy(2) = max(real(self%ospec%limits(2,1),dp), min(real(self%ospec%limits(2,2),dp), init_xy(2)))
        endif
    end subroutine coarse_search_opt_angle

    !> one shifted particle memo per lattice point of the coarse grid (the shift is the particle-frame shift)
    subroutine build_grid_bank( self )
        class(pftc_shsrch_grad), intent(inout) :: self
        real(dp) :: stepx, stepy
        real     :: u(2)
        integer  :: ix, iy
        stepx = real(self%ospec%limits(1,2)-self%ospec%limits(1,1),dp)/real(coarse_num_steps,dp)
        stepy = real(self%ospec%limits(2,2)-self%ospec%limits(2,1),dp)/real(coarse_num_steps,dp)
        do ix = 1,coarse_num_steps
            u(1) = real(self%ospec%limits(1,1)+stepx/2. + real(ix-1,dp)*stepx)
            do iy = 1,coarse_num_steps
                u(2) = real(self%ospec%limits(2,1)+stepy/2. + real(iy-1,dp)*stepy)
                call self%b_ptr%pftc%memoize_shifted_ptcl(self%particle, u, self%grid_bank(:,:,(ix-1)*coarse_num_steps+iy))
            end do
        end do
        self%profile_bank_builds = self%profile_bank_builds + int(coarse_num_steps*coarse_num_steps, int64)
        self%grid_bank_ptcl      = self%particle
    end subroutine build_grid_bank

    !> a grid point has the full 3x3 stencil of the quadratic step unless it lies on the edge of the lattice
    pure logical function grid_stencil_exists( ix, iy )
        integer, intent(in) :: ix, iy
        grid_stencil_exists = ix >= 2 .and. ix <= coarse_num_steps-1 .and. iy >= 2 .and. iy <= coarse_num_steps-1
    end function grid_stencil_exists

    !> Stationary point (da,db), in grid spacings, of the least-squares quadratic over a 3x3 stencil v(a,b).
    !! reason: 0 = step, FIT_CURVATURE = H not positive definite or ill conditioned, FIT_STEP = leaves the centre cell.
    pure subroutine fit_quadratic_step( v, da, db, reason )
        real(dp), intent(in)  :: v(-1:1,-1:1)
        real(dp), intent(out) :: da, db
        integer,  intent(out) :: reason
        real(dp) :: S, Sa, Sb, Sab, Sa2, Sb2, g1, g2, h11, h22, h12, det, tr, disc, lmax, lmin
        integer  :: ia, ib
        da = 0.d0
        db = 0.d0
        S = 0.d0; Sa = 0.d0; Sb = 0.d0; Sab = 0.d0; Sa2 = 0.d0; Sb2 = 0.d0
        do ia = -1,1
            do ib = -1,1
                S   = S   + v(ia,ib)
                Sa  = Sa  + real(ia,dp) * v(ia,ib)
                Sb  = Sb  + real(ib,dp) * v(ia,ib)
                Sab = Sab + real(ia*ib,dp) * v(ia,ib)
                Sa2 = Sa2 + real(ia*ia,dp) * v(ia,ib)
                Sb2 = Sb2 + real(ib*ib,dp) * v(ia,ib)
            enddo
        enddo
        g1  = Sa / 6.d0
        g2  = Sb / 6.d0
        h11 = Sa2 - 2.d0 * S / 3.d0
        h22 = Sb2 - 2.d0 * S / 3.d0
        h12 = Sab / 4.d0
        det  = h11 * h22 - h12 * h12
        tr   = h11 + h22
        disc = sqrt(max(0.d0, tr * tr - 4.d0 * det))
        lmax = 0.5d0 * (tr + disc)
        lmin = 0.5d0 * (tr - disc)
        if( .not. (h11 > 0.d0 .and. det > 0.d0 .and. lmax > 0.d0 .and. lmin / lmax >= FIT_MIN_CURV_RATIO) )then
            reason = FIT_CURVATURE
            return
        endif
        da = -( h22 * g1 - h12 * g2) / det
        db = -(-h12 * g1 + h11 * g2) / det
        if( .not. (abs(da) <= 0.5d0 .and. abs(db) <= 0.5d0) )then
            reason = FIT_STEP
            return
        endif
        reason = 0
    end subroutine fit_quadratic_step

    !> Quadratic step from the coarse grid minimum: the 3x3 stencil of the grid loss at its rotation, -log(objective)
    !! for Euclid (the objective is exp(-loss)), -objective otherwise. A failed guard counts its reason and leaves the
    !! state untouched (the reasons, profile_fit: the minimum on the grid's edge, a Hessian not positive definite or
    !! ill conditioned, a step leaving the centre cell, a fitted shift outside the limits, an exact value at the
    !! fitted shift that does not beat the grid minimum).
    subroutine try_grid_fit( self, corrs, fitted )
        class(pftc_shsrch_grad), intent(inout) :: self
        real,                    intent(out)   :: corrs(self%nrots) !< objective over all rotations at the fitted shift
        logical,                 intent(out)   :: fitted
        real(dp) :: v(-1:1,-1:1), da, db, stepx, stepy, fx, fy
        real     :: fit_xy(2), best_grid_corr, f(self%nrots)
        integer  :: ix, iy, ia, ib, irot_star, irot_fit, reason
        logical  :: l_euclid
        fitted = .false.
        ix = self%grid_ix_star
        iy = self%grid_iy_star
        irot_star = self%cur_inpl_idx
        if( .not. grid_stencil_exists(ix, iy) )then
            self%profile_fit(FIT_EDGE) = self%profile_fit(FIT_EDGE) + 1_int64
            return
        endif
        l_euclid = self%b_ptr%pftc%is_euclid_objfun()
        do ia = -1,1
            do ib = -1,1
                v(ia,ib) = real(self%grid_corrs(irot_star,(ix+ia-1)*coarse_num_steps+iy+ib), dp)
                if( l_euclid )then
                    v(ia,ib) = -log(max(v(ia,ib), 1.d-30))
                else
                    v(ia,ib) = -v(ia,ib)
                endif
            enddo
        enddo
        call fit_quadratic_step(v, da, db, reason)
        if( reason /= 0 )then
            self%profile_fit(reason) = self%profile_fit(reason) + 1_int64
            return
        endif
        stepx = real(self%ospec%limits(1,2) - self%ospec%limits(1,1), dp) / real(coarse_num_steps, dp)
        stepy = real(self%ospec%limits(2,2) - self%ospec%limits(2,1), dp) / real(coarse_num_steps, dp)
        best_grid_corr = self%grid_corrs(irot_star,(ix-1)*coarse_num_steps+iy)
        if( self%grid_ptcl )then
            ! the stencil lives in the particle frame: the fitted lattice shift is converted to the reference
            ! frame at the rotation it is kept at, which must keep it inside the box
            fx = self%grid_u_star(1) + da * stepx
            fy = self%grid_u_star(2) + db * stepy
            fit_xy = real([fx,fy])
            if( .not. in_limits(self, real(shift_ptcl2ref(fit_xy, self%b_ptr%pftc%get_rot(irot_star)),dp)) )then
                self%profile_fit(FIT_LIMITS) = self%profile_fit(FIT_LIMITS) + 1_int64
                return
            endif
            ! kept only if the exact value at the fitted shift beats the grid minimum
            call self%b_ptr%pftc%memoize_shifted_ptcl(self%particle, fit_xy, self%grid_bank(:,:,size(self%grid_bank,3)))
            self%profile_bank_builds     = self%profile_bank_builds + 1_int64
            self%profile_objective_evals = self%profile_objective_evals + int(self%nrots,int64)
            call self%b_ptr%pftc%gen_objfun_vals_bank(self%reference, self%particle, &
                &self%grid_bank(:,:,size(self%grid_bank,3)), corrs)
            ! the prior's factor at the stored (particle-frame) shift, the frame the lattice's factors were taken in
            if( self%prior_w > 0.d0 ) corrs = corrs * real(self%prior_factor_ptcl(real(fit_xy,dp)))
            irot_fit = maxloc(corrs, dim=1)
            if( .not. (corrs(irot_fit) > best_grid_corr) )then
                self%profile_fit(FIT_VALUE) = self%profile_fit(FIT_VALUE) + 1_int64
                return
            endif
            fit_xy = shift_ptcl2ref(fit_xy, self%b_ptr%pftc%get_rot(irot_fit))
            if( .not. in_limits(self, real(fit_xy,dp)) )then
                self%profile_fit(FIT_LIMITS) = self%profile_fit(FIT_LIMITS) + 1_int64
                return
            endif
        else
            fx = real(self%ospec%x_8(1), dp) + da * stepx
            fy = real(self%ospec%x_8(2), dp) + db * stepy
            if( .not. in_limits(self, [fx,fy]) )then
                self%profile_fit(FIT_LIMITS) = self%profile_fit(FIT_LIMITS) + 1_int64
                return
            endif
            ! kept only if the exact value at the fitted shift beats the grid minimum
            fit_xy = real([fx,fy])
            self%profile_objective_evals = self%profile_objective_evals + int(self%nrots,int64)
            call self%b_ptr%pftc%gen_objfun_vals(self%reference, self%particle, fit_xy, corrs)
            ! the prior's factor per rotation at the optimizer-frame fitted shift
            if( self%prior_w > 0.d0 )then
                call self%prior_factors(real(fit_xy,dp), f)
                corrs = corrs * f
            endif
            irot_fit = maxloc(corrs, dim=1)
            if( .not. (corrs(irot_fit) > best_grid_corr) )then
                self%profile_fit(FIT_VALUE) = self%profile_fit(FIT_VALUE) + 1_int64
                return
            endif
        endif
        self%ospec%x         = fit_xy
        self%ospec%x_8       = dble(fit_xy)
        self%cur_inpl_idx    = irot_fit
        self%cur_inpl_rotind = real(irot_fit)
        self%profile_fit(0)  = self%profile_fit(0) + 1_int64
        fitted = .true.
    end subroutine try_grid_fit

    !> shifted particle memos built by the particle-frame grid
    pure integer(int64) function grad_shsrch_get_bank_builds( self )
        class(pftc_shsrch_grad), intent(in) :: self
        grad_shsrch_get_bank_builds = self%profile_bank_builds
    end function grad_shsrch_get_bank_builds

    pure integer(int64) function grad_shsrch_get_disk_rejects( self )
        class(pftc_shsrch_grad), intent(in) :: self
        grad_shsrch_get_disk_rejects = self%profile_disk_rejects
    end function grad_shsrch_get_disk_rejects

    !> a reference-frame shift lies inside the search box
    logical function in_limits( self, xy )
        class(pftc_shsrch_grad), intent(in) :: self
        real(dp),                intent(in) :: xy(2)
        in_limits = xy(1) >= real(self%ospec%limits(1,1),dp) .and. xy(1) <= real(self%ospec%limits(1,2),dp) .and. &
                   &xy(2) >= real(self%ospec%limits(2,1),dp) .and. xy(2) <= real(self%ospec%limits(2,2),dp)
    end function in_limits

    !> fits kept (0) and fallbacks per FIT_* reason (1:5)
    subroutine grad_shsrch_get_fit_profile( self, counts )
        class(pftc_shsrch_grad), intent(in)  :: self
        integer(int64),          intent(out) :: counts(0:FIT_NREASONS)
        counts = self%profile_fit
    end subroutine grad_shsrch_get_fit_profile

    subroutine grad_shsrch_reset_profile( self )
        class(pftc_shsrch_grad), intent(inout) :: self
        self%profile_objective_evals = 0_int64
        self%profile_gradient_evals  = 0_int64
        self%profile_alternations    = 0_int64
        self%profile_grid_points     = 0_int64
        self%profile_minimize_calls  = 0_int64
        self%profile_disk_rejects    = 0_int64
        self%profile_fit             = 0_int64
        self%profile_bank_builds     = 0_int64
        self%profile_callbacks       = 0_int64
        self%profile_angle_changes   = 0_int64
        self%profile_reevals         = 0_int64
        self%reeval_pending          = .false.
        self%profile_scans           = 0_int64
        self%profile_secs            = 0.d0
        self%in_solver               = .false.
    end subroutine grad_shsrch_reset_profile

    !> the scans of objfun_vals (all, those inside the optimiser) and seconds (the scans, those inside the optimiser,
    !! the optimiser with them); the coarse grid's rows are grid points, not scans
    subroutine grad_shsrch_get_scan_profile( self, scans, secs )
        class(pftc_shsrch_grad), intent(in)  :: self
        integer(int64),          intent(out) :: scans(2)
        real(dp),                intent(out) :: secs(3)
        scans = self%profile_scans
        secs  = self%profile_secs
    end subroutine grad_shsrch_get_scan_profile

    subroutine grad_shsrch_get_profile( self, objective_evals, gradient_evals, alternations, grid_points, minimize_calls )
        class(pftc_shsrch_grad), intent(in)  :: self
        integer(int64),          intent(out) :: objective_evals, gradient_evals, alternations, grid_points, minimize_calls
        objective_evals = self%profile_objective_evals
        gradient_evals  = self%profile_gradient_evals
        alternations    = self%profile_alternations
        grid_points     = self%profile_grid_points
        minimize_calls  = self%profile_minimize_calls
    end subroutine grad_shsrch_get_profile

    subroutine grad_shsrch_kill( self )
        class(pftc_shsrch_grad), intent(inout) :: self
        if( associated(self%opt_obj) )then
            call self%opt_obj%kill
            deallocate(self%opt_obj)
        end if
        call self%ospec%kill
        nullify(self%b_ptr)
        if( allocated(self%grid_corrs) ) deallocate(self%grid_corrs)
        if( allocated(self%grid_bank)  ) deallocate(self%grid_bank)
        if( allocated(self%vals_cache) ) deallocate(self%vals_cache)
        self%vals_cache_on    = .false.
        self%vals_cache_valid = .false.
        self%grid_fit       = .false.
        self%grid_ptcl      = .false.
        self%grid_bank_ptcl = 0
        self%search_mode = SHSRCH_SHIFT
        self%joint_initial_cost = 0.d0
        self%joint_initial_cost_valid = .false.
        self%joint_cc = .false.
        self%shift_curv_irot = 0
        self%factr0   = 0.d0
        self%prior_w  = 0.d0
        self%prior_u0 = 0.d0
        if( allocated(self%rot_cs) ) deallocate(self%rot_cs)
        call self%reset_profile
    end subroutine grad_shsrch_kill

end module simple_pftc_shsrch_grad
