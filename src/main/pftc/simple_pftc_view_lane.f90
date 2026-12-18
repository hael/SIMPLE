!@descr: one continuous view solve between evaluations: its point in its box, its Levenberg-Marquardt state and the shift prior of its cost
! A driver evaluates the points of many lanes at once and supplies each lane the raw terms at its point; the lane
! adds its shift prior and advances. The first terms supplied are the start's. The search object that began a
! lane judges its outcome, so a lane also carries what that object needs for it.
module simple_pftc_view_lane
use simple_defs,      only: dp, sp
use simple_lm_solver, only: lm_box_problem, lm_options, lm_state, LM_DONE
implicit none

public :: pftc_view_lane, view_prior_terms
private

integer, parameter :: NDIM = 5

type :: pftc_view_lane
    private
    type(lm_box_problem) :: box                      ! the current and the trial point within the limits
    type(lm_state)       :: lm
    type(lm_options)     :: options
    real(dp)             :: rref(3,3)      = 0._dp   ! the drawn reference's rotation
    real(dp)             :: prior_w        = 0._dp   ! the shift prior's weight (0: none)
    real(dp)             :: initial_cost   = 0._dp   ! the cost at the start, prior included
    real(sp)             :: limits(NDIM,2) = 0._sp
    real(sp)             :: xy_in(2)       = 0._sp   ! the start's shift
    real(sp)             :: seed_coord     = 0._sp   ! the start's rotation index
    real(sp)             :: disk_radius    = 0._sp
    integer              :: particle       = 0
    integer              :: reference      = 0
    integer              :: state          = 0
    integer              :: irot_in        = 0
    integer              :: request        = LM_DONE
    logical              :: begun          = .false.
    logical              :: seeded         = .false. ! the start's terms were supplied
  contains
    procedure :: begin
    procedure :: is_live
    procedure :: has_solve
    procedure :: get_entry
    procedure :: get_start
    procedure :: take_solution
    procedure :: supply
    procedure :: get_seed
    procedure :: get_solution
end type pftc_view_lane

contains

    ! A solve of particle against reference (its state, its rotation rref) from x0 within limits, with the stops
    ! of the blocking solve: at most maxits iterations, both relative stops at factr machine epsilons, pgtol on
    ! the free gradient
    subroutine begin( self, particle, reference, state, rref, x0, limits, prior_w, maxits, factr, pgtol, irot_in, xy_in, &
        &seed_coord, disk_radius )
        class(pftc_view_lane), intent(inout) :: self
        integer,               intent(in)    :: particle, reference, state, maxits, irot_in
        real(dp),              intent(in)    :: rref(3,3), prior_w, factr, pgtol
        real(sp),              intent(in)    :: x0(NDIM), limits(NDIM,2), xy_in(2), seed_coord, disk_radius
        self%particle    = particle
        self%reference   = reference
        self%state       = state
        self%rref        = rref
        self%prior_w     = prior_w
        self%limits      = limits
        self%irot_in     = irot_in
        self%xy_in       = xy_in
        self%seed_coord  = seed_coord
        self%disk_radius = disk_radius
        self%box%bounded = .true.
        self%box%lower   = real(limits(:,1), dp)
        self%box%upper   = real(limits(:,2), dp)
        self%box%x       = min(max(real(x0, dp), self%box%lower), self%box%upper)
        self%box%trial   = self%box%x
        self%options%maxits         = maxits
        self%options%predicted_tol  = factr * epsilon(1._dp)
        self%options%accepted_tol   = factr * epsilon(1._dp)
        self%options%stationary_tol = pgtol
        if( .not. allocated(self%options%scale) ) allocate(self%options%scale(NDIM), self%options%active(NDIM))
        self%options%scale  = 1._dp
        self%options%active = .true.
        self%initial_cost = 0._dp
        self%request      = LM_DONE
        self%seeded       = .false.
        self%begun        = .true.
    end subroutine begin

    ! whether the lane waits for the terms at its point
    logical function is_live( self )
        class(pftc_view_lane), intent(in) :: self
        is_live = .false.
        if( self%begun ) is_live = .not. self%seeded .or. self%request /= LM_DONE
    end function is_live

    ! whether a solve was begun in the lane
    logical function has_solve( self )
        class(pftc_view_lane), intent(in) :: self
        has_solve = self%begun
    end function has_solve

    ! what a driver evaluates: the particle, the reference's state and rotation, the point
    subroutine get_entry( self, particle, state, rref, x )
        class(pftc_view_lane), intent(in)  :: self
        integer,               intent(out) :: particle, state
        real(dp),              intent(out) :: rref(3,3), x(NDIM)
        particle = self%particle
        state    = self%state
        rref     = self%rref
        x        = self%box%trial
    end subroutine get_entry

    ! what a device that runs the whole solve takes: the start in its box, the prior's weight and the stops
    subroutine get_start( self, x0, lower, upper, prior_w, maxits, predicted_tol, accepted_tol, stationary_tol )
        class(pftc_view_lane), intent(in)  :: self
        real(dp),              intent(out) :: x0(NDIM), lower(NDIM), upper(NDIM), prior_w, predicted_tol, accepted_tol, stationary_tol
        integer,               intent(out) :: maxits
        x0             = self%box%x
        lower          = self%box%lower
        upper          = self%box%upper
        prior_w        = self%prior_w
        maxits         = self%options%maxits
        predicted_tol  = self%options%predicted_tol
        accepted_tol   = self%options%accepted_tol
        stationary_tol = self%options%stationary_tol
    end subroutine get_start

    ! the end of a solve a device ran: its point, its cost there, its evaluations and the start's cost (seeded: the
    ! start was evaluated)
    subroutine take_solution( self, x, f, nevals, initial_cost, seeded )
        class(pftc_view_lane), intent(inout) :: self
        real(dp),              intent(in)    :: x(NDIM), f, initial_cost
        integer,               intent(in)    :: nevals
        logical,               intent(in)    :: seeded
        self%box%x             = x
        self%box%trial         = x
        self%lm%outcome%f      = f
        self%lm%outcome%nevals = nevals
        self%initial_cost      = initial_cost
        self%seeded            = seeded
        self%request           = LM_DONE
    end subroutine take_solution

    ! The raw cost, gradient and matrix at the lane's point: the prior is added, and the solve begins (the first
    ! terms) or takes its trial's terms and moves to its next point or its end
    subroutine supply( self, f, g, curv )
        class(pftc_view_lane), intent(inout) :: self
        real(dp),              intent(in)    :: f, g(NDIM), curv(NDIM,NDIM)
        real(dp) :: ft, gt(NDIM), ct(NDIM,NDIM)
        ft = f
        gt = g
        ct = curv
        call view_prior_terms(self%prior_w, self%box%trial, ft, gt, ct)
        if( .not. self%seeded )then
            self%initial_cost = ft
            call self%lm%begin(self%options, ft, gt, ct)
            self%lm%outcome%nevals = 1
            self%seeded = .true.
        else
            call self%lm%supply(self%box, ft, gt, ct)
        endif
        self%request = self%lm%advance(self%box)
    end subroutine supply

    ! what the lane began from
    subroutine get_seed( self, particle, reference, irot_in, xy_in, seed_coord, disk_radius, limits )
        class(pftc_view_lane), intent(in)  :: self
        integer,               intent(out) :: particle, reference, irot_in
        real(sp),              intent(out) :: xy_in(2), seed_coord, disk_radius, limits(NDIM,2)
        particle    = self%particle
        reference   = self%reference
        irot_in     = self%irot_in
        xy_in       = self%xy_in
        seed_coord  = self%seed_coord
        disk_radius = self%disk_radius
        limits      = self%limits
    end subroutine get_seed

    ! the solve's point and cost, its evaluations, and the start's cost when the start was evaluated
    subroutine get_solution( self, x, f, nevals, initial_cost, initial_valid )
        class(pftc_view_lane), intent(in)  :: self
        real(dp),              intent(out) :: x(NDIM), f, initial_cost
        integer,               intent(out) :: nevals
        logical,               intent(out) :: initial_valid
        x             = self%box%x
        f             = self%lm%outcome%f
        nevals        = self%lm%outcome%nevals
        initial_cost  = self%initial_cost
        initial_valid = self%seeded
    end subroutine get_solution

    ! The particle's shift prior on the view cost at vec = (shift x, shift y, ...): every state proposes increments
    ! from the same stored shift, whose squared length does not depend on the in-plane frame
    pure subroutine view_prior_terms( prior_w, vec, cost, grad, curv )
        real(dp), intent(in)    :: prior_w, vec(NDIM)
        real(dp), intent(inout) :: cost, grad(NDIM), curv(NDIM,NDIM)
        if( .not. prior_w > 0._dp ) return
        cost      = cost      + prior_w * sum(vec(1:2)**2)
        grad(1:2) = grad(1:2) + 2._dp * prior_w * vec(1:2)
        curv(1,1) = curv(1,1) + 2._dp * prior_w
        curv(2,2) = curv(2,2) + 2._dp * prior_w
    end subroutine view_prior_terms

end module simple_pftc_view_lane
