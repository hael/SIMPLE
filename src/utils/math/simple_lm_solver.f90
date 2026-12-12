!@descr: the library's Levenberg-Marquardt engine: damped Gauss-Newton steps on a client-supplied problem
! lm_solve owns the algorithm only (scaling and masking, the damped system, damping, acceptance, stops);
! the lm_problem client owns its point, its terms, its step limits, its trial point and its constraints.
module simple_lm_solver
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use simple_defs,                   only: dp
use simple_error,                  only: simple_exception
use simple_linalg,                 only: spd_solve_rel
implicit none
private
#include "simple_local_flags.inc"

public :: lm_problem, lm_box_problem, lm_options, lm_outcome, lm_solve, lm_scale_system, lm_state
public :: LM_DONE, LM_TRIAL, LM_REFRESH
public :: LM_ACCEPTED, LM_NO_IMPROVEMENT, LM_NO_RELIABLE_UPDATE, LM_BOUND_REJECTED, LM_INVALID_NUMERICS
public :: LM_ITERATION_LIMIT

! outcomes
integer, parameter :: LM_ACCEPTED           = 1 !< an objective-reducing point was accepted
integer, parameter :: LM_NO_IMPROVEMENT     = 2 !< finite, no reduction; start kept
integer, parameter :: LM_NO_RELIABLE_UPDATE = 3 !< the client's observability test vetoed the solve
integer, parameter :: LM_BOUND_REJECTED     = 4 !< every proposal was capped or infeasible; start kept
integer, parameter :: LM_INVALID_NUMERICS   = 5 !< non-finite seed, current point or proposal, with no accepted step
integer, parameter :: LM_ITERATION_LIMIT    = 6 !< maxits reached without a decision

! step control
real(dp), parameter :: LM_NUMERIC_FLOOR              = epsilon(1._dp)**2
real(dp), parameter :: LM_INITIAL_DAMPING            = 1.e-3_dp
real(dp), parameter :: LM_INITIAL_REJECTION_MULT     = 4._dp
real(dp), parameter :: LM_MAX_DAMPING                = 1._dp/epsilon(1._dp)
real(dp), parameter :: LM_ACCEPTED_RELATIVE_TOL      = 1.e-6_dp !< the default stops (lm_options)
real(dp), parameter :: LM_PREDICTED_RELATIVE_TOL     = 1.e-6_dp
real(dp), parameter :: LM_STATIONARY_TOL             = 1.e-8_dp
real(dp), parameter :: LM_MIN_ACCEPTANCE_RATIO       = 0.25_dp
real(dp), parameter :: LM_DAMPING_DECREASE_RATIO     = 0.75_dp
integer,  parameter :: LM_MAX_CONSECUTIVE_REJECTIONS = 8

!> The client of lm_solve. It holds the current point and a trial point (the start, until the first
!! propose); eval evaluates the trial point, propose forms it from the current one, accept adopts it
type, abstract :: lm_problem
  contains
    procedure(lm_eval_i),       deferred :: eval
    procedure(lm_limit_step_i), deferred :: limit_step
    procedure(lm_propose_i),    deferred :: propose
    procedure(lm_accept_i),     deferred :: accept
    procedure                            :: penalty         => lm_no_penalty
    procedure                            :: observable      => lm_always_observable
    procedure                            :: free            => lm_all_free
    procedure                            :: negligible_step => lm_no_negligible_step
end type lm_problem

!> A problem whose point lives in a box: the current point x, the trial point and, when bounded, the bounds. A
!! coordinate on a bound whose gradient points outward is not free and a step is clipped to the box. It has no
!! evaluator: its driver supplies the terms (lm_state), or an extension evaluates
type, extends(lm_problem) :: lm_box_problem
    real(dp), allocatable :: x(:), trial(:), lower(:), upper(:)
    logical               :: bounded = .false.
  contains
    procedure :: eval       => box_eval
    procedure :: limit_step => box_limit_step
    procedure :: propose    => box_propose
    procedure :: accept     => box_accept
    procedure :: free       => box_free
end type lm_box_problem

!> maxits, the stops, and per coordinate the scale of the damped system and whether the solve may move it
type :: lm_options
    integer               :: maxits         = 40
    real(dp)              :: predicted_tol  = LM_PREDICTED_RELATIVE_TOL !< relative to |f|: a smaller prediction ends it unevaluated
    real(dp)              :: accepted_tol   = LM_ACCEPTED_RELATIVE_TOL  !< relative to |f|: a smaller accepted reduction ends it
    real(dp)              :: stationary_tol = LM_STATIONARY_TOL         !< on the masked, scaled gradient
    real(dp), allocatable :: scale(:)
    logical,  allocatable :: active(:)
end type lm_options

!> The status (LM_*), the counters and the objective at the returned current point (prior excluded). The status
!! describes the returned point; converged says whether a stopping test ended the solve: the gradient below
!! stationary_tol, the predicted reduction below predicted_tol, or an accepted step or reduction negligible. maxits,
!! the rejection limit, the observability veto and a non-finite stop are not convergence, whatever the status
type :: lm_outcome
    integer  :: status      = LM_ITERATION_LIMIT
    logical  :: converged   = .false.
    integer  :: niter       = 0 !< iterations begun
    integer  :: nevals      = 0 !< evaluations by eval (seed terms not counted)
    integer  :: nattempted  = 0 !< trial points proposed, infeasible ones included
    integer  :: ntrials     = 0 !< trial points evaluated
    integer  :: naccepted   = 0
    integer  :: nbound_hits = 0 !< steps capped by limit_step or rejected by propose
    real(dp) :: f           = 0._dp
end type lm_outcome

! The next action for a caller driving several independent solves.
integer, parameter :: LM_DONE = 0, LM_TRIAL = 1, LM_REFRESH = 2
integer, parameter :: LM_RUNNING = 3

!> One solve between evaluations. The caller owns the problem and supplies terms at
!! the point it holds. advance and supply do not invoke the evaluator.
type :: lm_state
    private
    type(lm_outcome), public      :: outcome
    type(lm_options)              :: options
    real(dp),         allocatable :: g(:), curv(:,:), step(:)
    real(dp),         allocatable :: total_g(:), total_curv(:,:), penalty_g(:), penalty_curv(:,:)
    real(dp),         allocatable :: scaled_g(:), scaled_curv(:,:), solve_matrix(:,:), scaled_step(:)
    logical,          allocatable :: lfree(:), mask(:)
    real(dp)                      :: f, total_f, predicted, relative_reduction, mu, rejection_multiplier
    integer                       :: phase = LM_DONE, consecutive_rejections
    logical                       :: bounded_trial
  contains
    procedure :: begin   => begin_lm
    procedure :: advance => advance_lm
    procedure :: supply  => supply_lm
    procedure, private :: finish
    procedure, private :: reject
end type lm_state

abstract interface
    !> f, gradient and positive semi-definite curvature at the trial point
    subroutine lm_eval_i( self, f, g, curv )
        import :: dp, lm_problem
        class(lm_problem), intent(inout) :: self
        real(dp),          intent(out)   :: f, g(:), curv(:,:)
    end subroutine lm_eval_i

    !> may shorten the step (physical coordinates); bounded reports whether it did
    subroutine lm_limit_step_i( self, step, bounded )
        import :: dp, lm_problem
        class(lm_problem), intent(inout) :: self
        real(dp),          intent(inout) :: step(:)
        logical,           intent(out)   :: bounded
    end subroutine lm_limit_step_i

    !> forms the trial point from the current one and the step; false when it is infeasible
    logical function lm_propose_i( self, step ) result( feasible )
        import :: dp, lm_problem
        class(lm_problem), intent(inout) :: self
        real(dp),          intent(in)    :: step(:)
    end function lm_propose_i

    !> makes the trial point current; ratio is its actual over predicted reduction; true when the
    !! objective at the new current point changed (the engine then evaluates it again)
    logical function lm_accept_i( self, ratio ) result( changed )
        import :: dp, lm_problem
        class(lm_problem), intent(inout) :: self
        real(dp),          intent(in)    :: ratio
    end function lm_accept_i
end interface

contains

    ! DEFAULT HOOKS

    !> no penalty: false, with zero terms
    logical function lm_no_penalty( self, at_trial, penalty, g, curv ) result( has_penalty )
        class(lm_problem), intent(inout) :: self
        logical,           intent(in)    :: at_trial
        real(dp),          intent(out)   :: penalty, g(:), curv(:,:)
        penalty     = 0._dp
        g           = 0._dp
        curv        = 0._dp
        has_penalty = .false.
    end function lm_no_penalty

    !> every scaled, masked data system is solved
    logical function lm_always_observable( self, scaled_g, scaled_curv ) result( observable )
        class(lm_problem), intent(inout) :: self
        real(dp),          intent(in)    :: scaled_g(:), scaled_curv(:,:)
        observable = .true.
    end function lm_always_observable

    !> every coordinate may move
    subroutine lm_all_free( self, g, free )
        class(lm_problem), intent(inout) :: self
        real(dp),          intent(in)    :: g(:)
        logical,           intent(out)   :: free(:)
        free = .true.
    end subroutine lm_all_free

    !> no accepted step is too small to continue from
    logical function lm_no_negligible_step( self, step ) result( negligible )
        class(lm_problem), intent(inout) :: self
        real(dp),          intent(in)    :: step(:)
        negligible = .false.
    end function lm_no_negligible_step

    ! ENGINE

    ! THE BOX

    subroutine box_eval( self, f, g, curv )
        class(lm_box_problem), intent(inout) :: self
        real(dp),              intent(out)   :: f, g(:), curv(:,:)
        f = 0._dp; g = 0._dp; curv = 0._dp
        THROW_HARD('lm_box_problem has no evaluator: its driver supplies the terms')
    end subroutine box_eval

    !> a coordinate on a bound whose gradient points outward is frozen this iteration
    subroutine box_free( self, g, free )
        class(lm_box_problem), intent(inout) :: self
        real(dp),              intent(in)    :: g(:)
        logical,               intent(out)   :: free(:)
        free = .true.
        if( .not. self%bounded ) return
        free = .not. ((self%x <= self%lower .and. g > 0._dp) .or. (self%x >= self%upper .and. g < 0._dp))
    end subroutine box_free

    !> clip the step to the box
    subroutine box_limit_step( self, step, bounded )
        class(lm_box_problem), intent(inout) :: self
        real(dp),              intent(inout) :: step(:)
        logical,               intent(out)   :: bounded
        integer :: i
        bounded = .false.
        if( .not. self%bounded ) return
        do i = 1, size(step)
            if( self%x(i) + step(i) < self%lower(i) )then
                step(i) = self%lower(i) - self%x(i)
                bounded = .true.
            else if( self%x(i) + step(i) > self%upper(i) )then
                step(i) = self%upper(i) - self%x(i)
                bounded = .true.
            endif
        end do
    end subroutine box_limit_step

    !> the trial point, kept in the box against rounding
    function box_propose( self, step ) result( feasible )
        class(lm_box_problem), intent(inout) :: self
        real(dp),              intent(in)    :: step(:)
        logical :: feasible
        self%trial = self%x + step
        if( self%bounded ) self%trial = min(max(self%trial, self%lower), self%upper)
        feasible = .true.
    end function box_propose

    !> adopt the trial point; the objective there is the one evaluated
    function box_accept( self, ratio ) result( changed )
        class(lm_box_problem), intent(inout) :: self
        real(dp),              intent(in)    :: ratio
        logical :: changed
        self%x  = self%trial
        changed = .false.
    end function box_accept

    !> Minimise the problem's f (plus its penalty) from its start by scaled, damped Gauss-Newton steps on
    !! the coordinates options%active and free. The seed terms (all or none) are f, g and curv at the start,
    !! which then is not evaluated. THROW_HARD for inconsistent sizes, maxits < 1 or a partial seed.
    subroutine lm_solve( problem, options, outcome, seed_f, seed_g, seed_curv )
        class(lm_problem),  intent(inout) :: problem
        type(lm_options),   intent(in)    :: options
        type(lm_outcome),   intent(out)   :: outcome
        real(dp), optional, intent(in)    :: seed_f, seed_g(:), seed_curv(:,:)
        type(lm_state) :: state
        real(dp), allocatable :: g(:), curv(:,:)
        real(dp) :: f
        integer  :: n, request
        if( (present(seed_f) .neqv. present(seed_g)) .or. (present(seed_f) .neqv. present(seed_curv)) ) &
            &THROW_HARD('lm_solve requires all seed terms or none')
        call validate_options(options)
        n = size(options%scale)
        allocate(g(n), curv(n,n))
        if( present(seed_f) )then
            call state%begin(options, seed_f, seed_g, seed_curv)
        else
            call problem%eval(f, g, curv)
            call state%begin(options, f, g, curv)
            state%outcome%nevals = 1
        endif
        do
            request = state%advance(problem)
            if( request == LM_DONE ) exit
            call problem%eval(f, g, curv)
            call state%supply(problem, f, g, curv)
        end do
        outcome = state%outcome
    end subroutine lm_solve

    subroutine validate_options( options )
        type(lm_options), intent(in) :: options
        integer :: n
        if( .not. allocated(options%scale) .or. .not. allocated(options%active) ) &
            &THROW_HARD('lm_solve requires scales and active coordinates')
        n = size(options%scale)
        if( n < 1 ) THROW_HARD('lm_solve needs at least one coordinate')
        if( size(options%active) /= n ) THROW_HARD('lm_solve scale and active differ in size')
        if( options%maxits < 1 ) THROW_HARD('lm_solve requires at least one iteration')
        if( .not. (options%predicted_tol >= 0._dp .and. options%accepted_tol >= 0._dp .and. options%stationary_tol >= 0._dp) ) &
            &THROW_HARD('lm_solve tolerances must be >= 0')
    end subroutine validate_options

    !> Start or reuse one solve from the supplied seed. Subsequent evaluation counts exclude the seed.
    subroutine begin_lm( self, options, f, g, curv )
        class(lm_state),  intent(out) :: self
        type(lm_options), intent(in)  :: options
        real(dp),         intent(in)  :: f, g(:), curv(:,:)
        integer :: n
        call validate_options(options)
        n = size(options%scale)
        if( size(g) /= n .or. any(shape(curv) /= [n,n]) ) THROW_HARD('lm_solve seed terms differ in size')
        self%outcome%f = f
        if( .not. ieee_is_finite(f) .or. any(.not. ieee_is_finite(g)) .or. any(.not. ieee_is_finite(curv)) )then
            self%outcome%status = LM_INVALID_NUMERICS
            return
        endif
        self%options               = options
        self%g                     = g
        self%curv                  = curv
        self%f                     = f
        self%mu                    = LM_INITIAL_DAMPING
        self%rejection_multiplier  = LM_INITIAL_REJECTION_MULT
        self%consecutive_rejections = 0
        self%bounded_trial         = .false.
        self%phase                 = LM_RUNNING
        allocate(self%step(n), self%total_g(n), self%total_curv(n,n), self%penalty_g(n), self%penalty_curv(n,n), &
            &self%scaled_g(n), self%scaled_curv(n,n), self%solve_matrix(n,n), self%scaled_step(n), self%lfree(n), self%mask(n))
    end subroutine begin_lm

    !> Advance to a new trial, return the outstanding request again, or finish.
    integer function advance_lm( self, problem ) result( request )
        class(lm_state),   intent(inout) :: self
        class(lm_problem), intent(inout) :: problem
        real(dp) :: penalty, curv_scale
        integer  :: n, axis
        logical  :: reliable, bounded_step
        request = self%phase
        if( self%phase /= LM_RUNNING ) return
        n = size(self%g)
        associate(total_g => self%total_g, total_curv => self%total_curv, penalty_g => self%penalty_g, &
            &penalty_curv => self%penalty_curv, scaled_g => self%scaled_g, scaled_curv => self%scaled_curv, &
            &solve_matrix => self%solve_matrix, scaled_step => self%scaled_step, lfree => self%lfree, mask => self%mask)
            do while( self%outcome%niter < self%options%maxits )
                self%outcome%niter = self%outcome%niter + 1
                call problem%free(self%g, lfree)
                mask = self%options%active .and. lfree
                ! the client's observability test sees the data system before any penalty curvature
                call lm_scale_system(self%g, self%curv, self%options%scale, mask, scaled_g, scaled_curv)
                if( .not. problem%observable(scaled_g, scaled_curv) )then
                    self%outcome%status = merge(LM_ACCEPTED, LM_NO_RELIABLE_UPDATE, self%outcome%naccepted > 0)
                    exit
                endif
                self%total_f    = self%f
                total_g    = self%g
                total_curv = self%curv
                if( problem%penalty(.false., penalty, penalty_g, penalty_curv) )then
                    self%total_f    = self%f + penalty
                    total_g    = self%g + penalty_g
                    total_curv = self%curv + penalty_curv
                    call lm_scale_system(total_g, total_curv, self%options%scale, mask, scaled_g, scaled_curv)
                    if( .not. ieee_is_finite(self%total_f) .or. any(.not. ieee_is_finite(total_g)) .or. &
                        &any(.not. ieee_is_finite(total_curv)) )then
                        self%outcome%status = LM_INVALID_NUMERICS
                        exit
                    endif
                endif
                ! Keep any improvement already accepted when the solve stops.
                if( sqrt(dot_product(scaled_g, scaled_g)) < self%options%stationary_tol )then
                    self%outcome%status    = merge(LM_ACCEPTED, LM_NO_IMPROVEMENT, self%outcome%naccepted > 0)
                    self%outcome%converged = .true.
                    exit
                endif
                ! a coordinate the cost does not depend on (zero gradient and curvature) takes a zero step
                do axis = 1, n
                    if( scaled_g(axis) /= 0._dp .or. scaled_curv(axis,axis) /= 0._dp ) cycle
                    scaled_curv(axis,:)    = 0._dp
                    scaled_curv(:,axis)    = 0._dp
                    scaled_curv(axis,axis) = 1._dp
                end do
                ! C + mu diag(d), d_i = max(C_ii, sqrt(eps) max|C|, eps**2): definite even where C is singular
                curv_scale   = max(maxval(abs(scaled_curv)), LM_NUMERIC_FLOOR)
                solve_matrix = scaled_curv
                do axis = 1, n
                    solve_matrix(axis,axis) = solve_matrix(axis,axis) + &
                        &self%mu*max(scaled_curv(axis,axis), sqrt(epsilon(1._dp))*curv_scale, LM_NUMERIC_FLOOR)
                end do
                call spd_solve_rel(solve_matrix, -scaled_g, scaled_step, reliable)
                if( .not. reliable )then
                    ! More damping shrinks the step after an unreliable solve.
                    call self%reject()
                    if( self%phase == LM_DONE ) exit
                    cycle
                endif
                self%step = self%options%scale*scaled_step
                call problem%limit_step(self%step, bounded_step)
                if( any(.not. ieee_is_finite(self%step)) )then
                    self%outcome%status = merge(LM_ACCEPTED, LM_INVALID_NUMERICS, self%outcome%naccepted > 0)
                    exit
                endif
                self%bounded_trial = self%bounded_trial .or. bounded_step
                if( bounded_step ) self%outcome%nbound_hits = self%outcome%nbound_hits + 1
                ! reduction predicted by the local quadratic model: -g^T d - 1/2 d^T C d
                self%predicted = -dot_product(total_g, self%step) - 0.5_dp*dot_product(self%step, matmul(total_curv, self%step))
                if( .not. ieee_is_finite(self%predicted) )then
                    self%outcome%status = merge(LM_ACCEPTED, LM_INVALID_NUMERICS, self%outcome%naccepted > 0)
                    exit
                else if( self%predicted <= 0._dp )then
                    call self%reject()
                    if( self%phase == LM_DONE ) exit
                    cycle
                endif
                ! stop unevaluated below what the objective resolves; the undamped step predicts more,
                ! so this also ends a converged solve (a start kept with every proposal capped is not one)
                if( self%predicted < self%options%predicted_tol*max(abs(self%total_f), LM_NUMERIC_FLOOR) )then
                    self%outcome%status    = rejection_terminal_status(self%outcome%naccepted, self%bounded_trial)
                    self%outcome%converged = self%outcome%status /= LM_BOUND_REJECTED
                    exit
                endif
                self%outcome%nattempted = self%outcome%nattempted + 1
                if( .not. problem%propose(self%step) )then
                    ! an infeasible trial: more damping and a smaller step
                    if( .not. bounded_step ) self%outcome%nbound_hits = self%outcome%nbound_hits + 1
                    self%bounded_trial = .true.
                    call self%reject()
                    if( self%phase == LM_DONE ) exit
                    cycle
                endif
                self%phase = LM_TRIAL
                request = LM_TRIAL
                return
            end do
        end associate
        call self%finish()
        request = LM_DONE
    end function advance_lm

    !> Supply the terms requested by advance. An acceptance callback that changes the
    !! objective gets a separate refresh before the accepted-step stopping tests.
    subroutine supply_lm( self, problem, f, g, curv )
        class(lm_state),   intent(inout) :: self
        class(lm_problem), intent(inout) :: problem
        real(dp),          intent(in)    :: f, g(:), curv(:,:)
        real(dp) :: penalty, trial_total, actual, ratio
        logical  :: finite
        if( self%phase /= LM_TRIAL .and. self%phase /= LM_REFRESH ) THROW_HARD('lm_state has no evaluation outstanding')
        if( size(g) /= size(self%g) .or. any(shape(curv) /= shape(self%curv)) ) &
            &THROW_HARD('lm_state evaluation terms differ in size')
        finite = ieee_is_finite(f) .and. all(ieee_is_finite(g)) .and. all(ieee_is_finite(curv))
        self%outcome%nevals = self%outcome%nevals + 1
        if( self%phase == LM_TRIAL )then
            self%phase = LM_RUNNING
            self%outcome%ntrials = self%outcome%ntrials + 1
            if( .not. finite )then
                self%consecutive_rejections = self%consecutive_rejections + 1
                call increase_lm_damping(self%mu, self%rejection_multiplier)
                self%outcome%status = merge(LM_ACCEPTED, LM_INVALID_NUMERICS, self%outcome%naccepted > 0)
                if( self%consecutive_rejections >= LM_MAX_CONSECUTIVE_REJECTIONS ) call self%finish()
                return
            endif
            trial_total = f
            if( problem%penalty(.true., penalty, self%penalty_g, self%penalty_curv) ) trial_total = f + penalty
            actual = self%total_f - trial_total
            ratio  = actual/self%predicted
            if( .not. (actual > 0._dp .and. ratio >= LM_MIN_ACCEPTANCE_RATIO) )then
                call self%reject()
                return
            endif
            self%relative_reduction = actual/max(abs(self%total_f), LM_NUMERIC_FLOOR)
            self%f    = f
            self%g    = g
            self%curv = curv
            if( ratio > LM_DAMPING_DECREASE_RATIO ) self%mu = max(self%mu/2._dp, epsilon(1._dp))
            if( problem%accept(ratio) )then
                self%phase = LM_REFRESH
                return
            endif
        else
            self%f    = f
            self%g    = g
            self%curv = curv
            if( .not. finite )then
                self%outcome%status = LM_INVALID_NUMERICS
                call self%finish()
                return
            endif
        endif
        self%outcome%naccepted     = self%outcome%naccepted + 1
        self%consecutive_rejections = 0
        self%rejection_multiplier  = LM_INITIAL_REJECTION_MULT
        self%outcome%status        = LM_ACCEPTED
        self%phase                 = LM_RUNNING
        if( problem%negligible_step(self%step) .or. self%relative_reduction < self%options%accepted_tol )then
            self%outcome%converged = .true.
            call self%finish()
        endif
    end subroutine supply_lm

    subroutine reject( self )
        class(lm_state), intent(inout) :: self
        self%consecutive_rejections = self%consecutive_rejections + 1
        call increase_lm_damping(self%mu, self%rejection_multiplier)
        if( self%consecutive_rejections >= LM_MAX_CONSECUTIVE_REJECTIONS )then
            self%outcome%status = rejection_terminal_status(self%outcome%naccepted, self%bounded_trial)
            call self%finish()
        endif
    end subroutine reject

    subroutine finish( self )
        class(lm_state), intent(inout) :: self
        if( self%outcome%status == LM_ITERATION_LIMIT .and. self%outcome%naccepted == 0 .and. self%bounded_trial ) &
            &self%outcome%status = LM_BOUND_REJECTED
        self%outcome%f = self%f
        self%phase = LM_DONE
    end subroutine finish

    !> The system in the scaled coordinates s_i x_i, masked: an inactive coordinate gets a zero gradient
    !! and a unit diagonal, so it takes a zero step
    pure subroutine lm_scale_system( g, curv, scale, mask, scaled_g, scaled_curv )
        real(dp), intent(in)  :: g(:), curv(:,:), scale(:)
        logical,  intent(in)  :: mask(:)
        real(dp), intent(out) :: scaled_g(:), scaled_curv(:,:)
        integer :: axis, jaxis
        do axis = 1, size(g)
            scaled_g(axis) = scale(axis)*g(axis)
            do jaxis = 1, size(g)
                scaled_curv(axis,jaxis) = scale(axis)*curv(axis,jaxis)*scale(jaxis)
            end do
        end do
        do axis = 1, size(g)
            if( mask(axis) ) cycle
            scaled_g(axis)         = 0._dp
            scaled_curv(axis,:)    = 0._dp
            scaled_curv(:,axis)    = 0._dp
            scaled_curv(axis,axis) = 1._dp
        end do
    end subroutine lm_scale_system

    ! PRIVATE

    !> a finite rejection limit keeps an earlier accepted point
    pure integer function rejection_terminal_status( naccepted, bounded_trial ) result( status )
        integer, intent(in) :: naccepted
        logical, intent(in) :: bounded_trial
        if( naccepted > 0 )then
            status = LM_ACCEPTED
        else if( bounded_trial )then
            status = LM_BOUND_REJECTED
        else
            status = LM_NO_IMPROVEMENT
        endif
    end function rejection_terminal_status

    !> damping grows faster across consecutive rejections; an acceptance resets the multiplier
    pure subroutine increase_lm_damping( mu, rejection_multiplier )
        real(dp), intent(inout) :: mu, rejection_multiplier
        mu = min(mu*rejection_multiplier, LM_MAX_DAMPING)
        rejection_multiplier = min(2._dp*rejection_multiplier, LM_MAX_DAMPING)
    end subroutine increase_lm_damping

end module simple_lm_solver
