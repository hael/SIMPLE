!@descr: rank-1 preconditioned conjugate-gradient engine with client-supplied operator, preconditioner and inner product
module simple_pcg_solver
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use, intrinsic :: iso_fortran_env, only: int64
use simple_core_module_api,        only: dp, logfhandle, timer_int_kind, simple_exception
use simple_pcg_workspace,          only: pcg_workspace, pcg_step_norms
use simple_timer,                  only: clock_count, clock_seconds_since
implicit none
private
#include "simple_local_flags.inc"

public :: pcg_operator, pcg_solver_options, pcg_solver_outcome, pcg_solve
public :: pcg_iterate, pcg_host_bytes
public :: PCG_STOP_INDEFINITE, PCG_XTOL, PCG_RESID_REPLACE, PCG_RHO_FLOOR_FRAC, PCG_RHO_SAMPLED_FRAC

character(len=*), parameter :: PCG_STOP_INDEFINITE  = 'indefinite'
real,             parameter :: PCG_XTOL             = 1.5e-2
integer,          parameter :: PCG_RESID_REPLACE    = 25
real,             parameter :: PCG_RHO_FLOOR_FRAC   = 1.0e-2
real,             parameter :: PCG_RHO_SAMPLED_FRAC = 0.1   !< density below this fraction of its shell's measured mean is unmeasured
integer,          parameter :: PCG_VEC_PAR_MIN      = 32768 !< vectors at least this long update with a team

!> A client exposes its natural operator through contiguous rank-1 views. The
!! engine owns only Krylov vectors; it never copies the caller's solution.
type, abstract :: pcg_operator
  contains
    procedure(pcg_size_i),    deferred :: size
    procedure(pcg_apply_i),   deferred :: apply
    procedure(pcg_precond_i), deferred :: precond
    procedure(pcg_dot_i),     deferred :: dot
end type pcg_operator

type :: pcg_solver_options
    integer           :: maxits                        = 50
    real              :: rtol                          = 1.0e-4
    real              :: xtol                          = PCG_XTOL
    integer           :: residual_replace              = PCG_RESID_REPLACE
    real              :: start_max_rel_residual        = -1.0
    logical           :: rescale_start                 = .false.
    logical           :: cold_restart                  = .false.
    logical           :: track_preconditioned_residual = .true.
    logical           :: mres_at_exit                  = .true. !< .false.: the exit iteration skips its preconditioner
    !! application, MRES is the iteration before's
    logical           :: record_history                = .true.
    integer           :: verbose                       = 0
    character(len=96) :: tag                           = 'PCG'
end type pcg_solver_options

!> Solver facts shared by reconstruction and coupled FLEX solves. The
!! closed-form fields are populated by reconstruction after this engine returns.
type :: pcg_solver_outcome
    character(len=24) :: stop_reason                = 'not_started'
    integer           :: iteration_count            = 0
    integer           :: requested_maxits           = 0
    real              :: initial_rel_residual       = 0.0
    real              :: final_rel_residual         = 0.0
    real              :: final_rel_residual_m       = -1.0
    integer           :: final_rel_residual_m_iter  = 0 !< the iteration final_rel_residual_m belongs to
    real              :: final_rel_update           = 0.0
    real(dp)          :: failure_curvature          = 0.0_dp
    integer           :: failure_iteration          = 0
    real(dp)          :: restart_trigger_curvature  = 0.0_dp
    integer           :: restart_trigger_iteration  = 0
    logical           :: cold_restart_used          = .false.
    logical           :: start_rejected             = .false.
    real              :: rejected_start_initial     = 0.0
    logical           :: converged                  = .false.
    real              :: rhs_norm                   = 0.0
    real              :: start_norm                 = 0.0
    real              :: start_corr                 = 0.0
    real              :: start_scale                = 0.0
    integer           :: iters_to_1e2               = 0
    real              :: seconds                    = 0.0
    real              :: closed_form_rel_residual   = -1.0
    real              :: closed_form_rel_residual_m = -1.0
    real              :: closed_form_fsc05_res      = 0.0
    real              :: closed_form_fsc0143_res    = 0.0
    real              :: closed_form_min_fsc_inband = 0.0
    integer           :: closed_form_band_shell     = 0
    real, allocatable :: rel_residual_history(:)
    real, allocatable :: rel_update_history(:)
    real, allocatable :: preconditioned_residual_history(:)
    real, allocatable :: iteration_seconds(:)
  contains
    procedure :: kill => pcg_solver_outcome_kill
end type pcg_solver_outcome

type, extends(pcg_workspace) :: host_workspace
    class(pcg_operator), pointer             :: op => null()
    real,                contiguous, pointer :: b(:), x(:)
    real,                allocatable         :: r(:), p(:), hp(:), z(:)
  contains
    procedure :: norms        => host_norms
    procedure :: residual     => host_residual
    procedure :: rescale      => host_rescale
    procedure :: zero_start   => host_zero_start
    procedure :: precondition => host_precondition
    procedure :: first_direction => host_first_direction
    procedure :: direction    => host_direction
    procedure :: curvature    => host_curvature
    procedure :: advance      => host_advance
end type host_workspace

abstract interface
    integer function pcg_size_i( self ) result(n)
        import :: pcg_operator
        class(pcg_operator), intent(in) :: self
    end function pcg_size_i

    subroutine pcg_apply_i( self, x, y )
        import :: pcg_operator
        class(pcg_operator),      intent(inout) :: self
        real, contiguous, target, intent(in)    :: x(:)
        real, contiguous, target, intent(out)   :: y(:)
    end subroutine pcg_apply_i

    subroutine pcg_precond_i( self, r, z )
        import :: pcg_operator
        class(pcg_operator),      intent(inout) :: self
        real, contiguous, target, intent(in)    :: r(:)
        real, contiguous, target, intent(out)   :: z(:)
    end subroutine pcg_precond_i

    real(dp) function pcg_dot_i( self, a, b ) result(value)
        import :: dp, pcg_operator
        class(pcg_operator),      intent(in) :: self
        real, contiguous, target, intent(in) :: a(:), b(:)
    end function pcg_dot_i
end interface

contains

    !> Solve H x = b. Client arrays are contiguous rank-1 views; only r, p, z
    !! and Hp are allocated here. A cold retry, when requested, is permitted
    !! only for an indefinite warm attempt.
    subroutine pcg_solve( op, b, x, options, outcome )
        class(pcg_operator), target,             intent(inout) :: op
        real,                contiguous, target, intent(in)    :: b(:)
        real,                contiguous, target, intent(inout) :: x(:)
        type(pcg_solver_options),                intent(in)    :: options
        type(pcg_solver_outcome),                intent(out)   :: outcome
        type(host_workspace) :: work
        integer              :: n
        n = op%size()
        if( n < 1 .or. size(b) /= n .or. size(x) /= n ) THROW_HARD('PCG vector size differs from the operator contract')
        work%op => op
        work%b  => b
        work%x  => x
        allocate(work%r(n), work%p(n), work%hp(n), work%z(n))
        call pcg_iterate(work, options, outcome)
    end subroutine pcg_solve

    !> The scalar recurrence, stopping tests and diagnostics for host and device workspaces.
    subroutine pcg_iterate(work, options, outcome)
        use simple_memory_monitor, only: mem_report
        class(pcg_workspace),     intent(inout) :: work
        type(pcg_solver_options), intent(in)    :: options
        type(pcg_solver_outcome), intent(out)   :: outcome
        real, allocatable :: rhist(:), xhist(:), mhist(:), thist(:)
        real(dp)                :: rho, rho_new, rho0, alpha, beta, pHp
        real(dp)                :: bnorm, rnorm, xnorm, dxnorm, mnorm, dxx, hnorm, bh
        integer                 :: iter, n_done, m_done, attempt, max_attempts
        type(pcg_step_norms)    :: step
        real(dp)                :: bb, xx, rr, hh
        logical                 :: need_z, l_warm, retry, stop_rtol, stop_xtol
        integer(timer_int_kind) :: t_it

        if( options%maxits < 1 ) THROW_HARD('PCG maxits must be at least 1')
        if( .not. ieee_is_finite(options%rtol) .or. .not. ieee_is_finite(options%xtol) ) &
            &THROW_HARD('PCG stopping tolerances must be finite')
        if( options%residual_replace < 1 ) THROW_HARD('PCG residual replacement interval must be positive')

        outcome%requested_maxits = options%maxits
        outcome%stop_reason = 'maxits'
        if( options%rtol <= 0.0 ) outcome%stop_reason = 'fixed_iterations'
        allocate(rhist(options%maxits), xhist(options%maxits), thist(options%maxits), source=0.0)
        allocate(mhist(options%maxits), source=-1.0)

        call work%norms(bb, xx)
        bnorm = sqrt(bb)
        if( bnorm <= 0.0_dp ) THROW_HARD('zero right-hand side; nothing to solve with PCG')
        outcome%rhs_norm   = real(bnorm)
        outcome%start_norm = real(sqrt(xx))
        l_warm = outcome%start_norm > 0.0
        max_attempts = merge(2, 1, options%cold_restart)
        n_done = 0
        m_done = 0
        dxx = 0.0_dp
        rnorm = bnorm

        do attempt = 1, max_attempts
            retry = .false.
            call work%residual(l_warm, rr, hh, bh)
            rnorm = sqrt(rr)

            if( attempt == 1 )then
                outcome%initial_rel_residual = real(rnorm / bnorm)
                hnorm = sqrt(hh)
                outcome%start_corr  = real(bh / max(bnorm*hnorm, 1.0e-30_dp))
                outcome%start_scale = real(bh / max(hnorm*hnorm, 1.0e-30_dp))
                if( l_warm .and. options%rescale_start .and. &
                    &ieee_is_finite(real(outcome%start_scale,dp)) .and. outcome%start_scale > 0.0 )then
                    call work%rescale(outcome%start_scale, rr, xx)
                    rnorm = sqrt(rr)
                    outcome%start_norm = real(sqrt(xx))
                    outcome%initial_rel_residual = real(rnorm / bnorm)
                endif
                if( l_warm .and. options%start_max_rel_residual >= 0.0 .and. &
                    &outcome%initial_rel_residual > options%start_max_rel_residual )then
                    outcome%start_rejected = .true.
                    outcome%rejected_start_initial = outcome%initial_rel_residual
                    call work%zero_start()
                    rnorm = bnorm
                    l_warm = .false.
                    outcome%start_norm = 0.0
                    outcome%initial_rel_residual = 1.0
                endif
                if( options%verbose > 0 )then
                    write(logfhandle,'(A,A,A,ES10.3,A,F8.4,A,ES10.3)') '>>> ', trim(options%tag), &
                        &' start: rel resid=', outcome%initial_rel_residual, '  corr(b,Hx0)=', &
                        &outcome%start_corr, '  scale=', outcome%start_scale
                endif
            endif

            rho = work%precondition()
            call work%first_direction()
            rho0 = rho
            if( rho0 <= 0.0_dp ) THROW_HARD('non-positive initial dot(r,z); PCG preconditioner is not positive definite')
            n_done = 0
            m_done = 0
            dxx = 0.0_dp

            do iter = 1, options%maxits
                if( options%record_history ) t_it = clock_count()
                pHp = work%curvature()
                if( iter == 1 ) call mem_report('pcg.vectors.live')
                if( .not. ieee_is_finite(pHp) .or. pHp <= 0.0_dp )then
                    outcome%failure_curvature = pHp
                    outcome%failure_iteration = iter
                    if( l_warm .and. options%cold_restart .and. attempt == 1 )then
                        outcome%restart_trigger_curvature = pHp
                        outcome%restart_trigger_iteration = iter
                        outcome%cold_restart_used = .true.
                        call work%zero_start()
                        l_warm = .false.
                        retry = .true.
                        write(logfhandle,'(A,A,ES11.3,A,I0,A)') '>>> ', trim(options%tag), real(pHp), &
                            &' curvature at iteration ', iter, ': warm start discarded, cold restart'
                    else
                        outcome%stop_reason = PCG_STOP_INDEFINITE
                        outcome%converged = .false.
                    endif
                    exit
                endif

                alpha = rho / pHp
                need_z = (options%track_preconditioned_residual .and. options%mres_at_exit) .or. &
                    &(options%rtol <= 0.0 .and. iter < options%maxits)
                call work%advance(real(alpha), mod(iter, options%residual_replace) == 0, need_z, step)
                rho_new = step%rz
                n_done = iter
                rnorm  = sqrt(step%rr)
                xnorm  = sqrt(step%xx)
                dxnorm = abs(alpha) * sqrt(step%pp)
                dxx    = dxnorm / max(xnorm, epsilon(1.0_dp))
                rhist(iter) = real(rnorm / bnorm)
                xhist(iter) = real(dxx)
                if( outcome%iters_to_1e2 == 0 .and. rnorm / bnorm <= 1.0e-2_dp ) outcome%iters_to_1e2 = iter
                stop_rtol = options%rtol > 0.0 .and. rnorm / bnorm <= real(options%rtol,dp)
                stop_xtol = options%rtol > 0.0 .and. dxx <= real(options%xtol,dp)
                if( options%verbose > 0 )then
                    write(logfhandle,'(A,A,A,I4,A,ES10.3,A,ES10.3,A,ES10.3)') '>>> ', trim(options%tag), &
                        &' it', iter, '  rel resid=', real(rnorm/bnorm), '  dx/x=', real(dxx), &
                        &'  alpha=', real(alpha)
                endif

                if( stop_rtol .or. stop_xtol .or. iter == options%maxits )then
                    ! the exit iteration applies the preconditioner only for MRES
                    if( options%track_preconditioned_residual )then
                        if( options%mres_at_exit )then
                            mnorm = sqrt(abs(rho_new) / rho0)
                            mhist(iter) = real(mnorm)
                            m_done = iter
                        endif
                    endif
                    if( options%record_history ) thist(iter) = real(clock_seconds_since(t_it))
                    if( stop_rtol )then
                        outcome%stop_reason = 'rtol'
                        outcome%converged = .true.
                    else if( stop_xtol )then
                        outcome%stop_reason = 'xtol'
                        outcome%converged = .true.
                    endif
                    exit
                endif

                if( .not. need_z ) rho_new = work%precondition()
                if( options%track_preconditioned_residual )then
                    mnorm = sqrt(abs(rho_new) / rho0)
                    mhist(iter) = real(mnorm)
                    m_done = iter
                endif
                if( options%record_history ) thist(iter) = real(clock_seconds_since(t_it))
                beta = rho_new / rho
                call work%direction(real(beta))
                rho = rho_new
            end do

            if( retry ) cycle
            exit
        end do

        outcome%iteration_count = n_done
        outcome%final_rel_residual = real(rnorm / bnorm)
        outcome%final_rel_update = real(dxx)
        if( m_done > 0 )then
            outcome%final_rel_residual_m      = mhist(m_done)
            outcome%final_rel_residual_m_iter = m_done
        endif
        if( options%record_history )then
            allocate(outcome%rel_residual_history(n_done), source=rhist(1:n_done))
            allocate(outcome%rel_update_history(n_done), source=xhist(1:n_done))
            allocate(outcome%preconditioned_residual_history(n_done), source=mhist(1:n_done))
            allocate(outcome%iteration_seconds(n_done), source=thist(1:n_done))
        endif
    end subroutine pcg_iterate

    subroutine host_norms(self, bb, xx)
        class(host_workspace), intent(inout) :: self
        real(dp),              intent(out)   :: bb, xx
        bb = self%op%dot(self%b, self%b)
        xx = self%op%dot(self%x, self%x)
    end subroutine

    subroutine host_residual(self, warm, rr, hh, bh)
        class(host_workspace), intent(inout) :: self
        logical,               intent(in)    :: warm
        real(dp),              intent(out)   :: rr, hh, bh
        if( warm )then
            call self%op%apply(self%x, self%hp)
            call vec_bmh(size(self%b), self%b, self%hp, self%r)
            hh = self%op%dot(self%hp, self%hp)
            bh = self%op%dot(self%b, self%hp)
        else
            self%r = self%b
            hh = 0.0_dp
            bh = 0.0_dp
        endif
        rr = self%op%dot(self%r, self%r)
    end subroutine

    subroutine host_rescale(self, scale, rr, xx)
        class(host_workspace), intent(inout) :: self
        real,                  intent(in)    :: scale
        real(dp),              intent(out)   :: rr, xx
        self%x  = scale * self%x
        self%hp = scale * self%hp
        self%r  = self%b - self%hp
        rr = self%op%dot(self%r, self%r)
        xx = self%op%dot(self%x, self%x)
    end subroutine

    subroutine host_zero_start(self)
        class(host_workspace), intent(inout) :: self
        self%x = 0.0
        self%r = self%b
    end subroutine

    function host_precondition(self) result(value)
        class(host_workspace), intent(inout) :: self
        real(dp) :: value
        call self%op%precond(self%r, self%z)
        value = self%op%dot(self%r, self%z)
    end function

    subroutine host_first_direction(self)
        class(host_workspace), intent(inout) :: self
        integer :: i, n
        n = size(self%p)
        !$omp parallel do if(n >= PCG_VEC_PAR_MIN) default(shared) private(i) schedule(static) proc_bind(close)
        do i = 1, n
            self%p(i) = self%z(i)
        enddo
        !$omp end parallel do
    end subroutine

    subroutine host_direction(self, beta)
        class(host_workspace), intent(inout) :: self
        real,                  intent(in)    :: beta
        integer :: i, n
        n = size(self%p)
        !$omp parallel do if(n >= PCG_VEC_PAR_MIN) default(shared) private(i) schedule(static) proc_bind(close)
        do i = 1, n
            self%p(i) = self%z(i) + beta * self%p(i)
        enddo
        !$omp end parallel do
    end subroutine

    function host_curvature(self) result(value)
        class(host_workspace), intent(inout) :: self
        real(dp) :: value
        call self%op%apply(self%p, self%hp)
        value = self%op%dot(self%p, self%hp)
    end function

    subroutine host_advance(self, alpha, replace, need_z, norms)
        class(host_workspace), intent(inout) :: self
        real,                  intent(in)    :: alpha
        logical,               intent(in)    :: replace, need_z
        type(pcg_step_norms),  intent(out)   :: norms
        integer :: n
        n = size(self%b)
        call vec_axpy(n, alpha, self%p, self%x)
        call vec_aymx(n, alpha, self%hp, self%r)
        if( replace )then
            call self%op%apply(self%x, self%hp)
            call vec_bmh(n, self%b, self%hp, self%r)
        endif
        norms%rr = self%op%dot(self%r, self%r)
        norms%xx = self%op%dot(self%x, self%x)
        norms%pp = self%op%dot(self%p, self%p)
        norms%rz = 0.0_dp
        if( need_z ) norms%rz = self%precondition()
    end subroutine

    subroutine pcg_solver_outcome_kill( self )
        class(pcg_solver_outcome), intent(inout) :: self
        if( allocated(self%rel_residual_history) ) deallocate(self%rel_residual_history)
        if( allocated(self%rel_update_history) ) deallocate(self%rel_update_history)
        if( allocated(self%preconditioned_residual_history) ) deallocate(self%preconditioned_residual_history)
        if( allocated(self%iteration_seconds) ) deallocate(self%iteration_seconds)
        self%stop_reason = 'not_started'
        self%iteration_count = 0
        self%requested_maxits = 0
        self%initial_rel_residual = 0.0
        self%final_rel_residual = 0.0
        self%final_rel_residual_m = -1.0
        self%final_rel_update = 0.0
        self%failure_curvature = 0.0_dp
        self%failure_iteration = 0
        self%restart_trigger_curvature = 0.0_dp
        self%restart_trigger_iteration = 0
        self%cold_restart_used = .false.
        self%start_rejected = .false.
        self%rejected_start_initial = 0.0
        self%converged = .false.
        self%rhs_norm = 0.0
        self%start_norm = 0.0
        self%start_corr = 0.0
        self%start_scale = 0.0
        self%iters_to_1e2 = 0
        self%seconds = 0.0
        self%closed_form_rel_residual = -1.0
        self%closed_form_rel_residual_m = -1.0
        self%closed_form_fsc05_res = 0.0
        self%closed_form_fsc0143_res = 0.0
        self%closed_form_min_fsc_inband = 0.0
        self%closed_form_band_shell = 0
    end subroutine pcg_solver_outcome_kill

    ! The engine's whole-array updates, threaded over a static split: each element's arithmetic is the serial one,
    ! so the result does not depend on the team

    subroutine vec_axpy( n, a, x, y )
        integer, intent(in)    :: n
        real,    intent(in)    :: a, x(n)
        real,    intent(inout) :: y(n)
        integer :: i
        !$omp parallel do if(n >= PCG_VEC_PAR_MIN) default(shared) private(i) schedule(static) proc_bind(close)
        do i = 1, n
            y(i) = y(i) + a * x(i)
        end do
        !$omp end parallel do
    end subroutine vec_axpy

    subroutine vec_aymx( n, a, x, y )
        integer, intent(in)    :: n
        real,    intent(in)    :: a, x(n)
        real,    intent(inout) :: y(n)
        integer :: i
        !$omp parallel do if(n >= PCG_VEC_PAR_MIN) default(shared) private(i) schedule(static) proc_bind(close)
        do i = 1, n
            y(i) = y(i) - a * x(i)
        end do
        !$omp end parallel do
    end subroutine vec_aymx

    subroutine vec_bmh( n, b, h, r )
        integer, intent(in)  :: n
        real,    intent(in)  :: b(n), h(n)
        real,    intent(out) :: r(n)
        integer :: i
        !$omp parallel do if(n >= PCG_VEC_PAR_MIN) default(shared) private(i) schedule(static) proc_bind(close)
        do i = 1, n
            r(i) = b(i) - h(i)
        end do
        !$omp end parallel do
    end subroutine vec_bmh

    !> the bytes of the host work vectors a solve of n unknowns holds (residual, direction, its image, the
    !! preconditioned residual)
    integer(int64) function pcg_host_bytes( n )
        integer, intent(in) :: n
        pcg_host_bytes = 4_int64 * 4_int64 * int(n, int64)
    end function pcg_host_bytes

end module simple_pcg_solver
