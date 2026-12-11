!@descr: vector operations of one PCG solve, with the vectors resident in their implementation's memory
module simple_pcg_workspace
use, intrinsic :: iso_fortran_env, only: real64
implicit none
private
public :: pcg_workspace, pcg_step_norms

! Squared norms after the solution update, together with its optional preconditioned residual.
type :: pcg_step_norms
    real(real64) :: rr, xx, pp, rz
end type

type, abstract :: pcg_workspace
  contains
    procedure(norms_i),     deferred :: norms
    procedure(start_i),     deferred :: residual
    procedure(rescale_i),   deferred :: rescale
    procedure(zero_i),      deferred :: zero_start
    procedure(scalar_i),    deferred :: precondition
    procedure(zero_i),      deferred :: first_direction
    procedure(direction_i), deferred :: direction
    procedure(scalar_i),    deferred :: curvature
    procedure(advance_i),   deferred :: advance
end type pcg_workspace

abstract interface
    subroutine norms_i(self, bb, xx)
        import pcg_workspace, real64
        class(pcg_workspace), intent(inout) :: self
        real(real64),         intent(out)   :: bb, xx
    end subroutine
    subroutine start_i(self, warm, rr, hh, bh)
        import pcg_workspace, real64
        class(pcg_workspace), intent(inout) :: self
        logical,              intent(in)    :: warm
        real(real64),         intent(out)   :: rr, hh, bh
    end subroutine
    subroutine rescale_i(self, scale, rr, xx)
        import pcg_workspace, real64
        class(pcg_workspace), intent(inout) :: self
        real,                 intent(in)    :: scale
        real(real64),         intent(out)   :: rr, xx
    end subroutine
    subroutine zero_i(self)
        import pcg_workspace
        class(pcg_workspace), intent(inout) :: self
    end subroutine
    function scalar_i(self) result(value)
        import pcg_workspace, real64
        class(pcg_workspace), intent(inout) :: self
        real(real64) :: value
    end function
    subroutine direction_i(self, beta)
        import pcg_workspace
        class(pcg_workspace), intent(inout) :: self
        real,                 intent(in)    :: beta
    end subroutine
    ! An advance can return r.z alongside the three squared norms in the same device evaluation.
    subroutine advance_i(self, alpha, replace, need_z, norms)
        import pcg_workspace, pcg_step_norms
        class(pcg_workspace), intent(inout) :: self
        real,                 intent(in)    :: alpha
        logical,              intent(in)    :: replace, need_z
        type(pcg_step_norms), intent(out)   :: norms
    end subroutine
end interface
end module simple_pcg_workspace
