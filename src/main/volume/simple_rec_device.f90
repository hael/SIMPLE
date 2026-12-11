!@descr: host interface to the reconstruction device for padded transforms and one half's resident PCG vectors
module simple_rec_device
use simple_pcg_workspace, only: pcg_workspace, pcg_step_norms
implicit none
private
public :: rec_device, pcg_step_norms

type, abstract, extends(pcg_workspace) :: rec_device
  contains
    procedure(rhs_i),    deferred :: fold_rhs
    procedure(kernel_i), deferred :: finalize_kernel
    procedure(filter_i), deferred :: filter
    ! load clears the previous solve's vectors and weights. Call set_weights afterward when needed.
    procedure(load_i),   deferred :: load
    procedure(weights_i), deferred :: set_weights
    procedure(finish_i), deferred :: finish
    procedure(kill_i),   deferred :: kill
end type

abstract interface
    subroutine rhs_i(self, packed, rhs)
        import rec_device
        class(rec_device),   intent(inout) :: self
        complex, contiguous, intent(in)    :: packed(:,:,:)
        real,    contiguous, intent(out)   :: rhs(:,:,:)
    end subroutine
    subroutine kernel_i(self, kernel, dep, floor)
        import rec_device
        class(rec_device), intent(inout) :: self
        real, contiguous,  intent(inout) :: kernel(:,:,:)
        real,              intent(in)    :: dep(:), floor
    end subroutine
    subroutine filter_i(self, x, diagonal)
        import rec_device
        class(rec_device), intent(inout) :: self
        real, contiguous,  intent(inout) :: x(:,:,:)
        real, contiguous,  intent(in)    :: diagonal(:,:,:)
    end subroutine
    subroutine load_i(self, b, x, khat, lambda, ml_prior)
        import rec_device
        class(rec_device),          intent(inout) :: self
        real, contiguous,           intent(in)    :: b(:,:,:), x(:,:,:), khat(:,:,:)
        real,                       intent(in)    :: lambda
        real, optional, contiguous, intent(in)    :: ml_prior(:,:,:)
    end subroutine
    subroutine weights_i(self, env, precond, mask)
        import rec_device
        class(rec_device),          intent(inout) :: self
        real, contiguous,           intent(in)    :: env(:,:,:)
        real, optional, contiguous, intent(in)    :: precond(:,:,:), mask(:,:,:)
    end subroutine
    subroutine finish_i(self, x)
        import rec_device
        class(rec_device), intent(inout) :: self
        real, contiguous,  intent(out)   :: x(:,:,:)
    end subroutine
    subroutine kill_i(self)
        import rec_device
        class(rec_device), intent(inout) :: self
    end subroutine
end interface
end module simple_rec_device
