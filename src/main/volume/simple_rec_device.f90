!@descr: host interface to the reconstruction device for padded transforms and one half's resident PCG vectors
module simple_rec_device
use, intrinsic :: iso_fortran_env, only: int64
use simple_defs,                   only: OSMPL_PAD_FAC
use simple_defs_volume,            only: REC_REAL_BYTES, REC_FFT_PEAK_BYTES, REC_CACHE_SETS, REC_NATIVE_VECTORS,&
    &REC_PACKED_DIAGONALS
use simple_pcg_workspace,          only: pcg_workspace, pcg_step_norms
implicit none
private
public :: rec_device, pcg_step_norms, rec_device_peak_bytes, rec_device_resident_bytes, rec_device_cache_bytes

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

contains

    ! The device's sizes on a padded lattice of padded voxels a side, one formula for the device and the plan: its
    ! live allowance (resident vectors, transform scratch and transient graphs), what stays resident of one half's
    ! solve, and the cache of freed buffers it keeps for the transforms' reuse
    pure integer(int64) function rec_device_peak_bytes( padded )
        integer, intent(in) :: padded
        rec_device_peak_bytes = REC_FFT_PEAK_BYTES * int(padded, int64)**3
    end function rec_device_peak_bytes

    pure integer(int64) function rec_device_resident_bytes( padded )
        integer, intent(in) :: padded
        integer(int64) :: m
        m = int(padded, int64)
        rec_device_resident_bytes = REC_REAL_BYTES * (REC_NATIVE_VECTORS * (m / int(OSMPL_PAD_FAC, int64))**3 +&
            &REC_PACKED_DIAGONALS * (m / 2_int64 + 1_int64) * m**2)
    end function rec_device_resident_bytes

    pure integer(int64) function rec_device_cache_bytes( padded )
        integer, intent(in) :: padded
        rec_device_cache_bytes = REC_CACHE_SETS * rec_device_peak_bytes(padded)
    end function rec_device_cache_bytes

end module simple_rec_device
