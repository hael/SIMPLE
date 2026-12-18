!@descr: the array holder's port: an array one device leaves on the GPU for another, opaque to the host
! The host owns the holder and decides how long it lives; only device code sees what it holds.
module simple_gpu_array_device
use, intrinsic :: iso_fortran_env, only: int64
implicit none

public :: gpu_array
private

! An array on the GPU, of count items along its last dimension (a batch's particles)
type, abstract :: gpu_array
    integer        :: count  = 0       ! the items it holds
    integer(int64) :: nbytes = 0_int64 ! the bytes it takes on the device
  contains
    procedure(gpu_array_kill), deferred :: kill
end type gpu_array

abstract interface
    ! releases the array; safe on a holder that holds none
    subroutine gpu_array_kill( self )
        import :: gpu_array
        class(gpu_array), intent(inout) :: self
    end subroutine gpu_array_kill
end interface

end module simple_gpu_array_device
