!@descr: the batch projector's port to a device: what the polar projection of a volume asks of a GPU, in host terms
! The batch projection is handed one object of this type and calls it in place of its own loop. Plain arrays of
! default kinds: no name of a host class and none of a GPU library appears here.
module simple_projector_device
use, intrinsic :: iso_fortran_env, only: int64
implicit none

public :: projector_device, PROJECTOR_DEVICE_TILE_BYTES
private

! the bytes of the bank one tile of directions may take on the device
integer(int64), parameter :: PROJECTOR_DEVICE_TILE_BYTES = 268435456_int64

type, abstract :: projector_device
  contains
    procedure(project_port),  deferred :: project
    procedure(describe_port), deferred :: describe
    procedure(kill_port),     deferred :: kill
end type projector_device

abstract interface

    !> The polar sections of nproj directions from the expanded Fourier volume cmat_exp (bounds lb:ub), by the
    !! interpolation window of half-width winsz and oversampling alpha: sample (irot, k, iproj) is read at the padded
    !! coordinate hkcoords(:,irot,k) under rotmats(:,:,iproj), the first two rows of the direction's rotation matrix,
    !! and written to refs(irot,k,iproj). status 0: refs(:,:,:nproj) is the bank; otherwise refs is untouched and
    !! message says why
    subroutine project_port( self, lb, ub, cmat_exp, winsz, alpha, pftsz, nk, hkcoords, nproj, rotmats, refs, status, message )
        import :: projector_device
        class(projector_device),       intent(inout) :: self
        integer,                       intent(in)    :: lb(3), ub(3), pftsz, nk, nproj
        complex,          target,      intent(in)    :: cmat_exp(lb(1):ub(1),lb(2):ub(2),lb(3):ub(3))
        real,                          intent(in)    :: winsz, alpha, hkcoords(2,pftsz,nk), rotmats(2,3,nproj)
        complex,                       intent(inout) :: refs(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine project_port

    !> one line for the log: what the device is and what it has projected
    function describe_port( self ) result( line )
        import :: projector_device
        class(projector_device), intent(in) :: self
        character(len=:), allocatable :: line
    end function describe_port

    subroutine kill_port( self )
        import :: projector_device
        class(projector_device), intent(inout) :: self
    end subroutine kill_port

end interface

end module simple_projector_device
