!@descr: the array holder on the GPU through mlx-fortran: the one device module that every class's device may import
module simple_gpu_array_mlx
use, intrinsic :: iso_fortran_env, only: int64
use mlxf,                          only: mlx_array
use simple_gpu_array_device,       only: gpu_array
implicit none

public :: gpu_array_mlx, hold_array, held_array
private

type, extends(gpu_array) :: gpu_array_mlx
    type(mlx_array) :: a
    logical         :: held = .false.
  contains
    procedure :: kill
end type gpu_array_mlx

contains

    ! a holder of array a with count items in nbytes bytes; holder's former array is released
    subroutine hold_array( holder, a, count, nbytes )
        class(gpu_array), allocatable, intent(inout) :: holder
        type(mlx_array),               intent(in)    :: a
        integer,                       intent(in)    :: count
        integer(int64),                intent(in)    :: nbytes
        if( allocated(holder) )then
            call holder%kill
            deallocate(holder)
        endif
        allocate(gpu_array_mlx :: holder)
        select type( h => holder )
            type is( gpu_array_mlx )
                h%a      = a
                h%held   = .true.
                h%count  = count
                h%nbytes = nbytes
        end select
    end subroutine hold_array

    ! the array a holder of this device holds; ok is false for another holder or an empty one
    subroutine held_array( holder, a, ok )
        class(gpu_array), intent(in)    :: holder
        type(mlx_array),  intent(inout) :: a
        logical,          intent(out)   :: ok
        ok = .false.
        select type( h => holder )
            type is( gpu_array_mlx )
                if( h%held )then
                    a  = h%a
                    ok = .true.
                endif
        end select
    end subroutine held_array

    subroutine kill( self )
        class(gpu_array_mlx), intent(inout) :: self
        if( self%held ) call self%a%kill()
        self%held   = .false.
        self%count  = 0
        self%nbytes = 0_int64
    end subroutine kill

end module simple_gpu_array_mlx
