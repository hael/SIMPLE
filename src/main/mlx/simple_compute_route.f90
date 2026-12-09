!@descr: the route a step with two routes takes, CPU or GPU, from the key mlx, the build and the node's GPU
! The step's owner asks once: new with the key, then, when the answer needs it, a look at the node's GPU
! (gpu_device) handed to look. Every step that has two routes logs describe().
module simple_compute_route
use simple_error,      only: simple_exception
use simple_gpu_device, only: gpu_support_built
implicit none

public :: compute_route, gpu_route_built
private
#include "simple_local_flags.inc"

type :: compute_route
    private
    character(len=:), allocatable :: key               !< no, yes or auto
    character(len=:), allocatable :: reason            !< why the route is what it is
    logical                       :: gpu     = .false.
    logical                       :: pending = .false. !< the node's GPU has to be looked at
    logical                       :: refuse  = .false. !< mlx=yes and no GPU route: the owner stops
  contains
    procedure :: new
    procedure :: needs_look
    procedure :: look
    procedure :: no_gpu_form
    procedure :: fall_back
    procedure :: on_gpu
    procedure :: required
    procedure :: refused
    procedure :: why
    procedure :: describe
    procedure :: kill
end type compute_route

contains

    !> whether this build has a GPU route at all
    logical function gpu_route_built()
        gpu_route_built = gpu_support_built()
    end function gpu_route_built

    !> the route as far as the key and the build decide it; built is gpu_route_built() outside tests
    subroutine new( self, key, built )
        class(compute_route), intent(inout) :: self
        character(len=*),     intent(in)    :: key
        logical,              intent(in)    :: built
        call self%kill
        self%key = trim(key)
        select case( self%key )
            case( 'no' )
                self%reason = 'mlx=no'
            case( 'yes' )
                if( built )then
                    self%pending = .true.
                    self%reason  = 'mlx=yes: the GPU not looked at yet'
                else
                    self%refuse = .true.
                    self%reason = 'mlx=yes in a build without MLX'
                endif
            case( 'auto' )
                if( built )then
                    self%pending = .true.
                    self%reason  = 'mlx=auto: the GPU not looked at yet'
                else
                    self%reason = 'mlx=auto: built without MLX'
                endif
            case DEFAULT
                THROW_HARD('mlx must be no, yes or auto')
        end select
    end subroutine new

    !> whether the answer waits for a look at the node's GPU
    logical function needs_look( self )
        class(compute_route), intent(in) :: self
        needs_look = self%pending
    end function needs_look

    !> the look's answer: whether this process can use the GPU, whether its driver runs custom kernels, whether the
    !! step's GPU form needs them, and what was missing
    subroutine look( self, usable, kernels, needs_kernels, why_not )
        class(compute_route), intent(inout) :: self
        logical,              intent(in)    :: usable, kernels, needs_kernels
        character(len=*),     intent(in)    :: why_not
        logical :: l_gpu
        if( .not. self%pending ) THROW_HARD('the route does not wait for a look; compute_route%look')
        self%pending = .false.
        l_gpu = usable
        if( needs_kernels .and. .not. kernels ) l_gpu = .false.
        if( l_gpu )then
            self%gpu    = .true.
            self%reason = 'mlx='//self%key
            if( .not. kernels ) self%reason = self%reason//', without custom kernels'
        else if( self%key == 'yes' )then
            self%refuse = .true.
            self%reason = 'mlx=yes and the GPU cannot be used: '//trim(why_not)
        else
            self%reason = 'mlx=auto: '//trim(why_not)
        endif
    end subroutine look

    !> the step has no GPU form: the CPU route under any key, with what the step is
    subroutine no_gpu_form( self, what )
        class(compute_route), intent(inout) :: self
        character(len=*),     intent(in)    :: what
        self%gpu     = .false.
        self%pending = .false.
        self%refuse  = .false.
        self%reason  = 'mlx='//self%key//': '//trim(what)//' has no GPU route'
    end subroutine no_gpu_form

    !> the GPU route could not be built (the device's construction or load was refused): the CPU route under
    !! mlx=auto, a refusal under mlx=yes
    subroutine fall_back( self, why_not )
        class(compute_route), intent(inout) :: self
        character(len=*),     intent(in)    :: why_not
        self%gpu     = .false.
        self%pending = .false.
        if( self%key == 'yes' )then
            self%refuse = .true.
            self%reason = 'mlx=yes and the GPU route cannot be built: '//trim(why_not)
        else
            self%reason = 'mlx='//self%key//': '//trim(why_not)
        endif
    end subroutine fall_back

    logical function on_gpu( self )
        class(compute_route), intent(in) :: self
        on_gpu = self%gpu
    end function on_gpu

    !> whether the key asks for the GPU route and no other (mlx=yes)
    logical function required( self )
        class(compute_route), intent(in) :: self
        required = .false.
        if( allocated(self%key) ) required = self%key == 'yes'
    end function required

    !> whether the owner must stop: mlx=yes and the GPU route cannot be had
    logical function refused( self )
        class(compute_route), intent(in) :: self
        refused = self%refuse
    end function refused

    function why( self ) result( reason )
        class(compute_route), intent(in) :: self
        character(len=:), allocatable :: reason
        reason = ''
        if( allocated(self%reason) ) reason = self%reason
    end function why

    !> the route's line for a log or a bench record
    function describe( self ) result( line )
        class(compute_route), intent(in) :: self
        character(len=:), allocatable :: line
        if( self%gpu )then
            line = 'GPU ('//self%why()//')'
        else
            line = 'CPU ('//self%why()//')'
        endif
    end function describe

    subroutine kill( self )
        class(compute_route), intent(inout) :: self
        if( allocated(self%key)    ) deallocate(self%key)
        if( allocated(self%reason) ) deallocate(self%reason)
        self%gpu     = .false.
        self%pending = .false.
        self%refuse  = .false.
    end subroutine kill

end module simple_compute_route
