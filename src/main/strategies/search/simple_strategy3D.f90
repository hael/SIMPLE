!@descr: abstract base class defining the common, representation-neutral strategy3D interface
module simple_strategy3D
use simple_builder,         only: builder
use simple_oris,            only: oris
use simple_parameters,      only: parameters
use simple_strategy3D_srch, only: strategy3D_spec
implicit none

public :: strategy3D
private

!> The particle spec and the deferred interface of every 3D strategy; the polar search
!! object belongs to strategy3D_pftc (simple_strategy3D_pftc).
type, abstract :: strategy3D
    type(strategy3D_spec) :: spec
  contains
    procedure(generic_new),         deferred :: new
    procedure(generic_srch),        deferred :: srch
    procedure(generic_oris_assign), deferred :: oris_assign
    procedure(generic_kill),        deferred :: kill
end type strategy3D

abstract interface

    subroutine generic_new( self, params, spec, build )
        import :: strategy3D
        import :: parameters
        import :: strategy3D_spec
        import :: builder
        class(strategy3D),      intent(inout) :: self
        class(parameters),      intent(in)    :: params
        class(strategy3D_spec), intent(inout) :: spec
        class(builder),         intent(in)    :: build
    end subroutine generic_new

    subroutine generic_srch( self, os, ithr )
        import :: strategy3D
        import :: oris
        class(strategy3D), intent(inout) :: self
        class(oris),       intent(inout) :: os
        integer,           intent(in)    :: ithr
    end subroutine generic_srch

    subroutine generic_oris_assign( self )
        import :: strategy3D
        class(strategy3D), intent(inout) :: self
    end subroutine generic_oris_assign

    subroutine generic_kill( self )
        import :: strategy3D
        class(strategy3D), intent(inout) :: self
    end subroutine generic_kill

end interface

end module simple_strategy3D
