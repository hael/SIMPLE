!@descr: what one process of one role needs for one step: named host and device terms and the route's useful threads
! A term is fixed, per batch particle or per thread. The terms are sizes the modules that allocate them own; a
! demand only names and adds them.
module simple_resource_demand
use, intrinsic :: iso_fortran_env, only: int64
implicit none

public :: demand, DEMAND_FIXED, DEMAND_PER_PTCL, DEMAND_PER_THREAD
private

integer, parameter :: DEMAND_FIXED = 1, DEMAND_PER_PTCL = 2, DEMAND_PER_THREAD = 3
integer, parameter :: NAME_LEN = 40

type :: demand
    private
    character(len=:),        allocatable :: role
    character(len=NAME_LEN), allocatable :: names(:)
    integer(int64),          allocatable :: bytes(:)
    integer,                 allocatable :: scaling(:)
    logical,                 allocatable :: on_device(:)
    integer                              :: nterms   = 0
    integer                              :: nthr_min = 1
    integer                              :: nthr_sat = 0 ! threads past which the step gains no more; 0: unknown
    logical                              :: exists   = .false.
  contains
    procedure :: new
    procedure :: add_host
    procedure :: add_device
    procedure :: set_threads
    procedure :: role_name
    procedure :: host_bytes
    procedure :: device_bytes
    procedure :: nterms_held
    procedure :: term
    procedure :: largest_term
    procedure :: threads_min
    procedure :: threads_saturation
    procedure :: kill
    procedure, private :: add_term
end type demand

contains

    subroutine new( self, role )
        class(demand),    intent(inout) :: self
        character(len=*), intent(in)    :: role
        call self%kill
        self%role = trim(role)
        allocate(self%names(0), self%bytes(0), self%scaling(0), self%on_device(0))
        self%exists = .true.
    end subroutine new

    !> a host term of nbytes, scaled by DEMAND_FIXED, DEMAND_PER_PTCL or DEMAND_PER_THREAD
    subroutine add_host( self, name, nbytes, scaling )
        class(demand),    intent(inout) :: self
        character(len=*), intent(in)    :: name
        integer(int64),   intent(in)    :: nbytes
        integer,          intent(in)    :: scaling
        call self%add_term(name, nbytes, scaling, .false.)
    end subroutine add_host

    !> a device term of nbytes, fixed or per batch particle
    subroutine add_device( self, name, nbytes, scaling )
        class(demand),    intent(inout) :: self
        character(len=*), intent(in)    :: name
        integer(int64),   intent(in)    :: nbytes
        integer,          intent(in)    :: scaling
        call self%add_term(name, nbytes, scaling, .true.)
    end subroutine add_device

    subroutine add_term( self, name, nbytes, scaling, l_device )
        class(demand),    intent(inout) :: self
        character(len=*), intent(in)    :: name
        integer(int64),   intent(in)    :: nbytes
        integer,          intent(in)    :: scaling
        logical,          intent(in)    :: l_device
        character(len=NAME_LEN) :: nm
        nm = name
        self%names     = [self%names, nm]
        self%bytes     = [self%bytes, max(0_int64, nbytes)]
        self%scaling   = [self%scaling, scaling]
        self%on_device = [self%on_device, l_device]
        self%nterms    = self%nterms + 1
    end subroutine add_term

    !> the route's useful threads: at least nthr_min, gaining nothing past nthr_sat (0 when unknown)
    subroutine set_threads( self, nthr_min, nthr_sat )
        class(demand), intent(inout) :: self
        integer,       intent(in)    :: nthr_min, nthr_sat
        self%nthr_min = max(1, nthr_min)
        self%nthr_sat = max(0, nthr_sat)
    end subroutine set_threads

    function role_name( self ) result( role )
        class(demand), intent(in) :: self
        character(len=:), allocatable :: role
        role = ''
        if( allocated(self%role) ) role = self%role
    end function role_name

    !> the host bytes of a batch of nptcls particles at nthr threads
    integer(int64) function host_bytes( self, nptcls, nthr )
        class(demand), intent(in) :: self
        integer,       intent(in) :: nptcls, nthr
        host_bytes = sum_terms(self, .false., nptcls, nthr)
    end function host_bytes

    !> the device bytes of a batch of nptcls particles
    integer(int64) function device_bytes( self, nptcls )
        class(demand), intent(in) :: self
        integer,       intent(in) :: nptcls
        device_bytes = sum_terms(self, .true., nptcls, 1)
    end function device_bytes

    integer function nterms_held( self )
        class(demand), intent(in) :: self
        nterms_held = self%nterms
    end function nterms_held

    !> term i: its name, its bytes at a batch of nptcls and nthr threads, whether it is on the device
    subroutine term( self, i, nptcls, nthr, name, nbytes, l_device )
        class(demand),                 intent(in)  :: self
        integer,                       intent(in)  :: i, nptcls, nthr
        character(len=:), allocatable, intent(out) :: name
        integer(int64),                intent(out) :: nbytes
        logical,                       intent(out) :: l_device
        name     = trim(self%names(i))
        nbytes   = scaled(self%bytes(i), self%scaling(i), nptcls, nthr)
        l_device = self%on_device(i)
    end subroutine term

    !> the name of the term with the most bytes at a batch of nptcls and nthr threads; empty without terms
    function largest_term( self, nptcls, nthr ) result( name )
        class(demand), intent(in) :: self
        integer,       intent(in) :: nptcls, nthr
        character(len=:), allocatable :: name
        integer(int64) :: best, b
        integer        :: i
        name = ''
        best = -1_int64
        do i = 1, self%nterms
            b = scaled(self%bytes(i), self%scaling(i), nptcls, nthr)
            if( b > best )then
                best = b
                name = trim(self%names(i))
            endif
        end do
    end function largest_term

    integer function threads_min( self )
        class(demand), intent(in) :: self
        threads_min = self%nthr_min
    end function threads_min

    integer function threads_saturation( self )
        class(demand), intent(in) :: self
        threads_saturation = self%nthr_sat
    end function threads_saturation

    subroutine kill( self )
        class(demand), intent(inout) :: self
        if( allocated(self%role)      ) deallocate(self%role)
        if( allocated(self%names)     ) deallocate(self%names)
        if( allocated(self%bytes)     ) deallocate(self%bytes)
        if( allocated(self%scaling)   ) deallocate(self%scaling)
        if( allocated(self%on_device) ) deallocate(self%on_device)
        self%nterms   = 0
        self%nthr_min = 1
        self%nthr_sat = 0
        self%exists   = .false.
    end subroutine kill

    ! the sum of the host (l_device false) or device terms at a batch of nptcls and nthr threads
    integer(int64) function sum_terms( self, l_device, nptcls, nthr ) result( s )
        class(demand), intent(in) :: self
        logical,       intent(in) :: l_device
        integer,       intent(in) :: nptcls, nthr
        integer :: i
        s = 0_int64
        do i = 1, self%nterms
            if( self%on_device(i) .neqv. l_device ) cycle
            s = s + scaled(self%bytes(i), self%scaling(i), nptcls, nthr)
        end do
    end function sum_terms

    pure integer(int64) function scaled( nbytes, scaling, nptcls, nthr )
        integer(int64), intent(in) :: nbytes
        integer,        intent(in) :: scaling, nptcls, nthr
        select case(scaling)
            case(DEMAND_PER_PTCL)
                scaled = nbytes * int(max(0, nptcls), int64)
            case(DEMAND_PER_THREAD)
                scaled = nbytes * int(max(1, nthr), int64)
            case DEFAULT
                scaled = nbytes
        end select
    end function scaled

end module simple_resource_demand
