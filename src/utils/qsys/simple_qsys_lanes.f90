!@descr: the lanes a run's parts are submitted to: their number, their one team and the run's allocation record
! Plain data a planner fills, or the command line's layout (no record): the resident lanes start from it and the
! controller sends parts only to admitted lanes, each with the record. Every lane runs the run's one route with the
! same team. No lane is given CPUs of its own: the lanes start unmasked and the operating system spreads their
! threads, so that no lane runs on shared physical cores while another has cores to itself. What the record says
! is the planner's.
module simple_qsys_lanes
use simple_string, only: string
implicit none

public :: qsys_lanes
private

type :: qsys_lanes
    private
    type(string) :: record        ! the text of the run's allocation record, blank without one
    integer      :: nlanes    = 0
    integer      :: nadmitted = 0
    integer      :: nthr      = 1 ! threads of every lane's parts
    logical      :: exists    = .false.
  contains
    procedure :: new
    procedure :: set_admitted
    procedure :: lanes
    procedure :: admitted
    procedure :: threads
    procedure :: lane_record
    procedure :: kill
end type qsys_lanes

contains

    ! nlanes lanes of nthr threads, all admitted, each part sent with the text of the allocation record (blank: none)
    subroutine new( self, nlanes, nthr, record )
        class(qsys_lanes), intent(inout) :: self
        integer,           intent(in)    :: nlanes, nthr
        character(len=*),  intent(in)    :: record
        call self%kill
        self%nlanes    = max(0, nlanes)
        self%nadmitted = self%nlanes
        self%nthr      = max(1, nthr)
        self%record    = record
        self%exists    = .true.
    end subroutine new

    ! the lanes 1 to n take parts from now on; a lane past n finishes the part it holds
    subroutine set_admitted( self, n )
        class(qsys_lanes), intent(inout) :: self
        integer,           intent(in)    :: n
        self%nadmitted = max(0, min(n, self%nlanes))
    end subroutine set_admitted

    integer function lanes( self )
        class(qsys_lanes), intent(in) :: self
        lanes = self%nlanes
    end function lanes

    integer function admitted( self )
        class(qsys_lanes), intent(in) :: self
        admitted = self%nadmitted
    end function admitted

    ! the threads of every lane
    integer function threads( self )
        class(qsys_lanes), intent(in) :: self
        threads = self%nthr
    end function threads

    ! the text of the allocation record every lane's parts carry, blank without one
    function lane_record( self ) result( record )
        class(qsys_lanes), intent(in) :: self
        character(len=:), allocatable :: record
        record = ''
        if( self%record%is_allocated() ) record = self%record%to_char()
    end function lane_record

    subroutine kill( self )
        class(qsys_lanes), intent(inout) :: self
        call self%record%kill
        self%nlanes    = 0
        self%nadmitted = 0
        self%nthr      = 1
        self%exists    = .false.
    end subroutine kill

end module simple_qsys_lanes
