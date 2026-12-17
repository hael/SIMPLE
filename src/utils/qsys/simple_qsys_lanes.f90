!@descr: the lanes a run's parts are submitted to: threads, kind and the text of each lane's allocation record
! Plain data a planner fills, or the command line's even layout (new_even): the resident lanes start from it and the
! controller sends parts only to admitted lanes, each with its lane's record. No lane is given CPUs of its own: the
! lanes start unmasked and the operating system spreads their threads, so that no lane runs on shared physical cores
! while another has cores to itself. What the record says is the planner's.
module simple_qsys_lanes
use simple_string, only: string
implicit none

public :: qsys_lanes
private

type :: qsys_lanes
    private
    type(string), allocatable :: labels(:)  ! a lane's kind, as the planner names it
    type(string), allocatable :: records(:) ! the text of each lane's allocation record
    integer,      allocatable :: nthr(:)    ! threads of the lane's parts
    integer                   :: nlanes    = 0
    integer                   :: nadmitted = 0
    logical                   :: exists    = .false.
  contains
    procedure :: new
    procedure :: new_even
    procedure :: set_lane
    procedure :: set_admitted
    procedure :: lanes
    procedure :: admitted
    procedure :: lane_threads
    procedure :: lane_label
    procedure :: lane_record
    procedure :: kill
end type qsys_lanes

contains

    !> nlanes lanes, all admitted
    subroutine new( self, nlanes )
        class(qsys_lanes), intent(inout) :: self
        integer,           intent(in)    :: nlanes
        call self%kill
        self%nlanes    = max(0, nlanes)
        self%nadmitted = self%nlanes
        allocate(self%labels(self%nlanes), self%records(self%nlanes))
        allocate(self%nthr(self%nlanes), source=1)
        self%exists = .true.
    end subroutine new

    !> nlanes lanes of nthr threads and kind label ('gpu', 'cpu' or blank); no allocation records
    subroutine new_even( self, nlanes, nthr, label )
        class(qsys_lanes), intent(inout) :: self
        integer,           intent(in)    :: nlanes, nthr
        character(len=*),  intent(in)    :: label
        integer :: i
        call self%new(nlanes)
        do i = 1, self%nlanes
            call self%set_lane(i, label, nthr, '')
        end do
    end subroutine new_even

    !> lane i: its label, threads and the text of its record
    subroutine set_lane( self, i, label, nthr, record )
        class(qsys_lanes), intent(inout) :: self
        integer,           intent(in)    :: i, nthr
        character(len=*),  intent(in)    :: label, record
        self%labels(i)  = trim(label)
        self%nthr(i)    = max(1, nthr)
        self%records(i) = record
    end subroutine set_lane

    !> the lanes 1 to n take parts from now on; a lane past n finishes the part it holds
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

    integer function lane_threads( self, i )
        class(qsys_lanes), intent(in) :: self
        integer,           intent(in) :: i
        lane_threads = self%nthr(i)
    end function lane_threads

    function lane_label( self, i ) result( label )
        class(qsys_lanes), intent(in) :: self
        integer,           intent(in) :: i
        character(len=:), allocatable :: label
        label = self%labels(i)%to_char()
    end function lane_label

    !> the text of lane i's allocation record, blank without one
    function lane_record( self, i ) result( record )
        class(qsys_lanes), intent(in) :: self
        integer,           intent(in) :: i
        character(len=:), allocatable :: record
        record = ''
        if( self%records(i)%is_allocated() ) record = self%records(i)%to_char()
    end function lane_record

    subroutine kill( self )
        class(qsys_lanes), intent(inout) :: self
        if( allocated(self%labels)  ) deallocate(self%labels)
        if( allocated(self%records) ) deallocate(self%records)
        if( allocated(self%nthr)    ) deallocate(self%nthr)
        self%nlanes    = 0
        self%nadmitted = 0
        self%exists    = .false.
    end subroutine kill

end module simple_qsys_lanes
