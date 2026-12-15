!@descr: the lanes a run's parts are submitted to: threads, cores and the text of each lane's allocation record
! Plain data a planner fills: the controller submits a part only to a free admitted lane, writes the lane's record
! beside the part's script and frees the lane when the part is done. What the record says is the planner's.
module simple_qsys_lanes
use simple_string, only: string
implicit none

public :: qsys_lanes
private

type :: qsys_lanes
    private
    type(string), allocatable :: labels(:)     ! a lane's kind, as the planner names it
    type(string), allocatable :: records(:)    ! the text of each lane's allocation record
    integer,      allocatable :: nthr(:)       ! threads of the lane's parts
    integer,      allocatable :: core_first(:) ! the lane's first core (0-based), -1 when not pinned
    integer,      allocatable :: ncores(:)
    integer,      allocatable :: holder(:)     ! the part running in the lane, 0 when free
    type(string)              :: stem          ! the records' file stem, set per iteration
    integer                   :: nlanes    = 0
    integer                   :: nadmitted = 0
    logical                   :: exists    = .false.
  contains
    procedure :: new
    procedure :: set_lane
    procedure :: set_admitted
    procedure :: set_record_stem
    procedure :: lanes
    procedure :: admitted
    procedure :: lane_threads
    procedure :: lane_cores
    procedure :: lane_label
    procedure :: lane_of
    procedure :: claim
    procedure :: release
    procedure :: record_fname
    procedure :: write_record
    procedure :: kill
end type qsys_lanes

contains

    !> nlanes free lanes, all admitted, none pinned
    subroutine new( self, nlanes )
        class(qsys_lanes), intent(inout) :: self
        integer,           intent(in)    :: nlanes
        call self%kill
        self%nlanes    = max(0, nlanes)
        self%nadmitted = self%nlanes
        allocate(self%labels(self%nlanes), self%records(self%nlanes))
        allocate(self%nthr(self%nlanes), source=1)
        allocate(self%core_first(self%nlanes), source=-1)
        allocate(self%ncores(self%nlanes), source=0)
        allocate(self%holder(self%nlanes), source=0)
        self%stem   = 'ALLOCATION'
        self%exists = .true.
    end subroutine new

    !> lane i: its label, threads, cores (first, count; first -1: not pinned) and the text of its record
    subroutine set_lane( self, i, label, nthr, core_first, ncores, record )
        class(qsys_lanes), intent(inout) :: self
        integer,           intent(in)    :: i, nthr, core_first, ncores
        character(len=*),  intent(in)    :: label, record
        self%labels(i)     = trim(label)
        self%nthr(i)       = max(1, nthr)
        self%core_first(i) = core_first
        self%ncores(i)     = max(0, ncores)
        self%records(i)    = record
    end subroutine set_lane

    !> the lanes 1 to n take parts from now on; a lane past n finishes the part it holds
    subroutine set_admitted( self, n )
        class(qsys_lanes), intent(inout) :: self
        integer,           intent(in)    :: n
        self%nadmitted = max(0, min(n, self%nlanes))
    end subroutine set_admitted

    !> the stem of the records' file names, such as one naming the iteration
    subroutine set_record_stem( self, stem )
        class(qsys_lanes), intent(inout) :: self
        character(len=*),  intent(in)    :: stem
        self%stem = trim(stem)
    end subroutine set_record_stem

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

    !> lane i's first core (-1: not pinned) and its count
    subroutine lane_cores( self, i, core_first, ncores )
        class(qsys_lanes), intent(in)  :: self
        integer,           intent(in)  :: i
        integer,           intent(out) :: core_first, ncores
        core_first = self%core_first(i)
        ncores     = self%ncores(i)
    end subroutine lane_cores

    function lane_label( self, i ) result( label )
        class(qsys_lanes), intent(in) :: self
        integer,           intent(in) :: i
        character(len=:), allocatable :: label
        label = self%labels(i)%to_char()
    end function lane_label

    !> the lane part holds, 0 when none
    integer function lane_of( self, part )
        class(qsys_lanes), intent(in) :: self
        integer,           intent(in) :: part
        integer :: i
        lane_of = 0
        do i = 1, self%nlanes
            if( self%holder(i) == part )then
                lane_of = i
                return
            endif
        end do
    end function lane_of

    !> the first free admitted lane, now held by part; 0 when every admitted lane is busy
    integer function claim( self, part )
        class(qsys_lanes), intent(inout) :: self
        integer,           intent(in)    :: part
        integer :: i
        claim = 0
        if( part < 1 ) return
        do i = 1, self%nadmitted
            if( self%holder(i) == 0 )then
                self%holder(i) = part
                claim = i
                return
            endif
        end do
    end function claim

    !> the lane part held is free again
    subroutine release( self, part )
        class(qsys_lanes), intent(inout) :: self
        integer,           intent(in)    :: part
        integer :: i
        do i = 1, self%nlanes
            if( self%holder(i) == part ) self%holder(i) = 0
        end do
    end subroutine release

    !> the file part's allocation record is written to, numbered in numlen digits
    function record_fname( self, part, numlen ) result( fname )
        use simple_string_utils, only: int2str_pad
        class(qsys_lanes), intent(in) :: self
        integer,           intent(in) :: part, numlen
        type(string) :: fname
        fname = self%stem%to_char()//'_PART'//int2str_pad(part, numlen)//'.txt'
    end function record_fname

    !> lane i's record for part, beside the part's script
    subroutine write_record( self, i, part, numlen )
        use simple_fileio, only: fopen, fclose
        class(qsys_lanes), intent(in) :: self
        integer,           intent(in) :: i, part, numlen
        type(string) :: fname
        integer      :: fnr
        fname = self%record_fname(part, numlen)
        call fopen(fnr, file=fname, status='replace', action='write')
        write(fnr,'(a,i0)') 'part: ', part
        write(fnr,'(a,i0)') 'lane: ', i
        write(fnr,'(a)')    self%records(i)%to_char()
        call fclose(fnr)
        call fname%kill
    end subroutine write_record

    subroutine kill( self )
        class(qsys_lanes), intent(inout) :: self
        if( allocated(self%labels)     ) deallocate(self%labels)
        if( allocated(self%records)    ) deallocate(self%records)
        if( allocated(self%nthr)       ) deallocate(self%nthr)
        if( allocated(self%core_first) ) deallocate(self%core_first)
        if( allocated(self%ncores)     ) deallocate(self%ncores)
        if( allocated(self%holder)     ) deallocate(self%holder)
        call self%stem%kill
        self%nlanes    = 0
        self%nadmitted = 0
        self%exists    = .false.
    end subroutine kill

end module simple_qsys_lanes
