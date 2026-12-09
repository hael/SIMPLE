!@descr: what crosses between SIMPLE and the GPU library in one pass: calls, bytes by kind, start-up seconds, memory
! A step with a GPU route counts on one of these and prints it in its bench record. The object stores and
! reports; it speaks to no library: the device that works for the pass records in it what it sent and fetched,
! its calls and the library's memory figures at its own steps. Beside the object a process-wide tally counts
! every call into the library, so that a run on the CPU route can show that it made none.
module simple_gpu_traffic
use, intrinsic :: iso_fortran_env, only: int64, real64
implicit none

public :: gpu_traffic, gpu_library_calls, tally_library_calls
public :: GPU_SENT_REFS, GPU_SENT_PTCLS, GPU_SENT_PAIRS, GPU_SENT_VARIATES, GPU_FETCHED_DENSE, GPU_FETCHED_SCREEN
public :: GPU_START_LOOK, GPU_START_DEVICE, GPU_START_REFS
private

! what is sent: reference terms, particle terms, pooled pairs, variates; what is fetched: dense and screen results
integer, parameter :: GPU_SENT_REFS = 1, GPU_SENT_PTCLS = 2, GPU_SENT_PAIRS = 3, GPU_SENT_VARIATES = 4, NSENT = 4
integer, parameter :: GPU_FETCHED_DENSE = 1, GPU_FETCHED_SCREEN = 2, NFETCHED = 2
! a part's start-up on the GPU: the look at the node, the device's construction, the references' load
integer,          parameter :: GPU_START_LOOK = 1, GPU_START_DEVICE = 2, GPU_START_REFS = 3, NSTART = 3
character(len=*), parameter :: SENT_NAMES(NSENT) = [character(len=15) :: 'reference terms', 'particle terms',&
    &'pooled pairs', 'variates']
character(len=*), parameter :: FETCHED_NAMES(NFETCHED) = [character(len=14) :: 'dense results', 'screen results']
character(len=*), parameter :: START_NAMES(NSTART)     = [character(len=15) :: 'look at the GPU', 'device', 'references']

! every call into the library by this process, whoever made it
integer(int64) :: process_calls = 0_int64

type :: gpu_traffic
    private
    integer(int64) :: ncalls            = 0_int64
    integer(int64) :: sent(NSENT)       = 0_int64
    integer(int64) :: fetched(NFETCHED) = 0_int64
    real(real64)   :: startup(NSTART)   = 0._real64
    integer(int64) :: peak              = -1_int64 !< the largest peak of the library's memory a device noted (bytes); -1: none noted
    integer(int64) :: active            = -1_int64 !< the library's active memory as a device last noted it (bytes); -1: none noted
  contains
    procedure :: new
    procedure :: called
    procedure :: add_sent
    procedure :: add_fetched
    procedure :: add_startup
    procedure :: note_memory
    procedure :: calls
    procedure :: bytes_sent
    procedure :: bytes_fetched
    procedure :: startup_seconds
    procedure :: peak_bytes
    procedure :: active_bytes
    procedure :: write_bench
    procedure :: kill
end type gpu_traffic

contains

    !> the calls into the library this process has made
    integer(int64) function gpu_library_calls()
        gpu_library_calls = process_calls
    end function gpu_library_calls

    !> n calls into the library that no traffic object counts (the look at the node)
    subroutine tally_library_calls( n )
        integer, intent(in) :: n
        process_calls = process_calls + int(n, int64)
    end subroutine tally_library_calls

    subroutine new( self )
        class(gpu_traffic), intent(inout) :: self
        call self%kill
    end subroutine new

    !> n calls into the library, made by the one submitting thread
    subroutine called( self, n )
        class(gpu_traffic), intent(inout) :: self
        integer,            intent(in)    :: n
        self%ncalls   = self%ncalls   + int(n, int64)
        process_calls = process_calls + int(n, int64)
    end subroutine called

    subroutine add_sent( self, kind, nbytes )
        class(gpu_traffic), intent(inout) :: self
        integer,            intent(in)    :: kind
        integer(int64),     intent(in)    :: nbytes
        self%sent(kind) = self%sent(kind) + nbytes
    end subroutine add_sent

    subroutine add_fetched( self, kind, nbytes )
        class(gpu_traffic), intent(inout) :: self
        integer,            intent(in)    :: kind
        integer(int64),     intent(in)    :: nbytes
        self%fetched(kind) = self%fetched(kind) + nbytes
    end subroutine add_fetched

    subroutine add_startup( self, step, seconds )
        class(gpu_traffic), intent(inout) :: self
        integer,            intent(in)    :: step
        real(real64),       intent(in)    :: seconds
        self%startup(step) = self%startup(step) + seconds
    end subroutine add_startup

    !> The library's memory figures as the device reads them at one of its steps (bytes): of the peaks the largest
    !! is kept, the active figure replaces the one before. A negative figure was not read at this step and changes
    !! nothing
    subroutine note_memory( self, peak, active )
        class(gpu_traffic), intent(inout) :: self
        integer(int64),     intent(in)    :: peak, active
        if( peak   >= 0_int64 ) self%peak   = max(self%peak, peak)
        if( active >= 0_int64 ) self%active = active
    end subroutine note_memory

    integer(int64) function calls( self )
        class(gpu_traffic), intent(in) :: self
        calls = self%ncalls
    end function calls

    integer(int64) function bytes_sent( self, kind )
        class(gpu_traffic), intent(in) :: self
        integer,            intent(in) :: kind
        bytes_sent = self%sent(kind)
    end function bytes_sent

    integer(int64) function bytes_fetched( self, kind )
        class(gpu_traffic), intent(in) :: self
        integer,            intent(in) :: kind
        bytes_fetched = self%fetched(kind)
    end function bytes_fetched

    real(real64) function startup_seconds( self, step )
        class(gpu_traffic), intent(in) :: self
        integer,            intent(in) :: step
        startup_seconds = self%startup(step)
    end function startup_seconds

    !> the largest peak of the library's memory a device noted in this pass (bytes); -1 when none was
    integer(int64) function peak_bytes( self )
        class(gpu_traffic), intent(in) :: self
        peak_bytes = self%peak
    end function peak_bytes

    !> the library's active memory as a device last noted it (bytes); -1 when none did
    integer(int64) function active_bytes( self )
        class(gpu_traffic), intent(in) :: self
        active_bytes = self%active
    end function active_bytes

    !> the pass's lines of a bench record: the process's calls always, the rest when this pass made any
    subroutine write_bench( self, fnr, label )
        class(gpu_traffic), intent(in) :: self
        integer,            intent(in) :: fnr
        character(len=*),   intent(in) :: label
        integer :: i
        write(fnr,'(a,i0)') key('GPU library calls (process)'), process_calls
        if( self%ncalls < 1 ) return
        write(fnr,'(a,i0)') key('GPU library calls (pass)'), self%ncalls
        do i = 1, NSTART
            write(fnr,'(a,f0.4)') key('GPU start-up, '//trim(START_NAMES(i))//' (s)'), self%startup(i)
        end do
        do i = 1, NSENT
            write(fnr,'(a,i0)') key('GPU bytes sent, '//trim(SENT_NAMES(i))), self%sent(i)
        end do
        do i = 1, NFETCHED
            write(fnr,'(a,i0)') key('GPU bytes fetched, '//trim(FETCHED_NAMES(i))), self%fetched(i)
        end do
        write(fnr,'(a,i0)') key('GPU peak memory (bytes)'), self%peak
        write(fnr,'(a,i0)') key('GPU active memory (bytes)'), self%active

    contains

        function key( name ) result( k )
            character(len=*), intent(in) :: name
            character(len=:), allocatable :: k
            k = label//' '//name
            if( len(k) < 42 ) k = k//repeat(' ', 42 - len(k))
            k = k//': '
        end function key

    end subroutine write_bench

    subroutine kill( self )
        class(gpu_traffic), intent(inout) :: self
        self%ncalls  = 0_int64
        self%sent    = 0_int64
        self%fetched = 0_int64
        self%startup = 0._real64
        self%peak    = -1_int64
        self%active  = -1_int64
    end subroutine kill

end module simple_gpu_traffic
