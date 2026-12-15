!@descr: what crosses between SIMPLE and the GPU library in one pass: calls, bytes by kind, start-up seconds, memory
! A step with a GPU route counts on one of these and prints it in its bench record. The object stores and
! reports; it speaks to no library: the device that works for the pass records in it what it sent and fetched,
! its calls and the library's memory figures at its own steps. The pass's look at the node makes calls no device
! makes: the pass counts them here too, so that a pass on the CPU route can show that it made none.
module simple_gpu_traffic
use, intrinsic :: iso_fortran_env, only: int64, real64
implicit none

public :: gpu_traffic
public :: GPU_SENT_REFS, GPU_SENT_PTCLS, GPU_SENT_PAIRS, GPU_SENT_VARIATES, GPU_SENT_VOLUMES
public :: GPU_FETCHED_DENSE, GPU_FETCHED_JOINT_INPL_SCREEN, GPU_FETCHED_BANKS, GPU_FETCHED_VIEW_SUMS
public :: GPU_START_LOOK, GPU_START_DEVICE, GPU_START_REFS
private

! what is sent: reference terms, particle terms, candidate pairs, variates, the volumes a projection reads; what is
! fetched: dense and joint in-plane screen results, the banks a projection makes, the view cost's sums
integer,          parameter :: GPU_SENT_REFS = 1, GPU_SENT_PTCLS = 2, GPU_SENT_PAIRS = 3, GPU_SENT_VARIATES = 4
integer,          parameter :: GPU_SENT_VOLUMES = 5, NSENT = 5
integer,          parameter :: GPU_FETCHED_DENSE = 1, GPU_FETCHED_JOINT_INPL_SCREEN = 2, GPU_FETCHED_BANKS = 3
integer,          parameter :: GPU_FETCHED_VIEW_SUMS = 4, NFETCHED = 4
! a part's start-up on the GPU: the look at the node, the device's construction, the references' load
integer,          parameter :: GPU_START_LOOK = 1, GPU_START_DEVICE = 2, GPU_START_REFS = 3, NSTART = 3
character(len=*), parameter :: SENT_NAMES(NSENT)       = [character(len=15) :: 'reference terms', 'particle terms', 'candidate pairs', 'variates',&
    &'volumes']
character(len=*), parameter :: FETCHED_NAMES(NFETCHED) = [character(len=20) :: 'dense results', 'joint screen results', 'projected banks',&
    &'view cost sums']
character(len=*), parameter :: START_NAMES(NSTART) = [character(len=15) :: 'look at the GPU', 'device', 'references']

type :: gpu_traffic
    private
    integer(int64) :: ncalls            = 0_int64
    integer(int64) :: nlook             = 0_int64  !< the calls of the pass's look at the node
    integer(int64) :: sent(NSENT)       = 0_int64
    integer(int64) :: fetched(NFETCHED) = 0_int64
    real(real64)   :: startup(NSTART)   = 0._real64
    integer(int64) :: peak              = -1_int64 !< the largest peak of the library's memory a device noted (bytes); -1: none noted
    integer(int64) :: active            = -1_int64 !< the library's active memory as a device last noted it (bytes); -1: none noted
    integer(int64) :: cache             = -1_int64 !< the largest cache of freed buffers a device noted (bytes); -1: none noted
  contains
    procedure :: new
    procedure :: called
    procedure :: called_by_look
    procedure :: add_sent
    procedure :: add_fetched
    procedure :: add_startup
    procedure :: note_memory
    procedure :: calls
    procedure :: all_calls
    procedure :: bytes_sent
    procedure :: bytes_fetched
    procedure :: startup_seconds
    procedure :: peak_bytes
    procedure :: active_bytes
    procedure :: cache_bytes
    procedure :: write_bench
    procedure :: kill
end type gpu_traffic

contains

    subroutine new( self )
        class(gpu_traffic), intent(inout) :: self
        call self%kill
    end subroutine new

    !> n calls into the library, made by the one submitting thread
    subroutine called( self, n )
        class(gpu_traffic), intent(inout) :: self
        integer,            intent(in)    :: n
        self%ncalls = self%ncalls + int(n, int64)
    end subroutine called

    !> n calls into the library made by the pass's look at the node, before any device exists
    subroutine called_by_look( self, n )
        class(gpu_traffic), intent(inout) :: self
        integer,            intent(in)    :: n
        self%nlook = self%nlook + int(n, int64)
    end subroutine called_by_look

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

    !> The library's memory figures as the device reads them at one of its steps (bytes): of the peaks and of the
    !! cache sizes the largest is kept, the active figure replaces the one before. A negative figure was not read at
    !! this step and changes nothing
    subroutine note_memory( self, peak, active, cache )
        class(gpu_traffic),       intent(inout) :: self
        integer(int64),           intent(in)    :: peak, active
        integer(int64), optional, intent(in)    :: cache
        if( peak   >= 0_int64 ) self%peak   = max(self%peak, peak)
        if( active >= 0_int64 ) self%active = active
        if( present(cache) )then
            if( cache >= 0_int64 ) self%cache = max(self%cache, cache)
        endif
    end subroutine note_memory

    integer(int64) function calls( self )
        class(gpu_traffic), intent(in) :: self
        calls = self%ncalls
    end function calls

    !> the device's calls and the look's
    integer(int64) function all_calls( self )
        class(gpu_traffic), intent(in) :: self
        all_calls = self%ncalls + self%nlook
    end function all_calls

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

    !> the largest cache of freed buffers the library held when a device noted its memory (bytes); -1 when none did
    integer(int64) function cache_bytes( self )
        class(gpu_traffic), intent(in) :: self
        cache_bytes = self%cache
    end function cache_bytes

    !> the pass's lines of a bench record: its calls with its look's always, the rest when its device made any
    subroutine write_bench( self, fnr, label )
        class(gpu_traffic), intent(in) :: self
        integer,            intent(in) :: fnr
        character(len=*),   intent(in) :: label
        integer :: i
        write(fnr,'(a,i0)') key('GPU library calls (look and pass)'), self%ncalls + self%nlook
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
        write(fnr,'(a,i0)') key('GPU cache memory (bytes)'), self%cache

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
        self%nlook   = 0_int64
        self%sent    = 0_int64
        self%fetched = 0_int64
        self%startup = 0._real64
        self%peak    = -1_int64
        self%active  = -1_int64
        self%cache   = -1_int64
    end subroutine kill

end module simple_gpu_traffic
