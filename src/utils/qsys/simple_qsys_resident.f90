!@descr: the master's pool of resident lanes: their start, one part at a time to each, DONE or failure, their stop
! A lane is a process started with its own two pipes and tracked from its spawn. dispatch sends an idle lane one JOB;
! wait_event returns the next accepted DONE or the failure of a lane (an end, a broken or malformed frame), after
! draining whatever complete frames came before it. A DONE counts once, for the pass and part the lane runs; any
! other is rejected. terminate sends SIGTERM to every lane and SIGKILL after a grace; kill stops idle lanes in order.
module simple_qsys_resident
use, intrinsic :: iso_c_binding,   only: c_int, c_short
use, intrinsic :: iso_fortran_env, only: int64
use unix,                          only: c_close, c_kill, c_getpid, c_usleep, SIGTERM, SIGKILL
use simple_string,                 only: string
use simple_string_utils,           only: int2str
use simple_defs_qsys,              only: RESIDENT_MAX_FRAME_BYTES, RESIDENT_TERM_GRACE_MS, RESIDENT_READY_TIMEOUT_MS,&
    &RESIDENT_SEND_TIMEOUT_MS, RESIDENT_FRAME_READY, RESIDENT_FRAME_DONE, RESIDENT_MAX_LOG_CHARS, RESIDENT_MAX_ALLOC_CHARS
use simple_framed_pipe,            only: framed_pipe, FRAME_OK, FRAME_NONE, FRAME_EOF, FRAME_TRUNCATED, FRAME_BAD_LENGTH,&
    &SEND_OK, SEND_CLOSED
use simple_qsys_resident_frame,    only: qsys_resident_frame, DECODE_OK
use simple_ipc_tcp_socket_helpers, only: c_pollfd, poll_fds, POLLIN, POLLHUP, POLLERR, POLLNVAL
use simple_syslib,                 only: pipe_cloexec, fd_set_nonblock, spawn_lane, reap_child, monotonic_ns
implicit none

public :: qsys_resident, RESIDENT_EVENT_NONE, RESIDENT_EVENT_DONE, RESIDENT_EVENT_FAILED
public :: run_all_qsys_resident_tests, run_qsys_resident_process_cases, is_resident_fixture_lane, serve_resident_fixture_lane
private

integer, parameter :: RESIDENT_EVENT_NONE = 0, RESIDENT_EVENT_DONE = 1, RESIDENT_EVENT_FAILED = 2
integer, parameter :: SLOT_NONE = 0, SLOT_STARTING = 1, SLOT_IDLE = 2, SLOT_BUSY = 3, SLOT_FAILED = 4, SLOT_GONE = 5
integer, parameter :: REAP_SLICE_US = 10000 ! between two looks at lanes that are ending

!> one lane: its process, the master's ends of its pipes and what it runs
type :: resident_slot
    integer                       :: pid        = -1
    integer                       :: fd_to      = -1      !< the master writes JOB and STOP here
    integer                       :: fd_from    = -1      !< the master reads READY and DONE here
    integer                       :: state      = SLOT_NONE
    integer                       :: part       = 0       !< the part it runs
    integer(int64)                :: pass_id    = 0_int64 !< the pass of that part
    integer                       :: exit_state = 0       !< once reaped: 1 exited with exit_code, 2 killed by signal exit_code
    integer                       :: exit_code  = 0
    logical                       :: l_reaped   = .false.
    type(framed_pipe)             :: chan
    character(len=:), allocatable :: log                  !< the log of the part it runs
    character(len=:), allocatable :: kind                 !< 'gpu', 'cpu' (its parts take the CPU route) or blank
end type resident_slot

!> a DONE accepted or a lane failed, waiting to be returned by wait_event
type :: resident_event
    integer                   :: kind = RESIDENT_EVENT_NONE
    integer                   :: lane = 0
    type(qsys_resident_frame) :: done
end type resident_event

type :: qsys_resident
    private
    type(resident_slot),  allocatable :: slots(:)
    type(resident_event), allocatable :: events(:)
    type(string),         allocatable :: argv(:)
    integer,              allocatable :: lane_nthr(:)
    integer(int64)                    :: npasses   = 0_int64
    integer                           :: nrejected = 0
    character(len=:),     allocatable :: failure
    logical                           :: existence = .false.
  contains
    procedure          :: new
    procedure          :: get_nlanes
    procedure          :: get_lane_pid
    procedure          :: get_lane_nthr
    procedure          :: get_lane_kind
    procedure          :: get_lane_route
    procedure          :: is_idle
    procedure          :: get_nbusy
    procedure          :: next_pass_id
    procedure          :: dispatch
    procedure          :: wait_event
    procedure          :: get_failure
    procedure          :: get_nrejected
    procedure          :: get_lane_exit
    procedure          :: terminate
    procedure          :: stop
    procedure          :: kill => kill_pool
    procedure, private :: spawn_slot
    procedure, private :: await_ready
    procedure, private :: drain
    procedure, private :: fail_slot
    procedure, private :: push_event
    procedure, private :: reap_all
    procedure, private :: check_alive
    procedure, private :: close_slot
end type qsys_resident

interface
    !> unit tests on in-process pipes: frames, DONE validation, the bounds of a command, repeated stops
    module subroutine run_all_qsys_resident_tests()
    end subroutine run_all_qsys_resident_tests
    !> the process cases under a supervisor: dispatch on completion, lanes and masters that die, protocol edges
    module subroutine run_qsys_resident_process_cases()
    end subroutine run_qsys_resident_process_cases
    !> whether this process was started as a test fixture lane ('--resident' on its command line)
    module logical function is_resident_fixture_lane()
    end function is_resident_fixture_lane
    !> serves as the process cases' fixture lane (control directory ctl_dir) and returns its exit status
    module integer function serve_resident_fixture_lane( ctl_dir )
        character(len=*), intent(in) :: ctl_dir
    end function serve_resident_fixture_lane
end interface

contains

    !> starts nlanes lanes running argv with '--resident <lane> <this pid>' appended, unmasked, each of its lane_kinds
    !! ('gpu', 'cpu' or blank), and waits for their READY; ok is .false. (every lane stopped, the reason in
    !! get_failure) when one could not start or announce itself
    subroutine new( self, argv, nlanes, ok, lane_nthr, ready_timeout_ms, lane_kinds )
        class(qsys_resident),    intent(inout) :: self
        class(string),           intent(in)    :: argv(:)
        integer,                 intent(in)    :: nlanes
        logical,                 intent(out)   :: ok
        integer,       optional, intent(in)    :: lane_nthr(:)
        integer,       optional, intent(in)    :: ready_timeout_ms
        class(string), optional, intent(in)    :: lane_kinds(:)
        integer :: i, timeout_ms
        call self%kill()
        ok = .false.
        allocate(self%slots(nlanes), self%events(0), self%lane_nthr(nlanes))
        allocate(self%argv(size(argv)))
        do i = 1, size(argv)
            self%argv(i) = argv(i)
        enddo
        self%lane_nthr = 0
        if( present(lane_nthr) ) self%lane_nthr = lane_nthr(1:nlanes)
        do i = 1, nlanes
            self%slots(i)%kind = ''
            if( present(lane_kinds) ) self%slots(i)%kind = trim(lane_kinds(i)%to_char())
        enddo
        self%failure   = ''
        self%existence = .true.
        if( nlanes < 1 .or. size(argv) < 1 )then
            self%failure = 'a pool needs a program and at least one lane'
            return
        endif
        do i = 1, nlanes
            if( .not. self%spawn_slot(i) )then
                call self%terminate()
                return
            endif
        enddo
        timeout_ms = RESIDENT_READY_TIMEOUT_MS
        if( present(ready_timeout_ms) ) timeout_ms = ready_timeout_ms
        ok = self%await_ready(timeout_ms)
        if( .not. ok ) call self%terminate()
    end subroutine new

    integer function get_nlanes( self )
        class(qsys_resident), intent(in) :: self
        get_nlanes = 0
        if( allocated(self%slots) ) get_nlanes = size(self%slots)
    end function get_nlanes

    integer function get_lane_pid( self, ilane )
        class(qsys_resident), intent(in) :: self
        integer,              intent(in) :: ilane
        get_lane_pid = self%slots(ilane)%pid
    end function get_lane_pid

    !> the threads of lane ilane's parts, 0 where the job description decides
    integer function get_lane_nthr( self, ilane )
        class(qsys_resident), intent(in) :: self
        integer,              intent(in) :: ilane
        get_lane_nthr = self%lane_nthr(ilane)
    end function get_lane_nthr

    !> lane ilane's kind: 'gpu', 'cpu' or blank (its parts as described)
    function get_lane_kind( self, ilane ) result( kind )
        class(qsys_resident), intent(in) :: self
        integer,              intent(in) :: ilane
        character(len=:), allocatable :: kind
        kind = self%slots(ilane)%kind
    end function get_lane_kind

    !> the GPU route of lane ilane's parts: 'no' on a CPU lane, which never speaks to the GPU library; blank (as
    !! described) otherwise
    function get_lane_route( self, ilane ) result( route )
        class(qsys_resident), intent(in) :: self
        integer,              intent(in) :: ilane
        character(len=:), allocatable :: route
        route = ''
        if( self%slots(ilane)%kind == 'cpu' ) route = 'no'
    end function get_lane_route

    logical function is_idle( self, ilane )
        class(qsys_resident), intent(in) :: self
        integer,              intent(in) :: ilane
        is_idle = self%slots(ilane)%state == SLOT_IDLE
    end function is_idle

    !> the lanes running a part
    integer function get_nbusy( self )
        class(qsys_resident), intent(in) :: self
        get_nbusy = 0
        if( allocated(self%slots) ) get_nbusy = count(self%slots(:)%state == SLOT_BUSY)
    end function get_nbusy

    !> a fresh identity for one scheduling call
    integer(int64) function next_pass_id( self )
        class(qsys_resident), intent(inout) :: self
        self%npasses = self%npasses + 1_int64
        next_pass_id = self%npasses
    end function next_pass_id

    !> sends idle lane ilane the part's JOB, with its allocation record as text when given; .false. (the reason in
    !! get_failure) when the command does not fit the private parser, the frame does not fit a frame, or the lane
    !! cannot be written to (it is then failed)
    logical function dispatch( self, ilane, pass_id, part, log, command, seed_present, seed, alloc ) result( ok )
        class(qsys_resident),       intent(inout) :: self
        integer,                    intent(in)    :: ilane, part
        integer(int64),             intent(in)    :: pass_id, seed
        character(len=*),           intent(in)    :: log, command
        logical,                    intent(in)    :: seed_present
        character(len=*), optional, intent(in)    :: alloc
        type(qsys_resident_frame) :: job
        character(len=:), allocatable :: payload, record
        integer :: status
        ok = .false.
        if( self%slots(ilane)%state /= SLOT_IDLE )then
            ! a lane that failed keeps the reason it failed for
            if( self%slots(ilane)%state == SLOT_BUSY ) self%failure = 'lane '//int2str(ilane)//' is busy; part '//&
                &int2str(part)//' was not sent'
            return
        endif
        if( len(log) > RESIDENT_MAX_LOG_CHARS )then
            self%failure = 'the log path of part '//int2str(part)//' is too long; it was not sent'
            return
        endif
        record = ''
        if( present(alloc) ) record = alloc
        if( len(record) > RESIDENT_MAX_ALLOC_CHARS )then
            self%failure = 'the allocation record of part '//int2str(part)//' is too long; it was not sent'
            return
        endif
        call job%new_job(pass_id, part, seed_present, seed, log, record, command)
        if( .not. job%command_fits() )then
            self%failure = 'the command of part '//int2str(part)//' does not fit the private parser; it was not sent'
            return
        endif
        payload = job%encode()
        if( len(payload) > RESIDENT_MAX_FRAME_BYTES )then
            self%failure = 'the JOB of part '//int2str(part)//' exceeds a frame; it was not sent'
            return
        endif
        status = self%slots(ilane)%chan%send_frame(payload)
        if( status /= SEND_OK )then
            if( status == SEND_CLOSED )then
                call self%fail_slot(ilane, 'is gone (its JOB pipe has no reader) and could not take part '//int2str(part))
            else
                call self%fail_slot(ilane, 'could not be sent part '//int2str(part))
            endif
            return
        endif
        self%slots(ilane)%state   = SLOT_BUSY
        self%slots(ilane)%part    = part
        self%slots(ilane)%pass_id = pass_id
        self%slots(ilane)%log     = log
        ok = .true.
    end function dispatch

    !> the next accepted DONE (kind RESIDENT_EVENT_DONE, its lane and frame) or failed lane (RESIDENT_EVENT_FAILED,
    !! the reason in get_failure), waiting at most timeout_ms (-1: until one comes); RESIDENT_EVENT_NONE on time-out
    subroutine wait_event( self, timeout_ms, kind, ilane, done )
        class(qsys_resident),      intent(inout) :: self
        integer,                   intent(in)    :: timeout_ms
        integer,                   intent(out)   :: kind, ilane
        type(qsys_resident_frame), intent(inout) :: done
        type(c_pollfd), allocatable :: fds(:)
        integer,        allocatable :: map(:)
        integer :: i, n, nready
        kind  = RESIDENT_EVENT_NONE
        ilane = 0
        if( .not. self%existence ) return
        if( size(self%events) == 0 )then
            allocate(fds(size(self%slots)), map(size(self%slots)))
            n = 0
            do i = 1, size(self%slots)
                if( self%slots(i)%state /= SLOT_IDLE .and. self%slots(i)%state /= SLOT_BUSY ) cycle
                n = n + 1
                fds(n)%fd = int(self%slots(i)%fd_from, c_int)
                map(n)    = i
            enddo
            if( n == 0 ) return
            call poll_fds(fds, n, timeout_ms, nready)
            do i = 1, n
                if( iand(fds(i)%revents, ior(ior(POLLIN, POLLHUP), ior(POLLERR, POLLNVAL))) /= 0_c_short )then
                    call self%drain(map(i))
                endif
            enddo
            ! a lane that ended while another process still holds its pipe sends no end of file
            if( size(self%events) == 0 ) call self%check_alive()
        endif
        if( size(self%events) == 0 ) return
        kind  = self%events(1)%kind
        ilane = self%events(1)%lane
        done  = self%events(1)%done
        self%events = self%events(2:)
    end subroutine wait_event

    !> what made the last start, dispatch or lane fail
    function get_failure( self ) result( failure )
        class(qsys_resident), intent(in) :: self
        character(len=:), allocatable :: failure
        failure = ''
        if( allocated(self%failure) ) failure = self%failure
    end function get_failure

    !> DONE frames that matched no outstanding part
    integer function get_nrejected( self )
        class(qsys_resident), intent(in) :: self
        get_nrejected = self%nrejected
    end function get_nrejected

    !> once lane ilane was reaped: state 1 (exited with code) or 2 (killed by signal code); state 0 before
    subroutine get_lane_exit( self, ilane, state, code )
        class(qsys_resident), intent(in)  :: self
        integer,              intent(in)  :: ilane
        integer,              intent(out) :: state, code
        state = self%slots(ilane)%exit_state
        code  = self%slots(ilane)%exit_code
    end subroutine get_lane_exit

    !> stops every lane now: SIGTERM, SIGKILL to those alive after the grace, all reaped and their pipes closed
    subroutine terminate( self )
        class(qsys_resident), intent(inout) :: self
        integer :: i, rc
        if( .not. allocated(self%slots) ) return
        do i = 1, size(self%slots)
            if( self%slots(i)%pid > 0 .and. .not. self%slots(i)%l_reaped ) rc = c_kill(self%slots(i)%pid, SIGTERM)
        enddo
        call self%reap_all(RESIDENT_TERM_GRACE_MS)
        do i = 1, size(self%slots)
            call self%close_slot(i)
        enddo
    end subroutine terminate

    !> the orderly end: STOP to every idle lane, every JOB pipe closed (an end of file for a lane that missed STOP),
    !! the grace to exit, then terminate for any left; the lanes' exit states stay readable until kill
    subroutine stop( self )
        class(qsys_resident), intent(inout) :: self
        type(qsys_resident_frame) :: stop_frame
        integer                   :: i, status, rc
        if( .not. allocated(self%slots) ) return
        call stop_frame%new_stop()
        do i = 1, size(self%slots)
            if( self%slots(i)%state == SLOT_IDLE ) status = self%slots(i)%chan%send_frame(stop_frame%encode())
            if( self%slots(i)%fd_to >= 0 ) rc = c_close(int(self%slots(i)%fd_to, c_int))
            self%slots(i)%fd_to = -1
        enddo
        call stop_frame%kill()
        call self%reap_all(RESIDENT_TERM_GRACE_MS, l_kill=.false.)
        call self%terminate()
    end subroutine stop

    !> stop, then the pool's state released; harmless when repeated or after a failure
    subroutine kill_pool( self )
        class(qsys_resident), intent(inout) :: self
        call self%stop()
        if( allocated(self%slots)     ) deallocate(self%slots)
        if( allocated(self%events)    ) deallocate(self%events)
        if( allocated(self%argv)      ) deallocate(self%argv)
        if( allocated(self%lane_nthr) ) deallocate(self%lane_nthr)
        if( allocated(self%failure)   ) deallocate(self%failure)
        self%npasses   = 0_int64
        self%nrejected = 0
        self%existence = .false.
    end subroutine kill_pool

    ! starts lane ilane: two pipes that close on exec, the lane's ends given as its descriptors 3 and 4 and closed
    ! here, the master's ends non-blocking; the pid is kept from the spawn on
    logical function spawn_slot( self, ilane ) result( ok )
        class(qsys_resident), intent(inout) :: self
        integer,              intent(in)    :: ilane
        type(string), allocatable :: full(:)
        integer(c_int) :: to_lane(2), from_lane(2), rc
        integer        :: n, pid
        ok = .false.
        rc = pipe_cloexec(to_lane)
        if( rc /= 0 )then
            self%failure = 'no pipe for lane '//int2str(ilane)//' (errno '//int2str(-int(rc))//')'
            return
        endif
        rc = pipe_cloexec(from_lane)
        if( rc /= 0 )then
            rc = c_close(to_lane(1))
            rc = c_close(to_lane(2))
            self%failure = 'no pipe for lane '//int2str(ilane)
            return
        endif
        n = size(self%argv)
        allocate(full(n + 3))
        full(1:n) = self%argv
        full(n+1) = '--resident'
        full(n+2) = int2str(ilane)
        full(n+3) = int2str(int(c_getpid()))
        pid = spawn_lane(full, int(to_lane(1)), int(from_lane(2)))
        rc  = c_close(to_lane(1))
        rc  = c_close(from_lane(2))
        if( pid <= 0 )then
            rc = c_close(to_lane(2))
            rc = c_close(from_lane(1))
            self%failure = 'lane '//int2str(ilane)//' could not be started: '//self%argv(1)%to_char()//' (errno '//&
                &int2str(-pid)//')'
            return
        endif
        self%slots(ilane)%pid     = pid
        self%slots(ilane)%fd_to   = int(to_lane(2))
        self%slots(ilane)%fd_from = int(from_lane(1))
        self%slots(ilane)%state   = SLOT_STARTING
        rc = fd_set_nonblock(to_lane(2),   1_c_int)
        rc = fd_set_nonblock(from_lane(1), 1_c_int)
        call self%slots(ilane)%chan%new(int(from_lane(1)), int(to_lane(2)), RESIDENT_MAX_FRAME_BYTES, no_sigpipe=.true.)
        call self%slots(ilane)%chan%limit_partial_frames(RESIDENT_SEND_TIMEOUT_MS / 10)
        ok = .true.
    end function spawn_slot

    ! every starting lane's READY (its lane number and its pid) within timeout_ms
    logical function await_ready( self, timeout_ms ) result( ok )
        class(qsys_resident), intent(inout) :: self
        integer,              intent(in)    :: timeout_ms
        type(qsys_resident_frame) :: ready
        type(c_pollfd),   allocatable :: fds(:)
        integer,          allocatable :: map(:)
        character(len=:), allocatable :: payload
        integer(int64) :: t_end
        integer        :: i, n, nready, status, left_ms
        ok    = .false.
        t_end = monotonic_ns() + int(timeout_ms, int64) * 1000000_int64
        allocate(fds(size(self%slots)), map(size(self%slots)))
        do
            n = 0
            do i = 1, size(self%slots)
                if( self%slots(i)%state /= SLOT_STARTING ) cycle
                n = n + 1
                fds(n)%fd = int(self%slots(i)%fd_from, c_int)
                map(n)    = i
            enddo
            if( n == 0 )then
                ok = .true.
                return
            endif
            left_ms = int((t_end - monotonic_ns()) / 1000000_int64)
            if( left_ms <= 0 )then
                self%failure = 'lane '//int2str(map(1))//' (pid '//int2str(self%slots(map(1))%pid)//') sent no READY within '//&
                    &int2str(timeout_ms / 1000)//' s'
                return
            endif
            call poll_fds(fds, n, left_ms, nready)
            do i = 1, n
                if( fds(i)%revents == 0_c_short ) cycle
                status = self%slots(map(i))%chan%receive_frame(payload)
                if( status == FRAME_NONE ) cycle
                if( status /= FRAME_OK )then
                    self%failure = 'lane '//int2str(map(i))//' (pid '//int2str(self%slots(map(i))%pid)//') ended before READY'
                    return
                endif
                if( ready%decode(payload) /= DECODE_OK )then
                    self%failure = 'lane '//int2str(map(i))//' sent a malformed frame for READY'
                    return
                endif
                if( ready%get_kind() /= RESIDENT_FRAME_READY .or. ready%get_lane() /= map(i) .or.&
                    &ready%get_pid() /= self%slots(map(i))%pid )then
                    self%failure = 'lane '//int2str(map(i))//' announced itself as another'
                    return
                endif
                self%slots(map(i))%state = SLOT_IDLE
            enddo
        enddo
    end function await_ready

    ! every complete frame lane ilane has sent, then the end or breakage of its channel
    subroutine drain( self, ilane )
        class(qsys_resident), intent(inout) :: self
        integer,              intent(in)    :: ilane
        type(qsys_resident_frame) :: frame
        character(len=:), allocatable :: payload
        integer :: status
        do
            if( self%slots(ilane)%state /= SLOT_IDLE .and. self%slots(ilane)%state /= SLOT_BUSY ) return
            status = self%slots(ilane)%chan%receive_frame(payload)
            select case( status )
                case( FRAME_NONE )
                    return
                case( FRAME_OK )
                    if( frame%decode(payload) /= DECODE_OK )then
                        call self%fail_slot(ilane, 'sent a malformed frame')
                        return
                    endif
                    if( frame%get_kind() /= RESIDENT_FRAME_DONE )then
                        call self%fail_slot(ilane, 'sent a frame other than DONE')
                        return
                    endif
                    if( self%slots(ilane)%state == SLOT_BUSY .and. frame%get_pass_id() == self%slots(ilane)%pass_id&
                        &.and. frame%get_part() == self%slots(ilane)%part )then
                        self%slots(ilane)%state = SLOT_IDLE
                        call self%push_event(RESIDENT_EVENT_DONE, ilane, frame)
                    else
                        ! a duplicate, another part's or an earlier pass's: it completes nothing
                        self%nrejected = self%nrejected + 1
                    endif
                case( FRAME_EOF )
                    if( self%slots(ilane)%state == SLOT_BUSY )then
                        call self%fail_slot(ilane, 'ended while running part '//int2str(self%slots(ilane)%part))
                    else
                        call self%fail_slot(ilane, 'ended while idle')
                    endif
                    return
                case( FRAME_TRUNCATED )
                    call self%fail_slot(ilane, 'ended in the middle of a frame')
                    return
                case( FRAME_BAD_LENGTH )
                    call self%fail_slot(ilane, 'sent a frame of a bad length')
                    return
                case DEFAULT
                    call self%fail_slot(ilane, 'could not be read')
                    return
            end select
        enddo
    end subroutine drain

    ! lane ilane can no longer be used: why, with its pid, part and log, and a failure event
    subroutine fail_slot( self, ilane, why )
        class(qsys_resident), intent(inout) :: self
        integer,              intent(in)    :: ilane
        character(len=*),     intent(in)    :: why
        type(qsys_resident_frame) :: none
        self%failure = 'lane '//int2str(ilane)//' (pid '//int2str(self%slots(ilane)%pid)//') '//why
        if( self%slots(ilane)%state == SLOT_BUSY )then
            self%failure = self%failure//' (part '//int2str(self%slots(ilane)%part)
            if( allocated(self%slots(ilane)%log) ) self%failure = self%failure//', log '//self%slots(ilane)%log
            self%failure = self%failure//')'
        endif
        self%slots(ilane)%state = SLOT_FAILED
        call self%push_event(RESIDENT_EVENT_FAILED, ilane, none)
    end subroutine fail_slot

    subroutine push_event( self, kind, ilane, frame )
        class(qsys_resident),      intent(inout) :: self
        integer,                   intent(in)    :: kind, ilane
        type(qsys_resident_frame), intent(in)    :: frame
        type(resident_event), allocatable :: grown(:)
        integer :: n
        n = size(self%events)
        allocate(grown(n + 1))
        if( n > 0 ) grown(1:n) = self%events
        grown(n+1)%kind = kind
        grown(n+1)%lane = ilane
        grown(n+1)%done = frame
        call move_alloc(grown, self%events)
    end subroutine push_event

    ! reaps every lane that ends within grace_ms, then (unless l_kill is .false.) SIGKILLs and reaps the rest
    subroutine reap_all( self, grace_ms, l_kill )
        class(qsys_resident), intent(inout) :: self
        integer,              intent(in)    :: grace_ms
        logical, optional,    intent(in)    :: l_kill
        integer(int64) :: t_end
        integer(c_int) :: state, code, rc
        integer        :: i, nleft
        t_end = monotonic_ns() + int(grace_ms, int64) * 1000000_int64
        do
            nleft = 0
            do i = 1, size(self%slots)
                if( self%slots(i)%pid <= 0 .or. self%slots(i)%l_reaped ) cycle
                rc = reap_child(int(self%slots(i)%pid, c_int), 1_c_int, state, code)
                if( rc > 0 .or. rc < 0 )then
                    ! ended, or no child of this process any more
                    self%slots(i)%l_reaped   = .true.
                    self%slots(i)%exit_state = int(state)
                    self%slots(i)%exit_code  = int(code)
                    self%slots(i)%state      = SLOT_GONE
                else
                    nleft = nleft + 1
                endif
            enddo
            if( nleft == 0 ) return
            if( monotonic_ns() > t_end ) exit
            rc = c_usleep(REAP_SLICE_US)
        enddo
        if( present(l_kill) )then
            if( .not. l_kill ) return
        endif
        do i = 1, size(self%slots)
            if( self%slots(i)%pid <= 0 .or. self%slots(i)%l_reaped ) cycle
            rc = c_kill(self%slots(i)%pid, SIGKILL)
            rc = reap_child(int(self%slots(i)%pid, c_int), 0_c_int, state, code)
            self%slots(i)%l_reaped   = .true.
            self%slots(i)%exit_state = int(state)
            self%slots(i)%exit_code  = int(code)
            self%slots(i)%state      = SLOT_GONE
        enddo
    end subroutine reap_all

    ! fails every idle or busy lane whose process has ended, or is no longer a child of this process
    subroutine check_alive( self )
        class(qsys_resident), intent(inout) :: self
        integer(c_int) :: state, code, rc
        integer        :: i
        do i = 1, size(self%slots)
            if( self%slots(i)%state /= SLOT_IDLE .and. self%slots(i)%state /= SLOT_BUSY ) cycle
            if( self%slots(i)%pid <= 0 .or. self%slots(i)%l_reaped ) cycle
            rc = reap_child(int(self%slots(i)%pid, c_int), 1_c_int, state, code)
            if( rc == 0 ) cycle
            self%slots(i)%l_reaped   = .true.
            self%slots(i)%exit_state = int(state)
            self%slots(i)%exit_code  = int(code)
            if( rc > 0 )then
                call self%fail_slot(i, 'ended (state '//int2str(int(state))//', code '//int2str(int(code))//')')
            else
                call self%fail_slot(i, 'is no longer a child of this process')
            endif
        enddo
    end subroutine check_alive

    ! closes the master's ends of lane ilane's pipes
    subroutine close_slot( self, ilane )
        class(qsys_resident), intent(inout) :: self
        integer,              intent(in)    :: ilane
        integer(c_int) :: rc
        call self%slots(ilane)%chan%kill()
        if( self%slots(ilane)%fd_to   >= 0 ) rc = c_close(int(self%slots(ilane)%fd_to,   c_int))
        if( self%slots(ilane)%fd_from >= 0 ) rc = c_close(int(self%slots(ilane)%fd_from, c_int))
        self%slots(ilane)%fd_to   = -1
        self%slots(ilane)%fd_from = -1
        if( self%slots(ilane)%state /= SLOT_GONE ) self%slots(ilane)%state = SLOT_FAILED
    end subroutine close_slot

end module simple_qsys_resident
