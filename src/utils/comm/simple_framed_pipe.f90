!@descr: length-prefixed frames over one pipe pair, every outcome of a read and of a write told apart
! A frame is a C int byte count and that many payload bytes. receive_frame returns a buffered frame first, then
! reads once: a frame, nothing yet, end of file, end mid-frame, a bad length (buffered bytes dropped to resynchronise)
! or an error. send_frame waits on a full non-blocking pipe: a frame not begun in the retry budget is dropped, a begun
! one is completed or abandoned after the partial limit, breaking the channel until discard. With no_sigpipe a reader
! that is gone is reported instead of raising SIGPIPE. The descriptors are the caller's: nothing here closes them.
module simple_framed_pipe
use, intrinsic :: iso_c_binding, only: c_char, c_int, c_long, c_size_t, c_loc, c_sizeof
use unix,                        only: c_read, c_write, c_usleep, EAGAIN, EWOULDBLOCK, EINTR, EPIPE
use simple_syslib,               only: write_nosigpipe
implicit none

public :: framed_pipe
public :: FRAME_OK, FRAME_NONE, FRAME_EOF, FRAME_TRUNCATED, FRAME_BAD_LENGTH, FRAME_IO_ERROR
public :: SEND_OK, SEND_SKIPPED, SEND_DROPPED, SEND_BROKEN, SEND_CLOSED, SEND_IO_ERROR
private

integer, parameter :: FRAME_OK = 0, FRAME_NONE = 1, FRAME_EOF = 2, FRAME_TRUNCATED = 3, FRAME_BAD_LENGTH = 4
integer, parameter :: FRAME_IO_ERROR = 5
integer, parameter :: SEND_OK = 0, SEND_SKIPPED = 1, SEND_DROPPED = 2, SEND_BROKEN = 3, SEND_CLOSED = 4
integer, parameter :: SEND_IO_ERROR    = 5
integer, parameter :: MAX_SEND_RETRIES = 200   ! full-pipe retries before a frame not begun is dropped
integer, parameter :: RETRY_SLEEP_US   = 10000 ! pause between full-pipe retries
integer, parameter :: READ_CHUNK_BYTES = 65536 ! one read

type :: framed_pipe
    private
    integer                       :: fd_read             = -1
    integer                       :: fd_write            = -1
    integer                       :: max_frame_bytes     = 0
    integer                       :: expected_len        = -1      ! payload bytes of the frame being assembled; -1 before its header
    integer                       :: max_partial_retries = 0       ! full-pipe retries before a begun frame is abandoned; 0: no limit
    logical                       :: l_broken            = .false. ! a frame was abandoned part-written: sends are skipped until discard
    logical                       :: l_no_sigpipe        = .false. ! writes report a reader that is gone instead of raising SIGPIPE
    character(len=:), allocatable :: pending                       ! bytes read and not yet returned
  contains
    procedure          :: new
    procedure          :: limit_partial_frames
    procedure          :: is_broken
    procedure          :: send_frame
    procedure          :: receive_frame
    procedure          :: discard
    procedure          :: get_pending_bytes
    procedure          :: kill
    procedure, private :: extract_frame
    procedure, private :: consume
end type framed_pipe

contains

    !> fd_read and fd_write are the ends this process uses (-1 for none); max_frame_bytes bounds a frame's
    !! payload; no_sigpipe reports a reader that is gone as SEND_CLOSED
    subroutine new( self, fd_read, fd_write, max_frame_bytes, no_sigpipe )
        class(framed_pipe), intent(inout) :: self
        integer,            intent(in)    :: fd_read, fd_write, max_frame_bytes
        logical, optional,  intent(in)    :: no_sigpipe
        call self%kill()
        self%fd_read         = fd_read
        self%fd_write        = fd_write
        self%max_frame_bytes = max(1, max_frame_bytes)
        if( present(no_sigpipe) ) self%l_no_sigpipe = no_sigpipe
    end subroutine new

    !> a begun frame is abandoned after nretries full-pipe retries (RETRY_SLEEP_US apart), which breaks the
    !! channel until discard; 0 waits as long as it takes
    subroutine limit_partial_frames( self, nretries )
        class(framed_pipe), intent(inout) :: self
        integer,            intent(in)    :: nretries
        self%max_partial_retries = max(0, nretries)
    end subroutine limit_partial_frames

    logical function is_broken( self )
        class(framed_pipe), intent(in) :: self
        is_broken = self%l_broken
    end function is_broken

    !> buffer as one frame: SEND_OK; SEND_SKIPPED without a write end, with an empty buffer or on a broken
    !! channel; SEND_DROPPED when it could not begin; SEND_BROKEN when it was abandoned part-written now;
    !! SEND_CLOSED when the reader is gone (no_sigpipe); SEND_IO_ERROR otherwise
    integer function send_frame( self, buffer ) result( status )
        class(framed_pipe), intent(inout) :: self
        character(len=*),   intent(in)    :: buffer
        character(kind=c_char), allocatable, target :: frame(:)
        integer(c_int)    :: msg_len
        integer(c_long)   :: nw
        integer(c_size_t) :: nwritten
        integer           :: header_bytes, nbytes, nframe, sent, nretries, err_no, rc
        status = SEND_SKIPPED
        if( self%fd_write < 0 ) return
        if( self%l_broken ) return
        nbytes = len(buffer)
        if( nbytes <= 0 ) return
        msg_len      = int(nbytes, c_int)
        header_bytes = int(c_sizeof(msg_len))
        nframe       = header_bytes + nbytes
        allocate(frame(nframe))
        frame(1:header_bytes)  = transfer(msg_len, frame(1:header_bytes))
        frame(header_bytes+1:) = transfer(buffer, frame(1:nbytes))
        sent     = 0
        nretries = 0
        status   = SEND_OK
        do while( sent < nframe )
            if( self%l_no_sigpipe )then
                nw = write_nosigpipe(int(self%fd_write, c_int), c_loc(frame(sent+1)), int(nframe-sent, c_long))
                if( nw > 0 )then
                    sent     = sent + int(nw)
                    nretries = 0
                    cycle
                endif
                err_no = -int(nw)
            else
                nwritten = c_write(self%fd_write, c_loc(frame(sent+1)), int(nframe-sent, c_size_t))
                if( nwritten > 0 )then
                    sent     = sent + int(nwritten)
                    nretries = 0
                    cycle
                endif
                err_no = ierrno()
            endif
            if( err_no == int(EINTR) ) cycle
            if( err_no == int(EAGAIN) .or. err_no == int(EWOULDBLOCK) )then
                nretries = nretries + 1
                if( sent == 0 .and. nretries > MAX_SEND_RETRIES )then
                    status = SEND_DROPPED
                    exit
                endif
                if( sent > 0 .and. self%max_partial_retries > 0 .and. nretries > self%max_partial_retries )then
                    self%l_broken = .true.
                    status        = SEND_BROKEN
                    exit
                endif
                rc = c_usleep(RETRY_SLEEP_US)
                cycle
            endif
            if( err_no == int(EPIPE) )then
                status = SEND_CLOSED
            else
                status = SEND_IO_ERROR
            endif
            exit
        enddo
        deallocate(frame)
    end function send_frame

    !> the next complete frame in buffer (FRAME_OK); FRAME_NONE when none is complete and the pipe holds
    !! nothing more now; FRAME_EOF when the writer is gone with nothing pending; FRAME_TRUNCATED when it is
    !! gone mid-frame; FRAME_BAD_LENGTH for a length outside 1..max_frame_bytes (buffered bytes dropped);
    !! FRAME_IO_ERROR for a failed read
    integer function receive_frame( self, buffer ) result( status )
        class(framed_pipe),            intent(inout) :: self
        character(len=:), allocatable, intent(inout) :: buffer
        character(kind=c_char), allocatable, target :: raw(:)
        character(len=:),       allocatable         :: chunk
        integer(c_size_t) :: nread
        integer           :: n, err_no
        logical           :: l_eof
        status = FRAME_NONE
        if( allocated(buffer) ) deallocate(buffer)
        if( self%fd_read < 0 ) return
        status = self%extract_frame(buffer)
        if( status /= FRAME_NONE ) return
        l_eof = .false.
        allocate(raw(READ_CHUNK_BYTES))
        do
            nread = c_read(self%fd_read, c_loc(raw(1)), int(READ_CHUNK_BYTES, c_size_t))
            if( nread > 0 )then
                n = int(nread)
                allocate(character(len=n) :: chunk)
                chunk = transfer(raw(1:n), chunk)
                if( allocated(self%pending) )then
                    self%pending = self%pending//chunk
                else
                    self%pending = chunk
                endif
                deallocate(chunk)
                exit
            else if( nread == 0 )then
                l_eof = .true.
                exit
            endif
            err_no = ierrno()
            if( err_no == int(EINTR) ) cycle
            deallocate(raw)
            ! no new bytes: buffered ones may still complete a frame
            if( err_no == int(EAGAIN) .or. err_no == int(EWOULDBLOCK) ) return
            status = FRAME_IO_ERROR
            return
        enddo
        deallocate(raw)
        status = self%extract_frame(buffer)
        if( status /= FRAME_NONE ) return
        if( l_eof )then
            if( allocated(self%pending) .or. self%expected_len >= 0 )then
                status = FRAME_TRUNCATED
            else
                status = FRAME_EOF
            endif
        endif
    end function receive_frame

    !> drops the buffered bytes, those waiting in the pipe and any partial frame, and mends a broken writer
    subroutine discard( self )
        class(framed_pipe), intent(inout) :: self
        character(kind=c_char), allocatable, target :: raw(:)
        integer(c_size_t) :: nread
        self%expected_len = -1
        self%l_broken     = .false.
        if( allocated(self%pending) ) deallocate(self%pending)
        if( self%fd_read < 0 ) return
        allocate(raw(READ_CHUNK_BYTES))
        do
            nread = c_read(self%fd_read, c_loc(raw(1)), int(READ_CHUNK_BYTES, c_size_t))
            if( nread <= 0 ) exit
        enddo
        deallocate(raw)
    end subroutine discard

    !> bytes read and not yet returned as a frame
    integer function get_pending_bytes( self )
        class(framed_pipe), intent(in) :: self
        get_pending_bytes = 0
        if( allocated(self%pending) ) get_pending_bytes = len(self%pending)
    end function get_pending_bytes

    !> forgets the descriptors and any partial frame
    subroutine kill( self )
        class(framed_pipe), intent(inout) :: self
        self%fd_read             = -1
        self%fd_write            = -1
        self%max_frame_bytes     = 0
        self%expected_len        = -1
        self%max_partial_retries = 0
        self%l_broken            = .false.
        self%l_no_sigpipe        = .false.
        if( allocated(self%pending) ) deallocate(self%pending)
    end subroutine kill

    ! moves the next complete frame from the pending bytes into buffer
    integer function extract_frame( self, buffer ) result( status )
        class(framed_pipe),            intent(inout) :: self
        character(len=:), allocatable, intent(inout) :: buffer
        integer(c_int) :: msg_len
        integer        :: header_bytes
        status = FRAME_NONE
        if( .not. allocated(self%pending) ) return
        if( self%expected_len < 0 )then
            header_bytes = int(c_sizeof(msg_len))
            if( len(self%pending) < header_bytes ) return
            msg_len           = transfer(self%pending(1:header_bytes), msg_len)
            self%expected_len = int(msg_len)
            if( self%expected_len <= 0 .or. self%expected_len > self%max_frame_bytes )then
                deallocate(self%pending)
                self%expected_len = -1
                status = FRAME_BAD_LENGTH
                return
            endif
            call self%consume(header_bytes)
            if( .not. allocated(self%pending) ) return
        endif
        if( len(self%pending) < self%expected_len ) return
        buffer = self%pending(1:self%expected_len)
        call self%consume(self%expected_len)
        self%expected_len = -1
        status = FRAME_OK
    end function extract_frame

    ! drops the first nbytes pending bytes
    subroutine consume( self, nbytes )
        class(framed_pipe), intent(inout) :: self
        integer,            intent(in)    :: nbytes
        if( len(self%pending) == nbytes )then
            deallocate(self%pending)
        else
            self%pending = self%pending(nbytes+1:)
        endif
    end subroutine consume

end module simple_framed_pipe
