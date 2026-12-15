!@descr: unit tests for framed_pipe: every read and write outcome on real pipes in one process
! Headers and payloads split across writes, a last frame followed by the writer's end, a frame cut short, lengths of
! zero and beyond the bound, a reader that is gone (reported, the process unharmed), a full non-blocking pipe.
module simple_framed_pipe_tester
use, intrinsic :: iso_c_binding, only: c_char, c_int, c_size_t, c_loc, c_sizeof
use unix,                        only: c_close, c_read, c_write
use simple_syslib,               only: pipe_cloexec, fd_set_nonblock
use simple_framed_pipe
use simple_test_utils
implicit none
private
public :: run_all_framed_pipe_tests

integer, parameter :: MAX_FRAME = 1024

contains

    subroutine run_all_framed_pipe_tests()
        write(*,'(A)') '**** running all framed_pipe tests ****'
        call test_round_trip_and_none()
        call test_split_header_and_payload()
        call test_last_frame_then_eof()
        call test_truncated_frame()
        call test_bad_lengths()
        call test_reader_gone()
        call test_full_pipe_drops_unbegun_frame()
    end subroutine run_all_framed_pipe_tests

    !> a frame comes back whole; an empty non-blocking pipe has none yet
    subroutine test_round_trip_and_none()
        type(framed_pipe) :: chan
        character(len=:), allocatable :: got
        integer(c_int) :: fds(2)
        write(*,'(A)') 'test_round_trip_and_none'
        call open_pair(fds, chan)
        call assert_int(SEND_OK, chan%send_frame('hello resident'), 'a frame is sent')
        call assert_int(FRAME_OK, chan%receive_frame(got), 'and received')
        if( allocated(got) ) call assert_true(got == 'hello resident', 'whole')
        call assert_int(FRAME_NONE, chan%receive_frame(got), 'an empty pipe has no frame yet')
        call assert_int(SEND_SKIPPED, chan%send_frame(''), 'an empty frame is not sent')
        call close_pair(fds, chan)
    end subroutine test_round_trip_and_none

    !> a header and a payload written in pieces make one frame once the last piece is in
    subroutine test_split_header_and_payload()
        type(framed_pipe) :: chan
        character(len=:), allocatable :: got
        character(len=4) :: header
        integer(c_int)   :: fds(2)
        write(*,'(A)') 'test_split_header_and_payload'
        call open_pair(fds, chan)
        header = transfer(int(10, c_int), header)
        call raw_write(fds(2), header(1:2))
        call assert_int(FRAME_NONE, chan%receive_frame(got), 'half a header is no frame')
        call raw_write(fds(2), header(3:4)//'01234')
        call assert_int(FRAME_NONE, chan%receive_frame(got), 'a header and half a payload are no frame')
        call assert_int(5, chan%get_pending_bytes(), 'the payload bytes are kept')
        call raw_write(fds(2), '56789')
        call assert_int(FRAME_OK, chan%receive_frame(got), 'the last piece completes the frame')
        if( allocated(got) ) call assert_true(got == '0123456789', 'its payload whole')
        call close_pair(fds, chan)
    end subroutine test_split_header_and_payload

    !> complete frames are returned before the writer's end is reported, which is then a clean end
    subroutine test_last_frame_then_eof()
        type(framed_pipe) :: chan
        character(len=:), allocatable :: got
        integer(c_int) :: fds(2), rc
        write(*,'(A)') 'test_last_frame_then_eof'
        call open_pair(fds, chan)
        call assert_int(SEND_OK, chan%send_frame('first'),  'two frames are sent')
        call assert_int(SEND_OK, chan%send_frame('second'), 'and the writer ends')
        rc = c_close(fds(2))
        fds(2) = -1
        call assert_int(FRAME_OK, chan%receive_frame(got), 'the first frame comes first')
        call assert_int(FRAME_OK, chan%receive_frame(got), 'then the second')
        if( allocated(got) ) call assert_true(got == 'second', 'in order')
        call assert_int(FRAME_EOF, chan%receive_frame(got), 'then the clean end')
        call close_pair(fds, chan)
    end subroutine test_last_frame_then_eof

    !> a writer that ends mid-frame leaves a truncated frame, not a clean end
    subroutine test_truncated_frame()
        type(framed_pipe) :: chan
        character(len=:), allocatable :: got
        character(len=4) :: header
        integer(c_int)   :: fds(2), rc
        write(*,'(A)') 'test_truncated_frame'
        call open_pair(fds, chan)
        header = transfer(int(20, c_int), header)
        call raw_write(fds(2), header//'0123456789')
        rc = c_close(fds(2))
        fds(2) = -1
        call assert_int(FRAME_NONE, chan%receive_frame(got), 'half a frame is no frame')
        call assert_int(FRAME_TRUNCATED, chan%receive_frame(got), 'and the end mid-frame is reported as such')
        call close_pair(fds, chan)
    end subroutine test_truncated_frame

    !> a length of zero or beyond the bound is reported and the buffered bytes dropped, so a later frame is read
    subroutine test_bad_lengths()
        type(framed_pipe) :: chan
        character(len=:), allocatable :: got
        character(len=4) :: header
        integer(c_int)   :: fds(2)
        write(*,'(A)') 'test_bad_lengths'
        call open_pair(fds, chan)
        header = transfer(int(0, c_int), header)
        call raw_write(fds(2), header//'junk')
        call assert_int(FRAME_BAD_LENGTH, chan%receive_frame(got), 'a zero length is a bad length')
        call assert_int(0, chan%get_pending_bytes(), 'the buffered bytes are dropped')
        header = transfer(int(MAX_FRAME + 1, c_int), header)
        call raw_write(fds(2), header)
        call assert_int(FRAME_BAD_LENGTH, chan%receive_frame(got), 'a length beyond the bound is a bad length')
        call assert_int(SEND_OK, chan%send_frame('after'), 'a later frame')
        call assert_int(FRAME_OK, chan%receive_frame(got), 'is read')
        call close_pair(fds, chan)
    end subroutine test_bad_lengths

    !> with no_sigpipe, a write to a pipe whose reader is gone is reported and the process goes on
    subroutine test_reader_gone()
        type(framed_pipe) :: chan
        integer(c_int)    :: fds(2), rc
        write(*,'(A)') 'test_reader_gone'
        call open_pair(fds, chan, no_sigpipe=.true.)
        rc = c_close(fds(1))
        fds(1) = -1
        call assert_int(SEND_CLOSED, chan%send_frame('nobody reads this'), 'a reader that is gone is reported')
        call assert_int(SEND_CLOSED, chan%send_frame('nor this'), 'every time, and the writer lives on')
        call close_pair(fds, chan)
    end subroutine test_reader_gone

    !> a frame that cannot begin on a full non-blocking pipe is dropped whole after the retry budget
    subroutine test_full_pipe_drops_unbegun_frame()
        integer, parameter :: BLOCK = 4096
        type(framed_pipe)    :: chan
        character(len=BLOCK) :: fill
        integer(c_int)       :: fds(2), rc
        integer              :: status
        write(*,'(A)') 'test_full_pipe_drops_unbegun_frame'
        call open_pair(fds, chan)
        rc = fd_set_nonblock(fds(2), 1_c_int)
        fill = repeat('x', BLOCK)
        do
            if( .not. raw_write_some(fds(2), fill) ) exit
        enddo
        status = chan%send_frame('no room')
        call assert_int(SEND_DROPPED, status, 'a frame that cannot begin is dropped')
        call assert_false(chan%is_broken(), 'which does not break the channel')
        call close_pair(fds, chan)
    end subroutine test_full_pipe_drops_unbegun_frame

    subroutine open_pair( fds, chan, no_sigpipe )
        integer(c_int),    intent(out)   :: fds(2)
        type(framed_pipe), intent(inout) :: chan
        logical, optional, intent(in)    :: no_sigpipe
        integer(c_int) :: rc
        rc = pipe_cloexec(fds)
        call assert_int(0, int(rc), 'a pipe is made')
        rc = fd_set_nonblock(fds(1), 1_c_int)
        call chan%new(int(fds(1)), int(fds(2)), MAX_FRAME, no_sigpipe=no_sigpipe)
    end subroutine open_pair

    subroutine close_pair( fds, chan )
        integer(c_int),    intent(inout) :: fds(2)
        type(framed_pipe), intent(inout) :: chan
        integer(c_int) :: rc
        call chan%kill()
        if( fds(1) >= 0 ) rc = c_close(fds(1))
        if( fds(2) >= 0 ) rc = c_close(fds(2))
        fds = -1
    end subroutine close_pair

    subroutine raw_write( fd, bytes )
        integer(c_int),   intent(in) :: fd
        character(len=*), intent(in) :: bytes
        character(kind=c_char), allocatable, target :: buf(:)
        integer(c_size_t) :: n
        allocate(buf(len(bytes)))
        buf = transfer(bytes, buf)
        n = c_write(fd, c_loc(buf(1)), int(len(bytes), c_size_t))
        call assert_int(len(bytes), int(n), 'the bytes are written')
        deallocate(buf)
    end subroutine raw_write

    logical function raw_write_some( fd, bytes ) result( wrote )
        integer(c_int),   intent(in) :: fd
        character(len=*), intent(in) :: bytes
        character(kind=c_char), allocatable, target :: buf(:)
        integer(c_size_t) :: n
        allocate(buf(len(bytes)))
        buf = transfer(bytes, buf)
        n = c_write(fd, c_loc(buf(1)), int(len(bytes), c_size_t))
        wrote = n > 0
        deallocate(buf)
    end function raw_write_some

end module simple_framed_pipe_tester
