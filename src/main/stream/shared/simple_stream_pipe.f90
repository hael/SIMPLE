!@descr: length-prefixed framed messages over one non-blocking pipe pair between a stream stage and the master
! The stream stages' and the master's channel: the frames of simple_framed_pipe with the stream's policy.
! A frame that cannot begin within the retry budget is dropped with a warning; a writer whose reader may stop
! for good limits how long a begun frame waits (limit_partial_frames), after which the channel is broken and
! sends are dropped until discard. A bad frame length is reported and the buffered bytes dropped, so the reader
! resynchronises. The descriptors belong to the master (simple_stream_state): kill forgets them.
module simple_stream_pipe
use simple_error,             only: simple_exception
use simple_gui_metadata_base, only: gui_metadata_base
use simple_framed_pipe,       only: framed_pipe, FRAME_OK, FRAME_BAD_LENGTH, SEND_DROPPED, SEND_BROKEN, SEND_CLOSED,&
    &SEND_IO_ERROR
implicit none

public :: stream_pipe
private
#include "simple_local_flags.inc"

type :: stream_pipe
    private
    type(framed_pipe)             :: frames
    character(len=:), allocatable :: label ! names the channel in diagnostics
  contains
    procedure :: new
    procedure :: send
    procedure :: send_meta
    procedure :: limit_partial_frames
    procedure :: is_broken
    procedure :: receive
    procedure :: discard
    procedure :: get_pending_bytes
    procedure :: kill
end type stream_pipe

contains

    !> @p fd_read and @p fd_write are the ends this process uses (-1 for none);
    !! @p max_frame_bytes bounds the payload of a received frame.
    subroutine new( self, fd_read, fd_write, max_frame_bytes, label )
        class(stream_pipe), intent(inout) :: self
        integer,            intent(in)    :: fd_read, fd_write, max_frame_bytes
        character(len=*),   intent(in)    :: label
        call self%kill()
        if( max_frame_bytes <= 0 ) THROW_HARD('max_frame_bytes must be positive')
        call self%frames%new(fd_read, fd_write, max_frame_bytes)
        self%label = label
    end subroutine new

    !> A part-written frame is abandoned after @p nretries full-pipe retries, which breaks the channel until
    !! discard; 0 waits as long as it takes.
    subroutine limit_partial_frames( self, nretries )
        class(stream_pipe), intent(inout) :: self
        integer,            intent(in)    :: nretries
        call self%frames%limit_partial_frames(nretries)
    end subroutine limit_partial_frames

    !> .true. once a frame was abandoned part-written, until discard.
    logical function is_broken( self )
        class(stream_pipe), intent(in) :: self
        is_broken = self%frames%is_broken()
    end function is_broken

    !> Sends @p buffer as one frame; a no-op without a write end, with an empty buffer or on a
    !! broken channel.
    subroutine send( self, buffer )
        class(stream_pipe), intent(inout) :: self
        character(len=*),   intent(in)    :: buffer
        character(len=:), allocatable :: warning
        select case( self%frames%send_frame(buffer) )
            case( SEND_DROPPED )
                warning = 'dropped a frame on the '//self%label//' pipe: the reader is not draining it'
                THROW_WARN(warning)
            case( SEND_BROKEN )
                warning = 'abandoned a part-written frame on the '//self%label//' pipe; dropping sends until it is discarded'
                THROW_WARN(warning)
            case( SEND_CLOSED, SEND_IO_ERROR )
                warning = 'failed to write to the '//self%label//' pipe'
                THROW_WARN(warning)
        end select
    end subroutine send

    !> Sends one GUI metadata object as a frame, once it holds data.
    subroutine send_meta( self, meta )
        class(stream_pipe),       intent(inout) :: self
        class(gui_metadata_base), intent(in)    :: meta
        character(len=:), allocatable :: buffer
        if( .not. meta%assigned() ) return
        call meta%serialise(buffer)
        call self%send(buffer)
    end subroutine send_meta

    !> Returns .true. with the next complete frame in @p buffer; reads what the pipe holds when none is buffered.
    function receive( self, buffer ) result( got )
        class(stream_pipe),            intent(inout) :: self
        character(len=:), allocatable, intent(inout) :: buffer
        character(len=:), allocatable :: error_message
        logical :: got
        integer :: status
        status = self%frames%receive_frame(buffer)
        if( status == FRAME_BAD_LENGTH )then
            ! a writer that gave up mid-frame: the buffered bytes are dropped and the reader resynchronises on what
            ! the pipe holds next, in this call
            error_message = 'invalid frame length read from the '//self%label//' pipe; dropping buffered bytes'
            THROW_WARN(error_message)
            status = self%frames%receive_frame(buffer)
            if( status == FRAME_BAD_LENGTH ) THROW_WARN(error_message)
        endif
        got = status == FRAME_OK
    end function receive

    !> Drops the bytes buffered and those waiting in the pipe, and any partial frame.
    subroutine discard( self )
        class(stream_pipe), intent(inout) :: self
        call self%frames%discard()
    end subroutine discard

    !> Bytes read and not yet returned as a frame.
    integer function get_pending_bytes( self )
        class(stream_pipe), intent(in) :: self
        get_pending_bytes = self%frames%get_pending_bytes()
    end function get_pending_bytes

    !> Forgets the descriptors and any partial frame.
    subroutine kill( self )
        class(stream_pipe), intent(inout) :: self
        call self%frames%kill()
        if( allocated(self%label) ) deallocate(self%label)
    end subroutine kill

end module simple_stream_pipe
