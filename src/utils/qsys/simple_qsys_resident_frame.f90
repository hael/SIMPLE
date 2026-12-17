!@descr: the frames of the resident lanes (READY, JOB, DONE, STOP): one encoder and one decoder for master and lane
! A payload is its kind and fixed binary fields in this machine's byte order (master and lane are one build on one
! host); a JOB's log path, allocation record and private command follow as three counted strings, the command last
! and the payload's length exactly their sum. decode rejects any other size, so a frame is never read past its fields.
module simple_qsys_resident_frame
use, intrinsic :: iso_fortran_env, only: int32, int64
use simple_defs_qsys,              only: RESIDENT_FRAME_READY, RESIDENT_FRAME_JOB, RESIDENT_FRAME_DONE, RESIDENT_FRAME_STOP,&
    &RESIDENT_MAX_FRAME_BYTES, RESIDENT_MAX_COMMAND_CHARS, RESIDENT_MAX_COMMAND_ARGS, RESIDENT_MAX_LOG_CHARS,&
    &RESIDENT_MAX_ALLOC_CHARS
implicit none

public :: qsys_resident_frame, DECODE_OK, DECODE_BAD_KIND, DECODE_BAD_SIZE, DECODE_BAD_FIELD
private

integer, parameter :: DECODE_OK = 0, DECODE_BAD_KIND = 1, DECODE_BAD_SIZE = 2, DECODE_BAD_FIELD = 3
integer, parameter :: I4 = 4, I8 = 8
integer, parameter :: READY_BYTES = 3 * I4          !< kind, lane, pid
integer, parameter :: JOB_FIXED   = 6 * I4 + 2 * I8 !< kind, part, seed flag, log, allocation and command lengths; pass, seed
integer, parameter :: DONE_BYTES  = 3 * I4 + 8 * I8 !< kind, part, status; pass, two RSS, two GPU sizes, three times
integer, parameter :: STOP_BYTES  = I4

type :: qsys_resident_frame
    private
    integer                       :: kind         = 0
    integer                       :: lane         = 0
    integer                       :: pid          = 0
    integer                       :: part         = 0
    integer                       :: status       = 0
    logical                       :: seed_present = .false.
    integer(int64)                :: pass_id      = 0_int64
    integer(int64)                :: seed         = 0_int64
    integer(int64)                :: rss_start    = -1_int64
    integer(int64)                :: rss_end      = -1_int64
    integer(int64)                :: gpu_active   = -1_int64 !< device memory in use at DONE, -1 where not measured
    integer(int64)                :: gpu_cached   = -1_int64 !< device cache held at DONE, -1 where not measured
    integer(int64)                :: t_entry      = -1_int64 !< monotonic ns: the handler entered
    integer(int64)                :: t_return     = -1_int64 !< monotonic ns: the handler returned
    integer(int64)                :: t_release    = -1_int64 !< monotonic ns: the part's freed memory given back
    character(len=:), allocatable :: log
    character(len=:), allocatable :: alloc                   !< the part's allocation record as text, blank without one
    character(len=:), allocatable :: command
  contains
    procedure :: new_ready
    procedure :: new_job
    procedure :: new_done
    procedure :: new_stop
    procedure :: encode
    procedure :: decode
    procedure :: command_fits
    procedure :: get_kind
    procedure :: get_lane
    procedure :: get_pid
    procedure :: get_part
    procedure :: get_status
    procedure :: get_pass_id
    procedure :: has_seed
    procedure :: get_seed
    procedure :: get_log
    procedure :: get_allocation
    procedure :: get_command
    procedure :: get_rss_start
    procedure :: get_rss_end
    procedure :: get_t_entry
    procedure :: get_t_return
    procedure :: get_t_release
    procedure :: get_gpu_active
    procedure :: get_gpu_cached
    procedure :: kill
end type qsys_resident_frame

contains

    subroutine new_ready( self, lane, pid )
        class(qsys_resident_frame), intent(inout) :: self
        integer,                    intent(in)    :: lane, pid
        call self%kill()
        self%kind = RESIDENT_FRAME_READY
        self%lane = lane
        self%pid  = pid
    end subroutine new_ready

    !> a JOB: the part's log, its allocation record as text (blank: none) and its private command
    subroutine new_job( self, pass_id, part, seed_present, seed, log, alloc, command )
        class(qsys_resident_frame), intent(inout) :: self
        integer(int64),             intent(in)    :: pass_id, seed
        integer,                    intent(in)    :: part
        logical,                    intent(in)    :: seed_present
        character(len=*),           intent(in)    :: log, alloc, command
        call self%kill()
        self%kind         = RESIDENT_FRAME_JOB
        self%pass_id      = pass_id
        self%part         = part
        self%seed_present = seed_present
        self%seed         = seed
        self%log          = log
        self%alloc        = alloc
        self%command      = command
    end subroutine new_job

    !> a DONE; gpu_active and gpu_cached are the GPU library's bytes after the part, -1 where not measured
    subroutine new_done( self, pass_id, part, status, rss_start, rss_end, t_entry, t_return, t_release, gpu_active,&
        &gpu_cached )
        class(qsys_resident_frame), intent(inout) :: self
        integer(int64),             intent(in)    :: pass_id, rss_start, rss_end, t_entry, t_return, t_release
        integer,                    intent(in)    :: part, status
        integer(int64),             intent(in)    :: gpu_active, gpu_cached
        call self%kill()
        self%kind      = RESIDENT_FRAME_DONE
        self%pass_id   = pass_id
        self%part      = part
        self%status    = status
        self%rss_start = rss_start
        self%rss_end   = rss_end
        self%t_entry   = t_entry
        self%t_return  = t_return
        self%t_release  = t_release
        self%gpu_active = gpu_active
        self%gpu_cached = gpu_cached
    end subroutine new_done

    subroutine new_stop( self )
        class(qsys_resident_frame), intent(inout) :: self
        call self%kill()
        self%kind = RESIDENT_FRAME_STOP
    end subroutine new_stop

    !> the payload of the frame; blank for a frame that was never made
    function encode( self ) result( payload )
        class(qsys_resident_frame), intent(in) :: self
        character(len=:), allocatable :: payload
        integer :: nlog, nalloc, ncmd
        select case( self%kind )
            case( RESIDENT_FRAME_READY )
                payload = i4s(self%kind)//i4s(self%lane)//i4s(self%pid)
            case( RESIDENT_FRAME_JOB )
                nlog   = 0
                nalloc = 0
                ncmd   = 0
                if( allocated(self%log)     ) nlog   = len(self%log)
                if( allocated(self%alloc)   ) nalloc = len(self%alloc)
                if( allocated(self%command) ) ncmd   = len(self%command)
                payload = i4s(self%kind)//i4s(self%part)//i4s(merge(1, 0, self%seed_present))//i4s(nlog)//i4s(nalloc)//&
                    &i4s(ncmd)//i8s(self%pass_id)//i8s(self%seed)
                if( nlog   > 0 ) payload = payload//self%log
                if( nalloc > 0 ) payload = payload//self%alloc
                if( ncmd   > 0 ) payload = payload//self%command
            case( RESIDENT_FRAME_DONE )
                payload = i4s(self%kind)//i4s(self%part)//i4s(self%status)//i8s(self%pass_id)//i8s(self%rss_start)//&
                    &i8s(self%rss_end)//i8s(self%gpu_active)//i8s(self%gpu_cached)//i8s(self%t_entry)//i8s(self%t_return)//&
                    &i8s(self%t_release)
            case( RESIDENT_FRAME_STOP )
                payload = i4s(self%kind)
            case DEFAULT
                payload = ''
        end select
    end function encode

    !> the frame of payload: DECODE_OK, DECODE_BAD_KIND, DECODE_BAD_SIZE (not exactly its fields' size) or
    !! DECODE_BAD_FIELD (a JOB's strings outside their bounds)
    integer function decode( self, payload ) result( status )
        class(qsys_resident_frame), intent(inout) :: self
        character(len=*),           intent(in)    :: payload
        integer :: n, nlog, nalloc, ncmd, kind
        call self%kill()
        n      = len(payload)
        status = DECODE_BAD_SIZE
        if( n < I4 ) return
        kind   = get_i4(payload, 1)
        status = DECODE_OK
        select case( kind )
            case( RESIDENT_FRAME_READY )
                if( n /= READY_BYTES )then
                    status = DECODE_BAD_SIZE
                    return
                endif
                self%lane = get_i4(payload, 5)
                self%pid  = get_i4(payload, 9)
            case( RESIDENT_FRAME_JOB )
                if( n < JOB_FIXED )then
                    status = DECODE_BAD_SIZE
                    return
                endif
                self%part         = get_i4(payload, 5)
                self%seed_present = get_i4(payload, 9) /= 0
                nlog              = get_i4(payload, 13)
                nalloc            = get_i4(payload, 17)
                ncmd              = get_i4(payload, 21)
                self%pass_id      = get_i8(payload, 25)
                self%seed         = get_i8(payload, 33)
                if( nlog < 0 .or. nlog > RESIDENT_MAX_LOG_CHARS .or. nalloc < 0 .or. nalloc > RESIDENT_MAX_ALLOC_CHARS .or.&
                    &ncmd < 1 .or. ncmd > RESIDENT_MAX_FRAME_BYTES )then
                    status = DECODE_BAD_FIELD
                    return
                endif
                if( n /= JOB_FIXED + nlog + nalloc + ncmd )then
                    status = DECODE_BAD_SIZE
                    return
                endif
                self%log     = payload(JOB_FIXED+1:JOB_FIXED+nlog)
                self%alloc   = payload(JOB_FIXED+nlog+1:JOB_FIXED+nlog+nalloc)
                self%command = payload(JOB_FIXED+nlog+nalloc+1:n)
            case( RESIDENT_FRAME_DONE )
                if( n /= DONE_BYTES )then
                    status = DECODE_BAD_SIZE
                    return
                endif
                self%part       = get_i4(payload, 5)
                self%status     = get_i4(payload, 9)
                self%pass_id    = get_i8(payload, 13)
                self%rss_start  = get_i8(payload, 21)
                self%rss_end    = get_i8(payload, 29)
                self%gpu_active = get_i8(payload, 37)
                self%gpu_cached = get_i8(payload, 45)
                self%t_entry    = get_i8(payload, 53)
                self%t_return   = get_i8(payload, 61)
                self%t_release  = get_i8(payload, 69)
            case( RESIDENT_FRAME_STOP )
                if( n /= STOP_BYTES )then
                    status = DECODE_BAD_SIZE
                    return
                endif
            case DEFAULT
                status = DECODE_BAD_KIND
                return
        end select
        self%kind = kind
    end function decode

    !> whether a JOB's command fits the private parser: at most RESIDENT_MAX_COMMAND_CHARS characters in at most
    !! RESIDENT_MAX_COMMAND_ARGS arguments separated by blanks or tabs
    logical function command_fits( self )
        class(qsys_resident_frame), intent(in) :: self
        integer :: i, nargs
        logical :: in_arg, blank
        command_fits = .false.
        if( .not. allocated(self%command) ) return
        if( len(self%command) < 1 .or. len(self%command) > RESIDENT_MAX_COMMAND_CHARS ) return
        nargs  = 0
        in_arg = .false.
        do i = 1, len(self%command)
            blank = self%command(i:i) == ' ' .or. self%command(i:i) == achar(9)
            if( .not. blank .and. .not. in_arg ) nargs = nargs + 1
            in_arg = .not. blank
        enddo
        command_fits = nargs >= 1 .and. nargs <= RESIDENT_MAX_COMMAND_ARGS
    end function command_fits

    integer function get_kind( self )
        class(qsys_resident_frame), intent(in) :: self
        get_kind = self%kind
    end function get_kind

    integer function get_lane( self )
        class(qsys_resident_frame), intent(in) :: self
        get_lane = self%lane
    end function get_lane

    integer function get_pid( self )
        class(qsys_resident_frame), intent(in) :: self
        get_pid = self%pid
    end function get_pid

    integer function get_part( self )
        class(qsys_resident_frame), intent(in) :: self
        get_part = self%part
    end function get_part

    integer function get_status( self )
        class(qsys_resident_frame), intent(in) :: self
        get_status = self%status
    end function get_status

    integer(int64) function get_pass_id( self )
        class(qsys_resident_frame), intent(in) :: self
        get_pass_id = self%pass_id
    end function get_pass_id

    logical function has_seed( self )
        class(qsys_resident_frame), intent(in) :: self
        has_seed = self%seed_present
    end function has_seed

    integer(int64) function get_seed( self )
        class(qsys_resident_frame), intent(in) :: self
        get_seed = self%seed
    end function get_seed

    function get_log( self ) result( log )
        class(qsys_resident_frame), intent(in) :: self
        character(len=:), allocatable :: log
        log = ''
        if( allocated(self%log) ) log = self%log
    end function get_log

    function get_allocation( self ) result( alloc )
        class(qsys_resident_frame), intent(in) :: self
        character(len=:), allocatable :: alloc
        alloc = ''
        if( allocated(self%alloc) ) alloc = self%alloc
    end function get_allocation

    function get_command( self ) result( command )
        class(qsys_resident_frame), intent(in) :: self
        character(len=:), allocatable :: command
        command = ''
        if( allocated(self%command) ) command = self%command
    end function get_command

    integer(int64) function get_rss_start( self )
        class(qsys_resident_frame), intent(in) :: self
        get_rss_start = self%rss_start
    end function get_rss_start

    integer(int64) function get_rss_end( self )
        class(qsys_resident_frame), intent(in) :: self
        get_rss_end = self%rss_end
    end function get_rss_end

    integer(int64) function get_t_entry( self )
        class(qsys_resident_frame), intent(in) :: self
        get_t_entry = self%t_entry
    end function get_t_entry

    integer(int64) function get_t_return( self )
        class(qsys_resident_frame), intent(in) :: self
        get_t_return = self%t_return
    end function get_t_return

    integer(int64) function get_t_release( self )
        class(qsys_resident_frame), intent(in) :: self
        get_t_release = self%t_release
    end function get_t_release

    integer(int64) function get_gpu_active( self )
        class(qsys_resident_frame), intent(in) :: self
        get_gpu_active = self%gpu_active
    end function get_gpu_active

    integer(int64) function get_gpu_cached( self )
        class(qsys_resident_frame), intent(in) :: self
        get_gpu_cached = self%gpu_cached
    end function get_gpu_cached

    subroutine kill( self )
        class(qsys_resident_frame), intent(inout) :: self
        self%kind         = 0
        self%lane         = 0
        self%pid          = 0
        self%part         = 0
        self%status       = 0
        self%seed_present = .false.
        self%pass_id      = 0_int64
        self%seed         = 0_int64
        self%rss_start    = -1_int64
        self%rss_end      = -1_int64
        self%gpu_active   = -1_int64
        self%gpu_cached   = -1_int64
        self%t_entry      = -1_int64
        self%t_return     = -1_int64
        self%t_release    = -1_int64
        if( allocated(self%log)     ) deallocate(self%log)
        if( allocated(self%alloc)   ) deallocate(self%alloc)
        if( allocated(self%command) ) deallocate(self%command)
    end subroutine kill

    ! the four bytes of v
    function i4s( v ) result( s )
        integer, intent(in) :: v
        character(len=I4) :: s
        s = transfer(int(v, int32), s)
    end function i4s

    ! the eight bytes of v
    function i8s( v ) result( s )
        integer(int64), intent(in) :: v
        character(len=I8) :: s
        s = transfer(v, s)
    end function i8s

    ! the 32-bit integer at byte pos
    integer function get_i4( payload, pos )
        character(len=*), intent(in) :: payload
        integer,          intent(in) :: pos
        get_i4 = int(transfer(payload(pos:pos+I4-1), 0_int32))
    end function get_i4

    ! the 64-bit integer at byte pos
    integer(int64) function get_i8( payload, pos )
        character(len=*), intent(in) :: payload
        integer,          intent(in) :: pos
        get_i8 = transfer(payload(pos:pos+I8-1), 0_int64)
    end function get_i8

end module simple_qsys_resident_frame
