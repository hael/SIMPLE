!@descr: the lane side of a resident lane: READY, every JOB run by the caller's handler and answered by DONE, then STOP or EOF
! A lane is started with '--resident <lane> <master pid>', its JOB pipe as descriptor 3 and its DONE pipe as 4. Before
! READY it ignores SIGINT and SIGHUP, keeps its pipes from the programs a part starts and starts a watchdog ending it once the
! master is no longer its parent, even inside a part. Every job starts from the lane's starting random state, with
! SIMPLE_SEED only when the JOB carries a seed, reads the JOB's allocation record while it runs and gives the part's
! freed memory back to the system before its DONE; a command the private parser cannot take is answered REJECTED unrun,
! and a part that returns without declaring itself finished UNDECLARED.
module simple_qsys_resident_lane
use, intrinsic :: iso_c_binding,   only: c_int, c_funptr
use, intrinsic :: iso_fortran_env, only: int64
use unix,                          only: c_signal, c_getpid, c_close, SIGINT, SIGHUP
use simple_defs_qsys,              only: RESIDENT_LANE_FD_IN, RESIDENT_LANE_FD_OUT, RESIDENT_MAX_FRAME_BYTES,&
    &RESIDENT_PARENT_CHECK_MS, RESIDENT_ORPHAN_EXIT_CODE, RESIDENT_FRAME_JOB, RESIDENT_FRAME_STOP, RESIDENT_JOB_OK,&
    &RESIDENT_JOB_REJECTED, RESIDENT_JOB_UNDECLARED
use simple_framed_pipe,            only: framed_pipe, FRAME_OK, FRAME_NONE, FRAME_EOF, SEND_OK
use simple_qsys_resident_frame,    only: qsys_resident_frame, DECODE_OK
use simple_forked_process,         only: sig_ign
use simple_rnd,                    only: get_rnd_state, put_rnd_state, unset_run_seed, set_run_seed
use simple_syslib,                 only: fd_set_cloexec, parent_watchdog_start, parent_watchdog_stop, monotonic_ns,&
    &get_current_rss_bytes, release_free_heap
implicit none

public :: qsys_resident_lane, resident_job_handler, in_resident_lane, resident_job_allocation, declare_resident_part_finished
public :: LANE_EXIT_OK, LANE_EXIT_USAGE, LANE_EXIT_CHANNEL
private

integer, parameter :: LANE_EXIT_OK      = 0 ! STOP, or the master closed the JOB pipe while the lane was idle
integer, parameter :: LANE_EXIT_USAGE   = 2 ! no '--resident <lane> <master pid>', or no channel
integer, parameter :: LANE_EXIT_CHANNEL = 3 ! a truncated, malformed or unexpected frame, or a DONE that could not be sent

! the allocation record of the JOB this lane process runs: a part reaches its JOB only through its process
character(len=:), allocatable, save :: job_alloc
! whether the part of the JOB this lane process runs declared itself finished
logical,          save              :: job_declared = .false.

abstract interface
    ! runs the JOB of frame and sets status (RESIDENT_JOB_OK when it ran); a part that fails ends the process. A part
    ! that ran is done only when it declared itself finished (declare_resident_part_finished).
    ! gpu_active and gpu_cached: the GPU library's bytes once the part's cache was given back, -1 when not measured
    subroutine resident_job_handler( frame, status, gpu_active, gpu_cached )
        import :: qsys_resident_frame, int64
        class(qsys_resident_frame), intent(in)  :: frame
        integer,                    intent(out) :: status
        integer(int64),             intent(out) :: gpu_active, gpu_cached
    end subroutine resident_job_handler
end interface

type :: qsys_resident_lane
    private
    type(framed_pipe)    :: chan
    integer, allocatable :: rnd_state(:) ! the intrinsic generator's state when the lane started
    integer              :: lane_id    = 0
    integer              :: master_pid = 0
    logical              :: l_watchdog = .false.
    logical              :: existence  = .false.
  contains
    procedure :: new
    procedure :: serve
    procedure :: kill
end type qsys_resident_lane

contains

    ! reads '--resident <lane> <master pid>' from the command line, ignores SIGINT, starts the parent watchdog and
    ! sends READY; status LANE_EXIT_OK, LANE_EXIT_USAGE, RESIDENT_ORPHAN_EXIT_CODE (the master is gone already) or
    ! LANE_EXIT_CHANNEL
    subroutine new( self, status )
        class(qsys_resident_lane), intent(inout) :: self
        integer,                   intent(out)   :: status
        type(qsys_resident_frame) :: ready
        type(c_funptr)            :: prev
        character(len=64)         :: arg
        integer                   :: i, nargs, ios, rc, ncalls
        call self%kill()
        call get_rnd_state(self%rnd_state, ncalls)
        status = LANE_EXIT_USAGE
        nargs  = command_argument_count()
        do i = 1, nargs - 2
            call get_command_argument(i, arg)
            if( trim(arg) /= '--resident' ) cycle
            call get_command_argument(i + 1, arg)
            read(arg, *, iostat=ios) self%lane_id
            if( ios /= 0 ) return
            call get_command_argument(i + 2, arg)
            read(arg, *, iostat=ios) self%master_pid
            if( ios /= 0 ) return
            exit
        enddo
        if( self%master_pid <= 0 ) return
        ! a terminal's Ctrl-C reaches the master, which stops its lanes in order; a hang-up the master survives
        ! (nohup) does not end them, and the watchdog ends them when it ends the master
        prev = c_signal(SIGINT, sig_ign())
        prev = c_signal(SIGHUP, sig_ign())
        ! the programs a part starts do not keep the lane's pipes open
        rc = fd_set_cloexec(int(RESIDENT_LANE_FD_IN,  c_int))
        if( rc /= 0 ) return
        rc = fd_set_cloexec(int(RESIDENT_LANE_FD_OUT, c_int))
        if( rc /= 0 ) return
        rc = parent_watchdog_start(int(self%master_pid, c_int), int(RESIDENT_PARENT_CHECK_MS, c_int),&
            &int(RESIDENT_ORPHAN_EXIT_CODE, c_int))
        if( rc /= 0 )then
            status = RESIDENT_ORPHAN_EXIT_CODE
            return
        endif
        self%l_watchdog = .true.
        call self%chan%new(RESIDENT_LANE_FD_IN, RESIDENT_LANE_FD_OUT, RESIDENT_MAX_FRAME_BYTES, no_sigpipe=.true.)
        self%existence = .true.
        call ready%new_ready(self%lane_id, int(c_getpid()))
        if( self%chan%send_frame(ready%encode()) /= SEND_OK )then
            status = LANE_EXIT_CHANNEL
            return
        endif
        call ready%kill()
        status = LANE_EXIT_OK
    end subroutine new

    ! receives JOB frames until STOP or EOF, runs each with handler and answers DONE; the lane's exit status
    integer function serve( self, handler ) result( status )
        class(qsys_resident_lane), intent(inout) :: self
        procedure(resident_job_handler)          :: handler
        type(qsys_resident_frame) :: job, done
        character(len=:), allocatable :: payload
        integer(int64) :: rss_start, rss_end, t_entry, t_return, t_release, gpu_active, gpu_cached
        integer        :: rstat, job_status, rc
        status = LANE_EXIT_USAGE
        if( .not. self%existence ) return
        do
            rstat = self%chan%receive_frame(payload)
            if( rstat == FRAME_NONE ) cycle
            if( rstat == FRAME_EOF )then
                status = LANE_EXIT_OK
                exit
            endif
            status = LANE_EXIT_CHANNEL
            if( rstat /= FRAME_OK ) exit
            if( job%decode(payload) /= DECODE_OK ) exit
            if( job%get_kind() == RESIDENT_FRAME_STOP )then
                status = LANE_EXIT_OK
                exit
            endif
            if( job%get_kind() /= RESIDENT_FRAME_JOB ) exit
            ! the job starts as a fresh process would, with the run's seed only when the master has one
            call put_rnd_state(self%rnd_state, 0)
            call unset_run_seed()
            if( job%has_seed() ) call set_run_seed(job%get_seed())
            rss_start = get_current_rss_bytes()
            t_entry   = monotonic_ns()
            gpu_active = -1_int64
            gpu_cached = -1_int64
            job_alloc    = job%get_allocation()
            job_declared = .false.
            if( job%command_fits() )then
                call handler(job, job_status, gpu_active, gpu_cached)
                if( job_status == RESIDENT_JOB_OK .and. .not. job_declared ) job_status = RESIDENT_JOB_UNDECLARED
            else
                job_status = RESIDENT_JOB_REJECTED
            endif
            deallocate(job_alloc)
            t_return = monotonic_ns()
            ! what the part freed goes back to the system before DONE, for the master's steps and the next part
            rc        = release_free_heap()
            t_release = monotonic_ns()
            rss_end   = get_current_rss_bytes()
            call done%new_done(job%get_pass_id(), job%get_part(), job_status, rss_start, rss_end, t_entry, t_return,&
                &t_release, gpu_active, gpu_cached)
            if( self%chan%send_frame(done%encode()) /= SEND_OK ) exit
            if( job_status /= RESIDENT_JOB_OK .and. job_status /= RESIDENT_JOB_REJECTED .and.&
                &job_status /= RESIDENT_JOB_UNDECLARED ) exit
        enddo
        call job%kill()
        call done%kill()
    end function serve

    ! whether this process was started as a resident lane ('--resident' among its arguments, which only the pool
    ! that spawns a lane passes): its parts run inside JOBs and are reported by DONE frames
    logical function in_resident_lane()
        character(len=16) :: arg
        integer           :: i
        in_resident_lane = .false.
        do i = 1, command_argument_count()
            call get_command_argument(i, arg)
            if( trim(arg) == '--resident' )then
                in_resident_lane = .true.
                return
            endif
        enddo
    end function in_resident_lane

    ! the part this resident lane runs declares itself finished: its DONE reports it done
    subroutine declare_resident_part_finished()
        job_declared = .true.
    end subroutine declare_resident_part_finished

    ! the allocation record, as text, of the part this resident lane runs; blank outside a part or without one
    function resident_job_allocation() result( alloc )
        character(len=:), allocatable :: alloc
        alloc = ''
        if( allocated(job_alloc) ) alloc = job_alloc
    end function resident_job_allocation

    ! joins the watchdog and closes the lane's two descriptors
    subroutine kill( self )
        class(qsys_resident_lane), intent(inout) :: self
        integer(c_int) :: rc
        if( self%l_watchdog ) rc = parent_watchdog_stop()
        self%l_watchdog = .false.
        if( self%existence )then
            call self%chan%kill()
            rc = c_close(int(RESIDENT_LANE_FD_IN,  c_int))
            rc = c_close(int(RESIDENT_LANE_FD_OUT, c_int))
        endif
        self%lane_id    = 0
        self%master_pid = 0
        self%existence  = .false.
        if( allocated(self%rnd_state) ) deallocate(self%rnd_state)
    end subroutine kill

end module simple_qsys_resident_lane
