!@descr: platform tests of the test dispatcher (simple_test_dispatch): failing, hanging and worker-hanging children beside passing ones
! Probes that pass, fail, hang, ignore SIGTERM, wait on a worker hanging in its own session, or
! leave a worker behind (in their group, or in a session of their own) must each end as they
! should, within the deadlines and grace periods, with no process of theirs left (none in the
! group, none carrying the marker). An interrupted dispatcher must stop every execution and report
! the rest not run.
module simple_test_dispatch_tester
use, intrinsic :: iso_c_binding,   only: c_int, c_funptr
use, intrinsic :: iso_fortran_env, only: int64
use simple_posix,                  only: c_kill, c_getpid, c_pid_t, c_usleep, c_signal, sig_ign, SIGINT, SIGTERM
use simple_cmdline,                only: cmdline
use simple_forked_process,         only: forked_process
use simple_syslib,                 only: simple_mkdir, simple_rmdir, simple_getcwd
use simple_string,                 only: string
use simple_test_utils,             only: assert_true, assert_int
use simple_test_dispatch,          only: test_dispatcher, test_execution, EXEC_PASSED, EXEC_FAILED, EXEC_TIMEDOUT, EXEC_NOT_RUN, &
    &EXEC_INTERRUPTED
implicit none

public :: run_all_test_dispatch_tests, run_dispatch_worker_if_requested
private

type, extends(forked_process) :: probe_worker
    logical :: separate_session = .false.
  contains
    procedure :: execute => execute_worker
end type probe_worker

character(len=*), parameter :: WORKER_ARG = '--dispatch-worker'
integer,          parameter :: DEADLINE   = 2 ! seconds of the hanging probes
integer,          parameter :: GRACE      = 1 ! seconds between SIGTERM and SIGKILL
integer(c_pid_t) :: dispatcher_pid = 0

contains

    subroutine run_all_test_dispatch_tests()
        write(*,'(A)') '**** running all test dispatch tests ****'
        call test_outcomes()
        call test_interrupt()
    end subroutine run_all_test_dispatch_tests

    ! every probe ends as it should, in time, and leaves no process behind
    subroutine test_outcomes()
        character(len=*),  parameter :: ROOT = 'tmp_test_dispatch'
        character(len=16), parameter :: PROBES(7) = [character(len=16) :: 'pass', 'fail', 'hang', &
            &'stubborn', 'worker_hang', 'orphan', 'escape']
        integer,           parameter :: EXPECTED(7) = [EXEC_PASSED, EXEC_FAILED, EXEC_TIMEDOUT, EXEC_TIMEDOUT, EXEC_TIMEDOUT, &
            &EXEC_PASSED, EXEC_PASSED]
        type(test_dispatcher) :: dispatcher
        type(test_execution)  :: exec
        type(string)          :: cwd
        integer(int64)        :: t0, t1, rate
        integer               :: i
        logical               :: interrupted
        write(*,'(A)') 'test_outcomes'
        call simple_getcwd(cwd)
        call simple_mkdir(ROOT)
        ! a budget of two cores, one per probe: they run two by two, the hanging ones last
        call dispatcher%new(2, GRACE)
        do i = 1, size(PROBES)
            exec          = test_execution()
            exec%label    = PROBES(i)
            exec%prg      = PROBES(i)
            exec%dir      = cwd%to_char()//'/'//ROOT//'/'//trim(PROBES(i))
            exec%ncpu     = 1
            exec%deadline = DEADLINE
            call dispatcher%add(exec)
        enddo
        call system_clock(t0, rate)
        call dispatcher%run(probe_route, interrupted)
        call system_clock(t1)
        call assert_true(.not. interrupted, 'the dispatcher ran to its end')
        do i = 1, size(PROBES)
            exec = dispatcher%get_execution(i)
            call assert_int(EXPECTED(i), exec%state, 'the outcome of the probe '//trim(PROBES(i)))
            call assert_true(group_gone(exec%dir), 'no process of the group of '//trim(PROBES(i))//' is left')
            call assert_int(0, left_after_wait(dispatcher, i), 'no process of '//trim(PROBES(i))//' is left')
            if( PROBES(i) == 'worker_hang' .or. PROBES(i) == 'escape' )then
                call assert_true(group_gone(exec%dir, 'worker.txt'), 'the separate worker session of '//trim(PROBES(i))//' ended')
            endif
            if( PROBES(i) == 'hang' )then
                call assert_true(exec%peak_rss_gb > 0., 'the dispatcher samples resident memory')
                call assert_true(exec%peak_cpu >= 0., 'the dispatcher samples CPU time')
            endif
        enddo
        exec = dispatcher%get_execution(2)
        call assert_int(3, exec%exit_code, 'a failed child keeps its exit status')
        exec = dispatcher%get_execution(4)
        call assert_int(-9, exec%exit_code, 'a child that ignores SIGTERM ends by SIGKILL')
        ! four pairs at most: the hanging probes need the deadline and the grace period at most once each
        call assert_true(real(t1 - t0) / real(rate) < real(4 * (DEADLINE + GRACE) + 3), &
            &'the run ends within its deadlines and grace periods')
        call dispatcher%kill
        call simple_rmdir(ROOT)
    end subroutine test_outcomes

    ! an interrupted dispatcher stops every child group and starts nothing more
    subroutine test_interrupt()
        character(len=*),  parameter :: ROOT      = 'tmp_test_dispatch_interrupt'
        character(len=16), parameter :: PROBES(3) = [character(len=16) :: 'worker_hang', 'interrupt', 'pass']
        type(test_dispatcher) :: dispatcher
        type(test_execution)  :: exec
        type(string)          :: cwd
        integer               :: i
        logical               :: interrupted
        write(*,'(A)') 'test_interrupt'
        call simple_getcwd(cwd)
        call simple_mkdir(ROOT)
        dispatcher_pid = c_getpid()
        call dispatcher%new(2, GRACE)
        do i = 1, size(PROBES)
            exec          = test_execution()
            exec%label    = PROBES(i)
            exec%prg      = PROBES(i)
            exec%dir      = cwd%to_char()//'/'//ROOT//'/'//trim(PROBES(i))
            exec%ncpu     = 1
            exec%deadline = 60
            call dispatcher%add(exec)
        enddo
        call dispatcher%run(probe_route, interrupted)
        call assert_true(interrupted, 'the dispatcher reports the interrupt')
        exec = dispatcher%get_execution(1)
        call assert_int(EXEC_INTERRUPTED, exec%state, 'a child stopped by the interrupt is interrupted, not failed')
        call assert_true(group_gone(exec%dir), 'and its group is gone')
        call assert_int(0, left_after_wait(dispatcher, 1), 'and so is its worker')
        call assert_true(group_gone(exec%dir, 'worker.txt'), 'an interrupt stops the separate worker session')
        exec = dispatcher%get_execution(3)
        call assert_int(EXEC_NOT_RUN, exec%state, 'an execution not yet started is not run')
        call dispatcher%kill
        call simple_rmdir(ROOT)
    end subroutine test_interrupt

    ! the probes, run in the forked child (its run directory is the working directory)
    subroutine probe_route( prg, cline )
        character(len=*), intent(in)    :: prg
        class(cmdline),   intent(inout) :: cline
        type(probe_worker) :: worker
        type(c_funptr)     :: prev
        integer(c_int)     :: rc
        integer            :: funit
        open(newunit=funit, file='pgid.txt', action='write', status='replace')
        write(funit,'(i0)') c_getpid()
        close(funit)
        select case(prg)
            case('pass')
                write(*,'(a)') 'probe passes'
            case('fail')
                error stop 3
            case('hang')
                call hang
            case('stubborn')
                prev = c_signal(SIGTERM, sig_ign())
                call hang
            case('worker_hang', 'orphan', 'escape')
                worker%separate_session = prg /= 'orphan'
                call worker%start(name=string('dispatch worker'), new_session=worker%separate_session)
                call wait_for_worker('worker.txt')
                if( prg == 'worker_hang' ) call worker%await_final_status()
                call worker%destroy()
            case('interrupt')
                call wait_for_worker('../worker_hang/worker.txt')
                rc = c_kill(dispatcher_pid, SIGINT)
                call hang
        end select
    end subroutine probe_route

    subroutine execute_worker( self, cline )
        use, intrinsic :: iso_c_binding, only: c_char, c_ptr, c_loc, c_null_char, c_null_ptr
        use simple_posix,                only: c_execv, c_perror
        use simple_syslib,               only: self_exe_path
        class(probe_worker), intent(inout) :: self
        class(cmdline),      intent(inout) :: cline
        character(kind=c_char,len=:), allocatable, target :: path, test_arg, mode_arg
        type(c_ptr)    :: argv(4)
        type(string)   :: exe
        integer(c_int) :: rc
        if( .not. self%separate_session )then
            call wait_in_worker()
            return
        endif
        ! Process snapshots see the environment at exec, not a setenv made after the dispatcher's fork.
        exe = self_exe_path()
        path = exe%to_char()//c_null_char
        test_arg = 'test=forked_process'//c_null_char
        mode_arg = WORKER_ARG//c_null_char
        argv = [c_loc(path), c_loc(test_arg), c_loc(mode_arg), c_null_ptr]
        rc = c_execv(path, argv)
        if( rc /= 0 ) call c_perror('dispatcher worker execv'//c_null_char)
        error stop 'dispatcher worker did not start'
    end subroutine execute_worker

    subroutine run_dispatch_worker_if_requested()
        character(len=64) :: arg
        if( command_argument_count() /= 2 ) return
        call get_command_argument(2, arg)
        if( arg /= WORKER_ARG ) return
        if( c_kill(-c_getpid(), 0_c_int) /= 0 ) error stop 'worker did not establish its own group'
        call wait_in_worker()
    end subroutine run_dispatch_worker_if_requested

    subroutine wait_in_worker()
        use simple_syslib, only: simple_atomic_replace
        integer :: unit, i, rc
        open(newunit=unit, file='worker.tmp', action='write', status='replace')
        write(unit,'(i0)') c_getpid()
        close(unit)
        call simple_atomic_replace('worker.tmp', 'worker.txt')
        ! Bound the lifetime even if the dispatcher misses this process.
        do i = 1, 300
            rc = c_usleep(100000)
        enddo
        error stop 'worker outlived its dispatch probe'
    end subroutine wait_in_worker

    subroutine wait_for_worker( path )
        character(len=*), intent(in) :: path
        integer :: attempt, rc
        logical :: ready
        do attempt = 1, 150
            inquire(file=path, exist=ready)
            if( ready ) return
            rc = c_usleep(10000)
        enddo
        error stop 'worker did not establish its separate session'
    end subroutine wait_for_worker

    subroutine hang
        integer(c_int) :: rc
        do
            rc = c_usleep(100000)
        enddo
    end subroutine hang

    ! the processes of execution i still alive, allowing those just killed two seconds to end
    integer function left_after_wait( dispatcher, i )
        class(test_dispatcher), intent(in) :: dispatcher
        integer,                intent(in) :: i
        integer(c_int) :: rc
        integer        :: itry
        do itry = 1, 20
            left_after_wait = dispatcher%processes_left(i)
            if( left_after_wait == 0 ) return
            rc = c_usleep(100000)
        enddo
    end function left_after_wait

    ! no process is left in the group the probe of dir led (its pid, written to pgid.txt)
    logical function group_gone( dir, pid_file )
        character(len=*),           intent(in) :: dir
        character(len=*), optional, intent(in) :: pid_file
        character(len=:), allocatable :: path
        integer(c_int) :: rc
        integer        :: funit, ios, pgid, itry
        group_gone = .false.
        path = trim(dir)//'/pgid.txt'
        if( present(pid_file) ) path = trim(dir)//'/'//pid_file
        open(newunit=funit, file=path, action='read', status='old', iostat=ios)
        if( ios /= 0 ) return
        read(funit,*,iostat=ios) pgid
        close(funit)
        if( ios /= 0 ) return
        if( pgid <= 1 ) return
        ! signal 0 tests for existence: it fails when the group has no process left; a process
        ! killed a moment ago may still wait to be reaped, so allow it two seconds
        do itry = 1, 20
            group_gone = c_kill(-int(pgid, c_pid_t), 0_c_int) /= 0
            if( group_gone ) return
            rc = c_usleep(100000)
        enddo
    end function group_gone

end module simple_test_dispatch_tester
