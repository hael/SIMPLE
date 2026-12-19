!@descr: unit tests for simple_persistent_worker_server
module simple_persistent_worker_server_tester
use, intrinsic :: iso_c_binding,            only: c_char, c_ptr, c_funloc, c_loc, c_f_pointer, c_null_char, c_associated
use simple_posix,                           only: c_pthread_t, c_pthread_create, c_pthread_join, c_pthread_cancel, c_thread_finished, &
    &c_run_worker_script, c_usleep, c_kill, c_signal, sig_ign, SIGTERM
use simple_syslib,                          only: del_file, file_exists, get_process_id
use simple_string_utils,                    only: int2str
use simple_persistent_worker_server,        only: persistent_worker, persistent_worker_server, TCP_BUFSZ,&
    &forget_inherited_persistent_worker
use simple_test_utils,                      only: assert_true, assert_false, assert_int, assert_string_eq
use simple_persistent_worker_message_task,  only: qsys_persistent_worker_message_task
use simple_persistent_worker_message_types, only: WORKER_HEARTBEAT_MSG, WORKER_TERMINATE_MSG
use simple_string,                          only: string
implicit none

integer, parameter :: TEST_NWORKERS           = 1
integer, parameter :: TEST_NTHR_WORKERS       = 1
integer, parameter :: MAX_QUEUE_FILL_ATTEMPTS = 1200

public  :: run_all_persistent_worker_server_tests
private
#include "simple_local_flags.inc"

contains

    subroutine run_all_persistent_worker_server_tests()
        write(*,'(A)') '**** running all persistent worker server tests ****'

        call test_script_signals()
        call test_cancel_running_script()
        call test_module_defaults_and_constants()
        call test_server_default_state()
        call test_get_host_ips_default_empty()
        call test_new_invalid_args_do_not_start()
        call test_new_client_only_valid_address_parse()
        call test_new_client_only_invalid_address_rejected()
        call test_new_and_kill_lifecycle()
        call test_previous_heartbeat_layout()
        call test_new_is_idempotent_while_running()
        call test_mark_worker_slots_launch_pending_sets_flags()
        call test_claim_warmup_marks_launch_pending_and_clears_requests()
        call test_startup_pending_prevents_duplicate_warmup_claim()
        call test_queue_task_priority_requests()
        call test_queue_task_eventually_rejects_when_full()
        call test_forget_inherited_persistent_worker()

        write(*,'(A)') '**** persistent worker server tests done ****'
    end subroutine run_all_persistent_worker_server_tests

    subroutine test_script_signals()
        use, intrinsic :: iso_c_binding, only: c_funptr
        character(len=:), allocatable :: script
        type(c_funptr) :: previous, ignored
        integer        :: unit, rc
        script = 'worker signals '//int2str(get_process_id())//'.sh'
        open(newunit=unit, file=script, status='new', action='write')
        write(unit,'(A)') 'kill -TERM $$', 'exit 31'
        close(unit)
        previous = c_signal(SIGTERM, sig_ign())
        rc = c_run_worker_script(script//c_null_char)
        ignored = c_signal(SIGTERM, previous)
        call del_file(script)
        call assert_int(128 + SIGTERM, rc, 'a script can be terminated even when its parent ignores SIGTERM')
    end subroutine test_script_signals

    ! The thread must be joinable after cancellation even though no result was published.
    subroutine test_cancel_running_script()
        character(len=:),                allocatable :: script, marker
        character(kind=c_char, len=128), target      :: path
        type(c_pthread_t) :: thread
        type(c_ptr)       :: retval
        integer           :: i, unit, rc, pid, ios
        write(*,'(A)') 'test_cancel_running_script'
        script = 'cancel worker '//int2str(get_process_id())//'.sh'
        marker = script//'.pid'
        path   = script//c_null_char
        open(newunit=unit, file=script, status='new', action='write')
        write(unit,'(A)') 'echo $$ > "$0.pid"'
        write(unit,'(A)') 'exec sleep 5'
        close(unit)
        rc = c_pthread_create(thread, c_funloc(run_script), c_loc(path))
        call assert_int(0, rc, 'worker thread starts')
        if( rc == 0 )then
            pid = 0
            do i = 1, 200
                if( file_exists(marker) )then
                    open(newunit=unit, file=marker, status='old', action='read')
                    read(unit,*,iostat=ios) pid
                    close(unit)
                    if( ios == 0 ) exit
                endif
                rc = c_usleep(10000)
            enddo
            call assert_true(pid > 1, 'script started with its path as one argument')
            rc = c_pthread_cancel(thread)
            call assert_int(0, rc, 'worker accepts cancellation')
            do i = 1, 200
                if( c_thread_finished(thread) /= 0 ) exit
                rc = c_usleep(10000)
            enddo
            call assert_true(c_thread_finished(thread) > 0, 'cancellation wakes the join loop before the script finishes')
            rc = c_pthread_join(thread, retval)
            call assert_int(0, rc, 'cancelled thread joins')
            call assert_true(c_associated(retval), 'the thread was cancelled')
            call assert_true(c_thread_finished(thread) < 0, 'a joined thread has no completion state')
            call assert_true(c_pthread_cancel(thread) /= 0, 'a joined thread cannot be cancelled')
            call assert_true(c_pthread_join(thread, retval) /= 0, 'a second join returns an error')
            if( pid > 1 ) call assert_true(c_kill(pid, 0) /= 0, 'the worker reaped the script')
        endif
        if( file_exists(marker) ) call del_file(marker)
        call del_file(script)
    end subroutine test_cancel_running_script

    subroutine run_script( arg ) bind(c)
        type(c_ptr),            value   :: arg
        character(kind=c_char), pointer :: path(:)
        integer :: rc
        call c_f_pointer(arg, path, [128])
        rc = c_run_worker_script(path)
    end subroutine run_script

    subroutine test_module_defaults_and_constants()
        write(*,'(A)') 'test_module_defaults_and_constants'
        ! These constants are part of the server-worker wire protocol; their
        ! values must be fixed and consistent with the worker-side definitions.
        call assert_int(1460, TCP_BUFSZ, 'TCP_BUFSZ should be 1460 bytes')
        call assert_int(0, persistent_worker%n_workers, 'persistent_worker singleton n_workers default should be 0')
        call assert_int(0, persistent_worker%nthr_per_worker, 'persistent_worker singleton nthr_per_worker default should be 0')
        call assert_false(associated(persistent_worker%server), 'persistent_worker singleton server pointer default should be null')
    end subroutine test_module_defaults_and_constants

    subroutine test_server_default_state()
        type(persistent_worker_server) :: server
        write(*,'(A)') 'test_server_default_state'
        call assert_int(0, server%get_port(), 'default get_port() should be 0')
        call assert_false(server%is_running(), 'default is_running() should be false')
        call assert_int(0, server%n_workers, 'default n_workers should be 0')
        call assert_int(0, server%nthr_workers, 'default nthr_workers should be 0')
        call assert_int(0, server%job_count, 'default job_count should be 0')
        call assert_false(associated(server%worker_data), 'default worker_data should not be associated')
        call assert_false(associated(server%listener_args), 'default listener_args should not be associated')
    end subroutine test_server_default_state

    subroutine test_get_host_ips_default_empty()
        type(persistent_worker_server) :: server
        write(*,'(A)') 'test_get_host_ips_default_empty'
        call assert_string_eq('', server%get_host_ips(), 'default get_host_ips() should be empty')
    end subroutine test_get_host_ips_default_empty

    subroutine test_new_invalid_args_do_not_start()
        type(persistent_worker_server) :: server
        write(*,'(A)') 'test_new_invalid_args_do_not_start'
        ! Invalid arguments to new() should not start the server or allocate resources.
        call server%new(0, TEST_NTHR_WORKERS)
        call assert_false(server%is_running(), 'new(n_workers=0,...) should not start the server')
        call assert_int(0, server%get_port(), 'port should remain 0 when new() rejects n_workers=0')
        call assert_false(associated(server%worker_data), 'worker_data should remain unassociated for invalid n_workers')
        call assert_false(associated(server%listener_args), 'listener_args should remain unassociated for invalid n_workers')
        call server%new(TEST_NWORKERS, 0)
        call assert_false(server%is_running(), 'new(...,nthr_workers=0) should not start the server')
        call assert_int(0, server%get_port(), 'port should remain 0 when new() rejects nthr_workers=0')
        call assert_false(associated(server%worker_data), 'worker_data should remain unassociated for invalid nthr_workers')
        call assert_false(associated(server%listener_args), 'listener_args should remain unassociated for invalid nthr_workers')
        call server%kill()
    end subroutine test_new_invalid_args_do_not_start

    subroutine test_new_and_kill_lifecycle()
        type(persistent_worker_server) :: server
        integer                        :: port
        integer(8)                     :: t0, t1, trate
        write(*,'(A)') 'test_new_and_kill_lifecycle'
        call server%new(TEST_NWORKERS, TEST_NTHR_WORKERS)
        call assert_true(server%is_running(), 'new() should start the listener thread')
        port = server%get_port()
        call assert_true(port > 0, 'new() should publish a positive listen port')
        call assert_true(associated(server%worker_data), 'new() should associate worker_data')
        call assert_true(associated(server%listener_args), 'new() should associate listener_args')
        call assert_int(TEST_NWORKERS, server%n_workers, 'new() should persist requested n_workers')
        call assert_int(TEST_NTHR_WORKERS, server%nthr_workers, 'new() should persist requested nthr_workers')
        call system_clock(t0, trate)
        call server%kill()
        call system_clock(t1)
        call assert_true(real(t1-t0)/real(trate) < 0.5, 'kill() with no workers connected returns at once (no fixed wait)')
        call assert_false(server%is_running(), 'kill() should stop the listener thread')
        call assert_int(0, server%get_port(), 'kill() should reset port to 0')
        call assert_false(associated(server%worker_data), 'kill() should deassociate worker_data')
        call assert_false(associated(server%listener_args), 'kill() should deassociate listener_args')
        call assert_int(0, server%nthr_workers, 'kill() should reset nthr_workers to 0')
        call assert_int(0, server%job_count, 'kill() should reset job_count to 0')
    end subroutine test_new_and_kill_lifecycle

    subroutine test_previous_heartbeat_layout()
        type(persistent_worker_server) :: server
        character(len=:), allocatable :: request
        character(kind=c_char) :: reply(TCP_BUFSZ)
        integer                :: nread
        logical                :: sent
        write(*,'(A)') 'test_previous_heartbeat_layout'
        call server%new(TEST_NWORKERS, TEST_NTHR_WORKERS)
        ! The old record was six 32-bit integers followed by a 256-byte UID.
        request = transfer([WORKER_HEARTBEAT_MSG, 1, 1700000000, 0, 1, 0], repeat(' ', 24))//repeat(' ', 256)
        call server%ipc_socket_client%send_recv_msg(request, reply, sent, nread)
        call assert_true(sent .and. nread >= 4, 'listener replies to a previous-format heartbeat')
        if( nread >= 4 ) call assert_int(WORKER_TERMINATE_MSG, transfer(reply, 0), 'incompatible worker must stop')
        call assert_int(0, server%get_n_active_workers(), 'incompatible worker was never registered')
        call server%kill()
    end subroutine test_previous_heartbeat_layout

    ! a forked stream stage forgets the server its parent started: the singleton no longer points
    ! at it, and the call is harmless when repeated (no server is started here, so no thread runs)
    subroutine test_forget_inherited_persistent_worker()
        type(persistent_worker_server), pointer :: server
        write(*,'(A)') 'test_forget_inherited_persistent_worker'
        allocate(server)
        persistent_worker%server          => server
        persistent_worker%n_workers       = TEST_NWORKERS
        persistent_worker%nthr_per_worker = TEST_NTHR_WORKERS
        persistent_worker%launch_backend  = string('local')
        call forget_inherited_persistent_worker()
        call assert_false(associated(persistent_worker%server), 'the singleton forgets the server')
        call assert_int(0, persistent_worker%n_workers,       'and its worker slots')
        call assert_int(0, persistent_worker%nthr_per_worker, 'and its threads per worker')
        call forget_inherited_persistent_worker()
        call assert_false(associated(persistent_worker%server), 'a repeated call is harmless')
        deallocate(server)
    end subroutine test_forget_inherited_persistent_worker

    subroutine test_new_client_only_valid_address_parse()
        type(persistent_worker_server) :: server
        write(*,'(A)') 'test_new_client_only_valid_address_parse'
        call server%new(TEST_NWORKERS, TEST_NTHR_WORKERS, string('127.0.0.1:34567'))
        call assert_int(34567, server%get_port(), 'client_only new() should parse and publish port')
        call assert_string_eq('127.0.0.1', server%get_host_ips(), 'client_only new() should parse and publish host ips')
        call server%kill()
    end subroutine test_new_client_only_valid_address_parse

    subroutine test_new_client_only_invalid_address_rejected()
        type(persistent_worker_server) :: server
        write(*,'(A)') 'test_new_client_only_invalid_address_rejected'
        call server%new(TEST_NWORKERS, TEST_NTHR_WORKERS, string('invalid_address_without_port'))
        call assert_int(0, server%get_port(), 'client_only new() should reject invalid address without port separator')
        call assert_string_eq('', server%get_host_ips(), 'client_only new() should clear host ips on invalid address')
        call server%kill()
    end subroutine test_new_client_only_invalid_address_rejected

    subroutine test_new_is_idempotent_while_running()
        type(persistent_worker_server) :: server
        integer                        :: first_port
        write(*,'(A)') 'test_new_is_idempotent_while_running'
        call server%new(TEST_NWORKERS, TEST_NTHR_WORKERS)
        call assert_true(server%is_running(), 'server should be running before idempotency check')
        first_port = server%get_port()
        call server%new(TEST_NWORKERS + 1, TEST_NTHR_WORKERS + 1)
        call assert_true(server%is_running(), 'second new() call should leave server running')
        call assert_int(first_port, server%get_port(), 'second new() call should not rebind or change port')
        call assert_int(TEST_NWORKERS, server%n_workers, 'second new() call should keep original n_workers')
        call assert_int(TEST_NTHR_WORKERS, server%nthr_workers, 'second new() call should keep original nthr_workers')
        call server%kill()
    end subroutine test_new_is_idempotent_while_running

    subroutine test_mark_worker_slots_launch_pending_sets_flags()
        integer, allocatable :: worker_ids(:)
        type(persistent_worker_server) :: server
        write(*,'(A)') 'test_mark_worker_slots_launch_pending_sets_flags'
        call server%new(TEST_NWORKERS, TEST_NTHR_WORKERS, string('127.0.0.1:34567'))
        call assert_true(associated(server%worker_data), 'client_only new() should allocate worker_data')
        call assert_false(server%worker_data%launch_pending_worker_ids(1), 'slot 1 should not be pending before marking')
        allocate(worker_ids(2))
        worker_ids = [1, TEST_NWORKERS + 10]
        call server%mark_worker_slots_launch_pending(worker_ids)
        call assert_true(server%worker_data%launch_pending_worker_ids(1), 'slot 1 should be pending after marking')
        call server%kill()
        deallocate(worker_ids)
    end subroutine test_mark_worker_slots_launch_pending_sets_flags

    subroutine test_claim_warmup_marks_launch_pending_and_clears_requests()
        integer, allocatable :: claimed_ids(:)
        type(persistent_worker_server) :: server
        integer                        :: n_claimed
        write(*,'(A)') 'test_claim_warmup_marks_launch_pending_and_clears_requests'
        call server%new(TEST_NWORKERS, TEST_NTHR_WORKERS, string('127.0.0.1:34567'))
        call assert_true(associated(server%worker_data), 'client_only new() should allocate worker_data')
        server%worker_data%n_warmup_worker_ids = 1
        server%worker_data%warmup_worker_ids(1) = 1
        call server%claim_warmup_worker_ids(claimed_ids, n_claimed)
        call assert_int(1, n_claimed, 'claim_warmup_worker_ids should return one claimed worker')
        call assert_int(1, claimed_ids(1), 'claimed worker id should match queued warmup slot')
        call assert_true(server%worker_data%launch_pending_worker_ids(1), 'claimed warmup slot should become launch-pending')
        call assert_int(0, server%worker_data%n_warmup_worker_ids, 'warmup request count should be cleared after claim')
        call assert_int(0, server%worker_data%warmup_worker_ids(1), 'claimed warmup slot should be cleared after claim')
        call server%kill()
        if( allocated(claimed_ids) ) deallocate(claimed_ids)
    end subroutine test_claim_warmup_marks_launch_pending_and_clears_requests

    subroutine test_startup_pending_prevents_duplicate_warmup_claim()
        integer, allocatable :: startup_ids(:), claimed_ids(:)
        type(persistent_worker_server)            :: server
        type(qsys_persistent_worker_message_task) :: task
        integer                                   :: n_claimed
        logical                                   :: queued
        write(*,'(A)') 'test_startup_pending_prevents_duplicate_warmup_claim'
        call server%new(TEST_NWORKERS, TEST_NTHR_WORKERS, enable_warmup_cooldown=.true.)
        call assert_true(server%is_running(), 'server must be running for startup pending warmup regression test')
        allocate(startup_ids(1))
        startup_ids = [1]
        call server%mark_worker_slots_launch_pending(startup_ids)
        call build_test_task(task, '/tmp/pw_startup_pending.sh', 1)
        queued = server%queue_task(task, string('norm'))
        call assert_true(queued, 'queue_task should accept work while startup slot is pending')
        call server%claim_warmup_worker_ids(claimed_ids, n_claimed)
        call assert_int(0, n_claimed, 'startup pending slots should suppress duplicate warmup requests before first heartbeat')
        call server%kill()
        deallocate(startup_ids)
        if( allocated(claimed_ids) ) deallocate(claimed_ids)
    end subroutine test_startup_pending_prevents_duplicate_warmup_claim

    subroutine test_queue_task_priority_requests()
        type(persistent_worker_server)            :: server
        type(qsys_persistent_worker_message_task) :: task
        logical                                   :: queued
        write(*,'(A)') 'test_queue_task_priority_requests'
        call server%new(TEST_NWORKERS, TEST_NTHR_WORKERS)
        call assert_true(server%is_running(), 'server must be running for queue_task priority tests')
        call build_test_task(task, '/tmp/pw_high.sh', 1)
        queued = server%queue_task(task, string('high'))
        call assert_true(queued, 'queue_task(high) should be accepted while queue has capacity')
        call build_test_task(task, '/tmp/pw_norm.sh', 1)
        queued = server%queue_task(task, string('norm'))
        call assert_true(queued, 'queue_task(norm) should be accepted while queue has capacity')
        call build_test_task(task, '/tmp/pw_low.sh', 1)
        queued = server%queue_task(task, string('low'))
        call assert_true(queued, 'queue_task(low) should be accepted while queue has capacity')
        call build_test_task(task, '/tmp/pw_unknown.sh', 1)
        queued = server%queue_task(task, string('unexpected_priority'))
        call assert_true(queued, 'queue_task(unknown priority) should be accepted while queue has capacity')
        call server%kill()
    end subroutine test_queue_task_priority_requests

    subroutine test_queue_task_eventually_rejects_when_full()
        type(persistent_worker_server)            :: server
        type(qsys_persistent_worker_message_task) :: task
        logical                                   :: queued
        integer                                   :: i, success_count, first_failure_index
        write(*,'(A)') 'test_queue_task_eventually_rejects_when_full'
        call server%new(TEST_NWORKERS, TEST_NTHR_WORKERS)
        call assert_true(server%is_running(), 'server must be running for queue saturation test')
        success_count        = 0
        first_failure_index  = 0
        do i = 1, MAX_QUEUE_FILL_ATTEMPTS
            call build_test_task(task, '/tmp/pw_fill.sh', 1)
            queued = server%queue_task(task, string('norm'))
            if( queued ) then
                success_count = success_count + 1
            else
                first_failure_index = i
                exit
            end if
        end do
        call assert_true(success_count > 0, 'queue saturation test should accept at least one task before rejection')
        call assert_true(first_failure_index > 0, 'queue saturation test should eventually observe queue_task rejection')
        if( first_failure_index > 0 ) then
            call assert_int(success_count + 1, first_failure_index, 'first failure should follow the last accepted insertion')
        end if
        call server%kill()
    end subroutine test_queue_task_eventually_rejects_when_full

    subroutine build_test_task(task, script_path, nthr)
        type(qsys_persistent_worker_message_task), intent(inout) :: task
        character(len=*),                          intent(in)    :: script_path
        integer,                                   intent(in)    :: nthr
        call task%new()
        task%script_path = script_path
        task%nthr        = nthr
    end subroutine build_test_task

end module simple_persistent_worker_server_tester
