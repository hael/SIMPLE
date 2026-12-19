!@descr: SIMPLE interfaces to native descriptors, processes and pthreads
module simple_posix
use, intrinsic :: iso_c_binding, only: c_int, c_char, c_ptr, c_funptr, c_size_t, c_null_ptr, c_int64_t
implicit none

public :: c_pid_t, c_getpid, c_fork, c_execv, c_setsid, c_kill, c_exit, c_perror, c_signal, sig_ign, c_child_exited
public :: SIGINT, SIGTERM, SIGKILL, SIGHUP, EAGAIN, EWOULDBLOCK, EINTR, EPIPE
public :: c_usleep, c_pipe, c_close, c_read, c_write, c_dup2, c_open_log
public :: process_sample, c_process_samples
public :: c_socket, c_connect, c_bind, c_listen, c_accept, c_send, c_server_ips
public :: c_pthread_t, c_pthread_create, c_pthread_join, c_pthread_cancel, c_thread_finished, c_run_worker_script
public :: c_pthread_mutex_t, c_pthread_mutex_init, c_pthread_mutex_destroy, c_pthread_mutex_lock, c_pthread_mutex_unlock
private

integer, parameter :: c_pid_t = c_int

! These values come from the system headers in simple_posix.c.
integer(c_int), bind(c, name="simple_sigint"), protected      :: SIGINT
integer(c_int), bind(c, name="simple_sigterm"), protected     :: SIGTERM
integer(c_int), bind(c, name="simple_sigkill"), protected     :: SIGKILL
integer(c_int), bind(c, name="simple_sighup"), protected      :: SIGHUP
integer(c_int), bind(c, name="simple_eagain"), protected      :: EAGAIN
integer(c_int), bind(c, name="simple_ewouldblock"), protected :: EWOULDBLOCK
integer(c_int), bind(c, name="simple_eintr"), protected       :: EINTR
integer(c_int), bind(c, name="simple_epipe"), protected       :: EPIPE

type, bind(c) :: process_sample
    integer(c_int)     :: pid, sid, mark
    integer(c_int64_t) :: cpu_ns, rss
end type process_sample

! Each handle has one owner, which joins the thread or destroys the mutex.
type, bind(c) :: c_pthread_t
    private
    type(c_ptr) :: handle = c_null_ptr
end type c_pthread_t

type, bind(c) :: c_pthread_mutex_t
    private
    type(c_ptr) :: handle = c_null_ptr
end type c_pthread_mutex_t

interface

    function c_getpid() result(rc) bind(c, name="getpid")
        import :: c_int
        integer(c_int) :: rc
    end function c_getpid

    function c_fork() result(rc) bind(c, name="fork")
        import :: c_int
        integer(c_int) :: rc
    end function c_fork

    function c_execv(path, argv) result(rc) bind(c, name="execv")
        import :: c_char, c_ptr, c_int
        character(kind=c_char), intent(in) :: path(*)
        type(c_ptr),            intent(in) :: argv(*)
        integer(c_int) :: rc
    end function c_execv

    function c_setsid() result(rc) bind(c, name="setsid")
        import :: c_int
        integer(c_int) :: rc
    end function c_setsid

    function c_kill(pid, sig) result(rc) bind(c, name="kill")
        import :: c_int
        integer(c_int), value :: pid
        integer(c_int), value :: sig
        integer(c_int) :: rc
    end function c_kill

    subroutine c_exit(status) bind(c, name="exit")
        import :: c_int
        integer(c_int), value :: status
    end subroutine c_exit

    subroutine c_perror(message) bind(c, name="perror")
        import :: c_char
        character(kind=c_char), intent(in) :: message(*)
    end subroutine c_perror

    function c_signal(sig, handler) result(rc) bind(c, name="simple_signal")
        import :: c_funptr, c_int
        integer(c_int), value :: sig
        type(c_funptr), value :: handler
        type(c_funptr) :: rc
    end function c_signal

    function sig_ign() result(rc) bind(c, name="simple_sig_ign")
        import :: c_funptr
        type(c_funptr) :: rc
    end function sig_ign

    function c_child_exited(pid) result(rc) bind(c, name="simple_child_exited")
        import :: c_int
        integer(c_int), value :: pid
        integer(c_int) :: rc
    end function c_child_exited

    function c_usleep(usec) result(rc) bind(c, name="usleep")
        import :: c_int
        integer(c_int), value :: usec
        integer(c_int) :: rc
    end function c_usleep

    function c_pipe(fds) result(rc) bind(c, name="pipe")
        import :: c_int
        integer(c_int), intent(out) :: fds(2)
        integer(c_int) :: rc
    end function c_pipe

    function c_close(fd) result(rc) bind(c, name="close")
        import :: c_int
        integer(c_int), value :: fd
        integer(c_int) :: rc
    end function c_close

    function c_read(fd, buf, n) result(rc) bind(c, name="read")
        import :: c_size_t, c_int, c_ptr
        integer(c_int),    value :: fd
        type(c_ptr),       value :: buf
        integer(c_size_t), value :: n
        integer(c_size_t) :: rc
    end function c_read

    function c_write(fd, buf, n) result(rc) bind(c, name="write")
        import :: c_size_t, c_int, c_ptr
        integer(c_int),    value :: fd
        type(c_ptr),       value :: buf
        integer(c_size_t), value :: n
        integer(c_size_t) :: rc
    end function c_write

    function c_send(fd, buf, n) result(rc) bind(c, name="simple_send")
        import :: c_size_t, c_int, c_ptr
        integer(c_int),    value :: fd
        type(c_ptr),       value :: buf
        integer(c_size_t), value :: n
        integer(c_size_t) :: rc
    end function c_send

    function c_dup2(fd, dest) result(rc) bind(c, name="dup2")
        import :: c_int
        integer(c_int), value :: fd
        integer(c_int), value :: dest
        integer(c_int) :: rc
    end function c_dup2

    function c_open_log(path) result(rc) bind(c, name="simple_open_log")
        import :: c_int, c_char
        character(kind=c_char), intent(in) :: path(*)
        integer(c_int) :: rc
    end function c_open_log

    function c_process_samples(prefix, rows, capacity) result(n) bind(c, name="simple_process_samples")
        import :: c_int, c_char, process_sample
        character(kind=c_char), intent(in)  :: prefix(*)
        type(process_sample),   intent(out) :: rows(*)
        integer(c_int), value :: capacity
        integer(c_int) :: n
    end function c_process_samples

    function c_socket() result(rc) bind(c, name="simple_tcp_socket")
        import :: c_int
        integer(c_int) :: rc
    end function c_socket

    function c_connect(fd, ip, port, timeout_ms) result(rc) bind(c, name="simple_tcp_connect")
        import :: c_int, c_char
        integer(c_int), value :: fd
        character(kind=c_char), intent(in) :: ip(*)
        integer(c_int), value :: port
        integer(c_int), value :: timeout_ms
        integer(c_int) :: rc
    end function c_connect

    function c_bind(fd, port) result(rc) bind(c, name="simple_tcp_bind")
        import :: c_int
        integer(c_int), value :: fd
        integer(c_int), value :: port
        integer(c_int) :: rc
    end function c_bind

    function c_listen(fd, backlog) result(rc) bind(c, name="listen")
        import :: c_int
        integer(c_int), value :: fd
        integer(c_int), value :: backlog
        integer(c_int) :: rc
    end function c_listen

    function c_accept(fd) result(rc) bind(c, name="simple_accept")
        import :: c_int
        integer(c_int), value :: fd
        integer(c_int) :: rc
    end function c_accept

    function c_server_ips(buf, capacity) result(rc) bind(c, name="simple_server_ips")
        import :: c_int, c_char
        character(kind=c_char), intent(out) :: buf(*)
        integer(c_int), value :: capacity
        integer(c_int) :: rc
    end function c_server_ips

    function c_pthread_create(thread, start_routine, arg) result(rc) bind(c, name="simple_thread_create")
        import :: c_int, c_pthread_t, c_funptr, c_ptr
        type(c_pthread_t), intent(inout) :: thread
        type(c_funptr), value :: start_routine
        type(c_ptr),    value :: arg
        integer(c_int) :: rc
    end function c_pthread_create

    function c_pthread_join(thread, retval) result(rc) bind(c, name="simple_thread_join")
        import :: c_int, c_pthread_t, c_ptr
        type(c_pthread_t), intent(inout) :: thread
        type(c_ptr),       intent(out)   :: retval
        integer(c_int) :: rc
    end function c_pthread_join

    function c_pthread_cancel(thread) result(rc) bind(c, name="simple_thread_cancel")
        import :: c_int, c_pthread_t
        type(c_pthread_t), intent(in) :: thread
        integer(c_int) :: rc
    end function c_pthread_cancel

    function c_thread_finished(thread) result(rc) bind(c, name="simple_thread_finished")
        import :: c_int, c_pthread_t
        type(c_pthread_t), intent(in) :: thread
        integer(c_int) :: rc
    end function c_thread_finished

    function c_run_worker_script(path) result(rc) bind(c, name="simple_run_worker_script")
        import :: c_int, c_char
        character(kind=c_char), intent(in) :: path(*)
        integer(c_int) :: rc
    end function c_run_worker_script

    function c_pthread_mutex_init(mutex) result(rc) bind(c, name="simple_mutex_init")
        import :: c_int, c_pthread_mutex_t
        type(c_pthread_mutex_t), intent(inout) :: mutex
        integer(c_int) :: rc
    end function c_pthread_mutex_init

    function c_pthread_mutex_destroy(mutex) result(rc) bind(c, name="simple_mutex_destroy")
        import :: c_int, c_pthread_mutex_t
        type(c_pthread_mutex_t), intent(inout) :: mutex
        integer(c_int) :: rc
    end function c_pthread_mutex_destroy

    function c_pthread_mutex_lock(mutex) result(rc) bind(c, name="simple_mutex_lock")
        import :: c_int, c_pthread_mutex_t
        type(c_pthread_mutex_t), intent(in) :: mutex
        integer(c_int) :: rc
    end function c_pthread_mutex_lock

    function c_pthread_mutex_unlock(mutex) result(rc) bind(c, name="simple_mutex_unlock")
        import :: c_int, c_pthread_mutex_t
        type(c_pthread_mutex_t), intent(in) :: mutex
        integer(c_int) :: rc
    end function c_pthread_mutex_unlock

end interface

end module simple_posix
