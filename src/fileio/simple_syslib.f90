!@descr: System utilities & POSIX/OS wrappers
module simple_syslib
use simple_defs
use simple_defs_environment, only: SIMPLE_IO_NSTREAMS
use simple_defs_fname
use simple_error
use simple_string
use simple_string_utils
use, intrinsic :: iso_fortran_env
use, intrinsic :: iso_c_binding
implicit none
! the bind(c) interfaces stay default-public: gfortran warns when a symbol
! carrying a binding label is marked PRIVATE
private :: syslib_c_path

type, bind(C) :: memory_sample
    real(c_double)     :: elapsed = 0
    integer(c_int64_t) :: current_rss = -1, peak_rss = -1, footprint = -1
    integer(c_int64_t) :: lifetime = -1, interval = -1 ! high-water marks of the kind below; -1 when unread
    integer(c_int)     :: kind = 0                     ! 0 missing, 1 footprint, 2 resident set
end type
! local version of throw_hard to enable public feature
#define THROW_ERROR(msg) call simple_exception(msg, __FILENAME__ , __LINE__)

!> glibc interface CONFORMING TO POSIX.1-2001, POSIX.1-2008, SVr4, 4.3BSD.
interface

    function c_sync_file_path(path) bind(c, name="simple_sync_file_path")
        import :: c_char, c_int
        character(kind=c_char), dimension(*), intent(in) :: path
        integer(c_int) :: c_sync_file_path
    end function c_sync_file_path

    function c_sync_directory_path(path) bind(c, name="simple_sync_directory_path")
        import :: c_char, c_int
        character(kind=c_char), dimension(*), intent(in) :: path
        integer(c_int) :: c_sync_directory_path
    end function c_sync_directory_path

    function c_atomic_replace_path(source, destination) bind(c, name="simple_atomic_replace_path")
        import :: c_char, c_int
        character(kind=c_char), dimension(*), intent(in) :: source, destination
        integer(c_int) :: c_atomic_replace_path
    end function c_atomic_replace_path

    function rmdir(dirname) bind(C, name="rmdir")
        use, intrinsic :: iso_c_binding
        character(c_char), dimension(*), intent(in) :: dirname
        integer(c_int) :: rmdir
    end function rmdir

#if !defined(_WIN32)
    !! unlink() deletes a name from the filesystem. On success, zero is
    !! returned. On error, -1 is returned and errno is set.
    function unlink(pathname) bind(C, name="unlink")
        use, intrinsic :: iso_c_binding
        character(c_char), dimension(*), intent(in) :: pathname
        integer(c_int) :: unlink
    end function unlink
#endif

    !! mkdir() attempts to create a directory named pathname. mkdir returns zero
    !! on success, or -1 if an error occurred (in which case, errno is set
    !! appropriately). If errno equals EEXIST pathname already exists (not
    !! necessarily as a directory). This includes the case where pathname is a
    !! symbolic link, dangling or not.
    function mkdir(path,mode) bind(c,name="mkdir")
        use, intrinsic :: iso_c_binding
        character(kind=c_char,len=1), dimension(*), intent(in) :: path
        integer(c_int16_t), value :: mode
        integer(c_int) :: mkdir
    end function mkdir

    !! symlink() creates a symbolic link named linkpath to target. On success,
    !! zero is returned. On error, -1 is returned, and errno is set
    !! appropriately.
    function symlink(target_path, link_path) bind(c,name="symlink")
        use, intrinsic :: iso_c_binding
        character(kind=c_char,len=1), dimension(*), intent(in) :: target_path
        character(kind=c_char,len=1), dimension(*), intent(in) :: link_path
        integer(c_int) :: symlink
    end function symlink

    ! !!  sync() causes all buffered modifications to file metadata and data to be
    ! !!  written to the underlying filesystems.
    function fsync (fd) bind(c,name="fsync")
        use iso_c_binding, only: c_int
        integer(c_int), value :: fd
        integer(c_int) :: fsync
    end function fsync

    ! For float parsing only!
    function sscanf(str, fmt, val) bind(C, name="sscanf")
        use iso_c_binding, only: c_int, c_char, c_float
        character(kind=c_char,len=1), dimension(*), intent(in)  :: str, fmt
        real(kind=c_float),                         intent(out) :: val
        integer(kind=c_int) :: sscanf
    end function sscanf

end interface

!> SIMPLE_POSIX.c commands
interface

    function isdir(dirname, str_len) bind(C, name="isdir")
        import
        character(c_char), dimension(*), intent(in) :: dirname
        integer(c_int),                  intent(in) :: str_len
        integer(c_int) :: isdir
    end function isdir

    function makedir(dirname, str_len) bind(C, name="makedir")
        import
        character(c_char), dimension(*), intent(in) :: dirname
        integer(c_int) :: makedir
        integer(c_int), intent(in) :: str_len
    end function makedir

    function removedir(dirname,str_len, count) bind(C, name="remove_directory")
        use, intrinsic :: iso_c_binding
        implicit none
        character(c_char), dimension(*), intent(in)    :: dirname
        integer(c_int),                  intent(in)    :: str_len
        integer(c_int),                  intent(inout) :: count
        integer(c_int) :: removedir
    end function removedir

    function list_dirs(path, str_len, list_fout, str_len_fout, count) bind(c,name="list_dirs")
        use, intrinsic :: iso_c_binding
        implicit none
        character(kind=c_char,len=1), dimension(*), intent(in)    :: path         !> input pathname
        integer(c_int),                             intent(in)    :: str_len      !> input pathname string length
        character(kind=c_char,len=1), dimension(*), intent(in)    :: list_fout    !> output list string file name
        integer(c_int),                             intent(in)    :: str_len_fout !> output list file name string length
        integer(c_int),                             intent(inout) :: count        !> return number of elements in results
        integer(c_int) :: list_dirs !> return success
    end function list_dirs

    function wait_pid(pid) bind(c,name="wait_pid")
        use, intrinsic :: iso_c_binding
        implicit none
        integer(c_int), intent(in) :: pid
        integer(c_int) :: wait_pid !> return PID of forked process
    end function wait_pid

    function touch(filename, len) bind(c,name="touch")
        use, intrinsic :: iso_c_binding
        implicit none
        character(kind=c_char,len=1), dimension(*), intent(in) :: filename
        integer(c_int),                             intent(in) :: len
        integer(c_int) :: touch !> return success of touch
    end function touch

    function get_absolute_pathname(infile, inlen, outfile, outlen) bind(c,name="get_absolute_pathname")
        use, intrinsic :: iso_c_binding
        implicit none
        character(kind=c_char,len=1), dimension(*), intent(in)    :: infile  !> input pathname
        integer(c_int),                             intent(in)    :: inlen   !> input pathname string length
        character(kind=c_char,len=1), dimension(*), intent(inout) :: outfile !> output pathname
        integer(c_int),                             intent(out)   :: outlen  !> output pathname string length
        integer(c_int) :: get_absolute_pathname !> return status
    end function get_absolute_pathname

    function get_sysinfo(HWM, totRAM, shRAM, bufRAM, peakBuf) bind(c,name="get_sysinfo")
        use, intrinsic :: iso_c_binding
        implicit none
        integer(c_long), intent(inout) :: HWM     !> high-water mark
        integer(c_long), intent(inout) :: totRAM  !> total RAM usage
        integer(c_long), intent(inout) :: shRAM   !> shared RAM usage
        integer(c_long), intent(inout) :: bufRAM  !> this process's buffered RAM
        integer(c_long), intent(inout) :: peakBuf !> this process's peak RAM usage
        integer(c_int) :: get_sysinfo
    end function get_sysinfo

    function fs_is_rotational_c(path, len) bind(c,name="simple_fs_is_rotational")
        use, intrinsic :: iso_c_binding
        implicit none
        character(kind=c_char,len=1), dimension(*), intent(in) :: path !> path on the filesystem of interest
        integer(c_int),                             intent(in) :: len  !> path string length
        integer(c_int) :: fs_is_rotational_c !> 1 rotational, 0 solid state, -1 unknown
    end function fs_is_rotational_c

    function fs_avail_bytes_c(path, len) bind(c,name="simple_fs_avail_bytes")
        use, intrinsic :: iso_c_binding
        implicit none
        character(kind=c_char,len=1), dimension(*), intent(in) :: path !> path on the filesystem of interest
        integer(c_int),                             intent(in) :: len  !> path string length
        integer(c_long_long) :: fs_avail_bytes_c !> available bytes, -1 unknown
    end function fs_avail_bytes_c

    function get_peak_rss_bytes() bind(c,name="simple_peak_rss_bytes")
        use, intrinsic :: iso_c_binding, only: c_int64_t
        implicit none
        integer(c_int64_t) :: get_peak_rss_bytes
    end function get_peak_rss_bytes

    function get_current_rss_bytes() bind(c,name="simple_current_rss_bytes")
        use, intrinsic :: iso_c_binding, only: c_int64_t
        implicit none
        integer(c_int64_t) :: get_current_rss_bytes
    end function get_current_rss_bytes

    function get_node_mem_in_use_bytes() bind(c,name="simple_node_mem_in_use_bytes")
        use, intrinsic :: iso_c_binding, only: c_int64_t
        implicit none
        integer(c_int64_t) :: get_node_mem_in_use_bytes
    end function get_node_mem_in_use_bytes

    function get_node_mem_total_bytes() bind(c,name="simple_node_mem_total_bytes")
        use, intrinsic :: iso_c_binding, only: c_int64_t
        implicit none
        integer(c_int64_t) :: get_node_mem_total_bytes
    end function get_node_mem_total_bytes

    function get_current_footprint_bytes() bind(c,name="simple_current_footprint_bytes")
        use, intrinsic :: iso_c_binding, only: c_int64_t
        implicit none
        integer(c_int64_t) :: get_current_footprint_bytes
    end function get_current_footprint_bytes

    ! kind: 0 not Linux, 1 no cgroup v2, 2 no finite limit, 3 finite, 4 the reading failed
    function get_cgroup_headroom_bytes(kind) bind(c,name="simple_cgroup_headroom_bytes")
        use, intrinsic :: iso_c_binding, only: c_int64_t, c_int
        implicit none
        integer(c_int), intent(out) :: kind
        integer(c_int64_t) :: get_cgroup_headroom_bytes
    end function get_cgroup_headroom_bytes

    ! the node's processor (simple_posix.c); wrapped by get_cpu_info
    subroutine c_cpu_info(model, model_len, nlogical, nphysical, npackages, nlevels, max_levels, level_names, &
        &level_len, level_cores) bind(c,name="simple_cpu_info")
        import :: c_char, c_int
        character(kind=c_char), dimension(*), intent(inout) :: model, level_names
        integer(c_int),                       intent(out)   :: nlogical, nphysical, npackages, nlevels
        integer(c_int),                       intent(out)   :: level_cores(*)
        integer(c_int), value :: model_len, max_levels, level_len
    end subroutine c_cpu_info

    ! read-only particle stack I/O without Fortran units (simple_posix.c); failures return -errno
    function ro_open_c(path, len) bind(c,name="simple_ro_open")
        import :: c_char, c_int
        character(kind=c_char), dimension(*), intent(in) :: path
        integer(c_int), value :: len
        integer(c_int) :: ro_open_c
    end function ro_open_c

    function ro_close(fd) bind(c,name="simple_ro_close")
        import :: c_int
        integer(c_int), value :: fd
        integer(c_int) :: ro_close
    end function ro_close

    !> all n bytes at offset off into buf: bytes read (fewer only at end of file) or -errno
    function pread_full(fd, buf, n, off) bind(c,name="simple_pread_full")
        import :: c_int, c_ptr, c_int64_t
        integer(c_int),     value :: fd
        type(c_ptr),        value :: buf
        integer(c_int64_t), value :: n, off
        integer(c_int64_t) :: pread_full
    end function pread_full

    !> readahead hint: 0 given, 1 not available on the platform, -errno
    function fadvise_willneed(fd, off, len) bind(c,name="simple_fadvise_willneed")
        import :: c_int, c_int64_t
        integer(c_int),     value :: fd
        integer(c_int64_t), value :: off, len
        integer(c_int) :: fadvise_willneed
    end function fadvise_willneed

    function open_fd_count() bind(c,name="simple_open_fd_count")
        import :: c_int
        integer(c_int) :: open_fd_count
    end function open_fd_count

    function set_open_files_limit(nmax) bind(c,name="simple_set_open_files_limit")
        import :: c_int
        integer(c_int), value :: nmax
        integer(c_int) :: set_open_files_limit
    end function set_open_files_limit

    !> unit-test hooks: at most max_chunk bytes per read call, an EINTR every eintr_every calls, no advice
    subroutine io_set_faults(max_chunk, eintr_every, no_advice) bind(c,name="simple_io_set_faults")
        import :: c_int, c_int64_t
        integer(c_int64_t), value :: max_chunk
        integer(c_int),     value :: eintr_every, no_advice
    end subroutine io_set_faults

    ! the prefetcher: one thread serving positioned reads into caller-owned buffers, in order
    function prefetch_new() bind(c,name="simple_prefetch_new")
        import :: c_ptr
        type(c_ptr) :: prefetch_new
    end function prefetch_new

    !> the prefetcher's window buffer, at least nbytes long (only with no job pending); null when unavailable
    function prefetch_window(h, nbytes) bind(c,name="simple_prefetch_window")
        import :: c_ptr, c_int64_t
        type(c_ptr),        value :: h
        integer(c_int64_t), value :: nbytes
        type(c_ptr) :: prefetch_window
    end function prefetch_window

    function prefetch_submit(h, fd, off, n, dst) bind(c,name="simple_prefetch_submit")
        import :: c_ptr, c_int, c_int64_t
        type(c_ptr),        value :: h, dst
        integer(c_int),     value :: fd
        integer(c_int64_t), value :: off, n
        integer(c_int) :: prefetch_submit
    end function prefetch_submit

    function prefetch_wait(h, id) bind(c,name="simple_prefetch_wait")
        import :: c_ptr, c_int, c_int64_t
        type(c_ptr),    value :: h
        integer(c_int), value :: id
        integer(c_int64_t) :: prefetch_wait
    end function prefetch_wait

    subroutine prefetch_drain(h) bind(c,name="simple_prefetch_drain")
        import :: c_ptr
        type(c_ptr), value :: h
    end subroutine prefetch_drain

    subroutine prefetch_free(h) bind(c,name="simple_prefetch_free")
        import :: c_ptr
        type(c_ptr), value :: h
    end subroutine prefetch_free

    ! resident lanes: pipes, a lane's start, SIGPIPE-safe writes, reaping, the clock, the parent watchdog
    !> a pipe whose ends close on exec, fds(1) reads and fds(2) writes: 0 or -errno
    function pipe_cloexec(fds) bind(c,name="simple_pipe_cloexec")
        import :: c_int
        integer(c_int), intent(out) :: fds(2)
        integer(c_int) :: pipe_cloexec
    end function pipe_cloexec

    !> sets (on /= 0) or clears O_NONBLOCK: 0 or -errno
    function fd_set_nonblock(fd, on) bind(c,name="simple_fd_set_nonblock")
        import :: c_int
        integer(c_int), value :: fd, on
        integer(c_int) :: fd_set_nonblock
    end function fd_set_nonblock

    !> makes fd close on exec: 0 or -errno
    function fd_set_cloexec(fd) bind(c,name="simple_fd_set_cloexec")
        import :: c_int
        integer(c_int), value :: fd
        integer(c_int) :: fd_set_cloexec
    end function fd_set_cloexec

    function spawn_lane_c(args, args_len, nargs, fd_in, fd_out) bind(c,name="simple_spawn_lane")
        import :: c_char, c_int
        character(kind=c_char), intent(in) :: args(*)
        integer(c_int), value :: args_len, nargs, fd_in, fd_out
        integer(c_int) :: spawn_lane_c
    end function spawn_lane_c

    !> n bytes of buf to fd with SIGPIPE held back: bytes written (fewer only when a non-blocking fd would
    !! block) or -errno, -EPIPE for a reader that is gone
    function write_nosigpipe(fd, buf, n) bind(c,name="simple_write_nosigpipe")
        import :: c_int, c_long, c_ptr
        integer(c_int),  value :: fd
        type(c_ptr),     value :: buf
        integer(c_long), value :: n
        integer(c_long) :: write_nosigpipe
    end function write_nosigpipe

    !> pid once the child has ended (state 1: exited with code, 2: killed by signal code), 0 while it runs, -errno
    function reap_child(pid, nohang, state, code) bind(c,name="simple_reap_child")
        import :: c_int
        integer(c_int), value :: pid, nohang
        integer(c_int), intent(out) :: state, code
        integer(c_int) :: reap_child
    end function reap_child

    !> the heap's free memory back to the system where the C library can; 1 when memory was released
    function release_free_heap() bind(c,name="simple_release_free_heap")
        import :: c_int
        integer(c_int) :: release_free_heap
    end function release_free_heap

    !> nanoseconds on the monotonic clock, -1 where there is none
    function monotonic_ns() bind(c,name="simple_monotonic_ns")
        import :: c_int64_t
        integer(c_int64_t) :: monotonic_ns
    end function monotonic_ns

    !> ends the process with exit_code once its parent is no longer parent_pid (checked every period_ms)
    function parent_watchdog_start(parent_pid, period_ms, exit_code) bind(c,name="simple_parent_watchdog_start")
        import :: c_int
        integer(c_int), value :: parent_pid, period_ms, exit_code
        integer(c_int) :: parent_watchdog_start
    end function parent_watchdog_start

    function parent_watchdog_stop() bind(c,name="simple_parent_watchdog_stop")
        import :: c_int
        integer(c_int) :: parent_watchdog_stop
    end function parent_watchdog_stop

    ! the process's CPUs (which 0) or the union of its threads' (which 1), increasing; the count, negative off Linux
    function allowed_cpus_c(which, cpus, maxn) bind(c,name="simple_allowed_cpus")
        import :: c_int
        integer(c_int), value :: which, maxn
        integer(c_int), intent(inout) :: cpus(*)
        integer(c_int) :: allowed_cpus_c
    end function allowed_cpus_c

    function self_exe_path_c(buf, buflen) bind(c,name="simple_self_exe_path")
        import :: c_char, c_int
        character(kind=c_char), intent(inout) :: buf(*)
        integer(c_int), value :: buflen
        integer(c_int) :: self_exe_path_c
    end function self_exe_path_c

    function memory_monitor_start_c(filename, filename_length, program, program_length, &
        &interval_seconds, run_id) bind(c,name="simple_memory_monitor_start_c")
        use, intrinsic :: iso_c_binding, only: c_char, c_int
        implicit none
        character(kind=c_char,len=1), dimension(*), intent(in) :: filename, program
        integer(c_int), value :: filename_length, program_length, interval_seconds, run_id
        integer(c_int) :: memory_monitor_start_c
    end function memory_monitor_start_c

    subroutine begin_rss_benchmark() bind(C,name="simple_begin_rss_benchmark")
    end subroutine

    function end_rss_benchmark() bind(C,name="simple_end_rss_benchmark")
        import c_int64_t
        integer(c_int64_t) :: end_rss_benchmark
    end function

    function memory_monitor_report_c(phase, phase_length, boundary, sample) bind(C,name="simple_memory_monitor_report_c")
        import c_char, c_int, memory_sample
        character(c_char), dimension(*), intent(in)  :: phase
        integer(c_int),    value,        intent(in)  :: phase_length, boundary
        type(memory_sample),             intent(out) :: sample
        integer(c_int) :: memory_monitor_report_c
    end function

    function memory_monitor_stop_c(sample) bind(C,name="simple_memory_monitor_stop_c")
        import c_int, memory_sample
        type(memory_sample), intent(out) :: sample
        integer(c_int) :: memory_monitor_stop_c
    end function

    function simple_redirect_output_c(filename, len) bind(c,name="simple_redirect_output")
        use, intrinsic :: iso_c_binding
        implicit none
        character(kind=c_char,len=1), dimension(*), intent(in) :: filename
        integer(c_int),                             intent(in) :: len
        integer(c_int) :: simple_redirect_output_c
    end function simple_redirect_output_c

    function simple_restore_output_c() bind(c,name="simple_restore_output")
        use, intrinsic :: iso_c_binding
        implicit none
        integer(c_int) :: simple_restore_output_c
    end function simple_restore_output_c

    function regexp_match(source,src_len, regex,rgx_len) bind(C,name="regexp_match")
        use, intrinsic :: iso_c_binding
        implicit none
        character(kind=c_char,len=1), dimension(*), intent(in) :: source !> input string
        integer(c_int),                             intent(in) :: src_len
        character(kind=c_char,len=1), dimension(*), intent(in) :: regex  !> input RE string
        integer(c_int),                             intent(in) :: rgx_len
        integer(c_int) :: regexp_match
    end function

end interface

! Particle I/O concurrency, memoized per device by io_read_nstreams. A run can span
! devices -- slow disk for the particle stacks, fast one for the cache -- so the
! verdict is keyed on st_dev rather than being a single process-wide value.
integer, parameter :: MAX_IO_DEVS = 8
integer :: io_dev_ids(MAX_IO_DEVS)  = -1
integer :: io_dev_caps(MAX_IO_DEVS) = 0
integer :: n_io_devs                = 0
logical :: l_io_env_probed          = .false.
integer :: io_nstreams_env          = 0
logical :: l_io_rot_notice_emitted  = .false.

contains

    subroutine exec_cmdline( cmdline, waitflag, suppress_errors, exitstat)
        class(*),          intent(in)  :: cmdline
        logical, optional, intent(in)  :: waitflag, suppress_errors
        integer, optional, intent(out) :: exitstat
        character(len=:), allocatable :: cmdstr
        character(len=100) :: errmsg
        integer            :: cstat, exec_stat
        logical            :: l_doprint, wwait, l_suppress_errors
        l_doprint = .false.
        wwait     = .true.
        l_suppress_errors = .false.
        if( present(waitflag)        ) wwait = waitflag
        if( present(suppress_errors) ) l_suppress_errors = suppress_errors
        select type(cmdline)
            type is (string)
                if( l_suppress_errors )then
                    allocate(cmdstr, source=cmdline%to_char()//' '//SUPPRESS_MSG)
                else
                    allocate(cmdstr, source=cmdline%to_char())
                endif
            type is (character(*))
                if( l_suppress_errors )then
                    allocate(cmdstr, source=trim(adjustl(cmdline))//' '//SUPPRESS_MSG)
                else
                    allocate(cmdstr, source=trim(adjustl(cmdline)))
                endif
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
        call execute_command_line(cmdstr, wait=wwait, exitstat=exec_stat, cmdstat=cstat, cmdmsg=errmsg)
        if( .not. l_suppress_errors ) call raise_sys_error( cmdstr, exec_stat, cstat, errmsg )
        if( l_doprint )then
            write(logfhandle,*) 'command            : ', cmdstr
            write(logfhandle,*) 'status of execution: ', exec_stat
        endif
        if(present(exitstat))exitstat=exec_stat

    contains

        !>  Handles error from system call
        subroutine raise_sys_error( cmd, exit_status, cmdstat, cmdmsg )
            integer,          intent(in) :: exit_status, cmdstat
            character(len=*), intent(in) :: cmd
            character(len=*), intent(in) :: cmdmsg
            logical :: err
            err = .false.
            if( exit_status /= 0 )then
                write(logfhandle,*)'System error', exit_status,' for command: ', trim(adjustl(cmd))
                err = .true.
            endif
            if( cmdstat /= 0 )then
                write(logfhandle,*)cmdmsg
                call simple_error_check(cmdstat,' command could not be executed: '//trim(adjustl(cmd)))
                write(logfhandle,*)'cmdstat = ',cmdstat,' command could not be executed: ', trim(adjustl(cmd))
                err = .true.
            endif
        end subroutine raise_sys_error

    end subroutine exec_cmdline

    subroutine redirect_stdout_stderr( output_file )
        class(*), intent(in) :: output_file
        character(kind=c_char,len=XLONGSTRLEN) :: filename_c
        integer                                :: filename_len, status
        select type(output_file)
            type is(string)
                filename_len = output_file%strlen_trim()
                filename_c   = output_file%to_char()//c_null_char
            type is(character(*))
                filename_len = len_trim(adjustl(output_file))
                filename_c   = trim(adjustl(output_file))//c_null_char
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
        if( filename_len < 1 ) THROW_ERROR('empty output redirection filename')
        call safe_flush(output_unit)
        call safe_flush(error_unit)
        call safe_flush(logfhandle)
        status = simple_redirect_output_c(filename_c, filename_len)
        if( status /= 0 ) THROW_ERROR('failed to redirect stdout/stderr; status='//int2str(status))
    end subroutine redirect_stdout_stderr

    subroutine restore_stdout_stderr
        integer :: status
        call safe_flush(output_unit)
        call safe_flush(error_unit)
        call safe_flush(logfhandle)
        status = simple_restore_output_c()
        if( status /= 0 ) THROW_ERROR('failed to restore stdout/stderr; status='//int2str(status))
    end subroutine restore_stdout_stderr

    !> starts argv(1) (looked up on PATH without a slash) with arguments argv(2:) and fd_in, fd_out as its
    !! descriptors 3 and 4; the child's pid, or -errno (the program not started included)
    integer function spawn_lane( argv, fd_in, fd_out ) result( pid )
        class(string), intent(in) :: argv(:)
        integer,       intent(in) :: fd_in, fd_out
        character(kind=c_char), allocatable :: packed(:)
        character(len=:),       allocatable :: joined
        integer :: i
        joined = ''
        do i = 1, size(argv)
            joined = joined//argv(i)%to_char()//c_null_char
        enddo
        allocate(packed(len(joined)))
        do i = 1, len(joined)
            packed(i) = joined(i:i)
        enddo
        pid = int(spawn_lane_c(packed, int(len(joined), c_int), int(size(argv), c_int), int(fd_in, c_int), &
            &int(fd_out, c_int)))
    end function spawn_lane

    !> the running program's path; blank where the platform cannot tell
    function self_exe_path() result( path )
        type(string)               :: path
        character(kind=c_char)     :: buf(XLONGSTRLEN)
        character(len=XLONGSTRLEN) :: tmp
        integer                    :: n, i
        path = ''
        n = int(self_exe_path_c(buf, int(XLONGSTRLEN, c_int)))
        if( n <= 0 ) return
        tmp = ''
        do i = 1, n
            tmp(i:i) = buf(i)
        enddo
        path = tmp(1:n)
    end function self_exe_path

    !> the CPUs this process may run on, or with threads those any of its threads may, in increasing order; empty
    !! where the platform has no mask
    function allowed_cpus( threads ) result( cpus )
        logical, optional, intent(in) :: threads
        integer,        allocatable :: cpus(:)
        integer(c_int), allocatable :: buf(:)
        integer(c_int) :: which
        integer        :: n
        which = 0_c_int
        if( present(threads) ) which = merge(1_c_int, 0_c_int, threads)
        allocate(buf(4096))
        n = int(allowed_cpus_c(which, buf, int(size(buf), c_int)))
        if( n < 1 )then
            allocate(cpus(0))
            return
        endif
        cpus = int(buf(1:min(n, size(buf))))
    end function allowed_cpus

    subroutine safe_flush( unit )
        integer, intent(in) :: unit
        logical :: opened
        inquire(unit=unit, opened=opened)
        if( opened ) flush(unit)
    end subroutine safe_flush

    !> the value of an environment variable, status as get_environment_variable (1: not defined). A
    !! variable that may be absent (a partition, an e-mail address with a default) is read with
    !! silent=.true., so that its absence is not reported as if it were missing
    function simple_getenv( name , status, silent )  result( envval )
        character(len=*),  intent(in)  :: name
        integer,           intent(out) :: status
        logical, optional, intent(in)  :: silent
        type(string)               :: envval
        character(len=XLONGSTRLEN) :: retval
        integer                    :: length
        logical                    :: l_silent
        l_silent = .false.
        if( present(silent) ) l_silent = silent
        call get_environment_variable( trim(adjustl(name)), value=retval, length=length, status=status)
        if( status == -1 ) write(logfhandle,*) 'value string too short; simple_syslib :: simple_getenv_2'
        if( status ==  1 )then
            if( .not. l_silent ) write(logfhandle,*) 'environment variable: ', trim(adjustl(name)), &
                &' is not defined; simple_syslib :: simple_getenv_'
            envval = NIL
            return
        endif
        if( status ==  2 ) write(logfhandle,*) 'environment variables not supported by system; simple_syslib :: simple_getenv'
        if( length ==  0 .or. status /= 0 )then
            envval = NIL
            return
        end if
        envval = trim(adjustl(retval))
    end function simple_getenv

    !> \brief Is the storage backing fname a spinning disk? 1 yes, 0 no, -1 unknown
    function fs_is_rotational( fname ) result( rotational )
        class(*), intent(in) :: fname
        integer :: rotational
        select type(fname)
            type is (string)
                rotational = int(fs_is_rotational_c(fname%to_char(), fname%strlen_trim()))
            type is (character(*))
                rotational = int(fs_is_rotational_c(fname, len_trim(fname)))
            class default
                rotational = -1
        end select
    end function fs_is_rotational

    !> Opens a file read-only on a plain descriptor: the descriptor, or -errno
    integer function ro_open( fname ) result( fd )
        class(string), intent(in) :: fname
        fd = int(ro_open_c(fname%to_char(), int(fname%strlen_trim(), c_int)))
    end function ro_open

    !> \brief Bytes available to an unprivileged writer on the filesystem holding fname.
    !!  Returns -1 when unknown (e.g. statvfs failure); callers must treat that as
    !!  unknown rather than as zero.
    function fs_avail_bytes( fname ) result( avail )
        class(*), intent(in) :: fname
        integer(kind=8) :: avail
        select type(fname)
            type is (string)
                avail = int(fs_avail_bytes_c(fname%to_char(), fname%strlen_trim()), kind=8)
            type is (character(*))
                avail = int(fs_avail_bytes_c(fname, len_trim(fname)), kind=8)
            class default
                avail = -1_8
        end select
    end function fs_avail_bytes

    !> \brief How many files to read from concurrently, given nreq are available.
    !!  A property of the storage, not the CPU, so never nthr_glob: concurrent readers thrash a
    !!  spinning disk. The cap is memoized per device; SIMPLE_IO_NSTREAMS overrides every device.
    function io_read_nstreams( fname, nreq, report ) result( nstreams )
        class(*),          intent(in) :: fname
        integer,           intent(in) :: nreq
        logical, optional, intent(in) :: report
        integer :: nstreams
        logical :: l_report
        l_report = .true.
        if( present(report) ) l_report = report
        nstreams = max(1, min(nreq, io_nstreams_for_device(fname, l_report)))
    end function io_read_nstreams

    !> \brief Concurrency cap for the device backing fname, probed once per device.
    function io_nstreams_for_device( fname, report ) result( cap )
        class(*), intent(in) :: fname
        logical,  intent(in) :: report
        integer, allocatable :: statbuf(:)
        character(len=32) :: envval
        integer           :: cap, idev, ival, envlen, envstat, devid, stat_status
        ! environment override, resolved once and applied to every device
        if( .not. l_io_env_probed )then
            l_io_env_probed = .true.
            call get_environment_variable(SIMPLE_IO_NSTREAMS, envval, envlen, envstat)
            if( envstat == 0 .and. envlen > 0 )then
                read(envval(:envlen), *, iostat=envstat) ival
                if( envstat == 0 .and. ival > 0 )then
                    io_nstreams_env = ival
                    if( report ) write(logfhandle,'(A,I4)') &
                        &'>>> PARTICLE I/O STREAMS (SIMPLE_IO_NSTREAMS): ', io_nstreams_env
                endif
            endif
        endif
        if( io_nstreams_env > 0 )then
            cap = io_nstreams_env
            return
        endif
        ! device identity: values(1) of the POSIX stat buffer is st_dev
        call simple_file_stat(fname, stat_status, statbuf)
        devid = -1
        if( stat_status == 0 ) devid = statbuf(1)
        do idev = 1, n_io_devs
            if( io_dev_ids(idev) == devid )then
                cap = io_dev_caps(idev)
                return
            endif
        end do
        select case( fs_is_rotational(fname) )
            case(1)
                ! spinning disk: keep the head on one run at a time, with just
                ! enough depth for the drive to overlap seek and transfer
                cap = 2
                if( report .and. (.not. l_io_rot_notice_emitted) )then
                    l_io_rot_notice_emitted = .true.
                    write(logfhandle,'(A)') '>>> PARTICLE I/O: rotational storage detected for '//&
                        &trim(io_name_of(fname))//', limiting concurrent reads'
                    write(logfhandle,'(A)') '>>> PARTICLE I/O: further rotational-storage notices suppressed'
                endif
            case(0)
                cap = 16
            case default
                ! macOS, network/distributed filesystems, device-mapper stacks
                cap = 8
        end select
        if( n_io_devs < MAX_IO_DEVS )then
            n_io_devs             = n_io_devs + 1
            io_dev_ids(n_io_devs) = devid
            io_dev_caps(n_io_devs)= cap
        endif
    end function io_nstreams_for_device

    function io_name_of( fname ) result( nm )
        class(*), intent(in) :: fname
        character(len=STDLEN) :: nm
        nm = ''
        select type(fname)
            type is (string)
                nm = fname%to_char()
            type is (character(*))
                nm = fname
        end select
    end function io_name_of

    !> \brief Touch file, create file if necessary
    subroutine simple_touch( fname )
        class(*), intent(in) :: fname
        integer :: iostat
        select type(fname)
            type is (string)
                iostat  = touch(fname%to_char(), fname%strlen_trim())
            type is (character(*))
                iostat  = touch(fname, len_trim(fname))
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
        if(iostat < 0)then
            call simple_error_check(iostat, "simple_touch")
        endif
    end subroutine simple_touch

    !> \brief Soft link file
    subroutine syslib_symlink( f1, f2 )
        class(*), intent(in) :: f1, f2
        integer :: iostat
        select type(f1)
            type is (string)
                select type(f2)
                    type is (string)
                        iostat = symlink(f1%to_char()//achar(0), f2%to_char()//achar(0))
                    type is (character(*))
                        iostat = symlink(f1%to_char()//achar(0), trim(adjustl(f2))//achar(0))
                    class default
                        call simple_exception('Incompatible type, f2 ', __FILENAME__ , __LINE__)
                end select
            type is (character(*))
                select type(f2)
                    type is (string)
                        iostat = symlink(trim(adjustl(f1))//achar(0), f2%to_char()//achar(0))
                    type is (character(*))
                        iostat = symlink(trim(adjustl(f1))//achar(0), trim(adjustl(f2))//achar(0))
                    class default
                        call simple_exception('Incompatible type, f2 ', __FILENAME__ , __LINE__)
                end select
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
        if(iostat/=0)then
            call simple_error_check(iostat, "In syslib_symlink")
        endif
    end subroutine syslib_symlink

    !> \brief  Rename or move file; an existing fileout is replaced atomically (rename(2)), never absent
    subroutine simple_rename( filein, fileout, overwrite )
        class(*),          intent(in) :: filein, fileout !< input filename
        logical, optional, intent(in) :: overwrite       !< ignored: the replacement is always atomic (one caller
        !! in simple_commanders_solve3D.f90 still passes it)
        character(kind=c_char, len=:), allocatable :: f1, f2
        character(len=:),              allocatable :: msg
        integer :: file_status
        if( .not. file_exists(filein) ) THROW_ERROR("designated input file does not exist")
        select type(filein)
            type is(string)
                allocate(f1, source=filein%to_char()//achar(0))
            type is(character(*))
                allocate(f1, source=trim(adjustl(filein))//achar(0))
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
        select type(fileout)
            type is(string)
                allocate(f2, source=fileout%to_char()//achar(0))
            type is(character(*))
                allocate(f2, source=trim(adjustl(fileout))//achar(0))
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
        file_status = rename(trim(f1), trim(f2))
        if( file_status /= 0 )then
            allocate(msg,source="simple_rename failed to rename file "//f1)
            call simple_error_check(file_status, trim(msg))
            deallocate(msg)
        endif
        deallocate(f1,f2)
    end subroutine simple_rename

    !> Flush a named file through the operating system. The file must already exist.
    subroutine simple_sync_file( file, status )
        class(*),          intent(in)  :: file
        integer, optional, intent(out) :: status
        character(kind=c_char, len=:), allocatable :: path
        integer(c_int) :: cstat
        call syslib_c_path(file, path)
        cstat = c_sync_file_path(path)
        if( present(status) )then
            status = int(cstat)
        else if( cstat /= 0 )then
            call simple_error_check(int(cstat), 'simple_sync_file failed for '//path)
        endif
    end subroutine simple_sync_file

    !> Flush directory metadata after an atomic publication.
    subroutine simple_sync_dir( directory, status )
        class(*),          intent(in)  :: directory
        integer, optional, intent(out) :: status
        character(kind=c_char, len=:), allocatable :: path
        integer(c_int) :: cstat
        call syslib_c_path(directory, path)
        cstat = c_sync_directory_path(path)
        if( present(status) )then
            status = int(cstat)
        else if( cstat /= 0 )then
            call simple_error_check(int(cstat), 'simple_sync_dir failed for '//path)
        endif
    end subroutine simple_sync_dir

    !> Atomically replace destination with source without deleting destination first.
    subroutine simple_atomic_replace( source, destination, status )
        class(*),          intent(in)  :: source, destination
        integer, optional, intent(out) :: status
        character(kind=c_char, len=:), allocatable :: src, dst
        integer(c_int) :: cstat
        if( .not. file_exists(source) )then
            if( present(status) )then
                status = 1
                return
            endif
            THROW_ERROR('atomic-replace source does not exist')
        endif
        call syslib_c_path(source, src)
        call syslib_c_path(destination, dst)
        cstat = c_atomic_replace_path(src, dst)
        if( present(status) )then
            status = int(cstat)
        else if( cstat /= 0 )then
            call simple_error_check(int(cstat), 'simple_atomic_replace failed for '//src)
        endif
    end subroutine simple_atomic_replace

    subroutine syslib_c_path( input_path, output_path )
        class(*),                                   intent(in)  :: input_path
        character(kind=c_char, len=:), allocatable, intent(out) :: output_path
        select type(input_path)
            type is(string)
                output_path = trim(input_path%to_char())//c_null_char
            type is(character(*))
                output_path = trim(adjustl(input_path))//c_null_char
            class default
                call simple_exception('Unsupported path type', __FILENAME__, __LINE__)
        end select
    end subroutine syslib_c_path

    function simple_chmod( pathname, mode ) result( status )
        class(*),         intent(in) :: pathname
        character(len=*), intent(in) :: mode
        integer :: status
        select type(pathname)
            type is(string)
                status = chmod(pathname%to_char(), mode) !! intrinsic GNU
                if( status/=0 ) call simple_error_check(status,"simple_syslib::simple_chmod chmod failed "//pathname%to_char())
            type is(character(*))
                status = chmod(trim(adjustl(pathname)), mode) !! intrinsic GNU
                if( status/=0 ) call simple_error_check(status,"simple_syslib::simple_chmod chmod failed "//trim(adjustl(pathname)))
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
    end function simple_chmod

    !>  Wrapper for POSIX system call stat
    subroutine simple_file_stat( filename, status, buffer)
        class(*),             intent(in)    :: filename
        integer,              intent(inout) :: status
        integer, allocatable, intent(inout) :: buffer(:) !< POSIX stat struct
        if( allocated(buffer) ) deallocate(buffer)
        allocate(buffer(13), source=0)
        select type(filename)
            type is(string)
                status = stat(filename%to_char(), buffer)
            type is(character(*))
                status = stat(trim(adjustl(filename)), buffer)
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
    end subroutine simple_file_stat

    logical function is_io(unit)
        integer, intent(in) :: unit
        is_io=.false.
        if (unit == ERROR_UNIT .or. unit == OUTPUT_UNIT .or. unit == INPUT_UNIT) is_io= .true.
    end function is_io

    !>  \brief  check whether a IO unit is currently opened
    logical function is_open( unit_number )
        integer, intent(in) :: unit_number
        integer               :: io_status
        character(len=STDLEN) :: io_message
        io_status = 0
        is_open=.false.
        inquire(unit=unit_number, opened=is_open,iostat=io_status,iomsg=io_message)
        if(is_iostat_eor(io_status) .or. is_iostat_end(io_status)) return
        if (io_status .ne. 0) then
            write(logfhandle,*) 'is_open: I/O error ', io_status, ': ', trim(adjustl(io_message))
            THROW_ERROR('I/O')
        endif
    end function is_open

    !>  \brief  check if a file exists on disk
    !! return logical true=dir exists, false=dir does not exist
    logical function dir_exists( dname )
        class(*), intent(in) :: dname
        dir_exists=.false.
        select type(dname)
            type is(string)
                inquire(file=dname%to_char(),exist=dir_exists)
            type is(character(*))
                inquire(file=trim(adjustl(dname)),exist=dir_exists)
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
    end function dir_exists

    !>  \brief  check if a file exists on disk
    !! return logical true=FILE exists, false=FILE does not exist
    logical function file_exists( fname )
        class(*), intent(in) :: fname
        select type(fname)
            type is(string)
                inquire(file=fname%to_char(),      exist = file_exists)
            type is(character(*))
                inquire(file=trim(adjustl(fname)), exist = file_exists)
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
    end function file_exists

    !>  \brief  check whether a file is currently opened
    logical function is_file_open( fname )
        class(string), intent(in) :: fname
        integer               :: io_status
        character(len=STDLEN) :: io_message
        io_status = 0
        inquire(file=fname%to_char(), opened=is_file_open,iostat=io_status,iomsg=io_message)
        if (io_status .ne. 0) then
            THROW_ERROR('I/O '//trim(adjustl(io_message)))
        endif
    end function is_file_open

    !> \brief  Get current working directory
    subroutine simple_getcwd( cwd )
        class(string), intent(inout) :: cwd
        character(len=XLONGSTRLEN) :: cwd_tmp
        integer                    :: io_status
        io_status = getcwd(cwd_tmp)
        if(io_status /= 0)then
            call simple_error_check(io_status, "syslib:: simple_getcwd failed to get path "//trim(cwd_tmp))
        else
            cwd = trim(adjustl(cwd_tmp))
        endif
    end subroutine simple_getcwd

    !> \brief  Change working directory
    !! return optional status 0=success
    subroutine simple_chdir( newd, status )
        class(*),          intent(in)  :: newd !< target pathname
        integer, optional, intent(out) :: status
        type(string) :: targetdir
        integer      :: io_status
        logical      :: dir_e
        if(present(status)) status = 1
        targetdir = simple_abspath(newd, check_exists=.true.)
        inquire(file=targetdir%to_char(), EXIST=dir_e, IOSTAT=io_status)
        if(dir_e) then
            io_status = chdir(targetdir%to_char())
            if(io_status /= 0)then
                select case (io_status)
                    case (2) ! ENOENT
                        write (*,*)'The directory '//targetdir%to_char()//' does not exist'
                    case (20) ! ENOTDIR
                        write (*,*) targetdir%to_char()//' is not a directory'
                    case default
                        write (*,*)'Error with code ', io_status
                end select
                call simple_error_check(io_status, &
                    "syslib:: simple_chdir failed to change path "//targetdir%to_char())
            endif
        else
            THROW_ERROR("directory does not exist")
        endif
        if(present(status)) status = io_status
        call targetdir%kill
    end subroutine simple_chdir

    !> \brief  Make directory
    subroutine simple_mkdir( dir, verbose )
        class(*),          intent(in) :: dir
        logical, optional, intent(in) :: verbose
        logical,                       parameter   :: ignore_here = .false.
        character(kind=c_char, len=:), allocatable :: path
        character(len=:),              allocatable :: tmpdir
        type(string) :: tmpdir_str, path_str
        integer      :: io_status, lenstr
        logical      :: l_verbose
        l_verbose = .true.
        if( present(verbose) ) l_verbose = verbose
        select type(dir)
            type is(string)
                tmpdir = dir%to_char()
            type is(character(*))
                tmpdir = trim(adjustl(dir))
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
        lenstr = len_trim(tmpdir)
        if( lenstr==0 ) then
            if( l_verbose )write(logfhandle,*)"syslib:: simple_mkdir arg empty "//trim(tmpdir)
            return
        else if( (lenstr<=2) .and. (tmpdir(1:1)=='/' .or. tmpdir(1:1)=='.') )then
            ! ignore '/' '.' './' '..'
            if( l_verbose )write(logfhandle,*)"syslib:: simple_mkdir arg special char: "//trim(tmpdir)
        endif
        io_status = 0
        tmpdir_str = trim(adjustl(tmpdir))
        if(.not. dir_exists(tmpdir_str)) then
            ! prepare path for C function
            allocate(path, source=trim(tmpdir)//c_null_char)
            io_status = makedir(trim(adjustl(path)), len_trim(tmpdir))
            path_str = trim(adjustl(path))
            if(.not. dir_exists(path_str)) then
                if( l_verbose )write(logfhandle,*)" syslib:: simple_mkdir failed to create "//trim(path)
                if(.not. ignore_here)then
                    if(io_status /= 0) call simple_error_check(io_status, &
                        "syslib:: simple_mkdir failed to create "//trim(path))
                endif
            endif
            deallocate(path)
        end if
    end subroutine simple_mkdir

    !> Remove a directory tree or root symlink without following links; a missing root is a successful no-op.
    subroutine simple_rmdir( d, status )
        class(*),          intent(in)  :: d
        integer, optional, intent(out) :: status
        character(kind=c_char,len=:), allocatable :: path
        integer :: io_status, length, count
        select type(d)
            type is(string)
                allocate(path, source=d%to_char()//c_null_char)
            type is(character(*))
                allocate(path, source=trim(adjustl(d))//c_null_char)
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
        ! INQUIRE follows links and misses a dangling root; the C routine checks the directory entry itself.
        count = 0
        length = len_trim(adjustl(path))
        io_status = removedir(trim(adjustl(path)), length, count)
        call simple_error_check(io_status, "syslib:: simple_rmdir failed to remove "//trim(adjustl(path)))
        deallocate(path)
        if(present(status)) status = io_status
    end subroutine simple_rmdir

    !> \brief Remove a file using POSIX unlink(2).
    !! return optional status 0=success for removed file or file not present;
    !! return non-zero status for unlink errors.
    subroutine simple_rmfile( f, status )
        class(*),          intent(in)  :: f
        integer, optional, intent(out) :: status

#if defined(_WIN32) 
        call del_file(f)
        if (present(status)) status = 0
#else
        character(kind=c_char,len=:), allocatable :: path
        integer :: io_status, err
        io_status = 0
        select type(f)
            type is(string)
                allocate(path, source=f%to_char()//c_null_char)
            type is(character(*))
                allocate(path, source=trim(adjustl(f))//c_null_char)
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
        ! inquire follows a symbolic link and therefore cannot see a dangling link or an ELOOP.
        ! unlink the directory entry directly; a missing entry is the documented successful no-op.
        io_status = unlink(trim(adjustl(path)))
        if( io_status /= 0 ) then
            err = int(IERRNO(), kind=4)
            if( err == 2 )then ! POSIX ENOENT
                io_status = 0
            else
                call simple_error_check(io_status, 'syslib:: simple_rmfile failed to remove '//trim(adjustl(path)))
            endif
        end if
        deallocate(path)
        if( present(status) ) status = io_status
#endif
    end subroutine simple_rmfile

    !> ensure C-strings get converted to fortran-style strings
    subroutine syslib_c2fortran_string( str, len )
        character(len=*), intent(inout)         :: str
        integer,          intent(out), optional :: len
        integer :: l
        l = index(str, char(0))
        if(present(len)) len = l-1
        if(l>0) str(l:)=' '
    end subroutine syslib_c2fortran_string

    ! Read-only discovery: an existing numbered run takes precedence over the current directory.
    subroutine resolve_project_files( directory, previous_dir, next_dir, projects )
        class(string),             intent(in)  :: directory
        type(string),              intent(out) :: previous_dir
        integer,                   intent(out) :: next_dir
        type(string), allocatable, intent(out) :: projects(:)
        next_dir = find_next_int_dir_prefix(directory, previous_dir)
        if( previous_dir%is_allocated() )then
            call simple_list_files(previous_dir%to_char()//'/*.simple', projects)
        else
            call simple_list_files(directory%to_char()//'/*.simple', projects)
        endif
    end subroutine resolve_project_files

    function find_next_int_dir_prefix( dir2list, last_prev_dir ) result( next_int_dir_prefix )
        class(string),           intent(in)  :: dir2list
        class(string), optional, intent(out) :: last_prev_dir
        character(len=:), allocatable :: str
        type(string),     allocatable :: dirs(:)
        integer,          allocatable :: dirinds(:)
        integer :: i
        integer :: next_int_dir_prefix, ndirs, loc(1)
        dirs = simple_list_dirs(dir2list)
        if( allocated(dirs) )then
            ndirs = size(dirs)
        else
            next_int_dir_prefix = 1
            return
        endif
        allocate(dirinds(ndirs), source=0)
        do i=1,ndirs
            str = dirs(i)%to_char()
            if( .not. is_run_dir_name(str) ) cycle
            dirinds(i) = str2int(str(:index(str,'_')-1))
        end do
        if( any(dirinds > 0) )then
            loc = maxloc(dirinds)
            next_int_dir_prefix = dirinds(loc(1)) + 1
            if( present(last_prev_dir) ) last_prev_dir = dirs(loc(1))
        else
            next_int_dir_prefix = 1
        endif
    end function find_next_int_dir_prefix

    !> whether a folder name has the <digits>_<name> form of the run folders that SIMPLE and NICE make
    pure logical function is_run_dir_name( dirname )
        character(len=*), intent(in) :: dirname
        integer :: i
        is_run_dir_name = .false.
        do i = 1,len_trim(dirname)
            if( char_is_a_number(dirname(i:i)) ) cycle
            is_run_dir_name = i > 1 .and. dirname(i:i) == '_' .and. i < len_trim(dirname)
            return
        end do
    end function is_run_dir_name

    function simple_list_dirs( path, status ) result( list )
        class(*),          intent(in)  :: path
        integer, optional, intent(out) :: status
        type(string),                 allocatable :: list(:)
        character(kind=c_char,len=:), allocatable :: pathhere
        character(len=XLONGSTRLEN) :: buffer
        type(string)               :: list_fname
        integer                    :: stat, i,num_dirs, luntmp, pid
        select type(path)
            type is(string)
                allocate(pathhere, source=path%to_char()//c_null_char)
            type is(character(*))
                allocate(pathhere, source=trim(adjustl(path))//c_null_char)
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
        pid        = getpid()
        list_fname =  '__simple_dirlist_'//int2str(part_glob)//'_'//int2str(pid)//'__'
        stat       = list_dirs(trim(pathhere),len_trim(pathhere), list_fname%to_char(), list_fname%strlen_trim(), num_dirs)
        if( stat /= 0 )THROW_ERROR("failed to process list_dirs "//trim(pathhere))
        open(newunit=luntmp, file=list_fname%to_char())
        allocate(list(num_dirs))
        do i = 1,num_dirs
            read(luntmp, '(a)') buffer
            list(i) = trim(adjustl(buffer))
        enddo
        close(luntmp)
        call del_file(list_fname)
        deallocate(pathhere)
        if(present(status)) status= stat
    end function simple_list_dirs

    subroutine simple_list_files( pattern, list )
        character(len=*),          intent(in)    :: pattern
        type(string), allocatable, intent(inout) :: list(:)
        character(len=XLONGSTRLEN) :: buffer
        type(string)               :: cmd, tmpfile
        integer                    :: sz, funit, ios, i, nlines, pid
        pid     = getpid()
        tmpfile = '__simple_filelist_'//int2str(pid)//'__'
#if defined(_WIN32)
        cmd = 'cmd /c dir /b /a-d "'//trim(pattern)//'" > "'//tmpfile%to_char()//'"'
#else
        cmd = 'ls -1dp -- '//trim(pattern)//' 2>/dev/null | grep -v "/$" > '//&
            &tmpfile%to_char()
#endif
        call exec_cmdline( cmd, suppress_errors=.true.)
        if( .not. file_exists(tmpfile) )then
            if( allocated(list) ) deallocate(list)
            allocate(list(0))
            return
        endif
        inquire(file=tmpfile%to_char(), size=sz)
        if( allocated(list) ) deallocate(list)
        if( sz > 0 )then
            open(newunit=funit, file=tmpfile%to_char())
            nlines = 0
            do
                read(funit, '(a)', iostat=ios) buffer
                if( ios /= 0 ) exit
                if( len_trim(buffer) == 0 ) cycle
                if( trim(adjustl(buffer)) == tmpfile%to_char() ) cycle
                nlines = nlines + 1
            end do
            rewind(funit)
            allocate( list(nlines) )
            i = 0
            do
                read(funit, '(a)', iostat=ios) buffer
                if( ios /= 0 ) exit
                if( len_trim(buffer) == 0 ) cycle
                if( trim(adjustl(buffer)) == tmpfile%to_char() ) cycle
                i = i + 1
                list(i) = trim(adjustl(buffer))
            enddo
            close(funit, status='delete')
        else
            allocate(list(0))
            open(newunit=funit, file=tmpfile%to_char())
            close(funit, status='delete')
        endif
    end subroutine simple_list_files

    subroutine simple_list_files_regexp( dir, regexp, list, chronological )
        class(string),             intent(in)    :: dir
        character(len=*),          intent(in)    :: regexp
        type(string), allocatable, intent(inout) :: list(:)
        logical,      optional,    intent(in)    :: chronological
        type(string)               :: cmd, tmpfile
        character(len=1)           :: junk
        character(len=XLONGSTRLEN) :: buffer
        integer                    :: sz, funit, ios, i, nlines
        logical                    :: l_chrono
        if( len_trim(adjustl(regexp)) == 0) return
        l_chrono = .false.
        if( present(chronological) ) l_chrono = chronological
        tmpfile = '__simple_filelist_'//int2str(part_glob)//'__'
        ! builds command
#if defined(_WIN32)
        if( l_chrono )then
            cmd = 'powershell -NoProfile -Command "Get-ChildItem -Path '''//dir%to_char()//''' -File | Sort-Object LastWriteTime | Where-Object { $_.Name -match '''//adjustl(trim(regexp))//''' } | ForEach-Object { $_.Name }" > "'//tmpfile%to_char()//'"'
        else
            cmd = 'powershell -NoProfile -Command "Get-ChildItem -Path '''//dir%to_char()//''' -File | Where-Object { $_.Name -match '''//adjustl(trim(regexp))//''' } | ForEach-Object { $_.Name }" > "'//tmpfile%to_char()//'"'
        endif
#else
        if( l_chrono )then
            cmd = 'ls -1f -rt '//dir%to_char()//' | grep -E '''//adjustl(trim(regexp))//''' > '//tmpfile%to_char()
        else
            cmd = 'ls -1f '//dir%to_char()//' | grep -E '''//adjustl(trim(regexp))//''' > '//tmpfile%to_char()
        endif
#endif
        call exec_cmdline(cmd, suppress_errors=.true.)
        if( .not. file_exists(tmpfile) )then
            if( allocated(list) ) deallocate(list)
            allocate(list(0))
            return
        endif
        inquire(file=tmpfile%to_char(), size=sz)
        if( allocated(list) ) deallocate(list)
        if( sz > 0 )then
            open(newunit=funit, file=tmpfile%to_char())
            nlines = 0
            do
                read(funit,*,iostat=ios) junk
                if(ios /= 0)then
                    exit
                else
                    nlines = nlines + 1
                endif
            end do
            rewind(funit)
            allocate( list(nlines) )
            do i=1,nlines
                read(funit, '(a)') buffer
                list(i) = dir%to_char()//'/'//trim(adjustl(buffer))
            enddo
            close(funit, status='delete')
        else
            allocate(list(0))
            open(newunit=funit, file=tmpfile%to_char())
            close(funit, status='delete')
        endif
    end subroutine simple_list_files_regexp

    !> \brief  is for deleting a file
    subroutine del_file( file )
        class(*), intent(in) :: file !< input filename
        integer :: fnr, file_status
        if( file_exists(file) )then
            select type(file)
                type is(string)
                    open(newunit=fnr,file=file%to_char(),STATUS='OLD',IOSTAT=file_status)
                    if( file_status == 0 )then
                        close(fnr, status='delete',IOSTAT=file_status)
                        if(file_status /=0) THROW_ERROR("failed to close file "//file%to_char())
                    end if
                type is(character(*))
                    open(newunit=fnr,file=trim(adjustl(file)),STATUS='OLD',IOSTAT=file_status)
                    if( file_status == 0 )then
                        close(fnr, status='delete',IOSTAT=file_status)
                        if(file_status /=0) THROW_ERROR("failed to close file "//trim(adjustl(file)))
                    end if
                class default
                    call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
            end select
        endif
    end subroutine del_file

    integer(4) function get_process_id( )
        get_process_id = getpid()
    end function get_process_id

    function simple_abspath( infile, status, check_exists ) result( absolute_name )
        class(*),          intent(in)  :: infile
        integer, optional, intent(out) :: status
        logical, optional, intent(in)  :: check_exists
        character(kind=c_char,len=XLONGSTRLEN) :: infilename_c
        character(kind=c_char,len=XLONGSTRLEN) :: outfilename_c
        type(string)                           :: absolute_name
        integer                                :: lengthin,  lengthout, status_here
        logical                                :: check_exists_here
        check_exists_here = .true.
        if( present(check_exists) )check_exists_here = check_exists
        select type(infile)
            type is(string)
                if( check_exists_here )then
                    if( .not.file_exists(infile) )then
                        write(logfhandle,*)' cwd: '//trim(CWD_GLOB)
                        THROW_ERROR('input file: '//infile%to_char()//' does not exist')
                    endif
                endif
                lengthin     = infile%strlen_trim()
                infilename_c = infile%to_char()//achar(0)
            type is(character(*))
                if( check_exists_here )then
                    if( .not.file_exists(infile) )then
                        write(logfhandle,*)' cwd: '//trim(CWD_GLOB)
                        THROW_ERROR('input file: '//trim(infile)//' does not exist')
                    endif
                endif
                lengthin     = len_trim(adjustl(infile))
                infilename_c = trim(adjustl(infile))//achar(0)
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
        ! realpath canonicalises existing paths only. A path that does not
        ! exist yet (check_exists=.false.) is made absolute against the working
        ! directory as given: the C fallback returned it relative with its
        ! first character overwritten by '/' ('run/x' -> '/un/x')
        if( .not. file_exists(infilename_c(1:lengthin)) )then
            if( infilename_c(1:1) == '/' )then
                absolute_name = infilename_c(1:lengthin)
            else
                call simple_getcwd(absolute_name)
                absolute_name = absolute_name%to_char()//'/'//infilename_c(1:lengthin)
            endif
            if( present(status) ) status = 0
            return
        endif
        status_here = get_absolute_pathname(infilename_c, lengthin, outfilename_c, lengthout)
        call syslib_c2fortran_string(outfilename_c)
        if( lengthout > 1)then
            absolute_name = trim(outfilename_c(1:lengthout))
        else
            absolute_name = infile
        end if
        if(present(status))status = status_here
    end function simple_abspath

    subroutine print_slurm_env()
        character(len=255) :: env_value
        character(len=63), allocatable :: env_vars(:);
        integer :: i, stat, len
        len = 63
        allocate (env_vars(7))
        env_vars = [character(len=63) :: "slurm_jobid", "slurm_job_user", "slurm_job_cpus_per_node", "slurm_mem_per_cpu", "slurmd_nodename", "slurm_job_account", "slurm_submit_dir"]
        call get_environment_variable("slurm_jobid", env_value, len, stat)
        if( stat .eq. 0 )then
            write(logfhandle,*) ""
            write(logfhandle,*) "##### simple slurm env #####"
            write(logfhandle,*) ""
            do i = 1, 7
                call get_environment_variable(trim(env_vars(i)), env_value, len, stat)
                if(stat .eq. 0) then
                    write(logfhandle,*) trim(env_vars(i)), achar(9), " : ", achar(9), trim(env_value)
                endif
            end do
            write(logfhandle,*) ""
            write(logfhandle,*) "############################"
            write(logfhandle,*) ""
        endif
        deallocate(env_vars)
    end subroutine print_slurm_env

    !> the node's processor: its model, logical and physical cores and packages (-1 where unknown), and its core
    !> types (macOS performance levels; none elsewhere) with their physical cores
    subroutine get_cpu_info( model, nlogical, nphysical, npackages, level_names, level_cores )
        character(len=:), allocatable, intent(out) :: model
        integer,                       intent(out) :: nlogical, nphysical, npackages
        type(string),     allocatable, intent(out) :: level_names(:)
        integer,          allocatable, intent(out) :: level_cores(:)
        integer, parameter :: MODEL_LEN = 256, MAX_LEVELS = 8, LEVEL_LEN = 64
        character(kind=c_char, len=MODEL_LEN) :: cmodel
        character(kind=c_char, len=LEVEL_LEN) :: cnames(MAX_LEVELS)
        integer(c_int)                        :: nl, np, npk, nlev, cores(MAX_LEVELS)
        integer                               :: i
        call c_cpu_info(cmodel, int(MODEL_LEN, c_int), nl, np, npk, nlev, int(MAX_LEVELS, c_int), cnames, &
            &int(LEVEL_LEN, c_int), cores)
        model     = trim(cut_c_string(cmodel))
        nlogical  = nl
        nphysical = np
        npackages = npk
        allocate(level_names(nlev), level_cores(nlev))
        do i = 1, nlev
            level_names(i) = trim(cut_c_string(cnames(i)))
            level_cores(i) = cores(i)
        end do

    contains

        function cut_c_string( buf ) result( str )
            character(len=*), intent(in) :: buf
            character(len=:), allocatable :: str
            integer :: n
            n = index(buf, c_null_char) - 1
            if( n < 0 ) n = len(buf)
            str = buf(1:n)
        end function cut_c_string

    end subroutine get_cpu_info

    !> the cores this process may run on (threads=.false.) or that its threads may (threads=.true.), as ranges
    !! such as 0-9,20-29; empty where the system does not say (macOS)
    function cpu_list( threads ) result( list )
        logical, intent(in) :: threads
        character(len=:), allocatable :: list
        integer,          allocatable :: cpus(:)
        integer :: i, first
        cpus = allowed_cpus(threads)
        list = ''
        i    = 1
        do while( i <= size(cpus) )
            first = i
            do while( i < size(cpus) )
                if( cpus(i+1) /= cpus(i) + 1 ) exit
                i = i + 1
            end do
            if( len(list) > 0 ) list = list//','
            list = list//int2str(cpus(first))
            if( i > first ) list = list//'-'//int2str(cpus(i))
            i = i + 1
        end do
    end function cpu_list

end module simple_syslib
