!@descr: unit tests for the syslib module
module simple_syslib_tester
use simple_syslib
use simple_string
use simple_defs
use simple_test_utils
implicit none
private
public :: run_all_syslib_tests
type(string) :: test_root    ! base test directory
type(string) :: original_cwd ! cwd to restore

contains

    subroutine run_all_syslib_tests()
        write(*,'(A)') '**** running all syslib tests ****'
        call setup_test_env()
        call test_simple_touch_and_file_exists()
        call test_simple_mkdir_dir_exists_rmdir()
        call test_simple_rmdir_symlinks()
        call test_simple_rename_and_del_file()
        call test_simple_atomic_replace_and_sync()
        call test_simple_rmfile()
        call test_syslib_symlink()
        call test_simple_file_stat()
        call test_is_io_and_is_open()
        call test_is_file_open()
        call test_simple_getcwd_and_chdir()
        call test_simple_list_dirs()
        call test_simple_list_files()
        call test_simple_list_files_regexp()
        call test_simple_abspath()
        call test_getenv_wrapper()
        call test_exec_cmdline()
        call test_get_process_id()
        call test_get_peak_rss_bytes()
        call test_get_current_rss_bytes()
        call test_node_memory()
        call test_syslib_c2fortran_string()
        call test_find_next_int_dir_prefix()
        call test_is_run_dir_name()
        call test_project_discovery()
        call test_print_slurm_env_smoke()
        call teardown_test_env()
        ! call report_summary()
    end subroutine run_all_syslib_tests

    !---------------- test environment helpers ----------------

    subroutine test_project_discovery()
        type(string), allocatable :: projects(:)
        type(string) :: saved, fixture, previous
        integer      :: next_dir, nfail0
        write(*,'(A)') 'test_project_discovery'
        nfail0 = tests_failed
        call enter_fixture('project_discovery', saved, fixture)
        call resolve_project_files(string('.'), previous, next_dir, projects)
        call assert_true(allocated(projects), 'project discovery: empty candidate list is returned')
        if( allocated(projects) ) call assert_int(0,size(projects), 'project discovery: no project in an empty directory')
        call simple_touch(string('root.simple'))
        call resolve_project_files(string('.'), previous, next_dir, projects)
        call assert_true(allocated(projects), 'project discovery: current directory project is found')
        if( allocated(projects) ) call assert_int(1,size(projects), 'project discovery: one current project')
        call simple_touch(string('other.simple'))
        call resolve_project_files(string('.'), previous, next_dir, projects)
        if( allocated(projects) ) call assert_int(2,size(projects), 'project discovery: ambiguity is retained for the caller')
        call simple_mkdir(string('99notes'))
        call simple_touch(string('99notes/ignored.simple'))
        call resolve_project_files(string('.'), previous, next_dir, projects)
        call assert_int(1,next_dir, 'project discovery: a numeric prefix without an underscore does not reserve a run number')
        call assert_false(previous%is_allocated(), 'project discovery: a non-run child is not a previous run')
        call assert_true(allocated(projects), 'project discovery: non-run children leave current projects discoverable')
        if( allocated(projects) ) call assert_int(2,size(projects), 'project discovery: a non-run child does not hide current projects')
        call simple_mkdir(string('1_refine'))
        call simple_touch(string('1_refine/latest.simple'))
        call resolve_project_files(string('.'), previous, next_dir, projects)
        call assert_true(allocated(projects), 'project discovery: previous-run project is found')
        if( allocated(projects) )then
            call assert_int(1,size(projects), 'project discovery: previous run takes precedence')
            if( size(projects) == 1 )then
                call assert_true(projects(1)%has_substr('latest.simple'), 'project discovery: selected previous project')
            endif
        endif
        call simple_mkdir(string('2_refine'))
        call resolve_project_files(string('.'), previous, next_dir, projects)
        call assert_int(3,next_dir, 'project discovery: next directory number is retained')
        call assert_true(allocated(projects), 'project discovery: empty latest-run list is returned')
        if( allocated(projects) )then
            call assert_int(0,size(projects), 'project discovery: empty latest run does not fall back to older projects')
        endif
        call leave_fixture(saved, fixture, nfail0)
    end subroutine test_project_discovery

    subroutine setup_test_env()
        type(string) :: cwd
        integer      :: pid, istat
        write(*,'(A)') 'setup_test_env'
        call simple_getcwd(cwd)
        original_cwd = cwd
        pid       = get_process_id()
        test_root = cwd // '/' // 'simple_syslib_test_' // string(pid)
        if (.not. dir_exists(test_root)) then
            call simple_mkdir(test_root, verbose=.false.)
            call assert_true(dir_exists(test_root), 'setup: test_root directory created')
        end if
        call simple_chdir(test_root, status=istat)
        call assert_int(0, istat, 'setup: chdir to test_root')
    end subroutine setup_test_env

    subroutine teardown_test_env()
        integer :: istat
        write(*,'(A)') 'teardown_test_env'
        ! go back to original CWD
        call simple_chdir(original_cwd, status=istat)
        call assert_int(0, istat, 'teardown: chdir back to original CWD')
        ! remove test_root directory and its contents as best we can
        ! (tests should have cleaned up most things already)
        call simple_rmdir(test_root, status=istat)
    end subroutine teardown_test_env

    !---------------- simple_touch / file_exists / del_file ----------------

    subroutine test_simple_touch_and_file_exists()
        type(string) :: fname
        write(*,'(A)') 'test_simple_touch_and_file_exists'
        fname = 'touch_test.txt'
        call assert_true(.not. file_exists(fname), 'touch: file does not exist at start')
        call simple_touch(fname)
        call assert_true(file_exists(fname), 'touch: file exists after simple_touch')
        call assert_true(touch('touch_test.txt/child', len('touch_test.txt/child')) < 0, 'touch reports a non-directory parent')
        call del_file(fname)
        call assert_true(.not. file_exists(fname), 'del_file removes file')
    end subroutine test_simple_touch_and_file_exists

    !---------------- simple_mkdir / dir_exists / simple_rmdir ----------------

    subroutine test_simple_mkdir_dir_exists_rmdir()
        type(string) :: dname
        integer      :: istat
        write(*,'(A)') 'test_simple_mkdir_dir_exists_rmdir'
        dname = 'test_dir'
        call assert_true(.not. dir_exists(dname), 'mkdir: dir does not exist at start')
        call simple_mkdir(dname, verbose=.false.)
        call assert_true(dir_exists(dname), 'mkdir: directory exists after simple_mkdir')
        call simple_rmdir(dname, status=istat)
        call assert_int(0, istat, 'rmdir: status')
        call assert_true(.not. dir_exists(dname), 'rmdir: directory removed')
        call simple_rmdir(dname, status=istat)
        call assert_int(0, istat, 'rmdir: missing directory is a successful no-op')
    end subroutine test_simple_mkdir_dir_exists_rmdir

    subroutine test_simple_rmdir_symlinks()
        integer :: istat, i
        write(*,'(A)') 'test_simple_rmdir_symlinks'
        call simple_mkdir('tmp_syslib_target', verbose=.false.)
        call simple_touch('tmp_syslib_target/keep.txt')
        call simple_mkdir('tmp_syslib_remove', verbose=.false.)
        call simple_mkdir('tmp_syslib_remove/nested', verbose=.false.)
        call simple_touch('tmp_syslib_remove/nested/remove.txt')
        call syslib_symlink('../tmp_syslib_target', 'tmp_syslib_remove/linked_dir')
        call syslib_symlink('../missing_target', 'tmp_syslib_remove/dangling')
        call simple_rmdir('tmp_syslib_remove', status=istat)
        call assert_int(0, istat, 'rmdir: nested files and dangling links are removed')
        call assert_true(.not. dir_exists('tmp_syslib_remove'), 'rmdir: ordinary root directory is removed')
        call assert_true(file_exists('tmp_syslib_target/keep.txt'), 'rmdir: child symlink target is preserved')
        do i = 1, 2
            call simple_touch('tmp_syslib_target/keep.txt')
            call syslib_symlink('tmp_syslib_target', 'tmp_syslib_link')
            call assert_true(dir_exists('tmp_syslib_link'), 'rmdir: root symlink fixture exists')
            if( i == 1 )then
                call simple_rmdir('tmp_syslib_link', status=istat)
            else
                call simple_rmdir('tmp_syslib_link///', status=istat)
            endif
            call assert_int(0, istat, 'rmdir: root symlink removal succeeds, also with trailing slashes')
            call assert_true(.not. dir_exists('tmp_syslib_link'), 'rmdir: root symlink is removed')
            call assert_true(file_exists('tmp_syslib_target/keep.txt'), 'rmdir: root symlink target is preserved')
            call simple_rmfile('tmp_syslib_link')
        enddo
        do i = 1, 2
            call syslib_symlink('tmp_syslib_missing', 'tmp_syslib_dangling')
            if( i == 1 )then
                call simple_rmdir('tmp_syslib_dangling', status=istat)
            else
                call simple_rmdir(string('tmp_syslib_dangling///'), status=istat)
            endif
            call assert_int(0, istat, 'rmdir: dangling root link removal succeeds')
            ! Making the target exist exposes a root link that was incorrectly left behind.
            call simple_mkdir('tmp_syslib_missing', verbose=.false.)
            call assert_true(.not. file_exists('tmp_syslib_dangling'), 'rmdir: dangling root link itself was removed')
            call simple_rmfile('tmp_syslib_dangling')
            call simple_rmdir('tmp_syslib_missing')
        enddo
        call simple_rmdir('tmp_syslib_target')
    end subroutine test_simple_rmdir_symlinks

    !---------------- simple_rename + del_file ----------------

    subroutine test_simple_rename_and_del_file()
        type(string) :: src, dst
        write(*,'(A)') 'test_simple_rename_and_del_file'
        src = 'rename_src.txt'
        dst = 'rename_dst.txt'
        call simple_touch(src)
        call assert_true(file_exists(src), 'rename: src exists')
        call assert_true(.not. file_exists(dst), 'rename: dst does not exist initially')
        call simple_rename(src, dst)
        call assert_true(.not. file_exists(src), 'rename: src gone after rename')
        call assert_true(file_exists(dst), 'rename: dst exists after rename')
        call del_file(dst)
        call assert_true(.not. file_exists(dst), 'rename: dst deleted with del_file')
    end subroutine test_simple_rename_and_del_file

    subroutine test_simple_atomic_replace_and_sync()
        type(string)     :: src, dst
        integer          :: funit, io_stat, sync_stat
        character(len=8) :: value
        write(*,'(A)') 'test_simple_atomic_replace_and_sync'
        src = 'atomic_src.txt'
        dst = 'atomic_dst.txt'
        open(newunit=funit, file=src%to_char(), status='replace', action='write', iostat=io_stat)
        call assert_int(0, io_stat, 'atomic replace: source open')
        write(funit,'(A)') 'new'
        close(funit)
        open(newunit=funit, file=dst%to_char(), status='replace', action='write', iostat=io_stat)
        call assert_int(0, io_stat, 'atomic replace: destination open')
        write(funit,'(A)') 'old'
        close(funit)
        call simple_sync_file(src, sync_stat)
        call assert_int(0, sync_stat, 'atomic replace: source sync')
        call simple_atomic_replace(src, dst, io_stat)
        call assert_int(0, io_stat, 'atomic replace: publication')
        call simple_sync_dir('.', sync_stat)
        call assert_int(0, sync_stat, 'atomic replace: directory sync')
        open(newunit=funit, file=dst%to_char(), status='old', action='read', iostat=io_stat)
        call assert_int(0, io_stat, 'atomic replace: destination read')
        read(funit,'(A)',iostat=io_stat) value
        close(funit)
        call assert_int(0, io_stat, 'atomic replace: destination contents')
        call assert_char('new', trim(value), 'atomic replace: new contents published')
        call assert_true(.not. file_exists(src), 'atomic replace: source consumed')
        call del_file(dst)
    end subroutine test_simple_atomic_replace_and_sync

    !---------------- simple_rmfile ----------------

    subroutine test_simple_rmfile()
        type(string) :: fname
        integer      :: istat
        write(*,'(A)') 'test_simple_rmfile'
        fname = 'rmfile_test.txt'
        call simple_touch(fname)
        call assert_true(file_exists(fname), 'rmfile: file exists before remove')
        call simple_rmfile(fname, status=istat)
        call assert_int(0, istat, 'rmfile: remove existing file status')
        call assert_true(.not. file_exists(fname), 'rmfile: existing file removed')
        call simple_rmfile(fname, status=istat)
        call assert_int(0, istat, 'rmfile: missing file returns success')
        call syslib_symlink('missing_symlink_target.txt', fname)
        call assert_true(.not. file_exists(fname), 'rmfile: dangling link does not resolve')
        call simple_rmfile(fname, status=istat)
        call assert_int(0, istat, 'rmfile: remove dangling link status')
        call simple_touch('missing_symlink_target.txt')
        call syslib_symlink('missing_symlink_target.txt', fname)
        call assert_true(file_exists(fname), 'rmfile: dangling link directory entry was removed')
        call simple_rmfile(fname)
        call del_file('missing_symlink_target.txt')
    end subroutine test_simple_rmfile

    !---------------- syslib_symlink ----------------

    subroutine test_syslib_symlink()
        type(string) :: target, link
        write(*,'(A)') 'test_syslib_symlink'
        target = 'symlink_target.txt'
        link   = 'symlink_link.txt'
        call simple_touch(target)
        call assert_true(file_exists(target), 'symlink: target exists')
        call syslib_symlink(target, link)
        call assert_true(file_exists(link), 'symlink: link appears in filesystem')
        call del_file(link)
        call del_file(target)
    end subroutine test_syslib_symlink

    !---------------- simple_file_stat ----------------

    subroutine test_simple_file_stat()
        integer(int64), parameter   :: JAN_2040 = 2208988800_int64
        integer(int64), allocatable :: buf(:)
        integer(int64) :: atime, mtime
        type(string)   :: fname
        integer        :: istat, u
        write(*,'(A)') 'test_simple_file_stat'
        fname = 'stat_test.txt'
        call exec_cmdline('printf abc > stat_test.txt && TZ=UTC0 touch -t 204001010000.00 stat_test.txt', exitstat=istat)
        call assert_int(0, istat, 'stat: request 1 January 2040 UTC')
        ! Older XFS volumes clamp the date. A reader can also change just the access time.
        call exec_cmdline('(stat -c "%X %Y" stat_test.txt 2>/dev/null || stat -f "%a %m" stat_test.txt) > stat_times.txt', &
            &exitstat=istat)
        call assert_int(0, istat, 'stat: read host timestamps')
        open(newunit=u, file='stat_times.txt', status='old', action='read')
        read(u,*) atime, mtime
        close(u, status='delete')
        call assert_true(mtime == JAN_2040 .or. mtime == 2147483647_int64, 'stat: host stored 2040 or its 2038 limit')
        call simple_file_stat(fname, istat, buf)
        call assert_int(0, istat, 'stat: simple_file_stat status')
        call assert_true(allocated(buf), 'stat: buffer allocated')
        call assert_int(13, size(buf), 'stat: buffer size 13')
        call assert_int(64, storage_size(buf), 'stat: 64-bit file timestamps')
        call assert_true(buf(8) == 3_int64, 'stat: file size in bytes')
        call assert_true(buf(9) == atime, 'stat: stored access time')
        call assert_true(buf(10) == mtime, 'stat: stored modification time')
        call simple_file_stat('stat_test.txt', istat, buf)
        call assert_int(0, istat, 'stat: character path')
        call assert_true(buf(10) == mtime, 'stat: character path preserves the modification time')
        call del_file(fname)
        call simple_file_stat(fname, istat, buf)
        call assert_true(istat /= 0, 'stat: missing file reports an error')
        call assert_true(all(buf == 0_int64), 'stat: missing file leaves zero fields')
    end subroutine test_simple_file_stat

    !---------------- is_io / is_open ----------------

    subroutine test_is_io_and_is_open()
        integer :: u, ios
        write(*,'(A)') 'test_is_io_and_is_open'
        call assert_true(is_io(ERROR_UNIT),  'is_io: ERROR_UNIT')
        call assert_true(is_io(OUTPUT_UNIT), 'is_io: OUTPUT_UNIT')
        call assert_true(is_io(INPUT_UNIT),  'is_io: INPUT_UNIT')
        ! scratch file
        open(newunit=u, status='scratch', iostat=ios)
        call assert_int(0, ios, 'is_open: open scratch')
        call assert_true(is_open(u), 'is_open: scratch file is open')
        close(u, iostat=ios)
        call assert_int(0, ios, 'is_open: close scratch')
        call assert_true(.not. is_open(u), 'is_open: closed unit reports not open')
    end subroutine test_is_io_and_is_open

    !---------------- is_file_open ----------------

    subroutine test_is_file_open()
        type(string) :: fname
        integer      :: u, ios
        write(*,'(A)') 'test_is_file_open'
        fname = 'open_test.txt'
        open(newunit=u, file=fname%to_char(), status='replace', iostat=ios)
        call assert_int(0, ios, 'is_file_open: open file')
        call assert_true(is_file_open(fname), 'is_file_open: file is reported open')
        close(u, iostat=ios)
        call assert_int(0, ios, 'is_file_open: close file')
        call assert_true(.not. is_file_open(fname), 'is_file_open: file not open after close')
        call del_file(fname)
    end subroutine test_is_file_open

    !---------------- simple_getcwd / simple_chdir ----------------

    subroutine test_simple_getcwd_and_chdir()
        type(string) :: cwd_now, cwd_saved
        type(string) :: subdir
        integer      :: istat
        write(*,'(A)') 'test_simple_getcwd_and_chdir'
        call simple_getcwd(cwd_saved)
        call assert_true(.not. cwd_saved%is_blank(), 'getcwd: not blank')
        subdir = 'cwd_test_dir'
        call simple_mkdir(subdir, verbose=.false.)
        call simple_chdir(subdir, status=istat)
        call assert_int(0, istat, 'chdir: change into subdir')
        call simple_getcwd(cwd_now)
        call assert_true(cwd_now%has_substr(subdir), 'chdir: cwd contains subdir name')
        call simple_chdir(cwd_saved, status=istat)
        call assert_int(0, istat, 'chdir: back to saved cwd')
        call simple_rmdir(subdir, status=istat)
    end subroutine test_simple_getcwd_and_chdir

    !---------------- simple_list_dirs ----------------

    subroutine test_simple_list_dirs()
        type(string), allocatable :: dirs(:)
        type(string) :: d1, d2
        integer      :: i, stat
        write(*,'(A)') 'test_simple_list_dirs'
        d1 = 'ldir_1'
        d2 = 'ldir_2'
        call simple_mkdir(d1, verbose=.false.)
        call simple_mkdir(d2, verbose=.false.)
        dirs = simple_list_dirs('.', status=stat)
        call assert_int(0, stat, 'list_dirs: status')
        ! just check that both names appear at least once
        call assert_true(any([ (dirs(i) == d1, i=1,size(dirs)) ]), 'list_dirs: contains d1')
        call assert_true(any([ (dirs(i) == d2, i=1,size(dirs)) ]), 'list_dirs: contains d2')
        if (allocated(dirs)) deallocate(dirs)
        call simple_rmdir(d1, status=stat)
        call simple_rmdir(d2, status=stat)
    end subroutine test_simple_list_dirs

    !---------------- simple_list_files ----------------

    subroutine test_simple_list_files()
        type(string), allocatable :: list(:)
        type(string) :: f1, f2, d1, nested, marker
        integer      :: i, istat
        logical      :: has_blank
        write(*,'(A)') 'test_simple_list_files'
        f1     = 'list_item_a.txt'
        f2     = 'list_item_b.txt'
        d1     = 'list_item_dir.txt'
        nested = d1//'/'//'nested.txt'
        marker = 'list_item_TASK_FINISHED'
        call simple_touch(f1)
        call simple_touch(f2)
        call simple_touch(marker)
        call simple_mkdir(d1, verbose=.false.)
        call simple_touch(nested)
        call simple_list_files('list_item*', list)
        call assert_true(allocated(list), 'list_files: list allocated')
        call assert_int(3, size(list), 'list_files: returns only matching files')
        call assert_true(any(list == f1), 'list_files: contains f1')
        call assert_true(any(list == f2), 'list_files: contains f2')
        call assert_true(any(list == marker), 'list_files: contains extensionless marker')
        call assert_true(.not. any(list == d1), 'list_files: excludes matching directory')
        call assert_true(.not. any(list == nested), 'list_files: excludes nested file')
        has_blank = .false.
        do i = 1, size(list)
            if( list(i)%is_blank() ) has_blank = .true.
        enddo
        call assert_true(.not. has_blank, 'list_files: excludes blank entries')
        if (allocated(list)) deallocate(list)
        call del_file(f1)
        call del_file(f2)
        call del_file(marker)
        call del_file(nested)
        call simple_rmdir(d1, status=istat)
    end subroutine test_simple_list_files

    !---------------- simple_list_files_regexp ----------------

    subroutine test_simple_list_files_regexp()
        type(string), allocatable :: list(:)
        type(string) :: d, f1, f2
        integer      :: istat
        write(*,'(A)') 'test_simple_list_files_regexp'
        d  = 'regdir'
        call simple_mkdir(d, verbose=.false.)
        f1 = d//'/'//'data_001.log'
        f2 = d//'/'//'note.txt'
        call simple_touch(f1)
        call simple_touch(f2)
        call simple_list_files_regexp(d, 'data_.*\.log', list)
        call assert_true(allocated(list), 'list_files_regexp: list allocated')
        call assert_true(any(list == f1), 'list_files_regexp: contains matching file')
        call assert_true(.not. any(list == f2), 'list_files_regexp: does not contain non-matching file')
        if (allocated(list)) deallocate(list)
        call del_file(f1)
        call del_file(f2)
        call simple_rmdir(d, status=istat)
    end subroutine test_simple_list_files_regexp

    !---------------- simple_abspath ----------------

    subroutine test_simple_abspath()
        type(string) :: fname, absname, cwd
        integer      :: istat
        write(*,'(A)') 'test_simple_abspath'
        fname = 'abs_test.txt'
        call simple_touch(fname)
        absname = simple_abspath(fname, status=istat, check_exists=.true.)
        call assert_int(0, istat, 'abspath: status')
        ! crude check: absolute path should start with '/'
        call assert_true(absname%has_substr('/') .or. absname%has_substr('\'), 'abspath: contains path separator')
        call simple_getcwd(cwd)
        call assert_char(cwd%to_char()//'/abs_test.txt', absname%to_char(), 'abspath: an existing file resolves in the cwd')
        call del_file(fname)
        ! a path that does not exist yet is made absolute against the cwd, unchanged
        ! (the realpath fallback used to overwrite its first character: 'no_such' -> '/o_such')
        absname = simple_abspath(string('no_such_dir/abs_test_missing.txt'), status=istat, check_exists=.false.)
        call assert_int(0, istat, 'abspath: status of a missing path')
        call assert_char(cwd%to_char()//'/no_such_dir/abs_test_missing.txt', absname%to_char(), &
            &'abspath: a missing relative path is prefixed with the cwd')
        absname = simple_abspath('/no_such_root/abs_test_missing.txt', check_exists=.false.)
        call assert_char('/no_such_root/abs_test_missing.txt', absname%to_char(), &
            &'abspath: a missing absolute path is returned as given')
    end subroutine test_simple_abspath

    !---------------- simple_getenv wrappers ----------------

    subroutine test_getenv_wrapper()
        integer      :: status
        type(string) :: s
        write(*,'(A)') 'test_getenv_wrappers'
        ! choose a variable that almost always exists, e.g. PATH
        s = simple_getenv('PATH', status)
        call assert_true(status == 0 .or. status == 1, 'getenv_1: status 0 or 1')
        if (status == 0) then
            call assert_true(s%strlen_trim() > 0, 'getenv_1: non-empty PATH')
        end if
    end subroutine test_getenv_wrapper

    !---------------- exec_cmdline ----------------

    subroutine test_exec_cmdline()
        integer :: exitstat
        write(*,'(A)') 'test_exec_cmdline'
        call exec_cmdline('true', waitflag=.true., suppress_errors=.false., exitstat=exitstat)
        call assert_int(0, exitstat, 'exec_cmdline: success command exit status')
        ! Another command that writes a file
        call exec_cmdline('echo hello > exec_test.txt', waitflag=.true., suppress_errors=.true., exitstat=exitstat)
        call assert_true(file_exists('exec_test.txt'), 'exec_cmdline: created file')
        call del_file('exec_test.txt')
    end subroutine test_exec_cmdline

    !---------------- get_process_id ----------------

    subroutine test_get_process_id()
        integer(4) :: pid
        write(*,'(A)') 'test_get_process_id'
        pid = get_process_id()
        call assert_true(pid > 0, 'get_process_id: positive pid')
    end subroutine test_get_process_id

    subroutine test_get_peak_rss_bytes()
        use, intrinsic :: iso_c_binding, only: c_int64_t
        integer(c_int64_t) :: peak_rss
        write(*,'(A)') 'test_get_peak_rss_bytes'
        peak_rss = get_peak_rss_bytes()
        call assert_true(peak_rss > 0_c_int64_t, 'get_peak_rss_bytes: positive process high-water mark')
    end subroutine test_get_peak_rss_bytes

    subroutine test_get_current_rss_bytes()
        use, intrinsic :: iso_c_binding, only: c_int64_t
        integer(c_int64_t) :: current_rss
        write(*,'(A)') 'test_get_current_rss_bytes'
        current_rss = get_current_rss_bytes()
        call assert_true(current_rss == -1_c_int64_t .or. current_rss > 0_c_int64_t, &
            &'get_current_rss_bytes: positive resident set or unsupported sentinel')
    end subroutine test_get_current_rss_bytes

    subroutine test_node_memory()
        integer(int64) :: total, avail
        total = get_node_mem_total_bytes()
        avail = get_node_mem_available_bytes()
        call assert_true(total > 0_int64, 'node memory size is available')
        call assert_true(avail >= 0_int64 .and. avail <= total, 'available node memory is within physical memory')
    end subroutine test_node_memory

    !---------------- syslib_c2fortran_string ----------------

    subroutine test_syslib_c2fortran_string()
        character(len=32) :: s
        integer           :: l
        write(*,'(A)') 'test_syslib_c2fortran_string'
        s = 'hello'//char(0)//'garbage'
        call syslib_c2fortran_string(s, len=l)
        call assert_int(5, l, 'c2fortran_string: length up to null terminator')
        call assert_char('hello', s(1:l), 'c2fortran_string: content up to null terminator')
    end subroutine test_syslib_c2fortran_string

    !---------------- find_next_int_dir_prefix ----------------

    subroutine test_find_next_int_dir_prefix()
        character(len=12), parameter :: rejected(5) = &
            &[character(len=12) :: '99run', '100', '101_', '102run_more', '_103']
        type(string) :: saved, fixture, d1, d2, last
        integer      :: next, i, nfail0
        write(*,'(A)') 'test_find_next_int_dir_prefix'
        nfail0 = tests_failed
        call enter_fixture('int_dir_prefix', saved, fixture)
        next = find_next_int_dir_prefix(string('.'), last_prev_dir=last)
        call assert_int(1, next, 'find_next_int_dir_prefix: an empty directory starts at 1')
        call assert_false(last%is_allocated(), 'find_next_int_dir_prefix: an empty directory has no previous run')
        do i=1,size(rejected)
            call simple_mkdir(string(trim(rejected(i))), verbose=.false.)
        enddo
        next = find_next_int_dir_prefix(string('.'), last_prev_dir=last)
        call assert_int(1, next, 'find_next_int_dir_prefix: names outside <digits>_<name> do not reserve run numbers')
        call assert_false(last%is_allocated(), 'find_next_int_dir_prefix: non-run directories are not previous runs')
        d1 = '1_refine'
        d2 = '12_selection'
        call simple_mkdir(d1, verbose=.false.)
        call simple_mkdir(d2, verbose=.false.)
        next = find_next_int_dir_prefix(string('.'), last_prev_dir=last)
        call assert_int(13, next, 'find_next_int_dir_prefix: the highest valid run number determines the next')
        call assert_char(d2%to_char(), last%to_char(), 'find_next_int_dir_prefix: the highest-numbered run is returned')
        call simple_rmdir(d2)
        next = find_next_int_dir_prefix(string('.'))
        call assert_int(2, next, 'find_next_int_dir_prefix: the previous-run output is optional')
        call simple_rmdir(d1)
        next = find_next_int_dir_prefix(string('.'), last_prev_dir=last)
        call assert_int(1, next, 'find_next_int_dir_prefix: removing all valid runs resets numbering')
        call assert_false(last%is_allocated(), 'find_next_int_dir_prefix: no stale previous run is returned')
        call leave_fixture(saved, fixture, nfail0)
    end subroutine test_find_next_int_dir_prefix

    ! a run folder is <digits>_<name>, as int2str(n)//'_'//prg and NICE's <n>_<prog> make it
    subroutine test_is_run_dir_name()
        write(*,'(A)') 'test_is_run_dir_name'
        call assert_true(is_run_dir_name('7_solve2D'),          'is_run_dir_name: 7_solve2D is a run folder')
        call assert_true(is_run_dir_name('12_selection'),       'is_run_dir_name: several digits')
        call assert_true(is_run_dir_name('12_more_names'),      'is_run_dir_name: the name may contain underscores')
        call assert_false(is_run_dir_name('ds_new_workspace_1'), 'is_run_dir_name: a name without leading digits is not')
        call assert_false(is_run_dir_name('.workspace_1'),       'is_run_dir_name: a NICE workspace folder is not')
        call assert_false(is_run_dir_name('3run'),               'is_run_dir_name: digits need the underscore')
        call assert_false(is_run_dir_name('2024'),               'is_run_dir_name: digits alone are not')
        call assert_false(is_run_dir_name('7_'),                 'is_run_dir_name: the name must not be empty')
        call assert_false(is_run_dir_name('7_   '),              'is_run_dir_name: the name must not be blank')
        call assert_false(is_run_dir_name('_x'),                 'is_run_dir_name: an underscore needs digits before it')
        call assert_false(is_run_dir_name(''),                   'is_run_dir_name: an empty name is not')
    end subroutine test_is_run_dir_name

    !---------------- print_slurm_env (smoke test) ----------------

    subroutine test_print_slurm_env_smoke()
        write(*,'(A)') 'test_print_slurm_env_smoke'
        call print_slurm_env()
        ! just ensure no crash
        call assert_true(.true., 'print_slurm_env: smoke test')
    end subroutine test_print_slurm_env_smoke

end module simple_syslib_tester
