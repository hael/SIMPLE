!@descr: unit tests for the job controller of the queue systems (simple_qsys_ctrl) on the local backend
! The unit tests build the controller over the local backend and read its state and the scripts it writes
! (partition scripts carrying fromp/top/part/nparts, single-job scripts from a chash or a
! cmdline, a multi-job script), the job-status round trip, the computing-unit bookkeeping and
! the streaming stack (size, particle range, done/fail stacks, clear), and the batch parts that
! failed (a non-zero or lost exit status). The platform suite also submits real local jobs.
! Scripts are written in the suite's directory and deleted.
module simple_qsys_ctrl_tester
use simple_core_module_api
use simple_qsys_local,      only: qsys_local
use simple_qsys_ctrl,       only: qsys_ctrl
use simple_qsys_job_record, only: cancel_queued_job, cancel_unfinished_jobs, job_left_unfinished, fresh_job_dir,&
    &query_job, check_job_lost, JOB_ALIVE, JOB_GONE, JOB_UNKNOWN, JOB_LOST_EXIT_CODE
use simple_cmdline,         only: cmdline
use simple_test_utils
implicit none
private
public :: run_all_qsys_ctrl_tests, run_local_submission_tests

integer, parameter :: NPARTS  = 4   ! partitions
integer, parameter :: NPTCLS  = 100 ! particles, split evenly: 1-25, 26-50, 51-75, 76-100
integer, parameter :: NCUNITS = 2   ! computing units (< NPARTS)

contains

    subroutine run_all_qsys_ctrl_tests()
        write(*,'(A)') '**** running all qsys control tests ****'
        call test_constructor_and_kill()
        call test_jobs_status_round_trip()
        call test_computing_units()
        call test_prep_part_jobs()
        call test_single_job_scripts()
        call test_multi_job_script()
        call test_streaming_stack()
        call test_async_job_record_and_fresh_dir()
        call test_cancel_unfinished_jobs()
        call test_job_liveness()
        call test_failed_parts()
    end subroutine run_all_qsys_ctrl_tests

    !> a partition script records itself and writes its exit status; a submitted part without its
    !! finished sentinel fails on a non-zero or lost status, not on a zero one or none
    subroutine test_failed_parts()
        integer,          allocatable, target :: parts(:,:)
        character(len=:), allocatable         :: txt
        logical,          allocatable         :: done(:), submitted(:)
        integer,          allocatable         :: failed(:)
        type(qsys_local) :: qsys_obj
        type(qsys_ctrl)  :: ctrl
        type(chash)      :: job_descr, q_descr
        type(string)     :: cwd_saved, root
        integer          :: nfail0
        write(*,'(A)') 'test_failed_parts'
        nfail0 = tests_failed
        call enter_fixture('qsys_failed_parts', cwd_saved, root)
        call make_ctrl(qsys_obj, parts, ctrl)
        call job_descr%new(10)
        call job_descr%set('prg',  'refine2D')
        call job_descr%set('nthr', '1')
        call q_descr%new(10)
        call q_descr%set('qsys_name', 'local')
        call ctrl%prep_part_jobs(job_descr, string('.mrc'), q_descr)
        txt = file_text('distr_simple_script_2')
        call assert_true(index(txt, 'EXIT_CODE_JOB_2'//JOB_INFO_EXT) > 0, 'a partition script records itself')
        call assert_true(index(txt, 'echo $? > EXIT_CODE_JOB_2') > 0, 'and writes its exit status')
        call ctrl%get_jobs_status(done, submitted)
        done      = .false.
        submitted = .true.
        call ctrl%set_jobs_status(done, submitted)
        failed = ctrl%failed_parts()
        call assert_int(0, size(failed), 'no part has failed while none wrote a status')
        call write_lines('EXIT_CODE_JOB_1', '0')
        call write_lines('EXIT_CODE_JOB_2', '1')
        call write_lines('EXIT_CODE_JOB_3', int2str(JOB_LOST_EXIT_CODE))
        failed = ctrl%failed_parts()
        call assert_int(2, size(failed), 'two parts have failed')
        if( size(failed) == 2 ) call assert_true(all(failed == [2,3]), 'the non-zero and the lost status, not the zero one')
        call job_descr%kill
        call q_descr%kill
        call ctrl%kill
        call qsys_obj%kill
        call leave_fixture(cwd_saved, root, nfail0)
    end subroutine test_failed_parts

    !> Submit to two lanes. A worker failure and a refused CPU range both return a status.
    subroutine run_local_submission_tests()
        use simple_qsys_lanes, only: qsys_lanes
        integer,          parameter           :: WAIT_S = 30
        integer,          allocatable, target :: parts(:,:)
        character(len=:), allocatable         :: cwd_glob_saved
        integer,          allocatable         :: failed(:)
        type(qsys_local), target              :: qsys_obj
        type(qsys_lanes), pointer             :: lanes
        type(qsys_ctrl) :: ctrl
        type(chash)     :: job_descr, q_descr
        type(string)    :: cwd_saved, root, exit_file, record_file
        integer         :: nfail0, it, wave, last, lane, ipart, code, pin_status
        logical         :: err
        write(*,'(A)') '**** running local submission tests ****'
        nfail0 = tests_failed
        call enter_fixture('qsys_failed_local_parts', cwd_saved, root)
        ! the scripts change to CWD_GLOB before they run
        cwd_glob_saved = trim(CWD_GLOB)
        CWD_GLOB = root%to_char()
        call qsys_obj%new()
        parts = split_nobjs_even(NPTCLS, NPARTS)
        call ctrl%new(string("sh -c 'exit 23'"), qsys_obj, parts, [1, NPARTS], NPARTS, .false.)
        allocate(lanes)
        call lanes%new(NCUNITS)
        call lanes%set_lane(1, 'cpu', 1, -1, 0, 'unpinned')
        call lanes%set_lane(2, 'cpu', 1, 65535, 1, 'unavailable CPU')
        call ctrl%set_lanes(lanes)
        call exec_cmdline('if command -v taskset >/dev/null; then taskset -c 65535-65535 true 2>/dev/null; fi', &
            &exitstat=pin_status, suppress_errors=.true.)
        call job_descr%new(10)
        call job_descr%set('prg', 'none')
        call q_descr%new(10)
        call q_descr%set('qsys_name', 'local')
        call ctrl%prep_part_jobs(job_descr, string('.mrc'), q_descr)
        do wave = 1, NPARTS / NCUNITS
            last = wave * NCUNITS
            call ctrl%submit_scripts
            if( wave == 1 ) call assert_false(file_exists(lanes%record_fname(3, 1)), 'the third part waits for a lane')
            do it = 1, WAIT_S
                failed = ctrl%failed_parts()
                if( size(failed) == last ) exit
                call sleep(1)
            end do
            call assert_int(last, size(failed), 'the master sees every submitted failure')
            if( size(failed) /= last ) exit
            do lane = 1, NCUNITS
                ipart = last - NCUNITS + lane
                exit_file = 'EXIT_CODE_JOB_'//int2str(ipart)
                call assert_true(file_exists(exit_file//JOB_INFO_EXT), 'the part registered before binding')
                record_file = lanes%record_fname(ipart, 1)
                call assert_true(index(file_text(record_file%to_char()), 'lane: '//int2str(lane)) > 0, &
                    &'the controller wrote the allocation of the lane it assigned')
                call assert_int(0, lanes%lane_of(ipart), 'the ended part released its lane')
                call read_exit_code(exit_file, code, err)
                call assert_false(err, 'the part published an exit status')
                if( lane == 2 .and. pin_status /= 0 )then
                    call assert_int(pin_status, code, 'the part returned the taskset failure')
                else
                    call assert_int(23, code, 'the worker returned its own status')
                endif
            end do
        end do
        CWD_GLOB = cwd_glob_saved
        call job_descr%kill
        call q_descr%kill
        call ctrl%kill
        call lanes%kill
        deallocate(lanes)
        call qsys_obj%kill
        call leave_fixture(cwd_saved, root, nfail0)
    end subroutine run_local_submission_tests

    !> a local job of this host is alive while its process is, gone once it is not; one of another
    !! host cannot be told; a job gone at two checks in a row gets the lost status written
    subroutine test_job_liveness()
        character(len=*), parameter :: EXIT_CODE = 'EXIT_CODE_live'
        type(string) :: cwd_saved, root, host
        integer      :: nfail0, last_check, nmisses, code
        logical      :: l_lost, err
        write(*,'(A)') 'test_job_liveness'
        nfail0 = tests_failed
        call enter_fixture('qsys_job_liveness', cwd_saved, root)
        call exec_cmdline('hostname > host.txt', suppress_errors=.true.)
        host = file_text('host.txt')
        host = trim(adjustl(host%to_char()))
        ! this process: alive
        call write_lines(EXIT_CODE//JOB_INFO_EXT, int2str(get_process_id()), host%to_char(), 'none 0')
        call assert_int(JOB_ALIVE, query_job(string(EXIT_CODE)), 'a local job whose process runs is alive')
        ! a process that does not exist: gone
        call write_lines(EXIT_CODE//JOB_INFO_EXT, '4194303', host%to_char(), 'none 0')
        call assert_int(JOB_GONE, query_job(string(EXIT_CODE)), 'one whose process is gone is gone')
        ! another host: cannot be told
        call write_lines(EXIT_CODE//JOB_INFO_EXT, '12345', 'no-such-host.invalid', 'none 0')
        call assert_int(JOB_UNKNOWN, query_job(string(EXIT_CODE)), 'a local job of another host cannot be told')
        ! gone at two checks in a row: lost
        call write_lines(EXIT_CODE//JOB_INFO_EXT, '4194303', host%to_char(), 'none 0')
        last_check = 0
        nmisses    = 0
        l_lost = check_job_lost(string(EXIT_CODE), last_check, nmisses, interval_s=0)
        call assert_false(l_lost, 'one miss is not enough')
        call assert_int(1, nmisses, 'it is counted')
        l_lost = check_job_lost(string(EXIT_CODE), last_check, nmisses, interval_s=0)
        call assert_true(l_lost, 'two in a row: lost')
        call assert_true(file_exists(string(EXIT_CODE)), 'its exit status is written')
        call read_exit_code(string(EXIT_CODE), code, err)
        call assert_int(JOB_LOST_EXIT_CODE, code, 'as the lost status')
        call assert_int(JOB_UNKNOWN, query_job(string(EXIT_CODE)), 'a job with a status is not queried')
        call leave_fixture(cwd_saved, root, nfail0)
    end subroutine test_job_liveness

    !> the jobs recorded at any depth under a folder that wrote no exit status are sent a cancel
    !! (a stage the master had to kill); finished ones are left alone
    subroutine test_cancel_unfinished_jobs()
        type(string) :: cwd_saved, root
        integer      :: nfail0, ncancelled
        write(*,'(A)') 'test_cancel_unfinished_jobs'
        nfail0 = tests_failed
        call enter_fixture('qsys_cancel_unfinished', cwd_saved, root)
        call simple_mkdir(string('stage'))
        call simple_mkdir(string('stage/a'))
        call simple_mkdir(string('stage/a/b'))
        call simple_mkdir(string('stage/c'))
        ! records of another host without a scheduler id: the cancel acts there only
        call write_lines('stage/EXIT_CODE_top'//JOB_INFO_EXT,     '12345', 'no-such-host.invalid', 'none 0')
        call write_lines('stage/a/b/EXIT_CODE_deep'//JOB_INFO_EXT, '12346', 'no-such-host.invalid', 'none 0')
        call write_lines('stage/c/EXIT_CODE_done'//JOB_INFO_EXT,  '12347', 'no-such-host.invalid', 'none 0')
        call write_lines('stage/c/EXIT_CODE_done', '0')
        call cancel_unfinished_jobs(string('stage'), ncancelled)
        call assert_int(2, ncancelled, 'the two unfinished jobs, at any depth, are sent a cancel')
        call cancel_unfinished_jobs(string('no_such_stage'), ncancelled)
        call assert_int(0, ncancelled, 'a folder that does not exist has none')
        call leave_fixture(cwd_saved, root, nfail0)
    end subroutine test_cancel_unfinished_jobs

    !> a directory whose job recorded itself and wrote no exit status is moved aside before a new
    !! job starts there; a finished job is never cancelled and its directory is kept
    subroutine test_async_job_record_and_fresh_dir()
        character(len=*), parameter :: EXIT_CODE = 'job/EXIT_CODE_test'
        type(string) :: cwd_saved, root
        integer      :: nfail0
        write(*,'(A)') 'test_async_job_record_and_fresh_dir'
        nfail0 = tests_failed
        call enter_fixture('qsys_async_fresh_dir', cwd_saved, root)
        call simple_mkdir(string('job'))
        call assert_false(job_left_unfinished(string(EXIT_CODE)), 'a job that has not recorded itself is not unfinished')
        call write_lines(EXIT_CODE//JOB_INFO_EXT, '12345', 'no-such-host.invalid', 'none 0')
        call assert_true(job_left_unfinished(string(EXIT_CODE)), 'a recorded job without an exit status is unfinished')
        call fresh_job_dir(string('job'), 'test')
        call assert_true(dir_exists(string('job_unfinished1')), 'the directory of an unfinished job is moved aside')
        call assert_true(dir_exists(string('job')), 'and made afresh')
        call assert_false(job_left_unfinished(string(EXIT_CODE)), 'without the record')
        ! a finished job
        call write_lines(EXIT_CODE//JOB_INFO_EXT, '12345', 'no-such-host.invalid', 'none 0')
        call write_lines(EXIT_CODE, '0')
        call assert_false(job_left_unfinished(string(EXIT_CODE)), 'a recorded job with an exit status is finished')
        call assert_false(cancel_queued_job(string(EXIT_CODE)), 'and is never cancelled')
        call fresh_job_dir(string('job'), 'test')
        call assert_false(dir_exists(string('job_unfinished2')), 'its directory is kept')
        ! a running job of another host without a scheduler id: the cancel is sent, and acts there only
        call del_file(EXIT_CODE)
        call assert_true(cancel_queued_job(string(EXIT_CODE)), 'a recorded running job is sent a cancel')
        call leave_fixture(cwd_saved, root, nfail0)
    end subroutine test_async_job_record_and_fresh_dir

    !> writes up to three lines to @p fname
    subroutine write_lines( fname, line1, line2, line3 )
        character(len=*),           intent(in) :: fname, line1
        character(len=*), optional, intent(in) :: line2, line3
        integer :: funit, ios
        open(newunit=funit, file=fname, status='replace', action='write', iostat=ios)
        if( ios /= 0 ) return
        write(funit,'(a)') line1
        if( present(line2) ) write(funit,'(a)') line2
        if( present(line3) ) write(funit,'(a)') line3
        close(funit)
    end subroutine write_lines

    !> a local backend, the even parts table and a controller over all partitions
    subroutine make_ctrl( qsys_obj, parts, ctrl, stream )
        type(qsys_local),     intent(out), target :: qsys_obj
        integer, allocatable, intent(out), target :: parts(:,:)
        type(qsys_ctrl),      intent(out)         :: ctrl
        logical, optional,    intent(in)          :: stream
        logical :: sstream
        sstream = .false.
        if( present(stream) ) sstream = stream
        call qsys_obj%new()
        parts = split_nobjs_even(NPTCLS, NPARTS)
        call ctrl%new(string('simple_private_exec'), qsys_obj, parts, [1, NPARTS], NCUNITS, sstream)
    end subroutine make_ctrl

    !> the whole text of a small file, lines joined by blanks ('' when it cannot be read)
    function file_text( fname ) result( txt )
        character(len=*), intent(in) :: fname
        character(len=:), allocatable :: txt
        character(len=4096) :: line
        integer             :: funit, ios
        txt = ''
        open(newunit=funit, file=fname, status='old', action='read', iostat=ios)
        if( ios /= 0 ) return
        do
            read(funit, '(a)', iostat=ios) line
            if( ios /= 0 ) exit
            txt = txt//' '//trim(line)
        end do
        close(funit)
    end function file_text

    subroutine test_constructor_and_kill()
        integer, allocatable, target :: parts(:,:)
        type(qsys_local) :: qsys_obj
        type(qsys_ctrl)  :: ctrl
        write(*,'(A)') 'test_constructor_and_kill'
        call make_ctrl(qsys_obj, parts, ctrl)
        call assert_true(ctrl%exists(), 'the controller exists after new')
        call ctrl%kill
        call assert_false(ctrl%exists(), 'the controller does not exist after kill')
        call ctrl%kill ! a second kill is a no-op
        call assert_false(ctrl%exists(), 'a second kill is harmless')
        call qsys_obj%kill
    end subroutine test_constructor_and_kill

    !> a fresh controller has nothing done or submitted; set/get round-trips per partition
    subroutine test_jobs_status_round_trip()
        integer, allocatable, target :: parts(:,:)
        logical, allocatable         :: done(:), submitted(:)
        type(qsys_local) :: qsys_obj
        type(qsys_ctrl)  :: ctrl
        write(*,'(A)') 'test_jobs_status_round_trip'
        call make_ctrl(qsys_obj, parts, ctrl)
        call ctrl%get_jobs_status(done, submitted)
        call assert_int(NPARTS, size(done), 'one job status per partition')
        call assert_true(count(done) == 0 .and. count(submitted) == 0, 'a fresh controller has nothing done or submitted')
        done(1) = .true.; submitted(1) = .true.
        done(3) = .true.; submitted(3) = .true.
        call ctrl%set_jobs_status(done, submitted)
        deallocate(done, submitted)
        call ctrl%get_jobs_status(done, submitted)
        call assert_true(all(done .eqv. [.true.,.false.,.true.,.false.]), 'done flags round-trip per partition')
        call assert_true(all(submitted .eqv. [.true.,.false.,.true.,.false.]), 'submitted flags round-trip per partition')
        call ctrl%print_jobs_status()
        call ctrl%kill
        call qsys_obj%kill
    end subroutine test_jobs_status_round_trip

    subroutine test_computing_units()
        integer, allocatable, target :: parts(:,:)
        type(qsys_local) :: qsys_obj
        type(qsys_ctrl)  :: ctrl
        write(*,'(A)') 'test_computing_units'
        call make_ctrl(qsys_obj, parts, ctrl)
        call assert_int(NCUNITS, ctrl%get_ncomputing_units_avail(), 'every computing unit is free after new')
        call ctrl%free_all_cunits()
        call assert_int(NCUNITS, ctrl%get_ncomputing_units_avail(), 'free_all_cunits leaves every unit free')
        call ctrl%kill
        call qsys_obj%kill
    end subroutine test_computing_units

    !> one script per partition carrying its particle range; the job description is restored
    subroutine test_prep_part_jobs()
        integer,          allocatable, target :: parts(:,:)
        character(len=:), allocatable         :: txt
        type(qsys_local) :: qsys_obj
        type(qsys_ctrl)  :: ctrl
        type(chash)      :: job_descr, q_descr
        integer          :: ip, nmissing
        write(*,'(A)') 'test_prep_part_jobs'
        call make_ctrl(qsys_obj, parts, ctrl)
        call job_descr%new(20)
        call job_descr%set('prg',  'refine2D')
        call job_descr%set('nthr', '1')
        call job_descr%set('ncls', '50')
        call q_descr%new(10)
        call q_descr%set('qsys_name', 'local')
        call ctrl%prep_part_jobs(job_descr, string('.mrc'), q_descr)
        nmissing = 0
        do ip = 1, NPARTS
            if( .not. file_exists('distr_simple_script_'//int2str(ip)) ) nmissing = nmissing + 1
        end do
        call assert_int(0, nmissing, 'prep_part_jobs writes one script per partition')
        txt = file_text('distr_simple_script_2')
        call assert_true(index(txt, 'simple_private_exec') > 0 .and. index(txt, 'prg=refine2D') > 0, &
            &'a partition script runs the executable with the job description')
        call assert_true(index(txt, 'fromp=26') > 0 .and. index(txt, 'top=50') > 0 .and. index(txt, 'part=2') > 0 &
            &.and. index(txt, 'nparts=4') > 0, 'the second partition script carries particles 26-50 of four parts')
        call assert_false(job_descr%isthere('part'), 'the job description is restored after the partitions')
        call assert_int(NCUNITS, ctrl%get_ncomputing_units_avail(), 'preparing partition jobs frees every computing unit')
        do ip = 1, NPARTS
            call del_file('distr_simple_script_'//int2str(ip))
        end do
        call job_descr%kill
        call q_descr%kill
        call ctrl%kill
        call qsys_obj%kill
    end subroutine test_prep_part_jobs

    !> a single-job script from a chash (explicit executable) and from a cmdline
    subroutine test_single_job_scripts()
        integer,          allocatable, target :: parts(:,:)
        character(len=*), parameter           :: SNAME2 = 'test_single_script_2', SNAME3 = 'test_single_script_3'
        type(qsys_local) :: qsys_obj
        type(qsys_ctrl)  :: ctrl
        type(chash)      :: job_descr, q_descr
        type(cmdline)    :: cline
        write(*,'(A)') 'test_single_job_scripts'
        call make_ctrl(qsys_obj, parts, ctrl)
        call job_descr%new(10)
        call job_descr%set('prg',  'refine2D')
        call job_descr%set('nthr', '2')
        call q_descr%new(10)
        call q_descr%set('qsys_name', 'local')
        call ctrl%generate_script(job_descr, q_descr, string('simple_private_exec'), string(SNAME2), &
            &outfile=string('test_single_output_2.log'), exit_code_fname=string('test_exit_code_2'))
        call assert_true(file_exists(SNAME2), 'a single-job script is written from a job description')
        call assert_true(index(file_text(SNAME2), 'prg=refine2D') > 0, 'the single-job script carries the job description')
        call assert_true(index(file_text(SNAME2), 'test_exit_code_2'//JOB_INFO_EXT) > 0,&
            &'an asynchronous job''s script records the job next to its exit status')
        call cline%set('prg',  'refine2D')
        call cline%set('nthr', 4.)
        call cline%set('ncls', 50.)
        call ctrl%generate_script(cline, q_descr, string(SNAME3), string('test_prg_output_3.log'))
        call assert_true(file_exists(SNAME3), 'a single-job script is written from a command line')
        call assert_true(index(file_text(SNAME3), 'prg=refine2D') > 0, 'the command-line script carries the program')
        call del_file(SNAME2)
        call del_file(SNAME3)
        call job_descr%kill
        call q_descr%kill
        call cline%kill
        call ctrl%kill
        call qsys_obj%kill
    end subroutine test_single_job_scripts

    !> three job descriptions packed into one sequential script
    subroutine test_multi_job_script()
        integer,          allocatable, target :: parts(:,:)
        type(chash),      allocatable         :: jobs(:)
        character(len=*), parameter           :: SNAME = 'test_multi_script_4'
        character(len=:), allocatable         :: txt
        type(qsys_local) :: qsys_obj
        type(qsys_ctrl)  :: ctrl
        type(chash)      :: q_descr
        integer          :: ij
        write(*,'(A)') 'test_multi_job_script'
        call make_ctrl(qsys_obj, parts, ctrl)
        allocate(jobs(3))
        do ij = 1, 3
            call jobs(ij)%new(10)
            call jobs(ij)%set('prg',  'refine2D')
            call jobs(ij)%set('ncls', int2str(ij*50))
        end do
        call q_descr%new(10)
        call q_descr%set('qsys_name', 'local')
        call ctrl%generate_script(jobs, q_descr, string('simple_private_exec'), string(SNAME), string('test_multi_output_4.log'))
        call assert_true(file_exists(SNAME), 'a multi-job script is written')
        txt = file_text(SNAME)
        call assert_true(index(txt, 'ncls=50') > 0 .and. index(txt, 'ncls=100') > 0 .and. index(txt, 'ncls=150') > 0, &
            &'the multi-job script runs all three jobs')
        call assert_true(index(txt, 'EXIT_CODE') == 0, 'without an exit-status file, no status is written')
        call del_file(SNAME)
        ! with an exit-status file: the job records itself, a failed job ends the script with its status
        call ctrl%generate_script(jobs, q_descr, string('simple_private_exec'), string(SNAME), string('test_multi_output_4.log'),&
            &exit_code_fname=string('test_multi_EXIT_CODE'))
        txt = file_text(SNAME)
        call assert_true(index(txt, 'test_multi_EXIT_CODE'//JOB_INFO_EXT) > 0, 'the multi-job script records the job')
        call assert_true(index(txt, 'rc=${PIPESTATUS[0]}; if [ $rc -ne 0 ]; then echo $rc > test_multi_EXIT_CODE; exit; fi') > 0,&
            &'a failed job ends the script with its status')
        call assert_true(index(txt, 'echo ${PIPESTATUS[0]} > test_multi_EXIT_CODE') > 0, 'the last job''s status is written')
        call del_file(SNAME)
        do ij = 1, 3
            call jobs(ij)%kill
        end do
        call q_descr%kill
        call ctrl%kill
        call qsys_obj%kill
    end subroutine test_multi_job_script

    !> the streaming job pool, exercised without scheduling
    subroutine test_streaming_stack()
        integer,        allocatable, target :: parts(:,:)
        class(cmdline), allocatable         :: done_stack(:), fail_stack(:)
        type(qsys_local) :: qsys_obj
        type(qsys_ctrl)  :: ctrl
        type(cmdline)    :: cline1, cline2, cline3
        integer          :: nfail
        write(*,'(A)') 'test_streaming_stack'
        call make_ctrl(qsys_obj, parts, ctrl, stream=.true.)
        call cline1%set('prg', 'refine2D'); call cline1%set('fromp',   1.); call cline1%set('top', 25.)
        call cline2%set('prg', 'refine2D'); call cline2%set('fromp', 26.); call cline2%set('top', 50.)
        call cline3%set('prg', 'refine2D'); call cline3%set('fromp', 51.); call cline3%set('top', 75.)
        call ctrl%add_to_streaming(cline1)
        call ctrl%add_to_streaming(cline2)
        call ctrl%add_to_streaming(cline3)
        call assert_int(3, ctrl%get_stacksz(), 'three jobs wait on the streaming stack')
        ! (25+50+75) - (1+26+51) + 3
        call assert_int(75, ctrl%get_stack_range(), 'the stack spans 75 particles')
        call assert_int(0, ctrl%get_done_stacksz(),   'no job is done before scheduling')
        call assert_int(0, ctrl%get_failed_stacksz(), 'no job has failed before scheduling')
        call assert_int(NCUNITS, ctrl%get_ncomputing_units_avail(), 'every computing unit is free before scheduling')
        call ctrl%get_stream_done_stack(done_stack)
        call ctrl%get_stream_fail_stack(fail_stack, nfail)
        call assert_true(.not. allocated(done_stack) .and. nfail == 0, 'the done and fail stacks come back empty')
        call ctrl%clear_stack()
        call assert_int(0, ctrl%get_stacksz(), 'clear_stack empties the waiting stack')
        call cline1%kill
        call cline2%kill
        call cline3%kill
        call ctrl%kill
        call qsys_obj%kill
    end subroutine test_streaming_stack

end module simple_qsys_ctrl_tester
