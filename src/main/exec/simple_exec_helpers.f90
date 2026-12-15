!@descr: helpers for restarted execution, asynchronous execution, script-based execution etc.
module simple_exec_helpers
use simple_core_module_api
use simple_qsys_env,   only: qsys_env
use simple_parameters, only: parameters
use simple_cmdline,    only: cmdline
use simple_sp_project, only: sp_project
implicit none

public :: restarted_exec, async_exec, gen_exec_cmd, script_exec, exec_screen
public :: update_job_descriptions_in_project, copy_project_file_to_root_dir, set_master_num_threads
public :: set_shmem_flag
private
#include "simple_local_flags.inc"

contains

    subroutine restarted_exec( cline, prg, executable )
        class(cmdline), intent(inout) :: cline
        class(string),  intent(in)    :: prg, executable
        type(string) :: cmd, output_fname
        type(chash)  :: job_descr
        integer      :: nrestarts, i, istart, exitstat
        if( .not. cline%defined('nrestarts') )then
            THROW_HARD('nrestarts needs to be defined on command line for restarted_exec')
        else
            nrestarts = cline%get_iarg('nrestarts')
            call cline%delete('nrestarts')
            istart = 1
            if( cline%defined('istart') )then
                istart = cline%get_iarg('istart')
            endif
        endif
        if( .not. cline%defined('projfile') )then
            THROW_HARD('projfile needs to be defined on command line for restarted_exec')
        endif
        call cline%set('prg', prg)
        call cline%gen_job_descr(job_descr)
        do i = istart, nrestarts
            ! compose the command line
            output_fname = uppercase(prg%to_char())//'_OUTPUT_RESTART'//int2str(i)
            cmd = executable//' '//job_descr%chash2str()//' > '//output_fname%to_char()//' '//STDERR2STDOUT
            write(logfhandle,'(A,I0,A,A)') '>>> RESTARTED_EXEC START restart=', i, &
                ' output=', output_fname%to_char()
            call flush(logfhandle)
            ! execute
            call exec_cmdline(cmd, exitstat=exitstat)
            write(logfhandle,'(A,I0,A,I0,A,A)') '>>> RESTARTED_EXEC STOP restart=', i, &
                ' exitstat=', exitstat, ' output=', output_fname%to_char()
            if( exitstat /= 0 )then
                write(logfhandle,'(A,I0,A,A)') '>>> RESTARTED_EXEC WARNING non-zero exitstat=', &
                    exitstat, ' output=', output_fname%to_char()
            endif
            call flush(logfhandle)
        end do
        call job_descr%kill
        call output_fname%kill
    end subroutine restarted_exec

    subroutine exec_screen( cline, prg, executable )
        class(cmdline), intent(inout) :: cline
        class(string),  intent(in)    :: prg, executable
        type(string),          allocatable :: lines(:)
        type(chash),           allocatable :: parms(:)
        character(len=STDLEN), allocatable :: vals(:), pairs(:)
        type(cmdline)             :: cline_screen
        type(string)              :: cmd, str, fname, key, val
        type(chash)               :: job_descr
        character(len=LONGSTRLEN) :: line
        integer                   :: nrepeats, i, j, irepeat, nvals, npairs, njobs, n
        if( .not. cline%defined('projfile') )then
            THROW_HARD('projfile needs to be defined on command line for exec_screens')
        endif
        ! Optional restarts
        nrepeats = 1
        if( cline%defined('nrestarts') ) nrepeats = cline%get_iarg('nrestarts')
        if( nrepeats < 1 )then
            THROW_HARD('Invalid # of RESTARTS; exec_screen')
        endif
        ! Read parameters
        fname = cline%get_carg('screen')
        if( .not. file_exists(fname) )then
            THROW_HARD('Screen file '//fname%to_char()//' does not exist; exec_screen')
        endif
        call read_filetable(fname, lines)
        njobs = size(lines)
        write(logfhandle,'(A,I6)') '>>> NUMBER OF JOBS TO EXECUTE: ', njobs*nrepeats
        ! Parse lines and arguments
        allocate(parms(njobs),vals(2))
        do i = 1,njobs
            line = lines(i)%to_char()
            ! # of ocurrences of '='
            n = count([(line(j:j), j=1,len_trim(line))] == '=')
            if( n == 0 )then
                THROW_HARD('Invalid line formatting in screen file: '//trim(line)//' ; exec_screen')
            endif
            allocate(pairs(n))
            call parsestr(line, ' ', pairs, npairs)
            parms(i) = chash(npairs)
            do j = 1, npairs
                call parsestr(pairs(j), '=', vals, nvals)
                if( nvals /= 2 )then
                    THROW_HARD('Invalid key-value pair in screen file: '//trim(pairs(j))//' ; exec_screen')
                endif
                call parms(i)%push(vals(1), vals(2))
            enddo
            deallocate(pairs)
        enddo
        call lines%kill
        deallocate(vals,lines)
        ! update global command line
        call cline%delete('screen')
        call cline%delete('nrestarts')
        ! Execution loop
        do i = 1,njobs
            cline_screen = cline
            call cline_screen%set('prg', prg)
            ! parameters for this screen
            str = string('')
            do j = 1,parms(i)%size_of()
                key = parms(i)%get_key(j)
                val = parms(i)%get(j)
                call cline_screen%set(key, val)
                str = str//'_'//key//'_'//val
            end do
            ! compose the command line
            write(logfhandle,'(A)')'>>>'
            call cline_screen%gen_job_descr(job_descr)
            if( nrepeats == 1 )then
                ! single execution
                cmd = executable//' '//job_descr%chash2str()
                cmd = cmd//' > '//uppercase(prg%to_char())//'_OUTPUT_SCREEN_'//trim(str%to_char())
                write(logfhandle,'(A,A,A)')'>>> ',str%to_char()
                ! execute
                call exec_cmdline(cmd)
            else
                ! repeated executions
                do irepeat = 1,nrepeats
                    cmd = executable//' '//job_descr%chash2str()
                    cmd = cmd//' > '//uppercase(prg%to_char())//'_OUTPUT_REPEAT_'//int2str(irepeat)&
                            &//'_SCREEN_'//trim(str%to_char())
                    write(logfhandle,'(A,A,A)')'>>> ',str%to_char(),' - REPEAT: '//int2str(irepeat)
                    ! execute
                    call exec_cmdline(cmd)
                enddo
            endif
            call job_descr%kill
            call parms(i)%kill
        enddo
        deallocate(parms)
        call cline_screen%kill
    end subroutine exec_screen

    subroutine async_exec( cline, executable, output )
        class(cmdline), intent(inout) :: cline
        class(string),  intent(in)    :: executable, output
        type(string) :: cmd
        type(chash)  :: job_descr
        if( .not. cline%defined('projfile') )then
            THROW_HARD('projfile needs to be defined on command line')
        endif
        call cline%gen_job_descr(job_descr)
        ! compose the command line
        cmd = string('nohup ')//executable//' '//job_descr%chash2str()//' > '//output//' &'
        ! execute asynchronously
        call exec_cmdline(cmd, waitflag=.false., suppress_errors=.true.)
        call job_descr%kill
    end subroutine async_exec

    function gen_exec_cmd( cline, executable, output ) result( cmd )
        class(cmdline),          intent(inout) :: cline
        class(string),           intent(in)    :: executable
        class(string), optional, intent(in)    :: output
        type(string) :: cmd
        type(chash)  :: job_descr
        call cline%gen_job_descr(job_descr)
        if( present(output) )then
            cmd = executable//' '//job_descr%chash2str()//' > '//output
        else
            cmd = executable//' '//job_descr%chash2str()
        endif
        call job_descr%kill
    end function gen_exec_cmd

    subroutine script_exec( cline, prg, executable )
        class(cmdline), intent(inout) :: cline
        class(string),  intent(in)    :: prg, executable
        type(string)     :: projfile
        type(qsys_env)   :: qenv
        type(parameters) :: params
        ! generate script for queue submission?
        if( cline%defined('script') )then
            if( cline%get_carg('script').eq.'yes' )then
                if( .not. cline%defined('projfile') ) THROW_HARD('script-based execution route requires a project file')
                projfile = cline%get_carg('projfile')
                call cline%set('prg', prg)
                call cline%set('mkdir', 'no')
                call params%new(cline)
                call cline%delete('mkdir')
                call cline%delete('projfile')
                call cline%delete('script')
                call cline%set('projfile', projfile)
                ! a queue the command line names decides over the project's; generation starts no resident lane
                if( cline%defined('qsys_name') )then
                    call qenv%new(params, 1, exec_bin=executable, qsys_request=string(trim(params%qsys_name)))
                else
                    call qenv%new(params, 1, exec_bin=executable)
                endif
                if( cline%defined('tag') )then
                    call qenv%gen_script(cline, prg//'_script'//'_'//trim(params%tag), string(uppercase(prg%to_char())//'_OUTPUT'//'_'//trim(params%tag)))
                else
                    call qenv%gen_script(cline, prg//'_script', string(uppercase(prg%to_char())//'_OUTPUT'))
                endif
                call exit
            endif
        endif
    end subroutine script_exec

    !> appends the job description of a public program (simple_exec, single_exec, simple_stream) to its project
    subroutine update_job_descriptions_in_project( name, cline )
        class(string),  intent(in)    :: name
        class(cmdline), intent(inout) :: cline
        type(string)     :: projfile
        type(chash)      :: job_descr
        type(sp_project) :: spproj
        if( name%has_substr('print')        ) return
        if( name%has_substr('info')         ) return
        if( name%has_substr('report')       ) return
        if( .not. cline%defined('projfile') ) return
        call cline%gen_job_descr(job_descr, name)
        projfile = cline%get_carg('projfile')  
        if( file_exists(projfile) )then
            call spproj%read_non_data_segments(projfile)
            call spproj%append_job_descr2jobproc(job_descr)
            call spproj%write_non_data_segments(projfile)
        endif
    end subroutine update_job_descriptions_in_project

    subroutine copy_project_file_to_root_dir( params, cline )
        class(parameters), intent(inout) :: params
        class(cmdline),    intent(in)    :: cline
        type(string) :: exec
        logical      :: tests(3)
        if( .not. associated(params%ptr2prg) ) return
        exec = params%ptr2prg%get_executable()
        if( exec == 'simple_private_exec' ) return
        tests(1) = trim(params%mkdir) .eq. 'yes'
        tests(2) = params%ptr2prg%requires_sp_project()
        tests(3) = file_exists(params%projfile)
        if( all(tests) ) call simple_copy_file(params%projfile, string('../')//params%projfile)
    end subroutine copy_project_file_to_root_dir

    ! deals with # multiprocessing threads of the master process in distributed execution
    subroutine set_master_num_threads( nthr, str )
        integer,       intent(inout) :: nthr
        class(string), intent(in)    :: str
        character(len=STDLEN) :: nthr_str
        integer               :: envlen, iostat,nthr_here
        call get_environment_variable('SLURM_CPUS_PER_TASK', nthr_str, envlen)
        if( envlen > 0 )then
            nthr_here = str2int(trim(nthr_str), iostat)
        else
            nthr_here = omp_get_max_threads()
            nthr_here = min(NTHR_SHMEM_MAX, nthr_here)
        end if
        call omp_set_num_threads(nthr_here)
        write(logfhandle,'(A,A,A,I6)')'>>> # SHARED-MEMORY THREADS USED BY ', str%to_char(),' MASTER PROCESS: ', nthr_here
        nthr = nthr_here
    end subroutine set_master_num_threads

    ! deals with logical flag for shared memory execution
    logical function set_shmem_flag( cline )
        class(cmdline), intent(inout) :: cline
        if( cline%defined('nparts') )then
            set_shmem_flag = cline%get_iarg('nparts') == 1
        else
            set_shmem_flag = .true.
        endif
        if( set_shmem_flag ) call cline%delete('nparts')
    end function

end module simple_exec_helpers
