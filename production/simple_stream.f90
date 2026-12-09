!@descr: executes SIMPLE stream workflows
program simple_stream
use simple_core_module_api
use simple_parameters,                               only: parameters
use iso_fortran_env,                                 only: output_unit
use simple_cmdline,                                  only: cmdline, cmdline_err
use simple_exec_helpers,                             only: script_exec, update_job_descriptions_in_project
use simple_jiffys,                                   only: simple_print_git_version, simple_print_timer
use simple_ui,                                       only: make_ui, list_stream_prgs_in_ui
use simple_persistent_worker_server,                 only: persistent_worker
use simple_memory_monitor,                           only: mem_monitor_init, mem_monitor_finish
use simple_commanders_stream_p00_master,             only: commander_stream_p00_master
use simple_commanders_stream_p01_preprocess,         only: commander_stream_p01_preprocess
use simple_commanders_stream_p02_assign_optics,      only: commander_stream_p02_assign_optics
use simple_commanders_stream_p03_initial_analysis,   only: commander_stream_p03_initial_analysis
use simple_commanders_stream_p04_refpick_extract,    only: commander_stream_p04_refpick_extract
use simple_commanders_stream_p05_sieve_cavgs,        only: commander_stream_p05_sieve_cavgs
use simple_commanders_stream_p06_pool2D,             only: commander_stream_p06_pool2D
use simple_commanders_stream_p07_solve3D_multistate, only: commander_stream_p07_solve3D_multistate

implicit none
#include "simple_local_flags.inc"

! PROGRAMS
type(commander_stream_p00_master)             :: xmaster
type(commander_stream_p01_preprocess)         :: xpreprocess
type(commander_stream_p02_assign_optics)      :: xassign_optics
type(commander_stream_p03_initial_analysis)   :: xinitial_analysis
type(commander_stream_p04_refpick_extract)    :: xpick_extract
type(commander_stream_p05_sieve_cavgs)        :: xsieve_cavgs
type(commander_stream_p06_pool2D)             :: xpool2D
type(commander_stream_p07_solve3D_multistate) :: xsolve3D_multistate

! OTHER DECLARATIONS
character(len=STDLEN)      :: xarg, prg
character(len=XLONGSTRLEN) :: entire_line
type(cmdline)              :: cline
integer                    :: cmdstat, cmdlen, pos
integer(timer_int_kind)    :: t0
real(timer_int_kind)       :: rt_exec

! start timer
t0 = tic()
! parse command-line
call get_command_argument(1, xarg, cmdlen, cmdstat)
call get_command(entire_line)
pos = index(xarg, '=') ! position of '='
call cmdline_err( cmdstat, cmdlen, xarg, pos )
prg = xarg(pos+1:) ! this is the program name
! make UI
call make_ui
if( str_has_substr(entire_line, 'prg=list') )then
    call list_stream_prgs_in_ui
    stop
endif
! parse command line into cline object
call cline%parse
! generate script for queue submission?
call script_exec(cline, string(trim(prg)), string('simple_stream'))
call mem_monitor_init(cline, 'simple_stream:'//trim(prg))
select case(trim(prg))
    case( 'master' )
        call xmaster%execute(cline)
    case( 'preproc' )
        call xpreprocess%execute(cline)
    case( 'assign_optics' )
        call xassign_optics%execute(cline)
    case( 'gen_pickrefs' )
        call xinitial_analysis%execute(cline)
    case( 'pick_extract' )
        call xpick_extract%execute(cline)
    case( 'sieve_cavgs' )
        call xsieve_cavgs%execute(cline)
    case( 'pool2D' )
        call xpool2D%execute(cline)
    case( 'solve3D_stream' )
        call xsolve3D_multistate%execute(cline)
    case DEFAULT
        THROW_HARD('prg='//trim(prg)//' is unsupported')
end select
call update_job_descriptions_in_project(string(trim(prg)), cline)
! kill any persistent worker server if it was launched by this execution
if( associated(persistent_worker%server) )then
    call persistent_worker%server%kill
endif
call mem_monitor_finish
! close log file
if( logfhandle .ne. OUTPUT_UNIT )then
    if( is_open(logfhandle) ) call fclose(logfhandle)
endif
call simple_print_git_version(SIMPLE_GIT_VERSION)
! end timer and print
rt_exec = toc(t0)
call simple_print_timer(rt_exec)
end program simple_stream
