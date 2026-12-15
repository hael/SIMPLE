!@descr: batch-processing manager - script generation, job scheduling, and persistent worker dispatch
module simple_qsys_ctrl
use simple_core_module_api
use simple_qsys_base,                      only: qsys_base
use simple_qsys_local,                     only: qsys_local
use simple_qsys_slurm,                     only: qsys_slurm
use simple_qsys_lsf,                       only: qsys_lsf
use simple_qsys_persistent_worker,         only: qsys_persistent_worker
use simple_qsys_coarray,                   only: qsys_coarray
use simple_cmdline,                        only: cmdline
use simple_parameters,                     only: parameters
use simple_syslib,                         only: simple_rmfile
use simple_qsys_lanes,                     only: qsys_lanes
use simple_string_utils,                   only: posix_quote
use simple_rnd,                            only: has_global_seed, rnd_run_seed
use simple_qsys_job_record,                only: check_job_lost, cancel_queued_job, JOB_LOST_EXIT_CODE
use simple_persistent_worker_message_task, only: qsys_persistent_worker_message_task 
use simple_persistent_worker_server,       only: persistent_worker
use simple_qsys_resident,                  only: qsys_resident, RESIDENT_EVENT_NONE, RESIDENT_EVENT_DONE, RESIDENT_EVENT_FAILED
use simple_qsys_resident_frame,            only: qsys_resident_frame
use simple_defs_qsys,                      only: RESIDENT_POLL_MS, RESIDENT_JOB_OK, RESIDENT_PART_LOG_FBODY, RESIDENT_BENCH_FAMILY
use simple_bench_io,                       only: open_bench_report, load_average
use simple_syslib,                         only: monotonic_ns
use simple_mem_estimator
use simple_string_utils, only: log_item
use unix,                only: c_int, c_usleep
implicit none

public :: qsys_ctrl
private
#include "simple_local_flags.inc"

abstract interface
    subroutine worker_warmup_callback(worker_ids, n_worker_ids)
        integer, intent(in) :: worker_ids(:)
        integer, intent(in) :: n_worker_ids
    end subroutine worker_warmup_callback
end interface

!> Poll interval (seconds) of the blocking scheduler loops on batch queues and the persistent
!! worker backend, whose done files may sit on a shared file system.
integer, parameter :: SHORTTIME     = 1
!> Poll interval (microseconds) of the blocking scheduler loops on the local queue: a part's done
!! file appears on the local file system, so the master notices it within 0.1 s instead of 1-2 s.
integer, parameter :: LOCAL_POLL_US = 100000

!> one part of a resident pass: where it ran and its times, all on the monotonic clock
type :: resident_part
    integer        :: lane      = 0
    integer        :: pid       = 0
    integer(int64) :: t_sent    = 0_int64 !< the master sent its JOB
    integer(int64) :: t_entry   = 0_int64 !< the lane entered its handler
    integer(int64) :: t_return  = 0_int64 !< the handler returned
    integer(int64) :: t_release = 0_int64 !< the lane gave back the part's freed memory
    integer(int64) :: t_done    = 0_int64 !< the master accepted its DONE
    integer(int64) :: rss_start = 0_int64 !< the lane's resident memory at entry and at return, bytes
    integer(int64) :: rss_end   = 0_int64
    type(string)   :: command
end type resident_part

!> Central controller that owns script generation, job-status tracking, and submission
!! for one range of partitions.  Supports local, SLURM, LSF, PBS, SGE, and the
!! persistent TCP worker backend through a polymorphic qsys_base pointer.
type qsys_ctrl
    private
    ! --- job scripts and sentinel files ---
    type(string)                                       :: exec_binary                      !< executable launched by every generated script
    type(qsys_lanes),                  pointer         :: lanes => null()                  !< lanes a part is submitted to; none: the units alone
    type(string)                                       :: phase_label                      !< prg of the current distributed phase, for the one-line completion summary
    type(string),                      allocatable     :: script_names(:)                  !< per-partition script file paths
    type(string),                      allocatable     :: coarray_job_args(:)              !< direct per-partition command arguments for coarray dispatch
    type(string),                      allocatable     :: jobs_done_fnames(:)              !< per-partition completion sentinel file paths
    type(string),                      allocatable     :: jobs_exit_code_fnames(:)         !< per-partition exit-code file paths
    integer,                           allocatable     :: jobs_last_check(:)               !< per-partition latest liveness check
    integer,                           allocatable     :: jobs_nmisses(:)                  !< per-partition liveness checks in a row that found the job gone
    ! --- scheduler state ---
    class(qsys_base),                  pointer         :: myqsys                 => null() !< polymorphic scheduler backend (not owned)
    integer,                           pointer         :: parts(:,:)             => null() !< fromp/top particle ranges for all partitions (not owned)
    integer                                            :: fromto_part(2)         = 0 !< [first, last] partition index managed by this instance
    integer                                            :: nparts_tot             = 0 !< total number of partitions across all instances
    integer                                            :: ncomputing_units       = 0 !< total computing slots available to this instance
    integer                                            :: ncomputing_units_avail = 0 !< slots currently free for new submissions
    integer                                            :: nthr_worker            = 1 !< thread slots required per job (persistent worker backend only)
    integer                                            :: numlen                 = 0 !< zero-padding width for partition index in file names
    ! --- job tracking ---
    logical,                           allocatable     :: jobs_done(:)               !< .true. once a partition job has finished
    logical,                           allocatable     :: jobs_submitted(:)          !< .true. once a partition job has been submitted
    logical,                           allocatable     :: jobs_failed(:)             !< .true. once a partition job exited non-zero or vanished (batch)
    ! --- streaming state ---
    class(cmdline),                    allocatable     :: stream_cline_stack(:)      !< pending command lines waiting for a free slot
    class(cmdline),                    allocatable     :: stream_cline_submitted(:)  !< command lines currently running in each slot
    class(cmdline),                    allocatable     :: stream_cline_done_stack(:) !< command lines that completed successfully
    class(cmdline),                    allocatable     :: stream_cline_fail_stack(:) !< command lines that exited with an error
    integer                                            :: n_stream_updates = 0       !< number of times update_queue has been called
    integer                                            :: cline_stacksz    = 0       !< current number of entries in stream_cline_stack
    logical                                            :: stream           = .false. !< .true. when running in streaming (continuous) mode
    logical                                            :: existence        = .false. !< .true. after new(); .false. after kill()
    logical                                            :: worker_priority  = .false. !< .true. for high priority workers (persistent worker backend only)
    ! --- the last pass on resident lanes ---
    integer(int64)                                     :: res_pass_id      = 0_int64 !< the pass's identity
    type(resident_part),               allocatable     :: res_parts(:)               !< per part of the pass
    procedure(worker_warmup_callback), pointer, nopass :: warmup_callback => null()  !< optional callback used to relaunch workers on warm-up requests
  contains
    ! CONSTRUCTORS
    procedure          :: new
    procedure          :: set_lanes
    ! GETTERS
    procedure          :: get_jobs_status
    procedure          :: print_jobs_status
    procedure          :: exists
    ! SETTERS
    procedure          :: free_all_cunits
    procedure          :: set_jobs_status
    procedure          :: clear_stack
    ! JOB PREPARATION AND SCRIPT GENERATORS
    procedure          :: prep_part_jobs
    procedure          :: generate_array_script
    procedure, private :: augment_partition_job_descr, clear_partition_job_descr
    procedure, private :: generate_script_part, generate_script_job, generate_script_cline, generate_script_jobs
    generic            :: generate_script => generate_script_job, generate_script_cline, generate_script_jobs
    ! SUBMISSION TO QSYS
    procedure          :: submit_scripts
    procedure          :: submit_script
    procedure          :: dispatch_task_to_persistent_worker
    procedure, private :: service_persistent_worker_warmup
    procedure, private :: declare_coarray_jobs_finished
    ! QUERIES
    procedure, private :: update_queue
    procedure          :: failed_parts
    procedure, private :: stop_on_failed_parts
    ! THE MASTER SCHEDULERS
    procedure          :: schedule_jobs
    procedure          :: schedule_array_jobs
    ! RESIDENT LANES
    procedure          :: assignment_line
    procedure          :: schedule_resident
    procedure          :: get_resident_pass_id
    procedure          :: get_resident_assignment
    ! STREAMING
    procedure          :: schedule_streaming
    procedure          :: add_to_streaming
    procedure          :: cancel_streaming
    procedure, private :: add_to_stream_stack
    procedure          :: get_stream_done_stack
    procedure          :: get_stream_fail_stack
    procedure          :: get_stacksz, get_stack_range
    procedure          :: get_done_stacksz
    procedure          :: get_failed_stacksz
    procedure          :: get_ncomputing_units_avail
    ! DESTRUCTOR
    procedure          :: kill
end type qsys_ctrl

interface qsys_ctrl
    module procedure constructor
end interface qsys_ctrl

contains

    ! CONSTRUCTORS

    !> Functional constructor: allocates and initialises in one call.
    function constructor( exec_binary, qsys_obj, parts, fromto_part, ncomputing_units, stream ) result( self )
        class(string),            intent(in) :: exec_binary      !< executable launched by generated scripts
        class(qsys_base), target, intent(in) :: qsys_obj         !< scheduler backend (not owned)
        integer,          target, intent(in) :: parts(:,:)       !< fromp/top particle ranges (not owned)
        integer,                  intent(in) :: fromto_part(2)   !< [first, last] partition index for this instance
        integer,                  intent(in) :: ncomputing_units !< total computing slots (<= partitions controlled)
        logical,                  intent(in) :: stream           !< .true. for streaming / continuous mode
        type(qsys_ctrl) :: self
        call self%new(exec_binary, qsys_obj, parts, fromto_part, ncomputing_units, stream)
    end function constructor

    !> Initialise (or reinitialise) the controller: wire scheduler pointers, allocate
    !! tracking arrays, and pre-compute script and sentinel file names.
    subroutine new( self, exec_binary, qsys_obj, parts, fromto_part, ncomputing_units, stream, numlen, nthr_worker, worker_priority, warmup_callback )
        class(qsys_ctrl),           intent(inout) :: self             !< this instance
        class(string),              intent(in)    :: exec_binary      !< executable launched by generated scripts
        class(qsys_base), target,   intent(in)    :: qsys_obj         !< scheduler backend (not owned)
        integer,          target,   intent(in)    :: parts(:,:)       !< fromp/top particle ranges (not owned)
        integer,                    intent(in)    :: fromto_part(2)   !< [first, last] partition index for this instance
        integer,                    intent(in)    :: ncomputing_units !< total computing slots (<= partitions controlled)
        logical,                    intent(in)    :: stream           !< .true. for streaming / continuous mode
        integer,          optional, intent(in)    :: numlen           !< explicit zero-padding width; derived from nparts_tot when absent
        integer,          optional, intent(in)    :: nthr_worker      !< thread slots per job for persistent worker backend (default 1)
        logical,          optional, intent(in)    :: worker_priority  !< .true. for high priority workers (default .false.)
        procedure(worker_warmup_callback), optional :: warmup_callback !< callback invoked when server requests worker warm-up
        integer :: ipart
        call self%kill
        ! Wire scheduler state.
        self%stream                 =  stream
        self%exec_binary            =  exec_binary
        self%myqsys                 => qsys_obj
        self%parts                  => parts
        self%fromto_part            =  fromto_part
        self%nparts_tot             =  size(parts, 1)
        self%ncomputing_units       =  ncomputing_units
        self%ncomputing_units_avail =  ncomputing_units
        if( present(nthr_worker)     ) self%nthr_worker     = nthr_worker
        if( present(worker_priority) ) self%worker_priority = worker_priority
        if( present(warmup_callback) ) self%warmup_callback => warmup_callback
        ! Streaming mode uses fixed 5-digit padding; batch mode derives it from nparts_tot.
        if( self%stream ) then
            self%numlen = 5
        else
            if( present(numlen) ) then
                self%numlen = numlen
            else
                self%numlen = len(int2str(self%nparts_tot))
            end if
        end if
        ! Allocate per-partition tracking arrays.
        allocate( self%jobs_done(fromto_part(1):fromto_part(2)),          &
                  self%jobs_submitted(fromto_part(1):fromto_part(2)),      &
                  self%script_names(fromto_part(1):fromto_part(2)),        &
                  self%coarray_job_args(fromto_part(1):fromto_part(2)),    &
                  self%jobs_done_fnames(fromto_part(1):fromto_part(2)),    &
                  self%jobs_exit_code_fnames(fromto_part(1):fromto_part(2)) )
        allocate(self%jobs_last_check(fromto_part(1):fromto_part(2)), self%jobs_nmisses(fromto_part(1):fromto_part(2)),&
            &source=0)
        allocate(self%jobs_failed(fromto_part(1):fromto_part(2)), source=.false.)
        if( self%stream ) then
            ! In streaming mode jobs start as 'done' (free slot) and are filled on demand.
            self%jobs_done = .true.
            allocate(self%stream_cline_submitted(fromto_part(1):fromto_part(2)))
        else
            self%jobs_done = .false.
        end if
        self%jobs_submitted = .false.
        ! Pre-compute script file names.
        do ipart = fromto_part(1), fromto_part(2)
            self%script_names(ipart) = 'distr_simple_script_'//int2str_pad(ipart, self%numlen)
        end do
        ! Pre-compute completion sentinel and exit-code file names.
        do ipart = self%fromto_part(1), self%fromto_part(2)
            self%jobs_done_fnames(ipart)      = JOB_FINISHED_FBODY//int2str_pad(ipart, self%numlen)
            self%jobs_exit_code_fnames(ipart) = 'EXIT_CODE_JOB_'//int2str_pad(ipart, self%numlen)
        end do
        self%existence = .true.
    end subroutine new

    ! GETTERS

    !> Return copies of the jobs_done and jobs_submitted status arrays.
    subroutine get_jobs_status( self, jobs_done, jobs_submitted )
        class(qsys_ctrl),     intent(in)    :: self
        logical, allocatable, intent(inout) :: jobs_done(:)      !< copy of completion flags on return
        logical, allocatable, intent(inout) :: jobs_submitted(:) !< copy of submission flags on return
        if( allocated(jobs_done) )      deallocate(jobs_done)
        if( allocated(jobs_submitted) ) deallocate(jobs_submitted)
        allocate(jobs_done(size(self%jobs_done)),           source=self%jobs_done)
        allocate(jobs_submitted(size(self%jobs_submitted)), source=self%jobs_submitted)
    end subroutine get_jobs_status

    !> Write per-partition submission and completion flags to the log handle.
    subroutine print_jobs_status( self )
        class(qsys_ctrl), intent(in) :: self
        integer :: i
        do i = 1, size(self%jobs_submitted)
            write(logfhandle,*) i, 'submitted: ', self%jobs_submitted(i), 'done: ', self%jobs_done(i)
        end do
    end subroutine print_jobs_status

    !> Return .true. when the controller has been initialized.
    logical function exists( self )
        class(qsys_ctrl), intent(in) :: self
        exists = self%existence
    end function exists

    ! SETTERS

    !> Mark all computing slots as available (resets ncomputing_units_avail).
    subroutine free_all_cunits( self )
        class(qsys_ctrl), intent(inout) :: self
        self%ncomputing_units_avail = self%ncomputing_units
    end subroutine free_all_cunits

    !> Overwrite the first size(jobs_done) entries of the internal tracking arrays.
    !! Aborts if either input is larger than the allocated range.
    subroutine set_jobs_status( self, jobs_done, jobs_submitted )
        class(qsys_ctrl), intent(inout) :: self
        logical,          intent(in)    :: jobs_done(:)      !< new completion flags
        logical,          intent(in)    :: jobs_submitted(:) !< new submission flags
        if( size(jobs_done)      > size(self%jobs_done)      ) THROW_HARD('jobs_done array larger than allocated range; set_jobs_status')
        if( size(jobs_submitted) > size(self%jobs_submitted) ) THROW_HARD('jobs_submitted array larger than allocated range; set_jobs_status')
        self%jobs_done(:size(jobs_done))           = jobs_done
        self%jobs_submitted(:size(jobs_submitted)) = jobs_submitted
    end subroutine set_jobs_status

    !> Deallocate the pending streaming command-line stack and reset its size counter.
    subroutine clear_stack( self )
        class(qsys_ctrl), intent(inout) :: self
        if( allocated(self%stream_cline_stack) ) then
            call self%stream_cline_stack(:)%kill
            deallocate(self%stream_cline_stack)
        end if
        self%cline_stacksz = 0
    end subroutine clear_stack

    ! SCRIPT GENERATORS

    subroutine augment_partition_job_descr( self, job_descr, ipart, outfile_body, part_params )
        class(qsys_ctrl),       intent(in)    :: self
        class(chash),           intent(inout) :: job_descr
        integer,                intent(in)    :: ipart
        type(string),           intent(in)    :: outfile_body
        class(chash), optional, intent(in)    :: part_params(:)
        type(string) :: key, val
        integer      :: iadd
        call job_descr%set('fromp',  int2str(self%parts(ipart,1)))
        call job_descr%set('top',    int2str(self%parts(ipart,2)))
        call job_descr%set('part',   int2str(ipart))
        call job_descr%set('nparts', int2str(self%nparts_tot))
        if( outfile_body%is_allocated() )then
            call job_descr%set('outfile', outfile_body%to_char()//int2str_pad(ipart,self%numlen)//METADATA_EXT)
        endif
        if( present(part_params) )then
            do iadd=1,part_params(ipart)%size_of()
                key = part_params(ipart)%get_key(iadd)
                val = part_params(ipart)%get(iadd)
                call job_descr%set(key%to_char(), val)
            end do
        endif
    end subroutine augment_partition_job_descr

    subroutine clear_partition_job_descr( self, job_descr, outfile_body, part_params )
        class(qsys_ctrl),       intent(in)    :: self
        class(chash),           intent(inout) :: job_descr
        type(string),           intent(inout) :: outfile_body
        class(chash), optional, intent(in)    :: part_params(:)
        type(string) :: key
        integer      :: ipart, iadd
        call job_descr%delete('fromp')
        call job_descr%delete('top')
        call job_descr%delete('part')
        call job_descr%delete('nparts')
        if( outfile_body%is_allocated() )then
            call job_descr%delete('outfile')
            call outfile_body%kill
        endif
        if( present(part_params) )then
            do ipart = self%fromto_part(1), self%fromto_part(2)
                do iadd=1,part_params(ipart)%size_of()
                    key = part_params(ipart)%get_key(iadd)
                    call job_descr%delete(key%to_char())
                end do
            end do
        endif
    end subroutine clear_partition_job_descr

    !> Prepare one backend-specific job per partition in the fromto_part range.
    !! Script backends write one script per partition; coarray stages one direct
    !! command string per partition.  Resets
    !! ncomputing_units_avail when not in streaming mode.
    subroutine prep_part_jobs( self, job_descr, ext, q_descr, outfile_body, part_params, extra_params )
        class(qsys_ctrl),           intent(inout) :: self
        class(chash),               intent(inout) :: job_descr      !< base job description (modified in-place, restored on return)
        class(string),              intent(in)    :: ext            !< output file extension written into outfile keys
        class(chash),               intent(inout) :: q_descr        !< queue-system metadata
        class(string),    optional, intent(in)    :: outfile_body   !< base name for per-partition output files
        class(chash),     optional, intent(in)    :: part_params(:) !< per-partition extra key/value pairs
        type(parameters), optional, intent(in)    :: extra_params   !< extra parameters passed to memory estimator
        type(string) :: outfile_body_local
        integer      :: ipart
        if( job_descr%isthere('prg') ) self%phase_label = job_descr%get('prg')
        select type( pmyqsys => self%myqsys )
            class is(qsys_coarray)
                call stage_coarray_jobs(self, job_descr, q_descr, outfile_body, part_params, extra_params)
                return
        end select
        if( present(outfile_body) ) outfile_body_local = outfile_body
        do ipart=self%fromto_part(1),self%fromto_part(2)
            call self%augment_partition_job_descr(job_descr, ipart, outfile_body_local, part_params)
            if(L_USE_AUTO_MEM) call estimate_mem_usage(job_descr, q_descr, extra_params)
            call self%generate_script_part(job_descr, ipart, q_descr)
        end do
        call self%clear_partition_job_descr(job_descr, outfile_body_local, part_params)
        ! preparing partition jobs also resets the number of available computing units
        if( .not. self%stream ) self%ncomputing_units_avail = self%ncomputing_units
    end subroutine prep_part_jobs

    !> Stage one direct command-line argument string per partition for the coarray
    !! backend.  This mirrors prep_part_jobs() argument augmentation, but keeps
    !! the work in memory instead of writing distr_simple_script_* files.
    subroutine stage_coarray_jobs( self, job_descr, q_descr, outfile_body, part_params, extra_params )
        class(qsys_ctrl),           intent(inout) :: self
        class(chash),               intent(inout) :: job_descr
        class(chash),               intent(inout) :: q_descr
        class(string),    optional, intent(in)    :: outfile_body
        class(chash),     optional, intent(in)    :: part_params(:)
        type(parameters), optional, intent(in)    :: extra_params
        type(string) :: outfile_body_local, job_str
        integer      :: ipart
        if( present(outfile_body) ) outfile_body_local = outfile_body
        do ipart = self%fromto_part(1), self%fromto_part(2)
            call self%augment_partition_job_descr(job_descr, ipart, outfile_body_local, part_params)
            if( L_USE_AUTO_MEM ) call estimate_mem_usage(job_descr, q_descr, extra_params)
            job_str = job_descr%chash2str()
            self%coarray_job_args(ipart) = job_str
            self%jobs_done(ipart)        = .false.
            self%jobs_submitted(ipart)   = .false.
        end do
        call self%clear_partition_job_descr(job_descr, outfile_body_local, part_params)
        if( .not. self%stream ) self%ncomputing_units_avail = self%ncomputing_units
    end subroutine stage_coarray_jobs

    !> Generate a single SLURM/LSF array-job script covering all partitions.
    !! Each partition command is stored as one element of a bash array; the scheduler
    !! selects the element indexed by SLURM_ARRAY_TASK_ID at runtime.
    !! Only supported by SLURM and LSF — aborts for other backends.
    subroutine generate_array_script( self, job_descr, ext, q_descr, outfile_body, part_params )
        class(qsys_ctrl),        intent(inout) :: self
        class(chash),            intent(inout) :: job_descr      !< base job description (modified in-place, restored on return)
        class(string),           intent(in)    :: ext            !< output file extension
        class(chash),            intent(in)    :: q_descr        !< queue-system metadata
        class(string), optional, intent(in)    :: outfile_body   !< base name for per-partition output files
        class(chash),  optional, intent(in)    :: part_params(:) !< per-partition extra key/value pairs
        type(string)       :: outfile_body_local, job_str
        integer            :: ipart, ios, funit
        character(len=512) :: io_msg
        select type( pmyqsys => self%myqsys )
            class is(qsys_slurm)
                ! all good
            class is(qsys_lsf)
                ! all good
            class DEFAULT
                THROW_HARD('array submission only supported by SLURM, and LSF')
        end select
        if( present(outfile_body) ) outfile_body_local = outfile_body
        call fopen(funit, file=string(ARRAY_SCRIPT), iostat=ios, STATUS='REPLACE', action='WRITE', iomsg=io_msg)
        call fileiochk('simple_qsys_ctrl :: generate_array_script; Error when opening file for writing: '//ARRAY_SCRIPT//' ; '//trim(io_msg), ios)
        ! need to specify shell
        write(funit,'(a)') '#!/bin/bash'
        ! Write array-job scheduler directives; pass nactive when throttling below nparts_tot.
        if( self%nparts_tot /= self%ncomputing_units ) then
            call self%myqsys%write_array_instr(q_descr, self%fromto_part, fhandle=funit, nactive=self%ncomputing_units)
        else
            call self%myqsys%write_array_instr(q_descr, self%fromto_part, fhandle=funit)
        end if
        call write_seed_export(funit)
        write(funit,'(a)') 'cd '//trim(CWD_GLOB)
        write(funit,'(a)') ''
        ! start partsarray definition
        write(funit,'(a)') 'partsarray=('
        do ipart=self%fromto_part(1),self%fromto_part(2)
            call self%augment_partition_job_descr(job_descr, ipart, outfile_body_local, part_params)
            ! compose the command line as array element inside partsarray. achar(39) is apostrophe
            job_str = job_descr%chash2str()
            write(funit,'(a)',advance='no') achar(39)//self%exec_binary%to_char()//' '//job_str%to_char()
            ! direct output
            write(funit,'(a)') ' '//STDERR2STDOUT//' | tee -a '//SIMPLE_SUBPROC_OUT//achar(39)
            write(funit,'(a)') ''
        end do
        ! close partsarray definition
        write(funit,'(a)') ')'
        write(funit,'(a)') ''
        ! the element records itself and its exit status as a partition script does; its part is
        ! the array index plus one
        write(funit,'(a)') 'EXIT_CODE_FNAME=EXIT_CODE_JOB_$(printf "%0'//int2str(self%numlen)//'d" $((SLURM_ARRAY_TASK_ID + 1)))'
        call write_job_record(funit, string('${EXIT_CODE_FNAME}'))
        ! execute command in partsarray with index SLURM_ARRAY_TASK_ID
        write(funit,'(a)') '${partsarray[$SLURM_ARRAY_TASK_ID]}'
        write(funit,'(a)') 'echo $? > ${EXIT_CODE_FNAME}'
        write(funit,'(a)') ''
        ! exit shell when done
        write(funit,'(a)') 'exit'
        call fclose(funit)
        call self%clear_partition_job_descr(job_descr, outfile_body_local, part_params)
        ! when we have generated the script we also unflag jobs_submitted and jobs_done
        self%jobs_done(:)      = .false.
        self%jobs_submitted(:) = .false.
        ! and reset the number of available computing units
        if( .not. self%stream ) self%ncomputing_units_avail = self%ncomputing_units
        call wait_for_closure(string(ARRAY_SCRIPT))
    end subroutine generate_array_script

    !> Internal helper: write one bash submission script for partition ipart.
    !! Called in a loop by prep_part_jobs().  Resets jobs_done(ipart) and
    !! jobs_submitted(ipart) to .false. so the scheduler starts fresh.
    subroutine generate_script_part( self, job_descr, ipart, q_descr )
        class(qsys_ctrl), intent(inout) :: self
        class(chash),     intent(in)    :: job_descr !< fully populated job description for this partition
        integer,          intent(in)    :: ipart     !< partition index
        class(chash),     intent(in)    :: q_descr   !< queue-system metadata
        character(len=512) :: io_msg
        type(string)       :: job_str
        integer            :: ios, funit
        call fopen(funit, file=self%script_names(ipart), iostat=ios, STATUS='REPLACE', action='WRITE', iomsg=io_msg)
        call fileiochk('simple_qsys_ctrl :: generate_script_part; Error when opening file for writing: '&
                //self%script_names(ipart)%to_char()//' ; '//trim(io_msg),ios )
        ! need to specify shell
        write(funit,'(a)') '#!/bin/bash'
        ! write (run-time polymorphic) instructions to the qsys
        if( q_descr%get('qsys_name').ne.'local' )then
            call self%myqsys%write_instr(q_descr, fhandle=funit)
        else
            call self%myqsys%write_instr(job_descr, fhandle=funit)
        endif
        call write_seed_export(funit)
        write(funit,'(a)') 'cd '//trim(CWD_GLOB)
        write(funit,'(a)') ''
        ! the part records itself, and its exit status, so that the master sees a part that fails
        ! or vanishes (update_queue)
        call write_job_record(funit, self%jobs_exit_code_fnames(ipart))
        ! compose the command line
        job_str = job_descr%chash2str()
        if( q_descr%get('qsys_name') == 'local' )then
            ! A claimed lane supplies its CPU range at submission. Run taskset inside the recorded
            ! job so a rejected range reaches the same log and exit-code file as a worker failure.
            write(funit,'(a)') 'pin=()'
            write(funit,'(a)') 'if [[ -n ${1:-} ]] && command -v taskset >/dev/null; then pin=(taskset -c "$1"); fi'
            write(funit,'(a)',advance='no') '"${pin[@]}" '
        endif
        write(funit,'(a)',advance='no') self%exec_binary%to_char()//' '//job_str%to_char()
        ! direct output: parts append to the shared subprocess log only; the
        ! master prints one summary line per completed phase instead of
        ! echoing every part (see report_phase_completion)
        write(funit,'(a)') ' >> '//SIMPLE_SUBPROC_OUT//' '//STDERR2STDOUT
        write(funit,'(a)') 'echo $? > '//self%jobs_exit_code_fnames(ipart)%to_char()
        ! exit shell when done
        write(funit,'(a)') ''
        write(funit,'(a)') 'exit'
        call fclose(funit)
        if( q_descr%get('qsys_name').eq.'local' )then
            ios = simple_chmod(self%script_names(ipart),'+x')
            if( ios .ne. 0 ) THROW_HARD('simple_qsys_ctrl :: generate_script_part; Error chmoding submit script '//self%script_names(ipart)%to_char())
        endif
        ! when we generate the script we also unflag jobs_submitted and jobs_done
        self%jobs_done(ipart)      = .false.
        self%jobs_submitted(ipart) = .false.
        call wait_for_closure(self%script_names(ipart))
    end subroutine generate_script_part

    !> Generic overload generate_script: single job with explicit chash description.
    !! When outfile is present output is redirected to that path; otherwise it is
    !! appended to SIMPLE_SUBPROC_OUT.  When exit_code_fname is present the exit
    !! status is written to that file after the executable finishes.
    subroutine generate_script_job( self, job_descr, q_descr, exec_bin, script_name, outfile, exit_code_fname )
        class(qsys_ctrl),        intent(in) :: self
        class(chash),            intent(in) :: job_descr       !< job key/value parameters
        class(chash),            intent(in) :: q_descr         !< queue-system metadata
        class(string),           intent(in) :: exec_bin        !< executable to invoke
        class(string),           intent(in) :: script_name     !< path of the script to write
        class(string), optional, intent(in) :: outfile         !< redirect stdout/stderr here when present
        class(string), optional, intent(in) :: exit_code_fname !< write $? to this file when present
        character(len=512) :: io_msg
        type(string)       :: job_str
        integer            :: ios, funit
        call fopen(funit, file=script_name, iostat=ios, STATUS='REPLACE', action='WRITE', iomsg=io_msg)
        call fileiochk('simple_qsys_ctrl :: generate_script_job; Error when opening file: '//&
            &script_name%to_char()//' ; '//trim(io_msg),ios )
        ! need to specify shell
        write(funit,'(a)') '#!/bin/bash'
        ! write (run-time polymorphic) instructions to the qsys
        if( q_descr%get('qsys_name').ne.'local' )then
            call self%myqsys%write_instr(q_descr, fhandle=funit)
        else
            call self%myqsys%write_instr(job_descr, fhandle=funit)
        endif
        call write_seed_export(funit)
        write(funit,'(a)') 'cd '//trim(CWD_GLOB)
        write(funit,'(a)') ''
        ! an asynchronous job first records its pid, host and scheduler job id next to its exit-status
        ! file, so that it can be cancelled (simple_qsys_job_record: cancel_queued_job)
        if( present(exit_code_fname) ) call write_job_record(funit, exit_code_fname)
        ! compose the command line
        job_str = job_descr%chash2str()
        write(funit,'(a)',advance='no') exec_bin%to_char()//' '//job_str%to_char()
        ! direct output
        if( present(outfile) )then
            ! unique output
            write(funit,'(a)') ' > '//outfile%to_char()//' '//STDERR2STDOUT
        else
            ! subprocess, global output: append-only, no terminal echo
            write(funit,'(a)') ' >> '//SIMPLE_SUBPROC_OUT//' '//STDERR2STDOUT
        endif
        ! exit code
        if( present(exit_code_fname) )then
            write(funit,'(a)') ''
            write(funit,'(a)') 'echo $? > '//exit_code_fname%to_char()
        endif
        ! exit shell when done
        write(funit,'(a)') ''
        write(funit,'(a)') 'exit'
        call fclose(funit)
        call wait_for_closure(script_name)
        if( q_descr%get('qsys_name').eq.'local' )then
            ios=simple_chmod(script_name,'+x')
            if( ios .ne. 0 ) THROW_HARD('simple_qsys_ctrl :: generate_script_job; Error chmoding submit script '//script_name%to_char())
        endif
    end subroutine generate_script_job

    !> The first lines of an asynchronous job's script: the job records its pid, its host and its
    !! scheduler and job id in <exit_code_fname>.job, by temporary and rename.
    subroutine write_job_record( funit, exit_code_fname )
        integer,       intent(in) :: funit
        class(string), intent(in) :: exit_code_fname
        write(funit,'(a)') '{ echo $$; hostname; if [ -n "${SLURM_JOB_ID:-}" ]; then echo "slurm ${SLURM_JOB_ID}";'//&
            &' elif [ -n "${LSB_JOBID:-}" ]; then echo "lsf ${LSB_JOBID}"; elif [ -n "${PBS_JOBID:-}" ];'//&
            &' then echo "pbs ${PBS_JOBID}"; else echo "none 0"; fi; } > '//exit_code_fname%to_char()//JOB_INFO_EXT//&
            &'.tmp && mv '//exit_code_fname%to_char()//JOB_INFO_EXT//'.tmp '//exit_code_fname%to_char()//JOB_INFO_EXT
        write(funit,'(a)') ''
    end subroutine write_job_record

    !> Generic overload generate_script: N sequential jobs packed into one script.
    !! All jobs share one output file.  exec_bins(:), when provided, overrides
    !! exec_bin on a per-job basis and must match size(jobs_descr). With
    !! exit_code_fname, the job records itself as generate_script_job does, a job
    !! that fails ends the script, and the status of the failed or last job is
    !! written there.
    subroutine generate_script_jobs( self, jobs_descr, q_descr, exec_bin, script_name, outfile, exec_bins, exit_code_fname )
        class(qsys_ctrl),           intent(in) :: self
        type(chash),   allocatable, intent(in) :: jobs_descr(:)   !< one job description per sequential task
        class(chash),               intent(in) :: q_descr         !< queue-system metadata
        class(string),              intent(in) :: exec_bin        !< default executable
        class(string),              intent(in) :: script_name     !< path of the script to write
        class(string),              intent(in) :: outfile         !< shared stdout/stderr log path
        class(string), optional,    intent(in) :: exec_bins(:)    !< per-job executable overrides
        class(string), optional,    intent(in) :: exit_code_fname !< write the status of the failed or last job here
        type(string)       :: execution_binary, job_str
        character(len=512) :: io_msg
        integer            :: ios, funit, i, njobs
        call fopen(funit, file=script_name, iostat=ios, STATUS='REPLACE', action='WRITE', iomsg=io_msg)
        call fileiochk('simple_qsys_ctrl :: generate_script_jobs; Error when opening file: '//&
            &script_name%to_char()//' ; '//trim(io_msg),ios )
        ! need to specify shell
        write(funit,'(a)') '#!/bin/bash'
        ! write (run-time polymorphic) instructions to the qsys
        if( q_descr%get('qsys_name').ne.'local' )then
            call self%myqsys%write_instr(q_descr, fhandle=funit)
        else
            call self%myqsys%write_instr(jobs_descr(1), fhandle=funit)
        endif
        call write_seed_export(funit)
        write(funit,'(a)') 'cd '//trim(CWD_GLOB)
        write(funit,'(a)') ''
        if( present(exit_code_fname) ) call write_job_record(funit, exit_code_fname)
        ! compose the command line
        njobs = size(jobs_descr)
        if( present(exec_bins) )then
            if( size(exec_bins) /= njobs )then
                THROW_HARD('# of jobs must be the same as number of executables!')
            endif
        endif
        ! When njobs == 1 the loop below is skipped; the single job is written directly after.
        if( njobs > 1 )then
            do i = 1,njobs-1
                if( present(exec_bins) )then
                    execution_binary = exec_bins(i)
                else
                    execution_binary = exec_bin
                endif
                job_str = jobs_descr(i)%chash2str()
                write(funit,'(a)',advance='no') execution_binary%to_char()//' '//job_str%to_char()
                write(funit,'(a)') ' '//STDERR2STDOUT//' | tee -a '//outfile%to_char()
                ! the program's status, not tee's
                if( present(exit_code_fname) ) write(funit,'(a)') 'rc=${PIPESTATUS[0]}; if [ $rc -ne 0 ]; then echo $rc > '//&
                    &exit_code_fname%to_char()//'; exit; fi'
                write(funit,'(a)') ''
            enddo
        endif
        if( present(exec_bins) )then
            execution_binary = exec_bins(njobs)
        else
            execution_binary = exec_bin
        endif
        job_str = jobs_descr(njobs)%chash2str()
        write(funit,'(a)',advance='no') execution_binary%to_char()//' '//job_str%to_char()
        write(funit,'(a)') ' '//STDERR2STDOUT//' | tee -a '//outfile%to_char()
        if( present(exit_code_fname) ) write(funit,'(a)') 'echo ${PIPESTATUS[0]} > '//exit_code_fname%to_char()
        ! exit shell when done
        write(funit,'(a)') ''
        write(funit,'(a)') 'exit'
        call fclose(funit)
        call wait_for_closure(script_name)
        if( q_descr%get('qsys_name').eq.'local' )then
            ios=simple_chmod(script_name,'+x')
            if( ios .ne. 0 ) THROW_HARD('simple_qsys_ctrl :: generate_script_jobs; Error chmoding submit script '//script_name%to_char())
        endif
    end subroutine generate_script_jobs

    !> Generic overload generate_script: single job derived from a cmdline object.
    !! Converts cline to a chash job description internally before writing the script.
    subroutine generate_script_cline( self, cline, q_descr, script_name, prgoutput )
        class(qsys_ctrl), intent(inout) :: self
        class(cmdline),   intent(in)    :: cline       !< command-line parameters for the job
        class(chash),     intent(in)    :: q_descr     !< queue-system metadata
        class(string),    intent(in)    :: script_name !< path of the script to write
        class(string),    intent(in)    :: prgoutput   !< stdout/stderr log path
        type(chash)        :: job_descr
        character(len=512) :: io_msg
        integer            :: ios, funit
        type(string)       :: job_str
        ! prepare job description
        call cline%gen_job_descr(job_descr)
        ! open for write
        call fopen(funit, file=script_name, iostat=ios, STATUS='REPLACE', action='WRITE', iomsg=io_msg)
        call fileiochk('simple_qsys_ctrl :: generate_script_cline; Error when opening file for writing: '&
            &//script_name%to_char()//' ; '//trim(io_msg),ios )
        ! need to specify shell
        write(funit,'(a)') '#!/bin/bash'
        ! write (run-time polymorphic) instructions to the qsys
        if( q_descr%get('qsys_name').ne.'local' )then
            call self%myqsys%write_instr(q_descr, fhandle=funit)
        else
            call self%myqsys%write_instr(job_descr, fhandle=funit)
        endif
        call write_seed_export(funit)
        write(funit,'(a)') 'cd '//trim(CWD_GLOB)
        write(funit,'(a)') ''
        ! compose the command line
        job_str = job_descr%chash2str()
        write(funit,'(a)', advance='no') self%exec_binary%to_char()//' '//job_str%to_char()
        ! direct output
        write(funit,'(a)') ' '//STDERR2STDOUT//' | tee -a '//prgoutput%to_char()
        ! exit shell when done
        write(funit,'(a)') ''
        write(funit,'(a)') 'exit'
        call fclose(funit)
        if( q_descr%get('qsys_name').eq.'local' )then
            ios = simple_chmod(script_name,'+x')
            if( ios .ne. 0 ) THROW_HARD('simple_qsys_ctrl :: generate_script_cline; Error chmoding submit script '//script_name%to_char())
        endif
        call wait_for_closure(script_name)
        call job_descr%kill
    end subroutine generate_script_cline

    ! SUBMISSION TO QSYS

    !> Submit the whole partition range through one multi-image coarray run.
    !! Image k executes parts from_part+k-1, from_part+k-1+nimages, ...
    !! using the staged command-line arguments, without generating scripts.
    !! The private-exec protocol after --coarray is:
    !!   <from_part> <to_part> <part_job_args...>
    subroutine submit_coarray_jobs( self )
        class(qsys_ctrl), intent(inout) :: self
        type(string) :: qsys_cmd
        integer      :: nimages, nparts_here, submission_exitstat
        integer      :: ipart
        if( all(self%jobs_submitted) ) return
        if( self%ncomputing_units_avail <= 0 ) return
        nparts_here = self%fromto_part(2) - self%fromto_part(1) + 1
        nimages     = max(1, min(self%ncomputing_units, nparts_here))
        qsys_cmd = self%myqsys%submit_cmd()//' '//int2str(nimages)//' '//posix_quote(self%exec_binary%to_char())//&
            &' --coarray '//int2str(self%fromto_part(1))//' '//&
            &int2str(self%fromto_part(2))
        do ipart = self%fromto_part(1), self%fromto_part(2)
            if( .not. self%coarray_job_args(ipart)%is_allocated() )then
                THROW_HARD('coarray job arguments were not staged for part '//int2str(ipart))
            endif
            qsys_cmd = qsys_cmd//' '//posix_quote(self%coarray_job_args(ipart)%to_char())
        end do
        self%jobs_submitted(:)        = .true.
        self%ncomputing_units_avail   = 0
        submission_exitstat = -1
        call exec_cmdline(qsys_cmd, exitstat=submission_exitstat)
        if( submission_exitstat /= 0 ) THROW_HARD('coarray execution failed; see SIMPLE_SUBPROC_OUTPUT and simple_private_exec_coarray_part_*.out logs')
        call self%declare_coarray_jobs_finished
    end subroutine submit_coarray_jobs

    !> Record successful completion of the synchronous coarray submission.
    !! Coarray workers do not touch JOB_FINISHED_* sentinels; the coarray run's
    !! internal synchronization and successful return are the controller-side
    !! completion signal for this partition range.
    subroutine declare_coarray_jobs_finished( self )
        class(qsys_ctrl), intent(inout) :: self
        self%jobs_done(:)             = .true.
        self%ncomputing_units_avail   = self%ncomputing_units
    end subroutine declare_coarray_jobs_finished

    !> Submit all unsubmitted scripts in the partition range, up to ncomputing_units_avail
    !! concurrency.  For the persistent worker backend each script is enqueued via
    !! dispatch_task_to_persistent_worker; for local/SLURM/LSF it is launched directly
    !! via exec_cmdline with up to QSYS_SUBMISSION_RETRY_LIMIT retries on failure.
    subroutine submit_scripts( self )
        use simple_qsys_local, only: qsys_local
        class(qsys_ctrl), intent(inout) :: self
        type(string) :: qsys_cmd, script_name
        integer      :: ipart, submission_exitstat, submission_retry, lane, first, ncores
        logical      :: submit_or_not(self%fromto_part(1):self%fromto_part(2))
        select type( pmyqsys => self%myqsys )
            class is(qsys_coarray)
                call submit_coarray_jobs(self)
                return
        end select
        ! Build a submission mask: mark each unsubmitted job that fits in available slots.
        submit_or_not = .false.
        do ipart = self%fromto_part(1), self%fromto_part(2)
            if( self%jobs_submitted(ipart) ) cycle ! already in flight
            if( self%ncomputing_units_avail > 0 ) then
                ! with lanes, a part takes a free admitted lane and its allocation record goes beside its script
                if( associated(self%lanes) )then
                    lane = self%lanes%claim(ipart)
                    if( lane == 0 ) cycle
                    call self%lanes%write_record(lane, ipart, self%numlen)
                endif
                submit_or_not(ipart)       = .true.
                self%jobs_submitted(ipart) = .true.
                self%ncomputing_units_avail = self%ncomputing_units_avail - 1
            end if
        end do
        if( .not. any(submit_or_not) ) return
        ! Submit each marked partition.
        do ipart = self%fromto_part(1), self%fromto_part(2)
            if( .not. submit_or_not(ipart) ) cycle
            script_name = filepath(string(PATH_HERE), self%script_names(ipart))
            if( .not. file_exists(script_name) ) &
                write(logfhandle,'(A,A)') 'FILE DOES NOT EXIST: ', script_name%to_char()
            if( .not. self%stream ) call clear_job_status(self, ipart)
            select type( pmyqsys => self%myqsys )
                class is(qsys_local)
                    qsys_cmd = self%myqsys%submit_cmd()//' '//script_name%to_char()
                    if( associated(self%lanes) )then
                        lane = self%lanes%lane_of(ipart)
                        call self%lanes%lane_cores(lane, first, ncores)
                        if( first >= 0 .and. ncores > 0 ) qsys_cmd = qsys_cmd//' '//int2str(first)//'-'//int2str(first + ncores - 1)
                    endif
                    qsys_cmd = qsys_cmd//' '//SUPPRESS_MSG//'&'
                class is(qsys_persistent_worker)
                    ! Worker backend: enqueue and move to next partition without blocking.
                    call self%dispatch_task_to_persistent_worker(simple_abspath(script_name), self%nthr_worker)
                    cycle
                class DEFAULT
                    qsys_cmd = self%myqsys%submit_cmd()//' '//script_name%to_char()
            end select
            ! Attempt submission with exponential-backoff retry.
            submission_exitstat = -1
            do submission_retry = 1, QSYS_SUBMISSION_RETRY_LIMIT
                call exec_cmdline(qsys_cmd, exitstat=submission_exitstat)
                if( submission_exitstat == 0 ) exit
                write(logfhandle,'(A,A,A)') 'qsys submission failed. Retrying in ', &
                    int2str(QSYS_SUBMISSION_RETRY_SLEEP * (QSYS_SUBMISSION_RETRY_MULTI ** submission_retry)), ' seconds'
                call sleep(QSYS_SUBMISSION_RETRY_SLEEP * (QSYS_SUBMISSION_RETRY_MULTI ** submission_retry))
                write(logfhandle,'(A,I2,A,I2)') 'Retrying qsys submission', submission_retry, '/', QSYS_SUBMISSION_RETRY_LIMIT
                if( submission_retry == QSYS_SUBMISSION_RETRY_LIMIT ) THROW_HARD('qsys submission failed after multiple retries!')
            end do
        end do
    end subroutine submit_scripts

    !> Submit a single pre-generated script by name.
    !! For the persistent worker backend the script is enqueued and returns immediately.
    !! For local/SLURM/LSF the submission command is run via exec_cmdline with up to
    !! QSYS_SUBMISSION_RETRY_LIMIT retries on failure.
    subroutine submit_script( self, script_name )
        use simple_qsys_local, only: qsys_local
        class(qsys_ctrl), intent(inout) :: self
        class(string),    intent(in)    :: script_name !< path of the script to submit
        type(string) :: cmd
        integer      :: submission_exitstat, submission_retry
        if( .not. file_exists(filepath(string(PATH_HERE), script_name)) ) &
            write(logfhandle,'(A,A)') 'FILE DOES NOT EXIST: ', script_name%to_char()
        select type( pmyqsys => self%myqsys )
            class is (qsys_local)
                cmd = self%myqsys%submit_cmd()//' '//filepath(string(CWD_GLOB),script_name)//' '//SUPPRESS_MSG//'&'
            class is (qsys_coarray)
                THROW_HARD('coarray backend does not submit script files; use simple_private_exec --coarray dispatch')
            class is (qsys_persistent_worker)
                call self%dispatch_task_to_persistent_worker(filepath(string(CWD_GLOB),script_name), self%nthr_worker)
                return
            class DEFAULT
                cmd = self%myqsys%submit_cmd()//' '//filepath(string(CWD_GLOB),script_name)
        end select
        ! Attempt submission with exponential-backoff retry.
        submission_exitstat = -1
        do submission_retry = 1, QSYS_SUBMISSION_RETRY_LIMIT
            call exec_cmdline(cmd, exitstat=submission_exitstat)
            if( submission_exitstat == 0 ) return
            write(logfhandle,'(A,A,A)') 'qsys submission failed. Retrying in ', &
                int2str(QSYS_SUBMISSION_RETRY_SLEEP * (QSYS_SUBMISSION_RETRY_MULTI ** submission_retry)), ' seconds'
            call sleep(QSYS_SUBMISSION_RETRY_SLEEP * (QSYS_SUBMISSION_RETRY_MULTI ** submission_retry))
            write(logfhandle,'(A,I2,A,I2)') 'Retrying qsys submission', submission_retry, '/', QSYS_SUBMISSION_RETRY_LIMIT
        end do
        THROW_HARD('qsys submission failed after multiple retries!')
    end subroutine submit_script

    !> Enqueue a script as a normal-priority task on the shared persistent worker server.
    !! nthr is the number of thread slots required by the task.
    !! If the server is not associated the task is silently dropped with a log warning.
    subroutine dispatch_task_to_persistent_worker( self, script_path, nthr )
        class(qsys_ctrl), intent(inout) :: self
        type(string),     intent(in)    :: script_path !< absolute path of the script to enqueue
        integer,          intent(in)    :: nthr        !< thread slots required by this task
        type(qsys_persistent_worker_message_task) :: task_msg
        if( .not. associated(persistent_worker%server) ) then
            write(logfhandle,'(A)') '>>> QSYS_CTRL dispatch_task_to_persistent_worker: worker server not initialised; task ignored'
            return
        end if
        call task_msg%new()
        task_msg%nthr        = nthr
        task_msg%script_path = script_path%to_char()
        task_msg%priority    = self%worker_priority
        if( .not. persistent_worker%server%queue_task(task_msg, string('norm')) ) then
            if( self%worker_priority ) then
                write(logfhandle,'(A,A)') '>>> QSYS_CTRL dispatch_task_to_persistent_worker: high-priority queue full; dropped job_id ', int2str(task_msg%job_id)
            else
                write(logfhandle,'(A,A)') '>>> QSYS_CTRL dispatch_task_to_persistent_worker: normal-priority queue full; dropped job_id ', int2str(task_msg%job_id)
            end if
        end if
        call self%service_persistent_worker_warmup()
        call task_msg%kill
    end subroutine dispatch_task_to_persistent_worker

    !> Claim warm-up requests from the persistent worker server and invoke
    !> the configured callback to relaunch those worker slots.
    subroutine service_persistent_worker_warmup( self )
        class(qsys_ctrl), intent(inout) :: self
        integer, allocatable :: worker_ids(:)
        integer :: n_worker_ids
        if( .not. associated(self%warmup_callback) ) return
        select type( pmyqsys => self%myqsys )
            class is(qsys_persistent_worker)
                if( .not. associated(persistent_worker%server) ) return
                call persistent_worker%server%claim_warmup_worker_ids(worker_ids, n_worker_ids)
                if( n_worker_ids > 0 ) call self%warmup_callback(worker_ids, n_worker_ids)
                if( allocated(worker_ids) ) deallocate(worker_ids)
            class default
                return
        end select
    end subroutine service_persistent_worker_warmup

    ! QUERIES

    !> Poll sentinel files to refresh job-done/submitted status and available-unit count.
    !! In streaming mode jobs are moved to the done or fail stack based on their exit
    !! code file; in batch mode the done sentinel file is sufficient.
    subroutine update_queue( self )
        class(qsys_ctrl), intent(inout) :: self
        integer :: ipart, njobs_in_queue, exit_code
        logical :: err, l_lost
        select type( pmyqsys => self%myqsys )
            class is(qsys_coarray)
                return
        end select
        if( self%stream ) then
            do ipart = self%fromto_part(1), self%fromto_part(2)
                if( self%jobs_done(ipart) ) cycle
                ! a job without an exit status is checked for liveness: one gone at two checks in a
                ! row gets JOB_LOST_EXIT_CODE written and goes to the fail stack below
                if( .not. file_exists(self%jobs_exit_code_fnames(ipart)) )then
                    l_lost = check_job_lost(self%jobs_exit_code_fnames(ipart), self%jobs_last_check(ipart),&
                        &self%jobs_nmisses(ipart))
                endif
                if( file_exists(self%jobs_exit_code_fnames(ipart)) ) then
                    ! Exit-code file present: job has completed (successfully or not).
                    call read_exit_code(self%jobs_exit_code_fnames(ipart), exit_code, err)
                    self%jobs_done(ipart) = .true.
                    if( (exit_code == 0) .and. (.not. err) .and. file_exists(self%jobs_done_fnames(ipart)) ) then
                        ! Clean exit: move cmdline to the done stack.
                        call self%add_to_stream_stack(self%stream_cline_submitted(ipart), self%stream_cline_done_stack)
                        call self%stream_cline_submitted(ipart)%delete('prg')
                    else
                        ! Error exit: move cmdline to the fail stack.
                        call self%add_to_stream_stack(self%stream_cline_submitted(ipart), self%stream_cline_fail_stack)
                    end if
                end if
            end do
            ! Available slots = number of free (done) slots, capped at ncomputing_units.
            self%ncomputing_units_avail = min(count(self%jobs_done), self%ncomputing_units)
            self%n_stream_updates = self%n_stream_updates + 1
        else
            do ipart = self%fromto_part(1), self%fromto_part(2)
                ! Sentinel file present → job finished.
                if( .not. self%jobs_done(ipart) ) self%jobs_done(ipart) = file_exists(self%jobs_done_fnames(ipart))
                ! a submitted part without its sentinel fails on a non-zero exit status; one without an
                ! exit status is checked for liveness, and one gone at two checks in a row gets
                ! JOB_LOST_EXIT_CODE written
                if( self%jobs_submitted(ipart) .and. .not. self%jobs_done(ipart) .and. .not. self%jobs_failed(ipart) )then
                    if( .not. file_exists(self%jobs_exit_code_fnames(ipart)) )then
                        l_lost = check_job_lost(self%jobs_exit_code_fnames(ipart), self%jobs_last_check(ipart),&
                            &self%jobs_nmisses(ipart))
                    endif
                    if( file_exists(self%jobs_exit_code_fnames(ipart)) )then
                        call read_exit_code(self%jobs_exit_code_fnames(ipart), exit_code, err)
                        if( err .or. exit_code /= 0 ) self%jobs_failed(ipart) = .true.
                    endif
                endif
                ! Completed jobs must also be marked submitted (in case of external injection).
                if( self%jobs_done(ipart) ) self%jobs_submitted(ipart) = .true.
                if( associated(self%lanes) )then
                    if( self%jobs_done(ipart) .or. self%jobs_failed(ipart) ) call self%lanes%release(ipart)
                endif
            end do
            ! Available slots = total units minus jobs that are submitted-but-not-yet-done.
            njobs_in_queue             = count(self%jobs_submitted .eqv. (.not. self%jobs_done))
            self%ncomputing_units_avail = self%ncomputing_units - njobs_in_queue
        end if
    end subroutine update_queue

    ! THE MASTER SCHEDULERS

    !> Block until all partition jobs have completed. The done flags are refreshed before they
    !! are tested, so the loop ends at the first poll after the last part has finished.
    subroutine schedule_jobs( self )
        class(qsys_ctrl), intent(inout) :: self
        integer(timer_int_kind) :: t_phase
        t_phase = tic()
        do
            call self%update_queue
            if( any(self%jobs_failed) ) call self%stop_on_failed_parts
            if( all(self%jobs_done) ) exit
            call self%submit_scripts
            call self%service_persistent_worker_warmup()
            call poll_pause(self)
        end do
        call report_phase_completion(self, real(toc(t_phase)))
    end subroutine schedule_jobs

    !> Submit the single array-job script and block until all array elements complete.
    subroutine schedule_array_jobs( self )
        class(qsys_ctrl), intent(inout) :: self
        integer(timer_int_kind) :: t_phase
        integer                 :: ipart
        t_phase = tic()
        do ipart = self%fromto_part(1), self%fromto_part(2)
            call clear_job_status(self, ipart)
        end do
        self%jobs_submitted(:) = .true.
        call self%submit_script(string(ARRAY_SCRIPT))
        do
            call self%update_queue
            if( any(self%jobs_failed) ) call self%stop_on_failed_parts
            if( all(self%jobs_done) ) exit
            call poll_pause(self)
        end do
        call report_phase_completion(self, real(toc(t_phase)))
    end subroutine schedule_array_jobs

    !> the private command of part ipart for a lane of lane_nthr threads (0: as described) and GPU route lane_route
    !! (blank: as described), from a copy of job_descr: the part's script would run the same command, byte for byte
    !! when the lane's team is the described one
    function assignment_line( self, job_descr, ipart, lane_nthr, lane_route, outfile_body, part_params ) result( line )
        class(qsys_ctrl),        intent(in) :: self
        class(chash),            intent(in) :: job_descr
        integer,                 intent(in) :: ipart, lane_nthr
        character(len=*),        intent(in) :: lane_route
        class(string), optional, intent(in) :: outfile_body
        class(chash),  optional, intent(in) :: part_params(:)
        type(chash)  :: descr
        type(string) :: line, body
        descr = job_descr
        if( present(outfile_body) ) body = outfile_body
        call self%augment_partition_job_descr(descr, ipart, body, part_params)
        if( lane_nthr > 0 )then
            if( .not. descr%isthere('nthr') )then
                call descr%set('nthr', int2str(lane_nthr))
            else if( nint(str2real(descr%get('nthr'))) /= lane_nthr )then
                call descr%set('nthr', int2str(lane_nthr))
            endif
        endif
        if( len_trim(lane_route) > 0 ) call descr%set('mlx', trim(lane_route))
        line = descr%chash2str()
        call descr%kill
    end function assignment_line

    !> runs the parts of this controller's range on the pool's lanes, one at a time each: every lane takes a part,
    !! then the next unstarted part goes to the first lane whose DONE arrives; a fresh pass identity per call.
    !! ok is .false. (the pool stopped, failure saying which lane, part and log) on a lane's failure or a rejected
    !! part; one line per lane records its parts, busy fraction and idle time after its last part
    subroutine schedule_resident( self, pool, job_descr, ok, failure, outfile_body, part_params )
        class(qsys_ctrl),              intent(inout) :: self
        class(qsys_resident),          intent(inout) :: pool
        class(chash),                  intent(in)    :: job_descr
        logical,                       intent(out)   :: ok
        character(len=:), allocatable, intent(out)   :: failure
        class(string),    optional,    intent(in)    :: outfile_body
        class(chash),     optional,    intent(in)    :: part_params(:)
        type(qsys_resident_frame) :: done
        integer(int64), allocatable :: busy_ns(:), t_last(:)
        integer,        allocatable :: nran(:)
        character(len=80) :: buf
        integer(int64)    :: t_start, t_end, seed
        integer           :: next, ndone, nparts, ilane, ipart, kind, nlanes
        logical           :: seed_present
        ok      = .false.
        failure = ''
        if( job_descr%isthere('prg') ) self%phase_label = job_descr%get('prg')
        nlanes = pool%get_nlanes()
        nparts = self%fromto_part(2) - self%fromto_part(1) + 1
        self%res_pass_id = pool%next_pass_id()
        seed_present = has_global_seed()
        seed         = 0_int64
        if( seed_present ) seed = rnd_run_seed()
        if( allocated(self%res_parts) ) deallocate(self%res_parts)
        allocate(self%res_parts(self%fromto_part(1):self%fromto_part(2)))
        allocate(busy_ns(nlanes), t_last(nlanes), source=0_int64)
        allocate(nran(nlanes), source=0)
        self%jobs_done      = .false.
        self%jobs_submitted = .false.
        t_start = monotonic_ns()
        next    = self%fromto_part(1)
        ndone   = 0
        do ilane = 1, nlanes
            if( next > self%fromto_part(2) ) exit
            if( .not. pool%is_idle(ilane) ) cycle
            if( .not. send_part(ilane, next) ) return
            next = next + 1
        enddo
        if( next == self%fromto_part(1) .and. nparts > 0 )then
            call fail('the pool has no idle lane')
            return
        endif
        do while( ndone < nparts )
            call pool%wait_event(RESIDENT_POLL_MS, kind, ilane, done)
            select case( kind )
                case( RESIDENT_EVENT_NONE )
                    if( pool%get_nbusy() == 0 )then
                        call fail('no lane runs a part and '//int2str(nparts - ndone)//' parts are not done')
                        return
                    endif
                case( RESIDENT_EVENT_FAILED )
                    call fail(pool%get_failure())
                    return
                case( RESIDENT_EVENT_DONE )
                    ipart = done%get_part()
                    if( done%get_status() /= RESIDENT_JOB_OK )then
                        call fail('lane '//int2str(ilane)//' rejected part '//int2str(ipart)//&
                            &': its command does not fit the private parser or the lane''s run directory')
                        return
                    endif
                    self%jobs_done(ipart) = .true.
                    self%res_parts(ipart)%t_done    = monotonic_ns()
                    self%res_parts(ipart)%t_entry   = done%get_t_entry()
                    self%res_parts(ipart)%t_return  = done%get_t_return()
                    self%res_parts(ipart)%t_release = done%get_t_release()
                    self%res_parts(ipart)%rss_start = done%get_rss_start()
                    self%res_parts(ipart)%rss_end   = done%get_rss_end()
                    busy_ns(ilane) = busy_ns(ilane) + (self%res_parts(ipart)%t_done - self%res_parts(ipart)%t_sent)
                    t_last(ilane)  = self%res_parts(ipart)%t_done
                    nran(ilane)    = nran(ilane) + 1
                    ndone          = ndone + 1
                    ! a lane that ended right after its DONE is not given another part: its failure comes next
                    if( next <= self%fromto_part(2) .and. pool%is_idle(ilane) )then
                        if( .not. send_part(ilane, next) ) return
                        next = next + 1
                    endif
            end select
        enddo
        t_end = monotonic_ns()
        do ilane = 1, nlanes
            write(buf,'(f8.1,a,f8.2,a)') 100. * real(busy_ns(ilane)) / real(max(1_int64, t_end - t_start)), ' %, idle after its last part ',&
                &real(t_end - max(t_last(ilane), t_start)) * 1.e-9, ' s'
            write(logfhandle,'(A)') log_item('RESIDENT LANE', int2str(ilane)//' (pid '//int2str(pool%get_lane_pid(ilane))//&
                &') ran '//int2str(nran(ilane))//' parts, busy'//trim(buf))
        enddo
        call report_phase_completion(self, real(t_end - t_start) * 1.e-9)
        if( L_BENCH_GLOB ) call write_resident_bench(self, nlanes, seed_present, seed, t_start, t_end)
        ok = .true.

    contains

        logical function send_part( jlane, jpart ) result( l_sent )
            integer, intent(in) :: jlane, jpart
            type(string) :: line, log
            line = self%assignment_line(job_descr, jpart, pool%get_lane_nthr(jlane), '', outfile_body, part_params)
            log  = filepath(string(CWD_GLOB), string(RESIDENT_PART_LOG_FBODY//int2str_pad(jpart, self%numlen)//'.log'))
            call del_file(log)
            self%res_parts(jpart)%lane    = jlane
            self%res_parts(jpart)%pid     = pool%get_lane_pid(jlane)
            self%res_parts(jpart)%command = line
            self%res_parts(jpart)%t_sent  = monotonic_ns()
            l_sent = pool%dispatch(jlane, self%res_pass_id, jpart, log%to_char(), line%to_char(), seed_present, seed)
            if( l_sent )then
                self%jobs_submitted(jpart) = .true.
            else
                call fail(pool%get_failure())
            endif
        end function send_part

        subroutine fail( why )
            character(len=*), intent(in) :: why
            failure = 'RESIDENT PASS '//int2str(int(self%res_pass_id))//' OF '//upperCase(self%phase_label%to_char())//&
                &' FAILED: '//why
            call pool%terminate()
        end subroutine fail

    end subroutine schedule_resident

    !> the identity of the last resident pass
    integer(int64) function get_resident_pass_id( self )
        class(qsys_ctrl), intent(in) :: self
        get_resident_pass_id = self%res_pass_id
    end function get_resident_pass_id

    !> part ipart of the last resident pass: its lane, the lane's pid and the monotonic ns of its JOB and its DONE
    subroutine get_resident_assignment( self, ipart, lane, pid, t_sent, t_done )
        class(qsys_ctrl), intent(in)  :: self
        integer,          intent(in)  :: ipart
        integer,          intent(out) :: lane, pid
        integer(int64),   intent(out) :: t_sent, t_done
        lane   = 0
        pid    = 0
        t_sent = 0_int64
        t_done = 0_int64
        if( .not. allocated(self%res_parts) ) return
        if( ipart < lbound(self%res_parts, 1) .or. ipart > ubound(self%res_parts, 1) ) return
        lane   = self%res_parts(ipart)%lane
        pid    = self%res_parts(ipart)%pid
        t_sent = self%res_parts(ipart)%t_sent
        t_done = self%res_parts(ipart)%t_done
    end subroutine get_resident_assignment

    !> appends the pass to BENCH/: its identity, program, seed and span, then per part its lane, range, times
    !! (sent, handler entry and return, freed memory given back, DONE accepted), the lane's memory at entry and at
    !! DONE, and its command
    subroutine write_resident_bench( self, nlanes, seed_present, seed, t_start, t_end )
        class(qsys_ctrl), intent(in) :: self
        integer,          intent(in) :: nlanes
        logical,          intent(in) :: seed_present
        integer(int64),   intent(in) :: seed, t_start, t_end
        integer :: fnr, ipart
        call open_bench_report(fnr, RESIDENT_BENCH_FAMILY)
        write(fnr,'(a,i0)')  'pass identity    : ', self%res_pass_id
        write(fnr,'(a,a)')   'program          : ', self%phase_label%to_char()
        write(fnr,'(a,i0)')  'lanes            : ', nlanes
        write(fnr,'(a,i0)')  'parts            : ', self%fromto_part(2) - self%fromto_part(1) + 1
        if( seed_present )then
            write(fnr,'(a,i0)') 'seed             : ', seed
        else
            write(fnr,'(a)')    'seed             : none'
        endif
        write(fnr,'(a,f0.2)') 'load average     : ', load_average()
        write(fnr,'(a,i0)')  'pass start (ns)  : ', t_start
        write(fnr,'(a,i0)')  'master wake (ns) : ', t_end
        write(fnr,'(a)') 'part lane pid fromp top sent_ns entry_ns return_ns release_ns done_ns rss_start_bytes rss_end_bytes'
        do ipart = self%fromto_part(1), self%fromto_part(2)
            write(fnr,'(*(i0,:,1x))') ipart, self%res_parts(ipart)%lane, self%res_parts(ipart)%pid,&
                &self%parts(ipart,1), self%parts(ipart,2), self%res_parts(ipart)%t_sent, self%res_parts(ipart)%t_entry,&
                &self%res_parts(ipart)%t_return, self%res_parts(ipart)%t_release, self%res_parts(ipart)%t_done,&
                &self%res_parts(ipart)%rss_start,&
                &self%res_parts(ipart)%rss_end
        enddo
        do ipart = self%fromto_part(1), self%fromto_part(2)
            write(fnr,'(a,i0,a,a)') 'command ', ipart, ' : ', self%res_parts(ipart)%command%to_char()
        enddo
        call fclose(fnr)
    end subroutine write_resident_bench

    !> The pause between two polls of a blocking scheduler loop: LOCAL_POLL_US on the local
    !! queue, SHORTTIME seconds otherwise.
    subroutine poll_pause( self )
        class(qsys_ctrl), intent(in) :: self
        integer(c_int) :: rc
        select type( pmyqsys => self%myqsys )
            class is(qsys_local)
                rc = c_usleep(LOCAL_POLL_US)
            class default
                call sleep(SHORTTIME)
        end select
    end subroutine poll_pause

    !> Before a batch part is submitted: no exit status, job record or failure of an earlier
    !! submission of the same part remains.
    subroutine clear_job_status( self, ipart )
        class(qsys_ctrl), intent(inout) :: self
        integer,          intent(in)    :: ipart
        call del_file(self%jobs_exit_code_fnames(ipart))
        call del_file(self%jobs_exit_code_fnames(ipart)//JOB_INFO_EXT)
        self%jobs_failed(ipart)     = .false.
        self%jobs_last_check(ipart) = 0
        self%jobs_nmisses(ipart)    = 0
    end subroutine clear_job_status

    !> The batch parts that have failed: exited with a non-zero status, or vanished without one
    !! (a liveness check found them gone twice in a row); the queue is polled first.
    function failed_parts( self ) result( parts )
        class(qsys_ctrl), intent(inout) :: self
        integer, allocatable :: parts(:)
        integer :: ipart
        call self%update_queue
        allocate(parts(0))
        if( .not. allocated(self%jobs_failed) ) return
        parts = pack([(ipart, ipart = self%fromto_part(1), self%fromto_part(2))], self%jobs_failed)
    end function failed_parts

    !> A distributed master whose parts failed stops: the parts still running are cancelled, and
    !! the error names the failed parts, their exit status, their scripts and the shared log.
    subroutine stop_on_failed_parts( self )
        class(qsys_ctrl), intent(inout) :: self
        type(string) :: msg, label
        logical      :: err, l_sent
        integer      :: ipart, exit_code
        do ipart = self%fromto_part(1), self%fromto_part(2)
            if( self%jobs_submitted(ipart) .and. .not. self%jobs_done(ipart) .and. .not. self%jobs_failed(ipart) )then
                l_sent = cancel_queued_job(self%jobs_exit_code_fnames(ipart))
            endif
        end do
        label = 'distributed'
        if( self%phase_label%is_allocated() ) label = self%phase_label
        msg = upperCase(label%to_char())//': '//int2str(count(self%jobs_failed))//' PART(S) FAILED;'
        do ipart = self%fromto_part(1), self%fromto_part(2)
            if( .not. self%jobs_failed(ipart) ) cycle
            call read_exit_code(self%jobs_exit_code_fnames(ipart), exit_code, err)
            msg = msg//' part '//int2str(ipart)//' (exit status '//int2str(exit_code)//', script '//&
                &self%script_names(ipart)%to_char()//')'
        end do
        msg = msg//'; the output of every part is in '//trim(CWD_GLOB)//'/'//SIMPLE_SUBPROC_OUT//&
            &' (exit status '//int2str(JOB_LOST_EXIT_CODE)//': the part vanished without one)'
        THROW_HARD(msg%to_char())
    end subroutine stop_on_failed_parts

    !> One-line record of a completed distributed phase. The per-part output
    !! is append-only into SIMPLE_SUBPROC_OUTPUT, so this line is the
    !! terminal's record of the phase.
    subroutine report_phase_completion( self, seconds )
        class(qsys_ctrl), intent(in) :: self
        real,             intent(in) :: seconds
        character(len=32) :: elapsed
        integer           :: n
        n = 0
        if( allocated(self%jobs_done) ) n = size(self%jobs_done)
        if( n < 1 ) return
        write(elapsed,'(F32.1)') seconds
        write(logfhandle,'(A)') log_item('PARTS COMPLETED', int2str(n)//' in '//trim(adjustl(elapsed))//' s')
    end subroutine report_phase_completion

    ! STREAMING

    !> Dispatch one round of streaming jobs: update completion status, then fill every
    !! free slot from the pending command-line stack.  When path is supplied the working
    !! directory is changed for the duration of the call and restored on return.
    subroutine schedule_streaming( self, q_descr, path )
        class(qsys_ctrl),       intent(inout) :: self
        class(chash),           intent(in)    :: q_descr !< queue-system metadata
        type(string), optional, intent(in)    :: path    !< working directory override
        type(chash)  :: job_descr
        type(string) :: cwd, cwd_old
        integer      :: ipart
        ! Optionally change to the requested working directory.
        if( present(path) ) then
            cwd_old  = trim(CWD_GLOB)
            call simple_chdir(path)
            call simple_getcwd(cwd)
            CWD_GLOB = cwd%to_char()
        end if
        call self%update_queue
        ! Fill free slots from the front of the pending stack.
        if( self%cline_stacksz /= 0 ) then
            if( self%ncomputing_units_avail > 0 ) then
                do ipart = 1, self%ncomputing_units
                    if( self%cline_stacksz == 0 ) exit
                    if( self%jobs_done(ipart) ) then
                        ! Pop the first pending cmdline into this slot.
                        self%stream_cline_submitted(ipart) = self%stream_cline_stack(1)
                        call updatestack
                        ! Assign the computing-unit index and generate/submit the script.
                        call self%stream_cline_submitted(ipart)%set('part', ipart)
                        call self%stream_cline_submitted(ipart)%gen_job_descr(job_descr)
                        self%jobs_submitted(ipart) = .true.
                        self%jobs_done(ipart)      = .false.
                        self%jobs_last_check(ipart) = 0
                        self%jobs_nmisses(ipart)    = 0
                        call simple_rmfile(self%jobs_done_fnames(ipart))
                        call simple_rmfile(self%jobs_exit_code_fnames(ipart))
                        call simple_rmfile(self%jobs_exit_code_fnames(ipart)//JOB_INFO_EXT)
                        call self%generate_script_job(job_descr, q_descr, self%exec_binary, self%script_names(ipart), &
                            &exit_code_fname=self%jobs_exit_code_fnames(ipart))
                        call self%submit_script(self%script_names(ipart))
                    end if
                end do
            end if
        end if
        call self%service_persistent_worker_warmup()
        ! Restore working directory if changed.
        if( present(path) ) then
            call simple_chdir(cwd_old)
            CWD_GLOB = cwd_old%to_char()
        end if
        call job_descr%kill
    contains

        !> Remove the first element of stream_cline_stack and decrement cline_stacksz.
        subroutine updatestack
            class(cmdline), allocatable :: tmp_stack(:)
            if( self%cline_stacksz > 1 ) then
                allocate(tmp_stack(self%cline_stacksz - 1), source=self%stream_cline_stack(2:self%cline_stacksz))
                call self%stream_cline_stack(:)%kill
                deallocate(self%stream_cline_stack)
                self%cline_stacksz = self%cline_stacksz - 1
                call move_alloc(tmp_stack, self%stream_cline_stack)
            else
                deallocate(self%stream_cline_stack)
                self%cline_stacksz = 0
            end if
        end subroutine updatestack

    end subroutine schedule_streaming

    !> Cancels the streaming jobs in flight (submitted, not done), run in @p path, through the record
    !! each job's script keeps of itself (simple_qsys_job_record); the pending stack is dropped.
    subroutine cancel_streaming( self, path )
        use simple_qsys_job_record, only: cancel_queued_job
        class(qsys_ctrl), intent(inout) :: self
        class(string),    intent(in)    :: path !< the directory the jobs run in
        integer :: ipart, ncancelled
        logical :: l_sent
        ncancelled = 0
        do ipart = 1, self%ncomputing_units
            if( .not. self%jobs_submitted(ipart) ) cycle
            if( self%jobs_done(ipart) ) cycle
            l_sent = cancel_queued_job(path//'/'//self%jobs_exit_code_fnames(ipart)%to_char())
            if( l_sent ) ncancelled = ncancelled + 1
        end do
        if( allocated(self%stream_cline_stack) )then
            call self%stream_cline_stack(:)%kill
            deallocate(self%stream_cline_stack)
        end if
        self%cline_stacksz = 0
        if( ncancelled > 0 ) write(logfhandle,'(A,I4,A)') '>>> CANCELLED ', ncancelled, ' STREAMING JOB(S)'
    end subroutine cancel_streaming

    !> Append cline to the pending streaming command-line stack (stream_cline_stack).
    subroutine add_to_streaming( self, cline )
        class(qsys_ctrl), intent(inout) :: self
        class(cmdline),   intent(in)    :: cline !< command line to enqueue
        class(cmdline), allocatable :: tmp_stack(:)
        integer :: i
        if( .not. allocated(self%stream_cline_stack) ) then
            ! First entry: allocate a single-element stack.
            allocate(self%stream_cline_stack(1), source=cline)
            self%cline_stacksz = 1
        else
            ! Grow the stack by one and append.
            call move_alloc(self%stream_cline_stack, tmp_stack)
            self%cline_stacksz = self%cline_stacksz + 1
            allocate(self%stream_cline_stack(self%cline_stacksz))
            do i = 1, self%cline_stacksz - 1
                self%stream_cline_stack(i) = tmp_stack(i)
            end do
            self%stream_cline_stack(self%cline_stacksz) = cline
            call tmp_stack(:)%kill
            deallocate(tmp_stack)
        end if
    end subroutine add_to_streaming

    !> Append cline to an arbitrary allocatable cmdline stack (used for done/fail stacks).
    !! No-op when cline has no 'prg' key set.
    subroutine add_to_stream_stack( self, cline, stack )
        class(qsys_ctrl),            intent(inout) :: self
        class(cmdline),              intent(in)    :: cline    !< command line to append
        class(cmdline), allocatable, intent(inout) :: stack(:) !< target stack
        class(cmdline), allocatable :: tmp_stack(:)
        integer :: stacksz, i
        if( .not. cline%defined('prg') ) return ! guard: only track jobs that have a program
        if( .not. allocated(stack) ) then
            allocate(stack(1), source=cline)
        else
            stacksz = size(stack)
            call move_alloc(stack, tmp_stack)
            stacksz = stacksz + 1
            allocate(stack(stacksz))
            do i = 1, stacksz - 1
                stack(i) = tmp_stack(i)
            end do
            stack(stacksz) = cline
            call tmp_stack(:)%kill
            deallocate(tmp_stack)
        end if
    end subroutine add_to_stream_stack

    !> Transfer the completed-job stack to clines and clear it; no-op when empty.
    subroutine get_stream_done_stack( self, clines )
        class(qsys_ctrl),            intent(inout) :: self
        class(cmdline), allocatable, intent(out)   :: clines(:) !< receives ownership of the done stack
        if( .not. allocated(self%stream_cline_done_stack) ) return
        call move_alloc(self%stream_cline_done_stack, clines)
    end subroutine get_stream_done_stack

    !> Transfer the failed-job stack to clines, set n = size; no-op when empty.
    subroutine get_stream_fail_stack( self, clines, n )
        class(qsys_ctrl),            intent(inout) :: self
        class(cmdline), allocatable, intent(out)   :: clines(:) !< receives ownership of the fail stack
        integer,                     intent(out)   :: n         !< number of failed jobs transferred
        n = 0
        if( .not. allocated(self%stream_cline_fail_stack) ) return
        call move_alloc(self%stream_cline_fail_stack, clines)
        n = size(clines)
    end subroutine get_stream_fail_stack

    !> Return the number of command lines currently in the pending streaming stack.
    integer function get_stacksz( self )
        class(qsys_ctrl), intent(in) :: self
        get_stacksz = self%cline_stacksz
    end function get_stacksz

    !> Return the total particle range covered by the pending streaming stack.
    !! Computed as sum(top - fromp + 1) across all pending command lines.
    integer function get_stack_range( self )
        class(qsys_ctrl), intent(in) :: self
        if( self%cline_stacksz == 0 ) then
            get_stack_range = 0
        else
            get_stack_range =   sum(self%stream_cline_stack(:)%get_iarg('top'))   &
                              - sum(self%stream_cline_stack(:)%get_iarg('fromp')) &
                              + self%cline_stacksz
        end if
    end function get_stack_range

    !> Return the number of successfully completed streaming jobs accumulated so far.
    integer function get_done_stacksz( self )
        class(qsys_ctrl), intent(in) :: self
        if( .not. allocated(self%stream_cline_done_stack) ) then
            get_done_stacksz = 0
        else
            get_done_stacksz = size(self%stream_cline_done_stack)
        end if
    end function get_done_stacksz

    !> Return the number of failed streaming jobs accumulated so far.
    integer function get_failed_stacksz( self )
        class(qsys_ctrl), intent(in) :: self
        if( .not. allocated(self%stream_cline_fail_stack) ) then
            get_failed_stacksz = 0
        else
            get_failed_stacksz = size(self%stream_cline_fail_stack)
        end if
    end function get_failed_stacksz

    !> Return the number of computing units currently available for new submissions.
    integer function get_ncomputing_units_avail( self )
        class(qsys_ctrl), intent(in) :: self
        get_ncomputing_units_avail = self%ncomputing_units_avail
    end function get_ncomputing_units_avail

    !> the lanes parts are submitted to from now on (the controller does not own them); null: the units alone
    subroutine set_lanes( self, lanes )
        class(qsys_ctrl),          intent(inout) :: self
        type(qsys_lanes), pointer, intent(in)    :: lanes
        self%lanes => lanes
    end subroutine set_lanes

    !> Release all allocated state and null scheduler pointers; resets existence to .false.
    subroutine kill( self )
        class(qsys_ctrl), intent(inout) :: self
        nullify(self%lanes)
        if( .not. self%existence ) return
        ! Null non-owned pointers first.
        self%exec_binary            = ''
        self%myqsys                 => null()
        self%parts                  => null()
        ! Reset scalar state.
        self%fromto_part(2)         = 0
        self%ncomputing_units       = 0
        self%ncomputing_units_avail = 0
        self%nthr_worker            = 1
        self%numlen                 = 0
        self%cline_stacksz          = 0
        nullify(self%warmup_callback)
        ! Deallocate tracking arrays.
        deallocate(self%script_names, self%jobs_done, self%jobs_done_fnames, &
                   self%jobs_exit_code_fnames, self%jobs_submitted, self%coarray_job_args)
        if( allocated(self%jobs_last_check) ) deallocate(self%jobs_last_check)
        if( allocated(self%jobs_nmisses)    ) deallocate(self%jobs_nmisses)
        if( allocated(self%jobs_failed)     ) deallocate(self%jobs_failed)
        if( allocated(self%res_parts)       ) deallocate(self%res_parts)
        self%res_pass_id = 0_int64
        ! Deallocate streaming stacks (kill cmdlines before dealloc where required).
        if( allocated(self%stream_cline_stack) )      deallocate(self%stream_cline_stack)
        if( allocated(self%stream_cline_submitted) ) then
            call self%stream_cline_submitted(:)%kill
            deallocate(self%stream_cline_submitted)
        end if
        if( allocated(self%stream_cline_done_stack) ) then
            call self%stream_cline_done_stack(:)%kill
            deallocate(self%stream_cline_done_stack)
        end if
        if( allocated(self%stream_cline_fail_stack) ) then
            call self%stream_cline_fail_stack(:)%kill
            deallocate(self%stream_cline_fail_stack)
        end if
        self%existence = .false.
    end subroutine kill

    !> the run's seed into a job script when SIMPLE_SEED is set: a part run by a worker whose environment is not
    !! the master's (the persistent worker) reads the same seed as every other part and the master. Written after
    !! the scheduler's directive block: a scheduler stops reading its directives at the first non-comment line
    subroutine write_seed_export( funit )
        integer, intent(in) :: funit
        if( has_global_seed() ) write(funit,'(a,i0)') 'export SIMPLE_SEED=', rnd_run_seed()
    end subroutine write_seed_export

end module simple_qsys_ctrl
