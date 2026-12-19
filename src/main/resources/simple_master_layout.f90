!@descr: the layout of a run's master and of a process without a planned share: the master's threads and a process's particle buffer
! A distributed master and its parts compute in turn, so the master has every core of the allowance, as in a planned
! layout (resource_plan%master_threads); a part of a planned layout has its lane's host share, and every other
! process the share its queue grants or the node's memory over the processes it runs.
module simple_master_layout
use, intrinsic :: iso_fortran_env, only: int64
use simple_defs,                   only: logfhandle
use simple_node,                   only: node, allowance
use simple_allocation_record,      only: allocation_record
use simple_cmdline,                only: cmdline
use simple_parameters,             only: parameters
use simple_sp_project,             only: sp_project
use simple_string,                 only: string
implicit none

public :: master_threads, set_master_threads, ptcl_buffer_budget, ptcl_buffer_share
private

contains

    ! the threads of a distributed master: every core of the allowance (the processors this process may run on,
    ! under ncpus, 0 for all), the same number a planned layout gives its master
    integer function master_threads( ncpus )
        integer, intent(in) :: ncpus
        type(node)      :: survey
        type(allowance) :: allow
        call survey%new(.false.)
        call allow%new(survey, ncpus, 0)
        master_threads = allow%cores()
        call allow%kill
        call survey%kill
    end function master_threads

    ! a distributed master's team from its command line's ncpus, applied to OpenMP and reported under label
    subroutine set_master_threads( cline, label, nthr )
        !$ use omp_lib, only: omp_set_num_threads
        class(cmdline),   intent(in)  :: cline
        character(len=*), intent(in)  :: label
        integer,          intent(out) :: nthr
        integer :: ncpus
        ncpus = 0
        if( cline%defined('ncpus') ) ncpus = cline%get_iarg('ncpus')
        nthr = master_threads(ncpus)
        !$ call omp_set_num_threads(nthr)
        write(logfhandle,'(A,A,A,I6)') '>>> # SHARED-MEMORY THREADS USED BY ', label, ' MASTER PROCESS: ', nthr
    end subroutine set_master_threads

    ! the particle buffer's budget in bytes of one process of the run params describes (ptcl_buffer_share), from the
    ! queue and the task memory the project's computing environment names
    integer(int64) function ptcl_buffer_budget( params, spproj, alloc ) result( budget )
        class(parameters),                  intent(in) :: params
        class(sp_project),                  intent(in) :: spproj
        class(allocation_record), optional, intent(in) :: alloc
        type(string) :: qsys
        integer      :: job_memory_mb
        qsys          = ''
        job_memory_mb = 0
        if( spproj%compenv%get_noris() > 0 )then
            if( spproj%compenv%isthere(1, 'qsys_name') .and. spproj%compenv%isthere(1, 'job_memory_per_task') )then
                qsys          = spproj%compenv%get_str(1, 'qsys_name')
                job_memory_mb = spproj%compenv%get_int(1, 'job_memory_per_task')
            endif
        endif
        budget = ptcl_buffer_share(params%nparts, qsys%to_char(), job_memory_mb, alloc)
    end function ptcl_buffer_budget

    ! the particle buffer's budget in bytes of one process of a run of nparts parts: a part of a planned layout has
    ! its lane's host share (alloc); a part of a queue that grants each task its own memory (job_memory_mb, MiB, on a
    ! backend other than the local one) half of it; otherwise the node's physical memory over twice the processes it
    ! runs (the parts and their master, or one process in shared memory)
    integer(int64) function ptcl_buffer_share( nparts, qsys_name, job_memory_mb, alloc ) result( budget )
        use simple_qsys_funs, only: qsys_local_base
        use simple_syslib,    only: get_node_mem_total_bytes
        integer,                            intent(in) :: nparts
        character(len=*),                   intent(in) :: qsys_name
        integer,                            intent(in) :: job_memory_mb
        class(allocation_record), optional, intent(in) :: alloc
        integer :: nprocs
        if( present(alloc) )then
            budget = alloc%host_bytes()
            return
        endif
        if( job_memory_mb > 0 .and. len_trim(qsys_name) > 0 )then
            if( .not. qsys_local_base(qsys_name) )then
                budget = int(job_memory_mb, int64) * 1024_int64**2 / 2_int64
                return
            endif
        endif
        nprocs = 1
        if( nparts > 1 ) nprocs = nparts + 1
        budget = max(0_int64, get_node_mem_total_bytes()) / int(2 * nprocs, int64)
    end function ptcl_buffer_share

end module simple_master_layout
