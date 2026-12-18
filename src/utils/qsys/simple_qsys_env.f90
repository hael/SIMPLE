!@descr: Queue-system execution environment with optional persistent worker dispatch or resident lanes
module simple_qsys_env
use simple_core_module_api
use simple_defs_environment
use simple_cmdline,                  only: cmdline
use simple_parameters,               only: parameters
use simple_persistent_worker_server, only: persistent_worker
use simple_qsys_base,                only: qsys_base
use simple_qsys_coarray,             only: qsys_coarray
use simple_qsys_ctrl,                only: qsys_ctrl
use simple_qsys_factory,             only: qsys_factory
use simple_qsys_funs,                only: qsys_watcher, qsys_cleanup
use simple_qsys_local,               only: qsys_local
use simple_qsys_lsf,                 only: qsys_lsf
use simple_qsys_persistent_worker,   only: qsys_persistent_worker
use simple_qsys_resident,            only: qsys_resident
use simple_qsys_lanes,               only: qsys_lanes
use simple_qsys_pbs,                 only: qsys_pbs
use simple_qsys_slurm,               only: qsys_slurm
use simple_qsys_sge,                 only: qsys_sge
use simple_string_utils,             only: log_item, lowercase
implicit none

public :: qsys_env
public :: forget_warmup_envs
public :: run_all_qsys_env_tests
public :: register_warmup_env, unregister_warmup_env, is_warmup_owner, n_warmup_envs
private
#include "simple_local_flags.inc"

type :: qsys_env
    ! --- public state (read directly by callers) ---
    integer,             allocatable, public  :: parts(:,:)    ! particle ranges [ipart, start/end]
    type(qsys_ctrl),     public               :: qscripts      ! script controller for the dispatch path
    type(chash),         public               :: qdescr        ! key/value queue-job description
    ! --- private implementation details ---
    type(qsys_ctrl),     private              :: base_qscripts ! script controller for the base/worker-launch path
    type(qsys_resident), allocatable, private :: pool          ! the resident lanes, while a run uses them
    type(qsys_lanes),    allocatable, private :: even          ! the command line's layout of the lanes, without a planner's
    character(len=:),    allocatable, private :: pool_settings ! the pool's launch settings: per lane threads, cores and kind
    character(len=:),    allocatable, private :: lane_kind     ! the lanes' kind under the command line: 'gpu' (mlx=yes) or blank
    integer,             private              :: lane_nthr = 1 ! threads of a lane under the command line
    integer,             private              :: ncunits   = 1 ! computing units: the most lanes under the command line
    type(string),        private              :: simple_exec_bin           ! fully resolved path to submission executable
    type(qsys_factory),  private              :: qsys_fac_base             ! factory that owns base_qsys
    type(qsys_factory),  private              :: qsys_fac_dispatch         ! factory that owns dispatch_qsys
    class(qsys_base),    pointer, private     :: base_qsys     => null()   ! base backend (local/slurm/lsf/…)
    class(qsys_base),    pointer, private     :: dispatch_qsys => null()   ! dispatch backend (persistent_worker)
    integer,             private              :: nparts                    ! number of job partitions
    logical,             private              :: existence       = .false. ! .true. after new(); .false. after kill()
    logical,             private              :: worker_priority = .false. ! .true. if tasks should be prioritised when dispatching to workers
    logical,             private              :: l_resident      = .false. ! the parts run on resident lanes (the local queue)
  contains
    procedure :: new
    procedure :: exists
    procedure :: gen_script
    procedure :: gen_scripts_and_schedule_jobs
    procedure :: exec_simple_prg_in_queue
    procedure :: exec_simple_prg_in_queue_async
    procedure :: exec_simple_prgs_in_queue_async
    procedure :: start_persistent_workers
    procedure, private :: start_resident_pool
    procedure, private :: command_lanes
    procedure, private, nopass :: lane_launch_settings
    procedure :: service_persistent_worker_warmup
    procedure :: get_persistent_worker_server_address
    procedure :: get_persistent_worker_nthr
    procedure :: get_n_active_persistent_workers
    procedure :: get_exec_bin
    procedure :: get_qsys
    procedure :: get_navail_computing_units
    procedure :: kill
end type qsys_env

! Persistent-worker warm-up: the live environments that started or reused the worker server,
! oldest first. The oldest services the callback (active_persistent_worker_env), so a
! shorter-lived reuser never takes it from a longer-lived one, and killing the owner hands it
! to the next live registrant instead of leaving the server without one.
type :: qsys_env_ref
    type(qsys_env), pointer :: p => null()
end type qsys_env_ref
type(qsys_env_ref), allocatable, save :: warmup_envs(:)
type(qsys_env),     pointer, save     :: active_persistent_worker_env => null()

interface
    ! white-box tests (submodule simple_qsys_env_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_qsys_env_tests()
    end subroutine run_all_qsys_env_tests
end interface

contains

    ! Build queue description from runtime parameters and environment variables.
    ! Falls back to shell environment variables (SIMPLE_PATH, SIMPLE_QSYS, …)
    ! when the corresponding parameter fields are empty.
    subroutine init_qdescr_from_runtime( qdescr, params, qsys_name, qsys_partition )
        type(chash),             intent(inout) :: qdescr         ! populated with scheduler metadata on return
        class(parameters),       intent(in)    :: params         ! run-time parameter set
        class(string), optional, intent(in)    :: qsys_name      ! explicit scheduler name; overrides params and environment
        class(string), optional, intent(in)    :: qsys_partition ! explicit partition; overrides environment
        type(string) :: env_var, qsys_name_here, job_name
        integer      :: iostat
        ! Resolve SIMPLE installation path – mandatory.
        call qdescr%set('simple_path', simple_getenv('SIMPLE_PATH', iostat))
        if( iostat /= 0 ) THROW_HARD('SIMPLE_PATH is not defined in your environment; qsys_env::init_qdescr_from_runtime')
        ! Resolve scheduler name: argument > params%qsys_name > SIMPLE_QSYS env var.
        if( present(qsys_name) ) then
            qsys_name_here = qsys_name
        else
            qsys_name_here = string(trim(params%qsys_name))
            if( qsys_name_here%strlen_trim() == 0 ) then
                env_var = simple_getenv('SIMPLE_QSYS', iostat)
                if( iostat /= 0 ) THROW_HARD('SIMPLE_QSYS is not defined in your environment; qsys_env::init_qdescr_from_runtime')
                qsys_name_here = env_var
            end if
        end if
        call qdescr%set('qsys_name', qsys_name_here)
        ! User e-mail falls back to a placeholder when not configured.
        env_var = simple_getenv('SIMPLE_EMAIL', iostat, silent=.true.)
        if( iostat /= 0 ) env_var = 'my.name@uni.edu'
        call qdescr%set('user_email', env_var)
        call qdescr%set('time_per_image', string(TIME_PER_IMAGE_DEFAULT))
        call qdescr%set('walltime', string(params%walltime))
        ! Partition: argument > SIMPLE_QSYS_PARTITION env var; omitted when neither is set.
        if( present(qsys_partition) ) then
            call qdescr%set('qsys_partition', qsys_partition)
        else
            env_var = simple_getenv('SIMPLE_QSYS_PARTITION', iostat, silent=.true.)
            if( iostat == 0 ) call qdescr%set('qsys_partition', env_var)
        end if
        job_name = 'simple_'//params%prg%to_char()
        call qdescr%set('job_name', job_name)
        call qdescr%set('job_memory_per_task', string(JOB_MEMORY_PER_TASK_DEFAULT))
        call job_name%kill
        call qsys_name_here%kill
        call env_var%kill
    end subroutine init_qdescr_from_runtime

    ! Initialize qsys environment state, script controllers, and optional worker backend.
    ! A cluster queue name ending in '_worker' (e.g. 'slurm_worker') activates the TCP persistent-worker dispatch
    ! path; 'local' runs the parts on resident lanes started with the first parts, unless only scripts are written;
    ! all other names use the standard backend directly.
    subroutine new( self, params, nparts, stream, numlen, nptcls, exec_bin, qsys_name, qsys_nthr, qsys_partition, l_active )
        use simple_sp_project, only: sp_project
        class(qsys_env), target,   intent(inout) :: self
        class(parameters),         intent(in)    :: params         ! run-time parameter set
        integer,                   intent(in)    :: nparts         ! number of parallel job partitions
        logical,         optional, intent(in)    :: stream         ! .true. for streaming / continuous mode
        integer,         optional, intent(in)    :: numlen         ! zero-padding width for script numbering
        integer,         optional, intent(in)    :: nptcls         ! override params%nptcls particle count
        integer,         optional, intent(in)    :: qsys_nthr      ! override per-job thread count
        class(string),   optional, intent(in)    :: exec_bin       ! override default submission executable
        class(string),   optional, intent(in)    :: qsys_name      ! override scheduler name from params/env
        class(string),   optional, intent(in)    :: qsys_partition ! override scheduler partition from params/env
        logical,         optional, intent(in)    :: l_active(:)    ! split_mode='even': balance the particles that do work
        integer, parameter :: MAXENVKEYS = 30
        type(ori)             :: compenv_o
        type(sp_project)      :: spproj
        type(string)          :: qsnam, qsnam_requested, tpi, hrs_str, mins_str, secs_str, runtime_simple_path
        integer               :: nthr_workers, n_workers, iostat
        character(len=STDLEN) :: default_time_env
        integer               :: partsz, hrs, mins, secs, nptcls_here, envlen
        real                  :: rtpi, tot_time_sec
        logical               :: sstream
        call self%kill
        sstream = .false.
        if( present(stream) ) sstream = stream
        self%nparts    = nparts
        self%ncunits   = params%ncunits
        self%lane_nthr = max(1, params%nthr)
        ! the command line's lanes run their parts as described: a GPU lane under mlx=yes, untyped otherwise
        self%lane_kind = ''
        if( trim(params%mlx) == 'yes' ) self%lane_kind = 'gpu'
        nptcls_here = params%nptcls
        if( present(nptcls) ) nptcls_here = nptcls
        select case(trim(params%split_mode))
            case('even')
                if( present(l_active) )then
                    if( size(l_active) /= nptcls_here ) THROW_HARD('active-particle mask does not match the particle count; new')
                    self%parts = split_nobjs_active(l_active, self%nparts, szmax=partsz)
                    partsz     = max(1, partsz)
                else
                    self%parts = split_nobjs_even(nptcls_here, self%nparts)
                    partsz     = max(1, self%parts(1,2) - self%parts(1,1) + 1)
                endif
            case('singles')
                allocate(self%parts(nptcls_here,2))
                self%parts(:,:) = 1
                partsz          = 1
            case('stream')
                self%nparts = params%ncunits
                allocate(self%parts(nptcls_here,2)) ! unused
                self%parts(:,:) = 1 ! unused
                partsz          = 1 ! unused
            case DEFAULT
                THROW_HARD('split_mode: '//trim(params%split_mode)//' is unsupported; new')
        end select
        ! Retrieve queue metadata from project compenv when available, otherwise
        ! synthesize it directly from runtime parameters and shell environment.
        call self%qdescr%new(MAXENVKEYS)
        if( params%projfile /= '' ) then
            call spproj%read_segment('compenv', params%projfile)
            call spproj%compenv%get_ori(1, compenv_o)
            self%qdescr = compenv_o%ori2chash()
            runtime_simple_path = simple_getenv('SIMPLE_PATH', iostat)
            if( iostat /= 0 ) THROW_HARD('SIMPLE_PATH is not defined in your environment; qsys_env::new')
            call self%qdescr%set('simple_path', runtime_simple_path)
        else
            call init_qdescr_from_runtime(self%qdescr, params, qsys_name, qsys_partition)
        end if
        ! set worker priority
        if( params%worker_priority == 'high' ) then
            self%worker_priority = .true.
        end if
        ! Derive per-job runtime budget.
        call get_environment_variable(SIMPLE_DEFAULT_PARTITION_TIME, default_time_env, envlen)
        if( envlen > 0 .and. trim(default_time_env) .eq. 'true' ) then
            if( self%qdescr%isthere('job_time') ) then
                call self%qdescr%delete('job_time')
            end if
        else if( self%qdescr%isthere('time_per_image') ) then
            tpi          = self%qdescr%get('time_per_image')
            rtpi         = str2real(tpi)
            tot_time_sec = rtpi*real(partsz)
            if( self%qdescr%isthere('walltime') ) then
                tot_time_sec = min(tot_time_sec, str2real(self%qdescr%get('walltime')))
            else
                tot_time_sec = min(tot_time_sec, real(WALLTIME_DEFAULT))
            end if
            tot_time_sec = min(tot_time_sec, real(params%walltime)) ! command line override
            hrs          = int(tot_time_sec/3600.)
            hrs_str      = int2str(hrs)
            mins         = int((tot_time_sec - 3600.*real(hrs))/60.)
            mins_str     = int2str(mins)
            secs         = int(tot_time_sec - 3600.*real(hrs) - 60.*real(mins))
            secs_str     = int2str(secs)
            call self%qdescr%set('job_time', '0-'//hrs_str%to_char()//':'//mins_str%to_char()//':'//secs_str%to_char())
        end if

        if( present(exec_bin) ) then
            self%simple_exec_bin = filepath(self%qdescr%get('simple_path'),string('bin'),exec_bin)
        else
            self%simple_exec_bin = filepath(self%qdescr%get('simple_path'),string('bin'),string('simple_private_exec'))
        end if
        if( present(qsys_nthr) ) then
            call self%qdescr%set('job_cpus_per_task', int2str(qsys_nthr)) ! overrides env file and params
        else
            call self%qdescr%set('job_cpus_per_task', int2str(params%nthr)) ! overrides env file
        end if
        if( present(qsys_partition) ) call self%qdescr%set('qsys_partition', qsys_partition) ! overrides env file and params
        call self%qdescr%set('job_nparts', int2str(params%nparts)) ! overrides env file
        if( present(qsys_name) ) call self%qdescr%set('qsys_name', qsys_name)
        qsnam = self%qdescr%get('qsys_name')
        if( qsnam%strlen_trim() == 0 )then
            qsnam = string(trim(params%qsys_name))
            if( qsnam%strlen_trim() == 0 )then
                qsnam = simple_getenv('SIMPLE_QSYS', iostat)
                if( iostat /= 0 ) THROW_HARD('SIMPLE_QSYS is not defined in your environment; qsys_env::new')
            endif
            call self%qdescr%set('qsys_name', qsnam)
        endif
        qsnam_requested = qsnam
        call validate_requested_qsys(qsnam)
        ! the local queue runs its parts on resident lanes, script generation none; the persistent workers serve the
        ! cluster queues
        if( qsnam == 'local_worker' ) THROW_HARD('qsys_name=local_worker is not supported; use qsys_name=local')
        self%l_resident = qsnam == 'local' .and. trim(params%script) /= 'yes'
        ! lanes on this node whose threads neither the command line nor the caller gives: its cores divided evenly
        if( self%l_resident .and. params%l_nthr_absent .and. .not. present(qsys_nthr) )then
            self%lane_nthr = divided_cores(params%ncpus, self%command_lanes())
        endif
        ! a planned layout knows one node only
        if( params%nparts == 0 .and. qsnam%to_char() /= 'local' ) THROW_HARD('nparts=0 plans a layout on the local backend only')
        ! The '_worker' suffix on a cluster qsys name (e.g. 'slurm_worker')
        ! opts into the TCP persistent-worker backend.  Strip the suffix so the
        ! underlying qsys factory still resolves the base scheduler (local, slurm, …).
        if( qsnam%has_substr(string('_worker')) ) then
            qsnam = qsnam%substr_remove(string('_worker'))
            if( params%script == 'yes')then
                ! no excution => drop '_worker' and use standard path
                call standard_exec_path
            else
                ! Resolve worker concurrency: explicit params override ncunits; qsys_nthr overrides params%nthr.
                nthr_workers = params%nthr
                n_workers    = max(1, params%ncunits)
                if( params%workers > 0     ) n_workers    = params%workers
                if( params%worker_nthr > 0 ) nthr_workers = params%worker_nthr
                if( present(qsys_nthr)     ) nthr_workers = qsys_nthr
                call self%qdescr%set('job_cpus_per_task', int2str(nthr_workers)) ! workers use the main thread count for their own per-task CPU allocation; nthr_workers is only for the worker server
                ! Build two separate backends: base backend launches workers via the underlying scheduler;
                ! dispatch backend routes tasks to the running TCP worker pool.
                call self%qsys_fac_base%new(qsnam, self%base_qsys)
                call self%qsys_fac_dispatch%new(string('persistent_worker'), self%dispatch_qsys)
                ! qscripts dispatches through the TCP worker path.
                ! Client-only worker_server users do not own listener state and
                ! therefore must not service warmup callbacks locally.
                if( params%worker_server%strlen() > 0 ) then
                    call self%qscripts%new(self%simple_exec_bin, self%dispatch_qsys, self%parts,&
                        &[1, self%nparts], params%ncunits, sstream, numlen, nthr_worker=nthr_workers, &
                        worker_priority=self%worker_priority)
                else
                    call self%qscripts%new(self%simple_exec_bin, self%dispatch_qsys, self%parts,&
                        &[1, self%nparts], params%ncunits, sstream, numlen, nthr_worker=nthr_workers, &
                        worker_priority=self%worker_priority, warmup_callback=persistent_worker_warmup_callback)
                end if
                call diagnose_parallelism(params, qsnam_requested, qsnam, self%nparts, params%ncunits, &
                    &nthr_workers, n_workers, nthr_workers, .true.)
                ! base_qscripts submits directly via the base scheduler (used to launch worker processes).
                call self%base_qscripts%new(self%simple_exec_bin, self%base_qsys, self%parts,&
                    &[1, self%nparts], params%ncunits, sstream, numlen)
                ! Reuse a live server when configuration is compatible; otherwise start a fresh one.
                if( associated(persistent_worker%server) ) then
                    if( .not. persistent_worker%server%is_running()      ) THROW_HARD('cannot reuse existing worker server that is not running;')
                    if( persistent_worker%launch_backend /= qsnam        ) THROW_HARD('cannot reuse existing worker server with different backend; kill the server or use a persistent qsys name')
                    call check_worker_claim
                    !    if( n_workers > persistent_worker%n_workers          ) THROW_HARD('cannot reuse existing worker server with lower n_workers than requested;')
                    ! a streaming queue turns the server's warm-up cooldown on; none turns it off
                    ! (the sieve's queue reuses the server a streaming stage started)
                    if( sstream ) call persistent_worker%server%set_warmup_cooldown_enabled(.true.)
                    call register_warmup_env(self)
                else
                    persistent_worker%launch_backend  = qsnam
                    persistent_worker%n_workers       = n_workers
                    ! the workers' threads: those this process starts its workers with, or, for a client
                    ! of another process's server, that server's when given
                    if( params%worker_server%strlen() > 0 )then
                        persistent_worker%nthr_per_worker = params%worker_server_nthr
                        call check_worker_claim
                    else
                        persistent_worker%nthr_per_worker = nthr_workers
                    endif
                    allocate(persistent_worker%server)
                    call register_warmup_env(self, owner=.true.)
                    if( params%worker_server%strlen() > 0 ) then
                        call persistent_worker%server%new(persistent_worker%n_workers, nthr_workers, &
                            client_only=params%worker_server, enable_warmup_cooldown=sstream)
                    else
                        call persistent_worker%server%new(persistent_worker%n_workers, persistent_worker%nthr_per_worker, &
                            enable_warmup_cooldown=sstream)
                        call self%start_persistent_workers()
                    end if
                end if
            end if
        else
            call standard_exec_path
        end if
        ! Release temporary strings and project objects.
        call qsnam%kill
        call qsnam_requested%kill
        if( params%projfile /= '' ) call compenv_o%kill
        call spproj%kill
        self%existence = .true.
    contains

        ! A task is served only by a worker with as many free threads as it claims (qscripts'
        ! nthr_worker, per queue), so a queue claiming more than a worker has would never run. A
        ! client of a server of unknown size (worker_server_nthr not given) is not checked.
        subroutine check_worker_claim
            if( persistent_worker%nthr_per_worker <= 0 ) return
            if( nthr_workers > persistent_worker%nthr_per_worker ) THROW_HARD('worker threads requested exceed the worker server threads per worker;')
        end subroutine check_worker_claim

        ! Standard path: a single backend handles both script generation and dispatch.
        subroutine standard_exec_path
            integer :: job_threads
            call self%qsys_fac_base%new(qsnam, self%base_qsys)
            call self%qsys_fac_dispatch%new(qsnam, self%dispatch_qsys)
            call self%qscripts%new(self%simple_exec_bin, self%dispatch_qsys, self%parts,&
                &[1, self%nparts], params%ncunits, sstream, numlen)
            job_threads = str2int(self%qdescr%get('job_cpus_per_task'))
            ! a resident lane runs its own threads, whatever the job describes
            if( self%l_resident ) job_threads = self%lane_nthr
            call diagnose_parallelism(params, qsnam_requested, qsnam, self%nparts, params%ncunits, job_threads, 0, 0, .false.)
        end subroutine standard_exec_path

        subroutine validate_requested_qsys( qsys_name_here )
            class(string), intent(in) :: qsys_name_here
#ifndef USE_COARRAYS
            if( trim(qsys_name_here%to_char()) == 'coarray' )then
                THROW_HARD('qsys=coarray requires a USE_COARRAYS build')
            endif
#endif
        end subroutine validate_requested_qsys

    end subroutine new

    ! Callback invoked by qsys_ctrl when the worker server requests warm-up.
    subroutine persistent_worker_warmup_callback( worker_ids, n_worker_ids )
        integer, intent(in) :: worker_ids(:)
        integer, intent(in) :: n_worker_ids
        if( n_worker_ids < 1 ) return
        if( .not. associated(active_persistent_worker_env) ) return
        write(logfhandle,'(A,I0)') '>>> QSYS_ENV persistent-worker warmup requested workers=', n_worker_ids
        call active_persistent_worker_env%start_persistent_workers(worker_ids=worker_ids(1:n_worker_ids))
    end subroutine persistent_worker_warmup_callback

    ! Claim and service warm-up requests from a locally owned persistent-worker listener.
    ! No-op for client-only worker_server users.
    subroutine service_persistent_worker_warmup( self )
        class(qsys_env), intent(inout) :: self
        integer, allocatable :: worker_ids(:)
        integer :: n_worker_ids
        if( .not. associated(persistent_worker%server) ) return
        if( .not. persistent_worker%server%is_running() ) return
        call persistent_worker%server%claim_warmup_worker_ids(worker_ids, n_worker_ids)
        if( n_worker_ids > 0 ) then
            write(logfhandle,'(A,I0)') '>>> QSYS_ENV servicing persistent-worker warmup workers=', n_worker_ids
            call self%start_persistent_workers(worker_ids=worker_ids(1:n_worker_ids))
        end if
        if( allocated(worker_ids) ) deallocate(worker_ids)
    end subroutine service_persistent_worker_warmup

    subroutine diagnose_parallelism(params, qsys_requested, qsys_backend, nparts_run, dispatch_slots, cpus_per_task, &
        &worker_slots, worker_threads, worker_backend)
        class(parameters), intent(in) :: params
        class(string),     intent(in) :: qsys_requested, qsys_backend
        integer,           intent(in) :: nparts_run, dispatch_slots, cpus_per_task
        integer,           intent(in) :: worker_slots, worker_threads
        logical,           intent(in) :: worker_backend
        integer :: host_threads, effective_slots, effective_cpus_per_task, requested_threads, recommended_slots
        logical :: is_local_backend, is_calc_pspec, should_log
        host_threads = 0
        !$ host_threads = omp_get_num_procs()
        is_local_backend = trim(qsys_backend%to_char()) == 'local'
        is_calc_pspec    = trim(params%prg%to_char())  == 'calc_pspec'
        if( worker_backend )then
            effective_slots         = max(1, worker_slots)
            effective_cpus_per_task = max(1, worker_threads)
        else
            effective_slots         = min(max(1, dispatch_slots), max(1, nparts_run))
            effective_cpus_per_task = max(1, cpus_per_task)
        endif
        requested_threads = effective_slots * effective_cpus_per_task
        should_log = is_calc_pspec .or. (is_local_backend .and. host_threads > 0 .and. requested_threads > host_threads)
        if( .not.should_log ) return
        write(logfhandle,'(A)')     '>>> QSYS PARALLELISM DIAGNOSTIC'
        write(logfhandle,'(A,A)')   '>>> qsys requested name                 : ', qsys_requested%to_char()
        write(logfhandle,'(A,A)')   '>>> qsys base backend                   : ', qsys_backend%to_char()
        write(logfhandle,'(A,I0)')  '>>> job partitions (nparts)             : ', nparts_run
        write(logfhandle,'(A,I0)')  '>>> dispatch slots (ncunits)            : ', max(1, dispatch_slots)
        if( worker_backend )then
            write(logfhandle,'(A,I0)')  '>>> worker processes                    : ', effective_slots
            write(logfhandle,'(A,I0)')  '>>> threads per worker                  : ', effective_cpus_per_task
        else
            write(logfhandle,'(A,I0)')  '>>> max concurrent jobs                 : ', effective_slots
            write(logfhandle,'(A,I0)')  '>>> threads per job                     : ', effective_cpus_per_task
        endif
        write(logfhandle,'(A,I0)')  '>>> effective thread-slot demand        : ', requested_threads
        if( is_local_backend .and. host_threads > 0 )then
            write(logfhandle,'(A,I0)') '>>> OpenMP detected processors          : ', host_threads
        else if( is_local_backend )then
            write(logfhandle,'(A)')    '>>> OpenMP detected processors          : unavailable'
        else
            write(logfhandle,'(A)')    '>>> scheduler note                      : non-local backend; CPU availability is scheduler controlled'
        endif
        if( is_local_backend .and. host_threads > 0 .and. requested_threads > host_threads )then
            recommended_slots = max(1, host_threads / effective_cpus_per_task)
            if( worker_backend )then
                write(logfhandle,'(A)')    '>>> WARNING: local worker oversubscription risk; workers * worker_nthr exceeds detected processors'
                write(logfhandle,'(A,I0)') '>>> suggested workers at current worker_nthr: ', recommended_slots
            else
                write(logfhandle,'(A)')    '>>> WARNING: local qsys oversubscription risk; ncunits * nthr exceeds detected processors'
                write(logfhandle,'(A,I0)') '>>> suggested ncunits at current nthr       : ', recommended_slots
            endif
        endif
    end subroutine diagnose_parallelism

    ! Return .true. when the environment has been initialized.
    function exists( self ) result( is )
        class(qsys_env) :: self
        logical         :: is
        is = self%existence
    end function exists

    ! Generate a single submission script.
    subroutine gen_script( self, cline, script_name, prg_output )
        use simple_cmdline, only: cmdline
        class(string), intent(in) :: script_name, prg_output
        class(qsys_env) :: self
        class(cmdline)  :: cline
        call self%qscripts%generate_script(cline, self%qdescr, script_name, prg_output)
    end subroutine gen_script

    ! Generate scripts and schedule standard or array jobs.
    subroutine gen_scripts_and_schedule_jobs( self, job_descr, part_params, algnfbody, array, extra_params )
        class(qsys_env) :: self
        class(chash)    :: job_descr
        class(chash), optional :: part_params(self%nparts)
        type(parameters), optional, intent(in) :: extra_params
        class(string),    optional    :: algnfbody
        logical,          optional    :: array
        character(len=:), allocatable :: failure
        logical :: aarray, l_ok
        aarray = .false.
        if( present(array) ) aarray = array
        ! we only support array execution by SLURM and distributed local shared-memory
        select type(pbase_qsys => self%base_qsys)
            class is(qsys_local)
                aarray = .false.
            class is(qsys_slurm)
                ! keep aarray value
            class is(qsys_lsf)
                aarray = .false.
            class is(qsys_sge)
                aarray = .false.
            class is(qsys_pbs)
                aarray = .false.
            class is(qsys_persistent_worker)
                aarray = .false.
            class is(qsys_coarray)
                aarray = .false.
        end select
        if( present(extra_params) ) then
            call qsys_cleanup(extra_params)
        end if
        if( self%l_resident )then
            ! the parts go down the lanes' pipes and their DONE frames complete them; the lanes start with the
            ! environment's first parts and serve its later passes
            call self%start_resident_pool()
            call self%qscripts%schedule_resident(self%pool, job_descr, l_ok, failure, outfile_body=algnfbody,&
                &part_params=part_params)
            if( .not. l_ok ) THROW_HARD(failure)
            return
        endif
        if( aarray ) then
            call self%qscripts%generate_array_script(job_descr, string(MRC_EXT), self%qdescr, outfile_body=algnfbody, part_params=part_params)
            call self%qscripts%schedule_array_jobs
        else
            call self%qscripts%prep_part_jobs(job_descr, string(MRC_EXT), self%qdescr, outfile_body=algnfbody, part_params=part_params, extra_params=extra_params)
            call self%qscripts%schedule_jobs
        end if
    end subroutine gen_scripts_and_schedule_jobs

    ! Generate and submit a single script, then block until its finish indicator file appears.
    subroutine exec_simple_prg_in_queue( self, cline, finish_indicator )
        use simple_cmdline, only: cmdline
        class(qsys_env), intent(inout) :: self
        class(cmdline),  intent(inout) :: cline
        class(string),   intent(in)    :: finish_indicator ! path of the completion sentinel file
        character(len=*), parameter :: SCRIPT_NAME = 'simple_script_single'
        type(chash) :: job_descr
        call del_file(finish_indicator)
        call cline%gen_job_descr(job_descr)
        call self%qscripts%generate_script(job_descr, self%qdescr, self%simple_exec_bin, string(SCRIPT_NAME))
        call wait_for_closure(string(SCRIPT_NAME))
        call self%qscripts%submit_script(string(SCRIPT_NAME))
        call qsys_watcher(finish_indicator)
        call del_file(finish_indicator)
        call job_descr%kill
    end subroutine exec_simple_prg_in_queue

    ! Generate and submit one script without blocking; caller is responsible for monitoring.
    ! When base=.true. the script is routed through base_qscripts (the underlying
    ! scheduler) rather than through the dispatch (TCP worker) path. When
    ! exit_code_fname is present the script writes the program's exit status there.
    subroutine exec_simple_prg_in_queue_async( self, cline, script_name, outfile, exec_bin, base, exit_code_fname )
        use simple_cmdline, only: cmdline
        class(qsys_env),         intent(inout) :: self
        class(cmdline),          intent(in)    :: cline           ! command-line parameters for the job
        class(string),           intent(in)    :: script_name     ! path of the script to generate and submit
        class(string),           intent(in)    :: outfile         ! stdout/stderr log path for the job
        class(string), optional, intent(in)    :: exec_bin        ! override submission executable
        logical,       optional, intent(in)    :: base            ! .true. to route via base (not dispatch) controller
        class(string), optional, intent(in)    :: exit_code_fname ! write the program's exit status here
        type(chash) :: job_descr
        logical     :: l_base
        l_base = .false.
        if( present(base) ) l_base = base
        call cline%gen_job_descr(job_descr)
        if( present(exec_bin) ) then
            if( l_base ) then
                call self%base_qscripts%generate_script(job_descr, self%qdescr, exec_bin, script_name, outfile=outfile,&
                    &exit_code_fname=exit_code_fname)
            else
                call self%qscripts%generate_script(job_descr, self%qdescr, exec_bin, script_name, outfile=outfile,&
                    &exit_code_fname=exit_code_fname)
            end if
        else
            if( l_base ) then
                call self%base_qscripts%generate_script(job_descr, self%qdescr, self%simple_exec_bin, script_name,&
                    &outfile=outfile, exit_code_fname=exit_code_fname)
            else
                call self%qscripts%generate_script(job_descr, self%qdescr, self%simple_exec_bin, script_name,&
                    &outfile=outfile, exit_code_fname=exit_code_fname)
            end if
        end if
        call wait_for_closure(script_name)
        if( l_base ) then
            call self%base_qscripts%submit_script(script_name)
        else
            call self%qscripts%submit_script(script_name)
        end if
        call job_descr%kill
    end subroutine exec_simple_prg_in_queue_async

    ! Generate and submit multiple scripts as a single batch without blocking.
    ! When base=.true. all scripts are routed through base_qscripts.
    subroutine exec_simple_prgs_in_queue_async( self, clines, script_name, outfile, exec_bins, base, exit_code_fname )
        use simple_cmdline, only: cmdline
        class(qsys_env),            intent(inout) :: self
        type(cmdline), allocatable, intent(in)    :: clines(:)       ! one command line per job
        class(string),              intent(in)    :: script_name     ! shared script path prefix
        class(string),              intent(in)    :: outfile         ! shared stdout/stderr log path
        class(string), optional,    intent(in)    :: exec_bins(:)    ! per-job executable overrides
        logical,       optional,    intent(in)    :: base            ! .true. to route via base controller
        class(string), optional,    intent(in)    :: exit_code_fname ! write the status of the failed or last job here
        type(chash), allocatable :: jobs_descr(:)
        integer :: i, njobs
        logical :: l_base
        njobs = size(clines)
        l_base = .false.
        if( present(base) ) l_base = base
        allocate(jobs_descr(njobs))
        do i = 1, njobs
            call clines(i)%gen_job_descr(jobs_descr(i))
        end do
        if( l_base ) then
            call self%base_qscripts%generate_script(jobs_descr, self%qdescr, self%simple_exec_bin, script_name, outfile,&
                &exec_bins=exec_bins, exit_code_fname=exit_code_fname)
        else
            call self%qscripts%generate_script(jobs_descr, self%qdescr, self%simple_exec_bin, script_name, outfile,&
                &exec_bins=exec_bins, exit_code_fname=exit_code_fname)
        end if
        call wait_for_closure(script_name)
        if( l_base ) then
            call self%base_qscripts%submit_script(script_name)
        else
            call self%qscripts%submit_script(script_name)
        end if
        do i = 1, njobs
            call jobs_descr(i)%kill
        end do
        deallocate(jobs_descr)
    end subroutine exec_simple_prgs_in_queue_async

    ! Submit one simple_persistent_worker process per slot through the base scheduler.
    ! Each worker is given the server host/port at launch so it can connect back.
    ! Scripts and logs are placed under WORKER_DIR for easy monitoring.
    subroutine start_persistent_workers( self, worker_ids )
        class(qsys_env),   intent(inout) :: self
        integer, optional, intent(in)    :: worker_ids(:)
        integer, allocatable :: launch_ids(:)
        type(cmdline) :: cline
        type(string)  :: script_name, outfile, executable, host_ips
        integer       :: iworker, ireq, nlaunch, nthr, port
        if( .not. associated(persistent_worker%server) ) THROW_HARD('cannot start persistent workers without an allocated server;')
        ! Cache server properties so each worker script can connect back.
        nthr     = persistent_worker%nthr_per_worker
        port     = persistent_worker%server%get_port()
        host_ips = persistent_worker%server%get_host_ips()
        if( present(worker_ids) ) then
            nlaunch = size(worker_ids)
            allocate(launch_ids(nlaunch))
            launch_ids = worker_ids
        else
            nlaunch = persistent_worker%n_workers
            allocate(launch_ids(nlaunch))
            do ireq = 1, nlaunch
                launch_ids(ireq) = ireq
            end do
        end if
        call persistent_worker%server%mark_worker_slots_launch_pending(launch_ids)
        write(*,*) 'STARTING # WORKERS: ', nlaunch
        ! Ensure per-worker output directories exist before submitting scripts.
        call simple_mkdir(WORKER_DIR)
        call simple_mkdir(WORKER_DIR//STDERROUT_DIR)
        executable = 'simple_persistent_worker'
        ! Common connection parameters shared by every worker script.
        call cline%set('nthr',   int2str(nthr))
        call cline%set('port',   int2str(port))
        call cline%set('server', host_ips%to_char())
        ! Submit one script per worker slot via the base (non-dispatch) controller.
        do ireq = 1, nlaunch
            iworker = launch_ids(ireq)
            call cline%set('worker_id', int2str(iworker))
            script_name = WORKER_DIR//WORKER_SCRIPT_PREFIX//int2str_pad(iworker, 4)//SCRIPT_EXT
            outfile     = WORKER_DIR//STDERROUT_DIR//int2str_pad(iworker, 4)//LOG_EXT
            call self%exec_simple_prg_in_queue_async(cline, script_name, outfile, executable, base=.true.)
        end do
        deallocate(launch_ids)
        call cline%kill
    end subroutine start_persistent_workers

    ! the lanes the command line asks for: as many as its parts run at once
    integer function command_lanes( self )
        class(qsys_env), intent(in) :: self
        command_lanes = max(1, min(self%ncunits, self%nparts))
    end function command_lanes

    ! a lane's threads where none are given: this node's cores under the cap ncpus divided evenly over nlanes lanes
    integer function divided_cores( ncpus, nlanes )
        use simple_map_reduce, only: capped_cores, even_team
        integer, intent(in) :: ncpus, nlanes
        integer :: ncores
        ncores = 1
        !$ ncores = omp_get_num_procs()
        divided_cores = even_team(capped_cores(ncores, ncpus), nlanes)
    end function divided_cores

    ! Starts the resident lanes of a run on the local queue, from the planner's lanes when it set them,
    ! otherwise as many lanes as the command line's parts run at once, of nthr threads where it gives them and of
    ! the node's cores divided evenly otherwise, on the route of mlx; every lane unmasked, its threads spread by the
    ! operating system. A pool whose launch settings (lanes, threads, kinds) are those asked for is kept.
    subroutine start_resident_pool( self )
        class(qsys_env), intent(inout) :: self
        type(qsys_lanes), pointer :: planned
        if( .not. self%l_resident ) return
        planned => self%qscripts%planned_lanes()
        if( associated(planned) )then
            call launch(planned)
        else
            if( .not. allocated(self%even) ) allocate(self%even)
            call self%even%new_even(self%command_lanes(), self%lane_nthr, self%lane_kind)
            call launch(self%even)
        endif

    contains

        subroutine launch( lanes )
            class(qsys_lanes), intent(in) :: lanes
            type(string),     allocatable :: kinds(:)
            integer,          allocatable :: lane_nthr(:)
            character(len=:), allocatable :: settings, kind_note, threads_note, binding
            type(string) :: argv(1)
            logical      :: ok
            integer      :: nlanes, ilane
            nlanes = lanes%lanes()
            if( nlanes < 1 ) THROW_HARD('a resident run needs at least one lane')
            call lane_launch_settings(lanes, lane_nthr, kinds, settings)
            if( allocated(self%pool) )then
                if( self%pool_settings == settings ) return
                call self%pool%kill
                deallocate(self%pool)
            endif
            binding = inherited_omp_binding()
            if( len(binding) > 0 ) write(logfhandle,'(A)') log_item('RESIDENT LANES', binding//' set: the lanes '//&
                &'start unmasked, so each binds its threads to the same first CPUs of the node; unset it for runs on lanes')
            argv(1) = self%simple_exec_bin
            allocate(self%pool)
            call self%pool%new(argv, nlanes, ok, lane_nthr=lane_nthr, lane_kinds=kinds)
            if( .not. ok ) THROW_HARD(self%pool%get_failure())
            self%pool_settings = settings
            kind_note = ''
            if( kinds(1)%strlen_trim() > 0 ) kind_note = ', '//kinds(1)%to_char()
            do ilane = 2, nlanes
                if( kinds(ilane)%to_char() /= kinds(1)%to_char() ) kind_note = ', lanes of more than one kind'
            enddo
            threads_note = int2str(lane_nthr(1))//' threads each'
            if( minval(lane_nthr) /= maxval(lane_nthr) )then
                threads_note = int2str(minval(lane_nthr))//' to '//int2str(maxval(lane_nthr))//' threads'
            endif
            write(logfhandle,'(A)') log_item('RESIDENT LANES', int2str(nlanes)//' started, '//threads_note//kind_note)
            call argv(1)%kill
        end subroutine launch

    end subroutine start_resident_pool

    ! what lanes start with: per lane its threads and its kind, and the line that tells two launches apart
    subroutine lane_launch_settings( lanes, lane_nthr, kinds, settings )
        class(qsys_lanes),             intent(in)  :: lanes
        integer,          allocatable, intent(out) :: lane_nthr(:)
        type(string),     allocatable, intent(out) :: kinds(:)
        character(len=:), allocatable, intent(out) :: settings
        character(len=:), allocatable :: label
        integer :: nlanes, ilane
        nlanes = lanes%lanes()
        allocate(kinds(nlanes), lane_nthr(nlanes))
        settings = ''
        do ilane = 1, nlanes
            lane_nthr(ilane) = lanes%lane_threads(ilane)
            ! a deferred-length function result does not reach the string type's assignment as character
            label        = lanes%lane_label(ilane)
            kinds(ilane) = label
            settings     = settings//int2str(lane_nthr(ilane))//'/'//label//';'
        enddo
    end subroutine lane_launch_settings

    ! the variables of the environment that bind OpenMP threads, blank when none binds: an unmasked lane under a
    ! binding puts its threads on the first places of the node, the places every other lane takes too
    function inherited_omp_binding() result( names )
        character(len=17), parameter   :: VARS(3) = [character(len=17) :: 'OMP_PROC_BIND', 'OMP_PLACES', 'GOMP_CPU_AFFINITY']
        character(len=:),  allocatable :: names
        character(len=64) :: val
        integer           :: i, length, status
        names = ''
        call get_environment_variable('OMP_PROC_BIND', val, length, status)
        if( status == 0 .and. lowercase(trim(adjustl(val))) == 'false' ) return
        do i = 1, size(VARS)
            call get_environment_variable(trim(VARS(i)), val, length, status)
            if( (status == 0 .or. status == -1) .and. length > 0 )then
                if( len(names) > 0 ) names = names//', '
                names = names//trim(VARS(i))
            endif
        end do
    end function inherited_omp_binding

    ! Return persistent worker server address as "host:port".
    ! Empty string is returned when no persistent worker server is allocated,
    ! not running, or has no usable host/port information yet.
    function get_persistent_worker_server_address( self ) result( server_address )
        class(qsys_env), intent(in) :: self
        type(string)          :: server_address
        type(string)          :: host_ips
        character(len=STDLEN) :: host_ips_char, first_host
        integer               :: comma_pos, port
        server_address = string('')
        if( .not. associated(persistent_worker%server) )  return
        if( .not. persistent_worker%server%is_running() ) return
        port = persistent_worker%server%get_port()
        if( port <= 0 ) return
        host_ips = persistent_worker%server%get_host_ips()
        if( .not. host_ips%is_allocated() ) return
        host_ips_char = trim(host_ips%to_char())
        comma_pos     = index(host_ips_char, ',')
        if( comma_pos > 1 ) then
            first_host = adjustl(host_ips_char(1:comma_pos-1))
        else
            first_host = adjustl(host_ips_char)
        end if
        if( len_trim(first_host) > 0 ) server_address = string(trim(first_host)//':'//int2str(port))
        call host_ips%kill()
    end function get_persistent_worker_server_address

    ! The threads per worker of the persistent worker server, this process's own or the one it is
    ! a client of (worker_server_nthr); 0 without a running server or when not given.
    integer function get_persistent_worker_nthr( self )
        class(qsys_env), intent(in) :: self
        get_persistent_worker_nthr = 0
        if( .not. associated(persistent_worker%server) )  return
        if( .not. persistent_worker%server%is_running() ) return
        get_persistent_worker_nthr = max(0, persistent_worker%nthr_per_worker)
    end function get_persistent_worker_nthr

    ! Return the number of currently connected/registered persistent workers.
    ! Returns 0 when no persistent worker server is allocated or not running.
    integer function get_n_active_persistent_workers( self )
        class(qsys_env), intent(in) :: self
        get_n_active_persistent_workers = 0
        if( .not. associated(persistent_worker%server) )  return
        if( .not. persistent_worker%server%is_running() ) return
        get_n_active_persistent_workers = persistent_worker%server%get_n_active_workers()
    end function get_n_active_persistent_workers

    ! Get fully resolved executable path used for generated scripts.
    function get_exec_bin( self ) result( exec_bin )
        class(qsys_env), intent(in) :: self
        type(string) :: exec_bin
        exec_bin = self%simple_exec_bin
    end function get_exec_bin

    ! Return canonical base qsys backend name.
    function get_qsys( self ) result( qsys )
        class(qsys_env), intent(in) :: self
        character(len=:), allocatable :: qsys
        select type(pbase_qsys => self%base_qsys)
            class is(qsys_local)
                qsys = 'local'
            class is(qsys_slurm)
                qsys = 'slurm'
            class is(qsys_lsf)
                qsys = 'lsf'
            class is(qsys_sge)
                qsys = 'sge'
            class is(qsys_pbs)
                qsys = 'pbs'
            class is(qsys_persistent_worker)
                qsys = 'persistent_worker'
            class is(qsys_coarray)
                qsys = 'coarray'
        end select
    end function get_qsys

    ! Report currently available computing units from scheduler controller.
    integer function get_navail_computing_units( self )
        class(qsys_env), intent(in) :: self
        get_navail_computing_units = self%qscripts%get_ncomputing_units_avail()
    end function get_navail_computing_units

    ! Release scripts/controllers and reset internal state.
    subroutine kill( self )
        class(qsys_env), target :: self
        if( allocated(self%pool) )then
            call self%pool%kill
            deallocate(self%pool)
        endif
        if( allocated(self%even) )then
            call self%even%kill
            deallocate(self%even)
        endif
        if( allocated(self%pool_settings) ) deallocate(self%pool_settings)
        if( self%existence ) then
            if( allocated(self%parts) ) deallocate(self%parts)
            call self%qscripts%kill
            call self%base_qscripts%kill
            call self%qdescr%kill
            call self%qsys_fac_base%kill
            call self%qsys_fac_dispatch%kill
            self%base_qsys => null()
            self%dispatch_qsys => null()
            self%existence = .false.
        end if
        call unregister_warmup_env(self)
    end subroutine kill

    ! Adds env to the warm-up registrants (once). It services the callback when it is the
    ! oldest live registrant, or at once with `owner` (the environment that starts the server).
    subroutine register_warmup_env( env, owner )
        class(qsys_env), target,   intent(inout) :: env
        logical,         optional, intent(in)    :: owner
        type(qsys_env_ref), allocatable :: tmp(:)
        logical :: l_owner
        integer :: i, n
        l_owner = .false.
        if( present(owner) ) l_owner = owner
        if( .not. allocated(warmup_envs) ) allocate(warmup_envs(0))
        n = size(warmup_envs)
        do i = 1,n
            if( associated(warmup_envs(i)%p, env) )then
                if( l_owner ) active_persistent_worker_env => warmup_envs(i)%p
                return
            endif
        enddo
        allocate(tmp(n+1))
        tmp(1:n) = warmup_envs
        tmp(n+1)%p => env
        call move_alloc(tmp, warmup_envs)
        if( l_owner .or. .not. associated(active_persistent_worker_env) )then
            active_persistent_worker_env => warmup_envs(n+1)%p
        endif
    end subroutine register_warmup_env

    ! Removes env from the warm-up registrants; if it serviced the callback, the oldest
    ! remaining registrant takes over. Harmless for an environment that is not registered.
    subroutine unregister_warmup_env( env )
        class(qsys_env), target, intent(in) :: env
        type(qsys_env_ref), allocatable :: tmp(:)
        integer :: i, n
        if( .not. allocated(warmup_envs) ) return
        n = 0
        allocate(tmp(size(warmup_envs)))
        do i = 1,size(warmup_envs)
            if( associated(warmup_envs(i)%p, env) ) cycle
            n = n + 1
            tmp(n)%p => warmup_envs(i)%p
        enddo
        if( n == size(warmup_envs) ) return
        deallocate(warmup_envs)
        allocate(warmup_envs(n))
        warmup_envs = tmp(1:n)
        if( associated(active_persistent_worker_env, env) )then
            nullify(active_persistent_worker_env)
            if( n > 0 ) active_persistent_worker_env => warmup_envs(1)%p
        endif
    end subroutine unregister_warmup_env

    ! .true. when env services the persistent-worker warm-up callback.
    logical function is_warmup_owner( env )
        class(qsys_env), target, intent(in) :: env
        is_warmup_owner = associated(active_persistent_worker_env, env)
    end function is_warmup_owner

    ! In a forked child: forgets the parent's warm-up registrants, which serviced a server the
    ! child does not own (simple_persistent_worker_server: forget_inherited_persistent_worker).
    subroutine forget_warmup_envs()
        if( allocated(warmup_envs) ) deallocate(warmup_envs)
        nullify(active_persistent_worker_env)
    end subroutine forget_warmup_envs

    ! Number of live warm-up registrants.
    integer function n_warmup_envs()
        n_warmup_envs = 0
        if( allocated(warmup_envs) ) n_warmup_envs = size(warmup_envs)
    end function n_warmup_envs

end module simple_qsys_env
