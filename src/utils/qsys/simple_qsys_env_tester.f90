!@descr: unit tests for the queue-system environment's installation-path policy, queue selection, persistent-worker warm-up ownership and particle partitions (simple_qsys_env, simple_map_reduce, sp_project%update_compenv)
! The installation path is runtime-local: a distributed run takes the environment's SIMPLE_PATH
! (set by CTest) for its queue description and executable, never a simple_path a project carries; an empty project gets the minimum job time. Partitions given an active-particle mask
! stay contiguous and balance the active particles (split_nobjs_active). The local queue, saved or named, runs its
! parts on resident lanes unless only scripts are written; the lanes start from a lane table on blocks of the allowed
! CPUs.
submodule (simple_qsys_env) simple_qsys_env_tester
use simple_sp_project, only: sp_project
use simple_test_utils
implicit none

character(len=*), parameter :: FOREIGN_SIMPLE_PATH = '/remote/install/that/is/not/local'

contains

    module subroutine run_all_qsys_env_tests()
        write(*,'(A)') '**** running all qsys environment tests ****'
        call test_installation_path_policy()
        call test_missing_project_scheduler()
        call test_resident_selection()
        call test_active_balanced_split()
        call test_active_balanced_qsys_parts()
        call test_warmup_owner_lifetime()
        call test_forget_warmup_envs()
        call test_lane_launch_settings()
    end subroutine run_all_qsys_env_tests

    ! what the lanes start with, from a lane table: the lanes' threads and kinds (blank included) and the line that
    ! tells two launches apart
    subroutine test_lane_launch_settings()
        type(qsys_env)   :: qenv
        type(qsys_lanes) :: lanes
        type(string),     allocatable :: kinds(:)
        integer,          allocatable :: lane_nthr(:)
        character(len=:), allocatable :: settings
        write(*,'(A)') 'test_lane_launch_settings'
        call lanes%new_even(2, 4, 'gpu')
        call qenv%lane_launch_settings(lanes, lane_nthr, kinds, settings)
        call assert_true(all(lane_nthr == 4) .and. kinds(2) == 'gpu', 'the lanes'' threads and kind')
        call assert_true(settings == '4/gpu;4/gpu;', 'and the line that tells launches apart')
        call lanes%new_even(3, 2, '')
        call qenv%lane_launch_settings(lanes, lane_nthr, kinds, settings)
        call assert_true(kinds(1) == '' .and. kinds(3) == '' .and. settings == '2/;2/;2/;', 'an untyped lane')
        call lanes%kill
    end subroutine test_lane_launch_settings

    ! a forked stream stage forgets its parent's warm-up registrants
    subroutine test_forget_warmup_envs()
        type(qsys_env), target :: env_a, env_b
        write(*,'(A)') 'test_forget_warmup_envs'
        call register_warmup_env(env_a, owner=.true.)
        call register_warmup_env(env_b)
        call forget_warmup_envs()
        call assert_int(0, n_warmup_envs(), 'no registrant is left')
        call assert_false(is_warmup_owner(env_a), 'and no owner')
        call env_a%kill
        call env_b%kill
        call assert_int(0, n_warmup_envs(), 'killing a forgotten environment is harmless')
    end subroutine test_forget_warmup_envs

    ! The persistent-worker warm-up callback has one live owner: the oldest registrant. A
    ! shorter-lived reuser never takes it; killing the owner hands it to the surviving reuser;
    ! repeated kills and kills of unregistered environments are harmless.
    subroutine test_warmup_owner_lifetime()
        type(qsys_env), target :: env_a, env_b
        write(*,'(A)') 'test_warmup_owner_lifetime'
        call assert_int(0, n_warmup_envs(), 'no warm-up registrant before the test')
        ! A starts the server, B reuses it: A keeps the callback, also when B registers twice
        call register_warmup_env(env_a, owner=.true.)
        call register_warmup_env(env_b)
        call register_warmup_env(env_b)
        call assert_int(2, n_warmup_envs(), 'each environment is registered once')
        call assert_true(is_warmup_owner(env_a),  'the environment that starts the server owns the callback')
        call assert_false(is_warmup_owner(env_b), 'a reuser does not take the callback')
        ! the short-lived reuser ends first: the owner keeps the callback
        call env_b%kill
        call assert_true(is_warmup_owner(env_a), 'killing a reuser leaves the owner in place')
        call assert_int(1, n_warmup_envs(), 'the killed reuser is unregistered')
        ! the owner ends first: the surviving reuser takes over
        call register_warmup_env(env_b)
        call env_a%kill
        call assert_true(is_warmup_owner(env_b), 'killing the owner hands the callback to the surviving reuser')
        call env_a%kill
        call unregister_warmup_env(env_a)
        call assert_true(is_warmup_owner(env_b), 'repeated kills of the former owner change nothing')
        call env_b%kill
        call assert_false(is_warmup_owner(env_b), 'the last kill leaves no owner')
        call assert_int(0, n_warmup_envs(), 'no registrant is left')
        call env_b%kill
        call assert_int(0, n_warmup_envs(), 'a repeated kill is harmless')
    end subroutine test_warmup_owner_lifetime

    subroutine test_installation_path_policy()
        type(cmdline)    :: cline
        type(parameters) :: params
        type(qsys_env)   :: qenv
        type(sp_project) :: project
        type(string)     :: exec_bin, expected_exec_bin, job_time, local_simple_path, projfile
        integer          :: iostat
        write(*,'(A)') 'test_installation_path_policy'
        projfile = 'test_qsys_env_path_policy.simple'
        call del_file(projfile)
        ! a project carrying a foreign installation path: distributed execution must ignore it
        call project%projinfo%new(1, is_ptcl=.false.)
        call project%projinfo%set(1, 'projname', 'test_qsys_env_path_policy')
        call project%compenv%new(1, is_ptcl=.false.)
        call cline%set('qsys_name', 'local')
        call project%update_compenv(cline)
        call project%compenv%set(1, 'simple_path', FOREIGN_SIMPLE_PATH)
        call project%write(projfile)
        local_simple_path = simple_getenv('SIMPLE_PATH', iostat)
        call assert_int(0, iostat, 'SIMPLE_PATH is set in the test environment')
        if( iostat == 0 )then
            params%prg             = 'qsys_env_path_policy'
            params%projfile        = projfile
            params%qsys_name       = 'local'
            params%nparts          = 1
            params%ncunits         = 1
            params%nptcls          = 0
            params%nthr            = 1
            params%worker_priority = 'normal'
            params%worker_server   = ''
            call qenv%new(params, 1, exec_bin=string('simple_exec'))
            exec_bin          = qenv%get_exec_bin()
            expected_exec_bin = filepath(local_simple_path, string('bin'), string('simple_exec'))
            call assert_string_eq(expected_exec_bin%to_char(), exec_bin, &
                &'the executable resolves from the local SIMPLE_PATH, not the project')
            call assert_true(qenv%qdescr%isthere('simple_path'), 'the queue description carries a simple_path')
            if( qenv%qdescr%isthere('simple_path') )then
                call assert_string_eq(local_simple_path%to_char(), qenv%qdescr%get('simple_path'), &
                    &'the queue description carries the local SIMPLE_PATH, not the project one')
            endif
            call assert_true(qenv%qdescr%isthere('job_time'), 'the queue description carries a derived job time')
            if( qenv%qdescr%isthere('job_time') )then
                job_time = qenv%qdescr%get('job_time')
                call assert_string_eq('0-0:1:40', job_time, 'an empty project gets the minimum job time')
            endif
            call qenv%kill
        endif
        call project%kill
        call cline%kill
        call del_file(projfile)
    end subroutine test_installation_path_policy

    subroutine test_missing_project_scheduler()
        class(parameters), allocatable :: params
        class(sp_project), allocatable :: project
        type(qsys_env) :: qenv
        type(string)   :: projfile, local_simple_path, env_qsys
        integer        :: iostat
        write(*,'(A)') 'test_missing_project_scheduler'
        local_simple_path = simple_getenv('SIMPLE_PATH', iostat)
        call assert_int(0, iostat, 'SIMPLE_PATH is set in the test environment')
        if( iostat /= 0 ) return
        allocate(params, project)
        projfile = 'test_qsys_env_missing_scheduler.simple'
        call del_file(projfile)
        call project%projinfo%new(1, is_ptcl=.false.)
        call project%projinfo%set(1, 'projname', 'test_qsys_env_missing_scheduler')
        call project%compenv%new(1, is_ptcl=.false.)
        call project%compenv%set(1, 'qsys_name', '')
        call project%compenv%set(1, 'user_account', 'retained_account')
        call project%write(projfile)
        params%prg             = 'qsys_env_missing_scheduler'
        params%projfile        = projfile
        params%qsys_name       = 'local'
        params%nparts          = 1
        params%ncunits         = 1
        params%nptcls          = 0
        params%nthr            = 1
        params%worker_priority = 'normal'
        params%worker_server   = ''
        call qenv%new(params, 1)
        call assert_string_eq('local', qenv%qdescr%get('qsys_name'), 'a blank project scheduler uses parameters')
        call assert_string_eq('retained_account', qenv%qdescr%get('user_account'), 'project queue metadata is retained')
        call qenv%kill
        params%qsys_name = 'unsupported_parameter_backend'
        call qenv%new(params, 1, qsys_name=string('local'))
        call assert_string_eq('local', qenv%qdescr%get('qsys_name'), 'the explicit scheduler overrides parameters')
        call qenv%kill
        env_qsys = simple_getenv('SIMPLE_QSYS', iostat, silent=.true.)
        if( iostat == 0 .and. env_qsys == 'local' )then
            params%qsys_name = ''
            call qenv%new(params, 1)
            call assert_string_eq('local', qenv%qdescr%get('qsys_name'), 'a blank scheduler falls back to SIMPLE_QSYS')
            call qenv%kill
        endif
        call project%kill
        call del_file(projfile)
    end subroutine test_missing_project_scheduler

    ! The rows of the queue selection: the local queue, saved, named or the internal override, marks the run
    ! resident; script generation is never resident; a cluster queue is not; the project's queue metadata stays;
    ! no lane starts with the environment
    subroutine test_resident_selection()
        class(parameters), allocatable :: params
        class(sp_project), allocatable :: project
        type(qsys_env) :: qenv
        type(string)   :: projfile, local_simple_path
        integer        :: iostat
        write(*,'(A)') 'test_resident_selection'
        local_simple_path = simple_getenv('SIMPLE_PATH', iostat)
        call assert_int(0, iostat, 'SIMPLE_PATH is set in the test environment')
        if( iostat /= 0 ) return
        allocate(params, project)
        projfile = 'test_qsys_env_resident.simple'
        params%prg             = 'qsys_env_resident'
        params%projfile        = projfile
        params%nparts          = 2
        params%ncunits         = 2
        params%nptcls          = 0
        params%nthr            = 1
        params%worker_priority = 'normal'
        params%worker_server   = ''
        params%script          = 'no'
        params%qsys_name       = 'local'
        ! saved local
        call write_saved('local')
        call qenv%new(params, 2)
        call check(qenv, 'local', 'local', .true., 'saved local')
        call qenv%kill
        ! the lanes' threads: nthr where the command line gives it, otherwise the run's cores divided evenly over
        ! the lanes (two cores over two lanes: one each)
        params%nthr = 3
        call qenv%new(params, 2)
        call assert_int(3, qenv%lane_nthr, 'a lane takes the threads that are given')
        call qenv%kill
        params%l_nthr_absent = .true.
        params%ncpus         = 2
        call qenv%new(params, 2)
        call assert_int(1, qenv%lane_nthr, 'without nthr the cores are divided evenly over the lanes')
        call qenv%kill
        call qenv%new(params, 2, qsys_nthr=5)
        call assert_int(3, qenv%lane_nthr, 'a caller that names its jobs'' threads keeps the described ones')
        call qenv%kill
        params%script = 'yes'
        call qenv%new(params, 2)
        call assert_int(3, qenv%lane_nthr, 'a run that only writes scripts keeps the described threads')
        call qenv%kill
        params%script        = 'no'
        params%l_nthr_absent = .false.
        params%ncpus         = 0
        params%nthr          = 1
        ! saved local, script generation: no lane
        params%script = 'yes'
        call qenv%new(params, 2)
        call check(qenv, 'local', 'local', .false., 'saved local, script=yes')
        call qenv%kill
        params%script = 'no'
        ! a blank saved name: the parameters' local
        call write_saved('')
        call qenv%new(params, 2)
        call check(qenv, 'local', 'local', .true., 'blank saved, parameters local')
        call qenv%kill
        ! the internal launcher override
        call write_saved('slurm')
        call qenv%new(params, 2, qsys_name=string('local'))
        call check(qenv, 'local', 'local', .true., 'the internal override over a saved cluster queue')
        call qenv%kill
        ! a saved cluster queue runs no lane
        call qenv%new(params, 2)
        call check(qenv, 'slurm', 'slurm', .false., 'saved slurm')
        ! nor does a cluster environment that is asked to start them
        call qenv%start_resident_pool()
        call assert_false(allocated(qenv%pool), 'start_resident_pool leaves a cluster run without lanes')
        call qenv%kill
        call project%kill
        call del_file(projfile)

    contains

        subroutine write_saved( name )
            character(len=*), intent(in) :: name
            call del_file(projfile)
            call project%kill
            call project%projinfo%new(1, is_ptcl=.false.)
            call project%projinfo%set(1, 'projname', 'test_qsys_env_resident')
            call project%compenv%new(1, is_ptcl=.false.)
            call project%compenv%set(1, 'qsys_name', name)
            call project%compenv%set(1, 'user_account', 'retained_account')
            call project%write(projfile)
        end subroutine write_saved

        subroutine check( env, qdescr_name, launcher, l_resident, what )
            class(qsys_env),  intent(in) :: env
            character(len=*), intent(in) :: qdescr_name, launcher, what
            logical,          intent(in) :: l_resident
            call assert_string_eq(qdescr_name, env%qdescr%get('qsys_name'), what//': the queue description''s name')
            call assert_string_eq(launcher, string(env%get_qsys()), what//': the base launcher')
            call assert_true(env%l_resident .eqv. l_resident, what//': resident or not')
            call assert_false(allocated(env%pool), what//': no lane before the first parts')
            call assert_string_eq('retained_account', env%qdescr%get('user_account'), what//': queue metadata kept')
        end subroutine check

    end subroutine test_resident_selection

    ! split_nobjs_active on the layouts the distributed 3D workflows meet
    subroutine test_active_balanced_split()
        logical, allocatable :: l_active(:)
        integer, allocatable :: parts(:,:), even(:,:)
        integer :: i, szmax
        write(*,'(A)') 'test_active_balanced_split'
        ! a stream add-on: 49524 masked frozen rows, then 16509 new ones; the shares of
        ! split_nobjs_even(16509,4) are 4128, 4127, 4127 and 4127
        allocate(l_active(66033), source=.false.)
        l_active(49525:) = .true.
        parts = split_nobjs_active(l_active, 4, szmax)
        call assert_true(all(parts(:,1) == [1, 53653, 57780, 61907]),     'stream layout: part starts')
        call assert_true(all(parts(:,2) == [53652, 57779, 61906, 66033]), 'stream layout: part ends')
        call assert_int(4128, szmax, 'stream layout: largest active share')
        call assert_true(all(active_counts(l_active, parts) == [4128, 4127, 4127, 4127]), &
            &'stream layout: every part holds its share of the new particles')
        deallocate(l_active)
        ! interleaved (a permissive selection over a harsh one): rows 3, 6, ..., 39 active;
        ! shares 4, 3, 3, 3 end on the 4th, 7th and 10th active rows (12, 21, 30)
        allocate(l_active(40))
        l_active = [(mod(i,3) == 0, i=1,40)]
        parts = split_nobjs_active(l_active, 4, szmax)
        call assert_true(all(parts(:,1) == [1, 13, 22, 31]), 'interleaved: part starts')
        call assert_true(all(parts(:,2) == [12, 21, 30, 40]), 'interleaved: part ends')
        call assert_true(all(active_counts(l_active, parts) == [4, 3, 3, 3]), 'interleaved: active shares')
        call assert_int(4, szmax, 'interleaved: largest active share')
        deallocate(l_active)
        ! every row active: the even split
        allocate(l_active(100), source=.true.)
        parts = split_nobjs_active(l_active, 7)
        even  = split_nobjs_even(100, 7)
        call assert_true(all(parts == even), 'all active: identical to split_nobjs_even')
        deallocate(l_active)
        ! fewer active rows than parts (rows 9 and 10 of 10, four parts): every part keeps a row,
        ! the first ending where the three later parts still get one each
        allocate(l_active(10), source=.false.)
        l_active(9:10) = .true.
        parts = split_nobjs_active(l_active, 4, szmax)
        call assert_true(all(parts(:,1) == [1, 8, 9, 10]), 'few active: part starts')
        call assert_true(all(parts(:,2) == [7, 8, 9, 10]), 'few active: part ends')
        call assert_int(1, szmax, 'few active: largest active share')
        ! no active rows: the even split, nothing to do anywhere
        l_active = .false.
        parts = split_nobjs_active(l_active, 4, szmax)
        even  = split_nobjs_even(10, 4)
        call assert_true(all(parts == even), 'none active: identical to split_nobjs_even')
        call assert_int(0, szmax, 'none active: no active share')
    end subroutine test_active_balanced_split

    ! qsys_env%new hands the mask to the partitioning, so the job ranges are the balanced ones
    subroutine test_active_balanced_qsys_parts()
        logical, allocatable :: l_active(:)
        integer, allocatable :: expected(:,:)
        type(cmdline)    :: cline
        type(parameters) :: params
        type(qsys_env)   :: qenv
        type(sp_project) :: project
        type(string)     :: projfile, local_simple_path
        integer          :: iostat
        write(*,'(A)') 'test_active_balanced_qsys_parts'
        local_simple_path = simple_getenv('SIMPLE_PATH', iostat)
        call assert_int(0, iostat, 'SIMPLE_PATH is set in the test environment')
        if( iostat /= 0 ) return
        projfile = 'test_qsys_env_parts.simple'
        call del_file(projfile)
        call project%projinfo%new(1, is_ptcl=.false.)
        call project%projinfo%set(1, 'projname', 'test_qsys_env_parts')
        call project%compenv%new(1, is_ptcl=.false.)
        call cline%set('qsys_name', 'local')
        call project%update_compenv(cline)
        call project%write(projfile)
        params%prg             = 'qsys_env_parts'
        params%projfile        = projfile
        params%qsys_name       = 'local'
        params%nparts          = 3
        params%ncunits         = 3
        params%nptcls          = 30
        params%nthr            = 1
        params%worker_priority = 'normal'
        params%worker_server   = ''
        allocate(l_active(30), source=.false.)
        l_active(21:30) = .true.
        expected = split_nobjs_active(l_active, 3)
        call qenv%new(params, 3, exec_bin=string('simple_exec'), l_active=l_active)
        call assert_true(allocated(qenv%parts), 'the environment holds a partition table')
        if( allocated(qenv%parts) )then
            call assert_true(all(qenv%parts == expected), 'the job ranges are the active-balanced partitions')
            call assert_true(all(active_counts(l_active, qenv%parts) == [4, 3, 3]), &
                &'each job gets a share of the active particles')
        endif
        call qenv%kill
        call project%kill
        call cline%kill
        call del_file(projfile)
    end subroutine test_active_balanced_qsys_parts

    function active_counts( l_active, parts ) result( counts )
        logical, intent(in) :: l_active(:)
        integer, intent(in) :: parts(:,:)
        integer, allocatable :: counts(:)
        integer :: ipart
        allocate(counts(size(parts,1)))
        do ipart = 1, size(parts,1)
            counts(ipart) = count(l_active(parts(ipart,1):parts(ipart,2)))
        end do
    end function active_counts

end submodule simple_qsys_env_tester
