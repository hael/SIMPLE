!@descr: FLEX tree lifecycle and sequential node FLEX/refinement/state splitting
module simple_flex_tree_strategy
use simple_flex_tree,      only: flex_tree, flex_tree_node, flex_tree_decision, &
    &TREE_UNASSESSED, TREE_SPLIT, TREE_LEAF, TREE_JUNK
use simple_string,         only: string
use simple_error,          only: simple_exception
use simple_parameters,     only: parameters
use simple_builder,        only: builder
use simple_cmdline,        only: cmdline
use simple_commander_base, only: commander_base
implicit none
private
public :: flex_tree_strategy, flex_tree_inmem_strategy, flex_tree_distr_strategy, create_flex_tree_strategy
#include "simple_local_flags.inc"

logical,          parameter :: ROOT_MASK_GROUPS = .true.
integer,          parameter :: PTCLS_PER_PART = 40000, FLEX_MASTER_NTHR = 32, FLEX_WIDE_PTCLS = 100000, POLL_SECS = 10
integer,          parameter :: NODE_CTL_NTHR = 2, NODE_MAX_NTHR = 16, MEM_PART = 12000, MEM_CTL = 8000, MEM_WIDE_MIN = 16000
character(len=*), parameter :: TREE_STATE = 'tree_state.txt', STEP_DONE = 'TREE_STEP_DONE'
character(len=*), parameter :: LEAF_TABLE = 'tree_leaves.txt', LEAF_LABELS = 'tree_labels.txt'

type, abstract :: flex_tree_strategy
    private
    type(flex_tree),       allocatable :: tree
    type(flex_tree_node),  allocatable :: jparent
    type(string)                       :: workdir
    class(commander_base), pointer     :: flex_runner => null(), refine_runner => null(), rec_runner => null()
    logical,               allocatable :: entry_rows(:)
    integer                            :: nrows = 0, part_nthr = 0, node_np = 0, ncores = 0, maxthr = 0, memcap = 0, node_mem = 0
    integer                            :: minpop = 3000          ! the tree's own default (the global one is cls_expansion's)
    real                               :: lp_a = 15., lp_b = 10. ! refinement lp of stA0/stage A and of stage B (A)
    integer                            :: box_a = 64, box_b = 88 ! their working boxes
    logical                            :: initialized  = .false.
    logical                            :: completed    = .false.
    logical                            :: l_controller = .false. ! the distributed controller: its delivery runs as queue jobs
  contains
    procedure(init_interface), deferred :: initialize
    procedure(exec_interface), deferred :: execute
    procedure                  :: finalize_run => tree_finalize_run
    procedure                  :: cleanup      => tree_cleanup
    procedure                  :: end_message  => tree_end_message
    procedure                  :: set_runners
    procedure                  :: get_tree
    procedure, private         :: tree_init
    procedure, private, nopass :: validate_input
    procedure, private         :: initialize_root
    procedure, private         :: run_node
    procedure, private         :: write_state
    procedure, private         :: read_state
    procedure, private         :: node_dir
    procedure, private         :: run_node_flex
    procedure, private         :: seed_node
    procedure, private         :: refine_node
    procedure, private         :: refine_stage
    procedure, private         :: rec_stage
    procedure, private         :: split_node
    procedure, private         :: apply_node_decision
    procedure, private         :: depth_leaf
    procedure, private         :: publish_results
    procedure, private         :: stage_directory
    procedure, private         :: stage_command
    procedure, private, nopass :: execute_stage
    procedure, private         :: run_stage
end type flex_tree_strategy

! shared memory, or a distributed worker running the node given by part
type, extends(flex_tree_strategy) :: flex_tree_inmem_strategy
  contains
    procedure :: initialize   => inmem_initialize
    procedure :: execute      => inmem_execute
end type flex_tree_inmem_strategy

type, extends(flex_tree_strategy) :: flex_tree_distr_strategy
  contains
    procedure :: initialize   => distr_initialize
    procedure :: execute      => distr_execute
end type flex_tree_distr_strategy

abstract interface
    subroutine init_interface( self, params, build, cline )
        import :: flex_tree_strategy, parameters, builder, cmdline
        class(flex_tree_strategy), intent(inout) :: self
        type(parameters),          intent(inout) :: params
        type(builder),             intent(inout) :: build
        class(cmdline),            intent(inout) :: cline
    end subroutine init_interface

    subroutine exec_interface( self, params, cline )
        import :: flex_tree_strategy, parameters, cmdline
        class(flex_tree_strategy), intent(inout) :: self
        type(parameters),          intent(in)    :: params
        class(cmdline),            intent(in)    :: cline
    end subroutine exec_interface

end interface

contains

    function create_flex_tree_strategy( cline ) result( strategy )
        class(cmdline), intent(in) :: cline
        class(flex_tree_strategy), allocatable :: strategy
        if( cline%defined('nparts') .and. .not. cline%defined('part') )then
            allocate(flex_tree_distr_strategy :: strategy)
        else
            allocate(flex_tree_inmem_strategy :: strategy)
        endif
    end function create_flex_tree_strategy

    subroutine set_runners( self, flex_runner, refine_runner, rec_runner )
        class(flex_tree_strategy),     intent(inout) :: self
        class(commander_base), target, intent(inout) :: flex_runner, refine_runner, rec_runner
        self%flex_runner   => flex_runner
        self%refine_runner => refine_runner
        self%rec_runner    => rec_runner
    end subroutine set_runners

    ! Initialize parameters once and read the project through its builder owner.
    ! The caller supplies normalized defaults and retains ownership of params/build.
    subroutine tree_init( self, params, build, cline )
        class(flex_tree_strategy), intent(inout) :: self
        type(parameters),          intent(inout) :: params
        type(builder),             intent(inout) :: build
        class(cmdline),            intent(inout) :: cline
        if( self%initialized ) THROW_HARD('FLEX tree strategy is already initialized; call cleanup first')
        if( .not. cline%defined('projfile') ) THROW_HARD('FLEX tree initialization requires projfile')
        call build%init_params_and_build_spproj(cline, params)
        call self%validate_input(params, build)
        allocate(self%tree)
        call self%tree%new(nroots=1)
        call self%initialize_root(params)
        if( cline%defined('minpop') ) self%minpop = params%minpop
        ! stage B refines at the user's lp, stA0/stage A at 1.5x, each on a box from its lp; no lp keeps 15/10 A at 64/88
        if( cline%defined('lp') )then
            self%lp_b  = cline%get_rarg('lp')
            self%lp_a  = 1.5 * self%lp_b
            self%box_a = stage_box(params, self%lp_a)
            self%box_b = stage_box(params, self%lp_b)
        endif
        self%initialized = .true.
        self%completed   = .false.
    end subroutine tree_init

    integer function stage_box( params, lp ) result( box_crop )
        use simple_magic_boxes, only: autoscale
        use simple_defs,        only: LP2SMPDFAC
        type(parameters), intent(in) :: params
        real,             intent(in) :: lp
        real :: smpd_crop, scale
        call autoscale(params%box, params%smpd, lp * LP2SMPDFAC, box_crop, smpd_crop, scale, minbox=64)
        box_crop = min(box_crop, params%box)
    end function stage_box

    subroutine inmem_initialize( self, params, build, cline )
        class(flex_tree_inmem_strategy), intent(inout) :: self
        type(parameters),                intent(inout) :: params
        type(builder),                   intent(inout) :: build
        class(cmdline),                  intent(inout) :: cline
        call self%tree_init(params, build, cline)
        ! in process too, no step asks for more threads than the cap (the machine's cores under a local queue)
        call tree_cores(params, self%ncores, self%maxthr)
    end subroutine inmem_initialize

    subroutine distr_initialize( self, params, build, cline )
        use simple_defs, only: logfhandle
        class(flex_tree_distr_strategy), intent(inout) :: self
        type(parameters),                intent(inout) :: params
        type(builder),                   intent(inout) :: build
        class(cmdline),                  intent(inout) :: cline
        call self%tree_init(params, build, cline)
        call tree_cores(params, self%ncores, self%maxthr)
        self%memcap = tree_memcap(params)
        write(logfhandle,'(A,I0,A,I0,A,I0,A)') '>>> FLEX TREE core cap ', self%ncores, '; threads per job at most ', &
            &self%maxthr, '; memory cap ', self%memcap, ' MB (0 = the scheduler''s requests bound it)'
    end subroutine distr_initialize

    ! Inspect the loaded project only; stage-specific model/identity checks belong to the gateway.
    subroutine validate_input( params, build )
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use simple_parameters,             only: parameters
        use simple_builder,                only: builder
        use simple_type_defs,              only: PTCL3D_SEG
        type(parameters), intent(in) :: params
        type(builder),    intent(in) :: build
        integer :: nptcls, iptcl
        logical :: has_selection
        if( params%projfile%is_blank() ) THROW_HARD('FLEX tree input project is blank')
        if( params%spproj_iseg /= PTCL3D_SEG ) THROW_HARD('FLEX tree requires oritype=ptcl3D')
        if( params%box <= 0 ) THROW_HARD('FLEX tree requires a positive project box size')
        if( .not. ieee_is_finite(params%smpd) ) THROW_HARD('FLEX tree requires finite project sampling')
        if( params%smpd <= 0. ) THROW_HARD('FLEX tree requires positive project sampling')
        nptcls = build%spproj%os_ptcl3D%get_noris()
        if( nptcls == 0 ) THROW_HARD('FLEX tree input has no ptcl3D records')
        if( build%spproj%os_ptcl2D%get_noris() /= nptcls ) THROW_HARD('FLEX tree particle fields have different sizes')
        has_selection = .false.
        do iptcl = 1, nptcls
            if( build%spproj%os_ptcl2D%get_state(iptcl) <= 0 ) cycle
            if( build%spproj%os_ptcl3D%get_state(iptcl) <= 0 ) cycle
            has_selection = .true.
            exit
        enddo
        if( .not. has_selection ) THROW_HARD('FLEX tree input has no selected 3D particles')
    end subroutine validate_input

    ! Root membership stays in the project; no particle remapping or file writes here.
    subroutine initialize_root( self, params )
        use simple_parameters,                only: parameters
        use simple_syslib,                    only: simple_abspath
        use simple_flex_tree_project_gateway, only: set_tree_source
        class(flex_tree_strategy), intent(inout) :: self
        type(parameters),          intent(in)    :: params
        type(flex_tree_node) :: root
        root%name         = 'root'
        root%project_file = simple_abspath(params%projfile)
        if( .not. params%vols(1)%is_blank() ) root%map_file = simple_abspath(params%vols(1))
        call self%tree%set_source_project(root%project_file)
        call set_tree_source(root%project_file)
        call self%tree%set_node(1, root)
    end subroutine initialize_root

    subroutine distr_execute( self, params, cline )
        use simple_syslib, only: simple_getcwd, simple_mkdir, dir_exists, file_exists
        class(flex_tree_distr_strategy), intent(inout) :: self
        type(parameters),                intent(in)    :: params
        class(cmdline),                  intent(in)    :: cline
        type(string) :: cwd
        if( .not. self%initialized ) THROW_HARD('FLEX tree strategy is not initialized')
        if( self%completed ) THROW_HARD('FLEX tree strategy has already completed')
        call simple_getcwd(cwd)
        self%workdir = cwd%to_char()//'/flex_tree'
        if( dir_exists(self%workdir) )then
            if( .not. file_exists(self%workdir//'/'//TREE_STATE) ) THROW_HARD('FLEX tree work directory exists without a tree state')
            call self%read_state
        else
            call simple_mkdir(self%workdir)
            call self%write_state
        endif
        call run_queue(self, params, cline)
        self%l_controller = .true.
        self%completed    = .true.
    end subroutine distr_execute

    subroutine run_queue( self, params, cline )
        use simple_qsys_env,                  only: qsys_env
        use simple_qsys_async_job,            only: qsys_async_job, ASYNC_JOB_DONE, ASYNC_JOB_FAILED
        use simple_string_utils,              only: int2str
        use simple_defs,                      only: logfhandle
        use simple_flex_tree_project_gateway, only: tree_node_rows, write_tree_record, read_tree_record, tree_value, &
            &get_tree_node
        class(flex_tree_distr_strategy), intent(inout) :: self
        type(parameters),                intent(in)    :: params
        class(cmdline),                  intent(in)    :: cline
        type(qsys_async_job), allocatable :: jobs(:)
        type(flex_tree_node), allocatable :: children(:), recs(:)
        type(string),         allocatable :: lines(:), head(:), tags(:)
        integer,              allocatable :: jnode(:), jcore(:), jmem(:), nodes_rows(:)
        type(qsys_env)           :: qctl
        type(flex_tree_node)     :: node
        type(flex_tree_decision) :: decision
        type(cmdline)            :: jcline
        type(string)             :: dir
        integer                  :: inode, slot, nrows, nwide, i, nch, iparent, np, ncpu, mem, ncost, nmem
        logical                  :: l_leaf
        nwide = min(max(params%nthr, FLEX_MASTER_NTHR), self%maxthr)
        call qctl%new(params, 1, exec_bin=string('simple_exec'), qsys_nthr=NODE_CTL_NTHR)
        ! as many nodes run at once as fit under the core cap: every node holds at least one core
        allocate(jobs(max(1, self%ncores)), jnode(max(1, self%ncores)), jcore(max(1, self%ncores)), jmem(max(1, self%ncores)))
        jnode = 0
        jcore = 0
        jmem  = 0
        allocate(nodes_rows(0))
        do
            do slot = 1, size(jnode)
                if( jnode(slot) == 0 ) cycle
                select case( jobs(slot)%status() )
                    case(ASYNC_JOB_FAILED)
                        dir = jobs(slot)%get_log()
                        do i = 1, size(jnode)
                            if( jnode(i) > 0 .and. i /= slot ) call jobs(i)%cancel()
                        enddo
                        call self%write_state
                        THROW_HARD('FLEX tree node job failed; see '//dir%to_char())
                    case(ASYNC_JOB_DONE)
                        inode = jnode(slot)
                        call read_tree_record(self%node_dir(inode)//'/node_out.txt', lines)
                        call get_tree_node(lines, 'node', node)
                        decision = node%decision
                        deallocate(node%decision)
                        nch = str2int(tree_value(lines, 'job', 'nchildren'))
                        if( allocated(children) ) deallocate(children)
                        allocate(children(nch))
                        do i = 1, nch
                            call get_tree_node(lines, 'child'//int2str(i), children(i))
                        enddo
                        call self%apply_node_decision(inode, node, decision, children)
                        jnode(slot) = 0
                        call self%write_state
                        write(logfhandle,'(A,I0,A)') '>>> FLEX TREE node ', inode, ': '//decision%reason%to_char()
                end select
            enddo
            do inode = 1, self%tree%get_nnodes()
                if( count(jnode > 0) == size(jnode) ) exit
                if( any(jnode == inode) ) cycle
                node = self%tree%get_node(inode)
                if( allocated(node%decision) )then
                    if( node%decision%outcome /= TREE_UNASSESSED ) cycle
                endif
                ! a waiting node's rows are read once, not at every poll
                if( size(nodes_rows) < inode ) nodes_rows = [nodes_rows, [(-1, i=size(nodes_rows)+1,inode)]]
                if( nodes_rows(inode) < 0 ) nodes_rows(inode) = count(tree_node_rows(node))
                nrows = nodes_rows(inode)
                call self%depth_leaf(params, inode, node, nrows, l_leaf)
                if( l_leaf )then
                    call self%write_state
                    cycle
                endif
                ! the core cap (nparts x nthr) is hard: a node's cost bounds the cores it and its jobs hold at once
                call node_plan(params, nrows, self%ncores, self%maxthr, self%memcap, np, ncpu, mem, ncost, nmem)
                if( sum(jcore, mask=jnode > 0) + ncost > self%ncores ) cycle
                ! and a memory cap likewise (a node over it alone runs when nothing else does)
                if( self%memcap > 0 .and. any(jnode > 0) .and. sum(jmem, mask=jnode > 0) + nmem > self%memcap ) cycle
                slot  = findloc(jnode, 0, dim=1)
                dir   = self%node_dir(inode)
                head  = [string('job id '//int2str(inode)), string('job workdir '//self%workdir%to_char()), &
                    &string('job part_nthr '//int2str(min(params%nthr, self%maxthr))), string('job nparts '//int2str(np)), &
                    &string('job mem '//int2str(merge(nmem, 0, self%memcap > 0)))]
                tags  = [string('node')]
                recs  = [node]
                iparent = self%tree%get_parent(inode)
                if( iparent > 0 )then
                    tags = [tags, string('parent')]
                    recs = [recs, self%tree%get_node(iparent)]
                endif
                call write_tree_record(dir//'/node_in.txt', head, tags, recs)
                jcline = cline
                call jcline%set('part', inode)
                call jcline%set('mkdir', 'no')
                call jcline%set('nthr', merge(merge(nwide, min(params%nthr, self%maxthr), nrows >= FLEX_WIDE_PTCLS), ncpu, np > 1))
                call qctl%qdescr%set('job_cpus_per_task', int2str(ncpu))
                call qctl%qdescr%set('job_memory_per_task', int2str(mem))
                call jobs(slot)%start(qctl, jcline, dir, 'node')
                jnode(slot) = inode
                jcore(slot) = ncost
                jmem(slot)  = nmem
                write(logfhandle,'(A,I0,A,I0,A)') '>>> FLEX TREE node ', inode, ' submitted (', nrows, ' particles)'
            enddo
            if( all(jnode == 0) ) exit
            call sleep(POLL_SECS)
        enddo
        call qctl%kill

    contains

        integer function str2int( v )
            use simple_string_utils, only: s2i => str2int
            type(string), intent(in) :: v
            str2int = 0
            if( .not. v%is_blank() ) str2int = s2i(v%to_char())
        end function str2int

    end subroutine run_queue

    subroutine inmem_execute( self, params, cline )
        !$ use omp_lib,                       only: omp_set_num_threads
        use simple_syslib,                    only: simple_getcwd, simple_mkdir, dir_exists
        use simple_string_utils,              only: int2str, str2int
        use simple_flex_tree_project_gateway, only: tree_node_rows, write_tree_record, read_tree_record, tree_value, &
            &get_tree_node, set_tree_job_memory
        class(flex_tree_inmem_strategy), intent(inout) :: self
        type(parameters),                intent(in)    :: params
        class(cmdline),                  intent(in)    :: cline
        type(flex_tree_node), allocatable :: children(:)
        type(string),         allocatable :: lines(:), head(:), tags(:)
        type(flex_tree_node)     :: node
        type(flex_tree_decision) :: decision
        type(string)             :: cwd, v
        integer                  :: inode, i
        logical                  :: l_leaf
        if( .not. self%initialized ) THROW_HARD('FLEX tree strategy is not initialized')
        if( self%completed ) THROW_HARD('FLEX tree strategy has already completed')
        call simple_getcwd(cwd)
        if( params%l_distr_worker )then
            call read_tree_record(cwd//'/node_in.txt', lines)
            inode = params%part
            self%workdir = tree_value(lines, 'job', 'workdir')
            v = tree_value(lines, 'job', 'part_nthr')
            self%part_nthr = str2int(v%to_char())
            v = tree_value(lines, 'job', 'nparts')
            if( .not. v%is_blank() ) self%node_np = str2int(v%to_char())
            v = tree_value(lines, 'job', 'mem')
            if( .not. v%is_blank() ) self%node_mem = str2int(v%to_char())
            if( self%node_np == 1 ) self%part_nthr = params%nthr
            ! a node whose steps run as jobs keeps only its controller's threads
            !$ if( self%node_np > 1 ) call omp_set_num_threads(min(params%nthr, NODE_CTL_NTHR))
            call get_tree_node(lines, 'node', node)
            v = tree_value(lines, 'parent', 'project_file')
            if( .not. v%is_blank() )then
                allocate(self%jparent)
                call get_tree_node(lines, 'parent', self%jparent)
            endif
            self%nrows = count(tree_node_rows(node))
            if( self%node_np > 0 ) call set_tree_job_memory(merge(wide_mem(params, self%nrows), MEM_PART, self%node_np == 1))
            call self%run_node(params, cline, inode, node, decision, children)
            allocate(node%decision, source=decision)
            head = [string('job nchildren '//int2str(size(children)))]
            tags = [string('node')]
            do i = 1, size(children)
                tags = [tags, string('child'//int2str(i))]
            enddo
            call write_tree_record(self%node_dir(inode)//'/node_out.txt', head, tags, [node, children])
        else
            self%workdir = cwd%to_char()//'/flex_tree'
            if( dir_exists(self%workdir) ) THROW_HARD('FLEX tree work directory exists; use a fresh run directory')
            call simple_mkdir(self%workdir)
            call self%write_state
            inode = 1
            do while( inode <= self%tree%get_nnodes() )
                node = self%tree%get_node(inode)
                if( allocated(node%decision) )then
                    if( node%decision%outcome /= TREE_UNASSESSED )then
                        inode = inode + 1
                        cycle
                    endif
                endif
                if( size(self%tree%get_children(inode)) /= 0 ) THROW_HARD('An unresolved FLEX tree node already has children')
                self%nrows = count(tree_node_rows(node))
                call self%depth_leaf(params, inode, node, self%nrows, l_leaf)
                if( l_leaf )then
                    call self%write_state
                    inode = inode + 1
                    cycle
                endif
                if( self%tree%get_parent(inode) > 0 )then
                    if( allocated(self%jparent) ) deallocate(self%jparent)
                    allocate(self%jparent, source=self%tree%get_node(self%tree%get_parent(inode)))
                endif
                call self%run_node(params, cline, inode, node, decision, children)
                call self%apply_node_decision(inode, node, decision, children)
                call self%write_state
                inode = inode + 1
            enddo
        endif
        self%completed = .true.
    end subroutine inmem_execute

    subroutine run_node( self, params, cline, inode, node, decision, children )
        use simple_flex_tree_project_gateway, only: tree_node_rows, set_tree_sigma2, tree_project_rows
        class(flex_tree_strategy),         intent(inout) :: self
        type(parameters),                  intent(in)    :: params
        class(cmdline),                    intent(in)    :: cline
        integer,                           intent(in)    :: inode
        type(flex_tree_node),              intent(inout) :: node
        type(flex_tree_decision),          intent(out)   :: decision
        type(flex_tree_node), allocatable, intent(out)   :: children(:)
        integer, allocatable :: entry_states(:)
        type(string) :: entry_project
        logical      :: ready
        if( .not. associated(self%flex_runner) ) THROW_HARD('FLEX tree runners are not set')
        ! the seeds select from the node's starting rows, rows its fit leaves unassigned included
        self%entry_rows = tree_node_rows(node)
        entry_project   = node%project_file
        if( allocated(node%project_states) ) entry_states = node%project_states
        call set_tree_sigma2(string(''))
        ready = inode == 1 .or. self%nrows >= self%minpop
        if( ready ) call self%run_node_flex(params, cline, self%flex_runner, inode, node, ready)
        if( ready ) self%entry_rows = tree_project_rows(node%project_file)
        if( ready ) call self%seed_node(params, cline, inode, node, ready)
        if( ready )then
            call self%refine_node(params, cline, inode, node)
            call self%split_node(node, decision, children)
        else
            ! A small child, or one without split seeds, retains its inherited refined map and original membership.
            node%project_file = entry_project
            if( allocated(node%project_states) ) deallocate(node%project_states)
            if( allocated(entry_states) ) node%project_states = entry_states
            decision = flex_tree_decision()
            decision%outcome = TREE_LEAF
            decision%reason = 'Below minpop, under the paired FLEX fit minimum or without split seeds'
            allocate(children(0))
        endif
    end subroutine run_node

    function node_dir( self, inode ) result( dir )
        use simple_string_utils, only: int2str_pad
        use simple_syslib,       only: simple_mkdir
        class(flex_tree_strategy), intent(in) :: self
        integer,                   intent(in) :: inode
        type(string) :: dir
        dir = self%workdir%to_char()//'/node_'//int2str_pad(inode, 6)
        call simple_mkdir(dir)
    end function node_dir

    subroutine write_state( self )
        use simple_string_utils,              only: int2str
        use simple_flex_tree_project_gateway, only: write_tree_record
        class(flex_tree_strategy), intent(inout) :: self
        type(string),         allocatable :: head(:), tags(:)
        type(flex_tree_node), allocatable :: nodes(:)
        integer :: i, n
        n = self%tree%get_nnodes()
        allocate(head(n), tags(n), nodes(n))
        do i = 1, n
            head(i)  = 'tree parent '//int2str(i)//' '//int2str(self%tree%get_parent(i))
            tags(i)  = 'n'//int2str(i)
            nodes(i) = self%tree%get_node(i)
        enddo
        call write_tree_record(self%workdir//'/'//TREE_STATE, head, tags, nodes)
    end subroutine write_state

    subroutine read_state( self )
        use simple_string_utils,              only: int2str, str2int
        use simple_flex_tree_project_gateway, only: read_tree_record, get_tree_node
        class(flex_tree_strategy), intent(inout) :: self
        type(string),         allocatable :: lines(:)
        type(flex_tree_node), allocatable :: nodes(:)
        integer,              allocatable :: parents(:)
        character(len=:),     allocatable :: line
        integer :: i, n, id, ip, k
        call read_tree_record(self%workdir//'/'//TREE_STATE, lines)
        n = count([(index(lines(i)%to_char(), 'tree parent ') == 1, i=1,size(lines))])
        allocate(parents(n), nodes(n))
        do i = 1, size(lines)
            line = lines(i)%to_char()
            if( index(line, 'tree parent ') /= 1 ) cycle
            read(line(13:),*) id, ip
            parents(id) = ip
        enddo
        do i = 1, n
            call get_tree_node(lines, 'n'//int2str(i), nodes(i))
        enddo
        do i = 1, n
            if( i > 1 )then
                k = self%tree%add_child(parents(i))
                if( k /= i ) THROW_HARD('FLEX tree state does not rebuild in node order')
            endif
            if( allocated(nodes(i)%decision) )then
                call self%tree%set_node(i, strip(nodes(i)))
            else
                call self%tree%set_node(i, nodes(i))
            endif
        enddo
        do i = n, 1, -1
            call self%tree%set_node(i, nodes(i))
        enddo

    contains

        function strip( nd ) result( out )
            type(flex_tree_node), intent(in) :: nd
            type(flex_tree_node) :: out
            out = nd
            deallocate(out%decision)
        end function strip

    end subroutine read_state

    ! Fit one population and reconstruct its candidate state maps using the existing FLEX command.
    subroutine run_node_flex( self, params, cline, flex_runner, inode, node, ready )
        use simple_parameters,                only: parameters
        use simple_cmdline,                   only: cmdline
        use simple_commander_base,            only: commander_base
        use simple_fileio,                    only: get_fpath
        use simple_syslib,                    only: file_exists, simple_abspath
        use simple_defs,                      only: logfhandle
        use simple_refine3D_fnames,           only: refine3D_state_vol_fname
        use simple_flex_tree_project_gateway, only: prepare_tree_flex, collect_tree_fit, write_tree_mask, write_tree_groups, &
            &tree_node_rows, set_tree_sigma2
        class(flex_tree_strategy), intent(inout) :: self
        type(parameters),          intent(in)    :: params
        class(cmdline),            intent(in)    :: cline
        class(commander_base),     intent(inout) :: flex_runner
        integer,                   intent(in)    :: inode
        type(flex_tree_node),      intent(inout) :: node
        logical,                   intent(out)   :: ready
        type(cmdline),     allocatable :: rec_cline
        character(len=24), parameter   :: keys(*) = [character(len=24) :: &
            'neigs', 'npreimages', 'n_probe_iters', 'nkern', 'state_axis', &
            'min_neff', 'min_state_frac', 'column_separation', &
            'maxits_rec', 'rtol', 'lp', 'box_crop', 'smpd_target', 'umap']
        type(flex_tree_node) :: parent
        type(string)         :: directory, project, mean, mask, gdir, gproj, pmap
        integer              :: ngroups, nmaps
        logical              :: l_done, l_gdone
        directory = self%stage_directory(inode, 'flex', l_done)
        project = directory%to_char()//'/flex.simple'
        ! a child's mean: its parent's recB map (stage B's starting map, all rows) of the state it holds
        if( allocated(self%jparent) .and. allocated(node%project_states) )then
            if( size(node%project_states) == 1 )then
                pmap = get_fpath(self%jparent%project_file)//'../recB/'//refine3D_state_vol_fname(node%project_states(1))
                if( file_exists(pmap) ) node%map_file = pmap
            endif
        endif
        call prepare_tree_flex(node, project, mean, ready, l_write=.not. l_done)
        if( .not. ready ) return
        if( .not. params%mskfile%is_blank() ) mask = params%mskfile
        if( allocated(self%jparent) )then
            ! a child's mask: the parent's recB0 maps (its seeding states, full box) of the states its rows occupy
            parent = self%jparent
            mask   = get_fpath(directory)//'variance_mask.mrc'
            call write_tree_mask(get_fpath(parent%project_file)//'../recB0/rec.simple', params%mskdiam, params%mskfile, &
                &mask, nmaps, tree_node_rows(node))
            if( nmaps < 2 )then
                mask = parent%mask_file
                write(logfhandle,'(A,I0,A,I0,A)') '>>> FLEX TREE node ', inode, ' occupies ', nmaps, &
                    &' parent recB0 state(s): it inherits its parent''s mask'
            endif
            node%mask_file = mask
        endif
        if( .not. l_done ) call fit(directory, project, allocated(self%jparent))
        ! the node's later stages share this fit's sigma2 bootstrap (same rows and box) instead of each seeding its own
        call set_tree_sigma2(simple_abspath(directory//'/sigma2_state.bin', check_exists=.false.))
        if( .not. allocated(self%jparent) )then
            mask = get_fpath(directory)//'variance_mask.mrc'
            if( ROOT_MASK_GROUPS )then
                gdir  = self%stage_directory(inode, 'groups', l_gdone)
                gproj = gdir%to_char()//'/groups.simple'
                if( .not. l_gdone )then
                    call write_tree_groups(directory, project, gproj, ngroups)
                    allocate(rec_cline)
                    call self%stage_command(params, gproj, 'reconstruct3D', rec_cline)
                    call rec_cline%set('nstates', ngroups)
                    call rec_cline%set('ml_reg', 'no')
                    call rec_cline%set('postprocess', 'no')
                    call self%execute_stage(self%rec_runner, rec_cline, gdir)
                    call rec_cline%kill
                endif
                call write_tree_mask(gproj, params%mskdiam, params%mskfile, mask, nmaps)
            else
                call write_tree_mask(project, params%mskdiam, params%mskfile, mask, nmaps)
            endif
            if( nmaps < 2 ) THROW_HARD('The root variance mask needs at least two populated state maps')
            directory = self%stage_directory(inode, 'fflex', l_done)
            project = directory%to_char()//'/fflex.simple'
            call prepare_tree_flex(node, project, mean, ready, l_write=.not. l_done)
            if( .not. l_done ) call fit(directory, project, .true.)
            node%mask_file = mask
        endif
        node%project_file = project
        if( allocated(node%project_states) ) deallocate(node%project_states)
        call collect_tree_fit(node, mean, directory)

    contains

        subroutine fit( stage_dir, stage_project, l_focused )
            type(string), intent(in) :: stage_dir, stage_project
            logical,      intent(in) :: l_focused
            type(cmdline), allocatable :: flex_cline
            integer :: i
            allocate(flex_cline)
            call self%stage_command(params, stage_project, 'flex_pca', flex_cline)
            do i = 1, size(keys)
                call flex_cline%copy_arg(cline, trim(keys(i)))
            enddo
            call flex_cline%set('vol1', mean)
            call flex_cline%set('rec_states', 'yes')
            if( ROOT_MASK_GROUPS .and. .not. l_focused ) call flex_cline%set('rec_states', 'no')
            ! a focused fit's (a child's, the root's fflex) state maps feed only stA0, at its box
            if( l_focused ) call flex_cline%set('rec_states_box', self%box_a)
            ! a node with parts keeps the parts' threads: its step job already holds the wide master, and flex gives each part its nthr
            if( self%nrows >= FLEX_WIDE_PTCLS .and. self%node_np <= 1 ) &
                &call flex_cline%set('nthr', min(params%nthr, max(1, self%maxthr)))
            if( .not. mask%is_blank() ) call flex_cline%set('mskfile', mask)
            call self%run_stage(params, flex_runner, flex_cline, stage_dir, 'simple_exec', MEM_PART)
            call flex_cline%kill
        end subroutine fit

    end subroutine run_node_flex

    ! The node's split seeds. stA0 refines the fit's states one pass and recB0 maps them at the full box (the children's masks);
    ! the seed maps come from the two tails of the fit's first latent coordinate and every row starts in its median half.
    subroutine seed_node( self, params, cline, inode, node, l_seeded )
        use simple_fileio,                    only: get_fpath
        use simple_flex_tree_project_gateway, only: read_flex_coords, write_tree_labels, register_tree_maps
        class(flex_tree_strategy), intent(inout) :: self
        type(parameters),          intent(in)    :: params
        class(cmdline),            intent(in)    :: cline
        integer,                   intent(in)    :: inode
        type(flex_tree_node),      intent(inout) :: node
        logical,                   intent(out)   :: l_seeded
        integer, allocatable :: labels(:), best(:)
        type(string) :: fit, sdir
        logical      :: l_done
        l_seeded = .false.
        fit = node%models(1)%project_file
        ! stA0 only relabels the rows: no maps (volrec=no), so a state it empties cannot stop the reconstruction
        call self%refine_stage(params, cline, inode, node, 'stA0', self%lp_a, self%box_a, 2500, 1, l_done, &
            &npeaks=2, volrec='no')
        if( l_done ) return
        call self%rec_stage(params, inode, node, 'recB0', 0)
        call tail_seeds(best, labels)
        call self%rec_stage(params, inode, node, 'seeds', self%box_a, best)
        sdir = get_fpath(node%project_file)//'all.simple'
        call write_tree_labels(node, labels, sdir, self%entry_rows)
        call register_tree_maps(sdir, 2)
        node%project_file = sdir
        l_seeded = .true.

    contains

        subroutine tail_seeds( maps, halves )
            use simple_srch_sort_loc, only: hpsort
            integer, allocatable, intent(out) :: maps(:), halves(:)
            integer, allocatable :: pinds(:), rows(:), ord(:)
            real,    allocatable :: zq(:,:), key(:), z(:)
            type(string) :: cfile
            integer      :: n, nt, j
            cfile = get_fpath(fit)//'flex_pca_coordinates.txt'
            call read_flex_coords(cfile%to_char(), pinds, zq)
            allocate(z(size(self%entry_rows)), source=0.)
            do j = 1, size(pinds)
                if( pinds(j) >= 1 .and. pinds(j) <= size(z) ) z(pinds(j)) = zq(j,1)
            end do
            rows = pack([(j, j=1,size(z))], self%entry_rows)
            n    = size(rows)
            nt   = min(15000, n / 6)
            key  = z(rows)
            ord  = [(j, j=1,n)]
            call hpsort(key, ord)
            allocate(maps(size(z)), halves(size(z)), source=0)
            halves(rows(ord(:n/2)))   = 1
            halves(rows(ord(n/2+1:))) = 2
            maps(rows(ord(:nt)))      = 1
            maps(rows(ord(n-nt+1:)))  = 2
        end subroutine tail_seeds

    end subroutine seed_node

    ! the node's split refinement from its two seed maps and poses: stage A at lp_a/box_a, then stage B at lp_b/box_b
    subroutine refine_node( self, params, cline, inode, node )
        class(flex_tree_strategy), intent(inout) :: self
        type(parameters),          intent(in)    :: params
        class(cmdline),            intent(in)    :: cline
        integer,                   intent(in)    :: inode
        type(flex_tree_node),      intent(inout) :: node
        logical :: l_done
        call self%refine_stage(params, cline, inode, node, 'stageA', self%lp_a, self%box_a, 2500, 3, l_done)
        if( l_done ) return
        ! stage B starts from the stage-A states reconstructed from all their rows at its box (recB)
        call self%rec_stage(params, inode, node, 'recB', self%box_b)
        call self%refine_stage(params, cline, inode, node, 'stageB', self%lp_b, self%box_b, 5000, 3, l_done)
    end subroutine refine_node

    ! One ordinary hard-label multistate refine3D stage from the node's state maps and poses; the node moves to its project.
    ! l_done: the node holds no state map to refine (no stage was run)
    subroutine refine_stage( self, params, cline, inode, node, stage, lp, box_crop, nspace, maxits, l_done, npeaks, volrec )
        use simple_string_utils,              only: int2str
        use simple_flex_tree_project_gateway, only: prepare_tree_refine
        class(flex_tree_strategy),  intent(inout) :: self
        type(parameters),           intent(in)    :: params
        class(cmdline),             intent(in)    :: cline
        integer,                    intent(in)    :: inode, box_crop, nspace, maxits
        type(flex_tree_node),       intent(inout) :: node
        character(len=*),           intent(in)    :: stage
        real,                       intent(in)    :: lp
        logical,                    intent(out)   :: l_done
        integer,          optional, intent(in)    :: npeaks
        character(len=*), optional, intent(in)    :: volrec
        character(len=24), parameter   :: keys(*) = [character(len=24) :: &
            'nspace_sub', 'trs', 'ml_reg', 'automsk', 'filt_mode', 'athres_cont']
        type(cmdline),     allocatable :: refine_cline
        type(string),      allocatable :: volumes(:)
        type(string) :: directory, project
        integer      :: i
        logical      :: l_sdone
        directory = self%stage_directory(inode, stage, l_sdone)
        project   = directory%to_char()//'/refine.simple'
        call prepare_tree_refine(node, project, volumes, l_write=.not. l_sdone)
        l_done = size(volumes) == 0
        if( l_done ) return
        if( .not. l_sdone )then
            allocate(refine_cline)
            call self%stage_command(params, project, 'refine3D', refine_cline)
            call refine_cline%set('refine', 'prob_neigh')
            call refine_cline%set('prob_neigh_mode', 'geom')
            call refine_cline%set('multivol_mode', 'input_oris_refine')
            call refine_cline%set('prob_beta', 10.)
            if( present(npeaks) ) call refine_cline%set('npeaks_inpl', npeaks)
            if( present(volrec) ) call refine_cline%set('volrec', volrec)
            call refine_cline%set('center', 'no')
            call refine_cline%set('trail_rec', 'no')
            call refine_cline%set('m_estimator', 'no')
            call refine_cline%set('objfun', 'euclid')
            ! unmasked references: the node mask kept fewer closed rows together on the closed lineage (clin21 vs clin19)
            do i = 1, size(keys)
                call refine_cline%copy_arg(cline, trim(keys(i)))
            enddo
            call refine_cline%set('lp', lp)
            call refine_cline%set('box_crop', box_crop)
            call refine_cline%set('nspace', nspace)
            call refine_cline%set('maxits', maxits)
            call refine_cline%set('nstates', size(volumes))
            do i = 1, size(volumes)
                call refine_cline%set('vol'//int2str(i), volumes(i))
            enddo
            call self%execute_stage(self%refine_runner, refine_cline, directory)
            call refine_cline%kill
        endif
        node%project_file = project
        if( allocated(node%project_states) ) deallocate(node%project_states)
    end subroutine refine_stage

    ! A reconstruct3D stage at box_crop (0 = the full box): the maps of the node's states, or of labels (one per project
    ! row) over the node's entry rows; the maps are registered as the stage project's state volumes and the node moves to it.
    subroutine rec_stage( self, params, inode, node, stage, box_crop, labels )
        use simple_flex_tree_project_gateway, only: prepare_tree_refine, write_tree_labels, register_tree_maps
        class(flex_tree_strategy), intent(inout) :: self
        type(parameters),          intent(in)    :: params
        integer,                   intent(in)    :: inode, box_crop
        type(flex_tree_node),      intent(inout) :: node
        character(len=*),          intent(in)    :: stage
        integer, optional,         intent(in)    :: labels(:)
        type(cmdline), allocatable :: rec_cline
        type(string),  allocatable :: volumes(:)
        type(string) :: directory, project
        integer      :: nmaps
        logical      :: l_sdone
        directory = self%stage_directory(inode, stage, l_sdone)
        project   = directory%to_char()//'/rec.simple'
        if( present(labels) )then
            if( .not. l_sdone ) call write_tree_labels(node, labels, project, self%entry_rows)
            nmaps = maxval([0, labels])
        else
            call prepare_tree_refine(node, project, volumes, l_write=.not. l_sdone)
            nmaps = size(volumes)
        endif
        if( .not. l_sdone )then
            allocate(rec_cline)
            call self%stage_command(params, project, 'reconstruct3D', rec_cline)
            call rec_cline%set('nstates', nmaps)
            if( box_crop > 0 ) call rec_cline%set('box_crop', box_crop)
            call rec_cline%set('ml_reg', 'no')
            call rec_cline%set('postprocess', 'no')
            call self%execute_stage(self%rec_runner, rec_cline, directory)
            call rec_cline%kill
        endif
        call register_tree_maps(project, nmaps)
        node%project_file = project
        if( allocated(node%project_states) ) deallocate(node%project_states)
    end subroutine rec_stage

    ! Branching is determined by occupied states, with no fixed binary-tree assumption.
    subroutine split_node( self, node, decision, children )
        use simple_flex_tree_project_gateway, only: split_tree_states
        class(flex_tree_strategy),         intent(in)    :: self
        type(flex_tree_node),              intent(inout) :: node
        type(flex_tree_decision),          intent(out)   :: decision
        type(flex_tree_node), allocatable, intent(out)   :: children(:)
        call split_tree_states(node, decision, children)
    end subroutine split_node

    ! a finished stage (its done marker) is reused; an unfinished one is moved aside and started afresh; inode 0 is the tree's own
    function stage_directory( self, inode, stage, l_done ) result( directory )
        use simple_string_utils, only: int2str
        use simple_syslib,       only: simple_mkdir, dir_exists, file_exists, simple_rename
        class(flex_tree_strategy), intent(in)  :: self
        integer,                   intent(in)  :: inode
        character(len=*),          intent(in)  :: stage
        logical,                   intent(out) :: l_done
        type(string) :: directory
        integer      :: k
        if( inode > 0 )then
            directory = self%node_dir(inode)//'/'//stage
        else
            directory = self%workdir//'/'//stage
        endif
        l_done = file_exists(directory//'/'//STEP_DONE)
        if( l_done ) return
        if( dir_exists(directory) )then
            k = 1
            do while( dir_exists(directory//'_aborted'//int2str(k)) )
                k = k + 1
            enddo
            call simple_rename(directory, directory//'_aborted'//int2str(k))
        endif
        call simple_mkdir(directory)
    end function stage_directory

    ! Fresh commands avoid inheriting tree mode, resume flags or a parent's partition range.
    subroutine stage_command( self, params, project, program, cline )
        use simple_parameters, only: parameters
        use simple_cmdline,    only: cmdline
        class(flex_tree_strategy), intent(in)    :: self
        type(parameters),          intent(in)    :: params
        type(string),              intent(in)    :: project
        character(len=*),          intent(in)    :: program
        type(cmdline),             intent(inout) :: cline
        integer :: np
        call cline%set('prg', program)
        call cline%set('projfile', project)
        call cline%set('mkdir', 'no')
        call cline%set('oritype', 'ptcl3D')
        np = self%node_np
        if( np == 0 )then
            np = rows_nparts(params, self%nrows)
            if( self%ncores > 0 .and. np > 1 ) np = max(1, min(np, self%ncores / params%nthr))
        endif
        if( np > 1 .or. (np == 1 .and. .not. params%l_distr_worker) ) call cline%set('nparts', np)
        call cline%set('nthr', merge(self%part_nthr, params%nthr, self%part_nthr > 0))
        if( self%maxthr > 0 ) call cline%set('nthr', min(cline%get_iarg('nthr'), self%maxthr))
        call cline%set('qsys_name', trim(params%qsys_name))
        call cline%set('pgrp', trim(params%pgrp))
        call cline%set('mskdiam', params%mskdiam)
    end subroutine stage_command

    ! Each full command owns its builder and may use shared-memory or distributed workers.
    subroutine execute_stage( runner, cline, directory )
        use simple_commander_base, only: commander_base
        use simple_cmdline,        only: cmdline
        use simple_syslib,         only: simple_getcwd, simple_chdir, simple_touch
        use simple_defs,           only: CWD_GLOB, CWD_GLOB_ORIG, nthr_glob
        use omp_lib,               only: omp_get_max_threads, omp_set_num_threads
        class(commander_base), intent(inout) :: runner
        type(cmdline),         intent(inout) :: cline
        type(string),          intent(in)    :: directory
        character(len=:), allocatable :: previous_global, previous_origin
        type(string) :: previous_cwd
        integer      :: nthr, previous_nthr_glob
        call simple_getcwd(previous_cwd)
        if( allocated(CWD_GLOB) ) previous_global = CWD_GLOB
        if( allocated(CWD_GLOB_ORIG) ) previous_origin = CWD_GLOB_ORIG
        nthr = omp_get_max_threads()
        previous_nthr_glob = nthr_glob
        call simple_chdir(directory)
        CWD_GLOB = directory%to_char()
        call runner%execute(cline)
        call simple_touch(directory//'/'//STEP_DONE)
        call simple_chdir(previous_cwd)
        if( allocated(CWD_GLOB) ) deallocate(CWD_GLOB)
        if( allocated(CWD_GLOB_ORIG) ) deallocate(CWD_GLOB_ORIG)
        if( allocated(previous_global) ) CWD_GLOB = previous_global
        if( allocated(previous_origin) ) CWD_GLOB_ORIG = previous_origin
        call omp_set_num_threads(nthr)
        nthr_glob = previous_nthr_glob
    end subroutine execute_stage

    ! a distributed node (or, with l_job, the distributed controller) runs the step as its own queue job at nthr; else in process
    subroutine run_stage( self, params, runner, cline, directory, exec_bin, mem, l_job )
        use simple_qsys_env,       only: qsys_env
        use simple_qsys_async_job, only: qsys_async_job, ASYNC_JOB_DONE, ASYNC_JOB_FAILED
        use simple_syslib,         only: simple_touch
        use simple_string_utils,   only: int2str
        class(flex_tree_strategy), intent(in)    :: self
        type(parameters),          intent(in)    :: params
        class(commander_base),     intent(inout) :: runner
        type(cmdline),             intent(inout) :: cline
        type(string),              intent(in)    :: directory
        character(len=*),          intent(in)    :: exec_bin
        integer,                   intent(in)    :: mem
        logical, optional,         intent(in)    :: l_job
        type(qsys_env)       :: qenv
        type(qsys_async_job) :: job
        type(string)         :: flog
        integer              :: st
        logical              :: l_queue
        l_queue = params%l_distr_worker .and. self%node_np > 1
        if( present(l_job) ) l_queue = l_queue .or. l_job
        if( .not. l_queue )then
            call execute_stage(runner, cline, directory)
            return
        endif
        call qenv%new(params, 1, exec_bin=string(exec_bin), qsys_nthr=params%nthr)
        call qenv%qdescr%set('job_memory_per_task', int2str(mem))
        call job%start(qenv, cline, directory, 'stage')
        do
            st = job%status()
            if( st == ASYNC_JOB_DONE ) exit
            if( st == ASYNC_JOB_FAILED )then
                flog = job%get_log()
                THROW_HARD('FLEX tree stage job failed; see '//flog%to_char())
            endif
            call sleep(POLL_SECS)
        enddo
        call simple_touch(directory//'/'//STEP_DONE)
        call job%kill
        call qenv%kill
    end subroutine run_stage

    integer function rows_nparts( params, nrows ) result( np )
        type(parameters), intent(in) :: params
        integer,          intent(in) :: nrows
        np = 0
        if( params%nparts > 1 ) np = min(params%nparts, max(1, nrows / PTCLS_PER_PART))
    end function rows_nparts

    integer function wide_mem( params, nrows )
        type(parameters), intent(in) :: params
        integer,          intent(in) :: nrows
        wide_mem = max(MEM_WIDE_MIN, nint(1.5 * (1000. + 1.e-6 * real(nrows) * real(params%box)**2)))
    end function wide_mem

    ! a node's parts, the cores and memory of its own job and its cost (the cores it and its jobs hold at once) under the cap
    subroutine node_plan( params, nrows, ncores, maxthr, memcap, np, ncpu, mem, ncost, nmem )
        type(parameters), intent(in)  :: params
        integer,          intent(in)  :: nrows, ncores, maxthr, memcap
        integer,          intent(out) :: np, ncpu, mem, ncost, nmem
        integer :: wide, nthr
        nthr = min(params%nthr, maxthr)
        np   = max(1, rows_nparts(params, nrows))
        wide = min(merge(max(params%nthr, FLEX_MASTER_NTHR), params%nthr, nrows >= FLEX_WIDE_PTCLS), maxthr)
        np   = min(np, (ncores - NODE_CTL_NTHR - wide) / nthr)
        if( memcap > 0 ) np = min(np, (memcap - MEM_CTL) / MEM_PART - 1)
        if( np > 1 )then
            ncpu  = NODE_CTL_NTHR
            mem   = MEM_CTL
            ncost = NODE_CTL_NTHR + wide + np * nthr
            nmem  = MEM_CTL + (np + 1) * MEM_PART
        else
            np    = 1
            ncpu  = min(merge(max(params%nthr, NODE_MAX_NTHR), params%nthr, nrows >= PTCLS_PER_PART / 2), maxthr)
            mem   = wide_mem(params, nrows)
            ncost = ncpu
            nmem  = mem
        endif
    end subroutine node_plan

    ! the memory cap: under a local queue the machine's (the job's allocation inside slurm); none under a scheduler, whose
    ! memory requests bound the jobs
    integer function tree_memcap( params ) result( mb )
        use, intrinsic :: iso_c_binding, only: c_int64_t
        use simple_syslib,               only: get_node_mem_total_bytes
        use simple_string_utils,         only: str2int
        type(parameters), intent(in) :: params
        character(len=32)  :: v
        integer(c_int64_t) :: b
        integer            :: envlen, io, n
        mb = 0
        if( trim(params%qsys_name) /= 'local' ) return
        b  = get_node_mem_total_bytes()
        if( b > 0 ) mb = int(b / 1000000_c_int64_t)
        call get_environment_variable('SLURM_MEM_PER_NODE', v, envlen)
        if( envlen > 0 )then
            n = str2int(trim(v), io)
            if( io == 0 .and. n > 0 ) mb = merge(min(mb, n), n, mb > 0)
        endif
    end function tree_memcap

    ! the core cap: what the parts would hold (nparts x nthr), or a local queue's machine (its allocation inside slurm)
    subroutine tree_cores( params, ncores, maxthr )
        !$ use omp_lib,          only: omp_get_num_procs
        use simple_string_utils, only: str2int
        type(parameters), intent(in)  :: params
        integer,          intent(out) :: ncores, maxthr
        character(len=32) :: v
        integer           :: nproc, n, envlen, io
        nproc = huge(1)
        if( trim(params%qsys_name) == 'local' )then
            nproc = 1
            !$ nproc = omp_get_num_procs()
            call get_environment_variable('SLURM_CPUS_ON_NODE', v, envlen)
            if( envlen > 0 )then
                n = str2int(trim(v), io)
                if( io == 0 .and. n > 0 ) nproc = min(nproc, n)
            endif
        endif
        ncores = merge(nproc, max(1, params%nparts) * params%nthr, trim(params%qsys_name) == 'local')
        maxthr = max(1, min(ncores, nproc))
    end subroutine tree_cores

    function get_tree( self ) result( tree )
        class(flex_tree_strategy), intent(in) :: self
        type(flex_tree) :: tree
        if( .not. self%initialized ) THROW_HARD('FLEX tree strategy is not initialized')
        tree = self%tree
    end function get_tree

    ! Commit only the assessed outcome; child creation invalidates the stored parent decision.
    subroutine apply_node_decision( self, inode, node, decision, children )
        class(flex_tree_strategy),         intent(inout) :: self
        integer,                           intent(in)    :: inode
        type(flex_tree_node),              intent(inout) :: node
        type(flex_tree_decision),          intent(in)    :: decision
        type(flex_tree_node), allocatable, intent(in)    :: children(:)
        integer :: ichild, child_id
        select case( decision%outcome )
            case(TREE_SPLIT)
                if( .not. allocated(children) ) THROW_HARD('An accepted split needs child payloads')
                if( size(children) < 2 ) THROW_HARD('An accepted split needs at least two children')
                do ichild = 1, size(children)
                    if( children(ichild)%project_file%is_blank() ) THROW_HARD('A split child needs a project reference')
                    if( allocated(children(ichild)%decision) )then
                        if( children(ichild)%decision%outcome /= TREE_UNASSESSED )then
                            THROW_HARD('A new split child must be unassessed')
                        endif
                    endif
                enddo
                do ichild = 1, size(children)
                    child_id = self%tree%add_child(inode)
                    call self%tree%set_node(child_id, children(ichild))
                enddo
            case(TREE_LEAF, TREE_JUNK)
                if( allocated(children) )then
                    if( size(children) /= 0 ) THROW_HARD('A terminal node cannot create children')
                endif
            case default
                THROW_HARD('Split assessment must return SPLIT, LEAF or JUNK')
        end select
        if( allocated(node%decision) ) deallocate(node%decision)
        allocate(node%decision, source=decision)
        call self%tree%set_node(inode, node)
    end subroutine apply_node_decision

    ! A node below maxdepth (the root is depth 1), or a child under minpop, is committed as a leaf without a run; both tree
    ! loops ask here (a node job that only reported the leaf failed at exit: a worker may not write the project).
    subroutine depth_leaf( self, params, inode, node, nrows, l_leaf )
        class(flex_tree_strategy), intent(inout) :: self
        type(parameters),          intent(in)    :: params
        integer,                   intent(in)    :: inode, nrows
        type(flex_tree_node),      intent(inout) :: node
        logical,                   intent(out)   :: l_leaf
        type(flex_tree_node), allocatable :: children(:)
        type(flex_tree_decision) :: decision
        integer                  :: depth, j
        depth = 1
        j     = self%tree%get_parent(inode)
        do while( j > 0 )
            depth = depth + 1
            j     = self%tree%get_parent(j)
        enddo
        decision%reason = 'Below maxdepth'
        l_leaf = params%maxdepth > 0 .and. depth > params%maxdepth
        if( .not. l_leaf .and. inode > 1 .and. nrows < self%minpop )then
            l_leaf          = .true.
            decision%reason = 'Below minpop'
        endif
        if( .not. l_leaf ) return
        decision%outcome = TREE_LEAF
        allocate(children(0))
        call self%apply_node_decision(inode, node, decision, children)
    end subroutine depth_leaf

    subroutine tree_finalize_run( self, params )
        class(flex_tree_strategy), intent(inout) :: self
        type(parameters),          intent(in)    :: params
        if( .not. self%initialized ) THROW_HARD('FLEX tree strategy is not initialized')
        if( .not. self%completed ) THROW_HARD('Cannot publish an incomplete FLEX tree')
        ! a node job leaves the delivery to the tree's own process
        if( params%l_distr_worker ) return
        call self%publish_results(params)
    end subroutine tree_finalize_run

    ! The leaves: tree_leaves.txt (leaf, node, particles, name, map), tree_labels.txt (one leaf per project row, 0 = none)
    ! and their maps at the full box, reconstructed in batches of at most MAXS leaves (stages leaves, leaves2, ...).
    subroutine publish_results( self, params )
        use simple_defs,                      only: MAXS, logfhandle
        use simple_string_utils,              only: int2str, int2str_pad
        use simple_syslib,                    only: dir_exists, simple_rmdir, del_file
        use simple_refine3D_fnames,           only: refine3D_state_vol_fname, refine3D_rec_raw_accum_fname
        use simple_flex_tree_project_gateway, only: tree_node_source_rows, tree_row_halves, write_tree_labels, register_tree_maps, &
            &write_tree_leaves, set_tree_sigma2
        class(flex_tree_strategy), intent(inout) :: self
        type(parameters),          intent(in)    :: params
        type(flex_tree_node), allocatable :: leaves(:)
        type(string),         allocatable :: names(:), maps(:)
        integer,              allocatable :: ids(:), labels(:), counts(:), eo(:), keep(:), newidx(:), blabels(:)
        logical,              allocatable :: rows(:)
        type(cmdline),        allocatable :: rec_cline
        type(flex_tree_node) :: node, src
        type(string)         :: directory, project
        integer              :: i, l, nleaf, nover, nhalf, b, lo, hi, nb
        logical              :: l_sdone
        call set_tree_sigma2(string(''))
        allocate(leaves(0), ids(0))
        do i = 1, self%tree%get_nnodes()
            node = self%tree%get_node(i)
            if( .not. allocated(node%decision) ) cycle
            if( node%decision%outcome /= TREE_LEAF ) cycle
            leaves = [leaves, node]
            ids    = [ids, i]
        enddo
        ! every leaf's rows in node order; a row claimed twice stays with the first leaf, a leaf left without rows is dropped
        src%project_file = self%tree%get_source_project()
        eo = tree_row_halves(src%project_file)
        allocate(labels(size(eo)), source=0)
        nover = 0
        do l = 1, size(leaves)
            rows  = tree_node_source_rows(leaves(l), size(labels))
            nover = nover + count(rows .and. labels > 0)
            where( rows .and. labels == 0 ) labels = l
        enddo
        ! a leaf needs rows in both halves for its map: one without is left out with its rows in no leaf, so the leaf numbers
        ! of the table, the labels and the project's states agree
        counts = [(count(labels == l), l=1,size(leaves))]
        keep   = pack([(l, l=1,size(leaves))], [(any(labels == l .and. eo == 0) .and. any(labels == l .and. eo == 1), &
            &l=1,size(leaves))])
        nleaf  = size(keep)
        nhalf  = count(counts > 0) - nleaf
        allocate(newidx(0:size(leaves)), source=0)
        newidx(keep) = [(l, l=1,nleaf)]
        labels = newidx(labels)
        ids    = ids(keep)
        counts = [(count(labels == l), l=1,nleaf)]
        allocate(names(nleaf), maps(nleaf))
        do l = 1, nleaf
            names(l) = leaves(keep(l))%name
        enddo
        do b = 1, (nleaf + MAXS - 1) / MAXS
            lo = (b - 1) * MAXS + 1
            hi = min(b * MAXS, nleaf)
            nb = hi - lo + 1
            blabels = [(merge(labels(i) - lo + 1, 0, labels(i) >= lo .and. labels(i) <= hi), i=1,size(labels))]
            if( b == 1 )then
                directory = self%stage_directory(0, 'leaves', l_sdone)
            else
                directory = self%stage_directory(0, 'leaves'//int2str(b), l_sdone)
            endif
            project = directory%to_char()//'/rec.simple'
            if( .not. l_sdone )then
                call write_tree_labels(src, blabels, project)
                self%nrows = count(blabels > 0)
                allocate(rec_cline)
                call self%stage_command(params, project, 'reconstruct3D', rec_cline)
                call rec_cline%delete('nparts')
                call rec_cline%set('nstates', nb)
                call rec_cline%set('ml_reg', 'no')
                call self%run_stage(params, self%rec_runner, rec_cline, directory, 'simple_exec', wide_mem(params, self%nrows), &
                    &l_job=self%l_controller)
                call rec_cline%kill
                deallocate(rec_cline)
                do l = 1, nb
                    call del_file(directory//'/'//refine3D_rec_raw_accum_fname(l, 1, 1, 'even'))
                    call del_file(directory//'/'//refine3D_rec_raw_accum_fname(l, 1, 1, 'odd'))
                enddo
            endif
            call register_tree_maps(project, nb)
            do l = lo, hi
                maps(l) = directory//'/'//refine3D_state_vol_fname(l - lo + 1)
            enddo
        enddo
        call write_tree_leaves(self%workdir//'/'//LEAF_TABLE, self%workdir//'/'//LEAF_LABELS, ids, counts, names, maps, labels)
        write(logfhandle,'(A,I0,A,I0,A,I0,A)') '>>> FLEX TREE delivered ', nleaf, ' leaves holding ', count(labels > 0), &
            &' of ', size(labels), ' rows: '//LEAF_TABLE//', '//LEAF_LABELS//' and the full-box leaf maps (stage leaves)'
        if( nhalf > 0 ) write(logfhandle,'(A,I0,A)') '>>> FLEX TREE ', nhalf, &
            &' leaves held rows in one half only: left out, their rows in no leaf'
        if( nover > 0 ) write(logfhandle,'(A,I0,A)') '>>> FLEX TREE WARNING: ', nover, &
            &' rows were in two leaves; each stays with the first'
        do i = 1, self%tree%get_nnodes()
            directory = self%workdir%to_char()//'/node_'//int2str_pad(i, 6)
            if( dir_exists(directory) ) call simple_rmdir(directory)
        enddo
        write(logfhandle,'(A)') '>>> FLEX TREE removed the node folders; kept the leaves, '//LEAF_TABLE//', '//LEAF_LABELS// &
            &' and '//TREE_STATE
    end subroutine publish_results

    ! Release only strategy-owned state; the caller releases its project and builder.
    subroutine tree_cleanup( self )
        class(flex_tree_strategy), intent(inout) :: self
        if( allocated(self%tree) )then
            call self%tree%kill
            deallocate(self%tree)
        endif
        call self%workdir%kill
        self%initialized = .false.
        self%completed   = .false.
    end subroutine tree_cleanup

    function tree_end_message( self ) result( msg )
        class(flex_tree_strategy), intent(in) :: self
        character(len=:), allocatable :: msg
        msg = '**** SIMPLE_FLEX_PCA TREE NORMAL STOP ****'
    end function tree_end_message

end module simple_flex_tree_strategy
