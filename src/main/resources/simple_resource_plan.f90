!@descr: the resource plan of a run: lanes, threads, cores, shares and part count from an allowance and demands
! The rule: as many lanes as memory holds, each with a team of at least RES_LANE_MIN_NTHR threads; the cores split
! evenly over the lanes; GPU lanes first, as many as host and device memory hold, the other lanes on the CPU. The
! master reserves no cores: it and the lanes compute in turn, so each has the whole allowance. A lane is admitted
! only while its charged estimate (the safety factor times the estimate, plus the MLX cache limit on a GPU lane) fits
! the headroom.
module simple_resource_plan
use, intrinsic :: iso_fortran_env, only: int64, real64
use simple_cmdline,                only: cmdline
use simple_error,                  only: simple_exception
use simple_node,                   only: allowance
use simple_resource_demand,        only: demand
use simple_allocation_record,      only: allocation_record, allocation_stem
implicit none

public :: resource_plan, check_plan_keys, most_lanes
public :: PLAN_FITS, PLAN_NO_CORES, PLAN_NO_MEMORY
private
#include "simple_local_flags.inc"

integer, parameter :: PLAN_FITS = 0, PLAN_NO_CORES = 1, PLAN_NO_MEMORY = 2

type :: resource_plan
    private
    character(len=:), allocatable :: why                      ! what did not fit, empty when the plan fits
    integer(int64)                :: spare          = 0       ! host bytes each lane has above its charged estimate
    integer(int64)                :: device_share   = 0       ! device bytes of each GPU lane, its MLX cache limit included
    integer(int64)                :: cache_limit    = 0       ! the MLX cache limit of each GPU lane
    integer(int64)                :: charged_cpu    = 0       ! a CPU lane's charged host estimate
    integer(int64)                :: charged_gpu    = 0       ! a GPU lane's (host, and device on shared memory)
    integer(int64)                :: charged_master = 0
    integer(int64)                :: charged_device = 0       ! a GPU lane's charged device demand, its cache limit included
    integer(int64)                :: device_total   = 0       ! the allowance's device bytes
    integer(int64)                :: headroom       = 0       ! the host bytes the plan was made against
    integer                       :: nlanes         = 0
    integer                       :: ngpu           = 0       ! the GPU lanes: the first ngpu of the lanes
    integer                       :: nadmitted      = 0
    integer                       :: nparts         = 0
    integer                       :: team           = 0       ! threads of a lane
    integer                       :: ncores         = 0       ! the allowance's cores: the master's threads
    integer                       :: batch          = 0
    integer                       :: status         = PLAN_NO_CORES
    logical                       :: l_shared       = .false. ! the GPU's memory is the host's
    logical                       :: exists         = .false.
  contains
    procedure :: new
    procedure :: admit
    procedure :: fits
    procedure :: why_not
    procedure :: lanes
    procedure :: gpu_lanes
    procedure :: admitted
    procedure :: parts
    procedure :: lane_threads
    procedure :: master_threads
    procedure :: lane_core_first
    procedure :: lane_on_gpu
    procedure :: lane_host_bytes
    procedure :: lane_device_bytes
    procedure :: batch_size
    procedure :: on_gpu
    procedure :: allocation
    procedure :: fill_lanes
    procedure :: describe
    procedure :: consistent
    procedure :: kill
end type resource_plan

interface
    module subroutine run_all_resource_plan_tests()
    end subroutine run_all_resource_plan_tests
end interface
public :: run_all_resource_plan_tests

contains

    !> the most lanes the allowance's cores give: teams of at least RES_LANE_MIN_NTHR threads, one lane on a
    !! smaller node
    integer function most_lanes( allowed )
        use simple_defs_resources, only: RES_LANE_MIN_NTHR
        class(allowance), intent(in) :: allowed
        most_lanes = max(1, allowed%cores() / RES_LANE_MIN_NTHR)
        if( allowed%cores() < 1 ) most_lanes = 0
    end function most_lanes

    !> the plan of nlanes lanes from the allowance: the cores split evenly over the lanes, then as many GPU lanes as
    !! host and device memory hold (none unless the step has a GPU route, l_gpu_route, and the allowance a GPU), the
    !! others on the CPU. The demands are a part's on a CPU lane and on a GPU lane at the lanes' team, and the
    !! master's; s_part and s_master are the safety factors of the roles; a part's batch is at most nptcls_part.
    !! The plan does not fit when the lanes outnumber the cores or their charged estimates exceed the headroom: the
    !! caller then asks for fewer lanes, from most_lanes down
    subroutine new( self, allowed, nlanes, part_cpu, part_gpu, master, s_part, s_master, nptcls_part, l_gpu_route )
        use simple_defs_resources, only: RES_PARTS_PER_LANE, RES_GPU_RESERVE_BYTES
        use simple_defs,           only: BATCHTHRSZ
        use simple_string_utils,   only: int2str
        class(resource_plan), intent(inout) :: self
        class(allowance),     intent(in)    :: allowed
        integer,              intent(in)    :: nlanes
        class(demand),        intent(in)    :: part_cpu, part_gpu, master
        real,                 intent(in)    :: s_part, s_master
        integer,              intent(in)    :: nptcls_part
        logical,              intent(in)    :: l_gpu_route
        integer(int64) :: avail, dev_part, need
        integer        :: ngpu
        logical        :: l_gpu
        call self%kill
        self%exists   = .true.
        self%ncores   = allowed%cores()
        self%headroom = allowed%host_bytes()
        if( nlanes < 1 .or. nlanes > self%ncores )then
            self%status = PLAN_NO_CORES
            self%why    = 'no lane fits the cores'
            return
        endif
        l_gpu         = l_gpu_route .and. allowed%gpus() > 0
        self%l_shared = l_gpu .and. allowed%shares_host()
        self%team     = self%ncores / nlanes
        ! the batch: the route's preferred batch, at most the part's particles
        self%batch    = max(1, min(nptcls_part, self%team * BATCHTHRSZ))
        ! the master holds its memory while the parts run
        self%charged_master = charge(s_master, master%host_bytes(0, self%ncores) + &
            &merge(master%device_bytes(0), 0_int64, allowed%shares_host()))
        avail            = self%headroom - self%charged_master
        self%charged_cpu = charge(s_part, part_cpu%host_bytes(self%batch, self%team))
        ngpu             = 0
        if( l_gpu )then
            dev_part = part_gpu%device_bytes(self%batch)
            ! a GPU lane's MLX cache limit: one more working set of its device demand
            self%cache_limit    = dev_part
            self%charged_device = charge(s_part, dev_part) + self%cache_limit
            self%device_total   = allowed%device_bytes()
            self%charged_gpu    = charge(s_part, part_gpu%host_bytes(self%batch, self%team))
            if( self%l_shared ) self%charged_gpu = self%charged_gpu + self%charged_device
            ! every GPU lane's device share holds its charged device demand and its cache
            ngpu = nlanes
            do while( ngpu > 0 )
                if( self%device_total / int(ngpu, int64) - RES_GPU_RESERVE_BYTES >= self%charged_device ) exit
                ngpu = ngpu - 1
            end do
        endif
        ! the lanes' charged estimates fit the headroom beside the master's; a GPU lane becomes a CPU lane while
        ! they do not
        do
            need = int(ngpu, int64) * self%charged_gpu + int(nlanes - ngpu, int64) * self%charged_cpu
            if( avail >= need .or. ngpu == 0 ) exit
            ngpu = ngpu - 1
        end do
        if( avail < need )then
            self%status = PLAN_NO_MEMORY
            self%why    = 'no layout of '//int2str(nlanes)//' lanes fits the headroom: a part is charged '// &
                &gb(self%charged_cpu)//' GB ('//part_cpu%largest_term(self%batch, self%team)// &
                &' the largest term) beside the master''s '//gb(self%charged_master)//' GB, against '// &
                &gb(self%headroom)//' GB'
            return
        endif
        self%status    = PLAN_FITS
        self%why       = ''
        self%nlanes    = nlanes
        self%ngpu      = ngpu
        self%nadmitted = nlanes
        self%nparts    = RES_PARTS_PER_LANE * nlanes
        self%spare     = (avail - need) / int(nlanes, int64)
        if( ngpu > 0 ) self%device_share = self%device_total / int(ngpu, int64) - RES_GPU_RESERVE_BYTES
    end subroutine new

    !> the lanes an iteration admits against the current headroom (host bytes) at its charged demands, in lane
    !! order (the GPU lanes first); never more than at the start. Returns the number admitted, 0 when none fits
    integer function admit( self, headroom, part_cpu, part_gpu, master, s_part, s_master )
        class(resource_plan), intent(inout) :: self
        integer(int64),       intent(in)    :: headroom
        class(demand),        intent(in)    :: part_cpu, part_gpu, master
        real,                 intent(in)    :: s_part, s_master
        integer(int64) :: charged_cpu, charged_gpu, charged_master
        charged_master = charge(s_master, master%host_bytes(0, self%ncores))
        charged_cpu    = charge(s_part, part_cpu%host_bytes(self%batch, self%team))
        charged_gpu    = charge(s_part, part_gpu%host_bytes(self%batch, self%team))
        if( self%l_shared ) charged_gpu = charged_gpu + charge(s_part, part_gpu%device_bytes(self%batch)) + self%cache_limit
        admit = self%nlanes
        do while( admit > 0 )
            if( headroom - charged_master >= int(min(admit, self%ngpu), int64) * charged_gpu + &
                &int(max(0, admit - self%ngpu), int64) * charged_cpu ) exit
            admit = admit - 1
        end do
        self%nadmitted = admit
    end function admit

    logical function fits( self )
        class(resource_plan), intent(in) :: self
        fits = self%status == PLAN_FITS
    end function fits

    function why_not( self ) result( why )
        class(resource_plan), intent(in) :: self
        character(len=:), allocatable :: why
        why = ''
        if( allocated(self%why) ) why = self%why
    end function why_not

    integer function lanes( self )
        class(resource_plan), intent(in) :: self
        lanes = self%nlanes
    end function lanes

    !> the GPU lanes: lanes 1 to gpu_lanes
    integer function gpu_lanes( self )
        class(resource_plan), intent(in) :: self
        gpu_lanes = self%ngpu
    end function gpu_lanes

    integer function admitted( self )
        class(resource_plan), intent(in) :: self
        admitted = self%nadmitted
    end function admitted

    integer function parts( self )
        class(resource_plan), intent(in) :: self
        parts = self%nparts
    end function parts

    integer function lane_threads( self )
        class(resource_plan), intent(in) :: self
        lane_threads = self%team
    end function lane_threads

    !> the master's threads: every core of the allowance (it computes only while no lane does)
    integer function master_threads( self )
        class(resource_plan), intent(in) :: self
        master_threads = self%ncores
    end function master_threads

    integer function lane_core_first( self, i )
        class(resource_plan), intent(in) :: self
        integer,              intent(in) :: i
        lane_core_first = (i - 1) * self%team
    end function lane_core_first

    logical function lane_on_gpu( self, i )
        class(resource_plan), intent(in) :: self
        integer,              intent(in) :: i
        lane_on_gpu = i >= 1 .and. i <= self%ngpu
    end function lane_on_gpu

    !> lane i's host bytes: its charged estimate and an even share of what the plan leaves
    integer(int64) function lane_host_bytes( self, i )
        class(resource_plan), intent(in) :: self
        integer,              intent(in) :: i
        lane_host_bytes = merge(self%charged_gpu, self%charged_cpu, self%lane_on_gpu(i)) + self%spare
    end function lane_host_bytes

    !> a GPU lane's device bytes
    integer(int64) function lane_device_bytes( self )
        class(resource_plan), intent(in) :: self
        lane_device_bytes = self%device_share
    end function lane_device_bytes

    integer function batch_size( self )
        class(resource_plan), intent(in) :: self
        batch_size = self%batch
    end function batch_size

    !> whether the plan has a GPU lane
    logical function on_gpu( self )
        class(resource_plan), intent(in) :: self
        on_gpu = self%ngpu > 0
    end function on_gpu

    !> lane i's allocation record; a GPU lane's names the GPU lanes admitted, which share the device
    subroutine allocation( self, i, rec )
        class(resource_plan),     intent(in)    :: self
        integer,                  intent(in)    :: i
        class(allocation_record), intent(inout) :: rec
        if( self%lane_on_gpu(i) )then
            call rec%new('gpu', self%team, self%lane_core_first(i), self%team, self%lane_host_bytes(i), self%device_share, &
                &self%cache_limit, min(self%nadmitted, self%ngpu), self%batch)
        else
            call rec%new('cpu', self%team, self%lane_core_first(i), self%team, self%lane_host_bytes(i), 0_int64, 0_int64, &
                &0, self%batch)
        endif
    end subroutine allocation

    !> the lane table of the controller: every lane with its kind, threads, cores and allocation record, the
    !! admitted ones taking parts, the records' file stem naming the iteration
    subroutine fill_lanes( self, table, iter )
        use simple_qsys_lanes, only: qsys_lanes
        class(resource_plan), intent(in)    :: self
        class(qsys_lanes),    intent(inout) :: table
        integer,              intent(in)    :: iter
        type(allocation_record) :: rec
        integer                 :: i
        call table%new(self%nlanes)
        do i = 1, self%nlanes
            call self%allocation(i, rec)
            call table%set_lane(i, merge('gpu', 'cpu', self%lane_on_gpu(i)), self%team, self%lane_core_first(i), self%team, &
                &rec%to_text())
        end do
        call table%set_admitted(self%nadmitted)
        call table%set_record_stem(allocation_stem(iter))
        call rec%kill
    end subroutine fill_lanes

    !> the plan in one log line
    function describe( self, iter ) result( line )
        use simple_string_utils, only: int2str
        class(resource_plan), intent(in) :: self
        integer,              intent(in) :: iter
        character(len=:), allocatable :: line, layout
        integer :: nadm_gpu, nadm_cpu
        nadm_gpu = min(self%nadmitted, self%ngpu)
        nadm_cpu = self%nadmitted - nadm_gpu
        layout   = ''
        if( self%ngpu > 0 ) layout = int2str(self%ngpu)//'x'//int2str(self%team)//' GPU'
        if( self%ngpu > 0 .and. self%nlanes > self%ngpu ) layout = layout//' + '
        if( self%nlanes > self%ngpu .or. self%nlanes == 0 )then
            layout = layout//int2str(self%nlanes - self%ngpu)//'x'//int2str(self%team)//' CPU'
        endif
        line = 'RESOURCES '//int2str(iter)//': '//layout//', parts '//int2str(self%nparts)//', admitted '// &
            &int2str(self%nadmitted)//', host '//gb(self%charged_master + int(nadm_gpu, int64) * self%charged_gpu + &
            &int(nadm_cpu, int64) * self%charged_cpu)//'/'//gb(self%headroom)//' GB, device '// &
            &gb(int(nadm_gpu, int64) * self%charged_device)//'/'//gb(self%device_total)//' GB'
    end function describe

    !> whether the plan holds together under the allowance: the lanes' teams within the cores, the GPU lanes among
    !! the lanes and within the device, the host shares within the headroom beside the master's, admitted lanes
    !! and parts as the plan says; why names the first breach
    logical function consistent( self, allowed, why )
        use simple_defs_resources, only: RES_PARTS_PER_LANE, RES_GPU_RESERVE_BYTES, RES_LANE_MIN_NTHR
        class(resource_plan),          intent(in)  :: self
        class(allowance),              intent(in)  :: allowed
        character(len=:), allocatable, intent(out) :: why
        integer(int64) :: shares
        integer        :: i
        consistent = .false.
        why = ''
        if( self%status /= PLAN_FITS ) then
            why = 'the plan does not fit'
            return
        endif
        if( self%nlanes < 1 .or. self%team < 1 )then
            why = 'no lane or no team'
            return
        endif
        if( self%nlanes * self%team > allowed%cores() )then
            why = 'more threads than the allowance has cores'
            return
        endif
        if( self%nlanes > 1 .and. self%team < RES_LANE_MIN_NTHR )then
            why = 'a team below the least threads of a lane'
            return
        endif
        if( self%master_threads() /= allowed%cores() )then
            why = 'the master''s threads are not the allowance''s cores'
            return
        endif
        if( self%ngpu < 0 .or. self%ngpu > self%nlanes .or. (self%ngpu > 0 .and. allowed%gpus() < 1) )then
            why = 'GPU lanes outside the lanes or without a GPU'
            return
        endif
        if( self%ngpu > 0 )then
            if( self%device_share < self%charged_device )then
                why = 'a device share is below the charged device demand'
                return
            endif
            if( int(self%ngpu, int64) * (self%device_share + RES_GPU_RESERVE_BYTES) > allowed%device_bytes() )then
                why = 'the device shares exceed the device'
                return
            endif
        endif
        shares = 0_int64
        do i = 1, self%nlanes
            if( self%lane_host_bytes(i) < merge(self%charged_gpu, self%charged_cpu, self%lane_on_gpu(i)) )then
                why = 'a host share is below the charged part'
                return
            endif
            shares = shares + self%lane_host_bytes(i)
        end do
        if( self%charged_master + shares > allowed%host_bytes() )then
            why = 'the host shares exceed the headroom'
            return
        endif
        if( self%nparts /= RES_PARTS_PER_LANE * self%nlanes .or. self%nadmitted > self%nlanes )then
            why = 'parts or admitted lanes differ from the lanes'
            return
        endif
        consistent = .true.
    end function consistent

    subroutine kill( self )
        class(resource_plan), intent(inout) :: self
        if( allocated(self%why) ) deallocate(self%why)
        self%spare          = 0
        self%device_share   = 0
        self%cache_limit    = 0
        self%charged_cpu    = 0
        self%charged_gpu    = 0
        self%charged_master = 0
        self%charged_device = 0
        self%device_total   = 0
        self%headroom       = 0
        self%nlanes         = 0
        self%ngpu           = 0
        self%nadmitted      = 0
        self%nparts         = 0
        self%team           = 0
        self%ncores         = 0
        self%batch          = 0
        self%status         = PLAN_NO_CORES
        self%l_shared       = .false.
        self%exists         = .false.
    end subroutine kill

    !> a master's command line under nparts=0: the plan owns the threads, the routes and the units, so nthr, mlx and
    !! ncunits are refused; the caps are ncpus and ngpus
    subroutine check_plan_keys( cline )
        class(cmdline), intent(in) :: cline
        if( .not. cline%defined('nparts') ) return
        if( cline%get_iarg('nparts') /= 0 ) return
        if( cline%defined('nthr') .or. cline%defined('mlx') .or. cline%defined('ncunits') )then
            THROW_HARD('nparts=0 plans threads, routes and units: cap them with ncpus and ngpus, not nthr, mlx or ncunits')
        endif
    end subroutine check_plan_keys

    ! safety times bytes
    pure integer(int64) function charge( s, nbytes )
        real,           intent(in) :: s
        integer(int64), intent(in) :: nbytes
        charge = int(real(max(1.0, s), real64) * real(max(0_int64, nbytes), real64), int64)
    end function charge

    ! bytes in GB of 10^9, one decimal
    function gb( nbytes ) result( str )
        integer(int64), intent(in) :: nbytes
        character(len=:), allocatable :: str
        character(len=16) :: buf
        write(buf,'(f0.1)') real(nbytes, real64) / 1.d9
        str = trim(buf)
        if( str(1:1) == '.' ) str = '0'//str
    end function gb

end module simple_resource_plan
