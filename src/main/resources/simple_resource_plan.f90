!@descr: the resource plan of a run: lanes, threads, cores, shares and part count from an allowance and demands
! The rule: every lane runs the route the mlx key names, the GPU or the CPU; as many lanes as memory holds; every
! lane the same team, the threads the command line gives or the cores divided evenly over the lanes, with what the
! division leaves over unused. The parts are of equal size and an iteration waits for the last one, so the run goes
! at the pace of its slowest part: lanes of two kinds or of unequal teams are never planned. The master reserves no
! cores: it and the lanes compute in turn, so each has the whole allowance. A lane is admitted only while its
! charged estimate (the safety factor times the estimate, plus the MLX cache limit on a GPU lane) fits the headroom.
module simple_resource_plan
use, intrinsic :: iso_fortran_env, only: int64, real64
use simple_cmdline,                only: cmdline
use simple_error,                  only: simple_exception
use simple_node,                   only: allowance
use simple_resource_demand,        only: demand
use simple_allocation_record,      only: allocation_record
implicit none

public :: resource_plan, check_plan_keys, most_lanes
public :: PLAN_FITS, PLAN_NO_CORES, PLAN_NO_MEMORY, PLAN_NO_GPU
private
#include "simple_local_flags.inc"

integer, parameter :: PLAN_FITS = 0, PLAN_NO_CORES = 1, PLAN_NO_MEMORY = 2, PLAN_NO_GPU = 3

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
    integer                       :: ngpu           = 0       ! the GPU lanes: every lane or none
    integer                       :: nadmitted      = 0
    integer                       :: nparts         = 0
    integer                       :: team           = 0       ! threads of a lane
    integer                       :: ncores         = 0       ! the allowance's cores: the master's threads
    integer                       :: batch          = 0
    integer                       :: status         = PLAN_NO_CORES
    logical                       :: l_shared       = .false. ! the GPU's memory is the host's
    logical                       :: l_team_given   = .false. ! the team is the command line's
    logical                       :: exists         = .false.
  contains
    procedure :: new
    procedure :: refuse
    procedure :: admit
    procedure :: fits
    procedure :: why_not
    procedure :: lanes
    procedure :: gpu_lanes
    procedure :: admitted
    procedure :: parts
    procedure :: lane_threads
    procedure :: master_threads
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

    ! the most lanes the allowance's cores give: teams of team threads where the command line gives them (team
    ! above 0), of at least RES_LANE_MIN_NTHR otherwise; one lane on a smaller node
    integer function most_lanes( allowed, team )
        use simple_defs_resources, only: RES_LANE_MIN_NTHR
        class(allowance),  intent(in) :: allowed
        integer, optional, intent(in) :: team
        integer :: least
        least = RES_LANE_MIN_NTHR
        if( present(team) )then
            if( team > 0 ) least = team
        endif
        most_lanes = max(1, allowed%cores() / least)
        if( allowed%cores() < 1 ) most_lanes = 0
    end function most_lanes

    ! the plan of nlanes lanes from the allowance, every lane on the GPU (l_gpu_route, which needs a GPU in the
    ! allowance) or every lane on the CPU. A lane's team is team where the command line gives it (above 0), the
    ! cores divided evenly over the lanes otherwise. The demands are a part's on a CPU lane and on a GPU lane at the
    ! lanes' team, and the master's; s_part and s_master are the safety factors of the roles; a part's batch is at
    ! most nptcls_part. The plan does not fit when the lanes' teams outnumber the cores, when the device does not
    ! hold a share for each lane or when their charged estimates exceed the headroom: the caller then asks for fewer
    ! lanes, from most_lanes down. One lane takes a given team larger than the cores as it is
    subroutine new( self, allowed, nlanes, part_cpu, part_gpu, master, s_part, s_master, nptcls_part, l_gpu_route, team )
        use simple_defs_resources, only: RES_PARTS_PER_LANE
        use simple_defs,           only: BATCHTHRSZ
        use simple_gpu_budget,     only: gpu_runtime_reserve
        use simple_string_utils,   only: int2str
        class(resource_plan), intent(inout) :: self
        class(allowance),     intent(in)    :: allowed
        integer,              intent(in)    :: nlanes
        class(demand),        intent(in)    :: part_cpu, part_gpu, master
        real,                 intent(in)    :: s_part, s_master
        integer,              intent(in)    :: nptcls_part
        logical,              intent(in)    :: l_gpu_route
        integer, optional,    intent(in)    :: team
        integer(int64) :: avail, dev_part, charged, reserve
        logical        :: l_gpu
        call self%kill
        self%exists   = .true.
        self%ncores   = allowed%cores()
        self%headroom = allowed%host_bytes()
        self%team     = allowed%team(nlanes)
        if( present(team) )then
            if( team > 0 )then
                self%team         = team
                self%l_team_given = .true.
            endif
        endif
        if( nlanes < 1 .or. self%ncores < 1 .or. (nlanes > 1 .and. nlanes * self%team > self%ncores) )then
            self%status = PLAN_NO_CORES
            self%why    = 'no lane fits the cores'
            return
        endif
        if( l_gpu_route .and. allowed%gpus() < 1 )then
            self%status = PLAN_NO_GPU
            self%why    = 'the GPU route without a usable GPU'
            return
        endif
        l_gpu         = l_gpu_route
        self%l_shared = l_gpu .and. allowed%shares_host()
        reserve       = gpu_runtime_reserve(allowed%shares_host())
        ! the batch: the route's preferred batch, at most the part's particles
        self%batch    = max(1, min(nptcls_part, self%team * BATCHTHRSZ))
        ! the master holds its memory while the parts run
        self%charged_master = charge(s_master, master%host_bytes(0, self%ncores) + &
            &merge(master%device_bytes(0), 0_int64, allowed%shares_host()))
        avail            = self%headroom - self%charged_master
        self%charged_cpu = charge(s_part, part_cpu%host_bytes(self%batch, self%team))
        charged          = self%charged_cpu
        if( l_gpu )then
            dev_part = part_gpu%device_bytes(self%batch)
            ! a GPU lane's MLX cache limit: one more working set of its device demand
            self%cache_limit    = dev_part
            self%charged_device = charge(s_part, dev_part) + self%cache_limit
            self%device_total   = allowed%device_bytes()
            self%charged_gpu    = charge(s_part, part_gpu%host_bytes(self%batch, self%team))
            if( self%l_shared ) self%charged_gpu = self%charged_gpu + self%charged_device
            charged = self%charged_gpu
            ! every GPU lane's device share holds its charged device demand and its cache
            if( self%device_total / int(nlanes, int64) - reserve < self%charged_device )then
                self%status = PLAN_NO_MEMORY
                self%why    = 'the GPU does not hold '//int2str(nlanes)//' part(s) at once: a part is charged '// &
                    &gb(self%charged_device)//' GB of its memory beside a reserve of '//gb(reserve)//' GB, against '// &
                    &gb(self%device_total)//' GB'
                return
            endif
        endif
        if( avail < int(nlanes, int64) * charged )then
            self%status = PLAN_NO_MEMORY
            self%why    = 'no layout of '//int2str(nlanes)//' lanes fits the headroom: a part is charged '// &
                &gb(charged)//' GB ('
            if( l_gpu )then
                self%why = self%why//part_gpu%largest_term(self%batch, self%team)
            else
                self%why = self%why//part_cpu%largest_term(self%batch, self%team)
            endif
            self%why = self%why//' the largest term) beside the master''s '//gb(self%charged_master)// &
                &' GB, against '//gb(self%headroom)//' GB'
            return
        endif
        self%status    = PLAN_FITS
        self%why       = ''
        self%nlanes    = nlanes
        self%ngpu      = merge(nlanes, 0, l_gpu)
        self%nadmitted = nlanes
        self%nparts    = RES_PARTS_PER_LANE * nlanes
        self%spare     = avail / int(nlanes, int64) - charged
        if( l_gpu ) self%device_share = self%device_total / int(nlanes, int64) - reserve
    end subroutine new

    ! a plan that cannot be made, and why
    subroutine refuse( self, status, why )
        class(resource_plan), intent(inout) :: self
        integer,              intent(in)    :: status
        character(len=*),     intent(in)    :: why
        call self%kill
        self%exists = .true.
        self%status = status
        self%why    = why
    end subroutine refuse

    ! the lanes an iteration admits against the current headroom (host bytes) at its charged demands; never more than
    ! at the start. Returns the number admitted, 0 when none fits
    integer function admit( self, headroom, part_cpu, part_gpu, master, s_part, s_master )
        class(resource_plan), intent(inout) :: self
        integer(int64),       intent(in)    :: headroom
        class(demand),        intent(in)    :: part_cpu, part_gpu, master
        real,                 intent(in)    :: s_part, s_master
        integer(int64) :: charged, charged_master
        charged_master = charge(s_master, master%host_bytes(0, self%ncores))
        if( self%on_gpu() )then
            charged = charge(s_part, part_gpu%host_bytes(self%batch, self%team))
            if( self%l_shared ) charged = charged + charge(s_part, part_gpu%device_bytes(self%batch)) + self%cache_limit
        else
            charged = charge(s_part, part_cpu%host_bytes(self%batch, self%team))
        endif
        admit = self%nlanes
        do while( admit > 0 )
            if( headroom - charged_master >= int(admit, int64) * charged ) exit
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

    ! the GPU lanes: lanes 1 to gpu_lanes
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

    ! the master's threads: every core of the allowance (it computes only while no lane does)
    integer function master_threads( self )
        class(resource_plan), intent(in) :: self
        master_threads = self%ncores
    end function master_threads

    logical function lane_on_gpu( self, i )
        class(resource_plan), intent(in) :: self
        integer,              intent(in) :: i
        lane_on_gpu = i >= 1 .and. i <= self%ngpu
    end function lane_on_gpu

    ! lane i's host bytes: its charged estimate and an even share of what the plan leaves
    integer(int64) function lane_host_bytes( self, i )
        class(resource_plan), intent(in) :: self
        integer,              intent(in) :: i
        lane_host_bytes = merge(self%charged_gpu, self%charged_cpu, self%lane_on_gpu(i)) + self%spare
    end function lane_host_bytes

    ! a GPU lane's device bytes
    integer(int64) function lane_device_bytes( self )
        class(resource_plan), intent(in) :: self
        lane_device_bytes = self%device_share
    end function lane_device_bytes

    integer function batch_size( self )
        class(resource_plan), intent(in) :: self
        batch_size = self%batch
    end function batch_size

    ! whether the plan has a GPU lane
    logical function on_gpu( self )
        class(resource_plan), intent(in) :: self
        on_gpu = self%ngpu > 0
    end function on_gpu

    ! lane i's allocation record; a GPU lane's names the GPU lanes admitted, which share the device
    subroutine allocation( self, i, rec )
        class(resource_plan),     intent(in)    :: self
        integer,                  intent(in)    :: i
        class(allocation_record), intent(inout) :: rec
        if( self%lane_on_gpu(i) )then
            call rec%new('gpu', self%team, self%lane_host_bytes(i), self%device_share, &
                &self%cache_limit, min(self%nadmitted, self%ngpu), self%batch)
        else
            call rec%new('cpu', self%team, self%lane_host_bytes(i), 0_int64, 0_int64, 0, self%batch)
        endif
    end subroutine allocation

    ! the lane table of the controller: every lane with its kind, threads and allocation record, the admitted ones
    ! taking parts
    subroutine fill_lanes( self, table )
        use simple_qsys_lanes, only: qsys_lanes
        class(resource_plan), intent(in)    :: self
        class(qsys_lanes),    intent(inout) :: table
        type(allocation_record) :: rec
        integer                 :: i
        call table%new(self%nlanes)
        do i = 1, self%nlanes
            call self%allocation(i, rec)
            call table%set_lane(i, merge('gpu', 'cpu', self%lane_on_gpu(i)), self%team, rec%to_text())
        end do
        call table%set_admitted(self%nadmitted)
        call rec%kill
    end subroutine fill_lanes

    ! the plan in one log line
    function describe( self, iter ) result( line )
        use simple_string_utils, only: int2str
        class(resource_plan), intent(in) :: self
        integer,              intent(in) :: iter
        character(len=:), allocatable :: line
        integer(int64) :: charged
        charged = merge(self%charged_gpu, self%charged_cpu, self%on_gpu())
        line = 'RESOURCES '//int2str(iter)//': '//int2str(self%nlanes)//'x'//int2str(self%team)// &
            &merge(' GPU', ' CPU', self%on_gpu())//', parts '//int2str(self%nparts)//', admitted '// &
            &int2str(self%nadmitted)//', host '//gb(self%charged_master + int(self%nadmitted, int64) * charged)//'/'// &
            &gb(self%headroom)//' GB, device '//gb(int(min(self%nadmitted, self%ngpu), int64) * self%charged_device)// &
            &'/'//gb(self%device_total)//' GB'
    end function describe

    ! whether the plan holds together under the allowance: the lanes' teams within the cores, the GPU lanes among
    ! the lanes and within the device, the host shares within the headroom beside the master's, admitted lanes
    ! and parts as the plan says; why names the first breach
    logical function consistent( self, allowed, why )
        use simple_defs_resources, only: RES_PARTS_PER_LANE, RES_LANE_MIN_NTHR
        use simple_gpu_budget,     only: gpu_runtime_reserve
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
        if( self%nlanes > 1 .and. self%nlanes * self%team > allowed%cores() )then
            why = 'more threads than the allowance has cores'
            return
        endif
        if( .not. self%l_team_given )then
            if( self%team /= allowed%team(self%nlanes) )then
                why = 'a team that is not the cores divided evenly over the lanes'
                return
            endif
            if( self%nlanes > 1 .and. self%team < RES_LANE_MIN_NTHR )then
                why = 'a team below the least threads of a lane'
                return
            endif
        endif
        if( self%master_threads() /= allowed%cores() )then
            why = 'the master''s threads are not the allowance''s cores'
            return
        endif
        if( (self%ngpu /= 0 .and. self%ngpu /= self%nlanes) .or. (self%ngpu > 0 .and. allowed%gpus() < 1) )then
            why = 'lanes of both kinds or GPU lanes without a GPU'
            return
        endif
        if( self%ngpu > 0 )then
            if( self%device_share < self%charged_device )then
                why = 'a device share is below the charged device demand'
                return
            endif
            if( int(self%ngpu, int64) * (self%device_share + gpu_runtime_reserve(allowed%shares_host())) > &
                &allowed%device_bytes() )then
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
        self%l_team_given   = .false.
        self%exists         = .false.
    end subroutine kill

    ! a master's command line under nparts=0: the parts are estimated and one lane runs each, so ncunits, which
    ! says how many given parts run at once, is refused; nthr and mlx are taken as given
    subroutine check_plan_keys( cline )
        class(cmdline), intent(in) :: cline
        if( .not. cline%defined('nparts') ) return
        if( cline%get_iarg('nparts') /= 0 ) return
        if( cline%defined('ncunits') ) THROW_HARD('nparts=0 estimates the parts and runs them all at once: leave ncunits out')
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
