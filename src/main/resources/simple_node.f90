!@descr: what this process may use (node: cores, memory, headroom, the GPU) and the node under the run's caps (allowance)
! The node is surveyed once; its GPU is looked at only when asked, since the look opens the device, uploads and
! evaluates. A node can also be described by its numbers, to plan for a machine other than this one.
module simple_node
use, intrinsic :: iso_fortran_env, only: int64
use simple_string,                 only: string
use simple_gpu_device,             only: gpu_device
implicit none

public :: node, allowance
private

type :: node
    private
    character(len=:), allocatable :: model
    type(string),     allocatable :: kind_names(:)     ! core kinds (macOS performance levels; none elsewhere)
    integer,          allocatable :: kind_cores(:)
    type(gpu_device), allocatable :: gpu               ! the look, when it was made on this machine
    integer(int64)                :: mem_total    = -1 ! physical memory (bytes)
    integer(int64)                :: mem_in_use   = -1 ! memory in use on the node at the survey (bytes)
    integer(int64)                :: footprint    = -1 ! this process's footprint at the survey (bytes)
    integer(int64)                :: cgroup_left  = -1 ! headroom under the finite cgroup limits; -1 none
    integer(int64)                :: gpu_mem      = -1 ! the memory a process may plan with on the GPU (bytes)
    integer(int64)                :: gpu_buffer   = -1 ! the GPU's largest single buffer (bytes)
    integer                       :: nlogical     = 0
    integer                       :: nphysical    = 0
    integer                       :: ncpu_set     = 0  ! the processors this process may run on
    integer                       :: cgroup_kind  = 0  ! 0 not Linux, 1 no v2, 2 no finite limit, 3 finite, 4 failed
    integer                       :: ngpus_usable = 0
    logical                       :: gpu_looked   = .false.
    logical                       :: gpu_unified  = .false.
    logical                       :: exists       = .false.
  contains
    procedure :: new
    procedure :: new_described
    procedure :: ncpus
    procedure :: mem_total_bytes
    procedure :: own_footprint_bytes
    procedure :: headroom_bytes
    procedure :: gpus_usable
    procedure :: gpu_memory_bytes
    procedure :: gpu_shares_host
    procedure :: gpu_why_not
    procedure :: looked_at_gpu
    procedure :: print
    procedure :: kill
end type node

type :: allowance
    private
    integer(int64) :: host       = 0 ! host bytes the plan may hand out: headroom less the host reserve
    integer(int64) :: device     = 0 ! device bytes per GPU before the per-lane reserves
    integer(int64) :: gpu_buffer = -1
    integer        :: ncores     = 0
    integer        :: ngpus      = 0
    logical        :: unified    = .false.
    logical        :: exists     = .false.
  contains
    procedure :: new          => new_allowance
    procedure :: cores        => allowance_cores
    procedure :: team         => allowance_team
    procedure :: gpus         => allowance_gpus
    procedure :: host_bytes   => allowance_host_bytes
    procedure :: device_bytes => allowance_device_bytes
    procedure :: shares_host  => allowance_shares_host
    procedure :: print        => print_allowance
    procedure :: kill         => kill_allowance
end type allowance

contains

    ! ---------------- node ----------------

    ! surveys this machine; look_gpu: look at its GPU (one thread, outside any parallel region)
    subroutine new( self, look_gpu )
        use simple_syslib,               only: get_cpu_info, get_node_mem_total_bytes, get_node_mem_in_use_bytes, &
            &get_current_footprint_bytes, get_cgroup_headroom_bytes
        use, intrinsic :: iso_c_binding, only: c_int
        !$ use omp_lib,                  only: omp_get_num_procs
        class(node), intent(inout) :: self
        logical,     intent(in)    :: look_gpu
        integer(c_int) :: kind
        integer        :: npackages
        call self%kill
        call get_cpu_info(self%model, self%nlogical, self%nphysical, npackages, self%kind_names, self%kind_cores)
        ! the processors OpenMP may use are this process's CPU set where the system has one
        self%ncpu_set = max(1, self%nlogical)
        !$ self%ncpu_set = omp_get_num_procs()
        self%mem_total   = get_node_mem_total_bytes()
        self%mem_in_use  = get_node_mem_in_use_bytes()
        self%footprint   = get_current_footprint_bytes()
        self%cgroup_left = get_cgroup_headroom_bytes(kind)
        self%cgroup_kind = int(kind)
        if( look_gpu )then
            allocate(self%gpu)
            call self%gpu%new
            self%gpu_looked = .true.
            if( self%gpu%is_usable() )then
                self%ngpus_usable = 1
                self%gpu_mem      = self%gpu%memory_bytes()
                self%gpu_buffer   = self%gpu%largest_buffer_bytes()
                self%gpu_unified  = self%gpu%shares_host_memory()
            endif
        endif
        self%exists = .true.
    end subroutine new

    ! a node given by its numbers: cores, physical memory and memory in use (bytes), usable GPUs, the memory a
    ! process may plan with on each (bytes) and whether it is the host's
    subroutine new_described( self, ncpus, mem_total, mem_in_use, ngpus, gpu_mem, gpu_unified )
        class(node),    intent(inout) :: self
        integer,        intent(in)    :: ncpus, ngpus
        integer(int64), intent(in)    :: mem_total, mem_in_use, gpu_mem
        logical,        intent(in)    :: gpu_unified
        call self%kill
        self%model        = 'described'
        allocate(self%kind_names(0), self%kind_cores(0))
        self%nlogical     = ncpus
        self%nphysical    = ncpus
        self%ncpu_set     = ncpus
        self%mem_total    = mem_total
        self%mem_in_use   = mem_in_use
        self%footprint    = 0
        self%ngpus_usable = max(0, ngpus)
        self%gpu_looked   = .true.
        if( self%ngpus_usable > 0 )then
            self%gpu_mem     = gpu_mem
            self%gpu_unified = gpu_unified
        endif
        self%exists = .true.
    end subroutine new_described

    ! the processors this process may run on
    integer function ncpus( self )
        class(node), intent(in) :: self
        ncpus = self%ncpu_set
    end function ncpus

    integer(int64) function mem_total_bytes( self )
        class(node), intent(in) :: self
        mem_total_bytes = self%mem_total
    end function mem_total_bytes

    ! this process's footprint at the survey (bytes); -1 unknown
    integer(int64) function own_footprint_bytes( self )
        class(node), intent(in) :: self
        own_footprint_bytes = self%footprint
    end function own_footprint_bytes

    ! the memory this process may still use: the node's free memory, or less under a finite cgroup limit, plus
    ! what the process itself already holds; -1 when the node's memory could not be read
    integer(int64) function headroom_bytes( self )
        class(node), intent(in) :: self
        headroom_bytes = -1
        if( self%mem_total < 0 .or. self%mem_in_use < 0 ) return
        headroom_bytes = max(0_int64, self%mem_total - self%mem_in_use)
        if( self%cgroup_left >= 0 ) headroom_bytes = min(headroom_bytes, self%cgroup_left)
        if( self%footprint > 0 ) headroom_bytes = headroom_bytes + self%footprint
    end function headroom_bytes

    ! usable GPUs: 0 when none was looked at
    integer function gpus_usable( self )
        class(node), intent(in) :: self
        gpus_usable = self%ngpus_usable
    end function gpus_usable

    integer(int64) function gpu_memory_bytes( self )
        class(node), intent(in) :: self
        gpu_memory_bytes = self%gpu_mem
    end function gpu_memory_bytes

    logical function gpu_shares_host( self )
        class(node), intent(in) :: self
        gpu_shares_host = self%gpu_unified
    end function gpu_shares_host

    ! why the survey counts no usable GPU
    function gpu_why_not( self ) result( why )
        class(node), intent(in) :: self
        character(len=:), allocatable :: why
        why = ''
        if( self%ngpus_usable > 0 ) return
        why = 'the node has none'
        if( .not. self%gpu_looked ) return
        if( allocated(self%gpu) ) why = self%gpu%why_not()
    end function gpu_why_not

    ! whether the survey looked at the GPU (a look opens the device)
    logical function looked_at_gpu( self )
        class(node), intent(in) :: self
        looked_at_gpu = self%gpu_looked
    end function looked_at_gpu

    ! the survey as label and value lines in fmt, the GPU's description when it was looked at
    subroutine print( self, fnr, fmt )
        use simple_string_utils, only: bytes2str, int2str
        class(node),      intent(in) :: self
        integer,          intent(in) :: fnr
        character(len=*), intent(in) :: fmt
        type(string),     allocatable :: labels(:), values(:)
        character(len=*), parameter   :: CGROUP_KINDS(0:4) = [character(len=14) :: 'not applicable', 'no v2', &
            &'no limit', 'finite', 'missing']
        integer :: i
        write(fnr,fmt) 'processors (CPU set)', int2str(self%ncpu_set)
        do i = 1, size(self%kind_names)
            write(fnr,fmt) self%kind_names(i)%to_char()//' cores', int2str(self%kind_cores(i))
        end do
        write(fnr,fmt) 'memory',               bytes_or_unknown(self%mem_total)
        write(fnr,fmt) 'memory in use',        bytes_or_unknown(self%mem_in_use)
        write(fnr,fmt) 'this process',         bytes_or_unknown(self%footprint)
        write(fnr,fmt) 'cgroup limit',         trim(CGROUP_KINDS(max(0, min(4, self%cgroup_kind))))
        if( self%cgroup_left >= 0 ) write(fnr,fmt) 'cgroup headroom', bytes2str(self%cgroup_left)
        write(fnr,fmt) 'headroom',             bytes_or_unknown(self%headroom_bytes())
        if( .not. self%gpu_looked )then
            write(fnr,fmt) 'GPU', 'not looked at'
        else if( allocated(self%gpu) )then
            call self%gpu%describe(labels, values)
            do i = 1, size(labels)
                write(fnr,fmt) labels(i)%to_char(), values(i)%to_char()
            end do
        else
            write(fnr,fmt) 'usable GPUs', int2str(self%ngpus_usable)
        endif
        if( self%ngpus_usable > 0 )then
            write(fnr,fmt) 'GPU memory to plan with', bytes_or_unknown(self%gpu_mem)
            write(fnr,fmt) 'GPU shares host memory',  merge('yes', 'no ', self%gpu_unified)
        endif

    contains

        function bytes_or_unknown( n ) result( out )
            integer(int64), intent(in) :: n
            character(len=:), allocatable :: out
            if( n >= 0 )then
                out = bytes2str(n)
            else
                out = 'unknown'
            endif
        end function bytes_or_unknown

    end subroutine print

    subroutine kill( self )
        class(node), intent(inout) :: self
        if( allocated(self%model)      ) deallocate(self%model)
        if( allocated(self%kind_names) ) deallocate(self%kind_names)
        if( allocated(self%kind_cores) ) deallocate(self%kind_cores)
        if( allocated(self%gpu) )then
            call self%gpu%kill
            deallocate(self%gpu)
        endif
        self%mem_total    = -1
        self%mem_in_use   = -1
        self%footprint    = -1
        self%cgroup_left  = -1
        self%gpu_mem      = -1
        self%gpu_buffer   = -1
        self%nlogical     = 0
        self%nphysical    = 0
        self%ncpu_set     = 0
        self%cgroup_kind  = 0
        self%ngpus_usable = 0
        self%gpu_looked   = .false.
        self%gpu_unified  = .false.
        self%exists       = .false.
    end subroutine kill

    ! ---------------- allowance ----------------

    ! the node under the caps: ncpus caps the CPU threads of the whole run (0 or less: every processor); ngpus
    ! caps the GPUs (negative: every usable one, 0: none). Host memory is the headroom less the host reserve
    subroutine new_allowance( self, survey, ncpus, ngpus )
        use simple_defs_resources, only: RES_HOST_RESERVE_FRAC
        use simple_map_reduce,     only: capped_cores
        class(allowance), intent(inout) :: self
        class(node),      intent(in)    :: survey
        integer,          intent(in)    :: ncpus, ngpus
        integer(int64) :: headroom, reserve
        call self%kill
        self%ncores = capped_cores(survey%ncpus(), ncpus)
        self%ngpus = survey%gpus_usable()
        if( ngpus >= 0 ) self%ngpus = min(ngpus, self%ngpus)
        headroom  = max(0_int64, survey%headroom_bytes())
        reserve   = 0_int64
        if( survey%mem_total_bytes() > 0 ) reserve = int(RES_HOST_RESERVE_FRAC * real(survey%mem_total_bytes()), int64)
        self%host = max(0_int64, headroom - reserve)
        if( self%ngpus > 0 )then
            self%device     = max(0_int64, survey%gpu_memory_bytes())
            self%gpu_buffer = survey%gpu_buffer
            self%unified    = survey%gpu_shares_host()
        endif
        self%exists = .true.
    end subroutine new_allowance

    integer function allowance_cores( self )
        class(allowance), intent(in) :: self
        allowance_cores = self%ncores
    end function allowance_cores

    ! the threads of each of nlanes lanes: the cores divided evenly
    integer function allowance_team( self, nlanes )
        use simple_map_reduce, only: even_team
        class(allowance), intent(in) :: self
        integer,          intent(in) :: nlanes
        allowance_team = even_team(self%ncores, nlanes)
    end function allowance_team

    integer function allowance_gpus( self )
        class(allowance), intent(in) :: self
        allowance_gpus = self%ngpus
    end function allowance_gpus

    integer(int64) function allowance_host_bytes( self )
        class(allowance), intent(in) :: self
        allowance_host_bytes = self%host
    end function allowance_host_bytes

    ! device bytes on each GPU of the allowance before the per-lane reserves; 0 without a GPU
    integer(int64) function allowance_device_bytes( self )
        class(allowance), intent(in) :: self
        allowance_device_bytes = self%device
    end function allowance_device_bytes

    ! whether the GPU's memory is the host's: then a lane's device bytes come out of the host bytes too
    logical function allowance_shares_host( self )
        class(allowance), intent(in) :: self
        allowance_shares_host = self%unified
    end function allowance_shares_host

    subroutine print_allowance( self, fnr, fmt )
        use simple_string_utils, only: bytes2str, int2str
        class(allowance), intent(in) :: self
        integer,          intent(in) :: fnr
        character(len=*), intent(in) :: fmt
        write(fnr,fmt) 'CPU threads', int2str(self%ncores)
        write(fnr,fmt) 'GPUs',        int2str(self%ngpus)
        write(fnr,fmt) 'host memory', bytes2str(self%host)
        if( self%ngpus > 0 )then
            write(fnr,fmt) 'device memory per GPU', bytes2str(self%device)
            write(fnr,fmt) 'device shares host memory', merge('yes', 'no ', self%unified)
        endif
    end subroutine print_allowance

    subroutine kill_allowance( self )
        class(allowance), intent(inout) :: self
        self%host       = 0
        self%device     = 0
        self%gpu_buffer = -1
        self%ncores     = 0
        self%ngpus      = 0
        self%unified    = .false.
        self%exists     = .false.
    end subroutine kill_allowance

end module simple_node
