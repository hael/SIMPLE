!@descr: the node's GPU: what it is, whether this process can use it, and its description for a log
! Host code imports this module, never mlxf; the calls into mlx-fortran are the glue submodule's
! (simple_gpu_device_mlx.f90). Domain model: doc/implementation_notes/planned/mlx_backend_polar_matching.md.
module simple_gpu_device
use, intrinsic :: iso_fortran_env, only: int64
use simple_string, only: string
implicit none

public :: gpu_device
private

! a size or count the library does not report is -1, a name it does not report empty
type :: gpu_device
    private
    character(len=:), allocatable :: backend                     ! 'Metal', 'CUDA', 'CPU only' or 'none'
    character(len=:), allocatable :: name, architecture
    character(len=:), allocatable :: library, runtime            ! mlx-fortran's build and MLX's runtime, for the log
    character(len=:), allocatable :: why                         ! what the probe found missing, empty when nothing
    integer(int64)                :: memory_size       = -1
    integer(int64)                :: max_buffer_length = -1
    integer(int64)                :: max_working_set   = -1
    integer                       :: ndevices          = 0
    logical                       :: usable            = .false. ! opens, takes an upload and evaluates
    logical                       :: kernels           = .false. ! compiles and runs a custom kernel
    logical                       :: exists            = .false.
  contains
    procedure          :: new
    procedure          :: describe
    procedure          :: kill
    procedure, private :: probe
end type gpu_device

interface

    !> whether this build has GPU support (USE_MLX)
    module logical function gpu_support_built()
    end function gpu_support_built

    !> fills the device from the library's inquiries and the usability check
    module subroutine probe( self )
        class(gpu_device), intent(inout) :: self
    end subroutine probe

end interface

contains

    !> looks at the node's GPU; one thread, outside any parallel region
    subroutine new( self )
        class(gpu_device), intent(inout) :: self
        call self%kill
        call self%probe
        self%exists = .true.
    end subroutine new

    !> the device as label and value pairs, in the order a log prints them
    subroutine describe( self, labels, values )
        use simple_string_utils, only: int2str, bytes2str
        class(gpu_device),         intent(in)  :: self
        type(string), allocatable, intent(out) :: labels(:), values(:)
        integer, parameter :: NMAX = 11
        type(string) :: lab(NMAX), val(NMAX)
        integer      :: n, i
        n = 0
        if( .not. self%exists )then
            call add('GPU', 'not looked at')
        else if( .not. gpu_support_built() )then
            call add('GPU support', 'no (built without MLX: USE_MLX=OFF)')
        else
            call add('GPU support', 'yes')
            call add('mlx-fortran', self%library)
            call add('MLX runtime', self%runtime)
            call add('backend',     self%backend)
            call add('devices',     int2str(self%ndevices))
            if( self%ndevices > 0 )then
                call add('name',                    known(self%name))
                call add('architecture',            known(self%architecture))
                call add('memory',                  bytes2str(self%memory_size))
                call add('largest buffer',          bytes2str(self%max_buffer_length))
                call add('recommended working set', bytes2str(self%max_working_set))
            endif
            if( self%usable )then
                if( self%kernels )then
                    call add('usable', 'yes, custom kernels included')
                else
                    call add('usable', 'yes, without custom kernels: '//self%why)
                endif
            else
                call add('usable', 'no: '//self%why)
            endif
        endif
        allocate(labels(n), values(n))
        do i = 1, n
            labels(i) = lab(i)
            values(i) = val(i)
        end do

    contains

        subroutine add( label, value )
            character(len=*), intent(in) :: label, value
            n      = n + 1
            lab(n) = label
            val(n) = value
        end subroutine add

        function known( str ) result( out )
            character(len=*), intent(in) :: str
            character(len=:), allocatable :: out
            if( len_trim(str) > 0 )then
                out = trim(str)
            else
                out = 'unknown'
            endif
        end function known

    end subroutine describe

    subroutine kill( self )
        class(gpu_device), intent(inout) :: self
        if( allocated(self%backend)      ) deallocate(self%backend)
        if( allocated(self%name)         ) deallocate(self%name)
        if( allocated(self%architecture) ) deallocate(self%architecture)
        if( allocated(self%library)      ) deallocate(self%library)
        if( allocated(self%runtime)      ) deallocate(self%runtime)
        if( allocated(self%why)          ) deallocate(self%why)
        self%memory_size       = -1
        self%max_buffer_length = -1
        self%max_working_set   = -1
        self%ndevices          = 0
        self%usable            = .false.
        self%kernels           = .false.
        self%exists            = .false.
    end subroutine kill

end module simple_gpu_device
