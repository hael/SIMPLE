!@descr: a part's allocation: its lane's kind, threads, cores, host and device shares, GPU lanes admitted, batch, MLX cache limit
! The plan writes it as text beside the part's script; the part reads it back by its number and echoes it.
module simple_allocation_record
use, intrinsic :: iso_fortran_env, only: int64
implicit none

public :: allocation_record, allocation_stem
private

integer, parameter :: KIND_LEN = 8

type :: allocation_record
    private
    character(len=KIND_LEN) :: lane_kind  = '' ! 'cpu' or 'gpu'
    integer(int64)          :: host       = 0  ! host bytes of the part
    integer(int64)          :: device     = 0  ! device bytes of the part, 0 in a CPU lane
    integer(int64)          :: cache      = 0  ! the MLX cache limit, 0 in a CPU lane
    integer                 :: nthr       = 0
    integer                 :: core_first = -1 ! -1: not pinned
    integer                 :: ncores     = 0
    integer                 :: ngpu_lanes = 0  ! GPU lanes admitted this iteration
    integer                 :: batch      = 0
    logical                 :: exists     = .false.
  contains
    procedure :: new
    procedure :: to_text
    procedure :: read
    procedure :: read_part
    procedure :: same
    procedure :: threads
    procedure :: host_bytes
    procedure :: device_bytes
    procedure :: cache_bytes
    procedure :: gpu_lanes
    procedure :: batch_size
    procedure :: is_gpu
    procedure :: kill
end type allocation_record

contains

    subroutine new( self, lane_kind, nthr, core_first, ncores, host, device, cache, ngpu_lanes, batch )
        class(allocation_record), intent(inout) :: self
        character(len=*),         intent(in)    :: lane_kind
        integer,                  intent(in)    :: nthr, core_first, ncores, ngpu_lanes, batch
        integer(int64),           intent(in)    :: host, device, cache
        call self%kill
        self%lane_kind  = lane_kind
        self%nthr       = nthr
        self%core_first = core_first
        self%ncores     = ncores
        self%host       = host
        self%device     = device
        self%cache      = cache
        self%ngpu_lanes = ngpu_lanes
        self%batch      = batch
        self%exists     = .true.
    end subroutine new

    !> the record as the lines of its file
    function to_text( self ) result( txt )
        use simple_string_utils, only: int2str
        class(allocation_record), intent(in) :: self
        character(len=:), allocatable :: txt
        character(len=*), parameter   :: NL = new_line('a')
        txt = 'kind: '//trim(self%lane_kind)//NL//'threads: '//int2str(self%nthr)//NL// &
            &'core first: '//int2str(self%core_first)//NL//'cores: '//int2str(self%ncores)//NL// &
            &'host bytes: '//int64_str(self%host)//NL//'device bytes: '//int64_str(self%device)//NL// &
            &'MLX cache limit: '//int64_str(self%cache)//NL//'GPU lanes: '//int2str(self%ngpu_lanes)//NL// &
            &'batch: '//int2str(self%batch)
    end function to_text

    !> reads a record file; status 0 when every field was found
    subroutine read( self, fname, status )
        use simple_string, only: string
        use simple_fileio, only: fopen, fclose
        class(allocation_record), intent(inout) :: self
        class(string),            intent(in)    :: fname
        integer,                  intent(out)   :: status
        character(len=256) :: line
        character(len=:), allocatable :: k, v
        integer :: fnr, ios, icolon, nfound
        call self%kill
        call fopen(fnr, file=fname, status='old', action='read', iostat=ios)
        status = 1
        if( ios /= 0 ) return
        nfound = 0
        do
            read(fnr,'(a)',iostat=ios) line
            if( ios /= 0 ) exit
            icolon = index(line, ':')
            if( icolon < 2 ) cycle
            k = trim(adjustl(line(:icolon-1)))
            v = trim(adjustl(line(icolon+1:)))
            nfound = nfound + 1
            select case(k)
                case('kind');            self%lane_kind = v
                case('threads');         read(v,*) self%nthr
                case('core first');      read(v,*) self%core_first
                case('cores');           read(v,*) self%ncores
                case('host bytes');      read(v,*) self%host
                case('device bytes');    read(v,*) self%device
                case('MLX cache limit'); read(v,*) self%cache
                case('GPU lanes');       read(v,*) self%ngpu_lanes
                case('batch');           read(v,*) self%batch
                case DEFAULT;            nfound = nfound - 1
            end select
        end do
        call fclose(fnr)
        if( nfound == 9 )then
            status = 0
            self%exists = .true.
        endif
    end subroutine read

    !> the record of part in iteration iter, beside the part's script; status 0 when it was found whole
    subroutine read_part( self, iter, part, numlen, status )
        use simple_string,       only: string
        use simple_string_utils, only: int2str_pad
        class(allocation_record), intent(inout) :: self
        integer,                  intent(in)    :: iter, part, numlen
        integer,                  intent(out)   :: status
        type(string) :: fname
        fname = allocation_stem(iter)//'_PART'//int2str_pad(part, numlen)//'.txt'
        call self%read(fname, status)
        call fname%kill
    end subroutine read_part

    !> the stem of an iteration's allocation records
    function allocation_stem( iter ) result( stem )
        use simple_string_utils, only: int2str_pad
        integer, intent(in) :: iter
        character(len=:), allocatable :: stem
        stem = 'ALLOCATION_ITER'//int2str_pad(iter, 3)
    end function allocation_stem

    !> whether two records allocate the same
    logical function same( self, other )
        class(allocation_record), intent(in) :: self, other
        same = self%lane_kind == other%lane_kind .and. self%nthr == other%nthr .and. &
            &self%core_first == other%core_first .and. self%ncores == other%ncores .and. self%host == other%host .and. &
            &self%device == other%device .and. self%cache == other%cache .and. self%ngpu_lanes == other%ngpu_lanes .and. &
            &self%batch == other%batch
    end function same

    integer function threads( self )
        class(allocation_record), intent(in) :: self
        threads = self%nthr
    end function threads

    integer(int64) function host_bytes( self )
        class(allocation_record), intent(in) :: self
        host_bytes = self%host
    end function host_bytes

    integer(int64) function device_bytes( self )
        class(allocation_record), intent(in) :: self
        device_bytes = self%device
    end function device_bytes

    integer(int64) function cache_bytes( self )
        class(allocation_record), intent(in) :: self
        cache_bytes = self%cache
    end function cache_bytes

    integer function gpu_lanes( self )
        class(allocation_record), intent(in) :: self
        gpu_lanes = self%ngpu_lanes
    end function gpu_lanes

    integer function batch_size( self )
        class(allocation_record), intent(in) :: self
        batch_size = self%batch
    end function batch_size

    logical function is_gpu( self )
        class(allocation_record), intent(in) :: self
        is_gpu = trim(self%lane_kind) == 'gpu'
    end function is_gpu

    subroutine kill( self )
        class(allocation_record), intent(inout) :: self
        self%lane_kind  = ''
        self%host       = 0
        self%device     = 0
        self%cache      = 0
        self%nthr       = 0
        self%core_first = -1
        self%ncores     = 0
        self%ngpu_lanes = 0
        self%batch      = 0
        self%exists     = .false.
    end subroutine kill

    function int64_str( n ) result( str )
        integer(int64), intent(in) :: n
        character(len=:), allocatable :: str
        character(len=24) :: buf
        write(buf,'(i0)') n
        str = trim(buf)
    end function int64_str

end module simple_allocation_record
