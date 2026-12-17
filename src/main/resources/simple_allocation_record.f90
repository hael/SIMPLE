!@descr: a part's allocation: its lane's kind, threads, host and device shares, GPU lanes admitted, batch, MLX cache limit
! The plan writes it as text in its lane table, a resident lane's JOB carries it, and the part reads it back
! (read_part) and echoes it.
module simple_allocation_record
use, intrinsic :: iso_fortran_env, only: int64
implicit none

public :: allocation_record
private

integer, parameter :: KIND_LEN = 8

type :: allocation_record
    private
    character(len=KIND_LEN) :: lane_kind  = '' ! 'cpu' or 'gpu'
    integer(int64)          :: host       = 0  ! host bytes of the part
    integer(int64)          :: device     = 0  ! device bytes of the part, 0 in a CPU lane
    integer(int64)          :: cache      = 0  ! the MLX cache limit, 0 in a CPU lane
    integer                 :: nthr       = 0
    integer                 :: ngpu_lanes = 0  ! GPU lanes admitted this iteration
    integer                 :: batch      = 0
    logical                 :: exists     = .false.
  contains
    procedure :: new
    procedure :: to_text
    procedure :: read_text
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

    subroutine new( self, lane_kind, nthr, host, device, cache, ngpu_lanes, batch )
        class(allocation_record), intent(inout) :: self
        character(len=*),         intent(in)    :: lane_kind
        integer,                  intent(in)    :: nthr, ngpu_lanes, batch
        integer(int64),           intent(in)    :: host, device, cache
        call self%kill
        self%lane_kind  = lane_kind
        self%nthr       = nthr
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
            &'host bytes: '//int64_str(self%host)//NL//'device bytes: '//int64_str(self%device)//NL// &
            &'MLX cache limit: '//int64_str(self%cache)//NL//'GPU lanes: '//int2str(self%ngpu_lanes)//NL// &
            &'batch: '//int2str(self%batch)
    end function to_text

    !> reads a record from its text (to_text); status 0 when every field was found
    subroutine read_text( self, txt, status )
        class(allocation_record), intent(inout) :: self
        character(len=*),         intent(in)    :: txt
        integer,                  intent(out)   :: status
        character(len=:), allocatable :: line, k, v
        integer :: first, last, icolon, nfound
        call self%kill
        status = 1
        nfound = 0
        first  = 1
        do while( first <= len(txt) )
            last = index(txt(first:), new_line('a'))
            if( last == 0 )then
                last = len(txt)
            else
                last = first + last - 2
            endif
            line  = txt(first:last)
            first = last + 2
            icolon = index(line, ':')
            if( icolon < 2 ) cycle
            k = trim(adjustl(line(:icolon-1)))
            v = trim(adjustl(line(icolon+1:)))
            nfound = nfound + 1
            select case(k)
                case('kind');            self%lane_kind = v
                case('threads');         read(v,*) self%nthr
                case('host bytes');      read(v,*) self%host
                case('device bytes');    read(v,*) self%device
                case('MLX cache limit'); read(v,*) self%cache
                case('GPU lanes');       read(v,*) self%ngpu_lanes
                case('batch');           read(v,*) self%batch
                case DEFAULT;            nfound = nfound - 1
            end select
        end do
        if( nfound == 7 )then
            status = 0
            self%exists = .true.
        endif
    end subroutine read_text

    !> the record of the part this resident lane runs, the one its JOB carries; status 0 when it was found whole,
    !! 1 outside a lane or without a record
    subroutine read_part( self, status )
        use simple_qsys_resident_lane, only: resident_job_allocation
        class(allocation_record), intent(inout) :: self
        integer,                  intent(out)   :: status
        call self%read_text(resident_job_allocation(), status)
    end subroutine read_part

    !> whether two records allocate the same
    logical function same( self, other )
        class(allocation_record), intent(in) :: self, other
        same = self%lane_kind == other%lane_kind .and. self%nthr == other%nthr .and. self%host == other%host .and. &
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
