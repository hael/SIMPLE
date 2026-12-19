!@descr: a part's share of the GPU's memory, and from it its tiles' size, a match's work and the cap of MLX's cache
! The device's memory divided by the parts that share the device, less a reserve for each part's runtime: 4 GiB where
! the device's memory is the host's, 1 GiB on a card with its own. At most half of the share is a tile's arrays or a
! match's work in flight, each capped; the rest is for what stays resident and for MLX's cache, whose limit follows
! what is resident. The budget shapes tiles and the cache; it never chooses the route. It computes and speaks to no
! library: the device that counts on it sets the cache's cap there.
module simple_gpu_budget
use, intrinsic :: iso_fortran_env, only: int64
use simple_defs,                   only: GIB
implicit none

public :: gpu_budget, gpu_runtime_reserve, gpu_cache_cap, gpu_share_count
private

! what a part's runtime takes of the device beside MLX's arrays: of memory the device shares with the host, and of a
! card's own, where a part's context was measured at 0.4 to 0.7 GiB
integer(int64), parameter :: RUNTIME_RESERVE_HOST = 4_int64 * GIB
integer(int64), parameter :: RUNTIME_RESERVE_OWN  = 1_int64 * GIB
integer(int64), parameter :: TILE_CAP             = 1_int64 * GIB  ! a tile's arrays are never larger
integer(int64), parameter :: TILE_FLOOR           = GIB / 16_int64 ! nor smaller: a share too small still gets a tile
integer(int64), parameter :: GPU_WORK_CAP         = 4_int64 * GIB  ! the work of a match in flight is never larger
integer(int64), parameter :: CACHE_FLOOR          = GIB / 4_int64  ! the cache is never capped below this

type :: gpu_budget
    private
    integer(int64) :: device    = -1_int64 ! the device's memory (bytes); -1 unknown
    integer(int64) :: largest   = -1_int64 ! the largest single buffer the device allocates; -1 unknown
    integer(int64) :: share     = 0_int64  ! this part's share
    integer(int64) :: tile      = 0_int64  ! the bytes a tile's arrays may take
    integer(int64) :: resident  = 0_int64  ! the bytes that stay on the device across the part's calls
    integer(int64) :: top       = 0_int64  ! the most that stayed there at once since the budget was made
    integer(int64) :: cache     = 0_int64  ! the cap of MLX's cache
    integer(int64) :: cache_cap = -1_int64 ! a cap the caller set on the cache; -1 none
    integer        :: nparts    = 1
    logical        :: exists    = .false.
  contains
    procedure :: new
    procedure :: hold_resident
    procedure :: cap_cache
    procedure :: device_memory
    procedure :: share_bytes
    procedure :: tile_bytes
    procedure :: work_bytes
    procedure :: resident_bytes
    procedure :: resident_top_bytes
    procedure :: cache_bytes
    procedure :: largest_buffer
    procedure :: describe
    procedure :: kill
end type gpu_budget

contains

    ! what a part's runtime takes of the device beside MLX's arrays
    pure integer(int64) function gpu_runtime_reserve( shares_host )
        logical, intent(in) :: shares_host
        gpu_runtime_reserve = merge(RUNTIME_RESERVE_HOST, RUNTIME_RESERVE_OWN, shares_host)
    end function gpu_runtime_reserve

    ! The parts that share one device: those of nparts that run at once (nconcurrent: the lanes or computing units;
    ! below 1, all of them), at least one
    pure integer function gpu_share_count( nparts, nconcurrent )
        integer, intent(in) :: nparts, nconcurrent
        gpu_share_count = max(1, nparts)
        if( nconcurrent > 0 ) gpu_share_count = max(1, min(nparts, nconcurrent))
    end function gpu_share_count

    ! the cap of a planned part's MLX cache, which the part's budget takes as its cap: one more working set of its device
    ! demand (what stays resident and the work in flight), so that a pass reuses what the last one freed; never below
    ! the cache's floor
    pure integer(int64) function gpu_cache_cap( demand_bytes )
        integer(int64), intent(in) :: demand_bytes
        gpu_cache_cap = max(CACHE_FLOOR, demand_bytes)
    end function gpu_cache_cap

    ! the share of one of nparts parts on a device of device_bytes whose largest buffer is largest_bytes (either
    ! -1 when the device does not say), and the cache's cap with nothing resident. shares_host: the device's memory
    ! is the host's (the larger reserve)
    subroutine new( self, device_bytes, largest_bytes, nparts, shares_host )
        class(gpu_budget), intent(inout) :: self
        integer(int64),    intent(in)    :: device_bytes, largest_bytes
        integer,           intent(in)    :: nparts
        logical,           intent(in)    :: shares_host
        integer(int64) :: reserve
        call self%kill
        self%device  = device_bytes
        self%largest = largest_bytes
        self%nparts  = max(1, nparts)
        reserve      = gpu_runtime_reserve(shares_host)
        if( device_bytes > 0 )then
            self%share = max(0_int64, device_bytes / int(self%nparts, int64) - reserve)
            self%tile  = min(max(self%share / 2_int64, TILE_FLOOR), TILE_CAP)
        else
            ! a device that does not report its memory: the measured tile, and the cache at its floor
            self%share = 0_int64
            self%tile  = TILE_CAP
        endif
        self%exists = .true.
        call self%hold_resident(0_int64)
    end subroutine new

    ! nbytes more stay on the device across the part's calls (negative: released); the cache's cap follows, and
    ! the device that holds them sets it in its library
    subroutine hold_resident( self, nbytes )
        class(gpu_budget), intent(inout) :: self
        integer(int64),    intent(in)    :: nbytes
        self%resident = max(0_int64, self%resident + nbytes)
        self%top      = max(self%top, self%resident)
        self%cache    = max(CACHE_FLOOR, self%share - self%tile - self%resident)
        if( self%cache_cap >= 0_int64 ) self%cache = min(self%cache, self%cache_cap)
    end subroutine hold_resident

    ! caps MLX's cache at nbytes from now on, below the share's remainder
    subroutine cap_cache( self, nbytes )
        class(gpu_budget), intent(inout) :: self
        integer(int64),    intent(in)    :: nbytes
        self%cache_cap = max(0_int64, nbytes)
        call self%hold_resident(0_int64)
    end subroutine cap_cache

    ! the device's memory (bytes); -1 unknown
    integer(int64) function device_memory( self )
        class(gpu_budget), intent(in) :: self
        device_memory = self%device
    end function device_memory

    integer(int64) function share_bytes( self )
        class(gpu_budget), intent(in) :: self
        share_bytes = self%share
    end function share_bytes

    ! the bytes the arrays of one tile may take
    integer(int64) function tile_bytes( self )
        class(gpu_budget), intent(in) :: self
        tile_bytes = self%tile
    end function tile_bytes

    ! The bytes the work in flight of a match may take (its tiles' rows and its chunks of the screen): half the
    ! share between the tile's floor and the work's cap; the tile's where the device does not report its memory
    integer(int64) function work_bytes( self )
        class(gpu_budget), intent(in) :: self
        work_bytes = self%tile
        if( self%device > 0 ) work_bytes = min(max(self%share / 2_int64, TILE_FLOOR), GPU_WORK_CAP)
    end function work_bytes

    ! the bytes that stay on the device across the part's calls
    integer(int64) function resident_bytes( self )
        class(gpu_budget), intent(in) :: self
        resident_bytes = self%resident
    end function resident_bytes

    ! the most that stayed on the device at once since the budget was made: what a pass's record sets its peak against
    integer(int64) function resident_top_bytes( self )
        class(gpu_budget), intent(in) :: self
        resident_top_bytes = self%top
    end function resident_top_bytes

    integer(int64) function cache_bytes( self )
        class(gpu_budget), intent(in) :: self
        cache_bytes = self%cache
    end function cache_bytes

    ! the largest single buffer the device allocates (bytes); -1 unknown
    integer(int64) function largest_buffer( self )
        class(gpu_budget), intent(in) :: self
        largest_buffer = self%largest
    end function largest_buffer

    ! the budget's line for a log or a bench record
    function describe( self ) result( line )
        use simple_string_utils, only: int2str, bytes2str
        class(gpu_budget), intent(in) :: self
        character(len=:), allocatable :: line
        if( .not. self%exists )then
            line = 'no budget'
            return
        endif
        line = 'share '//bytes2str(self%share)//' of '//bytes2str(self%device)//' over '//int2str(self%nparts)//&
            &' part(s), tile '//bytes2str(self%tile)//', resident '//bytes2str(self%resident)//&
            &', cache cap '//bytes2str(self%cache)
    end function describe

    subroutine kill( self )
        class(gpu_budget), intent(inout) :: self
        self%device   = -1_int64
        self%largest  = -1_int64
        self%share    = 0_int64
        self%tile     = 0_int64
        self%resident = 0_int64
        self%top      = 0_int64
        self%cache    = 0_int64
        self%cache_cap = -1_int64
        self%nparts   = 1
        self%exists   = .false.
    end subroutine kill

end module simple_gpu_budget
