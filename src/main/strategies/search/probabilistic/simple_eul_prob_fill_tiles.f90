!@descr: the dense 3D table's fill on the device's route: the map path with its dense rows and its joint in-plane screen on the calculator's device
! A tile is a run of one half's particles, cut by the device's capacity and never by the team; a pass's tiles are
! one sequence over both halves. A tile's device lane (its seeds, its rows and its joint in-plane screen on the
! device) runs on the primary thread while the other threads search the tile before; the device is called from
! that thread only and holds one tile at a time.
module simple_eul_prob_fill_tiles
use omp_lib,              only: omp_get_thread_num, omp_get_num_threads, omp_get_level, omp_get_wtime
use simple_defs,          only: dp, nthr_glob
use simple_error,         only: simple_exception
use simple_eul_prob_fill, only: eul_prob_fill, eul_prob_slot, eul_prob_candidates
use simple_eul_prob_tab,  only: eul_prob_tab
use simple_pftc_device,   only: pftc_tile
implicit none

public :: eul_prob_fill_tiles
private
#include "simple_local_flags.inc"

!> the device's route: the fill's stages tile by tile, the dense rows and the joint in-plane screen of a tile on the calculator's device
type, extends(eul_prob_fill) :: eul_prob_fill_tiles
    private
    type(eul_prob_slot),       allocatable :: slots(:)                  !< a thread's slot
    type(eul_prob_candidates), allocatable :: candidates(:,:)           !< a particle's record, of the tile searched and of the tile in its device lane
    class(pftc_tile),          allocatable :: tile                      !< the open tile
    logical,                   allocatable :: l_disk(:,:), l_prior(:,:) !< a particle of either tile: the disk's box, the shift prior
    integer                                :: capacity = 0              !< the particles of one half a tile holds
  contains
    procedure          :: run
    procedure          :: route_name
    procedure          :: kill
    procedure, private :: device_lane
end type eul_prob_fill_tiles

contains

    !> Fills the rows of particles i_first:i_last, tile by tile. A tile's device lane first (device_lane), then
    !! each particle's budget and refinements on the team, a slot a thread. While the team searches a tile the
    !! primary thread runs the next tile's device lane and joins the searches after it; the two tiles keep their
    !! particles' records and row minima in the two sets k. Every draw is keyed on the particle and the reference,
    !! so tile, team and thread change nothing
    subroutine run( self, tab, i_first, i_last )
        class(eul_prob_fill_tiles), intent(inout) :: self
        class(eul_prob_tab),        intent(inout) :: tab
        integer,                    intent(in)    :: i_first, i_last
        integer, allocatable :: tile_half(:), tile_first(:), tile_last(:)
        integer  :: ih, j0, j1, t0, t1, j, ithr, i_loc, nrec, ntiles, it, k
        real(dp) :: t_region, t_lane
        call self%new(tab, i_first, i_last)
        if( .not. self%on_map_path() ) THROW_HARD('the tile fill fills the map path only; eul_prob_fill_tiles')
        self%capacity = tab%b_ptr%pftc%tile_capacity()
        ! two lanes of a tile's row minima; the block kernel's rows are not this route's
        call self%new_work(tab, self%capacity, .false., .false., nlanes_route=2)
        ! the pass's tiles, the even half's first, and a record a particle of the largest
        nrec   = 1
        ntiles = 0
        do ih = 1,2
            call self%half_range(ih, j0, j1)
            if( j1 < j0 ) cycle
            nrec   = max(nrec, min(self%capacity, j1 - j0 + 1))
            ntiles = ntiles + (j1 - j0) / self%capacity + 1
        enddo
        allocate(tile_half(ntiles), tile_first(ntiles), tile_last(ntiles))
        it = 0
        do ih = 1,2
            call self%half_range(ih, j0, j1)
            do t0 = j0,j1,self%capacity
                it             = it + 1
                tile_half(it)  = ih
                tile_first(it) = t0
                tile_last(it)  = min(j1, t0 + self%capacity - 1)
            enddo
        enddo
        allocate(self%slots(nthr_glob), self%candidates(nrec,2), self%l_disk(self%capacity,2), self%l_prior(self%capacity,2))
        do ithr = 1,nthr_glob
            call self%new_slot(tab, self%slots(ithr))
        enddo
        do k = 1,2
            do j = 1,nrec
                call self%new_candidates(tab, self%candidates(j,k))
            enddo
        enddo
        t_region = omp_get_wtime()
        ! the first tile's device lane has the team to itself
        if( ntiles > 0 )then
            call tab%b_ptr%pftc%open_tile(tile_half(1) == 1, self%tile)
            call self%device_lane(tab, tile_first(1), tile_last(1), 1)
        endif
        do it = 1,ntiles
            ! the tile searched keeps set k, the next tile's device lane fills the other
            k  = 2 - mod(it, 2)
            t0 = tile_first(it)
            t1 = tile_last(it)
            if( it < ntiles ) call tab%b_ptr%pftc%open_tile(tile_half(it+1) == 1, self%tile)
            !$omp parallel default(shared) private(j,ithr,i_loc,t_lane) proc_bind(close)
            ! no barrier after the primary thread's block: the others search meanwhile
            !$omp masked
            if( it < ntiles )then
                t_lane = omp_get_wtime()
                call self%device_lane(tab, tile_first(it+1), tile_last(it+1), 3 - k)
                if( omp_get_num_threads() > 1 ) tab%fill_profile%lane_beside = tab%fill_profile%lane_beside + (omp_get_wtime() - t_lane)
            endif
            !$omp end masked
            ! a particle's remaining stages after the tile's joint in-plane screen; its cost depends on its shift
            ! searches and the primary thread joins late: the schedule is dynamic
            !$omp do schedule(dynamic)
            do j = t0,t1
                ithr  = omp_get_thread_num() + 1
                i_loc = self%particle_at(j)
                call self%keep(tab, self%slots(ithr), self%candidates(j-t0+1,k), ithr)
                call self%refine(tab, self%slots(ithr), self%candidates(j-t0+1,k), i_loc, tab%pinds(i_loc), ithr,&
                    &self%l_disk(j-t0+1,k), j-t0+1, k)
            enddo
            !$omp end do
            !$omp end parallel
        enddo
        tab%fill_profile%wall_region = tab%fill_profile%wall_region + (omp_get_wtime() - t_region)
        deallocate(tile_half, tile_first, tile_last)
        call self%deliver(tab)
        call self%kill
    end subroutine run

    !> The device lane of the open tile, particles t0:t1 of the batch's order, into set k: the seeds, the dense
    !! rows submitted to the device and collected, the candidate pools, the joint in-plane screen submitted and
    !! collected, the tile killed. Its loops take the team when the lane runs alone; on the primary thread of a
    !! region they stay on that thread, whatever nesting OpenMP allows: a second team would take the searches'
    !! thread slots
    subroutine device_lane( self, tab, t0, t1, k )
        class(eul_prob_fill_tiles), intent(inout) :: self
        class(eul_prob_tab),        intent(inout) :: tab
        integer,                    intent(in)    :: t0, t1, k
        real    :: no_seed(3)
        integer :: j, ithr, i_loc
        logical :: no_bank
        self%l_disk(:,k)  = .false.
        self%l_prior(:,k) = .false.
        ! each particle's seed before the tile's scores
        !$omp parallel do if(omp_get_level() == 0) default(shared) private(j,ithr,i_loc,no_seed,no_bank) proc_bind(close) schedule(static)
        do j = t0,t1
            ithr    = omp_get_thread_num() + 1
            i_loc   = self%particle_at(j)
            no_seed = 0.
            no_bank = .false.
            call self%seed(tab, j-t0+1, i_loc, tab%pinds(i_loc), ithr, no_seed, no_bank, self%l_disk(j-t0+1,k),&
                &self%l_prior(j-t0+1,k))
        enddo
        !$omp end parallel do
        call self%submit_tile(tab, self%tile, t0, t1)
        call self%collect_tile(tab, self%tile, t0, t1, k)
        ! each particle's candidate pool after the tile's scores
        !$omp parallel do if(omp_get_level() == 0) default(shared) private(j,ithr,i_loc) proc_bind(close) schedule(static)
        do j = t0,t1
            ithr  = omp_get_thread_num() + 1
            i_loc = self%particle_at(j)
            call self%candidate_pool(tab, self%slots(ithr), self%candidates(j-t0+1,k), i_loc, tab%pinds(i_loc), ithr,&
                &self%l_disk(j-t0+1,k), self%l_prior(j-t0+1,k))
        enddo
        !$omp end parallel do
        call self%submit_joint_inpl_screen(tab, self%tile, self%candidates(:,k), t0, t1)
        call self%collect_joint_inpl_screen(tab, self%tile, self%candidates(:,k), t0, t1)
        call self%tile%kill
        deallocate(self%tile)
    end subroutine device_lane

    function route_name( self ) result( name )
        class(eul_prob_fill_tiles), intent(in) :: self
        character(len=:), allocatable :: name
        name = 'tiles (the dense rows and the joint in-plane screen on the GPU)'
    end function route_name

    !> the open tile, the slots and the tile's flags, then the fill's own
    subroutine kill( self )
        class(eul_prob_fill_tiles), intent(inout) :: self
        integer :: ithr, k
        if( allocated(self%tile) )then
            call self%tile%kill
            deallocate(self%tile)
        endif
        if( allocated(self%slots) )then
            do ithr = 1,size(self%slots)
                call self%slots(ithr)%kill
            enddo
            deallocate(self%slots)
        endif
        if( allocated(self%candidates) )then
            do k = 1,size(self%candidates,2)
                do ithr = 1,size(self%candidates,1)
                    call self%candidates(ithr,k)%kill
                enddo
            enddo
            deallocate(self%candidates)
        endif
        if( allocated(self%l_disk)  ) deallocate(self%l_disk)
        if( allocated(self%l_prior) ) deallocate(self%l_prior)
        self%capacity = 0
        call self%kill_fill
    end subroutine kill

end module simple_eul_prob_fill_tiles
