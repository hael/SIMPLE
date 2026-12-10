!@descr: the dense 3D table's fill on the device's route: the map path with its dense rows and its joint in-plane screen on the calculator's device
! A tile is a run of one half's particles, cut by the device's capacity and never by the team. The device is
! called from one thread outside every parallel region; the host's team runs the other stages.
module simple_eul_prob_fill_tiles
use omp_lib,              only: omp_get_thread_num, omp_get_wtime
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
    type(eul_prob_slot),       allocatable :: slots(:)              !< a thread's slot
    type(eul_prob_candidates), allocatable :: candidates(:)         !< a particle of the tile's record: its candidate pool and its joint in-plane screen
    class(pftc_tile),          allocatable :: tile                  !< the open tile
    logical,                   allocatable :: l_disk(:), l_prior(:) !< a particle of the tile: the disk's box, the shift prior
    integer                                :: capacity = 0          !< the particles of one half a tile holds
  contains
    procedure :: run
    procedure :: route_name
    procedure :: kill
end type eul_prob_fill_tiles

contains

    !> Fills the rows of particles i_first:i_last, tile by tile: the seeds on the team, the dense rows submitted to
    !! the device and collected, the candidate pools on the team, the joint in-plane screen submitted and collected, then each particle's budget
    !! and refinements on the team, a slot a thread and a record a particle of the tile. Every draw is keyed on the
    !! particle and the reference, so tile, team and thread change nothing
    subroutine run( self, tab, i_first, i_last )
        class(eul_prob_fill_tiles), intent(inout) :: self
        class(eul_prob_tab),        intent(inout) :: tab
        integer,                    intent(in)    :: i_first, i_last
        real     :: no_seed(3)
        integer  :: ih, j0, j1, t0, t1, j, ithr, i_loc, nrec
        logical  :: no_bank
        real(dp) :: t_region
        call self%new(tab, i_first, i_last)
        if( .not. self%on_map_path() ) THROW_HARD('the tile fill fills the map path only; eul_prob_fill_tiles')
        self%capacity = tab%b_ptr%pftc%tile_capacity()
        ! one lane of a tile's row minima; the block kernel's rows are not this route's
        call self%new_work(tab, self%capacity, .false., .false.)
        ! a record a particle of the largest tile this range holds
        nrec = 1
        do ih = 1,2
            call self%half_range(ih, j0, j1)
            nrec = max(nrec, min(self%capacity, j1 - j0 + 1))
        enddo
        allocate(self%slots(nthr_glob), self%candidates(nrec), self%l_disk(self%capacity), self%l_prior(self%capacity))
        do ithr = 1,nthr_glob
            call self%new_slot(tab, self%slots(ithr))
        enddo
        do j = 1,nrec
            call self%new_candidates(tab, self%candidates(j))
        enddo
        t_region = omp_get_wtime()
        do ih = 1,2
            call self%half_range(ih, j0, j1)
            do t0 = j0,j1,self%capacity
                t1 = min(j1, t0 + self%capacity - 1)
                self%l_disk  = .false.
                self%l_prior = .false.
                ! each particle's seed before the tile's scores
                !$omp parallel do default(shared) private(j,ithr,i_loc,no_seed,no_bank) proc_bind(close) schedule(static)
                do j = t0,t1
                    ithr    = omp_get_thread_num() + 1
                    i_loc   = self%particle_at(j)
                    no_seed = 0.
                    no_bank = .false.
                    call self%seed(tab, j-t0+1, i_loc, tab%pinds(i_loc), ithr, no_seed, no_bank, self%l_disk(j-t0+1),&
                        &self%l_prior(j-t0+1))
                enddo
                !$omp end parallel do
                call tab%b_ptr%pftc%open_tile(ih == 1, self%tile)
                call self%submit_tile(tab, self%tile, t0, t1)
                call self%collect_tile(tab, self%tile, t0, t1)
                ! each particle's candidate pool after the tile's scores
                !$omp parallel do default(shared) private(j,ithr,i_loc) proc_bind(close) schedule(static)
                do j = t0,t1
                    ithr  = omp_get_thread_num() + 1
                    i_loc = self%particle_at(j)
                    call self%candidate_pool(tab, self%slots(ithr), self%candidates(j-t0+1), i_loc, tab%pinds(i_loc), ithr,&
                        &self%l_disk(j-t0+1), self%l_prior(j-t0+1))
                enddo
                !$omp end parallel do
                call self%submit_joint_inpl_screen(tab, self%tile, self%candidates, t0, t1)
                call self%collect_joint_inpl_screen(tab, self%tile, self%candidates, t0, t1)
                call self%tile%kill
                deallocate(self%tile)
                ! a particle's remaining stages after the tile's joint in-plane screen; its cost depends on its shift searches: the
                ! schedule is dynamic
                !$omp parallel do default(shared) private(j,ithr,i_loc) proc_bind(close) schedule(dynamic)
                do j = t0,t1
                    ithr  = omp_get_thread_num() + 1
                    i_loc = self%particle_at(j)
                    call self%keep(tab, self%slots(ithr), self%candidates(j-t0+1), ithr)
                    call self%refine(tab, self%slots(ithr), self%candidates(j-t0+1), i_loc, tab%pinds(i_loc), ithr,&
                        &self%l_disk(j-t0+1), j-t0+1, 1)
                enddo
                !$omp end parallel do
            enddo
        enddo
        tab%fill_profile%wall_region = tab%fill_profile%wall_region + (omp_get_wtime() - t_region)
        call self%deliver(tab)
        call self%kill
    end subroutine run

    function route_name( self ) result( name )
        class(eul_prob_fill_tiles), intent(in) :: self
        character(len=:), allocatable :: name
        name = 'tiles (the dense rows and the joint in-plane screen on the GPU)'
    end function route_name

    !> the open tile, the slots and the tile's flags, then the fill's own
    subroutine kill( self )
        class(eul_prob_fill_tiles), intent(inout) :: self
        integer :: ithr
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
            do ithr = 1,size(self%candidates)
                call self%candidates(ithr)%kill
            enddo
            deallocate(self%candidates)
        endif
        if( allocated(self%l_disk)  ) deallocate(self%l_disk)
        if( allocated(self%l_prior) ) deallocate(self%l_prior)
        self%capacity = 0
        call self%kill_fill
    end subroutine kill

end module simple_eul_prob_fill_tiles
