!@descr: the dense 3D table's fill on the CPU route: the loop over blocks of one half, a slot and a particle's record a thread
module simple_eul_prob_fill_blocks
use omp_lib,              only: omp_get_max_threads, omp_get_thread_num, omp_get_wtime
use simple_defs,          only: dp, nthr_glob
use simple_eul_prob_fill, only: eul_prob_fill, eul_prob_slot, eul_prob_candidates
use simple_eul_prob_tab,  only: eul_prob_tab
use simple_polarft_calc,  only: PFTC_BLOCK_NB
implicit none

public :: eul_prob_fill_blocks
private

!> the CPU route: the fill's stages over blocks of one half, a block processed whole by one thread
type, extends(eul_prob_fill) :: eul_prob_fill_blocks
    private
    type(eul_prob_slot),       allocatable :: slots(:)      !< a thread's slot
    type(eul_prob_candidates), allocatable :: candidates(:) !< and the record of its particle
    integer,                   allocatable :: blocks(:,:)   !< the batch's blocks: first and last position in the fill's order
    integer                                :: nblocks = 0
  contains
    procedure          :: run
    procedure          :: route_name
    procedure          :: kill
    procedure, private :: cut_blocks
end type eul_prob_fill_blocks

contains

    !> Fills the rows of particles i_first:i_last. A block's cost depends on its particles' shift searches, so the
    !! schedule is dynamic. A block is processed whole by one thread with its own slot and search objects, writing
    !! only its particles' rows; every draw is keyed on the particle and the reference, so the thread and the block
    !! it meets change nothing. Each particle's seed, the block's rows scored at once, then each particle's
    !! remaining stages in the order of its path
    subroutine run( self, tab, i_first, i_last )
        class(eul_prob_fill_blocks), intent(inout) :: self
        class(eul_prob_tab),         intent(inout) :: tab
        integer,                     intent(in)    :: i_first, i_last
        real     :: shift_seed_b(3,PFTC_BLOCK_NB), temps_b(PFTC_BLOCK_NB)
        integer  :: iptcls_b(PFTC_BLOCK_NB), i_b(PFTC_BLOCK_NB), nb_loc, b, j0, j1, ib, ithr
        logical  :: l_bank_b(PFTC_BLOCK_NB), l_disk_b(PFTC_BLOCK_NB), l_prior_b(PFTC_BLOCK_NB)
        real(dp) :: t_region
        logical  :: l_doshift, l_map
        call self%new(tab, i_first, i_last)
        call self%new_work(tab, PFTC_BLOCK_NB, .true., .true.)
        l_doshift = tab%p_ptr%l_doshift
        l_map     = tab%p_ptr%l_centring
        call self%cut_blocks(i_first, i_last)
        allocate(self%slots(nthr_glob), self%candidates(nthr_glob))
        if( l_doshift .and. l_map )then
            do ithr = 1,nthr_glob
                call self%new_slot(tab, self%slots(ithr))
                call self%new_candidates(tab, self%candidates(ithr))
            enddo
        endif
        t_region = omp_get_wtime()
        !$omp parallel do default(shared) proc_bind(close) schedule(dynamic)&
        !$omp& private(ib,ithr,j0,j1,nb_loc,b,shift_seed_b,temps_b,iptcls_b,i_b,l_bank_b,l_disk_b,l_prior_b)
        do ib = 1,self%nblocks
            ithr         = omp_get_thread_num() + 1
            j0           = self%blocks(1,ib)
            j1           = self%blocks(2,ib)
            nb_loc       = j1 - j0 + 1
            shift_seed_b = 0.
            l_bank_b     = .false.
            l_disk_b     = .false.
            l_prior_b    = .false.
            do b = 1,nb_loc
                i_b(b)      = self%particle_at(j0+b-1)
                iptcls_b(b) = tab%pinds(i_b(b))
                temps_b(b)  = tab%b_ptr%pftc%ptcl_posterior_temp(iptcls_b(b))
                if( l_doshift ) call self%seed(tab, b, i_b(b), iptcls_b(b), ithr, shift_seed_b(:,b), l_bank_b(b),&
                    &l_disk_b(b), l_prior_b(b))
            enddo
            call self%score(tab, j0, j1, ithr, iptcls_b, temps_b, l_bank_b)
            do b = 1,nb_loc
                if( l_doshift )then
                    if( l_map )then
                        call self%candidate_pool(tab, self%slots(ithr), self%candidates(ithr), i_b(b), iptcls_b(b), ithr, l_disk_b(b),&
                            &l_prior_b(b))
                        call self%joint_inpl_screen(tab, self%candidates(ithr), iptcls_b(b), ithr)
                        call self%keep(tab, self%slots(ithr), self%candidates(ithr), ithr)
                        call self%refine(tab, self%slots(ithr), self%candidates(ithr), i_b(b), iptcls_b(b), ithr, l_disk_b(b), b, ithr)
                    else
                        call self%refine_seeded(tab, i_b(b), iptcls_b(b), ithr, shift_seed_b(:,b))
                        call self%diagnose(tab, b, i_b(b), iptcls_b(b), ithr, shift_seed_b(2:3,b), l_bank_b(b))
                    endif
                else
                    call self%temper(tab, i_b(b), iptcls_b(b))
                    call self%diagnose(tab, b, i_b(b), iptcls_b(b), ithr, [0.,0.], .false.)
                endif
            enddo
        enddo
        !$omp end parallel do
        tab%fill_profile%wall_region = tab%fill_profile%wall_region + (omp_get_wtime() - t_region)
        call self%deliver(tab)
        call self%kill
    end subroutine run

    function route_name( self ) result( name )
        class(eul_prob_fill_blocks), intent(in) :: self
        character(len=:), allocatable :: name
        name = 'blocks (the CPU route)'
    end function route_name

    !> each half in blocks of min(PFTC_BLOCK_NB, max(4, n_half / (2 nteam))) so that the team gets two or more each
    subroutine cut_blocks( self, i_first, i_last )
        class(eul_prob_fill_blocks), intent(inout) :: self
        integer,                     intent(in)    :: i_first, i_last
        integer :: ih_loc, j0_loc, j1_loc, j_loc, bsz_loc, nteam
        nteam = omp_get_max_threads()
        allocate(self%blocks(2,i_last-i_first+1))
        self%nblocks = 0
        do ih_loc = 1,2
            call self%half_range(ih_loc, j0_loc, j1_loc)
            if( j1_loc < j0_loc ) cycle
            bsz_loc = min(PFTC_BLOCK_NB, max(4, (j1_loc - j0_loc + 1) / (2 * nteam)))
            do j_loc = j0_loc,j1_loc,bsz_loc
                self%nblocks = self%nblocks + 1
                self%blocks(:,self%nblocks) = [j_loc, min(j_loc + bsz_loc - 1, j1_loc)]
            enddo
        enddo
    end subroutine cut_blocks

    !> the slots and the blocks, then the fill's own
    subroutine kill( self )
        class(eul_prob_fill_blocks), intent(inout) :: self
        integer :: ithr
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
        if( allocated(self%blocks) ) deallocate(self%blocks)
        self%nblocks = 0
        call self%kill_fill
    end subroutine kill

end module simple_eul_prob_fill_blocks
