!@descr: the dense 3D table's fill binding and its default fill, apart from the table so that they may import the fill
submodule (simple_eul_prob_tab) simple_eul_prob_tab_fill
use simple_eul_prob_fill_blocks, only: eul_prob_fill_blocks
implicit none

contains

    !> the rows of particles i_first:i_last, by the table's fill. The fill leaves the table for the call, so that the
    !! table and its fill are not two arguments of one call; a fill that stops stops the program with it
    module subroutine fill_tab_range( self, i_first, i_last )
        class(eul_prob_tab), intent(inout) :: self
        integer,             intent(in)    :: i_first, i_last
        class(eul_prob_fill_base), allocatable :: fill
        call move_alloc(self%fill, fill)
        call fill%run(self, i_first, i_last)
        call move_alloc(fill, self%fill)
    end subroutine fill_tab_range

    !> the fill a new table has: the CPU route's blocks
    module subroutine set_default_fill( self )
        class(eul_prob_tab), intent(inout) :: self
        if( allocated(self%fill) )then
            call self%fill%kill
            deallocate(self%fill)
        endif
        allocate(eul_prob_fill_blocks :: self%fill)
    end subroutine set_default_fill

end submodule simple_eul_prob_tab_fill
