!@descr: distance calculators and related functions for oris
submodule (simple_oris) simple_oris_dists
implicit none
#include "simple_local_flags.inc"

contains

    module pure real function euldist_inds( self, i, j )
        class(oris), intent(in) :: self
        integer,     intent(in) :: i, j
        euldist_inds = self%o(i).euldist.self%o(j)
    end function euldist_inds

    module pure real function euldist_ori( self, i, o )
        class(oris), intent(in) :: self
        integer,     intent(in) :: i
        class(ori),  intent(in) :: o
        euldist_ori = self%o(i).euldist.o
    end function euldist_ori

end submodule simple_oris_dists