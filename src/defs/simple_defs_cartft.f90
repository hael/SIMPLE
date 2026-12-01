!@descr: constants of the continuous Cartesian pose solves
module simple_defs_cartft
use simple_defs, only: dp
implicit none
private

public :: CARTFT_LM_RELATIVE_TOL

! the LM stops of both pose solves, relative to |f|: float32 objectives move the acceptance ratio by less than a
! tenth of its threshold above it (doc/policies/precision_validation_policy.md, section 5)
real(dp), parameter :: CARTFT_LM_RELATIVE_TOL = 3.e-5_dp

end module simple_defs_cartft
