!@descr: constants of the continuous Cartesian pose solves
module simple_defs_cartft
use simple_defs, only: dp, sp
implicit none
private

public :: CARTFT_LM_RELATIVE_TOL, CARTFT_SEED_LOSS_FLOOR

! the LM stops of both pose solves, relative to |f|: float32 objectives move the acceptance ratio by less than a
! tenth of its threshold above it
real(dp), parameter :: CARTFT_LM_RELATIVE_TOL = 3.e-5_dp
! Absolute normalized squared residual at a matched float32 transaction seed.
real(dp), parameter :: CARTFT_SEED_LOSS_FLOOR = (2._dp * real(epsilon(1._sp), dp))**2

end module simple_defs_cartft
