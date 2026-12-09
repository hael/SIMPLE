!@descr: constants of the polar Fourier calculator that its host code and its device code share
module simple_defs_pftc
use simple_defs, only: sp, dp, TINY
implicit none
private

public :: REF_EVEN, REF_ODD, N_REF_PARITIES
public :: PFTC_DIST_INVALID, PFTC_DIST_VALID_BELOW, PFTC_DIST_CEILING

! the references' halves: the index of the even and of the odd half in the calculator's reference arrays
integer,  parameter :: REF_EVEN              = 1
integer,  parameter :: REF_ODD               = 2
integer,  parameter :: N_REF_PARITIES        = 2
! a Euclidean distance above the ceiling -log(TINY) is invalid; an invalid distance is set to the largest real,
! and a distance is valid when it is finite and below a tenth of that
real(sp), parameter :: PFTC_DIST_INVALID     = huge(1._sp)
real(sp), parameter :: PFTC_DIST_VALID_BELOW = 0.1 * huge(1._sp)
real(dp), parameter :: PFTC_DIST_CEILING     = -log(real(TINY, dp))

end module simple_defs_pftc
