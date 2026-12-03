!@descr: shared low-level definitions for the FLEX heterogeneity workflow
module simple_defs_flex
use simple_defs, only: dp
implicit none
private

public :: FLEX_MAX_BW_GROW, FLEX_ACCUM_BYTE_BUDGET, FLEX_FSC_SIGNAL_THRESHOLD
public :: COV_LP_OVER_NYQUIST, COV_LP_DEFAULT, COV_MINBOX
public :: FLEX_INIT_MIN_NSTATES, FLEX_INIT_MIN_STATE_FRAC

integer,  parameter :: FLEX_MAX_BW_GROW          = 4
real(dp), parameter :: FLEX_ACCUM_BYTE_BUDGET    = 8.0d9
real(dp), parameter :: FLEX_FSC_SIGNAL_THRESHOLD = 0.143_dp

! flex_pca working sampling. 2*smpd_crop is the working Nyquist; the 1.25 safety factor keeps the
! covariance band clear of it
real,     parameter :: COV_LP_OVER_NYQUIST = 2.5
real,     parameter :: COV_LP_DEFAULT      = 16.0 !< default lp (A); smpd_target = lp / COV_LP_OVER_NYQUIST; also the flex_pca UI default
integer,  parameter :: COV_MINBOX          = 64   !< smallest working box

!> flex_pca state initialization of the refine3D workflows (simple_refine3D_flex_init): the smallest state
!! count it delivers, and the population floor (min_state_frac) it runs at unless the command line gives one
integer,  parameter :: FLEX_INIT_MIN_NSTATES    = 3
real,     parameter :: FLEX_INIT_MIN_STATE_FRAC = 0.1

end module simple_defs_flex
