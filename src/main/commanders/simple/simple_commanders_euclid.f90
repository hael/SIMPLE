!@descr: for sigma2 calculations in objfun=euclid 2D and 3D refinement
module simple_commanders_euclid
use simple_commanders_api
use simple_calc_pspec_strategy, only: run_calc_pspec
use simple_strategy_sigma2,     only: run_commit_sigma2
implicit none
private :: run_calc_pspec, run_commit_sigma2
#include "simple_local_flags.inc"

type, extends(commander_base) :: commander_calc_pspec
  contains
    procedure :: execute      => exec_calc_pspec
end type commander_calc_pspec

type, extends(commander_base) :: commander_commit_sigma2
  contains
    procedure :: execute      => exec_commit_sigma2
end type commander_commit_sigma2

contains

    subroutine exec_calc_pspec( self,cline )
        class(commander_calc_pspec), intent(inout) :: self
        class(cmdline),              intent(inout) :: cline
        call run_calc_pspec(cline)
    end subroutine exec_calc_pspec

    subroutine exec_commit_sigma2( self, cline )
        class(commander_commit_sigma2), intent(inout) :: self
        class(cmdline),                 intent(inout) :: cline
        call run_commit_sigma2(cline)
    end subroutine exec_commit_sigma2

end module simple_commanders_euclid
