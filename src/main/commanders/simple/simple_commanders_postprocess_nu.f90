!@descr: nonuniform display-map postprocessing of a project state
module simple_commanders_postprocess_nu
use simple_commander_base,       only: commander_base
use simple_cmdline,              only: cmdline
use simple_jiffys,               only: simple_end
use simple_postprocess_strategy, only: run_postprocess_nu
implicit none

type, extends(commander_base) :: commander_postprocess_nu
  contains
    procedure :: execute      => exec_postprocess_nu
end type commander_postprocess_nu

contains

    subroutine exec_postprocess_nu( self, cline )
        class(commander_postprocess_nu), intent(inout) :: self
        class(cmdline),                  intent(inout) :: cline
        call run_postprocess_nu(cline)
        call simple_end('**** SIMPLE_POSTPROCESS_NU NORMAL STOP ****')
    end subroutine exec_postprocess_nu

end module simple_commanders_postprocess_nu
