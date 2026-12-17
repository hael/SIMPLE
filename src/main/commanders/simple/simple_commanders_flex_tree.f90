!@descr: flex_pca mode=tree: the FLEX state tree, driving flex_pca and refine3D per node
module simple_commanders_flex_tree
use simple_commanders_api,      only: builder, cmdline, commander_base, parameters, simple_end
use simple_commanders_flex_pca, only: commander_flex_pca, apply_flex_pca_defaults
implicit none

public :: commander_flex_tree
private

type, extends(commander_base) :: commander_flex_tree
  contains
    procedure :: execute => exec_flex_tree
end type commander_flex_tree

contains

    subroutine exec_flex_tree( self, cline )
        use simple_flex_tree_strategy,  only: flex_tree_strategy, create_flex_tree_strategy
        use simple_commanders_rec,      only: commander_rec3D
        use simple_commanders_refine3D, only: commander_refine3D
        class(commander_flex_tree), intent(inout) :: self
        class(cmdline),             intent(inout) :: cline
        class(flex_tree_strategy), allocatable :: strategy
        type(commander_flex_pca),  target      :: xflex
        type(commander_refine3D),  target      :: xrefine3D
        type(commander_rec3D),     target      :: xrec3D
        type(parameters) :: params
        type(builder)    :: build
        call apply_flex_pca_defaults(cline)
        strategy = create_flex_tree_strategy(cline)
        call strategy%set_runners(xflex, xrefine3D, xrec3D)
        call strategy%initialize(params, build, cline)
        call strategy%execute(params, cline)
        call strategy%finalize_run(params)
        call strategy%cleanup
        call build%kill_general_tbox
        call simple_end(strategy%end_message())
    end subroutine exec_flex_tree

end module simple_commanders_flex_tree
