!@descr: file names and constants of the solve3D workflows (solve3D_cavgs, the stage-1 starts)
module simple_defs_solve3D
implicit none

! Native final particle products; suffixes follow FINAL_STATE_FBODY and the state number.
character(len=*), parameter :: FINAL_FSC_SUFFIX         = '_fsc.tsv'
character(len=*), parameter :: FINAL_MASK_SUFFIX        = '_mask.mrc'
! the final's displays without the mask (with it they keep PPROC_SUFFIX and PPROC_NU_SUFFIX), and the automatic B's limit
character(len=*), parameter :: FINAL_PPROC_UNMASKED_SUFFIX    = '_pproc_unmasked'
character(len=*), parameter :: FINAL_PPROC_NU_UNMASKED_SUFFIX = '_pproc_nu_unmasked'
real,             parameter :: FINAL_AUTO_BFAC_MAX_CUTOFF_A   = 5. !< no automatic B at a cutoff this coarse or coarser
! a class-average final's resolution document (FINAL_RESOLUTION_FBODY//'_STATE'//NN); a particle final writes none
character(len=*), parameter :: FINAL_RESOLUTION_FBODY   = 'RESOLUTION_FINAL'

! solve3D_cavgs
character(len=*), parameter :: INI3D_STAGE_SUFFIX = '_ini3D'
character(len=*), parameter :: CAVGS_SIGMA2_STATE_FNAME = 'solve3D_cavgs_sigma2_state.bin'

! stage-1 starts (nstarts > 1): stashes of the run directory, docking band, weight bounds
integer,          parameter :: STARTS_MAX          = 5                    !< largest number of stage-1 starts
character(len=*), parameter :: STARTS_DIR_BODY     = 'stage1_start'       !< stash directory body; 0 is the state before stage 1
character(len=*), parameter :: STARTS_REPORT_FNAME = 'stage1_starts.txt'
real,             parameter :: STARTS_DOCK_HP      = 100.                 !< docking band, high-pass (A)
real,             parameter :: STARTS_AGREE_HP     = 80.                  !< agreement band, coarsest shell (A)
real,             parameter :: STARTS_AGREE_MIN    = 1.e-3                !< pair agreements are clamped to this from below
real,             parameter :: STARTS_SIGNAL_MAX   = 0.99                 !< a start's signal fraction is clamped to this from above

end module simple_defs_solve3D
