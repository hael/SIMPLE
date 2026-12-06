!@descr: working state of simple_nu_filter, shared by its submodules (the filter bank, label field and evidence)
module simple_nu_filter_vars
use simple_image, only: image
use simple_timer, only: timer_int_kind
implicit none
public

integer,          parameter   :: NU_LABEL_KIND     = selected_int_kind(4)
real,             parameter   :: lowpass_limits(8) = [20.,15.,12.,10.,8.,6.,5.,4.]
real,             allocatable :: dmats_mask(:,:)
! Raw (unsmoothed) mask-packed unaries of every candidate, for the like-for-like selection in
! optimize_nu_cutoff_finds, which dmats_mask's per-candidate radii cannot give. Released with dmats_mask.
real,             allocatable :: raw_dmats_mask(:,:)
! The smoothing norm at each candidate's radius, mask-packed by setup_nu_dmats: optimize_nu_cutoff_finds smooths at the
! same radii and loads these instead of smoothing the mask again. Released with dmats_mask.
real,                        allocatable :: norms_mask(:,:)
real,                        allocatable :: bwfilters(:,:)
real,                        allocatable :: candidate_coords(:)
integer(kind=NU_LABEL_KIND), allocatable :: filtmap(:,:,:)
integer,                     allocatable :: cutoff_finds(:)
! Raw coarsest-candidate (nu_ev_base) and best-candidate (nu_ev_best) unaries for envelope masking:
! dmats_mask's per-candidate radii (30 A for the coarsest) would erode the boundary, so
! calc_nu_evidence_margin smooths their difference once at the caller's scale.
real,             allocatable :: nu_ev_base(:)
real,             allocatable :: nu_ev_best(:)
logical,          allocatable :: nu_lmask(:,:,:)
integer,          allocatable :: nu_mask_vox(:,:)
! Packed in nu_mask_vox order. Exact zero/zero voxels from a constrained
! reconstruction are excluded from envelope calibration and order-mask selection.
logical,          allocatable :: nu_observed_mask(:)
real,             allocatable :: nu_smooth_norm(:,:,:)
! The filter scores candidates over the NU sphere. An optional solvent clamp
! fixes the background to the coarsest label before and after Potts smoothing.
logical,          allocatable :: nu_solvent_lmask(:,:,:) !< .true. = outside the envelope (solvent)
logical                       :: nu_l_solvent_clamp = .false.
! Name of the envelope reported when the filter clamps the background.
character(len=32) :: nu_solvent_clamp_source = 'density_envelope'
! Evidence-envelope null. Spherical base pair: margin median/MAD over the observed support (no shell).
! Envelope-constrained pair (set_nu_evidence_null_shell): null on the density envelope's dilation
! ring at full base-support weight; labels free only on the observed density envelope.
logical,          allocatable :: nu_calib_lmask(:)         !< labels free here; fixed solvent elsewhere
logical,          allocatable :: nu_null_lmask(:)          !< null statistics estimated here (the Euclidean shell)
integer                       :: n_nu_calib            = 0
integer                       :: n_nu_null             = 0
integer                       :: nu_bank_cap_find      = 0 !< FSC-anchored static-bank cap in Fourier shells; 0 = uncapped (no fsc_res)
type(image),      allocatable :: aux_even_bank(:), aux_odd_bank(:)
integer                       :: ldim(3), box
integer                       :: n_nu_mask             = 0
integer                       :: nu_smooth_norm_radius = -1
real                          :: smpd
logical                       :: nu_l_report           = .true.
integer                       :: nu_aux_replacement_label      = 0
real                          :: nu_aux_replacement_resolution = 0.
! Wall seconds of the current sequence (from setup_nu_dmats) under L_BENCH_GLOB, for the volume-assembly report:
! candidate filtering, the objective, the label optimisation (of it: the level smoothings and comparisons, the
! ordered-label Potts sweeps), the composition
real(timer_int_kind) :: nu_rt_filtering  = 0., nu_rt_objective = 0., nu_rt_optimise = 0., nu_rt_compose = 0.
real(timer_int_kind) :: nu_rt_opt_levels = 0., nu_rt_opt_potts = 0.

end module simple_nu_filter_vars
