!@descr: volume-domain nonuniform filtering of even/odd volumes
! Sequence: setup_nu_dmats -> optimize_nu_cutoff_finds -> nu_filter_vols -> cleanup_nu_filter.
! Bank: static ladder lowpass_limits, cut at fsc_res/NU_BANK_FSC_HEADROOM when given (>= 2 rungs);
! an auxiliary (ML) pair at or beyond the finest retained rung is appended at that rung's Potts coordinate.
! The last label is the finest member and the matching low-pass handoff.
module simple_nu_filter
use simple_core_module_api
use simple_image, only: image
use simple_butterworth
use simple_tent_smooth,            only: tent_smooth_3d
use simple_neighs,                 only: neigh_8_3D
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
! the filter's working state, kept in its own module because only the submodules use it: declared
! here it would be unused private module state (gfortran -Wunused-value); imported whole so the
! submodules reach it by host association without an only-list of names this module never uses
use simple_nu_filter_vars
implicit none

public :: nu_filtered_halves
public :: setup_nu_dmats, optimize_nu_cutoff_finds, nu_filter_vols, cleanup_nu_filter, &
          calc_filtmap_lowpass_stats, print_nu_filtmap_lowpass_stats, calc_filtmap_lowpass_histogram,&
          print_filtmap_lowpass_histogram, analyze_filtmap_neighbor_continuity,&
          get_nu_filter_bank_finest_lp, get_nu_filtmap_finest_selected_lp, get_nu_filter_timings,&
          get_nu_local_resolution_map, write_nu_local_resolution_map, NU_DEV_OUTPUT,&
          NU_ALIGN_LP_MIN_ASSIGNED_PCT, NU_ALIGN_LP_MIN_POPULATED_PCT
public :: segment_nu_evidence, taper_nu_cutoffs
public :: run_all_nu_filter_tests, run_all_nu_filter_lib_tests
private
#include "simple_local_flags.inc"

! Static-bank cap: with fsc_res, keep rungs at or coarser than fsc_res/NU_BANK_FSC_HEADROOM (>= 2);
! without it (nu_filt3D) the bank is uncapped. Above the two-rung floor the cap bounds the
! handoff's lead over the FSC.
real,    parameter :: NU_BANK_FSC_HEADROOM             = 1.5
! Hard cap on mask-packed distance-matrix columns retained for NU optimization.
integer, parameter :: NU_DMAT_CANDIDATE_CAP            = 24
! Candidate-scale objective smoothing. The normalized unary objective for a
! candidate with low-pass L is averaged over an AWF-like local support:
! radius_A = 0.5 * NU_OBJECTIVE_SMOOTH_AWF * L, capped below. Increasing AWF
! makes local evidence more collective; lowering it makes assignments more
! voxel-local. The cap prevents very coarse candidates from washing out the
! objective over an unrealistically large support.
real,    parameter :: NU_OBJECTIVE_SMOOTH_AWF          = 3.0
real,    parameter :: NU_OBJECTIVE_SMOOTH_RADIUS_FRAC  = 0.5
real,    parameter :: NU_OBJECTIVE_SMOOTH_MAX_RADIUS_A = 30.0
! Largest representable NU unary with useful relative precision. The image
! objective uses the same bound before its single-precision smoothing volume
! is formed. This is still overwhelmingly unfavorable relative to ordinary
! noise-normalized squared-error costs, without behaving like a numeric sentinel.
real,    parameter :: NU_OBJECTIVE_UNARY_CAP           = 1. / epsilon(1.)
! Report continuity health using the same hinge as the ordered-label prior:
! one-step retained-bank transitions are tolerated, larger jumps are penalized.
integer, parameter :: DISCONT_STEP_THRESH              = 1
integer, parameter :: NU_LABEL_SMOOTH_MAXITS           = 6
! Adjacent ladder-coordinate jumps are tolerated by the ordered-label Potts prior; the linear-quadratic
! hinge prices larger ones. The auxiliary label shares the finest rung's coordinate (setup_nu_candidate_coords).
integer, parameter :: NU_LABEL_SMOOTH_STEP_TOL         = 1
integer, parameter :: NU_LABEL_SMOOTH_NNEIGH           = 26
integer, parameter :: NU_LABEL_SMOOTH_NCOLORS          = 8
real,    parameter :: NU_LABEL_SMOOTH_BETA_FRAC        = 2.0
real,    parameter :: NU_LABEL_SMOOTH_QUAD_FRAC        = 1.0
real,    parameter :: NU_LABEL_SMOOTH_TIE_EPS          = 1.e-6
! Default gate of get_nu_filtmap_finest_selected_lp: the finest cutoff selected (it or finer) by at
! least this percentage of the assigned voxels. Diagnostic.
real,    parameter :: NU_ALIGN_LP_MIN_ASSIGNED_PCT     = 5.0
! Diagnostic only: finest label whose cumulative population reaches this % of the assigned voxels,
! quoted on the NU HANDOFF line. The handoff itself is the finest bank member (get_nu_filter_bank_finest_lp).
real,    parameter :: NU_ALIGN_LP_MIN_POPULATED_PCT    = 1.0
! Opt-in diagnostics for NU-filter development. Keep normal runs concise; this
! flag restores the detailed candidate, smoothing, and continuity logs.
logical :: NU_DEV_OUTPUT = .false.

! the candidates' filtered halves setup_nu_dmats keeps for nu_filter_vols, which then composes without filtering
! again: the coarsest candidate whole, the finer rungs at the support's voxels (the auxiliary pair is its own volume)
type :: nu_filtered_halves
    private
    real, allocatable :: coarse(:,:,:,:) ! the coarsest candidate's even and odd volumes
    real, allocatable :: packed(:,:,:)   ! (support voxel, rung 2 to the finest rung, half)
  contains
    procedure :: new  => new_nu_filtered_halves
    procedure :: kill => kill_nu_filtered_halves
end type nu_filtered_halves

interface

    ! In submodule: simple_nu_filter_envmask.f90
    module subroutine segment_nu_evidence( even, odd, nsigma, lp, density, core, dilated, signal, valid, base_support )
        class(image),              intent(in)  :: even, odd, density, core, dilated
        real,                      intent(in)  :: nsigma, lp
        logical,      allocatable, intent(out) :: signal(:,:,:)
        logical,                   intent(out) :: valid
        class(image), optional,    intent(in)  :: base_support
    end subroutine segment_nu_evidence

    module subroutine taper_nu_cutoffs( envelope )
        class(image), intent(in) :: envelope
    end subroutine taper_nu_cutoffs

    ! In submodule: simple_nu_filter_state.f90
    module real function cutoff_find_to_lowpass_limit( icut )
        integer, intent(in) :: icut
    end function cutoff_find_to_lowpass_limit

    module real function nu_label_lowpass_limit( ilabel )
        integer, intent(in) :: ilabel
    end function nu_label_lowpass_limit

    module logical function nu_label_is_aux_replacement( ilabel )
        integer, intent(in) :: ilabel
    end function nu_label_is_aux_replacement

    module subroutine get_nu_filter_timings( filtering, objective, optimise, compose, opt_levels, opt_potts )
        real(dp), intent(out) :: filtering, objective, optimise, compose, opt_levels, opt_potts
    end subroutine get_nu_filter_timings

    module subroutine init_nu_filter( vol_even, vol_odd, fsc_res )
        class(image),   intent(in) :: vol_even, vol_odd
        real, optional, intent(in) :: fsc_res
    end subroutine init_nu_filter

    module subroutine release_nu_filter_unary_storage
    end subroutine release_nu_filter_unary_storage

    module subroutine release_nu_smooth_norm
    end subroutine release_nu_smooth_norm

    module subroutine load_nu_smooth_norm( lp_angstrom, packed )
        real, intent(in) :: lp_angstrom
        real, intent(in) :: packed(:)
    end subroutine load_nu_smooth_norm

    module subroutine cleanup_nu_filter
    end subroutine cleanup_nu_filter

    module subroutine cleanup_aux_bank
    end subroutine cleanup_aux_bank

    module subroutine validate_aux_volumes( aux_even, aux_odd )
        type(image), intent(in) :: aux_even(:), aux_odd(:)
    end subroutine validate_aux_volumes

    module subroutine stash_aux_volumes( aux_even, aux_odd )
        type(image), intent(in) :: aux_even(:), aux_odd(:)
    end subroutine stash_aux_volumes

    module subroutine setup_nu_mask_voxels
    end subroutine setup_nu_mask_voxels

    module real function nu_objective_smooth_radius_angstrom( lp_angstrom )
        real, intent(in) :: lp_angstrom
    end function nu_objective_smooth_radius_angstrom

    module integer function nu_objective_smooth_radius_pixels( lp_angstrom )
        real, intent(in) :: lp_angstrom
    end function nu_objective_smooth_radius_pixels

    module subroutine smooth_nu_objective( dmat, tmp, lp_angstrom )
        real, intent(inout) :: dmat(:,:,:)
        real, intent(inout) :: tmp(:,:,:)
        real, intent(in)    :: lp_angstrom
    end subroutine smooth_nu_objective

    module subroutine pack_nu_dmat_candidate( dmat_full, icand )
        real,    intent(in) :: dmat_full(:,:,:)
        integer, intent(in) :: icand
    end subroutine pack_nu_dmat_candidate

    module subroutine pack_nu_raw_candidate( dmat_full, icand )
        real,    intent(in) :: dmat_full(:,:,:)
        integer, intent(in) :: icand
    end subroutine pack_nu_raw_candidate

    module subroutine unpack_nu_raw_candidate( icand, dmat_full )
        integer, intent(in)    :: icand
        real,    intent(inout) :: dmat_full(:,:,:)
    end subroutine unpack_nu_raw_candidate

    module subroutine pack_nu_full_to_mask( dmat_full, packed )
        real, intent(in)    :: dmat_full(:,:,:)
        real, intent(inout) :: packed(:)
    end subroutine pack_nu_full_to_mask

    module subroutine prepare_nu_candidate_fts( vol_even, vol_odd, ft_even, ft_odd, filt_even, filt_odd )
        class(image), intent(in)    :: vol_even, vol_odd
        type(image),  intent(inout) :: ft_even, ft_odd, filt_even, filt_odd
    end subroutine prepare_nu_candidate_fts

    module subroutine filter_nu_candidate( i, ft_even, ft_odd, filt_even, filt_odd )
        integer,     intent(in)    :: i
        type(image), intent(in)    :: ft_even, ft_odd
        type(image), intent(inout) :: filt_even, filt_odd
    end subroutine filter_nu_candidate

    ! In submodule: simple_nu_filter_bank.f90
    module subroutine setup_nu_dmats( vol_even, vol_odd, mskdiam, aux_resolutions, aux_even, aux_odd, fsc_res, filtered )
        class(image),                       intent(in)    :: vol_even, vol_odd
        real,                               intent(in)    :: mskdiam
        real,                               intent(in)    :: aux_resolutions(:)
        type(image),              optional, intent(in)    :: aux_even(:), aux_odd(:)
        real,                     optional, intent(in)    :: fsc_res  ! pair FSC=0.143 resolution in A; caps the bank
        type(nu_filtered_halves), optional, intent(inout) :: filtered ! the candidates kept for nu_filter_vols
    end subroutine setup_nu_dmats

    module subroutine new_nu_filtered_halves( self, ncand )
        class(nu_filtered_halves), intent(inout) :: self
        integer,                   intent(in)    :: ncand
    end subroutine new_nu_filtered_halves

    module subroutine kill_nu_filtered_halves( self )
        class(nu_filtered_halves), intent(inout) :: self
    end subroutine kill_nu_filtered_halves

    module subroutine setup_nu_candidate_coords( n_candidates )
        integer, intent(in) :: n_candidates
    end subroutine setup_nu_candidate_coords

    module integer function nu_static_ladder_count( n_base )
        integer, intent(in) :: n_base
    end function nu_static_ladder_count

    module real function nu_potts_coord_for_label( ilabel, n_base )
        integer, intent(in) :: ilabel, n_base
    end function nu_potts_coord_for_label

    module real function get_nu_filter_bank_finest_lp()
    end function get_nu_filter_bank_finest_lp

    module subroutine optimize_nu_cutoff_finds
    end subroutine optimize_nu_cutoff_finds

    module subroutine clamp_nu_filtmap_labels( n_base )
        integer, intent(in) :: n_base
    end subroutine clamp_nu_filtmap_labels

    module subroutine log_nu_candidate_selection_counts( candmap, n_base, stage )
        integer(kind=NU_LABEL_KIND), intent(in) :: candmap(:,:,:)
        integer,                     intent(in) :: n_base
        character(len=*),            intent(in) :: stage
    end subroutine log_nu_candidate_selection_counts

    module subroutine log_nu_candidate_coords
    end subroutine log_nu_candidate_coords

    module real function nu_candidate_coord_for_label( ilabel )
        integer, intent(in) :: ilabel
    end function nu_candidate_coord_for_label

    ! In submodule: simple_nu_filter_potts.f90
    module subroutine refine_nu_candidate_map_ordered_labels( candmap, n_candidates, beta )
        real,                        intent(in)    :: beta
        integer(kind=NU_LABEL_KIND), intent(inout) :: candmap(:,:,:)
        integer,                     intent(in)    :: n_candidates
    end subroutine refine_nu_candidate_map_ordered_labels

    module real function estimate_nu_label_smooth_beta( n_candidates )
        integer, intent(in) :: n_candidates
    end function estimate_nu_label_smooth_beta

    module real function nu_label_smooth_neighborhood_cost( icand, candmap, neigh, nsz )
        integer,                     intent(in) :: icand, neigh(3,NU_LABEL_SMOOTH_NNEIGH), nsz
        integer(kind=NU_LABEL_KIND), intent(in) :: candmap(:,:,:)
    end function nu_label_smooth_neighborhood_cost

    module real function nu_label_smooth_pair_cost( icand, jcand )
        integer, intent(in) :: icand, jcand
    end function nu_label_smooth_pair_cost

    module real function nu_label_smooth_coord_pair_cost( icoord, jcoord )
        real, intent(in) :: icoord, jcoord
    end function nu_label_smooth_coord_pair_cost

    module integer function nu_label_smooth_color( i, j, k )
        integer, intent(in) :: i, j, k
    end function nu_label_smooth_color

    module logical function nu_label_smooth_is_better( e, best_e )
        real, intent(in) :: e, best_e
    end function nu_label_smooth_is_better

    module real function calc_nu_label_smooth_site_energy( candmap, beta )
        integer(kind=NU_LABEL_KIND), intent(in) :: candmap(:,:,:)
        real,                        intent(in) :: beta
    end function calc_nu_label_smooth_site_energy

    ! In submodule: simple_nu_filter_apply.f90
    ! Filtered even/odd references from the competition pair and current label field;
    ! the auxiliary label comes from the auxiliary pair; with filtered, composed from the candidates setup_nu_dmats kept
    module subroutine nu_filter_vols( vol_even, vol_odd, vol_src_even, vol_src_odd, filtered )
        class(image),                       intent(out) :: vol_even, vol_odd
        class(image),                       intent(in)  :: vol_src_even, vol_src_odd
        type(nu_filtered_halves), optional, intent(in)  :: filtered
    end subroutine nu_filter_vols

    ! In submodule: simple_nu_filter_stats.f90
    module subroutine calc_filtmap_lowpass_stats( statvars, mask )
        type(stats_struct), intent(out) :: statvars
        logical, optional,  intent(in)  :: mask(:,:,:)
    end subroutine calc_filtmap_lowpass_stats

    module subroutine calc_filtmap_lowpass_histogram( counts, percentages, mask )
        integer,           intent(out) :: counts(:)
        real,              intent(out) :: percentages(:)
        logical, optional, intent(in)  :: mask(:,:,:)
    end subroutine calc_filtmap_lowpass_histogram

    module real function get_nu_filtmap_finest_selected_lp( mask, min_assigned_pct )
        logical, optional, intent(in) :: mask(:,:,:)
        real,    optional, intent(in) :: min_assigned_pct
    end function get_nu_filtmap_finest_selected_lp

    module subroutine print_filtmap_lowpass_histogram( mask )
        logical, optional, intent(in) :: mask(:,:,:)
    end subroutine print_filtmap_lowpass_histogram

    module subroutine print_nu_filtmap_lowpass_stats( mask )
        logical, optional, intent(in) :: mask(:,:,:)
    end subroutine print_nu_filtmap_lowpass_stats

    module subroutine analyze_filtmap_neighbor_continuity( mask )
        logical, optional, intent(in) :: mask(:,:,:)
    end subroutine analyze_filtmap_neighbor_continuity

    ! the label field's low-pass limit per voxel (A) as a volume. Outside the sphere a tapered field reports the coarsest cutoff
    module subroutine get_nu_local_resolution_map( resmap )
        class(image), intent(inout) :: resmap
    end subroutine get_nu_local_resolution_map

    module subroutine write_nu_local_resolution_map( fname, mask )
        class(string),     intent(in) :: fname
        logical, optional, intent(in) :: mask(:,:,:)
    end subroutine write_nu_local_resolution_map

end interface

interface
    ! white-box tests (submodule simple_nu_filter_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_nu_filter_tests()
    end subroutine run_all_nu_filter_tests
    module subroutine run_all_nu_filter_lib_tests()
    end subroutine run_all_nu_filter_lib_tests
end interface

end module simple_nu_filter
