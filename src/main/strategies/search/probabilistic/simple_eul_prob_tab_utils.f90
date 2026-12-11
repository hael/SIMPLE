!@descr: shared utility routines for probabilistic alignment tables
module simple_eul_prob_tab_utils
use, intrinsic :: iso_fortran_env, only: int64
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use simple_defs,                   only: TINY, dp, DPI, PI, logfhandle, EXP_NEG_XCUT
use simple_defs_pftc,              only: PFTC_DIST_VALID_BELOW
use simple_linalg,                 only: rad2deg
use simple_error,                  only: simple_exception
use simple_math,                   only: hpsort, exp_neg_array, sum_compensated, cumsum_compensated
use simple_oris,                   only: oris
use simple_sym,                    only: sym
use simple_ori_utils,              only: euler2m
use simple_rnd,                    only: ran3, rnd_key, rnd_scope_key, rnd_draw_key, rnd_run_seed, rnd_keyed_partial_shuffle, &
    &RND_PROG_REFINE3D, RND_PROG_REFINE2D, RND_PASS_ALIGN, RND_FAM_CAND
use simple_type_defs,              only: OBJFUN_CC, OBJFUN_EUCLID, ptcl_ref
use simple_string,                 only: string
use simple_string_utils,           only: int2str, int2str_pad, fmt_dec, log_item
use simple_fileio,                 only: fopen, fclose, fileiochk, del_file, del_files, file2rarr
use simple_syslib,                 only: file_exists
use simple_math_ft,                only: get_resarr
use simple_estimate_ssnr,          only: get_resolution
use simple_refine3D_fnames,        only: refine3D_fsc_fname
implicit none

public :: angle_sampling, calc_athres, calc_num2sample
public :: cone_view_dist, cone_cell_radii, cone_reachable_cells, nearest_cone_views
public :: prob_rnd_scope, keyed_candidate_order
public :: eulprob_corr_switch, eulprob_dist_switch
public :: record_seed_shift, write_fill_profile_bench
public :: sample_bounded_dists, sample_power_dists
public :: prob_candidate, prob_candidate_buffer, prob_candidate_store, prob_fill_profile
public :: prob_dense_entry, prob_refined_entry
public :: prob_posterior_stat, posterior_temperature, posterior_row_stats, draw_posterior_row, top_posterior_extras
public :: prob_row_record, prob_row_marginal, prob_row_file, PROB_ROW_FILE_VERSION
public :: temperature_or_argmin, prob_beta_at, shift_prior_sigma2, SHIFT_PRIOR_SIGMA_MIN, SHIFT_PRIOR_LP_FRAC
public :: cart_shift_prior_sigma2
public :: prob_neff_readout, PROB_NEFF_ROWS, PROB_NEFF_NMIN, PROB_NEFF_MIN_ROWS, prob_state_readout
public :: prob_readout, prob_readout_fname, write_prob_readout, read_prob_readout, add_prob_readout, report_prob_readout
public :: merge_prob_readouts
public :: PROB_READOUT_3D_DENSE, PROB_READOUT_3D_NEIGH, PROB_READOUT_2D_DENSE, PROB_READOUT_2D_SPARSE
public :: prob_insert_pose, prob_insert_table, prob_insert_poses, prob_insert_cone
public :: prob_insert_inpl, inpl_quadrature
public :: inpl_view_weights, marginal_dist
public :: candidate_pool_size, JOINT_INPL_SCREEN_QUANTILE
public :: shift_needs_disk, disk_radius_px, shift_box_radius, next_shift_width, record_shift_state, start_shift_state
public :: map_prior_weight, insert_pose_loss, update_joint_inpl_screen_best, print_disk_set, insert_cone_from_fsc
public :: merge_view_basins, draw_view_basins
private
#include "simple_local_flags.inc"

!> The floor of the shift prior's width: one pixel, or SHIFT_PRIOR_LP_FRAC of the matching wavelength when that
!! is wider, both in the pixels the shifts are measured in: the original sampling (smpd), whatever the crop, as
!! the polar searches and the stored shifts and increments are. Below a pixel the increments are the
!! refinement's sub-pixel moves, which a prior that tight would only fight; and increments measured under the
!! prior can never exceed it, so without a band-aware floor a coarse band's prior could pin the width wherever it
!! started
real, parameter :: SHIFT_PRIOR_SIGMA_MIN = 1.0
real, parameter :: SHIFT_PRIOR_LP_FRAC   = 0.25

!> the candidate pool (shift_sigma > 0): the quantile of a particle's origin posterior the coarse-mapped references hold
real, parameter :: JOINT_INPL_SCREEN_QUANTILE = 0.99

type :: prob_candidate
    integer :: iref   = 0
    integer :: inpl   = 0
    real    :: dist   = huge(1.0)
    real    :: x      = 0.
    real    :: y      = 0.
    logical :: has_sh = .false.
    real    :: sdev   = -1. !< the shift's posterior width from the coarse map (px; below zero: none)
end type prob_candidate

!> The n_eff readout of the tables' posterior draws: the mean effective number of candidates exp(entropy) over a
!! subsample of rows, at the draw's tempering factor (logged on the assignment line) and at beta 1 (the physical
!! posterior, kept in the readout record). The rows are chosen from the global sample by rank, the same rows whatever
!! the partitioning: the particle's rank in the sample, with the stride the global sample size over
!! PROB_NEFF_ROWS, every stride-th rank among the first PROB_NEFF_ROWS strides is wanted; a wanted row is kept when
!! it holds at least PROB_NEFF_NMIN valid distances and a positive temperature, packed as distances above the row
!! minimum with the particle's temperature (a row of two candidates lands on one of its best two at any factor and
!! would pull the level of the rows where the choice is open). A part offers its rows with their global rank (its
!! rank offset in the sample); the master merges the parts' sums in part order. A readout, not a control: a factor
!! solved to pin n_eff cancels the data's own annealing at the band entries (the schedule is prob_beta flat with
!! the tail)
integer, parameter :: PROB_NEFF_ROWS     = 1000 !< rows of the subsample
integer, parameter :: PROB_NEFF_NMIN     = 6    !< valid candidates a row needs to be kept
integer, parameter :: PROB_NEFF_MIN_ROWS = 50   !< below which nothing is reported

type :: prob_neff_readout
    private
    integer              :: stride = 1, nmax = 0, nmin = 2, nrows = 0, nvals = 0, rank0 = 0
    integer, allocatable :: offs(:)
    real,    allocatable :: dists(:), temps(:)
  contains
    procedure :: new       => neff_readout_new
    procedure :: wanted    => neff_readout_wanted
    procedure :: offer     => neff_readout_offer
    procedure :: nkept     => neff_readout_nkept
    procedure :: sum_neff  => neff_readout_sum_neff
    procedure :: clause    => neff_readout_clause
    procedure :: kill      => neff_readout_kill
end type prob_neff_readout

!> The state readout of the dense table's draw over states and directions together (more than one active state):
!! over the n_eff readout's rows, the effective number of states exp(entropy) of the row's state marginal at the
!! draw's factor and at 1, the largest state posterior at the draw's factor and, per state, the share of the
!! block's tempered mass on entries the fill did not refine; over every row, the draws in the row mode's state.
!! Sums and counts, so the parts' records add in part order
type :: prob_state_readout
    integer               :: nstates = 0          !< the requested states (indexed as the particles' labels); 0: no readout
    integer               :: nrows   = 0          !< rows of the n_eff subsample offered
    integer               :: grid_checked  = 0, grid_flips = 0 !< bank vs continuously refined best state
    integer               :: ndraws        = 0    !< draws counted
    integer               :: nmode         = 0    !< draws in the state of the row mode
    real(dp)              :: sum_neff_draw = 0.d0 !< sum over the rows of the state n_eff at the draw's factor
    real(dp)              :: sum_neff_phys = 0.d0 !< the same at factor 1
    real(dp)              :: sum_maxp      = 0.d0 !< sum over the rows of the largest state posterior at the draw's factor
    real(dp), allocatable :: unref_sum(:)         !< (nstates) the blocks' unrefined-mass shares summed over the rows
    integer,  allocatable :: unref_n(:)           !< (nstates) the rows each sum holds
  contains
    procedure :: new         => state_readout_new
    procedure :: offer       => state_readout_offer
    procedure :: count_draw  => state_readout_count_draw
    procedure :: add         => state_readout_add
    procedure :: neff_draw   => state_readout_neff_draw
    procedure :: neff_phys   => state_readout_neff_phys
    procedure :: mode_frac   => state_readout_mode_frac
    procedure :: unref_share => state_readout_unref_share
    procedure :: report      => state_readout_report
    procedure :: kill        => state_readout_kill
end type prob_state_readout

!> the per-part publication of the readouts an assignment prints: the counts, the insert report's
!! sums, the n_eff readout's kept rows and sums and the state readout, written by a distributed part as
!! prob_readout_part<NN>.txt, read and summed by the master in part order, then reported as the owner reports its own
integer, parameter :: PROB_READOUT_3D_DENSE = 1, PROB_READOUT_3D_NEIGH = 2, PROB_READOUT_2D_DENSE = 3, PROB_READOUT_2D_SPARSE = 4
type :: prob_readout
    integer                  :: route         = 0       !< PROB_READOUT_*
    integer                  :: nptcls        = 0       !< particles assigned (3D: the part's sampled particles; 2D: assigned)
    integer                  :: nrefs         = 0       !< references or classes (the same on every part)
    integer                  :: nmode         = 0       !< draws that landed on the row mode
    integer                  :: ntemp_missing = 0       !< particles without a temperature
    integer                  :: nbad          = 0       !< rows without a valid distance (3D dense)
    integer                  :: nflat         = 0       !< rows with a flat distance (3D dense)
    integer                  :: nkept         = 0       !< particles with nothing committed (no valid candidate or distance), orientation or class kept
    integer                  :: kmax          = 1       !< topk
    logical                  :: l_extras      = .false. !< the insertion table was filled (a cone was open)
    integer                  :: ins_nptcls    = 0, ins_npose = 0, ins_ncapped = 0
    integer(int64)           :: ins_nelig  = 0_int64
    real(dp)                 :: ins_wc_sum = 0.d0       !< the committed weights' sum
    integer                  :: view_nptcls   = 0, view_npose = 0, view_nmerged = 0 !< cont_view's extras: particles, basins inserted, extras merged
    real(dp)                 :: view_wc_sum   = 0.d0    !< the committed basins' weights' sum
    integer                  :: neff_nrows    = 0
    real(dp)                 :: neff_sum_draw = 0.d0    !< sum over the kept rows of exp(entropy) at the draw's factor
    real(dp)                 :: neff_sum_phys = 0.d0    !< the same at factor 1
    type(prob_state_readout) :: states                  !< the dense 3D table's state readout (nstates 0: none)
    integer                  :: inpl_kmax     = 1       !< in-plane posterior quadrature budget (2D)
    integer                  :: inpl_mmax     = 0       !< the band's highest angular harmonic at the rim, pi mskdiam / lp
    integer(int64)           :: inpl_nptcls   = 0_int64 !< particles whose row was evaluated
    integer(int64)           :: inpl_npose    = 0_int64 !< entries inserted (a collapsed particle counts one)
    integer(int64)           :: inpl_nsingle  = 0_int64 !< particles whose quadrature collapsed to one angle
    real(dp)                 :: inpl_neff_sum = 0.d0    !< sum over those particles of exp(entropy) of the row
    logical                  :: l_disk        = .false. !< the dynamic centring's disk was in force (3D)
    integer(int64)           :: disk_ntable   = 0_int64 !< table cell refinements the disk rejected
    integer(int64)           :: disk_njoint   = 0_int64 !< continuous solves the disk demoted to their seed
end type prob_readout

!> One extra pose of a particle for the weighted insertion (topk > 1): the reference (the full index over the states), its in-plane index, its
!! refined shift in the stored frame and its weight. The committed pose is the project's, with the weight the
!! table keeps per particle
type :: prob_insert_pose
    integer :: iref = 0, inpl = 0
    real    :: x    = 0., y = 0., w = 0.
    real    :: sdev = -1. !< the shift's posterior width at the entry (px; below zero: none), for the dynamic centring
end type prob_insert_pose

!> The weighted insertion's table of one iteration: per particle (the table's order) the committed pose's weight
!! and its extra poses, selected by the assignment (top_posterior_extras); the search inserts each particle at its
!! committed pose with its weight and at its extras with theirs, every particle's weights summing to 1. The table
!! also counts the cone's occupancy (the eligible entries per particle and the particles with more of them than
!! the cap kmax - 1 admits) for the POSES INSERTED line, published by a distributed part through its counts
type :: prob_insert_table
    private
    integer                             :: nptcls    = 0, kmax = 1, npose = 0, ncapped = 0
    integer(int64)                      :: nelig_sum = 0_int64
    integer,                allocatable :: pinds(:), nextra(:), first(:)
    real,                   allocatable :: wc(:)
    type(prob_insert_pose), allocatable :: poses(:)
  contains
    procedure :: new          => insert_table_new
    procedure :: add          => insert_table_add
    procedure :: report       => insert_table_report
    procedure :: counts       => insert_table_counts
    procedure :: get_nptcls   => insert_table_get_nptcls
    procedure :: get_pind     => insert_table_get_pind
    procedure :: get_extra    => insert_table_get_extra
    procedure :: kill         => insert_table_kill
end type prob_insert_table

!> The weighted insertion's poses of one part's particles, resolved: per particle (by global index through loc)
!! the committed pose's weight and its extra poses as Euler triplets, absolute stored shifts and weights. setup
!! lays the structure out from the part's table (counts, weights, slots); the search fills a particle's slots
!! when it commits the particle's pose (strategy3D_prob, through candidate_pose, the rule the committed pose is
!! converted by); the reconstruction worker inserts. The weights of a particle sum to 1, so the reconstruction's mass is the
!! particle count as without the extras
type :: prob_insert_poses
    integer              :: nptcls = 0, npose = 0
    integer, allocatable :: loc(:)     !< global particle index -> local index (0: no entry)
    real,    allocatable :: wc(:)      !< (nptcls) the committed pose's weight
    integer, allocatable :: nextra(:)  !< (nptcls)
    integer, allocatable :: first(:)   !< (nptcls) first extra in euler/shift/w
    real,    allocatable :: euler(:,:) !< (3,npose)
    real,    allocatable :: shift(:,:) !< (2,npose) absolute stored shifts
    real,    allocatable :: w(:)       !< (npose), 0 until the search fills the slot
  contains
    procedure :: setup_range => insert_poses_setup_range
    procedure :: has         => insert_poses_has
    procedure :: kill        => insert_poses_kill
end type prob_insert_poses

!> The posterior-weighted in-plane insertion of one 2D batch: per particle the angles its class sums take it at
!! and their weights, filled by the particle's search (distinct slots, so concurrently) and read by the class sums
!! after the batch. A slot without entries (nent 0) enters the sums at the committed pose at weight 1: a
!! particle whose quadrature collapsed onto the committed rotation, or without a valid row. A quadrature collapsed
!! onto another rotation keeps that rotation as its one entry. The counters accumulate over the
!! batches of a pass for the readout
type :: prob_insert_inpl
    private
    integer              :: kmax     = 1, nslots = 0
    integer(int64)       :: n_rows   = 0_int64, n_pose = 0_int64, n_single = 0_int64
    real(dp)             :: neff_sum = 0.d0
    integer, allocatable :: nent(:)   !< (nslots) entries of the slot's particle, 0: the committed pose alone
    integer, allocatable :: status(:) !< (nslots) 0 no row, 1 spread over entries, 2 collapsed to one angle
    real,    allocatable :: e3(:,:)   !< (kmax,nslots) the entries' in-plane angles, degrees
    real,    allocatable :: w(:,:)    !< (kmax,nslots) their weights, summing to 1 per particle
    real,    allocatable :: neff(:)   !< (nslots) exp(entropy) of the particle's row
  contains
    procedure :: new          => inpl_insert_new
    procedure :: begin_batch  => inpl_insert_begin_batch
    procedure :: set_spread   => inpl_insert_set_spread
    procedure :: set_single   => inpl_insert_set_single
    procedure :: end_batch    => inpl_insert_end_batch
    procedure :: get_view     => inpl_insert_get_view
    procedure :: get_counts   => inpl_insert_get_counts
    procedure :: kill         => inpl_insert_kill
end type prob_insert_inpl

!> The weighted insertion's cone: per state the resolution (the state map's FSC=0.5, Angstrom) that bounds how far
!! a pose may move the particle's rim from the committed pose, with the geometry the test needs (set_space, once
!! per assignment: the rotation matrices of the directions, of the rotation grid and of the point group). A pose is
!! within the cone of the committed one when the rotation between the two, the smallest over the point group's
!! equivalents of the candidate, taken as a displacement over the mask's radius, plus the distance between the two
!! stored shifts, is at most the resolution: a particle averaged over such poses is moved by no more than the map
!! resolves at its rim (a heuristic scale: at the cone's edge the displacement is one period of the resolution's
!! frequency; within it the weights at the particle's own temperature decide). Beyond the cone a pose is another
!! hypothesis, which the search's draw decides. A state without a resolution has no cone and its particles enter
!! at the committed pose alone
type :: prob_insert_cone
    private
    real, allocatable :: res(:)      !< (nstates) the resolution, Angstrom; not positive: no cone
    real, allocatable :: dmat(:,:,:) !< (3,3,nspace) the directions' rotation matrices, in-plane angle zero
    real, allocatable :: rz(:,:,:)   !< (3,3,nrots) the rotation grid's in-plane matrices
    real, allocatable :: rsym(:,:,:) !< (3,3,nsym) the point group's matrices
    real              :: diam = 0.   !< the mask diameter, Angstrom
    real              :: smpd = 0.   !< the sampling distance the stored shifts are measured in, Angstrom per pixel
    integer           :: nspace = 0, nrots = 0, nsym = 0
  contains
    procedure :: new          => insert_cone_new
    procedure :: set_space    => insert_cone_set_space
    procedure :: is_open      => insert_cone_is_open
    procedure :: has_space    => insert_cone_has_space
    procedure :: get_angle    => insert_cone_get_angle
    procedure :: within       => insert_cone_within
    procedure :: within_poses => insert_cone_within_poses
    procedure :: kill         => insert_cone_kill
end type prob_insert_cone

! One entry of the dense table, a particle and a reference: the distance and the in-plane index. No default values:
! the fill and the read write every entry.
type :: prob_dense_entry
    real    :: dist
    integer :: inpl
end type prob_dense_entry

!> A particle's posterior row as the pose student's teacher reads it (eul_prob_tab%get_posterior_row): the nkept
!! entries of largest mass in descending order with their compact references inds and masses w, the tail's mass
!! wtail (what the kept entries leave of the row), the row's statistics over every valid entry, the temperature the
!! masses are taken at, and the mode's drawn in-plane rotation with the shift the fill refined it at when it did
type :: prob_row_record
    integer              :: iptcl     = 0
    integer              :: nvalid    = 0
    integer              :: imin      = 0  !< the mode's compact reference
    integer              :: k99       = 0  !< the references holding 99% of the mass
    integer              :: nkept     = 0
    integer              :: inpl_mode = 0
    real                 :: temp      = 0. !< the posterior's temperature (the tempering factor times the particle's own)
    real                 :: pmax      = 0.
    real                 :: neff      = 0.
    real                 :: wtail     = 0.
    real                 :: lmin      = 0. !< the mode's loss
    real                 :: x_mode    = 0., y_mode = 0.
    logical              :: has_sh = .false.
    integer, allocatable :: inds(:)
    real,    allocatable :: w(:)
  contains
    procedure :: kill => row_record_kill
end type prob_row_record

!> A row's in-plane marginals (the students' teacher, the tables' get_row_marginal), the in-plane posterior insertion's
!! own (inpl_quadrature at the physical temperature temp, at the shift the insertion would take the entry at): per
!! reference ln of the sum of exp(-temp (d_r - dmin)) over the rotations, that row's minimum and the caller's
!! shift-prior term pen (0 in 2D, whose insertion has no view weights), so that the view weight is
!! exp(lnz - temp dmin - pen) (inpl_view_weights; the marginal's loss is marginal_dist(lnz - pen, dmin, temp)), and the
!! in-plane posteriors over the table's rotation grid of the nin references of largest marginal mass, in descending mass
type :: prob_row_marginal
    integer               :: nrefs = 0, nrots = 0, nin = 0
    real                  :: temp = 0. !< the physical temperature (posterior_temperature; 0 for the argmin)
    real(dp), allocatable :: lnz(:)
    real(dp), allocatable :: pen(:)
    real,     allocatable :: dmin(:)
    integer,  allocatable :: refs(:)   !< (nin) compact references
    real,     allocatable :: rows(:,:) !< (nrots, nin)
  contains
    procedure :: kill => row_marginal_kill
end type prob_row_marginal

!> The teacher's rows file: a stream of row records, each followed by the whole row's losses (nrefs reals) and a flag
!! whether its in-plane marginals follow (prob_row_marginal: lnz, dmin, the in-plane rows), after a header of the magic,
!! the version, the record count and nrefs; written record by record as the fill produces them, read back in order
integer(int64), parameter :: PROB_ROW_FILE_MAGIC   = 7245692431_int64
integer(int64), parameter :: PROB_ROW_FILE_VERSION = 2_int64
type :: prob_row_file
    private
    integer :: funit   = -1
    integer :: nrecs   = 0
    integer :: nrefs   = 0
    integer :: ndone   = 0
    logical :: l_open  = .false.
    logical :: l_write = .false.
  contains
    procedure :: open_write => row_file_open_write
    procedure :: open_read  => row_file_open_read
    procedure :: put        => row_file_put
    procedure :: get        => row_file_get
    procedure :: get_nrecs  => row_file_get_nrecs
    procedure :: get_nrefs  => row_file_get_nrefs
    procedure :: close      => row_file_close
end type prob_row_file

! A refined entry of the dense table: the particle (the table's local index),
! the compact reference, the shift of its search and the loss at that pose (the row's distance under the window
! search; under the polar shift map the drawn cell's posterior loss, its data term with the map's prior on the increment at the
! physical temperature, where the row holds the reference's evidence)
type :: prob_refined_entry
    integer :: i
    integer :: ri
    real    :: x
    real    :: y
    real    :: loss
    real    :: sdev !< the shift's posterior width from the coarse map (px; below zero: none)
end type prob_refined_entry

!> Per-particle statistics of the pose posterior over a dense table row (prob_post_diag=yes): the mode
!! (state, direction, loss), the temperature, the mode's posterior mass, the effective number of
!! references exp(entropy), the number holding 99% of the mass and their posterior-weighted mean angular
!! distance from the mode in degrees (the mode's state only, symmetry-aware)
type :: prob_posterior_stat
    ! the production row (posterior-drawn in-plane, the best projs_ns shift-refined): mode, loss,
    ! temperature, mass, breadth and spread
    integer :: iptcl = 0, istate = 0, iproj = 0, k99 = 0, nvalid = 0
    real    :: lmin  = 0., temp = 0., pmax = 0., neff = 0., spread = 0.
    ! the identical-pose null test, in nats: the kernel re-scored at the production mode's exact (reference,
    ! shift, grid rotation) minus the stored loss. mode_src says where the stored value came from and what the
    ! two columns are: 1 the shift search (refined): null_a the shifted-reference kernel at the stored
    ! particle-frame shift converted to the kernel's frame (shift_ptcl2ref; expected zero), null_b the stored
    ! shift taken as it is (the wrong frame, for contrast); 2 the seed bank (unrefined, seeded): null_a the bank
    ! kernel at the stored rotation (expected zero), null_b the shifted-reference kernel at the frame-converted
    ! seed (the two kernels differ by the angular Nyquist bin); 3 unshifted: both the kernel at zero shift
    integer :: mode_src = 0
    real    :: null_a   = 0., null_b = 0.
    ! the deterministic row on the matcher's references (best grid rotation at the particle-frame seed the
    ! production search scored at, through the seed bank when there is one, no sampling, no refinement): the
    ! search test against the production row; rank_d the production mode's rank in it, dist_d the angle
    ! between the two modes
    integer :: iproj_d = 0, k99_d = 0, rank_d = 0
    real    :: lmin_d  = 0., pmax_d = 0., neff_d = 0., spread_d = 0., dist_d = 0.
    ! the deterministic row on the particle's own real half (the diagnostic model of the independent
    ! even/odd maps, loaded beside the matcher's references): rank_h the matcher deterministic mode's rank
    ! in it, dist_h the angle between the two modes
    integer :: iproj_h = 0, k99_h = 0, rank_h = 0
    real    :: lmin_h  = 0., pmax_h = 0., neff_h = 0., spread_h = 0., dist_h = 0.
    ! the same deterministic row on the other real half: the reference test against the own-half row;
    ! rank_x the own-half mode's rank in it, dist_x the angle between the two modes
    integer :: iproj_x = 0, k99_x = 0, rank_x = 0
    real    :: lmin_x  = 0., pmax_x = 0., neff_x = 0., spread_x = 0., dist_x = 0.
    ! the self-reinforcement test, in nats, at the pose the particle went into its half with (its previous
    ! direction on the current grid, iproj_p, its previous in-plane rotation, zero residual shift): the
    ! other half's loss minus the own half's, T (L_other - L_own); positive when the own half, which holds
    ! the particle, favours that pose. ctrl_nats the same difference a half turn away in-plane, where the
    ! particle's own contribution does not correlate with it: the noise scale of self_nats. iproj_p 0: no
    ! previous pose (a virgin field, an invalid state)
    integer :: iproj_p = 0
    real    :: self_nats = 0., ctrl_nats = 0.
end type prob_posterior_stat

! Cost record of a partition's table fill for the bench file: wall time outside the parallel region,
! thread-seconds summed over threads.
type :: prob_fill_profile
    integer(int64) :: view_improved       = 0_int64 !< view candidates whose solver improved the initial pose
    real(dp)       :: view_wall           = 0.d0    !< elapsed seconds of continuous candidate refinement
    real(dp)       :: view_thread_seconds = 0.d0    !< elapsed work summed over particles in the view pass
    real(dp)       :: wall_region         = 0.d0    !< wall time of the parallel region, summed over batches
    real(dp)       :: ts_seed             = 0.d0    !< thread-seconds in the shift-seed estimation
    real(dp)       :: ts_score            = 0.d0    !< thread-seconds in the all-reference score loop
    real(dp)       :: ts_refine           = 0.d0    !< thread-seconds in the refinement of the best references
    integer        :: nthr                = 1       !< threads of the parallel region
    integer        :: nrefs               = 0       !< references scored per particle
    integer        :: projs_ns            = 0       !< references refined per particle (largest over batches)
    integer(int64) :: nptcls              = 0_int64 !< particles filled
    integer(int64) :: nrefined            = 0_int64 !< references handed to the shift search
    integer(int64) :: objective_evals     = 0_int64 !< objective evaluations of the search objects (rotations count nrots)
    integer(int64) :: gradient_evals      = 0_int64 !< L-BFGS-B gradient evaluations, E
    integer(int64) :: alternations        = 0_int64 !< L-BFGS-B / in-plane alternations
    integer(int64) :: grid_points         = 0_int64 !< coarse-grid points scored
    integer(int64) :: minimize_calls      = 0_int64 !< shift searches started
    integer        :: nrots               = 0       !< in-plane rotations of one scan
    integer(int64) :: scans(2)            = 0_int64 !< all-rotation scans of the searches: all, those the optimiser's callback asked for
    real(dp)       :: scan_times(3)       = 0.d0    !< thread-seconds: the scans, the callback's of them, the optimiser with its callback
    integer(int64) :: bank_builds         = 0_int64 !< shifted particle memos built
    integer(int64) :: nscored             = 0_int64 !< references scored, summed over particles (neighbourhood tables; 0 in the full table, which scores nrefs per particle)
    integer(int64) :: joint_inpl_screens  = 0_int64 !< coarse maps over either search domain
    integer(int64) :: disk_ptcls          = 0_int64 !< particles that searched the disk (shift_sigma > 0, the centring stage)
    real(dp)       :: map_times(6)        = 0.d0    !< construction, two reserved slots, selection, posterior reduction, setup wall time
    integer(int64) :: map_counts(8)       = 0_int64
    integer        :: map_geometry(3,3)   = 0       !< radius/direction/order counts of full/disk/window maps
    real(dp)       :: rows_times(4)       = 0.d0    !< the joint in-plane screen by rows: copies, products, transforms, reductions (thread-seconds)
    integer(int64) :: rows_counts(3)      = 0_int64 !< and its copies made, rows reduced, pairs screened
    integer(int64) :: rows_map_pairs(3)   = 0_int64 !< the pairs screened on the full/disk/window map's lattice
    integer(int64) :: fit_counts(0:5)     = 0_int64 !< quadratic grid step: (0) fits kept, (1:5) fallbacks per reason; all zero in a single-state table
    integer(int64) :: tiles               = 0_int64 !< tiles scored on the calculator's device (the tile fill; 0: the block fill)
    real(dp)       :: lane_beside         = 0.d0    !< the seconds of the tiles' device lanes that ran beside the team's searches
    real(dp)       :: tile_times(4)       = 0.d0    !< the submitting thread's seconds: the tiles' rows submits and collects, their joint in-plane screens' submits and collects
    !> Is the refinement budget binding? Per particle of the dense fill, the rank in the unrefined row of the entry
    !! that is lowest after the shift refinement: (0) rank 1, the unrefined argmin kept; (1:10) the rank by decile
    !! of the refined count projs_ns (rank 1 is in decile 1); (11) an unrefined entry below every refined one. Mass
    !! in the top deciles says the truth lands near the cap and more refinements would help; mass at rank 1 says
    !! the cap is slack
    integer(int64) :: rank_counts(0:11)   = 0_int64
end type prob_fill_profile

! Thread-owned append buffer used while candidate counts are not known in advance.
! Keeping this common and mode-independent avoids per-search table variants.
type :: prob_candidate_buffer
    integer,              allocatable :: particle_indices(:)
    type(prob_candidate), allocatable :: candidates(:)
    integer                           :: nused = 0
  contains
    procedure :: append            => append_candidate
    procedure :: append_or_replace => append_or_replace_candidate
    procedure :: get_inpl          => get_buffer_candidate_inpl
    procedure :: kill              => kill_candidate_buffer
end type prob_candidate_buffer

type :: prob_candidate_store
    integer,              allocatable :: pinds(:)
    integer(int64),       allocatable :: offsets(:)
    type(prob_candidate), allocatable :: candidates(:)
    real,                 allocatable :: seed_shifts(:,:)
    logical,              allocatable :: seed_has_sh(:)
  contains
    procedure :: new_fixed  => new_fixed_candidate_store
    procedure :: new_ragged => new_ragged_candidate_store
    procedure :: kill       => kill_candidate_store
end type prob_candidate_store

interface angle_sampling
    module procedure angle_sampling_1
    module procedure angle_sampling_2
end interface

contains

    !> The best losses bound width readout only; final candidate ordering is unchanged.
    pure subroutine update_joint_inpl_screen_best( loss, best_losses )
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real, intent(in)    :: loss
        real, intent(inout) :: best_losses(:)
        integer :: worst
        if( size(best_losses) < 1 ) return
        if( .not. ieee_is_finite(loss) ) return
        worst = maxloc(best_losses,dim=1)
        if( loss < best_losses(worst) ) best_losses(worst) = loss
    end subroutine update_joint_inpl_screen_best

    subroutine append_candidate( self, particle_index, candidate )
        class(prob_candidate_buffer), intent(inout) :: self
        integer,                      intent(in)    :: particle_index
        type(prob_candidate),         intent(in)    :: candidate
        integer,              allocatable :: particle_indices_tmp(:)
        type(prob_candidate), allocatable :: candidates_tmp(:)
        integer :: old_capacity, new_capacity
        if( .not. allocated(self%candidates) )then
            allocate(self%particle_indices(256), self%candidates(256))
        else if( self%nused == size(self%candidates) )then
            old_capacity = size(self%candidates)
            new_capacity = max(old_capacity + 1, 2 * old_capacity)
            allocate(particle_indices_tmp(new_capacity), candidates_tmp(new_capacity))
            particle_indices_tmp(1:old_capacity) = self%particle_indices
            candidates_tmp(1:old_capacity)       = self%candidates
            call move_alloc(particle_indices_tmp, self%particle_indices)
            call move_alloc(candidates_tmp,       self%candidates)
        endif
        self%nused = self%nused + 1
        self%particle_indices(self%nused) = particle_index
        self%candidates(self%nused)       = candidate
    end subroutine append_candidate

    subroutine append_or_replace_candidate( self, particle_index, candidate )
        class(prob_candidate_buffer), intent(inout) :: self
        integer,                      intent(in)    :: particle_index
        type(prob_candidate),         intent(in)    :: candidate
        integer :: i
        do i = self%nused, 1, -1
            if( self%particle_indices(i) /= particle_index ) exit
            if( self%candidates(i)%iref == candidate%iref )then
                self%candidates(i) = candidate
                return
            endif
        enddo
        call self%append(particle_index,candidate)
    end subroutine append_or_replace_candidate

    integer function get_buffer_candidate_inpl( self, particle_index, full_ref ) result(inpl)
        class(prob_candidate_buffer), intent(in) :: self
        integer,                      intent(in) :: particle_index, full_ref
        integer :: i
        inpl = 0
        do i = self%nused, 1, -1
            if( self%particle_indices(i) /= particle_index ) exit
            if( self%candidates(i)%iref == full_ref )then
                inpl = self%candidates(i)%inpl
                return
            endif
        enddo
    end function get_buffer_candidate_inpl

    subroutine kill_candidate_buffer( self )
        class(prob_candidate_buffer), intent(inout) :: self
        if( allocated(self%particle_indices) ) deallocate(self%particle_indices)
        if( allocated(self%candidates)        ) deallocate(self%candidates)
        self%nused = 0
    end subroutine kill_candidate_buffer

    subroutine new_fixed_candidate_store( self, pinds, ncandidates_per_particle )
        class(prob_candidate_store), intent(inout) :: self
        integer,                     intent(in)    :: pinds(:)
        integer,                     intent(in)    :: ncandidates_per_particle
        integer        :: i, nptcls
        integer(int64) :: ntot
        call self%kill
        if( ncandidates_per_particle < 0 ) THROW_HARD('negative candidate count in new_fixed_candidate_store')
        nptcls = size(pinds)
        ntot   = int(nptcls,int64) * int(ncandidates_per_particle,int64)
        if( ntot > int(huge(1),int64) ) THROW_HARD('candidate store exceeds default-integer array bounds')
        allocate(self%pinds(nptcls), source=pinds)
        allocate(self%offsets(nptcls+1))
        allocate(self%candidates(int(ntot)))
        allocate(self%seed_shifts(2,nptcls), source=0.)
        allocate(self%seed_has_sh(nptcls), source=.false.)
        do i = 1,nptcls+1
            self%offsets(i) = 1_int64 + int(i-1,int64) * int(ncandidates_per_particle,int64)
        enddo
    end subroutine new_fixed_candidate_store

    subroutine new_ragged_candidate_store( self, pinds, candidate_counts )
        class(prob_candidate_store), intent(inout) :: self
        integer,                     intent(in)    :: pinds(:), candidate_counts(:)
        integer        :: i, nptcls
        integer(int64) :: ntot
        call self%kill
        nptcls = size(pinds)
        if( size(candidate_counts) /= nptcls ) THROW_HARD('candidate-count size mismatch in new_ragged_candidate_store')
        if( any(candidate_counts < 0) ) THROW_HARD('negative candidate count in new_ragged_candidate_store')
        allocate(self%pinds(nptcls), source=pinds)
        allocate(self%offsets(nptcls+1))
        self%offsets(1) = 1_int64
        do i = 1,nptcls
            self%offsets(i+1) = self%offsets(i) + int(candidate_counts(i),int64)
        enddo
        ntot = self%offsets(nptcls+1) - 1_int64
        if( ntot > int(huge(1),int64) ) THROW_HARD('candidate store exceeds default-integer array bounds')
        allocate(self%candidates(int(ntot)))
        allocate(self%seed_shifts(2,nptcls), source=0.)
        allocate(self%seed_has_sh(nptcls), source=.false.)
    end subroutine new_ragged_candidate_store

    subroutine kill_candidate_store( self )
        class(prob_candidate_store), intent(inout) :: self
        if( allocated(self%pinds)        ) deallocate(self%pinds)
        if( allocated(self%offsets)      ) deallocate(self%offsets)
        if( allocated(self%candidates)   ) deallocate(self%candidates)
        if( allocated(self%seed_shifts)  ) deallocate(self%seed_shifts)
        if( allocated(self%seed_has_sh)  ) deallocate(self%seed_has_sh)
    end subroutine kill_candidate_store

    !> The shift recorded for an assigned candidate that was not refined: the particle-frame seed every candidate of
    !! the particle was scored with, as it is (every probability table seeds in the particle frame).
    subroutine record_seed_shift( assgn, seed_shift, seed_has_sh, l_doshift )
        type(ptcl_ref), intent(inout) :: assgn
        real,           intent(in)    :: seed_shift(2)
        logical,        intent(in)    :: seed_has_sh, l_doshift
        if( .not. l_doshift .or. assgn%has_sh .or. .not. seed_has_sh ) return
        assgn%x      = seed_shift(1)
        assgn%y      = seed_shift(2)
        assgn%has_sh = .true.
    end subroutine record_seed_shift

    subroutine calc_num2sample( os, num_all, field_str, num_smpl, prob_athres, state)
        class(oris),       intent(in)  :: os
        integer,           intent(in)  :: num_all
        character(len=*),  intent(in)  :: field_str
        integer,           intent(out) :: num_smpl
        real,              intent(in)  :: prob_athres
        integer, optional, intent(in)  :: state
        real :: athres
        athres   = calc_athres(os, field_str, prob_athres, state=state)
        num_smpl = min(num_all,max(1,int(athres * real(num_all) / 180.)))
    end subroutine calc_num2sample

    !> Shared per-axis mean square of 2D shift magnitudes, accumulated in double precision.
    pure real(dp) function shift_increment_variance( vals ) result( variance )
        real, intent(in) :: vals(:)
        variance = 0._dp
        !                                       sum(increment²)       / (2N)
        if( size(vals) > 0 ) variance = 0.5d0 * sum(real(vals,dp)**2) / real(size(vals),dp)
    end function shift_increment_variance

    !> Cartesian width from all active stored increments in native pixels.
    real(dp) function cart_shift_prior_sigma2( os, lp_pix ) result( sigma2 )
        class(oris), intent(in) :: os
        real(dp),    intent(in) :: lp_pix
        real, allocatable :: vals(:)
        real    :: increment
        integer :: i, n
        if( .not. ieee_is_finite(lp_pix) .or. lp_pix <= 0._dp ) &
            &THROW_HARD('Cartesian shift prior requires a positive finite low-pass in pixels')
        allocate(vals(os%get_noris()))
        n = 0
        do i = 1, os%get_noris()
            if( os%get_state(i) <= 0 ) cycle
            increment = os%get(i, 'shincarg')
            if( .not. ieee_is_finite(increment) .or. increment < 0. )then
                write(logfhandle,'(a,i0)') 'Invalid Cartesian shift increment for particle: ', i
                THROW_HARD('active Cartesian shift increment must be finite and nonnegative')
            endif
            n = n + 1
            vals(n) = increment
        end do
        !         max(1 pixel, low-pass/4)
        sigma2 = max(1._dp, lp_pix/4._dp)**2
        if( n > 0 ) sigma2 = max(sigma2, shift_increment_variance(vals(:n)))
        if( .not. ieee_is_finite(sigma2) ) THROW_HARD('Cartesian shift prior variance must be finite')
        write(logfhandle,'(A)') log_item('CARTESIAN SHIFT PRIOR', int2str(n)//' active particles')
    end function cart_shift_prior_sigma2

    !> The width of the shift prior (shift_prior=yes): the variance per axis of the shift increments the sampled
    !! particles made in their last search (shincarg, the increment's length, zero when the search kept the shift
    !! and zero for a particle never searched, which a particle record cannot tell apart: for a 2D Gaussian the
    !! mean square length is twice the variance per axis), floored at the square of max(SHIFT_PRIOR_SIGMA_MIN,
    !! SHIFT_PRIOR_LP_FRAC x lp_pix), lp_pix the matching wavelength in the shifts' pixels: lp / smpd, the
    !! original sampling, not lp / smpd_crop (the crop is tied to lp, so in its pixels the band term is a fixed
    !! fraction of a pixel and the floor collapses to the one-pixel guard). A fresh field (no increments yet, or
    !! only the zero increments of iterations that searched no shifts) sits at the floor, so the prior holds a
    !! search within a quarter wavelength or a pixel of its seed
    real function shift_prior_sigma2( os, lp_pix ) result( sigma2 )
        class(oris), intent(in) :: os
        real,        intent(in) :: lp_pix
        real, allocatable :: vals(:)
        real :: sigma_min
        sigma_min = max(SHIFT_PRIOR_SIGMA_MIN, SHIFT_PRIOR_LP_FRAC * lp_pix)
        sigma2    = sigma_min**2
        vals      = os%get_all_sampled('shincarg')
        if( size(vals) > 0 ) sigma2 = max(sigma2, real(shift_increment_variance(vals)))
    end function shift_prior_sigma2

    function calc_athres( os, field_str, prob_athres, state ) result( athres )
        class(oris),       intent(in) :: os
        character(len=*),  intent(in) :: field_str
        real,              intent(in) :: prob_athres
        integer, optional, intent(in) :: state
        real, allocatable :: vals(:)
        real :: athres, dist_thres
        vals = os%get_all_sampled(trim(field_str), state=state)
        dist_thres = sum(vals) / real(size(vals))
        athres     = prob_athres
        if( dist_thres > TINY ) athres = min(athres, dist_thres)
    end function calc_athres

    !> The temperature of the pose posterior over a particle's table row. The row holds the normalized
    !! Euclidean loss L_r = sum_k (k/sigma2_k) sum_p |X_kp - CTF R_kp|^2 / wsqsum(X), summed over the pftsz
    !! polar samples of each ring (gen_euclid_dists). The Gaussian negative log-likelihood runs over the
    !! Cartesian half-plane components, pi*k of them in ring k, so each polar sample stands for pi*k/pftsz
    !! of them, and sigma2 is the variance per real or imaginary part (gen_sigma_contrib):
    !!   NLL_r = sum_k (pi k/pftsz) sum_p |r_kp|^2 / (2 sigma2_k) = pi wsqsum(X) L_r / (2 pftsz).
    !! The posterior is p_r proportional to exp(-T (L_r - L_min)) with T = pi wsqsum(X) / (2 pftsz).
    !! wsqsum is the calculator's memoized weighted power of the particle (wsqsum_ptcl_now).
    pure real function posterior_temperature( wsqsum, pftsz ) result( temp )
        real(dp), intent(in) :: wsqsum
        integer,  intent(in) :: pftsz
        temp = real(DPI * wsqsum / (2.d0 * real(pftsz,dp)))
    end function posterior_temperature

    !> The tempering factor of iteration iter of a run of niters (the tables' posterior draws): a geometric ramp from
    !! beta0 at the first iteration to beta1 at the last, so every iteration cools by the same factor (0.1 to 1
    !! over 25 iterations is x1.1 per iteration). beta0 = beta1 is a flat
    !! run; a run of one iteration is at beta1, the factor the map is weighted at
    pure real function prob_beta_at( iter, niters, beta0, beta1 ) result( beta )
        integer, intent(in) :: iter, niters
        real,    intent(in) :: beta0, beta1
        real :: frac
        if( niters <= 1 )then
            beta = beta1
            return
        endif
        frac = real(max(1, min(iter, niters)) - 1) / real(niters - 1)
        beta = beta0 * (beta1 / beta0)**frac
    end function prob_beta_at

    ! ---- the teacher's row records and their file --------------------------------------------------------------

    subroutine row_record_kill( self )
        class(prob_row_record), intent(inout) :: self
        if( allocated(self%inds) ) deallocate(self%inds)
        if( allocated(self%w)    ) deallocate(self%w)
        self%iptcl     = 0
        self%nvalid    = 0
        self%imin      = 0
        self%k99       = 0
        self%nkept     = 0
        self%inpl_mode = 0
        self%temp      = 0.
        self%pmax      = 0.
        self%neff      = 0.
        self%wtail     = 0.
        self%lmin      = 0.
        self%x_mode    = 0.
        self%y_mode    = 0.
        self%has_sh    = .false.
    end subroutine row_record_kill

    subroutine row_marginal_kill( self )
        class(prob_row_marginal), intent(inout) :: self
        if( allocated(self%lnz)  ) deallocate(self%lnz)
        if( allocated(self%pen)  ) deallocate(self%pen)
        if( allocated(self%dmin) ) deallocate(self%dmin)
        if( allocated(self%refs) ) deallocate(self%refs)
        if( allocated(self%rows) ) deallocate(self%rows)
        self%nrefs = 0
        self%nrots = 0
        self%nin   = 0
        self%temp  = 0.
    end subroutine row_marginal_kill

    !> a rows file opened for writing nrecs records of nrefs references; the header first
    subroutine row_file_open_write( self, fname, nrecs, nrefs )
        class(prob_row_file), intent(inout) :: self
        class(string),        intent(in)    :: fname
        integer,              intent(in)    :: nrecs, nrefs
        integer :: io_stat
        if( self%l_open ) THROW_HARD('the rows file is open; prob_row_file%open_write')
        if( nrecs < 1 .or. nrefs < 1 ) THROW_HARD('nrecs and nrefs must be positive; prob_row_file%open_write')
        call fopen(self%funit, fname, 'replace', 'write', iostat=io_stat, access='stream', form='unformatted')
        call fileiochk('prob_row_file%open_write; open '//fname%to_char(), io_stat)
        write(self%funit) PROB_ROW_FILE_MAGIC, PROB_ROW_FILE_VERSION, int(nrecs,int64), int(nrefs,int64)
        self%nrecs   = nrecs
        self%nrefs   = nrefs
        self%ndone   = 0
        self%l_open  = .true.
        self%l_write = .true.
    end subroutine row_file_open_write

    !> a rows file opened for reading; its record count and nrefs from the header (get_nrecs, get_nrefs)
    subroutine row_file_open_read( self, fname )
        class(prob_row_file), intent(inout) :: self
        class(string),        intent(in)    :: fname
        integer(int64) :: magic, version, nrecs, nrefs
        integer        :: io_stat
        if( self%l_open ) THROW_HARD('the rows file is open; prob_row_file%open_read')
        if( .not. file_exists(fname) ) THROW_HARD('no rows file '//fname%to_char()//'; prob_row_file%open_read')
        call fopen(self%funit, fname, 'old', 'read', iostat=io_stat, access='stream', form='unformatted')
        call fileiochk('prob_row_file%open_read; open '//fname%to_char(), io_stat)
        read(self%funit) magic, version, nrecs, nrefs
        if( magic /= PROB_ROW_FILE_MAGIC )     THROW_HARD(fname%to_char()//' is no rows file; prob_row_file%open_read')
        if( version /= PROB_ROW_FILE_VERSION ) THROW_HARD(fname%to_char()//' has another version; prob_row_file%open_read')
        self%nrecs   = int(nrecs)
        self%nrefs   = int(nrefs)
        self%ndone   = 0
        self%l_open  = .true.
        self%l_write = .false.
    end subroutine row_file_open_read

    !> one record and its whole row of losses appended, with the row's in-plane marginals when given
    subroutine row_file_put( self, rec, dists, marg )
        class(prob_row_file),              intent(inout) :: self
        type(prob_row_record),             intent(in)    :: rec
        real,                              intent(in)    :: dists(:)
        type(prob_row_marginal), optional, intent(in)    :: marg
        integer :: ihas
        if( .not. (self%l_open .and. self%l_write) ) THROW_HARD('the rows file is not open for writing; prob_row_file%put')
        if( self%ndone >= self%nrecs ) THROW_HARD('more records than the header counts; prob_row_file%put')
        if( size(dists) < self%nrefs ) THROW_HARD('the row is shorter than nrefs; prob_row_file%put')
        if( rec%nkept > 0 )then
            if( .not. (allocated(rec%inds) .and. allocated(rec%w)) ) THROW_HARD('a kept record without its entries; prob_row_file%put')
        endif
        ihas = merge(1, 0, rec%has_sh)
        write(self%funit) rec%iptcl, rec%nvalid, rec%imin, rec%k99, rec%nkept, rec%inpl_mode, ihas, &
            &rec%temp, rec%pmax, rec%neff, rec%wtail, rec%lmin, rec%x_mode, rec%y_mode
        if( rec%nkept > 0 ) write(self%funit) rec%inds(1:rec%nkept), rec%w(1:rec%nkept)
        write(self%funit) dists(1:self%nrefs)
        if( present(marg) )then
            if( marg%nrefs /= self%nrefs ) THROW_HARD('the marginals are of another row length; prob_row_file%put')
            write(self%funit) 1, marg%nrots, marg%nin, marg%temp
            write(self%funit) marg%lnz(1:marg%nrefs), marg%pen(1:marg%nrefs), marg%dmin(1:marg%nrefs)
            if( marg%nin > 0 ) write(self%funit) marg%refs(1:marg%nin), marg%rows(1:marg%nrots,1:marg%nin)
        else
            write(self%funit) 0
        endif
        self%ndone = self%ndone + 1
    end subroutine row_file_put

    !> the next record and its row (dists of size at least nrefs), and its in-plane marginals when it carries them
    !! (marg%nrefs zero otherwise)
    subroutine row_file_get( self, rec, dists, marg )
        class(prob_row_file),    intent(inout) :: self
        type(prob_row_record),   intent(inout) :: rec
        real,                    intent(inout) :: dists(:)
        type(prob_row_marginal), intent(inout) :: marg
        integer :: ihas, imarg
        if( .not. (self%l_open .and. .not. self%l_write) ) THROW_HARD('the rows file is not open for reading; prob_row_file%get')
        if( self%ndone >= self%nrecs ) THROW_HARD('no record left; prob_row_file%get')
        if( size(dists) < self%nrefs ) THROW_HARD('the row buffer is shorter than nrefs; prob_row_file%get')
        call rec%kill
        read(self%funit) rec%iptcl, rec%nvalid, rec%imin, rec%k99, rec%nkept, rec%inpl_mode, ihas, &
            &rec%temp, rec%pmax, rec%neff, rec%wtail, rec%lmin, rec%x_mode, rec%y_mode
        rec%has_sh = ihas == 1
        if( rec%nkept > 0 )then
            allocate(rec%inds(rec%nkept), rec%w(rec%nkept))
            read(self%funit) rec%inds, rec%w
        endif
        read(self%funit) dists(1:self%nrefs)
        call marg%kill
        read(self%funit) imarg
        if( imarg == 1 )then
            marg%nrefs = self%nrefs
            read(self%funit) marg%nrots, marg%nin, marg%temp
            allocate(marg%lnz(marg%nrefs), marg%pen(marg%nrefs), marg%dmin(marg%nrefs), marg%refs(marg%nin),&
                &marg%rows(marg%nrots,marg%nin))
            read(self%funit) marg%lnz, marg%pen, marg%dmin
            if( marg%nin > 0 ) read(self%funit) marg%refs, marg%rows
        endif
        self%ndone = self%ndone + 1
    end subroutine row_file_get

    pure integer function row_file_get_nrecs( self )
        class(prob_row_file), intent(in) :: self
        row_file_get_nrecs = self%nrecs
    end function row_file_get_nrecs

    pure integer function row_file_get_nrefs( self )
        class(prob_row_file), intent(in) :: self
        row_file_get_nrefs = self%nrefs
    end function row_file_get_nrefs

    !> closed; a file written short of its count stops
    subroutine row_file_close( self )
        class(prob_row_file), intent(inout) :: self
        if( .not. self%l_open ) return
        call fclose(self%funit)
        if( self%l_write .and. self%ndone /= self%nrecs ) THROW_HARD('the rows file holds fewer records than its header counts; prob_row_file%close')
        self%funit   = -1
        self%nrecs   = 0
        self%nrefs   = 0
        self%ndone   = 0
        self%l_open  = .false.
        self%l_write = .false.
    end subroutine row_file_close

    ! ---- the n_eff readout -----------------------------------------------------------------------------------

    !> nptcls rows will be offered; keep up to nmax of them, each with at least nmin valid distances
    !> nptcls is the global sample's size (the stride's), rank0 the rank in it of the row before this table's first
    !! (a part's offset; 0 for the owner's whole sample)
    subroutine neff_readout_new( self, nptcls, nmax, nmin, rank0 )
        class(prob_neff_readout), intent(inout) :: self
        integer,                  intent(in)    :: nptcls, nmax, nmin
        integer, optional,        intent(in)    :: rank0
        call self%kill
        self%nmax   = max(1, nmax)
        self%nmin   = max(2, nmin)
        self%stride = max(1, nptcls / self%nmax)
        self%rank0  = 0
        if( present(rank0) ) self%rank0 = rank0
        self%nrows  = 0
        self%nvals  = 0
        allocate(self%offs(self%nmax + 1), self%temps(self%nmax), self%dists(64 * self%nmax))
        self%offs(1) = 1
    end subroutine neff_readout_new

    !> is the row of the table's i-th particle wanted (its global rank's turn in the stride, within the first nmax
    !! strides)? the caller skips building the rest
    pure logical function neff_readout_wanted( self, i ) result( l_wanted )
        class(prob_neff_readout), intent(in) :: self
        integer,                  intent(in) :: i
        integer :: rank
        rank     = self%rank0 + i
        l_wanted = mod(rank - 1, self%stride) == 0 .and. (rank - 1) / self%stride < self%nmax
    end function neff_readout_wanted

    !> offer a row: its valid distances (finite, below the invalid marker) are packed above their minimum when
    !! there are at least nmin of them and the temperature is positive
    subroutine neff_readout_offer( self, n, dists, temp )
        class(prob_neff_readout), intent(inout) :: self
        integer,                  intent(in)    :: n
        real,                     intent(in)    :: dists(n), temp
        real, allocatable :: tmp(:)
        real    :: dmin
        integer :: r, nvalid, need
        if( .not. (temp > 0.) ) return
        nvalid  = 0
        dmin    = huge(dmin)
        do r = 1,n
            if( ieee_is_finite(dists(r)) .and. dists(r) < PFTC_DIST_VALID_BELOW )then
                nvalid = nvalid + 1
                dmin   = min(dmin, dists(r))
            endif
        enddo
        if( nvalid < self%nmin ) return
        need = self%nvals + nvalid
        if( need > size(self%dists) )then
            allocate(tmp(max(need, 2 * size(self%dists))))
            tmp(1:self%nvals) = self%dists(1:self%nvals)
            call move_alloc(tmp, self%dists)
        endif
        do r = 1,n
            if( ieee_is_finite(dists(r)) .and. dists(r) < PFTC_DIST_VALID_BELOW )then
                self%nvals             = self%nvals + 1
                self%dists(self%nvals) = dists(r) - dmin
            endif
        enddo
        self%nrows             = self%nrows + 1
        self%temps(self%nrows) = temp
        self%offs(self%nrows + 1) = self%nvals + 1
    end subroutine neff_readout_offer

    pure integer function neff_readout_nkept( self ) result( nrows )
        class(prob_neff_readout), intent(in) :: self
        nrows = self%nrows
    end function neff_readout_nkept

    !> the sum over the kept rows of exp(entropy) of the row posterior at tempering factor beta:
    !! p_r proportional to exp(-beta T d_r), d_r the distance above the row minimum; in one pass per row,
    !! H = log z + beta T <d>_p with z the partition sum
    real(dp) function neff_readout_sum_neff( self, beta ) result( acc )
        class(prob_neff_readout), intent(in) :: self
        real,                     intent(in) :: beta
        real(dp) :: z, s, a, e
        integer  :: irow, k
        acc = 0.d0
        !$omp parallel do default(shared) private(irow,k,z,s,a,e) schedule(static) reduction(+:acc)
        do irow = 1,self%nrows
            z = 0.d0
            s = 0.d0
            do k = self%offs(irow), self%offs(irow + 1) - 1
                a = real(beta,dp) * real(self%temps(irow),dp) * real(self%dists(k),dp)
                if( a < real(EXP_NEG_XCUT,dp) )then
                    e = exp(-a)
                    z = z + e
                    s = s + a * e
                endif
            enddo
            acc = acc + exp(log(z) + s / z)
        enddo
        !$omp end parallel do
    end function neff_readout_sum_neff

    !> the assignment line's clause of one table: the mean n_eff at the draw's factor beta_draw over the kept rows,
    !! as the effective number of references (noun) per particle; empty below PROB_NEFF_MIN_ROWS rows
    function neff_readout_clause( self, beta_draw, noun ) result( str )
        class(prob_neff_readout), intent(in) :: self
        real,                     intent(in) :: beta_draw
        character(len=*),         intent(in) :: noun
        character(len=:), allocatable :: str
        str = neff_clause(self%nrows, self%sum_neff(beta_draw), noun)
    end function neff_readout_clause

    !> the clause from the kept rows and their sum at the draw's factor (one table's, or the parts' summed in part order)
    function neff_clause( nrows, sum_draw, noun ) result( str )
        integer,          intent(in) :: nrows
        real(dp),         intent(in) :: sum_draw
        character(len=*), intent(in) :: noun
        character(len=:), allocatable :: str
        str = ''
        if( nrows < PROB_NEFF_MIN_ROWS ) return
        str = ', '//fmt_dec(real(sum_draw / real(nrows,dp)), 2)//' effective '//noun//' per particle'
    end function neff_clause

    subroutine neff_readout_kill( self )
        class(prob_neff_readout), intent(inout) :: self
        if( allocated(self%offs)  ) deallocate(self%offs)
        if( allocated(self%dists) ) deallocate(self%dists)
        if( allocated(self%temps) ) deallocate(self%temps)
        self%nrows = 0
        self%nvals = 0
    end subroutine neff_readout_kill

    ! ---- the state readout ---------------------------------------------------------------------------------

    !> an empty readout over nstates requested states
    subroutine state_readout_new( self, nstates )
        class(prob_state_readout), intent(inout) :: self
        integer,                   intent(in)    :: nstates
        call self%kill
        self%nstates = nstates
        allocate(self%unref_sum(nstates), source=0.d0)
        allocate(self%unref_n(nstates),   source=0)
    end subroutine state_readout_new

    !> one row of the n_eff subsample: n entries, each with its state (the particles' label, 1..nstates; 0: none), its
    !! distance and whether the fill refined it, the particle's temperature and the draw's factor beta; kept as the
    !! n_eff readout keeps it (PROB_NEFF_NMIN valid distances). The state marginal sums each state's weights
    !! exp(-beta temp (d - dmin)) above the row's minimum; a state's unrefined share is taken above its own minimum
    subroutine state_readout_offer( self, n, states_c, dists, l_refined, temp, beta )
        class(prob_state_readout), intent(inout) :: self
        integer,                   intent(in)    :: n, states_c(n)
        real,                      intent(in)    :: dists(n), temp, beta
        logical,                   intent(in)    :: l_refined(n)
        real(dp) :: m_draw(self%nstates), m_phys(self%nstates), dmin_s(self%nstates), wsum(self%nstates)
        real(dp) :: wunref(self%nstates), dmin
        integer  :: r, s, nvalid
        if( self%nstates < 1 ) return
        if( .not. (temp > 0.) ) return
        dmin   = huge(dmin)
        dmin_s = huge(dmin)
        nvalid = 0
        do r = 1,n
            if( .not. valid(r) ) cycle
            dmin   = min(dmin, real(dists(r),dp))
            dmin_s(states_c(r)) = min(dmin_s(states_c(r)), real(dists(r),dp))
            nvalid = nvalid + 1
        enddo
        if( nvalid < PROB_NEFF_NMIN ) return
        m_draw = 0.d0
        m_phys = 0.d0
        wsum   = 0.d0
        wunref = 0.d0
        do r = 1,n
            if( .not. valid(r) ) cycle
            s = states_c(r)
            m_draw(s) = m_draw(s) + weight(real(beta,dp) * real(temp,dp) * (real(dists(r),dp) - dmin))
            m_phys(s) = m_phys(s) + weight(real(temp,dp) * (real(dists(r),dp) - dmin))
            ! the state's own tempered mass, above its minimum: its mode weighs 1, so wsum >= 1
            wsum(s) = wsum(s) + weight(real(beta,dp) * real(temp,dp) * (real(dists(r),dp) - dmin_s(s)))
            if( .not. l_refined(r) ) wunref(s) = wunref(s) + &
                &weight(real(beta,dp) * real(temp,dp) * (real(dists(r),dp) - dmin_s(s)))
        enddo
        do s = 1,self%nstates
            if( wsum(s) <= 0.d0 ) cycle
            self%unref_sum(s) = self%unref_sum(s) + wunref(s) / wsum(s)
            self%unref_n(s)   = self%unref_n(s)   + 1
        enddo
        self%nrows = self%nrows + 1
        self%sum_neff_draw = self%sum_neff_draw + exp(entropy(m_draw))
        self%sum_neff_phys = self%sum_neff_phys + exp(entropy(m_phys))
        self%sum_maxp      = self%sum_maxp      + maxval(m_draw) / sum(m_draw)

    contains

        !> a finite distance below the invalid marker, of a state in range
        logical function valid( r_loc )
            integer, intent(in) :: r_loc
            valid = .false.
            if( states_c(r_loc) < 1 .or. states_c(r_loc) > self%nstates ) return
            valid = ieee_is_finite(dists(r_loc)) .and. dists(r_loc) < PFTC_DIST_VALID_BELOW
        end function valid

        !> exp(-a), 0 below exp(-80) as in draw_posterior_row
        real(dp) function weight( a )
            real(dp), intent(in) :: a
            weight = 0.d0
            if( a < real(EXP_NEG_XCUT,dp) ) weight = exp(-a)
        end function weight

        !> the entropy of the normalised masses (the row mode's state holds at least weight 1)
        real(dp) function entropy( m )
            real(dp), intent(in) :: m(:)
            real(dp) :: h, p
            integer  :: k
            h = 0.d0
            do k = 1,size(m)
                if( m(k) <= 0.d0 ) cycle
                p = m(k) / sum(m)
                h = h - p * log(p)
            enddo
            entropy = h
        end function entropy

    end subroutine state_readout_offer

    !> one draw: whether its state is the row mode's
    subroutine state_readout_count_draw( self, l_mode )
        class(prob_state_readout), intent(inout) :: self
        logical,                   intent(in)    :: l_mode
        if( self%nstates < 1 ) return
        self%ndraws = self%ndraws + 1
        if( l_mode ) self%nmode = self%nmode + 1
    end subroutine state_readout_count_draw

    !> another part's readout added (a part without one adds nothing)
    subroutine state_readout_add( self, other )
        class(prob_state_readout), intent(inout) :: self
        class(prob_state_readout), intent(in)    :: other
        if( other%nstates < 1 ) return
        if( self%nstates < 1 ) call self%new(other%nstates)
        if( other%nstates /= self%nstates ) THROW_HARD('the parts'' state readouts disagree on the states; state_readout_add')
        self%nrows         = self%nrows         + other%nrows
        self%ndraws        = self%ndraws        + other%ndraws
        self%nmode         = self%nmode         + other%nmode
        self%grid_checked = self%grid_checked + other%grid_checked
        self%grid_flips   = self%grid_flips   + other%grid_flips
        self%sum_neff_draw = self%sum_neff_draw + other%sum_neff_draw
        self%sum_neff_phys = self%sum_neff_phys + other%sum_neff_phys
        self%sum_maxp      = self%sum_maxp      + other%sum_maxp
        self%unref_sum     = self%unref_sum     + other%unref_sum
        self%unref_n       = self%unref_n       + other%unref_n
    end subroutine state_readout_add

    !> the mean state n_eff at the draw's factor over the rows (0 without rows)
    real function state_readout_neff_draw( self ) result( v )
        class(prob_state_readout), intent(in) :: self
        v = 0.
        if( self%nrows > 0 ) v = real(self%sum_neff_draw / real(self%nrows,dp))
    end function state_readout_neff_draw

    !> the mean state n_eff at factor 1 over the rows (0 without rows)
    real function state_readout_neff_phys( self ) result( v )
        class(prob_state_readout), intent(in) :: self
        v = 0.
        if( self%nrows > 0 ) v = real(self%sum_neff_phys / real(self%nrows,dp))
    end function state_readout_neff_phys

    !> the fraction of the draws in the row mode's state (0 without draws)
    real function state_readout_mode_frac( self ) result( v )
        class(prob_state_readout), intent(in) :: self
        v = 0.
        if( self%ndraws > 0 ) v = real(self%nmode) / real(self%ndraws)
    end function state_readout_mode_frac

    !> state s's mean share of its block's tempered mass on unrefined entries (-1 without rows)
    real function state_readout_unref_share( self, s ) result( v )
        class(prob_state_readout), intent(in) :: self
        integer,                   intent(in) :: s
        v = -1.
        if( s < 1 .or. s > self%nstates ) return
        if( self%unref_n(s) > 0 ) v = real(self%unref_sum(s) / real(self%unref_n(s),dp))
    end function state_readout_unref_share

    !> the readout lines (STATE N_EFF, STATE MODE, STATE MASS ON UNREFINED per state with rows); the n_eff and the largest
    !! posterior from PROB_NEFF_MIN_ROWS rows on, as the n_eff readout
    subroutine state_readout_report( self, beta_draw )
        class(prob_state_readout), intent(in) :: self
        real,                      intent(in) :: beta_draw
        character(len=32) :: s_draw, s_phys, s_pct, s_maxp, s_beta, s_share
        integer           :: s
        if( self%nstates < 2 .or. self%ndraws < 1 ) return
        if( self%grid_checked > 0 ) write(logfhandle,'(A)') log_item('GRID FLIPS', &
            &int2str(self%grid_flips)//' of '//int2str(self%grid_checked)//' particles')
        write(s_pct,'(F32.1)') 100. * self%mode_frac()
        if( self%nrows >= PROB_NEFF_MIN_ROWS )then
            write(s_draw,'(F32.2)') self%neff_draw()
            write(s_phys,'(F32.2)') self%neff_phys()
            write(s_beta,'(F32.2)') beta_draw
            write(s_maxp,'(F32.3)') real(self%sum_maxp / real(self%nrows,dp))
            write(logfhandle,'(A)') log_item('STATE N_EFF', trim(adjustl(s_draw))//' at beta '//&
                &trim(adjustl(s_beta))//', '//trim(adjustl(s_phys))//' at beta 1.00 ('//int2str(self%nrows)//' rows)')
            write(logfhandle,'(A)') log_item('STATE MODE', trim(adjustl(s_pct))//'% of the draws, mean largest '//&
                &'state posterior '//trim(adjustl(s_maxp)))
            do s = 1,self%nstates
                if( self%unref_n(s) < 1 ) cycle
                write(s_share,'(F32.3)') self%unref_share(s)
                write(logfhandle,'(A)') log_item('STATE MASS ON UNREFINED, STATE '//int2str(s), &
                    &trim(adjustl(s_share))//' of the block''s tempered mass')
            enddo
        else
            write(logfhandle,'(A)') log_item('STATE MODE', trim(adjustl(s_pct))//&
                &'% of the draws (too few rows for the state n_eff)')
        endif
        call flush(logfhandle)
    end subroutine state_readout_report

    subroutine state_readout_kill( self )
        class(prob_state_readout), intent(inout) :: self
        if( allocated(self%unref_sum) ) deallocate(self%unref_sum)
        if( allocated(self%unref_n)   ) deallocate(self%unref_n)
        self%nstates = 0
        self%nrows   = 0
        self%ndraws  = 0
        self%nmode   = 0
        self%grid_checked = 0
        self%grid_flips = 0
        self%sum_neff_draw = 0.d0
        self%sum_neff_phys = 0.d0
        self%sum_maxp      = 0.d0
    end subroutine state_readout_kill

    ! ---- the weighted insertion's table ------------------------------------------------------------------------

    !> nptcls particles (the global table's), every one at its committed pose with weight 1 until add says otherwise
    subroutine insert_table_new( self, nptcls, pinds, kmax )
        class(prob_insert_table), intent(inout) :: self
        integer,                  intent(in)    :: nptcls, pinds(nptcls), kmax
        call self%kill
        self%nptcls = nptcls
        self%kmax   = max(1, kmax)
        self%npose  = 0
        allocate(self%pinds(nptcls), source=pinds)
        allocate(self%nextra(nptcls), self%first(nptcls), source=0)
        allocate(self%wc(nptcls), source=1.)
        allocate(self%poses(max(1, nptcls * (self%kmax - 1))))
    end subroutine insert_table_new

    !> particle i's weights: the committed pose's wc and its nextra extra poses, the candidates cands with weights w
    !! (reference, in-plane index and refined shift from the candidate), nelig the eligible entries its extras were
    !! selected among (the cone's occupancy); a particle's extras are added once
    subroutine insert_table_add( self, i, wc, nextra, cands, w, nelig )
        class(prob_insert_table), intent(inout) :: self
        integer,                  intent(in)    :: i, nextra, nelig
        real,                     intent(in)    :: wc
        type(prob_candidate),     intent(in)    :: cands(:)
        real,                     intent(in)    :: w(:)
        type(prob_insert_pose), allocatable :: tmp(:)
        integer :: k
        if( i < 1 .or. i > self%nptcls ) THROW_HARD('particle index out of range; insert_table_add')
        if( self%nextra(i) > 0 ) THROW_HARD('a particle''s extra poses are added once; insert_table_add')
        self%wc(i)     = wc
        self%nelig_sum = self%nelig_sum + int(max(0, nelig),int64)
        if( nelig > self%kmax - 1 ) self%ncapped = self%ncapped + 1
        if( nextra < 1 ) return
        if( self%npose + nextra > size(self%poses) )then
            allocate(tmp(2 * size(self%poses) + nextra))
            tmp(1:self%npose) = self%poses(1:self%npose)
            call move_alloc(tmp, self%poses)
        endif
        self%first(i)  = self%npose + 1
        self%nextra(i) = nextra
        do k = 1,nextra
            self%npose = self%npose + 1
            self%poses(self%npose)%iref = cands(k)%iref
            self%poses(self%npose)%inpl = cands(k)%inpl
            self%poses(self%npose)%x    = cands(k)%x
            self%poses(self%npose)%y    = cands(k)%y
            self%poses(self%npose)%w    = w(k)
            self%poses(self%npose)%sdev = cands(k)%sdev
        enddo
    end subroutine insert_table_add

    !> the log line: insertions per particle, the committed pose's mean weight, and the fraction of particles with
    !! more eligible entries than the cap admits (near zero the insertion is the full average within the cone,
    !! above it topk is binding)
    subroutine insert_table_report( self )
        class(prob_insert_table), intent(in) :: self
        integer        :: nptcls, npose, ncapped, kmax
        integer(int64) :: nelig
        real(dp)       :: wc_sum
        call self%counts(nptcls, npose, wc_sum, nelig, ncapped, kmax)
        call insert_report_counts(nptcls, npose, wc_sum, ncapped, kmax)
    end subroutine insert_table_report

    !> the counts the report is made of (a part publishes them, the master sums them in part order); the committed
    !! weights' sum is the single-precision sum the report always took
    subroutine insert_table_counts( self, nptcls, npose, wc_sum, nelig, ncapped, kmax )
        class(prob_insert_table), intent(in)  :: self
        integer,                  intent(out) :: nptcls, npose, ncapped, kmax
        integer(int64),           intent(out) :: nelig
        real(dp),                 intent(out) :: wc_sum
        nptcls  = self%nptcls
        npose   = self%npose
        ncapped = self%ncapped
        kmax    = self%kmax
        nelig   = self%nelig_sum
        wc_sum  = 0.d0
        if( self%nptcls > 0 ) wc_sum = real(sum(self%wc(1:self%nptcls)),dp)
    end subroutine insert_table_counts

    !> the fill's cost record in a matcher's bench report: the counts of the fill (references scored and refined,
    !! the shift searches, the maps, the optimiser's evaluations, the memos) and the thread-seconds of its regions;
    !! the table workers' bench families carried them, the matcher's part record carries them now
    subroutine write_fill_profile_bench( fnr, label, fill, nstates )
        integer,                 intent(in) :: fnr
        character(len=*),        intent(in) :: label
        type(prob_fill_profile), intent(in) :: fill
        integer,                 intent(in) :: nstates
        real(dp) :: ts_sum
        if( fill%nptcls < 1 ) return
        write(fnr,'(a,i0)') key('fill particles'), fill%nptcls
        if( fill%tiles > 0 )then
            ! the dense rows came from the calculator's device, tile by tile
            write(fnr,'(a,a)')       key('fill route'), 'tiles'
            write(fnr,'(a,i0)')      key('fill tiles'), fill%tiles
            write(fnr,'(a,1x,f0.4)') key('fill tile submits (s)'), fill%tile_times(1)
            write(fnr,'(a,1x,f0.4)') key('fill tile collects (s)'), fill%tile_times(2)
            write(fnr,'(a,1x,f0.4)') key('fill joint screen submits (s)'), fill%tile_times(3)
            write(fnr,'(a,1x,f0.4)') key('fill joint screen collects (s)'), fill%tile_times(4)
            write(fnr,'(a,1x,f0.4)') key('fill device lane beside searches (s)'), fill%lane_beside
        else
            write(fnr,'(a,a)')       key('fill route'), 'blocks'
        endif
        if( fill%nscored > 0 )then
            ! a neighbourhood table (and the 2D prob_neigh table) scores a different set of references per particle
            write(fnr,'(a,i0)') key('fill scored references (all)'), fill%nscored
            if( fill%nrefined > 0 ) write(fnr,'(a,i0)') key('fill refined refs (all)'), fill%nrefined
        else
            write(fnr,'(a,i0)') key('fill references'), fill%nrefs
            write(fnr,'(a,i0)') key('fill refined refs per particle'), fill%projs_ns
            write(fnr,'(a,i0)') key('fill refined refs (all)'), fill%nrefined
            if( fill%nrefined > 0 )then
                ! where the entry lowest after refinement sat in the unrefined ranking: is the budget binding?
                write(fnr,'(a,i0)')        key('fill refined argmin at unrefined rank 1'), fill%rank_counts(0)
                write(fnr,'(a,10(1x,i0))') key('fill refined argmin by decile of the cap'), fill%rank_counts(1:10)
                write(fnr,'(a,i0)')        key('fill refined argmin outside refined set'), fill%rank_counts(11)
            endif
        endif
        write(fnr,'(a,i0)') key('fill shift searches'), fill%minimize_calls
        if( fill%joint_inpl_screens > 0 )    write(fnr,'(a,i0)') key('fill coarse maps (all)'), fill%joint_inpl_screens
        if( fill%disk_ptcls > 0 ) write(fnr,'(a,i0)') key('fill particles on the disk'), fill%disk_ptcls
        if( sum(fill%map_counts(1:3)) > 0 )then
            write(fnr,'(a,i0)') key('fill disk maps'), fill%map_counts(1)
            write(fnr,'(a,i0)') key('fill window maps'), fill%map_counts(2)
            write(fnr,'(a,i0)') key('fill full-band maps'), fill%map_counts(3)
            write(fnr,'(a,i0)') key('fill map selections'), fill%map_counts(4)
            write(fnr,'(a,i0)') key('fill map widths'), fill%map_counts(5)
            write(fnr,'(a,i0)') key('fill map particle expansions'), fill%map_counts(6)
        endif
        if( fill%rows_counts(3) > 0 )then
            ! the joint in-plane screen by rows of shifted particles: the pairs of each map's lattice, the copies and rows it took
            write(fnr,'(a,i0)') key('fill rows disk pairs'),   fill%rows_map_pairs(2)
            write(fnr,'(a,i0)') key('fill rows window pairs'), fill%rows_map_pairs(3)
            write(fnr,'(a,i0)') key('fill rows copies'), fill%rows_counts(1)
            write(fnr,'(a,i0)') key('fill rows reduced'), fill%rows_counts(2)
        endif
        if( fill%map_counts(7) + fill%map_counts(8) > 0 )then
            write(fnr,'(a,i0)') key('fill map geometry builds'), fill%map_counts(7)
            write(fnr,'(a,i0)') key('fill map geometry reuses'), fill%map_counts(8)
            write(fnr,'(a,3(1x,i0))') key('fill disk grid radii dirs order'), fill%map_geometry(:,2)
            write(fnr,'(a,3(1x,i0))') key('fill window grid radii dirs order'), fill%map_geometry(:,3)
        endif
        write(fnr,'(a,i0)') key('fill alternations'), fill%alternations
        write(fnr,'(a,i0)') key('fill grid evaluations'), fill%grid_points
        write(fnr,'(a,i0)') key('fill objective evaluations'), fill%objective_evals
        write(fnr,'(a,i0)') key('fill gradient evaluations (E)'), fill%gradient_evals
        if( fill%scans(1) > 0 )then
            ! an objective evaluation count holds nrots per scan; the coarse grid's rows are grid evaluations
            write(fnr,'(a,i0)') key('fill search scans'), fill%scans(1)
            write(fnr,'(a,i0)') key('fill scans inside the solver'), fill%scans(2)
            write(fnr,'(a,i0)') key('fill rotations per scan'), fill%nrots
        endif
        if( nstates > 1 )then
            write(fnr,'(a,i0)') key('fill grid fits kept'), fill%fit_counts(0)
            write(fnr,'(a,i0)') key('fill fit fallback, edge'), fill%fit_counts(1)
            write(fnr,'(a,i0)') key('fill fit fallback, curvature'), fill%fit_counts(2)
            write(fnr,'(a,i0)') key('fill fit fallback, step'), fill%fit_counts(3)
            write(fnr,'(a,i0)') key('fill fit fallback, search box'), fill%fit_counts(4)
            write(fnr,'(a,i0)') key('fill fit fallback, value'), fill%fit_counts(5)
        endif
        write(fnr,'(a,i0)') key('fill shifted particle memos'), fill%bank_builds
        if( fill%minimize_calls > 0 )then
            write(fnr,'(a,1x,f0.2)') key('fill alternations per search'), real(fill%alternations,dp) / real(fill%minimize_calls,dp)
            write(fnr,'(a,1x,f0.2)') key('fill gradient evals per search'), real(fill%gradient_evals,dp) / real(fill%minimize_calls,dp)
            if( fill%scans(1) > 0 ) write(fnr,'(a,1x,f0.2)') key('fill scans per search'), real(fill%scans(1),dp) / real(fill%minimize_calls,dp)
        endif
        write(fnr,'(a,1x,f0.2)') key('fill map setup (within fill, s)'), fill%map_times(6)
        ! thread-seconds are never part of a report's '% accounted for'
        ts_sum = fill%ts_seed + fill%ts_score + fill%ts_refine
        write(fnr,'(a,1x,f0.2)') key('fill seed estimation (thread-s)'), fill%ts_seed
        write(fnr,'(a,1x,f0.2)') key('fill score loop (thread-s)'), fill%ts_score
        write(fnr,'(a,1x,f0.2)') key('fill refinement (thread-s)'), fill%ts_refine
        if( sum(fill%map_counts(1:3)) > 0 )then
            write(fnr,'(a,1x,f0.4)') key('fill map construction (thread-s)'), fill%map_times(1)
            write(fnr,'(a,1x,f0.4)') key('fill map cell selection (thread-s)'), fill%map_times(4)
            write(fnr,'(a,1x,f0.4)') key('fill map posterior reduction (thread-s)'), fill%map_times(5)
        endif
        if( fill%rows_counts(3) > 0 )then
            write(fnr,'(a,1x,f0.4)') key('fill rows copies (thread-s)'),     fill%rows_times(1)
            write(fnr,'(a,1x,f0.4)') key('fill rows products (thread-s)'),   fill%rows_times(2)
            write(fnr,'(a,1x,f0.4)') key('fill rows transforms (thread-s)'), fill%rows_times(3)
            write(fnr,'(a,1x,f0.4)') key('fill rows reductions (thread-s)'), fill%rows_times(4)
        endif
        if( fill%scans(1) > 0 )then
            ! parts of the refinement: the searches' scans, and the optimiser without the scans its callback asks for
            write(fnr,'(a,1x,f0.4)') key('fill scans (thread-s)'), fill%scan_times(1)
            write(fnr,'(a,1x,f0.4)') key('fill solver alone (thread-s)'), fill%scan_times(3) - fill%scan_times(2)
        endif
        write(fnr,'(a,1x,f0.2)') key('fill thread-seconds, sum'), ts_sum
        write(fnr,'(a,1x,f0.2)') key('fill region wall time (s)'), fill%wall_region
        if( fill%wall_region > 0.d0 .and. fill%nthr > 0 )then
            write(fnr,'(a,1x,f0.3)') key('fill load balance'), ts_sum / (fill%wall_region * real(fill%nthr,dp))
        endif
        if( fill%nscored > 0 )then
            write(fnr,'(a,1x,es10.3)') key('fill score loop s/(particle*ref)'), fill%ts_score / real(fill%nscored,dp)
        else if( fill%nptcls > 0 .and. fill%nrefs > 0 )then
            write(fnr,'(a,1x,es10.3)') key('fill score loop s/(particle*ref)'), &
                &fill%ts_score / (real(fill%nptcls,dp) * real(fill%nrefs,dp))
        endif

    contains

        !> the line's key: the report's label, the counter's name, padded to the report's column
        function key( name ) result( k )
            character(len=*), intent(in) :: name
            character(len=44) :: k
            k = label//' '//name
            k(43:44) = ': '
        end function key

    end subroutine write_fill_profile_bench

    !> the insertion report from counts
    subroutine insert_report_counts( nptcls, npose, wc_sum, ncapped, kmax )
        integer,  intent(in) :: nptcls, npose, ncapped, kmax
        real(dp), intent(in) :: wc_sum
        character(len=32) :: ninsert, wcommit, pct_capped
        if( nptcls < 1 ) return
        write(ninsert,'(F32.2)') 1. + real(npose) / real(nptcls)
        ! fmt_dec: whole percentages without the F edit's trailing decimal point (89, not 89.)
        wcommit     = fmt_dec(100. * real(wc_sum) / real(nptcls), 0)
        pct_capped  = fmt_dec(100. * real(ncapped) / real(nptcls), 0)
        ! the capped share (particles with more poses in the cone than topk admits) says whether topk limits the insertion
        write(logfhandle,'(A)') log_item('POSES INSERTED', trim(adjustl(ninsert))//' per particle, '//&
            &trim(adjustl(wcommit))//'% of the weight on the assigned pose, '//trim(adjustl(pct_capped))//&
            &'% capped by topk '//int2str(kmax))
        call flush(logfhandle)
    end subroutine insert_report_counts

    !> the insertion report under cont_view: the basins inserted per particle after the view solves, the share of the
    !! refined extras merged into another basin, and the committed basin's mean weight
    subroutine view_insert_report_counts( nptcls, npose, nmerged, wc_sum, kmax )
        integer,  intent(in) :: nptcls, npose, nmerged, kmax
        real(dp), intent(in) :: wc_sum
        character(len=32) :: ninsert, wcommit, pct_merged
        if( nptcls < 1 ) return
        write(ninsert,'(F32.2)') 1. + real(npose) / real(nptcls)
        wcommit    = fmt_dec(100. * real(wc_sum) / real(nptcls), 0)
        pct_merged = fmt_dec(100. * real(nmerged) / real(max(1, npose + nmerged)), 0)
        write(logfhandle,'(A)') log_item('POSES INSERTED', trim(adjustl(ninsert))//' per particle after the view solves (topk '//&
            &int2str(kmax)//'), '//trim(adjustl(pct_merged))//'% of the refined extras merged within the cone; '//&
            &trim(adjustl(wcommit))//'% of the weight on the assigned basin')
        call flush(logfhandle)
    end subroutine view_insert_report_counts

    !> the readout record of part ipart: prob_readout_part<NN>.txt
    function prob_readout_fname( ipart, numlen ) result( fname )
        integer, intent(in) :: ipart, numlen
        type(string) :: fname
        fname = string('prob_readout_part')//int2str_pad(ipart, numlen)//'.txt'
    end function prob_readout_fname

    !> a part's record, one key and value per line (reals to the last digit)
    subroutine write_prob_readout( rec, fname )
        type(prob_readout), intent(in) :: rec
        class(string),      intent(in) :: fname
        integer :: funit, io_stat, istate
        call fopen(funit, fname, status='replace', action='write', iostat=io_stat)
        call fileiochk('write_prob_readout; fopen '//fname%to_char(), io_stat)
        write(funit,'(a,1x,i0)')      'route',         rec%route
        write(funit,'(a,1x,i0)')      'nptcls',        rec%nptcls
        write(funit,'(a,1x,i0)')      'nrefs',         rec%nrefs
        write(funit,'(a,1x,i0)')      'nmode',         rec%nmode
        write(funit,'(a,1x,i0)')      'ntemp_missing', rec%ntemp_missing
        write(funit,'(a,1x,i0)')      'nbad',          rec%nbad
        write(funit,'(a,1x,i0)')      'nflat',         rec%nflat
        write(funit,'(a,1x,i0)')      'nkept',         rec%nkept
        write(funit,'(a,1x,i0)')      'kmax',          rec%kmax
        write(funit,'(a,1x,l1)')      'l_extras',      rec%l_extras
        write(funit,'(a,1x,i0)')      'ins_nptcls',    rec%ins_nptcls
        write(funit,'(a,1x,i0)')      'ins_npose',     rec%ins_npose
        write(funit,'(a,1x,i0)')      'ins_ncapped',   rec%ins_ncapped
        write(funit,'(a,1x,i0)')      'ins_nelig',     rec%ins_nelig
        write(funit,'(a,1x,es24.16)') 'ins_wc_sum',    rec%ins_wc_sum
        write(funit,'(a,1x,i0)')      'view_nptcls',   rec%view_nptcls
        write(funit,'(a,1x,i0)')      'view_npose',    rec%view_npose
        write(funit,'(a,1x,i0)')      'view_nmerged',  rec%view_nmerged
        write(funit,'(a,1x,es24.16)') 'view_wc_sum',   rec%view_wc_sum
        write(funit,'(a,1x,i0)')      'neff_nrows',    rec%neff_nrows
        write(funit,'(a,1x,es24.16)') 'neff_sum_draw', rec%neff_sum_draw
        write(funit,'(a,1x,es24.16)') 'neff_sum_phys', rec%neff_sum_phys
        write(funit,'(a,1x,i0)')      'inpl_kmax',     rec%inpl_kmax
        write(funit,'(a,1x,i0)')      'inpl_mmax',     rec%inpl_mmax
        write(funit,'(a,1x,i0)')      'inpl_nptcls',   rec%inpl_nptcls
        write(funit,'(a,1x,i0)')      'inpl_npose',    rec%inpl_npose
        write(funit,'(a,1x,i0)')      'inpl_nsingle',  rec%inpl_nsingle
        write(funit,'(a,1x,es24.16)') 'inpl_neff_sum', rec%inpl_neff_sum
        write(funit,'(a,1x,l1)')      'l_disk',        rec%l_disk
        write(funit,'(a,1x,i0)')      'disk_ntable',   rec%disk_ntable
        write(funit,'(a,1x,i0)')      'disk_njoint',   rec%disk_njoint
        write(funit,'(a,1x,i0)')      'state_nstates', rec%states%nstates
        if( rec%states%nstates > 0 )then
            write(funit,'(a,1x,i0)')      'state_nrows',         rec%states%nrows
            write(funit,'(a,1x,i0)')      'state_ndraws',        rec%states%ndraws
            write(funit,'(a,1x,i0)')      'state_nmode',         rec%states%nmode
            write(funit,'(a,1x,es24.16)') 'state_sum_neff_draw', rec%states%sum_neff_draw
            write(funit,'(a,1x,es24.16)') 'state_sum_neff_phys', rec%states%sum_neff_phys
            write(funit,'(a,1x,es24.16)') 'state_sum_maxp',      rec%states%sum_maxp
            do istate = 1,rec%states%nstates
                write(funit,'(a,1x,es24.16)') 'state_unref_sum', rec%states%unref_sum(istate)
                write(funit,'(a,1x,i0)')      'state_unref_n',   rec%states%unref_n(istate)
            enddo
        endif
        if( rec%states%grid_checked > 0 ) write(funit,'(a,2(1x,i0))') 'grid_flips', rec%states%grid_flips, rec%states%grid_checked
        call fclose(funit)
    end subroutine write_prob_readout

    subroutine read_prob_readout( rec, fname )
        type(prob_readout), intent(out) :: rec
        class(string),      intent(in)  :: fname
        character(len=64) :: line_value
        integer           :: funit, io_stat, nstates, istate
        if( .not. file_exists(fname) ) THROW_HARD('a part published no readout record: '//fname%to_char())
        call fopen(funit, fname, status='old', action='read', iostat=io_stat)
        call fileiochk('read_prob_readout; fopen '//fname%to_char(), io_stat)
        call read_int('route',         rec%route)
        call read_int('nptcls',        rec%nptcls)
        call read_int('nrefs',         rec%nrefs)
        call read_int('nmode',         rec%nmode)
        call read_int('ntemp_missing', rec%ntemp_missing)
        call read_int('nbad',          rec%nbad)
        call read_int('nflat',         rec%nflat)
        call read_int('nkept',         rec%nkept)
        call read_int('kmax',          rec%kmax)
        call read_log('l_extras',      rec%l_extras)
        call read_int('ins_nptcls',    rec%ins_nptcls)
        call read_int('ins_npose',     rec%ins_npose)
        call read_int('ins_ncapped',   rec%ins_ncapped)
        call read_i8 ('ins_nelig',     rec%ins_nelig)
        call read_dp ('ins_wc_sum',    rec%ins_wc_sum)
        call read_int('view_nptcls',   rec%view_nptcls)
        call read_int('view_npose',    rec%view_npose)
        call read_int('view_nmerged',  rec%view_nmerged)
        call read_dp ('view_wc_sum',   rec%view_wc_sum)
        call read_int('neff_nrows',    rec%neff_nrows)
        call read_dp ('neff_sum_draw', rec%neff_sum_draw)
        call read_dp ('neff_sum_phys', rec%neff_sum_phys)
        call read_int('inpl_kmax',     rec%inpl_kmax)
        call read_int('inpl_mmax',     rec%inpl_mmax)
        call read_i8 ('inpl_nptcls',   rec%inpl_nptcls)
        call read_i8 ('inpl_npose',    rec%inpl_npose)
        call read_i8 ('inpl_nsingle',  rec%inpl_nsingle)
        call read_dp ('inpl_neff_sum', rec%inpl_neff_sum)
        call read_log('l_disk',        rec%l_disk)
        call read_i8 ('disk_ntable',   rec%disk_ntable)
        call read_i8 ('disk_njoint',   rec%disk_njoint)
        call read_int('state_nstates', nstates)
        if( nstates > 0 )then
            call rec%states%new(nstates)
            call read_int('state_nrows',         rec%states%nrows)
            call read_int('state_ndraws',        rec%states%ndraws)
            call read_int('state_nmode',         rec%states%nmode)
            call read_dp ('state_sum_neff_draw', rec%states%sum_neff_draw)
            call read_dp ('state_sum_neff_phys', rec%states%sum_neff_phys)
            call read_dp ('state_sum_maxp',      rec%states%sum_maxp)
            do istate = 1,nstates
                call read_dp ('state_unref_sum', rec%states%unref_sum(istate))
                call read_int('state_unref_n',   rec%states%unref_n(istate))
            enddo
        endif
        ! Pre-grid-flip publications end here. Only a complete extension can change the defaults.
        read(funit,'(a)',iostat=io_stat) line_value
        if( io_stat == 0 )then
            block
                character(len=32) :: key
                read(line_value,*,iostat=io_stat) key, rec%states%grid_flips, rec%states%grid_checked
                if( io_stat /= 0 ) THROW_HARD('invalid grid flip readout')
                if( key /= 'grid_flips' ) THROW_HARD('unexpected trailing readout record')
            end block
        else if( .not. is_iostat_end(io_stat) )then
            THROW_HARD('could not read grid flip record')
        endif
        call fclose(funit)

    contains

        !> one line: its key checked against the one expected (a stale or foreign file is refused)
        subroutine read_key( expected )
            character(len=*), intent(in) :: expected
            character(len=32) :: key
            read(funit,*,iostat=io_stat) key, line_value
            if( io_stat /= 0 ) THROW_HARD('readout record '//fname%to_char()//' ends before '//trim(expected))
            if( trim(key) /= trim(expected) ) THROW_HARD('readout record '//fname%to_char()//' holds '//trim(key)//' where '//trim(expected)//' is expected')
        end subroutine read_key

        subroutine read_int( expected, val )
            character(len=*), intent(in)  :: expected
            integer,          intent(out) :: val
            call read_key(expected)
            read(line_value,*) val
        end subroutine read_int

        subroutine read_i8( expected, val )
            character(len=*), intent(in)  :: expected
            integer(int64),   intent(out) :: val
            call read_key(expected)
            read(line_value,*) val
        end subroutine read_i8

        subroutine read_dp( expected, val )
            character(len=*), intent(in)  :: expected
            real(dp),         intent(out) :: val
            call read_key(expected)
            read(line_value,*) val
        end subroutine read_dp

        subroutine read_log( expected, val )
            character(len=*), intent(in)  :: expected
            logical,          intent(out) :: val
            call read_key(expected)
            read(line_value,*) val
        end subroutine read_log

    end subroutine read_prob_readout

    !> the parts' records summed in part order; the route, the reference count and topk are the same on every part,
    !! the extras flag is any part's (a part without a sampled particle has none)
    subroutine add_prob_readout( acc, rec )
        type(prob_readout), intent(inout) :: acc
        type(prob_readout), intent(in)    :: rec
        if( rec%route > 0 ) acc%route = rec%route
        acc%nptcls        = acc%nptcls        + rec%nptcls
        acc%nrefs         = max(acc%nrefs, rec%nrefs)
        acc%nmode         = acc%nmode         + rec%nmode
        acc%ntemp_missing = acc%ntemp_missing + rec%ntemp_missing
        acc%nbad          = acc%nbad          + rec%nbad
        acc%nflat         = acc%nflat         + rec%nflat
        acc%nkept         = acc%nkept         + rec%nkept
        acc%kmax          = max(acc%kmax, rec%kmax)
        acc%l_extras      = acc%l_extras .or. rec%l_extras
        acc%ins_nptcls    = acc%ins_nptcls    + rec%ins_nptcls
        acc%ins_npose     = acc%ins_npose     + rec%ins_npose
        acc%ins_ncapped   = acc%ins_ncapped   + rec%ins_ncapped
        acc%ins_nelig     = acc%ins_nelig     + rec%ins_nelig
        acc%ins_wc_sum    = acc%ins_wc_sum    + rec%ins_wc_sum
        acc%view_nptcls   = acc%view_nptcls   + rec%view_nptcls
        acc%view_npose    = acc%view_npose    + rec%view_npose
        acc%view_nmerged  = acc%view_nmerged  + rec%view_nmerged
        acc%view_wc_sum   = acc%view_wc_sum   + rec%view_wc_sum
        acc%neff_nrows    = acc%neff_nrows    + rec%neff_nrows
        acc%neff_sum_draw = acc%neff_sum_draw + rec%neff_sum_draw
        acc%neff_sum_phys = acc%neff_sum_phys + rec%neff_sum_phys
        acc%inpl_kmax     = max(acc%inpl_kmax, rec%inpl_kmax)
        acc%inpl_mmax     = max(acc%inpl_mmax, rec%inpl_mmax)
        acc%inpl_nptcls   = acc%inpl_nptcls   + rec%inpl_nptcls
        acc%inpl_npose    = acc%inpl_npose    + rec%inpl_npose
        acc%inpl_nsingle  = acc%inpl_nsingle  + rec%inpl_nsingle
        acc%inpl_neff_sum = acc%inpl_neff_sum + rec%inpl_neff_sum
        acc%l_disk        = acc%l_disk .or. rec%l_disk
        acc%disk_ntable   = acc%disk_ntable   + rec%disk_ntable
        acc%disk_njoint   = acc%disk_njoint   + rec%disk_njoint
        call acc%states%add(rec%states)
    end subroutine add_prob_readout

    !> the distributed master's merge of its parts' records in part order, reported as the owner reports its own
    !! (sums and counts, never means of means) and returned in merged; the records are deleted after
    !! the merge
    subroutine merge_prob_readouts( nparts, numlen, prob_beta, merged )
        integer,                      intent(in)  :: nparts, numlen
        real,                         intent(in)  :: prob_beta
        type(prob_readout), optional, intent(out) :: merged
        type(prob_readout) :: acc, rec
        type(string)       :: fname
        integer            :: ipart
        do ipart = 1,nparts
            fname = prob_readout_fname(ipart, numlen)
            call read_prob_readout(rec, fname)
            call add_prob_readout(acc, rec)
            call del_file(fname)
        enddo
        call report_prob_readout(acc, prob_beta)
        if( present(merged) ) merged = acc
    end subroutine merge_prob_readouts

    !> the lines an assignment prints, from a record (the owner's own, or the parts' sum): the n_eff readout, the
    !! insert report or the "no FSC yet" line (3D), the row-mode share, the warnings; the dense 3D stops when every
    !! row is invalid or flat
    subroutine report_prob_readout( rec, prob_beta )
        type(prob_readout), intent(in) :: rec
        real,               intent(in) :: prob_beta
        character(len=:), allocatable :: note
        character(len=32) :: mode_pct
        integer           :: nassigned
        select case(rec%route)
            case(PROB_READOUT_3D_DENSE, PROB_READOUT_3D_NEIGH)
                ! the kept particles (no valid candidate or distance, orientation kept) are not assigned
                nassigned = rec%nptcls - rec%nkept
                write(mode_pct,'(F32.1)') 100. * real(rec%nmode) / real(max(1,nassigned))
                ! the dense table's flat rows beside the assignment
                note = ''
                if( rec%route /= PROB_READOUT_3D_NEIGH )then
                    if( rec%nptcls > 0 )then
                        if( rec%nbad  == rec%nptcls ) THROW_HARD('all probability-table reference distances are invalid')
                        if( rec%nflat == rec%nptcls ) THROW_HARD('all probability-table reference distances are flat')
                    endif
                    if( rec%nflat > 0 ) note = note//'; '//int2str(rec%nflat)//' particles with flat rows'
                endif
                ! the share of drawn poses that are the particle's most probable one (the row mode)
                write(logfhandle,'(A)') log_item('POSE ASSIGNMENT', trim(adjustl(mode_pct))//&
                    &'% of particles at their best pose'//neff_clause(rec%neff_nrows, rec%neff_sum_draw, 'poses')//note)
                if( rec%view_nptcls > 0 )then
                    call view_insert_report_counts(rec%view_nptcls, rec%view_npose, rec%view_nmerged, rec%view_wc_sum, rec%kmax)
                else if( rec%l_extras )then
                    call insert_report_counts(rec%ins_nptcls, rec%ins_npose, rec%ins_wc_sum, rec%ins_ncapped, rec%kmax)
                else if( rec%kmax > 1 )then
                    write(logfhandle,'(A)') log_item('POSES INSERTED', '1 per particle, the assigned pose only '//&
                        &'(no FSC yet for the insertion cone)')
                endif
                call rec%states%report(prob_beta)
                if( rec%l_disk ) write(logfhandle,'(A)') log_item('DISK BOUND', int2str(int(rec%disk_njoint))//&
                    &' continuous solves demoted to their seed, '//int2str(int(rec%disk_ntable))//&
                    &' table refinements rejected')
                if( rec%route == PROB_READOUT_3D_NEIGH )then
                    if( rec%nkept > 0 ) write(logfhandle,'(A,I0,A)') '>>> WARNING: ', rec%nkept, &
                        &' particles without a valid neighbourhood candidate, orientation kept'
                    if( rec%ntemp_missing > 0 ) write(logfhandle,'(A,I0,A)') '>>> WARNING: ', rec%ntemp_missing, &
                        &' particles without a temperature in the neighbourhood rows'
                else
                    if( rec%nkept > 0 ) write(logfhandle,'(A,I0,A)') '>>> WARNING: ', rec%nkept, &
                        &' particles without a valid distance, orientation kept'
                    if( rec%ntemp_missing > 0 ) write(logfhandle,'(A,I0,A)') '>>> WARNING: ', rec%ntemp_missing, &
                        &' particles without a temperature in the dense rows, assigned to their argmin'
                endif
            case(PROB_READOUT_2D_DENSE, PROB_READOUT_2D_SPARSE)
                write(mode_pct,'(F32.1)') 100. * real(rec%nmode) / real(max(1,rec%nptcls))
                write(logfhandle,'(A)') log_item('CLASS ASSIGNMENT', trim(adjustl(mode_pct))//&
                    &'% of particles at their best class'//neff_clause(rec%neff_nrows, rec%neff_sum_draw, 'classes'))
                if( rec%nkept > 0 ) write(logfhandle,'(A,I0,A)') '>>> WARNING: ', rec%nkept, &
                    &' particles without a valid distance, class kept'
                if( rec%inpl_kmax > 1 ) call inpl_report_counts(rec%inpl_nptcls, rec%inpl_npose, rec%inpl_nsingle, &
                    &rec%inpl_kmax, rec%inpl_mmax)
                if( rec%ntemp_missing > 0 )then
                    if( rec%route == PROB_READOUT_2D_SPARSE )then
                        write(logfhandle,'(A,I0,A)') '>>> WARNING: ', rec%ntemp_missing, &
                            &' particles without a temperature in the 2D candidate rows, assigned to their best candidate'
                    else
                        write(logfhandle,'(A,I0,A)') '>>> WARNING: ', rec%ntemp_missing, &
                            &' particles without a temperature in the 2D rows, assigned to their argmin'
                    endif
                endif
            case DEFAULT
                THROW_HARD('unknown readout route; report_prob_readout')
        end select
        call flush(logfhandle)
    end subroutine report_prob_readout

    pure integer function insert_table_get_nptcls( self )
        class(prob_insert_table), intent(in) :: self
        insert_table_get_nptcls = self%nptcls
    end function insert_table_get_nptcls

    pure integer function insert_table_get_pind( self, i )
        class(prob_insert_table), intent(in) :: self
        integer,                  intent(in) :: i
        insert_table_get_pind = self%pinds(i)
    end function insert_table_get_pind

    !> particle i's k-th extra pose
    pure function insert_table_get_extra( self, i, k ) result( pose )
        class(prob_insert_table), intent(in) :: self
        integer,                  intent(in) :: i, k
        type(prob_insert_pose) :: pose
        pose = self%poses(self%first(i) + k - 1)
    end function insert_table_get_extra

    subroutine insert_table_kill( self )
        class(prob_insert_table), intent(inout) :: self
        if( allocated(self%pinds)  ) deallocate(self%pinds)
        if( allocated(self%nextra) ) deallocate(self%nextra)
        if( allocated(self%first)  ) deallocate(self%first)
        if( allocated(self%wc)     ) deallocate(self%wc)
        if( allocated(self%poses)  ) deallocate(self%poses)
        self%nptcls    = 0
        self%kmax      = 1
        self%npose     = 0
        self%ncapped   = 0
        self%nelig_sum = 0_int64
    end subroutine insert_table_kill

    ! ---- the resolved poses of a part -----------------------------------------------------------------------------

    !> the pipeline's layout, a batch at a time in particle order: the first call (i_first = 1) lays the structure out
    !! for the part with room for every particle's kmax - 1 extras, each later call takes the counts and weights of
    !! the batch's particles from the table as their extras are selected, so the slots are those setup gives when the
    !! whole table is known
    subroutine insert_poses_setup_range( self, tab, pinds, i_first, i_last )
        class(prob_insert_poses), intent(inout) :: self
        class(prob_insert_table), intent(in)    :: tab
        integer,                  intent(in)    :: pinds(:), i_first, i_last
        integer :: i, max_pind, capacity
        if( i_first == 1 )then
            call self%kill
            if( tab%nptcls /= size(pinds) ) THROW_HARD('the table is not the part''s; insert_poses_setup_range')
            self%nptcls = tab%nptcls
            self%npose  = 0
            capacity    = max(1, self%nptcls * (tab%kmax - 1))
            max_pind    = 0
            if( size(pinds) > 0 ) max_pind = maxval(pinds)
            allocate(self%loc(max(1,max_pind)), self%nextra(max(1,self%nptcls)), self%first(max(1,self%nptcls)), source=0)
            allocate(self%wc(max(1,self%nptcls)), source=1.)
            allocate(self%euler(3,capacity), self%shift(2,capacity), source=0.)
            allocate(self%w(capacity), source=0.)
            do i = 1,self%nptcls
                if( tab%pinds(i) /= pinds(i) ) THROW_HARD('the table''s particles are not the part''s; insert_poses_setup_range')
                if( pinds(i) > 0 ) self%loc(pinds(i)) = i
            enddo
        endif
        if( .not. allocated(self%loc) ) THROW_HARD('the layout starts with the first batch; insert_poses_setup_range')
        if( i_first < 1 .or. i_last > self%nptcls .or. i_last < i_first ) THROW_HARD('invalid range; insert_poses_setup_range')
        do i = i_first,i_last
            self%wc(i)     = tab%wc(i)
            self%nextra(i) = tab%nextra(i)
            self%first(i)  = self%npose + 1
            self%npose     = self%npose + tab%nextra(i)
        enddo
        if( self%npose > size(self%w) ) THROW_HARD('more extras than the layout holds; insert_poses_setup_range')
    end subroutine insert_poses_setup_range

    !> whether particle iptcl has an entry
    pure logical function insert_poses_has( self, iptcl )
        class(prob_insert_poses), intent(in) :: self
        integer,                  intent(in) :: iptcl
        insert_poses_has = .false.
        if( .not. allocated(self%loc) ) return
        if( iptcl < 1 .or. iptcl > size(self%loc) ) return
        insert_poses_has = self%loc(iptcl) > 0
    end function insert_poses_has

    subroutine insert_poses_kill( self )
        class(prob_insert_poses), intent(inout) :: self
        if( allocated(self%loc)    ) deallocate(self%loc)
        if( allocated(self%wc)     ) deallocate(self%wc)
        if( allocated(self%nextra) ) deallocate(self%nextra)
        if( allocated(self%first)  ) deallocate(self%first)
        if( allocated(self%euler)  ) deallocate(self%euler)
        if( allocated(self%shift)  ) deallocate(self%shift)
        if( allocated(self%w)      ) deallocate(self%w)
        self%nptcls = 0
        self%npose  = 0
    end subroutine insert_poses_kill

    !> One draw from the posterior over a table row at temperature temp (the tables' assignment): p_r proportional to
    !! exp(-temp (dist_r - dist_min)) over the valid distances (finite, below the invalid marker), zero
    !! elsewhere. which is the drawn index and dist its distance; which = 0 when no distance is valid.
    !! temp = 0 draws uniformly over the valid distances; a huge temp returns the argmin when the minimum
    !! is unique and one of the equal minima with equal probability otherwise (a flat row is a uniform draw
    !! at any temperature: the posterior, not the balanced rule's lowest-index convention). w is a work
    !! array of size >= n; u is the draw's unit variate in [0,1), the caller's keyed draw (rnd_keyed), so
    !! the selection depends on the row and the key alone.
    pure subroutine draw_posterior_row( n, dists, temp, w, u, which, dist )
        integer,  intent(in)    :: n
        real,     intent(in)    :: dists(n), temp
        real,     intent(inout) :: w(:)
        real(dp), intent(in)    :: u
        integer,  intent(out)   :: which
        real,     intent(out)   :: dist
        real    :: wsum, tgt, prefix(n), dmin
        integer :: r, imin
        which   = 0
        dist    = huge(dist)
        imin    = 0
        dmin    = huge(dmin)
        do r = 1,n
            if( ieee_is_finite(dists(r)) .and. dists(r) < PFTC_DIST_VALID_BELOW )then
                if( dists(r) < dmin )then
                    dmin = dists(r)
                    imin = r
                endif
            endif
        enddo
        if( imin == 0 ) return
        ! the mode's weight is exp(0) = 1 whatever temp, so wsum >= 1
        call posterior_weights(n, dists, temp, dmin, PFTC_DIST_VALID_BELOW, w(1:n))
        ! The GPU tail's policy: float32 weights, compensated total/prefixes, and a float32 variate.
        wsum = sum_compensated(w(1:n))
        tgt = real(u) * wsum
        call cumsum_compensated(w(1:n), prefix)
        do r = 1,n
            if( w(r) <= 0. ) cycle
            if( prefix(r) >= tgt )then
                which = r
                exit
            endif
        enddo
        if( which == 0 ) which = imin ! rounding at the top of the cumulative sum
        dist = dists(which)
    end subroutine draw_posterior_row

    !> The posterior weights exp(-temp (d_r - dmin)) of a row's valid distances (finite, below invalid) in single
    !! precision (exp_neg_array): an argument from 80 on and an invalid distance weigh exactly 0. Clamping the
    !! difference at 80/temp before the product keeps it from overflowing (no exception at any temperature)
    pure subroutine posterior_weights( n, dists, temp, dmin, invalid, w )
        integer, intent(in)  :: n
        real,    intent(in)  :: dists(n), temp, dmin, invalid
        real,    intent(out) :: w(n)
        real    :: arg(n), tpos, lim, dd
        logical :: lvalid, lcut
        integer :: r
        tpos = max(0., temp)
        lim  = huge(lim)
        if( tpos > 0. ) lim = real(min(real(EXP_NEG_XCUT,dp) / real(tpos,dp), real(huge(lim),dp)))
        do r = 1,n
            lvalid = ieee_is_finite(dists(r)) .and. dists(r) < invalid
            dd     = merge(dists(r) - dmin, 0., lvalid)
            lcut   = dd > lim .or. .not. lvalid
            dd     = merge(lim, dd, dd > lim)
            arg(r) = merge(EXP_NEG_XCUT, tpos * dd, lcut)
        enddo
        call exp_neg_array(n, arg, w)
    end subroutine posterior_weights

    !> The k-point quadrature of one in-plane row's posterior p_r proportional to exp(-temp (dist_r - dist_min)) over
    !! the valid distances (those draw_posterior_row takes): the rotations holding the points u_j = (j - 1 + v) / k
    !! of the cumulative mass, j = 1..k, v the quadrature's phase in [0,1), each point at weight 1/k, the points in
    !! one rotation merged into one entry (nent entries in ascending rotation, weights summing to 1). A flat row gives
    !! k rotations at equally spaced ranks and the phase v, snapped to the rotation grid: equally spaced angles
    !! exactly only when k divides the number of rotations (for a phase that is not a tie), otherwise with a
    !! residual on the harmonics of up to about m 2 pi / n. A row with its mass in one rotation gives one entry. No
    !! random number is drawn: the caller's keyed variate is v. neff is exp(entropy) of the row; nent = 0 when no
    !! distance is valid; lnz (ln of the partition sum) and dmin (the minimum) give the row's in-plane marginal, post
    !! the row's posterior p_r over the rotations (zero where no mass)
    subroutine inpl_quadrature( n, dists, temp, k, v, nent, inds, w, neff, lnz, dmin, post )
        integer,            intent(in)  :: n, k
        real,               intent(in)  :: dists(n), temp
        real(dp),           intent(in)  :: v
        integer,            intent(out) :: nent, inds(k)
        real,               intent(out) :: w(k), neff
        real(dp), optional, intent(out) :: lnz
        real,     optional, intent(out) :: dmin
        real,     optional, intent(out) :: post(n)
        real(dp) :: wsum, csum, tgt, p, h
        real     :: dmin_row, wr(n)
        integer  :: cnt(k), r, j, imin, rlast
        nent = 0
        inds = 0
        w    = 0.
        neff = 0.
        cnt  = 0
        if( present(lnz)  ) lnz  = 0.d0
        if( present(dmin) ) dmin = 0.
        if( present(post) ) post = 0.
        imin     = 0
        dmin_row = huge(dmin_row)
        do r = 1,n
            if( ieee_is_finite(dists(r)) .and. dists(r) < PFTC_DIST_VALID_BELOW )then
                if( dists(r) < dmin_row )then
                    dmin_row = dists(r)
                    imin     = r
                endif
            endif
        enddo
        if( imin == 0 ) return
        call posterior_weights(n, dists, temp, dmin_row, PFTC_DIST_VALID_BELOW, wr)
        wsum  = 0.d0
        rlast = imin
        do r = 1,n
            if( wr(r) > 0. )then
                wsum  = wsum + real(wr(r),dp)
                rlast = r
            endif
        enddo
        h = 0.d0
        do r = 1,n
            if( wr(r) > 0. )then
                p = real(wr(r),dp) / wsum
                h = h - p * log(p)
            endif
        enddo
        neff  = real(exp(h))
        csum  = 0.d0
        j     = 1
        do r = 1,n
            if( wr(r) <= 0. ) cycle
            csum = csum + real(wr(r),dp)
            do while( j <= k )
                tgt = (real(j - 1,dp) + v) / real(k,dp) * wsum
                if( csum < tgt ) exit
                call quad_add_point(k, r, nent, inds, cnt)
                j = j + 1
            enddo
            if( j > k ) exit
        enddo
        ! rounding at the top of the cumulative sum: the points left lie in the last rotation holding mass
        do while( j <= k )
            call quad_add_point(k, rlast, nent, inds, cnt)
            j = j + 1
        enddo
        w(1:nent) = real(cnt(1:nent)) / real(k)
        if( present(lnz)  ) lnz  = log(wsum)
        if( present(dmin) ) dmin = dmin_row
        if( present(post) )then
            do r = 1,n
                if( wr(r) > 0. ) post(r) = real(real(wr(r),dp) / wsum)
            enddo
        endif
    end subroutine inpl_quadrature

    !> The view weights m of one particle's npose poses (the committed pose first), their in-plane marginals:
    !! log m_k = lnz_k - temp dmin_k - pen_k, normalised; an extra under wmin is dropped and the rest renormalised, the
    !! committed pose is always kept (all extras under wmin with the committed pose underflowed: none is dropped)
    pure subroutine inpl_view_weights( npose, lnz, dmin, temp, pen, wmin, m )
        integer,  intent(in)  :: npose
        real(dp), intent(in)  :: lnz(npose), pen(npose)
        real,     intent(in)  :: dmin(npose), temp, wmin
        real,     intent(out) :: m(npose)
        real(dp) :: lm(npose), mk(npose)
        integer  :: k
        lm = lnz - real(temp,dp) * real(dmin,dp) - pen
        mk = exp(lm - maxval(lm))
        mk = mk / sum(mk)
        lm = mk
        do k = 2,npose
            if( mk(k) < real(wmin,dp) ) mk(k) = 0.d0
        enddo
        if( .not. (sum(mk) > 0.d0) ) mk = lm
        m = real(mk / sum(mk))
    end subroutine inpl_view_weights

    !> the loss whose tempered weight is a row entry's in-plane marginal: exp(-temp d) = exp(lnz - temp dmin); the
    !! minimum itself without a temperature (the argmin's rule)
    elemental real function marginal_dist( lnz, dmin, temp ) result( d )
        real(dp), intent(in) :: lnz
        real,     intent(in) :: dmin, temp
        d = dmin
        if( temp > 0. ) d = real(real(dmin,dp) - lnz / real(temp,dp))
    end function marginal_dist

    !> one more quadrature point in rotation r, merged into the last entry when that holds r
    pure subroutine quad_add_point( k, r, nent, inds, cnt )
        integer, intent(in)    :: k, r
        integer, intent(inout) :: nent, inds(k), cnt(k)
        if( nent > 0 )then
            if( inds(nent) == r )then
                cnt(nent) = cnt(nent) + 1
                return
            endif
        endif
        nent       = nent + 1
        inds(nent) = r
        cnt(nent)  = 1
    end subroutine quad_add_point

    ! ---- the in-plane insertion of a 2D batch --------------------------------------------------------------------

    subroutine inpl_insert_new( self, kmax, nslots )
        class(prob_insert_inpl), intent(inout) :: self
        integer,                 intent(in)    :: kmax, nslots
        call self%kill
        if( kmax < 2 .or. nslots < 1 ) THROW_HARD('invalid layout; prob_insert_inpl%new')
        self%kmax   = kmax
        self%nslots = nslots
        allocate(self%nent(nslots), self%status(nslots), source=0)
        allocate(self%e3(kmax,nslots), self%w(kmax,nslots), source=0.)
        allocate(self%neff(nslots), source=0.)
    end subroutine inpl_insert_new

    !> every slot back to the committed pose alone; the counters keep their sums
    subroutine inpl_insert_begin_batch( self )
        class(prob_insert_inpl), intent(inout) :: self
        self%nent   = 0
        self%status = 0
        self%neff   = 0.
    end subroutine inpl_insert_begin_batch

    !> slot's particle enters the sums at n >= 1 angles e3 (degrees) with weights w; its row's exp(entropy) is neff.
    !! One entry is a quadrature collapsed onto a rotation other than the committed one: it is counted as collapsed
    subroutine inpl_insert_set_spread( self, slot, n, e3, w, neff )
        class(prob_insert_inpl), intent(inout) :: self
        integer,                 intent(in)    :: slot, n
        real,                    intent(in)    :: e3(n), w(n), neff
        if( slot < 1 .or. slot > self%nslots .or. n < 1 .or. n > self%kmax ) THROW_HARD('invalid slot; prob_insert_inpl%set_spread')
        self%nent(slot)     = n
        self%e3(1:n,slot)   = e3
        self%w(1:n,slot)    = w
        self%neff(slot)     = neff
        self%status(slot)   = 1
        if( n == 1 ) self%status(slot) = 2
    end subroutine inpl_insert_set_spread

    !> slot's particle has a row whose quadrature collapsed onto the committed rotation: it enters at the committed
    !! pose, weight 1
    subroutine inpl_insert_set_single( self, slot, neff )
        class(prob_insert_inpl), intent(inout) :: self
        integer,                 intent(in)    :: slot
        real,                    intent(in)    :: neff
        if( slot < 1 .or. slot > self%nslots ) THROW_HARD('invalid slot; prob_insert_inpl%set_single')
        self%nent(slot)   = 0
        self%neff(slot)   = neff
        self%status(slot) = 2
    end subroutine inpl_insert_set_single

    !> adds the first nused slots of the batch to the counters
    subroutine inpl_insert_end_batch( self, nused )
        class(prob_insert_inpl), intent(inout) :: self
        integer,                 intent(in)    :: nused
        integer :: i
        do i = 1,min(nused,self%nslots)
            select case(self%status(i))
                case(1)
                    self%n_rows   = self%n_rows + 1_int64
                    self%n_pose   = self%n_pose + int(self%nent(i),int64)
                    self%neff_sum = self%neff_sum + real(self%neff(i),dp)
                case(2)
                    self%n_rows   = self%n_rows + 1_int64
                    self%n_pose   = self%n_pose + 1_int64
                    self%n_single = self%n_single + 1_int64
                    self%neff_sum = self%neff_sum + real(self%neff(i),dp)
            end select
        enddo
    end subroutine inpl_insert_end_batch

    !> the batch's entries for the class sums: per slot the number of entries (0: the committed pose alone) and the
    !! entries' angles and weights; the pointers stay valid until the next new or kill
    subroutine inpl_insert_get_view( self, nent, e3, w )
        class(prob_insert_inpl), target,  intent(inout) :: self
        integer,                 pointer, intent(out)   :: nent(:)
        real,                    pointer, intent(out)   :: e3(:,:), w(:,:)
        nent => self%nent
        e3   => self%e3
        w    => self%w
    end subroutine inpl_insert_get_view

    subroutine inpl_insert_get_counts( self, nrows, npose, nsingle, neff_sum )
        class(prob_insert_inpl), intent(in)  :: self
        integer(int64),          intent(out) :: nrows, npose, nsingle
        real(dp),                intent(out) :: neff_sum
        nrows    = self%n_rows
        npose    = self%n_pose
        nsingle  = self%n_single
        neff_sum = self%neff_sum
    end subroutine inpl_insert_get_counts

    subroutine inpl_insert_kill( self )
        class(prob_insert_inpl), intent(inout) :: self
        if( allocated(self%nent)   ) deallocate(self%nent)
        if( allocated(self%status) ) deallocate(self%status)
        if( allocated(self%e3)     ) deallocate(self%e3)
        if( allocated(self%w)      ) deallocate(self%w)
        if( allocated(self%neff)   ) deallocate(self%neff)
        self%kmax     = 1
        self%nslots   = 0
        self%n_rows   = 0_int64
        self%n_pose   = 0_int64
        self%n_single = 0_int64
        self%neff_sum = 0.d0
    end subroutine inpl_insert_kill

    !> the in-plane insertion report from counts
    subroutine inpl_report_counts( nrows, npose, nsingle, kmax, mmax )
        integer(int64), intent(in) :: nrows, npose, nsingle
        integer,        intent(in) :: kmax, mmax
        if( nrows < 1_int64 ) return
        write(logfhandle,'(A)') log_item('IN-PLANE ANGLES', inpl_text(real(npose) / real(nrows), &
            &100. * real(nsingle) / real(nrows), kmax, mmax))
        call flush(logfhandle)
    end subroutine inpl_report_counts

    !> the in-plane line's text: angles per particle, the share of particles with one angle, and whether the
    !! budget of kmax points exceeds the highest angular harmonic mmax the band resolves at the rim
    function inpl_text( nangles, pct_one, kmax, mmax ) result( str )
        real,    intent(in) :: nangles, pct_one
        integer, intent(in) :: kmax, mmax
        character(len=:), allocatable :: str
        str = fmt_dec(nangles, 2)//' per particle ('//fmt_dec(pct_one, 0)//'% of particles one angle); budget '//&
            &int2str(kmax)//' points, '
        if( mmax < kmax )then
            str = str//'covers the '//int2str(mmax)//' the band resolves'
        else
            str = str//'short of the '//int2str(mmax)//' the band resolves'
        endif
    end function inpl_text

    ! ---- the weighted insertion's cone ------------------------------------------------------------------------

    !> per state the resolution res(s) (FSC 0.5, Angstrom) the rim displacement is bounded by, for a particle of
    !! mask diameter diam whose stored shifts are in pixels of smpd; a state with res <= 0 has no cone, and without
    !! a diameter or a sampling distance no state has
    subroutine insert_cone_new( self, res, diam, smpd )
        class(prob_insert_cone), intent(inout) :: self
        real,                    intent(in)    :: res(:), diam, smpd
        call self%kill
        allocate(self%res(size(res)), source=res)
        if( diam > 0. .and. smpd > 0. )then
            self%diam = diam
            self%smpd = smpd
        else
            self%res = -1.
        endif
    end subroutine insert_cone_new

    !> the geometry of the test, as rotation matrices: the directions' (eulspace, in-plane angle zero), the rotation
    !! grid's (the in-plane index i is the Euler angle 360 - (i - 1) 360 / nrots, as the committed pose is converted)
    !! and the point group's
    subroutine insert_cone_set_space( self, eulspace, se, nrots )
        class(prob_insert_cone), intent(inout) :: self
        class(oris),             intent(in)    :: eulspace
        class(sym),              intent(in)    :: se
        integer,                 intent(in)    :: nrots
        real    :: e(3)
        integer :: i
        if( allocated(self%dmat) ) deallocate(self%dmat)
        if( allocated(self%rz)   ) deallocate(self%rz)
        if( allocated(self%rsym) ) deallocate(self%rsym)
        self%nspace = eulspace%get_noris()
        self%nrots  = nrots
        self%nsym   = se%get_nsym()
        allocate(self%dmat(3,3,max(1,self%nspace)), self%rz(3,3,max(1,self%nrots)), self%rsym(3,3,max(1,self%nsym)), source=0.)
        do i = 1,self%nspace
            e    = eulspace%get_euler(i)
            e(3) = 0.
            self%dmat(:,:,i) = euler2m(e)
        enddo
        do i = 1,self%nrots
            self%rz(:,:,i) = euler2m([0., 0., 360. - real(i - 1) * 360. / real(self%nrots)])
        enddo
        do i = 1,self%nsym
            call se%get_sym_rmat(i, self%rsym(:,:,i))
        enddo
    end subroutine insert_cone_set_space

    !> whether any state has a cone
    pure logical function insert_cone_is_open( self )
        class(prob_insert_cone), intent(in) :: self
        insert_cone_is_open = .false.
        if( allocated(self%res) ) insert_cone_is_open = any(self%res > 0.)
    end function insert_cone_is_open

    pure logical function insert_cone_has_space( self )
        class(prob_insert_cone), intent(in) :: self
        insert_cone_has_space = self%nspace > 0 .and. self%nrots > 0 .and. self%nsym > 0
    end function insert_cone_has_space

    !> the half-angle of state istate's cone at equal shifts, degrees (the rotation whose displacement over the
    !! mask's radius is the resolution, capped at the half-turn; below zero: no cone)
    pure real function insert_cone_get_angle( self, istate )
        class(prob_insert_cone), intent(in) :: self
        integer,                 intent(in) :: istate
        insert_cone_get_angle = -1.
        if( .not. allocated(self%res) ) return
        if( istate < 1 .or. istate > size(self%res) ) return
        if( .not. (self%res(istate) > 0.) ) return
        insert_cone_get_angle = rad2deg(min(2. * self%res(istate) / self%diam, PI))
    end function insert_cone_get_angle

    !> whether the pose (direction proj_r, in-plane index inpl_r, stored-frame shift sh_r) lies within state istate's
    !! cone of the committed pose (proj_c, inpl_c, sh_c): the angle of the rotation between the two poses, the
    !! smallest over the point group's equivalents of the candidate (R_r R_g, as the group is applied to a pose),
    !! times the mask's radius, plus the distance between the shifts, at most the resolution. A rotation by alpha
    !! moves a point at the rim by at most 2 r sin(alpha/2) <= r alpha, a shift moves every point by its length
    logical function insert_cone_within( self, istate, proj_c, inpl_c, sh_c, proj_r, inpl_r, sh_r ) result( l_in )
        class(prob_insert_cone), intent(in) :: self
        integer,                 intent(in) :: istate, proj_c, inpl_c, proj_r, inpl_r
        real,                    intent(in) :: sh_c(2), sh_r(2)
        real :: rc(3,3), rr(3,3)
        l_in = .false.
        if( .not. self%has_space() ) return
        if( istate < 1 .or. istate > size(self%res) ) return
        if( .not. (self%res(istate) > 0.) ) return
        if( proj_c < 1 .or. proj_c > self%nspace .or. proj_r < 1 .or. proj_r > self%nspace ) return
        if( inpl_c < 1 .or. inpl_c > self%nrots  .or. inpl_r < 1 .or. inpl_r > self%nrots  ) return
        rc   = matmul(self%rz(:,:,inpl_c), self%dmat(:,:,proj_c))
        rr   = matmul(self%rz(:,:,inpl_r), self%dmat(:,:,proj_r))
        l_in = self%within_poses(istate, rc, sh_c, rr, sh_r)
    end function insert_cone_within

    !> insert_cone_within for two poses as rotation matrices (the view solves' poses, off the grid) and stored shifts:
    !! whether pose r lies within state istate's cone of pose c
    pure logical function insert_cone_within_poses( self, istate, rc, sh_c, rr, sh_r ) result( l_in )
        class(prob_insert_cone), intent(in) :: self
        integer,                 intent(in) :: istate
        real,                    intent(in) :: rc(3,3), sh_c(2), rr(3,3), sh_r(2)
        real    :: m(3,3), ds, trmax, tr, alpha
        integer :: g
        l_in = .false.
        if( .not. self%has_space() ) return
        if( istate < 1 .or. istate > size(self%res) ) return
        if( .not. (self%res(istate) > 0.) ) return
        ds = self%smpd * hypot(sh_r(1) - sh_c(1), sh_r(2) - sh_c(2))
        if( ds > self%res(istate) ) return
        m     = matmul(transpose(rc), rr)
        trmax = -huge(trmax)
        do g = 1,self%nsym
            ! the trace of R_g M: the cosine of the angle between the committed pose and the candidate's equivalent
            tr    = sum(self%rsym(:,:,g) * transpose(m))
            trmax = max(trmax, tr)
        enddo
        alpha = acos(max(-1., min(1., 0.5 * (trmax - 1.))))
        l_in  = 0.5 * self%diam * alpha + ds <= self%res(istate)
    end function insert_cone_within_poses

    subroutine insert_cone_kill( self )
        class(prob_insert_cone), intent(inout) :: self
        if( allocated(self%res)  ) deallocate(self%res)
        if( allocated(self%dmat) ) deallocate(self%dmat)
        if( allocated(self%rz)   ) deallocate(self%rz)
        if( allocated(self%rsym) ) deallocate(self%rsym)
        self%diam   = 0.
        self%smpd   = 0.
        self%nspace = 0
        self%nrots  = 0
        self%nsym   = 0
    end subroutine insert_cone_kill

    !> The basins of one particle's view-refined poses (cont_view, topk > 1):
    !! pose 0 the committed one, poses 1..n its refined extras (rotation matrices, stored shifts, scores exp(-loss),
    !! validity), linked when within the same state's cone of one another (single linkage: the map resolves them alike),
    !! each basin weighted by the posterior at temperature temp over the losses with its members' weights added; a basin
    !! other than the committed pose's below the share wmin is dropped and the rest renormalised. On return basin(0:n)
    !! each pose's basin (0: invalid or dropped), nbasins, best(0:n) whether the pose is its basin's best (the highest
    !! score; the committed basin's best may be an extra) and w(0:n) the basin's weight on its best, 0 elsewhere. An
    !! invalid committed pose gives no basin
    pure subroutine merge_view_basins( cone, states, temp, n, rmats, shifts, scores, valid, wmin, basin, nbasins, w, best )
        class(prob_insert_cone), intent(in)  :: cone
        integer,                 intent(in)  :: n, states(0:n)
        real,                    intent(in)  :: temp, rmats(3,3,0:n), shifts(2,0:n), scores(0:n), wmin
        logical,                 intent(in)  :: valid(0:n)
        integer,                 intent(out) :: basin(0:n), nbasins
        real,                    intent(out) :: w(0:n)
        logical,                 intent(out) :: best(0:n)
        real(dp) :: u(0:n), wb(1:n+1), tot, arg
        real     :: loss(0:n), lmin
        integer  :: label(0:n), i, j, k, li, lj, m, b
        logical  :: changed
        basin   = 0
        nbasins = 0
        w       = 0.
        best    = .false.
        if( .not. valid(0) ) return
        ! single linkage: a pose takes the lowest label of any pose within the cone of it, until nothing moves
        label = -1
        do i = 0,n
            if( valid(i) ) label(i) = i
        enddo
        changed = .true.
        do while( changed )
            changed = .false.
            do i = 0,n
                if( label(i) < 0 ) cycle
                do j = 0,n
                    if( label(j) < 0 ) cycle
                    if( label(j) == label(i) ) cycle
                    if( states(i) /= states(j) ) cycle
                    if( .not. cone%within_poses(states(i), rmats(:,:,j), shifts(:,j), rmats(:,:,i), shifts(:,i)) ) cycle
                    li = label(i)
                    lj = label(j)
                    m  = min(li, lj)
                    do k = 0,n
                        if( label(k) == li .or. label(k) == lj ) label(k) = m
                    enddo
                    changed = .true.
                enddo
            enddo
        enddo
        ! the basins in order of their lowest member: the committed pose's is 1
        do i = 0,n
            if( label(i) < 0 ) cycle
            if( basin(i) > 0 ) cycle
            nbasins = nbasins + 1
            do k = i,n
                if( label(k) == label(i) ) basin(k) = nbasins
            enddo
        enddo
        ! the posterior over the losses at the particle's temperature, the members' weights added per basin
        lmin = huge(lmin)
        do i = 0,n
            if( basin(i) == 0 ) cycle
            loss(i) = -log(max(scores(i), 1.e-30))
            lmin    = min(lmin, loss(i))
        enddo
        u  = 0.d0
        wb = 0.d0
        do i = 0,n
            if( basin(i) == 0 ) cycle
            arg = real(max(0.,temp),dp) * real(loss(i) - lmin,dp)
            if( arg < real(EXP_NEG_XCUT,dp) ) u(i) = exp(-arg)
            wb(basin(i)) = wb(basin(i)) + u(i)
        enddo
        tot = sum(wb(1:nbasins))
        if( .not. (tot > 0.d0) )then
            ! no mass but the committed pose's basin: it alone
            do i = 0,n
                if( basin(i) /= 1 ) basin(i) = 0
            enddo
            nbasins = 1
            wb      = 0.d0
            wb(1)   = 1.d0
        else
            wb(1:nbasins) = wb(1:nbasins) / tot
            ! basins below the minimum share dropped (never the committed pose's), the rest renormalised
            do b = 2,nbasins
                if( wb(b) < real(wmin,dp) )then
                    do i = 0,n
                        if( basin(i) == b ) basin(i) = 0
                    enddo
                    wb(b) = 0.d0
                endif
            enddo
            tot = sum(wb(1:nbasins))
            wb(1:nbasins) = wb(1:nbasins) / tot
        endif
        ! each surviving basin's best member carries its weight; dropped basins are renumbered away
        k = 0
        do b = 1,nbasins
            if( .not. any(basin == b) ) cycle
            k = k + 1
            m = -1
            do i = 0,n
                if( basin(i) /= b ) cycle
                basin(i) = k
                if( m < 0 )then
                    m = i
                else if( scores(i) > scores(m) )then
                    m = i
                endif
            enddo
            best(m) = .true.
            w(m)    = real(wb(b))
        enddo
        nbasins = k
    end subroutine merge_view_basins

    !> Draw among all states, then weight the retained representatives within the drawn state.
    !! Inputs are evaluated members grouped by state. kept(1) is the drawn basin's best member.
    pure subroutine draw_view_basins( cone, states, rmats, shifts, scores, temp, beta, u, kmax, wmin, extras, &
        &kept, weights, nk, nelig, nb, mode_hit, draw_losses, phys_losses )
        class(prob_insert_cone), intent(in)  :: cone
        integer,                 intent(in)  :: states(:), kmax
        real,                    intent(in)  :: rmats(:,:,:), shifts(:,:), scores(:), temp, beta, wmin
        real(dp),                intent(in)  :: u
        logical,                 intent(in)  :: extras
        integer,                 intent(out) :: kept(:), nk, nelig, nb
        real,                    intent(out) :: weights(:), draw_losses(:)
        real, optional,          intent(out) :: phys_losses(:)
        logical,                 intent(out) :: mode_hit
        integer :: basin(size(states)), reps(size(states)), idx(size(states)), which, drawn, n, lo, hi, nphys, j
        real    :: w(size(states)), losses(size(states)), dist, draw_temp
        logical :: valid(size(states)), best(size(states)), eligible(size(states))
        n = size(states)
        if( n == 0 )then
            nk = 0
            nelig = 0
            nb = 0
            mode_hit = .false.
            return
        endif
        valid = .true.
        draw_temp = real(min(real(huge(temp),dp), real(beta,dp)*real(temp,dp)))
        call merge_view_basins(cone, states, draw_temp, n-1, rmats, shifts, scores, valid, 0., basin, nb, w, best)
        reps(1:nb) = pack([(j,j=1,n)],best)
        draw_losses(1:nb) = -log(max(w(reps(1:nb)), 1.e-30))
        call draw_posterior_row(nb, draw_losses(1:nb), 1., w, u, which, dist)
        mode_hit = which == minloc(draw_losses(1:nb),dim=1)
        drawn = reps(which)
        if( present(phys_losses) )then
            phys_losses(1:nb) = draw_losses(1:nb)
            if( beta /= 1. )then
                call merge_view_basins(cone, states, temp, n-1, rmats, shifts, scores, valid, 0., basin, nphys, w, best)
                phys_losses(1:nb) = -log(max(w(reps(1:nb)),1.e-30))
            endif
        endif
        ! Rebase within the state so even a weak state drawn at high tempering has well-scaled physical weights.
        lo = findloc(states,states(drawn),dim=1)
        hi = findloc(states,states(drawn),dim=1,back=.true.)
        call merge_view_basins(cone, states(lo:hi), temp, hi-lo, rmats(:,:,lo:hi), shifts(:,lo:hi), scores(lo:hi), &
            &valid(lo:hi), 0., basin(lo:hi), nphys, w(lo:hi), best(lo:hi))
        reps(1:nphys) = pack([(j,j=lo,hi)],best(lo:hi))
        losses(1:nphys) = -log(max(w(reps(1:nphys)),1.e-30))
        which = findloc(reps(1:nphys),drawn,dim=1)
        eligible(1:nphys) = extras
        eligible(which) = .true.
        call top_posterior_extras(nphys, losses(1:nphys), 1., eligible(1:nphys), which, kmax, wmin, nk, idx, weights, nelig)
        kept(1:nk) = reps(idx(1:nk))
    end subroutine draw_view_basins

    !> The extra poses of the weighted insertion (topk > 1): the kmax - 1 eligible entries of a row (mask: the refined
    !! ones within the cone) of highest posterior p_r proportional to exp(-temp (dist_r - dist_min)), other than the
    !! committed entry ifirst, with the weights that posterior renormalised over the committed entry and the extras
    !! (the committed entry's weight is its own share, whatever its rank). temp is the particle's own temperature,
    !! untempered: the committed pose is the search's draw from the tempered row, hot so that the search explores;
    !! the map is weighted by what the data say of each pose, so the reconstruction carries the data's pose
    !! uncertainty and not the search's. An extra whose weight falls below wmin is dropped (the rest renormalised
    !! again), so no pose enters the reconstruction with less than that share of its particle; the committed entry
    !! is always kept, so kmax = 1 keeps it alone at weight 1. The selection is deterministic (the top entries, no
    !! draw), so topk touches no random stream. On return nkept entries, the committed first and the extras in
    !! descending weight, with their row indices inds and weights w summing to 1, and nelig the eligible entries
    !! with a valid distance other than the committed one: the cone's occupancy, which above kmax - 1 the cap cuts
    pure subroutine top_posterior_extras( n, dists, temp, mask, ifirst, kmax, wmin, nkept, inds, w, nelig )
        integer, intent(in)  :: n, ifirst, kmax
        real,    intent(in)  :: dists(n), temp, wmin
        logical, intent(in)  :: mask(n)
        integer, intent(out) :: nkept, inds(:), nelig
        real,    intent(out) :: w(:)
        real(dp) :: arg, tot
        real     :: dmin, wr
        integer  :: r, k, m, nsel
        nkept   = 1
        inds(1) = ifirst
        w(1)    = 1.
        nelig   = 0
        dmin    = huge(dmin)
        ! the local normaliser over the committed entry and the eligible ones: an excluded row never changes their weights
        do r = 1,n
            if( r /= ifirst .and. .not. mask(r) ) cycle
            if( ieee_is_finite(dists(r)) .and. dists(r) < PFTC_DIST_VALID_BELOW ) dmin = min(dmin, dists(r))
        enddo
        if( dmin >= PFTC_DIST_VALID_BELOW ) return
        do r = 1,n
            if( r == ifirst .or. .not. mask(r) ) cycle
            if( ieee_is_finite(dists(r)) .and. dists(r) < PFTC_DIST_VALID_BELOW ) nelig = nelig + 1
        enddo
        if( kmax <= 1 .or. nelig < 1 ) return
        ! the unnormalised posterior of the committed entry
        w(1) = 0.
        if( ieee_is_finite(dists(ifirst)) .and. dists(ifirst) < PFTC_DIST_VALID_BELOW )then
            arg = real(max(0.,temp),dp) * real(dists(ifirst) - dmin,dp)
            if( arg < real(EXP_NEG_XCUT,dp) ) w(1) = real(exp(-arg))
        endif
        ! the kmax - 1 eligible entries of highest weight, kept in descending order in inds(2:) and w(2:); weights
        ! below exp(-80) are zero (not exp'd: a single-precision underflow would flag) and never selected; on a tie
        ! the earlier entry stays
        nsel = 0
        do r = 1,n
            if( r == ifirst .or. .not. mask(r) ) cycle
            if( .not. (ieee_is_finite(dists(r)) .and. dists(r) < PFTC_DIST_VALID_BELOW) ) cycle
            arg = real(max(0.,temp),dp) * real(dists(r) - dmin,dp)
            if( .not. (arg < real(EXP_NEG_XCUT,dp)) ) cycle
            wr = real(exp(-arg))
            if( nsel == kmax - 1 )then
                if( .not. (wr > w(nsel + 1)) ) cycle
                k = nsel + 1
            else
                nsel = nsel + 1
                k    = nsel + 1
            endif
            inds(k) = r
            w(k)    = wr
            do while( k > 2 )
                if( .not. (w(k) > w(k - 1)) ) exit
                m         = inds(k - 1)
                inds(k-1) = inds(k)
                inds(k)   = m
                wr        = w(k - 1)
                w(k-1)    = w(k)
                w(k)      = wr
                k         = k - 1
            enddo
        enddo
        nkept = 1 + nsel
        ! the weights over the kept set; extras below wmin dropped (the tail of the descending order), the committed
        ! entry kept whatever its share
        tot = sum(real(w(1:nkept),dp))
        if( .not. (tot > 0.d0) )then
            nkept = 1
            w(1)  = 1.
            return
        endif
        w(1:nkept) = real(real(w(1:nkept),dp) / tot)
        m = 1
        do k = 2,nkept
            if( w(k) < wmin ) exit
            m = k
        enddo
        nkept = m
        tot   = sum(real(w(1:nkept),dp))
        w(1:nkept) = real(real(w(1:nkept),dp) / tot)
    end subroutine top_posterior_extras

    !> the temperature a row is weighted at: the particle's own, or, without one from the fill, a huge one so that
    !! only the row's minimum carries weight (the argmin: the particle has no scale)
    pure real function temperature_or_argmin( temp ) result( t )
        real, intent(in) :: temp
        t = merge(temp, huge(temp), temp > 0.)
    end function temperature_or_argmin

    !> The posterior over one table row at temperature temp: p_r proportional to exp(-temp (dist_r - dist_min))
    !! over the valid distances (finite and below the invalid marker, as ref_assign counts them), zero
    !! elsewhere. On return w holds the posterior sorted ascending with the references in inds (both of
    !! size >= n; the mass sits at the top), imin the mode, pmax its mass, neff the effective number of
    !! references exp(entropy), k99 the number of references holding 99% of the mass, nvalid the number of
    !! valid distances. No valid distance: every output zero. temp = 0 gives the uniform posterior.
    subroutine posterior_row_stats( n, dists, temp, w, inds, imin, pmax, neff, k99, nvalid )
        integer, intent(in)    :: n
        real,    intent(in)    :: dists(n), temp
        real,    intent(inout) :: w(:)
        integer, intent(inout) :: inds(:)
        integer, intent(out)   :: imin, k99, nvalid
        real,    intent(out)   :: pmax, neff
        real(dp) :: z, h, csum
        real     :: dmin, arg
        integer  :: i
        imin   = 0
        nvalid = 0
        pmax   = 0.
        neff   = 0.
        k99    = 0
        w(1:n) = 0.
        do i = 1,n
            inds(i) = i
        end do
        dmin = huge(dmin)
        do i = 1,n
            if( ieee_is_finite(dists(i)) .and. dists(i) < PFTC_DIST_VALID_BELOW )then
                nvalid = nvalid + 1
                if( dists(i) < dmin )then
                    dmin = dists(i)
                    imin = i
                endif
            endif
        end do
        if( nvalid == 0 ) return
        z = 0.d0
        do i = 1,n
            if( ieee_is_finite(dists(i)) .and. dists(i) < PFTC_DIST_VALID_BELOW )then
                arg = temp * (dists(i) - dmin)
                if( arg < 80. ) w(i) = exp(-arg)
                z = z + real(w(i),dp)
            endif
        end do
        w(1:n) = real(w(1:n) / z)
        h = 0.d0
        do i = 1,n
            if( w(i) > 0. ) h = h - real(w(i),dp) * log(real(w(i),dp))
        end do
        neff = real(exp(h))
        pmax = w(imin)
        call hpsort(w(1:n), inds(1:n))
        csum = 0.d0
        do i = n,1,-1
            csum = csum + real(w(i),dp)
            k99  = k99 + 1
            if( csum >= 0.99d0 ) exit
        end do
    end subroutine posterior_row_stats

    elemental function eulprob_dist_switch( corr, cc_objfun ) result(dist)
        real,    intent(in) :: corr
        integer, intent(in) :: cc_objfun
        real :: dist
        dist = corr
        select case(cc_objfun)
            case(OBJFUN_CC)
                if( corr < 0. )then
                    dist = 0.
                else
                    dist = corr
                endif
                dist = 1. - dist
            case(OBJFUN_EUCLID)
                if( corr < TINY )then
                    dist = huge(dist)
                else
                    dist = - log(corr)
                endif
        end select
    end function eulprob_dist_switch

    elemental function eulprob_corr_switch( dist, cc_objfun ) result(corr)
        real,    intent(in) :: dist
        integer, intent(in) :: cc_objfun
        real :: corr
        corr = dist
        select case(cc_objfun)
            case(OBJFUN_CC)
                corr = 1 - dist
            case(OBJFUN_EUCLID)
                corr = exp(-dist)
        end select
    end function eulprob_corr_switch

    function angle_sampling_1( pvec, athres_ub_in, prob_athres ) result( which )
        real, intent(in) :: pvec(:) !< probabilities
        real, intent(in) :: athres_ub_in
        real, intent(in) :: prob_athres
        real,    allocatable :: pvec_sorted(:)
        integer, allocatable :: sorted_inds(:)
        integer :: which, n
        n = size(pvec)
        allocate(pvec_sorted(n),sorted_inds(n))
        which = angle_sampling_2(pvec, pvec_sorted, sorted_inds, athres_ub_in, prob_athres)
    end function angle_sampling_1

    function angle_sampling_2( pvec, pvec_sorted, sorted_inds, athres_ub_in, prob_athres ) result( which )
        real,    intent(in)    :: pvec(:)        !< probabilities/distances, lower is better
        real,    intent(inout) :: pvec_sorted(:) !< work buffer, size >= size(pvec)
        integer, intent(inout) :: sorted_inds(:)
        real,    intent(in)    :: athres_ub_in
        real,    intent(in)    :: prob_athres
        integer :: which, n, num_lb, num_ub, i, pick
        real    :: athres_ub, athres_lb, sum_pvec, rnd
        n         = size(pvec)
        athres_ub = min(prob_athres, athres_ub_in)
        athres_lb = min(athres_ub / 10., 1.)
        num_ub    = min(n,max(1,int(athres_ub * real(n) / 180.)))
        num_lb    = 1 + floor(athres_lb / athres_ub * num_ub)
        pvec_sorted(1:num_ub) = pvec(1:num_ub)
        sorted_inds(1:num_ub) = (/(i,i=1,num_ub)/)
        do i = num_ub / 2, 1, -1
            call maxheap_sift_down(pvec_sorted, sorted_inds, i, num_ub)
        enddo
        do i = num_ub + 1, n
            if( pvec(i) < pvec_sorted(1) )then
                pvec_sorted(1) = pvec(i)
                sorted_inds(1) = i
                call maxheap_sift_down(pvec_sorted, sorted_inds, 1, num_ub)
            endif
        enddo
        call hpsort(pvec_sorted(1:num_ub), sorted_inds(1:num_ub))
        rnd      = ran3()
        sum_pvec = sum(pvec_sorted(1:num_ub))
        if( sum_pvec < TINY )then
            pick  = min(num_ub, 1 + floor(real(num_ub) * rnd))
            which = sorted_inds(pick)
        else
            pvec_sorted(1:num_ub) = pvec_sorted(1:num_ub) / sum_pvec
            if( rnd > sum(pvec_sorted(1:num_lb)) )then
                which = sorted_inds(1)
            else
                which = sorted_inds(num_ub)
            endif
        endif

    end function angle_sampling_2

    !> the bounded draw over distances already evaluated, dists(1:n): among the num_ub best (athres_ub of 180 degrees)
    !! the best or, with the probability of the num_lb best's share, the worst of them
    subroutine sample_bounded_dists( n, dists, athres_ub_in, prob_athres, dist, which, pvec_sorted, sorted_inds )
        integer, intent(in)    :: n
        real,    intent(in)    :: dists(:)
        real,    intent(in)    :: athres_ub_in, prob_athres
        real,    intent(out)   :: dist
        integer, intent(out)   :: which
        real,    intent(inout) :: pvec_sorted(:)
        integer, intent(inout) :: sorted_inds(:)
        integer :: num_lb, num_ub, pick
        real    :: athres_ub, athres_lb, sum_pvec, rnd
        athres_ub = min(prob_athres, athres_ub_in)
        athres_lb = min(athres_ub / 10., 1.)
        num_ub    = min(n,max(1,int(athres_ub * real(n) / 180.)))
        num_lb    = 1 + floor(athres_lb / athres_ub * num_ub)
        call select_lowest_dists(n, dists, num_ub, pvec_sorted, sorted_inds)
        rnd      = ran3()
        sum_pvec = sum(pvec_sorted(1:num_ub))
        if( sum_pvec < TINY )then
            pick  = min(num_ub, 1 + floor(real(num_ub) * rnd))
            which = sorted_inds(pick)
        else
            pvec_sorted(1:num_ub) = pvec_sorted(1:num_ub) / sum_pvec
            if( rnd > sum(pvec_sorted(1:num_lb)) )then
                which = sorted_inds(1)
            else
                which = sorted_inds(num_ub)
            endif
        endif
        dist = dists(which)
    end subroutine sample_bounded_dists

    !> the power draw over distances already evaluated, dists(1:n), with the caller's work buffer cdf (size >= nsample):
    !! a rank among the nsample best, the uniform draw raised to power biasing it toward the best
    subroutine sample_power_dists( n, dists, power, nsample, dist, corr, which, pvec_sorted, sorted_inds, cdf )
        integer, intent(in)    :: n, nsample
        real,    intent(in)    :: dists(:)
        real,    intent(in)    :: power
        real,    intent(out)   :: dist, corr
        integer, intent(out)   :: which
        real,    intent(inout) :: pvec_sorted(:)
        integer, intent(inout) :: sorted_inds(:)
        real,    intent(inout) :: cdf(:)
        real    :: rnd, csum
        integer :: num_ub, i, rank, pick
        num_ub = min(n,max(1,nsample))
        call select_lowest_dists(n, dists, num_ub, pvec_sorted, sorted_inds)
        do i = 1,num_ub
            cdf(i) = exp(-pvec_sorted(num_ub-i+1))
        enddo
        if( all(cdf(1:num_ub) < TINY) )then
            pick  = 1
            which = sorted_inds(pick)
            dist  = pvec_sorted(pick)
            corr  = cdf(num_ub)
            return
        endif
        where( cdf(1:num_ub) < TINY ) cdf(1:num_ub) = 0.
        do i = 2,num_ub
            cdf(i) = cdf(i) + cdf(i-1)
        enddo
        csum = cdf(num_ub)
        cdf(1:num_ub) = cdf(1:num_ub) / csum
        rnd = ran3()
        rnd = min(1.,max(0.,1.-rnd**power))
        rank = 0
        do i = 1,num_ub
            if( cdf(i) > rnd )then
                rank = i
                exit
            endif
        enddo
        if( rank == 0 ) rank = num_ub
        pick  = num_ub - rank + 1
        which = sorted_inds(pick)
        dist  = pvec_sorted(pick)
        corr  = exp(-dist)
    end subroutine sample_power_dists

    !> the num_ub lowest of dists(1:n), sorted ascending into pvec_sorted with their indices: a bounded max-heap,
    !! then a sort
    subroutine select_lowest_dists( n, dists, num_ub, pvec_sorted, sorted_inds )
        integer, intent(in)    :: n, num_ub
        real,    intent(in)    :: dists(:)
        real,    intent(inout) :: pvec_sorted(:)
        integer, intent(inout) :: sorted_inds(:)
        integer :: i
        do i = 1,num_ub
            pvec_sorted(i) = dists(i)
            sorted_inds(i) = i
        enddo
        do i = num_ub / 2, 1, -1
            call maxheap_sift_down(pvec_sorted, sorted_inds, i, num_ub)
        enddo
        do i = num_ub + 1,n
            if( dists(i) < pvec_sorted(1) )then
                pvec_sorted(1) = dists(i)
                sorted_inds(1) = i
                call maxheap_sift_down(pvec_sorted, sorted_inds, 1, num_ub)
            endif
        enddo
        call hpsort(pvec_sorted(1:num_ub), sorted_inds(1:num_ub))
    end subroutine select_lowest_dists

    subroutine maxheap_sift_down( pvec_sorted, sorted_inds, root_in, heap_size )
        real,    intent(inout) :: pvec_sorted(:)
        integer, intent(inout) :: sorted_inds(:)
        integer, intent(in)    :: root_in, heap_size
        integer :: root, child, swap_i, tmp_ind
        real    :: tmp_val
        root = root_in
        do
            child = 2 * root
            if( child > heap_size ) exit
            swap_i = root
            if( pvec_sorted(swap_i) < pvec_sorted(child) ) swap_i = child
            if( child + 1 <= heap_size )then
                if( pvec_sorted(swap_i) < pvec_sorted(child + 1) ) swap_i = child + 1
            endif
            if( swap_i == root ) exit
            tmp_val             = pvec_sorted(root)
            pvec_sorted(root)   = pvec_sorted(swap_i)
            pvec_sorted(swap_i) = tmp_val
            tmp_ind             = sorted_inds(root)
            sorted_inds(root)   = sorted_inds(swap_i)
            sorted_inds(swap_i) = tmp_ind
            root = swap_i
        enddo
    end subroutine maxheap_sift_down

    !> the size of a particle's own candidate pool (shift_sigma > 0): the smallest leading set of the ascending origin
    !! distances holding JOINT_INPL_SCREEN_QUANTILE of the posterior at temperature temp (weights exp(-temp (d - d_min))); the
    !! breadth the particle's own ambiguity at the origin asks for
    pure integer function candidate_pool_size( dists_sorted, n, temp )
        real,     intent(in) :: dists_sorted(:)
        integer,  intent(in) :: n
        real(dp), intent(in) :: temp
        real(dp) :: w(n), tot, acc
        integer  :: k
        candidate_pool_size = n
        if( n < 1 ) return
        do k = 1, n
            w(k) = exp(-max(0.d0, temp) * real(dists_sorted(k) - dists_sorted(1), dp))
        enddo
        tot = sum(w)
        if( .not. (tot > 0.d0) ) return
        acc = 0.d0
        do k = 1, n
            acc = acc + w(k)
            if( acc >= real(JOINT_INPL_SCREEN_QUANTILE, dp) * tot )then
                candidate_pool_size = k
                return
            endif
        enddo
    end function candidate_pool_size

    !> The dynamic centring's rule (shift_sigma > 0): a particle searches the disk when it has no history in this
    !! workflow (the sentinel) or when three of its prior widths exceed the stage's window
    pure logical function shift_needs_disk( shsig, trs )
        real, intent(in) :: shsig, trs
        shift_needs_disk = shsig < 0. .or. 3. * shsig > trs
    end function shift_needs_disk

    !> the disk's radius: three sigma of the map's prior in the calculator's pixels, bounded by the box
    pure real function disk_radius_px( shift_sigma, smpd, box )
        real,    intent(in) :: shift_sigma, smpd
        integer, intent(in) :: box
        disk_radius_px = min(3. * shift_sigma / smpd, 0.5 * real(box) - 1.)
    end function disk_radius_px

    !> the map's prior's weight 1 / (2 sigma^2) on the squared shift from the stored one, sigma in the calculator's
    !! pixels
    pure real(dp) function map_prior_weight( shift_sigma, smpd )
        real, intent(in) :: shift_sigma, smpd
        map_prior_weight = 1.d0 / (2.d0 * (real(shift_sigma, dp) / real(smpd, dp))**2)
    end function map_prior_weight

    !> A pose's loss for the weighted insertion under the polar shift map, the dense and the neighbourhood tables
    !! alike: the data term dist with the prior (weight prior_w) on the pose's increment du from the stored shift
    !! (the prior moves with the particle) at the particle's physical temperature temp, so exp(-temp loss) is the
    !! pose's posterior up to a constant
    pure real function insert_pose_loss( dist, du, prior_w, temp )
        real,     intent(in) :: dist, temp
        real(dp), intent(in) :: du(2), prior_w
        insert_pose_loss = dist
        if( temp > 0. ) insert_pose_loss = dist + real(prior_w * sum(du**2) / real(temp, dp))
    end function insert_pose_loss

    !> the radius of the box a particle's search covers: the disk when it needs one, else the window
    pure real function shift_box_radius( shsig, shift_sigma, smpd, box, trs )
        real,    intent(in) :: shsig, shift_sigma, smpd, trs
        integer, intent(in) :: box
        shift_box_radius = trs
        if( shift_needs_disk(shsig, trs) ) shift_box_radius = disk_radius_px(shift_sigma, smpd, box)
    end function shift_box_radius

    !> The particle's prior width for its next search: the posterior width sdev of this one (the previous width
    !! when the assigned pose carries none), at least the radius r searched when the move d reached that radius's
    !! bound (within a tenth of it, or half a map step where the map is finer): a posterior truncated at the bound
    !! says nothing of the mass beyond it
    pure real function next_shift_width( sdev, sig_prev, d, r, step ) result( sig )
        real, intent(in) :: sdev, sig_prev, d, r, step
        sig = sig_prev
        if( sdev >= 0. ) sig = sdev
        if( d >= max(0.9 * r, r - 0.5 * step) ) sig = max(sig, r)
    end function next_shift_width

    !> The dynamic centring's state after a search, written by the consumer: shincr the move d and shsig the prior
    !! width of the next search (next_shift_width); the radius searched follows from the state before the search
    subroutine record_shift_state( os, iptcl, d, sdev, shift_sigma, smpd, box, trs, kfromto )
        class(oris), intent(inout) :: os
        integer,     intent(in)    :: iptcl, box, kfromto(2)
        real,        intent(in)    :: d, sdev, shift_sigma, smpd, trs
        real :: sig_prev, r, step
        sig_prev = os%get(iptcl, 'shsig')
        r        = shift_box_radius(sig_prev, shift_sigma, smpd, box, trs)
        ! the coarse map's radial step (setup_shiftmaps: the box over four times the coarse band's last shell)
        step = real(box) / (4. * real(max(kfromto(1) + 1, kfromto(2) / 2)))
        call os%set(iptcl, 'shincr', d)
        call os%set(iptcl, 'shsig',  next_shift_width(sdev, sig_prev, d, r, step))
    end subroutine record_shift_state

    !> The dynamic centring's state at a refine3D run's first iteration: every particle not yet centred (shsig the
    !! sentinel, no move), except in a search about the stored poses (l_keep: prob_neigh_mode=geom), which keeps the
    !! state the workflow before left: its sentinels take the disk, its widths the window or the disk by the rule, and
    !! a record that never held a width (zero) the window about its stored shift
    subroutine start_shift_state( os, l_keep )
        class(oris), intent(inout) :: os
        logical,     intent(in)    :: l_keep
        if( l_keep ) return
        call os%set_all2single('shsig',  -1.)
        call os%set_all2single('shincr',  0.)
    end subroutine start_shift_state

    !> The scope of the probabilistic alignment's keyed draws of one iteration: the run's seed (SIMPLE_SEED), the
    !! program (refine3D or refine2D), the discrete alignment pass and the iteration. The tables take it at every
    !! fill and assignment and set it on the calculator, so that a draw depends on the key alone.
    function prob_rnd_scope( which_iter, l_2D ) result( scope )
        integer, intent(in) :: which_iter
        logical, intent(in) :: l_2D
        type(rnd_key) :: scope
        scope = rnd_scope_key(rnd_run_seed(), merge(RND_PROG_REFINE2D, RND_PROG_REFINE3D, l_2D), RND_PASS_ALIGN, which_iter)
    end function prob_rnd_scope

    !> The sparse fills' candidate order of a particle: its previous reference (or class) last, the others in a
    !! keyed partial Fisher-Yates permutation (family CAND, one keyed uniform per swap), so the order depends on
    !! the particle and the scope alone, never on the thread
    subroutine keyed_candidate_order( scope, iptcl, n, iprev, order )
        type(rnd_key), intent(in)    :: scope
        integer,       intent(in)    :: iptcl, n, iprev
        integer,       intent(inout) :: order(n)
        integer :: j
        do j = 1, n
            order(j) = j
        enddo
        if( iprev >= 1 .and. iprev <= n )then
            order(iprev) = n
            order(n)     = iprev
            if( n > 1 ) call rnd_keyed_partial_shuffle(rnd_draw_key(scope, iptcl, RND_FAM_CAND), order(1:n-1), n-1)
        else
            call rnd_keyed_partial_shuffle(rnd_draw_key(scope, iptcl, RND_FAM_CAND), order, n)
        endif
    end subroutine keyed_candidate_order

    !> The weighted insertion's cone from the current FSCs: per state the rim limit is the FSC=0.5 resolution,
    !! bounded by the matching low-pass limit when one is set (lp > 0); a state without an FSC file gets no cone.
    !! The rim limits are reported unless l_report is false (a distributed part, whose log the next schedule wipes;
    !! its master reports the same cone from the same files)
    function insert_cone_from_fsc( params, lp, l_report ) result( cone )
        use simple_parameters,          only: parameters
        use simple_halfmap_diagnostics, only: spherical_fsc_valid
        class(parameters), intent(in) :: params
        real,              intent(in) :: lp
        logical, optional, intent(in) :: l_report
        real,             allocatable :: res05(:), fsc(:), res(:)
        character(len=:), allocatable :: label
        type(prob_insert_cone) :: cone
        type(string)           :: fname
        real                   :: fsc05, fsc0143
        integer                :: s
        logical                :: ll_report
        character(len=32)      :: limit, angle, shift
        ll_report = .true.
        if( present(l_report) ) ll_report = l_report
        allocate(res05(params%nstates), source=0.)
        res = get_resarr(params%box_crop, params%smpd_crop)
        do s = 1,params%nstates
            fname = refine3D_fsc_fname(s)
            if( .not. file_exists(fname) ) cycle
            if( params%oritype == 'ptcl3D' )then
                if( .not. spherical_fsc_valid(fname,s,params%box_crop,params%smpd_crop,params%mskdiam,params%msk_crop) ) cycle
            endif
            fsc = file2rarr(fname)
            if( size(fsc) < 1 .or. size(fsc) > size(res) ) cycle
            call get_resolution(fsc, res(:size(fsc)), fsc05, fsc0143)
            res05(s) = fsc05
            if( lp > 0. ) res05(s) = min(res05(s), lp)
            deallocate(fsc)
        enddo
        call cone%new(res05, params%mskdiam, params%smpd)
        do s = 1,params%nstates
            if( .not. ll_report ) exit
            if( cone%get_angle(s) < 0. ) cycle
            write(limit,'(F32.2)') res05(s)
            write(angle,'(F32.2)') cone%get_angle(s)
            write(shift,'(F32.2)') res05(s) / params%smpd
            if( params%nstates > 1 )then
                label = 'INSERTION CONE (STATE '//int2str(s)//')'
            else
                label = 'INSERTION CONE'
            endif
            write(logfhandle,'(A)') log_item(label, 'poses within '//trim(adjustl(angle))//' deg or '//&
                &trim(adjustl(shift))//' px of the assigned pose ('//trim(adjustl(limit))//' A at the rim)')
        enddo
        call fname%kill
    end function insert_cone_from_fsc

    !> the dynamic centring's disk set of the iteration (shift_sigma > 0): the sampled particles not yet centred in
    !! this workflow and those whose prior width exceeds a third of the window, and the widths' median and 90th
    !! percentile over the centred ones; printed by the project owner after the sample draw
    subroutine print_disk_set( os, l_centring, trs, pinds, nptcls )
        class(oris), intent(inout) :: os
        logical,     intent(in)    :: l_centring
        real,        intent(in)    :: trs
        integer,     intent(in)    :: pinds(:), nptcls
        real,             allocatable :: shsig(:), widths(:)
        character(len=:), allocatable :: text
        integer :: i, nnew, nwide, nw
        if( .not. l_centring ) return
        if( nptcls < 1 ) return
        shsig = os%get_all('shsig')
        nnew  = 0
        nwide = 0
        do i = 1, nptcls
            if( shsig(pinds(i)) < 0. )then
                nnew = nnew + 1
            else if( shift_needs_disk(shsig(pinds(i)), trs) )then
                nwide = nwide + 1
            endif
        enddo
        ! one line: the prior's width over the centred particles, then the disk set
        text = ''
        nw   = count(shsig(pinds(1:nptcls)) >= 0.)
        if( nw > 0 )then
            widths = pack(shsig(pinds(1:nptcls)), shsig(pinds(1:nptcls)) >= 0.)
            call hpsort(widths)
            text = 'median '//fmt_dec(widths(max(1, nw / 2)), 2)//' px, 90th pct '//&
                &fmt_dec(widths(max(1, (9 * nw) / 10)), 2)//'; '
            deallocate(widths)
        endif
        write(logfhandle,'(A)') log_item('SHIFT PRIOR', text//'disk search for '//int2str(nnew + nwide)//' of '//&
            &int2str(nptcls)//' ('//int2str(nnew)//' not yet centred)')
        deallocate(shsig)
    end subroutine print_disk_set

    !> the view distance (degrees, minimised over the point group) of direction euls from the seed, or with l_mirror
    !! the smaller of that and its distance from the seed's mirror view euls_mirr
    real function cone_view_dist( pgrpsyms, euls_seed, euls_mirr, l_mirror, euls ) result( dist )
        class(sym), intent(in) :: pgrpsyms
        real,       intent(in) :: euls_seed(3), euls_mirr(3), euls(3)
        logical,    intent(in) :: l_mirror
        real :: euls_sym(3), dist_mirr, inpldist
        call pgrpsyms%sym_dists(euls_seed, euls, euls_sym, dist, inpldist)
        if( l_mirror )then
            call pgrpsyms%sym_dists(euls_mirr, euls, euls_sym, dist_mirr, inpldist)
            dist = min(dist, dist_mirr)
        endif
    end function cone_view_dist

    !> At most k nearest cone directions, stable by bank index at equal distance; no image scoring.
    !! Each seed carries the incoming pose's closest symmetry/mirror representative about its selected cell.
    subroutine nearest_cone_views( eulspace, pgrpsyms, seed, cone, l_mirror, k, refs, eulers, nkept, nearest_if_empty )
        use simple_srch_sort_loc, only: scores2order_stable
        use simple_ori_utils,     only: euler_mirror, euler_about_cell
        class(oris),       intent(in)  :: eulspace
        class(sym),        intent(in)  :: pgrpsyms
        real,              intent(in)  :: seed(3), cone
        logical,           intent(in)  :: l_mirror
        integer,           intent(in)  :: k
        integer,           intent(out) :: refs(k), nkept
        real,              intent(out) :: eulers(3,k)
        logical, optional, intent(in)  :: nearest_if_empty
        logical  :: allow_nearest
        real(dp) :: order_scores(eulspace%get_noris())
        integer  :: order(eulspace%get_noris()), j, r
        real     :: mirrored(3), cell(3), near(3), near_mirr(3), d, dm, dinpl
        refs = 0
        eulers = 0.
        nkept = 0
        if( k < 1 .or. .not. all(ieee_is_finite(seed)) ) return
        allow_nearest = .false.
        if( present(nearest_if_empty) ) allow_nearest = nearest_if_empty
        call euler_mirror(seed, mirrored)
        do r = 1,eulspace%get_noris()
            d = cone_view_dist(pgrpsyms, seed, mirrored, l_mirror, eulspace%get_euler(r))
            order_scores(r) = -huge(1.d0)
            if( ieee_is_finite(d) ) order_scores(r) = -real(d,dp)
        enddo
        order = scores2order_stable(order_scores)
        do j = 1,size(order)
            r = order(j)
            if( order_scores(r) == -huge(1.d0) ) exit
            if( -order_scores(r) > cone .and. .not.(j == 1 .and. allow_nearest) ) exit
            cell = eulspace%get_euler(r)
            call pgrpsyms%sym_dists(cell, seed, near, d, dinpl)
            if( l_mirror )then
                call pgrpsyms%sym_dists(cell, mirrored, near_mirr, dm, dinpl)
                if( dm < d ) near = near_mirr
            endif
            nkept = nkept + 1
            refs(nkept) = r
            eulers(:,nkept) = euler_about_cell(near, cell)
            if( nkept == k ) exit
        enddo
    end subroutine nearest_cone_views

    !> per subspace, the largest view distance (degrees) from its representative (eulspace index sub_inds(isub)) to a
    !! member (full2sub, over the directions of eulspace)
    subroutine cone_cell_radii( eulspace, pgrpsyms, sub_inds, full2sub, radius )
        class(oris),       intent(in)    :: eulspace
        class(sym),        intent(in)    :: pgrpsyms
        integer,           intent(in)    :: sub_inds(:), full2sub(:)
        real, allocatable, intent(inout) :: radius(:)
        real    :: euls_rep(3)
        integer :: iproj, isub
        if( allocated(radius) ) deallocate(radius)
        allocate(radius(size(sub_inds)), source=0.)
        do iproj = 1, size(full2sub)
            isub = full2sub(iproj)
            if( isub < 1 .or. isub > size(sub_inds) ) cycle
            euls_rep     = eulspace%get_euler(sub_inds(isub))
            radius(isub) = max(radius(isub), cone_view_dist(pgrpsyms, euls_rep, euls_rep, .false., eulspace%get_euler(iproj)))
        end do
    end subroutine cone_cell_radii

    !> the subspaces a direction within cone degrees of the seed (or of its mirror view) can lie in: those whose
    !! representative lies within cone plus the subspace's radius. The point group's view distance obeys the triangle
    !! inequality, so no such direction is missed
    subroutine cone_reachable_cells( eulspace, pgrpsyms, sub_inds, radius, euls_seed, euls_mirr, l_mirror, cone, l_reach )
        class(oris), intent(in)  :: eulspace
        class(sym),  intent(in)  :: pgrpsyms
        integer,     intent(in)  :: sub_inds(:)
        real,        intent(in)  :: radius(:), euls_seed(3), euls_mirr(3), cone
        logical,     intent(in)  :: l_mirror
        logical,     intent(out) :: l_reach(:)
        real, parameter :: REACH_TOL = 1.e-3 ! degrees
        integer :: isub
        do isub = 1, size(sub_inds)
            l_reach(isub) = cone_view_dist(pgrpsyms, euls_seed, euls_mirr, l_mirror, eulspace%get_euler(sub_inds(isub))) &
                &<= cone + radius(isub) + REACH_TOL
        end do
    end subroutine cone_reachable_cells

end module simple_eul_prob_tab_utils
