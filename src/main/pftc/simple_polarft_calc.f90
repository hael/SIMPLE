!@descr: polarft class complete interface
module simple_polarft_calc
use simple_pftc_api
use simple_defs_pftc,        only: REF_EVEN, REF_ODD, N_REF_PARITIES, PFTC_NMAPS
use simple_pftc_device,      only: pftc_shift_lattice, pftc_match_device, pftc_match_source
use simple_gpu_array_device, only: gpu_array
use simple_polar_shiftmap,   only: polar_shiftmap
use simple_rnd,              only: rnd_key
implicit none

public :: polarft_calc
public :: vol_pad2ref_pfts_opt
public :: shift_ptcl2ref, shift_ref2ptcl, shiftmap_work_bytes, polarft_refs_bytes
public :: match_screen_shell, hex_shift_count, hex_shift_lattice, match_shift_lattices, match_work_bytes
public :: SHERRSQ, SHIFTMAP_JOINT_INPL_SCREEN, SHIFTMAP_WINDOW, SHIFTMAP_CENTRE, NSHIFTMAPS
public :: PFTC_BLOCK_NB, PFTC_BLOCK_NR
public :: run_all_polarft_shiftmap_tests, run_all_polarft_mirr_tests, run_all_polarft_shiftrows_tests
private
#include "simple_local_flags.inc"

real,    parameter :: SHERRSQ = 0.00001 ! squared shift below which the memoised unshifted terms are used
! the calculator's shift maps: the full band's, the joint in-plane screen's over a coarser band and grid (the candidates' choice),
! the window's on that band, and the centring disk's on the lower band whose lattice step is the window's radius
integer, parameter :: SHIFTMAP_FULL = 1, SHIFTMAP_JOINT_INPL_SCREEN = 2, SHIFTMAP_WINDOW = 3, SHIFTMAP_CENTRE = 4, NSHIFTMAPS = 4
! the block kernel's product shape (score_block_posterior): at most NB particles of a block, NR references per tile
integer, parameter :: PFTC_BLOCK_NB = 16, PFTC_BLOCK_NR = 32
! a candidate pair's reduction over its rows: the tempered mode (log mass, copy, rotation, loss) and the physical
! moments (the peak's log mass, the mass, its first moments and its second moment about the stored shift)
integer, parameter :: SHIFTROWS_NACC = 9

type fftw_drvec
    type(c_ptr)                  :: p
    real(kind=c_double), pointer :: r(:) => null()
end type fftw_drvec

type fftw_cmat
    type(c_ptr)                            :: p
    complex(kind=c_float_complex), pointer :: c(:,:) => null()
end type fftw_cmat

type fftw_crmat
    type(c_ptr)                            :: p
    complex(kind=c_float_complex), pointer :: c(:,:) => null() ! (pftsz+1, nk)
    real(kind=c_float),            pointer :: r(:,:) => null() ! (nrots+2, nk) view on same memory
end type fftw_crmat

type fftw_crvec
    type(c_ptr)                            :: p
    complex(kind=c_float_complex), pointer :: c(:) => null() ! (pftsz+1)
    real(kind=c_float),            pointer :: r(:) => null() ! (nrots+2) view on same memory
end type fftw_crvec

type heap_vars
    complex(sp), pointer :: shmat(:,:)          => null()
    complex(dp), pointer :: pft_ref_8(:,:)      => null()
    complex(dp), pointer :: pft_ref_tmp_8(:,:)  => null()
    complex(dp), pointer :: pft_ref_aln_8(:,:)  => null() ! the reference of one shift search (load_ref_aln_8)
    integer              :: aln_iref            = 0       ! its index and half, checked by the _aln evaluators
    integer              :: aln_ieo             = 0
    ! the joint curvature's shift-independent terms of one reference (load_ref_joint_curv_8): |REF|^2,
    ! Im(conj(REF) REF') and |REF'|^2 on the half ring, REF' the derivative along the ring index
    real(dp),    pointer :: joint_curv_8(:,:,:) => null()
    integer              :: jc_iref             = 0
    integer              :: jc_ieo              = 0
    complex(dp), pointer :: shvec(:)            => null()
    complex(dp), pointer :: shmat_8(:,:)        => null()
    ! one reference's row over the rotations (the distances) and the samplers' work array (the draws' weights)
    real(sp),    pointer :: rot_dists(:)        => null()
    real(sp),    pointer :: rot_cdf(:)          => null()
    ! cache arrays for batched computations
    complex(sp), pointer :: joint_coeffs(:,:)   => null() ! objective/dsx/dsy angular coefficients
    ! the in-frame section cost's rows per unit shell: the shift phase's increment; its arguments and its derivative
    ! in the rotation index
    complex(dp), pointer :: inframe_inc(:)      => null()
    real(sp),    pointer :: inframe_arg(:,:)    => null()
end type heap_vars

! the shift map's per-thread work: gen_shiftmap fills it, shiftmap_objfun_grid and shiftmap_cross read it on the same thread
type shiftmap_work
    complex(sp),                   allocatable :: rhat(:,:)   ! the reference's full-ring spectra (nrots, shells)
    complex(sp),                   allocatable :: yhat(:,:)   ! conjugate full-ring spectra of the CTF-modulated particle (nrots, shells)
    complex(sp),                   allocatable :: prod(:,:)   ! R^[m-n] conj(Y^[m]) at the order in hand (nrots, shells)
    complex(sp),                   allocatable :: gsum(:,:,:) ! the shell sums G_n[m, rho]: (nrots, 0:nharm_max, nrho)
    real(sp),                      allocatable :: wj(:,:,:)   ! the objective's shell weights times J_n: (shells, nrho, 0:nharm_max)
    real(dp),                      allocatable :: wj_from(:)  ! the objective's shell weights wj was made from (shells)
    integer,                       allocatable :: nharm(:)    ! the highest order kept at each magnitude (nrho)
    integer,                       allocatable :: ir_first(:) ! per order, the first of the trailing magnitudes that keep it, 0 when those that keep it do not trail (0:nharm_max)
    real(dp),                      allocatable :: refpow(:)   ! the weighted reference power under the rotated CTF per rotation (nrots)
    complex(sp),                   allocatable :: gfold(:,:)  ! one magnitude's orders folded onto the direction orders, when they reach past them (nrots, 0:nalpha-1)
    type(c_ptr)                                :: ghalf_p      = c_null_ptr   ! the Hermitian half of the folded orders, the complex-to-real transform's input
    type(c_ptr)                                :: gout_p       = c_null_ptr   ! its output: the cross term on the grid
    complex(kind=c_float_complex), pointer     :: ghalf(:,:,:) => null()      ! (nalpha/2+1, nrots, nrho) view
    real(kind=c_float),            pointer     :: gout(:,:,:)  => null()      ! (nalpha, nrots, nrho) view
    real(sp),                      allocatable :: lw(:,:,:)                   ! the sampler's log masses over the grid (nalpha, nrots, nrho)
    real(dp),                      allocatable :: xy(:,:,:)                   ! the grid's shifts (2, nalpha, nrho), as shiftmap_shift gives them
    real(dp)                                   :: ptclpow = 0.d0              ! the particle's weighted power: ksqsum for cc, wsqsum for euclid
    integer                                    :: iref         = 0, iptcl = 0 ! the pair the work holds
    logical                                    :: l_wj = .false.              ! wj holds the Bessel weights of wj_from
end type shiftmap_work

type shiftmap_cache
    integer :: plan_flags = 0
end type shiftmap_cache

! the rows of one shift map (simple_polarft_shiftrows.f90): the lattice's distinct shifts in the particle's axes,
! the origin first, with their cells' measures, and the map's band
type shiftrows_geom
    integer               :: nsh    = 0, nkb = 0    ! distinct shifts; shells of the map's band (kfromto(1)..kstop)
    integer               :: nrho   = 0, nalpha = 0 ! the map's lattice the shifts were taken from
    real(sp), allocatable :: sh(:,:)                ! (2, nsh) the shifts, in pixels
    real(dp), allocatable :: rho2(:)                ! (nsh) their squared magnitudes
    real(dp), allocatable :: logarea(:)             ! (nsh) the log area of one of the map's cells at the shift
    real(dp), allocatable :: logmult(:)             ! (nsh) the log count of the map's cells at the shift (nalpha at the origin)
    integer(int64)        :: map_builds = 0         ! the calculator's map builds when the rows were taken (sm_builds)
end type shiftrows_geom

! the rows' per-thread work: one particle's copies on the band's rows, the block kernel's tile of references gathered
! on the same rows, one row's losses and weights, and the reductions of the tile's pairs
type shiftrows_work
    complex(sp), allocatable :: copies(:,:,:)    ! (2nkb, nsh padded to PFTC_BLOCK_NB, pftsz+1) the copies' terms per bin
    complex(sp), allocatable :: bank(:,:)        ! (2nk, pftsz+1) one copy as memoize_shifted_ptcl gives it
    complex(sp), allocatable :: rtile(:,:,:)     ! (2nkb, PFTC_BLOCK_NR, pftsz+1) a tile of references' terms per bin
    real(sp),    allocatable :: rowv(:), roww(:) ! (nrots) a row's losses, its weights
    real(dp),    allocatable :: acc(:,:)         ! (SHIFTROWS_NACC, PFTC_BLOCK_NR) the tile's pairs' reductions
    real(sp)                 :: centre(2)  = 0.  ! the shift the copies' lattice is centred on, in the particle's axes
    integer                  :: iptcl      = 0   ! the particle whose copies the work holds
    integer(int64)           :: ptcl_gen   = -1  ! the particle memo's generation the copies were made from
    integer(int64)           :: sigma2_gen = -1  ! and the sigma2 weights' generation
end type shiftrows_work

! the block kernel's per-thread work (simple_polarft_block.f90): the block's particle terms, a gathered tile, the
! products of every angular bin, each pair's bins made contiguous and their inverse transforms
type block_work
    complex(sp),                   allocatable         :: pterms(:,:,:)      ! (2nk, PFTC_BLOCK_NB, pftsz+1) the weighted particle terms per bin
    complex(sp),                   allocatable         :: tile(:,:)          ! (2nk, PFTC_BLOCK_NR) one bin of a listed or partial tile
    complex(sp),                   allocatable         :: prods(:,:,:)       ! (PFTC_BLOCK_NB, PFTC_BLOCK_NR, pftsz+1) the conjugated sums per bin
    real(dp),                      allocatable         :: norms(:)           ! (PFTC_BLOCK_NB) the particles' loss normalisation
    type(c_ptr)                                        :: pct      = c_null_ptr
    type(c_ptr)                                        :: pout     = c_null_ptr
    complex(kind=c_float_complex), pointer, contiguous :: ct(:,:)  => null() ! (pftsz+1, NR*NB) each pair's bins
    real(kind=c_float),            pointer, contiguous :: out(:,:) => null() ! (nrots, NR*NB) each pair's inverse transform
end type block_work

type :: polarft_calc
    private
    class(parameters),             pointer     :: p_ptr      => null()  ! pointer to parameters object (for access to runtime parameters)
    integer                                    :: nptcls     = 1        ! the total number of particles in partition (logically indexded [fromp,top])
    integer                                    :: nrefs      = 1        ! the number of references (logically indexded [1,nrefs])
    integer                                    :: nrots      = 0        ! number of in-plane rotations for one pft (determined by radius of molecule)
    integer                                    :: pftsz      = 0        ! size of reference and particle pft (nrots/2)
    integer                                    :: pfromto(2) = 0        ! particle index range
    integer                                    :: ldim(3)    = 0        ! logical dimensions of original cartesian image
    integer                                    :: kfromto(2)            ! band-pass Fourier index limits
    integer                                    :: nk                    ! number of shells used during alignment
    integer                                    :: interpklim            ! highest shell index used for interpolation
    real                                       :: dang                  ! angular increment
    integer,                       allocatable :: pinds(:)              ! index array (to reduce memory when frac_update < 1)
    real(dp),                      allocatable :: sqsums_ptcls(:)       ! memoized square sums for the correlation calculations (taken from kfromto(1):kfromto(2))
    real(dp),                      allocatable :: ksqsums_ptcls(:)      ! memoized k-weighted square sums for the correlation calculations (taken from kfromto(1):kfromto(2))
    real(dp),                      allocatable :: wsqsums_ptcls(:)      ! memoized square sums weighted by k and  sigmas^2 (taken from kfromto(1):kfromto(2))
    ! sigma2-independent k-weighted per-shell square sums; lets the joint
    ! continuous evaluator normalize with the CURRENT sigma2 at evaluation
    ! time, immune to sigma2 updates after wsqsums memoization
    real(dp),                      allocatable :: kshell_sqsums_ptcls(:,:)
    real(sp),                      allocatable :: angtab(:)             ! table of in-plane angles (in degrees)
    real(dp),                      allocatable :: argtransf(:,:)        ! argument transfer constants for shifting the references
    real(sp),                      allocatable :: polar(:,:,:)          ! table of polar coordinates (2,k,irot): polar(1,k,irot)=h, polar(2,k,irot)=kc
    real(sp),                      allocatable :: ctfmats(:,:,:)        ! expand set of CTF matrices (for efficient parallel exec)
    real(dp),                      allocatable :: argtransf_shellone(:) ! one dimensional argument transfer constants (shell k=1) for shifting the references
    complex(sp),                   allocatable :: pfts_refs(:,:,:,:)    ! polar reference sections (pftsz,nk,nrefs,parity)
    complex(sp),                   allocatable :: pfts_ptcls(:,:,:)     ! 3D complex matrix of particle sections
    ! FFTW plans
    ! batched FFT plans for vectors of length nrots (nk transforms)
    type(c_ptr)                                :: plan_fwd1_many, plan_fwd3_many, plan_bwd1_single, plan_mem_r2c_many
    ! batched FFT plans for vectors of length nrots (nrefs transforms)
    type(c_ptr)                                :: plan_bwd_many_refs
    ! Memoized terms
    complex(kind=c_float_complex), allocatable :: ft_ptcl_ctf(:,:,:)    ! Fourier Transform of particle times CTF
    complex(kind=c_float_complex), allocatable :: ft_ctf2(:,:,:)        ! Fourier Transform of CTF squared modulus
    ! the memoised reference terms, the one copy every kernel reads: per reference and angular bin the shells'
    ! conj(FT(REF2)) on rows 1..nk and FT(REF) on rows nk+1..2nk, (2nk, pftsz+1, nrefs, parity)
    complex(sp),                   allocatable :: ft_ref_terms(:,:,:,:)
    ! the memoised particle terms in the same order (memoize_ptcl_terms), (2nk, pftsz+1, nptcls): FT(CTF2) on rows
    ! 1..nk and FT(X.CTF) on rows nk+1..2nk for the cc kernels, and for the Euclidean ones the same weighted by the
    ! sigma2 weights of the particle's half, w_k FT(CTF2) and -2 w_k FT(X.CTF)
    complex(sp),                   allocatable :: ft_ptcl_terms(:,:,:)
    complex(sp),                   allocatable :: ft_ptcl_wterms(:,:,:)
    ! the block kernel's per-thread work and its c2r plan of PFTC_BLOCK_NR transforms (one particle's tile)
    type(block_work),              allocatable :: bwork(:)
    type(c_ptr)                                :: plan_block = c_null_ptr
    ! buffer: (nrots,nk) holding cvec2 for all k
    type(fftw_cmat),               allocatable :: cmat2_many(:)         ! per thread
    ! buffer: (nrots,3*nk) for the joint continuous evaluator; column sections
    ! are objective | d/dsx | d/dsy, transformed in one batched execution
    type(fftw_cmat),               allocatable :: cmat_joint_many(:)    ! per thread
    ! batched backward (c2r) plan: nrefs transforms of length nrots, in-place
    type(fftw_crmat),              allocatable :: crmat_many(:)         ! per thread
    ! batched backward (c2r) plan: nk transforms of length nrots, in-place
    type(fftw_crmat),              allocatable :: crmat1_many(:)        ! per thread
    ! single backward (c2r) plan: one k-collapsed transform of length nrots
    type(fftw_crvec),              allocatable :: crvec1(:)             ! per thread
    ! Convenience vectors, thread memoization
    type(heap_vars),               allocatable :: heap_vars(:)
    type(fftw_drvec),              allocatable :: drvec(:)
    ! the polar shift map: the Fourier-Bessel tables of the shift grid and the per-thread work (simple_polarft_shiftmap.f90)
    type(polar_shiftmap),          allocatable :: shiftmap(:)           ! (NSHIFTMAPS), built by new_shiftmap
    type(shiftmap_work),           allocatable :: smwork(:,:)           ! (team at new, NSHIFTMAPS)
    type(shiftmap_cache),          allocatable :: smcache(:)
    real(dp),                      allocatable :: sm_times(:,:)         ! construction, two reserved slots, selection, posterior reduction
    integer(int64),                allocatable :: sm_counts(:,:)        ! disk/window/full maps, selections, widths, particle expansions
    real(dp)                                   :: sm_setup_time = 0.d0
    integer(int64)                             :: sm_builds                 = 0, sm_reuses = 0
    type(c_ptr)                                :: plan_shiftmap(NSHIFTMAPS) = c_null_ptr ! the batched 2D transforms
    ! the maps' joint in-plane screen as rows of shifted particles (simple_polarft_shiftrows.f90)
    type(shiftrows_geom),          allocatable :: srgeom(:)             ! (NSHIFTMAPS), built by setup_shiftrows
    type(shiftrows_work),          allocatable :: srwork(:,:)           ! (team at new, NSHIFTMAPS)
    real(dp),                      allocatable :: sr_times(:,:)         ! copies, products, transforms, reductions
    integer(int64),                allocatable :: sr_counts(:,:)        ! copies, rows, pairs, pairs of each map
    type(c_ptr)                                :: plan_rows_half = c_null_ptr     ! half the block kernel's transforms (a short last tile)
    ! Others
    logical,                       allocatable :: iseven(:)                       ! eo assignment for gold-standard FSC
    real,                          pointer     :: sigma2_noise(:,:) => null()     ! two global spectra (shell, half), column merge(1,2,iseven)
    ! the Euclidean shell weights k/sigma2(k) of the two spectra (shell, half), in the two precisions the kernels
    ! use, formed once when the spectra are filled (memoize_sigma2_weights) instead of per shell per evaluation
    real(sp),                      allocatable :: sigma2_wk(:,:)
    real(dp),                      allocatable :: sigma2_wk8(:,:)
    logical                                    :: with_ctf = .false.              ! CTF flag
    ! the keyed draws' scope (the run's seed, the pass, the iteration), set by the calculator's owner before a
    ! posterior draw: the draw's key completes it with the particle, the family, the reference and the ordinal
    type(rnd_key)                              :: rnd_scope
    logical                                    :: l_rnd_scope     = .false.       ! a scope has been set
    ! call-order counters: every particle write bumps ptcl_gen, memoize_ptcls records it, the scorers compare
    integer(int64)                             :: ptcl_gen        = 0_int64
    integer(int64)                             :: ptcl_gen_memo   = -1_int64
    ! the spectra owner's generation (assign_sigma2_noise) and its value when the weights were formed
    integer(int64),                pointer     :: sigma2_gen      => null()
    integer(int64)                             :: sigma2_gen_memo = -1_int64
    ! the calculator's match on a device: allocated, the dense fill matches there (adopt_matcher, then load_matcher
    ! once the references are memoised); the lattices of the load, and the references' stamp it was made against
    class(pftc_match_device),      allocatable :: matcher
    type(pftc_shift_lattice),      allocatable :: match_maps(:)
    integer(int64)                             :: matcher_life = -1_int64
    integer,                       allocatable :: match_slot(:)                   ! a reference's place in the loaded table (0: not in it)
    ! a batch whose particles a device prepared and holds: no transform of theirs is on the host
    class(gpu_array),              pointer     :: held_pft => null(), held_ctf => null()
    integer                                    :: held_nk               = 0
    logical                                    :: l_ptcls_held          = .false.
    integer(int64)                             :: ref_gen               = 0_int64 ! counts memoize_refs: the references' generation
    integer(int64)                             :: ref_life              = 0_int64 ! counts memoize_refs across kill too: a loaded match's stamp
    logical                                    :: benchmark_measure_fft = .false. ! measured FFTW plans under a fixed seed (benchmarks)
    logical                                    :: existence             = .false. ! to indicate existence
  contains
    ! ===== CORE (new, kill, setters, getters, pointer helpers): simple_polarft_core.f90
    procedure          :: new
    procedure          :: kill
    ! ===== MATCH (the device's match of a batch): simple_polarft_match.f90
    procedure          :: adopt_matcher
    procedure          :: drop_matcher
    procedure          :: on_matcher
    procedure          :: describe_matcher
    procedure          :: load_matcher
    procedure          :: match_lattice
    procedure          :: match_terms
    procedure          :: match
    procedure          :: match_hold
    procedure          :: match_residuals
    procedure          :: match_has_ref
    procedure          :: set_ptcls_held
    procedure          :: ptcls_held
    procedure          :: match_held
    procedure          :: reallocate_ptcls
    procedure          :: set_ref_pft
    procedure          :: set_ptcl_pft
    procedure, private :: set_ptcl_ctfmat ! test hook
    procedure          :: polarize_ref_pft
    procedure          :: polarize_ptcl_pft
    procedure          :: set_ref_fcomp
    procedure          :: set_ptcl_fcomp
    procedure          :: cp_even2odd_ref
    procedure          :: cp_odd2even_ref
    procedure          :: cp_even_ref2ptcl
    procedure          :: cp_refs
    procedure          :: set_eo
    procedure          :: set_rnd_scope
    procedure          :: assign_sigma2_noise
    ! ===== GETTERS + POINTER ACCESSORS: simple_polarft_access.f90
    procedure          :: get_nrots
    procedure          :: is_euclid_objfun
    procedure          :: is_cc_objfun
    procedure          :: is_joint_grad_objfun
    procedure          :: get_pdim_interp
    procedure          :: get_pdim_srch
    procedure          :: get_kfromto
    procedure          :: get_pftsz
    procedure          :: get_rot
    procedure          :: get_roind
    procedure          :: get_roind_fast
    procedure          :: get_dang
    procedure          :: get_coord
    procedure          :: get_polar_coords
    procedure          :: get_ref_pft
    procedure          :: get_ptcl_pft
    procedure          :: get_ptcl_ctfmat
    procedure          :: get_sigma2_weights
    procedure          :: get_ptcl_line
    procedure          :: get_nrefs
    procedure          :: exists
    procedure          :: ptcl_iseven
    procedure          :: get_nptcls
    procedure          :: get_pinds
    procedure          :: is_with_ctf
    procedure          :: allocate_pft
    procedure          :: get_precalc_objfun_vals
    ! ===== CTF: simple_polarft_ctf.f90
    procedure          :: create_polar_absctfmats
    ! ===== GEOM: simple_polarft_geom.f90
    procedure          :: mirror_ref_bank
    procedure, private :: gen_shmat4aln, gen_shmat4aln_8
    procedure          :: shift_ptcl
    procedure, private :: mirror_ref_pft_by_pft, mirror_ref_pft_by_ind
    procedure, private :: rotate_ref_8
    procedure, private :: rotate_ptcl
    procedure, private :: rotate_ctf
    ! ===== MEMO: simple_polarft_memo.f90
    procedure          :: memoize_sqsum_ptcl
    procedure          :: memoize_sigma2_weights
    procedure          :: wsqsum_ptcl_now
    procedure          :: memoize_ptcls, memoize_refs
    procedure, private :: check_ptcl_memo, check_euclid_weights, bump_ptcl_gen
    procedure          :: memoize_shifted_ptcl
    procedure, private :: kill_memo_ptcls, kill_memo_refs
    procedure, private :: allocate_memo_workspace, kill_memo_workspace
    procedure, private :: alloc_memo_ptcls, alloc_memo_refs
    ! ===== CORR: simple_polarft_corr.f90
    procedure          :: calc_frc
    procedure          :: gen_objfun_vals
    procedure          :: gen_objfun_vals_bank
    procedure          :: gen_euclid_dists
    procedure          :: gen_euclid_dists_bank
    procedure          :: gen_posterior_val
    procedure          :: gen_posterior_val_bank
    procedure          :: gen_best_objfun_val
    procedure          :: gen_prob_objfun_val
    procedure          :: gen_prob_power_objfun_val
    procedure, private :: gen_corrs
    procedure, private :: gen_euclids
    procedure, private :: gen_best_euclid_val
    procedure          :: gen_best_euclid_val_cross
    procedure          :: gen_euclid_val_at
    procedure          :: gen_best_euclid_val_bank
    procedure          :: gen_euclid_val_at_bank
    procedure          :: ref_slots_identical
    procedure          :: ptcl_posterior_temp
    procedure, private :: gen_prob_euclid_val
    procedure, private :: gen_prob_power_euclid_val
    procedure, private :: gen_corr_for_rot_8_noshift, gen_corr_for_rot_8_shifted
    generic            :: gen_corr_for_rot_8 => gen_corr_for_rot_8_noshift, gen_corr_for_rot_8_shifted
    procedure, private :: gen_corr_cc_for_rot_8_noshift, gen_corr_cc_for_rot_8_shifted
    procedure, private :: gen_euclid_for_rot_8_noshift, gen_euclid_for_rot_8_shifted
    procedure          :: load_ref_aln_8
    procedure          :: gen_corr_for_rot_8_aln
    procedure          :: gen_corr_grad_for_rot_8_aln
    procedure          :: gen_raw_euclid_grad_for_rot_8
    procedure          :: gen_raw_euclid_grad_at_angle
    procedure          :: gen_corr_grad_at_angle
    procedure          :: gen_shift_curv_for_rot_8_aln
    procedure          :: load_ref_joint_curv_8
    procedure          :: gen_joint_curv_at_angle
    procedure          :: gen_sect_euclid_inframe
    procedure, private :: gen_corr_cc_grad_for_rot_8
    procedure, private :: gen_euclid_grad_for_rot_8
    procedure          :: gen_sigma_contrib
    procedure          :: gen_sigma_contrib_sect
    procedure          :: gen_many_objfun_vals
    procedure          :: gen_many_euclids
    ! ===== BLOCK: simple_polarft_block.f90
    procedure          :: score_block_posterior
    procedure, private :: new_block_work, kill_block_work
    ! ===== SHIFT MAP: simple_polarft_shiftmap.f90
    procedure, private :: new_shiftmap
    procedure          :: setup_shiftmaps
    procedure, private :: kill_shiftmap
    procedure, private :: kill_one_shiftmap
    procedure, private :: has_shiftmap
    procedure, private :: shiftmap_dims ! test hook
    procedure          :: shiftmap_shift
    procedure, private :: shiftmap_cell_area ! test hook
    procedure          :: wsqsum_ptcl_band
    procedure          :: gen_shiftmap
    procedure, private :: shiftmap_cross ! test hook
    procedure, private :: shiftmap_objfun_grid ! test hook
    procedure, private :: shiftmap_prior ! test hook
    procedure, private :: shiftmap_draw
    procedure          :: shiftmap_mode
    procedure          :: get_shiftmap_profile
    ! ===== SHIFT ROWS: simple_polarft_shiftrows.f90
    procedure          :: setup_shiftrows
    procedure, private :: kill_shiftrows
    procedure          :: shiftrows_copies
    procedure          :: shiftrows_joint_inpl_screen
    procedure          :: shiftrows_agreement
    procedure          :: get_shiftrows_profile
    ! ===== I/O: simple_polarft_ops_io.f90
    procedure          :: write_ptcl_pft_range
    procedure          :: write_ref_pfts
    procedure          :: read_ref_pfts
end type polarft_calc

interface

    ! ===== CORE (new, kill, setters, getters, pointer helpers) =====

    module subroutine new(self, params, nrefs, pfromto, kfromto, nmany_refs, fftw_measure)
        use simple_parameters, only: parameters
        class(polarft_calc), target,   intent(inout) :: self
        class(parameters),   target,   intent(in)    :: params
        integer,                       intent(in)    :: nrefs
        integer,                       intent(in)    :: pfromto(2), kfromto(2)
        integer,             optional, intent(in)    :: nmany_refs
        logical,             optional, intent(in)    :: fftw_measure
    end subroutine new

    module subroutine kill(self)
        class(polarft_calc), intent(inout) :: self
    end subroutine kill

    module subroutine reallocate_ptcls(self, nptcls, pinds)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: nptcls
        integer,             intent(in)    :: pinds(nptcls)
    end subroutine reallocate_ptcls

    module subroutine set_ref_pft(self, iref, pft, iseven)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref
        complex(sp),         intent(in)    :: pft(self%pftsz,self%kfromto(1):self%interpklim)
        logical,             intent(in)    :: iseven
    end subroutine set_ref_pft

    module subroutine set_ptcl_pft(self, iptcl, pft)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
        complex(sp),         intent(in)    :: pft(self%pftsz,self%kfromto(1):self%interpklim)
    end subroutine set_ptcl_pft

    module subroutine set_ptcl_ctfmat(self, iptcl, ctfmat)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
        real(sp),            intent(in)    :: ctfmat(self%pftsz,self%kfromto(1):self%interpklim)
    end subroutine set_ptcl_ctfmat

    module subroutine polarize_ref_pft(self, img, iref, iseven, pdim, oversamp)
        class(polarft_calc), intent(inout) :: self
        class(image),        intent(in)    :: img
        integer,             intent(in)    :: iref, pdim(3)
        logical,             intent(in)    :: iseven, oversamp
    end subroutine polarize_ref_pft

    module subroutine polarize_ptcl_pft(self, img, iptcl, pdim, oversamp)
        class(polarft_calc), intent(inout) :: self
        class(image),        intent(in)    :: img
        integer,             intent(in)    :: iptcl, pdim(3)
        logical,             intent(in)    :: oversamp
    end subroutine polarize_ptcl_pft

    module pure subroutine set_ref_fcomp(self, iref, irot, k, comp, iseven)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, irot, k
        complex(sp),         intent(in)    :: comp
        logical,             intent(in)    :: iseven
    end subroutine set_ref_fcomp

    module subroutine set_ptcl_fcomp(self, iptcl, irot, k, comp)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl, irot, k
        complex(sp),         intent(in)    :: comp
    end subroutine set_ptcl_fcomp

    module subroutine cp_even2odd_ref(self, iref)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref
    end subroutine cp_even2odd_ref

    module subroutine cp_odd2even_ref(self, iref)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref
    end subroutine cp_odd2even_ref

    module subroutine cp_refs(self, self2)
        class(polarft_calc), intent(inout) :: self, self2
    end subroutine cp_refs

    module subroutine cp_even_ref2ptcl(self, iref, iptcl)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
    end subroutine cp_even_ref2ptcl

    module subroutine set_eo(self, iptcl, is_even)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
        logical,             intent(in)    :: is_even
    end subroutine set_eo

    module subroutine set_rnd_scope(self, scope)
        class(polarft_calc), intent(inout) :: self
        type(rnd_key),       intent(in)    :: scope
    end subroutine set_rnd_scope

    module subroutine assign_sigma2_noise(self, sigma2_noise, spectra_gen)
        class(polarft_calc),                 intent(inout) :: self
        real,           allocatable, target, intent(inout) :: sigma2_noise(:,:)
        integer(int64), optional, target,    intent(inout) :: spectra_gen
    end subroutine assign_sigma2_noise

    module subroutine vol_pad2ref_pfts_opt(self, vol_pad, eulspace, state, iseven, device)
        use simple_projector,        only: projector
        use simple_projector_device, only: projector_device
        class(polarft_calc),               intent(inout) :: self
        class(projector),                  intent(in)    :: vol_pad
        class(oris),                       intent(in)    :: eulspace
        integer,                           intent(in)    :: state
        logical,                           intent(in)    :: iseven
        class(projector_device), optional, intent(inout) :: device
    end subroutine vol_pad2ref_pfts_opt

    pure module function shift_ptcl2ref( u, rot ) result( s )
        real, intent(in) :: u(2), rot
        real :: s(2)
    end function shift_ptcl2ref

    pure module function shift_ref2ptcl( s, rot ) result( u )
        real, intent(in) :: s(2), rot
        real :: u(2)
    end function shift_ref2ptcl

    pure module function polarft_refs_bytes( pftsz, kfrom, box_crop, nrefs ) result( nbytes )
        integer, intent(in) :: pftsz, kfrom, box_crop, nrefs
        integer(int64) :: nbytes
    end function polarft_refs_bytes

    pure module function shiftmap_work_bytes( pftsz, kfromto, box, radius_px, radius_win, nthreads, l_rows ) result( nbytes )
        integer,  intent(in) :: pftsz, kfromto(2), box, nthreads
        real(dp), intent(in) :: radius_px, radius_win
        logical,  intent(in) :: l_rows
        integer(int64) :: nbytes
    end function shiftmap_work_bytes

    ! ===== GETTERS + POINTER ACCESSORS =====

    module pure function get_nrots(self) result(nrots)
        class(polarft_calc), intent(in) :: self
        integer :: nrots
    end function get_nrots

    module pure logical function is_euclid_objfun(self)
        class(polarft_calc), intent(in) :: self
    end function is_euclid_objfun

    module pure logical function is_cc_objfun(self)
        class(polarft_calc), intent(in) :: self
    end function is_cc_objfun

    module pure logical function is_joint_grad_objfun(self)
        class(polarft_calc), intent(in) :: self
    end function is_joint_grad_objfun

    module pure function get_pdim_srch(self) result(pdim)
        class(polarft_calc), intent(in) :: self
        integer :: pdim(3)
    end function get_pdim_srch

    module pure function get_pdim_interp(self) result(dims)
        class(polarft_calc), intent(in) :: self
        integer :: dims(3)
    end function get_pdim_interp

    module pure function get_kfromto(self) result(kfromto)
        class(polarft_calc), intent(in) :: self
        integer :: kfromto(2)
    end function get_kfromto

    module pure integer function get_pftsz(self)
        class(polarft_calc), intent(in) :: self
    end function get_pftsz

    module function get_rot(self, roind) result(rot)
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: roind
        real(sp) :: rot
    end function get_rot

    module function get_roind(self, rot) result(ind)
        class(polarft_calc), intent(in) :: self
        real(sp),            intent(in) :: rot
        integer :: ind
    end function get_roind

    module pure integer function get_roind_fast(self, psi)
        class(polarft_calc), intent(in) :: self
        real,                intent(in) :: psi
    end function get_roind_fast

    module pure real function get_dang(self)
        class(polarft_calc), intent(in) :: self
    end function get_dang

    module pure function get_coord(self, rot, k) result(xy)
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: rot, k
        real(sp) :: xy(2)
    end function get_coord

    module subroutine get_polar_coords(self, dim, coords)
        class(polarft_calc), intent(in)  :: self
        integer,             intent(in)  :: dim
        real(sp),            intent(out) :: coords(self%kfromto(1):self%kfromto(2),self%pftsz)
    end subroutine get_polar_coords

    module subroutine get_ref_pft(self, iref, iseven, pft)
        class(polarft_calc), intent(in)    :: self
        integer,             intent(in)    :: iref
        logical,             intent(in)    :: iseven
        complex(sp),         intent(inout) :: pft(self%pftsz,self%kfromto(1):self%kfromto(2))
    end subroutine get_ref_pft

    module subroutine get_ptcl_pft(self, iptcl, pft)
        class(polarft_calc), intent(in)    :: self
        integer,             intent(in)    :: iptcl
        complex(sp),         intent(inout) :: pft(self%pftsz,self%kfromto(1):self%kfromto(2))
    end subroutine get_ptcl_pft

    module subroutine get_ptcl_ctfmat(self, iptcl, ctfmat)
        class(polarft_calc), intent(in)    :: self
        integer,             intent(in)    :: iptcl
        real(sp),            intent(inout) :: ctfmat(self%pftsz,self%kfromto(1):self%kfromto(2))
    end subroutine get_ptcl_ctfmat

    module subroutine get_sigma2_weights(self, wk)
        class(polarft_calc),   intent(in)  :: self
        real(sp), allocatable, intent(out) :: wk(:,:)
    end subroutine get_sigma2_weights

    module subroutine get_ptcl_line(self, iptcl, irot, line)
        class(polarft_calc), intent(in)    :: self
        integer,             intent(in)    :: iptcl, irot
        complex(sp),         intent(inout) :: line(self%kfromto(1):self%kfromto(2))
    end subroutine get_ptcl_line

    module pure integer function get_nrefs(self)
        class(polarft_calc), intent(in) :: self
    end function get_nrefs

    module logical function exists(self)
        class(polarft_calc), intent(in) :: self
    end function exists

    module logical function ptcl_iseven(self, iptcl)
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: iptcl
    end function ptcl_iseven

    module integer function get_nptcls(self)
        class(polarft_calc), intent(in) :: self
    end function get_nptcls

    module subroutine get_pinds(self, pinds)
        class(polarft_calc),  intent(in)  :: self
        integer, allocatable, intent(out) :: pinds(:)
    end subroutine get_pinds

    module pure logical function is_with_ctf( self )
        class(polarft_calc), intent(in) :: self
    end function is_with_ctf

    module function allocate_pft( self ) result( pft )
        class(polarft_calc), intent(in) :: self
        complex(sp), allocatable :: pft(:,:)
    end function allocate_pft

    module pure subroutine get_precalc_objfun_vals(self, ind, ithr, vals)
        class(polarft_calc), intent(in)  :: self
        integer,             intent(in)  :: ind, ithr
        real,                intent(out) :: vals(self%nrots)
    end subroutine get_precalc_objfun_vals

    ! ===== CTF =====

    module subroutine create_polar_absctfmats(self, spproj, oritype, pfromto)
        class(polarft_calc),         intent(inout) :: self
        class(sp_project), target,   intent(inout) :: spproj
        character(len=*),            intent(in)    :: oritype
        integer,           optional, intent(in)    :: pfromto(2)
    end subroutine create_polar_absctfmats

    ! ===== GEOM (rotation & shift of matrices) =====

    module subroutine gen_shmat4aln(self, ithr, shift, shmat)
        class(polarft_calc),  intent(inout) :: self
        integer,              intent(in)    :: ithr
        real(sp),             intent(in)    :: shift(2)
        complex(sp), pointer, intent(inout) :: shmat(:,:)
    end subroutine gen_shmat4aln

    module subroutine gen_shmat4aln_8(self, ithr, shift_8, shmat_8)
        class(polarft_calc),  intent(inout) :: self
        integer,              intent(in)    :: ithr
        real(dp),             intent(in)    :: shift_8(2)
        complex(dp), pointer, intent(inout) :: shmat_8(:,:)
    end subroutine gen_shmat4aln_8

    module subroutine mirror_ref_bank(self, refs, partners, frame_angles)
        class(polarft_calc), intent(inout) :: self
        complex(sp),         intent(inout) :: refs(:,:,:)
        integer,             intent(in)    :: partners(:)
        real,                intent(in)    :: frame_angles(:)
    end subroutine mirror_ref_bank

    module subroutine shift_ptcl( self, iptcl, shvec)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
        real(sp),            intent(in)    :: shvec(2)
    end subroutine shift_ptcl

    module pure subroutine mirror_ref_pft_by_pft( self, pft, pftm )
        class(polarft_calc), intent(in)  :: self
        complex(sp),         intent(in)  :: pft(1:self%pftsz, self%kfromto(1):self%interpklim)
        complex(sp),         intent(out) :: pftm(1:self%pftsz, self%kfromto(1):self%interpklim)
    end subroutine mirror_ref_pft_by_pft

    module pure subroutine mirror_ref_pft_by_ind( self, iref )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref
    end subroutine mirror_ref_pft_by_ind

    module subroutine rotate_ref_8(self, pft, irot, pft_rot)
        class(polarft_calc), intent(in)  :: self
        complex(dp),         intent(in)  :: pft(self%pftsz,self%kfromto(1):self%kfromto(2))
        integer,             intent(in)  :: irot
        complex(dp),         intent(out) :: pft_rot(self%pftsz,self%kfromto(1):self%kfromto(2))
    end subroutine rotate_ref_8

    module subroutine rotate_ptcl(self, i, irot, pft_rot)
        class(polarft_calc), intent(in)  :: self
        integer,             intent(in)  :: i, irot
        complex(sp),         intent(out) :: pft_rot(self%pftsz,self%kfromto(1):self%interpklim)
    end subroutine rotate_ptcl

    module subroutine rotate_ctf(self, i, irot, ctf_rot)
        class(polarft_calc), intent(in)  :: self
        integer,             intent(in)  :: i, irot
        real(sp),            intent(out) :: ctf_rot(self%pftsz,self%kfromto(1):self%interpklim)
    end subroutine rotate_ctf

    ! ===== MEMO  =====

    module subroutine memoize_sqsum_ptcl(self, iptcl)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
    end subroutine memoize_sqsum_ptcl

    module subroutine memoize_sigma2_weights(self)
        class(polarft_calc), intent(inout) :: self
    end subroutine memoize_sigma2_weights

    module function wsqsum_ptcl_now(self, iptcl) result(wsq)
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: iptcl
        real(dp) :: wsq
    end function wsqsum_ptcl_now

    module subroutine memoize_ptcls(self)
        class(polarft_calc), intent(inout) :: self
    end subroutine memoize_ptcls

    module subroutine check_ptcl_memo(self)
        class(polarft_calc), intent(in) :: self
    end subroutine check_ptcl_memo

    module subroutine check_euclid_weights(self)
        class(polarft_calc), intent(in) :: self
    end subroutine check_euclid_weights

    module subroutine bump_ptcl_gen(self)
        class(polarft_calc), intent(inout) :: self
    end subroutine bump_ptcl_gen

    module subroutine memoize_refs( self, eulspace )
        class(polarft_calc),   intent(inout) :: self
        class(oris), optional, intent(in)    :: eulspace
    end subroutine memoize_refs

    module subroutine memoize_shifted_ptcl(self, iptcl, shift, bank)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
        real(sp),            intent(in)    :: shift(2)
        complex(sp),         intent(out)   :: bank(:,:)
    end subroutine memoize_shifted_ptcl

    module subroutine alloc_memo_ptcls(self)
        class(polarft_calc), intent(inout) :: self
    end subroutine alloc_memo_ptcls

    module subroutine alloc_memo_refs(self)
        class(polarft_calc), intent(inout) :: self
    end subroutine alloc_memo_refs

    module subroutine allocate_memo_workspace(self, nmany_refs)
        class(polarft_calc), intent(inout) :: self
        integer, optional,   intent(in)    :: nmany_refs
    end subroutine allocate_memo_workspace

    module subroutine kill_memo_ptcls(self)
        class(polarft_calc), intent(inout) :: self
    end subroutine kill_memo_ptcls

    module subroutine kill_memo_refs(self)
        class(polarft_calc), intent(inout) :: self
    end subroutine kill_memo_refs

    module subroutine kill_memo_workspace(self)
        class(polarft_calc), intent(inout) :: self
    end subroutine kill_memo_workspace

    ! ===== CORR  =====

    module subroutine calc_frc(self, iref, iptcl, irot, shvec, frc)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl, irot
        real(sp),            intent(in)    :: shvec(2)
        real(sp),            intent(out)   :: frc(self%kfromto(1):self%kfromto(2))
    end subroutine calc_frc

    module subroutine gen_objfun_vals(self, iref, iptcl, shift, vals)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        real(sp),            intent(in)    :: shift(2)
        real(sp),            intent(out)   :: vals(self%nrots)
    end subroutine gen_objfun_vals

    module subroutine gen_objfun_vals_bank(self, iref, iptcl, bank, vals)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        complex(sp),         intent(in)    :: bank(:,:)
        real(sp),            intent(out)   :: vals(self%nrots)
    end subroutine gen_objfun_vals_bank

    module subroutine gen_euclid_dists(self, iref, iptcl, shift, dists)
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl
        real(sp),                    intent(in)    :: shift(2)
        real(sp),                    intent(out)   :: dists(self%nrots)
    end subroutine gen_euclid_dists

    module subroutine gen_euclid_dists_bank(self, iref, iptcl, bank, dists)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        complex(sp),         intent(in)    :: bank(:,:)
        real(sp),            intent(out)   :: dists(self%nrots)
    end subroutine gen_euclid_dists_bank

    module subroutine gen_posterior_val(self, iref, iptcl, shift, temp, dist, irot, dmin)
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: iref, iptcl
        real(sp),                      intent(in)    :: shift(2), temp
        real(sp),                      intent(out)   :: dist
        integer,                       intent(out)   :: irot
        real(sp),            optional, intent(out)   :: dmin
    end subroutine gen_posterior_val

    module subroutine gen_posterior_val_bank(self, iref, iptcl, bank, temp, dist, irot, dmin)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        complex(sp),         intent(in)    :: bank(:,:)
        real(sp),            intent(in)    :: temp
        real(sp),            intent(out)   :: dist
        integer,             intent(out)   :: irot
        real(sp), optional,  intent(out)   :: dmin
    end subroutine gen_posterior_val_bank

    ! acc(p) = sum_k conj(g(k,p)) t(k,p) over n shell terms of the bins 1..np: the sums of the memo kernels as one
    ! dot product per bin of reference terms g and particle terms t (simple_polarft_corr.f90)
    module subroutine term_sums( n, np, g, ldg, t, ldt, acc )
        integer,     intent(in)    :: n, np, ldg, ldt
        complex(sp), intent(in)    :: g(ldg,*), t(ldt,*)
        complex(sp), intent(inout) :: acc(np)
    end subroutine term_sums

    ! the tail the per-pair Euclidean kernels and the block kernel share: the distances from a pair's inverse
    ! transform and the posterior draw over them (simple_polarft_corr.f90)
    module subroutine euclid_dists_from_crvec( n, r, norm, dists )
        integer,  intent(in)  :: n
        real(sp), intent(in)  :: r(n)
        real(dp), intent(in)  :: norm
        real(sp), intent(out) :: dists(n)
    end subroutine euclid_dists_from_crvec

    module subroutine draw_posterior_rvec( self, ithr, r, norm, temp, u, dist, irot )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: ithr
        real(sp),            intent(in)    :: r(self%nrots)
        real(dp),            intent(in)    :: norm, u
        real(sp),            intent(in)    :: temp
        real(sp),            intent(out)   :: dist
        integer,             intent(out)   :: irot
    end subroutine draw_posterior_rvec

    module subroutine gen_best_objfun_val(self, iref, iptcl, shift, dist, irot)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        real(sp),            intent(in)    :: shift(2)
        real(sp),            intent(out)   :: dist
        integer,             intent(out)   :: irot
    end subroutine gen_best_objfun_val

    module subroutine gen_prob_objfun_val(self, iref, iptcl, shift, athres_ub, prob_athres, dist, irot, pvec_sorted, sorted_inds)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        real(sp),            intent(in)    :: shift(2)
        real(sp),            intent(in)    :: athres_ub, prob_athres
        real(sp),            intent(out)   :: dist
        integer,             intent(out)   :: irot
        real(sp),            intent(inout) :: pvec_sorted(self%nrots)
        integer,             intent(inout) :: sorted_inds(self%nrots)
    end subroutine gen_prob_objfun_val

    module subroutine gen_prob_power_objfun_val(self, iref, iptcl, shift, power, nsample, dist, corr, irot,&
        &pvec_sorted, sorted_inds)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl, nsample
        real(sp),            intent(in)    :: shift(2)
        real(sp),            intent(in)    :: power
        real(sp),            intent(out)   :: dist, corr
        integer,             intent(out)   :: irot
        real(sp),            intent(inout) :: pvec_sorted(self%nrots)
        integer,             intent(inout) :: sorted_inds(self%nrots)
    end subroutine gen_prob_power_objfun_val

    module subroutine gen_corrs(self, iref, iptcl, shift, cc)
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl
        real(sp),                    intent(in)    :: shift(2)
        real(sp),                    intent(out)   :: cc(self%nrots)
    end subroutine gen_corrs

    module subroutine gen_euclids(self, iref, iptcl, shift, euclids)
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl
        real,                        intent(in)    :: shift(2)
        real(sp),                    intent(out)   :: euclids(self%nrots)
    end subroutine gen_euclids

    module subroutine gen_best_euclid_val(self, iref, iptcl, shift, dist, irot)
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl
        real(sp),                    intent(in)    :: shift(2)
        real(sp),                    intent(out)   :: dist
        integer,                     intent(out)   :: irot
    end subroutine gen_best_euclid_val

    ! the Euclidean loss at the best in-plane rotation against the OTHER half's reference, with the
    ! particle's own noise weights (prob_post_diag: the posterior against a reference it did not enter)
    module subroutine gen_best_euclid_val_cross(self, iref, iptcl, shift, dist, irot)
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl
        real(sp),                    intent(in)    :: shift(2)
        real(sp),                    intent(out)   :: dist
        integer,                     intent(out)   :: irot
    end subroutine gen_best_euclid_val_cross

    ! the Euclidean loss at one grid rotation and shift (the kernel's frame), own or other slot
    module subroutine gen_euclid_val_at(self, iref, iptcl, shift, irot, dist, cross)
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: iref, iptcl, irot
        real(sp),                      intent(in)    :: shift(2)
        real(sp),                      intent(out)   :: dist
        logical,             optional, intent(in)    :: cross
    end subroutine gen_euclid_val_at

    ! the Euclidean loss of a bank entry at its best grid rotation, own or other slot
    module subroutine gen_best_euclid_val_bank(self, iref, iptcl, bank, dist, irot, cross)
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: iref, iptcl
        complex(sp),                   intent(in)    :: bank(:,:)
        real(sp),                      intent(out)   :: dist
        integer,                       intent(out)   :: irot
        logical,             optional, intent(in)    :: cross
    end subroutine gen_best_euclid_val_bank

    ! the Euclidean loss of a bank entry at one grid rotation, own or other slot
    module subroutine gen_euclid_val_at_bank(self, iref, iptcl, bank, irot, dist, cross)
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: iref, iptcl, irot
        complex(sp),                   intent(in)    :: bank(:,:)
        real(sp),                      intent(out)   :: dist
        logical,             optional, intent(in)    :: cross
    end subroutine gen_euclid_val_at_bank

    ! whether the two half slots of reference iref hold the same section
    module logical function ref_slots_identical(self, iref)
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: iref
    end function ref_slots_identical

    ! the temperature of particle iptcl's posterior draws (the probability tables)
    module real function ptcl_posterior_temp(self, iptcl)
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: iptcl
    end function ptcl_posterior_temp

    module subroutine gen_prob_euclid_val(self, iref, iptcl, shift, athres_ub, prob_athres, dist, irot, pvec_sorted, sorted_inds)
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl
        real(sp),                    intent(in)    :: shift(2)
        real(sp),                    intent(in)    :: athres_ub, prob_athres
        real(sp),                    intent(out)   :: dist
        integer,                     intent(out)   :: irot
        real(sp),                    intent(inout) :: pvec_sorted(self%nrots)
        integer,                     intent(inout) :: sorted_inds(self%nrots)
    end subroutine gen_prob_euclid_val

    module subroutine gen_prob_power_euclid_val(self, iref, iptcl, shift, power, nsample, dist, corr, irot,&
        &pvec_sorted, sorted_inds)
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl, nsample
        real(sp),                    intent(in)    :: shift(2)
        real(sp),                    intent(in)    :: power
        real(sp),                    intent(out)   :: dist, corr
        integer,                     intent(out)   :: irot
        real(sp),                    intent(inout) :: pvec_sorted(self%nrots)
        integer,                     intent(inout) :: sorted_inds(self%nrots)
    end subroutine gen_prob_power_euclid_val

    module real(dp) function gen_corr_for_rot_8_noshift( self, iref, iptcl, irot )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl, irot
    end function gen_corr_for_rot_8_noshift

    module real(dp) function gen_corr_for_rot_8_shifted( self, iref, iptcl, shvec, irot )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl
        real(dp),                    intent(in)    :: shvec(2)
        integer,                     intent(in)    :: irot
    end function gen_corr_for_rot_8_shifted

    module real(dp) function gen_corr_cc_for_rot_8_noshift( self, pft_ref, i, irot )
        class(polarft_calc),  intent(inout) :: self
        complex(dp), pointer, intent(inout) :: pft_ref(:,:)
        integer,              intent(in)    :: i, irot
    end function gen_corr_cc_for_rot_8_noshift

    module real(dp) function gen_corr_cc_for_rot_8_shifted( self, pft_ref, i, shvec, irot )
        class(polarft_calc), target,  intent(inout) :: self
        complex(dp),         pointer, intent(inout) :: pft_ref(:,:)
        integer,                      intent(in)    :: i, irot
        real(dp),                     intent(in)    :: shvec(2)
    end function gen_corr_cc_for_rot_8_shifted

    module real(dp) function gen_euclid_for_rot_8_noshift( self, pft_ref, iptcl, irot )
        class(polarft_calc), target,  intent(inout) :: self
        complex(dp),         pointer, intent(inout) :: pft_ref(:,:)
        integer,                      intent(in)    :: iptcl, irot
    end function gen_euclid_for_rot_8_noshift

    module real(dp) function gen_euclid_for_rot_8_shifted( self, pft_ref, iptcl, shvec, irot )
        class(polarft_calc), target,  intent(inout) :: self
        complex(dp),         pointer, intent(inout) :: pft_ref(:,:)
        integer,                      intent(in)    :: iptcl, irot
        real(dp),                     intent(in)    :: shvec(2)
    end function gen_euclid_for_rot_8_shifted

    module subroutine gen_raw_euclid_grad_for_rot_8(self, iref, iptcl, shvec, irot, f, grad)
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl, irot
        real(dp),                    intent(in)    :: shvec(2)
        real(dp),                    intent(out)   :: f, grad(2)
    end subroutine gen_raw_euclid_grad_for_rot_8

    module subroutine gen_raw_euclid_grad_at_angle(self, iref, iptcl, shvec, rotind_frac, f, grad)
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl
        real(dp),                    intent(in)    :: shvec(2), rotind_frac
        real(dp),                    intent(out)   :: f, grad(3)
    end subroutine gen_raw_euclid_grad_at_angle

    module subroutine gen_corr_grad_at_angle(self, iref, iptcl, shvec, rotind_frac, f, grad)
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl
        real(dp),                    intent(in)    :: shvec(2), rotind_frac
        real(dp),                    intent(out)   :: f, grad(3)
    end subroutine gen_corr_grad_at_angle

    module subroutine gen_shift_curv_for_rot_8_aln( self, iref, iptcl, shvec, irot, f, grad, curv )
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: iref, iptcl, irot
        real(dp),                      intent(in)    :: shvec(2)
        real(dp),                      intent(out)   :: f, grad(2)
        real(dp),            optional, intent(out)   :: curv(2,2)
    end subroutine gen_shift_curv_for_rot_8_aln

    module subroutine load_ref_joint_curv_8( self, iref, iptcl )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl
    end subroutine load_ref_joint_curv_8

    module subroutine gen_joint_curv_at_angle( self, iref, iptcl, shvec, rotind_frac, curv )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl
        real(dp),                    intent(in)    :: shvec(2), rotind_frac
        real(dp),                    intent(out)   :: curv(3,3)
    end subroutine gen_joint_curv_at_angle

    module subroutine gen_sect_euclid_inframe( self, iptcl, sect, dsect, shvec, rotind_frac, f, grad, curv )
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: iptcl
        complex(sp),                   intent(in)    :: sect(self%pftsz,self%kfromto(1):self%kfromto(2))
        complex(sp),                   intent(in)    :: dsect(self%pftsz,self%kfromto(1):self%kfromto(2),3)
        real(dp),                      intent(in)    :: shvec(2), rotind_frac
        real(dp),                      intent(out)   :: f, grad(5)
        real(dp),            optional, intent(out)   :: curv(5,5)
    end subroutine gen_sect_euclid_inframe

    module subroutine gen_corr_cc_grad_for_rot_8( self, pft_ref, i, shvec, irot, f, grad)
        class(polarft_calc), target,  intent(inout) :: self
        complex(dp),         pointer, intent(inout) :: pft_ref(:,:)
        integer,                      intent(in)    :: i, irot
        real(dp),                     intent(in)    :: shvec(2)
        real(dp),                     intent(out)   :: f, grad(2)
    end subroutine gen_corr_cc_grad_for_rot_8

    module subroutine gen_euclid_grad_for_rot_8(self, pft_ref, iptcl, shvec, irot, f, grad)
        class(polarft_calc), target,  intent(inout) :: self
        complex(dp),         pointer, intent(inout) :: pft_ref(:,:)
        integer,                      intent(in)    :: iptcl, irot
        real(dp),                     intent(in)    :: shvec(2)
        real(dp),                     intent(out)   :: f, grad(2)
    end subroutine gen_euclid_grad_for_rot_8

    module subroutine load_ref_aln_8( self, iref, iptcl )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
    end subroutine load_ref_aln_8

    module real(dp) function gen_corr_for_rot_8_aln( self, iref, iptcl, shvec, irot )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl, irot
        real(dp),                    intent(in)    :: shvec(2)
    end function gen_corr_for_rot_8_aln

    module subroutine gen_corr_grad_for_rot_8_aln( self, iref, iptcl, shvec, irot, f, grad )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iref, iptcl, irot
        real(dp),                    intent(in)    :: shvec(2)
        real(dp),                    intent(out)   :: f, grad(2)
    end subroutine gen_corr_grad_for_rot_8_aln

    module subroutine gen_sigma_contrib(self, iref, iptcl, shvec, irot, sigma_contrib, ref_pow, ptcl_pow, v)
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: iref, iptcl, irot
        real(sp),                      intent(in)    :: shvec(2)
        real(sp),                      intent(out)   :: sigma_contrib(self%kfromto(1):self%kfromto(2))
        real(sp),            optional, intent(out)   :: ref_pow(self%kfromto(1):self%kfromto(2))
        real(sp),            optional, intent(out)   :: ptcl_pow(self%kfromto(1):self%kfromto(2))
        real(sp),            optional, intent(out)   :: v
    end subroutine gen_sigma_contrib

    module subroutine gen_sigma_contrib_sect( self, iptcl, sect, shvec, irot, sigma_contrib )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: iptcl
        complex(sp),                 intent(in)    :: sect(self%pftsz,self%kfromto(1):self%kfromto(2))
        real(sp),                    intent(in)    :: shvec(2)
        integer,                     intent(in)    :: irot
        real(sp),                    intent(out)   :: sigma_contrib(self%kfromto(1):self%kfromto(2))
    end subroutine gen_sigma_contrib_sect

    module subroutine gen_many_objfun_vals( self, nr, irefs, iptcl, shift )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: nr
        integer,             intent(in)    :: irefs(nr)
        integer,             intent(in)    :: iptcl
        real(sp),            intent(in)    :: shift(2)
    end subroutine gen_many_objfun_vals

    module subroutine gen_many_euclids( self, nr, irefs, iptcl, shift )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: nr
        integer,                     intent(in)    :: irefs(nr)
        integer,                     intent(in)    :: iptcl
        real(sp),                    intent(in)    :: shift(2)
    end subroutine gen_many_euclids

    ! ===== BLOCK: simple_polarft_block.f90

    module subroutine new_block_work( self, nthr_team, plan_flags )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: nthr_team
        integer(c_int),      intent(in)    :: plan_flags
    end subroutine new_block_work

    module subroutine kill_block_work( self )
        class(polarft_calc), intent(inout) :: self
    end subroutine kill_block_work

    module subroutine score_block_posterior( self, nb, iptcls, nr, irefs, temps, dists, irots, banks, l_bank, dmins )
        class(polarft_calc),   intent(inout) :: self
        integer,               intent(in)    :: nb, nr
        integer,               intent(in)    :: iptcls(nb), irefs(nr)
        real(sp),              intent(in)    :: temps(nb)
        real(sp),              intent(out)   :: dists(nr,nb)
        integer,               intent(out)   :: irots(nr,nb)
        complex(sp), optional, intent(in)    :: banks(:,:,:)
        logical,     optional, intent(in)    :: l_bank(nb)
        real(sp),    optional, intent(out)   :: dmins(nr,nb)
    end subroutine score_block_posterior

    ! ===== SHIFT MAP: simple_polarft_shiftmap.f90

    module subroutine new_shiftmap( self, imap, rho, nalpha, kstop )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: imap
        real(dp),            intent(in)    :: rho(:)
        integer,             intent(in)    :: nalpha, kstop
    end subroutine new_shiftmap

    module subroutine setup_shiftmaps( self, sigma_px, radius_px, radius_win, prior_w, k_joint_inpl_screen, k_centre )
        class(polarft_calc), intent(inout) :: self
        real(dp),            intent(in)    :: sigma_px, radius_px, radius_win
        real(dp),            intent(out)   :: prior_w
        integer,             intent(out)   :: k_joint_inpl_screen
        integer, optional,   intent(out)   :: k_centre
    end subroutine setup_shiftmaps

    module subroutine kill_shiftmap( self )
        class(polarft_calc), intent(inout) :: self
    end subroutine kill_shiftmap

    module subroutine kill_one_shiftmap( self, imap )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: imap
    end subroutine kill_one_shiftmap

    module logical function has_shiftmap( self, imap )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap
    end function has_shiftmap

    module subroutine shiftmap_dims( self, imap, nrho, nalpha )
        class(polarft_calc), intent(in)  :: self
        integer,             intent(in)  :: imap
        integer,             intent(out) :: nrho, nalpha
    end subroutine shiftmap_dims

    module function shiftmap_shift( self, imap, irho, ialpha ) result( s )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap, irho, ialpha
        real(dp) :: s(2)
    end function shiftmap_shift

    module real(dp) function shiftmap_cell_area( self, imap, irho )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap, irho
    end function shiftmap_cell_area

    module function wsqsum_ptcl_band( self, iptcl, kstop ) result( wsq )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: iptcl, kstop
        real(dp) :: wsq
    end function wsqsum_ptcl_band

    module subroutine gen_shiftmap( self, imap, iref, iptcl )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap, iref, iptcl
    end subroutine gen_shiftmap

    module real(dp) function shiftmap_cross( self, imap, irot, irho, alpha )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap, irot, irho
        real(dp),            intent(in) :: alpha
    end function shiftmap_cross

    module subroutine shiftmap_objfun_grid( self, imap, vals )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap
        real(sp),                    intent(out)   :: vals(:,:,:)
    end subroutine shiftmap_objfun_grid

    module subroutine shiftmap_prior( self, imap, prior_w, lse_prior, logp0 )
        class(polarft_calc), intent(in)  :: self
        integer,             intent(in)  :: imap
        real(dp),            intent(in)  :: prior_w
        real(dp),            intent(out) :: lse_prior, logp0
    end subroutine shiftmap_prior

    module subroutine shiftmap_draw( self, imap, temp, prior_w, lse_prior, l_greedy, irot, irho, ialpha, loss, logz,&
        &temp_phys, sdev, width_cutoff, ordinal )
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: imap
        real(dp),                      intent(in)    :: temp, prior_w, lse_prior
        logical,                       intent(in)    :: l_greedy
        integer,                       intent(out)   :: irot, irho, ialpha
        real(sp),                      intent(out)   :: loss
        real(dp),            optional, intent(out)   :: logz
        real(dp),            optional, intent(in)    :: temp_phys
        real(sp),            optional, intent(out)   :: sdev
        real(sp),            optional, intent(in)    :: width_cutoff
        integer,             optional, intent(in)    :: ordinal
    end subroutine shiftmap_draw

    module subroutine shiftmap_mode( self, imap, temp, prior_w, irot, irho, ialpha, loss, temp_phys, sdev, width_cutoff )
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: imap
        real(dp),                      intent(in)    :: temp, prior_w
        integer,                       intent(out)   :: irot, irho, ialpha
        real(sp),                      intent(out)   :: loss
        real(dp),            optional, intent(in)    :: temp_phys
        real(sp),            optional, intent(out)   :: sdev
        real(sp),            optional, intent(in)    :: width_cutoff
    end subroutine shiftmap_mode

    module subroutine get_shiftmap_profile( self, times, counts, geometry )
        class(polarft_calc), intent(in)  :: self
        real(dp),            intent(out) :: times(6)
        integer(int64),      intent(out) :: counts(8)
        integer, optional,   intent(out) :: geometry(3,NSHIFTMAPS)
    end subroutine get_shiftmap_profile

    ! ===== SHIFT ROWS: simple_polarft_shiftrows.f90

    module subroutine setup_shiftrows( self, imap )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: imap
    end subroutine setup_shiftrows

    module subroutine kill_shiftrows( self )
        class(polarft_calc), intent(inout) :: self
    end subroutine kill_shiftrows

    module subroutine shiftrows_copies( self, imap, iptcl, centre )
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: imap, iptcl
        real(sp),            optional, intent(in)    :: centre(2)
    end subroutine shiftrows_copies

    module subroutine shiftrows_joint_inpl_screen( self, imap, iptcl, nr, irefs, temp, prior_w, temp_phys, irot, xy, loss, sdev )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap, iptcl, nr
        integer,                     intent(in)    :: irefs(nr)
        real(dp),                    intent(in)    :: temp, prior_w, temp_phys
        integer,                     intent(out)   :: irot(nr)
        real(sp),                    intent(out)   :: xy(2,nr), loss(nr), sdev(nr)
    end subroutine shiftrows_joint_inpl_screen

    module subroutine shiftrows_agreement( self, imap, iref, iptcl, maxdiff, ncells, nrots_coin )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap, iref, iptcl
        real(dp),                    intent(out)   :: maxdiff
        integer,                     intent(out)   :: ncells, nrots_coin
    end subroutine shiftrows_agreement

    module subroutine get_shiftrows_profile( self, times, counts, map_pairs, work_bytes )
        class(polarft_calc),      intent(in)  :: self
        real(dp),                 intent(out) :: times(4)
        integer(int64),           intent(out) :: counts(3)
        integer(int64), optional, intent(out) :: map_pairs(NSHIFTMAPS)
        integer(int64), optional, intent(out) :: work_bytes
    end subroutine get_shiftrows_profile

    ! ===== I/O: simple_polarft_ops_io.f90

    module subroutine write_ptcl_pft_range( self, fname, nptcls_total, iwrite_from, iwrite_to )
        class(polarft_calc), intent(in) :: self
        class(string),       intent(in) :: fname
        integer,             intent(in) :: nptcls_total
        integer,             intent(in) :: iwrite_from, iwrite_to
    end subroutine write_ptcl_pft_range

    module subroutine write_ref_pfts( self, fname, iseven )
        class(polarft_calc), intent(in) :: self
        class(string),       intent(in) :: fname
        logical,             intent(in) :: iseven
    end subroutine write_ref_pfts

    module subroutine read_ref_pfts( self, fname, iseven, iref_from )
        class(polarft_calc), intent(inout) :: self
        class(string),       intent(in)    :: fname
        logical,             intent(in)    :: iseven
        integer, optional,   intent(in)    :: iref_from
    end subroutine read_ref_pfts

    ! ===== MATCH (the device's match of a batch, its shift lattices): simple_polarft_match.f90 =====

    module subroutine adopt_matcher( self, device )
        class(polarft_calc),                   intent(inout) :: self
        class(pftc_match_device), allocatable, intent(inout) :: device
    end subroutine adopt_matcher

    module subroutine drop_matcher( self )
        class(polarft_calc), intent(inout) :: self
    end subroutine drop_matcher

    module logical function on_matcher( self )
        class(polarft_calc), intent(in) :: self
    end function on_matcher

    module function describe_matcher( self ) result( line )
        class(polarft_calc), intent(in) :: self
        character(len=:), allocatable :: line
    end function describe_matcher

    module subroutine load_matcher( self, nrefs, irefs, nspace, nstates, nper, projs_ns, sigma_px, radius_disk, status, message )
        class(polarft_calc),           intent(inout) :: self
        integer,                       intent(in)    :: nrefs, irefs(nrefs), nspace, nstates, nper, projs_ns
        real,                          intent(in)    :: sigma_px, radius_disk
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine load_matcher

    module function match_lattice( self, imap ) result( lattice )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap
        type(pftc_shift_lattice) :: lattice
    end function match_lattice

    module subroutine match_terms( self, n, iptcls, nrefs, irefs, imap, icentring, priors, x, wc, scalars, variates )
        class(polarft_calc), intent(in)    :: self
        integer,             intent(in)    :: n, nrefs, iptcls(n), irefs(nrefs), imap, icentring
        real(dp),            intent(in)    :: priors(n)
        real(sp),            intent(inout) :: x(:,:,:,:), wc(:,:,:), scalars(:,:), variates(:,:)
    end subroutine match_terms

    module subroutine match( self, ntiles, tiles, source )
        class(polarft_calc),      intent(inout) :: self
        integer,                  intent(in)    :: ntiles, tiles(:,:)
        class(pftc_match_source), intent(inout) :: source
    end subroutine match

    module subroutine match_hold( self, n, iptcls, pft, ctf )
        class(polarft_calc),           intent(inout) :: self
        integer,                       intent(in)    :: n, iptcls(n)
        class(gpu_array), allocatable, intent(inout) :: pft, ctf
    end subroutine match_hold

    module subroutine set_ptcls_held( self, n, iptcls, powers, pft, ctf, nkh )
        class(polarft_calc),      intent(inout) :: self
        integer,                  intent(in)    :: n, iptcls(n), nkh
        real(sp),                 intent(in)    :: powers(:,:)
        class(gpu_array), target, intent(in)    :: pft, ctf
    end subroutine set_ptcls_held

    module logical function ptcls_held( self )
        class(polarft_calc), intent(in) :: self
    end function ptcls_held

    module subroutine match_held( self, n, iptcls, ih, pft, ctf, nkh, slots, weights )
        class(polarft_calc),       intent(in)  :: self
        integer,                   intent(in)  :: n, iptcls(n), ih
        class(gpu_array), pointer, intent(out) :: pft, ctf
        integer,                   intent(out) :: nkh, slots(n)
        real(sp),                  intent(out) :: weights(:)
    end subroutine match_held

    module logical function match_has_ref( self, iref )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: iref
    end function match_has_ref

    module subroutine match_residuals( self, pft, ctf, nkh, n, slots, iptcls, irefs, irots, shifts, resid )
        class(polarft_calc), intent(inout) :: self
        class(gpu_array),    intent(in)    :: pft, ctf
        integer,             intent(in)    :: nkh, n, slots(n), iptcls(n), irefs(n), irots(n)
        real(sp),            intent(in)    :: shifts(2,n)
        real(sp),            intent(out)   :: resid(self%kfromto(1):self%kfromto(2),n)
    end subroutine match_residuals

    pure module integer function match_screen_shell( kfromto, box, radius )
        integer, intent(in) :: kfromto(2), box
        real,    intent(in) :: radius
    end function match_screen_shell

    pure module integer function hex_shift_count( step, radius )
        real, intent(in) :: step, radius
    end function hex_shift_count

    pure module subroutine hex_shift_lattice( step, radius, lattice )
        real,                     intent(in)  :: step, radius
        type(pftc_shift_lattice), intent(out) :: lattice
    end subroutine hex_shift_lattice

    pure module subroutine match_shift_lattices( kfromto, box, box_crop, pftsz, trs, radius_disk, maps )
        integer,                  intent(in)  :: kfromto(2), box, box_crop, pftsz
        real,                     intent(in)  :: trs, radius_disk
        type(pftc_shift_lattice), intent(out) :: maps(PFTC_NMAPS)
    end subroutine match_shift_lattices

    pure module function match_work_bytes( pftsz, kfromto, box, box_crop, msk_crop, trs, radius_disk, nspace, nstates )&
        &result( nbytes )
        integer, intent(in) :: pftsz, kfromto(2), box, box_crop, nspace, nstates
        real,    intent(in) :: msk_crop, trs, radius_disk
        integer(int64) :: nbytes
    end function match_work_bytes

end interface

interface
    ! white-box tests of the shift-map kernel (submodule simple_polarft_shiftmap_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_polarft_mirr_tests()
    end subroutine run_all_polarft_mirr_tests

    module subroutine run_all_polarft_shiftmap_tests()
    end subroutine run_all_polarft_shiftmap_tests

    ! white-box tests of the rows of shifted particles (submodule simple_polarft_shiftrows_tester, BUILD_TESTS=ON)
    module subroutine run_all_polarft_shiftrows_tests()
    end subroutine run_all_polarft_shiftrows_tests
end interface

! CLASS PARAMETERS/VARIABLES
complex(sp), parameter :: zero = cmplx(0.,0.) ! just a complex zero

end module simple_polarft_calc
