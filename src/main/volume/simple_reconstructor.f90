!@descr: CTF/sigma-weighted Fourier-projection operator and preconditioned
!  conjugate-gradient volume solver of the reconstruct3D PCG backend.
!  Per-particle data is cached once
!  (prep_particles), the particle loops are OpenMP-parallel, and the optional
!  kernelized (Toeplitz) normal operator makes the per-iteration cost independent
!  of the particle count; the matrix-free operator is the exact reference.
module simple_reconstructor
use, intrinsic :: iso_fortran_env, only: int64
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use, intrinsic :: iso_c_binding,   only: c_float, c_float_complex
use simple_core_module_api
use simple_string_utils,      only: log_item, fmt_dec, fmt_sci
use simple_image,             only: image
use simple_timer,             only: clock_count, clock_seconds_since
use simple_ctf,               only: ctf
use simple_cartesian_fourier, only: gather_packed_window
use simple_gridding,          only: kb_stencil_centered_crop_inv_envelope_1d
use simple_rec_lattice,       only: rec_lattice, plane_loc, rim_free, win_wraps, win_below_fold, scatter_window, &
    &rec_fft_measured, rim_row_start, range_k_interval, scatter_window_pair_range, scatter_window_pair_nowrap_range
use simple_defs_volume,       only: REC_DEPOSITION_FLOOR
use simple_rec_device,        only: rec_device
use simple_rec_insert_device, only: rec_insert_setup, INSERT_NPOSE, INSERT_PS_SHX, INSERT_PS_SHY, INSERT_PS_WL, INSERT_PS_CS,&
    &INSERT_PS_DFSUM, INSERT_PS_DFDIFF, INSERT_PS_ANGAST, INSERT_PS_PHSHIFT, INSERT_PS_AMP, INSERT_PS_CTF, INSERT_PS_WEIGHT,&
    &INSERT_PS_PLANE, INSERT_CTF_NONE, INSERT_CTF_SIGNED, INSERT_CTF_ABS
use simple_rec_atomic_prior,  only: rec_atomic_prior
use simple_pcg_solver,        only: pcg_operator, pcg_solver_options, pcg_solver_outcome, pcg_solve, pcg_iterate, &
    &PCG_STOP_INDEFINITE, PCG_XTOL, PCG_RESID_REPLACE, PCG_RHO_FLOOR_FRAC, PCG_RHO_SAMPLED_FRAC
!$ use omp_lib,               only: omp_get_max_threads, omp_get_thread_num
implicit none

public :: reconstructor, pcg_solver_outcome
public :: REC_OP_MATRIXFREE, REC_OP_KERNEL
public :: rec_raw_accum_compatible, read_rec_raw_accum_header, write_raw_records
public :: measure_closed_form_agreement, handle_cold_restart_outcome, report_rec_solve, report_closed_form_agreement
public :: write_closed_form_diagnostics, validate_solved_map
public :: run_all_reconstructor_tests, test_rec_device_operators
public :: reconstructor_accum_bytes, reconstructor_walk_bytes, reconstructor_finalized_bytes
private
#include "simple_local_flags.inc"

integer,           parameter :: REC_OP_MATRIXFREE     = 0   ! reference operator: exact, cost ~ nptcls per iteration
integer,           parameter :: REC_OP_KERNEL         = 1   ! kernelized Toeplitz operator: cost independent of nptcls
! 5: production sums carry no shell weights (up to 4: 1/sigma2 under objfun=euclid, another scale);
! 3: the payload is the h >= 0 half of every m-slice, the wrapped Nyquist mate (lims3(1,1)) as its
! last row; 2 added the applied weight mass and the state weight set identity to the header
integer,           parameter :: REC_RAW_ACCUM_VERSION = 5
integer,           parameter :: REC_RAW_PROV_LEN      = 256
real,              parameter :: REC_SUPPORT_DIV_MIN   = 0.1 ! window floor of the x/window warm-start conversion, see window_div
character(len=16), parameter :: REC_RAW_ACCUM_MAGIC   = 'SIMPLE_REC_RAW05'
! The batch walk (accumulate_walk): a chunk's prepared plane values take at most this many bytes
integer(int64),    parameter :: REC_ACC_CHUNK_BYTES   = 268435456_int64
! the shell sums of D (density_shell_sums): the data scale's bins over every value, the prior's and the floor's over the
! positive ones
integer,           parameter :: DSUM_SCALE = 1, DSUM_PRIOR = 2, DSUM_FLOOR = 3

real, parameter, public :: REC_LAMBDA              = 1.0e-3 ! the Tikhonov coefficient of production reconstructions
! a nonzero start whose initial relative residual exceeds this is discarded
! for a zero start (which has exactly 1.0) before iterating
real, parameter         :: REC_START_MAX_REL_RESID = 1.0
real, parameter         :: LATTICE_OP_TOL          = 1.0e-4 ! an operator's entries are whole numbers within this

! the padded-lattice geometry, the plane disk (lims2, sqlp, padsc), KB window, wrap table, solve support
! and the plane gather and scatter come from rec_lattice
type, extends(rec_lattice) :: reconstructor
    private
    real                                 :: lambda            = 0.0 ! effective absolute coefficient used by apply_normal
    real                                 :: lambda_rel        = 0.0 ! coefficient relative to the weighted data-operator scale
    real                                 :: data_scale        = 0.0 ! deterministic scale derived from raw data-only D
    real                                 :: realspace_diag    = 0.0 ! real-space diagonal of the data operator: mean of D over all native shells (x padsc^2)
    logical                              :: l_lambda_relative = .false.
    ! ---- per-particle inputs, cached once by prep_particles ----
    integer                              :: nptcls            = 0
    integer                              :: nsym              = 1   ! point-group order; 1 = c1 (no replication)
    logical                              :: l_use_ctf         = .false.
    real,                    allocatable :: rotmats(:,:,:)          ! (3,3,nptcls)
    real,                    allocatable :: symmats(:,:,:)          ! (3,3,nsym) point-group operators, symmats(:,:,1)=I
    ! the group as cosets of its operators that map the lattice onto itself: a plane is walked once a coset, and the
    ! lattice's operators are applied to the finished accumulators
    integer                              :: ncos = 1
    integer                              :: nlat = 1
    real,                    allocatable :: cosets(:,:,:)           ! (3,3,ncos) one operator a coset, the identity first
    integer,                 allocatable :: latops(:,:,:)           ! (3,3,nlat) the lattice's operators, the identity first
    logical                              :: l_lat_pending = .false. ! walked planes await the lattice's operators
    type(ctfparams),         allocatable :: ctfparms(:)             ! (nptcls)
    real,                    allocatable :: shifts(:,:)             ! (2,nptcls), pixels
    real,                    allocatable :: inv_sig2(:)             ! (0:R) 1/sigma2 of the half's noise spectrum (1 without one)
    real,                    allocatable :: rsqrt_sig2(:)           ! (0:R) 1/sqrt(sigma2)
    real,                    allocatable :: wts(:)                  ! (nptcls) particle weights: sigma2_i = sigma2/w_i
    real,                    allocatable :: sqrt_wts(:)             ! (nptcls) sqrt(w_i)
    ! ---- lookup tables / work buffers ----
    ! (h,k)-only lookup tables over the fixed lims2 disk, see build_hk_luts
    real,                    allocatable :: spafreqsq_lut(:,:)      ! spatial frequency squared
    real,                    allocatable :: ang_lut(:,:)            ! atan2(k,h) astigmatism angle
    integer,                 allocatable :: shell_lut(:,:)          ! resolution shell index, capped at Rnat
    real,                    allocatable :: env(:,:,:)              ! measured KB instrument envelope, see build_env
    real,                    allocatable :: invenv(:,:,:)           ! its guarded reciprocal, for deapodization
    type(image)                          :: wimg                    ! persistent box^3 work image (keeps its FFTW plans)
    logical                              :: wimg_exists  = .false.
    integer                              :: fft_nthreads = 1        ! threads owned by each persistent FFTW plan
    ! ---- streaming accumulation over particle batches ----
    ! the only particle-dependent state the solve needs; precond, Khat and the RHS derive from them
    ! half accumulators (rec_lattice's hlims and hrow): the rows h >= 0, the Nyquist mate at lims3(1,2), the margin
    ! rows below h = 0 that windows across h = 0 write, and a sink for the taps no reader takes
    real,                    allocatable :: acc_work(:,:,:)         ! sum_i G_i^dagger |T_i|^2
    complex,                 allocatable :: b_work(:,:,:)           ! RHS accumulator
    real,                    allocatable :: b_rhs(:,:,:)            ! folded/deapodized/masked RHS, box^3
    real,                    allocatable :: b_rhs_nosupp(:,:,:)     ! the RHS before the support, kept for regularize_finalized
    logical                              :: l_accum             = .false.
    logical                              :: l_rhs               = .false.
    real(dp)                             :: t_plane_values      = 0.0_dp  ! seconds of the walk's plane-value step since begin_reduction
    integer                              :: reduction_next_part = 1       ! fixed raw-artifact association order
    integer                              :: reduction_nparts    = 0
    integer                              :: reduction_state     = 0
    integer                              :: reduction_eo        = -1
    ! ---- sampling-density preconditioner ----
    real,                    allocatable :: precond(:,:,:)                ! 1/(rho+lambda) on wimg's cmat layout
    logical                              :: l_precond = .false.
    ! ---- kernelized operator ----
    integer                              :: op_mode   = REC_OP_MATRIXFREE
    real,                    allocatable :: Khat(:,:,:)                   ! Gram kernel on wimg's cmat layout, real
    logical                              :: l_kernel = .false.
    ! ---- optional FSC/SSNR quadratic prior ----
    ! requested before D is finalized; the absolute scale is derived from D
    real,                    allocatable :: ml_fsc(:)                     ! independent-half FSC, shells 1:R
    real,                    allocatable :: ml_prior(:,:,:)               ! calibrated padded Fourier diagonal
    real                                 :: ml_tau               = 1.0    ! established ML regularization fudge factor
    real                                 :: ml_hp                = 100.0  ! low-frequency no-prior limit in Angstrom
    logical                              :: l_ml_prior_requested = .false.
    logical                              :: l_ml_prior           = .false.
    real                                 :: precond_ridge        = 0.0    ! atomicity ridge folded into the preconditioner
    ! ---- optional atomicity prior: lambda_A (I - P_G), P_G the projector onto atom kernels ----
    ! the prior object is shared by the two half operators and owned by the caller
    class(rec_atomic_prior), pointer     :: atm                  => null()
    real                                 :: atm_lambda           = 0.0    ! absolute lambda_A = atm_lambda_rel * realspace_diag
    real                                 :: atm_lambda_rel       = 0.0
    logical                              :: l_atm_prior          = .false.
    ! ---- per-phase profiling over a solve: particle loop vs FFT + lattice traffic ----
    logical                              :: l_profile            = .false.
    real(dp)                             :: t_setvol             = 0.0_dp ! pad + forward FFT of the iterate
    real(dp)                             :: t_cmatcp             = 0.0_dp ! get_cmat/set_cmat bulk copies
    real(dp)                             :: t_ploop              = 0.0_dp ! the particle loop proper
    real(dp)                             :: t_fold               = 0.0_dp ! fold + inverse FFT + crop
    real(dp)                             :: t_khat               = 0.0_dp ! kernel pointwise multiply
    real(dp)                             :: t_prec               = 0.0_dp ! apply_precond, whole call
    real(dp)                             :: t_fin_rhs            = 0.0_dp ! RHS fold, deapodization and support
    real(dp)                             :: t_fin_rho            = 0.0_dp ! deterministic rho shell statistics
    real(dp)                             :: t_fin_fold           = 0.0_dp ! fused reciprocal and packed-Khat pass
    real(dp)                             :: t_fin_kernel         = 0.0_dp ! kernel correction, FFT and calibration
    logical                              :: exists               = .false.
  contains
    ! CONSTRUCTOR / DESTRUCTOR
    procedure :: new
    procedure :: kill
    ! SETUP
    procedure          :: prep_particles
    procedure          :: set_particles
    procedure          :: set_sym
    procedure, private :: sym_rots
    procedure, private :: split_group
    procedure          :: apply_lattice_ops
    ! STREAMING SETUP (batch at a time, see begin_accum)
    procedure          :: begin_accum
    procedure          :: begin_reduction
    procedure          :: accumulate_batch
    procedure          :: insert_setup
    procedure          :: insert_poses
    procedure          :: add_device_accum
    procedure          :: project_finalized_rhs
    procedure          :: end_accum
    procedure          :: regularize_finalized
    procedure          :: write_raw_accum
    procedure          :: add_raw_accum
    procedure          :: add_raw_accum_weighted
    procedure          :: scale_raw_accum
    procedure          :: pack_raw_records
    procedure          :: add_raw_records
    procedure, private :: pack_raw_slice
    procedure, private :: add_raw_slice
    procedure, private :: read_add_raw_payload
    procedure, private :: accumulate_walk
    procedure, private :: prepare_chunk
    procedure, private :: range_layout
    procedure, private :: walk_range
    procedure, private, nopass :: sample_loc => row_sample_loc_bound
    procedure, private :: finalize_density_accum
    procedure, private :: density_shell_sums
    procedure, private :: layer_shell_sums
    procedure, private :: finalize_khat
    procedure          :: set_lambda_relative
    procedure          :: set_ml_prior
    procedure          :: set_atomic_prior
    procedure          :: get_atomic_lambda
    procedure          :: fit_atom_amplitudes
    procedure          :: atomic_model_map
    procedure          :: get_solve_support
    procedure, private :: add_ridge
    procedure, private :: build_env
    procedure, private :: build_hk_luts
    procedure, private :: deapod_mul
    procedure, private :: window_mul
    procedure, private :: window_div
    procedure, private :: calibrate_kernel
    procedure          :: set_op_mode
    ! LOW-LEVEL OPERATOR
    procedure :: set_volume
    procedure :: build_transfer
    procedure :: dot_real_volume
    ! HIGH-LEVEL OPERATOR (uses the cached per-particle state)
    procedure :: apply_normal
    procedure, private :: apply_normal_to
    procedure :: apply_normal_matrixfree
    procedure :: apply_normal_kernel
    procedure, private :: apply_normal_kernel_to
    procedure :: apply_adjoint_all
    ! GETTERS
    procedure :: get_lims2
    procedure :: get_nptcls
    procedure :: get_raw_accum
    procedure :: get_plane_value_seconds
    procedure :: get_ml_prior_stats
    procedure :: get_data_scale
    procedure :: get_realspace_diagonal
    procedure :: get_effective_lambda
    ! SOLVER
    procedure          :: solve
    procedure          :: solve_accum
    procedure          :: shrink_by_ml_prior
    procedure          :: unshrink_by_ml_prior
    procedure, private :: ml_shrink_factor
    procedure          :: apply_ml_prior
    procedure          :: apply_preconditioner
    procedure          :: solve_with_cold_restart
    procedure          :: solve_regularized
    procedure, private :: load_device
    ! PROFILING
    procedure          :: reset_profile
    procedure          :: report_profile
    procedure, private :: reset_finalize_profile
    procedure          :: report_finalize_profile
    ! PRIVATE HELPERS
    procedure, private :: absT2_plane
    procedure, private :: plane_values
    procedure, private :: transfer_plane_cmplx
    procedure, private :: fold_and_ifft
    procedure, private :: fold_half_and_ifft
    procedure, private :: apply_precond
    procedure, private :: apply_precond_to
    procedure, private :: ensure_wimg
    procedure, private :: embed_fft
    procedure, private :: ifft_crop
    procedure, private :: update_lambda_from_density
    procedure, private :: build_ml_prior_from_density
    procedure, private :: apply_fourier_diagonal
    procedure, private :: fold_ridges_into_precond
end type reconstructor

! Rank-1 view of a reconstruction operator for the shared PCG engine.
type, extends(pcg_operator) :: reconstructor_adapter
    class(reconstructor), pointer :: client => null()
  contains
    procedure :: size    => reconstruction_vector_size
    procedure :: apply   => reconstruction_vector_apply
    procedure :: precond => reconstruction_vector_precond
    procedure :: dot     => reconstruction_vector_dot
end type reconstructor_adapter

interface
    ! white-box tests (submodule simple_reconstructor_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_reconstructor_tests()
    end subroutine run_all_reconstructor_tests
    module subroutine test_rec_device_operators(device)
        class(rec_device), intent(inout) :: device
    end subroutine
end interface

contains

    ! CONSTRUCTOR

    subroutine new( self, box, smpd, lambda, fft_nthreads )
        class(reconstructor), intent(inout) :: self
        integer,              intent(in)    :: box
        real,                 intent(in)    :: smpd
        real,    optional,    intent(in)    :: lambda
        integer, optional,    intent(in)    :: fft_nthreads
        call self%kill
        self%lambda = 0.0
        if( present(lambda) ) self%lambda = lambda
        self%fft_nthreads = nthr_glob
        if( present(fft_nthreads) ) self%fft_nthreads = max(1, fft_nthreads)
        ! the native box holds the unknown, the padf-times padded lattice every Fourier operation
        ! (centre-pad in, centre-crop out), as in Fourier gridding; native-lattice KB interpolation
        ! is only percent-accurate
        ! (the lattice also sets the full both-sign-h native disk lims2 and padsc)
        call self%new_lattice(box, smpd)
        call self%build_hk_luts
        call self%build_env
        ! c1 default: a single identity operator, replaced by set_sym
        self%nsym = 1
        if( allocated(self%symmats) ) deallocate(self%symmats)
        allocate(self%symmats(3,3,1), source=0.0)
        self%symmats(1,1,1) = 1.0; self%symmats(2,2,1) = 1.0; self%symmats(3,3,1) = 1.0
        call self%split_group(.false.)
        self%exists = .true.
    end subroutine new

    ! (h,k)-only quantities of the fixed lims2 disk (spatial frequency squared,
    ! astigmatism angle, resolution shell), built once instead of per particle
    subroutine build_hk_luts( self )
        class(reconstructor), intent(inout) :: self
        integer :: h, k, R
        R = self%Rnat
        allocate(self%spafreqsq_lut(self%lims2(1,1):self%lims2(1,2), self%lims2(2,1):self%lims2(2,2)))
        allocate(self%ang_lut(      self%lims2(1,1):self%lims2(1,2), self%lims2(2,1):self%lims2(2,2)))
        allocate(self%shell_lut(    self%lims2(1,1):self%lims2(1,2), self%lims2(2,1):self%lims2(2,2)))
        do k = self%lims2(2,1), self%lims2(2,2)
            do h = self%lims2(1,1), self%lims2(1,2)
                self%spafreqsq_lut(h,k) = (real(h)/real(self%box))**2 + (real(k)/real(self%box))**2
                self%ang_lut(h,k)       = atan2(real(k), real(h))
                self%shell_lut(h,k)     = min(nint(sqrt(real(h*h+k*k))), R)
            end do
        end do
    end subroutine build_hk_luts

    ! Separable real-space KB instrument envelope: the gather multiplies the volume
    ! by the window's transform (why gridding deapodizes). The matrix-free operator
    ! applies it twice, H = E T E, so the kernel must bracket its convolution with
    ! the same envelope (~0.19 per axis at the box edge). Exact discrete transform
    ! of the normalized origin stencil (not kbinterpol%instr), separable by construction.
    subroutine build_env( self )
        class(reconstructor), intent(inout) :: self
        real, parameter   :: EPS_DIV = 1.0e-8
        real, allocatable :: inv1d(:)
        real    :: ctrval
        integer :: c, i, j, k
        if( allocated(self%env)    ) deallocate(self%env)
        if( allocated(self%invenv) ) deallocate(self%invenv)
        call kb_stencil_centered_crop_inv_envelope_1d(self%kbwin,self%boxpd,self%box,inv1d)
        ! the padded-period envelope cropped to the native box
        self%env = self%native_deposition_envelope()
        ! normalize so the envelope is unity at the box centre
        c      = self%box/2 + 1
        ctrval = self%env(c,c,c)
        if( abs(ctrval) < EPS_DIV ) ctrval = 1.0
        self%env = self%env / ctrval
        allocate(self%invenv(self%box,self%box,self%box), source=1.0)
        do k = 1, self%box
            do j = 1, self%box
                do i = 1, self%box
                    if( abs(self%env(i,j,k)) < EPS_DIV )then
                        self%invenv(i,j,k) = 0.0
                    else
                        self%invenv(i,j,k) = inv1d(i)*inv1d(j)*inv1d(k)
                    endif
                end do
            end do
        end do
        deallocate(inv1d)
    end subroutine build_env

    ! copy of the open raw accumulators on the full lattice lims3: the stored rows from hlims(1) and the mate at
    ! lims3(1,1), zero elsewhere; test/diagnostic boundary only
    subroutine get_raw_accum( self, b, d )
        class(reconstructor), intent(in)  :: self
        complex, allocatable, intent(out) :: b(:,:,:)
        real,    allocatable, intent(out) :: d(:,:,:)
        integer :: hm
        if( .not. self%l_accum ) THROW_HARD('raw PCG accumulator is not open')
        if( self%l_lat_pending ) THROW_HARD('the lattice operators are not applied yet; get_raw_accum')
        hm = self%lims3(1,2)
        allocate(b(self%lims3(1,1):self%lims3(1,2), &
                   &self%lims3(2,1):self%lims3(2,2), &
                   &self%lims3(3,1):self%lims3(3,2)), source=cmplx(0.,0.))
        allocate(d(self%lims3(1,1):self%lims3(1,2), &
                   &self%lims3(2,1):self%lims3(2,2), &
                   &self%lims3(3,1):self%lims3(3,2)), source=0.)
        b(self%hlims(1):hm-1,:,:)  = self%b_work(self%hlims(1):hm-1,:,:)
        d(self%hlims(1):hm-1,:,:)  = self%acc_work(self%hlims(1):hm-1,:,:)
        b(self%lims3(1,1),:,:)     = self%b_work(hm,:,:)
        d(self%lims3(1,1),:,:)     = self%acc_work(hm,:,:)
    end subroutine get_raw_accum

    ! seconds of the walk's plane-value step since begin_reduction: the worker books them as particle preparation
    real(dp) function get_plane_value_seconds( self ) result( secs )
        class(reconstructor), intent(in) :: self
        secs = self%t_plane_values
    end function get_plane_value_seconds

    ! P_tau summary over its positive bins relative to the calibrated data-only Khat
    ! (|Khat| in the L1 denominator: the finite-support Toeplitz can hold small negative bins)
    subroutine get_ml_prior_stats( self, npositive, positive_min, positive_max, &
        &prior_to_khat_l1, prior_to_khat_rms )
        class(reconstructor), intent(in)  :: self
        integer,              intent(out) :: npositive
        real,                 intent(out) :: positive_min, positive_max, prior_to_khat_l1, prior_to_khat_rms
        real(dp) :: prior_l1, khat_l1, prior_sq, khat_sq
        real     :: pval, kval
        integer  :: i, j, k
        if( .not. self%l_ml_prior ) THROW_HARD('PCG ML prior has not been built')
        if( .not. self%l_kernel ) THROW_HARD('PCG ML prior statistics require finalized Khat')
        npositive   = 0
        positive_min = huge(1.0)
        positive_max = 0.0
        prior_l1 = 0.0_dp
        khat_l1  = 0.0_dp
        prior_sq = 0.0_dp
        khat_sq  = 0.0_dp
        !$omp parallel do collapse(3) default(shared) private(i,j,k,pval,kval) &
        !$omp reduction(+:npositive,prior_l1,khat_l1,prior_sq,khat_sq) &
        !$omp reduction(min:positive_min) reduction(max:positive_max) schedule(static)
        do k = 1, size(self%ml_prior,3)
            do j = 1, size(self%ml_prior,2)
                do i = 1, size(self%ml_prior,1)
                    pval = self%ml_prior(i,j,k)
                    if( pval <= 0.0 ) cycle
                    kval = self%Khat(i,j,k)
                    npositive    = npositive + 1
                    positive_min = min(positive_min, pval)
                    positive_max = max(positive_max, pval)
                    prior_l1 = prior_l1 + real(pval,dp)
                    khat_l1  = khat_l1  + abs(real(kval,dp))
                    prior_sq = prior_sq + real(pval,dp)**2
                    khat_sq  = khat_sq  + real(kval,dp)**2
                end do
            end do
        end do
        !$omp end parallel do
        if( npositive < 1 ) THROW_HARD('PCG ML prior statistics found no positive bins')
        prior_to_khat_l1  = real(prior_l1 / max(khat_l1, DTINY))
        prior_to_khat_rms = real(sqrt(prior_sq / max(khat_sq, DTINY)))
        if( .not. ieee_is_finite(prior_to_khat_l1) .or. .not. ieee_is_finite(prior_to_khat_rms) )then
            THROW_HARD('PCG ML prior-to-kernel statistics are not finite')
        endif
    end subroutine get_ml_prior_stats

    ! lambda as a dimensionless coefficient of the weighted data operator; the absolute
    ! value is derived once raw D is reduced, so workers publish unregularized (B,D)
    subroutine set_lambda_relative( self, lambda_rel )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: lambda_rel
        if( .not. ieee_is_finite(lambda_rel) .or. lambda_rel < 0.0 )then
            THROW_HARD('relative PCG lambda must be finite and non-negative')
        endif
        self%lambda_rel = lambda_rel
        self%data_scale = 0.0
        self%realspace_diag = 0.0
        self%lambda     = 0.0
        self%l_lambda_relative = .true.
    end subroutine set_lambda_relative

    ! request the isotropic FSC/SSNR prior: the FSC sets the shell-wise relative
    ! strength, the absolute scale comes from the finalized D on the master
    subroutine set_ml_prior( self, fsc, tau, hp )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: fsc(:), tau, hp
        if( size(fsc) < 1 ) THROW_HARD('PCG ML prior requires a non-empty FSC')
        if( .not. ieee_is_finite(tau) .or. tau <= 0.0 ) THROW_HARD('PCG ML tau must be finite and positive')
        if( .not. ieee_is_finite(hp) .or. hp <= 0.0 ) THROW_HARD('PCG ML high-pass limit must be finite and positive')
        if( allocated(self%ml_fsc) ) deallocate(self%ml_fsc)
        if( allocated(self%ml_prior) ) deallocate(self%ml_prior)
        allocate(self%ml_fsc(size(fsc)), source=fsc)
        self%ml_tau = tau
        self%ml_hp  = hp
        self%l_ml_prior_requested = .true.
        self%l_ml_prior = .false.
    end subroutine set_ml_prior

    ! Atomicity prior lambda_A (I - P) with lambda_A = lambda_rel * realspace_diag (the data precision per voxel).
    ! P spans free atom amplitudes or the global scale of a fitted B/occupancy/intensity model.
    ! No ML prior beside it; call after end_accum
    subroutine set_atomic_prior( self, prior, lambda_rel )
        class(reconstructor),            intent(inout) :: self
        class(rec_atomic_prior), target, intent(in)    :: prior
        real,                            intent(in)    :: lambda_rel
        if( .not. ieee_is_finite(lambda_rel) .or. lambda_rel < 0.0 ) THROW_HARD('relative atomicity lambda must be finite and non-negative')
        if( self%realspace_diag <= 0.0 ) THROW_HARD('atomicity prior requires the data scale; call after end_accum; set_atomic_prior')
        if( self%l_ml_prior_requested ) THROW_HARD('atomicity prior and ML prior are exclusive; set_atomic_prior')
        if( .not. prior%is_built() ) THROW_HARD('atomicity prior has not been built; set_atomic_prior')
        if( prior%get_box() /= self%box ) THROW_HARD('atomicity prior box differs from the solve box; set_atomic_prior')
        nullify(self%atm)
        self%l_atm_prior    = .false.
        self%atm_lambda_rel = 0.0
        self%atm_lambda     = 0.0
        if( lambda_rel > 0.0 )then
            self%atm            => prior
            self%atm_lambda_rel = lambda_rel
            self%atm_lambda     = lambda_rel * self%realspace_diag
            self%l_atm_prior    = .true.
        endif
        call self%fold_ridges_into_precond
    end subroutine set_atomic_prior

    ! the absolute atomicity coefficient lambda_A (0 when the prior is off)
    pure real function get_atomic_lambda( self )
        class(reconstructor), intent(in) :: self
        get_atomic_lambda = self%atm_lambda
    end function get_atomic_lambda

    ! Per-atom amplitudes fitted to this half's data through its normal operator, c = argmin |A G c - b|^2.
    ! With a fitted model these are diagnostics; the active prior spans that model's single global scale.
    subroutine fit_atom_amplitudes( self, prior, c, maxits, rtol, niters, rel_resid )
        class(reconstructor), target,      intent(inout) :: self
        class(rec_atomic_prior),           intent(in)    :: prior
        real(dp),             allocatable, intent(out)   :: c(:)
        integer,                           intent(in)    :: maxits
        real,                              intent(in)    :: rtol
        integer,                           intent(out)   :: niters
        real,                              intent(out)   :: rel_resid
        real(dp), allocatable :: gb(:)
        type(reconstructor_adapter) :: op
        if( .not. self%l_rhs ) THROW_HARD('end_accum has not been called; fit_atom_amplitudes')
        if( prior%get_box() /= self%box ) THROW_HARD('atomicity prior box differs from the solve box; fit_atom_amplitudes')
        gb = prior%gather(self%b_rhs)
        op%client => self
        call prior%amplitudes(op, gb, c, maxits, rtol, niters, rel_resid)
    end subroutine fit_atom_amplitudes

    ! window * G c, the atom model in the output space of the shipped maps
    function atomic_model_map( self, prior, c ) result( m )
        class(reconstructor),    intent(in) :: self
        class(rec_atomic_prior), intent(in) :: prior
        real(dp),                intent(in) :: c(:)
        real, allocatable :: m(:,:,:)
        m = prior%scatter(c)
        call self%window_mul(m)
    end function atomic_model_map

    ! the hard solve support (1 inside, 0 outside; all ones without a support)
    subroutine get_solve_support( self, supp )
        class(reconstructor), intent(in)  :: self
        real, allocatable,    intent(out) :: supp(:,:,:)
        if( self%l_mask )then
            allocate(supp(self%box,self%box,self%box), source=self%mask)
        else
            allocate(supp(self%box,self%box,self%box), source=1.0)
        endif
    end subroutine get_solve_support

    ! Jacobi term of the atomicity prior lambda_A:
    ! it is not Fourier-diagonal, so lambda_A enters the measured
    ! voxels as c/padsc^2 like the ML prior. Idempotent: the last folded constant is replaced
    subroutine fold_ridges_into_precond( self )
        class(reconstructor), intent(inout) :: self
        real    :: c, denom
        integer :: i, j, k
        if( .not. self%l_precond ) return
        c = 0.0
        if( self%l_atm_prior ) c = c + self%atm_lambda / self%padsc**2
        if( c == self%precond_ridge ) return
        !$omp parallel do collapse(3) default(shared) private(i,j,k,denom) schedule(static)
        do k = 1, size(self%precond,3)
            do j = 1, size(self%precond,2)
                do i = 1, size(self%precond,1)
                    if( self%precond(i,j,k) > 0.0 )then
                        denom = 1.0 / self%precond(i,j,k) - self%precond_ridge + c
                        if( denom > 0.0 ) self%precond(i,j,k) = 1.0 / denom
                    endif
                end do
            end do
        end do
        !$omp end parallel do
        self%precond_ridge = c
    end subroutine fold_ridges_into_precond

    ! the band precision lambda I and, when set, the atomicity prior lambda_A (I - P)
    subroutine add_ridge( self, p, hp )
        class(reconstructor), intent(in)    :: self
        real,                 intent(in)    :: p(self%box,self%box,self%box)
        real,                 intent(inout) :: hp(self%box,self%box,self%box)
        integer :: j, k
        !$omp parallel do collapse(2) default(shared) private(j,k) schedule(static) proc_bind(close)
        do k = 1, self%box
            do j = 1, self%box
                hp(:,j,k) = hp(:,j,k) + self%lambda * p(:,j,k)
            end do
        end do
        !$omp end parallel do
        if( self%l_atm_prior ) call self%atm%apply(self%atm_lambda, p, hp)
    end subroutine add_ridge

    ! multiplies by E^-1, the inverse KB envelope (deapodization). Real images carry
    ! no envelope, so fitting them with A E returns E^-1 x; applying E^-1 on both
    ! sides of the normal operator and once to the RHS makes the solve target x
    ! itself, so the prior acts on x rather than on a rescaled surrogate
    pure subroutine deapod_mul( self, v )
        class(reconstructor), intent(in)    :: self
        real,                 intent(inout) :: v(self%box,self%box,self%box)
        v = v * self%invenv
    end subroutine deapod_mul

    ! x = window*u, the shipped map
    pure subroutine window_mul( self, v )
        class(reconstructor), intent(in)    :: self
        real,                 intent(inout) :: v(self%box,self%box,self%box)
        if( .not. self%l_mask ) return
        v = v * self%window
    end subroutine window_mul

    ! output-space initial guess (x = window*u, every shipped half map) -> CG
    ! variable u = x/window where window >= REC_SUPPORT_DIV_MIN, zero elsewhere.
    ! Projecting with the window instead squared the soft edge on every
    ! warm-started iteration and compounded over a stage. Exact for windowed input;
    ! the floor caps the amplification (1/floor) of content not proportional to
    ! the window (resampling ringing, foreign maps) to the outermost band voxels
    pure subroutine window_div( self, v )
        class(reconstructor), intent(in)    :: self
        real,                 intent(inout) :: v(self%box,self%box,self%box)
        if( .not. self%l_mask ) return
        where( self%window >= REC_SUPPORT_DIV_MIN )
            v = v / self%window
        elsewhere
            v = 0.0
        end where
    end subroutine window_div

    ! the boxpd^3 work image, made on first use by the routines that transform (a worker that only
    ! accumulates never makes it); large lattices get measured FFTW plans, whose wisdom then serves
    ! every later operator of the same size in the process, except under a fixed seed (exact replay)
    subroutine ensure_wimg( self )
        use simple_rnd, only: has_global_seed
        class(reconstructor), intent(inout) :: self
        if( self%wimg_exists ) return
        call self%wimg%new([self%boxpd,self%boxpd,self%boxpd], self%smpd, &
            &wthreads=self%fft_nthreads > 1, fft_nthreads=self%fft_nthreads, &
            &fft_measure=rec_fft_measured(self%boxpd) .and. .not. has_global_seed())
        self%wimg_exists = .true.
    end subroutine ensure_wimg

    ! loads the native volume v centre-padded into wimg's real-space box (zero outside) and
    ! transforms it: wimg's packed transform is then the padded lattice's. In place through the
    ! image's rmat/cmat pointers (get_cmat_ptr states the contract): the copies in and out of
    ! set_rmat/get_cmat/set_cmat/get_rmat, four transforms per PCG iteration, cost more than the
    ! transforms; this routine and ifft_crop are the only places the operator touches the buffers
    subroutine embed_fft( self, v )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: v(self%box,self%box,self%box)
        real(c_float), pointer :: rptr(:,:,:)
        integer :: j, k, o, box, boxpd
        call self%ensure_wimg
        call self%wimg%get_rmat_ptr(rptr)
        o     = self%pad_off
        box   = self%box
        boxpd = self%boxpd
        !$omp parallel do collapse(2) default(shared) private(j,k) schedule(static) proc_bind(close)
        do k = 1, boxpd
            do j = 1, boxpd
                if( k > o .and. k <= o+box .and. j > o .and. j <= o+box )then
                    rptr(1:o,j,k)         = 0.0
                    rptr(o+1:o+box,j,k)   = v(:,j-o,k-o)
                    rptr(o+box+1:boxpd,j,k) = 0.0
                else
                    rptr(:,j,k) = 0.0
                endif
            end do
        end do
        !$omp end parallel do
        call self%wimg%set_ft(.false.)
        call self%wimg%fft()
    end subroutine embed_fft

    ! inverse transforms wimg and crops its real-space box to the native volume v
    subroutine ifft_crop( self, v )
        class(reconstructor), intent(inout) :: self
        real,                 intent(out)   :: v(self%box,self%box,self%box)
        real(c_float), pointer :: rptr(:,:,:)
        integer :: j, k, o, box
        call self%wimg%ifft()
        call self%wimg%get_rmat_ptr(rptr)
        o   = self%pad_off
        box = self%box
        !$omp parallel do collapse(2) default(shared) private(j,k) schedule(static) proc_bind(close)
        do k = 1, box
            do j = 1, box
                v(:,j,k) = rptr(o+1:o+box,o+j,o+k)
            end do
        end do
        !$omp end parallel do
    end subroutine ifft_crop

    ! DESTRUCTOR

    subroutine kill( self )
        class(reconstructor), intent(inout) :: self
        if( self%wimg_exists ) call self%wimg%kill
        if( allocated(self%rotmats)  ) deallocate(self%rotmats)
        if( allocated(self%ctfparms) ) deallocate(self%ctfparms)
        if( allocated(self%shifts)   ) deallocate(self%shifts)
        if( allocated(self%inv_sig2)   ) deallocate(self%inv_sig2)
        if( allocated(self%rsqrt_sig2) ) deallocate(self%rsqrt_sig2)
        if( allocated(self%wts)        ) deallocate(self%wts)
        if( allocated(self%sqrt_wts)   ) deallocate(self%sqrt_wts)
        if( allocated(self%symmats)  ) deallocate(self%symmats)
        if( allocated(self%cosets)   ) deallocate(self%cosets)
        if( allocated(self%latops)   ) deallocate(self%latops)
        if( allocated(self%spafreqsq_lut) ) deallocate(self%spafreqsq_lut)
        if( allocated(self%ang_lut)  ) deallocate(self%ang_lut)
        if( allocated(self%shell_lut)) deallocate(self%shell_lut)
        if( allocated(self%env)      ) deallocate(self%env)
        if( allocated(self%invenv)   ) deallocate(self%invenv)
        if( allocated(self%precond)  ) deallocate(self%precond)
        if( allocated(self%Khat)     ) deallocate(self%Khat)
        if( allocated(self%ml_fsc)   ) deallocate(self%ml_fsc)
        if( allocated(self%ml_prior) ) deallocate(self%ml_prior)
        if( allocated(self%acc_work) ) deallocate(self%acc_work)
        if( allocated(self%b_work)   ) deallocate(self%b_work)
        if( allocated(self%b_rhs)    ) deallocate(self%b_rhs)
        if( allocated(self%b_rhs_nosupp) ) deallocate(self%b_rhs_nosupp)
        self%l_accum = .false.
        self%l_rhs   = .false.
        call self%kill_lattice
        self%lambda = 0.0
        self%lambda_rel = 0.0
        self%data_scale = 0.0
        self%realspace_diag = 0.0
        self%l_lambda_relative = .false.
        self%nptcls = 0
        self%nsym   = 1
        self%ncos   = 1
        self%nlat   = 1
        self%l_lat_pending = .false.
        self%l_use_ctf   = .false.
        self%l_precond   = .false.
        self%l_kernel    = .false.
        self%ml_tau      = 1.0
        self%ml_hp       = 100.0
        self%l_ml_prior_requested = .false.
        self%l_ml_prior  = .false.
        self%precond_ridge      = 0.0
        nullify(self%atm)
        self%atm_lambda     = 0.0
        self%atm_lambda_rel = 0.0
        self%l_atm_prior    = .false.
        self%wimg_exists = .false.
        self%op_mode     = REC_OP_MATRIXFREE
        call self%reset_profile(.false.)
        call self%reset_finalize_profile
        self%exists      = .false.
    end subroutine kill

    ! SETUP

    ! caches the per-particle quantities that do not depend on the iterate from the orientations (rotation
    ! matrices, CTF parameters, shifts; set_particles takes them as arrays) and the noise model
    subroutine prep_particles( self, orientations, use_ctf, inv_sig2, weights )
        class(reconstructor), intent(inout) :: self
        class(oris),          intent(inout) :: orientations
        logical, optional,    intent(in)    :: use_ctf
        real,    optional,    intent(in)    :: inv_sig2(0:) ! 1/sigma2 of the particles' half at shells 0:
        real,    optional,    intent(in)    :: weights(:)
        real,            allocatable :: rotmats(:,:,:), shifts(:,:)
        type(ctfparams), allocatable :: ctfparms(:)
        type(ori) :: e
        integer   :: i, n
        logical   :: l_ctf
        l_ctf = .false.
        if( present(use_ctf) ) l_ctf = use_ctf
        n = orientations%get_noris()
        allocate(rotmats(3,3,n), shifts(2,n), source=0.)
        allocate(ctfparms(n))
        call e%new(.false.)
        do i = 1, n
            call orientations%get_ori(i, e)
            rotmats(:,:,i) = e%get_mat()
            if( l_ctf )then
                ctfparms(i)  = e%get_ctfvars()
                shifts(:,i) = e%get_2Dshift()
            endif
        end do
        call e%kill
        call self%set_particles(rotmats, ctfparms, shifts, l_ctf, inv_sig2, weights)
    end subroutine prep_particles

    ! caches the per-particle quantities that do not depend on the iterate: rotation matrices, CTF parameters and
    ! shifts (used with use_ctf only), and the noise model: the one spectrum sig2(0:) of the half all particles
    ! belong to, and a weight per particle, sigma2_i = sig2/weights(i)
    subroutine set_particles( self, rotmats, ctfparms, shifts, use_ctf, inv_sig2, weights )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: rotmats(:,:,:), shifts(:,:)
        type(ctfparams),      intent(in)    :: ctfparms(:)
        logical,              intent(in)    :: use_ctf
        real, optional,       intent(in)    :: inv_sig2(0:) ! 1/sigma2 of the particles' half at shells 0:
        real, optional,       intent(in)    :: weights(:)
        integer :: R, rtop
        R = self%lims2(1,2)
        self%nptcls = size(rotmats,3)
        if( size(ctfparms) /= self%nptcls .or. size(shifts,2) /= self%nptcls ) THROW_HARD('one pose, CTF and shift per particle; set_particles')
        self%l_use_ctf = use_ctf
        if( allocated(self%rotmats)  ) deallocate(self%rotmats)
        if( allocated(self%ctfparms) ) deallocate(self%ctfparms)
        if( allocated(self%shifts)   ) deallocate(self%shifts)
        if( allocated(self%inv_sig2)   ) deallocate(self%inv_sig2)
        if( allocated(self%rsqrt_sig2) ) deallocate(self%rsqrt_sig2)
        if( allocated(self%wts)        ) deallocate(self%wts)
        if( allocated(self%sqrt_wts)   ) deallocate(self%sqrt_wts)
        self%rotmats  = rotmats
        self%ctfparms = ctfparms
        if( use_ctf )then
            self%shifts = shifts
        else
            allocate(self%shifts(2,self%nptcls), source=0.)
        endif
        allocate(self%inv_sig2(0:R), self%rsqrt_sig2(0:R), source=1.0)
        allocate(self%wts(self%nptcls), self%sqrt_wts(self%nptcls), source=1.0)
        if( present(inv_sig2) )then
            rtop = min(R,ubound(inv_sig2,1))
            self%inv_sig2(0:rtop)   = inv_sig2(0:rtop)
            self%rsqrt_sig2(0:rtop) = sqrt(self%inv_sig2(0:rtop))
        endif
        if( present(weights) )then
            if( size(weights) /= self%nptcls ) THROW_HARD('one weight per particle; set_particles')
            self%wts      = weights
            self%sqrt_wts = sqrt(weights)
        endif
    end subroutine set_particles

    ! point-group operators for coordinate replication: each plane pixel is
    ! scattered at all R_i.S_g; symmats(:,:,1) = I reproduces c1. Call after new
    ! and before begin_accum
    subroutine set_sym( self, pgrpsyms, l_lattice_ops )
        class(reconstructor), intent(inout) :: self
        class(sym),           intent(in)    :: pgrpsyms
        logical, optional,    intent(in)    :: l_lattice_ops ! the caller applies the lattice's operators (apply_lattice_ops)
        integer :: g
        if( allocated(self%symmats) ) deallocate(self%symmats)
        self%nsym = pgrpsyms%get_nsym()
        allocate(self%symmats(3,3,self%nsym), source=0.0)
        do g = 1, self%nsym
            call pgrpsyms%get_sym_rmat(g, self%symmats(:,:,g))
        end do
        if( present(l_lattice_ops) )then
            call self%split_group(l_lattice_ops)
        else
            call self%split_group(.false.)
        endif
    end subroutine set_sym

    ! The group's operators that permute the lattice's axes and their signs (latops), and one operator of each of
    ! their cosets (cosets): every operator is a coset's times a lattice operator
    subroutine split_group( self, l_lattice_ops )
        class(reconstructor), intent(inout) :: self
        logical,              intent(in)    :: l_lattice_ops
        logical :: taken(self%nsym), on_lattice(self%nsym)
        real    :: m(3,3)
        integer :: g, i, j
        if( allocated(self%cosets) ) deallocate(self%cosets)
        if( allocated(self%latops) ) deallocate(self%latops)
        do g = 1, self%nsym
            on_lattice(g) = l_lattice_ops .and. all(abs(self%symmats(:,:,g) - anint(self%symmats(:,:,g))) < LATTICE_OP_TOL)
        end do
        self%nlat = count(on_lattice)
        allocate(self%latops(3,3,self%nlat), self%cosets(3,3,self%nsym))
        i = 0
        do g = 1, self%nsym
            if( .not. on_lattice(g) ) cycle
            i = i + 1
            self%latops(:,:,i) = nint(self%symmats(:,:,g))
        end do
        taken     = .false.
        self%ncos = 0
        do g = 1, self%nsym
            if( taken(g) ) cycle
            self%ncos = self%ncos + 1
            self%cosets(:,:,self%ncos) = self%symmats(:,:,g)
            do i = 1, self%nlat
                m = matmul(self%symmats(:,:,g), real(self%latops(:,:,i)))
                do j = 1, self%nsym
                    if( all(abs(self%symmats(:,:,j) - m) < 10. * LATTICE_OP_TOL) ) taken(j) = .true.
                end do
            end do
        end do
        self%cosets = self%cosets(:,:,1:self%ncos)
        ! operators that do not close into cosets: every one is walked
        if( self%ncos * self%nlat /= self%nsym .or. .not. on_lattice(1) .or. .not. l_lattice_ops )then
            self%ncos   = self%nsym
            self%nlat   = 1
            self%cosets = self%symmats
            deallocate(self%latops)
            allocate(self%latops(3,3,1), source=0)
            self%latops(1,1,1) = 1; self%latops(2,2,1) = 1; self%latops(3,3,1) = 1
        endif
    end subroutine split_group

    ! The lattice's operators applied to the half accumulators of the planes walked so far: a voxel's sum over the
    ! operators' images of it, an image below h = 0 read at its mate. The caller that asked set_sym for them calls it
    ! after its last batch: the accumulators' readers stop before that
    subroutine apply_lattice_ops( self )
        class(reconstructor), intent(inout) :: self
        complex, allocatable :: bsrc(:,:,:)
        real,    allocatable :: dsrc(:,:,:)
        complex :: bsum
        real    :: dsum
        integer :: h, k, m, l, u(3), hm, n, lo
        if( .not. self%l_lat_pending ) return
        self%l_lat_pending = .false.
        if( self%nlat < 2 .or. .not. allocated(self%b_work) ) return
        hm = self%lims3(1,2)
        n  = self%boxpd
        lo = self%wlims(1)
        call move_alloc(self%b_work, bsrc)
        call move_alloc(self%acc_work, dsrc)
        allocate(self%b_work(self%hlims(1):self%hlims(2),self%lims3(2,1):self%lims3(2,2),self%lims3(3,1):self%lims3(3,2)),&
            &self%acc_work(self%hlims(1):self%hlims(2),self%lims3(2,1):self%lims3(2,2),self%lims3(3,1):self%lims3(3,2)))
        !$omp parallel do default(shared) private(h,k,m,l,u,bsum,dsum) schedule(static) proc_bind(close)
        do m = self%lims3(3,1), self%lims3(3,2)
            self%b_work(:,:,m)   = cmplx(0.,0.)
            self%acc_work(:,:,m) = 0.
            do k = self%lims3(2,1), self%lims3(2,2)
                do h = 0, hm
                    bsum = cmplx(0.,0.)
                    dsum = 0.
                    do l = 1, self%nlat
                        u = h * self%latops(1,:,l) + k * self%latops(2,:,l) + m * self%latops(3,:,l)
                        if( u(1) < 0 )then
                            u = -u
                            if( u(2) < lo ) u(2) = u(2) + n
                            if( u(2) > lo + n - 1 ) u(2) = u(2) - n
                            if( u(3) < lo ) u(3) = u(3) + n
                            if( u(3) > lo + n - 1 ) u(3) = u(3) - n
                            bsum = bsum + conjg(bsrc(u(1),u(2),u(3)))
                        else
                            if( u(2) < lo ) u(2) = u(2) + n
                            if( u(2) > lo + n - 1 ) u(2) = u(2) - n
                            if( u(3) < lo ) u(3) = u(3) + n
                            if( u(3) > lo + n - 1 ) u(3) = u(3) - n
                            bsum = bsum + bsrc(u(1),u(2),u(3))
                        endif
                        dsum = dsum + dsrc(u(1),u(2),u(3))
                    end do
                    self%b_work(h,k,m)   = bsum
                    self%acc_work(h,k,m) = dsum
                end do
            end do
        end do
        !$omp end parallel do
        deallocate(bsrc, dsrc)
    end subroutine apply_lattice_ops

    ! the rotations R S_g of the point-group replication of rotation rot, symmats(:,:,1) = I first
    pure function sym_rots( self, rot ) result( rots )
        class(reconstructor), intent(in) :: self
        real,                 intent(in) :: rot(3,3)
        real    :: rots(3,3,self%nsym)
        integer :: g
        do g = 1, self%nsym
            rots(:,:,g) = matmul(rot, self%symmats(:,:,g))
        end do
    end function sym_rots

    subroutine set_op_mode( self, op_mode )
        class(reconstructor), intent(inout) :: self
        integer,              intent(in)    :: op_mode
        if( op_mode == REC_OP_KERNEL .and. .not. self%l_kernel )then
            THROW_HARD('kernelized operator requested before end_accum built the kernel; set_op_mode')
        endif
        self%op_mode = op_mode
    end subroutine set_op_mode

    ! LOW-LEVEL OPERATOR

    ! loads a native box^3 volume, centre-padded and transformed onto the
    ! oversampled lattice; the padding never leaks to callers
    subroutine set_volume( self, v )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: v(self%box,self%box,self%box)
        call self%embed_fft(v)
    end subroutine set_volume

    ! T_i(h,k) = C_i(h,k) S_i(h,k) / sqrt(sigma2_i(shell)), the full complex transfer, with
    ! rsqrt_sig2arr = 1/sqrt(sigma2_i) per shell; needed for the RHS only (absT2_plane serves
    ! the normal operator)
    function build_transfer( self, ctfparms, shift, rsqrt_sig2arr ) result( T )
        class(reconstructor), intent(in) :: self
        type(ctfparams),      intent(in) :: ctfparms
        real,                 intent(in) :: shift(2)
        real, optional,       intent(in) :: rsqrt_sig2arr(0:)
        complex       :: T(self%lims2(1,1):self%lims2(1,2), self%lims2(2,1):self%lims2(2,2))
        type(ctf)     :: tfun
        type(ctfvars) :: ctfvals
        real          :: cval, args, sw, sum_df, diff_df, angast, wl, half_wl2_cs, accc, phc, cterm, df, phsh, s2
        integer       :: h, k, shell
        logical       :: l_ctf, l_flip
        ! ctfflag as image%gen_fplane4rec reads it: NO = no CTF to model, FLIP =
        ! already phase-flipped (a signed CTF would reintroduce the removed phase)
        l_ctf  = ctfparms%ctfflag /= CTFFLAG_NO
        l_flip = ctfparms%ctfflag == CTFFLAG_FLIP
        if( l_ctf )then
            tfun = ctf(ctfparms%smpd, ctfparms%kv, ctfparms%cs, ctfparms%fraca)
            call tfun%init(ctfparms%dfx, ctfparms%dfy, ctfparms%angast)
            ! flat, call-free CTF form of ft_map_ctf_kernel over the both-sign-h disk
            ctfvals     = tfun%get_ctfvars(ctfparms%phshift)
            wl          = ctfvals%wl
            half_wl2_cs = 0.5 * wl * wl * ctfvals%cs
            sum_df      = ctfvals%dfx + ctfvals%dfy
            diff_df     = ctfvals%dfx - ctfvals%dfy
            angast      = ctfvals%angast
            accc        = ctfvals%amp_contr_const
            phc         = ctfvals%phshift
        endif
        T = cmplx(0.,0.)
        !$omp parallel do collapse(2) default(shared) &
        !$omp private(h,k,cval,args,shell,sw,cterm,df,phsh,s2) schedule(static) proc_bind(close)
        do k = self%lims2(2,1), self%lims2(2,2)
            do h = self%lims2(1,1), self%lims2(1,2)
                if( h*h + k*k > self%sqlp ) cycle
                cval = 1.0
                if( l_ctf )then
                    s2    = self%spafreqsq_lut(h,k)
                    cterm = cos( 2.0 * (self%ang_lut(h,k) - angast) )
                    df    = 0.5 * ( sum_df + cterm * diff_df )
                    phsh  = PI * wl * s2 * (df - half_wl2_cs * s2)
                    cval  = sin( phsh + phc + accc )
                    if( l_flip ) cval = abs(cval)
                endif
                ! POSITIVE shift phase: apply_adjoint_all applies conjg(T), which
                ! reproduces production's exp(-i shift) correction (gen_fplane4rec)
                args       = 2.0*PI * (real(h)*shift(1) + real(k)*shift(2)) / real(self%box)
                sw        = 1.0
                if( present(rsqrt_sig2arr) )then
                    shell = min(self%shell_lut(h,k), ubound(rsqrt_sig2arr,1))
                    sw    = rsqrt_sig2arr(shell)
                endif
                T(h,k) = cval * cmplx(cos(args), sin(args)) * sw
            end do
        end do
        !$omp end parallel do
    end function build_transfer

    ! Inner product as line partials: single-precision products summed per line of dimension 1, the lines'
    ! partials added in double in line order, so the bytes do not depend on the team
    function dot_real_volume( self, a, b ) result( d )
        class(reconstructor), intent(in) :: self
        real,                 intent(in) :: a(self%box,self%box,self%box)
        real,                 intent(in) :: b(self%box,self%box,self%box)
        real, allocatable :: part(:,:)
        real(dp) :: d
        real     :: s
        integer  :: i, j, k, n
        n = self%box
        allocate(part(n,n))
        !$omp parallel do collapse(2) default(shared) private(i,j,k,s) schedule(static) proc_bind(close)
        do k = 1, n
            do j = 1, n
                s = 0.
                !$omp simd reduction(+:s)
                do i = 1, n
                    s = s + a(i,j,k) * b(i,j,k)
                end do
                part(j,k) = s
            end do
        end do
        !$omp end parallel do
        d = 0._dp
        do k = 1, n
            do j = 1, n
                d = d + real(part(j,k), dp)
            end do
        end do
        deallocate(part)
    end function dot_real_volume

    ! HIGH-LEVEL OPERATOR

    ! the operator the solver sees: P H P with a support (set_window_sphere), H otherwise.
    ! The two concrete operators stay unmasked so the tests compare them fully
    function apply_normal( self, p ) result( hp )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: p(self%box,self%box,self%box)
        real, allocatable :: hp(:,:,:)
        allocate(hp(self%box,self%box,self%box))
        call self%apply_normal_to(p, hp)
    end function apply_normal

    ! apply_normal into the caller's array: the solve's operator without a copy of its result
    subroutine apply_normal_to( self, p, hp )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: p(self%box,self%box,self%box)
        real,                 intent(out)   :: hp(self%box,self%box,self%box)
        real, allocatable :: pm(:,:,:)
        if( self%l_mask )then
            allocate(pm(self%box,self%box,self%box))
            call mul_lines(self%box, p, self%mask, pm)
        endif
        select case( self%op_mode )
            case( REC_OP_KERNEL )
                if( self%l_mask )then
                    call self%apply_normal_kernel_to(pm, hp)
                else
                    call self%apply_normal_kernel_to(p, hp)
                endif
            case default
                if( self%l_mask )then
                    hp = self%apply_normal_matrixfree(pm)
                else
                    hp = self%apply_normal_matrixfree(p)
                endif
        end select
        if( self%l_mask ) call mul_lines_inplace(self%box, hp, self%mask)
    end subroutine apply_normal_to

    ! H p = sum_i G_i^dagger |T_i|^2 G_i p + lambda p, the exact reference operator.
    ! Gather, weight and scatter are fused per plane point. All threads walk the
    ! particle loop in lockstep with the h loop workshared; the h-strided colouring
    ! (stride, see new) keeps the scatter footprints disjoint in one shared accumulator
    function apply_normal_matrixfree( self, p ) result( hp )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: p(self%box,self%box,self%box)
        real,    allocatable :: hp(:,:,:), pd(:,:,:)
        complex, allocatable :: vol_accum(:,:,:), cmat(:,:,:)
        real,    allocatable :: absT2(:,:)
        real                    :: loc(3), w(self%wdim,self%wdim,self%wdim), rot(3,3)
        complex                 :: comp
        integer                 :: i, g, h, k, l, i0(3)
        integer(timer_int_kind) :: tp
        if( self%nptcls < 1 ) THROW_HARD('prep_particles has not been called; apply_normal_matrixfree')
        call self%ensure_wimg
        ! A = A~ E^-1: deapodize in and out of the adjoint, so the operator is D.S not D.S.E
        allocate(pd(self%box,self%box,self%box), source=p)
        call self%deapod_mul(pd)
        if( self%l_profile ) tp = clock_count()
        call self%set_volume(pd)
        if( self%l_profile ) self%t_setvol = self%t_setvol + clock_seconds_since(tp)
        ! get_cmat returns a COPY (539 MB at box 256); t_cmatcp isolates that traffic
        if( self%l_profile ) tp = clock_count()
        cmat = self%wimg%get_cmat()
        if( self%l_profile ) self%t_cmatcp = self%t_cmatcp + clock_seconds_since(tp)
        allocate(vol_accum(self%lims3(1,1):self%lims3(1,2),&
                          &self%lims3(2,1):self%lims3(2,2),&
                          &self%lims3(3,1):self%lims3(3,2)), source=cmplx(0.,0.))
        allocate(absT2(self%lims2(1,1):self%lims2(1,2), self%lims2(2,1):self%lims2(2,2)))
        if( self%l_profile ) tp = clock_count()
        !$omp parallel default(shared) private(i,g,h,k,l,loc,i0,w,comp,rot) proc_bind(close)
        do i = 1, self%nptcls
            ! orphaned worksharing inside absT2_plane binds to this region; its
            ! trailing barrier makes absT2 safe to read below
            call self%absT2_plane(i, absT2)
            ! replication at every R_i.S_g, g outside the colour sweep
            do g = 1, self%nsym
                rot = matmul(self%rotmats(:,:,i), self%symmats(:,:,g))
                ! fused gather -> weight -> scatter, h-strided for scatter safety
                do l = 0, self%stride-1
                    !$omp do schedule(static,1)
                    do h = self%lims2(1,1)+l, self%lims2(1,2), self%stride
                        do k = self%lims2(2,1), self%lims2(2,2)
                            if( h*h + k*k > self%sqlp ) cycle
                            loc  = plane_loc(self, h, k, rot, 0.)
                            i0   = nint(loc) - self%iwinsz
                            if( win_wraps(self, i0) ) cycle ! rim: serial pass below
                            call self%kbwin%apod_mat_3d_fast(loc, self%iwinsz, self%wdim, w)
                            comp = self%padsc*gather_packed_window(cmat,lbound(self%wrap,1),self%wrap,i0,w)
                            comp = comp * absT2(h,k) * self%padsc
                            call scatter_window(self, i0, w, comp, vol_accum)
                        end do
                    end do
                    !$omp end do
                end do
                ! wrapping rim, serialized: the colouring does not survive folding (win_wraps)
                !$omp single
                do h = self%lims2(1,1), self%lims2(1,2)
                    do k = self%lims2(2,1), self%lims2(2,2)
                        if( h*h + k*k > self%sqlp   ) cycle
                        if( rim_free(self, h, k, 0.) ) cycle ! provably cannot wrap
                        loc  = plane_loc(self, h, k, rot, 0.)
                        i0   = nint(loc) - self%iwinsz
                        if( .not. win_wraps(self, i0) ) cycle
                        call self%kbwin%apod_mat_3d_fast(loc, self%iwinsz, self%wdim, w)
                        comp = self%padsc*gather_packed_window(cmat,lbound(self%wrap,1),self%wrap,i0,w)
                        comp = comp * absT2(h,k) * self%padsc
                        call scatter_window(self, i0, w, comp, vol_accum)
                    end do
                end do
                !$omp end single
            end do
        end do
        !$omp end parallel
        if( self%l_profile ) self%t_ploop = self%t_ploop + clock_seconds_since(tp)
        hp = self%fold_and_ifft(vol_accum)
        call self%deapod_mul(hp)
        if( self%l_ml_prior ) hp = hp + self%apply_fourier_diagonal(p, self%ml_prior)
        call self%add_ridge(p, hp)
    end function apply_normal_matrixfree

    ! kernelized (Toeplitz/Gram) operator H_data p = crop(IFFT(Khat FFT(pad p))),
    ! O(box^3 log box) and independent of the particle count; see finalize_khat
    function apply_normal_kernel( self, p ) result( hp )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: p(self%box,self%box,self%box)
        real, allocatable :: hp(:,:,:)
        allocate(hp(self%box,self%box,self%box))
        call self%apply_normal_kernel_to(p, hp)
    end function apply_normal_kernel

    ! apply_normal_kernel into the caller's array
    subroutine apply_normal_kernel_to( self, p, hp )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: p(self%box,self%box,self%box)
        real,                 intent(out)   :: hp(self%box,self%box,self%box)
        complex(c_float_complex), pointer :: cptr(:,:,:)
        real                    :: kv
        integer                 :: cdim(3), i, j, k
        integer(timer_int_kind) :: tp
        if( .not. self%l_kernel ) THROW_HARD('no kernel has been built; apply_normal_kernel')
        call self%ensure_wimg
        if( self%l_profile ) tp = clock_count()
        call self%embed_fft(p)
        if( self%l_profile ) self%t_setvol = self%t_setvol + clock_seconds_since(tp)
        call self%wimg%get_cmat_ptr(cptr)
        cdim = self%wimg%get_array_shape()
        if( self%l_profile ) tp = clock_count()
        !$omp parallel do collapse(3) default(shared) private(i,j,k,kv) &
        !$omp schedule(static) proc_bind(close)
        do k = 1, cdim(3)
            do j = 1, cdim(2)
                do i = 1, cdim(1)
                    kv = self%Khat(i,j,k)
                    if( self%l_ml_prior ) kv = kv + self%ml_prior(i,j,k)
                    cptr(i,j,k) = cptr(i,j,k) * kv
                end do
            end do
        end do
        !$omp end parallel do
        if( self%l_profile ) self%t_khat = self%t_khat + clock_seconds_since(tp)
        if( self%l_profile ) tp = clock_count()
        call self%ifft_crop(hp)
        if( self%l_profile ) self%t_fold = self%t_fold + clock_seconds_since(tp)
        ! band precision on the deapodized domain;
        ! attachment mode enforced upstream
        call self%add_ridge(p, hp)
    end subroutine apply_normal_kernel_to

    ! C^T F^-1 diag(d) F C on the Khat lattice; the matrix-free oracle uses it, kernel solves
    ! fuse d with Khat
    function apply_fourier_diagonal( self, p, diag ) result( q )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: p(self%box,self%box,self%box)
        real,                 intent(in)    :: diag(:,:,:)
        real,                     allocatable :: q(:,:,:)
        complex(c_float_complex), pointer     :: cptr(:,:,:)
        integer :: cdim(3), i, j, k
        call self%ensure_wimg
        cdim = self%wimg%get_array_shape()
        if( any(shape(diag) /= cdim) ) THROW_HARD('PCG Fourier diagonal shape mismatch')
        call self%embed_fft(p)
        call self%wimg%get_cmat_ptr(cptr)
        !$omp parallel do collapse(3) default(shared) private(i,j,k) schedule(static)
        do k = 1, cdim(3)
            do j = 1, cdim(2)
                do i = 1, cdim(1)
                    cptr(i,j,k) = cptr(i,j,k) * diag(i,j,k)
                end do
            end do
        end do
        !$omp end parallel do
        allocate(q(self%box,self%box,self%box))
        call self%ifft_crop(q)
    end function apply_fourier_diagonal

    ! b = sum_i G_i^dagger(conjg(T_i) y_i / sqrt(sigma2_i)), the data RHS; unlike
    ! H it needs the full complex T_i including the shift phase
    function apply_adjoint_all( self, y_planes ) result( b )
        class(reconstructor), intent(inout) :: self
        complex,              intent(in)    :: y_planes(self%lims2(1,1):self%lims2(1,2),&
                                                                           &self%lims2(2,1):self%lims2(2,2), *)
        real,    allocatable :: b(:,:,:)
        complex, allocatable :: vol_accum(:,:,:), weighted(:,:), T(:,:)
        integer :: i, h, k, shell, R
        if( self%nptcls < 1 ) THROW_HARD('prep_particles has not been called; apply_adjoint_all')
        R = self%lims2(1,2)
        allocate(vol_accum(self%lims3(1,1):self%lims3(1,2),&
                          &self%lims3(2,1):self%lims3(2,2),&
                          &self%lims3(3,1):self%lims3(3,2)), source=cmplx(0.,0.))
        allocate(weighted(self%lims2(1,1):self%lims2(1,2), self%lims2(2,1):self%lims2(2,2)))
        allocate(T(self%lims2(1,1):self%lims2(1,2), self%lims2(2,1):self%lims2(2,2)))
        do i = 1, self%nptcls
            if( self%l_use_ctf )then
                call self%transfer_plane_cmplx(i, T)
                !$omp parallel do collapse(2) default(shared) private(h,k,shell) &
                !$omp schedule(static) proc_bind(close)
                do k = self%lims2(2,1), self%lims2(2,2)
                    do h = self%lims2(1,1), self%lims2(1,2)
                        if( h*h + k*k > self%sqlp )then
                            weighted(h,k) = cmplx(0.,0.)
                        else
                            shell = min(nint(sqrt(real(h*h+k*k))), R)
                            weighted(h,k) = conjg(T(h,k)) * y_planes(h,k,i) * (self%sqrt_wts(i) * self%rsqrt_sig2(shell))
                        endif
                    end do
                end do
                !$omp end parallel do
            else
                weighted = y_planes(:,:,i)
            endif
            call self%scatter_plane(weighted, self%sym_rots(self%rotmats(:,:,i)), 0., vol_accum)
        end do
        b = self%fold_and_ifft(vol_accum)
        ! A^dagger = E^-1 A~^dagger: the RHS gets the correction once, H twice
        call self%deapod_mul(b)
    end function apply_adjoint_all

    ! STREAMING SETUP: begin_accum / accumulate_batch / end_accum form the RHS and
    ! the density in one pass over particle batches, so no plane stays resident;
    ! peak memory is one complex and one real half accumulator plus the work image

    subroutine begin_accum( self )
        class(reconstructor), intent(inout) :: self
        if( self%nptcls < 1 ) THROW_HARD('prep_particles has not been called; begin_accum')
        call self%begin_reduction
    end subroutine begin_accum

    ! zero raw accumulators without particle metadata: masters call this before
    ! adding worker artifacts, workers use begin_accum after prep_particles
    subroutine begin_reduction( self )
        class(reconstructor), intent(inout) :: self
        integer :: m
        if( allocated(self%acc_work) ) deallocate(self%acc_work)
        if( allocated(self%b_work)   ) deallocate(self%b_work)
        if( allocated(self%b_rhs)    ) deallocate(self%b_rhs)
        if( allocated(self%b_rhs_nosupp) ) deallocate(self%b_rhs_nosupp)
        allocate(self%acc_work(self%hlims(1):self%hlims(2),&
                              &self%lims3(2,1):self%lims3(2,2),&
                              &self%lims3(3,1):self%lims3(3,2)))
        allocate(self%b_work(self%hlims(1):self%hlims(2),&
                            &self%lims3(2,1):self%lims3(2,2),&
                            &self%lims3(3,1):self%lims3(3,2)))
        ! zeroed by the team, layer by layer, so that no single thread touches every page first
        !$omp parallel do default(shared) private(m) schedule(static) proc_bind(close)
        do m = self%lims3(3,1), self%lims3(3,2)
            self%acc_work(:,:,m) = 0.0
            self%b_work(:,:,m)   = cmplx(0.,0.)
        end do
        !$omp end parallel do
        self%l_accum        = .true.
        self%l_lat_pending  = .false.
        self%l_rhs          = .false.
        self%t_plane_values = 0.0_dp
        self%reduction_next_part = 1
        self%reduction_nparts    = 0
        self%reduction_state     = 0
        self%reduction_eo        = -1
    end subroutine begin_reduction

    ! accumulates one batch (particles ifrom .. ifrom+nb-1 of the selection) into both accumulators by the batch walk;
    ! ranges_used and index_used report the walk's ranges and lattice index of the first chunk
    subroutine accumulate_batch( self, y_batch, nb, ifrom, ranges_used, index_used )
        class(reconstructor), intent(inout) :: self
        integer,              intent(in)    :: nb, ifrom
        complex,              intent(in)    :: y_batch(self%lims2(1,1):self%lims2(1,2),&
                                                                          &self%lims2(2,1):self%lims2(2,2), nb)
        integer, optional,    intent(out)   :: ranges_used, index_used
        integer :: nr_used, idx_used
        if( .not. self%l_accum ) THROW_HARD('begin_accum has not been called; accumulate_batch')
        nr_used  = 0
        idx_used = 0
        if( nb >= 1 )then
            if( ifrom < 1 .or. ifrom + nb - 1 > self%nptcls )then
                THROW_HARD('batch range outside the particle selection; accumulate_batch')
            endif
            call self%accumulate_walk(y_batch, nb, ifrom, nr_used=nr_used, idx_used=idx_used)
        endif
        if( present(ranges_used) ) ranges_used = nr_used
        if( present(index_used)  ) index_used  = idx_used
    end subroutine accumulate_batch

    ! What the insertion's device opens an accumulation of the set particles with: the planes' radius, the period
    ! box, each sample's table and the point group's operators
    subroutine insert_setup( self, setup )
        class(reconstructor),   intent(in)  :: self
        type(rec_insert_setup), intent(out) :: setup
        integer :: r, h, k, shell
        if( .not. self%l_use_ctf ) THROW_HARD('the insertion on a device takes weighted planes; insert_setup')
        r           = self%lims2(1,2)
        setup%r     = r
        setup%sqlp  = self%sqlp
        setup%boxpd = self%boxpd
        allocate(setup%lut(4,-r:r,0:r), source=0.)
        do h = 0, r
            do k = -r, r
                if( h*h + k*k > self%sqlp ) cycle
                shell = self%shell_lut(h,k)
                setup%lut(:,k,h) = [self%spafreqsq_lut(h,k), self%ang_lut(h,k), self%rsqrt_sig2(shell)**2, self%inv_sig2(shell)]
            end do
        end do
        setup%symmats = self%symmats
    end subroutine insert_setup

    ! The numbers and rotations of the set particles ipose as the insertion's device takes them, each with the
    ! plane (from 1) of its observation in the batch the device is handed
    subroutine insert_poses( self, ipose, iplane, ps, rots )
        class(reconstructor), intent(in)  :: self
        integer,              intent(in)  :: ipose(:), iplane(:)
        real, allocatable,    intent(out) :: ps(:,:), rots(:,:,:)
        type(ctf)     :: tfun
        type(ctfvars) :: ctfvals
        integer       :: i, p, np
        np = size(ipose)
        if( any(ipose < 1) .or. any(ipose > self%nptcls) ) THROW_HARD('a pose outside the particle selection; insert_poses')
        allocate(ps(INSERT_NPOSE,np), rots(3,3,np))
        !$omp parallel do default(shared) private(i,p,tfun,ctfvals) schedule(static) proc_bind(close)
        do p = 1, np
            i           = ipose(p)
            rots(:,:,p) = self%rotmats(:,:,i)
            ps(:,p)     = 0.
            ps(INSERT_PS_SHX,p) = 2.0 * PI * self%shifts(1,i) / real(self%box)
            ps(INSERT_PS_SHY,p) = 2.0 * PI * self%shifts(2,i) / real(self%box)
            ps(INSERT_PS_CTF,p) = INSERT_CTF_NONE
            if( self%ctfparms(i)%ctfflag /= CTFFLAG_NO )then
                tfun = ctf(self%ctfparms(i)%smpd, self%ctfparms(i)%kv, self%ctfparms(i)%cs, self%ctfparms(i)%fraca)
                call tfun%init(self%ctfparms(i)%dfx, self%ctfparms(i)%dfy, self%ctfparms(i)%angast)
                ctfvals = tfun%get_ctfvars(self%ctfparms(i)%phshift)
                ps(INSERT_PS_WL,p)      = ctfvals%wl
                ps(INSERT_PS_CS,p)      = 0.5 * ctfvals%wl * ctfvals%wl * ctfvals%cs
                ps(INSERT_PS_DFSUM,p)   = ctfvals%dfx + ctfvals%dfy
                ps(INSERT_PS_DFDIFF,p)  = ctfvals%dfx - ctfvals%dfy
                ps(INSERT_PS_ANGAST,p)  = ctfvals%angast
                ps(INSERT_PS_PHSHIFT,p) = ctfvals%phshift
                ps(INSERT_PS_AMP,p)     = ctfvals%amp_contr_const
                ps(INSERT_PS_CTF,p)     = merge(INSERT_CTF_ABS, INSERT_CTF_SIGNED, self%ctfparms(i)%ctfflag == CTFFLAG_FLIP)
            endif
            ps(INSERT_PS_WEIGHT,p) = self%wts(i)
            ps(INSERT_PS_PLANE,p)  = real(iplane(p) - 1)
        end do
        !$omp end parallel do
    end subroutine insert_poses

    ! A device's finished half lattice (3, 0:boxpd/2, boxpd, boxpd) added to the open accumulators: the sums of
    ! the weighted values, scaled as the walk scales them, and of the squared transfer
    subroutine add_device_accum( self, half )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: half(:,:,:,:)
        integer :: h, k, m, hm, lo, n
        if( .not. self%l_accum ) THROW_HARD('begin_accum has not been called; add_device_accum')
        if( self%l_lat_pending ) THROW_HARD('the lattice operators are not applied yet; add_device_accum')
        hm = self%lims3(1,2)
        lo = self%lims3(2,1)
        n  = self%boxpd
        if( size(half,1) /= 3 .or. size(half,2) /= hm + 1 .or. size(half,3) /= n .or. size(half,4) /= n .or. 2*hm /= n .or. lo /= -hm )then
            THROW_HARD('the device''s half lattice is not this lattice''s; add_device_accum')
        endif
        !$omp parallel do default(shared) private(h,k,m) schedule(static) proc_bind(close)
        do m = lo, lo + n - 1
            do k = lo, lo + n - 1
                do h = 0, hm
                    self%b_work(h,k,m)   = self%b_work(h,k,m) + self%padsc * cmplx(half(1,h+1,k-lo+1,m-lo+1), half(2,h+1,k-lo+1,m-lo+1))
                    self%acc_work(h,k,m) = self%acc_work(h,k,m) + half(3,h+1,k-lo+1,m-lo+1)
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine add_device_accum

    ! atomically publishes one worker's raw B and D (no folding, deapodization, flooring or solve
    ! before this); header = manifest, .tmp promoted after close. The payload is the half the fold
    ! reads, one record per m-slice (pack_raw_slice); nptcls counts the contributors, mass is their applied weight mass
    ! (nptcls under hard labels) and wset_id the generation and layout digest of the state weight
    ! set (zero under hard labels)
    subroutine write_raw_accum( self, fname, state, eo, part, nparts, nptcls, provenance, mass, wset_id )
        class(reconstructor),     intent(in) :: self
        class(string),            intent(in) :: fname
        integer,                  intent(in) :: state, eo, part, nparts, nptcls
        character(len=*),         intent(in) :: provenance
        real(dp),       optional, intent(in) :: mass
        integer(int64), optional, intent(in) :: wset_id(2)
        complex, allocatable :: bpack(:)
        real,    allocatable :: dpack(:)
        integer, allocatable :: lens(:)
        type(string)   :: tmpfname
        integer        :: funit, ierr, m, ntot
        integer(int64) :: id(2)
        real(dp)       :: mass_here
        if( nptcls > 0 .and. .not. self%l_accum ) THROW_HARD('raw PCG accumulator is not open')
        if( self%l_lat_pending ) THROW_HARD('the lattice operators are not applied yet; write_raw_accum')
        mass_here = real(nptcls, dp)
        if( present(mass) ) mass_here = mass
        id = 0_int64
        if( present(wset_id) ) id = wset_id
        call open_raw_artifact(fname, tmpfname, funit, state, eo, part, nparts, nptcls, provenance, mass_here, id, &
            &self%box, self%boxpd, self%padf, self%lims3, self%smpd)
        if( nptcls > 0 )then
            allocate(lens(self%lims3(2,1):self%lims3(2,2)))
            allocate(bpack(size(lens) * (self%lims3(1,2) + 1)), dpack(size(lens) * (self%lims3(1,2) + 1)))
            do m = self%lims3(3,1), self%lims3(3,2)
                call self%pack_raw_slice(m, lens, bpack, dpack, ntot)
                write(funit, iostat=ierr) lens, bpack(1:ntot), dpack(1:ntot)
                if( ierr /= 0 ) exit
            end do
            call fileiochk('write_raw_accum writing B and D', ierr)
            deallocate(lens, bpack, dpack)
        endif
        call close_raw_artifact(fname, tmpfname, funit)
    end subroutine write_raw_accum

    ! writes records of pack_raw_records' layout with its geometry as write_raw_accum writes the open accumulators
    ! they were packed from: the same header and payload, byte for byte, published the same way
    subroutine write_raw_records( fname, state, eo, part, nparts, nptcls, provenance, mass, wset_id, box, boxpd, padf, &
        &lims, smpd, lens, bpack, dpack )
        class(string),    intent(in) :: fname
        integer,          intent(in) :: state, eo, part, nparts, nptcls, box, boxpd, padf, lims(3,2)
        character(len=*), intent(in) :: provenance
        real(dp),         intent(in) :: mass
        integer(int64),   intent(in) :: wset_id(2)
        real,             intent(in) :: smpd
        integer,          intent(in) :: lens(lims(2,1):lims(2,2),lims(3,1):lims(3,2))
        complex,          intent(in) :: bpack(:)
        real,             intent(in) :: dpack(:)
        type(string) :: tmpfname
        integer      :: funit, ierr, m, n, ntot
        call open_raw_artifact(fname, tmpfname, funit, state, eo, part, nparts, nptcls, provenance, mass, wset_id, &
            &box, boxpd, padf, lims, smpd)
        if( nptcls > 0 )then
            n = 0
            do m = lims(3,1), lims(3,2)
                ntot = sum(lens(:,m))
                write(funit, iostat=ierr) lens(:,m), bpack(n+1:n+ntot), dpack(n+1:n+ntot)
                if( ierr /= 0 ) exit
                n = n + ntot
            end do
            call fileiochk('write_raw_records writing B and D', ierr)
        endif
        call close_raw_artifact(fname, tmpfname, funit)
    end subroutine write_raw_records

    ! a raw artifact's temporary (fname.tmp) opened and its header written: magic, identity, applied mass and
    ! weight set, geometry, provenance; the payload follows, then close_raw_artifact publishes it
    subroutine open_raw_artifact( fname, tmpfname, funit, state, eo, part, nparts, nptcls, provenance, mass, wset_id, &
        &box, boxpd, padf, lims, smpd )
        class(string),    intent(in)    :: fname
        type(string),     intent(inout) :: tmpfname
        integer,          intent(out)   :: funit
        integer,          intent(in)    :: state, eo, part, nparts, nptcls, box, boxpd, padf, lims(3,2)
        character(len=*), intent(in)    :: provenance
        real(dp),         intent(in)    :: mass
        integer(int64),   intent(in)    :: wset_id(2)
        real,             intent(in)    :: smpd
        character(len=REC_RAW_PROV_LEN) :: prov_fixed
        integer                         :: ierr
        if( state < 1 .or. eo < 0 .or. eo > 1 ) THROW_HARD('invalid raw PCG state or half')
        if( part < 1 .or. nparts < part ) THROW_HARD('invalid raw PCG part index')
        if( nptcls < 0 ) THROW_HARD('invalid raw PCG particle count')
        if( mass < 0._dp ) THROW_HARD('invalid raw PCG applied mass')
        prov_fixed = ' '
        if( len_trim(provenance) > 0 )then
            prov_fixed(1:min(len_trim(provenance),REC_RAW_PROV_LEN)) = &
                &provenance(1:min(len_trim(provenance),REC_RAW_PROV_LEN))
        endif
        tmpfname = fname//'.tmp'
        call del_file(tmpfname)
        call fopen(funit, file=tmpfname, status='REPLACE', action='WRITE', &
            &access='STREAM', iostat=ierr)
        call fileiochk('raw PCG artifact opening its temporary', ierr)
        write(funit, iostat=ierr) REC_RAW_ACCUM_MAGIC, REC_RAW_ACCUM_VERSION
        call fileiochk('raw PCG artifact writing magic', ierr)
        write(funit, iostat=ierr) state, eo, part, nparts, nptcls
        call fileiochk('raw PCG artifact writing identity', ierr)
        write(funit, iostat=ierr) mass, wset_id
        call fileiochk('raw PCG artifact writing applied mass', ierr)
        write(funit, iostat=ierr) box, boxpd, padf, lims, smpd
        call fileiochk('raw PCG artifact writing geometry', ierr)
        write(funit, iostat=ierr) prov_fixed
        call fileiochk('raw PCG artifact writing provenance', ierr)
    end subroutine open_raw_artifact

    ! closes a raw artifact's temporary and promotes it to fname
    subroutine close_raw_artifact( fname, tmpfname, funit )
        class(string), intent(in)    :: fname
        type(string),  intent(inout) :: tmpfname
        integer,       intent(in)    :: funit
        integer(int64) :: file_size
        call fclose(funit)
        file_size = -1_int64
        inquire(file=tmpfname%to_char(), size=file_size)
        if( file_size <= 0_int64 ) THROW_HARD('raw PCG artifact write produced an empty file')
        call simple_rename(tmpfname, fname)
        call tmpfname%kill
    end subroutine close_raw_artifact

    ! gfortran's filename lookup can race with an OPEN or CLOSE on another unit (PR118935).
    ! Share this lock with the master's filename inquiries and deletions. Stream reads use separate units.
    subroutine open_raw_accum_input( fname, funit )
        class(string), intent(in)  :: fname
        integer,       intent(out) :: funit
        integer               :: ierr
        character(len=STDLEN) :: message
        !$omp critical(rec_raw_file_access)
        open(newunit=funit, file=fname%to_char(), status='old', action='read', access='stream', iostat=ierr, iomsg=message)
        !$omp end critical(rec_raw_file_access)
        if( ierr /= 0 ) THROW_HARD('cannot open raw PCG accumulator '//fname%to_char()//': '//trim(message))
    end subroutine open_raw_accum_input

    subroutine close_raw_accum_input( fname, funit )
        class(string), intent(in) :: fname
        integer,       intent(in) :: funit
        integer(int64) :: file_size, stream_pos
        file_size  = -1_int64
        stream_pos = -1_int64
        !$omp critical(rec_raw_file_access)
        inquire(unit=funit, size=file_size, pos=stream_pos)
        close(funit)
        !$omp end critical(rec_raw_file_access)
        if( stream_pos-1_int64 /= file_size ) &
            &THROW_HARD('raw PCG accumulator has trailing or missing bytes: '//fname%to_char())
    end subroutine close_raw_accum_input

    ! adds one raw worker artifact to the open reduction; parts arrive in ascending
    ! order (reproducible association), slices are streamed
    subroutine add_raw_accum( self, fname, state, eo, part, nparts, provenance, nptcls, mass, wset_id, rt_sum )
        class(reconstructor),     intent(inout) :: self
        class(string),            intent(in)    :: fname
        integer,                  intent(in)    :: state, eo, part, nparts
        character(len=*),         intent(in)    :: provenance
        integer,                  intent(out)   :: nptcls
        real(dp),       optional, intent(out)   :: mass
        integer(int64), optional, intent(out)   :: wset_id(2)
        real(dp),       optional, intent(out)   :: rt_sum ! seconds of the slice summation; the rest is read I/O
        real(dp)                        :: rt_here
        real(dp)                        :: mass_file
        integer(int64)                  :: id_file(2)
        character(len=16)               :: magic
        character(len=REC_RAW_PROV_LEN) :: prov_file, prov_expected
        integer                         :: funit, ierr, version, state_file, eo_file, part_file
        integer                         :: nparts_file, box_file, boxpd_file, padf_file, lims_file(3,2)
        real                            :: smpd_file
        if( self%l_lat_pending ) THROW_HARD('the lattice operators are not applied yet; add_raw_accum')
        if( .not. self%l_accum ) THROW_HARD('master PCG reduction is not open')
        if( part /= self%reduction_next_part ) THROW_HARD('raw PCG parts must be reduced in ascending order')
        prov_expected = ' '
        if( len_trim(provenance) > 0 )then
            prov_expected(1:min(len_trim(provenance),REC_RAW_PROV_LEN)) = &
                &provenance(1:min(len_trim(provenance),REC_RAW_PROV_LEN))
        endif
        call open_raw_accum_input(fname, funit)
        read(funit, iostat=ierr) magic, version
        call fileiochk('add_raw_accum reading magic', ierr)
        read(funit, iostat=ierr) state_file, eo_file, part_file, nparts_file, nptcls
        call fileiochk('add_raw_accum reading identity', ierr)
        read(funit, iostat=ierr) mass_file, id_file
        call fileiochk('add_raw_accum reading applied mass', ierr)
        if( present(mass) )    mass    = mass_file
        if( present(wset_id) ) wset_id = id_file
        read(funit, iostat=ierr) box_file, boxpd_file, padf_file, lims_file, smpd_file
        call fileiochk('add_raw_accum reading geometry', ierr)
        read(funit, iostat=ierr) prov_file
        call fileiochk('add_raw_accum reading provenance', ierr)
        if( magic /= REC_RAW_ACCUM_MAGIC .or. version /= REC_RAW_ACCUM_VERSION )then
            THROW_HARD('raw PCG accumulator format mismatch')
        endif
        if( state_file /= state .or. eo_file /= eo .or. part_file /= part )then
            THROW_HARD('raw PCG accumulator identity mismatch')
        endif
        if( nparts_file /= nparts .or. nptcls < 0 ) THROW_HARD('raw PCG accumulator partition mismatch')
        if( box_file /= self%box .or. boxpd_file /= self%boxpd .or. padf_file /= self%padf )then
            THROW_HARD('raw PCG accumulator box mismatch')
        endif
        if( any(lims_file /= self%lims3) ) THROW_HARD('raw PCG accumulator lattice mismatch')
        if( abs(smpd_file-self%smpd) > max(1.0e-6,1.0e-6*abs(self%smpd)) )then
            THROW_HARD('raw PCG accumulator sampling mismatch')
        endif
        if( prov_file /= prov_expected ) THROW_HARD('raw PCG accumulator provenance mismatch')
        if( self%reduction_nparts > 0 )then
            if( self%reduction_nparts /= nparts .or. self%reduction_state /= state .or. &
                &self%reduction_eo /= eo ) THROW_HARD('raw PCG reduction set mismatch')
        endif
        rt_here = 0._dp
        if( nptcls > 0 ) call self%read_add_raw_payload(funit, 1.0, self%lims3, rt_here)
        if( present(rt_sum) ) rt_sum = rt_here
        call close_raw_accum_input(fname, funit)
        self%reduction_nparts    = nparts
        self%reduction_state     = state
        self%reduction_eo        = eo
        self%reduction_next_part = part + 1
    end subroutine add_raw_accum

    ! the raw-artifact record of m-slice m (lattice lims3): per k-row the h >= 0 half the fold reads, the wrapped
    ! Nyquist mate as its last entry, cut after the last entry where B or D is nonzero; lens(k) is the kept length
    ! and ntot their sum. The half accumulator holds the mate at h = lims3(1,2), so a record is rows 0 to lens(k) - 1.
    ! A cut entry is +0 and adding it leaves a sum as it is, so the reduction is that of the whole half
    subroutine pack_raw_slice( self, m, lens, bpack, dpack, ntot )
        class(reconstructor), intent(in)  :: self
        integer,              intent(in)  :: m
        integer,              intent(out) :: lens(self%lims3(2,1):self%lims3(2,2)), ntot
        complex,              intent(out) :: bpack(:)
        real,                 intent(out) :: dpack(:)
        integer :: h, k, n
        ntot = 0
        do k = self%lims3(2,1), self%lims3(2,2)
            n = 0
            do h = self%lims3(1,2), 0, -1
                if( self%b_work(h,k,m) /= cmplx(0.,0.) .or. self%acc_work(h,k,m) /= 0. )then
                    n = h + 1
                    exit
                endif
            end do
            lens(k) = n
            bpack(ntot+1:ntot+n) = self%b_work(0:n-1,k,m)
            dpack(ntot+1:ntot+n) = self%acc_work(0:n-1,k,m)
            ntot = ntot + n
        end do
    end subroutine pack_raw_slice

    ! adds weight times one m-slice record (pack_raw_slice's layout, on the lattice lims of the artifact, nested in
    ! the current one) into the open accumulators; the record's mate goes where hrow sends the artifact's lowest h
    ! (the mate of the same lattice, the sink of a smaller one's)
    subroutine add_raw_slice( self, m, weight, lims, lens, bpack, dpack )
        class(reconstructor), intent(inout) :: self
        integer,              intent(in)    :: m, lims(3,2)
        real,                 intent(in)    :: weight
        integer,              intent(in)    :: lens(lims(2,1):lims(2,2))
        complex,              intent(in)    :: bpack(:)
        real,                 intent(in)    :: dpack(:)
        integer :: hmate, hhi, k, n, nh, i
        hmate = self%hrow(lims(1,1))
        hhi   = lims(1,2)
        i     = 0
        do k = lims(2,1), lims(2,2)
            n  = lens(k)
            nh = min(n, hhi)
            self%b_work(0:nh-1,k,m)   = self%b_work(0:nh-1,k,m)   + weight * bpack(i+1:i+nh)
            self%acc_work(0:nh-1,k,m) = self%acc_work(0:nh-1,k,m) + weight * dpack(i+1:i+nh)
            if( n > hhi )then
                self%b_work(hmate,k,m)   = self%b_work(hmate,k,m)   + weight * bpack(i+n)
                self%acc_work(hmate,k,m) = self%acc_work(hmate,k,m) + weight * dpack(i+n)
            endif
            i = i + n
        end do
    end subroutine add_raw_slice

    ! reads the payload of an open raw artifact (lattice lims, after its header) and adds weight times it into the
    ! open accumulators; weight 0 only reads past it. rt gains the seconds of the summation
    subroutine read_add_raw_payload( self, funit, weight, lims, rt )
        class(reconstructor), intent(inout) :: self
        integer,              intent(in)    :: funit, lims(3,2)
        real,                 intent(in)    :: weight
        real(dp),             intent(inout) :: rt
        complex, allocatable :: bpack(:)
        real,    allocatable :: dpack(:)
        integer, allocatable :: lens(:)
        integer(timer_int_kind) :: tp
        integer                 :: m, ierr, ntot
        allocate(lens(lims(2,1):lims(2,2)))
        allocate(bpack(size(lens) * (lims(1,2) + 1)), dpack(size(lens) * (lims(1,2) + 1)))
        ierr = 0
        do m = lims(3,1), lims(3,2)
            read(funit, iostat=ierr) lens
            if( ierr /= 0 ) exit
            if( any(lens < 0) .or. any(lens > lims(1,2) + 1) ) THROW_HARD('raw PCG accumulator row lengths are corrupt')
            ntot = sum(lens)
            read(funit, iostat=ierr) bpack(1:ntot), dpack(1:ntot)
            if( ierr /= 0 ) exit
            if( weight > 0.0 )then
                tp = clock_count()
                call self%add_raw_slice(m, weight, lims, lens, bpack, dpack)
                rt = rt + clock_seconds_since(tp)
            endif
        end do
        call fileiochk('reading the raw PCG accumulator payload', ierr)
        deallocate(lens, bpack, dpack)
    end subroutine read_add_raw_payload

    ! the open accumulators as the records write_raw_accum persists: lens(k,m) the kept row lengths of m-slice m
    ! of lattice lims, bpack and dpack the slices' entries in order, and the geometry of the record's header
    subroutine pack_raw_records( self, lims, lens, bpack, dpack, box, boxpd, padf, smpd )
        class(reconstructor), intent(in)  :: self
        integer,              intent(out) :: lims(3,2), box, boxpd, padf
        integer, allocatable, intent(out) :: lens(:,:)
        complex, allocatable, intent(out) :: bpack(:)
        real,    allocatable, intent(out) :: dpack(:)
        real,                 intent(out) :: smpd
        complex, allocatable :: bslice(:)
        real,    allocatable :: dslice(:)
        integer :: m, ntot, n
        if( .not. self%l_accum ) THROW_HARD('raw PCG accumulator is not open; pack_raw_records')
        if( self%l_lat_pending ) THROW_HARD('the lattice operators are not applied yet; pack_raw_records')
        lims  = self%lims3
        box   = self%box
        boxpd = self%boxpd
        padf  = self%padf
        smpd  = self%smpd
        allocate(lens(lims(2,1):lims(2,2),lims(3,1):lims(3,2)))
        allocate(bslice(size(lens,1) * (lims(1,2) + 1)), dslice(size(lens,1) * (lims(1,2) + 1)))
        ! the row lengths first, so the records take exactly their size
        n = 0
        do m = lims(3,1), lims(3,2)
            call self%pack_raw_slice(m, lens(:,m), bslice, dslice, ntot)
            n = n + ntot
        end do
        deallocate(bslice, dslice)
        allocate(bpack(n), dpack(n))
        n = 0
        do m = lims(3,1), lims(3,2)
            call self%pack_raw_slice(m, lens(:,m), bpack(n+1:), dpack(n+1:), ntot)
            n = n + ntot
        end do
    end subroutine pack_raw_records

    ! adds weight times records of pack_raw_records' layout (lattice lims, nested in the current one) into the open
    ! accumulators, slice by slice as add_raw_accum_weighted adds a raw artifact's payload; weight 0 adds nothing
    subroutine add_raw_records( self, lims, lens, bpack, dpack, weight )
        class(reconstructor), intent(inout) :: self
        integer,              intent(in)    :: lims(3,2)
        integer,              intent(in)    :: lens(lims(2,1):lims(2,2),lims(3,1):lims(3,2))
        complex,              intent(in)    :: bpack(:)
        real,                 intent(in)    :: dpack(:)
        real,                 intent(in)    :: weight
        integer :: m, n, ntot
        if( .not. self%l_accum ) THROW_HARD('raw PCG accumulator is not open; add_raw_records')
        if( self%l_lat_pending ) THROW_HARD('the lattice operators are not applied yet; add_raw_records')
        if( .not. ieee_is_finite(weight) .or. weight < 0.0 ) THROW_HARD('invalid weighted raw PCG contribution')
        if( any(lims(:,1) < self%lims3(:,1)) .or. any(lims(:,2) > self%lims3(:,2)) )then
            THROW_HARD('raw PCG records lattice is not nested in the current one')
        endif
        if( .not. weight > 0.0 ) return
        n = 0
        do m = lims(3,1), lims(3,2)
            ntot = sum(lens(:,m))
            call self%add_raw_slice(m, weight, lims, lens(:,m), bpack(n+1:n+ntot), dpack(n+1:n+ntot))
            n = n + ntot
        end do
    end subroutine add_raw_records

    ! scales an open raw accumulator: the only valid place for the u/f and (1-u)
    ! continuation weights (finalized kernels and maps are not additive)
    subroutine scale_raw_accum( self, weight )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: weight
        if( .not. self%l_accum ) THROW_HARD('raw PCG accumulator is not open; scale_raw_accum')
        if( self%l_lat_pending ) THROW_HARD('the lattice operators are not applied yet; scale_raw_accum')
        if( .not. ieee_is_finite(weight) .or. weight < 0.0 ) THROW_HARD('invalid raw PCG accumulator weight')
        self%b_work   = weight * self%b_work
        self%acc_work = weight * self%acc_work
    end subroutine scale_raw_accum

    ! header compatibility of a persisted raw artifact with the current geometry and
    ! identity. Constant-FOV crop continuity: a SMALLER crop with the same field of
    ! view is compatible (zero-extended by add_raw_accum_weighted); a larger crop, a
    ! FOV change, an identity change or a read failure is not (discard and re-seed)
    logical function rec_raw_accum_compatible( fname, box, smpd, provenance ) result( l_compatible )
        class(string),    intent(in) :: fname
        integer,          intent(in) :: box
        real,             intent(in) :: smpd
        character(len=*), intent(in) :: provenance
        character(len=16)               :: magic
        character(len=REC_RAW_PROV_LEN) :: prov_file, prov_expected
        integer                         :: funit, ierr, version, state_file, eo_file, part_file
        integer                         :: nparts_file, nptcls_file
        integer                         :: box_file, boxpd_file, padf_file, lims_file(3,2)
        real                            :: smpd_file, fov_file, fov_cur
        real(dp)                        :: mass_file
        integer(int64)                  :: id_file(2)
        l_compatible = .false.
        if( .not. file_exists(fname) ) return
        call fopen(funit, file=fname, status='OLD', action='READ', access='STREAM', iostat=ierr)
        if( ierr /= 0 ) return
        read(funit, iostat=ierr) magic, version
        if( ierr == 0 ) read(funit, iostat=ierr) state_file, eo_file, part_file, nparts_file, nptcls_file
        if( ierr == 0 ) read(funit, iostat=ierr) mass_file, id_file
        if( ierr == 0 ) read(funit, iostat=ierr) box_file, boxpd_file, padf_file, lims_file, smpd_file
        if( ierr == 0 ) read(funit, iostat=ierr) prov_file
        call fclose(funit)
        if( ierr /= 0 ) return
        if( magic /= REC_RAW_ACCUM_MAGIC .or. version /= REC_RAW_ACCUM_VERSION ) return
        if( box_file > box .or. padf_file /= OSMPL_PAD_FAC .or. boxpd_file /= padf_file*box_file ) return
        fov_file = real(box_file) * smpd_file
        fov_cur  = real(box) * smpd
        if( abs(fov_file-fov_cur) > 1.0e-4*fov_cur ) return
        prov_expected = ' '
        if( len_trim(provenance) > 0 )then
            prov_expected(1:min(len_trim(provenance),REC_RAW_PROV_LEN)) = &
                &provenance(1:min(len_trim(provenance),REC_RAW_PROV_LEN))
        endif
        if( prov_file /= prov_expected ) return
        l_compatible = .true.
    end function rec_raw_accum_compatible

    ! reads the identity and geometry header of a persisted raw artifact without
    ! its payload; status /= 0 when the file is missing, unreadable or not in the
    ! current raw format. Validation policy (exact or nested geometry, provenance)
    ! stays with the caller
    subroutine read_rec_raw_accum_header( fname, state, eo, part, nparts, nptcls, box, smpd, provenance, status, &
        &mass, wset_id )
        class(string),            intent(in)  :: fname
        integer,                  intent(out) :: state, eo, part, nparts, nptcls, box
        real,                     intent(out) :: smpd
        character(len=*),         intent(out) :: provenance
        integer,                  intent(out) :: status
        real(dp),       optional, intent(out) :: mass
        integer(int64), optional, intent(out) :: wset_id(2)
        character(len=16)               :: magic
        character(len=REC_RAW_PROV_LEN) :: prov_file
        integer                         :: funit, version, boxpd_file, padf_file, lims_file(3,2)
        real(dp)                        :: mass_file
        integer(int64)                  :: id_file(2)
        state = 0; eo = -1; part = 0; nparts = 0; nptcls = -1; box = 0; smpd = 0.
        mass_file = -1._dp; id_file = 0_int64
        provenance = ''
        status = 1
        if( .not. file_exists(fname) ) return
        call fopen(funit, file=fname, status='OLD', action='READ', access='STREAM', iostat=status)
        if( status /= 0 ) return
        read(funit, iostat=status) magic, version
        if( status == 0 ) read(funit, iostat=status) state, eo, part, nparts, nptcls
        if( status == 0 ) read(funit, iostat=status) mass_file, id_file
        if( status == 0 ) read(funit, iostat=status) box, boxpd_file, padf_file, lims_file, smpd
        if( status == 0 ) read(funit, iostat=status) prov_file
        call fclose(funit)
        if( status /= 0 ) return
        if( magic /= REC_RAW_ACCUM_MAGIC .or. version /= REC_RAW_ACCUM_VERSION )then
            status = 2
            return
        endif
        provenance = trim(prov_file)
        if( present(mass) )    mass    = mass_file
        if( present(wset_id) ) wset_id = id_file
        status = 0
    end subroutine read_rec_raw_accum_header

    ! adds one complete raw artifact with an explicit weight; deterministic algebra
    ! on reduced chains, outside the worker-part ordering. Under constant FOV the
    ! padded lattices of consecutive crops share their frequency step, so a smaller
    ! previous grid embeds exactly by index-aligned zero-extension (the old wrap rim
    ! carries aliased mass at/beyond the producing band, decaying as (1-u)^k)
    subroutine add_raw_accum_weighted( self, fname, state, eo, part, nparts, provenance, weight, nptcls, mass, rt_sum )
        class(reconstructor), intent(inout) :: self
        class(string),        intent(in)    :: fname
        integer,              intent(in)    :: state, eo, part, nparts
        character(len=*),     intent(in)    :: provenance
        real,                 intent(in)    :: weight
        integer,              intent(out)   :: nptcls
        real(dp), optional,   intent(out)   :: mass
        real(dp), optional,   intent(out)   :: rt_sum ! seconds of the weighted slice summation; the rest is read I/O
        real(dp)                        :: rt_here
        real(dp)                        :: mass_file
        integer(int64)                  :: id_file(2)
        character(len=16)               :: magic
        character(len=REC_RAW_PROV_LEN) :: prov_file, prov_expected
        integer                         :: funit, ierr, version, state_file, eo_file, part_file
        integer                         :: nparts_file, box_file, boxpd_file, padf_file, lims_file(3,2)
        real                            :: smpd_file, fov_file, fov_self
        if( self%l_lat_pending ) THROW_HARD('the lattice operators are not applied yet; add_raw_accum')
        if( .not. self%l_accum ) THROW_HARD('raw PCG accumulator is not open; add_raw_accum_weighted')
        if( .not. ieee_is_finite(weight) .or. weight < 0.0 ) THROW_HARD('invalid weighted raw PCG contribution')
        prov_expected = ' '
        if( len_trim(provenance) > 0 )then
            prov_expected(1:min(len_trim(provenance),REC_RAW_PROV_LEN)) = &
                &provenance(1:min(len_trim(provenance),REC_RAW_PROV_LEN))
        endif
        call open_raw_accum_input(fname, funit)
        read(funit, iostat=ierr) magic, version
        call fileiochk('add_raw_accum_weighted reading magic', ierr)
        read(funit, iostat=ierr) state_file, eo_file, part_file, nparts_file, nptcls
        call fileiochk('add_raw_accum_weighted reading identity', ierr)
        read(funit, iostat=ierr) mass_file, id_file
        call fileiochk('add_raw_accum_weighted reading applied mass', ierr)
        if( present(mass) ) mass = mass_file
        read(funit, iostat=ierr) box_file, boxpd_file, padf_file, lims_file, smpd_file
        call fileiochk('add_raw_accum_weighted reading geometry', ierr)
        read(funit, iostat=ierr) prov_file
        call fileiochk('add_raw_accum_weighted reading provenance', ierr)
        if( magic /= REC_RAW_ACCUM_MAGIC .or. version /= REC_RAW_ACCUM_VERSION )then
            THROW_HARD('weighted raw PCG format mismatch')
        endif
        if( state_file /= state .or. eo_file /= eo .or. part_file /= part )then
            THROW_HARD('weighted raw PCG identity mismatch')
        endif
        if( nparts_file /= nparts .or. nptcls < 0 ) THROW_HARD('weighted raw PCG accumulator partition mismatch')
        if( box_file > self%box .or. padf_file /= self%padf .or. boxpd_file /= padf_file*box_file )then
            THROW_HARD('weighted raw box mismatch')
        endif
        fov_file = real(box_file) * smpd_file
        fov_self = real(self%box) * self%smpd
        if( abs(fov_file-fov_self) > 1.0e-4*fov_self ) THROW_HARD('weighted raw PCG field-of-view mismatch')
        if( any(lims_file(:,1) < self%lims3(:,1)) .or. any(lims_file(:,2) > self%lims3(:,2)) )then
            THROW_HARD('weighted raw PCG accumulator lattice is not nested in the current one')
        endif
        if( prov_file /= prov_expected ) THROW_HARD('weighted raw PCG accumulator provenance mismatch')
        if( box_file /= self%box .and. nptcls > 0 .and. weight > 0.0 )then
            write(logfhandle,'(A)') log_item('PCG TRAIL', 'embedding the previous-crop chain (box '//&
                &int2str(box_file)//' -> '//int2str(self%box)//', constant-FOV zero-extension)')
        endif
        rt_here = 0._dp
        if( nptcls > 0 ) call self%read_add_raw_payload(funit, weight, lims_file, rt_here)
        if( present(rt_sum) ) rt_sum = rt_here
        call close_raw_accum_input(fname, funit)
    end subroutine add_raw_accum_weighted

    ! the batch walk: per chunk of the batch (its prepared plane values at most REC_ACC_CHUNK_BYTES) the values
    ! (prepare_chunk), the ranges (range_layout, or idx_force and bounds_force) and their walk (walk_range);
    ! nranges > 0 sets the rule's range count and chunk_max the particles of a chunk; the bytes do not depend on any
    subroutine accumulate_walk( self, y_batch, nb, ifrom, nranges, idx_force, bounds_force, chunk_max, nr_used, idx_used )
        class(reconstructor), intent(inout) :: self
        integer,              intent(in)    :: nb, ifrom
        complex,              intent(in)    :: y_batch(self%lims2(1,1):self%lims2(1,2),&
                                                                          &self%lims2(2,1):self%lims2(2,2), nb)
        integer, optional,    intent(in)    :: nranges, idx_force, bounds_force(:), chunk_max
        integer, optional,    intent(out)   :: nr_used, idx_used
        complex, allocatable :: bacc(:,:,:)
        real,    allocatable :: dacc(:,:,:), pv(:,:,:,:)
        integer, allocatable :: bounds(:)
        integer(int64)          :: n2
        integer(timer_int_kind) :: tpv
        integer                 :: nthr, ncmax, nc, c0, ifc, nr, idx, ir
        if( present(nr_used)  ) nr_used  = 0
        if( present(idx_used) ) idx_used = 0
        if( nb < 1 ) return
        if( present(bounds_force) )then
            if( .not. present(idx_force) ) THROW_HARD('forced ranges need their index; accumulate_walk')
            if( idx_force /= 2 .and. idx_force /= 3 ) THROW_HARD('the range index is the second or the third; accumulate_walk')
            if( size(bounds_force) < 2 ) THROW_HARD('no range; accumulate_walk')
            if( bounds_force(1) /= self%wlims(1) .or. bounds_force(size(bounds_force)) /= self%wlims(2) + 1 )then
                THROW_HARD('the ranges do not cover the lattice; accumulate_walk')
            endif
            if( any(bounds_force(2:) <= bounds_force(:size(bounds_force)-1)) ) THROW_HARD('a range without a layer; accumulate_walk')
        endif
        nthr = 1
        !$ nthr = omp_get_max_threads()
        n2 = int(self%lims2(1,2) - self%lims2(1,1) + 1, int64) * int(self%lims2(2,2) - self%lims2(2,1) + 1, int64)
        ncmax = walk_chunk_planes(n2)
        if( present(chunk_max) ) ncmax = max(1, chunk_max)
        ncmax = min(ncmax, nb)
        nr = nthr
        if( present(nranges) )then
            if( nranges > 0 ) nr = nranges
        endif
        ! a sample's record (the weighted value's real and imaginary parts, |T|^2) with k fastest, as the walk reads it
        allocate(pv(3, self%lims2(2,1):self%lims2(2,2), self%lims2(1,1):self%lims2(1,2), ncmax))
        ! move_alloc detaches the accumulators from self before they are passed next to intent(inout) self (an
        ! aliasing the standard lets compilers exploit)
        call move_alloc(self%b_work, bacc)
        call move_alloc(self%acc_work, dacc)
        do c0 = 0, nb - 1, ncmax
            nc  = min(ncmax, nb - c0)
            ifc = ifrom + c0
            tpv = clock_count()
            call self%prepare_chunk(y_batch(:,:,c0+1:c0+nc), nc, ifc, pv)
            self%t_plane_values = self%t_plane_values + clock_seconds_since(tpv)
            if( present(bounds_force) )then
                idx    = idx_force
                bounds = bounds_force
            else
                call self%range_layout(nc, ifc, pv, nr, idx, bounds)
            endif
            if( c0 == 0 )then
                if( present(nr_used)  ) nr_used  = size(bounds) - 1
                if( present(idx_used) ) idx_used = idx
            endif
            ! one task per range; a thread adds only inside its range, so no two threads write one element
            !$omp parallel do default(shared) private(ir) schedule(static) proc_bind(close)
            do ir = 1, size(bounds) - 1
                call self%walk_range(nc, ifc, pv, idx, bounds(ir), bounds(ir+1) - 1, bacc, dacc)
            end do
            !$omp end parallel do
        end do
        call move_alloc(bacc, self%b_work)
        call move_alloc(dacc, self%acc_work)
        self%l_lat_pending = self%nlat > 1
        deallocate(pv, bounds)
    end subroutine accumulate_walk

    ! the records of particles ifc .. ifc+nc-1, one plane per task: no meeting inside a plane
    subroutine prepare_chunk( self, y, nc, ifc, pv )
        class(reconstructor), intent(in)  :: self
        integer,              intent(in)  :: nc, ifc
        complex,              intent(in)  :: y(self%lims2(1,1):self%lims2(1,2), self%lims2(2,1):self%lims2(2,2), nc)
        real,                 intent(out) :: pv(3, self%lims2(2,1):self%lims2(2,2), self%lims2(1,1):self%lims2(1,2), nc)
        integer :: ib
        !$omp parallel do default(shared) private(ib) schedule(dynamic,1) proc_bind(close)
        do ib = 1, nc
            call self%plane_values(ifc + ib - 1, y(:,:,ib), pv(:,:,:,ib))
        end do
        !$omp end parallel do
    end subroutine prepare_chunk

    ! a chunk's ranges: at most nr of them along the second or the third lattice index, whichever has the lighter
    ! heaviest range (the third on a tie); the estimate is the samples per layer by their window's centre from every
    ! third row and column, a range costing the samples whose window reaches it and a third of its window layers
    subroutine range_layout( self, nc, ifc, pv, nr, idx, bounds )
        class(reconstructor), intent(in)  :: self
        integer,              intent(in)  :: nc, ifc, nr
        real,                 intent(in)  :: pv(3, self%lims2(2,1):self%lims2(2,2), self%lims2(1,1):self%lims2(1,2), nc)
        integer,              intent(out) :: idx
        integer, allocatable, intent(out) :: bounds(:)
        integer(int64), allocatable :: hist(:,:,:), ph(:), pc(:)
        integer,        allocatable :: first(:), lo_try(:,:)
        integer(int64) :: blo, bhi, bmid, heavy(2)
        integer        :: n, nthr, ithr, ib, i, g, h, k, i0(3), a, c, l, ns(2), ireach
        real           :: loc(3), rot(3,3)
        n = self%wlims(2) - self%wlims(1) + 1
        if( nr <= 1 )then
            idx    = 3
            bounds = [self%wlims(1), self%wlims(2) + 1]
            return
        endif
        nthr = 1
        !$ nthr = omp_get_max_threads()
        ireach = self%wdim - 1 - self%iwinsz
        allocate(hist(n,2,nthr), source=0_int64)
        ! balance only, never bytes: the deposited samples by the layer of their window's centre, one column per thread
        !$omp parallel do default(shared) schedule(dynamic,1) proc_bind(close) private(ib,ithr,i,g,rot,h,k,loc,i0,a,c)
        do ib = 1, nc
            ithr = 1
            !$ ithr = omp_get_thread_num() + 1
            i = ifc + ib - 1
            do g = 1, self%ncos
                rot = matmul(self%rotmats(:,:,i), self%cosets(:,:,g))
                do h = self%lims2(1,1), self%lims2(1,2), 3
                    do k = self%lims2(2,1), self%lims2(2,2), 3
                        if( h*h + k*k > self%sqlp ) cycle
                        if( pv(3,k,h,ib) == 0. .and. pv(1,k,h,ib) == 0. .and. pv(2,k,h,ib) == 0. ) cycle
                        loc = plane_loc(self, h, k, rot, 0.)
                        i0  = nint(loc) - self%iwinsz
                        if( win_below_fold(self, i0) ) cycle
                        do a = 2, 3
                            c = min(max(nint(loc(a)) - self%wlims(1) + 1, 1), n)
                            hist(c,a-1,ithr) = hist(c,a-1,ithr) + 1_int64
                        end do
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        allocate(ph(0:n), pc(0:n), first(n+1), lo_try(n+1,2))
        do a = 1, 2
            ! prefix sums of the samples by centre (ph) and of the samples whose window covers a layer (pc)
            ph(0) = 0_int64
            do l = 1, n
                ph(l) = ph(l-1) + sum(hist(l,a,:))
            end do
            pc(0) = 0_int64
            do l = 1, n
                pc(l) = pc(l-1) + ph(min(n, l + self%iwinsz)) - ph(max(0, l - ireach - 1))
            end do
            ! the heaviest range as light as possible: bisection on the bound and a greedy fill
            blo = 0_int64
            do l = 1, n
                blo = max(blo, cost3(l, l))
            end do
            bhi = max(blo, cost3(1, n))
            do while( blo < bhi )
                bmid = blo + (bhi - blo) / 2_int64
                if( fill(bmid) <= nr )then
                    bhi = bmid
                else
                    blo = bmid + 1_int64
                endif
            end do
            ns(a) = fill(blo)
            lo_try(1:ns(a),a) = first(1:ns(a))
            heavy(a) = blo
        end do
        a = 2
        if( heavy(1) < heavy(2) ) a = 1
        idx = a + 1
        allocate(bounds(ns(a)+1))
        bounds(1:ns(a)) = self%wlims(1) + lo_try(1:ns(a),a) - 1
        bounds(ns(a)+1) = self%wlims(2) + 1
        deallocate(hist, ph, pc, first, lo_try)

    contains

        ! three times the cost of the range of layers p to q (indices 1 to n)
        integer(int64) function cost3( p, q )
            integer, intent(in) :: p, q
            cost3 = 3_int64 * (ph(min(n, q + self%iwinsz)) - ph(max(0, p - ireach - 1))) + (pc(q) - pc(p - 1))
        end function cost3

        ! the ranges a greedy fill under bound bnd needs, their first layers in first
        integer function fill( bnd )
            integer(int64), intent(in) :: bnd
            integer :: p, q
            fill = 0
            p    = 1
            do while( p <= n )
                q = p
                do while( q < n )
                    if( cost3(p, q + 1) > bnd ) exit
                    q = q + 1
                end do
                fill = fill + 1
                first(fill) = p
                p = q + 1
            end do
        end function fill

    end subroutine range_layout

    ! one range [lo, hi] along lattice index idx, taps inside it only: per particle and symmetry copy one sweep, rows
    ! ascending in h and samples ascending in k, a wrapping window in its place, so an element receives its additions
    ! in that order whatever the ranges. An end range also visits the rows' rim, whose windows may wrap along idx
    subroutine walk_range( self, nc, ifc, pv, idx, lo, hi, bacc, dacc )
        class(reconstructor), intent(in)    :: self
        integer,              intent(in)    :: nc, ifc, idx, lo, hi
        real,                 intent(in)    :: pv(3, self%lims2(2,1):self%lims2(2,2), self%lims2(1,1):self%lims2(1,2), nc)
        complex,              intent(inout) :: bacc(self%hlims(1):self%hlims(2),&
                                                                    &self%lims3(2,1):self%lims3(2,2),&
                                                                    &self%lims3(3,1):self%lims3(3,2))
        real,                 intent(inout) :: dacc(self%hlims(1):self%hlims(2),&
                                                                       &self%lims3(2,1):self%lims3(2,2),&
                                                                       &self%lims3(3,1):self%lims3(3,2))
        real    :: loc(3), wx(self%wdim), wy(self%wdim), wz(self%wdim), rot(3,3)
        integer :: ib, i, g, h, k, i0(3), kmax, kb, seg(2,3), order(3), nseg, iseg, jseg, knext, d, j
        logical :: l_end, l_wrap, l_reach
        ! a window that wraps along idx reaches only the wdim - 1 layers at either end of it
        l_end = lo <= self%wlims(1) + self%wdim - 2 .or. hi >= self%wlims(2) - self%wdim + 2
        do ib = 1, nc
            i = ifc + ib - 1
            do g = 1, self%ncos
                rot = matmul(self%rotmats(:,:,i), self%cosets(:,:,g))
                do h = self%lims2(1,1), self%lims2(1,2)
                    if( h*h > self%sqlp ) cycle
                    ! the row's samples whose windows reach the range without wrapping along idx, and an end range's rim
                    ! (rim_row_start: |k| < kb cannot wrap), visited once each in ascending k
                    call range_k_interval(self, h, rot, idx, lo, hi, seg(1,1), seg(2,1))
                    nseg  = 1
                    order = [1, 2, 3]
                    if( l_end )then
                        kmax     = int(sqrt(real(self%sqlp - h*h)))
                        kb       = rim_row_start(self, h, 0.)
                        seg(:,2) = [-kmax, -kb]
                        seg(:,3) = [max(kb, -kb + 1), kmax]
                        nseg     = 3
                        order    = [2, 1, 3]
                        if( seg(1,1) > seg(1,3) ) order = [2, 3, 1]
                    endif
                    knext = self%lims2(2,1)
                    do iseg = 1, nseg
                        jseg = order(iseg)
                        if( seg(1,jseg) > seg(2,jseg) ) cycle
                        do k = max(seg(1,jseg), knext), seg(2,jseg)
                            if( h*h + k*k > self%sqlp ) cycle
                            if( pv(3,k,h,ib) == 0. .and. pv(1,k,h,ib) == 0. .and. pv(2,k,h,ib) == 0. ) cycle
                            loc = row_sample_loc(self%padf, h, k, rot)
                            i0  = nint(loc) - self%iwinsz
                            if( win_below_fold(self, i0) ) cycle
                            l_wrap = win_wraps(self, i0)
                            if( l_wrap )then
                                l_reach = .false.
                                do d = 0, self%wdim - 1
                                    j = self%wrap(i0(idx) + d)
                                    if( j >= lo .and. j <= hi ) l_reach = .true.
                                end do
                                if( .not. l_reach ) cycle
                            else
                                if( i0(idx) > hi .or. i0(idx) + self%wdim - 1 < lo ) cycle
                            endif
                            call self%kbwin%apod_vecs_3d_fast(loc, self%iwinsz, wx, wy, wz)
                            if( l_wrap .or. i0(1) <= self%wlims(1) )then
                                ! through hrow: wrapping taps, and a window at the lowest h reaching the mate and the sink
                                call scatter_window_pair_range(self, i0, wx, wy, wz,&
                                    &self%padsc * cmplx(pv(1,k,h,ib), pv(2,k,h,ib)), pv(3,k,h,ib), idx, lo, hi, bacc, dacc)
                            else
                                call scatter_window_pair_nowrap_range(self, i0, wx, wy, wz,&
                                    &self%padsc * cmplx(pv(1,k,h,ib), pv(2,k,h,ib)), pv(3,k,h,ib), idx, lo, hi, bacc, dacc)
                            endif
                        end do
                        knext = max(knext, seg(2,jseg) + 1)
                    end do
                end do
            end do
        end do
    end subroutine walk_range

    ! plane_loc's flat-section expression, here so that the walk inlines it: the same words in any build (a form
    ! written out differently is fused or not by the build, and plane_loc's matmul is a library call at -O0)
    pure function row_sample_loc( padf, h, k, rot ) result( loc )
        integer, intent(in) :: padf, h, k
        real,    intent(in) :: rot(3,3)
        real :: loc(3)
        loc = real(padf) * matmul(real([h,k,0]), rot)
    end function row_sample_loc

    ! row_sample_loc through the type, for the tester: a bound procedure is not inlined under -fPIC, the walk's call is
    pure function row_sample_loc_bound( padf, h, k, rot ) result( loc )
        integer, intent(in) :: padf, h, k
        real,    intent(in) :: rot(3,3)
        real :: loc(3)
        loc = row_sample_loc(padf, h, k, rot)
    end function row_sample_loc_bound

    ! closes accumulation: folds the RHS once, derives preconditioner and optionally Khat;
    ! with d_raw the raw density is handed out instead of freed and the RHS is also kept
    ! before the support, for regularize_finalized
    subroutine end_accum( self, l_kernel, d_raw, keep_rhs, device )
        class(reconstructor),                     intent(inout) :: self
        logical,                                  intent(in)    :: l_kernel
        real,              allocatable, optional, intent(out)   :: d_raw(:,:,:)
        logical,           optional,              intent(in)    :: keep_rhs
        class(rec_device), optional,              intent(inout) :: device
        complex, allocatable :: bwork(:,:,:), packed(:,:,:)
        real,    allocatable :: dwork(:,:,:)
        logical                 :: save_rhs
        integer(timer_int_kind) :: tp
        if( .not. self%l_accum ) THROW_HARD('begin_accum has not been called; end_accum')
        if( self%l_lat_pending ) THROW_HARD('the lattice operators are not applied yet; end_accum')
        if( self%reduction_nparts > 0 )then
            if( self%reduction_next_part /= self%reduction_nparts + 1 )then
                THROW_HARD('raw PCG reduction is incomplete')
            endif
        endif
        call self%reset_finalize_profile
        ! RHS first and freed before the allocation-heavy kernel work; move_alloc as in accumulate_walk
        tp = clock_count()
        call move_alloc(self%b_work, bwork)
        if( present(device) )then
            allocate(packed(self%cdim(1),self%cdim(2),self%cdim(3)))
            call self%pack_half_accum(bwork, packed)
            if( allocated(self%b_rhs) ) deallocate(self%b_rhs)
            allocate(self%b_rhs(self%box,self%box,self%box))
            call device%fold_rhs(packed, self%b_rhs)
            deallocate(packed)
        else
            self%b_rhs = self%fold_half_and_ifft(bwork)
        endif
        deallocate(bwork)
        call self%deapod_mul(self%b_rhs)
        if( allocated(self%b_rhs_nosupp) ) deallocate(self%b_rhs_nosupp)
        save_rhs = present(d_raw)
        if( present(keep_rhs) ) save_rhs = save_rhs .or. keep_rhs
        if( save_rhs ) allocate(self%b_rhs_nosupp, source=self%b_rhs)
        call self%mask_mul(self%b_rhs)
        self%l_rhs = .true.
        self%t_fin_rhs = clock_seconds_since(tp)
        call move_alloc(self%acc_work, dwork)
        call self%finalize_density_accum(dwork, l_kernel)
        if( present(d_raw) )then
            call move_alloc(dwork, d_raw)
        else
            deallocate(dwork)
        endif
        if( l_kernel ) call self%finalize_khat(device)
        self%l_accum = .false.
    end subroutine end_accum

    ! Project the preserved data RHS onto the newly installed support. The Fourier
    ! kernel and its prior-free preconditioner depend only on the accumulated density.
    subroutine project_finalized_rhs( self, keep_rhs )
        class(reconstructor), intent(inout) :: self
        logical,              intent(in)    :: keep_rhs
        if( .not. allocated(self%b_rhs_nosupp) ) THROW_HARD('missing unprojected PCG right-hand side')
        if( keep_rhs )then
            self%b_rhs = self%b_rhs_nosupp
        else
            call move_alloc(self%b_rhs_nosupp, self%b_rhs)
        endif
        call self%mask_mul(self%b_rhs)
    end subroutine project_finalized_rhs

    ! The ML-regularized twin of an operator end_accum finalized with d_raw, without a second fold
    ! or kernel build (the distributed master's regularized pair): Khat and the data scale are kept,
    ! the kept RHS is masked with the support installed now, the real-space priors of the earlier
    ! solves are detached, and P_tau (set_ml_prior first) and the preconditioner are rebuilt from d.
    ! Equal to a new reduction of the same (B,D) finalized by end_accum(.true.)
    subroutine regularize_finalized( self, d )
        class(reconstructor), intent(inout) :: self
        real, allocatable,    intent(inout) :: d(:,:,:)
        if( .not. self%l_rhs .or. .not. self%l_kernel .or. .not. allocated(self%b_rhs_nosupp) ) &
            &THROW_HARD('no operator was finalized for regularization; regularize_finalized')
        if( .not. self%l_ml_prior_requested ) THROW_HARD('set_ml_prior has not been called; regularize_finalized')
        if( .not. allocated(d) ) THROW_HARD('raw PCG density is not allocated; regularize_finalized')
        if( any(lbound(d) /= [self%hlims(1), self%lims3(2:3,1)]) .or. any(ubound(d) /= [self%hlims(2), self%lims3(2:3,2)]) ) &
            &THROW_HARD('raw PCG density lattice mismatch; regularize_finalized')
        call self%reset_finalize_profile
        call self%reset_profile(.false.)
        nullify(self%atm)
        self%atm_lambda_rel = 0.0
        self%atm_lambda     = 0.0
        self%l_atm_prior    = .false.
        call self%project_finalized_rhs(.false.)
        call self%finalize_density_accum(d, .false.)
        deallocate(d)
    end subroutine regularize_finalized

    ! SETUP: PRECONDITIONER AND KERNEL

    ! absolute Tikhonov coefficient from a homogeneous scale of the raw density:
    ! the mean over the first six native shells (common to full and cropped
    ! representations), extended one shell at a time when that band is empty
    ! (some Euclidean/simulated weights suppress it). Zero bins stay in the average
    ! so fractional updates remain linear; padsc**2 converts to the Khat convention
    subroutine update_lambda_from_density( self, rho_accum )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: rho_accum(self%hlims(1):self%hlims(2),&
                                                                               &self%lims3(2,1):self%lims3(2,2),&
                                                                               &self%lims3(3,1):self%lims3(3,2))
        integer,  parameter   :: DATA_SCALE_NATIVE_SHELLS = 6
        real(dp), allocatable :: shell_sum(:)
        integer,  allocatable :: shell_count(:)
        real(dp) :: dsum
        integer  :: nscale, base_shell, scale_shell
        allocate(shell_sum(0:self%Rnat), shell_count(0:self%Rnat))
        call self%density_shell_sums(rho_accum, DSUM_SCALE, self%Rnat, shell_sum, shell_count)
        base_shell  = min(DATA_SCALE_NATIVE_SHELLS, self%Rnat)
        scale_shell = base_shell
        dsum        = sum(shell_sum(0:scale_shell))
        nscale      = sum(shell_count(0:scale_shell))
        do while( dsum <= 0.0_dp .and. scale_shell < self%Rnat )
            scale_shell = scale_shell + 1
            dsum   = dsum   + shell_sum(scale_shell)
            nscale = nscale + shell_count(scale_shell)
        end do
        if( nscale < 1 .or. dsum <= 0.0_dp ) THROW_HARD('cannot derive PCG data scale from empty D')
        if( scale_shell > base_shell )then
            write(logfhandle,'(A)') log_item('PCG DATA SCALE', 'low band empty; extended through native shell '//&
                &int2str(scale_shell))
        endif
        self%data_scale = real(dsum / real(nscale,dp)) * self%padsc**2
        if( .not. ieee_is_finite(self%data_scale) .or. self%data_scale <= 0.0 )then
            THROW_HARD('invalid PCG data scale derived from D')
        endif
        ! the real-space diagonal of the circulant data operator is one number,
        ! the mean of D over ALL native shells (used by the atomicity prior)
        if( sum(shell_count) > 0 )then
            self%realspace_diag = real(sum(shell_sum) / real(sum(shell_count),dp)) * self%padsc**2
        else
            self%realspace_diag = self%data_scale
        endif
        deallocate(shell_sum, shell_count)
        if( self%l_lambda_relative ) self%lambda = self%lambda_rel * self%data_scale
    end subroutine update_lambda_from_density

    ! P_tau from the independent-half FSC and the raw density: each padded radius
    ! maps to its nearest native shell, the shell-mean D supplies 1/sigma2, and
    ! padsc**2 puts the diagonal in the calibrated Khat convention
    subroutine build_ml_prior_from_density( self, rho_accum )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: rho_accum(self%hlims(1):self%hlims(2), &
                                                                               &self%lims3(2,1):self%lims3(2,2), &
                                                                               &self%lims3(3,1):self%lims3(3,2))
        real(dp), allocatable :: shsum(:)
        integer,  allocatable :: shcnt(:)
        integer :: cdim(3), h, k, m, phys(3), shpd, sh, sz
        integer :: reslim_ind
        real    :: cc, ssnr, prior_raw
        if( .not. self%l_ml_prior_requested ) return
        if( .not. allocated(self%ml_fsc) ) THROW_HARD('PCG ML FSC is not allocated')
        sz = min(size(self%ml_fsc), self%Rnat)
        if( sz < 1 ) THROW_HARD('PCG ML FSC has no usable shells')
        allocate(shsum(0:sz), shcnt(0:sz))
        call self%density_shell_sums(rho_accum, DSUM_PRIOR, sz, shsum, shcnt)
        cdim = self%cdim
        if( allocated(self%ml_prior) ) deallocate(self%ml_prior)
        allocate(self%ml_prior(cdim(1),cdim(2),cdim(3)), source=0.0)
        reslim_ind = max(6, calc_fourier_index(self%ml_hp, self%box, self%smpd))
        ! physical addresses as comp_addr_phys, hoisted per (k,m) row
        !$omp parallel do collapse(2) default(shared) &
        !$omp private(h,k,m,phys,shpd,sh,cc,ssnr,prior_raw) schedule(static)
        do m = self%lims3(3,1), self%lims3(3,2)
            do k = self%lims3(2,1), self%lims3(2,2)
                phys(3) = m + 1; if( m < 0 ) phys(3) = phys(3) + cdim(3)
                phys(2) = k + 1; if( k < 0 ) phys(2) = phys(2) + cdim(2)
                do h = 0, self%lims3(1,2)
                    shpd = nint(sqrt(real(h*h + k*k + m*m)))
                    sh   = nint(real(shpd) / real(self%padf))
                    if( sh < reslim_ind .or. sh > sz ) cycle
                    if( shcnt(sh) < 1 .or. shsum(sh) <= 1.0e-10_dp ) cycle
                    cc        = min(0.999, max(0.001, self%ml_fsc(sh)))
                    ssnr      = cc / (1.0 - cc)
                    prior_raw = real(shsum(sh) / real(shcnt(sh),dp)) / (self%ml_tau * ssnr)
                    self%ml_prior(h+1,phys(2),phys(3)) = prior_raw * self%padsc**2
                end do
            end do
        end do
        !$omp end parallel do
        deallocate(shsum, shcnt)
        self%l_ml_prior = maxval(self%ml_prior) > 0.0
        if( .not. self%l_ml_prior ) THROW_HARD('PCG ML prior contains no positive bins')
    end subroutine build_ml_prior_from_density

    ! folds the real density accumulator once into the packed layout: the preconditioner
    ! and, with l_kernel, Khat are two views of D, produced in one sphere-limited pass
    subroutine finalize_density_accum( self, rho_accum, l_kernel )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: rho_accum(self%hlims(1):self%hlims(2),&
                                                                               &self%lims3(2,1):self%lims3(2,2),&
                                                                               &self%lims3(3,1):self%lims3(3,2))
        logical,              intent(in)    :: l_kernel
        real(dp), allocatable :: shsum(:)
        integer,  allocatable :: shcnt(:)
        real,     allocatable :: shfloor(:), shthr(:)
        integer                 :: h, k, cdim(3), m, phys(3), sh, rho_lim
        integer                 :: khat_lim, work_lim
        real                    :: denom, rval
        integer(timer_int_kind) :: tp
        call self%update_lambda_from_density(rho_accum)
        cdim = self%cdim
        call self%build_ml_prior_from_density(rho_accum)
        ! data reaches |loc| <= padf*Rnat only; beyond it rho is zero and the modes
        ! unconstrained. A singular (PSD) preconditioner keeps the Krylov space out of them
        rho_lim = self%padf * self%Rnat
        ! D extends past the source sphere only by rounding and the finite stencil (exact bound)
        khat_lim = rho_lim + ceiling(sqrt(3.0) * (real(self%iwinsz) + 0.5))
        work_lim = rho_lim
        if( l_kernel ) work_lim = max(work_lim, khat_lim)
        if( allocated(self%precond) ) deallocate(self%precond)
        allocate(self%precond(cdim(1),cdim(2),cdim(3)), source=0.0)
        if( l_kernel )then
            if( allocated(self%Khat) ) deallocate(self%Khat)
            allocate(self%Khat(cdim(1),cdim(2),cdim(3)), source=0.0)
        endif
        ! PASS 1: shell-mean rho over the sampled voxels only (zeros would drag the floor down)
        tp = clock_count()
        allocate(shsum(0:rho_lim), shcnt(0:rho_lim))
        call self%density_shell_sums(rho_accum, DSUM_FLOOR, rho_lim, shsum, shcnt)
        allocate(shfloor(0:rho_lim), shthr(0:rho_lim), source=0.0)
        do sh = 0, rho_lim
            if( shcnt(sh) > 0 )then
                shfloor(sh) = PCG_RHO_FLOOR_FRAC   * real(shsum(sh) / real(shcnt(sh),dp))
                shthr(sh)   = PCG_RHO_SAMPLED_FRAC * real(shsum(sh) / real(shcnt(sh),dp))
            endif
        end do
        deallocate(shsum, shcnt)
        self%t_fin_rho = clock_seconds_since(tp)
        ! PASS 2: guarded reciprocal and packed Khat; an empty shell stays unconstrained.
        ! A voxel below shthr is unmeasured: the support cut spreads b into it, and dividing by the
        ! floor alone would amplify that ~1/PCG_RHO_FLOOR_FRAC times (centre spike, Nyquist layer)
        tp = clock_count()
        ! physical addresses as comp_addr_phys, hoisted per (k,m) row
        !$omp parallel do collapse(2) default(shared) private(h,k,m,phys,sh,denom,rval) schedule(static)
        do m = self%lims3(3,1), self%lims3(3,2)
            do k = self%lims3(2,1), self%lims3(2,2)
                phys(3) = m + 1; if( m < 0 ) phys(3) = phys(3) + cdim(3)
                phys(2) = k + 1; if( k < 0 ) phys(2) = phys(2) + cdim(2)
                do h = 0, self%lims3(1,2)
                    sh = nint(sqrt(real(h*h + k*k + m*m)))
                    if( sh > work_lim ) cycle
                    phys(1) = h + 1
                    if( l_kernel .and. sh <= khat_lim )then
                        self%Khat(phys(1),phys(2),phys(3)) = rho_accum(h,k,m)
                    endif
                    if( sh <= rho_lim )then
                        rval  = max(rho_accum(h,k,m), 0.0)
                        denom = 0.0
                        if( rval >= shthr(sh) ) denom = rval + shfloor(sh)
                        if( self%l_ml_prior )then
                            denom = denom + self%ml_prior(phys(1),phys(2),phys(3)) / self%padsc**2
                        endif
                        if( denom > 0.0 )then
                            self%precond(phys(1),phys(2),phys(3)) = 1.0 / denom
                        endif
                    endif
                end do
            end do
        end do
        !$omp end parallel do
        self%t_fin_fold = clock_seconds_since(tp)
        self%l_precond = .true.
        deallocate(shfloor, shthr)
        ! a rebuilt preconditioner carries no ridge term yet
        self%precond_ridge = 0.0
        call self%fold_ridges_into_precond
    end subroutine finalize_density_accum

    ! the shell sums of D over its h >= 0 half for one statistic (DSUM_SCALE, DSUM_PRIOR, DSUM_FLOOR; shells 0 to nsh),
    ! in one order at every team: each layer of the third index summed by one thread (layer_shell_sums), the layers then
    ! added in ascending order. The counts are integers and need no order
    subroutine density_shell_sums( self, rho_accum, which, nsh, shsum, shcnt )
        class(reconstructor), intent(in)  :: self
        real,                 intent(in)  :: rho_accum(self%hlims(1):self%hlims(2),&
                                                                           &self%lims3(2,1):self%lims3(2,2),&
                                                                           &self%lims3(3,1):self%lims3(3,2))
        integer,              intent(in)  :: which, nsh
        real(dp),             intent(out) :: shsum(0:nsh)
        integer,              intent(out) :: shcnt(0:nsh)
        real(dp), allocatable :: lsum(:,:)
        integer,  allocatable :: lcnt(:,:)
        integer :: m
        logical :: l_invalid
        if( which /= DSUM_SCALE .and. which /= DSUM_PRIOR .and. which /= DSUM_FLOOR ) THROW_HARD('unknown shell sum; density_shell_sums')
        allocate(lsum(0:nsh,self%lims3(3,1):self%lims3(3,2)), lcnt(0:nsh,self%lims3(3,1):self%lims3(3,2)))
        call self%layer_shell_sums(rho_accum, which, nsh, lsum, lcnt, l_invalid)
        if( l_invalid ) THROW_HARD('invalid value in raw PCG density accumulator')
        shsum = 0.0_dp
        shcnt = 0
        do m = self%lims3(3,1), self%lims3(3,2)
            shsum = shsum + lsum(:,m)
            shcnt = shcnt + lcnt(:,m)
        end do
        deallocate(lsum, lcnt)
    end subroutine density_shell_sums

    ! per layer m of the third index its shell sums of D in double, lsum(:,m), and counts, lcnt(:,m), the layer summed by
    ! one thread in memory order whatever the team; l_invalid flags a non-finite or negative value (DSUM_SCALE)
    subroutine layer_shell_sums( self, rho_accum, which, nsh, lsum, lcnt, l_invalid )
        class(reconstructor), intent(in)  :: self
        real,                 intent(in)  :: rho_accum(self%hlims(1):self%hlims(2),&
                                                                           &self%lims3(2,1):self%lims3(2,2),&
                                                                           &self%lims3(3,1):self%lims3(3,2))
        integer,              intent(in)  :: which, nsh
        real(dp),             intent(out) :: lsum(0:nsh,self%lims3(3,1):self%lims3(3,2))
        integer,              intent(out) :: lcnt(0:nsh,self%lims3(3,1):self%lims3(3,2))
        logical,              intent(out) :: l_invalid
        integer :: h, k, m, rsq, rsq_lim, sh
        real    :: rval
        rsq_lim   = (self%padf*self%Rnat)**2
        l_invalid = .false.
        !$omp parallel do default(shared) private(h,k,m,rsq,sh,rval) schedule(dynamic,1) proc_bind(close)&
        !$omp reduction(.or.:l_invalid)
        do m = self%lims3(3,1), self%lims3(3,2)
            lsum(:,m) = 0.0_dp
            lcnt(:,m) = 0
            do k = self%lims3(2,1), self%lims3(2,2)
                do h = 0, self%lims3(1,2)
                    rsq  = h*h + k*k + m*m
                    rval = rho_accum(h,k,m)
                    select case(which)
                        case(DSUM_SCALE)
                            if( rsq > rsq_lim ) cycle
                            sh = min(ceiling(sqrt(real(rsq)) / real(self%padf)), nsh)
                            if( .not. ieee_is_finite(rval) .or. rval < 0.0 )then
                                l_invalid = .true.
                                cycle
                            endif
                        case(DSUM_PRIOR)
                            sh = nint(real(nint(sqrt(real(rsq)))) / real(self%padf))
                            if( sh < 0 .or. sh > nsh .or. rval <= 0.0 ) cycle
                        case DEFAULT
                            ! DSUM_FLOOR
                            sh = nint(sqrt(real(rsq)))
                            if( sh > nsh .or. rval <= 0.0 ) cycle
                    end select
                    lsum(sh,m) = lsum(sh,m) + real(rval,dp)
                    lcnt(sh,m) = lcnt(sh,m) + 1
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine layer_shell_sums

    ! Gram kernel from D, the standard NUFFT construction: |T|^2 scattered onto the padf*box lattice is
    ! itself the multiplier (H p = crop(IFFT(Khat FFT(pad p)))); the matrix-free operator's impulse
    ! response would be the gridding density
    subroutine finalize_khat( self, device )
        class(reconstructor),        intent(inout) :: self
        class(rec_device), optional, intent(inout) :: device
        complex(c_float_complex), pointer :: cptr(:,:,:)
        real(c_float),            pointer :: rptr(:,:,:)
        integer                 :: i, j, k, cdim(3)
        integer(timer_int_kind) :: tp
        ! divide out the DEPOSITION envelope: scattering |T|^2 through the KB window
        ! multiplies the real-space kernel by the window's transform, a second
        ! envelope distinct from the gather's; separable exact stencil transform.
        tp = clock_count()
        if( present(device) )then
            call device%finalize_kernel(self%Khat, self%dep1d, REC_DEPOSITION_FLOOR)
        else
            call self%ensure_wimg
            ! The kernel is real, so its packed transform is Khat.
            call self%wimg%get_cmat_ptr(cptr)
            cdim = self%wimg%get_array_shape()
            !$omp parallel do collapse(3) default(shared) private(i,j,k) schedule(static) proc_bind(close)
            do k = 1, cdim(3)
                do j = 1, cdim(2)
                    do i = 1, cdim(1)
                        cptr(i,j,k) = cmplx(self%Khat(i,j,k), 0.)
                    end do
                end do
            end do
            !$omp end parallel do
            call self%wimg%set_ft(.true.)
            call self%wimg%ifft()
            call self%wimg%get_rmat_ptr(rptr)
            !$omp parallel do default(shared) private(k) schedule(static)
            do k = 1, self%boxpd
                call self%divide_deposition_plane(rptr, k)
            end do
            !$omp end parallel do
            call self%wimg%fft()
            !$omp parallel do collapse(3) default(shared) private(i,j,k) schedule(static) proc_bind(close)
            do k = 1, cdim(3)
                do j = 1, cdim(2)
                    do i = 1, cdim(1)
                        self%Khat(i,j,k) = real(cptr(i,j,k))
                    end do
                end do
            end do
            !$omp end parallel do
        endif
        self%l_kernel = .true.
        call self%calibrate_kernel
        self%t_fin_kernel = clock_seconds_since(tp)
    end subroutine finalize_khat

    ! analytic scale of Khat relative to the matrix-free operator: padsc**2. The trailing path
    ! builds Khat from a stored accumulator with no particles resident, so only an analytic factor
    ! works
    subroutine calibrate_kernel( self )
        class(reconstructor), intent(inout) :: self
        self%Khat = self%Khat * self%padsc**2
    end subroutine calibrate_kernel

    ! PRIVATE HELPERS

    ! |T_i|^2 = |C_i|^2 / sigma2_i over the lims2 disk. The unit-modulus shift
    ! phase cancels in conjg(T) T, so the normal operator needs only this real,
    ! iteration-invariant weight (the RHS needs the complex T, transfer_plane_cmplx).
    ! The worksharing loops are ORPHANED: inside a parallel region the CTF work is
    ! spread across the team, outside one it runs serially; every element is
    ! written inside a workshared loop
    subroutine absT2_plane( self, iptcl, absT2 )
        class(reconstructor), intent(in)  :: self
        integer,              intent(in)  :: iptcl
        real,                 intent(out) :: absT2(self%lims2(1,1):self%lims2(1,2),&
                                                                      &self%lims2(2,1):self%lims2(2,2))
        type(ctf)     :: tfun
        type(ctfvars) :: ctfvals
        real          :: cval, sum_df, diff_df, angast, wl, half_wl2_cs, accc, phc, cterm, df, phsh, s2
        integer       :: h, k, shell
        logical       :: l_ctf, l_flip
        if( .not. self%l_use_ctf )then
            !$omp do collapse(2) schedule(static)
            do k = self%lims2(2,1), self%lims2(2,2)
                do h = self%lims2(1,1), self%lims2(1,2)
                    absT2(h,k) = 1.0
                end do
            end do
            !$omp end do
            return
        endif
        ! same ctfflag semantics as build_transfer; |CTF|^2 = CTF^2, so only NO matters here
        l_ctf  = self%ctfparms(iptcl)%ctfflag /= CTFFLAG_NO
        l_flip = self%ctfparms(iptcl)%ctfflag == CTFFLAG_FLIP
        if( l_ctf )then
            tfun = ctf(self%ctfparms(iptcl)%smpd, self%ctfparms(iptcl)%kv, &
                &self%ctfparms(iptcl)%cs, self%ctfparms(iptcl)%fraca)
            call tfun%init(self%ctfparms(iptcl)%dfx, self%ctfparms(iptcl)%dfy, self%ctfparms(iptcl)%angast)
            ! flat, call-free form of ft_map_ctf_kernel over the both-sign-h disk (LUTs)
            ctfvals     = tfun%get_ctfvars(self%ctfparms(iptcl)%phshift)
            wl          = ctfvals%wl
            half_wl2_cs = 0.5 * wl * wl * ctfvals%cs
            sum_df      = ctfvals%dfx + ctfvals%dfy
            diff_df     = ctfvals%dfx - ctfvals%dfy
            angast      = ctfvals%angast
            accc        = ctfvals%amp_contr_const
            phc         = ctfvals%phshift
        endif
        !$omp do collapse(2) schedule(static) private(cval,shell,cterm,df,phsh,s2)
        do k = self%lims2(2,1), self%lims2(2,2)
            do h = self%lims2(1,1), self%lims2(1,2)
                if( h*h + k*k > self%sqlp )then
                    absT2(h,k) = 0.
                else
                    cval = 1.0
                    if( l_ctf )then
                        s2    = self%spafreqsq_lut(h,k)
                        cterm = cos( 2.0 * (self%ang_lut(h,k) - angast) )
                        df    = 0.5 * ( sum_df + cterm * diff_df )
                        phsh  = PI * wl * s2 * (df - half_wl2_cs * s2)
                        cval  = sin( phsh + phc + accc )
                        if( l_flip ) cval = abs(cval)
                    endif
                    shell      = self%shell_lut(h,k)
                    absT2(h,k) = cval * cval * self%wts(iptcl) * self%inv_sig2(shell)
                endif
            end do
        end do
        !$omp end do
    end subroutine absT2_plane

    ! full complex T_i of cached particle iptcl (RHS only)
    subroutine transfer_plane_cmplx( self, iptcl, T )
        class(reconstructor), intent(in)  :: self
        integer,              intent(in)  :: iptcl
        complex,              intent(out) :: T(self%lims2(1,1):self%lims2(1,2),&
                                                               &self%lims2(2,1):self%lims2(2,2))
        T = self%build_transfer(self%ctfparms(iptcl), self%shifts(:,iptcl), self%sqrt_wts(iptcl) * self%rsqrt_sig2)
    end subroutine transfer_plane_cmplx

    ! the plane values of the fused accumulation for particle iptcl, a record per sample (the weighted value's real and
    ! imaginary parts, |T|^2) with k fastest, as the walk reads them; CTF evaluated once per sample; serial, so callers
    ! thread over planes
    subroutine plane_values( self, iptcl, y_plane, pv )
        class(reconstructor), intent(in)  :: self
        integer,              intent(in)  :: iptcl
        complex,              intent(in)  :: y_plane(self%lims2(1,1):self%lims2(1,2),&
                                                                      &self%lims2(2,1):self%lims2(2,2))
        real,                 intent(out) :: pv(3, self%lims2(2,1):self%lims2(2,2), self%lims2(1,1):self%lims2(1,2))
        type(ctf)     :: tfun
        type(ctfvars) :: ctfvals
        complex       :: tval, wval
        real          :: cval, arg, sw, sum_df, diff_df, angast, wl, half_wl2_cs
        real          :: accc, phc, cterm, df, phsh, s2
        integer       :: h, k, shell
        logical       :: l_ctf, l_flip
        l_ctf  = self%ctfparms(iptcl)%ctfflag /= CTFFLAG_NO
        l_flip = self%ctfparms(iptcl)%ctfflag == CTFFLAG_FLIP
        if( l_ctf )then
            tfun = ctf(self%ctfparms(iptcl)%smpd, self%ctfparms(iptcl)%kv, &
                &self%ctfparms(iptcl)%cs, self%ctfparms(iptcl)%fraca)
            call tfun%init(self%ctfparms(iptcl)%dfx, self%ctfparms(iptcl)%dfy, &
                &self%ctfparms(iptcl)%angast)
            ctfvals     = tfun%get_ctfvars(self%ctfparms(iptcl)%phshift)
            wl          = ctfvals%wl
            half_wl2_cs = 0.5 * wl * wl * ctfvals%cs
            sum_df      = ctfvals%dfx + ctfvals%dfy
            diff_df     = ctfvals%dfx - ctfvals%dfy
            angast      = ctfvals%angast
            accc        = ctfvals%amp_contr_const
            phc         = ctfvals%phshift
        endif
        do h = self%lims2(1,1), self%lims2(1,2)
            do k = self%lims2(2,1), self%lims2(2,2)
                if( h*h + k*k > self%sqlp )then
                    pv(:,k,h) = 0.
                    cycle
                endif
                if( .not. self%l_use_ctf )then
                    pv(1,k,h) = real(y_plane(h,k))
                    pv(2,k,h) = aimag(y_plane(h,k))
                    pv(3,k,h) = 1.0
                    cycle
                endif
                cval = 1.0
                if( l_ctf )then
                    s2    = self%spafreqsq_lut(h,k)
                    cterm = cos(2.0 * (self%ang_lut(h,k) - angast))
                    df    = 0.5 * (sum_df + cterm * diff_df)
                    phsh  = PI * wl * s2 * (df - half_wl2_cs * s2)
                    cval  = sin(phsh + phc + accc)
                    if( l_flip ) cval = abs(cval)
                endif
                shell = self%shell_lut(h,k)
                arg   = 2.0 * PI * (real(h) * self%shifts(1,iptcl) + &
                    &real(k) * self%shifts(2,iptcl)) / real(self%box)
                sw    = self%sqrt_wts(iptcl) * self%rsqrt_sig2(shell)
                tval  = cval * cmplx(cos(arg), sin(arg)) * sw
                wval  = conjg(tval) * y_plane(h,k) * sw
                pv(1,k,h) = real(wval)
                pv(2,k,h) = aimag(wval)
                pv(3,k,h) = cval * cval * self%wts(iptcl) * self%inv_sig2(shell)
            end do
        end do
    end subroutine plane_values

    ! folds a full-range (both-sign h) accumulator into the packed h>=0 storage and
    ! inverse-FFTs it. The redundant Nyquist mate h = lims3(1,2) is never produced by
    ! the wrapping scatter; its value lives at -lims3(1,2), where the wrap table sends it
    function fold_and_ifft( self, vol_accum ) result( z )
        class(reconstructor), intent(inout) :: self
        complex,              intent(in)    :: vol_accum(self%lims3(1,1):self%lims3(1,2),&
                                                                            &self%lims3(2,1):self%lims3(2,2),&
                                                                            &self%lims3(3,1):self%lims3(3,2))
        real, allocatable :: z(:,:,:)
        integer(timer_int_kind) :: tp
        call self%ensure_wimg
        if( self%l_profile ) tp = clock_count()
        ! the accumulator of Hermitian planes: its h >= 0 half as it is
        z = self%rec_lattice%fold_lattice_accum(vol_accum, self%wimg, .false.)
        if( self%l_profile ) self%t_fold = self%t_fold + clock_seconds_since(tp)
    end function fold_and_ifft

    ! fold_and_ifft of the half accumulator (rec_lattice's fold_half_accum)
    function fold_half_and_ifft( self, half ) result( z )
        class(reconstructor), intent(inout) :: self
        complex,              intent(in)    :: half(self%hlims(1):self%hlims(2),&
                                                                        &self%lims3(2,1):self%lims3(2,2),&
                                                                        &self%lims3(3,1):self%lims3(3,2))
        real, allocatable :: z(:,:,:)
        integer(timer_int_kind) :: tp
        call self%ensure_wimg
        if( self%l_profile ) tp = clock_count()
        z = self%rec_lattice%fold_half_accum(half, self%wimg)
        if( self%l_profile ) self%t_fold = self%t_fold + clock_seconds_since(tp)
    end function fold_half_and_ifft

    ! z = M^-1 r via FFT, diagonal multiply, inverse FFT. rho is the diagonal of
    ! the bare operator T while the solve targets H = E^-1 T E^-1, so H^-1 =
    ! E T^-1 E: the real-space envelope brackets the Fourier divide (env, not
    ! invenv); omitting it mis-preconditions by E^2
    function apply_precond( self, r ) result( z )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: r(self%box,self%box,self%box)
        real, allocatable :: z(:,:,:)
        allocate(z(self%box,self%box,self%box))
        call self%apply_precond_to(r, z)
    end function apply_precond

    ! apply_precond into the caller's array
    subroutine apply_precond_to( self, r, z )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: r(self%box,self%box,self%box)
        real,                 intent(out)   :: z(self%box,self%box,self%box)
        real,                     allocatable :: rw(:,:,:)
        complex(c_float_complex), pointer     :: cptr(:,:,:)
        integer                 :: cdim(3), i, j, k
        integer(timer_int_kind) :: tp
        if( .not. self%l_precond )then
            z = r
            call self%mask_mul(z)
            return
        endif
        call self%ensure_wimg
        if( self%l_profile ) tp = clock_count()
        allocate(rw(self%box,self%box,self%box))
        call mul_lines(self%box, r, self%env, rw)
        call self%embed_fft(rw)
        deallocate(rw)
        call self%wimg%get_cmat_ptr(cptr)
        cdim = self%wimg%get_array_shape()
        !$omp parallel do collapse(3) default(shared) private(i,j,k) &
        !$omp schedule(static) proc_bind(close)
        do k = 1, cdim(3)
            do j = 1, cdim(2)
                do i = 1, cdim(1)
                    cptr(i,j,k) = cptr(i,j,k) * self%precond(i,j,k)
                end do
            end do
        end do
        !$omp end parallel do
        call self%ifft_crop(z)
        call mul_lines_inplace(self%box, z, self%env)
        ! z inside the support keeps the whole Krylov space there (M^-1 is a Fourier diagonal)
        if( self%l_mask ) call mul_lines_inplace(self%box, z, self%mask)
        if( self%l_profile ) self%t_prec = self%t_prec + clock_seconds_since(tp)
    end subroutine apply_precond_to

    ! GETTERS

    pure function get_lims2( self ) result( lims2 )
        class(reconstructor), intent(in) :: self
        integer :: lims2(2,2)
        lims2 = self%lims2
    end function get_lims2

    pure integer function get_nptcls( self )
        class(reconstructor), intent(in) :: self
        get_nptcls = self%nptcls
    end function get_nptcls

    pure real function get_data_scale( self )
        class(reconstructor), intent(in) :: self
        get_data_scale = self%data_scale
    end function get_data_scale

    ! real-space diagonal of the data operator (mean of D over all native
    ! shells, x padsc^2), used by the atomicity prior
    pure real function get_realspace_diagonal( self )
        class(reconstructor), intent(in) :: self
        get_realspace_diagonal = self%realspace_diag
    end function get_realspace_diagonal

    pure real function get_effective_lambda( self )
        class(reconstructor), intent(in) :: self
        get_effective_lambda = self%lambda
    end function get_effective_lambda

    ! SOLVER

    ! preconditioned CG solve of H x = b from every observed plane at once; kept
    ! for the test commanders. Production streams batches through begin_accum /
    ! accumulate_batch / end_accum and calls solve_accum
    subroutine solve( self, y_planes, x, maxits, rtol, rel_res_hist, niters, outcome )
        class(reconstructor),                            intent(inout) :: self
        complex,                                         intent(in)    :: y_planes(self%lims2(1,1):self%lims2(1,2),&
                                                                                                                &self%lims2(2,1):self%lims2(2,2), *)
        real,                                            intent(inout) :: x(self%box,self%box,self%box)
        integer,                  optional,              intent(in)    :: maxits
        real,                     optional,              intent(in)    :: rtol
        real,                     allocatable, optional, intent(out)   :: rel_res_hist(:)
        integer,                  optional,              intent(out)   :: niters
        type(pcg_solver_outcome), optional,              intent(out)   :: outcome
        if( allocated(self%b_rhs) ) deallocate(self%b_rhs)
        self%b_rhs = self%apply_adjoint_all(y_planes)
        ! b' = P b, completing the (P H P) u = P b normal equations
        call self%mask_mul(self%b_rhs)
        self%l_rhs = .true.
        call self%solve_accum(x, maxits, rtol, rel_res_hist, niters, outcome)
    end subroutine solve

    ! Upload the same diagonals and active prior as the host operator, once per solve.
    subroutine load_device(self, device, x)
        class(reconstructor), intent(in)    :: self
        class(rec_device),    intent(inout) :: device
        real, contiguous,     intent(in)    :: x(:,:,:)
        if( self%l_ml_prior )then
            call device%load(self%b_rhs, x, self%Khat, self%lambda, self%ml_prior)
        else
            call device%load(self%b_rhs, x, self%Khat, self%lambda)
        endif
        call device%set_weights(self%env, self%precond, self%mask)
    end subroutine

    ! Solve against the prepared RHS. A warm start above start_max_rel_resid is discarded
    ! before the first iteration. mres_at_exit follows pcg_solver_options.
    subroutine solve_accum( self, x, maxits, rtol, rel_res_hist, niters, outcome, start_max_rel_resid, mres_at_exit, device )
        class(reconstructor),     target,                intent(inout) :: self
        real,                     target,                intent(inout) :: x(self%box,self%box,self%box)
        integer,                  optional,              intent(in)    :: maxits
        real,                     optional,              intent(in)    :: rtol
        real,                     allocatable, optional, intent(out)   :: rel_res_hist(:)
        integer,                  optional,              intent(out)   :: niters
        type(pcg_solver_outcome), optional,              intent(out)   :: outcome
        real,                     optional,              intent(in)    :: start_max_rel_resid
        logical,                  optional,              intent(in)    :: mres_at_exit
        class(rec_device),        optional,              intent(inout) :: device
        real, contiguous, pointer :: x_flat(:), b_flat(:)
        type(reconstructor_adapter) :: op
        type(pcg_solver_options)    :: options
        type(pcg_solver_outcome)    :: result
        if( .not. self%l_rhs ) THROW_HARD('end_accum has not been called; solve_accum')
        ! A shipped map contains window*u. Convert it to the solver variable u on entry.
        call self%window_div(x)
        options%maxits = 50
        if( present(maxits) ) options%maxits = maxits
        options%rtol = 1.0e-4
        if( present(rtol) ) options%rtol = rtol
        options%xtol = PCG_XTOL
        options%residual_replace = PCG_RESID_REPLACE
        options%track_preconditioned_residual = .true.
        if( present(mres_at_exit) ) options%mres_at_exit = mres_at_exit
        options%record_history = .true.
        options%tag = 'RECONSTRUCTOR PCG'
        if( present(start_max_rel_resid) ) options%start_max_rel_residual = start_max_rel_resid
        call self%reset_profile
        if( present(device) )then
            if( self%op_mode /= REC_OP_KERNEL .or. .not. self%l_kernel .or. self%l_atm_prior ) &
                &THROW_HARD('the reconstruction GPU requires a Fourier kernel with a scalar or Fourier-diagonal prior')
            call self%load_device(device, x)
            call pcg_iterate(device, options, result)
            call device%finish(x)
        else
            op%client => self
            x_flat(1:self%box**3) => x
            b_flat(1:self%box**3) => self%b_rhs
            call pcg_solve(op, b_flat, x_flat, options, result)
        endif
        if( trim(result%stop_reason) == PCG_STOP_INDEFINITE .and. .not. present(outcome) ) &
            &THROW_HARD('non-positive/non-finite dot(p,Hp); PCG lost positive-definiteness; solve')
        call self%window_mul(x)
        if( present(niters) ) niters = result%iteration_count
        if( present(rel_res_hist) ) allocate(rel_res_hist(result%iteration_count), &
            &source=result%rel_residual_history)
        if( present(outcome) ) outcome = result
        self%l_profile = .false.
    end subroutine solve_accum

    integer function reconstruction_vector_size( self ) result(n)
        class(reconstructor_adapter), intent(in) :: self
        n = self%client%box**3
    end function reconstruction_vector_size

    subroutine reconstruction_vector_apply( self, x, y )
        class(reconstructor_adapter), intent(inout) :: self
        real, contiguous, target,     intent(in)    :: x(:)
        real, contiguous, target,     intent(out)   :: y(:)
        real, pointer :: x3(:,:,:), y3(:,:,:)
        x3(1:self%client%box,1:self%client%box,1:self%client%box) => x
        y3(1:self%client%box,1:self%client%box,1:self%client%box) => y
        call self%client%apply_normal_to(x3, y3)
    end subroutine reconstruction_vector_apply

    subroutine reconstruction_vector_precond( self, r, z )
        class(reconstructor_adapter), intent(inout) :: self
        real, contiguous, target,     intent(in)    :: r(:)
        real, contiguous, target,     intent(out)   :: z(:)
        real, pointer :: r3(:,:,:), z3(:,:,:)
        r3(1:self%client%box,1:self%client%box,1:self%client%box) => r
        z3(1:self%client%box,1:self%client%box,1:self%client%box) => z
        call self%client%apply_precond_to(r3, z3)
    end subroutine reconstruction_vector_precond

    real(dp) function reconstruction_vector_dot( self, a, b ) result(value)
        class(reconstructor_adapter), intent(in) :: self
        real, contiguous, target,     intent(in) :: a(:), b(:)
        real, pointer :: a3(:,:,:), b3(:,:,:)
        a3(1:self%client%box,1:self%client%box,1:self%client%box) => a
        b3(1:self%client%box,1:self%client%box,1:self%client%box) => b
        value = self%client%dot_real_volume(a3,b3)
    end function reconstruction_vector_dot

    ! Closed-form regularized map: the base solution's padded Fourier coefficients scaled voxelwise by
    ! (rho+floor)/(rho+floor+P_tau) = 1 - P_tau*precond, the diagonal model's optimum. The residuals against the
    ! P_tau (replay) system measure the support-crop coupling this omits (diagnostics only; -1 unless residuals,
    ! default .true.: three padded operator applications). x is window*u in and out.
    subroutine shrink_by_ml_prior( self, x, rel_resid_l2, rel_resid_m, residuals, device )
        class(reconstructor),        intent(inout) :: self
        real,                        intent(inout) :: x(self%box,self%box,self%box)
        real,                        intent(out)   :: rel_resid_l2, rel_resid_m
        logical,           optional, intent(in)    :: residuals
        class(rec_device), optional, intent(inout) :: device
        real, allocatable :: diag(:,:,:), u(:,:,:), r(:,:,:), z(:,:,:), bz(:,:,:)
        real(dp) :: bnorm, rnorm, bm, rm, hh, bh
        if( .not. self%l_rhs      ) THROW_HARD('end_accum has not been called; shrink_by_ml_prior')
        diag = self%ml_shrink_factor()
        ! output space -> solve domain, shrink, and back (see window_div)
        allocate(u(self%box,self%box,self%box), source=x)
        call self%window_div(u)
        if( present(device) )then
            call device%filter(u, diag)
        else
            u = self%apply_fourier_diagonal(u, diag)
        endif
        deallocate(diag)
        rel_resid_l2 = -1.0
        rel_resid_m  = -1.0
        if( present(residuals) )then
            if( .not. residuals )then
                x = u
                call self%window_mul(x)
                return
            endif
        endif
        ! residual of the closed form against the replay system, diagnostic only
        ! (b is copied out of self before it meets an intent(inout) dummy)
        if( present(device) )then
            call self%load_device(device, u)
            call device%residual(.false., bnorm, hh, bh)
            bm = device%precondition()
            call device%residual(.true., rnorm, hh, bh)
            rm = device%precondition()
            call device%finish(u)
            bnorm = sqrt(bnorm)
            rnorm = sqrt(rnorm)
        else
            allocate(r(self%box,self%box,self%box), source=self%b_rhs)
            bz    = self%apply_precond(r)
            bnorm = sqrt(self%dot_real_volume(r,r))
            bm    = self%dot_real_volume(r,bz)
            r     = r - self%apply_normal(u)
            z     = self%apply_precond(r)
            rnorm = sqrt(self%dot_real_volume(r,r))
            rm    = self%dot_real_volume(r,z)
        endif
        if( bnorm <= 0.0_dp ) THROW_HARD('zero right-hand side; nothing to regularize; shrink_by_ml_prior')
        rel_resid_l2 = real(rnorm / bnorm)
        rel_resid_m  = real(sqrt(max(rm,0.0_dp) / max(bm,epsilon(1.0_dp))))
        x = u
        call self%window_mul(x)
    end subroutine shrink_by_ml_prior

    ! The diagonal model's Wiener factor on wimg's cmat layout, (rho+floor)/(rho+floor+P_raw) =
    ! 1 - P_raw*precond, which shrink_by_ml_prior applies and unshrink_by_ml_prior inverts
    function ml_shrink_factor( self ) result( diag )
        use simple_ftiter, only: ftiter
        class(reconstructor), intent(inout) :: self
        type(ftiter) :: fit
        real, allocatable :: diag(:,:,:)
        integer :: cdim(3), i, j, k, logi(3), rho_lim
        if( .not. self%l_ml_prior ) THROW_HARD('PCG ML prior has not been built; ml_shrink_factor')
        if( .not. self%l_precond  ) THROW_HARD('PCG preconditioner has not been built; ml_shrink_factor')
        call fit%new([self%boxpd,self%boxpd,self%boxpd], self%smpd)
        cdim = self%cdim
        if( any(shape(self%precond) /= cdim) .or. any(shape(self%ml_prior) /= cdim) ) &
            &THROW_HARD('PCG preconditioner/prior shape mismatch; ml_shrink_factor')
        allocate(diag(cdim(1),cdim(2),cdim(3)), source=1.0)
        ! precond = 1/(rho+floor+P_raw) here (the prior was attached before end_accum or regularize_finalized),
        ! 1/P_raw at unmeasured voxels (factor 0), ml_prior = P_raw*padsc**2; below the prior's high-pass (ml_prior 0)
        ! the factor is 1. Beyond the data sphere it is 0: the base map holds only support-leaked noise there
        rho_lim = self%padf * self%Rnat
        !$omp parallel do collapse(3) default(shared) private(i,j,k,logi) schedule(static)
        do k = 1, cdim(3)
            do j = 1, cdim(2)
                do i = 1, cdim(1)
                    logi = fit%comp_addr_logi(i,j,k)
                    if( nint(sqrt(real(sum(logi**2)))) > rho_lim )then
                        diag(i,j,k) = 0.0
                    else
                        diag(i,j,k) = min(1.0, max(0.0, 1.0 - &
                            &(self%ml_prior(i,j,k) / self%padsc**2) * self%precond(i,j,k)))
                    endif
                end do
            end do
        end do
        !$omp end parallel do
    end function ml_shrink_factor

    ! The Wiener filter of a regularized solve undone, isotropically: v's padded coefficients divided by the
    ! shrink factor averaged over the measured voxels of their shell, 1 + 1/SSNR of the shell for the diagonal
    ! model (a voxelwise inverse would amplify the least-sampled voxels by up to P/rho, and the crop to the
    ! native box would spread them over every shell), and zeroed in shells without a measured voxel and beyond
    ! the data sphere. v is a native-box volume without the window (a caller's own solution on its support)
    subroutine unshrink_by_ml_prior( self, v )
        class(reconstructor), intent(inout) :: self
        real,                 intent(inout) :: v(self%box,self%box,self%box)
        real,     allocatable :: diag(:,:,:)
        real(dp), allocatable :: fsum(:)
        integer,  allocatable :: fcnt(:)
        integer :: cdim(3), i, j, k, logi(3), sh, nsh
        diag = self%ml_shrink_factor()
        call self%ensure_wimg
        cdim = shape(diag)
        nsh  = nint(sqrt(3.) * real(self%boxpd)) + 1
        allocate(fsum(0:nsh), source=0.0_dp)
        allocate(fcnt(0:nsh), source=0)
        ! serial: the shell sums in a fixed order
        do k = 1, cdim(3)
            do j = 1, cdim(2)
                do i = 1, cdim(1)
                    if( diag(i,j,k) <= 0.0 ) cycle
                    logi = self%wimg%comp_addr_logi(i,j,k)
                    sh   = nint(sqrt(real(sum(logi**2))))
                    fsum(sh) = fsum(sh) + real(diag(i,j,k),dp)
                    fcnt(sh) = fcnt(sh) + 1
                end do
            end do
        end do
        !$omp parallel do collapse(3) default(shared) private(i,j,k,logi,sh) schedule(static)
        do k = 1, cdim(3)
            do j = 1, cdim(2)
                do i = 1, cdim(1)
                    logi = self%wimg%comp_addr_logi(i,j,k)
                    sh   = nint(sqrt(real(sum(logi**2))))
                    if( fcnt(sh) > 0 .and. diag(i,j,k) > 0.0 )then
                        diag(i,j,k) = real(real(fcnt(sh),dp) / fsum(sh))
                    else
                        diag(i,j,k) = 0.0
                    endif
                end do
            end do
        end do
        !$omp end parallel do
        v = self%apply_fourier_diagonal(v, diag)
        deallocate(diag, fsum, fcnt)
    end subroutine unshrink_by_ml_prior

    ! P p, the ML prior's padded Fourier diagonal on a native-box volume (the prior's term of
    ! apply_normal), for a caller that minimises its own objective under this prior
    function apply_ml_prior( self, p ) result( q )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: p(self%box,self%box,self%box)
        real, allocatable :: q(:,:,:)
        if( .not. self%l_ml_prior ) THROW_HARD('PCG ML prior has not been built; apply_ml_prior')
        q = self%apply_fourier_diagonal(p, self%ml_prior)
    end function apply_ml_prior

    ! z = M r, the solve's density preconditioner (with the prior once attached), for a caller that
    ! minimises its own objective with it
    function apply_preconditioner( self, r ) result( z )
        class(reconstructor), intent(inout) :: self
        real,                 intent(in)    :: r(self%box,self%box,self%box)
        real, allocatable :: z(:,:,:)
        if( .not. self%l_precond ) THROW_HARD('PCG preconditioner has not been built; apply_preconditioner')
        z = self%apply_precond(r)
    end function apply_preconditioner

    ! Solve, retrying once from zero when a nonzero start loses positive-
    ! definiteness (the solver itself discards a start worse than zero).
    ! Compute-only, so safe inside the concurrent half sections; reporting
    ! and fatal handling belong to handle_cold_restart_outcome. mres_at_exit: see pcg_solver_options.
    subroutine solve_with_cold_restart( recop, x, l_nonzero, maxits, rtol, rel_res_hist, niters, outcome, mres_at_exit, device )
        class(reconstructor),           intent(inout) :: recop
        real,                           intent(inout) :: x(:,:,:)
        logical,                        intent(in)    :: l_nonzero
        integer,                        intent(in)    :: maxits
        real,                           intent(in)    :: rtol
        real,              allocatable, intent(out)   :: rel_res_hist(:)
        integer,                        intent(out)   :: niters
        type(pcg_solver_outcome),       intent(out)   :: outcome
        logical,           optional,    intent(in)    :: mres_at_exit
        class(rec_device), optional,    intent(inout) :: device
        type(pcg_solver_outcome) :: first_failure
        if( l_nonzero )then
            call recop%solve_accum(x, maxits=maxits, rtol=rtol, rel_res_hist=rel_res_hist, niters=niters, &
                &outcome=outcome, start_max_rel_resid=REC_START_MAX_REL_RESID, mres_at_exit=mres_at_exit, device=device)
        else
            call recop%solve_accum(x, maxits=maxits, rtol=rtol, rel_res_hist=rel_res_hist, niters=niters, &
                &outcome=outcome, mres_at_exit=mres_at_exit, device=device)
        endif
        if( trim(outcome%stop_reason) /= PCG_STOP_INDEFINITE ) return
        if( .not. l_nonzero ) return
        if( outcome%start_rejected ) return ! already a zero start: fatal below
        first_failure = outcome
        x = 0.0
        if( allocated(rel_res_hist) ) deallocate(rel_res_hist)
        call recop%solve_accum(x, maxits=maxits, rtol=rtol, rel_res_hist=rel_res_hist, niters=niters, &
            &outcome=outcome, mres_at_exit=mres_at_exit, device=device)
        outcome%cold_restart_used = .true.
        outcome%restart_trigger_curvature = first_failure%failure_curvature
        outcome%restart_trigger_iteration = first_failure%failure_iteration
    end subroutine solve_with_cold_restart

    ! The regularized solve: the closed-form shrink of the base solution, then
    ! maxits_ml coupled PCG iterations from it (rtol=0, exactly that many; an
    ! indefinite stop falls back to the closed form; maxits_ml=0 ships the
    ! closed form). x_cf receives the closed form when iterations ran. mres_at_exit: see pcg_solver_options;
    ! cf_residuals: see shrink_by_ml_prior.
    subroutine solve_regularized( recop, x, maxits_ml, rel_res_hist, niters, outcome, x_cf, mres_at_exit, cf_residuals, device )
        class(reconstructor),           intent(inout) :: recop
        real,                           intent(inout) :: x(:,:,:)
        integer,                        intent(in)    :: maxits_ml
        real,              allocatable, intent(out)   :: rel_res_hist(:)
        integer,                        intent(out)   :: niters
        type(pcg_solver_outcome),       intent(out)   :: outcome
        real,              allocatable, intent(out)   :: x_cf(:,:,:)
        logical,           optional,    intent(in)    :: mres_at_exit, cf_residuals
        class(rec_device), optional,    intent(inout) :: device
        real    :: rel_l2, rel_m
        integer :: maxits_here
        maxits_here = maxits_ml
        call recop%shrink_by_ml_prior(x, rel_l2, rel_m, cf_residuals, device)
        if( maxits_here < 1 )then
            niters = 0
            allocate(rel_res_hist(0))
            outcome%stop_reason          = 'closed_form'
            outcome%requested_maxits     = 0
            outcome%iteration_count      = 0
            outcome%initial_rel_residual = rel_l2
            outcome%final_rel_residual   = rel_l2
            outcome%final_rel_residual_m = rel_m
            outcome%final_rel_update     = 0.0
            outcome%converged            = .true.
        else
            x_cf = x
            call recop%solve_accum(x, maxits=maxits_here, rtol=0.0, rel_res_hist=rel_res_hist, &
                &niters=niters, outcome=outcome, mres_at_exit=mres_at_exit, device=device)
            if( trim(outcome%stop_reason) == PCG_STOP_INDEFINITE )then
                x = x_cf
                niters = 0
                if( allocated(rel_res_hist) ) deallocate(rel_res_hist)
                allocate(rel_res_hist(0))
                outcome%stop_reason          = 'closed_form_fallback'
                outcome%iteration_count      = 0
                outcome%final_rel_residual   = rel_l2
                outcome%final_rel_residual_m = rel_m
                outcome%final_rel_update     = 0.0
                outcome%converged            = .true.
            endif
        endif
        outcome%closed_form_rel_residual   = rel_l2
        outcome%closed_form_rel_residual_m = rel_m
    end subroutine solve_regularized

    ! FSC between the solved regularized map and its closed-form start, its
    ! crossings and its minimum inside the pair's FSC>0.143 band. Serial.
    subroutine measure_closed_form_agreement( x_cf, x, box, smpd, band_shell, outcome )
        real,                     intent(in)    :: x_cf(:,:,:), x(:,:,:)
        integer,                  intent(in)    :: box, band_shell
        real,                     intent(in)    :: smpd
        type(pcg_solver_outcome), intent(inout) :: outcome
        real, allocatable :: corrs(:), res(:)
        type(image) :: img_cf, img
        real        :: fsc05, fsc0143
        integer     :: n
        n = fdim(box) - 1
        if( n < 1 ) return
        call img_cf%new([box,box,box], smpd)
        call img%new([box,box,box], smpd)
        call img_cf%set_rmat(x_cf, .false.)
        call img%set_rmat(x, .false.)
        call img_cf%fft()
        call img%fft()
        allocate(corrs(n), source=0.)
        call img_cf%fsc(img, corrs)
        res = get_resarr(box, smpd)
        call get_resolution(corrs, res, fsc05, fsc0143)
        outcome%closed_form_fsc05_res      = fsc05
        outcome%closed_form_fsc0143_res    = fsc0143
        outcome%closed_form_band_shell     = max(1, min(n, band_shell))
        outcome%closed_form_min_fsc_inband = minval(corrs(1:outcome%closed_form_band_shell))
        call img_cf%kill
        call img%kill
        deallocate(corrs, res)
    end subroutine measure_closed_form_agreement

    ! Serial reporting and failure boundary of solve_with_cold_restart: no log
    ! I/O or THROW_HARD inside the OpenMP sections.
    subroutine handle_cold_restart_outcome( outcome, context, half, solve_kind )
        type(pcg_solver_outcome), intent(in) :: outcome
        character(len=*),         intent(in) :: context, half, solve_kind
        character(len=256) :: error_message
        logical            :: l_restarted
        if( outcome%start_rejected )then
            write(logfhandle,'(A)') log_item('PCG '//trim(context), trim(half)//' '//trim(solve_kind)//&
                &': start worse than zero (INIT='//fmt_sci(outcome%rejected_start_initial, 3)//&
                &'); discarded, solved from zero')
        endif
        l_restarted = outcome%cold_restart_used
        if( l_restarted )then
            write(logfhandle,'(A)') log_item('PCG '//trim(context), trim(half)//' '//trim(solve_kind)//&
                &': CG from the nonzero start lost positive-definiteness at iteration '//&
                &int2str(outcome%restart_trigger_iteration)//' (dot(p,Hp)='//&
                &fmt_sci(real(outcome%restart_trigger_curvature), 4)//'); restarted from zero')
        endif
        if( trim(outcome%stop_reason) /= PCG_STOP_INDEFINITE ) return
        if( l_restarted )then
            error_message = 'PCG lost positive-definiteness from the cold restart as well; '//&
                &trim(context)//'/'//trim(half)//'/'//trim(solve_kind)
        else
            write(logfhandle,'(A)') log_item('PCG '//trim(context), trim(half)//' '//trim(solve_kind)//&
                &': cold CG lost positive-definiteness at iteration '//int2str(outcome%failure_iteration)//&
                &' (dot(p,Hp)='//fmt_sci(real(outcome%failure_curvature), 4)//')')
            error_message = 'PCG lost positive-definiteness from a cold start; '//trim(context)//'/'//&
                &trim(half)//'/'//trim(solve_kind)
        endif
        THROW_HARD(error_message)
    end subroutine handle_cold_restart_outcome

    ! Refuse a non-finite or empty solved map
    subroutine validate_solved_map( x, execution_mode, state, half, solve_kind )
        real,             intent(in) :: x(:,:,:)
        character(len=*), intent(in) :: execution_mode, half, solve_kind
        integer,          intent(in) :: state
        character(len=256) :: error_message
        real               :: peak
        if( any(.not. ieee_is_finite(x)) )then
            error_message = 'PCG '//trim(execution_mode)//' solve produced a non-finite map; state='// &
                &int2str(state)//' half='//trim(half)//' kind='//trim(solve_kind)
            THROW_HARD(error_message)
        endif
        peak = maxval(abs(x))
        if( peak <= 0.0 )then
            error_message = 'PCG '//trim(execution_mode)//' solve produced an empty map; state='// &
                &int2str(state)//' half='//trim(half)//' kind='//trim(solve_kind)
            THROW_HARD(error_message)
        endif
    end subroutine validate_solved_map

    ! One line per half and solve kind: the particles and the solve's seconds in fixed columns. The
    ! iteration count and the residuals are in the state's solve diagnostics file.
    subroutine report_rec_solve( execution_mode, state, half, solve_kind, nptcls, solve_time )
        character(len=*), intent(in) :: execution_mode, half, solve_kind
        integer,          intent(in) :: state, nptcls
        real(dp),         intent(in) :: solve_time
        character(len=128) :: msg
        write(msg,'(A,I0,1X,A4,1X,A,1X,I8,A,F8.2,A)') 'state ', state, half, &
            &trim(solve_kind)//repeat(' ', max(0, 7-len_trim(solve_kind))), nptcls, ' particles', real(solve_time), ' s'
        write(logfhandle,'(A)') log_item('PCG '//trim(execution_mode), trim(msg))
        call flush(logfhandle)
    end subroutine report_rec_solve

    ! One line per regularized half that ran coupled iterations from the
    ! closed form: where the start sat in the preconditioned norm, where the
    ! iterations left it, and how much of the in-band map they changed
    subroutine report_closed_form_agreement( execution_mode, state, half, result )
        character(len=*),         intent(in) :: execution_mode, half
        integer,                  intent(in) :: state
        type(pcg_solver_outcome), intent(in) :: result
        character(len=:), allocatable :: mres_tag
        if( result%closed_form_band_shell < 1 ) return
        mres_tag = 'MRES'
        if( mres_before_exit(result) ) mres_tag = 'MRES(it-1)'
        write(logfhandle,'(A)') log_item('PCG '//trim(execution_mode), 'state '//int2str(state)//' '//trim(half)//&
            &' ml, closed form to solved '//mres_tag//' '//fmt_sci(result%closed_form_rel_residual_m, 3)//' -> '//&
            &fmt_sci(result%final_rel_residual_m, 3)//&
            &', FSC(cf,solved) in band >= '//&
            &fmt_dec(result%closed_form_min_fsc_inband, 3)//', 0.5 at '//fmt_dec(result%closed_form_fsc05_res, 2)//' A')
        call flush(logfhandle)
    end subroutine report_closed_form_agreement

    ! MRES of the iteration before the exit (mres_at_exit=.false.; none after one iteration), which the report
    ! lines mark
    pure logical function mres_before_exit( outcome )
        type(pcg_solver_outcome), intent(in) :: outcome
        mres_before_exit = outcome%iteration_count > 0 .and. &
            &outcome%final_rel_residual_m_iter < outcome%iteration_count
    end function mres_before_exit

    ! Closed-form start diagnostics of a regularized solve
    subroutine write_closed_form_diagnostics( funit, result )
        integer,                  intent(in) :: funit
        type(pcg_solver_outcome), intent(in) :: result
        if( result%closed_form_rel_residual < 0.0 ) return
        write(funit,'(A,ES14.6)') 'closed_form_rel_resid_l2=',    result%closed_form_rel_residual
        write(funit,'(A,ES14.6)') 'closed_form_rel_resid_m=',     result%closed_form_rel_residual_m
        if( result%closed_form_band_shell < 1 ) return
        write(funit,'(A,I0)')     'closed_form_vs_solved_band_shell=',  result%closed_form_band_shell
        write(funit,'(A,ES14.6)') 'closed_form_vs_solved_min_fsc_inband=', result%closed_form_min_fsc_inband
        write(funit,'(A,F10.3)')  'closed_form_vs_solved_fsc05_A=',   result%closed_form_fsc05_res
        write(funit,'(A,F10.3)')  'closed_form_vs_solved_fsc0143_A=', result%closed_form_fsc0143_res
    end subroutine write_closed_form_diagnostics

    ! PROFILING

    subroutine reset_finalize_profile( self )
        class(reconstructor), intent(inout) :: self
        self%t_fin_rhs    = 0.0_dp
        self%t_fin_rho    = 0.0_dp
        self%t_fin_fold   = 0.0_dp
        self%t_fin_kernel = 0.0_dp
    end subroutine reset_finalize_profile

    subroutine report_finalize_profile( self, funit )
        class(reconstructor), intent(in) :: self
        integer, optional,    intent(in) :: funit
        real(dp) :: total
        integer  :: out_unit
        out_unit = logfhandle
        if( present(funit) ) out_unit = funit
        total = self%t_fin_rhs + self%t_fin_rho + self%t_fin_fold + self%t_fin_kernel
        write(out_unit,'(a)') '>>> PCG ACCUMULATOR FINALIZATION (seconds)'
        write(out_unit,'(a,f9.3)') '    RHS fold + deapod + support : ', self%t_fin_rhs
        write(out_unit,'(a,f9.3)') '    rho shell statistics        : ', self%t_fin_rho
        write(out_unit,'(a,f9.3)') '    fused reciprocal + Khat pack: ', self%t_fin_fold
        write(out_unit,'(a,f9.3)') '    kernel correction + FFT     : ', self%t_fin_kernel
        write(out_unit,'(a,f9.3)') '    ---- accounted subtotal     : ', total
    end subroutine report_finalize_profile

    subroutine reset_profile( self, l_on )
        class(reconstructor), intent(inout) :: self
        logical, optional,    intent(in)    :: l_on
        self%t_setvol = 0.0_dp
        self%t_cmatcp = 0.0_dp
        self%t_ploop  = 0.0_dp
        self%t_fold   = 0.0_dp
        self%t_khat   = 0.0_dp
        self%t_prec   = 0.0_dp
        self%l_profile = .true.
        if( present(l_on) ) self%l_profile = l_on
    end subroutine reset_profile

    ! per-iteration time split: particle loop (what the kernelized operator removes)
    ! vs FFT and lattice traffic (what only a Fourier-domain solve would remove)
    subroutine report_profile( self, niters, funit )
        class(reconstructor), intent(in) :: self
        integer,              intent(in) :: niters
        integer, optional,    intent(in) :: funit
        real(dp) :: rn, tot, ffts
        integer  :: out_unit
        if( niters < 1 ) return
        out_unit = logfhandle
        if( present(funit) ) out_unit = funit
        rn   = real(niters,dp)
        ffts = self%t_setvol + self%t_cmatcp + self%t_fold + self%t_prec
        tot  = ffts + self%t_ploop + self%t_khat
        write(out_unit,'(a)')    '>>> PCG PROFILE (seconds per iteration)'
        write(out_unit,'(a,f9.3)') '    pad + fwd FFT of iterate     : ', self%t_setvol / rn
        write(out_unit,'(a,f9.3)') '    get_cmat/set_cmat copies     : ', self%t_cmatcp / rn
        write(out_unit,'(a,f9.3)') '    particle loop                : ', self%t_ploop  / rn
        write(out_unit,'(a,f9.3)') '    kernel pointwise multiply    : ', self%t_khat   / rn
        write(out_unit,'(a,f9.3)') '    fold + inv FFT + crop        : ', self%t_fold   / rn
        write(out_unit,'(a,f9.3)') '    apply_precond (2 FFT)        : ', self%t_prec   / rn
        write(out_unit,'(a,f9.3)') '    ---- accounted subtotal      : ', tot / rn
        if( tot > 0.0_dp )then
            write(out_unit,'(a,f7.1,a)') '    particle loop is ', &
                &100.0_dp * self%t_ploop / tot, '% of accounted time'
            write(out_unit,'(a,f7.1,a)') '    FFT + lattice traffic is ', &
                &100.0_dp * ffts / tot, '% of accounted time'
        endif
    end subroutine report_profile

    ! out = a * w element by element, threaded over the lines of dimension 1: bit for bit the serial product
    subroutine mul_lines( n, a, w, out )
        integer, intent(in)  :: n
        real,    intent(in)  :: a(n,n,n), w(n,n,n)
        real,    intent(out) :: out(n,n,n)
        integer :: j, k
        !$omp parallel do collapse(2) default(shared) private(j,k) schedule(static) proc_bind(close)
        do k = 1, n
            do j = 1, n
                out(:,j,k) = a(:,j,k) * w(:,j,k)
            end do
        end do
        !$omp end parallel do
    end subroutine mul_lines

    ! v = v * w in place, threaded as mul_lines
    subroutine mul_lines_inplace( n, v, w )
        integer, intent(in)    :: n
        real,    intent(inout) :: v(n,n,n)
        real,    intent(in)    :: w(n,n,n)
        integer :: j, k
        !$omp parallel do collapse(2) default(shared) private(j,k) schedule(static) proc_bind(close)
        do k = 1, n
            do j = 1, n
                v(:,j,k) = v(:,j,k) * w(:,j,k)
            end do
        end do
        !$omp end parallel do
    end subroutine mul_lines_inplace

    ! SIZES

    ! the bytes a reconstructor of one state half holds while it accumulates nptcls particles under nsym operators:
    ! its lattice, lookup tables, envelope and its inverse, operators, the particles' poses, CTF and weights, and the
    ! raw accumulators
    integer(int64) function reconstructor_accum_bytes( box, smpd, nsym, nptcls ) result( b )
        integer, intent(in) :: box, nsym, nptcls
        real,    intent(in) :: smpd
        type(rec_lattice) :: lat
        type(ctfparams)   :: cp
        integer(int64)    :: n2, nh, ny, nz
        call lat%new_lattice(box, smpd)
        n2 = int(lat%lims2(1,2) - lat%lims2(1,1) + 1, int64) * int(lat%lims2(2,2) - lat%lims2(2,1) + 1, int64)
        nh = int(lat%hlims(2) - lat%hlims(1) + 1, int64)
        ny = int(lat%lims3(2,2) - lat%lims3(2,1) + 1, int64)
        nz = int(lat%lims3(3,2) - lat%lims3(3,1) + 1, int64)
        ! wrap, hrow, dep1d; the three lookup tables; env, invenv; symmats; rotmats, shifts, ctfparms, wts, sqrt_wts;
        ! inv_sig2, rsqrt_sig2; acc_work, b_work
        b = 4_int64 * int(size(lat%wrap) + size(lat%hrow) + size(lat%dep1d), int64) + 12_int64 * n2 + &
            &8_int64 * int(box, int64)**3 + 36_int64 * int(nsym, int64) + &
            &int(nptcls, int64) * (36_int64 + 8_int64 + int(storage_size(cp) / 8, int64) + 8_int64) + &
            &8_int64 * int(lat%lims2(1,2) + 1, int64) + 12_int64 * nh * ny * nz
        call lat%kill_lattice
    end function reconstructor_accum_bytes

    ! the bytes a half holds once end_accum has folded its accumulators: what an accumulating half holds less the
    ! accumulators, plus the right-hand side (twice when it is kept unprojected), the preconditioner, the kernel
    ! (l_kernel) and the work image the transforms use
    integer(int64) function reconstructor_finalized_bytes( box, smpd, nsym, nptcls, l_kernel, l_keep_rhs ) result( b )
        integer, intent(in) :: box, nsym, nptcls
        real,    intent(in) :: smpd
        logical, intent(in) :: l_kernel, l_keep_rhs
        type(rec_lattice) :: lat
        integer(int64)    :: nh, ny, nz, nvol, ncdim
        call lat%new_lattice(box, smpd)
        nh    = int(lat%hlims(2) - lat%hlims(1) + 1, int64)
        ny    = int(lat%lims3(2,2) - lat%lims3(2,1) + 1, int64)
        nz    = int(lat%lims3(3,2) - lat%lims3(3,1) + 1, int64)
        ncdim = product(int(lat%cdim, int64))
        nvol  = int(box, int64)**3
        b = reconstructor_accum_bytes(box, smpd, nsym, nptcls) - 12_int64 * nh * ny * nz + 4_int64 * nvol + &
            &4_int64 * ncdim + 8_int64 * ncdim
        if( l_keep_rhs ) b = b + 4_int64 * nvol
        if( l_kernel   ) b = b + 4_int64 * ncdim
        call lat%kill_lattice
    end function reconstructor_finalized_bytes

    ! the plane values the batch walk holds for a batch of nb particles at the box
    integer(int64) function reconstructor_walk_bytes( box, nb ) result( b )
        integer, intent(in) :: box, nb
        integer(int64) :: n2
        n2 = int(2 * (box / 2) + 1, int64)**2
        b  = 12_int64 * n2 * int(min(walk_chunk_planes(n2), max(1, nb)), int64)
    end function reconstructor_walk_bytes

    ! the planes of the walk's plane-value chunk for planes of n2 points
    integer function walk_chunk_planes( n2 )
        integer(int64), intent(in) :: n2
        walk_chunk_planes = int(max(1_int64, REC_ACC_CHUNK_BYTES / (12_int64 * n2)))
    end function walk_chunk_planes

end module simple_reconstructor
