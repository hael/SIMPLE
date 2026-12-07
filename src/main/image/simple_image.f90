!@descr: the abstract image data type and its methods. 2D/3D & FT/real all implemented by this class and FTs done in-place to reduce memory usage
module simple_image
use simple_core_module_api
use simple_math, only: parabolic_peak_offset
use simple_rnd,  only: rnd_key
use simple_fftw3
use simple_neighs
use gnufor2
use simple_ctf,     only: ctf
use simple_ftiter,  only: ftiter
use simple_fplane_grid, only: fplane_grid
use simple_imgfile, only: imgfile
use simple_winfuns, only: winfuns
implicit none

public :: image, image_stack, unmemoize_mask_coords, unmemoize_powspec_coords, window_inside
private
#include "simple_local_flags.inc"

!> planning budget of a measured FFTW plan (new with fft_measure): the planner keeps the best plan
!! found within it, and its wisdom stays in the process for every later plan of the same problem
real(dp), parameter :: FFTW_MEASURE_TIME_LIMIT = 10.0_dp
real(dp), parameter :: FFTW_NO_TIME_LIMIT      = -1.0_dp

! mask memoization
integer              :: mem_msk_box = 0
real,    allocatable :: mem_msk_cs(:), mem_msk_cs2(:)

! calc_pspec geometry memoization
integer              :: mem_pspec_box    = 0
real                 :: mem_pspec_mskrad = -1.
real,    allocatable :: mem_pspec_mask(:,:)
logical, allocatable :: mem_pspec_bg(:,:)
integer, allocatable :: mem_pspec_shell(:,:), mem_pspec_counts(:)

type :: image
    private
    logical                                :: ft          = .false. !< Fourier transformed or not
    integer                                :: ldim(3)     = [1,1,1] !< logical image dimensions
    integer                                :: nc                    !< number of F-comps
    real                                   :: smpd                  !< sampling distance
    type(ftiter)                           :: fit                   !< Fourier iterator object
    type(c_ptr)                            :: p                     !< c pointer for fftw allocation
    real(kind=c_float),            pointer :: rmat(:,:,:) => null() !< image pixels/voxels (in data)
    complex(kind=c_float_complex), pointer :: cmat(:,:,:) => null() !< Fourier components
    real                                   :: shconst(3)            !< shift constant
    type(c_ptr)                            :: plan_fwd              !< fftw plan for the image (fwd)
    type(c_ptr)                            :: plan_bwd              !< fftw plan for the image (bwd)
    integer                                :: array_shape(3)        !< shape of complex array
    logical                                :: wthreads    = .false. !< with threads flag
    logical                                :: existence   = .false. !< indicates existence
contains
    ! CONSTRUCTORS / LIFECYCLE, file: simple_image_core.f90
    procedure          :: new
    procedure          :: set_wthreads
    procedure          :: construct_thread_safe_tmp_imgs
    procedure          :: kill
    procedure          :: kill_thread_safe_tmp_imgs
    procedure          :: copy
    procedure          :: copy_fast
    procedure, private :: disc_img, disc_lmsk
    generic            :: disc => disc_img, disc_lmsk
    procedure          :: ring, soft_ring
    procedure          :: disc_sideview
    procedure          :: cylinder
    ! ARITHMETICS, file, file: simple_image_arith.f90
    procedure, private :: assign
    procedure, private :: assign_r2img
    procedure, private :: assign_c2img
    generic            :: assignment(=) => assign, assign_r2img, assign_c2img
    procedure, private :: subtraction
    generic            :: operator(-)   => subtraction
    procedure, private :: addition
    procedure, private :: addition_const_real
    generic            :: operator(+)   => addition, addition_const_real
    procedure, private :: multiplication
    procedure, private :: multiplication_const_real
    procedure, private :: multiplication_const_int
    generic            :: operator(*)   => multiplication, multiplication_const_real, multiplication_const_int
    procedure, private :: division
    generic            :: operator(/)   => division
    procedure, private :: add_img, add_cmplx_at, add_real_at, add_cmplx_at_kdiv, add_scalar
    generic            :: add           => add_img, add_cmplx_at, add_real_at, add_cmplx_at_kdiv, add_scalar
    procedure, private :: add_mat2cmat_cmplx, add_mat2cmat_real
    generic            :: add_mat2cmat  => add_mat2cmat_cmplx, add_mat2cmat_real
    procedure          :: add_rmat2mat_workshare
    procedure          :: add_dble_cmat2mat
    procedure, private :: add_workshare_img, add_workshare_weighted
    generic            :: add_workshare => add_workshare_img, add_workshare_weighted
    procedure          :: sum_reduce_mats
    procedure          :: scale_mats
    procedure, private :: subtr_img, subtr_cmplx_at, subtr_cmplx_at_kdiv, subtr_scalar
    generic            :: subtr         => subtr_img, subtr_cmplx_at, subtr_cmplx_at_kdiv, subtr_scalar
    procedure, private :: div_scalar, div_kernel_at, div_real_at, div_img
    generic            :: div           => div_scalar, div_kernel_at, div_real_at, div_img
    procedure, private :: mul_real_at, mul_scalar, mul_img, mul_img_lp, mul_cmplx_at
    generic            :: mul           => mul_real_at, mul_scalar, mul_img, mul_img_lp, mul_cmplx_at
    procedure          :: mul_rmat
    procedure, private :: conjugate
    generic            :: conjg         => conjugate
    procedure          :: mul_rmat_at
    procedure          :: div_rmat_at
    procedure          :: add_cmat_at
    procedure, private :: mul_cmat_at_real, mul_cmat_at_cmplx
    generic            :: mul_cmat_at   => mul_cmat_at_real, mul_cmat_at_cmplx
    procedure, private :: mul_cmat_unmasked, mul_cmat_masked
    generic            :: mul_cmat      => mul_cmat_unmasked, mul_cmat_masked
    procedure, private :: div_cmat_at_real, div_cmat_at_cmplx
    generic            :: div_cmat_at   => div_cmat_at_real, div_cmat_at_cmplx
    procedure          :: add_cmats_to_cmat
    ! FFT, file: simple_image_fft.f90
    procedure          :: fft  => fwd_ft
    procedure          :: ifft => bwd_ft
    procedure          :: fft_noshift
    procedure          :: img2ft
    procedure          :: ft2img
    procedure          :: pad_fft
    procedure          :: norm_noise_fft
    procedure          :: norm_noise_taper_edge_pad_fft
    procedure          :: norm_noise_fft_clip_shift
    procedure          :: norm_noise_fft_clip_shift_ctf_flip
    procedure          :: fft_clip_shift
    procedure          :: fft_clip_shift_ctf_flip
    procedure          :: norm_noise_mask_fft_powspec
    procedure          :: mask_fft
    procedure          :: mask_pad_fft
    procedure          :: ifft_mask_fft
    procedure          :: ifft_mask_pad_fft
    procedure          :: expand_ft
    ! I/O
    procedure, private :: open
    procedure          :: read
    procedure          :: read_raw_mrc
    procedure          :: read_single_mrc_image
    procedure          :: write
    procedure          :: update_header_stats
    procedure          :: write_jpg
    ! ACCESS, file: simple_image_access.f90
    ! Basic shape / metadata
    procedure          :: get_array_shape
    procedure          :: get_ldim, get_box
    procedure          :: get_smpd
    procedure          :: get_nyq
    procedure          :: get_filtsz
    procedure          :: get_shconst
    procedure          :: set_smpd
    ! Getters
    procedure          :: get
    procedure          :: get_rmat
    procedure          :: get_rmat_ptr
    procedure          :: get_rmat_ptr_padded
    procedure          :: get_rmat_sub
    procedure          :: get_rmat_at
    procedure          :: get_cmat
    procedure          :: get_cmat_ptr
    procedure          :: get_cmat_sub
    procedure          :: allocate_cmat
    procedure          :: get_cmat_at
    procedure          :: get_fcomp
    procedure          :: get_fcomp2D
    ! Setters
    procedure, private :: set_real_at, set_img
    generic            :: set      => set_real_at, set_img
    procedure          :: set_rmat
    procedure          :: set_rmat_at
    procedure, private :: set_cmat_3d, set_cmat_scalar, set_cmat_img, set_cmat_2d
    generic            :: set_cmat => set_cmat_3d, set_cmat_scalar, set_cmat_img, set_cmat_2d
    procedure          :: set_cmat_at
    procedure          :: set_fcomp
    procedure          :: set_within
    procedure          :: reset_mats
    ! Slices, sub-images, freq info
    procedure          :: get_slice
    procedure          :: set_slice
    procedure          :: get_subimg
    procedure          :: get_lfny
    procedure          :: get_lhp
    procedure          :: get_lp
    procedure          :: get_spat_freq
    procedure          :: get_find
    ! Flags
    procedure          :: set_ft
    ! Serialization / misc
    procedure, private :: serialize_masked, serialize_thres
    generic            :: serialize => serialize_masked, serialize_thres
    ! CHECKS, file: simple_image_checks.f90
    procedure          :: exists
    procedure          :: is_2d
    procedure          :: is_3d
    procedure          :: even_dims
    procedure          :: square_dims
    procedure, private :: same_dims_img
    generic            :: operator(.eqdims.) => same_dims_img
    procedure          :: same_dims
    procedure          :: same_smpd
    generic            :: operator(.eqsmpd.) => same_smpd
    procedure          :: is_ft
    procedure          :: is_empty
    procedure          :: max_abs_padding
    ! FILTERS/DENOISE, file: simple_image_filt.f90
    procedure          :: bp
    procedure          :: lp_background
    procedure          :: bpgau2D, bpgau3D
    procedure          :: gabor_filter2D
    procedure          :: tophat
    procedure          :: phase_rand
    procedure          :: whiten_noise_power
    procedure          :: real_space_filter
    procedure          :: hannw
    procedure          :: apply_bfac
    procedure, private :: apply_filter_single
    procedure, private :: apply_filter_pair
    generic            :: apply_filter => apply_filter_single, apply_filter_pair
    procedure          :: apply_filter_serial
    procedure          :: NLmean2D, NLmean2D_eo, NLmean3D, NLmean3D_eo
    procedure          :: ICM2D
    procedure          :: GLCM
    procedure          :: bs_smooth
    procedure          :: bartlett_reg_3D
    ! FREQUENCY ANALYSIS, file: simple_image_freq_anal.f90
    procedure          :: acf
    procedure          :: ccf
    procedure          :: ccf_into
    procedure          :: spectrum
    procedure          :: power_spectrum
    procedure          :: guinier_bfac
    procedure          :: guinier
    procedure          :: fsc
    procedure          :: conical_fsc
    procedure          :: fsvar
    procedure          :: get_res
    procedure          :: frc_pspec
    procedure          :: fcomps_below_noise_power_stats
    procedure          :: resmsk
    procedure          :: img2spec
    procedure          :: mic2spec
    procedure          :: dampen_pspec_central_cross
    ! CALCULATORS, file: simple_image_calc.f90
    ! Basic stats / local stats
    procedure          :: get_sum_int
    procedure          :: minmax
    procedure          :: loc_sdev
    procedure          :: avg_loc_sdev
    procedure          :: loc_var, loc_var3D, loc_var_masked
    procedure          :: presence
    procedure          :: rmsd
    procedure          :: snr
    procedure          :: center_edge_snr
    procedure          :: contrast
    procedure, private :: stats_region, stats_mskimg
    generic            :: stats => stats_region, stats_mskimg
    procedure          :: variance
    procedure          :: skew, kurt
    procedure          :: noisesdev
    procedure          :: mean
    procedure          :: contains_nans
    procedure          :: checkimg4nans
    procedure          :: cure
    procedure          :: dead_hot_positions
    procedure          :: add_zero2mask
    ! Gradients / geometry
    procedure          :: calc_gradient
    procedure          :: gradients_magnitude
    procedure          :: gradient
    procedure          :: calc_ice_score
    procedure          :: calc_principal_axes
    procedure          :: calc_3D_shape_descriptors
    ! Physical coords helpers
    procedure          :: loop_lims
    procedure, private :: comp_addr_phys1, comp_addr_phys2, comp_addr_phys3
    generic            :: comp_addr_phys =>  comp_addr_phys1, comp_addr_phys2, comp_addr_phys3
    procedure          :: comp_addr_logi
    !  Correlation / distances
    procedure          :: corr
    procedure          :: corr_shifted
    procedure, private :: real_corr_unmasked, real_corr_masked
    generic            :: real_corr         => real_corr_unmasked, real_corr_masked
    procedure          :: phase_corr
    procedure          :: fcorr_shift, fcorr_shift3D
    procedure          :: prenorm4real_corr_sxx, prenorm4real_corr_sxx_masked, prenorm4real_corr_inplace
    generic            :: prenorm4real_corr => prenorm4real_corr_sxx, prenorm4real_corr_sxx_masked, prenorm4real_corr_inplace
    procedure, private :: real_corr_prenorm_sxx, real_corr_prenorm_sxx_masked, real_corr_prenorm_inplace
    generic            :: real_corr_prenorm => real_corr_prenorm_sxx, real_corr_prenorm_sxx_masked, real_corr_prenorm_inplace
    procedure          :: radial_cc
    procedure          :: sqeuclid
    procedure          :: nu_objective_noise_scale
    procedure          :: nu_objective
    procedure          :: euclid_norm
    procedure          :: weighted_sqsum, masked_sqsum
    procedure          :: weighted_subtr_sqsum, masked_subtr_sqsum
    procedure          :: weighted_subtr_corr, masked_subtr_corr
    procedure          :: frame_ref_phase_correlation

    ! cost / shift
    procedure, private :: oshift_real, oshift_int
    generic            :: oshift => oshift_real, oshift_int
    procedure, private :: gen_argtransf_comp
    ! VISUALIZATION, file: simple_image_vis.f90
    ! print/vis helpers
    procedure          :: print_cmat
    procedure          :: print_rmat
    procedure          :: vis
    procedure          :: before_after
    procedure          :: scale_pspec4viz
    procedure          :: generate_orthogonal_reprojs
    procedure          :: collage
    procedure          :: tile
    ! SEGMENTATION, file: simple_image_seg.f90
    procedure          :: nforeground
    procedure          :: nbackground
    procedure, private :: binarize_thres, binarize_npix, binarize_thres_mask
    generic            :: binarize => binarize_thres, binarize_npix, binarize_thres_mask
    procedure          :: cendist
    procedure          :: distance_transform
    procedure          :: bin_inv
    procedure          :: remove_edge
    procedure          :: zero2one
    procedure          :: one_at_edge
    procedure          :: bin2logical
    procedure          :: logical2bin
    procedure          :: density_inoutside
    procedure          :: calc_bin_thres
    procedure          :: memoize_mask_coords
    procedure          :: memoize_powspec_coords
    procedure          :: mask2D_soft
    procedure          :: mask2D_softavg
    procedure          :: mask2D_hard
    procedure          :: mask3D_soft
    procedure          :: mask3D_softavg
    procedure          :: mask3D_hard
    procedure          :: taper_edges, taper_edges_hann, taper_edges_particle, taper_edges_vol
    ! CTF, file: simple_image_ctf.f90
    procedure          :: apply_ctf_wpad
    procedure          :: apply_ctf
    procedure          :: apply_ctf_wiener
    procedure          :: apply_ctf_wiener_wpad
    procedure          :: gen_fplane4rec
    procedure          :: calc_ice_frac
    procedure          :: ctf_dens_correct
    ! OPERATIONS, file: simple_image_ops.f90
    ! insertions
    procedure          :: insert
    procedure          :: insert_lowres
    procedure          :: insert_lowres_serial
    ! noise
    procedure          :: ran
    procedure          :: gauran
    procedure          :: add_gauran
    procedure          :: salt_n_pepper
    ! background
    procedure          :: estimate_background
    procedure          :: subtr_backgr
    procedure          :: subtr_backgr_ramp
    procedure          :: subtract_background
    procedure          :: upsample_square_background
    procedure          :: upsample_gain
    procedure          :: downsample_gain
    procedure          :: remove_neg
    ! arithmetics
    procedure          :: neg
    procedure          :: div_below
    procedure          :: inv
    ! zeroing
    procedure          :: zero
    procedure          :: zero_and_flag_ft
    procedure          :: zero_and_unflag_ft
    procedure, private :: zero_padding
    procedure          :: zero_background
    procedure          :: zero_below
    procedure          :: zero_edgeavg
    procedure          :: zero_env_background
    procedure          :: zero_neg
    ! gridding correction
    procedure          :: init_gridcorr_mats
    procedure          :: iter_gridcorr
    ! dose weighing
    procedure          :: apply_dose_weighing
    procedure          :: apply_frame_bfactor_weights
    ! POLARIZATION, file: simple_image_polar.f90
    procedure          :: memoize4polarize
    procedure          :: memoize4polarize_oversamp
    procedure          :: polarize
    procedure          :: polarize_oversamp
    ! GEOMETRICAL, file: simple_image_geom.f90
    ! windowing
    procedure          :: window
    procedure          :: window_slim
    procedure          :: add_window
    procedure          :: win2arr
    procedure          :: win2arr_rad
    ! shapes
    procedure          :: corner
    procedure          :: ellipse
    procedure          :: corners
    procedure, private :: gauimg_center, gauimg_offset
    generic            :: gauimg => gauimg_center, gauimg_offset
    procedure          :: gauimg2D
    procedure          :: gauimg3D
    ! pad/clip/crop
    procedure          :: pad
    procedure          :: pad_inplace
    procedure, private :: pad_mirr_into, pad_mirr_inplace
    generic            :: pad_mirr => pad_mirr_into, pad_mirr_inplace
    procedure          :: pad_mats
    procedure          :: clip
    procedure          :: clip_inplace
    procedure          :: read_and_crop
    ! flip/mirror/rotate/shift
    procedure          :: flip
    procedure          :: mirror
    procedure          :: calc_shiftcen, calc_shiftcen_serial
    procedure          :: roavg
    procedure          :: rtsq
    procedure          :: rtsq_serial
    procedure          :: shift_phorig
    procedure          :: shift
    procedure, private :: shift2Dserial_inplace, shift2Dserial_into
    generic            :: shift2Dserial => shift2Dserial_inplace, shift2Dserial_into
    procedure          :: shift2D_demoivre
    procedure          :: masscen
    procedure          :: warp_frames_and_sum
    ! NORMALIZE, file: simple_image_norm.f90
    procedure          :: scale_pixels
    procedure          :: norm
    procedure          :: norm_minmax
    procedure          :: norm4viz
    procedure          :: norm_ext
    procedure          :: norm_noise
    procedure          :: norm_within
    procedure          :: cure_outliers
    procedure          :: inv_gain
    procedure          :: quantize_fwd
    procedure          :: quantize_bwd
end type image

interface

    ! ===== Constructors/lifecycle =====

    module subroutine new( self, ldim, smpd, wthreads, fft_nthreads, fft_measure )
        class(image),      intent(inout)        :: self
        integer,           intent(in)           :: ldim(3)
        real,              intent(in)           :: smpd
        logical,           optional, intent(in) :: wthreads
        integer,           optional, intent(in) :: fft_nthreads
        logical,           optional, intent(in) :: fft_measure
    end subroutine new

    module subroutine set_wthreads( self, wthreads )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: wthreads
    end subroutine set_wthreads

    module subroutine construct_thread_safe_tmp_imgs( self, nthr )
        class(image), intent(in) :: self
        integer,      intent(in) :: nthr
    end subroutine construct_thread_safe_tmp_imgs

    module subroutine kill( self )
        class(image), intent(inout) :: self
    end subroutine kill

    module subroutine kill_thread_safe_tmp_imgs( self )
        class(image), intent(in) :: self
    end subroutine kill_thread_safe_tmp_imgs

    module subroutine copy( self, self_in )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self_in
    end subroutine copy

    module subroutine copy_fast( self, self_in )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self_in
    end subroutine copy_fast

    module subroutine disc_img( self, ldim, smpd, radius, npix )
        class(image),      intent(inout)           :: self
        integer,           intent(in)              :: ldim(3)
        real,              intent(in)              :: smpd, radius
        integer,           optional, intent(inout) :: npix
    end subroutine disc_img

    module subroutine disc_lmsk( self, ldim, smpd, radius, lmsk, npix )
        class(image),         intent(inout)              :: self
        integer,              intent(in)                 :: ldim(3)
        real,                 intent(in)                 :: smpd, radius
        logical,              allocatable, intent(out)   :: lmsk(:,:,:)
        integer,              optional,    intent(inout) :: npix
    end subroutine disc_lmsk

    module subroutine ring( self, ldim, smpd, outer_radius, inner_radius, npix )
        class(image),      intent(inout)           :: self
        integer,           intent(in)              :: ldim(3)
        real,              intent(in)              :: smpd, outer_radius, inner_radius
        integer,           optional, intent(inout) :: npix
    end subroutine ring

    module subroutine soft_ring( self, ldim, smpd, radius )
        class(image),      intent(inout) :: self
        integer,           intent(in)    :: ldim(3)
        real,              intent(in)    :: smpd
        real,              intent(in)    :: radius ! in pixels
    end subroutine soft_ring

    module subroutine disc_sideview( self, ldim, smpd, radius )
        class(image),      intent(inout) :: self
        integer,           intent(in)    :: ldim(3)
        real,              intent(in)    :: smpd
        real,              intent(in)    :: radius ! in pixels
    end subroutine disc_sideview

    module subroutine cylinder( self, ldim, smpd, height, radius )
        class(image),      intent(inout) :: self
        integer,           intent(in)    :: ldim(3)
        real,              intent(in)    :: smpd, height, radius
    end subroutine cylinder

    ! ===== Arithmetic procedure interfaces =====

    !--- assignment(=) ---!
    module subroutine assign( selfout, selfin )
        class(image), intent(inout) :: selfout
        class(image), intent(in)    :: selfin
    end subroutine assign

    module subroutine assign_r2img( self, realin )
        class(image), intent(inout) :: self
        real,         intent(in)    :: realin
    end subroutine assign_r2img

    module subroutine assign_c2img( self, compin )
        class(image), intent(inout) :: self
        complex,      intent(in)    :: compin
    end subroutine assign_c2img

    !--- operator(-) ---!
    module function subtraction( self_from, self_to ) result( self )
        class(image), intent(in) :: self_from, self_to
        type(image) :: self
    end function subtraction

    !--- operator(+) ---!
    module function addition( self1, self2 ) result( self )
        class(image), intent(in) :: self1, self2
        type(image) :: self
    end function addition

    module function addition_const_real( self1, rconst ) result( self )
        class(image), intent(in) :: self1
        real,         intent(in) :: rconst
        type(image) :: self
    end function addition_const_real

    !--- operator(*) ---!
    module function multiplication( self1, self2 ) result( self )
        class(image), intent(in) :: self1, self2
        type(image) :: self
    end function multiplication

    module function multiplication_const_real( self1, rconst ) result( self )
        class(image), intent(in) :: self1
        real,         intent(in) :: rconst
        type(image) :: self
    end function multiplication_const_real

    module function multiplication_const_int( self1, iconst ) result( self )
        class(image), intent(in) :: self1
        integer,      intent(in) :: iconst
        type(image) :: self
    end function multiplication_const_int

    !--- operator(/) ---!
    module function division( self1, self2 ) result( self )
        class(image), intent(in) :: self1, self2
        type(image) :: self
    end function division

    !--- add_* family (adapt args to your real code) ---!
    module subroutine add_img( self, self_to_add, w )
        class(image),   intent(inout)        :: self
        class(image),   intent(in)           :: self_to_add
        real,           optional, intent(in) :: w
    end subroutine add_img

    module subroutine add_cmplx_at( self, logi, comp, phys_in, phys_out )
        class(image),      intent(inout)         :: self
        integer,           intent(in)            :: logi(3)
        complex,           intent(in)            :: comp
        integer,           optional, intent(in)  :: phys_in(3)
        integer,           optional, intent(out) :: phys_out(3)
    end subroutine add_cmplx_at

    module subroutine add_real_at( self, rval, i, j, k )
        class(image), intent(inout) :: self
        real,         intent(in)    :: rval
        integer,      intent(in)    :: i, j, k
    end subroutine add_real_at

    module subroutine add_cmplx_at_kdiv( self, logi, comp, w, k )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: logi(3)
        complex,      intent(in)    :: comp
        real,         intent(in)    :: w, k(:,:,:)
    end subroutine add_cmplx_at_kdiv

    module subroutine add_scalar( self, c )
        class(image), intent(inout) :: self
        real,         intent(in)    :: c
    end subroutine add_scalar

    module subroutine add_mat2cmat_cmplx( self, M, w )
        class(image),                  intent(inout) :: self
        complex(kind=c_float_complex), intent(in)    :: M(:,:)
        real,                          intent(in)    :: w
    end subroutine add_mat2cmat_cmplx

    module subroutine add_mat2cmat_real( self, M, w )
        class(image),               intent(inout) :: self
        real(kind=c_float_complex), intent(in)    :: M(:,:)
        real,                       intent(in)    :: w
    end subroutine add_mat2cmat_real

    module subroutine add_rmat2mat_workshare( self, M )
        class(image), intent(in)    :: self
        real,         intent(inout) :: M(1:self%ldim(1),1:self%ldim(2))
    end subroutine add_rmat2mat_workshare

    module subroutine add_dble_cmat2mat( self, M )
        class(image), intent(in)    :: self
        complex(dp),  intent(inout) :: M(self%array_shape(1),self%array_shape(2),self%array_shape(3))
    end subroutine add_dble_cmat2mat

    module subroutine add_workshare_img( self, self_to_add )
        class(image),   intent(inout) :: self
        class(image),   intent(in)    :: self_to_add
    end subroutine add_workshare_img

    module subroutine add_workshare_weighted( self, self_to_add, w )
        class(image),   intent(inout) :: self
        class(image),   intent(in)    :: self_to_add
        real,           intent(in)    :: w
    end subroutine add_workshare_weighted

    module subroutine sum_reduce_mats( self, self1, rho, rho1 )
        class(image),       intent(inout) :: self
        class(image),       intent(in)    :: self1
        real(kind=c_float), intent(inout) :: rho(self%array_shape(1),self%array_shape(2),self%array_shape(3))
        real(kind=c_float), intent(in)    :: rho1(self%array_shape(1),self%array_shape(2),self%array_shape(3))
    end subroutine sum_reduce_mats

    module subroutine scale_mats( self, rho, w )
        class(image),       intent(inout) :: self
        real(kind=c_float), intent(inout) :: rho(self%array_shape(1),self%array_shape(2),self%array_shape(3))
        real,               intent(in)    :: w
    end subroutine scale_mats

    !--- subtr_* ---!
    module subroutine subtr_img( self, self_to_subtr, w )
        class(image),   intent(inout)        :: self
        class(image),   intent(in)           :: self_to_subtr
        real,           optional, intent(in) :: w
    end subroutine subtr_img

    module subroutine subtr_cmplx_at( self, logi, comp, phys_in, phys_out )
        class(image),      intent(inout)         :: self
        integer,           intent(in)            :: logi(3)
        complex,           intent(in)            :: comp
        integer,           optional, intent(out) :: phys_in(3)
        integer,           optional, intent(out) :: phys_out(3)
    end subroutine subtr_cmplx_at

    module subroutine subtr_cmplx_at_kdiv( self, logi, comp, w, k )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: logi(3)
        complex,      intent(in)    :: comp
        real,         intent(in)    :: w, k(:,:,:)
    end subroutine subtr_cmplx_at_kdiv

    module subroutine subtr_scalar( self, c )
        class(image), intent(inout) :: self
        real,         intent(in)    :: c
    end subroutine subtr_scalar

    !--- div_* ---!
    module subroutine div_scalar( self, c )
        class(image), intent(inout) :: self
        real,         intent(in)    :: c
    end subroutine div_scalar

    module subroutine div_kernel_at( self, logi, k )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: logi(3)
        real,         intent(in)    :: k(:,:,:)
    end subroutine div_kernel_at

    module subroutine div_real_at( self, logi, k, phys_in )
        class(image),      intent(inout)        :: self
        integer,           intent(in)           :: logi(3)
        real,              intent(in)           :: k
        integer,           optional, intent(in) :: phys_in(3)
    end subroutine div_real_at

    module subroutine div_img( self, self2div )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self2div
    end subroutine div_img

    !--- mul_* ---!
    module subroutine mul_real_at( self, logi, rc, phys_in, phys_out )
        class(image),      intent(inout)         :: self
        integer,           intent(in)            :: logi(3)
        real,              intent(in)            :: rc
        integer,           optional, intent(in)  :: phys_in(3)
        integer,           optional, intent(out) :: phys_out(3)
    end subroutine mul_real_at

    module subroutine mul_scalar( self, rc )
        class(image), intent(inout) :: self
        real,         intent(in)    :: rc
    end subroutine mul_scalar

    module subroutine mul_img( self, self2mul )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self2mul
    end subroutine mul_img

    module subroutine mul_img_lp( self, self2mul, lp )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self2mul
        real,         intent(in)    :: lp
    end subroutine mul_img_lp

    module subroutine mul_cmplx_at( self, logi, c)
        class(image), intent(inout) :: self
        integer,      intent(in)    :: logi(3)
        complex,      intent(in)    :: c
    end subroutine mul_cmplx_at

    module pure subroutine mul_rmat( self, rmat )
        class(image), intent(in)    :: self
        real,         intent(inout) :: rmat(:,:,:)
    end subroutine mul_rmat

    module subroutine conjugate( self )
        class(image), intent(inout) :: self
        type(image) :: self_out
    end subroutine conjugate

    !--- index-based per-element ops ---!

    module elemental pure subroutine mul_rmat_at( self,i, j, k, rval )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: i,j,k
        real,         intent(in)    :: rval
    end subroutine mul_rmat_at

    module subroutine div_rmat_at( self, i, j, k, rval )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: i,j,k
        real,         intent(in)    :: rval
    end subroutine div_rmat_at

    module pure subroutine add_cmat_at( self, h, k, l, comp)
        class(image), intent(inout) :: self
        integer,      intent(in)    :: h,k,l
        complex,      intent(in)    :: comp
    end subroutine add_cmat_at

    module pure subroutine mul_cmat_at_real( self, h,k,l,rval )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: h,k,l
        real,         intent(in)    :: rval
    end subroutine mul_cmat_at_real

    module pure subroutine mul_cmat_at_cmplx( self, h,k,l, cval )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: h,k,l
        complex,      intent(in)    :: cval
    end subroutine mul_cmat_at_cmplx

    module subroutine mul_cmat_unmasked( self, rmat )
        class(image), intent(inout) :: self
        real,         intent(in)    :: rmat(self%array_shape(1),self%array_shape(2),self%array_shape(3))
    end subroutine mul_cmat_unmasked

    module subroutine mul_cmat_masked( self, rmat, resmsk )
        class(image), intent(inout) :: self
        real,         intent(in)    :: rmat(self%array_shape(1),self%array_shape(2),self%array_shape(3))
        logical,      intent(in)    :: resmsk(self%array_shape(1),self%array_shape(2),self%array_shape(3))
    end subroutine mul_cmat_masked

    module pure subroutine div_cmat_at_real( self,h,k,l, rval)
        class(image), intent(inout) :: self
        integer,      intent(in)    :: h,k,l
        real,         intent(in)    :: rval
    end subroutine div_cmat_at_real

    module pure subroutine div_cmat_at_cmplx( self,h,k,l, cval)
        class(image), intent(inout) :: self
        integer,      intent(in)    :: h,k,l
        complex,      intent(in)    :: cval
    end subroutine div_cmat_at_cmplx

    module subroutine add_cmats_to_cmat( self1 , self2 , self3, self4, cmat_sums )
        class(image),                  intent(in)    :: self1, self2,self3,self4
        complex(kind=c_float_complex), intent(inout) :: cmat_sums(self1%array_shape(1),&
                                            &self1%array_shape(2),self1%array_shape(3),4)
    end subroutine add_cmats_to_cmat


    ! ===== FFT procedure interfaces =====
    
    module subroutine fwd_ft(self)
        class(image), intent(inout) :: self
    end subroutine fwd_ft

    module subroutine bwd_ft( self )
        class(image), intent(inout) :: self
    end subroutine bwd_ft

    module subroutine fft_noshift( self )
        class(image), intent(inout) :: self
    end subroutine fft_noshift

    module subroutine img2ft( self, img )
        class(image), intent(inout) :: self
        class(image), intent(inout) :: img
    end subroutine img2ft

    module subroutine ft2img( self, which, img )
        class(image),     intent(inout) :: self
        character(len=*), intent(in)    :: which
        class(image),     intent(inout) :: img
    end subroutine ft2img

    module subroutine pad_fft( self, self_out )
        class(image), intent(in)    :: self
        class(image), intent(inout) :: self_out
    end subroutine pad_fft

    module subroutine norm_noise_fft( self, lmsk )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: lmsk(self%ldim(1),self%ldim(2),self%ldim(3))
    end subroutine norm_noise_fft

    module subroutine norm_noise_taper_edge_pad_fft(self, lmsk, self_out, renorm)
        class(image),      intent(inout)        :: self
        logical,           intent(in)           :: lmsk(self%ldim(1), self%ldim(2), self%ldim(3))
        class(image),      intent(inout)        :: self_out
        logical,           optional, intent(in) :: renorm
    end subroutine norm_noise_taper_edge_pad_fft

    module subroutine norm_noise_fft_clip_shift_ctf_flip( self, lmsk, self_out, shvec, tfun, ctfparms )
        class(image),    intent(inout) :: self
        logical,         intent(in)    :: lmsk(self%ldim(1),self%ldim(2),self%ldim(3))
        class(image),    intent(inout) :: self_out
        real,            intent(in)    :: shvec(2)
        class(ctf),      intent(inout) :: tfun     !< CTF object
        type(ctfparams), intent(in)    :: ctfparms !< CTF parameters
    end subroutine norm_noise_fft_clip_shift_ctf_flip

    module subroutine norm_noise_fft_clip_shift( self, lmsk, self_out, shvec )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: lmsk(self%ldim(1),self%ldim(2),self%ldim(3))
        class(image), intent(inout) :: self_out
        real,         intent(in)    :: shvec(2)
    end subroutine norm_noise_fft_clip_shift

    module subroutine fft_clip_shift( self, self_out, shvec )
        class(image), intent(inout) :: self
        class(image), intent(inout) :: self_out
        real,         intent(in)    :: shvec(2)
    end subroutine fft_clip_shift

    module subroutine fft_clip_shift_ctf_flip( self, self_out, shvec, tfun, ctfparms )
        class(image),    intent(inout) :: self
        class(image),    intent(inout) :: self_out
        real,            intent(in)    :: shvec(2)
        class(ctf),      intent(inout) :: tfun     !< CTF object
        type(ctfparams), intent(in)    :: ctfparms !< CTF parameters
    end subroutine fft_clip_shift_ctf_flip

    module subroutine norm_noise_mask_fft_powspec( self, lmsk, mskrad, spec )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: lmsk(self%ldim(1), self%ldim(2), self%ldim(3))
        real,         intent(in)    :: mskrad
        real,         intent(inout) :: spec(fdim(self%ldim(1)) - 1)
    end subroutine norm_noise_mask_fft_powspec

    module subroutine mask_fft( self, mskrad )
        class(image), intent(inout) :: self
        real,         intent(in)    :: mskrad
    end subroutine mask_fft

    module subroutine mask_pad_fft( self, mskrad, self_out )
        class(image), intent(inout) :: self
        real,         intent(in)    :: mskrad
        class(image), intent(inout) :: self_out
    end subroutine mask_pad_fft

    module subroutine ifft_mask_fft( self, mskrad )
        class(image), intent(inout) :: self
        real,         intent(in)    :: mskrad
    end subroutine ifft_mask_fft

    module subroutine ifft_mask_pad_fft( self, mskrad, self_out )
        class(image), intent(inout) :: self
        real,         intent(in)    :: mskrad
        class(image), intent(inout) :: self_out
    end subroutine ifft_mask_pad_fft

    module function expand_ft( self ) result( fplane )
        class(image), intent(in) :: self
        complex, allocatable :: fplane(:,:)
    end function expand_ft

    ! ===== I/O procedure interfaces =====

    module subroutine open( self, fname, ioimg, formatchar, readhead, rwaction )
        class(image),               intent(inout)        :: self
        class(string),              intent(in)           :: fname
        class(imgfile),             intent(inout)        :: ioimg
        character(len=1),           optional, intent(in) :: formatchar
        logical,                    optional, intent(in) :: readhead
        character(len=*),           optional, intent(in) :: rwaction
    end subroutine open

    module subroutine read( self, fname, i, readhead )
        class(image),               intent(inout)        :: self
        class(string),              intent(in)           :: fname
        integer,                    optional, intent(in) :: i
        logical,                    optional, intent(in) :: readhead
    end subroutine read

    module subroutine read_raw_mrc( self, ioimg )
        class(image),   intent(inout) :: self
        class(imgfile), intent(inout) :: ioimg
    end subroutine read_raw_mrc

    module subroutine read_single_mrc_image( self, ioimg, index )
        class(image),   intent(inout) :: self
        class(imgfile), intent(inout) :: ioimg
        integer,        intent(in)    :: index
    end subroutine read_single_mrc_image

    module subroutine write( self, fname, i, del_if_exists, wfloat16 )
        class(image),      intent(inout)        :: self
        class(string),     intent(in)           :: fname
        integer,           optional, intent(in) :: i
        logical,           optional, intent(in) :: del_if_exists
        logical,           optional, intent(in) :: wfloat16
    end subroutine write

    module subroutine update_header_stats( self, fname, stats)
        class(image),  intent(inout) :: self
        class(string), intent(in)    :: fname
        real,          intent(in)    :: stats(4) ! stats to update: min, max, mean, rms
    end subroutine update_header_stats

    module subroutine write_jpg( self, fname, quality, colorspec, norm )
        use simple_jpg, only: jpg_img
        class(image),               intent(inout)        :: self
        class(string),              intent(in)           :: fname
        integer,                    optional, intent(in) :: quality, colorspec
        logical,                    optional, intent(in) :: norm
    end subroutine write_jpg

    ! ===== access procedure interfaces =====

    !--- Basic shape / metadata ---!

    module pure function get_array_shape( self ) result( shape)
        class(image), intent(in) :: self
        integer :: shape(3)
    end function get_array_shape

    module pure function get_ldim( self ) result( ldim )
        class(image), intent(in) :: self
        integer :: ldim(3)
    end function get_ldim

    module pure integer function get_box( self )
        class(image), intent(in) :: self
    end function get_box

    module pure function get_smpd( self ) result( smpd )
        class(image), intent(in) :: self
        real :: smpd
    end function get_smpd

    module pure function get_nyq( self ) result( nyq )
        class(image), intent(in) :: self
        integer :: nyq
    end function get_nyq

    module pure function get_filtsz( self ) result( n )
        class(image), intent(in) :: self
        integer :: n
    end function get_filtsz

    module pure function get_shconst( self ) result( shconst )
        class(image), intent(in) :: self
        real :: shconst(3)
    end function get_shconst

    module subroutine set_smpd( self, smpd )
        class(image), intent(inout) :: self
        real,         intent(in)    :: smpd
    end subroutine set_smpd

    !--- Getters ---!

    module pure function get( self, logi ) result( val )
        class(image), intent(in) :: self
        integer,      intent(in) :: logi(3)
        real :: val
    end function get

    module pure function get_rmat( self ) result( rmat )
        class(image), intent(in) :: self
        real, allocatable :: rmat(:,:,:)
    end function get_rmat

    module subroutine get_rmat_ptr( self, rmat_ptr )
        class(image),       target,        intent(in) :: self
        real(kind=c_float), pointer, intent(out)      :: rmat_ptr(:,:,:)
    end subroutine get_rmat_ptr

    module subroutine get_rmat_ptr_padded( self, rmat_ptr )
        class(image),       target,        intent(in) :: self
        real(kind=c_float), pointer, intent(out)      :: rmat_ptr(:,:,:)
    end subroutine get_rmat_ptr_padded

    module pure subroutine get_rmat_sub( self, rmat )
        class(image), intent(in)  :: self
        real,         intent(out) :: rmat(self%ldim(1),self%ldim(2),self%ldim(3))
    end subroutine get_rmat_sub

    module pure function get_rmat_at( self, i,j,k ) result( val )
        class(image), intent(in)  :: self
        integer,      intent(in)  :: i,j,k
        real :: val
    end function get_rmat_at

    module pure function get_cmat( self ) result( cmat )
        class(image), intent(in) :: self
        complex, allocatable :: cmat(:,:,:)
    end function get_cmat

    module subroutine get_cmat_ptr( self, cmat_ptr )
        class(image),                  target,                   intent(in) :: self
        complex(kind=c_float_complex), pointer, intent(out)                 :: cmat_ptr(:,:,:)
    end subroutine get_cmat_ptr

    module pure subroutine get_cmat_sub( self, cmat )
        class(image), intent(in)  :: self
        complex,      intent(out) :: cmat(self%array_shape(1),self%array_shape(2),self%array_shape(3))
    end subroutine get_cmat_sub

    module function allocate_cmat( self ) result( cmat )
        class(image), intent(in)  :: self
        complex,      allocatable :: cmat(:,:,:)
    end function allocate_cmat

    module pure function get_cmat_at( self, h,k,l ) result( comp )
        class(image), intent(in) :: self
        integer,      intent(in) :: h,k,l
        complex :: comp
    end function get_cmat_at

    module pure function get_fcomp( self, logi, phys ) result( comp )
        class(image), intent(in)  :: self
        integer,      intent(in)  :: logi(3), phys(3)
        complex :: comp
    end function get_fcomp

    module elemental complex function get_fcomp2D(self, h, k)
        class(image), intent(in) :: self
        integer,      intent(in) :: h,k
    end function get_fcomp2D

    !--- Setters ---!

    module subroutine set_real_at( self, logi, val )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: logi(3)
        real,         intent(in)    :: val
    end subroutine set_real_at

    module subroutine set_img( self, self2set )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self2set
    end subroutine set_img

    module subroutine set_rmat( self, rmat, ft )
        class(image), intent(inout) :: self
        real,         intent(in)    :: rmat(:,:,:)
        logical,      intent(in)    :: ft
    end subroutine set_rmat

    module pure subroutine set_rmat_at( self, i,j,k, val )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: i,j,k
        real,         intent(in)    :: val
    end subroutine set_rmat_at

    module subroutine set_cmat( self, cmat )
        class(image), intent(inout) :: self
        complex,      intent(in)    :: cmat(:,:,:)
    end subroutine set_cmat

    module pure subroutine set_cmat_3d( self, cmat )
        class(image), intent(inout) :: self
        complex,      intent(in)    :: cmat(self%array_shape(1),self%array_shape(2),self%array_shape(3))
    end subroutine set_cmat_3d

    module pure subroutine set_cmat_scalar( self, cval )
        class(image), intent(inout) :: self
        complex,      intent(in)    :: cval
    end subroutine set_cmat_scalar

    module pure subroutine set_cmat_img( self, self2copy )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self2copy
    end subroutine set_cmat_img

    module pure subroutine set_cmat_2d( self, cmat )
        class(image), intent(inout) :: self
        complex,      intent(in)    :: cmat(self%array_shape(1),self%array_shape(2))
    end subroutine set_cmat_2d

    module pure subroutine set_cmat_at( self, h, k, l, comp)
        class(image), intent(inout) :: self
        integer,      intent(in)    :: h,k,l
        complex,      intent(in)    :: comp
    end subroutine set_cmat_at

    module subroutine set_fcomp( self, logi, phys, comp )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: logi(3), phys(3)
        complex,      intent(in)    :: comp
    end subroutine set_fcomp

    module subroutine set_within( self, xyz, radius, val )
        class(image), intent(inout) :: self
        real,         intent(in)    :: xyz(3), radius, val
    end subroutine set_within

    module subroutine reset_mats( self, rho )
        class(image),       intent(inout) :: self
        real(kind=c_float), intent(inout) :: rho(self%array_shape(1),self%array_shape(2),self%array_shape(3))
    end subroutine reset_mats

    !--- Slices, sub-images, freq info ---!

    module subroutine get_slice( self3D, slice, self2D )
        class(image), intent(in)    :: self3D
        integer,      intent(in)    :: slice
        class(image), intent(inout) :: self2D
    end subroutine get_slice

    module subroutine set_slice( self3D, slice, self2D )
        class(image), intent(in)    :: self2D
        integer,      intent(in)    :: slice
        class(image), intent(inout) :: self3D
    end subroutine set_slice

    module subroutine get_subimg(self, binning, xoffset, yoffset, img)
        class(image), intent(in)  :: self
        integer,      intent(in)  :: binning, xoffset, yoffset
        class(image), intent(out) :: img
    end subroutine get_subimg

    module pure function get_lfny( self, which ) result( fnyl )
        class(image), intent(in) :: self
        integer,      intent(in) :: which
        integer :: fnyl
    end function get_lfny

    module pure function get_lhp( self, which ) result( hpl )
        class(image), intent(in) :: self
        integer,      intent(in) :: which
        integer :: hpl
    end function get_lhp

    module pure function get_lp( self, ind ) result( lp )
        class(image), intent(in) :: self
        integer,      intent(in) :: ind
        real                     :: lp
    end function get_lp

    module pure function get_spat_freq( self, ind ) result( spat_freq )
        class(image), intent(in) :: self
        integer,      intent(in) :: ind
        real                     :: spat_freq
    end function get_spat_freq

    module pure function get_find( self, res ) result( ind )
        class(image), intent(in) :: self
        real,         intent(in) :: res
        integer :: ind
    end function get_find

    !--- Flags ---!

    module subroutine set_ft( self, is )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: is
    end subroutine set_ft

    !--- Serialization / misc ---!

    module function serialize_masked( self, l_msk )result( pcavec )
        class(image), intent(in) :: self
        logical,      intent(in) :: l_msk(self%ldim(1),self%ldim(2),self%ldim(3))
        real, allocatable :: pcavec(:)
    end function serialize_masked

    module function serialize_thres( self, thres ) result( vec )
        class(image), intent(in) :: self
        real,         intent(in) :: thres
        real, allocatable :: vec(:)
    end function serialize_thres

    ! ===== check procedure interfaces =====

    module pure function exists( self ) result( is )
        class(image), intent(in) :: self
        logical :: is
    end function exists

    module pure logical function is_2d(self)
        class(image), intent(in)  ::  self
    end function is_2d

    module pure logical function is_3d(self)
        class(image), intent(in)  ::  self
    end function is_3d

    module pure function even_dims( self ) result( yep )
        class(image), intent(in) :: self
        logical :: yep, test(2)
    end function even_dims

    module pure function square_dims( self ) result( yep )
        class(image), intent(in) :: self
        logical :: yep
    end function square_dims

    module pure logical function same_dims_img( self1, self2 )
        class(image), intent(in) :: self1, self2
    end function same_dims_img

    module pure logical function same_dims( self, ldim )
        class(image), intent(in) :: self
        integer,      intent(in) :: ldim(3) !< dimensions
    end function same_dims

    module logical pure function same_smpd( self1, self2 )
        class(image), intent(in) :: self1, self2
    end function same_smpd

    module pure function is_ft( self ) result( is )
        class(image), intent(in) :: self
        logical :: is
    end function is_ft

    module function is_empty( self ) result( is )
        class(image), intent(in) :: self
        real    :: minmax(2)
        logical :: is
    end function is_empty

    module pure function max_abs_padding( self ) result( val )
        class(image), intent(in) :: self
        real :: val
    end function max_abs_padding

    ! ===== filter procedure interfaces =====

    module subroutine bp( self, hplim, lplim, width )
        class(image), intent(inout)        :: self
        real,         intent(in)           :: hplim, lplim
        real,         intent(in), optional :: width
    end subroutine bp

    module subroutine lp_background( self, mskvol, lp )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: mskvol
        real,         intent(in)    :: lp
    end subroutine lp_background

    module subroutine bpgau2D( self, hp, lp )
        class(image), intent(inout) :: self
        real,         intent(in)    :: hp, lp
    end subroutine bpgau2D

    module subroutine bpgau3D( self, hp, lp )
        class(image), intent(inout) :: self
        real,         intent(in)    :: hp, lp
    end subroutine bpgau3D

    module subroutine gabor_filter2D( self, freqs, angstep, img_out )
        class(image),   intent(inout) :: self
        real,           intent(in)    :: freqs(:), angstep
        class(image),   intent(inout) :: img_out
    end subroutine gabor_filter2D

    module subroutine tophat( self, shell, halfwidth )
        class(image),   intent(inout)        :: self
        integer,        intent(in)           :: shell
        real,           optional, intent(in) :: halfwidth
    end subroutine tophat

    module subroutine phase_rand( self, lp, phase_key )
        class(image),           intent(inout) :: self
        real,                   intent(in)    :: lp
        type(rnd_key), optional, intent(in)   :: phase_key
    end subroutine phase_rand

    module subroutine whiten_noise_power( self_even, self_odd, is_ptcl )
        class(image), intent(inout) :: self_even, self_odd
        logical,      intent(in)    :: is_ptcl
    end subroutine whiten_noise_power

    module subroutine real_space_filter( self, winsz, which )
        class(image),     intent(inout) :: self
        integer,          intent(in)    :: winsz
        character(len=*), intent(in)    :: which
    end subroutine real_space_filter

    module function hannw( self, oshoot_in ) result( w )
        class(image), intent(inout)        :: self
        real,         intent(in), optional :: oshoot_in
        real, allocatable           :: w(:)
    end function hannw

    module subroutine apply_bfac( self, b )
        class(image), intent(inout) :: self
        real,         intent(in)    :: b
    end subroutine apply_bfac

    module subroutine apply_filter_single( self, filter )
        class(image), intent(inout) :: self
        real,         intent(in)    :: filter(:)
    end subroutine apply_filter_single

    module subroutine apply_filter_pair( self, self2, filter )
        class(image), intent(inout) :: self, self2
        real,         intent(in)    :: filter(:)
    end subroutine apply_filter_pair

    module subroutine apply_filter_serial( self, filter )
        class(image), intent(inout) :: self
        real,         intent(in)    :: filter(:)
    end subroutine apply_filter_serial

    module subroutine NLmean2D( self, msk, sdev_noise, patch_size, search_radius, gaussian_patch )
        class(image),   intent(inout)        :: self
        real,           optional, intent(in) :: msk
        real,           optional, intent(in) :: sdev_noise
        integer,        optional, intent(in) :: patch_size, search_radius
        logical,        optional, intent(in) :: gaussian_patch
    end subroutine NLmean2D

    module subroutine NLmean2D_eo( even, odd, avg )
        class(image), intent(inout) :: even, odd, avg
    end subroutine NLmean2D_eo

    module subroutine NLmean3D( self, msk, sdev_noise )
        class(image),   intent(inout)        :: self
        real,           optional, intent(in) :: msk
        real,           optional, intent(in) :: sdev_noise
    end subroutine NLmean3D

    module subroutine NLmean3D_eo( even, odd, avg )
        class(image), intent(inout) :: even, odd, avg
    end subroutine NLmean3D_eo

    module subroutine ICM2D( self, lambda, verbose )
        class(image),      intent(inout)        :: self
        real,              intent(in)           :: lambda
        logical,           optional, intent(in) :: verbose
    end subroutine ICM2D

    module subroutine GLCM( self, nquanta, pmat )
        class(image), intent(in)    :: self
        integer,      intent(in)    :: nquanta
        real,         intent(inout) :: pmat(nquanta,nquanta)
    end subroutine GLCM

    module subroutine bs_smooth( self, self_b, self_r, lambda )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self_b, self_r
        real,         intent(in)    :: lambda
    end subroutine bs_smooth

    module subroutine bartlett_reg_3D( self, radius )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: radius
    end subroutine bartlett_reg_3D

    ! ===== frequency analysis procedure interfaces =====

    module subroutine acf( self )
        class(image), intent(inout) :: self
    end subroutine acf

    module function ccf( self1, self2 ) result( cc )
        class(image), intent(inout) :: self1, self2
        type(image) :: cc
    end function ccf

    module subroutine ccf_into(self1, self2, cc)
        class(image), intent(inout) :: self1, self2, cc
    end subroutine ccf_into

    module subroutine spectrum( self, which, spec, norm )
        class(image),      intent(inout)              :: self
        character(len=*),  intent(in)                 :: which
        real,              allocatable, intent(inout) :: spec(:)
        logical,           optional, intent(in)       :: norm
    end subroutine spectrum

    module subroutine power_spectrum( self, spec )
        class(image), intent(in)    :: self
        real,         intent(inout) :: spec(fdim(self%ldim(1)) - 1)
    end subroutine power_spectrum

    module function guinier_bfac( self, hp, lp ) result( bfac )
        class(image), intent(inout) :: self
        real,         intent(in)    :: hp, lp
        real :: bfac
    end function guinier_bfac

    module function guinier( self, verbose ) result( plot )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: verbose
        real, allocatable :: plot(:,:)
    end function guinier

    module subroutine fsc( self1, self2, corrs )
        class(image), intent(in)  :: self1, self2
        real,         intent(out) :: corrs(fdim(self1%ldim(1))-1)
    end subroutine fsc

    module subroutine conical_fsc( self1, self2, dirs, cone_half_angle_deg, min_count, corrs, counts )
        class(image), intent(in)  :: self1, self2
        real,         intent(in)  :: dirs(:,:)
        real,         intent(in)  :: cone_half_angle_deg
        integer,      intent(in)  :: min_count
        real,         intent(out) :: corrs(:,:)
        integer,      intent(out) :: counts(:,:)
    end subroutine conical_fsc

    module subroutine fsvar( self, sz, vars )
        class(image), intent(in)  :: self
        integer,      intent(in)  :: sz
        real,         intent(out) :: vars(sz)
    end subroutine fsvar

    module function get_res( self ) result( res )
        class(image), intent(in) :: self
        real, allocatable        :: res(:)
    end function get_res

    module subroutine frc_pspec( self1, self2, corrs )
        class(image), intent(inout) :: self1, self2
        real,         intent(out)   :: corrs(fdim(self1%ldim(1))-1)
    end subroutine frc_pspec

    module subroutine fcomps_below_noise_power_stats( self, noise_vol )
        class(image), intent(inout) :: self, noise_vol
    end subroutine fcomps_below_noise_power_stats

    module subroutine resmsk( self, hplim, lplim )
        class(image), intent(inout) :: self
        real,         intent(in)    :: hplim, lplim
    end subroutine resmsk

    module subroutine img2spec( self, speckind, lp_backgr_subtr, img_out, postproc )
        class(image),      intent(inout)        :: self
        character(len=*),  intent(in)           :: speckind
        real,              intent(in)           :: lp_backgr_subtr
        type(image),       intent(inout)        :: img_out
        logical,           optional, intent(in) :: postproc
    end subroutine img2spec

    module subroutine mic2spec( self, box, speckind, lp_backgr_subtr, img_out, postproc )
        class(image),      intent(inout)        :: self
        integer,           intent(in)           :: box
        character(len=*),  intent(in)           :: speckind
        real,              intent(in)           :: lp_backgr_subtr
        type(image),       intent(inout)        :: img_out
        logical,           optional, intent(in) :: postproc
    end subroutine mic2spec

    module subroutine dampen_pspec_central_cross( self )
        class(image), intent(inout) :: self
    end subroutine dampen_pspec_central_cross

    ! ===== calculator procedure interfaces =====

    !--- Basic stats / local stats ---!

    module function get_sum_int(self) result(sum_int)
        class(image), intent(in) :: self
        real :: sum_int
    end function get_sum_int

    module function minmax( self, radius )result( mm )
        class(image),   intent(in)           :: self
        real,           optional, intent(in) :: radius
        real    :: mm(2)
    end function minmax

    module subroutine loc_sdev( self, winsz, sdevimg, asdev )
        class(image),   intent(in)              :: self
        integer,        intent(in)              :: winsz
        class(image),   intent(inout)           :: sdevimg
        real,           optional, intent(inout) :: asdev
    end subroutine loc_sdev

    module function avg_loc_sdev( self, winsz ) result( asdev )
        class(image), intent(in) :: self
        integer,      intent(in) :: winsz
        real :: asdev
    end function avg_loc_sdev

    module subroutine loc_var( self, varimg, avar )
        class(image),   intent(in)              :: self
        class(image),   intent(inout)           :: varimg
        real,           optional, intent(inout) :: avar
    end subroutine loc_var

    module subroutine loc_var3D( self, varimg, avar )
        class(image),   intent(in)              :: self
        class(image),   intent(inout)           :: varimg
        real,           optional, intent(inout) :: avar
    end subroutine loc_var3D

    module subroutine loc_var_masked( self, bin_mask, hwin, var_fg, var_bg )
        class(image), intent(in)  :: self
        real,         intent(in)  :: bin_mask(:,:)
        integer,      intent(in)  :: hwin
        real,         intent(out) :: var_fg, var_bg
    end subroutine loc_var_masked

    module subroutine rmsd( self, dev, mean )
        class(image),   intent(inout)         :: self
        real,           intent(out)           :: dev
        real,           optional, intent(out) :: mean
    end subroutine rmsd

    module subroutine stats_region( self, which, ave, sdev, maxv, minv, msk, med, errout )
        class(image),      intent(inout)         :: self
        character(len=*),  intent(in)            :: which
        real,              intent(out)           :: ave, sdev, maxv, minv
        real,              optional, intent(in)  :: msk
        real,              optional, intent(out) :: med
        logical,           optional, intent(out) :: errout
    end subroutine stats_region

    module subroutine stats_mskimg( self, ave, sdev, maxv, minv, mskimg, med, errout )
        class(image),           intent(inout)         :: self
        real,                   intent(out)           :: ave, sdev, maxv, minv
        class(image),           optional, intent(in)  :: mskimg
        real,                   optional, intent(out) :: med
        logical,                optional, intent(out) :: errout
    end subroutine stats_mskimg

    module function variance( self ) result( var )
        class(image), intent(in) :: self
        real    :: ave, var, ep, rmat_subtr_avg(self%ldim(1),self%ldim(2),self%ldim(3))
    end function variance

    module real function skew( self, mask )
        class(image),      intent(in)           :: self
        logical,           optional, intent(in) :: mask(self%ldim(1),self%ldim(2))
    end function skew

    module real function kurt( self, mask )
        class(image),      intent(in)           :: self
        logical,           optional, intent(in) :: mask(self%ldim(1),self%ldim(2))
    end function kurt

    module real function snr( self )
        class(image), intent(in)  :: self
    end function snr

    module real function center_edge_snr( self, mskrad )
        class(image), intent(inout)         :: self
        real,         optional,  intent(in) :: mskrad
    end function center_edge_snr

    module real function presence( self )
        class(image), intent(in)  :: self
    end function presence

    module real function contrast( self )
        class(image), intent(in)  :: self
    end function contrast

    module function noisesdev( self, msk ) result( sdev )
        use simple_online_var, only: online_var
        class(image), intent(inout) :: self
        real,         intent(in)    :: msk
        real :: sdev
    end function noisesdev

    module function mean( self ) result( avg )
        class(image), intent(inout) :: self
        real :: avg
    end function mean

    module logical function contains_nans( self )
        class(image), intent(in) :: self
    end function contains_nans

    module subroutine checkimg4nans( self )
        class(image), intent(in) :: self
    end subroutine checkimg4nans

    module subroutine cure( self, maxv, minv, ave, sdev, n_nans )
        class(image), intent(inout) :: self
        real,         intent(out)   :: maxv, minv, ave, sdev
        integer,      intent(out)   :: n_nans
    end subroutine cure

    module function dead_hot_positions( self, frac ) result( pos )
        class(image), intent(in) :: self
        real,         intent(in) :: frac
        logical, allocatable     :: pos(:,:)
    end function dead_hot_positions

    module subroutine add_zero2mask( self, mask )
        class(image), intent(in)    :: self
        logical,      intent(inout) :: mask(1:self%ldim(1),1:self%ldim(2))
    end subroutine add_zero2mask

    !--- Gradients / geometry ---!

    module subroutine calc_gradient(self, grad, Dc, Dr)
        class(image),   intent(inout)         :: self
        real,           intent(out)           :: grad(self%ldim(1), self%ldim(2), self%ldim(3)) ! gradient matrix
        real,           optional, intent(out) :: Dc(self%ldim(1), self%ldim(2), self%ldim(3)), Dr(self%ldim(1), self%ldim(2), self%ldim(3)) ! derivates column and row matrices
    end subroutine calc_gradient

    module subroutine gradients_magnitude( self, self_out )
        class(image), intent(in)    :: self
        class(image), intent(inout) :: self_out
    end subroutine gradients_magnitude

    module subroutine gradient(self, Dc, Dr, Dz, grad)
        class(image),   intent(inout) :: self
        real, optional, intent(out)   :: Dc(self%ldim(1), self%ldim(2), self%ldim(3)), & ! derivates column matrix
                                         Dr(self%ldim(1), self%ldim(2), self%ldim(3)), & ! derivates row matrix
                                         Dz(self%ldim(1), self%ldim(2), self%ldim(3))    ! derivates z matrix
        real, optional, intent(out)   :: grad(self%ldim(1), self%ldim(2), self%ldim(3))  ! gradient matrix
    end subroutine gradient

    module subroutine calc_ice_score( self, score )
        class(image), intent(in)  :: self
        real,         intent(out) :: score
    end subroutine calc_ice_score

    ! Eigenvalues are mass-normalized principal moments in voxel squared:
    ! mean squared distances perpendicular to the corresponding eigenvectors.
    ! Uniformly rescaling the positive voxel intensities does not change them.
    module subroutine calc_principal_axes( self, radius, eigvals, eigvecs )
        class(image), intent(in)  :: self
        real,         intent(in)  :: radius
        real,         intent(out) :: eigvals(3), eigvecs(3,3)
    end subroutine calc_principal_axes

    module subroutine calc_3D_shape_descriptors( self, radius, eccentricity, anisotropy, asphericity, acylindricity, rg_sq )
        class(image), intent(in)  :: self
        real,         intent(in)  :: radius
        real,         intent(out) :: eccentricity, anisotropy      ! dimensionless
        real,         intent(out) :: asphericity, acylindricity    ! dimensionless, normalized by rg_sq
        real,         intent(out) :: rg_sq                         ! voxel squared
    end subroutine calc_3D_shape_descriptors

    !--- Physical coords helpers ---!

    module function loop_lims( self, mode, lp_dyn ) result( lims )
        class(image), intent(in)           :: self
        integer,      intent(in)           :: mode
        real,         intent(in), optional :: lp_dyn
        integer                    :: lims(3,2)
    end function loop_lims

    module pure function comp_addr_phys1(self,logi) result(phys)
        class(image), intent(in) :: self
        integer,      intent(in) :: logi(3) !<  Logical address
        integer                  :: phys(3) !<  Physical address
    end function comp_addr_phys1

    module pure function comp_addr_phys2(self,h,k,m) result(phys)
        class(image), intent(in) :: self
        integer,      intent(in) :: h,k,m   !<  Logical address
        integer                  :: phys(3) !<  Physical address
    end function comp_addr_phys2

    module pure function comp_addr_phys3(self,h,k) result(phys)
        class(image), intent(in) :: self
        integer,      intent(in) :: h,k     !<  Logical address
        integer                  :: phys(2) !<  Physical address
    end function comp_addr_phys3

    module pure function comp_addr_logi(self,i,j,k) result(logi)
        class(image), intent(in) :: self
        integer,      intent(in) :: i,j,k   !<  Physical address
        integer                  :: logi(3) !<  Logical address
    end function comp_addr_logi

    !--- Correlation / distances ---!

    module function corr( self1, self2, lp_dyn, hp_dyn ) result( r )
        class(image),   intent(inout)        :: self1, self2
        real,           optional, intent(in) :: lp_dyn, hp_dyn
        real :: r
    end function corr

    module function corr_shifted( self_ref, self_ptcl, shvec, lp_dyn, hp_dyn ) result( r )
        class(image),   intent(inout)        :: self_ref, self_ptcl
        real,           intent(in)           :: shvec(3)
        real,           optional, intent(in) :: lp_dyn, hp_dyn
        real :: r
    end function corr_shifted

    module function real_corr_unmasked( self1, self2 ) result( r )
        class(image), intent(inout) :: self1, self2
        real :: r
    end function real_corr_unmasked

    module function real_corr_masked( self1, self2, mask ) result( r )
        class(image), intent(inout) :: self1, self2
        logical,      intent(in)    :: mask(self1%ldim(1),self1%ldim(2),self1%ldim(3))
        real :: r
    end function real_corr_masked

    module subroutine phase_corr(self1, self2, pc, lp )
        class(image),      intent(inout) :: self1, self2, pc
        real,              intent(in)    :: lp
    end subroutine phase_corr

    module subroutine fcorr_shift( self1, self2, trs, shift, peak_interp )
        class(image),      intent(inout)        :: self1, self2
        real,              intent(in)           :: trs
        real,              intent(inout)        :: shift(2)
        logical,           optional, intent(in) :: peak_interp
    end subroutine fcorr_shift

    module subroutine fcorr_shift3D( self1, self2, trs, shift, peak_interp )
        class(image),      intent(inout)        :: self1, self2
        real,              intent(in)           :: trs
        real,              intent(inout)        :: shift(3)
        logical,           optional, intent(in) :: peak_interp
    end subroutine fcorr_shift3D

    module subroutine prenorm4real_corr_sxx( self, sxx )
        class(image), intent(inout) :: self
        real,         intent(out)   :: sxx
    end subroutine prenorm4real_corr_sxx

    module subroutine prenorm4real_corr_sxx_masked( self, sxx, mask )
        class(image), intent(inout) :: self
        real,         intent(out)   :: sxx
        logical,      intent(in)    :: mask(self%ldim(1),self%ldim(2),self%ldim(3))
    end subroutine prenorm4real_corr_sxx_masked

    module subroutine prenorm4real_corr_inplace( self, err )
        class(image), intent(inout) :: self
        logical,      intent(out)   :: err
    end subroutine prenorm4real_corr_inplace

    module function real_corr_prenorm_sxx( self_ref, self_ptcl, sxx_ref ) result( r )
        class(image), intent(inout) :: self_ref, self_ptcl
        real,         intent(in)    :: sxx_ref
        real :: r
    end function real_corr_prenorm_sxx

    module function real_corr_prenorm_sxx_masked( self_ref, self_ptcl, sxx_ref, mask ) result( r )
        class(image), intent(inout) :: self_ref, self_ptcl
        real,         intent(in)    :: sxx_ref
        logical,      intent(in)    :: mask(self_ptcl%ldim(1),self_ptcl%ldim(2),self_ptcl%ldim(3))
        real :: r
    end function real_corr_prenorm_sxx_masked

    module real function real_corr_prenorm_inplace( self_ref, self_ptcl )
        class(image), intent(inout) :: self_ref, self_ptcl
    end function real_corr_prenorm_inplace

    module subroutine radial_cc( self1, self2, self_w, smpd, rad_corrs, rad_dists )
        class(image), intent(inout) :: self1, self2, self_w
        real,         intent(in)    :: smpd
        real,         intent(out)   :: rad_corrs(int(self1%ldim(1)/2.)), rad_dists(int(self1%ldim(1)/2.))
    end subroutine radial_cc

    module function sqeuclid( self1, self2, mask ) result( r )
        class(image), intent(inout) :: self1, self2
        logical,      intent(in)    :: mask(self1%ldim(1),self1%ldim(2),self1%ldim(3))
        real :: r
    end function sqeuclid

    module real function nu_objective_noise_scale( even_raw, odd_raw, l_mask )
        class(image),  intent(in) :: even_raw, odd_raw
        logical,       intent(in) :: l_mask(even_raw%ldim(1),even_raw%ldim(2),even_raw%ldim(3))
    end function nu_objective_noise_scale

    module subroutine nu_objective( even_raw, even_filt, odd_raw, odd_filt, diff, l_mask, noise_scale )
        class(image),  intent(in)  :: even_raw, even_filt, odd_raw, odd_filt
        real,          intent(out) :: diff(even_raw%ldim(1),even_raw%ldim(2),even_raw%ldim(3))
        logical,       intent(in)  :: l_mask(even_raw%ldim(1),even_raw%ldim(2),even_raw%ldim(3))
        real,          intent(in)  :: noise_scale
    end subroutine nu_objective

    module function euclid_norm( self1, self2 ) result( r )
        class(image), intent(in) :: self1, self2
        real :: r 
    end function euclid_norm

    module real function weighted_sqsum( self, weights )
        class(image), intent(in) :: self
        real,         intent(in) :: weights(self%array_shape(1), self%array_shape(2))
    end function weighted_sqsum

    module real function masked_sqsum( self, mask )
        class(image), intent(in) :: self
        logical,      intent(in) :: mask(self%array_shape(1), self%array_shape(2), self%array_shape(3))
    end function masked_sqsum

    module real function weighted_subtr_sqsum( self_ref, self_frame, weights, frame_weight )
        class(image), intent(in) :: self_ref, self_frame
        real,         intent(in) :: weights(self_ref%array_shape(1), self_ref%array_shape(2))
        real,         intent(in) :: frame_weight
    end function weighted_subtr_sqsum

    module subroutine frame_ref_phase_correlation( self_ref, self_frame, weights, frame_weight, trs, corr, dshift, allok)
        class(image), intent(inout) :: self_frame
        class(image), intent(in)    :: self_ref
        real,         intent(in)    :: weights(self_ref%array_shape(1), self_ref%array_shape(2))
        real,         intent(in)    :: frame_weight
        integer,      intent(in)    :: trs
        real,         intent(out)   :: corr, dshift(2)
        logical,      intent(out)   :: allok
    end subroutine frame_ref_phase_correlation

    module real function masked_subtr_sqsum( self_ref, self_frame, mask )
        class(image), intent(in) :: self_ref, self_frame
        logical,      intent(in) :: mask(self_ref%array_shape(1), self_ref%array_shape(2), self_ref%array_shape(3))
    end function masked_subtr_sqsum

    module subroutine weighted_subtr_corr( self_frame, self_ref, weights, frame_weight )
        class(image), intent(inout) :: self_frame
        class(image), intent(in)    :: self_ref
        real,         intent(in)    :: weights(self_frame%array_shape(1), self_frame%array_shape(2))
        real,         intent(in)    :: frame_weight
    end subroutine weighted_subtr_corr

    module subroutine masked_subtr_corr( self_frame, self_ref, mask )
        class(image), intent(inout) :: self_frame
        class(image), intent(in)    :: self_ref
        logical,      intent(in)    :: mask(self_ref%array_shape(1), self_ref%array_shape(2), self_ref%array_shape(3))
    end subroutine masked_subtr_corr

    !--- cost / shift ---!

    module pure function oshift_real( self, logi, shvec ) result( comp )
        class(image), intent(in) :: self
        real,         intent(in) :: logi(3)
        real,         intent(in) :: shvec(3)
        complex :: comp
    end function oshift_real

    module pure function oshift_int( self, logi, shvec ) result( comp )
        class(image), intent(in) :: self
        integer,      intent(in) :: logi(3)
        real,         intent(in) :: shvec(3)
        complex :: comp
    end function oshift_int

    module function gen_argtransf_comp( self, logi, ldim ) result( arg )
        class(image), intent(in)           :: self
        real,         intent(in)           :: logi(3)
        integer,      intent(in), optional :: ldim
        real                          :: arg(3)
    end function gen_argtransf_comp

    ! ===== visualization procedure interfaces =====

    module subroutine print_cmat( self )
        class(image), intent(in) :: self
    end subroutine print_cmat

    module subroutine print_rmat( self )
        class(image), intent(in) :: self
    end subroutine print_rmat

    module subroutine vis( self, sect, geomorsphr )
        class(image),      intent(in)           :: self
        integer,           optional, intent(in) :: sect
        logical,           optional, intent(in) :: geomorsphr !< geometrical or spherical complex format
    end subroutine vis

    module subroutine before_after( left, right, ba, mask )
        class(image),      intent(in)           :: left, right
        type(image),       intent(inout)        :: ba
        logical,           optional, intent(in) :: mask(left%ldim(1),left%ldim(2),left%ldim(3))
    end subroutine before_after

    module subroutine scale_pspec4viz( self, rsmpd4viz )
        class(image),   intent(inout)        :: self
        real,           optional, intent(in) :: rsmpd4viz
    end subroutine scale_pspec4viz

    module subroutine generate_orthogonal_reprojs( self, reprojs )
        class(image), intent(in)    :: self
        class(image), intent(inout) :: reprojs
    end subroutine generate_orthogonal_reprojs

    module subroutine collage( self1, self2, img_out )
        class(image), intent(inout) :: self1, self2, img_out
    end subroutine collage

    module subroutine tile( self, stkimg, x, y)
        class(image), intent(inout) :: self
        class(image), intent(inout) :: stkimg
        integer,      intent(in)    :: x, y
    end subroutine tile

    ! ===== segmentation procedure interfaces =====

    module function nforeground( self ) result( n )
        class(image), intent(in) :: self
        integer :: n
    end function nforeground

    module function nbackground( self ) result( n )
        class(image), intent(in) :: self
        integer :: n
    end function nbackground

    module subroutine binarize_thres( self_in, thres, self_out )
        class(image),           intent(inout)           :: self_in
        real,                   intent(in)              :: thres
        class(image),           optional, intent(inout) :: self_out
    end subroutine binarize_thres

    module subroutine binarize_npix( self, npix )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: npix
    end subroutine binarize_npix

    module subroutine binarize_thres_mask( self, thres, mask )
        class(image), intent(inout) :: self
        real,         intent(in)    :: thres
        logical,      intent(inout) :: mask(1:self%ldim(1),1:self%ldim(2),1:self%ldim(3))
    end subroutine binarize_thres_mask

    module subroutine cendist( self, c_point )
        class(image),   intent(inout)        :: self
        real,           optional, intent(in) :: c_point(3)
    end subroutine cendist

    module subroutine distance_transform( self )
        class(image), intent(inout) :: self
    end subroutine distance_transform

    module subroutine bin_inv( self )
        class(image), intent(inout) :: self
    end subroutine bin_inv

    module subroutine remove_edge( self )
        class(image), intent(inout) :: self
    end subroutine remove_edge

    module subroutine zero2one( self )
        class(image), intent(inout) :: self
    end subroutine zero2one

    module subroutine one_at_edge( self )
        class(image), intent(inout) :: self
    end subroutine one_at_edge

    module function bin2logical( self ) result( mask )
        class(image), intent(in)  :: self
        logical,      allocatable :: mask(:,:,:)
    end function bin2logical

    module subroutine logical2bin( self, mask )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: mask(1:self%ldim(1),1:self%ldim(2),1:self%ldim(3))
    end subroutine logical2bin

    module subroutine density_inoutside( self, msk, nin, nout, nmsk )
        class(image), intent(in)  :: self
        real,         intent(in)  :: msk
        integer,      intent(out) :: nin, nout, nmsk
    end subroutine density_inoutside

    module subroutine calc_bin_thres( self, frac_fg_target, thres )
        class(image), intent(inout) :: self
        real,         intent(in)    :: frac_fg_target
        real,         intent(out)   :: thres
    end subroutine calc_bin_thres

    module subroutine memoize_mask_coords( self, box )
        class(image),      intent(in)           :: self
        integer,           optional, intent(in) :: box
    end subroutine memoize_mask_coords

    module subroutine memoize_powspec_coords( self, mskrad )
        class(image), intent(in) :: self
        real,         intent(in) :: mskrad
    end subroutine memoize_powspec_coords

    module subroutine mask2D_soft(self, mskrad, backgr)
        class(image),     intent(inout)          :: self
        real,             intent(in)             :: mskrad
        real,             optional,   intent(in) :: backgr
    end subroutine mask2D_soft

    module subroutine mask2D_softavg(self, mskrad, backgr)
        class(image),     intent(inout)          :: self
        real,             intent(in)             :: mskrad
        real,             optional,   intent(in) :: backgr
    end subroutine mask2D_softavg

    module subroutine mask2D_hard(self, mskrad)
        class(image),     intent(inout) :: self
        real,             intent(in)    :: mskrad
    end subroutine mask2D_hard

    module subroutine mask3D_soft(self, mskrad, backgr)
        class(image),     intent(inout)          :: self
        real,             intent(in)             :: mskrad
        real,             optional,   intent(in) :: backgr
    end subroutine mask3D_soft

    module subroutine mask3D_softavg(self, mskrad, backgr)
        class(image),     intent(inout)          :: self
        real,             intent(in)             :: mskrad
        real,             optional,   intent(in) :: backgr
    end subroutine mask3D_softavg

    module subroutine mask3D_hard(self, mskrad)
        class(image), intent(inout) :: self
        real,         intent(in)    :: mskrad
    end subroutine mask3D_hard

    module subroutine taper_edges( self )
        class(image), intent(inout) :: self
    end subroutine taper_edges

    module subroutine taper_edges_hann( self, borders )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: borders(2)
    end subroutine taper_edges_hann

    module subroutine taper_edges_particle(self, winsz, edge_mean)
        class(image), intent(inout) :: self
        integer,      intent(in)    :: winsz
        real,         intent(out)   :: edge_mean
    end subroutine taper_edges_particle

    module subroutine taper_edges_vol(self, winsz, edge_mean)
        class(image), intent(inout) :: self
        integer,      intent(in)    :: winsz
        real,         intent(out)   :: edge_mean
    end subroutine taper_edges_vol

    ! ===== image CTF procedure interfaces =====

    module subroutine apply_ctf_wpad( self, tfun, dfx, mode, phshift, dfy, angast, bfac )
        class(image),     intent(inout)          :: self    !< instance
        class(ctf),       intent(inout)          :: tfun    !< CTF object
        real,             intent(in)             :: dfx     !< defocus x-axis
        character(len=*), intent(in)             :: mode    !< abs, ctf, flip, flipneg, neg, square
        real,             intent(in)             :: phshift !< additive phase shift (radians)
        real,             optional,   intent(in) :: dfy     !< defocus y-axis
        real,             optional,   intent(in) :: angast  !< angle of astigmatism
        real,             optional,   intent(in) :: bfac    !< bfactor
    end subroutine apply_ctf_wpad

    module subroutine apply_ctf( self, tfun, mode, ctfparms )
        class(image),     intent(inout) :: self     !< instance
        class(ctf),       intent(inout) :: tfun     !< CTF object
        character(len=*), intent(in)    :: mode     !< abs, ctf, flip, flipneg, neg, square
        type(ctfparams),  intent(in)    :: ctfparms !< CTF parameters
    end subroutine apply_ctf

    module subroutine apply_ctf_wiener( self, tfun, ctfparms, wiener_const, noise_to_signal )
        class(image),     intent(inout)          :: self
        class(ctf),       intent(inout)          :: tfun
        type(ctfparams),  intent(in)             :: ctfparms
        real,             intent(in)             :: wiener_const
        real,             optional,   intent(in) :: noise_to_signal(:)
    end subroutine apply_ctf_wiener

    module subroutine apply_ctf_wiener_wpad( self, tfun, ctfparms, wiener_const, noise_to_signal )
        class(image),     intent(inout)          :: self
        class(ctf),       intent(inout)          :: tfun
        type(ctfparams),  intent(in)             :: ctfparms
        real,             intent(in)             :: wiener_const
        real,             optional,   intent(in) :: noise_to_signal(:)
    end subroutine apply_ctf_wiener_wpad

    module subroutine gen_fplane4rec( self, smpd_crop, ctfparms, shift, fplane, grid, half, &
        &store_transfer, observation_model )
        class(image),      intent(inout)        :: self
        real,              intent(in)           :: smpd_crop
        class(ctfparams),  intent(in)           :: ctfparms
        real,              intent(in)           :: shift(2)
        type(fplane_type), intent(out)          :: fplane
        type(fplane_grid), intent(in)           :: grid
        integer,           optional, intent(in) :: half
        logical,           optional, intent(in) :: store_transfer
        logical,           optional, intent(in) :: observation_model
    end subroutine gen_fplane4rec

    module subroutine calc_ice_frac( self, tfun, ctfparms, score )
        class(image),     intent(in)    :: self
        class(ctf),       intent(inout) :: tfun
        class(ctfparams), intent(in)    :: ctfparms
        real,             intent(out)   :: score
    end subroutine calc_ice_frac
    
    module subroutine ctf_dens_correct( self_sum, self_rho )
        class(image), intent(inout) :: self_sum
        class(image), intent(inout) :: self_rho
    end subroutine ctf_dens_correct

    ! ===== image operations procedure interfaces =====

    !--- Insertions ---!

    module subroutine insert(self_in, coord, self_out )
        class(image), intent(in)    :: self_in
        integer,      intent(in)    :: coord(2)
        type(image),  intent(inout) :: self_out
    end subroutine insert

    module subroutine insert_lowres( self, self2insert, find )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self2insert
        integer,      intent(in)    :: find
    end subroutine insert_lowres

    module subroutine insert_lowres_serial( self, self2insert, find )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self2insert
        integer,      intent(in)    :: find
    end subroutine insert_lowres_serial

    !--- Noise ---!

    module subroutine ran( self, b )
        class(image),   intent(inout)        :: self
        real,           optional, intent(in) :: b
    end subroutine ran

    module subroutine gauran( self, mean, sdev )
        class(image), intent(inout) :: self
        real,         intent(in)    :: mean, sdev
    end subroutine gauran

    module subroutine add_gauran( self, snr )
        class(image), intent(inout) :: self
        real,         intent(in)    :: snr
    end subroutine add_gauran

    module subroutine salt_n_pepper( self, pos )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: pos(:,:)
    end subroutine salt_n_pepper

    !--- Background ---!

    module subroutine estimate_background( self, freq, backgr, mode )
        class(image),     intent(in)    :: self
        real,             intent(in)    :: freq
        class(image),     intent(inout) :: backgr
        character(len=*), intent(in)    :: mode
    end subroutine estimate_background

    module subroutine subtr_backgr( self, lp )
        class(image), intent(inout) :: self
        real,         intent(in)    :: lp
    end subroutine subtr_backgr

    module subroutine subtr_backgr_ramp( self, lmsk )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: lmsk(self%ldim(1),self%ldim(2),self%ldim(3))
    end subroutine subtr_backgr_ramp

    module subroutine subtract_background( self, freq, mode )
        class(image),               intent(inout)        :: self
        real,                       intent(in)           :: freq
        character(len=*),           optional, intent(in) :: mode
    end subroutine subtract_background

    module subroutine upsample_square_background( self, ldim )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: ldim(2)
    end subroutine upsample_square_background

    module subroutine upsample_gain( self_up, self_down)
        class(image), intent(inout) :: self_up
        class(image), intent(in)    :: self_down
    end subroutine upsample_gain

    module subroutine downsample_gain( self_down, self_up)
        class(image), intent(inout) :: self_down
        class(image), intent(in)    :: self_up
    end subroutine downsample_gain

    !--- Arithmetics ---!

    module subroutine remove_neg( self )
        class(image), intent(inout) :: self
    end subroutine remove_neg

    module subroutine neg( self )
        class(image), intent(inout) :: self
    end subroutine neg

    module subroutine div_below( self, thres, val )
        class(image), intent(inout) :: self
        real,         intent(in)    :: thres, val
    end subroutine div_below

    module subroutine inv( self )
        class(image), intent(inout) :: self
    end subroutine inv

    !--- Zeroing ---!

    module subroutine zero(self)
        class(image), intent(inout) :: self
    end subroutine zero

    module subroutine zero_and_flag_ft(self)
        class(image), intent(inout) :: self
    end subroutine zero_and_flag_ft

    module subroutine zero_and_unflag_ft(self)
        class(image), intent(inout) :: self
    end subroutine zero_and_unflag_ft

    module pure subroutine zero_padding( self )
        class(image), intent(inout) :: self
    end subroutine zero_padding

    module subroutine zero_background( self )
        class(image), intent(inout) :: self
    end subroutine zero_background

    module subroutine zero_below( self, thres )
        class(image), intent(inout) :: self
        real,         intent(in)    :: thres
    end subroutine zero_below

    module subroutine zero_edgeavg( self )
        class(image), intent(inout) :: self
    end subroutine zero_edgeavg

    module subroutine zero_env_background( self, volmsk, usable )
        class(image), intent(inout)         :: self
        class(image), intent(in)            :: volmsk
        logical,      optional, intent(out) :: usable
    end subroutine zero_env_background

    module subroutine zero_neg( self )
        class(image), intent(inout) :: self
    end subroutine zero_neg

    !--- Gridding correction ---!

    module subroutine init_gridcorr_mats( self_W, self_Wprev, rho )
        class(image),       intent(inout) :: self_W, self_Wprev
        real(kind=c_float), intent(in)    :: rho(self_W%array_shape(1),self_W%array_shape(2),self_W%array_shape(3))
    end subroutine init_gridcorr_mats

    module subroutine iter_gridcorr( self_W, self_Wprev, rho, skip_prevW_update )
        class(image),       intent(inout) :: self_W, self_Wprev
        real(kind=c_float), intent(in)    :: rho(self_W%array_shape(1),self_W%array_shape(2),self_W%array_shape(3))
        logical,            intent(in)    :: skip_prevW_update
    end subroutine iter_gridcorr

    !--- Dose weighing ---!

    module subroutine apply_dose_weighing( self, nframes, frames, frange, total_dose, voltage, mode )
        class(image),     intent(inout) :: self
        integer,          intent(in)    :: nframes
        class(image),     intent(inout) :: frames(nframes)
        integer,          intent(in)    :: frange(2)
        real,             intent(in)    :: total_dose
        real,             intent(in)    :: voltage
        character(len=*), intent(in)    :: mode
    end subroutine apply_dose_weighing

    module subroutine apply_frame_bfactor_weights( self, nframes, frames, frange, cfrac, bfrac )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: nframes
        class(image), intent(inout) :: frames(nframes)
        integer,      intent(in)    :: frange(2)
        real(dp),     intent(in)    :: cfrac(nframes), bfrac(nframes)
    end subroutine apply_frame_bfactor_weights

    ! ===== polarization procedure interfaces =====

    module subroutine memoize4polarize( self, pdim )
        class(image),           intent(in)    :: self         !< instance
        integer,                intent(in)    :: pdim(3)      !< pftsz,kfrom,kto
    end subroutine memoize4polarize

     module subroutine memoize4polarize_oversamp( self, pdim )
        class(image),           intent(in)    :: self         !< instance
        integer,                intent(in)    :: pdim(3)      !< pftsz,kfrom,kto
    end subroutine memoize4polarize_oversamp

    module subroutine polarize( self, pdim, pft )
        class(image),      intent(in)    :: self                         !< image instance to polarize
        integer,           intent(in)    :: pdim(3)                      !< pftsz,kfrom,kto: must be the memoised geometry
        complex,           intent(inout) :: pft(pdim(1),pdim(2):pdim(3)) !< polarft to be filled
    end subroutine polarize

    module subroutine polarize_oversamp( self, pdim, pft )
        class(image),      intent(in)    :: self                         !< padded image instance to polarize
        integer,           intent(in)    :: pdim(3)                      !< pftsz,kfrom,kto: must be the memoised geometry
        complex,           intent(inout) :: pft(pdim(1),pdim(2):pdim(3)) !< polarft (original image dims)
    end subroutine polarize_oversamp

    ! ===== geometric procedure interfaces =====

    !--- windowing ---!

    module subroutine window( self_in, coord, box, self_out, noutside )
        class(image),      intent(in)              :: self_in
        integer,           intent(in)              :: coord(2), box
        class(image),      intent(inout)           :: self_out
        integer,           optional, intent(inout) :: noutside
    end subroutine window

    module subroutine window_slim( self_in, coord, box, self_out, outside )
        class(image), intent(in)    :: self_in
        integer,      intent(in)    :: coord(:), box
        class(image), intent(inout) :: self_out
        logical,      intent(out)   :: outside
    end subroutine window_slim

    module subroutine add_window( self, imgwin, coord, offset )
        class(image),      intent(inout)        :: self
        class(image),      intent(in)           :: imgwin
        integer,           intent(in)           :: coord(2)
        integer,           optional, intent(in) :: offset
    end subroutine add_window

    module function win2arr( self, i, j, k, winsz ) result( pixels )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: i, j, k, winsz
        real, allocatable :: pixels(:)
    end function win2arr

    module subroutine win2arr_rad( self, i, j, k, winsz, npix_in, maxrad, npix_out, pixels )
        class(image), intent(in)    :: self
        integer,      intent(in)    :: i, j, k, winsz, npix_in
        real,         intent(in)    :: maxrad ! in pixels
        integer,      intent(out)   :: npix_out
        real,         intent(inout) :: pixels(npix_in)
    end subroutine win2arr_rad

    !--- shapes ---!

    module subroutine corner( self_in, box, self_out )
        class(image), intent(in)    :: self_in
        integer,      intent(in)    :: box
        type(image),  intent(inout) :: self_out
    end subroutine corner

    module subroutine corners( self, sqrad )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: sqrad
    end subroutine corners

    module subroutine gauimg_center( self, wsz , alpha )
        class(image), intent(inout)        :: self
        integer,      intent(in)           :: wsz
        real,         intent(in), optional :: alpha
    end subroutine gauimg_center

    module subroutine gauimg_offset( self, wsz, offx,offy)
        class(image), intent(inout) :: self
        integer,      intent(in)    :: wsz, offx, offy
    end subroutine gauimg_offset

    module subroutine gauimg2D( self, xsigma, ysigma, cutoff )
        class(image),   intent(inout)        :: self
        real,           intent(in)           :: xsigma, ysigma
        real,           optional, intent(in) :: cutoff
    end subroutine gauimg2D

    module subroutine gauimg3D( self, xsigma, ysigma, zsigma, cutoff )
        class(image),   intent(inout)        :: self
        real,           intent(in)           :: xsigma, ysigma, zsigma
        real,           optional, intent(in) :: cutoff
    end subroutine gauimg3D
    
    !--- pad/clip/crop ---!

    module subroutine pad( self_in, self_out, backgr, antialiasing )
        class(image),      intent(inout)        :: self_in, self_out
        real,              optional, intent(in) :: backgr
        logical,           optional, intent(in) :: antialiasing
    end subroutine pad

    module subroutine pad_inplace( self, ldim, backgr, antialiasing )
        class(image),      intent(inout)        :: self
        integer,           intent(in)           :: ldim(3)
        real,              optional, intent(in) :: backgr
        logical,           optional, intent(in) :: antialiasing
    end subroutine pad_inplace

    module subroutine pad_mirr_into( self_in, self_out )
        class(image), intent(inout) :: self_in, self_out
    end subroutine pad_mirr_into

    module subroutine pad_mirr_inplace( self, ldim )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: ldim(3)
    end subroutine pad_mirr_inplace

    module subroutine pad_mats( self, rho, self_prev, rho_prev)
        class(image),               intent(inout) :: self
        real(kind=c_float_complex), intent(inout) :: rho(self%array_shape(1),self%array_shape(2),self%array_shape(3))
        class(image),               intent(in)    :: self_prev
        real(kind=c_float_complex), intent(in)    :: rho_prev(self_prev%array_shape(1),self_prev%array_shape(2),self_prev%array_shape(3))
    end subroutine pad_mats

    module subroutine clip( self_in, self_out )
        class(image), intent(inout) :: self_in, self_out
    end subroutine clip

    module subroutine clip_inplace( self, ldim )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: ldim(3)
    end subroutine clip_inplace

    module subroutine read_and_crop( self, volfname, smpd, box_crop, smpd_crop )
        class(image),   intent(inout) :: self
        class(string),  intent(in)    :: volfname
        integer,        intent(in)    :: box_crop
        real,           intent(in)    :: smpd, smpd_crop
    end subroutine read_and_crop

    !--- flip/mirror/rotate/shift ---!

    module recursive subroutine flip( self, mode )
        class(image),     intent(inout) :: self
        character(len=*), intent(in)    :: mode
    end subroutine flip

    module subroutine mirror( self, md, fourier )
        class(image),      intent(inout)        :: self
        character(len=*),  intent(in)           :: md
        logical,           optional, intent(in) :: fourier
    end subroutine mirror

    module function calc_shiftcen( self, lp, msk, hp ) result( xyz )
        class(image),   intent(inout)        :: self
        real,           intent(in)           :: lp
        real,           optional, intent(in) :: msk, hp
        real :: xyz(3)
    end function calc_shiftcen

    module function calc_shiftcen_serial( self, lp, msk, hp ) result( xyz )
        class(image),   intent(inout)        :: self
        real,           intent(in)           :: lp
        real,           intent(in)           :: msk
        real,           optional, intent(in) :: hp
        real :: xyz(3)
    end function calc_shiftcen_serial

    module subroutine roavg( self, angstep, avg, ang_stop )
        class(image),      intent(inout)        :: self
        integer,           intent(in)           :: angstep
        class(image),      intent(inout)        :: avg
        integer,           optional, intent(in) :: ang_stop
    end subroutine roavg

    module subroutine rtsq( self_in, ang, shxi, shyi, self_out )
        class(image),           intent(inout)           :: self_in
        real,                   intent(in)              :: ang,shxi,shyi
        class(image),           optional, intent(inout) :: self_out
    end subroutine rtsq

    module subroutine rtsq_serial( self_in, ang, shxi, shyi, rmat_out )
        class(image), intent(inout) :: self_in
        real,         intent(in)    :: ang,shxi,shyi
        real,         intent(inout) :: rmat_out(self_in%ldim(1),self_in%ldim(2),1)
    end subroutine rtsq_serial

    module subroutine shift_phorig( self )
        class(image), intent(inout) :: self
    end subroutine shift_phorig

    module subroutine shift( self, shvec )
        class(image), intent(inout) :: self
        real,         intent(in)    :: shvec(3)
    end subroutine shift

    module subroutine shift2D_demoivre( self, shvec  )
        class(image), intent(inout) :: self
        real,         intent(in)    :: shvec(2)
    end subroutine shift2D_demoivre

    module subroutine shift2Dserial_inplace( self, shvec  )
        class(image), intent(inout) :: self
        real,         intent(in)    :: shvec(2)
    end subroutine shift2Dserial_inplace

    module subroutine shift2Dserial_into( self, shvec, self_out )
        class(image), intent(inout) :: self, self_out
        real,         intent(in)    :: shvec(2)
    end subroutine shift2Dserial_into

    module subroutine masscen( self, xyz, mask_in )
        class(image),      intent(inout)        :: self
        real,              intent(out)          :: xyz(3)
        logical,           optional, intent(in) :: mask_in(:,:,:)
    end subroutine masscen

    module subroutine warp_frames_and_sum( self, interp_fixed_frame, fixed_frame, fromtof,&
                                        &frames, weights, poly_coeffs_dim, poly_coeffs )
        class(image),  intent(inout) :: self
        integer,       intent(in)    :: interp_fixed_frame, fixed_frame
        integer,       intent(in)    :: fromtof(2)
        type(image),   intent(in)    :: frames(fromtof(1):fromtof(2))
        real,          intent(in)    :: weights(fromtof(1):fromtof(2))
        integer,       intent(in)    :: poly_coeffs_dim
        real(dp),      intent(in)    :: poly_coeffs(poly_coeffs_dim,2)
    end subroutine warp_frames_and_sum

    ! ===== normalization procedure interfaces =====

    module subroutine scale_pixels(self, new_range, ssc, oold_range)
        class(image),   intent(inout)         :: self
        real,           intent(in)            :: new_range(2)
        real,           optional, intent(out) :: oold_range(2), ssc
    end subroutine scale_pixels

    module subroutine norm( self, a_s )
        class(image),   intent(inout)        :: self
        real,           optional, intent(in) :: a_s(2)
    end subroutine norm

    module subroutine norm_minmax( self  )
        class(image), intent(inout) :: self
    end subroutine norm_minmax

    module subroutine norm4viz( self, brightness, maxmin)
        class(image),      intent(inout)        :: self
        real,              optional, intent(in) :: brightness
        logical,           optional, intent(in) :: maxmin
    end subroutine norm4viz

    module subroutine norm_ext( self, avg, sdev )
        class(image), intent(inout) :: self
        real,         intent(in)    :: avg, sdev
    end subroutine norm_ext

    module subroutine norm_noise( self, lmsk, sdev_noise )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: lmsk(self%ldim(1),self%ldim(2),self%ldim(3)) ! foreground must be true
        real,         intent(inout) :: sdev_noise
    end subroutine norm_noise

    module subroutine norm_within( self, mask )
        class(image),      intent(inout) :: self
        logical,           intent(in)    :: mask(self%ldim(1),self%ldim(2),self%ldim(3))    ! foreground must be true
    end subroutine norm_within

    module subroutine cure_outliers( self, ncured, nsigma, deadhot, outliers )
        class(image),                   intent(inout)                      :: self
        integer,                        intent(inout)                      :: ncured
        real,                           intent(in)                         :: nsigma
        integer,                        intent(out)                        :: deadhot(2)
        logical,                        allocatable, optional, intent(out) :: outliers(:,:)
    end subroutine cure_outliers

    module subroutine inv_gain( self )
        class(image), intent(inout) :: self
    end subroutine inv_gain

    module subroutine quantize_fwd( self, nquanta, transl_tab )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: nquanta
        real,         intent(inout) :: transl_tab(nquanta)
    end subroutine quantize_fwd

    module subroutine quantize_bwd( self, nquanta, transl_tab )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: nquanta
        real,         intent(in)    :: transl_tab(nquanta)
    end subroutine quantize_bwd

end interface

interface image
    module procedure constructor
end interface image

type :: image_stack
    type(image), allocatable :: stack(:)
end type image_stack

contains

    ! CONSTRUCTORS

    !>  \brief  is a constructor
    function constructor( ldim, smpd, wthreads ) result( self ) !(FAILS W PRESENT GFORTRAN)
        integer,           intent(in)           :: ldim(:)
        real,              intent(in)           :: smpd
        logical,           optional, intent(in) :: wthreads
        type(image) :: self
        call self%new( ldim, smpd, wthreads )
    end function constructor

    !>  \brief ellipse constructs an ellipse of given axes.
    !    optional parameter 'hole' (yes|no) allows the user to choose
    !    between the full ellipse or just its borders. Default: full.
    !    It has the optiono f rotating the ellipse. The ellipse is built 'on top' of the image,
    !    it doesn't cancel what is already present
    subroutine ellipse(self, center, axes, hole)
        class(image),               intent(inout)        :: self
        real,                       intent(in)           :: axes(2)
        integer,                    intent(in)           :: center(2)
        character(len=*),           optional, intent(in) :: hole
        integer           :: i, j
        real, allocatable :: rmat_t(:,:,:)
        if(.not. self%existence) THROW_HARD('Image has to be created before; ellipse')
        if(self%ldim(3) /= 1) THROW_HARD('For 2D images only; ellipse')
        rmat_t = self%get_rmat()
        do i = 1, self%ldim(1)
            do j = 1, self%ldim(2)
                if((real(i)-real(center(1)))**2/(axes(1)**2) + (real(j)-real(center(2)))**2/(axes(2)**2) - 1 < TINY) then
                    if( maxval(self%rmat(:,:,:)) - minval(self%rmat(:,:,:)) > TINY) then
                      self%rmat(i,j,1) = maxval(self%rmat(:,:,:))
                    else
                      self%rmat(i,j,1) = 1.
                    endif
                endif
            enddo
        enddo
        if(present(hole)) then
            if(hole .eq. 'yes') then
              do i = 1, self%ldim(1)
                  do j = 1, self%ldim(2)
                      if((real(i)-real(center(1)))**2/(axes(1)-1)**2 + (real(j)-real(center(2)))**2/(axes(2)-1)**2 - 1 < TINY) then
                          if( maxval(self%rmat(:,:,:)) - minval(self%rmat(:,:,:)) > TINY) then
                              self%rmat(i,j,1) = rmat_t(i,j,1) !minval(self%rmat(:,:,:))
                          else
                              self%rmat(i,j,1) = rmat_t(i,j,1)
                          endif
                        endif
                  enddo
              enddo
            elseif(hole .ne. 'no') then
              THROW_HARD('Input error for hole parameter; ellipse')
            endif
          endif
    end subroutine ellipse

    subroutine unmemoize_mask_coords
        mem_msk_box = 0
        if( allocated(mem_msk_cs)  ) deallocate(mem_msk_cs)
        if( allocated(mem_msk_cs2) ) deallocate(mem_msk_cs2)
    end subroutine unmemoize_mask_coords

    subroutine unmemoize_powspec_coords
        mem_pspec_box    = 0
        mem_pspec_mskrad = -1.
        if( allocated(mem_pspec_mask)   ) deallocate(mem_pspec_mask)
        if( allocated(mem_pspec_bg)     ) deallocate(mem_pspec_bg)
        if( allocated(mem_pspec_shell)  ) deallocate(mem_pspec_shell)
        if( allocated(mem_pspec_counts) ) deallocate(mem_pspec_counts)
    end subroutine unmemoize_powspec_coords

    !> Whether the box of side @p box with zero-based lower-left corner @p coord lies inside the first
    !! two dimensions of @p ldim (the window convention: pixels coord+1 .. coord+box).
    pure logical function window_inside( ldim, coord, box )
        integer, intent(in) :: ldim(3), coord(2), box
        integer :: fromc(2), toc(2)
        fromc = coord + 1
        toc   = fromc + (box - 1)
        window_inside = .not. (any(fromc < 1) .or. toc(1) > ldim(1) .or. toc(2) > ldim(2))
    end function window_inside

end module simple_image
