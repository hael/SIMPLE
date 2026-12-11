!@descr: eclectic mix of definitions
module simple_defs
use, intrinsic :: iso_fortran_env
use, intrinsic :: iso_c_binding
implicit none
! command line
integer,          parameter   :: MAXNKEYS=100, KEYLEN=32
! GLOBAL STRINGS CONSTANTS
integer,          parameter   :: SHORTSTRLEN  = 32                    !< shorter string length
integer,          parameter   :: STDLEN       = 512                   !< standard string length
integer,          parameter   :: LONGSTRLEN   = 1024                  !< longer string length
integer,          parameter   :: XLONGSTRLEN  = 8192                  !< extra longer string length
! GLOBAL REAL CONSTANTS
integer,          parameter   :: MAXS         = 99                    !< maximum number of states
integer,          parameter   :: short        = selected_int_kind(4)
integer,          parameter   :: long         = selected_int_kind(9)
integer,          parameter   :: longer       = selected_int_kind(16)
integer,          parameter   :: I4B          = selected_int_kind(9)
integer,          parameter   :: I2B          = selected_int_kind(4)
integer,          parameter   :: I1B          = selected_int_kind(2)
integer,          parameter   :: SP           = kind(1.0)
integer,          parameter   :: DP           = selected_real_kind(8) ! kind(1.0d0)
integer,          parameter   :: QP           = selected_real_kind(4*precision(1.0_sp))
integer,          parameter   :: DOUBLE       = kind(1.0d0)
integer,          parameter   :: SPC          = kind((1.0,1.0))
integer,          parameter   :: DPC          = kind((1.0d0,1.0d0))
integer,          parameter   :: LGT          = kind(.true.)
integer,          parameter   :: JPEG_DIM     = 100                   ! dimension of jpeg thumbnails
real(sp),         parameter   :: PI           = acos(-1.)
real(dp),         parameter   :: DPI          = acos(-1.d0)
real(sp),         parameter   :: PIO2         = acos(-1.)/2.
real(dp),         parameter   :: DPIO2        = acos(-1.d0)/2.d0
real(sp),         parameter   :: TWOPI        = 2.*acos(-1.)
real(dp),         parameter   :: DTWOPI       = 2.d0*acos(-1.d0)
real(sp),         parameter   :: FOURPI       = 4.*acos(-1.)
real(sp),         parameter   :: SQRT2        = sqrt(2.)
real(sp),         parameter   :: EUL          = 0.5772156649015328606065120900824024310422_sp
real(sp),         parameter   :: TINY         = 1e-10
real(dp),         parameter   :: DTINY        = 1e-10
real(sp),         parameter   :: SMALL        = 1e-6
real(sp),         parameter   :: FTOL         = 1e-4
real(dp),         parameter   :: DSMALL       = 1.d-6
real(dp),         parameter   :: PISQR        = DPI*DPI
complex(sp),      parameter   :: CMPLX_ZERO   = cmplx(0.,0.)
complex(dp),      parameter   :: DCMPLX_ZERO  = cmplx(0.d0,0.d0, kind=dp)
! a bound and a unit that several modules use
real(sp),         parameter   :: EXP_NEG_XCUT = 80.                   !< exp_neg_array's argument bound: from there on exp(-x) is exactly 0
integer(int64),   parameter   :: GIB          = 1024_int64**3         !< the bytes of a GiB
! directory-based execution model
character(len=:), allocatable :: CWD_GLOB_ORIG, CWD_GLOB
character(len=*), parameter   :: LOGFNAME = 'simple.log'              !< log file name
integer :: logfhandle = OUTPUT_UNIT !< log file handle, default to STDOUT
logical, parameter :: STDOUT2LOG = .false.
! other global variables
integer :: nthr_glob = 1       !< number of threads global variable
logical :: l_distr_worker_glob !< global distributed worker mode execution flag
character(len=:), allocatable :: worker_projfile_glob !< a partition worker's input project, which it never writes
integer :: part_glob !< global part index
character(len=:), allocatable :: cmdline_glob                          !< global command line string
integer,          parameter   :: NTHR_SHMEM_MAX              = 20      !< maximum number of shared-memory threads used by master process
logical,          parameter   :: L_BENCH_GLOB                = .true.  !< global benchmarking flag
logical,          parameter   :: L_USE_SLURM_ARR             = .false. !< use SLURM arrays for jobs where we know nparts
logical,          parameter   :: L_USE_AUTO_MEM              = .false. !< auto estimate memory usage for parts
logical,          parameter   :: L_VERBOSE_GLOB              = .false. !< verbose output or not
real,             parameter   :: HPLIM_GUINIER               = 10.  !< high-pass limit for Guinier plot (Rosenthal & Henderson 2003; RELION autob_lowres)
! general parameters
real,             parameter   :: PRUNE_FRAC                  = 0.3  !< fraction of particles after which a project is automatically pruned
integer,          parameter   :: BUFSZ_DEFAULT               = 1024 !< Default stack_io buffer size
integer,          parameter   :: DIFFMAP_GRAPH_KNN_DEFAULT   = 10   !< Default kNN for diffusion-map graph workflows
integer,          parameter   :: DIFFMAP_NEIGS_SCAN_DEFAULT  = 200  !< Default eigenspectrum scan upper bound before ICM rank selection
integer,          parameter   :: DIFFMAP_NEIGS_AUTO_SCAN_MAX = 50   !< Maximum scan size when neigs=0 asks for auto sizing
! power spectrum related stuff
integer,          parameter   :: GUI_PSPECSZ                 = 512  !< hard-coded image size for gui
real,             parameter   :: SMPD4VIZ                    = 1.25 !< default sampling distance for powerspectrum visualisation
real,             parameter   :: LP_PSPEC_BACKGR_SUBTR       = 20.  !< default low-pass limit for power spectrum background subtraction
! constants for picker & extraction
real,             parameter   :: PICKER_SHRINK               = 4.   !< picker shrink factor
real,             parameter   :: PICKER_SHRINK_REFINE        = 2.   !< picker shrink factor, peak refine step
real,             parameter   :: GAUPICK_SIGMA_SHRINK        = 13.0 !< picker shrink factor, Gaussian convolution
real,             parameter   :: RADFRAC_NORM_EXTRACT        = 0.75 !< radius fraction for extraction background normalization
integer,          parameter   :: PICKER_OFFSET               = 3    !< picker offset for grid search
! constants for masking/interpolation
real,             parameter   :: COSMSKHALFWIDTH             = 6.0  !< spherical soft masking
real,             parameter   :: ENVMSKLP_DEFAULT            = 20.0 !< density-envelope smoothing low-pass
! minimum density-envelope dilation (in A): 7 layers at 1.075 A/pixel, the
! former solve3D default, now shared by every envelope route
real,             parameter   :: ENVMSKWIDTH_A_MIN           = 7.5
real,             parameter   :: KBWINSZ                     = 1.5  !< interpolation window size
integer,          parameter   :: OSMPL_PAD_FAC               = 2    !< factor by which to pad for oversampled gridding
real,             parameter   :: KBALPHA                     = real(OSMPL_PAD_FAC) !< interpolation alpha (oversampling constant)
real,             parameter   :: KB_BETA_KB15_A2           = PI * sqrt(((2.0 * KBWINSZ)**2.0 / KBALPHA**2.0) * &
                                                                          &(KBALPHA - 0.5)**2.0 - 0.8)
! real constants that control search and convergence
real,             parameter   :: FRAC_SH_LIM                  = 75.0   !< at what frac to turn on the shift search
real,             parameter   :: NEIGH_MINFRAC                = 0.3    !< minimum fraction of search space scanned in refine=neigh
real,             parameter   :: FRAC_GREEDY_LIM              = 99.0   !< at what frac to turn to greedy search
real,             parameter   :: EXTRINITHRES                 = 0.5    !< initial randomization threshold for extremal search
real,             parameter   :: EXTRTHRESH_CONST             = 0.2    !< threshold for factorial decay in extremal search
real,             parameter   :: SNHC2D_INITFRAC              = 0.5    !< initial neighbourhood fraction for 2D SNHC
real,             parameter   :: SNHC2D_DECAY                 = 0.2    !< factorial decay in 2D SNHC
real,             parameter   :: GREEDY_FREQ                  = 0.1    !< frequency of greedy search in refine3D
real,             parameter   :: GLOB_FREQ                    = 0.2    !< frequency of global stoachastic search in  with refine=neigh
real,             parameter   :: LP2SMPDFAC                   = 0.4125 !< low-pass limit scaling constant
real,             parameter   :: LP2SMPDFAC2D                 = 0.4    !< low-pass limit scaling constant
real,             parameter   :: SHC_INPL_TRSHWDTH            = 2.0    !< shift search halfwidht (pixels)ch
integer,          parameter   :: PROB_BETA_TAIL               = 5      !< annealing tail of the probability tables' draws: once the resolution (3D) or the class overlap (2D) stops gaining, the draws ramp geometrically from prob_beta to prob_beta_end over this many iterations and the run ends
real,             parameter   :: PROB_BETA                    = 0.3    !< the probability tables' tempering factor, one for every posterior draw (in-plane, direction, class, neighbourhood): T_eff = PROB_BETA x T, below one hotter; the workflows carry it as prob_beta and the last stage's tail ramps it to 1 (0.3: hotter draws re-derive the poses at every band entry, which the physical posterior is too sharp to do)
integer,          parameter   :: CONT_VIEW_NSPACE             = 1000   !< directions per state in a continuous polar search
real,             parameter   :: PROB_INSERT_WMIN             = 0.01   !< weighted insertion (topk > 1): an extra pose with less than this share of its particle's weight is not inserted: below it the pose adds a gridding insertion for no measurable signal
integer,          parameter   :: INPL_POSTERIOR_BUDGET        = 64     !< quadrature points for posterior-weighted in-plane insertion in probabilistic 2D passes
real,             parameter   :: MC_PATCHSZ                   = 200.   !< recommended patch size (in Angstroms) for motion correction
real,             parameter   :: ENVMSK_FSC_THRESH            = 0.8    !< FSC value after which phase-randomization and FSC correction is applied in enveloppe masking
real,             parameter   :: MAX_SMPD                     = 2.67   !< maximum sampling distance in scaling
real,             parameter   :: TAU_DEFAULT                  = 1.0    !< TAU fudge factor to control strength or regularization [0.5,5] more -> less low-pass effect
real,             parameter   :: CENTHRESH                    = 0.5    ! threshold for performing volume/cavg centering in pixels
real,             parameter   :: MAXCENTHRESH2D               = 3.0    ! max threshold for performing cavg centering in pixels
real,             parameter   :: EXTR_POWER                   = 2.0    ! Exponent of the sampling function during extremal stochastic phase of 2D analysis
real,             parameter   :: POST_EXTR_POWER              = 4.0    ! Exponent of the sampling function after the extremal stochastic phase
! preprocessing constants
real,             parameter   :: FRACTION_DOSE_TARGET_DEFAULT = 1.0    !< EER target fraction dose in e/A2
real,             parameter   :: DFMAX_DEFAULT                = 5.0    !< Default maximum bound for defocus search (microns)
real,             parameter   :: DFMIN_DEFAULT                = 0.2    !< Default minimum bound for defocus search (microns)
real,             parameter   :: LP_CTF_ESTIMATE              = 5.0    !< Default low-pass limit for defocus search (Angstroms)
real,             parameter   :: HP_CTF_ESTIMATE              = 30.0   !< Default high-pass limit for defocus search (Angstroms)
real,             parameter   :: HP_BACKGR_SUBTR              = 400.0  !< High-pass frequency for micrograph background subtraction (Angstroms)
real,             parameter   :: CTFRES_THRESHOLD             = 50.0   !< Ctfres rejection threshold (Angstroms)
real,             parameter   :: ICEFRAC_THRESHOLD            = 1.0    !< Icefrac rejection threshold
real,             parameter   :: ASTIG_THRESHOLD              = 10.0   !< Astigmatism rejection threshold
real,             parameter   :: PICK_LP_DEFAULT              = 20.    !< Picking resolution limit
real,             parameter   :: BOX_EXP_FAC                  = 1.0    !< Multiplication factor box = (moldiam + moldiam * BOXFAC)/smpd
real,             parameter   :: MSK_EXP_FAC                  = 1.2    !< Multiplication factor mskdiam  = smpd * box_for_pick * MSK_EXP_FAC
! integer #/threshold constants
integer,          parameter   :: LPLIM1ITERBOUND              = 5      !< # iteration bound lplim stage 1 (PRIME2D)
integer,          parameter   :: LPLIM3ITERBOUND              = 7      !< # iteration bound lplim stage 2 (PRIME2D)
integer,          parameter   :: MINCLSPOPLIM                 = 5      !< limit for adaptive cluster splitting/spreading (PRIME2D)
integer,          parameter   :: MAXIMGBATCHSZ                = 500    !< max # images in batch
integer,          parameter   :: MAX_EXTRLIM2D                = 15     !< maximum # of iterations for which 2D extremal opt is performed
integer,          parameter   :: NPEAKS_DEFAULT               = 3      !< # of greedy subspace peaks to construct multi-neighborhood search spaces from
integer,          parameter   :: NPEAKS_INPL_DEFAULT          = 10     !< # neighborhood search peaks to refine with L-BFGS
integer,          parameter   :: NSAMPLE_MINMAX_DEFAULT(2)    = [10000,25000] !< default minimum and maximum particle sampling size
integer,          parameter   :: MC_NPATCH                    = 5             !< number of patches in x/y-direction for motion correction
integer,          parameter   :: MC_MINPATCHSZ                = 200           !< Minimum patch size in pixels for motion correction
integer,          parameter   :: MIN_ITERS_SHC                = 5             !< minimum number of iterations of stochastic search
integer,          parameter   :: BATCHTHRSZ                   = 50            !< # of images per thread
! HAC
integer,          parameter   :: LINK_SINGLE                  = 1
integer,          parameter   :: LINK_COMPLETE                = 2
integer,          parameter   :: LINK_AVERAGE                 = 3
! nanoparticles
real,             parameter   :: AMSKLP_NANO                  = 5.
! Graphene
real,             parameter   :: GRAPHENE_BAND1               = 2.14          !< graphene band 1 for omission in score function
real,             parameter   :: GRAPHENE_BAND2               = 1.23          !< graphene band 2 for omission in score function
real,             parameter   :: GRAPHENE_BAND3               = 1.06          !< graphene band 3 (SINGLE graphene subtraction)
! Ice
real,             parameter   :: ICE_BAND1                    = 3.7
real,             parameter   :: ICE_BAND2                    = 1.23
! criterion for even/odd averaging in gold-FSC
real,             parameter   :: FREQ4EOAVG3D                 = 20.           !< Frequencry criterion for eo-averaging in 3D
real,             parameter   :: FSC4EOAVG3D                  = 0.95          !< corr criterion for eo-averaging in 3D
real,             parameter   :: FSC4EOAVG2D                  = 0.7           !< corr criterion for eo-averaging in 2D
integer,          parameter   :: K4EOAVGLB                    = 4             !< Fourier index lower-bound
! qsys related
integer,          parameter   :: QSYS_SUBMISSION_RETRY_LIMIT  = 5
integer,          parameter   :: QSYS_SUBMISSION_RETRY_SLEEP  = 5
integer,          parameter   :: QSYS_SUBMISSION_RETRY_MULTI  = 3
! computer related
integer,          parameter   :: JOB_MEMORY_PER_TASK_DEFAULT  = 16000
integer,          parameter   :: TIME_PER_IMAGE_DEFAULT       = 100           !< seconds
integer,          parameter   :: WALLTIME_DEFAULT             = 172740        !< seconds, 47h59mins
! C-compatible boolean constants
logical(c_bool),  parameter   :: C_FALSE                      = logical(.false.,kind=c_bool)
logical(c_bool),  parameter   :: C_TRUE                       = logical(.true. ,kind=c_bool)
! append SIMPLE_VERSION and SIMPLE_GIT_VERSION strings to simple_defs
#include "SimpleGitVersion.h"
end module simple_defs
