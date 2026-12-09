!@descr: type and enumerator definitions
module simple_type_defs
use simple_defs,   only: SP, DP, TWOPI, DTWOPI
use simple_string, only: string
implicit none

interface canonical_phshift
    module procedure canonical_phshift_sp, canonical_phshift_dp
end interface canonical_phshift

! CTF flag type
enum, bind(c)
    enumerator :: ENUM_CTFFLAG = -1
    enumerator :: CTFFLAG_NO   = 0, CTFFLAG_YES = 1, CTFFLAG_FLIP = 2
end enum

! Objective function type
enum, bind(c)
    enumerator :: ENUM_OBJFUN = -1
    enumerator :: OBJFUN_CC   = 0, OBJFUN_EUCLID = 1
end enum

! oritype enumeration
enum, bind(c)
    enumerator :: ENUM_ORISEG  = 0
    enumerator :: MIC_SEG      = 1,  STK_SEG     = 2,  PTCL2D_SEG  = 3, CLS2D_SEG  = 4
    enumerator :: CLS3D_SEG    = 5,  PTCL3D_SEG  = 6,  OUT_SEG     = 7, OPTICS_SEG = 8
    enumerator :: PROJINFO_SEG = 11, JOBPROC_SEG = 12, COMPENV_SEG = 13
end enum
integer(kind=kind(ENUM_ORISEG)), parameter :: GENERIC_SEG = PTCL3D_SEG

! weighting methods enumeration
enum, bind(c)
    enumerator :: ENUM_WCRIT        = 0
    enumerator :: RANK_SUM_CRIT     = 1
    enumerator :: RANK_CEN_CRIT     = 2
    enumerator :: RANK_EXP_CRIT     = 3
    enumerator :: RANK_INV_CRIT     = 4
    enumerator :: CORRW_CRIT        = 5
    enumerator :: CORRW_ZSCORE_CRIT = 6
    enumerator :: UNIFORM_CRIT      = 7
end enum

! specimen centering method enumeration
enum, bind(c)
    enumerator :: ENUM_CENTYPE = -1
    enumerator :: MASS_CEN     = 0, SEG_CEN = 1, PARAMS_CEN = 2
end enum

! export (to STAR) type enumeration
! enum, bind(c)
!     enumerator :: ENUM_STARTYPE = 0
!     enumerator :: MOV_STAR = 1, MIC_STAR = 2, STK_STAR = 3, PTCL_STAR = 4, CLSAVG_STAR = 5, OUT_STAR = 6
!     enumerator :: PROJINFO_STAR = 7
! end enum
! integer(kind=kind(ENUM_STARTYPE)), parameter :: GENERIC_STAR = PTCL_STAR

! type for CTF parameters
type ctfparams
    integer(kind(ENUM_CTFFLAG)) :: ctfflag       = CTFFLAG_YES
    real                        :: smpd          = 0.
    real                        :: kv            = 0.
    real                        :: cs            = 0.
    real                        :: fraca         = 0.
    real                        :: dfx           = 0.
    real                        :: dfy           = 0.
    real                        :: angast        = 0.
    real                        :: phshift       = 0.
    logical                     :: l_fit_phshift = .false. !< fit phase shift during CTF estimation (runtime policy)
end type ctfparams

! type for CTF parameters
type ctfvars
    real :: smpd    = 0.
    real :: kv      = 0.
    real :: cs      = 0.
    real :: wl      = 0.
    real :: amp_contr_const
    real :: dfx     = 0.
    real :: dfy     = 0.
    real :: angast  = 0.
    real :: phshift = 0. !< canonical additive CTF phase shift in [0,2pi), radians
end type ctfvars

type stats_struct
    real :: avg  = 0.
    real :: med  = 0.
    real :: sdev = 0.
    real :: maxv = 0.
    real :: minv = 0.
end type stats_struct

!> Planes are stored on the native lattice, k<=0 only: index (h,k) holds the padded sample
!! (h*OSMPL_PAD_FAC, k*OSMPL_PAD_FAC); frlims are the padded limits the samples were taken from.
type fplane_type
    complex, allocatable :: cmplx_plane(:,:)    !< Reconstruction numerator or whitened observation
    real,    allocatable :: ctfsq_plane(:,:)    !< CTF normalization or squared forward transfer
    complex, allocatable :: transfer_plane(:,:) !< Optional forward transfer applied to model projections
    integer              :: frlims(3,2) = 0     !< Redundant (padded) Fourier limits
    real                 :: shconst(3)  = 0.    !< memoized constants for origin shifting
    integer              :: nyq         = 0     !< Nyqvist Fourier index
end type fplane_type

type inpl_struct
    real    :: e3         = 0., x = 0., y = 0., corr = 0.
    logical :: l_mirr     = .false.
    integer :: find_fsc05 = 0
end type inpl_struct

type clust_inpl
    type(inpl_struct), allocatable :: params(:)
end type clust_inpl

type clust_info
    integer          :: nptcls      = 0
    integer          :: pop         = 0
    integer          :: good_bad    = 0
    integer          :: scoreclust  = 0
    type(clust_inpl) :: algninfo
    real             :: res         = 0.
    real             :: euclid      = 0.
    real             :: homogeneity = 0.
    real             :: resscore    = 0.
    real             :: clustscore  = 0.
    real             :: jointscore  = 0.
    real             :: icescore    = 0.
end type clust_info

! type for particle reference relation in eul_prob_tab
type ptcl_ref
    integer :: pind   = 0, iproj = 0, inpl = 0, istate=0, icls=0, npeaks = 0
    real    :: dist   = 0., x = 0., y = 0., frac = 100.
    real    :: sdev   = -1. !< the shift's posterior width at the assigned pose (px; below zero: none measured)
    logical :: has_sh = .false.
end type ptcl_ref

type lp_crop_inf
    real    :: lp          = 0., smpd_crop=0., scale=1., trslim=0., frc_crit=0.
    integer :: box_crop = 0
    logical :: l_autoscale = .false., l_lpset=.false.
end type lp_crop_inf

!> the particles of one class, in index order; ranked by a score (best first, scores in ccs) only for
!! the selection tools; group > 0 is the class-average group of balance=cavg sampling, 0 makes the
!! class its own group
type class_sample
    integer              :: clsind = 0, pop = 0, nsample = 0, group = 0
    integer, allocatable :: pinds(:)
    real,    allocatable :: ccs(:)
end type class_sample

type :: sigma_array
    type(string)      :: fname
    real, allocatable :: sigma2(:,:)
end type sigma_array

contains

    ! The CTF is sin(chi + amp_contr_const + phshift), so shifting the phase by pi
    ! negates the transfer function. Canonicalization must therefore be modulo 2*pi,
    ! which is a true identity, and never modulo pi, which silently flips the sign.
    ! Power-spectrum fitting only determines the phase modulo pi; the remaining
    ! branch is fixed by the estimator's search window, not by this reduction.
    pure elemental real(SP) function canonical_phshift_sp( phshift ) result( canonical )
        real(SP), intent(in) :: phshift
        canonical = modulo(phshift, TWOPI)
    end function canonical_phshift_sp

    pure elemental real(DP) function canonical_phshift_dp( phshift ) result( canonical )
        real(DP), intent(in) :: phshift
        canonical = modulo(phshift, DTWOPI)
    end function canonical_phshift_dp

    pure integer(kind(ENUM_CENTYPE)) function get_centype( str )
        character(len=*), intent(in) :: str
        select case(trim(str))
            case('mass')
                get_centype = MASS_CEN
            case('seg')
                get_centype = SEG_CEN
            case('params')
                get_centype = PARAMS_CEN
            case default
                get_centype = ENUM_CENTYPE
        end select
    end function get_centype

end module simple_type_defs
