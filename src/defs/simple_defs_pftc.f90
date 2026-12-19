!@descr: constants of the polar Fourier calculator that its host code and its device code share
module simple_defs_pftc
use simple_defs, only: sp, dp, TINY
implicit none
private

public :: REF_EVEN, REF_ODD, N_REF_PARITIES
public :: PFTC_DIST_INVALID, PFTC_DIST_VALID_BELOW, PFTC_DIST_CEILING
public :: PFTC_JOINT_INPL_SCREEN_CUT
public :: PFTC_MAP_WINDOW, PFTC_MAP_DISK, PFTC_MAP_CENTRED, PFTC_MAP_CENTRING, PFTC_NMAPS
public :: PFTC_SCREEN_SPACING, PFTC_SCREEN_MAX_SHIFTS, PFTC_SCREEN_MIN_SHIFTS, PFTC_SCREEN_ROT_STRIDE
public :: PFTC_MATCH_TILE, PFTC_TILE_HALF, PFTC_TILE_MAP, PFTC_TILE_CENTRING, PFTC_TILE_COUNT, PFTC_NTILE
public :: PFTC_MATCH_NPB, PFTC_MATCH_QCAP, PFTC_MATCH_RN, PFTC_MATCH_NFLIGHT, PFTC_MATCH_NROWS, PFTC_MATCH_CHUNK_CUT
public :: PFTC_NSCALARS, PFTC_SC_ROWS_NORM, PFTC_SC_TEMP, PFTC_SC_FIT_NORM, PFTC_SC_BAND, PFTC_SC_CENTRING
public :: PFTC_NPAIR, PFTC_PAIR_LOSS, PFTC_PAIR_ROT, PFTC_PAIR_X, PFTC_PAIR_Y, PFTC_PAIR_REF, PFTC_PAIR_WIDTH, PFTC_PAIR_NODE,&
    &PFTC_PAIR_SCREEN, PFTC_PAIR_NODE_BASE
public :: PFTC_FIT_NODE_STEP, PFTC_FIT_QUAD_REACH, PFTC_FIT_STEP_REACH, PFTC_FIT_NPASS, PFTC_FIT_MAX_FIVES, PFTC_ORDER_TAIL

! the references' halves: the index of the even and of the odd half in the calculator's reference arrays
integer,  parameter :: REF_EVEN                   = 1
integer,  parameter :: REF_ODD                    = 2
integer,  parameter :: N_REF_PARITIES             = 2
! a Euclidean distance above the ceiling -log(TINY) is invalid; an invalid distance is set to the largest real,
! and a distance is valid when it is finite and below a tenth of that
real(sp), parameter :: PFTC_DIST_INVALID          = huge(1._sp)
real(sp), parameter :: PFTC_DIST_VALID_BELOW      = 0.1 * huge(1._sp)
real(dp), parameter :: PFTC_DIST_CEILING          = -log(real(TINY, dp))
! the joint in-plane screen's rows: a cell this many nats below the physical peak weighs nothing (the shift map's cut)
real(sp), parameter :: PFTC_JOINT_INPL_SCREEN_CUT = 40.
! The device's match of a batch. A particle's shifts are screened on one of four lattices: the window of the
! pass's shift range; the disk of its prior where that is wider; the window about a centre found first; and the
! coarse lattice over the disk that finds that centre
integer,  parameter :: PFTC_MAP_WINDOW            = 1
integer,  parameter :: PFTC_MAP_DISK              = 2
integer,  parameter :: PFTC_MAP_CENTRED           = 3
integer,  parameter :: PFTC_MAP_CENTRING          = 4
integer,  parameter :: PFTC_NMAPS                 = 4
! the screen's lattices are hexagonal, their neighbours this fraction of the wavelength of the band's last shell
! apart; a window's band is the widest whose lattice keeps to the largest count; a lattice of fewer than the least
! count takes its radius as its spacing; the screen scores every stride-th grid rotation
real(sp), parameter :: PFTC_SCREEN_SPACING        = 0.36
integer,  parameter :: PFTC_SCREEN_MAX_SHIFTS     = 96
integer,  parameter :: PFTC_SCREEN_MIN_SHIFTS     = 7
integer,  parameter :: PFTC_SCREEN_ROT_STRIDE     = 2
! the fit of a screened pair: nine nodes this fraction of the lattice's spacing apart at up to three fives of grid
! rotations, a quadratic whose step stays within its reach of a node, then passes of one bounded step each
real(sp), parameter :: PFTC_FIT_NODE_STEP         = 0.5
real(sp), parameter :: PFTC_FIT_QUAD_REACH        = 0.75
real(sp), parameter :: PFTC_FIT_STEP_REACH        = 0.5
integer,  parameter :: PFTC_FIT_NPASS             = 2
integer,  parameter :: PFTC_FIT_MAX_FIVES         = 3
! a tile is a run of at most this many particles of one half and one lattice; its record: the half (1 even, 2 odd),
! its lattice, the centring lattice screened first (0: none), its particles
integer,  parameter :: PFTC_MATCH_TILE            = 64
integer,  parameter :: PFTC_TILE_HALF             = 1
integer,  parameter :: PFTC_TILE_MAP              = 2
integer,  parameter :: PFTC_TILE_CENTRING         = 3
integer,  parameter :: PFTC_TILE_COUNT            = 4
integer,  parameter :: PFTC_NTILE                 = 4
! the matching device's sizes: the even orders of the power term (0, 2 .. 16), the particles a chunk of the screen at
! most, the references a block of any sums, the chunks of the screen in flight at most, the tiles whose rows are
! alive at once, and the bytes of a chunk's rows the blocks of a chunk are cut to
integer,  parameter :: PFTC_MATCH_NPB             = 9
integer,  parameter :: PFTC_MATCH_QCAP            = 32
integer,  parameter :: PFTC_MATCH_RN              = 32
integer,  parameter :: PFTC_MATCH_NFLIGHT         = 3
integer,  parameter :: PFTC_MATCH_NROWS           = 2
integer,  parameter :: PFTC_MATCH_CHUNK_CUT       = 64000000
! a particle's scalars: the rows' normalisation 1 / (2 nrots wsqsum), its temperature under prob_beta, the fit's
! normalisation 1 / wsqsum; then four of its lattice's band and four of the centring band: the normalisation of the
! rows, the temperature under prob_beta, the physical temperature, the prior's weight
integer,  parameter :: PFTC_NSCALARS              = 16
integer,  parameter :: PFTC_SC_ROWS_NORM          = 1
integer,  parameter :: PFTC_SC_TEMP               = 2
integer,  parameter :: PFTC_SC_FIT_NORM           = 3
integer,  parameter :: PFTC_SC_BAND               = 5
integer,  parameter :: PFTC_SC_CENTRING           = 9
! a refined pair's record: its loss, grid rotation, shift in the particle's axes, reference of the table (0: none),
! the width of its shift's posterior, the screen's mode (rotation from 0 times the base plus the lattice's shift
! from 0) and the screen's loss there
integer,  parameter :: PFTC_NPAIR                 = 8
integer,  parameter :: PFTC_PAIR_LOSS             = 1
integer,  parameter :: PFTC_PAIR_ROT              = 2
integer,  parameter :: PFTC_PAIR_X                = 3
integer,  parameter :: PFTC_PAIR_Y                = 4
integer,  parameter :: PFTC_PAIR_REF              = 5
integer,  parameter :: PFTC_PAIR_WIDTH            = 6
integer,  parameter :: PFTC_PAIR_NODE             = 7
integer,  parameter :: PFTC_PAIR_SCREEN           = 8
integer,  parameter :: PFTC_PAIR_NODE_BASE        = 4096
! a ring's angular orders are kept to this many Airy widths past the phase of the references' rim
real(sp), parameter :: PFTC_ORDER_TAIL            = 6.

end module simple_defs_pftc
