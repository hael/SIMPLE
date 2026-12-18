!@descr: the polar calculator's port to a device: what the calculator asks of its match on a GPU, in host terms
! The calculator holds one allocatable of the device's type; allocated, the dense fill matches there. Plain arrays of
! default kinds and references as labels: no name of the calculator and none of a GPU library appears here.
module simple_pftc_device
use simple_gpu_array_device, only: gpu_array
implicit none

public :: pftc_shift_lattice, pftc_match_setup, pftc_match_source, pftc_match_device
public :: PFTC_POOL_STATE_CAP
private

! A particle's pool holds at most this many references a state
integer, parameter :: PFTC_POOL_STATE_CAP = 4096

! One lattice of shifts for the screen of a kind of particle: its shifts in the particle's axes (pixels of the
! box the shifts are measured in), the origin first, on the band up to shell kstop; with each shift the log of its
! cell's area and the log of the count of cells it stands for
type :: pftc_shift_lattice
    real, allocatable :: sh(:,:)          ! (2, nsh)
    real, allocatable :: logarea(:)       ! (nsh)
    real, allocatable :: logmult(:)       ! (nsh)
    integer           :: nsh        = 0
    integer           :: kstop      = 0
    integer           :: nfives     = 1   ! the fit's first rotations, in fives
    real              :: step       = 0.  ! the distance of neighbours
    real              :: fit_radius = 0.  ! a fitted shift stays within it
    real              :: centre_max = -1. ! a centring lattice draws its centre in to this; negative: not one
end type pftc_shift_lattice

! What a pass loads once for the match of its batches: the rings and the band, the box the shifts are measured
! in, the references' outer radius in that box's pixels, the references as nspace directions by nstates states,
! the pairs refined a particle and state (none: a pass of rows alone, whose tiles name no lattice and whose rows
! come with their least losses), the pairs refined a particle over all states, and the lattices
type :: pftc_match_setup
    type(pftc_shift_lattice), allocatable :: maps(:)
    integer                               :: pftsz      = 0
    integer                               :: kfromto(2) = 0
    integer                               :: box        = 0
    integer                               :: nspace     = 0
    integer                               :: nstates    = 1
    integer                               :: nper       = 0
    integer                               :: projs_ns   = 0
    real                                  :: rim        = 0.
end type pftc_match_setup

! The host's side of a match: the device asks it for a tile's particles and hands it the tile's results, each
! tile's rows once and its refined pairs in chunks of its particles
type, abstract :: pftc_match_source
  contains
    procedure(source_labels_port),     deferred :: labels
    procedure(source_gather_port),     deferred :: gather
    procedure(source_take_rows_port),  deferred :: take_rows
    procedure(source_take_pairs_port), deferred :: take_pairs
    procedure                                   :: held => source_held_none
end type pftc_match_source

! The calculator's match on a device: a pass's references and lattices loaded once, then batches matched as
! tiles, from rows to refined pairs without a step on the host
type, abstract :: pftc_match_device
  contains
    procedure(match_load_port),     deferred :: load
    procedure(match_port),          deferred :: match
    procedure(match_describe_port), deferred :: describe
    procedure(match_kill_port),     deferred :: kill
    procedure                                :: hold      => match_hold_none
    procedure                                :: residuals => match_residuals_none
end type pftc_match_device

abstract interface

    ! the calculator's labels of the n particles of tile itile
    subroutine source_labels_port( self, itile, n, iptcls )
        import :: pftc_match_source
        class(pftc_match_source), intent(inout) :: self
        integer,                  intent(in)    :: itile, n
        integer,                  intent(out)   :: iptcls(n)
    end subroutine source_labels_port

    ! Tile itile's n particles on the band's nk shells: x (2, pftsz, nk, :) the real and imaginary parts of -2 w X CTF,
    ! wc (pftsz, nk, :) w CTF^2, w the shell's weight of the particle's half; scalars (:, :) each particle's numbers
    ! and variates (:, :) its unit variate for every reference, negative for a reference the particle is not scored
    ! against: that pair gets no row and no place in the pool. Slots past n are the caller's to fill
    subroutine source_gather_port( self, itile, n, x, wc, scalars, variates )
        import :: pftc_match_source
        class(pftc_match_source), intent(inout) :: self
        integer,                  intent(in)    :: itile, n
        real,                     intent(inout) :: x(:,:,:,:), wc(:,:,:), scalars(:,:), variates(:,:)
    end subroutine source_gather_port

    ! tile itile's rows: every pair's drawn loss and rotation (references, particles), the size of each particle's
    ! pool in every state (states, particles), and in a pass of rows alone every pair's least loss over the
    ! rotations (lows; of no particle otherwise). A pair without a row has an infinite loss
    subroutine source_take_rows_port( self, itile, n, dists, irots, lows, npool )
        import :: pftc_match_source
        class(pftc_match_source), intent(inout) :: self
        integer,                  intent(in)    :: itile, n
        real,                     intent(in)    :: dists(:,:), lows(:,:)
        integer,                  intent(in)    :: irots(:,:), npool(:,:)
    end subroutine source_take_rows_port

    ! the refined pairs of n particles of tile itile, particle ip(i) of the tile: pairs (:, :, i), a record a pair
    subroutine source_take_pairs_port( self, itile, n, ip, pairs )
        import :: pftc_match_source
        class(pftc_match_source), intent(inout) :: self
        integer,                  intent(in)    :: itile, n, ip(:)
        real,                     intent(in)    :: pairs(:,:,:)
    end subroutine source_take_pairs_port

    ! The pass's set-up replaces what the device holds: ang (2, pftsz, nk) the phase of every ring position a pixel of
    ! shift along x and y, refs (pftsz, nk, nrefs, 2) the references of the even and the odd half on the band, in the
    ! table's order. status 0: loaded; otherwise the device holds nothing and message says why
    subroutine match_load_port( self, setup, ang, refs, status, message )
        import :: pftc_match_device, pftc_match_setup
        class(pftc_match_device),      intent(inout) :: self
        type(pftc_match_setup),        intent(in)    :: setup
        real,                          intent(in)    :: ang(:,:,:)
        complex,                       intent(in)    :: refs(:,:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine match_load_port

    ! Matches ntiles tiles of the source against the loaded set-up; tiles holds a record a tile. The source's
    ! calls come from the calling thread, in no promised order. status 0, or message says what was refused
    subroutine match_port( self, ntiles, tiles, source, status, message )
        import :: pftc_match_device, pftc_match_source
        class(pftc_match_device),      intent(inout) :: self
        integer,                       intent(in)    :: ntiles, tiles(:,:)
        class(pftc_match_source),      intent(inout) :: source
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine match_port

    function match_describe_port( self ) result( line )
        import :: pftc_match_device
        class(pftc_match_device), intent(in) :: self
        character(len=:), allocatable :: line
    end function match_describe_port

    subroutine match_kill_port( self )
        import :: pftc_match_device
        class(pftc_match_device), intent(inout) :: self
    end subroutine match_kill_port

end interface

contains

    ! Where a device left tile itile's n particles: pft and ctf point at the holders of their transforms and transfer
    ! magnitudes (nkh shells from the band's first), slots are their places there from 1 and weights the band's
    ! shell weights of the tile's half; gather then hands over no terms. Not associated: the terms come by gather
    subroutine source_held_none( self, itile, n, pft, ctf, nkh, slots, weights )
        class(pftc_match_source),  intent(inout) :: self
        integer,                   intent(in)    :: itile, n
        class(gpu_array), pointer, intent(out)   :: pft, ctf
        integer,                   intent(out)   :: nkh, slots(n)
        real,                      intent(out)   :: weights(:)
        pft     => null()
        ctf     => null()
        nkh     = 0
        slots   = 0
        weights = 0.
    end subroutine source_held_none

    ! The host's transforms of n particles (pftsz, nk, n) and their transfer magnitudes put on the device in
    ! holders, for the calls that take particles held there. A device without that form refuses
    subroutine match_hold_none( self, n, pfts, ctfs, pft, ctf, status, message )
        class(pftc_match_device),      intent(inout) :: self
        integer,                       intent(in)    :: n
        complex,                       intent(in)    :: pfts(:,:,:)
        real,                          intent(in)    :: ctfs(:,:,:)
        class(gpu_array), allocatable, intent(inout) :: pft, ctf
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        status  = 1
        message = 'this device holds no particles'
    end subroutine match_hold_none

    ! The residuals of n poses of particles held on the device (pft and ctf, of nkh shells from the band's first):
    ! pose i is the particle in place slots(i) (from 1) of half halves(i) (1 even, 2 odd) against the loaded
    ! reference irefs(i) of the table at grid rotation irots(i), the reference shifted by shifts(:,i) in its own
    ! axes. resid (nk, n): per shell of the band, sum_p |CTF Rot(S A) - X|^2 / (2 pftsz). A device without that
    ! form refuses
    subroutine match_residuals_none( self, pft, ctf, nkh, n, slots, halves, irefs, irots, shifts, resid, status, message )
        class(pftc_match_device),      intent(inout) :: self
        class(gpu_array),              intent(in)    :: pft, ctf
        integer,                       intent(in)    :: nkh, n, slots(n), halves(n), irefs(n), irots(n)
        real,                          intent(in)    :: shifts(2,n)
        real,                          intent(out)   :: resid(:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        status  = 1
        message = 'this device takes no residuals'
        resid   = 0.
    end subroutine match_residuals_none

end module simple_pftc_device
