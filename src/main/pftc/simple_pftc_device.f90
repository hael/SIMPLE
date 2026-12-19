!@descr: the polar calculator's port to a device: what the calculator asks of its match on a GPU, in host terms
! The calculator holds one allocatable of the device's type; allocated, the dense fill matches there. Plain arrays of
! default kinds and references as labels: no name of the calculator and none of a GPU library appears here.
module simple_pftc_device
use, intrinsic :: iso_fortran_env, only: int64
use simple_defs,                   only: COSMSKHALFWIDTH
use simple_defs_pftc,              only: PFTC_MATCH_TILE, PFTC_ORDER_TAIL, PFTC_MATCH_NPB, PFTC_MATCH_QCAP, PFTC_MATCH_RN,&
    &PFTC_MATCH_NFLIGHT, PFTC_MATCH_NROWS, PFTC_MATCH_CHUNK_CUT, PFTC_MAP_CENTRING,&
    &PFTC_MAP_CENTRED, PFTC_NMAPS
use simple_gpu_array_device,       only: gpu_array
implicit none

public :: pftc_shift_lattice, pftc_match_setup, pftc_match_source, pftc_match_device
public :: pftc_round_up, pftc_match_rim, pftc_match_domain, pftc_fold_rows, pftc_chunk_blocks, pftc_match_rows_bytes,&
    &pftc_match_chunk_bytes, pftc_match_flight_bytes, pftc_match_alive_chunk_bytes, pftc_match_work_bytes,&
    &pftc_match_resident_bytes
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
! come with their least losses), the pairs refined a particle over all states, the lattices, and the largest
! batch the pass holds on the device (nheld particles in held_bytes; none: the terms come by gather)
type :: pftc_match_setup
    type(pftc_shift_lattice), allocatable :: maps(:)
    integer(int64)                        :: held_bytes = 0_int64
    integer                               :: pftsz      = 0
    integer                               :: kfromto(2) = 0
    integer                               :: box        = 0
    integer                               :: nspace     = 0
    integer                               :: nstates    = 1
    integer                               :: nper       = 0
    integer                               :: projs_ns   = 0
    integer                               :: nheld      = 0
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

    ! n rounded up to a multiple of m
    pure integer function pftc_round_up( n, m )
        integer, intent(in) :: n, m
        pftc_round_up = m * ((n + m - 1) / m)
    end function pftc_round_up

    ! the references' outer radius in pixels of the box the shifts are measured in: the mask's soft edge on the cropped
    ! box
    pure real function pftc_match_rim( msk_crop, box_crop, box )
        real,    intent(in) :: msk_crop
        integer, intent(in) :: box_crop, box
        pftc_match_rim = min(0.5, (msk_crop + COSMSKHALFWIDTH) / real(box_crop)) * real(box)
    end function pftc_match_rim

    ! The truncated domain of the nkb shells from kfrom, under the rim of a ring of pftsz in a box of half-width box2:
    ! each bin's first shell (from 0) and its entries' start
    pure subroutine pftc_match_domain( pftsz, rim, box2, kfrom, nkb, nb, koff, kmin )
        integer,              intent(in)  :: pftsz, kfrom, nkb
        real,                 intent(in)  :: rim, box2
        integer,              intent(out) :: nb
        integer, allocatable, intent(out) :: koff(:), kmin(:)
        integer :: b, k, n
        nb = top_order(kfrom + nkb - 1) + 1
        allocate(koff(nb+1), kmin(nb))
        koff(1) = 0
        do b = 0, nb - 1
            n         = 0
            kmin(b+1) = nkb
            do k = 0, nkb - 1
                if( b <= top_order(kfrom + k) )then
                    if( n == 0 ) kmin(b+1) = k
                    n = n + 1
                endif
            enddo
            koff(b+2) = koff(b+1) + n
        enddo

    contains

        ! the highest angular order kept on shell kshell: a density within the rim has the orders up to its rim's phase
        ! there, and past them falls off as an Airy function
        pure integer function top_order( kshell )
            integer, intent(in) :: kshell
            real :: x
            x         = acos(-1.) * real(kshell) * rim / box2
            top_order = min(pftsz, int(x + PFTC_ORDER_TAIL * (0.5*x)**(1./3.)) + 1)
        end function top_order

    end subroutine pftc_match_domain

    ! the rows of a fold table over nb bins: padded to 8, and to 16 where it is not weighted
    pure integer function pftc_fold_rows( nb, weighted )
        integer, intent(in) :: nb
        logical, intent(in) :: weighted
        pftc_fold_rows = pftc_round_up((nb + 1) / 2, 8)
        if( .not. weighted ) pftc_fold_rows = pftc_round_up(pftc_fold_rows, 16)
    end function pftc_fold_rows

    ! the blocks of a chunk of the screen on s shifts and nms fold rows, cut to PFTC_MATCH_CHUNK_CUT of its rows: a
    ! whole pool of all r references always fits
    pure integer function pftc_chunk_blocks( r, s, nms )
        integer, intent(in) :: r, s, nms
        pftc_chunk_blocks = max(r / PFTC_MATCH_RN, min(512, int(PFTC_MATCH_CHUNK_CUT / (16_int64 * int(s, int64) *&
            &int(PFTC_MATCH_RN, int64) * int(nms, int64)))))
    end function pftc_chunk_blocks

    ! the bytes of a tile's rows: its particles' transforms, their entries and power terms, the sums against the r
    ! references in nm fold rows, and the rows
    pure integer(int64) function pftc_match_rows_bytes( pftsz, nk, ne, nm, r )
        integer, intent(in) :: pftsz, nk, ne, nm, r
        pftc_match_rows_bytes = int(PFTC_MATCH_TILE, int64) * (12_int64 * int(pftsz, int64) * int(nk, int64) +&
            &8_int64 * int(ne, int64) + 8_int64 * int(nk * PFTC_MATCH_NPB, int64) + 16_int64 * int(r, int64) * int(nm, int64) +&
            &28_int64 * int(r, int64))
    end function pftc_match_rows_bytes

    ! the bytes of a chunk of the screen on a lattice of s shifts whose band has ne entries, in nblk blocks of nms fold
    ! rows, with npair refined pairs a particle
    pure integer(int64) function pftc_match_chunk_bytes( s, ne, nblk, nms, npair )
        integer, intent(in) :: s, ne, nblk, nms, npair
        pftc_match_chunk_bytes = 8_int64 * int(s, int64) * int(PFTC_MATCH_QCAP, int64) * int(ne, int64) +&
            &16_int64 * int(s, int64) * int(nblk * PFTC_MATCH_RN, int64) * int(nms, int64) +&
            &int(nblk * PFTC_MATCH_RN, int64) * int(8 * PFTC_MATCH_NPB + 32, int64) +&
            &32_int64 * int(max(1, npair), int64) * int(PFTC_MATCH_QCAP, int64)
    end function pftc_match_chunk_bytes

    ! the work in flight beside a batch of held bytes the device holds for the match: the batch, the rows of the
    ! tiles alive at once (each takes the batch's bytes once more for its terms) and nflight chunks of the screen
    pure integer(int64) function pftc_match_flight_bytes( rows_bytes, chunk_bytes, nflight, held )
        integer(int64), intent(in) :: rows_bytes, chunk_bytes, held
        integer,        intent(in) :: nflight
        pftc_match_flight_bytes = held + int(PFTC_MATCH_NROWS, int64) * (rows_bytes + held) +&
            &int(nflight, int64) * chunk_bytes
    end function pftc_match_flight_bytes

    ! the bytes a chunk of the screen holds at most, from each lattice's chunk (zero: no lattice): a centred tile's
    ! chunk holds the centring lattice's arrays beside its own, every other tile's its lattice's alone
    pure integer(int64) function pftc_match_alive_chunk_bytes( chunks ) result( nbytes )
        integer(int64), intent(in) :: chunks(PFTC_NMAPS)
        integer :: imap
        nbytes = 0_int64
        do imap = 1, PFTC_NMAPS
            if( imap == PFTC_MAP_CENTRING ) cycle
            if( imap == PFTC_MAP_CENTRED )then
                nbytes = max(nbytes, chunks(imap) + chunks(PFTC_MAP_CENTRING))
            else
                nbytes = max(nbytes, chunks(imap))
            endif
        enddo
    end function pftc_match_alive_chunk_bytes

    ! The work in flight of setup's pass with every chunk of the screen in flight and no held batch: the most the
    ! device's load counts against its budget's work share
    pure integer(int64) function pftc_match_work_bytes( setup ) result( nbytes )
        type(pftc_match_setup), intent(in) :: setup
        integer, allocatable :: koff(:), kmin(:)
        integer(int64) :: chunks(PFTC_NMAPS)
        integer        :: nk, nb, ne, r, imap, nbm, s, nms
        real           :: box2
        box2 = real(setup%box / 2)
        nk   = setup%kfromto(2) - setup%kfromto(1) + 1
        r    = pftc_round_up(setup%nspace * setup%nstates, PFTC_MATCH_RN)
        call pftc_match_domain(setup%pftsz, setup%rim, box2, setup%kfromto(1), nk, nb, koff, kmin)
        ne     = koff(nb+1)
        chunks = 0_int64
        if( allocated(setup%maps) )then
            do imap = 1, size(setup%maps)
                if( setup%maps(imap)%nsh < 1 ) cycle
                call pftc_match_domain(setup%pftsz, setup%rim, box2, setup%kfromto(1),&
                    &setup%maps(imap)%kstop - setup%kfromto(1) + 1, nbm, koff, kmin)
                s            = pftc_round_up(setup%maps(imap)%nsh, 16)
                nms          = pftc_fold_rows(nbm, .true.)
                chunks(imap) = pftc_match_chunk_bytes(s, koff(nbm+1), pftc_chunk_blocks(r, s, nms), nms,&
                    &setup%nper * setup%nstates)
            enddo
        endif
        nbytes = pftc_match_flight_bytes(pftc_match_rows_bytes(setup%pftsz, nk, ne, pftc_fold_rows(nb, .true.), r),&
            &pftc_match_alive_chunk_bytes(chunks), PFTC_MATCH_NFLIGHT, 0_int64)
    end function pftc_match_work_bytes

    ! The bytes setup's pass holds resident on the device: both halves' references on the band, their spectra on the
    ! truncated domain, their powers, and their copy for the screen on the widest band a lattice screens
    pure integer(int64) function pftc_match_resident_bytes( setup ) result( nbytes )
        type(pftc_match_setup), intent(in) :: setup
        integer, allocatable :: koff(:), kmin(:)
        integer :: nk, nkh, nb, ne, eh, r, imap
        real    :: box2
        box2 = real(setup%box / 2)
        nk   = setup%kfromto(2) - setup%kfromto(1) + 1
        r    = pftc_round_up(setup%nspace * setup%nstates, PFTC_MATCH_RN)
        call pftc_match_domain(setup%pftsz, setup%rim, box2, setup%kfromto(1), nk, nb, koff, kmin)
        ne  = koff(nb+1)
        nkh = 1
        if( allocated(setup%maps) )then
            do imap = 1, size(setup%maps)
                if( setup%maps(imap)%nsh > 0 ) nkh = max(nkh, setup%maps(imap)%kstop - setup%kfromto(1) + 1)
            enddo
        endif
        nkh = min(nkh, nk)
        call pftc_match_domain(setup%pftsz, setup%rim, box2, setup%kfromto(1), nkh, nb, koff, kmin)
        eh  = koff(nb+1) + PFTC_MATCH_NPB * nkh
        nbytes = 2_int64 * 8_int64 * int(r, int64) * (int(setup%pftsz, int64) * int(nk, int64) + int(ne, int64) +&
            &int(nk * PFTC_MATCH_NPB, int64) + int(eh, int64))
    end function pftc_match_resident_bytes

end module simple_pftc_device
