!@descr: test fixture: the calculator's matching port implemented on the host with the double-precision reference
! pftc_match_device_host stands in for the GPU device behind the same port: rows with their keyed draws, pools,
! centres, screens, the best pairs and their fits, each by the reference's direct sums. What drives a matching
! device runs on it in every build; a device is measured against it stage by stage.
module simple_test_pftc_match_fixture
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf, ieee_is_finite
use simple_defs,                   only: sp, dp
use simple_defs_pftc,              only: PFTC_NTILE, PFTC_MAP_CENTRED, PFTC_MAP_CENTRING, PFTC_MATCH_TILE, PFTC_TILE_HALF, PFTC_TILE_MAP, PFTC_TILE_CENTRING, PFTC_TILE_COUNT,&
    &PFTC_NSCALARS, PFTC_SC_TEMP, PFTC_SC_BAND, PFTC_SC_CENTRING, PFTC_NPAIR, PFTC_PAIR_LOSS, PFTC_PAIR_ROT, PFTC_PAIR_X,&
    &PFTC_PAIR_Y, PFTC_PAIR_REF, PFTC_PAIR_WIDTH, PFTC_PAIR_NODE, PFTC_PAIR_SCREEN, PFTC_PAIR_NODE_BASE
use simple_pftc_device,            only: pftc_match_device, pftc_match_setup, pftc_match_source, pftc_shift_lattice
use simple_polarft_calc,           only: polarft_calc
use simple_gpu_array_device,       only: gpu_array
use simple_test_pftc_ref_fixture,  only: pftc_reference, reference_draw, reference_pool
implicit none

public :: pftc_match_device_host, match_record, match_agreement, compare_match_records
public :: pftc_match_device_plant, MATCH_PLANT_NONE, MATCH_PLANT_CUTOFF, MATCH_PLANT_SPACING, MATCH_PLANT_SHIFT_SCALE
private

type, extends(pftc_match_device) :: pftc_match_device_host
    private
    class(polarft_calc), pointer     :: calc => null()      ! the calculator whose particles are matched
    type(pftc_match_setup)           :: setup
    real,                allocatable :: sigma2(:,:)         ! the two spectra, from the calculator's weights
    integer                          :: nloads    = 0
    logical                          :: l_refuse  = .false. ! refuse every load, as a device without room would
    integer                          :: ref_plant = 0       ! an error planted in the reference it answers with
    logical                          :: l_loaded  = .false.
  contains
    procedure :: new
    procedure :: load
    procedure :: match
    procedure :: describe
    procedure :: kill
    procedure :: get_nloads
    procedure :: get_setup
    procedure :: set_ref_plant
end type pftc_match_device_host

! the errors a test plants between the calculator and a device, to show that its comparisons can fail
integer, parameter :: MATCH_PLANT_NONE        = 0
integer, parameter :: MATCH_PLANT_CUTOFF      = 1 ! the references' rim taken on the uncropped box
integer, parameter :: MATCH_PLANT_SPACING     = 2 ! the window's lattice at twice its spacing
integer, parameter :: MATCH_PLANT_SHIFT_SCALE = 3 ! the shifts' phases not scaled to the crop

! a device behind the port with one error planted in what the port hands it at the load
type, extends(pftc_match_device) :: pftc_match_device_plant
    private
    class(pftc_match_device), allocatable :: inner
    integer                               :: plant = MATCH_PLANT_NONE
    real                                  :: crop  = 1. ! the cropped box over the box
  contains
    procedure :: new      => new_plant
    procedure :: load     => load_plant
    procedure :: match    => match_plant
    procedure :: describe => describe_plant
    procedure :: kill     => kill_plant
end type pftc_match_device_plant

! A batch matched through the calculator and what came back: the particles (labels 1..n of the calculator) in tiles
! by half and lattice, every pair's drawn loss and rotation, each particle's pool a state, its refined pairs
type, extends(pftc_match_source) :: match_record
    class(polarft_calc), pointer     :: calc => null()
    integer,             allocatable :: iptcls(:), first(:), tiles(:,:), irots(:,:), npool(:,:)
    real(dp),            allocatable :: priors(:)
    real(sp),            allocatable :: dists(:,:), lows(:,:), pairs(:,:,:)
    logical,             allocatable :: norow(:,:) ! (references, particles by label) the pairs that get no row
    integer                          :: nrefs = 0, ntiles = 0
  contains
    procedure :: run        => run_record
    procedure :: labels     => record_labels
    procedure :: gather     => record_gather
    procedure :: take_rows  => record_take_rows
    procedure :: take_pairs => record_take_pairs
    procedure :: held       => record_held
end type match_record

! how two records of one batch agree: a device's against the stand-in's
type :: match_agreement
    integer  :: npairs     = 0     ! rows compared
    integer  :: nchanged   = 0     ! rows whose drawn rotation differs
    integer  :: norow      = 0     ! pairs with a row in one record only
    integer  :: npool      = 0     ! particles whose pool differs in a state's size
    integer  :: nrefined   = 0     ! refined pairs of the first record
    integer  :: nmissing   = 0     ! of them, those whose reference the second did not refine
    integer  :: nnode      = 0     ! refined in both: the screen's mode differs
    integer  :: nrot       = 0     ! refined in both: the fitted rotation differs
    real(dp) :: rows_rms   = 0._dp ! drawn losses at the same rotation, root mean square in nats
    real(dp) :: rows_max   = 0._dp ! and the largest
    real(dp) :: lows_max   = 0._dp ! the least losses of a pass of rows alone, largest difference in nats
    real(dp) :: screen_max = 0._dp ! the screen's loss at the same mode, largest difference over max(1, loss)
    real(dp) :: width_max  = 0._dp ! the width at the same mode (pixels)
    real(dp) :: fit_rms    = 0._dp ! the fitted loss, same screen mode and rotation, root mean square in nats
    real(dp) :: fit_max    = 0._dp ! and the largest
    real(dp) :: shift_max  = 0._dp ! the fitted shift, same screen mode and rotation (pixels)
end type match_agreement

contains

    ! Matches particles 1..n of the calculator on its matching device, loaded already: particle i on lattice
    ! kinds(i) (0 in a pass of rows alone) under the prior weight priors(i), a centred one on the centring lattice
    ! first; norow (references, particles) the pairs that get no row
    subroutine run_record( self, calc, nrefs, nstates, npair, kinds, priors, norow )
        class(match_record),           intent(inout) :: self
        class(polarft_calc), target,   intent(inout) :: calc
        integer,                       intent(in)    :: nrefs, nstates, npair, kinds(:)
        real(dp),                      intent(in)    :: priors(:)
        logical,             optional, intent(in)    :: norow(:,:)
        integer :: n, np, ih, ikind, j, i
        np = size(kinds)
        self%calc  => calc
        self%nrefs =  nrefs
        if( allocated(self%iptcls) ) deallocate(self%iptcls, self%first, self%tiles, self%irots, self%npool, self%priors, self%dists, self%lows,&
            &self%pairs, self%norow)
        allocate(self%iptcls(np), self%first(np), self%tiles(PFTC_NTILE,np), self%irots(nrefs,np), self%npool(nstates,np),&
            &self%priors(np), self%dists(nrefs,np), self%lows(nrefs,np), self%pairs(PFTC_NPAIR,max(1,npair),np), self%norow(nrefs,np))
        self%pairs  = 0.
        self%lows   = 0.
        self%norow  = .false.
        if( present(norow) ) self%norow = norow
        self%npool  = 0
        n           = 0
        self%ntiles = 0
        do ih = 1, 2
            do ikind = 0, PFTC_MAP_CENTRED
                j = n
                do i = 1, np
                    if( kinds(i) /= ikind ) cycle
                    if( calc%ptcl_iseven(i) .neqv. (ih == 1) ) cycle
                    n              = n + 1
                    self%iptcls(n) = i
                    self%priors(n) = priors(i)
                    if( modulo(n - j - 1, PFTC_MATCH_TILE) == 0 )then
                        self%ntiles                                 = self%ntiles + 1
                        self%first(self%ntiles)                     = n
                        self%tiles(PFTC_TILE_HALF,self%ntiles)     = ih
                        self%tiles(PFTC_TILE_MAP,self%ntiles)      = ikind
                        self%tiles(PFTC_TILE_CENTRING,self%ntiles) = merge(PFTC_MAP_CENTRING, 0, ikind == PFTC_MAP_CENTRED)
                        self%tiles(PFTC_TILE_COUNT,self%ntiles)    = 0
                    endif
                    self%tiles(PFTC_TILE_COUNT,self%ntiles) = self%tiles(PFTC_TILE_COUNT,self%ntiles) + 1
                enddo
            enddo
        enddo
        call calc%match(self%ntiles, self%tiles(:,1:self%ntiles), self)
    end subroutine run_record

    subroutine record_labels( self, itile, n, iptcls )
        class(match_record), intent(inout) :: self
        integer,             intent(in)    :: itile, n
        integer,             intent(out)   :: iptcls(n)
        iptcls = self%iptcls(self%first(itile):self%first(itile)+n-1)
    end subroutine record_labels

    subroutine record_gather( self, itile, n, x, wc, scalars, variates )
        class(match_record), intent(inout) :: self
        integer,             intent(in)    :: itile, n
        real,                intent(inout) :: x(:,:,:,:), wc(:,:,:), scalars(:,:), variates(:,:)
        integer :: f, r, b
        f = self%first(itile)
        call self%calc%match_terms(n, self%iptcls(f:f+n-1), self%nrefs, [(r, r=1,self%nrefs)], self%tiles(PFTC_TILE_MAP,itile),&
            &self%tiles(PFTC_TILE_CENTRING,itile), self%priors(f:f+n-1), x, wc, scalars, variates)
        do b = 1, n
            do r = 1, self%nrefs
                if( self%norow(r,self%iptcls(f+b-1)) ) variates(r,b) = -1.
            enddo
        enddo
    end subroutine record_gather

    ! the holders of the tile's particles where the calculator's batch is held on a device
    subroutine record_held( self, itile, n, pft, ctf, nkh, slots, weights )
        class(match_record),       intent(inout) :: self
        integer,                   intent(in)    :: itile, n
        class(gpu_array), pointer, intent(out)   :: pft, ctf
        integer,                   intent(out)   :: nkh, slots(n)
        real,                      intent(out)   :: weights(:)
        integer :: f
        f = self%first(itile)
        call self%calc%match_held(n, self%iptcls(f:f+n-1), self%tiles(PFTC_TILE_HALF,itile), pft, ctf, nkh, slots, weights)
    end subroutine record_held

    ! results are kept by the particle's label
    subroutine record_take_rows( self, itile, n, dists, irots, lows, npool )
        class(match_record), intent(inout) :: self
        integer,             intent(in)    :: itile, n
        real,                intent(in)    :: dists(:,:), lows(:,:)
        integer,             intent(in)    :: irots(:,:), npool(:,:)
        integer :: b, i
        do b = 1, n
            i = self%iptcls(self%first(itile)+b-1)
            self%dists(:,i) = dists(1:self%nrefs,b)
            if( size(lows,2) >= n ) self%lows(:,i) = lows(1:self%nrefs,b)
            self%irots(:,i) = irots(1:self%nrefs,b)
            self%npool(:,i) = npool(:,b)
        enddo
    end subroutine record_take_rows

    subroutine record_take_pairs( self, itile, n, ip, pairs )
        class(match_record), intent(inout) :: self
        integer,             intent(in)    :: itile, n, ip(:)
        real,                intent(in)    :: pairs(:,:,:)
        integer :: b
        do b = 1, n
            self%pairs(:,:,self%iptcls(self%first(itile)+ip(b)-1)) = pairs(:,1:size(self%pairs,2),b)
        enddo
    end subroutine record_take_pairs

    ! the agreement of record a with record b (the stand-in's); temps the particles' physical temperatures, by which
    ! a loss is in nats
    subroutine compare_match_records( a, b, temps, agree )
        class(match_record),   intent(in)  :: a, b
        real(dp),              intent(in)  :: temps(:)
        type(match_agreement), intent(out) :: agree
        real(dp) :: d, s2, f2
        integer  :: i, r, l, m, nfit, iref
        s2   = 0._dp
        f2   = 0._dp
        nfit = 0
        do i = 1, size(a%dists,2)
            do r = 1, a%nrefs
                if( .not. ieee_is_finite(a%dists(r,i)) .or. .not. ieee_is_finite(b%dists(r,i)) )then
                    if( ieee_is_finite(a%dists(r,i)) .neqv. ieee_is_finite(b%dists(r,i)) ) agree%norow = agree%norow + 1
                    cycle
                endif
                if( a%irots(r,i) /= b%irots(r,i) )then
                    agree%nchanged = agree%nchanged + 1
                else
                    agree%lows_max = max(agree%lows_max, abs(real(a%lows(r,i), dp) - real(b%lows(r,i), dp)) * temps(i))
                    d  = abs(real(a%dists(r,i), dp) - real(b%dists(r,i), dp)) * temps(i)
                    s2 = s2 + d * d
                    agree%npairs   = agree%npairs + 1
                    agree%rows_max = max(agree%rows_max, d)
                endif
            enddo
            if( any(a%npool(:,i) /= b%npool(:,i)) ) agree%npool = agree%npool + 1
            do l = 1, size(a%pairs,2)
                iref = nint(a%pairs(PFTC_PAIR_REF,l,i))
                if( iref < 1 ) cycle
                agree%nrefined = agree%nrefined + 1
                m = 0
                do r = 1, size(b%pairs,2)
                    if( nint(b%pairs(PFTC_PAIR_REF,r,i)) == iref ) m = r
                enddo
                if( m == 0 )then
                    agree%nmissing = agree%nmissing + 1
                    cycle
                endif
                if( nint(a%pairs(PFTC_PAIR_NODE,l,i)) /= nint(b%pairs(PFTC_PAIR_NODE,m,i)) )then
                    agree%nnode = agree%nnode + 1
                    cycle
                endif
                agree%screen_max = max(agree%screen_max, abs(real(a%pairs(PFTC_PAIR_SCREEN,l,i), dp) - real(b%pairs(PFTC_PAIR_SCREEN,m,i), dp)) /&
                    &max(1._dp, real(b%pairs(PFTC_PAIR_SCREEN,m,i), dp)))
                agree%width_max  = max(agree%width_max, abs(real(a%pairs(PFTC_PAIR_WIDTH,l,i), dp) - real(b%pairs(PFTC_PAIR_WIDTH,m,i), dp)))
                if( nint(a%pairs(PFTC_PAIR_ROT,l,i)) /= nint(b%pairs(PFTC_PAIR_ROT,m,i)) )then
                    agree%nrot = agree%nrot + 1
                    cycle
                endif
                d  = abs(real(a%pairs(PFTC_PAIR_LOSS,l,i), dp) - real(b%pairs(PFTC_PAIR_LOSS,m,i), dp)) * temps(i)
                f2 = f2 + d * d
                nfit = nfit + 1
                agree%fit_max   = max(agree%fit_max, d)
                agree%shift_max = max(agree%shift_max, real(sqrt(sum((a%pairs(PFTC_PAIR_X:PFTC_PAIR_Y,l,i) - b%pairs(PFTC_PAIR_X:PFTC_PAIR_Y,m,i))**2)), dp))
            enddo
        enddo
        if( agree%npairs > 0 ) agree%rows_rms = sqrt(s2 / real(agree%npairs, dp))
        if( nfit > 0 )         agree%fit_rms  = sqrt(f2 / real(nfit, dp))
    end subroutine compare_match_records

    ! takes the device (the caller's is left unallocated) and the error to plant
    subroutine new_plant( self, inner, plant, crop )
        class(pftc_match_device_plant),        intent(inout) :: self
        class(pftc_match_device), allocatable, intent(inout) :: inner
        integer,                               intent(in)    :: plant
        real,                                  intent(in)    :: crop
        call self%kill
        call move_alloc(inner, self%inner)
        self%plant = plant
        self%crop  = crop
    end subroutine new_plant

    subroutine load_plant( self, setup, ang, refs, status, message )
        class(pftc_match_device_plant), intent(inout) :: self
        type(pftc_match_setup),         intent(in)    :: setup
        real,                           intent(in)    :: ang(:,:,:)
        complex,                        intent(in)    :: refs(:,:,:,:)
        integer,                        intent(out)   :: status
        character(len=:), allocatable,  intent(out)   :: message
        type(pftc_match_setup) :: bad
        bad = setup
        select case( self%plant )
            case( MATCH_PLANT_CUTOFF )
                bad%rim = setup%rim * self%crop
                call self%inner%load(bad, ang, refs, status, message)
            case( MATCH_PLANT_SPACING )
                bad%maps(1)%sh   = 2. * setup%maps(1)%sh
                bad%maps(1)%step = 2. * setup%maps(1)%step
                call self%inner%load(bad, ang, refs, status, message)
            case( MATCH_PLANT_SHIFT_SCALE )
                call self%inner%load(bad, ang / self%crop, refs, status, message)
            case default
                call self%inner%load(bad, ang, refs, status, message)
        end select
    end subroutine load_plant

    subroutine match_plant( self, ntiles, tiles, source, status, message )
        class(pftc_match_device_plant), intent(inout) :: self
        integer,                        intent(in)    :: ntiles, tiles(:,:)
        class(pftc_match_source),       intent(inout) :: source
        integer,                        intent(out)   :: status
        character(len=:), allocatable,  intent(out)   :: message
        call self%inner%match(ntiles, tiles, source, status, message)
    end subroutine match_plant

    function describe_plant( self ) result( line )
        class(pftc_match_device_plant), intent(in) :: self
        character(len=:), allocatable :: line
        line = self%inner%describe()//', one error planted'
    end function describe_plant

    subroutine kill_plant( self )
        class(pftc_match_device_plant), intent(inout) :: self
        if( allocated(self%inner) )then
            call self%inner%kill
            deallocate(self%inner)
        endif
        self%plant = MATCH_PLANT_NONE
    end subroutine kill_plant

    subroutine new( self, calc, refuse )
        class(pftc_match_device_host), intent(inout) :: self
        class(polarft_calc), target,   intent(in)    :: calc
        logical,                       intent(in)    :: refuse
        call self%kill
        self%calc     => calc
        self%l_refuse = refuse
    end subroutine new

    subroutine load( self, setup, ang, refs, status, message )
        class(pftc_match_device_host), intent(inout) :: self
        type(pftc_match_setup),        intent(in)    :: setup
        real,                          intent(in)    :: ang(:,:,:)
        complex,                       intent(in)    :: refs(:,:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        real(sp), allocatable :: wk(:,:)
        integer :: k
        self%l_loaded = .false.
        if( self%l_refuse )then
            status  = 1
            message = 'the stand-in refuses'
            return
        endif
        if( size(refs,1) /= setup%pftsz .or. size(refs,3) /= setup%nspace * setup%nstates .or. size(ang,2) /= setup%pftsz )then
            status  = 1
            message = 'the references do not have the set-up''s shape'
            return
        endif
        self%setup = setup
        ! the spectra the calculator's weights k / sigma2 were made from
        call self%calc%get_sigma2_weights(wk)
        if( allocated(self%sigma2) ) deallocate(self%sigma2)
        allocate(self%sigma2(setup%kfromto(1):setup%kfromto(2),2))
        do k = setup%kfromto(1), setup%kfromto(2)
            self%sigma2(k,:) = real(k) / wk(k,:)
        enddo
        self%nloads   = self%nloads + 1
        self%l_loaded = .true.
        status        = 0
        message       = ''
    end subroutine load

    ! every tile on the host: the reference takes the calculator's particles as they are now
    subroutine match( self, ntiles, tiles, source, status, message )
        class(pftc_match_device_host), intent(inout) :: self
        integer,                       intent(in)    :: ntiles, tiles(:,:)
        class(pftc_match_source),      intent(inout) :: source
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        class(pftc_reference), allocatable :: ref
        real(sp),              allocatable :: x(:,:,:,:), wc(:,:,:), scalars(:,:), variates(:,:), dists(:,:), lows(:,:), pairs(:,:,:)
        real(dp),              allocatable :: row(:), drawn(:), scr(:,:)
        integer,               allocatable :: irots(:,:), npool(:,:), iptcls(:), pool(:), ip(:), scr_node(:), scr_rot(:)
        type(pftc_shift_lattice) :: lat
        real(dp)                 :: dist, dmin, centre(2), loss, crit, sdev, shift(2), len, best
        integer                  :: it, n, q, r, nrefs, nk, irot, imap, icen, nblk, s, l, kbest, node, ncap, jbest, nfit
        logical, allocatable :: taken(:)
        status  = 0
        message = ''
        if( .not. self%l_loaded )then
            status  = 1
            message = 'the stand-in holds no pass'
            return
        endif
        nrefs = self%setup%nspace * self%setup%nstates
        nk    = self%setup%kfromto(2) - self%setup%kfromto(1) + 1
        ncap  = self%setup%nper * self%setup%nstates
        ! a pass of rows alone hands back every pair's least loss too
        allocate(lows(nrefs,merge(PFTC_MATCH_TILE, 0, ncap < 1)))
        allocate(ref)
        call ref%new(self%calc, self%sigma2, self%setup%box)
        call ref%set_plant(self%ref_plant)
        allocate(x(2,self%setup%pftsz,nk,0), wc(self%setup%pftsz,nk,0), scalars(PFTC_NSCALARS,PFTC_MATCH_TILE),&
            &variates(nrefs,PFTC_MATCH_TILE), dists(nrefs,PFTC_MATCH_TILE), irots(nrefs,PFTC_MATCH_TILE),&
            &npool(self%setup%nstates,PFTC_MATCH_TILE), pairs(PFTC_NPAIR,ncap,PFTC_MATCH_TILE), iptcls(PFTC_MATCH_TILE),&
            &ip(PFTC_MATCH_TILE), row(ref%get_nrots()), drawn(nrefs))
        do it = 1, ntiles
            n    = tiles(PFTC_TILE_COUNT,it)
            imap = tiles(PFTC_TILE_MAP,it)
            icen = tiles(PFTC_TILE_CENTRING,it)
            if( n < 1 .or. n > PFTC_MATCH_TILE )then
                status  = 1
                message = 'a tile holds no particle or more than its size'
                exit
            endif
            if( (ncap < 1) .neqv. (imap == 0) )then
                status  = 1
                message = 'a tile without a lattice in a pass that refines pairs, or with one in a pass of rows alone'
                exit
            endif
            call source%labels(it, n, iptcls(1:n))
            ! the terms stay on the host: the reference reads the calculator's particles
            call source%gather(it, n, x, wc, scalars, variates)
            pairs = 0.
            do q = 1, n
                if( ref%is_even(iptcls(q)) .neqv. (tiles(PFTC_TILE_HALF,it) == 1) )then
                    status  = 1
                    message = 'a tile holds a particle of the other half'
                    exit
                endif
                ! rows and their keyed draws
                do r = 1, nrefs
                    if( variates(r,q) < 0. )then
                        ! a pair without a row
                        drawn(r)   = huge(dist)
                        dists(r,q) = ieee_value(1._sp, ieee_positive_inf)
                        irots(r,q) = 1
                        if( ncap < 1 ) lows(r,q) = dists(r,q)
                        cycle
                    endif
                    call ref%row(r, iptcls(q), [0._dp,0._dp], [0._dp,0._dp], self%setup%kfromto(2), row)
                    call reference_draw(ref%get_nrots(), row, real(scalars(PFTC_SC_TEMP,q), dp), real(variates(r,q), dp), irot,&
                        &dist, dmin)
                    drawn(r)   = dist
                    dists(r,q) = real(dist)
                    irots(r,q) = irot
                    if( ncap < 1 ) lows(r,q) = real(dmin)
                enddo
                ! the pool, a block a state
                call reference_pool(self%setup%nspace, self%setup%nstates, drawn, real(scalars(PFTC_SC_TEMP,q), dp),&
                    &self%setup%projs_ns, pool)
                nblk       = size(pool) / self%setup%nstates
                npool(:,q) = nblk
                ip(q)      = q
                if( imap == 0 ) cycle
                ! the centre of a particle centred first: the centring lattice's shift of its pool's least loss
                centre = 0._dp
                if( icen > 0 )then
                    best = huge(best)
                    do l = 1, size(pool)
                        call ref%screen(pool(l), iptcls(q), self%setup%maps(icen), [0._dp,0._dp], real(scalars(PFTC_SC_CENTRING+1,q), dp),&
                            &real(scalars(PFTC_SC_CENTRING+2,q), dp), real(scalars(PFTC_SC_CENTRING+3,q), dp), node, irot, loss, crit, sdev)
                        if( loss < best )then
                            best   = loss
                            centre = real(self%setup%maps(icen)%sh(:,node), dp)
                        endif
                    enddo
                    len = sqrt(sum(centre * centre))
                    if( len > real(self%setup%maps(icen)%centre_max, dp) ) centre = centre * real(self%setup%maps(icen)%centre_max, dp) / len
                endif
                ! the screen of every pooled pair
                lat = self%setup%maps(imap)
                if( allocated(scr) ) deallocate(scr, scr_node, scr_rot, taken)
                allocate(scr(2,size(pool)), scr_node(size(pool)), scr_rot(size(pool)), taken(size(pool)))
                do l = 1, size(pool)
                    call ref%screen(pool(l), iptcls(q), lat, centre, real(scalars(PFTC_SC_BAND+1,q), dp),&
                        &real(scalars(PFTC_SC_BAND+2,q), dp), real(scalars(PFTC_SC_BAND+3,q), dp), scr_node(l), scr_rot(l), scr(1,l), crit,&
                        &scr(2,l))
                enddo
                ! each state's best by the screen's loss, fitted
                taken = .false.
                do s = 1, self%setup%nstates
                    do nfit = 1, min(self%setup%nper, nblk)
                        kbest = 0
                        best  = huge(best)
                        do l = (s-1)*nblk + 1, s*nblk
                            if( taken(l) ) cycle
                            if( scr(1,l) < best )then
                                best  = scr(1,l)
                                kbest = l
                            endif
                        enddo
                        if( kbest == 0 ) exit
                        taken(kbest) = .true.
                        call ref%fit(pool(kbest), iptcls(q), real(lat%step, dp), real(lat%fit_radius, dp), lat%nfives,&
                            &real(lat%sh(:,scr_node(kbest)), dp) + centre, scr_rot(kbest), loss, jbest, shift)
                        l = (s-1)*self%setup%nper + nfit
                        pairs(PFTC_PAIR_LOSS,l,q)   = real(loss)
                        pairs(PFTC_PAIR_ROT,l,q)    = real(jbest)
                        pairs(PFTC_PAIR_X,l,q)      = real(shift(1))
                        pairs(PFTC_PAIR_Y,l,q)      = real(shift(2))
                        pairs(PFTC_PAIR_REF,l,q)    = real(pool(kbest))
                        pairs(PFTC_PAIR_WIDTH,l,q)  = real(scr(2,kbest))
                        pairs(PFTC_PAIR_NODE,l,q)   = real((scr_rot(kbest) - 1) * PFTC_PAIR_NODE_BASE + scr_node(kbest) - 1)
                        pairs(PFTC_PAIR_SCREEN,l,q) = real(scr(1,kbest))
                    enddo
                enddo
            enddo
            if( status /= 0 ) exit
            call source%take_rows(it, n, dists, irots, lows, npool)
            if( imap > 0 ) call source%take_pairs(it, n, ip, pairs)
        enddo
        call ref%kill
        deallocate(ref, x, wc, scalars, variates, dists, lows, irots, npool, pairs, iptcls, ip, row, drawn)
    end subroutine match

    function describe( self ) result( line )
        class(pftc_match_device_host), intent(in) :: self
        character(len=:), allocatable :: line
        character(len=32) :: num
        write(num,'(I0)') self%nloads
        line = 'host stand-in of the matching device, '//trim(num)//' load(s)'
    end function describe

    subroutine set_ref_plant( self, plant )
        class(pftc_match_device_host), intent(inout) :: self
        integer,                       intent(in)    :: plant
        self%ref_plant = plant
    end subroutine set_ref_plant

    integer function get_nloads( self )
        class(pftc_match_device_host), intent(in) :: self
        get_nloads = self%nloads
    end function get_nloads

    ! the set-up of the pass last loaded
    function get_setup( self ) result( setup )
        class(pftc_match_device_host), intent(in) :: self
        type(pftc_match_setup) :: setup
        setup = self%setup
    end function get_setup

    subroutine kill( self )
        class(pftc_match_device_host), intent(inout) :: self
        self%calc => null()
        if( allocated(self%sigma2)     ) deallocate(self%sigma2)
        if( allocated(self%setup%maps) ) deallocate(self%setup%maps)
        self%nloads    = 0
        self%ref_plant = 0
        self%l_refuse  = .false.
        self%l_loaded  = .false.
    end subroutine kill

end module simple_test_pftc_match_fixture
