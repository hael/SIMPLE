!@descr: polarft class submodule for the device's match of a batch: the shift lattices of its screen
! The screen of a pair scores it on a lattice of shifts. The lattices are hexagonal and depend on the pass alone:
! the band, the box the shifts are measured in, the pass's shift range and the radius of the prior's disk.
submodule (simple_polarft_calc) simple_polarft_match
use omp_lib,                   only: omp_get_level, omp_get_ancestor_thread_num
use simple_defs,               only: COSMSKHALFWIDTH
use simple_defs_pftc,          only: PFTC_MAP_WINDOW, PFTC_MAP_DISK, PFTC_MAP_CENTRED, PFTC_MAP_CENTRING, PFTC_SCREEN_SPACING,&
    &PFTC_SCREEN_MAX_SHIFTS, PFTC_SCREEN_MIN_SHIFTS, PFTC_FIT_MAX_FIVES, PFTC_NSCALARS, PFTC_SC_ROWS_NORM, PFTC_SC_TEMP,&
    &PFTC_SC_FIT_NORM, PFTC_SC_BAND, PFTC_SC_CENTRING
use simple_eul_prob_tab_utils, only: posterior_temperature
use simple_pftc_device,        only: pftc_match_setup
use simple_rnd,                only: rnd_keyed, rnd_draw_key, RND_FAM_INPL
#include "simple_local_flags.inc"
implicit none

contains

    ! takes the device the dense fill matches on (the caller's is left unallocated), after new; load_matcher loads it
    module subroutine adopt_matcher( self, device )
        class(polarft_calc),                   intent(inout) :: self
        class(pftc_match_device), allocatable, intent(inout) :: device
        if( .not. self%existence ) THROW_HARD('a device is adopted after new; polarft_calc%adopt_matcher')
        if( .not. allocated(device) ) THROW_HARD('no device given; polarft_calc%adopt_matcher')
        if( allocated(self%matcher) ) THROW_HARD('the calculator holds a matching device already; polarft_calc%adopt_matcher')
        call move_alloc(device, self%matcher)
        self%matcher_life = -1_int64
    end subroutine adopt_matcher

    ! releases the matching device and what was loaded for it; nothing where there is none
    module subroutine drop_matcher( self )
        class(polarft_calc), intent(inout) :: self
        if( allocated(self%matcher) )then
            call self%matcher%kill
            deallocate(self%matcher)
        endif
        if( allocated(self%match_maps) ) deallocate(self%match_maps)
        self%matcher_life = -1_int64
    end subroutine drop_matcher

    module logical function on_matcher( self )
        class(polarft_calc), intent(in) :: self
        on_matcher = allocated(self%matcher)
    end function on_matcher

    module function describe_matcher( self ) result( line )
        class(polarft_calc), intent(in) :: self
        character(len=:), allocatable :: line
        if( allocated(self%matcher) )then
            line = self%matcher%describe()
        else
            line = 'no device'
        endif
    end function describe_matcher

    ! whether the caller is outside every parallel region or the primary thread of every region that encloses it
    logical function match_on_primary_thread()
        integer :: lev
        match_on_primary_thread = .true.
        do lev = 1, omp_get_level()
            if( omp_get_ancestor_thread_num(lev) /= 0 ) match_on_primary_thread = .false.
        end do
    end function match_on_primary_thread

    ! Loads the pass on the matching device, after memoize_refs: the table's nrefs references (the calculator's
    ! irefs, nspace directions by nstates states) of both halves, the lattices of the pass's shift range and of the
    ! disk of radius_disk under a prior sigma_px wide, and nper refined pairs a particle and state of projs_ns in all
    ! (nper 0: a pass of rows alone, without lattices). status 0: loaded, and
    ! the device answers for the references as memoised now; otherwise message says what the device refused
    module subroutine load_matcher( self, nrefs, irefs, nspace, nstates, nper, projs_ns, sigma_px, radius_disk, status, message )
        class(polarft_calc),           intent(inout) :: self
        integer,                       intent(in)    :: nrefs, irefs(nrefs), nspace, nstates, nper, projs_ns
        real,                          intent(in)    :: sigma_px, radius_disk
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(pftc_match_setup) :: setup
        complex(sp), allocatable :: refs(:,:,:,:)
        real(sp),    allocatable :: ang(:,:,:)
        real(dp) :: prior_w
        integer  :: r, k, ieo, k_screen, k_centre
        if( .not. allocated(self%matcher) ) THROW_HARD('the calculator holds no matching device; polarft_calc%load_matcher')
        if( self%ref_gen < 1_int64 ) THROW_HARD('the references are not memoized; polarft_calc%load_matcher')
        if( .not. match_on_primary_thread() ) THROW_HARD('the matching device is loaded from the primary thread')
        if( nrefs /= nspace * nstates ) THROW_HARD('the references are not directions by states; polarft_calc%load_matcher')
        if( allocated(self%match_maps) ) deallocate(self%match_maps)
        allocate(self%match_maps(PFTC_NMAPS))
        k_centre = 0
        if( nper > 0 )then
            call match_shift_lattices(self%kfromto, self%ldim(1), self%p_ptr%box_crop, self%pftsz, self%p_ptr%trs, radius_disk,&
                &self%match_maps)
            ! the centring lattice is the host's: the coarse map over the disk whose step is the window's radius
            call self%setup_shiftmaps(real(sigma_px, dp), real(radius_disk, dp), real(self%p_ptr%trs, dp), prior_w, k_screen, k_centre)
        endif
        if( k_centre > 0 )then
            call self%setup_shiftrows(SHIFTMAP_CENTRE)
            associate( geo => self%srgeom(SHIFTMAP_CENTRE), lat => self%match_maps(PFTC_MAP_CENTRING) )
                lat%nsh        = geo%nsh
                lat%sh         = geo%sh
                lat%logarea    = real(geo%logarea, sp)
                lat%logmult    = real(geo%logmult, sp)
                lat%kstop      = k_centre
                lat%step       = norm2(geo%sh(:,2))
                lat%fit_radius = radius_disk
                lat%centre_max = max(0., radius_disk - self%p_ptr%trs)
            end associate
        endif
        setup%maps     = self%match_maps
        setup%pftsz    = self%pftsz
        setup%kfromto  = self%kfromto
        setup%box      = self%ldim(1)
        setup%nspace   = nspace
        setup%nstates  = nstates
        setup%nper     = nper
        setup%projs_ns = projs_ns
        ! the references' rim: the mask's soft edge on the cropped box, in pixels of the shifts' box
        setup%rim = min(0.5, (self%p_ptr%msk_crop + COSMSKHALFWIDTH) / real(self%p_ptr%box_crop)) * real(self%ldim(1))
        allocate(ang(2,self%pftsz,self%nk), refs(self%pftsz,self%nk,nrefs,2))
        do k = 1, self%nk
            ang(1,:,k) = real(self%argtransf(:self%pftsz,   self%kfromto(1)+k-1), sp)
            ang(2,:,k) = real(self%argtransf(self%pftsz+1:, self%kfromto(1)+k-1), sp)
        enddo
        do ieo = REF_EVEN, REF_ODD
            !$omp parallel do default(shared) private(r) proc_bind(close) schedule(static)
            do r = 1, nrefs
                refs(:,:,r,ieo) = self%pfts_refs(:,self%kfromto(1):self%kfromto(2),irefs(r),ieo)
            enddo
            !$omp end parallel do
        enddo
        call self%matcher%load(setup, ang, refs, status, message)
        deallocate(ang, refs)
        self%matcher_life = merge(self%ref_life, -1_int64, status == 0)
    end subroutine load_matcher

    ! lattice imap of the loaded pass
    module function match_lattice( self, imap ) result( lattice )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap
        type(pftc_shift_lattice) :: lattice
        if( .not. allocated(self%match_maps) ) THROW_HARD('no pass is loaded on the matching device; polarft_calc%match_lattice')
        lattice = self%match_maps(imap)
    end function match_lattice

    ! What a tile's n particles (labels iptcls, of one half) send to the device: -2 w X CTF and w CTF^2 on the band
    ! (nothing where x has no room for a particle: their terms are on the device already), their scalars for the
    ! band, for lattice imap's band (0: none) and for the centring lattice's (icentring, 0: none) under their priors, and
    ! their keyed variates for the table's references irefs
    module subroutine match_terms( self, n, iptcls, nrefs, irefs, imap, icentring, priors, x, wc, scalars, variates )
        class(polarft_calc), intent(in)    :: self
        integer,             intent(in)    :: n, nrefs, iptcls(n), irefs(nrefs), imap, icentring
        real(dp),            intent(in)    :: priors(n)
        real(sp),            intent(inout) :: x(:,:,:,:), wc(:,:,:), scalars(:,:), variates(:,:)
        real(dp) :: wsq
        real(sp) :: w, w2, ctfv
        integer  :: b, i, ih, k, kk, j, r, nkx
        if( .not. allocated(self%match_maps) ) THROW_HARD('no pass is loaded on the matching device; polarft_calc%match_terms')
        call self%check_ptcl_memo
        call self%check_euclid_weights
        if( .not. self%l_rnd_scope ) THROW_HARD('the draws need the calculator''s scope (set_rnd_scope); polarft_calc%match_terms')
        nkx = merge(self%nk, 0, size(x,4) >= n)
        !$omp parallel do default(shared) private(b,i,ih,k,kk,j,r,w,w2,wsq,ctfv) proc_bind(close) schedule(static)
        do b = 1, n
            i  = self%pinds(iptcls(b))
            ih = merge(1, 2, self%iseven(i))
            do k = 1, nkx
                kk = self%kfromto(1) + k - 1
                w  = self%sigma2_wk(kk,ih)
                w2 = -2._sp * w
                do j = 1, self%pftsz
                    ctfv = 1._sp
                    if( self%with_ctf ) ctfv = self%ctfmats(j,kk,i)
                    x(1,j,k,b) = w2 * real(self%pfts_ptcls(j,kk,i))  * ctfv
                    x(2,j,k,b) = w2 * aimag(self%pfts_ptcls(j,kk,i)) * ctfv
                    wc(j,k,b)  = w * ctfv * ctfv
                enddo
            enddo
            scalars(:,b) = 0._sp
            wsq = self%wsqsum_ptcl_now(iptcls(b))
            scalars(PFTC_SC_ROWS_NORM,b) = real(1.d0 / (wsq * real(2*self%nrots, dp)), sp)
            scalars(PFTC_SC_TEMP,b)      = self%ptcl_posterior_temp(iptcls(b))
            scalars(PFTC_SC_FIT_NORM,b)  = real(1.d0 / wsq, sp)
            if( imap > 0 ) call band_scalars(self, iptcls(b), self%match_maps(imap)%kstop, real(priors(b), sp),&
                &scalars(PFTC_SC_BAND:PFTC_SC_BAND+3,b))
            if( icentring > 0 )then
                call band_scalars(self, iptcls(b), self%match_maps(icentring)%kstop, real(priors(b), sp),&
                    &scalars(PFTC_SC_CENTRING:PFTC_SC_CENTRING+3,b))
            endif
            do r = 1, nrefs
                variates(r,b) = real(rnd_keyed(rnd_draw_key(self%rnd_scope, iptcls(b), RND_FAM_INPL, reference=irefs(r))))
            enddo
        enddo
        !$omp end parallel do
    end subroutine match_terms

    ! a particle's four numbers of the band up to kstop: the rows' normalisation, the temperature under prob_beta, the
    ! physical temperature, the prior's weight
    subroutine band_scalars( self, iptcl, kstop, prior, four )
        class(polarft_calc), intent(in)  :: self
        integer,             intent(in)  :: iptcl, kstop
        real(sp),            intent(in)  :: prior
        real(sp),            intent(out) :: four(4)
        real(dp) :: wb
        wb      = self%wsqsum_ptcl_band(iptcl, kstop)
        four(1) = real(1.d0 / (wb * real(2*self%nrots, dp)), sp)
        four(2) = self%p_ptr%prob_beta * posterior_temperature(wb, self%pftsz)
        four(3) = posterior_temperature(wb, self%pftsz)
        four(4) = prior
    end subroutine band_scalars

    ! The source's tiles matched on the device against the loaded pass; a refusal after the load stops. Called from
    ! the primary thread, outside every parallel region or as the primary thread of one
    module subroutine match( self, ntiles, tiles, source )
        class(polarft_calc),      intent(inout) :: self
        integer,                  intent(in)    :: ntiles, tiles(:,:)
        class(pftc_match_source), intent(inout) :: source
        character(len=:), allocatable :: message
        integer :: status
        if( .not. allocated(self%matcher) ) THROW_HARD('the calculator holds no matching device; polarft_calc%match')
        if( self%matcher_life /= self%ref_life ) THROW_HARD('the matching device holds other references: load_matcher first')
        if( .not. match_on_primary_thread() ) THROW_HARD('a match is made from the primary thread')
        call self%matcher%match(ntiles, tiles, source, status, message)
        if( status /= 0 )then
            message = 'the matching device refused a batch: '//message
            THROW_HARD(message)
        endif
    end subroutine match

    ! The last shell of a window's screen: the highest up to the band's last at which the lattice of a window of
    ! radius holds at most the largest count of shifts, never below half the band
    pure module integer function match_screen_shell( kfromto, box, radius ) result( k )
        integer, intent(in) :: kfromto(2), box
        real,    intent(in) :: radius
        integer :: k_half
        k_half = max(kfromto(1) + 1, kfromto(2) / 2)
        do k = kfromto(2), k_half + 1, -1
            if( hex_shift_count(PFTC_SCREEN_SPACING * real(box) / real(k), radius) <= PFTC_SCREEN_MAX_SHIFTS ) return
        enddo
        k = min(k_half, kfromto(2))
    end function match_screen_shell

    ! the points of a hexagonal lattice of spacing step within radius of one of them
    pure module integer function hex_shift_count( step, radius ) result( n )
        real, intent(in) :: step, radius
        integer :: a, b, m
        real    :: x, y
        n = 0
        m = ceiling(radius / step) + 2
        do a = -m, m
            do b = -2*m, 2*m
                x = step * (real(b) + 0.5 * real(modulo(a,2)))
                y = step * real(a) * sqrt(0.75)
                if( x*x + y*y <= (1.0001*radius)**2 ) n = n + 1
            enddo
        enddo
    end function hex_shift_count

    ! The hexagonal lattice of spacing step within radius, the origin first. A lattice of fewer points than the
    ! least count takes the radius as its spacing: the origin with its six neighbours
    pure module subroutine hex_shift_lattice( step, radius, lattice )
        real,                     intent(in)  :: step, radius
        type(pftc_shift_lattice), intent(out) :: lattice
        integer :: a, b, m, n
        real    :: x, y
        lattice%step = step
        n            = hex_shift_count(step, radius)
        if( n < PFTC_SCREEN_MIN_SHIFTS )then
            lattice%step = radius
            n            = hex_shift_count(radius, radius)
        endif
        lattice%nsh = n
        allocate(lattice%sh(2,n), lattice%logarea(n), lattice%logmult(n))
        lattice%logarea = log(lattice%step**2 * sqrt(0.75))
        lattice%logmult = 0.
        lattice%sh(:,1) = 0.
        m = ceiling(radius / lattice%step) + 2
        n = 1
        do a = -m, m
            do b = -2*m, 2*m
                if( a == 0 .and. b == 0 ) cycle
                x = lattice%step * (real(b) + 0.5 * real(modulo(a,2)))
                y = lattice%step * real(a) * sqrt(0.75)
                if( x*x + y*y > (1.0001*radius)**2 ) cycle
                n = n + 1
                lattice%sh(:,n) = [x, y]
            enddo
        enddo
    end subroutine hex_shift_lattice

    ! The pass's hexagonal lattices. The window of radius trs on its own band; the disk of the prior on half the
    ! band; the window again for a particle centred first, whose fitted shift may lie anywhere in the disk. The
    ! centring lattice is left empty: it is the host's, which the load takes from the calculator's maps
    pure module subroutine match_shift_lattices( kfromto, box, box_crop, pftsz, trs, radius_disk, maps )
        integer,                  intent(in)  :: kfromto(2), box, box_crop, pftsz
        real,                     intent(in)  :: trs, radius_disk
        type(pftc_shift_lattice), intent(out) :: maps(PFTC_NMAPS)
        integer :: k_screen, k_half
        k_half   = min(max(kfromto(1) + 1, kfromto(2) / 2), kfromto(2))
        k_screen = match_screen_shell(kfromto, box, trs)
        call hex_shift_lattice(PFTC_SCREEN_SPACING * real(box) / real(k_screen), trs, maps(PFTC_MAP_WINDOW))
        maps(PFTC_MAP_WINDOW)%kstop      = k_screen
        maps(PFTC_MAP_WINDOW)%fit_radius = trs
        maps(PFTC_MAP_WINDOW)%nfives     = fives(k_screen)
        maps(PFTC_MAP_CENTRED)            = maps(PFTC_MAP_WINDOW)
        maps(PFTC_MAP_CENTRED)%fit_radius = radius_disk
        call hex_shift_lattice(PFTC_SCREEN_SPACING * real(box) / real(k_half), radius_disk, maps(PFTC_MAP_DISK))
        maps(PFTC_MAP_DISK)%kstop      = k_half
        maps(PFTC_MAP_DISK)%fit_radius = radius_disk
        maps(PFTC_MAP_DISK)%nfives     = fives(k_half)

    contains

        ! the fit's first rotations in fives: half a period of the highest angular order of the band up to kstop to
        ! either side of the screen's rotation
        pure integer function fives( kstop )
            integer, intent(in) :: kstop
            real :: band
            band  = real(pftsz) * real(kstop) / real(box_crop / 2)
            fives = max(1, min(PFTC_FIT_MAX_FIVES, (2 * floor(real(pftsz) / band) + 1 + 4) / 5))
        end function fives

    end subroutine match_shift_lattices

end submodule simple_polarft_match
