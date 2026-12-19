!@descr: polarft class submodule for the device's match of a batch: the shift lattices of its screen
! The screen of a pair scores it on a lattice of shifts. The lattices are hexagonal and depend on the pass alone:
! the band, the box the shifts are measured in, the pass's shift range and the radius of the prior's disk.
submodule (simple_polarft_calc) simple_polarft_match
use omp_lib,                   only: omp_get_level, omp_get_ancestor_thread_num
use simple_defs_pftc,          only: PFTC_MAP_WINDOW, PFTC_MAP_DISK, PFTC_MAP_CENTRED, PFTC_MAP_CENTRING, PFTC_SCREEN_SPACING,&
    &PFTC_SCREEN_MAX_SHIFTS, PFTC_SCREEN_MIN_SHIFTS, PFTC_FIT_MAX_FIVES, PFTC_NSCALARS, PFTC_SC_ROWS_NORM, PFTC_SC_TEMP,&
    &PFTC_SC_FIT_NORM, PFTC_SC_BAND, PFTC_SC_CENTRING
use simple_eul_prob_tab_utils, only: posterior_temperature
use simple_pftc_device,        only: pftc_match_setup, pftc_match_rim, pftc_match_work_bytes, pftc_match_resident_bytes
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
        if( allocated(self%match_slot) ) deallocate(self%match_slot)
        self%matcher_life = -1_int64
    end subroutine drop_matcher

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
        setup%rim = pftc_match_rim(self%p_ptr%msk_crop, self%p_ptr%box_crop, self%ldim(1))
        setup%nheld      = self%match_nheld
        setup%held_bytes = self%match_held_bytes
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
        if( allocated(self%match_slot) ) deallocate(self%match_slot)
        allocate(self%match_slot(size(self%pfts_refs,3)), source=0)
        do r = 1, nrefs
            self%match_slot(irefs(r)) = r
        enddo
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
        ! held particles have no terms on the host: the device must not ask for them
        if( self%l_ptcls_held )then
            if( size(x,4) >= n ) THROW_HARD('the particles are held on a device: no terms on the host; polarft_calc%match_terms')
        else
            call self%check_ptcl_memo
        endif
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

    ! The band of the memoised particles iptcls and their transfer magnitudes put on the matching device in
    ! holders (a pass whose particles a device did not prepare)
    module subroutine match_hold( self, n, iptcls, pft, ctf )
        class(polarft_calc),           intent(inout) :: self
        integer,                       intent(in)    :: n, iptcls(n)
        class(gpu_array), allocatable, intent(inout) :: pft, ctf
        character(len=:), allocatable :: message
        complex(sp),      allocatable :: pfts(:,:,:)
        real(sp),         allocatable :: ctfs(:,:,:)
        integer :: status, b, i
        if( .not. allocated(self%matcher) ) THROW_HARD('the calculator holds no matching device; polarft_calc%match_hold')
        if( .not. match_on_primary_thread() ) THROW_HARD('particles are handed to the device from the primary thread')
        allocate(pfts(self%pftsz,self%nk,n), ctfs(self%pftsz,self%nk,n))
        do b = 1, n
            i = self%pinds(iptcls(b))
            pfts(:,:,b) = self%pfts_ptcls(:,self%kfromto(1):self%kfromto(2),i)
            ctfs(:,:,b) = 1.
            if( self%with_ctf ) ctfs(:,:,b) = self%ctfmats(:,self%kfromto(1):self%kfromto(2),i)
        enddo
        call self%matcher%hold(n, pfts, ctfs, pft, ctf, status, message)
        if( status /= 0 )then
            message = 'the matching device refused the particles: '//message
            THROW_HARD(message)
        endif
    end subroutine match_hold

    ! The largest batch the pass will hold on the device: nheld particles in held_bytes there. Before load_matcher,
    ! whose device refuses a pass that leaves no room for it beside one chunk of the screen
    module subroutine expect_held( self, nheld, held_bytes )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: nheld
        integer(int64),      intent(in)    :: held_bytes
        self%match_nheld      = max(0, nheld)
        self%match_held_bytes = max(0_int64, held_bytes)
    end subroutine expect_held

    ! The batch's particles iptcls are held on a device (pft, ctf: nkh shells from the band's first, in the order
    ! of the calculator's slots) and no transform of theirs is on the host: their norms are made from powers
    ! (shells, n), each particle's power a shell. Until the next batch every host reader of a particle's transform
    ! stops
    module subroutine set_ptcls_held( self, n, iptcls, powers, pft, ctf, nkh )
        class(polarft_calc),      intent(inout) :: self
        integer,                  intent(in)    :: n, iptcls(n), nkh
        real(sp),                 intent(in)    :: powers(:,:)
        class(gpu_array), target, intent(in)    :: pft, ctf
        real(dp) :: sumsqk
        integer  :: b, i, ik, ih
        logical  :: l_sigma
        if( nkh < self%nk .or. size(powers,1) < self%nk .or. size(powers,2) < n )then
            THROW_HARD('the held particles do not cover the band; polarft_calc%set_ptcls_held')
        endif
        l_sigma = associated(self%sigma2_noise)
        do b = 1, n
            i  = self%pinds(iptcls(b))
            if( i /= b ) THROW_HARD('the held particles are not in the calculator''s order; polarft_calc%set_ptcls_held')
            ih = merge(1, 2, self%iseven(i))
            self%sqsums_ptcls(i)  = 0.d0
            self%ksqsums_ptcls(i) = 0.d0
            if( l_sigma ) self%wsqsums_ptcls(i) = 0.d0
            do ik = self%kfromto(1), self%kfromto(2)
                sumsqk                = real(powers(ik-self%kfromto(1)+1,b), dp)
                self%sqsums_ptcls(i)  = self%sqsums_ptcls(i) + sumsqk
                sumsqk                = real(ik, dp) * sumsqk
                self%ksqsums_ptcls(i) = self%ksqsums_ptcls(i) + sumsqk
                self%kshell_sqsums_ptcls(ik,i) = sumsqk
                if( l_sigma ) self%wsqsums_ptcls(i) = self%wsqsums_ptcls(i) + sumsqk / real(self%sigma2_noise(ik,ih), dp)
            enddo
        enddo
        call self%bump_ptcl_gen
        self%held_pft     => pft
        self%held_ctf     => ctf
        self%held_nk      = nkh
        self%l_ptcls_held = .true.
    end subroutine set_ptcls_held

    module logical function ptcls_held( self )
        class(polarft_calc), intent(in) :: self
        ptcls_held = self%l_ptcls_held
    end function ptcls_held

    ! where the held particles iptcls of half ih are: the holders, their places and the half's shell weights of the
    ! band; no holder where the batch's particles are on the host
    module subroutine match_held( self, n, iptcls, ih, pft, ctf, nkh, slots, weights )
        class(polarft_calc),       intent(in)  :: self
        integer,                   intent(in)  :: n, iptcls(n), ih
        class(gpu_array), pointer, intent(out) :: pft, ctf
        integer,                   intent(out) :: nkh, slots(n)
        real(sp),                  intent(out) :: weights(:)
        integer :: b
        pft     => null()
        ctf     => null()
        nkh     = 0
        slots   = 0
        weights = 0._sp
        if( .not. self%l_ptcls_held ) return
        call self%check_euclid_weights
        pft => self%held_pft
        ctf => self%held_ctf
        nkh = self%held_nk
        do b = 1, n
            slots(b) = self%pinds(iptcls(b))
        enddo
        weights(1:self%nk) = self%sigma2_wk(self%kfromto(1):self%kfromto(2),ih)
    end subroutine match_held

    ! whether the loaded table holds the calculator's reference iref
    module logical function match_has_ref( self, iref )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: iref
        match_has_ref = .false.
        if( .not. allocated(self%match_slot) ) return
        if( iref < 1 .or. iref > size(self%match_slot) ) return
        match_has_ref = self%match_slot(iref) > 0 .and. self%matcher_life == self%ref_life
    end function match_has_ref

    ! The residuals a shell of n poses of particles held on the matching device (their places slots, their labels
    ! iptcls for the half): against the calculator's reference irefs at grid rotation irots, the reference shifted
    ! by shifts in its own axes, as gen_sigma_contrib takes a pose. A refusal stops
    module subroutine match_residuals( self, pft, ctf, nkh, n, slots, iptcls, irefs, irots, shifts, resid )
        class(polarft_calc), intent(inout) :: self
        class(gpu_array),    intent(in)    :: pft, ctf
        integer,             intent(in)    :: nkh, n, slots(n), iptcls(n), irefs(n), irots(n)
        real(sp),            intent(in)    :: shifts(2,n)
        real(sp),            intent(out)   :: resid(self%kfromto(1):self%kfromto(2),n)
        character(len=:), allocatable :: message
        integer :: status, b, halves(n), places(n)
        if( .not. allocated(self%matcher) .or. .not. allocated(self%match_slot) )then
            THROW_HARD('no pass is loaded on the matching device; polarft_calc%match_residuals')
        endif
        if( self%matcher_life /= self%ref_life ) THROW_HARD('the matching device holds other references: load_matcher first')
        if( .not. match_on_primary_thread() ) THROW_HARD('residuals are taken from the primary thread')
        do b = 1, n
            halves(b) = merge(1, 2, self%iseven(self%pinds(iptcls(b))))
            places(b) = self%match_slot(irefs(b))
        enddo
        if( any(places < 1) ) THROW_HARD('a residual''s reference is not of the loaded table; polarft_calc%match_residuals')
        call self%matcher%residuals(pft, ctf, nkh, n, slots, halves, places, irots, shifts, resid, status, message)
        if( status /= 0 )then
            message = 'the matching device refused the residuals: '//message
            THROW_HARD(message)
        endif
    end subroutine match_residuals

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

    ! The work in flight that a pass of nspace directions by nstates states puts on the matching device, from its
    ! parameters, as load_matcher sets it up
    pure module function match_work_bytes( pftsz, kfromto, box, box_crop, msk_crop, trs, radius_disk, nspace, nstates )&
        &result( nbytes )
        integer, intent(in) :: pftsz, kfromto(2), box, box_crop, nspace, nstates
        real,    intent(in) :: msk_crop, trs, radius_disk
        integer(int64) :: nbytes
        nbytes = pftc_match_work_bytes(planned_match_setup(pftsz, kfromto, box, box_crop, msk_crop, trs, radius_disk,&
            &nspace, nstates))
    end function match_work_bytes

    ! The bytes a pass of nspace directions by nstates states holds resident on the matching device, from its
    ! parameters, as load_matcher sets it up
    pure module function match_resident_bytes( pftsz, kfromto, box, box_crop, msk_crop, trs, radius_disk, nspace, nstates )&
        &result( nbytes )
        integer, intent(in) :: pftsz, kfromto(2), box, box_crop, nspace, nstates
        real,    intent(in) :: msk_crop, trs, radius_disk
        integer(int64) :: nbytes
        nbytes = pftc_match_resident_bytes(planned_match_setup(pftsz, kfromto, box, box_crop, msk_crop, trs, radius_disk,&
            &nspace, nstates))
    end function match_resident_bytes

    ! the set-up of a planned pass: the lattices of the shift range and of the prior's disk, the centring lattice
    ! counted as the disk's (it is coarser, on a narrower band), every direction a refined pair
    pure function planned_match_setup( pftsz, kfromto, box, box_crop, msk_crop, trs, radius_disk, nspace, nstates )&
        &result( setup )
        integer, intent(in) :: pftsz, kfromto(2), box, box_crop, nspace, nstates
        real,    intent(in) :: msk_crop, trs, radius_disk
        type(pftc_match_setup) :: setup
        allocate(setup%maps(PFTC_NMAPS))
        call match_shift_lattices(kfromto, box, box_crop, pftsz, trs, radius_disk, setup%maps)
        setup%maps(PFTC_MAP_CENTRING) = setup%maps(PFTC_MAP_DISK)
        setup%pftsz    = pftsz
        setup%kfromto  = kfromto
        setup%box      = box
        setup%nspace   = nspace
        setup%nstates  = nstates
        setup%nper     = nspace
        setup%projs_ns = nspace * nstates
        setup%rim      = pftc_match_rim(msk_crop, box_crop, box)
    end function planned_match_setup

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
