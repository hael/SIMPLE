!@descr: polarft class submodule: the polar shift maps of a reference/particle pair over every rotation from the memoised spectra
! For every order n and magnitude rho, the all-rotation form of the Fourier-Bessel expansion (simple_polar_shiftmap):
!   a_n(irot, rho) = (1/nrots) sum_m exp(-2 pi i m (irot-1)/nrots) G_n[m, rho],
!   G_n[m, rho] = sum_k w_k J_n(z_k(rho)) R^_k[m-n] conj(Y^_k[m]),
! R^ and Y^ the full-ring spectra of the reference and of the CTF-modulated particle, from the memoised half spectra
! by F[-m] = (-1)^m conj(F[m]). On the grid's directions C(irot, alpha_j, rho) = Re(a_0)/2 + sum_{n>=1} Re(exp(-i n alpha_j) a_n)
! is the real part of one 2D transform of G over (n, m) per magnitude, the orders folded modulo nalpha (exact on the
! sampled directions); the real part of a transform is the transform of the Hermitian-symmetrised input, so it is one
! complex-to-real transform of half the size. Two maps: the full band's, and the joint in-plane screen's over a shorter band.
! The sums over the shells of one order are one real matrix product for every magnitude that keeps the order (BLAS):
! the shell products as interleaved reals (2 nrots x shells) times the Bessel-weighted shell weights (shells x
! magnitudes); a call's shape depends only on the map, so a pair's map depends on neither the team nor its neighbours.
submodule (simple_polarft_calc) simple_polarft_shiftmap
use simple_linalg,         only: sgemm, SGEMM_ONE_THREAD_MNK
use simple_polar_shiftmap, only: shiftmap_harmonic_order, shiftmap_ndirections
use simple_math,           only: exp_neg_array, sum_compensated, cumsum_compensated
#include "simple_local_flags.inc"
implicit none

contains

    !> Map imap: the tables of its shift grid (rho in pixels of the box the shift matrices act on, nalpha
    !! directions) over the shells kfromto(1)..kstop, the batched 2D plan and the per-thread work, one per thread of
    !! the memo workspace
    module subroutine new_shiftmap( self, imap, rho, nalpha, kstop )
        use simple_rnd, only: has_global_seed
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: imap
        real(dp),            intent(in)    :: rho(:)
        integer,             intent(in)    :: nalpha, kstop
        integer, allocatable :: nharm(:), ir_first(:)
        integer(c_int) :: n2(2), nin(2), plan_flags
        integer        :: ithr, nmax, nrho, nhalf, k1, k2, nthreads, ir, ia, n
        real(dp)       :: t0
        integer(int64) :: plan_start, plan_end, clock_rate
        if( .not. self%existence ) THROW_HARD('the calculator must exist; new_shiftmap')
        if( imap < 1 .or. imap > NSHIFTMAPS ) THROW_HARD('no such shift map; new_shiftmap')
        if( kstop <= self%kfromto(1) .or. kstop > self%kfromto(2) ) THROW_HARD('the map''s last shell must lie in the band; new_shiftmap')
        t0 = omp_get_wtime()
        nthreads = size(self%crvec1)
        if( omp_get_max_threads() > nthreads ) THROW_HARD('shift map team exceeds the memo workspace')
        if( .not. allocated(self%shiftmap) )then
            allocate(self%shiftmap(NSHIFTMAPS), self%smwork(nthreads, NSHIFTMAPS), self%smcache(NSHIFTMAPS))
            allocate(self%sm_times(5,nthreads), source=0.d0)
            allocate(self%sm_counts(6,nthreads), source=0_int64)
        endif
        plan_flags = FFTW_MEASURE
        if( has_global_seed() .and. .not. self%benchmark_measure_fft ) plan_flags = FFTW_ESTIMATE
        k1 = self%kfromto(1)
        k2 = kstop
        if( self%shiftmap(imap)%matches(self%pftsz, [k1,k2], self%ldim(1), rho, nalpha) )then
            if( self%smcache(imap)%plan_flags == plan_flags )then
                self%smwork(:,imap)%iref = 0
                self%smwork(:,imap)%iptcl = 0
                self%sm_reuses = self%sm_reuses + 1_int64
                self%sm_setup_time = self%sm_setup_time + omp_get_wtime() - t0
                return
            endif
        endif
        call self%kill_one_shiftmap(imap)
        call self%shiftmap(imap)%new(self%pftsz, [k1, k2], self%ldim(1), rho, nalpha)
        nmax  = self%shiftmap(imap)%get_nharm_max()
        nrho  = self%shiftmap(imap)%get_nrho()
        nhalf = nalpha / 2 + 1
        ! the orders kept per magnitude and, per order, the first of the trailing magnitudes that keep it (the
        ! kernel's one product per order), 0 when the magnitudes that keep it do not trail (unsorted magnitudes)
        allocate(nharm(nrho), ir_first(0:nmax), source=0)
        do ir = 1, nrho
            nharm(ir) = self%shiftmap(imap)%get_nharm(ir)
        enddo
        do n = 0, nmax
            ir = findloc(nharm >= n, .true., dim=1)
            if( all(nharm(ir:) >= n) ) ir_first(n) = ir
        enddo
        do ithr = 1, nthreads
            allocate(self%smwork(ithr,imap)%rhat(self%nrots, k1:k2),&
                    &self%smwork(ithr,imap)%yhat(self%nrots, k1:k2),&
                    &self%smwork(ithr,imap)%prod(self%nrots, k1:k2),&
                    &self%smwork(ithr,imap)%gsum(self%nrots, 0:nmax, nrho),&
                    &self%smwork(ithr,imap)%wj(k1:k2, nrho, 0:nmax),&
                    &self%smwork(ithr,imap)%refpow(self%nrots))
            self%smwork(ithr,imap)%gsum = cmplx(0., 0., kind=sp)
            allocate(self%smwork(ithr,imap)%wj_from(k1:k2), source=0.d0)
            allocate(self%smwork(ithr,imap)%nharm(nrho), source=nharm)
            allocate(self%smwork(ithr,imap)%ir_first(0:nmax), source=ir_first)
            self%smwork(ithr,imap)%l_wj = .false.
            allocate(self%smwork(ithr,imap)%gfold(self%nrots, 0:nalpha-1), source=cmplx(0., 0., kind=sp))
            allocate(self%smwork(ithr,imap)%lw(nalpha, self%nrots, nrho))
            allocate(self%smwork(ithr,imap)%xy(2, nalpha, nrho))
            do ir = 1, nrho
                do ia = 1, nalpha
                    self%smwork(ithr,imap)%xy(:,ia,ir) = self%shiftmap(imap)%get_shift(ir, ia)
                enddo
            enddo
            self%smwork(ithr,imap)%ghalf_p = fftwf_alloc_complex(int(nhalf * self%nrots * nrho, c_size_t))
            self%smwork(ithr,imap)%gout_p  = fftwf_alloc_real(int(nalpha * self%nrots * nrho, c_size_t))
            call c_f_pointer(self%smwork(ithr,imap)%ghalf_p, self%smwork(ithr,imap)%ghalf, [nhalf, self%nrots, nrho])
            call c_f_pointer(self%smwork(ithr,imap)%gout_p,  self%smwork(ithr,imap)%gout,  [nalpha, self%nrots, nrho])
            self%smwork(ithr,imap)%iref = 0
        enddo
        ! one complex-to-real 2D transform per magnitude over (direction order, ring position), nrho of them in a
        ! batch, out of place; use the memo workspace planner policy for reproducible tests and the benchmark
        n2(1)   = int(self%nrots, c_int)
        n2(2)   = int(nalpha, c_int)
        nin(1)  = int(self%nrots, c_int)
        nin(2)  = int(nhalf, c_int)
        plan_start = 0_int64
        clock_rate = 1_int64
        if( self%benchmark_measure_fft ) call system_clock(plan_start, clock_rate)
        self%plan_shiftmap(imap) = fftwf_plan_many_dft_c2r(2_c_int, n2, int(nrho, c_int),&
            &self%smwork(1,imap)%ghalf, nin, 1_c_int, int(nhalf * self%nrots, c_int),&
            &self%smwork(1,imap)%gout,  n2,  1_c_int, int(nalpha * self%nrots, c_int), plan_flags)
        if( self%benchmark_measure_fft )then
            call system_clock(plan_end)
            write(logfhandle,'(a,i0,a,f12.6)') 'FFTW shift map ', imap, ' planning seconds: ', &
                &real(plan_end-plan_start,dp)/real(clock_rate,dp)
        endif
        if( .not. c_associated(self%plan_shiftmap(imap)) ) THROW_HARD('FFTW failed to create the shift map plan; new_shiftmap')
        self%smcache(imap)%plan_flags = plan_flags
        self%sm_builds = self%sm_builds + 1_int64
        self%sm_setup_time = self%sm_setup_time + omp_get_wtime() - t0
    end subroutine new_shiftmap

    !> The tables' coarse maps (shift_sigma > 0) on the band ending at k_joint_inpl_screen: the disk of radius_px (under the
    !! prior of width sigma_px, its weight prior_w on the squared displacement) and the window of radius_win. On request the
    !! centring disk on the lower band whose lattice step is the window's radius (k_centre; 0 and no map without such a band)
    module subroutine setup_shiftmaps( self, sigma_px, radius_px, radius_win, prior_w, k_joint_inpl_screen, k_centre )
        class(polarft_calc), intent(inout) :: self
        real(dp),            intent(in)    :: sigma_px, radius_px, radius_win
        real(dp),            intent(out)   :: prior_w
        integer,             intent(out)   :: k_joint_inpl_screen
        integer, optional,   intent(out)   :: k_centre
        if( .not. (sigma_px   > 0.d0) ) THROW_HARD('the prior needs a positive width; setup_shiftmaps')
        if( .not. (radius_px  > 0.d0) ) THROW_HARD('the disk needs a positive radius; setup_shiftmaps')
        if( .not. (radius_win > 0.d0) ) THROW_HARD('the window needs a positive radius; setup_shiftmaps')
        prior_w = 1.d0 / (2.d0 * sigma_px**2)
        k_joint_inpl_screen = joint_screen_band(self%kfromto)
        call build_map(SHIFTMAP_JOINT_INPL_SCREEN, k_joint_inpl_screen, radius_px)
        call build_map(SHIFTMAP_WINDOW, k_joint_inpl_screen, radius_win)
        if( present(k_centre) )then
            k_centre = centre_band(self%kfromto, self%ldim(1), radius_win)
            if( k_centre < k_joint_inpl_screen )then
                call build_map(SHIFTMAP_CENTRE, k_centre, radius_px)
            else
                k_centre = 0
                call self%kill_one_shiftmap(SHIFTMAP_CENTRE)
            endif
        endif

    contains

        subroutine build_map( imap, kstop, radius )
            integer,  intent(in) :: imap, kstop
            real(dp), intent(in) :: radius
            real(dp), allocatable :: rhos(:)
            real(dp) :: step
            integer  :: nrho, i, nalpha
            call map_lattice(self%ldim(1), kstop, radius, nrho, step, nalpha)
            allocate(rhos(nrho))
            do i = 1, nrho
                rhos(i) = real(i-1, dp) * step
            enddo
            call self%new_shiftmap(imap, rhos, nalpha, kstop)
            deallocate(rhos)
        end subroutine build_map

    end subroutine setup_shiftmaps

    !> The per-thread work setup_shiftmaps allocates for a team of nthreads on a calculator of half ring pftsz, band
    !! kfromto and box: the joint in-plane screen's disk of radius_px and the window of radius_win; with l_rows, as the
    !! dense fill sets them up, also the centring disk and every map's rows (setup_shiftrows)
    pure module function shiftmap_work_bytes( pftsz, kfromto, box, radius_px, radius_win, nthreads, l_rows ) result( nbytes )
        integer,  intent(in) :: pftsz, kfromto(2), box, nthreads
        real(dp), intent(in) :: radius_px, radius_win
        logical,  intent(in) :: l_rows
        integer(int64) :: nbytes
        integer        :: k_joint, k_centre
        k_joint = joint_screen_band(kfromto)
        nbytes  = map_work_bytes(k_joint, radius_px) + map_work_bytes(k_joint, radius_win)
        if( l_rows )then
            k_centre = centre_band(kfromto, box, radius_win)
            if( k_centre < k_joint ) nbytes = nbytes + map_work_bytes(k_centre, radius_px)
        endif
        nbytes = int(max(1,nthreads),int64) * nbytes

    contains

        !> one thread's work of one map: new_shiftmap's arrays and, with rows, setup_shiftrows'
        pure integer(int64) function map_work_bytes( kstop, radius ) result( b )
            integer,  intent(in) :: kstop
            real(dp), intent(in) :: radius
            real(dp)       :: step
            integer(int64) :: nrots, nkb, nr, na, nh, nm, nsh, npad, n1
            integer        :: nrho, nalpha, nmax, ir
            call map_lattice(box, kstop, radius, nrho, step, nalpha)
            nmax = 0
            do ir = 1, nrho
                nmax = max(nmax, shiftmap_harmonic_order(DTWOPI * real(kstop,dp) * real(ir-1,dp) * step / real(box,dp)))
            enddo
            nrots = 2_int64 * int(pftsz,int64)
            nkb   = int(kstop - kfromto(1) + 1,int64)
            nr    = int(nrho,int64)
            na    = int(nalpha,int64)
            nh    = int(nalpha/2 + 1,int64)
            nm    = int(nmax + 1,int64)
            ! rhat, yhat, prod, gsum, wj, refpow, wj_from, nharm, ir_first, gfold, lw, xy, ghalf, gout
            b = 24_int64*nrots*nkb + 8_int64*nrots*nm*nr + 4_int64*nkb*nr*nm + 8_int64*nrots + 8_int64*nkb + 4_int64*nr +&
                &4_int64*nm + 8_int64*nrots*na + 4_int64*na*nrots*nr + 16_int64*na*nr + 8_int64*nh*nrots*nr + 4_int64*na*nrots*nr
            if( .not. l_rows ) return
            nsh  = 1_int64 + (nr - 1_int64) * na
            npad = int(PFTC_BLOCK_NB,int64) * ((nsh + int(PFTC_BLOCK_NB,int64) - 1_int64) / int(PFTC_BLOCK_NB,int64))
            n1   = int(pftsz + 1,int64)
            ! copies, bank, rtile, rowv and roww, acc
            b = b + 16_int64*nkb*npad*n1 + 16_int64*int(kfromto(2)-kfromto(1)+1,int64)*n1 +&
                &16_int64*nkb*int(PFTC_BLOCK_NR,int64)*n1 + 8_int64*nrots + 8_int64*int(SHIFTROWS_NACC*PFTC_BLOCK_NR,int64)
        end function map_work_bytes

    end function shiftmap_work_bytes

    !> the joint in-plane screen's band: its last shell, half the alignment band's
    pure integer function joint_screen_band( kfromto ) result( kstop )
        integer, intent(in) :: kfromto(2)
        kstop = max(kfromto(1) + 1, kfromto(2) / 2)
    end function joint_screen_band

    !> the centring disk's band: a quarter of its wavelength, the lattice's step, is the window's radius
    pure integer function centre_band( kfromto, box, radius_win ) result( kstop )
        integer,  intent(in) :: kfromto(2), box
        real(dp), intent(in) :: radius_win
        kstop = max(kfromto(1) + 1, ceiling(real(box, dp) / (4.d0 * radius_win)))
    end function centre_band

    !> a map's lattice on the band ending at kstop: nrho magnitudes step apart from the origin within radius (below one
    !! step the origin and the rim) and nalpha directions
    pure subroutine map_lattice( box, kstop, radius, nrho, step, nalpha )
        integer,  intent(in)  :: box, kstop
        real(dp), intent(in)  :: radius
        integer,  intent(out) :: nrho, nalpha
        real(dp), intent(out) :: step
        step = real(box, dp) / real(kstop, dp) / 4.d0
        nrho = floor(radius / step) + 1
        if( nrho < 2 )then
            nrho = 2
            step = radius
        endif
        nalpha = shiftmap_ndirections(2 * ceiling(DTWOPI * real(kstop, dp) * real(nrho-1, dp) * step / real(box, dp)) + 3)
    end subroutine map_lattice

    !> one map's tables, work and plan released (the arrays of maps stay)
    module subroutine kill_one_shiftmap( self, imap )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: imap
        integer :: ithr
        if( .not. allocated(self%shiftmap) ) return
        call self%shiftmap(imap)%kill
        do ithr = 1, size(self%smwork, 1)
            if( allocated(self%smwork(ithr,imap)%rhat) )then
                deallocate(self%smwork(ithr,imap)%rhat, self%smwork(ithr,imap)%yhat, self%smwork(ithr,imap)%prod,&
                    &self%smwork(ithr,imap)%gsum, self%smwork(ithr,imap)%wj, self%smwork(ithr,imap)%refpow,&
                    &self%smwork(ithr,imap)%wj_from, self%smwork(ithr,imap)%nharm, self%smwork(ithr,imap)%ir_first,&
                    &self%smwork(ithr,imap)%gfold, self%smwork(ithr,imap)%lw, self%smwork(ithr,imap)%xy)
            endif
            self%smwork(ithr,imap)%l_wj = .false.
            if( c_associated(self%smwork(ithr,imap)%ghalf_p) )then
                call fftwf_free(self%smwork(ithr,imap)%ghalf_p)
                call fftwf_free(self%smwork(ithr,imap)%gout_p)
                self%smwork(ithr,imap)%ghalf_p = c_null_ptr
                self%smwork(ithr,imap)%gout_p  = c_null_ptr
                nullify(self%smwork(ithr,imap)%ghalf, self%smwork(ithr,imap)%gout)
            endif
            self%smwork(ithr,imap)%iref = 0
        enddo
        if( c_associated(self%plan_shiftmap(imap)) )then
            call fftwf_destroy_plan(self%plan_shiftmap(imap))
            self%plan_shiftmap(imap) = c_null_ptr
        endif
    end subroutine kill_one_shiftmap

    module subroutine kill_shiftmap( self )
        class(polarft_calc), intent(inout) :: self
        integer :: imap
        if( .not. allocated(self%shiftmap) ) return
        do imap = 1, NSHIFTMAPS
            call self%kill_one_shiftmap(imap)
        enddo
        deallocate(self%shiftmap, self%smwork, self%smcache, self%sm_times, self%sm_counts)
        self%sm_setup_time = 0.d0
        self%sm_builds = 0_int64
        self%sm_reuses = 0_int64
    end subroutine kill_shiftmap

    module logical function has_shiftmap( self, imap )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap
        has_shiftmap = .false.
        if( allocated(self%shiftmap) ) has_shiftmap = self%shiftmap(imap)%exists()
    end function has_shiftmap

    module subroutine shiftmap_dims( self, imap, nrho, nalpha )
        class(polarft_calc), intent(in)  :: self
        integer,             intent(in)  :: imap
        integer,             intent(out) :: nrho, nalpha
        if( .not. self%has_shiftmap(imap) ) THROW_HARD('no shift map; new_shiftmap first; shiftmap_dims')
        nrho   = self%shiftmap(imap)%get_nrho()
        nalpha = self%shiftmap(imap)%get_nalpha()
    end subroutine shiftmap_dims

    !> the shift of a grid point in the optimizer's frame: the reference's own, the one the shift matrices act in
    module function shiftmap_shift( self, imap, irho, ialpha ) result( s )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap, irho, ialpha
        real(dp) :: s(2)
        s = self%shiftmap(imap)%get_shift(irho, ialpha)
    end function shiftmap_shift

    !> the translation area of one grid cell at magnitude irho (pixels^2), the sampler's measure on the polar grid
    module real(dp) function shiftmap_cell_area( self, imap, irho )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap, irho
        shiftmap_cell_area = self%shiftmap(imap)%get_cell_area(irho)
    end function shiftmap_cell_area

    !> the particle's weighted power over the shells kfromto(1)..kstop under the current sigma2 (the joint in-plane screen's band)
    module function wsqsum_ptcl_band( self, iptcl, kstop ) result( wsq )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: iptcl, kstop
        real(dp) :: wsq
        integer  :: i, ih, k
        i   = self%pinds(iptcl)
        ih  = merge(1, 2, self%iseven(i))
        wsq = 0.d0
        if( .not. associated(self%sigma2_noise) ) THROW_HARD('no sigma2; wsqsum_ptcl_band')
        do k = self%kfromto(1), min(kstop, self%kfromto(2))
            wsq = wsq + self%kshell_sqsums_ptcls(k,i) / real(self%sigma2_noise(k,ih), dp)
        enddo
    end function wsqsum_ptcl_band

    !> The pair's cross term on map imap's grid, into the calling thread's work: the shell sums G_n[m, rho] over
    !! the map's band for every order and magnitude, then one batched 2D transform; the weighted reference power
    !! under the rotated CTF per rotation alongside, and the particle's power over the band. shiftmap_objfun_grid,
    !! shiftmap_cross and shiftmap_draw read the work on the same thread. The shell weights are the objective's: k
    !! for cc, k/sigma2 for euclid
    module subroutine gen_shiftmap( self, imap, iref, iptcl )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap, iref, iptcl
        real(dp) :: t0
        integer  :: ithr
        call self%check_ptcl_memo
        ithr = omp_get_thread_num() + 1
        t0 = omp_get_wtime()
        call gen_shiftmap_kernel(self, imap, iref, iptcl)
        self%sm_times(1,ithr) = self%sm_times(1,ithr) + omp_get_wtime() - t0
        select case(imap)
            case(SHIFTMAP_JOINT_INPL_SCREEN)
                self%sm_counts(1,ithr) = self%sm_counts(1,ithr) + 1_int64
            case(SHIFTMAP_WINDOW)
                self%sm_counts(2,ithr) = self%sm_counts(2,ithr) + 1_int64
            case default
                self%sm_counts(3,ithr) = self%sm_counts(3,ithr) + 1_int64
        end select
        self%sm_counts(6,ithr) = self%sm_counts(6,ithr) + 1_int64
    end subroutine gen_shiftmap

    !> The pair's shell sums, folded orders and grid on the calling thread's work (gen_shiftmap)
    subroutine gen_shiftmap_kernel( self, imap, iref, iptcl )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap, iref, iptcl
        type(shiftmap_work), pointer :: wk
        real(dp)    :: w(self%kfromto(1):self%kfromto(2)), wj(self%kfromto(1):self%kfromto(2))
        complex(sp) :: csum
        integer     :: ithr, i, ieo, ih, k, k0, kr, m, n, irho, nrho, nmax, nalpha, nh, jn, sgn, kb(2), k1, k2, nwrap, ir0
        if( .not. self%has_shiftmap(imap) ) THROW_HARD('no shift map; new_shiftmap first; gen_shiftmap')
        ithr   =  omp_get_thread_num() + 1
        i      =  self%pinds(iptcl)
        ieo    =  merge(REF_EVEN, REF_ODD, self%iseven(i))
        ih     =  merge(1, 2, self%iseven(i))
        wk     => self%smwork(ithr,imap)
        nrho   =  self%shiftmap(imap)%get_nrho()
        nmax   =  self%shiftmap(imap)%get_nharm_max()
        nalpha =  self%shiftmap(imap)%get_nalpha()
        kb     =  self%shiftmap(imap)%get_kfromto()
        k1     =  kb(1)
        k2     =  kb(2)
        select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                do k = k1, k2
                    w(k) = real(k, dp)
                enddo
                wk%ptclpow = 0.d0
                do k = k1, k2
                    wk%ptclpow = wk%ptclpow + self%kshell_sqsums_ptcls(k,i)
                enddo
            case(OBJFUN_EUCLID)
                if( .not. allocated(self%sigma2_wk8) ) THROW_HARD('euclid needs the sigma2 weights; gen_shiftmap')
                w(k1:k2)   = self%sigma2_wk8(k1:k2,ih)
                wk%ptclpow = self%wsqsum_ptcl_band(iptcl, k2)
            case DEFAULT
                THROW_HARD('unsupported objective; gen_shiftmap')
        end select
        wk%iref  = iref
        wk%iptcl = iptcl
        ! the Bessel-weighted shell weights of every order and magnitude, made again only when the objective's shell
        ! weights are not the ones the thread's work holds them for (another half, another objective, new sigma2)
        if( .not. (wk%l_wj .and. same_bits(wk%wj_from, w(k1:k2))) )then
            do n = 0, nmax
                do irho = 1, nrho
                    if( n > wk%nharm(irho) ) cycle
                    call self%shiftmap(imap)%shell_weights(w(k1:k2), n, irho, wj(k1:k2))
                    wk%wj(:,irho,n) = real(wj(k1:k2), sp)
                enddo
            enddo
            wk%wj_from = w(k1:k2)
            wk%l_wj    = .true.
        endif
        ! the weighted reference power under the rotated CTF: sum_k w_k FT(CTF2) FT(REF2) back-transformed is
        ! 2 nrots times the half-ring sum at every rotation (the reference term of the Euclidean kernels)
        ! (euclid: one dot product per bin of the memoised terms over the map's shells, the weights in the particle
        ! terms; cc weighs the shells by k, which the particle terms do not carry)
        k0 = self%kfromto(1)
        if( self%p_ptr%cc_objfun == OBJFUN_EUCLID )then
            call term_sums(k2-k1+1, self%pftsz+1, self%ft_ref_terms(k1-k0+1,1,iref,ieo), 2*self%nk,&
                &self%ft_ptcl_wterms(k1-k0+1,1,i), 2*self%nk, self%crvec1(ithr)%c)
        else
            do m = 1, self%pftsz+1
                csum = cmplx(0., 0., kind=sp)
                do k = k1, k2
                    csum = csum + real(w(k), sp) * self%ft_ctf2(m,k,i) * conjg(self%ft_ref_terms(k-k0+1,m,iref,ieo))
                enddo
                self%crvec1(ithr)%c(m) = csum
            enddo
        endif
        call fftwf_execute_dft_c2r(self%plan_bwd1_single, self%crvec1(ithr)%c, self%crvec1(ithr)%r)
        wk%refpow = real(self%crvec1(ithr)%r(1:self%nrots), dp) / real(2 * self%nrots, dp)
        ! the full-ring spectra from the memoised half spectra: F[nrots - m] = (-1)^m conj(F[m])
        do k = k1, k2
            kr = self%nk + k - k0 + 1
            do m = 1, self%pftsz+1
                wk%rhat(m,k) = self%ft_ref_terms(kr,m,iref,ieo)
            enddo
            wk%yhat(1:self%pftsz+1,k) = conjg(self%ft_ptcl_ctf(:,k,i))
            do m = 1, self%pftsz - 1
                sgn = 1 - 2 * mod(m, 2)
                wk%rhat(self%nrots-m+1,k) = real(sgn, sp) * conjg(self%ft_ref_terms(kr,m+1,iref,ieo))
                wk%yhat(self%nrots-m+1,k) = real(sgn, sp) *       self%ft_ptcl_ctf(m+1,k,i)
            enddo
        enddo
        ! the shell sums of every order: R^[m-n] conj(Y^[m]) by two contiguous slices, the spectral index modulo the
        ! ring (an order beyond the ring's length wraps), then their weighted sums over the shells for the magnitudes
        ! that keep the order, one product when they trail, else one per magnitude (single precision, as the spectra)
        do n = 0, nmax
            nwrap = modulo(n, self%nrots)
            if( nwrap == 0 )then
                wk%prod = wk%rhat * wk%yhat
            else
                wk%prod(1:nwrap,:)            = wk%rhat(self%nrots-nwrap+1:self%nrots,:) * wk%yhat(1:nwrap,:)
                wk%prod(nwrap+1:self%nrots,:) = wk%rhat(1:self%nrots-nwrap,:)            * wk%yhat(nwrap+1:self%nrots,:)
            endif
            ir0 = wk%ir_first(n)
            if( ir0 > 0 )then
                call shell_sums(wk, n, ir0, nrho - ir0 + 1)
            else
                do irho = 1, nrho
                    if( n <= wk%nharm(irho) ) call shell_sums(wk, n, irho, 1)
                enddo
            endif
        enddo
        ! the real part of the forward transform is the forward transform of the Hermitian half
        ! X_h[n,m] = (X[n,m] + conj(X[-n,-m]))/2; the complex-to-real transform is the backward one, so it is fed
        ! conj(X_h): one batched transform of half the size. The orders onto the direction axis, folded modulo nalpha
        ! (a_0 enters with a half), in the same pass when they stay below nalpha
        do irho = 1, nrho
            nh = wk%nharm(irho)
            if( nh < nalpha )then
                call hermitian_half(nalpha, 0.5_sp, wk%gsum(:,0:nh,irho), wk%ghalf(:,:,irho))
            else
                wk%gfold(:,0)          = 0.5_sp * wk%gsum(:,0,irho)
                wk%gfold(:,1:nalpha-1) = wk%gsum(:,1:nalpha-1,irho)
                do n = nalpha, nh
                    jn = mod(n, nalpha)
                    wk%gfold(:,jn) = wk%gfold(:,jn) + wk%gsum(:,n,irho)
                enddo
                call hermitian_half(nalpha, 1.0_sp, wk%gfold, wk%ghalf(:,:,irho))
            endif
        enddo
        call fftwf_execute_dft_c2r(self%plan_shiftmap(imap), wk%ghalf, wk%gout)
    end subroutine gen_shiftmap_kernel

    !> The weighted shell sums of order n at ncol magnitudes from ir0, gsum(:,n,ir0:) = prod wj(:,ir0:,n), the complex
    !! arrays read as interleaved reals: one real product per block of rows, the blocks small enough for the BLAS to
    !! stay on the calling thread whether or not it runs in a team
    subroutine shell_sums( wk, n, ir0, ncol )
        use, intrinsic :: iso_c_binding, only: c_loc
        type(shiftmap_work), target, intent(inout) :: wk
        integer,                     intent(in)    :: n, ir0, ncol
        real(sp), pointer, contiguous :: a(:), c(:)
        integer :: k1, nk, nrows, ldc, mblk, r0, mrows, m0
        k1    = lbound(wk%prod, 2)
        nk    = size(wk%prod, 2)
        nrows = 2 * size(wk%prod, 1)
        ldc   = nrows * size(wk%gsum, 2)
        mblk  = nrows
        if( int(nrows, int64) * int(ncol * nk, int64) > int(SGEMM_ONE_THREAD_MNK, int64) )then
            mblk = max(2, 2 * (SGEMM_ONE_THREAD_MNK / (2 * ncol * nk)))
        endif
        do r0 = 1, nrows, mblk
            mrows = min(mblk, nrows - r0 + 1)
            m0    = (r0 + 1) / 2
            call c_f_pointer(c_loc(wk%prod(m0,k1)),     a, [nrows * (nk - 1) + mrows])
            call c_f_pointer(c_loc(wk%gsum(m0,n,ir0)), c, [ldc * (ncol - 1) + mrows])
            call sgemm('N', 'N', mrows, ncol, nk, 1.0, a, nrows, wk%wj(k1,ir0,n), nk, 0.0, c, ldc)
        enddo
    end subroutine shell_sums

    !> The conjugate Hermitian half of one magnitude's direction orders G(m, j): f0 g(m, 0) at j = 0, g(m, j) for
    !! 1 <= j <= nhv (g's last column), zero beyond; gh(n+1, m) = (conj(G(m, n)) + G(-m, -n)) / 2 for n < nalpha/2 + 1,
    !! the indices modulo the ring and nalpha. gh is explicit-shape: the transform's input is a pointer view, and as a
    !! contiguous assumed-shape dummy it made the map 7 % slower at 24 threads
    pure subroutine hermitian_half( nalpha, f0, g, gh )
        integer,                 intent(in)  :: nalpha
        real(sp),                intent(in)  :: f0
        complex(sp), contiguous, intent(in)  :: g(:,0:)
        complex(sp),             intent(out) :: gh(nalpha/2+1,size(g,1))
        complex(sp) :: a, b
        integer     :: nrots, nhv, m, mm, n, j2
        nrots = size(g, 1)
        nhv   = ubound(g, 2)
        do m = 1, nrots
            mm = modulo(1 - m, nrots) + 1
            gh(1,m) = 0.5_sp * f0 * (conjg(g(m,0)) + g(mm,0))
            do n = 1, nalpha / 2
                j2 = nalpha - n
                a  = cmplx(0., 0., kind=sp)
                b  = cmplx(0., 0., kind=sp)
                if( n  <= nhv ) a = g(m,n)
                if( j2 <= nhv ) b = g(mm,j2)
                gh(n+1,m) = 0.5_sp * (conjg(a) + b)
            enddo
        enddo
    end subroutine hermitian_half

    !> two real arrays of one size hold the same bits
    pure logical function same_bits( a, b )
        real(dp), intent(in) :: a(:), b(:)
        integer :: j
        same_bits = size(a) == size(b)
        if( .not. same_bits ) return
        do j = 1, size(a)
            if( transfer(a(j), 1_int64) /= transfer(b(j), 1_int64) )then
                same_bits = .false.
                return
            endif
        enddo
    end function same_bits

    !> the cross term of the thread's pair on map imap at grid rotation irot and magnitude rho(irho), at any direction
    !! alpha (the sub-grid readout): the rotation's coefficients from the shell sums by a direct transform
    module real(dp) function shiftmap_cross( self, imap, irot, irho, alpha )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap, irot, irho
        real(dp),            intent(in) :: alpha
        complex(sp) :: a(0:self%shiftmap(imap)%get_nharm_max())
        complex(dp) :: e, em, acc
        real(dp)    :: arg
        integer     :: ithr, n, m, nh
        ithr = omp_get_thread_num() + 1
        if( self%smwork(ithr,imap)%iref < 1 ) THROW_HARD('gen_shiftmap first, on this thread; shiftmap_cross')
        nh  = self%shiftmap(imap)%get_nharm(irho)
        arg = -DTWOPI * real(irot-1, dp) / real(self%nrots, dp)
        e   = cmplx(cos(arg), sin(arg), kind=dp)
        a   = cmplx(0., 0., kind=sp)
        do n = 0, nh
            acc = cmplx(0.d0, 0.d0, kind=dp)
            em  = cmplx(1.d0, 0.d0, kind=dp)
            do m = 1, self%nrots
                acc = acc + cmplx(self%smwork(ithr,imap)%gsum(m,n,irho), kind=dp) * em
                em  = em * e
            enddo
            a(n) = cmplx(acc / real(self%nrots, dp), kind=sp)
        enddo
        shiftmap_cross = self%shiftmap(imap)%eval_rotcoeffs(a, irho, alpha)
    end function shiftmap_cross

    !> The objective of the thread's pair on map imap's grid, vals(ialpha, irot, irho): the correlation for cc, the
    !! normalised Euclidean loss L = 1 + (|CTF R|^2_w - 2 C) / wsqsum (lower is better) for euclid, over the map's
    !! band. The data term only: the sampler adds the untempered prior and the cell measure itself
    module subroutine shiftmap_objfun_grid( self, imap, vals )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap
        real(sp),                    intent(out)   :: vals(:,:,:)
        type(shiftmap_work), pointer :: wk
        real(sp) :: scal(self%nrots), offs(self%nrots)
        real(dp) :: invn
        integer  :: ithr, nrho, nalpha, irho, irot
        ithr =  omp_get_thread_num() + 1
        wk   => self%smwork(ithr,imap)
        if( wk%iref < 1 ) THROW_HARD('gen_shiftmap first, on this thread; shiftmap_objfun_grid')
        nrho   = self%shiftmap(imap)%get_nrho()
        nalpha = self%shiftmap(imap)%get_nalpha()
        if( size(vals,1) /= nalpha .or. size(vals,2) /= self%nrots .or. size(vals,3) /= nrho )then
            THROW_HARD('vals must be (nalpha, nrots, nrho); shiftmap_objfun_grid')
        endif
        ! vals = offs(irot) + scal(irot) * C, C = gout / nrots
        invn = 1.d0 / real(self%nrots, dp)
        if( self%p_ptr%cc_objfun == OBJFUN_CC )then
            offs = 0.
            scal = real(invn / sqrt(wk%refpow * wk%ptclpow), sp)
        else
            offs = real(1.d0 + wk%refpow / wk%ptclpow, sp)
            scal = real(-2.d0 * invn / wk%ptclpow, sp)
        endif
        do irho = 1, nrho
            do irot = 1, self%nrots
                vals(:,irot,irho) = offs(irot) + scal(irot) * wk%gout(:,irot,irho)
            enddo
        enddo
    end subroutine shiftmap_objfun_grid

    !> The prior over map imap's grid: a Gaussian of weight prior_w = 1 / (2 sigma^2) on the cell's shift, the
    !! increment from the particle's stored shift (the prior moves with the particle: the image is prepared at its
    !! stored shift, which the class centring moves too), times the cell's area, over every (direction, rotation,
    !! magnitude) cell. lse_prior is its log normaliser; logp0 the log mass, to that normaliser, of the origin at one
    !! rotation (the central disk: the pose of a class scored at the stored shift)
    module subroutine shiftmap_prior( self, imap, prior_w, lse_prior, logp0 )
        class(polarft_calc), intent(in)  :: self
        integer,             intent(in)  :: imap
        real(dp),            intent(in)  :: prior_w
        real(dp),            intent(out) :: lse_prior, logp0
        real(dp) :: rho, l, lmax, s, ncell
        integer  :: nrho, nalpha, irho, irho0
        if( .not. self%has_shiftmap(imap) ) THROW_HARD('no shift map; new_shiftmap first; shiftmap_prior')
        nrho   = self%shiftmap(imap)%get_nrho()
        nalpha = self%shiftmap(imap)%get_nalpha()
        ncell  = real(self%nrots, dp) * real(nalpha, dp)
        lmax   = -huge(lmax)
        do irho = 1, nrho
            rho  = self%shiftmap(imap)%get_rho(irho)
            lmax = max(lmax, -prior_w * rho * rho + self%shiftmap(imap)%get_log_area(irho))
        enddo
        s = 0.d0
        do irho = 1, nrho
            rho = self%shiftmap(imap)%get_rho(irho)
            l   = -prior_w * rho * rho + self%shiftmap(imap)%get_log_area(irho) - lmax
            if( l > -40.d0 ) s = s + ncell * exp(l)
        enddo
        lse_prior = lmax + log(s)
        ! the origin: the smallest magnitude's ring, whose cells all name one point at a rotation
        irho0 = 1
        do irho = 2, nrho
            if( self%shiftmap(imap)%get_rho(irho) < self%shiftmap(imap)%get_rho(irho0) ) irho0 = irho
        enddo
        rho   = self%shiftmap(imap)%get_rho(irho0)
        logp0 = log(real(nalpha,dp) * self%shiftmap(imap)%get_cell_area(irho0)) - prior_w * rho * rho - lse_prior
    end subroutine shiftmap_prior

    !> One pose of the thread's pair drawn from the tempered posterior over map imap's grid, with mass per cell
    !! exp(-temp L) exp(-prior_w |x|^2) area (euclid: L the normalised loss over the map's band, x the cell's shift,
    !! temp the particle's temperature over that band times the tempering factor), and the pair's evidence
    !! logz = log of the summed mass over the prior's normaliser (shiftmap_prior). l_greedy takes the cell of the
    !! largest mass instead. loss is the data term at the returned cell; the cell's shift in the optimizer's frame
    !! is shiftmap_shift(imap, irho, ialpha)
    !> The draw from the map's tempered posterior over its cells (shift magnitude, direction, rotation) under the
    !! prior on the increment, or its mode (l_greedy). With temp_phys and sdev, the posterior's width at
    !! the physical temperature is measured alongside: the standard deviation of the shift (the square root of the
    !! trace of its covariance, in the particle's axes, about the mean), the dynamic centring's state
    module subroutine shiftmap_draw( self, imap, temp, prior_w, lse_prior, l_greedy, irot, irho, ialpha, loss, logz,&
        &temp_phys, sdev, width_cutoff, ordinal )
        use simple_rnd,  only: rnd_keyed, rnd_draw_key, RND_FAM_DISK
        use simple_math, only: rotmat2d
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: imap
        real(dp),                      intent(in)    :: temp, prior_w, lse_prior
        logical,                       intent(in)    :: l_greedy
        integer,                       intent(out)   :: irot, irho, ialpha
        real(sp),                      intent(out)   :: loss
        real(dp),            optional, intent(out)   :: logz
        real(dp),            optional, intent(in)    :: temp_phys
        real(sp),            optional, intent(out)   :: sdev
        real(sp),            optional, intent(in)    :: width_cutoff
        integer,             optional, intent(in)    :: ordinal !< the draw's ordinal for the pair (the joint in-plane screen's); 0 by default
        type(shiftmap_work), pointer     :: wk
        real(sp),            allocatable :: row_weights(:), prefix(:), delta(:,:)
        real(dp) :: offs(self%nrots), scal(self%nrots), rho, lmax, s, tgt
        real(dp) :: w0, w2, mean(2), tphys, cring
        real(dp) :: t0, t1, row_loss(self%nrots), common_loss
        real(sp) :: rotmat(2,2), origin(2), local_origin(2), row_moment(2)
        real(sp) :: acoef(self%nrots), bcoef, mring, mmax, crossbase(self%nrots)
        real(sp) :: lmax_phys, physical_scale, ring_prior, row_mass, row_target
        real(sp) :: ring_phys, physical_ring_max
        integer  :: ithr, nrho, nalpha, ir, ro, j, imax(3), iord, irm
        integer  :: physical_peak(3)
        logical  :: l_width, l_mass
        l_width = present(temp_phys) .and. present(sdev)
        l_mass  = present(logz) .or. .not. l_greedy
        tphys   = temp
        if( l_width ) tphys = temp_phys
        physical_scale = 1.
        if( l_width ) physical_scale = real(tphys / temp,sp)
        ithr =  omp_get_thread_num() + 1
        wk   => self%smwork(ithr,imap)
        if( wk%iref < 1 ) THROW_HARD('gen_shiftmap first, on this thread; shiftmap_draw')
        if( self%p_ptr%cc_objfun /= OBJFUN_EUCLID ) THROW_HARD('the tempered posterior is the Gaussian noise model''s: objfun=euclid; shiftmap_draw')
        nrho   = self%shiftmap(imap)%get_nrho()
        nalpha = self%shiftmap(imap)%get_nalpha()
        t0 = omp_get_wtime()
        offs = 1.d0 + wk%refpow / wk%ptclpow
        scal = -2.d0 / (real(self%nrots, dp) * wk%ptclpow)
        ! Remove shared energies before rounding: both remaining data terms are nonnegative differences.
        ! The cell loop stays single precision; only absolute evidence needs the discarded constant.
        do ro = 1, self%nrots
            crossbase(ro) = maxval(wk%gout(:,ro,:))
            row_loss(ro) = offs(ro) + scal(ro) * real(crossbase(ro),dp)
            acoef(ro) = real(-temp * scal(ro), sp)
        enddo
        common_loss = minval(row_loss)
        do ir = 1, nrho
            rho   = self%shiftmap(imap)%get_rho(ir)
            cring = self%shiftmap(imap)%get_log_area(ir) - prior_w * rho * rho
            do ro = 1, self%nrots
                bcoef = real(cring - temp * (row_loss(ro) - common_loss), sp)
                do j = 1, nalpha
                    wk%lw(j,ro,ir) = bcoef + acoef(ro) * (wk%gout(j,ro,ir) - crossbase(ro))
                enddo
            enddo
        enddo
        ! a second pass: each magnitude's largest log mass, the first magnitude holding the maximum, and the maximum
        ! at the physical temperature (on each magnitude an increasing affine image of the tempered log mass)
        mmax      = -huge(mmax)
        irm       = 1
        lmax_phys = -huge(lmax_phys)
        physical_peak = 1
        physical_ring_max = -huge(physical_ring_max)
        do ir = 1, nrho
            mring = cells_max(nalpha * self%nrots, wk%lw(:,:,ir))
            if( mring > mmax )then
                mmax = mring
                irm  = ir
            endif
            if( l_width )then
                rho   = self%shiftmap(imap)%get_rho(ir)
                cring = self%shiftmap(imap)%get_log_area(ir) - prior_w * rho * rho
                ring_prior = real(cring,sp)
                ring_phys = physical_scale * (mring - ring_prior) + ring_prior
                if( ring_phys > lmax_phys )then
                    lmax_phys = ring_phys
                    physical_peak(3) = ir
                    physical_ring_max = mring
                endif
            endif
        enddo
        ! the maximum's first cell in the order of the grid
        imax = [1, 1, irm]
        outer_max: do ro = 1, self%nrots
            do j = 1, nalpha
                if( wk%lw(j,ro,irm) == mmax )then
                    imax = [j, ro, irm]
                    exit outer_max
                endif
            enddo
        enddo outer_max
        lmax = real(mmax, dp)
        t1 = omp_get_wtime()
        self%sm_times(4,ithr) = self%sm_times(4,ithr) + t1 - t0
        self%sm_counts(4,ithr) = self%sm_counts(4,ithr) + 1_int64
        if( present(width_cutoff) )then
            if( l_width )then
                loss = real(offs(imax(2)) + scal(imax(2)) * real(wk%gout(imax(1),imax(2),imax(3)),dp),sp)
                if( loss > width_cutoff )then
                    l_width = .false.
                    sdev = -1.
                endif
            endif
        endif
        t0 = t1
        s  = 0.d0
        w0 = 0.d0
        w2 = 0.d0
        mean = 0.d0
        if( l_width .or. .not. l_greedy ) allocate(row_weights(nalpha), prefix(nalpha), delta(2,nalpha))
        if( l_mass ) s = shiftmap_mass(wk%lw, lmax)
        if( l_width )then
            ! Float32 moment terms/partials, centered near the mass to retain narrow widths far from zero.
            ! Only row partials cross the host-double boundary; no double per-cell exponential or product.
            ! The physical mode can differ from the annealed mode in the presence of a shift prior.
            physical_mode: do ro = 1, self%nrots
                do j = 1, nalpha
                    if( wk%lw(j,ro,physical_peak(3)) == physical_ring_max )then
                        physical_peak(1:2) = [j,ro]
                        exit physical_mode
                    endif
                enddo
            enddo physical_mode
            call rotmat2d(self%get_rot(physical_peak(2)), rotmat)
            origin = matmul(real(wk%xy(:,physical_peak(1),physical_peak(3)),sp), rotmat)
            do ir = 1, nrho
                rho = self%shiftmap(imap)%get_rho(ir)
                ring_prior = real(self%shiftmap(imap)%get_log_area(ir) - prior_w*rho*rho,sp)
                do ro = 1, self%nrots
                    call shiftmap_row_weights(physical_scale*(wk%lw(:,ro,ir)-ring_prior)+ring_prior, lmax_phys, row_weights)
                    call rotmat2d(self%get_rot(ro), rotmat)
                    local_origin = matmul(origin, transpose(rotmat))
                    do j = 1, nalpha
                        delta(:,j) = real(wk%xy(:,j,ir),sp) - local_origin
                    enddo
                    w0 = w0 + real(sum_compensated(row_weights),dp)
                    row_moment(1) = sum_compensated(row_weights*delta(1,:))
                    row_moment(2) = sum_compensated(row_weights*delta(2,:))
                    mean = mean + real(matmul(row_moment,rotmat),dp)
                    w2 = w2 + real(sum_compensated(row_weights*(delta(1,:)**2+delta(2,:)**2)),dp)
                enddo
            enddo
        endif
        if( present(logz) ) logz = -temp * common_loss + lmax + log(s) - lse_prior
        if( l_width )then
            sdev = 0.
            if( w0 > 0.d0 )then
                mean = mean / w0
                sdev = real(sqrt(max(0.d0, w2 / w0 - sum(mean**2))), sp)
            endif
        endif
        self%sm_times(5,ithr) = self%sm_times(5,ithr) + omp_get_wtime() - t0
        if( l_width ) self%sm_counts(5,ithr) = self%sm_counts(5,ithr) + 1_int64
        if( l_greedy )then
            ialpha = imax(1)
            irot   = imax(2)
            irho   = imax(3)
        else
            ! the disk draw: keyed on the scope, the pair the map holds and the draw's ordinal
            if( .not. self%l_rnd_scope ) THROW_HARD('the disk draw needs the calculator''s scope (set_rnd_scope); shiftmap_draw')
            iord = 0
            if( present(ordinal) ) iord = ordinal
            tgt    = rnd_keyed(rnd_draw_key(self%rnd_scope, wk%iptcl, RND_FAM_DISK, reference=wk%iref, ordinal=iord)) * s
            s      = 0.d0
            ialpha = imax(1)
            irot   = imax(2)
            irho   = imax(3)
            outer: do ir = 1, nrho
                do ro = 1, self%nrots
                    call shiftmap_row_weights(wk%lw(:,ro,ir), real(lmax,sp), row_weights)
                    row_mass = sum_compensated(row_weights)
                    if( s + real(row_mass,dp) < tgt )then
                        s = s + real(row_mass,dp)
                        cycle
                    endif
                    row_target = real(tgt-s,sp)
                    call cumsum_compensated(row_weights, prefix)
                    do j = 1, nalpha
                        if( row_weights(j) <= 0. ) cycle
                        if( prefix(j) >= row_target )then
                            ialpha = j
                            irot   = ro
                            irho   = ir
                            exit outer
                        endif
                    enddo
                    s = s + real(row_mass,dp)
                enddo
            enddo outer
        endif
        loss = real(offs(irot) + scal(irot) * real(wk%gout(ialpha,irot,irho), dp), sp)
    end subroutine shiftmap_draw

    !> Float32 exponentials and compensated row partials; only their final sum is host double.
    pure real(dp) function shiftmap_mass( lw, lmax ) result( s )
        real(sp), intent(in) :: lw(:,:,:)
        real(dp), intent(in) :: lmax
        real(sp) :: weights(size(lw,1))
        integer  :: ir, ro
        s = 0.d0
        do ir = 1, size(lw,3)
            do ro = 1, size(lw,2)
                call shiftmap_row_weights(lw(:,ro,ir), real(lmax,sp), weights)
                s = s + real(sum_compensated(weights),dp)
            enddo
        enddo
    end function shiftmap_mass

    !> The map's truncated relative weights, in the bulk arithmetic kind shared with the GPU policy.
    pure subroutine shiftmap_row_weights( lw, lmax, weights )
        real(sp), intent(in)  :: lw(:), lmax
        real(sp), intent(out) :: weights(size(lw))
        real(sp) :: arg(size(lw))
        arg = min(80., max(0., lmax-lw))
        call exp_neg_array(size(lw), arg, weights)
        where( arg >= 40. ) weights = 0.
    end subroutine shiftmap_row_weights

    !> The largest of n contiguous log masses (one magnitude of the grid)
    real(sp) function cells_max( n, v ) result( m )
        integer,  intent(in) :: n
        real(sp), intent(in) :: v(n)
        integer :: i
        m = -huge(m)
        !$omp simd reduction(max:m)
        do i = 1, n
            m = max(m, v(i))
        enddo
    end function cells_max

    !> The posterior mode and optional physical width, without evidence or a draw.
    !! A loss strictly above width_cutoff returns sdev=-1 without reducing physical moments.
    module subroutine shiftmap_mode( self, imap, temp, prior_w, irot, irho, ialpha, loss, temp_phys, sdev, width_cutoff )
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: imap
        real(dp),                      intent(in)    :: temp, prior_w
        integer,                       intent(out)   :: irot, irho, ialpha
        real(sp),                      intent(out)   :: loss
        real(dp),            optional, intent(in)    :: temp_phys
        real(sp),            optional, intent(out)   :: sdev
        real(sp),            optional, intent(in)    :: width_cutoff
        call self%shiftmap_draw(imap, temp, prior_w, 0.d0, .true., irot=irot, irho=irho, ialpha=ialpha, &
            &loss=loss, temp_phys=temp_phys, sdev=sdev, width_cutoff=width_cutoff)
    end subroutine shiftmap_mode

    !> Cumulative thread-seconds and work counts over every map/batch in this calculator's lifetime.
    module subroutine get_shiftmap_profile( self, times, counts, geometry )
        class(polarft_calc), intent(in)  :: self
        real(dp),            intent(out) :: times(6)
        integer(int64),      intent(out) :: counts(8)
        integer, optional,   intent(out) :: geometry(3,NSHIFTMAPS)
        integer :: imap
        times = 0.d0
        counts = 0_int64
        if( allocated(self%sm_times) ) times(1:5) = sum(self%sm_times,dim=2)
        if( allocated(self%sm_counts) ) counts(1:6) = sum(self%sm_counts,dim=2)
        times(6) = self%sm_setup_time
        counts(7) = self%sm_builds
        counts(8) = self%sm_reuses
        if( present(geometry) )then
            geometry = 0
            do imap = 1, NSHIFTMAPS
                if( .not. self%has_shiftmap(imap) ) cycle
                geometry(:,imap) = [self%shiftmap(imap)%get_nrho(), self%shiftmap(imap)%get_nalpha(), &
                    &self%shiftmap(imap)%get_nharm_max()]
            enddo
        endif
    end subroutine get_shiftmap_profile

end submodule simple_polarft_shiftmap
