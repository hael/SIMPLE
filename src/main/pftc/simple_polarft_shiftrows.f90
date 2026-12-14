!@descr: polarft class submodule: a shift map's joint in-plane screen as rows of shifted particles, one copy of the particle a distinct shift of the map's lattice
! A row is the block kernel's product of a copy's terms with a reference's over the map's band (the memos' rows
! 1..nkb and nk+1..nk+nkb) and one inverse transform: the pair's normalised Euclidean loss over that band at every
! rotation, the particle shifted in its own axes. A candidate pair's rows reduce to shiftmap_mode's answers: the mode of
! the tempered posterior over (shift, rotation) and the physical width of the shift. Where a rotation is a whole number
! of the lattice's direction steps a row's loss is a cell of the map; elsewhere the map's lattice turns, the rows' does not.
submodule (simple_polarft_calc) simple_polarft_shiftrows
use simple_linalg,    only: cgemm
use simple_math,      only: exp_neg_array
use simple_defs_pftc, only: SR_WCUT => PFTC_JOINT_INPL_SCREEN_CUT
#include "simple_local_flags.inc"
implicit none

complex(sp), parameter :: SR_ONE   = cmplx(1.,0.,kind=sp), SR_ZERO = cmplx(0.,0.,kind=sp)

contains

    !> The rows of map imap: the lattice's distinct shifts (the origin once, then each radius past it in every
    !! direction, in the particle's axes), the measures of their map cells, and the per-thread work of the memo
    !! workspace's team. Outside a parallel region, after setup_shiftmaps; kept while no map is built anew
    module subroutine setup_shiftrows( self, imap )
        use simple_rnd, only: has_global_seed
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: imap
        integer        :: nrho, nalpha, ir, ia, m, nsh, nkb, kb(2), nthreads, ithr, n1, npad
        integer(c_int) :: plan_flags
        real(dp)       :: s(2)
        if( OMP_IN_PARALLEL() ) THROW_HARD('setup_shiftrows is called outside parallel regions')
        if( .not. self%has_shiftmap(imap) ) THROW_HARD('no shift map; setup_shiftmaps first; setup_shiftrows')
        if( self%p_ptr%cc_objfun /= OBJFUN_EUCLID ) THROW_HARD('the rows score the Euclidean loss: objfun=euclid; setup_shiftrows')
        nthreads = size(self%crvec1)
        if( omp_get_max_threads() > nthreads ) THROW_HARD('the rows'' team exceeds the memo workspace; setup_shiftrows')
        if( .not. allocated(self%srgeom) )then
            allocate(self%srgeom(NSHIFTMAPS), self%srwork(nthreads, NSHIFTMAPS))
            allocate(self%sr_times(4,nthreads), source=0.d0)
            allocate(self%sr_counts(3+NSHIFTMAPS,nthreads), source=0_int64)
            ! a short last tile's transforms, planned on the block kernel's scratch as the calculator plans
            plan_flags = FFTW_MEASURE
            if( has_global_seed() .and. .not. self%benchmark_measure_fft ) plan_flags = FFTW_ESTIMATE
            self%plan_rows_half = fftwf_plan_many_dft_c2r(1_c_int, [int(self%nrots,c_int)], int(PFTC_BLOCK_NR/2,c_int),&
                &self%bwork(1)%ct, [int(self%pftsz+1,c_int)], 1_c_int, int(self%pftsz+1,c_int), self%bwork(1)%out,&
                &[int(self%nrots,c_int)], 1_c_int, int(self%nrots,c_int), plan_flags)
            if( .not. c_associated(self%plan_rows_half) ) THROW_HARD('FFTW failed to plan the rows'' half tile')
        endif
        if( self%srgeom(imap)%nsh > 0 .and. self%srgeom(imap)%map_builds == self%sm_builds ) return
        call kill_one_shiftrows(self, imap)
        nrho   = self%shiftmap(imap)%get_nrho()
        nalpha = self%shiftmap(imap)%get_nalpha()
        kb     = self%shiftmap(imap)%get_kfromto()
        if( self%shiftmap(imap)%get_rho(1) /= 0.d0 ) THROW_HARD('the lattice starts at the origin; setup_shiftrows')
        do ir = 2, nrho
            if( .not. (self%shiftmap(imap)%get_rho(ir) > self%shiftmap(imap)%get_rho(ir-1)) )then
                THROW_HARD('the lattice''s radii rise; setup_shiftrows')
            endif
        enddo
        nsh = 1 + (nrho - 1) * nalpha
        nkb = kb(2) - kb(1) + 1
        n1  = self%pftsz + 1
        associate( geo => self%srgeom(imap) )
            geo%nsh    = nsh
            geo%nkb    = nkb
            geo%nrho   = nrho
            geo%nalpha = nalpha
            allocate(geo%sh(2,nsh), geo%rho2(nsh), geo%logarea(nsh), geo%logmult(nsh))
            geo%sh(:,1)    = 0.
            geo%rho2(1)    = 0.d0
            geo%logarea(1) = self%shiftmap(imap)%get_log_area(1)
            geo%logmult(1) = log(real(nalpha, dp))
            do ir = 2, nrho
                do ia = 1, nalpha
                    m = 1 + (ir - 2) * nalpha + ia
                    s = self%shiftmap(imap)%get_shift(ir, ia)
                    geo%sh(:,m)    = real(s, sp)
                    ! the moments' squared magnitude of the shift they hold (single precision), so a narrow width is
                    ! no rounding of the two magnitudes
                    geo%rho2(m)    = real(geo%sh(1,m),dp)**2 + real(geo%sh(2,m),dp)**2
                    geo%logarea(m) = self%shiftmap(imap)%get_log_area(ir)
                    geo%logmult(m) = 0.d0
                enddo
            enddo
            geo%map_builds = self%sm_builds
        end associate
        ! the copies padded to whole product rows: the padding stays zero
        npad = PFTC_BLOCK_NB * ((nsh + PFTC_BLOCK_NB - 1) / PFTC_BLOCK_NB)
        do ithr = 1, nthreads
            associate( wk => self%srwork(ithr,imap) )
                allocate(wk%copies(2*nkb, npad, n1), source=SR_ZERO)
                allocate(wk%bank(2*self%nk, n1), wk%rtile(2*nkb, PFTC_BLOCK_NR, n1))
                allocate(wk%rowv(self%nrots), wk%roww(self%nrots), wk%acc(SHIFTROWS_NACC, PFTC_BLOCK_NR))
                wk%iptcl = 0
            end associate
        enddo
    end subroutine setup_shiftrows

    !> the rows of every map released (with the memo workspace)
    module subroutine kill_shiftrows( self )
        class(polarft_calc), intent(inout) :: self
        integer :: imap
        if( .not. allocated(self%srgeom) ) return
        do imap = 1, NSHIFTMAPS
            call kill_one_shiftrows(self, imap)
        enddo
        deallocate(self%srgeom, self%srwork, self%sr_times, self%sr_counts)
        if( c_associated(self%plan_rows_half) ) call fftwf_destroy_plan(self%plan_rows_half)
        self%plan_rows_half = c_null_ptr
    end subroutine kill_shiftrows

    !> one map's rows released (the arrays of maps stay)
    subroutine kill_one_shiftrows( self, imap )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: imap
        integer :: ithr
        associate( geo => self%srgeom(imap) )
            if( allocated(geo%sh) ) deallocate(geo%sh, geo%rho2, geo%logarea, geo%logmult)
            geo%nsh = 0
            geo%nkb = 0
        end associate
        do ithr = 1, size(self%srwork, 1)
            associate( wk => self%srwork(ithr,imap) )
                if( allocated(wk%copies) ) deallocate(wk%copies, wk%bank, wk%rtile, wk%rowv, wk%roww, wk%acc)
                wk%iptcl = 0
            end associate
        enddo
    end subroutine kill_one_shiftrows

    !> The particle's copies at every distinct shift of map imap's lattice into the calling thread's work, each kept on the
    !! band's rows: the origin's the memoised terms, the others memoize_shifted_ptcl's. With a centre (a shift in the
    !! particle's axes) the lattice is moved to it, and the screen that follows counts its shifts from there
    module subroutine shiftrows_copies( self, imap, iptcl, centre )
        class(polarft_calc), target,   intent(inout) :: self
        integer,                       intent(in)    :: imap, iptcl
        real(sp),            optional, intent(in)    :: centre(2)
        type(shiftrows_work), pointer :: wk
        real(dp) :: t0
        integer  :: ithr, i, j, m, m0, nkb, n1
        call check_shiftrows(self, imap)
        call self%check_ptcl_memo
        call self%check_euclid_weights
        ithr =  omp_get_thread_num() + 1
        wk   => self%srwork(ithr,imap)
        i    =  self%pinds(iptcl)
        nkb  =  self%srgeom(imap)%nkb
        n1   =  self%pftsz + 1
        t0   =  omp_get_wtime()
        wk%centre = 0.
        if( present(centre) ) wk%centre = centre
        ! the lattice's origin is the particle as memoised unless the lattice is moved
        m0 = 1
        if( all(wk%centre == 0.) )then
            do j = 1, n1
                wk%copies(1:nkb,1,j)       = self%ft_ptcl_wterms(1:nkb,j,i)
                wk%copies(nkb+1:2*nkb,1,j) = self%ft_ptcl_wterms(self%nk+1:self%nk+nkb,j,i)
            enddo
            m0 = 2
        endif
        do m = m0, self%srgeom(imap)%nsh
            call self%memoize_shifted_ptcl(iptcl, self%srgeom(imap)%sh(:,m) + wk%centre, wk%bank)
            do j = 1, n1
                wk%copies(1:nkb,m,j)       = wk%bank(1:nkb,j)
                wk%copies(nkb+1:2*nkb,m,j) = wk%bank(self%nk+1:self%nk+nkb,j)
            enddo
        enddo
        wk%iptcl      = iptcl
        wk%ptcl_gen   = self%ptcl_gen_memo
        wk%sigma2_gen = self%sigma2_gen_memo
        self%sr_times(1,ithr)  = self%sr_times(1,ithr) + omp_get_wtime() - t0
        self%sr_counts(1,ithr) = self%sr_counts(1,ithr) + int(self%srgeom(imap)%nsh - 1, int64)
    end subroutine shiftrows_copies

    !> The joint in-plane screen of nr references for the particle whose copies the thread holds: per pair the tempered mode over map
    !! imap's (shift, rotation) cells under the prior prior_w, taken at the copies' centre plus the cell's shift (irot, xy in
    !! the reference's frame at irot, loss) and the shift's width at temp_phys; a pair's values depend on its column only
    module subroutine shiftrows_joint_inpl_screen( self, imap, iptcl, nr, irefs, temp, prior_w, temp_phys, irot, xy, loss, sdev )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap, iptcl, nr
        integer,                     intent(in)    :: irefs(nr)
        real(dp),                    intent(in)    :: temp, prior_w, temp_phys
        integer,                     intent(out)   :: irot(nr)
        real(sp),                    intent(out)   :: xy(2,nr), loss(nr), sdev(nr)
        type(shiftrows_work), pointer :: wk
        real(sp) :: rnorm
        real(dp) :: mw, mx, my
        integer  :: ithr, ieo, r0, nt, ir, m, r
        call check_shiftrows(self, imap)
        ithr = omp_get_thread_num() + 1
        if( ithr > size(self%bwork) ) THROW_HARD('the team exceeds the block kernel''s work; shiftrows_joint_inpl_screen')
        wk => self%srwork(ithr,imap)
        if( wk%iptcl /= iptcl ) THROW_HARD('the thread holds another particle''s copies: shiftrows_copies first')
        call self%check_ptcl_memo
        call self%check_euclid_weights
        if( wk%ptcl_gen /= self%ptcl_gen_memo .or. wk%sigma2_gen /= self%sigma2_gen_memo )then
            THROW_HARD('the copies predate the particle or sigma2 memo: shiftrows_copies again')
        endif
        if( .not. allocated(self%ft_ref_terms) ) THROW_HARD('the references are not memoized; shiftrows_joint_inpl_screen')
        if( nr < 1 ) return
        if( minval(irefs) < 1 .or. maxval(irefs) > self%nrefs ) THROW_HARD('reference out of range; shiftrows_joint_inpl_screen')
        ieo   = merge(REF_EVEN, REF_ODD, self%iseven(self%pinds(iptcl)))
        rnorm = band_rnorm(self, imap, iptcl)
        do r0 = 1, nr, PFTC_BLOCK_NR
            nt = min(PFTC_BLOCK_NR, nr - r0 + 1)
            call rows_tile(self, imap, ithr, ieo, nt, irefs(r0:r0+nt-1), rnorm, temp, prior_w, temp_phys)
            do ir = 1, nt
                r = r0 + ir - 1
                m = nint(wk%acc(2,ir))
                if( m < 1 ) THROW_HARD('no finite loss in a pair''s rows; shiftrows_joint_inpl_screen')
                irot(r)  = nint(wk%acc(3,ir))
                loss(r)  = real(wk%acc(4,ir), sp)
                xy(:,r)  = shift_ptcl2ref(self%srgeom(imap)%sh(:,m), self%get_rot(irot(r)))
                mw = wk%acc(6,ir)
                sdev(r) = 0.
                if( mw > 0.d0 )then
                    mx = wk%acc(7,ir) / mw
                    my = wk%acc(8,ir) / mw
                    sdev(r) = real(sqrt(max(0.d0, wk%acc(9,ir) / mw - mx * mx - my * my)), sp)
                endif
            enddo
        enddo
        self%sr_counts(3,ithr)      = self%sr_counts(3,ithr)      + int(nr, int64)
        self%sr_counts(3+imap,ithr) = self%sr_counts(3+imap,ithr) + int(nr, int64)
    end subroutine shiftrows_joint_inpl_screen

    !> The rows against the map at the rotations that are whole direction steps, for one pair on the calling thread:
    !! every cell of map imap at those rotations against its copy's row (maxdiff the largest difference of the losses,
    !! ncells the cells compared, nrots_coin the rotations). Builds the pair's map and the particle's copies
    module subroutine shiftrows_agreement( self, imap, iref, iptcl, maxdiff, ncells, nrots_coin )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap, iref, iptcl
        real(dp),                    intent(out)   :: maxdiff
        integer,                     intent(out)   :: ncells, nrots_coin
        type(shiftrows_work), pointer     :: wk
        real(sp),             allocatable :: vals(:,:,:), rows(:,:)
        real(sp) :: rnorm, u(2), cellsh(2)
        integer  :: ithr, ieo, nalpha, nrho, p, ir, ia, m, mbest, c0, b, nb, icol
        maxdiff    = 0.d0
        ncells     = 0
        nrots_coin = 0
        call check_shiftrows(self, imap)
        ithr   = omp_get_thread_num() + 1
        wk     => self%srwork(ithr,imap)
        nalpha = self%srgeom(imap)%nalpha
        nrho   = self%srgeom(imap)%nrho
        allocate(vals(nalpha,self%nrots,nrho), rows(self%nrots,self%srgeom(imap)%nsh))
        call self%gen_shiftmap(imap, iref, iptcl)
        call self%shiftmap_objfun_grid(imap, vals)
        call self%shiftrows_copies(imap, iptcl)
        ieo   = merge(REF_EVEN, REF_ODD, self%iseven(self%pinds(iptcl)))
        rnorm = band_rnorm(self, imap, iptcl)
        ! every row of the pair, through the joint in-plane screen's product and transforms
        call gather_tile(self, imap, ithr, ieo, 1, [iref])
        do c0 = 1, self%srgeom(imap)%nsh, PFTC_BLOCK_NB
            nb = min(PFTC_BLOCK_NB, self%srgeom(imap)%nsh - c0 + 1)
            call tile_rows(self, imap, ithr, c0, nb, 1)
            do b = 1, nb
                icol = (b - 1) * PFTC_BLOCK_NR + 1
                rows(:,c0+b-1) = 1. + self%bwork(ithr)%out(:,icol) * rnorm
            enddo
        enddo
        do p = 1, self%nrots
            if( modulo(int(p - 1, int64) * int(nalpha, int64), int(self%nrots, int64)) /= 0_int64 ) cycle
            nrots_coin = nrots_coin + 1
            do ir = 1, nrho
                do ia = 1, nalpha
                    ! the cell's shift in the particle's axes is one of the copies
                    cellsh = real(self%shiftmap(imap)%get_shift(ir, ia), sp)
                    u      = shift_ref2ptcl(cellsh, self%get_rot(p))
                    mbest  = 1
                    do m = 2, self%srgeom(imap)%nsh
                        if( sum((self%srgeom(imap)%sh(:,m) - u)**2) < sum((self%srgeom(imap)%sh(:,mbest) - u)**2) ) mbest = m
                    enddo
                    if( sum((self%srgeom(imap)%sh(:,mbest) - u)**2) > 1.e-6 * (1. + sum(u**2)) )then
                        THROW_HARD('a cell at a whole direction step is no copy''s shift; shiftrows_agreement')
                    endif
                    maxdiff = max(maxdiff, abs(real(rows(p,mbest), dp) - real(vals(ia,p,ir), dp)))
                    ncells  = ncells + 1
                enddo
            enddo
        enddo
        deallocate(vals, rows)
    end subroutine shiftrows_agreement

    !> thread-seconds and counts over the calculator's lifetime: copies, products, transforms and reductions; copies
    !! made, rows reduced, pairs screened, and the pairs of each map
    module subroutine get_shiftrows_profile( self, times, counts, map_pairs, work_bytes )
        class(polarft_calc),      intent(in)  :: self
        real(dp),                 intent(out) :: times(4)
        integer(int64),           intent(out) :: counts(3)
        integer(int64), optional, intent(out) :: map_pairs(NSHIFTMAPS)
        integer(int64), optional, intent(out) :: work_bytes
        integer(int64) :: tot(3+NSHIFTMAPS)
        integer        :: imap
        times = 0.d0
        tot   = 0_int64
        if( allocated(self%sr_times)  ) times = sum(self%sr_times,  dim=2)
        if( allocated(self%sr_counts) ) tot   = sum(self%sr_counts, dim=2)
        counts = tot(1:3)
        if( present(map_pairs) ) map_pairs = tot(4:3+NSHIFTMAPS)
        if( present(work_bytes) )then
            work_bytes = 0_int64
            if( .not. allocated(self%srwork) ) return
            ! Each thread has the same six arrays for a given map. The FFT plans reuse bwork.
            do imap = 1, NSHIFTMAPS
                associate( wk => self%srwork(1,imap) )
                    if( allocated(wk%copies) ) work_bytes = work_bytes + size(self%srwork,1,kind=int64) * (&
                        &8_int64*(size(wk%copies,kind=int64) + size(wk%bank,kind=int64) + size(wk%rtile,kind=int64)) + &
                        &4_int64*(size(wk%rowv,kind=int64) + size(wk%roww,kind=int64)) + 8_int64*size(wk%acc,kind=int64))
                end associate
            enddo
        endif
    end subroutine get_shiftrows_profile

    ! ===== private

    subroutine check_shiftrows( self, imap )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap
        if( imap < 1 .or. imap > NSHIFTMAPS ) THROW_HARD('no such shift map; check_shiftrows')
        if( .not. allocated(self%srgeom) ) THROW_HARD('no rows; setup_shiftrows first')
        if( self%srgeom(imap)%nsh < 1 ) THROW_HARD('no rows of this map; setup_shiftrows first')
        if( .not. self%has_shiftmap(imap) ) THROW_HARD('the rows'' map is gone; setup_shiftrows again')
        if( self%sm_builds /= self%srgeom(imap)%map_builds ) THROW_HARD('a map was built after setup_shiftrows; set the rows up again')
    end subroutine check_shiftrows

    !> the inverse of a row's loss normalisation: the particle's weighted power over the map's band times 2 nrots
    real(sp) function band_rnorm( self, imap, iptcl ) result( rnorm )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: imap, iptcl
        integer :: kb(2)
        kb    = self%shiftmap(imap)%get_kfromto()
        rnorm = real(1.d0 / (self%wsqsum_ptcl_band(iptcl, kb(2)) * real(2 * self%nrots, dp)), sp)
    end function band_rnorm

    !> the tile's width for nt references: the block kernel's, or half of it for a short last tile
    pure integer function tile_width( nt ) result( ncol )
        integer, intent(in) :: nt
        ncol = PFTC_BLOCK_NR
        if( nt <= PFTC_BLOCK_NR / 2 ) ncol = PFTC_BLOCK_NR / 2
    end function tile_width

    !> nt references' band terms gathered bin by bin into the thread's tile, zero columns past nt in its width
    subroutine gather_tile( self, imap, ithr, ieo, nt, irefs )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap, ithr, ieo, nt
        integer,                     intent(in)    :: irefs(nt)
        integer :: j, ir, nkb, ncol
        nkb  = self%srgeom(imap)%nkb
        ncol = tile_width(nt)
        associate( wk => self%srwork(ithr,imap) )
            do j = 1, self%pftsz + 1
                do ir = 1, nt
                    wk%rtile(1:nkb,ir,j)       = self%ft_ref_terms(1:nkb,j,irefs(ir),ieo)
                    wk%rtile(nkb+1:2*nkb,ir,j) = self%ft_ref_terms(self%nk+1:self%nk+nkb,j,irefs(ir),ieo)
                enddo
                if( nt < ncol ) wk%rtile(:,nt+1:ncol,j) = SR_ZERO
            enddo
        end associate
    end subroutine gather_tile

    !> the rows of copies c0..c0+nb-1 against the gathered tile of nt references into the block kernel's work: the
    !! product of every bin (PFTC_BLOCK_NB by the tile's width, the padding zero), then each copy's inverse transforms
    subroutine tile_rows( self, imap, ithr, c0, nb, nt )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap, ithr, c0, nb, nt
        real(dp) :: t0, t1
        integer  :: j, b, ir, icol, n1, n2kb, ncol
        n1   = self%pftsz + 1
        n2kb = 2 * self%srgeom(imap)%nkb
        ncol = tile_width(nt)
        associate( wk => self%srwork(ithr,imap), bw => self%bwork(ithr) )
            t0 = omp_get_wtime()
            ! D(b,ir) = sum_k conj(C(k,b)) G(k,ir), the conjugate of the pair's sums, as the block kernel forms it
            do j = 1, n1
                call cgemm('C', 'N', PFTC_BLOCK_NB, ncol, n2kb, SR_ONE, wk%copies(1,c0,j), n2kb,&
                    &wk%rtile(1,1,j), n2kb, SR_ZERO, bw%prods(1,1,j), PFTC_BLOCK_NB)
            enddo
            t1 = omp_get_wtime()
            do b = 1, nb
                do ir = 1, ncol
                    icol = (b - 1) * PFTC_BLOCK_NR + ir
                    bw%ct(1:n1,icol) = conjg(bw%prods(b,ir,1:n1))
                enddo
                icol = (b - 1) * PFTC_BLOCK_NR + 1
                if( ncol == PFTC_BLOCK_NR )then
                    call fftwf_execute_dft_c2r(self%plan_block, bw%ct(:,icol:icol+PFTC_BLOCK_NR-1),&
                        &bw%out(:,icol:icol+PFTC_BLOCK_NR-1))
                else
                    call fftwf_execute_dft_c2r(self%plan_rows_half, bw%ct(:,icol:icol+ncol-1), bw%out(:,icol:icol+ncol-1))
                endif
            enddo
            self%sr_times(2,ithr) = self%sr_times(2,ithr) + (t1 - t0)
            self%sr_times(3,ithr) = self%sr_times(3,ithr) + (omp_get_wtime() - t1)
        end associate
    end subroutine tile_rows

    !> one tile of nt candidate references: every row of the particle's copies reduced into each pair's accumulators
    subroutine rows_tile( self, imap, ithr, ieo, nt, irefs, rnorm, temp, prior_w, temp_phys )
        class(polarft_calc), target, intent(inout) :: self
        integer,                     intent(in)    :: imap, ithr, ieo, nt
        integer,                     intent(in)    :: irefs(nt)
        real(sp),                    intent(in)    :: rnorm
        real(dp),                    intent(in)    :: temp, prior_w, temp_phys
        real(dp) :: t0, ct, cx, cy
        integer  :: c0, nb, b, m, ir, icol
        t0 = omp_get_wtime()
        call gather_tile(self, imap, ithr, ieo, nt, irefs)
        self%sr_times(2,ithr) = self%sr_times(2,ithr) + (omp_get_wtime() - t0)
        associate( wk => self%srwork(ithr,imap), geo => self%srgeom(imap), bw => self%bwork(ithr) )
            cx = real(wk%centre(1), dp)
            cy = real(wk%centre(2), dp)
            do ir = 1, nt
                wk%acc(:,ir) = 0.d0
                wk%acc(1,ir) = -huge(1.d0)
                wk%acc(5,ir) = -huge(1.d0)
            enddo
            do c0 = 1, geo%nsh, PFTC_BLOCK_NB
                nb = min(PFTC_BLOCK_NB, geo%nsh - c0 + 1)
                call tile_rows(self, imap, ithr, c0, nb, nt)
                t0 = omp_get_wtime()
                do b = 1, nb
                    m  = c0 + b - 1
                    ! the prior at the copy's shift from the particle's stored one; the moments stay about the lattice's origin
                    ct = geo%logarea(m) - prior_w * (geo%rho2(m) + cx * (2.d0 * real(geo%sh(1,m), dp) + cx) +&
                        &cy * (2.d0 * real(geo%sh(2,m), dp) + cy))
                    do ir = 1, nt
                        icol = (b - 1) * PFTC_BLOCK_NR + ir
                        call reduce_row(self%nrots, bw%out(:,icol), rnorm, ct, temp, temp_phys, geo%logmult(m),&
                            &real(geo%sh(1,m), dp), real(geo%sh(2,m), dp), geo%rho2(m), m, wk%rowv, wk%roww, wk%acc(:,ir))
                    enddo
                enddo
                self%sr_times(4,ithr)  = self%sr_times(4,ithr)  + (omp_get_wtime() - t0)
                self%sr_counts(2,ithr) = self%sr_counts(2,ithr) + int(nb * nt, int64)
            enddo
        end associate
    end subroutine rows_tile

    !> One row (copy m, its log cell measure ct with the prior) into its pair's accumulators: the losses
    !! 1 + out rnorm, the tempered mode (the first rotation of the smallest loss, the first copy of the largest mass),
    !! and the physical mass and moments with the running peak (a row wholly SR_WCUT below it adds nothing)
    subroutine reduce_row( n, out, rnorm, ct, temp, tphys, logmult, sx, sy, r2, m, rowv, roww, acc )
        integer,  intent(in)    :: n, m
        real(sp), intent(in)    :: out(n), rnorm
        real(dp), intent(in)    :: ct, temp, tphys, logmult, sx, sy, r2
        real(sp), intent(inout) :: rowv(n), roww(n)
        real(dp), intent(inout) :: acc(SHIFTROWS_NACC)
        real(dp) :: lw, lph, scale, srow
        real(sp) :: lmin, tf, omin
        integer  :: p, pmin
        ! the loss rises with the transform (rnorm > 0): its smallest value and first place give the row's best
        omin = row_min(n, out)
        pmin = 1
        do p = 1, n
            if( out(p) == omin )then
                pmin = p
                exit
            endif
        enddo
        lmin = 1. + omin * rnorm
        lw   = ct - temp * real(lmin, dp)
        if( lw > acc(1) )then
            acc(1) = lw
            acc(2) = real(m, dp)
            acc(3) = real(pmin, dp)
            acc(4) = real(lmin, dp)
        endif
        lph = ct - tphys * real(lmin, dp)
        if( lph <= acc(5) - real(SR_WCUT, dp) ) return
        tf = real(tphys, sp)
        do p = 1, n
            rowv(p) = min(EXP_NEG_XCUT, tf * ((1. + out(p) * rnorm) - lmin))
        enddo
        call exp_neg_array(n, rowv, roww)
        srow = 0.d0
        do p = 1, n
            if( rowv(p) < SR_WCUT ) srow = srow + real(roww(p), dp)
        enddo
        if( lph > acc(5) )then
            scale  = exp(acc(5) - lph)
            acc(6:9) = acc(6:9) * scale
            acc(5) = lph
        endif
        srow   = srow * exp(lph - acc(5) + logmult)
        acc(6) = acc(6) + srow
        acc(7) = acc(7) + srow * sx
        acc(8) = acc(8) + srow * sy
        acc(9) = acc(9) + srow * r2
    end subroutine reduce_row

    !> the smallest of n values
    real(sp) function row_min( n, v ) result( m )
        integer,  intent(in) :: n
        real(sp), intent(in) :: v(n)
        integer :: i
        m = huge(m)
        !$omp simd reduction(min:m)
        do i = 1, n
            m = min(m, v(i))
        enddo
    end function row_min

end submodule simple_polarft_shiftrows
