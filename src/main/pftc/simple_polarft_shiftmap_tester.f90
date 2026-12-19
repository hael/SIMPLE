!@descr: white-box unit tests of the polar calculator's shift-map kernel (gen_shiftmap and its readers), a submodule of simple_polarft_calc
! The kernel must equal the mechanics (simple_polar_shiftmap) and the calculator's objective for cc and euclid at
! random poses, keep orders beyond the ring and the angular Nyquist, give the same grids on four threads as on one,
! sum the shells per magnitude for unsorted magnitudes and in row blocks past the BLAS's calling-thread bound (a
! serial caller with a wide candidate pool gets the team's grids), draw from the tempered posterior with the physical width,
! round a zero prior width, keep its map cache through the lifecycle, match the joint in-plane screen's width and the disk, and its
! cost is tabled against the coarse grid.
submodule (simple_polarft_calc) simple_polarft_shiftmap_tester
use simple_rnd,                    only: rnd_scope_key, RND_PROG_REFINE3D, RND_PASS_ALIGN
use simple_linalg,                 only: SGEMM_ONE_THREAD_MNK
use, intrinsic :: iso_fortran_env, only: int64
use simple_polar_shiftmap,         only: shiftmap_ndirections
use simple_test_polar_fixture,     only: shift_args, magnitudes, rotate_half_ring
use simple_test_utils
implicit none

contains

    module subroutine run_all_polarft_shiftmap_tests()
        write(*,'(A)') '**** running all polar shift map kernel tests ****'
        call test_kernel_identity('cc')
        call test_kernel_identity('euclid')
        call test_orders_beyond_ring()
        call test_angular_nyquist()
        call test_kernel_threads()
        call test_unsorted_magnitudes()
        call test_blocked_shell_sums()
        call test_kernel_draw()
        call test_physical_width()
        call test_zero_prior_width_rounding()
        call test_map_cache_lifecycle()
        call test_joint_inpl_screen_width_identity()
        call test_disk_within_radius()
        call test_work_bytes()
        call test_kernel_timing()
        call test_dists_single_precision()
        call test_cell_scoring_single_precision()
        call test_residual_precision_oracle()
        call test_shiftmap_energy_offset()
        call test_narrow_offset_width()
    end subroutine run_all_polarft_shiftmap_tests

    ! Full memo/FFT scores against direct residuals of planted polar observations, including ambiguous references.
    subroutine test_residual_precision_oracle()
        use simple_eul_prob_tab_utils, only: draw_posterior_row
        integer,             parameter           :: NR = 3, NP = 2, NAL = 24
        real,                parameter           :: BANK_SHIFT(2) = [1.25, -0.5]
        real,                parameter           :: AMPS(3) = [0.03125, 1., 32.], NOISES(3) = [0.01, 0.3, 2.]
        real(dp),            parameter           :: TEMPS(3) = [100.d0, 1000.d0, 10000.d0], LOG_ODDS_TOL = 0.01d0
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: calc
        real,                allocatable, target :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:), seed_refs(:,:,:,:), rot(:,:), bank(:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), ds(:), weights(:)
        real(dp),            allocatable         :: oracle(:), post(:), expected(:)
        real(sp),            allocatable         :: joint_ds(:,:), joint_weights(:)
        real(dp),            allocatable         :: joint_oracle(:,:), joint_post(:), joint_expected(:)
        complex(dp),         allocatable         :: phase(:,:)
        real(dp),            allocatable         :: ax(:,:), ay(:,:)
        complex(dp) :: residual, observation
        real(dp)    :: den, num, wk, err, maxerr, odds_err, tv, max_tv, temp, budget, arg
        real        :: picked
        integer     :: kb(2), ia, ino, ih, ip, ir, ish, k, j, r, nrot, which, true_rot
        write(*,'(A)') 'test_residual_precision_oracle'
        allocate(p, calc)
        call make_pftc_kernel(p, calc, 'euclid', 1, 64, 1., 48., 6., NAL, NR, NP, &
            &sigma2, refs, ptcls, ctfs, kb, seed=20261201)
        allocate(seed_refs, source=refs)
        nrot = calc%get_nrots()
        allocate(rot(NAL,kb(1):kb(2)), ds(nrot), weights(nrot), oracle(nrot), post(nrot), expected(nrot))
        allocate(joint_ds(NR*nrot,2), joint_weights(NR*nrot), joint_oracle(NR*nrot,2), &
            &joint_post(NR*nrot), joint_expected(NR*nrot))
        allocate(bank(2*(kb(2)-kb(1)+1),NAL+1), ax(NAL,kb(1):kb(2)), ay(NAL,kb(1):kb(2)), &
            &phase(NAL,kb(1):kb(2)))
        call shift_args(NAL, kb, 64, ax, ay)
        do k = kb(1),kb(2)
            do j = 1,NAL
                arg = ax(j,k)*real(BANK_SHIFT(1),dp)+ay(j,k)*real(BANK_SHIFT(2),dp)
                phase(j,k) = cmplx(cos(arg),-sin(arg),dp)
            enddo
        enddo
        maxerr = 0.d0
        odds_err = 0.d0
        max_tv = 0.d0
        do ia = 1,size(AMPS)
            do ino = 1,size(NOISES)
                refs = AMPS(ia) * seed_refs
                ! A nearby view and an unrelated view share the same half convention.
                refs(:,:,2,:) = refs(:,:,1,:) + 0.002 * refs(:,:,2,:)
                do ih = 1,2
                    do ir = 1,NR
                        call calc%set_ref_pft(ir, refs(:,:,ir,ih), iseven=(ih == 1))
                    enddo
                enddo
                do ip = 1,NP
                    ih = merge(1,2,mod(ip,2) == 0)
                    true_rot = 3 + 4*ip
                    call rotate_half_ring(NAL, kb(2)-kb(1)+1, refs(:,kb(1):kb(2),1,ih), true_rot, rot)
                    do k = kb(1),kb(2)
                        do j = 1,NAL
                            ptcls(j,k,ip) = ctfs(j,k,ip)*rot(j,k) + NOISES(ino)*AMPS(ia)* &
                                &seed_refs(j,k,3,ih)*real(kb(1))/real(k)
                        enddo
                    enddo
                    call calc%set_ptcl_pft(ip, ptcls(:,:,ip))
                enddo
                call calc%memoize_refs
                call calc%memoize_ptcls
                call calc%memoize_sigma2_weights
                do ip = 1,NP
                    ih = merge(1,2,mod(ip,2) == 0)
                    den = 0.d0
                    do k = kb(1),kb(2)
                        wk = real(k,dp)/real(sigma2(k,ih),dp)
                        den = den + wk*sum(abs(cmplx(ptcls(:,k,ip),kind=dp))**2)
                    enddo
                    do ir = 1,NR
                        do ish = 1,2
                            if( ish == 1 )then
                                call calc%gen_euclid_dists(ir, ip, [0.,0.], ds)
                            else
                                call calc%memoize_shifted_ptcl(ip, BANK_SHIFT, bank)
                                call calc%gen_euclid_dists_bank(ir, ip, bank, ds)
                            endif
                            do r = 1,nrot
                                call rotate_half_ring(NAL, kb(2)-kb(1)+1, refs(:,kb(1):kb(2),ir,ih), r, rot)
                                num = 0.d0
                                do k = kb(1),kb(2)
                                    wk = real(k,dp)/real(sigma2(k,ih),dp)
                                    do j = 1,NAL
                                        observation = cmplx(ptcls(j,k,ip),kind=dp)
                                        if( ish == 2 ) observation = observation*phase(j,k)
                                        residual = observation - &
                                            &real(ctfs(j,k,ip),dp)*cmplx(rot(j,k),kind=dp)
                                        num = num + wk*abs(residual)**2
                                    enddo
                                enddo
                                oracle(r) = num/den
                            enddo
                            joint_ds((ir-1)*nrot+1:ir*nrot,ish) = ds
                            joint_oracle((ir-1)*nrot+1:ir*nrot,ish) = oracle
                            if( ino == 1 .and. ir == 1 .and. ish == 1 ) call assert_int(3+4*ip, minloc(ds,dim=1), &
                                &'the full memo path recovers the planted rotation at high signal')
                            err = maxval(abs(real(ds,dp)-oracle))
                            maxerr = max(maxerr,err)
                            ! FFT and weighted products: a conservative 64 single-rounding units on the loss scale.
                            budget = 64.d0*real(epsilon(1.),dp)*max(1.d0,maxval(oracle))
                            call assert_true(err <= budget, 'memo scores match independent direct residuals')
                            do k = 1,size(TEMPS)
                                temp = TEMPS(k)
                                expected = exp(-temp*(oracle-minval(oracle)))
                                expected = expected/sum(expected)
                                call draw_posterior_row(nrot, ds, real(temp), weights, 0.5d0, which, picked)
                                post = real(weights,dp)/sum(real(weights,dp))
                                tv = 0.5d0*sum(abs(post-expected))
                                max_tv = max(max_tv,tv)
                                ! Compare relative logits only where the oracle assigns appreciable mass.
                                err = maxval(abs(temp*((real(ds,dp)-minval(real(ds,dp))) - &
                                    &(oracle-minval(oracle)))), mask=expected > 1.d-6)
                                odds_err = max(odds_err,err)
                                call assert_true(err <= LOG_ODDS_TOL, 'memo rounding preserves populated posterior log odds within 0.01 nat')
                                call assert_true(tv <= LOG_ODDS_TOL, 'memo posterior moves at most one percent probability mass')
                            enddo
                        enddo
                    enddo
                    ! Competing references must share one normalizer: the nearby view deliberately retains mass.
                    do ish = 1,2
                        do k = 1,size(TEMPS)
                            temp = TEMPS(k)
                            joint_expected = exp(-temp*(joint_oracle(:,ish)-minval(joint_oracle(:,ish))))
                            joint_expected = joint_expected/sum(joint_expected)
                            call draw_posterior_row(NR*nrot, joint_ds(:,ish), real(temp), joint_weights, 0.5d0, which, picked)
                            joint_post = real(joint_weights,dp)/sum(real(joint_weights,dp))
                            tv = 0.5d0*sum(abs(joint_post-joint_expected))
                            max_tv = max(max_tv,tv)
                            err = maxval(abs(temp*((real(joint_ds(:,ish),dp)-minval(real(joint_ds(:,ish),dp))) - &
                                &(joint_oracle(:,ish)-minval(joint_oracle(:,ish))))), mask=joint_expected > 1.d-6)
                            odds_err = max(odds_err,err)
                            call assert_true(err <= LOG_ODDS_TOL, 'memo rounding preserves competing-reference log odds within 0.01 nat')
                            call assert_true(tv <= LOG_ODDS_TOL, 'memo posterior preserves probability mass between competing references')
                        enddo
                    enddo
                enddo
            enddo
        enddo
        write(*,'(A,3ES12.4)') '  direct residual: max loss, log odds, TV errors ', maxerr, odds_err, max_tv
        call calc%kill
        deallocate(p, calc, sigma2, refs, ptcls, seed_refs, rot, bank, phase, ax, ay, ctfs, ds, weights, oracle, post, expected)
        deallocate(joint_ds, joint_weights, joint_oracle, joint_post, joint_expected)
    end subroutine test_residual_precision_oracle

    ! A shared reference-energy offset changes evidence but cannot change a shift posterior or its resolved mode.
    subroutine test_shiftmap_energy_offset()
        integer,             parameter           :: NA = 8
        real(dp),            parameter           :: RHOS(1) = [1.d0], OFFSETS(3) = [0.d0, 1.d0, 8.d0]
        real(dp),            parameter           :: TEMPS(3) = [128.d0, 8192.d0, 1048576.d0], GAP = 0.03125d0
        real(dp),            parameter           :: PROB_TOL = 128.d0*real(epsilon(1.),dp)
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable, target :: calc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:)
        real(dp),            allocatable         :: expected(:,:), actual(:,:)
        type(shiftmap_work), pointer             :: wk
        real(dp) :: logz, zref, tv, max_tv, val, maxval_ref, temp, mean(2), xy(2), theta, width_ref
        real(dp) :: reference_max, reference_value, cross_anchor
        integer  :: reference_mode(2)
        real(sp) :: loss, width
        integer  :: kb(2), nrot, io, it, icase, j, r, irot, irho, ialpha
        write(*,'(A)') 'test_shiftmap_energy_offset'
        allocate(p, calc)
        call make_pftc_kernel(p, calc, 'euclid', 1, 64, 1., 48., 6., 24, 1, 1, &
            &sigma2, refs, ptcls, ctfs, kb, seed=20261202)
        call calc%new_shiftmap(SHIFTMAP_FULL, RHOS, NA, kb(2))
        call calc%gen_shiftmap(SHIFTMAP_FULL, 1, 1)
        wk => calc%smwork(1,SHIFTMAP_FULL)
        nrot = calc%get_nrots()
        allocate(expected(NA,nrot), actual(NA,nrot))
        wk%ptclpow = 1.d0
        max_tv = 0.d0
        do icase = 1,2
            do it = 1,size(TEMPS)
                temp = TEMPS(it)
                do r = 1,nrot
                    do j = 1,NA
                        val = -GAP*real((r-7)**2+(j-4)**2,dp)
                        cross_anchor = real(icase-1,dp)*real(r,dp)/16.d0
                        wk%gout(j,r,1) = real(cross_anchor+val*real(nrot,dp)/(2.d0*TEMP))
                        expected(j,r) = 2.d0*TEMP*(real(wk%gout(j,r,1),dp)-cross_anchor)/real(nrot,dp)
                    enddo
                enddo
                maxval_ref = maxval(expected)
                zref = maxval_ref + log(sum(exp(expected-maxval_ref)))
                expected = exp(expected-zref)
                mean = 0.d0
                do r = 1,nrot
                    theta = real(calc%get_rot(r),dp)*DTWOPI/360.d0
                    do j = 1,NA
                        xy = wk%xy(:,j,1)
                        mean = mean+expected(j,r)*[xy(1)*cos(theta)-xy(2)*sin(theta), &
                            &xy(1)*sin(theta)+xy(2)*cos(theta)]
                    enddo
                enddo
                width_ref = sqrt(max(0.d0,RHOS(1)**2-sum(mean**2)))
                do io = 1,size(OFFSETS)
                    do r = 1,nrot
                        cross_anchor = real(icase-1,dp)*real(r,dp)/16.d0
                        wk%refpow(r) = 1.d0+OFFSETS(io)+2.d0*cross_anchor/real(nrot,dp)
                    enddo
                    ! Unrounded scalar log masses resolve the planted mode independently of the grid storage.
                    reference_max = -huge(reference_max)
                    do r = 1,nrot
                        do j = 1,NA
                            reference_value = -temp*((1.d0+wk%refpow(r)/wk%ptclpow) - &
                                &2.d0*real(wk%gout(j,r,1),dp)/(real(nrot,dp)*wk%ptclpow))
                            if( reference_value > reference_max )then
                                reference_max = reference_value
                                reference_mode = [r,j]
                            endif
                        enddo
                    enddo
                    call assert_true(all(reference_mode == [7,4]), 'the scalar reference resolves the planted mode')
                    call calc%shiftmap_draw(SHIFTMAP_FULL, TEMP, 0.d0, 0.d0, .true., irot, irho, ialpha, loss,&
                        &logz, temp_phys=temp, sdev=width)
                    actual = exp(real(wk%lw(:,:,1),dp)-maxval(real(wk%lw(:,:,1),dp)))
                    actual = actual/sum(actual)
                    tv = 0.5d0*sum(abs(actual-expected))
                    max_tv = max(max_tv,tv)
                    call assert_int(7, irot, 'a common energy offset preserves the resolved rotation')
                    call assert_int(4, ialpha, 'a common energy offset preserves the resolved shift cell')
                    call assert_true(tv <= PROB_TOL, 'common energy offsets preserve shift probability mass')
                    call assert_true(abs((logz+TEMP*(2.d0+OFFSETS(io)))-calc%shiftmap(SHIFTMAP_FULL)%get_log_area(1)-zref) <= PROB_TOL, &
                        &'shift evidence retains its common energy offset')
                    call assert_true(abs(real(width,dp)-width_ref) <= PROB_TOL, 'common offsets preserve the physical shift width')
                    write(*,'(A,I1,A,ES10.3,A,F5.1,A,ES12.4,A,2I5)') '  case ', icase, ' temperature ', temp, &
                        &' offset ', OFFSETS(io), &
                        &': TV ', tv, ' mode ', irot, ialpha
                enddo
            enddo
        enddo
        write(*,'(A,ES12.4)') '  common-offset max TV ', max_tv
        call calc%kill
        deallocate(p, calc, sigma2, refs, ptcls, ctfs, expected, actual)
    end subroutine test_shiftmap_energy_offset

    ! Two neighbouring radii have a known nonzero width even far from zero, where raw float32 moments cancel.
    subroutine test_narrow_offset_width()
        real(dp),            parameter           :: RHOS(2) = [16.d0, 16.d0+2.d0**(-10)], TEMP = 128.d0
        real(dp),            parameter           :: PRIOR_RHOS(3) = [0.d0, RHOS], PHYSICAL_TEMP = 1280.d0
        integer,             parameter           :: ROTATIONS(3) = [1, 7, 22]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable, target :: calc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:)
        type(shiftmap_work), pointer             :: wk
        real(dp) :: areas(2), expected, maxerr, ratio
        real(sp) :: loss, width
        integer  :: kb(2), i, irot, irho, ialpha, nrot
        write(*,'(A)') 'test_narrow_offset_width'
        allocate(p, calc)
        call make_pftc_kernel(p, calc, 'euclid', 1, 64, 1., 48., 6., 24, 1, 1, &
            &sigma2, refs, ptcls, ctfs, kb, seed=20261203)
        call calc%new_shiftmap(SHIFTMAP_FULL, RHOS, 8, kb(2))
        call calc%gen_shiftmap(SHIFTMAP_FULL, 1, 1)
        wk => calc%smwork(1,SHIFTMAP_FULL)
        nrot = calc%get_nrots()
        wk%ptclpow = 1.d0
        wk%refpow = 1.d0
        areas = [calc%shiftmap(SHIFTMAP_FULL)%get_cell_area(1), calc%shiftmap(SHIFTMAP_FULL)%get_cell_area(2)]
        ! The geometry is exactly representable in float32; a two-point distribution has variance p1*p2*distance**2.
        expected = (RHOS(2)-RHOS(1))*sqrt(product(areas))/sum(areas)
        maxerr = 0.d0
        do i = 1,size(ROTATIONS)
            wk%gout = real(-50.d0*real(nrot,dp)/(2.d0*TEMP),sp)
            wk%gout(1,ROTATIONS(i),:) = 0.
            call calc%shiftmap_mode(SHIFTMAP_FULL, TEMP, 0.d0, irot, irho, ialpha, loss, temp_phys=TEMP, sdev=width)
            maxerr = max(maxerr,abs(real(width,dp)-expected))
            call assert_true(width > 0., 'a concentrated off-origin posterior retains its nonzero width')
            call assert_true(abs(real(width,dp)-expected) < 1.d-7, 'float32 centered moments recover the closed-form two-point width')
        enddo
        write(*,'(A,2ES12.4)') '  narrow posterior width and maximum error ', expected, maxerr
        ! A shift prior keeps the annealed mode at the origin, while the physical mass is narrowly at radius 16.
        call calc%new_shiftmap(SHIFTMAP_FULL, PRIOR_RHOS, 8, kb(2))
        call calc%gen_shiftmap(SHIFTMAP_FULL, 1, 1)
        wk => calc%smwork(1,SHIFTMAP_FULL)
        wk%ptclpow = 1.d0
        wk%refpow = 1.d0
        wk%gout = -3.*real(nrot)
        wk%gout(1,1,1) = -0.5*real(nrot)
        wk%gout(1,1,2:3) = 0.
        ratio = exp(calc%shiftmap(SHIFTMAP_FULL)%get_log_area(3) - calc%shiftmap(SHIFTMAP_FULL)%get_log_area(2) - &
            &(RHOS(2)**2-RHOS(1)**2))
        expected = (RHOS(2)-RHOS(1))*sqrt(ratio)/(1.d0+ratio)
        call calc%shiftmap_mode(SHIFTMAP_FULL, TEMP, 1.d0, irot, irho, ialpha, loss, temp_phys=PHYSICAL_TEMP, sdev=width)
        call assert_int(1, irho, 'the annealed mode stays at zero under the shift prior')
        call assert_true(abs(real(width,dp)-expected) < 1.d-7, 'physical moments center on physical mass despite a different annealed mode')
        write(*,'(A,2ES12.4)') '  prior-separated physical width and error ', expected, abs(real(width,dp)-expected)
        call calc%kill
        deallocate(p, calc, sigma2, refs, ptcls, ctfs)
    end subroutine test_narrow_offset_width

    ! The cell scoring of shiftmap_draw (single precision, the mode found in a second pass) against the double scoring
    ! of the same grid: every pair of the fixture at the particle's temperature times 0.1, 1 and 10, on SCORE_SEEDS:
    ! the largest difference of the log masses over the temperature (the loss's units) within SCORE_ABSTOL; the modes
    ! that differ from the double scoring's are reported
    subroutine test_cell_scoring_single_precision()
        use simple_eul_prob_tab_utils, only: posterior_temperature
        integer, parameter :: NREFS = 4, NPTCLS = 6
        ! the calibration seed, then the two judged seeds; four times the calibration's largest error passes the
        ! Euclidean distance's ceiling, so the tolerance is the ceiling
        integer,             parameter           :: SCORE_SEEDS(3) = [20261129, 20261130, 20261131]
        real,                parameter           :: SCORE_ABSTOL   = 4.8e-7
        real(dp),            parameter           :: SIGMA = 3.d0, RADIUS = 6.d0, TSCALES(3) = [0.1d0, 1.d0, 10.d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable, target :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:)
        real(dp),            allocatable         :: rhos(:), log_ref(:,:,:)
        type(shiftmap_work), pointer             :: wk
        real(dp) :: prior_w, temp, step, rho, pen, loga, l, lmax, errseed, errmax
        real(sp) :: loss
        integer  :: kfromto(2), nrots, nrho, nalpha, iseed, iref, iptcl, it, ir, ro, j
        integer  :: irot, irho, ialpha, imax(3), nmode, npairs
        write(*,'(A)') 'test_cell_scoring_single_precision'
        errmax = 0.d0
        nmode  = 0
        npairs = 0
        do iseed = 1, size(SCORE_SEEDS)
            allocate(p, pftc)
            call make_pftc_kernel(p, pftc, 'euclid', 1, 64, 1.0, 48.0, 6.0, 48, NREFS, NPTCLS, sigma2, refs, ptcls,&
                &ctfs, kfromto, seed=SCORE_SEEDS(iseed))
            nrots  = pftc%get_nrots()
            step   = 64.d0 / real(kfromto(2),dp) / 4.d0
            call magnitudes(RADIUS, step, rhos)
            nalpha = shiftmap_ndirections(2 * ceiling(DTWOPI * real(kfromto(2),dp) * rhos(size(rhos)) / 64.d0) + 3)
            call pftc%new_shiftmap(SHIFTMAP_FULL, rhos, nalpha, kfromto(2))
            call pftc%shiftmap_dims(SHIFTMAP_FULL, nrho, nalpha)
            allocate(log_ref(nalpha,nrots,nrho))
            prior_w = 1.d0 / (2.d0 * SIGMA**2)
            wk => pftc%smwork(1,SHIFTMAP_FULL)
            errseed = 0.d0
            do iptcl = 1, NPTCLS
                do iref = 1, NREFS
                    call pftc%gen_shiftmap(SHIFTMAP_FULL, iref, iptcl)
                    do it = 1, size(TSCALES)
                        temp = TSCALES(it) * real(posterior_temperature(pftc%wsqsum_ptcl_now(iptcl), pftc%get_pftsz()), dp)
                        call pftc%shiftmap_mode(SHIFTMAP_FULL, temp, prior_w, irot, irho, ialpha, loss)
                        ! the double scoring of the same grid (the replaced kernel) and its mode
                        lmax = -huge(lmax)
                        imax = 1
                        do ir = 1, nrho
                            rho  = pftc%shiftmap(SHIFTMAP_FULL)%get_rho(ir)
                            loga = pftc%shiftmap(SHIFTMAP_FULL)%get_log_area(ir)
                            pen  = prior_w * rho * rho
                            do ro = 1, nrots
                                do j = 1, nalpha
                                    l = -temp * ((1.d0 + wk%refpow(ro) / wk%ptclpow) - 2.d0 / (real(nrots,dp) *&
                                        &wk%ptclpow) * real(wk%gout(j,ro,ir),dp)) - pen + loga
                                    log_ref(j,ro,ir) = l
                                    if( l > lmax )then
                                        lmax = l
                                        imax = [j, ro, ir]
                                    endif
                                enddo
                            enddo
                        enddo
                        ! Relative log masses define the law; the production grid omits a common energy.
                        errseed = max(errseed, maxval(abs((real(wk%lw,dp)-maxval(real(wk%lw,dp))) - &
                            &(log_ref-lmax)))/temp)
                        if( any([ialpha, irot, irho] /= imax) ) nmode = nmode + 1
                        npairs = npairs + 1
                    enddo
                enddo
            enddo
            write(*,'(A,I9,A,ES10.3)') '  seed ', SCORE_SEEDS(iseed),&
                &': largest |single - double| log mass over the temperature ', errseed
            errmax = max(errmax, errseed)
            call pftc%kill
            deallocate(refs, ptcls, ctfs, rhos, log_ref, p, pftc)
            if( allocated(sigma2) ) deallocate(sigma2)
        enddo
        write(*,'(A,I5,A,I5)') '  modes differing from the double scoring''s: ', nmode, ' of ', npairs
        call assert_true(errmax <= SCORE_ABSTOL, 'the single-precision log masses are the double ones within the tolerance')
    end subroutine test_cell_scoring_single_precision

    ! The calculator's distance conversion (euclid_dists_from_crvec, single precision) against the double conversion
    ! of the same inverse FFT row and norm, over every pair of the fixture at three shifts and on DISTS_SEEDS: the
    ! largest absolute difference of the valid distances within DISTS_ABSTOL, the invalid marker where the double has it
    subroutine test_dists_single_precision()
        integer, parameter :: NREFS = 4, NPTCLS = 8
        ! the calibration seed, then the two judged seeds; the tolerance is four times the calibration's largest error
        integer,             parameter           :: DISTS_SEEDS(3) = [20261129, 20261130, 20261131]
        real,                parameter           :: DISTS_ABSTOL   = 4.77e-7
        real(sp),            parameter           :: SHIFTS(2,3)    = reshape([0.,0., 1.3,-0.6, -2.1,0.8], [2,3])
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), dists(:)
        real(sp) :: rsyn(4), dsyn(4)
        real(dp) :: norm, v, vmax
        real     :: errseed, errmax
        integer  :: kfromto(2), nrots, iseed, iref, iptcl, is, irot, nvalid, nmarker
        write(*,'(A)') 'test_dists_single_precision'
        vmax    = -log(real(TINY,dp))
        errmax  = 0.
        nmarker = 0
        do iseed = 1, size(DISTS_SEEDS)
            allocate(p, pftc)
            call make_pftc_kernel(p, pftc, 'euclid', 1, 64, 1.0, 48.0, 6.0, 48, NREFS, NPTCLS, sigma2, refs, ptcls,&
                &ctfs, kfromto, seed=DISTS_SEEDS(iseed))
            nrots = pftc%get_nrots()
            allocate(dists(nrots))
            errseed = 0.
            nvalid  = 0
            do iptcl = 1, NPTCLS
                do iref = 1, NREFS
                    do is = 1, size(SHIFTS,2)
                        call pftc%gen_euclid_dists(iref, iptcl, SHIFTS(:,is), dists)
                        ! the row's inverse FFT stays in the calling thread's buffer, the norm is gen_euclid_crvec's
                        norm = pftc%wsqsum_ptcl_now(iptcl) * real(2*nrots, dp)
                        do irot = 1, nrots
                            v = 1.d0 + real(pftc%crvec1(1)%r(irot), dp) / norm
                            if( v > vmax )then
                                if( dists(irot) /= huge(dists) ) nmarker = nmarker + 1
                            else
                                errseed = max(errseed, abs(dists(irot) - real(v, sp)))
                                nvalid  = nvalid + 1
                            endif
                        enddo
                    enddo
                enddo
            enddo
            write(*,'(A,I9,A,I7,A,ES10.3)') '  seed ', DISTS_SEEDS(iseed), ': ', nvalid,&
                &' distances, largest |single - double| ', errseed
            errmax = max(errmax, errseed)
            call pftc%kill
            deallocate(refs, ptcls, ctfs, dists, p, pftc)
            if( allocated(sigma2) ) deallocate(sigma2)
        enddo
        call assert_true(errmax <= DISTS_ABSTOL, 'the single-precision distances are the double ones within the tolerance')
        call assert_int(0, nmarker, 'the invalid marker where the double conversion has it')
        ! the bound: rows below it convert, rows above it carry the marker
        norm = 1000.d0
        rsyn = real([0.5d0, vmax - 1.d0, vmax + 1.d0, 1.d6] - 1.d0, sp) * real(norm, sp)
        call euclid_dists_from_crvec(4, rsyn, norm, dsyn)
        call assert_true(all(dsyn(1:2) < huge(dsyn)), 'a distance below the bound converts')
        call assert_true(all(dsyn(3:4) == huge(dsyn)), 'a distance above the bound is the invalid marker')
    end subroutine test_dists_single_precision

    ! The kernel's fixture: nrefs random band-limited references with distinct halves, nptcls particles alternating
    ! odd and even (particle 1 odd), each with its own angularly varying |CTF| (set_ptcl_ctfmat), the memoised
    ! spectra; for euclid two different shell-dependent sigma2 spectra, kept by the caller while the calculator
    ! lives. pftsz_in 0 lets the parameters derive pftsz from the mask; seed draws the data from that seed (params%new
    ! reseeds, so a seed set before the call does not reach the data)
    subroutine make_pftc_kernel( p, pftc, objfun, nthr, box, smpd, mskdiam, lp, pftsz_in, nrefs, nptcls, sigma2, refs,&
        &ptcls, ctfs, kfromto, seed )
        class(parameters), target,              intent(inout) :: p
        class(polarft_calc),                    intent(inout) :: pftc
        character(len=*),                       intent(in)    :: objfun
        integer,                                intent(in)    :: nthr, box, pftsz_in, nrefs, nptcls
        real,                                   intent(in)    :: smpd, mskdiam, lp
        real,              allocatable, target, intent(inout) :: sigma2(:,:)
        complex(sp),       allocatable,         intent(out)   :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),          allocatable,         intent(out)   :: ctfs(:,:,:)
        integer,                                intent(out)   :: kfromto(2)
        integer,           optional,            intent(in)    :: seed
        type(cmdline) :: cline
        real          :: theta
        integer       :: k, pp, pdim(3), iref, iptcl, pftsz, ieo
        call cline%set('box',     real(box))
        call cline%set('smpd',    smpd)
        call cline%set('mskdiam', mskdiam)
        if( pftsz_in > 0 ) call cline%set('pftsz', real(pftsz_in))
        call cline%set('nptcls',  real(nptcls))
        call cline%set('nthr',    real(nthr))
        call cline%set('ctf',     'yes')
        call cline%set('objfun',  objfun)
        call p%new(cline)
        if( present(seed) ) call set_fixed_seed(seed)
        kfromto = [2, min(box/2 - 1, max(3, nint(real(box) * smpd / lp)))]
        call pftc%new(p, nrefs, [1,nptcls], kfromto)
        call pftc%set_rnd_scope(rnd_scope_key(20261105_int64, RND_PROG_REFINE3D, RND_PASS_ALIGN, 1))
        pftsz = pftc%get_pftsz()
        pdim  = pftc%get_pdim_interp()
        allocate(refs(pdim(1),pdim(2):pdim(3),nrefs,2), ptcls(pdim(1),pdim(2):pdim(3),nptcls), source=cmplx(0.,0.))
        allocate(ctfs(pdim(1),pdim(2):pdim(3),nptcls), source=1.0)
        do iref = 1, nrefs
            do ieo = 1, 2
                do k = kfromto(1), kfromto(2)
                    do pp = 1, pftsz
                        refs(pp,k,iref,ieo) = cmplx(gasdev(), gasdev())
                    enddo
                enddo
                call pftc%set_ref_pft(iref, refs(:,:,iref,ieo), iseven=(ieo == 1))
            enddo
        enddo
        do iptcl = 1, nptcls
            do k = kfromto(1), kfromto(2)
                do pp = 1, pftsz
                    theta = real(pp-1) * TWOPI / real(2*pftsz)
                    ptcls(pp,k,iptcl) = cmplx(gasdev(), gasdev())
                    ctfs(pp,k,iptcl)  = 0.3 + 0.7 * abs(sin(0.15 * real(k) * (1. + 0.1 * real(iptcl)) + 0.8 * cos(2. * theta + 0.3)))
                enddo
            enddo
            call pftc%set_eo(iptcl, mod(iptcl,2) == 0)
            call pftc%set_ptcl_ctfmat(iptcl, ctfs(:,:,iptcl))
            call pftc%set_ptcl_pft(iptcl, ptcls(:,:,iptcl))
        enddo
        call pftc%memoize_refs
        call pftc%memoize_ptcls
        if( trim(objfun) == 'euclid' )then
            if( allocated(sigma2) ) deallocate(sigma2)
            allocate(sigma2(kfromto(1):kfromto(2),2))
            do k = kfromto(1), kfromto(2)
                sigma2(k,1) = 0.5 + 0.1 * real(k)
                sigma2(k,2) = 0.8 + 0.05 * real(k)
            enddo
            call pftc%assign_sigma2_noise(sigma2)
        endif
    end subroutine make_pftc_kernel

    ! The kernel against the mechanics class and the calculator, particle 1 (odd, its own CTF) against reference 2's
    ! odd half: at random grid poses, including the four rotations that exercise every branch of the rotation, the
    ! cross term equals the mechanics class's with the objective's weights, and the grid's objective equals
    ! gen_corr_for_rot_8 (euclid returns exp(-L)); the zero-magnitude row is the unshifted objective at every
    ! rotation; a grid with fewer directions than orders is exact on its directions (the folding). The kernel's
    ! spectra and transforms are single precision, so the agreement is 1e-6 of the Cauchy-Schwarz scale of the cross
    ! term (the mechanics are exact in double precision); for euclid the error is also given in the sampler's
    ! units, T |dL| at the particle's temperature.
    subroutine test_kernel_identity( objfun )
        use simple_eul_prob_tab_utils, only: posterior_temperature
        character(len=*), intent(in) :: objfun
        integer,             parameter           :: NALPHA     = 20, NRHO = 5, NTRIALS = 60, NALPHA_FOLD = 7, K_JOINT_INPL_SCREEN = 6
        real(dp),            parameter           :: RHOS(NRHO) = [0.d0, 1.5d0, 4.d0, 9.d0, 15.d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), vals(:,:,:), vals_before(:,:,:)
        real(dp),            allocatable         :: w(:)
        complex(dp),         allocatable         :: Q(:,:), A(:,:)
        type(polar_shiftmap) :: sm
        real(dp)             :: scale, alpha, c_mech, c_kern, err_mech, err_grid, err_zero, err_fold, val_ref, val_map, s(2), temp
        real(dp)             :: err_nats
        integer              :: kfromto(2), pftsz, nrots, nmax, k, itrial, irot, ir, j, branch_rots(4), nrho_c, nalpha_c
        write(*,'(A)') 'test_kernel_identity ('//trim(objfun)//')'
        call set_fixed_seed(20261102)
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, objfun, 1, 64, 1.0, 48.0, 6.0, 48, 2, 1, sigma2, refs, ptcls, ctfs, kfromto)
        pftsz = pftc%get_pftsz()
        nrots = pftc%get_nrots()
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, NALPHA, kfromto(2))
        call assert_true(pftc%has_shiftmap(SHIFTMAP_FULL), 'the calculator holds a shift map')
        call pftc%shiftmap_dims(SHIFTMAP_FULL, nrho_c, nalpha_c)
        call assert_int(NRHO,   nrho_c,   'the calculator holds the grid magnitudes')
        call assert_int(NALPHA, nalpha_c, 'the calculator holds the grid directions')
        call sm%new(pftsz, kfromto, 64, RHOS, NALPHA)
        nmax = sm%get_nharm_max()
        allocate(w(kfromto(1):kfromto(2)), Q(pftsz,kfromto(1):kfromto(2)), A(-nmax:nmax,NRHO), vals(NALPHA,nrots,NRHO))
        do k = kfromto(1), kfromto(2)
            if( trim(objfun) == 'cc' )then
                w(k) = real(k,dp)
            else
                w(k) = real(k,dp) / real(sigma2(k,2),dp)
            endif
        enddo
        ! the Cauchy-Schwarz scale of the cross term with the CTF on the particle side
        scale = 0.d0
        do k = kfromto(1), kfromto(2)
            scale = scale + w(k) * sqrt(sum(real(refs(:,k,2,2)*conjg(refs(:,k,2,2)),dp)) * &
                &sum(real(ctfs(:,k,1)**2 * ptcls(:,k,1)*conjg(ptcls(:,k,1)),dp)))
        enddo
        temp = 0.d0
        if( trim(objfun) == 'euclid' ) temp = real(posterior_temperature(pftc%wsqsum_ptcl_now(1), pftsz), dp)
        call pftc%gen_shiftmap(SHIFTMAP_FULL, 2, 1)
        call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals)
        if( trim(objfun) == 'cc' )then
            allocate(vals_before,source=vals)
            call pftc%memoize_sigma2_weights
            call pftc%gen_shiftmap(SHIFTMAP_FULL, 2, 1)
            call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals)
            call assert_true(all(vals == vals_before), 'CC map weights survive a noise refresh without sigma2')
            deallocate(vals_before)
        endif
        branch_rots = [1, pftsz, pftsz + 1, nrots]
        err_mech = 0.d0
        err_grid = 0.d0
        err_nats = 0.d0
        do itrial = 1, NTRIALS + 4
            if( itrial <= 4 )then
                irot = branch_rots(itrial)
                ir   = 1 + mod(itrial, NRHO)
                j    = 1 + mod(3 * itrial, NALPHA)
            else
                irot = min(nrots,  1 + int(ran3() * real(nrots)))
                ir   = min(NRHO,   1 + int(ran3() * real(NRHO)))
                j    = min(NALPHA, 1 + int(ran3() * real(NALPHA)))
            endif
            alpha = real(ran3(),dp) * DTWOPI
            call sm%cross_spectrum(refs(:,kfromto(1):kfromto(2),2,2), ptcls(:,kfromto(1):kfromto(2),1),&
                &ctfs(:,kfromto(1):kfromto(2),1), irot, Q)
            call sm%coeffs(Q, w, A)
            c_mech   = sm%eval(A, ir, alpha)
            c_kern   = pftc%shiftmap_cross(SHIFTMAP_FULL, irot, ir, alpha)
            err_mech = max(err_mech, abs(c_kern - c_mech))
            s       = pftc%shiftmap_shift(SHIFTMAP_FULL, ir, j)
            val_ref = pftc%gen_corr_for_rot_8(2, 1, s, irot)
            if( trim(objfun) == 'cc' )then
                val_map = real(vals(j,irot,ir), dp)
            else
                val_map  = exp(-real(vals(j,irot,ir), dp))
                err_nats = max(err_nats, temp * abs(real(vals(j,irot,ir), dp) + log(val_ref)))
            endif
            err_grid = max(err_grid, abs(val_map - val_ref))
        enddo
        write(*,'(A,ES10.2,A,ES10.2)') '  max |kernel - mechanics| ', err_mech, ' at scale ', scale
        write(*,'(A,ES10.2)')          '  max |grid objective - gen_corr_for_rot_8| ', err_grid
        if( trim(objfun) == 'euclid' ) write(*,'(A,ES10.2,A)') '  max T |dL| ', err_nats, ' nats at the particle''s temperature'
        call assert_true(err_mech <= 1.d-6 * scale, 'the kernel''s cross term is the mechanics class''s at random poses')
        call assert_true(err_grid <= 1.d-6, 'the grid''s objective is the calculator''s shifted, rotated objective')
        err_zero = 0.d0
        do irot = 1, nrots
            val_ref = pftc%gen_corr_for_rot_8(2, 1, [0.d0, 0.d0], irot)
            if( trim(objfun) == 'cc' )then
                val_map = real(vals(1,irot,1), dp)
            else
                val_map = exp(-real(vals(1,irot,1), dp))
            endif
            err_zero = max(err_zero, abs(val_map - val_ref))
        enddo
        write(*,'(A,ES10.2)') '  max |zero-magnitude row - unshifted objective| ', err_zero
        call assert_true(err_zero <= 1.d-6, 'the zero-magnitude row is the unshifted objective at every rotation')
        ! fewer directions than orders: the folded transform is exact on its own directions (the grid against the
        ! calculator's shifted, rotated objective at the grid's shifts, as above; cc)
        if( trim(objfun) == 'cc' )then
            call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, NALPHA_FOLD, kfromto(2))
            deallocate(vals)
            allocate(vals(NALPHA_FOLD,nrots,NRHO))
            call pftc%gen_shiftmap(SHIFTMAP_FULL, 2, 1)
            call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals)
            err_fold = 0.d0
            do itrial = 1, 24
                irot    = min(nrots, 1 + int(ran3() * real(nrots)))
                ir      = NRHO - mod(itrial, 2)
                j       = 1 + mod(itrial, NALPHA_FOLD)
                s       = pftc%shiftmap_shift(SHIFTMAP_FULL, ir, j)
                val_ref = pftc%gen_corr_for_rot_8(2, 1, s, irot)
                err_fold = max(err_fold, abs(real(vals(j,irot,ir), dp) - val_ref))
            enddo
            write(*,'(A,I2,A,ES10.2)') '  ', NALPHA_FOLD, ' directions, orders folded: max |grid - gen_corr_for_rot_8| ', err_fold
            call assert_true(err_fold <= 1.d-6, 'a grid with fewer directions than orders is exact on its directions')
            ! the joint in-plane screen: a second map over the lower half of the band is the mechanics over that band
            call pftc%new_shiftmap(SHIFTMAP_JOINT_INPL_SCREEN, RHOS, NALPHA, K_JOINT_INPL_SCREEN)
            call sm%kill
            call sm%new(pftsz, [kfromto(1), K_JOINT_INPL_SCREEN], 64, RHOS, NALPHA)
            nmax = sm%get_nharm_max()
            deallocate(A, Q)
            allocate(A(-nmax:nmax,NRHO), Q(pftsz,kfromto(1):K_JOINT_INPL_SCREEN))
            call pftc%gen_shiftmap(SHIFTMAP_JOINT_INPL_SCREEN, 2, 1)
            err_fold = 0.d0
            do itrial = 1, 24
                irot  = min(nrots, 1 + int(ran3() * real(nrots)))
                ir    = min(NRHO,  1 + int(ran3() * real(NRHO)))
                alpha = real(ran3(),dp) * DTWOPI
                call sm%cross_spectrum(refs(:,kfromto(1):K_JOINT_INPL_SCREEN,2,2), ptcls(:,kfromto(1):K_JOINT_INPL_SCREEN,1),&
                    &ctfs(:,kfromto(1):K_JOINT_INPL_SCREEN,1), irot, Q)
                call sm%coeffs(Q, w(kfromto(1):K_JOINT_INPL_SCREEN), A)
                err_fold = max(err_fold, abs(pftc%shiftmap_cross(SHIFTMAP_JOINT_INPL_SCREEN, irot, ir, alpha) - sm%eval(A, ir, alpha)))
            enddo
            write(*,'(A,I2,A,ES10.2)') '  the joint in-plane screen over shells 2-', K_JOINT_INPL_SCREEN, ': max |kernel - mechanics| ', err_fold
            call assert_true(err_fold <= 1.d-6 * scale, 'the joint in-plane screen''s map is the mechanics over its band')
            call assert_true(pftc%has_shiftmap(SHIFTMAP_FULL) .and. pftc%has_shiftmap(SHIFTMAP_JOINT_INPL_SCREEN), 'both maps exist')
        endif
        call sm%kill
        call pftc%kill
        deallocate(refs, ptcls, ctfs, w, Q, A, vals, p, pftc)
        if( allocated(sigma2) ) deallocate(sigma2)
    end subroutine test_kernel_identity

    ! the polar measure: the cells of a grid sum to the disk out to the outer edge, and the origin's cells to the
    ! central disk; an unsorted magnitude list gives the same areas
    ! M3: a disk wide against a short ring needs Bessel orders beyond the ring's length, whose spectral
    ! index wraps modulo the ring; the grid's objective is still the calculator's shifted, rotated objective (cc, a
    ! ring of 2 x 16 samples, magnitudes out to 20 px at shell 21)
    subroutine test_orders_beyond_ring()
        integer,             parameter           :: NALPHA     = 24, NRHO = 4, NTRIALS = 40
        real(dp),            parameter           :: RHOS(NRHO) = [0.d0, 6.d0, 13.d0, 20.d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), vals(:,:,:)
        type(polar_shiftmap) :: sm
        real(dp)             :: s(2), err, val_ref
        integer              :: kfromto(2), pftsz, nrots, itrial, irot, ir, j
        write(*,'(A)') 'test_orders_beyond_ring'
        call set_fixed_seed(20261104)
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, 'cc', 1, 64, 1.0, 48.0, 3.0, 16, 2, 1, sigma2, refs, ptcls, ctfs, kfromto)
        pftsz = pftc%get_pftsz()
        nrots = pftc%get_nrots()
        call sm%new(pftsz, kfromto, 64, RHOS, NALPHA)
        call assert_true(sm%get_nharm_max() > nrots, 'the fixture needs orders beyond the ring''s length')
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, NALPHA, kfromto(2))
        allocate(vals(NALPHA,nrots,NRHO))
        call pftc%gen_shiftmap(SHIFTMAP_FULL, 2, 1)
        call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals)
        err = 0.d0
        do itrial = 1, NTRIALS
            irot    = min(nrots,  1 + int(ran3() * real(nrots)))
            ir      = min(NRHO,   1 + int(ran3() * real(NRHO)))
            j       = min(NALPHA, 1 + int(ran3() * real(NALPHA)))
            s       = pftc%shiftmap_shift(SHIFTMAP_FULL, ir, j)
            val_ref = pftc%gen_corr_for_rot_8(2, 1, s, irot)
            err     = max(err, abs(real(vals(j,irot,ir), dp) - val_ref))
        enddo
        write(*,'(A,I3,A,I3,A,ES10.2)') '  orders to ', sm%get_nharm_max(), ' on a ring of ', nrots,&
            &': max |grid - gen_corr_for_rot_8| ', err
        call assert_true(err <= 1.d-6, 'orders beyond the ring wrap: the grid is the calculator''s objective')
        call sm%kill
        call pftc%kill
        deallocate(refs, ptcls, ctfs, vals, p, pftc)
        if( allocated(sigma2) ) deallocate(sigma2)
    end subroutine test_orders_beyond_ring

    ! M1: every Euclidean objective carries the angular Nyquist bin. On the fixture's random spectra the
    ! score row (gen_objfun_vals, exp(-L)) is the direct residual (gen_corr_for_rot_8) at every rotation, unshifted and
    ! shifted, and the continuous evaluator is the row at the grid angles; with reference and particle the alternating
    ! half ring (-1)^(p-1), unit CTF, the loss is 0 at rotation 1 and 4 at rotation 2 in all four, the map included
    subroutine test_angular_nyquist()
        integer,             parameter           :: NALPHA     = 8, NRHO = 2
        real(dp),            parameter           :: RHOS(NRHO) = [0.d0, 2.d0], TOL = 1.d-5
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:), alt(:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), row(:), vals(:,:,:), ones(:,:)
        real(dp) :: f, grad(3), err_row, err_cont, shifts(2,2), l_dir, l_row, l_map, l_cont
        integer  :: kfromto(2), pftsz, nrots, k, pp, irot, is, pdim(3)
        write(*,'(A)') 'test_angular_nyquist'
        call set_fixed_seed(20261105)
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, 'euclid', 1, 64, 1.0, 48.0, 6.0, 36, 2, 1, sigma2, refs, ptcls, ctfs, kfromto)
        pftsz  = pftc%get_pftsz()
        nrots  = pftc%get_nrots()
        pdim   = pftc%get_pdim_interp()
        shifts = reshape([0.d0, 0.d0, 1.3d0, -0.7d0], [2,2])
        allocate(row(nrots))
        err_row  = 0.d0
        err_cont = 0.d0
        do is = 1, 2
            call pftc%gen_objfun_vals(2, 1, real(shifts(:,is)), row)
            do irot = 1, nrots
                err_row = max(err_row, abs(real(row(irot),dp) - pftc%gen_corr_for_rot_8(2, 1, shifts(:,is), irot)))
                if( is > 1 ) cycle
                call pftc%gen_raw_euclid_grad_at_angle(2, 1, [0.d0, 0.d0], real(irot,dp), f, grad)
                err_cont = max(err_cont, abs(exp(-f) - real(row(irot),dp)))
            enddo
        enddo
        write(*,'(A,ES10.2,A,ES10.2)') '  max |row - direct| ', err_row, ', max |continuous - row| ', err_cont
        call assert_true(err_row  <= TOL, 'the score row is the direct residual at every rotation, unshifted and shifted')
        call assert_true(err_cont <= TOL, 'the continuous evaluator is the score row at the grid angles')
        ! the alternating half ring: all its energy at the angular Nyquist bin
        allocate(alt(pdim(1),pdim(2):pdim(3)), source=cmplx(0.,0.))
        allocate(ones(pdim(1),pdim(2):pdim(3)), source=1.)
        do k = kfromto(1), kfromto(2)
            do pp = 1, pftsz
                alt(pp,k) = cmplx(real(1 - 2 * mod(pp-1, 2)), 0.)
            enddo
        enddo
        call pftc%set_ref_pft(2, alt, iseven=.true.)
        call pftc%set_ref_pft(2, alt, iseven=.false.)
        call pftc%set_ptcl_ctfmat(1, ones)
        call pftc%set_ptcl_pft(1, alt)
        call pftc%memoize_refs
        call pftc%memoize_ptcls
        call pftc%assign_sigma2_noise(sigma2)
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, NALPHA, kfromto(2))
        allocate(vals(NALPHA,nrots,NRHO))
        call pftc%gen_shiftmap(SHIFTMAP_FULL, 2, 1)
        call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals)
        call pftc%gen_objfun_vals(2, 1, [0., 0.], row)
        do irot = 1, 2
            l_dir  = -log(pftc%gen_corr_for_rot_8(2, 1, [0.d0, 0.d0], irot))
            l_row  = -log(real(row(irot),dp))
            l_map  = real(vals(1,irot,1),dp)
            call pftc%gen_raw_euclid_grad_at_angle(2, 1, [0.d0, 0.d0], real(irot,dp), l_cont, grad)
            write(*,'(A,I1,A,4F9.5)') '  rotation ', irot, ': direct, row, map, continuous ', l_dir, l_row, l_map, l_cont
            call assert_true(abs(l_dir - real(4*(irot-1),dp)) <= 1.d-4, 'the direct residual of the Nyquist pattern')
            call assert_true(abs(l_row - l_dir) <= 1.d-4 .and. abs(l_map - l_dir) <= 1.d-4 .and. abs(l_cont - l_dir) <= 1.d-4,&
                &'the row, the map and the continuous evaluator agree with it on the Nyquist bin')
        enddo
        call pftc%kill
        deallocate(refs, ptcls, ctfs, row, alt, ones, vals, p, pftc)
        if( allocated(sigma2) ) deallocate(sigma2)
    end subroutine test_angular_nyquist

    ! A forced team must give the serial grids bit for bit with per-thread work and one shared plan.
    subroutine test_kernel_threads()
        integer,             parameter           :: NALPHA     = 16, NRHO = 4
        real(dp),            parameter           :: RHOS(NRHO) = [0.d0, 2.d0, 5.d0, 9.d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), vals_serial(:,:,:,:), vals_par(:,:,:,:)
        real(sp),            allocatable         :: width_serial(:), width_par(:), loss_serial(:), loss_par(:)
        integer,             allocatable         :: cells_serial(:,:), cells_par(:,:)
        integer :: kfromto(2), nrots, ip, nthr_prev, nthr_test, nptcls, actual_team, expected_team
        write(*,'(A)') 'test_kernel_threads'
        call set_fixed_seed(20261103)
        allocate(p, pftc)
        nthr_test = 4
        !$ nthr_test = min(24, max(4, omp_get_num_procs()))
        nptcls = 2 * nthr_test
        call make_pftc_kernel(p, pftc, 'euclid', nthr_test, 64, 1.0, 48.0, 6.0, 48, 1, nptcls, sigma2, refs, ptcls, ctfs, kfromto)
        nrots = pftc%get_nrots()
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, NALPHA, kfromto(2))
        allocate(vals_serial(NALPHA,nrots,NRHO,nptcls), vals_par(NALPHA,nrots,NRHO,nptcls))
        allocate(width_serial(nptcls), width_par(nptcls), loss_serial(nptcls), loss_par(nptcls), &
            &cells_serial(3,nptcls), cells_par(3,nptcls))
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        !$ call omp_set_num_threads(1)
        do ip = 1, nptcls
            call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, ip)
            call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals_serial(:,:,:,ip))
            call pftc%shiftmap_mode(SHIFTMAP_FULL, 3.d0, 0.05d0, &
                &cells_serial(1,ip), cells_serial(2,ip), cells_serial(3,ip), loss_serial(ip), &
                &temp_phys=10.d0, sdev=width_serial(ip), &
                &width_cutoff=merge(huge(1.),-huge(1.),mod(ip,2)==0))
        enddo
        !$ call omp_set_num_threads(nthr_test)
        actual_team = 1
        expected_team = 1
        !$ expected_team = 4
        !$omp parallel default(shared) private(ip) proc_bind(close)
        !$omp single
        !$ actual_team = omp_get_num_threads()
        !$omp end single
        !$omp do schedule(dynamic)
        do ip = 1, nptcls
            call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, ip)
            call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals_par(:,:,:,ip))
            call pftc%shiftmap_mode(SHIFTMAP_FULL, 3.d0, 0.05d0, &
                &cells_par(1,ip), cells_par(2,ip), cells_par(3,ip), loss_par(ip), &
                &temp_phys=10.d0, sdev=width_par(ip), &
                &width_cutoff=merge(huge(1.),-huge(1.),mod(ip,2)==0))
        enddo
        !$omp end do
        !$omp end parallel
        !$ call omp_set_num_threads(nthr_prev)
        write(*,'(A,I0)') '  forced map team: ', actual_team
        call assert_true(actual_team >= expected_team, 'the map comparison actually ran a parallel team')
        write(*,'(A,ES10.2)') '  max |threaded - serial| ', real(maxval(abs(vals_par - vals_serial)),dp)
        call assert_true(all(vals_par == vals_serial), 'the forced team gives the serial grids bit for bit')
        call assert_true(all(cells_par == cells_serial), 'the forced team gives the serial posterior modes')
        call assert_true(all(loss_par == loss_serial) .and. all(width_par == width_serial), &
            &'per-thread map work preserves losses and physical widths bit for bit')
        call assert_int(nptcls/2, count(width_par < 0.), 'parallel width cutoffs skip exactly the requested particles')
        call pftc%kill
        deallocate(refs, ptcls, ctfs, vals_serial, vals_par, p, pftc)
        if( allocated(sigma2) ) deallocate(sigma2)
    end subroutine test_kernel_threads

    ! Magnitudes in any order: where the magnitudes that keep an order do not trail, the kernel sums the shells per
    ! magnitude instead of in one product; the grids equal the sorted list's at the permuted magnitudes (cc)
    subroutine test_unsorted_magnitudes()
        integer,             parameter           :: NALPHA     = 20, NRHO = 5
        integer,             parameter           :: PERM(NRHO) = [4, 1, 5, 2, 3]
        real(dp),            parameter           :: RHOS(NRHO) = [0.d0, 1.5d0, 4.d0, 9.d0, 15.d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), vals_sorted(:,:,:), vals_perm(:,:,:)
        real(dp) :: err
        integer  :: kfromto(2), nrots, ir
        write(*,'(A)') 'test_unsorted_magnitudes'
        call set_fixed_seed(20261123)
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, 'cc', 1, 64, 1.0, 48.0, 6.0, 48, 2, 1, sigma2, refs, ptcls, ctfs, kfromto)
        nrots = pftc%get_nrots()
        allocate(vals_sorted(NALPHA,nrots,NRHO), vals_perm(NALPHA,nrots,NRHO))
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, NALPHA, kfromto(2))
        call assert_true(all(pftc%smwork(1,SHIFTMAP_FULL)%ir_first > 0), 'sorted magnitudes: one product per order')
        call pftc%gen_shiftmap(SHIFTMAP_FULL, 2, 1)
        call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals_sorted)
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS(PERM), NALPHA, kfromto(2))
        call assert_true(any(pftc%smwork(1,SHIFTMAP_FULL)%ir_first == 0), 'unsorted magnitudes: sums per magnitude')
        call pftc%gen_shiftmap(SHIFTMAP_FULL, 2, 1)
        call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals_perm)
        err = 0.d0
        do ir = 1, NRHO
            err = max(err, real(maxval(abs(vals_perm(:,:,ir) - vals_sorted(:,:,PERM(ir)))), dp))
        enddo
        write(*,'(A,ES10.2)') '  max |unsorted - sorted| ', err
        call assert_true(err <= 1.d-6, 'unsorted magnitudes give the sorted grids at the permuted magnitudes')
        call pftc%kill
        deallocate(refs, ptcls, ctfs, vals_sorted, vals_perm, p, pftc)
        if( allocated(sigma2) ) deallocate(sigma2)
    end subroutine test_unsorted_magnitudes

    ! Shell sums past the BLAS's calling-thread bound: a product whose m*n*k exceeds it goes in row blocks, so a
    ! serial caller with a wide OpenMP pool (a threaded BLAS would split it) gets the team's grids bit for bit, and the
    ! grid is the calculator's objective (euclid, box 128, a ring of 400, shells 2-63, seven magnitudes, orders folded)
    subroutine test_blocked_shell_sums()
        integer,             parameter           :: NALPHA     = 16, NRHO = 7
        real(dp),            parameter           :: RHOS(NRHO) = [0.d0, 1.d0, 2.5d0, 4.d0, 6.d0, 9.d0, 12.d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), vals_serial(:,:,:,:), vals_par(:,:,:,:)
        integer(int64) :: mnk
        integer        :: kfromto(2), nrots, ip, nthr_prev, nthr_test, nptcls
        write(*,'(A)') 'test_blocked_shell_sums'
        call set_fixed_seed(20261123)
        allocate(p, pftc)
        nthr_test = 4
        !$ nthr_test = min(24, max(4, omp_get_num_procs()))
        nptcls = 2 * nthr_test
        call make_pftc_kernel(p, pftc, 'euclid', nthr_test, 128, 1.0, 100.0, 2.0, 200, 1, nptcls, sigma2, refs, ptcls,&
            &ctfs, kfromto)
        nrots = pftc%get_nrots()
        mnk   = int(2 * nrots, int64) * int(NRHO * (kfromto(2) - kfromto(1) + 1), int64)
        call assert_true(mnk > max(262144_int64, int(SGEMM_ONE_THREAD_MNK, int64)),&
            &'the order-0 product is past the bundled BLAS''s calling-thread bound on every target')
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, NALPHA, kfromto(2))
        allocate(vals_serial(NALPHA,nrots,NRHO,nptcls), vals_par(NALPHA,nrots,NRHO,nptcls))
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        ! serial, with the whole candidate pool open to a threaded BLAS
        !$ call omp_set_num_threads(nthr_test)
        do ip = 1, nptcls
            call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, ip)
            call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals_serial(:,:,:,ip))
        enddo
        !$omp parallel do default(shared) private(ip) schedule(dynamic) proc_bind(close)
        do ip = 1, nptcls
            call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, ip)
            call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals_par(:,:,:,ip))
        enddo
        !$omp end parallel do
        !$ call omp_set_num_threads(nthr_prev)
        write(*,'(A,I0,A,ES10.2)') '  order-0 m*n*k ', mnk, ', max |team - serial| ',&
            &real(maxval(abs(vals_par - vals_serial)), dp)
        call assert_true(all(vals_par == vals_serial), 'past the BLAS bound a serial caller gives the team''s grids bit for bit')
        call check_map_objective(pftc, 1, 1)
        call pftc%kill
        deallocate(refs, ptcls, ctfs, vals_serial, vals_par, p, pftc)
        if( allocated(sigma2) ) deallocate(sigma2)
    end subroutine test_blocked_shell_sums

    ! The sampler on the kernel's fixture (euclid, box 64 at 1 A/px, a 30 px disk for sigma 10 px). At temperature
    ! zero the draw is the prior under the polar measure: the mean radius of 1500 draws is the discrete prior's
    ! expectation, which sits by the continuous truncated Gaussian's (12.30 for sigma 10 and a 30 disk)
    ! within the grid's step, and the evidence is 0; the origin's prior mass is the central disk's share (the
    ! prior is on the cell's shift: it moves with the particle); at the particle's temperature the
    ! evidence equals the direct log-sum-exp over shiftmap_objfun_grid's losses with the same weights, and the greedy
    ! draw is the cell of the largest mass.
    ! the disk never reaches beyond its radius: below one grid step the grid is the origin and the
    ! rim at the radius, at and above a step the outermost magnitude is within the radius
    subroutine test_disk_within_radius()
        class(parameters),   allocatable :: p
        class(polarft_calc), allocatable :: pftc
        real,                allocatable :: sigma2(:,:)
        complex(sp),         allocatable :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable :: ctfs(:,:,:)
        real(dp) :: step, prior_w, radius, x(2), rmax
        integer  :: kfromto(2), nrho, nalpha, k_joint_inpl_screen, icase, ir
        write(*,'(A)') 'test_disk_within_radius'
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, 'euclid', 1, 64, 1.0, 48.0, 6.0, 48, 1, 1, sigma2, refs, ptcls, ctfs, kfromto)
        ! the fills' disk map lives on the coarse band (k_joint_inpl_screen = max(k1 + 1, k2 / 2)); its radial step
        step = 64.d0 / real(max(kfromto(1) + 1, kfromto(2) / 2),dp) / 4.d0
        do icase = 1, 3
            select case(icase)
                case(1); radius = 0.5d0 * step
                case(2); radius = step
                case(3); radius = 1.5d0 * step
            end select
            call pftc%setup_shiftmaps(10.d0, radius, radius, prior_w, k_joint_inpl_screen)
            call pftc%shiftmap_dims(SHIFTMAP_JOINT_INPL_SCREEN, nrho, nalpha)
            rmax = 0.d0
            do ir = 1, nrho
                x    = pftc%shiftmap_shift(SHIFTMAP_JOINT_INPL_SCREEN, ir, 1)
                rmax = max(rmax, sqrt(sum(x**2)))
            enddo
            call assert_true(rmax <= radius + 1.d-9, 'the outermost magnitude is within the requested radius')
            call assert_int(2, nrho, 'two magnitudes: the origin and one ring')
            if( icase == 1 ) call assert_true(abs(rmax - radius) <= 1.d-9, 'below one step the ring is the rim at the radius')
            call pftc%kill_shiftmap
        enddo
        call pftc%kill
        deallocate(p, pftc, sigma2, refs, ptcls, ctfs)
    end subroutine test_disk_within_radius

    ! the estimate of the maps' per-thread work equals the arrays setup_shiftmaps and setup_shiftrows allocate: the
    ! neighbourhood fill's two maps, then the dense fill's three maps with their rows
    subroutine test_work_bytes()
        class(parameters),   allocatable :: p
        class(polarft_calc), allocatable :: pftc
        real,                allocatable :: sigma2(:,:)
        complex(sp),         allocatable :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable :: ctfs(:,:,:)
        real(dp),            parameter   :: RADIUS_PX = 7.d0, RADIUS_WIN = 5.d0
        real(dp)       :: prior_w
        integer        :: kfromto(2), k_joint_inpl_screen, k_centre, nthreads
        integer(int64) :: expected
        write(*,'(A)') 'test_work_bytes'
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, 'euclid', 2, 64, 1.0, 48.0, 6.0, 48, 1, 1, sigma2, refs, ptcls, ctfs, kfromto)
        call assert_true(8_int64 * size(pftc%pfts_refs, kind=int64) == polarft_refs_bytes(pftc%pftsz, pftc%kfromto(1), &
            &p%box_crop, pftc%nrefs), 'polarft_refs_bytes is the reference bank new allocates, one reference')
        nthreads = size(pftc%crvec1)
        call pftc%setup_shiftmaps(10.d0, RADIUS_PX, RADIUS_WIN, prior_w, k_joint_inpl_screen)
        expected = shiftmap_work_bytes(pftc%pftsz, pftc%kfromto, pftc%ldim(1), RADIUS_PX, RADIUS_WIN, nthreads, .false.)
        call assert_true(expected > 0_int64, 'two maps take work')
        call assert_true(work_held(pftc) == expected, 'the two maps'' work is estimated to the byte')
        call pftc%setup_shiftmaps(10.d0, RADIUS_PX, RADIUS_WIN, prior_w, k_joint_inpl_screen, k_centre)
        call assert_true(k_centre > 0, 'the window''s radius gives a centring band below the joint in-plane screen''s')
        call pftc%setup_shiftrows(SHIFTMAP_CENTRE)
        call pftc%setup_shiftrows(SHIFTMAP_JOINT_INPL_SCREEN)
        call pftc%setup_shiftrows(SHIFTMAP_WINDOW)
        expected = shiftmap_work_bytes(pftc%pftsz, pftc%kfromto, pftc%ldim(1), RADIUS_PX, RADIUS_WIN, nthreads, .true.)
        call assert_true(work_held(pftc) == expected, 'three maps with their rows are estimated to the byte')
        call pftc%kill_shiftmap
        call pftc%kill
        deallocate(p, pftc, sigma2, refs, ptcls, ctfs)
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, 'euclid', 2, 64, 1.0, 48.0, 6.0, 24, 3, 1, sigma2, refs, ptcls, ctfs, kfromto)
        call assert_true(8_int64 * size(pftc%pfts_refs, kind=int64) == polarft_refs_bytes(pftc%pftsz, pftc%kfromto(1), &
            &p%box_crop, pftc%nrefs), 'polarft_refs_bytes is the reference bank new allocates, three references')
        call pftc%kill
        deallocate(p, pftc, sigma2, refs, ptcls, ctfs)

    contains

        integer(int64) function work_held( calc ) result( nbytes )
            class(polarft_calc), intent(in) :: calc
            integer :: imap, ithr
            nbytes = 0_int64
            do imap = 1, NSHIFTMAPS
                do ithr = 1, size(calc%smwork, 1)
                    associate( w => calc%smwork(ithr,imap) )
                        if( .not. allocated(w%rhat) ) cycle
                        nbytes = nbytes + bytes_c(w%rhat) + bytes_c(w%yhat) + bytes_c(w%prod) + bytes_c(w%gsum) +&
                            &bytes_c(w%gfold) + int(size(w%wj) + size(w%lw) + size(w%nharm) + size(w%ir_first),int64) * 4_int64 +&
                            &int(size(w%refpow) + size(w%wj_from) + size(w%xy),int64) * 8_int64 +&
                            &int(size(w%ghalf),int64) * 8_int64 + int(size(w%gout),int64) * 4_int64
                    end associate
                enddo
                if( .not. allocated(calc%srwork) ) cycle
                do ithr = 1, size(calc%srwork, 1)
                    associate( r => calc%srwork(ithr,imap) )
                        if( .not. allocated(r%copies) ) cycle
                        nbytes = nbytes + bytes_c(r%copies) + bytes_c(r%bank) + bytes_c(r%rtile) +&
                            &int(size(r%rowv) + size(r%roww),int64) * 4_int64 + int(size(r%acc),int64) * 8_int64
                    end associate
                enddo
            enddo
        end function work_held

        integer(int64) function bytes_c( a ) result( nbytes )
            complex(sp), intent(in) :: a(..)
            nbytes = int(size(a),int64) * 8_int64
        end function bytes_c

    end subroutine test_work_bytes

    subroutine test_kernel_draw()
        use simple_eul_prob_tab_utils, only: posterior_temperature
        ! the draws' mean radius has a standard error of about 6.5/sqrt(NDRAWS) px (the spread of a 2D Gaussian's
        ! radius at sigma 10): with 900 draws the 6 % bound below is about three and a half of them
        integer,             parameter           :: NDRAWS = 900
        real(dp),            parameter           :: SIGMA  = 10.d0, RADIUS = 30.d0, EXPECTED_MEAN = 12.30d0
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), vals(:,:,:)
        real(dp),            allocatable         :: rhos(:)
        real(dp) :: prior_w, lse_prior, logp0, logz, step, mean_rho, disc_mean, wsum, wr, w
        real(dp) :: lmax, s, lse, pen, loga, rho, temp
        real(sp) :: loss
        integer  :: kfromto(2), nrots, nrho, nalpha, idraw, irot, irho, ialpha, ir, j, ro, imax(3)
        write(*,'(A)') 'test_kernel_draw'
        call set_fixed_seed(20261105)
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, 'euclid', 1, 64, 1.0, 48.0, 6.0, 48, 1, 1, sigma2, refs, ptcls, ctfs, kfromto)
        nrots   = pftc%get_nrots()
        step    = 64.d0 / real(kfromto(2),dp) / 4.d0
        call magnitudes(RADIUS, step, rhos)
        nalpha  = shiftmap_ndirections(2 * ceiling(DTWOPI * real(kfromto(2),dp) * rhos(size(rhos)) / 64.d0) + 3)
        call pftc%new_shiftmap(SHIFTMAP_FULL, rhos, nalpha, kfromto(2))
        call pftc%shiftmap_dims(SHIFTMAP_FULL, nrho, nalpha)
        prior_w = 1.d0 / (2.d0 * SIGMA**2)
        call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, 1)
        ! (1) temperature 0: the prior under the polar measure
        call pftc%shiftmap_prior(SHIFTMAP_FULL, prior_w, lse_prior, logp0)
        disc_mean = 0.d0
        wsum      = 0.d0
        do ir = 1, nrho
            w  = exp(-prior_w * rhos(ir)**2) * pftc%shiftmap_cell_area(SHIFTMAP_FULL, ir) * real(nalpha,dp)
            wr = w * rhos(ir)
            wsum      = wsum + w
            disc_mean = disc_mean + wr
        enddo
        disc_mean = disc_mean / wsum
        mean_rho  = 0.d0
        do idraw = 1, NDRAWS
            call pftc%shiftmap_draw(SHIFTMAP_FULL, 0.d0, prior_w, lse_prior, .false., irot, irho, ialpha, loss,&
                &logz, ordinal=idraw)
            mean_rho = mean_rho + rhos(irho)
            if( idraw == 1 ) call assert_true(abs(logz) <= 1.d-6, 'at temperature 0 the evidence is 0: the prior is normalised')
        enddo
        mean_rho = mean_rho / real(NDRAWS,dp)
        write(*,'(A,F7.3,A,F7.3,A,F7.3)') '  mean radius of the draws ', mean_rho, ', of the discrete prior ', disc_mean,&
            &', continuous ', EXPECTED_MEAN
        call assert_true(abs(mean_rho - disc_mean) <= 0.06d0 * disc_mean, 'at temperature 0 the draws follow the prior under the polar measure')
        call assert_true(abs(disc_mean - EXPECTED_MEAN) <= step, 'the discrete prior''s mean radius is the truncated Gaussian''s within a step')
        ! the origin's mass: the central disk's share of the prior, at one rotation
        w = exp(logp0) * real(nrots,dp)
        call assert_true(abs(w - exp(-prior_w * rhos(1)**2) * pftc%shiftmap_cell_area(SHIFTMAP_FULL, 1) * real(nalpha,dp) / wsum) <= 1.d-9,&
            &'the origin''s prior mass is the central disk''s share')
        ! (2) the particle's temperature: the evidence against the direct sum over the grid, the greedy cell
        call pftc%shiftmap_prior(SHIFTMAP_FULL, prior_w, lse_prior, logp0)
        temp = real(posterior_temperature(pftc%wsqsum_ptcl_now(1), pftc%get_pftsz()), dp)
        allocate(vals(nalpha,nrots,nrho))
        call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals)
        lmax = -huge(lmax)
        imax = 1
        do ir = 1, nrho
            rho  = rhos(ir)
            loga = log(pftc%shiftmap_cell_area(SHIFTMAP_FULL, ir))
            pen  = prior_w * rho * rho
            do ro = 1, nrots
                do j = 1, nalpha
                    s = -temp * real(vals(j,ro,ir),dp) - pen + loga
                    if( s > lmax )then
                        lmax = s
                        imax = [j, ro, ir]
                    endif
                enddo
            enddo
        enddo
        s = 0.d0
        do ir = 1, nrho
            pen  = prior_w * rhos(ir)**2
            loga = log(pftc%shiftmap_cell_area(SHIFTMAP_FULL, ir))
            do ro = 1, nrots
                do j = 1, nalpha
                    s = s + exp(-temp * real(vals(j,ro,ir),dp) - pen + loga - lmax)
                enddo
            enddo
        enddo
        lse = lmax + log(s) - lse_prior
        call pftc%shiftmap_draw(SHIFTMAP_FULL, temp, prior_w, lse_prior, .true., irot, irho, ialpha, loss, logz)
        write(*,'(A,ES10.2,A,F10.4)') '  |evidence - direct sum| ', abs(logz - lse), ' at log Z ', lse
        call assert_true(abs(logz - lse) <= 1.d-3 * max(1.d0, abs(lse)), 'the evidence is the log-sum-exp over the grid')
        call assert_int(imax(1), ialpha, 'the greedy draw is the cell of the largest mass (direction)')
        call assert_int(imax(2), irot,   'the greedy draw is the cell of the largest mass (rotation)')
        call assert_int(imax(3), irho,   'the greedy draw is the cell of the largest mass (magnitude)')
        call assert_true(abs(real(loss,dp) - real(vals(ialpha,irot,irho),dp)) <= 1.d-6, 'the returned loss is the cell''s')
        call pftc%kill
        deallocate(refs, ptcls, ctfs, vals, rhos, p, pftc)
        if( allocated(sigma2) ) deallocate(sigma2)
    end subroutine test_kernel_draw

    ! Physical moments from a direct grid sum, including broad and concentrated posteriors in both halves.
    subroutine test_physical_width()
        real(dp),            parameter           :: RHOS(4) = [0.d0, 1.5d0, 3.d0, 4.5d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), vals(:,:,:)
        real(dp) :: prior_w, lse_prior, logp0, logz, temp, tphys, expected, radial_mass, radial_second
        real(sp) :: loss, width, mode_loss, mode_width
        integer  :: kb(2), nrho, na, ip, icase, irot, irho, ialpha, ir, ieo, mr, mh, ma
        write(*,'(A)') 'test_physical_width'
        call set_fixed_seed(20261103)
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, 'euclid', 1, 64, 1.0, 48.0, 6.0, 48, 2, 2, sigma2, refs, ptcls, ctfs, kb)
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, 16, kb(2))
        call pftc%shiftmap_dims(SHIFTMAP_FULL, nrho, na)
        allocate(vals(na,pftc%get_nrots(),nrho))
        do icase = 1, 3
            if( icase == 2 )then
                call pftc%set_ref_pft(1, 0. * refs(:,:,1,1), iseven=.true.)
                call pftc%set_ref_pft(1, 0. * refs(:,:,1,2), iseven=.false.)
                call pftc%memoize_refs
            else if( icase == 3 )then
                do ip = 1, 2
                    ieo = merge(1, 2, mod(ip,2) == 0)
                    call pftc%set_ref_pft(1, refs(:,:,1,ieo), iseven=(ieo == 1))
                    call pftc%set_ptcl_pft(ip, refs(:,:,1,ieo))
                    call pftc%set_ptcl_ctfmat(ip, 0. * ctfs(:,:,ip) + 1.)
                enddo
                call pftc%memoize_refs
                call pftc%memoize_ptcls
            endif
            prior_w = 0.d0
            if( icase == 1 ) prior_w = 0.08d0
            tphys = 3.d0
            if( icase == 3 ) tphys = 300.d0
            temp = 0.3d0 * tphys
            call pftc%shiftmap_prior(SHIFTMAP_FULL, prior_w, lse_prior, logp0)
            do ip = 1, 2
                call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, ip)
                call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals)
                expected = direct_shift_width(pftc, RHOS, vals, tphys, prior_w)
                call pftc%shiftmap_draw(SHIFTMAP_FULL, temp, prior_w, lse_prior, .true., irot, irho, ialpha,&
                    &loss, logz, temp_phys=tphys, sdev=width)
                call assert_true(abs(real(width,dp) - expected) <= 5.d-5 * max(1.d0, expected), &
                    &'physical posterior width agrees with independent grid moments')
                call pftc%shiftmap_mode(SHIFTMAP_FULL, temp, prior_w, mr, mh, ma, mode_loss, &
                    &temp_phys=tphys, sdev=mode_width)
                call assert_true(all([mr,mh,ma] == [irot,irho,ialpha]), 'mode-only selection keeps the evidence route cell')
                call assert_true(mode_loss == loss .and. mode_width == width, 'mode-only loss and width are bit identical')
                call pftc%shiftmap_mode(SHIFTMAP_FULL, temp, prior_w, mr, mh, ma, mode_loss, &
                    &temp_phys=tphys, sdev=mode_width, width_cutoff=loss)
                call assert_true(mode_width == width, 'a candidate tied at the cutoff retains its exact width')
                call pftc%shiftmap_mode(SHIFTMAP_FULL, temp, prior_w, mr, mh, ma, mode_loss, &
                    &temp_phys=tphys, sdev=mode_width, width_cutoff=-huge(1.))
                call assert_true(mode_width == -1. .and. mode_loss == loss, 'a rejected width leaves the selected loss unchanged')
                write(*,'(A,2I3,3I5,2ES24.16)') '  width identity ', icase, ip, irot, irho, ialpha, loss, width
                if( icase == 2 )then
                    radial_mass = 0.d0
                    radial_second = 0.d0
                    do ir = 1, nrho
                        radial_mass = radial_mass + pftc%shiftmap_cell_area(SHIFTMAP_FULL, ir)
                        radial_second = radial_second + pftc%shiftmap_cell_area(SHIFTMAP_FULL, ir) * RHOS(ir)**2
                    enddo
                    call assert_true(abs(real(width,dp) - sqrt(radial_second/radial_mass)) <= 1.d-5, &
                        &'flat rotational posterior retains the full radial uncertainty')
                else if( icase == 3 )then
                    call assert_true(width < 0.1, 'a concentrated aligned posterior has subpixel width')
                endif
            enddo
        enddo
        call pftc%kill
        deallocate(p, pftc, sigma2, refs, ptcls, ctfs, vals)
    end subroutine test_physical_width

    ! A sub-resolution prior leaves these represented masses unchanged. An off-origin, concentrated
    ! posterior exposes rounding changes hidden by a broad posterior or an exactly centred peak.
    subroutine test_zero_prior_width_rounding()
        real(dp),            parameter           :: RHOS(4)  = [0.d0, 1.5d0, 3.d0, 4.5d0]
        real(dp),            parameter           :: TEMPS(5) = [10.d0, 20.d0, 30.d0, 40.d0, 80.d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:)
        real(dp),            allocatable         :: ax(:,:), ay(:,:), phase(:,:)
        real(dp) :: xy(2), temp, tphys
        real(sp) :: loss, width, tiny_loss, tiny_width
        integer  :: kb(2), ip, it, ieo, ro, ir, a, tr, ti, ta
        write(*,'(A)') 'test_zero_prior_width_rounding'
        call set_fixed_seed(20261103)
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, 'euclid', 1, 64, 1.0, 48.0, 6.0, 48, 2, 2, sigma2, refs, ptcls, ctfs, kb)
        allocate(ax(48,lbound(refs,2):ubound(refs,2)), ay(48,lbound(refs,2):ubound(refs,2)), &
            &phase(48,lbound(refs,2):ubound(refs,2)))
        call shift_args(48, [lbound(refs,2),ubound(refs,2)], 64, ax, ay)
        xy = 3.d0 * [cos(DTWOPI/16.d0), sin(DTWOPI/16.d0)]
        phase = ax * xy(1) + ay * xy(2)
        do ip = 1, 2
            ieo = merge(1, 2, ip == 2)
            ptcls(:,:,ip) = refs(:,:,1,ieo) * cmplx(cos(phase), sin(phase), kind=sp)
            call pftc%set_ptcl_pft(ip, ptcls(:,:,ip))
            call pftc%set_ptcl_ctfmat(ip, 0. * ctfs(:,:,ip) + 1.)
        enddo
        call pftc%memoize_ptcls
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, 16, kb(2))
        do ip = 1, 2
            call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, ip)
            do it = 1, size(TEMPS)
                tphys = TEMPS(it)
                temp = 0.3d0 * tphys
                call pftc%shiftmap_mode(SHIFTMAP_FULL, temp, 0.d0, ro, ir, a, loss, temp_phys=tphys, sdev=width)
                call pftc%shiftmap_mode(SHIFTMAP_FULL, temp, 1.d-300, tr, ti, ta, tiny_loss, &
                    &temp_phys=tphys, sdev=tiny_width)
                call assert_true(all([ro,ir,a] == [tr,ti,ta]) .and. loss == tiny_loss, &
                    &'a sub-resolution prior leaves the selected cell and loss unchanged')
                call assert_true(width == tiny_width, 'zero and sub-resolution priors retain identical width rounding')
            enddo
        enddo
        call pftc%kill
        deallocate(p, pftc, sigma2, refs, ptcls, ctfs, ax, ay, phase)
    end subroutine test_zero_prior_width_rounding

    ! Direct posterior moments in particle axes; independent of the sampler's log-mass work and reductions.
    real(dp) function direct_shift_width( pftc, rhos, vals, temp, prior_w ) result( width )
        class(polarft_calc), intent(in) :: pftc
        real(dp),            intent(in) :: rhos(:), temp, prior_w
        real(sp),            intent(in) :: vals(:,:,:)
        real(dp), allocatable :: masses(:,:,:), points(:,:,:,:)
        real(dp) :: angle, a, x(2), u(2), lmax, z, mu(2), variance
        integer  :: ir, ro, j, na, nr
        na = size(vals,1)
        nr = size(vals,2)
        allocate(masses(na,nr,size(rhos)), points(2,na,nr,size(rhos)))
        do ir = 1, size(rhos)
            do ro = 1, nr
                angle = real(pftc%get_rot(ro),dp) * DPI / 180.d0
                do j = 1, na
                    a = DTWOPI * real(j-1,dp) / real(na,dp)
                    x = rhos(ir) * [cos(a), sin(a)]
                    u = [cos(angle)*x(1) - sin(angle)*x(2), sin(angle)*x(1) + cos(angle)*x(2)]
                    points(:,j,ro,ir) = u
                    masses(j,ro,ir) = -temp * real(vals(j,ro,ir),dp) - prior_w * sum(x**2) &
                        &+ log(pftc%shiftmap_cell_area(SHIFTMAP_FULL,ir))
                enddo
            enddo
        enddo
        lmax = maxval(masses)
        masses = exp(masses - lmax)
        z = sum(masses)
        mu(1) = sum(masses * points(1,:,:,:)) / z
        mu(2) = sum(masses * points(2,:,:,:)) / z
        variance = sum(masses * ((points(1,:,:,:) - mu(1))**2 + (points(2,:,:,:) - mu(2))**2)) / z
        width = sqrt(max(0.d0, variance))
    end function direct_shift_width

    ! Cache reuse across noise updates, same-sized particle remaps and short batches against direct objectives.
    subroutine test_map_cache_lifecycle()
        real(dp),            parameter           :: RHOS(3) = [0.d0, 1.d0, 2.d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), before(:,:,:), after(:,:,:)
        real(dp)       :: times(6)
        integer(int64) :: counts(8)
        integer        :: kb(2), ip, cycle
        write(*,'(A)') 'test_map_cache_lifecycle'
        call set_fixed_seed(20261103)
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, 'euclid', 4, 64, 1.0, 48.0, 6.0, 48, 2, 2, sigma2, refs, ptcls, ctfs, kb)
        allocate(before(16,pftc%get_nrots(),3), after(16,pftc%get_nrots(),3))
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, 16, kb(2))
        call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, 1)
        call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, before)
        call pftc%gen_shiftmap(SHIFTMAP_FULL, 2, 1)
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, 16, kb(2))
        call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, 1)
        call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, after)
        call assert_true(all(before == after), 'reused geometry preserves the grid exactly')
        call pftc%get_shiftmap_profile(times, counts)
        call assert_true(counts(7) == 1 .and. counts(8) == 1, 'unchanged geometry builds once and reuses once')
        sigma2(:,2) = 1.7 * sigma2(:,2)
        call pftc%memoize_sigma2_weights
        call check_map_objective(pftc, 1, 1)
        call check_map_objective(pftc, 2, 2)
        call pftc%set_ptcl_pft(2, 0.8 * ptcls(:,:,1))
        call pftc%set_ptcl_ctfmat(2, ctfs(:,:,1))
        call pftc%memoize_ptcls
        call check_map_objective(pftc, 1, 2)
        call pftc%reallocate_ptcls(2, [3,4])
        do ip = 3, 4
            call pftc%set_eo(ip, mod(ip,2) == 0)
            call pftc%set_ptcl_pft(ip, ptcls(:,:,ip-2))
            call pftc%set_ptcl_ctfmat(ip, ctfs(:,:,ip-2))
        enddo
        call pftc%memoize_ptcls
        call check_map_objective(pftc, 1, 3)
        call check_map_objective(pftc, 2, 4)
        call pftc%reallocate_ptcls(1, [7])
        call pftc%set_eo(7, .false.)
        call pftc%set_ptcl_pft(7, ptcls(:,:,2))
        call pftc%set_ptcl_ctfmat(7, ctfs(:,:,1))
        call pftc%memoize_ptcls
        call check_map_objective(pftc, 1, 7)
        do cycle = 1, 2
            call pftc%new_shiftmap(SHIFTMAP_FULL, 0.7d0*RHOS, 14, kb(2))
            call check_map_objective(pftc, 1, 7)
            call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, 16, kb(2)-1)
            call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, 7)
            call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, 16, kb(2))
            call check_map_objective(pftc, 1, 7)
            call pftc%kill_shiftmap
            call pftc%kill_shiftmap
            call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, 16, kb(2))
            call check_map_objective(pftc, 1, 7)
        enddo
        call pftc%kill
        deallocate(p, pftc, sigma2, refs, ptcls, ctfs, before, after)
    end subroutine test_map_cache_lifecycle

    subroutine check_map_objective( pftc, iref, iptcl )
        class(polarft_calc), intent(inout) :: pftc
        integer,             intent(in)    :: iref, iptcl
        real(sp), allocatable :: vals(:,:,:)
        real(dp) :: xy(2), expected, error
        integer  :: na, nrho, ir, j, ro
        call pftc%shiftmap_dims(SHIFTMAP_FULL, nrho, na)
        allocate(vals(na,pftc%get_nrots(),nrho))
        call pftc%gen_shiftmap(SHIFTMAP_FULL, iref, iptcl)
        call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals)
        error = 0.d0
        do ir = 1, nrho
            do j = 1, na, max(1,na/4)
                xy = pftc%shiftmap_shift(SHIFTMAP_FULL, ir, j)
                do ro = 1, pftc%get_nrots(), max(1,pftc%get_nrots()/4)
                    expected = pftc%gen_corr_for_rot_8(iref, iptcl, xy, ro)
                    error = max(error, abs(exp(-real(vals(j,ro,ir),dp)) - expected))
                enddo
            enddo
        enddo
        call assert_true(error <= 1.d-6, 'cached map equals the independent shifted/rotated objective')
    end subroutine check_map_objective

    subroutine test_joint_inpl_screen_width_identity()
        use simple_eul_prob_tab_utils, only: update_joint_inpl_screen_best
        integer,             parameter           :: NREF    = 8, KEEP = 2
        real(dp),            parameter           :: RHOS(3) = [0.d0, 1.d0, 2.d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:)
        real           :: losses(NREF), widths(NREF), selected_widths(NREF), best(KEEP), work(NREF), loss
        real(dp)       :: times(6), times0(6), full_time, selective_time
        integer(int64) :: counts0(8), counts1(8)
        integer        :: kb(2), r, j, ro, ir, a, selected, ip, ieo
        write(*,'(A)') 'test_joint_inpl_screen_width_identity'
        call set_fixed_seed(20261103)
        allocate(p, pftc)
        call make_pftc_kernel(p, pftc, 'euclid', 1, 64, 1.0, 48.0, 6.0, 48, NREF, 2, sigma2, refs, ptcls, ctfs, kb)
        do ip = 1, 2
            ieo = merge(1, 2, ip == 2)
            call pftc%set_ptcl_ctfmat(ip, 0. * ctfs(:,:,ip) + 1.)
            do r = 1, NREF
                call pftc%set_ref_pft(r, real(r+1)*ptcls(:,:,ip), iseven=(ieo == 1))
            enddo
        enddo
        call pftc%memoize_refs
        call pftc%memoize_ptcls
        call pftc%new_shiftmap(SHIFTMAP_FULL, RHOS, 16, kb(2))
        do ip = 1, 2
            call pftc%get_shiftmap_profile(times0, counts0)
            do r = 1, NREF
                call pftc%gen_shiftmap(SHIFTMAP_FULL, r, ip)
                call pftc%shiftmap_mode(SHIFTMAP_FULL, 6.d0, 0.d0, ro, ir, a, losses(r), &
                    &temp_phys=20.d0, sdev=widths(r))
            enddo
            call pftc%get_shiftmap_profile(times, counts0)
            full_time = sum(times(4:5) - times0(4:5))
            times0 = times
            best = huge(1.)
            selected_widths = -1.
            do r = 1, NREF
                call pftc%gen_shiftmap(SHIFTMAP_FULL, r, ip)
                call pftc%shiftmap_mode(SHIFTMAP_FULL, 6.d0, 0.d0, ro, ir, a, loss, &
                    &temp_phys=20.d0, sdev=selected_widths(r), width_cutoff=maxval(best))
                call assert_true(loss == losses(r), 'width cutoff leaves each candidate loss identical')
                call update_joint_inpl_screen_best(loss, best)
            enddo
            call pftc%get_shiftmap_profile(times, counts1)
            selective_time = sum(times(4:5) - times0(4:5))
            write(*,'(A,I0,A,I0,A,2F10.4)') '  screened ', NREF, ', widths ', counts1(5)-counts0(5), &
                &', full/selective posterior ms ', 1.d3*full_time, 1.d3*selective_time
            call assert_true(counts1(5)-counts0(5) < NREF, 'selective width calculation removes measured work')
            call assert_true(counts1(3)-counts0(3) == NREF, 'selective widths keep every reference map')
            call assert_true(counts1(4)-counts0(4) == NREF, 'selective widths use one selection traversal per map')
            work = losses
            do j = 1, KEEP
                selected = minloc(work,dim=1)
                call assert_true(selected_widths(selected) == widths(selected), 'each final shortlisted width is bit identical')
                work(selected) = huge(1.)
            enddo
        enddo
        call pftc%kill
        deallocate(p, pftc, sigma2, refs, ptcls, ctfs)
    end subroutine test_joint_inpl_screen_width_identity

    ! The cost of the map against the present coarse grid, per pair, at the in-plane tester's fixture sizes (box 64,
    ! 1.3 A/px, mask 60 A), objfun=euclid with CTF, at lp 8 and lp 2.7 A: the 5 x 5 lattice of
    ! coarse_search_opt_angle (25 all-rotation evaluations of a shifted reference) against the map at the window's
    ! radius (5 px, step lp/4, 2 z_max + 3 directions rounded up to an FFT-friendly count) and, at lp 8, at the
    ! centring disk (30 A). Printed, not asserted.
    subroutine test_kernel_timing()
        use simple_eul_prob_tab_utils, only: posterior_temperature
        integer,             parameter           :: NLP = 2
        real,                parameter           :: LPS(NLP) = [8.0, 2.7], SMPD = 1.3, WINDOW = 5.0, DISK_A = 30.0
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), vals(:,:,:), corrs(:)
        real(dp),            allocatable         :: rhos(:)
        integer(timer_int_kind) :: t0
        real(dp)                :: t_coarse, t_win, t_disk, t_draw, step, lse_prior, logp0, temp, logz
        real                    :: x, y, loss
        integer                 :: kfromto(2), nrots, ilp, irep, ix, iy, nrho, nalpha, nrep, irot, irho, ialpha
        write(*,'(A)') 'test_kernel_timing'
        write(*,'(A)') '  per pair, ms: the coarse 5x5 lattice | the map at the 5 px window | the map at the 30 A disk'
        do ilp = 1, NLP
            call set_fixed_seed(20261104)
            allocate(p, pftc)
            call make_pftc_kernel(p, pftc, 'euclid', 1, 64, SMPD, 60.0, LPS(ilp), 0, 1, 1, sigma2, refs, ptcls, ctfs, kfromto)
            nrots = pftc%get_nrots()
            nrep  = merge(20, 5, ilp == 1)
            allocate(corrs(nrots))
            t0 = tic()
            do irep = 1, nrep
                do ix = 1, 5
                    do iy = 1, 5
                        x = -WINDOW + (real(ix) - 0.5) * 2.0 * WINDOW / 5.0
                        y = -WINDOW + (real(iy) - 0.5) * 2.0 * WINDOW / 5.0
                        call pftc%gen_objfun_vals(1, 1, [x, y], corrs)
                    enddo
                enddo
            enddo
            t_coarse = 1.d3 * real(toc(t0),dp) / real(nrep,dp)
            step = real(LPS(ilp) / SMPD, dp) / 4.d0
            call magnitudes(real(WINDOW,dp), step, rhos)
            nalpha = shiftmap_ndirections(2 * ceiling(DTWOPI * real(kfromto(2),dp) * rhos(size(rhos)) / 64.d0) + 3)
            call pftc%new_shiftmap(SHIFTMAP_FULL, rhos, nalpha, kfromto(2))
            call pftc%shiftmap_dims(SHIFTMAP_FULL, nrho, nalpha)
            allocate(vals(nalpha,nrots,nrho))
            t0 = tic()
            do irep = 1, nrep
                call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, 1)
                call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals)
            enddo
            t_win = 1.d3 * real(toc(t0),dp) / real(nrep,dp)
            write(*,'(A,F5.1,A,I4,A,I3,A,I3,A,I4,A,F9.3,A,F9.3)') '  lp ', LPS(ilp), ' A: nrots ', nrots, ', shells ',&
                &kfromto(2)-kfromto(1)+1, ', window grid ', nrho, ' x ', nalpha, ' | coarse ', t_coarse, ' | window ', t_win
            deallocate(vals, rhos)
            if( ilp == 1 )then
                call magnitudes(real(DISK_A / SMPD,dp), step, rhos)
                nalpha = shiftmap_ndirections(2 * ceiling(DTWOPI * real(kfromto(2),dp) * rhos(size(rhos)) / 64.d0) + 3)
                call pftc%new_shiftmap(SHIFTMAP_FULL, rhos, nalpha, kfromto(2))
                call pftc%shiftmap_dims(SHIFTMAP_FULL, nrho, nalpha)
                allocate(vals(nalpha,nrots,nrho))
                t0 = tic()
                do irep = 1, nrep
                    call pftc%gen_shiftmap(SHIFTMAP_FULL, 1, 1)
                    call pftc%shiftmap_objfun_grid(SHIFTMAP_FULL, vals)
                enddo
                t_disk = 1.d3 * real(toc(t0),dp) / real(nrep,dp)
                call pftc%shiftmap_prior(SHIFTMAP_FULL, 1.d0 / (2.d0 * (10.d0 / SMPD)**2), lse_prior, logp0)
                temp = real(posterior_temperature(pftc%wsqsum_ptcl_now(1), pftc%get_pftsz()), dp)
                t0 = tic()
                do irep = 1, nrep
                    call pftc%shiftmap_draw(SHIFTMAP_FULL, temp, 1.d0 / (2.d0 * (10.d0 / SMPD)**2), lse_prior,&
                        &.false., irot, irho, ialpha, loss, logz, ordinal=irep)
                enddo
                t_draw = 1.d3 * real(toc(t0),dp) / real(nrep,dp)
                write(*,'(A,I3,A,I4,A,F9.3,A,F9.3)') '           disk grid ', nrho, ' x ', nalpha, ' | disk ', t_disk,&
                    &' | + draw ', t_draw
                deallocate(vals, rhos)
            endif
            call pftc%kill
            deallocate(refs, ptcls, ctfs, corrs, p, pftc)
            if( allocated(sigma2) ) deallocate(sigma2)
        enddo
    end subroutine test_kernel_timing

end submodule simple_polarft_shiftmap_tester
