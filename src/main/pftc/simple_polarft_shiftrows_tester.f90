!@descr: white-box unit tests of the rows of shifted particles (simple_polarft_shiftrows), a submodule of simple_polarft_calc
! The rows must equal the shift map's cells at the rotations that are whole direction steps, give the mode and the
! physical width of an independent double-precision evaluation of every (copy, rotation) loss over the map's band,
! keep a pair's values whatever its neighbours in its column, and give the same values on a forced team as on one thread.
submodule (simple_polarft_calc) simple_polarft_shiftrows_tester
use simple_rnd,                only: rnd_scope_key, RND_PROG_REFINE3D, RND_PASS_ALIGN
use simple_test_polar_fixture, only: shift_args, rotate_half_ring
use simple_test_utils
implicit none

contains

    module subroutine run_all_polarft_shiftrows_tests()
        write(*,'(A)') '**** running all polar shift rows tests ****'
        call test_rows_agree_with_map()
        call test_rows_oracle()
        call test_rows_tiles()
        call test_rows_threads()
        call test_rows_setup_reuse()
    end subroutine run_all_polarft_shiftrows_tests

    !> a Euclidean calculator on random references and CTF-weighted particles of both halves (box 64, 48 ring
    !! positions), its noise spectra, and the polar data it holds
    subroutine make_rows_calc( p, pftc, nthr, nrefs, nptcls, sigma2, refs, ptcls, ctfs, kfromto )
        class(parameters), target,              intent(inout) :: p
        class(polarft_calc),                    intent(inout) :: pftc
        integer,                                intent(in)    :: nthr, nrefs, nptcls
        real,              allocatable, target, intent(inout) :: sigma2(:,:)
        complex(sp),       allocatable,         intent(out)   :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),          allocatable,         intent(out)   :: ctfs(:,:,:)
        integer,                                intent(out)   :: kfromto(2)
        type(cmdline) :: cline
        real          :: theta
        integer       :: k, pp, pdim(3), iref, iptcl, pftsz, ieo
        call cline%set('box',     64.)
        call cline%set('smpd',    1.)
        call cline%set('mskdiam', 48.)
        call cline%set('pftsz',   48.)
        call cline%set('nptcls',  real(nptcls))
        call cline%set('nthr',    real(nthr))
        call cline%set('ctf',     'yes')
        call cline%set('objfun',  'euclid')
        call p%new(cline)
        call set_fixed_seed(20261206)
        kfromto = [2, 11]
        call pftc%new(p, nrefs, [1,nptcls], kfromto)
        call pftc%set_rnd_scope(rnd_scope_key(20261206_int64, RND_PROG_REFINE3D, RND_PASS_ALIGN, 1))
        pftsz = pftc%get_pftsz()
        pdim  = pftc%get_pdim_interp()
        allocate(refs(pdim(1),pdim(2):pdim(3),nrefs,2), ptcls(pdim(1),pdim(2):pdim(3),nptcls), source=cmplx(0.,0.))
        allocate(ctfs(pdim(1),pdim(2):pdim(3),nptcls), source=1.0)
        do iref = 1, nrefs
            do ieo = 1, 2
                do k = kfromto(1), kfromto(2)
                    do pp = 1, pftsz
                        refs(pp,k,iref,ieo) = cmplx(gasdev(), gasdev()) / real(k)
                    enddo
                enddo
                call pftc%set_ref_pft(iref, refs(:,:,iref,ieo), iseven=(ieo == 1))
            enddo
        enddo
        do iptcl = 1, nptcls
            do k = kfromto(1), kfromto(2)
                do pp = 1, pftsz
                    theta = real(pp-1) * TWOPI / real(2*pftsz)
                    ptcls(pp,k,iptcl) = cmplx(gasdev(), gasdev()) / real(k)
                    ctfs(pp,k,iptcl)  = 0.3 + 0.7 * abs(sin(0.15 * real(k) * (1. + 0.1 * real(iptcl)) + 0.8 * cos(2. * theta + 0.3)))
                enddo
            enddo
            call pftc%set_eo(iptcl, mod(iptcl,2) == 0)
            call pftc%set_ptcl_ctfmat(iptcl, ctfs(:,:,iptcl))
            call pftc%set_ptcl_pft(iptcl, ptcls(:,:,iptcl))
        enddo
        call pftc%memoize_refs
        call pftc%memoize_ptcls
        if( allocated(sigma2) ) deallocate(sigma2)
        allocate(sigma2(kfromto(1):kfromto(2),2))
        do k = kfromto(1), kfromto(2)
            sigma2(k,1) = 0.5 + 0.1 * real(k)
            sigma2(k,2) = 0.8 + 0.05 * real(k)
        enddo
        call pftc%assign_sigma2_noise(sigma2)
    end subroutine make_rows_calc

    !> At the rotations that are whole direction steps every cell of the map is one copy's row: within 1e-4 of the loss,
    !! for a window-like lattice (12 directions of a 96-rotation ring, 12 such rotations) and a
    !! disk-like one (8 directions, every twelfth rotation), both halves
    subroutine test_rows_agree_with_map()
        real(dp),            parameter           :: RHOS_W(3) = [0.d0, 1.5d0, 3.5d0], RHOS_D(5) = [0.d0, 2.d0, 4.d0, 6.d0, 8.d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:)
        real(dp)       :: maxdiff, worst
        real(dp)       :: times(4)
        integer(int64) :: counts(3), work_bytes
        integer        :: kb(2), ip, ir, ncells, ncoin, ntot
        write(*,'(A)') 'test_rows_agree_with_map'
        allocate(p, pftc)
        call make_rows_calc(p, pftc, 1, 3, 2, sigma2, refs, ptcls, ctfs, kb)
        call pftc%new_shiftmap(SHIFTMAP_WINDOW, RHOS_W, 12, 6)
        call pftc%new_shiftmap(SHIFTMAP_JOINT_INPL_SCREEN, RHOS_D,  8, 6)
        call pftc%setup_shiftrows(SHIFTMAP_WINDOW)
        call pftc%get_shiftrows_profile(times, counts, work_bytes=work_bytes)
        ! One thread, 49 bins, 5 map shells and 10 full shells. 25 and 33 shifts pad to 32 and 48.
        call assert_true(work_bytes == 261792_int64, 'window shift-row work includes the partial block padding')
        call pftc%setup_shiftrows(SHIFTMAP_JOINT_INPL_SCREEN)
        call pftc%get_shiftrows_profile(times, counts, work_bytes=work_bytes)
        call assert_true(work_bytes == 261792_int64 + 324512_int64, 'both maps keep their shift-row work')
        call assert_int(1 + 2 * 12, pftc%srgeom(SHIFTMAP_WINDOW)%nsh, 'the window''s distinct shifts')
        call assert_int(1 + 4 * 8,  pftc%srgeom(SHIFTMAP_JOINT_INPL_SCREEN)%nsh, 'the disk''s distinct shifts')
        worst = 0.d0
        ntot  = 0
        do ip = 1, 2
            do ir = 1, 3
                call pftc%shiftrows_agreement(SHIFTMAP_WINDOW, ir, ip, maxdiff, ncells, ncoin)
                call assert_int(12, ncoin, 'the window''s coinciding rotations')
                call assert_int(12 * 3 * 12, ncells, 'every window cell at them compared')
                worst = max(worst, maxdiff)
                ntot  = ntot + ncells
                call pftc%shiftrows_agreement(SHIFTMAP_JOINT_INPL_SCREEN, ir, ip, maxdiff, ncells, ncoin)
                call assert_int(8, ncoin, 'the disk''s coinciding rotations')
                worst = max(worst, maxdiff)
                ntot  = ntot + ncells
            enddo
        enddo
        write(*,'(A,I0,A,ES10.3)') '  cells compared ', ntot, ', largest |row - cell| ', worst
        call assert_true(worst <= 1.d-4, 'the rows equal the map''s cells at whole direction steps')
        call pftc%kill
        deallocate(pftc, p)
    end subroutine test_rows_agree_with_map

    !> The joint in-plane screen against every (copy, rotation) loss over the map's band in double precision from the polar data: the
    !! same mode (copy and rotation, the shift in the reference's frame), its loss within 1e-5 and the physical width
    !! within 1e-3 relative, with and without the prior, at a broad and a sharp temperature, on the lattice as
    !! built and moved to a centre
    subroutine test_rows_oracle()
        real(dp),            parameter           :: RHOS(4) = [0.d0, 1.d0, 2.5d0, 4.d0]
        real(dp),            parameter           :: TPHYS(2) = [4.d0, 60.d0], PRIORS(2) = [0.d0, 0.1d0]
        real(dp),            parameter           :: CENTRES(2,2) = reshape([0.d0, 0.d0, 2.2d0, -1.3d0], [2,2])
        integer,             parameter           :: NALPHA = 10, KSTOP = 7
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:), rot(:,:)
        real(sp),            allocatable         :: ctfs(:,:,:)
        real(dp),            allocatable         :: ax(:,:), ay(:,:), oracle(:,:), osh(:,:), ologa(:), omult(:), orho2(:), opri2(:)
        complex(dp) :: obs
        real(dp)    :: num, den, wk, arg, lw, lwmax, lph, lphmax, wsum, wx, wy, wr2, w, sd
        real(dp)    :: maxloss, maxwidth
        real(sp)    :: xy(2), loss(1), sdev(1), xyo(2)
        integer     :: kb(2), ip, ieo, ih, nsh, m, r, k, j, nrots, it, ipr, irot(1), mo, ro
        integer     :: nmode, ir, ia, ic
        write(*,'(A)') 'test_rows_oracle'
        allocate(p, pftc)
        call make_rows_calc(p, pftc, 1, 2, 2, sigma2, refs, ptcls, ctfs, kb)
        call pftc%new_shiftmap(SHIFTMAP_WINDOW, RHOS, NALPHA, KSTOP)
        call pftc%setup_shiftrows(SHIFTMAP_WINDOW)
        nsh   = pftc%srgeom(SHIFTMAP_WINDOW)%nsh
        nrots = pftc%get_nrots()
        allocate(ax(48,kb(1):kb(2)), ay(48,kb(1):kb(2)), oracle(nrots,nsh), rot(48,kb(1):KSTOP))
        call shift_args(48, kb, 64, ax, ay)
        ! the lattice's distinct shifts and their cells from the map's grid, independently of the rows: the origin
        ! holds the NALPHA cells of the zero magnitude
        allocate(osh(2,nsh), ologa(nsh), omult(nsh), orho2(nsh), opri2(nsh))
        osh(:,1) = 0.d0
        ologa(1) = pftc%shiftmap(SHIFTMAP_WINDOW)%get_log_area(1)
        omult(1) = log(real(NALPHA,dp))
        orho2(1) = 0.d0
        call assert_int(1 + (size(RHOS) - 1) * NALPHA, nsh, 'the lattice''s distinct shifts')
        do ir = 2, size(RHOS)
            do ia = 1, NALPHA
                m = 1 + (ir - 2) * NALPHA + ia
                osh(:,m) = RHOS(ir) * [cos(DTWOPI*real(ia-1,dp)/real(NALPHA,dp)), sin(DTWOPI*real(ia-1,dp)/real(NALPHA,dp))]
                ologa(m) = pftc%shiftmap(SHIFTMAP_WINDOW)%get_log_area(ir)
                omult(m) = 0.d0
                orho2(m) = RHOS(ir)**2
            enddo
        enddo
        maxloss  = 0.d0
        maxwidth = 0.d0
        nmode    = 0
        do ip = 1, 2
            ih  = merge(1, 2, pftc%iseven(pftc%pinds(ip)))
            ieo = ih
            ! the losses of every copy and rotation over the band
            den = 0.d0
            do k = kb(1), KSTOP
                wk  = real(k,dp) / real(sigma2(k,ih),dp)
                den = den + wk * sum(abs(cmplx(ptcls(:,k,ip),kind=dp))**2)
            enddo
            ! the lattice as built, then moved to a centre: the copies' shifts and the prior from the particle's own
            do ic = 1, 2
                opri2 = (osh(1,:) + CENTRES(1,ic))**2 + (osh(2,:) + CENTRES(2,ic))**2
                do r = 1, nrots
                    call rotate_half_ring(48, KSTOP-kb(1)+1, refs(:,kb(1):KSTOP,1,ieo), r, rot)
                    do m = 1, nsh
                        num = 0.d0
                        do k = kb(1), KSTOP
                            wk = real(k,dp) / real(sigma2(k,ih),dp)
                            do j = 1, 48
                                arg = ax(j,k) * (osh(1,m) + CENTRES(1,ic)) + ay(j,k) * (osh(2,m) + CENTRES(2,ic))
                                obs = cmplx(ptcls(j,k,ip),kind=dp) * cmplx(cos(arg), -sin(arg), kind=dp)
                                num = num + wk * abs(obs - real(ctfs(j,k,ip),dp) * cmplx(rot(j,k),kind=dp))**2
                            enddo
                        enddo
                        oracle(r,m) = num / den
                    enddo
                enddo
                if( ic == 1 )then
                    call pftc%shiftrows_copies(SHIFTMAP_WINDOW, ip)
                else
                    call pftc%shiftrows_copies(SHIFTMAP_WINDOW, ip, real(CENTRES(:,ic), sp))
                endif
                do it = 1, 2
                    do ipr = 1, 2
                        lwmax  = -huge(1.d0)
                        lphmax = -huge(1.d0)
                        mo = 1
                        ro = 1
                        do m = 1, nsh
                            do r = 1, nrots
                                lw = ologa(m) - PRIORS(ipr) * opri2(m) - 0.3d0 * TPHYS(it) * oracle(r,m)
                                if( lw > lwmax )then
                                    lwmax = lw
                                    mo = m
                                    ro = r
                                endif
                                lphmax = max(lphmax, ologa(m) - PRIORS(ipr) * opri2(m) - TPHYS(it) * oracle(r,m))
                            enddo
                        enddo
                        wsum = 0.d0
                        wx   = 0.d0
                        wy   = 0.d0
                        wr2  = 0.d0
                        do m = 1, nsh
                            do r = 1, nrots
                                lph = ologa(m) - PRIORS(ipr) * opri2(m) - TPHYS(it) * oracle(r,m)
                                w   = exp(lph - lphmax + omult(m))
                                wsum = wsum + w
                                wx   = wx  + w * osh(1,m)
                                wy   = wy  + w * osh(2,m)
                                wr2  = wr2 + w * orho2(m)
                            enddo
                        enddo
                        sd = sqrt(max(0.d0, wr2 / wsum - (wx / wsum)**2 - (wy / wsum)**2))
                        call pftc%shiftrows_joint_inpl_screen(SHIFTMAP_WINDOW, ip, 1, [1], 0.3d0 * TPHYS(it), PRIORS(ipr), TPHYS(it),&
                            &irot, xy, loss, sdev)
                        xyo = shift_ptcl2ref(real(osh(:,mo),sp), pftc%get_rot(ro))
                        if( irot(1) == ro .and. all(abs(xy - xyo) < 1.e-5) ) nmode = nmode + 1
                        maxloss  = max(maxloss,  abs(real(loss(1),dp) - oracle(ro,mo)))
                        maxwidth = max(maxwidth, abs(real(sdev(1),dp) - sd) / max(sd, 1.d-2))
                    enddo
                enddo
            enddo
        enddo
        write(*,'(A,I0,A,ES10.3,A,ES10.3)') '  modes found ', nmode, ' of 16; largest loss error ', maxloss,&
            &', largest relative width error ', maxwidth
        call assert_int(16, nmode, 'the joint in-plane screen''s mode is the oracle''s (copy and rotation, the copy''s shift in the reference''s frame)')
        call assert_true(maxloss <= 1.d-5, 'the mode''s loss is the oracle''s')
        call assert_true(maxwidth <= 1.d-3, 'the physical width is the oracle''s')
        call pftc%kill
        deallocate(pftc, p)
    end subroutine test_rows_oracle

    !> A pair's values do not depend on its neighbours: a candidate pool of 45 references (a full and a short tile, copies short
    !! of whole product rows) against the same candidate pool with every other one replaced, bit for bit in its column; alone (in
    !! another column, which the BLAS rounds otherwise) the same mode and the values within rounding
    subroutine test_rows_tiles()
        real(dp),            parameter           :: RHOS(3) = [0.d0, 1.5d0, 3.d0]
        integer,             parameter           :: NREFS   = 45
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:)
        real(sp) :: xy(2,NREFS), loss(NREFS), sdev(NREFS), xy1(2), loss1(1), sdev1(1)
        real(sp) :: xy2(2,NREFS), loss2(NREFS), sdev2(NREFS)
        integer  :: kb(2), irot(NREFS), irot1(1), irot2(NREFS), ir, nsame, nkept, nclose
        integer  :: candidate_pool(NREFS), candidate_pool2(NREFS)
        write(*,'(A)') 'test_rows_tiles'
        allocate(p, pftc)
        call make_rows_calc(p, pftc, 1, NREFS, 1, sigma2, refs, ptcls, ctfs, kb)
        call pftc%new_shiftmap(SHIFTMAP_WINDOW, RHOS, 9, 6)
        call pftc%setup_shiftrows(SHIFTMAP_WINDOW)
        call assert_true(mod(pftc%srgeom(SHIFTMAP_WINDOW)%nsh, PFTC_BLOCK_NB) /= 0, 'the copies end in a partial product row')
        do ir = 1, NREFS
            candidate_pool(ir)  = 1 + modulo(7 * ir, NREFS)
            candidate_pool2(ir) = candidate_pool(ir)
            if( mod(ir,2) == 0 ) candidate_pool2(ir) = 1 + modulo(11 * ir, NREFS)
        enddo
        call pftc%shiftrows_copies(SHIFTMAP_WINDOW, 1)
        call pftc%shiftrows_joint_inpl_screen(SHIFTMAP_WINDOW, 1, NREFS, candidate_pool,  20.d0, 0.05d0, 50.d0, irot,  xy,  loss,  sdev)
        call pftc%shiftrows_joint_inpl_screen(SHIFTMAP_WINDOW, 1, NREFS, candidate_pool2, 20.d0, 0.05d0, 50.d0, irot2, xy2, loss2, sdev2)
        nkept = 0
        nsame = 0
        nclose = 0
        do ir = 1, NREFS
            if( mod(ir,2) == 1 )then
                nkept = nkept + 1
                if( irot2(ir) == irot(ir) .and. all(xy2(:,ir) == xy(:,ir)) .and. loss2(ir) == loss(ir) .and.&
                    &sdev2(ir) == sdev(ir) ) nsame = nsame + 1
            endif
            call pftc%shiftrows_joint_inpl_screen(SHIFTMAP_WINDOW, 1, 1, candidate_pool(ir:ir), 20.d0, 0.05d0, 50.d0, irot1, xy1, loss1, sdev1)
            if( irot1(1) == irot(ir) .and. all(xy1 == xy(:,ir)) .and. abs(loss1(1) - loss(ir)) <= 1.e-6 * abs(loss(ir)) .and.&
                &abs(sdev1(1) - sdev(ir)) <= 1.e-5 * max(sdev(ir), 1.e-2) ) nclose = nclose + 1
        enddo
        call assert_int(nkept, nsame, 'a pair in its column has the same values whatever its neighbours')
        call assert_int(NREFS, nclose, 'a pair in another column has the same mode and its values within rounding')
        call pftc%kill
        deallocate(pftc, p)
    end subroutine test_rows_tiles

    !> The joint in-plane screen of every particle's candidate pool at one thread and on a forced team (four in the gate) is the same bit for bit
    subroutine test_rows_threads()
        real(dp),            parameter           :: RHOS(4) = [0.d0, 1.5d0, 3.d0, 4.5d0]
        integer,             parameter           :: NREFS   = 40
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:), xy_s(:,:,:), xy_p(:,:,:), l_s(:,:), l_p(:,:), w_s(:,:), w_p(:,:)
        integer,             allocatable         :: r_s(:,:), r_p(:,:)
        integer :: kb(2), nthr_test, nptcls, ip, nthr_prev, actual_team, expected_team, ir
        integer :: candidate_pool(NREFS)
        write(*,'(A)') 'test_rows_threads'
        allocate(p, pftc)
        nthr_test = 4
        !$ nthr_test = min(24, max(4, omp_get_num_procs()))
        nptcls = 2 * nthr_test
        call make_rows_calc(p, pftc, nthr_test, NREFS, nptcls, sigma2, refs, ptcls, ctfs, kb)
        call pftc%new_shiftmap(SHIFTMAP_JOINT_INPL_SCREEN, RHOS, 12, 6)
        call pftc%setup_shiftrows(SHIFTMAP_JOINT_INPL_SCREEN)
        do ir = 1, NREFS
            candidate_pool(ir) = ir
        enddo
        allocate(xy_s(2,NREFS,nptcls), xy_p(2,NREFS,nptcls), l_s(NREFS,nptcls), l_p(NREFS,nptcls), w_s(NREFS,nptcls),&
            &w_p(NREFS,nptcls), r_s(NREFS,nptcls), r_p(NREFS,nptcls))
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        !$ call omp_set_num_threads(1)
        do ip = 1, nptcls
            call pftc%shiftrows_copies(SHIFTMAP_JOINT_INPL_SCREEN, ip)
            call pftc%shiftrows_joint_inpl_screen(SHIFTMAP_JOINT_INPL_SCREEN, ip, NREFS, candidate_pool, 9.d0, 0.08d0, 30.d0, r_s(:,ip), xy_s(:,:,ip),&
                &l_s(:,ip), w_s(:,ip))
        enddo
        !$ call omp_set_num_threads(nthr_test)
        actual_team   = 1
        expected_team = 1
        !$ expected_team = 4
        !$omp parallel default(shared) private(ip) proc_bind(close)
        !$omp single
        !$ actual_team = omp_get_num_threads()
        !$omp end single
        !$omp do schedule(dynamic)
        do ip = 1, nptcls
            call pftc%shiftrows_copies(SHIFTMAP_JOINT_INPL_SCREEN, ip)
            call pftc%shiftrows_joint_inpl_screen(SHIFTMAP_JOINT_INPL_SCREEN, ip, NREFS, candidate_pool, 9.d0, 0.08d0, 30.d0, r_p(:,ip), xy_p(:,:,ip),&
                &l_p(:,ip), w_p(:,ip))
        enddo
        !$omp end do
        !$omp end parallel
        !$ call omp_set_num_threads(nthr_prev)
        write(*,'(A,I0)') '  forced rows team: ', actual_team
        call assert_true(actual_team >= expected_team, 'the rows comparison actually ran a parallel team')
        call assert_true(all(r_p == r_s) .and. all(xy_p == xy_s) .and. all(l_p == l_s) .and. all(w_p == w_s),&
            &'the forced team gives the serial joint in-plane screen bit for bit')
        call pftc%kill
        deallocate(pftc, p)
    end subroutine test_rows_threads

    !> The rows are kept while no map is built anew (a second set-up of the same maps reuses them and the joint in-plane screen
    !! gives the same values) and taken anew after a map is rebuilt with another lattice
    subroutine test_rows_setup_reuse()
        real(dp),            parameter           :: RHOS_A(3) = [0.d0, 1.5d0, 3.d0], RHOS_B(4) = [0.d0, 1.d0, 2.d0, 3.d0]
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: pftc
        real,                allocatable         :: sigma2(:,:)
        complex(sp),         allocatable         :: refs(:,:,:,:), ptcls(:,:,:)
        real(sp),            allocatable         :: ctfs(:,:,:)
        real(sp)       :: xy1(2,3), loss1(3), sdev1(3), xy2(2,3), loss2(3), sdev2(3)
        integer        :: kb(2), irot1(3), irot2(3)
        integer(int64) :: builds
        write(*,'(A)') 'test_rows_setup_reuse'
        allocate(p, pftc)
        call make_rows_calc(p, pftc, 1, 3, 1, sigma2, refs, ptcls, ctfs, kb)
        call pftc%new_shiftmap(SHIFTMAP_WINDOW, RHOS_A, 8, 6)
        call pftc%setup_shiftrows(SHIFTMAP_WINDOW)
        builds = pftc%srgeom(SHIFTMAP_WINDOW)%map_builds
        call pftc%shiftrows_copies(SHIFTMAP_WINDOW, 1)
        call pftc%shiftrows_joint_inpl_screen(SHIFTMAP_WINDOW, 1, 3, [1,2,3], 10.d0, 0.d0, 30.d0, irot1, xy1, loss1, sdev1)
        ! the same maps again (a fill's next batch): the map and its rows are kept, the thread's copies with them
        call pftc%new_shiftmap(SHIFTMAP_WINDOW, RHOS_A, 8, 6)
        call pftc%setup_shiftrows(SHIFTMAP_WINDOW)
        call assert_true(pftc%srgeom(SHIFTMAP_WINDOW)%map_builds == builds, 'the same map keeps its build')
        call assert_int(1, pftc%srwork(1,SHIFTMAP_WINDOW)%iptcl, 'and its rows, not taken anew')
        call pftc%shiftrows_copies(SHIFTMAP_WINDOW, 1)
        call pftc%shiftrows_joint_inpl_screen(SHIFTMAP_WINDOW, 1, 3, [1,2,3], 10.d0, 0.d0, 30.d0, irot2, xy2, loss2, sdev2)
        call assert_true(all(irot1 == irot2) .and. all(xy1 == xy2) .and. all(loss1 == loss2) .and. all(sdev1 == sdev2),&
            &'kept rows give the same joint in-plane screen')
        ! another lattice: the rows are taken anew
        call pftc%new_shiftmap(SHIFTMAP_WINDOW, RHOS_B, 8, 6)
        call pftc%setup_shiftrows(SHIFTMAP_WINDOW)
        call assert_int(1 + 3 * 8, pftc%srgeom(SHIFTMAP_WINDOW)%nsh, 'a rebuilt map has new rows')
        call pftc%kill
        deallocate(pftc, p)
    end subroutine test_rows_setup_reuse

end submodule simple_polarft_shiftrows_tester
