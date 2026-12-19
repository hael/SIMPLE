!@descr: unit tests of the double-precision polar reference: its conventions, and its agreement with the host's kernels
! The reference measures devices, so it is measured first: its rows, draws, pool, screened loss, loss at a shift
! and residual against the calculator's own on planted calculators, and one planted error that must show.
module simple_test_pftc_ref_fixture_tester
use simple_defs,                   only: sp, dp
use simple_image,                  only: image
use simple_ori_utils,              only: euler2m
use simple_reconstructor,          only: reconstructor
use simple_sym,                    only: sym
use simple_type_defs,              only: ctfparams, CTFFLAG_NO
use simple_eul_prob_tab_utils,     only: candidate_pool_size, posterior_temperature, disk_radius_px
use simple_polarft_calc,           only: shift_ref2ptcl, SHIFTMAP_JOINT_INPL_SCREEN, SHIFTMAP_WINDOW, SHIFTMAP_CENTRE
use simple_rnd,                    only: rnd_key, rnd_scope_key, RND_PROG_REFINE3D, RND_PASS_ALIGN, ran3, gasdev
use simple_srch_sort_loc,          only: minnloc
use simple_test_pftc_ref_fixture,  only: pftc_reference, pftc_planted, pftc_planted_spec, reference_pool,&
    &PFTC_REF_PLANT_NONE, PFTC_REF_PLANT_OTHER_HALF_WEIGHTS, PFTC_REF_PLANT_ROTATION_OFF, reference_polarize,&
    &reference_insert
use simple_test_utils,             only: assert_true, assert_int, set_fixed_seed
use, intrinsic :: iso_fortran_env, only: int64
implicit none
private
public :: run_all_pftc_reference_tests, run_all_pftc_reference_matrix_tests

! a host value in float32 against the same sum in double: a row within this of its largest loss, a single loss or
! a residual within this of max(1, value) or of the shell's value
real(dp), parameter :: ROW_TOL = 2.e-6_dp, LOSS_TOL = 2.e-6_dp, RESIDUAL_TOL = 2.e-6_dp
! the two forms of one shift, the shift turned in float32
real(dp), parameter :: FRAME_TOL = 1.e-7_dp
! a draw may change where the float32 row puts the variate on the other side of a rotation's edge
integer,  parameter :: DRAWS_PER_10000 = 10, DRAWS_SLACK = 2
integer,  parameter :: SCOPE_SEED = 20261216
! the host's float32 polar transform and accumulators against the same sums in double, relative rms: the
! transform, an accumulator's sums and its weights
real(dp), parameter :: POLAR_TOL = 1.e-5_dp, INSERT_SUMS_TOL = 1.5e-6_dp, INSERT_WEIGHTS_TOL = 1.5e-6_dp

! how the reference agrees with the host on one planted calculator
type :: reference_agreement
    integer  :: npairs       = 0
    integer  :: nchanged     = 0     ! pairs whose drawn rotation differs
    integer  :: npool        = 0     ! particles whose pool differs
    real(dp) :: max_row      = 0._dp ! a row's largest difference over its largest loss, the reference unshifted
    real(dp) :: max_row_sh   = 0._dp ! the same with the reference shifted
    real(dp) :: max_draw     = 0._dp ! a drawn loss or a row's least loss, same rotation, over max(1, loss)
    real(dp) :: max_temp     = 0._dp ! a temperature's relative difference
    real(dp) :: max_loss     = 0._dp ! a loss at a shift and rotation over max(1, loss)
    real(dp) :: max_screen   = 0._dp ! a screened pair's loss at the host's node over max(1, loss)
    real(dp) :: max_residual = 0._dp ! a shell's residual, relative
    real(dp) :: max_frame    = 0._dp ! the reference's own two forms of one shift
    integer  :: nscreened    = 0     ! pairs screened
    integer  :: ntruth       = 0     ! particles whose planted reference has the least loss at the planted pose
end type reference_agreement

contains

    subroutine run_all_pftc_reference_tests()
        type(pftc_planted_spec) :: spec
        write(*,'(A)') '**** running all polar reference tests ****'
        call test_case(spec, 'cropped, two states, 224 rotations')
        ! the planted errors act on every pair: two references and a particle in each half show them
        spec%nspace = 2
        spec%nptcls = 2
        call test_plants(spec)
        call test_polarize()
        call test_insert('c1')
        call test_insert('d2')
    end subroutine run_all_pftc_reference_tests

    ! cropped and not, one to three states, the three transfer-function modes and five rotation counts, two of
    ! them no multiple of eight
    subroutine run_all_pftc_reference_matrix_tests()
        real,             parameter :: MSK(5)   = [36., 48., 52., 108., 112.]
        integer,          parameter :: NROTS(5) = [224, 300, 324, 676, 704]
        integer,          parameter :: BOXES(5) = [80, 104, 112, 224, 232]
        character(len=4), parameter :: CTFS(3)  = ['yes ', 'flip', 'no  ']
        type(pftc_planted_spec) :: spec
        character(len=64)       :: label
        integer                 :: im, icrop, ns, ic
        write(*,'(A)') '**** running all polar reference matrix tests ****'
        do im = 1, size(MSK)
            do icrop = 0, 1
                do ns = 1, 3
                    do ic = 1, size(CTFS)
                        spec          = pftc_planted_spec()
                        spec%msk_crop = MSK(im)
                        spec%box_crop = BOXES(im)
                        spec%box      = BOXES(im) + 16 * icrop
                        spec%nstates  = ns
                        spec%nspace   = 4
                        spec%nptcls   = 4
                        spec%ctf      = CTFS(ic)
                        spec%seed     = 20261216 + 100 * im + 10 * ns + ic + icrop
                        write(label,'(I0,A,I0,A,I0,A,I0,A,A)') NROTS(im), ' rotations, box ', spec%box, ' crop ',&
                            &spec%box_crop, ', ', ns, ' states, ctf ', trim(CTFS(ic))
                        call test_case(spec, trim(label), NROTS(im))
                    enddo
                enddo
            enddo
        enddo
    end subroutine run_all_pftc_reference_matrix_tests

    subroutine test_case( spec, label, nrots )
        type(pftc_planted_spec), intent(in) :: spec
        character(len=*),        intent(in) :: label
        integer, optional,       intent(in) :: nrots
        class(pftc_planted),   allocatable, target :: fx
        class(pftc_reference), allocatable         :: ref
        type(reference_agreement) :: agree
        write(*,'(A)') 'test_case: '//label
        allocate(fx, ref)
        call fx%new(spec, 1)
        call ref%new(fx%calc, fx%sigma2, spec%box)
        if( present(nrots) ) call assert_int(nrots, fx%calc%get_nrots(), 'the mask radius gives the rotation count; '//label)
        call compare(fx, ref, spec, agree, .true.)
        write(*,'(A,6(1X,ES9.2),1X,I0,A,I0)') '    row, shifted row, draw, loss, screen, residual; changed draws:', agree%max_row,&
            &agree%max_row_sh, agree%max_draw, agree%max_loss, agree%max_screen, agree%max_residual, agree%nchanged, ' of ',&
            &agree%npairs
        call assert_true(agree%max_frame <= FRAME_TOL,&
            &'a reference shifted by R(rot) u is the particle shifted by u in its own axes; '//label)
        call assert_int(fx%nptcls, agree%ntruth, 'a planted reference has the least loss at the planted pose; '//label)
        call assert_true(agree%max_temp <= LOSS_TOL, 'the temperature is the host''s; '//label)
        call assert_true(agree%max_row <= ROW_TOL, 'an unshifted row is the host''s within float32; '//label)
        call assert_true(agree%max_row_sh <= ROW_TOL, 'a shifted row is the host''s within float32; '//label)
        call assert_true(10000 * (agree%nchanged - DRAWS_SLACK) <= DRAWS_PER_10000 * agree%npairs,&
            &'the keyed draws are the host''s but for a rotation''s edge; '//label)
        call assert_true(agree%max_draw <= LOSS_TOL, 'a drawn loss and a row''s least loss are the host''s; '//label)
        call assert_int(0, agree%npool, 'the pool is the host''s rule on the same losses; '//label)
        call assert_true(agree%max_loss <= LOSS_TOL, 'the loss at a shift and rotation is the host''s; '//label)
        call assert_true(agree%nscreened > 0 .and. agree%max_screen <= LOSS_TOL,&
            &'the screened loss at the host''s node is the host''s on the window, the disk and the centring disk; '//label)
        call assert_true(agree%max_residual <= RESIDUAL_TOL, 'the residual at a pose is the host''s shell by shell; '//label)
        call ref%kill
        call fx%kill
        deallocate(fx, ref)
    end subroutine test_case

    ! each error planted in the reference is seen by the comparison that covers it
    subroutine test_plants( spec )
        type(pftc_planted_spec), intent(in) :: spec
        class(pftc_planted),   allocatable, target :: fx
        class(pftc_reference), allocatable         :: ref
        type(reference_agreement) :: agree
        write(*,'(A)') 'test_plants'
        allocate(fx, ref)
        call fx%new(spec, 1)
        call ref%new(fx%calc, fx%sigma2, spec%box)
        call ref%set_plant(PFTC_REF_PLANT_OTHER_HALF_WEIGHTS)
        call compare(fx, ref, spec, agree, .true.)
        call assert_true(agree%max_row > ROW_TOL .and. agree%max_screen > LOSS_TOL,&
            &'the other half''s noise weights put the rows and the screened losses outside their tolerances')
        call ref%set_plant(PFTC_REF_PLANT_ROTATION_OFF)
        call compare(fx, ref, spec, agree, .false.)
        call assert_true(agree%max_row > ROW_TOL .and. agree%max_residual > RESIDUAL_TOL,&
            &'a reference one rotation off puts the rows and the residuals outside their tolerances')
        call ref%set_plant(PFTC_REF_PLANT_NONE)
        call ref%kill
        call fx%kill
        deallocate(fx, ref)
    end subroutine test_plants

    ! every comparison of the reference with the host on one planted calculator
    subroutine compare( fx, ref, spec, agree, l_first )
        class(pftc_planted), target, intent(inout) :: fx
        class(pftc_reference),       intent(in)    :: ref
        type(pftc_planted_spec),     intent(in)    :: spec
        type(reference_agreement),   intent(out)   :: agree
        logical,                     intent(in)    :: l_first
        type(rnd_key) :: scope
        real(dp), allocatable :: row8(:), drawn8(:), sig8(:)
        real(sp), allocatable :: row4(:), drawn4(:), sig4(:)
        integer,  allocatable :: pool8(:), pool4(:), order(:), irefs(:)
        real(dp) :: temp8, dist8, dmin8, sref(2), l8, lbest, prior_w, prior_k, sigma_px, radius_disk, temp_s, u8(2)
        real(sp) :: temp4, dist4, dmin4, shift4(2), l4, centre(2), u4(2), xy4(2,1), loss_s(1), sdev_s(1)
        integer  :: nrots, kto, i, iref, irot4, irot8, k, projs_ns, ncand, nblk, s, k_screen, k_centre, ikind, imap, kband
        integer  :: irot_s(1), ibest
        nrots = ref%get_nrots()
        kto   = spec%kfromto(2)
        scope = rnd_scope_key(int(SCOPE_SEED, int64), RND_PROG_REFINE3D, RND_PASS_ALIGN, 1)
        call fx%calc%set_rnd_scope(scope)
        allocate(row8(nrots), row4(nrots), drawn8(fx%nrefs), drawn4(fx%nrefs), sig8(spec%kfromto(1):kto),&
            &sig4(spec%kfromto(1):kto), irefs(fx%nrefs))
        irefs = [(iref, iref=1,fx%nrefs)]
        ! the screen's maps as a dense pass sets them, at a prior ten Angstrom wide; their rows are made once
        sigma_px    = 10._dp / real(spec%smpd, dp)
        radius_disk = real(disk_radius_px(10., spec%smpd, spec%box), dp)
        call fx%calc%setup_shiftmaps(sigma_px, radius_disk, real(spec%trs, dp), prior_w, k_screen, k_centre)
        if( l_first )then
            if( k_centre > 0 ) call fx%calc%setup_shiftrows(SHIFTMAP_CENTRE)
            call fx%calc%setup_shiftrows(SHIFTMAP_JOINT_INPL_SCREEN)
            call fx%calc%setup_shiftrows(SHIFTMAP_WINDOW)
        endif
        projs_ns = max(1, spec%nspace / 3)
        do i = 1, fx%nptcls
            temp4 = fx%calc%ptcl_posterior_temp(i)
            temp8 = ref%temperature(i, kto, real(fx%p%prob_beta, dp))
            agree%max_temp = max(agree%max_temp, abs(temp8 - real(temp4, dp)) / temp8)
            ! the planted pose: the two forms of its shift, and the planted reference against the others there
            sref  = real(fx%true_shift(:,i), dp)
            u4    = shift_ref2ptcl(fx%true_shift(:,i), fx%calc%get_rot(fx%true_rot(i)))
            lbest = huge(lbest)
            ibest = 0
            do iref = 1, fx%nrefs
                l8 = ref%loss(iref, i, fx%true_rot(i), sref, [0._dp,0._dp], kto)
                if( l8 < lbest )then
                    lbest = l8
                    ibest = iref
                endif
            enddo
            if( ibest == fx%true_ref(i) ) agree%ntruth = agree%ntruth + 1
            agree%max_frame = max(agree%max_frame, abs(lbest - ref%loss(ibest, i, fx%true_rot(i), [0._dp,0._dp], real(u4, dp), kto)))
            do iref = 1, fx%nrefs
                agree%npairs = agree%npairs + 1
                ! rows, the reference unshifted and shifted
                call fx%calc%gen_euclid_dists(iref, i, [0.,0.], row4)
                call ref%row(iref, i, [0._dp,0._dp], [0._dp,0._dp], kto, row8)
                agree%max_row = max(agree%max_row, maxval(abs(row8 - real(row4, dp))) / maxval(row8))
                ! the keyed draw from the unshifted row
                call fx%calc%gen_posterior_val(iref, i, [0.,0.], temp4, dist4, irot4, dmin4)
                call ref%keyed_draw(scope, i, iref, row8, temp8, irot8, dist8, dmin8)
                drawn4(iref) = dist4
                drawn8(iref) = dist8
                if( irot4 /= irot8 )then
                    agree%nchanged = agree%nchanged + 1
                else
                    agree%max_draw = max(agree%max_draw, abs(dist8 - real(dist4, dp)) / max(1._dp, dist8))
                endif
                agree%max_draw = max(agree%max_draw, abs(dmin8 - real(dmin4, dp)) / max(1._dp, dmin8))
                shift4 = [1.3, -0.7] + 0.1 * real(iref)
                call fx%calc%gen_euclid_dists(iref, i, shift4, row4)
                call ref%row(iref, i, real(shift4, dp), [0._dp,0._dp], kto, row8)
                agree%max_row_sh = max(agree%max_row_sh, maxval(abs(row8 - real(row4, dp))) / maxval(row8))
                ! one loss and the residual at a shift and a rotation that moves with the pair
                irot8 = 1 + modulo(37 * iref + 11 * i, nrots)
                call fx%calc%gen_euclid_val_at(iref, i, shift4, irot8, l4)
                l8 = ref%loss(iref, i, irot8, real(shift4, dp), [0._dp,0._dp], kto)
                agree%max_loss = max(agree%max_loss, abs(l8 - real(l4, dp)) / max(1._dp, l8))
                call fx%calc%gen_sigma_contrib(iref, i, shift4, irot8, sig4)
                call ref%residual(iref, i, irot8, real(shift4, dp), sig8)
                do k = spec%kfromto(1), kto
                    agree%max_residual = max(agree%max_residual, abs(sig8(k) - real(sig4(k), dp)) / sig8(k))
                enddo
            enddo
            ! the pool: the host's rule on its drawn losses, the reference's on the same numbers
            order = minnloc(drawn4, fx%nrefs)
            ncand = min(fx%nrefs, max(2 * projs_ns, candidate_pool_size(drawn4(order), fx%nrefs, real(temp4, dp))))
            if( spec%nstates == 1 )then
                pool4 = order(1:ncand)
            else
                nblk = min(spec%nspace, (ncand + spec%nstates - 1) / spec%nstates)
                if( allocated(pool4) ) deallocate(pool4)
                allocate(pool4(nblk*spec%nstates))
                do s = 1, spec%nstates
                    pool4((s-1)*nblk+1:s*nblk) = minnloc(drawn4((s-1)*spec%nspace+1:s*spec%nspace), nblk) + (s - 1) * spec%nspace
                enddo
            endif
            call reference_pool(spec%nspace, spec%nstates, real(drawn4, dp), real(temp4, dp), projs_ns, pool8)
            if( size(pool8) /= size(pool4) )then
                agree%npool = agree%npool + 1
            else if( any(pool8 /= pool4) )then
                agree%npool = agree%npool + 1
            endif
            ! the screen's three kinds: the window, the disk under the prior, the centring disk about a centre
            do ikind = 1, 3
                centre  = 0.
                prior_k = 0._dp
                select case( ikind )
                    case( 1 )
                        imap  = SHIFTMAP_WINDOW
                        kband = k_screen
                    case( 2 )
                        imap    = SHIFTMAP_JOINT_INPL_SCREEN
                        kband   = k_screen
                        prior_k = prior_w
                    case default
                        if( k_centre < 1 ) cycle
                        imap    = SHIFTMAP_CENTRE
                        kband   = k_centre
                        prior_k = prior_w
                        centre  = [0.4, -0.3]
                end select
                temp_s = real(fx%p%prob_beta, dp) * real(posterior_temperature(fx%calc%wsqsum_ptcl_band(i, kband),&
                    &fx%calc%get_pftsz()), dp)
                if( ikind == 3 )then
                    call fx%calc%shiftrows_copies(imap, i, centre)
                else
                    call fx%calc%shiftrows_copies(imap, i)
                endif
                do iref = 1, fx%nrefs
                    call fx%calc%shiftrows_joint_inpl_screen(imap, i, 1, [iref], temp_s, prior_k,&
                        &temp_s / real(fx%p%prob_beta, dp), irot_s, xy4, loss_s, sdev_s)
                    u8 = real(shift_ref2ptcl(xy4(:,1), fx%calc%get_rot(irot_s(1))) + centre, dp)
                    l8 = ref%loss(iref, i, irot_s(1), [0._dp,0._dp], u8, kband)
                    agree%max_screen = max(agree%max_screen, abs(l8 - real(loss_s(1), dp)) / max(1._dp, l8))
                    agree%nscreened  = agree%nscreened + 1
                enddo
            enddo
        enddo
        deallocate(row8, row4, drawn8, drawn4, sig8, sig4, irefs)
    end subroutine compare

    ! the polar transform of a padded image by direct sums against the host's, the last shell apart: there a
    ! window passes the lattice's edge
    subroutine test_polarize()
        integer, parameter :: NPD = 64, PFTSZ = 40, KFROMTO(2) = [2, 16]
        type(image) :: img
        real,        allocatable :: rmat(:,:,:)
        real(dp),    allocatable :: img8(:,:)
        complex,     allocatable :: pft4(:,:)
        complex(dp), allocatable :: pft8(:,:)
        real(dp) :: num, den, num_last, den_last
        real     :: cx, cy, amp, r2
        integer  :: ix, iy, ib, k
        write(*,'(A)') 'test_polarize'
        call set_fixed_seed(SCOPE_SEED)
        allocate(rmat(NPD,NPD,1), img8(NPD,NPD), pft4(PFTSZ,KFROMTO(1):KFROMTO(2)), pft8(PFTSZ,KFROMTO(1):KFROMTO(2)))
        ! blobs about the centre under white noise, so that every shell holds signal
        rmat = 0.
        do ib = 1, 12
            cx  = real(NPD/2 + 1) + 16. * (ran3() - 0.5)
            cy  = real(NPD/2 + 1) + 16. * (ran3() - 0.5)
            amp = 0.5 + ran3()
            do iy = 1, NPD
                do ix = 1, NPD
                    r2 = (real(ix) - cx)**2 + (real(iy) - cy)**2
                    rmat(ix,iy,1) = rmat(ix,iy,1) + amp * exp(-r2 / 8.)
                enddo
            enddo
        enddo
        do iy = 1, NPD
            do ix = 1, NPD
                rmat(ix,iy,1) = rmat(ix,iy,1) + 0.2 * gasdev()
            enddo
        enddo
        img8 = real(rmat(:,:,1), dp)
        call img%new([NPD,NPD,1], 1.)
        call img%set_rmat(rmat, .false.)
        call img%fft()
        call img%memoize4polarize_oversamp([PFTSZ, KFROMTO(1), KFROMTO(2)])
        call img%polarize_oversamp([PFTSZ, KFROMTO(1), KFROMTO(2)], pft4)
        call reference_polarize(NPD, img8, PFTSZ, KFROMTO, pft8)
        num = 0._dp
        den = 0._dp
        do k = KFROMTO(1), KFROMTO(2) - 1
            num = num + sum(abs(pft8(:,k) - cmplx(pft4(:,k), kind=dp))**2)
            den = den + sum(abs(pft8(:,k))**2)
        enddo
        num_last = sum(abs(pft8(:,KFROMTO(2)) - cmplx(pft4(:,KFROMTO(2)), kind=dp))**2)
        den_last = sum(abs(pft8(:,KFROMTO(2)))**2)
        write(*,'(A,2(1X,ES9.2))') '    relative rms below the last shell, on it:', sqrt(num / den), sqrt(num_last / den_last)
        call assert_true(sqrt(num / den) <= POLAR_TOL, 'the polar transform below the last shell is the host''s within float32')
        call assert_true(sqrt(num_last / den_last) <= POLAR_TOL, 'the last shell is the host''s, its edge window included')
        call img%kill
        deallocate(rmat, img8, pft4, pft8)
    end subroutine test_polarize

    ! one observation inserted at a general rotation under point group pgrp, by direct sums against the host's
    ! accumulators on the rows a half lattice keeps
    subroutine test_insert( pgrp )
        character(len=*), intent(in) :: pgrp
        integer,              parameter   :: BOX = 16, NPD = 32
        class(reconstructor), allocatable :: rec
        type(sym)       :: se
        type(ctfparams) :: ctfparms(1)
        complex,     allocatable :: y(:,:,:), b4(:,:,:)
        real,        allocatable :: d4(:,:,:)
        complex(dp), allocatable :: bvals(:,:), b8(:,:,:)
        real(dp),    allocatable :: dvals(:,:), d8(:,:,:), symmats(:,:,:)
        real     :: rotmats(3,3,1), shifts(2,1), smat(3,3)
        real(dp) :: bnum, bden, dnum, dden
        integer  :: lims2(2,2), r, h, k, g, nsym, hh, hr
        write(*,'(A)') 'test_insert: '//pgrp
        call set_fixed_seed(SCOPE_SEED)
        allocate(rec)
        call rec%new(BOX, 1., fft_nthreads=1)
        call se%new(pgrp)
        call rec%set_sym(se)
        lims2 = rec%get_lims2()
        r     = lims2(1,2)
        allocate(y(lims2(1,1):lims2(1,2),lims2(2,1):lims2(2,2),1), bvals(-r:r,-r:r), dvals(-r:r,-r:r))
        ! a real image's transform on the disk: y(-h,-k) is the conjugate of y(h,k)
        y = cmplx(0., 0.)
        do h = -r, r
            do k = -r, r
                if( h * h + k * k > r * r ) cycle
                if( h > 0 .or. (h == 0 .and. k > 0) )then
                    y(h,k,1)   = cmplx(gasdev(), gasdev())
                    y(-h,-k,1) = conjg(y(h,k,1))
                else if( h == 0 .and. k == 0 )then
                    y(h,k,1) = cmplx(gasdev(), 0.)
                endif
            enddo
        enddo
        rotmats(:,:,1)      = euler2m([33.3, 71.7, 123.4])
        shifts              = 0.
        ctfparms(1)%ctfflag = CTFFLAG_NO
        ctfparms(1)%smpd    = 1.
        call rec%set_particles(rotmats, ctfparms, shifts, .false.)
        call rec%begin_accum
        call rec%accumulate_batch(y, 1, 1)
        call rec%get_raw_accum(b4, d4)
        nsym = se%get_nsym()
        allocate(symmats(3,3,nsym), b8(-NPD/2:NPD/2-1,-NPD/2:NPD/2-1,-NPD/2:NPD/2-1),&
            &d8(-NPD/2:NPD/2-1,-NPD/2:NPD/2-1,-NPD/2:NPD/2-1))
        do g = 1, nsym
            call se%get_sym_rmat(g, smat)
            symmats(:,:,g) = real(smat, dp)
        enddo
        bvals = cmplx(y(-r:r,-r:r,1), kind=dp)
        dvals = 0._dp
        do h = -r, r
            do k = -r, r
                if( h * h + k * k <= r * r ) dvals(h,k) = 1._dp
            enddo
        enddo
        b8 = cmplx(0._dp, 0._dp, kind=dp)
        d8 = 0._dp
        call reference_insert(NPD, r, real(rotmats(:,:,1), dp), nsym, symmats, bvals, dvals, b8, d8)
        ! the rows the fold reads: h from 0 to the last, and the lowest, where the host keeps the highest's mate
        bnum = 0._dp
        bden = 0._dp
        dnum = 0._dp
        dden = 0._dp
        do hr = 0, NPD / 2
            hh = hr
            if( hr == NPD / 2 ) hh = -NPD / 2
            bnum = bnum + sum(abs(b8(hh,:,:) - cmplx(b4(hh,:,:), kind=dp))**2)
            bden = bden + sum(abs(b8(hh,:,:))**2)
            dnum = dnum + sum((d8(hh,:,:) - real(d4(hh,:,:), dp))**2)
            dden = dden + sum(d8(hh,:,:)**2)
        enddo
        write(*,'(A,2(1X,ES9.2))') '    relative rms of the sums, of the weights:', sqrt(bnum / bden), sqrt(dnum / dden)
        call assert_true(sqrt(bnum / bden) <= INSERT_SUMS_TOL, 'the inserted sums are the host''s within float32; '//pgrp)
        call assert_true(sqrt(dnum / dden) <= INSERT_WEIGHTS_TOL, 'the inserted weights are the host''s within float32; '//pgrp)
        call rec%kill
        call se%kill
        deallocate(rec, y, b4, d4, bvals, dvals, b8, d8, symmats)
    end subroutine test_insert

end module simple_test_pftc_ref_fixture_tester
