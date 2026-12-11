!@descr: unit tests of the continuous view refinement on polar sections, a submodule of simple_polarft_cont_calc: T1, T2 and T4 of polar_continuous_view.md
! The 4-blob phantom of simple_pftc_inplane_tester, unmasked (its transform is analytic only without the mask). T1/T2:
! the B-spline section and its normal derivative at the 20 directions of the nspace=20 spiral against the analytic
! transform, per shell, within twice the KB bank's frozen errors. T4: the five-variable
! gradient against central differences, the Gauss-Newton matrix against the central-difference Hessian at zero residual,
! each with a negative control; thread consistency of the per-thread cache; ns per section, B-spline against KB.
submodule (simple_polarft_cont_calc) simple_polarft_cont_calc_tester
use simple_core_module_api,         only: DTWOPI, DPI, OSMPL_PAD_FAC, del_file
use simple_string,                  only: string
use simple_cmdline,                 only: cmdline
use simple_parameters,              only: parameters
use simple_builder,                 only: builder
use simple_image,                   only: image
use simple_matcher_smpl_and_lplims, only: set_bp_range3D
use simple_polarft_calc,            only: vol_pad2ref_pfts_opt
use simple_ori_utils,               only: euler2m
use simple_test_polar_fixture,      only: shift_args, rotate_half_ring
use simple_test_utils
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
!$ use omp_lib,                    only: omp_set_num_threads, omp_get_num_threads
implicit none

! the phantom of simple_pftc_inplane_tester: box 64 at 1.3 A, four Gaussian blobs
integer,          parameter :: BOX          = 64
real,             parameter :: SMPD         = 1.3
real,             parameter :: MSKDIAM      = 60.
real,             parameter :: TRS          = 5.
real,             parameter :: LP_LOW       = 8.
real,             parameter :: LP_FULL      = 2.7
character(len=*), parameter :: PHANTOM_FILE = 'polarft_cont_phantom.mrc'
integer,          parameter :: NBLOBS       = 4
real,             parameter :: CTRS(3,NBLOBS) = reshape([&
    &-9.0, -5.0,  3.0, &
    & 7.0,  8.0, -5.0, &
    & 0.0,-10.0, -8.0, &
    & 5.0, -3.0, 10.0], [3,NBLOBS])
real,             parameter :: SIGMAS(NBLOBS) = [3.5, 4.0, 3.0, 3.8]
real,             parameter :: AMPS(NBLOBS)   = [1.0, 0.8, 0.6, 0.5]
! T1/T2 (frozen): the 20 directions of the nspace=20 spiral, the judged
! shells 2-17, and the KB bank's per-shell relative RMS errors of the section and of its normal derivative; floor 2x KB
integer,          parameter :: NSPACE_T12     = 20
integer,          parameter :: KJUDGE(2)      = [2, 17]
real(dp),         parameter :: KB_SECT_ERR(2:17) = [5.0326d-02, 6.7328d-02, 5.4585d-02, 4.9003d-02, 5.2065d-02, &
    &5.5024d-02, 5.7793d-02, 5.5900d-02, 5.4462d-02, 5.9976d-02, 6.4599d-02, 6.2582d-02, 6.3757d-02, 6.9081d-02, &
    &7.3676d-02, 7.9389d-02]
real(dp),         parameter :: KB_DNV_ERR(2:17)  = [1.2680d-01, 9.8836d-02, 9.3614d-02, 9.8526d-02, 9.7769d-02, &
    &1.0279d-01, 1.0630d-01, 9.7726d-02, 1.0088d-01, 1.1254d-01, 1.0753d-01, 1.0549d-01, 1.0019d-01, 1.0729d-01, &
    &1.1706d-01, 1.1582d-01]
real(dp),         parameter :: FLOOR_FACTOR      = 2.d0
! Baseline reproduction includes one single-precision epsilon of the strongest judged shell's RMS.
real(dp),         parameter :: KB_REPRO_RTOL     = 1.d-3
real(dp),         parameter :: KB_REPRO_ATOL     = real(epsilon(1.0_sp), dp)
! the central-difference constants of simple_pftc_inplane_tester (T4 names them)
real(dp),         parameter :: FD_STEP           = 1.d-3
real(dp),         parameter :: GRAD_FD_RTOL      = 1.d-2
real(dp),         parameter :: GRAD_FD_AFLOOR    = 3.d-3
real(dp),         parameter :: PROBE_SHIFTS(2,3) = reshape([0.d0,0.d0, 1.7d0,-2.3d0, -0.6d0,0.4d0], [2,3])
real(dp),         parameter :: PROBE_ROTOFFS(4)  = [0.37d0, -1.42d0, 0.5d0, 1.93d0]
! T4's truth pose: the drawn reference, the tilts (rad), a grid rotation index and a shift (px); the probes' tilt offset
real,             parameter :: REF_EULER(3)      = [47., 63., 0.]
real(dp),         parameter :: TRUTH_TILT(2)     = [0.06d0, -0.04d0]
integer,          parameter :: TRUTH_IROT        = 11
real(dp),         parameter :: TRUTH_SH(2)       = [1.4d0, -0.6d0]
real(dp),         parameter :: PROBE_DTILT(2)    = [0.025d0, -0.03d0]
! the particle is the model at the truth: the loss there is zero up to single-precision rounding
real(dp),         parameter :: ZERO_RESIDUAL_TOL = 1.d-5

! the pftc keeps a reference to the sigma2 array it is given: module lifetime
real(sp), allocatable, target :: sigma2_fixture(:,:)

contains

    module subroutine run_all_polarft_cont_calc_tests()
        write(*,'(A)') '**** running all polar continuous view tests ****'
        call write_phantom()
        call test_section_accuracy()
        call test_view_gradient_and_curvature(.false.)
        call test_view_gradient_and_curvature(.true.)
        call test_threads()
        call test_fractional_view_seed()
        call test_view_pipeline(1, 'geom', 'lm')
        call test_view_pipeline(3, 'geom', 'lbfgsb')
        call test_view_pipeline(3, 'state', 'lm')
        call del_file(PHANTOM_FILE)
    end subroutine run_all_polarft_cont_calc_tests

    module subroutine run_view_fill_tests()
        call write_phantom()
        call test_view_pipeline(3, 'state', 'lm')
        call test_view_pipeline(3, 'state', 'lbfgsb')
        call test_view_pipeline(3, 'geom', 'lm')
        call test_view_pipeline(3, 'geom', 'lbfgsb')
        call del_file(PHANTOM_FILE)
    end subroutine run_view_fill_tests

    ! ---- fixture ---------------------------------------------------------------

    subroutine write_phantom()
        real, allocatable :: rmat(:,:,:)
        type(image) :: vol
        real        :: ctr, dx, dy, dz
        integer     :: ib, i, j, k
        allocate(rmat(BOX,BOX,BOX), source=0.)
        ctr = real(BOX)/2. + 1.
        do k = 1, BOX
            do j = 1, BOX
                do i = 1, BOX
                    do ib = 1, NBLOBS
                        dx = real(i) - ctr - CTRS(1,ib); dy = real(j) - ctr - CTRS(2,ib); dz = real(k) - ctr - CTRS(3,ib)
                        rmat(i,j,k) = rmat(i,j,k) + AMPS(ib) * exp(-(dx*dx + dy*dy + dz*dz) / (2. * SIGMAS(ib)**2))
                    enddo
                enddo
            enddo
        enddo
        call vol%new([BOX,BOX,BOX], SMPD)
        call vol%set_rmat(rmat, .false.)
        call vol%write(string(PHANTOM_FILE), del_if_exists=.true.)
        call vol%kill()
    end subroutine write_phantom

    !> the unmasked phantom as the KB bank of nspace spiral directions (even half) and as the B-spline references of one
    !! state (both halves), the polar grid of lp, one particle slot (odd: of the odd half, its sigma2 rising), unit sigma2
    subroutine build_fixture( b, p, pcont, lp, nspace, nthr, odd, nptcls, nstates )
        class(builder),    target,   intent(inout) :: b
        class(parameters), target,   intent(inout) :: p
        class(polarft_cont_calc),    intent(inout) :: pcont
        real,                        intent(in)    :: lp
        integer,                     intent(in)    :: nspace
        integer,           optional, intent(in)    :: nthr
        logical,           optional, intent(in)    :: odd
        integer,           optional, intent(in)    :: nptcls, nstates
        class(cmdline), allocatable :: cline
        real,           allocatable :: rmat(:,:,:)
        logical :: l_odd
        integer :: k, np, state
        allocate(cline)
        np = 1
        if( present(nptcls) ) np = nptcls
        l_odd = .false.
        if( present(odd) ) l_odd = odd
        call cline%set('vol1',      PHANTOM_FILE)
        call cline%set('mskdiam',   MSKDIAM)
        call cline%set('smpd',      SMPD)
        call cline%set('lp',        lp)
        call cline%set('trs',       TRS)
        call cline%set('nptcls',    np)
        call cline%set('nspace',    nspace)
        call cline%set('ctf',       'no')
        call cline%set('objfun',    'euclid')
        call cline%set('mirr_proj', 'no')
        if( present(nthr) ) call cline%set('nthr', nthr)
        call cline%check
        call b%init_params_and_build_strategy3D_tbox(cline, p)
        call set_bp_range3D(p, b, cline)
        if( present(nstates) ) p%nstates = nstates
        call b%pftc%new(p, p%nspace*p%nstates, [1,np], p%kfromto)
        call b%vol%read(p%vols(1))
        call b%vol_pad%new([p%box_croppd, p%box_croppd, p%box_croppd], p%smpd_crop, wthreads=.false.)
        call b%vol%pad_fft(b%vol_pad)
        call b%vol_pad%expand_cmat()
        do state = 1,p%nstates
            call vol_pad2ref_pfts_opt(b%pftc, b%vol_pad, b%eulspace, state, iseven=.true.)
            if( p%nstates > 1 ) call vol_pad2ref_pfts_opt(b%pftc, b%vol_pad, b%eulspace, state, iseven=.false.)
        enddo
        do k = 1,np
            call b%pftc%set_eo(k, .not. l_odd)
            if( p%nstates > 1 ) call b%pftc%set_eo(k, mod(k,2) == 0)
        enddo
        call b%pftc%memoize_refs
        rmat = b%vol%get_rmat()
        call b%cftc%new(p%nstates, p%box, 1)
        call b%cftc%set_ref(1, .true.,  rmat)
        call b%cftc%set_ref(1, .false., rmat)
        if( p%nstates > 1 )then
            ! The bank is identical across states. Only the continuous half-map can recover the label:
            ! state 1 for even particles, the last state for odd particles. Middle states are empty.
            call b%cftc%set_ref(1, .false., -rmat)
            call b%cftc%set_ref(p%nstates, .true., -rmat)
            call b%cftc%set_ref(p%nstates, .false., rmat)
        endif
        if( allocated(sigma2_fixture) ) deallocate(sigma2_fixture)
        allocate(sigma2_fixture(p%kfromto(1):p%kfromto(2),2), source=1.0_sp)
        ! the odd half's spectrum rises over the shells: the half's column and the shell weights are exercised
        if( l_odd ) sigma2_fixture(:,2) = [(1.0_sp + 0.05_sp*real(k - p%kfromto(1)), k = p%kfromto(1), p%kfromto(2))]
        call b%pftc%assign_sigma2_noise(sigma2_fixture)
        call pcont%new(b%pftc, b%cftc)
        call cline%kill
    end subroutine build_fixture

    subroutine kill_fixture( b, pcont )
        class(builder),           intent(inout) :: b
        class(polarft_cont_calc), intent(inout) :: pcont
        call pcont%kill
        call b%cftc%kill
        call b%vol_pad%kill_expanded
        call b%vol_pad%kill
        call b%kill_strategy3D_tbox
        call b%kill_general_tbox
        if( allocated(sigma2_fixture) ) deallocate(sigma2_fixture)
    end subroutine kill_fixture

    !> the analytic transform of the phantom and its derivative along n at q (native lattice; phase origin at the box
    !! centre, the scale N^-3 of a polar reference section)
    subroutine analytic( q, n, fa, fan )
        real(dp),    intent(in)  :: q(3), n(3)
        complex(dp), intent(out) :: fa, fan
        complex(dp) :: fb
        real(dp)    :: sig2, g, ph
        integer     :: ib
        fa  = (0.d0,0.d0)
        fan = (0.d0,0.d0)
        do ib = 1, NBLOBS
            sig2 = real(SIGMAS(ib),dp)**2
            g    = real(AMPS(ib),dp) * (DTWOPI*sig2)**1.5d0 * exp(-2.d0*DPI**2*sig2*sum(q*q)/real(BOX,dp)**2)
            ph   = -DTWOPI * sum(q*real(CTRS(:,ib),dp)) / real(BOX,dp)
            fb   = g * cmplx(cos(ph), sin(ph), kind=dp) / real(BOX,dp)**3
            fa   = fa  + fb
            fan  = fan + fb * cmplx(-4.d0*DPI**2*sig2*sum(q*n)/real(BOX,dp)**2, &
                &-DTWOPI*sum(real(CTRS(:,ib),dp)*n)/real(BOX,dp), kind=dp)
        enddo
    end subroutine analytic

    ! ---- T1, T2: the section and its normal derivative against the analytic transform ----------------------------

    subroutine test_section_accuracy()
        class(builder),    allocatable, target :: b
        class(parameters), allocatable, target :: p
        complex(sp),       allocatable         :: sect(:,:), dnv(:,:), bank(:,:)
        real(sp),          allocatable         :: hc(:,:), kc(:,:)
        real(dp),          allocatable         :: nb(:), nk(:), nn(:), den(:), denn(:)
        integer,           parameter           :: NREP = 10
        type(polarft_cont_calc) :: pcont
        complex(dp)             :: fa, fan
        real(dp)                :: frame(3,3), q(3), n(3), err_b, err_k, err_n, repro_tol, t_bspline, t_kb
        integer                 :: pftsz, kfromto(2), iproj, k, irot, rep
        integer(int64)          :: c0, c1, crate
        logical                 :: ok1, ok2, okr, ok_control
        write(*,'(A)') 'test_section_accuracy (T1, T2)'
        allocate(b, p)
        call build_fixture(b, p, pcont, LP_FULL, NSPACE_T12)
        pftsz   = b%pftc%get_pftsz()
        kfromto = b%pftc%get_kfromto()
        call assert_true(kfromto(1) <= KJUDGE(1) .and. kfromto(2) >= KJUDGE(2), 'the band holds the judged shells 2-17')
        allocate(sect(pftsz,kfromto(1):kfromto(2)), dnv(pftsz,kfromto(1):kfromto(2)), bank(pftsz,kfromto(1):kfromto(2)), &
            &hc(kfromto(1):kfromto(2),pftsz), kc(kfromto(1):kfromto(2),pftsz))
        allocate(nb(kfromto(1):kfromto(2)), nk(kfromto(1):kfromto(2)), nn(kfromto(1):kfromto(2)), &
            &den(kfromto(1):kfromto(2)), denn(kfromto(1):kfromto(2)), source=0.d0)
        call b%pftc%get_polar_coords(1, hc)
        call b%pftc%get_polar_coords(2, kc)
        do iproj = 1, NSPACE_T12
            frame = real(b%eulspace%get_mat(iproj), dp)
            n     = frame(3,:)
            call pcont%section(1, .true., frame, sect, dnv)
            call b%pftc%get_ref_pft(iproj, .true., bank)
            do k = kfromto(1), kfromto(2)
                do irot = 1, pftsz
                    q = real(hc(k,irot),dp)*frame(1,:) + real(kc(k,irot),dp)*frame(2,:)
                    call analytic(q, n, fa, fan)
                    nb(k)   = nb(k)   + abs(cmplx(sect(irot,k),kind=dp) - fa)**2
                    nk(k)   = nk(k)   + abs(cmplx(bank(irot,k),kind=dp) - fa)**2
                    nn(k)   = nn(k)   + abs(cmplx(dnv(irot,k), kind=dp) - fan)**2
                    den(k)  = den(k)  + abs(fa)**2
                    denn(k) = denn(k) + abs(fan)**2
                enddo
            enddo
        enddo
        ok1 = .true.; ok2 = .true.; okr = .true.; ok_control = .true.
        write(*,'(A)') '  shell  KB section  B-spline section  T1 floor   KB dV/dn  B-spline dV/dn  T2 floor  KB repro tol'
        do k = KJUDGE(1), KJUDGE(2)
            err_b = sqrt(nb(k)/den(k))
            err_k = sqrt(nk(k)/den(k))
            err_n = sqrt(nn(k)/denn(k))
            ! Relative errors amplify absolute FFT roundoff on weak shells; retain the frozen T1 ceiling.
            repro_tol = min((FLOOR_FACTOR - 1.d0)*KB_SECT_ERR(k), &
                &KB_REPRO_RTOL*KB_SECT_ERR(k) + KB_REPRO_ATOL*sqrt(den(KJUDGE(1))/den(k)))
            write(*,'(I7,7ES13.4)') k, err_k, err_b, FLOOR_FACTOR*KB_SECT_ERR(k), KB_DNV_ERR(k), err_n, &
                &FLOOR_FACTOR*KB_DNV_ERR(k), repro_tol
            okr = okr .and. abs(err_k - KB_SECT_ERR(k)) <= repro_tol
            ! A zeroed bank has relative RMS error one against the analytic transform.
            ok_control = ok_control .and. abs(1.d0 - KB_SECT_ERR(k)) > repro_tol
            ok1 = ok1 .and. err_b <= FLOOR_FACTOR*KB_SECT_ERR(k)
            ok2 = ok2 .and. err_n <= FLOOR_FACTOR*KB_DNV_ERR(k)
        enddo
        call assert_true(okr, 'T1 setting: the KB bank reproduces the frozen errors within single-precision roundoff')
        call assert_true(ok_control, 'T1 setting: a zeroed KB bank fails reproduction at every judged shell')
        call assert_true(ok1, 'T1: the B-spline section is within twice the KB error at every judged shell')
        call assert_true(ok2, 'T2: the B-spline dV/dn is within twice the KB error at every judged shell')
        ! cost per section: the B-spline section with its normal derivative against the KB bank (fproject over the spiral)
        call system_clock(c0, crate)
        do rep = 1, NREP
            do iproj = 1, NSPACE_T12
                frame = real(b%eulspace%get_mat(iproj), dp)
                call pcont%section(1, .true., frame, sect, dnv)
            enddo
        enddo
        call system_clock(c1)
        t_bspline = real(c1 - c0, dp)/real(crate, dp)/real(NREP*NSPACE_T12, dp)
        call system_clock(c0)
        do rep = 1, NREP
            call vol_pad2ref_pfts_opt(b%pftc, b%vol_pad, b%eulspace, 1, iseven=.true.)
        enddo
        call system_clock(c1)
        t_kb = real(c1 - c0, dp)/real(crate, dp)/real(NREP*NSPACE_T12, dp)
        write(*,'(A,I0,A,I0,A,F10.0,A,F10.0,A)') '  ns per section (', pftsz, ' x ', kfromto(2)-kfromto(1)+1, &
            &' samples): B-spline with dV/dn ', 1.d9*t_bspline, ', KB bank ', 1.d9*t_kb, ' (the team in use)'
        call kill_fixture(b, pcont)
        deallocate(b, p)
    end subroutine test_section_accuracy

    ! ---- T4: the five-variable gradient and Gauss-Newton matrix ----------------------------------------------------

    !> the particle is the model at the truth: the B-spline section at the truth tilts, shifted, rotated by a grid index
    subroutine set_truth_particle( b, pcont, rref )
        class(builder),           intent(inout) :: b
        class(polarft_cont_calc), intent(inout) :: pcont
        real(dp),                 intent(in)    :: rref(3,3)
        complex(sp), allocatable :: sect(:,:), dnv(:,:), rot(:,:), pft(:,:)
        real(dp),    allocatable :: ax(:,:), ay(:,:)
        integer :: pftsz, kfromto(2), pdim(3), iptcl
        pftsz   = b%pftc%get_pftsz()
        kfromto = b%pftc%get_kfromto()
        pdim    = b%pftc%get_pdim_interp()
        allocate(sect(pftsz,kfromto(1):kfromto(2)), dnv(pftsz,kfromto(1):kfromto(2)), rot(pftsz,kfromto(1):kfromto(2)), &
            &ax(pftsz,kfromto(1):kfromto(2)), ay(pftsz,kfromto(1):kfromto(2)), pft(pdim(1),pdim(2):pdim(3)))
        call pcont%section(1, .true., pcont%view_frame(rref, TRUTH_TILT), sect, dnv)
        call shift_args(pftsz, kfromto, BOX, ax, ay)
        sect = sect * cmplx(cos(ax*TRUTH_SH(1) + ay*TRUTH_SH(2)), sin(ax*TRUTH_SH(1) + ay*TRUTH_SH(2)), kind=sp)
        call rotate_half_ring(pftsz, kfromto(2)-kfromto(1)+1, sect, TRUTH_IROT, rot)
        pft = cmplx(0.,0.,kind=sp)
        pft(:,kfromto(1):kfromto(2)) = rot
        do iptcl = 1,b%pftc%get_nptcls()
            call b%pftc%set_ptcl_pft(iptcl, pft)
        enddo
        call b%pftc%memoize_ptcls
        do iptcl = 1,b%pftc%get_nptcls()
            call b%pftc%memoize_sqsum_ptcl(iptcl)
        enddo
    end subroutine set_truth_particle

    !> central differences of f in every variable at x: the largest error and the check's tolerance
    subroutine fd_gradient( pcont, x, g, max_error, tol )
        class(polarft_cont_calc), intent(inout) :: pcont
        real(dp),                 intent(in)    :: x(5), g(5)
        real(dp),                 intent(out)   :: max_error, tol
        real(dp) :: xp(5), fp, fm, gtmp(5)
        integer  :: d
        max_error = 0.d0
        do d = 1, 5
            xp = x; xp(d) = xp(d) + FD_STEP
            call pcont%eval(1, xp, fp, gtmp)
            xp = x; xp(d) = xp(d) - FD_STEP
            call pcont%eval(1, xp, fm, gtmp)
            max_error = max(max_error, abs((fp - fm)/(2.d0*FD_STEP) - g(d)))
        enddo
        tol = max(GRAD_FD_RTOL*maxval(abs(g)), GRAD_FD_AFLOOR)
    end subroutine fd_gradient

    !> the central-difference Hessian of the analytic gradient at x
    subroutine fd_hessian( pcont, x, h )
        class(polarft_cont_calc), intent(inout) :: pcont
        real(dp),                 intent(in)    :: x(5)
        real(dp),                 intent(out)   :: h(5,5)
        real(dp) :: xp(5), f, gp(5), gm(5)
        integer  :: d
        do d = 1, 5
            xp = x; xp(d) = xp(d) + FD_STEP
            call pcont%eval(1, xp, f, gp)
            xp = x; xp(d) = xp(d) - FD_STEP
            call pcont%eval(1, xp, f, gm)
            h(:,d) = (gp - gm)/(2.d0*FD_STEP)
        enddo
    end subroutine fd_hessian

    subroutine test_view_gradient_and_curvature( l_odd )
        use simple_linalg, only: cholesky
        logical, intent(in) :: l_odd
        class(builder),    allocatable, target :: b
        class(parameters), allocatable, target :: p
        type(polarft_cont_calc) :: pcont
        real(dp)                :: rref(3,3), xt(5), x(5), f, g(5), gflip(5), c(5,5), h(5,5), cbad(5,5), l(5,5), eye(5,5)
        real(dp)                :: err, tol, worst, err_flip, err_c, err_bad, err_blk, flip_ratio
        integer                 :: ishift, ioff, i
        integer(int64)          :: nsolves, nsections, nevals
        logical                 :: all_ok, any_flip_fail, finite, ok
        write(*,'(A,L1)') 'test_view_gradient_and_curvature (T4), odd half with rising sigma2: ', l_odd
        allocate(b, p)
        call build_fixture(b, p, pcont, LP_LOW, 2, odd=l_odd)
        rref = real(euler2m(REF_EULER), dp)
        call set_truth_particle(b, pcont, rref)
        call pcont%set_view_ref(1, .not. l_odd, rref)
        xt = [TRUTH_SH(1), TRUTH_SH(2), real(TRUTH_IROT,dp), TRUTH_TILT(1), TRUTH_TILT(2)]
        call pcont%eval(1, xt, f, g)
        write(*,'(A,ES11.3,A,5ES11.3)') '  at the truth: loss ', f, ', gradient ', g
        call assert_true(abs(f) <= ZERO_RESIDUAL_TOL, 'T4: the particle is the model at the truth (zero residual)')
        ! the gradient at the twelve probe poses, tilts off the truth
        all_ok        = .true.
        any_flip_fail = .false.
        finite        = .true.
        worst         = 0.d0
        flip_ratio    = 0.d0
        do ishift = 1, size(PROBE_SHIFTS, 2)
            do ioff = 1, size(PROBE_ROTOFFS)
                x = [PROBE_SHIFTS(1,ishift), PROBE_SHIFTS(2,ishift), real(TRUTH_IROT,dp) + PROBE_ROTOFFS(ioff), &
                    &TRUTH_TILT(1) + PROBE_DTILT(1), TRUTH_TILT(2) + PROBE_DTILT(2)]
                call pcont%eval(1, x, f, g)
                finite = finite .and. ieee_is_finite(f) .and. all(ieee_is_finite(g))
                call fd_gradient(pcont, x, g, err, tol)
                all_ok = all_ok .and. err <= tol
                worst  = max(worst, err)
                ! negative control: dV/dn with its sign flipped negates both view components
                gflip      = g
                gflip(4:5) = -g(4:5)
                call fd_gradient(pcont, x, gflip, err_flip, tol)
                any_flip_fail = any_flip_fail .or. err_flip > tol
                flip_ratio    = max(flip_ratio, err_flip/tol)
            enddo
        enddo
        write(*,'(A,ES10.3,A,F8.1)') '  worst FD gradient error over the 12 probes: ', worst, &
            &'; sign-flipped dV/dn, largest error over tolerance ', flip_ratio
        call assert_true(finite, 'T4: the cost is finite at every probe')
        call assert_true(all_ok, 'T4: the analytic gradient matches central differences at 12 probe poses')
        call assert_true(any_flip_fail, 'T4 negative control: a sign-flipped dV/dn fails the gradient check')
        ! the Gauss-Newton matrix at zero residual is the central-difference Hessian of the analytic gradient
        call pcont%eval(1, xt, f, g, c)
        call fd_hessian(pcont, xt, h)
        err_c = maxval(abs(c - h))/maxval(abs(h))
        err_blk = maxval(abs(c(4:5,:) - h(4:5,:)))/maxval(abs(h(4:5,:)))
        write(*,'(A,ES10.3,A,ES10.3)') '  Gauss-Newton against the Hessian: max relative difference ', err_c, &
            &', view rows ', err_blk
        do i = 1, 5
            write(*,'(A,5ES11.3,A,5ES11.3)') '   C ', c(i,:), ' | H ', h(i,:)
        enddo
        call assert_true(err_c <= GRAD_FD_RTOL .and. err_blk <= GRAD_FD_RTOL, &
            &'T4: the Gauss-Newton matrix is the central-difference Hessian at zero residual')
        eye = 0.d0
        do i = 1, 5
            eye(i,i) = 1.d0
        enddo
        call cholesky(c + 1.d-12*maxval(abs(c))*eye, l, 5, ok)
        call assert_true(ok .and. all(c == transpose(c)), 'T4: the Gauss-Newton matrix is symmetric positive semi-definite')
        ! negative control: the view-shift coupling with its sign flipped fails the Hessian check
        cbad        = c
        cbad(4:5,1:3) = -c(4:5,1:3)
        cbad(1:3,4:5) = -c(1:3,4:5)
        err_bad = maxval(abs(cbad(4:5,:) - h(4:5,:)))/maxval(abs(h(4:5,:)))
        write(*,'(A,ES10.3)') '  flipped view coupling against the Hessian: view rows ', err_bad
        call assert_true(err_bad > GRAD_FD_RTOL, 'T4 negative control: a flipped view coupling fails the Hessian check')
        call pcont%get_counts(nsolves, nsections, nevals)
        write(*,'(A,I0)') '  sections cut: ', nsections
        call kill_fixture(b, pcont)
        deallocate(b, p)
    end subroutine test_view_gradient_and_curvature

    !> The geometry optimizer starts at the exact fractional seed and returns shifts in that pose's particle frame.
    subroutine test_fractional_view_seed()
        use simple_pftc_shsrch_grad, only: pftc_shsrch_grad
        use simple_polarft_calc,     only: shift_ptcl2ref, shift_ref2ptcl
        class(builder),    allocatable, target :: b
        class(parameters), allocatable, target :: p
        character(len=6),  parameter           :: SOLVERS(2) = ['lm    ','lbfgsb']
        type(polarft_cont_calc) :: pcont
        type(pftc_shsrch_grad)  :: opt
        real                    :: lims(5,2), cxy(3), coord, angle, xy(2)
        real(dp)                :: rref(3,3), xs(5), xr(5), f, g(5), initial, refined_coord
        integer                 :: irot, isolver
        logical                 :: valid, improved
        allocate(b,p)
        call build_fixture(b,p,pcont,LP_LOW,2)
        allocate(b%pcont)
        call b%pcont%new(b%pftc,b%cftc)
        rref = real(euler2m(REF_EULER),dp)
        call set_truth_particle(b,b%pcont,rref)
        coord = real(TRUTH_IROT) + 0.37
        angle = (coord-1.) * b%pftc%get_dang()
        xy = shift_ptcl2ref([1.2,-0.7],angle)
        xs = [real(xy,dp),real(coord,dp),0.d0,0.d0]
        lims(1:2,1) = -TRS
        lims(1:2,2) = TRS
        lims(3,:) = [coord-2.,coord+2.]
        lims(4:5,1) = -0.2
        lims(4:5,2) = 0.2
        do isolver = 1,2
            call b%pcont%set_view_ref(1,.true.,rref)
            call b%pcont%eval(1,xs,f,g)
            call opt%new_joint_view(b,lims,20,trim(SOLVERS(isolver)))
            call opt%set_indices(1,1)
            cxy = opt%minimize_joint(irot,xy,sh_rot=.true.,rotind_frac=refined_coord, &
                &evaluation_valid=valid,improved=improved,initial_cost_out=initial, &
                &irot_in=nint(coord),xsol=xr,rotind_seed=coord)
            call assert_true(abs(initial-f) < 1.d-5,'geometry solver evaluates the exact fractional seed, not its rounded cell')
            call assert_true(valid,'fractional geometric seed yields a valid evaluated pose')
            call assert_true(abs(refined_coord-real(coord,dp)) <= 2.d0,'geometry solver never rescans all in-plane angles')
            if( valid )then
                call b%pcont%eval(1,xr,f,g)
                call assert_real(real(exp(-f)),cxy(1),1.e-4,'fractional view score is its returned B-spline point')
                angle = real((xr(3)-1.d0)*real(b%pftc%get_dang(),dp))
                call assert_true(norm2(cxy(2:3)-shift_ref2ptcl(real(xr(1:2)),angle)) < 1.e-4, &
                    &'fractional view shift is converted at the returned angle')
            endif
            call opt%set_shift_prior(2.,1.)
            call b%pcont%eval(1,xs,f,g)
            cxy = opt%minimize_joint(irot,xy,sh_rot=.true.,rotind_frac=refined_coord, &
                &evaluation_valid=valid,initial_cost_out=initial,irot_in=nint(coord),xsol=xr,rotind_seed=coord)
            call assert_true(abs(initial-f-0.25d0*sum(xs(1:2)**2)) < 1.d-5, &
                &'nonzero view seeds use the same stored-shift prior across states')
            call b%pcont%eval(1,xr,f,g)
            call assert_real(real(exp(-f-0.25d0*sum(xr(1:2)**2))),cxy(1),1.e-4,'view score includes the same prior after solving')
            call opt%kill
        enddo
        call b%pcont%kill
        deallocate(b%pcont)
        call kill_fixture(b,pcont)
    end subroutine test_fractional_view_seed

    !> The production geometry pipeline: bounded solves, no bank scans, pose/section consistency and team/batch identity.
    subroutine test_view_pipeline( nstates, mode, solver )
        use simple_eul_prob_tab_neigh, only: eul_prob_tab_neigh
        use simple_strategy3D_prob,    only: strategy3D_prob
        use simple_strategy3D_srch,    only: strategy3D_spec, view_solve
        use simple_strategy3D_alloc,   only: prep_strategy3D, clean_strategy3D
        use simple_eul_prob_tab_utils, only: prob_insert_poses, prob_insert_cone, PROB_NEFF_NMIN
        integer,          intent(in) :: nstates
        character(len=*), intent(in) :: mode, solver
        integer,                   parameter           :: NS = 20, K = 3, NTEAM = 4
        class(builder),            allocatable, target :: b
        class(parameters),         allocatable, target :: p
        class(eul_prob_tab_neigh), allocatable, target :: tab
        class(strategy3D_prob),    allocatable         :: srch
        real,                      allocatable         :: serial(:,:), team(:,:), batched(:,:)
        integer,                   allocatable         :: pinds(:)
        complex(sp),               allocatable         :: zero_pft(:,:)
        type(prob_insert_poses),   target              :: extras
        type(strategy3D_spec)   :: spec
        type(polarft_cont_calc) :: pcont
        type(prob_insert_cone)  :: cone
        type(view_solve)        :: vs
        real                    :: euls(3), seed_pose(3)
        real(dp)                :: rref(3,3), f, g(5)
        integer                 :: np, i, saved_team, pdim(3)
        np = merge(12, 6, nstates > 1)
        allocate(serial(9,np), team(9,np), batched(9,np))
        allocate(b, p, tab, srch)
        saved_team = 1
        !$ saved_team = omp_get_max_threads()
        call build_fixture(b, p, pcont, LP_LOW, NS, nthr=NTEAM, nptcls=NP, nstates=nstates)
        allocate(b%pcont)
        call b%pcont%new(b%pftc, b%cftc)
        rref = real(b%eulspace%get_mat(NS/2),dp)
        call set_truth_particle(b, b%pcont, rref)
        p%refine = 'prob_neigh'
        p%prob_neigh_mode = mode
        p%cont_view = solver
        ! Unit noise on this small phantom gives T near 6e-5. Cool the draw to select the planted state.
        if( nstates > 1 ) p%prob_beta = 1.e7
        p%l_cont_view = .true.
        p%inpl_cont = 'yes'
        p%l_doshift = .true.
        p%l_shift_prior = .false.
        p%l_centring = .false.
        p%topk = K
        p%nspace_sub = NS
        p%athres_cont = 180.
        p%maxits_sh = 20
        if( .not. allocated(b%subspace_inds) ) allocate(b%subspace_inds(NS), b%subspace_full2sub_map(NS))
        b%subspace_inds = [(i,i=1,NS)]
        b%subspace_full2sub_map = b%subspace_inds
        pinds = [(i,i=1,NP)]
        seed_pose = b%eulspace%get_euler(NS/2)
        seed_pose(3) = modulo(360. - (real(TRUTH_IROT)-1.+0.37)*b%pftc%get_dang(),360.)
        call cone%new([(8.,i=1,nstates)], MSKDIAM, SMPD)
        call reset_particles()
        call prep_strategy3D(p, b)
        call run_pipeline(1, NP, serial)
        call run_pipeline(NTEAM, NP, team)
        call run_pipeline(NTEAM, 2, batched)
        call assert_true(all(serial == team), 'view pipeline: '//mode//' team results equal serial')
        call assert_true(all(serial == batched), 'view pipeline: '//mode//' batch size does not change results')
        call run_pipeline(NTEAM, 2, batched, parts=3)
        call assert_true(all(serial == batched), 'view pipeline: '//mode//' three parts agree by global particle')
        if( mode == 'geom' .and. nstates > 1 ) call check_nonmodal_commit()
        p%topk = 1
        call run_pipeline(1, NP, serial)
        call assert_true(all(serial(7,:) == 1.) .and. all(serial(8,:) == 0.), 'topk=1 commits unit weight without extras')
        if( nstates > 1 )then
            p%trs = 0.
            p%l_doshift = .false.
            call run_pipeline(1, NP, serial)
            call assert_true(all(serial(4,:) == 1.2) .and. all(serial(5,:) == -0.7), 'fixed-shift view solves preserve shifts')
        endif
        p%prob_neigh_mode = 'geom'
        seed_pose = REF_EULER
        p%athres_cont = 0.
        p%local_ang_bound = 0.
        call reset_particles()
        call tab%new_neigh_pipeline(p,b,pinds)
        call tab%set_model_from_field
        call tab%open_assignment
        call tab%fill_tab_range(1,NP)
        call tab%assign_batch(1,NP)
        call assert_true(all(count(tab%view_refs>0,dim=1)==tab%nstates) .and. all(tab%view_nkeep==1), &
            &'off-grid zero cone evaluates the nearest cell of every active state')
        call tab%close_assignment
        call tab%kill
        if( nstates > 1 )then
            p%cont_view = 'no'
            p%l_cont_view = .false.
            call tab%new_neigh_pipeline(p,b,pinds)
            call tab%set_model_from_field
            call tab%open_assignment
            call tab%fill_tab_range(1,NP)
            call assert_int(NP*tab%nstates,int(tab%fill_profile%nscored),'discrete zero cone scores one cell in each state')
            call tab%assign_batch(1,NP)
            call assert_true(all(tab%assgn_map%istate>0),'discrete zero cone makes assignments')
            call tab%close_assignment
            call tab%kill
            p%cont_view = solver
            p%l_cont_view = .true.
        endif
        ! Particle-specific mirror cones retain their strict angular cutoff.
        do i = 1,NP
            call b%spproj_field%set(i,'cone',1.e-6)
        enddo
        pdim = b%pftc%get_pdim_interp()
        allocate(zero_pft(pdim(1),pdim(2):pdim(3)),source=cmplx(0.,0.,sp))
        call b%pftc%set_ptcl_pft(1,zero_pft)
        call b%pftc%memoize_ptcls
        call b%pftc%memoize_sqsum_ptcl(1)
        call tab%new_neigh_pipeline(p,b,pinds)
        call tab%set_model_from_field
        call tab%open_assignment
        call tab%fill_tab_range(1,NP)
        call tab%assign_batch(1,NP)
        call assert_int(1,tab%ntemp_missing,'zero-power particle counted before fallback')
        call assert_true(all(tab%view_nkeep == 0),'an empty mirror cone has no fabricated assignment')
        spec%eulprob_obj_part => tab
        nullify(spec%extra_poses)
        spec%iptcl = 1
        spec%iptcl_map = 1
        euls = b%spproj_field%get_euler(1)
        call b%spproj_field%set(1,'proj',NS)
        call srch%new(p,spec,b)
        call srch%srch(b%spproj_field,1)
        call assert_true(all(euls == b%spproj_field%get_euler(1)),'an empty geometric cone retains the stored pose')
        call assert_int(NS,b%spproj_field%get_int(1,'proj'),'an empty cone preserves the stored projection index')
        call srch%kill
        call tab%close_assignment
        call tab%kill
        call clean_strategy3D
        call extras%kill
        call cone%kill
        call b%pcont%kill
        deallocate(b%pcont)
        call kill_fixture(b, pcont)
        !$ call omp_set_num_threads(saved_team)
    contains
        subroutine reset_particles()
            integer :: ip
            do ip = 1,NP
                ! Deliberately start every particle in the wrong state for its half.
                call b%spproj_field%set_state(ip, merge(nstates,1,mod(ip,2) == 0))
                call b%spproj_field%set_euler(ip,seed_pose)
                call b%spproj_field%set_shift(ip,[1.2,-0.7])
                call b%spproj_field%set(ip,'eo',merge(0.,1.,b%pftc%ptcl_iseven(ip)))
                call b%spproj_field%set(ip,'sampled',1.)
            enddo
        end subroutine reset_particles

        ! Send a non-modal basin through the production matcher. The six poses have
        ! distinguishable shifts and equal directions by state, with known conditional weights.
        subroutine check_nonmodal_commit()
            use simple_rnd, only: rnd_draw_key, rnd_keyed, RND_FAM_ASSIGN
            real, parameter :: SCORES(6) = [.3,.4,.5,.6,.7,.8]
            real(dp) :: u
            integer  :: ip, j, picked, group_start, slot, loc, ex, nex
            integer  :: nonmodal
            real     :: wsum, shift0(2)
            call reset_particles()
            p%prob_beta = 1.
            call tab%new_neigh_pipeline(p,b,pinds)
            call tab%set_model_from_field
            call tab%set_insert_cone(cone)
            call tab%open_assignment
            call tab%fill_tab_range(1,NP)
            do ip = 1,NP
                tab%temps(ip) = 1.
                do j = 1,6
                    tab%view_solves(j,ip)%score = SCORES(j)
                    tab%view_solves(j,ip)%evaluated = .true.
                    tab%view_solves(j,ip)%committed = .false.
                    tab%view_shifts(:,j,ip) = [real(10*j), 0.]
                enddo
            enddo
            call tab%assign_batch(1,NP)
            call extras%setup_range(tab%insert_tab,pinds,1,NP)
            spec%eulprob_obj_part => tab
            spec%extra_poses => extras
            nonmodal = 0
            do ip = 1,NP
                u = rnd_keyed(rnd_draw_key(tab%rnd_scope,ip,RND_FAM_ASSIGN))
                picked = 1
                do while( picked < 6 )
                    if( u < sum(SCORES(:picked))/sum(SCORES) ) exit
                    picked = picked+1
                enddo
                group_start = 1 + 3*((picked-1)/3)
                if( picked /= group_start+2 ) nonmodal = nonmodal+1
                wsum = sum(SCORES(group_start:group_start+2))
                shift0 = b%spproj_field%get_2Dshift(ip)
                spec%iptcl = ip
                spec%iptcl_map = ip
                call srch%new(p,spec,b)
                call srch%srch(b%spproj_field,1)
                call srch%s%get_view_solution(vs)
                loc = extras%loc(ip)
                call assert_int(merge(1,nstates,picked<=3),b%spproj_field%get_state(ip),'keyed draw stores the drawn state')
                call assert_real(SCORES(picked),vs%score,1.e-6,'residual uses the drawn solution')
                call assert_true(all(b%spproj_field%get_2Dshift(ip)==shift0+[real(10*picked),0.]),'matcher commits the drawn pose')
                call assert_real(SCORES(picked)/wsum,extras%wc(loc),1.e-6,'committed pose has its physical share')
                nex = extras%nextra(loc)
                call assert_int(2,nex,'both other basins of the drawn state are extras')
                do j = 1,nex
                    ex = extras%first(loc)+j-1
                    slot = nint((extras%shift(1,ex)-shift0(1))/10.)
                    call assert_true(slot>=group_start .and. slot<=group_start+2 .and. slot/=picked, 'extra pose belongs to drawn state')
                    if( slot>=1 .and. slot<=6 ) call assert_real(SCORES(slot)/wsum,extras%w(ex),1.e-6,'extra has its physical share')
                enddo
                call srch%kill
            enddo
            call assert_true(nonmodal>0,'fixture exercises a committed non-modal basin')
            call tab%close_assignment
            call tab%kill
            p%prob_beta = 1.e7
        end subroutine check_nonmodal_commit

        subroutine run_pipeline( nthr, batch, result, parts )
            integer,           intent(in)  :: nthr, batch
            real,              intent(out) :: result(9,NP)
            integer, optional, intent(in)  :: parts
            integer :: first, last, ip, iloc, j, expected, neff_rows, nranks, rank, offset, row, nlocal
            integer, allocatable :: part_pinds(:)
            call reset_particles()
            !$ call omp_set_num_threads(nthr)
            nranks = 1
            if( present(parts) ) nranks = parts
            do rank = 1,nranks
                offset = (rank-1)*NP/nranks
                nlocal = rank*NP/nranks-offset
                part_pinds = pinds(offset+1:offset+nlocal)
                call tab%new_neigh_pipeline(p, b, part_pinds)
                call tab%set_model_from_field
                call tab%set_insert_cone(cone)
                call tab%open_assignment(nglob=NP, rank0=offset)
                neff_rows = 0
                do first = 1,nlocal,batch
                    last = min(nlocal,first+batch-1)
                    call tab%fill_tab_range(first,last)
                    call tab%assign_batch(first,last)
                    neff_rows = neff_rows + count(tab%view_nbasins >= PROB_NEFF_NMIN)
                    call assert_true(size(tab%view_solves,1) == tab%nstates*p%topk, 'solve slots bounded by topk per active state')
                    if( mode == 'geom' ) call assert_true(all(tab%view_refs > 0), 'full cone supplies topk seeds per active state')
                    call extras%setup_range(tab%insert_tab,part_pinds,first,last)
                    spec%eulprob_obj_part => tab
                    spec%extra_poses => extras
                    do row = first,last
                        ip = part_pinds(row)
                        call assert_true(tab%view_nkeep(row) > 0, 'a valid '//mode//' seed survives the solve')
                        if( tab%view_nkeep(row) < 1 ) cycle
                        spec%iptcl = ip
                        spec%iptcl_map = row
                        call srch%new(p,spec,b)
                        call srch%srch(b%spproj_field,1)
                        call srch%s%get_view_solution(vs)
                        call assert_true((b%spproj_field%get(ip,'cont_inpl_improved')>0.5) .eqv. vs%committed, &
                            &'matcher records whether the drawn candidate improved')
                        expected = merge(1,nstates,b%pftc%ptcl_iseven(ip))
                        call assert_true(b%spproj_field%get_state(ip) == expected .and. vs%state == expected, &
                            &'draw and committed pose recover the planted half-map state')
                        do j = 1,tab%view_nkeep(row)
                            call assert_true(tab%view_solves(tab%view_keep(j,row),row)%state == expected, 'all inserted poses belong to drawn state')
                        enddo
                        call b%pcont%set_view_ref(vs%state,b%pftc%ptcl_iseven(ip),vs%rref)
                        call b%pcont%eval(ip,vs%x,f,g)
                        call assert_real(real(exp(-f)), b%spproj_field%get(ip,'corr'), 1.e-4, 'committed score is its final section score')
                        euls = b%spproj_field%get_euler(ip)
                        iloc = extras%loc(ip)
                        result(:,ip) = [euls, b%spproj_field%get_2Dshift(ip), b%spproj_field%get(ip,'corr'), &
                            &extras%wc(iloc), real(extras%nextra(iloc)), real(tab%assgn_map(row)%inpl)]
                        call assert_real(1.,extras%wc(iloc)+sum(extras%w(extras%first(iloc): &
                            &extras%first(iloc)+extras%nextra(iloc)-1)),1.e-5,'continuous insertion conserves particle weight')
                        call srch%kill
                    enddo
                enddo
                if( mode == 'geom' )then
                    call assert_true(tab%fill_profile%nscored == 0_int64 .and. tab%fill_profile%grid_points == 0_int64, &
                        &'geometry pipeline performs no bank or shift-grid image scan')
                    call assert_true(tab%fill_profile%minimize_calls == 0_int64, 'view solves excluded from shift-search counters')
                endif
                call tab%close_assignment
                call assert_int(neff_rows,tab%rec_last%neff_nrows,'posterior diagnostic counts the resolved basins')
                call tab%kill
            enddo
        end subroutine run_pipeline
    end subroutine test_view_pipeline

    ! ---- threads ---------------------------------------------------------------------------------------------------

    !> a team of four evaluates the probe poses, each thread with its own drawn reference and section cache (reused: a
    !! thread's probes share one tilt), bit for bit as one thread does, which re-cuts at every probe
    subroutine test_threads()
        class(builder),    allocatable, target :: b
        class(parameters), allocatable, target :: p
        integer,           parameter           :: NPROBE = 12, NTEAM = 4
        type(polarft_cont_calc) :: pcont
        real(dp)                :: rref(3,3), x(5,NPROBE), fs(NPROBE), gs(5,NPROBE), cs(5,5,NPROBE), ft(NPROBE), gt(5,NPROBE), &
            &ct(5,5,NPROBE)
        integer                 :: i, nthr_prev
        integer(int64)          :: nsolves, nsect_serial, nsect_team, nevals
        integer                 :: team_size
        write(*,'(A)') 'test_threads'
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(b, p)
        call build_fixture(b, p, pcont, LP_LOW, 2, nthr=NTEAM)
        rref = real(euler2m(REF_EULER), dp)
        call set_truth_particle(b, pcont, rref)
        do i = 1, NPROBE
            x(:,i) = [PROBE_SHIFTS(1,mod(i,3)+1), PROBE_SHIFTS(2,mod(i,3)+1), real(TRUTH_IROT,dp) + PROBE_ROTOFFS(mod(i,4)+1), &
                &TRUTH_TILT(1) + 0.01d0*real(mod(i-1,NTEAM),dp), TRUTH_TILT(2) - 0.005d0*real(mod(i-1,NTEAM),dp)]
        enddo
        call pcont%set_view_ref(1, .true., rref)
        do i = 1, NPROBE
            call pcont%eval(1, x(:,i), fs(i), gs(:,i), cs(:,:,i))
        enddo
        call pcont%get_counts(nsolves, nsect_serial, nevals)
        !$omp parallel num_threads(NTEAM) default(shared) proc_bind(close)
        call pcont%set_view_ref(1, .true., rref)
        !$omp single
        team_size = 1
        !$ team_size = omp_get_num_threads()
        !$omp end single
        !$omp do private(i) schedule(static,1)
        do i = 1, NPROBE
            call pcont%eval(1, x(:,i), ft(i), gt(:,i), ct(:,:,i))
        enddo
        !$omp end do
        !$omp end parallel
        call pcont%get_counts(nsolves, nsect_team, nevals)
        write(*,'(A,I0,A,I0)') '  sections cut: serial ', nsect_serial, ', team ', nsect_team - nsect_serial
        call assert_true(all(fs == ft) .and. all(gs == gt) .and. all(cs == ct), &
            &'a team of four evaluates the cost bit for bit as one thread')
        ! with a full team each thread's probes share one tilt (a thread limit below four mixes them)
        if( team_size == NTEAM )then
            call assert_true(nsect_team - nsect_serial == int(NTEAM,int64), &
                &'each thread of the team cuts its one tilt once and reuses the section')
        endif
        call kill_fixture(b, pcont)
        deallocate(b, p)
        !$ call omp_set_num_threads(nthr_prev)
    end subroutine test_threads

end submodule simple_polarft_cont_calc_tester
