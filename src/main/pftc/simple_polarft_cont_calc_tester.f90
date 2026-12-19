!@descr: unit tests of the continuous view refinement on polar sections, a submodule of simple_polarft_cont_calc: T1, T2 and T4 of polar_continuous_view.md
! The 4-blob phantom of simple_pftc_inplane_tester, unmasked (its transform is analytic only without the mask). T1/T2:
! the B-spline section and its normal derivative at the 20 directions of the nspace=20 spiral against the analytic
! transform, per shell, within twice the KB bank's frozen errors. T4: the five-variable
! gradient against central differences, the Gauss-Newton matrix against the central-difference Hessian at zero residual,
! each with a negative control; thread consistency of the per-thread cache; ns per section, B-spline against KB.
submodule (simple_polarft_cont_calc) simple_polarft_cont_calc_tester
use simple_core_module_api,         only: DPI, OSMPL_PAD_FAC, del_file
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
!$ use omp_lib,                    only: omp_set_num_threads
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
real(dp),         parameter :: FLOOR_FACTOR       = 2.d0
! Baseline reproduction includes one single-precision epsilon of the strongest judged shell's RMS.
real(dp),         parameter :: KB_REPRO_RTOL      = 1.d-3
real(dp),         parameter :: KB_REPRO_ATOL      = real(epsilon(1.0_sp), dp)
! the central-difference constants of simple_pftc_inplane_tester (T4 names them)
real(dp),         parameter :: FD_STEP            = 1.d-3
real(dp),         parameter :: GRAD_FD_RTOL       = 1.d-2
real(dp),         parameter :: GRAD_FD_AFLOOR     = 3.d-3
real(dp),         parameter :: PROBE_SHIFTS(2,3)  = reshape([0.d0,0.d0, 1.7d0,-2.3d0, -0.6d0,0.4d0], [2,3])
real(dp),         parameter :: PROBE_ROTOFFS(4)   = [0.37d0, -1.42d0, 0.5d0, 1.93d0]
! T4's truth pose: the drawn reference, the tilts (rad), a grid rotation index and a shift (px); the probes' tilt offset
real,             parameter :: REF_EULER(3)       = [47., 63., 0.]
real(dp),         parameter :: TRUTH_TILT(2)      = [0.06d0, -0.04d0]
integer,          parameter :: TRUTH_IROT         = 11
real(dp),         parameter :: TRUTH_SH(2)        = [1.4d0, -0.6d0]
real(dp),         parameter :: PROBE_DTILT(2)     = [0.025d0, -0.03d0]
! the particle is the model at the truth: the loss there is zero up to single-precision rounding
real(dp),         parameter :: ZERO_RESIDUAL_TOL  = 1.d-5
! the cost at a grid rotation against the single-precision shell residuals of the section on the grid
real(dp),         parameter :: GRID_RESIDUAL_RTOL = 1.d-5
! the device sums in float32: its cost, gradient and matrix against the host's, relative to each one's largest term
real(dp),         parameter :: DEVICE_RTOL        = 1.d-4
! the view poses' residuals from the device: their weighted sum against the host's cost, and against the host's
! residual on a grid rotation
real(dp),         parameter :: VIEW_RESID_COST_TOL = 6.5d-7, VIEW_RESID_GRID_TOL = 1.1d-6
! the pipeline's committed poses with the device's costs against the host's: degrees, pixels, score
real,             parameter :: DEVICE_POSE_TOL(3) = [0.05, 0.01, 1.e-3]
! ill-conditioned solves on the device: the least share of the host's mean gain, and the most that may end above the host's cost
real(dp),         parameter :: HARD_GAIN_FRAC     = 0.99d0
real(dp),         parameter :: HARD_PRIOR_W       = 20.d0
integer,          parameter :: HARD_NWORSE        = 1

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
        call test_view_device()
        call test_fractional_view_seed()
        call test_view_lane_identity()
        call test_view_pipeline(1, 'geom')
        call test_view_pipeline(3, 'geom')
        call test_view_pipeline(3, 'state')
        call del_file(PHANTOM_FILE)
    end subroutine run_all_polarft_cont_calc_tests

    module subroutine run_view_fill_tests()
        call write_phantom()
        call test_view_pipeline(3, 'state')
        call test_view_pipeline(3, 'geom')
        call del_file(PHANTOM_FILE)
    end subroutine run_view_fill_tests

    module subroutine run_gpu_view_tests(key)
        character(len=*), intent(in) :: key
        call write_phantom()
        call test_view_device(require_gpu=key == 'yes')
        call test_view_pipeline(3, 'geom', require_gpu=key == 'yes')
        call test_view_pipeline(3, 'state', require_gpu=key == 'yes')
        call del_file(PHANTOM_FILE)
    end subroutine run_gpu_view_tests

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

    ! the unmasked phantom as the KB bank of nspace spiral directions (even half) and as the B-spline references of one
    ! state (both halves), the polar grid of lp, one particle slot (odd: of the odd half, its sigma2 rising), unit sigma2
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

    ! the analytic transform of the phantom and its derivative along n at q (native lattice; phase origin at the box
    ! centre, the scale N^-3 of a polar reference section)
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

    ! the particle is the model at the truth: the B-spline section at the truth tilts, shifted, rotated by a grid index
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

    ! central differences of f in every variable at x: the largest error and the check's tolerance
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

    ! the central-difference Hessian of the analytic gradient at x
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
        real(dp)                :: err, tol, worst, err_flip, err_c, err_bad, err_blk, flip_ratio, fres, err_res, err_off
        real(sp), allocatable :: contrib(:)
        integer        :: ishift, ioff, i, k, ih
        integer(int64) :: nsolves, nsections, nevals
        logical        :: all_ok, any_flip_fail, finite, ok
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
        ! at a grid rotation the cost is the weighted residual of the section cut on the grid and rotated by the index
        allocate(contrib(pcont%kfromto(1):pcont%kfromto(2)))
        ih      = merge(2, 1, l_odd)
        err_res = 0.d0
        err_off = huge(1.d0)
        do ioff = 0, 3, 3
            x = [PROBE_SHIFTS(1,2), PROBE_SHIFTS(2,2), real(TRUTH_IROT + ioff,dp), TRUTH_TILT(1) + PROBE_DTILT(1), &
                &TRUTH_TILT(2) + PROBE_DTILT(2)]
            call pcont%sigma_contrib(1, 1, .not. l_odd, rref, x, contrib)
            fres = 0.d0
            do k = pcont%kfromto(1), pcont%kfromto(2)
                fres = fres + real(k,dp) / real(sigma2_fixture(k,ih),dp) * real(contrib(k),dp)
            enddo
            fres = fres * real(2*pcont%pftsz,dp) / b%pftc%wsqsum_ptcl_now(1)
            call pcont%eval(1, x, f, g)
            err_res = max(err_res, abs(f - fres)/fres)
            ! negative control: the cost one rotation index away is another residual
            x(3) = x(3) + 1.d0
            call pcont%eval(1, x, f, g)
            err_off = min(err_off, abs(f - fres)/fres)
        enddo
        write(*,'(A,ES10.3,A,ES10.3)') '  cost against the grid residual at two grid rotations: max relative difference ', &
            &err_res, '; one index away, least ', err_off
        call assert_true(err_res <= GRID_RESIDUAL_RTOL, 'T4: at a grid rotation the cost is the residual of the section on the grid')
        call assert_true(err_off > GRID_RESIDUAL_RTOL, 'T4 negative control: the cost one rotation index away is not that residual')
        deallocate(contrib)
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

    ! The geometry optimizer starts at the exact fractional seed and returns shifts in that pose's particle frame.
    subroutine test_fractional_view_seed()
        use simple_pftc_shsrch_grad, only: pftc_shsrch_grad
        use simple_polarft_calc,     only: shift_ptcl2ref, shift_ref2ptcl
        class(builder),    allocatable, target :: b
        class(parameters), allocatable, target :: p
        type(polarft_cont_calc) :: pcont
        type(pftc_shsrch_grad)  :: opt
        real                    :: lims(5,2), cxy(3), coord, angle, xy(2)
        real(dp)                :: rref(3,3), xs(5), xr(5), f, g(5), initial, refined_coord
        integer                 :: irot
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
        call b%pcont%set_view_ref(1,.true.,rref)
        call b%pcont%eval(1,xs,f,g)
        call opt%new_joint_view(b,lims,20)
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
        call b%pcont%kill
        deallocate(b%pcont)
        call kill_fixture(b,pcont)
    end subroutine test_fractional_view_seed

    ! A view solve driven as a lane, its points evaluated one by one by the host, is the blocking solve bit for bit:
    ! seeds on and off the grid, with a shift prior (its solution's shift is 0.29), and with a disk inside that shift
    subroutine test_view_lane_identity()
        use simple_pftc_shsrch_grad, only: pftc_shsrch_grad
        use simple_pftc_view_lane,   only: pftc_view_lane
        use simple_polarft_calc,     only: shift_ptcl2ref
        class(builder),    allocatable, target :: b
        class(parameters), allocatable, target :: p
        integer,           parameter           :: NCASE = 5
        real,              parameter           :: OFFS(NCASE) = [0.37, -0.8, 1.6, 0., 0.37], DISKS(NCASE) = [0., 0., 0., 0., 0.25]
        type(polarft_cont_calc) :: pcont
        type(pftc_shsrch_grad)  :: opt
        type(pftc_view_lane)    :: lane
        real                    :: lims(5,2), cxy_b(3), cxy_l(3), coord, xy(2)
        real(dp)                :: rref(3,3), rr(3,3), x(5), f, g(5), c(5,5), xr_b(5), xr_l(5), rc_b, rc_l
        integer                 :: icase, irot_b, irot_l, ip, st, nsupplied
        logical                 :: valid_b, valid_l, impr_b, impr_l, same, any_improved
        write(*,'(A)') 'test_view_lane_identity'
        allocate(b,p)
        call build_fixture(b,p,pcont,LP_LOW,2)
        allocate(b%pcont)
        call b%pcont%new(b%pftc,b%cftc)
        rref = real(euler2m(REF_EULER),dp)
        call set_truth_particle(b,b%pcont,rref)
        lims(1:2,1) = -TRS
        lims(1:2,2) = TRS
        lims(3,:)   = [1.-2., real(b%pftc%get_nrots())+2.]
        lims(4:5,1) = -0.2
        lims(4:5,2) = 0.2
        call opt%new_joint_view(b,lims,20)
        call opt%set_indices(1,1)
        same         = .true.
        any_improved = .false.
        nsupplied    = 0
        do icase = 1, NCASE
            coord = real(TRUTH_IROT) + OFFS(icase)
            xy    = shift_ptcl2ref([1.2,-0.7], (coord-1.) * b%pftc%get_dang())
            if( icase == 3 ) call opt%set_shift_prior(2.,1.)
            call opt%set_limits(lims)
            call b%pcont%set_view_ref(1,.true.,rref)
            cxy_b = opt%minimize_joint(irot_b,xy,sh_rot=.true.,rotind_frac=rc_b,evaluation_valid=valid_b,improved=impr_b, &
                &irot_in=nint(coord),xsol=xr_b,rotind_seed=coord,disk_radius=DISKS(icase))
            call opt%set_limits(lims)
            call opt%begin_view_lane(lane,xy,nint(coord),coord,DISKS(icase),1,rref)
            do while( lane%is_live() )
                call lane%get_entry(ip,st,rr,x)
                call b%pcont%set_view_ref(st,.true.,rr)
                call b%pcont%eval(ip,x,f,g,c)
                call lane%supply(f,g,c)
                nsupplied = nsupplied + 1
            enddo
            cxy_l = opt%finish_view_lane(lane,irot_l,.true.,rc_l,valid_l,impr_l,xr_l)
            same = same .and. all(cxy_b == cxy_l) .and. irot_b == irot_l .and. rc_b == rc_l .and. all(xr_b == xr_l) &
                &.and. (valid_b .eqv. valid_l) .and. (impr_b .eqv. impr_l)
            any_improved = any_improved .or. impr_b
            if( icase == NCASE ) call assert_false(impr_b, 'a disk inside the solution''s shift sends the blocking solve back to its seed')
        enddo
        write(*,'(A,I0,A,I0,A)') '  ', nsupplied, ' evaluations supplied to ', NCASE, ' lanes'
        call assert_true(same, 'a lane evaluated point by point gives the blocking solve''s result bit for bit')
        call assert_true(any_improved, 'the fixture''s solves improve their seeds')
        call opt%kill
        call b%pcont%kill
        deallocate(b%pcont)
        call kill_fixture(b,pcont)
    end subroutine test_view_lane_identity

    ! whether this build has the GPU route; without it the device's checks are skipped, and said so
    logical function view_device_built( require_gpu ) result( built )
        use simple_compute_route, only: gpu_route_built
        logical, optional, intent(in) :: require_gpu
        built = gpu_route_built()
        if( built ) return
        if( present(require_gpu) ) call assert_false(require_gpu, 'the required continuous view device needs an MLX build')
        write(*,'(A)') '  the device''s checks are skipped, built without MLX'
    end function view_device_built

    ! The view cost's device made and adopted by pcont when this build and node have a usable GPU (adopted says
    ! so); the budget and the traffic are the caller's and outlive the device
    subroutine adopt_gpu_view_device( pcont, budget, traffic, adopted, require_gpu )
        use simple_gpu_budget,               only: gpu_budget
        use simple_gpu_device,               only: gpu_device
        use simple_gpu_traffic,              only: gpu_traffic
        use simple_pftc_view_device,         only: pftc_view_device
        use simple_pftc_view_device_factory, only: make_pftc_view_device
        class(polarft_cont_calc),    intent(inout) :: pcont
        type(gpu_budget),  target,   intent(inout) :: budget
        type(gpu_traffic), target,   intent(inout) :: traffic
        logical,                     intent(out)   :: adopted
        logical,           optional, intent(in)    :: require_gpu
        class(pftc_view_device), allocatable :: device
        character(len=:),        allocatable :: message
        type(gpu_device) :: gpu
        integer          :: status
        adopted = .false.
        if( .not. view_device_built(require_gpu) ) return
        call gpu%new
        if( .not. gpu%is_usable() .or. .not. gpu%has_kernels() )then
            if( present(require_gpu) ) call assert_false(require_gpu, 'the required continuous view device: '//gpu%why_not())
            write(*,'(A)') '  the device''s checks are skipped, '//gpu%why_not()
            return
        endif
        call traffic%new
        call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1, gpu%shares_host_memory())
        call make_pftc_view_device(budget, traffic, device, status, message)
        call assert_int(0, status, 'the factory makes the view cost''s device on the GPU')
        if( status == 0 ) call pcont%adopt_device(device, .true., status, message)
        call assert_int(0, status, 'the view calculator adopts the device and loads its references')
        if( status /= 0 ) write(*,'(A)') '  '//message
        adopted = status == 0
    end subroutine adopt_gpu_view_device

    ! The production geometry pipeline: bounded solves, no bank scans, pose/section consistency and team/batch identity.
    subroutine test_view_pipeline( nstates, mode, require_gpu )
        use simple_eul_prob_tab_neigh, only: eul_prob_tab_neigh
        use simple_strategy3D_prob,    only: strategy3D_prob
        use simple_strategy3D_srch,    only: strategy3D_spec, view_solve
        use simple_strategy3D_alloc,   only: prep_strategy3D, clean_strategy3D
        use simple_eul_prob_tab_utils, only: prob_insert_poses, prob_insert_cone, PROB_NEFF_NMIN
        use simple_gpu_budget,         only: gpu_budget
        use simple_gpu_traffic,        only: gpu_traffic
        integer,           intent(in) :: nstates
        character(len=*),  intent(in) :: mode
        logical, optional, intent(in) :: require_gpu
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
        type(gpu_budget),  target :: budget
        type(gpu_traffic), target :: traffic
        real           :: euls(3), seed_pose(3), dpose(3)
        real(dp)       :: rref(3,3), f, g(5)
        integer        :: np, i, saved_team, pdim(3)
        integer(int64) :: counts(3), ndev0, ndev1
        logical        :: on_gpu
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
        p%cont_view = 'lm'
        ! Unit noise on this small phantom gives T near 6e-5. Cool the draw to select the planted state.
        if( nstates > 1 ) p%prob_beta = 1.e7
        p%l_cont_view = .true.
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
        ! the same batches with the solves as lanes on the device
        call adopt_gpu_view_device(b%pcont, budget, traffic, on_gpu, require_gpu)
        if( on_gpu )then
            call b%pcont%get_counts(counts(1), counts(2), counts(3), ndev0)
            call run_pipeline(NTEAM, 5, batched)
            call b%pcont%get_counts(counts(1), counts(2), counts(3), ndev1)
            call assert_true(ndev1 > ndev0, 'view pipeline: '//mode//' the device evaluates the batches'' solves')
            dpose(1) = maxval(abs(serial(1:3,:) - batched(1:3,:)))
            dpose(2) = maxval(abs(serial(4:5,:) - batched(4:5,:)))
            dpose(3) = maxval(abs(serial(6,:)   - batched(6,:)))
            write(*,'(A,3ES10.2)') '  view pipeline on the device, largest difference of angles, shifts, score: ', dpose
            call assert_true(all(dpose <= DEVICE_POSE_TOL) .and. all(serial(7:9,:) == batched(7:9,:)), &
                &'view pipeline: '//mode//' the device''s committed poses are the host''s within tolerance')
            call b%pcont%drop_device
        endif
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
        call assert_true(all(count(tab%view_refs>0,dim=1)==tab%nstates) .and. all(tab%view_pick>0), &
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
            p%cont_view = 'lm'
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
        call assert_true(all(tab%view_pick == 0),'an empty mirror cone has no fabricated assignment')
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

        ! Send a non-modal state draw through the production matcher. Each active state's one solve gets a
        ! distinguishable shift and a known score.
        subroutine check_nonmodal_commit()
            use simple_rnd, only: rnd_draw_key, rnd_keyed, RND_FAM_ASSIGN
            real, parameter :: SCORES(2) = [.4,.6]
            real(dp) :: u
            integer  :: ip, j, picked, loc, ns, nonmodal
            real     :: shift0(2)
            call reset_particles()
            p%prob_beta = 1.
            call tab%new_neigh_pipeline(p,b,pinds)
            call tab%set_model_from_field
            call tab%set_insert_cone(cone)
            call tab%open_assignment
            call tab%fill_tab_range(1,NP)
            do ip = 1,NP
                tab%temps(ip) = 1.
                ns = 0
                do j = 1,size(tab%view_refs,1)
                    if( tab%view_refs(j,ip) == 0 ) cycle
                    ns = ns+1
                    if( ns > 2 ) exit
                    tab%view_solves(j,ip)%score = SCORES(ns)
                    tab%view_solves(j,ip)%evaluated = .true.
                    tab%view_solves(j,ip)%committed = .false.
                    tab%view_shifts(:,j,ip) = [real(10*ns), 0.]
                enddo
                call assert_int(2,ns,'fixture has one solve in each of two active states')
            enddo
            call tab%assign_batch(1,NP)
            call extras%setup_range(tab%insert_tab,pinds,1,NP)
            spec%eulprob_obj_part => tab
            spec%extra_poses => extras
            nonmodal = 0
            do ip = 1,NP
                u = rnd_keyed(rnd_draw_key(tab%rnd_scope,ip,RND_FAM_ASSIGN))
                picked = merge(1,2,u < SCORES(1)/sum(SCORES))
                if( picked /= 2 ) nonmodal = nonmodal+1
                shift0 = b%spproj_field%get_2Dshift(ip)
                spec%iptcl = ip
                spec%iptcl_map = ip
                call srch%new(p,spec,b)
                call srch%srch(b%spproj_field,1)
                call srch%s%get_view_solution(vs)
                loc = extras%loc(ip)
                call assert_int(merge(1,nstates,picked==1),b%spproj_field%get_state(ip),'keyed draw stores the drawn state')
                call assert_real(SCORES(picked),vs%score,1.e-6,'residual uses the drawn solution')
                call assert_true(all(b%spproj_field%get_2Dshift(ip)==shift0+[real(10*picked),0.]),'matcher commits the drawn pose')
                call assert_true(extras%wc(loc) == 1. .and. extras%nextra(loc) == 0, 'the drawn pose carries the whole weight')
                call srch%kill
            enddo
            call assert_true(nonmodal>0,'fixture exercises a committed non-modal state')
            call tab%close_assignment
            call tab%kill
            p%prob_beta = 1.e7
        end subroutine check_nonmodal_commit

        subroutine run_pipeline( nthr, batch, result, parts )
            integer,           intent(in)  :: nthr, batch
            real,              intent(out) :: result(9,NP)
            integer, optional, intent(in)  :: parts
            integer :: first, last, ip, iloc, j, expected, neff_rows, nranks, rank, offset, row, nlocal, nseed, kseed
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
                    do row = first,last
                        if( count(tab%view_solves(:,row)%evaluated) >= PROB_NEFF_NMIN ) neff_rows = neff_rows + 1
                    enddo
                    call assert_true(size(tab%view_solves,1) == tab%nstates*p%topk, 'seed slots bounded by topk per active state')
                    do row = first,last
                        do j = 1,tab%nstates
                            nseed = count(tab%view_refs((j-1)*p%topk+1:j*p%topk,row) > 0)
                            call assert_true(nseed <= 1, 'one drawn seed at most is solved per active state')
                            if( mode == 'geom' ) call assert_int(1, nseed, 'full cone gives every active state its solve')
                        enddo
                        ! the cone's seeds are the same in every state and the states share the seed draw's variate
                        if( mode == 'geom' )then
                            kseed = findloc(tab%view_refs(1:p%topk,row) > 0, .true., dim=1)
                            do j = 2,tab%nstates
                                call assert_int(kseed, findloc(tab%view_refs((j-1)*p%topk+1:j*p%topk,row) > 0, .true., &
                                    &dim=1), 'every active state solves the same geometric seed')
                            enddo
                        endif
                    enddo
                    call extras%setup_range(tab%insert_tab,part_pinds,first,last)
                    spec%eulprob_obj_part => tab
                    spec%extra_poses => extras
                    do row = first,last
                        ip = part_pinds(row)
                        call assert_true(tab%view_pick(row) > 0, 'a valid '//mode//' seed survives the solve')
                        if( tab%view_pick(row) < 1 ) cycle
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
                        call assert_true(tab%view_solves(tab%view_pick(row),row)%state == expected, 'the committed solve belongs to the drawn state')
                        call b%pcont%set_view_ref(vs%state,b%pftc%ptcl_iseven(ip),vs%rref)
                        call b%pcont%eval(ip,vs%x,f,g)
                        call assert_real(real(exp(-f)), b%spproj_field%get(ip,'corr'), 1.e-4, 'committed score is its final section score')
                        euls = b%spproj_field%get_euler(ip)
                        iloc = extras%loc(ip)
                        result(:,ip) = [euls, b%spproj_field%get_2Dshift(ip), b%spproj_field%get(ip,'corr'), &
                            &extras%wc(iloc), real(extras%nextra(iloc)), real(tab%assgn_map(row)%inpl)]
                        call assert_true(extras%wc(iloc) == 1. .and. extras%nextra(iloc) == 0, &
                            &'the solved pose carries the whole particle weight')
                        call srch%kill
                    enddo
                enddo
                if( mode == 'geom' )then
                    call assert_true(tab%fill_profile%nscored == 0_int64 .and. tab%fill_profile%grid_points == 0_int64, &
                        &'geometry pipeline performs no bank or shift-grid image scan')
                    call assert_true(tab%fill_profile%minimize_calls == 0_int64, 'view solves excluded from shift-search counters')
                endif
                call tab%close_assignment
                call assert_int(neff_rows,tab%rec_last%neff_nrows,'posterior diagnostic counts the particles with a solve in several states')
                call tab%kill
            enddo
        end subroutine run_pipeline
    end subroutine test_view_pipeline

    ! ---- threads ---------------------------------------------------------------------------------------------------

    ! a team of four evaluates the probe poses, each thread with its own drawn reference and section buffer, bit for
    ! bit as one thread does; every evaluation cuts its own section
    subroutine test_threads()
        class(builder),    allocatable, target :: b
        class(parameters), allocatable, target :: p
        integer,           parameter           :: NPROBE = 12, NTEAM = 4
        type(polarft_cont_calc) :: pcont
        real(dp)                :: rref(3,3), x(5,NPROBE), fs(NPROBE), gs(5,NPROBE), cs(5,5,NPROBE), ft(NPROBE), gt(5,NPROBE), &
            &ct(5,5,NPROBE)
        integer                 :: i, nthr_prev
        integer(int64)          :: nsolves, nsect_serial, nsect_team, nevals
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
        call assert_true(nsect_serial == int(NPROBE,int64) .and. nsect_team - nsect_serial == int(NPROBE,int64), &
            &'every evaluation cuts one section in its frame, on one thread and on a team')
        call kill_fixture(b, pcont)
        deallocate(b, p)
        !$ call omp_set_num_threads(nthr_prev)
    end subroutine test_threads

    ! ---- the device: many poses in one call against the host's evaluations ------------------------------------------

    ! Three states (the middle one empty), particles of both halves at different scales, poses at and away from the
    ! particles' reference: eval_many on the GPU agrees with the host's evaluations and not with another entry's
    subroutine test_view_device(require_gpu)
        use simple_gpu_budget,  only: gpu_budget
        use simple_gpu_traffic, only: gpu_traffic
        logical, optional, intent(in) :: require_gpu
        class(builder),    allocatable, target :: b
        class(parameters), allocatable, target :: p
        complex(sp),       allocatable         :: pft(:,:)
        integer,           parameter           :: NP = 6, NPOSE = 48, NTIME = 1100, NSTATES = 3, NSOLVE = 48, NHARD = 48, NALL = NSOLVE + NHARD, NMANY = 2500
        real(dp),          parameter           :: SOLVE_BOX(5) = [2.5d0, 2.5d0, 2.d0, 0.1d0, 0.1d0]
        type(polarft_cont_calc) :: pcont
        type(gpu_budget),  target      :: budget
        type(gpu_traffic), target      :: traffic
        real(dp),          allocatable :: xs(:,:), rrefs(:,:,:), fh(:), gh(:,:), ch(:,:,:), fd(:), gd(:,:), cd(:,:,:)
        integer,           allocatable :: iptcls(:), states(:)
        real(dp)       :: rref(3,3), err_f, err_g, err_c, err_other, scale, t_host, t_dev
        real(dp)       :: xs0(5,NALL), xlo(5,NALL), xup(5,NALL), pws(NALL), sopts(4,NALL), xh(5,NALL), fsh(NALL), f0h(NALL)
        integer        :: isolve(NALL), nevh(NALL)
        integer        :: i, j, kfromto(2)
        integer(int64) :: c0, c1, crate
        logical        :: on_gpu
        write(*,'(A)') 'test_view_device'
        ! NTIME covers every combination of the poses' patterns (period 420) over more than one call of the device's
        ! kernel (TILE_MAX entries); the host's evaluations and solves below are only compared with the device's
        if( .not. view_device_built(require_gpu) ) return
        allocate(b, p)
        call build_fixture(b, p, pcont, LP_FULL, 2, nptcls=NP, nstates=NSTATES)
        rref = real(euler2m(REF_EULER), dp)
        call set_truth_particle(b, pcont, rref)
        ! each particle at its own scale, so that a pose read against another slot shows
        kfromto = b%pftc%get_kfromto()
        pft     = b%pftc%allocate_pft()
        do i = 2, NP
            pft = cmplx(0., 0., kind=sp)
            call b%pftc%get_ptcl_pft(i, pft(:,kfromto(1):kfromto(2)))
            pft = pft * (1. + 0.15 * real(i - 1))
            call b%pftc%set_ptcl_pft(i, pft)
        enddo
        call b%pftc%memoize_ptcls
        do i = 1, NP
            call b%pftc%memoize_sqsum_ptcl(i)
        enddo
        allocate(xs(5,NTIME), rrefs(3,3,NTIME), iptcls(NTIME), states(NTIME), fh(NTIME), gh(5,NTIME), ch(5,5,NTIME), &
            &fd(NTIME), gd(5,NTIME), cd(5,5,NTIME))
        do i = 1, NTIME
            iptcls(i)    = mod(i - 1, NP) + 1
            states(i)    = merge(1, NSTATES, mod(i, 3) /= 0)
            ! every third pose at the particles' reference, the others scattered over the sphere
            rrefs(:,:,i) = rref
            if( mod(i, 3) /= 1 ) rrefs(:,:,i) = real(euler2m([mod(real(i)*37.3, 360.), mod(real(i)*11.7, 180.), &
                &mod(real(i)*53.1, 360.)]), dp)
            xs(:,i) = [PROBE_SHIFTS(1,mod(i,3)+1), PROBE_SHIFTS(2,mod(i,3)+1), real(TRUTH_IROT,dp) + PROBE_ROTOFFS(mod(i,4)+1), &
                &TRUTH_TILT(1) + 0.01d0*real(mod(i-1,5),dp), TRUTH_TILT(2) - 0.005d0*real(mod(i-1,7),dp)]
        enddo
        ! the host's evaluations, by the team of the fixture
        call system_clock(c0, crate)
        call pcont%eval_many(NTIME, iptcls, states, rrefs, xs, fh, gh, ch)
        call system_clock(c1)
        t_host = real(c1 - c0, dp) / real(crate, dp)
        call host_view_solves()
        call adopt_gpu_view_device(pcont, budget, traffic, on_gpu, require_gpu)
        if( on_gpu )then
            call pcont%load_device_ptcls([(i, i = 1, NP)])
            call assert_true(pcont%on_device(), 'the device holds the batch''s particles')
            call pcont%eval_many(NPOSE, iptcls, states, rrefs, xs, fd, gd, cd)
            call system_clock(c0)
            call pcont%eval_many(NTIME, iptcls, states, rrefs, xs, fd, gd, cd)
            call system_clock(c1)
            t_dev = real(c1 - c0, dp) / real(crate, dp)
            err_f = 0.d0; err_g = 0.d0; err_c = 0.d0; err_other = 0.d0
            do i = 1, NTIME
                scale = max(abs(fh(i)), 1.d-12)
                err_f = max(err_f, abs(fd(i) - fh(i)) / scale)
                err_g = max(err_g, maxval(abs(gd(:,i) - gh(:,i))) / maxval(abs(gh(:,i))))
                err_c = max(err_c, maxval(abs(cd(:,:,i) - ch(:,:,i))) / maxval(abs(ch(:,:,i))))
                ! the next entry is another particle at another pose
                j = mod(i, NTIME) + 1
                err_other = err_other + abs(fd(i) - fh(j)) / scale / real(NTIME, dp)
            enddo
            write(*,'(A,3ES10.2,A,ES10.2)') '  device against host, largest relative difference of cost, gradient, matrix: ', &
                &err_f, err_g, err_c, '; against another entry''s cost on average ', err_other
            write(*,'(A,I0,A,F9.0,A,F9.0,A,I0,A)') '  ', NTIME, ' evaluations: device ', real(NTIME,dp)/t_dev, ' per s, host ', &
                &real(NTIME,dp)/t_host, ' per s on ', p%nthr, ' thread(s)'
            write(*,'(A)') '  '//pcont%describe_device()
            call assert_true(all(ieee_is_finite(fd)) .and. all(ieee_is_finite(gd)) .and. all(ieee_is_finite(cd)), &
                &'the device''s cost, gradient and matrix are finite')
            call assert_true(err_f <= DEVICE_RTOL, 'the device''s cost is the host''s within the float32 tolerance')
            call assert_true(err_g <= DEVICE_RTOL, 'the device''s gradient is the host''s within the float32 tolerance')
            call assert_true(err_c <= DEVICE_RTOL, 'the device''s Gauss-Newton matrix is the host''s within the float32 tolerance')
            call assert_true(err_other > 100.d0 * DEVICE_RTOL, 'and not another entry''s (negative control)')
            call test_view_residuals()
            call test_view_solves()
            call pcont%drop_device
            call test_view_ref_refusal(pcont)
            call pcont%eval_many(NPOSE, iptcls, states, rrefs, xs, fd, gd, cd)
            call assert_true(all(fd(:NPOSE) == fh(:NPOSE)) .and. all(gd(:,:NPOSE) == gh(:,:NPOSE)) .and. &
                &all(cd(:,:,:NPOSE) == ch(:,:,:NPOSE)), 'after a reference refusal the host reproduces its pose terms')
        endif
        call kill_fixture(b, pcont)
        deallocate(b, p)

    contains

        ! NSOLVE solves from the poses at the particles' reference and NHARD from poses at references scattered over
        ! the sphere (no pose fits: flat, ill-conditioned costs), each in a box about its start, every other one under
        ! a shift prior, run by lanes on the host's cost in double with the production stops
        subroutine host_view_solves()
            use simple_pftc_view_lane, only: pftc_view_lane
            type(pftc_view_lane) :: lane
            real(dp)             :: rr(3,3), x(5), f, g(5), c(5,5), pw
            real                 :: lims(5,2)
            integer              :: is, ip, st
            logical              :: valid
            do is = 1, NALL
                isolve(is)  = 3 * (is - 1) + 1
                if( is > NSOLVE ) isolve(is) = 3 * (is - NSOLVE - 1) + 2
                xs0(:,is)   = xs(:,isolve(is))
                xlo(:,is)   = xs0(:,is) - SOLVE_BOX
                xup(:,is)   = xs0(:,is) + SOLVE_BOX
                pws(is)     = merge(0.01d0, 0.d0, mod(is, 2) == 0)
                ! a stiff shift prior beside flat rotations and tilts: a system of very unequal scales
                if( is > NSOLVE .and. mod(is, 2) == 0 ) pws(is) = HARD_PRIOR_W
                sopts(:,is) = [30.d0, 1.d7 * epsilon(1.d0), 1.d7 * epsilon(1.d0), 1.d-5]
                lims(:,1)   = real(xlo(:,is))
                lims(:,2)   = real(xup(:,is))
                call lane%begin(iptcls(isolve(is)), 1, states(isolve(is)), rrefs(:,:,isolve(is)), real(xs0(:,is)), lims, pws(is), &
                    &30, 1.d7, 1.d-5, nint(xs0(3,is)), real(xs0(1:2,is)), real(xs0(3,is)), 0.)
                do while( lane%is_live() )
                    call lane%get_entry(ip, st, rr, x)
                    call pcont%set_view_ref(st, b%pftc%ptcl_iseven(ip), rr)
                    call pcont%eval(ip, x, f, g, c)
                    call lane%supply(f, g, c)
                enddo
                call lane%get_solution(xh(:,is), fsh(is), nevh(is), f0h(is), valid)
                ! the device takes the limits and the start the lane holds
                call lane%get_start(x, xlo(:,is), xup(:,is), pw, st, f, g(1), g(2))
                xs0(:,is) = real(real(xs0(:,is)), dp)
            enddo
        end subroutine host_view_solves

        ! The same solves run whole by the device: their ends against the host's, in degrees (the rotation and the
        ! tilts), pixels and relative cost; and not another solve's
        subroutine test_view_solves()
            real(dp) :: xd(5,NALL), fsd(NALL), inid(NALL), dpose(3), dother, gain_h, gain_d, worse
            integer  :: nevd(NALL), nrounds, is, js, nworse
            logical  :: seeded(NALL), l_done
            call pcont%solve_many(NALL, iptcls(isolve), states(isolve), rrefs(:,:,isolve), xs0, xlo, xup, pws, sopts, xd, fsd, &
                &inid, nevd, seeded, nrounds, l_done)
            call assert_true(l_done, 'the device runs the solves')
            if( .not. l_done ) return
            dpose  = 0.d0
            dother = 0.d0
            do is = 1, NSOLVE
                dpose(1) = max(dpose(1), abs(xd(3,is) - xh(3,is)) * real(b%pftc%get_dang(), dp), &
                    &maxval(abs(xd(4:5,is) - xh(4:5,is))) * 180.d0 / acos(-1.d0))
                dpose(2) = max(dpose(2), maxval(abs(xd(1:2,is) - xh(1:2,is))))
                dpose(3) = max(dpose(3), abs(fsd(is) - fsh(is)) / max(abs(fsh(is)), 1.d-12))
                js       = mod(is, NSOLVE) + 1
                dother   = dother + maxval(abs(xd(1:2,is) - xh(1:2,js))) / real(NSOLVE, dp)
            enddo
            write(*,'(A,3ES10.2,A,I0,A,I0,A,I0,A,ES10.2)') '  view solves on the device against the host''s, angles, shifts, cost: ', dpose, &
                &'; evaluations ', sum(nevd(:NSOLVE)), ' against ', sum(nevh(:NSOLVE)), ' in ', nrounds, ' rounds; against another solve''s shift on average ', dother
            ! the ill-conditioned solves: what the device gains on the start's cost against what the host gains
            gain_h = 0.d0
            gain_d = 0.d0
            nworse = 0
            worse  = 0.d0
            do is = NSOLVE + 1, NALL
                gain_h = gain_h + (f0h(is) - fsh(is)) / real(NHARD, dp)
                gain_d = gain_d + (inid(is) - fsd(is)) / real(NHARD, dp)
                if( fsd(is) - fsh(is) > real(DEVICE_POSE_TOL(3), dp) * abs(fsh(is)) ) nworse = nworse + 1
                worse = max(worse, (fsd(is) - fsh(is)) / max(abs(fsh(is)), 1.d-12))
            enddo
            write(*,'(A,2ES11.3,A,I0,A,I0,A,ES10.2,A,I0,A,I0)') '  ill-conditioned solves, mean gain on the start''s cost, host and device: ', &
                &gain_h, gain_d, '; ', nworse, ' of ', NHARD, ' end above the host''s cost by more than the tolerance, at most by ', worse, &
                &'; evaluations ', sum(nevd(NSOLVE+1:)), ' against ', sum(nevh(NSOLVE+1:))
            call assert_true(gain_d >= HARD_GAIN_FRAC * gain_h, 'on ill-conditioned solves the device gains what the host gains')
            call assert_true(nworse <= HARD_NWORSE, 'and few of them end above the host''s cost')
            call assert_true(all(seeded) .and. all(ieee_is_finite(xd)) .and. all(ieee_is_finite(fsd)), 'every solve ends at a finite point')
            call assert_true(all(xd >= xlo) .and. all(xd <= xup), 'and inside its box')
            call assert_true(all(dpose <= real(DEVICE_POSE_TOL, dp)), 'the device''s solves end where the host''s do')
            call assert_true(dother > 100.d0 * real(DEVICE_POSE_TOL(2), dp), 'and not where another solve does (negative control)')
            call test_many_solves(xd(:,:NSOLVE), fsd(:NSOLVE), nevd(:NSOLVE))
        end subroutine test_view_solves

        ! More solves than one call of the device's kernel takes: the same solves over and over, each copy ending as
        ! the first did
        subroutine test_many_solves( xd, fsd, nevd )
            real(dp), intent(in) :: xd(5,NSOLVE), fsd(NSOLVE)
            integer,  intent(in) :: nevd(NSOLVE)
            real(dp), allocatable :: xm(:,:), fm(:), im(:)
            integer,  allocatable :: nm(:), pick(:)
            logical,  allocatable :: sm(:)
            integer :: nrounds, i, nother
            logical :: l_done
            allocate(xm(5,NMANY), fm(NMANY), im(NMANY), nm(NMANY), sm(NMANY), pick(NMANY))
            pick = [(mod(i - 1, NSOLVE) + 1, i = 1, NMANY)]
            call pcont%solve_many(NMANY, iptcls(isolve(pick)), states(isolve(pick)), rrefs(:,:,isolve(pick)), xs0(:,pick), &
                &xlo(:,pick), xup(:,pick), pws(pick), sopts(:,pick), xm, fm, im, nm, sm, nrounds, l_done)
            call assert_true(l_done, 'the device runs more solves than one of its calls takes')
            if( .not. l_done ) return
            nother = 0
            do i = 1, NMANY
                if( any(xm(:,i) /= xd(:,pick(i))) .or. fm(i) /= fsd(pick(i)) .or. nm(i) /= nevd(pick(i)) ) nother = nother + 1
            enddo
            write(*,'(A,I0,A,I0,A)') '  ', NMANY, ' solves in several calls of the kernel: ', nother, ' end otherwise than their first copy'
            call assert_true(all(sm) .and. nother == 0, 'every copy of a solve ends as its first, whichever call holds it')
        end subroutine test_many_solves

        ! The device's residuals a shell at the view poses themselves: weighted and summed they are the host's cost in
        ! double at the same pose; on a grid rotation they are the host's residual, which takes the nearest grid
        ! rotation, and between two the host's is off by what is reported
        subroutine test_view_residuals()
            real(sp), allocatable :: resid(:,:), host(:)
            real(dp) :: cost, e_cost, e_grid, e_between, d
            real(dp), allocatable :: xg(:,:)
            integer :: ip, ih
            logical :: l_done
            allocate(resid(kfromto(1):kfromto(2),NPOSE), host(kfromto(1):kfromto(2)))
            call pcont%residuals_many(NPOSE, iptcls(:NPOSE), states(:NPOSE), rrefs(:,:,:NPOSE), xs(:,:NPOSE), resid, l_done)
            call assert_true(l_done, 'the device that holds the particles gives the view poses'' residuals')
            if( .not. l_done ) return
            e_cost = 0.d0; e_grid = 0.d0; e_between = 0.d0
            do ip = 1, NPOSE
                ih   = merge(1, 2, b%pftc%ptcl_iseven(iptcls(ip)))
                cost = sum(real(pcont%wk(kfromto(1):kfromto(2),ih), dp) * real(resid(:,ip), dp)) * real(2 * pcont%pftsz, dp) /&
                    &b%pftc%wsqsum_ptcl_now(iptcls(ip))
                e_cost = max(e_cost, abs(cost - fh(ip)) / max(abs(fh(ip)), 1.d-12))
                call pcont%sigma_contrib(iptcls(ip), states(ip), b%pftc%ptcl_iseven(iptcls(ip)), rrefs(:,:,ip), xs(:,ip), host)
                d = sqrt(sum((real(resid(:,ip), dp) - real(host, dp))**2) / sum(real(host, dp)**2))
                e_between = max(e_between, d)
            enddo
            ! the same poses at their nearest grid rotations
            xg      = xs(:,:NPOSE)
            xg(3,:) = anint(xg(3,:))
            call pcont%residuals_many(NPOSE, iptcls(:NPOSE), states(:NPOSE), rrefs(:,:,:NPOSE), xg, resid, l_done)
            do ip = 1, NPOSE
                call pcont%sigma_contrib(iptcls(ip), states(ip), b%pftc%ptcl_iseven(iptcls(ip)), rrefs(:,:,ip), xg(:,ip), host)
                e_grid = max(e_grid, sqrt(sum((real(resid(:,ip), dp) - real(host, dp))**2) / sum(real(host, dp)**2)))
            enddo
            write(*,'(A,3ES10.2)') '  view residuals: their weighted sum against the host''s cost in double; against the host''s residual on a'//&
                &' grid rotation, and between two (the host takes the nearest): ', e_cost, e_grid, e_between
            call assert_true(e_cost <= VIEW_RESID_COST_TOL, 'the residuals at a view pose sum to the host''s cost there')
            call assert_true(e_grid <= VIEW_RESID_GRID_TOL, 'on a grid rotation the residuals are the host''s')
        end subroutine test_view_residuals

    end subroutine test_view_device

    subroutine test_view_ref_refusal(pcont)
        use simple_compute_route,            only: compute_route
        use simple_gpu_budget,               only: gpu_budget
        use simple_gpu_traffic,              only: gpu_traffic, GPU_SENT_VOLUMES
        use simple_pftc_view_device_factory, only: make_pftc_view_device
        class(polarft_cont_calc), intent(inout) :: pcont
        type(gpu_budget),  target :: budget
        type(gpu_traffic), target :: traffic
        type(compute_route) :: route
        class(pftc_view_device), allocatable :: device
        character(len=:),        allocatable :: message
        character(len=4),        parameter   :: keys(2) = ['auto','yes ']
        integer(int64) :: trial_bytes
        integer        :: status, i, last_shell
        do i = 1, size(keys)
            call route%new(trim(keys(i)), .true.)
            call route%look(.true., .true., .true., '')
            ! The startup trial fits a 16 KiB buffer; the fixture's reference bank exceeds it.
            call budget%new(8_int64 * 1024**3, 16384_int64, 1, .true.)
            call traffic%new
            call make_pftc_view_device(budget, traffic, device, status, message)
            call assert_int(0, status, 'the startup trial fits the test budget')
            if( status /= 0 ) return
            trial_bytes = traffic%bytes_sent(GPU_SENT_VOLUMES)
            ! Packing this synthetic bank would exceed the host wrap table; its size must be refused first.
            last_shell = pcont%kfromto(2)
            pcont%kfromto(2) = pcont%cftc%get_box() + 1
            call pcont%adopt_device(device, route%required(), status, message)
            pcont%kfromto(2) = last_shell
            call assert_true(status /= 0 .and. index(message, 'largest buffer') > 0, 'reference preflight reports the buffer limit')
            if( status /= 0 ) call route%fall_back(message)
            call assert_true(route%refused() .eqv. (keys(i) == 'yes'), 'reference refusal follows mlx='//trim(keys(i)))
            call assert_false(pcont%on_device() .or. allocated(device), 'the refused device is released')
            call assert_true(budget%resident_bytes() == 0_int64 .and. traffic%bytes_sent(GPU_SENT_VOLUMES) == trial_bytes, &
                &'reference refusal keeps no resident bytes and uploads no bank')
        enddo
    end subroutine test_view_ref_refusal

end submodule simple_polarft_cont_calc_tester
