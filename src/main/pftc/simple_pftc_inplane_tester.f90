!@descr: unit tests for continuous in-plane registration on the polar Fourier transform (simple_polarft_calc, simple_pftc_shsrch_grad)
! A phantom volume (written to the run directory, removed at the end) projected through the strategy3D
! toolbox gives a reference at e3 = 0 and a particle rotated and shifted by a known amount. For the raw
! Euclidean and cc continuous-angle evaluators: identity with the discrete routes at integer
! angles, analytic vs central-difference gradients, non-negative losses under near-noiseless sigma2, the cc
! penalty, the joint seed selection, recovery of the known pose, and the strategy2D routes under inpl_cont.
module simple_pftc_inplane_tester
use simple_pftc_srch_api
use simple_string,                  only: string
use simple_syslib,                  only: del_file
use simple_builder,                 only: builder
use simple_image,                   only: image
use simple_matcher_smpl_and_lplims, only: set_bp_range3D
use simple_polarft_calc,            only: polarft_calc, vol_pad2ref_pfts_opt, shift_ptcl2ref, shift_ref2ptcl
use simple_pftc_shsrch_grad,        only: pftc_shsrch_grad, fit_quadratic_step, grid_stencil_exists, FIT_CURVATURE, FIT_STEP, &
    &shsrch_lm_terms, shsrch_callback_profile
use simple_strategy2D_srch,         only: strategy2D_srch, strategy2D_spec
use simple_eul_prob_tab_utils,      only: posterior_temperature, shift_prior_sigma2, SHIFT_PRIOR_SIGMA_MIN, SHIFT_PRIOR_LP_FRAC
use simple_oris,                    only: oris
use simple_rnd,                     only: rnd_scope_key, RND_PROG_REFINE3D, RND_PASS_ALIGN
use simple_test_polar_fixture,      only: shift_args
use simple_test_utils
use, intrinsic :: ieee_arithmetic,  only: ieee_is_finite, ieee_value, ieee_quiet_nan
use, intrinsic :: iso_fortran_env,  only: int64
!$ use omp_lib, only: omp_get_max_threads, omp_get_num_procs, omp_get_thread_num, omp_set_num_threads
implicit none
private
public :: run_all_pftc_inplane_tests

! the phantom: box 64 at 1.3 A, four Gaussian blobs inside a 60 A mask
integer,          parameter :: BOX          = 64
real,             parameter :: SMPD         = 1.3
real,             parameter :: MSKDIAM      = 60.
real,             parameter :: LP_LOW       = 8.
real,             parameter :: LP_FULL      = 2.7
real,             parameter :: TRS          = 5.
character(len=*), parameter :: PHANTOM_FILE = 'pftc_inplane_phantom.mrc'
integer,          parameter :: NBLOBS       = 4
real,             parameter :: CTRS(3,NBLOBS) = reshape([&
    &-9.0, -5.0,  3.0, &
    & 7.0,  8.0, -5.0, &
    & 0.0,-10.0, -8.0, &
    & 5.0, -3.0, 10.0], [3,NBLOBS])
real,             parameter :: SIGMAS(NBLOBS) = [3.5, 4.0, 3.0, 3.8]
real,             parameter :: AMPS(NBLOBS)   = [1.0, 0.8, 0.6, 0.5]
! the truth pose of the particle relative to the reference
real,             parameter :: TRUTH_ANGLE    = 37.
real,             parameter :: TRUTH_SHIFT(2) = [2., -1.5]
! FD noise floor: single-precision coefficient series differentiated with h=1e-3
! leave ~1e-3 absolute noise; a broken gradient errs at O(|grad|)
real(dp),         parameter :: FD_STEP           = 1.d-3
real(dp),         parameter :: GRAD_FD_RTOL      = 1.d-2
real(dp),         parameter :: GRAD_FD_AFLOOR    = 3.d-3
real(dp),         parameter :: IDENTITY_ATOL     = 1.d-4
real(dp),         parameter :: PROBE_SHIFTS(2,3) = reshape([0.d0,0.d0, 1.7d0,-2.3d0, -0.6d0,0.4d0], [2,3])
real(dp),         parameter :: PROBE_ROTOFFS(4)  = [0.37d0, -1.42d0, 0.5d0, 1.93d0]

integer, parameter :: OBJ_EUCLID = 1, OBJ_CC = 2

! the pftc keeps a reference to the sigma2 array it is given: module lifetime
real(sp), allocatable, target :: sigma2_fixture(:,:)

contains

    subroutine run_all_pftc_inplane_tests()
        use simple_polarft_cont_calc, only: run_all_polarft_cont_calc_tests
        write(*,'(A)') '**** running all pftc in-plane tests ****'
        call test_grid_fit_step()
        call test_shift_frames()
        call write_phantom()
        call test_euclid_routes_and_recovery()
        call test_euclid_band_edges()
        call test_cc_evaluator()
        call test_strategy2D_route_flags()
        call test_disk_refinement_boundaries()
        call test_strategy2D_prob_invalid_row()
        call test_map_path_invalid_row()
        call test_grid_fit_search()
        call test_particle_bank()
        call test_grid_ptcl_search()
        call test_search_threads()
        call test_loaded_reference()
        call test_posterior_threads()
        call test_shift_prior()
        call test_shift_prior_frame()
        call test_shift_prior_grid_fit()
        call test_lm_curvature_oracles()
        call test_lm_solver_comparison()
        call test_sect_evaluator_identity()
        call del_file(PHANTOM_FILE)
        ! the continuous view refinement on polar sections (T1, T2, T4 of polar_continuous_view.md)
        call run_all_polarft_cont_calc_tests()
    end subroutine run_all_pftc_inplane_tests

    ! ---- Levenberg-Marquardt ('lm', lm_optimizer.md) ------------------------------

    !> At zero residual (the particle is the reference rotated by a whole grid index and shifted) the 'lm' curvature of
    !! the shift mode and of the joint mode (euclid with a nonzero prior centre and the angle active; cc) is the
    !! central-difference Hessian of the analytic gradient, within the gradient check's GRAD_FD_RTOL, and PSD
    subroutine test_lm_curvature_oracles()
        use simple_linalg, only: cholesky
        type(builder),    target      :: b
        type(parameters), target      :: p
        type(pftc_shsrch_grad)        :: srch
        real(sp),         allocatable :: scores(:)
        real(dp)                      :: dang, theta, sstar(2), vec2(2), vec3(3), f, g2(2), g3(3), gp2(2), gm2(2), gp3(3), gm3(3)
        real(dp)                      :: c2(2,2), h2(2,2), c3(3,3), h3(3,3), l3(3,3), err
        real                          :: limits(2,2), joint_limits(3,2), ta
        integer                       :: iobj, irot, d
        logical                       :: ok
        write(*,'(A)') 'test_lm_curvature_oracles'
        do iobj = OBJ_EUCLID, OBJ_CC
            call build_fixture(b, p, iobj, LP_LOW, 0., [0.,0.], .false.)
            dang = real(b%pftc%get_dang(), dp)
            call kill_fixture(b)
            ta = real(10.d0 * dang)
            call build_fixture(b, p, iobj, LP_LOW, ta, TRUTH_SHIFT, .false.)
            allocate(scores(b%pftc%get_nrots()))
            theta = real(ta,dp) * acos(-1.d0) / 180.d0
            sstar = [cos(theta)*real(TRUTH_SHIFT(1),dp) - sin(theta)*real(TRUTH_SHIFT(2),dp), &
                    &sin(theta)*real(TRUTH_SHIFT(1),dp) + cos(theta)*real(TRUTH_SHIFT(2),dp)]
            call b%pftc%gen_objfun_vals(1, 1, real(sstar,sp), scores)
            irot = maxloc(scores, dim=1)
            ! shift mode
            limits(:,1) = -TRS
            limits(:,2) =  TRS
            call srch%new_fixed(b, limits, maxits=16, solver='lm')
            call srch%set_indices(1, 1)
            vec2 = sstar
            call shsrch_lm_terms(srch, vec2, f, g2, c2, irot)
            do d = 1, 2
                vec2 = sstar
                vec2(d) = vec2(d) + FD_STEP
                call shsrch_lm_terms(srch, vec2, f, gp2, h2, irot)
                vec2(d) = vec2(d) - 2.d0 * FD_STEP
                call shsrch_lm_terms(srch, vec2, f, gm2, h2, irot)
                h2(:,d) = (gp2 - gm2) / (2.d0 * FD_STEP)
            enddo
            vec2 = sstar
            call shsrch_lm_terms(srch, vec2, f, g2, c2, irot)
            err = maxval(abs(c2 - h2)) / maxval(abs(h2))
            write(*,'(A,I0,A,ES10.3,A,ES10.3)') '  LM oracle shift objfun ', iobj, ': objective ', f, &
                &', max relative difference to the Hessian ', err
            call assert_true(err <= GRAD_FD_RTOL, 'lm shift-mode curvature is the Hessian at zero residual')
            call assert_true(c2(1,1) >= 0.d0 .and. c2(1,1)*c2(2,2) - c2(1,2)*c2(2,1) >= 0.d0 .and. c2(1,2) == c2(2,1), &
                &'lm shift-mode curvature is symmetric positive semi-definite')
            call srch%kill
            ! joint mode, the angle active; euclid with the prior centred at the solution (nonzero centre, zero prior residual)
            joint_limits(:,1) = [-TRS, -TRS, real(irot)-2.]
            joint_limits(:,2) = [ TRS,  TRS, real(irot)+2.]
            call srch%new_joint(b, joint_limits, 100, solver='lm')
            call srch%set_indices(1, 1)
            if( iobj == OBJ_EUCLID )then
                call srch%set_shift_prior(1., 1.)
                call srch%set_prior_centre(sstar, irot)
            endif
            do d = 1, 3
                vec3 = [sstar(1), sstar(2), real(irot,dp)]
                vec3(d) = vec3(d) + FD_STEP
                call shsrch_lm_terms(srch, vec3, f, gp3, c3)
                vec3(d) = vec3(d) - 2.d0 * FD_STEP
                call shsrch_lm_terms(srch, vec3, f, gm3, c3)
                h3(:,d) = (gp3 - gm3) / (2.d0 * FD_STEP)
            enddo
            vec3 = [sstar(1), sstar(2), real(irot,dp)]
            call shsrch_lm_terms(srch, vec3, f, g3, c3)
            err = maxval(abs(c3 - h3)) / maxval(abs(h3))
            write(*,'(A,I0,A,ES10.3,A,ES10.3)') '  LM oracle joint objfun ', iobj, ': objective ', f, &
                &', max relative difference to the Hessian ', err
            write(*,'(A,9ES11.3)') '  LM oracle joint curvature ', c3
            write(*,'(A,9ES11.3)') '  LM oracle joint Hessian   ', h3
            call assert_true(err <= GRAD_FD_RTOL, 'lm joint-mode curvature is the Hessian at zero residual')
            call cholesky(c3 + 1.d-12*maxval(abs(c3))*reshape([1.d0,0.d0,0.d0,0.d0,1.d0,0.d0,0.d0,0.d0,1.d0],[3,3]), &
                &l3, 3, ok)
            call assert_true(ok .and. all(c3 == transpose(c3)), 'lm joint-mode curvature is symmetric positive semi-definite')
            call srch%kill
            deallocate(scores)
            call kill_fixture(b)
        enddo
    end subroutine test_lm_curvature_oracles

    !> T3 of polar_continuous_view.md: the evaluator on a supplied section (gen_sect_euclid_grad_at_angle), given the bank
    !! reference and zero view columns, is gen_raw_euclid_grad_at_angle (f, grad(1:3)) within IDENTITY_ATOL and its
    !! Gauss-Newton block (1:3,1:3) gen_joint_curv_at_angle's, relative, at the probe shifts and grid and fractional angles
    subroutine test_sect_evaluator_identity()
        type(builder),    target      :: b
        type(parameters), target      :: p
        complex(sp),      allocatable :: sect(:,:), dsect(:,:,:)
        real(dp)                      :: f0, g0(3), c0(3,3), f1, g1(5), c1(5,5), ri, worst_f, worst_g, worst_c, view_g
        integer                       :: kfromto(2), pftsz, ishift, irot, ioff
        write(*,'(A)') 'test_sect_evaluator_identity'
        call build_fixture(b, p, OBJ_EUCLID, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false.)
        pftsz   = b%pftc%get_pftsz()
        kfromto = b%pftc%get_kfromto()
        allocate(sect(pftsz,kfromto(1):kfromto(2)), dsect(pftsz,kfromto(1):kfromto(2),2))
        call b%pftc%get_ref_pft(1, .true., sect)
        dsect = cmplx(0.,0.,kind=sp)
        call b%pftc%load_ref_joint_curv_8(1, 1)
        worst_f = 0.d0; worst_g = 0.d0; worst_c = 0.d0; view_g = 0.d0
        do ishift = 1, size(PROBE_SHIFTS, 2)
            do irot = 1, b%pftc%get_nrots(), 7
                do ioff = 0, size(PROBE_ROTOFFS)
                    ri = real(irot,dp)
                    if( ioff > 0 ) ri = ri + PROBE_ROTOFFS(ioff)
                    call b%pftc%gen_raw_euclid_grad_at_angle(1, 1, PROBE_SHIFTS(:,ishift), ri, f0, g0)
                    call b%pftc%gen_joint_curv_at_angle(1, 1, PROBE_SHIFTS(:,ishift), ri, c0)
                    call b%pftc%gen_sect_euclid_grad_at_angle(1, sect, dsect, PROBE_SHIFTS(:,ishift), ri, f1, g1, c1)
                    worst_f = max(worst_f, abs(f1 - f0))
                    worst_g = max(worst_g, maxval(abs(g1(1:3) - g0)))
                    worst_c = max(worst_c, maxval(abs(c1(1:3,1:3) - c0))/maxval(abs(c0)))
                    view_g  = max(view_g, maxval(abs(g1(4:5))), maxval(abs(c1(4:5,:))))
                enddo
            enddo
        enddo
        write(*,'(A,3ES10.3)') '  supplied section against the bank evaluators: f, grad, curvature (relative) ', &
            &worst_f, worst_g, worst_c
        call assert_true(worst_f <= IDENTITY_ATOL .and. worst_g <= IDENTITY_ATOL, &
            &'T3: the supplied bank section gives gen_raw_euclid_grad_at_angle (1e-4)')
        call assert_true(worst_c <= IDENTITY_ATOL, 'T3: its Gauss-Newton block is gen_joint_curv_at_angle (1e-4 relative)')
        call assert_true(view_g == 0.d0, 'T3: zero view columns give zero view gradient and curvature')
        call kill_fixture(b)
    end subroutine test_sect_evaluator_identity

    !> Both solvers on the recovery fixture (TRUTH_ANGLE, TRUTH_SHIFT): the alternating and the fixed shift search and
    !! the joint solve from three starts, euclid and cc, each start timed NTIME times; one LM_COMPARE row per solver and
    !! route with the median seconds per solve (reported, not gated)
    subroutine test_lm_solver_comparison()
        use simple_stat, only: median
        integer,           parameter   :: NTIME      = 20
        type(builder),     target      :: b
        type(parameters),  target      :: p
        type(pftc_shsrch_grad)         :: srch
        character(len=6),  parameter   :: SOLVERS(2) = ['lbfgsb', 'lm    ']
        character(len=11), parameter   :: ROUTES(3)  = ['alternating', 'fixed      ', 'joint      ']
        real(sp),          allocatable :: scores(:)
        real(dp)                       :: theta, expected(2), joint_coord, err_sh, err_ang, sum_sh, sum_ang, max_sh
        real                           :: limits(2,2), joint_limits(3,2), cxy(3)
        integer                        :: iobj, isolver, iroute, istart, igrid, irot, joint_index, ncases
        integer(int64)                 :: obj_evals, grad_evals, alternations, grid_points, minimize_calls, gsum
        integer(int64)                 :: c0, c1, crate, csum, ncallbacks, nchanges, nreevals, cbsum, chsum, resum
        real(dp)                       :: times(NTIME*size(PROBE_SHIFTS,2))
        integer                        :: irep, ntimed
        logical                        :: valid, improved
        write(*,'(A)') 'test_lm_solver_comparison'
        theta    = real(TRUTH_ANGLE,dp) * acos(-1.d0) / 180.d0
        expected = [cos(theta)*real(TRUTH_SHIFT(1),dp) - sin(theta)*real(TRUTH_SHIFT(2),dp), &
                   &sin(theta)*real(TRUTH_SHIFT(1),dp) + cos(theta)*real(TRUTH_SHIFT(2),dp)]
        limits(:,1) = -TRS
        limits(:,2) =  TRS
        do iobj = OBJ_EUCLID, OBJ_CC
            call build_fixture(b, p, iobj, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false.)
            allocate(scores(b%pftc%get_nrots()))
            call b%pftc%gen_objfun_vals(1, 1, [0.0_sp, 0.0_sp], scores)
            igrid = maxloc(scores, dim=1)
            do iroute = 1, 3
                do isolver = 1, 2
                    gsum = 0_int64
                    csum = 0_int64
                    sum_sh = 0.d0
                    sum_ang = 0.d0
                    max_sh = 0.d0
                    ncases = 0
                    ntimed = 0
                    cbsum  = 0_int64
                    chsum  = 0_int64
                    resum  = 0_int64
                    do irep = 1, NTIME
                    do istart = 1, size(PROBE_SHIFTS,2)
                        select case(iroute)
                            case(1)
                                call srch%new_alternating(b, limits, maxits=60, solver=trim(SOLVERS(isolver)))
                            case(2)
                                call srch%new_fixed(b, limits, maxits=16, solver=trim(SOLVERS(isolver)))
                            case(3)
                                joint_limits(:,1) = [-TRS, -TRS, real(igrid)-2.]
                                joint_limits(:,2) = [ TRS,  TRS, real(igrid)+2.]
                                call srch%new_joint(b, joint_limits, 100, solver=trim(SOLVERS(isolver)))
                        end select
                        call srch%set_indices(1, 1)
                        call srch%reset_profile
                        call system_clock(c0, crate)
                        select case(iroute)
                            case(3)
                                joint_index = igrid
                                cxy = srch%minimize_joint(joint_index, real(PROBE_SHIFTS(:,istart)), sh_rot=.false., &
                                    &rotind_frac=joint_coord, evaluation_valid=valid, improved=improved, irot_in=igrid)
                            case DEFAULT
                                irot = igrid
                                cxy  = srch%minimize(irot, sh_rot=.false., xy_in=real(PROBE_SHIFTS(:,istart)))
                                joint_coord = real(irot, dp)
                                if( irot == 0 )then
                                    ! no better solution than the start: report the start
                                    cxy(2:3)    = real(PROBE_SHIFTS(:,istart))
                                    joint_coord = real(igrid, dp)
                                endif
                        end select
                        call system_clock(c1)
                        ntimed        = ntimed + 1
                        times(ntimed) = real(c1 - c0, dp) / real(crate, dp)
                        csum          = csum + (c1 - c0)
                        if( irep > 1 )then
                            call srch%kill
                            cycle
                        endif
                        call srch%get_profile(obj_evals, grad_evals, alternations, grid_points, minimize_calls)
                        call shsrch_callback_profile(srch, ncallbacks, nchanges, nreevals)
                        cbsum   = cbsum + ncallbacks
                        chsum   = chsum + nchanges
                        resum   = resum + nreevals
                        gsum    = gsum + grad_evals
                        err_sh  = sqrt(sum((real(cxy(2:3),dp) - expected)**2))
                        err_ang = angular_error(angle_of(b%pftc, joint_coord), -real(TRUTH_ANGLE,dp))
                        sum_sh  = sum_sh  + err_sh
                        sum_ang = sum_ang + err_ang
                        max_sh  = max(max_sh, err_sh)
                        ncases  = ncases + 1
                        call srch%kill
                    enddo
                    enddo
                    write(*,'(A,I0,1X,A11,1X,A6,A,F7.2,A,ES10.3,A,ES10.3,A,F8.4,A,F8.4,A,F8.3)') '  LM_COMPARE pftc objfun ', &
                        &iobj, ROUTES(iroute), SOLVERS(isolver), ' evals/solve ', real(gsum)/real(ncases), &
                        &' s/solve median ', median(times(1:ntimed)), ' mean ', real(csum,dp)/real(crate,dp)/real(ntimed,dp), &
                        &' mean shift err ', sum_sh/real(ncases), ' max shift err ', max_sh, ' mean angle err ', &
                        &sum_ang/real(ncases)
                    if( iroute == 1 .and. isolver == 2 )then
                        ! R10: under 'lm' the alternating search evaluates again once per rotation change, not per accepted step
                        write(*,'(A,I0,A,I0,A,I0,A,I0)') '  LM_REEVAL pftc objfun ', iobj, ' callbacks ', cbsum, &
                            &' rotation changes ', chsum, ' re-evaluations ', resum
                        call assert_true(resum == chsum, 'lm alternating search: one re-evaluation per rotation change')
                    endif
                enddo
            enddo
            deallocate(scores)
            call kill_fixture(b)
        enddo
    end subroutine test_lm_solver_comparison

    ! ---- fixture ---------------------------------------------------------------

    subroutine write_phantom()
        type(image)       :: vol
        real, allocatable :: rmat(:,:,:)
        real              :: ctr, dx, dy, dz
        integer           :: b, i, j, k
        allocate(rmat(BOX,BOX,BOX), source=0.)
        ctr = real(BOX)/2. + 1.
        do k = 1, BOX
            do j = 1, BOX
                do i = 1, BOX
                    do b = 1, NBLOBS
                        dx = real(i) - ctr - CTRS(1,b); dy = real(j) - ctr - CTRS(2,b); dz = real(k) - ctr - CTRS(3,b)
                        rmat(i,j,k) = rmat(i,j,k) + AMPS(b) * exp(-(dx*dx + dy*dy + dz*dz) / (2. * SIGMAS(b)**2))
                    enddo
                enddo
            enddo
        enddo
        call vol%new([BOX,BOX,BOX], SMPD)
        call vol%set_rmat(rmat, .false.)
        call vol%write(string(PHANTOM_FILE), del_if_exists=.true.)
        call vol%kill()
    end subroutine write_phantom

    !> reference at e3 = 0 and one particle at (truth_angle, shift) from the phantom; with nrefs, references 2..nrefs
    !! are the phantom's projections along the other directions of the spiral
    subroutine build_fixture( b, p, objfun, lp, truth_angle, shift, hard_edge, nrefs, nthr )
        use simple_projector_pft_batch, only: fproject_polar_batch_opt
        type(builder),            target, intent(inout) :: b
        type(parameters),         target, intent(inout) :: p
        integer,                  intent(in)            :: objfun
        real,                     intent(in)            :: lp, truth_angle, shift(2)
        logical,                  intent(in)            :: hard_edge
        integer,                  optional, intent(in)  :: nrefs, nthr
        type(cmdline)            :: cline
        type(ori)                :: o_ref, o_particle
        complex(sp), allocatable :: sections(:,:,:), pft(:,:)
        integer                  :: pftsz, kfromto(2), pdim(3)
        call cline%set('vol1',    PHANTOM_FILE)
        call cline%set('mskdiam', MSKDIAM)
        call cline%set('smpd',    SMPD)
        call cline%set('lp',      lp)
        call cline%set('trs',     TRS)
        call cline%set('nptcls',  1.)
        ! the smallest even projection-direction count (build_refspiral needs an even
        ! nspace); vol_pad2ref_pfts_opt fills nspace references, the fixture uses the first
        call cline%set('nspace',  2)
        if( present(nrefs) ) call cline%set('nspace', nrefs)
        if( present(nthr)  ) call cline%set('nthr',   nthr)
        call cline%set('ctf',     'no')
        select case(objfun)
            case(OBJ_EUCLID)
                call cline%set('objfun', 'euclid')
            case(OBJ_CC)
                call cline%set('objfun', 'cc')
        end select
        call cline%check
        call b%init_params_and_build_strategy3D_tbox(cline, p)
        call set_bp_range3D(p, b, cline)
        call b%pftc%new(p, p%nspace, [1,1], p%kfromto)
        call b%vol%read(p%vols(1))
        if( hard_edge )then
            call b%vol%mask3D_hard(p%msk)
        else
            call b%vol%mask3D_soft(p%msk)
        endif
        ! the production projector: the masked volume padded by OSMPL_PAD_FAC, since the
        ! polar coordinates of the pftc live on the padded lattice (an unpadded projector
        ! is read beyond its expanded bounds at the full band)
        call b%vol_pad%new([p%box_croppd, p%box_croppd, p%box_croppd], p%smpd_crop, wthreads=.false.)
        call b%vol%pad_fft(b%vol_pad)
        call b%vol_pad%expand_cmat()
        call b%eulspace%get_ori(1, o_ref)
        call o_ref%e3set(0.0)
        o_particle = o_ref
        call o_particle%e3set(truth_angle)
        ! the particle: the section at the truth angle, rotated first, then shifted by the calculator's
        ! phase: the recovered shift is expressed in the rotated frame, R(truth_angle) * shift
        pftsz   = b%pftc%get_pftsz()
        kfromto = b%pftc%get_kfromto()
        pdim    = b%pftc%get_pdim_interp()
        allocate(sections(pftsz,kfromto(1):kfromto(2),p%nspace), pft(pdim(1),pdim(2):pdim(3)))
        call b%eulspace%set_ori(1, o_particle)
        call fproject_polar_batch_opt(b%vol_pad, b%eulspace, p%nspace, b%pftc, sections, mirr_proj=.false.)
        pft = cmplx(0.,0.,kind=sp)
        pft(:,kfromto(1):kfromto(2)) = sections(:,:,1)
        if( sum(abs(shift)) > 0. ) call shift_half_ring(pftsz, kfromto, p%box, shift, pft(:,kfromto(1):kfromto(2)))
        call b%pftc%set_ptcl_pft(1, pft)
        call b%eulspace%set_ori(1, o_ref)
        call vol_pad2ref_pfts_opt(b%pftc, b%vol_pad, b%eulspace, 1, iseven=.true.)
        call b%pftc%set_eo(1, .true.)
        call b%pftc%memoize_refs
        call b%pftc%memoize_ptcls
        call b%pftc%set_rnd_scope(rnd_scope_key(20261104_int64, RND_PROG_REFINE3D, RND_PASS_ALIGN, 1))
        if( allocated(sigma2_fixture) ) deallocate(sigma2_fixture)
        allocate(sigma2_fixture(p%kfromto(1):p%kfromto(2),2), source=1.0_sp)
        call b%pftc%assign_sigma2_noise(sigma2_fixture)
        call b%pftc%memoize_sqsum_ptcl(1)
        call cline%kill
    end subroutine build_fixture

    !> a half ring shifted by s with the calculator's phase (shift_args), as a particle at shift s
    pure subroutine shift_half_ring( pftsz, kfromto, box, s, pft )
        integer,     intent(in)    :: pftsz, kfromto(2), box
        real,        intent(in)    :: s(2)
        complex(sp), intent(inout) :: pft(pftsz,kfromto(1):kfromto(2))
        real(dp) :: ax(pftsz,kfromto(1):kfromto(2)), ay(pftsz,kfromto(1):kfromto(2))
        call shift_args(pftsz, kfromto, box, ax, ay)
        pft = pft * cmplx(cos(ax * s(1) + ay * s(2)), sin(ax * s(1) + ay * s(2)), kind=sp)
    end subroutine shift_half_ring

    subroutine kill_fixture( b )
        type(builder), intent(inout) :: b
        call b%vol_pad%kill_expanded
        call b%vol_pad%kill
        call b%kill_strategy3D_tbox
        call b%kill_general_tbox
        if( allocated(sigma2_fixture) ) deallocate(sigma2_fixture)
    end subroutine kill_fixture

    ! ---- measures --------------------------------------------------------------

    !> f and grad of one evaluator at one pose
    subroutine evaluate( b, objfun, shift, rotind, f, grad )
        type(builder), intent(inout) :: b
        integer,       intent(in)    :: objfun
        real(dp),      intent(in)    :: shift(2), rotind
        real(dp),      intent(out)   :: f, grad(3)
        select case(objfun)
            case(OBJ_EUCLID)
                call b%pftc%gen_raw_euclid_grad_at_angle(1, 1, shift, rotind, f, grad)
            case(OBJ_CC)
                call b%pftc%gen_corr_grad_at_angle(1, 1, shift, rotind, f, grad)
            case default
                f    = ieee_value(f, ieee_quiet_nan)
                grad = f
        end select
    end subroutine evaluate

    !> central-difference check of the analytic gradient at one pose
    subroutine fd_check( b, objfun, shift, rotind, max_error, tol, ok )
        type(builder), intent(inout) :: b
        integer,       intent(in)    :: objfun
        real(dp),      intent(in)    :: shift(2), rotind
        real(dp),      intent(out)   :: max_error, tol
        logical,       intent(out)   :: ok
        real(dp) :: f0, g0(3), gtmp(3), fp, fm, sh(2), ri
        integer  :: idim
        call evaluate(b, objfun, shift, rotind, f0, g0)
        ok        = ieee_is_finite(f0) .and. all(ieee_is_finite(g0))
        max_error = 0.d0
        do idim = 1, 3
            sh = shift; ri = rotind
            if( idim <= 2 )then
                sh(idim) = sh(idim) + FD_STEP
            else
                ri = ri + FD_STEP
            endif
            call evaluate(b, objfun, sh, ri, fp, gtmp)
            sh = shift; ri = rotind
            if( idim <= 2 )then
                sh(idim) = sh(idim) - FD_STEP
            else
                ri = ri - FD_STEP
            endif
            call evaluate(b, objfun, sh, ri, fm, gtmp)
            max_error = max(max_error, abs((fp - fm)/(2.d0*FD_STEP) - g0(idim)))
        enddo
        tol = max(GRAD_FD_RTOL*maxval(abs(g0)), GRAD_FD_AFLOOR)
        ok  = ok .and. ieee_is_finite(max_error) .and. max_error <= tol
    end subroutine fd_check

    !> the gradient check at the twelve search-realistic probe poses around the grid selection
    subroutine gradient_probe_set( b, objfun, igrid, label )
        type(builder),    intent(inout) :: b
        integer,          intent(in)    :: objfun, igrid
        character(len=*), intent(in)    :: label
        real(dp) :: err, tol, worst
        logical  :: ok, all_ok
        integer  :: ishift, ioff
        all_ok = .true.
        worst  = 0.d0
        do ishift = 1, size(PROBE_SHIFTS, 2)
            do ioff = 1, size(PROBE_ROTOFFS)
                call fd_check(b, objfun, PROBE_SHIFTS(:,ishift), real(igrid,dp) + PROBE_ROTOFFS(ioff), err, tol, ok)
                all_ok = all_ok .and. ok
                worst  = max(worst, err)
            enddo
        enddo
        call assert_true(all_ok, label//': analytic gradient matches central differences at 12 probe poses')
        write(*,'(A,ES10.3)') '  '//label//' worst FD gradient error: ', worst
    end subroutine gradient_probe_set

    !> at integer angles and several shifts -f reproduces the discrete scoring route
    subroutine grid_identity( b, objfun, nrots, label )
        type(builder),    intent(inout) :: b
        integer,          intent(in)    :: objfun, nrots
        character(len=*), intent(in)    :: label
        real(sp), allocatable :: scores(:)
        real(dp)              :: f, grad(3), worst
        integer               :: ishift, irot
        logical               :: finite
        allocate(scores(nrots))
        worst  = 0.d0
        finite = .true.
        do ishift = 1, size(PROBE_SHIFTS, 2)
            call b%pftc%gen_objfun_vals(1, 1, real(PROBE_SHIFTS(:,ishift),sp), scores)
            do irot = 1, nrots
                call evaluate(b, objfun, PROBE_SHIFTS(:,ishift), real(irot,dp), f, grad)
                worst  = max(worst, abs(-f - real(scores(irot),dp)))
                finite = finite .and. ieee_is_finite(f) .and. all(ieee_is_finite(grad))
            enddo
        enddo
        call assert_true(finite, label//': evaluator is finite at every grid angle and probe shift')
        call assert_true(worst <= IDENTITY_ATOL, label//': -f equals the gen_objfun_vals score at grid angles (1e-4)')
    end subroutine grid_identity

    !> the raw Euclidean loss at every grid angle, by the scalar discrete route
    subroutine raw_euclid_losses( b, shift, losses )
        type(builder), intent(inout) :: b
        real(dp),      intent(in)    :: shift(2)
        real(dp),      intent(out)   :: losses(:)
        real(dp) :: grad(2)
        integer  :: irot
        do irot = 1,size(losses)
            call b%pftc%gen_raw_euclid_grad_for_rot_8(1, 1, shift, irot, losses(irot), grad)
        enddo
    end subroutine raw_euclid_losses

    real(dp) function angle_of( pftc, rotind )
        class(polarft_calc), intent(in) :: pftc
        real(dp),            intent(in) :: rotind
        angle_of = (rotind - 1.d0) * real(pftc%get_dang(),dp)
    end function angle_of

    pure real(dp) function angular_error( angle, target )
        real(dp), intent(in) :: angle, target
        angular_error = abs(modulo(angle - target + 180.d0, 360.d0) - 180.d0)
    end function angular_error

    ! ---- tests -----------------------------------------------------------------

    !> raw Euclidean: route identities, gradient, parity, stress, seed parity, joint recovery
    subroutine test_euclid_routes_and_recovery()
        type(builder),    target      :: b
        type(parameters), target      :: p
        type(pftc_shsrch_grad)        :: fixed_search, joint_search
        real(sp),         allocatable :: scores(:)
        real(dp),         allocatable :: raw_losses(:)
        real(dp),         parameter   :: PARITY_SHIFTS(2,3) = reshape([1.7d0,-2.3d0, -0.6d0,0.4d0, 3.1d0,1.2d0], [2,3])
        real(dp)                      :: f_cont, g_cont(3), f_disc, g_disc(2)
        real(dp)                      :: max_legacy, parity_err, parity_scale, tol
        real(dp)                      :: series_min, stale_parity, fresh_parity
        real(dp)                      :: grid_loss, joint_loss, initial_loss, joint_coord, recovered(2), expected(2), theta, g3(3)
        real(dp)                      :: grid_angle_err, joint_angle_err, shift_rms
        real                          :: cxy(3), seed(2), corr, limits(2,2), joint_limits(3,2)
        integer                       :: nrots, irot, igrid, irots(3), j, m, k, selected, expected_irot, irot_fixed, joint_index
        logical                       :: finite, valid, improved
        write(*,'(A)') 'test_euclid_routes_and_recovery'
        call build_fixture(b, p, OBJ_EUCLID, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false.)
        nrots = b%pftc%get_nrots()
        call assert_true(nrots > 8, 'polar grid has rotations')
        allocate(scores(nrots), raw_losses(nrots))
        ! (a) the vector scoring route and the scalar discrete route share one loss: score = exp(-raw loss)
        call b%pftc%gen_objfun_vals(1, 1, [0.0_sp, 0.0_sp], scores)
        call raw_euclid_losses(b, [0.d0, 0.d0], raw_losses)
        max_legacy = 0.d0
        do irot = 1, nrots
            max_legacy = max(max_legacy, abs(real(scores(irot),dp) - exp(-raw_losses(irot))))
        enddo
        tol = 5.0d-4 * (1.d0 + maxval(abs(raw_losses)))
        call assert_true(max_legacy <= tol, 'gen_objfun_vals = exp(-gen_raw_euclid_grad_for_rot_8) at every angle')
        ! (b) the continuous evaluator at integer angles equals the discrete reference
        igrid = minloc(raw_losses, dim=1)
        irots = [igrid, modulo(igrid-1+nrots/3, nrots)+1, modulo(igrid-1+(2*nrots)/3, nrots)+1]
        parity_err   = 0.d0
        parity_scale = 0.d0
        finite       = .true.
        do j = 1, 3
            do m = 1, 3
                call b%pftc%gen_raw_euclid_grad_at_angle(1, 1, PARITY_SHIFTS(:,m), real(irots(j),dp), f_cont, g_cont)
                call b%pftc%gen_raw_euclid_grad_for_rot_8(1, 1, PARITY_SHIFTS(:,m), irots(j), f_disc, g_disc)
                finite = finite .and. ieee_is_finite(f_cont) .and. all(ieee_is_finite(g_cont)) .and. &
                    &ieee_is_finite(f_disc) .and. all(ieee_is_finite(g_disc))
                parity_err   = max(parity_err, abs(f_cont-f_disc), abs(g_cont(1)-g_disc(1)), abs(g_cont(2)-g_disc(2)))
                parity_scale = max(parity_scale, abs(f_disc), maxval(abs(g_disc)))
            enddo
        enddo
        call assert_true(finite, 'continuous and discrete evaluators are finite at grid angles')
        call assert_true(parity_err <= GRAD_FD_RTOL*max(1.d0, parity_scale), &
            &'continuous evaluator equals the discrete reference (loss and x/y gradient) at grid angles')
        ! (c) analytic gradient against central differences
        call gradient_probe_set(b, OBJ_EUCLID, igrid, 'euclid')
        ! (d) seed parity: the joint route's discrete selection is one alternating-search callback at the seed
        seed = [0.5, -0.25]
        call b%pftc%gen_objfun_vals(1, 1, seed, scores)
        expected_irot = maxloc(scores, dim=1)
        joint_limits(1:2,1) = -1.; joint_limits(1:2,2) = 1.
        joint_limits(3,:)   = [1.-2., real(nrots)+2.]
        call joint_search%new_joint(b, joint_limits, 100)
        call joint_search%set_indices(1, 1)
        call joint_search%select_best_discrete_angle(seed, selected, corr)
        call assert_false(joint_search%does_opt_angle(), 'joint seed selector does not attach the alternating-search callback')
        call assert_int(expected_irot, selected, 'joint seed selector reproduces the callback index at the x/y seed')
        call assert_true(abs(corr - scores(expected_irot)) <= 5.e-6, 'joint seed selector reproduces the callback score')
        call joint_search%kill
        ! (e) recovery: the fixed (grid-angle) shift search, then the joint solve from the grid seed
        limits(:,1) = -TRS; limits(:,2) = TRS
        call fixed_search%new_fixed(b, limits, maxits=16)
        call fixed_search%set_indices(1, 1)
        irot_fixed = igrid
        cxy = fixed_search%minimize(irot_fixed, sh_rot=.false., xy_in=[0.,0.])
        call assert_true(irot_fixed > 0, 'fixed-angle shift search accepts a solution')
        call fixed_search%kill
        call b%pftc%gen_raw_euclid_grad_at_angle(1, 1, [0.d0,0.d0], real(igrid,dp), grid_loss, g3)
        joint_limits(:,1) = [-TRS, -TRS, real(igrid)-2.]
        joint_limits(:,2) = [ TRS,  TRS, real(igrid)+2.]
        call joint_search%new_joint(b, joint_limits, 100)
        call joint_search%set_indices(1, 1)
        joint_index = igrid
        cxy = joint_search%minimize_joint(joint_index, [0.,0.], sh_rot=.false., rotind_frac=joint_coord, &
            &evaluation_valid=valid, improved=improved, initial_cost_out=initial_loss, irot_in=igrid)
        call assert_true(valid, 'joint evaluation from the grid seed is valid')
        call assert_true(improved .and. joint_index > 0, 'joint solve improves on the grid seed')
        recovered = real(cxy(2:3),dp)
        call b%pftc%gen_raw_euclid_grad_at_angle(1, 1, recovered, joint_coord, joint_loss, g3)
        call joint_search%kill
        theta    = real(TRUTH_ANGLE,dp) * acos(-1.d0) / 180.d0
        expected = [cos(theta)*real(TRUTH_SHIFT(1),dp) - sin(theta)*real(TRUTH_SHIFT(2),dp), &
                   &sin(theta)*real(TRUTH_SHIFT(1),dp) + cos(theta)*real(TRUTH_SHIFT(2),dp)]
        grid_angle_err  = angular_error(angle_of(b%pftc, real(igrid,dp)), -real(TRUTH_ANGLE,dp))
        joint_angle_err = angular_error(angle_of(b%pftc, joint_coord),    -real(TRUTH_ANGLE,dp))
        shift_rms       = sqrt(sum((recovered - expected)**2)/2.d0)
        call assert_true(all(ieee_is_finite([grid_loss, joint_loss, initial_loss, joint_angle_err, shift_rms])), &
            &'recovery quantities are finite')
        call assert_true(abs(initial_loss - grid_loss) <= 16.d0*1.d-8*max(1.d0, abs(grid_loss), abs(joint_loss)), &
            &'the joint seed cost is the grid objective')
        call assert_true(joint_loss <= grid_loss + 1.d-8*max(1.d0, abs(grid_loss), abs(joint_loss)), &
            &'the joint solve does not worsen the objective')
        call assert_true(joint_angle_err < grid_angle_err - 1.d-4, 'the joint solve improves the angle over the grid')
        call assert_true(shift_rms <= 0.25d0, 'the joint solve recovers the known shift within 0.25 px rms')
        write(*,'(A,3F9.4)') '  grid/joint angle error (deg), shift rms (px): ', grid_angle_err, joint_angle_err, shift_rms
        ! A translation-only loop uses this same float32 objective with a collapsed
        ! angular bound, including a non-grid in-plane angle.
        corr = modulo(-TRUTH_ANGLE,360.) / b%pftc%get_dang() + 1.
        joint_limits(3,:) = corr
        call joint_search%new_joint(b, joint_limits, 100)
        call joint_search%set_indices(1, 1)
        cxy = joint_search%minimize_joint(joint_index, [0.,0.], sh_rot=.false., rotind_frac=joint_coord, &
            &evaluation_valid=valid, improved=improved, irot_in=igrid, rotind_seed=corr)
        call assert_true(valid .and. improved, 'translation-only joint objective improves the shifted seed')
        call assert_true(abs(joint_coord-real(corr,dp)) < 1.d-6, 'a collapsed angular bound holds the fractional angle')
        call assert_true(sqrt(sum((real(cxy(2:3),dp)-expected)**2)/2.d0) <= 0.25d0, &
            &'translation-only joint objective recovers the planted shift within 0.25 px rms')
        call joint_search%kill
        ! (f) stress: cavgs-like near-noiseless shell-dependent sigma2; assigning the spectra refreshes the
        !     shell weights and the memoised self-terms (memoize_sigma2_weights), then re-memoising changes nothing
        do k = p%kfromto(1), p%kfromto(2)
            sigma2_fixture(k,:) = 1.e-4_sp / real(k,sp)
        enddo
        call b%pftc%assign_sigma2_noise(sigma2_fixture)
        call series_floor_scan(b, igrid, series_min, stale_parity)
        call b%pftc%gen_objfun_vals(1, 1, [1.7_sp, -2.3_sp], scores)
        call assert_true(ieee_is_finite(series_min) .and. series_min > -GRAD_FD_RTOL, &
            &'loss series stays non-negative under near-noiseless sigma2 with stale square sums')
        call assert_true(all(ieee_is_finite(scores)) .and. minval(scores) >= 0._sp .and. maxval(scores) <= 1._sp, &
            &'scores stay in [0,1] under near-noiseless sigma2')
        call b%pftc%memoize_sqsum_ptcl(1)
        call series_floor_scan(b, igrid, series_min, fresh_parity)
        call assert_true(series_min > -GRAD_FD_RTOL, 'loss series stays non-negative after re-memoising')
        call assert_true(fresh_parity <= GRAD_FD_RTOL, 'continuous and discrete losses agree at grid angles under stress')
        call kill_fixture(b)
    end subroutine test_euclid_routes_and_recovery

    !> dense scan of the joint objective over the searched (shift, fractional angle) domain
    subroutine series_floor_scan( b, igrid, series_min, parity_max )
        type(builder), intent(inout) :: b
        integer,       intent(in)    :: igrid
        real(dp),      intent(out)   :: series_min, parity_max
        real(dp) :: f, g(3), f_disc, g_disc(2), shift(2)
        integer  :: ish, jsh, ith
        series_min = huge(0.d0)
        parity_max = 0.d0
        do ish = -1, 1
            do jsh = -1, 1
                shift = [real(ish,dp)*1.25d0, real(jsh,dp)*1.25d0]
                do ith = -20, 20
                    call b%pftc%gen_raw_euclid_grad_at_angle(1, 1, shift, real(igrid,dp) + real(ith,dp)*0.1d0, f, g)
                    series_min = min(series_min, f)
                enddo
                call b%pftc%gen_raw_euclid_grad_at_angle(1, 1, shift, real(igrid,dp), f, g)
                call b%pftc%gen_raw_euclid_grad_for_rot_8(1, 1, shift, igrid, f_disc, g_disc)
                parity_max = max(parity_max, abs(f - f_disc))
            enddo
        enddo
    end subroutine series_floor_scan

    !> the wrap-around angle with a hard mask edge at the full band, and the zero angle
    subroutine test_euclid_band_edges()
        type(builder),    target      :: b
        type(parameters), target      :: p
        real(dp),         allocatable :: raw_losses(:)
        real(dp)                      :: f, g(3)
        integer                       :: nrots, igrid
        write(*,'(A)') 'test_euclid_band_edges'
        ! full band, hard edge, truth just below 360
        call build_fixture(b, p, OBJ_EUCLID, LP_FULL, 359.375, [0.,0.], .true.)
        nrots = b%pftc%get_nrots()
        allocate(raw_losses(nrots))
        call raw_euclid_losses(b, [0.d0,0.d0], raw_losses)
        igrid = minloc(raw_losses, dim=1)
        call assert_true(all(ieee_is_finite(raw_losses)), 'full-band losses are finite')
        call assert_true(angular_error(angle_of(b%pftc, real(igrid,dp)), -359.375d0) <= 1.5d0*real(b%pftc%get_dang(),dp), &
            &'the grid selection is within one step of the wrapped truth angle')
        call gradient_probe_set(b, OBJ_EUCLID, igrid, 'euclid full band')
        call b%pftc%gen_raw_euclid_grad_at_angle(1, 1, [0.d0,0.d0], real(igrid,dp) - 0.5d0, f, g)
        call assert_true(ieee_is_finite(f) .and. all(ieee_is_finite(g)), 'fractional angle across the wrap is finite')
        call kill_fixture(b)
        deallocate(raw_losses)
        ! zero truth angle, low band
        call build_fixture(b, p, OBJ_EUCLID, LP_LOW, 0., [0.,0.], .false.)
        nrots = b%pftc%get_nrots()
        allocate(raw_losses(nrots))
        call raw_euclid_losses(b, [0.d0,0.d0], raw_losses)
        igrid = minloc(raw_losses, dim=1)
        call assert_int(1, igrid, 'an unrotated, unshifted particle selects the first grid angle')
        call assert_true(raw_losses(1) <= 1.d-3*max(1.d0, maxval(raw_losses)), 'the loss vanishes at the truth pose')
        call gradient_probe_set(b, OBJ_EUCLID, igrid, 'euclid zero angle')
        call kill_fixture(b)
    end subroutine test_euclid_band_edges

    !> cc: grid identity, gradient, and the finite penalty for an undefined denominator
    subroutine test_cc_evaluator()
        type(builder),    target      :: b
        type(parameters), target      :: p
        real(sp),         allocatable :: scores(:)
        complex(sp),      allocatable :: zero_pft(:,:)
        real(dp)                      :: f, grad(3)
        integer                       :: nrots, igrid
        write(*,'(A)') 'test_cc_evaluator'
        call build_fixture(b, p, OBJ_CC, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false.)
        nrots = b%pftc%get_nrots()
        allocate(scores(nrots))
        call grid_identity(b, OBJ_CC, nrots, 'cc')
        call b%pftc%gen_objfun_vals(1, 1, [0._sp,0._sp], scores)
        igrid = maxloc(scores, dim=1)
        call gradient_probe_set(b, OBJ_CC, igrid, 'cc')
        ! a zero reference gives an identically zero denominator series at every angle:
        ! the evaluator must return a finite loss above the physical range (> 1) with a
        ! zero gradient, so such a pose can never beat a seed (run last: destroys the reference)
        zero_pft = b%pftc%allocate_pft()
        zero_pft = cmplx(0._sp, 0._sp, kind=sp)
        call b%pftc%set_ref_pft(1, zero_pft, iseven=.true.)
        call b%pftc%memoize_refs
        call b%pftc%gen_corr_grad_at_angle(1, 1, [0.d0,0.d0], real(igrid,dp) + 0.3d0, f, grad)
        call assert_true(ieee_is_finite(f) .and. all(ieee_is_finite(grad)), 'degenerate denominator gives finite output')
        call assert_true(f > 1.d0, 'degenerate denominator gives the penalty loss (> 1)')
        call assert_true(all(grad == 0.d0), 'degenerate denominator gives a zero gradient')
        call kill_fixture(b)
    end subroutine test_cc_evaluator

    !> strategy2D_srch refines continuously, with a joint optimiser that solves, only under inpl_cont=yes and
    !! always keeps the alternating seed-search angle update (selection parity)
    subroutine test_strategy2D_route_flags()
        type(builder),    target :: b
        type(parameters), target :: p
        type(strategy2D_srch)    :: srch
        type(strategy2D_spec)    :: spec
        type(pftc_shsrch_grad)   :: alternating
        real                     :: limits(2,2)
        write(*,'(A)') 'test_strategy2D_route_flags'
        call build_fixture(b, p, OBJ_EUCLID, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false.)
        limits(:,1) = -1.; limits(:,2) = 1.
        call alternating%new_alternating(b, limits)
        call alternating%kill
        spec%iptcl       = 1
        spec%iptcl_batch = 1
        spec%iptcl_map   = 1
        ! the window search: under the key the classic modes seed nothing (the polar shift map, ruling 20)
        p%l_centring        = .false.
        p%l_prob_align_mode = .false.
        p%inpl_cont         = 'no'
        call srch%new(p, spec, b)
        call assert_false(srch%uses_continuous_refinement(), 'inpl_cont=no: no continuous refinement')
        call assert_true(srch%grad_shsrch_first_obj%does_opt_angle(), 'inpl_cont=no: alternating seed search updates the angle')
        call srch%kill
        p%inpl_cont = 'yes'
        call srch%new(p, spec, b)
        call assert_true(srch%uses_continuous_refinement(), 'inpl_cont=yes: continuous refinement')
        call assert_true(joint_solve_valid(), 'inpl_cont=yes: joint optimiser constructed (a valid joint solve)')
        call assert_true(srch%grad_shsrch_first_obj%does_opt_angle(), &
            &'inpl_cont=yes: alternating seed search still updates the angle (selection parity)')
        call srch%kill
        p%l_prob_align_mode = .true.
        call srch%new(p, spec, b)
        call assert_true(srch%uses_continuous_refinement(), 'probabilistic route: continuous refinement of the selected candidate')
        call assert_true(joint_solve_valid(), 'probabilistic route: joint optimiser constructed (a valid joint solve)')
        call srch%kill
        p%l_prob_align_mode = .false.
        p%inpl_cont         = 'no'
        call kill_fixture(b)

    contains

        !> the search's joint optimiser solves from the first grid cell, by the calls of the committed pose's refinement
        !! (minimize_joint stops on an optimiser that is not a joint one)
        logical function joint_solve_valid()
            real     :: cxy(3)
            real(dp) :: rotind_frac
            integer  :: irot
            call srch%joint_inpl_optimizer%set_indices(1, 1)
            cxy = srch%joint_inpl_optimizer%minimize_joint(irot, [0.,0.], sh_rot=.true., rotind_frac=rotind_frac, &
                &evaluation_valid=joint_solve_valid, irot_in=1)
        end function joint_solve_valid

    end subroutine test_strategy2D_route_flags

    !> A planted optimum inside the square but outside the disk must retain a scored seed at both stages.
    subroutine test_disk_refinement_boundaries()
        use simple_strategy2D_alloc, only: s2D
        class(builder),         allocatable, target :: b
        class(parameters),      allocatable, target :: p
        class(strategy2D_srch), allocatable         :: route
        class(pftc_shsrch_grad), allocatable        :: cell, joint
        type(strategy2D_spec)                      :: spec
        real, parameter :: RADIUS = 3., SEED(2) = [1.8, 1.8], PLANTED(2) = [2.5, 2.5]
        real, parameter :: SCORE_TOL = 5.e-5 ! single-precision polar sums versus the double-precision joint objective
        real, allocatable :: scores(:)
        real    :: lims(2,2), jlims(3,2), free_pose(3), disk_pose(3), inside_pose(3), rim_pose(3), seed_score, seed_sh(2)
        real(dp) :: rotind, seed_cost, grad(3)
        integer  :: irot, seed_rot, mode
        logical  :: refined, valid, improved, had_schedule, saved_schedule
        logical  :: attempted, l_improved, no_improvement, invalid
        write(*,'(A)') 'test_disk_refinement_boundaries'
        allocate(b, p, route, cell, joint)
        call build_fixture(b, p, OBJ_EUCLID, LP_LOW, 0., PLANTED, .false.)
        allocate(scores(b%pftc%get_nrots()))
        call b%pftc%gen_objfun_vals(1, 1, SEED, scores)
        seed_rot   = maxloc(scores, dim=1)
        seed_score = scores(seed_rot)
        seed_sh    = shift_ref2ptcl(SEED, b%pftc%get_rot(seed_rot))
        lims(:,1) = -RADIUS
        lims(:,2) =  RADIUS
        call cell%new_alternating(b, lims, maxits=100)
        call cell%set_indices(1, 1)
        irot = seed_rot
        call cell%minimize_in_cell(irot, SEED, 0.9, free_pose, refined)
        call assert_true(refined, 'the planted cell refinement improves on the stored shift')
        call assert_true(norm2(free_pose(2:3)) > RADIUS + 0.2, 'negative control: rectangular cell refinement escapes the disk')
        call assert_true(abs(norm2(free_pose(2:3)) - norm2(PLANTED)) < 0.1, 'cell refinement recovers the independently planted magnitude')
        irot = seed_rot
        call cell%minimize_in_cell(irot, SEED, 0.9, disk_pose, refined, disk_radius=RADIUS)
        call assert_int(seed_rot, irot, 'disk rejection retains the coarse cell at its best grid rotation')
        call assert_true(all(abs(disk_pose(2:3) - seed_sh) < 1.e-6), 'disk rejection retains the coarse cell without projecting it')
        call assert_true(abs(disk_pose(1) - seed_score) < SCORE_TOL, 'the retained cell carries its own score')
        irot = seed_rot
        call cell%minimize_in_cell(irot, SEED, 0.9, inside_pose, refined, disk_radius=4.)
        call assert_true(all(abs(inside_pose - free_pose) < 1.e-6), 'an improving cell refinement inside the disk is unchanged')
        call assert_int(1, int(cell%get_disk_rejects()), 'the cell search counts its one disk rejection')
        ! the origin's best given by the caller (the dense table's row, origin_corr) in place of the scan: the scan's
        ! own value gives the scan's result bit for bit; a value above the refinement keeps the stored shift's row
        call b%pftc%gen_objfun_vals(1, 1, [0.,0.], scores)
        irot = seed_rot
        call cell%minimize_in_cell(irot, SEED, 0.9, inside_pose, refined, origin_corr=maxval(scores))
        call assert_true(refined, 'the origin''s best from the caller decides as the scan did')
        call assert_true(all(transfer(inside_pose, 0, 3) == transfer(free_pose, 0, 3)), &
            &'the origin''s best from the caller leaves the refinement bit for bit')
        irot = seed_rot
        call cell%minimize_in_cell(irot, SEED, 0.9, inside_pose, refined, origin_corr=free_pose(1) + 1.e-3)
        call assert_false(refined, 'negative control: an origin above the refinement keeps the stored shift''s row')
        call cell%kill
        jlims(1:2,:) = lims
        jlims(3,:) = [-1., real(b%pftc%get_nrots())+2.]
        call joint%new_joint(b, jlims, 100)
        call joint%set_indices(1, 1)
        free_pose = joint%minimize_joint(irot, SEED, sh_rot=.true., rotind_frac=rotind, &
            &evaluation_valid=valid, improved=improved, irot_in=seed_rot)
        call assert_true(valid .and. improved, 'the planted joint solve is valid and improves on the seed')
        call assert_true(norm2(free_pose(2:3)) > RADIUS + 0.2, 'negative control: joint refinement escapes the disk inside the square')
        disk_pose = joint%minimize_joint(irot, SEED, sh_rot=.true., rotind_frac=rotind, &
            &evaluation_valid=valid, improved=improved, irot_in=seed_rot, disk_radius=RADIUS)
        ! the disk is a bound like the box's: the out-of-disk solution is a valid solve demoted to its seed
        call assert_true(valid, 'an out-of-disk joint result is a valid solve')
        call assert_false(improved, 'the out-of-disk joint result is demoted, not committed as an improvement')
        call assert_int(seed_rot, irot, 'the demoted joint result retains the seed angle')
        ! Exact equality checks an untouched fallback coordinate, not numerical agreement.
        call assert_true(rotind == real(seed_rot,dp), 'the demoted joint result retains the seed fractional coordinate')
        call assert_true(all(abs(disk_pose(2:3) - seed_sh) < 1.e-6), 'the demoted joint result retains the seed shift')
        call b%pftc%gen_raw_euclid_grad_at_angle(1, 1, real(SEED,dp), real(seed_rot,dp), seed_cost, grad)
        call assert_true(abs(disk_pose(1) - real(exp(-seed_cost))) < SCORE_TOL, 'the demoted joint result carries the seed objective')
        call assert_int(1, int(joint%get_disk_rejects()), 'the joint search counts its disk demotion')
        inside_pose = joint%minimize_joint(irot, SEED, sh_rot=.true., rotind_frac=rotind, &
            &evaluation_valid=valid, improved=improved, irot_in=seed_rot, disk_radius=4.)
        call assert_true(valid .and. improved, 'an improving joint result inside the disk is accepted')
        call assert_true(all(abs(inside_pose - free_pose) < 1.e-6), 'the accepted joint pose and score are unchanged')
        ! a solution inside the disk but at its rim is pinned there, as at a box bound
        rim_pose = joint%minimize_joint(irot, SEED, sh_rot=.true., rotind_frac=rotind, &
            &evaluation_valid=valid, improved=improved, irot_in=seed_rot, disk_radius=1.001*norm2(free_pose(2:3)))
        call assert_true(valid .and. .not. improved, 'a joint result at the disk rim is demoted to its seed')
        call assert_true(all(abs(rim_pose(2:3) - seed_sh) < 1.e-6), 'the rim-pinned joint result retains the seed shift')
        call assert_int(2, int(joint%get_disk_rejects()), 'the joint search counts the rim demotion')
        call joint%kill
        ! The real 2D caller supplies the disk only for a disk search, independently of the accumulated shift.
        p%ncls = p%nspace
        p%trs = RADIUS
        p%shift_sigma = RADIUS * p%smpd / 3.
        p%l_prob_align_mode = .true.
        p%l_centring = .true.
        call b%spproj_field%set_shift(1, [8., -6.])
        spec%iptcl = 1
        spec%iptcl_batch = 1
        spec%iptcl_map = 1
        had_schedule = allocated(s2D%do_inplsrch)
        saved_schedule = .false.
        if( had_schedule )then
            saved_schedule = s2D%do_inplsrch(1)
        else
            allocate(s2D%do_inplsrch(1))
        endif
        s2D%do_inplsrch(1) = .true.
        call route%new(p, spec, b)
        ! Reuse one optimizer for an uncentred disk, a narrow window and a widened-prior disk.
        do mode = 1, 3
            call b%spproj_field%set(1, 'shsig', -1.)
            if( mode == 2 ) call b%spproj_field%set(1, 'shsig', 0.)
            if( mode == 3 ) call b%spproj_field%set(1, 'shsig', p%trs)
            route%best_class = 1
            route%best_rot   = seed_rot
            route%best_corr  = seed_score
            route%best_shvec = seed_sh
            route%has_continuous_e3 = .false.
            call route%refine_selected_continuously
            if( mode == 2 )then
                call assert_true(norm2(route%best_shvec) > RADIUS + 0.2, '2D local windows retain rectangular shift bounds')
            else
                ! the demoted solve commits the incoming cell re-scored by the joint objective
                call route%get_continuous_route_status(attempted, l_improved, no_improvement, invalid)
                call assert_true(attempted .and. no_improvement .and. .not. invalid, '2D disk demotion is a non-improving solve')
                call assert_true(all(abs(route%best_shvec - seed_sh) < 1.e-5), '2D disk demotion retains the incoming shift')
                call assert_int(seed_rot, route%best_rot, '2D disk demotion retains the incoming grid angle')
                call assert_true(abs(route%best_corr - seed_score) < SCORE_TOL, '2D disk demotion carries the incoming score')
                call assert_false(route%has_continuous_e3, '2D disk demotion cannot publish a fractional angle')
            endif
        enddo
        call route%kill
        if( had_schedule )then
            s2D%do_inplsrch(1) = saved_schedule
        else
            deallocate(s2D%do_inplsrch)
        endif
        call kill_fixture(b)
    end subroutine test_disk_refinement_boundaries

    !> The probabilistic 2D search of a particle whose row had no valid distance (the table committed nothing): with
    !! a populated stored class nothing is written, so class, angle, shift and score stay bit for bit; at a fresh
    !! start, where no stored class exists, the populated class the search picks for any particle without one is
    !! committed with the fresh start's zero shift
    subroutine test_strategy2D_prob_invalid_row()
        use simple_strategy2D_alloc, only: s2D, clean_strategy2D
        use simple_strategy2D_prob,  only: strategy2D_prob
        use simple_eul_prob_tab2D,   only: eul_prob_tab2D
        use simple_type_defs,        only: ptcl_ref
        !$ use omp_lib,              only: omp_get_max_threads
        class(builder),         allocatable, target :: b
        class(parameters),      allocatable, target :: p
        type(eul_prob_tab2D),   target              :: tab
        type(strategy2D_spec)                       :: spec
        class(strategy2D_prob), allocatable         :: srch
        real    :: e3_before, sh_before(2), corr_before
        integer :: nteam, icls
        write(*,'(A)') 'test_strategy2D_prob_invalid_row'
        allocate(b, p)
        call build_fixture(b, p, OBJ_EUCLID, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false.)
        p%ncls              = p%nspace
        p%l_prob_align_mode = .true.
        p%l_centring        = .false.
        p%inpl_cont         = 'no'
        nteam = 1
        !$ nteam = omp_get_max_threads()
        call clean_strategy2D
        allocate(s2D%cls_pops(p%ncls), source=10)
        allocate(s2D%class_space_corrs(p%ncls,nteam), s2D%class_space_best0(p%ncls,nteam), s2D%class_space_inplinds(p%ncls,nteam))
        allocate(s2D%do_inplsrch(1), source=.false.)
        allocate(tab%assgn_map(1))
        tab%assgn_map(1) = ptcl_ref(pind=1, dist=huge(1.))
        spec%eulprob_obj_part2D => tab
        spec%iptcl       = 1
        spec%iptcl_batch = 1
        spec%iptcl_map   = 1
        allocate(srch)
        ! a populated stored class: nothing written
        p%continue = 'yes'
        call b%spproj_field%set_state(1, 1)
        call b%spproj_field%set(1, 'class', 2.)
        call b%spproj_field%e3set(1, 37.25)
        call b%spproj_field%set_shift(1, [0.75, -0.5])
        call b%spproj_field%set(1, 'corr', 0.125)
        e3_before   = b%spproj_field%e3get(1)
        sh_before   = b%spproj_field%get_2Dshift(1)
        corr_before = b%spproj_field%get(1, 'corr')
        call srch%new(p, spec, b)
        call srch%srch(b%spproj_field)
        call assert_int(2, nint(b%spproj_field%get(1,'class')), 'invalid 2D row: the stored class stands')
        call assert_true(b%spproj_field%e3get(1) == e3_before .and. all(b%spproj_field%get_2Dshift(1) == sh_before) .and. &
            &b%spproj_field%get(1,'corr') == corr_before, 'invalid 2D row: angle, shift and score stand bit for bit')
        call srch%kill
        ! a fresh start: no stored class, so the search's populated pick with the fresh start's zero shift
        p%continue   = 'no'
        p%startit    = 1
        p%which_iter = 1
        call srch%new(p, spec, b)
        call srch%srch(b%spproj_field)
        icls = nint(b%spproj_field%get(1,'class'))
        call assert_true(icls >= 1 .and. icls <= p%ncls, 'invalid 2D row at a fresh start: a populated class is committed')
        call assert_true(all(b%spproj_field%get_2Dshift(1) == 0.), 'invalid 2D row at a fresh start: the zero shift')
        call srch%kill
        deallocate(srch, tab%assgn_map)
        call clean_strategy2D
        p%l_prob_align_mode = .false.
        call kill_fixture(b)
        deallocate(b, p)
    end subroutine test_strategy2D_prob_invalid_row

    !> The dense 3D table's map path (shift_sigma > 0, the disk) for a particle whose row has no valid distance: with
    !! its prepared image not a number every distance of its row is invalid, and the fill neither screens nor refines
    !! it (no screen, no minimisation, no refined entry), where the shift screen would otherwise pool nearly the whole
    !! bank for an assignment that discards it; the same fill of the valid particle screens and refines, so the path
    !! is the one exercised
    subroutine test_map_path_invalid_row()
        use simple_eul_prob_tab, only: eul_prob_tab
        integer,           parameter           :: NREFS_MP = 8, NPTCLS_FIELD = 6, PROJS_NS_MP = 2
        class(builder),    allocatable, target :: b
        class(parameters), allocatable, target :: p
        type(eul_prob_tab)                     :: tab
        complex(sp),       allocatable         :: pft(:,:)
        integer                                :: i, pdim(3)
        logical                                :: l_invalid
        write(*,'(A)') 'test_map_path_invalid_row'
        allocate(b, p)
        call build_fixture(b, p, OBJ_EUCLID, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false., nrefs=NREFS_MP)
        p%l_doshift     = .true.
        p%l_shift_prior = .false.
        p%l_centring    = .true.
        p%shift_sigma   = 1.5 * p%smpd
        ! a state the table counts as populated (above its minimum population of 5); the calculator holds particle 1
        ! only, not yet centred (the disk)
        call b%spproj_field%new(NPTCLS_FIELD, is_ptcl=.true.)
        do i = 1, NPTCLS_FIELD
            call b%spproj_field%set_state(i, 1)
            call b%spproj_field%set(i, 'shsig', -1.)
        enddo
        call fill_one(l_invalid)
        call assert_false(l_invalid, 'map path: the valid particle''s row holds valid distances')
        call assert_true(tab%fill_profile%screens > 0_int64, 'map path: the valid particle is screened')
        call assert_true(tab%fill_profile%minimize_calls > 0_int64, 'map path: the valid particle''s screen is refined')
        call tab%kill
        ! the particle's prepared image not a number
        pdim = b%pftc%get_pdim_interp()
        allocate(pft(pdim(1),pdim(2):pdim(3)), source=cmplx(ieee_value(1._sp, ieee_quiet_nan), 0._sp, kind=sp))
        call b%pftc%set_ptcl_pft(1, pft)
        call b%pftc%memoize_ptcls
        call b%pftc%memoize_sqsum_ptcl(1)
        call fill_one(l_invalid)
        call assert_true(l_invalid, 'map path: the broken particle''s row holds no valid distance')
        call assert_true(tab%fill_profile%screens == 0_int64, 'map path: the broken particle is not screened')
        call assert_true(tab%fill_profile%minimize_calls == 0_int64, 'map path: the broken particle is not refined')
        call assert_int(0, tab%batch_nrefined(1), 'map path: the broken particle has no refined entry')
        call tab%kill
        deallocate(pft)
        call kill_fixture(b)

    contains

        !> particle 1's fill on a new table of the iteration model PROJS_NS_MP; whether its row holds no valid distance
        subroutine fill_one( l_inv )
            logical, intent(out) :: l_inv
            call tab%new_pipeline(p, b, [1])
            call tab%set_iteration_model(PROJS_NS_MP, 0.)
            call tab%fill_tab_range(1, 1)
            l_inv = .not. any(ieee_is_finite(tab%batch_rows(:,1)%dist) .and. tab%batch_rows(:,1)%dist < 0.1 * huge(1.))
        end subroutine fill_one

    end subroutine test_map_path_invalid_row

    ! ---- quadratic shift step from the coarse grid (multi-state table) -------

    !> the pure step: exact recovery of a quadratic's stationary point, and each guard that refuses a fit
    subroutine test_grid_fit_step()
        real(dp), parameter :: HESS(2,2) = reshape([2.d0, 0.5d0, 0.5d0, 1.5d0], [2,2])
        real(dp)            :: v(-1:1,-1:1), da, db
        integer             :: ia, ib, reason
        write(*,'(A)') 'test_grid_fit_step'
        ! an exact quadratic with its stationary point inside the centre cell
        call fill_quadratic([0.3d0, -0.2d0], v)
        call fit_quadratic_step(v, da, db, reason)
        call assert_int(0, reason, 'an exact quadratic is accepted')
        call assert_true(abs(da - 0.3d0) <= 1.d-10 .and. abs(db + 0.2d0) <= 1.d-10, &
            &'the stationary point of an exact quadratic is recovered (1e-10 grid units)')
        ! a stationary point outside the centre cell
        call fill_quadratic([0.8d0, 0.d0], v)
        call fit_quadratic_step(v, da, db, reason)
        call assert_int(FIT_STEP, reason, 'a stationary point outside the centre cell is refused')
        ! not positive definite: a maximum, a saddle, a plane
        do ia = -1,1
            do ib = -1,1
                v(ia,ib) = -real(ia*ia + ib*ib, dp)
            enddo
        enddo
        call fit_quadratic_step(v, da, db, reason)
        call assert_int(FIT_CURVATURE, reason, 'a maximum is refused')
        do ia = -1,1
            do ib = -1,1
                v(ia,ib) = real(ia*ia - ib*ib, dp)
            enddo
        enddo
        call fit_quadratic_step(v, da, db, reason)
        call assert_int(FIT_CURVATURE, reason, 'a saddle is refused')
        do ia = -1,1
            do ib = -1,1
                v(ia,ib) = 0.3d0 * real(ia, dp)
            enddo
        enddo
        call fit_quadratic_step(v, da, db, reason)
        call assert_int(FIT_CURVATURE, reason, 'a plane is refused')
        ! ill conditioned: eigenvalue ratio 1e-3, below the 1e-2 floor
        do ia = -1,1
            do ib = -1,1
                v(ia,ib) = real(ia*ia, dp) + 1.d-3 * real(ib*ib, dp)
            enddo
        enddo
        call fit_quadratic_step(v, da, db, reason)
        call assert_int(FIT_CURVATURE, reason, 'an ill-conditioned curvature is refused')
        ! the stencil exists away from the edge of the 5 x 5 lattice only
        call assert_true(grid_stencil_exists(3,3) .and. grid_stencil_exists(2,2) .and. grid_stencil_exists(4,4), &
            &'interior grid points have a full stencil')
        call assert_false(grid_stencil_exists(1,3) .or. grid_stencil_exists(5,3) .or. grid_stencil_exists(3,1) .or. &
            &grid_stencil_exists(3,5), 'edge grid points have none')

    contains

        subroutine fill_quadratic( x0, vv )
            real(dp), intent(in)  :: x0(2)
            real(dp), intent(out) :: vv(-1:1,-1:1)
            real(dp) :: d(2)
            integer  :: i, j
            do i = -1,1
                do j = -1,1
                    d = [real(i,dp), real(j,dp)] - x0
                    vv(i,j) = 7.d0 + 0.5d0 * dot_product(d, matmul(HESS, d))
                enddo
            enddo
        end subroutine fill_quadratic

    end subroutine test_grid_fit_step

    !> grid_fit against the L-BFGS-B path from the same grid on the phantom: a kept fit is within 0.2 px of its
    !! shift, a fallback and the option off are bit-identical to it. The printed counts say why a case did not fit.
    subroutine test_grid_fit_search()
        integer :: icase
        write(*,'(A)') 'test_grid_fit_search'
        do icase = 1, 3
            call grid_fit_case(icase)
        enddo

    contains

        !> one phantom fixture per call, so the builder and parameters are fresh every time
        subroutine grid_fit_case( icase_loc )
            integer, intent(in) :: icase_loc
            real(sp),         parameter :: TRUE_SHIFTS(2,3) = reshape([0.5, 0.3, 1.2, -0.8, 4.6, 0.0], [2,3])
            type(builder),    target    :: b
            type(parameters), target    :: p
            type(pftc_shsrch_grad)      :: base, with_fit, off
            integer(int64)              :: counts(0:5), counts_off(0:5)
            real                        :: limits(2,2), lims_init(2,2), cxy_a(3), cxy_b(3), cxy_c(3)
            integer                     :: irot_a, irot_b, irot_c
            limits(:,1)    = -TRS
            limits(:,2)    =  TRS
            lims_init(:,1) = -SHC_INPL_TRSHWDTH
            lims_init(:,2) =  SHC_INPL_TRSHWDTH
            call build_fixture(b, p, OBJ_EUCLID, LP_LOW, TRUTH_ANGLE, TRUE_SHIFTS(:,icase_loc), .false.)
            call base%new_alternating(b, limits, lims_init=lims_init, maxits=60, coarse_init=.true.)
            call with_fit%new_alternating(b, limits, lims_init=lims_init, maxits=60, coarse_init=.true., grid_fit=.true.)
            call off%new_alternating(b, limits, lims_init=lims_init, maxits=60, coarse_init=.true., grid_fit=.false.)
            call base%set_indices(1, 1)
            call with_fit%set_indices(1, 1)
            call off%set_indices(1, 1)
            irot_a = 1; irot_b = 1; irot_c = 1
            cxy_a = base%minimize(irot_a, sh_rot=.false.)
            cxy_b = with_fit%minimize(irot_b, sh_rot=.false.)
            cxy_c = off%minimize(irot_c, sh_rot=.false.)
            call with_fit%get_fit_profile(counts)
            call off%get_fit_profile(counts_off)
            call assert_int(1, int(sum(counts)), 'each shift search takes exactly one fit decision')
            call assert_true(all(counts_off == 0_int64), 'no fit decisions without the option')
            call assert_true(same_result(irot_c, cxy_c, irot_a, cxy_a), &
                &'option off: identical to the search built without it')
            if( counts(0) == 1_int64 )then
                ! irot = 0 flags a search that found nothing better than zero shift; cxy is then undefined
                if( irot_a > 0 .and. irot_b > 0 )then
                    call assert_true(all(abs(cxy_b(2:3) - cxy_a(2:3)) <= 0.2), &
                        &'a kept fit lies within 0.2 px of the L-BFGS-B shift from the same grid point')
                endif
            else
                call assert_true(same_result(irot_b, cxy_b, irot_a, cxy_a), 'a fallback is identical to the L-BFGS-B path')
            endif
            write(*,'(A,I0,A,6I4)') '  case ', icase_loc, ' fit counts (kept, edge, curvature, step, box, value): ', int(counts)
            write(*,'(A,2F8.3,A,2F8.3)') '  L-BFGS-B shift: ', cxy_a(2:3), '   with fit: ', cxy_b(2:3)
            call base%kill
            call with_fit%kill
            call off%kill
            call kill_fixture(b)
        end subroutine grid_fit_case

        logical function same_result( irot1, cxy1, irot2, cxy2 )
            integer, intent(in) :: irot1, irot2
            real,    intent(in) :: cxy1(3), cxy2(3)
            same_result = irot1 == irot2
            if( same_result .and. irot1 > 0 ) same_result = all(cxy1 == cxy2)
        end function same_result

    end subroutine test_grid_fit_search

    ! ---- particle-frame shifts (the probabilistic tables) ----------------------

    !> the two frame conversions: a quarter turn, the round trip, and a lattice corner that leaves the box
    subroutine test_shift_frames()
        real    :: u(2), s(2), c(2)
        integer :: irot
        write(*,'(A)') 'test_shift_frames'
        u = shift_ref2ptcl([1., 0.], 90.)
        call assert_true(all(abs(u - [0., 1.]) <= 1.e-5), 'a reference-frame shift at 90 degrees is a quarter turn of the particle shift')
        s = shift_ptcl2ref([0., 1.], 90.)
        call assert_true(all(abs(s - [1., 0.]) <= 1.e-5), 'the particle-frame conversion is its inverse')
        s = [1.7, -2.3]
        do irot = 0, 7
            u = shift_ref2ptcl(s, 47.5 * real(irot))
            c = shift_ptcl2ref(u, 47.5 * real(irot))
            call assert_true(all(abs(c - s) <= 1.e-5), 'the round trip is the identity')
            call assert_true(abs(sum(u**2) - sum(s**2)) <= 1.e-4, 'a rotation keeps the length')
        enddo
        ! the corner of the 5 x 5 lattice, 0.8 trs in both axes, is 1.13 trs from the origin
        c = shift_ptcl2ref([0.8 * TRS, 0.8 * TRS], 45.)
        call assert_true(c(1) > TRS, 'a lattice corner can leave the search box: the start is clamped')
    end subroutine test_shift_frames

    !> a bank entry (shifted particle memo) against the direct sum at the reference-frame shift it corresponds to
    !! at every rotation, for both objectives, and the posterior route on the same entry
    subroutine test_particle_bank()
        real(dp),         parameter   :: TODAY_ATOL = 1.d-4 ! both kernels carry the Nyquist bin; a frame error is O(1)
        type(builder),    target      :: b
        type(parameters), target      :: p
        complex(sp),      allocatable :: bank(:,:)
        real(sp),         allocatable :: vals(:), vals_today(:), pvec(:)
        real(dp)                      :: max_err, max_today, direct
        real(sp)                      :: t(2), s(2), dist
        integer                       :: iobj, ish, irot, irot_s, nrots, kfromto(2), irot_seed
        write(*,'(A)') 'test_particle_bank'
        do iobj = OBJ_EUCLID, OBJ_CC
            call build_fixture(b, p, iobj, LP_LOW, TRUTH_ANGLE, [2., -1.5], .false.)
            nrots   = b%pftc%get_nrots()
            kfromto = b%pftc%get_kfromto()
            allocate(bank(2*(kfromto(2)-kfromto(1)+1), b%pftc%get_pftsz()+1), vals(nrots), vals_today(nrots), pvec(nrots))
            max_err   = 0.d0
            max_today = 0.d0
            do ish = 1, size(PROBE_SHIFTS,2)
                t = real(PROBE_SHIFTS(:,ish), sp)
                call b%pftc%memoize_shifted_ptcl(1, t, bank)
                call b%pftc%gen_objfun_vals_bank(1, 1, bank, vals)
                do irot = 1, nrots
                    s = shift_ptcl2ref(t, b%pftc%get_rot(irot))
                    call b%pftc%gen_objfun_vals(1, 1, s, vals_today)
                    direct = direct_reference(iobj, s, irot, vals_today)
                    max_err = max(max_err, abs(real(vals(irot),dp) - direct))
                    max_today = max(max_today, abs(real(vals(irot) - vals_today(irot),dp)))
                enddo
            enddo
            call assert_true(max_err <= IDENTITY_ATOL, &
                &'a bank entry scores every rotation as the reference shifted by its particle shift (direct sum)')
            call assert_true(max_today <= TODAY_ATOL, 'and agrees with the shifted-reference kernel')
            write(*,'(A,I0,A,ES10.2,A,ES10.2)') '  objective ', iobj, ': max |bank - direct| ', max_err, &
                &'   max |bank - shifted-reference kernel| ', max_today
            ! the posterior route (euclid): the bank row is the loss of the same entry at every rotation, and a draw
            ! at a cold temperature takes its best rotation
            if( iobj == OBJ_EUCLID )then
                call b%pftc%gen_euclid_dists_bank(1, 1, bank, pvec)
                call assert_true(maxval(abs(exp(-pvec) - vals)) <= 1.e-4, 'the bank row is -log of the bank values')
                call b%pftc%gen_posterior_val_bank(1, 1, bank, huge(1._sp), dist, irot_s)
                call assert_int(maxloc(vals, dim=1), irot_s, 'the cold posterior draw picks the best rotation of the entry')
                call assert_true(abs(exp(-dist) - vals(irot_s)) <= 1.e-4, 'and reports its loss')
            endif
            ! a seed from the shift search: estimated at irot_seed as a reference shift, held as one particle shift
            irot_seed = nrots / 3
            s = [1.2, -0.8]
            t = shift_ref2ptcl(s, b%pftc%get_rot(irot_seed))
            call b%pftc%memoize_shifted_ptcl(1, t, bank)
            call b%pftc%gen_objfun_vals_bank(1, 1, bank, vals)
            call b%pftc%gen_objfun_vals(1, 1, s, vals_today)
            direct = direct_reference(iobj, s, irot_seed, vals_today)
            call assert_true(abs(real(vals(irot_seed),dp) - direct) <= IDENTITY_ATOL, &
                &'a seed scores at its own rotation exactly as the reference-frame seed')
            call assert_true(abs(vals(irot_seed) - vals_today(irot_seed)) <= TODAY_ATOL, &
                &'and as today''s kernel')
            deallocate(bank, vals, vals_today, pvec)
            call kill_fixture(b)
        enddo

    contains

        !> the reference-frame score at one rotation: the direct sum for Euclid; for cc the direct sum is the
        !! k-weighted correlation, a different objective from the FFT route, so the shifted-reference kernel is the reference
        real(dp) function direct_reference( iobj_loc, s_loc, irot_loc, today_loc )
            integer,  intent(in) :: iobj_loc, irot_loc
            real(sp), intent(in) :: s_loc(2), today_loc(:)
            if( iobj_loc == OBJ_EUCLID )then
                direct_reference = b%pftc%gen_corr_for_rot_8(1, 1, real(s_loc,dp), irot_loc)
            else
                direct_reference = real(today_loc(irot_loc), dp)
            endif
        end function direct_reference

    end subroutine test_particle_bank

    !> the particle-frame grid (multi-state table) on the phantom: option off is bit-identical, the bank is built once per particle, the result
    !! agrees with the reference-frame grid, and the quadratic step works on the lattice
    subroutine test_grid_ptcl_search()
        integer :: icase
        write(*,'(A)') 'test_grid_ptcl_search'
        ! the interior shift and the one next to the box edge
        do icase = 1, 3, 2
            call grid_ptcl_case(icase)
        enddo

    contains

        subroutine grid_ptcl_case( icase_loc )
            integer, intent(in) :: icase_loc
            real(sp),         parameter :: TRUE_SHIFTS(2,3) = reshape([0.5, 0.3, 1.2, -0.8, 4.6, 0.0], [2,3])
            type(builder),    target    :: b
            type(parameters), target    :: p
            type(pftc_shsrch_grad)      :: base, off, ptcl, ptcl_fit
            integer(int64)              :: counts(0:5)
            real                        :: limits(2,2), lims_init(2,2), cxy_a(3), cxy_o(3), cxy_p(3), cxy_f(3)
            integer                     :: irot_a, irot_o, irot_p, irot_f, nrots, drot
            limits(:,1)    = -TRS
            limits(:,2)    =  TRS
            lims_init(:,1) = -SHC_INPL_TRSHWDTH
            lims_init(:,2) =  SHC_INPL_TRSHWDTH
            call build_fixture(b, p, OBJ_EUCLID, LP_LOW, TRUTH_ANGLE, TRUE_SHIFTS(:,icase_loc), .false.)
            nrots = b%pftc%get_nrots()
            call base%new_alternating(b, limits, lims_init=lims_init, maxits=60, coarse_init=.true.)
            call off%new_alternating(b, limits, lims_init=lims_init, maxits=60, coarse_init=.true., grid_ptcl=.false.)
            call ptcl%new_alternating(b, limits, lims_init=lims_init, maxits=60, coarse_init=.true., grid_ptcl=.true.)
            call ptcl_fit%new_alternating(b, limits, lims_init=lims_init, maxits=60, coarse_init=.true., grid_ptcl=.true., &
                &grid_fit=.true.)
            call base%set_indices(1, 1)
            call off%set_indices(1, 1)
            call ptcl%set_indices(1, 1)
            call ptcl_fit%set_indices(1, 1)
            irot_a = 1; irot_o = 1; irot_p = 1; irot_f = 1
            cxy_a = base%minimize(irot_a, sh_rot=.false.)
            cxy_o = off%minimize(irot_o, sh_rot=.false.)
            cxy_p = ptcl%minimize(irot_p, sh_rot=.false.)
            cxy_f = ptcl_fit%minimize(irot_f, sh_rot=.false.)
            call assert_true(irot_o == irot_a, 'option off: same rotation as the search built without it')
            if( irot_o > 0 ) call assert_true(all(cxy_o == cxy_a), 'option off: bit-identical to the search built without it')
            call assert_true(off%get_bank_builds() == 0_int64, 'option off: no shifted particle memos')
            call assert_true(ptcl%get_bank_builds() == 25_int64, 'one memo per lattice point')
            ! a second reference of the same particle reuses the bank
            call ptcl%set_indices(2, 1)
            irot_p = 1
            cxy_p = ptcl%minimize(irot_p, sh_rot=.false.)
            call assert_true(ptcl%get_bank_builds() == 25_int64, 'the bank is built once per particle and shared by its references')
            call ptcl%set_indices(1, 1)
            irot_p = 1
            cxy_p = ptcl%minimize(irot_p, sh_rot=.false.)
            if( irot_a > 0 .and. irot_p > 0 )then
                drot = abs(irot_p - irot_a)
                call assert_true(min(drot, nrots - drot) <= 1, 'the particle-frame grid finds the same rotation')
                call assert_true(all(abs(cxy_p(2:3) - cxy_a(2:3)) <= 0.3), 'and the same shift within 0.3 px')
                call assert_true(cxy_p(1) >= cxy_a(1) - 1.e-3, 'and is not worse than the reference-frame grid')
                call assert_true(all(abs(cxy_p(2:3)) <= TRS + 1.e-3), 'and stays in the search box')
            endif
            call ptcl_fit%get_fit_profile(counts)
            call assert_int(1, int(sum(counts)), 'the quadratic step takes exactly one decision on the lattice')
            if( irot_p > 0 .and. irot_f > 0 )then
                call assert_true(all(abs(cxy_f(2:3) - cxy_p(2:3)) <= 0.3), 'with the step the shift agrees with the lattice search')
            endif
            write(*,'(A,I0,A,6I4)') '  case ', icase_loc, ' lattice fit counts (kept, edge, curvature, step, box, value): ', int(counts)
            write(*,'(A,2F8.3,A,2F8.3,A,2F8.3)') '  reference grid: ', cxy_a(2:3), '   particle grid: ', cxy_p(2:3), &
                &'   with fit: ', cxy_f(2:3)
            call base%kill
            call off%kill
            call ptcl%kill
            call ptcl_fit%kill
            call kill_fixture(b)
        end subroutine grid_ptcl_case

    end subroutine test_grid_ptcl_search

    ! ---- exact checks: loaded reference, the tables' kernels across threads ----

    !> the evaluations of the shift search with the reference loaded once equal those that copy it every time and those
    !! after a fresh load, exactly, also when other evaluations and loads come in between
    subroutine test_loaded_reference()
        integer,          parameter   :: NREFS_LR = 6
        type(builder),    target      :: b
        type(parameters), target      :: p
        real(sp),         allocatable :: vals(:)
        real(dp)                      :: f_load, f_copy, g_load(2), g_copy(2), c_load, c_copy
        integer                       :: iobj, iref, ish, irot, nrots, ndiff
        write(*,'(A)') 'test_loaded_reference'
        do iobj = OBJ_EUCLID, OBJ_CC
            call build_fixture(b, p, iobj, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false., nrefs=NREFS_LR)
            nrots = b%pftc%get_nrots()
            allocate(vals(nrots))
            ndiff = 0
            do iref = 1,NREFS_LR
                call b%pftc%load_ref_aln_8(iref, 1)
                do ish = 1,size(PROBE_SHIFTS,2)
                    do irot = 1,nrots,7
                        ! evaluations of another reference in between
                        call b%pftc%gen_objfun_vals(mod(iref,NREFS_LR)+1, 1, real(PROBE_SHIFTS(:,ish),sp), vals)
                        c_copy = b%pftc%gen_corr_for_rot_8(mod(iref,NREFS_LR)+1, 1, PROBE_SHIFTS(:,ish), irot)
                        c_load = b%pftc%gen_corr_for_rot_8_aln(iref, 1, PROBE_SHIFTS(:,ish), irot)
                        c_copy = b%pftc%gen_corr_for_rot_8(iref, 1, PROBE_SHIFTS(:,ish), irot)
                        call b%pftc%gen_corr_grad_for_rot_8_aln(iref, 1, PROBE_SHIFTS(:,ish), irot, f_load, g_load)
                        ! another reference loaded and evaluated, then this one loaded afresh
                        call b%pftc%load_ref_aln_8(mod(iref,NREFS_LR)+1, 1)
                        call b%pftc%gen_corr_grad_for_rot_8_aln(mod(iref,NREFS_LR)+1, 1, PROBE_SHIFTS(:,ish), irot,&
                            &f_copy, g_copy)
                        call b%pftc%load_ref_aln_8(iref, 1)
                        call b%pftc%gen_corr_grad_for_rot_8_aln(iref, 1, PROBE_SHIFTS(:,ish), irot, f_copy, g_copy)
                        if( c_load /= c_copy .or. f_load /= f_copy .or. any(g_load /= g_copy) ) ndiff = ndiff + 1
                    enddo
                enddo
            enddo
            call assert_int(0, ndiff, 'the loaded reference evaluates exactly as the copied one')
            deallocate(vals)
            call kill_fixture(b)
        enddo
    end subroutine test_loaded_reference

    !> the kernels the probability tables score with, over 24 references at one thread and 20 times at every
    !! processor: the rows of gen_euclid_dists (shifted-reference kernel) and gen_euclid_dists_bank, the posterior
    !! draws at a cold temperature (the row's argmin, deterministic) and the SHC strategies' single-sample draws, bit
    !! for bit the same; and a draw at the particle's own temperature always returns a rotation of its row at the
    !! row's value. cc has no posterior kernel: its rows are gen_objfun_vals and gen_objfun_vals_bank
    subroutine test_posterior_threads()
        integer,          parameter   :: NREFS_LT = 24, NRES = 10
        real(sp),         parameter   :: COLD     = huge(1._sp)
        type(builder),    target      :: b
        type(parameters), target      :: p
        complex(sp),      allocatable :: bank(:,:)
        real(sp),         allocatable :: res1(:,:), resn(:,:), rows1(:,:,:), rowsn(:,:,:)
        integer                       :: iobj, nthr_prev, nthr_full, kfromto(2), irep, ndiff, nrots, nbad
        write(*,'(A)') 'test_posterior_threads'
        nthr_prev = 1
        nthr_full = 1
        !$ nthr_prev = omp_get_max_threads()
        !$ nthr_full = omp_get_num_procs()
        allocate(res1(NRES,NREFS_LT), resn(NRES,NREFS_LT))
        do iobj = OBJ_EUCLID, OBJ_CC
            call build_fixture(b, p, iobj, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false., nrefs=NREFS_LT, nthr=nthr_full)
            kfromto = b%pftc%get_kfromto()
            nrots   = b%pftc%get_nrots()
            allocate(bank(2*(kfromto(2)-kfromto(1)+1), b%pftc%get_pftsz()+1), rows1(nrots,2,NREFS_LT), rowsn(nrots,2,NREFS_LT))
            call b%pftc%memoize_shifted_ptcl(1, [0.7, -0.4], bank)
            !$ call omp_set_num_threads(1)
            call score_refs(res1, rows1)
            !$ call omp_set_num_threads(nthr_full)
            ndiff = 0
            nbad  = 0
            do irep = 1,20
                call score_refs(resn, rowsn)
                ndiff = ndiff + count(transfer(res1,0,size(res1)) /= transfer(resn,0,size(resn)))
                ndiff = ndiff + count(transfer(rows1,0,size(rows1)) /= transfer(rowsn,0,size(rowsn)))
                if( iobj == OBJ_EUCLID ) nbad = nbad + draws_off_row(rowsn)
            enddo
            !$ call omp_set_num_threads(nthr_prev)
            call assert_int(0, ndiff, 'the rows, the cold draws and the single-sample draws at every processor equal those at one, bit for bit')
            if( iobj == OBJ_EUCLID ) call assert_int(0, nbad, 'a draw at the particle temperature returns a rotation of the row at its value')
            deallocate(bank, rows1, rowsn)
            call kill_fixture(b)
        enddo
        nthr_glob = nthr_prev

    contains

        !> res: the cold draws (dist, irot) of the shifted and the bank kernel, then (euclid) the SHC strategies'
        !! single-sample draws; rows: the two kernels' rows
        subroutine score_refs( res, rows )
            real(sp), intent(out) :: res(:,:), rows(:,:,:)
            real(sp) :: pvec(nrots), dist, corr
            integer  :: inds(nrots), iref, irot
            res = 0.
            !$omp parallel do default(shared) private(iref,pvec,inds,dist,corr,irot) schedule(dynamic)
            do iref = 1,NREFS_LT
                if( iobj == OBJ_EUCLID )then
                    call b%pftc%gen_euclid_dists(iref, 1, [1.1, -0.6], rows(:,1,iref))
                    call b%pftc%gen_euclid_dists_bank(iref, 1, bank, rows(:,2,iref))
                    call b%pftc%gen_posterior_val(iref, 1, [1.1, -0.6], COLD, dist, irot)
                    res(1:2,iref) = [dist, real(irot)]
                    call b%pftc%gen_posterior_val_bank(iref, 1, bank, COLD, dist, irot)
                    res(3:4,iref) = [dist, real(irot)]
                    call b%pftc%gen_prob_power_objfun_val(iref, 1, [1.1, -0.6], 2., 1, dist, corr, irot, pvec, inds)
                    res(5:7,iref) = [dist, corr, real(irot)]
                    call b%pftc%gen_prob_objfun_val(iref, 1, [1.1, -0.6], 0.1, 0.1, dist, irot, pvec, inds)
                    res(8:9,iref) = [dist, real(irot)]
                    res(10,iref)  = b%pftc%ptcl_posterior_temp(1)
                else
                    call b%pftc%gen_objfun_vals(iref, 1, [1.1, -0.6], rows(:,1,iref))
                    call b%pftc%gen_objfun_vals_bank(iref, 1, bank, rows(:,2,iref))
                endif
            enddo
            !$omp end parallel do
        end subroutine score_refs

        !> draws at the particle's temperature over the shifted kernel: the number whose rotation is outside the
        !! row or whose value is not the row's at that rotation
        integer function draws_off_row( rows ) result( nbad_loc )
            real(sp), intent(in) :: rows(:,:,:)
            real(sp) :: dist, temp
            integer  :: iref, irot
            temp     = b%pftc%ptcl_posterior_temp(1)
            nbad_loc = 0
            !$omp parallel do default(shared) private(iref,dist,irot) schedule(dynamic) reduction(+:nbad_loc)
            do iref = 1,NREFS_LT
                call b%pftc%gen_posterior_val(iref, 1, [1.1, -0.6], temp, dist, irot)
                if( irot < 1 .or. irot > nrots )then
                    nbad_loc = nbad_loc + 1
                else if( dist /= rows(irot,1,iref) )then
                    nbad_loc = nbad_loc + 1
                endif
            enddo
            !$omp end parallel do
        end function draws_off_row

    end subroutine test_posterior_threads

    !> The shift prior of the probability tables' searches (shift_prior=yes): off, the search is the search
    !! (bitwise, also on an object made anew after a prior was set); on, the correlation a search reports is the raw
    !! correlation at its shift times exp(-|u - u0|^2 / (2 sigma^2 T)) with u0 the start as a stored shift and u the
    !! candidate's stored shift at its rotation (the frame rule of test_shift_prior_frame), so the in-plane choice
    !! is the argmax of the raw objective times the rotation's factor; a prior far wider than the move leaves the
    !! free search's objective (its value, not its path: a factor within L-BFGS-B's stopping tolerance can end an
    !! alternation elsewhere) and a prior far narrower pins the stored shift at its start, on the shift route and
    !! on the joint refinement alike. And the width from a field: half the mean squared increment of the sampled
    !! particles, floored by the band
    subroutine test_shift_prior()
        real,             parameter   :: START(2) = [1.5, -1.0]
        type(builder),    target      :: b
        type(parameters), target      :: p
        type(pftc_shsrch_grad)        :: srch
        type(oris)                    :: os
        real(dp)                      :: w, g, rotind_frac, cost_free, cost_prior, best
        real                          :: limits(2,2), lims_init(2,2), joint_lims(3,2), temp, cxy_free(3), cxy_again(3), cxy(3)
        real                          :: corr_prior, sigma2, sigma2_weak, sigma2_strong, u0(2), u0_joint(2)
        real,             allocatable :: scores(:)
        integer                       :: irot_free, irot_again, irot, irot2, irot3, irot_seed, i
        logical                       :: l_valid, l_improved
        write(*,'(A)') 'test_shift_prior'
        limits(:,1)    = -TRS
        limits(:,2)    =  TRS
        lims_init(:,1) = -SHC_INPL_TRSHWDTH
        lims_init(:,2) =  SHC_INPL_TRSHWDTH
        call build_fixture(b, p, OBJ_EUCLID, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false.)
        temp = posterior_temperature(b%pftc%wsqsum_ptcl_now(1), b%pftc%get_pftsz())
        call assert_true(temp > 0., 'the fixture particle has a temperature')
        allocate(scores(b%pftc%get_nrots()))
        ! the widths in the fixture's own units: w = 1/(2 sigma2 T); weak: w (10 px)^2 < 1e-6 nats, strong:
        ! w (0.1 px)^2 > 5 nats
        sigma2_weak   = 1.e8 / temp
        sigma2_strong = 1.e-3 / temp
        call srch%new_alternating(b, limits, lims_init=lims_init, maxits=p%maxits_sh, coarse_init=.true.)
        call srch%set_indices(1, 1)
        ! the free search from the start, twice: the second on the object made anew after a prior was set
        irot_free = 1
        cxy_free  = srch%minimize(irot_free, sh_rot=.false., xy_in=START)
        call assert_true(irot_free > 0, 'the free search moves from the start')
        call assert_true(norm2(cxy_free(2:3) - START) > 0.5, 'and moves it by more than half a pixel')
        call srch%set_shift_prior(1., temp)
        call srch%new_alternating(b, limits, lims_init=lims_init, maxits=p%maxits_sh, coarse_init=.true.)
        call srch%set_indices(1, 1)
        irot_again = 1
        cxy_again  = srch%minimize(irot_again, sh_rot=.false., xy_in=START)
        call assert_true(irot_again == irot_free .and. all(transfer(cxy_again,0,3) == transfer(cxy_free,0,3)), &
            &'a search object made anew drops the prior: the search bit for bit as it was')
        ! the factor identity at the prior's own result: the centre is START as a stored shift (expressed at
        ! rotation 1 on entry), so at rotation i the factor is exp(-w |xy - R(i) u0|^2); the in-plane choice is
        ! the argmax of the raw objective times that factor and the reported correlation is the product
        call srch%set_shift_prior(1., temp)
        irot = 1
        cxy  = srch%minimize(irot, sh_rot=.false., xy_in=START)
        call assert_true(irot > 0, 'the search with a unit prior moves')
        call srch%select_best_discrete_angle(cxy(2:3), irot2, corr_prior)
        call b%pftc%gen_objfun_vals(1, 1, cxy(2:3), scores)
        w     = 1.d0 / (2.d0 * 1.d0 * real(temp,dp))
        u0    = shift_ref2ptcl(START, b%pftc%get_rot(1))
        best  = -huge(best)
        irot3 = 0
        do i = 1,b%pftc%get_nrots()
            g = exp(-w * sum((real(cxy(2:3),dp) - real(shift_ptcl2ref(u0, b%pftc%get_rot(i)),dp))**2))
            if( real(scores(i),dp) * g > best )then
                best  = real(scores(i),dp) * g
                irot3 = i
            endif
        enddo
        call assert_int(irot3, irot2, 'the prior''s in-plane choice is the argmax of the raw objective times the rotation''s factor')
        call assert_true(abs(real(corr_prior,dp) - best) <= 1.d-5, &
            &'the reported correlation is the raw one times the prior factor at its rotation')
        call assert_true(abs(cxy(1) - corr_prior) <= 1.e-5, 'and minimize returns that correlation')
        ! a wide prior changes nothing that matters, a narrow one pins the stored shift at the start
        call srch%set_shift_prior(sigma2_weak, temp)
        irot = 1
        cxy  = srch%minimize(irot, sh_rot=.false., xy_in=START)
        call assert_true(irot > 0 .and. abs(cxy(1) - cxy_free(1)) <= 1.e-4 .and. norm2(cxy(2:3) - cxy_free(2:3)) < 0.25, &
            &'a prior far wider than the move leaves the free search''s objective, the shift within a quarter pixel')
        call srch%set_shift_prior(sigma2_strong, temp)
        irot = 1
        cxy  = srch%minimize(irot, sh_rot=.true., xy_in=START)
        call assert_true(irot == 0 .or. norm2(cxy(2:3) - u0) < 0.1, &
            &'a prior far narrower than the move pins the stored shift at its start, whatever the rotation')
        call srch%kill
        ! the joint route (the refinement of the committed pose): the prior is the same loss term; its initial cost
        ! (the start re-scored) is untouched, a wide prior leaves the free refinement's objective, a narrow one pins
        ! the start. The seed cell is the discrete selection at the start, as the refinement is seeded in production
        call b%pftc%gen_objfun_vals(1, 1, START, scores)
        irot_seed = maxloc(scores, dim=1)
        u0_joint  = shift_ref2ptcl(START, b%pftc%get_rot(irot_seed))
        joint_lims(1:2,:) = limits
        joint_lims(3,:)   = [1.-2., real(b%pftc%get_nrots())+2.]
        call srch%new_joint(b, joint_lims, p%maxits_sh)
        call srch%set_indices(1, 1)
        cxy_free = srch%minimize_joint(irot_free, START, sh_rot=.false., rotind_frac=rotind_frac, &
            &evaluation_valid=l_valid, improved=l_improved, initial_cost_out=cost_free, irot_in=irot_seed)
        call assert_true(l_valid .and. l_improved, 'the free joint refinement improves from the start')
        call srch%set_shift_prior(sigma2_weak, temp)
        cxy = srch%minimize_joint(irot, START, sh_rot=.false., rotind_frac=rotind_frac, &
            &evaluation_valid=l_valid, improved=l_improved, initial_cost_out=cost_prior, irot_in=irot_seed)
        call assert_true(abs(cost_prior - cost_free) <= 1.d-12 * max(1.d0, abs(cost_free)), &
            &'the joint prior leaves the cost at the start untouched')
        call assert_true(l_valid .and. l_improved .and. abs(cxy(1) - cxy_free(1)) <= 1.e-4 .and. &
            &norm2(cxy(2:3) - cxy_free(2:3)) < 0.25, &
            &'a wide prior leaves the free joint refinement''s objective, the shift within a quarter pixel')
        call srch%set_shift_prior(sigma2_strong, temp)
        cxy = srch%minimize_joint(irot, START, sh_rot=.true., rotind_frac=rotind_frac, &
            &evaluation_valid=l_valid, improved=l_improved, irot_in=irot_seed)
        call assert_true((.not. l_improved) .or. norm2(cxy(2:3) - u0_joint) < 0.1, &
            &'a narrow prior pins the joint refinement''s stored shift at its start')
        call srch%kill
        call kill_fixture(b)
        ! the width from a field: five sampled particles with increments 2, 0, 4 and two never searched (zero,
        ! which a particle record cannot tell from a search that kept its shift), one unsampled that must not count
        call os%new(6, is_ptcl=.true.)
        do i = 1,6
            call os%set(i, 'sampled', 1.)
        enddo
        call os%set(6, 'sampled', 0.)
        call os%set(1, 'shincarg', 2.)
        call os%set(2, 'shincarg', 0.)
        call os%set(3, 'shincarg', 4.)
        call os%set(6, 'shincarg', 100.)
        sigma2 = shift_prior_sigma2(os, 2.)
        call assert_true(abs(sigma2 - 0.5 * (4. + 0. + 16.) / 5.) <= 1.e-5, &
            &'the width is half the mean squared increment of the sampled particles')
        sigma2 = shift_prior_sigma2(os, 40.)
        call assert_true(abs(sigma2 - (SHIFT_PRIOR_LP_FRAC * 40.)**2) <= 1.e-4, &
            &'and never below a quarter of the matching wavelength')
        call os%set(1, 'shincarg', 0.5)
        call os%set(3, 'shincarg', 0.5)
        sigma2 = shift_prior_sigma2(os, 2.)
        call assert_true(abs(sigma2 - SHIFT_PRIOR_SIGMA_MIN**2) <= 1.e-6, 'nor below a pixel')
        call os%kill
        deallocate(scores)
    end subroutine test_shift_prior

    !> The frame of the shift prior (2026-10-28): the optimizer's shift x at rotation irot is the stored shift
    !! rotated into the reference's frame, x = R(irot) u, so the prior's centre is kept as the stored shift u0 and
    !! the factor at rotation irot is exp(-w |x - R(irot) u0|^2) = exp(-w |u - u0|^2). With a nonzero seed u0
    !! expressed at irot_seed, the search's objective (its in-plane choice and value) at the seed's own x and at
    !! the x that keeps the stored shift at another rotation is the raw objective times that factor at every
    !! rotation; a zero seed is the same centre in every frame. And the search: a narrow prior keeps the stored
    !! shift at the seed whatever rotation it ends on
    subroutine test_shift_prior_frame()
        real,             parameter   :: U0(2)   = [2.0, -1.5]
        real(dp),         parameter   :: W_FRAME = 0.1d0 ! per px^2: a factor from 1 to exp(-2.5) over the rotations at |U0|
        type(builder),    target      :: b
        type(parameters), target      :: p
        type(pftc_shsrch_grad)        :: srch
        real,             allocatable :: scores(:)
        real                          :: limits(2,2), temp, xy_seed(2), xy_other(2), cxy(3), sigma2, sigma2_strong
        real(dp)                      :: w
        integer                       :: irot_seed, irot_other, irot, nrots
        write(*,'(A)') 'test_shift_prior_frame'
        limits(:,1) = -TRS
        limits(:,2) =  TRS
        call build_fixture(b, p, OBJ_EUCLID, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false.)
        temp  = posterior_temperature(b%pftc%wsqsum_ptcl_now(1), b%pftc%get_pftsz())
        nrots = b%pftc%get_nrots()
        allocate(scores(nrots))
        call srch%new_alternating(b, limits, maxits=p%maxits_sh)
        call srch%set_indices(1, 1)
        sigma2 = real(1.d0 / (2.d0 * W_FRAME * real(temp,dp)))
        call srch%set_shift_prior(sigma2, temp)
        w          = 1.d0 / (2.d0 * real(sigma2,dp) * real(temp,dp))
        irot_seed  = 1 + nrots / 8
        irot_other = 1 + nrots / 3
        xy_seed    = shift_ptcl2ref(U0, b%pftc%get_rot(irot_seed))   ! the seed as the caller passes it: expressed at its rotation
        xy_other   = shift_ptcl2ref(U0, b%pftc%get_rot(irot_other))  ! the same stored shift at another rotation
        call srch%set_prior_centre(real(xy_seed,dp), irot_seed)
        call check_objective(xy_seed,  U0, 'the seed''s shift')
        call check_objective(xy_other, U0, 'the shift that keeps the stored shift at another rotation')
        call srch%set_prior_centre([0.d0, 0.d0], irot_seed)
        call check_objective(xy_seed, [0., 0.], 'a zero seed')
        ! the search from the seed with a narrow prior (w (0.1 px)^2 > 5 nats) keeps the stored shift at the seed,
        ! whatever rotation it ends on (the returned shift is the stored one with sh_rot)
        sigma2_strong = 1.e-3 / temp
        call srch%set_shift_prior(sigma2_strong, temp)
        irot = irot_seed
        cxy  = srch%minimize(irot, sh_rot=.true., xy_in=xy_seed)
        call assert_true(irot == 0 .or. norm2(cxy(2:3) - U0) < 0.1, &
            &'a narrow prior keeps the stored shift at a nonzero seed whatever the rotation the search ends on')
        call srch%kill
        call kill_fixture(b)
        deallocate(scores)

    contains

        !> the search's objective at x (select_best_discrete_angle: its in-plane choice and value) against the raw
        !! objective times exp(-w |x - R(i) u0|^2) at every rotation i
        subroutine check_objective( x, u0_loc, label )
            real,             intent(in) :: x(2), u0_loc(2)
            character(len=*), intent(in) :: label
            real(dp) :: g, best
            real     :: corr
            integer  :: i, ibest, irot_srch
            call b%pftc%gen_objfun_vals(1, 1, x, scores)
            best  = -huge(best)
            ibest = 0
            do i = 1,nrots
                g = exp(-w * sum((real(x,dp) - real(shift_ptcl2ref(u0_loc, b%pftc%get_rot(i)),dp))**2))
                if( real(scores(i),dp) * g > best )then
                    best  = real(scores(i),dp) * g
                    ibest = i
                endif
            enddo
            call srch%select_best_discrete_angle(x, irot_srch, corr)
            call assert_int(ibest, irot_srch, &
                &'prior frame, '//label//': the in-plane choice is the argmax of the raw objective times the factor')
            call assert_true(abs(real(corr,dp) - best) <= 1.d-5, &
                &'prior frame, '//label//': the objective is the raw one times the factor')
        end subroutine check_objective

    end subroutine test_shift_prior_frame

    !> The shift prior through the quadratic grid step (grid_fit, the multi-state table's search), whose exact
    !! re-score at the fitted shift is its own evaluation, not the all-rotation objective's: on both lattices (the
    !! reference frame and the particle frame) the correlation a search reports is the raw correlation at its shift
    !! times the prior's factor exp(-w |s|^2) (centred at zero, a search without a start), whether the fit was kept
    !! or fell back to the alternations; and the fixture keeps a fit on each lattice, so the step's re-score is
    !! exercised. w = 0.01 per px^2 is weak on the noise-free phantom (the search moves as without it) but its
    !! factor, 0.3% to 2% at the cases' shifts, is far above the tolerance
    subroutine test_shift_prior_grid_fit()
        real(sp),         parameter   :: TRUE_SHIFTS(2,3) = reshape([0.5, 0.3, 1.2, -0.8, 4.6, 0.0], [2,3])
        real(dp),         parameter   :: W_PRIOR          = 1.d-2 ! the prior's weight per px^2, in loss units
        type(builder),    target      :: b
        type(parameters), target      :: p
        type(pftc_shsrch_grad)        :: srch
        complex(sp),      allocatable :: bank(:,:)
        real,             allocatable :: vals(:)
        integer(int64)                :: counts(0:5)
        real                          :: limits(2,2), lims_init(2,2), cxy(3), temp, u(2)
        real(dp)                      :: g, raw
        integer                       :: icase, ilat, irot, nkept(2), kfromto(2)
        logical                       :: l_ptcl, l_kept
        write(*,'(A)') 'test_shift_prior_grid_fit'
        limits(:,1)    = -TRS
        limits(:,2)    =  TRS
        lims_init(:,1) = -SHC_INPL_TRSHWDTH
        lims_init(:,2) =  SHC_INPL_TRSHWDTH
        nkept = 0
        do ilat = 1,2
            l_ptcl = ilat == 2
            do icase = 1,size(TRUE_SHIFTS,2)
                call build_fixture(b, p, OBJ_EUCLID, LP_LOW, TRUTH_ANGLE, TRUE_SHIFTS(:,icase), .false.)
                kfromto = b%pftc%get_kfromto()
                allocate(bank(2*(kfromto(2)-kfromto(1)+1), b%pftc%get_pftsz()+1), vals(b%pftc%get_nrots()))
                temp = posterior_temperature(b%pftc%wsqsum_ptcl_now(1), b%pftc%get_pftsz())
                call srch%new_alternating(b, limits, lims_init=lims_init, maxits=60, coarse_init=.true., &
                    &grid_fit=.true., grid_ptcl=l_ptcl)
                call srch%set_indices(1, 1)
                ! w = 1/(2 sigma2 T) = W_PRIOR
                call srch%set_shift_prior(real(1.d0 / (2.d0 * W_PRIOR * real(temp,dp))), temp)
                irot = 1
                cxy  = srch%minimize(irot, sh_rot=.false.)
                call srch%get_fit_profile(counts)
                call assert_int(1, int(sum(counts)), 'each prior search takes exactly one fit decision')
                l_kept = counts(0) == 1_int64
                if( l_kept ) nkept(ilat) = nkept(ilat) + 1
                if( irot > 0 )then
                    ! the raw correlation at the reported shift by the kernel that scored it: a kept particle-frame
                    ! fit through the shifted particle, every other result through the shifted reference
                    if( l_kept .and. l_ptcl )then
                        u = shift_ref2ptcl(cxy(2:3), b%pftc%get_rot(irot))
                        call b%pftc%memoize_shifted_ptcl(1, u, bank)
                        call b%pftc%gen_objfun_vals_bank(1, 1, bank, vals)
                    else
                        call b%pftc%gen_objfun_vals(1, 1, cxy(2:3), vals)
                    endif
                    raw = real(vals(irot),dp)
                    g   = exp(-W_PRIOR * sum(real(cxy(2:3),dp)**2))
                    call assert_true(abs(real(cxy(1),dp) - raw * g) <= 1.d-5, &
                        &'the grid search reports the raw correlation at its shift times the prior factor')
                endif
                write(*,'(A,L1,A,I0,A,L1,A,I0,A,2F8.3)') '  particle frame ', l_ptcl, ', case ', icase, &
                    &': fit kept ', l_kept, ', irot ', irot, ', shift ', cxy(2:3)
                call srch%kill
                deallocate(bank, vals)
                call kill_fixture(b)
            enddo
        enddo
        call assert_true(nkept(1) > 0, 'a kept fit on the reference-frame lattice exercises the step''s re-score')
        call assert_true(nkept(2) > 0, 'a kept fit on the particle-frame lattice exercises the step''s re-score')
    end subroutine test_shift_prior_grid_fit

    !> the alternating shift search (as the probabilistic tables run it) over 24 references and three start shifts,
    !! euclid and cc, at one thread and 20 times at every processor: every result bit for bit the same
    subroutine test_search_threads()
        integer,                parameter   :: NREFS_TH          = 24, NSTARTS = 3
        real,                   parameter   :: STARTS(2,NSTARTS) = reshape([0.,0., 1.5,-1., -2.,0.5], [2,NSTARTS])
        type(builder),          target      :: b
        type(parameters),       target      :: p
        type(pftc_shsrch_grad), allocatable :: srch(:)
        real,                   allocatable :: cxy1(:,:,:), cxy4(:,:,:)
        integer,                allocatable :: irot1(:,:), irot4(:,:)
        real                                :: limits(2,2), lims_init(2,2)
        integer                             :: iobj, nthr_prev, ithr, nthr_full, irep, ndiff
        write(*,'(A)') 'test_search_threads'
        limits(:,1)    = -TRS
        limits(:,2)    =  TRS
        lims_init(:,1) = -SHC_INPL_TRSHWDTH
        lims_init(:,2) =  SHC_INPL_TRSHWDTH
        nthr_prev = 1
        nthr_full = 1
        !$ nthr_prev = omp_get_max_threads()
        !$ nthr_full = omp_get_num_procs()
        allocate(srch(nthr_full), cxy1(3,NSTARTS,NREFS_TH), cxy4(3,NSTARTS,NREFS_TH), irot1(NSTARTS,NREFS_TH),&
            &irot4(NSTARTS,NREFS_TH))
        do iobj = OBJ_EUCLID, OBJ_CC
            ! the pftc's per-thread work arrays are made for the full team
            call build_fixture(b, p, iobj, LP_LOW, TRUTH_ANGLE, TRUTH_SHIFT, .false., nrefs=NREFS_TH, nthr=nthr_full)
            do ithr = 1,nthr_full
                call srch(ithr)%new_alternating(b, limits, lims_init=lims_init, maxits=p%maxits_sh, coarse_init=.true.)
            enddo
            !$ call omp_set_num_threads(1)
            call run_searches(cxy1, irot1)
            !$ call omp_set_num_threads(nthr_full)
            ndiff = 0
            do irep = 1,20
                call run_searches(cxy4, irot4)
                ndiff = ndiff + count(irot1 /= irot4) + count(transfer(cxy1,0,size(cxy1)) /= transfer(cxy4,0,size(cxy4)))
            enddo
            !$ call omp_set_num_threads(nthr_prev)
            call assert_int(0, ndiff, 'the shift searches at every processor equal those at one thread, bit for bit')
            call assert_true(count(irot1 > 0) > NREFS_TH, 'the searches find solutions')
            do ithr = 1,nthr_full
                call srch(ithr)%kill
            enddo
            call kill_fixture(b)
        enddo
        nthr_glob = nthr_prev

    contains

        subroutine run_searches( cxy, irot )
            real,    intent(out) :: cxy(:,:,:)
            integer, intent(out) :: irot(:,:)
            integer :: iref, istart, ith
            cxy = 0.
            !$omp parallel do default(shared) private(iref,istart,ith) schedule(dynamic)
            do iref = 1,NREFS_TH
                ith = 1
                !$ ith = omp_get_thread_num() + 1
                call srch(ith)%set_indices(iref, 1)
                do istart = 1,NSTARTS
                    irot(istart,iref) = 1
                    if( istart == 1 )then
                        cxy(:,istart,iref) = srch(ith)%minimize(irot(istart,iref), sh_rot=.true.)
                    else
                        cxy(:,istart,iref) = srch(ith)%minimize(irot(istart,iref), sh_rot=.true., xy_in=STARTS(:,istart))
                    endif
                    if( irot(istart,iref) == 0 ) cxy(:,istart,iref) = 0.
                enddo
            enddo
            !$omp end parallel do
        end subroutine run_searches

    end subroutine test_search_threads

end module simple_pftc_inplane_tester
