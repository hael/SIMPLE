!@descr: PCG operator and solver gate, and the PCG preconditioner benchmark (measure only), of simple_commanders_test_highlevel
submodule (simple_commanders_test_highlevel) simple_commanders_test_highlevel_rec
implicit none
#include "simple_local_flags.inc"

contains

    !>  \brief  Fail-fast gate of the PCG operator and solver: stages 1-14 plus 1b; stages after a failure are skipped.
    !  Stage table: doc/policies/3D/reconstruct3D_policy.md sec. 9. Operator data are the operator's own lattice
    !  gather of phantom/env, the envelope-free sections, so the deapodized solve targets the phantom; stage 6 checks it.
    module subroutine exec_test_rec3D_solve( self, cline )
        use simple_reconstructor,     only: reconstructor, pcg_solver_outcome, &
            &REC_OP_MATRIXFREE, REC_OP_KERNEL
        use simple_pcg_solver,        only: PCG_STOP_INDEFINITE
        use simple_test_rec_fixture,  only: compare_raw
        use simple_sym,               only: sym
        use simple_image,             only: image
        use simple_matcher_ptcl_io,   only: prep_rec_observation
        use simple_test_gate,         only: test_gate
        use simple_cartesian_fourier, only: center_embed_real3d
        use simple_gridding,          only: kb_stencil_centered_crop_inv_envelope_1d
        !$ use omp_lib,               only: omp_get_max_threads, omp_set_num_threads
        class(commander_test_rec3D_solve), intent(inout) :: self
        class(cmdline),                    intent(inout) :: cline
        integer, parameter :: BOX             = 32, CROP_BOX = 16, NPROJS = 40, NBLOBS = 4, NCTF = 5
        integer, parameter :: BATCHSZ         = 7 ! deliberately not a divisor of NPROJS
        real,    parameter :: SMPD            = 1.5, LAMBDA = 1.0e-3
        real,    parameter :: CROP_SMPD       = SMPD * real(BOX) / real(CROP_BOX)
        real,    parameter :: MASS_LAMBDA_REL = 1.0e-3
        ! round-off tolerance on an exact identity (not derived);
        ! the phantom recovery measured 0.9998 against RECON_CORR_THRES (not derived)
        real, parameter :: NORMAL_OP_RELTOL = 1.0e-4
        real, parameter :: RECON_CORR_THRES = 0.9, MONOTONIC_SLACK = 1.0e-3
        ! kernel interior tolerance: single-precision roundoff loosened for the kernel's
        ! shift-invariance approximation, not tuned on a reconstruction
        real, parameter :: EPS_INTERIOR = 5.0e-2
        ! the least-squares kernel/matrix-free scale is 1.0 when calibrate_kernel's analytic padsc**2 is right
        real, parameter :: KSCALE_TOL = 2.0e-2
        ! Batched and single-pass accumulation differ at single-precision roundoff;
        ! gate Khat directly and strictly. The preconditioner is a guarded reciprocal of D, and 20 Krylov
        ! recurrences amplify that harmless perturbation; give the final volume a
        ! separate 5e-4 bound so solver conditioning cannot hide an accumulator
        ! defect or manufacture a false failure.
        real, parameter :: STREAM_ACCUM_RELTOL = 1.0e-6
        real, parameter :: STREAM_SOLVE_RELTOL = 5.0e-4
        ! not derived (MASS_SOLVE_RELTOL takes STREAM_SOLVE_RELTOL's value); CROP_RAW_RELTOL has no recorded origin
        real,    parameter :: MASS_SCALE_RELTOL  = 5.0e-6
        real,    parameter :: MASS_SOLVE_RELTOL  = 5.0e-4
        real,    parameter :: CROP_RAW_RELTOL    = 2.0e-5
        integer, parameter :: STREAM_ITS         = 20
        integer, parameter :: KERNEL_COMPARE_ITS = 8
        ! stage 11: the two preparations' cropped observations differ only by the
        ! single-precision FFT round trips of the fused plane route
        real, parameter :: OBS_PARITY_RELTOL = 1.0e-5
        ! stage 12: window band = mask3D_soft's soft ramp (values in
        ! [SUPPORT_BAND_LO,SUPPORT_BAND_HI]); repeated output-space warm starts
        ! must not apply the soft window more than once and shrink this band.
        ! SUPPORT_ITS stays at a production-sized budget: much longer solves of the small hard-masked
        ! operator reach a near-null mode of P(H+lambda I)P (PCG_STOP_INDEFINITE).
        real,    parameter :: SUPPORT_MSKRAD = real(BOX)/2.0 - 2.0
        integer, parameter :: SUPPORT_ITS     = 5, SUPPORT_NREP = 6
        real,    parameter :: SUPPORT_RTOL   = 1.0e-4
        real,    parameter :: SUPPORT_BAND_LO = 0.15, SUPPORT_BAND_HI = 0.85
        ! not derived
        real, parameter :: SUPPORT_STABILITY_FRAC = 0.9
        ! stage 13: fixed-iteration budgets of the exit-iteration check, production's and five (never ten or more)
        integer, parameter :: MRES_ITS(2) = [2, 5]
        ! stage 14: the line-partial inner product at a production-size box; DOT_RELTOL is twice the largest
        ! relative error of a calibration over 40 seeds (ceiling 1e-6), judged on three seeds outside it
        integer, parameter   :: DOT_BOX = 128, DOT_TEAM = 4
        integer, parameter   :: DOT_SEEDS(3)      = [45, 46, 47]
        real,    parameter   :: DOT_RELTOL        = 2.2e-9
        real,    parameter   :: CTRS(3,NBLOBS) = reshape([&
            &-5.0,-3.0, 2.0,&
            &4.0, 5.0,-3.0,&
            &0.0,-6.0,-5.0,&
            &3.0,-2.0, 6.0], [3,NBLOBS])
        real,    parameter   :: SIGMAS(NBLOBS)    = [2.0, 2.5, 1.8, 2.2]
        real,    parameter   :: AMPS(NBLOBS)      = [1.0, 0.8, 0.6, 0.5]
        real,    parameter   :: KV                = 300., CS = 2.7, FRACA = 0.1
        real,    parameter   :: DFX_VALS(NCTF)    = [1.0, 1.5, 2.0, 2.5, 3.0]
        real,    parameter   :: ASTIG_VALS(NCTF)  = [0.10, 0.15, 0.20, 0.12, 0.18]
        real,    parameter   :: ANGAST_VALS(NCTF) = [0., 20., 40., 60., 80.]
        logical, allocatable :: lmsk_native(:,:,:), lmsk_crop(:,:,:)
        real,    allocatable :: rm_pad(:,:,:), obsg(:,:), obsp(:,:), proj2d(:,:,:), window(:,:,:)
        real,    allocatable :: x_c(:,:,:), x_m(:,:,:), dot_u(:,:,:), dot_v(:,:,:), dot_w(:,:,:)
        real,    allocatable :: phantom(:,:,:), p_probe(:,:,:), q_probe(:,:,:)
        real,    allocatable :: hp(:,:,:), hq(:,:,:), hm(:,:,:), hk(:,:,:)
        real,    allocatable :: recon(:,:,:), recon_str(:,:,:), rel_res_hist(:)
        real,    allocatable :: recon_mf(:,:,:), recon_kernel(:,:,:)
        real,    allocatable :: recon_mass(:,:,:), recon_mass_dup(:,:,:)
        real,    allocatable :: p_crop(:,:,:), hm_crop(:,:,:), hk_crop(:,:,:)
        real,    allocatable :: hm_ml(:,:,:), hk_ml(:,:,:)
        real,    allocatable :: xdiv(:,:,:), recon_on(:,:,:)
        real,    allocatable :: invenv(:,:,:), inv1d(:), g_probe(:,:,:)
        real,    allocatable :: khat_a(:,:,:), khat_b(:,:,:), b_mono(:,:,:), b_str(:,:,:)
        real,    allocatable :: sig2arr(:)
        real,    allocatable :: sig2_crop(:), draw_full(:,:,:), draw_crop(:,:,:), fsc_prior(:)
        complex, allocatable :: y_planes(:,:,:), y_exp(:,:,:), y_crop(:,:,:)
        complex, allocatable :: braw_full(:,:,:), braw_crop(:,:,:)
        type(reconstructor)      :: recop, rec_reduce, rec_crop, rec_ml, rec_c, rec_dot
        type(image)              :: ptcl_native, ptcl_work, obs_g, obs_p, pad_g, mskimg, wimg
        type(pcg_solver_outcome) :: mres_out
        real                     :: dot_err_max
        integer                  :: dot_seed, iseed, nthr_saved
        logical                  :: l_dot_team
        real                     :: obs_scale, obs_err, rms_c, rms_first, rms_last, support_leak
        integer                  :: npad, irep
        type(oris)               :: projdirs, projdirs_exp, projdirs_crop
        type(ori)                :: e, e_exp
        type(ctfparams)          :: ctfparms
        type(sym)                :: c1sym, c2sym
        type(string)             :: raw_part1, raw_part2, raw_ml
        type(pcg_solver_outcome) :: solver_outcome
        integer                  :: lims2(2,2), i, j, k, b, g, c, niters
        integer                  :: R, margin, lo, hi, nb, nsym, nraw, nraw_total, ml_prior_npositive
        integer                  :: lims2_crop(2,2), lims3_crop(3,2), raw_lim, hraw, kraw, mraw
        real                     :: ctr, dx, dy, dz, adjoint_err, corr, shift(2)
        real                     :: err_all, err_int, err_max, den_all, den_int, kdiff, stream_err, kscale
        real                     :: solution_err, solution_norm_ratio, energy_ratio
        real                     :: corr_on, corr_apod, corr_over
        real                     :: data_scale, data_scale_dup, lambda_eff, lambda_eff_dup
        real                     :: mass_scale_err, mass_lambda_err, mass_solution_err
        real                     :: crop_b_err, crop_d_err, crop_kernel_err, crop_factor, b_err, d_err
        real                     :: ml_kernel_err
        real                     :: ml_prior_positive_min, ml_prior_positive_max, ml_prior_to_khat_l1, ml_prior_to_khat_rms
        real(dp)                 :: dp_p_hq, dp_hp_q, dp_p_hp
        real(dp)                 :: crop_b_num, crop_b_den, crop_d_num, crop_d_den, ml_prior_energy
        type(test_gate)          :: gate
        type(string)             :: cwd_saved
        logical                  :: all_ok, l_stage_ok
        all_ok = .true.
        call simple_getcwd(cwd_saved)
        call gate%new(filepath(cwd_saved, 'metrics.tsv'))

        ! ---- deterministic RNG seed: every probe below must be reproducible or a
        !      tolerance failure cannot be told from a different random draw ----
        call set_fixed_seed(42)

        ! ---- deterministic, asymmetric phantom (sum of off-centre Gaussian blobs).
        !      Asymmetric on purpose: a symmetric phantom hides orientation bugs. ----
        write(logfhandle,'(a)') '>>> TEST_REC3D_SOLVE: building deterministic phantom'
        allocate(phantom(BOX,BOX,BOX), source=0.0)
        ctr = real(BOX)/2.0 + 0.5
        do k = 1,BOX
            do j = 1,BOX
                do i = 1,BOX
                    do b = 1,NBLOBS
                        dx = real(i)-ctr-CTRS(1,b); dy = real(j)-ctr-CTRS(2,b); dz = real(k)-ctr-CTRS(3,b)
                        phantom(i,j,k) = phantom(i,j,k) + AMPS(b)*exp(-(dx*dx+dy*dy+dz*dz)/(2.0*SIGMAS(b)**2))
                    end do
                end do
            end do
        end do

        call recop%new(BOX, SMPD, LAMBDA)
        ! 1/env as build_env makes it, the product of the centred-crop inverse factors (the envelope itself is
        ! gated in unit_cart_align3D suite=cartesian_fourier); the gather of x/env is FT[x], no inverse crime
        call kb_stencil_centered_crop_inv_envelope_1d(recop%kbwin, recop%boxpd, BOX, inv1d)
        allocate(invenv(BOX,BOX,BOX))
        do k = 1, BOX
            do j = 1, BOX
                do i = 1, BOX
                    invenv(i,j,k) = inv1d(i) * inv1d(j) * inv1d(k)
                end do
            end do
        end do
        allocate(xdiv(BOX,BOX,BOX))
        xdiv = phantom * invenv
        lims2 = recop%get_lims2()
        R     = lims2(1,2)
        allocate(sig2arr(0:R))
        do i = 0, R
            sig2arr(i) = 1.0 + 0.15*real(i)
        end do
        call e%new(.false.)
        ! the adjoint pair of the plane gather and scatter is gated in unit_reconstruction suite=rec_lattice

        ! ---- heterogeneous selection used by stages 1-5 ----
        call projdirs%new(NPROJS, .false.)
        call projdirs%spiral
        do i = 1, NPROJS
            call projdirs%get_ori(i, e)
            g = mod(i-1, NCTF) + 1
            ctfparms%smpd = SMPD; ctfparms%kv = KV; ctfparms%cs = CS; ctfparms%fraca = FRACA
            ctfparms%dfx = DFX_VALS(g); ctfparms%dfy = DFX_VALS(g)+ASTIG_VALS(g)
            ctfparms%angast = ANGAST_VALS(g); ctfparms%phshift = 0.
            call e%set_ctfvars(ctfparms)
            call e%set_shift([1.0+0.3*real(mod(i-1,5)), -1.0+0.2*real(mod(i-1,7))])
            call projdirs%set_ori(i, e)
        end do

        ! ========== STAGE 1: normal operator, symmetry and PSD ==========
        ! CG requires both. Symmetry is checked by the dot-product identity across
        ! two independent random probes; PSD by a single quadratic form.
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 1: normal-operator symmetry and positive-definiteness'
            call recop%prep_particles(projdirs, use_ctf=.true., inv_sig2=1.0/sig2arr)
            allocate(p_probe(BOX,BOX,BOX), q_probe(BOX,BOX,BOX))
            call random_number(p_probe); call random_number(q_probe)
            p_probe = p_probe - 0.5; q_probe = q_probe - 0.5
            hp = recop%apply_normal(p_probe)
            hq = recop%apply_normal(q_probe)
            dp_p_hq = recop%dot_real_volume(p_probe, hq)
            dp_hp_q = recop%dot_real_volume(hp, q_probe)
            dp_p_hp = recop%dot_real_volume(p_probe, hp)
            adjoint_err = real(abs(dp_p_hq-dp_hp_q) / max(1.0_dp, abs(dp_p_hq), abs(dp_hp_q)))
            write(logfhandle,'(a,es14.6,a,es14.6,a,es14.6)') '    dot(p,Hq)=', real(dp_p_hq), &
                &' dot(Hp,q)=', real(dp_hp_q), ' rel_err=', adjoint_err
            call gate%metric('normal_operator_asymmetry', adjoint_err, NORMAL_OP_RELTOL, .not. adjoint_err > NORMAL_OP_RELTOL, &
                &upper=.true.)
            if( .not. (adjoint_err <= NORMAL_OP_RELTOL) )then
                write(logfhandle,'(a)') '    FAIL: normal operator is not symmetric'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: normal operator is symmetric'
            endif
            write(logfhandle,'(a,es14.6)') '    dot(p,Hp)=', real(dp_p_hp)
            call gate%check('normal_operator_positive_definite', dp_p_hp > 0.0_dp)
            if( .not. (dp_p_hp > 0.0_dp) )then
                write(logfhandle,'(a)') '    FAIL: normal operator is not positive-definite'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: normal operator is positive-definite'
            endif
            ! P H P with the support mask ACTIVE -- the operator production solves
            ! with (see set_window_sphere: x = P u gives (P H P) u = P b). The soft edge
            ! makes P non-idempotent, so a one-sided or asymmetric mask application
            ! breaks the dot-product identity where the unmasked check cannot see it.
            write(logfhandle,'(a)') '>>> STAGE 1b: masked-operator (P H P) symmetry and positive-definiteness'
            call recop%set_window_sphere(real(BOX)/3.0)
            hp = recop%apply_normal(p_probe)
            hq = recop%apply_normal(q_probe)
            dp_p_hq = recop%dot_real_volume(p_probe, hq)
            dp_hp_q = recop%dot_real_volume(hp, q_probe)
            dp_p_hp = recop%dot_real_volume(p_probe, hp)
            adjoint_err = real(abs(dp_p_hq-dp_hp_q) / max(1.0_dp, abs(dp_p_hq), abs(dp_hp_q)))
            write(logfhandle,'(a,es14.6,a,es14.6,a,es14.6)') '    dot(p,PHPq)=', real(dp_p_hq), &
                &' dot(PHPp,q)=', real(dp_hp_q), ' rel_err=', adjoint_err
            call gate%metric('masked_normal_operator_asymmetry', adjoint_err, NORMAL_OP_RELTOL, &
                &.not. adjoint_err > NORMAL_OP_RELTOL, upper=.true.)
            if( .not. (adjoint_err <= NORMAL_OP_RELTOL) )then
                write(logfhandle,'(a)') '    FAIL: masked normal operator is not symmetric'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: masked normal operator is symmetric'
            endif
            ! strict positivity holds because H carries the lambda ridge:
            ! p.(PHP)p = (Pp).H(Pp) >= lambda*|Pp|^2 > 0 for a random probe
            write(logfhandle,'(a,es14.6)') '    dot(p,PHPp)=', real(dp_p_hp)
            call gate%check('masked_normal_operator_positive_definite', dp_p_hp > 0.0_dp)
            if( .not. (dp_p_hp > 0.0_dp) )then
                write(logfhandle,'(a)') '    FAIL: masked normal operator is not positive-definite'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: masked normal operator is positive-definite'
            endif
            call recop%set_window_sphere(0.0) ! stages 2+ assert on the unmasked operator
        else
            write(logfhandle,'(a)') '>>> STAGE 1 SKIPPED: an earlier stage failed'
        endif

        ! ============== STAGE 2: heterogeneous synthetic recovery ==============
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 2: synthetic recovery through CTF + shift + sigma'
            allocate(y_planes(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2), NPROJS))
            call project_planes(xdiv, projdirs, y_planes, .true.)
            call accumulate_all(recop, y_planes, NPROJS, .false.)
            allocate(recon(BOX,BOX,BOX), source=0.0)
            call recop%solve_accum(recon, maxits=40, rtol=1.0e-3, &
                &rel_res_hist=rel_res_hist, niters=niters)
            write(logfhandle,'(a,i0,a)') '    PCG ran ', niters, ' iterations'
            l_stage_ok = .true.
            do i = 2, niters
                if( .not. (rel_res_hist(i) <= rel_res_hist(i-1) + MONOTONIC_SLACK) )then
                    write(logfhandle,'(a,i0)') '    FAIL: relative residual increased at iteration ', i
                    all_ok     = .false.
                    l_stage_ok = .false.
                endif
            end do
            call gate%check('rec_residual_monotonic', l_stage_ok)
            corr = corr_of(recon, phantom)
            write(logfhandle,'(a,f8.5)') '    recon-vs-phantom correlation = ', corr
            call gate%metric('recon_phantom_corr', corr, RECON_CORR_THRES, corr >= RECON_CORR_THRES)
            if( .not. (corr >= RECON_CORR_THRES) )then
                write(logfhandle,'(a)') '    FAIL: recovered volume does not correlate with the known phantom'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: recovered volume correlates with the known phantom'
            endif
        else
            write(logfhandle,'(a)') '>>> STAGE 2 SKIPPED: an earlier stage failed'
        endif

        ! ===== STAGE 3: kernel vs matrix-free operator and solve baseline =====
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 3: kernelized vs matrix-free normal operator'
            call accumulate_all(recop, y_planes, NPROJS, .true.)
            hm = recop%apply_normal_matrixfree(p_probe)
            hk = recop%apply_normal_kernel(p_probe)
            den_all = max(1.0, sqrt(sum(hm*hm)))
            err_all = sqrt(sum((hk-hm)**2)) / den_all
            ! interior margin at least the KB support, so the shift-invariance
            ! approximation is not judged on the boundary where it is known to differ
            margin  = 4
            lo      = margin + 1
            hi      = BOX - margin
            den_int = max(1.0, sqrt(sum(hm(lo:hi,lo:hi,lo:hi)**2)))
            err_int = sqrt(sum((hk(lo:hi,lo:hi,lo:hi)-hm(lo:hi,lo:hi,lo:hi))**2)) / den_int
            err_max = maxval(abs(hk-hm)) / max(1.0, maxval(abs(hm)))
            write(logfhandle,'(a,es14.6)') '    relative error, all voxels = ', err_all
            write(logfhandle,'(a,es14.6)') '    relative error, interior   = ', err_int
            write(logfhandle,'(a,es14.6)') '    relative maximum error     = ', err_max
            call gate%metric('kernel_interior_rel_error', err_int, EPS_INTERIOR, .not. err_int > EPS_INTERIOR, upper=.true.)
            if( .not. (err_int <= EPS_INTERIOR) )then
                write(logfhandle,'(a)') '    FAIL: kernelized operator disagrees with the matrix-free reference'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: kernelized operator agrees with the reference in the interior'
            endif
            dp_p_hq = recop%dot_real_volume(p_probe, hm)
            dp_hp_q = recop%dot_real_volume(p_probe, hk)
            energy_ratio = real(dp_hp_q / max(abs(dp_p_hq), epsilon(1.0_dp)))
            write(logfhandle,'(a,es14.6)') '    kernel/matrix-free probe energy ratio = ', energy_ratio
            ! A scale error of a few percent would pass the interior check above but
            ! is exactly what a drift in the analytic constant would look like, so
            ! assert on it directly: the least-squares scale of the data terms (the
            ! lambda ridge is common to both) on a centred Gaussian probe
            allocate(g_probe(BOX,BOX,BOX))
            do k = 1, BOX
                do j = 1, BOX
                    do i = 1, BOX
                        dx = real(i)-ctr; dy = real(j)-ctr; dz = real(k)-ctr
                        g_probe(i,j,k) = exp(-(dx*dx+dy*dy+dz*dz)/(2.0*(0.15*real(BOX))**2))
                    end do
                end do
            end do
            lambda_eff = recop%get_effective_lambda()
            hm = recop%apply_normal_matrixfree(g_probe) - lambda_eff * g_probe
            hk = recop%apply_normal_kernel(g_probe)     - lambda_eff * g_probe
            kscale = 1.0
            if( sum(real(hk,dp)**2) > 0.0_dp ) kscale = real(sum(real(hm,dp)*real(hk,dp)) / sum(real(hk,dp)**2))
            deallocate(g_probe)
            write(logfhandle,'(a,f10.6)') '    measured kernel scale (1.0 = analytic padsc**2 exact) = ', kscale
            call gate%metric('kernel_scale_deviation', abs(kscale - 1.0), KSCALE_TOL, .not. abs(kscale - 1.0) > KSCALE_TOL, &
                &upper=.true.)
            if( .not. (abs(kscale - 1.0) <= KSCALE_TOL) )then
                write(logfhandle,'(a)') '    FAIL: kernel scale has drifted from the analytic constant'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: analytic kernel scale is correct'
            endif

            ! Fixed-iteration solve comparison: reported, not gated.
            ! Same RHS, initial state and iteration count prevent convergence-stop
            ! jitter from masquerading as an operator difference.
            allocate(recon_mf(BOX,BOX,BOX), recon_kernel(BOX,BOX,BOX), source=0.0)
            call recop%set_op_mode(REC_OP_MATRIXFREE)
            call recop%solve_accum(recon_mf, maxits=KERNEL_COMPARE_ITS, rtol=0.0)
            call recop%set_op_mode(REC_OP_KERNEL)
            call recop%solve_accum(recon_kernel, maxits=KERNEL_COMPARE_ITS, rtol=0.0)
            solution_err = sqrt(sum((recon_kernel-recon_mf)**2)) / &
                &max(1.0, sqrt(sum(recon_mf*recon_mf)))
            solution_norm_ratio = sqrt(sum(recon_kernel*recon_kernel)) / &
                &max(1.0, sqrt(sum(recon_mf*recon_mf)))
            write(logfhandle,'(a,i0,a,es14.6)') '    fixed-', KERNEL_COMPARE_ITS, &
                &'-iteration solution rel_err = ', solution_err
            write(logfhandle,'(a,es14.6)') '    fixed-iteration solution norm ratio = ', solution_norm_ratio
            deallocate(recon_mf, recon_kernel)
        else
            write(logfhandle,'(a)') '>>> STAGE 3 SKIPPED: an earlier stage failed'
        endif

        ! ========= STAGE 4: kernel invariants and preconditioner =========
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 4: kernel invariants and preconditioner'
            khat_a = recop%apply_normal_kernel(p_probe)
            ! changing ONLY the shifts must leave the normal operator unchanged: the
            ! shift is a unit-modulus phase and cancels in |T|^2
            do i = 1, NPROJS
                call projdirs%get_ori(i, e)
                call e%set_shift([-2.0+0.11*real(i), 3.0-0.07*real(i)])
                call projdirs%set_ori(i, e)
            end do
            call recop%prep_particles(projdirs, use_ctf=.true., inv_sig2=1.0/sig2arr)
            call accumulate_all(recop, y_planes, NPROJS, .true.)
            khat_b = recop%apply_normal_kernel(p_probe)
            kdiff  = sqrt(sum((khat_b-khat_a)**2)) / max(1.0, sqrt(sum(khat_a*khat_a)))
            write(logfhandle,'(a,es14.6)') '    relative change after shift-only edit = ', kdiff
            ! measured bit-identical (the shift cancels in |T|**2); 1e-5 is round-off slack
            call gate%metric('kernel_change_shifts_only', kdiff, 1.0e-5, .not. kdiff > 1.0e-5, upper=.true.)
            if( .not. (kdiff <= 1.0e-5) )then
                write(logfhandle,'(a)') '    FAIL: kernel changed when only shifts changed'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: kernel is shift-invariant'
            endif
            ! changing a CTF MUST change it
            do i = 1, NPROJS
                call projdirs%get_ori(i, e)
                ctfparms = e%get_ctfvars()
                ctfparms%dfx = ctfparms%dfx + 0.7
                ctfparms%dfy = ctfparms%dfy + 0.7
                call e%set_ctfvars(ctfparms)
                call projdirs%set_ori(i, e)
            end do
            call recop%prep_particles(projdirs, use_ctf=.true., inv_sig2=1.0/sig2arr)
            call accumulate_all(recop, y_planes, NPROJS, .true.)
            khat_b = recop%apply_normal_kernel(p_probe)
            kdiff  = sqrt(sum((khat_b-khat_a)**2)) / max(1.0, sqrt(sum(khat_a*khat_a)))
            write(logfhandle,'(a,es14.6)') '    relative change after CTF edit        = ', kdiff
            ! a negative control: the change measures 0.44; 1e-4 only rules out none
            call gate%metric('kernel_change_ctf', kdiff, 1.0e-4, kdiff >= 1.0e-4)
            if( .not. (kdiff >= 1.0e-4) )then
                write(logfhandle,'(a)') '    FAIL: kernel did not change when the CTF changed'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: kernel tracks the CTF'
            endif
            ! the accumulation of the edited CTFs rebuilt the preconditioner too
            call recop%set_op_mode(REC_OP_MATRIXFREE)
            hm = recop%apply_normal_matrixfree(p_probe)
            call gate%check('operator_finite_after_rebuild', .not. any(hm /= hm))
            if( any(hm /= hm) )then
                write(logfhandle,'(a)') '    FAIL: operator produced non-finite values after the rebuild'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: preconditioner rebuilt, operator still finite'
            endif
        else
            write(logfhandle,'(a)') '>>> STAGE 4 SKIPPED: an earlier stage failed'
        endif

        ! ================== STAGE 5: streaming accumulation ==================
        ! begin_accum/accumulate_batch/end_accum/solve_accum must reproduce what
        ! solve() produces from all planes at once, and the kernel must not depend
        ! on the batching. The kernels must agree near single-precision roundoff;
        ! the fixed-step solution has its own bound because the reciprocal
        ! preconditioner and CG recurrence amplify that input perturbation.
        ! BATCHSZ is deliberately not a divisor of NPROJS so the short final batch
        ! is exercised.
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 5: streaming accumulation vs monolithic solve'
            call recop%prep_particles(projdirs, use_ctf=.true., inv_sig2=1.0/sig2arr)
            ! regenerate observations: stage 4 edited the shifts and CTFs
            call project_planes(xdiv, projdirs, y_planes, .true.)
            ! BOTH paths run a FIXED number of iterations with the tolerance
            ! disabled. Comparing two tolerance-stopped solves is meaningless:
            ! round-off in the accumulators can put the stopping decision one
            ! iteration apart, and a single CG step near convergence moves the
            ! solution by O(rtol) -- orders of magnitude above anything worth
            ! asserting. Forcing identical steps leaves accumulator round-off as the
            ! only difference between the two paths, which is what is being tested.
            ! reference path: one shot (the right-hand side of apply_adjoint_all), with the
            ! preconditioner of a single-batch accumulation
            call accumulate_all(recop, y_planes, NPROJS, .false.)
            recon = 0.0
            call recop%solve(y_planes, recon, maxits=STREAM_ITS, rtol=0.0, &
                &niters=niters, outcome=solver_outcome)
            write(logfhandle,'(a,i0,a)') '    monolithic: ', niters, ' iterations'
            call gate%check('fixed_iteration_solver_outcome', .not. (trim(solver_outcome%stop_reason) /= 'fixed_iterations' &
                &.or. solver_outcome%iteration_count /= STREAM_ITS .or. solver_outcome%converged))
            if( trim(solver_outcome%stop_reason) /= 'fixed_iterations' .or. &
                &solver_outcome%iteration_count /= STREAM_ITS .or. solver_outcome%converged )then
                write(logfhandle,'(a)') '    FAIL: fixed-iteration solver outcome is inconsistent'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: fixed-iteration solver outcome is explicit'
            endif
            ! Two streaming runs, so a failure localizes itself rather than just
            ! reporting a number: ONE batch covering everything shares the
            ! reference's preconditioner and isolates the fused right-hand side, and
            ! many batches add the per-batch indexing of B and D on top. If
            ! single-batch agrees and multi-batch does not, the fault is in the
            ! batch range handling; if neither agrees, it is in the
            ! accumulate/fold path shared by both.
            allocate(recon_str(BOX,BOX,BOX))
            do j = 1, 2
                if( j == 1 )then
                    nb = NPROJS ! single batch
                else
                    nb = BATCHSZ ! many batches, short final one
                endif
                call accumulate_all(recop, y_planes, nb, .false.)
                recon_str = 0.0
                call recop%solve_accum(recon_str, maxits=STREAM_ITS, rtol=0.0, niters=niters)
                stream_err = sqrt(sum((recon_str-recon)**2)) / max(1.0, sqrt(sum(recon*recon)))
                write(logfhandle,'(a,i3,a,es14.6)') '    batch size ', nb, ': rel_err(x) = ', stream_err
                call gate%metric('fused_solve_rel_error_batch'//int2str(nb), stream_err, STREAM_SOLVE_RELTOL, &
                    &.not. stream_err > STREAM_SOLVE_RELTOL, upper=.true.)
                if( .not. (stream_err <= STREAM_SOLVE_RELTOL) )then
                    write(logfhandle,'(a)') '    FAIL: fused accumulation changes the fixed-step solve beyond tolerance'
                    all_ok = .false.
                else
                    write(logfhandle,'(a)') '    PASS: streaming accumulation reproduces the monolithic solve'
                endif
            end do
            ! Production always uses the kernel operator, which reaches it through
            ! end_accum(.true.) -- a branch the runs above never touch, since they
            ! pass .false. Deriving Khat from a batched accumulator must match
            ! deriving it from a single pass, or the default path is untested.
            call accumulate_all(recop, y_planes, NPROJS, .true.)
            khat_a = recop%apply_normal_kernel(p_probe)
            call accumulate_all(recop, y_planes, BATCHSZ, .true.)
            khat_b = recop%apply_normal_kernel(p_probe)
            kdiff  = sqrt(sum((khat_b-khat_a)**2)) / max(1.0, sqrt(sum(khat_a*khat_a)))
            write(logfhandle,'(a,i3,a,es14.6)') '    kernel batch size ', BATCHSZ, &
                &': batched vs single-pass rel_err = ', kdiff
            call gate%metric('streamed_kernel_rel_diff_batch'//int2str(BATCHSZ), kdiff, STREAM_ACCUM_RELTOL, &
                &.not. kdiff > STREAM_ACCUM_RELTOL, upper=.true.)
            if( .not. (kdiff <= STREAM_ACCUM_RELTOL) )then
                write(logfhandle,'(a)') '    FAIL: kernel built from a batched accumulator differs'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: kernel is identical either way'
            endif
            ! Distributed contract: workers publish raw, unfolded B and D. The
            ! master adds artifacts in ascending part order and only then folds and
            ! finalizes. Split the same particle sequence into two artifacts so the
            ! gate covers serialization, fixed-order reduction and master-only
            ! finalization without involving a scheduler.
            raw_part1 = 'test_rec_raw_part1.dat'
            raw_part2 = 'test_rec_raw_part2.dat'
            call recop%begin_accum
            call recop%accumulate_batch(y_planes(:,:,1:NPROJS/2), NPROJS/2, 1)
            call recop%write_raw_accum(raw_part1, 1, 0, 1, 2, NPROJS/2, 'rec3D_solve_test_v1')
            call recop%begin_accum
            call recop%accumulate_batch(y_planes(:,:,NPROJS/2+1:NPROJS), NPROJS/2, NPROJS/2+1)
            call recop%write_raw_accum(raw_part2, 1, 0, 2, 2, NPROJS/2, 'rec3D_solve_test_v1')
            call recop%end_accum(.false.)
            call rec_reduce%new(BOX, SMPD, LAMBDA)
            call rec_reduce%begin_reduction
            nraw_total = 0
            call rec_reduce%add_raw_accum(raw_part1, 1, 0, 1, 2, 'rec3D_solve_test_v1', nraw)
            nraw_total = nraw_total + nraw
            call rec_reduce%add_raw_accum(raw_part2, 1, 0, 2, 2, 'rec3D_solve_test_v1', nraw)
            nraw_total = nraw_total + nraw
            ! the reduced raw sums against one pass over every particle, both accumulators still open
            call recop%begin_accum
            call recop%accumulate_batch(y_planes(:,:,1:NPROJS), NPROJS, 1)
            call compare_raw(rec_reduce, recop, b_err, d_err)
            call recop%end_accum(.false.)
            call rec_reduce%end_accum(.true.)
            khat_b = rec_reduce%apply_normal_kernel(p_probe)
            kdiff  = sqrt(sum((khat_b-khat_a)**2)) / max(1.0, sqrt(sum(khat_a*khat_a)))
            write(logfhandle,'(a,i0,3(a,es14.6))') '    raw reduction particles ', nraw_total, &
                &': rel_err(B) = ', b_err, '   rel_err(D) = ', d_err, '   rel_err(kernel) = ', kdiff
            call gate%metric('raw_reduction_rhs_rel_error', b_err, STREAM_ACCUM_RELTOL, &
                &.not. b_err > STREAM_ACCUM_RELTOL, upper=.true.)
            call gate%metric('raw_reduction_density_rel_error', d_err, STREAM_ACCUM_RELTOL, &
                &.not. d_err > STREAM_ACCUM_RELTOL, upper=.true.)
            call gate%metric('raw_reduction_kernel_rel_diff', kdiff, STREAM_ACCUM_RELTOL, &
                &.not. kdiff > STREAM_ACCUM_RELTOL, upper=.true.)
            call gate%check('raw_reduction_holds_every_projection', nraw_total == NPROJS)
            if( nraw_total /= NPROJS .or. .not. (b_err <= STREAM_ACCUM_RELTOL .and. d_err <= STREAM_ACCUM_RELTOL .and. &
                &kdiff <= STREAM_ACCUM_RELTOL) )then
                write(logfhandle,'(a)') '    FAIL: raw fixed-order reduction differs from single-pass accumulation'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: raw fixed-order reduction reproduces single-pass accumulation'
            endif
            call rec_reduce%kill
            call del_file(raw_part1)
            call del_file(raw_part2)
            call raw_part1%kill
            call raw_part2%kill
        else
            write(logfhandle,'(a)') '>>> STAGE 5 SKIPPED: an earlier stage failed'
        endif

        ! ==================== STAGE 6: deapodization ====================
        ! From envelope-free sections the deapodized solve must return the phantom: closer to it than
        ! its apodized (x env) or doubly corrected (x/env) versions, which a missing or doubled
        ! correction would return.
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 6: deapodization against envelope-free observations'
            call projdirs%new(NPROJS, .false.)
            call projdirs%spiral
            call project_planes(xdiv, projdirs, y_planes, .false.)
            call recop%prep_particles(projdirs)
            allocate(recon_on(BOX,BOX,BOX), source=0.0)
            call recop%solve(y_planes, recon_on, maxits=40, rtol=1.0e-3, niters=niters)
            corr_on   = corr_of(recon_on, phantom)
            corr_apod = corr_of(recon_on / invenv, phantom)
            corr_over = corr_of(recon_on * invenv, phantom)
            write(logfhandle,'(a,i0,a,3f9.5)') '    deapodized solve: ', niters, &
                &' iters, corr (x, x env, x/env) = ', corr_on, corr_apod, corr_over
            call gate%metric('deapodization_corr_gain', corr_on - max(corr_apod, corr_over), 0., &
                &corr_on > max(corr_apod, corr_over))
            if( .not. (corr_on > max(corr_apod, corr_over)) )then
                write(logfhandle,'(a)') '    FAIL: the deapodized solve does not return the envelope-free volume'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: the deapodized solve returns the envelope-free volume'
            endif
        else
            write(logfhandle,'(a)') '>>> STAGE 6 SKIPPED: an earlier stage failed'
        endif

        ! ============ STAGE 7: symmetry by coordinate replication ============
        ! Replication over c2 must build the same Khat and b as the c2-expanded particle set at c1 (policy
        ! sec. 6). Compared at operator level, not through a solve: the kernelized operator is only nearly SPD.
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 7: symmetry replication == particle-set expansion (c2, kernel)'
            call c1sym%new('c1')
            call c2sym%new('c2')
            nsym = c2sym%get_nsym()
            call recop%set_op_mode(REC_OP_KERNEL)
            ! fresh, well-conditioned data: spiral projections of the phantom, T = 1
            call projdirs%new(NPROJS, .false.)
            call projdirs%spiral
            if( allocated(y_planes) ) deallocate(y_planes)
            allocate(y_planes(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2), NPROJS))
            call project_planes(xdiv, projdirs, y_planes, .false.)
            ! Path A: in-operator replication over c2 on NPROJS particles
            call recop%set_sym(c2sym)
            call recop%prep_particles(projdirs)
            call accumulate_all(recop, y_planes, NPROJS, .true.)
            khat_a = recop%apply_normal_kernel(p_probe)
            b_mono = recop%apply_adjoint_all(y_planes)
            ! Path B: explicit c1 build of the c2-expanded particle set. The mate
            ! orientation is composed through sym%apply -- production's own symmetry
            ! adaptor, the one commander_reconstruct3D reaches through insert_fplane
            ! -- NOT by repeating the reconstructor's internal matmul(R_i, S_g). That
            ! is the point: composing both paths the same way would make this stage
            ! agree under a transposed or reversed composition too, and prove
            ! nothing. Going through sym%apply makes the stage an assertion that the
            ! operator's convention IS production's.
            call projdirs_exp%new(NPROJS*nsym, .false.)
            allocate(y_exp(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2), NPROJS*nsym))
            c = 0
            do i = 1, NPROJS
                call projdirs%get_ori(i, e)
                do g = 1, nsym
                    c = c + 1
                    call c2sym%apply(e, g, e_exp)
                    call projdirs_exp%set_ori(c, e_exp)
                    y_exp(:,:,c) = y_planes(:,:,i)
                end do
            end do
            call recop%set_sym(c1sym) ! back to no replication
            call recop%prep_particles(projdirs_exp)
            call accumulate_all(recop, y_exp, NPROJS*nsym, .true.)
            khat_b = recop%apply_normal_kernel(p_probe)
            b_str  = recop%apply_adjoint_all(y_exp)
            kdiff      = sqrt(sum((khat_b-khat_a)**2)) / max(1.0, sqrt(sum(khat_a*khat_a)))
            stream_err = sqrt(sum((b_str -b_mono)**2)) / max(1.0, sqrt(sum(b_mono*b_mono)))
            write(logfhandle,'(a,es14.6,a,es14.6)') '    rel_err(Khat) = ', kdiff, '   rel_err(b) = ', stream_err
            ! measured 1.3e-6 (kernel) and 1.3e-7 (rhs) when added; 5e-3 is a loose slack
            call gate%metric('symmetry_kernel_rel_diff', kdiff, 5.0e-3, .not. kdiff > 5.0e-3, upper=.true.)
            call gate%metric('symmetry_rhs_rel_diff', stream_err, 5.0e-3, .not. stream_err > 5.0e-3, upper=.true.)
            call gate%check('symmetry_kernel_not_trivially_zero', sqrt(sum(khat_a*khat_a)) > TINY)
            if( .not. (kdiff <= 5.0e-3 .and. stream_err <= 5.0e-3) )then
                write(logfhandle,'(a)') '    FAIL: symmetry replication does not match the expanded-set build'
                all_ok = .false.
            else if( .not. (sqrt(sum(khat_a*khat_a)) > TINY) )then
                write(logfhandle,'(a)') '    FAIL: replicated kernel is trivially zero'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: symmetry replication equals the expanded-set build'
            endif
        else
            write(logfhandle,'(a)') '>>> STAGE 7 SKIPPED: an earlier stage failed'
        endif

        ! ============ STAGE 8: lambda scaling with effective data mass ============
        ! If every weighted observation is duplicated, B and H_data both double.
        ! A fixed absolute lambda would then become half as strong. Relative lambda
        ! must double with D so the complete normal system is scaled uniformly and
        ! a fixed-iteration PCG solve remains invariant.
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 8: lambda scaling with effective data mass'
            call recop%kill
            call recop%new(BOX, SMPD, 0.0)
            call recop%set_lambda_relative(MASS_LAMBDA_REL)
            call projdirs%new(NPROJS, .false.)
            call projdirs%spiral
            call project_planes(xdiv, projdirs, y_planes, .false.)
            call recop%prep_particles(projdirs)
            call recop%begin_accum
            call recop%accumulate_batch(y_planes, NPROJS, 1)
            call recop%end_accum(.true.)
            call recop%set_op_mode(REC_OP_KERNEL)
            data_scale = recop%get_data_scale()
            lambda_eff = recop%get_effective_lambda()
            allocate(recon_mass(BOX,BOX,BOX), source=0.0)
            call recop%solve_accum(recon_mass, maxits=2, rtol=0.0)

            call projdirs_exp%kill
            call projdirs_exp%new(2*NPROJS, .false.)
            do i = 1, NPROJS
                call projdirs%get_ori(i, e)
                call projdirs_exp%set_ori(i, e)
                call projdirs_exp%set_ori(NPROJS+i, e)
            end do
            if( allocated(y_exp) ) deallocate(y_exp)
            allocate(y_exp(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2), 2*NPROJS))
            y_exp(:,:,1:NPROJS)          = y_planes
            y_exp(:,:,NPROJS+1:2*NPROJS) = y_planes
            ! Reach the doubled-data solve through the production distributed
            ! boundary: two raw worker artifacts, fixed-order master reduction,
            ! then relative-lambda derivation from the reduced D.
            raw_part1 = 'test_rec_mass_part1.dat'
            raw_part2 = 'test_rec_mass_part2.dat'
            call recop%kill
            call recop%new(BOX, SMPD, 0.0)
            call recop%prep_particles(projdirs_exp)
            call recop%begin_accum
            call recop%accumulate_batch(y_exp(:,:,1:NPROJS), NPROJS, 1)
            call recop%write_raw_accum(raw_part1, 1, 0, 1, 2, NPROJS, 'rec_lambda_mass_v1')
            call recop%begin_accum
            call recop%accumulate_batch(y_exp(:,:,NPROJS+1:2*NPROJS), NPROJS, NPROJS+1)
            call recop%write_raw_accum(raw_part2, 1, 0, 2, 2, NPROJS, 'rec_lambda_mass_v1')
            call recop%kill
            call rec_reduce%new(BOX, SMPD, 0.0)
            call rec_reduce%set_lambda_relative(MASS_LAMBDA_REL)
            call rec_reduce%begin_reduction
            call rec_reduce%add_raw_accum(raw_part1, 1, 0, 1, 2, 'rec_lambda_mass_v1', nraw)
            call rec_reduce%add_raw_accum(raw_part2, 1, 0, 2, 2, 'rec_lambda_mass_v1', nraw)
            call rec_reduce%end_accum(.true.)
            call rec_reduce%set_op_mode(REC_OP_KERNEL)
            data_scale_dup = rec_reduce%get_data_scale()
            lambda_eff_dup = rec_reduce%get_effective_lambda()
            allocate(recon_mass_dup(BOX,BOX,BOX), source=0.0)
            call rec_reduce%solve_accum(recon_mass_dup, maxits=2, rtol=0.0)

            mass_scale_err = abs(data_scale_dup - 2.0*data_scale) / max(TINY, 2.0*data_scale)
            mass_lambda_err = abs(lambda_eff_dup - 2.0*lambda_eff) / max(TINY, 2.0*lambda_eff)
            mass_solution_err = sqrt(sum((recon_mass_dup-recon_mass)**2)) / &
                &max(1.0, sqrt(sum(recon_mass*recon_mass)))
            write(logfhandle,'(a,es14.6,a,es14.6)') '    data scale: original = ', data_scale, &
                &' duplicated = ', data_scale_dup
            write(logfhandle,'(a,es14.6,a,es14.6)') '    lambda_eff: original = ', lambda_eff, &
                &' duplicated = ', lambda_eff_dup
            write(logfhandle,'(a,es14.6,a,es14.6,a,es14.6)') '    rel_err(scale x2) = ', mass_scale_err, &
                &' rel_err(lambda x2) = ', mass_lambda_err, ' rel_err(solution) = ', mass_solution_err
            call gate%metric('mass_scale_rel_error', max(mass_scale_err, mass_lambda_err), MASS_SCALE_RELTOL, &
                &mass_scale_err <= MASS_SCALE_RELTOL .and. mass_lambda_err <= MASS_SCALE_RELTOL, upper=.true.)
            call gate%metric('mass_solution_rel_error', mass_solution_err, MASS_SOLVE_RELTOL, &
                &.not. mass_solution_err > MASS_SOLVE_RELTOL, upper=.true.)
            if( .not. (mass_scale_err <= MASS_SCALE_RELTOL .and. mass_lambda_err <= MASS_SCALE_RELTOL) )then
                write(logfhandle,'(a)') '    FAIL: effective lambda does not scale with duplicated data'
                all_ok = .false.
            else if( .not. (mass_solution_err <= MASS_SOLVE_RELTOL) )then
                write(logfhandle,'(a)') '    FAIL: relative lambda changes the solution under data duplication'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: relative lambda preserves the solution across data mass'
            endif
            call del_file(raw_part1)
            call del_file(raw_part2)
            call raw_part1%kill
            call raw_part2%kill
        else
            write(logfhandle,'(a)') '>>> STAGE 8 SKIPPED: an earlier stage failed'
        endif

        ! ============ STAGE 9: cropped accumulator and kernel invariants ============
        ! A cropped reconstruction covers the same physical extent with fewer
        ! Fourier samples. Native and cropped operators must therefore deposit the
        ! same raw sufficient statistics inside the common band, provided the crop
        ! boundary and the KB stencil are excluded. The cropped Khat must also
        ! retain the matrix-free equivalence already required at the native box.
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 9: full vs cropped raw accumulators and cropped kernel'
            call recop%kill
            call recop%new(BOX, SMPD, 0.0)
            call projdirs%kill
            call projdirs%new(NPROJS, .false.)
            call projdirs%spiral
            call projdirs_crop%new(NPROJS, .false.)
            crop_factor = real(CROP_BOX) / real(BOX)
            do i = 1, NPROJS
                call projdirs%get_ori(i, e)
                g = mod(i-1, NCTF) + 1
                ctfparms%smpd = SMPD; ctfparms%kv = KV; ctfparms%cs = CS; ctfparms%fraca = FRACA
                ctfparms%dfx = DFX_VALS(g); ctfparms%dfy = DFX_VALS(g)+ASTIG_VALS(g)
                ctfparms%angast = ANGAST_VALS(g); ctfparms%phshift = 0.
                shift = [1.0+0.3*real(mod(i-1,5)), -1.0+0.2*real(mod(i-1,7))]
                call e%set_ctfvars(ctfparms)
                call e%set_shift(shift)
                call projdirs%set_ori(i, e)
                ctfparms%smpd = CROP_SMPD
                call e%set_ctfvars(ctfparms)
                call e%set_shift(shift*crop_factor)
                call projdirs_crop%set_ori(i, e)
            enddo
            call project_planes(xdiv, projdirs, y_planes, .true.)
            call recop%prep_particles(projdirs, use_ctf=.true., inv_sig2=1.0/sig2arr)
            call recop%begin_accum
            call recop%accumulate_batch(y_planes, NPROJS, 1)
            call recop%get_raw_accum(braw_full, draw_full)

            call rec_crop%new(CROP_BOX, CROP_SMPD, 0.0)
            lims2_crop = rec_crop%get_lims2()
            lims3_crop = rec_crop%lims3
            allocate(sig2_crop(0:CROP_BOX/2), source=sig2arr(0:CROP_BOX/2))
            allocate(y_crop(lims2_crop(1,1):lims2_crop(1,2), &
                           &lims2_crop(2,1):lims2_crop(2,2), NPROJS))
            y_crop = y_planes(lims2_crop(1,1):lims2_crop(1,2), &
                &lims2_crop(2,1):lims2_crop(2,2),:)
            call rec_crop%prep_particles(projdirs_crop, use_ctf=.true., inv_sig2=1.0/sig2_crop)
            call rec_crop%begin_accum
            call rec_crop%accumulate_batch(y_crop, NPROJS, 1)
            call rec_crop%get_raw_accum(braw_crop, draw_crop)
            raw_ml = 'test_rec_ml_prior.dat'
            call rec_crop%write_raw_accum(raw_ml, 1, 0, 1, 1, NPROJS, 'rec_ml_prior_v1')

            raw_lim    = CROP_BOX - 5
            crop_b_num = 0.0_dp
            crop_b_den = 0.0_dp
            crop_d_num = 0.0_dp
            crop_d_den = 0.0_dp
            do mraw = lims3_crop(3,1), lims3_crop(3,2)
                do kraw = lims3_crop(2,1), lims3_crop(2,2)
                    do hraw = lims3_crop(1,1), lims3_crop(1,2)
                        if( hraw*hraw + kraw*kraw + mraw*mraw > raw_lim*raw_lim ) cycle
                        crop_b_num = crop_b_num + real(abs(braw_crop(hraw,kraw,mraw) - &
                            &braw_full(hraw,kraw,mraw))**2,dp)
                        crop_b_den = crop_b_den + real(abs(braw_full(hraw,kraw,mraw))**2,dp)
                        crop_d_num = crop_d_num + real((draw_crop(hraw,kraw,mraw) - &
                            &draw_full(hraw,kraw,mraw))**2,dp)
                        crop_d_den = crop_d_den + real(draw_full(hraw,kraw,mraw)**2,dp)
                    enddo
                enddo
            enddo
            crop_b_err = real(sqrt(crop_b_num / max(1.0_dp,crop_b_den)))
            crop_d_err = real(sqrt(crop_d_num / max(1.0_dp,crop_d_den)))
            write(logfhandle,'(a,es14.6,a,es14.6)') '    common-band rel_err(B) = ', crop_b_err, &
                &' rel_err(D) = ', crop_d_err
            call gate%metric('crop_raw_rel_error', max(crop_b_err, crop_d_err), CROP_RAW_RELTOL, &
                &crop_b_err <= CROP_RAW_RELTOL .and. crop_d_err <= CROP_RAW_RELTOL, upper=.true.)
            if( .not. (crop_b_err <= CROP_RAW_RELTOL .and. crop_d_err <= CROP_RAW_RELTOL) )then
                write(logfhandle,'(a)') '    FAIL: cropped raw accumulators disagree with the full-box common band'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: cropped raw accumulators preserve the full-box common band'
            endif

            call rec_crop%end_accum(.true.)
            allocate(p_crop(CROP_BOX,CROP_BOX,CROP_BOX))
            call random_number(p_crop)
            p_crop = p_crop - 0.5
            hm_crop = rec_crop%apply_normal_matrixfree(p_crop)
            hk_crop = rec_crop%apply_normal_kernel(p_crop)
            margin = 4
            lo = margin + 1
            hi = CROP_BOX - margin
            crop_kernel_err = sqrt(sum((hk_crop(lo:hi,lo:hi,lo:hi) - &
                &hm_crop(lo:hi,lo:hi,lo:hi))**2)) / &
                &max(1.0,sqrt(sum(hm_crop(lo:hi,lo:hi,lo:hi)**2)))
            write(logfhandle,'(a,es14.6)') '    cropped kernel interior rel_err = ', crop_kernel_err
            call gate%metric('crop_kernel_rel_error', crop_kernel_err, EPS_INTERIOR, .not. crop_kernel_err > EPS_INTERIOR, &
                &upper=.true.)
            if( .not. (crop_kernel_err <= EPS_INTERIOR) )then
                write(logfhandle,'(a)') '    FAIL: cropped kernel disagrees with the matrix-free reference'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: cropped kernel agrees with the matrix-free reference'
            endif
        else
            write(logfhandle,'(a)') '>>> STAGE 9 SKIPPED: an earlier stage failed'
        endif

        ! ============ STAGE 10: FSC/SSNR ML prior operator ============
        ! Replay the cropped raw artifact so the prior is derived only after D is
        ! available, as the production two-map path does after the base
        ! independent-half FSC has been measured.
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 10: FSC/SSNR ML prior positivity and operator parity'
            call rec_ml%new(CROP_BOX, CROP_SMPD, 0.0)
            call rec_ml%prep_particles(projdirs_crop, use_ctf=.true., inv_sig2=1.0/sig2_crop)
            call rec_ml%begin_reduction
            call rec_ml%add_raw_accum(raw_ml, 1, 0, 1, 1, 'rec_ml_prior_v1', nraw)
            allocate(fsc_prior(CROP_BOX/2), source=0.5)
            do i = 1, size(fsc_prior)
                fsc_prior(i) = max(0.05, 0.9 - 0.1*real(i-1))
            enddo
            call rec_ml%set_ml_prior(fsc_prior, 1.0, 100.0)
            call rec_ml%end_accum(.true.)
            ! the summary stops on a prior without positive bins and on non-finite ratios
            call rec_ml%get_ml_prior_stats(ml_prior_npositive, ml_prior_positive_min, ml_prior_positive_max, &
                &ml_prior_to_khat_l1, ml_prior_to_khat_rms)
            write(logfhandle,'(a,i0,4(a,es14.6))') '    positive bins = ', ml_prior_npositive, &
                &' min+ = ', ml_prior_positive_min, ' max+ = ', ml_prior_positive_max, &
                &' prior/Khat L1 = ', ml_prior_to_khat_l1, ' RMS = ', ml_prior_to_khat_rms
            l_stage_ok = ml_prior_npositive > 0 .and. ml_prior_positive_min > 0.0 .and. &
                &ml_prior_positive_max >= ml_prior_positive_min .and. &
                &ml_prior_to_khat_l1 > 0.0 .and. ml_prior_to_khat_rms > 0.0
            call gate%check('ml_prior_summary_consistent', l_stage_ok)
            if( .not. l_stage_ok )then
                write(logfhandle,'(a)') '    FAIL: ML prior summary diagnostics are inconsistent'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: ML prior summary diagnostics are consistent'
            endif
            hm_ml = rec_ml%apply_normal_matrixfree(p_crop)
            hk_ml = rec_ml%apply_normal_kernel(p_crop)
            margin = 4
            lo = margin + 1
            hi = CROP_BOX - margin
            ml_kernel_err = sqrt(sum((hk_ml(lo:hi,lo:hi,lo:hi) - &
                &hm_ml(lo:hi,lo:hi,lo:hi))**2)) / &
                &max(1.0,sqrt(sum(hm_ml(lo:hi,lo:hi,lo:hi)**2)))
            ml_prior_energy = sum(real(p_crop,dp) * real(hk_ml-hk_crop,dp))
            write(logfhandle,'(a,es14.6,a,es14.6)') '    ML kernel interior rel_err = ', ml_kernel_err, &
                &' dot(p,P_tau*p) = ', real(ml_prior_energy)
            call gate%metric('ml_kernel_rel_error', ml_kernel_err, EPS_INTERIOR, .not. ml_kernel_err > EPS_INTERIOR, upper=.true.)
            call gate%check('ml_prior_adds_positive_energy', ml_prior_energy > 0.0_dp)
            if( .not. (ml_kernel_err <= EPS_INTERIOR) )then
                write(logfhandle,'(a)') '    FAIL: ML kernel disagrees with the matrix-free reference'
                all_ok = .false.
            else if( .not. (ml_prior_energy > 0.0_dp) )then
                write(logfhandle,'(a)') '    FAIL: ML prior does not add positive quadratic energy'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: ML prior preserves operator parity and adds positive energy'
            endif
            call del_file(raw_ml)
            call raw_ml%kill
        else
            write(logfhandle,'(a)') '>>> STAGE 10 SKIPPED: an earlier stage failed'
        endif

        ! ============ STAGE 11: prepared-observation parity (FLEX planes vs PCG) ============
        ! Cropping and edge tapering do not commute, so both preparations take a
        ! cropped particle through prep_rec_observation. The plane route FLEX reads is
        ! the fused crop/taper/pad/FFT chain of prep_imgs4rec; that routine leaves its
        ! cropped input in the tapered real-space state. Compare that input with
        ! the PCG preparation before route-specific transforms or accumulation.
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 11: prepared-observation parity for box_crop < box'
            call ptcl_native%new([BOX,BOX,1], SMPD)
            call ptcl_work%new([BOX,BOX,1], SMPD)
            call obs_g%new([CROP_BOX,CROP_BOX,1], CROP_SMPD)
            call obs_p%new([CROP_BOX,CROP_BOX,1], CROP_SMPD)
            npad = OSMPL_PAD_FAC * CROP_BOX
            call pad_g%new([npad,npad,1], CROP_SMPD)
            call mskimg%disc([BOX,BOX,1], SMPD, real(BOX)/3.0, lmsk_native)
            call mskimg%disc([CROP_BOX,CROP_BOX,1], CROP_SMPD, real(CROP_BOX)/3.0, lmsk_crop)
            call mskimg%kill
            ! deterministic particle: the phantom projected along z on a background ramp plus noise
            call ptcl_native%gauran(0., 0.3)
            proj2d = ptcl_native%get_rmat()
            do j = 1, BOX
                do i = 1, BOX
                    proj2d(i,j,1) = proj2d(i,j,1) + sum(phantom(i,j,:)) + 0.2*real(i)/real(BOX) - 0.1*real(j)/real(BOX)
                end do
            end do
            call ptcl_native%set_rmat(proj2d, .false.)
            ! plane route (prep_imgs4rec); obs_g retains the tapered crop
            call ptcl_work%copy(ptcl_native)
            call ptcl_work%norm_noise_fft_clip_shift(lmsk_native, obs_g, [0.,0.])
            call obs_g%ifft
            call obs_g%norm_noise_taper_edge_pad_fft(lmsk_crop, pad_g, renorm=.false.)
            allocate(obsg(CROP_BOX,CROP_BOX), obsp(CROP_BOX,CROP_BOX))
            rm_pad = obs_g%get_rmat()
            obsg   = rm_pad(:,:,1)
            ! PCG route
            call ptcl_work%copy(ptcl_native)
            call prep_rec_observation(ptcl_work, lmsk_native, obs_p, .true.)
            rm_pad = obs_p%get_rmat()
            obsp   = rm_pad(:,:,1)
            obs_scale = sum(obsg*obsp) / max(sum(obsp*obsp), TINY)
            obs_err   = sqrt(sum((obsg - obs_scale*obsp)**2) / max(sum(obsg**2), TINY))
            write(logfhandle,'(a,f10.6,a,es12.4)') '    plane/PCG observation scale = ', obs_scale, &
                &'  scaled relative error = ', obs_err
            call gate%metric('observation_parity_rel_error', obs_err, OBS_PARITY_RELTOL, .not. obs_err > OBS_PARITY_RELTOL, &
                &upper=.true.)
            if( .not. (obs_err <= OBS_PARITY_RELTOL) )then
                write(logfhandle,'(a)') '    FAIL: the plane route and PCG prepare different cropped observations'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: the plane route and PCG prepare the same cropped observation'
            endif
            call ptcl_native%kill
            call ptcl_work%kill
            call obs_g%kill
            call obs_p%kill
            call pad_g%kill
            deallocate(proj2d, rm_pad, obsg, obsp, lmsk_native, lmsk_crop)
        else
            write(logfhandle,'(a)') '>>> STAGE 11 SKIPPED: an earlier stage failed'
        endif

        ! ============ STAGE 12: support semantics and warm-start band stability ============
        ! The shipped PCG map is window*u with u solved on the hard domain window > 0.
        ! Verify that the shipped map has no leakage outside that domain and that
        ! repeated output-space warm starts do not shrink the soft window band (an
        ! extra window multiplication on solver entry would).
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 12: support semantics and warm-start band stability'
            call rec_c%new(BOX, SMPD, LAMBDA)
            call rec_c%set_window_sphere(SUPPORT_MSKRAD)
            call rec_c%prep_particles(projdirs, use_ctf=.true., inv_sig2=1.0/sig2arr)
            call rec_c%begin_accum
            call rec_c%accumulate_batch(y_planes, NPROJS, 1)
            call rec_c%end_accum(.true.)
            call rec_c%set_op_mode(REC_OP_KERNEL)
            allocate(x_c(BOX,BOX,BOX), source=0.0)
            call rec_c%solve_accum(x_c, maxits=SUPPORT_ITS, rtol=SUPPORT_RTOL, outcome=solver_outcome)
            write(logfhandle,'(a,a,a,i0,a,es12.4)') '    constrained solve: ', trim(solver_outcome%stop_reason), &
                &' after ', solver_outcome%iteration_count, ' iterations, residual = ', solver_outcome%final_rel_residual
            call gate%check('support_constrained_solve_positive_definite', &
                &trim(solver_outcome%stop_reason) /= PCG_STOP_INDEFINITE)
            if( trim(solver_outcome%stop_reason) == PCG_STOP_INDEFINITE )then
                write(logfhandle,'(a)') '    FAIL: the constrained solve lost positive-definiteness'
                all_ok = .false.
            endif
            ! the window itself, by the set_window_sphere recipe
            allocate(window(BOX,BOX,BOX), source=1.0)
            call wimg%new([BOX,BOX,BOX], SMPD)
            call wimg%set_rmat(window, .false.)
            call wimg%mask3D_soft(SUPPORT_MSKRAD, backgr=0.)
            window = wimg%get_rmat()
            call wimg%kill
            support_leak = maxval(abs(x_c), mask=window <= TINY)
            ! maxval passes over a NaN element
            if( any(x_c /= x_c) ) support_leak = huge(1.0)
            write(logfhandle,'(a,es14.6)') '    maximum outside-support magnitude = ', support_leak
            call gate%metric('support_leak', support_leak, TINY, support_leak <= TINY, upper=.true.)
            if( support_leak <= TINY )then
                write(logfhandle,'(a)') '    PASS: the constrained output is zero outside its support'
            else
                write(logfhandle,'(a)') '    FAIL: the constrained output leaks outside its support'
                all_ok = .false.
            endif
            rms_first = -1.0
            rms_last  = -1.0
            do irep = 1, SUPPORT_NREP
                call rec_c%solve_accum(x_c, maxits=2, rtol=0.0)
                call band_rms(x_c, rms_c)
                if( irep == 1 ) rms_first = rms_c
                rms_last = rms_c
                write(logfhandle,'(a,i3,a,es14.6)') '    warm start ', irep, ': band rms = ', rms_c
            end do
            call gate%metric('window_band_rms_ratio', rms_last / max(rms_first, TINY), SUPPORT_STABILITY_FRAC, &
                &rms_last >= SUPPORT_STABILITY_FRAC * rms_first)
            if( .not. (rms_last >= SUPPORT_STABILITY_FRAC * rms_first) )then
                write(logfhandle,'(a)') '    FAIL: the window band shrinks under repeated warm starts'
                all_ok = .false.
            else
                write(logfhandle,'(a)') '    PASS: the window band is stable under repeated warm starts'
            endif
            call rec_c%kill
            deallocate(x_c, window)
        else
            write(logfhandle,'(a)') '>>> STAGE 12 SKIPPED: an earlier stage failed'
        endif

        ! ========== STAGE 13: the exit iteration without its preconditioner application ==========
        ! mres_at_exit=.false. (refinement at fixed iterations) must leave the iterate's bytes as they are and report
        ! MRES of the iteration before the exit, marked by its iteration
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 13: fixed-iteration solve without the exit preconditioner application'
            call rec_c%new(BOX, SMPD, LAMBDA)
            call rec_c%set_window_sphere(SUPPORT_MSKRAD)
            call rec_c%prep_particles(projdirs, use_ctf=.true., inv_sig2=1.0/sig2arr)
            call rec_c%begin_accum
            call rec_c%accumulate_batch(y_planes, NPROJS, 1)
            call rec_c%end_accum(.true.)
            call rec_c%set_op_mode(REC_OP_KERNEL)
            allocate(x_c(BOX,BOX,BOX), x_m(BOX,BOX,BOX))
            l_stage_ok = .true.
            do i = 1, size(MRES_ITS)
                x_c = 0.
                x_m = 0.
                call rec_c%solve_accum(x_c, maxits=MRES_ITS(i), rtol=0.0, outcome=solver_outcome)
                call rec_c%solve_accum(x_m, maxits=MRES_ITS(i), rtol=0.0, outcome=mres_out, mres_at_exit=.false.)
                write(logfhandle,'(a,i2,a,es14.6,a,i2,a,es14.6,a,i2,a,l1)') '    k=', MRES_ITS(i), ' MRES ', &
                    &solver_outcome%final_rel_residual_m, ' (it', solver_outcome%final_rel_residual_m_iter, &
                    &'), without the exit application ', mres_out%final_rel_residual_m, ' (it', &
                    &mres_out%final_rel_residual_m_iter, '); iterates identical ', all(x_c == x_m)
                l_stage_ok = l_stage_ok .and. all(x_c == x_m)
                l_stage_ok = l_stage_ok .and. solver_outcome%final_rel_residual_m_iter == MRES_ITS(i)
                l_stage_ok = l_stage_ok .and. mres_out%final_rel_residual_m_iter == MRES_ITS(i) - 1
                l_stage_ok = l_stage_ok .and. mres_out%final_rel_residual_m == &
                    &solver_outcome%preconditioned_residual_history(MRES_ITS(i) - 1)
            end do
            call rec_c%kill
            deallocate(x_c, x_m)
            call gate%check('mres_before_exit_iterate_unchanged', l_stage_ok)
            if( l_stage_ok )then
                write(logfhandle,'(a)') '    PASS: same iterates; MRES of the iteration before the exit, marked so'
            else
                write(logfhandle,'(a)') '    FAIL: the exit iteration without its application changed the iterate or MRES'
                all_ok = .false.
            endif
        else
            write(logfhandle,'(a)') '>>> STAGE 13 SKIPPED: an earlier stage failed'
        endif

        ! ========== STAGE 14: the line-partial inner product ==========
        ! dot_real_volume against the double sum of the same single-precision inputs, relative to the sum, on the
        ! engine's kinds of product (squares, a positive diagonal form, a cross term); the bytes at forced teams
        if( all_ok )then
            write(logfhandle,'(a)') '>>> STAGE 14: line-partial inner product against the double sum, at forced teams'
            call rec_dot%new(DOT_BOX, SMPD, LAMBDA)
            allocate(dot_u(DOT_BOX,DOT_BOX,DOT_BOX), dot_v(DOT_BOX,DOT_BOX,DOT_BOX), dot_w(DOT_BOX,DOT_BOX,DOT_BOX))
            nthr_saved = 1
            !$ nthr_saved = omp_get_max_threads()
            dot_err_max = 0.
            l_dot_team  = .true.
            do iseed = 1, size(DOT_SEEDS)
                dot_seed = DOT_SEEDS(iseed)
                call set_fixed_seed(dot_seed)
                call random_number(dot_u); call random_number(dot_v); call random_number(dot_w)
                call check_line_partials(dot_u, dot_u, 'x.x, x in (0,1)')
                dot_u = dot_u - 0.5
                dot_v = dot_v - 0.5
                call check_line_partials(dot_u, dot_u, 'r.r          ')
                dot_w = dot_w * dot_u
                call check_line_partials(dot_u, dot_w, 'r.Dr, D > 0  ')
                dot_v = dot_u + dot_v
                call check_line_partials(dot_u, dot_v, 'r.(r+s)      ')
            end do
            deallocate(dot_u, dot_v, dot_w)
            call rec_dot%kill
            write(logfhandle,'(a,es10.3,a,es10.3)') '    largest relative error ', dot_err_max, ' tolerance ', DOT_RELTOL
            call gate%metric('dot_line_partial_rel_err', dot_err_max, DOT_RELTOL, dot_err_max <= DOT_RELTOL, upper=.true.)
            call gate%check('dot_line_partial_team_identical', l_dot_team)
            if( dot_err_max <= DOT_RELTOL .and. l_dot_team )then
                write(logfhandle,'(a)') '    PASS: line partials within tolerance of the double sum, the same bytes at every team'
            else
                write(logfhandle,'(a)') '    FAIL: line partials outside tolerance, or the team changes the bytes'
                all_ok = .false.
            endif
        else
            write(logfhandle,'(a)') '>>> STAGE 14 SKIPPED: an earlier stage failed'
        endif

        call recop%kill
        call rec_reduce%kill
        call rec_crop%kill
        call rec_ml%kill
        call projdirs%kill
        call projdirs_exp%kill
        call projdirs_crop%kill
        call e%kill
        call e_exp%kill
        call c1sym%kill
        call c2sym%kill
        call gate%check('every_stage_passed', all_ok)
        call gate%kill
        if( all_ok )then
            call simple_end('**** SIMPLE_TEST_REC3D_SOLVE NORMAL STOP ****')
        else
            THROW_HARD('TEST_REC3D_SOLVE FAILED')
        endif

    contains

        !> observations of vol at the orientations of os: the operator's gather of vol's padded transform
        !! (envelope-free for vol = phantom/env), times the transfer of each orientation when l_transfer
        subroutine project_planes( vol, os, planes, l_transfer )
            real,        intent(in)    :: vol(:,:,:)
            class(oris), intent(inout) :: os
            complex,     intent(inout) :: planes(lims2(1,1):,lims2(2,1):,:)
            logical,     intent(in)    :: l_transfer
            complex, allocatable :: cmat(:,:,:)
            type(image) :: padded
            type(ori)   :: o
            integer     :: iori
            call padded%new([recop%boxpd,recop%boxpd,recop%boxpd], SMPD)
            call padded%set_rmat(center_embed_real3d(vol, recop%boxpd), .false.)
            call padded%fft()
            cmat = padded%get_cmat()
            call padded%kill
            call o%new(.false.)
            do iori = 1, os%get_noris()
                call os%get_ori(iori, o)
                call recop%gather_plane(cmat, o%get_mat(), 0., planes(:,:,iori))
                if( l_transfer ) planes(:,:,iori) = planes(:,:,iori) * &
                    &recop%build_transfer(o%get_ctfvars(), o%get_2Dshift(), 1.0/sqrt(sig2arr))
            end do
            call o%kill
        end subroutine project_planes

        !> the right-hand side, preconditioner and (l_kernel) kernel of op from planes, accumulated in
        !! batches of nb as a worker does
        subroutine accumulate_all( op, planes, nb, l_kernel )
            class(reconstructor), intent(inout) :: op
            complex,              intent(in)    :: planes(lims2(1,1):,lims2(2,1):,:)
            integer,              intent(in)    :: nb
            logical,              intent(in)    :: l_kernel
            integer :: ib, nbatch
            call op%begin_accum
            do ib = 1, size(planes,3), nb
                nbatch = min(nb, size(planes,3) - ib + 1)
                call op%accumulate_batch(planes(:,:,ib:ib+nbatch-1), nbatch, ib)
            end do
            call op%end_accum(l_kernel)
        end subroutine accumulate_all

        real function corr_of( a, b )
            real, intent(in) :: a(:,:,:), b(:,:,:)
            real :: ma, mb, num, da, db
            ma  = sum(a)/real(size(a))
            mb  = sum(b)/real(size(b))
            num = sum((a-ma)*(b-mb))
            da  = sum((a-ma)**2)
            db  = sum((b-mb)**2)
            corr_of = num / sqrt(max(da*db, TINY))
        end function corr_of

        !> RMS of a volume over the window band [SUPPORT_BAND_LO, SUPPORT_BAND_HI]
        subroutine band_rms( vol, rms )
            real, intent(in)  :: vol(:,:,:)
            real, intent(out) :: rms
            integer :: n
            n = count(window >= SUPPORT_BAND_LO .and. window <= SUPPORT_BAND_HI)
            rms = 0.
            if( n > 0 ) rms = sqrt(sum(vol**2, mask=(window >= SUPPORT_BAND_LO .and. window <= SUPPORT_BAND_HI)) / real(n))
        end subroutine band_rms

        !> stage 14: one product by dot_real_volume at one thread against the double sum, then at two forced teams
        subroutine check_line_partials( a, b, tag )
            real,             intent(in) :: a(DOT_BOX,DOT_BOX,DOT_BOX), b(DOT_BOX,DOT_BOX,DOT_BOX)
            character(len=*), intent(in) :: tag
            real(dp) :: dref, d1, dt(2)
            real     :: err
            dref = sum(real(a,dp) * real(b,dp))
            !$ call omp_set_num_threads(1)
            d1 = rec_dot%dot_real_volume(a, b)
            !$ call omp_set_num_threads(DOT_TEAM)
            dt(1) = rec_dot%dot_real_volume(a, b)
            !$ call omp_set_num_threads(max(2, nthr_saved))
            dt(2) = rec_dot%dot_real_volume(a, b)
            !$ call omp_set_num_threads(nthr_saved)
            err = real(abs(d1 - dref) / abs(dref))
            dot_err_max = max(dot_err_max, err)
            l_dot_team  = l_dot_team .and. all(dt == d1)
            write(logfhandle,'(a,i3,3a,es22.14,a,es10.3,a,l1)') '    seed ', dot_seed, ' ', tag, ' double sum ', dref, &
                &' rel err ', err, ' teams identical ', all(dt == d1)
        end subroutine check_line_partials

    end subroutine exec_test_rec3D_solve

    !> The PCG preconditioner benchmark (measure only, no CTest entry): per synthetic or raw system the solves of 2 and
    !! 5 iterations from zero (the PCG overfits from about ten) with their seconds, RESID, MRES, the true relative
    !! residual, the distance to the truth and one preconditioner application; iterates written for suite=compare
    module subroutine exec_test_rec3D_precond_bench( self, cline )
        use simple_reconstructor,    only: reconstructor, pcg_solver_outcome, REC_OP_KERNEL, REC_LAMBDA, &
            &read_rec_raw_accum_header
        use simple_test_rec_fixture, only: rec_bench_phantom, rec_bench_views, rec_bench_planes
        use simple_image,            only: image
        use simple_timer,            only: clock_count, clock_seconds_since
        use simple_rnd,              only: unset_run_seed
        !$ use omp_lib,               only: omp_get_max_threads, omp_set_num_threads
        class(commander_test_rec3D_precond_bench), intent(inout) :: self
        class(cmdline),                            intent(inout) :: cline
        character(len=*), parameter :: BENCH_TSV    = 'rec3D_precond_bench.tsv'
        character(len=*), parameter :: FSC_TSV      = 'rec_precond_fsc.tsv'
        character(len=*), parameter :: COMPARE_TSV  = 'rec_precond_compare.tsv'
        character(len=*), parameter :: SYSTEMS_TXT  = 'rec_precond_systems.txt'
        character(len=*), parameter :: PROVENANCE   = 'rec3D_precond_bench'
        character(len=5), parameter :: VIEW_SETS(3) = ['dense', 'cone ', 'tilt ']
        real,             parameter :: SMPD         = 1.5 !< A
        real,             parameter :: MSKFRAC      = 0.4 !< support radius over the box, beyond the phantoms
        real,             parameter :: SNR          = 0.1 !< signal-to-noise power ratio of a plane over its disk
        integer,          parameter :: NPREC_REPS   = 5 !< timed preconditioner applications, their median reported
        integer,          parameter :: BENCH_SEED   = 20261128
        integer,          parameter :: MAXARGS      = 1024
        integer,          parameter :: KS(2)        = [2, 5] !< production's budget, and five; never ten or more (overfitting)
        type(string) :: suite, fname, dir1, dir2, fftw_plans
        integer      :: box, nthr, iv, ih
        suite = 'control'
        if( cline%defined('suite') ) suite = cline%get_carg('suite')
        ! the operator plans its FFTs as a run without SIMPLE_SEED does (measured) only on fftw_plans=measure: the
        ! estimated plans of a seeded run give reproducible iterates for comparing builds
        fftw_plans = 'estimate'
        if( cline%defined('fftw_plans') ) fftw_plans = cline%get_carg('fftw_plans')
        select case( fftw_plans%to_char() )
            case( 'estimate' )
            case( 'measure' )
                call unset_run_seed
            case default
                THROW_HARD('fftw_plans is measure or estimate; rec3D_precond_bench')
        end select
        box = 32
        if( cline%defined('box') ) box = cline%get_iarg('box')
        nthr = 1
        !$ nthr = omp_get_max_threads()
        if( cline%defined('nthr') ) nthr = cline%get_iarg('nthr')
        !$ call omp_set_num_threads(nthr)
        select case( suite%to_char() )
            case( 'list' )
                write(logfhandle,'(a)') 'control'
                write(logfhandle,'(a)') 'systems'
                write(logfhandle,'(a)') 'raw'
                write(logfhandle,'(a)') 'compare'
            case( 'control' )
                call new_systems_list
                call solve_synthetic('control', 'blobs', 32, 0, 0., BENCH_SEED, 'control_b32')
            case( 'systems' )
                call new_systems_list
                do iv = 1, size(VIEW_SETS)
                    do ih = 1, 2
                        call solve_synthetic(trim(VIEW_SETS(iv)), 'atoms', box, ih, SNR, BENCH_SEED + 10*iv + ih, &
                            &trim(VIEW_SETS(iv))//'_b'//int2str(box)//'_half'//int2str(ih))
                    end do
                    call fsc_pair(trim(VIEW_SETS(iv))//'_b'//int2str(box))
                end do
            case( 'raw' )
                if( .not. cline%defined('fname') ) THROW_HARD('suite=raw needs fname=<list of raw accumulator sets>')
                fname = cline%get_carg('fname')
                call solve_raw_list(fname)
            case( 'compare' )
                if( .not. (cline%defined('dir1') .and. cline%defined('dir2')) ) THROW_HARD('suite=compare needs dir1= and dir2=')
                dir1 = simple_abspath(cline%get_carg('dir1'))
                dir2 = simple_abspath(cline%get_carg('dir2'))
                call compare_dirs(dir1, dir2)
            case default
                THROW_HARD('unknown suite; rec3D_precond_bench suite=list prints them')
        end select
        call simple_end('**** SIMPLE_TEST_REC3D_PRECOND_BENCH NORMAL STOP ****')

    contains

        !> one synthetic system through the production worker and master calls: planes, raw accumulation (written as
        !! a one-part raw set and listed in SYSTEMS_TXT), kernel operator, the sphere's support
        subroutine solve_synthetic( kind, phantom_kind, sbox, ihalf, snr_here, seed, label )
            character(len=*), intent(in) :: kind, phantom_kind, label
            integer,          intent(in) :: sbox, ihalf, seed
            real,             intent(in) :: snr_here
            class(reconstructor), allocatable :: op
            complex,              allocatable :: planes(:,:,:)
            real,                 allocatable :: vol(:,:,:)
            type(oris)   :: os
            type(string) :: raw, absraw
            type(image)  :: img
            real         :: mskrad
            integer      :: nviews
            write(logfhandle,'(a)') '>>> REC3D_PRECOND_BENCH: system '//label
            call set_fixed_seed(seed)
            mskrad = MSKFRAC * real(sbox)
            call rec_bench_views(kind, sbox, SMPD, ihalf, os)
            nviews = os%get_noris()
            call rec_bench_phantom(phantom_kind, sbox, vol)
            allocate(op)
            call op%new(sbox, SMPD, REC_LAMBDA, fft_nthreads=nthr)
            call install_hard_support(op, mskrad)
            call op%prep_particles(os, use_ctf=.true.)
            call rec_bench_planes(op, vol, os, snr_here, planes)
            call op%begin_accum
            call op%accumulate_batch(planes, nviews, 1)
            raw = label//'_raw.bin'
            call op%write_raw_accum(raw, 1, max(0, ihalf - 1), 1, 1, nviews, PROVENANCE)
            absraw = simple_abspath(raw)
            call append_line(SYSTEMS_TXT, label//' '//trim(real2str(mskrad))//' '//absraw%to_char())
            call op%end_accum(.true.)
            call op%set_op_mode(REC_OP_KERNEL)
            deallocate(planes)
            call os%kill
            call img%new([sbox,sbox,sbox], SMPD)
            call img%set_rmat(vol, .false.)
            call img%write(string(label//'_truth.mrc'))
            call img%kill
            call solve_and_record(op, label, nviews, mskrad, sbox, SMPD, vol)
            deallocate(vol)
            call op%kill
            deallocate(op)
        end subroutine solve_synthetic

        !> the systems of a list, one per line: label, support radius (px), the set's raw accumulator files in part
        !! order; reduced as the distributed master reduces them. Pairs labelled <stem>_half1/_half2 get their FSC
        subroutine solve_raw_list( list_fname )
            class(string), intent(in) :: list_fname
            type(string), allocatable :: lines(:), files(:)
            character(len=XLONGSTRLEN) :: buf
            character(len=LONGSTRLEN)  :: args(MAXARGS)
            character(len=LONGSTRLEN)  :: label
            integer                    :: iline, nargs, i, n
            call read_filetable(list_fname, lines)
            if( .not. allocated(lines) ) THROW_HARD('empty list of raw accumulator sets')
            do iline = 1, size(lines)
                buf = lines(iline)%to_char()
                call parsestr(buf, ' ', args, nargs)
                if( nargs == 0 ) cycle
                if( nargs < 3 ) THROW_HARD('a raw set is: label, support radius (px), its files in part order')
                n = nargs - 2
                allocate(files(n))
                do i = 1, n
                    files(i) = trim(args(i+2))
                end do
                label = trim(args(1))
                call solve_raw(trim(label), str2real(trim(args(2))), files)
                call files%kill
                deallocate(files)
            end do
            do iline = 1, size(lines)
                buf = lines(iline)%to_char()
                call parsestr(buf, ' ', args, nargs)
                if( nargs == 0 ) cycle
                n = len_trim(args(1))
                if( n <= 6 ) cycle
                if( args(1)(n-5:n) == '_half1' ) call fsc_pair(args(1)(1:n-6))
            end do
            call lines%kill
        end subroutine solve_raw_list

        subroutine solve_raw( label, mskrad, files )
            character(len=*), intent(in) :: label
            real,             intent(in) :: mskrad
            type(string),     intent(in) :: files(:)
            class(reconstructor), allocatable :: op
            character(len=256) :: prov_file
            real               :: rsmpd
            integer            :: i, state, eo, part, nparts, nptcls, rbox, status, ntot, nread
            write(logfhandle,'(a)') '>>> REC3D_PRECOND_BENCH: raw system '//label
            call read_rec_raw_accum_header(files(1), state, eo, part, nparts, nptcls, rbox, rsmpd, prov_file, status)
            if( status /= 0 ) THROW_HARD('unreadable raw accumulator: '//files(1)%to_char())
            if( nparts /= size(files) ) THROW_HARD('the list does not hold every part of a raw set')
            allocate(op)
            call op%new(rbox, rsmpd, REC_LAMBDA, fft_nthreads=nthr)
            call install_hard_support(op, mskrad)
            call op%begin_reduction
            ntot = 0
            do i = 1, size(files)
                call read_rec_raw_accum_header(files(i), state, eo, part, nparts, nptcls, rbox, rsmpd, prov_file, status)
                if( status /= 0 ) THROW_HARD('unreadable raw accumulator: '//files(i)%to_char())
                call op%add_raw_accum(files(i), state, eo, part, nparts, trim(prov_file), nread)
                ntot = ntot + nread
            end do
            call op%end_accum(.true.)
            call op%set_op_mode(REC_OP_KERNEL)
            call solve_and_record(op, label, ntot, mskrad, rbox, rsmpd)
            call op%kill
            deallocate(op)
        end subroutine solve_raw

        !> the solves of KS iterations from zero; the true relative residual |b - H x|/|b| of each iterate is the
        !! initial residual of a solve started from it (the engine evaluates it with the operator before iterating)
        subroutine solve_and_record( op, label, nviews, mskrad, sbox, ssmpd, truth )
            class(reconstructor), intent(inout) :: op
            character(len=*),     intent(in)    :: label
            integer,              intent(in)    :: nviews, sbox
            real,                 intent(in)    :: mskrad, ssmpd
            real, optional,       intent(in)    :: truth(:,:,:)
            real, allocatable :: x(:,:,:), xr(:,:,:), r(:,:,:), z(:,:,:)
            type(pcg_solver_outcome) :: outcome, outcome_true
            type(image)              :: img
            real                     :: tprec(NPREC_REPS), precond_s, solve_s, e_truth
            integer(timer_int_kind)  :: t0
            integer                  :: ik, irep, funit
            logical                  :: l_new
            allocate(r(sbox,sbox,sbox), source=1.)
            do irep = 1, NPREC_REPS
                t0 = clock_count()
                z  = op%apply_preconditioner(r)
                tprec(irep) = real(clock_seconds_since(t0))
            end do
            precond_s = median(tprec)
            deallocate(r, z)
            allocate(x(sbox,sbox,sbox), xr(sbox,sbox,sbox))
            do ik = 1, size(KS)
                x  = 0.
                t0 = clock_count()
                call op%solve_accum(x, maxits=KS(ik), rtol=0., outcome=outcome)
                solve_s = real(clock_seconds_since(t0))
                ! the solve's profile, before the readout's solve resets it
                call append_line(label//'_profile.txt', 'k='//int2str(KS(ik))//' iterations='//&
                    &int2str(outcome%iteration_count)//' solve_s='//trim(real2str(solve_s)))
                open(newunit=funit, file=label//'_profile.txt', position='append', action='write', status='unknown')
                call op%report_profile(outcome%iteration_count, funit)
                close(funit)
                xr = x
                call op%solve_accum(xr, maxits=1, rtol=0., outcome=outcome_true)
                e_truth = -1.
                if( present(truth) ) e_truth = rel_dist(x, truth)
                call img%new([sbox,sbox,sbox], ssmpd)
                call img%set_rmat(x, .false.)
                call img%write(string(label//'_it'//int2str(KS(ik))//'.mrc'))
                call img%kill
                inquire(file=BENCH_TSV, exist=l_new)
                l_new = .not. l_new
                open(newunit=funit, file=BENCH_TSV, position='append', action='write', status='unknown')
                if( l_new ) write(funit,'(a)') 'suite'//achar(9)//'system'//achar(9)//'box'//achar(9)//'nviews'//achar(9)//&
                    &'mskrad'//achar(9)//'k'//achar(9)//'iters'//achar(9)//'stop'//achar(9)//'nthr'//achar(9)//'solve_s'//&
                    &achar(9)//'resid_engine'//achar(9)//'mres'//achar(9)//'true_resid'//achar(9)//'precond_s'//achar(9)//&
                    &'track_share'//achar(9)//'data_scale'//achar(9)//'e_truth'
                write(funit,'(a,a,a,2(a,i0),a,f8.3,2(a,i0),a,a,a,i0,a,f12.6,3(a,es13.6),a,f12.6,a,f9.5,a,es13.6,a,es13.6)')&
                    &suite%to_char(), achar(9), label, achar(9), sbox, achar(9), nviews, achar(9), mskrad, achar(9), KS(ik), achar(9),&
                    &outcome%iteration_count, achar(9), trim(outcome%stop_reason), achar(9), nthr, achar(9), solve_s,&
                    &achar(9), outcome%final_rel_residual, achar(9), outcome%final_rel_residual_m, achar(9),&
                    &outcome_true%initial_rel_residual, achar(9), precond_s, achar(9), precond_s / max(solve_s, 1.e-9),&
                    &achar(9), op%get_data_scale(), achar(9), e_truth
                close(funit)
                write(logfhandle,'(4x,a,i0,a,i0,a,f10.4,a,es11.4,a,es11.4,a,es11.4,a,f8.4)') label//' k=', KS(ik), ' its=',&
                    &outcome%iteration_count, ' s=', solve_s, ' RESID=', outcome%final_rel_residual, ' MRES=',&
                    &outcome%final_rel_residual_m, ' true=', outcome_true%initial_rel_residual, ' e_truth=', e_truth
            end do
        end subroutine solve_and_record

        !> the half pair's FSC of <stem>_half1/_half2 at each of KS: the resolution where it first falls below 0.143 and
        !! 0.5, and its shell
        subroutine fsc_pair( stem )
            character(len=*), intent(in) :: stem
            real, allocatable :: corrs(:), res(:)
            type(image)  :: a, b
            type(string) :: fa, fb
            real         :: psmpd, res0143, res05
            integer      :: ik, ldim(3), nimgs, sh0143, sh05, funit
            logical      :: l_new
            do ik = 1, size(KS)
                fa = stem//'_half1_it'//int2str(KS(ik))//'.mrc'
                fb = stem//'_half2_it'//int2str(KS(ik))//'.mrc'
                if( .not. (file_exists(fa) .and. file_exists(fb)) ) THROW_HARD('missing half iterates of '//stem)
                call find_ldim_nptcls(fa, ldim, nimgs)
                psmpd = find_img_smpd(fa)
                call a%new(ldim, psmpd)
                call b%new(ldim, psmpd)
                call a%read(fa)
                call b%read(fb)
                call a%fft()
                call b%fft()
                allocate(corrs(fdim(ldim(1))-1))
                call a%fsc(b, corrs)
                res = get_resarr(ldim(1), psmpd)
                call get_resolution_at_fsc(corrs, res, 0.143, res0143)
                call get_resolution_at_fsc(corrs, res, 0.5,   res05)
                sh0143 = res_shell(res0143, ldim(1), psmpd)
                sh05   = res_shell(res05,   ldim(1), psmpd)
                inquire(file=FSC_TSV, exist=l_new)
                l_new = .not. l_new
                open(newunit=funit, file=FSC_TSV, position='append', action='write', status='unknown')
                if( l_new ) write(funit,'(a)') 'system'//achar(9)//'k'//achar(9)//'fsc0143_shell'//achar(9)//'fsc0143_A'//&
                    &achar(9)//'fsc05_shell'//achar(9)//'fsc05_A'
                write(funit,'(a,a,i0,a,i0,a,f8.3,a,i0,a,f8.3)') stem, achar(9), KS(ik), achar(9), sh0143, achar(9),&
                    &res0143, achar(9), sh05, achar(9), res05
                close(funit)
                write(logfhandle,'(4x,a,i0,a,i0,a,f8.3,a)') stem//' half pair k=', KS(ik), ': FSC=0.143 shell ', sh0143,&
                    &' (', res0143, ' A)'
                deallocate(corrs, res)
                call a%kill
                call b%kill
            end do
        end subroutine fsc_pair

        !> the Fourier shell of resolution res_here (A) in a box of n pixels at smpd_here (0 for none)
        integer function res_shell( res_here, n, smpd_here )
            real,    intent(in) :: res_here, smpd_here
            integer, intent(in) :: n
            res_shell = 0
            if( res_here > 0. ) res_shell = nint(real(n) * smpd_here / res_here)
        end function res_shell

        !> each iterate <label>_it<k>.mrc of dir1 against dir2's volume of the same name (another build's iterate at
        !! the same count) or, without one, dir2's <label>_truth.mrc: |x - ref| / |ref| over the box
        subroutine compare_dirs( d1, d2 )
            class(string), intent(in) :: d1, d2
            type(string),     allocatable :: its(:)
            character(len=:), allocatable :: name, label, kind
            real,             allocatable :: x(:,:,:), xref(:,:,:)
            type(image)  :: img
            type(string) :: bname, fref
            real         :: psmpd
            integer      :: iit, ldim(3), nimgs, funit, n, k
            logical      :: l_new
            call simple_list_files_regexp(d1, '_it[0-9]+\.mrc$', its)
            if( size(its) == 0 ) THROW_HARD('no iterates in dir1')
            do iit = 1, size(its)
                bname = basename(its(iit))
                name  = bname%to_char()
                n     = index(name, '_it', back=.true.)
                label = name(1:n-1)
                k     = str2int(name(n+3:len(name)-4))
                fref  = d2%to_char()//'/'//name
                kind  = 'iterate'
                if( .not. file_exists(fref) )then
                    fref = d2%to_char()//'/'//label//'_truth.mrc'
                    kind = 'truth'
                    if( .not. file_exists(fref) ) cycle
                endif
                call find_ldim_nptcls(its(iit), ldim, nimgs)
                psmpd = find_img_smpd(its(iit))
                call img%new(ldim, psmpd)
                call img%read(its(iit))
                x = img%get_rmat()
                call img%read(fref)
                xref = img%get_rmat()
                call img%kill
                inquire(file=COMPARE_TSV, exist=l_new)
                l_new = .not. l_new
                open(newunit=funit, file=COMPARE_TSV, position='append', action='write', status='unknown')
                if( l_new ) write(funit,'(a)') 'dir1'//achar(9)//'dir2'//achar(9)//'system'//achar(9)//'k'//achar(9)//&
                    &'reference'//achar(9)//'rel_dist'
                write(funit,'(a,a,a,a,a,a,i0,a,a,a,es13.6)') d1%to_char(), achar(9), d2%to_char(), achar(9), label,&
                    &achar(9), k, achar(9), kind, achar(9), rel_dist(x, xref)
                close(funit)
            end do
            call its%kill
            deallocate(its)
        end subroutine compare_dirs

        !> |a - b| / |b| in double precision
        real function rel_dist( a, b )
            real, intent(in) :: a(:,:,:), b(:,:,:)
            rel_dist = real(sqrt(sum((real(a,dp) - real(b,dp))**2)) / max(sqrt(sum(real(b,dp)**2)), 1.e-30_dp))
        end function rel_dist

        !> the solve support of the production sphere of radius mskrad as a hard 0/1 window: the operator and the
        !! preconditioner see only the support (window > 0), so the system is production's, and the iterate the
        !! solve returns is the solver's unknown itself (a soft window would be divided out at a warm start)
        subroutine install_hard_support( op, mskrad )
            class(reconstructor), intent(inout) :: op
            real,                 intent(in)    :: mskrad
            real, allocatable :: supp(:,:,:)
            type(image) :: hard
            call op%set_window_sphere(mskrad)
            call op%get_solve_support(supp)
            call hard%new([op%box,op%box,op%box], op%smpd)
            call hard%set_rmat(supp, .false.)
            call op%set_window_volume(hard)
            call hard%kill
        end subroutine install_hard_support

        !> a fresh list of the systems this run writes
        subroutine new_systems_list
            integer :: funit
            open(newunit=funit, file=SYSTEMS_TXT, status='replace', action='write')
            close(funit)
        end subroutine new_systems_list

        subroutine append_line( fname_here, line )
            character(len=*), intent(in) :: fname_here, line
            integer :: funit
            open(newunit=funit, file=fname_here, position='append', action='write', status='unknown')
            write(funit,'(a)') line
            close(funit)
        end subroutine append_line

    end subroutine exec_test_rec3D_precond_bench

end submodule simple_commanders_test_highlevel_rec
