!@descr: unit tests for flex_pca numerical kernels, state inference, caches and codecs
! Posterior, hybrid former, coupled M-step, cross-FSC, probe codec, cache, derived settings,
! population placement, weights and latent deconvolution. Fixed seeds. The fast suite uses the
! compact numerical fixtures; the library suite deconvolves 20000 particles at realistic noise.
module simple_flex_pca_tester
use simple_core_module_api,               only: dp, DPI, CMPLX_ZERO, OSMPL_PAD_FAC, &
    &fdim, file_exists, fplane_type, string
use simple_defs_flex,                     only: FLEX_MAX_BW_GROW
use simple_syslib,                        only: del_file
use simple_parameters,                    only: parameters
use simple_sp_project,                    only: sp_project
use simple_flex_lattice_volume,           only: flex_lattice_volume
use simple_rec_samples,                   only: rec_samples
use simple_ori,                           only: ori
use simple_rnd,                           only: seed_rnd_fixed
use simple_flex_pca_embedding_io,         only: write_embedding_cache, read_embedding_cache, write_noise_scale, &
    &read_noise_scale, write_deconv_block, read_deconv_block
use simple_flex_pca_records,              only: flex_selection, flex_fit_model, flex_latent, flex_state_set
use simple_flex_pca_state_service,        only: place_states_with_population_floor, prune_underpopulated_states
use simple_flex_pca_util,                 only: kernel_weights_at_bandwidth
use simple_flex_pca_weights,              only: build_covariance_state_weights
use simple_flex_pca_deconv,               only: calibrate_noise_scale, deconvolve_latent
use simple_flex_pca_fit_types,            only: flex_fit, xfsc_ctx_t, cleanup_plane
use simple_flex_pca_posterior,            only: probe_solve_plain
use simple_flex_pca_polar,                only: polar_grid_build, polar_project_recs, polar_assign_directions
use simple_flex_pca_plane_cache,          only: plane_cache_contract_header, &
    &plane_cache_master_matches, plane_cache_worker_matches
use simple_flex_reconstructor_latent_ops, only: project_fplanes_mean_basis
use simple_flex_pca_crossfsc,             only: COV_XFSC_FNAME
use simple_flex_probe_fit,                only: flex_probe_fit, fit_estep_former_polar, xfsc_paired_record, &
    &polar_ring_gram, polar_ring_selfpower
use simple_test_utils,                    only: assert_false, assert_int, assert_real, assert_true, set_fixed_seed
implicit none
private
public :: run_all_flex_pca_tests, run_all_flex_pca_lib_tests

contains

    subroutine run_all_flex_pca_tests()
        write(*,'(A)') '**** running all flex_pca tests ****'
        call test_posterior_solve()
        call test_estep_former()
        call test_crossfit_fsc()
        call test_embedding_cache_io()
        call test_plane_cache_contract()
        call test_population_floor()
        call test_prune_states()
        call test_kernel_bandwidth()
        call test_assign_directions()
        call test_state_weights()
        call test_deconvolution(4000, 0.5d0, 5.d0)
    end subroutine run_all_flex_pca_tests

    subroutine run_all_flex_pca_lib_tests()
        write(*,'(A)') '**** running all flex_pca library tests ****'
        call test_deconvolution(20000, 2.d0, 20.d0)
    end subroutine run_all_flex_pca_lib_tests

    subroutine test_estep_former()
        real(dp) :: full_rel, ring_rel, low_rel, linear_rel, cart_linear_rel, quad_rel, ring_fraction
        real(dp) :: full_tol, ring_tol, low_tol, linear_tol, ring_fraction_floor
        logical  :: full_pass, ring_pass, low_pass, cart_linear_pass, ring_power_pass
        write(*,'(A)') 'test_estep_former'
        call test_flex_estep_former(full_pass, ring_pass, low_pass, cart_linear_pass, ring_power_pass, &
            &full_rel, ring_rel, low_rel, linear_rel, cart_linear_rel, quad_rel, ring_fraction, &
            &full_tol, ring_tol, low_tol, linear_tol, ring_fraction_floor)
        call assert_true(full_pass, 'hybrid E-step statistics agree with the same-sample brute-force oracle')
        call assert_true(ring_power_pass, 'hybrid E-step fixture carries resolved mean and basis power on its rings')
        call assert_true(ring_pass, 'hybrid E-step ring statistics agree relative to the ring-only oracle')
        call assert_true(low_pass, 'hybrid exact-low-k statistics agree with the restricted direct oracle')
        call assert_true(cart_linear_pass, 'the noise-free Cartesian fixture preserves the sufficient-statistic identity')
        write(*,'(A,ES11.3,A,ES11.3)') '  same-sample relative error=',full_rel,' tolerance=',full_tol
        write(*,'(A,ES11.3,A,ES11.3)') '  minimum ring-power fraction=',ring_fraction, &
            &' floor=',ring_fraction_floor
        write(*,'(A,ES11.3,A,ES11.3)') '  ring-only relative error=',ring_rel,' tolerance=',ring_tol
        write(*,'(A,ES11.3,A,ES11.3)') '  exact-low-k relative error=',low_rel,' tolerance=',low_tol
        write(*,'(A,ES11.3,A,ES11.3)') '  Cartesian linearity relative error=',cart_linear_rel, &
            &' tolerance=',linear_tol
        write(*,'(A,ES11.3)') '  polar-linearity phase-0 observation=',linear_rel
        write(*,'(A,ES11.3)') '  polar-vs-Cartesian phase-0 observation=',quad_rel
    end subroutine test_estep_former

    subroutine test_crossfit_fsc()
        logical  :: signed_pass, noise_pass
        real(dp) :: noise_mean, noise_floor
        write(*,'(A)') 'test_crossfit_fsc'
        call test_flex_crossfsc(signed_pass, noise_pass, noise_mean, noise_floor)
        call assert_true(signed_pass, 'signed-permuted half bases give identity cross-fit FSC curves')
        call assert_true(noise_pass, 'independent random half bases stay at the cross-fit FSC noise floor')
        write(*,'(A,ES11.3,A,ES11.3)') '  noise mean=',noise_mean,' derived floor=',noise_floor
    end subroutine test_crossfit_fsc

    !> The PPCA posterior against Gaussian elimination independent of the Cholesky implementation.
    subroutine test_posterior_solve()
        integer,         parameter   :: NC = 4
        class(flex_fit), allocatable :: fit
        real(dp)                     :: L(NC,NC), G(NC,NC), precision(NC,NC), precision_inv(NC,NC)
        real(dp)                     :: b(NC), zref(NC), contrast, ldA, quad, rel_z, rel_cov
        logical                      :: lok
        integer                      :: q
        write(*,'(A)') 'test_posterior_solve'
        allocate(fit)
        fit%model%ncomp = NC
        fit%model%sig2  = 1.d0
        allocate(fit%iter%Gth(NC,NC,1), fit%iter%bth(NC,1), fit%iter%cth(NC,1))
        allocate(fit%iter%zth(NC,1), fit%iter%Ainvth(NC,NC,1), fit%iter%prior(NC))
        L = 0.d0
        L(1,1) = 1.2d0
        L(2,1:2) = [0.3d0, 1.1d0]
        L(3,1:3) = [-0.2d0, 0.4d0, 0.9d0]
        L(4,1:4) = [0.1d0, -0.3d0, 0.2d0, 1.3d0]
        G = matmul(L, transpose(L))
        b = [0.7d0, -1.1d0, 0.4d0, 1.8d0]
        fit%iter%Gth(:,:,1) = G
        fit%iter%bth(:,1)   = b
        fit%iter%cth(:,1)   = 0.d0
        fit%iter%prior      = [0.5d0, 0.8d0, 1.3d0, 2.d0]
        contrast  = 1.4d0
        precision = contrast*contrast*G
        do q = 1, NC
            precision(q,q) = precision(q,q) + fit%iter%prior(q)
        end do
        call invert_gauss_jordan(precision, precision_inv)
        zref = matmul(precision_inv, contrast*b)
        call probe_solve_plain(fit, 1, contrast, ldA, lok, quad)
        rel_z   = maxval(abs(fit%iter%zth(:,1) - zref)) / max(1.d0, maxval(abs(zref)))
        rel_cov = maxval(abs(fit%iter%Ainvth(:,:,1) - precision_inv)) / &
            &max(1.d0, maxval(abs(precision_inv)))
        call assert_true(lok, 'posterior precision is positive definite')
        call assert_true(rel_z <= 1.d-10, 'posterior mean agrees with the closed-form Gaussian solve')
        call assert_true(rel_cov <= 1.d-10, 'posterior covariance agrees with the inverse precision')
        contrast = 0.d0
        call probe_solve_plain(fit, 1, contrast, ldA, lok, quad)
        call assert_true(maxval(abs(fit%iter%zth(:,1))) <= 1.d-14, &
            &'zero contrast returns the zero prior mean')
        call assert_true(maxval(abs(diagonal(fit%iter%Ainvth(:,:,1)) - 1.d0/fit%iter%prior)) <= 1.d-12, &
            &'zero contrast returns the prior covariance')
        call fit%kill
        deallocate(fit)
    end subroutine test_posterior_solve

    subroutine invert_gauss_jordan( A, Ainv )
        real(dp), intent(in)  :: A(:,:)
        real(dp), intent(out) :: Ainv(size(A,1),size(A,2))
        real(dp) :: aug(size(A,1),2*size(A,1)), pivot_row(2*size(A,1)), scale
        integer  :: i, j, p, n
        n = size(A,1)
        aug = 0.d0
        aug(:,1:n) = A
        do i = 1, n
            aug(i,n+i) = 1.d0
        end do
        do i = 1, n
            p = i - 1 + maxloc(abs(aug(i:n,i)), dim=1)
            if( p /= i )then
                pivot_row = aug(i,:)
                aug(i,:) = aug(p,:)
                aug(p,:) = pivot_row
            endif
            scale = aug(i,i)
            aug(i,:) = aug(i,:) / scale
            do j = 1, n
                if( j == i ) cycle
                aug(j,:) = aug(j,:) - aug(j,i)*aug(i,:)
            end do
        end do
        Ainv = aug(:,n+1:2*n)
    end subroutine invert_gauss_jordan

    pure function diagonal( A ) result( d )
        real(dp), intent(in) :: A(:,:)
        real(dp) :: d(min(size(A,1),size(A,2)))
        integer  :: i
        do i = 1, size(d)
            d(i) = A(i,i)
        end do
    end function diagonal

    !> the resume path: every payload survives a write/read round trip bit for bit, and the trailing
    !! block (noise scale, then the deconvolution) replaces itself without touching the raw block
    subroutine test_embedding_cache_io()
        integer,              parameter   :: NP = 37, NC = 4
        character(len=*),     parameter   :: FN = 'test_flex_pca_cache.bin'
        integer                           :: pinds(NP), lab(NP), i, q, r, ncomp_rd
        real(dp)                          :: z(NP,NC), eigvals(NC), contrast(NP), re(NP), rme(NP)
        real(dp)                          :: prec(NC,NC,NP), sig2, sig2_rd, ns_rd
        real(dp),             allocatable :: z_rd(:,:), eig_rd(:), con_rd(:), re_rd(:), rme_rd(:), prec_rd(:,:,:)
        real(dp),             allocatable :: zd_rd(:,:), pd_rd(:,:,:)
        integer,              allocatable :: lab_rd(:)
        logical                           :: l_found
        type(flex_selection)              :: sel
        type(flex_fit_model)              :: model
        type(flex_fit_model), allocatable :: model_rd
        type(flex_latent)                 :: latent, latent_rd
        write(*,'(A)') 'test_embedding_cache_io'
        do i = 1, NP
            pinds(i)    = 3*i + 1                   ! non-contiguous, as a real selection is
            lab(i)      = 1 + mod(i, 3)
            contrast(i) = 0.5d0 + 0.01d0*real(i,dp)
            re(i)       = real(i,dp)
            rme(i)      = 2.d0*real(i,dp)
            do q = 1, NC
                z(i,q) = sin(real(i*q,dp))
                do r = 1, NC
                    prec(q,r,i) = 1.d0/real(q+r+i,dp)
                end do
            end do
        end do
        do q = 1, NC
            eigvals(q) = 10.d0/real(q,dp)
        end do
        sig2 = 0.137d0
        sel%pinds = pinds; sel%nptcls = NP
        model%ncomp = NC; model%eigvals = eigvals; model%sig2_eff = sig2
        latent%z = z; latent%contrast = contrast; latent%resid_energy = re; latent%resid_mean_energy = rme; latent%precision = prec
        call write_embedding_cache(FN, 0, 0., sel, model, latent)
        allocate(model_rd)
        call read_embedding_cache(FN, 0, 0., sel, model_rd, latent_rd)
        ncomp_rd = model_rd%ncomp; sig2_rd = model_rd%sig2_eff
        call move_alloc(latent_rd%z, z_rd); call move_alloc(model_rd%eigvals, eig_rd); call move_alloc(latent_rd%contrast, con_rd)
        call move_alloc(latent_rd%resid_energy, re_rd); call move_alloc(latent_rd%resid_mean_energy, rme_rd); call move_alloc(latent_rd%precision, prec_rd)
        call assert_int(NC, ncomp_rd, 'cache round trip keeps the component count')
        call assert_true(all(z == z_rd),             'cache round trip: latents bit-exact')
        call assert_true(all(eigvals == eig_rd),     'cache round trip: eigenvalues bit-exact')
        call assert_true(all(contrast == con_rd),    'cache round trip: contrast bit-exact')
        call assert_true(all(re == re_rd),           'cache round trip: residual energy bit-exact')
        call assert_true(all(rme == rme_rd),         'cache round trip: mean residual energy bit-exact')
        call assert_true(all(prec == prec_rd),       'cache round trip: precision bit-exact')
        call assert_true(sig2 == sig2_rd,            'cache round trip: sig2_eff bit-exact')
        call read_noise_scale(FN, NP, NC, ns_rd, l_found)
        call assert_false(l_found, 'a fresh artifact has no trailing block')
        call write_noise_scale(FN, NP, NC, 1.75d0)
        call read_noise_scale(FN, NP, NC, ns_rd, l_found)
        call assert_true(l_found, 'the noise scale is found')
        call assert_true(ns_rd == 1.75d0, 'noise scale round trip')
        call read_deconv_block(FN, NP, NC, zd_rd, pd_rd, lab_rd, ns_rd, l_found)
        call assert_false(l_found, 'a noise scale alone is no deconvolution')
        call write_deconv_block(FN, NP, NC, 2.d0*z, prec, labels=lab, noise_scale=1.5d0)
        call read_deconv_block(FN, NP, NC, zd_rd, pd_rd, lab_rd, ns_rd, l_found)
        call assert_true(l_found, 'the deconvolution is found')
        if( l_found )then
            call assert_true(all(zd_rd == 2.d0*z), 'deconvolution round trip: coordinates bit-exact')
            call assert_true(all(pd_rd == prec),   'deconvolution round trip: precisions bit-exact')
            call assert_true(all(lab_rd == lab),   'deconvolution round trip: labels')
            call assert_true(ns_rd == 1.5d0,       'deconvolution round trip: noise scale')
        endif
        call read_embedding_cache(FN, 0, 0., sel, model_rd, latent_rd)
        call assert_true(all(latent_rd%z == z), 'the raw block survives the trailing writes')
        call assert_false(file_exists(FN//'.part'), 'no temporary artifact is left behind')
        call del_file(FN)
    end subroutine test_embedding_cache_io

    !> The persistent plane cache is exact for a master selection and coverage-based for workers.
    subroutine test_plane_cache_contract()
        integer,    parameter   :: PBASE(4)      = [2, 4, 6, 8], PCHANGED(4) = [2, 4, 7, 8]
        integer,    parameter   :: PWORKER_OK(2) = [2, 8], PWORKER_BAD(2) = [2, 9]
        integer(8), allocatable :: base(:), changed_selection(:), changed_project(:), changed_stamp(:)
        write(*,'(A)') 'test_plane_cache_contract'
        base = plane_cache_contract_header('/data/a.simple', 101_8, 12, 24, 12, 1.5, PBASE)
        changed_selection = plane_cache_contract_header('/data/a.simple', 101_8, 12, 24, 12, 1.5, PCHANGED)
        changed_project = plane_cache_contract_header('/data/b.simple', 101_8, 12, 24, 12, 1.5, PBASE)
        changed_stamp = plane_cache_contract_header('/data/a.simple', 102_8, 12, 24, 12, 1.5, PBASE)
        call assert_true(plane_cache_master_matches(base, base), &
            &'plane cache master accepts its exact project, geometry and selection')
        call assert_true(.not. plane_cache_master_matches(base, changed_selection), &
            &'plane cache master rebuilds after a changed selection')
        call assert_true(.not. plane_cache_master_matches(base, changed_project), &
            &'plane cache master rebuilds after a changed project path')
        call assert_true(.not. plane_cache_master_matches(base, changed_stamp), &
            &'plane cache master rebuilds after an in-place project replacement')
        call assert_true(plane_cache_worker_matches(base, base, PWORKER_OK), &
            &'plane cache worker adopts a partition covered by the completed cache')
        call assert_true(.not. plane_cache_worker_matches(base, base, PWORKER_BAD), &
            &'plane cache worker refuses a partition beyond the completed cache')
        deallocate(base, changed_selection, changed_project, changed_stamp)
    end subroutine test_plane_cache_contract

    !> two clusters plus a far outlier group: every particle gets a state, every state the floor
    subroutine test_population_floor()
        integer,  parameter   :: NA   = 300, NB = 250, NO = 20, NP = NA+NB+NO, NC = 2, NST = 2
        real,     parameter   :: FRAC = 0.2
        integer               :: i, q, state, nmin, nlab(NST)
        real(dp)              :: z(NP,NC), eigvals(NC), prec(NC,NC,NP)
        real,     allocatable :: weights(:,:), targets(:,:), bandwidths(:), neff(:)
        integer,  allocatable :: labels(:)
        logical               :: indicators, neff_match, floor_met
        type(flex_latent)     :: latent
        type(flex_fit_model)  :: model
        type(flex_state_set)  :: st
        write(*,'(A)') 'test_population_floor'
        call set_fixed_seed(20260923)
        do i = 1, NA
            z(i,1) = -3.d0 + 0.01d0*real(mod(i,7),dp)
            z(i,2) =  0.02d0*real(mod(i,5),dp)
        end do
        do i = 1, NB
            z(NA+i,1) = 3.d0 + 0.01d0*real(mod(i,7),dp)
            z(NA+i,2) = 0.02d0*real(mod(i,5),dp)
        end do
        do i = 1, NO
            z(NA+NB+i,1) = 60.d0 + 0.05d0*real(mod(i,3),dp)
            z(NA+NB+i,2) = 60.d0 + 0.05d0*real(mod(i,4),dp)
        end do
        eigvals = 1.d0
        prec    = 0.d0
        do i = 1, NP
            do q = 1, NC
                prec(q,q,i) = 1.d0
            end do
        end do
        latent%z = z; latent%precision = prec; model%eigvals = eigvals; st%nstates = NST
        call place_states_with_population_floor(latent, model, NC, 0, 10, FRAC, st)
        call move_alloc(st%weights, weights); call move_alloc(st%targets, targets); call move_alloc(st%bandwidths, bandwidths)
        call move_alloc(st%neff, neff); call move_alloc(st%labels, labels)
        nmin = max(1, nint(FRAC*real(NP)))
        call assert_int(NP, size(labels), 'one label per particle')
        call assert_true(all(labels >= 1) .and. all(labels <= NST), 'every particle has a delivered state')
        call assert_true(size(weights,1) == NP .and. size(weights,2) == NST, 'weights are particles x states')
        indicators = .true.
        do i = 1, NP
            if( abs(sum(weights(i,:)) - 1.) > 1.e-6 ) indicators = .false.
        end do
        call assert_true(indicators, 'delivered weights are hard-label indicators')
        nlab = 0
        do i = 1, NP
            nlab(labels(i)) = nlab(labels(i)) + 1
        end do
        floor_met  = .true.
        neff_match = .true.
        do state = 1, NST
            if( nlab(state) < nmin ) floor_met = .false.
            if( nint(neff(state)) /= nlab(state) ) neff_match = .false.
        end do
        call assert_true(floor_met,  'every delivered state is at or above the population floor')
        call assert_true(neff_match, 'neff reports the delivered population')
    end subroutine test_population_floor

    !> pruning ruling: after the occupancy floor drops a state, a row's label is its argmax over the
    !! kept states, PARTITION rows are renormalized over them, a row without kept weight is unassigned
    subroutine test_prune_states()
        integer, parameter   :: NP = 6, NST = 3
        type(flex_state_set) :: st
        real                 :: w0(NP,NST)
        integer              :: i
        logical              :: l_agree, l_unit
        write(*,'(A)') 'test_prune_states'
        ! rows 1-2 belong to state 1, rows 3-4 to state 2, row 5 to the small state 3 with some weight in
        ! state 2, row 6 to state 3 only
        w0(1,:) = [0.8, 0.2, 0.0]
        w0(2,:) = [0.6, 0.3, 0.1]
        w0(3,:) = [0.1, 0.9, 0.0]
        w0(4,:) = [0.2, 0.7, 0.1]
        w0(5,:) = [0.0, 0.4, 0.6]
        w0(6,:) = [0.0, 0.0, 1.0]
        st%nstates = NST
        allocate(st%weights(NP,NST), source=w0)
        allocate(st%targets(2,NST), source=0.)
        allocate(st%bandwidths(NST), source=1.)
        allocate(st%neff(NST))
        st%neff = [3000., 2500., 10.]
        allocate(st%labels(NP))
        st%labels = [1, 1, 2, 2, 3, 3]
        call prune_underpopulated_states(2000, st)
        call assert_int(2, st%nstates, 'the state below min_neff is dropped')
        call assert_int(2, st%labels(5), 'a row of the dropped state is relabelled by its largest kept weight')
        call assert_int(0, st%labels(6), 'a row without kept weight is unassigned')
        call assert_true(all(st%labels(1:4) == [1, 1, 2, 2]), 'rows of kept states keep their labels')
        l_agree = .true.
        l_unit  = .true.
        do i = 1, NP
            l_agree = l_agree .and. ((st%labels(i) > 0) .eqv. (sum(st%weights(i,:)) > 0.))
            if( sum(st%weights(i,:)) > 0. ) l_unit = l_unit .and. abs(sum(st%weights(i,:)) - 1.) < 1.e-5
        end do
        call assert_true(l_agree, 'a row is labelled exactly when it carries kept weight')
        call assert_true(l_unit, 'PARTITION rows are renormalized over the kept states')
        call assert_real(1., st%weights(5,2), 1.e-6, 'the relabelled row carries its whole mass in the kept state')
        call st%kill
    end subroutine test_prune_states

    !> compact support, unit peak, neff bounds and bounded widening towards min_neff
    subroutine test_kernel_bandwidth()
        integer, parameter :: NP = 400
        integer            :: i, nsupp
        real(dp)           :: dist(NP), h_out, h_wide
        real               :: w(NP), neff, neff_wide
        write(*,'(A)') 'test_kernel_bandwidth'
        do i = 1, NP
            dist(i) = real(i,dp)                    ! squared distances 1..NP
        end do
        ! h^2 = 100: exactly 99 particles strictly inside the support (dist < 100)
        call kernel_weights_at_bandwidth(dist, NP, 10.d0, 1, w, h_out, neff)
        nsupp = count(w > 0.)
        call assert_int(99, nsupp, 'support count for h^2 = 100')
        call assert_true(abs(h_out - 10.d0) <= 1.d-12, 'bandwidth does not grow when the support suffices')
        call assert_true(all(w(100:) == 0.), 'the kernel is compactly supported')
        call assert_real(1., maxval(w), 1.e-6, 'the kernel peak is normalised to 1')
        call assert_true(neff <= real(nsupp) .and. neff >= 1., 'neff lies between 1 and the raw support count')
        call kernel_weights_at_bandwidth(dist, NP, 10.d0, 200, w, h_wide, neff_wide)
        call assert_true(h_wide > 10.d0, 'the bandwidth widens when the support falls short of min_neff')
        call assert_true(h_wide <= 10.d0*1.3d0**FLEX_MAX_BW_GROW + 1.d-9, 'the widening stays within its cap')
        call assert_true(count(w > 0.) > nsupp, 'widening increases the support')
        call assert_true(neff_wide > neff, 'neff increases with the bandwidth')
    end subroutine test_kernel_bandwidth

    !> every particle goes to the bank direction whose normal is closest to its own (by a double-precision brute
    !! force, within the single-precision products' rounding), across chunk boundaries, and a team of three assigns
    !! as one thread does
    subroutine test_assign_directions()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer, parameter :: NP      = 300, ND = 60
        real,    parameter :: TOL_DOT = 1.e-6
        real               :: nrm_p(3,NP), nrm_b(3,ND), z, phi, worst
        real(dp)           :: d, dmax
        integer            :: dir1(NP), dirn(NP), i, j, nthr_prev
        write(*,'(A)') 'test_assign_directions'
        ! golden-angle spirals: the bank, and particle normals off its points
        do j = 1, ND
            z   = 1. - 2. * (real(j) - 0.5) / real(ND)
            phi = real(j) * 2.399963
            nrm_b(:,j) = [sqrt(1. - z*z) * cos(phi), sqrt(1. - z*z) * sin(phi), z]
        end do
        do i = 1, NP
            z   = 1. - 2. * (real(i) - 0.37) / real(NP)
            phi = real(i) * 1.7 + 0.3
            nrm_p(:,i) = [sqrt(1. - z*z) * cos(phi), sqrt(1. - z*z) * sin(phi), z]
        end do
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        !$ call omp_set_num_threads(1)
        call polar_assign_directions(nrm_p, NP, nrm_b, ND, dir1)
        !$ call omp_set_num_threads(3)
        call polar_assign_directions(nrm_p, NP, nrm_b, ND, dirn)
        !$ call omp_set_num_threads(nthr_prev)
        worst = 0.
        do i = 1, NP
            dmax = -huge(1._dp)
            do j = 1, ND
                dmax = max(dmax, dot_product(real(nrm_p(:,i),dp), real(nrm_b(:,j),dp)))
            end do
            d     = dot_product(real(nrm_p(:,i),dp), real(nrm_b(:,dir1(i)),dp))
            worst = max(worst, real(dmax - d))
        end do
        call assert_true(worst <= TOL_DOT, 'each particle goes to the bank direction of the largest normal dot product')
        call assert_true(all(dirn == dir1), 'a team of three assigns the directions of one thread')
    end subroutine test_assign_directions

    !> covariance state weights on a clearly bimodal embedding
    subroutine test_state_weights()
        integer,  parameter   :: NPC = 150, NP = 2*NPC, NC = 2, NST = 2
        integer               :: i, q, state, nlab(NST)
        real(dp)              :: z(NP,NC), eigvals(NC), prec(NC,NC,NP)
        real,     allocatable :: weights(:,:), targets(:,:), bandwidths(:), neff(:)
        integer,  allocatable :: labels(:)
        logical               :: in_hull
        type(flex_latent)     :: latent
        type(flex_state_set)  :: st
        write(*,'(A)') 'test_state_weights'
        do i = 1, NPC
            z(i,     1) = -5.d0 + 0.01d0*real(mod(i,7),dp)
            z(i,     2) =  0.02d0*real(mod(i,5),dp)
            z(NPC+i, 1) =  5.d0 + 0.01d0*real(mod(i,7),dp)
            z(NPC+i, 2) =  0.02d0*real(mod(i,5),dp)
        end do
        eigvals = 1.d0
        prec    = 0.d0
        do i = 1, NP
            do q = 1, NC
                prec(q,q,i) = 1.d0                  ! identity posterior precision
            end do
        end do
        latent%z = z; latent%precision = prec; st%nstates = NST
        call build_covariance_state_weights(latent, NC, 0, 10, st)
        call move_alloc(st%weights, weights); call move_alloc(st%targets, targets); call move_alloc(st%bandwidths, bandwidths)
        call move_alloc(st%neff, neff); call move_alloc(st%labels, labels)
        call assert_true(size(weights,1) == NP .and. size(weights,2) == NST, 'weights are particles x states')
        call assert_int(NP, size(labels), 'one label per particle')
        call assert_true(all(labels >= 0) .and. all(labels <= NST), 'labels lie in 0..nstates')
        call assert_true(all(weights >= 0.), 'kernel weights are non-negative')
        in_hull = .true.
        do q = 1, NC
            do state = 1, NST
                if( real(targets(q,state),dp) < minval(z(:,q)) - 1.d-6 .or. &
                    &real(targets(q,state),dp) > maxval(z(:,q)) + 1.d-6 ) in_hull = .false.
            end do
        end do
        call assert_true(in_hull, 'state targets lie inside the occupied latent range')
        nlab = 0
        do i = 1, NP
            if( labels(i) >= 1 ) nlab(labels(i)) = nlab(labels(i)) + 1
        end do
        call assert_true(all(nlab >= 1), 'every state draws particles from a bimodal embedding')
        call assert_true(all(neff >= 1.), 'every state has a positive effective count')
        call assert_true(abs(real(targets(1,1),dp) - real(targets(1,2),dp)) >= 5.d0, &
            &'the state targets separate along the bimodal component')
    end subroutine test_state_weights

    !> a two-component truth observed with heteroscedastic noise through a weak prior:
    !! the noise scale calibrates to 1, the held-out rule picks K = 2 and the posterior
    !! means are closer to the truth than the raw latents
    subroutine test_deconvolution( n, smin, smax )
        integer,  intent(in) :: n            !< particles; the K ladder runs to min(4, n/2000)
        real(dp), intent(in) :: smin, smax   !< per-axis noise variance drawn uniformly in [smin,smax]
        integer,  parameter   :: D = 4
        real(dp), allocatable :: x(:,:), z(:,:), prec(:,:,:), zhalf(:,:,:), z0(:,:)
        real(dp)              :: prior(D), a, a_comp(D), s, g(D), mse_z, mse_x, mu_true(D,2), u
        integer               :: i, q, k_out, kt
        character(len=24)     :: tag
        write(tag,'(A,I0,A)') 'n=', n, ': '
        write(*,'(A,I0)') 'test_deconvolution n=', n
        allocate(x(n,D), z(n,D), prec(D,D,n), zhalf(n,D,2), z0(n,D))
        mu_true = 0.d0
        mu_true(1,1) = -1.5d0; mu_true(1,2) =  1.5d0
        mu_true(2,1) =  0.5d0; mu_true(2,2) = -0.5d0
        prior = 1.d0/4.d0                           ! prior variance 4 per axis (weak)
        call set_fixed_seed(20260924)
        do i = 1, n
            kt = merge(1, 2, mod(i,3) == 0)         ! weights 1/3, 2/3
            do q = 1, D
                x(i,q) = mu_true(q,kt) + 0.3d0*gauss()
            end do
            call random_number(u)
            s = smin + (smax - smin)*u              ! noise variance smin..smax per axis
            prec(:,:,i) = 0.d0
            do q = 1, D
                prec(q,q,i) = 1.d0/s + prior(q)     ! posterior precision = data + prior
                g(q)        = gauss()*sqrt(s)
            end do
            do q = 1, D
                z(i,q) = ((x(i,q) + g(q))/s)/prec(q,q,i)
                ! halves: each with half the data precision and independent noise
                zhalf(i,q,1) = ((x(i,q) + gauss()*sqrt(2.d0*s))/(2.d0*s))/(1.d0/(2.d0*s) + prior(q))
                zhalf(i,q,2) = ((x(i,q) + gauss()*sqrt(2.d0*s))/(2.d0*s))/(1.d0/(2.d0*s) + prior(q))
            end do
        end do
        z0 = z
        call calibrate_noise_scale(zhalf, prec, prior, n, D, a, a_comp)
        ! not derived
        call assert_true(abs(a - 1.d0) <= 0.15d0, trim(tag)//' the noise scale calibrates to 1 (within 0.15)')
        call deconvolve_latent(z, prec, prior, n, D, a, 4, k_out)
        call assert_int(2, k_out, trim(tag)//' the held-out rule picks K = 2')
        mse_z = sum((z0 - x)**2)/real(n*D,dp)
        mse_x = sum((z  - x)**2)/real(n*D,dp)
        ! not derived; a numpy emulation (9 seeds, n = 4000) gave 0.33-0.35; n = 20000 is not recorded
        call assert_true(mse_x <= 0.6d0*mse_z, trim(tag)//' posterior means are closer to the truth than the raw latents')
        write(*,'(A,F8.4,A,F8.4,A,F6.3)') '  mse(z)=', mse_z, '  mse(xhat)=', mse_x, '  a=', a

    contains

        real(dp) function gauss()
            real(dp) :: u1, u2
            call random_number(u1); call random_number(u2)
            gauss = sqrt(-2.d0*log(max(u1, 1.d-12)))*cos(2.d0*DPI*u2)
        end function gauss

    end subroutine test_deconvolution

    !> The production hybrid former against two distinct references.  The strict oracle sums
    !! the same polar sample positions directly, without the ring Gram/GEMV factorisation.  The
    !! Cartesian comparison is a separately labelled phase-0 observation of quadrature error.
    !! Both references intentionally gather from expanded cmat_exp with the same normalised KB
    !! stencil as production: they guard ring algebra, indexing, half-plane and Friedel handling,
    !! but do not independently validate expansion or the interpolation model.
    subroutine test_flex_estep_former( full_pass, ring_pass, low_pass, cart_linear_pass, ring_power_pass, &
            &full_rel, ring_rel, low_rel, linear_rel, cart_linear_rel, quad_rel, ring_fraction, &
            &full_tol, ring_tol, low_tol, linear_tol, ring_fraction_floor )
        logical,  intent(out) :: full_pass, ring_pass, low_pass, cart_linear_pass, ring_power_pass
        real(dp), intent(out) :: full_rel, ring_rel, low_rel, linear_rel, cart_linear_rel, quad_rel, ring_fraction
        real(dp), intent(out) :: full_tol, ring_tol, low_tol, linear_tol, ring_fraction_floor
        integer,              parameter           :: BOX                     = 24, NC = 2, BAND = 6, RHYB = 4, NTHR = 1
        real(dp),             parameter           :: COEFF(NC)               = [0.65d0, -0.40d0]
        real(dp),             parameter           :: MIN_RING_POWER_FRACTION = 0.10_dp
        type(flex_probe_fit), allocatable         :: fit
        class(parameters),    allocatable, target :: params
        class(sp_project),    allocatable         :: project
        type(fplane_type)                         :: fpl
        type(ori)                                 :: o
        real,                 allocatable         :: r0(:,:,:), rq(:,:,:,:)
        complex,              allocatable         :: bank(:,:)
        real(dp)                                  :: G(NC,NC), b(NC), c(NC), e_mm, myv, a
        real(dp)                                  :: Gref(NC,NC), bref(NC), cref(NC), eref, myref
        real(dp)                                  :: Ghi(NC,NC), bhi(NC), chi(NC), ehi, myhi
        real(dp)                                  :: Gsame(NC,NC), bsame(NC), csame(NC), esame, mysame
        real(dp)                                  :: Gring(NC,NC), bring(NC), cring(NC), ering, myring
        real(dp)                                  :: Glow(NC,NC), blow(NC), clow(NC), elow, mylow
        real(dp)                                  :: Glref(NC,NC), blref(NC), clref(NC), elref, mylref
        real                                      :: ctr, xyz(3), rot(3,3)
        integer                                   :: i, j, k, q, r, ir, nlow, nops, lim, pf
        allocate(fit, params, project, r0(BOX,BOX,BOX), rq(BOX,BOX,BOX,NC))
        allocate(fit%estep)
        params%box_crop  = BOX
        params%smpd_crop = 1.0
        params%oritype   = 'cls3D'
        ctr = 0.5*real(BOX + 1)
        do k = 1, BOX
            xyz(3) = real(k) - ctr
            do j = 1, BOX
                xyz(2) = real(j) - ctr
                do i = 1, BOX
                    xyz(1) = real(i) - ctr
                    r0(i,j,k) = blob(xyz, [2.2,-1.6,0.7], 0.9) + &
                        &0.70*blob(xyz, [-2.4,1.2,-1.1], 1.1) + 0.45*blob(xyz, [0.1,2.5,1.4], 0.8)
                    rq(i,j,k,1) = blob(xyz, [1.4,2.0,-0.8], 0.8) - &
                        &0.80*blob(xyz, [-1.8,-1.3,1.0], 1.0)
                    rq(i,j,k,2) = blob(xyz, [-2.0,1.6,0.4], 0.9) + &
                        &0.65*blob(xyz, [2.3,-1.1,-1.2], 0.8) - 0.40*blob(xyz, [0.2,2.5,1.3], 1.1)
                end do
            end do
        end do
        fit%model%ncomp = NC
        allocate(fit%model%basis_vols(NC))
        call prepare_volume(fit%model%mean_vol, r0)
        do q = 1, NC
            call prepare_volume(fit%model%basis_vols(q), rq(:,:,:,q))
        end do
        call o%new(.false.)
        call o%set_euler([0.0, 0.0, 0.0])

        ! A no-CTF plane carrying exactly mean + U*COEFF, stored as gen_fplane4rec stores
        ! it: native lattice, k<=0; frlims and nyq keep their padded meaning.
        pf  = OSMPL_PAD_FAC
        lim = pf*(BOX/2)
        allocate(fpl%cmplx_plane(-BOX/2:BOX/2,-BOX/2:0), source=CMPLX_ZERO)
        allocate(fpl%transfer_plane(-BOX/2:BOX/2,-BOX/2:0), source=cmplx(1.0,0.0))
        allocate(fpl%ctfsq_plane(-BOX/2:BOX/2,-BOX/2:0), source=1.0)
        fpl%frlims = 0
        fpl%frlims(1,:) = [-lim,lim]
        fpl%frlims(2,:) = [-lim,lim]
        fpl%nyq = pf*BAND
        allocate(fit%iter%mean_fpl(NTHR), fit%iter%basis_fpls(NC,NTHR), fit%iter%mean_es(NTHR))
        call project_fplanes_mean_basis(fit%model%mean_vol, fit%model%basis_vols, o, fpl, &
            &fit%iter%mean_es(1), fit%iter%mean_fpl(1), fit%iter%basis_fpls(:,1), apply_ctf_amp=.true.)
        fpl%cmplx_plane = fit%iter%mean_fpl(1)%cmplx_plane
        do q = 1, NC
            fpl%cmplx_plane = fpl%cmplx_plane + real(COEFF(q))*fit%iter%basis_fpls(q,1)%cmplx_plane
        end do

        ! One exact bank direction, identity relative in-plane rotation.
        fit%estep%l_pol_hyb = .true.
        fit%estep%rhyb_es   = RHYB
        fit%estep%nyqb_es   = BAND
        fit%estep%nyqr_es   = BAND
        fit%estep%hlo_es    = lbound(fpl%cmplx_plane,1)
        fit%estep%hhi_es    = ubound(fpl%cmplx_plane,1)
        fit%estep%klo_es    = lbound(fpl%cmplx_plane,2)
        call polar_grid_build(fit%estep%pg_es, RHYB+1, BAND, &
            &fit%estep%hlo_es, fit%estep%hhi_es, fit%estep%klo_es, gate_lo=RHYB*(RHYB+1))
        fit%estep%nsamp_es  = fit%estep%pg_es%nsamp
        fit%estep%nsamp2_es = 2*fit%estep%nsamp_es
        fit%estep%nk_es     = fit%estep%pg_es%nk
        allocate(fit%estep%dir_es(1), fit%estep%cae(1), fit%estep%sae(1))
        fit%estep%dir_es = 1; fit%estep%cae = 1.0; fit%estep%sae = 0.0
        call build_exact_positions(fit%estep%hex_es, fit%estep%kex_es, fit%estep%npos_es)
        allocate(bank(fit%estep%nsamp_es,0:NC))
        allocate(fit%estep%UsallE(fit%estep%nsamp2_es,0:NC,1))
        allocate(fit%estep%CfE(NC*NC,fit%estep%nk_es,1))
        allocate(fit%estep%Cm0E(NC,fit%estep%nk_es,1), fit%estep%c00E(fit%estep%nk_es,1))
        allocate(fit%estep%CspE(0:NC,0:NC,NTHR))
        allocate(fit%estep%xws_es(fit%estep%nsamp2_es,NTHR))
        allocate(fit%estep%wr_es(fit%estep%nk_es,NTHR), fit%estep%wrd_es(fit%estep%nk_es,NTHR))
        allocate(fit%estep%Reb_es(0:NC,NTHR))
        rot = o%get_mat()
        call polar_project_recs(fit%model%mean_vol, fit%model%basis_vols, NC, rot, fit%estep%pg_es, bank)
        do q = 0, NC
            do r = 1, fit%estep%nsamp_es
                fit%estep%UsallE(2*r-1,q,1) = fit%estep%pg_es%sqwq(r)*real(bank(r,q))
                fit%estep%UsallE(2*r,  q,1) = fit%estep%pg_es%sqwq(r)*aimag(bank(r,q))
            end do
        end do
        do ir = 1, fit%estep%nk_es
            call polar_ring_gram(fit%estep%UsallE(1,0,1), fit%estep%nsamp2_es, NC, &
                &fit%estep%pg_es%rbeg(ir), fit%estep%pg_es%rend(ir)-fit%estep%pg_es%rbeg(ir)+1, &
                &fit%estep%CspE(0,0,1), fit%estep%CfE(1,ir,1), fit%estep%Cm0E(1,ir,1))
            fit%estep%c00E(ir,1) = polar_ring_selfpower(fit%estep%UsallE(1,0,1), &
                &fit%estep%nsamp2_es, fit%estep%pg_es%rbeg(ir), &
                &fit%estep%pg_es%rend(ir)-fit%estep%pg_es%rbeg(ir)+1)
        end do
        allocate(fit%iter%Gth(NC,NC,NTHR), fit%iter%bth(NC,NTHR), fit%iter%cth(NC,NTHR))
        allocate(fit%diag%sec_ring_thr(NTHR), fit%diag%sec_exact_thr(NTHR), &
            &fit%diag%sec_solve_thr(NTHR), source=0.d0)
        call fit_estep_former_polar(fit, fit%model%mean_vol, o, fpl, 1, 1, a, e_mm, myv)
        G = fit%iter%Gth(:,:,1); b = fit%iter%bth(:,1); c = fit%iter%cth(:,1)
        call direct_polar_stats(fit%estep%UsallE(:,:,1), fit%estep%xws_es(:,1), &
            &fit%estep%wrd_es(:,1), Ghi, bhi, chi, ehi, myhi)
        call direct_cartesian_stats(fit%model%mean_vol, fit%model%basis_vols, o, fpl, RHYB, &
            &Glref, blref, clref, elref, mylref)
        Gsame = Ghi + Glref; bsame = bhi + blref; csame = chi + clref
        esame = ehi + elref; mysame = myhi + mylref
        ring_fraction = abs(ehi)/max(abs(esame),tiny(1.0_dp))
        do q = 1, NC
            ring_fraction = min(ring_fraction, &
                &abs(Ghi(q,q))/max(abs(Gsame(q,q)),tiny(1.0_dp)))
        end do
        call direct_cartesian_stats(fit%model%mean_vol, fit%model%basis_vols, o, fpl, BAND, &
            &Gref, bref, cref, eref, myref)

        full_rel = stats_relerr(G, b, c, e_mm, myv, Gsame, bsame, csame, esame, mysame)
        Gring = G - Glref; bring = b - blref; cring = c - clref
        ering = e_mm - elref; myring = myv - mylref
        ring_rel = stats_relerr(Gring, bring, cring, ering, myring, Ghi, bhi, chi, ehi, myhi)
        Glow = G - Ghi; blow = b - bhi; clow = c - chi
        elow = e_mm - ehi; mylow = myv - myhi
        low_rel  = stats_relerr(Glow, blow, clow, elow, mylow, Glref, blref, clref, elref, mylref)
        quad_rel = stats_relerr(G, b, c, e_mm, myv, Gref, bref, cref, eref, myref)
        linear_rel      = linearity_relerr(G, b, c, e_mm, myv)
        cart_linear_rel = linearity_relerr(Gref, bref, cref, eref, myref)
        nlow  = fit%estep%npos_es
        nops  = nlow + 2*fit%estep%nsamp_es
        ! Dot products accumulate single-precision projected samples.  gamma_n <= n*eps to
        ! first order; the constants cover the two-stage ring sum/GEMV and the final low-k add.
        full_tol   = 32.d0*real(epsilon(1.0),dp)*real(max(1,nops),dp)
        ! The isolated pieces each include one subtraction from the full former result.
        ring_tol   = 2.d0*full_tol
        low_tol    = 2.d0*full_tol
        linear_tol = 64.d0*real(epsilon(1.0),dp)*real(max(1,nops)*(NC+1),dp)
        ! This is a fixture-design guard: every tested diagonal must carry material ring power.
        ring_fraction_floor = MIN_RING_POWER_FRACTION
        full_pass   = full_rel   <= full_tol
        ring_power_pass = ring_fraction >= ring_fraction_floor
        ring_pass   = ring_rel   <= ring_tol
        low_pass    = low_rel    <= low_tol
        cart_linear_pass = cart_linear_rel <= linear_tol

        deallocate(bank, r0, rq)
        if( allocated(fpl%cmplx_plane) )    deallocate(fpl%cmplx_plane)
        if( allocated(fpl%transfer_plane) ) deallocate(fpl%transfer_plane)
        if( allocated(fpl%ctfsq_plane) )    deallocate(fpl%ctfsq_plane)
        call o%kill
        call fit%kill
        deallocate(fit, project, params)

    contains

        pure real function blob( xyz, centre, sigma2 ) result( val )
            real, intent(in) :: xyz(3), centre(3)
            real, intent(in) :: sigma2
            val = exp(-sum((xyz-centre)**2)/(2.0*sigma2))
        end function blob

        subroutine prepare_volume( vol, rmat )
            type(flex_lattice_volume), intent(inout) :: vol
            real,                      intent(in)    :: rmat(BOX,BOX,BOX)
            call vol%new(BOX, params%smpd_crop)
            call vol%set_rmat(rmat)
            call vol%prepare
        end subroutine prepare_volume

        subroutine build_exact_positions( hs, ks, npos )
            integer,              allocatable, intent(out) :: hs(:), ks(:)
            integer,              intent(out)              :: npos
            integer :: h, kk, p
            npos = count_halfplane(RHYB)
            allocate(hs(npos), ks(npos))
            p = 0
            do kk = -RHYB, 0
                do h = -RHYB, merge(0,RHYB,kk==0)
                    if( h*h + kk*kk > RHYB*(RHYB+1) ) cycle
                    p = p + 1; hs(p) = h; ks(p) = kk
                end do
            end do
        end subroutine build_exact_positions

        integer function count_halfplane( khi ) result( n )
            integer, intent(in) :: khi
            integer :: h, kk
            n = 0
            do kk = -khi, 0
                do h = -khi, merge(0,khi,kk==0)
                    if( h*h + kk*kk <= khi*(khi+1) ) n = n + 1
                end do
            end do
        end function count_halfplane

        !> Brute-force sum over the exact polar rows consumed by the former.  Unlike
        !! polar_ring_gram + dgemv, this never forms ring Gram tables.
        subroutine direct_polar_stats( Us, xws, wr, Go, bo, co, eo, myo )
            real,     intent(in)  :: Us(:,0:), xws(:)
            real(dp), intent(in)  :: wr(:)
            real(dp), intent(out) :: Go(NC,NC), bo(NC), co(NC), eo, myo
            real(dp) :: u0r, u0i, uqr, uqi, urr, uri, yr, yi, wri
            integer  :: ir_, j_, iq, jq
            Go = 0.d0; bo = 0.d0; co = 0.d0; eo = 0.d0; myo = 0.d0
            do ir_ = 1, fit%estep%nk_es
                wri = wr(ir_)
                do j_ = fit%estep%pg_es%rbeg(ir_), fit%estep%pg_es%rend(ir_)
                    u0r = real(Us(2*j_-1,0),dp); u0i = real(Us(2*j_,0),dp)
                    yr  = real(xws(2*j_-1),dp);  yi  = real(xws(2*j_),dp)
                    eo  = eo  + wri*(u0r*u0r + u0i*u0i)
                    myo = myo + u0r*yr + u0i*yi
                    do iq = 1, NC
                        uqr = real(Us(2*j_-1,iq),dp); uqi = real(Us(2*j_,iq),dp)
                        bo(iq) = bo(iq) + uqr*yr + uqi*yi
                        co(iq) = co(iq) + wri*(uqr*u0r + uqi*u0i)
                        do jq = iq, NC
                            urr = real(Us(2*j_-1,jq),dp); uri = real(Us(2*j_,jq),dp)
                            Go(iq,jq) = Go(iq,jq) + wri*(uqr*urr + uqi*uri)
                        end do
                    end do
                end do
            end do
            do jq = 1, NC
                do iq = jq+1, NC
                    Go(iq,jq) = Go(jq,iq)
                end do
            end do
        end subroutine direct_polar_stats

        !> the Cartesian statistics of the half-plane disc khi, one gather per lattice point (the oracle the
        !! former's ring/exact split must reproduce)
        subroutine direct_cartesian_stats( rec0, recs, ori_here, plane, khi, &
                &Go, bo, co, eo, myo )
            type(flex_lattice_volume), intent(in)    :: rec0, recs(NC)
            class(ori),                intent(inout) :: ori_here
            type(fplane_type),         intent(in)    :: plane
            integer,                   intent(in)    :: khi
            real(dp),                  intent(out)   :: Go(NC,NC), bo(NC), co(NC), eo, myo
            type(rec_samples) :: smp1
            real              :: rmat(3,3), loc(3,1)
            integer           :: h, kk, iq, jq
            complex           :: u0, uq(NC), val(1), tf, yv
            complex(dp)       :: u0d, yd
            Go = 0.d0; bo = 0.d0; co = 0.d0; eo = 0.d0; myo = 0.d0
            rmat = ori_here%get_mat()
            do kk = -khi, 0
                do h = -khi, merge(0,khi,kk==0)
                    if( h*h + kk*kk > khi*(khi+1) ) cycle
                    loc(:,1) = real(h)*rmat(1,:) + real(kk)*rmat(2,:)
                    call rec0%point_samples(smp1, loc)
                    tf = plane%transfer_plane(h,kk)
                    yv = plane%cmplx_plane(h,kk)
                    call rec0%gather(smp1, val)
                    u0 = tf*val(1)
                    do iq = 1, NC
                        call recs(iq)%gather(smp1, val)
                        uq(iq) = tf*val(1)
                    end do
                    u0d = cmplx(u0,kind=dp); yd = cmplx(yv,kind=dp)
                    eo  = eo  + real(conjg(u0d)*u0d,dp)
                    myo = myo + real(conjg(u0d)*yd,dp)
                    do iq = 1, NC
                        bo(iq) = bo(iq) + real(conjg(cmplx(uq(iq),kind=dp))*yd,dp)
                        co(iq) = co(iq) + real(conjg(cmplx(uq(iq),kind=dp))*u0d,dp)
                        do jq = iq, NC
                            Go(iq,jq) = Go(iq,jq) + real(conjg(cmplx(uq(iq),kind=dp))* &
                                &cmplx(uq(jq),kind=dp),dp)
                        end do
                    end do
                end do
            end do
            do jq = 1, NC
                do iq = jq+1, NC
                    Go(iq,jq) = Go(jq,iq)
                end do
            end do
            call smp1%kill
        end subroutine direct_cartesian_stats

        real(dp) function stats_relerr( Ga, ba, ca, ea, ma, Ge, be, ce, ee, me ) result( err )
            real(dp), intent(in) :: Ga(NC,NC), ba(NC), ca(NC), ea, ma
            real(dp), intent(in) :: Ge(NC,NC), be(NC), ce(NC), ee, me
            err = max(maxval(abs(Ga-Ge))/max(maxval(abs(Ge)),tiny(1.0_dp)), &
                &maxval(abs(ba-be))/max(maxval(abs(be)),tiny(1.0_dp)), &
                &maxval(abs(ca-ce))/max(maxval(abs(ce)),tiny(1.0_dp)), &
                &abs(ea-ee)/max(abs(ee),tiny(1.0_dp)), abs(ma-me)/max(abs(me),tiny(1.0_dp)))
        end function stats_relerr

        real(dp) function linearity_relerr( Gin, bin, cin, ein, mval ) result( err )
            real(dp), intent(in) :: Gin(NC,NC), bin(NC), cin(NC), ein, mval
            real(dp) :: bscale, mscale, lhs(NC), lin_m
            lhs   = bin - cin - matmul(Gin, COEFF)
            lin_m = mval - ein - dot_product(COEFF, cin)
            bscale = max(maxval(abs(bin)), maxval(abs(cin)), maxval(abs(matmul(Gin,COEFF))))
            mscale = max(abs(mval), abs(ein), abs(dot_product(COEFF,cin)))
            err = max(maxval(abs(lhs))/max(bscale,tiny(1.0_dp)), &
                &abs(lin_m)/max(mscale,tiny(1.0_dp)))
        end function linearity_relerr

    end subroutine test_flex_estep_former

    subroutine test_flex_crossfsc( signed_pass, noise_pass, noise_mean, noise_floor )
        logical,  intent(out) :: signed_pass, noise_pass
        real(dp), intent(out) :: noise_mean, noise_floor
        integer,              parameter   :: BOX = 16, NC = 2
        type(flex_probe_fit), allocatable :: fits(:)
        class(parameters),    allocatable :: params
        type(xfsc_ctx_t)                  :: ctx
        real,                 allocatable :: ra(:,:,:,:), rb(:,:,:,:)
        real(dp)                          :: proj
        integer,              allocatable :: shell_count(:)
        integer                           :: f, q, fsz, lims(3,2), h, k, l, sh
        allocate(params, fits(2), ra(BOX,BOX,BOX,NC), rb(BOX,BOX,BOX,NC))
        fsz = max(1, fdim(BOX) - 1)
        params%box_crop = BOX
        params%smpd_crop = 1.0
        do f = 1, 2
            fits(f)%model%ncomp = NC
            allocate(fits(f)%history%prev_real(NC))
            allocate(fits(f)%diag%xf_h_e(fsz,NC), fits(f)%diag%xf_h_o(fsz,NC))
            fits(f)%diag%xf_h_e  = 1.0
            fits(f)%diag%xf_h_o  = 1.0
            do q = 1, NC
                call fits(f)%history%prev_real(q)%new([BOX,BOX,BOX], 1.0)
            end do
        end do

        call seed_rnd_fixed(20261006)
        call random_number(ra)
        ra = ra - 0.5
        proj = sum(real(ra(:,:,:,1),dp)*real(ra(:,:,:,2),dp)) / &
            &sum(real(ra(:,:,:,1),dp)**2)
        ra(:,:,:,2) = ra(:,:,:,2) - real(proj)*ra(:,:,:,1)
        rb(:,:,:,1) = -ra(:,:,:,2)
        rb(:,:,:,2) =  ra(:,:,:,1)
        call install_bases(fits, ra, rb)
        call init_context(ctx, fsz)
        call xfsc_paired_record(ctx, params, fits, 1)
        signed_pass = ctx%xf%nrec == 1
        if( signed_pass )then
            ! B's second component is -A's first: the FSC near 1 proves the sign was resolved
            signed_pass = all(ctx%xf%recs(1)%match_a == [1,2]) .and. &
                &all(ctx%xf%recs(1)%match_b == [2,1]) .and. &
                &all(abs(ctx%xf%recs(1)%fsc_cross - 1.0) < 2.0e-5)
        endif
        call ctx%kill

        call seed_rnd_fixed(20261007)
        call random_number(ra)
        call random_number(rb)
        ra = ra - 0.5
        rb = rb - 0.5
        call install_bases(fits, ra, rb)
        call init_context(ctx, fsz)
        call xfsc_paired_record(ctx, params, fits, 1)
        noise_mean = sum(abs(real(ctx%xf%recs(1)%fsc_cross(2:fsz,:),dp))) / &
            &real(max(1,(fsz-1)*NC),dp)
        allocate(shell_count(fsz), source=0)
        lims = fits(1)%history%prev_real(1)%loop_lims(2)
        do k = lims(2,1), lims(2,2)
            do h = lims(1,1), lims(1,2)
                do l = lims(3,1), lims(3,2)
                    sh = nint(sqrt(real(h*h + k*k + l*l)))
                    if( sh >= 1 .and. sh <= fsz ) shell_count(sh) = shell_count(sh) + 1
                end do
            end do
        end do
        ! For independent Fourier fields, shell FSC fluctuates on the 1/sqrt(N_shell)
        ! scale.  Three times the mean scale is the declared finite-sample floor.
        noise_floor = 3.d0*sum(1.d0/sqrt(real(max(1,shell_count(2:fsz)),dp))) / &
            &real(max(1,fsz-1),dp)
        noise_pass = noise_mean < noise_floor

        call ctx%kill
        call del_file(COV_XFSC_FNAME)
        do f = 1, 2
            call fits(f)%kill
        end do
        deallocate(fits, params, ra, rb, shell_count)

    contains

        subroutine install_bases( fits_, a, b )
            type(flex_probe_fit), intent(inout) :: fits_(2)
            real,                 intent(in)    :: a(BOX,BOX,BOX,NC), b(BOX,BOX,BOX,NC)
            integer :: iq
            do iq = 1, NC
                call fits_(1)%history%prev_real(iq)%set_rmat(a(:,:,:,iq), .false.)
                call fits_(2)%history%prev_real(iq)%set_rmat(b(:,:,:,iq), .false.)
            end do
        end subroutine install_bases

        subroutine init_context( ctx_, filtsz )
            type(xfsc_ctx_t), intent(inout) :: ctx_
            integer,          intent(in)    :: filtsz
            call ctx_%new
            ctx_%l_loaded   = .false.
            ctx_%filtsz     = filtsz
        end subroutine init_context

    end subroutine test_flex_crossfsc

end module simple_flex_pca_tester
