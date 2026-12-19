!@descr: unit tests for the nonuniform filter's cross-half competition: the squared-error unary and its noise level
! (image::nu_objective, nu_objective_noise_scale), the ranking's independence of that level, the label field of
! setup_nu_dmats/optimize_nu_cutoff_finds on a two-resolution phantom (a white Gaussian field smoothed finely on
! the left and coarsely on the right, unit sdev, plus independent per-half noise, more of it on the right) and
! the auxiliary member's admission and voxels. Expected values: closed forms and the fixtures' construction.
submodule (simple_nu_filter) simple_nu_filter_tester
use simple_test_utils
use simple_rnd, only: seed_rnd_fixed
!$ use omp_lib, only: omp_get_max_threads, omp_get_num_procs, omp_set_num_threads
implicit none

#include "simple_local_flags.inc"

integer, parameter :: BOX        = 64
real,    parameter :: SMPD       = 2.
real,    parameter :: MSKDIAM    = 100. ! A: a support sphere of radius 25 px
integer, parameter :: SEED       = 20261006
real,    parameter :: SIG_FINE   = 0.7  ! px: Gaussian smoothing of the white field, fine half
real,    parameter :: SIG_COARSE = 2.5  ! px: coarse half
real,    parameter :: NOISE      = 0.5  ! per-half noise sdev, unit signal sdev
real,    parameter :: EXTRA      = 0.7  ! additional per-half disagreement sdev, coarse half only
integer, parameter :: MARGIN     = 8    ! px either side of the split left out of the region statistics
! runs of the label optimisation on one setup: a few in the gate, more for the nightly race check
integer, parameter :: NREP_FAST  = 4, NREP_LIB = 20

contains

    module subroutine run_all_nu_filter_tests()
        write(logfhandle,'(A)') '**** running all nonuniform filter tests ****'
        call test_objective_closed_form()
        call test_noise_scale()
        call test_ranking_scale_free()
        call test_coarser_region()
        call test_composition_per_label()
        call test_composition_kept()
        call test_aux_member()
        call test_nu_evidence_nulls()
        call test_soft_cutoffs()
        call test_tent_smooth_exact()
        call test_label_field_threads(NREP_FAST)
    end subroutine run_all_nu_filter_tests

    module subroutine run_all_nu_filter_lib_tests()
        write(logfhandle,'(A)') '**** running all nonuniform filter library tests ****'
        call test_label_field_threads(NREP_LIB)
    end subroutine run_all_nu_filter_lib_tests

    subroutine set_nu_filter_report( l_report )
        logical, intent(in) :: l_report
        nu_l_report = l_report
    end subroutine set_nu_filter_report

    ! Read selected cutoffs from the label field, restricted to the fixture region when supplied.
    subroutine pack_filtmap_lowpass_limits( lowpass_vals, mask )
        real,    allocatable, intent(out) :: lowpass_vals(:)
        logical, optional,    intent(in)  :: mask(:,:,:)
        integer(kind=NU_LABEL_KIND), allocatable :: labels(:)
        integer :: i
        if( .not.allocated(filtmap)  ) THROW_HARD('missing label field in NU test fixture')
        if( .not.allocated(nu_lmask) ) THROW_HARD('missing support in NU test fixture')
        if( present(mask) )then
            if( any(shape(mask) /= shape(filtmap)) ) THROW_HARD('region shape mismatch in NU test fixture')
            labels = pack(filtmap, nu_lmask .and. mask)
        else
            labels = pack(filtmap, nu_lmask)
        endif
        allocate(lowpass_vals(size(labels)))
        do i = 1, size(labels)
            lowpass_vals(i) = nu_label_lowpass_limit(int(labels(i)))
        enddo
    end subroutine pack_filtmap_lowpass_limits

    ! the label optimisation at every processor, nrep times on one setup: the same label field each time (the smoothing
    ! beta is a real reduction, so the field is reproducible at a fixed thread count; the level smoothings and the
    ! Potts sweeps run in parallel)
    subroutine test_label_field_threads( nrep )
        integer, intent(in) :: nrep
        real, allocatable :: lp_first(:), lp_rep(:)
        type(image) :: even, odd
        integer     :: irep, ndiff, nthr_prev, nthr_full
        write(logfhandle,'(A)') '-- test_label_field_threads'
        nthr_prev = 1
        nthr_full = 1
        !$ nthr_prev = omp_get_max_threads()
        !$ nthr_full = omp_get_num_procs()
        call make_pair(.true., even, odd)
        call set_nu_filter_report(.false.)
        !$ call omp_set_num_threads(nthr_full)
        ndiff = 0
        call setup_nu_dmats(even, odd, MSKDIAM, [real ::])
        do irep = 1, nrep
            call optimize_nu_cutoff_finds()
            if( irep == 1 )then
                call pack_filtmap_lowpass_limits(lp_first)
            else
                call pack_filtmap_lowpass_limits(lp_rep)
                if( size(lp_rep) /= size(lp_first) )then
                    ndiff = ndiff + 1
                else
                    ndiff = ndiff + count(lp_rep /= lp_first)
                endif
            endif
        end do
        call cleanup_nu_filter()
        !$ call omp_set_num_threads(nthr_prev)
        call set_nu_filter_report(.true.)
        call even%kill
        call odd%kill
        call assert_int(0, ndiff, 'the label field is the same in every run at every processor')
    end subroutine test_label_field_threads

    ! The tent smoothing (zero rows and planes written without filtering, Y and Z columns filtered a plane at a time)
    ! equals the column-by-column filtering it replaced, reference_tent_smooth, bit for bit: odd box sizes, radii 1-7,
    ! zero rows, planes and slabs (of either sign) beside random values; at one thread and 20 times at every processor
    subroutine test_tent_smooth_exact()
        integer, parameter   :: NX = 23, NY = 17, NZ = 19
        real,    allocatable :: vol(:,:,:), ref(:,:,:), new(:,:,:), tmp(:,:,:)
        integer :: radius, irep, nthr_prev, nthr_full, ndiff, i, j, k
        write(logfhandle,'(A)') 'test_tent_smooth_exact'
        nthr_prev = 1
        nthr_full = 1
        !$ nthr_prev = omp_get_max_threads()
        !$ nthr_full = omp_get_num_procs()
        allocate(vol(NX,NY,NZ), ref(NX,NY,NZ), new(NX,NY,NZ), tmp(NX,NY,NZ))
        call seed_rnd_fixed(SEED)
        do k = 1,NZ
            do j = 1,NY
                do i = 1,NX
                    vol(i,j,k) = ran3() - 0.3
                end do
            end do
        end do
        vol(:,3,:)   = 0. ! an XZ slab
        vol(:,:,5)   = 0. ! an XY plane
        vol(:,7,9)   = -0. ! a row of negative zeros
        vol(:,1:2,1) = 0. ! rows at the edge
        vol(4,:,:)   = 0. ! a YZ plane (zeros inside rows)
        ndiff = 0
        do radius = 1,7
            ref = vol
            call reference_tent_smooth(ref, tmp, NX, NY, NZ, radius)
            !$ call omp_set_num_threads(1)
            new = vol
            call tent_smooth_3d(new, tmp, NX, NY, NZ, radius)
            ndiff = ndiff + count(transfer(new, 1, size(new)) /= transfer(ref, 1, size(ref)))
            !$ call omp_set_num_threads(nthr_full)
            do irep = 1,20
                new = vol
                call tent_smooth_3d(new, tmp, NX, NY, NZ, radius)
                ndiff = ndiff + count(transfer(new, 1, size(new)) /= transfer(ref, 1, size(ref)))
            end do
            !$ call omp_set_num_threads(nthr_prev)
        end do
        call assert_int(0, ndiff, 'the tent smoothing equals the column-by-column filtering, bit for bit')
        deallocate(vol, ref, new, tmp)
    end subroutine test_tent_smooth_exact

    ! the tent smoothing as it was before its zero skips and plane-wise Y/Z passes: one column at a time, serially
    subroutine reference_tent_smooth( vol, tmp, nx, ny, nz, radius )
        integer, intent(in)    :: nx, ny, nz, radius
        real,    intent(inout) :: vol(nx,ny,nz), tmp(nx,ny,nz)
        integer :: lext1, rext1, lext2, rext2
        lext1 = radius / 2
        rext1 = radius - lext1
        lext2 = rext1
        rext2 = lext1
        call pass(vol, tmp, 1, lext1, rext1)
        call pass(tmp, vol, 1, lext2, rext2)
        call pass(vol, tmp, 2, lext1, rext1)
        call pass(tmp, vol, 2, lext2, rext2)
        call pass(vol, tmp, 3, lext1, rext1)
        call pass(tmp, vol, 3, lext2, rext2)

    contains

        subroutine pass( src, dst, dim, lext, rext )
            real,    intent(in)  :: src(nx,ny,nz)
            real,    intent(out) :: dst(nx,ny,nz)
            integer, intent(in)  :: dim, lext, rext
            real    :: bx_in(nx), bx_out(nx), by_in(ny), by_out(ny), bz_in(nz), bz_out(nz)
            integer :: a, b
            select case(dim)
                case(1)
                    do b = 1,nz
                        do a = 1,ny
                            bx_in = src(:,a,b)
                            call filter_1d(bx_in, bx_out, nx, lext, rext)
                            dst(:,a,b) = bx_out
                        end do
                    end do
                case(2)
                    do b = 1,nz
                        do a = 1,nx
                            by_in = src(a,:,b)
                            call filter_1d(by_in, by_out, ny, lext, rext)
                            dst(a,:,b) = by_out
                        end do
                    end do
                case(3)
                    do b = 1,ny
                        do a = 1,nx
                            bz_in = src(a,b,:)
                            call filter_1d(bz_in, bz_out, nz, lext, rext)
                            dst(a,b,:) = bz_out
                        end do
                    end do
            end select
        end subroutine pass

        subroutine filter_1d( src, dst, n, lext, rext )
            integer, intent(in)  :: n, lext, rext
            real,    intent(in)  :: src(n)
            real,    intent(out) :: dst(n)
            integer :: i, j, box_width
            real    :: running_sum
            box_width   = lext + rext + 1
            running_sum = 0.0
            do j = -lext, rext
                running_sum = running_sum + src(max(1, min(n, 1 + j)))
            end do
            dst(1) = running_sum / real(box_width)
            do i = 2, n
                running_sum = running_sum &
                            + src(max(1, min(n, i + rext))) &
                            - src(max(1, min(n, i - 1 - lext)))
                dst(i) = running_sum / real(box_width)
            end do
        end subroutine filter_1d

    end subroutine reference_tent_smooth

    ! ---- fixtures -------------------------------------------------------------

    subroutine fill_gaussian( rmat )
        real, intent(inout) :: rmat(:,:,:)
        integer :: i, j, k
        do k = 1, size(rmat,3)
            do j = 1, size(rmat,2)
                do i = 1, size(rmat,1)
                    rmat(i,j,k) = gasdev()
                end do
            end do
        end do
    end subroutine fill_gaussian

    ! white field smoothed by a separable Gaussian of sigma_px (clamp-to-edge), zero mean and unit sdev
    function smoothed_field( white, sigma_px ) result( rmat )
        real, intent(in) :: white(BOX,BOX,BOX)
        real, intent(in) :: sigma_px
        real, allocatable :: rmat(:,:,:), tmp(:,:,:), kernel(:)
        integer :: r, m
        real    :: avg, sdev
        r = ceiling(3.5 * sigma_px)
        allocate(kernel(-r:r))
        do m = -r, r
            kernel(m) = exp(-0.5 * (real(m) / sigma_px)**2)
        end do
        kernel = kernel / sum(kernel)
        allocate(rmat(BOX,BOX,BOX), tmp(BOX,BOX,BOX))
        call convolve_axis(white, tmp,  kernel, r, 1)
        call convolve_axis(tmp,   rmat, kernel, r, 2)
        call convolve_axis(rmat,  tmp,  kernel, r, 3)
        avg  = sum(tmp) / real(BOX**3)
        sdev = sqrt(sum((tmp - avg)**2) / real(BOX**3))
        rmat = (tmp - avg) / sdev
    end function smoothed_field

    subroutine convolve_axis( src, dst, kernel, r, axis )
        integer, intent(in)  :: r, axis
        real,    intent(in)  :: src(BOX,BOX,BOX), kernel(-r:r)
        real,    intent(out) :: dst(BOX,BOX,BOX)
        integer :: i, j, k, m, n
        dst = 0.
        do k = 1, BOX
            do j = 1, BOX
                do i = 1, BOX
                    do m = -r, r
                        select case( axis )
                            case(1)
                                n = min(BOX, max(1, i + m))
                                dst(i,j,k) = dst(i,j,k) + kernel(m) * src(n,j,k)
                            case(2)
                                n = min(BOX, max(1, j + m))
                                dst(i,j,k) = dst(i,j,k) + kernel(m) * src(i,n,k)
                            case default
                                n = min(BOX, max(1, k + m))
                                dst(i,j,k) = dst(i,j,k) + kernel(m) * src(i,j,n)
                        end select
                    end do
                end do
            end do
        end do
    end subroutine convolve_axis

    ! even/odd = signal + independent noise. l_split: the signal is the fine field for i <= BOX/2 and the
    ! coarse field beyond, where each half also carries EXTRA independent disagreement; else the fine
    ! field everywhere under stationary noise.
    subroutine make_pair( l_split, even, odd )
        logical,     intent(in)    :: l_split
        type(image), intent(inout) :: even, odd
        real, allocatable :: white(:,:,:), s_fine(:,:,:), s_coarse(:,:,:), e(:,:,:), o(:,:,:)
        integer :: i, j, k
        call set_fixed_seed(SEED)
        allocate(white(BOX,BOX,BOX), e(BOX,BOX,BOX), o(BOX,BOX,BOX))
        call fill_gaussian(white)
        s_fine = smoothed_field(white, SIG_FINE)
        if( l_split ) s_coarse = smoothed_field(white, SIG_COARSE)
        do k = 1, BOX
            do j = 1, BOX
                do i = 1, BOX
                    if( l_split .and. i > BOX/2 )then
                        e(i,j,k) = s_coarse(i,j,k) + NOISE * gasdev() + EXTRA * gasdev()
                        o(i,j,k) = s_coarse(i,j,k) + NOISE * gasdev() + EXTRA * gasdev()
                    else
                        e(i,j,k) = s_fine(i,j,k) + NOISE * gasdev()
                        o(i,j,k) = s_fine(i,j,k) + NOISE * gasdev()
                    endif
                end do
            end do
        end do
        call even%new([BOX,BOX,BOX], SMPD, wthreads=.false.)
        call odd%new( [BOX,BOX,BOX], SMPD, wthreads=.false.)
        call even%set_rmat(e, .false.)
        call odd%set_rmat(o,  .false.)
    end subroutine make_pair

    subroutine support_sphere( lmask )
        logical, allocatable, intent(out) :: lmask(:,:,:)
        type(image) :: vol
        call vol%disc([BOX,BOX,BOX], SMPD, 0.5 * MSKDIAM / SMPD, lmask)
        call vol%kill
    end subroutine support_sphere

    ! ---- tests ----------------------------------------------------------------

    ! the unary is ((E - O_c)^2 + (E_c - O)^2) / (2 sigma^2) on the support and zero outside it
    subroutine test_objective_closed_form()
        integer, parameter   :: N     = 16
        real,    parameter   :: SIGMA = 0.8
        real,    allocatable :: er(:,:,:), ef(:,:,:), orw(:,:,:), of(:,:,:), diff(:,:,:)
        logical, allocatable :: lmask(:,:,:)
        type(image) :: e_raw, e_filt, o_raw, o_filt
        real(dp)    :: expected, maxerr, maxexp
        integer     :: i, j, k, n_outside
        write(logfhandle,'(A)') '-- test_objective_closed_form'
        call set_fixed_seed(SEED + 1)
        allocate(er(N,N,N), ef(N,N,N), orw(N,N,N), of(N,N,N), diff(N,N,N), lmask(N,N,N))
        call random_number(er)
        call random_number(ef)
        call random_number(orw)
        call random_number(of)
        er  = er  - 0.5
        ef  = ef  - 0.5
        orw = orw - 0.5
        of  = of  - 0.5
        do k = 1, N
            do j = 1, N
                do i = 1, N
                    lmask(i,j,k) = (i - N/2 - 1)**2 + (j - N/2 - 1)**2 + (k - N/2 - 1)**2 <= 36
                end do
            end do
        end do
        call new_from(e_raw,  er)
        call new_from(e_filt, ef)
        call new_from(o_raw,  orw)
        call new_from(o_filt, of)
        call e_raw%nu_objective(e_filt, o_raw, o_filt, diff, lmask, SIGMA)
        maxerr    = 0.d0
        maxexp    = 0.d0
        n_outside = 0
        do k = 1, N
            do j = 1, N
                do i = 1, N
                    if( lmask(i,j,k) )then
                        expected = (real(er(i,j,k) - of(i,j,k),dp)**2 + real(ef(i,j,k) - orw(i,j,k),dp)**2) / &
                            &(2.d0 * real(SIGMA,dp)**2)
                        maxerr = max(maxerr, abs(real(diff(i,j,k),dp) - expected))
                        maxexp = max(maxexp, expected)
                    else if( diff(i,j,k) /= 0. )then
                        n_outside = n_outside + 1
                    endif
                end do
            end do
        end do
        call assert_true(maxerr <= 1.d-5 * maxexp, 'the unary is the half sum of the squared cross-half residuals at the noise level')
        call assert_int(0, n_outside, 'outside the support the unary is the neutral zero')
        ! one residual of exactly sigma in each term costs one
        er  = 0.;  of  = 0.;  ef  = 0.;  orw = 0.
        er(N/2,N/2,N/2)  = SIGMA
        orw(N/2,N/2,N/2) = -SIGMA
        call e_raw%set_rmat(er, .false.)
        call e_filt%set_rmat(ef, .false.)
        call o_raw%set_rmat(orw, .false.)
        call o_filt%set_rmat(of, .false.)
        call e_raw%nu_objective(e_filt, o_raw, o_filt, diff, lmask, SIGMA)
        call assert_real(1., diff(N/2,N/2,N/2), 1.e-6, 'residuals of one noise level in both terms cost one')
        call e_raw%kill
        call e_filt%kill
        call o_raw%kill
        call o_filt%kill

    contains

        subroutine new_from( img, rmat )
            type(image), intent(inout) :: img
            real,        intent(in)    :: rmat(:,:,:)
            call img%new([N,N,N], SMPD, wthreads=.false.)
            call img%set_rmat(rmat, .false.)
        end subroutine new_from

    end subroutine test_objective_closed_form

    ! sigma_0 recovers the sdev of E - O; exact zero/zero voxels are left out; an all-zero pair gives one
    subroutine test_noise_scale()
        real,    parameter   :: SDEV = 0.3
        real,    allocatable :: white(:,:,:), s(:,:,:), e(:,:,:), o(:,:,:)
        logical, allocatable :: lmask(:,:,:)
        type(image) :: even, odd
        real        :: truth, est
        integer     :: i, j, k
        write(logfhandle,'(A)') '-- test_noise_scale'
        call set_fixed_seed(SEED + 2)
        allocate(white(BOX,BOX,BOX), e(BOX,BOX,BOX), o(BOX,BOX,BOX))
        call fill_gaussian(white)
        s = smoothed_field(white, SIG_FINE)
        do k = 1, BOX
            do j = 1, BOX
                do i = 1, BOX
                    e(i,j,k) = s(i,j,k) + SDEV * gasdev()
                    o(i,j,k) = s(i,j,k) + SDEV * gasdev()
                end do
            end do
        end do
        call support_sphere(lmask)
        call even%new([BOX,BOX,BOX], SMPD, wthreads=.false.)
        call odd%new( [BOX,BOX,BOX], SMPD, wthreads=.false.)
        call even%set_rmat(e, .false.)
        call odd%set_rmat(o,  .false.)
        truth = sqrt(2.) * SDEV
        est   = even%nu_objective_noise_scale(odd, lmask)
        write(logfhandle,'(A,F8.5,A,F8.5)') '   sigma_0 ', est, ', sdev of E - O ', truth
        call assert_real(truth, est, 0.03 * truth, 'sigma_0 is the sdev of the half-map difference')
        ! half of the support exactly zero in both halves, as a density-constrained solve leaves it
        e(BOX/2+1:,:,:) = 0.
        o(BOX/2+1:,:,:) = 0.
        call even%set_rmat(e, .false.)
        call odd%set_rmat(o,  .false.)
        est = even%nu_objective_noise_scale(odd, lmask)
        call assert_real(truth, est, 0.03 * truth, 'exact zero/zero voxels do not enter sigma_0')
        e = 0.
        o = 0.
        call even%set_rmat(e, .false.)
        call odd%set_rmat(o,  .false.)
        est = even%nu_objective_noise_scale(odd, lmask)
        call assert_real(1., est, 0., 'an all-zero pair has the unit level')
        call even%kill
        call odd%kill
    end subroutine test_noise_scale

    ! under stationary noise, scaling sigma_0 by a constant scales every unary by its inverse square
    ! and leaves the per-voxel winner among the candidates unchanged
    subroutine test_ranking_scale_free()
        real,    parameter   :: LPS(4)    = [12., 8., 6., 4.5]
        real,    parameter   :: SCALES(2) = [3.7, 0.2]
        real,    allocatable :: cost(:,:,:,:), cost_s(:,:,:,:)
        logical, allocatable :: lmask(:,:,:)
        type(image) :: even, odd
        type(image) :: even_bank(size(LPS)), odd_bank(size(LPS))
        real        :: sigma0, best, second, ref
        integer     :: i, j, k, c, is, n_flips, n_off, n_resolved, nmask
        write(logfhandle,'(A)') '-- test_ranking_scale_free'
        call make_pair(.false., even, odd)
        call support_sphere(lmask)
        nmask  = count(lmask)
        sigma0 = even%nu_objective_noise_scale(odd, lmask)
        allocate(cost(BOX,BOX,BOX,size(LPS)), cost_s(BOX,BOX,BOX,size(LPS)))
        do c = 1, size(LPS)
            call even_bank(c)%copy(even)
            call odd_bank(c)%copy(odd)
            call even_bank(c)%bp(0., LPS(c))
            call odd_bank(c)%bp(0., LPS(c))
            call even%nu_objective(even_bank(c), odd, odd_bank(c), cost(:,:,:,c), lmask, sigma0)
        end do
        do is = 1, size(SCALES)
            do c = 1, size(LPS)
                call even%nu_objective(even_bank(c), odd, odd_bank(c), cost_s(:,:,:,c), lmask, SCALES(is) * sigma0)
            end do
            n_flips    = 0
            n_off      = 0
            n_resolved = 0
            do k = 1, BOX
                do j = 1, BOX
                    do i = 1, BOX
                        if( .not.lmask(i,j,k) ) cycle
                        do c = 1, size(LPS)
                            ref = cost(i,j,k,c) / SCALES(is)**2
                            if( abs(cost_s(i,j,k,c) - ref) > 1.e-5 * max(ref, TINY) ) n_off = n_off + 1
                        end do
                        best   = minval(cost(i,j,k,:))
                        second = minval(cost(i,j,k,:), mask=cost(i,j,k,:) > best)
                        ! a tie within single-precision rounding has no winner to preserve
                        if( second - best <= 1.e-4 * max(best, TINY) ) cycle
                        n_resolved = n_resolved + 1
                        if( minloc(cost_s(i,j,k,:), dim=1) /= minloc(cost(i,j,k,:), dim=1) ) n_flips = n_flips + 1
                    end do
                end do
            end do
            write(logfhandle,'(A,F5.2,A,I0,A,I0)') '   scale ', SCALES(is), ': resolved voxels ', n_resolved, &
                &' of ', nmask
            call assert_int(0, n_off, 'every unary scales by the inverse square of the noise level')
            call assert_true(n_resolved > nint(0.99 * real(nmask)), 'nearly every support voxel has a resolved winner')
            call assert_int(0, n_flips, 'the per-voxel winner does not depend on the noise level')
        end do
        do c = 1, size(LPS)
            call even_bank(c)%kill
            call odd_bank(c)%kill
        end do
        call even%kill
        call odd%kill
    end subroutine test_ranking_scale_free

    ! the full competition (bank, smoothing, like-for-like selection, Potts prior) on the split phantom:
    ! the fine half takes labels at or finer than 6 A, the coarse disagreeing half at or coarser than 10 A
    subroutine test_coarser_region()
        real,    allocatable :: lp_fine(:), lp_coarse(:)
        logical, allocatable :: region(:,:,:)
        type(image) :: even, odd
        real        :: med_fine, med_coarse, frac_fine, frac_coarse
        write(logfhandle,'(A)') '-- test_coarser_region'
        call make_pair(.true., even, odd)
        call set_nu_filter_report(.false.)
        call setup_nu_dmats(even, odd, MSKDIAM, [real ::])
        call optimize_nu_cutoff_finds()
        allocate(region(BOX,BOX,BOX), source=.false.)
        region(1:BOX/2-MARGIN,:,:) = .true.
        call pack_filtmap_lowpass_limits(lp_fine, region)
        region = .false.
        region(BOX/2+1+MARGIN:BOX,:,:) = .true.
        call pack_filtmap_lowpass_limits(lp_coarse, region)
        call cleanup_nu_filter()
        call set_nu_filter_report(.true.)
        call even%kill
        call odd%kill
        call assert_true(size(lp_fine) > 1000 .and. size(lp_coarse) > 1000, 'both halves hold support voxels')
        frac_fine   = real(count(lp_fine   <= 6.5)) / real(max(1, size(lp_fine)))
        frac_coarse = real(count(lp_coarse >= 9.5)) / real(max(1, size(lp_coarse)))
        med_fine    = median_nocopy(lp_fine)
        med_coarse  = median_nocopy(lp_coarse)
        write(logfhandle,'(A,F6.2,A,F6.2,A)') '   median selected low-pass: fine half ', med_fine, &
            &' A, coarse half ', med_coarse, ' A'
        call assert_true(med_fine   <= 6.5, 'the fine half selects labels at or finer than 6 A')
        call assert_true(med_coarse >= 9.5, 'the coarse, disagreeing half selects labels at or coarser than 10 A')
        call assert_true(frac_fine   >= 0.9, 'at least 90% of the fine half is at or finer than 6 A')
        call assert_true(frac_coarse >= 0.9, 'at least 90% of the coarse half is at or coarser than 10 A')
    end subroutine test_coarser_region

    ! the composed pair of the split phantom, filtered again from the input halves: every voxel is its label's
    ! candidate (the edge-tapered half Butterworth-filtered at the label's cutoff; label 1 outside the support), exactly
    subroutine test_composition_per_label()
        real, allocatable :: bwfilter(:)
        type(image) :: even, odd, even_nu, odd_nu
        integer     :: icut, ndiff
        write(logfhandle,'(A)') '-- test_composition_per_label'
        call make_pair(.true., even, odd)
        call set_nu_filter_report(.false.)
        call setup_nu_dmats(even, odd, MSKDIAM, [real ::])
        call optimize_nu_cutoff_finds()
        call nu_filter_vols(even_nu, odd_nu, even, odd)
        allocate(bwfilter(BOX), source=0.)
        ndiff = 0
        do icut = 1, size(cutoff_finds)
            call butterworth_filter(cutoff_finds(icut), bwfilter)
            ndiff = ndiff + count_label_diffs(even, even_nu, icut) + count_label_diffs(odd, odd_nu, icut)
        enddo
        call assert_int(0, ndiff, 'every composed voxel is its label''s candidate, bit for bit')
        call assert_true(count(nu_lmask .and. filtmap > 1) > 1000, 'the composition holds labels beyond the coarsest')
        call cleanup_nu_filter()
        call set_nu_filter_report(.true.)
        call even%kill
        call odd%kill
        call even_nu%kill
        call odd_nu%kill

    contains

        ! voxels of label icut where the composed half differs from the half filtered at that label
        integer function count_label_diffs( half, composed, icut_loc ) result( n )
            type(image), intent(in)    :: half
            type(image), intent(inout) :: composed
            integer,     intent(in)    :: icut_loc
            real(kind=c_float), pointer     :: rmat_cand(:,:,:), rmat_comp(:,:,:)
            logical,            allocatable :: l_label(:,:,:)
            type(image) :: cand
            real        :: edge_mean
            call cand%copy(half)
            call cand%set_wthreads(.true.)
            call cand%taper_edges_vol(nint(COSMSKHALFWIDTH), edge_mean)
            call cand%fft
            call cand%apply_filter(bwfilter)
            call cand%ifft
            call cand%get_rmat_ptr(rmat_cand)
            call composed%get_rmat_ptr(rmat_comp)
            if( icut_loc == 1 )then
                l_label = (.not. nu_lmask) .or. filtmap == 1
            else
                l_label = nu_lmask .and. filtmap == icut_loc
            endif
            n = count(l_label .and. rmat_cand /= rmat_comp)
            call cand%kill
        end function count_label_diffs

    end subroutine test_composition_per_label

    ! Three slabs have known improvements of 0, 4 and 12 over the coarsest candidate.
    ! The middle slab occupies a majority of the sphere, while the full-weight dilation ring
    ! contains only the zero slab. Interior probes are beyond the smoothing kernel's reach.
    subroutine test_nu_evidence_nulls()
        integer, parameter :: MID = BOX/2
        type(image) :: even, odd, density, core, dilated, support
        real(kind=c_float), pointer     :: vox(:,:,:)
        logical,            allocatable :: signal(:,:,:)
        logical :: valid
        integer :: v, i
        call even%new([BOX,BOX,BOX],SMPD)
        even = 1.
        call odd%copy(even)
        call setup_nu_dmats(even, odd, MSKDIAM, [real ::])
        raw_dmats_mask = 0.
        do v = 1,n_nu_mask
            i = nu_mask_vox(1,v)
            if( i > MID-12 ) raw_dmats_mask(v,1) = 4.
            if( i > MID+12 ) raw_dmats_mask(v,1) = 12.
        enddo
        call segment_nu_evidence(even, odd, 3., 1., density, core, dilated, signal, valid)
        call assert_true(valid, 'the observed-sphere null resolves the high-improvement cap')
        call assert_true(signal(MID+16,MID,MID), '12 exceeds the spherical null of 4')
        call assert_false(signal(MID,MID,MID), 'the spherical median is background')
        call assert_false(signal(MID-16,MID,MID), 'zero improvement is background')
        call density%copy(even)
        call core%copy(even)
        call core%get_rmat_ptr(vox)
        vox(:MID-13,:,:) = 0.
        call dilated%copy(even)
        call support%copy(even)
        call density%get_rmat_ptr(vox)
        vox(MID+16,MID,MID) = 0.
        call segment_nu_evidence(even, odd, 3., 1., density, core, dilated, signal, valid, support)
        call assert_true(valid, 'the full-weight dilation ring supplies a valid solvent null')
        call assert_true(signal(MID,MID,MID), '4 exceeds the ring null of zero')
        call assert_false(signal(MID-16,MID,MID), 'the solvent ring stays background')
        call assert_false(signal(MID+16,MID,MID), 'the constrained domain excludes a high-gain exterior voxel')
        support = 0.5
        call segment_nu_evidence(even, odd, 3., 1., density, core, dilated, signal, valid, support)
        call assert_false(valid, 'a partial-weight PCG window cannot supply the solvent null')
        raw_dmats_mask = 1.
        call segment_nu_evidence(even, odd, 3., 1., density, core, dilated, signal, valid)
        call assert_false(valid, 'identical costs produce no evidence envelope')
        call cleanup_nu_filter()
        call even%kill
        call odd%kill
        call density%kill
        call core%kill
        call dilated%kill
        call support%kill
    end subroutine test_nu_evidence_nulls

    ! Five probes through the skirt with a planted finest (ML) winner. The expected references
    ! come from independent whole-half FFT filters at the two neighbouring bank rungs.
    subroutine test_soft_cutoffs()
        real,    parameter :: WEIGHTS(5) = [0., 0.0625, 0.5, 0.9375, 1.]
        integer, parameter :: LO(5) = [1,1,5,8,9], HI(5) = [1,2,5,9,9]
        integer, parameter :: MID = BOX/2
        type(image) :: even, odd, aux_e(1), aux_o(1), envelope, locres, even_nu, odd_nu
        real(kind=c_float), pointer :: w(:,:,:), field(:,:,:)
        real    :: lp(9), f
        integer :: i, nthr_prev, nthr_test, run
        call make_pair(.true., even, odd)
        call aux_e(1)%copy(even)
        call aux_o(1)%copy(odd)
        call aux_e(1)%mul(0.75)
        call aux_o(1)%mul(0.5)
        call setup_nu_dmats(even, odd, MSKDIAM, [4.], aux_e, aux_o)
        call optimize_nu_cutoff_finds()
        call assert_int(9, nu_aux_replacement_label, 'soft cutoff fixture admits the ML member')
        where( nu_lmask ) filtmap = 9
        call envelope%new([BOX,BOX,BOX], SMPD)
        call envelope%get_rmat_ptr(w)
        w = 0.
        w(MID+1:MID+5,MID,MID) = WEIGHTS
        do i = 1,8
            lp(i) = calc_lowpass_lim(cutoff_finds(i), BOX, SMPD)
        enddo
        lp(9) = 4.
        nthr_prev = 1
        nthr_test = 1
        !$ nthr_prev = omp_get_max_threads()
        !$ nthr_test = min(4,omp_get_num_procs())
        do run = 1,2
            !$ call omp_set_num_threads(merge(1,nthr_test,run == 1))
            call taper_nu_cutoffs(envelope)
            call nu_filter_vols(even_nu, odd_nu, even, odd)
            call get_nu_local_resolution_map(locres)
            call locres%get_rmat_ptr(field)
            call assert_real(lp(1), field(1,1,1), 0., 'the whole background has the coarsest cutoff')
            do i = 1,size(WEIGHTS)
                f = merge(0.5, 0., HI(i) /= LO(i))
                call assert_real((1.-f)*lp(LO(i)) + f*lp(HI(i)), field(MID+i,MID,MID), 1.e-6, &
                    &'local resolution follows the fractional bank coordinate')
            enddo
            call check_half(even, aux_e(1), even_nu)
            call check_half(odd, aux_o(1), odd_nu)
        enddo
        !$ call omp_set_num_threads(nthr_prev)
        call cleanup_nu_filter()
        call envelope%kill
        call locres%kill
        call even_nu%kill
        call odd_nu%kill
        call aux_e(1)%kill
        call aux_o(1)%kill
        call even%kill
        call odd%kill

    contains

        subroutine check_half( src, aux, result )
            class(image), intent(in) :: src, aux, result
            real(kind=c_float), pointer :: vox(:,:,:), actual(:,:,:)
            type(image) :: cand
            real        :: filters(BOX), edge_mean, values(5,9), expected, fraction
            integer     :: label, probe
            do label = 1,9
                if( label == 9 )then
                    call aux%get_rmat_ptr(vox)
                else
                    call cand%copy(src)
                    call cand%set_wthreads(.true.)
                    call cand%taper_edges_vol(nint(COSMSKHALFWIDTH), edge_mean)
                    call cand%fft
                    call butterworth_filter(cutoff_finds(label), filters)
                    call cand%apply_filter(filters)
                    call cand%ifft
                    call cand%get_rmat_ptr(vox)
                endif
                values(:,label) = vox(MID+1:MID+5,MID,MID)
            enddo
            call cand%kill
            call result%get_rmat_ptr(actual)
            call assert_true(abs(values(1,1)) > 1.e-5, 'solvent probe has nonzero low-frequency density')
            do probe = 1,5
                fraction = merge(0.5, 0., HI(probe) /= LO(probe))
                expected = (1.-fraction)*values(probe,LO(probe)) + fraction*values(probe,HI(probe))
                call assert_real(expected, actual(MID+probe,MID,MID), 1.e-5, 'half retains the local filter response')
            enddo
        end subroutine check_half
    end subroutine test_soft_cutoffs

    ! an offered ML pair joins the bank only at or beyond the finest rung; in the composed pair the auxiliary
    ! label holds the auxiliary member's voxels and the rungs keep their own filter
    subroutine test_aux_member()
        real,    parameter   :: AUX_RES(2) = [4., 10.]
        real,    allocatable :: composed(:,:,:), aux_map(:,:,:)
        logical, allocatable :: l_aux(:,:,:)
        type(image) :: even, odd, aux_even(1), aux_odd(1), even_nu, odd_nu
        integer     :: i
        write(logfhandle,'(A)') '-- test_aux_member'
        call make_pair(.true., even, odd)
        ! both halves of the offered pair are the common average, which makes it competitive
        call aux_even(1)%copy(even)
        call aux_even(1)%add(odd)
        call aux_even(1)%mul(0.5)
        call aux_odd(1)%copy(aux_even(1))
        aux_map = aux_even(1)%get_rmat()
        call set_nu_filter_report(.false.)
        do i = 1, size(AUX_RES)
            call setup_nu_dmats(even, odd, MSKDIAM, AUX_RES(i:i), aux_even, aux_odd)
            call assert_true((nu_aux_replacement_label > 0) .eqv. (i == 1), 'the pair joins only at or beyond the finest rung')
            call optimize_nu_cutoff_finds()
            if( nu_aux_replacement_label > 0 )then
                l_aux = int(filtmap) == nu_aux_replacement_label
                call assert_true(any(l_aux), 'the auxiliary member holds voxels on this fixture')
                call nu_filter_vols(even_nu, odd_nu, even, odd)
                composed = even_nu%get_rmat()
                call assert_int(0, count(l_aux .and. composed /= aux_map), 'the auxiliary label is the auxiliary member''s voxels')
                call assert_true(any(.not. l_aux .and. composed /= aux_map), 'the rungs keep their own filter')
                call even_nu%kill
                call odd_nu%kill
            endif
            call cleanup_nu_filter()
        enddo
        call set_nu_filter_report(.true.)
        call even%kill
        call odd%kill
        call aux_even(1)%kill
        call aux_odd(1)%kill
    end subroutine test_aux_member

    ! the composition from the candidates setup_nu_dmats kept is the composition that filters the halves again, word
    ! for word: hard labels, and soft cutoffs beside the auxiliary member; by a team of up to four and by one thread
    subroutine test_composition_kept()
        integer, parameter :: MID = BOX/2
        type(nu_filtered_halves) :: kept
        type(image)              :: even, odd, aux_e(1), aux_o(1), envelope, ref_e, ref_o, kept_e, kept_o
        real(kind=c_float), pointer :: w(:,:,:)
        integer :: icase, iteam, nthr_prev, nthr_test
        logical :: l_same, l_soft(2)
        write(logfhandle,'(A)') '-- test_composition_kept'
        nthr_prev = 1
        nthr_test = 1
        !$ nthr_prev = omp_get_max_threads()
        !$ nthr_test = min(4,omp_get_num_procs())
        call set_nu_filter_report(.false.)
        l_same = .true.
        do icase = 1, 2
            call make_pair(.true., even, odd)
            if( icase == 1 )then
                call setup_nu_dmats(even, odd, MSKDIAM, [real ::], filtered=kept)
                call optimize_nu_cutoff_finds()
            else
                call aux_e(1)%copy(even)
                call aux_o(1)%copy(odd)
                call aux_e(1)%mul(0.75)
                call aux_o(1)%mul(0.5)
                call setup_nu_dmats(even, odd, MSKDIAM, [4.], aux_e, aux_o, filtered=kept)
                call optimize_nu_cutoff_finds()
                where( nu_lmask ) filtmap = int(size(cutoff_finds), kind=NU_LABEL_KIND)
                call envelope%new([BOX,BOX,BOX], SMPD)
                call envelope%get_rmat_ptr(w)
                w = 0.
                w(MID+1:MID+5,MID,MID) = [0., 0.0625, 0.5, 0.9375, 1.]
                call assert_int(size(cutoff_finds), nu_aux_replacement_label, 'the kept-composition fixture admits the ML member')
                call taper_nu_cutoffs(envelope)
                call envelope%kill
                call aux_e(1)%kill
                call aux_o(1)%kill
            endif
            l_soft(icase) = allocated(soft_labels)
            call nu_filter_vols(ref_e, ref_o, even, odd)
            do iteam = 1, 2
                !$ call omp_set_num_threads(merge(nthr_test, 1, iteam == 1))
                call nu_filter_vols(kept_e, kept_o, even, odd, kept)
                !$ call omp_set_num_threads(nthr_prev)
                if( .not. same_words(ref_e, kept_e) ) l_same = .false.
                if( .not. same_words(ref_o, kept_o) ) l_same = .false.
                call kept_e%kill
                call kept_o%kill
            enddo
            call kept%kill
            call cleanup_nu_filter()
            call even%kill
            call odd%kill
            call ref_e%kill
            call ref_o%kill
        enddo
        call set_nu_filter_report(.true.)
        call assert_true((.not. l_soft(1)) .and. l_soft(2), 'the kept candidates are composed by hard and by soft labels')
        call assert_true(l_same, 'composition from the kept candidates = composition filtering again, word for word')
    contains
        logical function same_words( a, b )
            type(image), intent(in) :: a, b
            real, allocatable :: ra(:,:,:), rb(:,:,:)
            ra = a%get_rmat()
            rb = b%get_rmat()
            same_words = all(shape(ra) == shape(rb))
            if( same_words ) same_words = all(transfer(ra, [0]) == transfer(rb, [0]))
        end function same_words
    end subroutine test_composition_kept

end submodule simple_nu_filter_tester
