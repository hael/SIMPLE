!@descr: PCG test fixtures: the relative differences of two open raw accumulators, and synthetic PCG systems (phantom, view sets with CTF, noisy planes)
module simple_test_rec_fixture
use simple_core_module_api,   only: dp
use simple_error,             only: simple_exception
use simple_reconstructor, only: reconstructor
use simple_oris,              only: oris
implicit none
private
public :: compare_raw, rec_bench_phantom, rec_bench_views, rec_bench_planes
#include "simple_local_flags.inc"

! the synthetic systems: Gaussian atoms of strong Nyquist content on a jittered grid (as the sparse-sampling
! tester's atoms), and five CTF groups at 300 kV
real,     parameter :: ATOM_SIGMA   = 0.55   !< px
real,     parameter :: ATOM_SPACING = 2.6    !< px, the grid the atoms are jittered about
real,     parameter :: ATOM_JITTER  = 0.3    !< px, the largest jitter per coordinate
real,     parameter :: ATOM_RADFRAC = 0.3    !< atoms lie within this fraction of the box from the centre
integer,  parameter :: ATOM_REACH   = 2      !< voxels about an atom's nearest voxel it is rendered on (3.6 sigma)
integer,  parameter :: NCTF         = 5
real,     parameter :: CTF_KV       = 300., CTF_CS = 2.7, CTF_FRACA = 0.1
real,     parameter :: DFX_VALS(NCTF)    = [1.0, 1.5, 2.0, 2.5, 3.0]
real,     parameter :: ASTIG_VALS(NCTF)  = [0.10, 0.15, 0.20, 0.12, 0.18]
real,     parameter :: ANGAST_VALS(NCTF) = [0., 20., 40., 60., 80.]
real(dp), parameter :: RECURRENCE_G = 1.2207440846057595_dp  !< the root of x**4 = x + 1: a 3-D additive recurrence

contains

    !> relative L2 differences of two open raw accumulators over the rows the fold reads (h >= 0 and the
    !! wrapped Nyquist mate at the lower h bound), the rows a persisted accumulator carries
    subroutine compare_raw( op, other, b_relerr, d_relerr )
        class(reconstructor), intent(in)  :: op, other
        real,                 intent(out) :: b_relerr, d_relerr
        complex,              allocatable :: b(:,:,:), b_other(:,:,:)
        real,                 allocatable :: d(:,:,:), d_other(:,:,:)
        real(dp) :: bnum, bden, dnum, dden
        integer  :: hlo
        call op%get_raw_accum(b, d)
        call other%get_raw_accum(b_other, d_other)
        if( any(lbound(b) /= lbound(b_other)) .or. any(ubound(b) /= ubound(b_other)) )then
            THROW_HARD('raw PCG comparison geometry mismatch')
        endif
        hlo  = lbound(b,1)
        bnum = sum(abs(cmplx(b(hlo,:,:) - b_other(hlo,:,:), kind=dp))**2) + &
              &sum(abs(cmplx(b(0:,:,:)  - b_other(0:,:,:),  kind=dp))**2)
        bden = sum(abs(cmplx(b_other(hlo,:,:), kind=dp))**2) + sum(abs(cmplx(b_other(0:,:,:), kind=dp))**2)
        dnum = sum(real(d(hlo,:,:) - d_other(hlo,:,:), dp)**2) + sum(real(d(0:,:,:) - d_other(0:,:,:), dp)**2)
        dden = sum(real(d_other(hlo,:,:), dp)**2) + sum(real(d_other(0:,:,:), dp)**2)
        b_relerr = real(sqrt(bnum / max(1.0_dp, bden)))
        d_relerr = real(sqrt(dnum / max(1.0_dp, dden)))
    end subroutine compare_raw

    !> a deterministic phantom, origin at voxel box/2+1: 'blobs', two Gaussian blobs (scaled with the box from
    !! 2.5 and 2.0 px at box 32), or 'atoms', Gaussian atoms on a jittered grid within ATOM_RADFRAC of the box
    subroutine rec_bench_phantom( kind, box, vol )
        character(len=*), intent(in)               :: kind
        integer,          intent(in)               :: box
        real,             allocatable, intent(out) :: vol(:,:,:)
        real(dp) :: a(3), u(3)
        real     :: c, s, radius, p(3), x(3)
        integer  :: i, j, k, n, m, ic(3), lo(3), hi(3)
        allocate(vol(box,box,box), source=0.)
        c = real(box/2 + 1)
        s = real(box) / 32.
        select case( kind )
            case( 'blobs' )
                do k = 1, box
                    do j = 1, box
                        do i = 1, box
                            x = [real(i), real(j), real(k)] - c
                            vol(i,j,k) =      exp(-sum((x - s*[-4.,-2., 1.])**2) / (2. * (2.5*s)**2)) + &
                                &        0.7 * exp(-sum((x - s*[ 4., 3.,-2.])**2) / (2. * (2.0*s)**2))
                        end do
                    end do
                end do
            case( 'atoms' )
                radius = ATOM_RADFRAC * real(box)
                n      = floor(radius / ATOM_SPACING)
                a      = [1._dp/RECURRENCE_G, 1._dp/RECURRENCE_G**2, 1._dp/RECURRENCE_G**3]
                m      = 0
                do k = -n, n
                    do j = -n, n
                        do i = -n, n
                            m = m + 1
                            u = modulo(0.5_dp + real(m,dp)*a, 1._dp)
                            p = ATOM_SPACING * [real(i), real(j), real(k)] + real((2._dp*u - 1._dp) * real(ATOM_JITTER,dp))
                            if( norm2(p) > radius ) cycle
                            ic = nint(c + p)
                            lo = max(1,   ic - ATOM_REACH)
                            hi = min(box, ic + ATOM_REACH)
                            call add_atom(p)
                        end do
                    end do
                end do
            case default
                THROW_HARD('unknown phantom; rec_bench_phantom')
        end select

    contains

        subroutine add_atom( pos )
            real, intent(in) :: pos(3)
            integer :: ii, jj, kk
            do kk = lo(3), hi(3)
                do jj = lo(2), hi(2)
                    do ii = lo(1), hi(1)
                        x = [real(ii), real(jj), real(kk)] - c
                        vol(ii,jj,kk) = vol(ii,jj,kk) + exp(-sum((x - pos)**2) / (2. * ATOM_SIGMA**2))
                    end do
                end do
            end do
        end subroutine add_atom

    end subroutine rec_bench_phantom

    !> five CTF groups, no shifts: 'control', 4 box normals on a golden-angle hemisphere spiral; 'dense', 'cone'
    !! (20 degrees), 'tilt' (-65 to +64 degrees), the sparse-sampling tester's 400, 200, 34 views at box 32 scaled
    !! with the box. ihalf 1 or 2 keeps the odd or even members, 0 all
    subroutine rec_bench_views( kind, box, smpd, ihalf, os )
        use simple_ori,       only: ori
        use simple_type_defs, only: ctfparams
        character(len=*), intent(in)    :: kind
        integer,          intent(in)    :: box, ihalf
        real,             intent(in)    :: smpd
        class(oris),      intent(inout) :: os
        type(oris)      :: allviews
        type(ori)       :: e
        type(ctfparams) :: ctfparms
        real            :: scale, z
        integer         :: i, n, nkeep, g
        scale = real(box) / 32.
        select case( kind )
            case( 'control' )
                n = 4 * box
                call allviews%new(n, .false.)
                do i = 1, n
                    z = 1. - (real(i) - 0.5) / real(n)
                    call allviews%set_euler(i, [modulo(real(i-1) * 137.50776, 360.), acos(z) * 180. / acos(-1.), 0.])
                end do
            case( 'dense' )
                n = nint(400. * scale)
                call allviews%new(n, .false.)
                call allviews%spiral()
            case( 'cone' )
                n = nint(200. * scale)
                call allviews%new(n, .false.)
                do i = 1, n
                    call allviews%set_euler(i, [modulo(real(i-1) * 137.508, 360.), 20. * sqrt((real(i) - 0.5) / real(n)), &
                        &modulo(real(i-1) * 29., 360.)])
                end do
            case( 'tilt' )
                n = nint(34. * scale)
                call allviews%new(n, .false.)
                do i = 1, n
                    call allviews%set_euler(i, [0., -65. + real(i-1) * 129. / real(n-1), 0.])
                end do
            case default
                THROW_HARD('unknown view set; rec_bench_views')
        end select
        if( ihalf < 0 .or. ihalf > 2 ) THROW_HARD('ihalf is 0, 1 or 2; rec_bench_views')
        nkeep = n
        if( ihalf > 0 ) nkeep = (n + 2 - ihalf) / 2
        call os%new(nkeep, .false.)
        call e%new(.false.)
        ctfparms%smpd    = smpd
        ctfparms%kv      = CTF_KV
        ctfparms%cs      = CTF_CS
        ctfparms%fraca   = CTF_FRACA
        ctfparms%phshift = 0.
        nkeep = 0
        do i = 1, n
            if( ihalf > 0 )then
                if( mod(i, 2) /= mod(ihalf, 2) ) cycle
            endif
            nkeep = nkeep + 1
            call e%set_euler(allviews%get_euler(i))
            g = mod(nkeep - 1, NCTF) + 1
            ctfparms%dfx    = DFX_VALS(g)
            ctfparms%dfy    = DFX_VALS(g) + ASTIG_VALS(g)
            ctfparms%angast = ANGAST_VALS(g)
            call e%set_ctfvars(ctfparms)
            call e%set_shift([0., 0.])
            call os%set_ori(nkeep, e)
        end do
        call e%kill
        call allviews%kill
    end subroutine rec_bench_views

    !> the planes of vol under op's own forward model, its KB envelope divided out so that the deapodized
    !! solve targets vol: the gather of the padded transform times each view's transfer (CTF and shift), plus
    !! complex Gaussian noise at the signal-to-noise power ratio snr over the plane disk (none for snr <= 0)
    subroutine rec_bench_planes( op, vol, os, snr, planes )
        use simple_ori,               only: ori
        use simple_image,             only: image
        use simple_rnd,               only: gasdev
        use simple_cartesian_fourier, only: center_embed_real3d
        use simple_gridding,          only: kb_stencil_centered_crop_inv_envelope_1d
        class(reconstructor), intent(inout)            :: op
        real,                 intent(in)               :: vol(:,:,:)
        class(oris),          intent(inout)            :: os
        real,                 intent(in)               :: snr
        complex,              allocatable, intent(out) :: planes(:,:,:)
        type(image) :: padded
        type(ori)   :: e
        complex, allocatable :: cmat(:,:,:)
        real,    allocatable :: inv1d(:), xdiv(:,:,:)
        real(dp) :: power
        real     :: sdev, nre, nim
        integer  :: lims2(2,2), box, i, j, k, h, n, ndisk
        box   = size(vol,1)
        lims2 = op%get_lims2()
        n     = os%get_noris()
        call kb_stencil_centered_crop_inv_envelope_1d(op%kbwin, op%boxpd, box, inv1d)
        allocate(xdiv(box,box,box))
        do k = 1, box
            do j = 1, box
                do i = 1, box
                    xdiv(i,j,k) = vol(i,j,k) * inv1d(i) * inv1d(j) * inv1d(k)
                end do
            end do
        end do
        call padded%new([op%boxpd,op%boxpd,op%boxpd], op%smpd)
        call padded%set_rmat(center_embed_real3d(xdiv, op%boxpd), .false.)
        call padded%fft()
        cmat = padded%get_cmat()
        call padded%kill
        deallocate(xdiv)
        allocate(planes(lims2(1,1):lims2(1,2),lims2(2,1):lims2(2,2),n))
        call e%new(.false.)
        do i = 1, n
            call os%get_ori(i, e)
            call op%gather_plane(cmat, e%get_mat(), 0., planes(:,:,i))
            planes(:,:,i) = planes(:,:,i) * op%build_transfer(e%get_ctfvars(), e%get_2Dshift())
        end do
        call e%kill
        deallocate(cmat)
        if( snr <= 0. ) return
        power = 0._dp
        ndisk = 0
        do i = 1, n
            do k = lims2(2,1), lims2(2,2)
                do h = lims2(1,1), lims2(1,2)
                    if( h*h + k*k > op%sqlp ) cycle
                    power = power + real(abs(planes(h,k,i)),dp)**2
                    ndisk = ndisk + 1
                end do
            end do
        end do
        sdev = real(sqrt(power / real(max(1,ndisk),dp) / (2._dp * real(snr,dp))))
        ! the noise of a real image: each Friedel pair draws once, its mate takes the conjugate, the origin is real
        do i = 1, n
            do k = lims2(2,1), lims2(2,2)
                do h = lims2(1,1), lims2(1,2)
                    if( h*h + k*k > op%sqlp ) cycle
                    if( h < 0 .or. (h == 0 .and. k < 0) ) cycle
                    nre = gasdev(0., sdev)
                    nim = gasdev(0., sdev)
                    if( h == 0 .and. k == 0 ) nim = 0.
                    planes(h,k,i) = planes(h,k,i) + cmplx(nre, nim)
                    if( h == 0 .and. k == 0 ) cycle
                    if( -h < lims2(1,1) .or. -k < lims2(2,1) .or. -k > lims2(2,2) ) cycle
                    planes(-h,-k,i) = planes(-h,-k,i) + cmplx(nre, -nim)
                end do
            end do
        end do
    end subroutine rec_bench_planes

end module simple_test_rec_fixture
