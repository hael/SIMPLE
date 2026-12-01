!@descr: the states' unbiased cross-half difference distances from their even/odd maps, inside a density envelope
module simple_state_tree
use simple_defs,          only: dp, logfhandle, PI
use simple_error,         only: simple_exception
use simple_string,        only: string
use simple_string_utils,  only: int2str, fmt_dec
use simple_imghead,       only: find_ldim_nptcls
use simple_image,         only: image
use simple_variance_mask, only: smoothed, dist_vox
implicit none

public :: state_d2
private
#include "simple_local_flags.inc"

real, parameter :: ENV_LP = 15., ENV_FRAC = 0.1, ENV_SIGMA = 2., ENV_GROW = 4.

contains

    !> D(a,b) = (G_aa + G_bb - G_ab - G_ba) / sqrt(G_aa G_bb), G_ab = even(a).odd(b) in the hp-lp band inside the mean's envelope
    function state_d2( evens, odds, counts, smpd, hp, lp ) result( dmat )
        class(string), intent(in) :: evens(:), odds(:)
        real(dp),      intent(in) :: counts(:)
        real,          intent(in) :: smpd, hp, lp
        real(dp),     allocatable :: dmat(:,:)
        type(image)           :: vol
        real(dp), allocatable :: avg(:,:,:), wgt(:), gram(:,:)
        real,     allocatable :: msk(:,:,:), sm(:,:,:)
        complex,  allocatable :: ev(:,:), od(:,:)
        integer,  allocatable :: phys(:,:)
        real(dp) :: res, s2, acc
        integer  :: ldim(3), ifoo, n, box, i, j, a, b, h, k, l, nb, ipass, lims(3,2)
        n = size(evens)
        if( n < 2 ) THROW_HARD('the state distances need at least two states')
        if( size(odds) /= n .or. size(counts) /= n ) THROW_HARD('inconsistent state map lists')
        call find_ldim_nptcls(evens(1), ldim, ifoo)
        box = ldim(1)
        call vol%new(ldim, smpd)
        allocate(avg(box,box,box), source=0._dp)
        do i = 1, n
            call add_map(evens(i), 0.5_dp*counts(i))
            call add_map(odds(i),  0.5_dp*counts(i))
        end do
        avg = avg / sum(counts)
        ! the legacy envelope filter exp(-2 ENV_LP^2 |h|^2 (smpd/box)^2) as a bpgau3D FWHM
        sm  = smoothed(real(avg), box, smpd, ENV_LP * 2.35482 / PI * smpd**2)
        msk = merge(1., 0., dist_vox(sm > ENV_FRAC * maxval(sm), box, smpd) <= ENV_GROW)
        msk = min(max(smoothed(msk, box, smpd, 2.35482 * ENV_SIGMA * smpd), 0.), 1.)
        deallocate(avg, sm)
        lims = vol%loop_lims(2)
        do ipass = 1, 2
            nb = 0
            do l = lims(3,1), lims(3,2)
                do k = lims(2,1), lims(2,2)
                    do h = lims(1,1), lims(1,2)
                        s2 = real(h*h + k*k + l*l, dp)
                        if( s2 < 0.5_dp ) cycle
                        res = real(box,dp) * real(smpd,dp) / sqrt(s2)
                        if( res > real(hp,dp) .or. res < real(lp,dp) ) cycle
                        nb = nb + 1
                        if( ipass == 1 ) cycle
                        phys(:,nb) = vol%comp_addr_phys(h,k,l)
                        wgt(nb)    = merge(1._dp, 2._dp, h == 0 .or. h == box/2)
                    end do
                end do
            end do
            if( ipass == 1 ) allocate(phys(3,nb), wgt(nb))
        end do
        write(logfhandle,'(A)') '>>> '//int2str(n)//' states, envelope volume fraction '//&
            &fmt_dec(real(sum(real(msk,dp))/real(box,dp)**3), 3)//'; '//int2str(nb)//' band coefficients'
        allocate(ev(nb,n), od(nb,n))
        do i = 1, n
            call masked_coefs(evens(i), ev(:,i))
            call masked_coefs(odds(i),  od(:,i))
        end do
        call vol%kill
        allocate(gram(n,n), source=0._dp)
        !$omp parallel do collapse(2) default(shared) private(a,b,j,acc) schedule(static) proc_bind(close)
        do b = 1, n
            do a = 1, n
                acc = 0._dp
                do j = 1, nb
                    acc = acc + wgt(j) * (real(real(ev(j,a)),dp) * real(real(od(j,b)),dp) + &
                        &real(aimag(ev(j,a)),dp) * real(aimag(od(j,b)),dp))
                end do
                gram(a,b) = acc
            end do
        end do
        !$omp end parallel do
        allocate(dmat(n,n), source=0._dp)
        do b = 1, n
            do a = 1, n
                if( a /= b ) dmat(a,b) = (gram(a,a) + gram(b,b) - gram(a,b) - gram(b,a)) / &
                    &sqrt(max(gram(a,a), 1.e-30_dp) * max(gram(b,b), 1.e-30_dp))
            end do
        end do
        deallocate(ev, od, phys, wgt, msk, gram)

    contains

        subroutine add_map( fname, w )
            class(string), intent(in) :: fname
            real(dp),      intent(in) :: w
            real, pointer :: rmat(:,:,:)
            call vol%set_ft(.false.)
            call vol%read(fname)
            call vol%get_rmat_ptr(rmat)
            avg = avg + w * real(rmat, dp)
        end subroutine add_map

        subroutine masked_coefs( fname, coefs )
            class(string), intent(in)  :: fname
            complex,       intent(out) :: coefs(:)
            complex, allocatable :: cmat(:,:,:)
            real, pointer :: rmat(:,:,:)
            integer :: jj
            call vol%set_ft(.false.)
            call vol%read(fname)
            call vol%get_rmat_ptr(rmat)
            rmat = rmat * msk
            call vol%fft
            cmat = vol%get_cmat()
            do jj = 1, size(coefs)
                coefs(jj) = cmat(phys(1,jj),phys(2,jj),phys(3,jj))
            end do
        end subroutine masked_coefs

    end function state_d2

end module simple_state_tree
