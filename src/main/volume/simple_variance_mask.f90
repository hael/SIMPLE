!@descr: cross-half statistics of state half maps: population-weighted variance (the flex tree's soft masks)
module simple_variance_mask
use simple_core_module_api, only: dp, eigh, find_img_smpd, find_ldim_nptcls, hpsort, int2str, logfhandle, PI, ran3, string, &
    &simple_exception
use simple_image,           only: image
implicit none

public :: write_variance_mask, variance_mask_groups, half_variance
private
#include "simple_local_flags.inc"

integer, parameter :: VARMASK_NGROUPS = 10, VARMASK_PERBIN = 1300, VARMASK_NBIN_MIN = 20, VARMASK_KM_ITS = 40
real,    parameter :: VARMASK_FRAC    = 0.2, VARMASK_SUPPORT = 0.1, VARMASK_DIL = 3., VARMASK_FALL = 6., VARMASK_LP = 15., VARMASK_SIG = 1.5

contains

    subroutine write_variance_mask( evens, odds, w, mskdiam, support, fname )
        type(string),     intent(in) :: evens(:), odds(:), support
        real(dp),         intent(in) :: w(:)
        real,             intent(in) :: mskdiam
        character(len=*), intent(in) :: fname
        real,    allocatable :: vs(:,:,:), m(:,:,:), sw(:,:,:)
        logical, allocatable :: sph(:,:,:), sup(:,:,:), core(:,:,:)
        type(image) :: img
        integer     :: n
        real        :: smpd
        call half_variance(evens, odds, w, mskdiam, n, smpd, sph, sup, vs)
        ! a non-blank support (the tree's mskfile) bounds the variance before the core is cut, and the mask after
        if( .not. support%is_blank() )then
            sw = read_support(support, n, smpd)
            vs = vs * sw
        endif
        core = vs > VARMASK_FRAC * maxval(vs)
        if( .not. any(core) )then
            m = merge(1., 0., sph)
        else
            m    = dist_vox(core, n, smpd)
            core = m <= VARMASK_DIL
            m    = dist_vox(core, n, smpd)
            m    = exp(-m**2 / (2. * VARMASK_FALL**2))
            where( .not. sph ) m = 0.
        endif
        if( allocated(sw) )then
            m = m * sw
            write(logfhandle,'(A)') '>>> VARIANCE MASK '//fname//' bounded by the support '//support%to_char()
        endif
        call img%new([n,n,n], smpd)
        call img%set_rmat(m, .false.)
        call img%write(string(fname))
        call img%set_rmat(vs, .false.)
        call img%write(string(fname(1:len(fname)-4)//'_variance.mrc'))
        call img%kill
        write(logfhandle,'(A)') '>>> VARIANCE MASK '//fname//' from '//int2str(size(evens))//' state maps: '//&
            &int2str(count(m > 0.5))//' voxels above 0.5 ('//int2str(nint(100. * real(count(m > 0.5 .and. sup)) / &
            &real(max(1,count(sup)))))//' % of the molecule support)'
    end subroutine write_variance_mask

    function variance_mask_groups( z, dirs ) result( labels )
        real, intent(in) :: z(:,:), dirs(:,:)
        integer, allocatable :: labels(:)
        real,    allocatable :: zc(:,:), y(:), cen(:,:), bm(:,:), cov(:,:), vals(:), evec(:,:), acc(:,:)
        integer, allocatable :: lab(:), bins(:), nbin(:), inds(:), sel(:), cnt(:)
        real    :: ev(1)
        integer :: n, q, nb, it, j, b, k, nsel, r, t
        n  = size(z,1)
        q  = size(z,2)
        nb = max(VARMASK_NBIN_MIN, nint(real(n) / real(VARMASK_PERBIN)))
        sel = [(j, j=1,n)]
        do j = 1, nb
            r      = min(n, j + int(ran3() * real(n - j + 1)))
            t      = sel(j)
            sel(j) = sel(r)
            sel(r) = t
        end do
        cen = dirs(:, sel(1:nb))
        allocate(lab(n), cnt(nb), acc(3,nb))
        do it = 1, VARMASK_KM_ITS + 1
            do j = 1, n
                lab(j) = maxloc(matmul(dirs(:,j), cen), dim=1)
            end do
            if( it > VARMASK_KM_ITS ) exit
            acc = 0.
            cnt = 0
            do j = 1, n
                acc(:,lab(j)) = acc(:,lab(j)) + dirs(:,j)
                cnt(lab(j))   = cnt(lab(j)) + 1
            end do
            do b = 1, nb
                if( cnt(b) > 0 )then
                    cen(:,b) = acc(:,b) / max(norm2(acc(:,b)), 1.e-12)
                else
                    cen(:,b) = dirs(:, min(n, 1 + int(ran3() * real(n))))
                endif
            end do
        end do
        allocate(bins(n), source=0)
        nsel = 0
        do b = 1, nb
            if( count(lab == b) == 0 ) cycle
            nsel = nsel + 1
            where( lab == b ) bins = nsel
        end do
        nb   = nsel
        nbin = [(count(bins == b), b=1,nb)]
        allocate(bm(nb,q), source=0.)
        do j = 1, n
            bm(bins(j),:) = bm(bins(j),:) + z(j,:)
        end do
        do b = 1, nb
            bm(b,:) = bm(b,:) / real(nbin(b))
        end do
        allocate(zc(n,q))
        do j = 1, n
            zc(j,:) = z(j,:) - bm(bins(j),:)
        end do
        do k = 1, q
            zc(:,k) = zc(:,k) - sum(zc(:,k)) / real(n)
        end do
        cov = matmul(transpose(zc), zc) / real(max(n - 1, 1))
        allocate(evec(q,1))
        call eigh(q, cov, 1, ev, evec)
        y = matmul(zc, evec(:,1))
        allocate(labels(n), source=0)
        do b = 1, nb
            sel  = pack([(j, j=1,n)], bins == b)
            vals = y(sel)
            inds = [(j, j=1,size(sel))]
            call hpsort(vals, inds)
            do r = 1, size(sel)
                labels(sel(inds(r))) = min((r - 1) * VARMASK_NGROUPS / size(sel), VARMASK_NGROUPS - 1) + 1
            end do
        end do
        write(logfhandle,'(A)') '>>> VARIANCE MASK groups: '//int2str(n)//' particles, '//int2str(nb)//' direction bins, '//&
            &int2str(q)//'-dim latent'
    end function variance_mask_groups

    subroutine half_variance( evens, odds, w, mskdiam, n, smpd, sph, sup, vs )
        type(string),         intent(in)  :: evens(:), odds(:)
        real(dp),             intent(in)  :: w(:)
        real,                 intent(in)  :: mskdiam
        integer,              intent(out) :: n
        real,                 intent(out) :: smpd
        logical, allocatable, intent(out) :: sph(:,:,:), sup(:,:,:)
        real,    allocatable, intent(out) :: vs(:,:,:)
        real,     allocatable :: e(:,:,:,:), o(:,:,:,:), em(:,:,:), om(:,:,:), v(:,:,:)
        real(dp), allocatable :: wn(:)
        integer :: ldim(3), nm, j, ifoo
        real    :: sc, fwhm
        call find_ldim_nptcls(evens(1), ldim, ifoo)
        n    = ldim(1)
        nm   = size(evens)
        smpd = find_img_smpd(evens(1))
        wn   = w / sum(w)
        fwhm = VARMASK_LP * 2. * log(2.) / PI
        allocate(e(n,n,n,nm), o(n,n,n,nm))
        do j = 1, nm
            e(:,:,:,j) = read_smoothed(evens(j), n, smpd, fwhm)
            o(:,:,:,j) = read_smoothed(odds(j),  n, smpd, fwhm)
        end do
        sph = sphere(n, mskdiam / 2. / smpd)
        em  = wsum(e)
        om  = wsum(o)
        sup = (0.5 * (em + om) > VARMASK_SUPPORT * maxval(0.5 * (em + om), mask=sph)) .and. sph
        do j = 1, nm
            sc = sum(e(:,:,:,j) * em, mask=sup) / max(sum(e(:,:,:,j)**2, mask=sup), 1.e-30)
            e(:,:,:,j) = e(:,:,:,j) * sc
            sc = sum(o(:,:,:,j) * om, mask=sup) / max(sum(o(:,:,:,j)**2, mask=sup), 1.e-30)
            o(:,:,:,j) = o(:,:,:,j) * sc
        end do
        em = wsum(e)
        om = wsum(o)
        allocate(v(n,n,n), source=0.)
        do j = 1, nm
            v = v + real(wn(j)) * (e(:,:,:,j) - em) * (o(:,:,:,j) - om)
        end do
        vs = smoothed(v, n, smpd, 2.35482 * VARMASK_SIG * smpd)
        where( .not. sph ) vs = 0.

    contains

        function wsum( x ) result( s )
            real, intent(in) :: x(:,:,:,:)
            real, allocatable :: s(:,:,:)
            integer :: jj
            allocate(s(n,n,n), source=0.)
            do jj = 1, nm
                s = s + real(wn(jj)) * x(:,:,:,jj)
            end do
        end function wsum

    end subroutine half_variance

    function read_smoothed( fname, n, smpd, fwhm ) result( x )
        type(string), intent(in) :: fname
        integer,      intent(in) :: n
        real,         intent(in) :: smpd, fwhm
        real, allocatable :: x(:,:,:)
        type(image) :: vol
        call vol%new([n,n,n], smpd)
        call vol%read(fname)
        call vol%fft
        call vol%bpgau3D(0., fwhm)
        call vol%ifft
        x = vol%get_rmat()
        call vol%kill
    end function read_smoothed

    function smoothed( x, n, smpd, fwhm ) result( y )
        real,    intent(in) :: x(:,:,:), smpd, fwhm
        integer, intent(in) :: n
        real, allocatable :: y(:,:,:)
        type(image) :: vol
        call vol%new([n,n,n], smpd)
        call vol%set_rmat(x, .false.)
        call vol%fft
        call vol%bpgau3D(0., fwhm)
        call vol%ifft
        y = vol%get_rmat()
        call vol%kill
    end function smoothed

    function dist_vox( mk, n, smpd ) result( d )
        logical, intent(in) :: mk(:,:,:)
        integer, intent(in) :: n
        real,    intent(in) :: smpd
        real, allocatable :: d(:,:,:)
        type(image) :: vol
        call vol%new([n,n,n], smpd)
        call vol%set_rmat(merge(0., 1., mk), .false.)
        call vol%distance_transform
        d = vol%get_rmat() / smpd
        call vol%kill
    end function dist_vox

    function read_support( fname, n, smpd ) result( x )
        type(string), intent(in) :: fname
        integer,      intent(in) :: n
        real,         intent(in) :: smpd
        real, allocatable :: x(:,:,:)
        type(image) :: vol
        integer     :: ldim(3), ifoo
        call find_ldim_nptcls(fname, ldim, ifoo)
        if( any(ldim /= n) ) THROW_HARD('the mskfile support is not on the box of the variance mask')
        call vol%new([n,n,n], smpd)
        call vol%read(fname)
        x = min(1., max(0., vol%get_rmat()))
        call vol%kill
    end function read_support

    function sphere( n, rad ) result( sph )
        integer, intent(in) :: n
        real,    intent(in) :: rad
        logical, allocatable :: sph(:,:,:)
        integer :: i, j, k, c
        c = n / 2 + 1
        allocate(sph(n,n,n))
        do k = 1, n
            do j = 1, n
                do i = 1, n
                    sph(i,j,k) = real((i-c)**2 + (j-c)**2 + (k-c)**2) <= rad**2
                end do
            end do
        end do
    end function sphere

end module simple_variance_mask
