!@descr: site discovery: local regions of a node's cross-half state variance (weighted SVD factor split, soft site masks, symmetry-mate and overlap dedup)
module simple_site_discover
!$ use omp_lib
use simple_defs,          only: dp, PI
use simple_error,         only: simple_exception
use simple_string,        only: string
use simple_string_utils,  only: int2str, int2str_pad
use simple_fileio,        only: fopen, fclose, fileiochk
use simple_linalg,        only: jacobi
use simple_srch_sort_loc, only: hpsort
use simple_image,         only: image
use simple_variance_mask, only: half_variance
use simple_stat,          only: pearsn_serial_8, fisher_z
implicit none

public :: discover_sites
private
#include "simple_local_flags.inc"

integer,  parameter :: DMINVOX = 200
real,     parameter :: DMINSHARE = 0.05, DFACT_SHARE = 0.2, DFACT_Z = 3., DDICE = 0.9, DMAXMOL = 0.3, DMATE = 0.99
real,     parameter :: MLP = 15., MFRAC = 0.2, MDIL = 3., MFALL = 6.

contains

    subroutine discover_sites( evens, odds, counts, mskdiam, outdir, nsite, pgrp )
        type(string),     intent(in)  :: evens(:), odds(:)
        real(dp),         intent(in)  :: counts(:)
        real,             intent(in)  :: mskdiam
        character(len=*), intent(in)  :: outdir
        integer,          intent(out) :: nsite
        character(len=*), optional, intent(in) :: pgrp
        type :: dcand
            real,    allocatable :: m(:,:,:)
            integer, allocatable :: on(:)
            real    :: r = 0., share = 0., mol = 0.
            integer :: comp = 0, fac = 0, vox = 0
        end type dcand
        type :: dreg
            integer, allocatable :: v(:)
            real    :: cut = 0.
            integer :: comp = 0
            logical :: top = .true.
        end type dreg
        type(dcand), allocatable :: cands(:), tmp(:)
        type(dreg),  allocatable :: regs(:), rtmp(:)
        type(image)              :: img
        real,     allocatable :: vs(:,:,:), de(:,:,:,:), dv(:,:,:,:), pe(:,:), po(:,:), um(:,:), ue(:), uo(:), key(:), shv(:)
        logical,  allocatable :: sph(:,:,:), sup(:,:,:), core(:,:,:), cm(:,:,:), b(:,:,:), keep(:)
        integer,  allocatable :: lab(:,:,:), lb(:,:,:), asg(:), vidx(:,:), ord(:), rep(:), memb(:), psz(:), ordf(:)
        real(dp), allocatable :: wn(:), g(:,:), u(:,:), lam(:)
        real,     allocatable :: rots(:,:,:)
        real    :: smpd, tot, cut2, dm, neff, rr, zz
        integer :: n, nk, nl, ic, nv, iv, it, j, i, k, x, y, z, nb, funit, ios, ir, nc0, np2, nsup, f, nrot
        logical :: l_sib, l_fac
        wn  = counts / sum(counts)
        nk  = size(evens)
        call half_variance(evens, odds, counts, mskdiam, n, smpd, sph, sup, vs, de, dv)
        nsup = count(sup)
        core = vs > MFRAC * maxval(vs)
        call label6(core, lab, nl)
        tot  = sum(vs, mask=core)
        allocate(cands(0), regs(0))
        call push_labels(lab, nl, MFRAC * maxval(vs))
        ir  = 0
        np2 = nl
        do while( ir < size(regs) )
            ir = ir + 1
            if( size(regs(ir)%v) < DMINVOX ) cycle
            if( allocated(cm) ) deallocate(cm)
            allocate(cm(n,n,n), source=.false.)
            call set_voxels(cm, regs(ir)%v)
            if( regs(ir)%top .and. sum(vs, mask=cm) / tot < DMINSHARE ) cycle
            ic    = regs(ir)%comp
            nc0   = size(cands)
            l_fac = .false.
            if( count(cm) >= 2 * DMINVOX )then
                nv = count(cm)
                allocate(pe(nv,nk), po(nv,nk), vidx(3,nv))
                iv = 0
                do z = 1, n
                    do y = 1, n
                        do x = 1, n
                            if( .not. cm(x,y,z) ) cycle
                            iv = iv + 1
                            vidx(:,iv) = [x, y, z]
                            pe(iv,:)   = real(sqrt(wn)) * de(x,y,z,:)
                            po(iv,:)   = real(sqrt(wn)) * dv(x,y,z,:)
                        end do
                    end do
                end do
                ! weighted SVD of the even half's voxel-by-state deviations through their K x K Gram matrix; a factor is kept when the
                ! odd half projected on its state direction reproduces its map (Fisher z over the 15 A voxel count) and it holds DFACT_SHARE
                allocate(g(nk,nk), u(nk,nk), lam(nk), key(nk), ordf(nk), shv(nk), keep(nk), um(nv,nk))
                g = matmul(transpose(real(pe,dp)), real(pe,dp))
                call jacobi(g, nk, nk, lam, u, nrot)
                lam  = max(lam, 0._dp)
                key  = real(-lam)
                ordf = [(f, f=1,nk)]
                call hpsort(key, ordf)
                neff  = real(nv) * 4. / 3. * real(PI) * (smpd / MLP)**3 / 2.
                keep  = .false.
                do j = 1, nk
                    f       = ordf(j)
                    shv(f)  = real(lam(f) / max(sum(lam), 1.e-300_dp))
                    ue      = matmul(pe, real(u(:,f)))
                    uo      = matmul(po, real(u(:,f)))
                    um(:,f) = 0.5 * (ue + uo)
                    rr      = pearsn_serial_8(nv, real(ue,dp), real(uo,dp))
                    zz      = fisher_z(rr, neff)
                    keep(f) = zz >= DFACT_Z .and. shv(f) >= DFACT_SHARE
                end do
                if( count(keep) >= 2 )then
                    allocate(asg(nv), source=0)
                    do iv = 1, nv
                        asg(iv) = maxloc(merge(abs(um(iv,:)), -1., keep), dim=1)
                    end do
                    j = 0
                    do it = 1, nk
                        f = ordf(it)
                        if( .not. keep(f) ) cycle
                        j = j + 1
                        allocate(b(n,n,n), source=.false.)
                        do iv = 1, nv
                            if( asg(iv) == f ) b(vidx(1,iv),vidx(2,iv),vidx(3,iv)) = .true.
                        end do
                        call label6(b, lb, nb)
                        psz = piece_sizes(lb, nb)
                        do z = 1, n
                            do y = 1, n
                                do x = 1, n
                                    if( lb(x,y,z) > 0 ) b(x,y,z) = psz(lb(x,y,z)) >= max(20, DMINVOX / 4)
                                end do
                            end do
                        end do
                        if( any(b) ) call add(b, ic, j)
                        deallocate(b)
                    end do
                    l_fac = size(cands) > nc0
                    deallocate(asg)
                endif
                deallocate(pe, po, vidx, g, u, lam, key, ordf, shv, keep, um)
            endif
            if( .not. l_fac ) call add(cm, ic, 0)
            if( all([(cands(k)%mol <= DMAXMOL, k=nc0+1,size(cands))]) ) cycle
            ! a component whose candidates are not local is re-cut inside itself at its cut plus MFRAC of its excess, while that splits it
            cut2 = regs(ir)%cut + MFRAC * (maxval(vs, mask=cm) - regs(ir)%cut)
            call label6(cm .and. vs > cut2, lb, nb)
            psz = piece_sizes(lb, nb)
            if( count(psz >= DMINVOX) < 2 ) cycle
            do k = 1, nb
                if( psz(k) < DMINVOX ) cycle
                np2 = np2 + 1
                call push(lb == k, cut2, .false., np2)
            end do
        end do
        nsite = 0
        ord   = pack([(i, i=1,size(cands))], [(cands(i)%mol <= DMAXMOL, i=1,size(cands))])
        if( size(ord) == 0 ) return
        ! largest variance share first
        key = [(-cands(ord(i))%share, i=1,size(ord))]
        call hpsort(key, ord)
        allocate(rep(0))
        allocate(memb(size(cands)), source=0)
        rots = group_rotations(pgrp)
        do i = 1, size(ord)
            k = 0
            do j = 1, size(rep)
                dm = mate_dice(cands(ord(i))%m, cands(rep(j))%m, rots)
                if( dm >= DMATE )then
                    k = j
                    exit
                endif
                if( dice(ord(i), rep(j)) < DDICE ) cycle
                l_sib = .false.
                do it = 1, size(cands)
                    if( memb(it) /= j ) cycle
                    l_sib = l_sib .or. (cands(ord(i))%fac > 0 .and. cands(it)%fac > 0 .and. cands(it)%comp == cands(ord(i))%comp)
                end do
                if( l_sib ) cycle
                k = j
                exit
            end do
            if( k == 0 )then
                rep = [rep, ord(i)]
                k   = size(rep)
            endif
            memb(ord(i)) = k
        end do
        nsite = size(rep)
        call img%new([n,n,n], smpd)
        call fopen(funit, string(outdir//'/sites.txt'), status='replace', action='write', iostat=ios)
        call fileiochk('discover_sites: cannot write '//outdir//'/sites.txt', ios)
        write(funit,'(A)') '# site candidate repro voxels_above_0.5 molecule_share'
        do j = 1, nsite
            i = rep(j)
            call img%set_rmat(cands(i)%m, .false.)
            call img%write(string(outdir//'/site_'//int2str_pad(j, 2)//'.mrc'))
            write(funit,'(I0,1X,A,1X,F6.3,1X,I0,1X,F6.3)') j, ctag(i), cands(i)%r, cands(i)%vox, cands(i)%mol
        end do
        call fclose(funit)
        call img%kill

    contains

        subroutine push( m, cut, top, comp )
            logical, intent(in) :: m(:,:,:)
            real,    intent(in) :: cut
            logical, intent(in) :: top
            integer, intent(in) :: comp
            integer :: q
            allocate(rtmp(size(regs)+1))
            do q = 1, size(regs)
                call move_alloc(regs(q)%v, rtmp(q)%v)
                rtmp(q)%cut  = regs(q)%cut
                rtmp(q)%comp = regs(q)%comp
                rtmp(q)%top  = regs(q)%top
            end do
            call move_alloc(rtmp, regs)
            regs(size(regs))%v   = pack([(q, q=1,size(m))], reshape(m, [size(m)]))
            regs(size(regs))%cut = cut
            regs(size(regs))%top  = top
            regs(size(regs))%comp = comp
        end subroutine push

        ! the regions of every label of lab in one pass, each voxel list in column order as pack gives it
        subroutine push_labels( lab, nl, cut )
            integer, intent(in) :: lab(:,:,:), nl
            real,    intent(in) :: cut
            integer, allocatable :: sz(:), fill(:)
            integer :: q, r0, xx, yy, zz
            r0 = size(regs)
            sz = piece_sizes(lab, nl)
            allocate(rtmp(r0 + nl))
            do q = 1, r0
                call move_alloc(regs(q)%v, rtmp(q)%v)
                rtmp(q)%cut  = regs(q)%cut
                rtmp(q)%comp = regs(q)%comp
                rtmp(q)%top  = regs(q)%top
            end do
            call move_alloc(rtmp, regs)
            do q = 1, nl
                allocate(regs(r0+q)%v(sz(q)))
                regs(r0+q)%cut  = cut
                regs(r0+q)%top  = .true.
                regs(r0+q)%comp = q
            end do
            allocate(fill(nl), source=0)
            do zz = 1, size(lab,3)
                do yy = 1, size(lab,2)
                    do xx = 1, size(lab,1)
                        q = lab(xx,yy,zz)
                        if( q == 0 ) cycle
                        fill(q) = fill(q) + 1
                        regs(r0+q)%v(fill(q)) = xx + size(lab,1) * (yy - 1 + size(lab,2) * (zz - 1))
                    end do
                end do
            end do
        end subroutine push_labels

        subroutine set_voxels( m, v )
            logical, intent(inout) :: m(:,:,:)
            integer, intent(in)    :: v(:)
            integer :: q, nn
            nn = size(m,1)
            do q = 1, size(v)
                m(mod(v(q)-1, nn) + 1, mod((v(q)-1) / nn, nn) + 1, (v(q)-1) / (nn*nn) + 1) = .true.
            end do
        end subroutine set_voxels

        subroutine add( c, comp, fac )
            logical, intent(in) :: c(:,:,:)
            integer, intent(in) :: comp, fac
            real(dp) :: num, dsq, osq, pe, po
            real(dp), allocatable :: zs(:,:,:)
            integer  :: kk, nc, xx, yy, zz, pad, lo(3), hi(3), nsp
            real,    allocatable :: mt(:,:,:)
            integer, allocatable :: mon(:)
            ! moving the candidate masks, not copying them: a full-box copy per candidate made discovery quadratic
            allocate(tmp(size(cands)+1))
            do kk = 1, size(cands)
                call move_alloc(cands(kk)%m, mt)
                call move_alloc(cands(kk)%on, mon)
                tmp(kk) = cands(kk)
                call move_alloc(mt, tmp(kk)%m)
                call move_alloc(mon, tmp(kk)%on)
            end do
            call move_alloc(tmp, cands)
            nc = size(cands)
            ! the mask is computed in the core's box padded by MDIL + 8 MFALL: outside it the falloff is below 1e-13
            pad = nint(MDIL) + 8 * nint(MFALL)
            lo  = n
            hi  = 1
            do zz = 1, n
                do yy = 1, n
                    do xx = 1, n
                        if( .not. c(xx,yy,zz) ) cycle
                        lo = min(lo, [xx, yy, zz])
                        hi = max(hi, [xx, yy, zz])
                    end do
                end do
            end do
            lo = max(1, lo - pad)
            hi = min(n, hi + pad)
            allocate(cands(nc)%m(n,n,n), source=0.)
            cands(nc)%m(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)) = exp(-dist_box(dilate6(c(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)), &
                &nint(MDIL)), smpd)**2 / (2. * MFALL**2))
            where( .not. sph ) cands(nc)%m = 0.
            num = 0._dp
            dsq = 0._dp
            osq = 0._dp
            ! per-slice partial sums added in slice order: threaded and independent of the thread count
            allocate(zs(3,nk,lo(3):hi(3)), source=0._dp)
            !$omp parallel do default(shared) private(zz,yy,xx,kk,pe,po) schedule(static) proc_bind(close)
            do zz = lo(3), hi(3)
                do kk = 1, nk
                    do yy = lo(2), hi(2)
                        do xx = lo(1), hi(1)
                            pe = real(de(xx,yy,zz,kk) * cands(nc)%m(xx,yy,zz), dp)
                            po = real(dv(xx,yy,zz,kk) * cands(nc)%m(xx,yy,zz), dp)
                            zs(:,kk,zz) = zs(:,kk,zz) + [pe * po, pe * pe, po * po]
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
            do kk = 1, nk
                num = num + wn(kk) * sum(zs(1,kk,:))
                dsq = dsq + wn(kk) * sum(zs(2,kk,:))
                osq = osq + wn(kk) * sum(zs(3,kk,:))
            end do
            deallocate(zs)
            cands(nc)%r     = real(num / max(sqrt(dsq * osq), 1.e-300_dp))
            cands(nc)%comp  = comp
            cands(nc)%fac   = fac
            cands(nc)%vox   = count(cands(nc)%m(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)) > 0.5)
            allocate(cands(nc)%on(cands(nc)%vox))
            kk  = 0
            nsp = 0
            do zz = lo(3), hi(3)
                do yy = lo(2), hi(2)
                    do xx = lo(1), hi(1)
                        if( cands(nc)%m(xx,yy,zz) <= 0.5 ) cycle
                        kk = kk + 1
                        cands(nc)%on(kk) = xx + n * (yy - 1 + n * (zz - 1))
                        if( sup(xx,yy,zz) ) nsp = nsp + 1
                    end do
                end do
            end do
            cands(nc)%mol   = real(nsp) / real(max(1, nsup))
            cands(nc)%share = sum(vs(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)), mask=c(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3))) / tot
        end subroutine add

        function ctag( i ) result( t )
            integer, intent(in) :: i
            character(len=:), allocatable :: t
            t = int2str(cands(i)%comp)
            if( cands(i)%fac > 0 ) t = t//'f'//int2str(cands(i)%fac)
        end function ctag

        ! the voxel lists of the masks above 0.5 give the overlap without a full-box pass per candidate pair
        real function dice( c1, c2 )
            integer, intent(in) :: c1, c2
            integer :: a, bb, q, v, nin
            a  = c1
            bb = c2
            if( size(cands(c2)%on) < size(cands(c1)%on) )then
                a  = c2
                bb = c1
            endif
            nin = 0
            do q = 1, size(cands(a)%on)
                v = cands(a)%on(q) - 1
                if( cands(bb)%m(mod(v, n) + 1, mod(v / n, n) + 1, v / (n * n) + 1) > 0.5 ) nin = nin + 1
            end do
            dice = 2. * real(nin) / real(max(1, size(cands(c1)%on) + size(cands(c2)%on)))
        end function dice

    end subroutine discover_sites

    subroutine label6( mk, lab, nl )
        logical,              intent(in)  :: mk(:,:,:)
        integer, allocatable, intent(out) :: lab(:,:,:)
        integer,              intent(out) :: nl
        integer, allocatable :: stack(:,:)
        integer :: n1, n2, n3, x, y, z, top, c(3), d(3), q
        integer, parameter :: NB(3,6) = reshape([1,0,0, -1,0,0, 0,1,0, 0,-1,0, 0,0,1, 0,0,-1], [3,6])
        n1 = size(mk,1)
        n2 = size(mk,2)
        n3 = size(mk,3)
        allocate(lab(n1,n2,n3), source=0)
        allocate(stack(3,max(1,count(mk))))
        nl = 0
        do z = 1, n3
            do y = 1, n2
                do x = 1, n1
                    if( .not. mk(x,y,z) .or. lab(x,y,z) > 0 ) cycle
                    nl  = nl + 1
                    top = 1
                    stack(:,1) = [x, y, z]
                    lab(x,y,z) = nl
                    do while( top > 0 )
                        c   = stack(:,top)
                        top = top - 1
                        do q = 1, 6
                            d = c + NB(:,q)
                            if( any(d < 1) .or. d(1) > n1 .or. d(2) > n2 .or. d(3) > n3 ) cycle
                            if( .not. mk(d(1),d(2),d(3)) .or. lab(d(1),d(2),d(3)) > 0 ) cycle
                            lab(d(1),d(2),d(3)) = nl
                            top = top + 1
                            stack(:,top) = d
                        end do
                    end do
                end do
            end do
        end do
    end subroutine label6

    function piece_sizes( lab, nl ) result( sz )
        integer, intent(in)  :: lab(:,:,:), nl
        integer, allocatable :: sz(:)
        integer :: x, y, z
        allocate(sz(nl), source=0)
        do z = 1, size(lab,3)
            do y = 1, size(lab,2)
                do x = 1, size(lab,1)
                    if( lab(x,y,z) > 0 ) sz(lab(x,y,z)) = sz(lab(x,y,z)) + 1
                end do
            end do
        end do
    end function piece_sizes

    function dilate6( mk, nit ) result( d )
        logical, intent(in) :: mk(:,:,:)
        integer, intent(in) :: nit
        logical, allocatable :: d(:,:,:), t(:,:,:)
        integer :: it, n1, n2, n3
        n1 = size(mk,1)
        n2 = size(mk,2)
        n3 = size(mk,3)
        d  = mk
        do it = 1, nit
            t = d
            t(2:n1,:,:) = t(2:n1,:,:) .or. d(1:n1-1,:,:)
            t(1:n1-1,:,:) = t(1:n1-1,:,:) .or. d(2:n1,:,:)
            t(:,2:n2,:) = t(:,2:n2,:) .or. d(:,1:n2-1,:)
            t(:,1:n2-1,:) = t(:,1:n2-1,:) .or. d(:,2:n2,:)
            t(:,:,2:n3) = t(:,:,2:n3) .or. d(:,:,1:n3-1)
            t(:,:,1:n3-1) = t(:,:,1:n3-1) .or. d(:,:,2:n3)
            d = t
        end do
    end function dilate6

    function dist_box( mk, smpd ) result( dpx )
        logical, intent(in) :: mk(:,:,:)
        real,    intent(in) :: smpd
        real, allocatable :: dpx(:,:,:)
        type(image) :: vol
        call vol%new([size(mk,1), size(mk,2), size(mk,3)], smpd)
        call vol%set_rmat(merge(0., 1., mk), .false.)
        call vol%distance_transform
        dpx = vol%get_rmat() / smpd
        call vol%kill
    end function dist_box

    ! the point group's rotations other than the identity (none without a group)
    function group_rotations( pgrp ) result( rots )
        use simple_sym, only: sym
        character(len=*), optional, intent(in) :: pgrp
        real, allocatable :: rots(:,:,:)
        type(sym) :: sy
        integer   :: r
        allocate(rots(3,3,0))
        if( .not. present(pgrp) ) return
        call sy%new(trim(pgrp))
        deallocate(rots)
        allocate(rots(3,3,sy%get_nsym()-1))
        do r = 2, sy%get_nsym()
            call sy%get_sym_rmat(r, rots(:,:,r-1))
        end do
        call sy%kill
    end function group_rotations

    real function mate_dice( a, b, rots )
        real, intent(in) :: a(:,:,:), b(:,:,:), rots(:,:,:)
        integer, allocatable :: vox(:,:)
        real    :: cc(3), q(3), ctr
        integer :: n, h, k, l, r, t, na, nb, nhit, hh, kk, ll
        mate_dice = 0.
        if( size(rots,3) == 0 ) return
        n  = size(a,1)
        na = count(a > 0.5)
        nb = count(b > 0.5)
        if( na == 0 .or. nb == 0 ) return
        if( 2. * real(min(na, nb)) / real(na + nb) < DMATE ) return
        allocate(vox(3,na))
        t = 0
        do l = 1, n
            do k = 1, n
                do h = 1, n
                    if( a(h,k,l) <= 0.5 ) cycle
                    t = t + 1
                    vox(:,t) = [h, k, l]
                end do
            end do
        end do
        ctr = real(n / 2 + 1)
        do r = 1, size(rots,3)
            nhit = 0
            do t = 1, na
                cc = real(vox(:,t)) - ctr
                q  = matmul(rots(:,:,r), cc)
                hh = nint(q(1) + ctr)
                kk = nint(q(2) + ctr)
                ll = nint(q(3) + ctr)
                if( min(hh, kk, ll) < 1 .or. max(hh, kk, ll) > n ) cycle
                if( b(hh,kk,ll) > 0.5 ) nhit = nhit + 1
            end do
            mate_dice = max(mate_dice, 2. * real(min(nhit, nb)) / real(na + nb))
        end do
    end function mate_dice

end module simple_site_discover
