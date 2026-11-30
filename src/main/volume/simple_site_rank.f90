!@descr: site ranking of a node's states: image-space 2-class EM at fixed poses inside a site mask from latent tail starts, cross-half deviation Grams, the endpoint merge into poles and the seed split; the node's particles are held as CTF-weighted planes in flex_pca's resident plane store
module simple_site_rank
!$ use omp_lib
use simple_defs,          only: dp, logfhandle, MAXIMGBATCHSZ, nthr_glob
use simple_type_defs,     only: fplane_type
use simple_string_utils,  only: int2str
use simple_flex_pca_planes, only: flex_plane_store
use simple_error,         only: simple_exception
use simple_string,        only: string
use simple_ori,           only: ori
use simple_sym,           only: sym
use simple_image,         only: image
use simple_parameters,    only: parameters
use simple_builder,       only: builder
use simple_stat,          only: pearsn_serial_8, fisher_z
implicit none

public :: site_ranker
private
#include "simple_local_flags.inc"

integer,  parameter :: RB_MARGIN = 2, SITE_ITS = 50, SITE_ITS_MIN = 10
real,     parameter :: SITE_CONV = 0.005, HALVES_KSIG = 3., SITE_PFLOOR = 1.e-3
integer,  parameter :: SITE_GRID(12) = [500, 1000, 1500, 2500, 4000, 6000, 10000, 15000, 25000, 40000, 60000, 90000]

type :: site_ranker
    private
    class(parameters), pointer :: p => null()
    type(flex_plane_store) :: store       !< the node's particles as planes, by particle index
    integer, allocatable :: rows(:), eo(:), fsh(:,:,:)
    integer, allocatable :: emhk(:,:), emsh(:)
    real,    allocatable :: eul(:,:), fw(:,:,:), msk3(:,:,:)
    real,    allocatable :: emw(:), f2s(:,:), cw(:)
    integer :: n = 0, box = 0, nh = 0, nyq = 0, khi = 0, kb = 0
    integer :: nem = 0, nshem = 0
    type(image) :: wimg
    type(ori)   :: o
    type(sym)   :: sy
    logical :: l_exists = .false.
  contains
    procedure :: new
    procedure :: holdout_band
    procedure :: site_mask
    procedure :: site_em
    procedure :: dev_gram
    procedure :: rank
    procedure :: kill
    procedure, private :: new_planes
    procedure, private :: kill_planes
    procedure, private :: band_table
    procedure, private :: shell_fsc
    procedure, private :: shell_dot
    procedure, private :: shell_corr
    procedure, private :: band_sums
    procedure, private :: sym_rots
end type site_ranker

contains

    !> the node's particles in the plane store plus the symmetry and masking tools
    subroutine new( self, params, build, em_lim )
        class(site_ranker),        intent(inout) :: self
        class(parameters), target, intent(inout) :: params
        class(builder),            intent(inout) :: build
        real,                      intent(in)    :: em_lim
        call self%kill
        call self%new_planes(params, build, em_lim, 'SITE_RANK')
        call self%o%new(is_ptcl=.true.)
        call self%sy%new(trim(params%pgrp))
        call self%wimg%new([self%box,self%box,self%box], params%smpd_crop, wthreads=.false.)
        self%l_exists = .true.
    end subroutine new

    function holdout_band( self ) result( b )
        class(site_ranker), intent(in) :: self
        integer :: b(2)
        b = [self%kb + RB_MARGIN, self%khi]
    end function holdout_band

    !> the site mask on the planes' box, clipped to [0,1] and inside the soft spherical mask
    function site_mask( self, mfile ) result( sm )
        class(site_ranker), intent(in) :: self
        class(string),      intent(in) :: mfile
        real, allocatable :: sm(:,:,:)
        type(image) :: vol
        call vol%read_and_crop(mfile, self%p%smpd, self%box, self%p%smpd_crop)
        sm = min(max(vol%get_rmat(), 0.), 1.) * self%msk3
        call vol%kill
    end function site_mask

    !> the site EM: class 2 (the site class) starts from seed (or is given as score, no EM), class 1 = all - class 2;
    !! nearest-neighbour half maps, each half scored against the other half's site-masked references; then the hold-out
    !! curve over the nested top-N sets and the site deviation maps at its best N (devs, per half)
    subroutine site_em( self, seed, sm, score, post, devs )
        use simple_srch_sort_loc, only: hpsort
        class(site_ranker),   intent(inout) :: self
        logical,              intent(in)    :: seed(:)
        real,                 intent(in)    :: sm(:,:,:)
        real,                 intent(in)    :: score(:)
        real,    allocatable, intent(out)   :: post(:)
        complex, allocatable, intent(out)   :: devs(:,:,:,:)
        complex, allocatable :: mp(:,:,:,:,:), rf(:,:,:,:,:), tm(:,:,:,:), da(:,:,:), db(:,:,:)
        real,    allocatable :: wa(:,:), wb(:,:), rot(:,:,:,:), fw2(:), key(:)
        real(dp),allocatable :: epsb(:), epsf(:)
        complex(dp), allocatable :: nma(:,:,:), nmb(:,:,:), nm2(:,:,:)
        real(dp),    allocatable :: dna(:,:,:), dnb(:,:,:), dn2(:,:,:)
        integer, allocatable :: ia(:), ib(:), oa(:), ob(:), fhk(:,:), fsh2(:)
        real    :: f(0:self%nyq), cc, cbest, chga, chgb
        integer :: it, g, ig, nh2, i, ngrid, nfull, nsym, npa, npb
        rot  = self%sym_rots()
        nsym = size(rot,3)
        call self%band_table(self%khi, nfull, fhk, fsh2, fw2)
        ia = pack([(i, i=1,self%n)], self%eo == 0)
        ib = pack([(i, i=1,self%n)], self%eo == 1)
        allocate(wa(size(ia),2), wb(size(ib),2))
        if( size(score) > 0 )then
            wa(:,2) = score(ia)
            wb(:,2) = score(ib)
        else
            wa(:,2) = merge(1., 0., seed(ia))
            wb(:,2) = merge(1., 0., seed(ib))
        endif
        wa(:,1) = 1. - wa(:,2)
        wb(:,1) = 1. - wb(:,2)
        epsb = 0.5_dp * (density(ia, self%emhk, self%emw) + density(ib, self%emhk, self%emw))
        epsf = 0.5_dp * (density(ia, fhk, fw2) + density(ib, fhk, fw2))
        allocate(mp(self%nh,self%box,self%box,3,2), rf(self%nh,self%box,self%box,2,2))
        call nn_acc(ia, [(1., i=1,size(ia))], self%emhk, self%emw, nma, dna)
        call nn_acc(ib, [(1., i=1,size(ib))], self%emhk, self%emw, nmb, dnb)
        call nn_norm(nma, dna, epsb, real(size(ia),dp), mp(:,:,:,3,1))
        call nn_norm(nmb, dnb, epsb, real(size(ib),dp), mp(:,:,:,3,2))
        do it = 1, merge(0, SITE_ITS, size(score) > 0)
            call nn_acc(ia, wa(:,2), self%emhk, self%emw, nm2, dn2)
            call nn_norm(nma - nm2, dna - dn2, epsb, sum(real(wa(:,1),dp)), mp(:,:,:,1,1))
            call nn_norm(nm2, dn2, epsb, sum(real(wa(:,2),dp)), mp(:,:,:,2,1))
            call nn_acc(ib, wb(:,2), self%emhk, self%emw, nm2, dn2)
            call nn_norm(nmb - nm2, dnb - dn2, epsb, sum(real(wb(:,1),dp)), mp(:,:,:,1,2))
            call nn_norm(nm2, dn2, epsb, sum(real(wb(:,2),dp)), mp(:,:,:,2,2))
            do g = 1, 2
                call self%shell_fsc(mp(:,:,:,g,1) - mp(:,:,:,3,1), mp(:,:,:,g,2) - mp(:,:,:,3,2), f)
                f = min(max(f, 0.), 1.)
                rf(:,:,:,g,1) = mp(:,:,:,3,1) + masked(shell_weighted(mp(:,:,:,g,1) - mp(:,:,:,3,1), f))
                rf(:,:,:,g,2) = mp(:,:,:,3,2) + masked(shell_weighted(mp(:,:,:,g,2) - mp(:,:,:,3,2), f))
            end do
            call nn_estep(ia, wa, rf(:,:,:,:,2), chga)
            call nn_estep(ib, wb, rf(:,:,:,:,1), chgb)
            ! the assignments stall for a few iterations before a growing class takes off
            if( it >= SITE_ITS_MIN .and. max(chga, chgb) < SITE_CONV ) exit
        end do
        allocate(post(self%n), source=0.)
        post(ia) = wa(:,2)
        post(ib) = wb(:,2)
        deallocate(mp, rf)
        oa  = [(i, i=1,size(ia))]
        key = -post(ia)
        call hpsort(key, oa)
        ob  = [(i, i=1,size(ib))]
        key = -post(ib)
        call hpsort(key, ob)
        allocate(tm(self%nh,self%box,self%box,4))
        allocate(devs(self%nh,self%box,self%box,2), source=cmplx(0.,0.))
        call nn_map(ia, [(1., i=1,size(ia))], fhk, fw2, epsf, tm(:,:,:,1))
        call nn_map(ib, [(1., i=1,size(ib))], fhk, fw2, epsf, tm(:,:,:,2))
        ngrid = max(1, count(SITE_GRID <= int(0.7 * real(self%n))))
        cbest = -huge(cbest)
        npa   = 0
        npb   = 0
        do ig = 1, ngrid
            nh2 = SITE_GRID(ig) / 2
            ! the grid's top-N sets are nested: each one adds its new members to the previous sums
            call nn_grow(ia, oa, min(nh2,size(ia)), npa, nma, dna)
            call nn_norm(nma, dna, epsf, real(npa,dp), tm(:,:,:,3))
            call nn_grow(ib, ob, min(nh2,size(ib)), npb, nmb, dnb)
            call nn_norm(nmb, dnb, epsf, real(npb,dp), tm(:,:,:,4))
            da = masked(tm(:,:,:,3) - tm(:,:,:,1))
            db = masked(tm(:,:,:,4) - tm(:,:,:,2))
            cc = self%shell_corr(da, db, self%kb + RB_MARGIN, self%khi)
            if( cc > cbest )then
                cbest = cc
                devs(:,:,:,1) = da
                devs(:,:,:,2) = db
            endif
        end do
        deallocate(tm, rot)

    contains

        ! the per-shell median of the gridded CTF^2 per particle (nn_acc's denominator), the maps' regulariser
        function density( pidx, hk, sw ) result( epsv )
            integer, intent(in)   :: pidx(:), hk(:,:)
            real,    intent(in)   :: sw(:)
            real(dp), allocatable :: epsv(:)
            complex(dp), allocatable :: num(:,:,:)
            real(dp),    allocatable :: den(:,:,:)
            real,        allocatable :: vals(:)
            integer :: ii, s, cnt
            call nn_acc(pidx, [(1., ii=1,size(pidx))], hk, sw, num, den)
            allocate(epsv(0:self%nyq), source=1._dp)
            do s = 0, self%nyq
                vals = real(pack(den, self%fsh == s .and. den > 0._dp))
                cnt  = size(vals)
                if( cnt == 0 ) cycle
                call hpsort(vals)
                epsv(s) = real(vals((cnt + 1) / 2), dp) / real(size(pidx), dp)
            end do
        end function density

        subroutine nn_map( pidx, pw, hk, sw, epsv, out )
            integer,  intent(in)  :: pidx(:), hk(:,:)
            real,     intent(in)  :: pw(:), sw(:)
            real(dp), intent(in)  :: epsv(0:)
            complex,  intent(out) :: out(:,:,:)
            complex(dp), allocatable :: num(:,:,:)
            real(dp),    allocatable :: den(:,:,:)
            call nn_acc(pidx, pw, hk, sw, num, den)
            call nn_norm(num, den, epsv, sum(real(pw,dp)), out)
        end subroutine nn_map

        subroutine nn_grow( pidx, ord, kk, np, num, den )
            integer,                  intent(in)    :: pidx(:), ord(:), kk
            integer,                  intent(inout) :: np
            complex(dp), allocatable, intent(inout) :: num(:,:,:)
            real(dp),    allocatable, intent(inout) :: den(:,:,:)
            integer :: jj
            if( np == 0 )then
                call nn_acc(pidx(ord(1:kk)), [(1., jj=1,kk)], fhk, fw2, num, den)
            else if( kk > np )then
                call nn_acc(pidx(ord(np+1:kk)), [(1., jj=np+1,kk)], fhk, fw2, nm2, dn2)
                num = num + nm2
                den = den + dn2
            endif
            np = max(np, kk)
        end subroutine nn_grow

        subroutine nn_norm( num, den, epsv, wpw, out )
            complex(dp), intent(in)  :: num(:,:,:)
            real(dp),    intent(in)  :: den(:,:,:), epsv(0:), wpw
            complex,     intent(out) :: out(:,:,:)
            real(dp) :: wsum
            integer  :: hh, kk, ll
            wsum = max(wpw, 1._dp)
            do ll = 1, self%box
                do kk = 1, self%box
                    do hh = 1, self%nh
                        out(hh,kk,ll) = cmplx(num(hh,kk,ll) / (den(hh,kk,ll) + epsv(self%fsh(hh,kk,ll)) * wsum), kind=kind(out))
                    end do
                end do
            end do
        end subroutine nn_norm

        subroutine nn_acc( pidx, pw, hk, sw, num, den )
            integer,                  intent(in)  :: pidx(:), hk(:,:)
            real,                     intent(in)  :: pw(:), sw(:)
            complex(dp), allocatable, intent(out) :: num(:,:,:)
            real(dp),    allocatable, intent(out) :: den(:,:,:)
            complex(dp) :: v, vj
            real(dp)    :: c2v
            integer     :: ii, j, is, c1(3), c2(3)
            logical     :: cnj
            complex(dp), allocatable :: numl(:,:,:)
            real(dp),    allocatable :: denl(:,:,:)
            allocate(numl(self%nh,self%box,self%box), source=cmplx(0._dp,0._dp,dp))
            allocate(denl(self%nh,self%box,self%box), source=0._dp)
            !$omp parallel do default(shared) private(ii,j,is,c1,c2,cnj,v,vj,c2v) schedule(static) reduction(+:numl,denl) &
            !$omp& proc_bind(close)
            do ii = 1, size(pidx)
                if( pw(ii) <= 0. ) cycle
                do j = 1, size(sw)
                    vj  = real(pw(ii) * sw(j), dp) * cmplx(self%store%held(pidx(ii))%cmplx_plane(hk(1,j),hk(2,j)), kind=dp)
                    c2v = real(pw(ii) * sw(j), dp) * real(self%store%held(pidx(ii))%ctfsq_plane(hk(1,j),hk(2,j)), dp)
                    do is = 1, nsym
                        call plane_cell(rot(:,:,is,pidx(ii)), hk(1,j), hk(2,j), self%nyq, self%box, c1, c2, cnj)
                        if( c1(1) == 0 ) cycle
                        v = vj
                        if( cnj ) v = conjg(v)
                        if( c2(1) > 0 )then
                            numl(c1(1),c1(2),c1(3)) = numl(c1(1),c1(2),c1(3)) + 0.5_dp * v
                            denl(c1(1),c1(2),c1(3)) = denl(c1(1),c1(2),c1(3)) + 0.5_dp * c2v
                            numl(c2(1),c2(2),c2(3)) = numl(c2(1),c2(2),c2(3)) + 0.5_dp * conjg(v)
                            denl(c2(1),c2(2),c2(3)) = denl(c2(1),c2(2),c2(3)) + 0.5_dp * c2v
                        else
                            numl(c1(1),c1(2),c1(3)) = numl(c1(1),c1(2),c1(3)) + v
                            denl(c1(1),c1(2),c1(3)) = denl(c1(1),c1(2),c1(3)) + c2v
                        endif
                    end do
                end do
            end do
            !$omp end parallel do
            call move_alloc(numl, num)
            call move_alloc(denl, den)
        end subroutine nn_acc

        subroutine nn_estep( pidx, w, refs, chg )
            integer,  intent(in)    :: pidx(:)
            real,     intent(inout) :: w(:,:)
            complex,  intent(in)    :: refs(:,:,:,:)
            real,     intent(out)   :: chg
            real, allocatable :: aa(:,:,:), bb(:,:,:), wn(:,:)
            integer, allocatable :: mpc(:)
            real(dp) :: sa(self%nshem), sb(self%nshem), sf(self%nshem), sc(self%nshem)
            real(dp) :: beta(self%nshem), sig2(self%nshem), pr(2)
            integer  :: ii, gg
            call nn_terms(pidx, refs, aa, bb)
            mpc = maxloc(w, dim=2)
            do gg = 1, 2
                pr(gg) = log(max(real(sum(w(:,gg)),dp) / real(size(pidx),dp), real(SITE_PFLOOR,dp)))
            end do
            sa = 0._dp
            sb = 0._dp
            sf = 0._dp
            sc = 0._dp
            !$omp parallel do default(shared) private(ii) schedule(static) reduction(+:sa,sb,sf,sc) proc_bind(close)
            do ii = 1, size(pidx)
                sa = sa + real(aa(:,mpc(ii),ii),dp)
                sb = sb + real(bb(:,mpc(ii),ii),dp)
                sf = sf + real(self%f2s(:,pidx(ii)),dp)
                sc = sc + real(self%cw,dp)
            end do
            !$omp end parallel do
            beta = min(max(sa / max(sb, 1.e-30_dp), 0._dp), 2._dp)
            sig2 = max((sf - 2._dp*beta*sa + beta*beta*sb) / max(sc, 1._dp), 1.e-12_dp)
            wn   = nn_post(aa, bb, beta, sig2, pr)
            chg  = real(count((wn(:,2) > 0.5) .neqv. (w(:,2) > 0.5))) / real(max(1, size(pidx)))
            w = wn
        end subroutine nn_estep

        subroutine nn_terms( pidx, refs, aa, bb )
            integer,           intent(in)  :: pidx(:)
            complex,           intent(in)  :: refs(:,:,:,:)
            real, allocatable, intent(out) :: aa(:,:,:), bb(:,:,:)
            complex  :: pv, dv
            real     :: wc, wc2, c2v
            integer  :: ii, gg, j, is, c1(3), c2(3), sh
            logical  :: cnj
            allocate(aa(self%nshem,2,size(pidx)), bb(self%nshem,2,size(pidx)), source=0.)
            !$omp parallel do default(shared) private(ii,gg,j,is,c1,c2,cnj,sh,pv,dv,wc,wc2,c2v) schedule(static) proc_bind(close)
            do ii = 1, size(pidx)
                wc  = 1. / real(nsym)
                wc2 = 1. / real(nsym)
                do j = 1, self%nem
                    sh  = self%emsh(j)
                    dv  = self%store%held(pidx(ii))%cmplx_plane(self%emhk(1,j),self%emhk(2,j))
                    c2v = self%store%held(pidx(ii))%ctfsq_plane(self%emhk(1,j),self%emhk(2,j))
                    do is = 1, nsym
                        call plane_cell(rot(:,:,is,pidx(ii)), self%emhk(1,j), self%emhk(2,j), self%nyq, self%box, c1, c2, cnj)
                        if( c1(1) == 0 ) cycle
                        do gg = 1, 2
                            pv = refs(c1(1),c1(2),c1(3),gg)
                            if( cnj ) pv = conjg(pv)
                            aa(sh,gg,ii) = aa(sh,gg,ii) + self%emw(j) * wc * (real(pv)*real(dv) + aimag(pv)*aimag(dv))
                            bb(sh,gg,ii) = bb(sh,gg,ii) + self%emw(j) * wc2 * c2v * abs(pv)**2
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
        end subroutine nn_terms

        function nn_post( aa, bb, beta, sig2, pr ) result( wn )
            real,     intent(in) :: aa(:,:,:), bb(:,:,:)
            real(dp), intent(in) :: beta(:), sig2(:), pr(2)
            real, allocatable :: wn(:,:)
            real(dp) :: s(2), smax
            integer  :: ii, gg
            allocate(wn(size(aa,3),2))
            !$omp parallel do default(shared) private(ii,gg,s,smax) schedule(static) proc_bind(close)
            do ii = 1, size(aa,3)
                do gg = 1, 2
                    s(gg) = 0.5_dp * sum((2._dp*beta*real(aa(:,gg,ii),dp) - beta*beta*real(bb(:,gg,ii),dp)) / sig2) + pr(gg)
                end do
                smax = maxval(s)
                wn(ii,:) = real(exp(s - smax))
                wn(ii,:) = wn(ii,:) / sum(wn(ii,:))
            end do
            !$omp end parallel do
        end function nn_post

        function shell_weighted( cm, fs ) result( cmo )
            complex, intent(in)  :: cm(:,:,:)
            real,    intent(in)  :: fs(0:)
            complex, allocatable :: cmo(:,:,:)
            integer :: hh, kk, ll
            allocate(cmo(self%nh,self%box,self%box))
            do ll = 1, self%box
                do kk = 1, self%box
                    do hh = 1, self%nh
                        cmo(hh,kk,ll) = fs(self%fsh(hh,kk,ll)) * cm(hh,kk,ll)
                    end do
                end do
            end do
        end function shell_weighted

        function masked( cm ) result( cmo )
            complex, intent(in)  :: cm(:,:,:)
            complex, allocatable :: cmo(:,:,:)
            real, pointer :: rmat(:,:,:)
            call self%wimg%set_ft(.true.)
            call self%wimg%set_cmat(cm)
            call self%wimg%ifft
            call self%wimg%get_rmat_ptr(rmat)
            rmat = rmat * sm
            call self%wimg%fft
            cmo = self%wimg%get_cmat()
        end function masked

    end subroutine site_em

    !> ranks the tail starts of the latent directions z(:,dirs) inside the site mask params%pcg_mskfile: one site EM per start,
    !! the endpoints' cross-half deviation Grams, the endpoint merge into poles and the pole rule; writes site_seeds.txt
    !! (one state per project row, 0 = outside), site_poles.txt and site_pole_rule.txt
    subroutine rank( self, params, nrows, z, dirs )
        use simple_srch_sort_loc, only: hpsort
        use simple_fileio,        only: fopen, fclose, fileiochk
        use simple_string_utils,  only: int2str
        use simple_defs,          only: logfhandle
        class(site_ranker), intent(inout) :: self
        class(parameters),  intent(in)    :: params
        integer,            intent(in)    :: nrows, dirs(:)
        real,               intent(in)    :: z(:,:)
        character(len=2), parameter :: TAILS(2) = ['lo', 'hi']
        ! the floor refine3D itself needs (its PROB_MULTISTATE_MIN_POP + 1), applied to every state site_rank writes
        integer,          parameter :: MINSEED = 6
        type(string), allocatable :: names(:)
        real,    allocatable :: post(:), posts(:,:), key(:), cls2(:), zself(:), sm(:,:,:)
        real(dp),allocatable :: gee(:,:), goo(:,:), geo(:,:)
        integer, allocatable :: rows(:), ord(:), top(:), grp(:), seeds(:)
        logical, allocatable :: seed(:), starts(:,:), took(:)
        complex, allocatable :: devs(:,:,:,:), dfull(:,:,:,:,:)
        character(len=:), allocatable :: members
        real    :: neff
        integer :: i, j, itail, ntail, n, funit, ios, idir, ie, ne, band(2)
        rows    = self%rows
        n       = self%n
        ntail   = min(15000, n / 6)
        sm      = self%site_mask(params%pcg_mskfile)
        call starts_of
        ne = size(names)
        allocate(posts(n,ne), cls2(ne))
        do ie = 1, ne
            seed = starts(:,ie)
            call self%site_em(seed, sm, [real ::], post, devs)
            if( .not. allocated(dfull) ) allocate(dfull(size(devs,1),size(devs,2),size(devs,3),2,ne))
            dfull(:,:,:,:,ie) = devs
            posts(:,ie) = post
            cls2(ie)    = sum(post) / real(n)
        end do
        band = self%holdout_band()
        neff = mask_neff(sm, band(1), band(2))
        call self%dev_gram(dfull, gee, goo, geo)
        ! a class that grew past half the node has found no minority state: it is no pole and claims no seeds
        took = cls2 > 0.5
        call merge_poles(gee, goo, geo, neff, posts, minseed, .not. took, grp, seeds, zself)
        if( maxval([0, grp]) > 0 ) call pole_rule
        allocate(top(nrows), source=0)
        top(rows) = seeds
        call write_ints('site_seeds.txt', top)
        call fopen(funit, string('site_poles.txt'), status='replace', action='write', iostat=ios)
        call fileiochk('site_rank: cannot write site_poles.txt', ios)
        do j = 1, maxval([0, grp])
            members = ''
            do i = 1, size(names)
                if( grp(i) == j ) members = members//' '//names(i)%to_char()
            end do
            write(funit,'(I0,1X,I0,A)') j, count(seeds == j), members
        end do
        j = maxval([0, seeds])
        if( j > maxval([0, grp]) )then
            write(funit,'(I0,1X,I0,A)') j, count(seeds == j), ' rest'
        endif
        call fclose(funit)
        write(logfhandle,'(A,I0,A,I0,A)') '>>> SITE_RANK ', maxval([0, grp]), ' pole(s) over ', ne, ' tail starts; seed states '//&
            &trim(int_list([(count(seeds == j), j=1,maxval([0, seeds]))]))

    contains


        ! a pole keeps its seeds when they hold under half of the node and their own deviation (scored by the pole's posterior on
        ! them, no EM) reproduces; its strength (the margin the tree ranks sites by) is its weakest endpoint's hold-out z
        subroutine pole_rule
            complex,  allocatable :: d2(:,:,:,:,:)
            real(dp), allocatable :: gpp(:,:), g2e(:,:), g2o(:,:), g2x(:,:)
            real,     allocatable :: sc(:), shs(:), zrs(:), zse(:), posth(:)
            integer,  allocatable :: plab(:), sd(:), kid(:), cnt0(:), fin(:), pos(:), newidx(:)
            logical,  allocatable :: keep(:), ldrop(:)
            real    :: share, zr
            integer :: g, np, m, k, f, fu, io, nmap
            np = maxval(grp)
            m  = size(names)
            allocate(keep(np), source=.true.)
            allocate(shs(np), zrs(np), zse(np), source=0.)
            allocate(cnt0(np), fin(np), pos(np), source=0)
            gpp = pole_means(posts, grp, np)
            ! one scoring pass per minority pole; its map joins the endpoint maps in the Grams
            allocate(d2(size(dfull,1),size(dfull,2),size(dfull,3),2,ne+np))
            d2(:,:,:,:,1:ne) = dfull
            nmap = ne
            do g = 1, np
                if( real(count(seeds == g)) / real(n) >= 0.5 ) cycle
                sc = real(gpp(:,g))
                where( seeds /= g ) sc = 0.
                call self%site_em(seeds == g, sm, sc, posth, devs)
                nmap = nmap + 1
                d2(:,:,:,:,nmap) = devs
                pos(g) = nmap
            end do
            call self%dev_gram(d2(:,:,:,:,1:nmap), g2e, g2o, g2x)
            do g = 1, np
                share = real(count(seeds == g)) / real(n)
                zr    = -huge(zr)
                if( pos(g) > 0 ) zr = fisher_z(gram_corr(g2e, g2o, g2x, pos(g), pos(g)), neff)
                keep(g) = share < 0.5 .and. zr >= HALVES_KSIG
                shs(g)  = share
                zse(g)  = max(min(zr, 999.), -999.)
                zrs(g)  = min(minval(zself(1:ne), mask=grp(1:ne) == g), 999.)
                cnt0(g) = count(seeds == g)
            end do
            ! at most one kept pole per site, the stronger end (as build_lf's site_rank kept); the others' seed rows join the rest
            allocate(ldrop(np), source=.false.)
            if( count(keep) > 1 )then
                g = maxloc(zrs, dim=1, mask=keep)
                ldrop    = keep
                ldrop(g) = .false.
                keep     = keep .and. .not. ldrop
            endif
            if( all(keep) )then
                fin = [(g, g=1,np)]
            else
                if( .not. any(keep) )then
                    seeds = 1
                    grp   = 0
                else
                    ! a kept pole keeps the seed rows it was tested on; a rejected pole's rows join their best kept pole at
                    ! posterior >= 0.5, else the rest (np + 1 before the rule)
                    kid = pack([(g, g=1,np)], keep)
                    sd   = [(0, f=1,n)]
                    plab = [(0, g=1,np)]
                    do k = 1, size(kid)
                        plab(kid(k)) = k
                    end do
                    do f = 1, n
                        if( seeds(f) <= 0 ) cycle
                        sd(f) = size(kid) + 1
                        if( seeds(f) > np ) cycle
                        if( plab(seeds(f)) > 0 )then
                            sd(f) = plab(seeds(f))
                        else if( .not. ldrop(seeds(f)) )then
                            k = maxloc(gpp(f,kid), dim=1)
                            if( gpp(f,kid(k)) >= 0.5_dp ) sd(f) = k
                        endif
                    end do
                    do f = 1, m
                        if( grp(f) > 0 ) grp(f) = plab(grp(f))
                    end do
                    seeds = sd
                    fin   = plab
                endif
            endif
            call compact_states(newidx)
            do g = 1, np
                if( fin(g) > 0 )then
                    if( newidx(fin(g)) == 0 ) keep(g) = .false.
                    fin(g) = newidx(fin(g))
                endif
            end do
            call fopen(fu, string('site_pole_rule.txt'), status='replace', action='write', iostat=io)
            call fileiochk('site_rank: cannot write site_pole_rule.txt', io)
            write(fu,'(A)') '# pole, seeds, share of the node, strength = its weakest endpoint''s hold-out reproducibility z (sites '//&
                &'rank by it), its state in site_seeds.txt after the rule and that state''s seeds (0 = none; a rejection re-seeds '//&
                &'the kept poles at posterior >= 0.5), Fisher z of the seeds'' own deviation, kept (share < 0.5 and seed z >= '//&
                &int2str(nint(HALVES_KSIG))//')'
            do g = 1, np
                write(fu,'(I0,1X,I0,1X,F6.3,1X,F0.3,2(1X,I0),1X,F0.3,1X,A)') g, cnt0(g), shs(g), zrs(g), fin(g), &
                    &merge(count(seeds == fin(g)), 0, fin(g) > 0), zse(g), trim(merge('kept    ', 'rejected', keep(g)))
            end do
            call fclose(fu)
        end subroutine pole_rule

        ! state labels without rows are removed and the rest renumbered in order; newidx maps the old labels (0 = removed)
        subroutine compact_states( newidx )
            integer, allocatable, intent(out) :: newidx(:)
            integer :: s, k, ii, f
            allocate(newidx(max(1, maxval([0, seeds]))), source=0)
            k = 0
            do s = 1, size(newidx)
                if( count(seeds == s) == 0 ) cycle
                k = k + 1
                newidx(s) = k
            end do
            do ii = 1, n
                if( seeds(ii) > 0 ) seeds(ii) = newidx(seeds(ii))
            end do
            do f = 1, size(names)
                if( grp(f) > 0 ) grp(f) = newidx(grp(f))
            end do
        end subroutine compact_states

        ! the low and high ntail tails of each latent direction start one EM each (z<d>lo, z<d>hi)
        subroutine starts_of
            integer :: k0
            allocate(names(2 * size(dirs)))
            allocate(starts(n, 2 * size(dirs)), source=.false.)
            do idir = 1, size(dirs)
                ord = [(i, i=1,n)]
                key = z(rows,idir)
                call hpsort(key, ord)
                do itail = 1, 2
                    k0        = 2 * (idir - 1) + itail
                    names(k0) = 'z'//int2str(dirs(idir))//TAILS(itail)
                    if( itail == 1 )then
                        starts(ord(1:ntail),k0) = .true.
                    else
                        starts(ord(n-ntail+1:n),k0) = .true.
                    endif
                end do
            end do
        end subroutine starts_of

        function int_list( v ) result( str )
            integer, intent(in) :: v(:)
            character(len=:), allocatable :: str
            integer :: k
            str = ''
            do k = 1, size(v)
                str = str//' '//int2str(v(k))
            end do
        end function int_list

        subroutine write_ints( fname, vals )
            character(len=*), intent(in) :: fname
            integer,          intent(in) :: vals(:)
            integer :: fu, io, k
            call fopen(fu, string(fname), status='replace', action='write', iostat=io)
            call fileiochk('site_rank: cannot write '//fname, io)
            do k = 1, size(vals)
                write(fu,'(I0)') vals(k)
            end do
            call fclose(fu)
        end subroutine write_ints

    end subroutine rank

    !> Gram matrices of deviation maps over the hold-out band: within the even half, within the odd half, even by odd
    subroutine dev_gram( self, d, gee, goo, geo )
        class(site_ranker),    intent(in)  :: self
        complex,               intent(in)  :: d(:,:,:,:,:)
        real(dp), allocatable, intent(out) :: gee(:,:), goo(:,:), geo(:,:)
        integer :: a, b, m
        m = size(d,5)
        allocate(gee(m,m), goo(m,m), geo(m,m), source=0._dp)
        do a = 1, m
            do b = 1, m
                geo(a,b) = self%shell_dot(d(:,:,:,1,a), d(:,:,:,2,b), self%kb + RB_MARGIN, self%khi)
                if( b < a ) cycle
                gee(a,b) = self%shell_dot(d(:,:,:,1,a), d(:,:,:,1,b), self%kb + RB_MARGIN, self%khi)
                goo(a,b) = self%shell_dot(d(:,:,:,2,a), d(:,:,:,2,b), self%kb + RB_MARGIN, self%khi)
                gee(b,a) = gee(a,b)
                goo(b,a) = goo(a,b)
            end do
        end do
    end subroutine dev_gram

    subroutine kill( self )
        class(site_ranker), intent(inout) :: self
        if( self%l_exists )then
            call self%wimg%kill
            call self%o%kill
            call self%sy%kill
        endif
        call self%kill_planes
        self%l_exists = .false.
    end subroutine kill


    subroutine new_planes( self, params, build, em_lim, tag )
        use simple_matcher_3Drec,   only: init_rec, prep_imgs4rec, cleanup_rec_buffers
        use simple_matcher_ptcl_io, only: prepimgbatch, ptcl_read_session
        use simple_imgarr_utils,    only: alloc_imgarr, dealloc_imgarr
        class(site_ranker),        intent(inout) :: self
        class(parameters), target, intent(inout) :: params
        class(builder),            intent(inout) :: build
        real,                      intent(in)    :: em_lim
        character(len=*),          intent(in)    :: tag
        type(fplane_type), allocatable :: fdummy(:), fb(:)
        type(image),       allocatable :: crop_imgs(:)
        real,              allocatable :: ones(:,:,:), sdn(:)
        type(ptcl_read_session) :: reads
        type(image) :: mskimg
        integer :: i, j, ip, h, k, l, b1, b2, nrows
        call self%kill_planes
        self%p => params
        !$ call omp_set_max_active_levels(1)
        nrows = build%spproj_field%get_noris()
        self%rows = pack([(i, i=1,nrows)], [(build%spproj_field%get_state(i) > 0 .and. &
            &(build%spproj_field%get_eo(i) == 0 .or. build%spproj_field%get_eo(i) == 1), i=1,nrows)])
        self%n = size(self%rows)
        if( self%n < 2 ) THROW_HARD('no particles with a state and an even/odd half; new_planes')
        self%box = params%box_crop
        self%nh  = self%box / 2 + 1
        self%nyq = self%box / 2
        self%khi = self%nyq - 1
        self%kb  = min(self%nyq - 1, nint(real(self%box) * params%smpd_crop / em_lim))
        allocate(self%eo(self%n), self%eul(3,self%n))
        do i = 1, self%n
            ip = self%rows(i)
            self%eo(i)    = build%spproj_field%get_eo(ip)
            self%eul(:,i) = build%spproj_field%get_euler(ip)
        end do
        write(logfhandle,'(A)') '>>> '//tag//' loading '//int2str(self%n)//' particles at box_crop '//int2str(self%box)
        call self%store%enable(self%n, resident=.true.)
        call init_rec(params, build, MAXIMGBATCHSZ, fdummy, cropped=params%box_crop < params%box)
        if( params%box_crop < params%box ) call alloc_imgarr(nthr_glob, [params%box_crop,params%box_crop,1], &
            &params%smpd_crop, crop_imgs)
        call prepimgbatch(params, build, MAXIMGBATCHSZ)
        call reads%new(params)
        allocate(sdn(self%n), source=0.)
        do b1 = 1, self%n, MAXIMGBATCHSZ
            b2 = min(self%n, b1 + MAXIMGBATCHSZ - 1)
            call reads%read(params, build, self%n, self%rows, [b1,b2])
            !$omp parallel do default(shared) private(i) schedule(static) proc_bind(close)
            do i = b1, b2
                call build%imgbatch(i-b1+1)%norm_noise(build%lmsk, sdn(i))
            end do
            !$omp end parallel do
            if( allocated(fb) ) deallocate(fb)
            allocate(fb(b2-b1+1))
            call prep_imgs4rec(params, build, b2-b1+1, build%imgbatch(:b2-b1+1), self%rows(b1:b2), fb, &
                &crop_imgs=crop_imgs, kfromto=[1,self%nyq], observation_model=.true., whiten=.false.)
            call self%store%store([(i, i=b1,b2)], fb)
        end do
        call reads%kill
        call cleanup_rec_buffers(build, fdummy)
        if( allocated(crop_imgs) ) call dealloc_imgarr(crop_imgs)
        call self%band_table(self%kb, self%nem, self%emhk, self%emsh, self%emw)
        self%nshem = maxval(self%emsh)
        allocate(self%f2s(self%nshem,self%n), self%cw(self%nshem), source=0.)
        do j = 1, self%nem
            self%cw(self%emsh(j)) = self%cw(self%emsh(j)) + self%emw(j)
        end do
        !$omp parallel do default(shared) private(i) schedule(static) proc_bind(close)
        do i = 1, self%n
            if( sdn(i) > 0. ) self%store%held(i)%cmplx_plane = sdn(i) * self%store%held(i)%cmplx_plane
            call band_power(i, self%nem, self%emhk, self%emsh, self%emw, self%f2s)
            self%store%held(i)%cmplx_plane = real(self%store%held(i)%transfer_plane) * self%store%held(i)%cmplx_plane
            deallocate(self%store%held(i)%transfer_plane)
        end do
        !$omp end parallel do
        allocate(self%fsh(self%nh,self%box,self%box), self%fw(self%nh,self%box,self%box))
        do l = 1, self%box
            do k = 1, self%box
                do h = 1, self%nh
                    self%fsh(h,k,l) = min(nint(sqrt(real((h-1)**2 + (k-1-merge(self%box,0,k>self%nyq))**2 + &
                        &(l-1-merge(self%box,0,l>self%nyq))**2))), self%nyq)
                    self%fw(h,k,l)  = merge(1., 2., h == 1 .or. h == self%nh)
                end do
            end do
        end do
        allocate(ones(self%box,self%box,self%box), source=1.)
        call mskimg%new([self%box,self%box,self%box], params%smpd_crop, wthreads=.false.)
        call mskimg%set_rmat(ones, .false.)
        call mskimg%mask3D_soft(params%msk_crop, backgr=0.)
        self%msk3 = mskimg%get_rmat()
        call mskimg%kill

    contains

        subroutine band_power( ii, nn, hk, sh, w, f2 )
            integer, intent(in)    :: ii, nn, hk(:,:), sh(:)
            real,    intent(in)    :: w(:)
            real,    intent(inout) :: f2(:,:)
            integer :: jj
            do jj = 1, nn
                f2(sh(jj),ii) = f2(sh(jj),ii) + w(jj) * abs(self%store%held(ii)%cmplx_plane(hk(1,jj),hk(2,jj)))**2
            end do
        end subroutine band_power

    end subroutine new_planes

    !> the (h,k) of a plane with 3 <= h^2+k^2 <= kmax(kmax+1), their shells (nint radius - 1) and Friedel weights
    subroutine band_table( self, kmax, nn, hk, sh, w )
        class(site_ranker),   intent(in)  :: self
        integer,              intent(in)  :: kmax
        integer,              intent(out) :: nn
        integer, allocatable, intent(out) :: hk(:,:), sh(:)
        real,    allocatable, intent(out) :: w(:)
        integer :: hh, kk, rr, ie
        do ie = 1, 2
            nn = 0
            do kk = lbound(self%store%held(1)%cmplx_plane,2), 0
                do hh = lbound(self%store%held(1)%cmplx_plane,1), ubound(self%store%held(1)%cmplx_plane,1)
                    rr = hh*hh + kk*kk
                    if( rr < 3 .or. rr > kmax*(kmax+1) ) cycle
                    nn = nn + 1
                    if( ie == 1 ) cycle
                    hk(:,nn) = [hh, kk]
                    sh(nn)   = nint(sqrt(real(rr))) - 1
                    w(nn)    = merge(1., 2., kk == 0)
                end do
            end do
            if( ie == 1 ) allocate(hk(2,nn), sh(nn), w(nn))
        end do
    end subroutine band_table

    subroutine shell_fsc( self, x, y, f )
        class(site_ranker), intent(in)  :: self
        complex,            intent(in)  :: x(:,:,:), y(:,:,:)
        real,               intent(out) :: f(0:)
        real(dp) :: sxy(0:self%nyq), sxx(0:self%nyq), syy(0:self%nyq)
        integer  :: h, k, l, sh
        sxy = 0._dp
        sxx = 0._dp
        syy = 0._dp
        do l = 1, self%box
            do k = 1, self%box
                do h = 1, self%nh
                    sh = self%fsh(h,k,l)
                    sxy(sh) = sxy(sh) + self%fw(h,k,l) * (real(real(x(h,k,l)),dp)*real(real(y(h,k,l)),dp) + &
                        &real(aimag(x(h,k,l)),dp)*real(aimag(y(h,k,l)),dp))
                    sxx(sh) = sxx(sh) + self%fw(h,k,l) * real(abs(x(h,k,l)),dp)**2
                    syy(sh) = syy(sh) + self%fw(h,k,l) * real(abs(y(h,k,l)),dp)**2
                end do
            end do
        end do
        f = real(sxy / max(sqrt(sxx*syy), 1.e-30_dp))
    end subroutine shell_fsc

    ! sums over the shells shlo..shhi of x.y, |x|^2 and |y|^2 (Friedel-weighted half lattice)
    function band_sums( self, x, y, shlo, shhi ) result( s )
        class(site_ranker), intent(in) :: self
        complex,            intent(in) :: x(:,:,:), y(:,:,:)
        integer,            intent(in) :: shlo, shhi
        real(dp) :: s(3)
        integer  :: h, k, l, sh
        s = 0._dp
        do l = 1, self%box
            do k = 1, self%box
                do h = 1, self%nh
                    sh = self%fsh(h,k,l)
                    if( sh < shlo .or. sh > shhi ) cycle
                    s(1) = s(1) + self%fw(h,k,l) * (real(real(x(h,k,l)),dp)*real(real(y(h,k,l)),dp) + &
                        &real(aimag(x(h,k,l)),dp)*real(aimag(y(h,k,l)),dp))
                    s(2) = s(2) + self%fw(h,k,l) * real(abs(x(h,k,l)),dp)**2
                    s(3) = s(3) + self%fw(h,k,l) * real(abs(y(h,k,l)),dp)**2
                end do
            end do
        end do
    end function band_sums

    real(dp) function shell_dot( self, x, y, shlo, shhi )
        class(site_ranker), intent(in) :: self
        complex,            intent(in) :: x(:,:,:), y(:,:,:)
        integer,            intent(in) :: shlo, shhi
        real(dp) :: s(3)
        s = self%band_sums(x, y, shlo, shhi)
        shell_dot = s(1)
    end function shell_dot

    real function shell_corr( self, x, y, shlo, shhi )
        class(site_ranker), intent(in) :: self
        complex,            intent(in) :: x(:,:,:), y(:,:,:)
        integer,            intent(in) :: shlo, shhi
        real(dp) :: s(3)
        s = self%band_sums(x, y, shlo, shhi)
        shell_corr = real(s(1) / max(sqrt(s(2)*s(3)), 1.e-30_dp))
    end function shell_corr

    subroutine kill_planes( self )
        class(site_ranker), intent(inout) :: self
        call self%store%kill
        if( allocated(self%rows) ) deallocate(self%rows, self%eo, self%eul)
        if( allocated(self%fsh)  ) deallocate(self%fsh, self%fw)
        if( allocated(self%msk3) ) deallocate(self%msk3)
        if( allocated(self%emhk) ) deallocate(self%emhk, self%emsh, self%emw, self%f2s, self%cw)
        self%p => null()
        self%n   = 0
        self%nem = 0
    end subroutine kill_planes

    function sym_rots( self ) result( rot )
        class(site_ranker), intent(inout) :: self
        real, allocatable :: rot(:,:,:,:)
        real    :: es(3)
        integer :: i, is, nsym
        nsym = self%sy%get_nsym()
        allocate(rot(3,3,nsym,self%n))
        do i = 1, self%n
            call self%o%set_euler(self%eul(:,i))
            rot(:,:,1,i) = self%o%get_mat()
            do is = 2, nsym
                call self%sy%apply(self%eul(:,i), is, es)
                call self%o%set_euler(es)
                rot(:,:,is,i) = self%o%get_mat()
            end do
        end do
    end function sym_rots

    ! effective independent coefficients of the hold-out band inside the site mask m (on the planes' box, times the sphere)
    real function mask_neff( m, shlo, shhi )
        real,    intent(in) :: m(:,:,:)
        integer, intent(in) :: shlo, shhi
        real(dp) :: s2, s4
        integer  :: h, k, l, hh, kk, ll, sh, box, nyq, nband
        box   = size(m,1)
        s2    = sum(real(m,dp)**2)
        s4    = sum(real(m,dp)**4)
        nyq   = box / 2
        nband = 0
        do l = 1, box
            ll = l - 1 - merge(box, 0, l > nyq)
            do k = 1, box
                kk = k - 1 - merge(box, 0, k > nyq)
                do h = 1, box
                    hh = h - 1 - merge(box, 0, h > nyq)
                    sh = min(nint(sqrt(real(hh*hh + kk*kk + ll*ll))), nyq)
                    if( sh >= shlo .and. sh <= shhi ) nband = nband + 1
                end do
            end do
        end do
        mask_neff = real(0.5_dp * real(nband,dp) * s2 * s2 / max(s4, 1.e-30_dp) / real(box,dp)**3)
    end function mask_neff

    ! assigns every row to its best alive pole (to the rest below posterior 0.5 when l_rest); the smallest bucket under
    ! minseed is dropped and the assignment repeated; plab maps the poles to their seed states (0 = dropped)
    subroutine seed_poles( gpost, minseed, l_rest, seeds, plab )
        real(dp),             intent(in)  :: gpost(:,:)
        integer,              intent(in)  :: minseed
        logical,              intent(in)  :: l_rest
        integer, allocatable, intent(out) :: seeds(:), plab(:)
        integer, allocatable :: cnt(:)
        logical, allocatable :: alive(:)
        logical :: lrest
        integer :: n, np, i, a
        n  = size(gpost,1)
        np = size(gpost,2)
        allocate(seeds(n))
        allocate(alive(np), source=.true.)
        lrest = l_rest
        do
            do i = 1, n
                seeds(i) = np + 1
                if( .not. any(alive) ) cycle
                a = maxloc(gpost(i,:), dim=1, mask=alive)
                if( .not. lrest .or. gpost(i,a) >= 0.5_dp ) seeds(i) = a
            end do
            cnt = [(count(seeds == a), a=1,np+1)]
            if( count(alive) + merge(1, 0, lrest) <= 1 ) exit
            a = minloc(cnt, dim=1, mask=[alive, lrest])
            if( cnt(a) >= minseed ) exit
            if( a > np )then
                lrest = .false.
            else
                alive(a) = .false.
            endif
        end do
        allocate(plab(np+1), source=0)
        do a = 1, np
            if( alive(a) ) plab(a) = maxval(plab) + 1
        end do
        if( any(seeds == np + 1) ) plab(np+1) = maxval(plab) + 1
        seeds = plab(seeds)
        plab  = plab(1:np)
    end subroutine seed_poles

    ! cross-half correlation of deviation map a's even half with map b's odd half, from the hold-out-band Gram matrices
    real function gram_corr( gee, goo, geo, a, b )
        real(dp), intent(in) :: gee(:,:), goo(:,:), geo(:,:)
        integer,  intent(in) :: a, b
        gram_corr = real(geo(a,b) / max(sqrt(gee(a,a) * goo(b,b)), 1.e-300_dp))
    end function gram_corr

    ! an endpoint is accepted when its cross-half deviation correlation is HALVES_KSIG Fisher SEs above zero; two accepted
    ! endpoints are one pole when their posteriors correlate >= 0.5; groups merge closest (deviation correlation) first when every
    ! cross pair is such a pair; a pole's strength is its endpoints' self z; l_ok vetoes endpoints
    subroutine merge_poles( gee, goo, geo, neff, posts, minseed, l_ok, grp, seeds, zself )
        real(dp),             intent(in)  :: gee(:,:), goo(:,:), geo(:,:)
        real,                 intent(in)  :: neff, posts(:,:)
        integer,              intent(in)  :: minseed
        logical,              intent(in)  :: l_ok(:)
        integer, allocatable, intent(out) :: grp(:), seeds(:)
        real,    allocatable, intent(out) :: zself(:)
        real(dp),   allocatable :: gpost(:,:)
        real,       allocatable :: rho(:,:)
        integer,    allocatable :: lab(:), plab(:)
        logical,    allocatable :: acc(:), same(:,:)
        real    :: best
        integer :: ne, n, a, b, ba, bb, npole, i, j
        logical :: l_all
        ne = size(gee,1)
        n  = size(posts,1)
        allocate(zself(ne), rho(ne,ne), acc(ne), same(ne,ne))
        rho   = 0.
        same  = .false.
        do a = 1, ne
            zself(a) = fisher_z(gram_corr(gee, goo, geo, a, a), neff)
        end do
        acc = zself >= HALVES_KSIG .and. l_ok
        do a = 1, ne
            do b = a + 1, ne
                if( .not. (acc(a) .and. acc(b)) ) cycle
                rho(a,b) = 0.5 * (gram_corr(gee, goo, geo, a, b) + gram_corr(gee, goo, geo, b, a)) / &
                    &sqrt(max(gram_corr(gee, goo, geo, a, a) * gram_corr(gee, goo, geo, b, b), 1.e-12))
                rho(b,a) = rho(a,b)
                same(a,b) = pearsn_serial_8(n, real(posts(:,a),dp), real(posts(:,b),dp)) >= 0.5
                same(b,a) = same(a,b)
            end do
        end do
        lab = [(a, a=1,ne)]
        where( .not. acc ) lab = 0
        do
            best = -huge(best)
            ba   = 0
            bb   = 0
            do a = 1, ne
                do b = a + 1, ne
                    if( .not. same(a,b) .or. lab(a) == 0 .or. lab(b) == 0 .or. lab(a) == lab(b) ) cycle
                    if( rho(a,b) <= best ) cycle
                    l_all = .true.
                    do i = 1, ne
                        do j = 1, ne
                            if( lab(i) == lab(a) .and. lab(j) == lab(b) ) l_all = l_all .and. same(i,j)
                        end do
                    end do
                    if( .not. l_all ) cycle
                    best = rho(a,b)
                    ba   = a
                    bb   = b
                end do
            end do
            if( ba == 0 ) exit
            where( lab == lab(bb) ) lab = lab(ba)
        end do
        allocate(grp(ne), source=0)
        npole = 0
        do a = 1, ne
            if( lab(a) == 0 .or. grp(a) > 0 ) cycle
            npole = npole + 1
            where( lab == lab(a) ) grp = npole
        end do
        allocate(seeds(n), source=0)
        if( npole == 0 ) return
        gpost = pole_means(posts, grp, npole)
        call seed_poles(gpost, minseed, .true., seeds, plab)
        do a = 1, ne
            if( grp(a) > 0 ) grp(a) = plab(grp(a))
        end do

    end subroutine merge_poles

    pure subroutine plane_cell( r, h, k, nyq, box, c1, c2, cnj )
        real,    intent(in)  :: r(3,3)
        integer, intent(in)  :: h, k, nyq, box
        integer, intent(out) :: c1(3), c2(3)
        logical, intent(out) :: cnj
        integer :: p(3)
        p   = nint(real(h) * r(1,:) + real(k) * r(2,:))
        cnj = p(1) < 0
        if( cnj ) p = -p
        c1  = 0
        c2  = 0
        if( any(abs(p) >= nyq) ) return
        c1 = [p(1) + 1, modulo(p(2), box) + 1, modulo(p(3), box) + 1]
        if( p(1) == 0 ) c2 = [1, modulo(-p(2), box) + 1, modulo(-p(3), box) + 1]
    end subroutine plane_cell

    ! the mean posterior of each pole's endpoints: column g averages posts over the endpoints with grp == g
    function pole_means( posts, grp, np ) result( gm )
        real,    intent(in) :: posts(:,:)
        integer, intent(in) :: grp(:), np
        real(dp), allocatable :: gm(:,:)
        integer :: a
        allocate(gm(size(posts,1),np), source=0._dp)
        do a = 1, size(grp)
            if( grp(a) < 1 .or. grp(a) > np ) cycle
            gm(:,grp(a)) = gm(:,grp(a)) + real(posts(:,a),dp) / real(count(grp == grp(a)),dp)
        end do
    end function pole_means

end module simple_site_rank
