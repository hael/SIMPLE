!@descr: flex_pca latent targets and basis rotations for state placement
module simple_flex_pca_targets
use simple_core_module_api, only: dp, dtiny, logfhandle
use simple_srch_sort_loc,   only: scores2order_stable
use simple_kd_tree,         only: kd_tree, knn_table
use simple_linalg,          only: matinv
use simple_kmeans,          only: kmeans
use simple_kcenter,         only: kcenter
implicit none
private
#include "simple_local_flags.inc"

public :: diffusion_kcenter_targets, kmeans_latent_targets
public :: component_reliability_proxy, orth_block

contains

    !> Manifold-covering state targets by diffusion-map k-center: k-means misses sparse states and a 1-D path
    !! merges branches, while greedy farthest-point on the diffusion embedding covers any shape. Reliability
    !! weighting is essential: the largest-eigenvalue component is typically the worst measured.
    subroutine diffusion_kcenter_targets( z, nptcls, ncomp, nstates, wcomp, rho, centroids, ok )
        integer,  intent(in)  :: nptcls, ncomp, nstates
        real(dp), intent(in)  :: z(nptcls,ncomp), wcomp(ncomp), rho(ncomp)
        real(dp), intent(out) :: centroids(ncomp,nstates)
        logical,  intent(out) :: ok
        integer,  parameter   :: NNODE_MAX = 20000 ! graph nodes; kd-tree kNN keeps this affordable
        integer,  parameter   :: KNN       = 24    ! neighbours per node in the affinity graph
        integer,  parameter   :: NDIFF     = 2     ! non-trivial diffusion coordinates retained
        integer,  parameter   :: NPOW      = 300   ! orthogonal-iteration sweeps
        real(dp), parameter   :: RHO_FLOOR = 0.1d0
        real,     allocatable :: feats(:,:)
        integer,  allocatable :: nodes(:), er(:), ec(:), sel(:), cell(:), ccnt(:)
        real(dp), allocatable :: ev(:), sig(:), qdeg(:), ddeg(:), V(:,:), W(:,:), lam(:)
        real(dp), allocatable :: psi(:,:), rw(:), zbar(:), sdv(:)
        type(kd_tree)   :: tree
        type(knn_table) :: knntab
        type(kcenter)   :: kc
        real(dp)        :: d2, s, nrm, wk1
        integer         :: nnode, i, j, q, e, nedge, it, m, c, ni
        ok = .false.
        if( nstates < 2 .or. nptcls < 100 ) return
        nnode = min(nptcls, NNODE_MAX)
        if( nnode <= KNN + 2 ) return
        m = NDIFF + 1 ! + the trivial eigenvector
        allocate(nodes(nnode), rw(ncomp), zbar(ncomp), sdv(ncomp))
        ! deterministic stride subsample: it already carries the data's density, and is reproducible run to run
        do i = 1, nnode
            nodes(i) = 1 + int(real(i-1,dp)*real(nptcls-1,dp)/real(max(1,nnode-1),dp))
        end do
        do q = 1, ncomp
            zbar(q) = sum(z(:,q)) / real(nptcls,dp)
            sdv(q)  = sqrt(max(sum((z(:,q)-zbar(q))**2)/real(nptcls,dp), DTINY))
        end do
        s = maxval(rho)
        if( s <= DTINY ) s = 1.d0
        do q = 1, ncomp
            ! wcomp is 1/var per component, so sqrt(wcomp) ALREADY carries the 1/sd standardisation.
            ! Dividing by sdv again standardises twice and flattens the geometry the graph reads.
            rw(q) = sqrt(max(wcomp(q),0.d0)) * max(rho(q)/s, RHO_FLOOR)
        end do
        allocate(feats(ncomp,nnode))
        do i = 1, nnode
            do q = 1, ncomp
                feats(q,i) = real((z(nodes(i),q) - zbar(q)) * rw(q))
            end do
        end do
        call tree%build(feats)
        call tree%query_all(feats, KNN, knntab)
        ! self-tuning bandwidth: sigma_i is the K-th neighbour distance, so affinity adapts to local density
        allocate(sig(nnode))
        do i = 1, nnode
            sig(i) = sqrt(max(real(knntab%distance2(KNN,i),dp), DTINY))
        end do
        nedge = 2*nnode*KNN
        allocate(er(nedge), ec(nedge), ev(nedge))
        e = 0
        do i = 1, nnode
            do j = 1, KNN
                ni = knntab%neighbor(j,i)
                if( ni < 1 .or. ni > nnode .or. ni == i ) cycle
                d2 = real(knntab%distance2(j,i),dp)
                s  = exp(-d2/max(sig(i)*sig(ni), DTINY))
                e = e + 1; er(e) = i;  ec(e) = ni; ev(e) = s
                e = e + 1; er(e) = ni; ec(e) = i;  ev(e) = s
            end do
        end do
        nedge = e
        if( nedge < nnode ) return
        ! alpha = 1 (Laplace-Beltrami): divide out the sampling density so the embedding reflects manifold
        ! GEOMETRY, not how heavily each region is populated -- the exact failure mode of k-means here.
        allocate(qdeg(nnode), source=0.d0)
        do e = 1, nedge
            qdeg(er(e)) = qdeg(er(e)) + ev(e)
        end do
        do e = 1, nedge
            ev(e) = ev(e) / max(qdeg(er(e))*qdeg(ec(e)), DTINY)
        end do
        allocate(ddeg(nnode), source=0.d0)
        do e = 1, nedge
            ddeg(er(e)) = ddeg(er(e)) + ev(e)
        end do
        do i = 1, nnode
            ddeg(i) = 1.d0 / sqrt(max(ddeg(i), DTINY))
        end do
        do e = 1, nedge
            ev(e) = ev(e) * ddeg(er(e)) * ddeg(ec(e)) ! S = D^-1/2 W D^-1/2, symmetric
        end do
        ! leading eigenvectors of S by orthogonal iteration (deterministic start)
        allocate(V(nnode,m), W(nnode,m), lam(m))
        do j = 1, m
            do i = 1, nnode
                V(i,j) = sin(real(i*j,dp)*0.7717d0) + 0.1d0*real(j,dp)
            end do
        end do
        call orth_block(V, nnode, m)
        do it = 1, NPOW
            W = 0.d0
            do e = 1, nedge
                do j = 1, m
                    W(er(e),j) = W(er(e),j) + ev(e)*V(ec(e),j)
                end do
            end do
            V = W
            call orth_block(V, nnode, m)
        end do
        W = 0.d0
        do e = 1, nedge
            do j = 1, m
                W(er(e),j) = W(er(e),j) + ev(e)*V(ec(e),j)
            end do
        end do
        do j = 1, m
            lam(j) = sum(V(:,j)*W(:,j))
        end do
        call sort_block_desc(V, lam, nnode, m)
        ! psi = D^-1/2 V, dropping the trivial leading eigenvector; the 1/sqrt(1-lambda) commute-time
        ! scaling puts Euclidean distance on the diffusion metric, which is what makes k-center meaningful.
        allocate(psi(nnode,NDIFF))
        wk1 = 1.d0 / sqrt(max(1.d0 - min(lam(2), 1.d0-1.d-9), 1.d-9))
        do j = 1, NDIFF
            s = 1.d0 / sqrt(max(1.d0 - min(lam(j+1), 1.d0-1.d-9), 1.d-9))
            nrm = sqrt(max(sum((V(:,j+1)*ddeg)**2), DTINY))
            do i = 1, nnode
                psi(i,j) = V(i,j+1)*ddeg(i)/nrm * (s/wk1)
            end do
        end do
        ! greedy k-center (simple_kcenter): seed farthest from the centroid, then farthest from everything
        ! chosen -- coverage. Each node takes the nearest selected node's CELL; the target is the cell's mean
        ! RAW latent, which regresses the RIM nodes k-center picks by design back onto the state they cover.
        allocate(sel(nstates), cell(nnode), ccnt(nstates), source=0)
        call kc%new(psi, nstates)
        call kc%cluster(sel, cell)
        call kc%kill
        centroids = 0.d0
        do i = 1, nnode
            c = cell(i)
            ccnt(c) = ccnt(c) + 1
            centroids(:,c) = centroids(:,c) + z(nodes(i),:)
        end do
        do c = 1, nstates
            if( ccnt(c) > 0 )then
                centroids(:,c) = centroids(:,c) / real(ccnt(c),dp)
            else
                centroids(:,c) = z(nodes(sel(c)),:) ! degenerate cell: keep the node itself
            endif
        end do
        write(logfhandle,'(A,I0,A,I0)') '>>> FLEX_PCA diffusion cell occupancy: min=',minval(ccnt), &
            &' max=',maxval(ccnt)
        write(logfhandle,'(A,I0,A,I0,A,F7.4,A,F7.4)') '>>> FLEX_PCA diffusion k-center: nodes=',nnode, &
            &' knn=',KNN,' lambda2=',lam(2),' lambda3=',lam(3)
        ok = .true.
        call tree%kill; call knntab%kill
        deallocate(feats, nodes, er, ec, ev, sig, qdeg, ddeg, V, W, lam, psi, sel, rw, zbar, sdv, cell, ccnt)
    end subroutine diffusion_kcenter_targets

    !> Deterministic k-means (simple_kmeans) in the SAME wcomp metric the state weights use, so placement and
    !! weighting agree: seeded at the particle nearest the latent mean, then farthest-point, no RNG.
    !! Targets come ordered by decreasing population.
    subroutine kmeans_latent_targets( z, nptcls, ncomp, nstates, wcomp, centroids )
        integer,  intent(in)  :: nptcls, ncomp, nstates
        real(dp), intent(in)  :: z(nptcls,ncomp), wcomp(ncomp)
        real(dp), intent(out) :: centroids(ncomp,nstates)
        integer, parameter   :: MAXIT = 50
        integer, allocatable :: labels(:)
        type(kmeans) :: km
        allocate(labels(nptcls))
        call km%new(z, nstates, wdim=wcomp, maxits=MAXIT)
        call km%cluster(labels, centroids)
        write(logfhandle,'(A,I0,A,I0)') '>>> FLEX_PCA k-means iterations=',km%get_niters(), &
            &'  reassigned on last pass=',km%get_nchanged()
        call km%kill
        deallocate(labels)
    end subroutine kmeans_latent_targets

    !> Reliability proxy from a cached embedding: observed spread over mean posterior variance, mapped
    !! through r/(1+r) onto the split-half rho scale. Posterior variances are stride-sampled.
    subroutine component_reliability_proxy( z, precision, nptcls, ncomp, rho )
        integer,  intent(in)  :: nptcls, ncomp
        real(dp), intent(in)  :: z(nptcls,ncomp), precision(ncomp,ncomp,nptcls)
        real(dp), intent(out) :: rho(ncomp)
        integer,  parameter   :: NSAMPLE = 2000
        real(dp), allocatable :: cfull(:,:), pvar(:)
        real(dp) :: zbar, spread, ratio
        integer  :: i, q, errflg, stride, nused
        allocate(cfull(ncomp,ncomp), pvar(ncomp), source=0.d0)
        stride = max(1, nptcls/NSAMPLE)
        nused  = 0
        do i = 1, nptcls, stride
            call matinv(precision(:,:,i), cfull, ncomp, errflg)
            if( errflg /= 0 ) cycle
            do q = 1, ncomp
                pvar(q) = pvar(q) + max(cfull(q,q), 0.d0)
            end do
            nused = nused + 1
        end do
        if( nused > 0 ) pvar = pvar / real(nused,dp)
        do q = 1, ncomp
            zbar   = sum(z(:,q)) / real(nptcls,dp)
            spread = sum((z(:,q)-zbar)**2) / real(nptcls,dp)
            ratio  = spread / max(pvar(q), DTINY)
            rho(q) = ratio / (1.d0 + ratio)
        end do
        deallocate(cfull, pvar)
    end subroutine component_reliability_proxy

    subroutine orth_block( V, n, m )
        integer,  intent(in)    :: n, m
        real(dp), intent(inout) :: V(n,m)
        real(dp) :: dot, nrm
        integer  :: j, k
        do j = 1, m
            do k = 1, j-1
                dot = sum(V(:,k)*V(:,j))
                V(:,j) = V(:,j) - dot*V(:,k)
            end do
            nrm = sqrt(max(sum(V(:,j)**2), DTINY))
            V(:,j) = V(:,j) / nrm
        end do
    end subroutine orth_block

    !> eigenpairs (@p lam, the columns of @p V) in decreasing eigenvalue order; equal eigenvalues keep
    !! their order
    subroutine sort_block_desc( V, lam, n, m )
        integer,  intent(in)    :: n, m
        real(dp), intent(inout) :: V(n,m), lam(m)
        integer :: order(m)
        order = scores2order_stable(lam)
        lam   = lam(order)
        V     = V(:,order)
    end subroutine sort_block_desc

end module simple_flex_pca_targets
