!@descr: flex_pca state weights: the mixture weights over the leading latent components, or along one of them
module simple_flex_pca_weights
use simple_core_module_api,  only: dp, dtiny, logfhandle, simple_exception
use simple_flex_pca_records, only: flex_latent, flex_state_set
use simple_srch_sort_loc,    only: hpsort
use simple_flex_pca_gmm,     only: gmm_state_weights, gmm_auto_state_weights
use simple_flex_pca_targets, only: diffusion_kcenter_targets, kmeans_latent_targets
implicit none
private
#include "simple_local_flags.inc"

public :: build_covariance_state_weights

contains

    !> State weights over the leading nkern latent components: place nstates targets (diffusion k-centers,
    !! else k-means), then the mixture weights of simple_flex_pca_gmm; axis >= 1 clusters along that component alone.
    subroutine build_covariance_state_weights( latent, nkern, axis, min_neff, states, macro_in, macro_resp )
        type(flex_latent),    intent(in)    :: latent !< z and (when allocated) comp_rho
        type(flex_state_set), intent(inout) :: states !< nstates in: the requested count; weights, targets, bandwidths, neff, labels out
        integer,              intent(in)    :: nkern, axis, min_neff
        ! macro-cluster label per particle from the latent deconvolution's mixture; replaces GMM AUTO's discovery fit
        integer, optional, intent(in) :: macro_in(:)
        !> the mixture's responsibilities (particle, component): the delivered weights become soft
        real(dp), optional, intent(in) :: macro_resp(:,:)
        real(dp), allocatable :: wcomp(:), tcen(:,:)
        integer,  allocatable :: occ(:)
        real(dp) :: d2, best, zspread
        integer  :: nptcls, ncomp, nstates, nk, i, q, state, best_state, nfed, occmax, nunassigned
        logical  :: l_diffuse
        nptcls  = size(latent%z,1)
        ncomp   = size(latent%z,2)
        nstates = states%nstates
        if( allocated(states%weights) )    deallocate(states%weights)
        if( allocated(states%targets) )    deallocate(states%targets)
        if( allocated(states%bandwidths) ) deallocate(states%bandwidths)
        if( allocated(states%neff) )       deallocate(states%neff)
        if( allocated(states%labels) )     deallocate(states%labels)
        nk = max(1, min(ncomp, nkern))
        allocate(wcomp(nk), tcen(nk,nstates))
        wcomp = 1.d0
        ! STANDARDIZED PLACEMENT. Eigenvalue weighting would concentrate every target along the
        ! highest-variance components, which are not the conformational ones.
        do q = 1, nk
            zspread = sum(latent%z(:,q)) / real(nptcls,dp)
            d2      = sum((latent%z(:,q) - zspread)**2) / real(nptcls,dp)
            wcomp(q) = 1.d0 / max(d2, DTINY)
        end do
        wcomp = wcomp * real(nk,dp) / sum(wcomp) ! keep the metric's overall scale
        write(logfhandle,'(A)') '>>> FLEX_PCA state placement metric: standardized (1/var per component)'
        ! degeneracy guard, in the same metric the targets are placed in
        zspread = 0.d0
        do q = 1, nk
            zspread = zspread + wcomp(q)*(maxval(latent%z(:,q)) - minval(latent%z(:,q)))**2
        end do
        if( sqrt(zspread) <= sqrt(DTINY) ) &
            &THROW_HARD('flex_pca latent embedding has zero spread; embedding collapsed')
        if( nk < ncomp ) write(logfhandle,'(A,I0,A,I0,A)') '>>> FLEX_PCA state stage restricted to the leading ',nk, &
            &' of ',ncomp,' latent components'
        allocate(states%weights(nptcls,nstates), states%targets(ncomp,nstates), states%bandwidths(nstates), states%neff(nstates), states%labels(nptcls))
        if( axis >= 1 )then
            if( axis > nk ) THROW_HARD('flex_pca state_axis exceeds the retained component count nkern')
            call axis_mixture_weights(latent%z, axis, states)
        else
            ! Diffusion k-center handles a continuous reaction coordinate and branched compositional states with the
            ! same constants, because a curve is a degenerate graph; k-means when its graph cannot be built.
            l_diffuse = .false.
            if( allocated(latent%comp_rho) ) call diffusion_kcenter_targets(latent%z(:,1:nk), nptcls, nk, nstates, wcomp, &
                &latent%comp_rho(1:nk), tcen, l_diffuse)
            if( l_diffuse )then
                write(logfhandle,'(A,I0,A,I0)') '>>> FLEX_PCA state targets: diffusion k-center over ', &
                    &nk,' components, points=',nstates
            else
                call kmeans_latent_targets(latent%z(:,1:nk), nptcls, nk, nstates, wcomp, tcen)
                write(logfhandle,'(A,I0,A,I0)') '>>> FLEX_PCA state targets: k-means over ',nk, &
                    &' components, k=',nstates
            endif
            ! the nearest-target partition: what is delivered when the mixture below cannot be fitted
            states%weights = 0.
            !$omp parallel do default(shared) private(i,state,best_state,best,d2) schedule(static)
            do i = 1, nptcls
                best_state = 1
                best       = huge(0.d0)
                do state = 1, nstates
                    d2 = sum(wcomp(:)*(latent%z(i,1:nk) - tcen(:,state))**2)
                    if( d2 < best )then
                        best       = d2
                        best_state = state
                    endif
                end do
                states%weights(i,best_state) = 1.
            end do
            !$omp end parallel do
            do state = 1, nstates
                states%neff(state)       = real(count(states%weights(:,state) > 0.))
                states%bandwidths(state) = 0.
            end do
            ! Hierarchical placement (nstates >= 3): detect discrete islands vs continuum in the mixture itself
            ! and give each its own share of the budget.
            if( nstates >= 3 )then
                call gmm_auto_state_weights(latent%z, nptcls, ncomp, nk, nstates, tcen, wcomp, min_neff, states%weights, &
                    &states%neff, states%bandwidths, states%labels, macro_in=macro_in, macro_resp=macro_resp)
            else
                call gmm_state_weights(latent%z, nptcls, ncomp, nk, nstates, tcen, wcomp, states%weights, states%neff, &
                    &states%bandwidths, states%labels)
            endif
            ! targets is reported over the FULL component set for the manifest; tcen holds the FITTED means
            do state = 1, nstates
                states%targets(1:nk,state) = real(tcen(:,state))
                do q = nk+1, ncomp
                    states%targets(q,state) = real(sum(latent%z(:,q)) / real(nptcls,dp))
                end do
            end do
        endif
        ! argmax weight, 0 without weight in any state. Defaulting to state 1 would pile the unassigned
        ! onto the first state and fake a concentration failure.
        nunassigned = 0
        do i = 1, nptcls
            best_state = 0
            best = 0.d0
            do state = 1, nstates
                if( real(states%weights(i,state),dp) > best )then
                    best = real(states%weights(i,state),dp)
                    best_state = state
                endif
            end do
            states%labels(i) = best_state
            if( best_state == 0 ) nunassigned = nunassigned + 1
        end do
        allocate(occ(nstates), source=0)
        do i = 1, nptcls
            if( states%labels(i) >= 1 ) occ(states%labels(i)) = occ(states%labels(i)) + 1
        end do
        occmax = maxval(occ)
        nfed   = count(occ > 100)
        write(logfhandle,'(A,F6.2,A,I0,A,I0)') '>>> FLEX_PCA state occupancy (of assigned): max=', &
            &100.0*real(occmax)/real(max(nptcls-nunassigned,1)),'%  states with >100 particles=',nfed,' of ',nstates
        write(logfhandle,'(A,I0,A,F6.2,A)') '>>> FLEX_PCA without weight in any state: ',nunassigned, &
            &' particles (',100.0*real(nunassigned)/real(max(nptcls,1)),'%) -- these contribute to no state map'
        do state = 1, nstates
            write(logfhandle,'(A,I3,A,I9,A,F10.1,A,ES11.3,A,F7.3)') '>>>   state=',state,'  particles=',occ(state), &
                &'  neff=',states%neff(state),'  bandwidth=',states%bandwidths(state),'  frac_in_support=', &
                &real(count(states%weights(:,state) > 0.))/real(max(nptcls,1))
        end do
        call flush(logfhandle)
        deallocate(wcomp, tcen, occ)
    end subroutine build_covariance_state_weights

    !> States along ONE latent component: a tied-variance Gaussian mixture of nstates components on that
    !! coordinate, started at the means of equal-occupancy slices; its responsibilities are the weights.
    subroutine axis_mixture_weights( z, axis, states )
        real(dp),             intent(in)    :: z(:,:)
        integer,              intent(in)    :: axis
        type(flex_state_set), intent(inout) :: states
        real,     allocatable :: sorted(:)
        real(dp), allocatable :: z1(:,:), tcen(:,:)
        real(dp) :: wcomp(1), zbar, zvar, wsum
        integer  :: nptcls, nstates, i, q, state, lo, hi
        nptcls  = size(z,1)
        nstates = states%nstates
        allocate(z1(nptcls,1), tcen(1,nstates), sorted(nptcls))
        z1(:,1) = z(:,axis)
        zbar    = sum(z1(:,1)) / real(nptcls,dp)
        zvar    = sum((z1(:,1) - zbar)**2) / real(nptcls,dp)
        if( zvar <= DTINY ) THROW_HARD('flex_pca state axis has zero range; embedding collapsed')
        wcomp(1) = 1.d0 / zvar
        sorted   = real(z1(:,1))
        call hpsort(sorted)
        do state = 1, nstates
            lo = ((state-1)*nptcls)/nstates + 1
            hi = max(lo, (state*nptcls)/nstates)
            tcen(1,state) = sum(real(sorted(lo:hi),dp)) / real(hi - lo + 1,dp)
        end do
        ! the nearest-target partition: what is delivered when the mixture below cannot be fitted
        states%weights = 0.
        do i = 1, nptcls
            state = minloc(abs(z1(i,1) - tcen(1,:)), dim=1)
            states%weights(i,state) = 1.
        end do
        do state = 1, nstates
            states%neff(state)       = real(count(states%weights(:,state) > 0.))
            states%bandwidths(state) = 0.
        end do
        call gmm_state_weights(z1, nptcls, 1, 1, nstates, tcen, wcomp, states%weights, states%neff, &
            &states%bandwidths, states%labels, respawn=.false.)
        ! targets over the full component set: each state's weighted mean latent
        do state = 1, nstates
            wsum = sum(real(states%weights(:,state),dp))
            do q = 1, size(z,2)
                states%targets(q,state) = real(sum(real(states%weights(:,state),dp)*z(:,q)) / max(wsum, DTINY))
            end do
        end do
        write(logfhandle,'(A,I0,A,I0)') '>>> FLEX_PCA state targets: Gaussian mixture along z', axis, ', components=', nstates
        deallocate(z1, tcen, sorted)
    end subroutine axis_mixture_weights

end module simple_flex_pca_weights
