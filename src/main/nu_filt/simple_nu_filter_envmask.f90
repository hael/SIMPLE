!@descr: NU evidence segmentation and soft coarsening of the matching cutoff field
submodule (simple_nu_filter) simple_nu_filter_envmask
implicit none
#include "simple_local_flags.inc"

contains

    module subroutine segment_nu_evidence( even, odd, nsigma, lp, density, core, dilated, signal, valid, base_support )
        use simple_defs_nu_filter, only: NU_ENV_MIN_NULL_VOXELS, NU_ENV_MIN_NULL_FRACTION
        class(image),              intent(in)  :: even, odd, density, core, dilated
        real,                      intent(in)  :: nsigma, lp
        logical,      allocatable, intent(out) :: signal(:,:,:)
        logical,                   intent(out) :: valid
        class(image), optional,    intent(in)  :: base_support
        real(kind=c_float), pointer     :: e(:,:,:), o(:,:,:), env(:,:,:), c(:,:,:), dil(:,:,:), support(:,:,:)
        real,               allocatable :: full(:,:,:), tmp(:,:,:), margin(:), solvent(:)
        logical,            allocatable :: domain(:), null_voxels(:)
        integer :: i, j, k, v, n_null, n_domain
        real    :: med, scale
        if( .not. allocated(raw_dmats_mask) ) THROW_HARD('NU evidence needs the raw bank costs')
        call even%get_rmat_ptr(e)
        call odd%get_rmat_ptr(o)
        if( present(base_support) )then
            if( any(base_support%get_ldim() /= ldim) .or. abs(base_support%get_smpd()-smpd) > TINY .or. base_support%is_ft() ) &
                &THROW_HARD('NU null calibration needs the base solve window at the half-pair sampling')
            call base_support%get_rmat_ptr(support)
            call density%get_rmat_ptr(env)
            call core%get_rmat_ptr(c)
            call dilated%get_rmat_ptr(dil)
        endif
        allocate(domain(n_nu_mask), null_voxels(n_nu_mask))
        allocate(full(ldim(1),ldim(2),ldim(3)), source=0.)
        !$omp parallel do schedule(static) default(shared) private(v,i,j,k) proc_bind(close)
        do v = 1, n_nu_mask
            i = nu_mask_vox(1,v)
            j = nu_mask_vox(2,v)
            k = nu_mask_vox(3,v)
            ! Spherical bootstrap: the observed support is the solvent-majority mixture.
            domain(v) = e(i,j,k) /= 0. .or. o(i,j,k) /= 0.
            null_voxels(v) = domain(v)
            if( present(base_support) )then
                domain(v) = domain(v) .and. env(i,j,k) >= 0.5
                null_voxels(v) = domain(v) .and. c(i,j,k) < 0.5 .and. dil(i,j,k) >= 0.5 .and. support(i,j,k) >= 0.999
            endif
            full(i,j,k) = raw_dmats_mask(v,1) - minval(raw_dmats_mask(v,:))
        enddo
        !$omp end parallel do
        n_null   = count(null_voxels)
        n_domain = count(domain)
        valid = .false.
        if( n_null == 0 ) return
        if( present(base_support) )then
            if( n_null < NU_ENV_MIN_NULL_VOXELS .or. real(n_null) < NU_ENV_MIN_NULL_FRACTION * real(n_domain) ) return
        endif
        ! Smooth the raw improvement once, so all candidate costs contribute on the same spatial scale.
        allocate(tmp(ldim(1),ldim(2),ldim(3)))
        call smooth_nu_objective(full, tmp, lp)
        call release_nu_smooth_norm()
        allocate(margin(n_nu_mask))
        call pack_nu_full_to_mask(full, margin)
        deallocate(full, tmp)
        solvent = pack(margin, null_voxels)
        med   = median_nocopy(solvent)
        scale = max(TINY, mad_gau(solvent, med))
        where( domain )
            margin = (margin - med) / scale - nsigma
        elsewhere
            margin = -huge(1.)
        end where
        call segment_margin(margin, signal)
        valid = any(signal)
        if( .not. present(base_support) ) valid = valid .and. count(signal) <= n_domain/2
    end subroutine segment_nu_evidence

    !> Binary ICM on the same eight colours as the cutoff optimiser. The unit boundary cost is
    !! normalised by the number of neighbours inside the NU sphere.
    subroutine segment_margin( score, signal )
        real,                 intent(in)  :: score(:)
        logical, allocatable, intent(out) :: signal(:,:,:)
        integer :: iter, color, v, i, j, k, nb, coords(3,NU_LABEL_SMOOTH_NNEIGH), nn, x, y, z, degree, votes, changed
        real    :: boundary
        logical :: keep
        allocate(signal(ldim(1),ldim(2),ldim(3)), source=.false.)
        do v = 1, n_nu_mask
            signal(nu_mask_vox(1,v),nu_mask_vox(2,v),nu_mask_vox(3,v)) = score(v) > 0.
        enddo
        do iter = 1, NU_LABEL_SMOOTH_MAXITS
            changed = 0
            do color = 0, NU_LABEL_SMOOTH_NCOLORS-1
                !$omp parallel do schedule(static) default(shared) reduction(+:changed) &
                !$omp private(v,i,j,k,nb,coords,nn,x,y,z,degree,votes,boundary,keep) proc_bind(close)
                do v = 1, n_nu_mask
                    i = nu_mask_vox(1,v)
                    j = nu_mask_vox(2,v)
                    k = nu_mask_vox(3,v)
                    if( nu_label_smooth_color(i,j,k) /= color ) cycle
                    ! Beyond half a boundary unit the unary wins for every neighbourhood.
                    if( abs(score(v)) > 0.5 ) cycle
                    call neigh_8_3D(ldim, [i,j,k], coords, nn)
                    degree = 0
                    votes  = 0
                    do nb = 1, nn
                        x = coords(1,nb)
                        y = coords(2,nb)
                        z = coords(3,nb)
                        if( .not. nu_lmask(x,y,z) ) cycle
                        degree = degree + 1
                        if( signal(x,y,z) ) votes = votes + 1
                    enddo
                    boundary = real(degree - 2*votes) / real(max(1,degree))
                    keep = 2.*score(v) > boundary
                    if( keep .neqv. signal(i,j,k) )then
                        signal(i,j,k) = keep
                        changed = changed + 1
                    endif
                enddo
                !$omp end parallel do
            enddo
            if( changed == 0 ) exit
        enddo
    end subroutine segment_margin

    module subroutine taper_nu_cutoffs( envelope )
        class(image), intent(in) :: envelope
        real(kind=c_float), pointer :: weight(:,:,:)
        integer :: v, i, j, k
        if( .not. allocated(filtmap) ) THROW_HARD('NU envelope requires an optimised cutoff field')
        if( any(envelope%get_ldim() /= ldim) .or. abs(envelope%get_smpd()-smpd) > TINY .or. envelope%is_ft() ) &
            &THROW_HARD('NU envelope must be on the real-space filter grid')
        call envelope%get_rmat_ptr(weight)
        if( allocated(soft_labels) ) deallocate(soft_labels)
        allocate(soft_labels(n_nu_mask))
        !$omp parallel do schedule(static) default(shared) private(v,i,j,k) proc_bind(close)
        do v = 1, n_nu_mask
            i = nu_mask_vox(1,v)
            j = nu_mask_vox(2,v)
            k = nu_mask_vox(3,v)
            soft_labels(v) = 1. + max(0.,min(1.,weight(i,j,k))) * real(filtmap(i,j,k)-1)
        enddo
        !$omp end parallel do
    end subroutine taper_nu_cutoffs

end submodule simple_nu_filter_envmask
