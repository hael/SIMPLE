!@descr: simple nu filter state implementation for volume-domain nonuniform filtering
submodule (simple_nu_filter) simple_nu_filter_state
implicit none
#include "simple_local_flags.inc"

contains

    module real function cutoff_find_to_lowpass_limit( icut )
        integer, intent(in) :: icut
        if( .not.allocated(cutoff_finds)            ) THROW_HARD('cutoff_finds not allocated; cutoff_find_to_lowpass_limit')
        if( icut < 1 .or. icut > size(cutoff_finds) ) THROW_HARD('cutoff index out of range; cutoff_find_to_lowpass_limit')
        cutoff_find_to_lowpass_limit = calc_lowpass_lim(cutoff_finds(icut), box, smpd)
    end function cutoff_find_to_lowpass_limit

    module real function nu_label_lowpass_limit( ilabel )
        integer, intent(in) :: ilabel
        if( nu_label_is_aux_replacement(ilabel) )then
            nu_label_lowpass_limit = nu_aux_replacement_resolution
        else
            nu_label_lowpass_limit = cutoff_find_to_lowpass_limit(ilabel)
        endif
    end function nu_label_lowpass_limit

    module logical function nu_label_is_aux_replacement( ilabel )
        integer, intent(in) :: ilabel
        nu_label_is_aux_replacement = nu_aux_replacement_label > 0 .and. &
            &ilabel == nu_aux_replacement_label .and. nu_aux_replacement_resolution > TINY .and. &
            &allocated(aux_even_bank) .and. allocated(aux_odd_bank)
    end function nu_label_is_aux_replacement

    !> the wall seconds of the current sequence (zero without L_BENCH_GLOB)
    module subroutine get_nu_filter_timings( filtering, objective, optimise, compose, opt_levels, opt_potts )
        real(timer_int_kind), intent(out) :: filtering, objective, optimise, compose, opt_levels, opt_potts
        filtering  = nu_rt_filtering
        objective  = nu_rt_objective
        optimise   = nu_rt_optimise
        compose    = nu_rt_compose
        opt_levels = nu_rt_opt_levels
        opt_potts  = nu_rt_opt_potts
    end subroutine get_nu_filter_timings

    module subroutine init_nu_filter( vol_even, vol_odd, fsc_res )
        class(image),   intent(in) :: vol_even, vol_odd
        real, optional, intent(in) :: fsc_res
        integer, allocatable :: cutoff_finds_tmp(:)
        integer :: i, n_static
        ldim = vol_even%get_ldim()
        smpd = vol_even%get_smpd()
        box  = ldim(1)
        if( any(vol_odd%get_ldim() /= ldim)       ) THROW_HARD('Input volume dimensions differ; init_nu_filter')
        if( abs(vol_odd%get_smpd() - smpd) > TINY ) THROW_HARD('Input volume smpd differs; init_nu_filter')
        if( smpd <= TINY ) THROW_HARD('Input volume smpd must be positive; init_nu_filter')
        nu_smooth_norm_radius = -1
        nu_rt_filtering = 0.
        nu_rt_objective = 0.
        nu_rt_optimise  = 0.
        nu_rt_compose   = 0.
        nu_rt_opt_levels = 0.
        nu_rt_opt_potts  = 0.
        if( allocated(cutoff_finds)       ) deallocate(cutoff_finds)
        allocate(cutoff_finds_tmp(size(lowpass_limits)))
        do i = 1, size(lowpass_limits)
            cutoff_finds_tmp(i) = calc_fourier_index(lowpass_limits(i), box, smpd)
        end do
        ! FSC-anchored cap (absent or zero fsc_res = uncapped): keep the rungs at or coarser than
        ! fsc_res/NU_BANK_FSC_HEADROOM, at least two (the competition needs a pair)
        nu_bank_cap_find = 0
        n_static = size(lowpass_limits)
        if( present(fsc_res) )then
            if( fsc_res > TINY )then
                nu_bank_cap_find = min(box/2, max(1, &
                    &calc_fourier_index(fsc_res / NU_BANK_FSC_HEADROOM, box, smpd)))
                n_static = max(2, count(cutoff_finds_tmp(:size(lowpass_limits)) <= nu_bank_cap_find))
                n_static = min(n_static, size(lowpass_limits))
            endif
        endif
        allocate(cutoff_finds(n_static))
        cutoff_finds = cutoff_finds_tmp(:n_static)
        deallocate(cutoff_finds_tmp)
        if( allocated(bwfilters) ) deallocate(bwfilters)
        allocate(bwfilters(box,size(cutoff_finds)), source=0.)
        do i = 1, size(cutoff_finds)
            call butterworth_filter(cutoff_finds(i), bwfilters(:,i))
        end do
    end subroutine init_nu_filter

    module subroutine pack_nu_raw_candidate( dmat_full, icand )
        real,    intent(in) :: dmat_full(:,:,:)
        integer, intent(in) :: icand
        integer :: i, j, k, imask
        if( .not.allocated(raw_dmats_mask) ) THROW_HARD('raw_dmats_mask not allocated; pack_nu_raw_candidate')
        if( .not.allocated(nu_mask_vox) ) THROW_HARD('nu_mask_vox not allocated; pack_nu_raw_candidate')
        if( icand < 1 .or. icand > size(raw_dmats_mask,2) ) THROW_HARD('candidate index out of range; pack_nu_raw_candidate')
        !$omp parallel do schedule(static) default(shared) private(imask,i,j,k) proc_bind(close)
        do imask = 1, n_nu_mask
            i = nu_mask_vox(1,imask)
            j = nu_mask_vox(2,imask)
            k = nu_mask_vox(3,imask)
            raw_dmats_mask(imask,icand) = dmat_full(i,j,k)
        end do
        !$omp end parallel do
    end subroutine pack_nu_raw_candidate

    !> Raw unary of one candidate back on the full grid, zero outside the
    !! support (the neutral fill smooth_nu_objective expects).
    module subroutine unpack_nu_raw_candidate( icand, dmat_full )
        integer, intent(in)    :: icand
        real,    intent(inout) :: dmat_full(:,:,:)
        integer :: i, j, k, imask
        if( .not.allocated(raw_dmats_mask) ) THROW_HARD('raw_dmats_mask not allocated; unpack_nu_raw_candidate')
        if( any(shape(dmat_full) /= ldim) ) THROW_HARD('dmat shape mismatch; unpack_nu_raw_candidate')
        if( icand < 1 .or. icand > size(raw_dmats_mask,2) ) THROW_HARD('candidate index out of range; unpack_nu_raw_candidate')
        !$omp parallel do schedule(static) default(shared) private(k) proc_bind(close)
        do k = 1, size(dmat_full,3)
            dmat_full(:,:,k) = 0.
        end do
        !$omp end parallel do
        !$omp parallel do schedule(static) default(shared) private(imask,i,j,k) proc_bind(close)
        do imask = 1, n_nu_mask
            i = nu_mask_vox(1,imask)
            j = nu_mask_vox(2,imask)
            k = nu_mask_vox(3,imask)
            dmat_full(i,j,k) = raw_dmats_mask(imask,icand)
        end do
        !$omp end parallel do
    end subroutine unpack_nu_raw_candidate

    module subroutine pack_nu_full_to_mask( dmat_full, packed )
        real, intent(in)    :: dmat_full(:,:,:)
        real, intent(inout) :: packed(:)
        integer :: i, j, k, imask
        if( size(packed) /= n_nu_mask ) THROW_HARD('packed size mismatch; pack_nu_full_to_mask')
        !$omp parallel do schedule(static) default(shared) private(imask,i,j,k) proc_bind(close)
        do imask = 1, n_nu_mask
            i = nu_mask_vox(1,imask)
            j = nu_mask_vox(2,imask)
            k = nu_mask_vox(3,imask)
            packed(imask) = dmat_full(i,j,k)
        end do
        !$omp end parallel do
    end subroutine pack_nu_full_to_mask

    module subroutine release_nu_filter_unary_storage
        if( allocated(dmats_mask)         ) deallocate(dmats_mask)
        if( allocated(raw_dmats_mask)     ) deallocate(raw_dmats_mask)
        if( allocated(norms_mask)         ) deallocate(norms_mask)
        call release_nu_smooth_norm
    end subroutine release_nu_filter_unary_storage

    module subroutine release_nu_smooth_norm
        if( allocated(nu_smooth_norm)     ) deallocate(nu_smooth_norm)
        nu_smooth_norm_radius = -1
    end subroutine release_nu_smooth_norm

    !> the smoothing norm at lp_angstrom's radius from its mask-packed copy: smooth_nu_objective reads it only on the
    !! support, so the voxels outside are left as they are
    module subroutine load_nu_smooth_norm( lp_angstrom, packed )
        real, intent(in) :: lp_angstrom
        real, intent(in) :: packed(:)
        integer :: i, j, k, imask
        if( size(packed) /= n_nu_mask ) THROW_HARD('packed size mismatch; load_nu_smooth_norm')
        if( .not.allocated(nu_smooth_norm) ) allocate(nu_smooth_norm(ldim(1),ldim(2),ldim(3)), source=0.)
        !$omp parallel do schedule(static) default(shared) private(imask,i,j,k) proc_bind(close)
        do imask = 1, n_nu_mask
            i = nu_mask_vox(1,imask)
            j = nu_mask_vox(2,imask)
            k = nu_mask_vox(3,imask)
            nu_smooth_norm(i,j,k) = packed(imask)
        end do
        !$omp end parallel do
        nu_smooth_norm_radius = nu_objective_smooth_radius_pixels(lp_angstrom)
    end subroutine load_nu_smooth_norm

    module subroutine cleanup_nu_filter
        if( allocated(soft_labels) ) deallocate(soft_labels)
        call release_nu_filter_unary_storage
        if( allocated(bwfilters)          ) deallocate(bwfilters)
        if( allocated(candidate_coords)   ) deallocate(candidate_coords)
        if( allocated(filtmap)            ) deallocate(filtmap)
        if( allocated(cutoff_finds)       ) deallocate(cutoff_finds)
        if( allocated(nu_lmask)           ) deallocate(nu_lmask)
        if( allocated(nu_mask_vox)        ) deallocate(nu_mask_vox)
        call cleanup_aux_bank
        ldim = 0
        box  = 0
        n_nu_mask = 0
        smpd = 0.
        nu_bank_cap_find = 0
    end subroutine cleanup_nu_filter

    module subroutine cleanup_aux_bank
        integer :: i
        if( allocated(aux_even_bank) ) then
            do i = 1, size(aux_even_bank)
                call aux_even_bank(i)%kill
            end do
            deallocate(aux_even_bank)
        end if
        if( allocated(aux_odd_bank) ) then
            do i = 1, size(aux_odd_bank)
                call aux_odd_bank(i)%kill
            end do
            deallocate(aux_odd_bank)
        end if
        nu_aux_replacement_label = 0
        nu_aux_replacement_resolution = 0.
    end subroutine cleanup_aux_bank

    module subroutine validate_aux_volumes( aux_even, aux_odd )
        type(image), intent(in) :: aux_even(:), aux_odd(:)
        integer :: i
        if( size(aux_even) /= size(aux_odd) ) THROW_HARD('Auxiliary even/odd banks differ in size; validate_aux_volumes')
        do i = 1, size(aux_even)
            if( any(aux_even(i)%get_ldim() /= ldim)       ) THROW_HARD('Auxiliary even volume dimensions differ; validate_aux_volumes')
            if( any(aux_odd(i)%get_ldim()  /= ldim)       ) THROW_HARD('Auxiliary odd volume dimensions differ; validate_aux_volumes')
            if( abs(aux_even(i)%get_smpd() - smpd) > TINY ) THROW_HARD('Auxiliary even volume smpd differs; validate_aux_volumes')
            if( abs(aux_odd(i)%get_smpd()  - smpd) > TINY ) THROW_HARD('Auxiliary odd volume smpd differs; validate_aux_volumes')
        end do
    end subroutine validate_aux_volumes

    module subroutine stash_aux_volumes( aux_even, aux_odd )
        type(image), intent(in) :: aux_even(:), aux_odd(:)
        integer :: i
        call cleanup_aux_bank
        call validate_aux_volumes(aux_even, aux_odd)
        allocate(aux_even_bank(size(aux_even)))
        allocate(aux_odd_bank(size(aux_odd)))
        do i = 1, size(aux_even)
            call aux_even_bank(i)%copy(aux_even(i))
            call aux_odd_bank(i)%copy(aux_odd(i))
        end do
    end subroutine stash_aux_volumes

    module subroutine setup_nu_mask_voxels
        integer :: i, j, k, imask
        if( .not.allocated(nu_lmask) ) THROW_HARD('nu_lmask not allocated; setup_nu_mask_voxels')
        if( allocated(nu_mask_vox)    ) deallocate(nu_mask_vox)
        call release_nu_smooth_norm
        n_nu_mask = count(nu_lmask)
        if( n_nu_mask < 1 ) THROW_HARD('l_mask has no true voxels; setup_nu_mask_voxels')
        allocate(nu_mask_vox(3,n_nu_mask), source=0)
        imask = 0
        do k = 1, ldim(3)
            do j = 1, ldim(2)
                do i = 1, ldim(1)
                    if( .not.nu_lmask(i,j,k) ) cycle
                    imask = imask + 1
                    nu_mask_vox(1,imask) = i
                    nu_mask_vox(2,imask) = j
                    nu_mask_vox(3,imask) = k
                end do
            end do
        end do
        if( imask /= n_nu_mask ) THROW_HARD('mask voxel count mismatch; setup_nu_mask_voxels')
    end subroutine setup_nu_mask_voxels

    module real function nu_objective_smooth_radius_angstrom( lp_angstrom )
        real, intent(in) :: lp_angstrom
        real :: radius_angstrom
        if( smpd <= TINY ) THROW_HARD('invalid smpd; nu_objective_smooth_radius_angstrom')
        radius_angstrom = NU_OBJECTIVE_SMOOTH_RADIUS_FRAC * NU_OBJECTIVE_SMOOTH_AWF * max(lp_angstrom, smpd)
        if( NU_OBJECTIVE_SMOOTH_MAX_RADIUS_A > TINY )then
            radius_angstrom = min(radius_angstrom, NU_OBJECTIVE_SMOOTH_MAX_RADIUS_A)
        endif
        nu_objective_smooth_radius_angstrom = max(smpd, radius_angstrom)
    end function nu_objective_smooth_radius_angstrom

    module integer function nu_objective_smooth_radius_pixels( lp_angstrom )
        real, intent(in) :: lp_angstrom
        nu_objective_smooth_radius_pixels = max(1, nint(nu_objective_smooth_radius_angstrom(lp_angstrom) / smpd))
    end function nu_objective_smooth_radius_pixels

    module subroutine smooth_nu_objective( dmat, tmp, lp_angstrom )
        real, intent(inout) :: dmat(:,:,:)
        real, intent(inout) :: tmp(:,:,:)
        real, intent(in)    :: lp_angstrom
        integer :: i, j, k, radius_px, n_nonfinite, n_negative
        real    :: smoothed, x
        if( .not.allocated(nu_lmask) ) THROW_HARD('nu_lmask not allocated; smooth_nu_objective')
        if( any(shape(dmat) /= ldim) ) THROW_HARD('dmat shape mismatch; smooth_nu_objective')
        if( any(shape(tmp)  /= ldim) ) THROW_HARD('tmp shape mismatch; smooth_nu_objective')
        radius_px = nu_objective_smooth_radius_pixels(lp_angstrom)
        call prepare_nu_smooth_norm(radius_px, tmp)
        n_nonfinite = 0
        n_negative  = 0
        ! Outside support is a neutral fill for normalized convolution, not a
        ! candidate preference. optimize_nu_cutoff_finds assigns those voxels
        ! to the coarsest filter-bank label after the in-mask competition.
        ! Inside support, impose the unary's finite/nonnegative mathematical
        ! contract before the sliding-sum filter. A non-finite predictor is a
        ! maximally unfavorable candidate, never missing evidence.
        !$omp parallel do collapse(3) schedule(static) default(shared) private(i,j,k) &
        !$omp reduction(+:n_nonfinite,n_negative) proc_bind(close)
        do k = 1, ldim(3)
            do j = 1, ldim(2)
                do i = 1, ldim(1)
                    if( .not.nu_lmask(i,j,k) )then
                        dmat(i,j,k) = 0.
                    else if( .not.ieee_is_finite(dmat(i,j,k)) )then
                        dmat(i,j,k) = NU_OBJECTIVE_UNARY_CAP
                        n_nonfinite = n_nonfinite + 1
                    else if( dmat(i,j,k) < 0. )then
                        dmat(i,j,k) = 0.
                        n_negative = n_negative + 1
                    else
                        dmat(i,j,k) = min(dmat(i,j,k), NU_OBJECTIVE_UNARY_CAP)
                    endif
                end do
            end do
        end do
        !$omp end parallel do
        call tent_smooth_3d(dmat, tmp, ldim(1), ldim(2), ldim(3), radius_px)
        !$omp parallel do collapse(3) schedule(static) default(shared) private(i,j,k,smoothed) &
        !$omp reduction(+:n_nonfinite,n_negative) proc_bind(close)
        do k = 1, ldim(3)
            do j = 1, ldim(2)
                do i = 1, ldim(1)
                    if( nu_lmask(i,j,k) .and. nu_smooth_norm(i,j,k) > TINY )then
                        smoothed = dmat(i,j,k) / nu_smooth_norm(i,j,k)
                        if( .not.ieee_is_finite(smoothed) )then
                            dmat(i,j,k) = NU_OBJECTIVE_UNARY_CAP
                            n_nonfinite = n_nonfinite + 1
                        else if( smoothed < 0. )then
                            ! A normalized average of nonnegative inputs cannot
                            ! be negative. Clamp sliding-sum cancellation at
                            ! the boundary where that invariant is owned.
                            dmat(i,j,k) = 0.
                            n_negative = n_negative + 1
                        else
                            dmat(i,j,k) = min(smoothed, NU_OBJECTIVE_UNARY_CAP)
                        endif
                    else if( nu_lmask(i,j,k) )then
                        dmat(i,j,k) = NU_OBJECTIVE_UNARY_CAP
                    else
                        dmat(i,j,k) = huge(x)
                    endif
                end do
            end do
        end do
        !$omp end parallel do
        if( NU_DEV_OUTPUT .and. nu_l_report .and. (n_nonfinite > 0 .or. n_negative > 0) )then
            write(logfhandle,'(A,I0,A,I0,A,F8.3,A)') &
                &'>>> NU OBJECTIVE NUMERIC REPAIR: ', n_nonfinite, ' non-finite and ', n_negative, &
                &' negative entries at ', lp_angstrom, ' A'
        endif
    end subroutine smooth_nu_objective

    subroutine prepare_nu_smooth_norm( radius_px, tmp )
        integer, intent(in)    :: radius_px
        real,    intent(inout) :: tmp(:,:,:)
        integer :: i, j, k
        if( radius_px < 1 ) THROW_HARD('invalid radius; prepare_nu_smooth_norm')
        if( nu_smooth_norm_radius == radius_px ) return
        if( .not.allocated(nu_smooth_norm) )then
            allocate(nu_smooth_norm(ldim(1),ldim(2),ldim(3)), source=0.)
        endif
        !$omp parallel do collapse(3) schedule(static) default(shared) private(i,j,k) proc_bind(close)
        do k = 1, ldim(3)
            do j = 1, ldim(2)
                do i = 1, ldim(1)
                    nu_smooth_norm(i,j,k) = merge(1., 0., nu_lmask(i,j,k))
                end do
            end do
        end do
        !$omp end parallel do
        call tent_smooth_3d(nu_smooth_norm, tmp, ldim(1), ldim(2), ldim(3), radius_px)
        nu_smooth_norm_radius = radius_px
    end subroutine prepare_nu_smooth_norm

    module subroutine pack_nu_dmat_candidate( dmat_full, icand )
        real,    intent(in) :: dmat_full(:,:,:)
        integer, intent(in) :: icand
        integer :: i, j, k, imask
        if( .not.allocated(dmats_mask) ) THROW_HARD('dmats_mask not allocated; pack_nu_dmat_candidate')
        if( .not.allocated(nu_mask_vox) ) THROW_HARD('nu_mask_vox not allocated; pack_nu_dmat_candidate')
        if( size(dmats_mask,1) /= n_nu_mask ) THROW_HARD('dmats_mask mask dimension mismatch; pack_nu_dmat_candidate')
        if( icand < 1 .or. icand > size(dmats_mask,2) ) THROW_HARD('candidate index out of range; pack_nu_dmat_candidate')
        !$omp parallel do schedule(static) default(shared) private(imask,i,j,k) proc_bind(close)
        do imask = 1, n_nu_mask
            i = nu_mask_vox(1,imask)
            j = nu_mask_vox(2,imask)
            k = nu_mask_vox(3,imask)
            dmats_mask(imask,icand) = dmat_full(i,j,k)
        end do
        !$omp end parallel do
    end subroutine pack_nu_dmat_candidate

    !> the Fourier transforms of the edge-tapered input halves, and the work pair the candidates are filtered into
    module subroutine prepare_nu_candidate_fts( vol_even, vol_odd, ft_even, ft_odd, filt_even, filt_odd )
        class(image), intent(in)    :: vol_even, vol_odd
        type(image),  intent(inout) :: ft_even, ft_odd, filt_even, filt_odd
        integer :: winsz
        real    :: edge_mean
        winsz = nint(COSMSKHALFWIDTH)
        call ft_even%copy(vol_even)
        call ft_odd%copy(vol_odd)
        call ft_even%set_wthreads(.true.)
        call ft_odd%set_wthreads(.true.)
        call ft_even%taper_edges_vol(winsz, edge_mean)
        call ft_odd%taper_edges_vol(winsz, edge_mean)
        call ft_even%fft
        call ft_odd%fft
        call filt_even%new(ldim, smpd)
        call filt_odd%new(ldim, smpd)
        call filt_even%set_ft(.true.)
        call filt_odd%set_ft(.true.)
        call filt_even%set_wthreads(.true.)
        call filt_odd%set_wthreads(.true.)
    end subroutine prepare_nu_candidate_fts

    !> candidate i's pair: the Butterworth low-pass of both transforms, back in real space
    module subroutine filter_nu_candidate( i, ft_even, ft_odd, filt_even, filt_odd )
        integer,     intent(in)    :: i
        type(image), intent(in)    :: ft_even, ft_odd
        type(image), intent(inout) :: filt_even, filt_odd
        call filt_even%copy_fast(ft_even)
        call filt_odd%copy_fast(ft_odd)
        call filt_even%apply_filter(filt_odd, bwfilters(:,i)) ! double filter application
        call filt_even%ifft
        call filt_odd%ifft
    end subroutine filter_nu_candidate

end submodule simple_nu_filter_state
