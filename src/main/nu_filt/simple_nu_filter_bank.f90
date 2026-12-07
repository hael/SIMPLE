!@descr: simple nu filter bank implementation for volume-domain nonuniform filtering
submodule (simple_nu_filter) simple_nu_filter_bank
use simple_string_utils, only: fmt_dec, log_item
implicit none
#include "simple_local_flags.inc"

contains

    module subroutine setup_nu_dmats( vol_even, vol_odd, mskdiam, aux_resolutions, aux_even, aux_odd, fsc_res )
        class(image),          intent(in)           :: vol_even, vol_odd
        real,                  intent(in)           :: mskdiam
        real,                  intent(in)           :: aux_resolutions(:)
        type(image),           optional, intent(in) :: aux_even(:), aux_odd(:)
        real,                  optional, intent(in) :: fsc_res
        type(image)             :: vol_even_filt, vol_odd_filt, vol_support, vol_even_ft, vol_odd_ft
        real,    allocatable    :: dmat_tmp(:,:,:), dmat_cand(:,:,:)
        real                    :: noise_scale, finest_lp
        integer                 :: i, n_candidates, aux_replacement_idx, aux_find
        real                    :: x
        real,    allocatable    :: bwfilters_tmp(:,:)
        integer, allocatable    :: cutoff_finds_tmp(:)
        integer(timer_int_kind) :: t0
        ! the previous pair's background clamp and null shell would carry into this one
        if( nu_l_solvent_clamp ) THROW_HARD('the previous pair''s solvent clamp is still set: cleanup_nu_filter first')
        if( allocated(nu_null_lmask) ) THROW_HARD('the previous pair''s null shell is still set: cleanup_nu_filter first')
        call init_nu_filter(vol_even, vol_odd, fsc_res)
        if( nu_l_report .and. nu_bank_cap_find > 0 )then
            write(logfhandle,'(A)') log_item('NU BANK', 'cap '//fmt_dec(calc_lowpass_lim(nu_bank_cap_find, box, smpd), 2)//&
                &' A (FSC=0.143), finer candidates dropped; '//int2str(size(cutoff_finds))//' of '//&
                &int2str(size(lowpass_limits))//' labels retained')
        endif
        if( mskdiam <= TINY ) THROW_HARD('mskdiam must be positive in setup_nu_dmats')
        if( allocated(nu_lmask) ) deallocate(nu_lmask)
        call vol_support%disc(ldim, smpd, 0.5 * mskdiam / smpd, nu_lmask)
        call vol_support%kill
        if( .not. any(nu_lmask) ) THROW_HARD('spherical support has no true voxels in setup_nu_dmats')
        call setup_nu_mask_voxels
        aux_replacement_idx = 0
        if( present(aux_even) ) then
            if( .not. present(aux_odd) ) THROW_HARD('Auxiliary odd bank missing; setup_nu_dmats')
            if( size(aux_resolutions) /= size(aux_even) ) THROW_HARD('Auxiliary resolutions size mismatch; setup_nu_dmats')
            call validate_aux_volumes(aux_even, aux_odd)
            finest_lp = cutoff_find_to_lowpass_limit(size(cutoff_finds))
            ! the finest of the supplied auxiliary pairs (one in production)
            do i = 1, size(aux_resolutions)
                if( aux_resolutions(i) <= TINY ) THROW_HARD('Auxiliary resolution must be positive; setup_nu_dmats')
                if( aux_replacement_idx == 0 )then
                    aux_replacement_idx = i
                else if( aux_resolutions(i) < aux_resolutions(aux_replacement_idx) )then
                    aux_replacement_idx = i
                endif
            end do
            if( aux_replacement_idx > 0 )then
                ! ML pair appended as the last label only at or beyond the finest retained rung (in practice FSC <= 4 A);
                ! it shares that rung's Potts coordinate, so the unary alone decides.
                aux_find = max(1, min(box/2, calc_fourier_index(aux_resolutions(aux_replacement_idx), box, smpd)))
                if( aux_find >= cutoff_finds(size(cutoff_finds)) )then
                    call stash_aux_volumes(aux_even(aux_replacement_idx:aux_replacement_idx), &
                        &aux_odd(aux_replacement_idx:aux_replacement_idx))
                    cutoff_finds_tmp = [cutoff_finds, aux_find]
                    call move_alloc(cutoff_finds_tmp, cutoff_finds)
                    allocate(bwfilters_tmp(box, size(cutoff_finds)), source=0.)
                    bwfilters_tmp(:, 1:size(cutoff_finds)-1) = bwfilters
                    call move_alloc(bwfilters_tmp, bwfilters)
                    nu_aux_replacement_label = size(cutoff_finds)
                    nu_aux_replacement_resolution = aux_resolutions(aux_replacement_idx)
                    if( nu_l_report )then
                        write(logfhandle,'(A)') log_item('NU AUX MEMBER', 'ML-regularized pair at '//&
                            &fmt_dec(nu_aux_replacement_resolution, 2)//' A, beyond the ladder: competes beside its '//&
                            &'finest rung at '//fmt_dec(finest_lp, 2)//' A')
                    endif
                else
                    if( nu_l_report )then
                        write(logfhandle,'(A)') log_item('NU AUX MEMBER', 'ML-regularized pair at '//&
                            &fmt_dec(aux_resolutions(aux_replacement_idx), 2)//' A, within the ladder (finest rung '//&
                            &fmt_dec(finest_lp, 2)//' A): the rungs compete alone')
                    endif
                    call cleanup_aux_bank
                endif
            else
                call cleanup_aux_bank
            endif
        else
            if( present(aux_odd) ) THROW_HARD('Auxiliary odd bank supplied without even bank; setup_nu_dmats')
            if( size(aux_resolutions) /= 0 ) THROW_HARD('Auxiliary resolutions supplied without auxiliary volumes; setup_nu_dmats')
            call cleanup_aux_bank
        end if
        ! every candidate pair is filtered from these transforms and scored at once
        if( L_BENCH_GLOB ) t0 = tic()
        call prepare_nu_candidate_fts(vol_even, vol_odd, vol_even_ft, vol_odd_ft, vol_even_filt, vol_odd_filt)
        if( L_BENCH_GLOB ) nu_rt_filtering = nu_rt_filtering + toc(t0)
        noise_scale = vol_even%nu_objective_noise_scale(vol_odd, nu_lmask)
        call setup_nu_observed_mask(vol_even, vol_odd)
        if( NU_DEV_OUTPUT .and. nu_l_report ) &
            &write(logfhandle,'(A,ES11.4)') '>>> NU NOISE LEVEL: sigma_0 (Gaussian-scaled MAD of E - O over the observed support) ', &
            &noise_scale
        if( allocated(dmats_mask) ) deallocate(dmats_mask)
        n_candidates = size(cutoff_finds)
        if( n_candidates > NU_DMAT_CANDIDATE_CAP )then
            THROW_HARD('NU distance-matrix candidate cap exceeded in setup_nu_dmats')
        endif
        call setup_nu_candidate_coords(n_candidates)
        if( NU_DEV_OUTPUT .and. nu_l_report ) call log_nu_objective_smoothing_bank()
        allocate(dmats_mask(n_nu_mask,n_candidates), source=huge(x))
        if( allocated(raw_dmats_mask) ) deallocate(raw_dmats_mask)
        allocate(raw_dmats_mask(n_nu_mask,n_candidates), source=huge(x))
        if( allocated(norms_mask) ) deallocate(norms_mask)
        allocate(norms_mask(n_nu_mask,n_candidates), source=0.)
        allocate(dmat_tmp(ldim(1),ldim(2),ldim(3)),  source=0.)
        allocate(dmat_cand(ldim(1),ldim(2),ldim(3)), source=huge(x))
        if( allocated(nu_ev_base) ) deallocate(nu_ev_base)
        if( allocated(nu_ev_best) ) deallocate(nu_ev_best)
        allocate(nu_ev_base(n_nu_mask), source=0.)
        allocate(nu_ev_best(n_nu_mask), source=huge(x))
        if( L_BENCH_GLOB .and. nu_l_report ) write(logfhandle,'(A,I0)') '>>> NU SCORING PASS: candidates ', n_candidates
        do i = 1, size(cutoff_finds)
            if( L_BENCH_GLOB ) t0 = tic()
            dmat_cand = huge(x)
            if( nu_label_is_aux_replacement(i) )then
                call vol_even%nu_objective(aux_even_bank(1), vol_odd, aux_odd_bank(1), dmat_cand, nu_lmask, noise_scale)
            else
                call filter_nu_candidate(i, vol_even_ft, vol_odd_ft, vol_even_filt, vol_odd_filt)
                if( L_BENCH_GLOB )then
                    nu_rt_filtering = nu_rt_filtering + toc(t0)
                    t0 = tic()
                endif
                call vol_even%nu_objective(vol_even_filt, vol_odd, vol_odd_filt, dmat_cand, nu_lmask, noise_scale)
            endif
            ! Snapshot the raw cost before candidate-scale smoothing; the envelope
            ! needs terms that were blurred identically, not per-candidate.
            call accumulate_nu_evidence_raw(dmat_cand, i)
            call pack_nu_raw_candidate(dmat_cand, i)
            call smooth_nu_objective(dmat_cand, dmat_tmp, nu_label_lowpass_limit(i))
            call pack_nu_dmat_candidate(dmat_cand, i)
            call pack_nu_full_to_mask(nu_smooth_norm, norms_mask(:,i))
            if( L_BENCH_GLOB ) nu_rt_objective = nu_rt_objective + toc(t0)
        end do
        call vol_even_filt%kill
        call vol_odd_filt%kill
        call vol_even_ft%kill
        call vol_odd_ft%kill
        deallocate(dmat_tmp, dmat_cand)
        call release_nu_smooth_norm()
    end subroutine setup_nu_dmats


    module subroutine setup_nu_candidate_coords( n_candidates )
        integer, intent(in) :: n_candidates
        integer :: i, n_base
        if( .not.allocated(cutoff_finds) ) THROW_HARD('cutoff_finds not allocated; setup_nu_candidate_coords')
        n_base = size(cutoff_finds)
        if( n_candidates /= n_base ) THROW_HARD('candidate count must match base bank in setup_nu_candidate_coords')
        if( allocated(candidate_coords) ) deallocate(candidate_coords)
        allocate(candidate_coords(n_candidates), source=0.)
        do i = 1, n_base
            candidate_coords(i) = nu_potts_coord_for_label(i, n_base)
        end do
        ! the auxiliary member shares the finest rung's coordinate: a
        ! boundary between the two is not a resolution discontinuity,
        ! see setup_nu_dmats
        if( nu_aux_replacement_label > 0 .and. n_base > 1 )then
            if( nu_aux_replacement_label == n_base ) &
                &candidate_coords(n_base) = candidate_coords(n_base - 1)
        endif
    end subroutine setup_nu_candidate_coords

    !> min(n_base, size(lowpass_limits)): the bank labels that take their own ladder coordinate
    module integer function nu_static_ladder_count( n_base )
        integer, intent(in) :: n_base
        nu_static_ladder_count = max(1, min(size(lowpass_limits), n_base))
    end function nu_static_ladder_count

    !> Ordered-label Potts coordinate of bank label ilabel: its index, capped at the ladder length.
    !! setup_nu_candidate_coords then moves an appended auxiliary label onto the finest rung's coordinate.
    module real function nu_potts_coord_for_label( ilabel, n_base )
        integer, intent(in) :: ilabel, n_base
        nu_potts_coord_for_label = real(min(ilabel, nu_static_ladder_count(n_base)))
    end function nu_potts_coord_for_label

    module real function get_nu_filter_bank_finest_lp()
        if( .not.allocated(cutoff_finds) ) THROW_HARD('cutoff_finds not allocated; get_nu_filter_bank_finest_lp')
        if( size(cutoff_finds) < 1 ) THROW_HARD('empty filter bank; get_nu_filter_bank_finest_lp')
        get_nu_filter_bank_finest_lp = nu_label_lowpass_limit(size(cutoff_finds))
    end function get_nu_filter_bank_finest_lp

    module subroutine optimize_nu_cutoff_finds( display, density_envelope )
        type(nu_display_field), optional, intent(out) :: display
        class(image),           optional, intent(in)  :: density_envelope
        integer                 :: nx, ny, nz, icand, n_base, n_candidates, imask, n_clamped, ilevel
        integer, allocatable    :: sel(:)
        real,    allocatable    :: lvl(:,:), full(:,:,:), tmp(:,:,:)
        logical, allocatable    :: solvent(:,:,:)
        real                    :: lp_level, beta
        integer(timer_int_kind) :: t0, t1
        if( L_BENCH_GLOB ) t0 = tic()
        if( .not.allocated(dmats_mask) ) THROW_HARD('dmats_mask not allocated; run setup_nu_dmats before nonuniform_filter_vol')
        if( .not.allocated(nu_lmask) ) THROW_HARD('nu_lmask not allocated; run setup_nu_dmats before nonuniform_filter_vol')
        if( .not.allocated(nu_mask_vox) ) THROW_HARD('nu_mask_vox not allocated; run setup_nu_dmats before nonuniform_filter_vol')
        nx = ldim(1)
        ny = ldim(2)
        nz = ldim(3)
        n_base       = size(cutoff_finds)
        ! dmats_mask has one column per retained label; the auxiliary pair, if
        ! admitted, is the appended last label and the finest member by
        ! construction (setup_nu_dmats admits it only at or beyond the finest
        ! rung), so the level loop below can walk labels by index as coarse to
        ! fine.
        n_candidates = size(dmats_mask, 2)
        if( .not.allocated(raw_dmats_mask) ) THROW_HARD('raw_dmats_mask not allocated; run setup_nu_dmats before optimize_nu_cutoff_finds')
        if( .not.allocated(norms_mask) ) THROW_HARD('norms_mask not allocated; run setup_nu_dmats before optimize_nu_cutoff_finds')
        if( present(display) .neqv. present(density_envelope) ) THROW_HARD('display selection requires a density envelope')
        if( allocated(filtmap) ) deallocate(filtmap)

        ! Coarse-to-fine like-for-like selection: label l replaces the incumbent only if strictly cheaper, both
        ! smoothed at l's radius from raw_dmats_mask; l itself at its own radius is the setup's dmats_mask column,
        ! which also feeds the Potts prior, and the setup's norm at that radius is loaded, not smoothed again.
        allocate(sel(n_nu_mask), source=1)
        allocate(lvl(n_nu_mask,n_candidates), source=0.)
        allocate(full(nx,ny,nz), source=0.)
        allocate(tmp(nx,ny,nz),  source=0.)
        if( L_BENCH_GLOB ) t1 = tic()
        if( L_BENCH_GLOB .and. nu_l_report ) write(logfhandle,'(A,I0)') '>>> NU LADDER PASS: candidates ', n_candidates
        do ilevel = 2, n_candidates
            ! The appended auxiliary cannot affect any preceding static decision.
            if( present(display) .and. ilevel == nu_aux_replacement_label ) call unpack_winners(display%labels)
            lp_level = nu_label_lowpass_limit(ilevel)
            call load_nu_smooth_norm(lp_level, norms_mask(:,ilevel))
            do icand = 1, ilevel - 1
                call unpack_nu_raw_candidate(icand, full)
                call smooth_nu_objective(full, tmp, lp_level)
                call pack_nu_full_to_mask(full, lvl(:,icand))
            end do
            lvl(:,ilevel) = dmats_mask(:,ilevel)
            !$omp parallel do schedule(static) default(shared) private(imask) proc_bind(close)
            do imask = 1, n_nu_mask
                if( lvl(imask,ilevel) < lvl(imask,sel(imask)) ) sel(imask) = ilevel
            end do
            !$omp end parallel do
        end do
        deallocate(lvl, full, tmp)
        call release_nu_smooth_norm()
        if( L_BENCH_GLOB ) nu_rt_opt_levels = nu_rt_opt_levels + toc(t1)
        call unpack_winners(filtmap)
        if( present(display) .and. nu_aux_replacement_label == 0 ) call unpack_winners(display%labels)
        deallocate(sel)
        ! background clamp: outside the selected solvent envelope (no signal:
        ! unreconstructed under the PCG support, solvent on gridding) the
        ! label is the coarsest candidate. Applied before Potts smoothing as
        ! the intended initialization AND re-applied after: the smoothing
        ! re-optimizes on the unaries at every sweep, so a pre-smoothing
        ! override alone is eroded wherever background unaries prefer fine labels
        if( nu_l_solvent_clamp )then
            call apply_nu_solvent_clamp(filtmap, nu_solvent_lmask, n_clamped)
            if( nu_l_report ) write(logfhandle,'(A,I0,A)') &
                &'>>> NU BACKGROUND CLAMP: ', n_clamped, ' support voxels set to the coarsest candidate outside '//trim(nu_solvent_clamp_source)
        endif
        if( NU_DEV_OUTPUT .and. nu_l_report ) call log_nu_aux_replacement_margin_stats()
        if( NU_DEV_OUTPUT .and. nu_l_report ) &
            &call log_nu_candidate_selection_counts(filtmap, n_base, 'before ordered-label smoothing')
        if( L_BENCH_GLOB ) t1 = tic()
        beta = estimate_nu_label_smooth_beta(n_candidates)
        call refine_nu_candidate_map_ordered_labels(filtmap, n_candidates, beta)
        if( L_BENCH_GLOB ) nu_rt_opt_potts = nu_rt_opt_potts + toc(t1)
        if( nu_l_solvent_clamp ) call apply_nu_solvent_clamp(filtmap, nu_solvent_lmask)
        if( NU_DEV_OUTPUT .and. nu_l_report ) &
            &call log_nu_candidate_selection_counts(filtmap, n_base, 'after ordered-label smoothing')
        call clamp_nu_filtmap_labels(n_base)
        if( present(display) )then
            call nu_solvent_region(density_envelope, solvent)
            if( nu_aux_replacement_label > 0 )then
                n_candidates = nu_aux_replacement_label - 1
                beta = estimate_nu_label_smooth_beta(n_candidates)
            endif
            call apply_nu_solvent_clamp(display%labels, solvent)
            call refine_nu_candidate_map_ordered_labels(display%labels, n_candidates, beta)
            call apply_nu_solvent_clamp(display%labels, solvent)
        endif
        if( L_BENCH_GLOB ) nu_rt_optimise = nu_rt_optimise + toc(t0)
    contains
        subroutine unpack_winners(labels)
            integer(kind=NU_LABEL_KIND), allocatable, intent(out) :: labels(:,:,:)
            integer :: i, j, k, imask
            allocate(labels(nx,ny,nz), source=1_NU_LABEL_KIND)
            !$omp parallel do schedule(static) default(shared) private(i,j,k,imask) proc_bind(close)
            do imask = 1, n_nu_mask
                i = nu_mask_vox(1,imask)
                j = nu_mask_vox(2,imask)
                k = nu_mask_vox(3,imask)
                labels(i,j,k) = int(sel(imask), kind=NU_LABEL_KIND)
            end do
            !$omp end parallel do
        end subroutine unpack_winners
    end subroutine optimize_nu_cutoff_finds

    !> Enforce the solvent-constraint clamp on the module label field:
    !! support voxels outside the envelope take the coarsest candidate.
    !! Called before AND after every ordered-label smoothing pass, because
    !! the smoothing re-optimizes labels from the unaries.
    module subroutine apply_nu_solvent_clamp( labels, solvent, n_clamped )
        integer(kind=NU_LABEL_KIND), intent(inout)         :: labels(:,:,:)
        logical,                     intent(in)            :: solvent(:,:,:)
        integer,                     optional, intent(out) :: n_clamped
        integer :: i, j, k, imask, n_here
        n_here = 0
        !$omp parallel do schedule(static) default(shared) private(i,j,k,imask) &
        !$omp reduction(+:n_here) proc_bind(close)
        do imask = 1, n_nu_mask
            i = nu_mask_vox(1,imask)
            j = nu_mask_vox(2,imask)
            k = nu_mask_vox(3,imask)
            if( solvent(i,j,k) )then
                if( labels(i,j,k) /= 1_NU_LABEL_KIND )then
                    labels(i,j,k) = 1_NU_LABEL_KIND
                    n_here = n_here + 1
                endif
            endif
        end do
        !$omp end parallel do
        if( present(n_clamped) ) n_clamped = n_here
    end subroutine apply_nu_solvent_clamp

    module subroutine clamp_nu_filtmap_labels( n_base )
        integer, intent(in) :: n_base
        integer :: i, j, k, icand, imask
        if( .not.allocated(filtmap) ) THROW_HARD('filtmap not allocated; clamp_nu_filtmap_labels')
        if( n_base < 1 ) THROW_HARD('empty base bank; clamp_nu_filtmap_labels')
        !$omp parallel do schedule(static) default(shared) private(i,j,k,icand,imask) proc_bind(close)
        do imask = 1, n_nu_mask
            i = nu_mask_vox(1,imask)
            j = nu_mask_vox(2,imask)
            k = nu_mask_vox(3,imask)
            icand = int(filtmap(i,j,k))
            filtmap(i,j,k) = int(max(1, min(n_base, icand)), kind=NU_LABEL_KIND)
        end do
        !$omp end parallel do
    end subroutine clamp_nu_filtmap_labels

    module subroutine log_nu_candidate_selection_counts( candmap, n_base, stage )
        integer(kind=NU_LABEL_KIND), intent(in) :: candmap(:,:,:)
        integer,                     intent(in) :: n_base
        character(len=*),            intent(in) :: stage
        integer, allocatable :: cand_counts(:)
        integer              :: icand, n_candidates, nmask, nvox
        integer              :: i, j, k, imask
        real                 :: pct
        character(len=16)    :: source_tag
        if( .not.allocated(nu_lmask) ) return
        if( .not.allocated(candidate_coords) ) return
        n_candidates = size(candidate_coords)
        if( n_candidates /= n_base ) return
        nmask = n_nu_mask
        if( nmask == 0 ) return
        allocate(cand_counts(n_candidates), source=0)
        !$omp parallel do schedule(static) default(shared) private(imask,i,j,k,icand) reduction(+:cand_counts) proc_bind(close)
        do imask = 1, n_nu_mask
            i = nu_mask_vox(1,imask)
            j = nu_mask_vox(2,imask)
            k = nu_mask_vox(3,imask)
            icand = int(candmap(i,j,k))
            if( icand >= 1 .and. icand <= n_candidates ) cand_counts(icand) = cand_counts(icand) + 1
        end do
        !$omp end parallel do
        write(logfhandle,'(A,A)') '>>> NU candidate label assignments ', trim(stage)
        write(logfhandle,'(A,I12)') '    Mask voxels: ', nmask
        write(logfhandle,'(A)') '    Source      Bank  Coord      LP(A)        Voxels    Pct mask'
        do icand = 1, n_candidates
            nvox = cand_counts(icand)
            pct = 100. * real(nvox) / real(nmask)
            if( nu_label_is_aux_replacement(icand) )then
                source_tag = 'AuxReplace'
            else
                source_tag = 'Base'
            endif
            write(logfhandle,'(4X,A10,2X,I4,2X,F7.2,2X,F9.3,2X,I12,2X,F8.2,A)') &
                &source_tag, icand, candidate_coords(icand), nu_label_lowpass_limit(icand), nvox, pct, '%'
        end do
        deallocate(cand_counts)
    end subroutine log_nu_candidate_selection_counts

    subroutine log_nu_aux_replacement_margin_stats()
        integer :: ibase, n_base, nmask, nwins
        integer :: imask
        real    :: best_base, margin, margin_sum, win_margin_sum, avg_margin, avg_win_margin, pct
        if( .not.allocated(dmats_mask) ) return
        if( .not.allocated(nu_lmask) ) return
        if( .not.allocated(candidate_coords) ) return
        if( .not.allocated(nu_mask_vox) ) return
        n_base = size(cutoff_finds)
        if( n_base < 2 ) return
        if( .not.nu_label_is_aux_replacement(n_base) ) return
        nmask = n_nu_mask
        if( nmask == 0 ) return
        nwins = 0
        margin_sum = 0.
        win_margin_sum = 0.
        !$omp parallel do schedule(static) default(shared) &
        !$omp private(imask,ibase,best_base,margin) reduction(+:nwins,margin_sum,win_margin_sum) proc_bind(close)
        do imask = 1, n_nu_mask
            best_base = dmats_mask(imask,1)
            do ibase = 2, n_base - 1
                best_base = min(best_base, dmats_mask(imask,ibase))
            end do
            margin = best_base - dmats_mask(imask,n_base)
            margin_sum = margin_sum + margin
            if( margin > 0. )then
                nwins = nwins + 1
                win_margin_sum = win_margin_sum + margin
            endif
        end do
        !$omp end parallel do
        avg_margin = margin_sum / real(nmask)
        avg_win_margin = 0.
        if( nwins > 0 ) avg_win_margin = win_margin_sum / real(nwins)
        pct = 100. * real(nwins) / real(nmask)
        write(logfhandle,'(A)') '>>> NU auxiliary replacement unary margins versus best coarser retained label'
        write(logfhandle,'(A)') '    Positive margin means the replacement label has the lower unary objective.'
        write(logfhandle,'(A,F8.3,A,I8,2X,F8.2,A,2X,F12.5,2X,F12.5)') &
            &'    Replacement LP(A): ', nu_aux_replacement_resolution, '; wins: ', nwins, pct, '%', &
            &avg_margin, avg_win_margin
    end subroutine log_nu_aux_replacement_margin_stats

    module subroutine log_nu_candidate_coords
        integer :: icand
        if( .not.allocated(candidate_coords) ) return
        write(logfhandle,'(A)', advance='no') '>>> NU ordered-label smoothing candidate coordinates:'
        do icand = 1, size(candidate_coords)
            write(logfhandle,'(1X,F6.2)', advance='no') candidate_coords(icand)
        end do
        write(logfhandle,*)
    end subroutine log_nu_candidate_coords

    subroutine log_nu_objective_smoothing_bank()
        integer           :: i
        real              :: lp_angstrom, radius_angstrom
        character(len=10) :: source_tag
        write(logfhandle,'(A,F6.2,A,F6.2,A,F7.2,A)') &
            &'>>> NU objective AWF smoothing: radius_A=', NU_OBJECTIVE_SMOOTH_RADIUS_FRAC, &
            &' * AWF * LP(A), AWF=', NU_OBJECTIVE_SMOOTH_AWF, &
            &', cap=', NU_OBJECTIVE_SMOOTH_MAX_RADIUS_A, ' A'
        write(logfhandle,'(A)') '    Source  Bank  Fourier k    LP(A)  Radius(A)  Radius(px)'
        do i = 1, size(cutoff_finds)
            lp_angstrom = nu_label_lowpass_limit(i)
            radius_angstrom = nu_objective_smooth_radius_angstrom(lp_angstrom)
            if( nu_label_is_aux_replacement(i) )then
                source_tag = 'AuxReplace'
            else
                source_tag = 'Base'
            endif
            write(logfhandle,'(4X,A10,2X,I4,2X,I9,2X,F7.3,2X,F9.3,2X,I10)') &
                &source_tag, i, cutoff_finds(i), lp_angstrom, radius_angstrom, &
                &nu_objective_smooth_radius_pixels(lp_angstrom)
        end do
    end subroutine log_nu_objective_smoothing_bank

    module real function nu_candidate_coord_for_label( ilabel )
        integer, intent(in) :: ilabel
        if( allocated(candidate_coords) )then
            if( ilabel >= 1 .and. ilabel <= size(candidate_coords) )then
                nu_candidate_coord_for_label = candidate_coords(ilabel)
                return
            endif
        endif
        nu_candidate_coord_for_label = real(ilabel)
    end function nu_candidate_coord_for_label

end submodule simple_nu_filter_bank
