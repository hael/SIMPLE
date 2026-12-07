!@descr: simple nu filter stats implementation for volume-domain nonuniform filtering
submodule (simple_nu_filter) simple_nu_filter_stats
use simple_string_utils, only: log_item
implicit none
#include "simple_local_flags.inc"

contains

    module subroutine pack_filtmap_lowpass_limits( lowpass_vals, mask )
        real,    allocatable, intent(inout) :: lowpass_vals(:)
        logical, optional, intent(in)       :: mask(:,:,:)
        integer :: i, j, k, imask, nvals, ival
        if( .not.allocated(filtmap) ) THROW_HARD('filtmap not allocated; run optimize_nu_cutoff_finds before pack_filtmap_lowpass_limits')
        call require_valid_stats_mask(mask, 'pack_filtmap_lowpass_limits')
        nvals = count_active_nu_mask(mask)
        if( allocated(lowpass_vals) ) deallocate(lowpass_vals)
        allocate(lowpass_vals(nvals), source=0.)
        ival = 0
        if( present(mask) )then
            do k = 1, ldim(3)
                do j = 1, ldim(2)
                    do i = 1, ldim(1)
                        if( .not.active_nu_mask_at(mask, i, j, k) ) cycle
                        ival = ival + 1
                        lowpass_vals(ival) = nu_label_lowpass_limit(int(filtmap(i,j,k)))
                    end do
                end do
            end do
        else
            do imask = 1, n_nu_mask
                i = nu_mask_vox(1,imask)
                j = nu_mask_vox(2,imask)
                k = nu_mask_vox(3,imask)
                ival = ival + 1
                lowpass_vals(ival) = nu_label_lowpass_limit(int(filtmap(i,j,k)))
            end do
        endif
    end subroutine pack_filtmap_lowpass_limits

    module subroutine calc_filtmap_lowpass_stats( statvars, mask )
        type(stats_struct), intent(out)          :: statvars
        logical,            optional, intent(in) :: mask(:,:,:)
        integer, allocatable :: counts(:)
        real,    allocatable :: percentages(:)
        integer              :: icut, nselected, pos1, pos2
        real(dp)             :: lp_dp, nr_dp, sum_dp, sumsq_dp, var_dp
        if( .not.allocated(filtmap) ) THROW_HARD('filtmap not allocated; run optimize_nu_cutoff_finds before calc_filtmap_lowpass_stats')
        if( .not.allocated(cutoff_finds) ) THROW_HARD('cutoff_finds not allocated; run setup_nu_dmats before calc_filtmap_lowpass_stats')
        allocate(counts(size(cutoff_finds)), percentages(size(cutoff_finds)))
        call calc_filtmap_lowpass_histogram(counts, percentages, mask)
        nselected = sum(counts)
        if( nselected == 0 ) THROW_HARD('No local resolution values selected in calc_filtmap_lowpass_stats')
        sum_dp = 0._dp
        sumsq_dp = 0._dp
        do icut = 1, size(cutoff_finds)
            if( counts(icut) == 0 ) cycle
            lp_dp = real(nu_label_lowpass_limit(icut), dp)
            sum_dp   = sum_dp   + real(counts(icut), dp) * lp_dp
            sumsq_dp = sumsq_dp + real(counts(icut), dp) * lp_dp * lp_dp
        end do
        nr_dp = real(nselected, dp)
        statvars%avg = real(sum_dp / nr_dp)
        var_dp = 0._dp
        if( nselected > 1 ) var_dp = max(0._dp, (sumsq_dp - sum_dp * sum_dp / nr_dp) / (nr_dp - 1._dp))
        statvars%sdev = real(sqrt(var_dp))
        pos1 = (nselected + 1) / 2
        pos2 = (nselected + 2) / 2
        statvars%med = 0.5 * (lowpass_histogram_value_at(counts, pos1) + &
            &lowpass_histogram_value_at(counts, pos2))
        statvars%minv = lowpass_histogram_value_at(counts, 1)
        statvars%maxv = lowpass_histogram_value_at(counts, nselected)
        deallocate(counts, percentages)
    end subroutine calc_filtmap_lowpass_stats

    module subroutine calc_filtmap_lowpass_histogram( counts, percentages, mask )
        integer, intent(out)          :: counts(:)
        real,    intent(out)          :: percentages(:)
        logical, optional, intent(in) :: mask(:,:,:)
        integer :: i, j, k, imask, icut, nselected
        if( .not.allocated(filtmap)                 ) THROW_HARD('filtmap not allocated; run optimize_nu_cutoff_finds before calc_filtmap_lowpass_histogram')
        if( .not.allocated(cutoff_finds)            ) THROW_HARD('cutoff_finds not allocated; run setup_nu_dmats before calc_filtmap_lowpass_histogram')
        if( size(counts) /= size(cutoff_finds)      ) THROW_HARD('counts size mismatch in calc_filtmap_lowpass_histogram')
        if( size(percentages) /= size(cutoff_finds) ) THROW_HARD('percentages size mismatch in calc_filtmap_lowpass_histogram')
        call require_valid_stats_mask(mask, 'calc_filtmap_lowpass_histogram')
        nselected = count_active_nu_mask(mask)
        counts       = 0
        percentages  = 0.
        if( nselected == 0 ) return
        if( present(mask) )then
            !$omp parallel do collapse(3) schedule(static) default(shared) &
            !$omp private(i,j,k,icut) reduction(+:counts) proc_bind(close)
            do k = 1, ldim(3)
                do j = 1, ldim(2)
                    do i = 1, ldim(1)
                        if( .not.active_nu_mask_at(mask, i, j, k) ) cycle
                        icut = int(filtmap(i,j,k))
                        if( icut < 1 .or. icut > size(cutoff_finds) ) cycle
                        counts(icut) = counts(icut) + 1
                    end do
                end do
            end do
            !$omp end parallel do
        else
            !$omp parallel do schedule(static) default(shared) &
            !$omp private(imask,i,j,k,icut) reduction(+:counts) proc_bind(close)
            do imask = 1, n_nu_mask
                i = nu_mask_vox(1,imask)
                j = nu_mask_vox(2,imask)
                k = nu_mask_vox(3,imask)
                icut = int(filtmap(i,j,k))
                if( icut < 1 .or. icut > size(cutoff_finds) ) cycle
                counts(icut) = counts(icut) + 1
            end do
            !$omp end parallel do
        endif
        do icut = 1, size(cutoff_finds)
            percentages(icut) = 100. * real(counts(icut)) / real(nselected)
        end do
    end subroutine calc_filtmap_lowpass_histogram

    !> Finest label (ranked by low-pass limit, so the auxiliary orders correctly) whose cumulative population
    !! reaches min_assigned_pct (default NU_ALIGN_LP_MIN_ASSIGNED_PCT) of the assigned voxels and, if given,
    !! min_signal_pct of the signal voxels (assigned minus the background clamp, returned in n_signal).
    module real function get_nu_filtmap_finest_selected_lp( mask, min_assigned_pct, min_signal_pct, n_signal )
        logical, optional, intent(in)  :: mask(:,:,:)
        real,    optional, intent(in)  :: min_assigned_pct
        real,    optional, intent(in)  :: min_signal_pct
        integer, optional, intent(out) :: n_signal
        real                 :: min_pct
        integer, allocatable :: counts(:)
        real,    allocatable :: percentages(:), label_lps(:)
        logical, allocatable :: visited(:)
        integer              :: ilabel, pick, n_assigned, needed, cum, n_sig
        if( .not.allocated(filtmap) )then
            THROW_HARD('filtmap not allocated; run optimize_nu_cutoff_finds before get_nu_filtmap_finest_selected_lp')
        endif
        if( .not.allocated(cutoff_finds) )then
            THROW_HARD('cutoff_finds not allocated; run setup_nu_dmats before get_nu_filtmap_finest_selected_lp')
        endif
        call require_valid_stats_mask(mask, 'get_nu_filtmap_finest_selected_lp')
        get_nu_filtmap_finest_selected_lp = 0.
        allocate(counts(size(cutoff_finds)), percentages(size(cutoff_finds)))
        call calc_filtmap_lowpass_histogram(counts, percentages, mask)
        n_assigned = sum(counts)
        n_sig = n_assigned - count_nu_solvent_clamped(mask)
        n_sig = max(0, min(n_assigned, n_sig))
        if( present(n_signal) ) n_signal = n_sig
        min_pct = NU_ALIGN_LP_MIN_ASSIGNED_PCT
        if( present(min_assigned_pct) ) min_pct = max(0., min_assigned_pct)
        if( n_assigned > 0 )then
            needed = min(n_assigned, max(1, ceiling(real(n_assigned) * min_pct / 100.)))
            if( present(min_signal_pct) )then
                if( min_signal_pct > 0. .and. n_sig > 0 ) needed = max(needed, &
                    &min(n_assigned, ceiling(real(n_sig) * min_signal_pct / 100.)))
            endif
            allocate(label_lps(size(cutoff_finds)), visited(size(cutoff_finds)))
            do ilabel = 1, size(cutoff_finds)
                label_lps(ilabel) = nu_label_lowpass_limit(ilabel)
            end do
            visited = .false.
            cum     = 0
            do
                pick = 0
                do ilabel = 1, size(cutoff_finds)
                    if( visited(ilabel) ) cycle
                    if( pick == 0 )then
                        pick = ilabel
                    else if( label_lps(ilabel) < label_lps(pick) )then
                        pick = ilabel
                    endif
                end do
                if( pick == 0 ) exit
                visited(pick) = .true.
                cum = cum + counts(pick)
                if( cum >= needed )then
                    get_nu_filtmap_finest_selected_lp = label_lps(pick)
                    exit
                endif
            end do
            deallocate(label_lps, visited)
        endif
        deallocate(counts, percentages)
    end function get_nu_filtmap_finest_selected_lp

    module subroutine print_filtmap_lowpass_histogram( mask )
        logical, optional, intent(in) :: mask(:,:,:)
        integer,          allocatable :: counts(:)
        real,             allocatable :: percentages(:)
        integer                       :: icut
        character(len=7)              :: cell
        character(len=:), allocatable :: lps, pcts
        if( .not.allocated(cutoff_finds) ) THROW_HARD('cutoff_finds not allocated; run setup_nu_dmats before print_filtmap_lowpass_histogram')
        if( .not.nu_l_report ) return
        allocate(counts(size(cutoff_finds)), percentages(size(cutoff_finds)))
        call calc_filtmap_lowpass_histogram(counts, percentages, mask)
        ! two aligned rows: each label's low-pass (* the auxiliary member) and its share of the mask's voxels
        lps  = ''
        pcts = ''
        do icut = 1, size(cutoff_finds)
            write(cell,'(F7.2)') nu_label_lowpass_limit(icut)
            lps = lps//cell//merge('*', ' ', nu_label_is_aux_replacement(icut))
            write(cell,'(F7.2)') percentages(icut)
            pcts = pcts//cell//' '
        end do
        write(logfhandle,'(A)') log_item('NU LOW-PASS (A)', trim(lps(2:)))
        write(logfhandle,'(A)') log_item('NU VOXELS (%)', trim(pcts(2:)))
        deallocate(counts, percentages)
    end subroutine print_filtmap_lowpass_histogram

    module subroutine print_nu_filtmap_lowpass_stats( mask )
        logical, optional, intent(in) :: mask(:,:,:)
        type(stats_struct) :: statvars
        integer            :: nbase
        if( NU_DEV_OUTPUT .and. nu_l_report )then
            nbase = count_active_nu_mask(mask)
            if( nbase == 0 )then
                write(logfhandle,'(A)') '>>> No low-pass selections remain after NU optimization'
            else
                call calc_filtmap_lowpass_stats(statvars, mask)
                write(logfhandle,'(A)') ''
                write(logfhandle,'(A)') '>>> NU FILTER LOCAL RESOLUTION SUMMARY'
                write(logfhandle,'(A,I12)') '    Voxels analyzed: ', nbase
                write(logfhandle,'(A)')     '              Mean    Median     Sigma       Min       Max'
                write(logfhandle,'(A,5F10.3)') '    Angstrom ', statvars%avg, statvars%med, &
                    &statvars%sdev, statvars%minv, statvars%maxv
                write(logfhandle,'(A)') ''
            endif
        endif
        call print_filtmap_lowpass_histogram(mask)
    end subroutine print_nu_filtmap_lowpass_stats

    module subroutine analyze_filtmap_neighbor_continuity( mask )
        logical, optional, intent(in) :: mask(:,:,:)
        integer              :: i, j, k, di, dj, dk, ni, nj, nk
        integer              :: lp_i, lp_j, step_diff, n_penalized_neighbors
        integer              :: n_total_neighbor_pairs, n_transition_pairs, n_voxels_with_penalized_jump, nx, ny, nz, ii
        integer              :: thresh, n_analyzed, n_identical_pairs, n_one_step_pairs, n_penalized_jump_pairs
        integer              :: max_step_diff
        integer, allocatable :: stepdiff_counts(:)
        real                 :: coord_i, coord_j, pct, pct_vox, pct_transitions, pct_penalized
        logical              :: l_count_pair
        if( .not.allocated(filtmap)      ) THROW_HARD('filtmap not allocated; run optimize_nu_cutoff_finds before analyze_filtmap_neighbor_continuity')
        if( .not.allocated(cutoff_finds) ) THROW_HARD('cutoff_finds not allocated; run setup_nu_dmats before analyze_filtmap_neighbor_continuity')
        call require_valid_stats_mask(mask, 'analyze_filtmap_neighbor_continuity')
        thresh = DISCONT_STEP_THRESH
        nx = ldim(1)
        ny = ldim(2)
        nz = ldim(3)
        max_step_diff = max(1, size(cutoff_finds) - 1)
        allocate(stepdiff_counts(max_step_diff), source=0)
        n_voxels_with_penalized_jump = 0
        n_total_neighbor_pairs      = 0
        n_transition_pairs          = 0
        n_identical_pairs           = 0
        n_one_step_pairs            = 0
        n_penalized_jump_pairs      = 0
        !$omp parallel do collapse(3) schedule(static) default(shared) &
        !$omp private(i,j,k,di,dj,dk,ni,nj,nk,lp_i,lp_j,step_diff,n_penalized_neighbors, &
        !$omp coord_i,coord_j,l_count_pair) &
        !$omp reduction(+:n_total_neighbor_pairs,n_transition_pairs,n_voxels_with_penalized_jump, &
        !$omp n_identical_pairs,n_one_step_pairs,n_penalized_jump_pairs,stepdiff_counts)
        do k = 1, nz
            do j = 1, ny
                do i = 1, nx
                    if( .not.active_nu_mask_at(mask, i, j, k) ) cycle
                    lp_i = int(filtmap(i,j,k))
                    coord_i = nu_candidate_coord_for_label(lp_i)
                    n_penalized_neighbors = 0
                    do dk = -1, 1
                        do dj = -1, 1
                            do di = -1, 1
                                if( di == 0 .and. dj == 0 .and. dk == 0 ) cycle
                                ni = i + di
                                nj = j + dj
                                nk = k + dk
                                if( ni < 1 .or. ni > nx ) cycle
                                if( nj < 1 .or. nj > ny ) cycle
                                if( nk < 1 .or. nk > nz ) cycle
                                if( .not.active_nu_mask_at(mask, ni, nj, nk) ) cycle
                                lp_j = int(filtmap(ni,nj,nk))
                                coord_j = nu_candidate_coord_for_label(lp_j)
                                step_diff = nint(abs(coord_i - coord_j))
                                if( step_diff > thresh ) n_penalized_neighbors = n_penalized_neighbors + 1
                                l_count_pair = dk > 0 .or. (dk == 0 .and. dj > 0) .or. &
                                    &(dk == 0 .and. dj == 0 .and. di > 0)
                                if( .not.l_count_pair ) cycle
                                n_total_neighbor_pairs = n_total_neighbor_pairs + 1
                                if( step_diff == 0 )then
                                    n_identical_pairs = n_identical_pairs + 1
                                else
                                    n_transition_pairs = n_transition_pairs + 1
                                    if( step_diff <= thresh )then
                                        n_one_step_pairs = n_one_step_pairs + 1
                                    else
                                        n_penalized_jump_pairs = n_penalized_jump_pairs + 1
                                    endif
                                    if( step_diff >= 1 .and. step_diff <= max_step_diff ) &
                                        &stepdiff_counts(step_diff) = stepdiff_counts(step_diff) + 1
                                endif
                            end do
                        end do
                    end do
                    if( n_penalized_neighbors > 0 ) n_voxels_with_penalized_jump = &
                        &n_voxels_with_penalized_jump + 1
                end do
            end do
        end do
        !$omp end parallel do
        n_analyzed = count_active_nu_mask(mask)
        pct_vox = 0.
        if( n_analyzed > 0 ) pct_vox = 100. * real(n_voxels_with_penalized_jump) / real(n_analyzed)
        pct_transitions = 0.
        pct_penalized = 0.
        if( n_total_neighbor_pairs > 0 )then
            pct_transitions = 100. * real(n_transition_pairs) / real(n_total_neighbor_pairs)
            pct_penalized = 100. * real(n_penalized_jump_pairs) / real(n_total_neighbor_pairs)
        endif
        write(logfhandle,'(A)') ''
        write(logfhandle,'(A)') '>>> NU NEIGHBOR CONTINUITY'
        write(logfhandle,'(A,I0,A)') '    Potts-tolerated retained-bank transition: <= ', thresh, ' coordinate step(s)'
        write(logfhandle,'(A,I0,A)') '    Penalized retained-bank jump: > ', thresh, ' coordinate step(s)'
        write(logfhandle,'(A,I12)') '    Voxels analyzed: ', n_analyzed
        write(logfhandle,'(A,I12,A,F8.2,A)') '    Voxels touching a penalized retained-bank jump: ', &
            &n_voxels_with_penalized_jump, ' (', pct_vox, '%)'
        if( n_total_neighbor_pairs > 0 ) then
            write(logfhandle,'(A,I14)') '    Neighbor pairs examined (unique links): ', n_total_neighbor_pairs
            pct = 100. * real(n_identical_pairs) / real(n_total_neighbor_pairs)
            write(logfhandle,'(A,I14,A,F8.2,A)') '      identical:          ', n_identical_pairs, ' (', pct, '%)'
            pct = 100. * real(n_one_step_pairs) / real(n_total_neighbor_pairs)
            write(logfhandle,'(A,I14,A,F8.2,A)') '      tolerated step:     ', n_one_step_pairs, ' (', pct, '%)'
            write(logfhandle,'(A,I14,A,F8.2,A)') '      penalized jump:     ', n_penalized_jump_pairs, ' (', pct_penalized, '%)'
            write(logfhandle,'(A,I14,A,F8.2,A)') '      transition total:   ', n_transition_pairs, ' (', pct_transitions, '%)'
        endif
        write(logfhandle,'(A)') '    Retained-bank coordinate-step difference distribution:'
        write(logfhandle,'(A)') '      Step           Pairs       Pct    Class'
        if( n_total_neighbor_pairs > 0 )then
            pct = 100. * real(n_identical_pairs) / real(n_total_neighbor_pairs)
            write(logfhandle,'(6X,I4,2X,I14,2X,F8.3,4X,A)') 0, n_identical_pairs, pct, 'identical'
        endif
        if( n_total_neighbor_pairs > 0 )then
            do ii = 1, max_step_diff
                if( stepdiff_counts(ii) > 0 ) then
                    pct = 100. * real(stepdiff_counts(ii)) / real(n_total_neighbor_pairs)
                    if( ii <= thresh )then
                        write(logfhandle,'(6X,I4,2X,I14,2X,F8.3,4X,A)') &
                            &ii, stepdiff_counts(ii), pct, 'tolerated step'
                    else
                        write(logfhandle,'(6X,I4,2X,I14,2X,F8.3,4X,A)') &
                            &ii, stepdiff_counts(ii), pct, 'penalized jump'
                    endif
                end if
            end do
        endif
        if( n_total_neighbor_pairs > 0 ) then
            if( pct_penalized <= 1. ) then
                write(logfhandle,'(A)') &
                    &'    Continuity assessment: low penalized-jump rate; label prior is behaving well'
            else if( pct_penalized <= 5. ) then
                write(logfhandle,'(A)') &
                    &'    Continuity assessment: moderate penalized-jump rate; inspect larger-jump structure'
            else
                write(logfhandle,'(A)') &
                    &'    Continuity assessment: high penalized-jump rate; inspect mask support, objective maps, and label-prior convergence'
            end if
        else
            write(logfhandle,'(A)') '    Continuity assessment: no neighbor pairs found in mask; analysis is inconclusive'
        end if
        write(logfhandle,'(A)') ''
        deallocate(stepdiff_counts)
    end subroutine analyze_filtmap_neighbor_continuity

    module subroutine get_nu_local_resolution_map( resmap )
        class(image), intent(inout) :: resmap
        if( .not.allocated(filtmap) ) &
            &THROW_HARD('filtmap not allocated; run optimize_nu_cutoff_finds before get_nu_local_resolution_map')
        call fill_nu_local_resolution_map(resmap, filtmap)
    end subroutine get_nu_local_resolution_map

    module subroutine fill_nu_local_resolution_map( resmap, labels )
        class(image),                intent(inout) :: resmap
        integer(kind=NU_LABEL_KIND), intent(in)    :: labels(:,:,:)
        real(kind=c_float), pointer :: rmat(:,:,:)
        real                        :: lp_angstrom
        integer                     :: i, j, k, imask, ilabel
        if( .not.allocated(cutoff_finds) ) &
            &THROW_HARD('cutoff_finds not allocated; run setup_nu_dmats before get_nu_local_resolution_map')
        call require_valid_stats_mask(caller='get_nu_local_resolution_map')
        call resmap%new(ldim, smpd, wthreads=.false.)
        call resmap%get_rmat_ptr(rmat)
        rmat(:ldim(1),:ldim(2),:ldim(3)) = 0.
        !$omp parallel do schedule(static) default(shared) private(imask,i,j,k,ilabel,lp_angstrom) proc_bind(close)
        do imask = 1, n_nu_mask
            i = nu_mask_vox(1,imask)
            j = nu_mask_vox(2,imask)
            k = nu_mask_vox(3,imask)
            ilabel = int(labels(i,j,k))
            if( ilabel < 1 .or. ilabel > size(cutoff_finds) ) cycle
            lp_angstrom = nu_label_lowpass_limit(ilabel)
            if( lp_angstrom <= TINY ) cycle
            rmat(i,j,k) = lp_angstrom
        end do
        !$omp end parallel do
        nullify(rmat)
    end subroutine fill_nu_local_resolution_map

    module subroutine write_nu_local_resolution_map( fname, mask )
        class(string),     intent(in)           :: fname
        logical,           optional, intent(in) :: mask(:,:,:)
        real(kind=c_float),   pointer :: rmat(:,:,:)
        type(image)                   :: resmap
        real                          :: lp_angstrom
        integer                       :: i, j, k, ilabel, n_written
        if( present(mask) )then
            if( .not.allocated(filtmap) ) &
                &THROW_HARD('filtmap not allocated; run optimize_nu_cutoff_finds before write_nu_local_resolution_map')
            if( .not.allocated(cutoff_finds) ) &
                &THROW_HARD('cutoff_finds not allocated; run setup_nu_dmats before write_nu_local_resolution_map')
            call require_valid_stats_mask(mask, 'write_nu_local_resolution_map')
            call resmap%new(ldim, smpd, wthreads=.false.)
            call resmap%get_rmat_ptr(rmat)
            rmat(:ldim(1),:ldim(2),:ldim(3)) = 0.
            !$omp parallel do collapse(3) schedule(static) default(shared) &
            !$omp private(i,j,k,ilabel,lp_angstrom) proc_bind(close)
            do k = 1, ldim(3)
                do j = 1, ldim(2)
                    do i = 1, ldim(1)
                        if( .not.active_nu_mask_at(mask, i, j, k) ) cycle
                        ilabel = int(filtmap(i,j,k))
                        if( ilabel < 1 .or. ilabel > size(cutoff_finds) ) cycle
                        lp_angstrom = nu_label_lowpass_limit(ilabel)
                        if( lp_angstrom <= TINY ) cycle
                        rmat(i,j,k) = lp_angstrom
                    end do
                end do
            end do
            !$omp end parallel do
        else
            call get_nu_local_resolution_map(resmap)
            call resmap%get_rmat_ptr(rmat)
        endif
        n_written = count(rmat(:ldim(1),:ldim(2),:ldim(3)) > 0.)
        nullify(rmat)
        call resmap%write(fname, del_if_exists=.true.)
        call resmap%kill
        if( NU_DEV_OUTPUT .and. nu_l_report )then
            write(logfhandle,'(A,1X,A)') '>>> Wrote NU local resolution frequency map:', fname%to_char()
            write(logfhandle,'(A,I12)') '    Nonzero voxels: ', n_written
        endif
    end subroutine write_nu_local_resolution_map

    subroutine require_valid_stats_mask( mask, caller )
        logical,          optional, intent(in) :: mask(:,:,:)
        character(len=*), intent(in)           :: caller
        if( present(mask) )then
            if( .not.allocated(filtmap) ) THROW_HARD('filtmap not allocated; '//caller)
            if( any(shape(mask) /= shape(filtmap)) ) THROW_HARD('mask shape mismatch in '//caller)
        else
            if( .not.allocated(nu_lmask) ) THROW_HARD('nu_lmask not allocated; '//caller)
            if( .not.allocated(nu_mask_vox) ) THROW_HARD('nu_mask_vox not allocated; '//caller)
            if( any(shape(nu_lmask) /= ldim) ) THROW_HARD('internal mask shape mismatch in '//caller)
        endif
    end subroutine require_valid_stats_mask

    logical function active_nu_mask_at( mask, i, j, k )
        logical, optional, intent(in) :: mask(:,:,:)
        integer, intent(in)           :: i, j, k
        if( present(mask) )then
            active_nu_mask_at = mask(i,j,k)
            if( allocated(nu_lmask) ) active_nu_mask_at = active_nu_mask_at .and. nu_lmask(i,j,k)
        else
            active_nu_mask_at = nu_lmask(i,j,k)
        endif
    end function active_nu_mask_at

    !> Active NU-mask voxels under the solvent/background clamp (outside the
    !! density envelope); zero when no clamp is armed
    integer function count_nu_solvent_clamped( mask ) result(nclamped)
        logical, optional, intent(in) :: mask(:,:,:)
        integer :: i, j, k, imask
        nclamped = 0
        if( .not. nu_l_solvent_clamp ) return
        if( .not. allocated(nu_solvent_lmask) ) return
        if( present(mask) )then
            !$omp parallel do collapse(3) schedule(static) default(shared) private(i,j,k) reduction(+:nclamped) proc_bind(close)
            do k = 1, ldim(3)
                do j = 1, ldim(2)
                    do i = 1, ldim(1)
                        if( .not.active_nu_mask_at(mask, i, j, k) ) cycle
                        if( nu_solvent_lmask(i,j,k) ) nclamped = nclamped + 1
                    end do
                end do
            end do
            !$omp end parallel do
        else
            !$omp parallel do schedule(static) default(shared) private(imask,i,j,k) reduction(+:nclamped) proc_bind(close)
            do imask = 1, n_nu_mask
                i = nu_mask_vox(1,imask)
                j = nu_mask_vox(2,imask)
                k = nu_mask_vox(3,imask)
                if( nu_solvent_lmask(i,j,k) ) nclamped = nclamped + 1
            end do
            !$omp end parallel do
        endif
    end function count_nu_solvent_clamped

    integer function count_active_nu_mask( mask ) result(nactive)
        logical, optional, intent(in) :: mask(:,:,:)
        integer :: i, j, k
        nactive = 0
        if( present(mask) )then
            !$omp parallel do collapse(3) schedule(static) default(shared) private(i,j,k) reduction(+:nactive) proc_bind(close)
            do k = 1, ldim(3)
                do j = 1, ldim(2)
                    do i = 1, ldim(1)
                        if( .not.active_nu_mask_at(mask, i, j, k) ) cycle
                        nactive = nactive + 1
                    end do
                end do
            end do
            !$omp end parallel do
        else
            nactive = n_nu_mask
        endif
    end function count_active_nu_mask

    real function lowpass_histogram_value_at( counts, pos )
        integer, intent(in) :: counts(:), pos
        integer :: icut, nseen
        if( pos < 1 ) THROW_HARD('invalid order statistic position; lowpass_histogram_value_at')
        nseen = 0
        do icut = size(counts), 1, -1
            nseen = nseen + counts(icut)
            if( nseen >= pos )then
                lowpass_histogram_value_at = nu_label_lowpass_limit(icut)
                return
            endif
        end do
        THROW_HARD('order statistic exceeds histogram count; lowpass_histogram_value_at')
    end function lowpass_histogram_value_at

end submodule simple_nu_filter_stats
