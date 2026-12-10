!@descr: the refinement's density automask measured on one half-map pair, of simple_commanders_test_highlevel
submodule (simple_commanders_test_highlevel) simple_commanders_test_highlevel_automask
implicit none
#include "simple_local_flags.inc"

contains

    !> Runs the assembly's NU filter (nonuniform_filter_state) under automsk=density, its bank capped by the
    !! density-masked FSC, and measures the density envelope. box_crop Fourier-crops the halves first, so the
    !! filter runs at smpd_crop as in refinement. Measure only, no thresholds.
    module subroutine exec_test_automask_modes( self, cline )
        use simple_halfmap_diagnostics,       only: halfmap_diagnostics_result, evaluate_halfmap_pair
        use simple_nu_state_filter,           only: nonuniform_filter_state
        use simple_vol_pproc_policy,          only: state_envelope_fname
        use simple_image_msk,                 only: image_msk
        use simple_test_mask_metrics_fixture, only: mask_metrics, calc_mask_metrics
        use simple_fsc,                       only: phase_rand_fsc
        class(commander_test_automask_modes), intent(inout) :: self
        class(cmdline),                       intent(inout) :: cline
        character(len=*), parameter :: STATS_FNAME = 'automask_modes_stats.txt'
        type(parameters)                 :: params
        type(image)                      :: even, odd, average, even_lp, odd_lp, vol_even, vol_odd, aux_even, aux_odd
        type(image_msk)                  :: mask
        type(halfmap_diagnostics_result) :: diag_none
        type(mask_metrics)               :: metrics
        type(string)                     :: volname, eonames(2)
        real                             :: res05, res0143, cfar, raw05, raw0143, align_lp
        integer                          :: ldim(3), funit
        if( .not. cline%defined('mkdir') ) call cline%set('mkdir', 'yes')
        ! the refinement's NU assembly under the density envelope, which also derives its dilation floor
        call cline%set('filt_mode', 'nonuniform')
        call cline%set('automsk',   'density')
        call params%new(cline)
        call odd%new([params%box,params%box,params%box], params%smpd)
        call even%new([params%box,params%box,params%box], params%smpd)
        call odd%read(params%vols(1))
        call even%read(params%vols(2))
        ldim = params%box_crop
        if( params%box_crop /= params%box )then
            call crop_half(odd)
            call crop_half(even)
            write(logfhandle,'(A,I0,A,F7.3,A)') '>>> AUTOMASK MODES: HALVES CROPPED TO BOX ', params%box_crop, ' (', &
                &params%smpd_crop, ' A/PIXEL)'
        endif
        call average%copy(even)
        call average%add(odd)
        call average%mul(0.5)
        write(logfhandle,'(A)') '>>> AUTOMASK MODES: HALF-MAP FSC WITHOUT A MASK'
        call evaluate_halfmap_pair(1, even, odd, diag_none)
        ! the density envelope's corrected FSC caps the NU bank
        write(logfhandle,'(A)') '>>> AUTOMASK MODES: HALF-MAP FSC IN THE DENSITY ENVELOPE'
        call mask%automask3D(params, average, .false., lp_override=params%envmsklp)
        call corrected_res(mask, res05, res0143)
        ! the metrics read the halves low-passed where the density-masked FSC falls to 0.143
        call even_lp%copy(even)
        call odd_lp%copy(odd)
        call even_lp%bp(0., res0143)
        call odd_lp%bp(0., res0143)
        volname    = 'vol'//MRC_EXT
        eonames(1) = 'vol_even'//MRC_EXT
        eonames(2) = 'vol_odd'//MRC_EXT
        write(logfhandle,'(A)') '>>> AUTOMASK MODES: AUTOMSK=density'
        call vol_even%copy(even)
        call vol_odd%copy(odd)
        call mask%write(state_envelope_fname(1), del_if_exists=.true.)
        call nonuniform_filter_state(params, 1, vol_even, vol_odd, aux_even, aux_odd, .false., &
            &res0143, volname, eonames, align_lp, density_window=mask)
        call calc_mask_metrics(even_lp, odd_lp, mask, params%msk_crop, metrics)
        call masked_raw_res(mask, raw05, raw0143, cfar)
        call report(logfhandle)
        call fopen(funit, FILE=string(STATS_FNAME), STATUS='REPLACE', action='WRITE')
        call report(funit)
        call fclose(funit)
        write(logfhandle,'(A)') '>>> AUTOMASK MODES: WROTE '//STATS_FNAME
        call mask%kill_bimg
        call even%kill
        call odd%kill
        call average%kill
        call even_lp%kill
        call odd_lp%kill
        call diag_none%kill
        call simple_end('**** SIMPLE_TEST_AUTOMASK_MODES NORMAL STOP ****', print_simple=.false.)

    contains

        !> Fourier crop of a native half to box_crop, at smpd_crop
        subroutine crop_half( vol )
            class(image), intent(inout) :: vol
            type(image) :: cropped
            call cropped%new(ldim, params%smpd_crop)
            call vol%fft()
            call vol%clip(cropped)
            call cropped%ifft()
            call vol%copy(cropped)
            call cropped%kill
        end subroutine crop_half

        !> masked FSC with the phase-randomized correction (Chen et al. 2013), Nyquist-clamped
        subroutine corrected_res( mask, r05, r0143 )
            use simple_defs_fsc, only: FSC_PHASE_SEED
            class(image), intent(inout) :: mask
            real,         intent(out)   :: r05, r0143
            real, allocatable :: fsc(:), fsc_t(:), fsc_n(:), fsc_u(:), res(:)
            integer :: onset, status
            logical :: mask_warning
            call phase_rand_fsc(even, odd, mask, 1, FSC_PHASE_SEED, even%get_filtsz(), fsc, fsc_t, fsc_n, fsc_u, onset, status, &
                &mask_warning)
            res = get_resarr(params%box_crop, params%smpd_crop)
            call get_resolution(fsc, res, r05, r0143)
            r05   = max(r05,   2. * params%smpd_crop)
            r0143 = max(r0143, 2. * params%smpd_crop)
        end subroutine corrected_res

        !> FSC and cFAR of the masked halves without the correction: the FSC's gain over the corrected one is
        !! the correlation the mask itself adds
        subroutine masked_raw_res( mask, r05, r0143, cfar_masked )
            class(image), intent(in)  :: mask
            real,         intent(out) :: r05, r0143, cfar_masked
            type(image)                      :: work_even, work_odd
            type(halfmap_diagnostics_result) :: diag
            call work_even%copy(even)
            call work_odd%copy(odd)
            call work_even%mul(mask)
            call work_odd%mul(mask)
            call evaluate_halfmap_pair(1, work_even, work_odd, diag)
            r05         = diag%res_fsc05
            r0143       = diag%res_fsc0143
            cfar_masked = diag%cfar
            call diag%kill
            call work_even%kill
            call work_odd%kill
        end subroutine masked_raw_res

        subroutine report( fu )
            integer, intent(in) :: fu
            write(fu,'(A)') '>>> AUTOMASK MODES: SUMMARY'
            write(fu,'(A,F7.2,A,F7.2,A,F7.4)') 'unmasked half-map FSC=0.5 ', diag_none%res_fsc05, ' A, FSC=0.143 ', &
                &diag_none%res_fsc0143, ' A, cFAR ', diag_none%cfar
            write(fu,'(A,F7.2,A)') 'metrics on the halves low-passed to ', res0143, ' A (density-masked FSC=0.143)'
            write(fu,'(A)') 'vol%: soft mask volume over the box; edge%: soft voxels of the support; capture%: half-map '//&
                &'cross power inside the mask; enrich: capture over vol; corr_in/out: half-map correlation inside the mask '//&
                &'and outside it within mskdiam; FSC: phase-randomization corrected, raw and cFAR: uncorrected masked; '//&
                &'NU_lp: handoff'
            write(fu,'(A8,A7,A9,A7,A9,A8,A9,A9,A8,A9,A9,A9,A7,A7)') 'mode', 'vol%', 'vol_nm3', &
                &'edge%', 'capture%', 'enrich', 'corr_in', 'corr_out', 'FSC0.5', 'FSC0.143', 'raw0.5', 'raw0.143', &
                &'cFAR', 'NU_lp'
            write(fu,'(A8,F7.2,F9.1,F7.2,F9.2,F8.2,F9.4,F9.4,F8.2,F9.2,F9.2,F9.2,F7.3,F7.2)') 'density', &
                &100. * metrics%vol_frac, metrics%vol_nm3, 100. * metrics%edge_frac, &
                &100. * metrics%capture, metrics%enrichment, metrics%corr_in, metrics%corr_out, &
                &res05, res0143, raw05, raw0143, cfar, align_lp
            if( .not. metrics%l_capture ) write(fu,'(A)') '    capture undefined: the halves have no positive cross power'
        end subroutine report

    end subroutine exec_test_automask_modes

end submodule simple_commanders_test_highlevel_automask
