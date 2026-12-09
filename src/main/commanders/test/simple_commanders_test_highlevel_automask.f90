!@descr: the density, nu and order 3D automask modes on one half-map pair, side by side, of simple_commanders_test_highlevel
submodule (simple_commanders_test_highlevel) simple_commanders_test_highlevel_automask
implicit none
#include "simple_local_flags.inc"

contains

    !> Each mode runs the assembly's NU filter (nonuniform_filter_state) in its own subdirectory on one shared bank,
    !! capped by the density-masked FSC for this comparison; only the mask differs. box_crop Fourier-crops the
    !! halves first, so the modes run at smpd_crop as in refinement. Measure only, no thresholds.
    module subroutine exec_test_automask_modes( self, cline )
        use simple_defs_automask,       only: ORDER_ENVMASK_FBODY
        use simple_halfmap_diagnostics, only: halfmap_diagnostics_result, evaluate_halfmap_pair
        use simple_nu_state_filter,     only: nonuniform_filter_state
        use simple_image_msk,           only: image_msk
        use simple_mask_metrics,        only: mask_metrics, calc_mask_metrics, mask_dice
        use simple_fsc,                 only: phase_rand_fsc
        class(commander_test_automask_modes), intent(inout) :: self
        class(cmdline),                       intent(inout) :: cline
        integer,          parameter :: NMODES        = 3
        character(len=7), parameter :: MODES(NMODES) = [character(len=7) :: 'density', 'nu', 'order']
        character(len=*), parameter :: STATS_FNAME   = 'automask_modes_stats.txt'
        type(parameters)                 :: params
        type(image)                      :: even, odd, average, even_lp, odd_lp, vol_even, vol_odd, aux_even, aux_odd
        type(image_msk)                  :: masks(NMODES)
        type(halfmap_diagnostics_result) :: diag_none
        type(mask_metrics)               :: metrics(NMODES)
        type(string)                     :: cwd, volname, eonames(2), mask_fname
        character(len=24)                :: sources(NMODES)
        real                             :: res05(NMODES), res0143(NMODES), cfar(NMODES), raw05(NMODES), raw0143(NMODES), align_lp(NMODES)
        real                             :: dice(NMODES,NMODES), lp_metrics, dens_res05, dens_res0143
        integer                          :: ldim(3), imode, jmode, funit
        if( .not. cline%defined('mkdir') ) call cline%set('mkdir', 'yes')
        ! nu and order need the NU filter; density shares it so the three differ only by their mask.
        ! automsk=density derives the envelope's dilation floor; each mode sets params%automsk below.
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
        ! the density envelope is the density mode's mask; its corrected FSC caps the bank of every mode
        write(logfhandle,'(A)') '>>> AUTOMASK MODES: HALF-MAP FSC IN THE DENSITY ENVELOPE'
        call masks(1)%automask3D(params, average, .false., lp_override=params%envmsklp)
        call corrected_res(masks(1), dens_res05, dens_res0143)
        ! the metrics read the halves low-passed where the density-masked FSC falls to 0.143
        lp_metrics = dens_res0143
        call even_lp%copy(even)
        call odd_lp%copy(odd)
        call even_lp%bp(0., lp_metrics)
        call odd_lp%bp(0., lp_metrics)
        volname    = 'vol'//MRC_EXT
        eonames(1) = 'vol_even'//MRC_EXT
        eonames(2) = 'vol_odd'//MRC_EXT
        call simple_getcwd(cwd)
        do imode = 1, NMODES
            write(logfhandle,'(A)') '>>> AUTOMASK MODES: AUTOMSK='//trim(MODES(imode))
            call simple_mkdir(trim(MODES(imode)))
            call simple_chdir(trim(MODES(imode)))
            params%automsk = MODES(imode)
            call vol_even%copy(even)
            call vol_odd%copy(odd)
            call nonuniform_filter_state(params, 1, vol_even, vol_odd, aux_even, aux_odd, .false., &
                &dens_res0143, volname, eonames, align_lp(imode))
            select case(imode)
                case(1)
                    sources(imode) = 'density envelope'
                case(2)
                    mask_fname = NU_ENVMASK_FBODY//int2str_pad(1,2)//MRC_EXT
                    call read_mode_mask(mask_fname, 'NU evidence envelope', 'density fallback')
                case(3)
                    mask_fname = ORDER_ENVMASK_FBODY//int2str_pad(1,2)//MRC_EXT
                    call read_mode_mask(mask_fname, 'order mask', 'order off, density')
            end select
            ! each folder keeps only its own mode's mask: the state filter writes the density envelope in every mode
            if( imode /= 1 ) call del_mask(string(AUTOMASK_FBODY//int2str_pad(1,2)//MRC_EXT))
            call simple_chdir(cwd)
            call calc_mask_metrics(even_lp, odd_lp, masks(imode), params%msk_crop, metrics(imode))
            call corrected_res(masks(imode), res05(imode), res0143(imode))
            call masked_raw_res(masks(imode), raw05(imode), raw0143(imode), cfar(imode))
        end do
        do imode = 1, NMODES
            do jmode = 1, NMODES
                dice(imode,jmode) = mask_dice(masks(imode), masks(jmode))
            end do
        end do
        call report(logfhandle)
        call fopen(funit, FILE=string(STATS_FNAME), STATUS='REPLACE', action='WRITE')
        call report(funit)
        call fclose(funit)
        write(logfhandle,'(A)') '>>> AUTOMASK MODES: WROTE '//STATS_FNAME
        do imode = 1, NMODES
            call masks(imode)%kill_bimg
        end do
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

        !> the mode's mask file in the current directory, or the density envelope when the mode wrote none
        subroutine read_mode_mask( fname, src_file, src_fallback )
            class(string),    intent(in) :: fname
            character(len=*), intent(in) :: src_file, src_fallback
            if( file_exists(fname) )then
                call masks(imode)%new(ldim, params%smpd_crop)
                call masks(imode)%read(fname)
                sources(imode) = src_file
            else
                call masks(imode)%copy(masks(1))
                sources(imode) = src_fallback
            endif
        end subroutine read_mode_mask

        subroutine del_mask( fname )
            class(string), intent(in) :: fname
            if( file_exists(fname) ) call del_file(fname)
        end subroutine del_mask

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
            integer :: i
            write(fu,'(A)') '>>> AUTOMASK MODES: SUMMARY'
            write(fu,'(A,F7.2,A,F7.2,A,F7.4)') 'unmasked half-map FSC=0.5 ', diag_none%res_fsc05, ' A, FSC=0.143 ', &
                &diag_none%res_fsc0143, ' A, cFAR ', diag_none%cfar
            write(fu,'(A,F7.2,A)') 'metrics on the halves low-passed to ', lp_metrics, &
                &' A (density-masked FSC=0.143); NU bank shared by all modes'
            write(fu,'(A)') 'vol%: soft mask volume over the box; edge%: soft voxels of the support; capture%: half-map '//&
                &'cross power inside the mask; enrich: capture over vol; corr_in/out: half-map correlation inside the mask '//&
                &'and outside it within mskdiam; FSC: phase-randomization corrected, raw and cFAR: uncorrected masked; '//&
                &'NU_lp: handoff'
            write(fu,'(A8,1X,A20,A7,A9,A7,A9,A8,A9,A9,A8,A9,A9,A9,A7,A7)') 'mode', 'mask source', 'vol%', 'vol_nm3', &
                &'edge%', 'capture%', 'enrich', 'corr_in', 'corr_out', 'FSC0.5', 'FSC0.143', 'raw0.5', 'raw0.143', &
                &'cFAR', 'NU_lp'
            do i = 1, NMODES
                write(fu,'(A8,1X,A20,F7.2,F9.1,F7.2,F9.2,F8.2,F9.4,F9.4,F8.2,F9.2,F9.2,F9.2,F7.3,F7.2)') trim(MODES(i)), &
                    &sources(i), 100. * metrics(i)%vol_frac, metrics(i)%vol_nm3, 100. * metrics(i)%edge_frac, &
                    &100. * metrics(i)%capture, metrics(i)%enrichment, metrics(i)%corr_in, metrics(i)%corr_out, &
                    &res05(i), res0143(i), raw05(i), raw0143(i), cfar(i), align_lp(i)
                if( .not. metrics(i)%l_capture ) write(fu,'(A)') '    capture undefined: the halves have no positive cross power'
            end do
            write(fu,'(A)') 'Dice overlap of the masks (voxels >= 0.5)'
            write(fu,'(A8,3A9)') '', (trim(MODES(i)), i = 1, NMODES)
            do i = 1, NMODES
                write(fu,'(A8,3F9.4)') trim(MODES(i)), dice(i,:)
            end do
        end subroutine report

    end subroutine exec_test_automask_modes

end submodule simple_commanders_test_highlevel_automask
