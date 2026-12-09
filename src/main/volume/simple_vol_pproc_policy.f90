!@descr: shared display weighting, Guinier fit and state mask compatibility for assembly and postprocessing
module simple_vol_pproc_policy
use simple_core_module_api
implicit none

private
#include "simple_local_flags.inc"

public :: state_envelope_fname, state_mask_is_compatible
public :: write_classical_display, write_nu_display, mask_display, remove_display_products
public :: apply_capped_bfac, display_needs_envelope, nu_display_bfac, weight_nu_average
public :: final_bfac_fit, write_final_displays, write_lowpass_volume

contains

    function state_envelope_fname( kind, state ) result(fname)
        use simple_defs_automask, only: ORDER_ENVMASK_FBODY
        character(len=*), intent(in) :: kind
        integer,          intent(in) :: state
        type(string) :: fname
        select case(kind)
            case('nu')
                fname = NU_ENVMASK_FBODY//int2str_pad(state,2)//MRC_EXT
            case('order')
                fname = ORDER_ENVMASK_FBODY//int2str_pad(state,2)//MRC_EXT
            case('density')
                fname = AUTOMASK_FBODY//int2str_pad(state,2)//MRC_EXT
            case default
                THROW_HARD('no state envelope for support kind '//trim(kind))
        end select
    end function state_envelope_fname

    subroutine state_mask_is_compatible( mskfile_state, box, smpd, exists, compatible )
        class(string), intent(in)  :: mskfile_state
        integer,       intent(in)  :: box
        real,          intent(in)  :: smpd
        logical,       intent(out) :: exists
        logical,       intent(out) :: compatible
        real    :: smpd_mask
        integer :: ldim_mask(3), nptcls_mask
        exists      = file_exists(mskfile_state)
        compatible  = .false.
        if( .not. exists ) return
        call find_ldim_nptcls(mskfile_state, ldim_mask, nptcls_mask)
        smpd_mask  = find_img_smpd(mskfile_state)
        compatible = all(ldim_mask == box) .and.  abs(smpd_mask - smpd) <= 1.e-6
    end subroutine state_mask_is_compatible

    !> Apply a display-only window, retaining factors already carried by the source.
    subroutine mask_display(vol, mask, hard, applied_skirt)
        use simple_image, only: image
        class(image),           intent(inout) :: vol
        class(image),           intent(in)    :: mask
        logical,                intent(in)    :: hard
        class(image), optional, intent(in)    :: applied_skirt
        real(c_float), pointer :: values(:,:,:), weights(:,:,:), skirt(:,:,:)
        if( .not. mask%exists() ) return
        call vol%get_rmat_ptr(values)
        call mask%get_rmat_ptr(weights)
        if( hard )then
            where( weights <= 0. ) values = 0.
        else if( present(applied_skirt) )then
            if( applied_skirt%exists() )then
                call applied_skirt%get_rmat_ptr(skirt)
                where( skirt > 0. )
                    values = values * (weights / skirt)
                elsewhere
                    values = 0.
                end where
                return
            endif
            values = values * weights
        else
            values = values * weights
        endif
    end subroutine mask_display

    subroutine write_classical_display(stem, source, cutoff, bfac, ml_shrunk, mirror, mask, hard, skirt, fsc, write_lp)
        use simple_string_utils, only: log_item
        use simple_butterworth,  only: butterworth_filter
        use simple_image,        only: image
        class(string),          intent(in) :: stem
        class(image),           intent(in) :: source, mask
        class(image), optional, intent(in) :: skirt
        real,                   intent(in) :: cutoff, bfac
        real, optional,         intent(in) :: fsc(:)
        logical,                intent(in) :: ml_shrunk, mirror, hard
        logical, optional,      intent(in) :: write_lp
        real, allocatable :: curve(:), res(:)
        logical      :: save_lp
        type(image)  :: sharp, lowpass
        type(string) :: name
        integer      :: shell, box
        save_lp = .true.
        if( present(write_lp) ) save_lp = write_lp
        box = source%get_box()
        shell = max(1, min(box/2, calc_fourier_index(cutoff, box, source%get_smpd())))
        call sharp%copy(source)
        call sharp%fft()
        if( save_lp .and. bfac /= 0. ) call lowpass%copy(sharp)
        call apply_capped_bfac(sharp, bfac, shell)
        if( ml_shrunk )then
            write(logfhandle,'(A)') log_item('POSTPROCESS','classical FSC weighting carried by the ML prior')
        else if( present(fsc) )then
            write(logfhandle,'(A)') log_item('POSTPROCESS','applying FSC weighting to the classical map')
            res = source%get_res()
            curve = fsc2cref(fsc)
            where( res < TINY ) curve = 0.
            call sharp%apply_filter(curve)
            if( lowpass%exists() ) call lowpass%apply_filter(curve)
            deallocate(curve)
        endif
        allocate(curve(sharp%get_filtsz()), source=0.)
        call butterworth_filter(shell, curve)
        call sharp%apply_filter(curve)
        if( lowpass%exists() )then
            call lowpass%apply_filter(curve)
            call lowpass%ifft()
            call mask_display(lowpass, mask, hard, skirt)
            call lowpass%write(add2fbody(stem, MRC_EXT, LP_SUFFIX), del_if_exists=.true.)
            call lowpass%kill
        endif
        call sharp%ifft()
        call mask_display(sharp, mask, hard, skirt)
        if( save_lp .and. bfac == 0. ) call sharp%write(add2fbody(stem,MRC_EXT,LP_SUFFIX), del_if_exists=.true.)
        name = add2fbody(stem, MRC_EXT, PPROC_SUFFIX)
        call sharp%write(name, del_if_exists=.true.)
        name = add2fbody(name,MRC_EXT,MIRR_SUFFIX)
        if( mirror )then
            call sharp%mirror('x')
            call sharp%write(name, del_if_exists=.true.)
        else if( file_exists(name) )then
            call del_file(name)
        endif
        call sharp%kill
    end subroutine write_classical_display

    !> Stage the NU density and its mirror; publishing the density last makes it the completion signal.
    subroutine write_nu_display(stem, density, mask, mirror)
        use simple_syslib, only: simple_atomic_replace
        use simple_image,  only: image
        class(string), intent(in)    :: stem
        class(image),  intent(inout) :: density
        class(image),  intent(in)    :: mask
        logical,       intent(in)    :: mirror
        integer      :: status
        type(string) :: den, tmp_den, mir, tmp_mir, target
        den = add2fbody(stem, MRC_EXT, PPROC_NU_SUFFIX)
        mir = add2fbody(den, MRC_EXT, MIRR_SUFFIX)
        tmp_den = add2fbody(den, MRC_EXT, '_partial')
        call mask_display(density, mask, .false.)
        call density%write(tmp_den, del_if_exists=.true.)
        if( mirror )then
            tmp_mir = add2fbody(mir,MRC_EXT,'_partial')
            call density%mirror('x')
            call density%write(tmp_mir,del_if_exists=.true.)
        endif
        if( file_exists(den) ) call del_file(den)
        status = 0
        if( mirror )then
            target = mir
            call simple_atomic_replace(tmp_mir,mir,status)
        else
            call del_file(mir)
        endif
        if( status == 0 )then
            target = den
            call simple_atomic_replace(tmp_den,den,status)
            if( status /= 0 .and. mirror ) call del_file(mir)
        endif
        if( status /= 0 )then
            call del_file(tmp_den)
            if( mirror ) call del_file(tmp_mir)
            THROW_HARD('cannot publish NU display product '//target%to_char())
        endif
    end subroutine write_nu_display

    !> A volume low-passed at lp (at least Nyquist), the filtering of class-average volumes and of the stage and
    !! final snapshots. smpd/box describe the sampling the caller expects; a volume on disk at another box has its
    !! pixel size rescaled with the box*smpd invariant, so the header stays physically correct.
    subroutine write_lowpass_volume( vol_in, lp, vol_out, smpd, box )
        use simple_image, only: image
        class(string),     intent(in) :: vol_in, vol_out
        real,              intent(in) :: lp, smpd
        integer, optional, intent(in) :: box
        type(image) :: vol_lp
        integer     :: ldim(3), nptcls
        real        :: lp_eff, smpd_eff
        if( .not. file_exists(vol_in) ) return
        call find_ldim_nptcls(vol_in, ldim, nptcls)
        smpd_eff = smpd
        if( present(box) )then
            if( box > 0 .and. ldim(1) > 0 .and. ldim(1) /= box ) smpd_eff = smpd * real(box) / real(ldim(1))
        endif
        lp_eff = max(2.0 * smpd_eff, lp)
        call vol_lp%new(ldim, smpd_eff)
        call vol_lp%read(vol_in)
        call vol_lp%fft()
        call vol_lp%bp(0., lp_eff)
        call vol_lp%ifft()
        call vol_lp%write(vol_out, del_if_exists=.true.)
        call vol_lp%kill
    end subroutine write_lowpass_volume

    subroutine remove_display_products(stem, nu_only)
        class(string), intent(in) :: stem
        logical,       intent(in) :: nu_only
        character(len=32), parameter :: suffixes(*) = [character(len=32) :: PPROC_NU_SUFFIX, &
            &PPROC_NU_SUFFIX//MIRR_SUFFIX, PPROC_SUFFIX, LP_SUFFIX, PPROC_SUFFIX//MIRR_SUFFIX]
        integer      :: i
        type(string) :: name
        do i = 1,merge(2,size(suffixes),nu_only)
            name = add2fbody(stem, MRC_EXT, trim(suffixes(i)))
            if( file_exists(name) ) call del_file(name)
        enddo
    end subroutine remove_display_products

    !> Apply B in Fourier space, holding the sharpening gain at the cutoff shell up to Nyquist.
    subroutine apply_capped_bfac( vol, bfac, cutoff )
        use simple_image, only: image
        class(image), intent(inout) :: vol
        real,         intent(in)    :: bfac
        integer,      intent(in)    :: cutoff
        if( bfac == 0. ) return
        call vol%apply_bfac(bfac)
        if( bfac < 0. )then
            call vol%apply_filter(bfac_cap_filter(vol%get_filtsz(), vol%get_box(), vol%get_smpd(), bfac, cutoff))
        endif
    end subroutine apply_capped_bfac

    ! The envelope serves the automatic fit and, for an explicit nonzero B, the NU display field.
    pure logical function display_needs_envelope(explicit_bfac, bfac, cutoff, want_nu)
        logical, intent(in) :: explicit_bfac, want_nu
        real,    intent(in) :: bfac, cutoff
        if( explicit_bfac )then
            display_needs_envelope = want_nu .and. bfac /= 0.
        else
            display_needs_envelope = cutoff < 5.
        endif
    end function display_needs_envelope

    real function nu_display_bfac( avg, density_envelope, fsc0143, source ) result(bfac)
        use simple_image,     only: image
        use simple_image_msk, only: image_msk
        class(image),     intent(in)    :: avg
        class(image_msk), intent(inout) :: density_envelope
        real,             intent(in)    :: fsc0143
        type(string),     intent(out)   :: source
        type(image) :: windowed
        logical     :: usable
        bfac = 0.
        source = 'cutoff >= 5 A, none'
        if( fsc0143 >= 5. ) return
        call windowed%copy(avg)
        call density_envelope%apply_3Dmask(windowed, usable)
        if( usable )then
            bfac = windowed%guinier_bfac(HPLIM_GUINIER, fsc0143)
            if( bfac == 0. )then
                source = 'Guinier fit yielded no usable nonzero B'
            else
                source = 'Guinier in the density envelope'
            endif
        else
            source = 'density envelope has no usable rim, none'
        endif
        call windowed%kill
    end function nu_display_bfac

    subroutine weight_nu_average( avg, fsc, fsc0143, bfac )
        use simple_image, only: image
        class(image), intent(inout) :: avg
        real,         intent(in)    :: fsc(:), fsc0143, bfac
        real, allocatable :: res(:), optlp(:)
        integer :: box, lp_find
        real    :: smpd
        box = avg%get_box()
        smpd = avg%get_smpd()
        res = get_resarr(box, smpd)
        lp_find = max(1, min(box/2, calc_fourier_index(fsc0143, box, smpd)))
        call avg%fft()
        call apply_capped_bfac(avg, bfac, lp_find)
        optlp = fsc2cref(fsc)
        where( res < TINY ) optlp = 0.
        call avg%apply_filter(optlp)
        call avg%ifft()
    end subroutine weight_nu_average

    !> RELION's --auto_bfac on a final (decision 18 of final_delivery_postprocessing.md): the unweighted least-squares
    !! line through ln(shell mean |F|) against 1/res^2 of the unmasked average after the FSC weight sqrt(2c/(1+c)),
    !! over the shells from HPLIM_GUINIER to the last one the weight leaves nonzero; B = 4 x slope, 0 without 2 shells
    subroutine final_bfac_fit( avg, fsc, bfac, fit_from, fit_to )
        use simple_image, only: image
        class(image), intent(in)  :: avg
        real,         intent(in)  :: fsc(:)
        real,         intent(out) :: bfac, fit_from, fit_to
        real, allocatable :: res(:), w(:), spec(:)
        type(image) :: weighted
        real(dp)    :: x, y, sx, sy, sxx, sxy, npts
        integer     :: k, klo, khi
        bfac     = 0.
        fit_from = 0.
        fit_to   = 0.
        call weighted%copy(avg)
        call weighted%fft()
        res = weighted%get_res()
        w   = fsc2cref(fsc)
        where( res < TINY ) w = 0.
        call weighted%apply_filter(w)
        spec = half_transform_shell_means(weighted, size(w))
        call weighted%kill
        klo = 0
        khi = 0
        do k = 1,size(w)
            if( w(k) <= 0. ) exit
            if( klo == 0 .and. res(k) <= HPLIM_GUINIER ) klo = k
            khi = k
        enddo
        if( klo == 0 .or. khi - klo < 1 ) return
        sx = 0._dp; sy = 0._dp; sxx = 0._dp; sxy = 0._dp; npts = 0._dp
        do k = klo,khi
            if( spec(k) <= 0. ) cycle
            x   = 1._dp / real(res(k),dp)**2
            y   = log(real(spec(k),dp))
            sx  = sx + x
            sy  = sy + y
            sxx = sxx + x * x
            sxy = sxy + x * y
            npts = npts + 1._dp
        enddo
        if( npts < 2._dp ) return
        bfac     = real(4._dp * (npts * sxy - sx * sy) / (npts * sxx - sx * sx))
        fit_from = res(klo)
        fit_to   = res(khi)
    contains
        !> RELION's makeGuinierPlot: the mean |F| per nearest shell over the stored half-transform, each stored coefficient once
        function half_transform_shell_means( ft, nshells ) result( means )
            class(image), intent(in) :: ft
            integer,      intent(in) :: nshells
            real, allocatable :: means(:)
            real(dp) :: sums(nshells), counts(nshells)
            integer  :: shape(3), logi(3), i, j, l, sh
            shape  = ft%get_array_shape()
            sums   = 0._dp
            counts = 0._dp
            do l = 1,shape(3)
                do j = 1,shape(2)
                    do i = 1,shape(1)
                        logi = ft%comp_addr_logi(i,j,l)
                        sh   = nint(sqrt(real(dot_product(logi,logi))))
                        if( sh < 1 .or. sh > nshells ) cycle
                        sums(sh)   = sums(sh) + real(abs(ft%get_cmat_at(i,j,l)), dp)
                        counts(sh) = counts(sh) + 1._dp
                    enddo
                enddo
            enddo
            allocate(means(nshells), source=0.)
            where( counts > 0._dp ) means = real(sums / counts)
        end function half_transform_shell_means
    end subroutine final_bfac_fit

    !> One display recipe for a final (decisions 17 and 18): P, the average of the halves times the FSC weight and
    !! exp(-B s^2/4) to Nyquist, written unmasked and times the mask; Q, P through the NU bank of the halves with
    !! the labels clamped where the mask is below 0.5, likewise, with its cutoff map. The bank is the iterations':
    !! the ladder cut from the corrected cutoff and an auxiliary member at that cutoff, here the halves under the
    !! corrected curve (the shell weight of a half, the FSC itself). Where that member wins a voxel, Q is P
    subroutine write_final_displays( stem, even, odd, mask, l_mask, fsc, mskdiam, explicit_bfac, bfac_in, mirror, &
        &bfac, source, fit_from, fit_to )
        use simple_image,        only: image
        use simple_string_utils, only: fmt_dec, log_item
        use simple_defs_solve3D, only: FINAL_PPROC_UNMASKED_SUFFIX, FINAL_PPROC_NU_UNMASKED_SUFFIX, &
            &FINAL_AUTO_BFAC_MAX_CUTOFF_A
        use simple_nu_filter,    only: setup_nu_dmats, set_nu_solvent_envelope, optimize_nu_cutoff_finds, &
            &nu_filter_vol, write_nu_local_resolution_map, cleanup_nu_filter
        class(string), intent(in)  :: stem
        class(image),  intent(in)  :: even, odd, mask
        logical,       intent(in)  :: l_mask, explicit_bfac, mirror
        real,          intent(in)  :: fsc(:), mskdiam, bfac_in
        real,          intent(out) :: bfac, fit_from, fit_to
        type(string),  intent(out) :: source
        real,        allocatable :: res(:), w(:), w_half(:)
        type(image), allocatable :: aux_even(:), aux_odd(:)
        type(image) :: avg, p, q, e, o
        real        :: d, d05
        integer     :: kd
        logical     :: l_nu
        call avg%copy(even)
        call avg%add(odd)
        call avg%mul(0.5)
        res = avg%get_res()
        call get_resolution(fsc, res, d05, d)
        kd = 0
        if( d > 0. ) kd = nint(real(avg%get_box()) * avg%get_smpd() / d)
        fit_from = 0.
        fit_to   = 0.
        if( explicit_bfac )then
            bfac   = bfac_in
            source = 'command line'
        else if( d > 0. .and. d < FINAL_AUTO_BFAC_MAX_CUTOFF_A )then
            call final_bfac_fit(avg, fsc, bfac, fit_from, fit_to)
            source = 'auto'
            if( bfac == 0. ) source = 'no usable fit'
        else
            bfac   = 0.
            source = 'cutoff >= 5 A'
            if( d <= 0. ) source = 'no crossing'
        endif
        ! P: the weight tapers the map; B to Nyquist, no cap, no low-pass
        call p%copy(avg)
        call p%fft()
        w = fsc2cref(fsc)
        where( res < TINY ) w = 0.
        call p%apply_filter(w)
        if( bfac /= 0. ) call p%apply_bfac(bfac)
        call p%ifft()
        write(logfhandle,'(A)') log_item('FINAL DISPLAY', stem%to_char()//': cutoff '//fmt_dec(d,2)//' A, B-factor '// &
            &fmt_dec(bfac,2)//' A^2 ('//source%to_char()//')')
        call publish(p, FINAL_PPROC_UNMASKED_SUFFIX, PPROC_SUFFIX)
        ! Q: the NU display needs the mask (the solvent clamp), a crossing inside the band and a nonzero B
        l_nu = l_mask .and. bfac /= 0. .and. kd > 0 .and. kd < size(fsc)
        if( l_nu )then
            call e%copy(even)
            call o%copy(odd)
            ! the classical member: scored as the halves under the curve, composed as P
            allocate(w_half(size(fsc)), source=0.)
            where( w > 0. ) w_half = fsc
            allocate(aux_even(1), aux_odd(1))
            call aux_even(1)%copy(even)
            call aux_even(1)%fft()
            call aux_even(1)%apply_filter(w_half)
            call aux_even(1)%ifft()
            call aux_odd(1)%copy(odd)
            call aux_odd(1)%fft()
            call aux_odd(1)%apply_filter(w_half)
            call aux_odd(1)%ifft()
            call setup_nu_dmats(e, o, mskdiam, [d], aux_even, aux_odd, fsc_res=d)
            call set_nu_solvent_envelope(mask, source='final_mask')
            call optimize_nu_cutoff_finds()
            call nu_filter_vol(q, p, vol_aux=p)
            call write_nu_local_resolution_map(add2fbody(stem//MRC_EXT, MRC_EXT, NULOCRES_SUFFIX))
            call cleanup_nu_filter()
            call publish(q, FINAL_PPROC_NU_UNMASKED_SUFFIX, PPROC_NU_SUFFIX)
            call e%kill
            call o%kill
            call q%kill
            call aux_even(1)%kill
            call aux_odd(1)%kill
            deallocate(aux_even, aux_odd, w_half)
        else
            call del_file(add2fbody(stem//MRC_EXT, MRC_EXT, FINAL_PPROC_NU_UNMASKED_SUFFIX))
            call del_file(add2fbody(stem//MRC_EXT, MRC_EXT, PPROC_NU_SUFFIX))
            call del_file(add2fbody(stem//MRC_EXT, MRC_EXT, PPROC_NU_SUFFIX//MIRR_SUFFIX))
            call del_file(add2fbody(stem//MRC_EXT, MRC_EXT, NULOCRES_SUFFIX))
        endif
        call avg%kill
        call p%kill
    contains
        ! the unmasked display, and with a mask the masked one and its mirror (stale names removed otherwise)
        subroutine publish( vol, suffix_unmasked, suffix_masked )
            class(image),     intent(inout) :: vol
            character(len=*), intent(in)    :: suffix_unmasked, suffix_masked
            type(image)  :: masked
            type(string) :: name
            call vol%write(add2fbody(stem//MRC_EXT, MRC_EXT, suffix_unmasked), del_if_exists=.true.)
            name = add2fbody(stem//MRC_EXT, MRC_EXT, suffix_masked)
            if( l_mask )then
                call masked%copy(vol)
                call masked%mul(mask)
                call masked%write(name, del_if_exists=.true.)
                if( mirror )then
                    call masked%mirror('x')
                    call masked%write(add2fbody(name, MRC_EXT, MIRR_SUFFIX), del_if_exists=.true.)
                else
                    call del_file(add2fbody(name, MRC_EXT, MIRR_SUFFIX))
                endif
            else
                call del_file(name)
                call del_file(add2fbody(name, MRC_EXT, MIRR_SUFFIX))
            endif
            call masked%kill
        end subroutine publish
    end subroutine write_final_displays

end module simple_vol_pproc_policy
