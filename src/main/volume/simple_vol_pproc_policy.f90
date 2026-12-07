!@descr: shared display weighting, Guinier fit and state mask compatibility for assembly and postprocessing
module simple_vol_pproc_policy
use simple_core_module_api
implicit none

private
#include "simple_local_flags.inc"

public :: state_envelope_fname, state_mask_is_compatible
public :: write_classical_display, write_nu_display, mask_display, remove_display_products
public :: apply_capped_bfac, display_needs_envelope, nu_display_bfac, weight_nu_average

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
        class(image), intent(inout)        :: vol
        class(image), intent(in)           :: mask
        logical,      intent(in)           :: hard
        class(image), optional, intent(in) :: applied_skirt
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
        class(string), intent(in)           :: stem
        class(image),  intent(in)           :: source, mask
        class(image),  optional, intent(in) :: skirt
        real,          intent(in)           :: cutoff, bfac
        real,          optional, intent(in) :: fsc(:)
        logical,       intent(in)           :: ml_shrunk, mirror, hard
        logical,       optional, intent(in) :: write_lp
        logical           :: save_lp
        type(image)       :: sharp, lowpass
        type(string)      :: name
        real, allocatable :: curve(:), res(:)
        integer           :: shell, box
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
    subroutine write_nu_display(stem, density, mask, hard, mirror)
        use simple_syslib, only: simple_atomic_replace
        use simple_image,  only: image
        class(string), intent(in)    :: stem
        class(image),  intent(inout) :: density
        class(image),  intent(in)    :: mask
        logical,       intent(in)    :: hard, mirror
        integer      :: status
        type(string) :: den, tmp_den, mir, tmp_mir, target
        den = add2fbody(stem, MRC_EXT, PPROC_NU_SUFFIX)
        mir = add2fbody(den, MRC_EXT, MIRR_SUFFIX)
        tmp_den = add2fbody(den, MRC_EXT, '_partial')
        call mask_display(density, mask, hard)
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
        integer           :: box, lp_find
        real              :: smpd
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

end module simple_vol_pproc_policy
