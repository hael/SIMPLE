!@descr: shared display weighting, Guinier fit and state mask compatibility for assembly and postprocessing
module simple_vol_pproc_policy
use simple_core_module_api
implicit none

private
#include "simple_local_flags.inc"

public :: state_envelope_fname, state_mask_is_compatible
public :: apply_capped_bfac, nu_display_bfac, weight_nu_average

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

    real function nu_display_bfac( avg, density_envelope, fsc0143, source ) result(bfac)
        use simple_image, only: image
        use simple_image_msk, only: image_msk
        class(image), intent(in) :: avg
        class(image_msk), intent(inout) :: density_envelope
        real, intent(in) :: fsc0143
        type(string), intent(out) :: source
        type(image) :: windowed
        bfac = 0.
        source = 'cutoff >= 5 A, none'
        if( fsc0143 >= 5. ) return
        call windowed%copy(avg)
        call density_envelope%apply_3Dmask(windowed)
        source = 'Guinier in the density envelope'
        bfac = windowed%guinier_bfac(HPLIM_GUINIER, fsc0143)
        call windowed%kill
    end function nu_display_bfac

    subroutine weight_nu_average( avg, fsc, fsc0143, bfac )
        use simple_image, only: image
        class(image), intent(inout) :: avg
        real, intent(in) :: fsc(:), fsc0143, bfac
        real, allocatable :: res(:), optlp(:)
        integer :: box, lp_find
        real :: smpd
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
