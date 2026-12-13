!@descr: shared display weighting, Guinier fit and state mask compatibility for assembly and postprocessing
module simple_vol_pproc_policy
use simple_core_module_api
implicit none

private
#include "simple_local_flags.inc"

public :: state_envelope_fname, state_mask_is_compatible
public :: write_classical_display, remove_display_products
public :: apply_capped_bfac, display_needs_envelope, envelope_guinier_bfac
public :: final_bfac_fit, write_final_displays, write_lowpass_volume

contains

    !> The state's density envelope beside its maps.
    function state_envelope_fname( state ) result(fname)
        integer, intent(in) :: state
        type(string) :: fname
        fname = AUTOMASK_FBODY//int2str_pad(state,2)//MRC_EXT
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

    !> The soft sphere of mskdiam (A), its edge kept inside the box: the one window of a final's display, whose pair
    !! PCG solves on the full box. Serial callers only.
    subroutine window_final_display( vol, mskdiam )
        use simple_image, only: image
        class(image), intent(inout) :: vol
        real,         intent(in)    :: mskdiam
        real :: radius
        radius = min(0.5 * mskdiam / vol%get_smpd(), 0.5 * (real(vol%get_box()) - COSMSKHALFWIDTH))
        if( radius < 1. ) THROW_HARD('a final display needs a positive mskdiam')
        call vol%mask3D_soft(radius, backgr=0.)
    end subroutine window_final_display

    !> The classical display of source: FSC weight, capped B and low-pass at cutoff. No mask: source keeps the one
    !! window of its PCG solve.
    subroutine write_classical_display( stem, source, cutoff, bfac, ml_shrunk, mirror, write_lp, fsc )
        use simple_string_utils, only: log_item
        use simple_butterworth,  only: butterworth_filter
        use simple_image,        only: image
        class(string),  intent(in) :: stem
        class(image),   intent(in) :: source
        real,           intent(in) :: cutoff, bfac
        logical,        intent(in) :: ml_shrunk, mirror, write_lp
        real, optional, intent(in) :: fsc(:)
        real, allocatable :: curve(:), res(:)
        type(image)  :: sharp, lowpass
        type(string) :: name
        integer      :: shell, box
        box = source%get_box()
        shell = max(1, min(box/2, calc_fourier_index(cutoff, box, source%get_smpd())))
        call sharp%copy(source)
        call sharp%fft()
        if( write_lp .and. bfac /= 0. ) call lowpass%copy(sharp)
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
            call lowpass%write(add2fbody(stem, MRC_EXT, LP_SUFFIX), del_if_exists=.true.)
            call lowpass%kill
        endif
        call sharp%ifft()
        if( write_lp .and. bfac == 0. ) call sharp%write(add2fbody(stem,MRC_EXT,LP_SUFFIX), del_if_exists=.true.)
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

    subroutine remove_display_products(stem)
        class(string), intent(in) :: stem
        character(len=32), parameter :: suffixes(*) = [character(len=32) :: PPROC_SUFFIX, LP_SUFFIX, &
            &PPROC_SUFFIX//MIRR_SUFFIX]
        integer      :: i
        type(string) :: name
        do i = 1,size(suffixes)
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

    ! The envelope serves the automatic B fit, made for cutoffs finer than 5 A.
    pure logical function display_needs_envelope(explicit_bfac, cutoff)
        logical, intent(in) :: explicit_bfac
        real,    intent(in) :: cutoff
        display_needs_envelope = .not. explicit_bfac .and. cutoff < 5.
    end function display_needs_envelope

    !> The automatic display B: the Guinier fit of the average inside its density envelope, zero at 5 A or coarser.
    real function envelope_guinier_bfac( avg, density_envelope, fsc0143, source ) result(bfac)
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
    end function envelope_guinier_bfac

    !> Fit ln(shell mean |F|) of the FSC-weighted average against 1/res^2 from HPLIM_GUINIER through FSC=0.143.
    !! B is four times the slope. The weakly correlated tail only contributes to the display.
    subroutine final_bfac_fit( avg, fsc, bfac, fit_from, fit_to )
        use simple_image, only: image
        class(image), intent(in)  :: avg
        real,         intent(in)  :: fsc(:)
        real,         intent(out) :: bfac, fit_from, fit_to
        real, allocatable :: res(:), w(:), spec(:)
        type(image) :: weighted
        real(dp)    :: x, y, sx, sy, sxx, sxy, npts
        real        :: d05, cutoff
        integer     :: k, klo, khi
        bfac     = 0.
        fit_from = 0.
        fit_to   = 0.
        if( size(fsc) < 2 ) return
        res = avg%get_res()
        call get_resolution(fsc, res, d05, cutoff)
        if( cutoff <= 0. ) return
        w   = fsc2cref(fsc)
        klo = 0
        khi = 0
        do k = 1,size(w)
            if( res(k) < cutoff .or. w(k) <= 0. ) exit
            if( klo == 0 .and. res(k) <= HPLIM_GUINIER ) klo = k
            khi = k
        enddo
        if( klo == 0 .or. khi - klo < 1 ) return
        call weighted%copy(avg)
        call weighted%fft()
        call weighted%apply_filter(w)
        spec = half_transform_shell_means(weighted, khi)
        call weighted%kill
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

    !> The display of a final: the average of the full-box halves times the FSC weight and exp(-B s^2/4) to Nyquist,
    !! windowed once by the soft sphere of mskdiam, and its mirror. B is the command line's, or the automatic fit
    !! below the cutoff limit.
    subroutine write_final_displays( stem, even, odd, mskdiam, fsc, explicit_bfac, bfac_in, mirror, &
        &bfac, source, fit_from, fit_to )
        use simple_image,        only: image
        use simple_string_utils, only: fmt_dec, log_item
        use simple_defs_solve3D, only: FINAL_AUTO_BFAC_MAX_CUTOFF_A
        class(string), intent(in)  :: stem
        class(image),  intent(in)  :: even, odd
        logical,       intent(in)  :: explicit_bfac, mirror
        real,          intent(in)  :: mskdiam, fsc(:), bfac_in
        real,          intent(out) :: bfac, fit_from, fit_to
        type(string),  intent(out) :: source
        real, allocatable :: res(:), w(:)
        type(image)  :: avg, p
        type(string) :: name
        real         :: d, d05
        call avg%copy(even)
        call avg%add(odd)
        call avg%mul(0.5)
        res = avg%get_res()
        call get_resolution(fsc, res, d05, d)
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
        ! the weight tapers the map; B to Nyquist, no cap, no low-pass
        call p%copy(avg)
        call p%fft()
        w = fsc2cref(fsc)
        where( res < TINY ) w = 0.
        call p%apply_filter(w)
        if( bfac /= 0. ) call p%apply_bfac(bfac)
        call p%ifft()
        write(logfhandle,'(A)') log_item('FINAL DISPLAY', stem%to_char()//': cutoff '//fmt_dec(d,2)//' A, B-factor '// &
            &fmt_dec(bfac,2)//' A^2 ('//source%to_char()//')')
        call window_final_display(p, mskdiam)
        name = add2fbody(stem//MRC_EXT, MRC_EXT, PPROC_SUFFIX)
        call p%write(name, del_if_exists=.true.)
        if( mirror )then
            call p%mirror('x')
            call p%write(add2fbody(name, MRC_EXT, MIRR_SUFFIX), del_if_exists=.true.)
        else
            call del_file(add2fbody(name, MRC_EXT, MIRR_SUFFIX))
        endif
        call avg%kill
        call p%kill
    end subroutine write_final_displays

end module simple_vol_pproc_policy
