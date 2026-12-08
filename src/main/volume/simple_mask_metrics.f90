!@descr: a soft 3D mask measured against the half-map pair it masks: extent, soft edge, signal capture, half-map correlation inside and outside
! The signal is the half-map cross product e*o (independent noise averages out), after each half's solvent
! mean (outside the sphere of radius mskrad) is removed. Masks overlap by the Dice coefficient of their
! voxels at or above one half.
module simple_mask_metrics
use simple_core_module_api
use simple_image, only: image
implicit none

public :: mask_metrics, calc_mask_metrics, mask_dice
private
#include "simple_local_flags.inc"

real, parameter :: MASK_METRICS_ON   = 1.e-3      !< a voxel at or below this is outside the support
real, parameter :: MASK_METRICS_FULL = 1. - 1.e-3 !< a voxel at or above this is fully inside
real, parameter :: MASK_METRICS_BIN  = 0.5        !< binarisation threshold of the voxel counts and the overlap

type :: mask_metrics
    real    :: vol_frac   = 0.      !< soft mask volume as a fraction of the box
    real    :: vol_nm3    = 0.      !< soft mask volume (nm^3)
    integer :: nvox_bin   = 0       !< voxels at or above MASK_METRICS_BIN
    real    :: edge_frac  = 0.      !< fraction of the support in the soft edge
    real    :: capture    = 0.      !< mask-weighted half-map cross power over the box total
    real    :: enrichment = 0.      !< capture over vol_frac
    real    :: corr_in    = 0.      !< mask-weighted half-map correlation
    real    :: corr_out   = 0.      !< half-map correlation weighted by (1 - mask) inside the sphere
    logical :: l_capture  = .false. !< the box total cross power is positive, so capture is defined
end type mask_metrics

contains

    !> metrics of mask on the real-space pair even/odd; mskrad (pixels) bounds the solvent mean (outside)
    !! and the outside correlation (inside). A correlation over a region without variance is zero.
    subroutine calc_mask_metrics( even, odd, mask, mskrad, metrics )
        class(image),       intent(in)  :: even, odd, mask
        real,               intent(in)  :: mskrad
        type(mask_metrics), intent(out) :: metrics
        real(kind=c_float), pointer     :: e(:,:,:), o(:,:,:), m(:,:,:)
        real(dp) :: mean_e, mean_o, cross_eo, cross_all, cross_in, msum, w
        real(dp) :: mom_in(6), mom_out(6)
        real     :: cen(3), r2, rad2
        integer  :: ldim(3), i, j, k, nsolv, non, nedge
        ldim = even%get_ldim()
        if( ldim(3) < 2 ) THROW_HARD('calc_mask_metrics expects volumes')
        if( any(odd%get_ldim() /= ldim) .or. any(mask%get_ldim() /= ldim) ) &
            &THROW_HARD('calc_mask_metrics: the halves and the mask differ in shape')
        if( even%is_ft() .or. odd%is_ft() .or. mask%is_ft() ) &
            &THROW_HARD('calc_mask_metrics expects real-space images')
        call even%get_rmat_ptr(e)
        call odd%get_rmat_ptr(o)
        call mask%get_rmat_ptr(m)
        cen  = real(ldim / 2 + 1)
        rad2 = mskrad * mskrad
        ! solvent means of the halves, outside the sphere
        mean_e = 0._dp
        mean_o = 0._dp
        nsolv  = 0
        do k = 1, ldim(3)
            do j = 1, ldim(2)
                do i = 1, ldim(1)
                    if( dist2(i,j,k) > rad2 )then
                        mean_e = mean_e + real(e(i,j,k), dp)
                        mean_o = mean_o + real(o(i,j,k), dp)
                        nsolv  = nsolv + 1
                    endif
                end do
            end do
        end do
        if( nsolv > 0 )then
            mean_e = mean_e / real(nsolv, dp)
            mean_o = mean_o / real(nsolv, dp)
        endif
        msum      = 0._dp
        cross_all = 0._dp
        cross_in  = 0._dp
        mom_in    = 0._dp
        mom_out   = 0._dp
        non       = 0
        nedge     = 0
        do k = 1, ldim(3)
            do j = 1, ldim(2)
                do i = 1, ldim(1)
                    w         = real(m(i,j,k), dp)
                    cross_eo  = (real(e(i,j,k), dp) - mean_e) * (real(o(i,j,k), dp) - mean_o)
                    msum      = msum + w
                    cross_all = cross_all + cross_eo
                    cross_in  = cross_in  + w * cross_eo
                    if( m(i,j,k) > MASK_METRICS_ON )then
                        non = non + 1
                        if( m(i,j,k) < MASK_METRICS_FULL ) nedge = nedge + 1
                    endif
                    if( m(i,j,k) >= MASK_METRICS_BIN ) metrics%nvox_bin = metrics%nvox_bin + 1
                    call add_moments(mom_in, w, e(i,j,k), o(i,j,k))
                    r2 = dist2(i,j,k)
                    if( r2 <= rad2 ) call add_moments(mom_out, 1._dp - w, e(i,j,k), o(i,j,k))
                end do
            end do
        end do
        metrics%vol_frac = real(msum / real(product(ldim), dp))
        metrics%vol_nm3  = real(msum * real(even%get_smpd(), dp)**3 / 1000._dp)
        if( non > 0 ) metrics%edge_frac = real(nedge) / real(non)
        metrics%l_capture = cross_all > DTINY
        if( metrics%l_capture )then
            metrics%capture = real(cross_in / cross_all)
            if( metrics%vol_frac > TINY ) metrics%enrichment = metrics%capture / metrics%vol_frac
        endif
        metrics%corr_in  = weighted_corr(mom_in)
        metrics%corr_out = weighted_corr(mom_out)

    contains

        real function dist2( ii, jj, kk )
            integer, intent(in) :: ii, jj, kk
            dist2 = (real(ii) - cen(1))**2 + (real(jj) - cen(2))**2 + (real(kk) - cen(3))**2
        end function dist2

    end subroutine calc_mask_metrics

    !> Dice coefficient of the voxels of mask1 and mask2 at or above one half; zero when both are empty
    real function mask_dice( mask1, mask2 )
        class(image),       intent(in) :: mask1, mask2
        real(kind=c_float), pointer    :: m1(:,:,:), m2(:,:,:)
        integer :: n1, n2, n12
        if( any(mask1%get_ldim() /= mask2%get_ldim()) ) THROW_HARD('mask_dice: the masks differ in shape')
        call mask1%get_rmat_ptr(m1)
        call mask2%get_rmat_ptr(m2)
        n1  = count(m1 >= MASK_METRICS_BIN)
        n2  = count(m2 >= MASK_METRICS_BIN)
        n12 = count(m1 >= MASK_METRICS_BIN .and. m2 >= MASK_METRICS_BIN)
        mask_dice = 0.
        if( n1 + n2 > 0 ) mask_dice = 2. * real(n12) / real(n1 + n2)
    end function mask_dice

    ! weighted moments: sum w, w*e, w*o, w*e*e, w*o*o, w*e*o
    subroutine add_moments( mom, w, e, o )
        real(dp),           intent(inout) :: mom(6)
        real(dp),           intent(in)    :: w
        real(kind=c_float), intent(in)    :: e, o
        real(dp) :: ed, od
        ed = real(e, dp)
        od = real(o, dp)
        mom = mom + w * [1._dp, ed, od, ed * ed, od * od, ed * od]
    end subroutine add_moments

    real function weighted_corr( mom )
        real(dp), intent(in) :: mom(6)
        real(dp) :: var_e, var_o, cov
        weighted_corr = 0.
        if( mom(1) <= DTINY ) return
        var_e = mom(1) * mom(4) - mom(2) * mom(2)
        var_o = mom(1) * mom(5) - mom(3) * mom(3)
        cov   = mom(1) * mom(6) - mom(2) * mom(3)
        if( var_e <= DTINY .or. var_o <= DTINY ) return
        weighted_corr = real(cov / sqrt(var_e * var_o))
    end function weighted_corr

end module simple_mask_metrics
