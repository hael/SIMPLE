!@descr: unit tests for measuring a soft 3D mask against its half-map pair (simple_mask_metrics)
! Box 24 at 2 A, sphere radius 10 voxels about voxel 13. Cubes of known voxel counts give the extent,
! the soft edge, the signal capture and the Dice overlap in closed form; halves built as s+t and s-t give
! correlations of exactly one inside and minus one outside the mask.
module simple_mask_metrics_tester
use simple_core_module_api
use simple_image,        only: image
use simple_mask_metrics, only: mask_metrics, calc_mask_metrics, mask_dice
use simple_test_utils
implicit none

public :: run_all_mask_metrics_tests
private
#include "simple_local_flags.inc"

integer, parameter :: BOX    = 24
real,    parameter :: SMPD   = 2.
real,    parameter :: MSKRAD = 10.
real,    parameter :: TOL    = 1.e-5 !< sums in double, results single

contains

    subroutine run_all_mask_metrics_tests()
        write(logfhandle,'(A)') '**** running all mask metrics tests ****'
        call test_extent_and_edge()
        call test_signal_capture()
        call test_inside_outside_correlation()
        call test_dice()
    end subroutine run_all_mask_metrics_tests

    subroutine test_extent_and_edge()
        type(image)        :: vol, msk
        type(mask_metrics) :: mm
        real               :: rmat(BOX,BOX,BOX)
        write(logfhandle,'(A)') 'test_extent_and_edge'
        rmat = 0.
        rmat(9:16,9:16,9:16) = 1.
        call new_vol(vol, rmat)
        call new_vol(msk, rmat)
        call calc_mask_metrics(vol, vol, msk, MSKRAD, mm)
        call assert_real(512. / real(BOX**3), mm%vol_frac, TOL, 'a binary cube of 8^3 voxels fills 512 of the box voxels')
        call assert_real(512. * SMPD**3 / 1000., mm%vol_nm3, TOL, 'the volume is the voxel sum times smpd^3, in nm^3')
        call assert_int(512, mm%nvox_bin, 'a binary cube counts all its voxels at or above one half')
        call assert_real(0., mm%edge_frac, TOL, 'a binary mask has no soft edge')
        ! a 0.25 layer of 64 voxels beside the cube
        rmat(17,9:16,9:16) = 0.25
        call msk%set_rmat(rmat, .false.)
        call calc_mask_metrics(vol, vol, msk, MSKRAD, mm)
        call assert_real((512. + 16.) / real(BOX**3), mm%vol_frac, TOL, 'a soft voxel counts by its value')
        call assert_int(512, mm%nvox_bin, 'voxels below one half are not counted')
        call assert_real(64. / 576., mm%edge_frac, TOL, 'the edge fraction is the soft voxels over the support')
        call vol%kill
        call msk%kill
    end subroutine test_extent_and_edge

    !> even = odd = s, s one on a cube A and zero elsewhere: the cross power is |A|, in A only
    subroutine test_signal_capture()
        type(image)        :: vol, msk, vol_neg
        type(mask_metrics) :: mm
        real               :: rmat(BOX,BOX,BOX), rmsk(BOX,BOX,BOX)
        write(logfhandle,'(A)') 'test_signal_capture'
        rmat = 0.
        rmat(9:16,9:16,9:16) = 1.
        call new_vol(vol, rmat)
        call new_vol(msk, rmat)
        call calc_mask_metrics(vol, vol, msk, MSKRAD, mm)
        call assert_true(mm%l_capture, 'a positive cross power defines the capture')
        call assert_real(1., mm%capture, TOL, 'a mask covering the signal captures all of it')
        call assert_real(real(BOX**3) / 512., mm%enrichment, 1.e-3, 'enrichment is capture over the volume fraction')
        rmsk = 0.
        rmsk(9:12,9:16,9:16) = 1.
        call msk%set_rmat(rmsk, .false.)
        call calc_mask_metrics(vol, vol, msk, MSKRAD, mm)
        call assert_real(0.5, mm%capture, TOL, 'a mask over half the signal captures half')
        ! a constant offset of both halves is solvent, removed by the mean outside the sphere
        call vol%set_rmat(rmat + 3., .false.)
        call calc_mask_metrics(vol, vol, msk, MSKRAD, mm)
        call assert_real(0.5, mm%capture, TOL, 'the capture does not see a constant offset of the halves')
        ! negative control: anti-correlated halves have no positive cross power
        call vol%set_rmat(rmat, .false.)
        call new_vol(vol_neg, -rmat)
        call calc_mask_metrics(vol, vol_neg, msk, MSKRAD, mm)
        call assert_false(mm%l_capture, 'anti-correlated halves leave the capture undefined')
        call assert_real(0., mm%capture, TOL, 'an undefined capture is zero')
        call vol%kill
        call vol_neg%kill
        call msk%kill
    end subroutine test_signal_capture

    !> s (one and two) inside the mask, t (zero and one) outside it inside the sphere:
    !! s+t against s-t correlates inside and anti-correlates outside
    subroutine test_inside_outside_correlation()
        type(image)        :: even, odd, msk
        type(mask_metrics) :: mm
        real               :: s(BOX,BOX,BOX), t(BOX,BOX,BOX), rmsk(BOX,BOX,BOX)
        write(logfhandle,'(A)') 'test_inside_outside_correlation'
        s = 0.
        s(9:16,9:16,9:16) = 1.
        s(9:12,9:16,9:16) = 2.
        t = 0.
        t(18:19,12:13,12:13) = 1.
        rmsk = 0.
        rmsk(9:16,9:16,9:16) = 1.
        call new_vol(even, s + t)
        call new_vol(odd,  s - t)
        call new_vol(msk,  rmsk)
        call calc_mask_metrics(even, odd, msk, MSKRAD, mm)
        call assert_real( 1., mm%corr_in,  TOL, 'equal halves inside the mask correlate to one')
        call assert_real(-1., mm%corr_out, TOL, 'opposite halves outside the mask correlate to minus one')
        ! control: the same t in both halves correlates outside
        call odd%set_rmat(s + t, .false.)
        call calc_mask_metrics(even, odd, msk, MSKRAD, mm)
        call assert_real( 1., mm%corr_out, TOL, 'signal left outside the mask correlates there')
        ! a region without variance has no correlation
        call even%set_rmat(s, .false.)
        call odd%set_rmat(s, .false.)
        call calc_mask_metrics(even, odd, msk, MSKRAD, mm)
        call assert_real( 0., mm%corr_out, TOL, 'a constant region correlates to zero')
        call even%kill
        call odd%kill
        call msk%kill
    end subroutine test_inside_outside_correlation

    subroutine test_dice()
        type(image) :: m1, m2
        real        :: r1(BOX,BOX,BOX), r2(BOX,BOX,BOX)
        write(logfhandle,'(A)') 'test_dice'
        r1 = 0.
        r1(9:16,9:16,9:16) = 1.
        r2 = 0.
        r2(13:20,9:16,9:16) = 1.
        call new_vol(m1, r1)
        call new_vol(m2, r1)
        call assert_real(1., mask_dice(m1, m2), TOL, 'a mask overlaps itself fully')
        call m2%set_rmat(r2, .false.)
        call assert_real(0.5, mask_dice(m1, m2), TOL, 'cubes of 512 voxels sharing 256 have Dice 2*256/1024')
        r2 = 0.
        r2(1:4,1:4,1:4) = 1.
        call m2%set_rmat(r2, .false.)
        call assert_real(0., mask_dice(m1, m2), TOL, 'disjoint masks do not overlap')
        r2 = 0.4
        call m2%set_rmat(r2, .false.)
        call assert_real(0., mask_dice(m1, m2), TOL, 'voxels below one half are outside the mask')
        call m1%kill
        call m2%kill
    end subroutine test_dice

    subroutine new_vol( vol, rmat )
        type(image), intent(inout) :: vol
        real,        intent(in)    :: rmat(BOX,BOX,BOX)
        call vol%new([BOX,BOX,BOX], SMPD)
        call vol%set_rmat(rmat, .false.)
    end subroutine new_vol

end module simple_mask_metrics_tester
