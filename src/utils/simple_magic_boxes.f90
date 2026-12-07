!@descr: box sizes optimised for FFTW perfomance
module simple_magic_boxes
use simple_math,  only: find, round2even
use simple_error, only: simple_exception
use simple_defs
implicit none

public :: find_larger_magic_box, find_magic_box, magic_pftsz
public :: cropped_mask_radius
public :: print_magic_box_range, find_magic_boxes4scale, autoscale
private
#include "simple_local_flags.inc"

integer, parameter :: NSZS=122
integer, parameter :: boxsizes(NSZS) = [32, 36, 40, 48, 52, 56, 64, 66, 70, 72, 80, 84, 88, 100, 104, 108, 112, 120, 128, 130, 132,&
140, 144, 150, 160, 162, 168, 176, 180, 182, 192, 200, 208, 216, 220, 224, 240, 256, 264, 288, 300, 308, 320, 324, 336,&
338, 352, 364, 384, 400, 420, 432, 448, 450, 462, 480, 486, 500, 504, 512, 520, 528, 546, 560, 576, 588, 600, 640, 648,&
650, 660, 672, 686, 700, 702, 704, 720, 726, 728, 750, 768, 770, 784, 800, 810, 840, 882, 896, 910, 924, 936, 972, 980,&
1008, 1014, 1020, 1024,1296, 1536, 1728, 1944,2048, 2304, 2592, 3072, 3200, 3456, 3888, 4096, 4608, 5000, 5184, 6144,&
6250, 6400, 6912, 7776, 8192, 9216, 10240, 12288, 12500]

interface magic_pftsz
    module procedure magic_pftsz_msk, magic_pftsz_crop
end interface magic_pftsz

integer, parameter :: MIN_PFTSZ = 36

contains

    !>  For finding fftw-friendly dimension for polar representation from mask radius
    pure integer function magic_pftsz_msk( msk )
        real, intent(in) :: msk
        real    :: a
        integer :: pftsz, pftsz_old
        a = PI*real(nint(msk))
        pftsz_old   = round2even(a)
        pftsz       = find_magic_box(nint(a))
        magic_pftsz_msk = pftsz
        if( real(abs(pftsz-pftsz_old))/real(pftsz_old) > 0.1 )then
            ! defaults to original logic when relative size difference > 10%
            magic_pftsz_msk = pftsz_old
        endif
        magic_pftsz_msk = max(MIN_PFTSZ, magic_pftsz_msk)
    end function magic_pftsz_msk

    !> Radius of the native sphere on the working grid, including room for its soft edge.
    pure real function cropped_mask_radius(msk,box,box_crop)
        real,    intent(in) :: msk
        integer, intent(in) :: box,box_crop
        cropped_mask_radius = min(round2even((real(box_crop)-COSMSKHALFWIDTH)/2.), &
            &round2even(msk*real(box_crop)/real(box)))
    end function cropped_mask_radius

    !>  For finding fftw-friendly dimension for polar representation
    !   from original mask radius & image sizes
    pure integer function magic_pftsz_crop( msk, box, box_crop )
        real,    intent(in) :: msk
        integer, intent(in) :: box, box_crop
        real :: msk_crop
        msk_crop      = cropped_mask_radius(msk,box,box_crop)
        magic_pftsz_crop = magic_pftsz_msk(msk_crop)
    end function magic_pftsz_crop

    elemental function find_larger_magic_box( trial_box ) result( best_box )
        integer, intent(in) :: trial_box
        integer :: best_box, dist, ind
        call find(boxsizes, NSZS, trial_box, ind, dist)
        best_box = boxsizes(ind)
        if( best_box < trial_box .and. ind < NSZS )then
            ind = ind+1
            best_box = boxsizes(ind)
        endif
        if( best_box == boxsizes(NSZS) .and. trial_box-best_box>16 )then
            ! when trial_box >> 12500
            best_box = round2even(real(trial_box))
        endif
    end function find_larger_magic_box

    ! closest size
    pure elemental function find_magic_box( trial_box ) result( best_box )
        integer, intent(in) :: trial_box
        integer :: best_box, dist, ind
        call find(boxsizes, NSZS, trial_box, ind, dist)
        best_box = boxsizes(ind)
        if( best_box == boxsizes(NSZS) .and. trial_box-best_box>16 )then
            ! when trial_box >> 12500
            best_box = round2even(real(trial_box))
        endif
    end function find_magic_box

    subroutine print_magic_box_range( smpd, diam )
        real, intent(in) :: smpd, diam
        integer :: ind_start, ind_stop, dist, i
        call find(boxsizes, NSZS, nint((1.5*diam)/smpd), ind_start, dist)
        call find(boxsizes, NSZS, nint((2.0*diam)/smpd), ind_stop, dist)
        do i=ind_start,ind_stop
            write(logfhandle,'(i5)') boxsizes(i)
        end do
        if( ind_stop == NSZS ) THROW_WARN('box size may underestimated (max value in list is 1024)')
    end subroutine print_magic_box_range

    function find_magic_boxes4scale( orig_box, scales ) result( boxes )
        integer, intent(in) :: orig_box
        real,    intent(in) :: scales(2)
        integer :: boxes(2), ind1, ind2, dist
        call find(boxsizes, NSZS, nint(real(orig_box)*scales(1)), ind1, dist)
        call find(boxsizes, NSZS, nint(real(orig_box)*scales(2)), ind2, dist)
        boxes(1) = boxsizes(ind1)
        boxes(2) = boxsizes(ind2)
    end function find_magic_boxes4scale

    subroutine autoscale( box_in, smpd_in, smpd_target, box_new, smpd_new, scale, minbox )
        integer,           intent(in)           :: box_in
        real,              intent(in)           :: smpd_in, smpd_target
        integer,           intent(out)          :: box_new
        real,              intent(out)          :: smpd_new, scale
        integer,           optional, intent(in) :: minbox
        if( smpd_in < smpd_target )then
            ! ok
        else
            scale    = 1.0
            box_new  = box_in
            smpd_new = smpd_in
            write(logfhandle,*) 'Inputted smpd < smpd_target, no scaling done; simple_magic_boxes :: autoscale'
            return
        endif
        scale    = smpd_in/smpd_target
        box_new  = max(64,find_magic_box(nint(scale*real(box_in))))
        if( present(minbox) )then
            if( box_new < minbox )then
                box_new = minbox
            endif
        endif
        if( box_new >= box_in )then
            ! a floor (64, minbox) or the magic-box rounding at or above the input box: no crop,
            ! never an upsampling
            box_new  = box_in
            scale    = 1.0
            smpd_new = smpd_in
            return
        endif
        scale    = real(box_new)/real(box_in)
        smpd_new = smpd_in/scale
    end subroutine autoscale

end module simple_magic_boxes
