!@descr: statistics utility functions
module simple_stat
!$ use omp_lib
!$ use omp_lib_kinds
use simple_defs
use simple_type_defs
use simple_error,           only: simple_exception
use simple_is_check_assert, only: is_even
use simple_srch_sort_loc,   only: hpsort, selec, reverse
implicit none
#include "simple_local_flags.inc"

interface avg_sdev
    module procedure avg_sdev_1d
    module procedure avg_sdev_2d
    module procedure avg_sdev_3d
    module procedure avg_sdev_1d_dp
end interface avg_sdev

interface moment
    module procedure moment_1d
    module procedure moment_2d
    module procedure moment_3d
    module procedure moment_1d_masked
end interface

interface skewness
    module procedure skewness_1d
    module procedure skewness_2d
end interface

interface kurtosis
    module procedure kurtosis_1d
    module procedure kurtosis_2d
end interface

interface pearsn
    module procedure pearsn_1d
    module procedure pearsn_2d
    module procedure pearsn_3d
end interface

interface normalize
    module procedure normalize_1d
    module procedure normalize_2d
    module procedure normalize_3d
    module procedure normalize_1d_masked
end interface

interface normalize_minmax
    module procedure normalize_minmax_1d
    module procedure normalize_minmax_2d
end interface


interface normalize_sigm
    module procedure normalize_sigm_1d
    module procedure normalize_sigm_2d
    module procedure normalize_sigm_3d
end interface

interface merge_dmats
    module procedure merge_dmats_pair
    module procedure merge_dmats_triple
end interface

interface median
    module procedure median_sp, median_dp
end interface

interface mad
    module procedure mad_sp, mad_dp
end interface

real, parameter :: NNET_CONST = exp(1.)-1.

contains

    subroutine avg_sdev_1d( vec, avg, sdev, mask )
        real,              intent(in)           :: vec(:)
        real,              intent(inout)        :: avg, sdev
        logical,           optional, intent(in) :: mask(:)
        logical :: present_mask
        integer :: n
        real    :: rn
        present_mask = present(mask)
        if( present_mask )then
            n = count(mask)
        else
            n = size(vec)
        endif
        avg  = 0.
        sdev = 0.
        if( n == 0 )then
            return
        else if( n == 1 )then
            avg  = sum(vec, mask=mask)
            sdev = 0.
            return
        else
            rn = real(n)
            if( present_mask )then
                avg  = sum(vec, mask=mask) / rn
                sdev = sqrt(sum((vec - avg)**2., mask=mask) / (rn - 1.))
            else
                avg  = sum(vec) / rn
                sdev = sqrt(sum((vec - avg)**2.) / (rn - 1.))
            endif
        endif
    end subroutine avg_sdev_1d

    subroutine avg_sdev_2d( vec, avg, sdev, mask )
        real,              intent(in)           :: vec(:,:)
        real,              intent(inout)        :: avg, sdev
        logical,           optional, intent(in) :: mask(:,:)
        logical :: present_mask
        integer :: n
        real    :: rn
        present_mask = present(mask)
        if( present_mask )then
            n = count(mask)
        else
            n = size(vec)
        endif
        avg  = 0.
        sdev = 0.
        if( n == 0 )then
            return
        else if( n == 1 )then
            avg  = sum(vec, mask=mask)
            sdev = 0.
            return
        else
            rn   = real(n)
            if( present_mask )then
                avg  = sum(vec, mask=mask) / rn
                sdev = sqrt(sum((vec - avg)**2., mask=mask) / (rn - 1.))
            else
                avg  = sum(vec) / rn
                sdev = sqrt(sum((vec - avg)**2.) / (rn - 1.))
            endif
        endif
    end subroutine avg_sdev_2d

    subroutine avg_sdev_3d( vec, avg, sdev, mask )
        real,              intent(in)           :: vec(:,:,:)
        real,              intent(inout)        :: avg, sdev
        logical,           optional, intent(in) :: mask(:,:,:)
        logical :: present_mask
        integer :: n
        real    :: rn
        present_mask = present(mask)
        if( present_mask )then
            n = count(mask)
        else
            n = size(vec)
        endif
        avg  = 0.
        sdev = 0.
        if( n == 0 )then
            return
        else if( n == 1 )then
            avg  = sum(vec, mask=mask)
            sdev = 0.
            return
        else
            rn   = real(n)
            if( present_mask )then
                avg  = sum(vec, mask=mask) / rn
                sdev = sqrt(sum((vec - avg)**2., mask=mask) / (rn - 1.))
            else
                avg  = sum(vec) / rn
                sdev = sqrt(sum((vec - avg)**2.) / (rn - 1.))
            endif
        endif
    end subroutine avg_sdev_3d

    subroutine avg_sdev_1d_dp( vec, avg, sdev, mask )
        real(dp),          intent(in)           :: vec(:)
        real(dp),          intent(inout)        :: avg, sdev
        logical,           optional, intent(in) :: mask(:)
        real(dp) :: rn
        logical  :: present_mask
        integer  :: n
        present_mask = present(mask)
        if( present_mask )then
            n = count(mask)
        else
            n = size(vec)
        endif
        avg  = 0.d0
        sdev = 0.d0
        if( n == 0 )then
            return
        else if( n == 1 )then
            avg  = sum(vec, mask=mask)
            sdev = 0.
            return
        else
            rn   = real(n,dp)
            if( present_mask )then
                avg  = sum(vec, mask=mask) / rn
                sdev = sqrt(sum((vec - avg)**2.d0, mask=mask) / (rn-1.d0))
            else
                avg  = sum(vec) / rn
                sdev = sqrt(sum((vec - avg)**2.d0) / (rn - 1.d0))
            endif
        endif
    end subroutine avg_sdev_1d_dp

    function avg_frac_smallest( vec, frac ) result( avg )
        real,  intent(in) :: vec(:)
        real,  intent(in) :: frac
        real, allocatable :: tmp(:)
        integer           :: n, n_frac
        real              :: avg
        n = size(vec)
        allocate(tmp(n), source=vec)
        n_frac = ceiling(real(n) * frac)
        call hpsort(tmp)
        avg = sum(tmp(:n_frac)) / real(n_frac)
        deallocate(tmp)
    end function avg_frac_smallest

    subroutine moment_1d( data, ave, sdev, var, err )
        real,    intent(out) :: ave, sdev, var
        logical, intent(out) :: err
        real,    intent(in)  :: data(:)
        integer  :: n, i
        real     :: nr, dev
        real(dp) :: ep_dp, var_dp
        err  = .false.
        n    = size(data,1)
        nr   = real(n)
        ave  = 0.
        sdev = 0.
        var  = 0.
        if( n < 2 )then
            THROW_WARN('ERROR: n must be at least 2; moment_1d')
            return
        endif
        ! calc average
        ave = real(sum(real(data,dp))/real(n,dp), kind=kind(ave))
        ! calc sum of devs and sum of devs squared
        ep_dp  = 0.d0
        var_dp = 0.d0
        !$omp parallel do default(shared) private(i,dev) schedule(static)&
        !$omp reduction(+:ep_dp,var_dp) proc_bind(close)
        do i=1,n
            dev    = data(i) - ave
            ep_dp  = ep_dp   + real(dev,dp)
            var_dp = var_dp  + real(dev*dev,dp)
        end do
        !$omp end parallel do
        var  = real((var_dp - ep_dp**2./nr)/(nr-1.)) ! corrected two-pass formula
        sdev = 0.
        if( var > 0. ) sdev = sqrt(var)
        if( abs(var) < TINY )then
            if( var < 0. )then
                err  = .true.
                ave  = 0.
            endif
            var  = 0.
            sdev = 0.
        endif
    end subroutine moment_1d

    subroutine moment_2d( data, ave, sdev, var, err )
        real,    intent(out) :: ave, sdev, var
        logical, intent(out) :: err
        real,    intent(in)  :: data(:,:)
        integer  :: nx, ny, n, i, j
        real     :: nr, dev
        real(dp) :: ep_dp, var_dp
        err  = .false.
        nx   = size(data,1)
        ny   = size(data,2)
        n    = nx*ny
        nr   = real(n)
        ave  = 0.
        sdev = 0.
        var  = 0.
        if( n < 2 )then
            THROW_WARN('ERROR: n must be at least 2; moment_2d')
            return
        endif
        ! calc average
        ave = real(sum(real(data,dp))/real(n,dp), kind=kind(ave))
        ! calc sum of devs and sum of devs squared
        ep_dp = 0._dp
        var_dp = 0._dp
        !$omp parallel do default(shared) private(i,j,dev) schedule(static)&
        !$omp reduction(+:ep_dp,var_dp) proc_bind(close) collapse(2)
        do i=1,nx
            do j=1,ny
                dev    = data(i,j)-ave
                ep_dp  = ep_dp+real(dev,dp)
                var_dp = var_dp+real(dev*dev,dp)
            end do
        end do
        !$omp end parallel do
        var  = real((var_dp-ep_dp**2./nr)/(nr-1.)) ! corrected two-pass formula
        sdev = 0.
        if( var > 0. ) sdev = sqrt(var)
        if( abs(var) < TINY )then
            if( var < 0. )then
                err = .true.
                ave = 0.
            endif
            var  = 0.
            sdev = 0.
        endif
    end subroutine moment_2d

    subroutine moment_3d( data, ave, sdev, var, err )
        real,    intent(out) :: ave, sdev, var
        logical, intent(out) :: err
        real,    intent(in)  :: data(:,:,:)
        integer  :: nx, ny, nz, n, i, j, k
        real     :: nr, dev
        real(dp) :: ep_dp, var_dp
        err  = .false.
        nx   = size(data,1)
        ny   = size(data,2)
        nz   = size(data,3)
        n    = nx*ny*nz
        nr   = real(n)
        ave  = 0.
        sdev = 0.
        var  = 0.
        if( n < 2 )then
            THROW_WARN('ERROR: n must be at least 2; moment_3d')
            return
        endif
        ave = real(sum(real(data,dp))/real(n,dp), kind=kind(ave))
        ! calc sum of devs and sum of devs squared
        ep_dp = 0._dp
        var_dp = 0._dp
        !$omp parallel do default(shared) private(i,j,k,dev) schedule(static)&
        !$omp reduction(+:ep_dp,var_dp) proc_bind(close) collapse(3)
        do i=1,nx
            do j=1,ny
                do k=1,nz
                    dev = data(i,j,k)-ave
                    ep_dp = ep_dp+real(dev,dp)
                    var_dp = var_dp+real(dev*dev,dp)
                end do
            end do
        end do
        !$omp end parallel do
        var = real((var_dp-ep_dp**2./nr)/(nr-1.)) ! corrected two-pass formula
        sdev = 0.
        if( var > 0. ) sdev = sqrt(var)
        if( abs(var) < TINY )then
            if( var < 0. )then
                err  = .true.
                ave  = 0.
            endif
            var  = 0.
            sdev = 0.
        endif
    end subroutine moment_3d

    subroutine moment_1d_masked( data, ave, sdev, var, err, mask )
        real,    intent(out) :: ave, sdev, var
        logical, intent(out) :: err
        real,    intent(in)  :: data(:)
        logical, intent(in)  :: mask(:)
        integer  :: n, i, sz
        real     :: nr, dev
        real(dp) :: ep_dp, var_dp
        err  = .false.
        sz   = size(data)
        if( sz /= size(mask) ) THROW_HARD('mask does not conform with data; moment_1d_masked')
        n    = count(mask)
        nr   = real(n)
        ave  = 0.
        sdev = 0.
        var  = 0.
        if( n < 2 )then
            THROW_WARN('ERROR: n must be at least 2')
            return
        endif
        ! calc average
        ave = real(sum(real(data,dp), mask=mask)/real(n,dp), kind=kind(ave))
        ! calc sum of devs and sum of devs squared
        ep_dp  = 0._dp
        var_dp = 0._dp
        !$omp parallel do default(shared) private(i,dev) schedule(static)&
        !$omp reduction(+:ep_dp,var_dp) proc_bind(close)
        do i=1,sz
            if( mask(i) )then
                dev = data(i) - ave
                ep_dp  = ep_dp + real(dev,dp)
                var_dp = var_dp + real(dev*dev,dp)
            endif
        end do
        !$omp end parallel do
        var = real((var_dp-ep_dp**2./nr)/(nr-1.)) ! corrected two-pass formula
        sdev = 0.
        if( var > 0. ) sdev = sqrt(var)
        if( abs(var) < TINY )then
            if( var < 0. )then
                err  = .true.
                ave  = 0.
            endif
            var  = 0.
            sdev = 0.
        endif
    end subroutine moment_1d_masked

    subroutine moment_serial( data, ave, sdev, var, err, mask )
        real,    intent(out) :: ave, sdev, var
        logical, intent(out) :: err
        real,    intent(in)  :: data(:)
        logical, intent(in)  :: mask(:)
        integer  :: n, i, sz
        real     :: nr, dev
        real(dp) :: ep_dp, var_dp
        err  = .false.
        sz   = size(data)
        if( sz /= size(mask) ) THROW_HARD('mask does not conform with data; moment_serial')
        n    = count(mask)
        nr   = real(n)
        ave  = 0.
        sdev = 0.
        var  = 0.
        if( n < 2 )then
            THROW_WARN('ERROR: n must be at least 2; moment_serial')
            return
        endif
        ! calc average
        ave = real(sum(real(data,dp), mask=mask)/real(n,dp), kind=kind(ave))
        ! calc sum of devs and sum of devs squared
        ep_dp  = 0._dp
        var_dp = 0._dp
        do i=1,sz
            if( mask(i) )then
                dev = data(i) - ave
                ep_dp  =  ep_dp + real(dev,dp)
                var_dp = var_dp + real(dev*dev,dp)
            endif
        end do
        var = real((var_dp-ep_dp**2./nr)/(nr-1.)) ! corrected two-pass formula
        sdev = 0.
        if( var > 0. ) sdev = sqrt(var)
        if( abs(var) < TINY )then
            if( var < 0. )then
                err  = .true.
                ave  = 0.
            endif
            var  = 0.
            sdev = 0.
        endif
    end subroutine moment_serial

    real function skewness_1d( data )
        real, intent(in) :: data(:)
        real(dp) :: mu, k2, k3, c
        integer  :: n
        skewness_1d = 0.
        n  = size(data)
        if( n < 3 )then
            THROW_WARN('ERROR: n must be at least 2; skewness_1d')
        else
            mu = sum(real(data,dp)) / real(n,dp)
            k2 = sum((real(data,dp)-mu)**2) / real(n,dp)
            if( k2 > DTINY )then
                k3 = sum((real(data,dp)-mu)**3) / real(n,dp)
                c  = sqrt(real(n*(n-1),dp)) / real(n-2,dp) ! unbiased
                skewness_1d = real(c * k3 / k2**1.5d0)
            endif
        endif
    end function skewness_1d

    real function skewness_2d( data, mask )
        real,              intent(in)           :: data(:,:)
        logical,           optional, intent(in) :: mask(:,:)
        real(dp) :: mu, k2, k3, c
        real(qp) :: sq
        integer  :: n
        skewness_2d = 0.
        n  = size(data)
        if( n < 3 )then
            THROW_WARN('ERROR: n must be at least 2; skewness_2d')
            return
        endif
        if( present(mask) )then
            if( size(mask) /= n ) THROW_HARD('ERROR: Incompatibe dimensions; skewness_2d')
            n  = count(mask)
            mu = sum(real(data,dp), mask=mask) / real(n,dp)
            k3 = sum((real(data,dp)-mu)**3, mask=mask) / real(n,dp)
            k2 = sum((real(data,dp)-mu)**2, mask=mask) / real(n,dp)
        else
            mu = sum(real(data,dp)) / real(n,dp)
            k3 = sum((real(data,dp)-mu)**3) / real(n,dp)
            k2 = sum((real(data,dp)-mu)**2) / real(n,dp)
        endif
        if( k2 > DTINY )then
            sq = real(n, qp) * real(n-1, qp)
            c = real(sqrt(sq) / real(n-2,dp), kind=kind(c)) ! unbiased
            skewness_2d = real(c * k3 / k2**1.5d0)
        endif
    end function skewness_2d

    real function kurtosis_1d( data )
        real, intent(in) :: data(:)
        real(dp) :: mu, k2, k4, k4b, c1, c2
        integer  :: n
        kurtosis_1d = 0.
        n  = size(data)
        if( n < 4 )then
            THROW_WARN('ERROR: n must be at least 2; kurtosis_1d')
            return
        endif
        mu = sum(real(data,dp)) / real(n,dp)
        k4b = sum((real(data,dp)-mu)**4)
        k2 = sum((real(data,dp)-mu)**2) / real(n,dp)
        if( k2 > DTINY )then
            ! calculation split: numerical overflow
            c1 =     real(n+1,dp) / real(n-1,dp)
            c1 = c1*(real(n,dp)   / real(n-2,dp))
            c1 = c1               / real(n-3,dp)
            k4 = c1*k4b
            c2 =     real(n-1,dp) / real(n-2,dp)
            c2 = c2*(real(n-1,dp) / real(n-3,dp))
            kurtosis_1d = real(k4 / k2**2 - 3.d0 * c2)
        endif
    end function kurtosis_1d

    real function kurtosis_2d( data, mask )
        real,              intent(in)           :: data(:,:)
        logical,           optional, intent(in) :: mask(:,:)
        real(dp) :: mu, k2, k4, k4b, c1, c2
        integer  :: n
        kurtosis_2d = 0.
        n  = size(data)
        if( n < 4 )then
            THROW_WARN('ERROR: n must be at least 2; kurtosis_2d')
            return
        endif
        if( present(mask) )then
            if( size(mask) /= n ) THROW_HARD('ERROR: Incompatibe dimensions; kurtosis_2d')
            n   = count(mask)
            mu  = sum(real(data,dp), mask=mask) / real(n,dp)
            k4b = sum((real(data,dp)-mu)**4, mask=mask)
            k2  = sum((real(data,dp)-mu)**2, mask=mask) / real(n,dp)
        else
            mu  = sum(real(data,dp)) / real(n,dp)
            k4b = sum((real(data,dp)-mu)**4)
            k2  = sum((real(data,dp)-mu)**2) / real(n,dp)
        endif
        if( k2 > DTINY )then
            ! calculation split: numerical overflow
            c1 =     real(n+1,dp) / real(n-1,dp)
            c1 = c1*(real(n,dp)   / real(n-2,dp))
            c1 = c1               / real(n-3,dp)
            k4 = c1*k4b
            c2 =     real(n-1,dp) / real(n-2,dp)
            c2 = c2*(real(n-1,dp) / real(n-3,dp))
            kurtosis_2d = real(k4 / k2**2 - 3.d0 * c2)
        endif
    end function kurtosis_2d

    function pearsn_1d( x, y ) result( r )
        real, intent(in) :: x(:),y(:)
        real    :: r,ax,ay,sxx,syy,sxy,xt,yt
        integer :: j, n
        n = size(x)
        if( size(y) /= n ) THROW_HARD('arrays not equal size in pearsn_1d; pearsn_1d')
        ax  = sum(x)/real(n)
        ay  = sum(y)/real(n)
        sxx = 0.
        syy = 0.
        sxy = 0.
        !$omp parallel do default(shared) private(j,xt,yt) &
        !$omp reduction(+:sxx,syy,sxy) schedule(static) proc_bind(close)
        do j=1,n
            xt  = x(j)-ax
            yt  = y(j)-ay
            sxx = sxx+xt**2
            syy = syy+yt**2
            sxy = sxy+xt*yt
        end do
        !$omp end parallel do
        if( sxx > TINY .and. syy > TINY )then
            r = max(-1.,min(1.,sxy/sqrt(sxx*syy)))
        else
            r = 0.
        endif
    end function pearsn_1d

    function pearsn_serial( x, y ) result( r )
        real, intent(in) :: x(:),y(:)
        real    :: r,ax,ay,sxx,syy,sxy,xt,yt
        integer :: j, n
        n = size(x)
        if( size(y) /= n ) THROW_HARD('pearsn_serial')
        ax  = sum(x) / real(n)
        ay  = sum(y) / real(n)
        sxx = 0.
        syy = 0.
        sxy = 0.
        do j=1,n
            xt  = x(j) - ax
            yt  = y(j) - ay
            sxx = sxx + xt**2
            syy = syy + yt**2
            sxy = sxy + xt*yt
        end do
        if( sxx > TINY .and. syy > TINY )then
            r = sxy / sqrt(sxx * syy)
        else
            r = 0.
        endif
    end function pearsn_serial

    function pearsn_serial_8( n, x, y ) result( r )
        integer,  intent(in) :: n
        real(dp), intent(in) :: x(:),y(:)
        real(dp) :: ax,ay,sxx,syy,sxy,xt,yt,prod,dn
        real     :: r
        integer  :: j
        dn  = dble(n)
        ax  = sum(x)/dn
        ay  = sum(y)/dn
        sxx = 0.d0
        syy = 0.d0
        sxy = 0.d0
        do j=1,n
            xt  = x(j) - ax
            yt  = y(j) - ay
            sxx = sxx + xt * xt
            syy = syy + yt * yt
            sxy = sxy + xt * yt
        end do
        prod = sxx * syy
        r    = 0.
        if( prod > 0.d0 ) r = real(max(-1.d0,min(1.d0,sxy/sqrt(prod))),kind=4)
    end function pearsn_serial_8

    function pearsn_2d( x, y ) result( r )
        real, intent(in) :: x(:,:),y(:,:)
        real    :: r,ax,ay,sxx,syy,sxy,xt,yt
        integer :: i, j, nx, ny
        nx = size(x,1)
        ny = size(x,2)
        if( size(y,1) /= nx .or. size(y,2) /= ny ) THROW_HARD('arrays not equal size in pearsn_2d')
        ax  = sum(x)/real(nx*ny)
        ay  = sum(y)/real(nx*ny)
        sxx = 0.
        syy = 0.
        sxy = 0.
        do i=1,nx
            do j=1,ny
                xt  = x(i,j)-ax
                yt  = y(i,j)-ay
                sxx = sxx+xt**2
                syy = syy+yt**2
                sxy = sxy+xt*yt
            end do
        end do
        if( sxx > TINY .and. syy > TINY )then
            r = max(-1.,min(1.,sxy/sqrt(sxx*syy)))
        else
            r = 0.
        endif
    end function pearsn_2d

    function pearsn_3d( x, y ) result( r )
        real, intent(in) :: x(:,:,:),y(:,:,:)
        real    :: r,ax,ay,sxx,syy,sxy,xt,yt
        integer :: i, j, k, nx, ny, nz
        nx = size(x,1)
        ny = size(x,2)
        nz = size(x,3)
        if( size(y,1) /= nx .or. size(y,2) /= ny .or. size(y,3) /= nz )&
        THROW_HARD('arrays not equal size, in pearsn_3d')
        ax  = sum(x)/real(nx*ny*nz)
        ay  = sum(y)/real(nx*ny*nz)
        sxx = 0.
        syy = 0.
        sxy = 0.
        do i=1,nx
            do j=1,ny
                do k=1,nz
                    xt  = x(i,j,k)-ax
                    yt  = y(i,j,k)-ay
                    sxx = sxx+xt**2
                    syy = syy+yt**2
                    sxy = sxy+xt*yt
                end do
            end do
        end do
        if( sxx > TINY .and. syy > TINY )then
            r = max(-1.,min(1.,sxy/sqrt(sxx*syy)))
        else
            r = 0.
        endif
    end function pearsn_3d

    !> Fisher z of a correlation r over neff independent coefficients (its z-score against zero correlation)
    real function fisher_z( r, neff )
        real, intent(in) :: r, neff
        fisher_z = atanh(min(max(r, -0.999999), 0.999999)) * sqrt(max(neff - 3., 1.))
    end function fisher_z

    function spear( n, rank1, rank2 ) result( r )
        integer, intent(in) :: n, rank1(n), rank2(n)
        real :: r
        r = 1. - (6. * real(sum((rank1 - rank2)**2))) / real((n * (n**2 - 1)))
    end function spear

    subroutine normalize_1d( arr, err )
        real,    intent(inout) :: arr(:)
        logical, intent(out)   :: err
        real :: ave, sdev, var
        call moment_1d( arr, ave, sdev, var, err )
        if( err ) return
        arr = (arr-ave)/sdev
    end subroutine normalize_1d

    subroutine normalize_2d( arr, err )
        real,    intent(inout)  :: arr(:,:)
        logical, intent(out)    :: err
        real :: ave, sdev, var
        call moment_2d( arr, ave, sdev, var, err )
        if( err ) return
        arr = (arr-ave)/sdev
    end subroutine normalize_2d

    subroutine normalize_3d( arr, err )
        real,    intent(inout) :: arr(:,:,:)
        logical, intent(out)   :: err
        real :: ave, sdev, var
        call moment_3d( arr, ave, sdev, var, err )
        if( err ) return
        arr = (arr-ave)/sdev
    end subroutine normalize_3d

    subroutine normalize_1d_masked( arr, err, mask )
        real,    intent(inout) :: arr(:)
        logical, intent(out)   :: err
        logical, intent(in)    :: mask(:)
        real :: ave, sdev, var
        call moment_1d_masked( arr, ave, sdev, var, err, mask )
        if( err ) return
        where( mask ) arr = (arr-ave)/sdev
    end subroutine normalize_1d_masked

    subroutine normalize_sigm_1d( arr )
        real, intent(inout) :: arr(:)
        real                :: smin, smax, delta
        if( size(arr) == 1 )then
            arr(1) = max(0., min(arr(1), 1.))
            return
        endif
        ! find minmax
        smin  = minval(arr)
        smax  = maxval(arr)
        delta = smax-smin
        if( delta > TINY )then
            ! create [0,1]-normalized vector
            !$omp parallel workshare default(shared)
            arr = (exp((arr-smin)/delta)-1.)/NNET_CONST
            !$omp end parallel workshare
        else
            THROW_WARN('normalize_sigm_1d, division with zero, no normalisation done')
        endif
    end subroutine normalize_sigm_1d

    subroutine normalize_sigm_2d( arr )
        real, intent(inout) :: arr(:,:)
        real                :: smin, smax, delta
        ! find minmax
        smin  = minval(arr)
        smax  = maxval(arr)
        delta = smax-smin
        if( delta > TINY )then
            ! create [0,1]-normalized vector
            !$omp parallel workshare default(shared)
            arr = (exp((arr-smin)/delta)-1.)/NNET_CONST
            !$omp end parallel workshare
        else
            THROW_WARN('normalize_sigm_2d, division with zero, no normalisation done')
        endif
    end subroutine normalize_sigm_2d

    subroutine normalize_sigm_3d( arr )
        real, intent(inout) :: arr(:,:,:)
        real                :: smin, smax, delta
        ! find minmax
        smin  = minval(arr)
        smax  = maxval(arr)
        delta = smax-smin
        if( delta > TINY )then
            ! create [0,1]-normalized vector
            !$omp parallel workshare default(shared)
            arr = (exp((arr-smin)/delta)-1.)/NNET_CONST
            !$omp end parallel workshare
        else
            THROW_WARN('normalize_sigm_3d, division with zero, no normalisation done')
        endif
    end subroutine normalize_sigm_3d

    subroutine normalize_minmax_1d( arr )
        real, intent(inout) :: arr(:)
        real                :: smin, smax, delta
        smin  = minval(arr)
        smax  = maxval(arr)
        delta = smax - smin
        arr   = (arr - smin)/delta
    end subroutine normalize_minmax_1d

    subroutine normalize_minmax_2d( arr )
        real, intent(inout) :: arr(:,:)
        real                :: smin, smax, delta
        smin  = minval(arr)
        smax  = maxval(arr)
        delta = smax - smin
        arr   = (arr - smin)/delta
    end subroutine normalize_minmax_2d

    subroutine prepare_tree_sub_distmat(context, sub_distmat)
        character(len=*), intent(in)    :: context
        real,             intent(inout) :: sub_distmat(:,:)
        integer :: nrefs, i, j
        real    :: vij, vji, vsym, tol, smin, smax, delta
        nrefs = size(sub_distmat, 1)
        if( size(sub_distmat, 2) /= nrefs ) then
            THROW_HARD(trim(context)//': sub_distmat must be square')
        end if
        if( nrefs <= 1 ) then
            if( nrefs == 1 ) sub_distmat(1,1) = 0.0
            return
        end if
        do i = 1, nrefs
            sub_distmat(i,i) = 0.0
        end do
        do i = 1, nrefs - 1
            do j = i + 1, nrefs
                vij = sub_distmat(i,j)
                vji = sub_distmat(j,i)
                if( vij /= vij .or. vji /= vji ) then
                    THROW_HARD(trim(context)//': sub_distmat contains NaN')
                end if
                if( abs(vij) > huge(1.0) .or. abs(vji) > huge(1.0) ) then
                    THROW_HARD(trim(context)//': sub_distmat contains non-finite values')
                end if
                tol = 100.0 * epsilon(1.0) * max(1.0, max(abs(vij), abs(vji)))
                if( abs(vij - vji) > tol ) then
                    THROW_HARD(trim(context)//': sub_distmat must be symmetric')
                end if
                vsym = 0.5 * (vij + vji)
                if( vsym < 0.0 ) then
                    if( abs(vsym) > tol ) THROW_HARD(trim(context)//': sub_distmat contains negative distances')
                    vsym = 0.0
                end if
                sub_distmat(i,j) = vsym
                sub_distmat(j,i) = vsym
            end do
        end do
        smin  = minval(sub_distmat)
        smax  = maxval(sub_distmat)
        delta = smax - smin
        if( delta <= epsilon(max(1.0, smax)) ) then
            sub_distmat = 0.0
            return
        end if
        sub_distmat = (sub_distmat - smin) / delta
        do i = 1, nrefs
            sub_distmat(i,i) = 0.0
        end do
    end subroutine prepare_tree_sub_distmat

    subroutine robust_normalize_minmax( arr )
        real, intent(inout) :: arr(:)
        real                :: smin, smax, delta
        call robust_normalization(arr)
        smin  = minval(arr)
        smax  = maxval(arr)
        delta = smax - smin
        arr   = (arr - smin)/delta
    end subroutine robust_normalize_minmax

    ! a value below 0.1 is considered a “small” difference
    pure real function std_mean_diff( avg1, avg2, sig1, sig2 )
        real, intent(in) :: avg1, avg2, sig1, sig2
        std_mean_diff = abs(avg1 - avg2) / sqrt(0.5 * (sig1**2. + sig2**2.))
    end function std_mean_diff

    !>  \brief  is for calculating variable statistics
    subroutine calc_stats( arr, statvars, mask )
        real,               intent(in)            :: arr(:)
        type(stats_struct), intent(out)           :: statvars
        logical,            optional,  intent(in) :: mask(:)
        real, allocatable :: tmparr(:)
        real              :: var
        logical           :: err
        if( present(mask) )then
            call moment(arr, statvars%avg, statvars%sdev, var, err, mask)
            tmparr        = pack(arr, mask=mask)
            statvars%med  = median_nocopy(tmparr)
            statvars%minv = minval(arr, mask)
            statvars%maxv = maxval(arr, mask)
            deallocate(tmparr)
        else
            call moment(arr, statvars%avg, statvars%sdev, var, err)
            statvars%med  = median(arr)
            statvars%minv = minval(arr)
            statvars%maxv = maxval(arr)
        endif
    end subroutine calc_stats

    elemental pure function norm_corr( xprod, sqprod1, sqprod2 ) result( cc_norm )
        real, intent(in) :: xprod, sqprod1, sqprod2
        real :: eps, sqrt_denom, cc_norm
        sqrt_denom = sqrt(sqprod1 * sqprod2)
        eps = epsilon(xprod)
        if( xprod < eps .and. sqprod1 < eps .and. sqprod2 < eps )then
            cc_norm = 1.
        elseif( sqrt_denom < eps )then
            cc_norm = 0.
        else
            cc_norm = xprod / sqrt_denom
        endif
    end function norm_corr

    elemental pure function norm_corr_8( xprod, sqprod1, sqprod2 ) result( cc_norm )
        real(dp), intent(in) :: xprod, sqprod1, sqprod2
        real(dp) :: eps, sqrt_denom, cc_norm
        sqrt_denom = sqrt(sqprod1 * sqprod2)
        eps = epsilon(xprod)
        if( xprod < eps .and. sqprod1 < eps .and. sqprod2 < eps )then
            cc_norm = 1.
        elseif( sqrt_denom < eps )then
            cc_norm = 0.
        else
            cc_norm = xprod / sqrt_denom
        endif
    end function norm_corr_8

    function corrs2weights( corrs, crit, p, norm_sigm ) result( weights )
        real,                           intent(in)           :: corrs(:) !< correlation input
        integer(kind=kind(ENUM_WCRIT)), intent(in)           :: crit
        real,                           optional, intent(in) :: p
        logical,                        optional, intent(in) :: norm_sigm
        real, allocatable :: weights(:), corrs_copy(:)
        real, parameter   :: THRESHOLD=1.5
        real              :: maxminratio, corrmax, corrmin, minw
        integer           :: ncorrs
        logical           :: nnorm_sigm
        nnorm_sigm = .true.
        if( present(norm_sigm) ) nnorm_sigm = norm_sigm
        ncorrs = size(corrs)
        allocate(weights(ncorrs), source=0.)
        allocate(corrs_copy(ncorrs), source=corrs)
        corrmax = maxval(corrs_copy)
        if( corrmax <= 0. )then
            ! weighting does not make sense, put them all to 0.
            return
        endif
        ! remove negatives to prevent corrs around zero to recieve any weight power
        where( corrs_copy <= TINY ) corrs_copy = 0.
        ! correlation-based weights
        select case(crit)
            case(CORRW_CRIT)
                if( nnorm_sigm )then
                    corrmin     = minval(corrs_copy, mask=corrs_copy > TINY)
                    maxminratio = corrmax / corrmin
                    if( maxminratio >= THRESHOLD )then
                       ! min/max normalise the correlations
                       call normalize_sigm(corrs_copy)
                    endif
                endif
                ! calculate the exponential of the negative distances
                where( corrs_copy > TINY )
                    weights = exp(-(1. - corrs_copy))
                else where
                    weights = 0.
                end where
                ! normalize weights
                weights = weights / sum(weights)
            case(CORRW_ZSCORE_CRIT)
                weights = z_scores(corrs_copy)
                minw    = minval(weights)
                weights = weights + abs(minw)
                where( corrs_copy <= 0. ) weights = 0.
            case(RANK_SUM_CRIT,RANK_CEN_CRIT,RANK_EXP_CRIT,RANK_INV_CRIT)
                ! convert to rank-based weights
                weights = corrs_copy
                call conv2rank_weights(ncorrs, weights, crit, p)
            case(UNIFORM_CRIT)
                ! uniform distribution
                weights = 1. / real(ncorrs)
            case DEFAULT
                THROW_HARD('Unsupported conversion criterion; corrs2weights')
        end select
    end function corrs2weights

    elemental real(dp) function corr2distweight( cc, npix, tau )
        real,    intent(in) :: cc   ! correlation
        integer, intent(in) :: npix ! total number of carteasian pixels
        real,    intent(in) :: tau  !< scale factor
        corr2distweight = 2.d0 * (1.d0-real(cc,dp)) * real(npix,dp) / real(tau,dp)
    end function corr2distweight

    ! sampling methods

    subroutine power_sampling( P, n, corrs, order, nb, ind, rank, cc )
        use simple_rnd, only: ran3
        real,    intent(in)    :: P
        integer, intent(in)    :: n, nb
        real,    intent(inout) :: corrs(n), cc
        integer, intent(inout) :: order(n), ind, rank
        real    :: cdf(nb), r
        integer :: i
        if( nb == 1 )then
            rank = n
            ind  = maxloc(corrs,dim=1)
            cc   = corrs(ind)
            return
        endif
        order = (/(i,i=1,n)/)
        call hpsort(corrs, order)
        cdf = corrs(n-nb+1:n)
        if( all(cdf<TINY) )then
            rank = n
            ind  = order(rank)
            cc   = corrs(rank)
            return
        endif
        where( cdf < TINY ) cdf = 0.
        do i = 2,nb
            cdf(i) = cdf(i) + cdf(i-1)
        enddo
        cdf = cdf / sum(cdf)
        r   = ran3()
        r   = min(1.,max(0.,1.-r**P))
        rank = 0
        do i = 1,nb
            if( cdf(i) > r )then
                rank = i
                exit
            endif
        enddo
        if( rank == 0 ) rank = nb
        rank = n - nb + rank ! rank of selected value
        ind  = order(rank)   ! index
        cc   = corrs(rank)   ! value
    end subroutine power_sampling

    subroutine squared_sampling( n, corrs, order, nb, ind, rank, cc )
        integer, intent(in)    :: n, nb
        real,    intent(inout) :: corrs(n), cc
        integer, intent(inout) :: order(n), ind, rank
        call power_sampling( 2.0, n, corrs, order, nb, ind, rank, cc)
    end subroutine squared_sampling

    pure integer function neighfrac2nsmpl( neighfrac, n )
        real,    intent(in) :: neighfrac
        integer, intent(in) :: n
        neighfrac2nsmpl = nint(real(n)*(neighfrac/3.))
        neighfrac2nsmpl = max(2,min(neighfrac2nsmpl, n))
    end function neighfrac2nsmpl

    !>   Kolmogorov-Smirnov test to deduce equivalence or non-equivalence
    !>  between two distributions.
    !          The routine returns the K-S statistic d, and the significance
    !          level prob for the null hypothesis that the data sets are drawn
    !          from the same distribution. Small values for prob show that the
    !          cumulative distribution function of data1 is significantly
    !          different from that of data2. The input arrays are modified
    !          (sorted)
    subroutine kstwo( data1, n1, data2, n2, d, prob )
        integer, intent(in)    :: n1, n2
        real,    intent(inout) :: data1(n1), data2(n2), d, prob !< significance
        integer                :: j1, j2
        real                   :: d1, d2, dt, en1, en2, en, fn1, fn2
        call hpsort(data1)
        call hpsort(data2)
        en1 = n1
        en2 = n2
        j1  = 1
        j2  = 1
        fn1 = 0.
        fn2 = 0.
        d   = 0.
        do while(j1.le.n1.and.j2.le.n2)
            d1 = data1(j1)
            d2 = data2(j2)
            if(d1.le.d2)then
                fn1 = j1/en1
                j1  = j1+1
            endif
            if(d2.le.d1)then
                fn2 = j2/en2
                j2  = j2+1
            endif
            dt = abs(fn2-fn1)
            if(dt.gt.d) d = dt
        end do
        en   = sqrt(en1*en2/(en1+en2))
        prob = probks((en+0.12+0.11/en)*d) ! significance

        contains

            !< Calculate K-S significance test
            function probks( alam ) result( p )
                real, intent(in) :: alam
                real            :: p, a2, fac, term, termbf
                real, parameter :: EPS1=0.001, EPS2=1.e-8
                integer         :: j
                a2  = -2.*alam**2
                fac = 2.
                p = 0.
                termbf = 0. ! prev term in sum
                do j=1,100
                    term = fac*exp(a2*j**2)
                    p = p+term
                    if(abs(term).le.EPS1*termbf.or.abs(term).le.EPS2*p) return
                    fac = -fac ! alternate signs in sum
                    termbf = abs(term)
                end do
                p=1. ! fail to converge
            end function probks

    end subroutine kstwo

    subroutine analyze_smat( s, symmetrize, smin, smax )
        real,    intent(inout) :: s(:,:)       !< similarity matrix
        logical, intent(in)    :: symmetrize   !< force diag symmetry
        real,    intent(out)   :: smin, smax
        integer             :: i, j, n, npairs
        if( size(s,1) .ne. size(s,2) )then
            THROW_HARD('not a similarity matrix')
        endif
        n      = size(s,1)
        npairs = (n*(n-1))/2
        smin   = s(1,2)
        smax   = smin
        do i=1,n-1
            do j=i+1,n
                if( symmetrize ) s(j,i)  = s(i,j)
                if( s(i,j) < smin ) smin = s(i,j)
                if( s(i,j) > smax ) smax = s(i,j)
            end do
        end do
    end subroutine analyze_smat

    function dmat2smat( dmat ) result( smat )
        real, intent(in)  :: dmat(:,:)
        real, allocatable :: smat(:,:)
        integer           :: n1, n2
        n1 = size(dmat,1)
        n2 = size(dmat,2)
        allocate(smat(n1,n2), source=dmat)
        call normalize_minmax(smat)
        smat = exp(-smat)
    end function dmat2smat

    function smat2dmat( smat ) result( dmat )
        real, intent(in)  :: smat(:,:)
        real, allocatable :: dmat(:,:)
        integer           :: n1, n2
        n1 = size(smat,1)
        n2 = size(smat,2)
        allocate(dmat(n1,n2), source=smat)
        call normalize_minmax(dmat)
        where( dmat < TINY )
            dmat = 1.
        elsewhere
            dmat = -log(dmat)
        endwhere
    end function smat2dmat

    subroutine scores2scores_percen( scores )
        real, intent(inout) :: scores(:)
        if( size(scores) == 1 )then
            scores = min(1.0,max(scores, 0.0)) * 100.
        else
            call normalize_minmax(scores)     ! scores [0,1]
            scores = 100. * scores            ! scores [0,100]
        endif
    end subroutine scores2scores_percen

    subroutine dists2scores_percen( dists )
        real, intent(inout) :: dists(:)
        if( size(dists) == 1 )then
            dists = min(1.0,max(dists, 0.0)) * 100.
        else
            call normalize_minmax(dists)     ! distances [0,1]
            dists = -100. * (dists - 1.)     ! scores    [0,100
            where( dists < SMALL) dists = 0. ! 4 pretty printing
        endif
    end subroutine dists2scores_percen

    function merge_smats( smat1, smat2 ) result( smat )
        real, intent(in)  :: smat1(:,:), smat2(:,:)
        real, allocatable :: smat(:,:), tmpmat(:,:)
        integer           :: sz1_1, sz1_2, sz2_1, sz2_2, n1, n2
        sz1_1 = size(smat1,1)
        sz1_2 = size(smat1,2)
        sz2_1 = size(smat2,1)
        sz2_2 = size(smat2,2)
        if( sz1_1 /= sz2_1 .or. sz1_2 /= sz2_2 ) THROW_HARD('identical similarity matrices assumed')
        n1 = sz1_1
        n2 = sz1_2
        allocate(smat(n1,n2),   source=smat1)
        allocate(tmpmat(n1,n2), source=smat2)
        call normalize_minmax(smat)
        call normalize_minmax(tmpmat)
        smat = 0.5 * (smat + tmpmat)
    end function merge_smats

    function merge_dmats_pair( dmat1, dmat2 ) result( dmat )
        real, intent(in)  :: dmat1(:,:), dmat2(:,:)
        real, allocatable :: dmat(:,:), tmpmat(:,:)
        integer           :: sz1_1, sz1_2, sz2_1, sz2_2, n1, n2
        sz1_1 = size(dmat1,1)
        sz1_2 = size(dmat1,2)
        sz2_1 = size(dmat2,1)
        sz2_2 = size(dmat2,2)
        if( sz1_1 /= sz2_1 .or. sz1_2 /= sz2_2 ) THROW_HARD('identical similarity matrices assumed')
        n1 = sz1_1
        n2 = sz1_2
        allocate(dmat(n1,n2),   source=dmat1)
        allocate(tmpmat(n1,n2), source=dmat2)
        call normalize_minmax(dmat)
        call normalize_minmax(tmpmat)
        dmat = 0.5 * (dmat + tmpmat)
    end function merge_dmats_pair

    function merge_dmats_triple( dmat1, dmat2, dmat3 ) result( dmat )
        real, intent(in)  :: dmat1(:,:), dmat2(:,:), dmat3(:,:)
        real, allocatable :: dmat(:,:), tmpmat1(:,:), tmpmat2(:,:)
        integer           :: sz1_1, sz1_2, sz2_1, sz2_2, sz3_1, sz3_2, n1, n2
        sz1_1 = size(dmat1,1)
        sz1_2 = size(dmat1,2)
        sz2_1 = size(dmat2,1)
        sz2_2 = size(dmat2,2)
        sz3_1 = size(dmat3,1)
        sz3_2 = size(dmat3,2)
        if( sz1_1 /= sz2_1 .or. sz1_2 /= sz2_2 ) THROW_HARD('identical similarity matrices assumed')
        if( sz1_1 /= sz3_1 .or. sz1_2 /= sz3_2 ) THROW_HARD('identical similarity matrices assumed')
        n1 = sz1_1
        n2 = sz1_2
        allocate(dmat(n1,n2),    source=dmat1)
        allocate(tmpmat1(n1,n2), source=dmat2)
        allocate(tmpmat2(n1,n2), source=dmat3)
        call normalize_minmax(dmat)
        call normalize_minmax(tmpmat1)
        call normalize_minmax(tmpmat2)
        dmat = (dmat + tmpmat1 + tmpmat2) / 3.
    end function merge_dmats_triple

    function calc_ap_pref( smat, mode ) result( pref )
        real,             intent(inout) :: smat(:,:)
        character(len=*), intent(in)    :: mode
        logical, allocatable :: smask(:,:)
        real,    allocatable :: tmp(:)
        real                 :: pref, tmp_min, tmp_max
        integer              :: i, j, n
        n = size(smat,1)
        if( n /= size(smat,2) ) THROW_HARD('symmetric similarity matrix assumed')
        allocate(smask(n,n), source=.false.)
        do i = 1, n - 1
            do j = i + 1, n
                smask(i,j) = .true.
            end do
        end do
        allocate(tmp, source=pack(smat, mask=smask))
        tmp_min = minval(tmp)
        tmp_max = maxval(tmp)
        select case(trim(mode))
            case('min_minus_max')
                pref = tmp_min - tmp_max
            case('min_minus_diff')
                pref = tmp_min - (tmp_max - tmp_min)
            case('min_minus_med')
                pref = tmp_min - median_nocopy(tmp)
            case('minval')
                pref = tmp_min
            case('median')
                pref = median_nocopy(tmp)
            case('avg_max_med')
                pref = (tmp_max + median_nocopy(tmp))/2.
            case('maxval')
                pref = tmp_max
            case DEFAULT
                THROW_HARD('unsupported mode')
        end select
        deallocate(smask,tmp)
    end function calc_ap_pref

    subroutine medoid_from_smat( smat, i_medoid )!, sdev )
        real,    intent(in)  :: smat(:,:)
        integer, intent(out) :: i_medoid
        ! real,    intent(out) :: sdev
        real, allocatable :: sims(:)
        integer           :: loc(1), i, j, n
        n = size(smat,1)
        if( n /= size(smat,2) ) THROW_HARD('symmetric similarity matrix assumed')
        allocate(sims(n))
        do i=1,n
            sims(i) = 0.0
            do j=1,n
                if( i /= j )then
                    sims(i) = sims(i) + smat(i,j)
                endif
            end do
        end do
        loc      = maxloc(sims) ! loc(1) now contains the one element most similar to all others
        i_medoid = loc(1)
        ! sdev     = median(smat(i_medoid,:))
    end subroutine medoid_from_smat
    
    subroutine medoid_ranking_from_smat( smat, i_medoid, rank )
        real,                 intent(in)                 :: smat(:,:)
        integer,              intent(out)                :: i_medoid
        integer,              allocatable, intent(inout) :: rank(:)
        real,    allocatable :: sims(:)
        integer              :: i, n
        call medoid_from_smat( smat, i_medoid )
        n = size(smat,1)
        allocate(sims(n), source=smat(i_medoid,:))
        if( allocated(rank) ) deallocate(rank)
        allocate(rank(n), source=(/(i,i=1,n)/)   )
        call hpsort(sims, rank)
        call reverse(rank)
    end subroutine medoid_ranking_from_smat

    subroutine medoid_from_dmat( dmat, i_medoid ) !, ddev )
        real,    intent(in)  :: dmat(:,:)
        integer, intent(out) :: i_medoid
        ! real,    intent(out) :: ddev
        real, allocatable :: dists(:)
        integer           :: loc(1), i, j, n
        n = size(dmat,1)
        if( n /= size(dmat,2) ) THROW_HARD('symmetric distance matrix assumed; dev_from_dmat')
        allocate(dists(n))
        do i=1,n
            dists(i) = 0.0
            do j=1,n
                if( i /= j )then
                    dists(i) = dists(i) + dmat(i,j)
                endif
            end do
        end do
        loc      = minloc(dists) ! loc(1) now contains the one element most similar to all others
        i_medoid = loc(1)
        ! ddev     = median(dmat(i_medoid,:))
    end subroutine medoid_from_dmat

    ! ROBUST STATISTICS

    !>   for calculating the median
    function median_sp( arr ) result( val )
        real, intent(in)  :: arr(:)
        real              :: copy(size(arr))
        real              :: val, val1, val2
        integer           :: n, pos1, pos2
        n = size(arr)
        if( is_even(n) )then
            pos1 = n/2
            pos2 = pos1+1
        else
            pos1 = nint(real(n)/2.)
            pos2 = pos1
        endif
        copy = arr
        if( pos1 == pos2 )then
            val  = selec(pos1,n,copy)
        else
            val1 = selec(pos1,n,copy)
            val2 = selec(pos2,n,copy)
            val  = (val1+val2)/2.
        endif
    end function median_sp

    !>   the median in double precision; even n averages the two central values
    function median_dp( arr ) result( val )
        real(dp), intent(in) :: arr(:)
        real(dp) :: copy(size(arr))
        real(dp) :: val, val1, val2
        integer  :: n, pos1, pos2
        n = size(arr)
        if( is_even(n) )then
            pos1 = n/2
            pos2 = pos1+1
        else
            pos1 = nint(real(n)/2.)
            pos2 = pos1
        endif
        copy = arr
        if( pos1 == pos2 )then
            val  = selec(pos1,n,copy)
        else
            val1 = selec(pos1,n,copy)
            val2 = selec(pos2,n,copy)
            val  = (val1+val2)/2.d0
        endif
    end function median_dp

    !>   the q-th percentile (0 <= q <= 100) with linear interpolation between order statistics, as
    !!   numpy.percentile's default; arr is left unchanged
    function percentile( arr, q ) result( val )
        real(dp), intent(in)  :: arr(:)
        real(dp), intent(in)  :: q
        real(dp), allocatable :: copy(:)
        real(dp) :: val, h, frac, v1, v2
        integer  :: n, k
        n = size(arr)
        if( n == 0 ) THROW_HARD('percentile of an empty array')
        h    = real(n - 1, dp) * min(max(q, 0._dp), 100._dp) / 100._dp
        k    = int(h)
        frac = h - real(k, dp)
        allocate(copy(n), source=arr)
        v1  = selec(k + 1, n, copy)
        val = v1
        if( k + 1 < n )then
            if( frac > 0._dp )then
                v2  = selec(k + 2, n, copy)
                val = v1 + frac * (v2 - v1)
            endif
        endif
    end function percentile

    !>   for calculating the median
    function median_nocopy( arr ) result( val )
        real, intent(inout) :: arr(:)
        real    :: val, val1, val2
        integer :: n, pos1, pos2
        n = size(arr)
        if( is_even(n) )then
            pos1 = n/2
            pos2 = pos1+1
        else
            pos1 = nint(real(n)/2.)
            pos2 = pos1
        endif
        if( pos1 == pos2 )then
            val  = selec(pos1,n,arr)
        else
            val1 = selec(pos1,n,arr)
            val2 = selec(pos2,n,arr)
            val  = (val1+val2)/2.
        endif
    end function median_nocopy

    ! median absolute deviation
    ! calculated as the median of absolute deviations of the data points
    real function mad_sp( x, med )
        real, intent(in) :: x(:) ! data points
        real, intent(in) :: med  ! median of data points
        real, allocatable :: absdevs(:)
        allocate(absdevs(size(x)), source=abs(x - med))
        mad_sp = median_nocopy(absdevs)
    end function mad_sp

    ! median absolute deviation in double precision
    real(dp) function mad_dp( x, med )
        real(dp), intent(in) :: x(:) ! data points
        real(dp), intent(in) :: med  ! median of data points
        mad_dp = median_dp(abs(x - med))
    end function mad_dp

    !> Kish effective sample size (sum w)^2 / sum w^2 of non-negative weights; the denominator is floored
    !! at DTINY, so all-zero weights give 0
    pure real(dp) function kish_ess( w ) result( ess )
        real(dp), intent(in) :: w(:)
        ess = sum(w)**2 / max(sum(w**2), DTINY)
    end function kish_ess

    !> log(sum(exp(x))) without overflow, max(x) + log(sum(exp(x - max(x)))); w, when present, returns the
    !! normalized weights exp(x - logsumexp) (the softmax of x). x must hold at least one finite entry
    real(dp) function logsumexp( x, w ) result( lse )
        real(dp),           intent(in)            :: x(:)
        real(dp),           optional, intent(out) :: w(:)
        real(dp) :: xmax
        xmax = maxval(x)
        lse  = xmax + log(sum(exp(x - xmax)))
        if( present(w) ) w = exp(x - lse)
    end function logsumexp

    ! median absolute deviation, assuming underlying Gaussian distribution
    real function mad_gau( x, med )
        real, intent(in) :: x(:) ! data points
        real, intent(in) :: med  ! median of data points
        mad_gau = 1.4826 * mad(x, med)
    end function mad_gau

    function robust_sigma_thres( x, nsig ) result( t )
        real, intent(in)    :: x(:) ! data points
        real, intent(in)    :: nsig ! # sigmas, can be +/-
        real, allocatable   :: absdevs(:)
        real                :: med, mad, t
        med = median(x)
        allocate(absdevs(size(x)), source=abs(x - med))
        mad = median_nocopy(absdevs)
        t = med + nsig * mad
    end function robust_sigma_thres

    ! the Z-score calculates the number of standard deviations a data point is away from the mean
    function z_scores( x, mask ) result( zscores )
        real,              intent(in)           :: x(:) ! data points
        logical,           optional, intent(in) :: mask(:)
        real, allocatable :: zscores(:)
        logical           :: err
        allocate(zscores(size(x)), source=x)
        if( present(mask) )then
            call normalize(zscores, err, mask)
            if( err )then
                where( mask ) zscores = 1.0
            endif
        else
            call normalize(zscores, err)
            if( err ) zscores = 1.0
        endif
    end function z_scores

    ! the Z-score calculates the number of standard deviations a data point is away from the mean
    ! the robust Z-score does so in the presence of outliers
    function robust_z_scores( x ) result( z_scores )
        real, intent(in)  :: x(:) ! data points
        real, allocatable :: z_scores(:)
        real              :: med
        med = median(x)
        allocate(z_scores(size(x)), source=(x - med) / mad_gau(x, med))
    end function robust_z_scores

    subroutine robust_normalization( x )
        real, intent(inout) :: x(:) ! data points
        real :: med, dev
        med = median(x)
        dev = mad_gau(x, med)
        x   = (x - med) / dev
    end subroutine robust_normalization

    ! scaling of input data according to median & IQR
    subroutine robust_scaling( x )
        real, intent(inout) :: x(:)
        real, allocatable :: y(:)
        real              :: q25, q75, med
        integer           :: n
        n = size(x)
        if( n < 4 ) return
        y = x
        call hpsort(y)
        q25 = y(nint(0.25*real(n)))
        med = y(nint(0.50*real(n)))
        q75 = y(nint(0.75*real(n)))
        x   = (x-med) / (q75-q25)
        deallocate(y)
    end subroutine robust_scaling

    ! RANK STUFF

    subroutine conv2rank_weights( n, weights, crit, p )
        integer,                        intent(in)                           :: n
        real,                           intent(inout)                        :: weights(n)
        integer(kind=kind(ENUM_WCRIT)), intent(in)                           :: crit
        real,                           optional,                 intent(in) :: p
        real,    allocatable :: weights_tmp(:)
        integer, allocatable :: ranks(:)
        logical              :: mask(n)
        integer              :: n_nonzero, i, cnt
        mask = weights > TINY
        n_nonzero = count(mask)
        if( n_nonzero == 1 )then
            where( mask )
                weights = 1.
            elsewhere
                weights = 0.
            endwhere
            return
        else if( n_nonzero < 1 )then
            weights = 0.
            return
        endif
        ! produce ranking
        allocate(ranks(n_nonzero),weights_tmp(n_nonzero))
        cnt = 0
        do i = 1,n
            if( mask(i) )then
                cnt              = cnt + 1
                ranks(cnt)       = i
                weights_tmp(cnt) = weights(i)
            endif
        enddo
        call hpsort(weights_tmp, ranks) ! largest last
        call reverse(ranks)             ! largest first
        call reverse(weights_tmp)
        ! calculate weights from ranks
        select case(crit)
            case(RANK_SUM_CRIT)
                call rank_sum_weights(n_nonzero, weights_tmp)
            case(RANK_CEN_CRIT)
                call rank_centroid_weights(n_nonzero, weights_tmp)
            case(RANK_EXP_CRIT)
                if( present(p) )then
                    call rank_exponent_weights(n_nonzero, p, weights_tmp)
                else
                    THROW_HARD('need exponent (p) for rank exponent weight calculation; conv2rank_weights')
                endif
            case(RANK_INV_CRIT)
                call rank_inverse_weights(n_nonzero, weights_tmp)
            case(UNIFORM_CRIT)
                weights_tmp = 1.0
            case DEFAULT
                THROW_HARD('unsupported rank ordering criteria weighting method; conv2rank_weights')
        end select
        weights = 0.
        do i=1,n_nonzero
            weights(ranks(i)) = weights_tmp(i)
        enddo
        ! re-normalize
        weights = weights / sum(weights_tmp)
        deallocate(weights_tmp, ranks)
    end subroutine conv2rank_weights

    subroutine rank_sum_weights( n, weights )
        integer, intent(in)  :: n
        real,    intent(out) :: weights(n)
        real    :: denom, rn, rn_plus_1
        integer :: irank
        rn        = real(n)
        rn_plus_1 = rn + 1.0
        denom     = rn * rn_plus_1
        do irank=1,n
            weights(irank) = (2.0 * (rn_plus_1 - real(irank))) / denom
        end do
    end subroutine rank_sum_weights

    ! ROC weights
    subroutine rank_centroid_weights( n, weights )
        integer, intent(in)  :: n
        real,    intent(out) :: weights(n)
        real    :: inv_ranks(n), rn
        integer :: irank
        rn = real(n)
        do irank=1,n
            inv_ranks(irank) = 1.0 / real(irank)
        end do
        do irank=1,n
            weights(irank) = (1.0 / rn) * sum(inv_ranks(irank:))
        end do
    end subroutine rank_centroid_weights

    subroutine rank_exponent_weights( n, p, weights )
        integer, intent(in)  :: n
        real,    intent(in)  :: p
        real,    intent(out) :: weights(n)
        real    :: rn
        integer :: irank
        rn = real(n)
        do irank=1,n
            weights(irank) = (rn - real(irank) + 1.0)**p
        end do
        weights = weights / sum(weights)
    end subroutine rank_exponent_weights

    subroutine rank_inverse_weights( n, weights )
        integer, intent(in)  :: n
        real,    intent(out) :: weights(n)
        integer :: irank
        do irank=1,n
            weights(irank) = 1.0 / real(irank)
        end do
        weights = weights / sum(weights)
    end subroutine rank_inverse_weights

end module simple_stat
