!@descr: flex_pca shared helpers: unimodality test, dilation template, covariance budgets
module simple_flex_pca_util
use simple_core_module_api, only: dp, dtiny, hpsort, logfhandle, oris, simple_exception
use simple_defs_flex,       only: FLEX_ACCUM_BYTE_BUDGET
use simple_image,           only: image
use simple_oris,            only: oris
implicit none
private
#include "simple_local_flags.inc"

public :: two_gauss_unimodal, dilation_template
public :: cov_signal_rank, cov_stage_subsample, cov_accum_bytes, cov_dim_budget

real(dp), parameter :: COV_SIGNAL_FACTOR = 4.0d0

contains

    !> Unimodality of the 1-D two-component equal-variance mixture p1*N(0,1) + p2*N(d,1).
    !! With a tied covariance the density along the line between two component means IS this
    !! mixture, so the test is exact, and it is parameter-free: adjacent tiles of one continuum
    !! overlap into a single mode, a discrete island keeps a dip between the modes.
    logical function two_gauss_unimodal( d, p1, p2 )
        real(dp), intent(in) :: d, p1, p2
        real(dp) :: g(0:200), t
        integer  :: j, j1, j2
        if( d <= 2.d0 )then
            ! equal-variance pair is unimodal for ANY mixing weights at separation <= 2 sigma
            two_gauss_unimodal = .true.
            return
        endif
        do j = 0, 200
            t    = d*real(j,dp)/200.d0
            g(j) = p1*exp(-0.5d0*t*t) + p2*exp(-0.5d0*(t - d)*(t - d))
        end do
        j1 = maxloc(g(0:100),   dim=1) - 1
        j2 = maxloc(g(100:200), dim=1) + 99
        if( j2 <= j1 + 1 )then
            two_gauss_unimodal = .true.
            return
        endif
        two_gauss_unimodal = minval(g(j1:j2)) >= (1.d0 - 1.d-9)*min(g(j1), g(j2))
    end function two_gauss_unimodal

    !> Replace a real-space volume by its dilation mode (x - c) . grad rho on the box: the direction
    !! a uniform magnification/defocus scatter ('breathing') moves the density along. Central
    !! differences; the outermost layer is zeroed.
    subroutine dilation_template( img, box )
        class(image), intent(inout) :: img
        integer,      intent(in)    :: box
        real, pointer     :: r(:,:,:)
        real, allocatable :: d(:,:,:)
        real    :: c, gx, gy, gz
        integer :: i, j, k
        call img%get_rmat_ptr(r)
        allocate(d(box,box,box), source=0.)
        c = real(box/2 + 1)
        do k = 2, box - 1
            do j = 2, box - 1
                do i = 2, box - 1
                    gx = 0.5*(r(i+1,j,k) - r(i-1,j,k))
                    gy = 0.5*(r(i,j+1,k) - r(i,j-1,k))
                    gz = 0.5*(r(i,j,k+1) - r(i,j,k-1))
                    d(i,j,k) = (real(i)-c)*gx + (real(j)-c)*gy + (real(k)-c)*gz
                end do
            end do
        end do
        r = 0.
        r(1:box,1:box,1:box) = d
        deallocate(d)
    end subroutine dilation_template

    ! Rank at which the Gram spectrum enters its noise bulk. Noise level = median of the lower half,
    ! so the leading signal directions cannot inflate it. Scale-free.
    pure integer function cov_signal_rank( eval, n ) result( d )
        integer,  intent(in) :: n
        real(dp), intent(in) :: eval(n) !< DESCENDING eigenvalues
        real(dp) :: noise
        integer  :: lo, m
        d = 1
        if( n < 4 ) return
        lo    = n/2 + 1
        m     = n - lo + 1
        noise = eval(lo + m/2)
        if( noise <= DTINY )then
            d = n
            return
        endif
        d = 0
        do while( d < n )
            if( eval(d+1) <= COV_SIGNAL_FACTOR*noise ) exit
            d = d + 1
        end do
        d = max(1, min(n, d))
    end function cov_signal_rank

    ! Halfset-safe capped subsample, shared by the column-subspace initialiser and the probe EM.
    ! `eo` alternates strictly by particle index, so a plain stride of 2 selects one halfset entirely
    ! and the even/odd FSC that regularises every M-step is then computed against nothing; stride
    ! WITHIN each halfset instead. `maxtot` is a total across processes, so only a WORKER passes
    ! nparts -- the master holds every particle and dividing there inflates the stride by nparts.
    subroutine cov_stage_subsample( proj_field, pinds, nptcls, nparts, maxtot, label, spinds, nsel )
        class(oris),          intent(in)  :: proj_field
        integer,              intent(in)  :: pinds(:), nptcls, nparts, maxtot
        character(len=*),     intent(in)  :: label
        integer, allocatable, intent(out) :: spinds(:)
        integer,              intent(out) :: nsel
        integer :: nmax_tot, nmax_part, ihalf, i, nkept, n_half, ntgt
        nmax_tot = maxtot
        ! cap off (the default): hand back every particle, in project order
        if( nmax_tot < 1 )then
            allocate(spinds(nptcls), source=pinds(:nptcls))
            nsel = nptcls
            call hpsort(spinds)
            return
        endif
        nmax_part = max(1, nmax_tot / max(1, nparts))
        allocate(spinds(nptcls))
        nsel = 0
        do ihalf = 0, 1
            n_half = 0
            do i = 1, nptcls
                if( proj_field%get_eo(pinds(i)) == ihalf ) n_half = n_half + 1
            end do
            if( n_half < 1 ) cycle
            ! split the per-part budget evenly between halfsets, never starving one
            ntgt  = min(n_half, max(1, (nmax_part + 1 - ihalf)/2))
            nkept = 0
            do i = 1, nptcls
                if( proj_field%get_eo(pinds(i)) /= ihalf ) cycle
                ! real(dp) rather than integer products: nkept*ntgt overflows int32 at these sizes
                if( int(real(nkept+1,dp)*real(ntgt,dp)/real(n_half,dp)) > &
                    &int(real(nkept,  dp)*real(ntgt,dp)/real(n_half,dp)) )then
                    nsel = nsel + 1
                    spinds(nsel) = pinds(i)
                endif
                nkept = nkept + 1
            end do
        end do
        if( nsel < 2 ) THROW_HARD('stage subsample left too few particles; raise the '//trim(label)//' particle cap')
        call hpsort(spinds(:nsel)) ! restore project order so batched image reads stay sequential
        if( nsel < nptcls )then
            write(logfhandle,'(A,A,A,I0,A,I0,A)') '>>> FLEX_PCA ',trim(label),' subsample: using ', &
                &nsel,' of ',nptcls,' particles'
            call flush(logfhandle)
        endif
    end subroutine cov_stage_subsample

    !>  Bytes of the packed [d(d+1)/2]^2 array model that cov_dim_budget sizes d against.
    pure real(dp) function cov_accum_bytes( d ) result( nbytes )
        integer, intent(in) :: d
        real(dp) :: n
        n = real(d,dp)*real(d+1,dp)/2.d0 ! Mspk(npk,npk), npk = d(d+1)/2
        nbytes = 8.d0*n*n
    end function cov_accum_bytes

    !> Largest d with cov_accum_bytes(d) <= FLEX_ACCUM_BYTE_BUDGET.
    pure integer function cov_dim_budget() result( d )
        ! d(d+1)/2 = sqrt(BUDGET/8)  =>  d = (-1 + sqrt(1 + 8*sqrt(BUDGET/8)))/2
        d = max(1, int((-1.d0 + sqrt(1.d0 + 8.d0*sqrt(FLEX_ACCUM_BYTE_BUDGET/8.d0)))/2.d0))
    end function cov_dim_budget

end module simple_flex_pca_util
