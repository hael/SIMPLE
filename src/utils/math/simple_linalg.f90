!@descr: SIMPLE linear algebra helpers with BLAS/LAPACK-backed kernels.
module simple_linalg
use simple_defs
use simple_is_check_assert
implicit none
private

public :: arg, eigsrt, eigh, euclid, fit_lsq_plane, fit_straight_line
public :: hyp, jacobi, matinv, myacos, norm_2
public :: plane_from_points, projz, pythag, rad2deg, deg2rad
public :: svbksb, svdcmp, svdfit, svd_multifit
public :: qr_solve
public :: solve_real_spd_complex
public :: cholesky, chol_forward, chol_backward, spd_inverse, spd_logdet, spd_solve_rel
public :: trace, vabs, vector_angle_norm, vox2ang, ang2vox
public :: gemm_tn, cgemm, sgemm, cdotc_sub, SGEMM_ONE_THREAD_MNK

! the bundled OpenBLAS computes a real product of m*n*k below this on the calling thread wherever it is called;
! past it a call outside an active OpenMP team may be threaded (from 125000 on its Neoverse V2 kernels, past 262144
! on the others), and a threaded product can differ from the calling thread's in the last bits
integer, parameter :: SGEMM_ONE_THREAD_MNK = 124999

interface eigsrt
    module procedure eigsrt_sp, eigsrt_dp
end interface eigsrt

interface eigh
    module procedure eigh_sp
end interface eigh

interface euclid
    module procedure euclid_sp_1d, euclid_sp_2d, euclid_dp
end interface euclid

interface hyp
    module procedure hyp_real_xy, hyp_real_xyz, hyp_int_xy, hyp_int_xyz
end interface hyp

interface jacobi
    module procedure jacobi_sp, jacobi_dp
end interface jacobi

interface matinv
    module procedure matinv_sp, matinv_dp
end interface matinv

interface myacos
    module procedure myacos_sp, myacos_dp
end interface myacos

interface norm_2
    module procedure norm_2_sp, norm_2_dp
end interface norm_2

interface pythag
    module procedure pythag_sp, pythag_dp
end interface pythag

interface rad2deg
    module procedure rad2deg_sp, rad2deg_dp
end interface rad2deg

interface deg2rad
    module procedure deg2rad_sp, deg2rad_dp
end interface deg2rad

interface svbksb
    module procedure svbksb_sp, svbksb_dp
end interface svbksb

interface svdcmp
    module procedure svdcmp_sp, svdcmp_dp
end interface svdcmp

interface svdfit
    module procedure svdfit_sp, svdfit_dp
end interface svdfit

interface svd_multifit
    module procedure svd_multifit_sp, svd_multifit_dp
end interface svd_multifit

interface vabs
    module procedure vabs_sp, vabs_dp
end interface vabs

interface
    subroutine sgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
        character(len=1), intent(in)    :: transa, transb
        integer(kind=4),  intent(in)    :: m, n, k, lda, ldb, ldc
        real(kind=4),     intent(in)    :: alpha, beta
        real(kind=4),     intent(in)    :: a(lda,*), b(ldb,*)
        real(kind=4),     intent(inout) :: c(ldc,*)
    end subroutine sgemm

    ! the build's BLAS stays on the calling thread inside an OpenMP team (SIMPLE_BLAS_TEAM_SAFE)
    subroutine cgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
        character(len=1), intent(in)    :: transa, transb
        integer(kind=4),  intent(in)    :: m, n, k, lda, ldb, ldc
        complex(kind=4),  intent(in)    :: alpha, beta
        complex(kind=4),  intent(in)    :: a(lda,*), b(ldb,*)
        complex(kind=4),  intent(inout) :: c(ldc,*)
    end subroutine cgemm

    ! sum_i conj(x_i) y_i by the BLAS's C entry: a subroutine, so no complex function result crosses the call
    subroutine cdotc_sub(n, x, incx, y, incy, dotc) bind(C, name='cblas_cdotc_sub')
        use, intrinsic :: iso_c_binding, only: c_int, c_float_complex
        integer(c_int), value :: n, incx, incy
        complex(c_float_complex), intent(in)  :: x(*), y(*)
        complex(c_float_complex), intent(out) :: dotc
    end subroutine cdotc_sub

    function dnrm2(n, x, incx) result(res)
        integer(kind=4), intent(in) :: n, incx
        real(kind=8),    intent(in) :: x(*)
        real(kind=8) :: res
    end function dnrm2

    subroutine dgelsy(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, info)
        integer(kind=4), intent(in)    :: m, n, nrhs, lda, ldb, lwork
        integer(kind=4), intent(inout) :: jpvt(*)
        integer(kind=4), intent(out)   :: rank, info
        real(kind=8),    intent(inout) :: a(lda,*), b(ldb,*), work(*)
        real(kind=8),    intent(in)    :: rcond
    end subroutine dgelsy

    subroutine sgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info)
        character(len=1), intent(in)    :: jobu, jobvt
        integer(kind=4),  intent(in)    :: m, n, lda, ldu, ldvt, lwork
        integer(kind=4),  intent(out)   :: info
        real(kind=4),     intent(inout) :: a(lda,*), work(*)
        real(kind=4),     intent(out)   :: s(*), u(ldu,*), vt(ldvt,*)
    end subroutine sgesvd

    subroutine dgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info)
        character(len=1), intent(in)    :: jobu, jobvt
        integer(kind=4),  intent(in)    :: m, n, lda, ldu, ldvt, lwork
        integer(kind=4),  intent(out)   :: info
        real(kind=8),     intent(inout) :: a(lda,*), work(*)
        real(kind=8),     intent(out)   :: s(*), u(ldu,*), vt(ldvt,*)
    end subroutine dgesvd

    subroutine sgetrf(m, n, a, lda, ipiv, info)
        integer(kind=4), intent(in)    :: m, n, lda
        integer(kind=4), intent(out)   :: ipiv(*), info
        real(kind=4),    intent(inout) :: a(lda,*)
    end subroutine sgetrf

    subroutine dgetrf(m, n, a, lda, ipiv, info)
        integer(kind=4), intent(in)    :: m, n, lda
        integer(kind=4), intent(out)   :: ipiv(*), info
        real(kind=8),    intent(inout) :: a(lda,*)
    end subroutine dgetrf

    subroutine sgetri(n, a, lda, ipiv, work, lwork, info)
        integer(kind=4), intent(in)    :: n, lda, lwork
        integer(kind=4), intent(in)    :: ipiv(*)
        integer(kind=4), intent(out)   :: info
        real(kind=4),    intent(inout) :: a(lda,*), work(*)
    end subroutine sgetri

    subroutine dgetri(n, a, lda, ipiv, work, lwork, info)
        integer(kind=4), intent(in)    :: n, lda, lwork
        integer(kind=4), intent(in)    :: ipiv(*)
        integer(kind=4), intent(out)   :: info
        real(kind=8),    intent(inout) :: a(lda,*), work(*)
    end subroutine dgetri

    subroutine ssyev(jobz, uplo, n, a, lda, w, work, lwork, info)
        character(len=1), intent(in)    :: jobz, uplo
        integer(kind=4),  intent(in)    :: n, lda, lwork
        integer(kind=4),  intent(out)   :: info
        real(kind=4),     intent(inout) :: a(lda,*), work(*)
        real(kind=4),     intent(out)   :: w(*)
    end subroutine ssyev

    subroutine dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
        character(len=1), intent(in)    :: jobz, uplo
        integer(kind=4),  intent(in)    :: n, lda, lwork
        integer(kind=4),  intent(out)   :: info
        real(kind=8),     intent(inout) :: a(lda,*), work(*)
        real(kind=8),     intent(out)   :: w(*)
    end subroutine dsyev

    subroutine ssyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, &
        m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info)
        character(len=1), intent(in)    :: jobz, range, uplo
        integer(kind=4),  intent(in)    :: n, il, iu, ldz, lda, lwork, liwork
        integer(kind=4),  intent(out)   :: m, isuppz(*), iwork(*), info
        real(kind=4),     intent(in)    :: abstol, vl, vu
        real(kind=4),     intent(inout) :: a(lda,*)
        real(kind=4),     intent(out)   :: work(*), z(ldz,*), w(*)
    end subroutine ssyevr
end interface

contains

    subroutine gemm_tn(a, b, c)
        real(kind=4), contiguous, intent(in)  :: a(:,:), b(:,:)
        real(kind=4), contiguous, intent(out) :: c(:,:)
        integer(kind=4) :: m, n, k
        if( size(a,1) /= size(b,1) ) error stop 'gemm_tn: inner dimensions differ'
        if( size(c,1) /= size(a,2) .or. size(c,2) /= size(b,2) ) error stop 'gemm_tn: output dimensions differ'
        m = int(size(a,2), kind=4)
        n = int(size(b,2), kind=4)
        k = int(size(a,1), kind=4)
        call sgemm('T', 'N', m, n, k, 1.0, a, k, b, k, 0.0, c, m)
    end subroutine gemm_tn

    pure function arg(vec) result(length)
        real(kind=4), intent(in) :: vec(:)
        real(kind=4) :: length
        length = sqrt(sum(vec * vec))
    end function arg

    subroutine eigsrt_sp(d, v, n, np)
        integer,      intent(in)    :: n, np
        real(kind=4), intent(inout) :: d(np), v(np,np)
        integer      :: i, j, k
        real(kind=4) :: p
        do i = 1, n - 1
            k = i
            p = d(i)
            do j = i + 1, n
                if(d(j) > p)then
                    k = j
                    p = d(j)
                endif
            enddo
            if(k /= i)then
                d(k) = d(i)
                d(i) = p
                do j = 1, n
                    p = v(j,i)
                    v(j,i) = v(j,k)
                    v(j,k) = p
                enddo
            endif
        enddo
    end subroutine eigsrt_sp

    subroutine eigsrt_dp(d, v, n, np)
        integer,      intent(in)    :: n, np
        real(kind=8), intent(inout) :: d(np), v(np,np)
        integer      :: i, j, k
        real(kind=8) :: p
        do i = 1, n - 1
            k = i
            p = d(i)
            do j = i + 1, n
                if(d(j) > p)then
                    k = j
                    p = d(j)
                endif
            enddo
            if(k /= i)then
                d(k) = d(i)
                d(i) = p
                do j = 1, n
                    p = v(j,i)
                    v(j,i) = v(j,k)
                    v(j,k) = p
                enddo
            endif
        enddo
    end subroutine eigsrt_dp

    subroutine fit_lsq_plane(n, xyz, a, b, c, err)
        integer,      intent(in)  :: n
        real(kind=4), intent(in)  :: xyz(n,3)
        real(kind=4), intent(out) :: a, b, c
        logical,      intent(out) :: err
        real(kind=8) :: sx, sy, sz, sxx, syy, sxy, sxz, syz, denom, rn
        err = .false.
        a = 0.0
        b = 0.0
        c = 0.0
        rn = real(n, dp)
        sx = sum(real(xyz(:,1), dp))
        sy = sum(real(xyz(:,2), dp))
        sz = sum(real(xyz(:,3), dp))
        sxx = sum(real(xyz(:,1), dp)**2)
        syy = sum(real(xyz(:,2), dp)**2)
        sxy = sum(real(xyz(:,1), dp) * real(xyz(:,2), dp))
        sxz = sum(real(xyz(:,1), dp) * real(xyz(:,3), dp))
        syz = sum(real(xyz(:,2), dp) * real(xyz(:,3), dp))
        denom = sx*sx*syy - 2.d0*sxy*sx*sy + sxx*sy*sy + rn*(sxy*sxy - sxx*syy)
        if(abs(denom) < 1.d-10)then
            err = .true.
            return
        endif
        a = real((sy*sy*sxz - syy*rn*sxz + sxy*rn*syz + sx*syy*sz - sy*(sx*syz + sxy*sz)) / denom, sp)
        b = real((sxy*rn*sxz + sx*sx*syz - sxx*rn*syz + sxx*sy*sz - sx*(sy*sxz + sxy*sz)) / denom, sp)
        c = real((sx*syy*sxz - sxy*sy*sxz - sxy*sx*syz + sxx*sy*syz + sz*(sxy*sxy - sxx*syy)) / denom, sp)
    end subroutine fit_lsq_plane

    subroutine fit_straight_line(n, datavec, slope, intercept, corr)
        integer,      intent(in)  :: n
        real(kind=4), intent(in)  :: datavec(n,2)
        real(kind=4), intent(out) :: slope, intercept, corr
        real(kind=8) :: ave_x, ave_y, ss_xx, ss_yy, ss_xy, x, y, dn
        integer      :: i
        ave_x = 0.d0
        ave_y = 0.d0
        ss_xx = 0.d0
        ss_yy = 0.d0
        ss_xy = 0.d0
        do i = 1, n
            x = datavec(i,1)
            y = datavec(i,2)
            ave_x = ave_x + x
            ave_y = ave_y + y
            ss_xx = ss_xx + x*x
            ss_yy = ss_yy + y*y
            ss_xy = ss_xy + x*y
        enddo
        dn = dble(n)
        ave_x = ave_x / dn
        ave_y = ave_y / dn
        ss_xx = ss_xx - dn*ave_x*ave_x
        ss_yy = ss_yy - dn*ave_y*ave_y
        ss_xy = ss_xy - dn*ave_x*ave_y
        slope = real(ss_xy / ss_xx, sp)
        intercept = real(ave_y - slope*ave_x, sp)
        corr = real((ss_xy*ss_xy) / (ss_xx*ss_yy), sp)
    end subroutine fit_straight_line

    subroutine jacobi_sp(a, n, np, d, v, nrot)
        integer,      intent(in)    :: n, np
        real(kind=4), intent(inout) :: a(np,np), v(np,np), d(np)
        integer,      intent(inout) :: nrot
        real(kind=4), allocatable :: work(:), amat(:,:)
        integer      :: info, lwork
        real(kind=4) :: work_query(1)
        allocate(amat(n,n))
        amat = a(1:n,1:n)
        lwork = -1
        call ssyev('V', 'U', n, amat, n, d, work_query, lwork, info)
        if(info /= 0) call lapack_stop('JACOBI workspace query', 'SSYEV', info)
        lwork = max(1, int(work_query(1)))
        allocate(work(lwork))
        call ssyev('V', 'U', n, amat, n, d, work, lwork, info)
        if(info /= 0) call lapack_stop('JACOBI', 'SSYEV', info)
        v = 0.0_sp
        v(1:n,1:n) = amat
        if(np > n) d(n+1:np) = 0.0_sp
        nrot = 0
    end subroutine jacobi_sp

    subroutine jacobi_dp(a, n, np, d, v, nrot)
        integer,      intent(in)    :: n, np
        real(kind=8), intent(inout) :: a(np,np), v(np,np), d(np)
        integer,      intent(inout) :: nrot
        real(kind=8), allocatable :: work(:), amat(:,:)
        integer      :: info, lwork
        real(kind=8) :: work_query(1)
        allocate(amat(n,n))
        amat = a(1:n,1:n)
        lwork = -1
        call dsyev('V', 'U', n, amat, n, d, work_query, lwork, info)
        if(info /= 0) call lapack_stop('JACOBI workspace query', 'DSYEV', info)
        lwork = max(1, int(work_query(1)))
        allocate(work(lwork))
        call dsyev('V', 'U', n, amat, n, d, work, lwork, info)
        if(info /= 0) call lapack_stop('JACOBI', 'DSYEV', info)
        v = 0.0_dp
        v(1:n,1:n) = amat
        if(np > n) d(n+1:np) = 0.0_dp
        nrot = 0
    end subroutine jacobi_dp

    subroutine matinv_sp(matrix, inverse, n, errflg)
        integer,      intent(in)  :: n
        real(kind=4), intent(in)  :: matrix(n,n)
        real(kind=4), intent(out) :: inverse(n,n)
        integer,      intent(out) :: errflg
        integer,      allocatable :: ipiv(:)
        real(kind=4), allocatable :: work(:)
        integer      :: info, lwork
        real(kind=4) :: work_query(1)
        errflg = 0
        inverse = matrix
        allocate(ipiv(n))
        call sgetrf(n, n, inverse, n, ipiv, info)
        if(info /= 0)then
            errflg = 1
            return
        endif
        lwork = -1
        call sgetri(n, inverse, n, ipiv, work_query, lwork, info)
        if(info /= 0)then
            errflg = 1
            return
        endif
        lwork = max(1, int(work_query(1)))
        allocate(work(lwork))
        call sgetri(n, inverse, n, ipiv, work, lwork, info)
        if(info /= 0) errflg = 1
    end subroutine matinv_sp

    subroutine matinv_dp(matrix, inverse, n, errflg)
        integer,      intent(in)  :: n
        real(kind=8), intent(in)  :: matrix(n,n)
        real(kind=8), intent(out) :: inverse(n,n)
        integer,      intent(out) :: errflg
        integer,      allocatable :: ipiv(:)
        real(kind=8), allocatable :: work(:)
        integer      :: info, lwork
        real(kind=8) :: work_query(1)
        errflg = 0
        inverse = matrix
        allocate(ipiv(n))
        call dgetrf(n, n, inverse, n, ipiv, info)
        if(info /= 0)then
            errflg = 1
            return
        endif
        lwork = -1
        call dgetri(n, inverse, n, ipiv, work_query, lwork, info)
        if(info /= 0)then
            errflg = 1
            return
        endif
        lwork = max(1, int(work_query(1)))
        allocate(work(lwork))
        call dgetri(n, inverse, n, ipiv, work, lwork, info)
        if(info /= 0) errflg = 1
    end subroutine matinv_dp

    ! Not snrm2: Apple's Accelerate BLAS returns single-precision function results
    ! (snrm2, sdot, sasum) in the f2c/g77 convention, as a double, so a gfortran
    ! caller expecting a float reads 0. Double-precision accumulation is portable.
    function norm_2_sp(v) result(r)
        real(kind=4), intent(in) :: v(:)
        real(kind=4) :: r
        r = real(sqrt(sum(real(v, kind=8)**2)), kind=4)
    end function norm_2_sp

    function norm_2_dp(v) result(r)
        real(kind=8), intent(in) :: v(:)
        real(kind=8) :: r
        r = dnrm2(size(v), v, 1)
    end function norm_2_dp

    function plane_from_points(points) result(sol)
        real(kind=4), intent(inout) :: points(:,:)
        real(kind=4) :: sol(3)
        real(kind=4) :: m(size(points, dim=2),3), b(size(points, dim=2))
        real(kind=4) :: prod(3,3), prod_inv(3,3), prod1(3,size(points, dim=2))
        integer      :: errflg, p, npts
        sol = 0.0_sp
        if(size(points, dim=1) /= 3)then
            write(logfhandle,*) 'Need to input points in 3D!; plane_from_points'
            return
        endif
        if(size(points, dim=2) < 3)then
            write(logfhandle,*) 'Not enough input points for fitting!; plane_from_points'
            return
        endif
        npts = size(points, dim=2)
        do p = 1, npts
            m(p,1) = points(1,p)
            m(p,2) = points(2,p)
            m(p,3) = 1.0_sp
            b(p) = points(3,p)
        enddo
        prod = matmul(transpose(m), m)
        call matinv(prod, prod_inv, 3, errflg)
        if(errflg /= 0)then
            write(logfhandle,*) 'Couldn t find inverse matrix! ;plane_from_points'
            stop
        endif
        prod1 = matmul(prod_inv, transpose(m))
        sol = matmul(prod1, b)
    end function plane_from_points

    subroutine projz(vec3, vec2)
        real(kind=4), intent(in)  :: vec3(3)
        real(kind=4), intent(out) :: vec2(2)
        vec2(1) = vec3(1)
        vec2(2) = vec3(2)
    end subroutine projz

    subroutine svbksb_sp(u, w, v, b, x)
        real(kind=4), intent(in)  :: u(:,:), v(:,:), w(:), b(:)
        real(kind=4), intent(out) :: x(:)
        real(kind=4) :: tmp(size(x))
        integer      :: j
        tmp = 0.0_sp
        do j = 1, size(x)
            if(w(j) /= 0.0_sp) tmp(j) = dot_product(u(:,j), b) / w(j)
        enddo
        x = matmul(v, tmp)
    end subroutine svbksb_sp

    subroutine svbksb_dp(u, w, v, b, x)
        real(kind=8), intent(in)  :: u(:,:), v(:,:), w(:), b(:)
        real(kind=8), intent(out) :: x(:)
        real(kind=8) :: tmp(size(x))
        integer      :: j
        tmp = 0.0_dp
        do j = 1, size(x)
            if(w(j) /= 0.0_dp) tmp(j) = dot_product(u(:,j), b) / w(j)
        enddo
        x = matmul(v, tmp)
    end subroutine svbksb_dp

    subroutine svdcmp_sp(a, w, v)
        real(kind=4), intent(inout) :: a(:,:)
        real(kind=4), intent(out)   :: w(:), v(:,:)
        real(kind=4), allocatable :: acopy(:,:), u(:,:), vt(:,:), work(:)
        integer      :: m, n, minmn, info, lwork
        real(kind=4) :: work_query(1)
        m = size(a, 1)
        n = size(a, 2)
        minmn = min(m, n)
        allocate(acopy(m,n), u(m,minmn), vt(n,n))
        acopy = a
        lwork = -1
        call sgesvd('S', 'A', m, n, acopy, m, w, u, m, vt, n, work_query, lwork, info)
        if(info /= 0) call lapack_stop('SVDCMP workspace query', 'SGESVD', info)
        lwork = max(1, int(work_query(1)))
        allocate(work(lwork))
        acopy = a
        call sgesvd('S', 'A', m, n, acopy, m, w, u, m, vt, n, work, lwork, info)
        if(info /= 0) call lapack_stop('SVDCMP', 'SGESVD', info)
        a = 0.0_sp
        a(:,1:minmn) = u(:,1:minmn)
        v = transpose(vt)
        if(size(w) > minmn) w(minmn+1:) = 0.0_sp
    end subroutine svdcmp_sp

    subroutine svdcmp_dp(a, w, v)
        real(kind=8), intent(inout) :: a(:,:)
        real(kind=8), intent(out)   :: w(:), v(:,:)
        real(kind=8), allocatable :: acopy(:,:), u(:,:), vt(:,:), work(:)
        integer      :: m, n, minmn, info, lwork
        real(kind=8) :: work_query(1)
        m = size(a, 1)
        n = size(a, 2)
        minmn = min(m, n)
        allocate(acopy(m,n), u(m,minmn), vt(n,n))
        acopy = a
        lwork = -1
        call dgesvd('S', 'A', m, n, acopy, m, w, u, m, vt, n, work_query, lwork, info)
        if(info /= 0) call lapack_stop('SVDCMP workspace query', 'DGESVD', info)
        lwork = max(1, int(work_query(1)))
        allocate(work(lwork))
        acopy = a
        call dgesvd('S', 'A', m, n, acopy, m, w, u, m, vt, n, work, lwork, info)
        if(info /= 0) call lapack_stop('SVDCMP', 'DGESVD', info)
        a = 0.0_dp
        a(:,1:minmn) = u(:,1:minmn)
        v = transpose(vt)
        if(size(w) > minmn) w(minmn+1:) = 0.0_dp
    end subroutine svdcmp_dp

    subroutine svdfit_sp(x, y, sig, a, v, w, chisq, funcs)
        real(kind=4), intent(in)  :: x(:), y(:), sig(:)
        real(kind=4), intent(out) :: a(:), v(:,:), w(:), chisq
        interface
            function funcs(x, n)
                real(kind=4), intent(in) :: x
                integer,      intent(in) :: n
                real(kind=4) :: funcs(n)
            end function funcs
        end interface
        real(kind=4), parameter :: tol = 1.0e-5_sp
        integer      :: i, ma, n
        real(kind=4) :: b(size(x)), sigi(size(x)), u(size(x),size(a)), usav(size(x),size(a))
        n = assert_eq(size(x), size(y), size(sig), 'svdfit_sp: n')
        ma = assert_eq(size(a), size(v,1), size(v,2), size(w), 'svdfit_sp: ma')
        sigi = 1.0_sp / sig
        b = y * sigi
        do i = 1, n
            usav(i,:) = funcs(x(i), ma)
        enddo
        u = usav * spread(sigi, dim=2, ncopies=ma)
        usav = u
        call svdcmp(u, w, v)
        where(w < tol * maxval(w)) w = 0.0_sp
        call svbksb(u, w, v, b, a)
        chisq = vabs(matmul(usav, a) - b)**2
    end subroutine svdfit_sp

    subroutine svdfit_dp(x, y, sig, a, v, w, chisq, funcs)
        real(kind=8), intent(in)  :: x(:), y(:), sig(:)
        real(kind=8), intent(out) :: a(:), v(:,:), w(:), chisq
        interface
            function funcs(x, n)
                real(kind=8), intent(in) :: x
                integer,      intent(in) :: n
                real(kind=8) :: funcs(n)
            end function funcs
        end interface
        real(kind=8), parameter :: tol = 1.0e-14_dp
        integer      :: i, ma, n
        real(kind=8) :: b(size(x)), sigi(size(x)), u(size(x),size(a)), usav(size(x),size(a))
        n = assert_eq(size(x), size(y), size(sig), 'svdfit_dp: n')
        ma = assert_eq(size(a), size(v,1), size(v,2), size(w), 'svdfit_dp: ma')
        sigi = 1.0_dp / sig
        b = y * sigi
        do i = 1, n
            usav(i,:) = funcs(x(i), ma)
        enddo
        u = usav * spread(sigi, dim=2, ncopies=ma)
        usav = u
        call svdcmp(u, w, v)
        where(w < tol * maxval(w)) w = 0.0_dp
        call svbksb(u, w, v, b, a)
        chisq = vabs(matmul(usav, a) - b)**2
    end subroutine svdfit_dp

    subroutine svd_multifit_sp(x, y, sig, a, v, w, chisq, funcs)
        real(kind=4), intent(in)  :: x(:,:), y(:), sig(:)
        real(kind=4), intent(out) :: a(:), v(:,:), w(:), chisq
        interface
            function funcs(x, n)
                real(kind=4), intent(in) :: x(:)
                integer,      intent(in) :: n
                real(kind=4) :: funcs(n)
            end function funcs
        end interface
        real(kind=4), parameter :: tol = 1.0e-5_sp
        integer      :: i, ma, n
        real(kind=4) :: b(size(sig)), sigi(size(sig)), u(size(x,dim=2),size(a))
        real(kind=4) :: usav(size(x,dim=2),size(a))
        n = assert_eq(size(x, dim=2), size(y), size(sig), 'svd_multifit_sp: n')
        ma = assert_eq(size(a), size(v,1), size(v,2), size(w), 'svd_multifit_sp: ma')
        sigi = 1.0_sp / sig
        b = y * sigi
        do i = 1, n
            usav(i,:) = funcs(x(:,i), ma)
        enddo
        u = usav * spread(sigi, dim=2, ncopies=ma)
        usav = u
        call svdcmp(u, w, v)
        where(w < tol * maxval(w)) w = 0.0_sp
        call svbksb(u, w, v, b, a)
        chisq = vabs(matmul(usav, a) - b)**2
    end subroutine svd_multifit_sp

    subroutine svd_multifit_dp(x, y, sig, a, v, w, chisq, funcs)
        real(kind=8), intent(in)  :: x(:,:), y(:), sig(:)
        real(kind=8), intent(out) :: a(:), v(:,:), w(:), chisq
        interface
            function funcs(x, n)
                real(kind=8), intent(in) :: x(:)
                integer,      intent(in) :: n
                real(kind=8) :: funcs(n)
            end function funcs
        end interface
        real(kind=8), parameter :: tol = 1.0e-14_dp
        integer      :: i, ma, n
        real(kind=8) :: b(size(sig)), sigi(size(sig)), u(size(x,dim=2),size(a))
        real(kind=8) :: usav(size(x,dim=2),size(a))
        n = assert_eq(size(x, dim=2), size(y), size(sig), 'svd_multifit_dp: n')
        ma = assert_eq(size(a), size(v,1), size(v,2), size(w), 'svd_multifit_dp: ma')
        sigi = 1.0_dp / sig
        b = y * sigi
        do i = 1, n
            usav(i,:) = funcs(x(:,i), ma)
        enddo
        u = usav * spread(sigi, dim=2, ncopies=ma)
        usav = u
        call svdcmp(u, w, v)
        where(w < tol * maxval(w)) w = 0.0_dp
        call svbksb(u, w, v, b, a)
        chisq = vabs(matmul(usav, a) - b)**2
    end subroutine svd_multifit_dp

    pure function trace(mat) result(tr)
        real(kind=4), intent(in) :: mat(:,:)
        real(kind=4) :: tr
        integer      :: i
        tr = 0.0_sp
        do i = 1, min(size(mat,1), size(mat,2))
            tr = tr + mat(i,i)
        enddo
    end function trace

    function vabs_sp(v)
        real(kind=4), intent(in) :: v(:)
        real(kind=4) :: vabs_sp
        vabs_sp = real(sqrt(sum(real(v, kind=8)**2)), kind=4) ! not snrm2, see norm_2_sp
    end function vabs_sp

    function vabs_dp(v)
        real(kind=8), intent(in) :: v(:)
        real(kind=8) :: vabs_dp
        vabs_dp = dnrm2(size(v), v, 1)
    end function vabs_dp

    pure function vector_angle_norm(v, w) result(eulerdist)
        real(kind=4), intent(in) :: v(3), w(3)
        real(kind=4) :: eulerdist
        eulerdist = acos(max(-1.0_sp, min(1.0_sp, dot_product(v, w))))
    end function vector_angle_norm

    pure function myacos_sp(arg) result(r)
        real(kind=4), intent(in) :: arg
        real(kind=4) :: r, x, y
        x = min(1.0_sp, abs(arg))
        y = sign(x, arg)
        r = acos(y)
    end function myacos_sp

    pure function myacos_dp(arg) result(r)
        real(kind=8), intent(in) :: arg
        real(kind=8) :: r, x, y
        x = min(1.0_dp, abs(arg))
        y = sign(x, arg)
        r = acos(y)
    end function myacos_dp

    elemental function deg2rad_sp(deg) result(rad)
        real(kind=4), intent(in) :: deg
        real(kind=4) :: rad
        rad = (deg / 180.0_sp) * PI
    end function deg2rad_sp

    elemental function deg2rad_dp(deg) result(rad)
        real(kind=8), intent(in) :: deg
        real(kind=8) :: rad
        rad = (deg / 180.0_dp) * DPI
    end function deg2rad_dp

    elemental function rad2deg_sp(rad) result(deg)
        real(kind=4), intent(in) :: rad
        real(kind=4) :: deg
        deg = (rad / PI) * 180.0_sp
    end function rad2deg_sp

    elemental function rad2deg_dp(rad) result(deg)
        real(kind=8), intent(in) :: rad
        real(kind=8) :: deg
        deg = (rad / DPI) * 180.0_dp
    end function rad2deg_dp

    elemental function ang2vox(ang, smpd) result(vox)
        real(kind=4), intent(in) :: ang, smpd
        integer :: vox
        vox = int(ang / smpd) + 1
    end function ang2vox

    elemental function vox2ang(vox, smpd) result(ang)
        integer,      intent(in) :: vox
        real(kind=4), intent(in) :: smpd
        real(kind=4) :: ang
        ang = (vox - 1.0_sp) * smpd
    end function vox2ang

    real(kind=4) pure function hyp_real_xy(x1, x2)
        real(kind=4), intent(in) :: x1, x2
        hyp_real_xy = sqrt(x1*x1 + x2*x2)
    end function hyp_real_xy

    real(kind=4) pure function hyp_real_xyz(x1, x2, x3)
        real(kind=4), intent(in) :: x1, x2, x3
        hyp_real_xyz = sqrt(x1*x1 + x2*x2 + x3*x3)
    end function hyp_real_xyz

    real(kind=4) pure function hyp_int_xy(x1, x2)
        integer, intent(in) :: x1, x2
        hyp_int_xy = sqrt(real(x1*x1 + x2*x2, sp))
    end function hyp_int_xy

    real(kind=4) pure function hyp_int_xyz(x1, x2, x3)
        integer, intent(in) :: x1, x2, x3
        hyp_int_xyz = sqrt(real(x1*x1 + x2*x2 + x3*x3, sp))
    end function hyp_int_xyz

    pure function euclid_sp_1d(vec1, vec2) result(dist)
        real(kind=4), intent(in) :: vec1(:), vec2(:)
        real(kind=4) :: dist
        dist = sqrt(sum((vec1 - vec2)**2))
    end function euclid_sp_1d

    pure function euclid_sp_2d(vec1, vec2) result(dist)
        real(kind=4), intent(in) :: vec1(:,:), vec2(:,:)
        real(kind=4) :: dist
        dist = sqrt(sum((vec1 - vec2)**2))
    end function euclid_sp_2d

    pure function euclid_dp(vec1, vec2) result(dist)
        real(kind=8), intent(in) :: vec1(:), vec2(:)
        real(kind=8) :: dist
        dist = sqrt(sum((vec1 - vec2)**2))
    end function euclid_dp

    function pythag_sp(a, b)
        real(kind=4), intent(in) :: a, b
        real(kind=4) :: pythag_sp
        pythag_sp = sqrt(a*a + b*b)
    end function pythag_sp

    function pythag_dp(a, b)
        real(kind=8), intent(in) :: a, b
        real(kind=8) :: pythag_dp
        pythag_dp = sqrt(a*a + b*b)
    end function pythag_dp

    subroutine eigh_sp(n, mat, neigs, eigvals, eigvecs, smallest)
        integer,           intent(in)    :: n, neigs
        real(kind=4),      intent(inout) :: mat(n,n)
        real(kind=4),      intent(out)   :: eigvals(neigs), eigvecs(n,neigs)
        logical, optional, intent(in)    :: smallest
        integer,      allocatable :: iwork(:), isuppz(:)
        real(kind=4), allocatable :: work(:)
        integer      :: info, il, iu, m, lwork, liwork
        real(kind=4) :: vl, vu
        logical      :: l_smallest
        l_smallest = .false.
        vl = 0.0_sp
        vu = 0.0_sp
        if(present(smallest)) l_smallest = smallest
        if(l_smallest)then
            il = 1
            iu = neigs
        else
            il = n - neigs + 1
            iu = n
        endif
        lwork = max(1, 26 * n)
        liwork = max(1, 10 * n)
        allocate(work(lwork), iwork(liwork), isuppz(2 * max(1, neigs)))
        call ssyevr('V', 'I', 'L', n, mat, n, vl, vu, il, iu, -1.0_sp, &
            m, eigvals, eigvecs, n, isuppz, work, lwork, iwork, liwork, info)
        if(info /= 0) call lapack_stop('EIGH', 'SSYEVR', info)
    end subroutine eigh_sp

    subroutine qr_solve(m, n, a, b, x)
        integer(kind=4), intent(in)  :: m, n
        real(kind=8),    intent(in)  :: a(m,n), b(m)
        real(kind=8),    intent(out) :: x(n)
        integer(kind=4), allocatable :: jpvt(:)
        real(kind=8),    allocatable :: a_qr(:,:), rhs(:,:), work(:)
        integer(kind=4) :: info, lda, ldb, lwork, nrhs, rank
        real(kind=8)    :: rcond, work_query(1)
        if(m <= 0 .or. n <= 0) call lapack_stop('QR_SOLVE', 'DGELSY', -1)
        lda = max(1, m)
        ldb = max(1, m, n)
        nrhs = 1
        rcond = epsilon(1.0_dp)
        allocate(a_qr(lda,n), rhs(ldb,nrhs), jpvt(n))
        a_qr = a
        rhs = 0.0_dp
        rhs(1:m,1) = b
        jpvt = 0
        lwork = -1
        call dgelsy(m, n, nrhs, a_qr, lda, rhs, ldb, jpvt, rcond, rank, work_query, lwork, info)
        if(info /= 0) call lapack_stop('QR_SOLVE workspace query', 'DGELSY', info)
        lwork = max(1, int(work_query(1)))
        allocate(work(lwork))
        a_qr = a
        rhs = 0.0_dp
        rhs(1:m,1) = b
        jpvt = 0
        call dgelsy(m, n, nrhs, a_qr, lda, rhs, ldb, jpvt, rcond, rank, work, lwork, info)
        if(info /= 0) call lapack_stop('QR_SOLVE', 'DGELSY', info)
        x = rhs(1:n,1)
    end subroutine qr_solve

    !> Solve a real symmetric-positive-definite system with a complex right-hand side.
    !! Returns flag=1 without a partial solution when a Cholesky pivot is numerically nonpositive.
    pure subroutine solve_real_spd_complex(amat_in, rhs, sol, n, flag)
        integer,     intent(in)  :: n
        real(dp),    intent(in)  :: amat_in(n,n)
        complex(dp), intent(in)  :: rhs(n)
        complex(dp), intent(out) :: sol(n)
        integer,     intent(out) :: flag
        real(dp) :: chol(n,n), yr(n), yi(n), xr(n), xi(n)
        real(dp) :: sumr, sumi, tol
        integer  :: i, l
        logical  :: ok
        flag = 0
        sol  = DCMPLX_ZERO
        tol  = max(DTINY, epsilon(1.d0) * max(1.d0, maxval(abs(amat_in))))
        call cholesky(amat_in, chol, n, ok, tol)
        if( .not. ok )then
            flag = 1
            return
        endif
        do i = 1, n
            sumr = real(rhs(i), dp)
            sumi = aimag(rhs(i))
            do l = 1, i - 1
                sumr = sumr - chol(i,l) * yr(l)
                sumi = sumi - chol(i,l) * yi(l)
            end do
            yr(i) = sumr / chol(i,i)
            yi(i) = sumi / chol(i,i)
        end do
        do i = n, 1, -1
            sumr = yr(i)
            sumi = yi(i)
            do l = i + 1, n
                sumr = sumr - chol(l,i) * xr(l)
                sumi = sumi - chol(l,i) * xi(l)
            end do
            xr(i) = sumr / chol(i,i)
            xi(i) = sumi / chol(i,i)
        end do
        do i = 1, n
            sol(i) = cmplx(xr(i), xi(i), kind=dp)
        end do
    end subroutine solve_real_spd_complex

    !> Cholesky factor A = L L' of a real symmetric positive-definite matrix, from its lower triangle.
    !! ok=.false. (L partial) when a pivot is at or below tol (default 0).
    pure subroutine cholesky( A, L, n, ok, tol )
        integer,            intent(in)  :: n
        real(dp),           intent(in)  :: A(n,n)
        real(dp),           intent(out) :: L(n,n)
        logical,            intent(out) :: ok
        real(dp), optional, intent(in)  :: tol
        real(dp) :: s, piv_tol
        integer  :: i, j, k
        piv_tol = 0.d0
        if( present(tol) ) piv_tol = tol
        L  = 0.d0
        ok = .false.
        do j = 1, n
            s = A(j,j)
            do k = 1, j-1
                s = s - L(j,k)*L(j,k)
            end do
            if( s <= piv_tol ) return
            L(j,j) = sqrt(s)
            do i = j+1, n
                s = A(i,j)
                do k = 1, j-1
                    s = s - L(i,k)*L(j,k)
                end do
                L(i,j) = s/L(j,j)
            end do
        end do
        ok = .true.
    end subroutine cholesky

    !> Solve A x = b for a small symmetric positive-definite A by row-wise Cholesky. reliable is false for a
    !! non-finite input, max|A| <= eps**2, a pivot at or below sqrt(eps)*max|A|, or a non-finite x (then x = 0).
    !! The reduction order differs from cholesky's: the LM engine's identity depends on this one.
    pure subroutine spd_solve_rel( matrix, rhs, solution, reliable )
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real(dp), intent(in)  :: matrix(:,:), rhs(:)
        real(dp), intent(out) :: solution(:)
        logical,  intent(out) :: reliable
        real(dp) :: lower(size(rhs),size(rhs)), intermediate(size(rhs)), pivot, pivot_floor, matrix_scale
        integer  :: i, j, n
        n            = size(rhs)
        solution     = 0._dp
        intermediate = 0._dp
        lower        = 0._dp
        reliable     = .false.
        if( any(.not. ieee_is_finite(matrix)) .or. any(.not. ieee_is_finite(rhs)) ) return
        matrix_scale = maxval(abs(matrix))
        if( matrix_scale <= epsilon(1._dp)**2 ) return
        pivot_floor = sqrt(epsilon(1._dp))*matrix_scale
        do i = 1, n
            do j = 1, i - 1
                lower(i,j) = (matrix(i,j) - dot_product(lower(i,1:j-1), lower(j,1:j-1)))/lower(j,j)
            end do
            pivot = matrix(i,i) - dot_product(lower(i,1:i-1), lower(i,1:i-1))
            if( .not. ieee_is_finite(pivot) .or. pivot <= pivot_floor ) return
            lower(i,i) = sqrt(pivot)
        end do
        do i = 1, n
            intermediate(i) = (rhs(i) - dot_product(lower(i,1:i-1), intermediate(1:i-1)))/lower(i,i)
        end do
        do i = n, 1, -1
            solution(i) = (intermediate(i) - dot_product(lower(i+1:n,i), solution(i+1:n)))/lower(i,i)
        end do
        reliable = all(ieee_is_finite(solution))
    end subroutine spd_solve_rel

    !> y = L^-1 b for the Cholesky factor L
    pure subroutine chol_forward( L, b, y, n )
        integer,  intent(in)  :: n
        real(dp), intent(in)  :: L(n,n), b(n)
        real(dp), intent(out) :: y(n)
        integer :: i, k
        do i = 1, n
            y(i) = b(i)
            do k = 1, i-1
                y(i) = y(i) - L(i,k)*y(k)
            end do
            y(i) = y(i)/L(i,i)
        end do
    end subroutine chol_forward

    !> x = L'^-1 y for the Cholesky factor L
    pure subroutine chol_backward( L, y, x, n )
        integer,  intent(in)  :: n
        real(dp), intent(in)  :: L(n,n), y(n)
        real(dp), intent(out) :: x(n)
        integer :: i, k
        do i = n, 1, -1
            x(i) = y(i)
            do k = i+1, n
                x(i) = x(i) - L(k,i)*x(k)
            end do
            x(i) = x(i)/L(i,i)
        end do
    end subroutine chol_backward

    !> A^-1 = L'^-1 L^-1 for symmetric positive-definite A, assembled symmetric; ok=.false. and Ainv=0
    !! when A is not SPD
    pure subroutine spd_inverse( A, Ainv, n, ok )
        integer,  intent(in)  :: n
        real(dp), intent(in)  :: A(n,n)
        real(dp), intent(out) :: Ainv(n,n)
        logical,  intent(out) :: ok
        real(dp) :: L(n,n), Linv(n,n), s
        integer  :: i, j, k
        Ainv = 0.d0
        call cholesky(A, L, n, ok)
        if( .not. ok ) return
        ! L^-1, lower triangular, by forward substitution on the identity
        Linv = 0.d0
        do j = 1, n
            Linv(j,j) = 1.d0/L(j,j)
            do i = j+1, n
                s = 0.d0
                do k = j, i-1
                    s = s - L(i,k)*Linv(k,j)
                end do
                Linv(i,j) = s/L(i,i)
            end do
        end do
        ! A^-1 = (L^-1)'(L^-1); both factors lower triangular, so the sum starts at max(i,j)
        do i = 1, n
            do j = 1, i
                s = 0.d0
                do k = i, n
                    s = s + Linv(k,i)*Linv(k,j)
                end do
                Ainv(i,j) = s
                Ainv(j,i) = s
            end do
        end do
    end subroutine spd_inverse

    !> log(det A) for symmetric positive-definite A, from its Cholesky factor; ok=.false. when not SPD
    pure subroutine spd_logdet( A, n, logdet, ok )
        integer,  intent(in)  :: n
        real(dp), intent(in)  :: A(n,n)
        real(dp), intent(out) :: logdet
        logical,  intent(out) :: ok
        real(dp) :: L(n,n)
        integer  :: j
        logdet = 0.d0
        call cholesky(A, L, n, ok)
        if( .not. ok ) return
        do j = 1, n
            logdet = logdet + 2.d0*log(L(j,j))
        end do
    end subroutine spd_logdet

    subroutine lapack_stop(caller, routine, info)
        character(len=*), intent(in) :: caller, routine
        integer(kind=4),  intent(in) :: info
        write(*,'(a)') ' '
        write(*,'(a)') trim(caller) // ' - Failure!'
        write(*,'(a)') '  LAPACK routine ' // trim(routine) // ' returned a nonzero INFO value.'
        write(*,'(a,i8)') '  INFO = ', info
        stop
    end subroutine lapack_stop

end module simple_linalg
