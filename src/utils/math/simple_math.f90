!@descr: various mathematical subroutines and functions
module simple_math
!$ use omp_lib
use simple_defs
use simple_error, only: simple_exception
use simple_srch_sort_loc
use simple_is_check_assert
use simple_linalg
implicit none

interface otsu
    module procedure otsu_thresh, otsu_binarize, otsu_mask
end interface otsu

interface pixels_dist
   module procedure pixels_dist_int, pixels_dist_real
end interface

interface cross
    module procedure cross_sp, cross_dp
end interface cross

interface vis_mat
    module procedure vis_2Dreal_mat, vis_2Dinteger_mat, vis_3Dreal_mat, vis_3Dinteger_mat
end interface vis_mat

logical, parameter, private :: warn=.false.

contains

    ! array operations

    !> Float32 compensated total. Safe arithmetic is required: reassociation erases the correction.
    pure real(sp) function sum_compensated( x ) result( total )
        real(sp), intent(in) :: x(:)
        real(sp) :: correction, y, next
        integer :: i
        total = 0.
        correction = 0.
        do i = 1,size(x)
            y = x(i) - correction
            next = total + y
            correction = (next - total) - y
            total = next
        enddo
    end function sum_compensated

    !> Prefixes in the same float32 order as sum_compensated; the last prefix is exactly its total.
    pure subroutine cumsum_compensated( x, prefix )
        real(sp), intent(in) :: x(:)
        real(sp), intent(out) :: prefix(size(x))
        real(sp) :: total, correction, y, next
        integer :: i
        total = 0.
        correction = 0.
        do i = 1,size(x)
            y = x(i) - correction
            next = total + y
            correction = (next - total) - y
            total = next
            prefix(i) = total
        enddo
    end subroutine cumsum_compensated

    !> y = exp(-x) element by element for x >= 0, exactly 0 from x = 80 on: single precision, exp(-x) = 2^-k exp(t)
    !! with t = k ln2 - x in [-ln2/2, ln2/2] exact (ln2 in two parts) and a polynomial in t, within 2 units in the
    !! last place of the double exp. Selects, no branches, so that the loop vectorizes
    pure subroutine exp_neg_array( n, x, y )
        integer, intent(in)  :: n
        real,    intent(in)  :: x(n)
        real,    intent(out) :: y(n)
        real,    parameter :: XCUT   = 80.
        real,    parameter :: INVLN2 = 1.44269504088896341, LN2HI = 0.693359375, LN2LO = -2.12194440e-4
        real,    parameter :: C2 = 4.999999404e-1, C3 = 1.666652113e-1, C4 = 4.166838527e-2
        real,    parameter :: C5 = 8.368721232e-3, C6 = 1.381466398e-3
        real,    parameter :: RND = 12582912. ! 1.5 2^23: adding and subtracting it rounds to the nearest integer
        real    :: xc, kf, t, p, s
        integer :: i, k
        do i = 1,n
            xc   = merge(XCUT, x(i), x(i) > XCUT)
            kf   = xc * INVLN2 + RND
            kf   = kf - RND
            k    = int(kf)
            t    = (kf * LN2HI - xc) + kf * LN2LO
            p    = C2 + t * (C3 + t * (C4 + t * (C5 + t * C6)))
            p    = 1. + (t + t * t * p)
            ! from XCUT on the scale's exponent field is 0: the scale, and y, are exactly 0
            k    = merge(127, k, x(i) >= XCUT)
            s    = transfer(ishft(127 - k, 23), s)
            y(i) = p * s
        enddo
    end subroutine exp_neg_array

    function equispaced_vals( val_min, val_max, n ) result( vals )
        real,    intent(in) :: val_min, val_max
        integer, intent(in) :: n
        real, allocatable   :: vals(:)
        real                :: stepsz, val_cur
        integer             :: i
        if( n > 0 )then
            allocate(vals(n), source=0.)
            stepsz  = (val_max - val_min) / real(n - 1)
            val_cur = val_min
            do i = 1, n
                vals(i) = val_cur
                val_cur = val_cur + stepsz
            enddo
        endif
    end function equispaced_vals

    !>   to put the which element (if it exists) last in the array,
    !!         swapping it with its present position
    subroutine put_last( which, arr )
        integer, intent(in)    :: which  !< index
        integer, intent(inout) :: arr(:) !< array for modification
        integer :: pos, i, sz
        sz = size(arr)
        if( sz > 1 )then
            pos = 0
            do i=1,sz
                if( arr(i) == which ) pos = i
            end do
            if( pos > 0 )then
                if( pos == sz ) return ! it is last already
                ! swap
                arr(pos) = arr(sz)
                arr(sz)  = which
            endif
        endif
    end subroutine put_last

    pure subroutine bounds_from_mask3D( l_mask, lb, ub )
        logical, intent(in)    :: l_mask(:,:,:)
        integer, intent(inout) :: lb(3), ub(3)
        integer :: ldim(3)
        ldim(1) = size(l_mask, dim=1)
        ldim(2) = size(l_mask, dim=2)
        ldim(3) = size(l_mask, dim=3)
        lb(1) = 1
        do while( lb(1) <= ldim(1) / 2 )
            if( any(l_mask(lb(1),:,:)) ) exit
            lb(1) = lb(1) + 1
        end do
        lb(2) = 1
        do while( lb(2) <= ldim(2) / 2 )
            if( any(l_mask(:,lb(2),:)) ) exit
            lb(2) = lb(2) + 1
        end do
        lb(3) = 1
        do while( lb(3) <= ldim(3) / 2 )
            if( any(l_mask(:,:,lb(3))) ) exit
            lb(3) = lb(3) + 1
        end do
        ub(1) = ldim(1)
        do while( ub(1) >= ldim(1) / 2 )
            if( any(l_mask(ub(1),:,:)) ) exit
            ub(1) = ub(1) - 1
        end do
        ub(2) = ldim(2)
        do while( ub(2) >= ldim(2) / 2 )
            if( any(l_mask(:,ub(2),:)) ) exit
            ub(2) = ub(2) - 1
        end do
        ub(3) = ldim(3)
        do while( ub(3) >= ldim(3) / 2 )
            if( any(l_mask(:,:,ub(3))) ) exit
            ub(3) = ub(3) - 1
        end do
    end subroutine bounds_from_mask3D

    ! This function takes in input arraya and gives as output arrayb
    ! which is the same as array, but with NO repetition in the elements.
    subroutine elim_dup(arraya, arrayb)
        real,              intent(in)               :: arraya(:)
        real,              allocatable, intent(out) :: arrayb(:)
        integer              :: ix
        logical, allocatable :: mask(:)
        allocate(mask(size(arraya)))
        mask = .true.
        do ix = size(arraya),2,-1
            mask(ix) = .not.(any(arraya(:ix-1)==arraya(ix)))
        enddo
        arrayb = pack(arraya, mask)
        deallocate(mask)
    end subroutine elim_dup

    !=============================================================
    ! Helpers: integer-safe floor/ceil division (handles negatives)
    !=============================================================
    pure integer function floor_div(a, b) result(q)
        implicit none
        integer, intent(in) :: a, b
        integer :: r
        q = a / b
        r = mod(a, b)
        if (r /= 0 .and. ((r > 0) .neqv. (b > 0))) q = q - 1
    end function floor_div

    pure integer function ceil_div(a, b) result(q)
        implicit none
        integer, intent(in) :: a, b
        integer :: r
        q = a / b
        r = mod(a, b)
        if (r /= 0 .and. ((r > 0) .eqv. (b > 0))) q = q + 1
    end function ceil_div

    ! All the 4 following routines have testing purposes and allow
    ! the user to print a matrix so that the output is similar to
    ! the usual representation of a matrix.
    subroutine vis_2Dreal_mat(mat)
        real, intent(in) :: mat(:,:)
        integer :: j, s(2)
        s = shape(mat)
        do j = 1, s(1)
            write(logfhandle,*) mat(j,:)
        enddo
    end subroutine vis_2Dreal_mat

    subroutine vis_2Dinteger_mat(mat)
        integer, intent(in) :: mat(:,:)
        integer :: j, s(2)
        s = shape(mat)
        do j = 1, s(1)
            write(logfhandle,*) mat(j,:)
        enddo
    end subroutine vis_2Dinteger_mat

    subroutine vis_3Dreal_mat(mat)
        real, intent(in) :: mat(:,:,:)
        integer :: j, s(3)
        s = shape(mat)
        do j = 1, s(1)
            write(logfhandle,*) mat(j,:,1)
        enddo
    end subroutine vis_3Dreal_mat

    subroutine vis_3Dinteger_mat(mat)
        integer, intent(in) :: mat(:,:,:)
        integer :: j, s(3)
        s = shape(mat)
        do j = 1, s(1)
            write(logfhandle,*) mat(j,:,1)
        enddo
    end subroutine vis_3Dinteger_mat

    subroutine mode(arr, nbins, m)
        real,    intent(in)  :: arr(:)
        integer, intent(in)  :: nbins
        real,    intent(out) :: m
        real,    allocatable :: x(:)
        integer, allocatable :: y(:)
        integer              :: i, j, loc
        real                 :: xmin, xmax, dx
        xmin = minval(arr)
        xmax = maxval(arr)
        allocate(x(0:nbins-1),y(nbins))
        y  = 0
        dx = (xmax - xmin) / real(nbins)
        ! bin lower bound
        do i = 0,nbins-1
            x(i)= xmin + real(i)*dx
        end do
        ! counting
        do i = 1,size(arr, dim=1)
            j    = nint((arr(i)-xmin)/dx)+1
            y(j) = y(j) + 1
        end do
        loc = maxloc(y,dim=1)
        m = x(loc-1) + dx/2.0
    end subroutine mode

    ! vector quantization

    !>   implements the sortmeans algorithm
    subroutine sortmeans( dat, maxits, means, labels )
        real,                 intent(in)               :: dat(:)    !< array for input
        integer,              intent(in)               :: maxits    !< limit sort
        real,                 intent(out)              :: means(:)  !< array for output
        integer,              allocatable, intent(out) :: labels(:) !< labels for output
        logical, allocatable :: mask(:)
        integer              :: ncls, ndat, clssz, i, j, cnt_means, loc(1), changes
        real,    allocatable :: dat_sorted(:)
        ncls = size(means)
        ndat = size(dat)
        if( allocated(labels) ) deallocate(labels)
        allocate( mask(ndat), labels(ndat) )
        ! initialization by sorting
        dat_sorted = dat
        call hpsort(dat_sorted)
        clssz = int(real(ndat)/real(ncls))
        cnt_means = 0
        do i=1,ndat,clssz
            cnt_means = cnt_means + 1
            means(cnt_means) = dat_sorted(i)
            if( cnt_means == ncls ) exit
        end do
        ! the kmeans step
        labels = 1
        do j=1,maxits
            changes = 0
            ! find closest
            do i=1,ndat
                loc = minloc(abs(means-dat(i)))
                if( labels(i) /= loc(1) ) changes = changes + 1
                labels(i) = loc(1)
            end do
            ! update means
            do i=1,ncls
                where( labels == i )
                    mask = .true.
                else where
                    mask = .false.
                end where
                means(i) = sum(dat, mask=mask)/real(count(mask))
            end do
            if( changes == 0 ) exit
        end do
        deallocate(dat_sorted, mask)
    end subroutine sortmeans

    subroutine quantize_vec_serial( vec, nquanta, transl_tab )
        real,    intent(inout) :: vec(:)
        integer, intent(in)    :: nquanta
        real,    intent(inout) :: transl_tab(nquanta)
        real, allocatable      :: vec_norm(:), transl_tab_here(:)
        real                   :: smin, smax, delta, hist(nquanta), dist
        integer                :: i, j, n, ind
        n     = size(vec)
        smin  = minval(vec)
        smax  = maxval(vec)
        delta = smax - smin
        allocate(vec_norm(n), source=vec)
        vec_norm        = (vec_norm - smin)/delta
        transl_tab_here = equispaced_vals(0., 1., nquanta)
        hist            = 0.
        transl_tab      = 0.
        do i = 1, n
            call find(transl_tab_here, nquanta, vec_norm(i), ind, dist)
            transl_tab(ind) = transl_tab(ind) + vec(i)
            hist(ind)       = hist(ind) + 1.
            vec(i)          = real(ind - 1) ! range becomes [0,nquanta - 1]
        end do
        where( hist > TINY ) transl_tab = transl_tab / hist
        ! linearly interpolating bins that where not populated
        do i = 2,nquanta-1
            if( hist(i) < TINY )then
                do j = i+1,nquanta
                    if( hist(j) > TINY )exit
                enddo
                ind   = j
                delta = (transl_tab(ind)-transl_tab(i-1))/real(ind-i+1)
                do j = i,ind-1
                    transl_tab(j) = transl_tab(j-1) + delta
                enddo
            endif
        enddo
    end subroutine quantize_vec_serial

    subroutine quantize_vec( vec, nquanta, transl_tab )
        real,    intent(inout) :: vec(:)
        integer, intent(in)    :: nquanta
        real,    intent(inout) :: transl_tab(nquanta)
        real, allocatable      :: vec_norm(:), transl_tab_here(:)
        real                   :: smin, smax, delta, hist(nquanta), dist, hist_ithr(nthr_glob,nquanta), transl_tab_ithr(nthr_glob,nquanta)
        integer                :: i, j, n, ind, ithr
        n     = size(vec)
        smin  = minval(vec)
        smax  = maxval(vec)
        delta = smax - smin
        allocate(vec_norm(n), source=vec)
        vec_norm        = (vec_norm - smin)/delta
        transl_tab_here = equispaced_vals(0., 1., nquanta)
        hist_ithr       = 0.
        transl_tab_ithr = 0.
        !$omp parallel do schedule(static) default(shared) private(i,ithr,ind,dist) proc_bind(close)
        do i = 1, n
            ithr = omp_get_thread_num() + 1 
            call find(transl_tab_here, nquanta, vec_norm(i), ind, dist)
            transl_tab_ithr(ithr,ind) = transl_tab_ithr(ithr,ind) + vec(i)
            hist_ithr(ithr,ind)       = hist_ithr(ithr,ind) + 1.
            vec(i)                    = real(ind - 1) ! range becomes [0,nquanta - 1]
        end do
        !$omp end parallel do
        hist       = sum(hist_ithr,dim=1)
        transl_tab = sum(transl_tab_ithr,dim=1)
        where( hist > TINY ) transl_tab = transl_tab / hist
        ! linearly interpolating bins that where not populated
        do i = 2,nquanta-1
            if( hist(i) < TINY )then
                do j = i+1,nquanta
                    if( hist(j) > TINY )exit
                enddo
                ind = j
                delta = (transl_tab(ind)-transl_tab(i-1))/real(ind-i+1)
                do j = i,ind-1
                    transl_tab(j) = transl_tab(j-1) + delta
                enddo
            endif
        enddo
    end subroutine quantize_vec

    ! hierarchical clustering

    ! distance threshold based hierarchical medoid clustering
    ! Source https://www.mathworks.com/help/stats/hierarchical-clustering.html#bq_679x-10
    subroutine hac_med_thres( distmat, distthres, labels, medoids, pops )
        real,                 intent(in)                 :: distmat(:,:) ! distance matrix
        real,                 intent(in)                 :: distthres    ! distance threshold for class merging
        integer,              allocatable, intent(inout) :: labels(:)    ! cluster labels
        integer,              allocatable, intent(inout) :: medoids(:)   ! cluster medoids
        integer,              allocatable, intent(inout) :: pops(:)      ! cluster populations
        logical, allocatable :: available(:), outliers(:)
        integer              :: N, i, icls, jcls, cnt, ncls, sz_dim1, sz_dim2, loc(1)
        real                 :: d
        sz_dim1 = size(distmat, dim=1)
        sz_dim2 = size(distmat, dim=2)
        if( sz_dim1 /= sz_dim2 )then
            call simple_exception('Requires square distance matrix!', 'simple_math.f90', __LINE__,l_stop=.true.)
        endif
        N = sz_dim1 ! number of data points
        ! generate binary clusters
        if( allocated(labels) ) deallocate(labels)
        allocate(available(N), source=.true. )
        allocate(outliers(N),  source=.false.)
        allocate(labels(N),    source=0)
        ncls = 0
        do i = 1, N
            if( available(i) )then
                ncls         = ncls + 1
                available(i) = .false.
                loc          = minloc(distmat(i,:), available)
                d            = distmat(i,loc(1))
                labels(i)    = ncls
                if( d <= distthres )then
                    labels(loc(1))    = labels(i)
                    available(loc(1)) = .false.
                else
                    outliers(loc(1))  = .true.
                endif
            endif
        enddo
        call find_medoids
        ! merge clusters
        do icls = 1, ncls-1
            do jcls = i+1, ncls
                if( medoids(icls) > 0 .and. medoids(jcls) > 0 )then
                    if( distmat(medoids(icls),medoids(jcls)) <= distthres )then
                        where(labels == jcls) labels = icls
                    endif
                endif
            end do
        end do
        ! reorder labels
        cnt = 0
        do icls = 1, ncls
           if( any(labels== icls) )then 
              cnt = cnt + 1
              where(labels == icls) labels = cnt
            endif
        enddo
        call find_medoids
        ! report
        do icls = 1, ncls
            write(logfhandle, *) 'Class ', icls, ' Population ', pops(icls), ' Medoid ', medoids(icls)
        enddo

    contains

        subroutine find_medoids
            real    :: dists(N)
            integer :: icls, i, j, loc(1)
            if( allocated(medoids) ) deallocate(medoids)
            if( allocated(pops)    ) deallocate(pops)
            ncls = maxval(labels)
            allocate(medoids(ncls), pops(ncls), source=0)
            do icls = 1, ncls
                pops(icls) = count(labels == icls)
                if( pops(icls) == 0 ) cycle
                if( pops(icls) == 1 )then
                    do i = 1, N
                        if( labels(i) == icls )then
                            medoids(icls) = i
                            exit
                        endif
                    enddo
                else
                    do i = 1, N
                        dists(i) = 0.                        
                        do j = 1, N
                            if( labels(i) == icls .and. labels(j) == icls )then
                                dists(i) = dists(i) + distmat(i,j) 
                            endif
                        enddo
                    end do
                    loc = minloc(dists, mask=labels == icls)
                    medoids(icls) = loc(1)
                endif
            enddo
        end subroutine find_medoids

    end subroutine hac_med_thres

    ! Source https://www.mathworks.com/help/stats/hierarchical-clustering.html#bq_679x-10
    subroutine hac_1d( vec, thresh, labels, centroids, populations )
        real,    intent(in)               :: vec(:)         ! input vector
        real,    intent(in)               :: thresh         ! threshold for class merging
        integer, intent(out)              :: labels(:)      ! labels of the elements in vec
        real,    allocatable, intent(out) :: centroids(:)   ! centroids of the classes
        integer, allocatable, intent(out) :: populations(:) ! number of elements belonging to each class
        real,    allocatable :: mat(:,:)     ! matrix that contains the distances
        logical, allocatable :: mask(:), outliers(:)
        real                 :: d
        integer              :: N, i, j, index(1), loc1(1), loc2(1), cnt, ncls
        N = size(vec) ! number of data points
        ! 1) calc all the couples of distances, using Manhattan dist
        allocate(mat(N,N), source = 0.)
        do i = 1, N-1
            do j = i+1, N
                mat(i,j) = abs(vec(i)-vec(j))
                mat(j,i) = mat(i,j)
            enddo
        enddo
        ! 2) Generate binary clusters
        allocate(mask(N),source = .true. )
        allocate(outliers(N), source = .false.)
        ncls = 0
        do i = 1, N ! find the class for vec(i)
            if(mask(i)) then ! if it's not already been clustered
                mask(i) = .false.
                ! find the index of the couple
                d = minval(mat(i,:), mask)
                index(:) = minloc(mat(i,:), mask)
                ncls = ncls + 1
                ! assign labels
                labels(i) = ncls
                if(d <= thresh) then ! if it's not an outlier (it has a couple)
                    labels(index(1)) = labels(i)
                    mask(index(1)) = .false. ! index(1) has already been clustered
                else
                    outliers(i) = .true.
                endif
            endif
        enddo
        ! 3) Calculate centroids
        allocate(centroids(ncls), source = 0.)
        mask = .true. ! reset
        do i = 1, ncls
            ! find the first member of the class
            loc1(:) = minloc(abs(labels-i))
            if(.not. outliers(loc1(1))) then
                mask(loc1(1)) = .false.
                ! find the second member of the class
                loc2(:) = minloc(abs(labels-i), mask)
                mask(loc2(1)) = .false.
                centroids(i) = (vec(loc1(1)) + vec(loc2(1)))/2.
            else ! the class has just one element
                loc1(:) = minloc(abs(labels-i))
                centroids(i) = vec(loc1(1))
                mask(loc1(1)) = .false.
            endif
        enddo
        mask  = .true. ! reset
        ! 4) merge classes
        do i = 1, ncls-1
            do j = i+1, ncls
                if(abs(centroids(i)-centroids(j)) <= thresh) then ! merge classes
                    ! change label to class j
                    where(labels == j) labels = i
                endif
            enddo
        enddo
        ! 5) Reorder labels
        cnt = 0
        do i = 1, ncls
            if(any(labels== i)) then ! there is a class labelled i
                cnt = cnt + 1        ! increasing order
                where(labels == i) labels = cnt
            endif
        enddo
        ! 6) recalculate centroids
        deallocate(centroids)
        ncls = maxval(labels) ! the nr of classes is maxval(labels)
        allocate(centroids(ncls),   source = 0.)
        allocate(populations(ncls), source = 0 )
        mask = .true. ! reset
        do i = 1, ncls
            populations(i) = count(labels == i) ! counts the nr of elements in the class
            ! find all cnt member of the class and update the centroids
            do j = 1, populations(i)
                loc1(:) = minloc(abs(labels-i), mask)
                mask(loc1(1)) = .false. ! do not consider this member of the class anymore
                centroids(i) = centroids(i)+ vec(loc1(1))
            enddo
            centroids(i) = centroids(i)/real(populations(i))
        enddo
    end subroutine hac_1d

    ! Faster rewrite of hac_1d with the following improvements over the original:
    !   - no N×N distance matrix (eliminated O(N²) allocation; distances computed on-the-fly)
    !   - centroid initialisation via a single O(N) accumulation pass instead of repeated minloc
    !   - label compaction via an O(N) lookup table instead of O(N×ncls) where/any sweeps
    !   - final centroid/population update via a single O(N) pass instead of O(N²) minloc loop
    subroutine hac_1d_fast( vec, thresh, labels, centroids, populations )
        real,    intent(in)               :: vec(:)
        real,    intent(in)               :: thresh
        integer, intent(out)              :: labels(:)
        real,    allocatable, intent(out) :: centroids(:)
        integer, allocatable, intent(out) :: populations(:)
        logical, allocatable :: mask(:)
        integer, allocatable :: relabel(:), head(:), tail(:), next_lbl(:), label_map(:), order(:)
        real,    allocatable :: centroids_sorted(:)
        real                 :: d, best_d
        integer              :: N, i, j, k, best_j, ncls, cnt
        integer, allocatable :: populations_sorted(:)
        real                 :: t_all0, t_all1, t_stage0, t_stage1
        real                 :: t_pair, t_init, t_merge, t_compact, t_final
        N = size(vec)
        t_pair    = 0.
        t_init    = 0.
        t_merge   = 0.
        t_compact = 0.
        t_final   = 0.
        call cpu_time(t_all0)
        labels = 0
        allocate(mask(N), source=.true.)
        ! 1) binary clustering — distances computed on-the-fly, no N×N matrix
        call cpu_time(t_stage0)
        ncls = 0
        do i = 1, N
            if( mask(i) )then
                mask(i) = .false.
                best_j  = 0
                best_d  = huge(1.)
                do j = 1, N
                    if( mask(j) )then
                        d = abs(vec(i) - vec(j))
                        if( d < best_d )then
                            best_d = d
                            best_j = j
                        endif
                    endif
                enddo
                ncls      = ncls + 1
                labels(i) = ncls
                if( best_j > 0 .and. best_d <= thresh )then
                    labels(best_j) = ncls
                    mask(best_j)   = .false.
                endif
            endif
        enddo
        call cpu_time(t_stage1)
        t_pair = t_pair + (t_stage1 - t_stage0)
        ! 2) initial centroids — single O(N) accumulation pass
        call cpu_time(t_stage0)
        allocate(centroids(ncls),   source=0.)
        allocate(populations(ncls), source=0)
        do i = 1, N
            j              = labels(i)
            centroids(j)   = centroids(j)   + vec(i)
            populations(j) = populations(j) + 1
        enddo
        do i = 1, ncls
            centroids(i) = centroids(i) / real(populations(i))
        enddo
        call cpu_time(t_stage1)
        t_init = t_init + (t_stage1 - t_stage0)
        ! 3) merge clusters whose centroids are within threshold
        !    Fast path: operate on label ids, then apply one global remap to labels(:).
        call cpu_time(t_stage0)
        allocate(head(ncls), tail(ncls), next_lbl(ncls), label_map(ncls), source=0)
        do i = 1, ncls
            head(i) = i
            tail(i) = i
        enddo
        do i = 1, ncls - 1
            do j = i + 1, ncls
                if( abs(centroids(i) - centroids(j)) <= thresh )then
                    if( head(j) > 0 )then
                        if( head(i) == 0 )then
                            head(i) = head(j)
                            tail(i) = tail(j)
                        else
                            next_lbl(tail(i)) = head(j)
                            tail(i) = tail(j)
                        endif
                        head(j) = 0
                        tail(j) = 0
                    endif
                endif
            enddo
        enddo
        do i = 1, ncls
            k = head(i)
            do while( k > 0 )
                label_map(k) = i
                k = next_lbl(k)
            enddo
        enddo
        do i = 1, N
            labels(i) = label_map(labels(i))
        enddo
        deallocate(head, tail, next_lbl, label_map)
        call cpu_time(t_stage1)
        t_merge = t_merge + (t_stage1 - t_stage0)
        ! 4) compact labels in O(N) using a lookup table
        call cpu_time(t_stage0)
        allocate(relabel(ncls), source=0)
        cnt = 0
        do i = 1, N
            j = labels(i)
            if( relabel(j) == 0 )then
                cnt        = cnt + 1
                relabel(j) = cnt
            endif
            labels(i) = relabel(j)
        enddo
        call cpu_time(t_stage1)
        t_compact = t_compact + (t_stage1 - t_stage0)
        ! 5) recompute final centroids and populations in a single O(N) pass
        call cpu_time(t_stage0)
        ncls = cnt
        deallocate(centroids, populations)
        allocate(centroids(ncls),   source=0.)
        allocate(populations(ncls), source=0)
        do i = 1, N
            j              = labels(i)
            centroids(j)   = centroids(j)   + vec(i)
            populations(j) = populations(j) + 1
        enddo
        do i = 1, ncls
            centroids(i) = centroids(i) / real(populations(i))
        enddo
        call cpu_time(t_stage1)
        t_final = t_final + (t_stage1 - t_stage0)
        ! 6) enforce monotonic label order by centroid value (smallest centroid -> label 1)
        call cpu_time(t_stage0)
        allocate(order(ncls))
        do i = 1, ncls
            order(i) = i
        enddo
        do i = 1, ncls - 1
            k = i
            do j = i + 1, ncls
                if( centroids(order(j)) < centroids(order(k)) ) k = j
            enddo
            if( k /= i )then
                cnt      = order(i)
                order(i) = order(k)
                order(k) = cnt
            endif
        enddo
        relabel = 0
        do i = 1, ncls
            relabel(order(i)) = i
        enddo
        allocate(centroids_sorted(ncls), populations_sorted(ncls))
        do i = 1, ncls
            centroids_sorted(i)   = centroids(order(i))
            populations_sorted(i) = populations(order(i))
        enddo
        centroids   = centroids_sorted
        populations = populations_sorted
        deallocate(centroids_sorted, populations_sorted)
        do i = 1, N
            labels(i) = relabel(labels(i))
        enddo
        call cpu_time(t_stage1)
        t_final = t_final + (t_stage1 - t_stage0)
        deallocate(mask, relabel, order)
        call cpu_time(t_all1)
        write(logfhandle, '(A,I0,A,F10.4)') 'hac_1d_fast timing N=', N, ' total(s)=', (t_all1 - t_all0)
        write(logfhandle, '(A,F10.4,A,F10.4,A,F10.4,A,F10.4,A,F10.4)') '  pair(s)=', t_pair, ', init(s)=', t_init, &
            ', merge(s)=', t_merge, ', compact(s)=', t_compact, ', final(s)=', t_final
    end subroutine hac_1d_fast

    ! image processing

    !>    quadratic interpolation in 2D, from spider
    function quadri(xx, yy, fdata, nx, ny) result(q)
        integer, intent(in) :: nx, ny
        real,    intent(in) :: xx, yy, fdata(nx,ny)
        real    :: x,y,dx0,dy0,f0,c1,c2,c3,c4,c5,dxb,dyb,q
        integer :: i,j,ip1,im1,jp1,jm1,hxc,hyc,ic,jc
        x = xx
        y = yy
        ! circular closure
        if(x.lt.1.0) x = x+(1-ifix(x)/nx)*nx
        if(x.gt.float(nx)+0.5) x = amod(x-1.0,float(nx))+1.0
        if(y.lt.1.0) y = y+(1-ifix(y)/ny)*ny
        if(y.gt.float(ny)+0.5) y = amod(y-1.0,float(ny))+1.0
        i = ifix(x)
        j = ifix(y)
        dx0 = x-i
        dy0 = y-j
        ip1 = i+1
        im1 = i-1
        jp1 = j+1
        jm1 = j-1
        if(ip1 .gt. nx) ip1 = ip1-nx
        if(im1 .lt. 1) im1 = im1+nx
        if(jp1 .gt. ny) jp1 = jp1-ny
        if(jm1 .lt. 1) jm1 = jm1+ny
        f0 = fdata(i,j)
        c1 = fdata(ip1,j)-f0
        c2 = (c1-f0+fdata(im1,j))*0.5
        c3 = fdata(i,jp1)-f0
        c4 = (c3-f0+fdata(i,jm1))*0.5
        dxb = (dx0-1)
        dyb = (dy0-1)
        ! hxc & hyc are either 1 or -1
        hxc = int(sign(1.0,dx0))
        hyc = int(sign(1.0,dy0))
        ic = i+hxc
        jc = j+hyc
        if(ic .gt. nx)then
           ic = ic-nx
        elseif (ic .lt. 1)then
           ic = ic+nx
        endif
        if(jc .gt. ny)then
           jc = jc-ny
        elseif (jc .lt. 1)then
           jc = jc+ny
        endif
        c5 = ((fdata(ic,jc)-f0-hxc*c1-(hxc*(hxc-1.0))&
        *c2-hyc*c3-(hyc*(hyc-1.0))*c4)*(hxc*hyc))
        q = f0+dx0*(c1+dxb*c2+dy0*c5)+dy0*(c3+dyb*c4)
    end function quadri

    subroutine create_hist_vector( x, n, xhist, yhist )
        real,    intent(in)    :: x(:)         ! data
        integer, intent(in)    :: n            ! number of intervals
        real,    intent(inout) :: xhist(0:n-1) ! discretization of the values
        integer, intent(inout) :: yhist(n)     ! number of occurences
        integer :: i, j
        real    :: xmin, xmax, dx
        xmin  = minval(x)
        xmax  = maxval(x)
        xhist = 0.
        yhist = 0
        dx    = ( xmax + 1 - xmin )/n
        do i = 0, n-1
            xhist(i) = xmin + i*dx
        end do
        do i = 1, size(x)
            j = nint( (x(i) - xmin)/dx )+1
            if( j <= size(yhist) )then
                yhist(j) = yhist(j) + 1
            else
                yhist(size(yhist)) = yhist(size(yhist)) + 1
            endif
        end do
    end subroutine create_hist_vector

    ! Otsu's method
    ! the algorithm assumes that x contains two classes of numbers following bi-modal histogram (foreground and background)
    ! it then calculates the optimum threshold separating the two classes so that their combined spread (intra-class variance) is minimal
    subroutine otsu_thresh( n, x, thresh )
        integer, intent(in)    :: n
        real,    intent(in)    :: x(n)
        real,    intent(inout) :: thresh ! threshold for binarisation, in the old value range
        integer, parameter  :: MIN_VAL = 0, MAX_VAL = 255, NHIST = MAX_VAL-MIN_VAL+1
        integer             :: i, T, yhist(NHIST)
        real                :: q1, q2, m1, m2, sigma1, sigma2, sigma, sigma_next, sum1, sum2
        real                :: p(MIN_VAL:MAX_VAL), xhist(0:NHIST-1), x_copy(n), sc, old_range(2) ! scale factor and old pixel range
        x_copy = x
        ! scale vecor
        old_range(1) = minval(x_copy)
        old_range(2) = maxval(x_copy)
        if( .not. (old_range(2) > old_range(1)) )then
            ! a constant sample is one class: the threshold is the value itself, so x > thresh
            ! leaves everything in the background (the range scaling divided by zero before)
            thresh = old_range(1)
            return
        endif
        sc = (MAX_VAL - MIN_VAL)/(old_range(2) - old_range(1))
        x_copy(:) = sc * x_copy(:) + MIN_VAL - sc * old_range(1)
        p = 0.
        call create_hist_vector(x_copy, NHIST, xhist, yhist)
        do i = MIN_VAL, MAX_VAL
            p(i) = yhist(i+1)
        enddo
        p    = p / size(x_copy, dim = 1) ! normalise, it's a probability
        q1   = 0.
        q2   = sum(p)
        sum1 = 0.
        sum2 = 0.
        do i = MIN_VAL, MAX_VAL
            sum2 = sum2 + i * p(i)
        enddo
        sigma  = HUGE(sigma) ! initialisation, to get into the loop
        thresh = real(MIN_VAL) ! a two-valued input is already optimally split at the first bin,
                               ! so the loop below never assigns thresh
        do T = MIN_VAL, MAX_VAL - 1
          q1   = q1 + p(T)
          q2   = q2 - p(T)
          sum1 = sum1 + T*p(T)
          sum2 = sum2 - T*p(T)
          m1   = sum1/q1
          m2   = sum2/q2
          sigma1 = 0.
          if( T > MIN_VAL )then ! do not know if it is necessary
              do i = MIN_VAL, T
                  sigma1 = sigma1 + (i - m1)**2 * p(i)
              enddo
          else
              sigma1 = 0.
          endif
          sigma1 = sigma1 / q1
          sigma2 = 0.
          if( T < MAX_VAL - 1 )then
              do i = T + 1, MAX_VAL
                  sigma2 = sigma2 + (i - m2)**2 * p(i)
              enddo
          else
              sigma2 = 0.
          endif
          sigma2 = sigma2 / q2
          sigma_next = q1 * sigma1 + q2 * sigma2
          if( sigma_next < sigma .and. T > MIN_VAL )then
              thresh = T ! keep the minimum
              sigma  = sigma_next
          elseif( T == MIN_VAL )then
              sigma = sigma_next
          endif
        enddo
        ! T is the last bin of the lower class; bin T holds the values that round to T,
        ! i.e. [T-0.5, T+0.5), so the class boundary in value space is T+0.5
        thresh = (thresh + 0.5) / sc + old_range(1)
    end subroutine otsu_thresh

    ! Otsu's method, see above
    subroutine otsu_binarize(n, x, x_out, thresh)
        integer,        intent(in)              :: n
        real,           intent(inout)           :: x(n)
        real,           intent(inout)           :: x_out(n)
        real,           optional, intent(inout) :: thresh ! selected threshold for binarisation
        real :: threshold ! threshold for binarisation
        call otsu_thresh(n, x, threshold)
        where(x > threshold)
            x_out = 1.
        elsewhere
            x_out = 0.
        endwhere
        if(present(thresh)) thresh = threshold
    end subroutine otsu_binarize

    ! Otsu's method, see above
    subroutine otsu_mask(n, x, mask)
        integer, intent(in)    :: n
        real,    intent(inout) :: x(n)
        logical, intent(inout) :: mask(n)
        real :: threshold ! threshold for binarisation
        call otsu_thresh(n, x, threshold)
        where(x > threshold)
            mask = .true.
        elsewhere
            mask = .false.
        endwhere
    end subroutine otsu_mask

    function calc_score_thres( n, scores, npeaks ) result( t )
        integer, intent(in) :: n, npeaks
        real,    intent(in) :: scores(n)
        real    :: t, scores_sorted(n)
        integer :: i, cnt
        scores_sorted = scores
        call hpsort(scores_sorted) ! largest last
        t = 0.
        if( npeaks >= n )then
            t = scores_sorted(n)
        else 
            cnt = 0
            do i = n, 1, -1
                t   = scores_sorted(i)
                cnt = cnt + 1
                if( cnt == npeaks ) exit
            end do
        endif
    end function calc_score_thres

    !>   calculates the euclidean distance between one pixel and a list of other pixels.
    ! if which == 'max' then distance is the maximum value of the distance between
    !              the selected pixel and all the others
    ! if which == 'min' then distance is the minimum value of the distance between
    !              the selected pixel and all the others
    ! if which == 'sum' then distance is the sum of the distances between the
    !              selected pixel and all the others.
    function pixels_dist_int( px, vec, which, mask, location) result( dist )
        integer,           intent(in)            :: px(3)
        integer,           intent(in)            :: vec(:,:)
        character(len=*),  intent(in)            :: which
        logical,           intent(inout)         :: mask(:)
        integer,           optional, intent(out) :: location(1)
        real    :: dist
        integer :: i
        if(size(mask,1) .ne. size(vec, dim = 2)) write(logfhandle,*)'Error! Incompatible sizes mask and input vector; pixels_dist_int'
        if((any(mask .eqv. .false.)) .and. which .eq. 'sum') write(logfhandle,*) 'Attention! Not considering mask for sum; pixels_dist_int'
        select case(which)
        case('max')
            dist =  maxval(sqrt((real(px(1)-vec(1,:)))**2+(real(px(2)-vec(2,:)))**2+(real(px(3)-vec(3,:)))**2), mask)
            if(present(location)) location =  maxloc(sqrt((real(px(1)-vec(1,:)))**2+(real(px(2)-vec(2,:)))**2+(real(px(3)-vec(3,:)))**2), mask)
        case('min')
            !to calculation of the 'min' excluding the pixel itself, otherwise it d always be 0
            do i = 1, size(vec, dim = 2)
                if( px(1)==vec(1,i) .and. px(2)==vec(2,i) .and. px(3)==vec(3,i) )then
                    if(which .ne. 'sum') mask(i) = .false.
                endif
            enddo
            dist =  minval(sqrt((real(px(1)-vec(1,:)))**2+(real(px(2)-vec(2,:)))**2+(real(px(3)-vec(3,:)))**2), mask)
            if(present(location)) location =  minloc(sqrt((real(px(1)-vec(1,:)))**2+(real(px(2)-vec(2,:)))**2+(real(px(3)-vec(3,:)))**2), mask)
        case('sum')
            if(present(location))   write(logfhandle,*)'Error! Unsupported location parameter with sum mode; pixels_dist_int'
            dist =  sum   (sqrt((real(px(1)-vec(1,:)))**2+(real(px(2)-vec(2,:)))**2+(real(px(3)-vec(3,:)))**2))
        case DEFAULT
            call simple_exception('Unsupported pixels_dist kind: '//trim(which)//'; pixels_dist_int', 'simple_math.f90', __LINE__)
        end select
    end function pixels_dist_int

    function pixels_dist_real( px, vec, which, mask, location, keep_zero) result( dist )
        real,              intent(in)            :: px(3)
        real,              intent(in)            :: vec(:,:)
        character(len=*),  intent(in)            :: which
        logical,           intent(inout)         :: mask(:)
        integer,           optional, intent(out) :: location(1)
        logical,           optional, intent(in)  :: keep_zero ! when calculating min dist, let 0 be the output
        real    :: dist
        integer :: i
        logical :: kkeep_zero
        if( size(mask) /= size(vec, dim=2) )then
            write(logfhandle,*)'Error! Incompatible sizes mask and input vector; pixels_dist_real'
            print *, 'size(mask)      : ', size(mask)
            print *, 'size(vec, dim=2): ', size(vec, dim=2)
            stop
        endif
        if( any(mask .eqv. .false.) .and. which .eq. 'sum' ) write(logfhandle,*) 'Attention! Not considering mask for sum; pixels_dist_real'
        select case(which)
            case('max')
                dist =  maxval(sqrt((px(1)-vec(1,:))**2+(px(2)-vec(2,:))**2+(px(3)-vec(3,:))**2), mask)
                if(present(location)) location = maxloc(sqrt((px(1)-vec(1,:))**2+(px(2)-vec(2,:))**2+(px(3)-vec(3,:))**2), mask)
            case('min')
                kkeep_zero = .false. ! default
                if(present(keep_zero)) kkeep_zero = keep_zero
                if(.not. kkeep_zero ) then
                    ! to calculation of the 'min' excluding the pixel itself, otherwise it d always be 0
                    do i = 1, size(vec, dim = 2)
                        if(      abs(px(1)-vec(1,i)) < TINY .and. abs(px(2)-vec(2,i)) < TINY  &
                        &  .and. abs(px(3)-vec(3,i)) < TINY )then
                            mask(i) = .false.
                            exit
                        endif
                    enddo
                endif
                dist =  minval(sqrt((px(1)-vec(1,:))**2+(px(2)-vec(2,:))**2+(px(3)-vec(3,:))**2), mask)
                if(present(location)) location = minloc(sqrt((px(1)-vec(1,:))**2+(px(2)-vec(2,:))**2+(px(3)-vec(3,:))**2), mask)
            case('sum')
                if(present(location))   write(logfhandle,*)'Error! Unsupported location parameter with sum mode; pixels_dist_real'
                dist =  sum(sqrt((px(1)-vec(1,:))**2+(px(2)-vec(2,:))**2+(px(3)-vec(3,:))**2))
            case DEFAULT
                call simple_exception('Unsupported pixels_dist kind: '//trim(which)//'; pixels_dist_real', 'simple_math.f90', __LINE__)
        end select
    end function pixels_dist_real

    ! This subroutine stores in pos the indexes corresponding to
    ! the pixels with value > 0 in the binary matrix imat.
    subroutine get_pixel_pos(imat, pos)
        integer,              intent(in)                 :: imat(:,:,:)
        integer,              allocatable, intent(inout) :: pos(:,:)
        integer :: i, j, k, cnt
        integer :: s(3)
        if(allocated(pos)) deallocate(pos)
        s = shape(imat)
        allocate(pos(3,count(imat(:s(1),:s(2),:s(3)) > 0.5)), source = 0)
        cnt = 0
        do i = 1, s(1)
              do j = 1, s(2)
                  do k = 1, s(3)
                      if(imat(i,j,k) > 0.5) then
                          cnt = cnt + 1
                          pos(:3,cnt) = [i,j,k]
                      endif
                  enddo
              enddo
          enddo
      end subroutine get_pixel_pos

    ! helpers

    !>   for rounding to closest even
    elemental function round2even( val ) result( ev )
        real, intent(in) :: val            !< query value
        integer :: ev, rounded, remainer
        rounded = nint(val)
        remainer = nint(val-real(rounded))
        if( mod(rounded,2) == 0 )then
            ev = rounded
        else
            if( abs(real(rounded-1)-val) <= abs(real(rounded+1)-val) )then
                ev = rounded-1
            else
                ev = rounded+1
            endif
        endif
    end function round2even

    !>   for rounding to closest odd
    elemental function round2odd( val ) result( ev )
        real, intent(in) :: val          !< query value
        integer :: ev, rounded, remainer
        rounded = nint(val)
        remainer = nint(val-real(rounded))
        if( mod(rounded,2) /= 0 )then
            ev = rounded
        else
            if( abs(real(rounded-1)-val) <= abs(real(rounded+1)-val) )then
                ev = rounded-1
            else
                ev = rounded+1
            endif
        endif
    end function round2odd

    !>   4 shifting variables
    subroutine shft(a,b,c,d)
        real, intent(out)   :: a   !< new pos 1
        real, intent(inout) :: b,c !< pos 2 and 3
        real, intent(in)    :: d   !< pos4
        a = b
        b = c
        c = d
    end subroutine shft

    pure function nextPow2(v) result(w)
        integer, intent(in) :: v
        integer :: w
        w = v - 1
        w = IOR(w, ISHFT(w,-1))
        w = IOR(w, ISHFT(w,-2))
        w = IOR(w, ISHFT(w,-4))
        w = IOR(w, ISHFT(w,-8))
        w = IOR(w, ISHFT(w,-16))
        w = w + 1
    end function nextPow2

    ! GCD computes greatest common divisors
    pure function gcd (p,q)
        integer :: gcd
        integer, intent(in) :: p,q
        integer x,y
        x = abs ( p )
        y = abs ( q )
        do
            if ( x .gt. y ) then
                x = mod ( x , y )
                if ( x .eq. 0 ) exit
            else if ( x .lt. y ) then
                y = mod ( y , x )
                if ( y .eq. 0 ) exit
            end if
        end do
        gcd = max ( x , y )
    end function gcd

    ! LCM computes the least common multiple of integers P,Q
    pure integer function lcm( i, j )
        integer, intent( in ) :: i, j
        lcm = ( i * j ) / gcd( i, j )
    end function lcm

    !>   is for 2d rotation matrix generation
    pure subroutine rotmat2d( ang, mat )
        real, intent(in)  :: ang ! in degrees
        real, intent(out) :: mat(2,2)
        real :: ang_in_rad
        ang_in_rad = ang*pi/180.
        mat(1,1) = cos(ang_in_rad)
        mat(1,2) = sin(ang_in_rad)
        mat(2,1) = -mat(1,2)
        mat(2,2) = mat(1,1)
    end subroutine rotmat2d

    ! mathematical functions

    !>   Compute the cross product of 2 3D real vectors
    pure function cross_sp( a, b ) result( c )
        real, intent(in) :: a(3),b(3)
        real :: c(3)
        c(1) = a(2) * b(3) - a(3) * b(2)
        c(2) = a(3) * b(1) - a(1) * b(3)
        c(3) = a(1) * b(2) - a(2) * b(1)
    end function cross_sp

    !>   Compute the cross product of 2 3D double-precision vectors
    pure function cross_dp( a, b ) result( c )
        real(dp), intent(in) :: a(3),b(3)
        real(dp) :: c(3)
        c(1) = a(2) * b(3) - a(3) * b(2)
        c(2) = a(3) * b(1) - a(1) * b(3)
        c(3) = a(1) * b(2) - a(2) * b(1)
    end function cross_dp

    !>   rotating u by an angle theta around vector v, using Rodrigues rotation formula
    function rotate_vec( u, v, theta ) result(u_rot)
        real, intent(in) :: u(3), v(3), theta
        real :: u_rot(3), v_norm(3), cosval, sinval
        cosval = cos(theta)
        sinval = sin(theta)
        v_norm = v / sqrt(sum(v**2))
        u_rot  = u * cosval + cross(v_norm, u) * sinval + v_norm * sum(v_norm * u) * (1.-cosval)
    end function rotate_vec

    !>   given two points on the sphere, find N sample points on the great circle formed by two points
    function great_circle_samples( p1, p2, N ) result( points )
        real,    intent(in) :: p1(3), p2(3)
        integer, intent(in) :: N
        real    :: points(3, N), dt, t, u(3), w(3), v(3)
        integer :: k
        u  = p1/norm2(p1)
        w  = cross(p1, p2)
        v  = cross(u, w/norm2(w))
        dt = 2.*pi/N
        do k = 1, N
            t = (k - 1)*dt
            points(:, k) = u * cos(t) + v * sin(t)
        enddo
    end function great_circle_samples

    !>   sinc function
    function sinc( x ) result( r )
        real, intent(in) :: x       !< input (radians)
        real             :: r, arg
        if( abs(x) < 1e-8 ) then
            r = 1.
        else
            arg = pi*x
            r = sin(arg)/(arg)
        endif
    end function sinc

    !>   is a truncated Gaussian window function
    function gauwfun( x, alpha ) result( w )
        real, intent(in) :: x, alpha
        real             :: w, var
        var = alpha*2.
        w = 2.**(-(x/var)**2.)
    end function gauwfun

    real function gaussian1D( x, avg, sigma_sq )
        real, intent(in) ::   x, avg, sigma_sq
        gaussian1D = exp(-(x - avg)**2.0 / (2.0 * sigma_sq)) / sqrt(2. * PI * sigma_sq)
    end function gaussian1D

    real function gaussian2D( center_coords, x, y, xsigma, ysigma )
        real, intent(in) :: center_coords(2), x, y, xsigma, ysigma
        gaussian2D = exp( -((x - center_coords(1))**2.0 / (2.0 * xsigma * xsigma) +&
                            (y - center_coords(2))**2.0 / (2.0 * ysigma * ysigma)) )
    end function gaussian2D

    real function gaussian3D( center_coords, x, y, z, xsigma, ysigma, zsigma )
        real, intent(in) :: center_coords(3), x, y, z, xsigma, ysigma, zsigma
        gaussian3D = exp( -((x - center_coords(1))**2.0 / (2.0 * xsigma * xsigma) +&
                           &(y - center_coords(2))**2.0 / (2.0 * ysigma * ysigma) +&
                           &(z - center_coords(3))**2.0 / (2.0 * zsigma * zsigma)) )
    end function gaussian3D

    ! Savitzky-Golay filter

    ! Numerical Recipes ch14.8: smoothing by a local degree-m least-squares polynomial over nl+nr+1 points,
    ! which keeps features not much narrower than the window. y (size n) is filtered in place; the last
    ! nr points are left as they are and the window is truncated at the left edge.
    subroutine SavitzkyGolay_filter( n, y )
        integer, intent(in)    :: n
        real,    intent(inout) :: y(n)
        integer, parameter :: nl = 3  ! number of points to the left
        integer, parameter :: nr = 3  ! number of points to the right
        integer, parameter :: NP = 7  ! NP = nl+nr+1
        integer, parameter :: m  = 4  ! smoothing polynomial order
        real               :: ysave(n), c(NP)
        integer            :: i,j, index(NP)
        ysave = y
        ! seek shift index for given case nl, nr, m (see savgol).
        index(1)=0
        j=3
        do i=2, nl+1
            index(i)=i-j
            j=j+2
        end do
        j=2
        do i=nl+2, nl+nr+1
            index(i)=i-j
            j=j+2
        end do
        ! calculate Savitzky-Golay filter coefficients
        call savgol(nl+nr+1,0)
        ! Apply filter to input data
        do i=1, n-nr
            y(i)=0.
            do j=1, nl+nr+1
                !skip left points that do not exist
                if (i+index(j).gt.0) y(i) = y(i)+c(j)*ysave(i+index(j))
            end do
        enddo

        contains

            subroutine savgol(np_here,ld)
                integer, intent(in)  :: np_here, ld
                integer, parameter   :: MMAX = 6
                integer              :: icode,imj,ipj,j,k,kk,mm
                real                 :: fac,sum,a(MMAX+1,MMAX+1),a_fit(m+1,m+1),a_inv(m+1,m+1),b(MMAX+1)
                if(np_here.lt.nl+nr+1.or.nl.lt.0.or.nr.lt.0.or.ld.gt.m.or.m.gt.MMAX  &
                .or.nl+nr.lt.m) stop ' Bad args in savgol'
                do ipj=0,2*m        !Set up the normal equations of the desired leastsquares fit.
                    sum=0.
                    if(ipj.eq.0) sum=1.
                    do k=1,nr
                        sum=sum+float(k)**ipj
                    end do
                    do k=1,nl
                        sum=sum+float(-k)**ipj
                    end do
                    mm=min(ipj,2*m-ipj)
                    do imj=-mm,mm,2
                        a(1+(ipj+imj)/2,1+(ipj-imj)/2)=sum
                    end do
                end do
                a_fit = a(1:m+1,1:m+1)
                call matinv(a_fit, a_inv, m+1, icode)    !Solve with LAPACK LU factorization.
                if(icode /= 0) stop ' Singular matrix in savgol'
                do j=1,m+1
                    b(j)=0.
                end do
                b(ld+1)=1.      !Right-hand side vector is unit vector, depending on which derivative we want.
                b(1:m+1)=a_inv(1:m+1,ld+1)
                do kk=1,np_here                    !Zero the output array (it may be bigger than the number
                    c(kk)=0.                         !of coefficients).
                end do
                do k=-nl,nr                        !Each Savitzky-Golay coefficient is the dot product
                    sum=b(1)                         !of powers of an integer with the inverse matrix row.
                    fac=1.
                    do mm=1,m
                        fac=fac*k
                        sum=sum+b(mm+1)*fac
                    end do
                    kk=mod(np_here-k,np_here)+1                !Store in wrap-around order.
                    c(kk)=sum
                end do
            end subroutine savgol

    end subroutine SavitzkyGolay_filter

    !> Sub-sample offset of a peak from three equally spaced samples @p alpha, @p beta (the centre)
    !! and @p gamma: the vertex of the parabola through them, in samples from the centre; 0 when the
    !! three are collinear. The caller decides that the centre is the peak.
    pure real function parabolic_peak_offset( alpha, beta, gamma ) result( offset )
        real, intent(in) :: alpha, beta, gamma
        real :: denom
        offset = 0.
        denom  = alpha + gamma - 2. * beta
        if( abs(denom) < TINY ) return
        offset = 0.5 * (alpha - gamma) / denom
    end function parabolic_peak_offset

end module simple_math
