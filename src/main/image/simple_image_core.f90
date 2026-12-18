!@descr: core image functionality, such as constructors/object lifecycle
submodule (simple_image) simple_image_core
implicit none
#include "simple_local_flags.inc"

contains

    !========================================
    ! Constructors / lifecycle
    !========================================

    ! fft_measure: plans by measurement (FFTW_MEASURE under FFTW_MEASURE_TIME_LIMIT) instead of the
    ! estimate heuristic; for large, repeated transforms. The trial transforms clobber the buffer,
    ! which is zeroed again after planning, and the plan's wisdom serves every later plan of the
    ! same problem (size, threads, alignment) in this process. fft_nthreads: the team of a volume's
    ! transforms, the threads of a 2D image's plan
    module subroutine new( self, ldim, smpd, wthreads, fft_nthreads, fft_measure )
        class(image),      intent(inout) :: self
        integer,           intent(in)    :: ldim(3)
        real,              intent(in)    :: smpd
        logical, optional, intent(in)    :: wthreads
        integer, optional, intent(in)    :: fft_nthreads
        logical, optional, intent(in)    :: fft_measure
        integer(kind=c_int) :: planner_flags
        integer             :: i, plan_nthreads, nthr_plan2d
        logical             :: do_allocate, l_measure
        ! we need to be clever about allocation (because it is costly)
        if( self%existence )then
            if( any(self%ldim /= ldim) )then
                do_allocate = .true.
                call self%kill()
            else
                do_allocate = .false.
                !$omp critical
                call destroy_plans(self)
                !$omp end critical
            endif
        else
            do_allocate = .true.
        endif
        plan_nthreads = nthr_glob
        if( present(fft_nthreads) ) plan_nthreads = max(1, fft_nthreads)
        l_measure = .false.
        if( present(fft_measure) ) l_measure = fft_measure
        planner_flags = FFTW_ESTIMATE
        if( l_measure ) planner_flags = FFTW_MEASURE
        self%wthreads = .true.
        if( present(wthreads) ) self%wthreads = wthreads
        self%wthreads = self%wthreads .and. plan_nthreads > 1
        self%fft_nthr = 1
        if( self%wthreads ) self%fft_nthr = plan_nthreads
        nthr_plan2d = 1
        if( self%wthreads .and. any(ldim >= 200) ) nthr_plan2d = plan_nthreads
        self%ldim = ldim
        self%smpd = smpd
        ! Make Fourier iterator
        call self%fit%new(ldim, smpd)
        ! Work out dimensions of the complex array
        self%array_shape(1)   = fdim(self%ldim(1))
        self%array_shape(2:3) = self%ldim(2:3)
        self%nc = int(product(self%array_shape)) ! # components
        if( do_allocate )then
            ! Letting FFTW do the allocation in C ensures that we will be using aligned memory
            self%p = fftwf_alloc_complex(int(product(self%array_shape),c_size_t))
            ! Set up the complex array which will point at the allocated memory
            call c_f_pointer(self%p,self%cmat,self%array_shape)
            ! Work out the shape of the real array
            self%array_shape(1) = 2*(self%array_shape(1))
            ! Set up the real array
            call c_f_pointer(self%p,self%rmat,self%array_shape)
        endif
        ! put back the shape of the complex array
        self%array_shape(1) = fdim(self%ldim(1))
        ! init
        self%rmat = 0.
        self%ft   = .false.
        !$omp critical
        if( l_measure ) call fftwf_set_timelimit(FFTW_MEASURE_TIME_LIMIT)
        call make_plans(self, planner_flags, nthr_plan2d)
        if( l_measure ) call fftwf_set_timelimit(FFTW_NO_TIME_LIMIT)
        !$omp end critical
        ! a measured plan ran trial transforms on the buffer
        if( l_measure ) self%rmat = 0.
        ! set shift constant (shconst)
        do i=1,3
            if( self%ldim(i) == 1 )then
                self%shconst(i) = 0.
                cycle
            endif
            ! 2 pi/n, an odd box included (the same bits as pi/(n/2) for an even one)
            self%shconst(i) = PI/(real(self%ldim(i))/2.)
        end do
        self%existence = .true.
    end subroutine new

    ! a volume's plans are single-threaded whatever its team, so only a 2D image is planned again
    module subroutine set_wthreads( self, wthreads )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: wthreads
        if( self%wthreads .eqv. wthreads ) return
        self%wthreads = wthreads
        self%wthreads = self%wthreads .and. nthr_glob > 1
        self%fft_nthr = 1
        if( self%wthreads ) self%fft_nthr = nthr_glob
        if( self%ldim(3) > 1 ) return
        !$omp critical
        call destroy_plans(self)
        call make_plans(self, FFTW_ESTIMATE, self%fft_nthr)
        !$omp end critical
    end subroutine set_wthreads

    ! The plans, made inside the caller's critical section. A volume's are a plane's 2D transform and the 1D
    ! transforms of one row's z-lines, single-threaded and unaligned so that any plane and any row may run them: the
    ! team runs them on disjoint planes and rows, and the bits do not depend on its size. A 2D image's is one plan on
    ! nthr2d threads
    subroutine make_plans( self, planner_flags, nthr2d )
        class(image),        intent(inout) :: self
        integer(kind=c_int), intent(in)    :: planner_flags
        integer,             intent(in)    :: nthr2d
        complex(kind=c_float_complex), pointer :: cview(:,:,:)
        type(fftwf_iodim)   :: zline(1), row(1)
        integer(kind=c_int) :: rc, flags, nplane
        if( self%ldim(3) > 1 )then
            flags  = ior(planner_flags, FFTW_UNALIGNED)
            nplane = int(self%array_shape(1) * self%array_shape(2), c_int)
            self%plan_fwd = fftwf_plan_dft_r2c_2d(self%ldim(2), self%ldim(1), self%rmat, self%cmat, flags)
            self%plan_bwd = fftwf_plan_dft_c2r_2d(self%ldim(2), self%ldim(1), self%cmat, self%rmat, flags)
            zline(1) = fftwf_iodim(int(self%ldim(3), c_int), nplane, nplane)
            row(1)   = fftwf_iodim(int(self%array_shape(1), c_int), 1_c_int, 1_c_int)
            cview => self%cmat
            self%plan_fwd_line = fftwf_plan_guru_dft(1_c_int, zline, 1_c_int, row, self%cmat, cview, FFTW_FORWARD,  flags)
            self%plan_bwd_line = fftwf_plan_guru_dft(1_c_int, zline, 1_c_int, row, self%cmat, cview, FFTW_BACKWARD, flags)
        else
            if( nthr2d > 1 )then
                rc = fftwf_init_threads()
                call fftwf_plan_with_nthreads(nthr2d)
            endif
            self%plan_fwd = fftwf_plan_dft_r2c_2d(self%ldim(2), self%ldim(1), self%rmat, self%cmat, planner_flags)
            self%plan_bwd = fftwf_plan_dft_c2r_2d(self%ldim(2), self%ldim(1), self%cmat, self%rmat, planner_flags)
            ! later plans are single-threaded
            if( nthr2d > 1 ) call fftwf_plan_with_nthreads(1)
        endif
    end subroutine make_plans

    ! inside the caller's critical section
    subroutine destroy_plans( self )
        class(image), intent(inout) :: self
        call fftwf_destroy_plan(self%plan_fwd)
        call fftwf_destroy_plan(self%plan_bwd)
        if( self%ldim(3) > 1 )then
            call fftwf_destroy_plan(self%plan_fwd_line)
            call fftwf_destroy_plan(self%plan_bwd_line)
            self%plan_fwd_line = c_null_ptr
            self%plan_bwd_line = c_null_ptr
        endif
    end subroutine destroy_plans

    module subroutine kill( self )
        class(image), intent(inout) :: self
        if( self%existence )then
            call fftwf_free(self%p)
            self%rmat=>null()
            self%cmat=>null()
            !$omp critical
            call destroy_plans(self)
            !$omp end critical
            call self%fit%reset
            self%existence = .false.
        endif
    end subroutine kill

    !========================================
    ! Copy / clone
    !========================================

    module subroutine copy( self, self_in )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self_in
        call self%new(self_in%ldim, self_in%smpd, wthreads=self_in%wthreads)
        self%rmat = self_in%rmat
        self%ft   = self_in%ft
    end subroutine copy

    module subroutine copy_fast( self, self_in )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self_in
        if( self%wthreads )then
            !$omp parallel workshare
            self%rmat = self_in%rmat
            !$omp end parallel workshare
        else
            self%rmat = self_in%rmat
        endif
        self%ft = self_in%ft
    end subroutine copy_fast

    !========================================
    ! Shape / generator helpers
    !========================================

    module subroutine disc_img( self, ldim, smpd, radius, npix )
        class(image),      intent(inout) :: self
        integer,           intent(in)    :: ldim(3)
        real,              intent(in)    :: smpd, radius
        integer, optional, intent(inout) :: npix
        call self%new(ldim, smpd)
        call self%cendist
        ! logical dimensions only: cendist leaves the Fourier padding columns with a
        ! partial distance, which used to put them inside the disc and into npix
        where(self%rmat(:ldim(1),:ldim(2),:ldim(3)) <= radius)
            self%rmat(:ldim(1),:ldim(2),:ldim(3)) = 1.
        else where
            self%rmat(:ldim(1),:ldim(2),:ldim(3)) = 0.
        end where
        if( present(npix) ) npix = count(self%rmat(:ldim(1),:ldim(2),:ldim(3)) > 0.5)
    end subroutine disc_img

    module subroutine disc_lmsk( self, ldim, smpd, radius, lmsk, npix )
        class(image),         intent(inout) :: self
        integer,              intent(in)    :: ldim(3)
        real,                 intent(in)    :: smpd, radius
        logical, allocatable, intent(out)   :: lmsk(:,:,:)
        integer, optional,    intent(inout) :: npix
        call self%new(ldim, smpd)
        call self%cendist
        if( allocated(lmsk) ) deallocate(lmsk)
        allocate(lmsk(ldim(1),ldim(2),ldim(3)))
        where(self%rmat(:ldim(1),:ldim(2),:ldim(3)) <= radius)
            self%rmat(:ldim(1),:ldim(2),:ldim(3)) = 1.
            lmsk = .true.
        else where
            self%rmat(:ldim(1),:ldim(2),:ldim(3)) = 0.
            lmsk = .false.
        end where
        if( present(npix) ) npix = count(lmsk)
    end subroutine disc_lmsk

    module subroutine ring( self, ldim, smpd, outer_radius, inner_radius, npix )
        class(image),      intent(inout) :: self
        integer,           intent(in)    :: ldim(3)
        real,              intent(in)    :: smpd, outer_radius, inner_radius
        integer, optional, intent(inout) :: npix
        call self%new(ldim, smpd)
        call self%cendist
        where(self%rmat(:ldim(1),:ldim(2),:ldim(3)) <= outer_radius .and. self%rmat(:ldim(1),:ldim(2),:ldim(3)) >= inner_radius )
            self%rmat(:ldim(1),:ldim(2),:ldim(3)) = 1.
        else where
            self%rmat(:ldim(1),:ldim(2),:ldim(3)) = 0.
        end where
        if( present(npix) ) npix = count(self%rmat(:ldim(1),:ldim(2),:ldim(3)) > 0.5)
    end subroutine ring

    module subroutine soft_ring( self, ldim, smpd, radius )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: ldim(3)
        real,         intent(in)    :: smpd
        real,         intent(in)    :: radius ! in pixels
        real, parameter :: K     = 2.0
        real, parameter :: THETA = 2.0
        real    :: d,km1,mode,val,scale
        integer :: c(3),i,j,l
        call self%new(ldim, smpd)
        c     = nint(real(self%ldim)/2.)+1
        km1   = K-1.
        mode  = km1 * THETA
        val   = mode**km1 * exp(-mode/THETA)
        scale = 1./val
        do l=1,self%ldim(3)
            do j=1,self%ldim(2)
                do i=1,self%ldim(1)
                    d = hyp(i-c(1),j-c(2),l-c(3))
                    if( d > radius )then
                        val = 0.
                    else
                        d   = 20. * (radius - d) / radius
                        val = max(0.,min(1.0,scale * (d**km1 * exp(-d/THETA))))
                    endif
                    self%rmat(i,j,l) = val
                enddo
            enddo
        enddo
    end subroutine soft_ring

    module subroutine disc_sideview( self, ldim, smpd, radius )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: ldim(3)
        real,         intent(in)    :: smpd
        real,         intent(in)    :: radius ! in pixels
        integer, parameter :: B = 3
        real    :: t,d
        integer :: c(3),i,j,h,f
        if( ldim(3) > 1 ) THROW_HARD('2D only; membrane')
        call self%new(ldim, smpd)
        c = nint(real(self%ldim)/2.)+1
        ! central line
        j = c(2)
        do i = 1,self%ldim(1)
            h = i-c(1)
            d = real(abs(h))
            if( d >= radius )then
                if( d > radius+real(B) )then
                    self%rmat(i,j,1) = 0.
                else
                    ! horizontal soft cosine edge
                    d = (d-radius)/real(B)
                    self%rmat(i,j,1) = 2.*sqrt(radius-0.25)*max(0.,cos(d*PIO2))
                endif
            else
                self%rmat(i,j,1) = self%rmat(i,j,1) + 2.*sqrt(radius**2-real(h**2))
            endif
        enddo
        ! thickness taken as ~40Angs, soft edge excluded
        t = 40./self%smpd
        f = floor(t/2.)
        do j = c(2)-f-B,c(2)+f+B
            if( j == c(2) ) cycle
            if( (j >= c(2)-f) .and. (j <= c(2)+f) )then
                self%rmat(:,j,1) = self%rmat(:,c(2),1)
            else
                ! vertical soft edge
                d = (real( abs(j-c(2)) - f)) / real(B)
                self%rmat(:,j,1) = self%rmat(:,c(2),1) * max(0.,cos(d*PIO2))
            endif
        enddo
        self%rmat = self%rmat / maxval(self%rmat(1:self%ldim(1),c(2),1))
    end subroutine disc_sideview

    module subroutine cylinder( self, ldim, smpd, height, radius )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: ldim(3)
        real,         intent(in)    :: smpd, height, radius
        real    :: rsq,radiussq
        integer :: icenter(3),i,j,k
        call self%new(ldim, smpd)
        icenter  = nint(real(self%ldim/2.))+1
        radiussq = radius**2
        do k = 1,self%ldim(3)
            if( real(abs(k-icenter(3))) > height/2. ) cycle
            do j = 1,self%ldim(2)
                do i = 1,self%ldim(1)
                    rsq = (i-icenter(1))**2 + (j-icenter(2))**2
                    if( rsq < radiussq ) self%rmat(i,j,k) = 1
                enddo
            enddo
        enddo
    end subroutine cylinder

end submodule simple_image_core
