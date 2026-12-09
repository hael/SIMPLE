!@descr: operations on images not fitting elsewhere: noise, zero, background, CTF division etc.
submodule (simple_image) simple_image_ops
implicit none
#include "simple_local_flags.inc"

contains

    !===========================
    ! Insertions
    !===========================

    !> \brief insert  inserts a box*box particle image into a micrograph
    module subroutine insert( self_in, coord, self_out )
        class(image), intent(in)    :: self_in
        integer,      intent(in)    :: coord(2)
        type(image),  intent(inout) :: self_out
        integer :: xllim, xulim, yllim, yulim
        if( self_in%ldim(3) > 1 )       THROW_HARD('only 4 2D images; insert')
        if( self_in%is_ft() )           THROW_HARD('only 4 real images; insert')
        if( .not. self_in%even_dims() ) THROW_HARD('only 4 even particle dims; insert')
        if( self_out%exists() )then
            if( self_out%ldim(3) > 1 )  THROW_HARD('only 4 2D images; insert')
            if( self_out%is_ft() )      THROW_HARD('only 4 real images; insert')
            if( self_out%ldim(1) > self_in%ldim(1) .and. self_out%ldim(2) > self_in%ldim(2) .and. self_out%ldim(3) == 1 )then
                ! The particle footprint is coord-half:coord+half-1.  Check
                ! those exact bounds so the final two valid centre positions
                ! are not rejected.
                if( (coord(1)-self_in%ldim(1)/2 < 1 .or. &
                     coord(1)+self_in%ldim(1)/2-1 > self_out%ldim(1)) .or. &
                    (coord(2)-self_in%ldim(2)/2 < 1 .or. &
                     coord(2)+self_in%ldim(2)/2-1 > self_out%ldim(2)) )then
                    THROW_HARD('particle outside micrograph area; insert')
                endif
            else
                THROW_HARD('micrograph needs to have dimensions larger than the particle; insert')
            endif
        else
            THROW_HARD('micrograph (self_out) does not exist; insert')
        endif
        ! set range
        xllim = coord(1)-self_in%ldim(1)/2
        xulim = coord(1)+self_in%ldim(1)/2-1
        yllim = coord(2)-self_in%ldim(2)/2
        yulim = coord(2)+self_in%ldim(2)/2-1
        ! insert particle image matrix into micrograph image matrix
        self_out%rmat(xllim:xulim,yllim:yulim,1) = self_in%rmat(1:self_in%ldim(1),1:self_in%ldim(2),1)
    end subroutine insert

    ! inserts the low-resolution information from one image into another
    module subroutine insert_lowres( self, self2insert, find )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self2insert
        integer,      intent(in)    :: find
        integer :: lims(3,2), phys(3), h, k, l, sh
        complex :: comp
        if( .not. self%ft        ) THROW_HARD('image to be modified assumed to be FTed; insert_lowres')
        if( .not. self2insert%ft ) THROW_HARD('image to insert assumed to be FTed; insert_lowres')
        lims = self%fit%loop_lims(2)
        !$omp parallel do collapse(3) default(shared) private(h,k,l,sh,phys,comp)&
        !$omp schedule(static) proc_bind(close)
        do h=lims(1,1),lims(1,2)
            do k=lims(2,1),lims(2,2)
                do l=lims(3,1),lims(3,2)
                    ! find shell
                    sh = nint(hyp(h,k,l))
                    if( sh <= find )then
                        ! insert component
                        phys = self%comp_addr_phys(h,k,l)
                        comp = self2insert%get_fcomp([h,k,l],phys)
                        call self%set_fcomp([h,k,l],phys,comp)
                    endif
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine insert_lowres

    ! inserts the low-resolution information from one image into another
    module subroutine insert_lowres_serial( self, self2insert, find )
        class(image), intent(inout) :: self
        class(image), intent(in)    :: self2insert
        integer,      intent(in)    :: find
        integer :: lims(3,2), phys(3), h, k, l, sh
        complex :: comp
        if( .not. self%ft        ) THROW_HARD('image to be modified assumed to be FTed; insert_lowres')
        if( .not. self2insert%ft ) THROW_HARD('image to insert assumed to be FTed; insert_lowres')
        lims = self%fit%loop_lims(2)
        do h=lims(1,1),lims(1,2)
            do k=lims(2,1),lims(2,2)
                do l=lims(3,1),lims(3,2)
                    ! find shell
                    sh = nint(hyp(h,k,l))
                    if( sh <= find )then
                        ! insert component
                        phys = self%comp_addr_phys(h,k,l)
                        comp = self2insert%get_fcomp([h,k,l],phys)
                        call self%set_fcomp([h,k,l],phys,comp)
                    endif
                end do
            end do
        end do
    end subroutine insert_lowres_serial

    !===========================
    ! Noise
    !===========================

    module subroutine ran( self, b )
        class(image),   intent(inout) :: self
        real, optional, intent(in)    :: b ! support upper bound, defaults to 1
        integer :: i, j, k
        do k=1,self%ldim(3)
            do j=1,self%ldim(2)
                do i=1,self%ldim(1)
                    self%rmat(i,j,k) = ran3()
                end do
            end do
        end do
        self%ft = .false.
        call self%zero_padding
        if( present(b) ) self%rmat = self%rmat * b
    end subroutine ran

    module subroutine gauran( self, mean, sdev )
        class(image), intent(inout) :: self
        real,         intent(in)    :: mean, sdev
        integer :: i, j, k
        do k=1,self%ldim(3)
            do j=1,self%ldim(2)
                do i=1,self%ldim(1)
                    self%rmat(i,j,k) = gasdev( mean, sdev )
                end do
            end do
        end do
        self%ft = .false.
        call self%zero_padding
    end subroutine gauran

    module subroutine add_gauran( self, snr )
        class(image), intent(inout) :: self
        real,         intent(in)    :: snr
        real    :: sdev_noise, var
        integer :: i, j, k
        var = self%variance()
        if( var > TINY )then
            sdev_noise = sqrt(var/snr)
        else
            THROW_HARD('variance of image is zero')
        endif
        do i=1,self%ldim(1)
            do j=1,self%ldim(2)
                do k=1,self%ldim(3)
                    self%rmat(i,j,k) = self%rmat(i,j,k) + gasdev(0., sdev_noise)
                end do
            end do
        end do
    end subroutine add_gauran

    module subroutine salt_n_pepper( self, pos )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: pos(:,:)
        integer :: ipix, jpix
        if( .not. self%is_2d() ) THROW_HARD('only for 2D images; salt_n_pepper')
        call self%norm_minmax
        do ipix=1,self%ldim(1)
            do jpix=1,self%ldim(2)
                if( pos(ipix,jpix) )then
                    if( ran3() < 0.5 )then
                        self%rmat(ipix,jpix,1) = 0.
                    else
                        self%rmat(ipix,jpix,1) = 1.
                    endif
                endif
            end do
        end do
    end subroutine salt_n_pepper

    !===========================
    ! Background
    !===========================

    !>  Estimates background from gaussian filtered image, for micrographs
    module subroutine estimate_background( self, freq, backgr, mode )
        class(image),     intent(in)    :: self
        real,             intent(in)    :: freq
        class(image),     intent(inout) :: backgr
        character(len=*), intent(in)    :: mode
        real,    parameter :: PADDING = sqrt(2.)
        integer, parameter :: CS_DIM  = 1024
        type(image) :: img_pad, msk
        real        :: smpd_bin
        integer     :: ldim_pd(3), ldim_bin(3), ldim_cs(3), bin_dim
        integer     :: i,j,is,js,ie,je, binning
        if( self%ft )      THROW_HARD('Real space only!, estimate_background')
        if( self%is_3d() ) THROW_HARD('2D images only!, estimate_background')
        select case(trim(mode))
            case('cryosparc','cs')
                ! produces backround of shape CS_DIM x CS_DIM
                ! bin micrograph
                ldim_cs = [CS_DIM, CS_DIM,1]
                bin_dim = 2**ceiling( log(real(maxval(self%ldim))) / log(2.0) )
                binning = ceiling(real(bin_dim) / real(CS_DIM))
                ldim_bin(1:2) = nint(self%ldim(1:2) / real(binning))
                ldim_bin(3)   = 1
                smpd_bin      = self%smpd * real(binning)
                call backgr%new(ldim_bin, smpd_bin)
                !$omp parallel do private(i,j,is,ie,js,je) proc_bind(close) collapse(2) default(shared)
                do j = 1,ldim_bin(2)
                    do i = 1,ldim_bin(1)
                        is = (i-1)*binning + 1
                        ie = i*binning
                        js = (j-1)*binning + 1
                        je = j*binning
                        backgr%rmat(i,j,1) = sum(self%rmat(is:ie,js:je,1))
                    enddo
                enddo
                !$omp end parallel do
                ! low-pass padded mic & crop
                ldim_pd = [2*CS_DIM, 2*CS_DIM, 1]
                call img_pad%new(ldim_pd, smpd_bin)
                call backgr%pad(img_pad)
                call img_pad%fft
                call img_pad%bpgau2D(0., 2.*freq)
                call img_pad%ifft
                call img_pad%clip(backgr)
                ! low pass padded mask & crop
                call msk%new(ldim_cs,smpd_bin)
                msk = 1.
                call msk%pad(img_pad)
                call img_pad%fft
                call img_pad%bpgau2D(0., 2.*freq)
                call img_pad%ifft
                call img_pad%clip(msk)
                ! correct for padding
                !$omp parallel workshare proc_bind(close)
                where( msk%rmat(1:ldim_cs(1),1:ldim_cs(2),1) > TINY )
                    backgr%rmat(1:ldim_cs(1),1:ldim_cs(2),1) = &
                        &backgr%rmat(1:ldim_cs(1),1:ldim_cs(2),1) / msk%rmat(1:ldim_cs(1),1:ldim_cs(2),1)
                else where
                    backgr%rmat(1:ldim_cs(1),1:ldim_cs(2),1) = 0.
                end where
                !$omp end parallel workshare
            case DEFAULT
                ! produces backround of shape self%ldim
                ! padded dimensions
                ldim_pd(1:2) = nint(PADDING*real(self%ldim(1:2)))
                ldim_pd(1:2) = find_larger_magic_box(ldim_pd(1:2))
                ldim_pd(3)   = 1
                ! low-pass padded mic & crop
                call backgr%copy(self)
                call img_pad%new(ldim_pd, self%smpd)
                call backgr%pad(img_pad)
                call img_pad%fft
                call img_pad%bpgau2D(0.,freq)
                call img_pad%ifft
                call img_pad%clip(backgr)
                ! low pass padded mask & crop
                call msk%new(self%ldim, self%smpd)
                msk = 1.
                call msk%pad(img_pad)
                call img_pad%fft
                call img_pad%bpgau2D(0.,freq)
                call img_pad%ifft
                call img_pad%clip(msk)
                ! correct for padding
                !$omp parallel workshare proc_bind(close)
                where( msk%rmat(1:self%ldim(1),1:self%ldim(2),1) > TINY )
                    backgr%rmat(1:self%ldim(1),1:self%ldim(2),1) = &
                        &backgr%rmat(1:self%ldim(1),1:self%ldim(2),1) / msk%rmat(1:self%ldim(1),1:self%ldim(2),1)
                else where
                    backgr%rmat(1:self%ldim(1),1:self%ldim(2),1) = 0.
                end where
                !$omp end parallel workshare
        end select
        call img_pad%kill
        call msk%kill
    end subroutine estimate_background

    module subroutine subtr_backgr( self, lp )
        class(image), intent(inout) :: self
        real,         intent(in)    :: lp
        type(image) :: tmp
        integer     :: winsz
        call tmp%copy(self)
        winsz = nint(real(self%ldim(1)/2)*self%smpd / lp / sqrt(2.))
        call tmp%real_space_filter(winsz, 'average')
        self%rmat = self%rmat - tmp%rmat
        call tmp%kill()
    end subroutine subtr_backgr

    !>  subtracts background linear ramp including mean
    module subroutine subtr_backgr_ramp( self, lmsk )
        class(image), intent(inout) :: self
        logical,      intent(in)    :: lmsk(self%ldim(1),self%ldim(2),self%ldim(3))
        real, allocatable :: xyz(:,:)
        real    :: A,B,C,D
        integer :: cen(2),i,j,npix
        logical :: err
        if( self%ft )      THROW_HARD('Real space only!, subtr_backr_ramp')
        if( self%is_3d() ) THROW_HARD('2D images only!, subtr_backr_ramp')
        npix = product(self%ldim) - count(lmsk)
        if( npix < 2 ) return
        allocate(xyz(npix,3))
        cen  = self%ldim(1:2)/2 + 1
        npix = 0
        do j = 1,self%ldim(2)
            do i = 1,self%ldim(1)
                if( lmsk(i,j,1) ) cycle
                npix = npix + 1
                xyz(npix,:) = [real(i-cen(1)), real(j-cen(2)), self%rmat(i,j,1)]
            enddo
        enddo
        call fit_lsq_plane(npix, xyz, A,B,C, err)
        if( err ) return
        do j = 1,self%ldim(2)
            D = B*real(j-cen(2)) + C
            do i = 1,self%ldim(1)
                self%rmat(i,j,1) = self%rmat(i,j,1) - (D + A*real(i-cen(1)))
            enddo
        enddo
    end subroutine subtr_backgr_ramp

    !>  Subtracts background, for micrographs
    module subroutine subtract_background( self, freq, mode )
        class(image),               intent(inout) :: self
        real,                       intent(in)    :: freq
        character(len=*), optional, intent(in)    :: mode
        integer, parameter :: CS_DIM = 1024
        type(image)           :: tmpimg
        character(len=STDLEN) :: cmode
        if( self%ft )      THROW_HARD('Real space only!, subtract_background')
        if( self%is_3d() ) THROW_HARD('2D images only!, subtract_background')
        cmode = trim(NIL)
        if( present(mode) ) cmode = mode
        call self%estimate_background(freq, tmpimg, cmode)
        select case(trim(mode))
            case('cryosparc','cs')
                call tmpimg%upsample_square_background(self%ldim(1:2))
            case DEFAULT
                ! all done
        end select
        !$omp parallel workshare proc_bind(close)
        self%rmat = self%rmat - tmpimg%rmat
        !$omp end parallel workshare
        call tmpimg%kill
    end subroutine subtract_background

    module subroutine upsample_square_background( self, ldim )
        class(image), intent(inout) :: self
        integer,      intent(in)    :: ldim(2)
        type(image) :: upsampled
        integer     :: i,j,fx,fy,fpx,fpy
        real        :: scales(2), scale, x,y, dx,dy,b
        if( ldim(1) /= ldim(2) ) THROW_HARD('Unsupported dimensions!')
        scales = real(self%ldim(1:2)) / real(ldim(1:2))
        scale  = product(scales)
        call upsampled%new([ldim(1), ldim(2), 1], self%smpd/scales(1), wthreads=self%wthreads)
        !$omp parallel do default(shared) collapse(2) proc_bind(close)&
        !$omp private(i,j,x,y,fx,fy,fpx,fpy,dx,dy,b)
        do j = 1,ldim(1)
            do i = 1,ldim(2)
                x   = (real(i-1) * scales(1)) + 1.
                y   = (real(j-1) * scales(2)) + 1.
                fx  = floor(x)
                fy  = floor(y)
                if( fx == self%ldim(1) )then
                    fpx = fx-1
                else
                    fpx = fx+1
                endif
                if( fy == self%ldim(2) )then
                    fpy = fy-1
                else
                    fpy = fy+1
                endif
                dx = x - real(fx)
                dy = y - real(fy)
                b =     self%rmat(fx, fy, 1) * (1.-dx) * (1.-dy)
                b = b + self%rmat(fpx,fy, 1) *     dx  * (1.-dy)
                b = b + self%rmat(fx, fpy,1) * (1.-dx) * dy
                b = b + self%rmat(fpx,fpy,1) *     dx  * dy
                upsampled%rmat(i,j,1) = b * scale
            enddo
        enddo
        !$omp end parallel do
        call self%copy(upsampled)
        call upsampled%kill
    end subroutine upsample_square_background

    ! Upsamples the gain twice in real space (gain 4K, frame 8K)
    module subroutine upsample_gain( self_up, self_down)
        class(image), intent(inout) :: self_up
        class(image), intent(in)    :: self_down
        integer :: i,j,ii,jj
        !$omp parallel do default(shared) private(i,j,ii,jj) proc_bind(close) schedule(static) collapse(2)
        do j = 1,self_up%ldim(2)
            do i = 1,self_up%ldim(1)
                jj = floor(real(j-1)/2.)+1
                ii = floor(real(i-1)/2.)+1
                self_up%rmat(i,j,1) = self_down%rmat(ii,jj,1)
            enddo
        enddo
        !$omp end parallel do
    end subroutine upsample_gain

    ! Downsamples the gain twice in real space (gain 8K, frame 4K)
    module subroutine downsample_gain( self_down, self_up)
        class(image), intent(inout) :: self_down
        class(image), intent(in)    :: self_up
        integer :: i,j,ii,jj
        !$omp parallel do default(shared) private(i,j,ii,jj) proc_bind(close) schedule(static) collapse(2)
        do j = 1,self_down%ldim(2)
            do i = 1,self_down%ldim(1)
                jj  = 2*(j-1) + 1
                ii  = 2*(i-1) + 1
                self_down%rmat(i,j,1) = sum(self_up%rmat(ii:ii+1,jj:jj+1,1))
            enddo
        enddo
        !$omp end parallel do
    end subroutine downsample_gain

    !===========================
    ! Arithmetics
    !===========================

    module subroutine remove_neg( self )
        class(image), intent(inout) :: self
        real :: minv
        minv = minval(self%rmat(:self%ldim(1),:self%ldim(2),:self%ldim(3)))
        if( minv < 0. ) self%rmat(:self%ldim(1),:self%ldim(2),:self%ldim(3)) =&
            &self%rmat(:self%ldim(1),:self%ldim(2),:self%ldim(3)) + abs(minv)
    end subroutine remove_neg

    module subroutine neg( self )
        class(image), intent(inout) :: self
        logical :: didft
        didft = .false.
        if( self%ft )then
        else
            call self%fft()
            didft = .true.
        endif
        call self%mul(-1.)
        if( didft ) call self%ifft()
    end subroutine neg

    module subroutine div_below( self, thres, val )
        class(image), intent(inout) :: self
        real,         intent(in)    :: thres, val
        if( is_equal(val,0.) ) return
        where( self%rmat < thres ) self%rmat = self%rmat / val
    end subroutine div_below

    module subroutine inv( self )
        class(image), intent(inout) :: self
        self%rmat = -1.*self%rmat
    end subroutine inv

    !===========================
    ! Zeroing
    !===========================

    module subroutine zero(self)
        class(image), intent(inout) :: self
        if( self%ft )then
            self%cmat = cmplx(0.,0.)
        else
            self%rmat = 0.
        endif
    end subroutine zero

    module subroutine zero_and_flag_ft(self)
        class(image), intent(inout) :: self
        self%cmat = cmplx(0.,0.)
        self%ft   = .true.
    end subroutine zero_and_flag_ft

    module subroutine zero_and_unflag_ft(self)
        class(image), intent(inout) :: self
        self%rmat = 0.
        self%ft   = .false.
    end subroutine zero_and_unflag_ft

    !>  \brief  zeroes the padding of the real-space array (the rows ldim(1)+1 .. 2*fdim(ldim(1)) of
    !!          the first dimension: at most 2 x ldim(2) x ldim(3) stores). In real space the padding
    !!          holds zeros; this is called wherever an image comes to real space with something
    !!          else there: after a complex-to-real transform, whose output padding FFTW leaves
    !!          undefined, and after the box of a buffer that held Fourier data is filled
    module pure subroutine zero_padding( self )
        class(image), intent(inout) :: self
        self%rmat(self%ldim(1)+1:,:,:) = 0.
    end subroutine zero_padding

    ! estimates median of background along edges of box and subtracts it to flatten the background
    ! modifies pixels along the edges of the box, which ought to be safe as we are masking
    module subroutine zero_background( self )
        class(image), intent(inout) :: self
        real, allocatable :: edge_x(:), edge_y(:), edge_z(:)
        integer :: k, kx, ky, kz, i
        real    :: med, edge_sum
        integer :: x_face(4), y_face(4), z_face(4), y_edge(4), z_edge(4)
        if( self%ft ) THROW_HARD('Real space only!, zero_background')
        if( any(self%ldim <= 0) ) THROW_HARD('Invalid image dimensions; zero_background')
        k  = max(1, self%ldim(1)/2)
        kx = min(k, self%ldim(1))
        ky = min(k, self%ldim(2))
        kz = min(k, self%ldim(3))
        allocate(edge_x(self%ldim(1)), edge_y(self%ldim(2)), edge_z(self%ldim(3)))
        call set_face_indices(x_face, y_face, z_face)
        y_edge = [1, 1, self%ldim(2), self%ldim(2)]
        z_edge = [1, self%ldim(3), 1, self%ldim(3)]
        edge_sum = 0.
        if( self%ldim(3) == 1 )then
            do i = 1,2
                edge_y = self%rmat(x_face(2*i-1), :self%ldim(2), 1)
                call add_edge(edge_y, ky, self%ldim(2), edge_sum)
            enddo
            do i = 1,2
                edge_x = self%rmat(:self%ldim(1), y_face(i), 1)
                call add_edge(edge_x, kx, self%ldim(1), edge_sum)
            enddo
            med = edge_sum / 4.
        else
            do i = 1,4
                edge_z = self%rmat(x_face(i), y_face(i), :self%ldim(3))
                call add_edge(edge_z, kz, self%ldim(3), edge_sum)
            enddo
            do i = 1,4
                edge_y = self%rmat(x_face(i), :self%ldim(2), z_face(i))
                call add_edge(edge_y, ky, self%ldim(2), edge_sum)
            enddo
            do i = 1,4
                edge_x = self%rmat(:self%ldim(1), y_edge(i), z_edge(i))
                call add_edge(edge_x, kx, self%ldim(1), edge_sum)
            enddo
            med = edge_sum / 12.
        endif
        deallocate(edge_x, edge_y, edge_z)
        if(abs(med) > TINY) self%rmat(:self%ldim(1),:self%ldim(2),:self%ldim(3)) =&
            &self%rmat(:self%ldim(1),:self%ldim(2),:self%ldim(3)) - med

    contains

        subroutine set_face_indices( xf, yf, zf )
            integer, intent(out) :: xf(4), yf(4), zf(4)
            xf = [1,            1, self%ldim(1), self%ldim(1)]
            yf = [1, self%ldim(2),            1, self%ldim(2)]
            zf = [1, self%ldim(3),            1, self%ldim(3)]
        end subroutine set_face_indices

        subroutine add_edge( edge, ksel, nsel, accum )
            real,    intent(inout) :: edge(:)
            integer, intent(in)    :: ksel, nsel
            real,    intent(inout) :: accum
            accum = accum + edge_median(edge, ksel, nsel)
        end subroutine add_edge

        real function edge_median( edge, ksel, nsel )
            real,    intent(inout) :: edge(:)
            integer, intent(in)    :: ksel, nsel
            edge_median = selec(ksel, nsel, edge)
        end function edge_median

    end subroutine zero_background

    module subroutine zero_below( self, thres )
        class(image), intent(inout) :: self
        real,         intent(in)    :: thres
        where( self%rmat < thres ) self%rmat = 0.
    end subroutine zero_below

    !>  \brief  putting the edge around the image to zero (necessary for avoiding FT artefacts)
    module subroutine zero_edgeavg( self )
        class(image), intent(inout) :: self
        real :: edges_sum, edges_ave
        if( self%ft )           THROW_HARD('not for Fted images; zero_edgeavg')
        if( .not.self%is_2d() ) THROW_HARD('only for 2d images; zero_edgeavg')
        edges_sum = sum(self%rmat(1:self%ldim(1),1,1))
        edges_sum = edges_sum + sum(self%rmat(1:self%ldim(1),self%ldim(2),1))
        edges_sum = edges_sum + sum(self%rmat(1,1:self%ldim(2),1))
        edges_sum = edges_sum + sum(self%rmat(self%ldim(1),1:self%ldim(2),1))
        edges_ave = edges_sum / real( 2*(self%ldim(1)+self%ldim(2)) )
        if( abs(edges_ave) > TINY ) self%rmat(:self%ldim(1),:self%ldim(2),:self%ldim(3)) =&
            &self%rmat(:self%ldim(1),:self%ldim(2),:self%ldim(3)) - edges_ave
    end subroutine zero_edgeavg

    ! substracts median of background defined by an envelope mask (eg 0< <1)
    module subroutine zero_env_background( self, volmsk, usable )
        class(image),      intent(inout) :: self
        class(image),      intent(in)    :: volmsk
        logical, optional, intent(out)   :: usable
        real, allocatable :: vals(:)
        real    :: med
        integer :: cnt, npix, npix_env, i,j,k
        logical :: env_mask(1:self%ldim(1),1:self%ldim(2),1:self%ldim(3))
        npix = product(self%ldim)
        where( volmsk%rmat(1:self%ldim(1),1:self%ldim(2),1:self%ldim(3)) > 0.0001&
            &.and. volmsk%rmat(1:self%ldim(1),1:self%ldim(2),1:self%ldim(3)) < 0.9999 )
            env_mask = .true.
        else where
            env_mask = .false.
        end where
        npix_env = count(env_mask)
        if( npix_env==0 .or. npix_env==npix )then
            if( present(usable) )then
                usable = .false.
                return
            endif
            THROW_HARD('Volume mask is not a volume mask; simple_image :: zero_env_background')
        endif
        if( present(usable) ) usable = .true.
        allocate(vals(npix_env))
        cnt = 0
        do i=1,self%ldim(1)
            do j=1,self%ldim(2)
                do k=1,self%ldim(3)
                    if(env_mask(i,j,k))then
                        cnt = cnt + 1
                        vals(cnt) = self%rmat(i,j,k)
                    endif
                enddo
            enddo
        enddo
        med = median_nocopy(vals)
        if(abs(med) > TINY) self%rmat(:self%ldim(1),:self%ldim(2),:self%ldim(3)) =&
            &self%rmat(:self%ldim(1),:self%ldim(2),:self%ldim(3)) - med
        deallocate(vals)
    end subroutine zero_env_background

    module subroutine zero_neg( self )
        class(image), intent(inout) :: self
        where( self%rmat < TINY ) self%rmat = 0.
    end subroutine zero_neg

    !========================================
    ! Gridding correction (cf reconstructor)
    !========================================

    subroutine init_gridcorr_mats( self_W, self_Wprev, rho )
        class(image),       intent(inout) :: self_W, self_Wprev
        real(kind=c_float), intent(in)    :: rho(self_W%array_shape(1),self_W%array_shape(2),self_W%array_shape(3))
        complex(kind=c_float_complex), parameter :: one = cmplx(1.,0.,kind=c_float_complex)
        !$omp parallel workshare proc_bind(close)
        self_Wprev%cmat = one
        self_W%cmat     = cmplx(rho, 0., kind=c_float_complex)
        !$omp end parallel workshare
    end subroutine init_gridcorr_mats

    module subroutine iter_gridcorr( self_W, self_Wprev, rho, skip_prevW_update )
        class(image),       intent(inout) :: self_W, self_Wprev
        real(kind=c_float), intent(in)    :: rho(self_W%array_shape(1),self_W%array_shape(2),self_W%array_shape(3))
        logical,            intent(in)    :: skip_prevW_update
        real    :: val, val_prev
        integer :: i,j,l
        ! W <- Wprev / ((W / rho) x kernel)
        !$omp parallel do default(shared) private(i,j,l,val,val_prev) proc_bind(close)&
        !$omp collapse(3) schedule(static)
        do l = 1,self_W%array_shape(3)
            do j = 1,self_W%array_shape(2)
                do i = 1,self_W%array_shape(1)
                    val = mycabs(self_W%cmat(i,j,l))
                    if( val > 1.0e38 )then
                        self_W%cmat(i,j,l) = CMPLX_ZERO
                    else
                        val_prev           = real(self_Wprev%cmat(i,j,l))
                        self_W%cmat(i,j,l) = cmplx(min(val_prev/val, 1.e20),0.)
                    endif
                end do
            end do
        end do
        !$omp end parallel do
        ! W <- W * rho
        if( .not.skip_prevW_update )then
            !$omp parallel workshare proc_bind(close)
            self_Wprev%cmat = self_W%cmat
            self_W%cmat     = rho * self_W%cmat
            !$omp end parallel workshare
        endif
    end subroutine iter_gridcorr

    !=================
    ! Dose-weighing
    !=================

    subroutine apply_dose_weighing( self, nframes, frames, frange, total_dose, voltage, mode )
        class(image),     intent(inout) :: self       ! is never used here, only for function call convenience
        integer,          intent(in)    :: nframes
        class(image),     intent(inout) :: frames(nframes)
        integer,          intent(in)    :: frange(2)
        real,             intent(in)    :: total_dose ! in e-/A2
        real,             intent(in)    :: voltage    ! in kV
        character(len=*), intent(in)    :: mode
        real(dp), parameter :: A                 = 0.245d0
        real(dp), parameter :: B                 = -1.665d0
        real(dp), parameter :: C                 = 2.81d0
        real(dp), parameter :: halfB             = 0.5d0 * B
        real(dp), parameter :: CRITICAL_SCALE    = 0.67586d0
        real(dp), parameter :: CRITICAL_EXPONENT = -1.31489d0
        real(dp) :: s, sksq, twoNe, alpha, r, r2, q, sumsq, term
        real(dp) :: freq, critical_exposure, dose_per_frame_cs, weight_sum
        real(dp) :: limhsq_cs, limksq_cs
        real     :: smpd, limhsq, limksq, dose_per_frame
        integer  :: ldim(3), hphys, kphys, h, k, i, j, nsel
        integer  :: nxphys, nyphys, ldimx, ldimy, ldimx_half, ldimy_half
        if (.not. frames(frange(1))%is_ft()) THROW_HARD('Frames should be in Fourier space')
        smpd       = frames(frange(1))%smpd
        ldim       = frames(frange(1))%ldim
        limhsq     = (real(ldim(1)) * smpd)**2
        limksq     = (real(ldim(2)) * smpd)**2
        limhsq_cs  = (real(ldim(1), dp) * real(smpd, dp))**2
        limksq_cs  = (real(ldim(2), dp) * real(smpd, dp))**2
        nsel       = frange(2) - frange(1) + 1
        nxphys     = frames(frange(1))%array_shape(1)
        nyphys     = frames(frange(1))%array_shape(2)
        ldimx      = ldim(1)
        ldimy      = ldim(2)
        ldimx_half = ldimx / 2
        ldimy_half = ldimy / 2
        dose_per_frame    = total_dose / real(nframes)
        dose_per_frame_cs = real(total_dose, dp) / real(nframes, dp)
        if (is_equal(voltage, 200.0)) then
            dose_per_frame    = dose_per_frame / 0.8
            dose_per_frame_cs = dose_per_frame_cs / 0.8
        else if (is_equal(voltage, 100.0)) then
            dose_per_frame    = dose_per_frame / 0.64
            dose_per_frame_cs = dose_per_frame_cs / 0.64
        end if
        select case( trim(mode) )
            case( 'gg', 'GG' )
                ! Algebraically simplified Grant & Grigorieff; eLife 2015;4:e06980.
                !$omp parallel do private(h,k,s,sksq,twoNe,alpha,r,r2,q,term,sumsq,i,j,hphys,kphys) &
                !$omp default(shared) schedule(static) proc_bind(close)
                do kphys = 1, nyphys
                    k    = kphys - 1 - merge(ldimy, 0, kphys - 1 > ldimy_half)
                    sksq = real(k*k, dp) / real(limksq, dp)
                    do hphys = 1, nxphys
                        h = hphys - 1 - merge(ldimx, 0, hphys - 1 > ldimx_half)
                        if (h == 0 .and. k == 0) then
                            q = 1.0d0 / sqrt(real(nsel, dp))
                            r = 1.0d0
                        else
                            s     = real(h*h, dp) / real(limhsq, dp) + sksq
                            twoNe = 2.0d0 * (A * s**halfB + C)
                            alpha = real(dose_per_frame, dp) / twoNe
                            r     = exp(-alpha)
                            r2    = r * r
                            if (abs(1.0d0 - r) < 1.0d-12) then
                                sumsq = 1.0d0
                                term  = 1.0d0
                                do j = 2, nsel
                                    term  = term * r
                                    sumsq = sumsq + term * term
                                end do
                                q = 1.0d0 / sqrt(sumsq)
                            else
                                q = sqrt((1.0d0 - r2) / (1.0d0 - r2**nsel))
                            end if
                        end if
                        do i = frange(1), frange(2)
                            frames(i)%cmat(hphys,kphys,1) = frames(i)%cmat(hphys,kphys,1) * real(q, sp)
                            q = q * r
                        end do
                    end do
                end do
                !$omp end parallel do
            case( 'cs', 'CS' )
                ! CryoSPARC-style curve and mean-one normalization; curve from alignparts_lmbfgs.
                ! Functional form: Rubinstein & Brubaker, JSB (2015).
                ! Critical-exposure data: Grant & Grigorieff, eLife (2015).
                !$omp parallel do private(h,k,s,sksq,freq,critical_exposure,r,q,term,weight_sum,i,j,hphys,kphys) &
                !$omp default(shared) schedule(static) proc_bind(close)
                do kphys = 1, nyphys
                    k    = kphys - 1 - merge(ldimy, 0, kphys - 1 > ldimy_half)
                    sksq = real(k*k, dp) / limksq_cs
                    do hphys = 1, nxphys
                        h = hphys - 1 - merge(ldimx, 0, hphys - 1 > ldimx_half)
                        if( h == 0 .and. k == 0 )then
                            q = 1.0d0
                            r = 1.0d0
                        else
                            s                 = real(h*h, dp) / limhsq_cs + sksq
                            freq              = sqrt(s)
                            critical_exposure = CRITICAL_SCALE * freq**CRITICAL_EXPONENT
                            r                 = exp(-dose_per_frame_cs / (2.0d0 * critical_exposure))
                            term              = 1.0d0
                            weight_sum        = 1.0d0
                            do j = 2, nsel
                                term       = term * r
                                weight_sum = weight_sum + term
                            end do
                            q = real(nsel, dp) / weight_sum
                        endif
                        do i = frange(1), frange(2)
                            frames(i)%cmat(hphys,kphys,1) = frames(i)%cmat(hphys,kphys,1) * real(q, sp)
                            q = q * r
                        end do
                    end do
                end do
                !$omp end parallel do
            case default
                THROW_HARD('Dose-weighting mode must be gg, GG, cs or CS')
        end select
    end subroutine apply_dose_weighing

    !> Weights from a per-frame contrast c and B-factor (A^2), of unit squared sum over frange at every frequency:
    !! w_f(k) = c_f exp(-B_f k^2/4) / sqrt(sum_g c_g^2 exp(-B_g k^2/2)). Frames outside frange are untouched.
    module subroutine apply_frame_bfactor_weights( self, nframes, frames, frange, cfrac, bfrac )
        class(image), intent(inout) :: self ! the call handle only, as for apply_dose_weighing
        integer,      intent(in)    :: nframes
        class(image), intent(inout) :: frames(nframes)
        integer,      intent(in)    :: frange(2)
        real(dp),     intent(in)    :: cfrac(nframes), bfrac(nframes)
        real(dp) :: e(nframes), s, den, limhsq, limksq
        integer  :: ldim(3), nxphys, nyphys, ldimx_half, ldimy_half, hphys, kphys, h, k, i
        if( frange(1) < 1 .or. frange(2) > nframes .or. frange(1) > frange(2) ) THROW_HARD('Invalid frame range')
        if( .not. frames(frange(1))%is_ft() ) THROW_HARD('Frames should be in Fourier space')
        if( any(cfrac(frange(1):frange(2)) <= 0._dp) ) THROW_HARD('Frame contrasts must be positive')
        ldim       = frames(frange(1))%ldim
        limhsq     = (real(ldim(1),dp) * real(frames(frange(1))%smpd,dp))**2
        limksq     = (real(ldim(2),dp) * real(frames(frange(1))%smpd,dp))**2
        nxphys     = frames(frange(1))%array_shape(1)
        nyphys     = frames(frange(1))%array_shape(2)
        ldimx_half = ldim(1) / 2
        ldimy_half = ldim(2) / 2
        !$omp parallel do private(hphys,kphys,h,k,s,e,den,i) default(shared) schedule(static) proc_bind(close)
        do kphys = 1, nyphys
            k = kphys - 1 - merge(ldim(2), 0, kphys - 1 > ldimy_half)
            do hphys = 1, nxphys
                h   = hphys - 1 - merge(ldim(1), 0, hphys - 1 > ldimx_half)
                s   = real(h*h,dp) / limhsq + real(k*k,dp) / limksq
                den = 0._dp
                do i = frange(1), frange(2)
                    ! clamped so that the squared sum stays finite
                    e(i) = cfrac(i) * exp(max(-300._dp, min(300._dp, -bfrac(i) * s / 4._dp)))
                    den  = den + e(i) * e(i)
                enddo
                den = 1._dp / sqrt(den)
                do i = frange(1), frange(2)
                    frames(i)%cmat(hphys,kphys,1) = frames(i)%cmat(hphys,kphys,1) * real(e(i) * den, sp)
                enddo
            enddo
        enddo
        !$omp end parallel do
    end subroutine apply_frame_bfactor_weights

end submodule simple_image_ops
