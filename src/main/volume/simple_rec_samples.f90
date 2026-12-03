!@descr: KB sample sets on the padded reconstruction lattice: window geometry of a plane or of arbitrary locations, gathered from any packed transform
! The window of each sample is computed once and read from every volume on the lattice (rec_lattice): the
! gather is gather_plane's, point by point, so a plane set reproduces gather_plane's values bit for bit.
module simple_rec_samples
use simple_core_module_api, only: cmplx_zero, fplane_type, ori, simple_exception
use simple_rec_lattice,       only: rec_lattice, plane_loc
use simple_cartesian_fourier, only: gather_packed_window
use simple_math,              only: ceil_div, floor_div
implicit none
private
#include "simple_local_flags.inc"

public :: rec_samples

!> One thread's sample set: per sample the window's lower corner on the padded lattice and its normalized
!! KB weights; a plane set also records each sample's plane index (h,k). Arrays grow only, so a set reused
!! particle by particle allocates nothing.
type :: rec_samples
    private
    integer              :: n       = 0
    integer              :: wdim    = 0
    integer, allocatable :: i0(:,:)        !< (3,n) window lower corner on the padded lattice
    real,    allocatable :: w(:,:,:,:)     !< (wdim,wdim,wdim,n) KB weights
    integer, allocatable :: hk(:,:)        !< (2,n) plane index of a plane set
    complex, allocatable :: vbuf(:)        !< (n) gather buffer of project_plane
    logical              :: l_plane = .false.
  contains
    procedure :: new
    procedure :: new_plane
    procedure :: gather
    procedure :: put_plane
    procedure :: gather_put_plane
    procedure :: project_plane
    procedure :: get_n
    procedure :: kill
end type rec_samples

contains

    !> The samples at the native Fourier locations locs(3,n) (scaled by padf onto the padded lattice)
    subroutine new( self, lat, locs )
        class(rec_samples), intent(inout) :: self
        class(rec_lattice), intent(in)    :: lat
        real,               intent(in)    :: locs(:,:)
        integer :: j
        call alloc_samples(self, size(locs,2), lat%wdim)
        do j = 1, self%n
            call set_sample(self, lat, j, real(lat%padf) * locs(:,j))
        end do
    end subroutine new

    !> The central-section samples of plane fpl_ref at orientation o: native (h,k), k <= 0, inside the disc of
    !! the plane's Nyquist (h^2+k^2 <= n(n+1)) capped at the lattice's (gather_plane's), at gather_plane's
    !! location of each point
    subroutine new_plane( self, lat, o, fpl_ref )
        class(rec_samples), intent(inout) :: self
        class(rec_lattice), intent(in)    :: lat
        class(ori),         intent(inout) :: o
        class(fplane_type), intent(in)    :: fpl_ref
        real    :: rot(3,3)
        integer :: fpllims(2,2), h, k, h_sq, k_max_h, k_lo, k_hi, nyq_eff, nyq_disk, ns, ipass
        rot          = o%get_mat()
        fpllims(1,1) = ceil_div (fpl_ref%frlims(1,1), lat%padf)
        fpllims(1,2) = floor_div(fpl_ref%frlims(1,2), lat%padf)
        fpllims(2,1) = ceil_div (fpl_ref%frlims(2,1), lat%padf)
        fpllims(2,2) = floor_div(fpl_ref%frlims(2,2), lat%padf)
        nyq_eff = lat%Rnat
        if( fpl_ref%nyq > 0 ) nyq_eff = min(nyq_eff, max(1, fpl_ref%nyq / lat%padf))
        ! the cap keeps every window inside the wrap table
        nyq_disk = min(nyq_eff * (nyq_eff + 1), lat%sqlp)
        ! pass 1 counts the disc samples, pass 2 fills the grow-only arrays in place
        do ipass = 1, 2
            ns = 0
            do h = fpllims(1,1), fpllims(1,2)
                h_sq = h*h
                if( h_sq > nyq_disk ) cycle
                k_max_h = int(sqrt(real(nyq_disk - h_sq)))
                k_lo    = max(fpllims(2,1), -k_max_h)
                k_hi    = min(0, min(fpllims(2,2), k_max_h))
                if( ipass == 1 )then
                    ns = ns + max(0, k_hi - k_lo + 1)
                    cycle
                endif
                do k = k_lo, k_hi
                    ns = ns + 1
                    call set_sample(self, lat, ns, plane_loc(lat, h, k, rot, 0.0))
                    self%hk(:,ns) = [h, k]
                end do
            end do
            if( ipass == 1 )then
                call alloc_samples(self, ns, lat%wdim)
                if( allocated(self%hk) )then
                    if( size(self%hk,2) < ns ) deallocate(self%hk)
                endif
                if( .not. allocated(self%hk) ) allocate(self%hk(2,max(1,ns)))
            endif
        end do
        self%l_plane = .true.
    end subroutine new_plane

    !> vals(j) = the padded transform cmat (the lattice's packed layout) at sample j, at the native scale
    subroutine gather( self, lat, cmat, vals )
        class(rec_samples), intent(in)  :: self
        class(rec_lattice), intent(in)  :: lat
        complex,            intent(in)  :: cmat(:,:,:)
        complex,            intent(out) :: vals(:)
        integer :: j, wlo
        wlo = lbound(lat%wrap,1)
        do j = 1, self%n
            vals(j) = lat%padsc * gather_packed_window(cmat, wlo, lat%wrap, self%i0(:,j), self%w(:,:,:,j))
        end do
    end subroutine gather

    !> The gathered plane samples vals into fpl_out at the plane positions of new_plane. fpl_out takes the
    !! reference plane's geometry, no ctfsq or transfer plane, and is zeroed only when that geometry changes.
    !! With apply_ctf_amp the samples are multiplied by the forward transfer, or sqrt(ctf^2) without one.
    subroutine put_plane( self, vals, fpl_ref, fpl_out, apply_ctf_amp )
        class(rec_samples), intent(in)    :: self
        complex,            intent(in)    :: vals(:)
        class(fplane_type), intent(in)    :: fpl_ref
        type(fplane_type),  intent(inout) :: fpl_out
        logical,            intent(in)    :: apply_ctf_amp
        logical :: l_realloc
        integer :: j, h, k
        if( .not. self%l_plane ) THROW_HARD('sample set has no plane positions; put_plane')
        l_realloc = .not. allocated(fpl_out%cmplx_plane)
        if( .not. l_realloc )then
            l_realloc = any(lbound(fpl_out%cmplx_plane) /= lbound(fpl_ref%cmplx_plane)) .or. &
                &any(ubound(fpl_out%cmplx_plane) /= ubound(fpl_ref%cmplx_plane)) .or. fpl_out%nyq /= fpl_ref%nyq
        endif
        if( l_realloc )then
            if( allocated(fpl_out%cmplx_plane) ) deallocate(fpl_out%cmplx_plane)
            allocate(fpl_out%cmplx_plane(lbound(fpl_ref%cmplx_plane,1):ubound(fpl_ref%cmplx_plane,1), &
                &lbound(fpl_ref%cmplx_plane,2):ubound(fpl_ref%cmplx_plane,2)), source=CMPLX_ZERO)
        endif
        if( allocated(fpl_out%ctfsq_plane)    ) deallocate(fpl_out%ctfsq_plane)
        if( allocated(fpl_out%transfer_plane) ) deallocate(fpl_out%transfer_plane)
        fpl_out%frlims  = fpl_ref%frlims
        fpl_out%shconst = fpl_ref%shconst
        fpl_out%nyq     = fpl_ref%nyq
        do j = 1, self%n
            h = self%hk(1,j)
            k = self%hk(2,j)
            if( apply_ctf_amp )then
                if( allocated(fpl_ref%transfer_plane) )then
                    fpl_out%cmplx_plane(h,k) = fpl_ref%transfer_plane(h,k) * vals(j)
                else
                    fpl_out%cmplx_plane(h,k) = sqrt(max(0., fpl_ref%ctfsq_plane(h,k))) * vals(j)
                endif
            else
                fpl_out%cmplx_plane(h,k) = vals(j)
            endif
        end do
    end subroutine put_plane

    !> The plane samples of this set gathered from cmat into fpl_out, through the set's own buffer
    subroutine gather_put_plane( self, lat, cmat, fpl_ref, fpl_out, apply_ctf_amp )
        class(rec_samples), intent(inout) :: self
        class(rec_lattice), intent(in)    :: lat
        complex,            intent(in)    :: cmat(:,:,:)
        class(fplane_type), intent(in)    :: fpl_ref
        type(fplane_type),  intent(inout) :: fpl_out
        logical,            intent(in)    :: apply_ctf_amp
        if( allocated(self%vbuf) )then
            if( size(self%vbuf) < self%n ) deallocate(self%vbuf)
        endif
        if( .not. allocated(self%vbuf) ) allocate(self%vbuf(max(1,self%n)))
        call self%gather(lat, cmat, self%vbuf)
        call self%put_plane(self%vbuf, fpl_ref, fpl_out, apply_ctf_amp)
    end subroutine gather_put_plane

    !> The plane of fpl_ref at orientation o gathered from cmat into fpl_out (new_plane, gather_put_plane)
    subroutine project_plane( self, lat, cmat, o, fpl_ref, fpl_out, apply_ctf_amp )
        class(rec_samples), intent(inout) :: self
        class(rec_lattice), intent(in)    :: lat
        complex,            intent(in)    :: cmat(:,:,:)
        class(ori),         intent(inout) :: o
        class(fplane_type), intent(in)    :: fpl_ref
        type(fplane_type),  intent(inout) :: fpl_out
        logical,            intent(in)    :: apply_ctf_amp
        call self%new_plane(lat, o, fpl_ref)
        call self%gather_put_plane(lat, cmat, fpl_ref, fpl_out, apply_ctf_amp)
    end subroutine project_plane

    integer pure function get_n( self ) result( n )
        class(rec_samples), intent(in) :: self
        n = self%n
    end function get_n

    subroutine kill( self )
        class(rec_samples), intent(inout) :: self
        if( allocated(self%i0)   ) deallocate(self%i0)
        if( allocated(self%w)    ) deallocate(self%w)
        if( allocated(self%hk)   ) deallocate(self%hk)
        if( allocated(self%vbuf) ) deallocate(self%vbuf)
        self%n       = 0
        self%wdim    = 0
        self%l_plane = .false.
    end subroutine kill

    ! private

    subroutine alloc_samples( self, n, wdim )
        class(rec_samples), intent(inout) :: self
        integer,            intent(in)    :: n, wdim
        if( allocated(self%i0) )then
            if( size(self%i0,2) < n .or. size(self%w,1) /= wdim ) deallocate(self%i0, self%w)
        endif
        if( .not. allocated(self%i0) ) allocate(self%i0(3,max(1,n)), self%w(wdim,wdim,wdim,max(1,n)))
        self%n       = n
        self%wdim    = wdim
        self%l_plane = .false.
    end subroutine alloc_samples

    !> sample j at the padded-lattice location loc: gather_plane's window and weights
    subroutine set_sample( self, lat, j, loc )
        class(rec_samples), intent(inout) :: self
        class(rec_lattice), intent(in)    :: lat
        integer,            intent(in)    :: j
        real,               intent(in)    :: loc(3)
        self%i0(:,j) = nint(loc) - lat%iwinsz
        call lat%kbwin%apod_mat_3d_fast(loc, lat%iwinsz, lat%wdim, self%w(:,:,:,j))
    end subroutine set_sample

end module simple_rec_samples
