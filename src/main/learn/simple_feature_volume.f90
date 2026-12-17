!@descr: polar sections of a Hermitian multichannel feature volume and their real adjoint on the pooled radial grid
module simple_feature_volume
use, intrinsic :: iso_fortran_env, only: int64
use simple_error,                  only: simple_exception
use simple_defs,                   only: sp, DPI, OSMPL_PAD_FAC, KBWINSZ, KBALPHA
use simple_kbinterpol,             only: kbinterpol, apod_fast_device
!$ use omp_lib,                    only: omp_get_max_threads
implicit none
private
public :: feature_volume
#include "simple_local_flags.inc"

! The signed linear index of a centred odd cube identifies a Friedel pair. Pack the shells
! within reach of a pooled radius in Cartesian order. Checkpoints have the same layout on
! every machine, independently of rounding in Euler matrices or interpolation windows.
type :: feature_volume
    private
    integer               :: stride = 0, nvox = 0
    integer,  allocatable :: lookup(:)
    real(sp), allocatable :: rays(:,:,:,:), radii(:)
    type(kbinterpol)      :: window
  contains
    procedure :: new, kill, voxel_count, voxel_index, project, backproject, backproject_batch
    procedure, private :: stencil, scatter_slab
end type

contains

    subroutine new( self, nang, radii, rotations )
        class(feature_volume), intent(inout) :: self
        integer,               intent(in)    :: nang
        real(sp),              intent(in)    :: radii(:), rotations(:,:,:,:)
        integer :: c, g, p, k, bound, x, y, z, key, lo, hi
        logical, allocatable :: in_shell(:)
        real(sp) :: theta, reach
        call self%kill
        call self%window%new(KBWINSZ,KBALPHA)
        self%radii = OSMPL_PAD_FAC*radii
        bound = ceiling(maxval(self%radii))+2
        self%stride = 2*bound+1
        if( int(bound,int64)*(1_int64 + self%stride*(1_int64+self%stride)) > huge(key) ) &
            &THROW_HARD('feature volume exceeds the supported lattice index range')
        allocate(self%lookup(0:bound*(1+self%stride*(1+self%stride))),source=0)
        ! A tap is at most 1.5 voxels away on each axis (nearest centre and one neighbour).
        reach = 1.5_sp * sqrt(3._sp)
        allocate(in_shell(0:3*bound**2), source=.false.)
        do k = 1,size(radii)
            lo = ceiling(max(0.,self%radii(k)-reach)**2)
            hi = min(ubound(in_shell,1),floor((self%radii(k)+reach)**2))
            in_shell(lo:hi) = .true.
        enddo
        do z = 0,bound
            do y = -bound,bound
                do x = -bound,bound
                    key = x + self%stride*(y+self%stride*z)
                    if( key < 0 .or. .not. in_shell(x*x+y*y+z*z) ) cycle
                    self%nvox = self%nvox + 1
                    self%lookup(key) = self%nvox
                enddo
            enddo
        enddo
        allocate(self%rays(3,nang,size(rotations,3),size(rotations,4)))
        do c = 1,size(rotations,4)
            do g = 1,size(rotations,3)
                do p = 1,nang
                    theta = real(DPI*(p-1)/nang,sp)
                    self%rays(:,p,g,c) = sin(theta)*rotations(1,:,g,c) - cos(theta)*rotations(2,:,g,c)
                enddo
            enddo
        enddo
    end subroutine new

    ! Same padded, axis-normalized three-tap KB gather as fproject_polar_batch_opt.
    ! At the origin there is only a real degree of freedom.
    pure subroutine stencil( self, p,k,g,c, ids,wr,wi )
        class(feature_volume), intent(in)  :: self
        integer,               intent(in)  :: p,k,g,c
        integer,               intent(out) :: ids(27)
        real(sp),              intent(out) :: wr(27),wi(27)
        real(sp) :: pos(3),w(-1:1,3),factor
        integer  :: a,center(3),i,j,l,idx,n
        pos = self%radii(k)*self%rays(:,p,g,c)
        center = nint(pos)
        do a=1,3
            w(:,a) = apod_fast_device(self%window,real(center(a)+[-1,0,1],sp)-pos(a))
            w(:,a) = w(:,a)/sum(w(:,a))
        enddo
        factor = real(OSMPL_PAD_FAC**3,sp)/size(self%rays,3)
        n = 0
        do l=-1,1
            do j=-1,1
                do i=-1,1
                    n = n+1
                    idx = self%voxel_index(center(1)+i,center(2)+j,center(3)+l)
                    ids(n) = abs(idx)
                    wr(n) = factor*w(i,1)*w(j,2)*w(l,3)
                    wi(n) = sign(wr(n),real(idx,sp))
                    if( all(center == [-i,-j,-l]) ) wi(n) = 0.
                enddo
            enddo
        enddo
    end subroutine stencil

    !> Compact coefficient index of a Cartesian voxel on the padded grid. Negative
    !! indices read the conjugate. Voxels between sampled shells have index zero.
    pure integer function voxel_index( self, x, y, z )
        class(feature_volume), intent(in) :: self
        integer,               intent(in) :: x, y, z
        integer :: key
        key = x + self%stride*(y+self%stride*z)
        voxel_index = sign(self%lookup(abs(key)),key)
    end function voxel_index

    subroutine project( self, c, voxels, section )
        class(feature_volume), intent(in)  :: self
        integer,               intent(in)  :: c
        real(sp),              intent(in)  :: voxels(:,:,:)
        real(sp),              intent(out) :: section(:,:,:,:)
        integer  :: k,p,g,n,ids(27)
        real(sp) :: wr(27),wi(27)
        section = 0.
        do k=1,size(section,3)
            do p=1,size(section,2)
                do g=1,size(self%rays,3)
                    call self%stencil(p,k,g,c,ids,wr,wi)
                    do n=1,27
                        section(:,p,k,1) = section(:,p,k,1) + wr(n)*voxels(:,ids(n),1)
                        section(:,p,k,2) = section(:,p,k,2) + wi(n)*voxels(:,ids(n),2)
                    enddo
                enddo
            enddo
        enddo
    end subroutine project

    subroutine backproject( self, c, section, voxels, coverage )
        class(feature_volume), intent(in)    :: self
        integer,               intent(in)    :: c
        real(sp),              intent(in)    :: section(:,:,:,:)
        real(sp),              intent(inout) :: voxels(:,:,:)
        real(sp), optional,    intent(inout) :: coverage(:)
        call self%scatter_slab(c,section,0,self%stride/2,voxels,coverage)
    end subroutine backproject

    !> Each slab owns the coefficients at its absolute z values, including their Friedel partners.
    !! Visit class, radius, angle, symmetry operator and tap in serial order inside each slab.
    subroutine backproject_batch( self, first, sections, voxels, coverage )
        class(feature_volume), intent(in)    :: self
        integer,               intent(in)    :: first
        real(sp),              intent(in)    :: sections(:,:,:,:,:)
        real(sp),              intent(inout) :: voxels(:,:,:)
        real(sp), optional,    intent(inout) :: coverage(:)
        integer :: nz, nslabs, slab, lo, hi, j
        nz = (self%stride+1)/2
        nslabs = 1
        !$ nslabs = min(nz,omp_get_max_threads())
        !$omp parallel do default(shared) private(slab,lo,hi,j) schedule(static) num_threads(nslabs) proc_bind(close)
        do slab=1,nslabs
            lo = ((slab-1)*nz)/nslabs
            hi = (slab*nz)/nslabs-1
            do j=1,size(sections,5)
                call self%scatter_slab(first+j-1,sections(:,:,:,:,j),lo,hi,voxels,coverage)
            enddo
        enddo
        !$omp end parallel do
    end subroutine backproject_batch

    subroutine scatter_slab( self, c, section, lo, hi, voxels, coverage )
        class(feature_volume), intent(in)    :: self
        integer,               intent(in)    :: c, lo, hi
        real(sp),              intent(in)    :: section(:,:,:,:)
        real(sp),              intent(inout) :: voxels(:,:,:)
        real(sp), optional,    intent(inout) :: coverage(:)
        integer  :: k,p,g,n,ids(27),z,l
        real(sp) :: wr(27),wi(27)
        do k=1,size(section,3)
            do p=1,size(section,2)
                do g=1,size(self%rays,3)
                    z = nint(self%radii(k)*self%rays(3,p,g,c))
                    if( abs(z)+1 < lo .or. abs(z)-1 > hi ) cycle
                    call self%stencil(p,k,g,c,ids,wr,wi)
                    do l=-1,1
                        if( abs(z+l) < lo .or. abs(z+l) > hi ) cycle
                        do n=9*(l+1)+1,9*(l+2)
                            voxels(:,ids(n),1) = voxels(:,ids(n),1) + wr(n)*section(:,p,k,1)
                            voxels(:,ids(n),2) = voxels(:,ids(n),2) + wi(n)*section(:,p,k,2)
                            if( present(coverage) ) coverage(ids(n)) = coverage(ids(n)) + wr(n)*real(OSMPL_PAD_FAC**3,sp)
                        enddo
                    enddo
                enddo
            enddo
        enddo
    end subroutine scatter_slab

    pure integer function voxel_count( self )
        class(feature_volume), intent(in) :: self
        voxel_count = self%nvox
    end function voxel_count

    subroutine kill( self )
        class(feature_volume), intent(inout) :: self
        if( allocated(self%rays) ) deallocate(self%rays,self%radii,self%lookup)
        self%nvox = 0
    end subroutine kill
end module simple_feature_volume
