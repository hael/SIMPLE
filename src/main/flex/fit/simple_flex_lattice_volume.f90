!@descr: flex_pca model volume: the native real-space volume u and its padded transform prepared for the KB gather of the M-step operator
! S u = padf^3 G(F_pd(embed(u / dep))): u is deapodized by the lattice's deposition envelope before the padded
! transform, so the gather is the exact sample of u's transform and the transpose of the M-step's right-hand side.
module simple_flex_lattice_volume
use simple_core_module_api, only: fplane_type, ori, simple_exception, string
use simple_image,           only: image
use simple_rec_lattice,     only: rec_lattice
use simple_rec_samples,     only: rec_samples
implicit none
private
#include "simple_local_flags.inc"

public :: flex_lattice_volume

type :: flex_lattice_volume
    private
    integer              :: box    = 0
    real                 :: smpd   = 1.0
    type(rec_lattice)    :: lat           !< the padded lattice of the gather (geometry only, no support)
    real,    allocatable :: u(:,:,:)      !< (box,box,box) the model volume
    complex, allocatable :: cmat(:,:,:)   !< the padded transform of u / dep, the lattice's packed layout
    logical              :: l_prep = .false.
  contains
    procedure :: new
    procedure :: set_rmat
    procedure :: set_image
    procedure :: read_and_crop
    procedure :: get_rmat
    procedure :: to_image
    procedure :: apply_shell_filter
    procedure :: prepare
    procedure :: is_prepared
    procedure :: plane_samples
    procedure :: point_samples
    procedure :: gather
    procedure :: put_plane
    procedure :: project_plane
    procedure :: get_nyq
    procedure :: kill
end type flex_lattice_volume

contains

    !> a zero volume at the native box
    subroutine new( self, box, smpd )
        class(flex_lattice_volume), intent(inout) :: self
        integer,                    intent(in)    :: box
        real,                       intent(in)    :: smpd
        call self%kill
        self%box  = box
        self%smpd = smpd
        call self%lat%new_lattice(box, smpd)
        allocate(self%u(box,box,box), source=0.0)
    end subroutine new

    subroutine set_rmat( self, rmat )
        class(flex_lattice_volume), intent(inout) :: self
        real,                       intent(in)    :: rmat(:,:,:)
        if( .not. allocated(self%u) ) THROW_HARD('volume not constructed; set_rmat')
        self%u      = rmat(1:self%box,1:self%box,1:self%box)
        self%l_prep = .false.
    end subroutine set_rmat

    !> u from a real-space image at the native box
    subroutine set_image( self, img )
        class(flex_lattice_volume), intent(inout) :: self
        class(image),               intent(inout) :: img
        real,                       pointer       :: rp(:,:,:)
        if( any(img%get_ldim() /= self%box) ) THROW_HARD('image box differs from the volume box; set_image')
        if( img%is_ft() ) THROW_HARD('image must be in real space; set_image')
        call img%get_rmat_ptr(rp)
        call self%set_rmat(rp)
    end subroutine set_image

    !> u = the volume of fname, Fourier-cropped to (box_crop, smpd_crop)
    subroutine read_and_crop( self, fname, smpd, box_crop, smpd_crop )
        class(flex_lattice_volume), intent(inout) :: self
        class(string),              intent(in)    :: fname
        real,                       intent(in)    :: smpd, smpd_crop
        integer,                    intent(in)    :: box_crop
        type(image) :: img
        call self%new(box_crop, smpd_crop)
        call img%read_and_crop(fname, smpd, box_crop, smpd_crop)
        if( img%is_ft() ) call img%ifft
        call self%set_image(img)
        call img%kill
    end subroutine read_and_crop

    subroutine get_rmat( self, rmat )
        class(flex_lattice_volume), intent(in)  :: self
        real,                       intent(out) :: rmat(:,:,:)
        rmat(1:self%box,1:self%box,1:self%box) = self%u
    end subroutine get_rmat

    !> img = u (constructed at the native box, real space)
    subroutine to_image( self, img )
        class(flex_lattice_volume), intent(in)    :: self
        class(image),               intent(inout) :: img
        call img%new([self%box,self%box,self%box], self%smpd)
        call img%set_rmat(self%u, .false.)
    end subroutine to_image

    !> u's native transform times the per-shell filter (image%apply_filter's shells)
    subroutine apply_shell_filter( self, filt )
        class(flex_lattice_volume), intent(inout) :: self
        real,                       intent(in)    :: filt(:)
        type(image) :: img
        call self%to_image(img)
        call img%fft
        call img%apply_filter(filt)
        if( img%is_ft() ) call img%ifft
        call self%set_image(img)
        call img%kill
    end subroutine apply_shell_filter

    !> the padded transform of u / dep (call outside parallel regions: it plans a transform)
    subroutine prepare( self )
        class(flex_lattice_volume), intent(inout) :: self
        type(image) :: wimg
        real, allocatable :: dep(:,:,:), emb(:,:,:)
        integer :: o
        if( .not. allocated(self%u) ) THROW_HARD('volume not constructed; prepare')
        o   = self%lat%pad_off
        dep = self%lat%native_deposition_envelope()
        allocate(emb(self%lat%boxpd,self%lat%boxpd,self%lat%boxpd), source=0.0)
        emb(o+1:o+self%box,o+1:o+self%box,o+1:o+self%box) = self%u / dep
        call wimg%new([self%lat%boxpd,self%lat%boxpd,self%lat%boxpd], self%smpd)
        call wimg%set_rmat(emb, .false.)
        call wimg%fft
        if( .not. allocated(self%cmat) ) allocate(self%cmat(self%lat%cdim(1),self%lat%cdim(2),self%lat%cdim(3)))
        call wimg%get_cmat_sub(self%cmat)
        call wimg%kill
        deallocate(dep, emb)
        self%l_prep = .true.
    end subroutine prepare

    pure logical function is_prepared( self )
        class(flex_lattice_volume), intent(in) :: self
        is_prepared = self%l_prep
    end function is_prepared

    !> samples = the plane samples of fpl_ref at orientation o on this volume's lattice (any volume of the
    !! same box gathers from them)
    subroutine plane_samples( self, samples, o, fpl_ref )
        class(flex_lattice_volume), intent(in)    :: self
        class(rec_samples),         intent(inout) :: samples
        class(ori),                 intent(inout) :: o
        class(fplane_type),         intent(in)    :: fpl_ref
        call samples%new_plane(self%lat, o, fpl_ref)
    end subroutine plane_samples

    !> samples = the native Fourier locations locs(3,n) on this volume's lattice
    subroutine point_samples( self, samples, locs )
        class(flex_lattice_volume), intent(in)    :: self
        class(rec_samples),         intent(inout) :: samples
        real,                       intent(in)    :: locs(:,:)
        call samples%new(self%lat, locs)
    end subroutine point_samples

    !> vals = S u at the samples of the set
    subroutine gather( self, samples, vals )
        class(flex_lattice_volume), intent(in)  :: self
        class(rec_samples),         intent(in)  :: samples
        complex,                    intent(out) :: vals(:)
        if( .not. self%l_prep ) THROW_HARD('volume not prepared for the gather; gather')
        call samples%gather(self%lat, self%cmat, vals)
    end subroutine gather

    !> the plane samples of the set (plane_samples) gathered into fpl_out
    subroutine put_plane( self, samples, fpl_ref, fpl_out, apply_ctf_amp )
        class(flex_lattice_volume), intent(in)    :: self
        class(rec_samples),         intent(inout) :: samples
        class(fplane_type),         intent(in)    :: fpl_ref
        type(fplane_type),          intent(inout) :: fpl_out
        logical,                    intent(in)    :: apply_ctf_amp
        if( .not. self%l_prep ) THROW_HARD('volume not prepared for the gather; put_plane')
        call samples%gather_put_plane(self%lat, self%cmat, fpl_ref, fpl_out, apply_ctf_amp)
    end subroutine put_plane

    !> the plane of fpl_ref at orientation o (rec_samples project_plane; samples is the thread's set)
    subroutine project_plane( self, samples, o, fpl_ref, fpl_out, apply_ctf_amp )
        class(flex_lattice_volume), intent(in)    :: self
        class(rec_samples),         intent(inout) :: samples
        class(ori),                 intent(inout) :: o
        class(fplane_type),         intent(in)    :: fpl_ref
        type(fplane_type),          intent(inout) :: fpl_out
        logical,                    intent(in)    :: apply_ctf_amp
        if( .not. self%l_prep ) THROW_HARD('volume not prepared for the gather; project_plane')
        call samples%project_plane(self%lat, self%cmat, o, fpl_ref, fpl_out, apply_ctf_amp)
    end subroutine project_plane

    !> the native Nyquist index, box/2
    pure integer function get_nyq( self )
        class(flex_lattice_volume), intent(in) :: self
        get_nyq = self%lat%Rnat
    end function get_nyq

    subroutine kill( self )
        class(flex_lattice_volume), intent(inout) :: self
        if( allocated(self%u)    ) deallocate(self%u)
        if( allocated(self%cmat) ) deallocate(self%cmat)
        call self%lat%kill_lattice
        self%box    = 0
        self%l_prep = .false.
    end subroutine kill

end module simple_flex_lattice_volume
