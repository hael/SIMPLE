!@descr: the particle preparation's port to a device: a batch's raw images to polar transforms and observations on a GPU
! The host hands over raw images and each particle's numbers; the transforms and the observations stay on the device
! in holders, and each particle's power a shell comes back. Plain arrays of default kinds: no name of a host class
! and none of a GPU library appears here.
module simple_ptcl_prep_device
use, intrinsic :: iso_fortran_env, only: int64
use simple_gpu_array_device,       only: gpu_array
implicit none

public :: ptcl_prep_setup, ptcl_prep_device, ptcl_prep_pft_bytes, ptcl_prep_ctf_bytes, ptcl_prep_held_bytes
public :: PREP_NSCALARS, PREP_SC_SHX, PREP_SC_SHY, PREP_SC_WL, PREP_SC_CS, PREP_SC_DFSUM, PREP_SC_DFDIFF, PREP_SC_ANGAST
public :: PREP_SC_PHSHIFT, PREP_SC_AMP, PREP_SC_CTF, PREP_SC_MSK, PREP_SC_NOISE, PREP_CTF_NONE, PREP_CTF_SIGN, PREP_CTF_ABS
private

! A particle's numbers: the phase a step of h and of k of its shift on the cropped box (radians); the wavelength
! in pixels of the cropped box, half its square times the spherical aberration, the defoci's sum and difference,
! the astigmatism's angle, the phase shift and the amplitude contrast's phase; the transfer function's form; the
! mask's radius in cropped pixels; the noise region (0 or 1)
integer, parameter :: PREP_NSCALARS = 12
integer, parameter :: PREP_SC_SHX    = 1, PREP_SC_SHY = 2, PREP_SC_WL = 3, PREP_SC_CS = 4, PREP_SC_DFSUM = 5
integer, parameter :: PREP_SC_DFDIFF = 6, PREP_SC_ANGAST = 7, PREP_SC_PHSHIFT = 8, PREP_SC_AMP = 9, PREP_SC_CTF = 10
integer, parameter :: PREP_SC_MSK    = 11, PREP_SC_NOISE = 12
! the transfer function's forms: none; its sign taken out of the image here; a sign taken out before
real,    parameter :: PREP_CTF_NONE  = 0., PREP_CTF_SIGN = 1., PREP_CTF_ABS = 2.

! What a pass loads once: the raw and the cropped box, the rings as positions in Fourier pixels of the cropped box
! (2, pftsz, shells from kfrom), the two noise regions of the raw box (box*box, 2; 1 where a pixel is noise),
! the width of the mask's edge and of the observation's taper in pixels
type :: ptcl_prep_setup
    real, allocatable :: rings(:,:,:)
    real, allocatable :: noise(:,:)
    integer           :: box = 0, box_crop = 0, kfrom = 0, edge = 0
end type ptcl_prep_setup

type, abstract :: ptcl_prep_device
  contains
    procedure(prep_load_port),     deferred :: load
    procedure(prep_prepare_port),  deferred :: prepare
    procedure(prep_fetch_port),    deferred :: fetch
    procedure(prep_fetch_obs_port), deferred :: fetch_obs
    procedure(prep_held_port),     deferred :: held_bytes
    procedure(prep_describe_port), deferred :: describe
    procedure(prep_kill_port),     deferred :: kill
end type ptcl_prep_device

abstract interface

    ! takes the pass's geometry; status 0, or message says why not
    subroutine prep_load_port( self, setup, status, message )
        import :: ptcl_prep_device, ptcl_prep_setup
        class(ptcl_prep_device),       intent(inout) :: self
        type(ptcl_prep_setup),         intent(in)    :: setup
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine prep_load_port

    ! The n raw images imgs (box, box, n) with their numbers scalars (PREP_NSCALARS, n): pft holds their polar
    ! transforms (pftsz, shells, n) and ctf the transfer function's magnitude there; with l_obs, obs holds the
    ! transforms of their observations (the cropped, unshifted, tapered images). powers (shells, n) is each
    ! particle's power a shell, summed over the ring
    subroutine prep_prepare_port( self, n, imgs, scalars, l_obs, pft, ctf, obs, powers, status, message )
        import :: ptcl_prep_device, gpu_array
        class(ptcl_prep_device),       intent(inout) :: self
        integer,                       intent(in)    :: n
        real,                          intent(in)    :: imgs(:,:,:), scalars(:,:)
        logical,                       intent(in)    :: l_obs
        class(gpu_array), allocatable, intent(inout) :: pft, ctf, obs
        real,                          intent(out)   :: powers(:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine prep_prepare_port

    ! a prepared batch's polar transforms (pftsz, shells, n) and transfer magnitudes back on the host
    subroutine prep_fetch_port( self, pft, ctf, n, pfts, ctfs, status, message )
        import :: ptcl_prep_device, gpu_array
        class(ptcl_prep_device),       intent(inout) :: self
        class(gpu_array),              intent(in)    :: pft, ctf
        integer,                       intent(in)    :: n
        complex,                       intent(out)   :: pfts(:,:,:)
        real,                          intent(out)   :: ctfs(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine prep_fetch_port

    ! a prepared batch's observations back on the host: planes (0:box_crop/2, -box_crop/2:box_crop/2-1, n), the
    ! transforms of the images with their centres at the origin
    subroutine prep_fetch_obs_port( self, obs, n, planes, status, message )
        import :: ptcl_prep_device, gpu_array
        class(ptcl_prep_device),       intent(inout) :: self
        class(gpu_array),              intent(in)    :: obs
        integer,                       intent(in)    :: n
        complex,                       intent(out)   :: planes(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine prep_fetch_obs_port

    ! the bytes the loaded device holds for a prepared batch of n particles: its slots, rounded up to whole chunks,
    ! by ptcl_prep_held_bytes
    pure integer(int64) function prep_held_port( self, n )
        import :: ptcl_prep_device, int64
        class(ptcl_prep_device), intent(in) :: self
        integer,                 intent(in) :: n
    end function prep_held_port

    ! one line for the log: what the device holds
    function prep_describe_port( self ) result( line )
        import :: ptcl_prep_device
        class(ptcl_prep_device), intent(in) :: self
        character(len=:), allocatable :: line
    end function prep_describe_port

    subroutine prep_kill_port( self )
        import :: ptcl_prep_device
        class(ptcl_prep_device), intent(inout) :: self
    end subroutine prep_kill_port

end interface

contains

    ! The bytes the device holds for a prepared batch of n particles on nk shells of rings of pftsz, one formula for
    ! the holders it makes, the room a match leaves for them and the plan: the transforms (complex), the transfer
    ! magnitudes (real), and the two together
    pure integer(int64) function ptcl_prep_pft_bytes( pftsz, nk, n )
        integer, intent(in) :: pftsz, nk, n
        ptcl_prep_pft_bytes = 8_int64 * int(pftsz, int64) * int(nk, int64) * int(n, int64)
    end function ptcl_prep_pft_bytes

    pure integer(int64) function ptcl_prep_ctf_bytes( pftsz, nk, n )
        integer, intent(in) :: pftsz, nk, n
        ptcl_prep_ctf_bytes = 4_int64 * int(pftsz, int64) * int(nk, int64) * int(n, int64)
    end function ptcl_prep_ctf_bytes

    pure integer(int64) function ptcl_prep_held_bytes( pftsz, nk, n )
        integer, intent(in) :: pftsz, nk, n
        ptcl_prep_held_bytes = ptcl_prep_pft_bytes(pftsz, nk, n) + ptcl_prep_ctf_bytes(pftsz, nk, n)
    end function ptcl_prep_held_bytes

end module simple_ptcl_prep_device
