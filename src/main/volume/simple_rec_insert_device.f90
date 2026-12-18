!@descr: the insertion's port to a device: observations at their poses and weights into a half set's accumulators on a GPU
! The host opens an accumulation with the lattice's numbers, adds batches of poses (each naming the plane of its
! observation, on the host or held on the device) and fetches the finished half lattice. Plain arrays of default
! kinds: no name of a host class and none of a GPU library appears here.
module simple_rec_insert_device
use, intrinsic :: iso_fortran_env, only: int64, real64
use simple_gpu_array_device,       only: gpu_array
implicit none

public :: rec_insert_setup, rec_insert_device, rec_insert_work_bytes
public :: INSERT_NPOSE, INSERT_PS_SHX, INSERT_PS_SHY, INSERT_PS_WL, INSERT_PS_CS, INSERT_PS_DFSUM, INSERT_PS_DFDIFF
public :: INSERT_PS_ANGAST, INSERT_PS_PHSHIFT, INSERT_PS_AMP, INSERT_PS_CTF, INSERT_PS_WEIGHT, INSERT_PS_PLANE
public :: INSERT_CTF_NONE, INSERT_CTF_SIGNED, INSERT_CTF_ABS
private

! A pose's numbers: the phase a step of h and of k of its shift (radians); the wavelength in pixels, half its square
! times the spherical aberration, the defoci's sum and difference, the astigmatism's angle, the phase shift and
! the amplitude contrast's phase; the transfer function's form; the pose's weight; its observation's plane, from 0
integer, parameter :: INSERT_NPOSE = 12
integer, parameter :: INSERT_PS_SHX    = 1, INSERT_PS_SHY = 2, INSERT_PS_WL = 3, INSERT_PS_CS = 4, INSERT_PS_DFSUM = 5
integer, parameter :: INSERT_PS_DFDIFF = 6, INSERT_PS_ANGAST = 7, INSERT_PS_PHSHIFT = 8, INSERT_PS_AMP = 9
integer, parameter :: INSERT_PS_CTF    = 10, INSERT_PS_WEIGHT = 11, INSERT_PS_PLANE = 12
! the transfer function's forms: none; its value; its magnitude
real,    parameter :: INSERT_CTF_NONE  = 0., INSERT_CTF_SIGNED = 1., INSERT_CTF_ABS = 2.

! An accumulation's numbers: the planes' radius r and the squared radius sqlp of the samples that count, the
! period box boxpd of the lattice (the padding times the observations' box), a sample's table lut (4, -r:r, 0:r)
! with k first (its squared spatial frequency, its angle, the two weights of its shell: on the value and on the
! squared transfer), and the point group's operators (3, 3, operators), the identity first
type :: rec_insert_setup
    real, allocatable :: lut(:,:,:)
    real, allocatable :: symmats(:,:,:)
    integer           :: r = 0, sqlp = 0, boxpd = 0
end type rec_insert_setup

type, abstract :: rec_insert_device
  contains
    procedure(insert_open_port),     deferred :: open
    procedure(insert_add_port),      deferred :: add
    procedure(insert_add_held_port), deferred :: add_held
    procedure(insert_fetch_port),    deferred :: fetch
    procedure(insert_describe_port), deferred :: describe
    procedure(insert_kill_port),     deferred :: kill
end type rec_insert_device

abstract interface

    ! opens an empty accumulation; one that was open is dropped. status 0, or message says why not
    subroutine insert_open_port( self, setup, status, message )
        import :: rec_insert_device, rec_insert_setup
        class(rec_insert_device),      intent(inout) :: self
        type(rec_insert_setup),        intent(in)    :: setup
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine insert_open_port

    ! np poses of the host's planes y (0:r, -r:r, nplanes), each sample the conjugate of its mate: their numbers
    ! ps (INSERT_NPOSE, np) and rotations rots (3, 3, np)
    subroutine insert_add_port( self, nplanes, y, np, ps, rots, status, message )
        import :: rec_insert_device
        class(rec_insert_device),      intent(inout) :: self
        integer,                       intent(in)    :: nplanes, np
        complex,                       intent(in)    :: y(:,:,:)
        real,                          intent(in)    :: ps(:,:), rots(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine insert_add_port

    ! np poses of observations held on the device (the transforms of images of box pixels with their centres in
    ! the middle of the box)
    subroutine insert_add_held_port( self, obs, box, np, ps, rots, status, message )
        import :: rec_insert_device, gpu_array
        class(rec_insert_device),      intent(inout) :: self
        class(gpu_array),              intent(in)    :: obs
        integer,                       intent(in)    :: box, np
        real,                          intent(in)    :: ps(:,:), rots(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine insert_add_held_port

    ! The finished half lattice half (3, 0:boxpd/2, boxpd, boxpd), the other two indices from -boxpd/2: the sums
    ! of the weighted values (real and imaginary part) and of the squared transfer, wrapped into the period box
    ! and summed over the point group's operators that map the lattice onto itself. The accumulation is closed
    subroutine insert_fetch_port( self, half, status, message )
        import :: rec_insert_device
        class(rec_insert_device),      intent(inout) :: self
        real,                          intent(out)   :: half(:,:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine insert_fetch_port

    ! one line for the log: what the device holds
    function insert_describe_port( self ) result( line )
        import :: rec_insert_device
        class(rec_insert_device), intent(in) :: self
        character(len=:), allocatable :: line
    end function insert_describe_port

    subroutine insert_kill_port( self )
        import :: rec_insert_device
        class(rec_insert_device), intent(inout) :: self
    end subroutine insert_kill_port

end interface

contains

    ! the device bytes an accumulation of observations of box pixels takes while a batch goes in: the half sphere
    ! of the padded lattice the planes reach, twice (the sums before a chunk and after it)
    pure integer(int64) function rec_insert_work_bytes( box ) result( nbytes )
        integer, intent(in) :: box
        real(real64) :: radius
        radius = 2._real64 * real(box / 2, real64) + 8._real64
        nbytes = 2_int64 * 12_int64 * int(2.1_real64 * radius**3, int64)
    end function rec_insert_work_bytes

end module simple_rec_insert_device
