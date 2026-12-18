!@descr: the continuous view cost's port to a device: sections cut in the particles' frames and their residual sums, in host terms
! The view calculator holds one allocatable of this type; allocated, it is the GPU route of the view cost. Plain
! arrays of default kinds: no name of a calculator and none of a GPU library appears here. An entry is one
! evaluation: a particle slot, a reference and the pose's geometry; its result is VIEW_NSUMS sums a shell.
module simple_pftc_view_device
use simple_gpu_array_device, only: gpu_array
implicit none

public :: pftc_view_device, VIEW_NGEOM, VIEW_NSUMS, VIEW_NLANE, VIEW_NSOL
private

! an entry's geometry: the frame's rows (9), the two tilt directions (6), the cosine and sine of the in-plane
! turn (2) and the shift (2)
integer, parameter :: VIEW_NGEOM = 19
! a shell's sums: the squared residual, the gradient's five terms and the Gauss-Newton matrix's upper triangle by
! columns (15)
integer, parameter :: VIEW_NSUMS = 21
! a solve a device runs: the reference's rotation by columns (9), the start (5), the lower and the upper limits
! (5 each), the shift prior's weight, one over the particle's self-term, its half (1 or 2), the most iterations and
! the three stops (the predicted and the accepted relative reduction, the free gradient)
integer, parameter :: VIEW_NLANE = 31
! its result: the point (5), the cost there with the prior, the cost at the start, its evaluations, and 1 where
! the start was evaluated
integer, parameter :: VIEW_NSOL  = 9

type, abstract :: pftc_view_device
  contains
    procedure(check_refs_port), deferred :: check_refs
    procedure(load_refs_port),  deferred :: load_refs
    procedure(load_ptcls_port), deferred :: load_ptcls
    procedure(capacity_port),   deferred :: capacity
    procedure(eval_port),       deferred :: eval
    procedure(describe_port),   deferred :: describe
    procedure(kill_port),       deferred :: kill
    procedure                            :: load_held => load_held_none
    procedure                            :: solve     => solve_none
end type pftc_view_device

abstract interface

    ! Check a replacement reference bank before the caller allocates its host copy.
    subroutine check_refs_port( self, lw, nrefs, padf, status, message )
        import :: pftc_view_device
        class(pftc_view_device),       intent(in)  :: self
        integer,                       intent(in)  :: lw, nrefs, padf
        integer,                       intent(out) :: status
        character(len=:), allocatable, intent(out) :: message
    end subroutine check_refs_port

    ! The references' lattices replace what the device holds: cube(h,k,m,r) is reference r at the lattice point
    ! (h,k,m) of the padded transform, h >= 0, its Friedel mates left out; padf is the lattice's points a unit of
    ! a section's coordinate. status 0: loaded; otherwise the device holds no references and message says why
    subroutine load_refs_port( self, lw, nrefs, cube, padf, status, message )
        import :: pftc_view_device
        class(pftc_view_device),       intent(inout) :: self
        integer,                       intent(in)    :: lw, nrefs, padf
        complex,          target,      intent(in)    :: cube(0:lw,-lw:lw,-lw:lw,nrefs)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine load_refs_port

    ! The particles of a batch replace what the device holds: their polar transforms and transfer functions on
    ! the half ring of pftsz samples and nk shells from kfrom, and the ring's unit positions ring(:,p). axy is
    ! the shift phase's factor an axis (radians a pixel of shift and unit of coordinate), dang the ring's step
    subroutine load_ptcls_port( self, pftsz, nk, n, kfrom, pfts, ctfs, ring, axy, dang, status, message )
        import :: pftc_view_device
        class(pftc_view_device),       intent(inout) :: self
        integer,                       intent(in)    :: pftsz, nk, n, kfrom
        complex,          target,      intent(in)    :: pfts(pftsz,nk,n)
        real,                          intent(in)    :: ctfs(pftsz,nk,n), ring(2,pftsz), axy(2), dang
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine load_ptcls_port

    ! the entries one call of eval takes at the loaded sizes (at least 1)
    integer function capacity_port( self )
        import :: pftc_view_device
        class(pftc_view_device), intent(in) :: self
    end function capacity_port

    ! n entries: the particle slot and the reference of each, its geometry, and its sums a shell
    subroutine eval_port( self, n, slots, refs, geom, sums, status, message )
        import :: pftc_view_device, VIEW_NGEOM, VIEW_NSUMS
        class(pftc_view_device),       intent(inout) :: self
        integer,                       intent(in)    :: n, slots(n), refs(n)
        real,                          intent(in)    :: geom(VIEW_NGEOM,n)
        real,                          intent(out)   :: sums(:,:,:) ! (VIEW_NSUMS, nk, n)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine eval_port

    function describe_port( self ) result( line )
        import :: pftc_view_device
        class(pftc_view_device), intent(in) :: self
        character(len=:), allocatable :: line
    end function describe_port

    subroutine kill_port( self )
        import :: pftc_view_device
        class(pftc_view_device), intent(inout) :: self
    end subroutine kill_port

end interface

contains

    ! load_ptcls from particles a device left on the GPU: pft and ctf hold n particles on nkh shells from kfrom, of
    ! which the first nk are the band. A device without that form refuses
    subroutine load_held_none( self, pft, ctf, nkh, pftsz, nk, n, kfrom, ring, axy, dang, status, message )
        class(pftc_view_device),       intent(inout) :: self
        class(gpu_array),              intent(in)    :: pft, ctf
        integer,                       intent(in)    :: nkh, pftsz, nk, n, kfrom
        real,                          intent(in)    :: ring(2,pftsz), axy(2), dang
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        status  = 1
        message = 'this device takes no held particles'
    end subroutine load_held_none

    ! n solves run to their ends on the device, each from its entry (slot, reference, the start's geometry) and its
    ! numbers lanes(:,i), under the shells' weights wk (shells, 2 halves): damped Gauss-Newton steps in the box
    ! with the stops of the host's solver. nrounds: the rounds of evaluations. A device without that form refuses
    subroutine solve_none( self, n, slots, refs, geom, lanes, wk, sols, nrounds, status, message )
        class(pftc_view_device),       intent(inout) :: self
        integer,                       intent(in)    :: n, slots(n), refs(n)
        real,                          intent(in)    :: geom(VIEW_NGEOM,n), lanes(VIEW_NLANE,n), wk(:,:)
        real,                          intent(out)   :: sols(VIEW_NSOL,n)
        integer,                       intent(out)   :: nrounds, status
        character(len=:), allocatable, intent(out)   :: message
        sols    = 0.
        nrounds = 0
        status  = 1
        message = 'this device runs no solves'
    end subroutine solve_none

end module simple_pftc_view_device
