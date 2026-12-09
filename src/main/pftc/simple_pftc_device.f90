!@descr: the polar calculator's port to a device: what the calculator asks of its state on a GPU, in host terms
! The calculator holds one allocatable of this type; allocated, it is the GPU route. Plain arrays of default
! kinds and references as labels: no name of the calculator and none of a GPU library appears here.
module simple_pftc_device
implicit none

public :: pftc_device, pftc_tile
public :: TILE_OPENED, TILE_ROWS_SUBMITTED, TILE_ROWS_COLLECTED
private

! the order of a tile's steps
integer, parameter :: TILE_CLOSED = 0, TILE_OPENED = 1, TILE_ROWS_SUBMITTED = 2, TILE_ROWS_COLLECTED = 3

!> the resident state: the calculator's references, for an iteration of a part
type, abstract :: pftc_device
  contains
    procedure(load_refs_port),     deferred :: load_refs
    procedure(tile_capacity_port), deferred :: tile_capacity
    procedure(open_tile_port),     deferred :: open_tile
    procedure(owns_port),          deferred :: owns
    procedure(describe_port),      deferred :: describe
    procedure(kill_port),          deferred :: kill
end type pftc_device

!> One tile's stages: the particles of one half that are scored together, and their intermediate rows. Its
!! owner records the references' generation and the half it was opened for and moves it through its steps
!! (step); an extension holds what the tile keeps between a submit and its collect
type, abstract :: pftc_tile
    private
    integer :: generation = -1     !< the references' generation the tile was opened against
    integer :: stage      = TILE_CLOSED
    logical :: l_even     = .true. !< the half of its particles
  contains
    procedure                           :: opened
    procedure                           :: step
    procedure                           :: get_generation
    procedure                           :: is_even
    procedure(submit_rows_port),  deferred :: submit_rows
    procedure(collect_rows_port), deferred :: collect_rows
    procedure(kill_tile_port),    deferred :: kill
end type pftc_tile

abstract interface

    !> The memoised reference terms of both halves, (2nk, pftsz+1, nrefs, 2) with the even half first, replace
    !! what the device holds. status 0: loaded; otherwise the device holds no references and message says why
    subroutine load_refs_port( self, pftsz, nk, nrefs, ref_terms, status, message )
        import :: pftc_device
        class(pftc_device),            intent(inout) :: self
        integer,                       intent(in)    :: pftsz, nk, nrefs
        complex,                       intent(in)    :: ref_terms(2*nk,pftsz+1,nrefs,2)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
    end subroutine load_refs_port

    !> the particles of one half that fit a tile at the loaded sizes (at least 1)
    integer function tile_capacity_port( self )
        import :: pftc_device
        class(pftc_device), intent(in) :: self
    end function tile_capacity_port

    !> a new tile against the loaded references of one half
    subroutine open_tile_port( self, l_even, tile )
        import :: pftc_device, pftc_tile
        class(pftc_device),            intent(inout) :: self
        logical,                       intent(in)    :: l_even
        class(pftc_tile), allocatable, intent(out)   :: tile
    end subroutine open_tile_port

    !> whether the device opened the tile, against what it holds now
    logical function owns_port( self, tile )
        import :: pftc_device, pftc_tile
        class(pftc_device), intent(in) :: self
        class(pftc_tile),   intent(in) :: tile
    end function owns_port

    !> Scores the dense rows of nptcls particles against nrefs references on the device; the results stay there
    !! until collect_rows. A device may finish the rows before it returns (the MLX device does, one product at a
    !! time, which is what its tile capacity counted): a caller plans no host work between the two calls. The labels
    !! iptcls and irefs name the rows; ptcl_terms are the particles' weighted terms (2nk, pftsz+1, nptcls), norms
    !! their loss normalisations, temps their temperatures, variates each pair's unit variate (nrefs, nptcls)
    subroutine submit_rows_port( self, nptcls, iptcls, nrefs, irefs, pftsz, nk, ptcl_terms, norms, temps, variates )
        import :: pftc_tile
        class(pftc_tile), intent(inout) :: self
        integer,          intent(in)    :: nptcls, nrefs, pftsz, nk
        integer,          intent(in)    :: iptcls(nptcls), irefs(nrefs)
        complex,          intent(in)    :: ptcl_terms(2*nk,pftsz+1,nptcls)
        double precision, intent(in)    :: norms(nptcls)
        real,             intent(in)    :: temps(nptcls), variates(nrefs,nptcls)
    end subroutine submit_rows_port

    !> fetches every pair's drawn distance, drawn rotation and row minimum of the submitted rows
    subroutine collect_rows_port( self, nrefs, nptcls, dists, irots, dmins )
        import :: pftc_tile
        class(pftc_tile), intent(inout) :: self
        integer,          intent(in)    :: nrefs, nptcls
        real,             intent(out)   :: dists(nrefs,nptcls), dmins(nrefs,nptcls)
        integer,          intent(out)   :: irots(nrefs,nptcls)
    end subroutine collect_rows_port

    subroutine kill_tile_port( self )
        import :: pftc_tile
        class(pftc_tile), intent(inout) :: self
    end subroutine kill_tile_port

    !> one line for the log: what the device is and what it holds
    function describe_port( self ) result( line )
        import :: pftc_device
        class(pftc_device), intent(in) :: self
        character(len=:), allocatable :: line
    end function describe_port

    subroutine kill_port( self )
        import :: pftc_device
        class(pftc_device), intent(inout) :: self
    end subroutine kill_port

end interface

contains

    !> the tile is open against the references of generation and for the half l_even
    subroutine opened( self, generation, l_even )
        class(pftc_tile), intent(inout) :: self
        integer,          intent(in)    :: generation
        logical,          intent(in)    :: l_even
        self%generation = generation
        self%l_even     = l_even
        self%stage      = TILE_OPENED
    end subroutine opened

    !> moves the tile from the step before to the step after; false, and nothing moved, when it is elsewhere
    logical function step( self, before, after )
        class(pftc_tile), intent(inout) :: self
        integer,          intent(in)    :: before, after
        step = self%stage == before
        if( step ) self%stage = after
    end function step

    integer function get_generation( self )
        class(pftc_tile), intent(in) :: self
        get_generation = self%generation
    end function get_generation

    logical function is_even( self )
        class(pftc_tile), intent(in) :: self
        is_even = self%l_even
    end function is_even

end module simple_pftc_device
