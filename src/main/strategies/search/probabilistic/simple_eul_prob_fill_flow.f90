!@descr: the dense 3D table's fill on the matching device: a batch's particles from rows to refined pairs without a step on the host
! The batch is cut into tiles, runs of one half's particles that are screened on the same lattice. The calculator's
! device matches the tiles: every pair's row with its keyed draw, each particle's pool, the screen of the pooled pairs
! on the lattice of shifts and the fit of the best. The host seeds the particles, gathers a tile's terms when the
! device asks and takes the rows and the refined pairs back.
module simple_eul_prob_fill_flow
use, intrinsic :: iso_fortran_env, only: int64
use omp_lib,                       only: omp_get_thread_num, omp_get_wtime
use simple_defs,                   only: sp, dp
use simple_defs_pftc,              only: PFTC_MAP_WINDOW, PFTC_MAP_DISK, PFTC_MAP_CENTRED, PFTC_MAP_CENTRING, PFTC_MATCH_TILE,&
    &PFTC_TILE_HALF, PFTC_TILE_MAP, PFTC_TILE_CENTRING, PFTC_TILE_COUNT, PFTC_NTILE, PFTC_NPAIR
use simple_error,                  only: simple_exception
use simple_eul_prob_fill,          only: eul_prob_fill
use simple_eul_prob_tab,           only: eul_prob_tab
use simple_eul_prob_tab_utils,     only: disk_radius_px
use simple_pftc_device,            only: pftc_match_source, pftc_shift_lattice
use simple_gpu_array_device,       only: gpu_array
use simple_polarft_calc,           only: polarft_calc
implicit none

public :: eul_prob_fill_flow, flow_batch
private
#include "simple_local_flags.inc"

! A batch as the device sees it: its particles in the tiles' order, and what comes back, by the particle's
! place in that order. A tile is a run of one half's particles that are screened on the same lattice
type, extends(pftc_match_source) :: flow_batch
    class(polarft_calc), pointer     :: calc => null()
    integer,             allocatable :: iptcls(:)    ! the calculator's labels, in the tiles' order
    integer,             allocatable :: order(:)     ! the place in the caller's batch of each of them
    integer,             allocatable :: irefs(:)     ! the calculator's reference of every table reference
    integer,             allocatable :: first(:)     ! a tile's first particle in that order
    integer,             allocatable :: tiles(:,:)   ! a record a tile
    real(dp),            allocatable :: priors(:)    ! the prior's weight of every particle
    real(sp),            allocatable :: dists(:,:)   ! (references, particles) the drawn losses
    real(sp),            allocatable :: lows(:,:)    ! and, in a pass of rows alone, the least losses
    integer,             allocatable :: irots(:,:)   ! and rotations
    real(sp),            allocatable :: pairs(:,:,:) ! (record, pairs a particle, particles) the refined pairs
    logical,             allocatable :: norow(:,:)   ! (references, particles of the caller's batch) the pairs that get no row
    integer                          :: ntiles = 0
  contains
    procedure :: cut        => batch_cut
    procedure :: labels     => batch_labels
    procedure :: gather     => batch_gather
    procedure :: take_rows  => batch_take_rows
    procedure :: take_pairs => batch_take_pairs
    procedure :: held       => batch_held
end type flow_batch

! the matching device's route of the dense fill
type, extends(eul_prob_fill) :: eul_prob_fill_flow
  contains
    procedure :: load
    procedure :: run
    procedure :: route_name
    procedure :: kill
end type eul_prob_fill_flow

contains

    ! Loads the pass of the table on the calculator's matching device, after the iteration's model is set: its
    ! references, the lattices of its shift range and of the prior's disk, its refined pairs. status 0, or message
    ! says what the device refused
    subroutine load( self, tab, status, message )
        class(eul_prob_fill_flow),     intent(inout) :: self
        class(eul_prob_tab),           intent(inout) :: tab
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        integer, allocatable :: irefs(:)
        integer :: i, nper
        if( .not. tab%l_model_set ) THROW_HARD('the iteration model is set before the load; eul_prob_fill_flow')
        allocate(irefs(tab%nrefs))
        do i = 1, tab%nrefs
            irefs(i) = tab%ref_full(i)
        enddo
        nper = tab%projs_ns_model
        if( tab%nstates > 1 ) nper = min(tab%p_ptr%nspace, (tab%projs_ns_model + tab%nstates - 1) / tab%nstates)
        call tab%b_ptr%pftc%load_matcher(tab%nrefs, irefs, tab%p_ptr%nspace, tab%nstates, nper, tab%projs_ns_model,&
            &tab%p_ptr%shift_sigma / tab%p_ptr%smpd, disk_radius_px(tab%p_ptr%shift_sigma, tab%p_ptr%smpd, tab%p_ptr%box), status, message)
        deallocate(irefs)
    end subroutine load

    ! Fills the rows of particles i_first:i_last. Each particle's lattice is its seed's: the window, the disk of its
    ! prior, or the window about a centre the centring lattice finds first. Every draw is keyed on the particle and
    ! the reference, so tiles and their order change nothing but float32 rounding
    subroutine run( self, tab, i_first, i_last )
        class(eul_prob_fill_flow), intent(inout) :: self
        class(eul_prob_tab),       intent(inout) :: tab
        integer,                   intent(in)    :: i_first, i_last
        class(flow_batch), allocatable :: batch
        type(pftc_shift_lattice) :: centring
        integer,  allocatable :: kinds(:)
        real(dp), allocatable :: priors(:)
        real(dp) :: radius_disk, prior_w, t0
        real     :: no_seed(3)
        integer  :: i_loc, ithr, nper, projs_ns, np, j, ncap
        logical  :: no_bank, l_disk, l_prior, l_centring
        call self%new(tab, i_first, i_last)
        if( .not. self%on_map_path() ) THROW_HARD('the matching device fills the map path only; eul_prob_fill_flow')
        allocate(batch)
        call self%match_setup(batch%irefs, nper, projs_ns, radius_disk, prior_w)
        centring   = tab%b_ptr%pftc%match_lattice(PFTC_MAP_CENTRING)
        l_centring = centring%nsh > 0
        np         = i_last - i_first + 1
        ncap       = nper * tab%nstates
        allocate(kinds(i_first:i_last), priors(i_first:i_last))
        !$omp parallel do default(shared) private(i_loc,ithr,no_seed,no_bank,l_disk,l_prior) proc_bind(close) schedule(static)
        do i_loc = i_first, i_last
            ithr    = omp_get_thread_num() + 1
            no_seed = 0.
            no_bank = .false.
            call self%seed(tab, 1, i_loc, tab%pinds(i_loc), ithr, no_seed, no_bank, l_disk, l_prior)
            kinds(i_loc)  = PFTC_MAP_WINDOW
            priors(i_loc) = 0.d0
            if( l_disk )then
                kinds(i_loc) = PFTC_MAP_DISK
                if( l_prior )then
                    priors(i_loc) = prior_w
                    if( l_centring ) kinds(i_loc) = PFTC_MAP_CENTRED
                endif
            endif
        enddo
        !$omp end parallel do
        call batch%cut(tab%b_ptr%pftc, tab%pinds(i_first:i_last), kinds, priors, ncap)
        t0 = omp_get_wtime()
        call tab%b_ptr%pftc%match(batch%ntiles, batch%tiles(:,1:batch%ntiles), batch)
        tab%fill_profile%match_time  = tab%fill_profile%match_time + (omp_get_wtime() - t0)
        tab%fill_profile%match_tiles = tab%fill_profile%match_tiles + int(batch%ntiles, int64)
        !$omp parallel do default(shared) private(j) proc_bind(close) schedule(static)
        do j = 1, np
            call self%take_matched_rows(tab, i_first + batch%order(j) - 1, batch%dists(:,j), batch%irots(:,j))
            call self%take_matched_pairs(tab, i_first + batch%order(j) - 1, batch%pairs(:,:,j))
        enddo
        !$omp end parallel do
        tab%fill_profile%wall_region = tab%fill_profile%wall_region + (omp_get_wtime() - t0)
        deallocate(batch, kinds, priors)
        call self%deliver(tab)
        call self%kill
    end subroutine run

    ! The batch's particles (the calculator's labels pinds, particle i on lattice kinds(i), 0 in a pass of rows alone,
    ! under the prior weight priors(i)) cut into tiles: each half's particles by lattice, in runs of a tile; ncap the
    ! refined pairs a particle. The table's references (irefs) and the pairs without a row (norow) are the caller's
    subroutine batch_cut( self, calc, pinds, kinds, priors, ncap )
        class(flow_batch),           intent(inout) :: self
        class(polarft_calc), target, intent(in)    :: calc
        integer,                     intent(in)    :: pinds(:), kinds(:), ncap
        real(dp),                    intent(in)    :: priors(:)
        integer :: np, n, nt, ih, ikind, i, j, nrefs
        if( .not. allocated(self%irefs) ) THROW_HARD('the table''s references are set before the cut; flow_batch%cut')
        np    = size(pinds)
        nrefs = size(self%irefs)
        self%calc => calc
        allocate(self%iptcls(np), self%order(np), self%priors(np), self%first(np), self%tiles(PFTC_NTILE,np))
        n  = 0
        nt = 0
        do ih = 1, 2
            do ikind = 0, PFTC_MAP_CENTRED
                j = n
                do i = 1, np
                    if( kinds(i) /= ikind ) cycle
                    if( calc%ptcl_iseven(pinds(i)) .neqv. (ih == 1) ) cycle
                    n              = n + 1
                    self%order(n)  = i
                    self%iptcls(n) = pinds(i)
                    self%priors(n) = priors(i)
                    if( modulo(n - j - 1, PFTC_MATCH_TILE) == 0 )then
                        nt                                = nt + 1
                        self%first(nt)                    = n
                        self%tiles(PFTC_TILE_HALF,nt)     = ih
                        self%tiles(PFTC_TILE_MAP,nt)      = ikind
                        self%tiles(PFTC_TILE_CENTRING,nt) = merge(PFTC_MAP_CENTRING, 0, ikind == PFTC_MAP_CENTRED)
                        self%tiles(PFTC_TILE_COUNT,nt)    = 0
                    endif
                    self%tiles(PFTC_TILE_COUNT,nt) = self%tiles(PFTC_TILE_COUNT,nt) + 1
                enddo
            enddo
        enddo
        if( n /= np ) THROW_HARD('a particle on no lattice of the pass; flow_batch%cut')
        self%ntiles = nt
        allocate(self%dists(nrefs,np), self%irots(nrefs,np), self%pairs(PFTC_NPAIR,max(1,ncap),np), self%lows(nrefs,merge(np, 0, ncap < 1)))
        self%pairs = 0.
    end subroutine batch_cut

    subroutine batch_labels( self, itile, n, iptcls )
        class(flow_batch), intent(inout) :: self
        integer,           intent(in)    :: itile, n
        integer,           intent(out)   :: iptcls(n)
        iptcls = self%iptcls(self%first(itile):self%first(itile)+n-1)
    end subroutine batch_labels

    subroutine batch_gather( self, itile, n, x, wc, scalars, variates )
        class(flow_batch), intent(inout) :: self
        integer,           intent(in)    :: itile, n
        real,              intent(inout) :: x(:,:,:,:), wc(:,:,:), scalars(:,:), variates(:,:)
        integer :: f, b, r
        f = self%first(itile)
        call self%calc%match_terms(n, self%iptcls(f:f+n-1), size(self%irefs), self%irefs, self%tiles(PFTC_TILE_MAP,itile),&
            &self%tiles(PFTC_TILE_CENTRING,itile), self%priors(f:f+n-1), x, wc, scalars, variates)
        if( .not. allocated(self%norow) ) return
        do b = 1, n
            do r = 1, size(self%irefs)
                if( self%norow(r,self%order(f+b-1)) ) variates(r,b) = -1.
            enddo
        enddo
    end subroutine batch_gather

    subroutine batch_held( self, itile, n, pft, ctf, nkh, slots, weights )
        class(flow_batch),         intent(inout) :: self
        integer,                   intent(in)    :: itile, n
        class(gpu_array), pointer, intent(out)   :: pft, ctf
        integer,                   intent(out)   :: nkh, slots(n)
        real,                      intent(out)   :: weights(:)
        integer :: f
        f = self%first(itile)
        call self%calc%match_held(n, self%iptcls(f:f+n-1), self%tiles(PFTC_TILE_HALF,itile), pft, ctf, nkh, slots, weights)
    end subroutine batch_held

    subroutine batch_take_rows( self, itile, n, dists, irots, lows, npool )
        class(flow_batch), intent(inout) :: self
        integer,           intent(in)    :: itile, n
        real,              intent(in)    :: dists(:,:), lows(:,:)
        integer,           intent(in)    :: irots(:,:), npool(:,:)
        integer :: b, j, nrefs
        nrefs = size(self%irefs)
        do b = 1, n
            j = self%first(itile) + b - 1
            self%dists(:,j) = dists(1:nrefs,b)
            self%irots(:,j) = irots(1:nrefs,b)
            if( size(self%lows,2) >= j .and. size(lows,2) >= b ) self%lows(:,j) = lows(1:nrefs,b)
        enddo
    end subroutine batch_take_rows

    subroutine batch_take_pairs( self, itile, n, ip, pairs )
        class(flow_batch), intent(inout) :: self
        integer,           intent(in)    :: itile, n, ip(:)
        real,              intent(in)    :: pairs(:,:,:)
        integer :: b, npair
        npair = min(size(pairs,2), size(self%pairs,2))
        do b = 1, n
            self%pairs(:,1:npair,self%first(itile)+ip(b)-1) = pairs(:,1:npair,b)
        enddo
    end subroutine batch_take_pairs

    function route_name( self ) result( name )
        class(eul_prob_fill_flow), intent(in) :: self
        character(len=:), allocatable :: name
        name = 'flow (rows, pools, screens and fits on the GPU)'
    end function route_name

    subroutine kill( self )
        class(eul_prob_fill_flow), intent(inout) :: self
        call self%kill_fill
    end subroutine kill

end module simple_eul_prob_fill_flow
