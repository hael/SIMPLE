!@descr: test fixture: the polar calculator's port implemented on the host, and a small calculator of random references
! pftc_device_host stands in for the GPU device behind the same port, so that what drives a device runs in every
! build and on a node without a GPU. Its tile answers with the calculator's own block kernel on the labels it is
! given. It counts the loads it is given; its describe() line is what a test sees of a device the calculator owns.
module simple_test_pftc_host_device_fixture
use simple_defs,         only: sp, dp
use simple_defs_pftc,    only: PFTC_DIST_VALID_BELOW
use simple_cmdline,      only: cmdline
use simple_parameters,   only: parameters
use simple_pftc_device,  only: pftc_device, pftc_tile
use simple_polarft_calc, only: polarft_calc, PFTC_BLOCK_NB
use simple_rnd,          only: seed_rnd_fixed, gasdev, rnd_key
implicit none

public :: pftc_device_host, pftc_tile_host, set_host_tile_capacity, host_tiles_opened, make_random_pftc, kill_random_pftc
public :: device_rows_agreement, compare_device_rows
private

!> how a device's dense rows agree with score_block_posterior's on the same pairs (compare_device_rows)
type :: device_rows_agreement
    integer  :: npairs        = 0     !< pairs compared
    integer  :: nchanged      = 0     !< pairs whose drawn rotation differs
    integer  :: nkind         = 0     !< pairs valid on one side and invalid on the other (drawn distance or row minimum)
    integer  :: ncells        = 0     !< values outside abs(device - host) <= 1e-6 + 1e-6 abs(host)
    real(dp) :: max_rel       = 0._dp !< the largest difference of a particle's row (minima, and distances drawn at the same rotation) over the row's largest distance
    integer  :: nchanged_host = 0     !< the control: pairs whose drawn rotation differs between the host's per-pair kernel (gen_posterior_val) and its block kernel
  contains
    procedure :: draws_within_rate
end type device_rows_agreement

! the particles a stand-in tile holds: the test's to set, before the device is asked
integer :: host_tile_capacity = 64
! the stand-in tiles opened in this process
integer :: ntiles_opened      = 0

type, extends(pftc_device) :: pftc_device_host
    private
    class(polarft_calc), pointer :: calc     => null() !< the calculator whose kernels answer
    integer                      :: nloads   = 0       !< load_refs calls answered
    integer                      :: nrefs    = 0       !< the references of the last load
    logical                      :: l_refuse = .false. !< refuse every load, as a device without room would
  contains
    procedure :: new
    procedure :: load_refs
    procedure :: tile_capacity
    procedure :: open_tile
    procedure :: owns
    procedure :: describe
    procedure :: kill
end type pftc_device_host

!> a tile on the host: the rows of its particles from score_block_posterior, kept from the submit to the collect
type, extends(pftc_tile) :: pftc_tile_host
    private
    class(polarft_calc), pointer     :: calc => null()
    real(sp),            allocatable :: dists(:,:), dmins(:,:)
    integer,             allocatable :: irots(:,:)
  contains
    procedure :: submit_rows
    procedure :: collect_rows
    procedure :: kill => kill_tile
end type pftc_tile_host

! the fixture calculator keeps a reference to its sigma2: module lifetime
real(sp), allocatable, target :: fixture_sigma2(:,:)

contains

    subroutine new( self, calc, refuse )
        class(pftc_device_host),     intent(inout) :: self
        class(polarft_calc), target, intent(in)    :: calc
        logical,                     intent(in)    :: refuse
        call self%kill
        self%calc     => calc
        self%l_refuse = refuse
    end subroutine new

    subroutine load_refs( self, pftsz, nk, nrefs, ref_terms, status, message )
        class(pftc_device_host),       intent(inout) :: self
        integer,                       intent(in)    :: pftsz, nk, nrefs
        complex,                       intent(in)    :: ref_terms(2*nk,pftsz+1,nrefs,2)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        message = ''
        if( self%l_refuse )then
            status     = 1
            message    = 'the host stand-in was told to refuse'
            self%nrefs = 0
            return
        endif
        status      = 0
        self%nloads = self%nloads + 1
        self%nrefs  = nrefs
    end subroutine load_refs

    subroutine set_host_tile_capacity( n )
        integer, intent(in) :: n
        host_tile_capacity = max(1, n)
    end subroutine set_host_tile_capacity

    integer function host_tiles_opened()
        host_tiles_opened = ntiles_opened
    end function host_tiles_opened

    integer function tile_capacity( self )
        class(pftc_device_host), intent(in) :: self
        tile_capacity = host_tile_capacity
    end function tile_capacity

    subroutine open_tile( self, l_even, tile )
        class(pftc_device_host),       intent(inout) :: self
        logical,                       intent(in)    :: l_even
        class(pftc_tile), allocatable, intent(out)   :: tile
        ntiles_opened = ntiles_opened + 1
        allocate(pftc_tile_host :: tile)
        select type( t => tile )
            type is( pftc_tile_host )
                t%calc => self%calc
        end select
    end subroutine open_tile

    logical function owns( self, tile )
        class(pftc_device_host), intent(in) :: self
        class(pftc_tile),        intent(in) :: tile
        owns = .false.
        select type( tile )
            type is( pftc_tile_host )
                owns = associated(tile%calc, self%calc)
        end select
    end function owns

    !> the rows at once, in blocks of the kernel's size; the arrays of the port are not read: the kernel takes
    !! the calculator's own for the labels
    subroutine submit_rows( self, nptcls, iptcls, nrefs, irefs, pftsz, nk, ptcl_terms, norms, temps, variates )
        class(pftc_tile_host), intent(inout) :: self
        integer,               intent(in)    :: nptcls, nrefs, pftsz, nk
        integer,               intent(in)    :: iptcls(nptcls), irefs(nrefs)
        complex,               intent(in)    :: ptcl_terms(2*nk,pftsz+1,nptcls)
        double precision,      intent(in)    :: norms(nptcls)
        real,                  intent(in)    :: temps(nptcls), variates(nrefs,nptcls)
        integer :: b0, b1
        allocate(self%dists(nrefs,nptcls), self%dmins(nrefs,nptcls), self%irots(nrefs,nptcls))
        do b0 = 1, nptcls, PFTC_BLOCK_NB
            b1 = min(nptcls, b0 + PFTC_BLOCK_NB - 1)
            call self%calc%score_block_posterior(b1-b0+1, iptcls(b0:b1), nrefs, irefs, temps(b0:b1), self%dists(:,b0:b1),&
                &self%irots(:,b0:b1), dmins=self%dmins(:,b0:b1))
        end do
    end subroutine submit_rows

    subroutine collect_rows( self, nrefs, nptcls, dists, irots, dmins )
        class(pftc_tile_host), intent(inout) :: self
        integer,               intent(in)    :: nrefs, nptcls
        real,                  intent(out)   :: dists(nrefs,nptcls), dmins(nrefs,nptcls)
        integer,               intent(out)   :: irots(nrefs,nptcls)
        dists = self%dists
        irots = self%irots
        dmins = self%dmins
    end subroutine collect_rows

    subroutine kill_tile( self )
        class(pftc_tile_host), intent(inout) :: self
        self%calc => null()
        if( allocated(self%dists) ) deallocate(self%dists, self%dmins, self%irots)
    end subroutine kill_tile

    function describe( self ) result( line )
        class(pftc_device_host), intent(in) :: self
        character(len=:), allocatable :: line
        character(len=64) :: buf
        write(buf,'(A,I0,A,I0,A)') 'host stand-in, ', self%nloads, ' load(s), ', self%nrefs, ' references'
        line = trim(buf)
    end function describe

    subroutine kill( self )
        class(pftc_device_host), intent(inout) :: self
        self%calc     => null()
        self%nloads   = 0
        self%nrefs    = 0
        self%l_refuse = .false.
    end subroutine kill

    !> The dense rows of particles iptcls (one half, l_even) against references irefs from the calculator's device,
    !! in tiles of tile_size particles, beside the block kernel's on the host.
    !! scope is the calculator's draw scope. dd, di and dm return the device's drawn distances, rotations and
    !! row minima
    subroutine compare_device_rows( calc, scope, l_even, n, iptcls, nr, irefs, tile_size, agree, dd, di, dm, l_control )
        use simple_pftc_device, only: pftc_tile
        class(polarft_calc),         intent(inout) :: calc
        type(rnd_key),               intent(in)    :: scope
        logical,                     intent(in)    :: l_even
        integer,                     intent(in)    :: n, nr, tile_size
        integer,                     intent(in)    :: iptcls(n), irefs(nr)
        type(device_rows_agreement), intent(out)   :: agree
        real(sp),                    intent(out)   :: dd(nr,n), dm(nr,n)
        integer,                     intent(out)   :: di(nr,n)
        logical, optional,           intent(in)    :: l_control
        integer,          allocatable :: pi(:,:), hi(:,:)
        real(sp),         allocatable :: hd(:,:), hm(:,:), temps(:)
        class(pftc_tile), allocatable :: tile
        real(sp) :: pd
        real(dp) :: rowmax, dmax, diff
        integer  :: b, b0, b1, r
        logical  :: lh, ld
        allocate(hd(nr,n), hm(nr,n), hi(nr,n), temps(n))
        do b = 1, n
            temps(b) = calc%ptcl_posterior_temp(iptcls(b))
        end do
        do b0 = 1, n, PFTC_BLOCK_NB
            b1 = min(n, b0 + PFTC_BLOCK_NB - 1)
            call calc%score_block_posterior(b1-b0+1, iptcls(b0:b1), nr, irefs, temps(b0:b1), hd(:,b0:b1), hi(:,b0:b1),&
                &dmins=hm(:,b0:b1))
        end do
        do b0 = 1, n, tile_size
            b1 = min(n, b0 + tile_size - 1)
            call calc%open_tile(l_even, tile)
            call calc%submit_tile_rows(tile, b1-b0+1, iptcls(b0:b1), nr, irefs, temps(b0:b1))
            call calc%collect_tile_rows(tile, nr, b1-b0+1, dd(:,b0:b1), di(:,b0:b1), dm(:,b0:b1))
            call tile%kill
            deallocate(tile)
        end do
        agree = device_rows_agreement()
        agree%npairs = n * nr
        do b = 1, n
            ! the row's largest valid distance on the host
            rowmax = 0._dp
            do r = 1, nr
                if( hd(r,b) < PFTC_DIST_VALID_BELOW ) rowmax = max(rowmax, abs(real(hd(r,b), dp)))
                if( hm(r,b) < PFTC_DIST_VALID_BELOW ) rowmax = max(rowmax, abs(real(hm(r,b), dp)))
            end do
            dmax = 0._dp
            do r = 1, nr
                ! the row minimum
                lh = hm(r,b) < PFTC_DIST_VALID_BELOW
                ld = dm(r,b) < PFTC_DIST_VALID_BELOW
                if( lh .neqv. ld )then
                    agree%nkind = agree%nkind + 1
                else if( lh )then
                    diff = abs(real(dm(r,b), dp) - real(hm(r,b), dp))
                    dmax = max(dmax, diff)
                    if( diff > 1.d-6 + 1.d-6 * abs(real(hm(r,b), dp)) ) agree%ncells = agree%ncells + 1
                endif
                ! the drawn distance where the rotation is the same; the draw's place where it is not
                lh = hd(r,b) < PFTC_DIST_VALID_BELOW
                ld = dd(r,b) < PFTC_DIST_VALID_BELOW
                if( lh .neqv. ld )then
                    agree%nkind = agree%nkind + 1
                else if( di(r,b) == hi(r,b) )then
                    if( lh )then
                        diff = abs(real(dd(r,b), dp) - real(hd(r,b), dp))
                        dmax = max(dmax, diff)
                        if( diff > 1.d-6 + 1.d-6 * abs(real(hd(r,b), dp)) ) agree%ncells = agree%ncells + 1
                    endif
                else
                    agree%nchanged = agree%nchanged + 1
                endif
            end do
            if( rowmax > 0._dp ) agree%max_rel = max(agree%max_rel, dmax / rowmax)
        end do
        ! the control: the host's per-pair kernel against its block kernel on the same pairs, keys and temperatures
        if( present(l_control) )then
            if( l_control )then
                allocate(pi(nr,n))
                !$omp parallel do default(shared) private(b,r,pd) proc_bind(close) schedule(static)
                do b = 1, n
                    do r = 1, nr
                        call calc%gen_posterior_val(irefs(r), iptcls(b), [0.,0.], temps(b), pd, pi(r,b))
                    end do
                end do
                !$omp end parallel do
                do b = 1, n
                    do r = 1, nr
                        if( pi(r,b) == hi(r,b) .or. .not. (hd(r,b) < PFTC_DIST_VALID_BELOW) ) cycle
                        agree%nchanged_host = agree%nchanged_host + 1
                    end do
                end do
                deallocate(pi)
            endif
        endif
        deallocate(hd, hm, hi, temps)

    end subroutine compare_device_rows

    !> the changed draws' rule: the device's changed draws against the block kernel at
    !! most twice the control's plus two, and at most 10 in 10,000 pairs; the control must have been counted
    pure logical function draws_within_rate( self )
        class(device_rows_agreement), intent(in) :: self
        draws_within_rate = self%nchanged <= 2 * self%nchanged_host + 2 .and. 1000 * self%nchanged <= self%npairs
    end function draws_within_rate

    !> a calculator of nrefs random references (both halves) and nptcls random particles of alternating halves, no
    !! CTF, the Euclidean objective with two spectra; made, not yet memoised (the caller adopts a device first)
    subroutine make_random_pftc( p, calc, nrefs, nptcls, nthr, nbins )
        class(parameters),   intent(inout) :: p
        class(polarft_calc), intent(inout) :: calc
        integer,             intent(in)    :: nrefs, nptcls, nthr
        integer, optional,   intent(in)    :: nbins !< the angular bins of a half turn, where a test needs larger rows
        integer,        parameter   :: BOX = 48, KFROMTO(2) = [2, 10]
        class(cmdline), allocatable :: cline
        complex(sp),    allocatable :: pft(:,:)
        integer :: iref, iptcl, ieo, k, pp, pftsz
        pftsz = 16
        if( present(nbins) ) pftsz = nbins
        allocate(cline)
        call cline%set('box',     real(BOX))
        call cline%set('smpd',    1.0)
        call cline%set('mskdiam', 40.)
        call cline%set('pftsz',   real(pftsz))
        call cline%set('nptcls',  real(nptcls))
        call cline%set('nthr',    real(nthr))
        call cline%set('ctf',     'no')
        call cline%set('objfun',  'euclid')
        call p%new(cline, silent=.true.)
        call seed_rnd_fixed(20261208)
        call calc%new(p, nrefs, [1,nptcls], KFROMTO)
        allocate(pft(pftsz,KFROMTO(1):KFROMTO(2)))
        do iref = 1,nrefs
            do ieo = 1,2
                do k = KFROMTO(1),KFROMTO(2)
                    do pp = 1,pftsz
                        pft(pp,k) = cmplx(gasdev(), gasdev())
                    enddo
                enddo
                call calc%set_ref_pft(iref, pft, iseven=(ieo == 1))
            enddo
        enddo
        do iptcl = 1,nptcls
            do k = KFROMTO(1),KFROMTO(2)
                do pp = 1,pftsz
                    pft(pp,k) = cmplx(gasdev(), gasdev())
                enddo
            enddo
            call calc%set_eo(iptcl, mod(iptcl,2) == 1)
            call calc%set_ptcl_pft(iptcl, pft)
        enddo
        if( allocated(fixture_sigma2) ) deallocate(fixture_sigma2)
        allocate(fixture_sigma2(KFROMTO(1):KFROMTO(2),2))
        do k = KFROMTO(1),KFROMTO(2)
            fixture_sigma2(k,1) = 20. + 2. * real(k)
            fixture_sigma2(k,2) = 22. + 2. * real(k)
        enddo
        call calc%assign_sigma2_noise(fixture_sigma2)
        deallocate(pft)
        call cline%kill
        deallocate(cline)
    end subroutine make_random_pftc

    subroutine kill_random_pftc( calc )
        class(polarft_calc), intent(inout) :: calc
        call calc%kill
        if( allocated(fixture_sigma2) ) deallocate(fixture_sigma2)
    end subroutine kill_random_pftc

end module simple_test_pftc_host_device_fixture
