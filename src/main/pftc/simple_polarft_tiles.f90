!@descr: polarft class submodule for the device's tile calls: the calculator's arrays gathered for a tile's labels
! A tile is a run of one half's particles scored together on the calculator's device. These calls gather what the
! device needs of the calculator (the particles' terms, their normalisations, the keyed variates) and call the
! port, from one thread outside every parallel region. Without a device they stop.
submodule (simple_polarft_calc) simple_polarft_tiles
use simple_pftc_device, only: TILE_OPENED, TILE_ROWS_SUBMITTED, TILE_ROWS_COLLECTED
use simple_rnd,         only: rnd_keyed, rnd_draw_key, RND_FAM_INPL
#include "simple_local_flags.inc"
implicit none

contains

    !> the particles of one half the device scores in one tile
    module integer function tile_capacity( self )
        class(polarft_calc), intent(in) :: self
        if( .not. allocated(self%device) ) THROW_HARD('a tile needs the calculator''s device; tile_capacity')
        tile_capacity = max(1, self%device%tile_capacity())
    end function tile_capacity

    !> a new tile for particles of one half, against the references as memoised now
    module subroutine open_tile( self, l_even, tile )
        class(polarft_calc),           intent(inout) :: self
        logical,                       intent(in)    :: l_even
        class(pftc_tile), allocatable, intent(out)   :: tile
        if( .not. allocated(self%device) ) THROW_HARD('a tile needs the calculator''s device; open_tile')
        if( self%ref_gen < 1_int64 ) THROW_HARD('the references are not memoized; open_tile')
        call self%device%open_tile(l_even, tile)
        call tile%opened(int(self%ref_life), l_even)
    end subroutine open_tile

    !> Submits the dense rows of the tile's particles iptcls (all of the tile's half) against the references irefs
    !! at the stored shift: score_block_posterior's rows, the keyed in-plane draw of every pair and its row minimum
    module subroutine submit_tile_rows( self, tile, nptcls, iptcls, nrefs, irefs, temps )
        class(polarft_calc), intent(inout) :: self
        class(pftc_tile),    intent(inout) :: tile
        integer,             intent(in)    :: nptcls, nrefs
        integer,             intent(in)    :: iptcls(nptcls), irefs(nrefs)
        real(sp),            intent(in)    :: temps(nptcls)
        complex(sp), allocatable :: terms(:,:,:)
        real(dp),    allocatable :: norms(:)
        real(sp),    allocatable :: variates(:,:)
        integer :: b, i, ir, nbad
        if( OMP_IN_PARALLEL() ) THROW_HARD('a tile is submitted outside every parallel region; submit_tile_rows')
        if( .not. allocated(self%device) ) THROW_HARD('a tile needs the calculator''s device; submit_tile_rows')
        if( .not. self%device%owns(tile) ) THROW_HARD('the tile is not of this calculator''s device; submit_tile_rows')
        if( tile%get_generation() /= int(self%ref_life) ) THROW_HARD('the tile was opened against older references; submit_tile_rows')
        call self%check_ptcl_memo
        call self%check_euclid_weights
        if( self%p_ptr%cc_objfun /= OBJFUN_EUCLID ) THROW_HARD('submit_tile_rows requires objfun=euclid')
        if( .not. self%l_rnd_scope ) THROW_HARD('the posterior draw needs the calculator''s scope; submit_tile_rows')
        if( nptcls < 1 .or. nrefs < 1 ) THROW_HARD('an empty tile; submit_tile_rows')
        if( minval(irefs) < 1 .or. maxval(irefs) > self%nrefs ) THROW_HARD('reference out of range; submit_tile_rows')
        if( .not. tile%step(TILE_OPENED, TILE_ROWS_SUBMITTED) ) THROW_HARD('the tile is not newly opened; submit_tile_rows')
        allocate(terms(2*self%nk,self%pftsz+1,nptcls), norms(nptcls), variates(nrefs,nptcls))
        nbad = 0
        !$omp parallel do default(shared) private(b,i,ir) proc_bind(close) schedule(static) reduction(+:nbad)
        do b = 1,nptcls
            i = self%pinds(iptcls(b))
            if( self%iseven(i) .neqv. tile%is_even() ) nbad = nbad + 1
            terms(:,:,b) = self%ft_ptcl_wterms(:,:,i)
            norms(b)     = self%wsqsum_ptcl_now(iptcls(b)) * real(2*self%nrots, dp)
            do ir = 1,nrefs
                variates(ir,b) = real(rnd_keyed(rnd_draw_key(self%rnd_scope, iptcls(b), RND_FAM_INPL, reference=irefs(ir))))
            enddo
        enddo
        !$omp end parallel do
        if( nbad > 0 ) THROW_HARD('a tile holds particles of one half; submit_tile_rows')
        call tile%submit_rows(nptcls, iptcls, nrefs, irefs, self%pftsz, self%nk, terms, norms, temps, variates)
        deallocate(terms, norms, variates)
    end subroutine submit_tile_rows

    !> fetches each pair's drawn distance, drawn rotation and row minimum of the tile's submitted rows
    module subroutine collect_tile_rows( self, tile, nrefs, nptcls, dists, irots, dmins )
        class(polarft_calc), intent(inout) :: self
        class(pftc_tile),    intent(inout) :: tile
        integer,             intent(in)    :: nrefs, nptcls
        real(sp),            intent(out)   :: dists(nrefs,nptcls), dmins(nrefs,nptcls)
        integer,             intent(out)   :: irots(nrefs,nptcls)
        if( OMP_IN_PARALLEL() ) THROW_HARD('a tile is collected outside every parallel region; collect_tile_rows')
        if( .not. allocated(self%device) ) THROW_HARD('a tile needs the calculator''s device; collect_tile_rows')
        if( .not. self%device%owns(tile) ) THROW_HARD('the tile is not of this calculator''s device; collect_tile_rows')
        if( tile%get_generation() /= int(self%ref_life) ) THROW_HARD('the tile was opened against older references; collect_tile_rows')
        if( .not. tile%step(TILE_ROWS_SUBMITTED, TILE_ROWS_COLLECTED) ) THROW_HARD('the tile''s rows were not submitted; collect_tile_rows')
        call tile%collect_rows(nrefs, nptcls, dists, irots, dmins)
    end subroutine collect_tile_rows

end submodule simple_polarft_tiles
