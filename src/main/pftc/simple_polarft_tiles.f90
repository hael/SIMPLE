!@descr: polarft class submodule for the device's tile calls: the calculator's arrays gathered for a tile's labels
! A tile is a run of one half's particles scored together on the calculator's device. These calls gather what the
! device needs of the calculator (the particles' terms, their normalisations, the keyed variates) and call the
! port, from one thread: outside every parallel region, or the primary thread of one. Without a device they stop.
submodule (simple_polarft_calc) simple_polarft_tiles
use simple_pftc_device, only: TILE_OPENED, TILE_ROWS_SUBMITTED, TILE_ROWS_COLLECTED, TILE_JOINT_INPL_SCREEN_SUBMITTED, TILE_JOINT_INPL_SCREEN_COLLECTED
use simple_rnd,         only: rnd_keyed, rnd_draw_key, RND_FAM_INPL
use omp_lib,            only: omp_get_level, omp_get_ancestor_thread_num
#include "simple_local_flags.inc"
implicit none

contains

    !> whether the caller is outside every parallel region or the primary thread of every region that encloses it
    logical function on_primary_thread()
        integer :: lev
        on_primary_thread = .true.
        do lev = 1, omp_get_level()
            if( omp_get_ancestor_thread_num(lev) /= 0 ) on_primary_thread = .false.
        end do
    end function on_primary_thread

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
        if( .not. on_primary_thread() ) THROW_HARD('a tile is submitted from the primary thread; submit_tile_rows')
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
        if( .not. on_primary_thread() ) THROW_HARD('a tile is collected from the primary thread; collect_tile_rows')
        if( .not. allocated(self%device) ) THROW_HARD('a tile needs the calculator''s device; collect_tile_rows')
        if( .not. self%device%owns(tile) ) THROW_HARD('the tile is not of this calculator''s device; collect_tile_rows')
        if( tile%get_generation() /= int(self%ref_life) ) THROW_HARD('the tile was opened against older references; collect_tile_rows')
        if( .not. tile%step(TILE_ROWS_SUBMITTED, TILE_ROWS_COLLECTED) ) THROW_HARD('the tile''s rows were not submitted; collect_tile_rows')
        call tile%collect_rows(nrefs, nptcls, dists, irots, dmins)
    end subroutine collect_tile_rows

    !> Submits the joint in-plane screen of the tile's candidate pairs, the stage after its rows were collected: particle iptcls(b)
    !! (of the tile's half) on map imaps(b) at temps(:,b) (the mode's temperature, the map's prior weight, the physical
    !! temperature), pairs grouped by particle. No copy is made here: the tile gets what the shifted memo makes a
    !! copy from (the rows that do not depend on the shift, the particle's transform under its transfer function, the
    !! half's weights and each map's shift phases). centres(:,b) moves the particle's lattice to that shift in its
    !! axes (zero: the map's own). A tile takes the stage again after a collect: the centring disk first, then the
    !! boxes. A tile without a candidate pair takes the step and asks nothing of the device
    module subroutine submit_tile_joint_inpl_screen( self, tile, nptcls, iptcls, imaps, temps, centres, npairs, pair_ptcl, irefs )
        class(polarft_calc), target, intent(inout) :: self
        class(pftc_tile),            intent(inout) :: tile
        integer,                     intent(in)    :: nptcls, npairs
        integer,                     intent(in)    :: iptcls(nptcls), imaps(nptcls), pair_ptcl(npairs), irefs(npairs)
        real(dp),                    intent(in)    :: temps(3,nptcls)
        real(sp),                    intent(in)    :: centres(2,nptcls)
        complex(sp), allocatable :: shared(:,:,:), ptcl_ctf(:,:,:), phases(:,:,:,:)
        real(sp),    allocatable :: rnorms(:), weights(:), geo(:,:,:), xys(:,:,:,:)
        complex(sp), pointer     :: shmat(:,:)
        integer :: nkb, nsh_max, imap, b, m, p, q, i, k, k0, ithr, nshs(NSHIFTMAPS), kb(2), nbad
        if( .not. on_primary_thread() ) THROW_HARD('a tile is submitted from the primary thread; submit_tile_joint_inpl_screen')
        if( .not. allocated(self%device) ) THROW_HARD('a tile needs the calculator''s device; submit_tile_joint_inpl_screen')
        if( .not. self%device%owns(tile) ) THROW_HARD('the tile is not of this calculator''s device; submit_tile_joint_inpl_screen')
        if( tile%get_generation() /= int(self%ref_life) ) THROW_HARD('the tile was opened against older references; submit_tile_joint_inpl_screen')
        call self%check_ptcl_memo
        call self%check_euclid_weights
        if( self%p_ptr%cc_objfun /= OBJFUN_EUCLID ) THROW_HARD('submit_tile_joint_inpl_screen requires objfun=euclid')
        if( .not. allocated(self%srgeom) ) THROW_HARD('no rows; setup_shiftrows first; submit_tile_joint_inpl_screen')
        if( nptcls < 0 .or. npairs < 0 ) THROW_HARD('a negative count; submit_tile_joint_inpl_screen')
        if( npairs > 0 )then
            if( minval(irefs) < 1 .or. maxval(irefs) > self%nrefs ) THROW_HARD('reference out of range; submit_tile_joint_inpl_screen')
            if( minval(pair_ptcl) < 1 .or. maxval(pair_ptcl) > nptcls ) THROW_HARD('a pair of no particle of the tile; submit_tile_joint_inpl_screen')
            do q = 2, npairs
                if( pair_ptcl(q) < pair_ptcl(q-1) ) THROW_HARD('the pairs are grouped by particle; submit_tile_joint_inpl_screen')
            enddo
        endif
        ! the maps' rows, as set up for the shift maps built now, and the band they share
        nkb  = 0
        nshs = 0
        if( nptcls > 0 )then
            if( minval(imaps) < 1 .or. maxval(imaps) > NSHIFTMAPS ) THROW_HARD('no such shift map; submit_tile_joint_inpl_screen')
        endif
        do imap = 1, NSHIFTMAPS
            ! the maps the tile's particles take
            if( .not. any(imaps == imap) ) cycle
            if( self%srgeom(imap)%nsh < 1 ) cycle
            if( self%srgeom(imap)%map_builds /= self%sm_builds .or. .not. self%has_shiftmap(imap) )then
                THROW_HARD('a map was built after setup_shiftrows; submit_tile_joint_inpl_screen')
            endif
            if( nkb > 0 .and. self%srgeom(imap)%nkb /= nkb ) THROW_HARD('the maps'' rows do not share a band; submit_tile_joint_inpl_screen')
            nkb        = self%srgeom(imap)%nkb
            nshs(imap) = self%srgeom(imap)%nsh
        enddo
        if( nptcls > 0 )then
            if( any(nshs(imaps) < 1) ) THROW_HARD('no rows of a particle''s map; submit_tile_joint_inpl_screen')
        endif
        if( .not. tile%step(TILE_ROWS_COLLECTED, TILE_JOINT_INPL_SCREEN_SUBMITTED) )then
            ! or its screen was, and it is screened again
            if( .not. tile%step(TILE_JOINT_INPL_SCREEN_COLLECTED, TILE_JOINT_INPL_SCREEN_SUBMITTED) )then
                THROW_HARD('the tile''s rows were not collected; submit_tile_joint_inpl_screen')
            endif
        endif
        if( npairs < 1 ) return
        nsh_max = max(1, maxval(nshs))
        k0 = self%kfromto(1)
        allocate(rnorms(nptcls), weights(nkb), shared(nkb,self%pftsz+1,nptcls), ptcl_ctf(self%pftsz,nkb,nptcls))
        ! the half's weights of the shifted rows, as the shifted memo scales them
        weights = -2._sp * self%sigma2_wk(k0:k0+nkb-1,merge(1, 2, tile%is_even()))
        nbad = 0
        ! each particle's rows that do not depend on a shift, and its transform under its transfer function
        !$omp parallel do default(shared) private(b,i,k,kb,ithr,shmat) proc_bind(close) schedule(static) reduction(+:nbad)
        do b = 1, nptcls
            i = self%pinds(iptcls(b))
            if( self%iseven(i) .neqv. tile%is_even() ) nbad = nbad + 1
            shared(:,:,b) = self%ft_ptcl_wterms(1:nkb,:,i)
            do k = 1, nkb
                if( self%with_ctf )then
                    ptcl_ctf(:,k,b) = self%pfts_ptcls(:,k0+k-1,i) * self%ctfmats(:,k0+k-1,i)
                else
                    ptcl_ctf(:,k,b) = self%pfts_ptcls(:,k0+k-1,i)
                endif
            enddo
            if( any(centres(:,b) /= 0.) )then
                ! the particle moved to its centre, as a copy is moved to its shift
                ithr  =  omp_get_thread_num() + 1
                shmat => self%heap_vars(ithr)%shmat
                call self%gen_shmat4aln(ithr, centres(:,b), shmat)
                do k = 1, nkb
                    ptcl_ctf(:,k,b) = ptcl_ctf(:,k,b) * conjg(shmat(:,k0+k-1))
                enddo
            endif
            kb        = self%shiftmap(imaps(b))%get_kfromto()
            rnorms(b) = real(1.d0 / (self%wsqsum_ptcl_band(iptcls(b), kb(2)) * real(2 * self%nrots, dp)), sp)
        enddo
        !$omp end parallel do
        if( nbad > 0 ) THROW_HARD('a tile holds particles of one half; submit_tile_joint_inpl_screen')
        ! each map's copies: their shift phases as the shifted memo takes them, on the band; inside a region the loop
        ! stays on the calling thread, whose work buffer it uses
        allocate(phases(self%pftsz,nkb,nsh_max,NSHIFTMAPS), source=cmplx(0._sp, 0._sp, kind=sp))
        do imap = 1, NSHIFTMAPS
            if( nptcls < 1 ) exit
            if( .not. any(imaps == imap) ) cycle
            !$omp parallel do if(omp_get_level() == 0) default(shared) private(m,ithr,shmat) proc_bind(close) schedule(static)
            do m = 1, nshs(imap)
                ithr  =  omp_get_thread_num() + 1
                shmat => self%heap_vars(ithr)%shmat
                call self%gen_shmat4aln(ithr, self%srgeom(imap)%sh(:,m), shmat)
                phases(:,:,m,imap) = shmat(:,k0:k0+nkb-1)
            enddo
            !$omp end parallel do
        enddo
        ! each map's copies: their measures and shifts, and each copy's shift in the reference's frame at every rotation
        allocate(geo(5,nsh_max,NSHIFTMAPS), xys(2,self%nrots,nsh_max,NSHIFTMAPS), source=0._sp)
        do imap = 1, NSHIFTMAPS
            ! a map none of the tile's particles takes is not read
            if( nptcls < 1 ) exit
            if( .not. any(imaps == imap) ) cycle
            do m = 1, nshs(imap)
                geo(1,m,imap) = real(self%srgeom(imap)%logarea(m), sp)
                geo(2,m,imap) = real(self%srgeom(imap)%logmult(m), sp)
                geo(3,m,imap) = real(self%srgeom(imap)%rho2(m), sp)
                geo(4:5,m,imap) = self%srgeom(imap)%sh(:,m)
                do p = 1, self%nrots
                    xys(:,p,m,imap) = shift_ptcl2ref(self%srgeom(imap)%sh(:,m), self%get_rot(p))
                enddo
            enddo
        enddo
        call tile%submit_joint_inpl_screen(nptcls, iptcls, imaps, rnorms, temps, centres, npairs, pair_ptcl, irefs, nkb, self%pftsz, shared,&
            &ptcl_ctf, weights, nsh_max, NSHIFTMAPS, nshs, phases, geo, self%nrots, xys)
        deallocate(shared, ptcl_ctf, weights, phases, rnorms, geo, xys)
    end subroutine submit_tile_joint_inpl_screen

    !> fetches each screened pair's mode (rotation, shift in the reference's frame, loss) and physical width; a pair
    !! without a finite loss stops, as the host's joint in-plane screen does. The shift is the copy's, from its particle's centre
    module subroutine collect_tile_joint_inpl_screen( self, tile, npairs, irots, xys, losses, sdevs )
        class(polarft_calc), intent(inout) :: self
        class(pftc_tile),    intent(inout) :: tile
        integer,             intent(in)    :: npairs
        integer,             intent(out)   :: irots(npairs)
        real(sp),            intent(out)   :: xys(2,npairs), losses(npairs), sdevs(npairs)
        if( .not. on_primary_thread() ) THROW_HARD('a tile is collected from the primary thread; collect_tile_joint_inpl_screen')
        if( .not. allocated(self%device) ) THROW_HARD('a tile needs the calculator''s device; collect_tile_joint_inpl_screen')
        if( .not. self%device%owns(tile) ) THROW_HARD('the tile is not of this calculator''s device; collect_tile_joint_inpl_screen')
        if( tile%get_generation() /= int(self%ref_life) ) THROW_HARD('the tile was opened against older references; collect_tile_joint_inpl_screen')
        if( .not. tile%step(TILE_JOINT_INPL_SCREEN_SUBMITTED, TILE_JOINT_INPL_SCREEN_COLLECTED) ) THROW_HARD('the tile''s joint in-plane screen was not submitted; collect_tile_joint_inpl_screen')
        if( npairs < 1 ) return
        call tile%collect_joint_inpl_screen(npairs, irots, xys, losses, sdevs)
        if( minval(irots) < 1 ) THROW_HARD('no finite loss in a pair''s rows; collect_tile_joint_inpl_screen')
    end subroutine collect_tile_joint_inpl_screen

end submodule simple_polarft_tiles
