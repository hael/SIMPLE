!@descr: density-domain order envelope of nonuniform matching references
! automsk=order: the dense voxels whose NU evidence margin reaches the (1-f) quantile over the dense set, f the
! smallest that keeps NU_ORDER_CORE_KEEP of the cross-half signal of every local-resolution level of the core,
! closed into a soft envelope by the evidence envelope's morphology. Serial selection on purpose: the choice of f
! must not depend on a reduction order. Design and rulings: doc/implementation_notes/planned/automsk_order.md.
submodule (simple_nu_filter) simple_nu_filter_ordermask
implicit none
#include "simple_local_flags.inc"
contains

    module subroutine select_nu_order_mask( margin, locres, dense, even, odd, res05, smpd_vol, factor, st, coarsest_lp )
        use simple_image_msk, only: image_msk
        real,                 intent(in)                 :: margin(:,:,:), locres(:,:,:), even(:,:,:), odd(:,:,:), res05
        real,                 intent(in)                 :: smpd_vol
        logical,              intent(in)                 :: dense(:,:,:)
        real,                 intent(out)                :: factor(:,:,:)
        type(nu_order_stats), intent(out)                :: st
        real,                 optional,       intent(in) :: coarsest_lp
        type(image_msk)             :: envmask
        real(kind=c_float), pointer :: penv(:,:,:)
        real,     allocatable :: vals(:), core_margin(:), core_lr(:), levels(:)
        real(dp), allocatable :: core_sig(:), base_lev(:), kept_lev(:)
        integer,  allocatable :: ilev(:)
        logical,  allocatable :: core(:,:,:), ordered(:,:,:)
        real(dp)              :: baseline, sm, peri, peri_kept, fine, fine_kept
        real                  :: threshold, m, coarse_resolution
        integer               :: nd, nc, nlev, ifr, it, ic, i, j, k, grow_px, edge_px, n_ccs, bdim(3)
        st = nu_order_stats()
        factor = 1.
        coarse_resolution = lowpass_limits(1)
        if( present(coarsest_lp) ) coarse_resolution = coarsest_lp
        if( any(shape(margin) /= shape(dense)) .or. any(shape(locres) /= shape(dense)) .or. &
            &any(shape(even) /= shape(dense)) .or. any(shape(odd) /= shape(dense)) .or. &
            &any(shape(factor) /= shape(dense)) ) THROW_HARD('order mask input dimensions differ')
        if( smpd_vol <= 0. ) THROW_HARD('order mask needs a positive sampling distance')
        bdim = shape(dense)
        nd = count(dense)
        st%n_dense = nd
        if( res05 <= 0. )then
            st%reason = 'no positive FSC=0.5 resolution'
            return
        endif
        allocate(core(bdim(1),bdim(2),bdim(3)))
        core = dense .and. locres > 0. .and. locres <= NU_ORDER_CORE_RES_FAC * res05
        nc = count(core)
        st%n_core = nc
        if( nd > 0 ) st%core_share = real(nc) / real(nd)
        if( nc < NU_ORDER_CORE_MIN_VOX )then
            st%reason = 'fewer than 1000 core voxels'
            return
        endif
        vals = pack(margin, dense)
        call hpsort(vals)
        core_margin = pack(margin, core)
        core_sig    = real(pack(even, core),dp) * real(pack(odd, core),dp)
        baseline    = sum(core_sig)
        if( baseline <= 0._dp )then
            st%reason = 'nonpositive core cross-half signal'
            return
        endif
        ! one guard per local-resolution level of the core: the finest levels carry most of the signal
        ! and would otherwise let a coarser core level go
        core_lr = pack(locres, core)
        levels  = core_lr
        call hpsort(levels)
        nlev = 1
        do ic = 2, nc
            if( levels(ic) > levels(nlev) )then
                nlev = nlev + 1
                levels(nlev) = levels(ic)
            endif
        enddo
        allocate(ilev(nc), kept_lev(nlev))
        allocate(base_lev(nlev), source=0._dp)
        do ic = 1, nc
            ilev(ic) = findloc(levels(:nlev), core_lr(ic), dim=1)
            base_lev(ilev(ic)) = base_lev(ilev(ic)) + core_sig(ic)
        enddo
        ! the guard reads the binary ordered set, what the envelope keeps at full weight
        do ifr = 1, 99
            it = min(nd, max(2, nint((1. - real(ifr)*NU_ORDER_FRAC_STEP) * real(nd))))
            threshold = vals(it)
            if( threshold <= 0. ) cycle
            kept_lev = 0._dp
            do ic = 1, nc
                if( core_margin(ic) >= threshold ) kept_lev(ilev(ic)) = kept_lev(ilev(ic)) + core_sig(ic)
            enddo
            if( any(base_lev > 0._dp .and. kept_lev < real(NU_ORDER_CORE_KEEP,dp)*base_lev) ) cycle
            st%fraction  = real(ifr)*NU_ORDER_FRAC_STEP
            st%threshold = threshold
            st%l_off     = .false.
            exit
        enddo
        if( st%l_off )then
            st%reason = 'no fraction satisfies the core guard'
            return
        endif
        allocate(ordered(bdim(1),bdim(2),bdim(3)))
        ordered = dense .and. margin >= st%threshold
        st%n_ordered = count(ordered)
        ! lengths in A at this volume's sampling, floored at one voxel as the evidence envelope's
        grow_px = max(1, nint(NU_ENVMASK_GROW_A / smpd_vol))
        edge_px = max(1, nint(NU_ENVMASK_EDGE_A / smpd_vol))
        call envmask%envmask3D_from_lmask(ordered, smpd_vol, grow_px, edge_px, NU_ENVMASK_MINVOL_FRAC, .true., &
            &n_ccs, st%n_ccs_kept)
        if( st%n_ccs_kept < 1 )then
            st%l_off  = .true.
            st%reason = 'the ordered set has no component'
            return
        endif
        call envmask%get_rmat_ptr(penv)
        factor = penv(:bdim(1),:bdim(2),:bdim(3))
        nullify(penv)
        call envmask%kill_bimg
        st%vol_frac  = real(sum(real(factor,dp)) / real(product(bdim),dp))
        kept_lev  = 0._dp
        peri      = 0._dp
        peri_kept = 0._dp
        fine      = 0._dp
        fine_kept = 0._dp
        ic = 0
        ! array order, as pack: ic follows the core voxels
        do k=1,bdim(3)
            do j=1,bdim(2)
                do i=1,bdim(1)
                    if( .not.dense(i,j,k) ) cycle
                    m  = factor(i,j,k)
                    sm = real(even(i,j,k),dp)*real(odd(i,j,k),dp)
                    if( core(i,j,k) )then
                        ic = ic + 1
                        kept_lev(ilev(ic)) = kept_lev(ilev(ic)) + real(m,dp)**2*sm
                        cycle
                    endif
                    peri = peri + sm
                    peri_kept = peri_kept + real(m,dp)**2*sm
                    if( locres(i,j,k) > 0. .and. locres(i,j,k) < coarse_resolution )then
                        fine = fine + sm
                        fine_kept = fine_kept + real(m,dp)**2*sm
                    endif
                enddo
            enddo
        enddo
        st%kept_core = real(minval(kept_lev/base_lev, mask=base_lev > 0._dp))
        ! dropping small components can take core signal the binary guard counted
        if( st%kept_core < NU_ORDER_CORE_KEEP )then
            factor    = 1.
            st%l_off  = .true.
            st%reason = 'the envelope components drop core signal'
            return
        endif
        if( peri > 0._dp )then
            st%l_peri_signal = .true.
            st%removed_peri = real(1._dp-peri_kept/peri)
        endif
        if( fine > 0._dp )then
            st%l_fine_signal = .true.
            st%kept_fine_peri = real(fine_kept/fine)
        endif
    end subroutine select_nu_order_mask

    module subroutine make_nu_order_mask( core_image, even, odd, res05, lp_smooth, factor, st )
        class(image),         intent(in)    :: core_image, even, odd
        real,                 intent(in)    :: res05, lp_smooth
        type(image),          intent(inout) :: factor
        type(nu_order_stats), intent(out)   :: st
        type(image)                :: evmap, locres
        real(c_float), pointer     :: ev(:,:,:), lr(:,:,:), c(:,:,:), e(:,:,:), o(:,:,:), f(:,:,:)
        logical,       allocatable :: dense(:,:,:)
        integer                    :: imask, i, j, k, omitted
        call get_nu_evidence_map(evmap, lp_smooth, NU_ENVMASK_RELATIVE)
        call get_nu_local_resolution_map(locres)
        call evmap%get_rmat_ptr(ev)
        call locres%get_rmat_ptr(lr)
        call core_image%get_rmat_ptr(c)
        call even%get_rmat_ptr(e)
        call odd%get_rmat_ptr(o)
        call factor%new(ldim, smpd, wthreads=.false.)
        call factor%get_rmat_ptr(f)
        allocate(dense(ldim(1),ldim(2),ldim(3)), source=.false.)
        omitted = 0
        do imask = 1, n_nu_mask
            i = nu_mask_vox(1,imask)
            j = nu_mask_vox(2,imask)
            k = nu_mask_vox(3,imask)
            if( c(i,j,k) < 0.5 ) cycle
            if( nu_observed_mask(imask) )then
                dense(i,j,k) = .true.
            else
                omitted = omitted + 1
            endif
        enddo
        ! smpd is the sampling of the filtered pair (smpd_crop in assembly)
        call select_nu_order_mask(ev(:ldim(1),:ldim(2),:ldim(3)), lr(:ldim(1),:ldim(2),:ldim(3)), dense, &
            &e(:ldim(1),:ldim(2),:ldim(3)), o(:ldim(1),:ldim(2),:ldim(3)), res05, smpd, &
            &f(:ldim(1),:ldim(2),:ldim(3)), st, coarsest_lp=nu_label_lowpass_limit(1))
        st%n_unobserved = omitted
        nullify(ev, lr, c, e, o, f)
        call evmap%kill
        call locres%kill
    end subroutine make_nu_order_mask

    module subroutine report_nu_order_mask( state, st )
        integer,              intent(in) :: state
        type(nu_order_stats), intent(in) :: st
        character(len=24) :: removed, kept_fine
        if( st%l_off )then
            write(logfhandle,'(A,I0,A,A,A,I0)') '>>> NU ORDER MASK: STATE ', state, &
                &', no order envelope this iteration: ', trim(st%reason), '; unobserved dense voxels ', st%n_unobserved
        else
            removed = 'unavailable'
            kept_fine = 'unavailable'
            if( st%l_peri_signal ) write(removed,'(F10.4)') st%removed_peri
            if( st%l_fine_signal ) write(kept_fine,'(F10.4)') st%kept_fine_peri
            write(logfhandle,'(A,I0,A,F5.2,A,ES11.3,A,I0,A,I0,A,F7.3,A,F7.4,A,A,A,A,A,F7.4,A,I0)') &
                &'>>> NU ORDER MASK: STATE ', state, ', f ', st%fraction, ', threshold ', st%threshold, &
                &', ordered voxels ', st%n_ordered, ', components ', st%n_ccs_kept, ', volume % ', 100.*st%vol_frac, &
                &', K_core ', st%kept_core, ', removed around core ', trim(adjustl(removed)), &
                &', kept fine outside core ', trim(adjustl(kept_fine)), ', core share ', st%core_share, &
                &', unobserved dense voxels ', st%n_unobserved
        endif
    end subroutine report_nu_order_mask
end submodule simple_nu_filter_ordermask
