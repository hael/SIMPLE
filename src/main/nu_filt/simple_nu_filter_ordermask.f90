!@descr: density-domain order envelope of nonuniform matching references
! automsk=order: the dense voxels whose NU evidence margin reaches the (1-f) quantile over the dense set, f the
! smallest that keeps NU_ORDER_KEEP of the dense set's cross-half signal finer than the coarsest candidate, closed
! into a soft envelope by the evidence envelope's morphology. Serial selection on purpose: the choice of f must not
! depend on a reduction order. Design and rulings: doc/implementation_notes/planned/automsk_order.md.
submodule (simple_nu_filter) simple_nu_filter_ordermask
implicit none
#include "simple_local_flags.inc"
contains

    module subroutine select_nu_order_mask( margin, dense, fine_even, fine_odd, even, odd, smpd_vol, factor, st )
        use simple_image_msk, only: image_msk
        real,                 intent(in)  :: margin(:,:,:), fine_even(:,:,:), fine_odd(:,:,:), even(:,:,:), odd(:,:,:)
        real,                 intent(in)  :: smpd_vol
        logical,              intent(in)  :: dense(:,:,:)
        real,                 intent(out) :: factor(:,:,:)
        type(nu_order_stats), intent(out) :: st
        type(image_msk)             :: envmask
        real(kind=c_float), pointer :: penv(:,:,:)
        real,     allocatable :: vals(:)
        real(dp), allocatable :: sig(:), above(:)
        integer,  allocatable :: inds(:)
        logical,  allocatable :: ordered(:,:,:)
        real(dp)              :: total, running, kept, kept_ordered, dens, dens_kept, m2, sd
        real                  :: threshold
        integer               :: nd, ifr, it, i, j, k, grow_px, edge_px, n_ccs, bdim(3)
        st = nu_order_stats()
        factor = 1.
        if( any(shape(margin) /= shape(dense)) .or. any(shape(fine_even) /= shape(dense)) .or. &
            &any(shape(fine_odd) /= shape(dense)) .or. any(shape(even) /= shape(dense)) .or. &
            &any(shape(odd) /= shape(dense)) .or. any(shape(factor) /= shape(dense)) ) &
            &THROW_HARD('order mask input dimensions differ')
        if( smpd_vol <= 0. ) THROW_HARD('order mask needs a positive sampling distance')
        bdim = shape(dense)
        nd = count(dense)
        st%n_dense = nd
        if( nd < NU_ORDER_MIN_VOX )then
            st%reason = 'fewer than 1000 dense voxels'
            return
        endif
        vals  = pack(margin, dense)
        sig   = real(pack(fine_even, dense),dp) * real(pack(fine_odd, dense),dp)
        total = sum(sig)
        if( total <= 0._dp )then
            st%reason = 'nonpositive fine cross-half signal'
            return
        endif
        allocate(inds(nd), above(nd))
        do i = 1, nd
            inds(i) = i
        enddo
        call hpsort(vals, inds)
        ! above(i): the fine signal of the voxels whose margin is the i-th smallest or larger
        running = 0._dp
        do i = nd, 1, -1
            running  = running + sig(inds(i))
            above(i) = running
        enddo
        ! lengths in A at this volume's sampling, floored at one voxel as the evidence envelope's
        grow_px = max(1, nint(NU_ENVMASK_GROW_A / smpd_vol))
        edge_px = max(1, nint(NU_ENVMASK_EDGE_A / smpd_vol))
        allocate(ordered(bdim(1),bdim(2),bdim(3)))
        do ifr = 1, 99
            it = min(nd, max(2, nint((1. - real(ifr)*NU_ORDER_FRAC_STEP) * real(nd))))
            threshold = vals(it)
            if( threshold <= 0. ) cycle
            ! the ordered set takes every voxel at the threshold
            do while( it > 1 )
                if( vals(it-1) < threshold ) exit
                it = it - 1
            enddo
            if( above(it) < real(NU_ORDER_KEEP,dp)*total ) cycle
            ! the envelope drops small components: the guard holds on the ordered voxels it keeps
            ordered = dense .and. margin >= threshold
            call envmask%envmask3D_from_lmask(ordered, smpd_vol, grow_px, edge_px, NU_ENVMASK_MINVOL_FRAC, .true., &
                &n_ccs, st%n_ccs_kept)
            if( st%n_ccs_kept < 1 )then
                call envmask%kill_bimg
                cycle
            endif
            call envmask%get_rmat_ptr(penv)
            factor = penv(:bdim(1),:bdim(2),:bdim(3))
            nullify(penv)
            call envmask%kill_bimg
            kept_ordered = 0._dp
            do k=1,bdim(3)
                do j=1,bdim(2)
                    do i=1,bdim(1)
                        if( .not.ordered(i,j,k) ) cycle
                        kept_ordered = kept_ordered + real(factor(i,j,k),dp)**2 * &
                            &real(fine_even(i,j,k),dp)*real(fine_odd(i,j,k),dp)
                    enddo
                enddo
            enddo
            if( kept_ordered < real(NU_ORDER_KEEP,dp)*total ) cycle
            st%fraction  = real(ifr)*NU_ORDER_FRAC_STEP
            st%threshold = threshold
            st%n_ordered = count(ordered)
            st%l_off     = .false.
            exit
        enddo
        if( st%l_off )then
            factor        = 1.
            st%n_ccs_kept = 0
            st%reason     = 'no fraction keeps the fine signal'
            return
        endif
        st%vol_frac = real(sum(real(factor,dp)) / real(product(bdim),dp))
        kept        = 0._dp
        dens        = 0._dp
        dens_kept   = 0._dp
        do k=1,bdim(3)
            do j=1,bdim(2)
                do i=1,bdim(1)
                    if( .not.dense(i,j,k) ) cycle
                    m2        = real(factor(i,j,k),dp)**2
                    sd        = real(even(i,j,k),dp)*real(odd(i,j,k),dp)
                    kept      = kept + m2*real(fine_even(i,j,k),dp)*real(fine_odd(i,j,k),dp)
                    dens      = dens + sd
                    dens_kept = dens_kept + m2*sd
                enddo
            enddo
        enddo
        st%kept_fine = real(kept/total)
        if( dens > 0._dp )then
            st%l_density       = .true.
            st%removed_density = real(1._dp-dens_kept/dens)
        endif
    end subroutine select_nu_order_mask

    module subroutine make_nu_order_mask( core_image, even, odd, lp_smooth, factor, st )
        class(image),         intent(in)    :: core_image, even, odd
        real,                 intent(in)    :: lp_smooth
        type(image),          intent(inout) :: factor
        type(nu_order_stats), intent(out)   :: st
        type(image)                :: evmap, fine_even, fine_odd
        real(c_float), pointer     :: ev(:,:,:), c(:,:,:), e(:,:,:), o(:,:,:), fe(:,:,:), fo(:,:,:), f(:,:,:)
        logical,       allocatable :: dense(:,:,:)
        integer                    :: imask, i, j, k, omitted
        call get_nu_evidence_map(evmap, lp_smooth, NU_ENVMASK_RELATIVE)
        call fine_part(even, fine_even)
        call fine_part(odd, fine_odd)
        call evmap%get_rmat_ptr(ev)
        call core_image%get_rmat_ptr(c)
        call even%get_rmat_ptr(e)
        call odd%get_rmat_ptr(o)
        call fine_even%get_rmat_ptr(fe)
        call fine_odd%get_rmat_ptr(fo)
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
        call select_nu_order_mask(ev(:ldim(1),:ldim(2),:ldim(3)), dense, fe(:ldim(1),:ldim(2),:ldim(3)), &
            &fo(:ldim(1),:ldim(2),:ldim(3)), e(:ldim(1),:ldim(2),:ldim(3)), o(:ldim(1),:ldim(2),:ldim(3)), smpd, &
            &f(:ldim(1),:ldim(2),:ldim(3)), st)
        st%n_unobserved = omitted
        nullify(ev, c, e, o, fe, fo, f)
        call evmap%kill
        call fine_even%kill
        call fine_odd%kill

    contains

        !> what the coarsest candidate's filter leaves out of a half
        subroutine fine_part( half, fine )
            class(image), intent(in)    :: half
            type(image),  intent(inout) :: fine
            type(image)       :: coarse
            real, allocatable :: bwfilter(:)
            allocate(bwfilter(box), source=0.)
            call butterworth_filter(cutoff_finds(1), bwfilter)
            call coarse%copy(half)
            call coarse%set_wthreads(.true.)
            call coarse%fft
            call coarse%apply_filter(bwfilter)
            call coarse%ifft
            call fine%copy(half)
            call fine%subtr(coarse)
            call coarse%kill
        end subroutine fine_part

    end subroutine make_nu_order_mask

    module subroutine report_nu_order_mask( state, st )
        integer,              intent(in) :: state
        type(nu_order_stats), intent(in) :: st
        character(len=24) :: removed
        if( st%l_off )then
            write(logfhandle,'(A,I0,A,A,A,I0)') '>>> NU ORDER MASK: STATE ', state, &
                &', no order envelope this iteration: ', trim(st%reason), '; unobserved dense voxels ', st%n_unobserved
        else
            removed = 'unavailable'
            if( st%l_density ) write(removed,'(F10.4)') st%removed_density
            write(logfhandle,'(A,I0,A,F5.2,A,ES11.3,A,I0,A,I0,A,F7.3,A,F7.4,A,A,A,I0)') &
                &'>>> NU ORDER MASK: STATE ', state, ', f ', st%fraction, ', threshold ', st%threshold, &
                &', ordered voxels ', st%n_ordered, ', components ', st%n_ccs_kept, ', volume % ', 100.*st%vol_frac, &
                &', fine signal kept ', st%kept_fine, ', density signal removed ', trim(adjustl(removed)), &
                &', unobserved dense voxels ', st%n_unobserved
        endif
    end subroutine report_nu_order_mask
end submodule simple_nu_filter_ordermask
