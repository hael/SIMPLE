!@descr: simple nu filter apply implementation for volume-domain nonuniform filtering
submodule (simple_nu_filter) simple_nu_filter_apply
implicit none
#include "simple_local_flags.inc"

contains

    !> Compose each half from its own candidates using the shared cutoff field.
    module subroutine nu_filter_vols( vol_even, vol_odd, vol_src_even, vol_src_odd, filtered )
        class(image),                       intent(out) :: vol_even, vol_odd
        class(image),                       intent(in)  :: vol_src_even, vol_src_odd
        type(nu_filtered_halves), optional, intent(in)  :: filtered
        integer(timer_int_kind) :: t0
        integer                 :: nrung
        if( L_BENCH_GLOB ) t0 = tic()
        if( .not.allocated(cutoff_finds) ) THROW_HARD('cutoff_finds not allocated; run setup_nu_dmats before nu_filter_vols')
        if( .not.allocated(filtmap)      ) THROW_HARD('filtmap not allocated; run optimize_nu_cutoff_finds before nu_filter_vols')
        if( .not.allocated(nu_mask_vox)  ) THROW_HARD('nu_mask_vox not allocated; run setup_nu_dmats before nu_filter_vols')
        if( nu_aux_replacement_label > 0 )then
            if( .not.allocated(aux_even_bank) .or. .not.allocated(aux_odd_bank) ) &
                &THROW_HARD('missing NU auxiliary replacement volumes; nu_filter_vols')
        endif
        call release_nu_filter_unary_storage
        if( present(filtered) )then
            if( .not. allocated(filtered%coarse) .or. .not. allocated(filtered%packed) ) &
                &THROW_HARD('no candidates kept by setup_nu_dmats; nu_filter_vols')
            if( any(shape(filtered%coarse) /= [ldim(1),ldim(2),ldim(3),2]) ) THROW_HARD('kept candidates of another box')
            nrung = size(cutoff_finds)
            if( nu_aux_replacement_label > 0 ) nrung = nrung - 1
            if( lbound(filtered%packed,2) /= 2 .or. ubound(filtered%packed,2) /= nrung ) THROW_HARD('kept candidates of another bank')
            if( size(filtered%packed,1) /= n_nu_mask ) THROW_HARD('kept candidates of another support')
            call compose_nu_labels_from_kept(filtered, 1, vol_even, aux_even_bank)
            call compose_nu_labels_from_kept(filtered, 2, vol_odd, aux_odd_bank)
        else
            call compose_nu_labels_from_volume(vol_src_even, vol_even, aux_even_bank)
            call compose_nu_labels_from_volume(vol_src_odd, vol_odd, aux_odd_bank)
        endif
        if( L_BENCH_GLOB ) nu_rt_compose = nu_rt_compose + toc(t0)
    end subroutine nu_filter_vols

    !> One volume filtered per label of the current field:
    !! the coarsest filter seeds the whole grid, the mask-packed voxels
    !! then take their own label's Butterworth. The same preparation and filter as
    !! the candidates of setup_nu_dmats (edge taper, FFT), so the voxels are theirs.
    subroutine compose_nu_labels_from_volume( vol_in, vol_out, aux )
        class(image),             intent(in)  :: vol_in
        class(image),             intent(out) :: vol_out
        type(image), allocatable, intent(in)  :: aux(:)
        real(kind=c_float), pointer     :: rmat_filt(:,:,:), rmat_out(:,:,:)
        real,               allocatable :: bwfilter(:)
        type(image) :: vol_in_ft, vol_filt
        integer     :: i, j, k, icut, imask, winsz, lower
        real        :: edge_mean, fraction
        if( any(vol_in%get_ldim() /= ldim)       ) THROW_HARD('apply volume dimensions differ; compose_nu_labels_from_volume')
        if( abs(vol_in%get_smpd() - smpd) > TINY ) THROW_HARD('apply volume smpd differs; compose_nu_labels_from_volume')
        call vol_in_ft%copy(vol_in)
        call vol_in_ft%set_wthreads(.true.)
        if( .not. vol_in_ft%is_ft() )then
            winsz = nint(COSMSKHALFWIDTH)
            call vol_in_ft%taper_edges_vol(winsz, edge_mean)
            call vol_in_ft%fft
        endif
        call vol_filt%new(ldim, smpd)
        call vol_filt%set_ft(.true.)
        call vol_filt%set_wthreads(.true.)
        call vol_out%new(ldim, smpd, wthreads=.false.)
        call vol_out%get_rmat_ptr(rmat_out)
        allocate(bwfilter(box), source=0.)
        call butterworth_filter(cutoff_finds(1), bwfilter)
        call vol_filt%copy_fast(vol_in_ft)
        call vol_filt%apply_filter(bwfilter)
        call vol_filt%ifft
        call vol_filt%get_rmat_ptr(rmat_filt)
        rmat_out(:ldim(1),:ldim(2),:ldim(3)) = rmat_filt(:ldim(1),:ldim(2),:ldim(3))
        do icut = 2, size(cutoff_finds)
            if( nu_label_is_aux_replacement(icut) )then
                call aux(1)%get_rmat_ptr(rmat_filt)
            else
                call butterworth_filter(cutoff_finds(icut), bwfilter)
                call vol_filt%copy_fast(vol_in_ft)
                call vol_filt%apply_filter(bwfilter)
                call vol_filt%ifft
                call vol_filt%get_rmat_ptr(rmat_filt)
            endif
            !$omp parallel do schedule(static) default(shared) private(imask,i,j,k,lower,fraction) proc_bind(close)
            do imask = 1, n_nu_mask
                i = nu_mask_vox(1,imask)
                j = nu_mask_vox(2,imask)
                k = nu_mask_vox(3,imask)
                if( allocated(soft_labels) )then
                    lower = int(soft_labels(imask))
                    fraction = soft_labels(imask) - real(lower)
                    if( icut == lower ) rmat_out(i,j,k) = rmat_filt(i,j,k)
                    if( icut == lower+1 .and. fraction > 0. ) &
                        &rmat_out(i,j,k) = (1.-fraction)*rmat_out(i,j,k) + fraction*rmat_filt(i,j,k)
                else if( filtmap(i,j,k) == icut )then
                    rmat_out(i,j,k) = rmat_filt(i,j,k)
                endif
            end do
            !$omp end parallel do
        end do
        deallocate(bwfilter)
        call vol_in_ft%kill
        call vol_filt%kill
    end subroutine compose_nu_labels_from_volume

    !> compose_nu_labels_from_volume's volume from the candidates setup_nu_dmats kept: the same values per voxel and
    !! label, in the same order, without filtering the half again (ieo 1 even, 2 odd)
    subroutine compose_nu_labels_from_kept( filtered, ieo, vol_out, aux )
        type(nu_filtered_halves), intent(in)  :: filtered
        integer,                  intent(in)  :: ieo
        class(image),             intent(out) :: vol_out
        type(image), allocatable, intent(in)  :: aux(:)
        real(kind=c_float), pointer :: rmat_out(:,:,:), rmat_aux(:,:,:)
        integer :: i, j, k, icut, imask, lower
        real    :: fraction, val
        logical :: l_aux
        call vol_out%new(ldim, smpd, wthreads=.false.)
        call vol_out%get_rmat_ptr(rmat_out)
        !$omp parallel do schedule(static) default(shared) private(k) proc_bind(close)
        do k = 1, ldim(3)
            rmat_out(:ldim(1),:ldim(2),k) = filtered%coarse(:,:,k,ieo)
        end do
        !$omp end parallel do
        nullify(rmat_aux)
        do icut = 2, size(cutoff_finds)
            l_aux = nu_label_is_aux_replacement(icut)
            if( l_aux ) call aux(1)%get_rmat_ptr(rmat_aux)
            !$omp parallel do schedule(static) default(shared) private(imask,i,j,k,lower,fraction,val) proc_bind(close)
            do imask = 1, n_nu_mask
                i = nu_mask_vox(1,imask)
                j = nu_mask_vox(2,imask)
                k = nu_mask_vox(3,imask)
                if( l_aux )then
                    val = rmat_aux(i,j,k)
                else
                    val = filtered%packed(imask,icut,ieo)
                endif
                if( allocated(soft_labels) )then
                    lower = int(soft_labels(imask))
                    fraction = soft_labels(imask) - real(lower)
                    if( icut == lower ) rmat_out(i,j,k) = val
                    if( icut == lower+1 .and. fraction > 0. ) &
                        &rmat_out(i,j,k) = (1.-fraction)*rmat_out(i,j,k) + fraction*val
                else if( filtmap(i,j,k) == icut )then
                    rmat_out(i,j,k) = val
                endif
            end do
            !$omp end parallel do
        end do
    end subroutine compose_nu_labels_from_kept

end submodule simple_nu_filter_apply
