!@descr: the reconstruction planes of particles (preparation, the plane of one particle) and the reconstruction pass's bench record
module simple_matcher_3Drec
use simple_core_module_api
use simple_timer
use simple_builder,            only: builder
use simple_matcher_ptcl_io,    only: prep_rec_observation_ptcl, killimgbatch, ptcl_read_counts, &
    &write_ptcl_read_bench_context, write_mem_bench_context, take_records, get_rec_observation, pass_team
use simple_memoize_ft_maps,    only: memoize_ft_maps, forget_ft_maps
use simple_fplane_grid,        only: fplane_grid
use simple_parameters,         only: parameters
use simple_eul_prob_tab_utils, only: prob_insert_poses
implicit none

public :: init_rec, prep_imgs4rec, gen_rec_plane, cleanup_rec_buffers
public :: rec_worker_bench, count_inserted_poses
private
#include "simple_local_flags.inc"

type :: rec_worker_bench
    integer                :: nptcls = 0, nimgs = 0, largest_batch = 0
    integer(int64)         :: nposes = 0
    type(ptcl_read_counts) :: reads
    real(timer_int_kind)   :: rt_init = 0., rt_prep = 0., rt_setup = 0., rt_accum = 0., rt_write = 0., rt_tot = 0.
  contains
    procedure :: write => write_rec3D_bench
end type

contains

    !> Appends one reconstruction pass to the partition's REC3D bench file:
    !! reading, preparation, the accumulators' set-up and tear-down, the insertion alone (accumulation) and the
    !! write of the part's accumulators, with the pass's read counts
    subroutine write_rec3D_bench( self, params )
        use simple_bench_io, only: open_bench_report
        class(rec_worker_bench), intent(in) :: self
        class(parameters),       intent(in) :: params
        integer :: fnr
        call open_bench_report(fnr, 'REC3D', iter=params%which_iter, part=params%part, numlen=params%numlen)
        write(fnr,'(a)') '*** BENCHMARK CONTEXT ***'
        write(fnr,'(a,a)')  'rec3D program                       : ', params%prg%to_char()
        write(fnr,'(a,i0)') 'rec3D process partition             : ', params%part
        write(fnr,'(a,i0)') 'rec3D process pid                   : ', params%pid
        write(fnr,'(a,i0)') 'rec3D worker threads                : ', params%nthr
        write(fnr,'(a,i0)') 'rec3D nparts                        : ', params%nparts
        write(fnr,'(a,a)')  'rec3D requested mlx                 : ', trim(params%mlx)
        write(fnr,'(a,i0)') 'rec3D largest batch (particles)     : ', self%largest_batch
        write(fnr,'(a,i0)') 'rec3D nstates                       : ', params%nstates
        write(fnr,'(a,i0)') 'rec3D box                           : ', params%box
        write(fnr,'(a,i0)') 'rec3D box_crop                      : ', params%box_crop
        write(fnr,'(a,i0)') 'rec3D particles                     : ', self%nptcls
        write(fnr,'(a,i0)') 'rec3D particle images inserted      : ', self%nimgs
        write(fnr,'(a,i0)') 'rec3D poses inserted                : ', self%nposes
        call write_mem_bench_context(fnr, 'rec3D')
        call write_ptcl_read_bench_context(fnr, 'rec3D', self%reads)
        write(fnr,'(a)') ''
        write(fnr,'(a)') '*** TIMINGS (s) ***'
        write(fnr,'(a,1x,f0.3)') 'rec3D initialisation                :', self%rt_init
        write(fnr,'(a,1x,f0.3)') 'rec3D particle reading              :', self%reads%rt_read
        write(fnr,'(a,1x,f0.3)') 'rec3D particle preparation          :', self%rt_prep
        write(fnr,'(a,1x,f0.3)') 'rec3D accumulator set-up            :', self%rt_setup
        write(fnr,'(a,1x,f0.3)') 'rec3D accumulation                  :', self%rt_accum
        write(fnr,'(a,1x,f0.3)') 'rec3D partial write                 :', self%rt_write
        write(fnr,'(a,1x,f0.3)') 'rec3D total time                    :', self%rt_tot
        if( self%rt_tot > 0. )then
            write(fnr,'(a,1x,f0.2)') 'rec3D % accounted for               :', &
                &((self%rt_init + self%reads%rt_read + self%rt_prep + self%rt_setup + self%rt_accum + self%rt_write) / self%rt_tot) * 100.
        endif
        call fclose(fnr)
    end subroutine write_rec3D_bench

    !> the poses a reconstruction pass inserts: one per particle image (its committed pose) and one per extra of the
    !! weighted insertion that the search filled with a positive weight
    integer(int64) function count_inserted_poses( pinds, extra ) result( nposes )
        integer,                           intent(in) :: pinds(:)
        type(prob_insert_poses), optional, intent(in) :: extra
        integer :: i, iloc, k
        nposes = int(size(pinds), int64)
        if( .not. present(extra) ) return
        if( extra%nptcls < 1 ) return
        do i = 1,size(pinds)
            if( .not. extra%has(pinds(i)) ) cycle
            iloc = extra%loc(pinds(i))
            do k = 1,extra%nextra(iloc)
                if( extra%w(extra%first(iloc) + k - 1) > 0. ) nposes = nposes + 1_int64
            enddo
        enddo
    end function count_inserted_poses

    !> Release reconstruction-only buffers after the final state is written.
    subroutine cleanup_rec_buffers( build, fplanes )
        use simple_imgarr_utils, only: dealloc_imgarr
        class(builder),                 intent(inout) :: build
        type(fplane_type), allocatable, intent(inout) :: fplanes(:)
        integer :: i
        if( allocated(fplanes) )then
            do i = 1,size(fplanes)
                if( allocated(fplanes(i)%cmplx_plane) )    deallocate(fplanes(i)%cmplx_plane)
                if( allocated(fplanes(i)%ctfsq_plane) )    deallocate(fplanes(i)%ctfsq_plane)
                if( allocated(fplanes(i)%transfer_plane) ) deallocate(fplanes(i)%transfer_plane)
            enddo
            deallocate(fplanes)
        endif
        call dealloc_imgarr(build%img_pad_heap)
        call forget_ft_maps
        call killimgbatch(build)
    end subroutine cleanup_rec_buffers

    !>  Initiates objects required for online volumetric 3d reconstruction
    !>  Does not read images
    !>  cropped explicitly selects the box_crop pad-heap grid for the Fourier-crop
    !!  path. It is explicit rather than inferred from params, so external init_rec
    !!  callers (flex) keep full-size buffers unless they opt in.
    subroutine init_rec( params, build, maxbatchsz, fplanes, cropped )
        use simple_imgarr_utils, only: alloc_imgarr
        class(parameters),              intent(in)    :: params
        class(builder),                 intent(inout) :: build
        integer,                        intent(in)    :: maxbatchsz
        type(fplane_type), allocatable, intent(inout) :: fplanes(:)
        logical,           optional,    intent(in)    :: cropped
        logical :: l_cropped
        l_cropped = .false.
        if( present(cropped) ) l_cropped = cropped
        ! Sigma weighting is part of the Euclidean data objective, independent
        ! of whether the assembly adds the ML prior.
        if( params%cc_objfun == OBJFUN_EUCLID )then
            if( .not. allocated(build%esig%sigma2_noise) )then
                THROW_HARD('sigma2_noise is not allocated for Euclidean reconstruction')
            endif
        endif
        ! allocate convenience CTF & memory aligned objects
        if( allocated(fplanes) )  deallocate(fplanes)
        allocate(fplanes(maxbatchsz))
        ! Heap of padded images. boxpd and box_croppd cover the same physical
        ! extent (box*smpd == box_crop*smpd_crop), so a given Fourier index means
        ! the same spatial frequency on either grid; the cropped one simply stops
        ! at the crop Nyquist, which is all the box_crop reconstructor can hold.
        if( l_cropped )then
            call alloc_imgarr(pass_team(), [params%box_croppd, params%box_croppd, 1], params%smpd_crop, build%img_pad_heap)
        else
            call alloc_imgarr(pass_team(), [params%boxpd, params%boxpd, 1], params%smpd, build%img_pad_heap)
        endif
    end subroutine init_rec

    !> Preprocess particle images for online 3D reconstruction. With crop_imgs, as the cropped 2D restoration
    !! (cavger_update_sums): normalize at the native box, Fourier crop, taper and pad at box_crop without renorm,
    !! shift and CTF in cropped pixels, and the sigma2 range capped at the crop Nyquist the cropped grid spans.
    !! For model comparisons (FLEX's projected model): kfromto, the band (default the sigma2 range of build%esig;
    !! the planes' Nyquist is then capped at it); observation_model, planes holding the whitened observation and
    !! the forward transfer; whiten, whitening by the sigma2 spectra (default with the Euclidean objective).
    !! records: the cropped observations come from the pass's records (take_records accepted pinds), ptcl_imgs unread.
    subroutine prep_imgs4rec( params, build, nptcls, ptcl_imgs, pinds, fplanes, crop_imgs, kfromto, &
        &observation_model, whiten, records )
        use simple_image, only: image
        class(parameters),                  intent(in)    :: params
        class(builder),                     intent(inout) :: build
        integer,                            intent(in)    :: nptcls
        class(image),                       intent(inout) :: ptcl_imgs(nptcls)
        integer,                            intent(in)    :: pinds(nptcls)
        type(fplane_type),                  intent(inout) :: fplanes(nptcls)
        type(image), allocatable, optional, intent(inout) :: crop_imgs(:)
        integer,     optional,              intent(in)    :: kfromto(2)
        logical,     optional,              intent(in)    :: observation_model, whiten, records
        type(fplane_grid) :: grid
        integer           :: i, ithr, kfromto_here(2), box_pd
        logical           :: l_crop, l_band, l_obs, l_whiten, l_records
        l_crop = present(crop_imgs)
        if( l_crop ) l_crop = allocated(crop_imgs)
        l_records = .false.
        if( present(records) ) l_records = records
        if( l_records .and. .not. l_crop ) THROW_HARD('records are cropped observations; prep_imgs4rec')
        l_band = present(kfromto)
        l_obs  = .false.
        if( present(observation_model) ) l_obs = observation_model
        l_whiten = params%cc_objfun == OBJFUN_EUCLID
        if( present(whiten) ) l_whiten = whiten
        if( l_whiten .and. .not. allocated(build%esig%sigma2_noise) )then
            THROW_HARD('whitened reconstruction planes need the sigma2 spectra; prep_imgs4rec')
        endif
        ! logical/physical address mapping for padded Fourier planes
        if( l_crop )then
            call memoize_ft_maps([params%box_croppd, params%box_croppd, 1], params%smpd_crop)
        else
            call memoize_ft_maps([params%boxpd, params%boxpd, 1], params%smpd)
        endif
        ! gridding batch loop
        if( l_band )then
            kfromto_here = kfromto
        else
            kfromto_here = build%esig%get_kfromto()
        endif
        if( l_crop ) kfromto_here(2) = min(kfromto_here(2), params%box_crop/2)
        ! the plane grid of the padded box, once for the call: the spectra's cached one when whitening
        box_pd = merge(params%box_croppd, params%boxpd, l_crop)
        if( l_whiten )then
            call build%esig%prep_fplane_grid(box_pd, kfromto_here(1))
        else
            call grid%new(box_pd)
        endif
        !$omp parallel do default(shared) private(i,ithr) schedule(static) proc_bind(close)
        do i = 1,nptcls
            ithr = omp_get_thread_num() + 1
            if( l_crop )then
                ! backend-neutral crop step (PCG prepares through the same call); the
                ! fused routine below tapers at the cropped box, pads and transforms
                if( l_records )then
                    call get_rec_observation(pinds(i), crop_imgs(ithr), .false.)
                else
                    call prep_rec_observation_ptcl(build, pinds(i), ptcl_imgs(i), crop_imgs(ithr), .false.)
                endif
                call crop_imgs(ithr)%norm_noise_taper_edge_pad_fft(build%lmsk_crop, &
                    &build%img_pad_heap(ithr), renorm=.false.)
            else
                if( build%obs_on_box(pinds(i)) )then
                    call ptcl_imgs(i)%norm_noise_taper_edge_pad_fft(build%lmsk_box, build%img_pad_heap(ithr))
                else
                    call ptcl_imgs(i)%norm_noise_taper_edge_pad_fft(build%lmsk, build%img_pad_heap(ithr))
                endif
            endif
            if( l_whiten )then
                call gen_rec_plane(params, build, pinds(i), build%img_pad_heap(ithr), l_crop, kfromto_here, &
                    &build%esig%fplane, l_whiten, l_obs, l_band, fplanes(i))
            else
                call gen_rec_plane(params, build, pinds(i), build%img_pad_heap(ithr), l_crop, kfromto_here, &
                    &grid, l_whiten, l_obs, l_band, fplanes(i))
            endif
        end do
        !$omp end parallel do
        call grid%kill
    end subroutine prep_imgs4rec

    !> The reconstruction plane of particle iptcl from its padded transform pad_img, prep_imgs4rec's
    !! per-particle step: CTF and shift scaled to the cropped grid when cropped; whitened by the sigma2
    !! spectrum of the particle's half when whiten; with observation_model the plane holds the whitened observation and the
    !! forward transfer; with cap its Nyquist is capped at the band kfromto(2). grid is the plane grid of
    !! pad_img's box, with the spectra attached when whiten (euclid_sigma2%prep_fplane_grid).
    subroutine gen_rec_plane( params, build, iptcl, pad_img, cropped, kfromto, grid, whiten, observation_model, &
        &cap, fplane )
        use simple_image,         only: image
        use simple_euclid_sigma2, only: sigma2_half
        class(parameters), intent(in)    :: params
        class(builder),    intent(inout) :: build
        integer,           intent(in)    :: iptcl, kfromto(2)
        type(fplane_grid), intent(in)    :: grid
        class(image),      intent(inout) :: pad_img
        logical,           intent(in)    :: cropped, whiten, observation_model, cap
        type(fplane_type), intent(inout) :: fplane
        type(ctfparams) :: ctfparms
        real            :: shift(2), crop_factor
        integer         :: ih
        ctfparms = build%spproj%get_ctfparams(params%oritype, iptcl)
        shift    = build%spproj_field%get_2Dshift(iptcl)
        if( cropped )then
            ! shconst is in pixel units of the padded box the image actually has,
            ! and the CTF kernel reads cycles/pixel of the current grid
            crop_factor   = real(params%box_crop) / real(params%box)
            ctfparms%smpd = ctfparms%smpd / crop_factor ! = smpd_crop
            shift         = shift * crop_factor
        endif
        if( whiten )then
            ih = sigma2_half(build%spproj_field%get_eo(iptcl))
            call pad_img%gen_fplane4rec(params%smpd_crop, ctfparms, shift, fplane, grid, half=ih, &
                &store_transfer=observation_model, observation_model=observation_model)
        else
            call pad_img%gen_fplane4rec(params%smpd_crop, ctfparms, shift, fplane, grid, &
                &store_transfer=observation_model, observation_model=observation_model)
        endif
        ! the plane claims no frequency beyond the band (padded units)
        if( cap .and. fplane%nyq > 0 ) fplane%nyq = min(fplane%nyq, max(OSMPL_PAD_FAC, OSMPL_PAD_FAC*kfromto(2)))
    end subroutine gen_rec_plane

end module simple_matcher_3Drec
