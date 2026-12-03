!@descr: flex_pca projection-aware latent model: the mean and basis projections, particle preparation, the pair index
module simple_flex_reconstructor_latent_ops
!$ use omp_lib, only: omp_get_thread_num
use simple_flex_pca_planes,     only: flex_plane_store
use simple_core_module_api,     only: fdim, fplane_type, kbwinsz, ori, simple_exception, tic, timer_int_kind, tiny, toc
use simple_flex_lattice_volume, only: flex_lattice_volume
use simple_rec_samples,         only: rec_samples
use simple_builder,             only: builder
use simple_image,               only: image
use simple_matcher_ptcl_io,     only: ptcl_read_session
use simple_matcher_3Drec,       only: prep_imgs4rec, gen_rec_plane
use simple_fplane_grid,         only: fplane_grid
use simple_memoize_ft_maps,     only: memoize_ft_maps
use simple_parameters,          only: parameters
implicit none

public :: project_fplanes_mean_basis, LATENT_WDIM
!> the projection-aware latent model (merged from simple_flex_projected_latent_model)
public :: planes_batch_load, prep_imgs4projected_model, projected_model_kfromto, pair_index
private
#include "simple_local_flags.inc"

!> the KB window width of the particle-plane samplers (the polar bank's 2D gather)
integer, parameter :: LATENT_WDIM = 2 * ceiling(KBWINSZ - 0.5) + 1


contains

    !> The mean's and the basis volumes' central sections (S) at the samples of plane fpl_ref (orientation o),
    !! times the forward transfer with apply_ctf_amp: one sample set (the thread's), gathered from every volume
    subroutine project_fplanes_mean_basis( mean_vol, basis_vols, o, fpl_ref, samples, mean_fpl, basis_fpls, apply_ctf_amp )
        type(flex_lattice_volume), intent(in)    :: mean_vol
        type(flex_lattice_volume), intent(in)    :: basis_vols(:)
        class(ori),                intent(inout) :: o
        class(fplane_type),        intent(in)    :: fpl_ref
        type(rec_samples),         intent(inout) :: samples
        type(fplane_type),         intent(inout) :: mean_fpl
        type(fplane_type),         intent(inout) :: basis_fpls(:)
        logical,                   intent(in)    :: apply_ctf_amp
        integer :: q
        if( .not. allocated(fpl_ref%cmplx_plane) )then
            THROW_HARD('reference Fourier plane does not exist; project_fplanes_mean_basis')
        endif
        if( size(basis_fpls) < size(basis_vols) )then
            THROW_HARD('basis output plane array too small; project_fplanes_mean_basis')
        endif
        call mean_vol%plane_samples(samples, o, fpl_ref)
        call mean_vol%put_plane(samples, fpl_ref, mean_fpl, apply_ctf_amp)
        do q = 1, size(basis_vols)
            call basis_vols(q)%put_plane(samples, fpl_ref, basis_fpls(q), apply_ctf_amp)
        end do
    end subroutine project_fplanes_mean_basis

    integer pure function pair_index( q, r ) result( ipair )
        integer, intent(in) :: q, r
        ipair = (r * (r - 1)) / 2 + q
    end function pair_index

    !> Serve a batch from the resident store when possible; otherwise read, prepare and retain it.
    subroutine planes_batch_load( plane_store, params, build, n, pinds, batchlims, fpls, cached, reads, sec_read, sec_prep )
        class(flex_plane_store),        intent(inout)           :: plane_store
        class(parameters),              intent(in)              :: params
        class(builder),                 intent(inout)           :: build
        integer,                        intent(in)              :: n, pinds(n), batchlims(2)
        type(fplane_type),              intent(inout)           :: fpls(:)
        logical,                        intent(in)              :: cached
        class(ptcl_read_session),       intent(inout)           :: reads !< the read session of the pass
        real(timer_int_kind),           optional, intent(inout) :: sec_read, sec_prep
        integer(timer_int_kind) :: t
        integer                 :: batchsz
        logical                 :: found
        batchsz = batchlims(2) - batchlims(1) + 1
        call plane_store%fetch(pinds(batchlims(1):batchlims(2)), fpls(:batchsz), cached, found, sec_read)
        if( found ) return
        t = tic()
        if( cached )then
            call plane_store%read_cache_batch(params, n, pinds, batchlims)
        else
            call reads%read(params, build, n, pinds, batchlims)
        endif
        if( present(sec_read) ) sec_read = sec_read + toc(t)
        t = tic()
        call prep_imgs4projected_model(params, build, batchsz, build%imgbatch(:batchsz), &
            &pinds(batchlims(1):batchlims(2)), fpls(:batchsz), cached=cached, plane_store=plane_store)
        if( present(sec_prep) ) sec_prep = sec_prep + toc(t)
        call plane_store%store(pinds(batchlims(1):batchlims(2)), fpls(:batchsz))
    end subroutine planes_batch_load

    !> The projected model's particle planes, prepared as the reconstruction prepares them (prep_imgs4rec):
    !! on the projected model's band, as observation-model planes (whitened observation and forward
    !! transfer), whitened when ML regularization is on. cached: the batch comes from the plane cache, which
    !! holds the full-box preparation's padded transform on the box_crop grid, so only the plane generation
    !! (gen_rec_plane) runs, on the cropped grid.
    subroutine prep_imgs4projected_model( params, build, nptcls, ptcl_imgs, pinds, fplanes, cached, plane_store )
        class(parameters),       intent(in)           :: params
        class(builder),          intent(inout)        :: build
        integer,                 intent(in)           :: nptcls
        class(image),            intent(inout)        :: ptcl_imgs(nptcls)
        integer,                 intent(in)           :: pinds(nptcls)
        type(fplane_type),       intent(inout)        :: fplanes(nptcls)
        logical,                 optional, intent(in) :: cached !< serve reads from the downscaled cache
        class(flex_plane_store), optional, intent(in) :: plane_store
        type(fplane_grid) :: grid
        integer           :: i, ithr, kfromto(2)
        logical           :: l_cached
        l_cached = .false.
        if( present(cached) ) l_cached = cached
        kfromto = projected_model_kfromto(params%box_crop, params%smpd_crop, params%lp)
        if( .not. l_cached )then
            call prep_imgs4rec(params, build, nptcls, ptcl_imgs, pinds, fplanes, kfromto=kfromto, &
                &observation_model=.true., whiten=params%l_ml_reg)
            return
        endif
        if( .not. present(plane_store) ) THROW_HARD('cached particle preparation requested without its plane store')
        if( params%l_ml_reg .and. .not. allocated(build%esig%sigma2_noise) )then
            THROW_HARD('projected covariance model requested whitening without loaded sigma2 spectra')
        endif
        ! a cached particle already lives on the cropped grid, so the pad heap and the map are box_croppd
        call memoize_ft_maps([params%box_croppd, params%box_croppd, 1], params%smpd_crop)
        kfromto(2) = min(kfromto(2), params%box_crop/2)
        ! the plane grid of the cropped padded box, once for the call: the spectra's cached one when whitening
        if( params%l_ml_reg )then
            call build%esig%prep_fplane_grid(params%box_croppd, kfromto(1))
        else
            call grid%new(params%box_croppd)
        endif
        !$omp parallel do default(shared) private(i,ithr) schedule(static) proc_bind(close)
        do i = 1, nptcls
            ithr = omp_get_thread_num() + 1
            call plane_store%fill_cached_image(i, build%img_pad_heap(ithr))
            if( params%l_ml_reg )then
                call gen_rec_plane(params, build, pinds(i), build%img_pad_heap(ithr), .true., kfromto, &
                    &build%esig%fplane, .true., .true., .true., fplanes(i))
            else
                call gen_rec_plane(params, build, pinds(i), build%img_pad_heap(ithr), .true., kfromto, &
                    &grid, .false., .true., .true., fplanes(i))
            endif
        end do
        !$omp end parallel do
        call grid%kill
    end subroutine prep_imgs4projected_model

    function projected_model_kfromto( box_crop, smpd_crop, lp ) result( kfromto )
        integer, intent(in) :: box_crop
        real,    intent(in) :: smpd_crop, lp
        integer :: kfromto(2), kto_full
        real    :: dstep_crop
        kto_full = max(1, fdim(box_crop) - 1)
        kfromto(1) = 1
        kfromto(2) = kto_full
        if( lp > 2.0 * smpd_crop + TINY )then
            dstep_crop = real(max(1, box_crop - 1)) * smpd_crop
            kfromto(2) = max(1, min(kto_full, int(dstep_crop / lp)))
        endif
    end function projected_model_kfromto

end module simple_flex_reconstructor_latent_ops
