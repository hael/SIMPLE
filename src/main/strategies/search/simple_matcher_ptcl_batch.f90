!@descr: particle batch preparation helpers for matcher workflows
module simple_matcher_ptcl_batch
use simple_pftc_srch_api
use simple_builder,                  only: builder
use simple_matcher_ptcl_io,          only: prepimgbatch, ptcl_read_session, killimgbatch, &
    &records_open, record_slot, put_record
!$ use omp_lib,                      only: omp_get_max_threads
use simple_matcher_2Dprep,           only: prepimg4align, prepimg4align_cropped, prepimg4align_cart, ptcl_on_disk
use simple_cartft_calc,              only: cartft_calc
use simple_sigma2_state_file,        only: sigma2_state_header, sigma2_state_read_header
use simple_compute_route,            only: compute_route, gpu_route_built
use simple_gpu_budget,               only: gpu_budget
use simple_gpu_device,               only: gpu_device
use simple_gpu_traffic,              only: gpu_traffic, GPU_START_LOOK
use simple_pftc_device,              only: pftc_device
use simple_pftc_device_factory,      only: make_pftc_device
use simple_pftc_view_device,         only: pftc_view_device
use simple_pftc_view_device_factory, only: make_pftc_view_device
use, intrinsic :: iso_fortran_env,   only: int64
implicit none

public :: prep_sigmas_objfun, prep_pftc_device, alloc_ptcl_imgs, check_pass_team
public :: GPU_FORM_NONE, GPU_FORM_DENSE, GPU_FORM_VIEW
public :: write_sigma2_bench_context, write_sigma2_bench_timings
public :: build_batch_particles3D, build_batch_particles2D, prep_cart_batch, crop_particles2D
public :: clean_batch_particles2D, clean_batch_particles3D
private
#include "simple_local_flags.inc"

! the step of a pass that has a GPU form: none, the dense table's fill, the continuous view solves' cost
integer, parameter :: GPU_FORM_NONE = 0, GPU_FORM_DENSE = 1, GPU_FORM_VIEW = 2

! the sigma2 store load of the last prep_sigmas_objfun in this process, for the matcher bench files
real(timer_int_kind) :: rt_sigma2_read_part   = 0.
real(timer_int_kind) :: rt_sigma2_read_global = 0.
integer              :: sigma2_bench_nptcls   = 0
integer              :: sigma2_bench_nshells  = 0
integer              :: sigma2_bench_nrows    = 0
integer(int64)       :: sigma2_bench_nbytes   = 0_int64

contains

    !> The route of a pass whose step form (GPU_FORM_*) has a GPU form and, on the GPU route, that step's device:
    !! the look at the node when the key asks for it, this part's budget, the device made and adopted by the polar
    !! calculator (the dense fill) or the view calculator (the view cost, which loads its references then). After
    !! pftc%new, before memoize_refs. The route, the budget and the traffic are the pass's and outlive the calculators
    subroutine prep_pftc_device( params, build, form, route, budget, traffic, alloc )
        use simple_allocation_record, only: allocation_record
        class(parameters),                  intent(in)    :: params
        class(builder),                     intent(inout) :: build
        integer,                            intent(in)    :: form
        type(compute_route),                intent(inout) :: route
        type(gpu_budget),         target,   intent(inout) :: budget
        type(gpu_traffic),        target,   intent(inout) :: traffic
        class(allocation_record), optional, intent(in)    :: alloc
        class(pftc_device),      allocatable :: device
        class(pftc_view_device), allocatable :: view_device
        type(gpu_device) :: gpu
        character(len=:), allocatable :: message, kernel_cache
        integer(timer_int_kind) :: t_look
        integer                 :: status
        call traffic%new
        if( present(alloc) )then
            ! a planned part takes its lane's route
            call route%new(trim(merge('auto', 'no  ', alloc%is_gpu())), gpu_route_built())
        else
            call route%new(trim(params%mlx), gpu_route_built())
        endif
        kernel_cache = ''
        if( form == GPU_FORM_NONE )then
            if( route%needs_look() ) call route%no_gpu_form('this pass')
            return
        endif
        if( route%needs_look() )then
            t_look = tic()
            call gpu%new
            call traffic%called_by_look(gpu%library_calls())
            ! the dense rows and the view cost on the device are custom kernels
            call route%look(gpu%is_usable(), gpu%has_kernels(), .true., gpu%why_not())
            call traffic%add_startup(GPU_START_LOOK, real(toc(t_look), dp))
            kernel_cache = gpu%kernel_cache_line()
            if( route%on_gpu() )then
                ! the parts of a run on one machine share its GPU; a planned part shares it with the GPU lanes
                ! admitted and caps MLX's cache at its record's limit
                if( present(alloc) )then
                    call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), max(1, alloc%gpu_lanes()))
                    call budget%cap_cache(alloc%cache_bytes())
                else
                    call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), params%nparts)
                endif
                if( form == GPU_FORM_VIEW )then
                    call make_pftc_view_device(budget, traffic, view_device, status, message)
                    if( status == 0 ) call build%pcont%adopt_device(view_device, route%required(), status, message)
                else
                    call make_pftc_device(budget, traffic, device, status, message)
                    if( status == 0 ) call build%pftc%adopt_device(device, route%required())
                endif
                if( status /= 0 ) call route%fall_back(message)
            endif
            call gpu%kill
        endif
        if( route%refused() ) THROW_HARD(route%why())
        write(logfhandle,'(A)') '>>> COMPUTE ROUTE    '//route%describe()
        if( route%on_gpu() )then
            write(logfhandle,'(A)') '>>> GPU BUDGET       '//budget%describe()
            ! where the backend compiles kernels in every process: the directory that keeps them, or why none does
            if( len(kernel_cache) > 0 ) write(logfhandle,'(A)') '>>> GPU KERNEL CACHE '//kernel_cache
        endif
    end subroutine prep_pftc_device

    !> The sigma2 state of a pass that needs it (Euclidean scoring, or the CC residual update of
    !! the polar CC pose initialization); a Cartesian cc pass reads none (C5). A continuous pass starts from
    !! the discrete pass's rows, not the committed generation's.
    subroutine prep_sigmas_objfun( params, build )
        class(parameters), intent(inout) :: params
        class(builder),    intent(inout) :: build
        type(sigma2_state_header) :: header
        type(string)              :: fname
        integer(timer_int_kind)   :: t_read
        integer                   :: status
        logical                   :: found
        character(len=STDLEN)     :: message
        ! cc_emit_sigma is a CC-only update path. CC does not consume sigma,
        ! while Euclidean scoring requires the populated global sigma2 spectra.
        if( trim(params%cc_emit_sigma) == 'yes' .and. params%cc_objfun == OBJFUN_EUCLID )then
            THROW_HARD('cc_emit_sigma=yes requires objfun=cc; euclid scoring would use unpopulated sigmas')
        endif
        if( params%cc_objfun == OBJFUN_EUCLID .or. trim(params%cc_emit_sigma) == 'yes' )then
            call build%spproj%get_sigma2_state_path(fname, found)
            if( .not. found ) THROW_HARD('particle project has no canonical sigma2 state path')
            if( trim(params%cc_emit_sigma) == 'yes' .and. .not. file_exists(fname) )then
                THROW_HARD('CC residual sigma update requires image-bootstrap sigma2')
            endif
            if( params%l_cart_refine )then
                call build%esig%new(params, fname, params%box)
            else
                call build%esig%new(params, build%pftc, fname, params%box)
            endif
            if( L_BENCH_GLOB ) t_read = tic()
            call build%esig%start_records
            ! a continuous pass overlays its Cartesian residuals on those of the discrete pass it follows
            if( params%l_cont_followup ) call build%esig%read_pending_records
            if( L_BENCH_GLOB )then
                rt_sigma2_read_part = toc(t_read)
                t_read = tic()
            endif
            call build%esig%read_global
            if( trim(params%sigma2_anneal) /= 'no' )then
                ! a Cartesian pass takes the blend per batch (prep_cart_batch_of_build)
                if( params%l_cart_refine )then
                    call build%esig%form_scoring_sigma2(params%sigma2_weight)
                else
                    call build%esig%anneal_for_scoring(build%pftc, params%sigma2_weight)
                endif
            else if( .not. params%l_cart_refine )then
                ! anneal_for_scoring refreshes these weights when attaching its array.
                call build%pftc%memoize_sigma2_weights
            endif
            if( L_BENCH_GLOB )then
                rt_sigma2_read_global = toc(t_read)
                call sigma2_state_read_header(fname%to_char(), header, status, message)
                if( status /= 0 ) THROW_HARD(trim(message))
                sigma2_bench_nptcls  = header%nptcls
                sigma2_bench_nshells = header%kto - header%kfrom + 1
                sigma2_bench_nbytes  = header%file_bytes
                sigma2_bench_nrows   = params%top - params%fromp + 1
            endif
            call fname%kill
        end if
    end subroutine prep_sigmas_objfun

    !> Context lines of the sigma2 store I/O for a matcher bench file (prefix 'match2D' or 'match3D')
    subroutine write_sigma2_bench_context( fnr, prefix, nrows_updated )
        integer,          intent(in) :: fnr
        character(len=*), intent(in) :: prefix
        integer,          intent(in) :: nrows_updated
        write(fnr,'(a,i0)') prefix//' sigma2 store particles      : ', sigma2_bench_nptcls
        write(fnr,'(a,i0)') prefix//' sigma2 store shells         : ', sigma2_bench_nshells
        write(fnr,'(a,i0)') prefix//' sigma2 store bytes          : ', sigma2_bench_nbytes
        write(fnr,'(a,i0)') prefix//' sigma2 partition rows       : ', sigma2_bench_nrows
        write(fnr,'(a,i0)') prefix//' sigma2 rows updated         : ', nrows_updated
    end subroutine write_sigma2_bench_context

    !> Timing lines of the sigma2 store I/O for a matcher bench file: the record read and noise
    !! spectra read of prep_sigmas_objfun, and the range write the matcher timed
    subroutine write_sigma2_bench_timings( fnr, prefix, rt_write )
        integer,              intent(in) :: fnr
        character(len=*),     intent(in) :: prefix
        real(timer_int_kind), intent(in) :: rt_write
        write(fnr,'(a,1x,f0.3)') prefix//' sigma2 record read          :', rt_sigma2_read_part
        write(fnr,'(a,1x,f0.3)') prefix//' sigma2 global spectra read  :', rt_sigma2_read_global
        write(fnr,'(a,1x,f0.3)') prefix//' sigma2 range write          :', rt_write
    end subroutine write_sigma2_bench_timings

    !>  imgbatch_box/imgbatch_smpd size the raw read buffer; pass params%box_crop and
    !!  params%smpd_crop when the batch holds cropped particles rather than the originals.
    !!  The sampling distance has to travel with the box: prepimg4align_cropped derives
    !!  img_out's smpd from the input image, so a buffer left at params%smpd would stamp
    !!  the wrong sampling onto ptcl_match_imgs.
    subroutine alloc_ptcl_imgs( params, build, ptcl_imgs, ptcl_imgs_pad, batchsz, imgbatch_box, imgbatch_smpd )
        use simple_imgarr_utils, only: alloc_imgarr, dealloc_imgarr
        class(parameters),        intent(inout) :: params
        class(builder),           intent(inout) :: build
        type(image), allocatable, intent(inout) :: ptcl_imgs(:)
        type(image), allocatable, intent(inout) :: ptcl_imgs_pad(:)
        integer,                  intent(in)    :: batchsz
        integer,     optional,    intent(in)    :: imgbatch_box
        real,        optional,    intent(in)    :: imgbatch_smpd
        integer :: ithr, nteam
        if( present(imgbatch_box) )then
            if( present(imgbatch_smpd) )then
                call prepimgbatch(params, build, batchsz, box=imgbatch_box, smpd=imgbatch_smpd)
            else
                call prepimgbatch(params, build, batchsz, box=imgbatch_box)
            endif
        else
            call prepimgbatch(params, build, batchsz)
        endif
        ! one image per thread of the team the pass's regions run
        nteam = nthr_glob
        !$ nteam = omp_get_max_threads()
        allocate(ptcl_imgs(nteam), ptcl_imgs_pad(nteam))
        !$omp parallel do default(shared) private(ithr) schedule(static) proc_bind(close)
        do ithr = 1,nteam
            call ptcl_imgs(ithr)%new(    [params%box_crop,  params%box_crop,  1], params%smpd_crop, wthreads=.false.)
            call ptcl_imgs_pad(ithr)%new([params%box_croppd,params%box_croppd,1], params%smpd_crop, wthreads=.false.)
        enddo
        !$omp end parallel do
    end subroutine alloc_ptcl_imgs

    !> the probability tables and the polar calculator size their per-thread state by nthr_glob and index it
    !! by the thread: a pass stops on a larger team
    subroutine check_pass_team( caller )
        character(len=*), intent(in) :: caller
        character(len=STDLEN) :: msg
        integer               :: nteam
        nteam = 1
        !$ nteam = omp_get_max_threads()
        if( nteam > nthr_glob )then
            write(msg,'(a,a,i0,a,i0)') caller, ': OpenMP team of ', nteam, ' exceeds nthr_glob = ', nthr_glob
            THROW_HARD(trim(msg))
        endif
    end subroutine check_pass_team

    !> Prepare one 3-D particle batch from a single read for the representation(s) of the pass:
    !! the particle slots of the Cartesian calculator when the pass has built it (build%cftc
    !! holds the references a Cartesian pass or the in-matcher continuous pass read; refine3D_exec is
    !! the only caller) and the polar particles unless the
    !! pass is Cartesian (l_cart_refine). The Cartesian slots are prepared first, from copies,
    !! because the polar preparation normalizes the images in place.
    subroutine build_batch_particles3D( params, build, nptcls_here, pinds_here, tmp_imgs, tmp_imgs_pad, reads )
        class(parameters),        intent(in)    :: params
        class(builder),           intent(inout) :: build
        integer,                  intent(in)    :: nptcls_here
        integer,                  intent(in)    :: pinds_here(nptcls_here)
        class(image),             intent(inout) :: tmp_imgs(:), tmp_imgs_pad(:)
        class(ptcl_read_session), intent(inout) :: reads !< the read session of the pass
        logical :: l_polar, l_cart
        l_polar   = .not. params%l_cart_refine
        l_cart    = build%cftc%has_refs()
        if( l_polar ) call build%pftc%reallocate_ptcls(nptcls_here, pinds_here)
        call reads%read(params, build, nptcls_here, pinds_here, [1,nptcls_here])
        if( l_cart ) call prep_cart_batch_of_build(params, build, nptcls_here, pinds_here)
        if( params%l_cart_refine .and. .not. l_cart ) THROW_HARD('a Cartesian pass requires its references in build%cftc')
        if( .not. l_polar ) return
        call polarize_batch_particles3D(params, build, nptcls_here, pinds_here, build%imgbatch(:nptcls_here), &
            tmp_imgs, tmp_imgs_pad)
    end subroutine build_batch_particles3D

    !> The inputs of prep_cart_batch from the project: the stored shifts on the cropped grid, the
    !! CTF parameters, the noise mask and, under euclid only, the two global spectra and the
    !! particles' halves (C5).
    subroutine prep_cart_batch_of_build( params, build, nptcls_here, pinds_here )
        use simple_euclid_sigma2, only: sigma2_half
        class(parameters), intent(in)    :: params
        class(builder),    intent(inout) :: build
        integer,           intent(in)    :: nptcls_here
        integer,           intent(in)    :: pinds_here(nptcls_here)
        type(ctfparams), allocatable :: ctfparms(:)
        real,            allocatable :: crop_shifts(:,:)
        integer,         allocatable :: halves(:)
        real    :: crop_factor
        integer :: i, iptcl
        crop_factor = real(params%box_crop) / real(params%box)
        allocate(ctfparms(nptcls_here), crop_shifts(2,nptcls_here))
        do i = 1, nptcls_here
            iptcl            = pinds_here(i)
            crop_shifts(:,i) = build%spproj_field%get_2Dshift(iptcl) * crop_factor
            ctfparms(i)      = build%spproj%get_ctfparams(params%oritype, iptcl)
        end do
        if( params%cc_objfun == OBJFUN_EUCLID )then
            call build%esig%set_cart_sigma2(build%cftc)
            allocate(halves(nptcls_here))
            do i = 1, nptcls_here
                halves(i) = sigma2_half(build%spproj_field%get_eo(pinds_here(i)))
            end do
            call prep_cart_batch(build%cftc, nptcls_here, build%imgbatch(:nptcls_here), build%lmsk, params%box_crop, &
                &params%smpd_crop, params%msk_crop, crop_shifts, ctfparms, params%kfromto, halves)
        else
            call prep_cart_batch(build%cftc, nptcls_here, build%imgbatch(:nptcls_here), build%lmsk, params%box_crop, &
                &params%smpd_crop, params%msk_crop, crop_shifts, ctfparms, params%kfromto)
        endif
    end subroutine prep_cart_batch_of_build

    !> Fill particle slots 1..nptcls of the Cartesian calculator, slot i from raw_imgs(i), in
    !! one parallel loop, one particle per iteration: prepimg4align_cart on a
    !! thread copy of the raw image (the input is left as read) with the stored shift on the
    !! cropped grid and the calculator's taper, then set_ptcl for euclid when the particles'
    !! halves are present (the calculator holds the spectra, set_sigma2), for cc otherwise. The soft-mask coordinates and Fourier maps of
    !! the cropped box are memoized here, serially. THROW_HARD when the calculator has fewer
    !! slots than nptcls.
    subroutine prep_cart_batch( cftc, nptcls, raw_imgs, noise_mask, box_crop, smpd_crop, mskrad, crop_shifts, &
        &ctfparms, kfromto, halves )
        class(cartft_calc), intent(inout) :: cftc
        integer,            intent(in)    :: nptcls, box_crop
        class(image),       intent(in)    :: raw_imgs(nptcls)
        logical,            intent(in)    :: noise_mask(:,:,:)
        real,               intent(in)    :: smpd_crop, mskrad, crop_shifts(2,nptcls)
        type(ctfparams),    intent(in)    :: ctfparms(nptcls)
        integer,            intent(in)    :: kfromto(2)
        integer, optional,  intent(in)    :: halves(:)
        type(image), allocatable :: raw_work(:), out_work(:)
        complex,     allocatable :: observed(:,:)
        real,        allocatable :: taper(:)
        type(ctfparams) :: ctf_crop
        integer         :: i, ithr, nworkers, ldim_raw(3)
        if( nptcls < 1 ) return
        if( cftc%get_nptcls() < nptcls ) THROW_HARD('Cartesian calculator has fewer particle slots than the batch')
        if( present(halves) )then
            if( size(halves) < nptcls ) THROW_HARD('Cartesian batch halves do not cover the batch')
        endif
        nworkers = 1
        !$ nworkers = omp_get_max_threads()
        ldim_raw = raw_imgs(1)%get_ldim()
        taper    = cftc%get_ptcl_taper()
        allocate(raw_work(nworkers), out_work(nworkers))
        do ithr = 1, nworkers
            call raw_work(ithr)%new(ldim_raw, raw_imgs(1)%get_smpd(), wthreads=.false.)
            call out_work(ithr)%new([box_crop, box_crop, 1], smpd_crop, wthreads=.false.)
        end do
        call out_work(1)%memoize_mask_coords
        call memoize_ft_maps([box_crop, box_crop, 1], smpd_crop)
        !$omp parallel do default(shared) private(i,ithr,observed,ctf_crop) schedule(static) proc_bind(close)
        do i = 1, nptcls
            ithr = omp_get_thread_num() + 1
            call raw_work(ithr)%copy_fast(raw_imgs(i))
            call prepimg4align_cart(raw_work(ithr), noise_mask, out_work(ithr), mskrad, smpd_crop, crop_shifts(:,i), &
                &taper, ctfparms(i), observed, ctf_crop)
            if( present(halves) )then
                call cftc%set_ptcl(i, observed, ctf_crop, halves(i), kfromto)
            else
                call cftc%set_ptcl(i, observed, ctf_crop, kfromto)
            endif
        end do
        !$omp end parallel do
        call forget_ft_maps
        do ithr = 1, nworkers
            call raw_work(ithr)%kill
            call out_work(ithr)%kill
        end do
        deallocate(raw_work, out_work)
    end subroutine prep_cart_batch

    !> The polar particles of a 3-D batch. While the pass's buffer is open for records, each particle's record is
    !! put as well: prepimg4align leaves the noise-normalized full-box transform in src_imgs, and its unshifted
    !! Fourier crop, back in real space, is the reconstruction's cropped observation (prep_rec_observation), bit
    !! for bit, without a second normalization and full-box transform.
    subroutine polarize_batch_particles3D( params, build, nptcls_here, pinds_here, src_imgs, tmp_imgs, &
        &tmp_imgs_pad )
        use simple_imgarr_utils, only: alloc_imgarr, dealloc_imgarr
        class(parameters), intent(in)    :: params
        class(builder),    intent(inout) :: build
        integer,           intent(in)    :: nptcls_here
        integer,           intent(in)    :: pinds_here(nptcls_here)
        class(image),      intent(inout) :: src_imgs(nptcls_here)
        class(image),      intent(inout) :: tmp_imgs(:), tmp_imgs_pad(:)
        type(image), allocatable :: rec_work(:)
        integer :: iptcl_batch, iptcl, ithr, pdim_interp(3), nthr_team, slot, ihalf
        logical :: l_record
        l_record = records_open()
        if( l_record )then
            ! one record image per thread of the team the loop runs on
            nthr_team = 1
            !$ nthr_team = omp_get_max_threads()
            call alloc_imgarr(nthr_team, [params%box_crop, params%box_crop, 1], params%smpd_crop, rec_work)
        endif
        call tmp_imgs(1)%memoize_mask_coords
        call memoize_ft_maps(tmp_imgs(1)%get_ldim(), tmp_imgs(1)%get_smpd())
        pdim_interp = build%pftc%get_pdim_interp()
        call tmp_imgs_pad(1)%memoize4polarize_oversamp(pdim_interp)
        ! a scored particle in no even/odd half stops (get_half), before the parallel region
        do iptcl_batch = 1,nptcls_here
            ihalf = build%spproj_field%get_half(pinds_here(iptcl_batch))
        end do
        !$omp parallel do default(shared) private(iptcl,iptcl_batch,ithr,slot) schedule(static) proc_bind(close)
        do iptcl_batch = 1,nptcls_here
            ithr  = omp_get_thread_num() + 1
            iptcl = pinds_here(iptcl_batch)
            call prepimg4align(params, build, iptcl, src_imgs(iptcl_batch), tmp_imgs(ithr), tmp_imgs_pad(ithr))
            if( l_record )then
                slot = record_slot(iptcl)
                if( slot > 0 )then
                    call src_imgs(iptcl_batch)%clip(rec_work(ithr))
                    call rec_work(ithr)%ifft
                    call put_record(slot, rec_work(ithr))
                endif
            endif
            ! the half first: memoizing the particle's self-term reads its half's spectrum
            call build%pftc%set_eo(iptcl, build%spproj_field%get_eo(iptcl) == 0)
            call build%pftc%polarize_ptcl_pft(tmp_imgs_pad(ithr), iptcl, pdim=pdim_interp, oversamp=.true.)
        end do
        !$omp end parallel do
        if( l_record ) call dealloc_imgarr(rec_work)
        call forget_ft_maps
        call build%pftc%create_polar_absctfmats(build%spproj, 'ptcl3D')
        call build%pftc%memoize_ptcls
    end subroutine polarize_batch_particles3D

    !> Do the 2D table and the 2D matcher make the cache's Fourier-cropped particle in memory from the full-size read
    !! and prepare alignment from it as a cached particle: uncached, outside the stream's 2D pool, cropped, ptcl2D
    logical function crop_particles2D( params )
        class(parameters), intent(in) :: params
        crop_particles2D = .false.
        if( trim(params%stream2d) == 'yes' ) return
        crop_particles2D = params%box_crop < params%box .and. trim(params%oritype) == 'ptcl2D'
    end function crop_particles2D

    !>  ptcl_imgs receives the images class-average restoration sums, which only callers that restore class
    !!  averages need; omit it to skip both the buffer and the copy. They are the full-size originals, or the
    !!  Fourier-cropped particles when crop_sums asks for them (sized box_crop by the caller).
    subroutine build_batch_particles2D( params, build, nptcls_here, pinds, reads, ptcl_match_imgs, &
        &ptcl_match_imgs_pad, ptcl_imgs, crop_sums )
        use simple_imgarr_utils, only: alloc_imgarr, dealloc_imgarr
        class(parameters),        intent(in)    :: params
        class(builder),           intent(inout) :: build
        integer,                  intent(in)    :: nptcls_here
        integer,                  intent(in)    :: pinds(nptcls_here)
        class(ptcl_read_session), intent(inout) :: reads     !< the read session of the pass
        class(image),             intent(inout) :: ptcl_match_imgs(:)
        class(image),             intent(inout) :: ptcl_match_imgs_pad(:)
        class(image), optional,   intent(inout) :: ptcl_imgs(nptcls_here)
        logical,      optional,   intent(in)    :: crop_sums !< cropped particles, made in memory (crop_particles2D)
        type(image), allocatable :: crop_work(:)
        integer :: iptcl_batch, iptcl, ithr, pdim_interp(3), nthr_team, ihalf
        logical :: l_keep_raw, l_crop_mem
        l_keep_raw = present(ptcl_imgs)
        ! With crop_sums ptcl_imgs receives the Fourier-cropped particle rather than the
        ! full-size original, so callers that pass it must have sized it at box_crop and
        ! told cavger_init_online to expect cropped particles; made here from the full-size read
        l_crop_mem = .false.
        if( present(crop_sums) ) l_crop_mem = crop_sums
        call reads%read(params, build, nptcls_here, pinds, [1,nptcls_here])
        call build%pftc%reallocate_ptcls(nptcls_here, pinds)
        pdim_interp = build%pftc%get_pdim_interp()
        call ptcl_match_imgs_pad(1)%memoize4polarize_oversamp(pdim_interp)
        call ptcl_match_imgs(1)%memoize_mask_coords
        call memoize_ft_maps(ptcl_match_imgs(1)%get_ldim(), ptcl_match_imgs(1)%get_smpd())
        if( l_crop_mem )then
            ! one work image per thread of the team the loop runs on
            nthr_team = 1
            !$ nthr_team = omp_get_max_threads()
            call alloc_imgarr(nthr_team, [params%box_crop, params%box_crop, 1], params%smpd_crop, crop_work)
        endif
        ! a scored particle in no even/odd half stops (get_half), before the parallel region
        do iptcl_batch = 1,nptcls_here
            ihalf = build%spproj_field%get_half(pinds(iptcl_batch))
        end do
        !$omp parallel do default(shared) private(iptcl,iptcl_batch,ithr) schedule(static) proc_bind(close)
        do iptcl_batch = 1,nptcls_here
            ithr  = omp_get_thread_num() + 1
            iptcl = pinds(iptcl_batch)
            if( l_crop_mem )then
                ! the cropped particle: noise-normalized, Fourier-cropped, unshifted, real space; kept for the sums
                ! before a copy is prepared for alignment
                call build%note_obs_mask(iptcl, ptcl_on_disk(params, build, iptcl))
                if( l_keep_raw )then
                    if( ptcl_on_disk(params, build, iptcl) )then
                        call build%imgbatch(iptcl_batch)%norm_noise_fft_clip_shift(build%lmsk_box, ptcl_imgs(iptcl_batch), [0.,0.])
                    else
                        call build%imgbatch(iptcl_batch)%norm_noise_fft_clip_shift(build%lmsk, ptcl_imgs(iptcl_batch), [0.,0.])
                    endif
                    call ptcl_imgs(iptcl_batch)%ifft
                    call crop_work(ithr)%copy_fast(ptcl_imgs(iptcl_batch))
                else
                    if( ptcl_on_disk(params, build, iptcl) )then
                        call build%imgbatch(iptcl_batch)%norm_noise_fft_clip_shift(build%lmsk_box, crop_work(ithr), [0.,0.])
                    else
                        call build%imgbatch(iptcl_batch)%norm_noise_fft_clip_shift(build%lmsk, crop_work(ithr), [0.,0.])
                    endif
                    call crop_work(ithr)%ifft
                endif
                call prepimg4align_cropped(params, build, iptcl, crop_work(ithr), &
                    &ptcl_match_imgs(ithr), ptcl_match_imgs_pad(ithr))
            else
                if( l_keep_raw ) call ptcl_imgs(iptcl_batch)%copy_fast(build%imgbatch(iptcl_batch))
                call prepimg4align(params, build, iptcl, build%imgbatch(iptcl_batch), &
                    &ptcl_match_imgs(ithr), ptcl_match_imgs_pad(ithr))
            endif
            ! the half first: memoizing the particle's self-term reads its half's spectrum
            call build%pftc%set_eo(iptcl, build%spproj_field%get_eo(iptcl) == 0)
            call build%pftc%polarize_ptcl_pft(ptcl_match_imgs_pad(ithr), iptcl, pdim=pdim_interp, oversamp=.true.)
        end do
        !$omp end parallel do
        if( l_crop_mem ) call dealloc_imgarr(crop_work)
        call build%pftc%create_polar_absctfmats(build%spproj, 'ptcl2D')
        call build%pftc%memoize_ptcls
        call forget_ft_maps
    end subroutine build_batch_particles2D

    subroutine clean_batch_particles2D( build, ptcl_imgs, ptcl_match_imgs, ptcl_match_imgs_pad )
        use simple_imgarr_utils, only: dealloc_imgarr
        class(builder),           intent(inout) :: build
        type(image), allocatable, intent(inout) :: ptcl_imgs(:), ptcl_match_imgs(:), ptcl_match_imgs_pad(:)
        call killimgbatch(build)
        call dealloc_imgarr(ptcl_imgs)
        call dealloc_imgarr(ptcl_match_imgs)
        call dealloc_imgarr(ptcl_match_imgs_pad)
    end subroutine clean_batch_particles2D

    subroutine clean_batch_particles3D( build, ptcl_imgs, ptcl_imgs_pad )
        use simple_imgarr_utils, only: dealloc_imgarr
        class(builder),           intent(inout) :: build
        type(image), allocatable, intent(inout) :: ptcl_imgs(:)
        type(image), allocatable, intent(inout) :: ptcl_imgs_pad(:)
        call killimgbatch(build)
        call dealloc_imgarr(ptcl_imgs)
        call dealloc_imgarr(ptcl_imgs_pad)
    end subroutine clean_batch_particles3D

end module simple_matcher_ptcl_batch
