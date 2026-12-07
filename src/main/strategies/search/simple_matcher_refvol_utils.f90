!@descr: shared helpers for reading, masking, filtering and reprojecting reference volumes
module simple_matcher_refvol_utils
use simple_core_module_api
use simple_defs_automask,   only: ORDER_ENVMASK_FBODY
use simple_builder,         only: builder
use simple_parameters,      only: parameters
use simple_cmdline,         only: cmdline
use simple_image,           only: image
!$ use omp_lib, only: omp_get_max_threads
use simple_refine3D_fnames, only: refine3D_reproj_model_fname, refine3D_cart_refvols_fname, &
    &refine3D_reproj_model_diag_fname
implicit none

public :: read_mask_filter_reproject_refvols
public :: pick_lp_est_state, estimate_lp_from_refs
public :: any_volume_source_defined, complete_volume_source_defined
public :: complete_volume_source_available
public :: reprojection_model_available, adopt_reprojection_model_range
public :: read_reprojection_model, materialize_reprojection_model_from_volumes
public :: read_cart_refvols, read_cart_refvols_view
public :: remove_ref_section_files
private
#include "simple_local_flags.inc"

contains

    logical function any_volume_source_defined( cline, nstates ) result( l_defined )
        class(cmdline), intent(in) :: cline
        integer,        intent(in) :: nstates
        integer :: state
        l_defined = .false.
        do state = 1,nstates
            if( cline%defined('vol'//int2str(state)) )then
                l_defined = .true.
                return
            endif
        enddo
    end function any_volume_source_defined

    logical function complete_volume_source_defined( cline, nstates ) result( l_defined )
        class(cmdline), intent(in) :: cline
        integer,        intent(in) :: nstates
        integer :: state
        l_defined = .true.
        do state = 1,nstates
            if( .not. cline%defined('vol'//int2str(state)) )then
                l_defined = .false.
                return
            endif
        enddo
    end function complete_volume_source_defined

    logical function complete_volume_source_available( params ) result( l_available )
        class(parameters), intent(in) :: params
        integer :: state
        l_available = .true.
        do state = 1,params%nstates
            if( .not. file_exists(params%vols(state)) )then
                l_available = .false.
                return
            endif
        enddo
    end function complete_volume_source_available

    logical function reprojection_model_available( params ) result( l_available )
        class(parameters), intent(in) :: params
        integer :: header(4)
        l_available = .false.
        if( .not. file_exists(refine3D_reproj_model_fname('even')) ) return
        if( .not. file_exists(refine3D_reproj_model_fname('odd'))  ) return
        call read_reprojection_model_header(header)
        l_available = reprojection_model_header_compatible(params, header)
    end function reprojection_model_available

    !> Remove the derived references of an iteration: the polar reprojection model and the
    !! prepared Cartesian reference volumes (plan section 6.6; nothing else deletes them).
    subroutine remove_ref_section_files
        type(string) :: refs_even, refs_odd
        refs_even = refine3D_reproj_model_fname('even')
        refs_odd  = refine3D_reproj_model_fname('odd')
        if( file_exists(refs_even) ) call del_file(refs_even)
        if( file_exists(refs_odd)  ) call del_file(refs_odd)
        refs_even = refine3D_cart_refvols_fname('even')
        refs_odd  = refine3D_cart_refvols_fname('odd')
        if( file_exists(refs_even) ) call del_file(refs_even)
        if( file_exists(refs_odd)  ) call del_file(refs_odd)
        refs_even = refine3D_reproj_model_diag_fname('even')
        refs_odd  = refine3D_reproj_model_diag_fname('odd')
        if( file_exists(refs_even) ) call del_file(refs_even)
        if( file_exists(refs_odd)  ) call del_file(refs_odd)
        call refs_even%kill
        call refs_odd%kill
    end subroutine remove_ref_section_files

    !> The pose-posterior diagnostic's model of the real halves is there and matches the matcher's
    !! model (both files, the same header: a stale pair of another stage is refused, not loaded)
    logical function reprojection_model_diag_available( header ) result( l_available )
        integer, intent(in) :: header(4) !< the matcher's model header
        integer      :: even_header(4), odd_header(4)
        type(string) :: refs_even, refs_odd
        l_available = .false.
        refs_even = refine3D_reproj_model_diag_fname('even')
        refs_odd  = refine3D_reproj_model_diag_fname('odd')
        if( file_exists(refs_even) .and. file_exists(refs_odd) )then
            call read_reprojection_model_file_header(refs_even, even_header)
            call read_reprojection_model_file_header(refs_odd,  odd_header)
            l_available = all(even_header == header) .and. all(odd_header == header)
        endif
        call refs_even%kill
        call refs_odd%kill
    end function reprojection_model_diag_available

    subroutine adopt_reprojection_model_range( params, build )
        class(parameters), intent(inout) :: params
        class(builder),    intent(inout) :: build
        integer :: header(4)
        call read_reprojection_model_header(header)
        if( .not. reprojection_model_header_compatible(params, header) )then
            write(logfhandle,*) 'pftsz, kfrom, kto, nrefs in model: ', header
            write(logfhandle,*) 'expected pftsz/nrefs: ', params%pftsz, params%nspace * params%nstates
            THROW_HARD('incompatible refine3D reprojection model')
        endif
        params%kfromto = header(2:3)
        params%lp      = calc_lowpass_lim(params%kfromto(2), params%box, params%smpd)
        if( associated(build%spproj_field) ) call build%spproj_field%set_all2single('lp', params%lp)
    end subroutine adopt_reprojection_model_range

    !> The matcher's reader of the references of its pass: the prepared Cartesian reference
    !! volumes for a Cartesian pass (l_cart_refine; read_cart_refvols), the polar reprojection
    !! model otherwise. With diag_halves (the matcher under prob_post_diag=yes) and
    !! the diagnostic's model of the real halves on disk, the polar object holds twice the
    !! references: the matcher's in 1..nrefs, the real even/odd sections of the same directions
    !! in nrefs+1..2*nrefs, so that the diagnostic can re-score a pose against the half the particle
    !! did not enter.
    subroutine read_reprojection_model( params, build, batchsz, diag_halves )
        class(parameters), intent(inout)        :: params
        class(builder),    intent(inout)        :: build
        integer,           intent(in)           :: batchsz
        logical,           optional, intent(in) :: diag_halves
        integer      :: nrefs, header(4)
        logical      :: l_diag_halves
        type(string) :: refs_even, refs_odd
        if( params%l_cart_refine )then
            call read_cart_refvols(params, build)
            return
        endif
        l_diag_halves = .false.
        if( present(diag_halves) ) l_diag_halves = diag_halves
        if( l_diag_halves )then
            call read_reprojection_model_header(header)
            l_diag_halves = reprojection_model_diag_available(header)
            if( .not. l_diag_halves ) write(logfhandle,'(A)') &
                &'>>> POSE-POSTERIOR DIAGNOSTIC: no model of the real halves beside the references; own/other-half columns left zero'
        endif
        call adopt_reprojection_model_range(params, build)
        if( build%eulspace%get_noris() /= params%nspace )then
            call build%eulspace%kill
            call build%eulspace%new(params%nspace, is_ptcl=.false.)
            call build%pgrpsyms%build_refspiral(build%eulspace)
        endif
        nrefs = params%nspace * params%nstates
        if( l_diag_halves )then
            call build%pftc%new(params, 2*nrefs, [1,batchsz], params%kfromto)
        else
            call build%pftc%new(params, nrefs, [1,batchsz], params%kfromto)
        endif
        refs_even = refine3D_reproj_model_fname('even')
        refs_odd  = refine3D_reproj_model_fname('odd')
        if( l_diag_halves )then
            call build%pftc%read_ref_pfts(refs_even, .true.,  iref_from=1)
            call build%pftc%read_ref_pfts(refs_odd,  .false., iref_from=1)
            refs_even = refine3D_reproj_model_diag_fname('even')
            refs_odd  = refine3D_reproj_model_diag_fname('odd')
            call build%pftc%read_ref_pfts(refs_even, .true.,  iref_from=nrefs+1)
            call build%pftc%read_ref_pfts(refs_odd,  .false., iref_from=nrefs+1)
        else
            call build%pftc%read_ref_pfts(refs_even, .true.)
            call build%pftc%read_ref_pfts(refs_odd,  .false.)
        endif
        call refs_even%kill
        call refs_odd%kill
    end subroutine read_reprojection_model

    !> Build build%cftc from the prepared Cartesian reference volumes (cartft_calc%read checks
    !! both headers against the run's box_crop, nstates and smpd_crop) and adopt the band limit
    !! of their header, as adopt_reprojection_model_range does for the polar model: no other
    !! source of kfromto exists in a Cartesian pass. One particle slot per thread of the
    !! particle loop.
    subroutine read_cart_refvols( params, build )
        class(parameters), intent(inout) :: params
        class(builder),    intent(inout) :: build
        type(string) :: refs_even, refs_odd
        integer      :: nslots
        nslots = max(1, params%nthr)
        !$ nslots = max(nslots, omp_get_max_threads())
        refs_even = refine3D_cart_refvols_fname('even')
        refs_odd  = refine3D_cart_refvols_fname('odd')
        call build%cftc%read(refs_even, refs_odd, params%nstates, params%box_crop, nslots, params%smpd_crop, params%kfromto)
        params%lp = calc_lowpass_lim(params%kfromto(2), params%box, params%smpd)
        if( associated(build%spproj_field) ) call build%spproj_field%set_all2single('lp', params%lp)
        call refs_even%kill
        call refs_odd%kill
    end subroutine read_cart_refvols

    !> The B-spline references of a polar pass with the continuous view refinement (cont_view), read into the pass's own
    !! calculator cftc_view, not build%cftc, whose references make a batch prepare Cartesian particle slots
    !! (build_batch_particles3D); their band must be the polar model's (adopted at entry). build%pcont on pftc and them.
    subroutine read_cart_refvols_view( params, build, cftc_view )
        use simple_cartft_calc, only: cartft_calc
        class(parameters),          intent(inout)         :: params
        class(builder),             target, intent(inout) :: build
        class(cartft_calc),         target, intent(inout) :: cftc_view
        type(string) :: refs_even, refs_odd
        integer      :: kfromto(2)
        refs_even = refine3D_cart_refvols_fname('even')
        refs_odd  = refine3D_cart_refvols_fname('odd')
        ! the view refinement prepares no Cartesian particle: one slot, the reader's minimum
        call cftc_view%read(refs_even, refs_odd, params%nstates, params%box_crop, 1, params%smpd_crop, kfromto)
        if( any(kfromto /= params%kfromto) ) THROW_HARD('Cartesian and polar references of different bands; cont_view')
        if( allocated(build%pcont) )then
            call build%pcont%kill
            deallocate(build%pcont)
        endif
        allocate(build%pcont)
        call build%pcont%new(build%pftc, cftc_view)
        call refs_even%kill
        call refs_odd%kill
    end subroutine read_cart_refvols_view

    !> A Cartesian pass of the iteration, or the continuous view refinement of a polar one, reads the prepared reference
    !! volumes.
    logical function cart_refs_needed( params )
        class(parameters), intent(in) :: params
        cart_refs_needed = params%l_cart_refine .or. trim(params%pose_cont) == 'yes' .or. params%l_cont_view
    end function cart_refs_needed

    !> Prepare the references of an iteration once, for every matcher of it, and replace the
    !! derived files after the preparation has succeeded: the polar reprojection model unless
    !! the pass is Cartesian (l_cart_refine), and the prepared Cartesian reference volumes of
    !! every state and half when a Cartesian pass reads them (l_cart_refine or the in-matcher
    !! follow-up pose_cont=yes), with the band limit of the iteration in their header (6.6).
    subroutine materialize_reprojection_model_from_volumes( params, build, cline, cleanup_pftc )
        class(parameters), intent(inout)        :: params
        class(builder),    intent(inout)        :: build
        class(cmdline),    intent(in)           :: cline
        logical,           optional, intent(in) :: cleanup_pftc
        logical      :: l_cleanup
        type(string) :: refs_even, refs_odd
        call read_mask_filter_reproject_refvols(params, build, cline, map_shift=.true.)
        ! Replace the derived files only after their in-memory successors have been
        ! prepared successfully.
        call remove_ref_section_files
        if( .not. params%l_cart_refine )then
            refs_even = refine3D_reproj_model_fname('even')
            refs_odd  = refine3D_reproj_model_fname('odd')
            call build%pftc%write_ref_pfts(refs_even, .true.)
            call build%pftc%write_ref_pfts(refs_odd,  .false.)
            if( params%l_prob_post_diag )then
                ! the pose-posterior diagnostic's model of the real halves, prepared like the
                ! matcher's but from the independent even/odd maps, never the merged one
                call read_mask_filter_reproject_refvols(params, build, cline, map_shift=.false., diag_halves=.true.)
                refs_even = refine3D_reproj_model_diag_fname('even')
                refs_odd  = refine3D_reproj_model_diag_fname('odd')
                call build%pftc%write_ref_pfts(refs_even, .true.)
                call build%pftc%write_ref_pfts(refs_odd,  .false.)
            endif
        endif
        if( cart_refs_needed(params) )then
            refs_even = refine3D_cart_refvols_fname('even')
            refs_odd  = refine3D_cart_refvols_fname('odd')
            call build%cftc%write(refs_even, refs_odd, params%kfromto, params%smpd_crop)
            call build%cftc%kill
        endif
        call refs_even%kill
        call refs_odd%kill
        l_cleanup = .false.
        if( present(cleanup_pftc) ) l_cleanup = cleanup_pftc
        if( l_cleanup )then
            call build%pftc%kill
            call build%vol%kill
            call build%vol_odd%kill
            call build%vol2%kill
        endif
    end subroutine materialize_reprojection_model_from_volumes

    subroutine read_reprojection_model_header( header )
        integer, intent(out) :: header(4)
        integer      :: even_header(4), odd_header(4)
        type(string) :: refs_even, refs_odd
        refs_even = refine3D_reproj_model_fname('even')
        refs_odd  = refine3D_reproj_model_fname('odd')
        call read_reprojection_model_file_header(refs_even, even_header)
        call read_reprojection_model_file_header(refs_odd,  odd_header)
        if( any(even_header /= odd_header) )then
            write(logfhandle,*) 'even header: ', even_header
            write(logfhandle,*) 'odd header:  ', odd_header
            THROW_HARD('even/odd reprojection model headers differ')
        endif
        header = even_header
        call refs_even%kill
        call refs_odd%kill
    end subroutine read_reprojection_model_header

    subroutine read_reprojection_model_file_header( fname, header )
        class(string), intent(in)  :: fname
        integer,       intent(out) :: header(4)
        integer :: funit, io_stat
        if( .not. file_exists(fname) ) THROW_HARD(fname%to_char()//' does not exist; read_reprojection_model_file_header')
        call fopen(funit, fname, access='STREAM', action='READ', status='OLD', iostat=io_stat)
        call fileiochk('read_reprojection_model_file_header: '//fname%to_char(), io_stat)
        read(unit=funit,pos=1) header
        call fclose(funit)
    end subroutine read_reprojection_model_file_header

    logical function reprojection_model_header_compatible( params, header ) result( l_compatible )
        class(parameters), intent(in) :: params
        integer,           intent(in) :: header(4)
        integer :: expected_nrefs, interp_limit
        expected_nrefs = params%nspace * params%nstates
        interp_limit   = fdim(params%box_crop) - 1
        l_compatible = header(1) == params%pftsz
        l_compatible = l_compatible .and. header(2) >= 1
        l_compatible = l_compatible .and. header(3) >= header(2)
        l_compatible = l_compatible .and. header(3) <= interp_limit
        l_compatible = l_compatible .and. header(4) == expected_nrefs
    end function reprojection_model_header_compatible

    !>  \brief  determines the reference volume shift and map shifts back to particles
    !>          reference volume shifting is performed in shift_and_mask_refvol
    subroutine calcrefvolshift_and_mapshifts2ptcls( params, build, s, volfname, do_center, xyz, map_shift )
        class(parameters), intent(in)    :: params
        class(builder),    intent(inout) :: build
        integer,           intent(in)    :: s
        class(string),     intent(in)    :: volfname
        logical,           intent(out)   :: do_center
        real,              intent(out)   :: xyz(3)
        logical,           intent(in)    :: map_shift
        real    :: crop_factor
        logical :: has_been_searched
        do_center = .true.
        ! centering
        if( params%center .eq. 'no' .or. params%nstates > 1 .or. &
            .not. params%l_doshift .or. params%pgrp(:1) .ne. 'c' .or. &
            params%l_update_frac )then
            do_center = .false.
            xyz       = 0.
            return
        endif
        ! taking care of volume dimensions
        call build%vol%read_and_crop(volfname, params%smpd, params%box_crop, params%smpd_crop)
        ! offset
        xyz = build%vol%calc_shiftcen(params%cenlp,params%msk_crop)
        if( params%pgrp .ne. 'c1' ) xyz(1:2) = 0.     ! shifts only along z-axis for C2 and above
        if( arg(xyz) <= CENTHRESH )then
            do_center = .false.
            xyz       = 0.
            return
        endif
        if( map_shift )then
            ! map back to particle oritentations
            has_been_searched = .not.build%spproj%is_virgin_field(params%oritype)
            if( has_been_searched )then
                crop_factor = real(params%box) / real(params%box_crop)
                call build%spproj_field%map3dshift22d(-xyz(:)*crop_factor, state=s)
            endif
        endif
    end subroutine calcrefvolshift_and_mapshifts2ptcls

    !> The matching references of state s in build%vol (even) and build%vol_odd (odd), read,
    !! regularized, masked and filtered. With diag_halves the independent even/odd maps are
    !! used for the pose-posterior diagnostic, bypassing merged LP-set and NU references.
    subroutine read_mask_filter_refvols( params, build, s, diag_halves )
        use simple_halfmap_diagnostics, only: spherical_fsc_valid
        use simple_refine3D_fnames, only: refine3D_fsc_fname
        class(parameters), intent(in)           :: params
        class(builder),    intent(inout)        :: build
        integer,           intent(in)           :: s
        logical,           optional, intent(in) :: diag_halves
        type(string)      :: vol_even, vol_odd, vol_avg
        real, allocatable :: opt_filter(:)
        integer           :: filtsz
        logical           :: have_even, have_odd, have_avg, l_nonuniform_mode, l_use_merged_nu_ref
        logical           :: l_nu_refs_missing, l_diag_halves
        l_diag_halves = .false.
        if( present(diag_halves) ) l_diag_halves = diag_halves
        l_nonuniform_mode    = params%l_nonuniform
        l_use_merged_nu_ref  = params%l_nonuniform_lpset .and. params%l_lpset .and. .not. l_diag_halves
        ! both backends assemble the same _nu_filt products (doc/policies/NU/nonuniform_filtering_policy.md)
        vol_avg = params%vols(s)
        ! READ: try nonuniform refs first if requested, then regular refs, then average
        l_nu_refs_missing = .false.
        if( l_nonuniform_mode .and. params%oritype == 'ptcl3D' )then
            l_nu_refs_missing = .not. spherical_fsc_valid(refine3D_fsc_fname(s),s,params%box_crop,params%smpd_crop, &
                &params%mskdiam,params%msk_crop,require_nu=.true.)
        endif
        if( l_nonuniform_mode .and. .not. l_nu_refs_missing )then
            vol_even = add2fbody(params%vols_even(s), MRC_EXT, NUFILT_SUFFIX)
            vol_odd  = add2fbody(params%vols_odd(s),  MRC_EXT, NUFILT_SUFFIX)
            if( l_use_merged_nu_ref ) vol_avg = add2fbody(params%vols(s), MRC_EXT, NUFILT_SUFFIX)
        else
            vol_even = params%vols_even(s)
            vol_odd  = params%vols_odd(s)
        endif
        have_even = file_exists(vol_even)
        have_odd  = file_exists(vol_odd)
        ! fall back to regular refs if nonuniform versions don't exist yet (the assembly creates them later)
        if( .not. have_even .or. .not. have_odd )then
            if( l_nonuniform_mode )then
                vol_even = params%vols_even(s)
                vol_odd  = params%vols_odd(s)
                have_even = file_exists(vol_even)
                have_odd  = file_exists(vol_odd)
                ! The nonuniform contract is that filtering is assembly-owned,
                ! so the FILTER block below deliberately does nothing. That is
                ! only true for references assembly actually produced: falling
                ! back here yields RAW half maps, and leaving them unfiltered
                ! matches against noise out to the full matching band. Flagged
                ! so the filter block applies the FSC-optimal filter instead.
                l_nu_refs_missing = .true.
            endif
        endif
        ! In nonuniform_lpset, an explicit/promoted LP means we deliberately
        ! build the registration model from the merged NU reference rather
        ! than independent even/odd NU references.
        if( l_use_merged_nu_ref .and. (.not. file_exists(vol_avg)) ) vol_avg = params%vols(s)
        have_avg = file_exists(vol_avg)
        if( l_use_merged_nu_ref .and. have_avg )then
            call build%vol%read_and_crop(vol_avg, params%smpd, params%box_crop, params%smpd_crop)
            call build%vol_odd%copy_fast(build%vol)
        else if( have_even .and. have_odd )then
            call build%vol%read_and_crop(   vol_even, params%smpd, params%box_crop, params%smpd_crop)
            call build%vol_odd%read_and_crop(vol_odd,  params%smpd, params%box_crop, params%smpd_crop)
        else
            if( l_diag_halves )then
                THROW_HARD('No even/odd reference volumes for state='//int2str(s)//'; the pose-posterior diagnostic needs the real halves')
            endif
            vol_avg = params%vols(s)
            if( .not. file_exists(vol_avg) )then
                THROW_HARD('No usable reference volume inputs for state='//int2str(s)//'; need volN or vol_even/vol_odd')
            endif
            call build%vol%read_and_crop(vol_avg, params%smpd, params%box_crop, params%smpd_crop)
            call build%vol_odd%copy_fast(build%vol)
        endif
        ! noise regularization
        if( params%l_noise_reg )then
            call regularize_ref_with_noise(build%vol,     s, 'even')
            call regularize_ref_with_noise(build%vol_odd, s, 'odd')
        endif
        call mask_matching_reference(build%vol)
        call mask_matching_reference(build%vol_odd)
        ! FILTER
        if( params%l_lpset .and. .not. l_nonuniform_mode .and. .not. l_diag_halves )then
            ! read average volume that will occupy both even and odd
            if( .not. file_exists(vol_avg) )then
                THROW_HARD('Missing average reference for state='//int2str(s)//' : '//vol_avg%to_char())
            endif
            call build%vol%read_and_crop(vol_avg, params%smpd, params%box_crop, params%smpd_crop)
            ! noise regularization
            if( params%l_noise_reg )then
                call regularize_ref_with_noise(build%vol, s, 'avg')
            endif
            call mask_matching_reference(build%vol)
            ! FT & odd <- even
            call build%vol%fft
            call build%vol_odd%copy_fast(build%vol)
        else
            ! FT
            call build%vol%fft
            call build%vol_odd%fft
        endif
        if( (params%l_ml_reg .or. l_nonuniform_mode) .and. .not. l_nu_refs_missing )then
            ! filtering done when volumes are assembled
        else if( params%l_lpset )then
            if( trim(params%gauref)=='yes' )then
                ! Gaussian filter
                call build%vol%bpgau3D(0., params%gaufreq)
                call build%vol_odd%bpgau3D(0., params%gaufreq)
            else
                ! Cosine low-pass filter, works best for nanoparticles
                call build%vol%bp(0., params%lp)
                call build%vol_odd%bp(0., params%lp)
            endif
        else
            ! Optimal filter
            filtsz = build%vol%get_filtsz()
            if( any(build%fsc(s,:) > 0.143) )then
                allocate(opt_filter(filtsz), source=0.0)
                call fsc2optlp_sub(filtsz,build%fsc(s,:), opt_filter)
                call build%vol%apply_filter(opt_filter)
                call build%vol_odd%apply_filter(opt_filter)
                deallocate(opt_filter)
                if( l_nu_refs_missing ) write(logfhandle,'(A,I0,A)') &
                    &'>>> state ', s, ' nonuniform references not assembled yet; '//&
                    &'matching against FSC-filtered raw half maps'
            else if( l_nu_refs_missing )then
                ! no FSC to filter with either: a raw, unfiltered, full-band
                ! reference is never an acceptable matching model
                THROW_HARD('no nonuniform references and no FSC to filter the raw half maps; supply lp')
            endif
        endif
        ! ENVELOPE: assembled NU products already carry the active envelope.
        ! Non-NU density mode applies it here after filtering. If NU products
        ! are not assembled yet, nu and order modes use their lagged artifact
        ! with the density artifact as fallback.
        if( trim(params%automsk) == 'density' .and. .not. l_nonuniform_mode ) call apply_automatic_envelope_to_refs()
        if( trim(params%automsk) == 'nu' .and. l_nu_refs_missing ) &
            &call apply_automatic_envelope_to_refs(prefer_nu=.true.)
        if( trim(params%automsk) == 'order' .and. l_nu_refs_missing ) &
            &call apply_automatic_envelope_to_refs(prefer_order=.true.)

    contains

        !> Multiply matcher-owned filtered references by the selected lagged
        !! envelope. automsk=density selects the conservative density artifact;
        !! automsk=nu prefers the NU-evidence artifact and automsk=order the order
        !! artifact, each falling back to the density artifact while its own is
        !! unavailable. All three follow one rule: an artifact is used when it
        !! exists, rescaled to the current box by read_and_crop. The order mask
        !! only multiplies; its background level comes from the density
        !! artifact's skirt. Before the first assembly neither artifact need
        !! exist, so the references retain the spherical mask and that
        !! bootstrap is logged.
        subroutine apply_automatic_envelope_to_refs( prefer_nu, prefer_order )
            use simple_refine3D_provenance, only: local_import_marker
            logical, optional, intent(in) :: prefer_nu, prefer_order
            type(string) :: fname_envmsk, fname_density
            type(image)  :: envmsk, density_msk
            logical      :: l_prefer_nu, l_prefer_order
            ! An imported base pair has no lagged envelope produced in this run.
            if( file_exists(local_import_marker(params%vols(s))) )then
                write(logfhandle,'(A)') '>>> LOCAL IMPORT: reference envelopes await the first assembly; using spherical support'
                return
            endif
            l_prefer_nu = .false.
            if( present(prefer_nu) ) l_prefer_nu = prefer_nu
            l_prefer_order = .false.
            if( present(prefer_order) ) l_prefer_order = prefer_order
            if( l_prefer_order )then
                fname_density = string(AUTOMASK_FBODY//int2str_pad(s,2)//MRC_EXT)
                fname_envmsk  = string(ORDER_ENVMASK_FBODY//int2str_pad(s,2)//MRC_EXT)
                if( .not. file_exists(fname_envmsk) .or. .not. file_exists(fname_density) )then
                    fname_envmsk   = fname_density
                    l_prefer_order = .false.
                endif
            else if( l_prefer_nu )then
                fname_envmsk = string(NU_ENVMASK_FBODY//int2str_pad(s,2)//MRC_EXT)
                if( .not. file_exists(fname_envmsk) ) &
                    &fname_envmsk = string(AUTOMASK_FBODY//int2str_pad(s,2)//MRC_EXT)
            else
                fname_envmsk = string(AUTOMASK_FBODY//int2str_pad(s,2)//MRC_EXT)
            endif
            if( .not. file_exists(fname_envmsk) )then
                write(logfhandle,'(A,I0,A)') '>>> state ', s, ' envelope '//fname_envmsk%to_char()//&
                    &' not assembled yet; references carry the spherical mask only'
                call fname_envmsk%kill
                return
            endif
            call envmsk%read_and_crop(fname_envmsk, params%smpd, params%box_crop, params%smpd_crop)
            call build%vol%ifft
            call build%vol_odd%ifft
            if( l_prefer_order )then
                call density_msk%read_and_crop(fname_density, params%smpd, params%box_crop, params%smpd_crop)
                call build%vol%zero_env_background(density_msk)
                call build%vol%mul(envmsk)
                call build%vol_odd%zero_env_background(density_msk)
                call build%vol_odd%mul(envmsk)
                call density_msk%kill
            else
                call build%vol%zero_env_background(envmsk)
                call build%vol%mul(envmsk)
                call build%vol_odd%zero_env_background(envmsk)
                call build%vol_odd%mul(envmsk)
            endif
            call build%vol%fft
            call build%vol_odd%fft
            call envmsk%kill
            write(logfhandle,'(A,I0,A,A)') '>>> REFERENCES: STATE ', s, ', MULTIPLIED BY ', fname_envmsk%to_char()
            call fname_envmsk%kill
            call fname_density%kill
        end subroutine apply_automatic_envelope_to_refs

        !> Matching references take the spherical soft mask here; the automatic envelope follows after filtering
        !! (assembly for NU products, apply_automatic_envelope_to_refs otherwise; doc/policies/3D/automasking_policy.md).
        subroutine mask_matching_reference( refvol )
            class(image), intent(inout) :: refvol
            call refvol%mask3D_soft(params%msk_crop, backgr=0.0)
        end subroutine mask_matching_reference

        subroutine regularize_ref_with_noise( refvol, state, label )
            class(image),     intent(inout) :: refvol
            integer,          intent(in)    :: state
            character(len=*), intent(in)    :: label
            integer :: pop
            real    :: var
            var = refvol%variance()
            if( var > TINY )then
                call refvol%add_gauran(params%eps)
                return
            endif
            pop = 0
            if( associated(build%spproj_field) ) pop = build%spproj_field%get_pop(state, 'state')
            write(logfhandle,'(A,I0,A,A,A,I0,A)') &
                &'>>> SKIPPING WHITE NOISE REGULARIZATION FOR ZERO-VARIANCE STATE ', &
                &state, ' ', trim(label), ' REFERENCE; POPULATION=', pop, &
                &'; USING FLAT PLACEHOLDER REFERENCE'
        end subroutine regularize_ref_with_noise

    end subroutine read_mask_filter_refvols

    subroutine pick_lp_est_state( params, build, state )
        class(parameters), intent(in)  :: params
        class(builder),    intent(in)  :: build
        integer,           intent(out) :: state
        integer              :: s
        real                 :: res_avg(params%nstates)
        integer              :: n_particles
        logical, allocatable :: mask(:)
        integer, allocatable :: states(:)
        res_avg = huge(res_avg(1))
        states = build%spproj_field%get_all_asint('state')
        do s = 1, params%nstates
            ! Create mask for particles in this state
            mask = states == s
            n_particles = count(mask)
            if( n_particles > 0 )then
                ! Get average res for this state
                res_avg(s) = sum(build%spproj_field%get_all('res'), mask=mask) / real(n_particles)
            endif
        end do
        deallocate(mask,states)
        ! Select state with best (minimum) resolution
        state = minloc(res_avg, dim=1)
    end subroutine pick_lp_est_state

    subroutine estimate_lp_from_refs( params, build, cline, lpstart, lpstop, state )
        use simple_opt_filter,   only: estimate_lplim3D
        class(parameters), intent(inout) :: params
        class(builder),    intent(inout) :: build
        class(cmdline),    intent(in)    :: cline
        real,              intent(in)    :: lpstart, lpstop
        integer,           intent(in)    :: state
        type(string)       :: vol_even, vol_odd
        type(image)        :: mskvol
        integer            :: npix
        real               :: lpopt
        if( lpstart < lpstop )then
            THROW_HARD('Invalid low-pass range ordering: lpstart must be >= lpstop')
        endif
        ! Use circular mask for low-pass estimation (the assembly handles automasking)
        call mskvol%disc([params%box_crop,  params%box_crop, params%box_crop], params%smpd_crop,&
            &params%msk_crop, npix )
        vol_even = params%vols_even(state)
        vol_odd  = params%vols_odd(state)
        call build%vol%read_and_crop(    vol_even, params%smpd, params%box_crop, params%smpd_crop)
        call build%vol_odd%read_and_crop(vol_odd,  params%smpd, params%box_crop, params%smpd_crop)
        call estimate_lplim3D(build%vol_odd, build%vol, mskvol, lpstart, lpstop, lpopt)
        call build%spproj_field%set_all2single('lp_est', lpopt)
        if( params%l_lpauto )then
            params%lp = lpopt
            params%kfromto(2) = calc_fourier_index(params%lp, params%box_crop, params%smpd_crop)
            call build%spproj_field%set_all2single('lp',params%lp)
        endif
        call mskvol%kill
    end subroutine estimate_lp_from_refs

    !> Prepare the references of every state from the volume sources: the polar reprojection
    !! model in build%pftc unless the pass is Cartesian (l_cart_refine), and the prepared
    !! real-space volumes staged in build%cftc when a Cartesian pass reads them.
    !! With diag_halves (after the matcher's model of the iteration has been prepared) the polar
    !! object is made again from the independent even/odd maps (read_mask_filter_refvols) for the
    !! pose-posterior diagnostic: no band-limit estimation, no shift mapping, no Cartesian volumes.
    subroutine read_mask_filter_reproject_refvols( params, build, cline, map_shift, diag_halves )
        use simple_polarft_calc, only: vol_pad2ref_pfts_opt
        class(parameters), intent(inout)        :: params
        class(builder),    intent(inout)        :: build
        class(cmdline),    intent(in)           :: cline
        logical,           optional, intent(in) :: map_shift
        logical,           optional, intent(in) :: diag_halves
        real      :: xyz(3)
        integer   :: s, nrefs, state
        logical   :: do_center, l_map_shift, l_cartesian_only, l_cart_refs, l_diag_halves
        l_map_shift = .true.
        if( present(map_shift) ) l_map_shift = map_shift
        l_diag_halves = .false.
        if( present(diag_halves) ) l_diag_halves = diag_halves
        if( l_diag_halves )then
            if( params%l_cart_refine ) THROW_HARD('the pose-posterior diagnostic model is polar; read_mask_filter_reproject_refvols')
            l_map_shift = .false.
        endif
        l_cartesian_only = params%l_cart_refine
        l_cart_refs      = cart_refs_needed(params) .and. .not. l_diag_halves
        if( any_volume_source_defined(cline, params%nstates) &
            &.and. (.not. complete_volume_source_defined(cline, params%nstates)) )then
            THROW_HARD('incomplete multi-state volume source; provide vol1..volN')
        endif
        if( .not. complete_volume_source_available(params) )then
            THROW_HARD('cannot prepare reference sections without complete volume source files')
        endif
        if( .not. l_diag_halves )then
            call pick_lp_est_state(params, build, state)
            if( trim(params%filt_mode).eq.'uniform' .and. &
                &cline%defined('lpstart') .and. cline%defined('lpstop') )then
                call estimate_lp_from_refs(params, build, cline, params%lpstart, params%lpstop, state)
            endif
        endif
        if( .not. l_cartesian_only )then
            if( build%eulspace%get_noris() /= params%nspace )then
                call build%eulspace%kill
                call build%eulspace%new(params%nspace, is_ptcl=.false.)
                call build%pgrpsyms%build_refspiral(build%eulspace)
            endif
            nrefs = params%nspace * params%nstates
            call build%pftc%new(params, nrefs, [1, 1], params%kfromto)
        endif
        if( l_cart_refs ) call build%cftc%new(params%nstates, params%box_crop, 1)
        do s = 1, params%nstates
            call calcrefvolshift_and_mapshifts2ptcls(params, build, s, params%vols(s), &
                & do_center, xyz, map_shift=l_map_shift)
            call read_mask_filter_refvols(params, build, s, diag_halves=l_diag_halves)
            call blend_lowres_eo_for_registration()
            if( do_center )then
                call build%vol%fft()
                call build%vol%shift(xyz)
            endif
            call build%vol%ifft()
            if( l_cart_refs ) call build%cftc%set_refvol(s, .true., build%vol%get_rmat())
            if( .not. l_cartesian_only )then
                call build%vol_pad%new([params%box_croppd, params%box_croppd, params%box_croppd], &
                    &params%smpd_crop, wthreads=.true.)
                call build%vol%pad_fft(build%vol_pad)
                call build%vol_pad%expand_cmat()
                call vol_pad2ref_pfts_opt(build%pftc, build%vol_pad, build%eulspace, s, .true.)
                call build%vol_pad%kill
                call build%vol_pad%kill_expanded
            endif
            if( do_center )then
                call build%vol_odd%fft()
                call build%vol_odd%shift(xyz)
            endif
            call build%vol_odd%ifft()
            if( l_cart_refs ) call build%cftc%set_refvol(s, .false., build%vol_odd%get_rmat())
            if( .not. l_cartesian_only )then
                call build%vol_odd_pad%new([params%box_croppd, params%box_croppd, params%box_croppd], &
                    &params%smpd_crop, wthreads=.true.)
                call build%vol_odd%pad_fft(build%vol_odd_pad)
                call build%vol_odd_pad%expand_cmat()
                call vol_pad2ref_pfts_opt(build%pftc, build%vol_odd_pad, build%eulspace, s, .false.)
                call build%vol_odd_pad%kill
                call build%vol_odd_pad%kill_expanded
            endif
        end do
    contains

        subroutine blend_lowres_eo_for_registration()
            type(image) :: vol_avg_blend
            integer     :: find4eoavg
            if( params%l_lpset ) return
            if( .not. build%vol%is_ft()     ) THROW_HARD('even reference must be FTed; blend_lowres_eo_for_registration')
            if( .not. build%vol_odd%is_ft() ) THROW_HARD('odd reference must be FTed; blend_lowres_eo_for_registration')
            find4eoavg = max(K4EOAVGLB, calc_fourier_index(FREQ4EOAVG3D, params%box_crop, params%smpd_crop))
            if( any(build%fsc(s,:) > 0.) )then
                find4eoavg = min(find4eoavg, get_find_at_crit(build%fsc(s,:), FSC4EOAVG3D))
            endif
            ! read_mask_filter_refvols leaves both references in Fourier space.
            ! Build the average in Fourier space to avoid extra volume FFTs.
            call vol_avg_blend%copy(build%vol)
            call vol_avg_blend%add(build%vol_odd)
            call vol_avg_blend%mul(0.5)
            call build%vol%insert_lowres(vol_avg_blend, find4eoavg)
            call build%vol_odd%insert_lowres(vol_avg_blend, find4eoavg)
            call vol_avg_blend%kill
        end subroutine blend_lowres_eo_for_registration

    end subroutine read_mask_filter_reproject_refvols

end module simple_matcher_refvol_utils
