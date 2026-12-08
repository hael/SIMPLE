!@descr: classical and nonuniform display products from a state's reconstruction, prior-free pair and FSC
module simple_postprocess_strategy
use simple_core_module_api
use simple_parameters,       only: parameters
use simple_cmdline,          only: cmdline
use simple_sp_project,       only: sp_project
use simple_image,            only: image
use simple_image_msk,        only: image_msk
use simple_vol_pproc_policy, only: nu_display_bfac, weight_nu_average, write_classical_display, write_nu_display, &
    &remove_display_products, state_mask_is_compatible, state_envelope_fname, display_needs_envelope
implicit none
private
public :: run_postprocess, postprocess_volume_from_files
#include "simple_local_flags.inc"

contains

    subroutine run_postprocess(cline)
        class(cmdline), intent(inout) :: cline
        type(parameters) :: params
        type(sp_project) :: project
        type(string)     :: volume, fsc, kind
        integer          :: state, box, fsc_box, dims(3), nz
        real             :: smpd
        logical          :: override, l_cavg
        if( cline%defined('outvol') ) THROW_HARD('postprocess derives all output names from its input volume')
        if( .not. cline%defined('mkdir') ) call cline%set('mkdir','yes')
        call cline%set('oritype','out')
        call params%new(cline)
        if( params%postprocess == 'no' ) return
        state = params%state
        kind = 'vol'
        if( cline%defined('imgkind') .and. params%imgkind /= 'unfil' ) kind = trim(params%imgkind)
        call project%read_segment('out', params%projfile)
        override = cline%defined('vol'//int2str(state))
        if( .not. override .and. cline%defined('vol1') ) &
            &THROW_HARD('postprocess: use vol'//int2str(state)//' to override state '//int2str(state))
        if( override )then
            volume = trim(params%vols(state)%to_char())
            call find_ldim_nptcls(volume, dims, nz)
            if( any(dims /= dims(1)) ) THROW_HARD('postprocess needs a cubic volume')
            box = dims(1)
            smpd = find_img_smpd(volume)
        else
            call project%get_vol(kind%to_char(), state, volume, smpd, box)
        endif
        l_cavg = is_class_average_volume(project, kind, state, volume)
        if( cline%defined('fsc') )then
            fsc = params%fsc
            if( .not. file_exists(fsc) ) THROW_HARD('missing explicit FSC file '//fsc%to_char())
        else if( (.not. override .or. l_cavg) .and. project%isthere_in_osout('fsc',state) )then
            call project%get_fsc(state,fsc,fsc_box)
            if( box /= fsc_box ) call fsc%kill
        endif
        call project%kill
        if( l_cavg )then
            call lowpass_class_average(volume, fsc, box, smpd, params, cline)
            return
        endif
        if( postprocess_final(volume, box, smpd, params, cline) ) return
        call postprocess_volume_from_files(volume, fsc, box, smpd, params, cline, state, .true.)
    end subroutine run_postprocess

    !> the project's class-average volume of the state: the vol_cavg entry, or a volume override naming its file
    logical function is_class_average_volume( project, kind, state, volume ) result( l_cavg )
        use simple_syslib, only: simple_abspath
        class(sp_project), intent(in) :: project
        class(string),     intent(in) :: kind, volume
        integer,           intent(in) :: state
        type(string) :: cavg_volume
        real         :: cavg_smpd
        integer      :: cavg_box
        l_cavg = kind%to_char() == 'vol_cavg'
        if( l_cavg ) return
        if( .not. project%isthere_in_osout('vol_cavg', state) ) return
        call project%get_vol('vol_cavg', state, cavg_volume, cavg_smpd, cavg_box)
        if( .not. file_exists(cavg_volume) .or. .not. file_exists(volume) ) return
        l_cavg = simple_abspath(cavg_volume) == simple_abspath(volume)
    end function is_class_average_volume

    !> A class-average volume is filtered, not postprocessed (final_delivery_postprocessing.md, ruling C1): the volume
    !! low-passed at lp= or else at the FSC=0.143 resolution of its FSC, written as <volume>_lp. No weight, B or mask.
    subroutine lowpass_class_average( volume, fsc_file, box, smpd, params, cline )
        use simple_vol_pproc_policy, only: write_lowpass_volume
        use simple_string_utils,     only: fmt_dec, log_item
        class(string),     intent(in) :: volume, fsc_file
        integer,           intent(in) :: box
        real,              intent(in) :: smpd
        class(parameters), intent(in) :: params
        class(cmdline),    intent(in) :: cline
        type(string)      :: vol_out
        real, allocatable :: fsc(:), res(:)
        real              :: lp, fsc05, fsc0143
        lp = 0.
        if( cline%defined('lp') )then
            lp = params%lp
        else if( .not. fsc_file%is_blank() )then
            fsc = file2rarr(fsc_file)
            res = get_resarr(box, smpd)
            if( size(fsc) /= size(res) ) THROW_HARD('class-average FSC does not match the volume box')
            call get_resolution(fsc, res, fsc05, fsc0143)
            lp = fsc0143
        endif
        if( .not. (lp > 0.) ) THROW_HARD('a class-average volume needs an FSC or lp= for its low-pass')
        vol_out = add2fbody(basename(volume), MRC_EXT, LP_SUFFIX)
        call write_lowpass_volume(volume, lp, vol_out, smpd, box=box)
        write(logfhandle,'(A)') log_item('POSTPROCESS', 'class-average volume '//volume%to_char()//' low-passed at '//&
            &fmt_dec(max(lp, 2.*smpd), 2)//' A, no postprocessing: '//vol_out%to_char())
    end subroutine lowpass_class_average

    !> decision 22: a volume bound by a valid final record in its directory (its average or working map by voxel
    !! digest) takes the final's display recipe on the record's set, written beside it under the record's state;
    !! a final map beside its state's record that the record does not bind stops. False: the ordinary route follows.
    logical function postprocess_final( volume, box, smpd, params, cline ) result( l_final )
        use simple_final_halfmaps,   only: find_final_record, read_final_record
        use simple_vol_pproc_policy, only: write_final_displays
        use simple_string_utils,     only: log_item
        use simple_defs_solve3D,     only: FINAL_FSC_SUFFIX
        class(string),     intent(in) :: volume
        integer,           intent(in) :: box
        real,              intent(in) :: smpd
        class(parameters), intent(in) :: params
        class(cmdline),    intent(in) :: cline
        type(image)       :: vol, even, odd, mask
        type(string)      :: dir, source, stem
        real, allocatable :: fsc(:)
        real              :: mskdiam, bfac_rec, bfac, fit_from, fit_to
        integer           :: rec_state, s
        logical           :: l_mask, l_explicit, l_named_final
        l_final = .false.
        dir = get_fpath(volume)
        if( .not. dir%is_allocated() ) dir = '.'
        if( dir%to_char() == '' ) dir = '.'
        call vol%new([box,box,box], smpd)
        call vol%read(volume)
        rec_state = find_final_record(dir, vol)
        call vol%kill
        if( rec_state == 0 )then
            ! a particle final's map that its state's record does not bind has no display recipe; a final without
            ! a record keeps the ordinary route (a class-average volume was low-passed before, ruling C1)
            l_named_final = .false.
            do s = 1,99
                if( basename(volume) == FINAL_STATE_FBODY//int2str_pad(s,2)//MRC_EXT ) &
                    &l_named_final = file_exists(dir//'/'//FINAL_STATE_FBODY//int2str_pad(s,2)//FINAL_FSC_SUFFIX)
            enddo
            if( l_named_final ) THROW_HARD('no valid final record binds '//volume%to_char())
            return
        endif
        l_final = .true.
        call read_final_record(dir, rec_state, box, smpd, even, odd, mask, l_mask, fsc, mskdiam, l_explicit, bfac_rec)
        if( cline%defined('bfac') )then
            l_explicit = .true.
            bfac_rec   = params%bfac
        endif
        stem = dir//'/'//FINAL_STATE_FBODY//int2str_pad(rec_state,2)
        write(logfhandle,'(A)') log_item('POSTPROCESS', 'final record of state '//int2str(rec_state)//' in '//dir%to_char()// &
            &' binds '//volume%to_char()//': the final display recipe')
        call write_final_displays(stem, even, odd, mask, l_mask, fsc, mskdiam, l_explicit, bfac_rec, &
            &.not. cline%defined('mirr') .or. params%mirr /= 'no', bfac, source, fit_from, fit_to)
        call even%kill
        call odd%kill
        call mask%kill
    end function postprocess_final

    subroutine postprocess_volume_from_files( volume, fsc_file, box, smpd, params, cline, state, build_nu, &
        &output_stem, live_mask_kind, iterative, write_lp )
        use simple_refine3D_fnames,     only: refine3D_state_vol_fbody, refine3D_state_vol_fname
        use simple_sigma2_state_file,   only: sigma2_state_digest_file
        use simple_string_utils,        only: fmt_dec, log_item
        use simple_halfmap_diagnostics, only: read_support_provenance, spherical_fsc_valid
        use simple_refine3D_provenance, only: refine3D_provenance, REFSET_OK, REFSET_LEGACY, &
            &provenance_file, provenance_pending_file
        class(string),     intent(in)           :: volume, fsc_file
        integer,           intent(in)           :: box, state
        real,              intent(in)           :: smpd
        class(parameters), intent(inout)        :: params
        class(cmdline),    intent(in)           :: cline
        logical,           intent(in)           :: build_nu
        class(string),     optional, intent(in) :: output_stem
        character(len=*),  optional, intent(in) :: live_mask_kind
        logical,           optional, intent(in) :: iterative, write_lp
        type(refine3D_provenance) :: record
        type(string)              :: stem, fe, fo, curve_file, recorded_fsc, maskfile, source, iter_prefix, anchor, canonical
        type(image)               :: shipped, even, odd, avg, mask, skirt
        type(image_msk)           :: envelope
        real, allocatable         :: fsc(:), res(:)
        real                      :: cutoff, fsc05, bfac
        integer                   :: status, generation, current_density, dims(3)
        logical                   :: volume_exists, grid_ok, need_envelope, explicit_bfac
        logical                   :: constrained, found, verified, ml, pair, use_nu, mirror, hard, base_map, atomic
        character(len=16)         :: solve_kind, mask_kind, support
        character(len=STDLEN)     :: message
        call state_mask_is_compatible(volume,box,smpd,volume_exists,grid_ok)
        if( .not. grid_ok ) THROW_HARD('missing or incompatible postprocess input '//volume%to_char())
        stem = basename(volume)
        if( present(output_stem) ) stem = output_stem
        base_map = params%imgkind == 'unfil'
        if( base_map ) stem = add2fbody(stem,MRC_EXT,'_unfil')
        dims = box
        status = REFSET_LEGACY
        verified = .false.
        anchor = volume
        if( .not. present(live_mask_kind) )then
            ! A class-average final copies the map. Bind that copy to its canonical set only while both match.
            if( basename(volume) == FINAL_STATE_FBODY//int2str_pad(state,2)//MRC_EXT .and. &
                &.not. file_exists(provenance_file(volume)) .and. .not. file_exists(provenance_pending_file(volume)) )then
                canonical = get_fpath(volume)//refine3D_state_vol_fname(state)
                if( file_exists(provenance_file(canonical)) .or. file_exists(provenance_pending_file(canonical)) )then
                    if( .not. file_exists(canonical) ) THROW_HARD('missing canonical volume for final display replay')
                    if( sigma2_state_digest_file(volume) /= sigma2_state_digest_file(canonical) ) &
                        &THROW_HARD('final volume differs from the current canonical reconstruction')
                    anchor = canonical
                endif
            endif
            write(logfhandle,'(A)') log_item('POSTPROCESS','reading reference set for '//anchor%to_char())
            call record%new(anchor,'reference',message)
            status = record%validate_reference_set(recorded_fsc,verified,message)
        endif
        if( status /= REFSET_OK .and. status /= REFSET_LEGACY ) THROW_HARD(trim(message))
        solve_kind = ''
        current_density = -1
        atomic = .false.
        if( status == REFSET_OK .and. .not. verified ) THROW_HARD('postprocess reference set has no recorded support sidecar')
        call read_support_provenance(anchor,constrained,found,solve_kind=solve_kind,current_density=current_density, &
            &atomic=atomic)
        ml = solve_kind == 'regularized' .and. .not. base_map
        if( .not. fsc_file%is_blank() ) curve_file = fsc_file
        mask_kind = 'no'
        if( status == REFSET_OK )then
            call record%apply_display_settings(cline,params)
            call record%display_sources(state,fe,fo,maskfile,mask_kind,generation)
            if( cline%defined('which_iter') .and. params%which_iter /= generation ) &
                &THROW_HARD('masked replay is available only for the current generation')
            if( .not. cline%defined('fsc') ) curve_file = recorded_fsc
            if( (atomic .or. solve_kind == 'regularized') .and. &
                &.not. record%contains_file(add2fbody(anchor,MRC_EXT,'_even_unfil')) ) &
                &THROW_HARD('the reference set does not identify the prior-free pair')
        else
            source = basename(volume)
            iter_prefix = refine3D_state_vol_fbody(state)//'_iter'
            if( .not. present(live_mask_kind) .and. index(source%to_char(),iter_prefix%to_char()) == 1 ) &
                &THROW_HARD('historical iteration replay is unavailable; read its completed display')
            fe = add2fbody(volume,MRC_EXT,'_even_unfil')
            fo = add2fbody(volume,MRC_EXT,'_odd_unfil')
            if( present(live_mask_kind) ) mask_kind = live_mask_kind
            if( mask_kind /= 'no' )then
                maskfile = get_fpath(volume)//state_envelope_fname(mask_kind,state)
            endif
        endif
        if( mask_kind /= 'no' ) call load_window(maskfile,mask)
        hard = .false.
        if( ml .and. (mask_kind == 'density' .or. mask_kind == 'order') )then
            if( current_density < 0 ) THROW_HARD('current density skirt of shipped ML input is unresolved in this record')
            if( current_density == 1 )then
                hard = mask_kind == 'density'
                if( mask_kind == 'order' )then
                    maskfile = get_fpath(volume)//state_envelope_fname('density',state)
                    if( status == REFSET_OK .and. .not. record%contains_file(maskfile) ) &
                        &THROW_HARD('order mask has no verified density skirt')
                    call load_window(maskfile,skirt)
                endif
            endif
        endif
        call record%kill
        pair = compatible_half(fe) .and. compatible_half(fo)
        if( status == REFSET_OK .and. .not. pair ) THROW_HARD('verified half pair is on an incompatible grid')
        if( base_map .and. .not. pair ) THROW_HARD('imgkind=unfil requires a compatible prior-free pair')
        if( .not. curve_file%is_blank() )then
            if( file_exists(curve_file) )then
                fsc = file2rarr(curve_file)
                if( size(fsc) /= fdim(box)-1 ) deallocate(fsc)
            endif
        endif
        if( present(iterative) )then
            if( iterative .and. params%oritype == 'ptcl3D' )then
                if( .not. allocated(fsc) .or. .not. spherical_fsc_valid(curve_file,state,box,smpd, &
                    &params%mskdiam,params%msk_crop) ) THROW_HARD('particle iteration display requires its spherical FSC')
            endif
        endif
        if( .not. allocated(fsc) .and. pair )then
            call read_halves
            call pair_fsc
            curve_file = 'prior-free half pair'
        endif
        if( allocated(fsc) )then
            res = get_resarr(box,smpd)
            call get_resolution(fsc,res,fsc05,cutoff)
            write(logfhandle,'(A)') log_item('POSTPROCESS','FSC from '//curve_file%to_char()//' 0.5/0.143 at '// &
                &fmt_dec(fsc05,2)//'/'//fmt_dec(cutoff,2)//' A')
            use_nu = build_nu .and. pair .and. cutoff > 2.*smpd + TINY
            if( cutoff < TINY ) cutoff = res(1)
        else
            if( .not. cline%defined('lp') ) THROW_HARD('postprocess requires an FSC, prior-free pair or explicit lp')
            cutoff = params%lp
            use_nu = .false.
        endif
        bfac = params%bfac
        explicit_bfac = cline%defined('bfac')
        need_envelope = display_needs_envelope(explicit_bfac,bfac,cutoff,use_nu)
        if( pair .and. (base_map .or. need_envelope) )then
            call read_halves
            call avg%copy(even)
            call avg%add(odd)
            call avg%mul(0.5)
        endif
        if( base_map )then
            call shipped%copy(avg)
            call shipped%write(stem, del_if_exists=.true.)
        else
            call shipped%new(dims,smpd)
            call shipped%read(volume)
        endif
        if( need_envelope )then
            if( .not. pair ) call avg%copy(shipped)
            call envelope%automask3D(params,avg,.false.,lp_override=params%envmsklp,l_report=.false.)
        endif
        source = 'command line'
        if( .not. explicit_bfac ) bfac = nu_display_bfac(avg,envelope,cutoff,source)
        mirror = .not. cline%defined('mirr') .or. params%mirr /= 'no'
        if( present(iterative) ) mirror = mirror .and. .not. iterative
        support = mask_kind
        if( mask_kind == 'no' ) support = 'none'
        write(logfhandle,'(A)') log_item('POSTPROCESS','state '//int2str(state)//': cutoff '//fmt_dec(cutoff,2)// &
            &' A, B-factor '//fmt_dec(bfac,2)//' A^2 ('//source%to_char()//'), display support '//trim(support))
        call write_classical_display(stem,shipped,cutoff,bfac,ml,mirror,mask,hard,skirt,fsc,write_lp)
        call shipped%kill
        call skirt%kill
        if( use_nu .and. bfac /= 0. )then
            call render_nu
        else if( build_nu )then
            call remove_display_products(stem,.true.)
            if( use_nu )then
                write(logfhandle,'(A)') log_item('POSTPROCESS','NU display skipped: B=0 ('//source%to_char()//')')
            else
                write(logfhandle,'(A)') log_item('POSTPROCESS','NU display skipped: no usable prior-free pair and FSC crossing')
            endif
        endif
        call even%kill
        call odd%kill
        call avg%kill
        call envelope%kill_bimg
        call mask%kill
    contains
        logical function compatible_half(name)
            class(string), intent(in) :: name
            logical :: exists
            call state_mask_is_compatible(name,box,smpd,exists,compatible_half)
        end function compatible_half

        subroutine load_window(name,window)
            class(string), intent(in)    :: name
            type(image),   intent(inout) :: window
            real(c_float), pointer :: w(:,:,:)
            if( .not. compatible_half(name) ) THROW_HARD('missing or incompatible display support '//name%to_char())
            call window%new(dims,smpd)
            call window%read(name)
            call window%get_rmat_ptr(w)
            if( .not. any(w > 0.) ) THROW_HARD('empty display support '//name%to_char())
        end subroutine load_window

        subroutine read_halves
            if( even%exists() ) return
            if( L_BENCH_GLOB ) write(logfhandle,'(A)') log_item('POSTPROCESS','read the prior-free even and odd maps')
            call even%new(dims,smpd)
            call odd%new(dims,smpd)
            call even%read(fe)
            call odd%read(fo)
        end subroutine read_halves

        subroutine pair_fsc
            type(image) :: even_ft, odd_ft
            call even_ft%copy(even)
            call odd_ft%copy(odd)
            call even_ft%fft()
            call odd_ft%fft()
            allocate(fsc(fdim(box)-1),source=0.)
            call even_ft%fsc(odd_ft,fsc)
            call even_ft%kill
            call odd_ft%kill
        end subroutine pair_fsc

        subroutine render_nu
            use simple_nu_filter, only: setup_nu_dmats, set_nu_solvent_envelope, optimize_nu_cutoff_finds, &
                &nu_filter_vol, cleanup_nu_filter
            type(image) :: density
            call setup_nu_dmats(even,odd,params%mskdiam,[real ::],fsc_res=cutoff)
            call set_nu_solvent_envelope(envelope,source='density_envelope')
            call optimize_nu_cutoff_finds()
            call weight_nu_average(avg,fsc,cutoff,bfac)
            call nu_filter_vol(density,avg)
            call cleanup_nu_filter()
            call write_nu_display(stem,density,mask,mirror)
            call density%kill
        end subroutine render_nu
    end subroutine postprocess_volume_from_files

end module simple_postprocess_strategy
