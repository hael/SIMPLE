!@descr: display products of a state: its prior-free average on the sphere, FSC weight, B and low-pass
module simple_postprocess_strategy
use simple_core_module_api
use simple_parameters,       only: parameters
use simple_cmdline,          only: cmdline
use simple_sp_project,       only: sp_project
use simple_image,            only: image
use simple_image_msk,        only: image_msk
use simple_vol_pproc_policy, only: envelope_guinier_bfac, write_classical_display, state_mask_is_compatible, &
    &display_needs_envelope
implicit none
private
public :: run_postprocess, write_state_display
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
        if( cline%defined('imgkind') ) kind = trim(params%imgkind)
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
        call postprocess_volume_from_files(volume, fsc, box, smpd, params, cline, state)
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

    !> A class-average volume is filtered, not postprocessed: the volume
    !! low-passed at lp= or else at the FSC=0.143 resolution of its FSC, written as <volume>_lp. No weight, B or mask.
    subroutine lowpass_class_average( volume, fsc_file, box, smpd, params, cline )
        use simple_vol_pproc_policy, only: write_lowpass_volume
        use simple_string_utils,     only: fmt_dec, log_item
        class(string),     intent(in) :: volume, fsc_file
        integer,           intent(in) :: box
        real,              intent(in) :: smpd
        class(parameters), intent(in) :: params
        class(cmdline),    intent(in) :: cline
        real, allocatable :: fsc(:), res(:)
        type(string) :: vol_out
        real         :: lp, fsc05, fsc0143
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

    !> A volume bound by a valid final record in its directory (its average or working map by voxel digest) takes
    !! the final's display recipe on the record's set, written in the execution directory under the requested state;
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
        real, allocatable :: fsc(:)
        type(image)  :: vol, even, odd
        type(string) :: dir, source, stem
        real         :: mskdiam, bfac_rec, bfac, fit_from, fit_to
        integer      :: rec_state, s
        logical      :: l_explicit, l_named_final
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
            ! a record keeps the ordinary route (a class-average volume was low-passed before)
            l_named_final = .false.
            do s = 1,99
                if( basename(volume) == FINAL_STATE_FBODY//int2str_pad(s,2)//MRC_EXT ) &
                    &l_named_final = file_exists(dir//'/'//FINAL_STATE_FBODY//int2str_pad(s,2)//FINAL_FSC_SUFFIX)
            enddo
            if( l_named_final ) THROW_HARD('no valid final record binds '//volume%to_char())
            return
        endif
        l_final = .true.
        call read_final_record(dir, rec_state, box, smpd, even, odd, fsc, mskdiam, l_explicit, bfac_rec)
        if( cline%defined('bfac') )then
            l_explicit = .true.
            bfac_rec   = params%bfac
        endif
        ! the set is the record's, the display the requested state's, in the execution directory: a merged
        ! parent's state 2 reads a child's state 1 and never writes into the child's directory
        stem = FINAL_STATE_FBODY//int2str_pad(params%state,2)
        write(logfhandle,'(A)') log_item('POSTPROCESS', 'final record of state '//int2str(rec_state)//' in '//dir%to_char()// &
            &' binds '//volume%to_char()//': the final display recipe, written as state '//int2str(params%state)// &
            &' to the execution directory')
        call write_final_displays(stem, even, odd, mskdiam, fsc, l_explicit, bfac_rec, &
            &.not. cline%defined('mirr') .or. params%mirr /= 'no', bfac, source, fit_from, fit_to)
        call even%kill
        call odd%kill
    end function postprocess_final

    !> The ordinary route. A reference set is validated and displays its prior-free average on the sphere: the
    !! recorded one beside a reference solved on another window, else the average of its prior-free pair. A map
    !! without a record is filtered as it is given, a regularized one from the prior-free pair beside it.
    subroutine postprocess_volume_from_files( volume, fsc_file, box, smpd, params, cline, state )
        use simple_refine3D_fnames,     only: refine3D_state_vol_fbody, refine3D_state_vol_fname, SPHERE_AVG_SUFFIX
        use simple_sigma2_state_file,   only: sigma2_state_digest_file
        use simple_string_utils,        only: log_item
        use simple_halfmap_diagnostics, only: read_support_provenance
        use simple_refine3D_provenance, only: refine3D_provenance, REFSET_OK, REFSET_LEGACY, &
            &provenance_file, provenance_pending_file
        class(string),     intent(in)    :: volume, fsc_file
        integer,           intent(in)    :: box, state
        real,              intent(in)    :: smpd
        class(parameters), intent(inout) :: params
        class(cmdline),    intent(in)    :: cline
        character(len=*), parameter   :: NO_SPHERE_PAIR = 'no display: the map is solved on a density or explicit '// &
            &'window and its set records no average on the sphere'
        real,             allocatable :: fsc(:)
        type(refine3D_provenance) :: record
        type(string)              :: stem, fe, fo, curve_file, recorded_fsc, name, iter_prefix, anchor, canonical
        type(image)               :: source, even, odd
        integer                   :: status, generation, dims(3)
        logical                   :: volume_exists, grid_ok, constrained, found, verified, ml, pair, atomic
        character(len=16)         :: solve_kind
        character(len=STDLEN)     :: message
        call state_mask_is_compatible(volume,box,smpd,volume_exists,grid_ok)
        if( .not. grid_ok ) THROW_HARD('missing or incompatible postprocess input '//volume%to_char())
        stem = basename(volume)
        dims = box
        anchor = volume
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
        if( status /= REFSET_OK .and. status /= REFSET_LEGACY ) THROW_HARD(trim(message))
        if( status == REFSET_OK .and. .not. verified ) THROW_HARD('postprocess reference set has no recorded support sidecar')
        call read_support_provenance(anchor,constrained,found,solve_kind=solve_kind,atomic=atomic)
        if( .not. fsc_file%is_blank() ) curve_file = fsc_file
        ml = .false.
        if( status == REFSET_OK )then
            call record%apply_display_settings(cline,params)
            call record%display_sources(state,fe,fo,generation)
            if( cline%defined('which_iter') .and. params%which_iter /= generation ) &
                &THROW_HARD('replay is available only for the current generation')
            if( .not. cline%defined('fsc') ) curve_file = recorded_fsc
            name = add2fbody(anchor,MRC_EXT,SPHERE_AVG_SUFFIX)
            if( record%contains_file(name) )then
                if( .not. compatible_map(name) ) THROW_HARD('recorded average on the sphere is on an incompatible grid')
                call source%new(dims,smpd)
                call source%read(name)
                pair = .false.
            else
                ! a reference solved on the sphere: its prior-free pair is the pair on the sphere
                if( constrained ) THROW_HARD(NO_SPHERE_PAIR)
                if( (atomic .or. solve_kind == 'regularized') .and. &
                    &.not. record%contains_file(add2fbody(anchor,MRC_EXT,'_even_unfil')) ) &
                    &THROW_HARD('the reference set does not identify the prior-free pair')
                pair = compatible_map(fe) .and. compatible_map(fo)
                if( .not. pair ) THROW_HARD('verified half pair is on an incompatible grid')
                call average_halves
            endif
        else
            if( found .and. constrained ) THROW_HARD(NO_SPHERE_PAIR)
            name = basename(volume)
            iter_prefix = refine3D_state_vol_fbody(state)//'_iter'
            if( index(name%to_char(),iter_prefix%to_char()) == 1 ) &
                &THROW_HARD('historical iteration replay is unavailable; read its completed display')
            fe = add2fbody(volume,MRC_EXT,'_even_unfil')
            fo = add2fbody(volume,MRC_EXT,'_odd_unfil')
            pair = compatible_map(fe) .and. compatible_map(fo)
            ml = solve_kind == 'regularized'
            if( ml .and. pair )then
                ! B is never fitted on a regularized map: the prior-free pair beside it is the source
                call average_halves
                ml = .false.
            else
                call source%new(dims,smpd)
                call source%read(volume)
            endif
        endif
        call record%kill
        if( .not. curve_file%is_blank() )then
            if( file_exists(curve_file) )then
                fsc = file2rarr(curve_file)
                if( size(fsc) /= fdim(box)-1 ) deallocate(fsc)
            endif
        endif
        if( .not. allocated(fsc) .and. pair )then
            call read_halves
            call pair_fsc
            curve_file = 'prior-free half pair'
        endif
        if( allocated(fsc) ) write(logfhandle,'(A)') log_item('POSTPROCESS','FSC from '//curve_file%to_char())
        call write_state_display(stem,source,params,cline,state,.not. cline%defined('mirr') .or. params%mirr /= 'no', &
            &.true.,ml,fsc)
        call source%kill
        call even%kill
        call odd%kill
    contains
        logical function compatible_map(name)
            class(string), intent(in) :: name
            logical :: exists
            call state_mask_is_compatible(name,box,smpd,exists,compatible_map)
        end function compatible_map

        subroutine read_halves
            if( even%exists() ) return
            if( L_BENCH_GLOB ) write(logfhandle,'(A)') log_item('POSTPROCESS','read the prior-free even and odd maps')
            call even%new(dims,smpd)
            call odd%new(dims,smpd)
            call even%read(fe)
            call odd%read(fo)
        end subroutine read_halves

        subroutine average_halves
            call read_halves
            call source%copy(even)
            call source%add(odd)
            call source%mul(0.5)
        end subroutine average_halves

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
    end subroutine postprocess_volume_from_files

    !> The classical display of a state's average under stem: FSC weight, B and low-pass at the FSC=0.143 resolution,
    !! or at lp= without a curve. No mask: avg keeps the one window of its PCG solve. B is the command line's, else
    !! the Guinier fit of a copy of avg inside its density envelope.
    subroutine write_state_display( stem, avg, params, cline, state, mirror, write_lp, ml_shrunk, fsc )
        use simple_string_utils, only: fmt_dec, log_item
        class(string),     intent(in) :: stem
        class(image),      intent(in) :: avg
        class(parameters), intent(in) :: params
        class(cmdline),    intent(in) :: cline
        integer,           intent(in) :: state
        logical,           intent(in) :: mirror, write_lp, ml_shrunk
        real, optional,    intent(in) :: fsc(:)
        real, allocatable :: res(:)
        type(image_msk) :: fit_envelope
        type(string)    :: bfac_source
        real            :: cutoff, fsc05, bfac
        logical         :: explicit_bfac
        if( present(fsc) )then
            res = get_resarr(avg%get_box(),avg%get_smpd())
            call get_resolution(fsc,res,fsc05,cutoff)
            write(logfhandle,'(A)') log_item('POSTPROCESS','state '//int2str(state)//': FSC=0.5/0.143 at '// &
                &fmt_dec(fsc05,2)//'/'//fmt_dec(cutoff,2)//' A')
            if( cutoff < TINY ) cutoff = res(1)
        else
            if( .not. cline%defined('lp') ) THROW_HARD('postprocess requires an FSC, prior-free pair or explicit lp')
            cutoff = params%lp
        endif
        bfac = params%bfac
        explicit_bfac = cline%defined('bfac')
        bfac_source = 'command line'
        if( display_needs_envelope(explicit_bfac,cutoff) ) &
            &call fit_envelope%automask3D(params,avg,.false.,lp_override=params%envmsklp,l_report=.false.)
        if( .not. explicit_bfac ) bfac = envelope_guinier_bfac(avg,fit_envelope,cutoff,bfac_source)
        call fit_envelope%kill_bimg
        write(logfhandle,'(A)') log_item('POSTPROCESS','state '//int2str(state)//': cutoff '//fmt_dec(cutoff,2)// &
            &' A, B-factor '//fmt_dec(bfac,2)//' A^2 ('//bfac_source%to_char()//'), no mask')
        call write_classical_display(stem,avg,cutoff,bfac,ml_shrunk,mirror,write_lp,fsc)
    end subroutine write_state_display

end module simple_postprocess_strategy
