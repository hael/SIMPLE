!@descr: utilities for solve3D de novo map determination used by commanders_solve3D
module simple_solve3D_utils
use simple_commanders_api
use simple_sigma2_bootstrap,     only: ensure_sigma2_for_iteration, sigma2_estimate_available
use simple_commanders_volops,    only: commander_symmetrize_map
use simple_matcher_refvol_utils, only: remove_ref_section_files
use simple_parameters,           only: parameters
use simple_refine3D_fnames,      only: refine3D_fsc_fname, refine3D_startvol_fbody, &
    &refine3D_startvol_fname, refine3D_startvol_half_fname, &
    &refine3D_state_halfvol_fname, refine3D_state_vol_fbody, refine3D_state_vol_fname, refine3D_reprojs_fname
use simple_halfmap_diagnostics,  only: copy_support_provenance, rename_support_provenance, &
    &remove_support_provenance
use simple_solve3D_manifest,     only: solve3D_manifest, solve3D_stage_record
implicit none
#include "simple_local_flags.inc"

! singleton variables
type(lp_crop_inf), allocatable :: lpinfo(:)
logical                        :: l_srch4symaxis             = .false., l_symran = .false.
logical                        :: l_ini3D                    = .false.
logical                        :: l_cavg_ini                 = .false. !< particle stages of a cavg_ini run: the entry stage runs its full budget
logical                        :: l_nonuniform               = .false.
logical                        :: l_state_continue_mode      = .false.
logical                        :: l_refine3D_mode_override   = .false.
logical                        :: l_refine3D_lp_override     = .false.
logical                        :: l_refine3D_lpstop_override = .false.
logical                        :: l_refine3D_trs_override    = .false. !< the user set a positive solve3D shift limit
logical                        :: l_prob_beta_end_override   = .false. !< the user set prob_beta_end: the stages keep it
logical                        :: l_cavgs_mode               = .false.
type(sym)                      :: se1, se2
type(cmdline)                  :: cline_refine3D, cline_symmap, cline_reconstruct3D, cline_reproject
type(string)                   :: refine3D_mode_override
real                           :: update_frac                = 1.0
integer                        :: nstates_glob               = 1, nptcls_eff = 0
integer                        :: nstages_refine3D           = 0
integer,           parameter   :: FINAL_REC_MAXITS_FLOOR     = 5
! state reseeding of multi-state solve3D_cavgs (reseed_states=yes); provisional until validated
integer, parameter :: RESEED_MIN_POP  = 5     ! a state of no more entries leaves the probabilistic search (eul_prob_tab MIN_POP)
real,    parameter :: RESEED_MIN_FRAC = 0.02  ! a state with less of the selected entries is reseeded too

!> Immutable solve3D_addon context for the stage controller. Absent (or
!! inactive) means the standard solve3D path; present and active it gives the add-on's
!! stage 3 an overlap early stop (no symmetry search keeps it at full budget)
!! and puts the frozen_rec handshake on the stage command line. The stage
!! limits follow the standard rule (planned ladder, FSC=0.5 promotion).
!! The add-on runs one stage, the last the base run ran, preceded by one
!! registration pass (l_register): a single full-cohort iteration of global
!! refine=prob at a fixed nspace, no trailing, no filtering or masking, at the
!! entry stage's box and planned limit.
type :: solve3D_addon_ctx
    logical      :: active     = .false.
    real         :: overlap    = 0.95    !< stage-3 early-stopping overlap target
    logical      :: l_register = .false. !< the next stage command line is the registration pass
    type(string) :: frozen_rec           !< frozen run context file
end type solve3D_addon_ctx

! In submodule: simple_solve3D_controller.f90
interface
    module function solve3D_rec_fbody() result(fbody)
        character(len=15) :: fbody
    end function solve3D_rec_fbody

    module function solve3D_lpstop_bounds() result(bounds)
        real :: bounds(2)
    end function solve3D_lpstop_bounds

    module function solve3D_size_lplims( mskdiam ) result( lims )
        real, intent(in) :: mskdiam
        real :: lims(2)
    end function solve3D_size_lplims


    module function solve3D_cenlp_default() result(cenlp)
        real :: cenlp
    end function solve3D_cenlp_default

    module function solve3D_lpsymsrch_lb() result(lp)
        real :: lp
    end function solve3D_lpsymsrch_lb

    module function solve3D_update_frac_max() result(frac)
        real :: frac
    end function solve3D_update_frac_max

    module function solve3D_full_sample_switch_frac() result(frac)
        real :: frac
    end function solve3D_full_sample_switch_frac

    module function solve3D_lpstart_ini3D() result(lp)
        real :: lp
    end function solve3D_lpstart_ini3D

    module function solve3D_lpstop_ini3D() result(lp)
        real :: lp
    end function solve3D_lpstop_ini3D

    module function solve3D_independent_lpstop_default() result(lp)
        real :: lp
    end function solve3D_independent_lpstop_default

    module function solve3D_nstages() result(nstages_out)
        integer :: nstages_out
    end function solve3D_nstages

    module function solve3D_independent_nstages_default() result(nstages_out)
        integer :: nstages_out
    end function solve3D_independent_nstages_default

    module function solve3D_nstages_ini3D() result(nstages_out)
        integer :: nstages_out
    end function solve3D_nstages_ini3D

    module function solve3D_nstages_ini3D_max() result(nstages_out)
        integer :: nstages_out
    end function solve3D_nstages_ini3D_max

    module function solve3D_cavgs_early_nstages() result(nstages_out)
        integer :: nstages_out
    end function solve3D_cavgs_early_nstages

    module pure function solve3D_symsrch_stage( l_symsrch ) result( istage )
        logical, intent(in) :: l_symsrch
        integer :: istage
    end function solve3D_symsrch_stage

    module pure function solve3D_vol_supplied_stage() result(istage)
        integer :: istage
    end function solve3D_vol_supplied_stage

    module pure function solve3D_automsk_stage() result(istage)
        integer :: istage
    end function solve3D_automsk_stage

    module pure function solve3D_uses_delayed_input_lp( l_vol_supplied, nstates ) result( l_delayed )
        logical, intent(in) :: l_vol_supplied
        integer, intent(in) :: nstates
        logical :: l_delayed
    end function solve3D_uses_delayed_input_lp

    module pure function solve3D_stage_skipping( nstates ) result( l_skip )
        integer, intent(in) :: nstates
        logical :: l_skip
    end function solve3D_stage_skipping

    module function solve3D_ml_reg_start_stage() result(istage)
        integer :: istage
    end function solve3D_ml_reg_start_stage

    module function solve3D_stage_trails( params, istage ) result( l_trails )
        class(parameters), intent(in) :: params
        integer,           intent(in) :: istage
        logical :: l_trails
    end function solve3D_stage_trails

    module function solve3D_nsample_default() result(nsample)
        integer :: nsample
    end function solve3D_nsample_default

    module function solve3D_remaining_niters(first_stage, last_stage) result(niters)
        integer, intent(in) :: first_stage, last_stage
        integer :: niters
    end function solve3D_remaining_niters

    module function solve3D_first_free_stage( params, first_stage, l_addon ) result( istage )
        class(parameters), intent(in) :: params
        integer,           intent(in) :: first_stage
        logical,           intent(in) :: l_addon
        integer :: istage
    end function solve3D_first_free_stage

    module subroutine set_cline_refine3D( params, istage, first_stage, l_cavgs, addon )
        class(parameters),                 intent(in)           :: params
        integer,                           intent(in)           :: istage, first_stage
        logical,                           intent(in)           :: l_cavgs
        type(solve3D_addon_ctx),           optional, intent(in) :: addon
    end subroutine set_cline_refine3D

end interface

contains

    integer function solve3D_stage_box_crop( params, istage ) result(box_crop)
        class(parameters), intent(in) :: params
        integer,           intent(in) :: istage
        box_crop = lpinfo(istage)%box_crop
    end function solve3D_stage_box_crop

    real function solve3D_stage_smpd_crop( params, istage ) result(smpd_crop)
        class(parameters), intent(in) :: params
        integer,           intent(in) :: istage
        smpd_crop = real(params%box) / real(solve3D_stage_box_crop(params, istage)) * params%smpd
    end function solve3D_stage_smpd_crop

    subroutine prep_class_command_lines( params, cline, projfile )
        class(parameters), intent(in) :: params
        class(cmdline),    intent(in) :: cline
        class(string),     intent(in) :: projfile
        cline_refine3D      = cline
        cline_symmap        = cline
        cline_reconstruct3D = cline
        cline_reproject     = cline
        call cline_refine3D%delete('gold_std_stage')
        call cline_symmap%delete('gold_std_stage')
        call cline_reconstruct3D%delete('gold_std_stage')
        call cline_reproject%delete('gold_std_stage')
        call strip_sampling_keys(cline_refine3D)
        call strip_sampling_keys(cline_symmap)
        call strip_sampling_keys(cline_reconstruct3D)
        call strip_sampling_keys(cline_reproject)
        l_refine3D_mode_override   = cline%defined('refine')
        l_refine3D_lp_override     = cline%defined('lp')
        l_refine3D_lpstop_override = cline%defined('lpstop')
        l_refine3D_trs_override    = cline%defined('trs') .and. params%trs >= 0.01
        l_prob_beta_end_override   = cline%defined('prob_beta_end')
        if( l_refine3D_mode_override ) refine3D_mode_override = trim(params%refine)
        if( l_refine3D_mode_override ) write(logfhandle,'(A,A)') &
            &'>>> SOLVE3D REFINE MODE OVERRIDE: ', refine3D_mode_override%to_char()
        ! refine3D
        call cline_refine3D%set('prg',                    'refine3D')
        call cline_refine3D%set('pgrp',                  params%pgrp)
        call cline_refine3D%set('projfile',                 projfile)
        call cline_refine3D%delete('box')
        call cline_refine3D%delete('smpd')
        call cline_refine3D%delete('smpd_crop')
        ! symmetrization
        call cline_symmap%set('prg',                'symmetrize_map')
        call strip_reconstruction_keys(cline_symmap)
        call cline_symmap%set('pgrp',                    params%pgrp)
        call cline_symmap%set('projfile',                   projfile)
        call cline_symmap%set('center',                        'yes')
        if( .not. cline_symmap%defined('cenlp') )then
        call cline_symmap%set('cenlp',                 solve3D_cenlp_default())
        endif
        ! re-reconstruct volume
        call cline_reconstruct3D%set('prg',          'reconstruct3D')
        call cline_reconstruct3D%set('projfile',            projfile)
        call cline_reconstruct3D%set('pgrp',             params%pgrp)
        call cline_reconstruct3D%set('ml_reg',                  'no')
        call cline_reconstruct3D%set('objfun',                  'cc')
        call cline_reconstruct3D%delete('box')
        call cline_reconstruct3D%delete('smpd')
        call cline_reconstruct3D%delete('smpd_crop')
        ! no fractional update
        call cline_reconstruct3D%delete('update_frac')
        call cline_reconstruct3D%delete('refs')
        call cline_reconstruct3D%delete('refs_even')
        call cline_reconstruct3D%delete('refs_odd')
        ! re-project volume, only with cavgs
        call cline_reproject%set('prg',                  'reproject')
        call strip_reconstruction_keys(cline_reproject)
        call cline_reproject%set('pgrp',                 params%pgrp)
        call cline_reproject%set('outstk',        'reprojs'//MRC_EXT)
        call cline_reproject%set('smpd',                 params%smpd)
        call cline_reproject%set('box',                   params%box)
        call cline_reproject%set('oritab',          'final_oris.txt')
        call cline_reproject%set('nstates',           params%nstates)
        call cline_reproject%delete('projfile')
    end subroutine prep_class_command_lines

    subroutine strip_refine3D_planning_keys( child_cline, delete_which_iter )
        class(cmdline), intent(inout)        :: child_cline
        logical,        optional, intent(in) :: delete_which_iter
        logical :: l_delete_which_iter
        l_delete_which_iter = .false.
        if( present(delete_which_iter) ) l_delete_which_iter = delete_which_iter
        if( l_delete_which_iter ) call child_cline%delete('which_iter')
        call child_cline%delete('endit')
        call child_cline%delete('automsk')
        call child_cline%delete('filt_mode')
        call child_cline%delete('refs')
        call child_cline%delete('refs_even')
        call child_cline%delete('refs_odd')
        call child_cline%delete('box')
        call child_cline%delete('smpd')
        call child_cline%delete('smpd_crop')
    end subroutine strip_refine3D_planning_keys

    !> solve3D owns the sampling units; the stage controller emits child values
    subroutine strip_sampling_keys( child_cline )
        class(cmdline), intent(inout) :: child_cline
        call child_cline%delete('balance')
        call child_cline%delete('nclust')
    end subroutine strip_sampling_keys

    ! Remove the reconstruction controls from the command line of a child that does not reconstruct.
    ! This list is the strip-side dual of the subset copied by
    ! apply_refine3D_reconstruction_controls below -- extend both together.
    subroutine strip_reconstruction_keys( child_cline )
        class(cmdline), intent(inout) :: child_cline
        call child_cline%delete('maxits_rec')
        call child_cline%delete('maxits_ml')
        call child_cline%delete('rtol')
    end subroutine strip_reconstruction_keys

    ! Copy only controls that genuinely define the reconstruction performed at
    ! the current refinement stage. refine3D maxits is an outer alignment count
    ! and is deliberately not part of this interface.
    subroutine apply_refine3D_reconstruction_controls( child_cline )
        class(cmdline), intent(inout) :: child_cline
        if( cline_refine3D%defined('maxits_rec') )then
            call child_cline%set('maxits_rec', cline_refine3D%get_iarg('maxits_rec'))
        endif
        if( cline_refine3D%defined('maxits_ml') )then
            call child_cline%set('maxits_ml', cline_refine3D%get_iarg('maxits_ml'))
        endif
        if( cline_refine3D%defined('rtol') )then
            call child_cline%set('rtol', cline_refine3D%get_rarg('rtol'))
        endif
        if( cline_refine3D%defined('ml_reg') )then
            call child_cline%set('ml_reg', cline_refine3D%get_carg('ml_reg'))
        endif
        if( cline_refine3D%defined('objfun') )then
            call child_cline%set('objfun', cline_refine3D%get_carg('objfun'))
        endif
        if( cline_refine3D%defined('envmsklp') )then
            call child_cline%set('envmsklp', cline_refine3D%get_rarg('envmsklp'))
        endif
        if( cline_refine3D%defined('which_iter') )then
            call child_cline%set('which_iter', cline_refine3D%get_iarg('which_iter'))
        endif
        ! solve3D_addon: the stage's frozen term joins every reconstruction
        ! the stage owns (in-process handshake, absent on ordinary runs)
        if( cline_refine3D%defined('frozen_rec') )then
            call child_cline%set('frozen_rec', cline_refine3D%get_carg('frozen_rec'))
        endif
    end subroutine apply_refine3D_reconstruction_controls

    subroutine inject_refine3D_volume( params, state, vol )
        class(parameters), intent(inout) :: params
        integer,           intent(in)    :: state
        class(string),     intent(in)    :: vol
        type(string) :: vol_key
        vol_key = 'vol'//int2str(state)
        call cline_refine3D%set(vol_key%to_char(), vol)
        params%vols(state) = vol
        call remove_ref_section_files
        call vol_key%kill
    end subroutine inject_refine3D_volume

    subroutine register_stage_volume( params, state, vol_name, projfile )
        class(parameters), intent(in)           :: params
        integer,           intent(in)           :: state
        class(string),     intent(in)           :: vol_name
        class(string),     intent(in), optional :: projfile
        type(sp_project)            :: spproj
        type(string)                :: fsc_name
        integer                     :: ldim(3), nptcls
        real                        :: smpd
        if( .not. file_exists(vol_name) ) return
        call find_ldim_nptcls(vol_name, ldim, nptcls)
        smpd = find_img_smpd(vol_name)
        if( present(projfile) )then
            call spproj%read_segment('out', projfile)
        else
            call spproj%read_segment('out', params%projfile)
        endif
        call spproj%add_vol2os_out(vol_name, smpd, state, 'vol')
        fsc_name = refine3D_fsc_fname(state)
        if( file_exists(fsc_name) ) call spproj%add_fsc2os_out(fsc_name, state, ldim(1))
        if( present(projfile) )then
            call spproj%write_segment_inside('out', projfile)
        else
            call spproj%write_segment_inside('out', params%projfile)
        endif
        call spproj%kill
        call fsc_name%kill
    end subroutine register_stage_volume

    !> smpd/box describe the sampling the caller expects; the volume on disk
    !! may be at another box (e.g. the full box after the symmetry search while
    !! the stage runs cropped), in which case the pixel size is rescaled with
    !! the box*smpd invariant so the header stays physically correct.
    subroutine write_solve3D_lowpass_snapshot( vol_in, lp, vol_out, smpd, box )
        class(string),     intent(in)           :: vol_in, vol_out
        real,              intent(in)           :: lp, smpd
        integer,           optional, intent(in) :: box
        type(image) :: vol_lp
        integer     :: ldim(3), nptcls
        real        :: lp_eff, smpd_eff
        if( .not. file_exists(vol_in) ) return
        call find_ldim_nptcls(vol_in, ldim, nptcls)
        smpd_eff = smpd
        if( present(box) )then
            if( box > 0 .and. ldim(1) > 0 .and. ldim(1) /= box ) smpd_eff = smpd * real(box) / real(ldim(1))
        endif
        lp_eff = max(2.0 * smpd_eff, lp)
        call vol_lp%new(ldim, smpd_eff)
        call vol_lp%read(vol_in)
        call vol_lp%fft()
        call vol_lp%bp(0., lp_eff)
        call vol_lp%ifft()
        call vol_lp%write(vol_out, del_if_exists=.true.)
        call vol_lp%kill
    end subroutine write_solve3D_lowpass_snapshot

    real function solve3D_state_fsc_lowpass( state, box, smpd, fallback_lp, istage ) result( lp )
        integer,           intent(in)           :: state, box
        real,              intent(in)           :: smpd, fallback_lp
        integer,           optional, intent(in) :: istage
        type(string)      :: fsc_name
        real, allocatable :: fsc(:), res(:)
        real              :: fsc05, fsc0143
        lp = fallback_lp
        ! In cavgs mode the even/odd class-average FSC is only unreliable for the
        ! first stages (ml_reg off). Once ml_reg is active the FSC resolution is
        ! trusted for filtering; final outputs (no istage) always trust it.
        if( l_cavgs_mode )then
            if( present(istage) )then
                if( istage < solve3D_ml_reg_start_stage() ) return
            endif
        endif
        fsc_name = refine3D_fsc_fname(state)
        if( file_exists(fsc_name) )then
            fsc = file2rarr(fsc_name)
            res = get_resarr(box, smpd)
            call get_resolution(fsc, res, fsc05, fsc0143)
            if( fsc0143 > 0. .and. fsc0143 == fsc0143 ) lp = fsc0143
        endif
        if( allocated(fsc) ) deallocate(fsc)
        if( allocated(res) ) deallocate(res)
        call fsc_name%kill
    end function solve3D_state_fsc_lowpass

    subroutine set_symmetry_class_vars( params )
        class(parameters), intent(in) :: params
        type(string) :: pgrp, pgrp_start
        pgrp           = lowercase(trim(params%pgrp))
        pgrp_start     = lowercase(trim(params%pgrp_start))
        l_srch4symaxis = pgrp .ne. pgrp_start
        l_symran       = .false.
        if( pgrp_start.ne.'c1' .or. pgrp.ne.'c1' )then
            se1 = sym(pgrp_start%to_char())
            se2 = sym(pgrp%to_char())
            if(se1%get_nsym() > se2%get_nsym())then
                ! ensure se2 is a subgroup of se1
                if( .not. se1%has_subgrp(pgrp%to_char()) )THROW_HARD('Incompatible symmetry groups; exec_solve3D')
                ! set flag for symmetry randomisation
                ! in case we are moving from a higher to lower group
                l_symran = .true.
            else if( se2%get_nsym() > se1%get_nsym() )then
                ! ensure se1 is a subgroup of se2
                if( .not. se2%has_subgrp(pgrp_start%to_char()) )THROW_HARD('Incompatible symmetry groups; exec_solve3D')
            endif
        endif
    end subroutine set_symmetry_class_vars

    !> the stage ladder of the class-average and particle routes from the molecule's size: linear in A from
    !! mskdiam/8 (10-30 A) to mskdiam/26.7 (4.5-6 A); lpstart replaces the first limit, never finer than the last,
    !! and lpstop coarsens the last
    subroutine set_lplims_from_size( params, spproj, l_cavgs, lpstart, lpstop )
        class(parameters), intent(inout)           :: params
        class(sp_project), intent(in)              :: spproj
        logical,           intent(in)              :: l_cavgs
        real,              optional,    intent(in) :: lpstart, lpstop
        type(string) :: frcs_fname
        real         :: lims(2), trslim_override
        integer      :: nstages
        l_cavgs_mode = l_cavgs
        trslim_override = 0.
        if( l_refine3D_trs_override .and. .not. l_cavgs ) trslim_override = params%trs
        nstages = active_lp_schedule_nstages()
        if( allocated(lpinfo) ) deallocate(lpinfo)
        allocate(lpinfo(nstages))
        if( trim(params%force_lp_range).eq.'yes' )then
            if( .not.(present(lpstart) .and. present(lpstop)) )then
                THROW_HARD('force_lp_range=yes requires both lpstart and lpstop')
            endif
            call lpstages_fast(params%box, nstages, params%smpd, lpstart, lpstop, lpinfo, force_lpstart=.true., &
                &trslim_override=trslim_override)
            return
        endif
        call spproj%get_frcs(frcs_fname, 'frc2D', fail=.false.)
        params%frcs = frcs_fname
        lims = solve3D_size_lplims(params%mskdiam)
        if( present(lpstart) ) lims(1) = max(lpstart, lims(2))
        if( present(lpstop)  ) lims(2) = max(lpstop,  lims(2))
        lims(1) = max(lims(1), lims(2))
        write(logfhandle,'(A,F6.1,A,F6.2,A,F6.2,A)') '>>> SOLVE3D LOW-PASS LADDER FROM MSKDIAM ', params%mskdiam, &
            &' A: ', lims(1), ' -> ', lims(2), ' A'
        call lpstages_setlims(params%box, nstages, params%smpd, lims(1), lims(2), lpinfo, trslim_override=trslim_override)
    end subroutine set_lplims_from_size

    subroutine set_lplims_from_input( params, spproj, lpstart, lpstop, first_stage )
        class(parameters), intent(inout)        :: params
        class(sp_project), intent(in)           :: spproj
        real,              intent(in)           :: lpstart, lpstop
        integer,           optional, intent(in) :: first_stage
        integer :: nstages
        real    :: trslim_override
        l_cavgs_mode = .false.
        trslim_override = 0.
        if( l_refine3D_trs_override ) trslim_override = params%trs
        nstages = active_lp_schedule_nstages()
        if( allocated(lpinfo) ) deallocate(lpinfo)
        allocate(lpinfo(nstages))
        if( present(first_stage) )then
            call lpstages_setlims(params%box, nstages, params%smpd, lpstart, lpstop, lpinfo, first_stage=first_stage, &
                &trslim_override=trslim_override)
        else
            call lpstages_setlims(params%box, nstages, params%smpd, lpstart, lpstop, lpinfo, &
                &trslim_override=trslim_override)
        endif
    end subroutine set_lplims_from_input

    !> solve3D_addon planning branch: the base run's planned ladder from its
    !! manifest, never re-planned from class FRCs. Every stage keeps its
    !! recorded crop, sampling, shift limit and flags, so the frozen sets are
    !! accumulated at the base run's boxes; its matching limit is the planned
    !! one, which the controller promotes from the FSC the add-on measures on
    !! the union, as in the base run (the base run's own promotions reflect the
    !! base population and are not inherited).
    subroutine set_lplims_from_manifest( man )
        class(solve3D_manifest), intent(in) :: man
        type(solve3D_stage_record) :: stage
        integer                    :: i
        l_cavgs_mode = .false.
        if( man%get_nstages() < 1 ) THROW_HARD('solve3D manifest carries no stage ladder')
        if( allocated(lpinfo) ) deallocate(lpinfo)
        allocate(lpinfo(man%get_nstages()))
        do i = 1, man%get_nstages()
            stage = man%get_stage(i)
            lpinfo(i)%lp          = stage%lp_planned
            lpinfo(i)%box_crop    = stage%box_crop
            lpinfo(i)%smpd_crop   = stage%smpd_crop
            lpinfo(i)%scale       = stage%scale
            lpinfo(i)%trslim      = stage%trslim
            lpinfo(i)%frc_crit    = stage%frc_crit
            lpinfo(i)%l_autoscale = stage%l_autoscale
            lpinfo(i)%l_lpset     = stage%l_lpset
        enddo
    end subroutine set_lplims_from_manifest

    integer function active_lp_schedule_nstages() result(nstages)
        nstages = solve3D_nstages()
        if( nstages_refine3D > 0 ) nstages = min(nstages_refine3D, nstages)
        nstages = max(1, nstages)
    end function active_lp_schedule_nstages

    subroutine exec_refine3D( params, istage, xrefine3D )
        class(parameters),     intent(inout) :: params
        integer,               intent(in)    :: istage
        class(commander_base), intent(inout) :: xrefine3D
        type(string) :: stage, vol_name, vol_stage, vol_lp_stage
        integer      :: state
        real         :: lp_snapshot
        call cline_refine3D%delete('endit')
        call xrefine3D%execute(cline_refine3D)
        stage = '_stage'//int2str_pad(istage,2)
        do state = 1, params%nstates
            vol_name  = refine3D_state_vol_fname(state)
            vol_stage = add2fbody(vol_name, string(MRC_EXT),stage)
            vol_lp_stage = add2fbody(vol_stage, MRC_EXT, LP_SUFFIX)
            if( file_exists(vol_name) )then
                lp_snapshot = solve3D_state_fsc_lowpass(state, solve3D_stage_box_crop(params, istage), &
                    &solve3D_stage_smpd_crop(params, istage), lpinfo(istage)%lp, istage)
                call write_solve3D_lowpass_snapshot(vol_name, lp_snapshot, vol_lp_stage, &
                    &solve3D_stage_smpd_crop(params, istage), box=solve3D_stage_box_crop(params, istage))
            endif
        enddo
        call vol_stage%kill
        call vol_lp_stage%kill
    end subroutine exec_refine3D

    ! Preserve the last refinement generation before a boundary reconstruction can replace its maps.
    subroutine save_stage_volumes( params, istage, iteration, initializer )
        use simple_defs_solve3D,        only: INI3D_STAGE_SUFFIX
        use simple_halfmap_diagnostics, only: read_support_provenance
        use simple_refine3D_fnames,     only: refine3D_iter_vol_fname
        use simple_refine3D_provenance, only: refine3D_provenance, REFSET_OK, REFSET_LEGACY
        use simple_syslib,              only: simple_atomic_replace
        use simple_vol_pproc_policy,    only: state_envelope_fname
        class(parameters), intent(in) :: params
        integer,           intent(in) :: istage, iteration
        logical,           intent(in) :: initializer
        character(len=32), parameter :: displays(*) = [character(len=32) :: PPROC_SUFFIX, PPROC_NU_SUFFIX, &
            &PPROC_SUFFIX//NULOCRES_SUFFIX, PPROC_SUFFIX//MIRR_SUFFIX, PPROC_NU_SUFFIX//MIRR_SUFFIX]
        character(len=16), parameter :: maps(*) = [character(len=16) :: '', '_even', '_odd', NUFILT_SUFFIX, &
            &'_even'//NUFILT_SUFFIX, '_odd'//NUFILT_SUFFIX, NULOCRES_SUFFIX]
        character(len=12), parameter :: atomic_maps(*) = [character(len=12) :: '_base','_even_base','_odd_base','_res']
        character(len=7),  parameter :: masks(*) = [character(len=7) :: 'density','nu','order']
        character(len=4),  parameter :: halves(*) = [character(len=4) :: 'even','odd']
        type(refine3D_provenance)    :: record
        type(string)                 :: volume, file, fsc, stage, stem, dest
        character(len=STDLEN)        :: message
        integer                      :: state, i, status, saved_states
        logical                      :: current, verified, constrained, found, atomic
        if( iteration < 1 ) THROW_HARD('stage snapshot requires a completed refinement iteration')
        stage = '_stage'//int2str_pad(istage,2)
        if( initializer ) stage = stage//INI3D_STAGE_SUFFIX
        saved_states = 0
        do state = 1,params%nstates
            volume = refine3D_state_vol_fname(state)
            stem   = refine3D_state_vol_fbody(state)//stage
            call record%new(volume, 'reference', message)
            status = record%validate_reference_set(fsc, verified, message)
            if( status /= REFSET_LEGACY .and. status /= REFSET_OK ) THROW_HARD('stage snapshot: '//trim(message))
            current = record%is_reference_generation(state, iteration)
            if( current ) saved_states = saved_states + 1
            do i = 1,size(maps)
                file = add2fbody(volume, MRC_EXT, trim(maps(i)))
                call publish(file, stem//trim(maps(i))//MRC_EXT, current .and. record%contains_file(file))
            enddo
            ! A base-only solve also ships prior-free halves, even when they coincide with the recorded pair.
            do i = 1,size(halves)
                file = refine3D_state_halfvol_fname(state, trim(halves(i)), unfil=.true.)
                call publish(file, stem//'_'//trim(halves(i))//'_unfil'//MRC_EXT, current .and. file_exists(file))
            enddo
            do i = 1,size(masks)
                file = state_envelope_fname(trim(masks(i)), state)
                dest = add2fbody(file, string(MRC_EXT), stage)
                call publish(file, dest, current .and. record%contains_file(file))
            enddo
            atomic = .false.
            if( current .and. verified ) call read_support_provenance(volume, constrained, found, atomic=atomic)
            do i = 1,size(atomic_maps)
                file = add2fbody(volume, MRC_EXT, trim(atomic_maps(i)))
                call publish(file, stem//trim(atomic_maps(i))//MRC_EXT, atomic)
            enddo
            ! With the stage schedule's B=0, the numbered classical display already contains the no-B view.
            do i = 1,size(displays)
                file = refine3D_iter_vol_fname(state, iteration, trim(displays(i)))
                call publish(file, stem//trim(displays(i))//MRC_EXT, current .and. file_exists(file))
            enddo
            if( initializer )then
                file = refine3D_state_vol_fbody(state)//'_stage'//int2str_pad(istage,2)//LP_SUFFIX//MRC_EXT
                call publish(file, stem//LP_SUFFIX//MRC_EXT, current)
            endif
        enddo
        if( saved_states == 0 )then
            THROW_HARD('no current state volumes for stage '//int2str(istage)//' at iteration '//int2str(iteration))
        endif
    contains
        subroutine publish( source, destination, selected )
            class(string), intent(in) :: source, destination
            logical,       intent(in) :: selected
            type(string) :: temp
            ! A rerun can select a different mask or produce fewer maps for the same state and stage.
            if( .not. selected )then
                call del_file(destination)
                return
            endif
            temp = destination//'.partial'
            call simple_copy_file(source, temp, status)
            if( status == 0 ) call simple_atomic_replace(temp, destination, status)
            if( status /= 0 )then
                call del_file(temp)
                THROW_HARD('cannot publish stage volume '//destination%to_char())
            endif
        end subroutine publish
    end subroutine save_stage_volumes

    !> Replaces each ptcl3D pose by a random symmetry mate. The stage's refinement wrote the poses into projfile,
    !! so they are read back first: spproj still holds the previous stage's.
    subroutine symmetry_randomize_poses( symobj, spproj, projfile )
        type(sym),         intent(inout) :: symobj
        class(sp_project), intent(inout) :: spproj
        class(string),     intent(in)    :: projfile
        call spproj%read_segment('ptcl3D', projfile)
        call symobj%symrandomize(spproj%os_ptcl3D)
        call spproj%write_segment_inside('ptcl3D', projfile)
    end subroutine symmetry_randomize_poses

    !> At each stage boundary, once the stage's command line is emitted: the first freely sampled stage after sticky
    !! stages restarts the update history, as the run's first iteration does, so the sticky subset competes with the
    !! never-searched particles (importance_sampling_fractional_update_policy.md, sticky sampling schedules)
    subroutine release_sticky_subset( spproj, projfile, l_sticky_prev )
        class(sp_project), intent(inout) :: spproj
        class(string),     intent(in)    :: projfile
        logical,           intent(inout) :: l_sticky_prev !< the previous stage refined a sticky subset; set for this one
        logical :: l_sticky
        l_sticky = cline_refine3D%defined('sticky_sampling')
        if( l_sticky_prev .and. .not. l_sticky )then
            call spproj%read_segment('ptcl3D', projfile)
            call spproj%os_ptcl3D%set_nonzero_updatecnt(0)
            call spproj%write_segment_inside('ptcl3D', projfile)
            write(logfhandle,'(A)') '>>> SOLVE3D STICKY SUBSET RELEASED: UPDATE COUNTS RESET BEFORE THE FREE SAMPLING'
        endif
        l_sticky_prev = l_sticky
    end subroutine release_sticky_subset

    subroutine symmetrize( params, istage, spproj, projfile, xrec3D )
        class(parameters),               intent(inout)           :: params
        integer,                         intent(in)              :: istage
        class(sp_project),               intent(inout)           :: spproj
        class(string),                   intent(in)              :: projfile
        class(commander_base),           optional, intent(inout) :: xrec3D
        type(commander_symmetrize_map) :: xsymmap
        type(cmdline)                  :: cline_symrec
        type(string)                   :: vol_iter, vol_sym, stage, vol_stage, vol_lp_stage
        integer                        :: state
        real                           :: lp_snapshot
        real                           :: lpsym, hpsym
        if( l_symran ) call symmetry_randomize_poses(se1, spproj, projfile)
        if( l_srch4symaxis )then
            lpsym = max(solve3D_lpsymsrch_lb(),lpinfo(solve3D_symsrch_stage(l_srch4symaxis))%lp)
            ! the axis search scores the Fourier shells between hp and lpsym; a stage limit coarser than hp (an early
            ! map planned from the class FRCs of very few particles) would leave no shell, so the search's high-pass
            ! is never finer than lpsym and the band holds at least the shell of lpsym
            hpsym = max(params%hp, lpsym)
            write(logfhandle,'(A,F5.1)') '>>> DID SET MAP SYMMETRIZATION LOW-PASS LIMIT (IN A) TO: ', lpsym
            write(logfhandle,'(A)') '>>>'
            if( params%nstates > 1 )then
                write(logfhandle,'(A)') '>>> STATE-WISE MAP SYMMETRIZATION'
            else
                write(logfhandle,'(A)') '>>> MAP SYMMETRIZATION'
            endif
            write(logfhandle,'(A)') '>>>'
            call cline_symmap%set('smpd', solve3D_stage_smpd_crop(params, istage))
            call cline_symmap%set('box',  solve3D_stage_box_crop(params, istage))
            call cline_symmap%set('lp', lpsym)
            call cline_symmap%set('hp', hpsym)
            do state = 1,params%nstates
                vol_iter = refine3D_state_vol_fname(state)
                if( .not. file_exists(vol_iter) )then
                    THROW_HARD('input volume to map symmetrization does not exist for state '//int2str(state))
                endif
                call cline_symmap%set('vol1', vol_iter)
                if( params%nstates > 1 )then
                    vol_sym = 'symmetrized_map_state'//int2str_pad(state,2)//MRC_EXT
                    call cline_symmap%set('state', state)
                    write(logfhandle,'(A,I0)') '>>> MAP SYMMETRIZATION STATE ', state
                else
                    vol_sym = 'symmetrized_map'//MRC_EXT
                    call cline_symmap%delete('state')
                endif
                call cline_symmap%set('outvol', vol_sym)
                call xsymmap%execute(cline_symmap)
                call del_file('SYMAXIS_SEARCH_FINISHED')
            enddo
            ! the alignment changed the frame and the point group: no chain built before it is blended again
            call discard_trailing_chains(params%nstates)
            if( present(xrec3D) )then
                ! symmetric reconstruction
                cline_symrec = cline_reconstruct3D
                call apply_refine3D_reconstruction_controls(cline_symrec)
                ! the symmetric reconstruction belongs to the stage and runs at
                ! its cropped sampling, like the stage-boundary reconstruction;
                ! the base reconstruct3D command line carries no box keys
                call cline_symrec%set('box_crop',   solve3D_stage_box_crop(params, istage))
                call cline_symrec%set('prg',        'reconstruct3D')
                call cline_symrec%set('mkdir',      'no')
                call cline_symrec%set('projfile',   projfile)
                call cline_symrec%set('pgrp',       params%pgrp)
                call cline_symrec%set('which_iter', cline_refine3D%get_iarg('endit'))
                ! full sums in the new frame; they seed a new chain only when the stage this one feeds trails
                call cline_symrec%set('trail_rec', 'no')
                call cline_symrec%delete('update_frac')
                call cline_symrec%delete('trail_seed')
                if( .not. l_cavgs_mode .and. solve3D_stage_trails(params, istage + 1) ) &
                    &call cline_symrec%set('trail_seed', 'yes')
                call strip_refine3D_planning_keys(cline_symrec)
                call xrec3D%execute(cline_symrec)
                do state = 1,params%nstates
                    vol_sym = refine3D_state_vol_fname(state)
                    if( params%nstates > 1 )then
                        call simple_copy_file(vol_sym, string('symmetric_map_state')//int2str_pad(state,2)//MRC_EXT)
                        call copy_support_provenance(vol_sym, string('symmetric_map_state')//int2str_pad(state,2)//MRC_EXT)
                    else
                        call simple_copy_file(vol_sym, string('symmetric_map')//MRC_EXT)
                        call copy_support_provenance(vol_sym, string('symmetric_map')//MRC_EXT)
                    endif
                enddo
                call cline_symrec%kill
            endif
            call commit_deferred_sigma_update(params)
            stage        = '_stage'//int2str_pad(istage,2)
            do state = 1,params%nstates
                vol_sym      = refine3D_state_vol_fname(state)
                vol_stage    = add2fbody(vol_sym, string(MRC_EXT), stage)
                vol_lp_stage = add2fbody(vol_stage, MRC_EXT, LP_SUFFIX)
                lp_snapshot  = solve3D_state_fsc_lowpass(state, solve3D_stage_box_crop(params, istage), &
                    &solve3D_stage_smpd_crop(params, istage), lpinfo(istage)%lp, istage)
                call write_solve3D_lowpass_snapshot(vol_sym, lp_snapshot, vol_lp_stage, &
                    &solve3D_stage_smpd_crop(params, istage), box=solve3D_stage_box_crop(params, istage))
                call inject_refine3D_volume(params, state, vol_sym)
                call vol_stage%kill
                call vol_lp_stage%kill
            enddo
        endif
    end subroutine symmetrize

    !> Remove the trailing chains of every state, with their provenance and pending records.
    subroutine discard_trailing_chains( nstates )
        use simple_refine3D_fnames,     only: refine3D_rec_trail_accum_fname, refine3D_rec_trail_manifest_fname
        use simple_refine3D_provenance, only: provenance_file, provenance_pending_file
        integer, intent(in) :: nstates
        type(string) :: fnames(5)
        integer      :: state, i
        do state = 1, nstates
            fnames(1) = refine3D_rec_trail_manifest_fname(state)
            fnames(2) = provenance_file(fnames(1))
            fnames(3) = refine3D_rec_trail_accum_fname(state, 'even')
            fnames(4) = refine3D_rec_trail_accum_fname(state, 'odd')
            fnames(5) = provenance_pending_file(fnames(1))
            do i = 1, size(fnames)
                if( file_exists(fnames(i)) ) call del_file(fnames(i))
            enddo
        enddo
        do i = 1, size(fnames)
            call fnames(i)%kill
        enddo
    end subroutine discard_trailing_chains

    !> State reseeding of a multi-state class-average run (reseed_states=yes), between stages.
    !! The entries are the even (1..@p ncavgs) and odd (@p ncavgs+1..2*@p ncavgs) halves of the
    !! class averages, with their states @p states (0: not selected; relabelled in place) and
    !! scores @p scores (higher fits better). A state is weak when it holds no more than
    !! RESEED_MIN_POP entries, which the probabilistic search drops for good, or less than
    !! RESEED_MIN_FRAC of the selected entries. Each weak state, the emptiest first, takes from the
    !! most populated state its worst-fitting classes (by the mean score of their halves in that
    !! state), both halves together, until it holds an equal share of the selected entries or
    !! half the donor's entries are taken, whichever comes first. A state that this would leave
    !! with no more than RESEED_MIN_POP entries is left as it is. When a state would still be
    !! empty afterwards, nothing is relabelled: the reconstruction the next stage starts from
    !! needs every state populated. @p nmoved is the number of entries relabelled.
    subroutine reseed_state_labels( states, scores, ncavgs, nstates, nmoved )
        integer, intent(inout) :: states(:)
        real,    intent(in)    :: scores(:)
        integer, intent(in)    :: ncavgs, nstates
        integer, intent(out)   :: nmoved
        integer, allocatable :: order(:), nin(:), states_in(:)
        real,    allocatable :: keys(:)
        logical, allocatable :: l_done(:)
        integer, allocatable :: pops(:)
        integer              :: nsel, s, weak, donor, nwant, nmove, icls, j, ihalf
        nmoved = 0
        if( size(states) /= 2*ncavgs .or. size(scores) /= 2*ncavgs ) THROW_HARD('states and scores must cover both halves of every class average; reseed_state_labels')
        if( nstates < 2 ) return
        nsel      = count(states >= 1 .and. states <= nstates)
        states_in = states
        allocate(pops(nstates), source=0)
        allocate(l_done(nstates), source=.false.)
        allocate(order(ncavgs), nin(ncavgs), source=0)
        allocate(keys(ncavgs), source=0.)
        do
            do s = 1, nstates
                pops(s) = count(states == s)
            enddo
            ! the emptiest weak state not reseeded yet
            weak = 0
            do s = 1, nstates
                if( l_done(s) ) cycle
                if( pops(s) > RESEED_MIN_POP .and. real(pops(s)) >= RESEED_MIN_FRAC * real(nsel) ) cycle
                if( weak == 0 )then
                    weak = s
                else if( pops(s) < pops(weak) )then
                    weak = s
                endif
            enddo
            if( weak == 0 ) exit
            l_done(weak) = .true.
            donor = maxloc(pops, dim=1)
            if( donor == weak ) cycle
            nwant = min(nsel / nstates - pops(weak), pops(donor) / 2)
            if( nwant <= 0 .or. pops(weak) + nwant <= RESEED_MIN_POP ) cycle
            ! the donor's classes, worst-fitting first; classes it holds no half of sort last
            do icls = 1, ncavgs
                nin(icls)   = 0
                keys(icls)  = 0.
                order(icls) = icls
                do ihalf = 0, 1
                    j = icls + ihalf * ncavgs
                    if( states(j) /= donor ) cycle
                    nin(icls)  = nin(icls) + 1
                    keys(icls) = keys(icls) + scores(j)
                enddo
                if( nin(icls) > 0 )then
                    keys(icls) = keys(icls) / real(nin(icls))
                else
                    keys(icls) = huge(keys(icls))
                endif
            enddo
            call hpsort(keys, order)
            nmove = 0
            do j = 1, ncavgs
                if( nmove >= nwant ) exit
                icls = order(j)
                if( nin(icls) == 0 ) exit
                do ihalf = 0, 1
                    if( states(icls + ihalf * ncavgs) == donor ) states(icls + ihalf * ncavgs) = weak
                enddo
                nmove = nmove + nin(icls)
            enddo
            nmoved = nmoved + nmove
        enddo
        if( nmoved == 0 ) return
        do s = 1, nstates
            if( count(states == s) > 0 ) cycle
            states = states_in
            nmoved = 0
            return
        enddo
    end subroutine reseed_state_labels

    subroutine commit_deferred_sigma_update( params )
        use simple_commanders_euclid, only: commander_commit_sigma2
        class(parameters), intent(in) :: params
        type(commander_commit_sigma2) :: xcommit_sigma2
        type(cmdline)                 :: cline_commit_sigma2
        if( params%cc_objfun /= OBJFUN_EUCLID .and. trim(params%cc_emit_sigma) /= 'yes' ) return
        if( .not. cline_refine3D%defined('sigma_commit_deferred') ) return
        if( cline_refine3D%get_carg('sigma_commit_deferred') /= 'yes' ) return
        if( .not. cline_refine3D%defined('endit') ) THROW_HARD('deferred canonical sigma2 update has no final iteration')
        cline_commit_sigma2 = cline_refine3D
        call cline_commit_sigma2%set('prg',                   'commit_sigma2')
        call cline_commit_sigma2%set('mkdir',                 'no')
        call cline_commit_sigma2%set('which_iter',            cline_refine3D%get_iarg('endit'))
        call cline_commit_sigma2%set('sigma_commit_deferred', 'no')
        call xcommit_sigma2%execute(cline_commit_sigma2)
        call cline_commit_sigma2%kill
        call cline_refine3D%set('sigma_commit_deferred', 'no')
        write(logfhandle,'(A)') '>>> SIGMA2 UPDATE: committed canonical state after stage reconstruction'
    end subroutine commit_deferred_sigma_update

    ! Performs reconstruction at selected stage boundaries.
    subroutine calc_rec( params, projfile, xrec3D, istage )
        class(parameters),       intent(inout) :: params
        class(string),           intent(in)    :: projfile
        class(commander_base),   intent(inout) :: xrec3D
        integer,                 intent(in)    :: istage
        type(string)      :: vol_even, vol_odd, vol_even_unfil, vol_odd_unfil, vol_even_order, vol_odd_order
        type(string)      :: tmpl, src, dest, dest_main, dest_even, dest_odd, pgrp, vol_diag
        type(cmdline)     :: cline_rec
        integer           :: state, sigma_iter
        real              :: lp_snapshot
        logical           :: have_even_stage, have_odd_stage, l_seed_trail_chain
        logical           :: l_sigma_bootstrapped
        ! Seed the trailing accumulator chain only when the stage this boundary
        ! feeds actually trails (its refine3D cline is already configured);
        ! seeding earlier would park stale full-weight alignments in the chain.
        l_seed_trail_chain = .false.
        if( cline_refine3D%defined('trail_rec') )then
            l_seed_trail_chain = cline_refine3D%get_carg('trail_rec') .eq. 'yes'
        endif
        ! Reconstruction
        pgrp = trim(params%pgrp)
        if( istage <= solve3D_symsrch_stage(l_srch4symaxis) ) pgrp = trim(params%pgrp_start)
        cline_rec = cline_reconstruct3D
        call apply_refine3D_reconstruction_controls(cline_rec)
        call cline_rec%set('prg',       'reconstruct3D')
        call cline_rec%set('mkdir',     'no')
        call cline_rec%set('projfile',  projfile)
        call cline_rec%set('pgrp',      pgrp)
        call cline_rec%set('box_crop',  solve3D_stage_box_crop(params, istage))
        call cline_rec%set('trail_rec', 'no')
        if( cline_rec%get_carg('ml_reg').ne.'yes' ) call cline_rec%set('objfun','cc')
        do state = 1,params%nstates
            call cline_rec%delete('vol'//int2str(state))
        enddo
        call cline_rec%delete('vol_even')
        call cline_rec%delete('vol_odd')
        call cline_rec%delete('update_frac')
        ! A full stage-boundary reconstruction is the producer of the
        ! trailing accumulator chain: seed it at full-dataset weight so the
        ! consuming trail_rec stage starts from complete blended statistics.
        if( l_seed_trail_chain ) call cline_rec%set('trail_seed', 'yes')
        call strip_refine3D_planning_keys(cline_rec)
        if( stage_rec_is_euclid(cline_rec) )then
            ! The ini3D routes (cavg_ini, cavg_ini_ext) enter at a stage whose
            ! starting reconstruction is ML-regularized before any refine3D
            ! iteration has estimated particle sigmas. One rule for every such
            ! start: seed from particle power spectra at the
            ! consuming stage's start iteration and hand it over through the
            ! canonical state.
            ! The stage's first euclid iteration replaces the seed with
            ! residual sigmas. No-op when the project already owns a compatible
            ! canonical estimate (every later stage boundary).
            sigma_iter = 1
            if( cline_refine3D%defined('startit') ) sigma_iter = max(1, cline_refine3D%get_iarg('startit'))
            call ensure_sigma2_for_iteration(cline_rec, projfile, 'ptcl3D', sigma_iter, params%box, params%smpd, &
                &'SOLVE3D STAGE '//int2str(istage)//' STARTING RECONSTRUCTION', l_sigma_bootstrapped)
            if( l_sigma_bootstrapped ) call cline_rec%set('which_iter', sigma_iter)
        endif
        call xrec3D%execute(cline_rec)
        ! Rename volumes, update cline & project
        do state = 1,params%nstates
            tmpl = refine3D_startvol_fbody(state)
            ! Boundary inputs can use a different grid from the preceding stage's outputs.
            if( istage > 1 ) tmpl = tmpl//'_stage'//int2str_pad(istage,2)
            have_even_stage = .false.
            have_odd_stage  = .false.
            src  = refine3D_state_vol_fname(state)
            dest_main = tmpl//MRC_EXT
            call simple_rename(src, dest_main)
            call rename_support_provenance(src, dest_main)
            vol_diag = add2fbody(dest_main, MRC_EXT, LP_SUFFIX)
            lp_snapshot = solve3D_state_fsc_lowpass(state, solve3D_stage_box_crop(params, istage), &
                &solve3D_stage_smpd_crop(params, istage), lpinfo(istage)%lp, istage)
            call write_solve3D_lowpass_snapshot(dest_main, lp_snapshot, vol_diag, &
                &solve3D_stage_smpd_crop(params, istage), box=solve3D_stage_box_crop(params, istage))
            vol_even = refine3D_state_halfvol_fname(state, 'even')
            if( file_exists(vol_even) )then
                dest = tmpl//'_even_unfil'//MRC_EXT
                vol_even_unfil = refine3D_state_halfvol_fname(state, 'even', unfil=.true.)
                if( file_exists(vol_even_unfil) )then
                    call simple_rename(vol_even_unfil, dest)
                else
                    call simple_copy_file(vol_even, dest)
                endif
                vol_even_order = add2fbody(vol_even, MRC_EXT, '_order')
                if( file_exists(vol_even_order) ) call simple_rename(vol_even_order, tmpl//'_even_order'//MRC_EXT)
                dest = tmpl//'_even'//MRC_EXT
                call simple_rename(vol_even, dest)
                dest_even = dest
                have_even_stage = .true.
            endif
            vol_odd  = refine3D_state_halfvol_fname(state, 'odd')
            if( file_exists(vol_odd) )then
                dest = tmpl//'_odd_unfil'//MRC_EXT
                vol_odd_unfil = refine3D_state_halfvol_fname(state, 'odd', unfil=.true.)
                if( file_exists(vol_odd_unfil) )then
                    call simple_rename(vol_odd_unfil, dest)
                else
                    call simple_copy_file(vol_odd, dest)
                endif
                vol_odd_order = add2fbody(vol_odd, MRC_EXT, '_order')
                if( file_exists(vol_odd_order) ) call simple_rename(vol_odd_order, tmpl//'_odd_order'//MRC_EXT)
                dest = tmpl//'_odd'//MRC_EXT
                call simple_rename(vol_odd, dest)
                dest_odd = dest
                have_odd_stage = .true.
            endif
            ! Update refine3D command line
            call inject_refine3D_volume(params, state, dest_main)
            if( have_even_stage .and. have_odd_stage )then
                params%vols_even(state) = dest_even
                params%vols_odd(state)  = dest_odd
            endif
            ! Update project
            call register_stage_volume(params, state, dest_main, projfile)
        enddo
        call vol_diag%kill
        call vol_even_unfil%kill
        call vol_odd_unfil%kill
        call cline_rec%kill
    end subroutine calc_rec

    !> solve3D_addon producer: accumulate the frozen particles of projfile (a
    !! collision-proof copy of the frozen project) at one consuming box and
    !! publish them as the frozen set of the run context. A local command line
    !! is built from the stage reconstruction controls (the stage command line
    !! must be configured); nothing is renamed, injected or registered, and
    !! the frozen cohort's committed residual sigma2 is consumed, never
    !! re-estimated. The state volumes written at the native box are the
    !! add-on's starting references.
    subroutine calc_frozen_rec( params, projfile, xrec3D, box, frozen_context_fname )
        class(parameters),     intent(in)    :: params
        class(string),         intent(in)    :: projfile
        class(commander_base), intent(inout) :: xrec3D
        integer,               intent(in)    :: box
        class(string),         intent(in)    :: frozen_context_fname
        type(cmdline) :: cline_rec
        integer       :: state
        cline_rec = cline_reconstruct3D
        call apply_refine3D_reconstruction_controls(cline_rec)
        call cline_rec%delete('frozen_rec') ! a producer never consumes
        call cline_rec%set('prg',         'reconstruct3D')
        call cline_rec%set('mkdir',       'no')
        call cline_rec%set('projfile',    projfile)
        call cline_rec%set('pgrp',        params%pgrp)
        call cline_rec%set('box_crop',    box)
        call cline_rec%set('trail_rec',   'no')
        call cline_rec%delete('trail_seed')
        call cline_rec%delete('update_frac')
        if( cline_rec%get_carg('ml_reg').ne.'yes' ) call cline_rec%set('objfun','cc')
        do state = 1,params%nstates
            call cline_rec%delete('vol'//int2str(state))
        enddo
        call cline_rec%delete('vol_even')
        call cline_rec%delete('vol_odd')
        call strip_refine3D_planning_keys(cline_rec)
        if( stage_rec_is_euclid(cline_rec) )then
            if( .not. sigma2_estimate_available(projfile, 'ptcl3D', params%box, params%smpd) )then
                THROW_HARD('solve3D_addon: the frozen project carries no consumable committed residual sigma2 state')
            endif
        endif
        call cline_rec%set('frozen_seed', frozen_context_fname)
        write(logfhandle,'(A,I0)') '>>> SOLVE3D_ADDON: FROZEN ACCUMULATION AT BOX ', box
        call xrec3D%execute(cline_rec)
        call cline_rec%kill
    end subroutine calc_frozen_rec

    !> Does a stage-start reconstruction command line run the euclid/ML estimator
    logical function stage_rec_is_euclid( cline_rec ) result( l_euclid )
        class(cmdline), intent(in) :: cline_rec
        l_euclid = .false.
        if( .not. cline_rec%defined('ml_reg') ) return
        if( cline_rec%get_carg('ml_reg') .ne. 'yes' ) return
        l_euclid = .true.
        if( cline_rec%defined('objfun') ) l_euclid = cline_rec%get_carg('objfun') .eq. 'euclid'
    end function stage_rec_is_euclid

    subroutine gen_ortho_reprojs4viz( params, spproj )
        class(parameters), intent(in)    :: params
        type(sp_project),  intent(inout) :: spproj
        type(string) :: fname
        type(image)  :: final_vol, reprojs
        integer      :: state, ifoo, ldim(3)
        real         :: smpd
        do state = 1, params%nstates
            if( .not.spproj%isthere_in_osout('vol', state) )cycle   ! empty-state case
            fname = refine3D_state_vol_fname(state)
            if( .not. file_exists(fname) )cycle
            exit
        enddo
        call find_ldim_nptcls(fname, ldim, ifoo)
        smpd = params%smpd
        call final_vol%new(ldim, smpd)
        do state = 1, params%nstates
            if( spproj%isthere_in_osout('vol', state) )then
                fname = refine3D_state_vol_fname(state)
                if( .not. file_exists(fname) )cycle
                call final_vol%read(fname)
                call final_vol%generate_orthogonal_reprojs(reprojs)
                call reprojs%write_jpg(refine3D_reprojs_fname(state))
                call reprojs%kill
            endif
        enddo
        call final_vol%kill
    end subroutine gen_ortho_reprojs4viz

    subroutine configure_final_rec_solve_budget( source_cline, final_cline )
        class(cmdline), intent(in)    :: source_cline
        class(cmdline), intent(inout) :: final_cline
        integer :: maxits_final
        maxits_final = FINAL_REC_MAXITS_FLOOR
        if( source_cline%defined('maxits_rec') ) &
            &maxits_final = max(FINAL_REC_MAXITS_FLOOR, source_cline%get_iarg('maxits_rec'))
        call final_cline%set('maxits_rec', maxits_final)
        if( source_cline%defined('maxits_ml') ) &
            &call final_cline%set('maxits_ml', source_cline%get_iarg('maxits_ml'))
    end subroutine configure_final_rec_solve_budget

    subroutine write_final_rec_outputs( params, spproj, lp, displays )
        use simple_syslib,           only: simple_atomic_replace
        use simple_vol_pproc_policy, only: remove_display_products
        logical,           intent(in) :: displays
        class(parameters), intent(in) :: params
        class(sp_project), intent(in) :: spproj
        real,              intent(in) :: lp
        type(string) :: str_state, vol_name, vol_final, vol_final_lp
        character(len=32), parameter :: products(*) = [character(len=32) :: PPROC_SUFFIX, LP_SUFFIX, PPROC_SUFFIX//MIRR_SUFFIX, &
            &PPROC_SUFFIX//NULOCRES_SUFFIX, PPROC_NU_SUFFIX//MIRR_SUFFIX, PPROC_NU_SUFFIX]
        type(string) :: src, dst, staged
        integer :: state, i, status
        real         :: lp_snapshot
        do state = 1, params%nstates
            str_state      = int2str_pad(state,2)
            vol_name       = refine3D_state_vol_fname(state) ! reconstruction from particles stored in project
            vol_final      = string(solve3D_rec_fbody())//str_state//MRC_EXT
            if( .not. spproj%isthere_in_osout('vol',state) .or. .not. file_exists(vol_name) )then
                call remove_display_products(vol_final,.false.)
                cycle
            endif
            call simple_copy_file(vol_name, vol_final)
            call copy_support_provenance(vol_name, vol_final)
            vol_final_lp = add2fbody(vol_final, MRC_EXT, RAW_LP_SUFFIX)
            lp_snapshot = solve3D_state_fsc_lowpass(state, params%box, params%smpd, lp)
            call write_solve3D_lowpass_snapshot(vol_final, lp_snapshot, vol_final_lp, params%smpd, box=params%box)
            ! Publish the NU density last, after the cutoff and any requested mirror.
            call remove_display_products(vol_final,.true.)
            do i = 1,size(products)
                src = add2fbody(vol_name,MRC_EXT,trim(products(i)))
                dst = add2fbody(vol_final,MRC_EXT,trim(products(i)))
                if( displays .and. file_exists(src) )then
                    staged = add2fbody(dst,MRC_EXT,'_partial')
                    call simple_copy_file(src,staged,status)
                    if( status == 0 ) call simple_atomic_replace(staged,dst,status)
                    if( status /= 0 ) THROW_HARD('cannot publish final display '//dst%to_char())
                else if( file_exists(dst) )then
                    call del_file(dst)
                endif
            enddo
        enddo
        call vol_final_lp%kill
    end subroutine write_final_rec_outputs

    ! create starting noise volume(s)
    subroutine generate_random_volumes( params, box, smpd, cline )
        class(parameters), intent(inout) :: params
        integer,           intent(in)    :: box
        real,              intent(in)    :: smpd
        type(cmdline),     intent(inout) :: cline
        type(string) :: vol_name
        type(image)  :: noisevol, signal
        real         :: b
        integer      :: s
        ! The starting volume is noisy sphere whose values are scaled
        ! to suit the euclid/sigma2 alignment scheme. References are no
        ! longer multiplied by the original box on projection (the legacy
        ! division/multiplication pair is retired), so the volume itself
        ! must carry the data-quotient scale: the legacy N(0,5/box) noise
        ! times the retired projection factor (the original box size)
        ! random normal sphere + normal background, N(0, 5*box_orig/box)
        call noisevol%new([box,box,box], smpd)
        b = 5.0*real(params%box)/real(box)
        call signal%new([box,box,box], smpd)
        call signal%gauran(0.0, b)
        call signal%mask3D_soft(0.25*real(box), backgr=0.)
        do s = 1, params%nstates
            call noisevol%gauran(0., b)
            call noisevol%add(signal)
            vol_name = refine3D_startvol_fname(s)
            call cline%set('vol'//int2str(s), vol_name)
            params%vols(s) = vol_name
            call noisevol%write(vol_name)
            call remove_support_provenance(vol_name) ! a noise start carries no support
            call noisevol%gauran(0., b)
            call noisevol%add(signal)
            vol_name = refine3D_startvol_half_fname(s, 'even')
            call noisevol%write(vol_name)
            vol_name = refine3D_startvol_half_fname(s, 'even', unfil=.true.)
            call noisevol%write(vol_name)
            call noisevol%gauran(0., b)
            call noisevol%add(signal)
            vol_name = refine3D_startvol_half_fname(s, 'odd')
            call noisevol%write(vol_name)
            vol_name = refine3D_startvol_half_fname(s, 'odd', unfil=.true.)
            call noisevol%write(vol_name)
        end do
        call signal%kill
        call noisevol%kill
    end subroutine generate_random_volumes

    subroutine normalize_input_volumes( params, cline )
        class(parameters), intent(in)    :: params
        type(cmdline),     intent(inout) :: cline
        type(string) :: vol_name
        type(image)  :: vol
        real         :: smpd, msk, ave, stdev, maxv, minv, v
        integer      :: ldim(3), s, n
        do s = 1, params%nstates
            if( .not. file_exists(params%vols(s)) )then
                THROW_HARD('Input volume for state '//int2str(s)//' does not exist: '//params%vols(s)%to_char())
            endif
            call find_ldim_nptcls(params%vols(s), ldim, n)
            smpd = find_img_smpd(params%vols(s))
            msk  = 0.5 * params%mskdiam / smpd
            call vol%new(ldim, smpd)
            call vol%read(params%vols(s))
            ! normalization of inner mask region to the data-quotient
            ! reference scale (was 1/box when projection multiplied by box)
            call vol%stats('foreground', ave, stdev, maxv, minv, msk=msk)
            v = stdev*real(ldim(1))/real(params%box)
            call vol%norm_ext(ave, v)
            vol_name = refine3D_startvol_fname(s)
            call vol%write(vol_name)
            call remove_support_provenance(vol_name) ! an imported map carries no support record
            call cline%set('vol'//int2str(s), vol_name)
        enddo
        call vol%kill
        call vol_name%kill
    end subroutine normalize_input_volumes

    subroutine print_states( params, istage )
        class(parameters), intent(in) :: params
        integer,           intent(in) :: istage
        type(sp_project)     :: spproj
        integer, allocatable :: states(:)
        if( nstates_glob == 1 )return
        if( params%print_states /= 'yes' )return
        call spproj%read_segment('ptcl3D', params%projfile)
        states = nint(spproj%os_ptcl3D%get_all('state'))
        call arr2txtfile(states, string('states_stage'//int2str(istage)//'.txt'))
        deallocate(states)
        call spproj%kill
    end subroutine

end module simple_solve3D_utils
