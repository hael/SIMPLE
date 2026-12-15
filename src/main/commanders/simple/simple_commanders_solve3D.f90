!@descr: solve3D de novo map determination (ab initio 3D reconstruction coupled with initial 3D refinement) from particles or class averages
module simple_commanders_solve3D
use simple_commanders_api
use simple_solve3D_utils
use simple_final_rec,                              only: calc_final_rec, calc_final_rec_addon
use simple_external_reference_pose_initialization, only: initialize_poses_against_external_references
use simple_commanders_project_core,                only: commander_selection
use simple_commanders_reproject,                   only: commander_reproject
use simple_commanders_refine3D,                    only: commander_refine3D
use simple_commanders_rec,                         only: commander_rec3D
use simple_cluster_seed,                           only: gen_labelling
use simple_view_partition_sampling,                only: make_class_samples, report_class_sample_coverage
use simple_refine3D_fnames,                        only: refine3D_startvol_fname, refine3D_startvol_half_fname, &
    &refine3D_state_vol_fname, refine3D_state_halfvol_fname, refine3D_frozen_context_fname, refine3D_fsc_fname, &
    &refine3D_carried_context_fname, refine3D_carried_bundle_fname, refine3D_carried_membership_fname
use simple_halfmap_diagnostics,                    only: rename_support_provenance, copy_support_provenance
use simple_gui_communicator,                       only: gui_communicator
use simple_solve3D_manifest,                       only: solve3D_manifest, solve3D_stage_record, MANIFEST_FNAME, &
    &manifest_records_input, manifest_overridable_input
use simple_project_superset,                       only: project_superset, COHORT_WARN_FRAC
use simple_frozen_accum,                           only: frozen_accum, carried_bundle, write_carried_membership, &
    &read_carried_membership
use simple_eo_partition,                           only: ensure_field_halves
use simple_sigma2_state,                           only: sigma2_state_extend, sigma2_state_union_means, &
    &sigma2_state_candidate_path
use simple_sigma2_state_file,                      only: sigma2_state_header, sigma2_state_read_header, &
    &sigma2_state_init_header, sigma2_state_publish, sigma2_state_artifact_signature, SIGMA2_PROV_RESIDUAL, &
    &SIGMA2_STATE_FNAME
use simple_ptcl_layout,                            only: ptcl_layout_digest
use simple_solve3D_addon_report,                   only: solve3D_addon_report, ADDON_REPORT_FNAME
use simple_defs_solve3D,                           only: CAVGS_SIGMA2_STATE_FNAME, INI3D_STAGE_SUFFIX, STARTS_MAX, PROB_NEIGH_REFINE_STAGE
use simple_solve3D_starts,                         only: solve3D_starts
use simple_timer,                                  only: clock_count, clock_seconds_since
implicit none

public :: commander_solve3D_cavgs, commander_solve3D_cavgs_conditional_restarts
public :: commander_solve3D, commander_solve3D_addon
private
#include "simple_local_flags.inc"

type, extends(commander_base) :: commander_solve3D_cavgs
    logical, private :: initializer = .false.
  contains
    procedure :: execute => exec_solve3D_cavgs
end type commander_solve3D_cavgs

type, extends(commander_base) :: commander_solve3D_cavgs_conditional_restarts
  contains
    procedure :: execute => exec_solve3D_cavgs_conditional_restarts
end type commander_solve3D_cavgs_conditional_restarts

type, extends(commander_base) :: commander_solve3D
  contains
    procedure :: execute => exec_solve3D
end type commander_solve3D

!> solve3D_addon: a thin wrapper that validates both projects and the base
!! run's manifest before any write, turns the manifest and the add-on's own
!! inputs into a fresh command line and enters exec_solve3D through the
!! internal addon_manifest handshake, which no command line can set. The
!! replayed inputs are defaults; balance, nclust and mskdiam (how the cohort
!! is sampled and masked) yield to the add-on's own command line.
type, extends(commander_base) :: commander_solve3D_addon
  contains
    procedure :: execute => exec_solve3D_addon
end type commander_solve3D_addon

contains

    !> for de novo map determination from class averages
    subroutine exec_solve3D_cavgs( self, cline )
        use simple_estimate_ssnr, only: lpstages_fast
        class(commander_solve3D_cavgs), intent(inout) :: self
        class(cmdline),                 intent(inout) :: cline
        ! shared-mem commanders
        type(commander_refine3D)  :: xrefine3D
        type(commander_rec3D)     :: xrec3D
        type(commander_reproject) :: xreproject
        ! other
        integer, allocatable :: states(:)
        type(string)            :: stk, orig_stk, stk_even, stk_odd, ext
        type(ori)               :: o, o_even, o_odd
        type(parameters)        :: params
        type(gui_communicator)  :: gui_comm
        type(ctfparams)         :: ctfvars
        type(sp_project)        :: spproj, work_proj
        type(image)             :: img
        type(stack_io)          :: stkio_r, stkio_r2, stkio_w
        type(string)            :: final_vol, final_fsc, work_projfile
        integer                 :: icls, ncavgs, cnt, even_ind, odd_ind, istage, nstages_ini3D, s
        integer                 :: nstates_target, pop
        integer                 :: cavg_ldim(3), cavg_nimgs, final_nstates, fsc_box
        integer(timer_int_kind) :: t_stage
        real                    :: cavg_smpd
        real                    :: eo_angdist, eo_state_overlap       ! the last stage's even/odd agreement (-1: not measured)
        real                    :: eo_angdist_same, eo_angdist_median ! the angular distance over the halves in one state
        logical                 :: l_reseed, l_reseeded, l_collapsed
        if( cline%defined('part') )then
            THROW_HARD('solve3D_cavgs distributed execution is master-only; remove part from command line')
        endif
        ! the parser accepts every vocabulary key for every program
        if( cline%defined('projfile_frozen') .or. cline%defined('addon_diag') )then
            THROW_HARD('projfile_frozen and addon_diag belong to solve3D_addon, not solve3D_cavgs')
        endif
        if( cline%defined('multivol_mode') )then
            THROW_HARD('solve3D_cavgs takes no multivol_mode: nstates>1 refines independent states')
        endif
        l_state_continue_mode = .false.
        call cline%set('oritype',      'out') ! because cavgs are part of out segment
        call cline%set('bfac',            0.) ! because de novo maps should not be sharpened
        call cline%set('filt_mode',   'none') ! no fancy filtering for cavgs route
        call cline%set('automsk',       'no') ! no envelope masking for cavgs route
        if( cline%defined('cont_view') )then
            if( cline%get_carg('cont_view') /= 'no' ) THROW_HARD('solve3D_cavgs cont_view requires particle images')
        endif
        call cline%set('objfun', 'euclid') ! noise normalized Euclidean distances from the start
        if( .not. cline%defined('mkdir')            ) call cline%set('mkdir',                      'yes')
        if( .not. cline%defined('overlap')          ) call cline%set('overlap',                     0.95)
        if( .not. cline%defined('prob_athres')      ) call cline%set('prob_athres',                  10.) ! as solve3D
        if( .not. cline%defined('cenlp')            ) call cline%set('cenlp',   solve3D_cenlp_default())
        if( .not. cline%defined('imgkind')          ) call cline%set('imgkind',                   'cavg')
        if( .not. cline%defined('filt_mode')        ) call cline%set('filt_mode',                 'none')
        if( .not. cline%defined('noise_norm')       ) call cline%set('noise_norm',                  'no')
        if( .not. cline%defined('lpstart')          ) call cline%set('lpstart', solve3D_lpstart_ini3D())
        if( .not. cline%defined('lpstop')           ) call cline%set('lpstop',   solve3D_lpstop_ini3D())
        if( .not. cline%defined('gauref')           ) call cline%set('gauref',                     'yes')
        if( .not. cline%defined('exit_collapse')    ) call cline%set('exit_collapse',               'no')
        ! make master parameters
        call params%new(cline)
        if( params%niceserver .ne. "" .and. params%niceprocid > 0 ) call gui_comm%new(params)
        nstates_target = params%nstates
        nstates_glob   = nstates_target
        l_reseed       = nstates_target > 1 .and. params%reseed_states .eq. 'yes'
        call cline%set('mkdir',       'no') ! to avoid nested directory structure
        call cline%set('oritype', 'ptcl3D') ! from now on we are in the ptcl3D segment, final report is in the cls3D segment
        params%oritype = 'ptcl3D'
        ! set work projfile
        work_projfile = 'solve3D_cavgs_tmpproj.simple'
        ! set class global filtering flags for staged refine3D policy
        l_nonuniform = .false.
        ! set nstages_ini3D
        nstages_ini3D = solve3D_nstages_ini3D_max()
        if( cline%defined('nstages') )then
            nstages_ini3D = min(solve3D_nstages_ini3D_max(),params%nstages)
        endif
        nstages_refine3D = nstages_ini3D
        ! prepare class command lines
        call prep_class_command_lines(params, cline, work_projfile)
        ! set symmetry class variables
        call set_symmetry_class_vars(params)
        ! a run that stops before the axis search would hand on orientations in pgrp_start
        if( l_srch4symaxis .and. nstages_ini3D < solve3D_symsrch_stage(.true.) )then
            THROW_HARD('solve3D_cavgs needs nstages >= '//int2str(solve3D_symsrch_stage(.true.))//' when pgrp_start differs from pgrp; got '//int2str(nstages_ini3D))
        endif
        ! read project
        call spproj%read(params%projfile)
        ! set low-pass limits and downscaling info from the mask diameter
        if( cline%defined('lpstart_ini3D').or.cline%defined('lpstop_ini3D') )then
            ! overrides the size-planned resolution limits
            if( cline%defined('lpstart_ini3D').and.cline%defined('lpstop_ini3D') )then
                l_cavgs_mode = .true.
                if( allocated(lpinfo) ) deallocate(lpinfo)
                allocate(lpinfo(nstages_ini3D))
                call lpstages_fast(params%box, nstages_ini3D, params%smpd, params%lpstart_ini3D, params%lpstop_ini3D, lpinfo)
            else
                THROW_HARD('Both lpstart_ini3D & lpstop_ini3D must be inputted')
            endif
            call cline%delete('lpstart_ini3D')
            call cline%delete('lpstop_ini3D')
        else
            if( cline%defined('lpstart') .and. cline%defined('lpstop') )then
                call set_lplims_from_size(params, spproj, l_cavgs=.true., lpstart=params%lpstart, lpstop=params%lpstop)
            else if( cline%defined('lpstart') )then
                call set_lplims_from_size(params, spproj, l_cavgs=.true., lpstart=params%lpstart)
            else if( cline%defined('lpstop') )then
                call set_lplims_from_size(params, spproj, l_cavgs=.true., lpstop=params%lpstop)
            else
                call set_lplims_from_size(params, spproj, l_cavgs=.true.)
            endif
        endif
        ! whether to use classes generated from 2D or 3D
        select case(trim(params%imgkind))
            case('cavg')
                states  = nint(spproj%os_cls2D%get_all('state'))
            case('cavg3D')
                states  = nint(spproj%os_cls3D%get_all('state'))
            case DEFAULT
                THROW_HARD('Unsupported IMGKIND!')
        end select
        ! retrieve cavgs stack info
        call spproj%get_cavgs_stk(stk, ncavgs, params%smpd, imgkind=params%imgkind)
        if(.not. file_exists(stk)) THROW_HARD('cavgs stk does not exist; simple_commanders_solve3D')
        states          = nint(spproj%os_cls2D%get_all('state'))
        orig_stk        = stk
        ext             = string('.')//fname2ext(stk)
        stk_even        = add2fbody(stk, ext, '_even')
        stk_odd         = add2fbody(stk, ext, '_odd')
        if( .not. file_exists(stk_even) ) THROW_HARD('Even cavgs stk: '//stk_even%to_char()//' does not exist!')
        if( .not. file_exists(stk_odd)  ) THROW_HARD('Odd cavgs stk: '//stk_odd%to_char()//' does not exist!')
        ctfvars%ctfflag = CTFFLAG_NO
        ctfvars%smpd    = params%smpd
        if( count(states==0) .eq. ncavgs )then
            THROW_HARD('no class averages detected in project file: '//params%projfile%to_char()//'; solve3D_cavgs')
        endif
        params%nptcls = 2 * ncavgs
        call configure_cavgs_distributed_clines
        ! prepare a temporary project file
        work_proj%projinfo = spproj%projinfo
        work_proj%compenv  = spproj%compenv
        if( spproj%jobproc%get_noris() > 0 ) work_proj%jobproc = spproj%jobproc
        ! The temporary particle lineage must never inherit the input
        ! project's canonical state. Its class-average rows have a different
        ! identity and the temporary project is deleted when this workflow
        ! completes.
        call work_proj%projinfo%delete_entry('sigma2_state')
        ! name change
        call work_proj%projinfo%delete_entry('projname')
        call work_proj%projinfo%delete_entry('projfile')
        call cline%set('projfile', work_projfile)
        call cline%set('projname', get_fbody(work_projfile,'simple'))
        call work_proj%update_projinfo(cline)
        call del_file(CAVGS_SIGMA2_STATE_FNAME)
        call work_proj%set_sigma2_state_path(string(CAVGS_SIGMA2_STATE_FNAME))
        ! add stks to temporary project
        call work_proj%add_stk(stk_even, ctfvars)
        call work_proj%add_stk(stk_odd,  ctfvars)
        ! update orientations parameters
        do icls=1,ncavgs
            even_ind = icls
            odd_ind  = ncavgs + icls
            call work_proj%os_ptcl3D%get_ori(icls, o)
            call o%set('class', icls)
            call o%set('state', states(icls))
            ! even
            o_even = o
            call o_even%set('eo', 0)
            call o_even%set('stkind', work_proj%os_ptcl3D%get(even_ind,'stkind'))
            call work_proj%os_ptcl3D%set_ori(even_ind, o_even)
            ! odd
            o_odd = o
            call o_odd%set('eo', 1)
            call o_odd%set('stkind', work_proj%os_ptcl3D%get(odd_ind,'stkind'))
            call work_proj%os_ptcl3D%set_ori(odd_ind, o_odd)
        enddo
        params%nptcls = work_proj%get_nptcls()
        call configure_cavgs_distributed_clines
        call work_proj%write()
        ! Frequency marching
        call set_cline_refine3D(params, 1, 1, l_cavgs=.true.)
        call rndstart(cline_refine3D)
        l_reseeded = .false.
        l_collapsed = .false.
        do istage = 1, nstages_ini3D
            t_stage = clock_count()
            write(logfhandle,'(A)')'>>>'
            write(logfhandle,'(A,I3,A,F5.1,A)')'>>> STAGE ', istage,' WITH LP ', lpinfo(istage)%lp, ' A'
            ! Preparation of command line for probabilistic search
            call set_cline_refine3D(params, istage, 1, l_cavgs=.true.)
            ! the volumes of the states reseeded after the previous stage, from their new members
            if( l_reseeded ) call calc_rec(params, work_projfile, xrec3D, istage)
            l_reseeded = .false.
            if( cline_refine3D%get_iarg('box_crop') < params%box )then
                write(logfhandle,'(A,I3,A1,I3)')'>>> ORIGINAL/CROPPED IMAGE SIZE (pixels): ',params%box,'/',&
                    &cline_refine3D%get_iarg('box_crop')
            endif
            ! Probabilistic search
            call exec_refine3D(xrefine3D)
            call save_stage_volumes(params, istage, cline_refine3D%get_iarg('endit'), initializer=self%initializer)
            ! Symmetrization
            if( istage == solve3D_symsrch_stage(l_srch4symaxis) )then
                call symmetrize(params, istage, work_proj, work_projfile, xrec3D)
            endif
            ! update GUI
            call work_proj%read_segment('ptcl3D', work_projfile)
            call work_proj%read_segment('out',    work_projfile)
            call gen_ortho_reprojs4viz(params, work_proj)
            call gui_comm%add_metadata(work_proj, oritype='cls3D', stage=istage)
            ! States the stage left (nearly) empty take members of the largest for the next stage
            if( l_reseed .and. istage < nstages_ini3D ) call reseed_weak_states(l_reseeded)
            ! Early exit on state collapse
            if( nstates_target > 1 .and. params%exit_collapse .eq. 'yes' ) then
                write(logfhandle,'(A,A)')'>>> CHECKING FOR STATE COLLAPSE...', work_projfile%to_char()
                call work_proj%read_segment('ptcl3D', work_projfile)
                states = nint(work_proj%os_ptcl3D%get_all('state'))
                final_nstates = 0
                do s = 1, nstates_target
                    pop = count(states == s)
                    if( pop > 0 ) final_nstates = final_nstates + 1
                    write(logfhandle, '(A,I0,A,I0)') '>>> FINAL POPULATION STATE ', s, ': ', pop
                enddo
                l_collapsed = final_nstates < 2
            endif
            write(logfhandle,'(A,I0,A,F0.2)') '>>> SOLVE3D CLASS-AVERAGE STAGE ', istage, &
                &' WALL TIME (s): ', clock_seconds_since(t_stage)
            call flush(logfhandle)
            if( l_collapsed )then
                write(logfhandle,'(A)')'>>> EARLY EXIT DUE TO STATE COLLAPSE'
                exit
            endif
        end do
        ! update original cls3D segment
        call work_proj%read_segment('ptcl3D', work_projfile)
        call work_proj%read_segment('out',    work_projfile)
        call work_proj%os_ptcl3D%delete_entry('stkind')
        call work_proj%os_ptcl3D%delete_entry('eo')
        params%nptcls = ncavgs
        call spproj%os_cls3D%new(ncavgs, is_ptcl=.false.)
        do icls=1,ncavgs
            if( work_proj%os_ptcl3D%get_state(icls) == 0 )then
                call spproj%os_cls3D%set_state(icls, 0)
            else
                ! e/o orientation with best score is selected
                if( work_proj%os_ptcl3D%get(icls, 'corr') > work_proj%os_ptcl3D%get(ncavgs+icls, 'corr') )then
                    cnt = icls
                else
                    cnt = ncavgs+icls
                endif
                ! alignment parameters
                call spproj%os_cls3D%set(icls, 'corr', work_proj%os_ptcl3D%get(cnt, 'corr'))
                call spproj%os_cls3D%set(icls, 'proj', work_proj%os_ptcl3D%get(cnt, 'proj'))
                call spproj%os_cls3D%set_euler(icls, work_proj%os_ptcl3D%get_euler(cnt))
                call spproj%os_cls3D%set_shift(icls, work_proj%os_ptcl3D%get_2Dshift(cnt))
                call spproj%os_cls3D%set_state(icls, work_proj%os_ptcl3D%get_state(cnt))
            endif
        enddo
        call spproj%os_cls3D%set_all2single('stkind', 1) ! revert splitting
        ! map the orientation parameters obtained for the clusters back to the particles
        call spproj%map2ptcls
        if( nstages_ini3D == solve3D_nstages_ini3D_max() )then ! produce validation info
            call find_ldim_nptcls(orig_stk, cavg_ldim, cavg_nimgs)
            cavg_smpd = params%smpd
            if( cavg_nimgs < ncavgs ) THROW_HARD('fewer images in cavgs stack than expected; solve3D_cavgs')
            ! check even odd convergence
            eo_angdist        = -1.
            eo_state_overlap  = -1.
            eo_angdist_same   = -1.
            eo_angdist_median = -1.
            if( params%nstates > 1 ) call conv_eo_states(work_proj%os_ptcl3D)
            call conv_eo(work_proj%os_ptcl3D)
            ! calculate 3D reconstruction at original sampling
            call calc_final_rec(params, work_proj, work_projfile, cline_refine3D, xrec3D, &
                &particle_final=.false., l_postprocess=.false., lp_snapshot=lpinfo(nstages_ini3D)%lp)
            ! final raw and low-pass diagnostic 3D reconstruction outputs
            call write_final_rec_outputs(params, work_proj, lpinfo(nstages_ini3D)%lp, .false.)
            call gen_ortho_reprojs4viz(params, work_proj)
            ! add rec_final to os_out
            do s = 1,params%nstates
                if( .not.work_proj%isthere_in_osout('vol', s) )cycle
                final_vol = solve3D_rec_fbody()//int2str_pad(s,2)//MRC_EXT
                if( file_exists(final_vol) )then
                    call spproj%add_vol2os_out(final_vol, cavg_smpd, s, 'vol_cavg')
                    if( work_proj%isthere_in_osout('fsc', s) )then
                        call work_proj%get_fsc(s, final_fsc, fsc_box)
                        call spproj%add_fsc2os_out(final_fsc, s, fsc_box)
                    endif
                endif
            enddo
            ! the even/odd agreement with the volumes, for a caller that checks them (stream p07)
            do s = 1,spproj%os_out%get_noris()
                if( .not. spproj%os_out%isthere(s, 'imgkind') ) cycle
                if( spproj%os_out%get_str(s, 'imgkind') /= 'vol_cavg' ) cycle
                call spproj%os_out%set(s, 'eo_angdist',        eo_angdist)
                call spproj%os_out%set(s, 'eo_state_overlap',  eo_state_overlap)
                call spproj%os_out%set(s, 'eo_angdist_same',   eo_angdist_same)
                call spproj%os_out%set(s, 'eo_angdist_median', eo_angdist_median)
            enddo
            ! reprojections
            call spproj%os_cls3D%write(string('final_oris.txt'))
            write(logfhandle,'(A)') '>>>'
            write(logfhandle,'(A)') '>>> RE-PROJECTION OF THE FINAL VOLUME'
            write(logfhandle,'(A)') '>>>'
            do s = 1,params%nstates
                if( .not.work_proj%isthere_in_osout('vol', s) )cycle
                call cline_reproject%set('vol'//int2str(s), solve3D_rec_fbody()//int2str_pad(s,2)//RAW_LP_SUFFIX//MRC_EXT)
            enddo
            call cline_reproject%set('box',  cavg_ldim(1))
            call cline_reproject%set('smpd', cavg_smpd)
            call cline_reproject%delete('box_crop')
            call cline_reproject%delete('smpd_crop')
            call xreproject%execute(cline_reproject)
            ! write alternated stack
            call img%new([cavg_ldim(1),cavg_ldim(1),1],     cavg_smpd)
            call stkio_r%open(orig_stk,                     cavg_smpd, 'read',                                    bufsz=500)
            call stkio_r2%open(string('reprojs.mrc'),       cavg_smpd, 'read',                                    bufsz=500)
            call stkio_w%open(string('cavgs_reprojs.mrc'),  cavg_smpd, 'write', box=cavg_ldim(1), is_ft=.false., bufsz=500)
            cnt = -1
            do icls=1,ncavgs
                cnt = cnt + 2
                call stkio_r%read(icls, img)
                call img%norm
                call stkio_w%write(cnt, img)
                call stkio_r2%read(icls, img)
                call img%norm
                call stkio_w%write(cnt + 1, img)
            enddo
            call stkio_r%close
            call stkio_r2%close
            call stkio_w%close
        endif
        ! write results (this needs to be a full write as multiple segments are updated)
        call spproj%write()
        ! rank classes based on agreement to volume (after writing)
        if( nstages_ini3D == solve3D_nstages_ini3D_max() )then
            if( trim(params%rank_cavgs).eq.'yes' ) call rank_cavgs
        endif
        ! Message for conditional restarts
        final_nstates = 1
        if( nstates_target > 1 )then
            states = nint(spproj%os_cls3D%get_all('state'))
            final_nstates = 0
            do s = 1, nstates_target
                pop = count(states == s)
                if( pop > 0 ) final_nstates = final_nstates + 1
                write(logfhandle, '(A,I0,A,I0)') '>>> FINAL POPULATION STATE ', s, ': ', pop
            enddo
        endif
        call cline%set('final_nstates', final_nstates)
        ! Retire working displays after the stage representatives have been saved.
        call del_pproc_vols
        ! final update GUI
        if( nstages_ini3D == solve3D_nstages_ini3D_max() )then
            call gui_comm%add_metadata(spproj, oritype='cls3D', stage=0, selection=.true., vol_kind='vol_cavg')
        endif
        ! end gracefully
        call img%kill
        call spproj%kill
        call o%kill
        call o_even%kill
        call o_odd%kill
        call work_proj%kill
        call del_file(CAVGS_SIGMA2_STATE_FNAME)
        call del_file(work_projfile)
        call simple_rmdir(string(STKPARTSDIR))
        call gui_comm%kill()
        call simple_end('**** SIMPLE_SOLVE3D_CAVGS NORMAL STOP ****', &
            verbose_exit=trim(params%verbose_exit).eq.'yes', verbose_exit_fname=params%verbose_exit_fname)
    contains

        subroutine del_pproc_vols
            type(string), allocatable :: pproc_list(:)
            integer :: i
            call simple_list_files(VOL_FBODY//'*'//PPROC_SUFFIX//'*'//MRC_EXT, pproc_list)
            if( .not. allocated(pproc_list) ) return
            do i = 1,size(pproc_list)
                if( pproc_list(i)%has_substr('_stage') ) cycle
                call del_file(pproc_list(i))
            enddo
        end subroutine del_pproc_vols

        ! Relabels the states the stage left (nearly) empty with the worst-fitting class averages of
        ! the most populated state (reseed_state_labels) and writes the labels; @p l_moved when
        ! any moved, so the next stage starts from volumes rebuilt with them (calc_rec)
        subroutine reseed_weak_states( l_moved )
            logical, intent(out) :: l_moved
            integer, allocatable :: labels(:), labels_prev(:)
            real,    allocatable :: scores(:)
            integer :: nmoved, s
            l_moved = .false.
            call work_proj%read_segment('ptcl3D', work_projfile)
            labels      = work_proj%os_ptcl3D%get_all_asint('state')
            labels_prev = labels
            scores      = work_proj%os_ptcl3D%get_all('corr')
            call reseed_state_labels(labels, scores, ncavgs, nstates_target, nmoved)
            if( nmoved == 0 ) return
            write(logfhandle,'(A,I0,A,I0,A)') '>>> STATE RESEEDING AFTER STAGE ', istage, ': ', nmoved,&
                &' CLASS-AVERAGE HALVES RELABELLED'
            do s = 1, nstates_target
                write(logfhandle,'(A,I0,A,I0,A,I0)') '>>> POPULATION STATE ', s, ': ', count(labels_prev == s),&
                    &' -> ', count(labels == s)
            enddo
            call work_proj%os_ptcl3D%set_all('state', labels)
            call work_proj%write_segment_inside('ptcl3D', work_projfile)
            l_moved = .true.
        end subroutine reseed_weak_states

        subroutine rndstart( cline )
            class(cmdline), intent(inout) :: cline
            type(string)  :: src, dest
            type(cmdline) :: local_cline_rec
            integer       :: s
            call work_proj%os_ptcl3D%rnd_oris
            call work_proj%os_ptcl3D%zero_shifts
            if( params%nstates > 1 )then
                call gen_labelling(work_proj%os_ptcl3D, params%nstates, 'uniform')
            endif
            call work_proj%write_segment_inside('ptcl3D', work_projfile)
            local_cline_rec = cline
            ! Distributed rec3D schedules workers from PRG, so do not inherit refine3D here.
            call local_cline_rec%set('prg',   'reconstruct3D')
            call local_cline_rec%set('mkdir', 'no') ! to avoid nested dirs
            call local_cline_rec%set('objfun', 'cc')
            call xrec3D%execute(local_cline_rec)
            do s = 1,params%nstates
                src   = refine3D_state_vol_fname(s)
                dest  = refine3D_startvol_fname(s)
                call simple_rename(src, dest)
                ! updates refine3D command line with new volume
                call cline%set('vol'//int2str(s), dest)
                src   = refine3D_state_halfvol_fname(s, 'even')
                dest  = refine3D_startvol_half_fname(s, 'even', unfil=.true.)
                call simple_copy_file(src, dest)
                dest  = refine3D_startvol_half_fname(s, 'even')
                call simple_rename(src, dest)
                src   = refine3D_state_halfvol_fname(s, 'odd')
                dest  = refine3D_startvol_half_fname(s, 'odd', unfil=.true.)
                call simple_copy_file(src, dest)
                dest  = refine3D_startvol_half_fname(s, 'odd')
                call simple_rename(src, dest)
            enddo
            call local_cline_rec%kill
        end subroutine rndstart

        ! The angle between the projection directions of each class average's even and odd halves:
        ! the mean over every class (eo_angdist, the original measure), and the mean and median over
        ! the classes whose halves are in one state (eo_angdist_same, eo_angdist_median). States are
        ! refined independently, each in a frame of its own, so a pose compared across states is
        ! noise; the state agreement itself is conv_eo_states'. With one state the two means agree.
        subroutine conv_eo( os )
            class(oris), intent(in) :: os
            real, allocatable :: dists_same(:)
            type(sym) :: se
            type(ori) :: o_odd, o_even
            real      :: avg_euldist, euldist
            integer   :: icls, ncls, nsame
            logical   :: l_same
            call se%new(params%pgrp)
            allocate(dists_same(max(1, os%get_noris()/2)))
            avg_euldist = 0.
            ncls  = 0
            nsame = 0
            do icls=1,os%get_noris()/2
                call os%get_ori(icls, o_even)
                if( o_even%get_state() == 0 )cycle
                ncls    = ncls + 1
                call os%get_ori(ncavgs+icls, o_odd)
                l_same  = o_odd%get_state() == o_even%get_state()
                euldist = rad2deg(o_odd.euldist.o_even)
                if( se%get_nsym() > 1 )then
                    call o_odd%mirror2d
                    call se%rot_to_asym(o_odd)
                    euldist = min(rad2deg(o_odd.euldist.o_even), euldist)
                endif
                avg_euldist = avg_euldist + euldist
                if( l_same )then
                    nsame = nsame + 1
                    dists_same(nsame) = euldist
                endif
            enddo
            if( ncls > 0 ) avg_euldist = avg_euldist/real(ncls)
            eo_angdist = avg_euldist
            write(logfhandle,'(A)')'>>>'
            write(logfhandle,'(A,F6.1)')'>>> EVEN/ODD AVERAGE ANGULAR DISTANCE: ', avg_euldist
            if( nsame > 0 )then
                eo_angdist_same   = sum(dists_same(:nsame)) / real(nsame)
                eo_angdist_median = median_nocopy(dists_same(:nsame))
                write(logfhandle,'(A,I6,A,I6,A,F6.1,A,F6.1)')'>>> EVEN/ODD ANGULAR DISTANCE, HALVES IN ONE STATE (', nsame,&
                    &' OF ', ncls, '): MEAN ', eo_angdist_same, ', MEDIAN ', eo_angdist_median
            else
                write(logfhandle,'(A)')'>>> EVEN/ODD ANGULAR DISTANCE, HALVES IN ONE STATE: NONE'
            endif
            call o_odd%kill
            call o_even%kill
            call se%kill
        end subroutine conv_eo

        subroutine conv_eo_states( os )
            class(oris), intent(in) :: os
            real    :: score
            integer :: icls, nsame_state, se, so
            nsame_state = 0
            do icls = 1,os%get_noris()/2
                se = os%get_state(icls)
                so = os%get_state(icls+ncavgs)
                if( se == so ) nsame_state = nsame_state + 1
            enddo
            score = 100.0 * real(nsame_state) / real(ncavgs)
            eo_state_overlap = score
            write(logfhandle,'(A)')'>>>'
            write(logfhandle,'(A,F6.1,A1)')'>>> EVEN/ODD STATES OVERLAP: ', score,'%'
        end subroutine conv_eo_states

        subroutine rank_cavgs
            use simple_commanders_cavgs, only: commander_rank_cavgs
            type(commander_rank_cavgs) :: xrank_cavgs
            type(cmdline)              :: cline_rank_cavgs
            call cline_rank_cavgs%set('prg',      'rank_cavgs')
            call cline_rank_cavgs%set('projfile', params%projfile)
            call cline_rank_cavgs%set('flag',     'corr') ! rank by cavg vs. reproj agreement
            call cline_rank_cavgs%set('oritype',  'cls3D')
            call cline_rank_cavgs%set('stk',      orig_stk)
            call cline_rank_cavgs%set('outstk',   basename(add2fbody(stk, ext, '_sorted')))
            call xrank_cavgs%execute(cline_rank_cavgs)
            call cline_rank_cavgs%kill
        end subroutine rank_cavgs

        subroutine configure_cavgs_distributed_clines
            integer :: nparts_eff
            if( .not. cline%defined('nparts') ) return
            nparts_eff = min(params%nparts, max(1, params%nptcls))
            if( nparts_eff < params%nparts )then
                write(logfhandle,'(A,I0,A,I0)') '>>> REDUCING NPARTS FROM ', params%nparts, &
                    ' TO THE NUMBER OF EVEN/ODD CLASS AVERAGE ENTRIES: ', nparts_eff
            endif
            params%nparts = nparts_eff
            params%numlen = len(int2str(params%nparts))
            call cline%set('nparts', params%nparts)
            call cline%set('numlen', params%numlen)
            ! Only refinement/reconstruction are distributed in this workflow.
            call sync_distributed_child(cline_refine3D)
            call sync_distributed_child(cline_reconstruct3D)
            call strip_distributed_child(cline_symmap)
            call strip_distributed_child(cline_reproject)
        end subroutine configure_cavgs_distributed_clines

        subroutine sync_distributed_child( child_cline )
            type(cmdline), intent(inout) :: child_cline
            call child_cline%set('nparts', params%nparts)
            call child_cline%set('numlen', params%numlen)
        end subroutine sync_distributed_child

        subroutine strip_distributed_child( child_cline )
            type(cmdline), intent(inout) :: child_cline
            call child_cline%delete('nparts')
            call child_cline%delete('numlen')
        end subroutine strip_distributed_child

    end subroutine exec_solve3D_cavgs

    subroutine exec_solve3D_cavgs_conditional_restarts( self, cline )
        class(commander_solve3D_cavgs_conditional_restarts), intent(inout) :: self
        class(cmdline),                                      intent(inout) :: cline
        type(commander_solve3D_cavgs) :: xcommander_solve3D_cavgs
        type(cmdline)                 :: cline_backup
        type(string)                  :: run_dir
        integer                       :: nrestarts, irestart, final_nstates, input_nstates, nstates_collapse
        logical                       :: state_collapse, l_mkdir
        if( .not. cline%defined('nrestarts_collapse') )then
            THROW_HARD('nrestarts_collapse needs to be on the command line for solve3D_cavgs state collapse conditional restarts')
        endif
        if( cline%defined('nrestarts') )then
            THROW_HARD('nrestarts is not compatible with solve3D_cavgs state collapse conditional restarts')
        endif
        if( .not. cline%defined('nstates') )then
            THROW_HARD('nstates needs to be defined on command line for solve3D_cavgs state collapse conditional restarts')
        endif
        input_nstates  = cline%get_iarg('nstates')
        if( input_nstates == 1 )then
            THROW_HARD('nstates needs to be greater than 1 for solve3D_cavgs state collapse conditional restarts')
        endif
        if( .not.cline%defined('projfile') )then
            THROW_HARD('projfile needs to be defined on command line for solve3D_cavgs state collapse conditional restarts')
        endif
        if( cline%defined('mkdir') )then
            l_mkdir = cline%get_carg('mkdir')=='yes'
        else
            call cline%set('mkdir', 'yes')
            l_mkdir = .true.
        endif
        if( .not.l_mkdir ) THROW_HARD('MKDIR must be YES for solve3D_cavgs state collapse conditional restarts')
        cline_backup     = cline
        nrestarts        = cline%get_iarg('nrestarts_collapse')
        nstates_collapse = 0
        write(logfhandle,'(A,I0,A,I0)') '>>> INITIAL RUN WITH NSTATES=', input_nstates
        write(logfhandle,'(A)') '>>>'
        do irestart = 1, nrestarts
            cline = cline_backup
            call cline%delete('nrestarts_collapse')
            call cline%set('exit_collapse', 'yes')
            if (irestart == nrestarts ) call cline%delete('exit_collapse')
            call xcommander_solve3D_cavgs%execute(cline)
            if( l_mkdir )then
                call simple_getcwd(run_dir)
                call chdir('..')
            endif
            final_nstates = cline%get_iarg('final_nstates')
            call cline%delete('final_nstates')
            state_collapse = (final_nstates == 1)
            if( state_collapse )then
                nstates_collapse = nstates_collapse + 1
                write(logfhandle,'(A,I0)') '>>>'
                write(logfhandle,'(A,I0,A,I0)') '>>> STATE COLLAPSE DURING RUN ', irestart,&
                    &' - FINAL NSTATES=', final_nstates
                write(logfhandle,'(A)')    '>>>'
            else
                exit
            endif
        end do
        ! the run whose result stands, the last, by name (SOLVE3D_CAVGS_FINAL_DIR)
        call write_singlelineoftext(string(SOLVE3D_CAVGS_FINAL_DIR), basename(run_dir))
        ! cleanup
        call cline_backup%kill
        call simple_touch(TASK_FINISHED)
    end subroutine exec_solve3D_cavgs_conditional_restarts

    !> Validate, translate and hand over: nothing is written before both
    !! projects, their shared particle index space and the base run's manifest
    !! have been validated.
    subroutine exec_solve3D_addon( self, cline )
        use simple_ui,         only: get_prg_ptr
        use simple_ui_program, only: ui_program
        class(commander_solve3D_addon), intent(inout) :: self
        class(cmdline),                 intent(inout) :: cline
        type(ui_program), pointer     :: ui_addon => null()
        type(string),     allocatable :: keys(:)
        character(len=:), allocatable :: key
        type(commander_solve3D)    :: xsolve3D
        type(solve3D_manifest)     :: man
        type(solve3D_stage_record) :: stage
        type(sp_project)           :: spproj_cur, spproj_frz
        type(project_superset)     :: superset
        type(cmdline)              :: cline_run
        type(string)               :: projfile, projfile_frz, sigma_path
        character(len=STDLEN)      :: msg
        integer                    :: i, status
        logical                    :: found
        ! The command line is the program's UI contract: its declared inputs and
        ! the execution environment. A setting of the frozen solution comes
        ! from its manifest; refusal is by key, so an inherited value cannot be
        ! confirmed silently.
        call get_prg_ptr(string('solve3D_addon'), ui_addon)
        if( .not. associated(ui_addon) ) THROW_HARD('the solve3D_addon user interface is not registered')
        keys = cline%get_keys()
        do i = 1, size(keys)
            key = trim(keys(i)%to_char())
            select case(key)
                case('prg', 'projfile', 'mkdir')
                    cycle
            end select
            if( ui_addon%accepts(key) ) cycle
            select case(key)
                case('maxits_rec', 'maxits_ml')
                    msg = key//': solve3D_addon reconstructs at the default budgets and takes no reconstruction control'
                    THROW_HARD(trim(msg))
            end select
            if( manifest_records_input(key) )then
                THROW_HARD(key//' is set by the frozen run (recorded in its manifest); remove it from the command line')
            else
                THROW_HARD(key//' is not an input of solve3D_addon')
            endif
        enddo
        if( .not. cline%defined('projfile') )        THROW_HARD('solve3D_addon requires projfile')
        if( .not. cline%defined('projfile_frozen') ) THROW_HARD('solve3D_addon requires projfile_frozen')
        ! both project paths are normalised before any change of directory
        projfile     = simple_abspath(cline%get_carg('projfile'))
        projfile_frz = simple_abspath(cline%get_carg('projfile_frozen'))
        if( projfile%to_char() == projfile_frz%to_char() )then
            THROW_HARD('projfile and projfile_frozen are the same file (or aliases of it)')
        endif
        call spproj_frz%read(projfile_frz)
        call spproj_cur%read(projfile)
        ! the manifest is the only route into the add-on
        call man%read_registered(spproj_frz, projfile_frz, status, msg)
        if( status /= 0 ) THROW_HARD('projfile_frozen: '//trim(msg))
        call man%validate_frozen(spproj_frz, status, msg)
        if( status /= 0 ) THROW_HARD(trim(msg))
        call man%get_artifact('sigma2_state', 0, sigma_path, found)
        if( .not. found ) THROW_HARD('the frozen run recorded no committed residual sigma2 state')
        if( .not. man%matches_artifact('sigma2_state', 0, sigma_path) )then
            THROW_HARD('the frozen run''s sigma2 state is missing or changed: '//sigma_path%to_char())
        endif
        if( spproj_cur%get_box() /= man%get_box() .or. abs(spproj_cur%get_smpd() - man%get_smpd()) > 1.e-4*man%get_smpd() )then
            THROW_HARD('the current project''s native box or sampling differs from the frozen solution''s')
        endif
        ! the add-on runs one stage, the last the base run ran, and searches no axis
        if( man%get_last_stage() < solve3D_symsrch_stage(.false.) )then
            THROW_HARD('the base run stopped at stage '//int2str(man%get_last_stage())//'; solve3D_addon needs a base run that reached stage '//int2str(solve3D_symsrch_stage(.false.))//' or later')
        endif
        ! its consuming box gets a frozen set from reconstruct3D, which never
        ! upsamples: a stage box exceeding the native box (small boxes, where
        ! the crop rounds up to a larger magic box) is refused
        i     = man%get_last_stage()
        stage = man%get_stage(i)
        if( stage%box_crop > man%get_box() )then
            THROW_HARD('the base run''s last stage upsamples (stage '//int2str(i)//' box '//int2str(stage%box_crop)//' > native '//int2str(man%get_box())//'); unsupported by solve3D_addon')
        endif
        ! one particle index space, the superset relation, the membership
        call superset%new(spproj_cur, spproj_frz, man%get_nstates(), status, msg)
        if( status /= 0 ) THROW_HARD(trim(msg))
        write(logfhandle,'(A,I0,A,I0,A,I0,A,I0,A,I0)') '>>> SOLVE3D_ADDON FROZEN/COHORT/NEVER-UPDATED/RETIRED/STATES: ', &
            &superset%get_nfrozen(), '/', superset%get_ncohort(), '/', superset%get_nnever_updated(), '/', &
            &superset%get_nretired(), '/', man%get_nstates()
        if( superset%is_small_cohort() ) THROW_WARN('the cohort is below '//int2str(nint(100.*COHORT_WARN_FRAC))//'% of the frozen population')
        call superset%kill
        call spproj_cur%kill
        call spproj_frz%kill
        ! a fresh, sparse command line from the allowlisted manifest records
        call cline_run%set('prg',             'solve3D_addon')
        call cline_run%set('projfile',        projfile)
        call cline_run%set('projfile_frozen', projfile_frz)
        call cline_run%set('mkdir',           'yes')
        if( cline%defined('mkdir') ) call cline_run%set('mkdir', cline%get_carg('mkdir'))
        ! the base run's replayed inputs, stage-line shape and solution
        call man%replay(cline_run)
        call cline_run%set('center', 'no') ! a centring shift would never reach the frozen term
        ! the add-on's own inputs and the execution environment, as given; an
        ! overridable replayed key (balance, nclust, mskdiam) yields to the
        ! command line, and the override is logged against the frozen run's value
        do i = 1, size(keys)
            key = trim(keys(i)%to_char())
            select case(key)
                case('prg', 'projfile', 'projfile_frozen', 'mkdir')
                    cycle
            end select
            if( manifest_overridable_input(key) ) call log_override(key)
            call cline_run%copy_arg(cline, key)
        enddo
        call cline_run%set('addon_manifest', man%get_fname())
        call man%kill
        call xsolve3D%execute(cline_run)
        ! all done: the finished project replaces the original project file,
        ! and simple_exec's job record goes to it
        call publish_result(cline_run%get_carg('projfile'))
        call cline%set('projfile', projfile)
        call cline_run%kill
        call simple_touch(TASK_FINISHED)

    contains

        !> one overridable key given on the add-on command line: the frozen
        !! run's replayed value (or none) and the value that replaces it
        subroutine log_override( key )
            character(len=*), intent(in) :: key
            type(string)      :: base, given
            character(len=32) :: buf
            select case(key)
                case('balance')
                    base  = 'none recorded'
                    if( cline_run%defined(key) ) base = cline_run%get_carg(key)
                    given = cline%get_carg(key)
                case('nclust')
                    base  = 'none recorded'
                    if( cline_run%defined(key) ) base = int2str(cline_run%get_iarg(key))
                    given = int2str(cline%get_iarg(key))
                case('mskdiam')
                    base  = 'none recorded'
                    if( cline_run%defined(key) )then
                        write(buf,'(F0.1)') cline_run%get_rarg(key)
                        base = trim(buf)
                    endif
                    write(buf,'(F0.1)') cline%get_rarg(key)
                    given = trim(buf)
                case DEFAULT
                    return
            end select
            write(logfhandle,'(A,A,A,A,A,A)') '>>> SOLVE3D_ADDON OVERRIDES ', key, ': frozen run ', &
                &base%to_char(), ' -> ', given%to_char()
            call base%kill
            call given%kill
        end subroutine log_override

        !> The finished working project (frozen rows restored, the cohort
        !! refined) replaces the original project file: written beside it under
        !! a temporary name, then renamed over it, so a failed run never touches
        !! the original. The run manifest is registered by absolute path, since
        !! a bare name resolves against the project file's own directory. Under
        !! mkdir=no the working project is the original, already in place.
        subroutine publish_result( working )
            class(string), intent(in) :: working
            type(solve3D_manifest) :: man_run
            type(sp_project)       :: spproj_out
            type(string)           :: working_abs, tmpname, manifest_abs
            character(len=STDLEN)  :: msg_here
            integer                :: status_here
            working_abs = simple_abspath(working)
            if( working_abs%to_char() == projfile%to_char() ) return
            call spproj_out%read(working_abs)
            call man_run%read_registered(spproj_out, working_abs, status_here, msg_here)
            if( status_here == 0 )then
                manifest_abs = man_run%get_fname()
                call man_run%register(spproj_out, manifest_abs%to_char())
            else
                THROW_WARN('solve3D_addon: the published project registers no run manifest: '//trim(msg_here))
            endif
            call spproj_out%projinfo%set(1, 'projfile', projfile%to_char())
            tmpname = stemname(projfile)//'/solve3D_addon_publish_'//basename(projfile)
            call spproj_out%write(tmpname)
            call simple_rename(tmpname, projfile, overwrite=.true.)
            write(logfhandle,'(A,A)') '>>> SOLVE3D_ADDON: PUBLISHED THE FINISHED PROJECT TO ', projfile%to_char()
            call man_run%kill
            call spproj_out%kill
            call working_abs%kill
            call tmpname%kill
            call manifest_abs%kill
        end subroutine publish_result

    end subroutine exec_solve3D_addon

    !> for generation of an initial 3d model from particles
    subroutine exec_solve3D( self, cline )
        use simple_resource_plan, only: check_plan_keys
        use simple_qsys_funs,     only: qsys_local_base
        class(commander_solve3D), intent(inout) :: self
        class(cmdline),           intent(inout) :: cline
        ! commanders
        type(commander_refine3D) :: xrefine3D
        type(commander_rec3D)    :: xrec3D
        ! other
        integer,            allocatable :: pinds(:)
        type(class_sample), allocatable :: clssmp(:)
        type(string),       allocatable :: external_refs(:), external_checkpoint(:)
        type(parameters)       :: params
        type(sp_project)       :: spproj
        type(gui_communicator) :: gui_comm
        real                   :: lprange(2)
        integer                :: state, istage, start_stage, nptcls2update, noris, nstates_on_cline
        integer                :: nstates_in_project, last_stage, pose_init_iter
        logical                :: l_cavg_ini_ext, l_vol_ini_ext, l_user_nstages, l_user_lpstop, l_run_final_rec
        logical                :: l_state_continue
        logical                :: l_cont_view_default !< cont_view was not given: the run takes the default
        logical                :: l_view_stage        !< the run has a state or geom neighborhood stage
        logical                :: l_force_full_sampling
        logical                :: l_sticky_prev       !< the previous stage refined a sticky subset (release_sticky_subset)
        logical                :: l_starts            !< stage 1 runs from several random starts (nstarts > 1)
        logical                :: l_no2D              !< the project carries no usable 2D solution (no classes, class averages or class FRCs): balance=none only
        logical                :: l_virgin2D          !< ptcl2D never searched: no 2D shifts to transfer
        type(string)           :: frcs_probe
        integer                :: nthr_view
        integer                :: automsk_last_stage
        type(string)           :: automsk_req
        character(len=5)       :: smpl_units
        real                   :: sampled_active_frac
        ! run manifest: the command line as given and the emitted stage ladder
        real, allocatable :: emitted_lp(:), emitted_lpstop(:)
        type(cmdline)     :: cline_entry
        character(len=64) :: run_id
        ! solve3D_addon route, selected only by the internal addon_manifest
        ! handshake that commander_solve3D_addon sets (outside the argument
        ! vocabulary, so no command line can select it)
        integer,          allocatable :: members_frz(:)                 !< its membership: state per frozen-project row, 0 outside
        character(len=*), parameter   :: ADDON_DIAG_DIR  = 'addon_diag' !< addon_diag=yes: the cohort-only map
        character(len=*), parameter   :: FROZEN_COPY_DIR = 'frozen'     !< the frozen project's copy
        real(dp),         allocatable :: stage_seconds(:)
        type(solve3D_manifest)  :: man_addon
        type(project_superset)  :: superset
        type(sp_project)        :: spproj_frz
        type(solve3D_addon_ctx) :: addon_ctx
        type(string)            :: frozen_copy, frozen_ctx_fname, frozen_sigma_copy
        type(string)            :: carry_ctx_fname, carry_bundle_fname, carry_members_fname, frozen_bundle_dir
        type(carried_bundle)    :: bundle_frz !< the frozen run's carried bundle (carried route)
        logical                 :: l_addon, l_cohort_chain_seeded, l_carried
        integer(timer_int_kind) :: t_tot, t_phase, t_stage
        real(timer_int_kind)    :: rt_setup, rt_start, rt_register, rt_final, rt_epilogue, rt_tot
        call check_plan_keys(cline)
        if( L_BENCH_GLOB )then
            rt_setup    = 0.
            rt_start    = 0.
            rt_register = 0.
            rt_final    = 0.
            rt_epilogue = 0.
            rt_tot      = 0.
            t_tot       = tic()
            t_phase     = t_tot
        endif
        if( cline%defined('cont_view') )then
            if( cline%get_carg('cont_view') /= 'no' )then
                if( cline%defined('objfun') )then
                    if( cline%get_carg('objfun') /= 'euclid' ) THROW_HARD('solve3D cont_view requires objfun=euclid')
                endif
                if( cline%defined('refine') )then
                    if( cline%get_carg('refine') /= 'prob_neigh' ) THROW_HARD('solve3D cont_view requires neighborhood stages')
                    if( cline%defined('prob_neigh_mode') )then
                        if( cline%get_carg('prob_neigh_mode') /= 'state' .and. cline%get_carg('prob_neigh_mode') /= 'geom' ) &
                            &THROW_HARD('solve3D cont_view requires a state or geom neighborhood')
                    endif
                endif
            endif
        endif
        ! the continuous view solve is the search of the particle neighborhood stages
        l_cont_view_default = .not. cline%defined('cont_view')
        if( .not. cline%defined('cont_view') ) call cline%set('cont_view', 'lm')
        cline_entry = cline
        l_addon = cline%defined('addon_manifest')
        l_cohort_chain_seeded = .false.
        if( l_addon )then
            run_id = new_run_id('solve3D_addon')
        else
            run_id = new_run_id('solve3D')
            if( cline%defined('projfile_frozen') .or. cline%defined('addon_diag') )then
                THROW_HARD('projfile_frozen and addon_diag belong to solve3D_addon, not solve3D')
            endif
        endif
        if( cline%defined('multivol_mode') )then
            THROW_HARD('solve3D takes no multivol_mode: nstates>1 refines independent states')
        endif
        nstates_on_cline = 1
        if( cline%defined('nstates') ) nstates_on_cline = cline%get_iarg('nstates')
        l_state_continue = cline%defined('state')
        l_force_full_sampling = .false.
        sampled_active_frac   = 0.
        l_state_continue_mode = .false.
        call cline%set('objfun',    'euclid') ! use noise normalized Euclidean distances from the start
        call cline%set('bfac',            0.) ! because de novo maps should not be sharpened
        if( .not. cline%defined('mkdir')       ) call cline%set('mkdir',                    'yes')
        if( .not. cline%defined('overlap')     ) call cline%set('overlap',                   0.95)
        if( .not. cline%defined('prob_athres') ) call cline%set('prob_athres',                10.)
        if( .not. cline%defined('center')      ) call cline%set('center',                    'no')
        if( .not. cline%defined('cenlp')       ) call cline%set('cenlp', solve3D_cenlp_default())
        call cline%set('oritype', 'ptcl3D')
        if( .not. cline%defined('pgrp')        ) call cline%set('pgrp',                      'c1')
        if( .not. cline%defined('pgrp_start')  ) call cline%set('pgrp_start',                'c1')
        if( .not. cline%defined('filt_mode')   ) call cline%set('filt_mode',         'nonuniform')
        if( .not. cline%defined('gauref')      ) call cline%set('gauref',                   'yes')
        if( .not. cline%defined('sigma2_anneal')) call cline%set('sigma2_anneal',           'yes')
        ! balance defaults once the project is read (set_balance_default):
        ! class with a 2D solution (input volumes bring random classes), none without one
        if( .not. cline%defined('envmsklp')    ) call cline%set('envmsklp',      ENVMSKLP_DEFAULT)
        if( cline%defined('nsample_start') .or. cline%defined('nsample_stop') )then
            THROW_HARD('solve3D does not take nsample_start/nsample_stop; set nsample instead')
        endif
        if( l_state_continue )then
            if( nstates_on_cline > 1 ) THROW_HARD('solve3D state continuation refines one state; remove nstates')
            call cline%set('filt_mode',     'nonuniform')
        endif
        l_user_nstages = cline%defined('nstages')
        l_user_lpstop  = cline%defined('lpstop')
        if( nstates_on_cline > 1 .and. .not. l_addon )then
            ! Independent multi-state starts end before the first prob_neigh stage by default.
            if( .not. l_user_nstages ) call cline%set('nstages', solve3D_independent_nstages_default())
            if( .not. l_user_lpstop  ) call cline%set('lpstop',  solve3D_independent_lpstop_default())
        endif
        ! the default yields to a run without a state or geom neighborhood stage; the add-on follows its manifest
        if( l_cont_view_default )then
            l_view_stage = .not. l_addon
            if( cline%defined('nstages') )then
                if( cline%get_iarg('nstages') < PROB_NEIGH_REFINE_STAGE ) l_view_stage = .false.
            endif
            if( cline%defined('refine') )then
                if( cline%get_carg('refine') /= 'prob_neigh' ) l_view_stage = .false.
            endif
            if( cline%defined('prob_neigh_mode') )then
                if( cline%get_carg('prob_neigh_mode') /= 'state' .and. cline%get_carg('prob_neigh_mode') /= 'geom' ) &
                    &l_view_stage = .false.
            endif
            if( .not. l_view_stage )then
                call cline%set('cont_view', 'no')
                call cline_entry%set('cont_view', 'no') ! the manifest records what the run did
            endif
        endif
        if( cline%defined('nstages') )then
            if( cline%get_carg('cont_view') /= 'no' .and. cline%get_iarg('nstages') < PROB_NEIGH_REFINE_STAGE ) &
                &THROW_HARD('solve3D cont_view needs a particle neighborhood stage: set nstages >= '//int2str(PROB_NEIGH_REFINE_STAGE))
        endif
        ! spherical support, except a requested automsk=density or nu from solve3D_automsk_stage()
        if( cline%defined('automsk') )then
            automsk_req = cline%get_carg('automsk')
            select case(automsk_req%to_char())
                case('no')
                case('density','nu')
                    automsk_last_stage = solve3D_nstages()
                    if( cline%defined('nstages') ) automsk_last_stage = min(automsk_last_stage, cline%get_iarg('nstages'))
                    if( automsk_last_stage < solve3D_automsk_stage() )then
                        THROW_WARN('automsk='//automsk_req%to_char()//' acts from stage '//int2str(solve3D_automsk_stage())//'; this run ends at stage '//int2str(automsk_last_stage)//', so automsk=no')
                        call cline%set('automsk', 'no')
                        call cline_entry%set('automsk', 'no') ! the manifest records what the run did
                    endif
                case DEFAULT
                    THROW_HARD('solve3D takes automsk=no, density or nu')
            end select
            call automsk_req%kill
        endif
        if( cline%defined('gold_std_stage') )then
            if( cline%get_iarg('gold_std_stage') > 0 .and. nstates_on_cline /= 1 ) &
                &THROW_HARD('gold_std_stage requires nstates=1')
        endif
        if( cline%defined('nstarts') )then
            if( cline%get_iarg('nstarts') < 1 .or. cline%get_iarg('nstarts') > STARTS_MAX ) &
                &THROW_HARD('solve3D takes nstarts from 1 to '//int2str(STARTS_MAX))
        endif
        ! make master parameters
        call params%new(cline)
        call gui_comm%new(params)
        if( l_addon ) call addon_parse
        l_state_continue_mode = l_state_continue
        if( params%nstates > 1 .and. .not. l_addon )then
            if( .not. l_user_nstages ) write(logfhandle,'(A,I0)') &
                &'>>> SOLVE3D INDEPENDENT MULTI-STATE DEFAULT NSTAGES: ', params%nstages
            if( .not. l_user_lpstop ) write(logfhandle,'(A,F4.1,A)') &
                &'>>> SOLVE3D INDEPENDENT MULTI-STATE DEFAULT LPSTOP: ', params%lpstop, ' A'
        endif
        select case(trim(params%filt_mode))
            case('uniform','fsc')
                THROW_HARD('solve3D does not support automatic low-pass filt_mode=uniform|fsc; &
                    &use none|nonuniform')
        end select
        call cline%set('mkdir', 'no')
        call cline%delete('algorithm')
        ! optional early stop stage, matching the solve3D_cavgs nstages policy
        last_stage = solve3D_nstages()
        if( cline%defined('nstages') )then
            if( params%nstages < 1 ) THROW_HARD('nstages must be >= 1 for solve3D')
            last_stage = min(solve3D_nstages(), params%nstages)
        endif
        ! Multiple states
        nstates_glob = params%nstates
        ! read project
        call spproj%read(params%projfile)
        ! A fresh solve3D never continues another run's sigma2 estimate: a
        ! canonical registration inherited with the project is dropped so the
        ! first euclid stage seeds in this run's own directory
        if( spproj%projinfo%get_noris() == 1 )then
            if( spproj%projinfo%isthere(1, 'sigma2_state') )then
                call spproj%projinfo%delete_entry('sigma2_state')
                call spproj%write_segment_inside('projinfo', params%projfile)
                write(logfhandle,'(A)') '>>> SOLVE3D: dropped an inherited canonical sigma2 registration; sigmas are seeded here'
            endif
        endif
        ! a project without a usable 2D solution runs under balance=none only:
        ! the selection is still the ptcl2D state flags (set at import), but no
        ! class exists to balance over; its ladder comes from lpstart/lpstop.
        ! ptcl2D rows that carry labels or shifts do not make a 2D solution on
        ! their own: it needs the classes (cls2D) and their FRCs as well
        l_virgin2D = spproj%is_virgin_field('ptcl2D')
        call spproj%get_frcs(frcs_probe, 'frc2D', fail=.false.)
        l_no2D = l_virgin2D .or. spproj%os_cls2D%get_noris() < 1 .or. frcs_probe%to_char() == NIL
        call frcs_probe%kill
        call set_balance_default
        if( l_no2D )then
            select case(trim(params%balance))
                case('none')
                case DEFAULT
                    THROW_HARD('balance='//trim(params%balance)//' needs a 2D solution (classes in ptcl2D); the project has none: run with balance=none')
            end select
            if( trim(params%cavg_ini).eq.'yes' .or. trim(params%cavg_ini_ext).eq.'yes' )then
                THROW_HARD('cavg_ini/cavg_ini_ext need class averages; the project has no 2D solution')
            endif
            write(logfhandle,'(A)') '>>> SOLVE3D: NO USABLE 2D SOLUTION IN THE PROJECT (CLASSES OR CLASS FRCS MISSING); balance=none, ladder from lpstart/lpstop'
        endif
        ! add-on prologue: frozen copy, physical identity, frozen-row mask; the
        ! mask precedes every count below, so the established sampling
        ! initialisation sees the cohort alone
        if( l_addon ) call addon_prologue
        ! provide initialization of 3D alignment using class averages?
        start_stage = 1
        l_ini3D     = .false.
        l_cavg_ini  = .false.
        ! solve3D_addon runs one stage, the last the base run ran (recorded in
        ! its manifest), after a registration pass; trusted frozen references,
        ! no symmetry search (pgrp_start = pgrp) and no CC pose initialisation
        if( l_addon ) start_stage = man_addon%get_last_stage()
        if( l_state_continue )then
            if( trim(params%cavg_ini).eq.'yes' .or. trim(params%cavg_ini_ext).eq.'yes' )then
                THROW_HARD('solve3D state continuation cannot be combined with cavg_ini/cavg_ini_ext')
            endif
            if( cline%defined('vol1') )then
                THROW_HARD('solve3D state continuation uses the selected project state; remove vol1')
            endif
            call prepare_state_continue_project
            call cline%set('pgrp_start', params%pgrp)
            params%pgrp_start = params%pgrp
            start_stage = solve3D_independent_nstages_default()
            l_ini3D     = .true.
            write(logfhandle,'(A,I0,A)') &
                &'>>> SOLVE3D STATE CONTINUATION STARTING FROM STAGE ', start_stage, ' WITH NONUNIFORM FILTERING'
        endif
        if( trim(params%cavg_ini).eq.'yes' )then
            if( last_stage < solve3D_nstages_ini3D() ) THROW_HARD('nstages must be >= first executable solve3D stage')
            ! execution
            call ini3D_from_cavgs(cline)
            ! re-read the project file to update info in spproj
            call spproj%read(params%projfile)
            start_stage = solve3D_nstages_ini3D() ! the particles re-run the class averages' last stage
            l_ini3D     = .true.
            l_cavg_ini  = .true.
            ! symmetry dealt with by ini3D
        endif
        ! initialization on class averages done outside this workflow (externally)?
        l_cavg_ini_ext = trim(params%cavg_ini_ext).eq.'yes'
        if( l_cavg_ini_ext )then
            if( last_stage < solve3D_symsrch_stage(.false.) + 1 ) THROW_HARD('nstages must be >= first executable solve3D stage')
            ! check that ptcl3D field is not virgin
            if( spproj%is_virgin_field('ptcl3D') )then
                THROW_HARD('Prior 3D alignment required for solve3D when cavg_ini_ext is set to yes')
            endif
            call validate_cavg_ini_ext_states
            ! symmetry axis search is skipped: input orientations are assumed already symmetrized
            call cline%set('pgrp_start', params%pgrp)
            params%pgrp_start = params%pgrp
            start_stage = solve3D_symsrch_stage(.false.) + 1 ! start after the stages of a run without an axis search
            l_ini3D     = .true.
        endif
        ! initialization of input volumes originating from outside the workflow
        l_vol_ini_ext = cline%defined('vol1')
        if( l_vol_ini_ext )then
            ! sanity checks, it is also assumed no 2D clustering info has been performed
            ! resolution limits have to be defined
            ! making sure all volumes are present
            do state = 2, params%nstates
                if( .not. cline%defined('vol'//int2str(state)) )then
                    THROW_HARD('vol'//int2str(state)//' must be defined for state s='//int2str(state))
                endif
            enddo
            if( l_ini3D ) THROW_HARD('Cannot have both class initialization and an input volume')
            if( trim(params%balance).eq.'cavg' ) THROW_HARD('Volume input does not support balance=cavg (random classes, no class averages)')
            ! input volumes are assumed aligned to the target symmetry axis
            call cline%set('pgrp_start', params%pgrp)
            params%pgrp_start = params%pgrp
            start_stage = solve3D_vol_supplied_stage()
            ! CC pose initialization below owns the external-reference route.
            ! setting up random classes for class-balanced particle sampling
            if( trim(params%balance) /= 'none' )then
                call spproj%os_ptcl2D%rnd_cls(100)
                call spproj%write_segment_inside('ptcl2D', params%projfile)
                call spproj%os_cls2D%new(100, is_ptcl=.false.)
                call spproj%os_cls2D%set_all2single('state', 1)
            endif
        endif
        ! set class global filtering flags for staged refine3D policy
        l_nonuniform = params%l_nonuniform
        nstages_refine3D = last_stage
        if( nstages_refine3D < start_stage )then
            THROW_HARD('nstages must be >= first executable solve3D stage')
        endif
        ! set symmetry class variables
        call set_symmetry_class_vars(params)
        l_run_final_rec = nstages_refine3D == solve3D_nstages() .or. params%nstates > 1
        ! a single-state schedule stopped explicitly at the symmetry-search stage
        ! or later is a solution in its own right (its last stage fills in the
        ! particles no earlier stage updated): it gets the final reconstruction
        ! and its run manifest, so it can be the frozen input of solve3D_addon
        if( cline%defined('nstages') .and. nstages_refine3D >= solve3D_symsrch_stage(l_srch4symaxis) ) l_run_final_rec = .true.
        ! prepare class command lines
        call prep_class_command_lines(params, cline, params%projfile)
        ! a planned layout: the stages plan themselves, the other children take one layout planned here
        if( params%nparts == 0 ) call resolve_planned_children(params)
        ! fall over if there are no particles
        if( spproj%os_ptcl3D%get_noris() < 1 ) THROW_HARD('Particles could not be found in the project')
        ! take care of class-biased particle sampling; without a 2D solution
        ! (balance=none) the selection is the ptcl2D state flags and no class
        ! units are formed: the initial draw and every stage sample the global
        ! lowest update-count tiers
        if( l_no2D .and. trim(params%balance) /= 'none' )then
            THROW_HARD('Prior 2D clustering required for solve3D with balance='//trim(params%balance))
        else
            update_frac = 1.0
            nptcls_eff  = spproj%count_state_gt_zero()
            if( nptcls_eff < 1 ) THROW_HARD('No active particles selected in ptcl2D for solve3D')
            if( .not. cline%defined('nsample') ) params%nsample = solve3D_nsample_default()
            if( params%nsample < 1 ) THROW_HARD('nsample must be >= 1 for solve3D sampled update')
            sampled_active_frac   = real(params%nsample) / real(nptcls_eff)
            l_force_full_sampling = sampled_active_frac > solve3D_full_sample_switch_frac()
            if( l_force_full_sampling )then
                update_frac = 1.0
                write(logfhandle,'(A,F8.4,A,F8.4,A)') &
                    &'>>> SOLVE3D NSAMPLE/ACTIVE FRACTION ', sampled_active_frac, ' > ', &
                    &solve3D_full_sample_switch_frac(), ' -> FORCING FULL ACTIVE SAMPLING (NO FRACTIONAL OR TRAILING UPDATE)'
            else
                update_frac = real(params%nsample * params%nstates) / real(nptcls_eff)
                update_frac = min(solve3D_update_frac_max(), update_frac) ! keep fractional update on below the switch threshold
                if( .not. l_no2D )then
                    ! the sampling units on disk: the run's under balance=class|cavg, class units under none,
                    ! which the initial sample draws from
                    smpl_units = 'class'
                    if( trim(params%balance) == 'cavg' ) smpl_units = 'cavg'
                    ! workers are idle before the first stage: nparts*nthr threads on local execution
                    nthr_view = params%nthr
                    if( qsys_local_base(params%qsys_name) .and. cline%defined('nparts') )then
                        nthr_view = max(1, params%nparts) * params%nthr
                        !$ nthr_view = min(omp_get_num_procs(), nthr_view)
                        nthr_view = max(params%nthr, nthr_view)
                    endif
                    call make_class_samples(params, spproj, smpl_units, nthr_view, .false., clssmp)
                    call write_class_samples(clssmp, string(CLASS_SAMPLING_FILE))
                    ! the coverage of the free draws: the sticky stages refine one subset
                    if( trim(params%balance) /= 'none' ) call report_class_sample_coverage(clssmp, params%balance, &
                        &nint(update_frac * real(nptcls_eff)), &
                        &solve3D_remaining_niters(solve3D_first_free_stage(params, start_stage, l_addon), nstages_refine3D), &
                        &'iteration')
                endif
            endif
            if( spproj%os_ptcl3D%has_been_sampled() )then
                ! the ptcl3D field should be clean of sampling at this stage
                call spproj%os_ptcl3D%clean_entry('sampled')
                ! call spproj%os_ptcl3D%clean_entry('sampled', 'updatecnt')
                call spproj%write_segment_inside('ptcl3D', params%projfile)
            endif
        endif
        ! set low-pass limits and downscaling info from the mask diameter
        if( l_addon )then
            ! the base run's ladder at the limits it emitted; never planned again
            call set_lplims_from_manifest(man_addon)
        else if( l_vol_ini_ext .or. l_no2D )then
            ! limits based on dimensions or input
            call mskdiam2lplimits( params%mskdiam, lprange(1), lprange(2), params%cenlp )
            if( .not.cline%defined('lpstart') ) params%lpstart = lprange(1)
            if( .not.cline%defined('lpstop')  )then
                params%lpstop = lprange(2)
                lprange       = solve3D_lpstop_bounds()
                params%lpstop = min(params%lpstop, lprange(1))
            endif
            if( solve3D_uses_delayed_input_lp(l_vol_ini_ext, params%nstates) )then
                call set_lplims_from_input(params, spproj, params%lpstart, params%lpstop, first_stage=start_stage)
            else
                call set_lplims_from_input(params, spproj, params%lpstart, params%lpstop)
            endif
        else
            ! the size ladder; force_lp_range=yes takes lpstart and lpstop as given (solve3D_nano, scripts)
            if( cline%defined('lpstart') .and. cline%defined('lpstop') )then
                call set_lplims_from_size(params, spproj, l_cavgs=.false., lpstart=params%lpstart, lpstop=params%lpstop)
            else if( cline%defined('lpstart') )then
                call set_lplims_from_size(params, spproj, l_cavgs=.false., lpstart=params%lpstart)
            else if( cline%defined('lpstop') )then
                call set_lplims_from_size(params, spproj, l_cavgs=.false., lpstop=params%lpstop)
            else
                call set_lplims_from_size(params, spproj, l_cavgs=.false.)
            endif
        endif
        if( l_user_lpstop ) write(logfhandle,'(A,F8.3,A)') &
            &'>>> SOLVE3D COMMAND-LINE LPSTOP CEILING: ', params%lpstop, ' A'
        ! the limits the controller actually emitted, per stage the loop runs
        ! (0 = not on the stage line); -1 marks a stage the run never ran
        allocate(emitted_lp(size(lpinfo)), emitted_lpstop(size(lpinfo)))
        emitted_lp     = -1.
        emitted_lpstop = -1.
        ! starting volume logics
        if( L_BENCH_GLOB )then
            rt_setup = toc(t_phase)
            t_phase  = tic()
        endif
        if( l_addon )then
            ! random cohort poses and labels, the per-box frozen sets and the
            ! native frozen references as the stage-3 vol1..volN
            call addon_starting_state
        else if( .not. l_ini3D )then
            call reset_ptcl3D_from_ptcl2D_selection
            ! randomize projection directions
            select case(trim(params%oritype))
                case('ptcl3D')
                    call spproj%os_ptcl3D%rnd_oris
                case DEFAULT
                    THROW_HARD('Unsupported ORITYPE; exec_solve3D')
            end select
            ! randomize states
            if( params%nstates > 1 .and. .not.l_cavg_ini_ext )then
                call gen_labelling(spproj%os_ptcl3D, params%nstates, 'uniform')
            endif
            call spproj%write_segment_inside(params%oritype, params%projfile)
            if( l_vol_ini_ext )then
                ! user provided input volumes
                call normalize_input_volumes(params, cline_refine3D)
                call set_cline_refine3D(params, start_stage, start_stage, l_cavgs=.false.)
                pose_init_iter = max(1, cline_refine3D%get_iarg('startit') - 1)
                allocate(external_refs(params%nstates), external_checkpoint(params%nstates))
                external_refs = params%vols(1:params%nstates)
                write(logfhandle,'(A)') &
                    &'>>> SOLVE3D EXTERNAL REFERENCES ARE UNTRUSTED UNTIL CC POSE INITIALIZATION COMPLETES'
                call initialize_poses_against_external_references(params, cline_refine3D, xrefine3D, xrec3D, &
                    &nptcls_eff, external_refs, external_checkpoint, pose_init_iter)
                params%vols(1:params%nstates) = external_checkpoint
                do state = 1,params%nstates
                    call cline_refine3D%set('vol'//int2str(state), params%vols(state))
                enddo
                call cline_refine3D%set('endit', pose_init_iter)
                deallocate(external_refs, external_checkpoint)
            else
                ! create noise starting volume(s)
                call generate_random_volumes(params, solve3D_stage_box_crop(params, 1), &
                    &solve3D_stage_smpd_crop(params, 1), cline_refine3D)
            endif
        else
            ! check that ptcl3D field is not virgin
            if( spproj%is_virgin_field('ptcl3D') )then
                THROW_HARD('Prior 3D alignment is lacking for starting volume generation')
            endif
            ! randomize states
            if( params%nstates > 1 .and. .not.l_cavg_ini_ext )then
                call gen_labelling(spproj%os_ptcl3D, params%nstates, 'uniform')
            endif
            ! the initial class-balanced sample of the starting volumes
            noris = spproj%os_ptcl3D%get_noris()
            if( l_force_full_sampling )then
                call spproj%os_ptcl3D%sample4update_all([1,noris], nptcls2update, pinds, .true.)
            else if( l_no2D )then
                ! no class units: the global lowest update-count tiers, as the stages sample under balance=none
                call spproj%os_ptcl3D%sample4update_cnt([1,noris], update_frac, nptcls2update, pinds, .true.)
            else
                call spproj%os_ptcl3D%sample4update_class(clssmp, [1,noris], update_frac, nptcls2update, pinds, .true.)
            endif
            call spproj%os_ptcl3D%set_updatecnt(1, pinds) ! set all sampled updatecnts to 1 & the rest to zero
            deallocate(pinds) ! these are not needed
            if( allocated(clssmp) ) call deallocate_class_samples(clssmp) ! done with this one
            ! write updated project file
            call spproj%write_segment_inside(params%oritype, params%projfile)
            ! create starting volume(s)
            ! This reconstruction feeds start_stage but runs before the stage
            ! loop. Emit the same controller policy here so a requested PCG
            ! backend never executes with the unprocessed outer command line.
            call set_cline_refine3D(params, start_stage, start_stage, l_cavgs=.false.)
            call calc_rec(params, params%projfile, xrec3D, start_stage)
        endif
        if( L_BENCH_GLOB ) rt_start = toc(t_phase)
        if( cline%defined('nstages') )then
            write(logfhandle,'(A,I0,A,I0)')'>>> SOLVE3D STAGE RANGE: ', start_stage, ' -> ', nstages_refine3D
            if( nstages_refine3D < solve3D_nstages() )then
                if( l_run_final_rec )then
                    write(logfhandle,'(A)')'>>> SOLVE3D EARLY STAGE STOP: FINAL ALL-PARTICLE RECONSTRUCTION ENABLED'
                else
                    write(logfhandle,'(A)')'>>> SOLVE3D EARLY STAGE STOP: SKIPPING FINAL ALL-PARTICLE RECONSTRUCTION'
                endif
            endif
        endif
        ! stage 1 from several random starts: a single-state run from noise only
        l_starts = params%nstarts > 1
        if( l_starts )then
            if( params%nstates /= 1 .or. start_stage /= 1 .or. l_ini3D .or. l_vol_ini_ext .or. l_addon ) &
                &THROW_HARD('nstarts > 1 needs a single-state solve3D run from a noise start')
        endif
        ! Frequency marching
        call print_states(params, 0)
        l_sticky_prev = .false.
        allocate(stage_seconds(start_stage:nstages_refine3D))
        do istage = start_stage, nstages_refine3D
            ! solve3D_addon: the cohort's random poses are registered against
            ! the frozen references before the stage proper
            if( l_addon .and. istage == start_stage )then
                if( L_BENCH_GLOB ) t_phase = tic()
                call addon_register_pass(istage)
                if( L_BENCH_GLOB ) rt_register = toc(t_phase)
            endif
            t_stage = clock_count()
            ! Preparation of command line for refinement
            if( l_addon )then
                call set_cline_refine3D(params, istage, start_stage, l_cavgs=.false., addon=addon_ctx)
            else
                call set_cline_refine3D(params, istage, start_stage, l_cavgs=.false.)
            endif
            call record_emitted_limits(istage)
            if( l_addon ) call addon_stage_boundary(istage)
            write(logfhandle,'(A)')'>>>'
            if( cline_refine3D%defined('lp') )then
                if( l_refine3D_lp_override )then
                    write(logfhandle,'(A,I3,A,F5.1,A)')'>>> STAGE ', istage,' WITH LP ', &
                        &cline_refine3D%get_rarg('lp'), ' A (command line)'
                else if( abs(cline_refine3D%get_rarg('lp') - lpinfo(istage)%lp) > 1.e-3 )then
                    write(logfhandle,'(A,I3,A,F5.1,A,F5.1,A)')'>>> STAGE ', istage,' WITH LP ', &
                        &cline_refine3D%get_rarg('lp'), ' A (planned ', lpinfo(istage)%lp, ' A, set by FSC=0.5)'
                else
                    write(logfhandle,'(A,I3,A,F5.1,A)')'>>> STAGE ', istage,' WITH LP ', cline_refine3D%get_rarg('lp'), ' A'
                endif
            else
                write(logfhandle,'(A,I3,A)')'>>> STAGE ', istage,' WITH HALF-SPECIFIC REFERENCES AND ADAPTIVE MATCHING LP'
            endif
            if( cline_refine3D%get_iarg('box_crop') < params%box )then
                write(logfhandle,'(A,I3,A1,I3)')'>>> ORIGINAL/CROPPED IMAGE SIZE (pixels): ',params%box,'/',&
                    &cline_refine3D%get_iarg('box_crop')
            endif
            ! the first freely sampled stage after the sticky stages restarts the update history
            call release_sticky_subset(spproj, params%projfile, l_sticky_prev)
            ! Executing the refinement with the above settings
            call flush(logfhandle)
            if( l_starts .and. istage == 1 )then
                call exec_stage1_starts
            else
                call exec_refine3D(xrefine3D)
                call save_stage_volumes(params, istage, cline_refine3D%get_iarg('endit'), initializer=.false.)
            endif
            call print_states(params, istage)
            ! Symmetrization
            if( istage == solve3D_symsrch_stage(l_srch4symaxis) )then
                call symmetrize(params, istage, spproj, params%projfile, xrec3D)
            endif
            ! update GUI
            call spproj%read_segment('cls3D',  params%projfile)
            call spproj%read_segment('ptcl3D', params%projfile)
            call spproj%read_segment('out',    params%projfile)
            call gen_ortho_reprojs4viz(params, spproj)
            call gui_comm%add_metadata(spproj, oritype='cls3D', stage=istage)
            stage_seconds(istage) = clock_seconds_since(t_stage)
            write(logfhandle,'(A,I0,A,F0.2)') '>>> SOLVE3D PARTICLE STAGE ', istage, ' WALL TIME (s): ', stage_seconds(istage)
            call flush(logfhandle)
        enddo
        if( L_BENCH_GLOB ) t_phase = tic()
        if( l_run_final_rec )then
            call ensure_all_particle_assignments
            ! The de novo stages imposed B=0. Fit the native display on the final halves.
            call cline_refine3D%delete('bfac')
            ! the shared ending: final all-particle reconstruction at original
            ! sampling, project registration, final products and reprojections;
            ! solve3D_addon reconstructs incrementally from its own particles and
            ! the carried sums, and publishes the next carried bundle
            if( l_addon )then
                call addon_final
            else
                call calc_final_rec(params, spproj, params%projfile, cline_refine3D, xrec3D, &
                    &particle_final=.true., l_postprocess=.true., lp_snapshot=lpinfo(nstages_refine3D)%lp)
            endif
        else
            write(logfhandle,'(A,I0)')'>>> SOLVE3D EARLY STOP AFTER STAGE ', nstages_refine3D
            write(logfhandle,'(A)')'>>> FINAL ALL-PARTICLE RECONSTRUCTION SKIPPED'
        endif
        if( L_BENCH_GLOB )then
            rt_final = toc(t_phase)
            t_phase  = tic()
        endif
        ! the run manifest, last and never fatal: a completed run (final
        ! reconstruction) is a candidate frozen input
        if( l_addon )then
            ! epilogue: union metadata and the report against the base
            ! solution; with its union sigma2 state the output is a frozen
            ! input for the next add-on
            if( .not. l_run_final_rec ) THROW_HARD('solve3D_addon inherited a ladder without a final reconstruction')
            call addon_epilogue
            call write_run_manifest(.true., 'solve3D_addon')
        else if( l_run_final_rec )then
            call write_run_manifest(.true., 'solve3D')
        endif
        if( L_BENCH_GLOB ) rt_epilogue = toc(t_phase)
        call write_solve3D_benchmark
        ! final update GUI
        call spproj%read_segment('cls2D',  params%projfile)
        call spproj%read_segment('ptcl3D', params%projfile)
        call spproj%read_segment('out',    params%projfile)
        call gui_comm%add_metadata(spproj, oritype='cls3D', stage=0, selection=.true.) ! stage=0 signifies final
        ! cleanup
        call spproj%kill
        call bundle_frz%kill
        if( allocated(members_frz) ) deallocate(members_frz)
        call qsys_cleanup(params)
        call gui_comm%kill()
        call simple_end('**** SIMPLE_SOLVE3D NORMAL STOP ****', &
            verbose_exit=trim(params%verbose_exit).eq.'yes', verbose_exit_fname=params%verbose_exit_fname)

    contains

        subroutine write_solve3D_benchmark
            use simple_bench_io, only: open_bench_report
            integer  :: fnr, s
            real(dp) :: rt_stages
            if( .not. L_BENCH_GLOB ) return
            rt_tot    = toc(t_tot)
            rt_stages = sum(stage_seconds)
            call open_bench_report(fnr, 'SOLVE3D')
            write(fnr,'(a)') '*** BENCHMARK CONTEXT ***'
            write(fnr,'(a,a)')    'solve3D route                       : ', merge('solve3D_addon', 'solve3D      ', l_addon)
            write(fnr,'(a,i0)')   'solve3D nstates                     : ', params%nstates
            write(fnr,'(a,i0)')   'solve3D first stage                 : ', start_stage
            write(fnr,'(a,i0)')   'solve3D last stage                  : ', nstages_refine3D
            write(fnr,'(a,i0)')   'solve3D searched particles          : ', nptcls_eff
            write(fnr,'(a,i0)')   'solve3D nsample                     : ', params%nsample
            write(fnr,'(a,f0.3)') 'solve3D update fraction             : ', update_frac
            write(fnr,'(a,i0)')   'solve3D box                         : ', params%box
            write(fnr,'(a)') ''
            write(fnr,'(a)') '*** TIMINGS (s) ***'
            write(fnr,'(a,1x,f0.2)') 'solve3D setup/preparation           :', rt_setup
            write(fnr,'(a,1x,f0.2)') 'solve3D starting state/frozen sets  :', rt_start
            write(fnr,'(a,1x,f0.2)') 'solve3D add-on registration pass    :', rt_register
            write(fnr,'(a,1x,f0.2)') 'solve3D refine3D stages             :', rt_stages
            write(fnr,'(a,1x,f0.2)') 'solve3D final reconstruction        :', rt_final
            write(fnr,'(a,1x,f0.2)') 'solve3D epilogue/add-on report      :', rt_epilogue
            write(fnr,'(a,1x,f0.2)') 'solve3D total time                  :', rt_tot
            write(fnr,'(a,1x,f0.2)') 'solve3D % accounted for             :', &
                &((rt_setup + rt_start + rt_register + rt_stages + rt_final + rt_epilogue) / rt_tot) * 100.
            write(fnr,'(/,a)') '*** PARTICLE STAGE WALL TIMES (s) ***'
            do s = start_stage, nstages_refine3D
                write(fnr,'(a,i0,a,f0.2)') 'solve3D particle stage ', s, ' : ', stage_seconds(s)
            enddo
            call fclose(fnr)
        end subroutine write_solve3D_benchmark

        subroutine record_emitted_limits( istage_run )
            integer, intent(in) :: istage_run
            if( istage_run < 1 .or. istage_run > size(emitted_lp) ) return
            emitted_lp(istage_run)     = 0.
            emitted_lpstop(istage_run) = 0.
            if( cline_refine3D%defined('lp') )     emitted_lp(istage_run)     = cline_refine3D%get_rarg('lp')
            if( cline_refine3D%defined('lpstop') ) emitted_lpstop(istage_run) = cline_refine3D%get_rarg('lpstop')
        end subroutine record_emitted_limits

        ! ------------------------------------------------------------------
        ! solve3D_addon route
        ! ------------------------------------------------------------------

        !> typed add-on inputs: the manifest named by the handshake, the add-on
        !! context; the add-on keys leave the command line so no child sees them
        subroutine addon_parse
            character(len=STDLEN) :: msg
            type(string)          :: mpath
            integer               :: status
            mpath = cline%get_carg('addon_manifest')
            call man_addon%read(mpath, status, msg)
            if( status /= 0 ) THROW_HARD(trim(msg))
            if( .not. file_exists(params%projfile_frozen) ) THROW_HARD('solve3D_addon: projfile_frozen does not exist')
            if( params%nstates /= man_addon%get_nstates() ) THROW_HARD('solve3D_addon: state layout differs from the manifest')
            ! the carried sums are hard-label sums
            if( params%l_m_estimator_flex ) THROW_HARD('solve3D_addon carries hard-label sums only; no state weight set')
            call cline%delete('projfile_frozen')
            call cline%delete('addon_diag')
            call cline%delete('addon_manifest')
            frozen_ctx_fname   = simple_abspath(refine3D_frozen_context_fname(), check_exists=.false.)
            ! the copy keeps the frozen project's file name, in a directory of its
            ! own: reading a project resets projname to its file name, and
            ! projname is the lineage of the sigma2 layout digest
            frozen_copy        = simple_abspath(string(FROZEN_COPY_DIR//'/')//basename(params%projfile_frozen), &
                &check_exists=.false.)
            frozen_sigma_copy  = simple_abspath(string(FROZEN_COPY_DIR//'/frozen_sigma2_state.bin'), check_exists=.false.)
            carry_ctx_fname     = simple_abspath(refine3D_carried_context_fname(),    check_exists=.false.)
            carry_bundle_fname  = simple_abspath(refine3D_carried_bundle_fname(),     check_exists=.false.)
            carry_members_fname = simple_abspath(refine3D_carried_membership_fname(), check_exists=.false.)
            addon_ctx%active     = .true.
            addon_ctx%overlap    = params%overlap
            addon_ctx%frozen_rec = frozen_ctx_fname
            write(logfhandle,'(A,A)') '>>> SOLVE3D_ADDON RUN: ', trim(run_id)
            write(logfhandle,'(A,A)') '>>> SOLVE3D_ADDON BASE RUN: ', trim(man_addon%get_run_id())
            call mpath%kill
        end subroutine addon_parse

        !> Copy the frozen project, never writing the original: a read resets projfile, the default
        !! segment-write target, to the copy itself, and the copy registers its own copy of the committed
        !! sigma2 state by absolute path. Then verify that state, find the frozen run's carried bundle (the
        !! carried route) or none (the first add-on of a chain), mask the working project's frozen rows and
        !! open the run's own sigma2 state (copy-on-write).
        subroutine addon_prologue
            character(len=STDLEN) :: msg
            type(string)          :: sigma_src, bundle_src
            integer               :: status
            logical               :: found
            call spproj_frz%read(params%projfile_frozen)
            call man_addon%get_artifact('carried_bundle', 0, bundle_src, l_carried)
            if( l_carried ) call adopt_frozen_bundle(bundle_src)
            if( l_carried )then
                call superset%new(spproj, spproj_frz, man_addon%get_nstates(), status, msg, carried=members_frz)
            else
                call superset%new(spproj, spproj_frz, man_addon%get_nstates(), status, msg)
            endif
            if( status /= 0 ) THROW_HARD(trim(msg))
            call superset%retire_from_frozen(spproj_frz)
            call man_addon%get_artifact('sigma2_state', 0, sigma_src, found)
            if( .not. found ) THROW_HARD('the frozen run recorded no committed residual sigma2 state')
            call simple_mkdir(FROZEN_COPY_DIR)
            call simple_copy_file(sigma_src, frozen_sigma_copy)
            call verify_frozen_sigma
            if( l_carried )then
                if( sigma2_state_artifact_signature(frozen_sigma_copy) /= bundle_frz%sigma2_generation ) &
                    &THROW_HARD('the frozen run''s carried bundle belongs to another sigma2 generation')
            endif
            call spproj_frz%projinfo%set(1, 'projfile', frozen_copy%to_char())
            sigma_src = stemname(frozen_copy)
            call spproj_frz%projinfo%set(1, 'cwd',      sigma_src%to_char())
            call spproj_frz%projinfo%set(1, 'sigma2_state', frozen_sigma_copy%to_char())
            call spproj_frz%write(frozen_copy)
            call superset%mask(spproj)
            call spproj%write_segment_inside('ptcl2D', params%projfile)
            call spproj%write_segment_inside('ptcl3D', params%projfile)
            write(logfhandle,'(A,I0,A,I0,A,I0,A,I0)') '>>> SOLVE3D_ADDON MASKED FROZEN/COHORT/NEVER-UPDATED/RETIRED: ', &
                &superset%get_nfrozen(), '/', superset%get_ncohort(), '/', superset%get_nnever_updated(), '/', &
                &superset%get_nretired()
            write(logfhandle,'(A,A)') '>>> SOLVE3D_ADDON FROZEN COPY: ', frozen_copy%to_char()
            call open_addon_sigma2_state
            call sigma_src%kill
            call bundle_src%kill
        end subroutine addon_prologue

        !> The carried route: the frozen run's bundle, validated against its manifest record, the frozen
        !! project and the ladder by headers and sizes (no payload is read), and its membership
        subroutine adopt_frozen_bundle( bundle_src )
            class(string), intent(in) :: bundle_src
            type(solve3D_stage_record) :: last
            character(len=STDLEN)      :: msg
            integer                    :: status
            if( .not. man_addon%matches_artifact('carried_bundle', 0, bundle_src) ) &
                &THROW_HARD('the frozen run''s carried bundle is missing or changed: '//bundle_src%to_char())
            call bundle_frz%read(bundle_src, status, msg)
            if( status /= 0 ) THROW_HARD(trim(msg))
            frozen_bundle_dir = stemname(bundle_src)
            call bundle_frz%validate(frozen_bundle_dir, status, msg)
            if( status /= 0 ) THROW_HARD(trim(msg))
            if( trim(bundle_frz%run_id) /= trim(man_addon%get_run_id()) ) &
                &THROW_HARD('the carried bundle belongs to another run than the frozen run')
            if( bundle_frz%nrows /= spproj_frz%os_ptcl3D%get_noris() ) &
                &THROW_HARD('the carried bundle does not have the frozen project''s rows')
            if( bundle_frz%nstates /= man_addon%get_nstates() ) &
                &THROW_HARD('the carried bundle has another state layout than the frozen run')
            if( trim(bundle_frz%weighting) /= 'euclid' .or. any(bundle_frz%wset_id /= 0_8) ) &
                &THROW_HARD('the carried bundle is not of euclid hard-label sums')
            last = man_addon%get_stage(man_addon%get_last_stage())
            if( .not. any(bundle_frz%boxes == man_addon%get_box()) .or. .not. any(bundle_frz%boxes == last%box_crop) ) &
                &THROW_HARD('the carried bundle lacks the native or the stage box')
            call read_carried_membership(frozen_bundle_dir//'/'//refine3D_carried_membership_fname(), &
                &bundle_frz%nrows, members_frz, status)
            if( status /= 0 ) THROW_HARD('the carried bundle membership cannot be read')
            write(logfhandle,'(A,A,A,I0,A)') '>>> SOLVE3D_ADDON CARRIED ROUTE: BUNDLE OF RUN ', trim(bundle_frz%run_id), &
                &' (', sum(bundle_frz%ncarried_state), ' PARTICLES IN ITS SUMS); NO FROZEN PARTICLE IS READ'
        end subroutine adopt_frozen_bundle

        !> The run's own sigma2 state over the union's rows: the frozen store's spectra, published in the run
        !! directory and registered, so the cohort starts from the frozen global curves and nothing is seeded from
        !! image power. The halves are the project's partition, made here first.
        subroutine open_addon_sigma2_state
            logical, allocatable :: l_frz(:), l_coh(:), l_ret(:), copy_rows(:)
            integer, allocatable :: eo(:)
            type(sigma2_state_header) :: frozen_header, header
            type(string)              :: committed, candidate
            character(len=STDLEN)     :: msg
            integer                   :: status, i, nrows, nrows_frz
            call ensure_field_halves(spproj, 'ptcl3D', params%projfile)
            call spproj%read(params%projfile)
            call sigma2_state_read_header(frozen_sigma_copy%to_char(), frozen_header, status, msg)
            if( status /= 0 ) THROW_HARD(trim(msg))
            nrows     = spproj%os_ptcl3D%get_noris()
            nrows_frz = int(frozen_header%nptcls)
            if( nrows_frz /= spproj_frz%os_ptcl3D%get_noris() ) &
                &THROW_HARD('the frozen sigma2 state does not have the frozen project''s rows')
            call superset%get_masks(l_frz, l_coh, l_ret)
            allocate(copy_rows(nrows), eo(nrows))
            do i = 1, nrows
                copy_rows(i) = (l_frz(i) .or. l_ret(i)) .and. i <= nrows_frz
                eo(i)        = spproj%os_ptcl3D%get_eo(i)
            enddo
            call sigma2_state_init_header(header, int(frozen_header%kfrom), int(frozen_header%kto), nrows, &
                &int(frozen_header%box), real(frozen_header%smpd), frozen_header%generation + 1_int64, &
                &ptcl_layout_digest(spproj, spproj%os_ptcl3D), SIGMA2_PROV_RESIDUAL)
            committed = simple_abspath(string(SIGMA2_STATE_FNAME), check_exists=.false.)
            candidate = sigma2_state_candidate_path(committed%to_char(), header%generation)
            call sigma2_state_extend(frozen_sigma_copy%to_char(), candidate%to_char(), header, l_coh, eo, status, msg)
            if( status == 0 ) call sigma2_state_publish(candidate%to_char(), committed%to_char(), status, msg)
            if( status /= 0 ) THROW_HARD('solve3D_addon sigma2 state: '//trim(msg))
            call spproj%set_sigma2_state_path(committed)
            call spproj%write_segment_inside('projinfo', params%projfile)
            write(logfhandle,'(A,I0,A,I0,A)') '>>> SOLVE3D_ADDON SIGMA2: ', count(copy_rows), ' FROZEN PARTICLES, ', &
                &count(l_coh), ' COHORT PARTICLES FROM THE FROZEN GLOBAL CURVES (NO IMAGE-POWER SEED)'
            call committed%kill
            call candidate%kill
        end subroutine open_addon_sigma2_state

        !> solve3D_addon membership switch (calc_final_rec_addon): the union back, with its global sigma2
        !! means republished on request, or the frozen and retired rows masked again
        subroutine switch_addon_membership( l_union, l_means )
            logical, intent(in) :: l_union, l_means
            logical, allocatable :: l_frz(:), l_coh(:), l_ret(:)
            type(string)          :: sigma_path
            character(len=STDLEN) :: msg
            integer(int64)        :: nfrozen(2), ncohort(2)
            integer               :: status, i, ih
            logical               :: found
            call spproj%read(params%projfile)
            if( l_union )then
                call superset%restore(spproj, spproj_frz)
                call spproj%write(params%projfile)
                if( .not. l_means ) return
                call spproj%get_sigma2_state_path(sigma_path, found)
                if( .not. found ) THROW_HARD('solve3D_addon lost its sigma2 registration')
                ! the frozen spectra stand for the active frozen and retired particles, the store's own for the cohort
                call superset%get_masks(l_frz, l_coh, l_ret)
                nfrozen = 0_int64
                ncohort = 0_int64
                do i = 1, spproj%os_ptcl3D%get_noris()
                    if( spproj%os_ptcl3D%get_state(i) <= 0 ) cycle
                    ih = spproj%os_ptcl3D%get_eo(i) + 1
                    if( ih < 1 .or. ih > 2 ) THROW_HARD('solve3D_addon union sigma2 means: a particle without a half')
                    if( l_coh(i) )then
                        ncohort(ih) = ncohort(ih) + 1_int64
                    else if( l_frz(i) .or. l_ret(i) )then
                        nfrozen(ih) = nfrozen(ih) + 1_int64
                    endif
                enddo
                call sigma2_state_union_means(sigma_path%to_char(), frozen_sigma_copy%to_char(), nfrozen, ncohort, &
                    &status, msg)
                if( status /= 0 ) THROW_HARD('solve3D_addon union sigma2 means: '//trim(msg))
                write(logfhandle,'(A,I0,A)') '>>> SOLVE3D_ADDON SIGMA2: GLOBAL MEANS OVER THE UNION (', &
                    &sum(nfrozen+ncohort), ' PARTICLES) PUBLISHED'
            else
                call superset%mask(spproj)
                call spproj%write_segment_inside('ptcl2D', params%projfile)
                call spproj%write_segment_inside('ptcl3D', params%projfile)
            endif
        end subroutine switch_addon_membership

        !> The frozen term is weighted by the base run's committed residual
        !! sigma2 state, never by a re-estimate: its copy must retain the
        !! recorded committed generation after structural validation.
        subroutine verify_frozen_sigma
            if( .not. man_addon%matches_artifact('sigma2_state', 0, frozen_sigma_copy) ) &
                &THROW_HARD('the frozen sigma2 state was not consumed as committed by the base run')
        end subroutine verify_frozen_sigma

        !> Cohort poses and labels from random, the frozen sets at every distinct
        !! consuming box of the inherited ladder plus the native box, and the
        !! native frozen-only maps as the stage-3 references (trusted: no CC
        !! pose-initialisation pass). The first add-on of a chain accumulates the
        !! frozen particles (read once per box); the carried route adopts the frozen
        !! run's carried sums instead and starts from the frozen run's final maps,
        !! which are their restoration at the native box.
        subroutine addon_starting_state
            integer, allocatable :: boxes(:)
            real,    allocatable :: smpds(:)
            type(frozen_accum)    :: store, src
            type(string)          :: src_vol, dest
            character(len=STDLEN) :: msg
            integer               :: s, b, status, nstates_counts(params%nstates)
            call reset_ptcl3D_from_ptcl2D_selection
            call spproj%os_ptcl3D%rnd_oris
            if( params%nstates > 1 ) call gen_labelling(spproj%os_ptcl3D, params%nstates, 'uniform')
            call superset%validate_cohort_states(spproj, status, msg)
            if( status /= 0 ) THROW_HARD(trim(msg))
            call spproj%write_segment_inside(params%oritype, params%projfile)
            ! the stage-3 controls define the frozen accumulations
            call set_cline_refine3D(params, solve3D_symsrch_stage(.false.), start_stage, l_cavgs=.false., addon=addon_ctx)
            call addon_boxes(boxes, smpds)
            if( l_carried )then
                nstates_counts = bundle_frz%ncarried_state
            else
                nstates_counts = [(superset%get_nfrozen_state(s), s=1,params%nstates)]
            endif
            call store%new(run_id, spproj%os_ptcl3D%get_noris(), spproj_frz%os_ptcl3D%get_noris(), nstates_counts)
            call store%write(frozen_ctx_fname)
            if( l_carried )then
                ! the carried sums of the frozen run become this run's frozen sets: no particle is read
                call store%set_weighting(OBJFUN_EUCLID, [0_8, 0_8])
                src = bundle_frz%store(frozen_bundle_dir)
                do s = 1, params%nstates
                    do b = 1, size(boxes)
                        call store%import_set(src, s, boxes(b), smpds(b))
                    enddo
                enddo
                call src%kill
                do s = 1, params%nstates
                    call start_from_frozen_artifact('vol',      s, refine3D_startvol_fname(s))
                    call start_from_frozen_artifact('vol_even', s, refine3D_startvol_half_fname(s, 'even', unfil=.true.))
                    call start_from_frozen_artifact('vol_even', s, refine3D_startvol_half_fname(s, 'even'))
                    call start_from_frozen_artifact('vol_odd',  s, refine3D_startvol_half_fname(s, 'odd', unfil=.true.))
                    call start_from_frozen_artifact('vol_odd',  s, refine3D_startvol_half_fname(s, 'odd'))
                    dest = refine3D_startvol_fname(s)
                    call inject_refine3D_volume(params, s, dest)
                enddo
            else
                do b = 1, size(boxes)
                    if( boxes(b) == params%box ) cycle
                    call calc_frozen_rec(params, frozen_copy, xrec3D, boxes(b), frozen_ctx_fname)
                    call verify_frozen_sigma
                enddo
                call calc_frozen_rec(params, frozen_copy, xrec3D, params%box, frozen_ctx_fname)
                call verify_frozen_sigma
                do s = 1, params%nstates
                    src_vol = refine3D_state_vol_fname(s)
                    dest    = refine3D_startvol_fname(s)
                    call simple_rename(src_vol, dest)
                    call rename_support_provenance(src_vol, dest)
                    call inject_refine3D_volume(params, s, dest)
                    src_vol = refine3D_state_halfvol_fname(s, 'even')
                    dest    = refine3D_startvol_half_fname(s, 'even', unfil=.true.)
                    call simple_copy_file(src_vol, dest)
                    dest    = refine3D_startvol_half_fname(s, 'even')
                    call simple_rename(src_vol, dest)
                    src_vol = refine3D_state_halfvol_fname(s, 'odd')
                    dest    = refine3D_startvol_half_fname(s, 'odd', unfil=.true.)
                    call simple_copy_file(src_vol, dest)
                    dest    = refine3D_startvol_half_fname(s, 'odd')
                    call simple_rename(src_vol, dest)
                    call report_frozen_provenance(s)
                enddo
            endif
            call store%kill
            call src_vol%kill
            call dest%kill
        end subroutine addon_starting_state

        !> the boxes the run's frozen sets and carried sums live at: the distinct stage boxes of the
        !! ladder the add-on runs, then the native box, each with its sampling
        subroutine addon_boxes( boxes, smpds )
            integer, allocatable, intent(out) :: boxes(:)
            real,    allocatable, intent(out) :: smpds(:)
            integer :: istage_here
            allocate(boxes(0), smpds(0))
            do istage_here = start_stage, nstages_refine3D
                if( lpinfo(istage_here)%box_crop == params%box ) cycle
                if( any(boxes == lpinfo(istage_here)%box_crop) ) cycle
                boxes = [boxes, lpinfo(istage_here)%box_crop]
                smpds = [smpds, lpinfo(istage_here)%smpd_crop]
            enddo
            boxes = [boxes, params%box]
            smpds = [smpds, params%smpd]
        end subroutine addon_boxes

        !> a starting reference of the carried route: the frozen run's final map recorded in its manifest
        subroutine start_from_frozen_artifact( kind, s, dest )
            character(len=*), intent(in) :: kind
            integer,          intent(in) :: s
            class(string),    intent(in) :: dest
            type(string) :: src
            logical      :: found
            call man_addon%get_artifact(kind, s, src, found)
            if( .not. found ) THROW_HARD('the frozen run recorded no '//kind//' map')
            if( .not. man_addon%matches_artifact(kind, s, src) ) &
                &THROW_HARD('the frozen run''s '//kind//' map is missing or changed: '//src%to_char())
            call simple_copy_file(src, dest)
            call copy_support_provenance(src, dest)
            call src%kill
        end subroutine start_from_frozen_artifact

        !> The registration pass: one full-cohort iteration of global refine=prob
        !! at a fixed nspace (set_refine3D_register_policy), at the entry
        !! stage's box and planned limit and against the frozen references. It
        !! leaves the cohort's poses in register for the stage proper, whose
        !! boundary then seeds the cohort trailing chain from them.
        subroutine addon_register_pass( istage_here )
            integer, intent(in) :: istage_here
            addon_ctx%l_register = .true.
            call set_cline_refine3D(params, istage_here, start_stage, l_cavgs=.false., addon=addon_ctx)
            addon_ctx%l_register = .false.
            write(logfhandle,'(A)')'>>>'
            write(logfhandle,'(A,I0,A,I0,A,F7.3,A)') '>>> SOLVE3D_ADDON REGISTRATION PASS BEFORE STAGE ', istage_here, &
                &': GLOBAL PROB, NSPACE ', cline_refine3D%get_iarg('nspace'), ', LP ', cline_refine3D%get_rarg('lp'), ' A'
            call flush(logfhandle)
            call exec_refine3D(xrefine3D)
            call print_states(params, istage_here)
        end subroutine addon_register_pass

        !> The frozen-only native map against the base run's registered final
        !! map: agreement shows that poses, halves, sigmas and settings were
        !! reproduced (reported; no refusal in the first release)
        subroutine report_frozen_provenance( s )
            integer, intent(in) :: s
            type(image)  :: vol_frozen, vol_base
            type(string) :: fname
            integer      :: box_here, ldim(3), nfoo
            real         :: smpd_here, corr
            if( .not. spproj_frz%isthere_in_osout('vol', s) ) return
            call spproj_frz%get_vol('vol', s, fname, smpd_here, box_here)
            if( .not. file_exists(fname) ) return
            call find_ldim_nptcls(fname, ldim, nfoo)
            if( ldim(1) /= params%box ) return
            call vol_frozen%new(ldim, params%smpd)
            call vol_base%new(ldim, params%smpd)
            call vol_frozen%read(refine3D_startvol_fname(s))
            call vol_base%read(fname)
            corr = vol_frozen%real_corr(vol_base)
            write(logfhandle,'(A,I0,A,F7.4)') '>>> SOLVE3D_ADDON PROVENANCE: FROZEN-ONLY VS BASE FINAL MAP, STATE ', &
                &s, ', CORRELATION ', corr
            if( corr < 0.9 ) THROW_WARN('the frozen-only map does not reproduce the base run''s final map closely')
            call vol_frozen%kill
            call vol_base%kill
            call fname%kill
        end subroutine report_frozen_provenance

        !> Per stage: the emitted limits next to the base run's (the add-on
        !! plans and promotes by the standard rule, so they may differ); before
        !! the first trailing stage the boundary reconstruction seeds the
        !! cohort-only chain (trail_seed) with the frozen term added to its maps
        subroutine addon_stage_boundary( istage_here )
            integer, intent(in) :: istage_here
            type(solve3D_stage_record) :: base
            if( istage_here <= man_addon%get_nstages() )then
                base = man_addon%get_stage(istage_here)
                if( base%lp_emitted < 0. )then
                    write(logfhandle,'(A,I0,2(A,F7.3),A)') '>>> SOLVE3D_ADDON STAGE ', istage_here, ' LP ', &
                        &emitted_lp(istage_here), ' LPSTOP ', emitted_lpstop(istage_here), ' (NOT RUN BY THE BASE RUN)'
                else
                    write(logfhandle,'(A,I0,4(A,F7.3),A)') '>>> SOLVE3D_ADDON STAGE ', istage_here, ' LP ', &
                        &emitted_lp(istage_here), ' LPSTOP ', emitted_lpstop(istage_here), ' (BASE RUN LP ', &
                        &base%lp_emitted, ' LPSTOP ', base%lpstop_emitted, ')'
                endif
            endif
            if( l_cohort_chain_seeded ) return
            if( .not. cline_refine3D%defined('trail_rec') ) return
            if( cline_refine3D%get_carg('trail_rec') /= 'yes' ) return
            write(logfhandle,'(A,I0)') '>>> SOLVE3D_ADDON: SEEDING THE COHORT TRAILING CHAIN BEFORE STAGE ', istage_here
            call calc_rec(params, params%projfile, xrec3D, istage_here)
            l_cohort_chain_seeded = .true.
        end subroutine addon_stage_boundary

        !> The incremental final reconstruction and the run's carried bundle: the rows its sums contain
        !! (the frozen run's carried rows, or the first add-on's frozen rows, plus this run's cohort at its
        !! final state), the carrier context, the passes (calc_final_rec_addon) and the bundle manifest,
        !! published last with the run's final sigma2 generation
        subroutine addon_final
            logical, allocatable :: l_frz(:), l_coh(:), l_ret(:)
            integer, allocatable :: members(:), boxes(:)
            real,    allocatable :: smpds(:)
            type(frozen_accum)   :: carrier
            type(carried_bundle) :: bundle
            type(string)         :: sigma_path
            integer              :: i, s, nrows, nrows_frz
            logical              :: found
            call spproj%read(params%projfile)
            nrows     = spproj%os_ptcl3D%get_noris()
            nrows_frz = spproj_frz%os_ptcl3D%get_noris()
            call superset%get_masks(l_frz, l_coh, l_ret)
            allocate(members(nrows), source=0)
            if( l_carried )then
                members(1:nrows_frz) = members_frz
            else
                do i = 1, nrows_frz
                    if( l_frz(i) ) members(i) = spproj_frz%os_ptcl3D%get_state(i)
                enddo
            endif
            do i = 1, nrows
                if( l_coh(i) .and. spproj%os_ptcl3D%get_state(i) > 0 ) members(i) = spproj%os_ptcl3D%get_state(i)
            enddo
            call carrier%new(run_id, nrows, nrows, [(count(members == s), s=1,params%nstates)], carried=.true.)
            call carrier%write(carry_ctx_fname)
            call write_carried_membership(carry_members_fname, members)
            call calc_final_rec_addon(params, params%projfile, cline_refine3D, xrec3D, xrefine3D, &
                &frozen_ctx_fname, carry_ctx_fname, lpinfo(nstages_refine3D)%box_crop, switch_addon_membership, &
                &lpinfo(nstages_refine3D)%lp)
            call spproj%read(params%projfile)
            call spproj%get_sigma2_state_path(sigma_path, found)
            if( .not. found ) THROW_HARD('solve3D_addon lost its sigma2 registration')
            sigma_path = simple_abspath(sigma_path)
            call addon_boxes(boxes, smpds)
            bundle%run_id     = run_id
            bundle%parent_run = man_addon%get_run_id()
            bundle%route      = trim(merge('carried', 'first  ', l_carried))
            bundle%nstates    = params%nstates
            bundle%nrows      = nrows
            bundle%boxes      = boxes
            bundle%smpds      = smpds
            bundle%ncarried_state = [(count(members == s), s=1,params%nstates)]
            bundle%weighting  = 'euclid'
            bundle%wset_id    = 0_8
            bundle%sigma2_generation = sigma2_state_artifact_signature(sigma_path)
            if( bundle%sigma2_generation < 1_8 ) THROW_HARD('solve3D_addon: the final sigma2 state is not committed')
            call bundle%write(carry_bundle_fname)
            write(logfhandle,'(A,I0,A,A)') '>>> SOLVE3D_ADDON CARRIED BUNDLE PUBLISHED (', sum(bundle%ncarried_state), &
                &' PARTICLES IN ITS SUMS): ', carry_bundle_fname%to_char()
            call carrier%kill
            call bundle%kill
            call sigma_path%kill
        end subroutine addon_final

        !> The cohort-only diagnostic (addon_diag=yes), union-aware res/res05
        !! for every row and the validation against the base solution: FSC
        !! verdict, map correlation at the base resolution, the cohort-only map
        !! against the base map, and both runs' stage limits
        !! (solve3D_addon_report.txt; a regression is warned about, the
        !! result is published regardless)
        subroutine addon_epilogue
            real, allocatable :: fsc(:), res(:), fsc_base(:)
            type(solve3D_addon_report) :: report
            type(solve3D_stage_record) :: base_stage
            type(string)               :: fsc_name, vol_base
            real                       :: fsc05, fsc0143, lp_base, lpstop_base, smpd_vol
            integer                    :: s, i, box_fsc, box_vol
            logical                    :: l_union, l_base
            if( trim(params%addon_diag) == 'yes' ) call addon_cohort_diagnostic
            call spproj%read(params%projfile)
            call report%new(params%nstates, size(emitted_lp), params%smpd, params%mskdiam)
            do i = start_stage, size(emitted_lp)
                if( emitted_lp(i) < 0. ) cycle
                lp_base     = -1.
                lpstop_base = -1.
                if( i <= man_addon%get_nstages() )then
                    base_stage  = man_addon%get_stage(i)
                    lp_base     = base_stage%lp_emitted
                    lpstop_base = base_stage%lpstop_emitted
                endif
                call report%set_stage(i, emitted_lp(i), emitted_lpstop(i), lp_base, lpstop_base)
            enddo
            res = get_resarr(params%box, params%smpd)
            do s = 1, params%nstates
                l_union  = .false.
                fsc_name = refine3D_fsc_fname(s)
                if( file_exists(fsc_name) )then
                    fsc     = file2rarr(fsc_name)
                    l_union = size(fsc) == size(res)
                endif
                if( l_union )then
                    call get_resolution(fsc, res, fsc05, fsc0143)
                    do i = 1, spproj%os_ptcl3D%get_noris()
                        if( spproj%os_ptcl3D%get_state(i) /= s ) cycle
                        call spproj%os_ptcl3D%set(i, 'res',   fsc0143)
                        call spproj%os_ptcl3D%set(i, 'res05', fsc05)
                    enddo
                endif
                call report%set_populations(s, spproj%os_ptcl3D%get_pop(s, 'state'), superset%get_nfrozen_state(s))
                l_base = .false.
                if( spproj_frz%isthere_in_osout('fsc', s) )then
                    call spproj_frz%get_fsc(s, fsc_name, box_fsc)
                    if( file_exists(fsc_name) )then
                        fsc_base = file2rarr(fsc_name)
                        l_base   = size(fsc_base) == size(res)
                    endif
                endif
                if( l_union .and. l_base ) call report%compare_fsc(s, fsc_base, fsc, res)
                if( .not. spproj_frz%isthere_in_osout('vol', s) ) cycle
                call spproj_frz%get_vol('vol', s, vol_base, smpd_vol, box_vol)
                call report%compare_maps(s, vol_base, refine3D_state_vol_fname(s))
                if( trim(params%addon_diag) == 'yes' ) call report%compare_cohort(s, vol_base, &
                    &string(ADDON_DIAG_DIR//'/')//refine3D_state_vol_fname(s))
            enddo
            call spproj%write(params%projfile)
            call report%print
            call report%write(string(ADDON_REPORT_FNAME))
            write(logfhandle,'(A,A)') '>>> SOLVE3D_ADDON REPORT WRITTEN: ', ADDON_REPORT_FNAME
            if( report%any_regressed() ) THROW_WARN('solve3D_addon: a state regressed against the base solution')
            call report%kill
            call fsc_name%kill
            call vol_base%kill
        end subroutine addon_epilogue

        !> addon_diag=yes: the cohort alone at the native box, without the
        !! frozen term, on a copy with the frozen rows masked again and the
        !! union's sigma2 state, in its own directory so no output of the run
        !! is touched
        subroutine addon_cohort_diagnostic
            type(sp_project) :: spproj_diag
            type(cmdline)    :: cline_diag
            type(string)     :: diag_proj, sigma_path, cwd_run
            logical          :: found
            integer          :: status, s
            call simple_mkdir(ADDON_DIAG_DIR)
            call simple_getcwd(cwd_run)
            ! the working copy's file name keeps the sigma2 layout lineage
            diag_proj = simple_abspath(string(ADDON_DIAG_DIR//'/')//basename(params%projfile), check_exists=.false.)
            call spproj_diag%read(params%projfile)
            call superset%mask(spproj_diag)
            call spproj_diag%get_sigma2_state_path(sigma_path, found)
            if( found )then
                sigma_path = simple_abspath(sigma_path)
                call spproj_diag%projinfo%set(1, 'sigma2_state', sigma_path%to_char())
            endif
            call spproj_diag%projinfo%set(1, 'projfile', diag_proj%to_char())
            call spproj_diag%write(diag_proj)
            call spproj_diag%kill
            cline_diag = cline_reconstruct3D
            call apply_refine3D_reconstruction_controls(cline_diag)
            call cline_diag%delete('frozen_rec')
            call cline_diag%set('prg',       'reconstruct3D')
            call cline_diag%set('mkdir',     'no')
            call cline_diag%set('projfile',  diag_proj)
            call cline_diag%set('pgrp',      params%pgrp)
            call cline_diag%set('trail_rec', 'no')
            call cline_diag%delete('box_crop')
            call cline_diag%delete('update_frac')
            call cline_diag%delete('trail_seed')
            do s = 1, params%nstates
                call cline_diag%delete('vol'//int2str(s))
            enddo
            call strip_refine3D_planning_keys(cline_diag)
            call simple_chdir(string(ADDON_DIAG_DIR), status)
            if( status /= 0 ) THROW_HARD('cannot enter the add-on diagnostic directory')
            write(logfhandle,'(A)') '>>> SOLVE3D_ADDON: COHORT-ONLY DIAGNOSTIC RECONSTRUCTION (addon_diag/)'
            call xrec3D%execute(cline_diag)
            call simple_chdir(cwd_run, status)
            if( status /= 0 ) THROW_HARD('cannot leave the add-on diagnostic directory')
            call cline_diag%kill
            call diag_proj%kill
            call sigma_path%kill
            call cwd_run%kill
        end subroutine addon_cohort_diagnostic

        !> Describe the completed run in its manifest and register it in the
        !! project. Every failure is reported and leaves the completed run as
        !! it is: the manifest is published last, atomically, or not at all.
        subroutine write_run_manifest( l_eligible, program_name )
            logical,          intent(in) :: l_eligible
            character(len=*), intent(in) :: program_name
            type(solve3D_stage_record), allocatable :: stages(:)
            type(solve3D_manifest) :: man
            type(sp_project)       :: spproj_man
            type(string)           :: fname
            character(len=STDLEN)  :: msg
            integer                :: i, status
            call spproj_man%read(params%projfile)
            call man%new(run_id, program_name, l_eligible, spproj_man)
            call man%set_solution(nstates_glob, params%pgrp, params%box, params%smpd, params%mskdiam)
            call man%set_sampling(params%nsample, nptcls_eff, update_frac, l_force_full_sampling)
            call man%set_stage_line(l_refine3D_lp_override, params%lp, l_refine3D_lpstop_override, params%lpstop)
            allocate(stages(size(lpinfo)))
            do i = 1, size(lpinfo)
                stages(i)%lp_planned     = lpinfo(i)%lp
                stages(i)%lp_emitted     = emitted_lp(i)
                stages(i)%lpstop_emitted = emitted_lpstop(i)
                stages(i)%box_crop       = lpinfo(i)%box_crop
                stages(i)%smpd_crop      = lpinfo(i)%smpd_crop
                stages(i)%scale          = lpinfo(i)%scale
                stages(i)%trslim         = lpinfo(i)%trslim
                stages(i)%frc_crit       = lpinfo(i)%frc_crit
                stages(i)%l_autoscale    = lpinfo(i)%l_autoscale
                stages(i)%l_lpset        = lpinfo(i)%l_lpset
            enddo
            call man%set_ladder(start_stage, nstages_refine3D, stages)
            call man%record_inputs(cline_entry)
            if( l_addon )then
                call man%record_artifacts(spproj_man, carry_bundle_fname)
            else
                call man%record_artifacts(spproj_man)
            endif
            fname = MANIFEST_FNAME
            call man%write(fname, status, msg)
            if( status == 0 )then
                call man%register(spproj_man, MANIFEST_FNAME)
                call spproj_man%write_segment_inside('projinfo', params%projfile)
                write(logfhandle,'(A,A)') '>>> SOLVE3D RUN MANIFEST WRITTEN: ', trim(run_id)
            else
                THROW_WARN('solve3D run manifest not written: '//trim(msg))
            endif
            call man%kill
            call spproj_man%kill
            call fname%kill
        end subroutine write_run_manifest

        subroutine clean_ptcl3D_sampling
            call spproj%os_ptcl3D%clean_entry('updatecnt', 'sampled')
        end subroutine clean_ptcl3D_sampling

        subroutine prepare_state_continue_project
            type(commander_selection) :: xselection
            type(cmdline)             :: cline_selection
            type(string)              :: src_projfile, work_projfile, work_projname
            integer                   :: nselected
            if( params%state < 1 ) THROW_HARD('solve3D state continuation requires state >= 1')
            nselected = spproj%get_n_insegment_state('ptcl3D', params%state)
            if( nselected < 1 )then
                THROW_HARD('requested solve3D continuation state is absent from ptcl3D')
            endif
            if( spproj%is_virgin_field('ptcl3D') )then
                THROW_HARD('solve3D state continuation requires existing ptcl3D orientations')
            endif
            src_projfile  = params%projfile
            work_projfile = 'solve3D_state'//int2str_pad(params%state,2)//'_tmpproj.simple'
            work_projname = get_fbody(work_projfile,'simple')
            if( file_exists(work_projfile) ) call del_file(work_projfile)
            call simple_copy_file(src_projfile, work_projfile)
            cline_selection = cline
            call cline_selection%set('prg',      'selection')
            call strip_reconstruction_keys(cline_selection)
            call strip_sampling_keys(cline_selection)
            call cline_selection%set('projfile', work_projfile)
            call cline_selection%set('projname', work_projname)
            call cline_selection%set('oritype',  'ptcl3D')
            call cline_selection%set('state',    params%state)
            call cline_selection%set('prune',    'yes')
            call cline_selection%set('append',   'no')
            call cline_selection%set('mkdir',    'no')
            call xselection%execute(cline_selection)
            call cline%set('projfile', work_projfile)
            call cline%set('projname', work_projname)
            params%projfile = work_projfile
            params%projname = work_projname
            call spproj%read(params%projfile)
            call spproj%update_projinfo(params%projfile)
            call spproj%write(params%projfile)
            ! the work project holds the state alone, as state 1: state= would now restrict every
            ! reconstruction of the run to a state the work project does not have
            call cline%delete('state')
            params%l_state_defined = .false.
            write(logfhandle,'(A,I0,A,I0,A,A)') &
                &'>>> SOLVE3D STATE CONTINUATION STATE/PARTICLES: ', params%state, &
                &' / ', nselected, ' TEMP PROJECT: ', params%projfile%to_char()
            call cline_selection%kill
            call src_projfile%kill
            call work_projfile%kill
            call work_projname%kill
        end subroutine prepare_state_continue_project

        !> balance default when the command line leaves it open: none without
        !! a 2D solution, class with input volumes (random classes, no class
        !! averages to group), cavg otherwise; an add-on replays the frozen
        !! run's value when that run gave one, so this acts on its silence too
        subroutine set_balance_default
            if( cline%defined('balance') ) return
            if( l_no2D )then
                params%balance = 'none'
            else
                params%balance = 'class'
            endif
            call cline%set('balance', trim(params%balance))
        end subroutine set_balance_default

        subroutine reset_ptcl3D_from_ptcl2D_selection
            integer :: iptcl, nptcls2D, nptcls3D, state2D, nactive
            nptcls2D = spproj%os_ptcl2D%get_noris()
            nptcls3D = spproj%os_ptcl3D%get_noris()
            if( nptcls2D /= nptcls3D )then
                THROW_HARD('Inconsistent number of particles in PTCL2D/PTCL3D segments; solve3D')
            endif
            if( .not. spproj%os_ptcl2D%isthere('state') )then
                THROW_HARD('state flag missing from ptcl2D; solve3D')
            endif
            call clean_ptcl3D_sampling
            call spproj%os_ptcl3D%delete_3Dalignment(keepshifts=.true.)
            ! the stage-LP promotion reads res05: no resolution left by an
            ! earlier refinement of this project may promote the first stage
            call spproj%os_ptcl3D%delete_entry('res')
            call spproj%os_ptcl3D%delete_entry('res05')
            call spproj%os_ptcl3D%delete_entry('lp_est')
            ! a never-searched ptcl2D has no 2D shifts to transfer: the
            ! shifts ptcl3D holds (kept above) stay
            if( .not. l_virgin2D ) call spproj%os_ptcl3D%transfer_2Dshifts(spproj%os_ptcl2D)
            nactive = 0
            do iptcl = 1,nptcls3D
                state2D = spproj%os_ptcl2D%get_state(iptcl)
                if( state2D > 0 )then
                    call spproj%os_ptcl3D%set_state(iptcl, 1)
                    nactive = nactive + 1
                else
                    call spproj%os_ptcl3D%set_state(iptcl, 0)
                endif
            enddo
            if( nactive < 1 ) THROW_HARD('No active particles selected in ptcl2D for solve3D')
        end subroutine reset_ptcl3D_from_ptcl2D_selection

        !> Stage 1 from params%nstarts random starts (nstarts > 1). Each start's run directory is stashed; the stage maps
        !! are docked and weighted by their mutual agreement; the best start's files and poses continue, its volumes
        !! and display replaced by the weighted average of the starts in its frame. The stage map is that average's
        !! display; the stashes are removed, the weights stay in the report.
        subroutine exec_stage1_starts
            character(len=*),     parameter   :: START_DISPLAY = 'stage1_start_display.mrc' !< a start's display, one name for all
            type(solve3D_starts), allocatable :: starts
            type(string) :: snapshot, vols(9), display, stage_display
            real         :: smpd1, lp1
            integer      :: istart
            allocate(starts)
            call starts%new(params%nstarts)
            smpd1 = solve3D_stage_smpd_crop(params, 1)
            lp1   = lpinfo(1)%lp
            call starts%stash(0)
            call starts%keep_cline(0, cline_refine3D)
            do istart = 1, params%nstarts
                write(logfhandle,'(A)') '>>>'
                write(logfhandle,'(A,I2,A,I2)') '>>> SOLVE3D STAGE-1 START ', istart, ' OF ', params%nstarts
                if( istart > 1 )then
                    ! back to the state before stage 1, then new random orientations and noise volumes
                    call starts%restore(0)
                    call starts%give_cline(0, cline_refine3D)
                    call spproj%read_segment(params%oritype, params%projfile)
                    call spproj%os_ptcl3D%rnd_oris
                    call spproj%write_segment_inside(params%oritype, params%projfile)
                    call generate_random_volumes(params, solve3D_stage_box_crop(params, 1), smpd1, cline_refine3D)
                endif
                call exec_refine3D(xrefine3D)
                ! the starts may end at different iterations: their displays are averaged under one name
                display = stage1_last_display()
                if( file_exists(display) ) call simple_copy_file(display, string(START_DISPLAY))
                call starts%stash(istart)
                call starts%keep_cline(istart, cline_refine3D)
            enddo
            snapshot = refine3D_state_vol_fname(1)
            call starts%score(snapshot, smpd1, lp1, params%mskdiam)
            call starts%restore(starts%get_ref())
            call starts%give_cline(starts%get_ref(), cline_refine3D)
            ! the snapshot validates the continuing start's reference set, which records its files' contents:
            ! it is taken before the average rewrites them
            call save_stage_volumes(params, 1, cline_refine3D%get_iarg('endit'), initializer=.false.)
            ! the references of stage 2 and the display; the NU maps exist only when NU filtering runs in stage 1
            vols(1) = snapshot
            vols(2) = refine3D_state_halfvol_fname(1, 'even')
            vols(3) = refine3D_state_halfvol_fname(1, 'odd')
            vols(4) = refine3D_state_halfvol_fname(1, 'even', unfil=.true.)
            vols(5) = refine3D_state_halfvol_fname(1, 'odd',  unfil=.true.)
            vols(6) = START_DISPLAY
            vols(7) = add2fbody(snapshot, MRC_EXT, NUFILT_SUFFIX)
            vols(8) = add2fbody(vols(2),  MRC_EXT, NUFILT_SUFFIX)
            vols(9) = add2fbody(vols(3),  MRC_EXT, NUFILT_SUFFIX)
            call starts%blend(snapshot, vols, smpd1, lp1, params%mskdiam)
            ! the averaged display becomes the iteration's display and the stage map
            display = stage1_last_display()
            if( file_exists(string(START_DISPLAY)) .and. file_exists(display) )then
                call simple_copy_file(string(START_DISPLAY), display)
                stage_display = refine3D_state_vol_fbody(1)//'_stage01'//PPROC_SUFFIX//MRC_EXT
                if( file_exists(stage_display) ) call simple_copy_file(string(START_DISPLAY), stage_display)
            endif
            call del_file(string(START_DISPLAY))
            call starts%write_report
            call starts%remove_stashes
            call starts%kill
            deallocate(starts)
            call snapshot%kill
        end subroutine exec_stage1_starts

        !> the display stage 1's last iteration wrote
        function stage1_last_display() result( fname )
            use simple_refine3D_fnames, only: refine3D_iter_vol_fname
            type(string) :: fname
            fname = refine3D_iter_vol_fname(1, cline_refine3D%get_iarg('endit'), PPROC_SUFFIX)
        end function stage1_last_display

        !> every active particle carries a pose and a label before the final reconstruction, which leaves out the
        !! rows no stage updated. A multi-state run gives every active particle its final label in one assignment at
        !! the physical posterior against the last stage's maps (run_multistate_final_assignment), so the final
        !! reconstruction reads labels of one provenance; a single-state run assigns the rows the stages missed by a
        !! greedy pass against the last references (run_missing_update). The coverage check after either must find
        !! no active particle without an update
        subroutine ensure_all_particle_assignments
            integer :: nactive, nupdated, nmissing
            call read_update_coverage(nactive, nupdated, nmissing)
            if( nactive < 1 )then
                THROW_HARD('solve3D has no active particles after staged refinement')
            endif
            if( params%nstates > 1 )then
                call run_multistate_final_assignment(nactive)
                call read_update_coverage(nactive, nupdated, nmissing)
                if( nmissing > 0 )then
                    THROW_HARD('multistate solve3D final assignment failed to update every active particle')
                endif
            else if( nmissing > 0 )then
                call run_missing_update(nmissing, nactive)
                call read_update_coverage(nactive, nupdated, nmissing)
                if( nmissing > 0 )then
                    THROW_HARD('solve3D final missing-update pass failed to update every active particle')
                endif
            endif
        end subroutine ensure_all_particle_assignments

        subroutine read_update_coverage( nactive, nupdated, nmissing )
            integer, intent(out) :: nactive, nupdated, nmissing
            call spproj%read_segment('ptcl3D', params%projfile)
            if( .not. spproj%os_ptcl3D%isthere('updatecnt') .and. params%nstates > 1 ) &
                &THROW_HARD('multistate solve3D requires post-label particle assignments before final reconstruction')
            nactive  = spproj%os_ptcl3D%count_state_gt_zero()
            nupdated = spproj%os_ptcl3D%count_state_updated()
            nmissing = nactive - nupdated
            ! single state without any update: the final reconstruction takes every active row (sample4rec)
            if( params%nstates == 1 .and. nupdated == 0 ) nmissing = 0
            write(logfhandle,'(A,I0,A,I0,A,I0,A,I0)') &
                &'>>> SOLVE3D ASSIGNMENT COVERAGE NSTATES=', params%nstates, &
                &' UPDATED/ACTIVE/MISSING: ', nupdated, '/', nactive, '/', nmissing
        end subroutine read_update_coverage

        subroutine run_missing_update( nmissing, nactive )
            integer, intent(in) :: nmissing, nactive
            type(cmdline) :: cline_missing
            integer       :: iter_missing
            iter_missing = next_refine3D_iteration()
            write(logfhandle,'(A,I0,A,I0,A,I0,A,I0)') &
                &'>>> SOLVE3D FINAL MISSING-UPDATE GREEDY ASSIGNMENT NSTATES=', params%nstates, &
                &' MISSING/ACTIVE/ITER: ', nmissing, '/', nactive, '/', iter_missing
            call flush(logfhandle)
            cline_missing = cline_refine3D
            if( params%cont_view /= 'no' )then
                call cline_missing%delete('cont_view')
                call cline_missing%delete('nspace_sub')
                call cline_missing%set('nspace', solve3D_stage_nspace(nstages_refine3D, params%nstates, .false.))
            endif
            call cline_missing%set('prg',             'refine3D')
            call cline_missing%set('mkdir',                 'no')
            call cline_missing%set('refine',            'greedy')
            call cline_missing%set('balance',             'none')
            call cline_missing%set('update_missing',       'yes')
            call cline_missing%set('update_frac',            1.0)
            call cline_missing%set('trail_rec',             'no')
            call cline_missing%set('volrec',                'no')
            call cline_missing%set('maxits',                   1)
            call cline_missing%set('startit',       iter_missing)
            call cline_missing%set('which_iter',    iter_missing)
            call cline_missing%set('extr_iter',     iter_missing)
            call cline_missing%delete('endit')
            call cline_missing%delete('sticky_sampling')
            call xrefine3D%execute(cline_missing)
            call cline_missing%kill
        end subroutine run_missing_update

        !> one refine3D iteration over every active particle at the last stage's keys (band, crop, references), the
        !! dense table at the physical posterior (prob_beta=1, no annealing tail), the committed pose alone (topk 1),
        !! no reconstruction: every active particle gets a label drawn against the final maps
        subroutine run_multistate_final_assignment( nactive )
            integer, intent(in) :: nactive
            type(cmdline) :: cline_final
            integer       :: iter_final
            iter_final = next_refine3D_iteration()
            write(logfhandle,'(A,I0,A,I0,A,I0)') &
                &'>>> SOLVE3D MULTISTATE FINAL ASSIGNMENT AT PROB_BETA=1 NSTATES=', params%nstates, &
                &' ACTIVE/ITER: ', nactive, '/', iter_final
            call flush(logfhandle)
            cline_final = cline_refine3D
            call cline_final%set('prg',         'refine3D')
            call cline_final%set('mkdir',       'no')
            if( params%cont_view /= 'no' )then
                call cline_final%set('refine',          'prob_neigh')
                call cline_final%set('prob_neigh_mode', 'state')
                call cline_final%set('cont_view',       params%cont_view)
                call cline_final%set('nspace',          params%nspace)
                call cline_final%set('nspace_sub',      params%nspace)
                call cline_final%delete('sticky_sampling')
            else
                call cline_final%set('refine', 'prob')
            endif
            call cline_final%set('prob_beta',   1.0)
            call cline_final%delete('prob_beta_end')
            call cline_final%set('balance',     'none')
            call cline_final%set('update_frac', 1.0)
            call cline_final%set('trail_rec',   'no')
            call cline_final%set('volrec',      'no')
            call cline_final%set('topk',        1)
            call cline_final%set('maxits',      1)
            call cline_final%set('startit',     iter_final)
            call cline_final%set('which_iter',  iter_final)
            call cline_final%set('extr_iter',   iter_final)
            call cline_final%delete('endit')
            call xrefine3D%execute(cline_final)
            call cline_final%kill
        end subroutine run_multistate_final_assignment

        integer function next_refine3D_iteration() result(iter)
            iter = 1
            if( cline_refine3D%defined('endit') )then
                iter = cline_refine3D%get_iarg('endit') + 1
            else if( cline_refine3D%defined('which_iter') )then
                iter = cline_refine3D%get_iarg('which_iter') + 1
            endif
            iter = max(1, iter)
        end function next_refine3D_iteration

        subroutine ini3D_from_cavgs( cline )
            use simple_default_clines, only: strip_sigma2_anneal_args
            class(cmdline), intent(inout) :: cline
            type(string),     allocatable :: files_that_stay(:)
            character(len=*), parameter   :: INI3D_DIR = 'solve3D_cavgs/'
            type(commander_solve3D_cavgs) :: xini3D
            type(cmdline)                 :: cline_ini3D
            cline_ini3D = cline
            call cline_ini3D%delete('cont_view')
            call strip_sigma2_anneal_args(cline_ini3D)
            call strip_sampling_keys(cline_ini3D)
            call cline_ini3D%set('nstages', solve3D_nstages_ini3D())
            ! Resolution limits
            if( .not. cline_ini3D%defined('lpstart_ini3D') ) call cline_ini3D%set('lpstart_ini3D', solve3D_lpstart_ini3D())
            if( .not. cline_ini3D%defined('lpstop_ini3D')  ) call cline_ini3D%set('lpstop_ini3D',  solve3D_lpstop_ini3D())
            if( cline%defined('lpstart_ini3D') )then
                call cline_ini3D%set('lpstart', params%lpstart_ini3D)
                call cline_ini3D%delete('lpstart_ini3D')
            endif
            if( cline%defined('lpstop_ini3D') )then
                call cline_ini3D%set('lpstop', params%lpstop_ini3D)
                call cline_ini3D%delete('lpstop_ini3D')
            endif
            ! Compute
            if( cline%defined('nthr_ini3D') )then
                call cline_ini3D%set('nthr', params%nthr_ini3D)
                call cline_ini3D%delete('nthr_ini3D')
            endif
            call cline_ini3D%delete('nstates') ! cavg_ini under the assumption of one state
            call cline_ini3D%delete('oritype')
            call cline_ini3D%delete('imgkind')
            call cline_ini3D%delete('prob_athres')
            xini3D%initializer = .true.
            call xini3D%execute(cline_ini3D)
            ! update point-group symmetry
            call cline%set('pgrp_start', params%pgrp)
            params%pgrp_start = params%pgrp
            call prep_class_command_lines(params, cline, params%projfile)
            ! stash away files
            ! identfy files that stay
            allocate(files_that_stay(8))
            files_that_stay(1) = basename(params%projfile)
            files_that_stay(2) = 'cavgs'
            files_that_stay(3) = 'nice'
            files_that_stay(4) = 'frcs'
            files_that_stay(5) = 'SOLVE3D'
            files_that_stay(6) = 'execscript' ! only with streaming
            files_that_stay(7) = 'execlog' ! only with streaming
            files_that_stay(8) = INI3D_STAGE_SUFFIX
            ! make the move
            call move_files_in_cwd(string(INI3D_DIR), files_that_stay)
        end subroutine ini3D_from_cavgs

        subroutine validate_cavg_ini_ext_states
            integer :: state, pop
            if( params%nstates <= 1 ) return
            nstates_in_project = spproj%os_ptcl3D%get_n('state')
            if( nstates_in_project /= params%nstates )then
                write(logfhandle,*) 'requested nstates, project ptcl3D state bins: ', params%nstates, nstates_in_project
                THROW_HARD('cavg_ini_ext=yes with nstates>1 requires matching existing ptcl3D state assignments')
            endif
            do state = 1,params%nstates
                pop = spproj%os_ptcl3D%get_pop(state, 'state')
                if( pop < 1 )then
                    write(logfhandle,*) 'empty ptcl3D state for cavg_ini_ext: ', state
                    THROW_HARD('cavg_ini_ext=yes requires every requested state to be populated')
                endif
            enddo
        end subroutine validate_cavg_ini_ext_states

    end subroutine exec_solve3D

    !> a run identifier unique to this process and moment, blank-free
    function new_run_id( prefix ) result( id )
        character(len=*), intent(in) :: prefix
        character(len=64) :: id
        integer           :: v(8)
        call date_and_time(values=v)
        write(id,'(A,A,I4.4,2I2.2,A,3I2.2,A,I3.3,A,I0)') trim(prefix), '_', v(1), v(2), v(3), 'T', v(5), v(6), v(7), &
            &'.', v(8), '_', get_process_id()
    end function new_run_id

end module simple_commanders_solve3D
