!@descr: the shared final all-particle reconstruction at native sampling
module simple_final_rec
use simple_memory_monitor,         only: mem_report, memory_sample
use simple_syslib,                 only: get_current_footprint_bytes
use, intrinsic :: iso_fortran_env, only: int64
use simple_commanders_api
use simple_parameters,       only: parameters
use simple_solve3D_utils,    only: configure_final_rec_solve_budget, write_final_rec_outputs, &
    &gen_ortho_reprojs4viz
use simple_refine3D_fnames,  only: refine3D_fsc_fname, refine3D_state_vol_fname
use simple_vol_pproc_policy, only: remove_display_products, state_envelope_fname, state_mask_is_compatible
use simple_final_halfmaps,   only: publish_final_fsc, reset_final_halfmaps, retain_final_nu_envelopes
use simple_state_weight_set, only: state_weight_set
implicit none
#include "simple_local_flags.inc"

public :: calc_final_rec, calc_final_rec_addon, final_rec_layout, final_rec_mask_settings
private

abstract interface
    ! solve3D_addon membership switch of the working project: l_union restores the union (frozen
    ! rows back), and with l_means republishes the sigma2 state with both global means over it;
    ! otherwise the frozen and retired rows are masked again, so a reconstruction reads the cohort only
    subroutine addon_membership_switch( l_union, l_means )
        logical, intent(in) :: l_union, l_means
    end subroutine addon_membership_switch
end interface

contains

    ! Reconstruct all eligible particles at native sampling, then register the maps in the project's out segment.
    ! A particle final runs one reconstruction command (its mask is its own full-box pair's); a class-average
    ! final keeps the native-box support map. A weighted reconstruction uses one state weight set for both.
    subroutine calc_final_rec( params, spproj, projfile, cline_refine, xrec3D, l_postprocess, lp_snapshot, particle_final )
        class(parameters),     intent(in)    :: params
        type(sp_project),      intent(inout) :: spproj
        class(string),         intent(in)    :: projfile
        class(cmdline),        intent(in)    :: cline_refine ! refinement command line the final map continues from
        class(commander_base), intent(inout) :: xrec3D
        logical,               intent(in)    :: l_postprocess, particle_final
        real,                  intent(in)    :: lp_snapshot  ! planned low-pass fallback for the diagnostic snapshot
        integer, allocatable :: rec_rows(:)
        type(cmdline)          :: cline_final
        type(state_weight_set) :: wset
        type(string)           :: vol_name, stkname, automsk, final_automsk
        integer(int64)         :: wset_generation, wset_digest
        type(memory_sample)    :: final_sample
        integer(int64)         :: final_held
        real                   :: smpd, mass, ess
        integer                :: ldim(3), state, pop, stkind, ind_in_stk, nptcls, reg_box, iptcl
        wset_generation = 0_int64
        wset_digest     = 0_int64
        write(logfhandle,'(A)') '>>>'
        write(logfhandle,'(A)') '>>> RECONSTRUCTION AT ORIGINAL SAMPLING'
        write(logfhandle,'(A)') '>>>'
        call spproj%read(projfile) ! ensure we have the latest project info
        call spproj%map_ptcl_ind2stk_ind('ptcl3D', 1, stkind, ind_in_stk)
        stkname = spproj%os_stk%get_str(stkind, 'stk')
        call find_ldim_nptcls(stkname, ldim, nptcls)
        smpd = spproj%os_stk%get(stkind, 'smpd')
        write(logfhandle,'(A,I0,A,F8.4)') '>>> FINAL RECONSTRUCTION SAMPLING: box=', ldim(1), ' smpd=', smpd
        if( params%l_m_estimator_flex )then
            ! the frozen weights the final map is reconstructed from
            call wset%new(spproj, spproj%os_ptcl3D)
            wset_generation = wset%get_generation()
            wset_digest     = wset%get_layout_digest()
            write(logfhandle,'(A,I0,A,I0,A,A,A,I0)') '>>> FINAL RECONSTRUCTION WEIGHTS: state weight set generation ', &
                &wset_generation, ', layout digest ', wset_digest, ', producer ', wset%get_producer(), &
                &', parent state ', wset%get_parent_state()
            call wset%kill
        endif
        reg_box = params%box_crop
        if( cline_refine%defined('box_crop') ) reg_box = cline_refine%get_iarg('box_crop')
        call final_rec_mask_settings(cline_refine, automsk)
        if( .not. particle_final .and. automsk /= 'no' .and. reg_box > 0 .and. reg_box /= ldim(1) &
            &.and. final_stage_uses_ml_reg(cline_refine) )then
            write(logfhandle,'(A,I0,A,I0)') '>>> FINAL RECONSTRUCTION: NATIVE-BOX SUPPORT MAP, ', reg_box, ' -> ', ldim(1)
            call prep_final_rec_cline(params, projfile, cline_refine, .false., cline_final, .true., particle_final)
            call cline_final%delete('maxits_rec') ! the preliminary map uses the ordinary refinement budget
            call mem_report('final.native_support.begin', boundary=.true.)
            call xrec3D%execute(cline_final)
            call mem_report('final.native_support.end', boundary=.true.)
        endif
        call prep_final_rec_cline(params, projfile, cline_refine, l_postprocess, cline_final, .false., particle_final)
        ! Private master request. The preliminary cold solve uses the refinement budget.
        if( particle_final )then
            call reset_final_halfmaps(params%nstates)
            call cline_final%set('final_halfmaps', 'yes')
            ! under automsk=nu the final measures its FSC in the last refinement's nu envelopes
            call final_rec_mask_settings(cline_refine, final_automsk, shipped=.true.)
            if( final_automsk == 'nu' ) call retain_final_nu_envelopes(params%nstates)
        endif
        write(logfhandle,'(A,I0)') '>>> FINAL PCG COLD-SOLVE ITERATION BUDGET: ', cline_final%get_iarg('maxits_rec')
        final_held = get_current_footprint_bytes()
        call mem_report('final.native.begin', boundary=.true.)
        call xrec3D%execute(cline_final)
        call mem_report('final.native.end', boundary=.true., sample=final_sample)
        call write_final_resources(params, final_held, final_sample)
        if( .not. l_postprocess .or. params%postprocess == 'no' )then
            do state = 1, params%nstates
                vol_name  = refine3D_state_vol_fname(state)
                call remove_display_products(vol_name)
            enddo
        endif
        call spproj%read_segment('out', projfile)
        call spproj%read_segment('ptcl3D', projfile)
        if( params%l_m_estimator_flex )then
            call wset%new(spproj, spproj%os_ptcl3D)
            if( wset%get_generation() /= wset_generation .or. wset%get_layout_digest() /= wset_digest ) &
                &THROW_HARD('the state weight set changed during the final reconstruction; calc_final_rec')
            if( wset%get_nstates() /= params%nstates ) THROW_HARD('state weight set and nstates disagree; calc_final_rec')
            ! the members' weights, as both backends apply them, over the reconstructed rows
            rec_rows = pack([(iptcl, iptcl = 1, spproj%os_ptcl3D%get_noris())], spproj%os_ptcl3D%get_all_asint('state') > 0)
        endif
        do state = 1, params%nstates
            if( params%l_m_estimator_flex )then
                pop  = wset%get_pop(state)
                mass = real(wset%applied_mass(state, rec_rows))
                ess  = real(wset%applied_ess(state, rec_rows))
                if( mass <= 0. )then
                    call spproj%remove_state_artifacts_from_osout(state)
                    cycle
                endif
            else
                pop  = spproj%os_ptcl3D%get_pop(state, 'state')
                mass = 0.
                ess  = 0.
                if( pop == 0 )then
                    call spproj%remove_state_artifacts_from_osout(state)
                    cycle
                endif
            endif
            call register_state_map(spproj, cline_refine, state, smpd, ldim(1), pop, params%l_m_estimator_flex, mass, ess)
        enddo
        call spproj%write_segment_inside('out', projfile)
        call wset%kill
        if( l_postprocess )then
            ! final raw and low-pass diagnostic outputs, then the orthogonal
            ! reprojections for visualization
            call write_final_rec_outputs(params, spproj, lp_snapshot, params%postprocess == 'yes', particle_final)
            if( particle_final ) call publish_final_fsc(params%nstates, ldim(1), smpd)
            call gen_ortho_reprojs4viz(params, spproj)
        endif
        call cline_final%kill
        call stkname%kill

    end subroutine calc_final_rec

    ! the native final's RESOURCES record: its demand beside the interval peak of the reconstruction
    subroutine write_final_resources( params, held, sample )
        use simple_refine3D_demand,  only: refine3D_final_demand
        use simple_resource_records, only: write_resources_record, measured_kind
        use simple_resource_demand,  only: demand
        use simple_defs_resources,   only: RES_SAFETY_FINAL
        use simple_compute_route,    only: gpu_route_built
        class(parameters),   intent(in) :: params
        integer(int64),      intent(in) :: held
        type(memory_sample), intent(in) :: sample
        type(demand) :: d
        call refine3D_final_demand(params, trim(params%mlx) /= 'no' .and. gpu_route_built(), max(0_int64, held), d)
        call write_resources_record(d, 0, params%nptcls, params%nthr, 'final/'//int2str(params%box), sample%interval, &
            &measured_kind(sample, .false.), RES_SAFETY_FINAL, -1_int64, -1_int64)
        call d%kill
    end subroutine write_final_resources

    ! solve3D_addon's incremental final reconstruction at native sampling over the run's own particles
    ! (the cohort; entered and left with the working project masked to it by switch_membership) and
    ! the carried frozen sums (frozen_rec, the run context, at the native and the stage box), with no
    ! image-power seed: the bootstrap map on the stage's sigmas, one residual pass that commits the
    ! cohort's sigmas, then the shipped map with the new carried sums (frozen_carry), at the stage box
    ! first when it differs and at the native box last. Between them the union's global means are
    ! republished (copy-on-write sigma2 transaction). No frozen particle is read. The maps are
    ! registered over the union.
    subroutine calc_final_rec_addon( params, projfile, cline_refine, xrec3D, xrefine3D, &
        &frozen_rec, frozen_carry, stage_box, switch_membership, lp_snapshot )
        use simple_sigma2_bootstrap, only: prepare_residual_sigma2_pass_cline
        class(parameters),     intent(in)    :: params
        class(string),         intent(in)    :: projfile
        class(cmdline),        intent(in)    :: cline_refine
        class(commander_base), intent(inout) :: xrec3D, xrefine3D
        class(string),         intent(in)    :: frozen_rec, frozen_carry
        integer,               intent(in)    :: stage_box
        procedure(addon_membership_switch)   :: switch_membership
        real,                  intent(in)    :: lp_snapshot
        type(sp_project), allocatable :: spproj ! read from projfile after every membership switch
        type(string),     allocatable :: seed_vols(:)
        type(cmdline) :: cline_rec, cline_sigma
        type(string)  :: stkname, final_automsk
        real          :: smpd
        integer       :: ldim(3), nptcls, stkind, ind_in_stk, iter, state, pop
        if( params%l_m_estimator_flex ) THROW_HARD('solve3D_addon carries hard-label sums only; no state weight set')
        if( .not. final_stage_uses_ml_reg(cline_refine) ) &
            &THROW_HARD('solve3D_addon carries euclid ML-regularized sums; the stage is not')
        write(logfhandle,'(A)') '>>>'
        write(logfhandle,'(A)') '>>> SOLVE3D_ADDON: INCREMENTAL RECONSTRUCTION AT ORIGINAL SAMPLING (COHORT + CARRIED SUMS)'
        write(logfhandle,'(A)') '>>>'
        allocate(spproj)
        call spproj%read(projfile)
        call spproj%map_ptcl_ind2stk_ind('ptcl3D', 1, stkind, ind_in_stk)
        stkname = spproj%os_stk%get_str(stkind, 'stk')
        call find_ldim_nptcls(stkname, ldim, nptcls)
        smpd = spproj%os_stk%get(stkind, 'smpd')
        iter = final_rec_bootstrap_sigma_iter(cline_refine)
        ! the last refinement's nu envelopes, before the bootstrap map replaces them and a stage-box carry removes them
        call final_rec_mask_settings(cline_refine, final_automsk, shipped=.true.)
        if( final_automsk == 'nu' ) call retain_final_nu_envelopes(params%nstates)
        ! the stage's sigmas with both means over the union
        call switch_membership(.true., .true.)
        call switch_membership(.false., .false.)
        ! 1. bootstrap map: the carried native sums plus the cohort at its final poses, on the stage's sigmas
        call prep_final_rec_cline(params, projfile, cline_refine, .false., cline_rec, .true., .false.)
        call set_addon_rec_cline(cline_rec, iter)
        write(logfhandle,'(A,I0)') '>>> SOLVE3D_ADDON: BOOTSTRAP MAP (COHORT + CARRIED SUMS), SIGMA ITERATION ', iter
        call xrec3D%execute(cline_rec)
        ! 2. residual pass: the cohort against the bootstrap map at native sampling; commits its sigmas
        allocate(seed_vols(params%nstates))
        do state = 1, params%nstates
            seed_vols(state) = refine3D_state_vol_fname(state)
        enddo
        call prepare_residual_sigma2_pass_cline(cline_rec, iter, params%nstates, seed_vols, cline_sigma)
        write(logfhandle,'(A,I0)') '>>> SOLVE3D_ADDON: RESIDUAL SIGMA2 PASS OF THE COHORT, ITERATION ', iter
        call xrefine3D%execute(cline_sigma)
        call cline_sigma%kill
        call cline_rec%kill
        call switch_membership(.true., .true.)
        call switch_membership(.false., .false.)
        ! 3. the new carried sums: the cohort again on its new sigmas plus the carried sums, at the stage
        ! box when it differs, then the shipped map at the native box last (its outputs are the run's)
        if( stage_box /= ldim(1) )then
            call prep_final_rec_cline(params, projfile, cline_refine, .false., cline_rec, .false., .false.)
            call set_addon_rec_cline(cline_rec, iter + 1, l_carry=.true.)
            call cline_rec%set('box_crop', stage_box)
            write(logfhandle,'(A,I0)') '>>> SOLVE3D_ADDON: CARRIED SUMS AT THE STAGE BOX ', stage_box
            call xrec3D%execute(cline_rec)
            call cline_rec%kill
        endif
        call prep_final_rec_cline(params, projfile, cline_refine, .true., cline_rec, .false., .true.)
        call set_addon_rec_cline(cline_rec, iter + 1, l_carry=.true.)
        call reset_final_halfmaps(params%nstates)
        call cline_rec%set('final_halfmaps','yes')
        write(logfhandle,'(A,I0)') '>>> SOLVE3D_ADDON: SHIPPED MAP AND CARRIED SUMS AT THE NATIVE BOX ', ldim(1)
        call mem_report('final.addon.native.begin', boundary=.true.)
        call xrec3D%execute(cline_rec)
        call mem_report('final.addon.native.end', boundary=.true.)
        call cline_rec%kill
        ! the union, its maps registered
        call switch_membership(.true., .false.)
        call spproj%read(projfile)
        do state = 1, params%nstates
            pop = spproj%os_ptcl3D%get_pop(state, 'state')
            if( pop == 0 )then
                call spproj%remove_state_artifacts_from_osout(state)
                cycle
            endif
            call register_state_map(spproj, cline_refine, state, smpd, ldim(1), pop, .false., 0., 0.)
        enddo
        call spproj%write_segment_inside('out', projfile)
        call write_final_rec_outputs(params, spproj, lp_snapshot, params%postprocess == 'yes', particle_final=.true.)
        call publish_final_fsc(params%nstates, ldim(1), smpd)
        call gen_ortho_reprojs4viz(params, spproj)
        do state = 1, params%nstates
            call seed_vols(state)%kill
        enddo
        deallocate(seed_vols)
        call stkname%kill
        call spproj%kill
        deallocate(spproj)

    contains

        ! a euclid ML-regularized reconstruct3D with the frozen term, and the carried sums
        subroutine set_addon_rec_cline( cline_here, iter_here, l_carry )
            class(cmdline),    intent(inout) :: cline_here
            integer,           intent(in)    :: iter_here
            logical, optional, intent(in)    :: l_carry
            call cline_here%set('prg',         'reconstruct3D')
            call cline_here%set('oritype',     'ptcl3D')
            call cline_here%set('nstates',     params%nstates)
            call cline_here%set('which_iter',  iter_here)
            call cline_here%set('trail_rec',   'no')
            call cline_here%set('combine_eo',  'no')
            call cline_here%set('objfun',      'euclid')
            call cline_here%set('ml_reg',      'yes')
            call cline_here%set('frozen_rec',  frozen_rec)
            if( present(l_carry) )then
                if( l_carry ) call cline_here%set('frozen_carry', frozen_carry)
            endif
        end subroutine set_addon_rec_cline

    end subroutine calc_final_rec_addon

    ! one state's final map, FSC and density mask into the out segment; under a state weight set
    ! with its hard population, applied mass and effective sample size. Any automsk registers the
    ! density envelope the reconstruction wrote.
    subroutine register_state_map( spproj, cline_refine, state, smpd, box, pop, l_weighted, mass, ess )
        type(sp_project), intent(inout) :: spproj
        class(cmdline),   intent(in)    :: cline_refine
        integer,          intent(in)    :: state, box, pop
        real,             intent(in)    :: smpd, mass, ess
        logical,          intent(in)    :: l_weighted
        type(string) :: str_state, vol_name, vol_envmsk, automsk
        integer      :: ldim(3)
        logical      :: l_mask_exists, l_mask_compatible
        ldim = box
        str_state = int2str_pad(state,2)
        vol_name  = refine3D_state_vol_fname(state)
        if( .not. file_exists(vol_name) )return
        if( l_weighted )then
            call spproj%add_vol2os_out(vol_name, smpd, state, 'vol', pop=pop, mass=mass, ess=ess)
            write(logfhandle,'(A,I0,A,I0,A,F12.3,A,F12.3)') '>>> FINAL RECONSTRUCTION REGISTERED STATE ', state, &
                &': hard population ', pop, ', applied mass ', mass, ', effective sample size ', ess
        else
            call spproj%add_vol2os_out(vol_name, smpd, state, 'vol', pop=pop)
        endif
        call spproj%add_fsc2os_out(refine3D_fsc_fname(state), state, ldim(1))
        call final_rec_mask_settings(cline_refine, automsk)
        if( automsk /= 'no' )then
            vol_envmsk = state_envelope_fname(state)
            call state_mask_is_compatible(vol_envmsk, ldim(1), smpd, l_mask_exists, l_mask_compatible)
            if( l_mask_compatible )then
                call spproj%add_vol2os_out(vol_envmsk, smpd, state, 'vol_msk', ldim(1))
            else if( l_mask_exists )then
                THROW_WARN('>>> FINAL RECONSTRUCTION: automask has incompatible dimensions or sampling for state '//str_state%to_char())
            else
                THROW_WARN('>>> FINAL RECONSTRUCTION: expected automask file does not exist for state '//str_state%to_char())
            endif
        endif
    end subroutine register_state_map

    ! The child command line is built from scratch: only the controls
    ! that define the final reconstruction are copied from params and
    ! from the refinement command line. The mask settings come from the
    ! refinement command line alone (final_rec_mask_settings).
    subroutine prep_final_rec_cline( params, projfile, cline_refine, l_postprocess, child_cline, initial_map, particle_final )
        use simple_defs_solve3D, only: FINAL_RESOLUTION_FBODY
        class(parameters), intent(in)    :: params
        class(string),     intent(in)    :: projfile
        class(cmdline),    intent(in)    :: cline_refine
        logical,           intent(in)    :: l_postprocess
        class(cmdline),    intent(inout) :: child_cline
        logical,           intent(in)    :: initial_map
        logical,           intent(in)    :: particle_final ! a command of a particle final, the shipped one unless initial
        type(string) :: automsk, filt_mode
        integer      :: istate
        call child_cline%kill
        call child_cline%set('prg',      'reconstruct3D')
        call child_cline%set('mkdir',    'no')
        call child_cline%set('projfile', projfile)
        if( params%memreport == 'yes' )then
            call child_cline%set('memreport', 'yes')
            call child_cline%set('memreport_interval', params%memreport_interval)
        endif
        ! a class-average final's assembly appends _STATENN and writes the extension-less resolution document
        ! beside rec_final_stateNN.mrc; a particle final's record is its FSC TSV
        if( .not. particle_final ) call child_cline%set('outfile', FINAL_RESOLUTION_FBODY//'.txt')
        call child_cline%set('pgrp',    params%pgrp)
        call child_cline%set('envmsklp', params%envmsklp)
        call child_cline%set('binwidth', params%binwidth)
        call final_rec_layout(params, child_cline)
        if( params%mskdiam > 0. ) call child_cline%set('mskdiam', params%mskdiam)
        if( params%nstates > 1  ) call child_cline%set('nstates', params%nstates)
        ! the reconstruction's particle weighting and state restriction follow the refinement
        if( cline_refine%defined('m_estimator') ) &
            &call child_cline%set('m_estimator', cline_refine%get_carg('m_estimator'))
        if( cline_refine%defined('state') ) call child_cline%set('state', cline_refine%get_iarg('state'))
        ! The add-on matches residuals against the initial map at the last stage's bandwidth.
        filt_mode = 'none'
        if( initial_map .and. cline_refine%defined('filt_mode') ) filt_mode = cline_refine%get_carg('filt_mode')
        call child_cline%set('filt_mode', filt_mode)
        call final_rec_mask_settings(cline_refine, automsk, filt_mode, shipped=particle_final .and. .not. initial_map)
        if( cline_refine%defined('automsk') ) call child_cline%set('automsk', automsk)
        if( automsk == 'nu' )then
            if( cline_refine%defined('amsklp') ) call child_cline%set('amsklp', cline_refine%get_rarg('amsklp'))
            if( cline_refine%defined('nu_msk_sig') ) call child_cline%set('nu_msk_sig', cline_refine%get_rarg('nu_msk_sig'))
        endif
        if( .not. initial_map )then
            ! The shipped map is the base reconstruction: the final runs no NU filter. The last
            ! refinement volume at this box is the lag-one reference the solve support derives from.
            do istate = 1, params%nstates
                if( file_exists(refine3D_state_vol_fname(istate)) ) &
                    &call child_cline%set('vol'//int2str(istate), refine3D_state_vol_fname(istate))
            enddo
        endif
        if( cline_refine%defined('bfac') ) call child_cline%set('bfac',cline_refine%get_rarg('bfac'))
        if( cline_refine%defined('mirr') ) call child_cline%set('mirr',cline_refine%get_carg('mirr'))
        ! the final's PCG master takes the compute route of the refinement it continues from
        if( cline_refine%defined('mlx') )then
            call child_cline%set('mlx', cline_refine%get_carg('mlx'))
        else if( trim(params%mlx) /= 'no' )then
            ! a planned stage's command line holds no route: the master's resolved one
            call child_cline%set('mlx', trim(params%mlx))
        endif
        if( cline_refine%defined('mskfile') ) call child_cline%set('mskfile',cline_refine%get_carg('mskfile'))
        if( .not. l_postprocess .or. params%postprocess == 'no' )then
            call child_cline%set('postprocess', 'no')
        endif
        if( .not. final_stage_uses_ml_reg(cline_refine) )then
            call child_cline%set('objfun', 'cc')
            call child_cline%set('ml_reg', 'no')
        endif
        ! The final reconstruction's cold-solve budget and the refinement's tolerance.
        call configure_final_rec_solve_budget(cline_refine, child_cline)
        if( cline_refine%defined('rtol') )&
            &call child_cline%set('rtol', cline_refine%get_rarg('rtol'))
    end subroutine prep_final_rec_cline

    ! The layout keys of a final's command line. Its parts are separate processes, which need nthr on their command
    ! line: the threads that were given, or 0 for a count that was left out, so that the final divides the cores over
    ! its parts as the refinement did, under the same cap
    subroutine final_rec_layout( params, child_cline )
        class(parameters), intent(in)    :: params
        class(cmdline),    intent(inout) :: child_cline
        if( params%nparts > 1 .and. params%l_nthr_absent )then
            call child_cline%set('nthr', 0)
            if( params%ncpus > 0 ) call child_cline%set('ncpus', params%ncpus)
        else if( params%nthr > 1 .or. params%nparts > 1 )then
            call child_cline%set('nthr', params%nthr)
        endif
        if( params%nparts > 1 ) call child_cline%set('nparts', params%nparts)
    end subroutine final_rec_layout

    ! The final reconstruction's automsk, from the command line of the refinement it continues
    ! from alone (under solve3D the last stage's), never from the caller's parameters: no when absent.
    subroutine final_rec_mask_settings( cline_refine, automsk, filt_mode, shipped )
        class(cmdline),          intent(in)  :: cline_refine
        type(string),            intent(out) :: automsk
        class(string), optional, intent(in)  :: filt_mode
        logical,       optional, intent(in)  :: shipped ! the shipped particle final
        automsk = 'no'
        if( cline_refine%defined('automsk') ) automsk = cline_refine%get_carg('automsk')
        ! The shipped particle final measures its FSC in the nu envelope on density support. A filtered initial
        ! map carries the stage's cutoff taper. Any other final needs only its PCG support.
        if( present(shipped) )then
            if( shipped ) return
        endif
        if( present(filt_mode) )then
            if( filt_mode /= 'none' ) return
        endif
        if( automsk == 'nu' ) automsk = 'density'
    end subroutine final_rec_mask_settings

    logical function final_stage_uses_ml_reg( cline_refine ) result( l_ml_reg )
        class(cmdline), intent(in) :: cline_refine
        l_ml_reg = .false.
        if( .not. cline_refine%defined('ml_reg') ) return
        if( cline_refine%get_carg('ml_reg').ne.'yes' ) return
        if( cline_refine%defined('objfun') )then
            l_ml_reg = cline_refine%get_carg('objfun').eq.'euclid'
        else
            l_ml_reg = .true.
        endif
    end function final_stage_uses_ml_reg

    ! The add-on's residual sigma pass is a refine3D iteration;
    ! number it beyond the refinement's own iterations so its
    ! iteration files never collide with theirs. The canonical sigma
    ! state is one committed file and carries no iteration number.
    integer function final_rec_bootstrap_sigma_iter( cline_refine ) result( iter )
        class(cmdline), intent(in) :: cline_refine
        iter = 1
        if( cline_refine%defined('endit') )then
            iter = cline_refine%get_iarg('endit') + 2
        else if( cline_refine%defined('which_iter') )then
            iter = cline_refine%get_iarg('which_iter') + 2
        endif
        iter = max(1, iter)
    end function final_rec_bootstrap_sigma_iter

end module simple_final_rec
