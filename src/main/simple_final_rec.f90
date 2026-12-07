!@descr: the shared final all-particle reconstruction at native sampling
module simple_final_rec
use, intrinsic :: iso_fortran_env, only: int64
use simple_commanders_api
use simple_parameters,       only: parameters
use simple_solve3D_utils,    only: configure_final_rec_solve_budget, write_final_rec_outputs, &
    &gen_ortho_reprojs4viz
use simple_refine3D_fnames,  only: refine3D_fsc_fname, refine3D_state_vol_fname
use simple_vol_pproc_policy, only: remove_display_products, state_envelope_fname, state_mask_is_compatible
use simple_final_halfmaps,   only: publish_final_fsc, reset_final_halfmaps
use simple_state_weight_set, only: state_weight_set
implicit none
#include "simple_local_flags.inc"

public :: calc_final_rec, calc_final_rec_addon, final_rec_mask_settings
private

abstract interface
    !> solve3D_addon membership switch of the working project: l_union restores the union (frozen
    !! rows back), and with l_means republishes the sigma2 state with both global means over it;
    !! otherwise the frozen and retired rows are masked again, so a reconstruction reads the cohort only
    subroutine addon_membership_switch( l_union, l_means )
        logical, intent(in) :: l_union, l_means
    end subroutine addon_membership_switch
end interface

contains

    !> Reconstruct all eligible particles at native sampling, then register the maps in the project's out segment.
    !! NU and order supports are estimated from a fresh native half-pair inside the assembly.
    !! A weighted reconstruction uses the same state weight set for the solve and for map registration.
    subroutine calc_final_rec( params, spproj, projfile, cline_refine, xrec3D, l_postprocess, lp_snapshot, particle_final )
        class(parameters),     intent(in)    :: params
        type(sp_project),      intent(inout) :: spproj
        class(string),         intent(in)    :: projfile
        class(cmdline),        intent(in)    :: cline_refine  !< refinement command line the final map continues from
        class(commander_base), intent(inout) :: xrec3D
        logical,               intent(in)    :: l_postprocess, particle_final
        real,                  intent(in)    :: lp_snapshot   !< planned low-pass fallback for the diagnostic snapshot
        type(cmdline)          :: cline_final
        type(state_weight_set) :: wset
        type(string)           :: vol_name, stkname, automsk
        integer, allocatable   :: rec_rows(:)
        integer(int64)         :: wset_generation, wset_digest
        real                   :: smpd, mass, ess
        integer                :: ldim(3), state, pop, stkind, ind_in_stk, nptcls, reg_box, iptcl
        logical                :: l_nu_mask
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
        call final_rec_mask_settings(cline_refine, automsk, l_nu_mask)
        if( automsk /= 'no' .and. .not. l_nu_mask .and. reg_box > 0 .and. reg_box /= ldim(1) &
            &.and. final_stage_uses_ml_reg(cline_refine) )then
            write(logfhandle,'(A,I0,A,I0)') '>>> FINAL RECONSTRUCTION: NATIVE-BOX SUPPORT MAP, ', reg_box, ' -> ', ldim(1)
            call prep_final_rec_cline(params, projfile, cline_refine, .false., cline_final, initial_map=.true.)
            call cline_final%delete('maxits_rec')  ! the preliminary map uses the ordinary refinement budget
            call xrec3D%execute(cline_final)
        endif
        call prep_final_rec_cline(params, projfile, cline_refine, l_postprocess, cline_final, initial_map=l_nu_mask)
        ! Private master request. The preliminary cold solve uses the refinement budget.
        if( particle_final )then
            call reset_final_halfmaps(params%nstates)
            call cline_final%set('final_halfmaps', 'yes')
        endif
        if( l_nu_mask ) call cline_final%set('native_support', params%maxits_rec)
        write(logfhandle,'(A,I0)') '>>> FINAL PCG COLD-SOLVE ITERATION BUDGET: ', cline_final%get_iarg('maxits_rec')
        call xrec3D%execute(cline_final)
        if( .not. l_postprocess .or. params%postprocess == 'no' )then
            do state = 1, params%nstates
                vol_name  = refine3D_state_vol_fname(state)
                call remove_display_products(vol_name,.false.)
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
            call write_final_rec_outputs(params, spproj, lp_snapshot, params%postprocess == 'yes')
            if( particle_final ) call publish_final_fsc(params%nstates, ldim(1), smpd)
            call gen_ortho_reprojs4viz(params, spproj)
        endif
        call cline_final%kill
        call stkname%kill

    end subroutine calc_final_rec

    !> solve3D_addon's incremental final reconstruction at native sampling over the run's own particles
    !! (the cohort; entered and left with the working project masked to it by switch_membership) and
    !! the carried frozen sums (frozen_rec, the run context, at the native and the stage box), with no
    !! image-power seed: the bootstrap map on the stage's sigmas, one residual pass that commits the
    !! cohort's sigmas, then the shipped map with the new carried sums (frozen_carry), at the stage box
    !! first when it differs and at the native box last. Between them the union's global means are
    !! republished (copy-on-write sigma2 transaction). No frozen particle is read. The maps are
    !! registered over the union. Contract: doc/policies/3D/solve3D_addon_policy.md sec. 8.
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
        type(sp_project), allocatable :: spproj    !< read from projfile after every membership switch
        type(cmdline)                 :: cline_rec, cline_sigma
        type(string),     allocatable :: seed_vols(:)
        type(string)                  :: stkname, automsk
        logical                       :: l_nu_mask
        real                          :: smpd
        integer                       :: ldim(3), nptcls, stkind, ind_in_stk, iter, state, pop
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
        ! the stage's sigmas with both means over the union
        call switch_membership(.true., .true.)
        call switch_membership(.false., .false.)
        ! 1. bootstrap map: the carried native sums plus the cohort at its final poses, on the stage's sigmas
        call prep_final_rec_cline(params, projfile, cline_refine, .false., cline_rec, initial_map=.true.)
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
            call prep_final_rec_cline(params, projfile, cline_refine, .false., cline_rec, initial_map=.false.)
            call set_addon_rec_cline(cline_rec, iter + 1, l_carry=.true.)
            call cline_rec%set('box_crop', stage_box)
            write(logfhandle,'(A,I0)') '>>> SOLVE3D_ADDON: CARRIED SUMS AT THE STAGE BOX ', stage_box
            call xrec3D%execute(cline_rec)
            call cline_rec%kill
        endif
        call prep_final_rec_cline(params, projfile, cline_refine, .true., cline_rec, initial_map=.false.)
        call set_addon_rec_cline(cline_rec, iter + 1, l_carry=.true.)
        call final_rec_mask_settings(cline_refine, automsk, l_nu_mask)
        if( l_nu_mask ) call cline_rec%set('native_support', params%maxits_rec)
        call reset_final_halfmaps(params%nstates)
        call cline_rec%set('final_halfmaps','yes')
        write(logfhandle,'(A,I0)') '>>> SOLVE3D_ADDON: SHIPPED MAP AND CARRIED SUMS AT THE NATIVE BOX ', ldim(1)
        call xrec3D%execute(cline_rec)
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
        call write_final_rec_outputs(params, spproj, lp_snapshot, params%postprocess == 'yes')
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

        !> a euclid ML-regularized reconstruct3D with the frozen term, and the carried sums
        subroutine set_addon_rec_cline( cline_here, iter_here, l_carry )
            class(cmdline),    intent(inout)        :: cline_here
            integer,           intent(in)           :: iter_here
            logical,           optional, intent(in) :: l_carry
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

    !> one state's final map, FSC and matching mask into the out segment; under a state weight set
    !! with its hard population, applied mass and effective sample size. The mask follows the mask
    !! settings of the refinement command line (final_rec_mask_settings), as the reconstruction did.
    subroutine register_state_map( spproj, cline_refine, state, smpd, box, pop, l_weighted, mass, ess )
        use simple_halfmap_diagnostics, only: read_support_provenance
        type(sp_project), intent(inout) :: spproj
        class(cmdline),   intent(in)    :: cline_refine
        integer,          intent(in)    :: state, box, pop
        real,             intent(in)    :: smpd, mass, ess
        logical,          intent(in)    :: l_weighted
        type(string) :: str_state, vol_name, vol_envmsk, automsk
        integer      :: ldim(3)
        logical      :: l_mask_exists, l_mask_compatible, frozen, constrained, found
        character(len=16) :: support_kind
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
            vol_envmsk = state_envelope_fname('density', state)
            if( automsk == 'nu' .or. automsk == 'order' )then
                call read_support_provenance(vol_name,constrained,found,support_kind=support_kind,frozen=frozen)
                if( frozen )then
                    vol_envmsk = state_envelope_fname(support_kind,state)
                else
                    ! Non-frozen assembly removes the rejected envelope when falling back to density.
                    vol_envmsk = state_envelope_fname(automsk%to_char(),state)
                    if( .not. file_exists(vol_envmsk) ) vol_envmsk = state_envelope_fname('density',state)
                endif
            endif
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

    !> The child command line is built from scratch: only the controls
    !! that define the final reconstruction are copied from params and
    !! from the refinement command line. The mask settings come from the
    !! refinement command line alone (final_rec_mask_settings).
    subroutine prep_final_rec_cline( params, projfile, cline_refine, l_postprocess, child_cline, initial_map )
        class(parameters), intent(in)    :: params
        class(string),     intent(in)    :: projfile
        class(cmdline),    intent(in)    :: cline_refine
        logical,           intent(in)    :: l_postprocess
        class(cmdline),    intent(inout) :: child_cline
        logical,           intent(in)    :: initial_map
        type(string) :: automsk, filt_mode
        integer      :: istate
        logical      :: l_nu_mask
        call final_rec_mask_settings(cline_refine, automsk, l_nu_mask)
        call child_cline%kill
        call child_cline%set('prg',      'reconstruct3D')
        call child_cline%set('mkdir',    'no')
        call child_cline%set('projfile', projfile)
        ! the assembly appends _STATENN and writes the extension-less
        ! resolution document next to rec_final_stateNN.mrc.
        call child_cline%set('outfile', 'RESOLUTION_FINAL.txt')
        call child_cline%set('pgrp',    params%pgrp)
        call child_cline%set('envmsklp', params%envmsklp)
        call child_cline%set('binwidth', params%binwidth)
        ! distributed workers are separate processes, which require nthr on their command line
        if( params%nthr > 1 .or. params%nparts > 1 ) call child_cline%set('nthr', params%nthr)
        if( params%mskdiam > 0. ) call child_cline%set('mskdiam', params%mskdiam)
        if( params%nparts  > 1  ) call child_cline%set('nparts',  params%nparts)
        if( params%nstates > 1  ) call child_cline%set('nstates', params%nstates)
        ! the reconstruction's particle weighting and state restriction follow the refinement
        if( cline_refine%defined('m_estimator') ) &
            &call child_cline%set('m_estimator', cline_refine%get_carg('m_estimator'))
        if( cline_refine%defined('state') ) call child_cline%set('state', cline_refine%get_iarg('state'))
        ! The final reconstruction inherits the last stage's choice of mask.
        if( cline_refine%defined('automsk') ) call child_cline%set('automsk', automsk)
        if( l_nu_mask )then
            ! automsk=nu|order is valid only in an NU filter mode, including
            ! internal final reconstruction and assembly commands.
            call child_cline%set('filt_mode', cline_refine%get_carg('filt_mode'))
            if( cline_refine%defined('nu_msk_sig') ) &
                &call child_cline%set('nu_msk_sig', cline_refine%get_rarg('nu_msk_sig'))
            if( cline_refine%defined('amsklp') ) &
                &call child_cline%set('amsklp', cline_refine%get_rarg('amsklp'))
        endif
        if( initial_map )then
            ! Start on spherical support. The add-on also uses this map for residual matching.
            if( cline_refine%defined('filt_mode') ) &
                &call child_cline%set('filt_mode', cline_refine%get_carg('filt_mode'))
            if( .not. l_nu_mask .and. cline_refine%defined('nu_msk_sig') ) &
                &call child_cline%set('nu_msk_sig', cline_refine%get_rarg('nu_msk_sig'))
        else
            ! The shipped map is the base reconstruction either way; the pass that delivers the displays of an NU
            ! refinement also runs plain NU filtering, for the final NU display and its _nu_locres map. The last
            ! refinement volume at this box is the lag-one reference the solve support derives from.
            if( .not. l_nu_mask )then
                filt_mode = cline_refine%get_carg('filt_mode')
                if( l_postprocess .and. (filt_mode == 'nonuniform' .or. filt_mode == 'nonuniform_lpset') )then
                    call child_cline%set('filt_mode', 'nonuniform')
                else
                    call child_cline%set('filt_mode', 'none')
                endif
            endif
            do istate = 1, params%nstates
                if( file_exists(refine3D_state_vol_fname(istate)) ) &
                    &call child_cline%set('vol'//int2str(istate), refine3D_state_vol_fname(istate))
            enddo
        endif
        if( cline_refine%defined('bfac') ) call child_cline%set('bfac',cline_refine%get_rarg('bfac'))
        if( cline_refine%defined('mirr') ) call child_cline%set('mirr',cline_refine%get_carg('mirr'))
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

    !> The final reconstruction's mask settings, from the command line of the refinement it continues
    !! from alone (under solve3D the last stage's), never from the caller's parameters: automsk (no when
    !! absent) and the NU filter mode required by automsk=nu|order.
    subroutine final_rec_mask_settings( cline_refine, automsk, l_nu_mask )
        class(cmdline), intent(in)  :: cline_refine
        type(string),   intent(out) :: automsk
        logical, optional, intent(out) :: l_nu_mask
        logical :: needs_nu
        automsk = 'no'
        if( cline_refine%defined('automsk') ) automsk = cline_refine%get_carg('automsk')
        needs_nu = automsk == 'nu' .or. automsk == 'order'
        if( needs_nu .and. .not. cline_refine%defined('filt_mode') ) &
            &THROW_HARD('automsk=nu|order needs the refinement filt_mode on its command line; final_rec_mask_settings')
        if( present(l_nu_mask) ) l_nu_mask = needs_nu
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

    !> The add-on's residual sigma pass is a refine3D iteration;
    !! number it beyond the refinement's own iterations so its
    !! iteration files never collide with theirs. The canonical sigma
    !! state is one committed file and carries no iteration number.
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
