!@descr: assembly-owned nonuniform (NU) filtering of one state's half-map pair
! Run by the reconstruction master: bank from the base pair with the ML pair as optional
! auxiliary member (setup_nu_dmats), the automsk background (density, or valid NU evidence for automsk=nu),
! _nu_filt references, _nu_locres, and the handoff (finest bank member). Contract: doc/policies/NU/nonuniform_filtering_policy.md.
module simple_nu_state_filter
use simple_core_module_api
use simple_defs_automask,     only: ORDER_ENVMASK_FBODY
use simple_image,            only: image
use simple_image_msk,        only: image_msk
use simple_parameters,       only: parameters
use simple_string_utils,     only: fmt_dec, log_item
use simple_nu_filter,        only: setup_nu_dmats, optimize_nu_cutoff_finds, nu_filter_vols, &
    &cleanup_nu_filter, print_nu_filtmap_lowpass_stats, analyze_filtmap_neighbor_continuity, &
    &NU_DEV_OUTPUT, get_nu_filtmap_finest_selected_lp, NU_ALIGN_LP_MIN_SIGNAL_PCT, &
    &get_nu_filter_bank_finest_lp, nu_display_field, nu_display_maps, &
    &write_nu_local_resolution_map, write_nu_evidence_envmask, &
    &set_nu_evidence_null_shell, set_nu_solvent_envelope, get_nu_filter_timings, &
    &nu_order_stats, make_nu_order_mask, report_nu_order_mask
implicit none

public :: nonuniform_filter_state, nu_state_filter_timings, nu_aux_member, nu_iteration_display
private
#include "simple_local_flags.inc"

! Display request for this scored bank and its prior-free half pair.
type nu_iteration_display
    real, allocatable :: fsc(:)
    type(string) :: stem
    logical :: explicit_bfac = .false., mirror = .false., current_density = .false.
    logical :: classical = .true. !< also write the classical display when the NU display is eligible
end type nu_iteration_display

type nu_state_filter_timings
    real(timer_int_kind) :: envmask   = 0.
    real(timer_int_kind) :: filter    = 0.
    ! the filter's own split (simple_nu_filter, get_nu_filter_timings)
    real(timer_int_kind) :: filtering  = 0.
    real(timer_int_kind) :: objective  = 0.
    real(timer_int_kind) :: optimise   = 0.
    real(timer_int_kind) :: opt_levels = 0.  !< of optimise: the level smoothings and comparisons
    real(timer_int_kind) :: opt_potts  = 0.  !< of optimise: the ordered-label Potts sweeps
    real(timer_int_kind) :: compose    = 0.
end type nu_state_filter_timings

contains

    !> The ML-regularized pair is offered as the auxiliary member whenever ml_reg=yes;
    !! setup_nu_dmats decides whether it joins the bank.
    pure logical function nu_aux_member( params ) result( l_use_aux )
        class(parameters), intent(in) :: params
        l_use_aux = params%l_ml_reg
    end function nu_aux_member

    !> NU competition for one state on the base pair; the base and ML pairs are both killed here, the ML pair
    !! offered to the bank only when l_use_aux. res0143 caps the bank and is the auxiliary's resolution;
    !! align_lp = finest bank member.
    subroutine nonuniform_filter_state( params, state, vol_base_even, vol_base_odd, &
        &vol_aux_even, vol_aux_odd, l_use_aux, res0143, res05, volname, eonames, align_lp, timings, &
        &base_support, l_base_constrained, support_out, support_kind, use_final_support, display, shipped )
        use simple_vol_pproc_policy, only: display_needs_envelope, nu_display_bfac, weight_nu_average, &
            &write_nu_display, write_classical_display, remove_display_products
        class(parameters),             intent(in)              :: params
        integer,                       intent(in)              :: state
        type(image),                   intent(inout)           :: vol_base_even, vol_base_odd
        type(image),                   intent(inout)           :: vol_aux_even, vol_aux_odd
        logical,                       intent(in)              :: l_use_aux
        real,                          intent(in)              :: res0143, res05
        class(string),                 optional, intent(in)    :: volname, eonames(2)
        real,                          optional, intent(out)   :: align_lp
        type(nu_state_filter_timings), optional, intent(inout) :: timings
        class(image),                  optional, intent(in)    :: base_support       !< the support that constrained the base pair (PCG)
        logical,                       optional, intent(in)    :: l_base_constrained !< the base pair was solved on base_support, not the sphere
        type(image_msk),               optional, intent(inout) :: support_out       !< only derive the native final solve support
        character(len=*),              optional, intent(out)   :: support_kind
        logical,                       optional, intent(in)    :: use_final_support !< filter the shipped pair with its frozen solve mask
        type(nu_iteration_display),    optional, intent(in)    :: display
        class(image),                  optional, intent(in)    :: shipped
        type(nu_display_field)   :: display_field
        type(image), allocatable :: nu_aux_even(:), nu_aux_odd(:)
        type(image)              :: vol_even_nu, vol_odd_nu, vol_base_avg, envelope_core, envelope_dilated, order_mask
        type(image_msk)          :: density_envelope, active_envelope, fit_envelope
        type(string)             :: nu_envmask_file, order_mask_file, bfac_source
        type(nu_order_stats)     :: order_stats
        integer(timer_int_kind)  :: t_filter, t_envmask
        real                     :: aux_resolution, bank_cap_res, display_bfac
        logical                  :: l_constrained, l_nu_envelope_valid, l_fixed, need_display_envelope
        if( .not. present(support_out) )then
            if( .not. (present(volname) .and. present(eonames) .and. present(align_lp)) ) &
                &THROW_HARD('NU reference output requires volume names and a low-pass handoff')
        endif
        if( present(align_lp) ) align_lp = 0.
        need_display_envelope = .false.
        if( present(display) ) need_display_envelope = display_needs_envelope(display%explicit_bfac, params%bfac, res0143, .true.)
        l_fixed = .false.
        if( present(use_final_support) ) l_fixed = use_final_support
        if( present(support_kind) ) support_kind = 'density'
        l_nu_envelope_valid = .false.
        if( L_BENCH_GLOB ) t_filter = tic()
        l_constrained = .false.
        if( present(l_base_constrained) ) l_constrained = l_base_constrained
        if( (l_constrained .or. l_fixed) .and. .not. present(base_support) ) &
            &THROW_HARD('an envelope-constrained base pair must be accompanied by its base support; nonuniform_filter_state')
        if( l_fixed )then
            ! Use exactly the envelope installed in final PCG. Order uses the density
            ! skirt of the same native bootstrap to set its reference background.
            call active_envelope%copy(base_support)
            if( trim(params%automsk) == 'order' )then
                call density_envelope%new(vol_base_even%get_ldim(), vol_base_even%get_smpd())
                call density_envelope%read(string(AUTOMASK_FBODY//int2str_pad(state,2)//MRC_EXT))
            endif
        else if( trim(params%automsk).ne.'no' )then
            ! conservative density envelope of the base pair (automask3D at envmsklp), built before setup
            ! consumes the pair; the core/dilated intermediates are kept only for the Euclidean null shell
            call vol_base_avg%copy(vol_base_even)
            call vol_base_avg%add(vol_base_odd)
            call vol_base_avg%mul(0.5)
            if( l_constrained .or. trim(params%automsk) == 'order' )then
                call density_envelope%automask3D(params, vol_base_avg, .false., lp_override=params%envmsklp, &
                    &l_report=.false., core=envelope_core, dilated=envelope_dilated)
            else
                call density_envelope%automask3D(params, vol_base_avg, .false., lp_override=params%envmsklp, &
                    &l_report=.false.)
            endif
            if( .not. need_display_envelope ) call vol_base_avg%kill
            call density_envelope%write(string(AUTOMASK_FBODY//int2str_pad(state,2)//MRC_EXT), del_if_exists=.true.)
        endif
        ! candidate bank from the base pair (the static ladder cut at
        ! fsc/NU_BANK_FSC_HEADROOM); the ML pair carries its FSC=0.143
        ! resolution and joins beside the finest rung once that is at or
        ! beyond it (setup_nu_dmats, one rule for every workflow)
        bank_cap_res = res0143
        if( l_use_aux )then
            allocate(nu_aux_even(1), nu_aux_odd(1))
            call nu_aux_even(1)%copy(vol_aux_even)
            call nu_aux_odd(1)%copy(vol_aux_odd)
            aux_resolution = res0143
            call setup_nu_dmats(vol_base_even, vol_base_odd, params%mskdiam, [aux_resolution], &
                &nu_aux_even, nu_aux_odd, fsc_res=bank_cap_res)
        else
            call setup_nu_dmats(vol_base_even, vol_base_odd, params%mskdiam, [real ::], &
                &fsc_res=bank_cap_res)
        endif
        if( l_fixed )then
            if( trim(params%automsk) == 'order' )then
                call set_nu_solvent_envelope(density_envelope, source='density_envelope')
            else
                call set_nu_solvent_envelope(active_envelope, source='final_pcg_support')
            endif
        else if( trim(params%automsk).ne.'no' )then
            ! evidence envelope from the live unaries: background and reference mask under automsk=nu when
            ! valid (density fallback); its file stays only when it is the mask in force; null regime per
            ! set_nu_evidence_null_shell
            if( L_BENCH_GLOB ) t_envmask = tic()
            if( l_constrained ) call set_nu_evidence_null_shell(density_envelope, envelope_core, envelope_dilated, base_support)
            nu_envmask_file = string(NU_ENVMASK_FBODY)//int2str_pad(state,2)//string(MRC_EXT)
            call write_nu_evidence_envmask(params%nu_msk_sig, params%amsklp, vol_base_even%get_smpd(), &
                &state, nu_envmask_file, mask_out=active_envelope, l_valid=l_nu_envelope_valid)
            if( trim(params%automsk) == 'nu' .and. l_nu_envelope_valid )then
                if( present(support_kind) ) support_kind = 'nu'
                call set_nu_solvent_envelope(active_envelope, source='nu_evidence_envelope')
                write(logfhandle,'(A,I0)') &
                    &'>>> NU BACKGROUND: COARSEST CANDIDATE OUTSIDE THE NU EVIDENCE ENVELOPE, STATE ', state
            else
                if( file_exists(nu_envmask_file) ) call del_file(nu_envmask_file)
                if( trim(params%automsk) == 'nu' )then
                    write(logfhandle,'(A,I0,A)') '>>> NU BACKGROUND: STATE ', state, &
                        &', NU evidence envelope unavailable or invalid; using density fallback'
                endif
                call active_envelope%copy(density_envelope)
                call set_nu_solvent_envelope(active_envelope, source='density_envelope')
                write(logfhandle,'(A,I0)') &
                    &'>>> NU BACKGROUND: COARSEST CANDIDATE OUTSIDE THE DENSITY ENVELOPE, STATE ', state
            endif
            call nu_envmask_file%kill
            if( l_constrained .and. trim(params%automsk) /= 'order' )then
                call envelope_core%kill
                call envelope_dilated%kill
            endif
            if( L_BENCH_GLOB .and. present(timings) ) timings%envmask = timings%envmask + toc(t_envmask)
        endif
        ! the auxiliary inputs are copied into the bank; release them
        call cleanup_nu_aux_images()
        call vol_aux_even%kill
        call vol_aux_odd%kill
        if( present(support_out) .and. params%automsk == 'nu' )then
            ! Evidence uses the bank's unaries, before label optimization or map composition.
            call support_out%copy(active_envelope)
            call vol_base_even%kill
            call vol_base_odd%kill
            call active_envelope%kill_bimg
            call density_envelope%kill_bimg
            call cleanup_nu_filter()
            return
        endif
        if( present(display) )then
            if( need_display_envelope .and. (l_fixed .or. params%automsk == 'no') )then
                call vol_base_avg%copy(vol_base_even)
                call vol_base_avg%add(vol_base_odd)
                call vol_base_avg%mul(0.5)
                call fit_envelope%automask3D(params,vol_base_avg,.false.,lp_override=params%envmsklp,l_report=.false.)
                call select_display(fit_envelope)
                call fit_envelope%kill_bimg
            else
                call select_display(density_envelope)
            endif
        else
            call optimize_nu_cutoff_finds()
        endif
        call nu_filter_vols(vol_even_nu, vol_odd_nu, vol_base_even, vol_base_odd)
        ! the base pair is filtered again by the composition: released only now
        call vol_base_even%kill
        call vol_base_odd%kill
        if( trim(params%automsk).ne.'no' )then
            ! The _nu_filt matching references carry the active envelope. In
            ! nu mode this is the current evidence mask, with density fallback.
            if( l_fixed .and. params%automsk == 'order' )then
                call vol_even_nu%zero_env_background(density_envelope)
                call vol_odd_nu%zero_env_background(density_envelope)
                call vol_even_nu%mul(active_envelope)
                call vol_odd_nu%mul(active_envelope)
            else if( trim(params%automsk) == 'order' )then
                ! The skirt median comes from density, before the order factor is applied.
                call vol_even_nu%zero_env_background(density_envelope)
                call vol_odd_nu%zero_env_background(density_envelope)
                call make_nu_order_mask(envelope_core, vol_even_nu, vol_odd_nu, res05, params%amsklp, &
                    &order_mask, order_stats)
                order_mask_file = string(ORDER_ENVMASK_FBODY)//int2str_pad(state,2)//string(MRC_EXT)
                if( order_stats%l_off )then
                    if( present(support_out) ) call support_out%copy(density_envelope)
                    if( file_exists(order_mask_file) ) call del_file(order_mask_file)
                    call vol_even_nu%mul(density_envelope)
                    call vol_odd_nu%mul(density_envelope)
                else
                    call order_mask%mul(density_envelope)
                    if( present(display) ) call active_envelope%copy(order_mask)
                    if( present(support_out) ) call support_out%copy(order_mask)
                    if( present(support_kind) ) support_kind = 'order'
                    call order_mask%write(order_mask_file, del_if_exists=.true.)
                    ! distributed workers read it through the matcher fallback
                    call wait_for_closure(order_mask_file)
                    call vol_even_nu%mul(order_mask)
                    call vol_odd_nu%mul(order_mask)
                endif
                call report_nu_order_mask(state, order_stats)
                call order_mask_file%kill
                call order_mask%kill
                call envelope_core%kill
                call envelope_dilated%kill
            else
                call active_envelope%apply_3Dmask(vol_even_nu)
                call active_envelope%apply_3Dmask(vol_odd_nu)
            endif
            if( .not. present(display) )then
                call active_envelope%kill_bimg
                call density_envelope%kill_bimg
            endif
            if( .not. l_fixed .and. trim(params%automsk) /= 'order' )then
                write(logfhandle,'(A,I0,A,A)') '>>> NU REFERENCES: STATE ', state, ', MULTIPLIED BY THE ', &
                    &merge('NU EVIDENCE ENVELOPE', 'DENSITY ENVELOPE    ', &
                        &trim(params%automsk) == 'nu' .and. l_nu_envelope_valid)
            endif
        endif
        if( .not. present(support_out) )then
            call print_nu_filtmap_lowpass_stats()
            if( NU_DEV_OUTPUT .and. params%part == 1 ) call analyze_filtmap_neighbor_continuity()
            call write_nonuniform_outputs()
            call record_nu_alignment_lowpass_limit()
        endif
        call vol_even_nu%kill
        call vol_odd_nu%kill
        if( present(display) ) call write_iteration_display()
        if( L_BENCH_GLOB .and. present(timings) ) call add_filter_split()
        call cleanup_nu_filter()
        if( L_BENCH_GLOB .and. present(timings) ) timings%filter = timings%filter + toc(t_filter)

    contains

        subroutine select_display(envelope)
            class(image_msk), intent(inout) :: envelope
            bfac_source = 'command line'
            display_bfac = params%bfac
            if( .not. display%explicit_bfac ) display_bfac = nu_display_bfac(vol_base_avg,envelope,res0143,bfac_source)
            if( display_bfac == 0. )then
                call vol_base_avg%kill
                call optimize_nu_cutoff_finds()
            else
                call weight_nu_average(vol_base_avg,display%fsc,res0143,display_bfac)
                call optimize_nu_cutoff_finds(display_field,envelope)
            endif
        end subroutine select_display

        subroutine write_iteration_display()
            type(image) :: density
            logical :: current_skirt
            if( display%classical .or. display_bfac == 0. )then
                if( .not. present(shipped) ) THROW_HARD('classical display needs its shipped map')
                current_skirt = display%current_density .and. (params%automsk == 'density' .or. params%automsk == 'order' &
                    &.or. (params%automsk == 'nu' .and. .not. l_nu_envelope_valid))
                if( current_skirt .and. params%automsk == 'order' )then
                    call write_classical_display(display%stem,shipped,res0143,display_bfac,params%l_ml_reg,display%mirror, &
                        &active_envelope,.false.,density_envelope,display%fsc,write_lp=.false.)
                else
                    call write_classical_display(display%stem,shipped,res0143,display_bfac,params%l_ml_reg,display%mirror, &
                        &active_envelope,l_fixed .or. current_skirt,fsc=display%fsc,write_lp=.false.)
                endif
            endif
            if( display_bfac == 0. )then
                call remove_display_products(display%stem,nu_only=.true.)
                write(logfhandle,'(A)') log_item('NU DISPLAY',display%stem%to_char()//' skipped: B=0 ('//bfac_source%to_char()//')')
            else
                call nu_display_maps(display_field, vol_base_avg, density)
                call vol_base_avg%kill
                call write_nu_display(display%stem,density,active_envelope,l_fixed,display%mirror)
                call density%kill
                write(logfhandle,'(A)') log_item('NU DISPLAY','reused static winners for '//display%stem%to_char()// &
                    &', B-factor '//fmt_dec(display_bfac,2)//' A^2 ('//bfac_source%to_char()//')')
            endif
            call active_envelope%kill_bimg
            call density_envelope%kill_bimg
        end subroutine write_iteration_display

        subroutine add_filter_split()
            real(timer_int_kind) :: filtering, objective, optimise, compose, opt_levels, opt_potts
            call get_nu_filter_timings(filtering, objective, optimise, compose, opt_levels, opt_potts)
            timings%filtering  = timings%filtering  + filtering
            timings%objective  = timings%objective  + objective
            timings%optimise   = timings%optimise   + optimise
            timings%opt_levels = timings%opt_levels + opt_levels
            timings%opt_potts  = timings%opt_potts  + opt_potts
            timings%compose   = timings%compose   + compose
        end subroutine add_filter_split

        subroutine write_nonuniform_outputs()
            type(string) :: eonames_nu(2), volname_nu, locres_name
            eonames_nu(1) = add2fbody(eonames(1), MRC_EXT, NUFILT_SUFFIX)
            eonames_nu(2) = add2fbody(eonames(2), MRC_EXT, NUFILT_SUFFIX)
            volname_nu    = add2fbody(volname,    MRC_EXT, NUFILT_SUFFIX)
            locres_name   = add2fbody(volname,    MRC_EXT, NULOCRES_SUFFIX)
            call vol_even_nu%write(eonames_nu(1), del_if_exists=.true.)
            call vol_odd_nu%write(eonames_nu(2), del_if_exists=.true.)
            call vol_even_nu%add(vol_odd_nu)
            call vol_even_nu%mul(0.5)
            call vol_even_nu%write(volname_nu, del_if_exists=.true.)
            call write_nu_local_resolution_map(locres_name)
            call wait_for_closure(volname_nu)
            call wait_for_closure(locres_name)
            call eonames_nu(1)%kill
            call eonames_nu(2)%kill
            call volname_nu%kill
            call locres_name%kill
        end subroutine write_nonuniform_outputs

        subroutine record_nu_alignment_lowpass_limit()
            real                          :: raw_lp, populated_lp
            integer                       :: n_signal
            character(len=:), allocatable :: label
            ! handoff = finest bank member, independent of which labels won voxels; the population statistics
            ! are diagnostics (doc/policies/NU/nonuniform_filtering_policy.md section 12)
            align_lp     = get_nu_filter_bank_finest_lp()
            raw_lp       = get_nu_filtmap_finest_selected_lp(min_assigned_pct=0.)
            populated_lp = get_nu_filtmap_finest_selected_lp(min_assigned_pct=0., &
                &min_signal_pct=NU_ALIGN_LP_MIN_SIGNAL_PCT, n_signal=n_signal)
            if( params%part == 1 )then
                label = 'NU HANDOFF'
                if( params%nstates > 1 ) label = 'NU HANDOFF (STATE '//int2str(state)//')'
                write(logfhandle,'(A)') log_item(label, fmt_dec(align_lp, 2)//' A (finest bank member; finest label '//&
                    &'with 1% of signal '//fmt_dec(populated_lp, 2)//' A, raw finest label '//fmt_dec(raw_lp, 2)//' A)')
            endif
        end subroutine record_nu_alignment_lowpass_limit

        subroutine cleanup_nu_aux_images()
            integer :: i
            if( allocated(nu_aux_even) )then
                do i = 1, size(nu_aux_even)
                    call nu_aux_even(i)%kill
                enddo
                deallocate(nu_aux_even)
            endif
            if( allocated(nu_aux_odd) )then
                do i = 1, size(nu_aux_odd)
                    call nu_aux_odd(i)%kill
                enddo
                deallocate(nu_aux_odd)
            endif
        end subroutine cleanup_nu_aux_images

    end subroutine nonuniform_filter_state

end module simple_nu_state_filter
