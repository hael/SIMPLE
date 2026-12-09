!@descr: assembly-owned nonuniform (NU) filtering of one state's half-map pair
! Run by the reconstruction master: bank from the base pair with the ML pair as optional
! auxiliary member (setup_nu_dmats), _nu_filt references, _nu_locres, and the handoff
! (finest bank member).
module simple_nu_state_filter
use simple_core_module_api
use simple_image,        only: image
use simple_parameters,   only: parameters
use simple_string_utils, only: fmt_dec, log_item
use simple_nu_filter,    only: setup_nu_dmats, optimize_nu_cutoff_finds, nu_filter_vols, &
    &cleanup_nu_filter, print_nu_filtmap_lowpass_stats, analyze_filtmap_neighbor_continuity, &
    &NU_DEV_OUTPUT, get_nu_filtmap_finest_selected_lp, NU_ALIGN_LP_MIN_POPULATED_PCT, &
    &get_nu_filter_bank_finest_lp, write_nu_local_resolution_map, get_nu_filter_timings
implicit none

public :: nonuniform_filter_state, nu_state_filter_timings, nu_aux_member
private
#include "simple_local_flags.inc"

type nu_state_filter_timings
    real(timer_int_kind) :: filter     = 0.
    ! the filter's own split (simple_nu_filter, get_nu_filter_timings)
    real(timer_int_kind) :: filtering  = 0.
    real(timer_int_kind) :: objective  = 0.
    real(timer_int_kind) :: optimise   = 0.
    real(timer_int_kind) :: opt_levels = 0. !< of optimise: the level smoothings and comparisons
    real(timer_int_kind) :: opt_potts  = 0. !< of optimise: the ordered-label Potts sweeps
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
        &vol_aux_even, vol_aux_odd, l_use_aux, res0143, volname, eonames, align_lp, timings )
        class(parameters),                       intent(in)    :: params
        integer,                                 intent(in)    :: state
        type(image),                             intent(inout) :: vol_base_even, vol_base_odd
        type(image),                             intent(inout) :: vol_aux_even, vol_aux_odd
        logical,                                 intent(in)    :: l_use_aux
        real,                                    intent(in)    :: res0143
        class(string),                           intent(in)    :: volname, eonames(2)
        real,                                    intent(out)   :: align_lp
        type(nu_state_filter_timings), optional, intent(inout) :: timings
        type(image), allocatable :: nu_aux_even(:), nu_aux_odd(:)
        type(image)             :: vol_even_nu, vol_odd_nu
        integer(timer_int_kind) :: t_filter
        align_lp = 0.
        if( L_BENCH_GLOB ) t_filter = tic()
        ! candidate bank from the base pair (the static ladder cut at
        ! fsc/NU_BANK_FSC_HEADROOM); the ML pair carries its FSC=0.143
        ! resolution and joins beside the finest rung once that is at or
        ! beyond it (setup_nu_dmats, one rule for every workflow)
        if( l_use_aux )then
            allocate(nu_aux_even(1), nu_aux_odd(1))
            call nu_aux_even(1)%copy(vol_aux_even)
            call nu_aux_odd(1)%copy(vol_aux_odd)
            call setup_nu_dmats(vol_base_even, vol_base_odd, params%mskdiam, [res0143], &
                &nu_aux_even, nu_aux_odd, fsc_res=res0143)
        else
            call setup_nu_dmats(vol_base_even, vol_base_odd, params%mskdiam, [real ::], &
                &fsc_res=res0143)
        endif
        ! the auxiliary inputs are copied into the bank; release them
        call cleanup_nu_aux_images()
        call vol_aux_even%kill
        call vol_aux_odd%kill
        call optimize_nu_cutoff_finds()
        call nu_filter_vols(vol_even_nu, vol_odd_nu, vol_base_even, vol_base_odd)
        ! the base pair is filtered again by the composition: released only now
        call vol_base_even%kill
        call vol_base_odd%kill
        call print_nu_filtmap_lowpass_stats()
        if( NU_DEV_OUTPUT .and. params%part == 1 ) call analyze_filtmap_neighbor_continuity()
        call write_nonuniform_outputs()
        call record_nu_alignment_lowpass_limit()
        call vol_even_nu%kill
        call vol_odd_nu%kill
        if( L_BENCH_GLOB .and. present(timings) ) call add_filter_split()
        call cleanup_nu_filter()
        if( L_BENCH_GLOB .and. present(timings) ) timings%filter = timings%filter + toc(t_filter)

    contains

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
            character(len=:), allocatable :: label
            real :: raw_lp, populated_lp
            ! handoff = finest bank member, independent of which labels won voxels; the population statistics
            ! are diagnostics
            align_lp     = get_nu_filter_bank_finest_lp()
            raw_lp       = get_nu_filtmap_finest_selected_lp(min_assigned_pct=0.)
            populated_lp = get_nu_filtmap_finest_selected_lp(min_assigned_pct=NU_ALIGN_LP_MIN_POPULATED_PCT)
            if( params%part == 1 )then
                label = 'NU HANDOFF'
                if( params%nstates > 1 ) label = 'NU HANDOFF (STATE '//int2str(state)//')'
                write(logfhandle,'(A)') log_item(label, fmt_dec(align_lp, 2)//' A (finest bank member; finest label '//&
                    &'with 1% of the voxels '//fmt_dec(populated_lp, 2)//' A, raw finest label '//fmt_dec(raw_lp, 2)//' A)')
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
