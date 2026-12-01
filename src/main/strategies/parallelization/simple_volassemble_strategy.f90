!@descr: volume assembly: restores the even, odd and merged state volumes from partial reconstructions
module simple_volassemble_strategy
use simple_core_module_api
use simple_builder,         only: builder
use simple_cmdline,         only: cmdline
use simple_parameters,      only: parameters
use simple_image,           only: image
use simple_refine3D_fnames, only: refine3D_partial_rec_fbody, refine3D_resolution_txt_fbody, &
    &refine3D_state_halfvol_fname, refine3D_state_vol_fname, refine3D_fsc_fname, &
    &refine3D_trail_rec_fbody, refine3D_trail_rec_fname, &
    &refine3D_trail_rho_fname, refine3D_trail_manifest_fname
use simple_frozen_accum,    only: frozen_accum
use simple_oris,            only: population_blend_weights
use simple_trail_chain_manifest, only: trail_chain_manifest, TRAIL_MANIFEST_OK, TRAIL_MANIFEST_MISSING
use simple_state_weight_set,     only: state_weight_set
use simple_fileio,               only: fname_size
use simple_refine3D_provenance,  only: begin_reference_set, publish_reference_set, publish_reuse_provenance
implicit none
private
public :: run_volassemble, volassemble_exec, filter_pcg_nonuniform_maps
#include "simple_local_flags.inc"

type :: restore_timings_t
    real(timer_int_kind) :: reduce_partials                = 0.
    real(timer_int_kind) :: sum_eos                        = 0.
    real(timer_int_kind) :: restore_eos_and_write_fsc      = 0.
    real(timer_int_kind) :: restore_merged_volume          = 0.
    real(timer_int_kind) :: trail_blend_accums             = 0.
end type restore_timings_t

! trailing-chain populations of one state handed to restore_state_from_parts; masses are the applied
! state weights summed over the rows (their counts under hard labels)
integer, parameter :: TC_NREP    = 1  ! N: mass of the active, updated rows (the population the blend represents)
integer, parameter :: TC_NSMP    = 2  ! n: mass of the rows of the current sample
integer, parameter :: TC_NNEW    = 3  ! first-time rows of the current sample (updatecnt = 1), a count
integer, parameter :: TC_NSEED   = 4  ! mass of the rows a full reconstruction contains (sample4rec), a seed's population
integer, parameter :: TC_NCREP   = 5  ! contributors (rows with weight) behind TC_NREP
integer, parameter :: TC_NCSEED  = 6  ! contributors behind TC_NSEED
integer, parameter :: TC_N       = 6

contains

    !> Reduce one state's Cartesian partial reconstructions and restore dense even, odd and merged
    !> volumes. Under NU, vol_nu_base_* and (ml_reg + static aux) vol_nu_aux_* hold the NU inputs before
    !> even/odd low-resolution insertion.
    !> l_carry_forward returns true when a trailing state has no sample, no chain and a previous volume in
    !> the directory: nothing is restored or written, and the caller carries that volume forward.
    subroutine restore_state_from_parts( params, build, cline, even_rec, odd_rec, read_even_rec, read_odd_rec, &
        &sum_rec, state, numlen_part, &
        &update_frac_trail_rec, realized_update_frac, trail_counts, wset_id, l_floor_rho, l_carry_forward, &
        &vol_nu_base_even, vol_nu_base_odd, vol_nu_aux_even, vol_nu_aux_odd, &
        &volname, eonames, res05, res0143, cfar, timings, frozen_rec, frozen_seed, frozen_carry )
        use simple_reconstructor,       only: reconstructor, gridding_half_restore, RHO_HDR_BYTES, read_rho_header
        use simple_halfmap_diagnostics, only: halfmap_diagnostics_result, evaluate_halfmap_pair, &
            &write_halfmap_diagnostics, write_support_provenance
        type(parameters),        intent(in)           :: params
        type(builder),           intent(inout)        :: build
        class(cmdline),          intent(in)           :: cline
        type(reconstructor),     intent(inout)        :: even_rec, odd_rec, read_even_rec, read_odd_rec, sum_rec
        integer,                 intent(in)           :: state, numlen_part
        real,                    intent(in)           :: update_frac_trail_rec !< applied map-update weight u (ufrac_trec override or realized)
        real,                    intent(in)           :: realized_update_frac  !< realized fraction f that produced the current partials
        real,                    intent(in)           :: trail_counts(TC_N)    !< TC_* populations of this state
        integer(kind=8),         intent(in)           :: wset_id(2)            !< state weight set identity (0 under hard labels)
        logical,                 intent(in)           :: l_floor_rho           !< fractional weights: shell-floor the densities (D4)
        logical,                 intent(out)          :: l_carry_forward       !< no sample and no chain: carry the previous volume
        type(image),             intent(inout)        :: vol_nu_base_even, vol_nu_base_odd
        type(image),             intent(inout)        :: vol_nu_aux_even, vol_nu_aux_odd
        type(string),            intent(inout)        :: volname, eonames(2)
        real,                    intent(out)          :: res05, res0143, cfar
        type(restore_timings_t), intent(inout)        :: timings
        type(frozen_accum),      optional, intent(in) :: frozen_rec            !< add-on consumer: frozen term summed into the union
        type(frozen_accum),      optional, intent(in) :: frozen_seed           !< add-on producer: publish these accumulators as the frozen set
        type(frozen_accum),      optional, intent(in) :: frozen_carry          !< add-on carrier: publish the union's sums (cohort + frozen term)
        type(string)                     :: fsc_txt_file, trail_fbody
        character(len=:), allocatable    :: errmsg
        type(halfmap_diagnostics_result) :: pair_diagnostics
        real                             :: weight_prev, trail_chain_mrep, trail_mrep_new
        integer                          :: trail_chain_gen, trail_ncontrib
        logical                          :: l_trail_chain
        integer(timer_int_kind)          :: t_reduce_partials, t_restore_eos, t_restore_merged, t_sum_eos
        integer(timer_int_kind)          :: t_trail_blend
        l_carry_forward = .false.
        call reduce_partials()
        call set_state_filenames()
        ! Trailing blends the e/o accumulators (sums + densities) before any restoration. With no chain
        ! yet, the chain is seeded from the current sample at full mass and this iteration restores the
        ! current sample alone; restored (finished) half maps are never blended.
        call blend_trailing_accumulators()
        if( l_carry_forward )then
            call cleanup_restore_state()
            return
        endif
        ! solve3D_addon: frozen accumulators join after the cohort chain is written and before any
        ! restoration or prior, so FSC, regularization and NU describe the union, the chain the cohort
        call add_frozen_accumulators()
        ! solve3D_addon carried sums: the union's raw sums, before any restoration, for the next add-on
        if( present(frozen_carry) ) call frozen_carry%write_gridding_set(state, even_rec, odd_rec)
        call sum_eos_before_density_correction_if_needed()
        ! fractional state weights leave shells sparsely sampled: floor the half densities (never on hard runs)
        if( l_floor_rho )then
            call even_rec%floor_rho_shellwise
            call odd_rec%floor_rho_shellwise
        endif
        if( params%oritype == 'ptcl3D' ) call begin_reference_set(volname)
        call restore_eos_and_write_fsc()
        call sum_eos_after_density_correction_if_needed()
        call restore_merged_volume()
        ! Record the shipped soft-sphere support (msk_crop) and whether the ML prior shrank the map,
        ! so postprocess neither masks nor FSC-weights it again.
        if( params%l_ml_reg )then
            call write_support_provenance(volname, .false., 'gridding_regularized')
        else
            call write_support_provenance(volname, .false., 'gridding')
        endif
        call cleanup_restore_state()

    contains

        subroutine reduce_partials()
            integer :: part
            if( L_BENCH_GLOB ) t_reduce_partials = tic()
            call even_rec%reset
            call odd_rec%reset
            do part = 1, params%nparts
                call read_gridding_pair_accumulators(params, read_even_rec, read_odd_rec, &
                    &refine3D_partial_rec_fbody(state, part, numlen_part))
                call even_rec%sum_reduce(read_even_rec)
                call odd_rec%sum_reduce(read_odd_rec)
            enddo
            if( L_BENCH_GLOB ) timings%reduce_partials = timings%reduce_partials + toc(t_reduce_partials)
        end subroutine reduce_partials

        subroutine set_state_filenames()
            volname    = refine3D_state_vol_fname(state)
            eonames(1) = refine3D_state_halfvol_fname(state, 'even')
            eonames(2) = refine3D_state_halfvol_fname(state, 'odd')
        end subroutine set_state_filenames

        subroutine blend_trailing_accumulators()
            real :: cur_scale, mnew
            l_trail_chain    = .false.
            trail_chain_gen  = 0
            trail_chain_mrep = 0.
            trail_fbody      = refine3D_trail_rec_fbody(state)
            if( .not. params%l_trail_rec )then
                if( present(frozen_seed) )then
                    ! solve3D_addon producer: the frozen particles' full
                    ! accumulators at this reconstruction's box
                    call frozen_seed%write_gridding_set(state, even_rec, odd_rec)
                    return
                endif
                ! Full-reconstruction producer contract: a stage-boundary
                ! reconstruct3D can seed the chain with full-dataset weight via
                ! the internal trail_seed handshake, so the consuming trailing
                ! stage starts from complete statistics instead of warming up.
                ! The seed represents the rows the full reconstruction contains.
                if( cline%defined('trail_seed') )then
                    if( cline%get_carg('trail_seed') .eq. 'yes' )then
                        trail_mrep_new  = trail_counts(TC_NSEED)
                        trail_ncontrib  = nint(trail_counts(TC_NCSEED))
                        call write_trail_chain_set()
                        write(logfhandle,'(A,I0,A,F12.2)') &
                            &'>>> VOLASSEMBLE: WROTE FULL-WEIGHT TRAILING CHAIN SEED, STATE ', state, &
                            &', REPRESENTED POPULATION ', trail_counts(TC_NSEED)
                    endif
                endif
                return
            endif
            l_trail_chain = validate_trail_chain()
            if( present(frozen_rec) )then
                ! add-on mode never seeds from its cohort sample: the stage
                ! boundary seeds the cohort chain before the first trailing
                ! stage
                if( .not. l_trail_chain ) THROW_HARD('solve3D_addon trailing assembly requires a seeded cohort chain')
                if( realized_update_frac < 0.001 )then
                    ! no cohort sample for this state: the chain carries
                    ! unchanged (weight zero on the current sample) and the
                    ! union is F + chain
                    call read_gridding_pair_accumulators(params, even_rec, odd_rec, trail_fbody, required=.true.)
                    write(logfhandle,'(A,I0,A)') '>>> VOLASSEMBLE: STATE ', state, &
                        &' HAS NO COHORT SAMPLE; COHORT CHAIN CARRIED UNCHANGED'
                    return
                endif
            endif
            if( realized_update_frac < 0.001 )then
                ! nothing meaningful was sampled for this state: with a chain, the
                ! chain carries unchanged (weight zero on the current sample) and
                ! this iteration is restored from it; without one, the previous
                ! volume of this directory is carried forward. With neither there
                ! is nothing to restore or carry: a map of the sample alone would
                ! be degenerate, and the previous maps are never read for trailing.
                if( l_trail_chain )then
                    call read_gridding_pair_accumulators(params, even_rec, odd_rec, trail_fbody, required=.true.)
                    write(logfhandle,'(A,I0,A)') '>>> VOLASSEMBLE: STATE ', state, &
                        &' HAS NO SAMPLE; TRAILING CHAIN CARRIED UNCHANGED'
                else if( previous_state_volume_exists() )then
                    l_carry_forward = .true.
                    write(logfhandle,'(A,I0,A)') '>>> VOLASSEMBLE: STATE ', state, &
                        &' HAS NO SAMPLE AND NO TRAILING CHAIN; CARRYING PREVIOUS VOLUME FORWARD'
                else
                    errmsg = 'state '//int2str(state)//': realized update fraction below 0.001, no trailing '// &
                        &'chain and no previous volume in this directory; nothing to restore (raise update_frac)'
                    THROW_HARD(errmsg)
                endif
                return
            endif
            if( l_trail_chain .and. 1.0 - update_frac_trail_rec > 0.01 )then
                if( L_BENCH_GLOB ) t_trail_blend = tic()
                ! Population rule (population_blend_weights; importance_sampling_fractional_update_policy.md
                ! sec. 7): current *= u/f, chain *= (1-u)N/M, so the blended mass is N and the current-map coefficient u.
                call population_blend_weights(trail_counts(TC_NREP), trail_counts(TC_NSMP), trail_chain_mrep, &
                    &cur_scale, weight_prev, mnew, ufrac=update_frac_trail_rec)
                if( abs(cur_scale - 1.0) > 0.001 )then
                    call even_rec%apply_weight_sums(cur_scale)
                    call odd_rec%apply_weight_sums(cur_scale)
                endif
                call read_gridding_pair_accumulators(params, read_even_rec, read_odd_rec, trail_fbody, &
                    &required=.true.)
                call read_even_rec%apply_weight_sums(weight_prev)
                call read_odd_rec%apply_weight_sums(weight_prev)
                call even_rec%sum_reduce(read_even_rec)
                call odd_rec%sum_reduce(read_odd_rec)
                trail_mrep_new = mnew
                trail_ncontrib = nint(trail_counts(TC_NCREP))
                call write_trail_chain_set()
                write(logfhandle,'(A,I0,A,F8.4,A,F8.4,A,F8.4,A,4F12.2,A,I9)') &
                    &'>>> VOLASSEMBLE: TRAILING ACCUMULATOR BLEND, STATE ', state, &
                    &', PREVIOUS-CHAIN WEIGHT ', weight_prev, ', CURRENT SCALE ', cur_scale, &
                    &', FORMER WEIGHT 1-U ', 1.0 - update_frac_trail_rec, ', N n M MNEW', trail_counts(TC_NREP), &
                    &trail_counts(TC_NSMP), trail_chain_mrep, mnew, ', FIRST-TIME', nint(trail_counts(TC_NNEW))
                if( L_BENCH_GLOB ) timings%trail_blend_accums = &
                    timings%trail_blend_accums + toc(t_trail_blend)
            else
                ! No blend (no chain yet, or u ~ 1): persist the chain at full mass (partials x 1/f, M = N);
                ! a fractional-mass seed would over-weight the next update. This iteration then restores
                ! the current sample alone (partials scaled back by f).
                call even_rec%apply_weight_sums(1.0 / realized_update_frac)
                call odd_rec%apply_weight_sums(1.0 / realized_update_frac)
                trail_mrep_new = trail_counts(TC_NREP)
                trail_ncontrib = nint(trail_counts(TC_NCREP))
                call write_trail_chain_set()
                call even_rec%apply_weight_sums(realized_update_frac)
                call odd_rec%apply_weight_sums(realized_update_frac)
                if( .not. l_trail_chain )then
                    write(logfhandle,'(A,I0,A,F12.2,A)') &
                        &'>>> VOLASSEMBLE: SEEDED FULL-MASS TRAILING CHAIN, STATE ', state, &
                        &', REPRESENTED POPULATION ', trail_counts(TC_NREP), '; THIS ITERATION USES THE CURRENT SAMPLE ONLY'
                endif
            endif
        end subroutine blend_trailing_accumulators

        !> the volume and half maps a carried-forward state keeps (carry_forward_dropped_state)
        logical function previous_state_volume_exists() result( l_exists )
            l_exists = file_exists(volname) .and. file_exists(eonames(1)) .and. file_exists(eonames(2)) .and. &
                &file_exists(refine3D_fsc_fname(state))
        end function previous_state_volume_exists

        subroutine add_frozen_accumulators()
            if( .not. present(frozen_rec) ) return
            call frozen_rec%add_gridding_set(state, even_rec, odd_rec, read_even_rec, read_odd_rec)
            write(logfhandle,'(A,I0,A,I0,A)') '>>> VOLASSEMBLE: FROZEN TERM ADDED, STATE ', state, ' (', &
                &frozen_rec%get_nfrozen_state(state), ' FROZEN PARTICLES)'
        end subroutine add_frozen_accumulators

        function trail_chain_component( ifile ) result( fname )
            integer, intent(in) :: ifile
            type(string) :: fname
            select case(ifile)
                case(1)
                    fname = refine3D_trail_rec_fname(state, 'even')
                case(2)
                    fname = refine3D_trail_rho_fname(state, 'even')
                case(3)
                    fname = refine3D_trail_rec_fname(state, 'odd')
                case(4)
                    fname = refine3D_trail_rho_fname(state, 'odd')
                case DEFAULT
                    THROW_HARD('invalid trailing chain component index')
            end select
        end function trail_chain_component

        !> Remove the complete artifact set (manifest + four accumulator files)
        !! so an invalid chain can never contribute components to a later one.
        subroutine discard_trail_chain_set( reason )
            character(len=*), intent(in), optional :: reason
            type(string) :: fname
            logical      :: l_any
            integer      :: ifile
            l_any = .false.
            do ifile = 1, 4
                fname = trail_chain_component(ifile)
                if( file_exists(fname) )then
                    l_any = .true.
                    call del_file(fname)
                endif
            enddo
            fname = refine3D_trail_manifest_fname(state)
            if( file_exists(fname) )then
                l_any = .true.
                call del_file(fname)
            endif
            call fname%kill
            if( l_any .and. present(reason) )then
                write(logfhandle,'(A,I0,A)') &
                    &'>>> VOLASSEMBLE: DISCARDING TRAILING CHAIN, STATE ', state, ': '//trim(reason)
            endif
        end subroutine discard_trail_chain_set

        !> Persist the chain as one artifact set. The manifest is deleted first
        !! and rewritten last with the byte size of every component, so an
        !! interrupted write leaves no valid manifest and the mixed-generation
        !! remnants are rejected and discarded by the next validation.
        subroutine write_trail_chain_set()
            type(trail_chain_manifest) :: man
            type(string)               :: manifest, files(5)
            integer(kind=8)            :: sizes(4)
            integer                    :: io_stat, ifile
            manifest = refine3D_trail_manifest_fname(state)
            call del_file(manifest)
            call write_gridding_pair_accumulators(even_rec, odd_rec, trail_fbody)
            do ifile = 1, 4
                sizes(ifile) = fname_size(trail_chain_component(ifile))
            enddo
            call man%new(params%box_crop, params%smpd_crop, build%spproj_field%get_noris(), params%nstates, state, &
                &trail_chain_gen + 1, sizes, trail_mrep_new, trail_ncontrib, wset_id)
            call man%write(manifest, io_stat)
            if( io_stat /= 0 ) THROW_WARN('failed to write trailing chain manifest; chain will be re-seeded next iteration')
            if( io_stat == 0 )then
                files(1) = manifest
                do ifile = 1,4
                    files(ifile+1) = trail_chain_component(ifile)
                enddo
                call publish_reuse_provenance(params, build%spproj, build%spproj_field, 'chain', manifest, files)
            endif
            call man%kill
            call manifest%kill
        end subroutine write_trail_chain_set

        !> The chain is one validated artifact set: the manifest must exist,
        !! parse, match the current project population and state layout, match
        !! every component's byte size, and describe a grid that is not larger
        !! than the current one with the same physical extent. Smaller previous
        !! grids are zero-padded by the reader (autoscale ramp). Any failure
        !! discards the complete set and re-seeds instead of failing the run.
        logical function validate_trail_chain() result( l_valid )
            type(trail_chain_manifest) :: man
            type(string)               :: manifest
            integer                    :: status, ifile
            integer(kind=8)            :: actual_sizes(4)
            character(len=256)         :: message
            l_valid  = .false.
            manifest = refine3D_trail_manifest_fname(state)
            call man%read(manifest, status)
            call manifest%kill
            select case(status)
                case(TRAIL_MANIFEST_OK)
                case(TRAIL_MANIFEST_MISSING)
                    call discard_trail_chain_set() ! remove orphaned components quietly
                    return
                case DEFAULT
                    call discard_trail_chain_set('unreadable or corrupt manifest')
                    return
            end select
            do ifile = 1, 4
                actual_sizes(ifile) = fname_size(trail_chain_component(ifile))
            enddo
            if( .not. man%compatible(build%spproj_field%get_noris(), params%nstates, state, &
                &params%box_crop, params%smpd_crop, actual_sizes, wset_id, message) )then
                call discard_trail_chain_set(trim(message))
                return
            endif
            ! a discarded chain leaves generation and mass at zero: its re-seed starts at generation one
            trail_chain_gen  = man%get_gen()
            trail_chain_mrep = man%get_mrep()
            l_valid = .true.
        end function validate_trail_chain

        subroutine sum_eos_before_density_correction_if_needed()
            if( params%l_ml_reg ) return
            call sum_pair_into_sum_rec()
        end subroutine sum_eos_before_density_correction_if_needed

        !> single owner of the merged-accumulator summation so the ml_reg and
        !! non-ml_reg paths cannot diverge
        subroutine sum_pair_into_sum_rec()
            if( L_BENCH_GLOB ) t_sum_eos = tic()
            call sum_rec%reset
            call sum_rec%sum_reduce(even_rec)
            call sum_rec%sum_reduce(odd_rec)
            if( L_BENCH_GLOB ) timings%sum_eos = timings%sum_eos + toc(t_sum_eos)
        end subroutine sum_pair_into_sum_rec

        subroutine restore_eos_and_write_fsc()
            if( L_BENCH_GLOB ) t_restore_eos = tic()
            ! The (blended or seeded) sums are the statistics of the map written
            ! to disk, so the FSC is always estimated from the restored halves.
            if( params%l_nonuniform )then
                ! the NU inputs are the halves as written (read back exactly), kept in memory
                if( use_static_nu_aux_replacement() )then
                    call restore_gridding_pair(params, even_rec, odd_rec, state, eonames(1), eonames(2), &
                        &pair_diagnostics, vol_nu_base_even, vol_nu_base_odd, vol_nu_aux_even, vol_nu_aux_odd)
                else
                    call restore_gridding_pair(params, even_rec, odd_rec, state, eonames(1), eonames(2), &
                        &pair_diagnostics, vol_nu_base_even, vol_nu_base_odd)
                endif
            else
                call restore_gridding_pair(params, even_rec, odd_rec, state, &
                    &eonames(1), eonames(2), pair_diagnostics)
            endif
            res05      = pair_diagnostics%res_fsc05
            res0143    = pair_diagnostics%res_fsc0143
            cfar       = pair_diagnostics%cfar
            fsc_txt_file = resolve_fsc_txt_fname()
            call write_halfmap_diagnostics(pair_diagnostics, params%box_crop, params%smpd_crop, fsc_txt_file)
            if( L_BENCH_GLOB ) timings%restore_eos_and_write_fsc = &
                timings%restore_eos_and_write_fsc + toc(t_restore_eos)
        end subroutine restore_eos_and_write_fsc

        function resolve_fsc_txt_fname() result( fname )
            type(string) :: fname
            if( cline%defined('outfile') )then
                fname = resolution_outfile_fbody()
            else if( cline%defined('which_iter') )then
                fname = refine3D_resolution_txt_fbody(state, params%which_iter)
            else
                fname = refine3D_resolution_txt_fbody(state)
            endif
        end function resolve_fsc_txt_fname

        function resolution_outfile_fbody() result( fname )
            type(string) :: fname, ext
            fname = params%outfile
            ext   = fname2ext(fname)
            select case(ext%to_char())
                case('txt','simple')
                    fname = get_fbody(fname, ext)
            end select
            fname = fname//'_STATE'//int2str_pad(state,2)
            call ext%kill
        end function resolution_outfile_fbody

        subroutine sum_eos_after_density_correction_if_needed()
            if( .not. params%l_ml_reg ) return
            call sum_pair_into_sum_rec()
        end subroutine sum_eos_after_density_correction_if_needed

        subroutine restore_merged_volume()
            if( L_BENCH_GLOB ) t_restore_merged = tic()
            if( L_VERBOSE_GLOB )then
                write(logfhandle,'(A)') '>>> SAMPLING DENSITY (RHO) CORRECTION & WIENER NORMALIZATION'
            endif
            if( l_floor_rho ) call sum_rec%floor_rho_shellwise
            call sum_rec%restore_final(build%vol)
            ! the same soft spherical support as the halves and the PCG solve
            call build%vol%mask3D_soft(params%msk_crop, backgr=0.)
            call build%vol%fft
            call build%vol%ifft
            call build%vol%write(volname, del_if_exists=.true.)
            call wait_for_closure(volname)
            if( L_BENCH_GLOB ) timings%restore_merged_volume = &
                timings%restore_merged_volume + toc(t_restore_merged)
        end subroutine restore_merged_volume

        logical function use_static_nu_aux_replacement() result(l_use_aux)
            l_use_aux = params%l_ml_reg
        end function use_static_nu_aux_replacement

        subroutine cleanup_restore_state()
            call fsc_txt_file%kill
            call trail_fbody%kill
            call pair_diagnostics%kill
        end subroutine cleanup_restore_state

        ! GRIDDING PAIR ACCUMULATOR I/O AND RESTORATION
        ! These procedures coordinate workflow artifacts and type-bound domain
        ! operations for this host only; the numerical kernels stay type-bound
        ! on reconstructor and the diagnostics in simple_halfmap_diagnostics.
        ! Arguments stay explicit so mutation and lifecycle remain visible.

        !> Read an explicit even/odd gridding-accumulator artifact. Previous
        !! smaller grids retain the legacy update-fraction zero-padding behavior.
        !! A missing artifact resets the pair (legacy partial semantics) unless the
        !! caller marks the artifact required, in which case it is a hard error.
        subroutine read_gridding_pair_accumulators( params, even_rec, odd_rec, fbody, required )
            use simple_imgfile, only: imgfile
            class(parameters),    intent(in)              :: params
            class(reconstructor), intent(inout)           :: even_rec, odd_rec
            class(string),        intent(in)              :: fbody
            logical,              optional,    intent(in) :: required
            type(string)                  :: even_vol, even_rho, odd_vol, odd_rho
            type(image)                   :: prev_vol_e, prev_vol_o
            type(imgfile)                 :: ioimg_e, ioimg_o
            real,             allocatable :: rho_e(:,:,:), rho_o(:,:,:)
            integer                       :: current_ldim(3), cshape(3), prev_ldim(3)
            integer                       :: fhandle_rho_e, fhandle_rho_o, i, ierr, dummy, hdr_ldim(3), hdr_shape(3)
            real                          :: current_smpd, prev_smpd
            real(dp)                      :: hdr_smpd, extent_prev, extent_current
            character(len=:), allocatable :: errmsg
            logical                       :: here(4), l_pad_with_zeros
            current_ldim = even_rec%get_ldim()
            current_smpd = even_rec%get_smpd()
            if( any(odd_rec%get_ldim() /= current_ldim) )then
                THROW_HARD('gridding pair accumulator dimensions do not match')
            endif
            if( abs(odd_rec%get_smpd() - current_smpd) > TINY )then
                THROW_HARD('gridding pair accumulator sampling does not match')
            endif
            even_vol = fbody//'_even'//MRC_EXT
            even_rho = string('rho_')//fbody//'_even'//MRC_EXT
            odd_vol  = fbody//'_odd'//MRC_EXT
            odd_rho  = string('rho_')//fbody//'_odd'//MRC_EXT
            here(1)  = file_exists(even_vol)
            here(2)  = file_exists(even_rho)
            here(3)  = file_exists(odd_vol)
            here(4)  = file_exists(odd_rho)
            if( all(here) )then
                l_pad_with_zeros = .false.
                if( params%l_update_frac )then
                    call find_ldim_nptcls(even_vol, prev_ldim, dummy)
                    prev_smpd = current_smpd
                    if( prev_ldim(1) == current_ldim(1) )then
                        ! matching grids require no compatibility transform
                    elseif( prev_ldim(1) > current_ldim(1) )then
                        THROW_HARD('previous gridding accumulator is larger than the current grid')
                    else
                        l_pad_with_zeros = .true.
                    endif
                endif
                call fopen(fhandle_rho_e, file=even_rho, status='OLD', action='READ', access='STREAM', iostat=ierr)
                call fileiochk('read_gridding_pair_accumulators opening '//even_rho%to_char(), ierr)
                call fopen(fhandle_rho_o, file=odd_rho, status='OLD', action='READ', access='STREAM', iostat=ierr)
                call fileiochk('read_gridding_pair_accumulators opening '//odd_rho%to_char(), ierr)
                ! the densities' headers are checked here, serially, before the parallel reads
                if( l_pad_with_zeros )then
                    ! a smaller previous density is padded: it holds its numerator's box, over the same extent
                    do i = 1, 2
                        if( i == 1 )then
                            call read_rho_header(fhandle_rho_e, even_rho, hdr_ldim, hdr_shape, hdr_smpd)
                        else
                            call read_rho_header(fhandle_rho_o, odd_rho,  hdr_ldim, hdr_shape, hdr_smpd)
                        endif
                        if( any(hdr_ldim /= prev_ldim) .or. hdr_shape(1) /= fdim(prev_ldim(1)) )then
                            errmsg = 'previous gridding density does not hold its numerator''s box: '//fbody%to_char()
                            THROW_HARD(errmsg)
                        endif
                        extent_prev    = real(hdr_ldim(1),dp) * hdr_smpd
                        extent_current = real(current_ldim(1),dp) * real(current_smpd,dp)
                        if( abs(extent_prev - extent_current) > 0.01_dp * extent_current )then
                            errmsg = 'previous gridding density covers another physical extent: '//fbody%to_char()
                            THROW_HARD(errmsg)
                        endif
                    enddo
                else
                    call even_rec%check_rho_header(fhandle_rho_e, even_rho)
                    call odd_rec%check_rho_header(fhandle_rho_o, odd_rho)
                endif
                if( l_pad_with_zeros )then
                    call ioimg_e%open(even_vol, prev_ldim, prev_smpd, formatchar='M', readhead=.false., rwaction='read')
                    call ioimg_o%open(odd_vol, prev_ldim, prev_smpd, formatchar='M', readhead=.false., rwaction='read')
                    call prev_vol_e%new(prev_ldim, prev_smpd)
                    call prev_vol_o%new(prev_ldim, prev_smpd)
                    cshape = [fdim(prev_ldim(1)), prev_ldim(2), prev_ldim(3)]
                    allocate(rho_e(1:cshape(1),1:cshape(2),1:cshape(3)), &
                        &rho_o(1:cshape(1),1:cshape(2),1:cshape(3)))
                    call even_rec%reset
                    call odd_rec%reset
                    !$omp parallel do default(shared) private(i,ierr) schedule(static) num_threads(4)
                    do i = 1, 4
                        select case(i)
                            case(1)
                                call prev_vol_e%read_raw_mrc(ioimg_e)
                            case(2)
                                call prev_vol_o%read_raw_mrc(ioimg_o)
                            case(3)
                                read(fhandle_rho_e, pos=RHO_HDR_BYTES+1, iostat=ierr) rho_e
                                if( ierr /= 0 ) call fileiochk('read_gridding_pair_accumulators reading even rho', ierr)
                            case(4)
                                read(fhandle_rho_o, pos=RHO_HDR_BYTES+1, iostat=ierr) rho_o
                                if( ierr /= 0 ) call fileiochk('read_gridding_pair_accumulators reading odd rho', ierr)
                        end select
                    enddo
                    !$omp end parallel do
                    call even_rec%pad_with_zeros(prev_vol_e, rho_e)
                    call odd_rec%pad_with_zeros(prev_vol_o, rho_o)
                    call prev_vol_e%kill
                    call prev_vol_o%kill
                    deallocate(rho_e, rho_o)
                else
                    call ioimg_e%open(even_vol, current_ldim, current_smpd, formatchar='M', &
                        &readhead=.false., rwaction='read')
                    call ioimg_o%open(odd_vol, current_ldim, current_smpd, formatchar='M', &
                        &readhead=.false., rwaction='read')
                    !$omp parallel do default(shared) private(i) schedule(static) num_threads(4)
                    do i = 1, 4
                        select case(i)
                            case(1)
                                call even_rec%read_raw_mrc(ioimg_e)
                            case(2)
                                call odd_rec%read_raw_mrc(ioimg_o)
                            case(3)
                                call even_rec%read_raw_rho(fhandle_rho_e)
                            case(4)
                                call odd_rec%read_raw_rho(fhandle_rho_o)
                        end select
                    enddo
                    !$omp end parallel do
                endif
                call ioimg_e%close
                call ioimg_o%close
                call fclose(fhandle_rho_e)
                call fclose(fhandle_rho_o)
            else
                if( present(required) )then
                    if( required )then
                        THROW_HARD('required gridding pair accumulator artifact is incomplete: '//fbody%to_char())
                    endif
                endif
                call even_rec%reset
                call odd_rec%reset
            endif
        end subroutine read_gridding_pair_accumulators

        !> Write an explicit even/odd gridding-accumulator artifact using the
        !! established numerator/rho filenames.
        subroutine write_gridding_pair_accumulators( even_rec, odd_rec, fbody )
            class(reconstructor), intent(inout) :: even_rec, odd_rec
            class(string),        intent(in)    :: fbody
            call even_rec%write_raw_accum(fbody//'_even'//MRC_EXT, &
                &string('rho_')//fbody//'_even'//MRC_EXT)
            call odd_rec%write_raw_accum(fbody//'_odd'//MRC_EXT, &
                &string('rho_')//fbody//'_odd'//MRC_EXT)
        end subroutine write_gridding_pair_accumulators

        !> Restore one explicit gridding half pair. This owns backend-specific
        !! base/replay mechanics but no composite lifetime, partial reduction, or
        !! trailing-chain policy.
        subroutine restore_gridding_pair( params, even_rec, odd_rec, state, fname_even, fname_odd, &
            &diagnostics, base_even, base_odd, aux_even, aux_odd )
            class(parameters),                intent(in)                         :: params
            class(reconstructor),             intent(inout)                      :: even_rec, odd_rec
            integer,                          intent(in)                         :: state
            class(string),                    intent(in)                         :: fname_even, fname_odd
            type(halfmap_diagnostics_result), intent(out)                        :: diagnostics
            type(image),                      optional,            intent(inout) :: base_even, base_odd !< the unregularized halves as written
            type(image),                      optional,            intent(inout) :: aux_even, aux_odd   !< the regularized halves as written (ml_reg)
            type(gridding_half_restore) :: even_restore, odd_restore
            type(string)                :: fname_even_unfil, fname_odd_unfil
            logical                     :: l_unmasked
            real,     allocatable       :: res(:)
            real                        :: smpd, fny
            integer                     :: box, filtsz
            box    = params%box_crop
            smpd   = params%smpd_crop
            filtsz = fdim(box) - 1
            fny    = 2. * smpd
            res    = get_resarr(box, smpd)
            allocate(diagnostics%fsc(filtsz), source=0.)
            call even_restore%new(even_rec)
            call odd_restore%new(odd_rec)
            fname_even_unfil = add2fbody(fname_even, MRC_EXT, '_unfil')
            fname_odd_unfil  = add2fbody(fname_odd, MRC_EXT, '_unfil')
            l_unmasked = trim(params%unfil_unmasked) == 'yes'
            ! Standard halves carry spherical support; requested raw exports precede that mask.
            if( params%l_ml_reg )then
                call even_rec%restore_base(even_restore%base, preserve_numerator=.true.)
                call even_restore%finalize_from_base(even_rec)
                call even_restore%final%mask3D_soft(params%msk_crop, backgr=0.)
                call even_restore%final%write(fname_even_unfil, del_if_exists=.true.)
                call write_support_provenance(fname_even_unfil, .false., 'gridding')
                if( present(base_even) ) call keep_half(even_restore%final, base_even)
                call odd_rec%restore_base(odd_restore%base, preserve_numerator=.true.)
                call odd_restore%finalize_from_base(odd_rec)
                call odd_restore%final%mask3D_soft(params%msk_crop, backgr=0.)
                call odd_restore%final%write(fname_odd_unfil, del_if_exists=.true.)
                call write_support_provenance(fname_odd_unfil, .false., 'gridding')
                if( present(base_odd) ) call keep_half(odd_restore%final, base_odd)
                call calc_gridding_pair_diagnostics(params, even_restore%final, odd_restore%final, &
                    &state, diagnostics)
                call even_restore%final%kill
                call odd_restore%final%kill
                ! Regularization
                call even_rec%add_invtausq2rho(diagnostics%fsc)
                call odd_rec%add_invtausq2rho(diagnostics%fsc)
                ! regularized halves: density correction, deapodization, support, write
                call even_restore%base%kill
                call even_restore%prepare_final(even_rec)
                call even_rec%restore_final(even_restore%final, preserve_numerator=.true.)
                call even_restore%final%mask3D_soft(params%msk_crop, backgr=0.)
                call even_restore%final%write(fname_even, del_if_exists=.true.)
                if( present(aux_even) ) call keep_half(even_restore%final, aux_even)
                call even_restore%final%kill
                call odd_restore%base%kill
                call odd_restore%prepare_final(odd_rec)
                call odd_rec%restore_final(odd_restore%final, preserve_numerator=.true.)
                call odd_restore%final%mask3D_soft(params%msk_crop, backgr=0.)
                call odd_restore%final%write(fname_odd, del_if_exists=.true.)
                if( present(aux_odd) ) call keep_half(odd_restore%final, aux_odd)
                call odd_restore%final%kill
            else
                call even_rec%restore_base(even_restore%base)
                call odd_rec%restore_base(odd_restore%base)
                call even_restore%finalize_from_base(even_rec)
                if( l_unmasked )then
                    call even_restore%final%write(fname_even_unfil, del_if_exists=.true.)
                    call write_support_provenance(fname_even_unfil, .false., 'gridding', support_kind='none')
                endif
                call even_restore%final%mask3D_soft(params%msk_crop, backgr=0.)
                call even_restore%final%write(fname_even, del_if_exists=.true.)
                if( .not. l_unmasked )then
                    call even_restore%final%write(fname_even_unfil, del_if_exists=.true.)
                    call write_support_provenance(fname_even_unfil, .false., 'gridding')
                endif
                if( present(base_even) ) call keep_half(even_restore%final, base_even)
                call odd_restore%finalize_from_base(odd_rec)
                if( l_unmasked )then
                    call odd_restore%final%write(fname_odd_unfil, del_if_exists=.true.)
                    call write_support_provenance(fname_odd_unfil, .false., 'gridding', support_kind='none')
                endif
                call odd_restore%final%mask3D_soft(params%msk_crop, backgr=0.)
                call odd_restore%final%write(fname_odd, del_if_exists=.true.)
                if( .not. l_unmasked )then
                    call odd_restore%final%write(fname_odd_unfil, del_if_exists=.true.)
                    call write_support_provenance(fname_odd_unfil, .false., 'gridding')
                endif
                if( present(base_odd) ) call keep_half(odd_restore%final, base_odd)
                call calc_gridding_pair_diagnostics(params, even_restore%final, odd_restore%final, &
                    &state, diagnostics)
                call even_restore%final%kill
                call odd_restore%final%kill
            endif
            ! save, get & print resolution
            call arr2file(diagnostics%fsc, refine3D_fsc_fname(state))
            call get_resolution(diagnostics%fsc, res, diagnostics%res_fsc05, diagnostics%res_fsc0143)
            diagnostics%res_fsc05   = max(diagnostics%res_fsc05, fny)
            diagnostics%res_fsc0143 = max(diagnostics%res_fsc0143, fny)
            deallocate(res)
            call even_restore%kill
            call odd_restore%kill
            call fname_even_unfil%kill
            call fname_odd_unfil%kill
        end subroutine restore_gridding_pair

        !> a restored half as a read of the file just written gives it: the box only, zero FFT padding
        subroutine keep_half( half, kept )
            type(image),         target, intent(in) :: half
            type(image),         intent(inout)      :: kept
            real(kind=c_float), pointer :: rmat_half(:,:,:), rmat_kept(:,:,:)
            call kept%new([params%box_crop, params%box_crop, params%box_crop], params%smpd_crop)
            call half%get_rmat_ptr(rmat_half)
            call kept%get_rmat_ptr(rmat_kept)
            rmat_kept = rmat_half
        end subroutine keep_half

        !> Gridding adapter for the backend-neutral half-map evaluator: builds
        !! the merged average, selects lagged NU or density fallback in nu mode,
        !! and writes a newly generated density artifact when density is used.
        !! Any selected envelope is applied post hoc with phase randomization.
        subroutine calc_gridding_pair_diagnostics( params, even, odd, state, diagnostics )
            use simple_vol_pproc_policy, only: state_mask_is_compatible
            class(parameters),                intent(in)    :: params
            class(image),                     intent(in)    :: even, odd
            integer,                          intent(in)    :: state
            type(halfmap_diagnostics_result), intent(out)   :: diagnostics
            type(image)  :: average, envmask
            type(string) :: nu_envmask_file
            logical      :: mask_exists, mask_compatible
            call average%copy(even)
            call average%add(odd)
            call average%mul(0.5)
            if( params%l_envfsc )then
                if( trim(params%automsk) == 'nu' )then
                    nu_envmask_file = string(NU_ENVMASK_FBODY)//int2str_pad(state,2)//string(MRC_EXT)
                    call state_mask_is_compatible(nu_envmask_file, params%box_crop, params%smpd_crop, &
                        &mask_exists, mask_compatible)
                    if( mask_compatible )then
                        ! the image must be constructed before it can be read (the bootstrap
                        ! has no lag-one mask, so this branch first runs at iteration 1)
                        call envmask%new([params%box_crop,params%box_crop,params%box_crop], params%smpd_crop)
                        call envmask%read(nu_envmask_file)
                        call evaluate_halfmap_pair(params, state, even, odd, average, diagnostics, 'gridding', &
                            &envmask=envmask, support_kind='sphere', mask_kind='nu')
                    else
                        if( mask_exists ) write(logfhandle,'(A,I0,A)') '>>> FSC MASK: STATE ', state, &
                            &', lag-one NU mask is incompatible; using density fallback'
                        if( .not. mask_exists ) write(logfhandle,'(A,I0,A)') '>>> FSC MASK: STATE ', state, &
                            &', lag-one NU mask is unavailable; using density fallback'
                        call evaluate_halfmap_pair(params, state, even, odd, average, diagnostics, 'gridding', &
                            &envmask=envmask, support_kind='sphere', mask_kind='density')
                        call envmask%write(string(AUTOMASK_FBODY//int2str_pad(state,2)//MRC_EXT))
                    endif
                    call nu_envmask_file%kill
                else
                    call evaluate_halfmap_pair(params, state, even, odd, average, diagnostics, 'gridding', &
                        &envmask=envmask, support_kind='sphere', mask_kind='density')
                    call envmask%write(string(AUTOMASK_FBODY//int2str_pad(state,2)//MRC_EXT))
                endif
                call envmask%kill
            else
                call evaluate_halfmap_pair(params, state, even, odd, average, diagnostics, 'gridding', &
                    &support_kind='sphere', mask_kind='none')
            endif
            call average%kill
        end subroutine calc_gridding_pair_diagnostics

    end subroutine restore_state_from_parts

    !> PCG-path project handoff of the NU matching low-pass, the dual of
    !! update_project_nu_alignment_lowpass in the gridding volassemble: the
    !! _nu_filt products themselves are written by nonuniform_filter_state
    !! inside the PCG master (both backends run the same competition).
    subroutine filter_pcg_nonuniform_maps( params, build, nu_align_lps, write )
        type(parameters),  intent(in)           :: params
        type(builder),     intent(inout)        :: build
        real,              optional, intent(in) :: nu_align_lps(:)
        logical,           optional, intent(in) :: write !< write the particle field to the project file{.true.}
        integer, allocatable   :: state_pops(:), rep_rows(:), smp_rows(:), rec_rows(:)
        logical, allocatable   :: l_included(:)
        type(state_weight_set) :: wset
        integer                :: state
        real                   :: align_lp
        logical                :: l_write
        if( .not. params%l_nonuniform ) return
        l_write = .true.
        if( present(write) ) l_write = write
        if( .not. present(nu_align_lps) ) &
            &THROW_HARD('NU on the PCG backend requires the matching low-pass handoff from the NU filter')
        if( size(nu_align_lps) /= params%nstates ) &
            &THROW_HARD('NU matching low-pass handoff has invalid size')
        allocate(state_pops(params%nstates), l_included(params%nstates))
        if( params%l_m_estimator_flex )then
            ! weighted: a state is populated by the effective sample size of its members
            call wset%new(build%spproj, build%spproj_field)
            call build%spproj_field%get_update_rows(rep_rows, smp_rows, rec_rows)
            do state = 1, params%nstates
                state_pops(state) = nint(wset%applied_ess(state, rec_rows))
            enddo
            call wset%kill
        else
            do state = 1, params%nstates
                state_pops(state) = build%spproj_field%get_pop(state, 'state')
            enddo
        endif
        l_included = state_pops > 0 .and. nu_align_lps > TINY
        if( any(l_included) )then
            align_lp = minval(nu_align_lps, mask=l_included)
            write(logfhandle,'(A,F8.3,A)') '>>> NU filter project matching low-pass limit: ', align_lp, ' A'
            call build%spproj_field%set_all2single('lp',     align_lp)
            call build%spproj_field%set_all2single('lp_est', align_lp)
            if( l_write ) call build%spproj%write_segment_inside(params%oritype, params%projfile)
        else
            write(logfhandle,'(A)') '>>> WARNING: no populated state has a valid NU filter matching low-pass limit'
        endif
        deallocate(state_pops, l_included)
    end subroutine filter_pcg_nonuniform_maps

    !> volume assembly on its own parameters and builder, built from cline; the names of the volumes each state ends
    !! with are returned as volassemble_exec returns them
    subroutine run_volassemble( cline, vols, vols_even, vols_odd )
        class(cmdline),                      intent(inout)                      :: cline
        type(string),                        allocatable, optional, intent(out) :: vols(:), vols_even(:), vols_odd(:)
        type(parameters), target :: params
        type(builder)            :: build
        call build%init_params_and_build_general_tbox(cline, params)
        call volassemble_exec(params, build, cline, params%nthr, vols, vols_even, vols_odd)
        call build%kill_general_tbox
        call simple_end('**** SIMPLE_VOLASSEMBLE NORMAL STOP ****', print_simple=.false.)
    end subroutine run_volassemble

    !> volume assembly on the caller's parameters and builder (its general toolbox made, the volumes allocated) at nthr
    !! threads (the caller restores its own): the states' partial reconstructions reduced, the even, odd and merged
    !! volumes restored, filtered and written, the particles' resolution fields set and (write) the particle field
    !! written to the project file. The
    !! names of the volumes each state ends with (restored, or carried forward from disk) are returned in vols,
    !! vols_even and vols_odd; the parameters are left as they are, so no caller's parameters name a state without a map
    subroutine volassemble_exec( params, build, cline, nthr, vols, vols_even, vols_odd, write )
        use simple_reconstructor,   only: reconstructor
        use simple_nu_filter,       only: set_nu_filter_report, NU_DEV_OUTPUT
        use simple_nu_state_filter, only: nonuniform_filter_state, nu_state_filter_timings, &
            &nu_aux_member
        !$ use omp_lib,             only: omp_set_num_threads
        type(parameters),          target,  intent(inout)             :: params
        type(builder),             target,  intent(inout)             :: build
        class(cmdline),            intent(inout)                      :: cline
        integer,                   intent(in)                         :: nthr
        type(string),              allocatable, optional, intent(out) :: vols(:), vols_even(:), vols_odd(:)
        logical,                   optional, intent(in)               :: write !< write the particle field to the project file{.true.}
        type(reconstructor)               :: even_rec, odd_rec, read_even_rec, read_odd_rec, sum_rec
        type(image)                       :: vol_nu_base_even, vol_nu_base_odd, vol_nu_aux_even, vol_nu_aux_odd
        type(string)                      :: volname, eonames(2)
        type(restore_timings_t)           :: restore_timings
        type(nu_state_filter_timings)     :: nu_timings
        logical                           :: l_nonuniform_mode, l_state_carried, l_write_project
        integer,              allocatable :: state_pops(:)
        logical,              allocatable :: l_state_dropped(:)
        real,                 allocatable :: res0143s(:), res05s(:), cfars(:)
        real,                 allocatable :: nu_align_lps(:)
        real,                 allocatable :: update_frac_trail_recs(:), realized_update_fracs(:)
        real,                 allocatable :: trail_counts(:,:)
        type(state_weight_set)            :: wset
        integer(kind=8)                   :: wset_id(2)
        logical,              allocatable :: l_floor_rho(:)
        logical                           :: l_weighted
        type(frozen_accum)                :: frozen_ctx, carry_ctx
        logical                           :: l_frozen_rec, l_frozen_seed, l_frozen_carry
        integer                           :: state, numlen_part
        integer(timer_int_kind)           :: t_tot
        integer(timer_int_kind)           :: t_init_context, t_trail_frac, t_upd_proj, t_cleanup
        real(timer_int_kind)              :: rt_reduce_partials, rt_sum_eos
        real(timer_int_kind)              :: rt_restore_eos_and_write_fsc, rt_restore_merged_volume
        real(timer_int_kind)              :: rt_trail_blend_accums
        real(timer_int_kind)              :: rt_nu_envmask, rt_nonuniform_filter, rt_tot
        real(timer_int_kind)              :: rt_init_context, rt_trail_frac, rt_gridcorr, rt_upd_proj, rt_cleanup
        real(timer_int_kind), allocatable :: rt_state_restore(:), rt_state_nu(:)
        integer(timer_int_kind)           :: t_state
        !$ call omp_set_num_threads(nthr)
        nthr_glob = nthr
        l_write_project = .true.
        if( present(write) ) l_write_project = write
        call initialize_bench_timers()
        if( L_BENCH_GLOB ) t_init_context = tic()
        call initialize_context()
        if( L_BENCH_GLOB ) rt_init_context = toc(t_init_context)
        if( L_BENCH_GLOB ) t_trail_frac = tic()
        call determine_trailing_update_fraction()
        if( L_BENCH_GLOB ) rt_trail_frac = toc(t_trail_frac)
        rt_gridcorr = 0.  ! deapodization lives in the gridding backend (pair/sum restoration)
        call determine_dropped_states()
        do state = 1, params%nstates
            if( l_state_dropped(state) )then
                call carry_forward_dropped_state()
                cycle
            endif
            call assemble_state()
        enddo
        call collect_restore_timings()
        if( L_BENCH_GLOB ) t_upd_proj = tic()
        call update_project_resolution_metadata()
        if( L_BENCH_GLOB ) rt_upd_proj = toc(t_upd_proj)
        if( L_BENCH_GLOB ) t_cleanup = tic()
        call cleanup_context()
        if( L_BENCH_GLOB ) rt_cleanup = toc(t_cleanup)
        call write_benchmark()

    contains

        subroutine initialize_bench_timers()
            rt_reduce_partials           = 0.
            rt_sum_eos                   = 0.
            rt_restore_eos_and_write_fsc = 0.
            rt_restore_merged_volume     = 0.
            rt_trail_blend_accums        = 0.
            rt_nu_envmask                = 0.
            rt_nonuniform_filter         = 0.
            rt_init_context              = 0.
            rt_trail_frac                = 0.
            rt_gridcorr                  = 0.
            rt_upd_proj                  = 0.
            rt_cleanup                   = 0.
            rt_tot                       = 0.
            if( L_BENCH_GLOB ) t_tot = tic()
        end subroutine initialize_bench_timers

        subroutine initialize_context()
            ! the retired build_rec_eo_tbox back-filled missing per-particle
            ! projection-direction labels before assembly; preserve that contract
            if( .not. build%spproj_field%isthere('proj') ) call build%spproj_field%set_projs(build%eulspace)
            call set_nu_filter_report(params%part == 1)
            call even_rec%new_accumulator(params, build%spproj, expand=.false.)
            call odd_rec%new_accumulator(params, build%spproj, expand=.false.)
            call read_even_rec%new_accumulator(params, build%spproj, expand=.false.)
            call read_odd_rec%new_accumulator(params, build%spproj, expand=.false.)
            call sum_rec%new_accumulator(params, build%spproj, expand=.false.)
            numlen_part       = max(1, params%numlen)
            l_nonuniform_mode = params%l_nonuniform
            ! m_estimator=flex: the project's state weight set weighs every particle (fractional reconstruction)
            l_weighted = params%l_m_estimator_flex
            wset_id    = 0_8
            allocate(l_floor_rho(params%nstates), source=.false.)
            ! a caller's fractional weight table (FLEX's trial maps) asks for the floor through rho_floor=yes
            if( cline%defined('rho_floor') ) l_floor_rho = cline%get_carg('rho_floor') .eq. 'yes'
            if( l_weighted )then
                call wset%new(build%spproj, build%spproj_field)
                if( wset%get_nstates() /= params%nstates ) THROW_HARD('nstates differs from the state weight set; volassemble')
                wset_id = [wset%get_generation(), wset%get_layout_digest()]
                do state = 1, params%nstates
                    l_floor_rho(state) = wset%is_fractional(state)
                enddo
            endif
            ! solve3D_addon handshakes (in-process only): consume or
            ! produce the frozen term named by the run context
            l_frozen_rec  = cline%defined('frozen_rec')
            l_frozen_seed = cline%defined('frozen_seed')
            if( l_frozen_rec .and. l_frozen_seed ) THROW_HARD('a reconstruction cannot both produce and consume a frozen set')
            if( l_frozen_rec ) call frozen_ctx%load(cline%get_carg('frozen_rec'), &
                &params%nstates, build%spproj_field%get_noris(), params%cc_objfun, producer=.false., wset_id=wset_id)
            if( l_frozen_seed ) call frozen_ctx%load(cline%get_carg('frozen_seed'), &
                &params%nstates, build%spproj_field%get_noris(), params%cc_objfun, producer=.true., wset_id=wset_id)
            ! the carried sums are the union's full raw sums: written beside a consumed frozen term, never trailing
            l_frozen_carry = cline%defined('frozen_carry')
            if( l_frozen_carry )then
                if( .not. l_frozen_rec ) THROW_HARD('carried sums are written only beside a consumed frozen term')
                if( params%l_trail_rec ) THROW_HARD('carried sums are full raw sums: no trailing reconstruction')
                call carry_ctx%load(cline%get_carg('frozen_carry'), params%nstates, build%spproj_field%get_noris(), &
                    &params%cc_objfun, producer=.false., wset_id=wset_id, carried=.true.)
            endif
            allocate(res0143s(params%nstates), res05s(params%nstates), cfars(params%nstates))
            res0143s = 0.
            res05s   = 0.
            cfars    = 0.
            allocate(nu_align_lps(params%nstates))
            nu_align_lps = 0.
            allocate(update_frac_trail_recs(params%nstates))
            update_frac_trail_recs = 1.0
            allocate(realized_update_fracs(params%nstates))
            realized_update_fracs = 1.0
            allocate(trail_counts(TC_N,params%nstates), source=0.)
            allocate(state_pops(params%nstates))
            state_pops = 0
            allocate(rt_state_restore(params%nstates), rt_state_nu(params%nstates), source=0._timer_int_kind)
            if( present(vols)      ) allocate(vols(params%nstates))
            if( present(vols_even) ) allocate(vols_even(params%nstates))
            if( present(vols_odd)  ) allocate(vols_odd(params%nstates))
        end subroutine initialize_context

        subroutine refresh_state_populations()
            integer, allocatable :: rep_rows(:), smp_rows(:), rec_rows(:)
            integer              :: istate
            if( .not. allocated(state_pops) ) return
            if( l_weighted ) call build%spproj_field%get_update_rows(rep_rows, smp_rows, rec_rows)
            do istate = 1,params%nstates
                if( l_weighted )then
                    ! the effective sample size of the state's weights decides whether it is populated
                    state_pops(istate) = nint(wset%applied_ess(istate, rec_rows))
                else
                    state_pops(istate) = build%spproj_field%get_pop(istate, 'state')
                endif
                ! the union population: the frozen rows are masked in the add-on
                ! working project but their accumulators are in every map
                if( l_frozen_rec ) state_pops(istate) = state_pops(istate) + frozen_ctx%get_nfrozen_state(istate)
            enddo
        end subroutine refresh_state_populations

        subroutine determine_dropped_states()
            ! Multi-state reconstruction can leave a state with zero particles
            ! (e.g. independent mode where prob search reassigns all of a
            ! state's particles). Such a state produces no partial
            ! reconstructions, so re-assembling it would overwrite the previous,
            ! still-valid volume with a blank one and compute a degenerate FSC.
            ! Detect these states from the actual on-disk partial
            ! reconstructions and drop them: skip re-assembly and carry the
            ! previous volume forward as the reference.
            logical :: l_has_partials(params%nstates)
            integer :: istate
            allocate(l_state_dropped(params%nstates), source=.false.)
            if( params%nstates <= 1 ) return
            ! every inherited state of an add-on run carries its frozen term:
            ! a state without cohort partials is assembled from it, never
            ! carried forward
            if( l_frozen_rec ) return
            do istate = 1, params%nstates
                l_has_partials(istate) = state_has_partials(istate)
            enddo
            ! Only apply dropping in a normal iteration where at least one state
            ! was reconstructed; never drop every state.
            if( .not. any(l_has_partials) ) return
            do istate = 1, params%nstates
                if( .not. l_has_partials(istate) )then
                    l_state_dropped(istate) = .true.
                    write(logfhandle,'(A,I0,A)') &
                        &'>>> VOLASSEMBLE: STATE ', istate, &
                        &' HAS NO RECONSTRUCTED PARTICLES; DROPPING AND CARRYING PREVIOUS VOLUME FORWARD'
                endif
            enddo
        end subroutine determine_dropped_states

        logical function state_has_partials( istate ) result( l_has )
            integer, intent(in) :: istate
            type(string) :: fbody
            integer      :: part
            l_has = .false.
            do part = 1, params%nparts
                fbody = refine3D_partial_rec_fbody(istate, part, numlen_part)
                if( file_exists(fbody//'_even'//MRC_EXT) .or. file_exists(fbody//'_odd'//MRC_EXT) )then
                    l_has = .true.
                    call fbody%kill
                    return
                endif
                call fbody%kill
            enddo
        end function state_has_partials

        subroutine carry_forward_dropped_state()
            ! Preserve the existing on-disk volume, half-maps and FSC for a
            ! dropped state so downstream reference preparation still resolves a
            ! complete volume source. Nothing is written or overwritten here.
            if( present(vols)      ) vols(state)      = refine3D_state_vol_fname(state)
            if( present(vols_even) ) vols_even(state) = refine3D_state_halfvol_fname(state, 'even')
            if( present(vols_odd)  ) vols_odd(state)  = refine3D_state_halfvol_fname(state, 'odd')
            res0143s(state)         = 0.
            res05s(state)           = 0.
            cfars(state)            = 0.
        end subroutine carry_forward_dropped_state

        !> The realized fractions f (what the current partials actually contain)
        !! are always computed; the applied fractions u (the requested map-update
        !! weight) default to f and are overridden by ufrac_trec for single-state
        !! runs. The accumulator blend needs both: u sets the previous-chain
        !! decay and f normalizes the current partials to weight u.
        subroutine determine_trailing_update_fraction()
            integer, allocatable :: nrep(:), nsmp(:), nseed(:), rep_rows(:), smp_rows(:), rec_rows(:), members(:)
            real,    allocatable :: wmem(:)
            integer              :: istate, iptcl, sampled_max
            update_frac_trail_recs = 1.0
            realized_update_fracs  = 1.0
            trail_counts           = 0.
            if( cline%defined('trail_seed') .and. .not. params%l_trail_rec )then
                ! a full-reconstruction seed represents the rows sample4rec selects
                if( l_weighted )then
                    call build%spproj%os_ptcl3D%get_update_rows(rep_rows, smp_rows, rec_rows)
                    do istate = 1, params%nstates
                        call wset%get_members(istate, rec_rows, members, wmem)
                        trail_counts(TC_NSEED, istate) = real(wset%applied_mass(istate, rec_rows))
                        trail_counts(TC_NCSEED,istate) = real(size(members))
                    enddo
                else
                    call build%spproj%os_ptcl3D%get_state_rec_pops(params%nstates, nseed)
                    trail_counts(TC_NSEED, :) = real(nseed)
                    trail_counts(TC_NCSEED,:) = real(nseed)
                endif
            endif
            if( .not. params%l_trail_rec ) return
            ! the counts use the field in memory: it is the file plus any back-filled projection labels,
            ! which do not enter the counts and are kept for the field written later
            ! N(s) and n(s) of the population rule; f = n/N
            if( l_weighted )then
                call build%spproj%os_ptcl3D%get_update_rows(rep_rows, smp_rows, rec_rows)
                do istate = 1, params%nstates
                    call wset%get_members(istate, rep_rows, members, wmem)
                    trail_counts(TC_NREP, istate) = real(wset%applied_mass(istate, rep_rows))
                    trail_counts(TC_NSMP, istate) = real(wset%applied_mass(istate, smp_rows))
                    trail_counts(TC_NCREP,istate) = real(size(members))
                    realized_update_fracs(istate) = 0.
                    if( trail_counts(TC_NREP,istate) > 0. ) realized_update_fracs(istate) = &
                        &trail_counts(TC_NSMP,istate) / trail_counts(TC_NREP,istate)
                enddo
            else
                call build%spproj%os_ptcl3D%get_group_update_counts('state', params%nstates, nrep, nsmp)
                call build%spproj%os_ptcl3D%get_state_update_fracs(params%nstates, realized_update_fracs)
                trail_counts(TC_NREP, :) = real(nrep)
                trail_counts(TC_NSMP, :) = real(nsmp)
                trail_counts(TC_NCREP,:) = real(nrep)
            endif
            ! first-time rows of the current sample, for the trailing log
            sampled_max = 0
            do iptcl = 1, build%spproj%os_ptcl3D%get_noris()
                sampled_max = max(sampled_max, build%spproj%os_ptcl3D%get_sampled(iptcl))
            enddo
            do iptcl = 1, build%spproj%os_ptcl3D%get_noris()
                istate = build%spproj%os_ptcl3D%get_state(iptcl)
                if( istate < 1 .or. istate > params%nstates ) cycle
                if( build%spproj%os_ptcl3D%get_sampled(iptcl) /= sampled_max ) cycle
                if( build%spproj%os_ptcl3D%get_updatecnt(iptcl) == 1 ) trail_counts(TC_NNEW,istate) = &
                    &trail_counts(TC_NNEW,istate) + 1.
            enddo
            update_frac_trail_recs = realized_update_fracs
            if( params%l_ufrac_trec_defined )then
                if( params%nstates == 1 )then
                    update_frac_trail_recs(1) = params%ufrac_trec
                    write(logfhandle,'(A,F8.4)') &
                        '>>> VOLASSEMBLE: USING EXPLICIT SINGLE-STATE UFRAC_TREC = ', params%ufrac_trec
                else
                    THROW_WARN('ufrac_trec is ignored for multi-state trailing reconstruction; using realized per-state update fractions')
                endif
            endif
        end subroutine determine_trailing_update_fraction

        subroutine assemble_state()
            if( L_BENCH_GLOB ) t_state = tic()
            if( l_frozen_carry )then
                call restore_state_from_parts(params, build, cline, even_rec, odd_rec, read_even_rec, read_odd_rec, &
                    &sum_rec, state, numlen_part, &
                    &update_frac_trail_recs(state), realized_update_fracs(state), trail_counts(:,state), &
                    &wset_id, l_floor_rho(state), l_state_carried, &
                    &vol_nu_base_even, vol_nu_base_odd, vol_nu_aux_even, vol_nu_aux_odd, &
                    &volname, eonames, res05s(state), res0143s(state), cfars(state), restore_timings, &
                    &frozen_rec=frozen_ctx, frozen_carry=carry_ctx)
            else if( l_frozen_rec )then
                call restore_state_from_parts(params, build, cline, even_rec, odd_rec, read_even_rec, read_odd_rec, &
                    &sum_rec, state, numlen_part, &
                    &update_frac_trail_recs(state), realized_update_fracs(state), trail_counts(:,state), &
                    &wset_id, l_floor_rho(state), l_state_carried, &
                    &vol_nu_base_even, vol_nu_base_odd, vol_nu_aux_even, vol_nu_aux_odd, &
                    &volname, eonames, res05s(state), res0143s(state), cfars(state), restore_timings, &
                    &frozen_rec=frozen_ctx)
            else if( l_frozen_seed )then
                call restore_state_from_parts(params, build, cline, even_rec, odd_rec, read_even_rec, read_odd_rec, &
                    &sum_rec, state, numlen_part, &
                    &update_frac_trail_recs(state), realized_update_fracs(state), trail_counts(:,state), &
                    &wset_id, l_floor_rho(state), l_state_carried, &
                    &vol_nu_base_even, vol_nu_base_odd, vol_nu_aux_even, vol_nu_aux_odd, &
                    &volname, eonames, res05s(state), res0143s(state), cfars(state), restore_timings, &
                    &frozen_seed=frozen_ctx)
            else
                call restore_state_from_parts(params, build, cline, even_rec, odd_rec, read_even_rec, read_odd_rec, &
                    &sum_rec, state, numlen_part, &
                    &update_frac_trail_recs(state), realized_update_fracs(state), trail_counts(:,state), &
                    &wset_id, l_floor_rho(state), l_state_carried, &
                    &vol_nu_base_even, vol_nu_base_odd, vol_nu_aux_even, vol_nu_aux_odd, &
                    &volname, eonames, res05s(state), res0143s(state), cfars(state), restore_timings)
            endif
            if( L_BENCH_GLOB ) rt_state_restore(state) = toc(t_state)
            if( l_state_carried )then
                ! no sample and no chain: nothing was restored, as for a dropped state
                l_state_dropped(state) = .true.
                call carry_forward_dropped_state()
                call volname%kill
                return
            endif
            if( present(vols)      ) vols(state)      = volname
            if( present(vols_even) ) vols_even(state) = eonames(1)
            if( present(vols_odd)  ) vols_odd(state)  = eonames(2)
            if( L_BENCH_GLOB ) t_state = tic()
            call postprocess_state()
            if( L_BENCH_GLOB ) rt_state_nu(state) = toc(t_state)
            call volname%kill
        end subroutine assemble_state

        subroutine postprocess_state()
            if( l_nonuniform_mode ) call run_state_nonuniform_filter()
            call publish_reference_set(params, build%spproj, build%spproj_field, state, &
                &volname, eonames, refine3D_fsc_fname(state), nu_align_lps(state))
        end subroutine postprocess_state

        subroutine run_state_nonuniform_filter()
            ! the shared assembly-owned NU competition (both backends)
            call nonuniform_filter_state(params, state, vol_nu_base_even, vol_nu_base_odd, &
                &vol_nu_aux_even, vol_nu_aux_odd, use_static_nu_aux_replacement(), res0143s(state), res05s(state), &
                &volname, eonames, nu_align_lps(state), nu_timings)
        end subroutine run_state_nonuniform_filter

        logical function use_static_nu_aux_replacement() result(l_use_aux)
            l_use_aux = nu_aux_member(params)
        end function use_static_nu_aux_replacement

        subroutine collect_restore_timings()
            rt_nu_envmask                = nu_timings%envmask
            rt_nonuniform_filter         = nu_timings%filter
            rt_reduce_partials           = restore_timings%reduce_partials
            rt_sum_eos                   = restore_timings%sum_eos
            rt_restore_eos_and_write_fsc = restore_timings%restore_eos_and_write_fsc
            rt_restore_merged_volume     = restore_timings%restore_merged_volume
            rt_trail_blend_accums        = restore_timings%trail_blend_accums
        end subroutine collect_restore_timings

        subroutine update_project_resolution_metadata()
            integer :: iptcl, istate
            call refresh_state_populations()
            if( params%nstates == 1 )then
                ! a carried-forward state keeps the resolution of the map it carries
                if( .not. l_state_dropped(1) )then
                    call build%spproj_field%set_all2single('res',   res0143s(1))
                    call build%spproj_field%set_all2single('res05', res05s(1))
                    call build%spproj_field%set_all2single('cfar',  cfars(1))
                endif
            else
                do iptcl = 1, build%spproj_field%get_noris()
                    istate = build%spproj_field%get_state(iptcl)
                    if( istate > 0 .and. istate <= params%nstates )then
                        call build%spproj_field%set(iptcl, 'res',   res0143s(istate))
                        call build%spproj_field%set(iptcl, 'res05', res05s(istate))
                        call build%spproj_field%set(iptcl, 'cfar',  cfars(istate))
                    endif
                enddo
            endif
            call update_project_nu_alignment_lowpass()
            if( l_write_project ) call build%spproj%write_segment_inside(params%oritype, params%projfile)
        end subroutine update_project_resolution_metadata

        subroutine update_project_nu_alignment_lowpass()
            logical :: l_included(params%nstates)
            real    :: align_lp
            integer :: istate, selected_state
            if( .not. l_nonuniform_mode ) return
            if( .not. allocated(nu_align_lps) ) return
            if( .not. allocated(state_pops) ) return
            ! Match the classical multi-state policy: the best resolved
            ! populated state determines the single global matching bandwidth.
            l_included = (nu_align_lps > TINY) .and. (state_pops > 0)
            if( NU_DEV_OUTPUT .and. params%part == 1 .and. params%nstates > 1 ) call log_nu_alignment_lowpass_summary(l_included)
            if( .not. any(l_included) )then
                if( any(nu_align_lps > TINY) )then
                    write(logfhandle,'(A)') &
                        &'>>> WARNING: no populated state has a valid NU filter matching low-pass limit'
                endif
                return
            endif
            align_lp       = minval(nu_align_lps, mask=l_included)
            selected_state = 0
            do istate = 1,params%nstates
                if( l_included(istate) .and. abs(nu_align_lps(istate) - align_lp) <= TINY )then
                    selected_state = istate
                    exit
                endif
            enddo
            ! 'lp' is the raw handoff the matcher clips against lpstop;
            ! 'lp_est' records the NU-estimated limit itself for reporting
            call build%spproj_field%set_all2single('lp',     align_lp)
            call build%spproj_field%set_all2single('lp_est', align_lp)
            if( NU_DEV_OUTPUT .and. params%part == 1 )then
                write(logfhandle,'(A,I0,A,F8.3,A)') &
                    &'>>> NU filter project matching low-pass limit from state ', selected_state, ': ', align_lp, ' A'
            endif
        end subroutine update_project_nu_alignment_lowpass

        subroutine log_nu_alignment_lowpass_summary(l_included)
            logical, intent(in) :: l_included(:)
            integer :: istate
            write(logfhandle,'(A)') '>>> NU filter multi-state matching low-pass candidates'
            write(logfhandle,'(A)') '    State       Pop   FSC(A)   NU LP(A)   Used'
            do istate = 1,params%nstates
                write(logfhandle,'(I9,I10,F9.3,F10.3,5X,A)') &
                    &istate, state_pops(istate), res0143s(istate), nu_align_lps(istate), &
                    &merge('yes', 'no ', l_included(istate))
            enddo
        end subroutine log_nu_alignment_lowpass_summary

        subroutine cleanup_context()
            call even_rec%kill
            call odd_rec%kill
            call read_even_rec%kill
            call read_odd_rec%kill
            call sum_rec%kill
            call vol_nu_base_even%kill
            call vol_nu_base_odd%kill
            call vol_nu_aux_even%kill
            call vol_nu_aux_odd%kill
            if( allocated(state_pops)             ) deallocate(state_pops)
            if( allocated(l_state_dropped)        ) deallocate(l_state_dropped)
            if( allocated(res0143s)               ) deallocate(res0143s)
            if( allocated(res05s)                 ) deallocate(res05s)
            if( allocated(cfars)                  ) deallocate(cfars)
            if( allocated(nu_align_lps)           ) deallocate(nu_align_lps)
            if( allocated(update_frac_trail_recs) ) deallocate(update_frac_trail_recs)
            if( allocated(realized_update_fracs)  ) deallocate(realized_update_fracs)
            if( allocated(trail_counts)           ) deallocate(trail_counts)
            if( allocated(l_floor_rho)            ) deallocate(l_floor_rho)
            call wset%kill
            call frozen_ctx%kill
            call carry_ctx%kill
            call volname%kill
            call eonames(1)%kill
            call eonames(2)%kill
            call simple_touch('VOLASSEMBLE_FINISHED')
        end subroutine cleanup_context

        subroutine write_benchmark()
            use simple_bench_io, only: open_bench_report, write_rec3D_assembly_common
            integer :: fnr, istate
            if( .not. L_BENCH_GLOB ) return
            rt_tot = toc(t_tot)
            call open_bench_report(fnr, 'VOLASSEMBLE', iter=params%which_iter)
            write(fnr,'(a)') '*** BENCHMARK CONTEXT ***'
            write(fnr,'(a)')    'volassemble assembly mode             : volume'
            write(fnr,'(a,i0)') 'volassemble nspace                    : ', params%nspace
            write(fnr,'(a,i0)') 'volassemble nstates                   : ', params%nstates
            write(fnr,'(a,i0)') 'volassemble kfrom                     : ', params%kfromto(1)
            write(fnr,'(a,i0)') 'volassemble kto                       : ', params%kfromto(2)
            write(fnr,'(a)') ''
            write(fnr,'(a)') '*** TIMINGS (s) ***'
            write(fnr,'(a,1x,f0.2)') 'volassemble reduce_partials           :', rt_reduce_partials
            write(fnr,'(a,1x,f0.2)') 'volassemble sum_eos                   :', rt_sum_eos
            write(fnr,'(a,1x,f0.2)') 'volassemble restore_eos_and_write_fsc :', &
                rt_restore_eos_and_write_fsc
            write(fnr,'(a,1x,f0.2)') 'volassemble restore_merged_volume     :', rt_restore_merged_volume
            write(fnr,'(a,1x,f0.2)') 'volassemble trail_blend_accums        :', rt_trail_blend_accums
            write(fnr,'(a,1x,f0.2)') 'volassemble nu_evidence_envelope      :', rt_nu_envmask
            write(fnr,'(a,1x,f0.2)') 'volassemble nonuniform_filter         :', rt_nonuniform_filter
            write(fnr,'(a,1x,f0.2)') 'volassemble init_context              :', rt_init_context
            write(fnr,'(a,1x,f0.2)') 'volassemble trail_frac_read           :', rt_trail_frac
            write(fnr,'(a,1x,f0.2)') 'volassemble gridcorr_prep             :', rt_gridcorr
            write(fnr,'(a,1x,f0.2)') 'volassemble update_proj_metadata      :', rt_upd_proj
            write(fnr,'(a,1x,f0.2)') 'volassemble cleanup                   :', rt_cleanup
            write(fnr,'(a,1x,f0.2)') 'volassemble total time                :', rt_tot
            write(fnr,'(a,1x,f0.2)') 'volassemble % accounted for           :', &
                &((rt_reduce_partials + rt_sum_eos + rt_restore_eos_and_write_fsc +               &
                &  rt_restore_merged_volume + rt_trail_blend_accums +                             &
                &  rt_nonuniform_filter +                                                         &
                &  rt_init_context + rt_trail_frac + rt_gridcorr + rt_upd_proj + rt_cleanup)      &
                & / rt_tot) * 100.
            ! parts of the timings above, not added to the accounted-for total
            write(fnr,'(a)') ''
            write(fnr,'(a)') '*** SPLIT TIMINGS (S) ***'
            write(fnr,'(a,1x,f0.2)') 'volassemble nu filter candidate filter :', nu_timings%filtering
            write(fnr,'(a,1x,f0.2)') 'volassemble nu filter objective        :', nu_timings%objective
            write(fnr,'(a,1x,f0.2)') 'volassemble nu filter optimisation     :', nu_timings%optimise
            write(fnr,'(a,1x,f0.2)') 'volassemble nu filter opt. levels      :', nu_timings%opt_levels
            write(fnr,'(a,1x,f0.2)') 'volassemble nu filter opt. Potts       :', nu_timings%opt_potts
            write(fnr,'(a,1x,f0.2)') 'volassemble nu filter composition      :', nu_timings%compose
            do istate = 1,params%nstates
                write(fnr,'(a,i2.2,a,1x,f0.2)') 'volassemble state ', istate, ' restore           :', &
                    &rt_state_restore(istate)
                write(fnr,'(a,i2.2,a,1x,f0.2)') 'volassemble state ', istate, ' nonuniform filter :', &
                    &rt_state_nu(istate)
            enddo
            call write_rec3D_assembly_common(fnr, real(rt_reduce_partials, dp), &
                &real(rt_trail_blend_accums + rt_trail_frac, dp), &
                &real(rt_sum_eos + rt_restore_eos_and_write_fsc + rt_restore_merged_volume, dp), &
                &real(rt_nonuniform_filter, dp), real(rt_upd_proj, dp), real(rt_tot, dp))
            call fclose(fnr)
        end subroutine write_benchmark

    end subroutine volassemble_exec

end module simple_volassemble_strategy
