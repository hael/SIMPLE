!@descr: reconstruct3D_wave: half maps under a single-scatter wave model, solved by nonlinear conjugate gradients from the flat PCG maps
module simple_rec3D_wave_strategy
use iso_fortran_env,            only: int64
use simple_defs,                only: dp, MAXIMGBATCHSZ, logfhandle
use simple_type_defs,           only: ctfparams, CTFFLAG_YES
use simple_error,               only: simple_exception
use simple_string,              only: string
use simple_string_utils,        only: int2str_pad
use simple_fileio,              only: arr2file, fopen, fclose
use simple_syslib,              only: del_file
use simple_timer,               only: timer_int_kind
use simple_rnd,                 only: rnd_key, rnd_scope_key, ensure_run_seed, RND_PROG_WAVE, RND_PASS_CALIBRATE
use simple_parameters,          only: parameters
use simple_builder,             only: builder
use simple_image,               only: image
use simple_imgarr_utils,        only: alloc_imgarr, dealloc_imgarr
use simple_oris,                only: oris
use simple_math_ctf,            only: electron_scale_link
use simple_eo_partition,        only: ensure_field_halves
use simple_nlcg_solver,         only: nlcg_objective, nlcg_solver_options, nlcg_solver_outcome, nlcg_solve
use simple_wave_imaging,        only: WAVE_PROJECTION, WAVE_FIRST_BORN, WAVE_RYTOV, WAVE_MSLICE
use simple_wave_projector,      only: wave_projector
use simple_wave_regularizer,    only: wave_regularizer, wave_start_inv_ssnr, wave_particle_subsets
use simple_reconstructor,       only: reconstructor, pcg_solver_outcome, REC_LAMBDA, REC_OP_KERNEL, &
    &handle_cold_restart_outcome, validate_solved_map, report_rec_solve
use simple_matcher_ptcl_io,     only: prepimgbatch, killimgbatch, ptcl_read_session, rec_state_half, rec_obs_oris, &
    &read_rec_obs_batch, fill_pass_buffer, release_pass_buffer, &
    &pass_buffer_status_name
use simple_image_msk,           only: image_msk
use simple_master_layout,       only: ptcl_buffer_budget
use simple_rec3D_exec,          only: build_rec_state_support, set_rec_solve_support, calculate_rec_state_diagnostics, &
    &accumulate_rec_state_half
use simple_halfmap_diagnostics, only: halfmap_diagnostics_result, write_halfmap_diagnostics, write_support_provenance, &
    &support_provenance_fname
use simple_refine3D_provenance, only: begin_reference_set, publish_reference_set
use simple_refine3D_fnames,     only: refine3D_state_halfvol_fname, refine3D_state_vol_fname, refine3D_fsc_fname, &
    &refine3D_resolution_txt_fbody, refine3D_state_vol_suffix_fname, SPHERE_AVG_SUFFIX
!$ use omp_lib,                 only: omp_get_max_threads
implicit none

public :: exec_rec3D_wave, rec3D_wave_objective
private
#include "simple_local_flags.inc"

! the raw density of a half's flat operator, kept from end_accum for its regularization
type :: raw_density
    real, allocatable :: d(:,:,:)
end type raw_density

! One half's objective in volts: wave data misfit plus the quadratic prior calibrated
! in the wave objective's units. The step subset supplies curvature and line losses.
type, extends(nlcg_objective) :: rec3D_wave_objective
    private
    class(parameters),       pointer     :: params => null()
    class(builder),          pointer     :: build  => null()
    type(wave_projector),    allocatable :: wp
    type(wave_regularizer)               :: spectral
    type(ptcl_read_session), allocatable :: rsess
    type(image),             allocatable :: obs(:)        ! per-thread observation work images
    integer,                 allocatable :: pinds(:)      ! the half's particles, the step subset first
    complex,                 allocatable :: ybatch(:,:,:) ! one batch of observation planes
    complex,                 allocatable :: ysub(:,:,:)   ! the step subset's observation planes
    real,                    allocatable :: supp(:,:,:)   ! the solve support, 0 or 1
    integer                              :: n       = 0, nsub = 0, box = 0, lims2(2,2) = 0, sqlp = 0
    real(dp)                             :: subscale = 1.0_dp, rt_calibration = 0.0_dp
    real                                 :: gain = 1.0    ! g of the scale link
    integer                              :: npasses = 0, nsubpasses = 0, nprobe = 0, nlow = 0
    real(timer_int_kind)                 :: rt_prep = 0.
  contains
    procedure :: new         => objective_new
    procedure :: size        => objective_size
    procedure :: eval        => objective_eval
    procedure :: curvature   => objective_curvature
    procedure :: line_losses => objective_line_losses
    procedure :: precond     => objective_precond
    procedure :: dot         => objective_dot
    procedure :: project     => objective_project
    procedure :: fitted_gain => objective_fitted_gain
    procedure :: kill        => objective_kill
end type rec3D_wave_objective

contains

    ! The prior-free PCG pair supplies the SSNR. Each regularized half starts its wave solve.
    subroutine exec_rec3D_wave( params, build )
        type(parameters), target, intent(inout) :: params
        type(builder),    target, intent(inout) :: build
        type(reconstructor),        allocatable         :: recops(:)
        type(rec3D_wave_objective), allocatable         :: obj
        type(ptcl_read_session),    allocatable         :: rsess
        integer,                    allocatable         :: all_pinds(:), halves(:,:), even_pinds(:), odd_pinds(:), state_pinds(:)
        real,                       allocatable         :: x(:,:,:), xreg(:,:,:), supp(:,:,:)
        real,                       allocatable         :: inv_ssnr(:)
        real,                       allocatable, target :: v(:,:,:)
        real,                       pointer             :: vp(:)
        character(len=4),           parameter           :: HALF_NAMES(2) = ['even', 'odd ']
        integer(int64)                   :: run_seed
        type(rnd_key)                    :: scope
        type(raw_density)                :: d_raws(2)
        type(halfmap_diagnostics_result) :: diag
        type(nlcg_solver_options)        :: opts
        type(nlcg_solver_outcome)        :: outcome
        type(image)                      :: vols(2), unfil(2), avg
        type(string)                     :: fname, volume, half_names_out(2), unfil_names(2), fsc
        type(image_msk)                  :: state_support
        character(len=16)                :: support_kind
        logical                          :: l_state_support
        integer                          :: model, kappa, state, ihalf, nhalf(2), i, buffer_status, nstates_done, lims2(2,2)
        real                             :: gain, scale_volts, state_kv(params%nstates)
        real(dp)                         :: gain_fit, gain_num, gain_den
        select case(trim(params%wave_model))
            case('projection')
                model = WAVE_PROJECTION
            case('first_born')
                model = WAVE_FIRST_BORN
            case('rytov')
                model = WAVE_RYTOV
            case('multislice')
                model = WAVE_MSLICE
            case DEFAULT
                THROW_HARD('unknown wave_model; reconstruct3D_wave')
        end select
        select case(trim(params%ewald))
            case('neg')
                kappa = -1
            case('pos')
                kappa = 1
            case DEFAULT
                kappa = 0
        end select
        if( model == WAVE_PROJECTION .and. kappa /= 0 ) THROW_HARD('wave_model=projection samples the central section: ewald=no')
        if( model == WAVE_MSLICE .and. kappa == 0 ) THROW_HARD('wave_model=multislice propagates through the box: ewald=neg or pos')
        if( params%total_dose <= 0. ) THROW_HARD('total_dose must be positive; reconstruct3D_wave')
        if( trim(params%automsk) /= 'no' ) THROW_HARD('reconstruct3D_wave solves on the mskdiam sphere or mskfile: automsk=no')
        run_seed = ensure_run_seed()
        call read_state_voltages(state_kv)
        ! the gain from relative intensity to the particles, normalised to unit noise at the native box
        gain = sqrt(params%total_dose) * params%smpd
        call ensure_field_halves(build%spproj, params%oritype, params%projfile)
        allocate(all_pinds(build%spproj_field%get_noris()))
        all_pinds = [(i, i = 1, size(all_pinds))]
        call prepimgbatch(params, build, MAXIMGBATCHSZ)
        allocate(rsess)
        call rsess%new(params)
        opts%maxits      = params%maxits
        opts%refine_step = .true.
        opts%verbose     = 1
        nstates_done = 0
        do state = 1, params%nstates
            ! the state's halves
            call rec_state_half(build, state, 0, all_pinds, even_pinds)
            nhalf(1) = size(even_pinds)
            call rec_state_half(build, state, 1, all_pinds, odd_pinds)
            nhalf(2) = size(odd_pinds)
            if( all(nhalf == 0) )then
                write(logfhandle,'(A,I0,A)') '>>> RECONSTRUCT3D_WAVE: STATE ', state, ' has no particles; skipped'
                cycle
            endif
            if( any(nhalf == 0) ) THROW_HARD('a state has particles in one half only; reconstruct3D_wave')
            if( allocated(halves) ) deallocate(halves)
            allocate(halves(maxval(nhalf),2), source=0)
            halves(1:nhalf(1),1) = even_pinds
            halves(1:nhalf(2),2) = odd_pinds
            state_pinds = [even_pinds, odd_pinds]
            ! the state's particles read once into the pass buffer: every later pass copies from it
            buffer_status = fill_pass_buffer(params, build, rsess, size(state_pinds), state_pinds, &
                &ptcl_buffer_budget(params, build%spproj))
            write(logfhandle,'(A,I0,A)') '>>> RECONSTRUCT3D_WAVE: STATE ', state, ' particle buffer: '// &
                &pass_buffer_status_name(buffer_status)
            ! the flat PCG start of each half, and the scale of its map in volts
            allocate(recops(2))
            scale_volts = electron_scale_link(params%total_dose, state_kv(state), params%smpd, params%box)
            call build_rec_state_support(params, state, state_support, l_state_support, support_kind)
            do ihalf = 1, 2
                call base_solve(ihalf, halves(1:nhalf(ihalf),ihalf), vols(ihalf))
            end do
            call calculate_rec_state_diagnostics(state, 'WAVE START', vols(1), vols(2), diag, support_kind)
            call recops(1)%get_solve_support(supp)
            lims2 = recops(1)%get_lims2()
            do ihalf = 1, 2
                call recops(ihalf)%set_ml_prior(diag%fsc, params%tau, params%hp)
                call regularize_start(ihalf, vols(ihalf), xreg)
                call vols(ihalf)%set_rmat(xreg, .false.)
                fname = refine3D_state_vol_suffix_fname(state, '_'//trim(HALF_NAMES(ihalf))//'_flat')
                call vols(ihalf)%write(fname, del_if_exists=.true.)
                call recops(ihalf)%kill
            end do
            deallocate(recops)
            inv_ssnr = wave_start_inv_ssnr(diag%fsc, params%tau)
            do ihalf = 1, 2
                allocate(obj)
                v = vols(ihalf)%get_rmat() * supp / scale_volts
                scope = rnd_scope_key(run_seed, RND_PROG_WAVE, RND_PASS_CALIBRATE, 2*(state-1)+ihalf)
                call obj%new(params, build, halves(1:nhalf(ihalf),ihalf), model, kappa, gain, lims2, v, supp, inv_ssnr, scope)
                opts%tag = 'WAVE STATE '//int2str_pad(state,2)//' '//trim(HALF_NAMES(ihalf))
                vp(1:size(v)) => v
                call nlcg_solve(obj, vp, opts, outcome)
                if( outcome%iteration_count == 0 )then
                    THROW_WARN(trim(opts%tag)//' accepted no wave step; publishing the flat start ('//trim(outcome%stop_reason)//')')
                endif
                nullify(vp)
                gain_fit = obj%fitted_gain(v, gain_num, gain_den)
                call write_wave_diagnostics(state, HALF_NAMES(ihalf), nhalf(ihalf), outcome, gain, gain_fit, gain_num, &
                    &gain_den, obj)
                ! the regularized map and the unfiltered one (the Wiener factor undone), at SIMPLE's scale
                call vols(ihalf)%set_rmat(v * scale_volts, .false.)
                x = v
                call obj%spectral%unshrink(x)
                call unfil(ihalf)%new([params%box_crop,params%box_crop,params%box_crop], params%smpd_crop)
                call unfil(ihalf)%set_rmat(x * supp * scale_volts, .false.)
                call obj%kill
                deallocate(obj)
            end do
            ! the maps, and the FSC of the unfiltered pair
            volume = refine3D_state_vol_fname(state)
            fsc    = refine3D_fsc_fname(state)
            call begin_reference_set(volume)
            ! A wave solve produces neither a PCG startup curve nor a separate spherical replay.
            call del_file(fsc//'.sphere')
            call del_file(refine3D_state_vol_suffix_fname(state, SPHERE_AVG_SUFFIX))
            do ihalf = 1, 2
                half_names_out(ihalf) = refine3D_state_halfvol_fname(state, trim(HALF_NAMES(ihalf)))
                unfil_names(ihalf)    = refine3D_state_halfvol_fname(state, trim(HALF_NAMES(ihalf)), unfil=.true.)
                call vols(ihalf)%write(half_names_out(ihalf), del_if_exists=.true.)
                call unfil(ihalf)%write(unfil_names(ihalf), del_if_exists=.true.)
            end do
            call avg%copy(vols(1))
            call avg%add(vols(2))
            call avg%mul(0.5)
            call avg%write(volume, del_if_exists=.true.)
            call write_support_provenance(volume, l_state_support, 'regularized', support_kind)
            call calculate_rec_state_diagnostics(state, 'WAVE', unfil(1), unfil(2), diag, support_kind)
            call arr2file(diag%fsc, fsc)
            call write_halfmap_diagnostics(diag, refine3D_resolution_txt_fbody(state))
            call publish_reference_set(params, build%spproj, build%spproj_field, state, &
                &[volume, half_names_out, fsc, support_provenance_fname(volume), unfil_names], align_lp=0.)
            call build%spproj%add_fsc2os_out(fsc, state, params%box_crop)
            call build%spproj%add_vol2os_out(volume, params%smpd_crop, state, 'vol')
            call release_pass_buffer
            do ihalf = 1, 2
                call vols(ihalf)%kill
                call unfil(ihalf)%kill
            end do
            call avg%kill
            call state_support%kill_bimg
            nstates_done = nstates_done + 1
        end do
        if( nstates_done == 0 ) THROW_HARD('no state has particles; reconstruct3D_wave')
        call build%spproj%write_segment_inside('out', params%projfile)
        call rsess%kill
        call killimgbatch(build)

    contains

        ! The flat start and its wave solve must share the same signed CTF and scale.
        subroutine read_state_voltages( voltages )
            real, intent(out) :: voltages(params%nstates)
            type(ctfparams) :: ctfparms
            integer         :: particle, particle_state
            voltages = 0.
            do particle = 1, build%spproj_field%get_noris()
                particle_state = build%spproj_field%get_state(particle)
                if( particle_state < 1 .or. particle_state > params%nstates ) cycle
                ctfparms = build%spproj%get_ctfparams(params%oritype, particle)
                if( ctfparms%ctfflag /= CTFFLAG_YES )&
                    &THROW_HARD('reconstruct3D_wave requires uncorrected particles with CTF metadata (ctf=yes)')
                if( .not. (ctfparms%kv > 0.) ) THROW_HARD('reconstruct3D_wave requires positive accelerating voltage')
                if( voltages(particle_state) == 0. ) voltages(particle_state) = ctfparms%kv
                if( abs(ctfparms%kv - voltages(particle_state)) > 1.e-3 )&
                    &THROW_HARD('the particles of a state differ in voltage; reconstruct3D_wave')
            end do
        end subroutine read_state_voltages

        ! the flat PCG solve of one half from its particle pass (the PCG worker's accumulation and the master's
        ! base solve in one process); recops(ihalf_here) keeps its finalized operator for the regularization
        subroutine base_solve( ihalf_here, pinds_here, vol )
            integer,     intent(in)    :: ihalf_here, pinds_here(:)
            type(image), intent(inout) :: vol
            real, allocatable :: rel_res_hist(:), xbase(:,:,:)
            type(pcg_solver_outcome) :: rec_outcome
            real(timer_int_kind)     :: rt_prep
            integer(timer_int_kind)  :: t0, t1, rate
            integer                  :: niters
            call system_clock(t0, rate)
            associate( op => recops(ihalf_here) )
                call op%new(params%box_crop, params%smpd_crop, REC_LAMBDA, fft_nthreads=params%nthr)
                call set_rec_solve_support(op, params, state_support, l_state_support)
                rt_prep = 0.
                call accumulate_rec_state_half(params, build, rsess, pinds_here, op, rt_prep)
                call op%end_accum(.true., d_raws(ihalf_here)%d)
                call op%set_op_mode(REC_OP_KERNEL)
                allocate(xbase(params%box_crop,params%box_crop,params%box_crop), source=0.0)
                call op%solve_with_cold_restart(xbase, .false., params%maxits_rec, params%rtol, rel_res_hist, niters, rec_outcome)
                call handle_cold_restart_outcome(rec_outcome, 'wave start', trim(HALF_NAMES(ihalf_here)), 'base')
                call validate_solved_map(xbase, 'wave start', state, trim(HALF_NAMES(ihalf_here)), 'base')
                call system_clock(t1)
                call report_rec_solve('WAVE START', state, trim(HALF_NAMES(ihalf_here)), 'base', size(pinds_here), &
                    &real(t1-t0,dp)/real(rate,dp))
            end associate
            call vol%new([params%box_crop,params%box_crop,params%box_crop], params%smpd_crop)
            call vol%set_rmat(xbase, .false.)
            deallocate(xbase)
        end subroutine base_solve

        ! the regularized flat map of a half: its operator under the ML prior (set_ml_prior first), the
        ! closed-form shrink of the base map and maxits_ml coupled iterations, as the PCG master's
        subroutine regularize_start( ihalf_here, vol, xout )
            integer,           intent(in)    :: ihalf_here
            type(image),       intent(in)    :: vol
            real, allocatable, intent(inout) :: xout(:,:,:)
            real, allocatable :: rel_res_hist(:), x_cf(:,:,:)
            type(pcg_solver_outcome) :: rec_outcome
            integer(timer_int_kind)  :: t0, t1, rate
            integer                  :: niters
            call system_clock(t0, rate)
            call recops(ihalf_here)%regularize_finalized(d_raws(ihalf_here)%d)
            call recops(ihalf_here)%set_op_mode(REC_OP_KERNEL)
            xout = vol%get_rmat()
            call recops(ihalf_here)%solve_regularized(xout, params%maxits_ml, rel_res_hist, niters, rec_outcome, x_cf)
            call handle_cold_restart_outcome(rec_outcome, 'wave start', trim(HALF_NAMES(ihalf_here)), 'ml')
            call validate_solved_map(xout, 'wave start', state, trim(HALF_NAMES(ihalf_here)), 'ml')
            call system_clock(t1)
            call report_rec_solve('WAVE START', state, trim(HALF_NAMES(ihalf_here)), 'ml', nhalf(ihalf_here), &
                &real(t1-t0,dp)/real(rate,dp))
            if( allocated(x_cf) ) deallocate(x_cf)
        end subroutine regularize_start

        subroutine write_wave_diagnostics( state_here, half, nptcls, res, g, g_fit, g_num, g_den, objective )
            integer,                    intent(in) :: state_here, nptcls
            character(len=*),           intent(in) :: half
            type(nlcg_solver_outcome),  intent(in) :: res
            real,                       intent(in) :: g
            real(dp),                   intent(in) :: g_fit, g_num, g_den
            type(rec3D_wave_objective), intent(in) :: objective
            type(string) :: dname
            integer      :: funit, it
            dname = 'reconstruct3D_wave_state'//int2str_pad(state_here,2)//'_'//trim(half)//'_diagnostics.txt'
            call fopen(funit, file=dname, status='replace', action='write')
            write(funit,'(A,A)')      'wave_model=',        trim(params%wave_model)
            write(funit,'(A,A)')      'ewald=',             trim(params%ewald)
            write(funit,'(A,I0)')     'run_seed=', run_seed
            write(funit,'(A,I0)')     'nptcls=',            nptcls
            write(funit,'(A,I0)')     'step_subset=',       objective%nsub
            write(funit,'(A,I0)')     'band_probe_subset=', objective%nprobe
            write(funit,'(A,I0)')     'low_probe_subset=',  objective%nlow
            write(funit,'(A,ES14.6)') 'curvature_seconds=', objective%rt_calibration
            write(funit,'(A,ES14.6)') 'gain_dose=',         g
            write(funit,'(A,ES14.6)') 'gain_fitted=',       g_fit
            write(funit,'(A,ES14.6)') 'gain_fit_num=',      g_num
            write(funit,'(A,ES14.6)') 'gain_fit_den=',      g_den
            write(funit,'(A,ES14.6)') 'map_scale_per_volt=', scale_volts
            write(funit,'(A,A)')      'stop_reason=',       trim(res%stop_reason)
            write(funit,'(A,I0)')     'iteration_count=',   res%iteration_count
            write(funit,'(A,I0)')     'restarts=',          res%restarts
            write(funit,'(A,I0)')     'backtracks=',        res%backtracks
            write(funit,'(A,I0)')     'full_passes=',       objective%npasses
            write(funit,'(A,I0)')     'subset_passes=',     objective%nsubpasses
            write(funit,'(A,ES20.12)') 'initial_loss=',     res%initial_loss
            do it = 1, res%iteration_count
                write(funit,'(A,I0,A,ES20.12,A,ES12.4,A,ES12.4,A,ES12.4)') 'iter=', it, ' loss=', res%loss_history(it), &
                    &' step=', res%step_history(it), ' gn_step=', res%gn_step_history(it), &
                    &' grad_rel=', res%grad_history(it)
            end do
            call objective%spectral%write_spectrum(funit, diag%fsc, objective%nprobe, objective%nlow)
            call fclose(funit)
            write(logfhandle,'(A,I0,A,A,A,F9.4,A,F9.4)') '>>> RECONSTRUCT3D_WAVE: STATE ', state_here, ' HALF ', trim(half), &
                &' GAIN FROM DOSE ', g, '  GAIN FITTED ', real(g_fit)
        end subroutine write_wave_diagnostics

    end subroutine exec_rec3D_wave

    ! THE OBJECTIVE

    subroutine objective_new( self, params, build, pinds_here, model, kappa_here, gain_here, lims2, start, support, inv_ssnr, scope )
        class(rec3D_wave_objective), intent(inout) :: self
        class(parameters), target,   intent(inout) :: params
        class(builder),    target,   intent(inout) :: build
        integer,                     intent(in)    :: pinds_here(:), model, kappa_here, lims2(2,2)
        real,                        intent(in)    :: gain_here, start(:,:,:), support(:,:,:), inv_ssnr(0:)
        type(rnd_key),               intent(in)    :: scope
        type(oris)              :: selection
        integer(timer_int_kind) :: t0, t1, rate
        integer                 :: i, batchlims(2), nthr
        call self%kill
        self%params => params
        self%build  => build
        self%n      =  size(pinds_here)
        self%box    =  params%box_crop
        self%supp   =  support
        self%gain   =  gain_here
        self%pinds = pinds_here
        call wave_particle_subsets(scope, self%pinds, self%nsub, self%nprobe, self%nlow)
        self%subscale = real(self%n,dp) / real(self%nsub,dp)
        ! the half's particles at the cropped box, the same selection the start solve used
        allocate(self%wp)
        ! winsz: the KB window half-width of the operator's lattice (KBWINSZ by default, PCG's three taps)
        call self%wp%new(params%box_crop, params%smpd_crop, model, kappa_here, gain_here, fft_nthreads=params%nthr, &
            &winsz=params%winsz)
        call self%wp%set_sym(build%pgrpsyms)
        call rec_obs_oris(params, build, self%pinds, selection)
        ! no shell weights: the particles' noise is white at unit variance, as the start solve takes it
        call self%wp%prep_particles(selection)
        call selection%kill
        call system_clock(t0, rate)
        call self%spectral%new(self%wp, start, self%supp, inv_ssnr, params%smpd_crop, params%nthr, self%n, &
            &self%nprobe, self%nlow, scope)
        call system_clock(t1)
        self%rt_calibration = real(t1-t0,dp) / real(rate,dp)
        write(logfhandle,'(A,F10.3,A)') '>>> WAVE CURVATURE CALIBRATION: ', self%rt_calibration, ' s'
        self%lims2 = lims2
        self%sqlp  = self%lims2(1,2)**2
        allocate(self%ybatch(self%lims2(1,1):self%lims2(1,2), self%lims2(2,1):self%lims2(2,2), MAXIMGBATCHSZ))
        allocate(self%ysub(self%lims2(1,1):self%lims2(1,2), self%lims2(2,1):self%lims2(2,2), self%nsub))
        nthr = 1
        !$ nthr = omp_get_max_threads()
        call alloc_imgarr(nthr, [params%box_crop,params%box_crop,1], params%smpd_crop, self%obs)
        allocate(self%rsess)
        call self%rsess%new(params)
        ! the step subset's planes, read once
        do i = 1, self%nsub, MAXIMGBATCHSZ
            batchlims = [i, min(self%nsub, i+MAXIMGBATCHSZ-1)]
            call read_rec_obs_batch(params, build, self%rsess, self%pinds, batchlims, self%obs, self%lims2, self%sqlp, &
                &self%ysub(:,:,batchlims(1):batchlims(2)), self%rt_prep)
        end do
    end subroutine objective_new

    integer function objective_size( self ) result( n )
        class(rec3D_wave_objective), intent(in) :: self
        n = self%box**3
    end function objective_size

    ! L(x) and its gradient: one pass over the half's particles
    subroutine objective_eval( self, x, loss, g )
        class(rec3D_wave_objective), intent(inout) :: self
        real, contiguous, target,    intent(in)    :: x(:)
        real(dp),                    intent(out)   :: loss
        real, contiguous, target,    intent(out)   :: g(:)
        real, pointer     :: x3(:,:,:), g3(:,:,:)
        real, allocatable :: q(:,:,:)
        integer :: i, nb, batchlims(2)
        x3(1:self%box,1:self%box,1:self%box) => x
        g3(1:self%box,1:self%box,1:self%box) => g
        call self%wp%set_volume(x3)
        call self%wp%begin_grad
        loss = 0.0_dp
        do i = 1, self%n, MAXIMGBATCHSZ
            batchlims = [i, min(self%n, i+MAXIMGBATCHSZ-1)]
            nb = batchlims(2) - batchlims(1) + 1
            call read_rec_obs_batch(self%params, self%build, self%rsess, self%pinds, batchlims, self%obs, self%lims2, &
                &self%sqlp, self%ybatch, self%rt_prep)
            loss = loss + self%wp%loss_grad(self%ybatch(:,:,1:nb), nb, i)
        end do
        call self%wp%get_grad(g3)
        q    = self%spectral%apply_prior(x3)
        loss = loss + 0.5_dp * sum(real(x3,dp) * real(q,dp))
        g3   = g3 + q
        self%npasses = self%npasses + 1
    end subroutine objective_eval

    ! the Gauss-Newton curvature along d at x on the step subset, scaled to the half, plus the prior's
    real(dp) function objective_curvature( self, x, d ) result( curv )
        class(rec3D_wave_objective), intent(inout) :: self
        real, contiguous, target,    intent(in)    :: x(:), d(:)
        real, pointer     :: x3(:,:,:), d3(:,:,:)
        real, allocatable :: q(:,:,:)
        x3(1:self%box,1:self%box,1:self%box) => x
        d3(1:self%box,1:self%box,1:self%box) => d
        call self%wp%set_volume(x3)
        call self%wp%set_direction(d3)
        curv = self%subscale * self%wp%curvature(self%nsub, 1)
        q    = self%spectral%apply_prior(d3)
        curv = curv + sum(real(d3,dp) * real(q,dp))
        self%nsubpasses = self%nsubpasses + 1
    end function objective_curvature

    ! L(x + t(j) d) on the step subset, its data term scaled to the half
    subroutine objective_line_losses( self, x, d, t, losses )
        class(rec3D_wave_objective), intent(inout) :: self
        real, contiguous, target,    intent(in)    :: x(:), d(:)
        real(dp),                    intent(in)    :: t(:)
        real(dp),                    intent(out)   :: losses(:)
        real, pointer     :: x3(:,:,:), d3(:,:,:)
        real, allocatable :: qx(:,:,:), qd(:,:,:)
        real(dp) :: pxx, pxd, pdd
        x3(1:self%box,1:self%box,1:self%box) => x
        d3(1:self%box,1:self%box,1:self%box) => d
        call self%wp%set_volume(x3)
        call self%wp%set_direction(d3)
        call self%wp%line_losses(self%ysub, self%nsub, 1, t, losses)
        qx  = self%spectral%apply_prior(x3)
        qd  = self%spectral%apply_prior(d3)
        pxx = sum(real(x3,dp) * real(qx,dp))
        pxd = sum(real(x3,dp) * real(qd,dp))
        pdd = sum(real(d3,dp) * real(qd,dp))
        losses = self%subscale * losses + 0.5_dp * (pxx + 2.0_dp * t * pxd + t**2 * pdd)
        self%nsubpasses = self%nsubpasses + 1
    end subroutine objective_line_losses

    subroutine objective_precond( self, r, z )
        class(rec3D_wave_objective), intent(inout) :: self
        real, contiguous, target,    intent(in)    :: r(:)
        real, contiguous, target,    intent(out)   :: z(:)
        real, pointer :: r3(:,:,:), z3(:,:,:)
        r3(1:self%box,1:self%box,1:self%box) => r
        z3(1:self%box,1:self%box,1:self%box) => z
        z3 = self%spectral%apply_preconditioner(r3)
    end subroutine objective_precond

    real(dp) function objective_dot( self, a, b ) result( value )
        class(rec3D_wave_objective), intent(in) :: self
        real, contiguous, target,    intent(in) :: a(:), b(:)
        value = sum(real(a,dp) * real(b,dp))
    end function objective_dot

    subroutine objective_project( self, v )
        class(rec3D_wave_objective), intent(inout) :: self
        real, contiguous, target,    intent(inout) :: v(:)
        real, pointer :: v3(:,:,:)
        v3(1:self%box,1:self%box,1:self%box) => v
        v3 = v3 * self%supp
    end subroutine objective_project

    ! The gain the data prefer (a diagnostic): the one-scalar fit of the data's nonlinear part
    ! at v over the half (wave_projector%gain_terms), with its two sums; zero when the fit of the nonlinear
    ! part is not positive (the data hold no measurable nonlinear part)
    real(dp) function objective_fitted_gain( self, v, snum, sden ) result( g_fit )
        class(rec3D_wave_objective), intent(inout) :: self
        real,                        intent(in)    :: v(self%box,self%box,self%box)
        real(dp),                    intent(out)   :: snum, sden
        real(dp), allocatable :: num(:), den(:)
        integer :: i, nb, ib, batchlims(2)
        call self%wp%set_volume(v)
        allocate(num(MAXIMGBATCHSZ), den(MAXIMGBATCHSZ))
        snum = 0.0_dp
        sden = 0.0_dp
        do i = 1, self%n, MAXIMGBATCHSZ
            batchlims = [i, min(self%n, i+MAXIMGBATCHSZ-1)]
            nb = batchlims(2) - batchlims(1) + 1
            call read_rec_obs_batch(self%params, self%build, self%rsess, self%pinds, batchlims, self%obs, self%lims2, &
                &self%sqlp, self%ybatch, self%rt_prep)
            call self%wp%gain_terms(self%ybatch(:,:,1:nb), nb, i, num(1:nb), den(1:nb))
            do ib = 1, nb
                snum = snum + num(ib)
                sden = sden + den(ib)
            end do
        end do
        g_fit = 0.0_dp
        if( snum > 0.0_dp ) g_fit = real(self%gain,dp) * sden / snum
    end function objective_fitted_gain

    ! idempotent
    subroutine objective_kill( self )
        class(rec3D_wave_objective), intent(inout) :: self
        if( allocated(self%wp) )then
            call self%wp%kill
            deallocate(self%wp)
        endif
        if( allocated(self%rsess) )then
            call self%rsess%kill
            deallocate(self%rsess)
        endif
        if( allocated(self%obs)    ) call dealloc_imgarr(self%obs)
        if( allocated(self%pinds)  ) deallocate(self%pinds)
        if( allocated(self%ybatch) ) deallocate(self%ybatch)
        if( allocated(self%ysub)   ) deallocate(self%ysub)
        if( allocated(self%supp)   ) deallocate(self%supp)
        call self%spectral%kill
        nullify(self%params, self%build)
        self%n = 0; self%nsub = 0; self%box = 0
        self%subscale = 1.0_dp; self%gain = 1.0
        self%npasses = 0; self%nsubpasses = 0; self%nprobe = 0; self%nlow = 0
        self%rt_calibration = 0.0_dp
        self%rt_prep = 0.
    end subroutine objective_kill

end module simple_rec3D_wave_strategy
