!@descr: for checking convergence of 2D and 3D search
module simple_convergence
use simple_core_module_api
use simple_cmdline, only: cmdline
use simple_progress
implicit none

public :: convergence
public :: run_all_convergence_tests
public :: cont_particle_stable
private

integer, parameter :: STAGE_PLATEAU_PATIENCE = 3      ! solve3D stage plateau exit: iterations without gain on the stage's best
real,    parameter :: STAGE_PLATEAU_MI_GAIN  = 0.02   ! accumulated orientation-overlap gain above the last accepted high
real,    parameter :: STAGE_PLATEAU_MI_REL   = 0.1    ! the same as a fraction, above the last high such a gain reached
real,    parameter :: FRAC_SRCH_FULL         = 99.999 ! % search space scanned at which every particle saw every reference (the row is then not printed)

type convergence
    private
    type(stats_struct) :: score     ! objective function stats
    type(stats_struct) :: dist      ! angular distance stats
    type(stats_struct) :: dist_inpl ! in-plane angular distance stats
    type(stats_struct) :: frac_srch ! fraction of search space scanned stats
    type(stats_struct) :: shincarg  ! shift increment
    type(stats_struct) :: lp        ! low-pass limit
    type(stats_struct) :: lp_est    ! low-pass limit, estimated
    type(stats_struct) :: res       ! resolution @ FSC=0.143
    type(stats_struct) :: res05     ! resolution @ FSC=0.5
    integer            :: iteration              = 0  ! current interation
    real               :: mi_class               = 0. ! class parameter distribution overlap
    real               :: mi_proj                = 0. ! projection parameter distribution overlap
    real               :: mi_state               = 0. ! state parameter distribution overlap
    real               :: frac_greedy            = 0. ! fraction of greedy searches
    real               :: cont_inpl_improved_pct = 0. ! continuous in-plane runs that improved (%)
    integer            :: cont_inpl_attempts     = 0  ! continuous in-plane runs attempted
    real               :: pose_cont_improved_pct = 0. ! continuous pose runs that improved (%)
    integer            :: pose_cont_attempts     = 0  ! continuous pose runs attempted
    integer            :: cont_streak_g0         = 0  ! refine=cont: sample generation the passing streak began with (0: none)
    real               :: cont_stable_pct        = 0. ! refine=cont: stable particles of the least stable state (%)
    real               :: cont_coverage_pct      = 0. ! refine=cont: active particles sampled during the streak (%)
    real               :: progress               = 0. ! progress estimation
    integer            :: prob_beta_tail_start   = 0  ! the probability tables' annealing tail to prob_beta_end: its first iteration (0: the run still searches at prob_beta); set when the overlap or the resolution stops gaining, or by the budget before an iteration's draws (start_budget_tail)
    integer            :: res_hist_iter(2)       = 0  ! the iterations of the last two checks (the latest first; 0: none), for the gain test two iterations back
    real               :: res05_hist(2)          = 0. ! their FSC=0.5 resolutions
    real               :: res143_hist(2)         = 0. ! their FSC=0.143 resolutions
    integer            :: res_best_startit       = 0  ! startit of the stage the bests belong to (0: none)
    integer            :: res_best_iter          = 0  ! the iteration that last improved either best
    real               :: res05_best             = 0. ! the stage's finest FSC=0.5 resolution so far
    real               :: res143_best            = 0. ! the stage's finest FSC=0.143 resolution so far
    integer            :: mi_gain_startit        = 0  ! stage owning the overlap progress
    integer            :: mi_gain_iter           = 0  ! last significant overlap gain in this stage
    real               :: mi_proj_anchor         = 0. ! overlap at the last gain of STAGE_PLATEAU_MI_GAIN
    real               :: mi_proj_anchor_rel     = 0. ! overlap at the last gain of STAGE_PLATEAU_MI_REL
    real, allocatable  :: res05_hist_s(:,:)           ! (2, nstates) per state FSC=0.5 of the same two checks (nstates > 1)
    real, allocatable  :: res143_hist_s(:,:)          ! (2, nstates) per state FSC=0.143
    ! the state readout of the probabilistic assignment's joint draw over states and directions (set_state_readout),
    ! written to STATS_FILE by the next check_conv3D and cleared there
    logical            :: l_state_readout = .false.
    real               :: state_neff_draw = 0.        ! mean effective number of states at the draw's factor
    real               :: state_neff_phys = 0.        ! the same at factor 1
    real               :: state_mode_frac = 0.        ! fraction of the draws in the row mode's state
    real, allocatable  :: state_mass_unref(:)         ! per state its block's tempered mass share on unrefined entries (< 0: none)
  contains
    procedure          :: check_conv2D
    procedure, nopass  :: print_verdict
    procedure          :: check_conv3D
    procedure          :: print_iteration
    procedure          :: append_stats
    procedure          :: plot_projdirs
    procedure          :: calc_pass_scores
    procedure          :: calc_cont_pose_stats
    procedure          :: check_cont_conv
    procedure          :: get
    procedure          :: anneal_tail_start
    procedure          :: start_budget_tail
    procedure          :: set_state_readout
    procedure, private :: res_two_back
    procedure, private :: res_two_back_state
    procedure, private :: states_stalled
    procedure, private :: record_res
    procedure, private :: stage_plateau
    procedure, private :: stage_pose_stalled
end type convergence

interface
    ! white-box tests (submodule simple_convergence_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_convergence_tests()
    end subroutine run_all_convergence_tests
end interface

contains

    subroutine print_iteration( self, which_iter )
        class(convergence), intent(inout) :: self
        integer,            intent(in)    :: which_iter
        self%iteration = which_iter
        write(logfhandle,'(A)')   '>>>'
        write(logfhandle,'(A,I6)')'>>> ITERATION ', which_iter
        write(logfhandle,'(A)')   '>>>'
    end subroutine print_iteration

    function check_conv2D( self, params, cline, os, ncls, msk ) result( converged )
        use simple_parameters, only: parameters
        use simple_defs,       only: PROB_BETA_TAIL
        class(convergence), intent(inout) :: self
        class(parameters),  intent(inout) :: params
        class(cmdline),     intent(inout) :: cline
        class(oris),        intent(inout) :: os
        integer,            intent(in)    :: ncls
        real,               intent(in)    :: msk
        real,    allocatable :: updatecnts(:), states(:), scores(:), sampled(:)
        logical, allocatable :: mask(:)
        type(oris)        :: ostats
        type(string)      :: s_ratio, cont_ratio, numstr
        character(len=96) :: beta_str
        integer           :: n, nptcls, nsampled, nactive
        real              :: overlap_lim, fracsrch_lim, realized_update_frac
        real              :: percen_sampled, percen_updated, percen_avg, sampled_lb
        logical           :: converged, chk4conv, cont_stats_available, l_tail_run
        601 format(A,1X,F12.3)
        602 format(A,1X,F12.3,1X,A)
        604 format(A,1X,F12.3,1X,F12.3,1X,F12.3,1X,F12.3)
        609 format(A)
        states         = os%get_all('state')
        scores         = os%get_all('corr')
        updatecnts     = os%get_all('updatecnt')
        sampled        = os%get_all('sampled')
        n              = size(states)
        nptcls         = count(states > 0.5)
        sampled_lb     = maxval(sampled) - 0.5
        nactive        = count(states > 0.5)
        nsampled       = count(sampled > sampled_lb .and. states > 0.5)
        percen_sampled = (real(nsampled) / real(nptcls)) * 100.
        percen_updated = (real(count(updatecnts > 0.5 .and. states > 0.5)) / real(nptcls)) * 100.
        percen_avg     = percen_sampled
        if( params%l_update_frac )then
            allocate(mask(n), source=sampled    > sampled_lb .and. states > 0.5)
        else
            allocate(mask(n), source=updatecnts > 0.5 .and. states > 0.5)
        endif
        call os%stats('corr',      self%score,     mask=mask)
        call os%stats('dist_inpl', self%dist_inpl, mask=mask)
        call os%stats('frac',      self%frac_srch, mask=mask)
        call os%stats('shincarg',  self%shincarg,  mask=mask)
        call os%stats('lp',        self%lp,        mask=mask)
        call os%stats('lp_est',    self%lp_est,    mask=mask)
        call os%stats('res',       self%res,       mask=mask)
        self%mi_class = os%get_avg('mi_class',     mask=mask)
        call calc_continuous_inplane_stats(self, os, mask, cont_stats_available)
        ! overlaps and particle updates
        s_ratio = '('//int2str(nsampled)//'/'//int2str(nactive)//')'
        write(logfhandle,609) '>>>'
        write(logfhandle,601) '>>> CLASS OVERLAP                             ', self%mi_class
        write(logfhandle,602) '>>> % PARTICLES SAMPLED THIS ITERATION        ', percen_sampled, s_ratio%to_char()
        write(logfhandle,601) '>>> % PARTICLES UPDATED SO FAR                ', percen_updated
        write(logfhandle,601) '>>> % PARTICLES USED FOR UPDATING THE MODEL   ', percen_avg
        ! rows that say nothing are left out: no continuous run, no shift searched, every reference scanned
        if( cont_stats_available .and. self%cont_inpl_attempts > 0 )then
            cont_ratio = '('//int2str(self%cont_inpl_attempts)//' attempts)'
            write(logfhandle,602) '>>> % CONTINUOUS IN-PLANE RUNS IMPROVED       ', &
                &self%cont_inpl_improved_pct, cont_ratio%to_char()
        endif
        write(logfhandle,604) '>>> IN-PLANE DIST    (DEG)   AVG/SDEV/MIN/MAX ', self%dist_inpl%avg, self%dist_inpl%sdev, self%dist_inpl%minv, self%dist_inpl%maxv
        if( self%shincarg%maxv > 0. )then
            write(logfhandle,604) '>>> SHIFT INCR ARG           AVG/SDEV/MIN/MAX ', self%shincarg%avg,  self%shincarg%sdev,  self%shincarg%minv,  self%shincarg%maxv
        endif
        if( self%frac_srch%minv < FRAC_SRCH_FULL )then
            write(logfhandle,604) '>>> % SEARCH SPACE SCANNED   AVG/SDEV/MIN/MAX ', self%frac_srch%avg, self%frac_srch%sdev, self%frac_srch%minv, self%frac_srch%maxv
        endif
        ! one low-pass for every particle: the particles' lp field, since the distributed master never sets params%lp
        write(logfhandle,601) '>>> MATCHING  LOW-PASS LIMIT (THIS ITERATION) ', self%lp%avg
        if( self%lp_est%maxv > TINY )then
            write(logfhandle,604) '>>> ESTIMATED LOW-PASS LIMIT AVG/SDEV/MIN/MAX ', self%lp_est%avg,    self%lp_est%sdev,    self%lp_est%minv,    self%lp_est%maxv
        endif
        write(logfhandle,604) '>>> RESOLUTION @ FSC=0.143   AVG/SDEV/MIN/MAX ', self%res%avg,       self%res%sdev,       self%res%minv,       self%res%maxv
        ! score
        write(logfhandle,604) '>>> SCORE [0,1]              AVG/SDEV/MIN/MAX ', self%score%avg, self%score%sdev, self%score%minv, self%score%maxv
        write(logfhandle,609) '>>> -------------------- SETTINGS --------------------'
        write(logfhandle,609) '>>> | REFINEMENT MODE               | '//trim(params%refine)
        if( params%l_prob_align_mode )then
            ! the probability tables' posterior draws: the tempering factor of this iteration, and the annealing tail
            ! once the class overlap converges (exec_refine2D sets the factor; the tail as in check_conv3D)
            if( self%prob_beta_tail_start > 0 )then
                write(beta_str,'(F6.3,A,I0,A,I0,A,F6.3,A)') params%prob_beta, ' (annealing tail ',&
                    &min(PROB_BETA_TAIL, params%which_iter - self%prob_beta_tail_start + 1), '/', PROB_BETA_TAIL,&
                    &' to ', params%prob_beta_end, ')'
            else if( params%prob_beta_end > TINY .and. abs(params%prob_beta_end - params%prob_beta) > TINY )then
                write(beta_str,'(F6.3,A,F6.3,A)') params%prob_beta, ' (annealing to ', params%prob_beta_end,&
                    &' once the class overlap converges)'
            else
                write(beta_str,'(F6.3,A)') params%prob_beta, ' (flat)'
            endif
            write(logfhandle,609) '>>> | POSTERIOR DRAW BETA           | '//trim(adjustl(beta_str))
        endif
        if( trim(params%gauref).eq.'yes' )then
            write(logfhandle,609) '>>> | GAU REGULARIZATION            | on'
        else
            write(logfhandle,609) '>>> | GAU REGULARIZATION            | off'
        endif
        if( params%l_ml_reg )then
            numstr = string(params%tau)
            write(logfhandle,609) '>>> | ML  REGULARIZATION            | on, TAU '//numstr%to_char()
        else
            write(logfhandle,609) '>>> | ML  REGULARIZATION            | off'
        endif
        write(logfhandle,609) '>>> | FILTER MODE                   | '//trim(params%filt_mode)
        if( params%l_update_frac )then
            numstr = string(params%update_frac)
            write(logfhandle,609) '>>> | REQUESTED UPDATE FRACTION     | '//numstr%to_char()
            realized_update_frac = real(count(mask)) / real(count(updatecnts > 0.5 .and. states > 0.5))
            numstr = string(realized_update_frac)
            write(logfhandle,609) '>>> | REALIZED  UPDATE FRACTION     | '//numstr%to_char()
        endif
        write(logfhandle,609) '>>> --------------------------------------------------'
        ! dynamic shift search range update
        if( self%frac_srch%avg >= FRAC_SH_LIM )then
            if( cline%defined('trs') .or. params%trs >  MINSHIFT)then
                ! no change: bound was explicitely defined or is large enough
            else
                ! determine shift bounds
                params%trs = MSK_FRAC*msk
                params%trs = max(MINSHIFT,params%trs)
                params%trs = min(MAXSHIFT,params%trs)
                ! set shift search flag
                params%l_doshift = .true.
            endif
        endif
        converged = .false.
        chk4conv  = .true.
        if( cline%defined('converge') )then
            if( cline%get_carg('converge') .eq. 'no' )then
                ! never converge
                chk4conv = .false.
            else
                ! to indicate that we need to check for convergence
                chk4conv = .true.
            endif
        endif
        if( chk4conv )then
            ! determine convergence
            if( ncls > 1 )then
                converged = .false.
                ! set limits for convergence
                if( (params%l_update_frac) .or. (params%stream2d.eq.'yes') )then
                    overlap_lim  = OVERLAP_2D_FRAC
                    fracsrch_lim = FRACSRCHSPACE_FRAC
                else if( trim(params%tseries) .eq. 'yes' )then
                    overlap_lim  = OVERLAP_2D_NANO
                else
                    overlap_lim  = OVERLAP_2D
                    fracsrch_lim = FRACSRCHSPACE_2D
                endif
                ! override if present on command line
                if( cline%defined('overlap')  ) overlap_lim  = cline%get_rarg('overlap')
                if( cline%defined('fracsrch') ) fracsrch_lim = cline%get_rarg('fracsrch')
                ! test for convergence
                if( trim(params%refine).eq.'inpl' )then
                    converged = self%dist_inpl%avg < 0.5
                else if( (params%l_update_frac) .or. (params%stream2d.eq.'yes') )then
                    converged = ( self%mi_class > overlap_lim .and. self%frac_srch%avg > fracsrch_lim )
                    self%progress = progress_estimate_2D(real(params%which_iter), self%mi_class, overlap_lim, self%frac_srch%avg, fracsrch_lim, 0.0, 0.0)
                else if( trim(params%tseries) .eq. 'yes' )then
                    converged = self%mi_class > overlap_lim
                    self%progress = progress_estimate_2D(real(params%which_iter), self%mi_class, overlap_lim, 0.0, 0.0, 0.0, 0.0)
                else
                    converged = ( self%mi_class > overlap_lim .and. self%frac_srch%avg > fracsrch_lim )
                    self%progress = progress_estimate_2D(real(params%which_iter), self%mi_class, overlap_lim, self%frac_srch%avg, fracsrch_lim, 0.0, 0.0)
                endif
            else
                converged = self%dist_inpl%avg < 0.5
            endif
        endif
        ! The annealing tail, as check_conv3D's: a run with prob_beta_end searches at prob_beta until its class overlap
        ! converges past minits, then exec_refine2D ramps the draws to prob_beta_end over the next PROB_BETA_TAIL
        ! iterations and the run ends; the budget's start is start_budget_tail's, before an iteration's draws
        l_tail_run = has_anneal_tail(params)
        if( l_tail_run .or. self%prob_beta_tail_start > 0 )then
            if( self%prob_beta_tail_start == 0 )then
                if( converged .and. params%which_iter >= params%startit + params%minits - 1 )then
                    self%prob_beta_tail_start = params%which_iter + 1
                    write(logfhandle,'(A,I0,A)') '>>> CLASS OVERLAP CONVERGED, annealing the posterior draws over the next ',&
                        &PROB_BETA_TAIL, ' iterations'
                endif
                converged = .false.
            else if( params%which_iter >= self%prob_beta_tail_start + PROB_BETA_TAIL - 1 )then
                write(logfhandle,'(A)') '>>> ANNEALING TAIL COMPLETE'
                converged = .true.
            else
                converged = .false.
            endif
        endif
        ! stats
        call ostats%new(1, is_ptcl=.false.)
        call ostats%set(1,'ITERATION',                params%which_iter)
        call ostats%set(1,'CLASS_OVERLAP',            self%mi_class)
        call ostats%set(1,'PERCEN_PARTICLES_SAMPLED', percen_sampled)
        call ostats%set(1,'PERCEN_PARTICLES_UPDATED', percen_updated)
        call ostats%set(1,'PERCEN_PARTICLES_AVERAGED',percen_avg)
        if( params%l_update_frac )then
            call ostats%set(1,'REQUESTED_UPDATE_FRACTION', params%update_frac)
            call ostats%set(1,'REALIZED_UPDATE_FRACTION',  realized_update_frac)
        endif
        call ostats%set(1,'IN-PLANE_DIST',            self%dist_inpl%avg)
        call ostats%set(1,'SEARCH_SPACE_SCANNED',     self%frac_srch%avg)
        call ostats%set(1,'RESOLUTION',               self%res%avg)
        call ostats%set(1,'SCORE',                    self%score%avg)
        if( cont_stats_available )then
            call ostats%set(1,'CONT_INPL_IMPROVED_PCT', self%cont_inpl_improved_pct)
            call ostats%set(1,'CONT_INPL_ATTEMPTS',     self%cont_inpl_attempts)
        endif
        call ostats%write(string(STATS_FILE))
        ! destruct
        deallocate(mask, updatecnts, states, scores, sampled)
        call ostats%kill
    end function check_conv2D

    ! the 2D iteration's convergence verdict: check_conv2D tests the criteria, the caller applies minits, maxits and
    ! the full-assignment coverage and prints the final decision
    subroutine print_verdict( converged )
        logical, intent(in) :: converged
        if( converged )then
            write(logfhandle,'(A)') '>>> CONVERGED yes'
        else
            write(logfhandle,'(A)') '>>> CONVERGED no'
        endif
    end subroutine print_verdict

    function check_conv3D( self, params, cline, os, msk ) result( converged )
        use simple_parameters, only: parameters
        use simple_defs,       only: PROB_BETA_TAIL
        class(convergence), intent(inout) :: self
        class(parameters),  intent(inout) :: params
        class(cmdline),     intent(inout) :: cline
        class(oris),        intent(inout) :: os
        real,               intent(in)    :: msk
        real,    allocatable :: state_mi_joint(:), statepops(:), updatecnts(:), states(:), scores(:), sampled(:)
        real,    allocatable :: res_state_avg(:), res05_state_avg(:), state_update_fracs(:)
        logical, allocatable :: mask(:), state_mask(:)
        integer, allocatable :: state_samples(:)
        type(oris)                                                           :: ostats
        type(string)                                                         :: s_ratio, cont_ratio
        type(stats_struct)                                                   :: res_state, res05_state
        real                                                                 :: min_state_mi_joint, overlap_lim, fracsrch_lim, trail_rec_ufrac
        real                                                                 :: percen_sampled, percen_updated, percen_avg, sampled_lb
        type(string)                                                         :: numstr
        character(len=KEYLEN)                                                :: res_key
        character(len=len('>>> RESOLUTION @ FSC=0.143   AVG/SDEV/MIN/MAX ')) :: res_state_label
        character(len=96)                                                    :: beta_str
        real                                                                 :: res05_now, res05_prev, res143_now, res143_prev, res05_prev2, res143_prev2, lpexit_eff, res_tol
        logical                                                              :: converged, cont_stats_available, pose_stats_available, l_stalled, l_margin, l_states_checked, l_pose_stalled, l_new_sample
        logical                                                              :: l_overlap_reached, l_neigh_climb, l_minits_reached
        integer                                                              :: iptcl, istate, n, nptcls, nsampled, nactive
        integer                                                              :: nupdated_state, nsampled_state
        601 format(A,1X,F12.3)
        602 format(A,1X,F12.3,1X,A)
        604 format(A,1X,F12.3,1X,F12.3,1X,F12.3,1X,F12.3)
        609 format(A)
        states         = os%get_all('state')
        scores         = os%get_all('corr')
        updatecnts     = os%get_all('updatecnt')
        sampled        = os%get_all('sampled')
        n              = size(states)
        nactive        = count(states > 0.5)
        nptcls         = nactive
        sampled_lb     = maxval(sampled) - 0.5
        nsampled       = count(sampled > sampled_lb .and. states > 0.5)
        percen_sampled = (real(nsampled) / real(nptcls)) * 100.
        percen_updated = (real(count(updatecnts > 0.5 .and. states > 0.5)) / real(nptcls)) * 100.
        percen_avg     = percen_sampled
        if( params%l_update_frac )then
            allocate(mask(n), source=sampled > sampled_lb .and. states > 0.5)
        else
            allocate(mask(n), source=updatecnts > 0.5 .and. states > 0.5)
        endif
        trail_rec_ufrac = 1.0
        if( params%l_update_frac .and. count(updatecnts > 0.5 .and. states > 0.5) > 0 )then
            trail_rec_ufrac = real(count(sampled > sampled_lb .and. updatecnts > 0.5 .and. states > 0.5)) / &
                &real(count(updatecnts > 0.5 .and. states > 0.5))
        endif
        ! the score of the pass's representation (C14): corr_cart over the particles a Cartesian
        ! pass sampled, corr otherwise
        if( params%l_cart_refine )then
            call self%calc_pass_scores(os, sampled > sampled_lb .and. states > 0.5, .true., pose_stats_available)
        else
            call self%calc_pass_scores(os, mask, .false., pose_stats_available)
            ! with the continuous pass (pose_cont=yes) a Cartesian pass followed the discrete one over the
            ! same sample: its attempts and improved fraction are reported beside the discrete
            ! statistics, which stay those of the search (C8, C19)
            if( trim(params%pose_cont) == 'yes' ) &
                &call self%calc_cont_pose_stats(os, sampled > sampled_lb .and. states > 0.5, pose_stats_available)
        endif
        call os%stats('dist',       self%dist,       mask=mask)
        call os%stats('dist_inpl',  self%dist_inpl,  mask=mask)
        call os%stats('frac',       self%frac_srch,  mask=mask)
        call os%stats('shincarg',   self%shincarg,   mask=mask)
        call os%stats('lp',         self%lp,         mask=mask)
        call os%stats('lp_est',     self%lp_est,     mask=mask)
        call os%stats('res',        self%res,        mask=mask)
        call os%stats('res05',      self%res05,      mask=mask)
        allocate(res_state_avg(params%nstates), source=0.)
        allocate(res05_state_avg(params%nstates), source=0.)
        allocate(state_update_fracs(params%nstates), source=0.)
        if( params%l_update_frac )then
            do istate = 1, params%nstates
                nupdated_state = count(nint(states) == istate .and. updatecnts > 0.5)
                if( nupdated_state < 1 ) cycle
                nsampled_state = count(nint(states) == istate .and. updatecnts > 0.5 .and. sampled > sampled_lb)
                state_update_fracs(istate) = real(nsampled_state) / real(nupdated_state)
            enddo
        endif
        self%mi_proj     = os%get_avg('mi_proj',     mask=mask)
        self%mi_state    = os%get_avg('mi_state',    mask=mask)
        self%frac_greedy = os%get_avg('frac_greedy', mask=mask)
        ! a Cartesian pass runs no polar in-plane search: fields left by an earlier polar pass
        ! are not this pass's statistics
        if( params%l_cart_refine )then
            self%cont_inpl_improved_pct = 0.
            self%cont_inpl_attempts     = 0
            cont_stats_available        = .false.
        else
            call calc_continuous_inplane_stats(self, os, mask, cont_stats_available)
        endif
        ! overlaps and particle updates
        s_ratio = '('//int2str(nsampled)//'/'//int2str(nactive)//')'
        write(logfhandle,609) '>>>'
        write(logfhandle,601) '>>> ORIENTATION OVERLAP                       ', self%mi_proj
        if( params%nstates > 1 )then
            write(logfhandle,601) '>>> STATE OVERLAP                             ', self%mi_state
        endif
        write(logfhandle,602) '>>> % PARTICLES SAMPLED THIS ITERATION        ', percen_sampled, s_ratio%to_char()
        write(logfhandle,601) '>>> % PARTICLES UPDATED SO FAR                ', percen_updated
        write(logfhandle,601) '>>> % PARTICLES USED FOR UPDATING THE MODEL   ', percen_avg
        ! rows that say nothing are left out: no greedy search in the probability tables, no continuous run,
        ! no shift searched, every reference scanned
        if( .not. params%l_prob_align_mode )then
            write(logfhandle,601) '>>> % GREEDY SEARCHES                         ', self%frac_greedy * 100.
        endif
        if( cont_stats_available .and. self%cont_inpl_attempts > 0 )then
            cont_ratio = '('//int2str(self%cont_inpl_attempts)//' attempts)'
            write(logfhandle,602) '>>> % CONTINUOUS IN-PLANE RUNS IMPROVED       ', &
                &self%cont_inpl_improved_pct, cont_ratio%to_char()
        endif
        if( pose_stats_available .and. self%pose_cont_attempts > 0 )then
            cont_ratio = '('//int2str(self%pose_cont_attempts)//' attempts)'
            write(logfhandle,602) '>>> % CONTINUOUS POSE RUNS IMPROVED           ', &
                &self%pose_cont_improved_pct, cont_ratio%to_char()
        endif
        ! dists and % search space
        write(logfhandle,604) '>>> DIST BTW BEST ORIS (DEG) AVG/SDEV/MIN/MAX ', self%dist%avg,      self%dist%sdev,      self%dist%minv,      self%dist%maxv
        write(logfhandle,604) '>>> IN-PLANE DIST      (DEG) AVG/SDEV/MIN/MAX ', self%dist_inpl%avg, self%dist_inpl%sdev, self%dist_inpl%minv, self%dist_inpl%maxv
        if( self%shincarg%maxv > 0. )then
            write(logfhandle,604) '>>> SHIFT INCR ARG           AVG/SDEV/MIN/MAX ', self%shincarg%avg,  self%shincarg%sdev,  self%shincarg%minv,  self%shincarg%maxv
        endif
        if( self%frac_srch%minv < FRAC_SRCH_FULL )then
            write(logfhandle,604) '>>> % SEARCH SPACE SCANNED   AVG/SDEV/MIN/MAX ', self%frac_srch%avg, self%frac_srch%sdev, self%frac_srch%minv, self%frac_srch%maxv
        endif
        ! The band this iteration MATCHED at is params%lp/kfromto(2), fixed by
        ! set_bp_range3D before the search (an explicit lp, or the previous
        ! handoff). The project 'lp'/'lp_est' fields are rewritten by assembly
        ! AFTER the search with the NU handoff for the NEXT iteration, so they
        ! must not be reported as the matching band.
        write(logfhandle,601) '>>> MATCHING  LOW-PASS LIMIT (THIS ITERATION) ', params%lp
        if( params%l_nonuniform )then
            ! the next band is the finest handoff
            write(logfhandle,601) '>>> NU HANDOFF LP (NEXT)                      ', self%lp%minv
        else if( self%lp_est%maxv > TINY )then
            write(logfhandle,604) '>>> ESTIMATED LOW-PASS LIMIT AVG/SDEV/MIN/MAX ', self%lp_est%avg,    self%lp_est%sdev,    self%lp_est%minv,    self%lp_est%maxv
        endif
        write(logfhandle,604) '>>> RESOLUTION @ FSC=0.143   AVG/SDEV/MIN/MAX ', self%res%avg,       self%res%sdev,       self%res%minv,       self%res%maxv
        allocate(state_mask(n), source=.false.)
        do istate = 1, params%nstates
            state_mask = mask .and. (nint(states) == istate)
            if( count(state_mask) < 1 ) cycle
            call os%stats('res',   res_state,   mask=state_mask)
            call os%stats('res05', res05_state, mask=state_mask)
            res_state_avg(istate)   = res_state%avg
            res05_state_avg(istate) = res05_state%avg
            if( params%nstates > 1 )then
                write(res_state_label,'(A,I3,A)') '>>>     state ', istate, ' '
                write(logfhandle,604) &
                    res_state_label, &
                    res_state%avg, res_state%sdev, res_state%minv, res_state%maxv
            endif
        end do
        write(logfhandle,604) '>>> RESOLUTION @ FSC=0.5     AVG/SDEV/MIN/MAX ', self%res05%avg,     self%res05%sdev,     self%res05%minv,     self%res05%maxv
        if( params%nstates > 1 )then
            do istate = 1, params%nstates
                state_mask = mask .and. (nint(states) == istate)
                if( count(state_mask) < 1 ) cycle
                call os%stats('res05', res05_state, mask=state_mask)
                write(res_state_label,'(A,I3,A)') '>>>     state ', istate, ' '
                write(logfhandle,604) &
                    res_state_label, &
                    res05_state%avg, res05_state%sdev, res05_state%minv, res05_state%maxv
            end do
        endif
        deallocate(state_mask)
        ! best resolved populated state, the quantity the lpexit rule and STATS_FILE carry
        res05_now  = 0.
        res143_now = 0.
        if( any(res05_state_avg > TINY) ) res05_now  = minval(res05_state_avg, mask=res05_state_avg > TINY)
        if( any(res_state_avg   > TINY) ) res143_now = minval(res_state_avg,   mask=res_state_avg   > TINY)
        ! the weighted insertion's margin on the resolution exits (the tail's stall test, the stage exit): a shell
        ! and an iteration more than the single draw's
        l_margin = params%l_prob_align_mode .and. params%topk > 1
        ! score
        write(logfhandle,604) '>>> SCORE [0,1]              AVG/SDEV/MIN/MAX ', self%score%avg, self%score%sdev, self%score%minv, self%score%maxv
        write(logfhandle,609) '>>> -------------------- SETTINGS --------------------'
        write(logfhandle,609) '>>> | REFINEMENT MODE               | '//trim(params%refine)
        write(logfhandle,609) '>>> | PROB NEIGH MODE               | '//trim(params%prob_neigh_mode)
        write(logfhandle,609) '>>> | NSPACE PROJECTION DIRECTIONS  | '//trim(int2str(params%nspace))
        if( params%l_prob_align_mode )then
            ! the probability tables' posterior draws: the tempering factor of this iteration, and the annealing to
            ! prob_beta_end once the resolution stops gaining (the tail; exec_refine3D sets the factor)
            if( self%prob_beta_tail_start > 0 )then
                write(beta_str,'(F6.3,A,I0,A,I0,A,F6.3,A)') params%prob_beta, ' (annealing tail ',&
                    &min(PROB_BETA_TAIL, params%which_iter - self%prob_beta_tail_start + 1), '/', PROB_BETA_TAIL,&
                    &' to ', params%prob_beta_end, ')'
            else if( params%prob_beta_end > TINY .and. abs(params%prob_beta_end - params%prob_beta) > TINY )then
                write(beta_str,'(F6.3,A,F6.3,A)') params%prob_beta, ' (annealing to ', params%prob_beta_end,&
                    &' once the resolution stops gaining)'
            else
                write(beta_str,'(F6.3,A)') params%prob_beta, ' (flat)'
            endif
            write(logfhandle,609) '>>> | POSTERIOR DRAW BETA           | '//trim(adjustl(beta_str))
        endif
        if( trim(params%gauref).eq.'yes' )then
            write(logfhandle,609) '>>> | GAU REGULARIZATION            | on'
        else
            write(logfhandle,609) '>>> | GAU REGULARIZATION            | off'
        endif
        if( params%l_ml_reg )then
            numstr = string(params%tau)
            write(logfhandle,609) '>>> | ML  REGULARIZATION            | on, TAU '//numstr%to_char()
        else
            write(logfhandle,609) '>>> | ML  REGULARIZATION            | off'
        endif
        if( trim(params%automsk).ne.'no' )then
            write(logfhandle,609) '>>> | AUTOMASKING                   | on, MODE '//trim(params%automsk)
        else
            write(logfhandle,609) '>>> | AUTOMASKING                   | off'
        endif
        write(logfhandle,609) '>>> | FILTER MODE                   | '//trim(params%filt_mode)
        if( params%l_update_frac )then
            if( params%l_ufrac_trec_defined )then
                if( params%nstates == 1 )then
                    trail_rec_ufrac = params%ufrac_trec
                    numstr = string(trail_rec_ufrac)
                    write(logfhandle,609) '>>> | TRAILING REC UFRAC_TREC       | '//numstr%to_char()
                else
                    write(logfhandle,609) '>>> | TRAILING REC UPDATE FRACTION  | per-state realized'
                endif
            else
                if( params%nstates == 1 )then
                    numstr = string(trail_rec_ufrac)
                    write(logfhandle,609) '>>> | TRAILING REC UPDATE FRACTION  | '//numstr%to_char()
                else
                    write(logfhandle,609) '>>> | TRAILING REC UPDATE FRACTION  | per-state realized'
                endif
            endif
            if( params%nstates > 1 )then
                do istate = 1, params%nstates
                    write(logfhandle,'(A,I3,A,F8.4)') '>>> | TRAILING REC UPDATE FRACTION  | state ', &
                        &istate, ': ', state_update_fracs(istate)
                enddo
            endif
        endif
        write(logfhandle,609) '>>> --------------------------------------------------'
        ! dynamic shift search range update
        if( self%frac_srch%avg >= FRAC_SH_LIM )then
            if( .not. cline%defined('trs') .or. &
                & params%trs <  MINSHIFT )then
                if( cline%defined('trs') .and. params%trs<0.01 )then
                    ! bound was defined, no update
                else
                    ! determine shift bounds
                    params%trs = MSK_FRAC*msk
                    params%trs = max(MINSHIFT,params%trs)
                    params%trs = min(MAXSHIFT,params%trs)
                    ! set shift search flag
                    params%l_doshift = .true.
                endif
            endif
        endif
        ! set limits for convergence
        overlap_lim  = OVERLAP_3D
        fracsrch_lim = FRACSRCHSPACE_3D
        ! override if present on command line
        if( cline%defined('overlap')  ) overlap_lim  = cline%get_rarg('overlap')
        if( cline%defined('fracsrch') ) fracsrch_lim = cline%get_rarg('fracsrch')
        ! determine convergence
        if( params%nstates == 1 )then
            converged = self%frac_srch%avg > fracsrch_lim .and. self%mi_proj > overlap_lim
        else
            ! Joint stability belongs to this pass; a populated state without observations cannot converge.
            allocate( state_mi_joint(params%nstates), statepops(params%nstates) )
            allocate(state_samples(params%nstates), source=0)
            state_mi_joint = 0.
            statepops      = 0.
            do iptcl=1,os%get_noris()
                istate = os%get_state(iptcl)
                if( istate==0 ) cycle
                statepops(istate)      = statepops(istate) + 1.
                if( .not. mask(iptcl) .or. updatecnts(iptcl) < 0.5 ) cycle
                state_mi_joint(istate) = state_mi_joint(istate) + os%get(iptcl,'mi_proj') * os%get(iptcl,'mi_state')
                state_samples(istate) = state_samples(istate) + 1
            end do
            ! normalise the overlap
            do istate = 1, params%nstates
                if( state_samples(istate) > 0 ) state_mi_joint(istate) = state_mi_joint(istate) / real(state_samples(istate))
            enddo
            ! the minumum overlap is in charge of convergence
            min_state_mi_joint = 0.
            if( any(statepops > 0.) ) min_state_mi_joint = minval(state_mi_joint, mask=statepops>0.)
            ! print the overlaps and pops for the different states
            do istate=1,params%nstates
                write(logfhandle,'(A,1X,I3,1X,A,1X,F7.4,1X,A,1X,I8)') '>>> STATE', istate,&
                    'JOINT DISTRIBUTION OVERLAP', state_mi_joint(istate), 'POPULATION', nint(statepops(istate))
            end do
            if( index(trim(params%multivol_mode), 'input_oris') == 1 )then
                converged = self%mi_state > overlap_lim
            else
                converged = min_state_mi_joint > OVERLAP_STATE_JOINT .and. self%frac_srch%avg > fracsrch_lim
                ! scan_exit (solve3D's multi-state shc stage 2): the scan alone also ends the stage
                if( params%l_scan_exit ) converged = converged .or. self%frac_srch%avg > fracsrch_lim
            endif
            deallocate( state_mi_joint, statepops, state_samples )
        endif
        ! a Cartesian pass reports frac = 100 and an overlap any small pose update meets: its own rule
        if( params%l_cart_refine ) &
            &converged = self%check_cont_conv(params, os, sampled > sampled_lb .and. states > 0.5, states, sampled)
        ! a particle aligned for the first time overlaps with nothing: while most of the sample is new, the overlap
        ! cannot show whether the poses settle
        l_new_sample   = 2 * count(mask .and. updatecnts < 1.5) > count(mask)
        l_pose_stalled = self%stage_pose_stalled(params, merge(2, 1, l_margin), l_new_sample)
        ! the probability tables' posterior draws (refine=prob and prob_neigh): a stage ends once the pose overlap
        ! passes its limit (OVERLAP_3D, or the stage's overlap: OVERLAP_3D_STAGE for an intermediate solve3D stage)
        ! whatever the visited fraction, as a neighbourhood search visits a small fraction of the references; or on
        ! the exits below, its annealing tail or its budget. Under an annealing tail the overlap starts the tail.
        ! The hill-climbing neighbourhood modes (shc, snhc: solve3D's first two stages) never end on the overlap
        l_overlap_reached = .false.
        l_minits_reached = params%which_iter >= params%startit + max(1, params%minits) - 1
        if( .not. params%l_cart_refine .and. (trim(params%refine) == 'prob' .or. trim(params%refine) == 'prob_neigh') )then
            l_neigh_climb = trim(params%refine) == 'prob_neigh' .and. &
                &(trim(params%prob_neigh_mode) == 'shc' .or. trim(params%prob_neigh_mode) == 'snhc')
            if( .not. l_neigh_climb .and. l_minits_reached )then
                if( params%nstates == 1 )then
                    l_overlap_reached = self%mi_proj > overlap_lim
                else
                    l_overlap_reached = min_state_mi_joint > overlap_lim
                endif
            endif
            converged = .false.
            ! the annealing tail (prob_beta_end differs from prob_beta): the run searches flat at prob_beta until
            ! neither FSC=0.5 nor FSC=0.143 gained on the previous iteration, then exec_refine3D ramps the draws to
            ! prob_beta_end over the PROB_BETA_TAIL iterations from self%prob_beta_tail_start and the run ends; the
            ! budget's start is start_budget_tail's, before an iteration's draws. The state is this object's: the
            ! in-memory strategy rebuilds params from the command line every iteration
            if( has_anneal_tail(params) .or. self%prob_beta_tail_start > 0 )then
                if( self%prob_beta_tail_start == 0 )then
                    l_stalled = .false.
                    if( l_minits_reached .and. params%which_iter > params%startit .and. &
                        &res05_now > TINY .and. res143_now > TINY )then
                        ! several states: the stall holds when no populated state gained (states_stalled); when no
                        ! state can be compared, the best state's test below
                        l_states_checked = .false.
                        if( params%nstates > 1 ) l_stalled = self%states_stalled(params, res05_state_avg, &
                            &res_state_avg, l_margin, l_states_checked)
                        if( .not. l_states_checked )then
                            res05_prev  = prev_iter_res(params, 'RESOLUTION_FSC05_STATE')
                            res143_prev = prev_iter_res(params, 'RESOLUTION_STATE')
                            l_stalled   = res05_prev > TINY .and. res143_prev > TINY .and. &
                                &res05_now >= res05_prev - TINY .and. res143_now >= res143_prev - TINY
                            ! the weighted insertion (topk > 1) makes the halves agree a shell earlier than the single
                            ! draw's noise allows, so a stall is two iterations without gain, not one (l_margin)
                            if( l_stalled .and. l_margin )then
                                call self%res_two_back(params, res05_prev2, res143_prev2)
                                l_stalled = res05_prev2 > TINY .and. res143_prev2 > TINY .and. &
                                    &res05_prev >= res05_prev2 - TINY .and. res143_prev >= res143_prev2 - TINY
                            endif
                        endif
                    endif
                    if( params%nstates == 1 ) l_stalled = l_stalled .and. l_pose_stalled
                    if( l_overlap_reached )then
                        self%prob_beta_tail_start = params%which_iter + 1
                        write(logfhandle,'(A,I0,A)') '>>> POSE OVERLAP REACHED, annealing the posterior draws over the next ',&
                            &PROB_BETA_TAIL, ' iterations'
                    else if( l_stalled )then
                        self%prob_beta_tail_start = params%which_iter + 1
                        write(logfhandle,'(A,I0,A)') '>>> RESOLUTION NO LONGER GAINING, annealing the posterior draws over the next ',&
                            &PROB_BETA_TAIL, ' iterations'
                    endif
                else if( params%which_iter >= self%prob_beta_tail_start + PROB_BETA_TAIL - 1 )then
                    write(logfhandle,'(A)') '>>> ANNEALING TAIL COMPLETE'
                    converged = .true.
                endif
            endif
            ! without an annealing tail the overlap ends the stage
            if( l_overlap_reached .and. self%prob_beta_tail_start == 0 )then
                write(logfhandle,'(A,F7.4)') '>>> POSE OVERLAP REACHED ', overlap_lim
                converged = .true.
            endif
        endif
        ! The next-rung exit requires stalled resolution and poses, not just a flat FSC=0.5 shell.
        ! Weighted insertion adds one shell and a second check to the margin.
        if( params%lpexit > TINY .and. .not.converged .and. res05_now > TINY )then
            lpexit_eff = params%lpexit
            if( l_margin ) lpexit_eff = calc_lowpass_lim(calc_fourier_index(params%lpexit, params%box, params%smpd) + 1, &
                &params%box, params%smpd)
            ! Native/cropped sampling and particle statistics can round the same shell differently.
            res_tol = 8. * epsilon(lpexit_eff) * max(lpexit_eff, res05_now)
            if( res05_now < lpexit_eff - res_tol .and. params%which_iter > params%startit )then
                res05_prev = prev_iter_res(params, 'RESOLUTION_FSC05_STATE')
                l_stalled  = res05_prev > TINY .and. res05_now >= res05_prev - TINY
                res143_prev = prev_iter_res(params, 'RESOLUTION_STATE')
                if( res143_now > TINY ) &
                    &l_stalled = l_stalled .and. res143_prev > TINY .and. res143_now >= res143_prev - TINY
                if( l_stalled .and. l_margin )then
                    call self%res_two_back(params, res05_prev2, res143_prev2)
                    l_stalled = res05_prev2 > TINY .and. res05_prev >= res05_prev2 - TINY
                    if( res143_now > TINY ) &
                        &l_stalled = l_stalled .and. res143_prev2 > TINY .and. res143_prev >= res143_prev2 - TINY
                endif
                if( params%nstates == 1 .and. params%l_prob_align_mode ) l_stalled = l_stalled .and. l_pose_stalled
                if( l_stalled )then
                    write(logfhandle,'(A,F7.3,A,F7.3,A)') '>>> STAGE RESOLUTION EXIT, FSC=0.5 AT ',&
                        &res05_now, ' A IS PAST THE NEXT STAGE LIMIT (', lpexit_eff, ' A) AND NO LONGER GAINING'
                    converged = .true.
                endif
            endif
        endif
        ! The plateau exit, the same stages: neither FSC=0.5 nor FSC=0.143 has improved on the stage's best
        ! nor the overlap risen for STAGE_PLATEAU_PATIENCE iterations, wherever the next limit lies. It waits while
        ! most of the sample is new
        if( params%lpexit > TINY .and. res05_now > TINY .and. res143_now > TINY )then
            if( self%stage_plateau(params, res05_now, res143_now) .and. .not.converged )then
                write(logfhandle,'(A,F7.3,A,F7.3,A,I0,A,I0,A)') '>>> STAGE PLATEAU EXIT, FSC=0.5/0.143 BEST ', &
                    &self%res05_best, '/', self%res143_best, ' A AT ITERATION ', self%res_best_iter, &
                    &', NO GAIN FOR ', STAGE_PLATEAU_PATIENCE, ' ITERATIONS'
                converged = .true.
            endif
        endif
        call self%record_res(params, res05_now, res143_now, res05_state_avg, res_state_avg)
        ! a standalone ramp (no stage bounds from the solve3D controller) reaches its endpoint, at minits or at the
        ! budget's end, before convergence can end the run. A solve3D stage exits as any stage does; the next stage
        ! starts at its own planned weight
        if( params%sigma2_anneal == 'yes' .and. .not. cline%defined('sigma2_weight_end') )then
            if( params%sigma2_weight < params%sigma2_weight_end - TINY ) converged = .false.
        endif
        if( converged .and. params%minits > 0 )then
            if( params%which_iter < params%startit + params%minits - 1 )then
                write(logfhandle,'(A,I0,A,I0,A)') '>>> CONVERGED yes, continuing until minimum iteration count (', &
                    &params%which_iter - params%startit + 1, '/', params%minits, ')'
                converged = .false.
            endif
        endif
        if( converged )then
            write(logfhandle,'(A)') '>>> CONVERGED yes'
        else
            write(logfhandle,'(A)') '>>> CONVERGED no'
        endif
        ! stats
        call ostats%new(1, is_ptcl=.false.)
        call ostats%set(1,'ITERATION',                   params%which_iter)
        call ostats%set(1,'ORIENTATION_OVERLAP',         self%mi_proj)
        if( params%nstates > 1 ) call ostats%set(1,'STATE_OVERLAP', self%mi_state)
        if( self%l_state_readout )then
            call ostats%set(1,'STATE_NEFF_DRAW', self%state_neff_draw)
            call ostats%set(1,'STATE_NEFF_PHYS', self%state_neff_phys)
            call ostats%set(1,'STATE_MODE_FRAC', self%state_mode_frac)
            do istate = 1, size(self%state_mass_unref)
                if( self%state_mass_unref(istate) < 0. ) cycle
                write(res_key,'(A,I2.2)') 'STATE_MASS_UNREFINED', istate
                call ostats%set(1, trim(res_key), self%state_mass_unref(istate))
            end do
            self%l_state_readout = .false.
        endif
        call ostats%set(1,'PERCEN_PARTICLES_SAMPLED',    percen_sampled)
        call ostats%set(1,'PERCEN_PARTICLES_UPDATED',    percen_updated)
        call ostats%set(1,'PERCEN_PARTICLES_AVERAGED',   percen_avg)
        call ostats%set(1,'PERCEN_GREEDY_SEARCHES',      self%frac_greedy * 100.)
        call ostats%set(1,'DIST_BTW_BEST_ORIS',          self%dist%avg)
        call ostats%set(1,'IN-PLANE_DIST',               self%dist_inpl%avg)
        call ostats%set(1,'SHIFT_INCR_ARG',              self%shincarg%avg)
        call ostats%set(1,'PERCEN_SEARCH_SPACE_SCANNED', self%frac_srch%avg)
        call ostats%set(1,'LP_MATCHING',                 params%lp) ! the band matched this iteration
        call ostats%set(1,'LP_NU_HANDOFF',               self%lp%avg) ! the handoff for the next
        call ostats%set(1,'LP_ESTIMATED',                self%lp_est%avg)
        call ostats%set(1,'RESOLUTION',                  self%res%avg)
        call ostats%set(1,'RESOLUTION_FSC05',            self%res05%avg)
        do istate = 1, params%nstates
            write(res_key,'(A,I2.2)') 'RESOLUTION_STATE', istate
            call ostats%set(1, trim(res_key),            res_state_avg(istate))
            write(res_key,'(A,I2.2)') 'RESOLUTION_FSC05_STATE', istate ! read back by prev_iter_res
            call ostats%set(1, trim(res_key),            res05_state_avg(istate))
        end do
        if( params%l_update_frac .and. params%nstates > 1 )then
            do istate = 1, params%nstates
                write(res_key,'(A,I2.2)') 'TRAIL_REC_UPDATE_FRAC_STATE', istate
                call ostats%set(1, trim(res_key), state_update_fracs(istate))
            end do
        endif
        call ostats%set(1,'SCORE',                       self%score%avg)
        if( cont_stats_available )then
            call ostats%set(1,'CONT_INPL_IMPROVED_PCT', self%cont_inpl_improved_pct)
            call ostats%set(1,'CONT_INPL_ATTEMPTS',      self%cont_inpl_attempts)
        endif
        if( pose_stats_available )then
            call ostats%set(1,'POSE_CONT_IMPROVED_PCT', self%pose_cont_improved_pct)
            call ostats%set(1,'POSE_CONT_ATTEMPTS', self%pose_cont_attempts)
        endif
        if( params%l_cart_refine )then
            call ostats%set(1,'CONT_STABLE_PCT',          self%cont_stable_pct)
            call ostats%set(1,'CONT_STREAK_COVERAGE_PCT', self%cont_coverage_pct)
        endif
        if( params%l_ml_reg )then
            call ostats%set(1,'ML_REGULARIZATION',                    1.0)
            call ostats%set(1,'ML_REGULARIZATION_TAU',         params%tau)
        else
            call ostats%set(1,'ML_REGULARIZATION',                    0.0)
        endif
        if( params%l_update_frac )then
            call ostats%set(1,'TRAIL_REC_UPDATE_FRACTION', trail_rec_ufrac)
        endif
        call ostats%write(string(STATS_FILE))
        call self%append_stats(params, ostats)
        call self%plot_projdirs(params, os, mask)
        ! destruct
        if( allocated(state_mi_joint)     ) deallocate(state_mi_joint)
        if( allocated(statepops)          ) deallocate(statepops)
        if( allocated(res_state_avg)      ) deallocate(res_state_avg)
        if( allocated(res05_state_avg)    ) deallocate(res05_state_avg)
        if( allocated(state_update_fracs) ) deallocate(state_update_fracs)
        deallocate(mask, updatecnts, states, scores, sampled)
        call ostats%kill
    end function check_conv3D

    ! the resolutions of the iteration two before this one, from this object's history of its last two checks
    ! (record_res), the same quantities prev_iter_res reads for the previous one; 0. when the history does not
    ! reach that iteration of this stage (the object is the strategy's and lives through the run's iterations)
    subroutine res_two_back( self, params, res05_prev2, res143_prev2 )
        use simple_parameters, only: parameters
        class(convergence), intent(in)  :: self
        class(parameters),  intent(in)  :: params
        real,               intent(out) :: res05_prev2, res143_prev2
        integer :: k
        res05_prev2  = 0.
        res143_prev2 = 0.
        do k = 1,2
            if( self%res_hist_iter(k) /= params%which_iter - 2 ) cycle
            if( self%res_hist_iter(k) < params%startit ) cycle
            res05_prev2  = self%res05_hist(k)
            res143_prev2 = self%res143_hist(k)
            return
        enddo
    end subroutine res_two_back

    ! Record cumulative overlap gains; an oscillation below an accepted high is not progress. A gain is absolute or,
    ! from a small overlap, relative, each above its own last high: with one for both, a small relative gain would raise
    ! the bar for the next absolute one. A mostly new sample restarts the count and reads as stalled: the plateau exit
    ! waits for the particles' next alignment, the other exits go by the resolution alone.
    logical function stage_pose_stalled( self, params, nchecks, l_new_sample ) result( l_stalled )
        use simple_parameters, only: parameters
        class(convergence), intent(inout) :: self
        class(parameters),  intent(in)    :: params
        integer,            intent(in)    :: nchecks
        logical,            intent(in)    :: l_new_sample
        real :: tol
        if( self%mi_gain_startit /= params%startit .or. l_new_sample )then
            self%mi_gain_startit    = params%startit
            self%mi_gain_iter       = params%which_iter
            self%mi_proj_anchor     = self%mi_proj
            self%mi_proj_anchor_rel = self%mi_proj
        endif
        tol = 8. * epsilon(self%mi_proj)
        if( self%mi_proj >= self%mi_proj_anchor + STAGE_PLATEAU_MI_GAIN - tol )then
            self%mi_gain_iter   = params%which_iter
            self%mi_proj_anchor = self%mi_proj
        endif
        if( self%mi_proj > self%mi_proj_anchor_rel .and. &
            &self%mi_proj >= self%mi_proj_anchor_rel * (1. + STAGE_PLATEAU_MI_REL) - tol )then
            self%mi_gain_iter       = params%which_iter
            self%mi_proj_anchor_rel = self%mi_proj
        endif
        l_stalled = l_new_sample .or. params%which_iter - self%mi_gain_iter >= nchecks
    end function stage_pose_stalled

    ! Neither resolution nor the accumulated overlap improved for STAGE_PLATEAU_PATIENCE checks.
    ! A new startit begins a new stage's bests.
    logical function stage_plateau( self, params, res05_now, res143_now ) result( l_plateau )
        use simple_parameters, only: parameters
        class(convergence), intent(inout) :: self
        class(parameters),  intent(in)    :: params
        real,               intent(in)    :: res05_now, res143_now
        logical :: l_gain
        l_plateau = .false.
        if( self%res_best_startit /= params%startit )then
            self%res_best_startit = params%startit
            self%res_best_iter    = params%which_iter
            self%res05_best       = res05_now
            self%res143_best      = res143_now
            return
        endif
        l_gain = res05_now < self%res05_best - TINY .or. res143_now < self%res143_best - TINY .or. &
            &self%mi_gain_iter == params%which_iter
        self%res05_best   = min(self%res05_best,  res05_now)
        self%res143_best  = min(self%res143_best, res143_now)
        if( l_gain )then
            self%res_best_iter = params%which_iter
            return
        endif
        l_plateau = params%which_iter - self%res_best_iter >= STAGE_PLATEAU_PATIENCE
    end function stage_plateau

    ! this check's iteration and resolutions into the history, the latest first: the best state's and, with
    ! several states, every state's (a state is its index, stable within a run; 0. where it has none)
    subroutine record_res( self, params, res05_now, res143_now, res05_states, res143_states )
        use simple_parameters, only: parameters
        class(convergence), intent(inout) :: self
        class(parameters),  intent(in)    :: params
        real,               intent(in)    :: res05_now, res143_now, res05_states(:), res143_states(:)
        if( self%res_hist_iter(1) == params%which_iter ) return ! the same iteration checked twice: the first stands
        self%res_hist_iter(2) = self%res_hist_iter(1)
        self%res05_hist(2)    = self%res05_hist(1)
        self%res143_hist(2)   = self%res143_hist(1)
        self%res_hist_iter(1) = params%which_iter
        self%res05_hist(1)    = res05_now
        self%res143_hist(1)   = res143_now
        if( params%nstates < 2 ) return
        if( allocated(self%res05_hist_s) )then
            if( size(self%res05_hist_s,2) /= size(res05_states) ) deallocate(self%res05_hist_s, self%res143_hist_s)
        endif
        if( .not. allocated(self%res05_hist_s) )then
            allocate(self%res05_hist_s(2,size(res05_states)), self%res143_hist_s(2,size(res143_states)), source=0.)
        endif
        self%res05_hist_s(2,:)  = self%res05_hist_s(1,:)
        self%res143_hist_s(2,:) = self%res143_hist_s(1,:)
        self%res05_hist_s(1,:)  = res05_states
        self%res143_hist_s(1,:) = res143_states
    end subroutine record_res

    ! state s's resolutions of the check two iterations back (0. when the history does not hold it)
    subroutine res_two_back_state( self, params, s, res05_prev2, res143_prev2 )
        use simple_parameters, only: parameters
        class(convergence), intent(in)  :: self
        class(parameters),  intent(in)  :: params
        integer,            intent(in)  :: s
        real,               intent(out) :: res05_prev2, res143_prev2
        integer :: k
        res05_prev2  = 0.
        res143_prev2 = 0.
        if( .not. allocated(self%res05_hist_s) ) return
        if( s < 1 .or. s > size(self%res05_hist_s,2) ) return
        do k = 1,2
            if( self%res_hist_iter(k) /= params%which_iter - 2 ) cycle
            if( self%res_hist_iter(k) < params%startit ) cycle
            res05_prev2  = self%res05_hist_s(k,s)
            res143_prev2 = self%res143_hist_s(k,s)
            return
        enddo
    end subroutine res_two_back_state

    ! the annealing tail's stall over every populated state: a state not gaining holds both its crossings in this
    ! check and the previous iteration's record and improved neither (under the weighted insertion's margin also
    ! not over the iteration before); a state missing a value in either record is skipped (l_checked: some state
    ! was compared); stalled when a state was compared and none gained
    logical function states_stalled( self, params, res05_states, res143_states, l_margin, l_checked ) result( l_stalled )
        use simple_parameters, only: parameters
        class(convergence), intent(in)  :: self
        class(parameters),  intent(in)  :: params
        real,               intent(in)  :: res05_states(:), res143_states(:)
        logical,            intent(in)  :: l_margin
        logical,            intent(out) :: l_checked
        real, allocatable :: prev05(:), prev143(:)
        real    :: prev05_2, prev143_2
        integer :: s
        logical :: l_flat
        prev05  = prev_iter_res_states(params, 'RESOLUTION_FSC05_STATE', size(res05_states))
        prev143 = prev_iter_res_states(params, 'RESOLUTION_STATE',       size(res143_states))
        l_checked = .false.
        l_stalled = .true.
        do s = 1, size(res05_states)
            if( res05_states(s) <= TINY .or. res143_states(s) <= TINY ) cycle
            if( prev05(s) <= TINY .or. prev143(s) <= TINY ) cycle
            l_checked = .true.
            l_flat = res05_states(s) >= prev05(s) - TINY .and. res143_states(s) >= prev143(s) - TINY
            if( l_flat .and. l_margin )then
                call self%res_two_back_state(params, s, prev05_2, prev143_2)
                l_flat = prev05_2 > TINY .and. prev143_2 > TINY .and. &
                    &prev05(s) >= prev05_2 - TINY .and. prev143(s) >= prev143_2 - TINY
            endif
            if( .not. l_flat ) l_stalled = .false.
        end do
        if( .not. l_checked ) l_stalled = .false.
    end function states_stalled

    ! the previous iteration's best populated state's resolution in STATS_FILE (key_prefix RESOLUTION_FSC05_STATE
    ! for FSC=0.5, RESOLUTION_STATE for FSC=0.143), read
    ! before check_conv3D overwrites it; 0. unless the file is from an earlier iteration of this stage
    real function prev_iter_res( params, key_prefix ) result( res05_prev )
        use simple_parameters, only: parameters
        class(parameters), intent(in) :: params
        character(len=*),  intent(in) :: key_prefix
        type(oris)            :: ostats
        character(len=KEYLEN) :: res_key
        real                  :: res05
        integer               :: istate, iter_prev
        res05_prev = 0.
        if( .not. file_exists(STATS_FILE) ) return
        call ostats%new(1, is_ptcl=.false.)
        call ostats%read(string(STATS_FILE))
        iter_prev = 0
        if( ostats%isthere('ITERATION') ) iter_prev = nint(ostats%get(1,'ITERATION'))
        if( iter_prev >= params%startit .and. iter_prev < params%which_iter )then
            do istate = 1, params%nstates
                write(res_key,'(A,I2.2)') key_prefix, istate
                if( .not. ostats%isthere(trim(res_key)) ) cycle
                res05 = ostats%get(1, trim(res_key))
                if( res05 <= TINY ) cycle
                if( res05_prev <= TINY .or. res05 < res05_prev ) res05_prev = res05
            end do
        endif
        call ostats%kill
    end function prev_iter_res

    ! the previous iteration's resolution of every state in STATS_FILE (key_prefix as prev_iter_res), read before
    ! check_conv3D overwrites it; 0. for a state without one or unless the file is from an earlier iteration of
    ! this stage
    function prev_iter_res_states( params, key_prefix, nstates ) result( res_prev )
        use simple_parameters, only: parameters
        class(parameters), intent(in) :: params
        character(len=*),  intent(in) :: key_prefix
        integer,           intent(in) :: nstates
        real                  :: res_prev(nstates)
        type(oris)            :: ostats
        character(len=KEYLEN) :: res_key
        integer               :: istate, iter_prev
        res_prev = 0.
        if( .not. file_exists(STATS_FILE) ) return
        call ostats%new(1, is_ptcl=.false.)
        call ostats%read(string(STATS_FILE))
        iter_prev = 0
        if( ostats%isthere('ITERATION') ) iter_prev = nint(ostats%get(1,'ITERATION'))
        if( iter_prev >= params%startit .and. iter_prev < params%which_iter )then
            do istate = 1, nstates
                write(res_key,'(A,I2.2)') key_prefix, istate
                if( .not. ostats%isthere(trim(res_key)) ) cycle
                res_prev(istate) = ostats%get(1, trim(res_key))
            end do
        endif
        call ostats%kill
    end function prev_iter_res_states

    ! refine=cont: the sample (mask) passes when cont_conv_frac of every populated state is stable
    ! (cont_conv_rot, cont_conv_shift); converged when consecutive passing iterations sampled
    ! cont_conv_frac of the active particles. Defaults: CONT_CONV_* of simple_defs_conv
    logical function check_cont_conv( self, params, os, mask, states, sampled ) result( converged )
        use simple_parameters, only: parameters
        class(convergence), intent(inout) :: self
        class(parameters),  intent(in)    :: params
        class(oris),        intent(inout) :: os
        logical,            intent(in)    :: mask(:)
        real,               intent(in)    :: states(:), sampled(:)
        real,    allocatable :: status(:), dist(:), dist_inpl(:), shincarg(:)
        logical, allocatable :: stable(:)
        real    :: frac, frac_min, coverage
        integer :: i, istate, n, nstate, nactive, generation
        logical :: l_pass
        n         = size(states)
        status    = os%get_all('pose_cont_status')
        dist      = os%get_all('dist')
        dist_inpl = os%get_all('dist_inpl')
        shincarg  = os%get_all('shincarg')
        allocate(stable(n))
        do i = 1, n
            stable(i) = mask(i) .and. &
                &cont_particle_stable(nint(status(i)), dist(i) + dist_inpl(i), shincarg(i) * params%smpd, &
                &params%cont_conv_rot, params%cont_conv_shift)
        enddo
        frac_min = 0.
        if( count(mask) > 0 ) frac_min = 1.
        do istate = 1, params%nstates
            nstate = count(mask .and. nint(states) == istate)
            if( nstate < 1 ) cycle
            frac     = real(count(stable .and. nint(states) == istate)) / real(nstate)
            frac_min = min(frac_min, frac)
            if( params%nstates > 1 ) write(logfhandle,'(A,I3,A,F8.2)') &
                &'>>> % STABLE CONTINUOUS POSES, STATE', istate, ' ', 100. * frac
        enddo
        l_pass = frac_min >= params%cont_conv_frac
        ! the streak: consecutive passing iterations since the sample generation it began with
        generation = nint(maxval(sampled))
        if( l_pass )then
            if( self%cont_streak_g0 == 0 ) self%cont_streak_g0 = max(1, generation)
        else
            self%cont_streak_g0 = 0
        endif
        nactive  = count(states > 0.5)
        coverage = 0.
        if( self%cont_streak_g0 > 0 .and. nactive > 0 )then
            if( generation < 1 )then
                ! no sample generations recorded: the streak covers the current sample
                coverage = real(count(mask)) / real(nactive)
            else
                coverage = real(count(states > 0.5 .and. nint(sampled) >= self%cont_streak_g0)) / real(nactive)
            endif
        endif
        self%cont_stable_pct   = 100. * frac_min
        self%cont_coverage_pct = 100. * coverage
        write(logfhandle,'(A,F12.3)') '>>> % STABLE CONTINUOUS POSES (LEAST STATE)   ', self%cont_stable_pct
        write(logfhandle,'(A,F12.3)') '>>> % ACTIVE PARTICLES IN THE STABLE STREAK   ', self%cont_coverage_pct
        converged = l_pass .and. coverage >= params%cont_conv_frac
        deallocate(status, dist, dist_inpl, shincarg, stable)
    end function check_cont_conv

    ! a particle of a refine=cont pass is stable when its transaction ended accepted or with a finite
    ! no-improvement and it moved by at most rot_lim (degrees) and shift_lim (A)
    elemental logical function cont_particle_stable( status, rot_deg, shift_a, rot_lim, shift_lim ) result( stable )
        use simple_cartft_pose_opt, only: CARTFT_ACCEPTED, CARTFT_NO_IMPROVEMENT
        integer, intent(in) :: status
        real,    intent(in) :: rot_deg, shift_a, rot_lim, shift_lim
        stable = (status == CARTFT_ACCEPTED .or. status == CARTFT_NO_IMPROVEMENT) .and. &
            &rot_deg <= rot_lim .and. shift_a <= shift_lim
    end function cont_particle_stable

    subroutine calc_continuous_inplane_stats( self, os, mask, available )
        class(convergence), intent(inout) :: self
        class(oris),        intent(inout) :: os
        logical,            intent(in)    :: mask(:)
        logical,            intent(out)   :: available
        real, allocatable :: attempted(:), improved(:)
        integer :: nimproved

        self%cont_inpl_improved_pct = 0.
        self%cont_inpl_attempts     = 0
        available = os%isthere('cont_inpl_attempted') .and. &
            &os%isthere('cont_inpl_improved')
        if( .not. available ) return
        attempted = os%get_all('cont_inpl_attempted')
        improved  = os%get_all('cont_inpl_improved')
        self%cont_inpl_attempts  = count(mask .and. attempted > 0.5)
        nimproved                = count(mask .and. attempted > 0.5 .and. improved > 0.5)
        if( self%cont_inpl_attempts > 0 )then
            self%cont_inpl_improved_pct = 100. * real(nimproved) / real(self%cont_inpl_attempts)
        endif
        deallocate(attempted, improved)
    end subroutine calc_continuous_inplane_stats

    ! The score statistics of a pass over mask and, for a Cartesian pass (l_cart), its pose
    ! statistics: the score is corr_cart for a Cartesian pass and corr for a polar one (C14);
    ! a Cartesian pass attempts every particle it samples, so the attempts are the particles of
    ! mask (the sampled ones) and the improved percentage counts the improved flag among them
    ! (C15, O8). cart_stats tells whether pose statistics were computed.
    subroutine calc_pass_scores( self, os, mask, l_cart, cart_stats )
        class(convergence), intent(inout) :: self
        class(oris),        intent(inout) :: os
        logical,            intent(in)    :: mask(:)
        logical,            intent(in)    :: l_cart
        logical,            intent(out)   :: cart_stats
        self%pose_cont_improved_pct = 0.
        self%pose_cont_attempts     = 0
        cart_stats = l_cart
        if( .not. l_cart )then
            call os%stats('corr', self%score, mask=mask)
            return
        endif
        call os%stats('corr_cart', self%score, mask=mask)
        call self%calc_cont_pose_stats(os, mask, cart_stats)
    end subroutine calc_pass_scores

    ! Count Cartesian pose attempts and accepted updates over the pass's sample.
    ! The caller chooses the score and convergence rule for this pass.
    subroutine calc_cont_pose_stats( self, os, mask, available )
        class(convergence), intent(inout) :: self
        class(oris),        intent(inout) :: os
        logical,            intent(in)    :: mask(:)
        logical,            intent(out)   :: available
        real, allocatable :: improved(:)
        self%pose_cont_improved_pct = 0.
        self%pose_cont_attempts     = count(mask)
        available                  = .true.
        if( self%pose_cont_attempts < 1 ) return
        improved = os%get_all('pose_cont_improved')
        self%pose_cont_improved_pct = 100.*real(count(mask .and. improved > 0.5))/real(self%pose_cont_attempts)
        deallocate(improved)
    end subroutine calc_cont_pose_stats

    subroutine append_stats( self, params, ostats )
        use CPlot2D_wrapper_module, only: plot2D
        use simple_parameters,      only: parameters
        class(convergence), intent(in) :: self
        class(parameters),  intent(in) :: params
        class(oris),        intent(in) :: ostats
        real, allocatable :: iter(:), inpl_dist(:), proj_dist(:)
        real, allocatable :: score(:), proj_overlap(:)
        type(oris)   :: os_prev, os
        type(string) :: fname
        integer      :: i,nl
        if( trim(params%iterstats).ne.'yes' ) return
        fname = ITERSTATS_FILE
        if( file_exists(fname) )then
            nl = nlines(fname )
            call os_prev%new(nl,is_ptcl=.false.)
            call os_prev%read(fname)
            call os%new(nl+1,is_ptcl=.false.)
            do i =1,nl
                call os%transfer_ori(i,os_prev,i)
            enddo
            nl = nl+1
            call os_prev%kill
        else
            call os%new(1,is_ptcl=.false.)
            nl = 1
        endif
        call os%transfer_ori(nl,ostats,1)
        call os%write(fname)
        if( nl > 1 )then
            iter         = os%get_all('ITERATION')
            inpl_dist    = os%get_all('IN-PLANE_DIST')
            score        = os%get_all('SCORE')
            call plot2D(nl,iter,inpl_dist,   'iter_inpl_dist',   line=.true.,xtitle='Iterations',ytitle='Average in-plane distance (degs)')
            call plot2D(nl,iter,score,       'iter_score',       line=.true.,xtitle='Iterations',ytitle='Average score')
            if( os%isthere('ORIENTATION_OVERLAP') )then
                proj_overlap = os%get_all('ORIENTATION_OVERLAP')
                proj_dist    = os%get_all('DIST_BTW_BEST_ORIS')
                call plot2D(nl,iter,proj_dist,   'iter_proj_dist',   line=.true.,xtitle='Iterations',ytitle='Average orientation distance (degs)')
                call plot2D(nl,iter,proj_overlap,'iter_proj_overlap',line=.true.,xtitle='Iterations',ytitle='Average orientation overlap')
            endif
        endif
        call os%kill
        call fname%kill
    end subroutine append_stats

    subroutine plot_projdirs( self, params, os_in, ptcl_mask )
        use CPlot2D_wrapper_module
        use simple_parameters, only: parameters
        class(convergence),   intent(in)    :: self
        class(parameters),    intent(in)    :: params
        class(oris),          intent(inout) :: os_in
        logical, allocatable, intent(in)    :: ptcl_mask(:)
        real,    allocatable :: phi(:), psi(:), logpops(:)
        integer, allocatable :: pops(:), projs(:), inds(:)
        type(string)          :: title
        type(CPlot2D_type)    :: figure
        type(CDataSet_type)   :: center, axis
        type(CDataPoint_type) :: p
        type(oris)            :: os
        type(string)          :: fname_eps, fname_pdf, ps2pdf_cmd
        real(dp)              :: color, x,y, sz
        integer               :: iptcl, nptcls, nprojs, proj, l, iostat, ind
        if( trim(params%iterstats).ne.'yes' ) return
        nptcls = size(ptcl_mask)
        projs  = nint(os_in%get_all('proj'))
        nprojs = max(params%nspace,maxval(projs,mask=ptcl_mask))
        ! gather populations & euler angles
        allocate(phi(nprojs),psi(nprojs),pops(nprojs), logpops(nprojs))
        pops = 0
        phi  = -2.
        psi  = -2.
        do iptcl = 1,nptcls
            if( ptcl_mask(iptcl) )then
                proj = projs(iptcl)
                pops(proj) = pops(proj) + 1
                if( phi(proj) < -1. )then
                    phi(proj) = os_in%e1get(iptcl)
                    psi(proj) = os_in%e2get(iptcl)
                endif
            endif
        enddo
        where( pops == 0 )
            phi = 0.
            psi = 0.
        end where
        ! raw populations output
        call os%new(nprojs,is_ptcl=.false.)
        do proj = 1,nprojs
            call os%set(proj,'pop',pops(proj))
            if( pops(proj) == 0 ) cycle
            call os%set(proj,'e1',phi(proj))
            call os%set(proj,'e2',psi(proj))
        enddo
        call os%write(string('projdir_pops.txt'))
        call os%kill
        ! sorting
        where( pops==0 )
            logpops = 0
        else where
            logpops = log10(real(pops)+0.1)
        end where
        logpops = logpops / maxval(logpops)
        inds = (/(proj,proj=1,nprojs)/)
        call hpsort(logpops,inds)
        ! Plot
        call CPlot2D__new(figure, 'Projection Directions Distribution'//C_NULL_CHAR)
        call CPlot2D__SetDrawXAxisGridLines(figure, C_FALSE)
        call CPlot2D__SetDrawYAxisGridLines(figure, C_FALSE)
        call CPlot2D__SetXAxisSize(figure, 400._c_double)
        call CPlot2D__SetYAxisSize(figure, 400._c_double)
        title = 'Phi'//C_NULL_CHAR
        call CPlot2D__SetXAxisTitle(figure, title%to_char())
        title = 'Psi'//C_NULL_CHAR
        call CPlot2D__SetYAxisTitle(figure, title%to_char())
        call CPlot2D__SetDrawLegend(figure, C_FALSE)
        ! axes
        call CDataSet__new(axis)
        call CDataSet__SetDrawMarker(axis, C_FALSE)
        call CDataSet__SetDrawLine(axis, C_TRUE)
        call CDataSet__SetDatasetColor(axis, 0.d0,0.d0,0.d0)
        call CDataSet_addpoint(axis,-180., 0.)
        call CDataSet_addpoint(axis, 180., 0.)
        call CPlot2D__AddDataSet(figure, axis)
        call CDataSet__delete(axis)
        call CDataSet__new(axis)
        call CDataSet__SetDrawMarker(axis, C_FALSE)
        call CDataSet__SetDrawLine(axis, C_TRUE)
        call CDataSet__SetDatasetColor(axis, 0.d0,0.d0,0.d0)
        call CDataSet_addpoint(axis, 0., 0.)
        call CDataSet_addpoint(axis, 0., 180.)
        call CPlot2D__AddDataSet(figure, axis)
        call CDataSet__delete(axis)
        ! orientations
        do ind = 1,nprojs
            proj = inds(ind)
            if( pops(proj) == 0 ) cycle
            sz    = 8.d0 * real(logpops(ind),dp)
            color = 1.d0 - real(logpops(ind),dp)
            x     = real(phi(proj)-180.,dp)
            y     = real(psi(proj),dp)
            call CDataSet__new(center)
            call CDataSet__SetDrawMarker(center, C_TRUE)
            call CDataSet__SetMarkerSize(center, sz)
            call CDataSet__SetDatasetColor(center,color,color,1.d0)
            call CDataPoint__new2(x, y, p)
            call CDataSet__AddDataPoint(center, p)
            call CDataPoint__delete(p)
            call CPlot2D__AddDataSet(figure, center)
            call CDataSet__delete(center)
        enddo
        ! write
        fname_eps = 'iter_projdir_'//int2str_pad(params%which_iter,3)//'.eps'//C_NULL_CHAR
        call CPlot2D__OutputPostScriptPlot(figure, fname_eps%to_char())
        call CPlot2D__delete(figure)
        l = fname_eps%strlen_trim()
        fname_eps = fname_eps%to_char([1,l-1]) ! removing trailing C NULL character
        fname_pdf = 'iter_projdir_'//int2str_pad(params%which_iter,3)//'.pdf'
        ps2pdf_cmd = 'gs -q -sDEVICE=pdfwrite -dNOPAUSE -dBATCH -dSAFER -dDEVICEWIDTHPOINTS=512 -dDEVICEHEIGHTPOINTS=512 -sOutputFile='&
            //fname_pdf%to_char()//' '//fname_eps%to_char()
        call exec_cmdline(ps2pdf_cmd, suppress_errors=.true., exitstat=iostat)
        if( iostat == 0 ) call del_file(fname_eps)
    end subroutine plot_projdirs

    ! the first iteration of the annealing tail (0: none yet)
    integer function anneal_tail_start( self ) result( it )
        class(convergence), intent(in) :: self
        it = self%prob_beta_tail_start
    end function anneal_tail_start

    ! before the draws of iteration which_iter: a run with an annealing tail not yet started starts it on this
    ! iteration when its budget (maxits from startit) has PROB_BETA_TAIL iterations or fewer left, this one
    ! included, so the ramp reaches prob_beta_end at the budget's last iteration
    subroutine start_budget_tail( self, params )
        use simple_parameters, only: parameters
        use simple_defs,       only: PROB_BETA_TAIL
        class(convergence), intent(inout) :: self
        class(parameters),  intent(in)    :: params
        if( self%prob_beta_tail_start > 0 ) return
        if( .not. has_anneal_tail(params) ) return
        if( params%which_iter + PROB_BETA_TAIL < params%startit + params%maxits ) return
        self%prob_beta_tail_start = params%which_iter
        write(logfhandle,'(A,I0,A,I0)') '>>> BUDGET END, annealing the posterior draws over the last ', &
            &PROB_BETA_TAIL, ' iterations from iteration ', params%which_iter
    end subroutine start_budget_tail

    ! a probabilistic run whose draws anneal to prob_beta_end (set, and other than prob_beta)
    logical function has_anneal_tail( params )
        use simple_parameters, only: parameters
        class(parameters), intent(in) :: params
        has_anneal_tail = params%l_prob_align_mode .and. params%prob_beta_end > TINY .and. &
            &abs(params%prob_beta_end - params%prob_beta) > TINY
    end function has_anneal_tail

    ! the state readout of the probabilistic assignment's joint draw, for the statistics file of the next
    ! check_conv3D: the mean state n_eff at the draw's factor and at 1, the draws' fraction in the row mode's state
    ! and per state the unrefined share of its block's tempered mass (below zero: the state had no rows)
    subroutine set_state_readout( self, neff_draw, neff_phys, mode_frac, mass_unref )
        class(convergence), intent(inout) :: self
        real,               intent(in)    :: neff_draw, neff_phys, mode_frac, mass_unref(:)
        self%state_neff_draw = neff_draw
        self%state_neff_phys = neff_phys
        self%state_mode_frac = mode_frac
        if( allocated(self%state_mass_unref) ) deallocate(self%state_mass_unref)
        allocate(self%state_mass_unref(size(mass_unref)), source=mass_unref)
        self%l_state_readout = .true.
    end subroutine set_state_readout

    real function get( self, which )
        class(convergence), intent(in) :: self
        character(len=*),   intent(in) :: which
        get = 0.
        select case(which)
            case('iter')
                get = real(self%iteration)
            case('corr')
                get = self%score%avg
            case('dist')
                get = self%dist%avg
            case('dist_inpl')
                get = self%dist_inpl%avg
            case('frac_srch')
                get = self%frac_srch%avg
            case('mi_class')
                get = self%mi_class
            case('mi_proj')
                get = self%mi_proj
            case('mi_state')
                get = self%mi_state
            case('cont_inpl_improved_pct')
                get = self%cont_inpl_improved_pct
            case('cont_inpl_attempts')
                get = real(self%cont_inpl_attempts)
            case('pose_cont_improved_pct')
                get = self%pose_cont_improved_pct
            case('pose_cont_attempts')
                get = real(self%pose_cont_attempts)
            case('cont_stable_pct')
                get = self%cont_stable_pct
            case('cont_coverage_pct')
                get = self%cont_coverage_pct
            case('progress')
                get = self%progress
        end select
    end function get

end module simple_convergence
