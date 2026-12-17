!@descr: unit tests for the 3D and 2D convergence reports, the annealing tails and the refine=cont convergence rule (simple_convergence)
! N19: a Cartesian pass reports the mean corr_cart, attempts and improved percentage over its sample;
! a polar pass reports corr. N25: a refine=cont pass converges when 90% of every state moved at most
! 0.5 deg and 1 A with an accepted or no-improvement outcome, over a streak covering 90% of the active
! particles (the cont_conv_rot, cont_conv_shift and cont_conv_frac defaults; the parameters replace
! them); a discrete pass, with or without the continuous pass, keeps its own rule. The multi-state rule
! converges on the state overlap and the scan together; with scan_exit=yes (solve3D's multi-state
! shc stage 2, fracsrch=95) the scan alone also ends it, and without the key (stage 1, fracsrch=99,
! and every other user) a low overlap holds it. Expected values are hand-counted from the fixtures.
submodule (simple_convergence) simple_convergence_tester
use simple_parameters,      only: parameters
use simple_cartft_pose_opt, only: CARTFT_NOT_ATTEMPTED, CARTFT_INVALID_PREPARATION, CARTFT_ACCEPTED, &
    &CARTFT_NO_IMPROVEMENT, CARTFT_NO_RELIABLE_UPDATE, CARTFT_BOUND_REJECTED, CARTFT_INVALID_NUMERICS, &
    &CARTFT_ITERATION_LIMIT
use simple_test_utils
implicit none

integer, parameter :: NPTCLS = 6
integer, parameter :: NCONT  = 10 ! particles of the refine=cont rule fixture (90% is nine)
real,    parameter :: TOL    = 1.e-5

contains

    module subroutine run_all_convergence_tests()
        write(*,'(A)') '**** running all convergence tests ****'
        write(*,'(A)') 'test_cartesian_pass_scores'
        call test_cartesian_pass_scores()
        write(*,'(A)') 'test_polar_pass_scores'
        call test_polar_pass_scores()
        write(*,'(A)') 'test_cartesian_pass_statistics'
        call test_cartesian_pass_statistics()
        write(*,'(A)') 'test_cont_particle_stable'
        call test_cont_particle_stable()
        write(*,'(A)') 'test_cont_rule_full_sample'
        call test_cont_rule_full_sample()
        write(*,'(A)') 'test_cont_rule_streak'
        call test_cont_rule_streak()
        write(*,'(A)') 'test_cont_rule_tunable'
        call test_cont_rule_tunable()
        write(*,'(A)') 'test_multistate_scan_exit'
        call test_multistate_scan_exit()
        write(*,'(A)') 'test_lpexit_gain_guard'
        call test_lpexit_gain_guard()
        write(*,'(A)') 'test_posterior_overlap_rule'
        call test_posterior_overlap_rule()
        call test_sigma2_annealing_convergence()
        write(*,'(A)') 'test_posterior_multistate_overlap'
        call test_posterior_multistate_overlap()
        write(*,'(A)') 'test_posterior_minimum_iterations'
        call test_posterior_minimum_iterations()
        write(*,'(A)') 'test_posterior_anneal_tail'
        call test_posterior_anneal_tail()
        write(*,'(A)') 'test_posterior_anneal_tail2D'
        call test_posterior_anneal_tail2D()
        write(*,'(A)') 'test_posterior_exits_weighted_insertion'
        call test_posterior_exits_weighted_insertion()
        write(*,'(A)') 'test_stage_plateau_exit'
        call test_stage_plateau_exit()
        write(*,'(A)') 'test_stage_exit_progress'
        call test_stage_exit_progress()
        write(*,'(A)') 'test_stage_exit_shell_boundary'
        call test_stage_exit_shell_boundary()
        write(*,'(A)') 'test_state_readout_keys'
        call test_state_readout_keys()
        write(*,'(A)') 'test_posterior_anneal_tail_states'
        call test_posterior_anneal_tail_states()
        call del_file(STATS_FILE)
    end subroutine run_all_convergence_tests

    ! the state readout of the joint draw in STATS_FILE: set before a check, its n_eff at the draw's factor and at 1,
    ! the mode fraction and the unrefined mass share of every state with rows are written (a state without rows,
    ! share below zero, is not); the next check without a new readout writes none of them
    subroutine test_state_readout_keys()
        class(parameters), allocatable :: params
        type(convergence) :: conv
        type(cmdline)     :: cline
        type(oris)        :: os, ostats
        logical           :: l_conv
        call del_file(STATS_FILE)
        allocate(params)
        params%nstates           = 1
        params%trs               = 5.
        params%refine            = 'prob'
        params%l_prob_align_mode = .true.
        params%prob_beta         = 0.3
        params%prob_beta_end     = 0.3
        params%startit           = 1
        params%maxits            = 25
        params%topk              = 1
        call cline%set('trs',      5.)
        call cline%set('overlap',  0.99)
        call cline%set('fracsrch', 99.)
        params%which_iter = 1
        call posterior_field(os, 7.5, 6.5)
        call conv%set_state_readout(2.25, 1.5, 0.75, [0.125, -1., 0.5])
        l_conv = conv%check_conv3D(params, cline, os, 40.)
        call os%kill
        call ostats%new(1, is_ptcl=.false.)
        call ostats%read(string(STATS_FILE))
        call assert_true(ostats%isthere('STATE_NEFF_DRAW'), 'the state readout: STATE_NEFF_DRAW written')
        call assert_real(2.25,  ostats%get(1,'STATE_NEFF_DRAW'),          TOL, 'the state readout: the n_eff at the draw''s factor')
        call assert_real(1.5,   ostats%get(1,'STATE_NEFF_PHYS'),          TOL, 'the state readout: the n_eff at factor 1')
        call assert_real(0.75,  ostats%get(1,'STATE_MODE_FRAC'),          TOL, 'the state readout: the mode fraction')
        call assert_real(0.125, ostats%get(1,'STATE_MASS_UNREFINED01'),   TOL, 'the state readout: state 1''s unrefined share')
        call assert_false(ostats%isthere('STATE_MASS_UNREFINED02'), 'the state readout: a state without rows has no share')
        call assert_real(0.5,   ostats%get(1,'STATE_MASS_UNREFINED03'),   TOL, 'the state readout: state 3''s unrefined share')
        call ostats%kill
        params%which_iter = 2
        call posterior_field(os, 7.5, 6.5)
        l_conv = conv%check_conv3D(params, cline, os, 40.)
        call os%kill
        call ostats%new(1, is_ptcl=.false.)
        call ostats%read(string(STATS_FILE))
        call assert_false(ostats%isthere('STATE_NEFF_DRAW'), 'the state readout: not written again without a new readout')
        call assert_false(ostats%isthere('STATE_MASS_UNREFINED01'), 'the state readout: no stale share')
        call ostats%kill
        call cline%kill
        deallocate(params)
        call del_file(STATS_FILE)
    end subroutine test_state_readout_keys

    ! the polar shift map's centring exit (shift_sigma > 0 with the window's radius): two consecutive iterations
    ! with no sampled particle carrying posterior mass beyond the window converge an otherwise unconverged run, an
    ! iteration where they all do resets the count, and the key off never exits on it

    ! the 2D annealing tail (as the 3D one, keyed on the class overlap): a refine=prob run with prob_beta_end above
    ! prob_beta whose class overlap converges starts the tail at the first converged iteration past minits (tail_start
    ! = the next iteration) and converges at the tail's last iteration, PROB_BETA_TAIL after its start; before an
    ! iteration's draws the budget starts the tail on the first of its last PROB_BETA_TAIL iterations, so it completes
    ! at maxits, from the first iteration when the budget is PROB_BETA_TAIL (solve2D's last stage); a flat run has no
    ! tail and converges as before
    subroutine test_posterior_anneal_tail2D()
        class(parameters), allocatable :: params
        type(convergence) :: conv, conv_short, conv_tight, conv_flat
        type(cmdline)     :: cline
        type(oris)        :: os
        logical           :: conv_at(10)
        integer           :: it
        call del_file(STATS_FILE)
        allocate(params)
        params%refine            = 'prob'
        params%l_prob_align_mode = .true.
        params%prob_beta         = 0.3
        params%prob_beta_end     = 1.
        params%startit           = 1
        params%minits            = 3
        params%maxits            = 25
        params%trs               = 5.
        call cline%set('trs',      5.)
        call cline%set('overlap',  0.99)
        call cline%set('fracsrch', 99.)
        ! the class overlap converged from the first iteration: the tail starts once minits is reached
        do it = 1, 10
            params%which_iter = it
            call conv%start_budget_tail(params)
            call converged_field(os)
            conv_at(it) = conv%check_conv2D(params, cline, os, 10, 40.)
            call os%kill
            if( it == 2 ) call assert_int(0, conv%anneal_tail_start(), '2D: a converged iteration before minits starts no tail')
            if( it == 3 ) call assert_int(4, conv%anneal_tail_start(), '2D: the first converged iteration past minits starts the tail at the next')
        enddo
        call assert_true(.not. any(conv_at(1:3)), '2D: the search phase does not converge')
        call assert_true(.not. any(conv_at(4:4+PROB_BETA_TAIL-2)), '2D: the tail does not converge before its last iteration')
        call assert_true(conv_at(4+PROB_BETA_TAIL-1), '2D: the tail converges at its last iteration')
        call assert_true(conv_at(4+PROB_BETA_TAIL), '2D: a completed tail stays converged')
        ! a budget too short (minits = maxits, as solve2D's long stages): the tail completes at maxits
        call del_file(STATS_FILE)
        conv_short = convergence()
        params%minits = PROB_BETA_TAIL + 1
        params%maxits = PROB_BETA_TAIL + 1
        do it = 1, params%maxits
            params%which_iter = it
            call conv_short%start_budget_tail(params)
            if( it == 1 ) call assert_int(0, conv_short%anneal_tail_start(), '2D: a budget with room for the tail starts none at its first iteration')
            if( it == 2 ) call assert_int(2, conv_short%anneal_tail_start(), '2D: a short budget starts the tail at its second iteration')
            call converged_field(os)
            conv_at(it) = conv_short%check_conv2D(params, cline, os, 10, 40.)
            call os%kill
        enddo
        call assert_true(.not. any(conv_at(1:params%maxits-1)), '2D: a short budget does not converge before its last iteration')
        call assert_true(conv_at(params%maxits), '2D: a short budget anneals to its last iteration')
        ! a budget of the tail's length (solve2D's last stage): the tail runs from its first iteration and completes at maxits
        call del_file(STATS_FILE)
        conv_tight = convergence()
        params%minits = PROB_BETA_TAIL
        params%maxits = PROB_BETA_TAIL
        do it = 1, params%maxits
            params%which_iter = it
            call conv_tight%start_budget_tail(params)
            if( it == 1 ) call assert_int(1, conv_tight%anneal_tail_start(), '2D: a budget of the tail''s length starts it at its first iteration')
            call converged_field(os)
            conv_at(it) = conv_tight%check_conv2D(params, cline, os, 10, 40.)
            call os%kill
        enddo
        call assert_true(.not. any(conv_at(1:params%maxits-1)), '2D: a budget of the tail''s length does not converge early')
        call assert_true(conv_at(params%maxits), '2D: a budget of the tail''s length reaches prob_beta_end at its last iteration')
        ! no tail: the overlap rule converges as before
        call del_file(STATS_FILE)
        conv_flat = convergence()
        params%minits        = 3
        params%maxits        = 25
        params%prob_beta_end = params%prob_beta
        do it = 1, 3
            params%which_iter = it
            call conv_flat%start_budget_tail(params)
            call converged_field(os)
            conv_at(it) = conv_flat%check_conv2D(params, cline, os, 10, 40.)
            call os%kill
        enddo
        call assert_int(0, conv_flat%anneal_tail_start(), '2D: a flat run starts no tail')
        call assert_true(all(conv_at(1:3)), '2D: a flat run converges on the class overlap (minits is the caller''s)')
        call cline%kill
        deallocate(params)
        call del_file(STATS_FILE)

    contains

        ! NPTCLS particles whose class overlap is complete and whose search scanned everything
        subroutine converged_field( os_loc )
            type(oris), intent(inout) :: os_loc
            integer :: i
            call os_loc%new(NPTCLS, is_ptcl=.true.)
            do i = 1, NPTCLS
                call os_loc%set_state(i, 1)
                call os_loc%set(i, 'updatecnt', 1.)
                call os_loc%set(i, 'sampled',   1.)
                call os_loc%set(i, 'class',     real(i))
                call os_loc%set(i, 'frac',      100.)
                call os_loc%set(i, 'mi_class',  1.)
                call os_loc%set(i, 'corr',      0.5)
                call os_loc%set(i, 'dist_inpl', 0.1)
                call os_loc%set(i, 'shincarg',  0.1)
                call os_loc%set(i, 'lp',        8.)
                call os_loc%set(i, 'lp_est',    8.)
                call os_loc%set(i, 'res',       8.)
            end do
        end subroutine converged_field

    end subroutine test_posterior_anneal_tail2D

    ! the annealing tail: a refine=prob run with prob_beta_end above prob_beta
    ! searches flat while the resolution gains (FSC 0.5 or 0.143 finer than the previous iteration), starts the
    ! tail at the first iteration where neither gained (tail_start = the next iteration), and converges at the
    ! tail's last iteration, PROB_BETA_TAIL after its start; before an iteration's draws the budget starts the tail
    ! on the first of its last PROB_BETA_TAIL iterations; a run without prob_beta_end never starts a tail
    subroutine test_posterior_anneal_tail()
        class(parameters), allocatable :: params
        type(convergence) :: conv, conv_short, conv_tight, conv_flat
        type(cmdline)     :: cline
        type(oris)        :: os
        real              :: res05(8), res143(8)
        logical           :: conv_at(8)
        integer           :: it
        call del_file(STATS_FILE)
        res05  = [7.5, 7.0, 7.0, 6.9, 6.9, 6.9, 6.9, 6.9] ! gain at 2, flat at 3 (stall), a late gain inside the tail
        res143 = [6.5, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0]
        allocate(params)
        params%nstates          = 1
        params%trs              = 5.
        params%refine           = 'prob'
        params%l_prob_align_mode = .true.
        params%prob_beta        = 0.3
        params%prob_beta_end    = 1.
        params%startit          = 1
        params%maxits           = 25
        params%topk             = 1 ! the single draw's rules; the margin under topk > 1 has its own test
        call cline%set('trs',      5.)
        call cline%set('overlap',  0.99)
        call cline%set('fracsrch', 99.)
        do it = 1, 8
            params%which_iter = it
            call conv%start_budget_tail(params)
            call posterior_field(os, res05(it), res143(it))
            conv_at(it) = conv%check_conv3D(params, cline, os, 40.)
            call os%kill
            if( it == 2 ) call assert_int(0, conv%anneal_tail_start(), 'a gaining iteration starts no tail')
            if( it == 3 ) call assert_int(4, conv%anneal_tail_start(), 'the first iteration without gain starts the tail at the next')
        enddo
        call assert_true(.not. any(conv_at(1:3)), 'the search phase does not converge')
        call assert_true(.not. any(conv_at(4:4+PROB_BETA_TAIL-2)), 'the tail does not converge before its last iteration')
        call assert_true(conv_at(4+PROB_BETA_TAIL-1), 'the tail converges at its last iteration')
        call assert_int(4, conv%anneal_tail_start(), 'a gain inside the tail does not restart it')
        ! a budget too short for a stall: the tail starts so that it completes within it
        call del_file(STATS_FILE)
        conv_short = convergence()
        params%maxits = PROB_BETA_TAIL + 2
        do it = 1, params%maxits
            params%which_iter = it
            call conv_short%start_budget_tail(params)
            if( it == 2 ) call assert_int(0, conv_short%anneal_tail_start(), 'a short budget starts no tail before its last PROB_BETA_TAIL iterations')
            if( it == 3 ) call assert_int(3, conv_short%anneal_tail_start(), 'a short budget starts the tail on the first of its last PROB_BETA_TAIL iterations')
            call posterior_field(os, res05(it), res143(it))
            conv_at(it) = conv_short%check_conv3D(params, cline, os, 40.)
            call os%kill
        enddo
        call assert_true(.not. any(conv_at(1:params%maxits-1)), 'a short budget does not converge before its last iteration')
        call assert_true(conv_at(params%maxits), 'a short budget anneals to its last iteration')
        ! a budget of the tail's length: the tail runs from the first iteration and completes at the last
        call del_file(STATS_FILE)
        conv_tight = convergence()
        params%maxits = PROB_BETA_TAIL
        do it = 1, params%maxits
            params%which_iter = it
            call conv_tight%start_budget_tail(params)
            if( it == 1 ) call assert_int(1, conv_tight%anneal_tail_start(), 'a budget of the tail''s length starts it at its first iteration')
            call posterior_field(os, res05(it), res143(it))
            conv_at(it) = conv_tight%check_conv3D(params, cline, os, 40.)
            call os%kill
        enddo
        call assert_true(.not. any(conv_at(1:params%maxits-1)), 'a budget of the tail''s length does not converge early')
        call assert_true(conv_at(params%maxits), 'a budget of the tail''s length reaches prob_beta_end at its last iteration')
        ! no prob_beta_end: no tail
        call del_file(STATS_FILE)
        conv_flat = convergence()
        params%maxits        = 25
        params%prob_beta_end = params%prob_beta
        do it = 1, 4
            params%which_iter = it
            call conv_flat%start_budget_tail(params)
            call posterior_field(os, 7.0, 6.0)
            conv_at(it) = conv_flat%check_conv3D(params, cline, os, 40.)
            call os%kill
        enddo
        call assert_int(0, conv_flat%anneal_tail_start(), 'a flat run (prob_beta_end = prob_beta) starts no tail')
        call assert_true(.not. any(conv_at(1:4)), 'a flat run does not converge on the stall')
        call cline%kill
        deallocate(params)
        call del_file(STATS_FILE)
    end subroutine test_posterior_anneal_tail

    ! the annealing tail's stall over every populated state (two states, the single draw's rule): a state still
    ! gaining keeps the tail from starting although the best state stalls (state 1 flat from iteration 3, state 2
    ! gaining until 4: the tail starts at 5); a state without a resolution is skipped (state 2 without one: state 1's
    ! stall at iteration 3 starts the tail at 4); when no state is in both records, the best state's test decides
    ! (state 2 alone at iteration 1, state 1 alone at 2, 8.5 / 7.5 A not finer than 8.0 / 7.0 A: the tail at 3)
    subroutine test_posterior_anneal_tail_states()
        class(parameters), allocatable :: params
        type(convergence) :: conv
        type(cmdline)     :: cline
        type(oris)        :: os
        real              :: s1(2,4), s2(2,4)
        logical           :: l_conv
        integer           :: it
        allocate(params)
        params%nstates           = 2
        params%trs               = 5.
        params%refine            = 'prob'
        params%l_prob_align_mode = .true.
        params%prob_beta         = 0.3
        params%prob_beta_end     = 1.
        params%startit           = 1
        params%maxits            = 25
        params%topk              = 1
        call cline%set('trs',      5.)
        call cline%set('overlap',  0.99)
        call cline%set('fracsrch', 99.)
        ! one state gaining holds the tail
        call del_file(STATS_FILE)
        s1 = reshape([7.5,6.5, 7.0,6.0, 7.0,6.0, 7.0,6.0], [2,4])
        s2 = reshape([9.0,8.0, 8.5,7.5, 8.0,7.0, 8.0,7.0], [2,4])
        do it = 1, 4
            params%which_iter = it
            call posterior_field_states(os, s1(:,it), s2(:,it))
            l_conv = conv%check_conv3D(params, cline, os, 40.)
            call os%kill
            if( it == 3 ) call assert_int(0, conv%anneal_tail_start(), 'a state still gaining keeps the tail from starting')
        enddo
        call assert_int(5, conv%anneal_tail_start(), 'no state gaining starts the tail at the next iteration')
        ! a state without a resolution is skipped
        call del_file(STATS_FILE)
        conv = convergence()
        s2 = 0.
        do it = 1, 3
            params%which_iter = it
            call posterior_field_states(os, s1(:,it), s2(:,it))
            l_conv = conv%check_conv3D(params, cline, os, 40.)
            call os%kill
        enddo
        call assert_int(4, conv%anneal_tail_start(), 'a state without a resolution is skipped')
        ! no state in both records: the best state's test
        call del_file(STATS_FILE)
        conv = convergence()
        s1(:,1) = 0.
        s1(:,2) = [8.5, 7.5]
        s2(:,1) = [8.0, 7.0]
        s2(:,2) = 0.
        do it = 1, 2
            params%which_iter = it
            call posterior_field_states(os, s1(:,it), s2(:,it))
            l_conv = conv%check_conv3D(params, cline, os, 40.)
            call os%kill
        enddo
        call assert_int(3, conv%anneal_tail_start(), 'every state skipped: the best state''s test decides')
        call cline%kill
        deallocate(params)
        call del_file(STATS_FILE)
    end subroutine test_posterior_anneal_tail_states

    ! NPTCLS particles (full scan, overlap 0.5: below the posterior overlap limit, so only the exits under test end a
    ! stage), the first half in state 1 and the second in state 2, at each state's FSC=0.5 and FSC=0.143 resolutions
    ! r(1:2) (0: none)
    subroutine posterior_field_states( os_loc, r_s1, r_s2 )
        type(oris), intent(inout) :: os_loc
        real,       intent(in)    :: r_s1(2), r_s2(2)
        integer :: i
        call os_loc%new(NPTCLS, is_ptcl=.true.)
        do i = 1, NPTCLS
            call os_loc%set(i, 'updatecnt', 1.)
            call os_loc%set(i, 'sampled',   1.)
            call os_loc%set(i, 'frac',      100.)
            call os_loc%set(i, 'mi_proj',   0.5)
            call os_loc%set(i, 'mi_state',  1.)
            call os_loc%set(i, 'corr',      0.5)
            if( i <= NPTCLS / 2 )then
                call os_loc%set_state(i, 1)
                call os_loc%set(i, 'res05', r_s1(1))
                call os_loc%set(i, 'res',   r_s1(2))
            else
                call os_loc%set_state(i, 2)
                call os_loc%set(i, 'res05', r_s2(1))
                call os_loc%set(i, 'res',   r_s2(2))
            endif
        end do
    end subroutine posterior_field_states

    ! NPTCLS particles (full scan, aligned before, overlap 0.5: below the posterior overlap limit, so only the exits
    ! under test end a stage) at the given FSC=0.5 and FSC=0.143 resolutions
    subroutine posterior_field( os_loc, r05, r143 )
        type(oris), intent(inout) :: os_loc
        real,       intent(in)    :: r05, r143
        integer :: i
        call os_loc%new(NPTCLS, is_ptcl=.true.)
        do i = 1, NPTCLS
            call os_loc%set_state(i, 1)
            call os_loc%set(i, 'updatecnt', 2.)
            call os_loc%set(i, 'sampled',   1.)
            call os_loc%set(i, 'frac',      100.)
            call os_loc%set(i, 'mi_proj',   0.5)
            call os_loc%set(i, 'corr',      0.5)
            call os_loc%set(i, 'res05',     r05)
            call os_loc%set(i, 'res',       r143)
        end do
    end subroutine posterior_field

    ! the weighted insertion's margin on the resolution exits (topk > 1): with a box of 100 pixels at 1 A the
    ! shells are 100/k A, so lpexit 8 A (shell 13) becomes 7.143 A (shell 14), and no gain means none over two
    ! iterations. A stage at 7.5, 7.0, 7.0, 7.0 A exits at its third iteration under the single draw and at its
    ! fourth under topk 2; a stage settling at 7.2 A, past the limit but not past the next shell, exits under the
    ! single draw and never under topk 2; the annealing tail's stall test (FSC 0.5 and 0.143 both flat) starts the
    ! tail at the fourth iteration under the single draw and at the fifth under topk 2
    subroutine test_posterior_exits_weighted_insertion()
        class(parameters), allocatable :: params
        type(convergence) :: conv1, conv2, conv_shell1, conv_shell2, tail1, tail2
        type(cmdline)     :: cline
        type(oris)        :: os
        real              :: res05(6), res143(6)
        logical           :: at1(6), at2(6)
        integer           :: it
        call del_file(STATS_FILE)
        allocate(params)
        params%nstates           = 1
        params%trs               = 5.
        params%refine            = 'prob'
        params%l_prob_align_mode = .true.
        params%prob_beta         = 0.3
        params%prob_beta_end     = 0.3
        params%startit           = 1
        params%maxits            = 25
        params%box               = 100
        params%smpd              = 1.
        params%lpexit            = 8.
        call cline%set('trs',      5.)
        call cline%set('overlap',  0.99)
        call cline%set('fracsrch', 99.)
        ! the stage resolution exit: past the limit and no longer gaining
        res05  = [7.5, 7.0, 7.0, 7.0, 7.0, 7.0]
        res143 = [6.5, 6.0, 6.0, 6.0, 6.0, 6.0]
        params%topk = 1
        call run_stage(conv1, at1)
        params%topk = 2
        call run_stage(conv2, at2)
        call assert_true(.not. at1(1) .and. .not. at1(2) .and. at1(3), 'the single draw exits at the third iteration, the first without gain')
        call assert_true(.not. any(at2(1:3)) .and. at2(4), 'topk 2 exits at the fourth iteration, the second without gain')
        ! past the limit but not past the next shell: no exit under the margin
        res05  = [7.5, 7.2, 7.2, 7.2, 7.2, 7.2]
        params%topk = 1
        call run_stage(conv_shell1, at1)
        params%topk = 2
        call run_stage(conv_shell2, at2)
        call assert_true(at1(3), 'the single draw exits at 7.2 A against the 8 A limit')
        call assert_true(.not. any(at2(1:4)), 'topk 2 wants the FSC a shell past the limit (7.143 A) and does not exit at 7.2 A')
        call assert_true(at2(5), 'the plateau exit ends the stage flat since its second iteration at the fifth')
        ! the annealing tail's stall test
        params%lpexit        = 0.
        params%prob_beta_end = 1.
        res05  = [7.5, 7.0, 7.0, 7.0, 7.0, 7.0]
        params%topk = 1
        call run_stage(tail1, at1)
        params%topk = 2
        call run_stage(tail2, at2)
        call assert_int(4, tail1%anneal_tail_start(), 'the single draw starts the tail after the first iteration without gain')
        call assert_int(5, tail2%anneal_tail_start(), 'topk 2 starts the tail after the second iteration without gain')
        call cline%kill
        deallocate(params)
        call del_file(STATS_FILE)

    contains

        ! six iterations of a stage from a fresh stats file, the verdicts in at
        subroutine run_stage( conv, at )
            type(convergence), intent(inout) :: conv
            logical,           intent(out)   :: at(6)
            call del_file(STATS_FILE)
            do it = 1, 6
                params%which_iter = it
                call posterior_field(os, res05(it), res143(it))
                at(it) = conv%check_conv3D(params, cline, os, 40.)
                call os%kill
            enddo
        end subroutine run_stage

    end subroutine test_posterior_exits_weighted_insertion

    ! the plateau exit (lpexit set, here far finer than the stage reaches): no gain on the stage's best FSC=0.5
    ! or FSC=0.143 and no overlap rise of 0.02 for three iterations ends the stage; any of them restarts the
    ! count; a new startit starts new bests
    subroutine test_stage_plateau_exit()
        class(parameters), allocatable :: params
        real,              parameter   :: MI_RISE(6) = [0.1, 0.2, 0.3, 0.31, 0.32, 0.33]
        type(convergence) :: conv_flat, conv_gain05, conv_gain143, conv_mi
        type(cmdline)     :: cline
        type(oris)        :: os
        logical           :: at(6)
        integer           :: it
        allocate(params)
        params%nstates           = 1
        params%trs               = 5.
        params%refine            = 'prob'
        params%l_prob_align_mode = .true.
        params%prob_beta         = 0.3
        params%prob_beta_end     = 0.3
        params%topk              = 1
        params%startit           = 1
        params%maxits            = 25
        params%box               = 100
        params%smpd              = 1.
        params%lpexit            = 4.
        call cline%set('trs',      5.)
        call cline%set('overlap',  0.99)
        call cline%set('fracsrch', 99.)
        call run_stage(conv_flat,    [9., 9.5, 9., 9., 9., 9.], [7., 7., 7., 7., 7., 7.])
        call assert_true(.not. any(at(1:3)) .and. at(4), 'a stage flat from its first iteration exits at its fourth')
        call run_stage(conv_gain05,  [9., 9., 8.5, 8.5, 8.5, 8.5], [7., 7., 7., 7., 7., 7.])
        call assert_true(.not. any(at(1:5)) .and. at(6), 'an FSC=0.5 gain at the third iteration moves the exit to the sixth')
        call run_stage(conv_gain143, [9., 9., 9., 9., 9., 9.], [7., 7., 6.5, 6.5, 6.5, 6.5])
        call assert_true(.not. any(at(1:5)) .and. at(6), 'an FSC=0.143 gain at the third iteration moves the exit to the sixth')
        ! The small increases after iteration three accumulate to another significant overlap gain.
        call del_file(STATS_FILE)
        do it = 1, 6
            params%which_iter = it
            call posterior_field(os, 9., 7.)
            call os%set_all2single('mi_proj', MI_RISE(it))
            at(it) = conv_mi%check_conv3D(params, cline, os, 40.)
            call os%kill
        enddo
        call assert_false(any(at), 'continued overlap gains below 0.02 per iteration still delay the plateau')
        ! the next stage on the same object: its first iteration starts new bests
        call del_file(STATS_FILE)
        params%startit    = 7
        params%which_iter = 7
        call posterior_field(os, 9., 7.)
        call assert_false(conv_flat%check_conv3D(params, cline, os, 40.), 'a new stage inherited the previous stage''s plateau')
        call os%kill
        params%lpexit     = 0.
        params%startit    = 1
        call run_stage(conv_flat, [9., 9., 9., 9., 9., 9.], [7., 7., 7., 7., 7., 7.])
        call assert_false(any(at), 'the plateau exit fired without lpexit')
        call cline%kill
        deallocate(params)
        call del_file(STATS_FILE)

    contains

        subroutine run_stage( conv, r05, r143 )
            type(convergence), intent(inout) :: conv
            real,              intent(in)    :: r05(6), r143(6)
            call del_file(STATS_FILE)
            do it = 1, 6
                params%which_iter = it
                call posterior_field(os, r05(it), r143(it))
                at(it) = conv%check_conv3D(params, cline, os, 40.)
                call os%kill
            enddo
        end subroutine run_stage

    end subroutine test_stage_plateau_exit

    ! A flat FSC crossing cannot terminate progress in the other crossing or the poses.
    ! Small overlap gains accumulate; falling and returning to the same overlap is not a gain.
    subroutine test_stage_exit_progress()
        class(parameters), allocatable :: params
        class(cmdline),    allocatable :: cline
        class(oris),       allocatable :: os
        real,              parameter   :: MI_RISE(10)  = [0.400, 0.411, 0.422, 0.433, 0.444, 0.455, 0.466, 0.477, 0.477, 0.477]
        real,              parameter   :: MI_SMALL(10) = [0.015, 0.019, 0.023, 0.027, 0.031, 0.035, 0.035, 0.035, 0.035, 0.035]
        real,              parameter   :: MI_STEPS(10) = [0.120, 0.126, 0.140, 0.146, 0.159, 0.165, 0.168, 0.171, 0.196, 0.197]
        real,              parameter   :: MI_NEW(10)   = [0.030, 0.028, 0.029, 0.028, 0.300, 0.300, 0.300, 0.300, 0.300, 0.300]
        type(convergence) :: conv_res, conv_pose, conv_tail, conv_plateau, conv_rebound, conv_budget
        type(convergence) :: conv_small, conv_steps, conv_new, conv_new_res, conv_zero
        logical           :: at(10)
        integer           :: it, saved_log, scratch_log
        allocate(params, cline, os)
        saved_log = logfhandle
        open(newunit=scratch_log, status='scratch')
        logfhandle = scratch_log
        params%nstates           = 1
        params%trs               = 5.
        params%refine            = 'prob'
        params%l_prob_align_mode = .true.
        params%prob_beta         = 0.3
        params%prob_beta_end     = 0.3
        params%topk              = 2
        params%startit           = 1
        params%maxits            = 25
        params%box               = 100
        params%smpd              = 1.
        params%lpexit            = 8.
        call cline%set('trs', 5.)
        call cline%set('overlap', 0.99)
        call cline%set('fracsrch', 99.)
        call run_stage(conv_res, [6., 5.9, 5.8, 5.7, 5.6, 5.5, 5.4, 5.3, 5.3, 5.3], spread(0.1, 1, 10))
        call assert_false(any(at(1:9)), 'FSC=0.143 progress survives a flat FSC=0.5 past the next stage limit')
        call assert_true(at(10), 'the resolution exit remains available after both crossings stop gaining')
        call run_stage(conv_pose, spread(6., 1, 10), MI_RISE)
        call assert_false(any(at(1:8)), 'accumulated small overlap gains protect the resolution exit')
        call assert_true(at(9), 'the resolution exit remains available after overlap settles')
        call run_stage(conv_new_res, spread(6., 1, 10), MI_NEW, nnew=4)
        call assert_true(.not. any(at(1:2)) .and. at(3), 'a mostly new sample leaves the resolution exit to the FSC')
        params%lpexit = 4.
        call run_stage(conv_plateau, spread(6., 1, 10), MI_RISE)
        call assert_false(any(at(1:9)), 'accumulated small overlap gains restart plateau patience')
        call assert_true(at(10), 'a settled overlap and FSC still end the plateau')
        call run_stage(conv_rebound, spread(6., 1, 10), [0.3, 0.1, 0.2, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3])
        call assert_true(at(4), 'an overlap rebound below the previous high is not progress')
        call run_stage(conv_small, spread(6., 1, 10), MI_SMALL)
        call assert_false(any(at(1:8)), 'a small overlap that keeps growing by a tenth is progress')
        call assert_true(at(9), 'a small overlap that settles ends the plateau')
        call run_stage(conv_steps, spread(6., 1, 10), MI_STEPS)
        call assert_false(any(at), 'a gain of a tenth does not raise the bar for a gain of 0.02')
        call run_stage(conv_new, spread(6., 1, 10), MI_NEW, nnew=4)
        call assert_false(any(at(1:7)), 'the plateau exit waits until most of the sample has been aligned before')
        call assert_true(at(8), 'the plateau exit counts from the first sample aligned before')
        call run_stage(conv_zero, spread(6., 1, 10), spread(0., 1, 10))
        call assert_true(at(4), 'an overlap that stays at zero is not progress')
        params%lpexit        = 0.
        params%prob_beta_end = 1.
        call run_stage(conv_tail, spread(6., 1, 10), MI_RISE)
        call assert_int(10, conv_tail%anneal_tail_start(), 'annealing waits for accumulated overlap progress to stop')
        params%maxits = 10
        call run_stage(conv_budget, spread(6., 1, 10), MI_RISE)
        call assert_int(6, conv_budget%anneal_tail_start(), 'the budget still reserves all five annealing iterations')
        call assert_true(at(10), 'the budget-forced tail completes on time')
        call del_file(STATS_FILE)
        call cline%kill
        deallocate(params, cline, os)
        logfhandle = saved_log
        close(scratch_log)

    contains

        subroutine run_stage( conv, r143, mi, nnew )
            type(convergence), intent(inout) :: conv
            real,              intent(in)    :: r143(10), mi(10)
            integer, optional, intent(in)    :: nnew ! the first iterations, whose particles are aligned for the first time
            call del_file(STATS_FILE)
            do it = 1, 10
                params%which_iter = it
                call conv%start_budget_tail(params)
                call posterior_field(os, 7., r143(it))
                call os%set_all2single('mi_proj', mi(it))
                if( present(nnew) )then
                    if( it <= nnew ) call os%set_all2single('updatecnt', 1.)
                endif
                at(it) = conv%check_conv3D(params, cline, os, 40.)
                call os%kill
            enddo
        end subroutine run_stage

    end subroutine test_stage_exit_progress

    ! 300 * 1.035 / 23 = 13.5 A: the weighted margin is the same shell as the measured FSC.
    subroutine test_stage_exit_shell_boundary()
        class(parameters), allocatable :: params
        class(cmdline),    allocatable :: cline
        class(oris),       allocatable :: os
        type(convergence) :: conv_equal, conv_finer
        logical           :: at_equal(3), at_finer(3)
        integer           :: it
        allocate(params, cline, os)
        params%nstates           = 1
        params%trs               = 5.
        params%refine            = 'prob'
        params%l_prob_align_mode = .true.
        params%prob_beta         = 0.3
        params%prob_beta_end     = 0.3
        params%topk              = 2
        params%startit           = 1
        params%maxits            = 25
        params%box               = 300
        params%smpd              = 1.035
        params%lpexit            = 14.
        call cline%set('trs', 5.)
        call cline%set('overlap', 0.99)
        call cline%set('fracsrch', 99.)
        call del_file(STATS_FILE)
        do it = 1, 3
            params%which_iter = it
            call posterior_field(os, 13.5 - 4. * spacing(13.5), 11.)
            at_equal(it) = conv_equal%check_conv3D(params, cline, os, 40.)
            call os%kill
        enddo
        call assert_false(any(at_equal), 'roundoff at the weighted shell margin does not cross the strict boundary')
        call del_file(STATS_FILE)
        do it = 1, 3
            params%which_iter = it
            call posterior_field(os, 310.5 / 24., 11.)
            at_finer(it) = conv_finer%check_conv3D(params, cline, os, 40.)
            call os%kill
        enddo
        call assert_true(at_finer(3), 'a genuinely finer shell still passes the resolution boundary')
        call del_file(STATS_FILE)
        call cline%kill
        deallocate(params, cline, os)
    end subroutine test_stage_exit_shell_boundary

    ! the probability tables' posterior draws: a stage ends once the orientation overlap passes the stage's limit
    ! (0.99 here; an intermediate solve3D stage's 0.95), at a small visited fraction too (a neighbourhood search
    ! visits few references); 0.98 does not end a 0.99 stage but ends a 0.95 one; below the limit the lpexit rule
    ! still ends the stage (a stalled 7.5 A past lpexit 8 at the stage's second iteration); the hill-climbing
    ! neighbourhood modes (shc, snhc) never end on the overlap; with an annealing tail the overlap starts the tail,
    ! which then ends the stage at its last iteration
    subroutine test_posterior_overlap_rule()
        class(parameters), allocatable :: params
        type(convergence) :: conv
        type(cmdline)     :: cline
        type(oris)        :: os
        logical           :: conv_at(PROB_BETA_TAIL+1)
        integer           :: it
        call del_file(STATS_FILE)
        call assert_true(frozen_converged('shc', 0., 1, 1), 'the regular rule did not converge on a frozen shc assignment')
        call assert_true(frozen_converged('prob', 0., 1, 1), 'a dense-table stage ignored overlap 1')
        call assert_false(frozen_converged('prob_neigh', 0., 3, 1, neigh_mode='shc'), &
            &'the hill-climbing neighbourhood mode (shc, solve3D stages 1-2) ended on the overlap')
        call assert_false(frozen_converged('prob_neigh', 0., 3, 1, neigh_mode='snhc'), &
            &'the hill-climbing neighbourhood mode (snhc) ended on the overlap')
        call assert_true(frozen_converged('prob_neigh', 0., 3, 1, neigh_mode='state', frac=2.), &
            &'a neighbourhood stage (state) ignored overlap 1 at a small visited fraction')
        call assert_false(frozen_converged('prob', 0., 2, 1, mi=0.98), 'a posterior stage ended below overlap 0.99')
        call assert_true(frozen_converged('prob', 0., 2, 1, mi=0.98, overlap=OVERLAP_3D_STAGE), &
            &'an intermediate posterior stage did not move on past overlap 0.95')
        call del_file(STATS_FILE)
        call assert_false(frozen_converged('prob', 8., 1, 1, mi=0.5), 'the resolution exit ended the stage at its first iteration')
        call assert_true(frozen_converged('prob', 8., 2, 1, mi=0.5),  'the resolution exit did not end the stage')
        call del_file(STATS_FILE)
        ! an annealing tail: overlap 1 at the first iteration starts it at the second; it ends PROB_BETA_TAIL later
        allocate(params)
        params%nstates           = 1
        params%trs               = 5.
        params%refine            = 'prob'
        params%l_prob_align_mode = .true.
        params%prob_beta         = 0.3
        params%prob_beta_end     = 1.
        params%startit           = 1
        params%maxits            = 25
        params%topk              = 1
        call cline%set('trs',      5.)
        call cline%set('overlap',  0.95)
        call cline%set('fracsrch', 99.)
        do it = 1, PROB_BETA_TAIL + 1
            params%which_iter = it
            call posterior_field(os, 7.5 - 0.1 * real(it), 6.5 - 0.1 * real(it)) ! still gaining: no stall
            call os%set_all2single('mi_proj', 1.)
            conv_at(it) = conv%check_conv3D(params, cline, os, 40.)
            call os%kill
            if( it == 1 ) call assert_int(2, conv%anneal_tail_start(), 'the overlap starts the tail at the next iteration')
        enddo
        call assert_true(.not. any(conv_at(1:PROB_BETA_TAIL)), 'the stage does not end before its tail completes')
        call assert_true(conv_at(PROB_BETA_TAIL+1), 'the tail started by the overlap ends the stage')
        call cline%kill
        deallocate(params)
        call del_file(STATS_FILE)
    end subroutine test_posterior_overlap_rule

    ! Complete pose overlap cannot truncate a standalone sigma ramp; a solve3D stage (bounds on the command line) and
    ! measured stages exit as any stage does.
    subroutine test_sigma2_annealing_convergence()
        class(parameters), allocatable :: params
        class(cmdline),    allocatable :: cline
        type(convergence) :: conv(3), conv_stage
        type(oris)        :: os
        integer           :: phase, it
        logical           :: done
        write(*,'(A)') 'test_sigma2_annealing_convergence'
        allocate(params, cline)
        params%nstates = 1
        params%trs = 5.
        params%refine = 'prob'
        params%l_prob_align_mode = .true.
        params%prob_beta = 0.3
        params%prob_beta_end = 0.3
        params%sigma2_anneal = 'yes'
        params%startit = 7
        params%minits = 1
        params%maxits = 3
        params%topk = 1
        call cline%set('trs',5.)
        call cline%set('overlap',0.95)
        call cline%set('fracsrch',99.)
        do phase=1,3
            call del_file(STATS_FILE)
            params%sigma2_weight_start = real(phase-2)
            params%sigma2_weight_end = min(1.,real(phase-1))
            do it=1,3
                params%which_iter = params%startit + it - 1
                params%sigma2_weight = params%sigma2_weight_start + real(it-1) * &
                    &(params%sigma2_weight_end-params%sigma2_weight_start) / 2.
                call posterior_field(os,7.5,6.5)
                call os%set_all2single('mi_proj',1.)
                done = conv(phase)%check_conv3D(params,cline,os,40.)
                call assert_true(done .eqv. (it == 3 .or. phase == 3), &
                    &'sigma ramp holds convergence until its endpoint; measured stages can stop early')
                call os%kill
            enddo
        enddo
        ! a solve3D stage: the controller's endpoint is on the command line, and the stage exits early mid-ramp
        call cline%set('sigma2_weight_end',0.)
        call del_file(STATS_FILE)
        params%sigma2_weight_start = -1.
        params%sigma2_weight_end   = 0.
        params%which_iter          = params%startit
        params%sigma2_weight       = -1.
        call posterior_field(os,7.5,6.5)
        call os%set_all2single('mi_proj',1.)
        done = conv_stage%check_conv3D(params,cline,os,40.)
        call assert_true(done,'a solve3D stage exits on convergence before its weight reaches the stage endpoint')
        call os%kill
        call cline%kill
        call del_file(STATS_FILE)
    end subroutine test_sigma2_annealing_convergence

    ! Two populated states and one empty slot: current joint observations alone determine the minimum overlap.
    subroutine test_posterior_multistate_overlap()
        integer,           parameter   :: NROWS    = 400
        character(len=10), parameter   :: MODES(2) = [character(len=10) :: 'prob', 'prob_neigh']
        character(len=64), parameter   :: CASES(10) = [character(len=64) :: &
            &'unstable sample, stable history', 'stable sample, unstable history', 'half the labels change', &
            &'stable states and an empty slot', 'populated state absent from sample', 'populated state never updated', &
            &'dropped state does not block', 'the least stable state controls', 'overlap exactly at the limit', &
            &'overlap just above the limit']
        class(parameters), allocatable :: params
        class(cmdline),    allocatable :: cline
        type(oris) :: os
        integer    :: imode, icase, i
        logical    :: expected
        allocate(params, cline)
        params%nstates = 3
        params%trs = 5.
        params%l_prob_align_mode = .true.
        params%prob_neigh_mode = 'state'
        params%l_update_frac = .true.
        params%update_frac = 0.01
        params%prob_beta = 0.3
        params%prob_beta_end = 0.3
        params%startit = 1
        params%which_iter = 2
        params%maxits = 25
        params%topk = 1
        call cline%set('trs', 5.)
        call cline%set('overlap', 0.95)
        call cline%set('fracsrch', 99.)
        do imode = 1, size(MODES)
            params%refine = MODES(imode)
            do icase = 1, size(CASES)
                call os%new(NROWS, is_ptcl=.true.)
                do i = 1, NROWS
                    call os%set_state(i, 1 + (i-1)/(NROWS/2))
                    call os%set(i, 'updatecnt', 1.)
                    call os%set(i, 'sampled', 1.)
                    call os%set(i, 'frac', 2.)
                    call os%set(i, 'mi_proj', 1.)
                    call os%set(i, 'mi_state', 1.)
                    call os%set(i, 'res05', 9.)
                    call os%set(i, 'res', 8.)
                    select case(icase)
                        case(1,2)
                            call os%set(i, 'mi_proj', real(2-icase))
                            if( mod(i-1, NROWS/2) < 2 )then
                                call os%set(i, 'sampled', 2.)
                                call os%set(i, 'updatecnt', 2.)
                                call os%set(i, 'mi_proj', real(icase-1))
                            endif
                        case(3)
                            call os%set(i, 'mi_state', real(mod(i,2)))
                        case(5,6,7)
                            if( i <= NROWS/2 )then
                                call os%set(i, 'sampled', 2.)
                                call os%set(i, 'updatecnt', 2.)
                            else if( icase == 6 )then
                                call os%set(i, 'updatecnt', 0.)
                            else if( icase == 7 )then
                                call os%set_state(i, 0)
                            endif
                        case(8)
                            if( i > NROWS/2 ) call os%set(i, 'mi_state', 0.)
                        case(9,10)
                            ! Ten of 200 unstable observations give 0.95; nine give 0.955 in each state.
                            if( mod(i-1, NROWS/2) < 19-icase ) call os%set(i, 'mi_state', 0.)
                    end select
                enddo
                expected = icase == 2 .or. icase == 4 .or. icase == 7 .or. icase == 10
                call check_multistate_overlap(params, cline, os, expected, 0, trim(MODES(imode))//': '//trim(CASES(icase)))
                if( icase == 1 .or. icase == 3 .or. icase == 4 )then
                    params%prob_beta_end = 1.
                    call check_multistate_overlap(params, cline, os, .false., merge(3, 0, icase == 4), &
                        &trim(MODES(imode))//' tail: '//trim(CASES(icase)))
                    params%prob_beta_end = params%prob_beta
                endif
                call os%kill
            enddo
        enddo
        call cline%kill
    end subroutine test_posterior_multistate_overlap

    subroutine check_multistate_overlap( params, cline, os, expected, tail_start, message )
        class(parameters), intent(inout) :: params
        class(cmdline),    intent(inout) :: cline
        class(oris),       intent(inout) :: os
        logical,           intent(in)    :: expected
        integer,           intent(in)    :: tail_start
        character(len=*),  intent(in)    :: message
        type(convergence) :: conv
        logical           :: converged
        call del_file(STATS_FILE)
        converged = conv%check_conv3D(params, cline, os, 40.)
        call assert_true(converged .eqv. expected, message)
        call assert_int(tail_start, conv%anneal_tail_start(), message//' (tail start)')
        call del_file(STATS_FILE)
    end subroutine check_multistate_overlap

    ! A full-budget stage cannot exit early or begin its tail early; a shorter minimum still allows overlap exits.
    subroutine test_posterior_minimum_iterations()
        class(parameters), allocatable :: params
        class(cmdline),    allocatable :: cline
        type(oris) :: os
        integer    :: route, it, tail_expected
        logical    :: converged
        allocate(params, cline)
        params%nstates = 1
        params%trs = 5.
        params%refine = 'prob'
        params%l_prob_align_mode = .true.
        params%prob_beta = 0.3
        params%startit = 7
        params%topk = 1
        call cline%set('trs', 5.)
        call cline%set('overlap', 0.95)
        call cline%set('fracsrch', 99.)
        do route = 1, 3
            block
                type(convergence) :: conv
                params%maxits = PROB_BETA_TAIL + 3
                params%minits = params%maxits
                params%prob_beta_end = params%prob_beta
                if( route > 1 ) params%prob_beta_end = 1.
                if( route == 3 )then
                    params%maxits = PROB_BETA_TAIL + 5
                    params%minits = 3
                endif
                call del_file(STATS_FILE)
                do it = 1, PROB_BETA_TAIL + 3
                    params%which_iter = params%startit + it - 1
                    call conv%start_budget_tail(params)
                    call posterior_field(os, 7.5, 6.5)
                    call os%set_all2single('mi_proj', 1.)
                    converged = conv%check_conv3D(params, cline, os, 40.)
                    call assert_true(converged .eqv. (it == PROB_BETA_TAIL + 3), 'the minimum and tail hold the exit until iteration eight')
                    ! the budget (route 2) starts the tail before the draws of its first of the last PROB_BETA_TAIL
                    ! iterations, the overlap (route 3) after the iteration that reaches minits: both at startit + 3
                    tail_expected = 0
                    if( route == 2 .and. it >= 4 ) tail_expected = params%startit + 3
                    if( route == 3 .and. it >= 3 ) tail_expected = params%startit + 3
                    call assert_int(tail_expected, conv%anneal_tail_start(), 'the tail starts at the budget boundary or the eligible overlap')
                    call os%kill
                enddo
            end block
        enddo
        call cline%kill
        call del_file(STATS_FILE)
    end subroutine test_posterior_minimum_iterations

    ! check_conv3D of a single-state pass of NPTCLS frozen particles (frac 100, mi_proj 1 or mi) at FSC=0.5
    ! 7.5 A, iteration which_iter of a stage from startit, with the refine mode, lpexit and, for prob_neigh, the
    ! neighbourhood mode as given, at the cline overlap 0.99 or overlap
    logical function frozen_converged( refine, lpexit, which_iter, startit, neigh_mode, mi, frac, overlap ) result( converged )
        character(len=*),           intent(in) :: refine
        real,                       intent(in) :: lpexit
        integer,                    intent(in) :: which_iter, startit
        character(len=*), optional, intent(in) :: neigh_mode
        real,             optional, intent(in) :: mi, frac, overlap
        class(parameters), allocatable :: params
        type(convergence) :: conv
        type(cmdline)     :: cline
        type(oris)        :: os
        integer           :: i
        call os%new(NPTCLS, is_ptcl=.true.)
        do i = 1, NPTCLS
            call os%set_state(i, 1)
            call os%set(i, 'updatecnt', 1.)
            call os%set(i, 'sampled',   1.)
            call os%set(i, 'frac',      100.)
            if( present(frac) ) call os%set(i, 'frac', frac)
            call os%set(i, 'mi_proj',   1.)
            if( present(mi) ) call os%set(i, 'mi_proj', mi)
            call os%set(i, 'corr',      0.5)
            call os%set(i, 'res05',     7.5)
        end do
        allocate(params)
        params%nstates    = 1
        params%trs        = 5.
        params%refine     = refine
        params%lpexit     = lpexit
        params%startit    = startit
        params%which_iter = which_iter
        if( present(neigh_mode) ) params%prob_neigh_mode = neigh_mode
        call cline%set('trs',      5.)
        call cline%set('overlap',  0.99)
        if( present(overlap) ) call cline%set('overlap', overlap)
        call cline%set('fracsrch', 99.)
        converged = conv%check_conv3D(params, cline, os, 40.)
        call cline%kill
        call os%kill
        deallocate(params)
    end function frozen_converged

    ! Six particles: corr 0.1 i, corr_cart 0.5 + 0.05 i, improved on the odd ones; the
    ! sampled mask holds particles 1, 2, 3 and 6.
    subroutine make_field( os, mask )
        type(oris), intent(inout) :: os
        logical,    intent(out)   :: mask(NPTCLS)
        integer :: i
        call os%new(NPTCLS, is_ptcl=.true.)
        do i = 1, NPTCLS
            call os%set_state(i, 1)
            call os%set(i, 'corr',               0.1*real(i))
            call os%set(i, 'corr_cart',          0.5 + 0.05*real(i))
            call os%set(i, 'pose_cont_improved', real(mod(i,2)))
        end do
        mask = [.true., .true., .true., .false., .false., .true.]
    end subroutine make_field

    subroutine test_cartesian_pass_scores()
        type(convergence) :: conv
        type(oris)        :: os
        logical           :: mask(NPTCLS), cart_stats
        call make_field(os, mask)
        call conv%calc_pass_scores(os, mask, .true., cart_stats)
        call assert_true(cart_stats, 'a Cartesian pass reports pose statistics')
        ! (0.55 + 0.60 + 0.65 + 0.80) / 4
        call assert_real(0.65, conv%get('corr'), TOL, 'the Cartesian score is the mean corr_cart over the sampled')
        call assert_real(4., conv%get('pose_cont_attempts'), TOL, 'the attempts are the sampled particles')
        ! particles 1 and 3 of the four improved
        call assert_real(50., conv%get('pose_cont_improved_pct'), TOL, 'the improved percentage counts the flag')
        call os%kill
    end subroutine test_cartesian_pass_scores

    subroutine test_polar_pass_scores()
        type(convergence) :: conv
        type(oris)        :: os
        logical           :: mask(NPTCLS), cart_stats
        call make_field(os, mask)
        call conv%calc_pass_scores(os, mask, .true., cart_stats)
        call conv%calc_pass_scores(os, mask, .false., cart_stats)
        call assert_false(cart_stats, 'a polar pass reports no pose statistics')
        ! (0.1 + 0.2 + 0.3 + 0.6) / 4
        call assert_real(0.3, conv%get('corr'), TOL, 'the polar score is the mean corr')
        call assert_real(0., conv%get('pose_cont_attempts'), TOL, 'a polar pass clears the attempts')
        call assert_real(0., conv%get('pose_cont_improved_pct'), TOL, 'a polar pass clears the improved percentage')
        call os%kill
    end subroutine test_polar_pass_scores

    ! with no transaction status recorded a Cartesian pass does not converge, and it still reports
    ! its pose update statistics; the same field under a discrete mode, with or without the continuous pass,
    ! converges by the discrete rule
    subroutine test_cartesian_pass_statistics()
        type(convergence) :: conv
        type(parameters)  :: params
        type(cmdline)     :: cline
        type(oris)        :: os
        integer           :: i, ilim
        real              :: limits(2,3)
        logical           :: converged
        ! (overlap, fracsrch): the defaults, permissive and impossible-to-miss limits
        limits = reshape([0.99, 99., 0.5, 50., 0., 0.], [2,3])
        call os%new(NPTCLS, is_ptcl=.true.)
        do i = 1, NPTCLS
            call os%set_state(i, 1)
            call os%set(i, 'updatecnt',          1.)
            call os%set(i, 'sampled',            1.)
            call os%set(i, 'frac',               100.)
            call os%set(i, 'mi_proj',            1.)
            call os%set(i, 'dist',               0.1*real(i))
            call os%set(i, 'shincarg',           0.01*real(i))
            call os%set(i, 'corr',               0.5)
            call os%set(i, 'corr_cart',          0.4)
            call os%set(i, 'pose_cont_improved', real(mod(i,2)))
        end do
        params%nstates  = 1
        params%trs      = 5.
        call cline%set('trs', 5.)
        do ilim = 1, size(limits,2)
            call cline%set('overlap',  limits(1,ilim))
            call cline%set('fracsrch', limits(2,ilim))
            params%refine        = 'cont'
            params%l_cart_refine = .true.
            converged = conv%check_conv3D(params, cline, os, 40.)
            call assert_false(converged, 'a Cartesian pass without a recorded status declared convergence')
            ! the pose update statistics are computed all the same: (0.1+...+0.6)/6, (0.01+...+0.06)/6
            call assert_real(0.35, conv%get('dist'), TOL, 'the Cartesian pass mean orientation pose update')
            call assert_real(50., conv%get('pose_cont_improved_pct'), TOL, 'the Cartesian pass improved fraction')
            call assert_real(real(NPTCLS), conv%get('pose_cont_attempts'), TOL, 'the Cartesian pass attempts')
            ! the same field under a discrete mode: the discrete rule is unchanged
            params%refine        = 'neigh'
            params%l_cart_refine = .false.
            converged = conv%check_conv3D(params, cline, os, 40.)
            call assert_true(converged, 'the discrete rule changed')
            ! the same discrete pass followed by the continuous pass
            params%pose_cont = 'yes'
            converged = conv%check_conv3D(params, cline, os, 40.)
            call assert_true(converged, 'the continuous pass changed the discrete rule')
            call assert_real(0.35, conv%get('dist'), TOL, 'the discrete pose update with the continuous pass')
            call assert_real(real(NPTCLS), conv%get('pose_cont_attempts'), TOL, 'the continuous pass attempts')
            call assert_real(50., conv%get('pose_cont_improved_pct'), TOL, 'the continuous pass improved fraction')
            params%pose_cont = 'no'
        end do
        call del_file(STATS_FILE)
        call cline%kill
        call os%kill
    end subroutine test_cartesian_pass_statistics

    ! three states of two particles, all updated: a mean scan of 96% with a joint overlap of 0.5 ends
    ! solve3D's multi-state stage 2 (scan_exit=yes, fracsrch=95) and not stage 1 (no key, fracsrch=99),
    ! nor the rule without the key at fracsrch=95; 94% does not end stage 2; with every state's
    ! overlap above 0.96 the present rule still converges without the key
    subroutine test_multistate_scan_exit()
        type(oris) :: os
        call make_multistate_field(os, frac=96., mi_proj=0.5)
        call assert_true(multistate_converged(os, 95., .true.),   'stage 2 did not end at a 96% scan with a low overlap')
        call assert_false(multistate_converged(os, 99., .false.), 'stage 1 ended at a 96% scan with a low overlap')
        call assert_false(multistate_converged(os, 95., .false.), 'the rule without scan_exit ended on the scan alone')
        call make_multistate_field(os, frac=94., mi_proj=0.5)
        call assert_false(multistate_converged(os, 95., .true.),  'stage 2 ended at a 94% scan')
        call make_multistate_field(os, frac=96., mi_proj=0.98)
        call assert_true(multistate_converged(os, 95., .false.),  'the overlap-and-scan rule no longer converges')
        call assert_true(multistate_converged(os, 95., .true.),   'scan_exit blocked the overlap-and-scan rule')
        call del_file(STATS_FILE)
        call os%kill
    end subroutine test_multistate_scan_exit

    ! NPTCLS particles, two per state 1-3, all sampled and updated in generation 1, each scanning
    ! frac % of the search space with orientation overlap mi_proj
    subroutine make_multistate_field( os, frac, mi_proj )
        type(oris), intent(inout) :: os
        real,       intent(in)    :: frac, mi_proj
        integer :: i
        call os%kill
        call os%new(NPTCLS, is_ptcl=.true.)
        do i = 1, NPTCLS
            call os%set_state(i, (i + 1)/2)
            call os%set(i, 'updatecnt', 1.)
            call os%set(i, 'sampled',   1.)
            call os%set(i, 'frac',      frac)
            call os%set(i, 'mi_proj',   mi_proj)
            call os%set(i, 'mi_state',  1.)
            call os%set(i, 'corr',      0.5)
        end do
    end subroutine make_multistate_field

    ! check_conv3D of a three-state shc pass on os with the stage's fracsrch, with or without scan_exit
    logical function multistate_converged( os, fracsrch, l_scan_exit ) result( converged )
        type(oris), intent(inout) :: os
        real,       intent(in)    :: fracsrch
        logical,    intent(in)    :: l_scan_exit
        class(parameters), allocatable :: params
        type(convergence) :: conv
        type(cmdline)     :: cline
        allocate(params)
        params%nstates     = 3
        params%trs         = 5.
        params%refine      = 'shc'
        params%l_scan_exit = l_scan_exit
        params%startit     = 1
        params%which_iter  = 1
        call cline%set('trs',      5.)
        call cline%set('overlap',  0.99)
        call cline%set('fracsrch', fracsrch)
        converged = conv%check_conv3D(params, cline, os, 40.)
        call cline%kill
        deallocate(params)
    end function multistate_converged

    ! lpexit=8 A over consecutive iterations of a stage from iteration 1: 9 A holds it, 7.5 A still
    ! gaining holds it, a repeated 7.5 A ends it and so does a loss to 7.6 A; the first iteration of
    ! a stage from 5 does not compare with the last of the previous stage, an earlier stage's stats
    ! are not this stage's and without lpexit a stalled 7.5 A holds; with three states the best
    ! (7.5 A, not the particle average of 8.83 A) is compared with the previous best
    subroutine test_lpexit_gain_guard()
        call del_file(STATS_FILE)
        call assert_false(lpexit_converged([9.0], 1, 1, 8.), 'the stage ended short of lpexit')
        call assert_false(lpexit_converged([7.5], 2, 1, 8.), 'the stage ended while still gaining')
        call assert_true(lpexit_converged([7.5],  3, 1, 8.), 'a stalled resolution past lpexit did not end the stage')
        call assert_true(lpexit_converged([7.6],  4, 1, 8.), 'a lost resolution past lpexit did not end the stage')
        call assert_false(lpexit_converged([7.6], 5, 5, 8.), 'the first iteration compared with the previous stage')
        call assert_false(lpexit_converged([7.6], 9, 8, 8.), 'an earlier stage''s stats were compared')
        call assert_false(lpexit_converged([7.6], 10, 8, 0.), 'the exit fired without lpexit')
        call del_file(STATS_FILE)
        call assert_false(lpexit_converged([7.5, 9.0, 10.], 1, 1, 8.), 'the first three-state iteration ended the stage')
        call assert_true(lpexit_converged([7.5, 9.0, 10.],  2, 1, 8.), 'the best state was not compared with the previous best')
        call del_file(STATS_FILE)
    end subroutine test_lpexit_gain_guard

    ! check_conv3D of a shc pass at iteration which_iter of a stage from startit, NPTCLS particles
    ! split evenly over size(res05) states at FSC=0.5 resolutions res05; a 50% scan with overlap 0.5
    ! holds the regular rule, so only the lpexit rule can converge
    logical function lpexit_converged( res05, which_iter, startit, lpexit ) result( converged )
        real,    intent(in) :: res05(:), lpexit
        integer, intent(in) :: which_iter, startit
        class(parameters), allocatable :: params
        type(convergence) :: conv
        type(cmdline)     :: cline
        type(oris)        :: os
        integer           :: i, istate
        call os%new(NPTCLS, is_ptcl=.true.)
        do i = 1, NPTCLS
            istate = (i - 1)*size(res05)/NPTCLS + 1
            call os%set_state(i, istate)
            call os%set(i, 'updatecnt', 1.)
            call os%set(i, 'sampled',   1.)
            call os%set(i, 'frac',      50.)
            call os%set(i, 'mi_proj',   0.5)
            call os%set(i, 'corr',      0.5)
            call os%set(i, 'res05',     res05(istate))
        end do
        allocate(params)
        params%nstates    = size(res05)
        params%trs        = 5.
        params%refine     = 'shc'
        params%lpexit     = lpexit
        params%startit    = startit
        params%which_iter = which_iter
        call cline%set('trs',      5.)
        call cline%set('overlap',  0.99)
        call cline%set('fracsrch', 99.)
        converged = conv%check_conv3D(params, cline, os, 40.)
        call cline%kill
        call os%kill
        deallocate(params)
    end function lpexit_converged

    ! the bounds are inclusive; only an accepted or a finite no-improvement outcome is stable
    subroutine test_cont_particle_stable()
        integer :: rejected(6), i
        call assert_true(cont_particle_stable(CARTFT_ACCEPTED, 0.5, 1.0, CONT_CONV_ROT_DEG, CONT_CONV_SHIFT_A), &
            &'the bounds are inclusive')
        call assert_false(cont_particle_stable(CARTFT_ACCEPTED, 0.51, 0., CONT_CONV_ROT_DEG, CONT_CONV_SHIFT_A), &
            &'a rotation above 0.5 deg is stable')
        call assert_false(cont_particle_stable(CARTFT_ACCEPTED, 0., 1.01, CONT_CONV_ROT_DEG, CONT_CONV_SHIFT_A), &
            &'a shift above 1 A is stable')
        call assert_true(cont_particle_stable(CARTFT_NO_IMPROVEMENT, 0., 0., CONT_CONV_ROT_DEG, CONT_CONV_SHIFT_A), &
            &'a finite no-improvement is not stable')
        call assert_false(cont_particle_stable(CARTFT_ACCEPTED, 0.06, 0., 0.05, 0.1), 'a rotation above a 0.05 deg bound is stable')
        call assert_false(cont_particle_stable(CARTFT_ACCEPTED, 0., 0.11, 0.05, 0.1), 'a shift above a 0.1 A bound is stable')
        rejected = [CARTFT_NOT_ATTEMPTED, CARTFT_INVALID_PREPARATION, CARTFT_NO_RELIABLE_UPDATE, &
            &CARTFT_BOUND_REJECTED, CARTFT_INVALID_NUMERICS, CARTFT_ITERATION_LIMIT]
        do i = 1, size(rejected)
            call assert_false(cont_particle_stable(rejected(i), 0., 0., CONT_CONV_ROT_DEG, CONT_CONV_SHIFT_A), &
                &'a rejected transaction at zero pose update is stable')
        enddo
    end subroutine test_cont_particle_stable

    ! every particle sampled: nine of ten stable converges, eight does not, a finite no-improvement
    ! converges, an all-rejected pass at zero pose update does not, the shift bound is in A, one state
    ! below 90% vetoes, and minits holds
    subroutine test_cont_rule_full_sample()
        type(convergence) :: conv
        type(oris)        :: os
        call make_cont_field(os)
        call assert_true(cont_converged(conv, os, 1., 1, .false.), 'an all-stable pass did not converge')
        call assert_real(100., conv%get('cont_stable_pct'), TOL, 'the stable percentage of an all-stable pass')
        call os%set(1, 'dist', 0.4)
        call assert_true(cont_converged(conv, os, 1., 1, .false.), 'nine of ten stable did not converge')
        call os%set(2, 'dist', 0.4)
        call assert_false(cont_converged(conv, os, 1., 1, .false.), 'eight of ten stable converged')
        call assert_real(80., conv%get('cont_stable_pct'), TOL, 'the stable percentage of eight of ten')
        ! a finite no-improvement keeps the seed: zero pose update, stable
        call make_cont_field(os, CARTFT_NO_IMPROVEMENT, 0., 0.)
        call assert_true(cont_converged(conv, os, 1., 1, .false.), 'a no-improvement pass did not converge')
        ! every transaction left its bound: zero pose update, the failure signature, not stable
        call make_cont_field(os, CARTFT_BOUND_REJECTED, 0., 0.)
        call assert_false(cont_converged(conv, os, 1., 1, .false.), 'an all-rejected pass converged')
        call assert_real(0., conv%get('cont_stable_pct'), TOL, 'the stable percentage of an all-rejected pass')
        ! 3 px of shift: 3 A at smpd 1, 0.9 A at smpd 0.3
        call make_cont_field(os, CARTFT_ACCEPTED, 0., 3.)
        call assert_false(cont_converged(conv, os, 1.,  1, .false.), 'a 3 A shift converged')
        call assert_true(cont_converged(conv, os, 0.3, 1, .false.), 'a 0.9 A shift did not converge')
        ! states: 1-5 all stable, 6-10 three of five (80% overall)
        call make_cont_field(os)
        call os%set_state(6, 2)
        call os%set_state(7, 2)
        call os%set_state(8, 2)
        call os%set_state(9, 2)
        call os%set_state(10, 2)
        call os%set(9,  'dist', 0.6)
        call os%set(10, 'dist', 0.6)
        call assert_false(cont_converged(conv, os, 1., 2, .false.), 'a state with 60% stable did not veto')
        call assert_real(60., conv%get('cont_stable_pct'), TOL, 'the stable percentage is the least stable state')
        ! minits: a converging pass in iteration 1 of 3
        call make_cont_field(os)
        call assert_false(cont_converged(conv, os, 1., 1, .false., minits=3), 'minits was not honoured')
        call os%kill
    end subroutine test_cont_rule_full_sample

    ! half samples: a passing first half covers 50% (no convergence), the passing second half
    ! completes the streak (convergence); a failing iteration resets the streak, after which one
    ! passing half covers 50% again
    subroutine test_cont_rule_streak()
        type(convergence) :: conv, conv_fresh
        type(oris)        :: os
        call make_cont_field(os)
        call clear_samples(os)
        call sample_half(os, 1, 1)
        call assert_false(cont_converged(conv, os, 1., 1, .true.), 'half the particles completed the streak')
        call assert_real(50., conv%get('cont_coverage_pct'), TOL, 'the coverage of the first half')
        call sample_half(os, 2, 2)
        call assert_true(cont_converged(conv, os, 1., 1, .true.), 'two passing halves did not converge')
        call assert_real(100., conv%get('cont_coverage_pct'), TOL, 'the coverage of two halves')
        ! a fresh history: first half passes, second half fails, first half passes again
        call make_cont_field(os)
        call clear_samples(os)
        call sample_half(os, 1, 1)
        call assert_false(cont_converged(conv_fresh, os, 1., 1, .true.), 'the first half converged alone')
        call sample_half(os, 2, 2)
        call os%set(6, 'dist', 0.6)
        call os%set(7, 'dist', 0.6)
        call assert_false(cont_converged(conv_fresh, os, 1., 1, .true.), 'a failing half converged')
        call assert_real(0., conv_fresh%get('cont_coverage_pct'), TOL, 'a failing iteration did not reset the streak')
        call sample_half(os, 1, 3)
        call assert_false(cont_converged(conv_fresh, os, 1., 1, .true.), 'the streak survived a failing iteration')
        call assert_real(50., conv_fresh%get('cont_coverage_pct'), TOL, 'the coverage after the reset')
        call os%kill
    end subroutine test_cont_rule_streak

    ! the parameters cont_conv_rot, cont_conv_shift and cont_conv_frac replace the defaults: a 0.4 deg
    ! move fails a 0.3 deg bound, a 0.5 A shift fails 0.4 A, eight of ten stable pass a 0.8 fraction,
    ! and the tight tomography bounds (0.05 deg, 0.1 A) accept only small pose update; fresh histories
    subroutine test_cont_rule_tunable()
        class(parameters), allocatable :: defaults
        type(oris) :: os
        allocate(defaults)
        call assert_true(defaults%cont_conv_rot == CONT_CONV_ROT_DEG .and. defaults%cont_conv_shift == CONT_CONV_SHIFT_A &
            &.and. defaults%cont_conv_frac == CONT_CONV_FRAC, 'the parameter defaults are not the simple_defs_conv constants')
        deallocate(defaults)
        call make_cont_field(os)
        call assert_true(fresh_cont_converged(os),                 'the default bounds did not converge')
        call assert_false(fresh_cont_converged(os, rot_lim=0.3),   'a 0.4 deg move passed a 0.3 deg bound')
        call assert_false(fresh_cont_converged(os, shift_lim=0.4), 'a 0.5 A shift passed a 0.4 A bound')
        call assert_true(fresh_cont_converged(os, shift_lim=0.6),  'a 0.5 A shift failed a 0.6 A bound')
        call os%set(1, 'dist', 0.4)
        call os%set(2, 'dist', 0.4)
        call assert_false(fresh_cont_converged(os),                'eight of ten stable passed the default fraction')
        call assert_true(fresh_cont_converged(os, frac_lim=0.8),   'eight of ten stable failed a 0.8 fraction')
        call make_cont_field(os, CARTFT_ACCEPTED, 0.04, 0.05)
        call assert_true(fresh_cont_converged(os, rot_lim=0.05, shift_lim=0.1), 'small pose update failed the tight bounds')
        call make_cont_field(os)
        call assert_false(fresh_cont_converged(os, rot_lim=0.05, shift_lim=0.1), 'a 0.4 deg move passed the tight bounds')
        call os%kill
    end subroutine test_cont_rule_tunable

    ! check_conv3D of a refine=cont pass at smpd 1 with a fresh history and optional bounds
    logical function fresh_cont_converged( os, rot_lim, shift_lim, frac_lim ) result( converged )
        type(oris),     intent(inout) :: os
        real, optional, intent(in)    :: rot_lim, shift_lim, frac_lim
        type(convergence) :: conv
        converged = cont_converged(conv, os, 1., 1, .false., rot_lim=rot_lim, shift_lim=shift_lim, frac_lim=frac_lim)
    end function fresh_cont_converged

    ! NCONT particles of state 1, all sampled in generation 1, every transaction ending with status
    ! (default accepted), rotation rot/2 + rot/2 deg (default 0.2 + 0.2) and shift sh px (default 0.5)
    subroutine make_cont_field( os, status, rot, sh )
        type(oris),        intent(inout) :: os
        integer, optional, intent(in)    :: status
        real,    optional, intent(in)    :: rot, sh
        integer :: i, istatus
        real    :: rot_here, sh_here
        istatus  = CARTFT_ACCEPTED
        rot_here = 0.4
        sh_here  = 0.5
        if( present(status) ) istatus  = status
        if( present(rot)    ) rot_here = rot
        if( present(sh)     ) sh_here  = sh
        call os%kill
        call os%new(NCONT, is_ptcl=.true.)
        do i = 1, NCONT
            call os%set_state(i, 1)
            call os%set(i, 'updatecnt',          1.)
            call os%set(i, 'sampled',            1.)
            call os%set(i, 'frac',               100.)
            call os%set(i, 'corr_cart',          0.4)
            call os%set(i, 'pose_cont_status',   real(istatus))
            call os%set(i, 'pose_cont_improved', merge(1., 0., istatus == CARTFT_ACCEPTED))
            call os%set(i, 'dist',               0.5*rot_here)
            call os%set(i, 'dist_inpl',          0.5*rot_here)
            call os%set(i, 'shincarg',           sh_here)
        end do
    end subroutine make_cont_field

    ! no particle sampled or updated yet
    subroutine clear_samples( os )
        type(oris), intent(inout) :: os
        integer :: i
        do i = 1, NCONT
            call os%set(i, 'sampled',   0.)
            call os%set(i, 'updatecnt', 0.)
        end do
    end subroutine clear_samples

    ! half ihalf (1: particles 1-5, 2: 6-10) sampled in generation gen
    subroutine sample_half( os, ihalf, gen )
        type(oris), intent(inout) :: os
        integer,    intent(in)    :: ihalf, gen
        integer :: i
        do i = (ihalf - 1)*NCONT/2 + 1, ihalf*NCONT/2
            call os%set(i, 'sampled',   real(gen))
            call os%set(i, 'updatecnt', real(gen))
        end do
    end subroutine sample_half

    ! check_conv3D of a refine=cont pass on os, with the history conv carries
    logical function cont_converged( conv, os, smpd, nstates, l_frac, minits, rot_lim, shift_lim, frac_lim ) result( converged )
        type(convergence), intent(inout) :: conv
        type(oris),        intent(inout) :: os
        real,              intent(in)    :: smpd
        integer,           intent(in)    :: nstates
        logical,           intent(in)    :: l_frac
        integer, optional, intent(in)    :: minits
        real,    optional, intent(in)    :: rot_lim, shift_lim, frac_lim
        class(parameters), allocatable :: params
        type(cmdline) :: cline
        allocate(params)
        params%nstates       = nstates
        params%smpd          = smpd
        params%trs           = 5.
        params%refine        = 'cont'
        params%l_cart_refine = .true.
        params%l_update_frac = l_frac
        params%startit       = 1
        params%which_iter    = 1
        if( present(minits)    ) params%minits          = minits
        if( present(rot_lim)   ) params%cont_conv_rot   = rot_lim
        if( present(shift_lim) ) params%cont_conv_shift = shift_lim
        if( present(frac_lim)  ) params%cont_conv_frac  = frac_lim
        call cline%set('trs', 5.)
        converged = conv%check_conv3D(params, cline, os, 40.)
        call cline%kill
        deallocate(params)
    end function cont_converged

end submodule simple_convergence_tester
