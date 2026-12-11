!@descr: unit tests for the 3D probability tables: the seed shift of an assigned candidate, the in-plane samplers, the posterior draw of the dense and of the neighbourhood table on the pipeline's batch, the weighted insertion (the top extras, the cone, the table), geom's cone prefilter, the n_eff and state readouts, the centring state at a run's first iteration, the students' teacher's in-plane marginal against a brute-force sum and the rows file
! The seed table holds the particle-frame seed every candidate of a particle was scored with; an assigned, unrefined
! candidate records it as it is, whatever its in-plane angle. A refined candidate keeps the shift of its search.
! The pipeline's batch assignment draws every particle's reference, state and direction together, from its tempered
! posterior over the whole row on synthetic dense batches of one and of several states, with ties, a flat and an
! invalid particle; exact ties are drawn uniformly. A row without a valid distance commits nothing.
module simple_eul_prob_tab_tester
use simple_core_module_api
use simple_builder,                only: builder
use simple_parameters,             only: parameters
use simple_eul_prob_tab,           only: eul_prob_tab, eul_prob_fill_base
use simple_eul_prob_fill_blocks,   only: eul_prob_fill_blocks
use simple_eul_prob_tab_neigh,     only: eul_prob_tab_neigh
use simple_eul_prob_tab_utils,     only: record_seed_shift, cone_view_dist, cone_cell_radii, cone_reachable_cells, &
    &sample_bounded_dists, sample_power_dists, prob_candidate, prob_dense_entry, prob_refined_entry, &
    &posterior_temperature, posterior_row_stats, draw_posterior_row, top_posterior_extras, prob_beta_at, prob_neff_readout, &
    &prob_insert_table, prob_insert_poses, prob_insert_pose, prob_insert_cone, merge_view_basins, draw_view_basins, &
    &PROB_NEFF_MIN_ROWS, map_prior_weight, insert_pose_loss, update_joint_inpl_screen_best, start_shift_state, &
    &prob_readout, write_prob_readout, read_prob_readout, add_prob_readout, inpl_quadrature, inpl_view_weights, &
    &PROB_READOUT_3D_DENSE, PROB_READOUT_2D_DENSE, report_prob_readout, prob_row_marginal, prob_row_record, prob_row_file, &
    &marginal_dist, nearest_cone_views
use simple_eul_prob_marginal,      only: eul_prob_marginal, inpl_insert_temp
use simple_polarft_calc,           only: polarft_calc
use simple_cmdline,                only: cmdline
use simple_rnd,                    only: seed_rnd_fixed, ran3, rnd_key, rnd_keyed, rnd_draw_key, RND_FAM_ASSIGN, gasdev, &
    &rnd_scope_key, RND_PROG_REFINE3D, RND_PASS_ALIGN
use, intrinsic :: iso_fortran_env, only: int64
use simple_sym,                    only: sym
use simple_ori_utils,              only: euler_mirror
use simple_oris,                   only: oris
use simple_type_defs,              only: ptcl_ref
use simple_test_utils
!$ use omp_lib, only: omp_get_max_threads, omp_get_num_procs, omp_set_num_threads, omp_get_thread_num, omp_get_num_threads
implicit none
private
public :: run_all_eul_prob_tab_tests

! eight in-plane rotations
integer,  parameter           :: NROTS      = 8
real,     parameter           :: SEED(2)    = [1.5, -0.5]
! the synthetic dense tables of the assignment tests
integer,  parameter           :: NPTCLS_TAB = 150
integer,  parameter           :: SEED_TAB   = 20261016 !< the distances and the particles' angular distances
integer,  parameter           :: SEED_DRAW  = 20261017 !< the assignment's draws
! the marginal's calculator: random references and particles
integer,  parameter           :: MG_BOX = 48, MG_PFTSZ = 16, MG_NREFS = 6, MG_NPTCLS = 3, MG_KIN = 3, MG_KFROMTO(2) = [2, 10]
real(sp), allocatable, target :: mg_sigma2(:,:)        !< the calculator keeps a reference to its sigma2: module lifetime

!> a fill that only records what the table asked of it
type, extends(eul_prob_fill_base) :: recording_fill
    integer :: calls = 0, range(2) = 0
  contains
    procedure :: run        => recording_run
    procedure :: route_name => recording_name
    procedure :: kill       => recording_kill
end type recording_fill

contains

    subroutine run_all_eul_prob_tab_tests()
        write(*,'(A)') '**** running all 3D probability table tests ****'
        call test_record_seed_shift()
        call test_joint_inpl_screen_width_shortlist()
        write(*,'(A)') 'test_bounded_and_power_samplers'
        call test_bounded_and_power_samplers()
        write(*,'(A)') 'test_posterior_row_stats'
        call test_posterior_row_stats()
        write(*,'(A)') 'test_draw_posterior_row'
        call test_draw_posterior_row()
        write(*,'(A)') 'test_draw_single_precision'
        call test_draw_single_precision()
        call test_posterior_decision_margins()
        write(*,'(A)') 'test_top_posterior_extras'
        call test_top_posterior_extras()
        write(*,'(A)') 'test_insert_pose_loss'
        call test_insert_pose_loss()
        write(*,'(A)') 'test_start_shift_state'
        call test_start_shift_state()
        write(*,'(A)') 'test_insert_cone'
        call test_insert_cone()
        call test_merge_view_basins()
        call test_view_draw_law()
        write(*,'(A)') 'test_insert_table'
        call test_insert_table()
        write(*,'(A)') 'test_insert_extras_multistate'
        call test_insert_extras_multistate()
        write(*,'(A)') 'test_ref_assign_posterior'
        call test_ref_assign_posterior()
        call test_invalid_row_commits_nothing()
        write(*,'(A)') 'test_joint_state_draw'
        call test_joint_state_draw()
        write(*,'(A)') 'test_fill_object'
        call test_fill_object()
        write(*,'(A)') 'test_prob_beta_at'
        call test_prob_beta_at()
        write(*,'(A)') 'test_ref_assign_neigh_posterior'
        call test_ref_assign_neigh_posterior()
        write(*,'(A)') 'test_neigh_pooled_extras'
        call test_neigh_pooled_extras('state')
        call test_neigh_pooled_extras('geom')
        write(*,'(A)') 'test_geom_cone_prefilter'
        call test_geom_cone_prefilter('c1')
        call test_geom_cone_prefilter('d2')
        call test_nearest_cone_views('c1')
        call test_nearest_cone_views('d2')
        write(*,'(A)') 'test_inpl_view_weights'
        call test_inpl_view_weights()
        write(*,'(A)') 'test_inpl_readout_round_trip'
        call test_inpl_readout_round_trip()
        call test_insert_report()
        write(*,'(A)') 'test_neff_readout'
        call test_neff_readout()
        call test_neff_report()
        write(*,'(A)') 'test_inpl_marginal'
        call test_inpl_marginal()
        write(*,'(A)') 'test_row_file_marginal'
        call test_row_file_marginal()
        call fix_test_seed()
    end subroutine run_all_eul_prob_tab_tests

    !> The students' teacher's in-plane marginal (simple_eul_prob_marginal) on a calculator of random references and
    !! particles: an entry drawn through its route is gen_posterior_val's (and the bank kernel's), bit for bit, so the
    !! fill's entries do not change; its row's log partition sum and minimum are the in-plane insertion's quadrature's
    !! (inpl_quadrature at the insertion's physical temperature) bit for bit, and the brute-force sum's over every
    !! rotation to the single precision of the quadrature's terms; an entry rescored at another shift takes that
    !! shift's row; a row's heaviest references are those of largest lnz - T dmin - pen with the insertion's in-plane
    !! posteriors at their shifts; marginal_dist's tempered weights are the view weights; the audit finds no difference
    !! against the insertion's route at the entry's shift and finds the one at another shift; the entries at a team of
    !! four are those at one thread, bit for bit
    subroutine test_inpl_marginal()
        real,                parameter           :: TEMP   = 0.8, S1(2) = [0.7, -0.4], S2(2) = [1.5, 0.9]
        real(dp),            parameter           :: TOL_SP = 1.d-6 !< the quadrature's terms are single precision
        class(parameters),   allocatable, target :: p
        class(polarft_calc), allocatable         :: calc
        complex(sp),         allocatable         :: bank(:,:)
        real,                allocatable         :: row(:), post(:), lm(:), dist1(:,:), distn(:,:), drow(:), dmin_ins(:), wq(:)
        real(dp),            allocatable         :: lnz1(:,:), lnzn(:,:), pens(:), lnz_ins(:)
        integer,             allocatable         :: irot1(:,:), irotn(:,:), iref_of(:), iq(:)
        type(eul_prob_marginal) :: marg
        type(prob_row_marginal) :: mrow
        type(rnd_key)           :: scope
        real(dp)                :: lnz_bf, lnz_q, dev(7), vdev(2)
        real                    :: dist, dist_ref, dmin_bf, dmin_q, ratio_d, ratio_m, tphys, neff
        integer                 :: iref, irot, irot_ref, nbad_draw, nbad_sum, nbad_bank, nbad_q, k, ir, nrots, nthr_prev, nteam
        integer                 :: order(MG_NREFS), nthr_glob_prev, nent
        nthr_glob_prev = nthr_glob
        allocate(p, calc)
        call make_marginal_fixture(p, calc)
        nrots = calc%get_nrots()
        scope = rnd_scope_key(20261115_int64, RND_PROG_REFINE3D, RND_PASS_ALIGN, 2)
        call calc%set_rnd_scope(scope)
        allocate(row(nrots), post(nrots), lm(MG_NREFS), iref_of(MG_NREFS), pens(MG_NREFS), drow(MG_NREFS))
        allocate(lnz_ins(MG_NREFS), dmin_ins(MG_NREFS), wq(INPL_POSTERIOR_BUDGET), iq(INPL_POSTERIOR_BUDGET))
        allocate(bank(2*(MG_KFROMTO(2)-MG_KFROMTO(1)+1), MG_PFTSZ+1))
        do iref = 1,MG_NREFS
            iref_of(iref) = iref
        enddo
        ! the insertion's temperature: the physical one, not the draw's
        tphys = inpl_insert_temp(calc, 1)
        call assert_true(tphys > 0. .and. tphys < 0.5 * huge(1.) .and. abs(tphys - TEMP) > 1.e-3 * TEMP, &
            &'the fixture''s particle has a physical temperature apart from the draw''s')
        call marg%new(calc, MG_NREFS, MG_KIN, 1, MG_NPTCLS, 1)
        ! the draw and the sum: the shifted-reference kernel and the bank
        nbad_draw = 0
        nbad_sum  = 0
        nbad_bank = 0
        nbad_q    = 0
        call calc%memoize_shifted_ptcl(1, S1, bank)
        do iref = 1,MG_NREFS
            call marg%score_entry(calc, scope, iref, iref, 1, 1, S1, TEMP, 1, dist, irot)
            call calc%gen_posterior_val(iref, 1, S1, TEMP, dist_ref, irot_ref)
            if( transfer(dist,0) /= transfer(dist_ref,0) .or. irot /= irot_ref ) nbad_draw = nbad_draw + 1
            call calc%gen_euclid_dists(iref, 1, S1, row)
            call brute_force(row, tphys, lnz_bf, dmin_bf)
            call inpl_quadrature(nrots, row, tphys, INPL_POSTERIOR_BUDGET, 0.5d0, nent, iq, wq, neff, lnz=lnz_q, dmin=dmin_q)
            call marg%get_marginal(1, mrow)
            if( abs(mrow%lnz(iref) - lnz_bf) > TOL_SP * max(1.d0, abs(lnz_bf)) .or. mrow%dmin(iref) /= dmin_bf ) nbad_sum = nbad_sum + 1
            if( mrow%lnz(iref) /= lnz_q .or. mrow%dmin(iref) /= dmin_q ) nbad_q = nbad_q + 1
            call marg%score_entry(calc, scope, iref, iref, 2, 1, S1, TEMP, 1, dist, irot, bank=bank)
            call calc%gen_posterior_val_bank(iref, 1, bank, TEMP, dist_ref, irot_ref)
            if( transfer(dist,0) /= transfer(dist_ref,0) .or. irot /= irot_ref ) nbad_draw = nbad_draw + 1
            call calc%gen_euclid_dists_bank(iref, 1, bank, row)
            call brute_force(row, tphys, lnz_bf, dmin_bf)
            call marg%get_marginal(2, mrow)
            if( abs(mrow%lnz(iref) - lnz_bf) > TOL_SP * max(1.d0, abs(lnz_bf)) .or. mrow%dmin(iref) /= dmin_bf ) nbad_bank = nbad_bank + 1
        enddo
        call assert_int(0, nbad_draw, 'an entry drawn through the marginal''s route is the fill''s (kernel and bank), bit for bit')
        call assert_int(0, nbad_q,    'its row''s log partition sum and minimum are the insertion''s quadrature''s, bit for bit')
        call assert_int(0, nbad_sum,  'and the brute-force sum''s over every rotation at the physical temperature')
        call assert_int(0, nbad_bank, 'and on the bank''s row')
        ! the bank's row (the particle shifted once, as the fill and the insertions above SHERRSQ) from here on: the
        ! rescore at another shift takes that shift's row
        call marg%rescore_entry(calc, 2, 2, 2, 1, S2, 1)
        call calc%memoize_shifted_ptcl(1, S2, bank)
        call calc%gen_euclid_dists_bank(2, 1, bank, row)
        call brute_force(row, tphys, lnz_bf, dmin_bf)
        call marg%get_marginal(2, mrow)
        call assert_true(abs(mrow%lnz(2) - lnz_bf) <= TOL_SP * max(1.d0, abs(lnz_bf)) .and. mrow%dmin(2) == dmin_bf, &
            &'an entry rescored at its refined shift takes that shift''s row')
        ! the heaviest references, under the view weights' shift-prior terms, and their in-plane posteriors
        do iref = 1,MG_NREFS
            pens(iref) = 0.25d0 * real(mod(iref, 3), dp)
        enddo
        call marg%finish_row(calc, 2, 1, iref_of, pens, 1)
        call marg%get_marginal(2, mrow)
        call assert_true(all(mrow%pen == pens) .and. abs(mrow%temp - tphys) <= 1.e-6 * tphys, &
            &'the row carries the shift-prior terms and its physical temperature')
        do iref = 1,MG_NREFS
            lm(iref) = real(mrow%lnz(iref) - real(tphys,dp) * real(mrow%dmin(iref),dp) - pens(iref))
            order(iref) = iref
        enddo
        call hpsort(lm, order)
        call assert_int(MG_KIN, mrow%nin, 'the row keeps its heaviest references'' in-plane rows')
        call assert_true(all(mrow%refs(1:MG_KIN) == order(MG_NREFS:MG_NREFS-MG_KIN+1:-1)), 'those of largest lnz - T dmin - pen, in descending mass')
        call assert_true(all(marginal_dist(mrow%lnz(mrow%refs(1:MG_KIN-1)) - pens(mrow%refs(1:MG_KIN-1)), &
            &mrow%dmin(mrow%refs(1:MG_KIN-1)), tphys) <= marginal_dist(mrow%lnz(mrow%refs(2:MG_KIN)) - &
            &pens(mrow%refs(2:MG_KIN)), mrow%dmin(mrow%refs(2:MG_KIN)), tphys)), 'in ascending marginal loss, as the row reads it')
        nbad_sum = 0
        nbad_q   = 0
        do k = 1,mrow%nin
            ir = mrow%refs(k)
            if( ir == 2 )then
                call calc%memoize_shifted_ptcl(1, S2, bank)
            else
                call calc%memoize_shifted_ptcl(1, S1, bank)
            endif
            call calc%gen_euclid_dists_bank(ir, 1, bank, row)
            call brute_force(row, tphys, lnz_bf, dmin_bf, post)
            if( maxval(abs(mrow%rows(:,k) - post)) > 1.e-6 ) nbad_sum = nbad_sum + 1
            if( abs(sum(real(mrow%rows(:,k),dp)) - 1.d0) > 1.d-5 ) nbad_sum = nbad_sum + 1
            call inpl_quadrature(nrots, row, tphys, INPL_POSTERIOR_BUDGET, 0.5d0, nent, iq, wq, neff, post=post)
            if( any(mrow%rows(:,k) /= post) ) nbad_q = nbad_q + 1
        enddo
        call assert_int(0, nbad_sum, 'with the brute-force in-plane posteriors at their shifts, each summing to one')
        call assert_int(0, nbad_q,   'which are the insertion''s quadrature''s, bit for bit')
        ! marginal_dist: the tempered weights are the view weights exp(lnz - T dmin - pen)
        ratio_d = exp(-tphys * (marginal_dist(mrow%lnz(1) - pens(1), mrow%dmin(1), tphys) - &
            &marginal_dist(mrow%lnz(3) - pens(3), mrow%dmin(3), tphys)))
        ratio_m = real(exp((mrow%lnz(1) - real(tphys,dp) * real(mrow%dmin(1),dp) - pens(1)) - &
            &(mrow%lnz(3) - real(tphys,dp) * real(mrow%dmin(3),dp) - pens(3))))
        call assert_true(abs(ratio_d - ratio_m) <= 1.e-4 * max(1., ratio_m), 'marginal_dist''s tempered weights are the view weights')
        ! the audit: none at the entries' own shifts and terms, a difference at another shift and another term
        nbad_q = 0
        do iref = 1,MG_NREFS
            if( iref == 2 )then
                call marg%audit_entry(calc, iref, iref, 2, 1, S2, pens(iref), 1, dev, lnz_ins(iref), dmin_ins(iref))
            else
                call marg%audit_entry(calc, iref, iref, 2, 1, S1, pens(iref), 1, dev, lnz_ins(iref), dmin_ins(iref))
            endif
            if( any(dev(1:6) > 0.d0) ) nbad_q = nbad_q + 1
            drow(iref) = marginal_dist(mrow%lnz(iref) - pens(iref), mrow%dmin(iref), tphys)
        enddo
        call assert_int(0, nbad_q, 'the audit finds the teacher''s terms equal to the insertion''s route''s')
        call marg%audit_view_weights(2, lnz_ins, dmin_ins, pens, drow, vdev)
        call assert_true(vdev(1) <= vdev(2), 'and its class marginals the insertion''s view weights within their rounding')
        call marg%audit_entry(calc, 3, 3, 2, 1, S2, pens(3) + 0.5d0, 1, dev, lnz_ins(3), dmin_ins(3))
        call assert_true(dev(1) > 0.d0 .and. dev(3) > 0.d0 .and. dev(5) > 0.d0, 'the audit finds another shift and another prior term')
        drow(mrow%refs(1)) = drow(mrow%refs(1)) + 1. / tphys
        call marg%audit_view_weights(2, lnz_ins, dmin_ins, pens, drow, vdev)
        call assert_true(vdev(1) > vdev(2), 'and a class marginal off the view weights')
        call marg%kill
        ! the team: every particle's row at one thread and at four
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(dist1(MG_NREFS,MG_NPTCLS), distn(MG_NREFS,MG_NPTCLS), lnz1(MG_NREFS,MG_NPTCLS), lnzn(MG_NREFS,MG_NPTCLS))
        allocate(irot1(MG_NREFS,MG_NPTCLS), irotn(MG_NREFS,MG_NPTCLS))
        !$ call omp_set_num_threads(1)
        call score_all(dist1, irot1, lnz1, nteam)
        !$ call omp_set_num_threads(4)
        call score_all(distn, irotn, lnzn, nteam)
        !$ call omp_set_num_threads(nthr_prev)
        call assert_int(4, nteam, 'the identity check''s team of 4 formed: a serial run proves nothing')
        call assert_true(all(transfer(dist1,0,size(dist1)) == transfer(distn,0,size(distn))) .and. all(irot1 == irotn) .and. &
            &all(transfer(lnz1,0_int64,size(lnz1)) == transfer(lnzn,0_int64,size(lnzn))), &
            &'the entries and their marginals at a team of four are those at one thread, bit for bit')
        call mrow%kill
        call calc%kill
        deallocate(row, post, lm, iref_of, pens, drow, lnz_ins, dmin_ins, wq, iq, bank, dist1, distn, lnz1, lnzn, irot1, irotn,&
            &calc, p)
        nthr_glob = nthr_glob_prev

    contains

        !> ln sum_r exp(-t (d_r - d_min)) over every rotation in double, no term dropped, the minimum, the posterior
        subroutine brute_force( r_here, t_here, lnz_here, dmin_here, p_here )
            real,           intent(in)  :: r_here(:), t_here
            real(dp),       intent(out) :: lnz_here
            real,           intent(out) :: dmin_here
            real, optional, intent(out) :: p_here(:)
            real(dp) :: zz
            integer  :: jj
            dmin_here = minval(r_here)
            zz = 0.d0
            do jj = 1,size(r_here)
                zz = zz + exp(-real(t_here,dp) * real(r_here(jj) - dmin_here,dp))
            enddo
            lnz_here = log(zz)
            if( present(p_here) )then
                do jj = 1,size(r_here)
                    p_here(jj) = real(exp(-real(t_here,dp) * real(r_here(jj) - dmin_here,dp)) / zz)
                enddo
            endif
        end subroutine brute_force

        !> every particle's entries through the marginal's route on the team in use, its size returned
        subroutine score_all( d_out, r_out, l_out, nteam_out )
            real,     intent(out) :: d_out(:,:)
            integer,  intent(out) :: r_out(:,:), nteam_out
            real(dp), intent(out) :: l_out(:,:)
            type(eul_prob_marginal) :: mg
            type(prob_row_marginal) :: mr
            integer                 :: ij, ii, jr, ithr_here, nthr_here
            nthr_here = 1
            !$ nthr_here = omp_get_max_threads()
            call mg%new(calc, MG_NREFS, MG_KIN, 1, MG_NPTCLS, nthr_here)
            nteam_out = 1
            !$omp parallel default(shared) private(ij,ii,jr,ithr_here)
            !$omp masked
            !$ nteam_out = omp_get_num_threads()
            !$omp end masked
            !$omp do schedule(dynamic)
            do ij = 1,MG_NREFS*MG_NPTCLS
                ii = 1 + (ij - 1) / MG_NREFS
                jr = 1 + mod(ij - 1, MG_NREFS)
                ithr_here = 1
                !$ ithr_here = omp_get_thread_num() + 1
                call mg%score_entry(calc, scope, jr, jr, ii, ii, S1, TEMP, ithr_here, d_out(jr,ii), r_out(jr,ii))
            enddo
            !$omp end do
            !$omp end parallel
            do ii = 1,MG_NPTCLS
                call mg%get_marginal(ii, mr)
                l_out(:,ii) = mr%lnz
            enddo
            call mr%kill
            call mg%kill
        end subroutine score_all

    end subroutine test_inpl_marginal

    !> the calculator of the marginal's test: MG_NREFS random references (both halves) and MG_NPTCLS random particles,
    !! no CTF, two unequal spectra as sigma2
    subroutine make_marginal_fixture( p, calc )
        class(parameters),   intent(inout) :: p
        class(polarft_calc), intent(inout) :: calc
        complex(sp), allocatable :: pft(:,:)
        type(cmdline) :: cline
        integer       :: iref, iptcl, ieo, k, pp
        call cline%set('box',     real(MG_BOX))
        call cline%set('smpd',    1.0)
        call cline%set('mskdiam', 40.)
        call cline%set('pftsz',   real(MG_PFTSZ))
        call cline%set('nptcls',  real(MG_NPTCLS))
        call cline%set('nthr',    4.0)
        call cline%set('ctf',     'no')
        call cline%set('objfun',  'euclid')
        call p%new(cline, silent=.true.)
        call seed_rnd_fixed(20261115)
        call calc%new(p, MG_NREFS, [1,MG_NPTCLS], MG_KFROMTO)
        allocate(pft(MG_PFTSZ,MG_KFROMTO(1):MG_KFROMTO(2)))
        do iref = 1,MG_NREFS
            do ieo = 1,2
                do k = MG_KFROMTO(1),MG_KFROMTO(2)
                    do pp = 1,MG_PFTSZ
                        pft(pp,k) = cmplx(gasdev(), gasdev())
                    enddo
                enddo
                call calc%set_ref_pft(iref, pft, iseven=(ieo == 1))
            enddo
        enddo
        do iptcl = 1,MG_NPTCLS
            do k = MG_KFROMTO(1),MG_KFROMTO(2)
                do pp = 1,MG_PFTSZ
                    pft(pp,k) = cmplx(gasdev(), gasdev())
                enddo
            enddo
            call calc%set_eo(iptcl, .true.)
            call calc%set_ptcl_pft(iptcl, pft)
        enddo
        if( allocated(mg_sigma2) ) deallocate(mg_sigma2)
        allocate(mg_sigma2(MG_KFROMTO(1):MG_KFROMTO(2),2))
        do k = MG_KFROMTO(1),MG_KFROMTO(2)
            mg_sigma2(k,1) = 20. + 2. * real(k)
            mg_sigma2(k,2) = 20. + 2. * real(k)
        enddo
        call calc%assign_sigma2_noise(mg_sigma2)
        call calc%memoize_refs
        call calc%memoize_ptcls
        call calc%memoize_sigma2_weights
        deallocate(pft)
        call cline%kill
    end subroutine make_marginal_fixture

    !> The rows file (version 2): a record with its in-plane marginals and one without, written and read back exactly
    subroutine test_row_file_marginal()
        type(prob_row_file)     :: rf
        type(prob_row_record)   :: rec, back
        type(prob_row_marginal) :: mrow, mback
        type(string)            :: fname
        real                    :: dists(5), dback(5)
        fname = 'test_rows_marginal.bin'
        rec%iptcl = 7
        rec%nvalid = 5
        rec%imin = 2
        rec%nkept = 2
        allocate(rec%inds(2), rec%w(2))
        rec%inds = [2, 4]
        rec%w    = [0.7, 0.2]
        dists = [1., 0.5, 2., 0.9, 3.]
        mrow%nrefs = 5
        mrow%nrots = 4
        mrow%nin   = 2
        mrow%temp  = 2.5
        allocate(mrow%lnz(5), source=[0.1d0, 0.2d0, 0.3d0, 0.4d0, 0.5d0])
        allocate(mrow%pen(5), source=[0.d0, 0.5d0, 0.d0, 1.5d0, 0.25d0])
        allocate(mrow%dmin(5), source=[1., 2., 3., 4., 5.])
        allocate(mrow%refs(2), source=[2, 4])
        allocate(mrow%rows(4,2), source=reshape([0.1, 0.2, 0.3, 0.4, 0.4, 0.3, 0.2, 0.1], [4,2]))
        call rf%open_write(fname, 2, 5)
        call rf%put(rec, dists, mrow)
        call rf%put(rec, dists)
        call rf%close
        call rf%open_read(fname)
        call rf%get(back, dback, mback)
        call assert_true(back%iptcl == 7 .and. all(back%inds == [2,4]) .and. all(dback == dists), 'the record and its row read back')
        call assert_true(mback%nrefs == 5 .and. mback%nrots == 4 .and. mback%nin == 2 .and. all(mback%lnz == mrow%lnz) .and. &
            &all(mback%pen == mrow%pen) .and. mback%temp == mrow%temp .and. all(mback%dmin == mrow%dmin) .and. all(mback%refs == mrow%refs) .and. all(mback%rows == mrow%rows), &
            &'its in-plane marginals read back exactly')
        call rf%get(back, dback, mback)
        call assert_int(0, mback%nrefs, 'a record without marginals reads back without them')
        call rf%close
        call del_file(fname)
        call rec%kill
        call back%kill
        call mrow%kill
        call mback%kill
    end subroutine test_row_file_marginal

    subroutine test_joint_inpl_screen_width_shortlist()
        integer, parameter :: N = 12, K = 3
        real    :: losses(N), best(K), work(N), cutoff
        logical :: measured(N)
        integer :: icase, i
        do icase = 1, 4
            select case(icase)
                case(1)
                    losses = [(real(i), i=1,N)]
                case(2)
                    losses = [(real(N+1-i), i=1,N)]
                case(3)
                    losses = 2.
                case(4)
                    losses = [5., 5., 5., 1., 7., 2., 2., 0., 8., 2., 0., 0.]
            end select
            best = huge(1.)
            do i = 1, N
                measured(i) = losses(i) <= maxval(best)
                call update_joint_inpl_screen_best(losses(i), best)
            enddo
            work = losses
            do i = 1, K-1
                work(minloc(work,dim=1)) = huge(1.)
            enddo
            cutoff = minval(work)
            call assert_true(maxval(best) == cutoff, 'running cutoff equals the independent kth-smallest loss')
            call assert_true(all(measured .or. losses > cutoff), 'every candidate at or below the final cutoff has a width')
            if( icase == 1 ) call assert_int(K, count(measured), 'ascending losses only measure the initial shortlist')
            if( icase == 3 ) call assert_true(all(measured), 'ties are never pruned by the width shortcut')
        enddo
    end subroutine test_joint_inpl_screen_width_shortlist

    subroutine test_neff_report()
        type(prob_neff_readout) :: neff_ro
        real                    :: row(50)
        integer                 :: r
        write(*,'(A)') 'test_neff_report'
        row = 0.
        call neff_ro%new(PROB_NEFF_MIN_ROWS, PROB_NEFF_MIN_ROWS, 6)
        do r = 1,PROB_NEFF_MIN_ROWS
            call neff_ro%offer(size(row), row, 1.)
        enddo
        call assert_char(', 50.00 effective poses per particle', neff_ro%clause(0.3, 'poses'), &
            &'n_eff clause: an unpadded number at the minimum row count')
        call neff_ro%kill
        call neff_ro%new(PROB_NEFF_MIN_ROWS - 1, PROB_NEFF_MIN_ROWS - 1, 6)
        do r = 1,PROB_NEFF_MIN_ROWS - 1
            call neff_ro%offer(size(row), row, 1.)
        enddo
        call assert_int(0, len(neff_ro%clause(0.3, 'poses')), 'n_eff clause: empty below the minimum row count')
        call neff_ro%kill
    end subroutine test_neff_report

    !> The n_eff readout: 200 rows of 50 distances k s_r (k = 0..49, s_r = 0.01 r) at temperature 2, so row r's
    !! posterior at factor beta is geometric with ratio exp(-2 beta s_r). Reference values from a numpy emulation:
    !! one row at a = 0.5 has exp(H) = 5.493135; the mean over the rows is 49.9721 at beta 0.001, 6.023447
    !! at 0.5, 3.582882 at 1 and 2.243834 at 2, falling monotonically with the factor. Rows with fewer valid
    !! distances than nmin, a non-positive temperature or outside the stride are not kept, invalid distances are
    !! dropped
    subroutine test_neff_readout()
        integer, parameter :: NROWS_NC = 200, NCAND_NC = 50
        type(prob_neff_readout) :: neff_ro
        real                    :: row(NCAND_NC), prev, neff
        integer                 :: r, k, nwanted
        logical                 :: l_monotone
        ! one row
        call neff_ro%new(1, 1, 2)
        row = [(0.25 * real(k - 1), k = 1,NCAND_NC)] ! a = 2 * 0.25 = 0.5 at beta 1
        call neff_ro%offer(NCAND_NC, row, 2.)
        call assert_int(1, neff_ro%nkept(), 'n_eff readout: one row kept')
        call assert_real(5.493135, mean_neff(1.), 1.e-4, 'n_eff readout: exp(entropy) of a geometric row (numpy)')
        call assert_real(real(NCAND_NC), mean_neff(1.e-6), 1.e-2, 'n_eff readout: a cold factor of 1e-6 is the uniform row')
        call assert_real(1., mean_neff(1.e3), 1.e-4, 'n_eff readout: a huge factor is the argmin')
        call neff_ro%kill
        ! the 200 rows, all wanted (stride 1)
        call neff_ro%new(NROWS_NC, NROWS_NC, 6)
        do r = 1,NROWS_NC
            call assert_true(neff_ro%wanted(r), 'n_eff readout: every row wanted at stride 1')
            row = [(0.01 * real(r) * real(k - 1), k = 1,NCAND_NC)]
            call neff_ro%offer(NCAND_NC, row, 2.)
        enddo
        call assert_int(NROWS_NC, neff_ro%nkept(), 'n_eff readout: 200 rows kept')
        call assert_real(49.9721,  mean_neff(1.e-3), 1.e-2, 'n_eff readout: mean n_eff at 0.001 (numpy)')
        call assert_real(6.023447, mean_neff(0.5),   1.e-3, 'n_eff readout: mean n_eff at 0.5 (numpy)')
        call assert_real(3.582882, mean_neff(1.),    1.e-3, 'n_eff readout: mean n_eff at 1 (numpy)')
        call assert_real(2.243834, mean_neff(2.),    1.e-3, 'n_eff readout: mean n_eff at 2 (numpy)')
        l_monotone = .true.
        prev       = huge(prev)
        do k = -30,30
            neff = mean_neff(10.**(real(k)/10.))
            if( neff > prev ) l_monotone = .false.
            prev = neff
        enddo
        call assert_true(l_monotone, 'n_eff readout: the mean n_eff falls monotonically with the factor')
        call assert_true(len(neff_ro%clause(0.3, 'poses')) > 0, 'n_eff readout: a clause over 200 rows')
        call neff_ro%kill
        ! doubling the temperatures halves the factor at which a mean is met: the mean at beta 0.5 and T 4 is
        ! the mean at beta 1 and T 2
        call neff_ro%new(NROWS_NC, NROWS_NC, 6)
        do r = 1,NROWS_NC
            row = [(0.01 * real(r) * real(k - 1), k = 1,NCAND_NC)]
            call neff_ro%offer(NCAND_NC, row, 4.)
        enddo
        call assert_real(3.582882, mean_neff(0.5), 1.e-3, 'n_eff readout: the mean scales with beta times the temperature')
        call neff_ro%kill
        ! the stride, the minimum row size, the temperature, invalid distances
        call neff_ro%new(1000, 100, 6)
        nwanted = 0
        do r = 1,1000
            if( neff_ro%wanted(r) ) nwanted = nwanted + 1
        enddo
        call assert_int(100, nwanted, 'n_eff readout: 100 of 1000 rows wanted at stride 10')
        call assert_true(neff_ro%wanted(1) .and. neff_ro%wanted(11) .and. .not. neff_ro%wanted(2), 'n_eff readout: the stride starts at row 1')
        row = [(0.25 * real(k - 1), k = 1,NCAND_NC)]
        call neff_ro%offer(5, row(1:5), 2.)
        call assert_int(0, neff_ro%nkept(), 'n_eff readout: a row of five candidates is not kept at nmin 6')
        call neff_ro%offer(NCAND_NC, row, 0.)
        call assert_int(0, neff_ro%nkept(), 'n_eff readout: a row without a temperature is not kept')
        row(7:NCAND_NC) = huge(1.)
        call neff_ro%offer(NCAND_NC, row, 2.)
        call assert_int(1, neff_ro%nkept(), 'n_eff readout: six valid distances among invalid ones are kept')
        call assert_real(6., mean_neff(1.e-6), 1.e-3, 'n_eff readout: the invalid distances are dropped')
        call assert_true(PROB_NEFF_MIN_ROWS > 1, 'n_eff readout: nothing is reported below PROB_NEFF_MIN_ROWS rows')
        call assert_int(0, len(neff_ro%clause(0.3, 'poses')), 'n_eff readout: no clause below the minimum')
        call neff_ro%kill

    contains

        !> the mean n_eff over the kept rows, from the sum and the count a part's record carries
        real function mean_neff( beta )
            real, intent(in) :: beta
            mean_neff = real(neff_ro%sum_neff(beta) / real(neff_ro%nkept(),dp))
        end function mean_neff

    end subroutine test_neff_readout

    !> The tempering ramp (prob_beta_at): beta0 at the first iteration, beta1 at the last, the geometric
    !! midpoint halfway (0.1 to 1 over 25 iterations: sqrt(0.1) at the 13th), the same factor every step;
    !! flat when the ends are equal; a one-iteration run at beta1; iterations outside the run clamped
    subroutine test_prob_beta_at()
        real    :: ratio, prev
        integer :: it
        logical :: l_ok
        call assert_real(0.1, prob_beta_at(1, 25, 0.1, 1.), 1.e-6, 'the ramp starts at beta0')
        call assert_real(1.0, prob_beta_at(25, 25, 0.1, 1.), 1.e-6, 'the ramp ends at beta1')
        call assert_real(sqrt(0.1), prob_beta_at(13, 25, 0.1, 1.), 1.e-6, 'the geometric midpoint halfway')
        l_ok  = .true.
        ratio = prob_beta_at(2, 25, 0.1, 1.) / prob_beta_at(1, 25, 0.1, 1.)
        prev  = prob_beta_at(1, 25, 0.1, 1.)
        do it = 2,25
            if( abs(prob_beta_at(it, 25, 0.1, 1.) / prev - ratio) > 1.e-5 ) l_ok = .false.
            prev = prob_beta_at(it, 25, 0.1, 1.)
        enddo
        call assert_true(l_ok, 'every iteration cools by the same factor')
        call assert_real(10.**(1./24.), ratio, 1.e-5, 'the factor is (beta1/beta0)^(1/(n-1))')
        call assert_real(0.3, prob_beta_at(7, 20, 0.3, 0.3), 1.e-6, 'equal ends give a flat run')
        call assert_real(1.0, prob_beta_at(1, 1, 0.1, 1.), 1.e-6, 'a one-iteration run is at beta1')
        call assert_real(0.1, prob_beta_at(0, 25, 0.1, 1.), 1.e-6, 'an iteration before the run is clamped to the start')
        call assert_real(1.0, prob_beta_at(30, 25, 0.1, 1.), 1.e-6, 'an iteration past the run is clamped to the end')
    end subroutine test_prob_beta_at

    !> the neighbourhood table's posterior assignment (the pipeline's batch; the same draw on every
    !! neighbourhood mode): a synthetic candidate store of 150 particles over 3 states x 20 directions (1 to 12
    !! candidates each, some without an in-plane index; every particle has a valid one, since a particle without one
    !! is re-seeded through the calculator, which this test has not). The store is a stochastic (snhc) one, the
    !! candidates per state unequal in number. At a huge temperature every particle takes its closest valid candidate
    !! over all states, with its in-plane index and distance and the evaluated fraction. At T = 2 the draw over the
    !! pooled candidates leaves the mode for some particles and the argmin's state for some; the same seed gives the
    !! same assignment, another seed another. Particle 1's candidates all carry a non-finite distance: it is kept
    !! (no assignment, counted in the readout's kept particles).
    subroutine test_ref_assign_neigh_posterior()
        integer,              parameter           :: NSPACE = 20, NSTATES = 3, NP = 150
        class(parameters),    allocatable, target :: params
        class(builder),       allocatable, target :: build
        type(prob_candidate), allocatable         :: cands(:)
        integer,              allocatable         :: counts(:), pinds(:), state_best(:), ref_best(:), run1(:), run2(:)
        real,                 allocatable         :: dist_best(:)
        type(eul_prob_tab_neigh) :: tab
        type(prob_readout)       :: rec
        integer                  :: i, k, n, nrefs, nwrong, nmoved, nstate_ok, iref, nvalid
        nrefs = NSPACE * NSTATES
        allocate(params, build)
        params%nspace          = NSPACE
        params%nstates         = NSTATES
        params%prob_athres     = 10.
        params%l_doshift       = .false.
        params%prob_neigh_mode = 'snhc'
        params%prob_beta       = 1.
        call seed_rnd_fixed(SEED_TAB)
        allocate(build%spproj_field)
        call build%spproj_field%new(NP, is_ptcl=.true.)
        do i = 1,NP
            call build%spproj_field%set_state(i, mod(i-1, NSTATES) + 1)
            call build%spproj_field%set(i, 'sampled', 1.)
            call build%spproj_field%set(i, 'dist',    20. * ran3())
        enddo
        pinds = [(i, i=1,NP)]
        allocate(counts(NP))
        do i = 1,NP
            counts(i) = 1 + int(ran3() * 11.)
        enddo
        allocate(cands(sum(counts)))
        n = 0
        do i = 1,NP
            do k = 1,counts(i)
                n = n + 1
                cands(n)%iref = 1 + int(ran3() * real(nrefs)) ! a full reference index (state, direction)
                cands(n)%inpl = 1 + int(ran3() * real(NROTS))
                cands(n)%dist = 4. * ran3()
                if( k > 1 .and. ran3() < 0.1 ) cands(n)%inpl = 0 ! not a candidate
                if( i == 1 ) cands(n)%dist = huge(1.) ! no finite distance
            enddo
        enddo
        ! the expected argmin per particle: the closest valid candidate over all states
        allocate(state_best(NP), ref_best(NP), dist_best(NP), run1(NP), run2(NP))
        n = 0
        do i = 1,NP
            state_best(i) = 0
            ref_best(i)   = 0
            dist_best(i)  = huge(1.)
            do k = 1,counts(i)
                if( cands(n+k)%inpl <= 0 ) cycle
                if( cands(n+k)%dist < dist_best(i) )then
                    dist_best(i)  = cands(n+k)%dist
                    ref_best(i)   = cands(n+k)%iref
                    state_best(i) = (cands(n+k)%iref - 1) / NSPACE + 1
                endif
            enddo
            n = n + counts(i)
        enddo
        ! a huge temperature: the argmin within the argmin's state
        call set_store(1.e9)
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_store
        nwrong = 0
        n = 0
        do i = 1,NP
            if( state_best(i) > 0 )then
                iref = (tab%assgn_map(i)%istate - 1) * NSPACE + tab%assgn_map(i)%iproj
                if( iref /= ref_best(i) ) nwrong = nwrong + 1
                if( tab%assgn_map(i)%dist /= dist_best(i) ) nwrong = nwrong + 1
                if( tab%assgn_map(i)%inpl < 1 ) nwrong = nwrong + 1
                nvalid = 0
                do k = 1,counts(i)
                    if( cands(n+k)%inpl > 0 ) nvalid = nvalid + 1
                enddo
                if( abs(tab%assgn_map(i)%frac - 100. * real(nvalid) / real(nrefs)) > 1.e-4 ) nwrong = nwrong + 1
            endif
            n = n + counts(i)
        enddo
        call assert_int(0, nwrong, 'a huge temperature gives every particle its closest valid neighbourhood candidate')
        call assert_int(0, tab%assgn_map(1)%istate, 'a particle without a finite candidate distance is not assigned')
        rec = tab%get_readout()
        call assert_int(1, rec%nkept, 'a particle without a finite candidate distance is counted as kept')
        call tab%kill
        ! T = 2: some particles leave the mode, none its state; seeds
        call set_store(2.)
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_store
        nmoved    = 0
        nstate_ok = 0
        do i = 1,NP
            run1(i) = (tab%assgn_map(i)%istate - 1) * NSPACE + tab%assgn_map(i)%iproj
            if( state_best(i) == 0 ) cycle
            if( run1(i) /= ref_best(i) ) nmoved = nmoved + 1
            if( tab%assgn_map(i)%istate == state_best(i) ) nstate_ok = nstate_ok + 1
        enddo
        call assert_true(nmoved > 0 .and. nmoved < NP, 'at T = 2 some particles leave the mode')
        call assert_true(nstate_ok < NP, 'at T = 2 the pooled draw leaves the argmin''s state for some particles')
        call tab%kill
        call set_store(2.)
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_store
        run2 = (tab%assgn_map(:)%istate - 1) * NSPACE + tab%assgn_map(:)%iproj
        call assert_int(0, count(run2 /= run1), 'the same seed gives the same neighbourhood posterior assignment')
        call tab%kill
        call set_store(2.)
        call set_fixed_seed(SEED_DRAW + 1, propagate=.true.)
        call assign_store
        run2 = (tab%assgn_map(:)%istate - 1) * NSPACE + tab%assgn_map(:)%iproj
        call assert_true(any(run2 /= run1), 'another seed gives another neighbourhood posterior assignment')
        call tab%kill
        call build%spproj_field%kill
        deallocate(params, build, cands, counts, pinds, state_best, ref_best, dist_best, run1, run2)

    contains

        !> the pipeline's table over the particles, every particle's candidates appended to the first thread
        !! buffer in their order (as the fill appends them), the temperature set
        subroutine set_store( temp )
            real, intent(in) :: temp
            integer :: ip, kk, pos
            call tab%new_neigh_pipeline(params, build, pinds)
            pos = 0
            do ip = 1,NP
                do kk = 1,counts(ip)
                    pos = pos + 1
                    call tab%candidate_buffers(1)%append(ip, cands(pos))
                enddo
            enddo
            tab%temps = temp
        end subroutine set_store

        !> the one batch of every row assigned
        subroutine assign_store
            call tab%open_assignment
            call tab%assign_batch(1, NP)
            call tab%close_assignment
        end subroutine assign_store

    end subroutine test_ref_assign_neigh_posterior

    !> The neighbourhood table's pooled draw and its extras (prob_neigh_mode state and geom, whose candidates are
    !! shift-refined): a store of 40 particles over 2 states x 50 directions, each particle's candidates a random
    !! subset of the references (about half), a tenth of them refined with their distances lowered by 50 so that the
    !! committed draw lands on a refined one, a cone over the whole sphere, hot rows (temperature 1). Every extra is a
    !! refined candidate of the committed state and not the committed reference; a particle's weights sum to 1; some
    !! particles commit a state other than their argmin's and get extras; the state readout counts every draw. The
    !! extras' parallel selection gives the one-thread result bit for bit on the machine's full team, twice
    subroutine test_neigh_pooled_extras( mode )
        character(len=*), intent(in) :: mode
        integer,                parameter           :: NSPACE_NB = 50, NSTATES_NB = 2, NP_NB = 40
        class(parameters),      allocatable, target :: params
        class(builder),         allocatable, target :: build
        type(prob_dense_entry), allocatable         :: rows(:,:)
        real,                   allocatable         :: shifts(:,:,:), seeds(:,:)
        logical,                allocatable         :: refined(:,:), incand(:,:)
        integer,                allocatable         :: pinds(:), argmin_state(:)
        real,                   allocatable         :: ext1(:,:,:), extn(:,:,:)
        type(eul_prob_tab_neigh) :: tab
        type(prob_insert_cone)   :: cone
        type(prob_insert_pose)   :: pose
        type(prob_readout)       :: rec
        type(prob_insert_poses)  :: poses
        integer                  :: i, k, ri, nrefs, nwrong_state, nwrong_refined, nwrong_committed, nwrong_weight, nwrong_sdev, nextra_tot
        integer                  :: iref_committed, istate, nnot_argmin, nextra_not_argmin, nthr_max, nthr_saved, rep_team
        real                     :: wsum, dbest
        call make_dense_rows(params, build, NSPACE_NB, NSTATES_NB, NP_NB, rows, shifts, refined, seeds)
        nrefs = NSPACE_NB * NSTATES_NB
        params%topk            = 3
        params%prob_neigh_mode = mode
        params%prob_beta       = 1.
        allocate(build%subspace_inds(1), source=1)
        allocate(build%subspace_full2sub_map(NSPACE_NB), source=1)
        allocate(incand(nrefs,NP_NB), argmin_state(NP_NB))
        do i = 1,NP_NB
            do ri = 1,nrefs
                incand(ri,i) = ran3() < 0.5 .or. refined(ri,i)
            enddo
            ! the argmin over the particle's candidates (the refined ones lowered by 50)
            dbest = huge(1.)
            argmin_state(i) = 0
            do ri = 1,nrefs
                if( .not. incand(ri,i) ) cycle
                if( entry_dist(ri, i) < dbest )then
                    dbest = entry_dist(ri, i)
                    argmin_state(i) = (ri - 1) / NSPACE_NB + 1
                endif
            enddo
        enddo
        pinds = [(i, i=1,NP_NB)]
        call tab%new_neigh_pipeline(params, build, pinds)
        tab%seed_nrots = 36
        call cone%new([1000., 1000.], 100., 1.)
        call tab%set_insert_cone(cone)
        do i = 1,NP_NB
            do ri = 1,nrefs
                if( .not. incand(ri,i) ) cycle
                call tab%candidate_buffers(1)%append(i, prob_candidate(ri, rows(ri,i)%inpl, entry_dist(ri, i), &
                    &shifts(1,ri,i), shifts(2,ri,i), refined(ri,i), entry_sdev(ri, i)))
            enddo
        enddo
        tab%temps = 1.
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call tab%open_assignment
        call tab%assign_batch(1, NP_NB)
        call tab%close_assignment
        ! the weights and extras the search reads
        call poses%setup_range(tab%insert_tab, pinds, 1, NP_NB)
        nextra_tot = 0; nwrong_state = 0; nwrong_refined = 0; nwrong_committed = 0; nwrong_weight = 0
        nwrong_sdev = 0; nnot_argmin = 0; nextra_not_argmin = 0
        do i = 1,NP_NB
            istate         = tab%assgn_map(i)%istate
            iref_committed = (istate - 1) * NSPACE_NB + tab%assgn_map(i)%iproj
            wsum           = poses%wc(i)
            if( istate /= argmin_state(i) )then
                nnot_argmin       = nnot_argmin + 1
                nextra_not_argmin = nextra_not_argmin + poses%nextra(i)
            endif
            do k = 1,poses%nextra(i)
                pose       = tab%insert_tab%get_extra(i, k)
                nextra_tot = nextra_tot + 1
                wsum       = wsum + pose%w
                if( (pose%iref - 1) / NSPACE_NB + 1 /= istate ) nwrong_state     = nwrong_state + 1
                if( .not. refined(pose%iref, i) )                nwrong_refined   = nwrong_refined + 1
                if( pose%iref == iref_committed )                nwrong_committed = nwrong_committed + 1
                if( abs(pose%sdev - entry_sdev(pose%iref, i)) > 1.e-6 ) nwrong_sdev = nwrong_sdev + 1
            enddo
            if( abs(wsum - 1.) > 1.e-5 ) nwrong_weight = nwrong_weight + 1
        enddo
        call assert_true(nextra_tot > 0, 'pooled neighbourhood extras ('//mode//'): hot rows give extra poses')
        call assert_int(0, nwrong_state,     'pooled neighbourhood extras ('//mode//'): every extra in the committed state')
        call assert_int(0, nwrong_refined,   'pooled neighbourhood extras ('//mode//'): every extra a refined candidate')
        call assert_int(0, nwrong_committed, 'pooled neighbourhood extras ('//mode//'): no extra is the committed candidate')
        call assert_int(0, nwrong_weight,    'pooled neighbourhood extras ('//mode//'): weights sum to 1')
        call assert_int(0, nwrong_sdev,      'pooled neighbourhood extras ('//mode//'): every extra carries its candidate''s '//&
            &'shift posterior width (the dynamic centring''s, when it replaces the committed pose)')
        call assert_true(nnot_argmin > 0, 'pooled neighbourhood draw ('//mode//'): some particles leave the argmin''s state')
        call assert_true(nextra_not_argmin > 0, 'pooled neighbourhood draw ('//mode//'): such particles get extras')
        rec = tab%get_readout()
        call assert_int(NP_NB, rec%states%ndraws, 'pooled neighbourhood draw ('//mode//'): the state readout counts every draw')
        call poses%kill
        call tab%kill
        ! the extras' parallel selection: one thread against the full team, twice
        nthr_saved = 1
        nthr_max   = 1
        !$ nthr_saved = omp_get_max_threads()
        !$ nthr_max   = omp_get_num_procs()
        call assign_team(1, ext1)
        do rep_team = 1,2
            call assign_team(nthr_max, extn)
            call assert_true(all(extn == ext1), 'pooled neighbourhood extras ('//mode//'): the full team gives the one-thread '//&
                &'assignment and extras bit for bit')
        enddo
        !$ call omp_set_num_threads(nthr_saved)
        deallocate(ext1, extn)
        call cone%kill
        call build%spproj_field%kill
        deallocate(build%spproj_field)
        call build%eulspace%kill
        call build%pgrpsyms%kill
        deallocate(params, build, rows, shifts, refined, seeds, pinds, incand, argmin_state)

    contains

        !> a fresh table's assignment of the same store on a team of nthr_team threads: per particle the committed
        !! state, direction and in-plane index, then its extras' reference, in-plane index, shift and weight
        subroutine assign_team( nthr_team, ext )
            integer,           intent(in)    :: nthr_team
            real, allocatable, intent(inout) :: ext(:,:,:)
            type(eul_prob_tab_neigh) :: t
            type(prob_insert_pose)   :: pz
            type(prob_insert_poses)  :: pzs
            integer                  :: ip, rr, kk
            !$ call omp_set_num_threads(nthr_team)
            if( allocated(ext) ) deallocate(ext)
            allocate(ext(5, params%topk, NP_NB), source=0.)
            call t%new_neigh_pipeline(params, build, pinds)
            t%seed_nrots = 36
            call t%set_insert_cone(cone)
            do ip = 1,NP_NB
                do rr = 1,nrefs
                    if( .not. incand(rr,ip) ) cycle
                    call t%candidate_buffers(1)%append(ip, prob_candidate(rr, rows(rr,ip)%inpl, entry_dist(rr, ip), &
                        &shifts(1,rr,ip), shifts(2,rr,ip), refined(rr,ip)))
                enddo
            enddo
            t%temps = 1.
            call set_fixed_seed(SEED_DRAW, propagate=.true.)
            call t%open_assignment
            call t%assign_batch(1, NP_NB)
            call t%close_assignment
            call pzs%setup_range(t%insert_tab, pinds, 1, NP_NB)
            do ip = 1,NP_NB
                ext(1:3,1,ip) = [real(t%assgn_map(ip)%istate), real(t%assgn_map(ip)%iproj), real(t%assgn_map(ip)%inpl)]
                do kk = 1,pzs%nextra(ip)
                    pz = t%insert_tab%get_extra(ip, kk)
                    ext(:,kk+1,ip) = [real(pz%iref), real(pz%inpl), pz%x, pz%y, pz%w]
                enddo
            enddo
            call pzs%kill
            call t%kill
        end subroutine assign_team

        !> the entry's distance, a refined one lowered by 50
        real function entry_dist( ri_loc, i_loc )
            integer, intent(in) :: ri_loc, i_loc
            entry_dist = rows(ri_loc,i_loc)%dist
            if( refined(ri_loc,i_loc) ) entry_dist = entry_dist - 50.
        end function entry_dist

        !> the entry's shift posterior width, distinct per reference and particle
        real function entry_sdev( ri_loc, i_loc )
            integer, intent(in) :: ri_loc, i_loc
            entry_sdev = 0.1 * real(ri_loc) + 0.001 * real(i_loc)
        end function entry_sdev

    end subroutine test_neigh_pooled_extras

    !> geom's cone: the subspaces cone_reachable_cells keeps hold every direction within the cone of a seed, with and
    !! without the mirror view, for subspaces of any shape (every tenth direction a representative, members by
    !! nearest representative); for a small cone the prefilter drops most subspaces
    subroutine test_geom_cone_prefilter( pgrp )
        character(len=*), intent(in) :: pgrp
        integer, parameter   :: NSP      = 1500, NSTRIDE = 10, NSEEDS = 25
        real,    parameter   :: CONES(3) = [3., 10., 25.]
        integer, allocatable :: sub_inds(:), full2sub(:)
        real,    allocatable :: radius(:)
        logical, allocatable :: l_reach(:)
        type(sym)  :: se
        type(oris) :: eul
        real       :: euls_seed(3), euls_mirr(3), d, dbest
        integer    :: nsub, i, k, iseed, icone, imir, nmiss, nkept_small, nreach_small
        logical    :: l_mirror
        call seed_rnd_fixed(SEED_TAB)
        call se%new(pgrp)
        call eul%new(NSP, is_ptcl=.false.)
        call se%build_refspiral(eul)
        nsub = NSP / NSTRIDE ! NSP is a multiple of NSTRIDE
        allocate(sub_inds(nsub), full2sub(NSP), l_reach(nsub))
        sub_inds = [(1 + (k - 1) * NSTRIDE, k=1,nsub)]
        do i = 1,NSP
            dbest = huge(1.)
            do k = 1,nsub
                d = cone_view_dist(se, eul%get_euler(sub_inds(k)), eul%get_euler(sub_inds(k)), .false., eul%get_euler(i))
                if( d < dbest )then
                    dbest       = d
                    full2sub(i) = k
                endif
            enddo
        enddo
        call cone_cell_radii(eul, se, sub_inds, full2sub, radius)
        nmiss        = 0
        nkept_small  = 0
        nreach_small = 0
        do iseed = 1,NSEEDS
            euls_seed = [360. * ran3(), 180. * ran3(), 360. * ran3()]
            euls_mirr = euls_seed
            call euler_mirror(euls_seed, euls_mirr)
            do icone = 1,size(CONES)
                do imir = 0,1
                    l_mirror = imir == 1
                    call cone_reachable_cells(eul, se, sub_inds, radius, euls_seed, euls_mirr, l_mirror, CONES(icone), l_reach)
                    do i = 1,NSP
                        if( cone_view_dist(se, euls_seed, euls_mirr, l_mirror, eul%get_euler(i)) > CONES(icone) ) cycle
                        if( .not. l_reach(full2sub(i)) ) nmiss = nmiss + 1
                    enddo
                    if( icone == 1 .and. .not. l_mirror )then
                        nkept_small  = nkept_small + count(l_reach)
                        nreach_small = nreach_small + nsub
                    endif
                enddo
            enddo
        enddo
        call assert_int(0, nmiss, 'geom cone ('//pgrp//'): the prefilter keeps every subspace with a direction in the cone')
        call assert_true(nkept_small < nreach_small / 4, 'geom cone ('//pgrp//'): a 3 degree cone skips most subspaces')
        call eul%kill
        call se%kill
        deallocate(sub_inds, full2sub, radius, l_reach)
    end subroutine test_geom_cone_prefilter

    !> Geometry shortlist against exhaustive symmetry-operation distances, including poles, mirrors and stable ties.
    subroutine test_nearest_cone_views( pgrp )
        use simple_ori_utils, only: euler_dist, euler2m
        use simple_linalg,    only: rad2deg
        character(len=*), intent(in) :: pgrp
        integer, parameter :: NSP = 100, KMAX = 3
        type(oris) :: bank
        type(sym)  :: se
        real       :: seed(3), mirrored(3), equivalent(3), ds(NSP), work(NSP), eulers(3,KMAX), cone, dm
        integer    :: refs(KMAX), expected(KMAX), n, nexp, i, g, j, icase, imir, ithr, saved_team
        integer    :: refs_team(KMAX,4), nteam(4)
        real       :: eulers_team(3,KMAX,4)
        logical    :: mirror
        call se%new(pgrp)
        call bank%new(NSP, is_ptcl=.false.)
        call se%build_refspiral(bank)
        do icase = 1,4
            select case(icase)
                case(1)
                    seed = [17., 62., 123.4567]
                    cone = 25.
                case(2)
                    seed = [117., 0., 0.]
                    cone = 180.
                case(3)
                    seed = [53., 180., 0.]
                    cone = 10.
                case(4)
                    seed = bank%get_euler(1)
                    cone = 0.
            end select
            call euler_mirror(seed, mirrored)
            do imir = 0,1
                mirror = imir == 1
                do i = 1,NSP
                    ds(i) = huge(1.)
                    do g = 1,se%get_nsym()
                        call se%apply(bank%get_euler(i), g, equivalent)
                        dm = rad2deg(euler_dist(seed, equivalent))
                        if( mirror ) dm = min(dm, rad2deg(euler_dist(mirrored, equivalent)))
                        ds(i) = min(ds(i),dm)
                    enddo
                enddo
                work = ds
                expected = 0
                nexp = 0
                do j = 1,KMAX
                    i = minloc(work,dim=1)
                    if( work(i) > cone ) exit
                    nexp = nexp + 1
                    expected(j) = i
                    work(i) = huge(1.)
                enddo
                call nearest_cone_views(bank, se, seed, cone, mirror, KMAX, refs, eulers, n)
                call assert_int(nexp, n, 'geometry seeds: cone count matches brute force ('//pgrp//')')
                call assert_true(all(refs == expected), 'geometry seeds: nearest topk match brute force ('//pgrp//')')
            enddo
        enddo
        ! Equal bank directions retain their input-index ordering, and a single seed never expands to topk.
        call bank%new(4, is_ptcl=.false.)
        do i = 1,4
            call bank%set_euler(i, [0., 90., 0.])
        enddo
        seed = [0., 90., 73.4567]
        call nearest_cone_views(bank, se, seed, 180., .false., KMAX, refs, eulers, n)
        call assert_true(all(refs == [1,2,3]), 'geometry seeds: equal distances are stable by bank index')
        call assert_real(seed(3), eulers(3,1), 1.e-4, 'geometry seed keeps the fractional stored in-plane angle')
        call nearest_cone_views(bank, se, seed, 180., .false., 1, refs(1:1), eulers(:,1:1), n)
        call assert_int(1, n, 'topk=1 selects exactly one geometric seed')
        saved_team = 1
        !$ saved_team = omp_get_max_threads()
        !$ call omp_set_num_threads(4)
        !$omp parallel do default(shared) private(ithr) schedule(static)
        do ithr = 1,4
            call nearest_cone_views(bank, se, seed, 180., .false., KMAX, refs_team(:,ithr), eulers_team(:,:,ithr), nteam(ithr))
        enddo
        !$omp end parallel do
        !$ call omp_set_num_threads(saved_team)
        call assert_true(all(nteam == KMAX), 'geometry seeds: every thread obeys topk')
        do ithr = 1,4
            call assert_true(all(refs_team(:,ithr) == [1,2,3]), 'geometry seeds: team agrees with serial tie order')
        enddo
        call bank%kill
        call se%kill
    end subroutine test_nearest_cone_views

    !> The draw from a row posterior (draw_posterior_row) with its variate given: against an independent
    !! cumulative-posterior oracle on hand-built rows (the mode's mass, ties at the minimum, an invalid entry,
    !! a row without a valid entry, the variate at the bin boundaries and at its ends), and over 20000 keyed
    !! variates the frequencies of [0, 1, 2] at T = 1 are [1, e^-1, e^-2]/Z = [0.665, 0.245, 0.090] within
    !! 0.02, temperature 0 draws uniformly over the valid distances, a huge temperature the argmin; the same
    !! variate gives the same draw
    subroutine test_draw_posterior_row()
        integer, parameter :: NDRAWS = 20000
        real          :: dists(6), w(6), dist
        real(dp)      :: u, cdf(6)
        integer       :: which, i, counts(6), k
        logical       :: l_ok
        type(rnd_key) :: key
        ! the oracle: the cumulative posterior of a row at temperature T over its valid entries
        dists = [0.3, 0.1, 0.15, 0.5, huge(1.), 0.2]
        call oracle_cdf(6, dists, 1., cdf)
        l_ok = .true.
        do i = 1,6
            if( .not. valid(dists(i)) ) cycle
            ! a variate just below the entry's upper bound draws the entry; at the bound the next one
            u = cdf(i) - 1.d-9
            call draw_posterior_row(6, dists, 1., w, u, which, dist)
            l_ok = l_ok .and. which == i .and. dist == dists(i)
        enddo
        call assert_true(l_ok, 'a variate below an entry''s cumulative bound draws that entry')
        call draw_posterior_row(6, dists, 1., w, 0.d0, which, dist)
        call assert_int(1, which, 'the variate 0 draws the first valid entry')
        call draw_posterior_row(6, dists, 1., w, 1.d0 - 2.d0**(-53), which, dist)
        call assert_int(6, which, 'the largest variate draws the last valid entry')
        call draw_posterior_row(6, dists, 1., w, cdf(1), which, dist)
        call assert_int(1, which, 'a variate at the first entry''s bound draws the first (the bound belongs to its bin)')
        ! huge temperature, a unique minimum: the argmin at every variate
        l_ok = .true.
        do i = 0,50
            u = real(i,dp) / 51.d0
            call draw_posterior_row(6, dists, huge(1.), w, u, which, dist)
            l_ok = l_ok .and. which == 2 .and. dist == 0.1
        enddo
        call assert_true(l_ok, 'a huge temperature draws a unique argmin at every variate')
        ! huge temperature, two equal minima: either, by the variate's half, never another
        dists = [0.3, 0.1, 0.1, 0.5, huge(1.), 0.2]
        counts = 0
        do i = 0,49
            u = (real(i,dp) + 0.5d0) / 50.d0
            call draw_posterior_row(6, dists, huge(1.), w, u, which, dist)
            counts(which) = counts(which) + 1
        enddo
        call assert_int(50, counts(2) + counts(3), 'a huge temperature draws only the equal minima')
        call assert_int(25, counts(2), 'a huge temperature draws the first of two equal minima on the lower half of the variates')
        call assert_int(25, counts(3), 'and the second on the upper half')
        ! temperature 0 over keyed variates: uniform over the five valid distances, never the invalid one
        key%seed = 20261104_int64; key%family = 7
        counts = 0
        do i = 1,NDRAWS
            key%ordinal = i
            call draw_posterior_row(6, dists, 0., w, rnd_keyed(key), which, dist)
            counts(which) = counts(which) + 1
        enddo
        call assert_int(0, counts(5), 'temperature 0 never draws an invalid distance')
        call assert_true(all(counts([1,2,3,4,6]) > NDRAWS/5 - 300) .and. all(counts([1,2,3,4,6]) < NDRAWS/5 + 300), &
            &'temperature 0 draws the valid distances uniformly over keyed variates')
        ! T = 1 on [0, 1, 2] over keyed variates
        counts = 0
        do i = 1,NDRAWS
            key%ordinal = i
            call draw_posterior_row(3, [0., 1., 2.], 1., w, rnd_keyed(key), which, dist)
            counts(which) = counts(which) + 1
        enddo
        call assert_true(abs(real(counts(1))/NDRAWS - 0.665241) < 0.02, 'the mode is drawn with its posterior mass')
        call assert_true(abs(real(counts(2))/NDRAWS - 0.244728) < 0.02, 'the second is drawn with e^-1 of the mode''s mass')
        call assert_true(abs(real(counts(3))/NDRAWS - 0.090031) < 0.02, 'the third is drawn with e^-2 of the mode''s mass')
        ! the same variate gives the same draw, whatever was drawn before
        call draw_posterior_row(3, [0., 1., 2.], 1., w, 0.7d0, which, dist)
        k = which
        call seed_rnd_fixed(20261024)
        u = real(ran3(),dp)
        call draw_posterior_row(3, [0., 1., 2.], 1., w, 0.7d0, which, dist)
        call assert_int(k, which, 'the same variate gives the same draw')
        call assert_int(2, which, 'the variate 0.7 on [0, 1, 2] at T = 1 draws the second (the mode holds 0.665)')
        ! no valid distance
        call draw_posterior_row(3, [huge(1.), huge(1.), huge(1.)], 1., w, 0.5d0, which, dist)
        call assert_int(0, which, 'a row without a valid distance draws 0')

    contains

        logical function valid( d )
            real, intent(in) :: d
            valid = d < 0.1 * huge(d)
        end function valid

        !> the oracle: p_r = exp(-T (d_r - d_min)) over the valid entries, zero elsewhere, each weight a single
        !! precision number as the selector's, summed in double; cdf(r) = the cumulative mass up to and including
        !! r, over the total
        subroutine oracle_cdf( n, d, temp, c )
            integer,  intent(in)  :: n
            real,     intent(in)  :: d(n), temp
            real(dp), intent(out) :: c(n)
            real     :: p(n), dmin
            real(dp) :: z, arg
            integer  :: r
            dmin = huge(1.)
            do r = 1,n
                if( valid(d(r)) ) dmin = min(dmin, d(r))
            enddo
            p = 0.
            do r = 1,n
                if( .not. valid(d(r)) ) cycle
                arg = real(max(0.,temp),dp) * real(d(r) - dmin,dp)
                if( arg < 80.d0 ) p(r) = real(exp(-arg))
            enddo
            z = 0.d0
            do r = 1,n
                z = z + real(p(r),dp)
            enddo
            c(1) = real(p(1),dp) / z
            do r = 2,n
                c(r) = c(r-1) + real(p(r),dp) / z
            enddo
        end subroutine oracle_cdf

    end subroutine test_draw_posterior_row

    !> Exact four-state laws at representable score gaps: CDF decisions away from boundaries and stratified mass.
    subroutine test_posterior_decision_margins()
        integer,  parameter :: N = 4, NDRAW = 4096
        real,     parameter :: TEMPS(4)   = [1., 128., 16384., 1048576.]
        real,     parameter :: OFFSETS(3) = [0., 1., 8.]
        real(dp), parameter :: MASS_TOL   = 16.d0*real(epsilon(1.),dp)
        real     :: ds(N), w(N), picked
        real(dp) :: prob(N), cdf(N), u, maxerr, gap, z, logits(N)
        integer  :: it, io, i, j, which, expected, counts(N), bad, checked
        write(*,'(A)') 'test_posterior_decision_margins'
        maxerr = 0.d0
        bad = 0
        checked = 0
        do it = 1,size(TEMPS)
            do io = 1,size(OFFSETS)
                ! All differences are exact binary fractions even at the largest common offset.
                ds = OFFSETS(io) + [0., 2., 4., 8.]/TEMPS(it)
                logits = -real(TEMPS(it),dp)*(real(ds,dp)-real(ds(1),dp))
                z = sum(exp(logits))
                prob = exp(logits)/z
                cdf(1) = prob(1)
                do i = 2,N
                    cdf(i) = cdf(i-1)+prob(i)
                enddo
                counts = 0
                do j = 1,NDRAW
                    u = (real(j,dp)-0.5d0)/real(NDRAW,dp)
                    call draw_posterior_row(N, ds, TEMPS(it), w, u, which, picked)
                    expected = N
                    do i = 1,N
                        if( u <= cdf(i) )then
                            expected = i
                            exit
                        endif
                    enddo
                    gap = minval(abs(cdf-u))
                    if( gap > MASS_TOL )then
                        checked = checked+1
                        if( which /= expected ) bad = bad+1
                    endif
                    counts(which) = counts(which)+1
                    maxerr = max(maxerr,maxval(abs(real(w,dp)/sum(real(w,dp))-prob)))
                enddo
                call assert_true(maxval(abs(real(counts,dp)/real(NDRAW,dp)-prob)) <= &
                    &2.d0/real(NDRAW,dp)+MASS_TOL, 'stratified draws recover the independent posterior masses')
            enddo
        enddo
        call assert_int(0, bad, 'posterior draws preserve decisions separated from CDF rounding boundaries')
        call assert_true(maxerr <= MASS_TOL, 'tempered probabilities remain accurate under representable common offsets')
        write(*,'(A,I0,A,ES12.4)') '  resolved decisions ', checked, ', maximum mass error ', maxerr
    end subroutine test_posterior_decision_margins

    !> The posterior draw's and the quadrature's weights (single precision, the array exponential) against the double
    !! formula on the same rows, at temperatures over three decades and on DRAW_SEEDS: the largest weight difference
    !! relative to the row's mass within DRAW_TOL; draws that differ from the double draw's at the same variate are reported
    subroutine test_draw_single_precision()
        integer, parameter :: NROWS = 2000, NROT = 364, KQ = 8
        ! the calibration seed, then the two judged seeds; the tolerance is four times the calibration's largest error
        integer, parameter :: DRAW_SEEDS(3) = [20261129, 20261130, 20261131]
        real,    parameter :: DRAW_TOL      = 1.77e-7
        real     :: dists(NROT), w(NROT), wref(NROT), post(NROT), qw(KQ), neff, dist, temp, dmin
        real(dp) :: u, wsum, csum, tgt, arg, errseed, errmax
        integer  :: inds(KQ), iseed, irow, r, which, which_ref, nent, ndiff
        errmax = 0.d0
        ndiff  = 0
        do iseed = 1, size(DRAW_SEEDS)
            call seed_rnd_fixed(int(DRAW_SEEDS(iseed), int64))
            errseed = 0.d0
            do irow = 1, NROWS
                ! distances about 1 with a spread of 0.02, three in a hundred invalid; temperatures 10 to 1e4
                do r = 1, NROT
                    dists(r) = 1. + 0.02 * gasdev()
                    if( ran3() < 0.03 ) dists(r) = huge(1.)
                enddo
                temp = 10.**(1. + 3. * ran3())
                u    = real(ran3(), dp)
                call draw_posterior_row(NROT, dists, temp, w, u, which, dist)
                call inpl_quadrature(NROT, dists, temp, KQ, u, nent, inds, qw, neff, post=post)
                ! the double formula and its draw at the same variate
                dmin = minval(dists, mask=dists < 0.1 * huge(1.))
                wref = 0.
                wsum = 0.d0
                do r = 1, NROT
                    if( dists(r) >= 0.1 * huge(1.) ) cycle
                    arg = real(temp,dp) * real(dists(r) - dmin,dp)
                    if( arg < 80.d0 ) wref(r) = real(exp(-arg))
                    wsum = wsum + real(wref(r),dp)
                enddo
                errseed = max(errseed, maxval(abs(real(w,dp) - real(wref,dp))) / wsum)
                errseed = max(errseed, maxval(abs(real(post,dp) - real(wref,dp) / wsum)))
                tgt       = u * wsum
                csum      = 0.d0
                which_ref = 0
                do r = 1, NROT
                    if( wref(r) <= 0. ) cycle
                    csum = csum + real(wref(r),dp)
                    if( csum >= tgt )then
                        which_ref = r
                        exit
                    endif
                enddo
                if( which_ref == 0 ) which_ref = minloc(dists, dim=1)
                if( which /= which_ref ) ndiff = ndiff + 1
            enddo
            write(*,'(A,I9,A,I5,A,ES10.3)') '  seed ', DRAW_SEEDS(iseed), ': ', NROWS,&
                &' rows, largest |single - double| weight over the row''s mass ', errseed
            errmax = max(errmax, errseed)
        enddo
        write(*,'(A,I6,A,I6)') '  draws differing from the double draw at the same variate: ', ndiff, ' of ',&
            &NROWS * size(DRAW_SEEDS)
        call assert_true(errmax <= DRAW_TOL, 'the single-precision posterior weights are the double ones within the tolerance')
    end subroutine test_draw_single_precision

    !> the pipeline's batch assignment on synthetic dense tables (one state of 200 directions, three states of 200, two states of one
    !! direction; random distances with the tie cases: particle 1 flat, particle 2 tied at its minimum between a
    !! reference of state 2 and one of state 3, particle 3 between state 1 and state 3, particle 4 with invalid
    !! distances only, particles 5 and 6 identical): with a huge temperature every particle whose row minimum is
    !! unique takes it and the flat particle 1 a reference of the row; the invalid particle 4 is not assigned (its row
    !! says nothing about its pose), is counted as kept and stays out of the row-mode count and the draw comparisons
    !! below; over 200
    !! seeds the ties of particles 2 and 3 land on their two tied references only, each about half the time (the
    !! deterministic tie rule is gone). At a temperature of 2 with distances in [0, 5] the draw leaves the mode for a
    !! fraction of the particles and, with several states, the argmin's state for some; with one state it is the
    !! previous rule's draw within the argmin's block, draw for draw (the same keyed variate), and with several it
    !! is not. The draw is keyed, so two runs from the same seed agree and two seeds differ
    subroutine test_ref_assign_posterior()
        call check_posterior_assignment(nspace=200, nstates=1)
        call check_posterior_assignment(nspace=200, nstates=3)
        call check_posterior_assignment(nspace=1,  nstates=2)
    end subroutine test_ref_assign_posterior

    subroutine check_posterior_assignment( nspace, nstates )
        integer, intent(in) :: nspace, nstates
        class(parameters), allocatable, target :: params
        class(builder),    allocatable, target :: build
        real,              allocatable         :: dists(:,:)
        integer,           allocatable         :: pinds(:), iref_argmin(:), iref_run1(:), iref_run2(:), iref_run3(:)
        integer,           parameter           :: NTIE = 200, IPTCL_INVALID = 4
        real,              allocatable         :: w(:)
        type(eul_prob_tab) :: tab
        integer            :: nrefs, i, iref, nsame, nstate_moved, nmoved, k, ntie2_a, ntie2_b, ntie3_a, ntie3_b, nold_same
        integer            :: ifirst, which, iref_old, i2a, i2b, i3a, i3b, nmode
        real               :: d
        character(len=64)  :: label
        write(label,'(A,I0,A,I0)') 'nspace ', nspace, ', nstates ', nstates
        nrefs = nspace * nstates
        allocate(params, build)
        params%nspace      = nspace
        params%nstates     = nstates
        params%prob_athres = 10.
        params%l_doshift   = .false.
        params%prob_beta   = 1.
        call seed_rnd_fixed(SEED_TAB)
        allocate(build%spproj_field)
        call build%spproj_field%new(NPTCLS_TAB, is_ptcl=.true.)
        do i = 1,NPTCLS_TAB
            call build%spproj_field%set_state(i, mod(i-1, nstates) + 1)
            call build%spproj_field%set(i, 'sampled', 1.)
            call build%spproj_field%set(i, 'dist',    20. * ran3())
        enddo
        pinds = [(i, i=1,NPTCLS_TAB)]
        allocate(dists(nrefs,NPTCLS_TAB), iref_argmin(NPTCLS_TAB), iref_run1(NPTCLS_TAB), iref_run2(NPTCLS_TAB), iref_run3(NPTCLS_TAB))
        do i = 1,NPTCLS_TAB
            do iref = 1,nrefs
                dists(iref,i) = 5. * ran3()
            enddo
        enddo
        dists(:,1) = 1.
        if( nstates >= 3 )then
            dists(:,2) = 3. + dists(:,2)
            dists(nspace + min(5,nspace), 2)   = 0.01
            dists(2*nspace + min(7,nspace), 2) = 0.01
            dists(:,3) = 3. + dists(:,3)
            dists(min(10,nspace), 3)    = 0.01
            dists(2*nspace + 1, 3)      = 0.01
        endif
        dists(:,IPTCL_INVALID) = huge(1.)
        dists(:,6) = dists(:,5)
        ! the argmin of every row, the lowest index among equal minima
        do i = 1,NPTCLS_TAB
            iref_argmin(i) = 1
            do iref = 2,nrefs
                if( dists(iref,i) < dists(iref_argmin(i),i) ) iref_argmin(i) = iref
            enddo
        enddo
        call tab%new_pipeline(params, build, pinds)
        ! a huge temperature: the argmin wherever the row minimum is unique (every row but the flat particle 1)
        tab%temps = huge(1.)
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_rows_all
        nsame = 0
        nmode = 0
        do i = 2,NPTCLS_TAB
            if( i == IPTCL_INVALID ) cycle
            if( assigned_ref(tab, i, nspace) == iref_argmin(i) ) nsame = nsame + 1
        enddo
        do i = 1,NPTCLS_TAB
            if( i == IPTCL_INVALID ) cycle
            if( assigned_ref(tab, i, nspace) == iref_argmin(i) ) nmode = nmode + 1
        enddo
        call assert_int(NPTCLS_TAB - 2, nsame, 'a huge temperature assigns every particle with a unique minimum its row argmin ('//trim(label)//')')
        call assert_true(tab%assgn_map(1)%istate >= 1 .and. tab%assgn_map(1)%istate <= nstates, &
            &'a flat particle takes a state of the row ('//trim(label)//')')
        call assert_true(tab%assgn_map(1)%iproj >= 1 .and. tab%assgn_map(1)%iproj <= nspace, &
            &'a flat particle takes a direction of the row ('//trim(label)//')')
        call assert_true(is_unassigned(tab%assgn_map(IPTCL_INVALID), pinds(IPTCL_INVALID)), &
            &'an invalid particle is not assigned: state, direction and in-plane 0, no shift ('//trim(label)//')')
        call assert_int(1, tab%rec_last%nkept, 'an invalid particle is counted as kept ('//trim(label)//')')
        call assert_int(nmode, tab%rec_last%nmode, 'the row-mode count leaves the invalid particle out ('//trim(label)//')')
        if( nstates >= 3 )then
            ! the ties across states, drawn uniformly over seeds
            i2a = nspace + min(5,nspace)
            i2b = 2*nspace + min(7,nspace)
            i3a = min(10,nspace)
            i3b = 2*nspace + 1
            ntie2_a = 0; ntie2_b = 0; ntie3_a = 0; ntie3_b = 0
            do k = 1,NTIE
                call set_fixed_seed(SEED_DRAW + 100 + k, propagate=.true.)
                call assign_rows_all
                if( assigned_ref(tab, 2, nspace) == i2a ) ntie2_a = ntie2_a + 1
                if( assigned_ref(tab, 2, nspace) == i2b ) ntie2_b = ntie2_b + 1
                if( assigned_ref(tab, 3, nspace) == i3a ) ntie3_a = ntie3_a + 1
                if( assigned_ref(tab, 3, nspace) == i3b ) ntie3_b = ntie3_b + 1
            enddo
            call assert_int(NTIE, ntie2_a + ntie2_b, 'a state 2 / state 3 tie lands on its tied references ('//trim(label)//')')
            call assert_int(NTIE, ntie3_a + ntie3_b, 'a state 1 / state 3 tie lands on its tied references ('//trim(label)//')')
            call assert_true(abs(real(ntie2_a)/real(NTIE) - 0.5) < 0.12, &
                &'a state 2 / state 3 tie is drawn uniformly over seeds ('//trim(label)//')')
            call assert_true(abs(real(ntie3_a)/real(NTIE) - 0.5) < 0.12, &
                &'a state 1 / state 3 tie is drawn uniformly over seeds ('//trim(label)//')')
        endif
        ! the particles' temperatures: a draw that leaves the mode for some and, with several states, the argmin's
        ! state for some
        tab%temps = 2.
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_rows_all
        nstate_moved = 0
        nmoved       = 0
        do i = 1,NPTCLS_TAB
            iref_run1(i) = assigned_ref(tab, i, nspace)
            if( i == IPTCL_INVALID ) cycle
            if( tab%assgn_map(i)%istate /= (iref_argmin(i) - 1)/nspace + 1 ) nstate_moved = nstate_moved + 1
            if( iref_run1(i) /= iref_argmin(i) ) nmoved = nmoved + 1
        enddo
        if( nstates > 1 )then
            call assert_true(nstate_moved > 0, 'at temperature 2 the draw leaves the argmin''s state for some ('//trim(label)//')')
        else
            call assert_int(0, nstate_moved, 'one state: every particle in it ('//trim(label)//')')
        endif
        ! the previous rule, the argmin's state and a draw within its block with the same keyed variate
        allocate(w(nspace))
        nold_same = 0
        do i = 1,NPTCLS_TAB
            if( i == IPTCL_INVALID ) cycle
            ifirst = ((iref_argmin(i) - 1) / nspace) * nspace + 1
            call draw_posterior_row(nspace, dists(ifirst:ifirst+nspace-1,i), params%prob_beta * tab%temps(i), w, &
                &rnd_keyed(rnd_draw_key(tab%rnd_scope, pinds(i), RND_FAM_ASSIGN)), which, d)
            iref_old = iref_argmin(i)
            if( which > 0 ) iref_old = ifirst - 1 + which
            if( iref_old == iref_run1(i) ) nold_same = nold_same + 1
        enddo
        deallocate(w)
        if( nstates == 1 )then
            call assert_int(NPTCLS_TAB - 1, nold_same, 'one state: the draw is the previous rule''s, draw for draw ('//trim(label)//')')
        else
            call assert_true(nold_same < NPTCLS_TAB - 1, 'several states: the draw is not the previous rule''s ('//trim(label)//')')
        endif
        ! the tempering factor: temps 4 at prob_beta 0.5 is temps 2 at 1, draw for draw
        params%prob_beta = 0.5
        tab%temps = 4.
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_rows_all
        nsame = 0
        do i = 1,NPTCLS_TAB
            if( assigned_ref(tab, i, nspace) == iref_run1(i) ) nsame = nsame + 1
        enddo
        call assert_int(NPTCLS_TAB, nsame, 'prob_beta scales the temperature of the draw ('//trim(label)//')')
        params%prob_beta = 1.
        tab%temps = 2.
        call assert_true(nmoved > 0, 'at temperature 2 on distances in [0,5] some particles leave the mode ('//trim(label)//')')
        call assert_true(nmoved < NPTCLS_TAB, 'at temperature 2 some particles stay at the mode ('//trim(label)//')')
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_rows_all
        do i = 1,NPTCLS_TAB
            iref_run2(i) = assigned_ref(tab, i, nspace)
        enddo
        call assert_true(all(iref_run1 == iref_run2), 'the same seed gives the same assignment ('//trim(label)//')')
        if( nspace > 1 )then
            call set_fixed_seed(SEED_DRAW + 1, propagate=.true.)
            call assign_rows_all
            do i = 1,NPTCLS_TAB
                iref_run3(i) = assigned_ref(tab, i, nspace)
            enddo
            call assert_true(any(iref_run1 /= iref_run3), 'another seed gives another assignment ('//trim(label)//')')
        endif
        call tab%kill
        call build%spproj_field%kill
        deallocate(build%spproj_field)
        deallocate(params, build)

    contains

        !> every row as one batch of the pipeline's table (the in-plane index 0, no refined entry), assigned
        subroutine assign_rows_all
            allocate(tab%batch_rows(nrefs,NPTCLS_TAB), tab%batch_refined(1,NPTCLS_TAB), tab%batch_nrefined(NPTCLS_TAB))
            do i = 1,NPTCLS_TAB
                do iref = 1,nrefs
                    tab%batch_rows(iref,i) = prob_dense_entry(dists(iref,i), 0)
                enddo
            enddo
            tab%batch_nrefined = 0
            call tab%open_assignment
            call tab%assign_batch(1, NPTCLS_TAB)
            call tab%close_assignment
        end subroutine assign_rows_all

    end subroutine check_posterior_assignment

    subroutine recording_run( self, tab, i_first, i_last )
        class(recording_fill), intent(inout) :: self
        class(eul_prob_tab),   intent(inout) :: tab
        integer,               intent(in)    :: i_first, i_last
        self%calls = self%calls + 1
        self%range = [i_first, i_last]
    end subroutine recording_run

    function recording_name( self ) result( name )
        class(recording_fill), intent(in) :: self
        character(len=:), allocatable :: name
        name = 'recording'
    end function recording_name

    subroutine recording_kill( self )
        class(recording_fill), intent(inout) :: self
        self%calls = 0
        self%range = 0
    end subroutine recording_kill

    !> The table's fill: new_pipeline gives the CPU route's blocks, set_fill replaces it and takes it from the
    !! caller, fill_tab_range is one call of the fill held with the range given and leaves it in the table, and
    !! kill releases it
    subroutine test_fill_object()
        integer,                   parameter           :: NJ = 8
        class(parameters),         allocatable, target :: params
        class(builder),            allocatable, target :: build
        class(eul_prob_fill_base), allocatable         :: fill
        type(eul_prob_tab) :: tab
        logical            :: l_block
        integer            :: i, calls, range(2)
        allocate(params, build)
        params%nspace  = 4
        params%nstates = 1
        allocate(build%spproj_field)
        call build%spproj_field%new(NJ, is_ptcl=.true.)
        do i = 1,NJ
            call build%spproj_field%set_state(i, 1)
        enddo
        call tab%new_pipeline(params, build, [(i, i=1,NJ)])
        call assert_true(allocated(tab%fill), 'the fill: a new table holds one')
        l_block = .false.
        if( allocated(tab%fill) )then
            select type( f => tab%fill )
                type is( eul_prob_fill_blocks )
                    l_block = .true.
            end select
            call assert_true(tab%fill%route_name() == 'blocks (the CPU route)', 'the fill: the blocks name their route')
        endif
        call assert_true(l_block, 'the fill: a new table holds the blocks')
        allocate(recording_fill :: fill)
        call tab%set_fill(fill)
        call assert_true(.not. allocated(fill), 'the fill: the table takes the fill given')
        call tab%fill_tab_range(3, 7)
        calls = -1
        range = -1
        if( allocated(tab%fill) )then
            select type( f => tab%fill )
                type is( recording_fill )
                    calls = f%calls
                    range = f%range
            end select
        endif
        call assert_int(1, calls, 'the fill: the fill is one call of the fill held, which the table keeps')
        call assert_true(all(range == [3, 7]), 'the fill: with the range given')
        call tab%new_pipeline(params, build, [(i, i=1,NJ)])
        l_block = .false.
        select type( f => tab%fill )
            type is( eul_prob_fill_blocks )
                l_block = .true.
        end select
        call assert_true(l_block, 'the fill: a table made again holds the blocks again')
        call tab%kill
        call assert_true(.not. allocated(tab%fill), 'the fill: kill releases it')
        call build%spproj_field%kill
        deallocate(build%spproj_field)
        deallocate(params, build)
    end subroutine test_fill_object

    !> The state marginal of the joint draw and its readout on a two-state batch of NJ identical rows (four
    !! directions; state 1 holds the row minimum 0 and an entry at 1, state 2 three entries at 0.5; the rest far; the
    !! first entry of each block refined), at temperature 1: every particle's keyed draw is its own, so the
    !! frequency of state 1 estimates its marginal p1 = (1 + e^-1) / (1 + e^-1 + 3 e^-1/2) = 0.4291 (the argmin
    !! rule would give state 1 always): within 0.04 (3.6 binomial standard deviations). The state readout over the
    !! n_eff subsample: the state n_eff is exp(entropy) of (p1, 1 - p1) at the draw's factor and at 1 (prob_beta
    !! 1), the mean largest posterior 1 - p1, the mode fraction the frequency of state 1, the unrefined shares
    !! e^-1 / (1 + e^-1) and 2/3. The same rows over two parts (each its own table and share, the global rank
    !! offset) give records whose sum is the whole's, and a record round-trips its file
    subroutine test_joint_state_draw()
        integer,           parameter           :: NJ = 2000, NSP = 4
        class(parameters), allocatable, target :: params
        class(builder),    allocatable, target :: build
        integer,           allocatable         :: pinds(:)
        type(eul_prob_tab) :: tab, tab_a, tab_b
        type(prob_readout) :: rec_all, rec_a, rec_b, rec_sum, rec_read
        type(string)       :: fname
        real               :: dists(2*NSP), p1, h, n1
        integer            :: i, ri
        allocate(params, build)
        params%nspace      = NSP
        params%nstates     = 2
        params%prob_athres = 10.
        params%l_doshift   = .false.
        params%prob_beta   = 1.
        params%which_iter  = 1
        allocate(build%spproj_field)
        call build%spproj_field%new(NJ, is_ptcl=.true.)
        do i = 1,NJ
            call build%spproj_field%set_state(i, mod(i-1, 2) + 1)
        enddo
        dists = [0., 1., 60., 60., 0.5, 0.5, 0.5, 60.]
        p1 = (1. + exp(-1.)) / (1. + exp(-1.) + 3. * exp(-0.5))
        h  = -(p1 * log(p1) + (1. - p1) * log(1. - p1))
        pinds = [(i, i=1,NJ)]
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call tab%new_pipeline(params, build, pinds)
        call assign_part(tab, 1, NJ, 0)
        n1 = real(count(tab%assgn_map(:)%istate == 1))
        call assert_true(abs(n1 / real(NJ) - p1) < 0.04, 'the joint draw: the frequency of a state is its marginal')
        rec_all = tab%get_readout()
        call assert_int(2, rec_all%states%nstates, 'the state readout: two states')
        call assert_int(NJ, rec_all%states%ndraws, 'the state readout: every draw counted')
        call assert_int(1000, rec_all%states%nrows, 'the state readout: the n_eff subsample''s rows')
        call assert_real(exp(h), rec_all%states%neff_draw(), 1.e-4, 'the state readout: the state n_eff at the draw''s factor')
        call assert_real(exp(h), rec_all%states%neff_phys(), 1.e-4, 'the state readout: the state n_eff at factor 1')
        call assert_real(1. - p1, real(rec_all%states%sum_maxp / real(rec_all%states%nrows,dp)), 1.e-4, &
            &'the state readout: the mean largest state posterior')
        call assert_real(n1 / real(NJ), rec_all%states%mode_frac(), 1.e-6, 'the state readout: the mode fraction')
        call assert_real(exp(-1.) / (1. + exp(-1.)), rec_all%states%unref_share(1), 1.e-4, &
            &'the state readout: state 1''s unrefined share')
        call assert_real(2./3., rec_all%states%unref_share(2), 1.e-4, 'the state readout: state 2''s unrefined share')
        ! two parts: the records add up to the whole's
        call tab_a%new_pipeline(params, build, pinds(1:NJ/2))
        call assign_part(tab_a, 1, NJ/2, 0)
        call tab_b%new_pipeline(params, build, pinds(NJ/2+1:NJ))
        call assign_part(tab_b, NJ/2+1, NJ, NJ/2)
        rec_a = tab_a%get_readout()
        rec_b = tab_b%get_readout()
        rec_a%states%grid_checked = 7
        rec_a%states%grid_flips = 2
        rec_b%states%grid_checked = 5
        rec_b%states%grid_flips = 1
        call add_prob_readout(rec_sum, rec_a)
        call add_prob_readout(rec_sum, rec_b)
        call assert_int(rec_all%states%nrows,  rec_sum%states%nrows,  'two parts: the rows of the whole')
        call assert_int(rec_all%states%nmode,  rec_sum%states%nmode,  'two parts: the mode draws of the whole')
        call assert_true(abs(rec_sum%states%sum_neff_draw - rec_all%states%sum_neff_draw) <= 1.d-9 * rec_all%states%sum_neff_draw, &
            &'two parts: the n_eff sum of the whole')
        call assert_true(all(rec_sum%states%unref_n == rec_all%states%unref_n), 'two parts: the share counts of the whole')
        ! the record's file
        call assert_int(12,rec_sum%states%grid_checked,'two parts: all coarse-grid comparisons counted')
        call assert_int(3,rec_sum%states%grid_flips,'two parts: grid flips summed')
        rec_all%states%grid_checked = rec_sum%states%grid_checked
        rec_all%states%grid_flips = rec_sum%states%grid_flips
        fname = 'test_prob_readout_states.txt'
        call write_prob_readout(rec_all, fname)
        call read_prob_readout(rec_read, fname)
        call del_file(fname)
        call assert_int(12,rec_read%states%grid_checked,'the record: grid comparisons read back')
        call assert_int(3,rec_read%states%grid_flips,'the record: grid flips read back')
        call assert_int(rec_all%states%nstates, rec_read%states%nstates, 'the record: the states read back')
        call assert_int(rec_all%states%nrows,   rec_read%states%nrows,   'the record: the rows read back')
        call assert_true(rec_read%states%sum_neff_draw == rec_all%states%sum_neff_draw, 'the record: the n_eff sum read back')
        call assert_true(all(rec_read%states%unref_sum == rec_all%states%unref_sum), 'the record: the shares read back')
        call tab%kill
        call tab_a%kill
        call tab_b%kill
        call build%spproj_field%kill
        deallocate(build%spproj_field)
        deallocate(params, build)

    contains

        !> particles i1..i2 of the identical rows as one batch of the table t (the table's particles 1..), the first
        !! entry of each block refined; rank0 the global rank before the share
        subroutine assign_part( t, i1, i2, rank0 )
            type(eul_prob_tab), intent(inout) :: t
            integer,            intent(in)    :: i1, i2, rank0
            integer :: n, ii
            n = i2 - i1 + 1
            allocate(t%batch_rows(2*NSP,n), t%batch_refined(2,n), t%batch_nrefined(n))
            do ii = 1,n
                do ri = 1,2*NSP
                    t%batch_rows(ri,ii) = prob_dense_entry(dists(ri), 0)
                enddo
                t%batch_refined(1,ii) = prob_refined_entry(ii, 1,     0., 0., dists(1),     -1.)
                t%batch_refined(2,ii) = prob_refined_entry(ii, NSP+1, 0., 0., dists(NSP+1), -1.)
            enddo
            t%batch_nrefined = 2
            t%temps = 1.
            call t%open_assignment(nglob=NJ, rank0=rank0)
            call t%assign_batch(1, n)
            call t%close_assignment
        end subroutine assign_part

    end subroutine test_joint_state_draw

    !> the reference index (state block, direction) a particle was assigned
    integer function assigned_ref( tab, i, nspace ) result( iref )
        type(eul_prob_tab), intent(in) :: tab
        integer,            intent(in) :: i, nspace
        iref = (tab%assgn_map(i)%istate - 1) * nspace + tab%assgn_map(i)%iproj
    end function assigned_ref

    !> the entry of a particle the assignment left alone: its particle index and the default record with the
    !! distance at huge (no state, direction, in-plane index or shift)
    logical function is_unassigned( entry, pind ) result( l_un )
        type(ptcl_ref), intent(in) :: entry
        integer,        intent(in) :: pind
        l_un = entry%pind == pind .and. entry%istate == 0 .and. entry%iproj == 0 .and. entry%inpl == 0 .and. &
            &entry%icls == 0 .and. entry%npeaks == 0 .and. entry%dist == huge(1.) .and. entry%x == 0. .and. &
            &entry%y == 0. .and. entry%frac == 100. .and. entry%sdev == -1. .and. .not. entry%has_sh
    end function is_unassigned

    !> two entries alike in every field
    logical function same_entry( a, b ) result( l_same )
        type(ptcl_ref), intent(in) :: a, b
        l_same = a%pind == b%pind .and. a%istate == b%istate .and. a%iproj == b%iproj .and. a%inpl == b%inpl .and. &
            &a%icls == b%icls .and. a%npeaks == b%npeaks .and. a%dist == b%dist .and. a%x == b%x .and. a%y == b%y .and. &
            &a%frac == b%frac .and. a%sdev == b%sdev .and. (a%has_sh .eqv. b%has_sh)
    end function same_entry

    !> A row without a valid distance commits nothing, on a two-state batch of 20 particles (10 per state, above the
    !! table's minimum state population of 5; 50 directions, a tenth
    !! of the entries refined and lowered by 50 so that the draw lands on a refined entry; topk 3 and a cone over the
    !! whole sphere, so that extras occur). First every row is valid; then the rows of particles 2 and 5 are at the
    !! invalid marker, in the same table, so that their entries held an assignment. Those two get the default entry
    !! (no state, direction, in-plane index or shift), no extra and the committed weight 1; the other particles'
    !! entries and extras are those of the valid batch, since every draw is keyed on its particle. The readout counts
    !! the two as kept and invalid and leaves them out of the row-mode count and of the state draws; two merged
    !! records sum the counts
    subroutine test_invalid_row_commits_nothing()
        integer,                parameter           :: NSPACE_IR = 50, NSTATES_IR = 2, NPTCLS_IR = 20
        class(parameters),      allocatable, target :: params
        class(builder),         allocatable, target :: build
        type(prob_dense_entry), allocatable         :: rows(:,:)
        type(ptcl_ref),         allocatable         :: map_valid(:)
        real,                   allocatable         :: shifts(:,:,:), seeds(:,:), wc_valid(:)
        logical,                allocatable         :: refined(:,:)
        integer,                allocatable         :: pinds(:), nextra_valid(:)
        type(eul_prob_tab)      :: tab
        type(prob_insert_poses) :: poses
        type(prob_insert_cone)  :: cone
        type(prob_readout)      :: rec_kept, acc
        logical                 :: l_invalid(NPTCLS_IR), l_mode_valid(NPTCLS_IR)
        integer                 :: i, nwrong_kept, nwrong_valid, argmin(NPTCLS_IR)
        write(*,'(A)') 'test_invalid_row_commits_nothing'
        call make_dense_rows(params, build, NSPACE_IR, NSTATES_IR, NPTCLS_IR, rows, shifts, refined, seeds)
        pinds = [(i, i=1,NPTCLS_IR)]
        params%topk = 3
        call tab%new_pipeline(params, build, pinds)
        tab%seed_nrots = 36
        tab%temps      = 1.
        call cone%new([1000., 1000.], 100., 1.)
        call tab%set_insert_cone(cone)
        ! every row valid
        l_invalid = .false.
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_tab
        map_valid    = tab%assgn_map
        nextra_valid = poses%nextra(1:NPTCLS_IR)
        wc_valid     = poses%wc(1:NPTCLS_IR)
        do i = 1,NPTCLS_IR
            l_mode_valid(i) = assigned_ref(tab, i, NSPACE_IR) == argmin(i)
        enddo
        call assert_int(NPTCLS_IR, count(map_valid(:)%istate >= 1), 'invalid rows: every particle of the valid batch is assigned')
        call assert_true(sum(nextra_valid) > 0, 'invalid rows: the valid batch has extras')
        ! the rows of particles 2 and 5 at the invalid marker, in the same table
        l_invalid([2,5]) = .true.
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_tab
        rec_kept     = tab%rec_last
        nwrong_kept  = 0
        nwrong_valid = 0
        do i = 1,NPTCLS_IR
            if( l_invalid(i) )then
                if( .not. is_unassigned(tab%assgn_map(i), pinds(i)) ) nwrong_kept = nwrong_kept + 1
                if( poses%nextra(i) /= 0 .or. poses%wc(i) /= 1. )     nwrong_kept = nwrong_kept + 1
            else
                if( .not. same_entry(tab%assgn_map(i), map_valid(i)) )                    nwrong_valid = nwrong_valid + 1
                if( poses%nextra(i) /= nextra_valid(i) .or. poses%wc(i) /= wc_valid(i) ) nwrong_valid = nwrong_valid + 1
            endif
        enddo
        call assert_int(0, nwrong_kept,  'invalid rows: the default entry, no extra and the committed weight 1')
        call assert_int(0, nwrong_valid, 'invalid rows: the valid particles'' entries and extras are the valid batch''s')
        call assert_int(2, rec_kept%nkept, 'invalid rows: two particles kept')
        call assert_int(2, rec_kept%nbad,  'invalid rows: two rows without a valid distance')
        call assert_int(count(l_mode_valid .and. .not. l_invalid), rec_kept%nmode, &
            &'invalid rows: the row-mode count is the valid particles''')
        call assert_int(NPTCLS_IR - 2, rec_kept%states%ndraws, 'invalid rows: the state draws are the valid particles''')
        ! two parts' records merged
        acc = prob_readout()
        call add_prob_readout(acc, rec_kept)
        call add_prob_readout(acc, rec_kept)
        call assert_true(acc%nkept == 4 .and. acc%nbad == 4 .and. acc%nptcls == 2 * NPTCLS_IR, &
            &'invalid rows: two merged records sum the kept and invalid counts')
        call report_prob_readout(acc, 1.)
        call poses%kill
        call tab%kill
        call cone%kill
        call build%spproj_field%kill
        deallocate(build%spproj_field)
        call build%eulspace%kill
        call build%pgrpsyms%kill
        deallocate(params, build, rows, shifts, refined, seeds, pinds, map_valid, nextra_valid, wc_valid)

    contains

        !> the batch of every row, the refined entries with their shifts and distances lowered by 50, the seeds; an
        !! invalid particle's row at the marker with no refined entry; each row's mode recorded (its lowest index of
        !! the minimum); assigned
        subroutine assign_tab
            integer :: ii, ri, n, nrefs
            nrefs = NSPACE_IR * NSTATES_IR
            allocate(tab%batch_rows(nrefs,NPTCLS_IR), tab%batch_refined(nrefs,NPTCLS_IR), tab%batch_nrefined(NPTCLS_IR))
            tab%batch_nrefined = 0
            do ii = 1,NPTCLS_IR
                n = 0
                do ri = 1,nrefs
                    tab%batch_rows(ri,ii) = rows(ri,ii)
                    if( l_invalid(ii) )then
                        tab%batch_rows(ri,ii)%dist = huge(1.)
                        cycle
                    endif
                    if( .not. refined(ri,ii) ) cycle
                    tab%batch_rows(ri,ii)%dist = rows(ri,ii)%dist - 50.
                    n = n + 1
                    tab%batch_refined(n,ii) = prob_refined_entry(ii, ri, shifts(1,ri,ii), shifts(2,ri,ii), &
                        &tab%batch_rows(ri,ii)%dist, -1.)
                enddo
                tab%batch_nrefined(ii) = n
                tab%seed_shifts(:,ii)  = seeds(:,ii)
                tab%seed_has_sh(ii)    = .true.
                argmin(ii) = minloc(tab%batch_rows(:,ii)%dist, dim=1)
            enddo
            call tab%open_assignment
            call tab%assign_batch(1, NPTCLS_IR)
            call tab%close_assignment
            call poses%setup_range(tab%insert_tab, pinds, 1, NPTCLS_IR)
        end subroutine assign_tab

    end subroutine test_invalid_row_commits_nothing

    !> The weighted insertion's table: a particle without extras keeps weight 1; add records the committed weight
    !! and the extras in order, and counts the cone's occupancy (particle 2 had 5 eligible entries, above the cap
    !! of 2; particle 4 had 1; the mean over the four particles added is 1.5 and a quarter of them were capped);
    !! the readout line prints
    subroutine test_insert_table()
        type(prob_insert_table) :: tab
        type(prob_insert_poses) :: poses
        type(prob_insert_pose)  :: pose
        type(prob_candidate)    :: cands(2)
        integer(int64)          :: nelig
        real(dp)                :: wc_sum
        integer                 :: nptcls, npose, ncapped, kmax
        call tab%new(4, [11, 12, 13, 14], 3)
        cands(1) = prob_candidate(101, 7, 0.4, 0.5, 1.5, .true.)
        cands(2) = prob_candidate(102, 8, 0.6, -1.0, 2.0, .true.)
        call tab%add(2, 0.6, 2, cands, [0.3, 0.1], 5)
        cands(1) = prob_candidate(103, 9, 0.2, 0.25, 0.0, .true.)
        call tab%add(4, 0.9, 1, cands(1:1), [0.1], 1)
        call tab%add(1, 1.0, 0, cands(1:0), [real ::], 0)
        call tab%add(3, 1.0, 0, cands(1:0), [real ::], 0)
        call assert_int(4, tab%get_nptcls(), 'insert table: four particles')
        ! the counts of the report
        call tab%counts(nptcls, npose, wc_sum, nelig, ncapped, kmax)
        call assert_int(3, kmax, 'insert table: kmax 3')
        call assert_real(1.5,  real(nelig) / real(nptcls),   1.e-6, 'insert table: the eligible entries per particle')
        call assert_real(0.25, real(ncapped) / real(nptcls), 1.e-6, 'insert table: the fraction of particles above the cap')
        ! the weights and extras the search reads, through the part's layout
        call poses%setup_range(tab, [11, 12, 13, 14], 1, 4)
        call assert_real(1., poses%wc(1), 0., 'insert table: a particle without extras keeps weight 1')
        call assert_int(0, poses%nextra(1), 'insert table: and no extras')
        call assert_real(0.6, poses%wc(2), 0., 'insert table: the committed weight recorded')
        call assert_int(2, poses%nextra(2), 'insert table: two extras recorded')
        call poses%kill
        pose = tab%get_extra(2, 2)
        call assert_true(pose%iref == 102 .and. pose%inpl == 8 .and. pose%x == -1.0 .and. pose%y == 2.0 .and. pose%w == 0.1, &
            &'insert table: the second extra of particle 2')
        call tab%report
        call tab%kill
    end subroutine test_insert_table

    !> The weighted insertion's extras on a two-state dense batch (50 directions, 2 states, 40 particles in reverse
    !! order, a tenth of the entries refined, their distances lowered by 50 so that the committed draw lands on a
    !! refined entry, the condition for extras): every extra lies in the committed state's block, is a refined entry
    !! and is not the committed reference; a particle's weights sum to 1, its extras come in descending weight and
    !! none is below PROB_INSERT_WMIN; extras do occur at a hot temperature, some particles draw a state other than
    !! their row argmin's and their extras still come from the drawn state; a second assignment gives the same
    !! extras (the selection is deterministic); topk = 1 records no extra and weight 1 everywhere
    subroutine test_insert_extras_multistate()
        integer,                parameter           :: NSPACE_MS = 50, NSTATES_MS = 2, NPTCLS_MS = 40
        class(parameters),      allocatable, target :: params
        class(builder),         allocatable, target :: build
        type(prob_dense_entry), allocatable         :: rows(:,:)
        real,                   allocatable         :: shifts(:,:,:), seeds(:,:)
        logical,                allocatable         :: refined(:,:)
        integer,                allocatable         :: pinds(:), nextra_first(:), argmin_state(:)
        type(eul_prob_tab)      :: master
        type(prob_insert_poses) :: poses
        type(prob_insert_pose)  :: pose, pose_a
        type(prob_insert_cone)  :: cone
        integer                 :: i, k, nextra_tot, nwrong_state, nwrong_refined, nwrong_committed, nwrong_weight, nwrong_dup, iref_committed
        integer                 :: istate, nwrong_order, nwrong_again, nptcls, npose, ncapped, kmax, nnot_argmin, nextra_not_argmin
        integer(int64)          :: nelig
        real(dp)                :: wc_sum
        real                    :: wsum
        call make_dense_rows(params, build, NSPACE_MS, NSTATES_MS, NPTCLS_MS, rows, shifts, refined, seeds)
        pinds = [(i, i=NPTCLS_MS,1,-1)]
        params%topk = 3
        call master%new_pipeline(params, build, pinds)
        master%seed_nrots = 36
        master%temps = 1. ! hot rows: extras occur
        ! no cone set: no extra pose, the committed weight 1 everywhere
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_master
        nextra_tot = 0
        do i = 1,NPTCLS_MS
            nextra_tot = nextra_tot + poses%nextra(i)
            if( poses%wc(i) /= 1. ) nextra_tot = nextra_tot + 1
        enddo
        call assert_int(0, nextra_tot, 'no insertion cone: no extra pose and the committed weight 1 everywhere')
        ! a cone of a ten-thousandth of an Angstrom: no pose but the committed one passes, so no extra pose
        call cone%new([1.e-4, 1.e-4], 100., 1.)
        call master%set_insert_cone(cone)
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_master
        nextra_tot = 0
        do i = 1,NPTCLS_MS
            nextra_tot = nextra_tot + poses%nextra(i)
        enddo
        call assert_int(0, nextra_tot, 'a cone of the committed pose alone: no extra pose')
        ! a resolution past the rim: the whole sphere, every in-plane angle and shift pass, the extras are the state's
        ! refined entries
        call cone%new([1000., 1000.], 100., 1.)
        call master%set_insert_cone(cone)
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_master
        nextra_tot = 0; nwrong_state = 0; nwrong_refined = 0; nwrong_committed = 0; nwrong_weight = 0; nwrong_dup = 0
        nwrong_order = 0; nnot_argmin = 0; nextra_not_argmin = 0
        allocate(nextra_first(NPTCLS_MS), source=0)
        do i = 1,NPTCLS_MS
            istate          = master%assgn_map(i)%istate
            iref_committed  = (istate - 1) * NSPACE_MS + master%assgn_map(i)%iproj
            wsum            = poses%wc(i)
            nextra_first(i) = poses%nextra(i)
            if( istate /= argmin_state(i) )then
                nnot_argmin       = nnot_argmin + 1
                nextra_not_argmin = nextra_not_argmin + poses%nextra(i)
            endif
            do k = 1,poses%nextra(i)
                pose       = master%insert_tab%get_extra(i, k)
                nextra_tot = nextra_tot + 1
                wsum       = wsum + pose%w
                if( (pose%iref - 1) / NSPACE_MS + 1 /= istate )  nwrong_state     = nwrong_state + 1
                if( .not. refined(pose%iref, pinds(i)) )          nwrong_refined   = nwrong_refined + 1
                if( pose%iref == iref_committed )                 nwrong_committed = nwrong_committed + 1
                if( pose%w < 0.01 - 1.e-6 )                       nwrong_weight    = nwrong_weight + 1
                if( k == 2 )then
                    pose_a = master%insert_tab%get_extra(i, 1)
                    if( pose%iref == pose_a%iref ) nwrong_dup   = nwrong_dup + 1
                    if( pose%w    >  pose_a%w    ) nwrong_order = nwrong_order + 1
                endif
            enddo
            if( abs(wsum - 1.) > 1.e-5 ) nwrong_weight = nwrong_weight + 1
            if( poses%nextra(i) > 2 ) nwrong_weight = nwrong_weight + 1
        enddo
        call assert_true(nextra_tot > 0, 'multi-state extras: hot rows give extra poses')
        call assert_true(nnot_argmin > 0, 'multi-state extras: some particles draw a state other than their argmin''s')
        call assert_true(nextra_not_argmin > 0, 'multi-state extras: such particles have extras (from the drawn state)')
        call assert_int(0, nwrong_state,     'multi-state extras: every extra is in the committed state''s block')
        call assert_int(0, nwrong_refined,   'multi-state extras: every extra is a refined entry')
        call assert_int(0, nwrong_committed, 'multi-state extras: no extra is the committed reference')
        call assert_int(0, nwrong_dup,       'multi-state extras: the extras of a particle are distinct')
        call assert_int(0, nwrong_order,     'multi-state extras: the extras of a particle come in descending weight')
        call assert_int(0, nwrong_weight,    'multi-state extras: weights sum to 1, no extra below 1%, at most topk - 1 extras')
        call master%insert_tab%counts(nptcls, npose, wc_sum, nelig, ncapped, kmax)
        call assert_true(nelig > 0_int64, 'multi-state extras: the cone''s occupancy is counted')
        ! the same assignment again: the same extras (the selection is deterministic, the draws reseeded)
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_master
        nwrong_again = 0
        do i = 1,NPTCLS_MS
            if( poses%nextra(i) /= nextra_first(i) ) nwrong_again = nwrong_again + 1
        enddo
        call assert_int(0, nwrong_again, 'multi-state extras: a second assignment selects the same extras')
        deallocate(nextra_first)
        ! topk 1: the committed pose alone
        params%topk = 1
        call set_fixed_seed(SEED_DRAW, propagate=.true.)
        call assign_master
        nextra_tot = 0
        do i = 1,NPTCLS_MS
            nextra_tot = nextra_tot + poses%nextra(i)
            if( poses%wc(i) /= 1. ) nextra_tot = nextra_tot + 1
        enddo
        call assert_int(0, nextra_tot, 'topk 1: no extra pose and the committed weight 1 everywhere')
        call poses%kill
        call master%kill
        call cone%kill
        call build%spproj_field%kill
        deallocate(build%spproj_field)
        call build%eulspace%kill
        call build%pgrpsyms%kill
        deallocate(params, build, rows, shifts, refined, seeds, pinds, argmin_state)

    contains

        !> the batch of every row from the synthetic rows (in the table's particle order), the refined entries with
        !! their shifts and their distances lowered by 50, the seeds; each row's argmin state recorded; assigned
        subroutine assign_master
            integer :: ii, ri, n, nrefs
            nrefs = NSPACE_MS * NSTATES_MS
            allocate(master%batch_rows(nrefs,NPTCLS_MS), master%batch_refined(nrefs,NPTCLS_MS), master%batch_nrefined(NPTCLS_MS))
            if( .not. allocated(argmin_state) ) allocate(argmin_state(NPTCLS_MS))
            master%batch_nrefined = 0
            do ii = 1,NPTCLS_MS
                n = 0
                do ri = 1,nrefs
                    master%batch_rows(ri,ii) = rows(ri,pinds(ii))
                    if( .not. refined(ri,pinds(ii)) ) cycle
                    master%batch_rows(ri,ii)%dist = rows(ri,pinds(ii))%dist - 50.
                    n = n + 1
                    master%batch_refined(n,ii) = prob_refined_entry(ii, ri, shifts(1,ri,pinds(ii)), shifts(2,ri,pinds(ii)), &
                        &master%batch_rows(ri,ii)%dist, -1.)
                enddo
                master%batch_nrefined(ii)  = n
                master%seed_shifts(:,ii)   = seeds(:,pinds(ii))
                master%seed_has_sh(ii)     = .true.
                argmin_state(ii) = (minloc(master%batch_rows(:,ii)%dist, dim=1) - 1) / NSPACE_MS + 1
            enddo
            call master%open_assignment
            call master%assign_batch(1, NPTCLS_MS)
            call master%close_assignment
            ! the weights and extras the search reads
            call poses%setup_range(master%insert_tab, pinds, 1, NPTCLS_MS)
        end subroutine assign_master
    end subroutine test_insert_extras_multistate

    !> The insertion cone: a rotation by alpha and a shift ds between two poses move the rim of a particle of
    !! diameter diam by at most diam alpha / 2 + ds, which the cone bounds by the resolution (10 A at 100 A: the
    !! half-angle at equal shifts is 0.2 rad, 11.46 degrees; the shift bound at equal rotations 10 pixels at 1 A);
    !! no resolution gives no cone; a resolution past the rim's half-circumference the whole sphere. On a
    !! 1000-direction C1 spiral with a 36-step rotation grid, from an equatorial direction: a direction whose
    !! rotation at the same in-plane angle and shift is within the half-angle is within, a far one is not, the same
    !! direction a half-turn away in-plane is not (one step of 10 degrees, 8.7 A at the rim, is), a shift past the
    !! bound is not, one within it is, and the rotation step plus a 2-pixel shift (10.7 A) is not while plus 1 pixel
    !! (9.7 A) it is. The rotation is the geodesic angle, not the direction and psi angles apart: at the pole, the
    !! directions [1,1,0] and [181,1,0] at the same in-plane index are 2 degrees apart by their normals and the same
    !! in psi, yet half a turn apart as rotations, so not within; with the second's in-plane angle a half-turn away
    !! they are 2 degrees apart as rotations, so within. Modulo C4, equatorial azimuths 1 and 89 degrees are 2
    !! degrees apart and pass a 3-degree cone that C1 rejects
    subroutine test_merge_view_basins()
        type(prob_insert_cone) :: cone
        type(oris)             :: eul
        type(sym)              :: se
        real                   :: rmats(3,3,0:3), shifts(2,0:3), scores(0:3), w(0:3), temp, wexp
        integer                :: basin(0:3), nbasins
        logical                :: valid(0:3), best(0:3)
        write(*,'(A)') 'test_merge_view_basins'
        call se%new('c1')
        call eul%new(2, is_ptcl=.false.)
        call eul%set_euler(1, [10., 60., 0.])
        call eul%set_euler(2, [10., 90., 0.])
        ! 11.46 degrees at equal shifts
        call cone%new([10.,10.], 100., 1.)
        call cone%set_space(eul, se, 36)
        ! pose 0 the committed one; 1 and 2 eight degrees apart in a chain (2 is 16 from 0: single linkage); 3 far
        rmats(:,:,0) = euler2m([10., 60., 20.])
        rmats(:,:,1) = euler2m([10., 68., 20.])
        rmats(:,:,2) = euler2m([10., 76., 20.])
        rmats(:,:,3) = euler2m([10., 90., 20.])
        shifts = 0.
        temp   = 1.
        scores = exp(-[1.0, 0.5, 2.0, 1.5])
        valid  = .true.
        ! zero extras still require one basin, numbered 1, for pose 0
        call merge_view_basins(cone, [1], temp, 0, rmats(:,:,0:0), shifts(:,0:0), scores(0:0), valid(0:0), 0.01, &
            &basin(0:0), nbasins, w(0:0), best(0:0))
        call assert_int(1, nbasins, 'merge: a committed pose without extras forms one basin')
        call assert_true(basin(0) == 1 .and. best(0), 'merge: the lone committed pose is its basin''s best')
        call assert_real(1., w(0), 1.e-5, 'merge: the lone committed pose carries unit weight')
        call merge_view_basins(cone, [1,1,1,1], temp, 3, rmats, shifts, scores, valid, 0.01, basin, nbasins, w, best)
        call assert_int(2, nbasins, 'merge: the chained poses are one basin, the far one another')
        call assert_true(basin(0) == 1 .and. basin(1) == 1 .and. basin(2) == 1 .and. basin(3) == 2, 'merge: the basins, the committed first')
        call assert_true(best(1) .and. .not. best(0) .and. .not. best(2) .and. best(3), 'merge: each basin''s best member, an extra beating the committed pose')
        call assert_real(1., w(1) + w(3), 1.e-5, 'merge: the basin weights sum to one')
        call assert_true(w(0) == 0. .and. w(2) == 0., 'merge: only the best member carries its basin''s weight')
        wexp = real((exp(-1.d0) + exp(-0.5d0) + exp(-2.d0)) / (exp(-1.d0) + exp(-0.5d0) + exp(-2.d0) + exp(-1.5d0)))
        call assert_real(wexp, w(1), 1.e-5, 'merge: the members'' posterior weights add')
        ! a far basin below the minimum share is dropped and the committed basin takes all the weight
        scores(3) = exp(-8.)
        call merge_view_basins(cone, [1,1,1,1], temp, 3, rmats, shifts, scores, valid, 0.01, basin, nbasins, w, best)
        call assert_int(1, nbasins, 'merge: a basin below the minimum share is dropped')
        call assert_true(basin(3) == 0 .and. w(1) == 1., 'merge: the committed basin takes all the weight')
        ! an invalid extra is left out, which breaks the chain
        scores(3) = exp(-1.5)
        valid(1)  = .false.
        call merge_view_basins(cone, [1,1,1,1], temp, 3, rmats, shifts, scores, valid, 0.01, basin, nbasins, w, best)
        call assert_true(basin(1) == 0 .and. nbasins == 3 .and. best(0) .and. best(2) .and. best(3), 'merge: an invalid extra is left out')
        ! without a valid committed pose there is no basin
        valid(0) = .false.
        call merge_view_basins(cone, [1,1,1,1], temp, 3, rmats, shifts, scores, valid, 0.01, basin, nbasins, w, best)
        call assert_int(0, nbasins, 'merge: without a valid committed pose there is no basin')
        ! every pose can form a distinct basin: four poses need basin indices 1..4
        valid = .true.
        scores = exp(-1.)
        shifts(1,:) = [0., 20., 40., 60.]
        call merge_view_basins(cone, [1,1,1,1], temp, 3, rmats, shifts, scores, valid, 0.01, basin, nbasins, w, best)
        call assert_int(4, nbasins, 'merge: four separated poses form four basins')
        call assert_true(all(basin == [1,2,3,4]) .and. all(best), 'merge: every separated pose is its basin''s best')
        call assert_true(all(abs(w - 0.25) < 1.e-5), 'merge: equally scored separated poses carry equal posterior shares')
        ! Identical poses merge within each state. At T=2 the four masses are 1, 1, 1/4, 1/4.
        shifts = 0.
        rmats(:,:,1:3) = spread(rmats(:,:,0),3,3)
        scores = [1.,1.,0.5,0.5]
        call merge_view_basins(cone, [1,1,2,2], 2., 3, rmats, shifts, scores, valid, 0., basin, nbasins, w, best)
        call assert_true(nbasins == 2 .and. all(basin == [1,1,2,2]), 'coincident poses in distinct states stay separate')
        call assert_real(0.8, w(0), 1.e-6, 'state 1 has four fifths of the global tempered mass')
        call assert_real(0.2, w(2), 1.e-6, 'state 2 has one fifth of the global tempered mass')
        call cone%kill
        call eul%kill
    end subroutine test_merge_view_basins

    !> Independent six-basin oracle. The first basin has two members and its best member is second.
    subroutine test_view_draw_law()
        integer, parameter :: N = 4000, ST(7) = [1,1,1,2,2,3,3], REP(6) = [2,3,4,5,6,7], GROUP(6) = [1,1,2,2,3,3]
        real,    parameter :: S(7) = [.5,.9,.7,.35,.6,.25,.18], T = 1., BETA = 2.
        type(prob_insert_cone) :: cone
        type(oris)             :: bank
        type(sym)              :: symm
        type(rnd_key)          :: key
        real                   :: r(3,3,7), sh(2,7), w(7), losses(7), expected(6), physical(6), bad(6), state_p, wrong_p
        real(dp)               :: u
        integer                :: kept(7), nk, nelig, nb, j, i, k, ib, is, truth, counts(6), nonmode
        logical                :: hit, valid, rejected
        call symm%new('c1')
        call bank%new(1,is_ptcl=.false.)
        call bank%set_euler(1,[0.,0.,0.])
        call cone%new([1.,1.,1.],100.,1.)
        call cone%set_space(bank,symm,36)
        do j=1,7
            r(:,:,j) = euler2m([0.,0.,0.])
            sh(:,j) = [real(5*max(0,j-2)),0.]
        enddo
        physical = [S(1)+S(2), S(3:7)]
        expected = [S(1)**2+S(2)**2, S(3:7)**2]
        bad = expected
        do is=1,3
            where( GROUP == is ) bad = bad / maxval(S,mask=ST==is)**2
        enddo
        expected = expected / sum(expected)
        bad = bad / sum(bad)
        counts = 0
        nonmode = 0
        valid = .true.
        key%seed = 20261130_int64
        key%family = RND_FAM_ASSIGN
        do i=1,N
            key%ordinal = i
            u = rnd_keyed(key)
            call draw_view_basins(cone, ST, r, sh, S, T, BETA, u, 3, 0.01, .true., kept, w, nk, nelig, nb, hit, losses)
            truth = 1
            do while( truth < 6 )
                if( u < sum(expected(1:truth)) ) exit
                truth = truth + 1
            enddo
            valid = valid .and. nb == 6 .and. nk == 2 .and. kept(1) == REP(truth)
            ib = findloc(REP,kept(1),dim=1)
            if( ib == 0 ) cycle
            counts(ib) = counts(ib) + 1
            is = GROUP(ib)
            if( REP(truth) /= maxloc(S,mask=ST==is,dim=1) ) nonmode = nonmode + 1
            do j=1,nk
                k = findloc(REP,kept(j),dim=1)
                if( k == 0 )then
                    valid = .false.
                    cycle
                endif
                valid = valid .and. GROUP(k)==is .and. abs(w(j)-physical(k)/sum(physical,mask=GROUP==is))<=1.e-6
            enddo
        enddo
        call assert_true(valid,'U1 drawn representative committed first, same-state extras at physical weights')
        call assert_true(all(abs(counts-N*expected) <= 4.*sqrt(N*expected*(1.-expected))), 'U1 basin frequencies over 4000 keys')
        rejected = .false.
        do is=1,3
            state_p = sum(expected,mask=GROUP==is)
            wrong_p = sum(bad,mask=GROUP==is)
            k = sum(counts,mask=GROUP==is)
            call assert_true(abs(k-N*state_p)<=4.*sqrt(N*state_p*(1.-state_p)), 'U1 state marginal')
            rejected = rejected .or. abs(k-N*wrong_p)>4.*sqrt(N*wrong_p*(1.-wrong_p))
        enddo
        call assert_true(rejected,'U1 frequency gate rejects rebasing every state separately')
        call assert_true(nonmode>0,'U1 committed-pose oracle rejects always committing the best pose of the drawn state')
        call draw_view_basins(cone, ST, r, sh, S, 1.e7, 1., .99d0, 1, .01, .false., kept, w, nk, nelig, nb, hit, losses)
        call assert_true(kept(1)==2 .and. nk==1 .and. w(1)==1., 'U1 cold draw commits global argmin')
        call cone%kill
        call bank%kill
        call symm%kill
    end subroutine test_view_draw_law

    subroutine test_insert_cone()
        type(prob_insert_cone) :: cone
        type(oris)             :: eul, eul2
        type(sym)              :: se1, se4
        real                   :: e1(3), e2(3), geo
        integer                :: i, ic, inear, ifar
        call cone%new([10.], 100., 1.)
        call assert_real(11.459156, cone%get_angle(1), 1.e-3, 'insertion cone: 10 A at a 100 A particle is 11.46 degrees')
        call assert_true(cone%is_open(), 'insertion cone: open')
        call cone%new([0.], 100., 1.)
        call assert_true(.not. cone%is_open() .and. cone%get_angle(1) < 0., 'insertion cone: no resolution, no cone')
        call cone%new([1000.], 100., 1.)
        call assert_real(180., cone%get_angle(1), 1.e-3, 'insertion cone: a resolution past the rim is the whole sphere')
        ! the C1 spiral, from the direction nearest the equator
        call se1%new('c1')
        call eul%new(1000, is_ptcl=.false.)
        call se1%build_refspiral(eul)
        call cone%new([10.], 100., 1.)
        call cone%set_space(eul, se1, 36)
        call assert_true(cone%has_space(), 'insertion cone: the space is set')
        ic = 1
        e1 = eul%get_euler(ic)
        do i = 2,1000
            e2 = eul%get_euler(i)
            if( abs(e2(2) - 90.) < abs(e1(2) - 90.) )then
                ic = i
                e1 = e2
            endif
        enddo
        e1(3) = 360.
        inear = 0
        ifar  = 0
        do i = 1,1000
            if( i == ic ) cycle
            e2    = eul%get_euler(i)
            e2(3) = 360.
            geo   = geodesic_deg(e1, e2)
            if( inear == 0 .and. geo > 3.  .and. geo < 11. ) inear = i
            if( ifar  == 0 .and. geo > 20. ) ifar = i
            if( inear > 0 .and. ifar > 0 ) exit
        enddo
        call assert_true(inear > 0 .and. ifar > 0, 'insertion cone: a near and a far direction found on the spiral')
        call assert_true(cone%within(1, ic, 1, [0.,0.], inear, 1, [0.,0.]), 'insertion cone: a rotation within the half-angle is within')
        call assert_true(.not. cone%within(1, ic, 1, [0.,0.], ifar, 1, [0.,0.]), 'insertion cone: a far direction is not')
        call assert_true(.not. cone%within(1, ic, 1, [0.,0.], ic, 19, [0.,0.]), 'insertion cone: the same direction a half-turn away in-plane is another pose')
        call assert_true(cone%within(1, ic, 1, [0.,0.], ic, 2, [0.,0.]), 'insertion cone: one rotation step (10 degrees, 8.7 A at the rim) is within')
        call assert_true(.not. cone%within(1, ic, 1, [0.,0.], ic, 1, [11.,0.]), 'insertion cone: a shift past the bound is another pose')
        call assert_true(cone%within(1, ic, 1, [0.,0.], ic, 1, [6.,6.]), 'insertion cone: a shift within the bound is within')
        call assert_true(.not. cone%within(1, ic, 1, [0.,0.], ic, 2, [2.,0.]), 'insertion cone: the rotation step plus a 2-pixel shift (10.7 A) is another pose')
        call assert_true(cone%within(1, ic, 1, [0.,0.], ic, 2, [1.,0.]), 'insertion cone: the rotation step plus a 1-pixel shift (9.7 A) is within')
        call assert_true(.not. cone%within(2, ic, 1, [0.,0.], inear, 1, [0.,0.]), 'insertion cone: a state without a cone admits nothing')
        ! the polar pair: 2 degrees apart by their normals, half a turn apart as rotations
        call eul2%new(2, is_ptcl=.false.)
        call eul2%set_euler(1, [1.,   1., 0.])
        call eul2%set_euler(2, [181., 1., 0.])
        call cone%new([10.], 100., 1.)
        call cone%set_space(eul2, se1, 36)
        call assert_true(.not. cone%within(1, 1, 1, [0.,0.], 2, 1, [0.,0.]), 'insertion cone: the polar pair at the same in-plane index is half a turn apart')
        call assert_true(cone%within(1, 1, 1, [0.,0.], 2, 19, [0.,0.]), 'insertion cone: the polar pair with the in-plane angle a half-turn away is 2 degrees apart')
        ! modulo C4: azimuths 1 and 89 degrees on the equator
        call eul2%set_euler(1, [1., 90., 0.])
        call eul2%set_euler(2, [89., 90., 0.])
        call cone%new([2.618], 100., 1.) ! 3 degrees
        call cone%set_space(eul2, se1, 36)
        call assert_true(.not. cone%within(1, 1, 1, [0.,0.], 2, 1, [0.,0.]), 'insertion cone: 88 degrees apart in C1')
        call se4%new('c4')
        call cone%set_space(eul2, se4, 36)
        call assert_true(cone%within(1, 1, 1, [0.,0.], 2, 1, [0.,0.]), 'insertion cone: 2 degrees apart modulo C4')
        call cone%kill
        call eul%kill
        call eul2%kill
        call se1%kill
        call se4%kill

    contains

        !> the angle between two poses as rotations, degrees
        real function geodesic_deg( ea, eb )
            real, intent(in) :: ea(3), eb(3)
            real :: m(3,3)
            m = matmul(euler2m(ea), transpose(euler2m(eb)))
            geodesic_deg = rad2deg(acos(max(-1., min(1., 0.5 * (m(1,1) + m(2,2) + m(3,3) - 1.)))))
        end function geodesic_deg

    end subroutine test_insert_cone

    !> The extra poses of the weighted insertion (top_posterior_extras): kmax = 1 keeps the committed entry alone at
    !! weight 1; no random number is drawn at any kmax, so the stream is the single draw's; the extras are the
    !! eligible entries of highest posterior at the given temperature, in descending order, never the committed
    !! entry nor an invalid one, with the weights the posterior over the kept set summing to 1 (the committed
    !! entry's its own share, zero when it has no mass); an extra below wmin is dropped with every lighter one; on a
    !! tie the earlier entry stays; nelig counts the eligible valid entries other than the committed one
    !> T2: the insertion weighs poses by the data term with the map's prior on the pose's increment, in
    !! the dense and the neighbourhood tables alike (insert_pose_loss); two poses of equal data term 20 and 22 px from
    !! the stored shift under sigma = 10 px share the kept set 0.603483 / 0.396517 at any temperature
    subroutine test_insert_pose_loss()
        real     :: d(2), w(2), temps(2)
        real(dp) :: prior_w
        integer  :: inds(2), nkept, nelig, it
        prior_w = map_prior_weight(10., 1.)
        call assert_real(0.005, real(prior_w), 1.e-7, 'the map''s prior''s weight is 1 / (2 sigma^2)')
        temps = [0.5, 2.]
        do it = 1, 2
            d(1) = insert_pose_loss(0.3, [20.d0, 0.d0], prior_w, temps(it))
            d(2) = insert_pose_loss(0.3, [0.d0, -22.d0], prior_w, temps(it))
            call top_posterior_extras(2, d, temps(it), [.true., .true.], 1, 2, 1.e-6, nkept, inds, w, nelig)
            call assert_int(2, nkept, 'both poses kept')
            call assert_real(0.603483, w(1), 1.e-5, 'the pose moved 20 px weighs 0.603483')
            call assert_real(0.396517, w(2), 1.e-5, 'the pose moved 22 px weighs 0.396517')
        enddo
        call assert_real(0.3, insert_pose_loss(0.3, [20.d0, 0.d0], prior_w, 0.), 0., &
            &'without a temperature the loss is the data term')
    end subroutine test_insert_pose_loss

    !> A run's first iteration marks every particle not yet centred (the sentinel, no move); a search about the stored
    !! poses keeps every particle's state: a width and its move, a sentinel, a record that never held a width
    subroutine test_start_shift_state()
        type(oris) :: os
        call os%new(3, is_ptcl=.true.)
        call set_states()
        call start_shift_state(os, .true.)
        call assert_real( 0.6, os%get(1, 'shsig'),  0., 'a search about the stored poses keeps a width')
        call assert_real( 1.5, os%get(1, 'shincr'), 0., 'and its move')
        call assert_real( 0.,  os%get(2, 'shsig'),  0., 'a record that never held a width keeps zero: the window')
        call assert_real(-1.,  os%get(3, 'shsig'),  0., 'a particle not yet centred stays so: the disk')
        call set_states()
        call start_shift_state(os, .false.)
        call assert_real(-1., os%get(1, 'shsig'),  0., 'a fresh run marks a centred particle not yet centred')
        call assert_real( 0., os%get(1, 'shincr'), 0., 'and clears its move')
        call assert_real(-1., os%get(2, 'shsig'),  0., 'and a record without a width')
        call os%kill

    contains

        subroutine set_states()
            call os%set(1, 'shsig',  0.6)
            call os%set(1, 'shincr', 1.5)
            call os%set(2, 'shsig',  0.)
            call os%set(3, 'shsig', -1.)
        end subroutine set_states

    end subroutine test_start_shift_state

    subroutine test_top_posterior_extras()
        real    :: dists(6), w(5), z
        integer :: inds(5), nkept, nelig
        logical :: mask(6)
        ! T = 1 on [0, 1, 2, 3, huge, 0.5], all eligible; the committed entry the mode
        dists = [0., 1., 2., 3., huge(1.), 0.5]
        mask  = .true.
        call top_posterior_extras(6, dists, 1., mask, 1, 1, 0.01, nkept, inds, w, nelig)
        call assert_int(1, nkept, 'kmax 1 keeps the committed entry alone')
        call assert_int(1, inds(1), 'kmax 1 keeps the committed entry')
        call assert_real(1., w(1), 0., 'kmax 1 gives the committed entry weight 1')
        call assert_int(4, nelig, 'kmax 1 still counts the eligible valid entries other than the committed one')
        ! kmax 3: the two eligible entries of highest weight, 6 (d 0.5) then 2 (d 1), the committed first, the weights
        ! their shares of the kept set, the invalid entry never selected
        call top_posterior_extras(6, dists, 1., mask, 1, 3, 1.e-6, nkept, inds, w, nelig)
        z = 1. + exp(-0.5) + exp(-1.)
        call assert_int(3, nkept, 'kmax 3 keeps the committed entry and two extras')
        call assert_true(inds(1) == 1 .and. inds(2) == 6 .and. inds(3) == 2, 'the extras are the entries of highest weight in descending order')
        call assert_real(1. / z,        w(1), 1.e-5, 'the committed entry''s weight is its share of the kept set')
        call assert_real(exp(-0.5) / z, w(2), 1.e-5, 'the weight of entry 6 is its share of the kept set')
        call assert_real(exp(-1.0) / z, w(3), 1.e-5, 'the weight of entry 2 is its share of the kept set')
        call assert_int(4, nelig, 'four eligible valid entries other than the committed one')
        ! a cap above the eligible count takes them all
        call top_posterior_extras(3, [0., 1., 2.], 1., [.true., .true., .true.], 1, 5, 1.e-6, nkept, inds, w, nelig)
        call assert_true(nkept == 3 .and. nelig == 2 .and. inds(2) == 2 .and. inds(3) == 3, 'a cap above the eligible count takes every eligible entry')
        ! the order is by weight, not by index
        call top_posterior_extras(5, [0., 3., 1., 2., 0.5], 1., [.true., .true., .true., .true., .true.], 1, 4, 1.e-6, nkept, inds, w, nelig)
        call assert_true(nkept == 4 .and. inds(2) == 5 .and. inds(3) == 3 .and. inds(4) == 4, 'the extras come in descending weight whatever their row order')
        ! M4: an excluded row far better than the kept set changes nothing (the normaliser is local)
        call top_posterior_extras(3, [0., 0.9, 0.901], 100., [.false., .true., .true.], 2, 2, 1.e-6, nkept, inds, w, nelig)
        call assert_true(nkept == 2 .and. inds(1) == 2 .and. inds(2) == 3, 'an excluded better row keeps the eligible extra')
        call assert_real(0.524980, w(1), 1.e-5, 'the committed entry''s weight is its conditional share')
        call assert_real(0.475020, w(2), 1.e-5, 'the extra''s weight is its conditional share')
        call top_posterior_extras(3, [5., 0.9, 0.901], 100., [.false., .true., .true.], 2, 2, 1.e-6, nkept, inds, w, nelig)
        call assert_real(0.524980, w(1), 1.e-5, 'changing an excluded row leaves the kept set''s weights')
        ! a tie keeps the earlier entries
        call top_posterior_extras(4, [0., 1., 1., 1.], 1., [.true., .true., .true., .true.], 1, 3, 1.e-6, nkept, inds, w, nelig)
        call assert_true(nkept == 3 .and. inds(2) == 2 .and. inds(3) == 3, 'equal weights keep the earlier entries')
        ! eligibility: only entry 6 eligible, so one extra at most, and it is entry 6
        mask = .false.
        mask(6) = .true.
        call top_posterior_extras(6, dists, 1., mask, 1, 3, 1.e-6, nkept, inds, w, nelig)
        call assert_int(2, nkept, 'with one eligible entry there is one extra')
        call assert_int(6, inds(2), 'and it is the eligible entry')
        call assert_int(1, nelig, 'and the occupancy is one')
        ! the committed entry itself ineligible changes nothing about its being kept first
        mask = .true.
        mask(1) = .false.
        call top_posterior_extras(6, dists, 1., mask, 1, 2, 1.e-6, nkept, inds, w, nelig)
        call assert_true(nkept == 2 .and. inds(1) == 1 .and. inds(2) == 6, 'the committed entry is kept first whatever its eligibility')
        ! the mass rule: a near-delta row at a cold temperature keeps the committed entry alone
        mask = .true.
        call top_posterior_extras(6, dists, 10., mask, 1, 3, 0.01, nkept, inds, w, nelig)
        call assert_true(nkept == 1 .and. w(1) == 1., 'at T = 10 every extra falls below 1% and is dropped: the committed entry alone')
        ! a committed entry 100 nats above the minimum: its weight underflows to zero, it is still kept first, and the
        ! particle's mass is on its extras, the weights summing to 1
        call top_posterior_extras(3, [0., 100., 2.], 1., [.true., .true., .true.], 2, 3, 0.01, nkept, inds, w, nelig)
        call assert_true(nkept == 3 .and. inds(1) == 2 .and. inds(2) == 1 .and. inds(3) == 3, 'a committed entry of no mass is kept first, its extras after it')
        call assert_true(w(1) == 0. .and. abs(sum(w(1:3)) - 1.) < 1.e-5, 'the committed entry of no mass has weight zero and the weights sum to 1')
        ! no valid distance: the committed entry alone
        call top_posterior_extras(3, [huge(1.), huge(1.), huge(1.)], 1., [.true., .true., .true.], 1, 3, 0.01, nkept, inds, w, nelig)
        call assert_true(nkept == 1 .and. nelig == 0, 'a row without a valid distance keeps the committed entry alone')
    end subroutine test_top_posterior_extras

    !> The pose posterior over a table row: T = pi wsqsum / (2 pftsz) (15.707963 for 1000 and 100); at T = 1000
    !! the row [0, 0.001, 0.002, 0.5, invalid, 0.4] gives p = [e^0, e^-1, e^-2, ~0, 0, ~0]/Z = [0.665241,
    !! 0.244728, 0.090031, 0, 0, 0] (numpy), so the mode is reference 1 with that mass, exp(H) = 2.298819
    !! and three references hold 99% of the mass; at T = 0 the posterior is uniform over the five valid
    !! distances (exp(H) = 5, k99 = 5); a row of invalid distances gives nvalid 0 and zeros
    subroutine test_posterior_row_stats()
        real, parameter :: ROW(6) = [0.0, 0.001, 0.002, 0.5, huge(1.), 0.4]
        real    :: w(6), pmax, neff, temp
        integer :: inds(6), imin, k99, nvalid, i
        logical :: l_sorted
        temp = posterior_temperature(1000.d0, 100)
        call assert_real(15.707963, temp, 1.e-4, 'posterior temperature pi wsqsum / (2 pftsz)')
        call posterior_row_stats(6, ROW, 1000., w, inds, imin, pmax, neff, k99, nvalid)
        call assert_int(5, nvalid, 'posterior: five valid distances')
        call assert_int(1, imin,   'posterior: the mode is the lowest distance')
        call assert_real(0.665241, pmax, 1.e-5, 'posterior: the mass of the mode')
        call assert_real(2.298819, neff, 1.e-4, 'posterior: exp(entropy)')
        call assert_int(3, k99, 'posterior: three references hold 99% of the mass')
        call assert_real(0.665241, w(6), 1.e-5, 'posterior: sorted ascending, the mode on top')
        call assert_int(1, inds(6), 'posterior: the mode''s reference on top')
        call assert_real(0.244728, w(5), 1.e-5, 'posterior: the second reference next')
        call assert_int(2, inds(5), 'posterior: its index')
        call assert_real(0., w(1), 1.e-7, 'posterior: the invalid distance carries no mass')
        l_sorted = .true.
        do i = 2,6
            if( w(i) < w(i-1) ) l_sorted = .false.
        end do
        call assert_true(l_sorted, 'posterior: the weights come back sorted ascending')
        call assert_real(1., sum(w), 1.e-5, 'posterior: the weights sum to one')
        call posterior_row_stats(6, ROW, 0., w, inds, imin, pmax, neff, k99, nvalid)
        call assert_real(0.2, pmax, 1.e-6, 'uniform posterior: the mode has 1/5')
        call assert_real(5.,  neff, 1.e-4, 'uniform posterior: exp(entropy) = 5')
        call assert_int(5, k99, 'uniform posterior: all five hold 99% of the mass')
        ! the tempering convention: a factor below one on the temperature heats (more entropy on the same row);
        ! at 500 the row's [0, 0.001, 0.002] weights are [1, e^-0.5, e^-1]/Z, pmax 0.506480 and exp(H) 2.773725 (numpy)
        call posterior_row_stats(6, ROW, 0.5 * 1000., w, inds, imin, pmax, neff, k99, nvalid)
        call assert_real(0.506480, pmax, 1.e-5, 'tempered posterior (factor 0.5): the mode''s mass falls')
        call assert_true(neff > 2.298819, 'a factor below one on the temperature raises the entropy')
        call assert_real(2.773725, neff, 1.e-4, 'tempered posterior (factor 0.5): exp(entropy)')
        call posterior_row_stats(3, [huge(1.), huge(1.), huge(1.)], 1000., w, inds, imin, pmax, neff, k99, nvalid)
        call assert_int(0, nvalid, 'no valid distance: nvalid 0')
        call assert_int(0, imin,   'no valid distance: no mode')
        call assert_real(0., neff, 1.e-7, 'no valid distance: exp(entropy) 0')
        call assert_int(0, k99,    'no valid distance: k99 0')
    end subroutine test_posterior_row_stats

    !> The bounded and power samplers over an array of distances draw exactly as the ones over a distance function
    !! they replaced (kept here as reference_bounded and reference_power), from the same seed: 200 random sets of 1 to
    !! 300 distances with ties, a flat set, sentinel distances, every sample size and several angular bounds and powers
    subroutine test_bounded_and_power_samplers()
        real,    allocatable :: dists(:), pvec(:), pvec2(:), cdf(:)
        integer, allocatable :: inds(:), inds2(:)
        real    :: dist1, corr1, dist2, corr2, athres, power
        integer :: iset, n, nsample, which1, which2, i, nwrong_b, nwrong_p
        call seed_rnd_fixed(SEED_TAB)
        nwrong_b = 0
        nwrong_p = 0
        do iset = 1,200
            n = 1 + int(299. * ran3())
            allocate(dists(n), pvec(n), pvec2(n), cdf(n), inds(n), inds2(n))
            do i = 1,n
                dists(i) = 10. * ran3()
            enddo
            if( n > 4 ) dists(n/2:n/2+2) = dists(1)
            if( mod(iset,10) == 0 ) dists = 3.
            if( mod(iset,13) == 0 ) dists(1:(n+1)/2) = huge(1.)
            if( mod(iset,17) == 0 ) dists = 0.
            nsample = 1 + mod(iset-1, n)
            athres  = 1. + 179. * ran3()
            power   = 0.5 + 3. * ran3()
            call seed_rnd_fixed(SEED_DRAW + iset)
            call reference_bounded(n, athres, 10., dist1, which1, pvec, inds)
            call seed_rnd_fixed(SEED_DRAW + iset)
            call sample_bounded_dists(n, dists, athres, 10., dist2, which2, pvec2, inds2)
            if( which1 /= which2 .or. dist1 /= dist2 ) nwrong_b = nwrong_b + 1
            call seed_rnd_fixed(SEED_DRAW + iset)
            call reference_power(n, power, nsample, dist1, corr1, which1, pvec, inds)
            call seed_rnd_fixed(SEED_DRAW + iset)
            call sample_power_dists(n, dists, power, nsample, dist2, corr2, which2, pvec2, inds2, cdf)
            if( which1 /= which2 .or. dist1 /= dist2 .or. corr1 /= corr2 ) nwrong_p = nwrong_p + 1
            deallocate(dists, pvec, pvec2, cdf, inds, inds2)
        enddo
        call assert_int(0, nwrong_b, 'the array bounded sampler draws exactly as the function sampler')
        call assert_int(0, nwrong_p, 'the array power sampler draws exactly as the function sampler')

    contains

        real function dist_at( i )
            integer, intent(in) :: i
            dist_at = dists(i)
        end function dist_at

        !> the bounded sampler over a distance function, as it was
        subroutine reference_bounded( n_loc, athres_ub_in, prob_athres, dist, which, pvec_sorted, sorted_inds )
            integer, intent(in)    :: n_loc
            real,    intent(in)    :: athres_ub_in, prob_athres
            real,    intent(out)   :: dist
            integer, intent(out)   :: which
            real,    intent(inout) :: pvec_sorted(:)
            integer, intent(inout) :: sorted_inds(:)
            integer :: num_lb, num_ub, pick
            real    :: athres_ub, athres_lb, sum_pvec, rnd
            athres_ub = min(prob_athres, athres_ub_in)
            athres_lb = min(athres_ub / 10., 1.)
            num_ub    = min(n_loc,max(1,int(athres_ub * real(n_loc) / 180.)))
            num_lb    = 1 + floor(athres_lb / athres_ub * num_ub)
            call reference_select(n_loc, num_ub, pvec_sorted, sorted_inds)
            rnd      = ran3()
            sum_pvec = sum(pvec_sorted(1:num_ub))
            if( sum_pvec < TINY )then
                pick  = min(num_ub, 1 + floor(real(num_ub) * rnd))
                which = sorted_inds(pick)
            else
                pvec_sorted(1:num_ub) = pvec_sorted(1:num_ub) / sum_pvec
                if( rnd > sum(pvec_sorted(1:num_lb)) )then
                    which = sorted_inds(1)
                else
                    which = sorted_inds(num_ub)
                endif
            endif
            dist = dist_at(which)
        end subroutine reference_bounded

        !> the power sampler over a distance function, as it was
        subroutine reference_power( n_loc, pw, nsmpl, dist, corr, which, pvec_sorted, sorted_inds )
            integer, intent(in)    :: n_loc, nsmpl
            real,    intent(in)    :: pw
            real,    intent(out)   :: dist, corr
            integer, intent(out)   :: which
            real,    intent(inout) :: pvec_sorted(:)
            integer, intent(inout) :: sorted_inds(:)
            real    :: cdf_loc(max(1,nsmpl)), rnd, csum
            integer :: num_ub, j, rank, pick
            num_ub = min(n_loc,max(1,nsmpl))
            call reference_select(n_loc, num_ub, pvec_sorted, sorted_inds)
            do j = 1,num_ub
                cdf_loc(j) = exp(-pvec_sorted(num_ub-j+1))
            enddo
            if( all(cdf_loc(1:num_ub) < TINY) )then
                pick  = 1
                which = sorted_inds(pick)
                dist  = pvec_sorted(pick)
                corr  = cdf_loc(num_ub)
                return
            endif
            where( cdf_loc(1:num_ub) < TINY ) cdf_loc(1:num_ub) = 0.
            do j = 2,num_ub
                cdf_loc(j) = cdf_loc(j) + cdf_loc(j-1)
            enddo
            csum = cdf_loc(num_ub)
            cdf_loc(1:num_ub) = cdf_loc(1:num_ub) / csum
            rnd = ran3()
            rnd = min(1.,max(0.,1.-rnd**pw))
            rank = 0
            do j = 1,num_ub
                if( cdf_loc(j) > rnd )then
                    rank = j
                    exit
                endif
            enddo
            if( rank == 0 ) rank = num_ub
            pick  = num_ub - rank + 1
            which = sorted_inds(pick)
            dist  = pvec_sorted(pick)
            corr  = exp(-dist)
        end subroutine reference_power

        !> the num_ub lowest distances of the function, as the samplers selected them (bounded max-heap, sort)
        subroutine reference_select( n_loc, num_ub, pvec_sorted, sorted_inds )
            integer, intent(in)    :: n_loc, num_ub
            real,    intent(inout) :: pvec_sorted(:)
            integer, intent(inout) :: sorted_inds(:)
            real    :: dist_tmp
            integer :: j
            do j = 1,num_ub
                pvec_sorted(j) = dist_at(j)
                sorted_inds(j) = j
            enddo
            do j = num_ub / 2, 1, -1
                call heap_sift_down(pvec_sorted, sorted_inds, j, num_ub)
            enddo
            do j = num_ub + 1,n_loc
                dist_tmp = dist_at(j)
                if( dist_tmp < pvec_sorted(1) )then
                    pvec_sorted(1) = dist_tmp
                    sorted_inds(1) = j
                    call heap_sift_down(pvec_sorted, sorted_inds, 1, num_ub)
                endif
            enddo
            call hpsort(pvec_sorted(1:num_ub), sorted_inds(1:num_ub))
        end subroutine reference_select

        subroutine heap_sift_down( pv, si, root_in, heap_size )
            real,    intent(inout) :: pv(:)
            integer, intent(inout) :: si(:)
            integer, intent(in)    :: root_in, heap_size
            integer :: root, child, swap_i, tmp_ind
            real    :: tmp_val
            root = root_in
            do
                child = 2 * root
                if( child > heap_size ) exit
                swap_i = root
                if( pv(swap_i) < pv(child) ) swap_i = child
                if( child + 1 <= heap_size )then
                    if( pv(swap_i) < pv(child + 1) ) swap_i = child + 1
                endif
                if( swap_i == root ) exit
                tmp_val    = pv(root)
                pv(root)   = pv(swap_i)
                pv(swap_i) = tmp_val
                tmp_ind    = si(root)
                si(root)   = si(swap_i)
                si(swap_i) = tmp_ind
                root = swap_i
            enddo
        end subroutine heap_sift_down

    end subroutine test_bounded_and_power_samplers

    !> synthetic dense rows of nptcls particles over nspace directions and nstates states: random rows, a refined
    !! shift on about one entry in ten, a seed per particle; the point group and the direction space as the
    !! assignment needs them (the weighted insertion measures its candidates' poses in the direction space)
    subroutine make_dense_rows( params, build, nspace, nstates, nptcls, rows, shifts, refined, seeds )
        class(parameters),      allocatable, target, intent(inout) :: params
        class(builder),         allocatable, target, intent(inout) :: build
        integer,                                     intent(in)    :: nspace, nstates, nptcls
        type(prob_dense_entry), allocatable,         intent(out)   :: rows(:,:)
        real,                   allocatable,         intent(out)   :: shifts(:,:,:), seeds(:,:)
        logical,                allocatable,         intent(out)   :: refined(:,:)
        integer :: nrefs, i, ri
        nrefs = nspace * nstates
        allocate(params, build)
        params%nspace      = nspace
        params%nstates     = nstates
        params%prob_athres = 10.
        params%l_doshift   = .true.
        call build%pgrpsyms%new(trim(params%pgrp))
        call build%build_eulspace(params)
        call seed_rnd_fixed(SEED_TAB)
        allocate(build%spproj_field)
        call build%spproj_field%new(nptcls, is_ptcl=.true.)
        do i = 1,nptcls
            call build%spproj_field%set_state(i, mod(i-1, nstates) + 1)
        enddo
        allocate(rows(nrefs,nptcls), shifts(2,nrefs,nptcls), refined(nrefs,nptcls), seeds(2,nptcls))
        do i = 1,nptcls
            seeds(:,i) = [ran3() - 0.5, ran3() - 0.5]
            do ri = 1,nrefs
                rows(ri,i)     = prob_dense_entry(5. * ran3(), 1 + int(36. * ran3()))
                refined(ri,i) = ran3() < 0.1
                shifts(:,ri,i) = [ran3() - 0.5, ran3() - 0.5]
            enddo
        enddo
    end subroutine make_dense_rows

    subroutine test_record_seed_shift()
        type(ptcl_ref) :: assgn
        integer        :: inpl
        write(*,'(A)') 'test_record_seed_shift'
        ! the particle-frame seed is recorded whatever the angle
        do inpl = 1, NROTS
            assgn = unrefined(inpl)
            call record_seed_shift(assgn, SEED, .true., .true.)
            call assert_true(assgn%has_sh .and. assgn%x == SEED(1) .and. assgn%y == SEED(2), &
                &'the seed is recorded as it is, at every in-plane angle')
        enddo
        ! a refined candidate keeps its own shift, a particle without seed or without shift search is left alone
        assgn        = unrefined(3)
        assgn%has_sh = .true.
        assgn%x      = 0.25
        assgn%y      = -0.75
        call record_seed_shift(assgn, SEED, .true., .true.)
        call assert_true(assgn%x == 0.25 .and. assgn%y == -0.75, 'a refined candidate keeps the shift of its search')
        assgn = unrefined(3)
        call record_seed_shift(assgn, SEED, .false., .true.)
        call assert_false(assgn%has_sh, 'no seed, nothing recorded')
        call record_seed_shift(assgn, SEED, .true., .false.)
        call assert_false(assgn%has_sh, 'no shift search, nothing recorded')
    end subroutine test_record_seed_shift

    function unrefined( inpl ) result( assgn )
        integer, intent(in) :: inpl
        type(ptcl_ref) :: assgn
        assgn%inpl = inpl
    end function unrefined

    !> The view weights (inpl_view_weights) of one-angle, flat and two-peak rows against exp(ln Z - T L_min) / sum; the
    !! committed pose kept below WMIN, an extra under it dropped, the entries summing to 1, a lone pose at 1, and the
    !! worked example (0.4, 0.4, 0.2 at equal minima; a third each when the one-angle minimum is lower by ln 2 / T)
    subroutine test_inpl_view_weights()
        integer, parameter :: NR = 128, KQ = INPL_POSTERIOR_BUDGET
        real,    parameter :: T = 2.
        real     :: rows(NR,4), dmin(4), neff(4), m(4), w(KQ), wq(4)
        real(dp) :: lnz(4), lnz_ref(4), lm(4), mref(4), pen(4)
        integer  :: inds(KQ), nent(4), k
        rows = 10.
        rows(5,1)  = 0.3 ! one angle
        rows(:,2)  = 0.0 ! flat
        rows(10,3) = 0.1 ! two peaks
        rows(70,3) = 0.1
        rows(:,4)  = 13. ! one angle, far off: under WMIN
        rows(40,4) = 3.
        pen  = 0.d0
        do k = 1,4
            call inpl_quadrature(NR, rows(:,k), T, KQ, 0.37d0, nent(k), inds, w, neff(k), lnz(k), dmin(k))
            wq(k) = sum(w(1:nent(k)))
            lnz_ref(k) = log(sum(exp(-real(T,dp) * real(rows(:,k) - minval(rows(:,k)),dp))))
            call assert_real(real(lnz_ref(k)), real(lnz(k)), 1.e-6 * max(1., abs(real(lnz_ref(k)))), 'ln Z of the row')
            call assert_real(minval(rows(:,k)), dmin(k), 0., 'the row''s minimum')
            if( k <= 3 ) call assert_real(1., sum(w(1:nent(k))), 1.e-6, 'the quadrature''s weights sum to 1')
        enddo
        call assert_int(KQ, nent(2), 'a flat row of 128 rotations fills the budget')
        ! three poses: the closed form, the committed pose (the one-angle row) kept below WMIN
        call inpl_view_weights(3, lnz(1:3), dmin(1:3), T, pen(1:3), PROB_INSERT_WMIN, m(1:3))
        lm(1:3)   = lnz_ref(1:3) - real(T,dp) * real(dmin(1:3),dp)
        mref(1:3) = exp(lm(1:3) - maxval(lm(1:3)))
        mref(1:3) = mref(1:3) / sum(mref(1:3))
        call assert_true(mref(1) < PROB_INSERT_WMIN, 'the fixture''s committed pose lies below WMIN')
        do k = 1,3
            call assert_real(real(mref(k)), m(k), 1.e-6 * real(mref(k)), 'the view weight equals exp(ln Z - T L_min) / sum')
        enddo
        call assert_true(m(1) > 0., 'the committed pose is kept below WMIN')
        call assert_real(1., sum(m(1:3)), 1.e-6, 'the view weights sum to 1')
        call assert_real(1., sum(m(1:3) * wq(1:3)), 1.e-6, 'the entries of the particle (weight x share) sum to 1')
        ! four poses: the far extra under WMIN dropped, the rest renormalised
        call inpl_view_weights(4, lnz, dmin, T, pen, PROB_INSERT_WMIN, m)
        call assert_real(0., m(4), 0., 'an extra under WMIN is dropped')
        do k = 1,3
            call assert_real(real(mref(k)), m(k), 1.e-6 * real(mref(k)), 'the kept poses renormalised over the kept set')
        enddo
        ! a lone pose
        call inpl_view_weights(1, lnz(1:1), dmin(1:1), T, pen(1:1), PROB_INSERT_WMIN, m(1:1))
        call assert_real(1., m(1), 0., 'a particle without extras: the committed pose at weight 1')
        ! the worked example: two two-angle poses and a one-angle pose at one minimum
        rows = 60.
        rows(3,1)  = 1.
        rows(50,1) = 1.
        rows(7,2)  = 1.
        rows(90,2) = 1.
        rows(20,3) = 1.
        do k = 1,3
            call inpl_quadrature(NR, rows(:,k), 5., KQ, 0.5d0, nent(k), inds, w, neff(k), lnz(k), dmin(k))
        enddo
        call inpl_view_weights(3, lnz(1:3), dmin(1:3), 5., pen(1:3), PROB_INSERT_WMIN, m(1:3))
        call assert_real(0.4, m(1), 1.e-6, 'the worked example: a two-angle pose takes 0.4')
        call assert_real(0.4, m(2), 1.e-6, 'the worked example: the other two-angle pose takes 0.4')
        call assert_real(0.2, m(3), 1.e-6, 'the worked example: the one-angle pose takes 0.2')
        dmin(3) = dmin(3) - log(2.) / 5.
        call inpl_view_weights(3, lnz(1:3), dmin(1:3), 5., pen(1:3), PROB_INSERT_WMIN, m(1:3))
        call assert_real(1./3., m(3), 1.e-6, 'equal likelihoods: the one-angle pose a third')
        call assert_real(1./3., m(1), 1.e-6, 'equal likelihoods: a two-angle pose a third')
    end subroutine test_inpl_view_weights

    !> The readout record's in-plane fields (2D's) survive the write and read of a part's record and are summed by the
    !! master's merge (add_prob_readout)
    subroutine test_inpl_readout_round_trip()
        character(len=*), parameter :: READOUT_FILE = 'tmp_eul_prob_tab_tester_readout.txt'
        type(prob_readout) :: rec, back, acc
        type(string)       :: fname
        rec%route         = PROB_READOUT_2D_DENSE
        rec%nptcls        = 10
        rec%inpl_kmax     = INPL_POSTERIOR_BUDGET
        rec%inpl_mmax     = 23
        rec%inpl_nptcls   = 9_int64
        rec%inpl_npose    = 70_int64
        rec%inpl_nsingle  = 3_int64
        rec%inpl_neff_sum = 12.5d0
        fname = READOUT_FILE
        call write_prob_readout(rec, fname)
        call read_prob_readout(back, fname)
        call del_file(READOUT_FILE)
        call assert_true(back%inpl_kmax == rec%inpl_kmax .and. back%inpl_mmax == rec%inpl_mmax .and. &
            &back%inpl_nptcls == rec%inpl_nptcls .and. back%inpl_npose == rec%inpl_npose .and. &
            &back%inpl_nsingle == rec%inpl_nsingle .and. back%inpl_neff_sum == rec%inpl_neff_sum, &
            &'the in-plane fields survive the part''s record')
        call add_prob_readout(acc, back)
        call add_prob_readout(acc, rec)
        call assert_true(acc%inpl_nptcls == 18_int64 .and. acc%inpl_npose == 140_int64 .and. acc%inpl_nsingle == 6_int64 &
            &.and. acc%inpl_neff_sum == 25.d0 .and. acc%inpl_kmax == INPL_POSTERIOR_BUDGET .and. &
            &acc%inpl_mmax == 23, 'the master sums the parts'' in-plane fields')
        call fname%kill
    end subroutine test_inpl_readout_round_trip

    !> The 3D insertion line: the table's poses per particle and the committed weight's share as POSES INSERTED, and
    !! no in-plane line (3D inserts each pose at its own angle)
    subroutine test_insert_report()
        type(prob_readout) :: rec
        character(len=512) :: line
        integer            :: saved_log, u, ios
        logical            :: inserted, inplane
        write(*,'(A)') 'test_insert_report'
        rec%route       = PROB_READOUT_3D_DENSE
        rec%nptcls      = 4
        rec%kmax        = 3
        rec%l_extras    = .true.
        rec%ins_nptcls  = 4
        rec%ins_npose   = 8
        rec%ins_wc_sum  = 3.d0
        saved_log = logfhandle
        open(newunit=u, status='scratch', action='readwrite')
        logfhandle = u
        call report_prob_readout(rec, 1.)
        logfhandle = saved_log
        rewind(u)
        inserted = .false.
        inplane  = .false.
        do
            read(u,'(A)',iostat=ios) line
            if( ios /= 0 ) exit
            if( index(line, 'POSES INSERTED') > 0 ) inserted = index(line, '3.00 per particle, 75% of the weight') > 0
            if( index(line, 'IN-PLANE ANGLES') > 0 ) inplane = .true.
        enddo
        close(u)
        call assert_true(inserted, 'the 3D insertion reports its poses and the committed weight''s share')
        call assert_true(.not. inplane, 'the 3D insertion reports no in-plane angles')
    end subroutine test_insert_report

end module simple_eul_prob_tab_tester
