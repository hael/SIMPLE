!@descr: unit test routines for the reconstruct3D strategy selection (simple_rec3D_strategy)
! Pins the parameter defaults the reconstruction relies on (maxits_rec=2, rtol<=0), the dynamic type the
! factory returns for every branch (shared memory, the distributed master for nparts > 1, a worker part) and
! the worker's entries of the weighted insertion (topk > 1).
submodule (simple_rec3D_strategy) simple_rec3D_strategy_tester
use simple_reconstructor,      only: reconstructor, REC_LAMBDA
use simple_rec3D_exec,         only: rec_extra_entries, accumulate_rec_extras
use simple_eul_prob_tab_utils, only: prob_insert_poses
use simple_type_defs,          only: CTFFLAG_NO
use simple_rnd,                only: seed_rnd_fixed
use simple_test_utils
implicit none

integer, parameter :: KIND_INMEM = 1, KIND_DISTR = 2, KIND_OTHER = 0

contains

    module subroutine run_all_rec3D_strategy_tests()
        write(*,'(A)') '**** running all rec3D_strategy tests ****'
        call test_defaults()
        call test_factory_branches()
        call test_rec_extra_entries()
    end subroutine run_all_rec3D_strategy_tests

    !> The PCG worker's weighted insertion: the extra poses as entries after the committed ones, each from its
    !! particle's observation. The arrays a selection gives accumulate as the selection does; extras at the committed
    !! pose with weights summing to one reproduce the plain accumulation, in one batch and in two; an extra moved off
    !! the committed pose changes it
    subroutine test_rec_extra_entries()
        integer,         parameter   :: NP   = 4, BOX = 32
        real,            parameter   :: SMPD = 2.
        complex,         allocatable :: planes(:,:,:), y_x(:,:,:), b(:,:,:), b0(:,:,:), b2(:,:,:)
        real,            allocatable :: d(:,:,:), d0(:,:,:), d2(:,:,:), wts(:), rotmats(:,:,:), shifts(:,:)
        integer,         allocatable :: xptcl(:), xfirst(:)
        type(ctfparams), allocatable :: ctfparms(:)
        type(reconstructor)     :: op
        type(oris)              :: sel
        type(ori)               :: o
        type(ctfparams)         :: ctfp
        type(prob_insert_poses) :: extra
        integer                 :: pinds(NP), lims2(2,2), i, h, k
        write(*,'(A)') 'test_rec_extra_entries'
        call seed_rnd_fixed(20261103)
        pinds        = [11, 12, 13, 14]
        ctfp%ctfflag = CTFFLAG_NO
        ctfp%smpd    = SMPD
        call sel%new(NP, .true.)
        call o%new(.true.)
        do i = 1, NP
            call o%set_euler([30.*real(i), 40. + 10.*real(i), 15.*real(i)])
            call o%set_ctfvars(ctfp)
            call o%set_shift([0.5*real(i), -0.3*real(i)])
            call sel%set_ori(i, o)
        enddo
        call op%new(BOX, SMPD, REC_LAMBDA)
        lims2 = op%get_lims2()
        allocate(planes(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2), NP))
        do i = 1, NP
            do k = lims2(2,1), lims2(2,2)
                do h = lims2(1,1), lims2(1,2)
                    planes(h,k,i) = cmplx(ran3() - 0.5, ran3() - 0.5)
                enddo
            enddo
        enddo
        call op%kill
        ! the plain accumulation, from the selection and from its arrays
        call accumulate_plain(b0, d0)
        call selection_arrays
        call accumulate_entries([NP, NP], b, d)
        call assert_true(all(b == b0) .and. all(d == d0), 'the selection''s arrays accumulate as the selection')
        ! particle 12: one extra at its committed pose (0.6 / 0.4); 14: two (0.5 / 0.3 / 0.2); 11 and 13 none
        extra%nptcls = NP
        extra%npose  = 3
        allocate(extra%loc(maxval(pinds)), extra%nextra(NP), extra%first(NP), source=0)
        allocate(extra%wc(NP), source=1.)
        allocate(extra%euler(3,3), extra%shift(2,3), extra%w(3), source=0.)
        extra%loc(pinds) = [1, 2, 3, 4]
        extra%first      = [1, 1, 2, 2]
        extra%nextra     = [0, 1, 0, 2]
        extra%wc         = [1., 0.6, 1., 0.5]
        extra%w          = [0.4, 0.3, 0.2]
        call sel%get_ori(2, o)
        extra%euler(:,1) = o%get_euler()
        extra%shift(:,1) = o%get_2Dshift()
        call sel%get_ori(4, o)
        extra%euler(:,2) = o%get_euler()
        extra%euler(:,3) = o%get_euler()
        extra%shift(:,2) = o%get_2Dshift()
        extra%shift(:,3) = o%get_2Dshift()
        call rec_extra_entries(pinds, [(1., i = 1, NP)], extra, 1., rotmats, ctfparms, shifts, wts, xptcl, xfirst)
        call assert_int(NP + 3, size(rotmats,3), 'one entry per committed and per extra pose')
        call assert_true(all(rotmats(:,:,NP+1) == rotmats(:,:,2)) .and. all(shifts(:,NP+1) == shifts(:,2)), &
            &'an extra at the committed pose has the committed rotation and shift')
        call assert_true(all(xptcl == [2, 4, 4]) .and. all(xfirst == [1, 1, 2, 2, 4]), 'the extras follow in particle order')
        call assert_true(all(abs(wts - [1., 0.6, 1., 0.5, 0.4, 0.3, 0.2]) < 1.e-6), 'the entries carry the poses'' weights')
        allocate(y_x(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2), 3))
        call accumulate_entries([1, NP], b, d)
        call assert_true(maxval(abs(b - b0)) <= 1.e-4 * maxval(abs(b0)), 'extras at the committed pose reproduce the plain right-hand side')
        call assert_true(maxval(abs(d - d0)) <= 1.e-4 * maxval(abs(d0)), 'extras at the committed pose reproduce the plain density')
        call accumulate_entries([2, NP], b2, d2)
        call assert_true(maxval(abs(b2 - b)) <= 1.e-5 * maxval(abs(b)) .and. maxval(abs(d2 - d)) <= 1.e-5 * maxval(abs(d)),&
            &'two batches accumulate as one')
        ! an extra moved off the committed pose enters at its own pose
        extra%euler(:,3) = extra%euler(:,3) + [20., 15., 0.]
        call selection_arrays
        call rec_extra_entries(pinds, [(1., i = 1, NP)], extra, 1., rotmats, ctfparms, shifts, wts, xptcl, xfirst)
        call accumulate_entries([1, NP], b2, d2)
        call assert_true(maxval(abs(b2 - b)) > 1.e-3 * maxval(abs(b)), 'an extra pose of its own changes the right-hand side')
        call o%kill
        call sel%kill
        call extra%kill

    contains

        !> the committed poses of the selection as arrays, the values prep_particles takes from it
        subroutine selection_arrays
            type(ori) :: e
            integer   :: j
            if( allocated(rotmats) ) deallocate(rotmats, shifts, ctfparms)
            allocate(rotmats(3,3,NP), shifts(2,NP), ctfparms(NP))
            call e%new(.false.)
            do j = 1, NP
                call sel%get_ori(j, e)
                rotmats(:,:,j) = e%get_mat()
                ctfparms(j)    = e%get_ctfvars()
                shifts(:,j)    = e%get_2Dshift()
            enddo
            call e%kill
            if( allocated(wts) ) deallocate(wts)
            allocate(wts(NP), source=1.)
        end subroutine selection_arrays

        subroutine accumulate_plain( bp, dp_ )
            complex, allocatable, intent(out) :: bp(:,:,:)
            real,    allocatable, intent(out) :: dp_(:,:,:)
            call op%new(BOX, SMPD, REC_LAMBDA)
            call op%prep_particles(sel, use_ctf=.true.)
            call op%begin_accum
            call op%accumulate_batch(planes, NP, 1)
            call op%get_raw_accum(bp, dp_)
            call op%kill
        end subroutine accumulate_plain

        !> the committed and the extra entries in batches of the given size (bsz(1)) over the NP particles
        subroutine accumulate_entries( bsz, be, de )
            integer,              intent(in)  :: bsz(2)
            complex, allocatable, intent(out) :: be(:,:,:)
            real,    allocatable, intent(out) :: de(:,:,:)
            integer :: ib, ie
            call op%new(BOX, SMPD, REC_LAMBDA)
            call op%set_particles(rotmats, ctfparms, shifts, .true., weights=wts)
            call op%begin_accum
            do ib = 1, bsz(2), bsz(1)
                ie = min(bsz(2), ib + bsz(1) - 1)
                call op%accumulate_batch(planes(:,:,ib:ie), ie - ib + 1, ib)
                if( allocated(xfirst) ) call accumulate_rec_extras(op, planes(:,:,ib:ie), [ib, ie], NP, xptcl, xfirst, y_x)
            enddo
            call op%get_raw_accum(be, de)
            call op%kill
        end subroutine accumulate_entries

    end subroutine test_rec_extra_entries

    !> the dynamic type of a strategy as a small integer
    integer function strategy_kind( strategy )
        class(rec3D_strategy), intent(in) :: strategy
        select type(strategy)
            type is(rec3D_inmem_strategy)
                strategy_kind = KIND_INMEM
            type is(rec3D_distr_strategy)
                strategy_kind = KIND_DISTR
            class default
                strategy_kind = KIND_OTHER
        end select
    end function strategy_kind

    subroutine test_defaults()
        type(parameters) :: params
        write(*,'(A)') 'test_defaults'
        call assert_int(2, params%maxits_rec, 'maxits_rec defaults to 2')
        call assert_true(params%rtol <= 0., 'rtol defaults to <= 0 (exactly maxits_rec iterations)')
    end subroutine test_defaults

    subroutine test_factory_branches()
        class(rec3D_strategy), allocatable :: strategy
        type(cmdline) :: cline
        write(*,'(A)') 'test_factory_branches'
        ! bare command line: shared memory
        strategy = create_rec3D_strategy(cline)
        call assert_int(KIND_INMEM, strategy_kind(strategy), 'default is the in-memory strategy')
        deallocate(strategy)
        ! nparts > 1 without part: the distributed master
        call cline%set('nparts', 2)
        strategy = create_rec3D_strategy(cline)
        call assert_int(KIND_DISTR, strategy_kind(strategy), 'nparts > 1 is the distributed strategy')
        deallocate(strategy)
        ! nparts = 1: stays in memory
        call cline%set('nparts', 1)
        strategy = create_rec3D_strategy(cline)
        call assert_int(KIND_INMEM, strategy_kind(strategy), 'nparts = 1 stays the in-memory strategy')
        deallocate(strategy)
        ! a worker part
        call cline%set('nparts', 2)
        call cline%set('part', 2)
        strategy = create_rec3D_strategy(cline)
        call assert_int(KIND_INMEM, strategy_kind(strategy), 'a worker part runs the in-memory strategy')
        deallocate(strategy)
        call cline%kill
    end subroutine test_factory_branches

end submodule simple_rec3D_strategy_tester
