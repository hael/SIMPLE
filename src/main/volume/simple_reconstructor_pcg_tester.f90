!@descr: unit tests of the PCG reconstructor's batch walk and accumulators (simple_reconstructor_pcg)
! The walk (accumulate_walk) gives the per-particle loop's right-hand side and density word for word for every range
! geometry, chunk cut, point group and team, and the same batch in reverse order does not (the planted control); the
! walk and the loop are the complete accumulation (every row walked whole), also where rounding decides a slab;
! begin_accum leaves zeros word for word at any team; an operator that only accumulates makes no work image.
submodule (simple_reconstructor_pcg) simple_reconstructor_pcg_tester
use, intrinsic :: iso_fortran_env, only: int32
use simple_test_utils
implicit none

integer,          parameter :: TW_BOXES(2) = [16, 32]
integer,          parameter :: TW_NP       = 20          ! particles: chunks cut at several places
integer,          parameter :: TW_ZERO     = 5           ! a particle of weight zero: its samples are empty
integer,          parameter :: TW_CUT      = 7           ! the batch given in two calls
integer,          parameter :: TW_TEAMS(2) = [1, 4]
character(len=2), parameter :: TW_PGRPS(2) = ['c1', 'd2']
integer,          parameter :: TW_SEED     = 4711
real,             parameter :: TW_SMPD     = 2.0

contains

    module subroutine run_all_reconstructor_pcg_tests()
        write(*,'(A)') '**** running all PCG reconstructor tests ****'
        write(*,'(A)') 'test_walk_identity'
        call test_walk_identity()
        write(*,'(A)') 'test_complete_accumulation'
        call test_complete_accumulation()
        write(*,'(A)') 'test_walk_planted_reverse'
        call test_walk_planted_reverse()
        write(*,'(A)') 'test_zeroed_accumulators'
        call test_zeroed_accumulators()
        write(*,'(A)') 'test_no_work_image'
        call test_no_work_image()
        write(*,'(A)') 'test_raw_half_reductions'
        call test_raw_half_reductions()
    end subroutine run_all_reconstructor_pcg_tests

    !> the walk against the per-particle loop on a second operator, word for word: forced ranges along both indices,
    !! chunks of 1 to all particles, the rule with its own and set range counts, two calls; boxes 16 and 32 (wrapping
    !! windows), c1 and d2, CTF on and off, weights and a noise spectrum, teams of one and four
    subroutine test_walk_identity()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        class(reconstructor_pcg), allocatable :: ref, op
        type(oris)           :: os
        type(sym)            :: se
        complex, allocatable :: y(:,:,:), bref(:,:,:)
        real,    allocatable :: w(:), isig2(:), dref(:,:,:)
        integer, allocatable :: bounds(:)
        character(len=200)   :: msg
        integer              :: ibx, ipg, ictf, it, idx, il, nthr_prev, n, lo, nr, ich, idxu, nru
        integer              :: chunks(4)
        logical              :: l_ctf
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(ref, op)
        chunks = [1, 3, 7, TW_NP]
        do ibx = 1,size(TW_BOXES)
            do ipg = 1,size(TW_PGRPS)
                call se%new(TW_PGRPS(ipg))
                do ictf = 1,2
                    l_ctf = ictf == 1
                    call make_particles(TW_BOXES(ibx), l_ctf, ref, os, y, w, isig2)
                    call ref%set_sym(se)
                    !$ call omp_set_num_threads(1)
                    call ref%begin_accum
                    call ref%accumulate_batch(y, TW_NP, 1, nranges=0)
                    call ref%get_raw_accum(bref, dref)
                    call op%new(TW_BOXES(ibx), TW_SMPD)
                    call op%set_sym(se)
                    call op%prep_particles(os, use_ctf=l_ctf, inv_sig2=isig2, weights=w)
                    n  = op%wlims(2) - op%wlims(1) + 1
                    lo = op%wlims(1)
                    do it = 1,size(TW_TEAMS)
                        !$ call omp_set_num_threads(TW_TEAMS(it))
                        do idx = 2,3
                            do il = 1,6
                                select case(il)
                                    case(1)
                                        bounds = [lo, lo + n]
                                    case(2)
                                        bounds = equal_ranges(lo, n, 3)
                                    case(3)
                                        bounds = equal_ranges(lo, n, n)
                                    case(4)
                                        ! one layer at either end, the dense middle in one range
                                        bounds = [lo, lo + 1, lo + 2, lo + n/2, lo + n - 1, lo + n]
                                    case(5)
                                        ! one-layer ranges in the dense middle
                                        bounds = [lo, lo + n/2 - 1, lo + n/2, lo + n/2 + 1, lo + n]
                                    case DEFAULT
                                        ! two-layer ranges at the ends, where windows wrap
                                        bounds = [lo, lo + 2, lo + 4, lo + n - 4, lo + n - 2, lo + n]
                                end select
                                ich = chunks(mod(il - 1, size(chunks)) + 1)
                                call op%begin_accum
                                call op%accumulate_walk(y, TW_NP, 1, idx_force=idx, bounds_force=bounds, chunk_max=ich)
                                write(msg,'(a,a,a,l1,6(a,i0))') 'walk = per-particle loop word for word: ', TW_PGRPS(ipg),&
                                    &' ctf ', l_ctf, ' box ', TW_BOXES(ibx), ' index ', idx, ' layout ', il, ' ranges ',&
                                    &size(bounds) - 1, ' chunk ', ich, ' team ', TW_TEAMS(it)
                                call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                            enddo
                        enddo
                        ! the rule: its own range count, one range, three ranges
                        do nr = -1,3,2
                            call op%begin_accum
                            if( nr < 0 )then
                                call op%accumulate_batch(y, TW_NP, 1, ranges_used=nru, index_used=idxu)
                            else
                                call op%accumulate_batch(y, TW_NP, 1, nranges=max(1, nr), ranges_used=nru, index_used=idxu)
                            endif
                            write(msg,'(a,a,a,l1,4(a,i0))') 'the rule = per-particle loop word for word: ', TW_PGRPS(ipg),&
                                &' ctf ', l_ctf, ' box ', TW_BOXES(ibx), ' ranges ', nru, ' index ', idxu, ' team ',&
                                &TW_TEAMS(it)
                            call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                            call assert_true(idxu == 2 .or. idxu == 3, 'the rule reports a lattice index')
                        enddo
                        ! the batch in two calls
                        call op%begin_accum
                        call op%accumulate_batch(y(:,:,1:TW_CUT), TW_CUT, 1)
                        call op%accumulate_batch(y(:,:,TW_CUT+1:), TW_NP - TW_CUT, TW_CUT + 1)
                        write(msg,'(a,a,a,l1,2(a,i0))') 'two calls = per-particle loop word for word: ', TW_PGRPS(ipg),&
                            &' ctf ', l_ctf, ' box ', TW_BOXES(ibx), ' team ', TW_TEAMS(it)
                        call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                        ! the rule per chunk of three: the index may change from chunk to chunk
                        call op%begin_accum
                        call op%accumulate_walk(y, TW_NP, 1, nranges=3, chunk_max=3)
                        call assert_true(differing_words(op, bref, dref) == 0_int64, 'the rule per chunk of three: word for word')
                    enddo
                    !$ call omp_set_num_threads(nthr_prev)
                    call op%kill
                    call ref%kill
                    call os%kill
                enddo
                call se%kill
            enddo
        enddo
        deallocate(ref, op)
    end subroutine test_walk_identity

    !> the per-particle loop and the walk are the complete accumulation (accumulate_fullrow) word for word: rotations
    !! where rounding decides a window's slab or range (rounding_rotation), Euler angles on 90-degree grids (in-plane
    !! angles of 180 degrees among them) and random ones; c1, c4 and d2, teams of one and four
    subroutine test_complete_accumulation()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer,          parameter :: BX = 32
        character(len=2), parameter :: PGRPS(3) = ['c1', 'c4', 'd2']
        character(len=8), parameter :: KINDS(3) = ['rounding', 'grid    ', 'random  ']
        class(reconstructor_pcg), allocatable :: ref, op
        type(oris)           :: os
        type(ori)            :: o
        type(sym)            :: se
        complex, allocatable :: y(:,:,:), bref(:,:,:)
        real,    allocatable :: w(:), isig2(:), dref(:,:,:)
        character(len=200)   :: msg
        real                 :: rot(3,3), e3
        integer              :: i, ipg, ik, it, idx, n, lo, nthr_prev, nr
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(ref, op)
        call o%new(.true.)
        do ipg = 1,size(PGRPS)
            call se%new(PGRPS(ipg))
            do ik = 1,size(KINDS)
                call make_particles(BX, .true., ref, os, y, w, isig2)
                call op%new(BX, TW_SMPD)
                call op%prep_particles(os, use_ctf=.true., inv_sig2=isig2, weights=w)
                lo = op%wlims(1)
                n  = op%wlims(2) - lo + 1
                if( ik < 3 )then
                    do i = 1,TW_NP
                        if( ik == 1 )then
                            rot = rounding_rotation(op, i)
                        else
                            e3 = 90. * real(mod(i / 4, 4))
                            if( mod(i, 2) == 0 ) e3 = 180.
                            call o%set_euler([90. * real(mod(i, 4)), 9. * real(i), e3])
                            rot = o%get_mat()
                        endif
                        ref%rotmats(:,:,i) = rot
                        op%rotmats(:,:,i)  = rot
                    enddo
                endif
                call ref%set_sym(se)
                call op%set_sym(se)
                !$ call omp_set_num_threads(1)
                call ref%begin_accum
                call accumulate_fullrow(ref, y, TW_NP, 1)
                call ref%get_raw_accum(bref, dref)
                do it = 1,size(TW_TEAMS)
                    !$ call omp_set_num_threads(TW_TEAMS(it))
                    call op%begin_accum
                    call op%accumulate_batch(y, TW_NP, 1, nranges=0)
                    write(msg,'(5a,i0)') 'per-particle loop = complete accumulation word for word: ', trim(KINDS(ik)),&
                        &' ', PGRPS(ipg), ' team ', TW_TEAMS(it)
                    call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                    do idx = 2,3
                        do nr = 1,3
                            call op%begin_accum
                            select case(nr)
                                case(1)
                                    call op%accumulate_walk(y, TW_NP, 1, idx_force=idx, bounds_force=equal_ranges(lo, n, n))
                                case(2)
                                    call op%accumulate_walk(y, TW_NP, 1, idx_force=idx,&
                                        &bounds_force=equal_ranges(lo, n, 5), chunk_max=3)
                                case DEFAULT
                                    call op%accumulate_walk(y, TW_NP, 1, idx_force=idx, bounds_force=[lo, lo + 24,&
                                        &lo + 25, lo + 26, lo + n])
                            end select
                            write(msg,'(4a,3(a,i0))') 'walk = complete accumulation word for word: ', trim(KINDS(ik)),&
                                &' ', PGRPS(ipg), ' index ', idx, ' layout ', nr, ' team ', TW_TEAMS(it)
                            call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                        enddo
                    enddo
                    call op%begin_accum
                    call op%accumulate_batch(y, TW_NP, 1)
                    write(msg,'(5a,i0)') 'the rule = complete accumulation word for word: ', trim(KINDS(ik)), ' ',&
                        &PGRPS(ipg), ' team ', TW_TEAMS(it)
                    call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                enddo
                !$ call omp_set_num_threads(nthr_prev)
                call op%kill
                call ref%kill
                call os%kill
            enddo
            call se%kill
        enddo
        call o%kill
        deallocate(ref, op)
    end subroutine test_complete_accumulation

    !> the planted control: the same particles in reverse order, walked with the same ranges, differ from the
    !! per-particle loop in forward order (the comparison sees the order of the sums), and equal it in reverse order
    subroutine test_walk_planted_reverse()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer, parameter :: BX = 32
        class(reconstructor_pcg), allocatable :: ref, rev
        type(oris)           :: os, osr
        type(ori)            :: o
        type(sym)            :: se
        complex, allocatable :: y(:,:,:), bref(:,:,:), brev(:,:,:)
        real,    allocatable :: w(:), isig2(:), dref(:,:,:), drev(:,:,:)
        integer              :: i, n, lo, nthr_prev
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(ref, rev)
        call se%new('d2')
        call make_particles(BX, .true., ref, os, y, w, isig2)
        call ref%set_sym(se)
        !$ call omp_set_num_threads(1)
        call ref%begin_accum
        call ref%accumulate_batch(y, TW_NP, 1, nranges=0)
        call ref%get_raw_accum(bref, dref)
        call osr%new(TW_NP, .true.)
        call o%new(.true.)
        do i = 1,TW_NP
            call os%get_ori(TW_NP - i + 1, o)
            call osr%set_ori(i, o)
        enddo
        call rev%new(BX, TW_SMPD)
        call rev%set_sym(se)
        call rev%prep_particles(osr, use_ctf=.true., inv_sig2=isig2, weights=w(TW_NP:1:-1))
        n  = rev%wlims(2) - rev%wlims(1) + 1
        lo = rev%wlims(1)
        !$ call omp_set_num_threads(4)
        call rev%begin_accum
        call rev%accumulate_walk(y(:,:,TW_NP:1:-1), TW_NP, 1, idx_force=3, bounds_force=equal_ranges(lo, n, 4))
        call assert_true(differing_words(rev, bref, dref) > 0_int64, 'planted control: the batch in reverse differs')
        call rev%get_raw_accum(brev, drev)
        call rev%begin_accum
        call rev%accumulate_batch(y(:,:,TW_NP:1:-1), TW_NP, 1, nranges=0)
        call assert_true(differing_words(rev, brev, drev) == 0_int64, 'the reverse walk = the reverse per-particle loop')
        !$ call omp_set_num_threads(nthr_prev)
        call o%kill
        call osr%kill
        call os%kill
        call se%kill
        call ref%kill
        call rev%kill
        deallocate(ref, rev)
    end subroutine test_walk_planted_reverse

    !> begin_accum zeroes both accumulators, word for word, at one thread and at a team of four, also after a batch
    subroutine test_zeroed_accumulators()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        class(reconstructor_pcg), allocatable :: op
        type(oris)           :: os
        complex, allocatable :: y(:,:,:)
        real,    allocatable :: w(:), isig2(:)
        integer              :: it, nthr_prev
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(op)
        call make_particles(32, .true., op, os, y, w, isig2)
        do it = 1,size(TW_TEAMS)
            !$ call omp_set_num_threads(TW_TEAMS(it))
            call op%begin_accum
            call assert_true(nonzero_words(op) == 0_int64, 'begin_accum leaves zeros word for word')
            call op%accumulate_batch(y, TW_NP, 1)
            call assert_true(nonzero_words(op) > 0_int64, 'a batch adds to the accumulators')
            call op%begin_accum
            call assert_true(nonzero_words(op) == 0_int64, 'begin_accum after a batch leaves zeros word for word')
        enddo
        !$ call omp_set_num_threads(nthr_prev)
        call op%kill
        call os%kill
        deallocate(op)
    end subroutine test_zeroed_accumulators

    !> an operator that prepares, accumulates and writes its raw accumulators makes no work image; end_accum does
    subroutine test_no_work_image()
        class(reconstructor_pcg), allocatable :: op
        type(oris)           :: os
        type(string)         :: fname
        complex, allocatable :: y(:,:,:)
        real,    allocatable :: w(:), isig2(:)
        allocate(op)
        call make_particles(32, .true., op, os, y, w, isig2)
        call assert_true(.not. op%wimg_exists, 'prep_particles makes no work image')
        call op%begin_accum
        call op%accumulate_batch(y, TW_NP, 1)
        fname = 'reconstructor_pcg_tester_raw.bin'
        call op%write_raw_accum(fname, 1, 0, 1, 1, TW_NP, 'reconstructor_pcg_tester')
        call assert_true(.not. op%wimg_exists, 'no work image after the batch and the raw write')
        call op%end_accum(.false.)
        call assert_true(op%wimg_exists, 'end_accum makes the work image it transforms with')
        call del_file(fname)
        call fname%kill
        call op%kill
        call os%kill
        deallocate(op)
    end subroutine test_no_work_image

    !> Two readers stream distinct halves concurrently, summing their parts in order on separate units.
    subroutine test_raw_half_reductions()
        integer,          parameter :: BOX = 8, NPARTS = 2
        character(len=*), parameter :: PROVENANCE = 'reconstructor_pcg_tester'
        character(len=4), parameter :: HALVES(2) = ['even', 'odd ']
        class(reconstructor_pcg), allocatable :: source, even, odd
        type(string) :: fnames(NPARTS,2)
        complex      :: rhs
        integer      :: half, part, repeat, counts(NPARTS,2)
        allocate(source, even, odd)
        call source%new(BOX, TW_SMPD)
        call source%begin_reduction
        do half = 1, 2
            do part = 1, NPARTS
                fnames(part,half) = string('tmp_pcg_raw_')//trim(HALVES(half))//'_'//int2str(part)//'.bin'
                rhs = cmplx(half * part, -half * part)
                source%b_work(0,0,0) = rhs
                source%acc_work(0,0,0) = 2. * real(rhs)
                call source%write_raw_accum(fnames(part,half), 1, half-1, part, NPARTS, half, PROVENANCE)
            enddo
        enddo
        call source%kill
        call even%new(BOX, TW_SMPD)
        call odd%new(BOX, TW_SMPD)
        do repeat = 1, 16
            call even%begin_reduction
            call odd%begin_reduction
            !$omp parallel sections num_threads(2) default(shared) private(part)
            !$omp section
            do part = 1, NPARTS
                call even%add_raw_accum(fnames(part,1), 1, 0, part, NPARTS, PROVENANCE, counts(part,1))
            enddo
            !$omp section
            do part = 1, NPARTS
                call odd%add_raw_accum(fnames(part,2), 1, 1, part, NPARTS, PROVENANCE, counts(part,2))
            enddo
            !$omp end parallel sections
            call assert_true(all(counts(:,1) == 1) .and. all(counts(:,2) == 2), 'concurrent reads keep the part counts by half')
            call assert_true(even%b_work(0,0,0) == cmplx(3.,-3.) .and. even%acc_work(0,0,0) == 6., &
                &'concurrent reduction sums the even half RHS and density')
            call assert_true(odd%b_work(0,0,0) == cmplx(6.,-6.) .and. odd%acc_work(0,0,0) == 12., &
                &'concurrent reduction sums the odd half RHS and density')
        enddo
        do half = 1, 2
            do part = 1, NPARTS
                call del_file(fnames(part,half))
            enddo
        enddo
        call even%kill
        call odd%kill
    end subroutine test_raw_half_reductions

    ! ---- helpers ----

    !> TW_NP particles at box bx, prepared on op: random orientations, shifts and defocus, one weight each (one of
    !! them zero), a noise spectrum, random planes on the operator's limits
    subroutine make_particles( bx, l_ctf, op, os, y, w, isig2 )
        integer,                  intent(in)    :: bx
        logical,                  intent(in)    :: l_ctf
        class(reconstructor_pcg), intent(inout) :: op
        type(oris),               intent(inout) :: os
        complex, allocatable,     intent(out)   :: y(:,:,:)
        real,    allocatable,     intent(out)   :: w(:), isig2(:)
        type(ori)        :: o
        type(ctfparams)  :: cp
        real, allocatable :: re(:,:), im(:,:)
        real             :: r(6)
        integer          :: i, s
        call set_fixed_seed(TW_SEED + bx)
        call op%new(bx, TW_SMPD)
        allocate(y(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2), TW_NP))
        allocate(re(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2)))
        allocate(im(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2)))
        allocate(w(TW_NP), isig2(0:op%lims2(1,2)))
        call os%new(TW_NP, .true.)
        call o%new(.true.)
        cp%smpd  = TW_SMPD
        cp%kv    = 300.
        cp%cs    = 2.7
        cp%fraca = 0.1
        do i = 1,TW_NP
            call random_number(r)
            call o%set_euler([360. * r(1), rad2deg(acos(2. * r(2) - 1.)), 360. * r(3)])
            cp%dfx    = 0.8 + 2. * r(4)
            cp%dfy    = cp%dfx + 0.2 * r(5)
            cp%angast = 180. * r(6)
            call o%set_ctfvars(cp)
            call random_number(r(1:2))
            call o%set_shift(4. * r(1:2) - 2.)
            call os%set_ori(i, o)
            call random_number(re)
            call random_number(im)
            y(:,:,i) = cmplx(re - 0.5, im - 0.5)
        enddo
        call random_number(w)
        w = w + 0.5
        w(TW_ZERO) = 0.
        do s = 0,op%lims2(1,2)
            isig2(s) = 1. / (1. + 0.15 * real(s))
        enddo
        call op%prep_particles(os, use_ctf=l_ctf, inv_sig2=isig2, weights=w)
        call o%kill
        deallocate(re, im)
    end subroutine make_particles

    !> particle i's rotation where rounding decides a window's slab or range: in row h a slab threshold of the third index
    !! or a range threshold of the second far from the centre with a tiny slope (an in-plane angle of 180 degrees in
    !! single precision gives one; columns of norm at most one keep every point on the lattice), or axis-aligned
    function rounding_rotation( op, i ) result( rot )
        class(reconstructor_pcg), intent(in) :: op
        integer,                  intent(in) :: i
        real    :: rot(3,3)
        integer :: h, lo
        lo  = op%wlims(1)
        h   = 12 + mod(i, 4)
        rot = reshape([0.2, 0.9, 0.1, 0.1, 0.3, 0.9, 0., 0., 0.4], [3,3])
        select case(mod(i, 4))
            case(0)
                ! a slab threshold of the third index (first plane slo, nint at slo + 0.5) in row h
                rot(1,3) = (real(lo + 3 * (14 + mod(i, 4)) + op%iwinsz) - 0.5) / real(op%padf * h)
                rot(2,3) = 1.e-7 * real(1 + mod(i, 3))
            case(1)
                rot(1,3) = (real(lo + 3 * (16 + mod(i, 3)) + op%iwinsz) - 0.5) / real(op%padf * h)
                rot(2,3) = -8.742278e-8
            case(2)
                ! a range threshold of the second index in row h
                rot(1,2) = (real(lo + 24 + i) - 0.5) / real(op%padf * h)
                rot(2,2) = 1.e-7
                rot(1,3) = 0.3
                rot(2,3) = 0.2
            case DEFAULT
                ! axis-aligned: no slope along either index
                rot = 0.
                rot(1,1) = 1.
                rot(2,2) = 1.
                rot(3,3) = 1.
                if( mod(i, 8) == 3 )then
                    rot = 0.
                    rot(3,1) = 1.
                    rot(1,2) = 1.
                    rot(2,3) = 1.
                endif
        end select
    end function rounding_rotation

    !> the complete accumulation of particles ifrom to ifrom + nb - 1 into op's open accumulators, serially and from the
    !! public scatter routines: every row walked whole with the per-particle loop's exact tests, the windows of even
    !! slabs, of odd slabs, then the wrapping ones, per particle and symmetry copy (the loop's order per element)
    subroutine accumulate_fullrow( op, y, nb, ifrom )
        class(reconstructor_pcg), intent(inout) :: op
        complex,                  intent(in)    :: y(:,:,:)
        integer,                  intent(in)    :: nb, ifrom
        complex, allocatable :: weighted(:,:), bacc(:,:,:)
        real,    allocatable :: absT2(:,:), dacc(:,:,:)
        real    :: loc(3), w(op%wdim,op%wdim,op%wdim), rot(3,3)
        integer :: ib, i, g, ipass, h, k, i0(3)
        allocate(weighted(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2)))
        allocate(absT2(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2)))
        ! the accumulators detached from op, as accumulate_batch passes them
        call move_alloc(op%b_work, bacc)
        call move_alloc(op%acc_work, dacc)
        do ib = 1,nb
            i = ifrom + ib - 1
            call op%prepare_fused_planes(i, y(:,:,ib), weighted, absT2)
            do g = 1,op%nsym
                rot = matmul(op%rotmats(:,:,i), op%symmats(:,:,g))
                ! passes 0 and 1: the windows of even and of odd slabs; pass 2: the wrapping windows
                do ipass = 0,2
                    do h = op%lims2(1,1),op%lims2(1,2)
                        do k = op%lims2(2,1),op%lims2(2,2)
                            if( h*h + k*k > op%sqlp ) cycle
                            if( absT2(h,k) == 0. .and. weighted(h,k) == cmplx(0.,0.) ) cycle
                            loc = plane_loc(op, h, k, rot, 0.)
                            i0  = nint(loc) - op%iwinsz
                            if( ipass == 2 )then
                                if( .not. win_wraps(op, i0) ) cycle
                            else
                                if( win_wraps(op, i0) ) cycle
                                if( mod((i0(3) - op%wlims(1)) / op%wdim, 2) /= ipass ) cycle
                            endif
                            if( win_below_fold(op, i0) ) cycle
                            call op%kbwin%apod_mat_3d_fast(loc, op%iwinsz, op%wdim, w)
                            if( ipass == 2 )then
                                call scatter_window_pair(op, i0, w, op%padsc * weighted(h,k), absT2(h,k), bacc, dacc)
                            else
                                call scatter_window_pair_nowrap(op, i0, w, op%padsc * weighted(h,k), absT2(h,k), bacc,&
                                    &dacc)
                            endif
                        enddo
                    enddo
                enddo
            enddo
        enddo
        call move_alloc(bacc, op%b_work)
        call move_alloc(dacc, op%acc_work)
        deallocate(weighted, absT2)
    end subroutine accumulate_fullrow

    !> nr ranges of n layers from lo, of equal thickness to a layer, and one past the last
    function equal_ranges( lo, n, nr ) result( bounds )
        integer, intent(in)  :: lo, n, nr
        integer, allocatable :: bounds(:)
        integer :: i
        allocate(bounds(nr+1))
        do i = 1,nr+1
            bounds(i) = lo + ((i - 1) * n) / nr
        enddo
    end function equal_ranges

    !> the words of op's open accumulators that differ from b and d
    integer(int64) function differing_words( op, b, d ) result( nd )
        class(reconstructor_pcg), intent(in) :: op
        complex,                  intent(in) :: b(:,:,:)
        real,                     intent(in) :: d(:,:,:)
        integer :: k
        nd = 0_int64
        do k = 1,size(b,3)
            nd = nd + count(transfer(op%b_work(:,:,op%lims3(3,1)+k-1), [0_int32]) /= transfer(b(:,:,k), [0_int32]), kind=int64)
            nd = nd + count(transfer(op%acc_work(:,:,op%lims3(3,1)+k-1), [0_int32]) /= transfer(d(:,:,k), [0_int32]),&
                &kind=int64)
        enddo
    end function differing_words

    !> the words of op's open accumulators that are not the zero word
    integer(int64) function nonzero_words( op ) result( nz )
        class(reconstructor_pcg), intent(in) :: op
        integer :: k
        nz = 0_int64
        do k = op%lims3(3,1),op%lims3(3,2)
            nz = nz + count(transfer(op%b_work(:,:,k), [0_int32]) /= 0_int32, kind=int64)
            nz = nz + count(transfer(op%acc_work(:,:,k), [0_int32]) /= 0_int32, kind=int64)
        enddo
    end function nonzero_words

end submodule simple_reconstructor_pcg_tester
