!@descr: unit tests of the trailing chain a refine3D master holds (simple_rec_trail_store)
! A held half writes the bytes write_raw_accum writes for the same accumulators, and a blend from memory leaves
! the accumulators word for word as the blend from that file; an empty half is its header alone. Box 16.
submodule (simple_rec_trail_store) simple_rec_trail_store_tester
use simple_test_utils
use simple_oris, only: oris
use simple_ori,  only: ori
implicit none

integer,          parameter :: BOX     = 16
integer,          parameter :: NROWS   = 12
integer,          parameter :: SEED    = 20261212
real,             parameter :: SMPD    = 2.0
character(len=*), parameter :: PROV    = 'rectrail-tester|pgrp=c1'
character(len=*), parameter :: F_FILE  = 'tmp_rec_trail_store_file.bin'
character(len=*), parameter :: F_STORE = 'tmp_rec_trail_store_held.bin'

contains

    module subroutine run_all_rec_trail_store_tests()
        write(*,'(A)') '**** running all trailing chain store tests ****'
        call test_records_round_trip()
        call test_blend_equals_file()
        call test_empty_half()
        call test_store_checks()
        call test_mass_round_trip()
        call test_half_bytes()
        call del_file(F_FILE)
        call del_file(F_STORE)
    end subroutine run_all_rec_trail_store_tests

    ! ---- fixtures -------------------------------------------------------------

    !> an open reduction of the rows of half eo on a new operator, each row's plane seeded white noise; seed_off
    !! shifts the seeds so two calls with different offsets hold different sums; n is the row count
    subroutine make_reduction( op, eo, seed_off, n )
        class(reconstructor), intent(inout) :: op
        integer,              intent(in)    :: eo, seed_off
        integer,              intent(out)   :: n
        complex, allocatable :: y(:,:,:)
        real,    allocatable :: re(:,:), im(:,:)
        type(oris) :: all_oris, os
        type(ori)  :: o
        integer    :: i, j, lims2(2,2)
        call op%new(BOX, SMPD)
        call all_oris%new(NROWS, .false.)
        call all_oris%spiral()
        n = 0
        do i = 1, NROWS
            if( mod(i,2) == eo ) n = n + 1
        enddo
        lims2 = op%get_lims2()
        allocate(y(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2), n))
        allocate(re(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2)), im(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2)))
        call os%new(n, .false.)
        call o%new(.false.)
        j = 0
        do i = 1, NROWS
            if( mod(i,2) /= eo ) cycle
            j = j + 1
            call all_oris%get_ori(i, o)
            call os%set_ori(j, o)
            call set_fixed_seed(SEED + seed_off + i)
            call random_number(re)
            call random_number(im)
            y(:,:,j) = cmplx(re - 0.5, im - 0.5)
        enddo
        call op%prep_particles(os, use_ctf=.false.)
        call op%begin_accum
        call op%accumulate_batch(y, n, 1)
        call o%kill
        call os%kill
        call all_oris%kill
    end subroutine make_reduction

    !> the two files hold the same bytes
    logical function same_bytes( fname1, fname2 ) result( l_same )
        character(len=*), intent(in) :: fname1, fname2
        character(len=1), allocatable :: b1(:), b2(:)
        integer(int64) :: n1, n2
        integer        :: u1, u2
        l_same = .false.
        inquire(file=fname1, size=n1)
        inquire(file=fname2, size=n2)
        if( n1 <= 0 .or. n1 /= n2 ) return
        allocate(b1(n1), b2(n2))
        open(newunit=u1, file=fname1, access='stream', form='unformatted', status='old', action='read')
        read(u1) b1
        close(u1)
        open(newunit=u2, file=fname2, access='stream', form='unformatted', status='old', action='read')
        read(u2) b2
        close(u2)
        l_same = all(b1 == b2)
    end function same_bytes

    ! ---- tests ----------------------------------------------------------------

    !> a held half writes the bytes write_raw_accum writes for the accumulators it was packed from
    subroutine test_records_round_trip()
        type(reconstructor)   :: op
        type(rec_trail_store) :: store
        integer               :: eo, n
        write(*,'(A)') 'test_records_round_trip'
        call store%new(2)
        do eo = 0, 1
            call make_reduction(op, eo, 0, n)
            call op%write_raw_accum(string(F_FILE), 2, eo, 1, 1, n, PROV, mass=real(n,dp) + 0.25_dp, &
                &wset_id=[7_int64, -3_int64])
            call store%put_half(2, eo, op, n, real(n,dp) + 0.25_dp, [7_int64, -3_int64], PROV)
            call op%kill
            call store%write_half(2, eo, string(F_STORE))
            call assert_true(same_bytes(F_FILE, F_STORE), 'store: a held half writes write_raw_accum''s bytes')
        enddo
        call assert_false(store%holds(2), 'store: halves in place are not held until published')
        call store%kill
    end subroutine test_records_round_trip

    !> scaled accumulators plus weight times the held half equal the same plus weight times its file, word for word
    subroutine test_blend_equals_file()
        type(reconstructor)   :: op, by_file, by_store
        type(rec_trail_store) :: store
        complex, allocatable :: bf(:,:,:), bs(:,:,:)
        real,    allocatable :: df(:,:,:), ds(:,:,:)
        real(dp)               :: mass
        integer                :: n, nf, ns, nb
        type(provenance_stamp) :: stamp
        write(*,'(A)') 'test_blend_equals_file'
        call store%new(1)
        call make_reduction(op, 1, 0, n)
        call op%write_raw_accum(string(F_FILE), 1, 1, 1, 1, n, PROV, mass=real(n,dp))
        call store%put_half(1, 1, op, n, real(n,dp), [0_int64, 0_int64], PROV)
        call op%kill
        call make_reduction(op, 0, 0, n)
        call store%put_half(1, 0, op, n, real(n,dp), [0_int64, 0_int64], PROV)
        call op%kill
        call store%publish(1, 3, BOX, SMPD, NROWS, 1, real(NROWS), NROWS, [0_int64, 0_int64], stamp)
        call assert_true(store%holds(1), 'store: a published pair is held')
        call assert_int(3, store%get_gen(1), 'store: generation')
        call make_reduction(by_file,  1, 1000, nb)
        call make_reduction(by_store, 1, 1000, nb)
        call by_file%scale_raw_accum(0.7)
        call by_store%scale_raw_accum(0.7)
        call by_file%add_raw_accum_weighted(string(F_FILE), 1, 1, 1, 1, PROV, 0.3, nf)
        call store%add_half(1, 1, by_store, 0.3, ns, mass)
        call assert_int(nf, ns, 'store: the blended half reports the file''s contributors')
        call assert_true(abs(mass - real(n,dp)) < 1.e-12_dp, 'store: the blended half reports its applied mass')
        call by_file%get_raw_accum(bf, df)
        call by_store%get_raw_accum(bs, ds)
        call assert_true(all(bf == bs) .and. all(df == ds), 'store: a blend from memory equals the blend from file')
        ! weight zero adds nothing on either path
        call by_file%add_raw_accum_weighted(string(F_FILE), 1, 1, 1, 1, PROV, 0., nf)
        call store%add_half(1, 1, by_store, 0., ns)
        call by_file%get_raw_accum(bf, df)
        call by_store%get_raw_accum(bs, ds)
        call assert_true(all(bf == bs) .and. all(df == ds), 'store: weight zero leaves both blends equal')
        call by_file%kill
        call by_store%kill
        call store%kill
    end subroutine test_blend_equals_file

    !> a half without contributors writes the header write_raw_accum writes and adds nothing
    subroutine test_empty_half()
        type(reconstructor)   :: op, by_file, by_store
        type(rec_trail_store) :: store
        complex, allocatable :: bf(:,:,:), bs(:,:,:)
        real,    allocatable :: df(:,:,:), ds(:,:,:)
        integer                :: n, nf, ns
        type(provenance_stamp) :: stamp
        write(*,'(A)') 'test_empty_half'
        call store%new(1)
        call make_reduction(op, 0, 0, n)
        call op%write_raw_accum(string(F_FILE), 1, 0, 1, 1, 0, PROV)
        call store%put_half(1, 0, op, 0, 0._dp, [0_int64, 0_int64], PROV)
        call store%put_half(1, 1, op, 0, 0._dp, [0_int64, 0_int64], PROV)
        call op%kill
        call store%write_half(1, 0, string(F_STORE))
        call assert_true(same_bytes(F_FILE, F_STORE), 'store: an empty half writes write_raw_accum''s header')
        call store%publish(1, 1, BOX, SMPD, NROWS, 1, 0., 0, [0_int64, 0_int64], stamp)
        call make_reduction(by_file,  0, 2000, n)
        call make_reduction(by_store, 0, 2000, n)
        call by_file%add_raw_accum_weighted(string(F_FILE), 1, 0, 1, 1, PROV, 0.5, nf)
        call store%add_half(1, 0, by_store, 0.5, ns)
        call by_file%get_raw_accum(bf, df)
        call by_store%get_raw_accum(bs, ds)
        call assert_int(0, ns, 'store: an empty half has no contributors')
        call assert_true(all(bf == bs) .and. all(df == ds), 'store: an empty half adds nothing')
        call by_file%kill
        call by_store%kill
        call store%kill
    end subroutine test_empty_half

    !> the checks a chain file on disk gets: geometry, field of view, provenance, weight set and state layout
    subroutine test_store_checks()
        type(reconstructor)    :: op
        type(rec_trail_store)  :: store
        integer(int64)         :: wset(2)
        integer                :: n, eo
        type(provenance_stamp) :: stamp
        write(*,'(A)') 'test_store_checks'
        wset = [4_int64, 9_int64]
        call store%new(2)
        do eo = 0, 1
            call make_reduction(op, eo, 0, n)
            call store%put_half(1, eo, op, n, real(n,dp), wset, PROV)
            call op%kill
        enddo
        call store%publish(1, 1, BOX, SMPD, NROWS, 2, real(NROWS), NROWS, wset, stamp)
        call assert_true(store%compatible(1, BOX, SMPD, PROV, wset, 2), 'store: the same identity is compatible')
        call assert_true(store%compatible(1, 2*BOX, SMPD/2., PROV, wset, 2), 'store: a larger crop of the same view')
        call assert_false(store%compatible(1, BOX/2, 2.*SMPD, PROV, wset, 2), 'store: a smaller current crop is refused')
        call assert_false(store%compatible(1, BOX, 1.5*SMPD, PROV, wset, 2), 'store: another field of view is refused')
        call assert_false(store%compatible(1, BOX, SMPD, 'other', wset, 2), 'store: another provenance is refused')
        call assert_false(store%compatible(1, BOX, SMPD, PROV, [0_int64, 0_int64], 2), 'store: another weight set')
        call assert_false(store%compatible(1, BOX, SMPD, PROV, wset, 3), 'store: another state layout is refused')
        call assert_false(store%compatible(2, BOX, SMPD, PROV, wset, 2), 'store: an empty state is not compatible')
        call store%drop(1)
        call assert_false(store%holds(1), 'store: a dropped pair is not held')
        call store%kill
    end subroutine test_store_checks

    !> the represented mass a held pair keeps is the value its manifest reads back
    subroutine test_mass_round_trip()
        use simple_trail_chain_manifest, only: trail_chain_manifest
        character(len=*), parameter :: F_MAN = 'tmp_rec_trail_store_manifest.txt'
        type(trail_chain_manifest) :: man, back
        real                       :: masses(6)
        integer                    :: i, status
        write(*,'(A)') 'test_mass_round_trip'
        masses = [1518., 5061./3., 0.1, 4096.0001, 1.e7/7., 2965.33325]
        do i = 1, size(masses)
            call man%new(BOX, SMPD, NROWS, 1, 1, i, [1_int64, 2_int64, 0_int64, 0_int64], masses(i), NROWS, &
                &[0_int64, 0_int64])
            call man%write(string(F_MAN), status)
            call back%read(string(F_MAN), status)
            call assert_true(back%get_mrep() == masses(i), 'store: a manifest reads back the mass it was given')
            call man%kill
            call back%kill
        enddo
        call del_file(F_MAN)
    end subroutine test_mass_round_trip

    !> a held half never exceeds rec_trail_half_bytes, and its row table is the bound's exactly
    subroutine test_half_bytes()
        type(reconstructor)   :: op
        type(rec_trail_store) :: store
        integer(int64)        :: held, bound, nyz
        integer               :: n
        write(*,'(A)') 'test_half_bytes'
        call store%new(1)
        call make_reduction(op, 0, 0, n)
        call store%put_half(1, 0, op, n, real(n,dp), [0_int64, 0_int64], PROV)
        associate( h => store%states(1)%halves(1) )
            held  = 4_int64 * size(h%lens, kind=int64) + 8_int64 * size(h%bpack, kind=int64) + &
                &4_int64 * size(h%dpack, kind=int64)
            bound = rec_trail_half_bytes(h%box, h%smpd)
            nyz   = int(h%lims(2,2) - h%lims(2,1) + 1, int64) * int(h%lims(3,2) - h%lims(3,1) + 1, int64)
            call assert_true(held > 0_int64 .and. held <= bound, 'a held half fits rec_trail_half_bytes')
            call assert_true(size(h%lens, kind=int64) == nyz, 'the row table has one length per row')
            call assert_true(bound - 4_int64 * nyz == 12_int64 * int(h%lims(1,2) + 1, int64) * nyz, &
                &'the bound keeps every row whole')
        end associate
        call op%kill
        call store%kill
    end subroutine test_half_bytes

end submodule simple_rec_trail_store_tester
