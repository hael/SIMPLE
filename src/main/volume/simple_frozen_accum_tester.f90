!@descr: unit tests of the solve3D_addon frozen accumulator sets (simple_frozen_accum)
! A frozen set F added to a cohort reduction C is C + F word for word and equals the direct union F u C
! within reassociation; a zero cohort gives F exactly. Plus context round trip and refusals. Box 16.
submodule (simple_frozen_accum) simple_frozen_accum_tester
use simple_type_defs,        only: OBJFUN_EUCLID
use simple_refine3D_fnames,  only: refine3D_carried_bundle_fname
use simple_test_rec_fixture, only: compare_raw
use simple_test_utils
implicit none

integer,          parameter :: BOX     = 16
integer,          parameter :: NFROZEN = 14 ! frozen rows (row i is in half mod(i,2))
integer,          parameter :: NCOHORT = 10 ! cohort rows
integer,          parameter :: SEED    = 20260926
real,             parameter :: SMPD    = 2.0
! Single-precision sums of O(10) terms reassociated between F u C and F + C: relative differences of a
! few ulps (~1e-7) of the largest magnitude.
real,             parameter :: RAW_RELTOL = 1.e-5
character(len=*), parameter :: PROV       = 'frozen_accum_tester'
character(len=*), parameter :: CTX_FNAME  = 'tmp_frozen_accum_tester_context.txt'
character(len=*), parameter :: CTX_FNAME2 = 'tmp_frozen_accum_tester_context_2.txt'
character(len=*), parameter :: RUN_ID     = 'tester_run_1'

contains

    module subroutine run_all_frozen_accum_tests()
        write(*,'(A)') '**** running all frozen accumulator tests ****'
        call test_context_round_trip()
        call test_context_refusals()
        call test_union_equals_sum()
        call test_carried_chain()
    end subroutine run_all_frozen_accum_tests

    ! ---- fixtures -------------------------------------------------------------

    !> two inherited states of NFROZEN and 1 frozen particles; the working
    !! project has NFROZEN+NCOHORT+3 rows, the frozen project its first
    !! NFROZEN+NCOHORT (three appended rows)
    subroutine make_context( ctx, rid )
        type(frozen_accum), intent(inout) :: ctx
        character(len=*),   intent(in)    :: rid
        call ctx%new(rid, NFROZEN + NCOHORT + 3, NFROZEN + NCOHORT, [NFROZEN, 1])
    end subroutine make_context

    !> NFROZEN + NCOHORT well-spread orientations; the first NFROZEN are frozen
    subroutine make_orientations( all_oris )
        type(oris), intent(inout) :: all_oris
        call all_oris%new(NFROZEN + NCOHORT, .false.)
        call all_oris%spiral()
    end subroutine make_orientations

    !> the open raw reduction of rows ifrom..ito of half eo on a new operator: row i's plane is seeded
    !! white noise of its own seed, so any grouping of the rows sums the same planes; n is the row count
    subroutine make_reduction( op, all_oris, ifrom, ito, eo, n )
        class(reconstructor), intent(inout) :: op
        class(oris),              intent(inout) :: all_oris
        integer,                  intent(in)    :: ifrom, ito, eo
        integer,                  intent(out)   :: n
        type(oris)           :: os
        type(ori)            :: o
        complex, allocatable :: y(:,:,:)
        real,    allocatable :: re(:,:), im(:,:)
        integer              :: i, j, lims2(2,2)
        call op%new(BOX, SMPD)
        n = 0
        do i = ifrom, ito
            if( mod(i,2) == eo ) n = n + 1
        enddo
        if( n == 0 )then
            call op%begin_reduction
            return
        endif
        lims2 = op%get_lims2()
        allocate(y(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2), n))
        allocate(re(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2)), im(lims2(1,1):lims2(1,2), lims2(2,1):lims2(2,2)))
        call os%new(n, .false.)
        call o%new(.false.)
        j = 0
        do i = ifrom, ito
            if( mod(i,2) /= eo ) cycle
            j = j + 1
            call all_oris%get_ori(i, o)
            call os%set_ori(j, o)
            call set_fixed_seed(SEED + i)
            call random_number(re)
            call random_number(im)
            y(:,:,j) = cmplx(re - 0.5, im - 0.5)
        enddo
        call op%prep_particles(os, use_ctf=.false.)
        call op%begin_accum
        call op%accumulate_batch(y, n, 1)
        call o%kill
        call os%kill
    end subroutine make_reduction

    !> the persisted rows of op's open reduction (h >= 0 and the wrapped mate at the lower h bound) equal
    !! base's plus add's, every other row base's: word for word
    logical function is_raw_sum( op, b_base, d_base, b_add, d_add ) result( l_sum )
        class(reconstructor), intent(in) :: op
        complex,                  intent(in) :: b_base(:,:,:), b_add(:,:,:)
        real,                     intent(in) :: d_base(:,:,:), d_add(:,:,:)
        complex, allocatable :: b(:,:,:), b_exp(:,:,:)
        real,    allocatable :: d(:,:,:), d_exp(:,:,:)
        integer :: h0
        call op%get_raw_accum(b, d)
        h0 = 1 - lbound(b,1)  ! the index of h = 0 in the 1-based dummies; index 1 is the lower h bound
        b_exp = b_base
        d_exp = d_base
        b_exp(1,:,:)   = b_exp(1,:,:)   + b_add(1,:,:)
        d_exp(1,:,:)   = d_exp(1,:,:)   + d_add(1,:,:)
        b_exp(h0:,:,:) = b_exp(h0:,:,:) + b_add(h0:,:,:)
        d_exp(h0:,:,:) = d_exp(h0:,:,:) + d_add(h0:,:,:)
        l_sum = all(b == b_exp) .and. all(d == d_exp)
    end function is_raw_sum

    !> the two text files hold the same lines
    logical function same_text( fname1, fname2 ) result( l_same )
        character(len=*), intent(in) :: fname1, fname2
        character(len=256) :: lines1(64), lines2(64)
        integer            :: n1, n2
        call read_text(fname1, lines1, n1)
        call read_text(fname2, lines2, n2)
        l_same = n1 == n2 .and. n1 > 0
        if( l_same ) l_same = all(lines1(1:n1) == lines2(1:n2))
    end function same_text

    subroutine read_text( fname, lines, n )
        character(len=*), intent(in)  :: fname
        character(len=*), intent(out) :: lines(:)
        integer,          intent(out) :: n
        integer :: funit, io_stat
        n = 0
        call fopen(funit, file=string(fname), status='OLD', action='READ', iostat=io_stat)
        if( io_stat /= 0 ) return
        do while( n < size(lines) )
            read(funit,'(A)',iostat=io_stat) lines(n+1)
            if( io_stat /= 0 ) exit
            n = n + 1
        enddo
        call fclose(funit)
    end subroutine read_text

    subroutine write_text( fname, lines )
        character(len=*), intent(in) :: fname
        character(len=*), intent(in) :: lines(:)
        integer :: funit, io_stat, i
        call fopen(funit, file=string(fname), status='REPLACE', action='WRITE', iostat=io_stat)
        do i = 1, size(lines)
            write(funit,'(A)') trim(lines(i))
        enddo
        call fclose(funit)
    end subroutine write_text

    subroutine truncate_file( fname )
        class(string), intent(in) :: fname
        integer :: funit, io_stat
        call del_file(fname)
        call fopen(funit, file=fname, status='REPLACE', action='WRITE', access='STREAM', iostat=io_stat)
        write(funit) 1.0
        call fclose(funit)
    end subroutine truncate_file

    !> the set of state at BOX of ctx: both halves and the manifest
    subroutine write_set( ctx, state, even, odd, n_even, n_odd )
        class(frozen_accum),      intent(in) :: ctx
        integer,                  intent(in) :: state, n_even, n_odd
        class(reconstructor), intent(in) :: even, odd
        call ctx%write_set_half(state, BOX, 0, even, n_even, real(n_even,dp), PROV)
        call ctx%write_set_half(state, BOX, 1, odd,  n_odd,  real(n_odd,dp),  PROV)
        call ctx%publish_set(state, BOX, SMPD)
    end subroutine write_set

    !> both halves of the set of state at BOX of ctx added into even and odd
    subroutine add_set( ctx, state, even, odd )
        class(frozen_accum),      intent(in)    :: ctx
        integer,                  intent(in)    :: state
        class(reconstructor), intent(inout) :: even, odd
        real(dp) :: mass
        integer  :: n
        call ctx%add_set_half(state, BOX, SMPD, 0, even, PROV, n, mass)
        call ctx%add_set_half(state, BOX, SMPD, 1, odd,  PROV, n, mass)
    end subroutine add_set

    subroutine delete_set( fbody )
        class(string), intent(in) :: fbody
        call del_file(fbody//'_even'//BIN_EXT)
        call del_file(fbody//'_odd'//BIN_EXT)
        call del_file(fbody//TXT_EXT)
    end subroutine delete_set

    ! ---- run context ----------------------------------------------------------

    subroutine test_context_round_trip()
        type(frozen_accum)    :: ctx, back
        character(len=STDLEN) :: msg
        integer               :: status
        write(*,'(A)') 'test_context_round_trip'
        call make_context(ctx, RUN_ID)
        call ctx%write(string(CTX_FNAME))
        call back%read(string(CTX_FNAME), status, msg)
        call assert_int(0, status, 'a written context reads back: '//trim(msg))
        ! run identifier, layout and counts: the context read back is written again record for record
        call back%write(string(CTX_FNAME2))
        call assert_true(same_text(CTX_FNAME, CTX_FNAME2), 'every context record round trips')
        call assert_int(NFROZEN, back%get_nfrozen_state(1), 'context state 1 count round trip')
        call assert_int(1,       back%get_nfrozen_state(2), 'context state 2 count round trip')
        call back%validate(2, NFROZEN+NCOHORT+3, .false., status, msg)
        call assert_int(0, status, 'the context accepts a consumer of its working project')
        call back%validate(2, NFROZEN+NCOHORT, .true., status, msg)
        call assert_int(0, status, 'the context accepts a producer of its frozen project')
        call back%validate(1, NFROZEN+NCOHORT+3, .false., status, msg)
        call assert_true(status /= 0, 'the context refuses another state layout')
        call back%validate(2, NFROZEN+NCOHORT+4, .false., status, msg)
        call assert_true(status /= 0, 'the context refuses another particle index space')
        call del_file(CTX_FNAME)
        call del_file(CTX_FNAME2)
        call ctx%kill
        call back%kill
    end subroutine test_context_round_trip

    subroutine test_context_refusals()
        type(frozen_accum)    :: ctx
        character(len=STDLEN) :: msg
        character(len=64)     :: good(9)
        integer               :: status
        write(*,'(A)') 'test_context_refusals'
        good = [character(len=64) :: 'solve3D_addon_frozen_context', 'run_id r1', &
            &'nstates 2', 'nrows 30', 'nrows_frozen 25', 'nfrozen 7', 'nfrozen_state 1 3', 'nfrozen_state 2 4', 'end']
        call write_text(CTX_FNAME, good)
        call ctx%read(string(CTX_FNAME), status, msg)
        call assert_int(0, status, 'a hand-written valid context is accepted: '//trim(msg))
        call del_file(CTX_FNAME)
        call ctx%read(string(CTX_FNAME), status, msg)
        call assert_true(status /= 0, 'a missing context is refused')
        call write_text(CTX_FNAME, [character(len=64) :: 'solve3D_addon_frozen_set', good(2:)])
        call ctx%read(string(CTX_FNAME), status, msg)
        call assert_true(status /= 0, 'another schema is refused')
        call write_text(CTX_FNAME, good(1:8))
        call ctx%read(string(CTX_FNAME), status, msg)
        call assert_true(status /= 0, 'a truncated context (no end marker) is refused')
        call write_text(CTX_FNAME, [character(len=64) :: good(1:6), 'nfrozen_state 1 3', 'end'])
        call ctx%read(string(CTX_FNAME), status, msg)
        call assert_true(status /= 0, 'a context missing a state count is refused')
        call write_text(CTX_FNAME, [character(len=64) :: good(1:5), 'nfrozen 8', good(7:)])
        call ctx%read(string(CTX_FNAME), status, msg)
        call assert_true(status /= 0, 'state counts that do not sum to nfrozen are refused')
        call write_text(CTX_FNAME, [character(len=64) :: good(1:4), good(6:)])
        call ctx%read(string(CTX_FNAME), status, msg)
        call assert_true(status /= 0, 'a context without the frozen project''s row count is refused')
        call write_text(CTX_FNAME, [character(len=64) :: good(1:2), 'backend gridding', good(3:)])
        call ctx%read(string(CTX_FNAME), status, msg)
        call assert_true(status /= 0, 'a context with a backend field (an unknown field) is refused')
        call write_text(CTX_FNAME, [character(len=64) :: good(1:8), 'frozen_rows 1 2 3', 'end'])
        call ctx%read(string(CTX_FNAME), status, msg)
        call assert_true(status /= 0, 'an unknown context field is refused')
        call del_file(CTX_FNAME)
        call ctx%kill
    end subroutine test_context_refusals

    ! ---- sets -----------------------------------------------------------------

    subroutine test_union_equals_sum()
        class(reconstructor), allocatable :: f_even, f_odd, c_even, c_odd, u_even, u_odd, z_even, z_odd
        type(frozen_accum)            :: ctx, other, weighted, recount
        type(oris)                    :: all_oris
        complex,          allocatable :: bc(:,:,:), bf(:,:,:)
        real,             allocatable :: dc(:,:,:), df(:,:,:)
        character(len=STDLEN)         :: msg
        type(string)                  :: fname
        real                          :: b_relerr, d_relerr
        integer                       :: status, nf_e, nf_o, nc_e, nc_o, nu_e, nu_o, nz_e, nz_o
        write(*,'(A)') 'test_union_equals_sum'
        allocate(f_even, f_odd, c_even, c_odd, u_even, u_odd, z_even, z_odd)
        call make_orientations(all_oris)
        call make_reduction(f_even, all_oris, 1, NFROZEN, 0, nf_e)
        call make_reduction(f_odd,  all_oris, 1, NFROZEN, 1, nf_o)
        call make_reduction(c_even, all_oris, NFROZEN+1, NFROZEN+NCOHORT, 0, nc_e)
        call make_reduction(c_odd,  all_oris, NFROZEN+1, NFROZEN+NCOHORT, 1, nc_o)
        call make_reduction(u_even, all_oris, 1, NFROZEN+NCOHORT, 0, nu_e)
        call make_reduction(u_odd,  all_oris, 1, NFROZEN+NCOHORT, 1, nu_o)
        call make_context(ctx, RUN_ID)
        call write_set(ctx, 1, f_even, f_odd, nf_e, nf_o)
        call ctx%set_status(1, BOX, SMPD, status, msg)
        call assert_int(0, status, 'a freshly written set validates: '//trim(msg))
        call compare_raw(c_even, u_even, b_relerr, d_relerr)
        call assert_true(b_relerr > 100.*RAW_RELTOL, 'negative control: the cohort sums alone differ from F u C')
        call c_even%get_raw_accum(bc, dc)
        call f_even%get_raw_accum(bf, df)
        call add_set(ctx, 1, c_even, c_odd)
        call assert_true(is_raw_sum(c_even, bc, dc, bf, df), 'the even add is C + F word for word')
        call compare_raw(c_even, u_even, b_relerr, d_relerr)
        call assert_true(b_relerr < RAW_RELTOL .and. d_relerr < RAW_RELTOL, 'even reduction: C + F equals F u C')
        call compare_raw(c_odd, u_odd, b_relerr, d_relerr)
        call assert_true(b_relerr < RAW_RELTOL .and. d_relerr < RAW_RELTOL, 'odd reduction: C + F equals F u C')
        ! a cohort with no contribution is the frozen term alone, exactly
        call make_reduction(z_even, all_oris, 1, 0, 0, nz_e)
        call make_reduction(z_odd,  all_oris, 1, 0, 1, nz_o)
        call z_even%get_raw_accum(bc, dc)
        call add_set(ctx, 1, z_even, z_odd)
        call assert_true(is_raw_sum(z_even, bc, dc, bf, df), 'zero cohort + F is F exactly (coefficient one)')
        ! refusals: another run, another grid, a size-mismatched or missing component
        call make_context(other, 'another_run')
        call other%set_status(1, BOX, SMPD, status, msg)
        call assert_true(status /= 0, 'a set of another add-on run is refused')
        call ctx%set_status(1, BOX, 1.1*SMPD, status, msg)
        call assert_true(status /= 0, 'a set at another sampling is refused')
        call ctx%set_status(1, BOX+2, SMPD, status, msg)
        call assert_true(status /= 0, 'no set is found for another box')
        call ctx%set_status(2, BOX, SMPD, status, msg)
        call assert_true(status /= 0, 'no set is found for a state that was not written')
        ! a consumer of another reconstruction weighting, another frozen count
        call ctx%write(string(CTX_FNAME))
        call weighted%load(string(CTX_FNAME), 2, NFROZEN+NCOHORT+3, OBJFUN_EUCLID, producer=.false., wset_id=[0_8, 0_8])
        call weighted%set_status(1, BOX, SMPD, status, msg)
        call assert_true(status /= 0 .and. index(msg, 'weighting') > 0, 'a set of another weighting is refused')
        call recount%new(RUN_ID, NFROZEN+NCOHORT+3, NFROZEN+NCOHORT, [NFROZEN-1, 2])
        call recount%set_status(1, BOX, SMPD, status, msg)
        call assert_true(status /= 0, 'a set whose frozen count differs from the context is refused')
        call del_file(CTX_FNAME)
        fname = refine3D_frozen_rec_fbody(1, BOX)//'_odd'//BIN_EXT
        call truncate_file(fname)
        call ctx%set_status(1, BOX, SMPD, status, msg)
        call assert_true(status /= 0, 'a component of the wrong size is refused')
        call del_file(fname)
        call ctx%set_status(1, BOX, SMPD, status, msg)
        call assert_true(status /= 0, 'a set with a missing component is refused')
        ! cleanup
        call delete_set(refine3D_frozen_rec_fbody(1, BOX))
        call f_even%kill; call f_odd%kill; call c_even%kill; call c_odd%kill
        call u_even%kill; call u_odd%kill; call z_even%kill; call z_odd%kill
        call all_oris%kill
        call ctx%kill; call other%kill; call weighted%kill; call recount%kill
        deallocate(f_even, f_odd, c_even, c_odd, u_even, u_odd, z_even, z_odd)
    end subroutine test_union_equals_sum

    !> A chain of two add-ons on three groups of rows: the first add-on's frozen set (group 1), its
    !! carried sums (the frozen set plus group 2) in a bundle, adopted by the second add-on without any
    !! plane, plus group 3, equal the direct union of all three groups within the reassociation
    !! tolerance; the bundle is refused when its run, a component, its membership, its route or its
    !! manifest is wrong.
    subroutine test_carried_chain()
        class(reconstructor), allocatable :: g1_e, g1_o, g2_e, g2_o, g3_e, g3_o, u_e, u_o
        type(frozen_accum)            :: ctx_a, carrier, ctx_c, store
        type(carried_bundle)          :: bundle, back
        type(oris)                    :: all_oris
        integer,          allocatable :: members(:), back_members(:)
        character(len=STDLEN)         :: msg
        type(string)                  :: dir, bundle_fname, members_fname, fname
        real                          :: b_relerr, d_relerr
        integer                       :: status, n, ngroup, n1e, n1o, n2e, n2o, n3e, n3o, nue, nuo
        write(*,'(A)') 'test_carried_chain'
        allocate(g1_e, g1_o, g2_e, g2_o, g3_e, g3_o, u_e, u_o)
        n      = NFROZEN + NCOHORT
        ngroup = n / 3
        call make_orientations(all_oris)
        call make_reduction(g1_e, all_oris, 1, ngroup, 0, n1e)
        call make_reduction(g1_o, all_oris, 1, ngroup, 1, n1o)
        call make_reduction(g2_e, all_oris, ngroup+1, 2*ngroup, 0, n2e)
        call make_reduction(g2_o, all_oris, ngroup+1, 2*ngroup, 1, n2o)
        call make_reduction(g3_e, all_oris, 2*ngroup+1, n, 0, n3e)
        call make_reduction(g3_o, all_oris, 2*ngroup+1, n, 1, n3o)
        call make_reduction(u_e,  all_oris, 1, n, 0, nue)
        call make_reduction(u_o,  all_oris, 1, n, 1, nuo)
        ! the first add-on: its frozen set (group 1), read from the planes once
        call ctx_a%new('run_a', n, n, [ngroup])
        call ctx_a%set_weighting(OBJFUN_EUCLID, [0_8, 0_8])
        call write_set(ctx_a, 1, g1_e, g1_o, n1e, n1o)
        ! its carried sums: group 2 plus the frozen set, in the bundle directory, with the membership
        dir = 'tmp_carried_bundle_run_b'
        call simple_mkdir(dir)
        call carrier%new('run_b', n, n, [2*ngroup], carried=.true.)
        call carrier%set_weighting(OBJFUN_EUCLID, [0_8, 0_8])
        call carrier%set_dir(dir)
        call add_set(ctx_a, 1, g2_e, g2_o)
        call write_set(carrier, 1, g2_e, g2_o, n1e+n2e, n1o+n2o)
        allocate(members(n), source=0)
        members(1:2*ngroup) = 1
        members_fname = dir//'/'//refine3D_carried_membership_fname()
        call write_carried_membership(members_fname, members)
        call read_carried_membership(members_fname, n, back_members, status)
        call assert_true(status == 0 .and. all(back_members == members), 'the carried membership round trips')
        bundle%run_id     = 'run_b'
        bundle%parent_run = 'run_a'
        bundle%route      = 'first'
        bundle%nstates    = 1
        bundle%nrows      = n
        bundle%boxes      = [BOX]
        bundle%smpds      = [SMPD]
        bundle%ncarried_state = [2*ngroup]
        bundle%weighting  = 'euclid'
        bundle%wset_id    = 0_8
        bundle%sigma2_generation = 3_8
        bundle_fname = dir//'/'//refine3D_carried_bundle_fname()
        call bundle%write(bundle_fname)
        call back%read(bundle_fname, status, msg)
        call assert_int(0, status, 'a written bundle reads back: '//trim(msg))
        call assert_true(trim(back%parent_run) == 'run_a' .and. trim(back%route) == 'first' .and. &
            &back%sigma2_generation == 3_8, 'the bundle records its lineage, route and sigma2 generation')
        call back%validate(dir, status, msg)
        call assert_int(0, status, 'a complete bundle validates: '//trim(msg))
        ! the second add-on adopts the carried sums without a plane, adds group 3
        call ctx_c%new('run_c', n, n, [2*ngroup])
        call ctx_c%set_weighting(OBJFUN_EUCLID, [0_8, 0_8])
        store = back%store(dir)
        call ctx_c%import_set(store, 1, BOX, SMPD)
        call ctx_c%set_status(1, BOX, SMPD, status, msg)
        call assert_int(0, status, 'the adopted set is bound to the adopting run: '//trim(msg))
        call add_set(ctx_c, 1, g3_e, g3_o)
        call compare_raw(g3_e, u_e, b_relerr, d_relerr)
        call assert_true(b_relerr < RAW_RELTOL .and. d_relerr < RAW_RELTOL, 'carried chain even reduction equals the direct union')
        call compare_raw(g3_o, u_o, b_relerr, d_relerr)
        call assert_true(b_relerr < RAW_RELTOL .and. d_relerr < RAW_RELTOL, 'carried chain odd reduction equals the direct union')
        ! refusals: another run, a wrong membership, an unknown route, a truncated component, no manifest
        back%run_id = 'run_x'
        call back%validate(dir, status, msg)
        call assert_true(status /= 0, 'a bundle of another run context is refused')
        back%run_id = 'run_b'
        call write_carried_membership(members_fname, members(1:n-1))
        call back%validate(dir, status, msg)
        call assert_true(status /= 0, 'a membership of another row count is refused')
        members(1) = 0
        call write_carried_membership(members_fname, members)
        call back%validate(dir, status, msg)
        call assert_true(status /= 0, 'a membership that disagrees with the counts is refused')
        members(1) = 1
        call write_carried_membership(members_fname, members)
        call back%validate(dir, status, msg)
        call assert_int(0, status, 'the restored membership validates again: '//trim(msg))
        bundle%route = 'other'
        call bundle%write(bundle_fname)
        call back%read(bundle_fname, status, msg)
        call assert_true(status /= 0, 'a bundle of an unknown route is refused')
        bundle%route = 'first'
        call bundle%write(bundle_fname)
        call back%read(bundle_fname, status, msg)
        fname = dir//'/'//refine3D_carried_rec_fbody(1, BOX)//'_odd'//BIN_EXT
        call truncate_file(fname)
        call back%validate(dir, status, msg)
        call assert_true(status /= 0, 'a bundle with a truncated component is refused (incomplete or mixed set)')
        call del_file(bundle_fname)
        call back%read(bundle_fname, status, msg)
        call assert_true(status /= 0, 'a bundle without its manifest (an interrupted run) is refused')
        ! cleanup
        call simple_rmdir(dir)
        call delete_set(refine3D_frozen_rec_fbody(1, BOX))
        call delete_set(refine3D_carried_rec_fbody(1, BOX))
        call g1_e%kill; call g1_o%kill; call g2_e%kill; call g2_o%kill; call g3_e%kill; call g3_o%kill
        call u_e%kill; call u_o%kill
        call all_oris%kill
        call ctx_a%kill; call carrier%kill; call ctx_c%kill; call store%kill
        call bundle%kill; call back%kill
        deallocate(g1_e, g1_o, g2_e, g2_o, g3_e, g3_o, u_e, u_o)
    end subroutine test_carried_chain

end submodule simple_frozen_accum_tester
