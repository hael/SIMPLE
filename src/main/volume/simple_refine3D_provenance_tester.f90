!@descr: reference, sigma and chain provenance identity and mutation checks
submodule (simple_refine3D_provenance) simple_refine3D_provenance_tester
use simple_image,      only: image
use simple_test_utils, only: assert_true, assert_false, assert_int, enter_fixture, leave_fixture, tests_failed
implicit none
integer, parameter :: BOX  = 16
real,    parameter :: SMPD = 1.5

contains

    module subroutine run_all_refine3D_provenance_tests()
        type(string) :: saved, root
        integer      :: nfail0
        write(*,'(A)') '**** running all refine3D provenance tests ****'
        nfail0 = tests_failed
        call enter_fixture('refine3d_provenance', saved, root)
        call test_provenance()
        call test_observation_digest_team()
        call test_envfsc_settings()
        call test_support_provenance()
        call test_rebind_reference_set('density')
        call test_rebind_reference_set('nu')
        call leave_fixture(saved, root, nfail0)
    end subroutine run_all_refine3D_provenance_tests

    !> The stamp's observation digest of particle rows (slot and table keys, CTF flags, a flag longer than the
    !! parallel read's buffer) is the serial row-by-row digest, on one thread and on a team of four
    subroutine test_observation_digest_team()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer,           parameter   :: NROWS = 997, I_OBSERVATION = 5
        class(sp_project), allocatable :: project
        class(parameters), allocatable :: params
        type(provenance_stamp) :: stamp1, stampn
        integer(int64)         :: expected
        integer                :: i, nthr_prev
        write(*,'(A)') 'test_observation_digest_team'
        allocate(project, params)
        call project%projinfo%new(1, is_ptcl=.false.)
        call project%projinfo%set(1, 'projname', 'observations')
        call project%os_stk%new(1, is_ptcl=.false.)
        call project%os_stk%set(1, 'stk', 'particles.mrc')
        call project%os_stk%set(1, 'kv', 300.)
        call project%os_stk%set(1, 'ctf', 'yes')
        call project%os_ptcl3D%new(NROWS, is_ptcl=.true.)
        do i = 1,NROWS
            call project%os_ptcl3D%set(i, 'stkind', 1)
            call project%os_ptcl3D%set(i, 'indstk', i)
            call project%os_ptcl3D%set_state(i, 1)
            call project%os_ptcl3D%set(i, 'eo', mod(i,2))
            call project%os_ptcl3D%set(i, 'dfx',    1.0 + 0.001 * real(i))
            call project%os_ptcl3D%set(i, 'dfy',    1.1 + 0.002 * real(i))
            call project%os_ptcl3D%set(i, 'angast', real(mod(i, 180)))
            if( mod(i, 3) == 0 ) call project%os_ptcl3D%set(i, 'phshift', 0.01 * real(i))
            if( mod(i, 5) == 0 ) call project%os_ptcl3D%set(i, 'kv', 300.)
            if( mod(i, 7) == 0 ) call project%os_ptcl3D%set(i, 'w', 0.5)
            if( mod(i, 11) == 0 ) call project%os_ptcl3D%set(i, 'ogid', real(1 + mod(i, 4)))
            select case(mod(i, 4))
                case(1)
                    call project%os_ptcl3D%set(i, 'ctf', 'yes')
                case(2)
                    call project%os_ptcl3D%set(i, 'ctf', 'flip')
                case(3)
                    call project%os_ptcl3D%set(i, 'ctf', 'a flag longer than sixteen characters')
            end select
        enddo
        params%oritype   = 'ptcl3D'
        params%projfile  = 'observations.simple'
        params%box_crop  = BOX
        params%smpd_crop = SMPD
        params%mskdiam   = 12.
        expected = sigma2_state_digest_begin()
        call serial_observations(expected, project%os_ptcl3D)
        call serial_observations(expected, project%os_stk)
        call serial_observations(expected, project%os_optics)
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        !$ call omp_set_num_threads(1)
        call stamp_reuse_provenance(params, project, project%os_ptcl3D, 'sigma', stamp1)
        !$ call omp_set_num_threads(4)
        call stamp_reuse_provenance(params, project, project%os_ptcl3D, 'sigma', stampn)
        !$ call omp_set_num_threads(nthr_prev)
        call assert_true(stamp1%identity(I_OBSERVATION) == expected, &
            &'the observation digest on one thread is the serial row digest')
        call assert_true(all(stampn%identity == stamp1%identity), 'a team of four stamps the identity of one thread')
        call stamp1%kill
        call stampn%kill
        call project%kill()
        deallocate(project, params)

    contains

        !> the row-by-row digest of each row's CTF observations, read one key at a time
        subroutine serial_observations( hash, os )
            integer(int64), intent(inout) :: hash
            class(oris),    intent(in)    :: os
            character(len=8), parameter :: KEYS(10) = [character(len=8) :: &
                &'dfx','dfy','angast','phshift','kv','cs','fraca','smpd','w','ogid']
            type(string) :: flag
            real         :: value
            integer      :: irow, j
            call sigma2_state_digest_integer(hash, os%get_noris())
            do irow = 1,os%get_noris()
                do j = 1,size(KEYS)
                    value = 0.
                    if( os%isthere(irow, trim(KEYS(j))) ) value = os%get(irow, trim(KEYS(j)))
                    call sigma2_state_digest_integer(hash, transfer(value, 0))
                enddo
                flag = ''
                if( os%isthere(irow, 'ctf') ) flag = os%get_str(irow, 'ctf')
                call sigma2_state_digest_text(hash, flag%to_char())
            enddo
        end subroutine serial_observations

    end subroutine test_observation_digest_team

    !> the two files hold the same bytes
    logical function same_file_bytes( fname1, fname2 ) result( l_same )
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
    end function same_file_bytes

    !> A state sweep child's record (its work project's state 1) rebound to state 2 of the merged project: it
    !! validates against the merged project, names the state-02 copy of its density envelope (same bytes) and keeps the
    !! child's settings digest and matching LP; a pending record is refused and a missing one stays legacy
    subroutine test_rebind_reference_set( automsk )
        use simple_fileio,            only: arr2file
        use simple_sigma2_state_file, only: sigma2_state_digest_file
        character(len=*), intent(in) :: automsk
        type(string) :: saved_dir, fixture_dir
        class(sp_project), allocatable :: child, merged
        class(parameters), allocatable :: params
        class(image),      allocatable :: volume
        type(refine3D_provenance) :: record
        type(string)              :: map, halves(2), fsc, checked_fsc, name, copy, other
        type(string)              :: chosen_even, chosen_odd
        integer                   :: generation
        character(len=256)        :: message
        real                      :: align_lp
        integer(int64)            :: digest
        integer                   :: status, producer_state
        logical                   :: valid, support_verified
        integer                   :: nfail0
        write(*,'(A)') 'test_rebind_reference_set automsk='//automsk
        nfail0 = tests_failed
        call enter_fixture('rebind_'//automsk, saved_dir, fixture_dir)
        allocate(child, merged, params, volume)
        call make_rows(child,  'child',  [1, 1])
        call make_rows(merged, 'merged', [1, 2, 2, 1])
        params%oritype = 'ptcl3D'
        params%projfile = 'child.simple'
        params%box_crop = BOX
        params%smpd_crop = SMPD
        params%mskdiam = 12.
        params%l_ml_reg = .false.
        params%l_nonuniform = .true.
        params%filt_mode = 'nonuniform'
        params%automsk = automsk
        map = 'rebind_reference.mrc'
        halves(1) = 'rebind_reference_even.mrc'
        halves(2) = 'rebind_reference_odd.mrc'
        fsc = 'rebind_fsc.bin'
        call volume%new([BOX,BOX,BOX], SMPD)
        call volume%write(map)
        call volume%write(halves(1))
        call volume%write(halves(2))
        call arr2file([1.,0.5], fsc)
        call arr2file([1.,0.], add2fbody(map, MRC_EXT, NUFILT_SUFFIX))
        call arr2file([2.,0.], add2fbody(halves(1), MRC_EXT, NUFILT_SUFFIX))
        call arr2file([3.,0.], add2fbody(halves(2), MRC_EXT, NUFILT_SUFFIX))
        call arr2file([4.,0.], add2fbody(map, MRC_EXT, NULOCRES_SUFFIX))
        call arr2file([11.,0.], string(AUTOMASK_FBODY//'01'//MRC_EXT))
        if( automsk == 'nu' ) call arr2file([19.,1.], refine3D_nu_envmask_fname(1))
        call begin_reference_set(map)
        call publish_reference_set(params, child, child%os_ptcl3D, 1, map, halves, fsc, 7.5)
        status = rebind_reference_set(map, merged, 2, message)
        call assert_int(REFSET_OK, status, 'rebind: a valid child record rebinds')
        call record%new(map, 'reference', message)
        status = record%validate_reference_set(checked_fsc, support_verified, message)
        call assert_int(REFSET_OK, status, 'rebind: the rebound record is a complete reference set')
        valid = record%reference_matches_project(merged, 2, .false., message)
        call assert_true(valid, 'rebind: the record validates against the merged project as state 2')
        valid = record%reference_matches_project(merged, 1, .false., message)
        call assert_false(valid, 'rebind: the producer state is 2, not the work project''s 1')
        valid = record%reference_matches_project(child, 1, .false., message)
        call assert_false(valid, 'rebind: the child work project is no longer its source')
        name = AUTOMASK_FBODY//'01'//MRC_EXT
        copy = AUTOMASK_FBODY//'02'//MRC_EXT
        call assert_true(record%contains_file(copy), 'rebind: the record names the state-02 mask')
        call assert_false(record%contains_file(name), 'rebind: the record no longer names the state-01 mask')
        call assert_true(file_exists(copy), 'rebind: the state-02 mask is beside the map')
        if( file_exists(copy) ) call assert_true(sigma2_state_digest_file(copy) == sigma2_state_digest_file(name), &
            &'rebind: the state-02 mask has the state-01 bytes')
        name = refine3D_nu_envmask_fname(1)
        copy = refine3D_nu_envmask_fname(2)
        call assert_true(record%contains_file(copy) .eqv. (automsk == 'nu'), 'only nu records a rebound cutoff envelope')
        if( automsk == 'nu' ) call assert_true(sigma2_state_digest_file(copy) == sigma2_state_digest_file(name), &
            &'rebind preserves cutoff envelope bytes')
        call record%display_sources(2,chosen_even,chosen_odd,generation)
        call assert_int(params%which_iter,generation,'display resolves the recorded generation')
        call assert_true(basename(chosen_even) == halves(1) .and. basename(chosen_odd) == halves(2), &
            &'display uses the verified prior-free halves')
        valid = record%reference_derivatives_match(params, producer_state, align_lp, message)
        call assert_true(valid, 'rebind: the child''s preparation settings digest is kept')
        call assert_int(2, producer_state, 'rebind: derivatives are staged from producer state 2')
        call assert_true(abs(align_lp - 7.5) < 1.e-6, 'rebind: the child''s matching LP is kept')
        ! plant: a merged project whose half differs from the one the record was bound to
        call merged%os_ptcl3D%set(2, 'eo', 1 - merged%os_ptcl3D%get_eo(2))
        call record%new(map, 'reference', message)
        valid = record%reference_matches_project(merged, 2, .false., message)
        call assert_false(valid, 'rebind: a changed half of the merged project is refused')
        call merged%os_ptcl3D%set(2, 'eo', 1 - merged%os_ptcl3D%get_eo(2))
        ! state 1: the identity rebound, no mask copied or renamed
        call begin_reference_set(map)
        call publish_reference_set(params, child, child%os_ptcl3D, 1, map, halves, fsc, 7.5)
        status = rebind_reference_set(map, merged, 1, message)
        call assert_int(REFSET_OK, status, 'rebind: a record rebinds to state 1')
        call record%new(map, 'reference', message)
        valid = record%reference_matches_project(merged, 1, .false., message)
        call assert_true(valid, 'rebind: the state-1 record validates against the merged project')
        call assert_true(record%contains_file(string(AUTOMASK_FBODY//'01'//MRC_EXT)), &
            &'rebind: state 1 keeps the state-01 mask name')
        ! a complete record behind a pending marker is refused and left byte for byte as it was, nothing copied
        call begin_reference_set(map)
        call publish_reference_set(params, child, child%os_ptcl3D, 1, map, halves, fsc, 7.5)
        name = provenance_file(map)
        digest = sigma2_state_digest_file(name)
        call simple_touch(provenance_pending_file(map))
        status = rebind_reference_set(map, merged, 3, message)
        call assert_int(REFSET_INVALID, status, 'rebind: a pending record is refused')
        call assert_true(sigma2_state_digest_file(name) == digest, 'rebind: a refused record is left as it was')
        call assert_false(file_exists(string(AUTOMASK_FBODY//'03'//MRC_EXT)), 'rebind: a refused rebinding copies nothing')
        call del_file(provenance_pending_file(map))
        name = AUTOMASK_FBODY//'01'//MRC_EXT
        call begin_reference_set(map)
        call publish_reference_set(params,child,child%os_ptcl3D,1,map,halves,fsc,7.5)
        call record%new(map,'reference',message)
        call assert_true(record%contains_file(name), 'the reference set names the density envelope')
        call arr2file([21.,0.],name)
        call record%new(map,'reference',message)
        status = record%validate_reference_set(checked_fsc,support_verified,message)
        call assert_int(REFSET_INVALID,status,'one changed value invalidates the recorded mask at the same file size')
        ! a map without a record stays on the legacy route
        other = 'rebind_legacy.mrc'
        call volume%write(other)
        status = rebind_reference_set(other, merged, 3, message)
        call assert_int(REFSET_LEGACY, status, 'rebind: a child without a record keeps the legacy route')
        call record%kill
        call child%kill()
        call merged%kill()
        call volume%kill()
        deallocate(child, merged, params, volume)
        call leave_fixture(saved_dir, fixture_dir, nfail0)

    contains

        subroutine make_rows( project, projname, labels )
            class(sp_project), intent(inout) :: project
            character(len=*),  intent(in)    :: projname
            integer,           intent(in)    :: labels(:)
            integer :: k
            call project%projinfo%new(1, is_ptcl=.false.)
            call project%projinfo%set(1, 'projname', projname)
            call project%projinfo%set(1, 'projfile', projname//'.simple')
            call project%os_stk%new(1, is_ptcl=.false.)
            call project%os_stk%set(1, 'stk', 'particles.mrc')
            call project%os_ptcl3D%new(size(labels), is_ptcl=.true.)
            do k = 1,size(labels)
                call project%os_ptcl3D%set(k, 'stkind', 1)
                call project%os_ptcl3D%set(k, 'indstk', k)
                call project%os_ptcl3D%set_state(k, labels(k))
                call project%os_ptcl3D%set(k, 'eo', mod(k,2))
                call project%os_ptcl3D%set_euler(k, [real(k), 20., 30.])
            enddo
        end subroutine make_rows

    end subroutine test_rebind_reference_set

    !> Support records distinguish unmasked exports and replace their previous support on reuse.
    subroutine test_support_provenance()
        use simple_halfmap_diagnostics, only: write_support_provenance, read_support_provenance, &
            &remove_support_provenance
        use simple_test_utils,          only: assert_char
        character(len=8), parameter :: KINDS(4) = [character(len=8) :: 'sphere', 'none', 'density', 'explicit']
        type(string)      :: fname
        character(len=32) :: kind, solve
        logical           :: constrained, found, kind_found
        integer           :: i
        fname = 'support_roundtrip.mrc'
        do i = 1, size(KINDS)
            call write_support_provenance(fname, .false., 'base', support_kind=trim(KINDS(i)))
            call read_support_provenance(fname, constrained, found, solve, kind_found, kind)
            call assert_true(found .and. kind_found, 'support: record and solve kind are present')
            call assert_char(trim(KINDS(i)), trim(kind), 'support: exact kind survives a rewrite')
            call assert_char('base', trim(solve), 'support: solve kind survives a rewrite')
            call assert_true(constrained .eqv. (i > 2), 'support: none and sphere are not envelope constrained')
        enddo
        call remove_support_provenance(fname)
        call read_support_provenance(fname, constrained, found, solve, kind_found, kind)
        call assert_false(found .or. kind_found, 'support: removed record is absent')
        call assert_char('', trim(kind), 'support: absent record clears the returned kind')
        call fname%kill
    end subroutine test_support_provenance

    !> The iteration FSC convention belongs to the reference settings: derivatives made under one value of envfsc
    !! are not staged under the other; the sigma and chain handoffs do not depend on it
    subroutine test_envfsc_settings()
        use simple_fileio, only: arr2file
        class(sp_project), allocatable :: project
        class(parameters), allocatable :: params
        class(image),      allocatable :: volume
        type(refine3D_provenance) :: record
        type(string)              :: merged, halves(2), fsc, sigma
        character(len=256)        :: message
        real                      :: align_lp
        integer                   :: i, producer_state
        logical                   :: valid
        write(*,'(A)') 'test_envfsc_settings'
        allocate(project, params, volume)
        call project%projinfo%new(1, is_ptcl=.false.)
        call project%projinfo%set(1, 'projname', 'envfsc')
        call project%os_stk%new(1, is_ptcl=.false.)
        call project%os_stk%set(1, 'stk', 'particles.mrc')
        call project%os_ptcl3D%new(4, is_ptcl=.true.)
        do i = 1,4
            call project%os_ptcl3D%set(i, 'stkind', 1)
            call project%os_ptcl3D%set(i, 'indstk', i)
            call project%os_ptcl3D%set_state(i, 1)
            call project%os_ptcl3D%set(i, 'eo', mod(i,2))
            call project%os_ptcl3D%set(i, 'updatecnt', 1)
            call project%os_ptcl3D%set_euler(i, [real(i), 20., 30.])
            call project%os_ptcl3D%set_shift(i, [0., 0.])
        enddo
        params%oritype      = 'ptcl3D'
        params%projfile     = 'envfsc_producer.simple'
        params%box_crop     = BOX
        params%smpd_crop    = SMPD
        params%mskdiam      = 12.
        params%automsk      = 'density'
        params%l_ml_reg     = .false.
        params%l_nonuniform = .false.
        merged    = 'envfsc_reference.mrc'
        halves(1) = 'envfsc_reference_even.mrc'
        halves(2) = 'envfsc_reference_odd.mrc'
        fsc       = 'envfsc_fsc.bin'
        call volume%new([BOX,BOX,BOX], SMPD)
        call volume%write(merged)
        call volume%write(halves(1))
        call volume%write(halves(2))
        call arr2file([1.,0.5], fsc)
        params%envfsc = 'no'
        call begin_reference_set(merged)
        call publish_reference_set(params, project, project%os_ptcl3D, 1, merged, halves, fsc, 7.5)
        call record%new(merged, 'reference', message)
        valid = record%reference_derivatives_match(params, producer_state, align_lp, message)
        call assert_true(valid, 'envfsc: derivatives made under envfsc=no are staged under envfsc=no')
        params%envfsc = 'yes'
        valid = record%reference_derivatives_match(params, producer_state, align_lp, message)
        call assert_false(valid, 'envfsc: derivatives made under envfsc=no are not staged under envfsc=yes')
        call begin_reference_set(merged)
        call publish_reference_set(params, project, project%os_ptcl3D, 1, merged, halves, fsc, 7.5)
        call record%new(merged, 'reference', message)
        valid = record%reference_derivatives_match(params, producer_state, align_lp, message)
        call assert_true(valid, 'envfsc: derivatives made under envfsc=yes are staged under envfsc=yes')
        params%envfsc = 'no'
        valid = record%reference_derivatives_match(params, producer_state, align_lp, message)
        call assert_false(valid, 'envfsc: derivatives made under envfsc=yes are not staged under envfsc=no')
        sigma = 'envfsc_sigma.bin'
        call arr2file([1.,2.], sigma)
        call publish_reuse_provenance(params, project, project%os_ptcl3D, 'sigma', sigma, [sigma])
        params%envfsc = 'yes'
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'sigma', sigma, [sigma], message)
        call assert_true(valid, 'envfsc: the sigma handoff does not depend on the FSC convention')
        call record%kill
        call project%kill()
        call volume%kill()
    end subroutine test_envfsc_settings

    ! Small files exercise identity and interrupted publication without a refinement run.
    subroutine test_provenance()
        use simple_fileio,              only: arr2file
        use simple_halfmap_diagnostics, only: certify_spherical_fsc, spherical_fsc_valid
        class(sp_project), allocatable :: project
        class(parameters), allocatable :: params
        class(image),      allocatable :: volume
        type(refine3D_provenance) :: reference_record
        type(provenance_stamp)    :: stamp
        type(string)              :: sigma, chain, files(3), halves(2), merged, fsc, checked_fsc, record
        character(len=256)        :: message
        integer                   :: i, status, unit
        logical                   :: valid, support_verified
        write(*,'(A)') 'test_provenance'
        allocate(project, params, volume)
        call project%projinfo%new(1, is_ptcl=.false.)
        call project%projinfo%set(1, 'projname', 'provenance')
        call project%os_stk%new(1, is_ptcl=.false.)
        call project%os_stk%set(1, 'stk', 'particles.mrc')
        call project%os_ptcl3D%new(4, is_ptcl=.true.)
        do i = 1,4
            call project%os_ptcl3D%set(i, 'stkind', 1)
            call project%os_ptcl3D%set(i, 'indstk', i)
            call project%os_ptcl3D%set_state(i, 1)
            call project%os_ptcl3D%set(i, 'eo', mod(i,2))
            call project%os_ptcl3D%set(i, 'updatecnt', 1)
            call project%os_ptcl3D%set_euler(i, [real(i), 20., 30.])
            call project%os_ptcl3D%set_shift(i, [0., 0.])
        enddo
        params%oritype = 'ptcl3D'
        params%projfile = 'producer.simple'
        params%box_crop = BOX
        params%smpd_crop = SMPD
        params%mskdiam = 12.
        params%l_ml_reg = .false.
        params%l_nonuniform = .false.
        sigma = 'provenance_sigma.bin'
        call arr2file([1.,2.], sigma)
        call publish_reuse_provenance(params, project, project%os_ptcl3D, 'sigma', sigma, [sigma])
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'sigma', sigma, [sigma], message)
        call assert_true(valid, 'provenance: unchanged sigma producer identity')
        call project%os_ptcl3D%set(1, 'eo', 0)
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'sigma', sigma, [sigma], message)
        call assert_false(valid, 'provenance: changed half assignment')
        call project%os_ptcl3D%set(1, 'eo', 1)
        call project%os_ptcl3D%set_state(1, 0)
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'sigma', sigma, [sigma], message)
        call assert_false(valid, 'provenance: changed active population')
        call project%os_ptcl3D%set_state(1, 1)
        call project%os_ptcl3D%set(1, 'indstk', 2)
        call project%os_ptcl3D%set(2, 'indstk', 1)
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'sigma', sigma, [sigma], message)
        call assert_false(valid, 'provenance: reordered particle rows')
        call project%os_ptcl3D%set(1, 'indstk', 1)
        call project%os_ptcl3D%set(2, 'indstk', 2)
        params%mskdiam = 14.
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'sigma', sigma, [sigma], message)
        call assert_false(valid, 'provenance: changed noise mask setting')
        params%mskdiam = 12.
        call project%os_ptcl3D%set(1, 'dfx', 1.)
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'sigma', sigma, [sigma], message)
        call assert_false(valid, 'provenance: changed observation CTF')
        call project%os_ptcl3D%set(1, 'dfx', 0.)
        call project%os_ptcl3D%set_euler(1, [2.,20.,30.])
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'sigma', sigma, [sigma], message)
        call assert_true(valid, 'provenance: sigma generation may lag poses')
        call project%os_ptcl3D%set_euler(1, [1.,20.,30.])
        chain = 'provenance_chain.txt'
        files(1) = chain
        files(2) = 'provenance_chain_even.bin'
        files(3) = 'provenance_chain_odd.bin'
        do i = 1,3
            call arr2file([real(i),0.], files(i))
        enddo
        call publish_reuse_provenance(params, project, project%os_ptcl3D, 'chain', chain, files)
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'chain', chain, files, message)
        call assert_true(valid, 'provenance: unchanged chain producer identity')
        ! a record stamped now and written after the producer moved on is the record written now
        record = provenance_file(chain)
        call simple_copy_file(record, string('provenance_chain_record_now.txt'))
        call stamp_reuse_provenance(params, project, project%os_ptcl3D, 'chain', stamp)
        call project%os_ptcl3D%set_euler(2, [9.,20.,30.])
        params%which_iter = params%which_iter + 3
        call publish_stamped_provenance(stamp, chain, files)
        call assert_true(same_file_bytes('provenance_chain_record_now.txt', record%to_char()), &
            &'provenance: a stamped record is the record of its stamping time')
        call project%os_ptcl3D%set_euler(2, [2.,20.,30.])
        params%which_iter = params%which_iter - 3
        call stamp%kill
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'chain', chain, files, message)
        call assert_true(valid, 'provenance: a stamped chain record validates')
        call project%os_ptcl3D%set(1, 'updatecnt', 0)
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'chain', chain, files, message)
        call assert_false(valid, 'provenance: changed represented population')
        call project%os_ptcl3D%set(1, 'updatecnt', 1)
        call project%os_ptcl3D%set_euler(1, [2.,20.,30.])
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'chain', chain, files, message)
        call assert_false(valid, 'provenance: changed chain producer poses')
        call project%os_ptcl3D%set_euler(1, [1.,20.,30.])
        call arr2file([0.,1.], chain)
        valid = reuse_provenance_matches(params, project, project%os_ptcl3D, 'chain', chain, files, message)
        call assert_false(valid, 'provenance: changed chain generation with equal byte count')
        merged = 'provenance_reference.mrc'
        halves(1) = 'provenance_reference_even.mrc'
        halves(2) = 'provenance_reference_odd.mrc'
        fsc = 'provenance_fsc.bin'
        call volume%new([BOX,BOX,BOX], SMPD)
        call volume%write(merged)
        call volume%write(halves(1))
        call volume%write(halves(2))
        call arr2file([1.,0.5], fsc)
        call begin_reference_set(merged)
        call publish_reference_set(params, project, project%os_ptcl3D, 1, merged, halves, fsc, 0.)
        call reference_record%new(merged, 'reference', message)
        status = reference_record%validate_reference_set(checked_fsc, support_verified, message)
        call assert_int(REFSET_OK, status, 'provenance: complete reference set')
        call assert_true(reference_set_usable(merged, message), 'startup: a complete reference set may start a run')
        valid = reference_record%reference_matches_project(project, 1, .false., message)
        call assert_true(valid, 'reference: recorded continuation identity')
        call project%os_ptcl3D%set(1, 'eo', 0)
        call reference_record%new(merged, 'reference', message)
        valid = reference_record%reference_matches_project(project, 1, .true., message)
        call assert_false(valid, 'reference: explicit input cannot bypass same-lineage half changes')
        call project%os_ptcl3D%set(1, 'eo', 1)
        call project%os_ptcl3D%set_state(1, 0)
        call reference_record%new(merged, 'reference', message)
        valid = reference_record%reference_matches_project(project, 1, .false., message)
        call assert_false(valid, 'reference: changed active population')
        call project%os_ptcl3D%set_state(1, 1)
        call reference_record%new(merged, 'reference', message)
        valid = reference_record%reference_matches_project(project, 2, .false., message)
        call assert_false(valid, 'reference: different selected producer state')
        call project%os_ptcl3D%set_euler(1, [2.,20.,30.])
        call reference_record%new(merged, 'reference', message)
        valid = reference_record%reference_matches_project(project, 1, .false., message)
        call assert_true(valid, 'reference: starting poses may differ from lagged reference poses')
        call project%os_ptcl3D%set_euler(1, [1.,20.,30.])
        call project%os_ptcl3D%set(1, 'indstk', 2)
        call project%os_ptcl3D%set(2, 'indstk', 1)
        call reference_record%new(merged, 'reference', message)
        valid = reference_record%reference_matches_project(project, 1, .true., message)
        call assert_false(valid, 'reference: reordered rows are not an independent external lineage')
        call project%os_ptcl3D%set(1, 'indstk', 1)
        call project%os_ptcl3D%set(2, 'indstk', 2)
        call project%projinfo%set(1, 'projname', 'independent')
        call reference_record%new(merged, 'reference', message)
        valid = reference_record%reference_matches_project(project, 1, .false., message)
        call assert_false(valid, 'reference: registered input requires its particle lineage')
        call reference_record%new(merged, 'reference', message)
        valid = reference_record%reference_matches_project(project, 1, .true., message)
        call assert_true(valid, 'reference: independent explicit input keeps its trusted external contract')
        call project%projinfo%set(1, 'projname', 'provenance')
        record = support_provenance_fname(merged)
        call arr2file([1.], record)
        call reference_record%new(merged, 'reference', message)
        status = reference_record%validate_reference_set(checked_fsc, support_verified, message)
        call assert_int(REFSET_OK, status, 'provenance: extra sidecar does not alter the recorded base set')
        call assert_false(support_verified, 'provenance: unrecorded support sidecar is not trusted')
        call arr2file([0.5,1.], fsc)
        call reference_record%new(merged, 'reference', message)
        status = reference_record%validate_reference_set(checked_fsc, support_verified, message)
        call assert_int(REFSET_INVALID, status, 'provenance: stale FSC with equal byte count')
        ! A startup seed can be rebuilt more than once before the next set of half-maps is published.
        call arr2file([1.,0.5], fsc)
        call certify_spherical_fsc(fsc, 1, BOX, SMPD, 12., 1, 4., 'nu')
        call preserve_reference_fsc(merged, fsc)
        call arr2file([0.5,1.], fsc)
        call del_file(fsc//'.sphere')
        call preserve_reference_fsc(merged, fsc)
        call reference_record%new(merged, 'reference', message)
        status = reference_record%validate_reference_set(checked_fsc, support_verified, message)
        call assert_int(REFSET_OK, status, 'startup: the published reference still validates after a second seed')
        call assert_true(spherical_fsc_valid(checked_fsc, 1, BOX, SMPD, 12.), 'startup: the producer FSC keeps its certificate')
        if( status == REFSET_OK )then
            call arr2file([0.5,1.], checked_fsc)
            call reference_record%new(merged, 'reference', message)
            status = reference_record%validate_reference_set(checked_fsc, support_verified, message)
            call assert_int(REFSET_INVALID, status, 'startup: changing the preserved FSC invalidates its reference')
        endif
        call begin_reference_set(merged)
        call assert_false(file_exists(merged//'.fsc'), 'startup: the next publication releases the preserved FSC')
        call assert_false(file_exists(merged//'.fsc.sphere'), 'startup: the next publication releases the FSC certificate')
        call reference_record%new(merged, 'reference', message)
        status = reference_record%validate_reference_set(checked_fsc, support_verified, message)
        call assert_int(REFSET_INVALID, status, 'provenance: interrupted publication is not legacy')
        call assert_false(reference_set_usable(merged, message), 'startup: an interrupted publication may not start a run')
        record = provenance_pending_file(merged)
        call del_file(record)
        call reference_record%new(merged, 'reference', message)
        status = reference_record%validate_reference_set(checked_fsc, support_verified, message)
        call assert_int(REFSET_LEGACY, status, 'provenance: unrecorded legacy base pair')
        call assert_true(reference_set_usable(merged, message), 'startup: an unrecorded base pair may start a run')
        record = provenance_file(merged)
        call fopen(unit, file=record, status='replace', action='write')
        write(unit,'(A)') '2 reference 4 1 1 16 1.5 4 1 2 3 4 5 6 7'
        call fclose(unit)
        call reference_record%new(merged, 'reference', message)
        status = reference_record%validate_reference_set(checked_fsc, support_verified, message)
        call assert_int(REFSET_INVALID, status, 'provenance: version 2 reference is refused')
        call assert_true(index(message, 'regenerate') > 0, 'provenance: obsolete reference reports how to recover')
        call assert_false(reference_set_usable(merged, message), 'startup: a version 2 reference may not start a run')
        call assert_true(index(message, 'regenerate') > 0, 'startup: the refusal of an obsolete reference says how to recover')
        call reference_record%kill
        call reference_record%kill
        status = reference_record%validate_reference_set(checked_fsc, support_verified, message)
        call assert_int(REFSET_INVALID, status, 'provenance: killed record cannot be reused')
        call project%kill()
        call volume%kill()
    end subroutine test_provenance
end submodule simple_refine3D_provenance_tester
