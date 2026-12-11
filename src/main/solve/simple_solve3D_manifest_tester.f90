!@descr: unit tests of the solve3D run manifest (simple_solve3D_manifest)
! Manifest round trip and refusals, registration, >256-char paths, replay onto a cmdline and
! frozen-project validation (CTF change: dfx only); in-memory projects, one 8^3 map and a
! committed canonical sigma2 state with blanks in its name.
module simple_solve3D_manifest_tester
use, intrinsic :: iso_fortran_env, only: int64, real32
use simple_defs,                   only: STDLEN
use simple_string,                 only: string
use simple_fileio,                 only: del_file, file_exists, fopen, fclose
use simple_syslib,                 only: simple_mkdir, simple_rmdir
use simple_image,                  only: image
use simple_cmdline,                only: cmdline
use simple_sp_project,             only: sp_project
use simple_ptcl_layout,            only: ptcl_layout_digest
use simple_sigma2_state_file,      only: sigma2_state_header, sigma2_state_init_header, &
    &sigma2_state_create_candidate, sigma2_state_write_particles, sigma2_state_write_global, &
    &sigma2_state_read_header, sigma2_state_publish, sigma2_state_digest_begin, &
    &sigma2_state_digest_text, SIGMA2_PROV_RESIDUAL
use simple_solve3D_manifest,       only: solve3D_manifest, solve3D_stage_record, manifest_records_input, &
    &manifest_overridable_input
use simple_test_utils
implicit none
private
public :: run_all_solve3D_manifest_tests

character(len=*), parameter :: MAN_FNAME   = 'tmp_solve3D_manifest_tester.txt'
character(len=*), parameter :: MAN_FNAME2  = 'tmp_solve3D_manifest_tester_2.txt'
character(len=*), parameter :: PROJ_FNAME  = 'tmp_solve3D_manifest_tester.simple'
character(len=*), parameter :: VOL_FNAME   = 'tmp_solve3D_manifest_tester_vol.mrc'
character(len=*), parameter :: SIGMA_FNAME = 'tmp solve3D manifest tester sigma2.bin'
character(len=*), parameter :: RUN_ID      = 'solve3D_20260926T120000.000_1'
integer,          parameter :: NPTCLS      = 12
integer,          parameter :: NLADDER     = 8

contains

    subroutine run_all_solve3D_manifest_tests()
        write(*,'(A)') '**** running all solve3D manifest tests ****'
        call test_round_trip()
        call test_file_refusals()
        call test_registration()
        call test_long_paths()
        call test_replay()
        call test_overridable_inputs()
        call test_frozen_validation()
        call test_carried_bundle_artifact()
        call del_file(VOL_FNAME)
        call del_file(SIGMA_FNAME)
    end subroutine run_all_solve3D_manifest_tests

    ! ---- fixtures -------------------------------------------------------------

    !> NLADDER stages with distinct values in every field
    function ladder() result( stages )
        type(solve3D_stage_record) :: stages(NLADDER)
        integer                    :: i
        do i = 1, NLADDER
            stages(i)%lp_planned     = 20. - real(i)
            stages(i)%lp_emitted     = 20. - real(i) - 0.25
            stages(i)%lpstop_emitted = merge(0., 20. - real(i), i >= 6)
            stages(i)%box_crop       = 64 + 8*i
            stages(i)%smpd_crop      = 1.3 * 128. / real(64 + 8*i)
            stages(i)%scale          = real(64 + 8*i) / 128.
            stages(i)%trslim         = 0.1 * real(i)
            stages(i)%frc_crit       = 0.5
            stages(i)%l_autoscale    = i < NLADDER
            stages(i)%l_lpset        = mod(i,2) == 0
        enddo
    end function ladder

    !> a completed eligible solve3D run of nstates over spproj, built the way
    !! exec_solve3D builds it; its artifacts are those spproj registers
    subroutine make_manifest( man, spproj, nstates, vol1, bundle, nu_stage, gold_std_stage, envfsc )
        type(solve3D_manifest),     intent(inout) :: man
        type(sp_project),           intent(inout) :: spproj
        integer,                    intent(in)    :: nstates
        character(len=*), optional, intent(in)    :: vol1     !< the starting-volume input (a path)
        character(len=*), optional, intent(in)    :: bundle   !< an add-on's carried bundle manifest
        integer,          optional, intent(in)    :: nu_stage !< the nu_stage given on the run's command line
        integer,          optional, intent(in)    :: gold_std_stage
        character(len=*), optional, intent(in)    :: envfsc   !< the envfsc given on the run's command line
        type(cmdline) :: cl
        call man%new(RUN_ID, 'solve3D', .true., spproj)
        call man%set_solution(nstates, 'c3', 128, 1.3, 180.)
        call man%set_sampling(10000, 8000, 1., .true.)
        call man%set_stage_line(.false., 0., .true., 6.)
        call man%set_ladder(1, 5, ladder())
        call cl%set('pgrp',        'c3')
        call cl%set('lpstop',      6.)
        call cl%set('balance',     'cavg')
        call cl%set('nclust',      12)
        call cl%set('cont_view',   'lm')
        call cl%set('nspace',      600)
        call cl%set('sigma2_anneal', 'yes')
        if( present(vol1) )then
            call cl%set('vol1',    vol1)
        else
            call cl%set('vol1',    '/abs/refs/startvol_state01.mrc')
        endif
        if( present(nu_stage) ) call cl%set('nu_stage', nu_stage)
        if( present(gold_std_stage) ) call cl%set('gold_std_stage', gold_std_stage)
        if( present(envfsc) )then
            call cl%set('automsk', 'density')
            call cl%set('envfsc',  envfsc)
        endif
        call cl%set('nthr',        8) ! not a manifest input key
        call man%record_inputs(cl)
        if( present(bundle) )then
            call man%record_artifacts(spproj, string(bundle))
        else
            call man%record_artifacts(spproj)
        endif
        call cl%kill
    end subroutine make_manifest

    !> a particle project of NPTCLS rows in two stacks with CTF parameters, a
    !! registered state-1 map and a registered sigma2 state file
    subroutine make_project( spproj )
        type(sp_project), intent(inout) :: spproj
        integer :: i, istk
        call spproj%kill
        call spproj%projinfo%new(1, is_ptcl=.false.)
        call spproj%projinfo%set(1, 'projname', 'tester_project')
        call spproj%os_stk%new(2, is_ptcl=.false.)
        do istk = 1, 2
            call spproj%os_stk%set(istk, 'stk',   'stack_'//char(48+istk)//'.mrcs')
            call spproj%os_stk%set(istk, 'fromp', (istk-1)*NPTCLS/2 + 1)
            call spproj%os_stk%set(istk, 'top',   istk*NPTCLS/2)
            call spproj%os_stk%set(istk, 'nptcls_stk', NPTCLS/2)
            call spproj%os_stk%set(istk, 'box',   64)
            call spproj%os_stk%set(istk, 'smpd',  1.3)
            call spproj%os_stk%set(istk, 'ctf',   'yes')
            call spproj%os_stk%set(istk, 'kv',    300.)
            call spproj%os_stk%set(istk, 'cs',    2.7)
            call spproj%os_stk%set(istk, 'fraca', 0.1)
        enddo
        call spproj%os_ptcl3D%new(NPTCLS, is_ptcl=.true.)
        call spproj%os_ptcl2D%new(NPTCLS, is_ptcl=.true.)
        do i = 1, NPTCLS
            istk = merge(1, 2, i <= NPTCLS/2)
            call spproj%os_ptcl3D%set(i, 'stkind', istk)
            call spproj%os_ptcl3D%set(i, 'indstk', i - (istk-1)*NPTCLS/2)
            call spproj%os_ptcl3D%set(i, 'dfx',    1.0 + 0.1*real(i))
            call spproj%os_ptcl3D%set(i, 'dfy',    1.1 + 0.1*real(i))
            call spproj%os_ptcl3D%set(i, 'angast', 10.)
            call spproj%os_ptcl3D%set_state(i, 1)
        enddo
        spproj%os_ptcl2D = spproj%os_ptcl3D
        call write_volume(VOL_FNAME, 1.)
        call spproj%add_vol2os_out(string(VOL_FNAME), 1.3, 1, 'vol')
        call write_sigma_state(SIGMA_FNAME, spproj)
        call spproj%projinfo%set(1, 'sigma2_state', SIGMA_FNAME)
    end subroutine make_project

    !> A small committed sigma2 state. Its header layout identity belongs to
    !! spproj; its global spectra and particle section are independently mutable.
    subroutine write_sigma_state( fname, spproj, generation )
        character(len=*),         intent(in)    :: fname
        type(sp_project),         intent(inout) :: spproj
        integer(int64), optional, intent(in)    :: generation
        type(sigma2_state_header) :: header
        type(string)              :: candidate
        real(real32)              :: spectra(3,NPTCLS), globals(3,2)
        integer(int64)            :: gen
        character(len=STDLEN)     :: msg
        integer                   :: i, status
        gen = 1_int64
        if( present(generation) ) gen = generation
        candidate = trim(fname)//'.next'
        call del_file(candidate)
        call del_file(fname)
        call sigma2_state_init_header(header, 1, 3, NPTCLS, 8, 1.3, gen, &
            &ptcl_layout_digest(spproj, spproj%os_ptcl3D), SIGMA2_PROV_RESIDUAL)
        call sigma2_state_create_candidate(candidate%to_char(), header, status, msg)
        call assert_int(0, status, 'create manifest sigma2 fixture: '//trim(msg))
        do i = 1, NPTCLS
            spectra(:,i) = real([i, 2*i, 3*i], real32)
        enddo
        globals(:,1) = [6.0_real32, 12.0_real32, 18.0_real32]
        globals(:,2) = [7.0_real32, 14.0_real32, 21.0_real32]
        call sigma2_state_write_particles(candidate%to_char(), 1, spectra, status, msg)
        call assert_int(0, status, 'write manifest sigma2 particle fixture: '//trim(msg))
        call sigma2_state_write_global(candidate%to_char(), globals, status, msg)
        call assert_int(0, status, 'write manifest sigma2 global spectra fixture: '//trim(msg))
        call sigma2_state_publish(candidate%to_char(), fname, status, msg)
        call assert_int(0, status, 'publish manifest sigma2 fixture: '//trim(msg))
        call candidate%kill
    end subroutine write_sigma_state

    !> Change one payload value without changing the file shape or header.
    !! Neither global-spectra nor particle values affect the cheap signature.
    subroutine overwrite_sigma_value( fname, particle_value, value )
        character(len=*), intent(in) :: fname
        logical,          intent(in) :: particle_value
        real(real32),     intent(in) :: value
        type(sigma2_state_header) :: header
        character(len=STDLEN)     :: msg
        integer(int64)            :: pos
        integer                   :: funit, io_stat, status
        call sigma2_state_read_header(fname, header, status, msg)
        call assert_int(0, status, 'read manifest sigma2 fixture header: '//trim(msg))
        if( status /= 0 ) return
        pos = merge(header%particle_offset, header%global_offset, particle_value)
        open(newunit=funit, file=trim(fname), access='stream', form='unformatted', &
            &status='old', action='readwrite', iostat=status)
        if( status == 0 )then
            write(funit, pos=pos, iostat=status) value
            if( status == 0 ) flush(funit)
            close(funit, iostat=io_stat)
            if( status == 0 ) status = io_stat
        endif
        call assert_int(0, status, 'overwrite manifest sigma2 fixture value')
    end subroutine overwrite_sigma_value

    subroutine write_volume( fname, val )
        character(len=*), intent(in) :: fname
        real,             intent(in) :: val
        type(image) :: vol
        real        :: rmat(8,8,8)
        rmat = val
        call vol%new([8,8,8], 1.3, wthreads=.false.)
        call vol%set_rmat(rmat, .false.)
        call vol%write(string(fname), del_if_exists=.true.)
        call vol%kill
    end subroutine write_volume

    !> a written manifest as lines, for tampering
    subroutine read_lines( fname, lines, n )
        character(len=*),    intent(in)  :: fname
        character(len=1024), intent(out) :: lines(:)
        integer,             intent(out) :: n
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
    end subroutine read_lines

    subroutine write_lines( fname, lines )
        character(len=*),    intent(in) :: fname
        character(len=1024), intent(in) :: lines(:)
        integer :: funit, io_stat, i
        call fopen(funit, file=string(fname), status='REPLACE', action='WRITE', iostat=io_stat)
        do i = 1, size(lines)
            write(funit,'(A)') trim(lines(i))
        enddo
        call fclose(funit)
    end subroutine write_lines

    !> records followed by the checksum line the writer would give them
    subroutine write_with_checksum( fname, lines )
        character(len=*),    intent(in) :: fname
        character(len=1024), intent(in) :: lines(:)
        character(len=1024) :: str
        integer(int64)      :: checksum
        integer             :: i
        checksum = sigma2_state_digest_begin()
        do i = 1, size(lines)
            call sigma2_state_digest_text(checksum, trim(lines(i)))
        enddo
        write(str,'(I0)') checksum
        str = 'checksum '//trim(str)
        call write_lines(fname, [lines, [str]])
    end subroutine write_with_checksum

    !> the text file holds the line
    logical function file_contains( fname, line ) result( l_found )
        character(len=*), intent(in) :: fname, line
        character(len=1024) :: lines(256)
        integer             :: n, i
        call read_lines(fname, lines, n)
        l_found = .false.
        do i = 1, n
            if( trim(lines(i)) == trim(line) ) l_found = .true.
        enddo
    end function file_contains

    !> the two text files hold the same lines
    logical function same_text( fname1, fname2 ) result( l_same )
        character(len=*), intent(in) :: fname1, fname2
        character(len=1024) :: lines1(256), lines2(256)
        integer             :: n1, n2
        call read_lines(fname1, lines1, n1)
        call read_lines(fname2, lines2, n2)
        l_same = n1 == n2 .and. n1 > 0
        if( l_same ) l_same = all(lines1(1:n1) == lines2(1:n2))
    end function same_text

    ! ---- tests ----------------------------------------------------------------

    subroutine test_round_trip()
        type(solve3D_manifest)     :: man, back
        type(solve3D_stage_record) :: a, b, stages(NLADDER)
        type(sp_project)           :: spproj
        type(string)               :: path
        character(len=STDLEN)      :: msg
        logical                    :: found, l_same_stages
        integer                    :: status, i
        write(*,'(A)') 'test_round_trip'
        call make_project(spproj)
        call make_manifest(man, spproj, 2)
        call man%write(string(MAN_FNAME), status, msg)
        call assert_int(0, status, 'a manifest is written: '//trim(msg))
        call assert_false(file_exists(MAN_FNAME//'.tmp'), 'the atomic write leaves no temporary file')
        call back%read(string(MAN_FNAME), status, msg)
        call assert_int(0, status, 'a written manifest reads back: '//trim(msg))
        call assert_string_eq(MAN_FNAME, back%get_fname(), 'the manifest knows the file it was read from')
        ! identity, solution, sampling, stage line, ladder, inputs and
        ! artifacts: the manifest read back is written again record for record
        call back%write(string(MAN_FNAME2), status, msg)
        call assert_true(same_text(MAN_FNAME, MAN_FNAME2), 'every manifest record round trips exactly')
        call assert_true(file_contains(MAN_FNAME2, 'input sigma2_anneal yes'), 'scoring annealing is recorded as run provenance')
        call assert_char(RUN_ID, trim(back%get_run_id()), 'run identifier round trip')
        call assert_int(2,   back%get_nstates(), 'nstates round trip')
        call assert_int(128, back%get_box(),     'box round trip')
        call assert_real(1.3, back%get_smpd(), 0., 'smpd round trip (exact)')
        call assert_int(5, back%get_last_stage(), 'last stage round trip')
        call assert_int(NLADDER, back%get_nstages(), 'ladder length round trip')
        stages = ladder()
        l_same_stages = .true.
        do i = 1, NLADDER
            a = stages(i)
            b = back%get_stage(i)
            l_same_stages = l_same_stages .and. a%lp_planned == b%lp_planned .and. a%lp_emitted == b%lp_emitted .and. &
                &a%lpstop_emitted == b%lpstop_emitted .and. a%box_crop == b%box_crop .and. a%smpd_crop == b%smpd_crop &
                &.and. a%scale == b%scale .and. a%trslim == b%trslim .and. a%frc_crit == b%frc_crit .and. &
                &(a%l_autoscale .eqv. b%l_autoscale) .and. (a%l_lpset .eqv. b%l_lpset)
        enddo
        call assert_true(l_same_stages, 'every ladder field round trips exactly')
        call assert_true(file_contains(MAN_FNAME2, 'input vol1 /abs/refs/startvol_state01.mrc'), &
            &'a path-valued input round trips with its slashes')
        ! artifacts: the registered map, and the sigma2 state, whose path has blanks
        call assert_true(back%matches_artifact('vol', 1, string(VOL_FNAME)), 'the state map is recorded with its digest')
        call assert_false(back%matches_artifact('vol', 2, string(VOL_FNAME)), 'no map is recorded for an unregistered state')
        call back%get_artifact('sigma2_state', 0, path, found)
        call assert_true(found, 'the registered sigma2 state is recorded')
        if( found )then
            call assert_true(back%matches_artifact('sigma2_state', 0, path), &
                &'an artifact path with blanks round trips to the file it names')
            call overwrite_sigma_value(SIGMA_FNAME, .true., 99.0_real32)
            call assert_true(back%matches_artifact('sigma2_state', 0, path), &
                &'sigma2 manifest validation does not hash the particle payload')
            call overwrite_sigma_value(SIGMA_FNAME, .false., 99.0_real32)
            call assert_true(back%matches_artifact('sigma2_state', 0, path), &
                &'sigma2 manifest validation does not hash the global spectra')
            call write_sigma_state(SIGMA_FNAME, spproj, generation=2_int64)
            call assert_false(back%matches_artifact('sigma2_state', 0, path), &
                &'sigma2 manifest validation checks the committed generation')
        endif
        call del_file(MAN_FNAME)
        call del_file(MAN_FNAME2)
        call man%kill
        call back%kill
        call spproj%kill
        call path%kill
    end subroutine test_round_trip

    subroutine test_file_refusals()
        type(solve3D_manifest) :: man, back
        type(sp_project)       :: spproj
        type(cmdline)          :: cl
        character(len=1024)    :: lines(256), tampered(256)
        character(len=STDLEN)  :: msg
        integer                :: status, n, i, iend
        write(*,'(A)') 'test_file_refusals'
        call make_project(spproj)
        call make_manifest(man, spproj, 2)
        call man%write(string(MAN_FNAME), status, msg)
        call read_lines(MAN_FNAME, lines, n)
        iend = 0
        do i = 1, n
            if( trim(lines(i)) == 'end' ) iend = i
        enddo
        call assert_int(n-1, iend, 'the end marker precedes the checksum line')
        ! the tester's checksum is the writer's
        call write_with_checksum(MAN_FNAME, lines(1:iend))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_int(0, status, 'records re-checksummed by the tester read back: '//trim(msg))
        ! not a manifest
        tampered(1:n) = lines(1:n)
        tampered(1) = 'solve3D_addon_frozen_context 1'
        call write_lines(MAN_FNAME, tampered(1:n))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0, 'a file of another schema is refused')
        ! truncations
        call write_lines(MAN_FNAME, lines(1:n-1))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0, 'a manifest without its checksum is refused')
        call write_lines(MAN_FNAME, lines(1:n/2))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0, 'a manifest truncated in the middle is refused')
        ! checksum: one changed value
        tampered(1:n) = lines(1:n)
        do i = 1, n
            if( lines(i)(1:6) == 'nrows ' ) tampered(i) = 'nrows 13'
        enddo
        call write_lines(MAN_FNAME, tampered(1:n))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0, 'a changed record fails the checksum')
        call assert_true(index(msg, 'checksum') > 0, 'the refusal names the checksum')
        ! unknown field
        tampered(1:n+1) = [lines(1:iend-1), [character(len=1024) :: 'frozen_rows 1 2 3'], lines(iend:n)]
        call write_lines(MAN_FNAME, tampered(1:n+1))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0 .and. index(msg, 'unknown') > 0, 'an unknown field is refused')
        ! an input key the manifest does not record, with a valid checksum
        tampered(1:iend) = [lines(1:iend-2), [character(len=1024) :: 'input nthr 8'], lines(iend-1:iend-1)]
        tampered(iend+1) = lines(iend)
        call write_with_checksum(MAN_FNAME, tampered(1:iend+1))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0 .and. index(msg, 'input key') > 0, 'an unknown input key is refused')
        ! the retired sigma_est key, recorded by an earlier build of manifest version 2
        tampered(1:iend) = [lines(1:iend-2), [character(len=1024) :: 'input sigma_est global'], lines(iend-1:iend-1)]
        tampered(iend+1) = lines(iend)
        call write_with_checksum(MAN_FNAME, tampered(1:iend+1))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0 .and. index(msg, 'input key') > 0, 'a recorded sigma_est is an unknown input key')
        ! a field of a removed feature is unknown: no backwards compatibility (release 4)
        tampered(1:iend+1) = [lines(1:iend-2), [character(len=1024) :: 'ptcl_src raw'], lines(iend-1:iend)]
        call write_with_checksum(MAN_FNAME, tampered(1:iend+1))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0 .and. index(msg, 'unknown') > 0, 'a field of a removed feature is refused')
        tampered(1:iend+1) = [lines(1:iend-2), [character(len=1024) :: 'split_stage 6'], lines(iend-1:iend)]
        call write_with_checksum(MAN_FNAME, tampered(1:iend+1))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0 .and. index(msg, 'unknown') > 0, 'the removed docked split stage is refused')
        ! records after the end marker
        tampered(1:n+1) = [lines(1:iend), [character(len=1024) :: 'nrows 12'], lines(iend+1:n)]
        call write_lines(MAN_FNAME, tampered(1:n+1))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0, 'records after the end marker are refused')
        ! records after the checksum line
        call write_lines(MAN_FNAME, [lines(1:n), [character(len=1024) :: 'nrows 12']])
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0 .and. index(msg, 'after its checksum') > 0, 'records after the checksum are refused')
        ! an incomplete run, even with a valid checksum
        tampered(1:iend) = lines(1:iend)
        do i = 1, iend
            if( lines(i)(1:7) == 'status ' ) tampered(i) = 'status incomplete'
        enddo
        call write_with_checksum(MAN_FNAME, tampered(1:iend))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0 .and. index(msg, 'completed run') > 0, &
            &'a manifest of an incomplete run is refused')
        ! a missing file
        call del_file(MAN_FNAME)
        call back%read(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0, 'a missing manifest is refused')
        ! an input value the format cannot hold: no manifest, no stop
        call make_manifest(man, spproj, 2)
        call cl%set('vol1', 'start vol.mrc')
        call man%record_inputs(cl)
        call man%write(string(MAN_FNAME), status, msg)
        call assert_true(status /= 0 .and. .not. file_exists(MAN_FNAME), &
            &'an input with blanks leaves the manifest unpublished with a status')
        call cl%kill
        call man%kill
        call back%kill
        call spproj%kill
    end subroutine test_file_refusals

    subroutine test_registration()
        type(solve3D_manifest) :: man, other, back
        type(sp_project)       :: spproj
        character(len=STDLEN)  :: msg
        integer                :: status
        write(*,'(A)') 'test_registration'
        call make_project(spproj)
        call make_manifest(man, spproj, 1)
        call man%write(string(MAN_FNAME), status, msg)
        call back%read_registered(spproj, string(PROJ_FNAME), status, msg)
        call assert_true(status /= 0, 'a project without a registration has no manifest')
        ! a bare name, next to the project file
        call man%register(spproj, MAN_FNAME)
        call back%read_registered(spproj, string(PROJ_FNAME), status, msg)
        call assert_int(0, status, 'a registered manifest is read: '//trim(msg))
        call assert_char(RUN_ID, trim(back%get_run_id()), 'the registered manifest is the run''s')
        call back%read_registered(spproj, string('/some/run/proj.simple'), status, msg)
        call assert_true(status /= 0 .and. index(msg, '/some/run/'//MAN_FNAME) > 0, &
            &'a bare name resolves against the project file''s own directory')
        ! an absolute registration
        call man%register(spproj, '/elsewhere/m.txt')
        call back%read_registered(spproj, string(PROJ_FNAME), status, msg)
        call assert_true(status /= 0 .and. index(msg, '/elsewhere/m.txt') > 0, 'an absolute registration is kept')
        ! the same file registered for another run
        call other%new('another_run', 'solve3D', .true., spproj)
        call other%register(spproj, MAN_FNAME)
        call back%read_registered(spproj, string(PROJ_FNAME), status, msg)
        call assert_true(status /= 0, 'a manifest of another registered run identifier is refused')
        call del_file(MAN_FNAME)
        call man%kill
        call other%kill
        call back%kill
        call spproj%kill
    end subroutine test_registration

    ! paths longer than the old 256-character record fields: the sigma2 state under a
    ! deep directory (an artifact, with blanks in its name) and a long path-valued input
    ! are recorded, read back and written again whole
    subroutine test_long_paths()
        character(len=*), parameter :: DIR1       = 'tmp_solve3D_manifest_tester_'//repeat('a', 120)
        character(len=*), parameter :: DIR2       = DIR1//'/'//repeat('b', 120)
        character(len=*), parameter :: LONG_SIGMA = DIR2//'/tester sigma2 with blanks.bin'
        character(len=*), parameter :: LONG_VOL1  = '/abs/'//repeat('refs/', 60)//'startvol_state01.mrc'
        type(solve3D_manifest) :: man, back
        type(sp_project)       :: spproj
        type(string)           :: path
        character(len=STDLEN)  :: msg
        logical                :: found
        integer                :: status
        write(*,'(A)') 'test_long_paths'
        call simple_mkdir(DIR1)
        call simple_mkdir(DIR2)
        call make_project(spproj)
        call write_sigma_state(LONG_SIGMA, spproj)
        call spproj%projinfo%set(1, 'sigma2_state', LONG_SIGMA)
        call make_manifest(man, spproj, 2, vol1=LONG_VOL1)
        call man%write(string(MAN_FNAME), status, msg)
        call assert_int(0, status, 'a manifest with paths over 256 characters is written: '//trim(msg))
        call back%read(string(MAN_FNAME), status, msg)
        call assert_int(0, status, 'a manifest with paths over 256 characters reads back: '//trim(msg))
        call back%get_artifact('sigma2_state', 0, path, found)
        call assert_true(found, 'the sigma2 state under a deep directory is recorded')
        if( found )then
            ! the project registers the path absolute, so the recorded one only grows
            call assert_true(path%strlen() > 256 .and. path%ends_with_substr(LONG_SIGMA), &
                &'an artifact path over 256 characters round trips whole')
            call assert_true(back%matches_artifact('sigma2_state', 0, path), &
                &'the long artifact path names the recorded file')
        endif
        call assert_true(file_contains(MAN_FNAME, 'input vol1 '//LONG_VOL1), &
            &'a path-valued input over 256 characters is recorded whole')
        call back%write(string(MAN_FNAME2), status, msg)
        call assert_true(same_text(MAN_FNAME, MAN_FNAME2), 'a manifest with long paths round trips exactly')
        call del_file(MAN_FNAME)
        call del_file(MAN_FNAME2)
        call del_file(LONG_SIGMA)
        call simple_rmdir(DIR2)
        call simple_rmdir(DIR1)
        call man%kill
        call back%kill
        call spproj%kill
        call path%kill
    end subroutine test_long_paths

    subroutine test_replay()
        type(solve3D_manifest) :: man
        type(sp_project)       :: spproj
        type(cmdline)          :: cl, cl_nu
        write(*,'(A)') 'test_replay'
        call make_project(spproj)
        call make_manifest(man, spproj, 2)
        call cl%set('lp', 12.) ! a stale limit the replay drops
        call man%replay(cl)
        call assert_string_eq('lm', cl%get_carg('cont_view'), 'replay keeps the view solver')
        call assert_int(600, cl%get_iarg('nspace'), 'replay keeps the continuous bank size')
        call assert_false(manifest_records_input('rec_backend'), 'one reconstruction: no backend is recorded')
        call assert_int(12, cl%get_iarg('nclust'), 'a replayed input keeps its value')
        call assert_string_eq('c3',  cl%get_carg('pgrp'),        'the point group of the solution')
        call assert_string_eq('c3',  cl%get_carg('pgrp_start'),  'the search starts in the point group of the solution')
        call assert_false(cl%defined('lp'), 'lp is replayed only when it was on the stage line')
        call assert_real(6., cl%get_rarg('lpstop'), 0., 'lpstop from the stage line shape')
        call assert_real(180., cl%get_rarg('mskdiam'), 0., 'the mask diameter of the solution')
        call assert_int(2, cl%get_iarg('nstates'), 'the state layout of the solution')
        call assert_false(cl%defined('multivol_mode'), 'the replay sets no multi-volume mode: nstates selects it')
        call assert_int(5,     cl%get_iarg('nstages'), 'the ladder ends at the base run''s last stage')
        call assert_int(10000, cl%get_iarg('nsample'), 'the effective nsample')
        call assert_false(cl%defined('nthr'), 'a key outside the manifest inputs is not replayed')
        call assert_false(cl%defined('nu_stage'), 'a nu_stage the base run did not give is not replayed')
        call assert_false(cl%defined('gold_std_stage'), 'an ordinary run retains the default gold-standard start stage')
        call assert_false(cl%defined('envfsc'), 'an envfsc the base run did not give is not replayed')
        call assert_true(manifest_records_input('sigma2_anneal'), 'scoring annealing is a recorded input')
        call assert_false(cl%defined('sigma2_anneal'), 'add-on matching uses the frozen model noise without startup annealing')
        call assert_false(manifest_records_input('inpl_posterior'), 'the in-plane insertion has no key (cone, 2026-11-16)')
        call man%kill
        call make_manifest(man, spproj, 2, nu_stage=7)
        call man%replay(cl_nu)
        call assert_true(manifest_records_input('nu_stage'), 'nu_stage is a recorded input')
        call assert_int(7, cl_nu%get_iarg('nu_stage'), 'the NU start stage of the base run is replayed: the add-on filters as its base did')
        call cl_nu%kill
        call man%kill
        call make_manifest(man, spproj, 1, gold_std_stage=6)
        call man%replay(cl_nu)
        call assert_true(manifest_records_input('gold_std_stage'), 'gold_std_stage is a recorded input')
        call assert_false(manifest_overridable_input('gold_std_stage'), 'gold_std_stage follows the frozen solution')
        call assert_int(6, cl_nu%get_iarg('gold_std_stage'), 'the gold-standard start stage is replayed')
        call man%kill
        call cl_nu%kill
        call make_manifest(man, spproj, 1, gold_std_stage=9)
        call man%replay(cl_nu)
        call assert_int(9, cl_nu%get_iarg('gold_std_stage'), 'a switch deferred beyond the run is replayed')
        call cl_nu%kill
        call man%kill
        call make_manifest(man, spproj, 1, envfsc='yes')
        call man%replay(cl_nu)
        call assert_true(manifest_records_input('envfsc'), 'envfsc is a recorded input')
        call assert_false(manifest_overridable_input('envfsc'), 'envfsc follows the frozen solution')
        call assert_string_eq('density', cl_nu%get_carg('automsk'), 'the replayed mask comes with the FSC convention')
        call assert_string_eq('yes', cl_nu%get_carg('envfsc'), 'the iteration FSC convention of the base run is replayed')
        call cl_nu%kill
        call man%kill
        call spproj%kill
        call cl%kill
    end subroutine test_replay

    !> balance, nclust and mskdiam are replayed as the add-on's defaults and
    !! may be overridden from its command line; nothing else is overridable
    subroutine test_overridable_inputs()
        type(solve3D_manifest) :: man
        type(sp_project)       :: spproj
        type(cmdline)          :: cl, given
        write(*,'(A)') 'test_overridable_inputs'
        call assert_true(manifest_overridable_input('balance'), 'balance is overridable')
        call assert_true(manifest_overridable_input('nclust'),  'nclust is overridable')
        call assert_true(manifest_overridable_input('mskdiam'), 'mskdiam is overridable')
        call assert_false(manifest_overridable_input('pgrp'),        'the point group is not overridable')
        call assert_false(manifest_overridable_input('maxits_rec'),  'the reconstruction budget is not overridable')
        call assert_false(manifest_overridable_input('nstates'),     'the state layout is not overridable')
        call assert_true(manifest_records_input('balance') .and. manifest_records_input('nclust') .and. &
            &manifest_records_input('mskdiam'), 'every overridable key is a recorded input')
        call make_project(spproj)
        call make_manifest(man, spproj, 2)
        call man%replay(cl)
        call assert_string_eq('cavg', cl%get_carg('balance'), 'the frozen run''s sampling units are the default')
        call assert_int(12, cl%get_iarg('nclust'), 'the frozen run''s group count is the default')
        call assert_real(180., cl%get_rarg('mskdiam'), 0., 'the frozen run''s mask diameter is the default')
        ! the wrapper copies the add-on's own arguments over the replayed ones
        call given%set('balance', 'none')
        call given%set('mskdiam', 200.)
        call cl%copy_arg(given, 'balance')
        call cl%copy_arg(given, 'mskdiam')
        call cl%copy_arg(given, 'nclust')
        call assert_string_eq('none', cl%get_carg('balance'), 'balance given on the add-on command line wins')
        call assert_real(200., cl%get_rarg('mskdiam'), 0., 'mskdiam given on the add-on command line wins')
        call assert_int(12, cl%get_iarg('nclust'), 'an overridable key not given keeps the replayed value')
        call man%kill
        call spproj%kill
        call cl%kill
        call given%kill
    end subroutine test_overridable_inputs

    subroutine test_frozen_validation()
        type(sp_project)       :: spproj, altered
        type(solve3D_manifest) :: man, foreign
        character(len=STDLEN)  :: msg
        integer                :: status
        write(*,'(A)') 'test_frozen_validation'
        call make_project(spproj)
        call make_manifest(man, spproj, 1)
        call man%validate_frozen(spproj, status, msg)
        call assert_int(0, status, 'the manifest validates against its own project: '//trim(msg))
        call make_foreign('solve3D', .false., 1)
        call foreign%validate_frozen(spproj, status, msg)
        call assert_true(status /= 0, 'an ineligible manifest is refused')
        call make_foreign('solve3D_addon', .true., 1)
        call foreign%validate_frozen(spproj, status, msg)
        call assert_int(0, status, 'an eligible add-on output is a frozen input (add-ons chain): '//trim(msg))
        call make_foreign('refine3D_auto', .true., 1)
        call foreign%validate_frozen(spproj, status, msg)
        call assert_true(status /= 0, 'a manifest of another program is refused')
        call make_foreign('solve3D', .true., 2)
        call foreign%validate_frozen(spproj, status, msg)
        call assert_true(status /= 0, 'a manifest without a map for every state is refused')
        altered = spproj
        call altered%os_ptcl3D%set(3, 'indstk', 4)
        call man%validate_frozen(altered, status, msg)
        call assert_true(status /= 0, 'a changed particle layout is refused')
        altered = spproj
        call altered%os_stk%set(2, 'box', 72) ! outside the particle layout digest
        call man%validate_frozen(altered, status, msg)
        call assert_true(status /= 0 .and. index(msg, 'stack table') > 0, 'a changed stack table is refused')
        altered = spproj
        call altered%os_ptcl3D%set(5, 'dfx', 3.3)
        call man%validate_frozen(altered, status, msg)
        call assert_true(status /= 0, 'changed CTF parameters are refused')
        altered = spproj
        call altered%os_ptcl3D%reallocate(NPTCLS+1)
        call man%validate_frozen(altered, status, msg)
        call assert_true(status /= 0, 'another particle count is refused')
        call write_volume(VOL_FNAME, 2.)
        call man%validate_frozen(spproj, status, msg)
        call assert_true(status /= 0, 'a registered map that is not the base run''s map is refused')
        call spproj%kill
        call altered%kill
        call man%kill
        call foreign%kill

    contains

        subroutine make_foreign( program_name, l_eligible, nstates )
            character(len=*), intent(in) :: program_name
            logical,          intent(in) :: l_eligible
            integer,          intent(in) :: nstates
            call foreign%new(RUN_ID, program_name, l_eligible, spproj)
            call foreign%set_solution(nstates, 'c3', 128, 1.3, 180.)
            call foreign%record_artifacts(spproj)
        end subroutine make_foreign

    end subroutine test_frozen_validation

    !> an add-on's carried bundle is recorded by the digest of its small manifest, which round trips
    !! and detects a changed bundle manifest
    subroutine test_carried_bundle_artifact()
        character(len=*), parameter :: BUNDLE = 'tmp_manifest_tester_carried_bundle.txt'
        type(solve3D_manifest) :: man, back
        type(sp_project)       :: spproj
        type(string)           :: path
        character(len=STDLEN)  :: msg
        integer                :: status, funit
        logical                :: found
        write(*,'(A)') 'test_carried_bundle_artifact'
        call fopen(funit, file=string(BUNDLE), status='REPLACE', action='WRITE')
        write(funit,'(A)') 'solve3D_addon_carried_bundle 1'
        call fclose(funit)
        call make_project(spproj)
        call make_manifest(man, spproj, 2, bundle=BUNDLE)
        call man%write(string(MAN_FNAME), status, msg)
        call back%read(string(MAN_FNAME), status, msg)
        call assert_int(0, status, 'a manifest with a carried bundle reads back: '//trim(msg))
        call back%get_artifact('carried_bundle', 0, path, found)
        call assert_true(found, 'the carried bundle is recorded')
        if( found )then
            call assert_true(back%matches_artifact('carried_bundle', 0, path), 'the recorded bundle matches its digest')
            call fopen(funit, file=string(BUNDLE), status='OLD', action='WRITE', position='APPEND')
            write(funit,'(A)') 'run_id another'
            call fclose(funit)
            call assert_false(back%matches_artifact('carried_bundle', 0, path), 'a changed bundle manifest is detected')
        endif
        call del_file(BUNDLE)
        call del_file(MAN_FNAME)
        call man%kill
        call back%kill
        call spproj%kill
        call path%kill
    end subroutine test_carried_bundle_artifact

end module simple_solve3D_manifest_tester
