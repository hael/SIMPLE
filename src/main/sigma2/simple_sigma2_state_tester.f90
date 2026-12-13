!@descr: unit tests for the canonical sigma2 state files: the records commit, merges and recovery guards (simple_sigma2_state, simple_sigma2_state_file)
! The store holds each half's global spectrum. Pinned: the commit of the parts' records (band means in particle
! order, shells outside the band and a half without records carried, inactive and invalid records skipped), the
! store and record-file layouts and their refusals, refusal of a particle in two parts, another transaction or band
! without touching the committed file, a failed publication, generation-scoped paths and the prepared update, the
! membership-weighted concatenation, and solve3D_addon's extension and union means.
submodule (simple_sigma2_state) simple_sigma2_state_tester
use, intrinsic :: iso_fortran_env, only: int8
use simple_fileio,                 only: simple_copy_file
use simple_syslib,                 only: file_exists, simple_mkdir, simple_rmdir
use simple_sigma2_state_file,      only: sigma2_state_init_header, sigma2_state_write_records, SIGMA2_PROV_PSPEC
use simple_test_sigma2_fixture,    only: patch_sigma2_header_word
use simple_test_utils
implicit none

contains

    module subroutine run_all_sigma2_state_tests()
        write(*,'(A)') '**** running all sigma2 state tests ****'
        call test_commit_records(4)
        call test_commit_records(9000)
        call test_store_layout()
        call test_invalid_provenance()
        call test_record_file_guards()
        call test_recovery_guards()
        call test_failed_publication()
        call test_update_preparation()
        call test_concatenation()
        call test_invalid_record_skip()
        call test_estimate_available_on_disk()
        call test_addon_extension()
    end subroutine run_all_sigma2_state_tests

    !> The commit of three parts' records over the band 2:3 of shells 1:4: per half, the band is the mean of the
    !! active particles' records in particle order; shells 1 and 4 and a half without records keep the committed
    !! spectra. Every third particle is not sampled, particle 2 is inactive, the last part is empty.
    subroutine test_commit_records(nptcls)
        integer, intent(in) :: nptcls
        integer,          parameter   :: NSH = 4, KFROM = 2, KTO = 3
        integer(int64),   parameter   :: DIGEST    = 551_int64
        character(len=*), parameter   :: COMMITTED = 'commit_sigma2_state.bin'
        real(real32),     allocatable :: global(:,:), committed_global(:,:)
        logical,          allocatable :: active(:), sampled(:)
        integer,          allocatable :: eo(:)
        type(sigma2_state_header) :: header
        type(string)              :: candidate, records(3)
        real(real64)              :: sums(KFROM:KTO,2)
        real(real32)              :: expect(NSH,2)
        integer(int64)            :: nmerged(2), counts(2)
        integer                   :: i, k, h, status, top1, top2
        character(len=128)        :: message
        write(*,'(A,I0,A)') 'test_commit_records(', nptcls, ')'
        candidate = sigma2_state_candidate_path(COMMITTED, 2_int64)
        do i = 1, 3
            records(i) = sigma2_state_records_path(COMMITTED, 2_int64, i, 1)
            call del_file(records(i))
        enddo
        call del_file(candidate)
        allocate(active(nptcls), sampled(nptcls), eo(nptcls))
        active    = .true.
        active(2) = .false.
        eo        = [(modulo(i-1,2), i = 1, nptcls)]
        sampled   = [(modulo(i,3) /= 0, i = 1, nptcls)]
        allocate(committed_global(NSH,2))
        committed_global(:,1) = [10.0, 11.0, 12.0, 13.0]
        committed_global(:,2) = [20.0, 21.0, 22.0, 23.0]
        call sigma2_state_init_header(header, 1, NSH, nptcls, 8, 1.5, 1_int64, DIGEST, SIGMA2_PROV_PSPEC)
        header%nrecords = [5_int64, 6_int64]
        call write_committed_store(COMMITTED, header, committed_global)
        top1 = nptcls / 2
        top2 = nptcls - 1
        call write_part(records(1)%to_char(), 2_int64, DIGEST, KFROM, KTO, 1, top1, sampled)
        call write_part(records(2)%to_char(), 2_int64, DIGEST, KFROM, KTO, top1+1, top2, sampled)
        call write_part(records(3)%to_char(), 2_int64, DIGEST, KFROM, KTO, nptcls, nptcls, [(.false., i = 1, nptcls)])
        call sigma2_state_commit_records(COMMITTED, candidate%to_char(), records, active, eo, nmerged, status, message)
        call require_ok(status, message)
        ! the expected spectra: the same sums in the same order
        sums   = 0.0_real64
        counts = 0_int64
        do i = 1, top2
            if( .not. (sampled(i) .and. active(i)) ) cycle
            h = eo(i) + 1
            do k = KFROM, KTO
                sums(k,h) = sums(k,h) + real(record_value(i,k), real64)
            enddo
            counts(h) = counts(h) + 1_int64
        enddo
        expect = committed_global
        do h = 1, 2
            if( counts(h) > 0_int64 ) expect(KFROM:KTO,h) = real(sums(:,h)/real(counts(h),real64), real32)
        enddo
        call require(all(nmerged == counts), 'the commit counts the active records of each half')
        call sigma2_state_read_global(candidate%to_char(), global, status, message)
        call require_ok(status, message)
        call require(all(global == expect), 'the band is the records'' mean; the other shells are carried')
        if( nptcls == 4 )then
            call require(nmerged(2) == 0_int64 .and. all(global(:,2) == committed_global(:,2)), &
                &'a half without records keeps its committed spectrum')
        else
            call require(all(nmerged > 0_int64), 'both halves have records')
        endif
        call sigma2_state_read_header(candidate%to_char(), header, status, message)
        call require_ok(status, message)
        call require(header%generation == 2_int64 .and. header%provenance == SIGMA2_PROV_RESIDUAL, &
            &'the candidate is the next generation of residual provenance')
        call require(header%nrecords(1) == nmerged(1), 'the header counts the even records')
        if( nmerged(2) == 0_int64 )then
            call require(header%nrecords(2) == 6_int64, 'a carried half keeps its record count')
        else
            call require(header%nrecords(2) == nmerged(2), 'the header counts the odd records')
        endif
        call sigma2_state_publish(candidate%to_char(), COMMITTED, status, message)
        call require_ok(status, message)
        call assert_committed_generation(COMMITTED, 2_int64)
        do i = 1, 3
            call del_file(records(i))
        enddo
        call del_file(COMMITTED)
    end subroutine test_commit_records

    !> A store is its header and the two global spectra; a store of another version, with a negative record count
    !! or of another size is refused
    subroutine test_store_layout()
        integer,          parameter   :: W_VERSION = 1, W_NRECORDS_EVEN = 20
        character(len=*), parameter   :: COMMITTED = 'layout_sigma2_state.bin'
        real(real32),     allocatable :: back(:,:)
        type(sigma2_state_header) :: header
        real(real32)              :: globals(3,2)
        integer(int64)            :: file_bytes
        integer                   :: status, funit
        character(len=128)        :: message
        write(*,'(A)') 'test_store_layout'
        globals(:,1) = [1.0, 2.0, 3.0]
        globals(:,2) = [4.0, 5.0, 6.0]
        call sigma2_state_init_header(header, 1, 3, 100000, 8, 1.5, 1_int64, 661_int64, SIGMA2_PROV_PSPEC)
        call write_committed_store(COMMITTED, header, globals)
        inquire(file=COMMITTED, size=file_bytes)
        call require(file_bytes == 512_int64 + 3_int64*2_int64*4_int64, &
            &'the store holds the header and the global spectra only, whatever the particle count')
        call sigma2_state_read_global(COMMITTED, back, status, message)
        call require_ok(status, message)
        call require(all(back == globals), 'the global spectra round trip')
        call sigma2_state_read_header(COMMITTED, header, status, message)
        call require_ok(status, message)
        call require(header%state == SIGMA2_STATE_COMMITTED .and. header%nptcls == 100000, &
            &'the header round trips committed')
        ! a store of the earlier version
        open(newunit=funit, file=COMMITTED, access='stream', form='unformatted', status='old', action='readwrite')
        write(funit, pos=1) 'SIMPLE_SIGMA2_V2'
        close(funit)
        call sigma2_state_read_header(COMMITTED, header, status, message)
        call require(status /= 0 .and. index(message, 'version-3') > 0, 'a version-2 store is refused')
        call sigma2_state_init_header(header, 1, 3, 100000, 8, 1.5, 1_int64, 661_int64, SIGMA2_PROV_PSPEC)
        call write_committed_store(COMMITTED, header, globals)
        call patch_sigma2_header_word(COMMITTED, W_VERSION, 2_int64)
        call sigma2_state_validate_file(COMMITTED, status, message)
        call require(status /= 0, 'another version word is refused')
        call write_committed_store(COMMITTED, header, globals)
        call patch_sigma2_header_word(COMMITTED, W_NRECORDS_EVEN, -1_int64)
        call sigma2_state_read_header(COMMITTED, header, status, message)
        call require(status /= 0, 'a negative record count is refused')
        call sigma2_state_init_header(header, 1, 3, 100000, 8, 1.5, 1_int64, 661_int64, SIGMA2_PROV_PSPEC)
        call write_committed_store(COMMITTED, header, globals)
        open(newunit=funit, file=COMMITTED, access='stream', form='unformatted', status='old', position='append')
        write(funit) 0.0_real32
        close(funit)
        call sigma2_state_validate_file(COMMITTED, status, message)
        call require(status /= 0, 'a store of another size is refused')
        call del_file(COMMITTED)
    end subroutine test_store_layout

    !> A store whose provenance word names no known maker (the retired STAR seed, 3) is refused at read
    subroutine test_invalid_provenance()
        integer,          parameter :: W_PROVENANCE = 11
        character(len=*), parameter :: COMMITTED    = 'provenance_sigma2_state.bin'
        type(sigma2_state_header) :: header
        character(len=128)        :: message
        integer                   :: status
        write(*,'(A)') 'test_invalid_provenance'
        call write_valid_store
        call sigma2_state_read_header(COMMITTED, header, status, message)
        call require_ok(status, message)
        call patch_sigma2_header_word(COMMITTED, W_PROVENANCE, 3_int64)
        call sigma2_state_read_header(COMMITTED, header, status, message)
        call require(status /= 0 .and. index(message, 'provenance') > 0, 'the STAR-seed provenance is refused')
        call del_file(COMMITTED)

    contains

        subroutine write_valid_store
            real(real32) :: globals(3,2)
            globals = 1.0_real32
            call sigma2_state_init_header(header, 1, 3, 4, 8, 1.5, 1_int64, 4242_int64, SIGMA2_PROV_RESIDUAL)
            call write_committed_store(COMMITTED, header, globals)
        end subroutine write_valid_store

    end subroutine test_invalid_provenance

    !> A record file round trips its transaction, band, part, rows and records; rows that do not increase or lie
    !! outside the part, an existing file and a truncated file are refused
    subroutine test_record_file_guards()
        character(len=*), parameter   :: RECS_FILE = 'guard_sigma2_state.g2.part1.records'
        integer,          allocatable :: rows(:)
        real(real32),     allocatable :: back(:,:)
        real(real32)       :: band_recs(2,3)
        integer(int64)     :: gen, digest, file_bytes
        integer            :: kfrom, kto, fromp, top, status, funit
        character(len=128) :: message
        character(len=1)   :: pad(8)
        write(*,'(A)') 'test_record_file_guards'
        call del_file(RECS_FILE)
        band_recs = reshape([1.0, 2.0, 3.0, 4.0, 5.0, 6.0], [2,3])
        call sigma2_state_write_records(RECS_FILE, 2_int64, 77_int64, 3, 4, 10, 20, [11, 15, 20], band_recs, status, message)
        call require_ok(status, message)
        call sigma2_state_read_records(RECS_FILE, gen, digest, kfrom, kto, fromp, top, rows, back, status, message)
        call require_ok(status, message)
        call require(gen == 2_int64 .and. digest == 77_int64 .and. kfrom == 3 .and. kto == 4 .and. &
            &fromp == 10 .and. top == 20, 'the record file round trips its transaction, band and part')
        call require(all(rows == [11, 15, 20]) .and. all(back == band_recs), 'the rows and records round trip')
        call sigma2_state_write_records(RECS_FILE, 2_int64, 77_int64, 3, 4, 10, 20, [11, 15, 20], band_recs, status, message)
        call require(status /= 0, 'an existing record file is not overwritten')
        call del_file(RECS_FILE)
        call sigma2_state_write_records(RECS_FILE, 2_int64, 77_int64, 3, 4, 10, 20, [11, 11, 20], band_recs, status, message)
        call require(status /= 0, 'rows that do not increase are refused')
        call sigma2_state_write_records(RECS_FILE, 2_int64, 77_int64, 3, 4, 10, 20, [9, 15, 20], band_recs, status, message)
        call require(status /= 0, 'rows outside the part are refused')
        call require(.not. file_exists(RECS_FILE), 'a refused record set writes no file')
        ! an empty part
        call sigma2_state_write_records(RECS_FILE, 2_int64, 77_int64, 3, 4, 10, 20, [integer ::], &
            &reshape([real(real32) ::], [2,0]), status, message)
        call require_ok(status, message)
        call sigma2_state_read_records(RECS_FILE, gen, digest, kfrom, kto, fromp, top, rows, back, status, message)
        call require_ok(status, message)
        call require(size(rows) == 0 .and. size(back,2) == 0, 'an empty part round trips')
        call del_file(RECS_FILE)
        ! a truncated file
        call sigma2_state_write_records(RECS_FILE, 2_int64, 77_int64, 3, 4, 10, 20, [11, 15, 20], band_recs, status, message)
        call require_ok(status, message)
        inquire(file=RECS_FILE, size=file_bytes)
        call del_file(RECS_FILE)
        open(newunit=funit, file=RECS_FILE, access='stream', form='unformatted', status='replace')
        pad = 'x'
        write(funit) pad
        close(funit)
        call sigma2_state_read_records(RECS_FILE, gen, digest, kfrom, kto, fromp, top, rows, back, status, message)
        call require(status /= 0, 'a truncated record file is refused')
        call require(file_bytes == 256_int64 + 3_int64*4_int64 + 6_int64*4_int64, &
            &'the record file holds its header, rows and band records only')
        call del_file(RECS_FILE)
    end subroutine test_record_file_guards

    !> A particle in two parts, records of another transaction, of another layout, of different bands or outside
    !! the store's shells are refused before a candidate is written, the committed file untouched; a truncated
    !! candidate is refused
    subroutine test_recovery_guards()
        integer(int8),    allocatable :: committed_bytes(:)
        integer(int64),   parameter   :: DIGEST    = 771_int64
        character(len=*), parameter   :: COMMITTED = 'guard_sigma2_state.bin'
        type(sigma2_state_header) :: header
        type(string)              :: candidate, recs(2)
        real(real32)              :: globals(3,2)
        logical                   :: active(4)
        integer                   :: eo(4), status, funit
        integer(int64)            :: nmerged(2)
        character(len=128)        :: message
        write(*,'(A)') 'test_recovery_guards'
        candidate = sigma2_state_candidate_path(COMMITTED, 2_int64)
        recs(1)   = sigma2_state_records_path(COMMITTED, 2_int64, 1, 1)
        recs(2)   = sigma2_state_records_path(COMMITTED, 2_int64, 2, 1)
        call clear_records
        globals = 1.0_real32
        active  = .true.; eo = [0,1,0,1]
        call sigma2_state_init_header(header, 1, 3, 4, 8, 1.5, 1_int64, DIGEST, SIGMA2_PROV_PSPEC)
        call write_committed_store(COMMITTED, header, globals)
        call read_file_bytes(COMMITTED, committed_bytes)

        ! particle 3 in two parts
        call write_part(recs(1)%to_char(), 2_int64, DIGEST, 1, 3, 1, 3, [.true.,.true.,.true.,.false.])
        call write_part(recs(2)%to_char(), 2_int64, DIGEST, 1, 3, 3, 4, [.false.,.false.,.true.,.true.])
        call expect_refusal('a particle with records in two parts is refused')

        ! records of another generation
        call clear_records
        call write_part(recs(1)%to_char(), 3_int64, DIGEST, 1, 3, 1, 4, [.true.,.true.,.true.,.true.])
        call expect_refusal('records of another generation are refused', 1)

        ! records of another layout
        call clear_records
        call write_part(recs(1)%to_char(), 2_int64, DIGEST+1_int64, 1, 3, 1, 4, [.true.,.true.,.true.,.true.])
        call expect_refusal('records of another particle layout are refused', 1)

        ! parts of different bands
        call clear_records
        call write_part(recs(1)%to_char(), 2_int64, DIGEST, 1, 2, 1, 2, [.true.,.true.,.false.,.false.])
        call write_part(recs(2)%to_char(), 2_int64, DIGEST, 2, 3, 3, 4, [.false.,.false.,.true.,.true.])
        call expect_refusal('parts of different bands are refused')

        ! a band outside the store's shells
        call clear_records
        call write_part(recs(1)%to_char(), 2_int64, DIGEST, 2, 4, 1, 4, [.true.,.true.,.true.,.true.])
        call expect_refusal('a band outside the store''s shells is refused', 1)

        call clear_records
        open(newunit=funit, file=candidate%to_char(), access='stream', form='unformatted', status='replace')
        write(funit) 1
        close(funit)
        call sigma2_state_validate_file(candidate%to_char(), status, message)
        call require(status /= 0, 'a truncated candidate is refused')
        call assert_file_unchanged(COMMITTED, committed_bytes)
        call del_file(candidate)
        call del_file(COMMITTED)

    contains

        subroutine expect_refusal(what, nparts)
            character(len=*),  intent(in) :: what
            integer, optional, intent(in) :: nparts
            integer :: n
            n = 2
            if( present(nparts) ) n = nparts
            call sigma2_state_commit_records(COMMITTED, candidate%to_char(), recs(:n), active, eo, nmerged, &
                &status, message)
            call require(status /= 0, what)
            call require(.not. file_exists(candidate%to_char()), 'a refused commit writes no candidate')
            call assert_file_unchanged(COMMITTED, committed_bytes)
        end subroutine expect_refusal

        subroutine clear_records
            call del_file(recs(1))
            call del_file(recs(2))
            call del_file(candidate)
        end subroutine clear_records

    end subroutine test_recovery_guards

    !> A publication that fails (the candidate's header damaged before it is published) leaves the committed store
    !! and the record files in place, and the commit reruns from the same records
    subroutine test_failed_publication()
        integer(int64),   parameter   :: DIGEST    = 881_int64
        character(len=*), parameter   :: COMMITTED = 'failpub_sigma2_state.bin'
        integer(int8),    allocatable :: committed_bytes(:)
        type(sigma2_state_header) :: header
        type(string)              :: candidate, recs(1)
        real(real32)              :: globals(3,2)
        logical                   :: active(4)
        integer                   :: eo(4), status
        integer(int64)            :: nmerged(2)
        character(len=128)        :: message
        write(*,'(A)') 'test_failed_publication'
        candidate = sigma2_state_candidate_path(COMMITTED, 2_int64)
        recs(1)   = sigma2_state_records_path(COMMITTED, 2_int64, 1, 1)
        call del_file(candidate); call del_file(recs(1))
        globals = 1.0_real32
        active  = .true.; eo = [0,1,0,1]
        call sigma2_state_init_header(header, 1, 3, 4, 8, 1.5, 1_int64, DIGEST, SIGMA2_PROV_PSPEC)
        call write_committed_store(COMMITTED, header, globals)
        call read_file_bytes(COMMITTED, committed_bytes)
        call write_part(recs(1)%to_char(), 2_int64, DIGEST, 1, 3, 1, 4, [.true.,.true.,.true.,.true.])
        call sigma2_state_commit_records(COMMITTED, candidate%to_char(), recs, active, eo, nmerged, status, message)
        call require_ok(status, message)
        ! a candidate whose header no longer validates (an unsupported version)
        call patch_sigma2_header_word(candidate%to_char(), 1, 99_int64)
        call sigma2_state_publish(candidate%to_char(), COMMITTED, status, message)
        call require(status /= 0, 'a damaged candidate is not published')
        call assert_file_unchanged(COMMITTED, committed_bytes)
        call require(file_exists(recs(1)%to_char()), 'a failed publication leaves the record files')
        ! the rerun
        call sigma2_state_commit_records(COMMITTED, candidate%to_char(), recs, active, eo, nmerged, status, message)
        call require_ok(status, message)
        call sigma2_state_publish(candidate%to_char(), COMMITTED, status, message)
        call require_ok(status, message)
        call assert_committed_generation(COMMITTED, 2_int64)
        call del_file(recs(1)); call del_file(COMMITTED)
    end subroutine test_failed_publication

    subroutine test_update_preparation()
        integer(int64),   parameter :: DIGEST    = 991_int64
        character(len=*), parameter :: COMMITTED = 'sigma2_state.bin'
        type(sigma2_state_header) :: header
        type(string)              :: candidate_path, records_path
        real(real32)              :: globals(3,2)
        integer                   :: status, funit
        integer(int64)            :: next_gen
        character(len=128)        :: message
        write(*,'(A)') 'test_update_preparation'
        candidate_path = sigma2_state_candidate_path(COMMITTED, 1_int64)
        records_path   = sigma2_state_records_path(COMMITTED, 1_int64, 2, 3)
        call require(index(candidate_path%to_char(), 'sigma2_state.g1.next') > 0, &
            &'candidate path is scoped to the generation it commits')
        call require(index(records_path%to_char(), 'sigma2_state.g1.part002.records') > 0, &
            &'record path is scoped to the generation and includes the padded partition')
        globals = 1.0_real32
        call sigma2_state_init_header(header, 1, 3, 4, 8, 1.5, 1_int64, DIGEST, SIGMA2_PROV_PSPEC)
        call write_committed_store(COMMITTED, header, globals)
        call sigma2_state_next_generation(COMMITTED, next_gen, status, message)
        call require_ok(status, message)
        call require(next_gen == 2_int64, 'next generation follows the committed one')
        candidate_path = sigma2_state_candidate_path(COMMITTED, next_gen)
        records_path   = sigma2_state_records_path(COMMITTED, next_gen, 2, 3)
        ! what a crashed transaction of that generation left
        open(newunit=funit, file=candidate_path%to_char(), status='replace')
        close(funit)
        open(newunit=funit, file=records_path%to_char(), status='replace')
        close(funit)
        call sigma2_state_prepare_update(COMMITTED, 3, 3, status, message)
        call require_ok(status, message)
        call require(.not. file_exists(candidate_path%to_char()), 'the prepared update removes a stale candidate')
        call require(.not. file_exists(records_path%to_char()), 'the prepared update removes a stale record file')
        call assert_committed_generation(COMMITTED, 1_int64)
        ! a store that is not committed is no update source
        call patch_sigma2_header_word(COMMITTED, 12, 1_int64)
        call sigma2_state_prepare_update(COMMITTED, 3, 3, status, message)
        call require(status /= 0, 'an update of a store that is not committed is refused')
        call del_file(COMMITTED)
    end subroutine test_update_preparation

    !> Two committed stores concatenated: each half's spectrum the mean of the sources' spectra weighted by the
    !! active particles of the half each holds; sources of more rows, other shells or an empty half are refused
    subroutine test_concatenation()
        integer,          parameter   :: NA        = 5000, NB = 3
        character(len=*), parameter   :: STORE_A   = 'concat_a_sigma2_state.bin'
        character(len=*), parameter   :: STORE_B   = 'concat_b_sigma2_state.bin'
        character(len=*), parameter   :: CANDIDATE = 'concat_sigma2_state.next'
        real(real32),     allocatable :: loaded(:,:)
        type(sigma2_state_header) :: header
        real(real32)              :: ga(3,2), gb(3,2), expect(3,2)
        logical                   :: active(NA+NB)
        integer                   :: eo(NA+NB), i, h, status
        integer(int64)            :: wa(2), wb(2)
        character(len=128)        :: message
        write(*,'(A)') 'test_concatenation'
        call del_file(CANDIDATE)
        ga(:,1) = [1.0, 2.0, 3.0];    ga(:,2) = [4.0, 5.0, 6.0]
        gb(:,1) = [10.0, 20.0, 30.0]; gb(:,2) = [40.0, 50.0, 60.0]
        active    = .true.
        active(2) = .false.
        eo = [(modulo(i-1,2), i = 1, NA+NB)]
        call sigma2_state_init_header(header, 1, 3, NA, 8, 1.5, 4_int64, 111_int64, SIGMA2_PROV_RESIDUAL)
        call write_committed_store(STORE_A, header, ga)
        call sigma2_state_init_header(header, 1, 3, NB, 8, 1.5, 2_int64, 222_int64, SIGMA2_PROV_RESIDUAL)
        call write_committed_store(STORE_B, header, gb)
        call sigma2_state_init_header(header, 1, 3, NA+NB, 8, 1.5, 5_int64, 333_int64, SIGMA2_PROV_RESIDUAL)
        call sigma2_state_concatenate([string(STORE_A), string(STORE_B)], CANDIDATE, header, active, eo, &
            &status, message)
        call require_ok(status, message)
        wa = [int(NA/2,int64), int(NA/2-1,int64)] ! particle 2 (odd half) is inactive
        wb = [2_int64, 1_int64]
        do h = 1, 2
            expect(:,h) = real((real(wa(h),real64)*real(ga(:,h),real64) + real(wb(h),real64)*real(gb(:,h),real64)) &
                &/ real(wa(h)+wb(h),real64), real32)
        enddo
        call sigma2_state_read_global(CANDIDATE, loaded, status, message)
        call require_ok(status, message)
        call require(all(loaded == expect), 'the concatenated spectra are the membership-weighted means')
        call sigma2_state_read_header(CANDIDATE, header, status, message)
        call require_ok(status, message)
        call require(all(header%nrecords == wa + wb), 'the concatenated header counts the members of each half')
        call del_file(CANDIDATE)
        ! more rows than the candidate holds
        call sigma2_state_init_header(header, 1, 3, NA, 8, 1.5, 5_int64, 333_int64, SIGMA2_PROV_RESIDUAL)
        call sigma2_state_concatenate([string(STORE_A), string(STORE_B)], CANDIDATE, header, active(:NA), eo(:NA), &
            &status, message)
        call require(status /= 0, 'sources with more rows than the candidate are refused')
        ! an empty half
        call sigma2_state_init_header(header, 1, 3, NA+NB, 8, 1.5, 5_int64, 333_int64, SIGMA2_PROV_RESIDUAL)
        active = eo == 0
        call sigma2_state_concatenate([string(STORE_A), string(STORE_B)], CANDIDATE, header, active, eo, &
            &status, message)
        call require(status /= 0, 'a concatenation with an empty half is refused')
        ! other shells
        call sigma2_state_init_header(header, 1, 4, NA+NB, 8, 1.5, 5_int64, 333_int64, SIGMA2_PROV_RESIDUAL)
        active = .true.
        call sigma2_state_concatenate([string(STORE_A), string(STORE_B)], CANDIDATE, header, active, eo, &
            &status, message)
        call require(status /= 0, 'sources of other shells are refused')
        call del_file(STORE_A); call del_file(STORE_B); call del_file(CANDIDATE)
    end subroutine test_concatenation

    !> An active record with a non-positive shell is skipped by the commit (with a warning) instead of aborting;
    !! the spectra are the means of the valid records
    subroutine test_invalid_record_skip()
        integer(int64),   parameter   :: DIGEST    = 1231_int64
        character(len=*), parameter   :: COMMITTED = 'skip_sigma2_state.bin'
        real(real32),     allocatable :: stored(:,:)
        type(sigma2_state_header) :: header
        type(string)              :: candidate, recs(1)
        real(real32)              :: globals(3,2), records(3,4), expected_even(3), expected_odd(3)
        logical                   :: active(4)
        integer                   :: eo(4), status
        integer(int64)            :: nmerged(2)
        character(len=128)        :: message
        write(*,'(A)') 'test_invalid_record_skip'
        candidate = sigma2_state_candidate_path(COMMITTED, 2_int64)
        recs(1)   = sigma2_state_records_path(COMMITTED, 2_int64, 1, 1)
        call del_file(candidate); call del_file(recs(1))
        active  = .true.; eo = [0,1,0,1]
        globals = 1.0_real32
        call sigma2_state_init_header(header, 1, 3, 4, 8, 1.5, 1_int64, DIGEST, SIGMA2_PROV_PSPEC)
        call write_committed_store(COMMITTED, header, globals)
        records(:,1) = [1.0,2.0,3.0]
        records(:,2) = [2.0,3.0,4.0]
        records(:,3) = [3.0,0.0,5.0] ! invalid: a non-positive shell
        records(:,4) = [4.0,5.0,6.0]
        expected_even = records(:,1)
        expected_odd  = real(0.5_real64*(real(records(:,2),real64)+real(records(:,4),real64)), real32)
        call sigma2_state_write_records(recs(1)%to_char(), 2_int64, DIGEST, 1, 3, 1, 4, [1,2,3,4], records, &
            &status, message)
        call require_ok(status, message)
        call sigma2_state_commit_records(COMMITTED, candidate%to_char(), recs, active, eo, nmerged, status, message)
        call require(status == 0, 'an invalid record is skipped, not fatal')
        call require(all(nmerged == [1_int64, 2_int64]), 'the invalid record is not counted')
        call sigma2_state_read_global(candidate%to_char(), stored, status, message)
        call require_ok(status, message)
        call require(all(stored(:,1) == expected_even), 'the even mean excludes the invalid record')
        call require(all(stored(:,2) == expected_odd), 'the odd mean is the mean of the valid records')
        call del_file(candidate); call del_file(recs(1)); call del_file(COMMITTED)
    end subroutine test_invalid_record_skip

    !> sigma2_estimate_available on a project file: the committed state of the project's own layout is
    !! consumable; another grid is not. The layout digest covers the stack table, so the project's stk segment
    !! must be read.
    subroutine test_estimate_available_on_disk()
        use simple_sp_project,       only: sp_project
        use simple_ptcl_layout,      only: ptcl_layout_digest
        use simple_sigma2_bootstrap, only: sigma2_estimate_available
        integer,          parameter :: NP        = 6, BOXT = 8
        real,             parameter :: SMPDT     = 1.5
        character(len=*), parameter :: PROJ      = 'tmp_sigma2_state_tester_proj.simple'
        character(len=*), parameter :: COMM      = 'tmp_sigma2_state_tester.bin'
        character(len=*), parameter :: COPY_DIR  = 'tmp_sigma2_state_tester_copy'
        character(len=*), parameter :: COPY_PROJ = COPY_DIR//'/test.simple'
        type(sp_project)          :: project
        type(sigma2_state_header) :: header
        real(real32)              :: globals(BOXT/2,2)
        integer                   :: i, status
        integer(int64)            :: digest
        write(*,'(A)') 'test_estimate_available_on_disk'
        call del_file(COMM); call del_file(PROJ)
        ! as a project read from its file: named after the file, in the file's directory
        call project%update_projinfo(string(PROJ))
        call project%os_stk%new(1, is_ptcl=.false.)
        call project%os_stk%set(1, 'stk',   '/data/sigma_particles.mrcs')
        call project%os_stk%set(1, 'fromp', 1)
        call project%os_stk%set(1, 'top',   NP)
        call project%os_stk%set(1, 'nptcls_stk', NP)
        call project%os_stk%set(1, 'box',   BOXT)
        call project%os_stk%set(1, 'smpd',  SMPDT)
        call project%os_ptcl3D%new(NP, is_ptcl=.true.)
        do i = 1, NP
            call project%os_ptcl3D%set(i, 'stkind', 1)
            call project%os_ptcl3D%set(i, 'indstk', i)
            call project%os_ptcl3D%set_state(i, 1)
        enddo
        project%os_ptcl2D = project%os_ptcl3D
        digest = ptcl_layout_digest(project, project%os_ptcl3D)
        call require(digest /= 0_int64, 'the in-memory project has a layout digest')
        call sigma2_state_init_header(header, 1, BOXT/2, NP, BOXT, SMPDT, 1_int64, digest, SIGMA2_PROV_RESIDUAL)
        globals = 1.0_real32
        call write_committed_store(COMM, header, globals)
        call project%set_sigma2_state_path(string(COMM))
        call project%write(string(PROJ))
        call assert_true(sigma2_estimate_available(string(PROJ), 'ptcl3D', BOXT, SMPDT), &
            &'a committed state of the project''s own layout is consumable from the project file')
        call assert_false(sigma2_estimate_available(string(PROJ), 'ptcl3D', BOXT+2, SMPDT), &
            &'negative control: the same state is not consumable on another grid')
        call simple_mkdir(COPY_DIR)
        call simple_copy_file(string(PROJ), string(COPY_PROJ))
        call assert_false(sigma2_estimate_available(string(COPY_PROJ), 'ptcl3D', BOXT, SMPDT), &
            &'a copied project cannot consume a relative state from its source directory')
        call del_file(COPY_PROJ)
        call simple_rmdir(COPY_DIR, status)
        call assert_int(0, status, 'copied project test directory is removed')
        call project%kill
        call del_file(COMM); call del_file(PROJ)
    end subroutine test_estimate_available_on_disk

    !> solve3D_addon: the extension starts from the frozen store's spectra and counts its seeded members, the
    !! frozen store untouched; another shell range, fewer rows or masks of another size are refused. The union means
    !! then republish each half as the membership-weighted mean of the frozen and current spectra.
    subroutine test_addon_extension()
        integer,          parameter   :: NFRZ = 5, NUNI = 8, NSH = 4
        character(len=*), parameter   :: FROZEN = 'ext_frozen_sigma2.bin', COMMITTED = 'ext_sigma2_state.bin'
        integer(int8),    allocatable :: frozen_bytes(:)
        real(real32),     allocatable :: loaded(:,:)
        logical,          allocatable :: seed_rows(:)
        integer,          allocatable :: eo(:)
        type(sigma2_state_header) :: header
        type(string)              :: candidate
        real(real32)              :: fglobal(NSH,2), cglobal(NSH,2)
        integer                   :: i, status
        character(len=128)        :: message
        write(*,'(A)') 'test_addon_extension'
        fglobal(:,1) = 10.0_real32
        fglobal(:,2) = 20.0_real32
        call sigma2_state_init_header(header, 1, NSH, NFRZ, 16, 1.0, 7_int64, 999_int64, SIGMA2_PROV_RESIDUAL)
        call write_committed_store(FROZEN, header, fglobal)
        call read_file_bytes(FROZEN, frozen_bytes)
        allocate(seed_rows(NUNI), eo(NUNI))
        seed_rows = [(i == 3 .or. i > NFRZ, i = 1, NUNI)]
        eo        = [(modulo(i-1,2), i = 1, NUNI)]
        candidate = trim(COMMITTED)//'.next'
        call del_file(candidate); call del_file(COMMITTED)
        call sigma2_state_init_header(header, 1, NSH, NUNI, 16, 1.0, 1_int64, 1234_int64, SIGMA2_PROV_RESIDUAL)
        call sigma2_state_extend(FROZEN, candidate%to_char(), header, seed_rows, eo, status, message)
        call require_ok(status, message)
        call sigma2_state_read_global(candidate%to_char(), loaded, status, message)
        call require_ok(status, message)
        call require(all(loaded == fglobal), 'the extension starts from the frozen spectra')
        call sigma2_state_read_header(candidate%to_char(), header, status, message)
        call require_ok(status, message)
        call require(all(header%nrecords == [2_int64, 2_int64]) .and. header%nptcls == NUNI .and. &
            &header%layout_digest == 1234_int64, 'the extension has its own identity and counts its seeded members')
        call assert_file_unchanged(FROZEN, frozen_bytes)
        call sigma2_state_publish(candidate%to_char(), COMMITTED, status, message)
        call require_ok(status, message)
        ! refusals
        call sigma2_state_init_header(header, 1, NSH+1, NUNI, 16, 1.0, 1_int64, 1234_int64, SIGMA2_PROV_RESIDUAL)
        call sigma2_state_extend(FROZEN, candidate%to_char(), header, seed_rows, eo, status, message)
        call require(status /= 0, 'an extension of other shells is refused')
        call sigma2_state_init_header(header, 1, NSH, NFRZ-1, 16, 1.0, 1_int64, 1234_int64, SIGMA2_PROV_RESIDUAL)
        call sigma2_state_extend(FROZEN, candidate%to_char(), header, seed_rows(:NFRZ-1), eo(:NFRZ-1), status, message)
        call require(status /= 0, 'an extension with fewer rows than the frozen store is refused')
        call sigma2_state_init_header(header, 1, NSH, NUNI, 16, 1.0, 1_int64, 1234_int64, SIGMA2_PROV_RESIDUAL)
        call sigma2_state_extend(FROZEN, candidate%to_char(), header, seed_rows(:NUNI-1), eo, status, message)
        call require(status /= 0, 'masks of another size are refused')
        call del_file(candidate)
        ! union means over a refined current store
        cglobal(:,1) = 30.0_real32
        cglobal(:,2) = 40.0_real32
        call sigma2_state_init_header(header, 1, NSH, NUNI, 16, 1.0, 2_int64, 1234_int64, SIGMA2_PROV_RESIDUAL)
        call write_committed_store(COMMITTED, header, cglobal)
        call sigma2_state_union_means(COMMITTED, FROZEN, [3_int64, 2_int64], [1_int64, 2_int64], status, message)
        call require_ok(status, message)
        call sigma2_state_read_global(COMMITTED, loaded, status, message)
        call require_ok(status, message)
        call require(all(loaded(:,1) == 15.0_real32) .and. all(loaded(:,2) == 30.0_real32), &
            &'the union means weight each store by the members it stands for')
        call sigma2_state_read_header(COMMITTED, header, status, message)
        call require_ok(status, message)
        call require(header%generation == 3_int64 .and. all(header%nrecords == [4_int64, 4_int64]), &
            &'the union means are the next generation over the union''s members')
        call sigma2_state_union_means(COMMITTED, FROZEN, [3_int64, 0_int64], [1_int64, 0_int64], status, message)
        call require(status /= 0, 'union means with an empty half are refused')
        call assert_file_unchanged(FROZEN, frozen_bytes)
        call del_file(FROZEN); call del_file(COMMITTED)
    end subroutine test_addon_extension

    !> the residual record of particle i at shell k in the tests' part files
    pure real(real32) function record_value(i, k)
        integer, intent(in) :: i, k
        record_value = real(1 + modulo(7*i + 3*k, 13), real32) + 0.25_real32 * real(k, real32)
    end function record_value

    !> a part's record file at path over band kfrom:kto and part fromp:top: the records of the sampled particles
    subroutine write_part(path, generation, digest, kfrom, kto, fromp, top, sampled)
        character(len=*), intent(in) :: path
        integer(int64),   intent(in) :: generation, digest
        integer,          intent(in) :: kfrom, kto, fromp, top
        logical,          intent(in) :: sampled(:)
        real(real32), allocatable :: records(:,:)
        integer,      allocatable :: rows(:)
        character(len=128) :: message
        integer            :: i, k, status
        rows = pack([(i, i = fromp, top)], sampled(fromp:top))
        allocate(records(kfrom:kto, size(rows)))
        do i = 1, size(rows)
            do k = kfrom, kto
                records(k,i) = record_value(rows(i), k)
            enddo
        enddo
        call sigma2_state_write_records(path, generation, digest, kfrom, kto, fromp, top, rows, records, status, message)
        call require_ok(status, message)
    end subroutine write_part

    !> a committed store at path of identity header and global spectra globals
    subroutine write_committed_store(path, header, globals)
        character(len=*),          intent(in)    :: path
        type(sigma2_state_header), intent(inout) :: header
        real(real32),              intent(in)    :: globals(:,:)
        character(len=128) :: message
        integer            :: status
        call del_file(path)
        call sigma2_state_write_store(trim(path)//'.next', header, globals, status, message)
        call require_ok(status, message)
        call sigma2_state_publish(trim(path)//'.next', path, status, message)
        call require_ok(status, message)
    end subroutine write_committed_store

    subroutine assert_committed_generation(path, expected)
        character(len=*), intent(in) :: path
        integer(int64),   intent(in) :: expected
        type(sigma2_state_header) :: header
        character(len=128)        :: message
        integer                   :: status
        call sigma2_state_read_header(path, header, status, message)
        call require_ok(status, message)
        call require(header%generation == expected, 'the committed generation is the expected one')
    end subroutine assert_committed_generation

    subroutine assert_file_unchanged(path, expected)
        character(len=*), intent(in) :: path
        integer(int8),    intent(in) :: expected(:)
        integer(int8), allocatable :: actual(:)
        call read_file_bytes(path, actual)
        call require(size(actual) == size(expected), 'the store keeps its size')
        if( size(actual) == size(expected) ) call require(all(actual == expected), 'the store keeps its bytes')
    end subroutine assert_file_unchanged

    subroutine read_file_bytes(path, bytes)
        character(len=*),           intent(in)  :: path
        integer(int8), allocatable, intent(out) :: bytes(:)
        integer(int64) :: file_bytes
        integer        :: funit, io_stat
        inquire(file=path, size=file_bytes, iostat=io_stat)
        call require(io_stat == 0 .and. file_bytes > 0_int64, 'the store can be sized')
        allocate(bytes(max(0_int64,file_bytes)))
        open(newunit=funit, file=path, access='stream', form='unformatted', status='old', &
            &action='read', iostat=io_stat)
        call require(io_stat == 0, 'the store can be opened')
        read(funit, pos=1, iostat=io_stat) bytes
        close(funit)
        call require(io_stat == 0, 'the store can be read')
    end subroutine read_file_bytes

    !> a state operation returns status 0; on failure its own message names what went wrong
    subroutine require_ok(status, message)
        integer,          intent(in) :: status
        character(len=*), intent(in) :: message
        call assert_int(0, status, 'sigma2 state operation succeeds: '//trim(message))
    end subroutine require_ok

    subroutine require(condition, message)
        logical,          intent(in) :: condition
        character(len=*), intent(in) :: message
        call assert_true(condition, message)
    end subroutine require

end submodule simple_sigma2_state_tester
