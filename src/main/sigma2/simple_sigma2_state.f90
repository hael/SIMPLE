!@descr: canonical sigma2 state validation, the commit of the parts' records and the stores' merges
! The store holds each half's global spectrum, the mean of the residual records an update last measured.
! An update (a matcher iteration) runs as one transaction: each part writes the records of the particles it
! updated, over its band; the master forms the new spectra from them (sigma2_state_commit_records), carrying
! the shells outside the band and a half without a record, and publishes the candidate (sigma2_state_publish).
! Merges of stores, the solve3D_addon extension and its union means weight each source's spectra by the
! active particles it stands for.
module simple_sigma2_state
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
use simple_defs,                   only: logfhandle
use simple_string,                 only: string
use simple_string_utils,           only: int2str, int2str_pad
use simple_syslib,                 only: del_file
use simple_sigma2_state_file,      only: sigma2_state_header, sigma2_state_read_header, sigma2_state_validate_file, &
    &sigma2_state_write_store, sigma2_state_read_global, sigma2_state_read_records, sigma2_state_publish, &
    &SIGMA2_PROV_RESIDUAL, SIGMA2_STATE_COMMITTED
implicit none
private

public :: sigma2_state_candidate_path, sigma2_state_records_path, sigma2_state_next_generation
public :: sigma2_state_prepare_update, sigma2_state_commit_records, sigma2_state_concatenate
public :: sigma2_state_validate_identity
public :: sigma2_state_extend, sigma2_state_union_means
public :: run_all_sigma2_state_tests
public :: sigma2_commit_bytes

interface
    !> white-box tests (submodule simple_sigma2_state_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_sigma2_state_tests()
    end subroutine run_all_sigma2_state_tests
end interface

contains

    !> Transaction-scoped name of the candidate that will commit the given
    !! generation: <committed stem>.g<generation>.next. Candidate and record
    !! names carry the generation they belong to, so a file left by another
    !! transaction (a crashed run, a second run in the same directory) can
    !! never be mistaken for this one.
    function sigma2_state_candidate_path(committed_path, generation) result(candidate_path)
        character(len=*), intent(in) :: committed_path
        integer(int64),   intent(in) :: generation
        type(string) :: candidate_path
        candidate_path = transaction_stem(committed_path)//'.g'//int2str(int(generation))//'.next'
    end function sigma2_state_candidate_path

    !> Transaction-scoped name of one part's record file for the update that
    !! commits the given generation: <committed stem>.g<generation>.part<NN>.records
    function sigma2_state_records_path(committed_path, generation, part, numlen) result(records_path)
        character(len=*), intent(in) :: committed_path
        integer(int64),   intent(in) :: generation
        integer,          intent(in) :: part, numlen
        type(string) :: records_path
        records_path = transaction_stem(committed_path)//'.g'//int2str(int(generation))//'.part'//&
            &int2str_pad(part,max(1,numlen))//'.records'
    end function sigma2_state_records_path

    !> The generation the next update of the committed state will commit
    subroutine sigma2_state_next_generation(committed_path, generation, status, message)
        character(len=*), intent(in)  :: committed_path
        integer(int64),   intent(out) :: generation
        integer,          intent(out) :: status
        character(len=*), intent(out) :: message
        type(sigma2_state_header) :: header
        generation = 0_int64
        call sigma2_state_read_header(committed_path, header, status, message)
        if( status /= 0 ) return
        if( header%state /= SIGMA2_STATE_COMMITTED )then
            status = 1; message = 'canonical sigma2 update source is not committed'; return
        endif
        generation = header%generation + 1_int64
    end subroutine sigma2_state_next_generation

    !> the committed path without its .bin extension
    function transaction_stem(committed_path) result(stem)
        character(len=*), intent(in) :: committed_path
        type(string) :: stem
        integer      :: l
        l = len_trim(committed_path)
        if( l > 4 )then
            if( committed_path(l-3:l) == '.bin' )then
                stem = committed_path(1:l-4)
                return
            endif
        endif
        stem = committed_path(1:l)
    end function transaction_stem

    !> An active particle record enters the global spectra only when every
    !! shell is finite and positive. Invalid records are skipped and counted
    !! in one warning.
    pure logical function record_is_valid(spectrum)
        real(real32), intent(in) :: spectrum(:)
        record_is_valid = all(ieee_is_finite(spectrum)) .and. all(spectrum > 0.0_real32)
    end function record_is_valid

    !> Opens the update that commits the next generation, before the workers run: the committed store is
    !! validated, and a candidate or record files of that generation left by another transaction (a crashed
    !! run) are removed.
    subroutine sigma2_state_prepare_update(committed_path, nparts, numlen, status, message)
        character(len=*), intent(in)  :: committed_path
        integer,          intent(in)  :: nparts, numlen
        integer,          intent(out) :: status
        character(len=*), intent(out) :: message
        integer(int64) :: generation
        integer        :: ipart
        call sigma2_state_validate_file(committed_path, status, message)
        if( status /= 0 ) return
        call sigma2_state_next_generation(committed_path, generation, status, message)
        if( status /= 0 ) return
        call del_file(sigma2_state_candidate_path(committed_path, generation))
        do ipart = 1, nparts
            call del_file(sigma2_state_records_path(committed_path, generation, ipart, numlen))
        enddo
    end subroutine sigma2_state_prepare_update

    !> The candidate of the next generation from the parts' record files, one a part, all of this transaction,
    !! of one band within the store's shells and no particle in two: per half, the band's shells are the mean of
    !! the valid records of the active particles, summed in particle order; the shells outside the band and a
    !! half without a record keep the committed spectra. nmerged: the records summed per half. The record files
    !! stay: the caller deletes them after publication, so a failed commit can be rerun.
    subroutine sigma2_state_commit_records(committed_path, candidate_path, records_paths, active, eo, nmerged, &
        &status, message)
        character(len=*), intent(in)  :: committed_path, candidate_path
        type(string),     intent(in)  :: records_paths(:)
        logical,          intent(in)  :: active(:)
        integer,          intent(in)  :: eo(:)
        integer(int64),   intent(out) :: nmerged(2)
        integer,          intent(out) :: status
        character(len=*), intent(out) :: message
        type :: part_records
            integer,      allocatable :: rows(:)
            real(real32), allocatable :: records(:,:)
        end type part_records
        type(part_records), allocatable :: parts(:)
        real(real32),       allocatable :: global(:,:)
        real(real64),       allocatable :: sums(:,:)
        integer,            allocatable :: src(:), pos(:)
        type(sigma2_state_header) :: header
        integer(int64)            :: generation, layout_digest, ninvalid
        integer                   :: nrows, i, j, row, half, kfrom, kto, fromp, top, band(2), b1, b2
        nmerged = 0_int64
        call sigma2_state_validate_file(committed_path, status, message)
        if( status /= 0 ) return
        call sigma2_state_read_header(committed_path, header, status, message)
        if( status /= 0 ) return
        if( header%state /= SIGMA2_STATE_COMMITTED )then
            status = 1; message = 'canonical sigma2 update source is not committed'; return
        endif
        nrows = int(header%nptcls)
        if( size(active) /= nrows .or. size(eo) /= nrows )then
            status = 1; message = 'sigma2 even/odd metadata has the wrong size'; return
        endif
        call sigma2_state_read_global(committed_path, global, status, message)
        if( status /= 0 ) return
        header%generation = header%generation + 1_int64
        header%provenance = SIGMA2_PROV_RESIDUAL
        ! each particle's record: its part (src) and place there (pos)
        allocate(parts(size(records_paths)))
        allocate(src(nrows), source=0)
        allocate(pos(nrows))
        band = [0,-1]
        do i = 1, size(records_paths)
            call sigma2_state_read_records(records_paths(i)%to_char(), generation, layout_digest, kfrom, kto, fromp, top, &
                &parts(i)%rows, parts(i)%records, status, message)
            if( status /= 0 ) return
            if( generation /= header%generation .or. layout_digest /= header%layout_digest )then
                status = 1; message = 'sigma2 records belong to another generation'; return
            endif
            if( kfrom < header%kfrom .or. kto > header%kto )then
                status = 1; message = 'sigma2 records lie outside the store''s shells'; return
            endif
            if( i == 1 )then
                band = [kfrom,kto]
            else if( kfrom /= band(1) .or. kto /= band(2) )then
                status = 1; message = 'the parts'' sigma2 records have different bands'; return
            endif
            if( fromp < 1 .or. top > nrows )then
                status = 1; message = 'sigma2 records lie outside the project'; return
            endif
            do j = 1, size(parts(i)%rows)
                row = parts(i)%rows(j)
                if( src(row) /= 0 )then
                    status = 1; message = 'a particle has sigma2 records in two parts'; return
                endif
                src(row) = i
                pos(row) = j
            enddo
        enddo
        ninvalid = 0_int64
        if( band(2) >= band(1) )then
            allocate(sums(band(1):band(2),2), source=0.0_real64)
            do row = 1, nrows
                if( src(row) == 0 ) cycle
                if( .not. active(row) ) cycle
                i = src(row)
                j = pos(row)
                if( .not. record_is_valid(parts(i)%records(:,j)) )then
                    ninvalid = ninvalid + 1_int64
                    cycle
                endif
                if( eo(row) < 0 .or. eo(row) > 1 )then
                    status = 1; message = 'active particle has invalid even/odd assignment'; return
                endif
                half = eo(row) + 1
                sums(:,half)  = sums(:,half) + real(parts(i)%records(:,j),real64)
                nmerged(half) = nmerged(half) + 1_int64
            enddo
            b1 = band(1) - int(header%kfrom) + 1
            b2 = band(2) - int(header%kfrom) + 1
            do half = 1, 2
                if( nmerged(half) > 0_int64 ) global(b1:b2,half) = real(sums(:,half)/real(nmerged(half),real64), real32)
            enddo
        endif
        if( ninvalid > 0_int64 ) write(logfhandle,'(A,I0,A)') '>>> WARNING: canonical sigma2 commit skipped ', &
            &ninvalid, ' active particle record(s) with non-finite or non-positive values'
        if( .not. all(ieee_is_finite(global)) )then
            status = 1; message = 'canonical global sigma2 is not finite'; return
        endif
        where( nmerged > 0_int64 ) header%nrecords = nmerged
        call sigma2_state_write_store(candidate_path, header, global, status, message)
    end subroutine sigma2_state_commit_records

    !> A candidate of identity header over the committed stores source_paths' rows one after another: each half's
    !! spectrum the mean of the sources' spectra weighted by the active particles of that half they hold (active,
    !! eo over the candidate's rows). The sources must have the candidate's shells and together its row count.
    subroutine sigma2_state_concatenate(source_paths, candidate_path, header, active, eo, status, message)
        type(string),              intent(in)    :: source_paths(:)
        character(len=*),          intent(in)    :: candidate_path
        type(sigma2_state_header), intent(inout) :: header
        logical,                   intent(in)    :: active(:)
        integer,                   intent(in)    :: eo(:)
        integer,                   intent(out)   :: status
        character(len=*),          intent(out)   :: message
        real(real32), allocatable :: spectra(:,:)
        real(real64), allocatable :: sums(:,:)
        type(sigma2_state_header) :: source
        integer(int64)            :: weights(2), total(2)
        integer                   :: isrc, offset, nshell, half
        if( size(active) /= header%nptcls .or. size(eo) /= header%nptcls )then
            status = 1; message = 'sigma2 even/odd metadata has the wrong size'; return
        endif
        nshell = int(header%kto-header%kfrom+1)
        allocate(sums(nshell,2), source=0.0_real64)
        total  = 0_int64
        offset = 0
        do isrc = 1, size(source_paths)
            call sigma2_state_read_header(source_paths(isrc)%to_char(), source, status, message)
            if( status /= 0 ) return
            if( source%kfrom /= header%kfrom .or. source%kto /= header%kto )then
                status = 1; message = 'concatenated sigma2 stores have incompatible shell bounds'; return
            endif
            if( offset + int(source%nptcls) > header%nptcls )then
                status = 1; message = 'concatenated sigma2 stores hold more rows than the candidate'; return
            endif
            call sigma2_state_read_global(source_paths(isrc)%to_char(), spectra, status, message)
            if( status /= 0 ) return
            call half_members(active(offset+1:offset+int(source%nptcls)), eo(offset+1:offset+int(source%nptcls)), &
                &weights, status, message)
            if( status /= 0 ) return
            do half = 1, 2
                sums(:,half) = sums(:,half) + real(weights(half),real64) * real(spectra(:,half),real64)
            enddo
            total  = total + weights
            offset = offset + int(source%nptcls)
        enddo
        if( offset /= header%nptcls )then
            status = 1; message = 'concatenated sigma2 stores do not cover the candidate rows'; return
        endif
        if( any(total == 0_int64) )then
            status = 1; message = 'canonical sigma2 has an empty even/odd half'; return
        endif
        deallocate(spectra)
        allocate(spectra(nshell,2))
        do half = 1, 2
            spectra(:,half) = real(sums(:,half)/real(total(half),real64), real32)
        enddo
        header%nrecords = total
        call sigma2_state_write_store(candidate_path, header, spectra, status, message)
    end subroutine sigma2_state_concatenate

    !> the active particles of each half among rows active, eo
    subroutine half_members(active, eo, counts, status, message)
        logical,          intent(in)  :: active(:)
        integer,          intent(in)  :: eo(:)
        integer(int64),   intent(out) :: counts(2)
        integer,          intent(out) :: status
        character(len=*), intent(out) :: message
        integer :: i
        status  = 0
        message = ''
        counts  = 0_int64
        do i = 1, size(active)
            if( .not. active(i) ) cycle
            if( eo(i) < 0 .or. eo(i) > 1 )then
                status = 1; message = 'active particle has invalid even/odd assignment'; return
            endif
            counts(eo(i)+1) = counts(eo(i)+1) + 1_int64
        enddo
    end subroutine half_members

    subroutine sigma2_state_validate_identity(path, box, smpd, kfrom, kto, nptcls, layout_digest, &
        &status, message, expected_state)
        character(len=*),         intent(in)  :: path
        integer,                  intent(in)  :: box, kfrom, kto, nptcls
        real,                     intent(in)  :: smpd
        integer(int64),           intent(in)  :: layout_digest
        integer,                  intent(out) :: status
        character(len=*),         intent(out) :: message
        integer(int32), optional, intent(in)  :: expected_state
        type(sigma2_state_header) :: header
        call sigma2_state_validate_file(path, status, message)
        if( status /= 0 ) return
        call sigma2_state_read_header(path, header, status, message)
        if( status /= 0 ) return
        if( header%box /= box .or. header%kfrom /= kfrom .or. header%kto /= kto .or. &
            &header%nptcls /= nptcls .or. header%layout_digest /= layout_digest .or. &
            &abs(header%smpd-real(smpd,real64)) > 1.0e-9_real64 )then
            status = 1; message = 'canonical sigma2 identity does not match the particle project'; return
        endif
        if( present(expected_state) )then
            if( header%state /= expected_state )then
                status = 1; message = 'canonical sigma2 transaction state does not match'; return
            endif
        endif
    end subroutine sigma2_state_validate_identity

    !> The extension's own candidate, header its identity (rows, layout digest, generation) with the frozen
    !! store's shells: the frozen store's spectra, so the particles it adds (seed_rows, halves eo) start from the
    !! frozen global curves. The frozen store is only read; the candidate is published by the caller.
    subroutine sigma2_state_extend(frozen_path, candidate_path, header, seed_rows, eo, status, message)
        character(len=*),          intent(in)    :: frozen_path, candidate_path
        type(sigma2_state_header), intent(inout) :: header
        logical,                   intent(in)    :: seed_rows(:)
        integer,                   intent(in)    :: eo(:)
        integer,                   intent(out)   :: status
        character(len=*),          intent(out)   :: message
        real(real32), allocatable :: spectra(:,:)
        type(sigma2_state_header) :: frozen
        call sigma2_state_validate_file(frozen_path, status, message)
        if( status /= 0 ) return
        call sigma2_state_read_header(frozen_path, frozen, status, message)
        if( status /= 0 ) return
        if( frozen%state /= SIGMA2_STATE_COMMITTED )then
            status = 1; message = 'the frozen sigma2 store is not committed'; return
        endif
        if( header%kfrom /= frozen%kfrom .or. header%kto /= frozen%kto .or. header%box /= frozen%box )then
            status = 1; message = 'the extended sigma2 store must keep the frozen store''s shells'; return
        endif
        if( size(seed_rows) /= header%nptcls .or. size(eo) /= header%nptcls )then
            status = 1; message = 'sigma2 extension masks have the wrong size'; return
        endif
        if( header%nptcls < frozen%nptcls )then
            status = 1; message = 'the extended sigma2 store has fewer rows than the frozen store'; return
        endif
        call half_members(seed_rows, eo, header%nrecords, status, message)
        if( status /= 0 ) return
        call sigma2_state_read_global(frozen_path, spectra, status, message)
        if( status /= 0 ) return
        call sigma2_state_write_store(candidate_path, header, spectra, status, message)
    end subroutine sigma2_state_extend

    !> The committed store republished as its next generation with each half's spectrum the mean of the frozen
    !! store's and its own, weighted by the active particles of the half each stands for (nfrozen, ncurrent)
    subroutine sigma2_state_union_means(committed_path, frozen_path, nfrozen, ncurrent, status, message)
        character(len=*), intent(in)  :: committed_path, frozen_path
        integer(int64),   intent(in)  :: nfrozen(2), ncurrent(2)
        integer,          intent(out) :: status
        character(len=*), intent(out) :: message
        real(real32), allocatable :: current(:,:), frozen(:,:)
        type(sigma2_state_header) :: header, frozen_header
        type(string)              :: candidate
        integer                   :: half
        call sigma2_state_validate_file(committed_path, status, message)
        if( status /= 0 ) return
        call sigma2_state_read_header(committed_path, header, status, message)
        if( status /= 0 ) return
        call sigma2_state_read_header(frozen_path, frozen_header, status, message)
        if( status /= 0 ) return
        if( frozen_header%kfrom /= header%kfrom .or. frozen_header%kto /= header%kto )then
            status = 1; message = 'the frozen sigma2 store has other shells'; return
        endif
        if( any(nfrozen < 0_int64) .or. any(ncurrent < 0_int64) .or. any(nfrozen + ncurrent == 0_int64) )then
            status = 1; message = 'sigma2 union means need particles in each half'; return
        endif
        call sigma2_state_read_global(committed_path, current, status, message)
        if( status == 0 ) call sigma2_state_read_global(frozen_path, frozen, status, message)
        if( status /= 0 ) return
        do half = 1, 2
            current(:,half) = real((real(nfrozen(half),real64)*real(frozen(:,half),real64) + &
                &real(ncurrent(half),real64)*real(current(:,half),real64)) / real(nfrozen(half)+ncurrent(half),real64), real32)
        enddo
        header%generation = header%generation + 1_int64
        header%nrecords   = nfrozen + ncurrent
        candidate = sigma2_state_candidate_path(committed_path, header%generation)
        call sigma2_state_write_store(candidate%to_char(), header, current, status, message)
        if( status == 0 ) call sigma2_state_publish(candidate%to_char(), committed_path, status, message)
        call candidate%kill
    end subroutine sigma2_state_union_means

    !> the bytes a commit holds: the store's global spectra (nshell shells, two halves), every part's rows and their
    !! records over the band (nrecords rows in all), the store's row maps (nrows) and the band's sums
    integer(int64) function sigma2_commit_bytes( nshell, nband, nrows, nrecords ) result( b )
        integer, intent(in) :: nshell, nband, nrows, nrecords
        b = 8_int64 * int(nshell, int64) + int(nrecords, int64) * (4_int64 + 4_int64 * int(nband, int64)) + &
            &8_int64 * int(nrows, int64) + 16_int64 * int(nband, int64)
    end function sigma2_commit_bytes

end module simple_sigma2_state
