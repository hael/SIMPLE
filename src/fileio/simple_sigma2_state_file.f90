!@descr: versioned binary persistence and transaction primitives for canonical sigma2 state
! The store holds the two global spectra (one per even/odd half) and the identity of the particle layout they
! belong to; a part's record file holds the residual records of the particles one pass updated, over its band.
module simple_sigma2_state_file
use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
use simple_file_digest,            only: sigma2_state_digest_file => file_digest, sigma2_state_digest_begin => digest_begin, &
    &sigma2_state_digest_integer => digest_integer, sigma2_state_digest_text => digest_text
use simple_fileio,                 only: get_fpath
use simple_string,                 only: string
use simple_syslib,                 only: file_exists, simple_sync_file, simple_sync_dir, simple_atomic_replace
implicit none
private

public :: sigma2_state_header
public :: sigma2_state_init_header, sigma2_state_read_header, sigma2_state_write_store
public :: sigma2_state_read_global
public :: sigma2_state_write_records, sigma2_state_read_records
public :: sigma2_state_validate_file, sigma2_state_publish
public :: sigma2_state_digest_begin, sigma2_state_digest_text, sigma2_state_digest_integer
public :: sigma2_state_digest_file, sigma2_state_artifact_signature
public :: SIGMA2_STATE_FNAME, SIGMA2_STATE_NEXT_FNAME
public :: SIGMA2_PROV_PSPEC, SIGMA2_PROV_RESIDUAL
public :: SIGMA2_STATE_CANDIDATE, SIGMA2_STATE_COMMITTED

character(len=*),  parameter :: SIGMA2_STATE_FNAME      = 'sigma2_state.bin'
character(len=*),  parameter :: SIGMA2_STATE_NEXT_FNAME = 'sigma2_state.next'
character(len=16), parameter :: STATE_MAGIC             = 'SIMPLE_SIGMA2_V3'
character(len=16), parameter :: RECORDS_MAGIC           = 'SIMPLE_S2_RECS_3'

! version 3: the two global spectra only, no particle section; earlier versions are refused (a store that is
! not consumable is seeded again).
integer(int32), parameter :: SIGMA2_STATE_VERSION   = 3_int32
integer(int32), parameter :: SIGMA2_PROV_PSPEC      = 1_int32
integer(int32), parameter :: SIGMA2_PROV_RESIDUAL   = 2_int32
integer(int32), parameter :: SIGMA2_STATE_CANDIDATE = 1_int32
integer(int32), parameter :: SIGMA2_STATE_COMMITTED = 2_int32

integer(int64), parameter :: STATE_HEADER_BYTES   = 512_int64
integer(int64), parameter :: RECORDS_HEADER_BYTES = 256_int64
integer,        parameter :: STATE_NWORDS         = 32
integer,        parameter :: RECORDS_NWORDS       = 16

integer, parameter :: W_VERSION       = 1, W_HEADER_BYTES=2, W_REAL_BYTES=3, W_KFROM=4, W_KTO=5
integer, parameter :: W_NPTCLS        = 6, W_BOX=7, W_GENERATION=10
integer, parameter :: W_PROVENANCE    = 11, W_STATE=12, W_LAYOUT_DIGEST=14
integer, parameter :: W_GLOBAL_OFFSET = 15, W_FILE_BYTES=17, W_SMPD_BITS=19
integer, parameter :: W_NRECORDS_EVEN = 20, W_NRECORDS_ODD=21

integer, parameter :: RW_VERSION     = 1, RW_HEADER_BYTES=2, RW_REAL_BYTES=3, RW_KFROM=4, RW_KTO=5
integer, parameter :: RW_FROMP       = 6, RW_TOP=7, RW_GENERATION=8, RW_LAYOUT_DIGEST=9
integer, parameter :: RW_NRECORDS    = 10, RW_ROWS_OFFSET=11, RW_DATA_OFFSET=12, RW_FILE_BYTES=13

type :: sigma2_state_header
    integer(int32) :: version       = SIGMA2_STATE_VERSION
    integer(int32) :: real_bytes    = 0_int32
    integer(int32) :: kfrom         = 0_int32
    integer(int32) :: kto           = -1_int32
    integer(int32) :: nptcls        = 0_int32
    integer(int32) :: box           = 0_int32
    integer(int32) :: provenance    = 0_int32
    integer(int32) :: state         = SIGMA2_STATE_CANDIDATE
    integer(int64) :: generation    = 0_int64
    integer(int64) :: layout_digest = 0_int64
    integer(int64) :: global_offset = 0_int64
    integer(int64) :: file_bytes    = 0_int64
    integer(int64) :: nrecords(2)   = 0_int64 !< the records of each half the spectra were last formed from
    real(real64)   :: smpd          = 0.0_real64
end type sigma2_state_header

contains

    subroutine sigma2_state_init_header(header, kfrom, kto, nptcls, box, smpd, generation, layout_digest, provenance)
        type(sigma2_state_header), intent(out) :: header
        integer,                   intent(in)  :: kfrom, kto, nptcls, box
        real,                      intent(in)  :: smpd
        integer(int64),            intent(in)  :: generation, layout_digest
        integer(int32),            intent(in)  :: provenance
        header%version       = SIGMA2_STATE_VERSION
        header%real_bytes    = int(storage_size(0.0_real32)/8, int32)
        header%kfrom         = int(kfrom, int32)
        header%kto           = int(kto, int32)
        header%nptcls        = int(nptcls, int32)
        header%box           = int(box, int32)
        header%generation    = generation
        header%layout_digest = layout_digest
        header%provenance    = provenance
        header%state         = SIGMA2_STATE_CANDIDATE
        header%nrecords      = 0_int64
        header%smpd          = real(smpd, real64)
        call set_state_layout(header)
    end subroutine sigma2_state_init_header

    subroutine set_state_layout(header)
        type(sigma2_state_header), intent(inout) :: header
        integer(int64) :: nshell, global_bytes
        nshell = int(header%kto, int64) - int(header%kfrom, int64) + 1_int64
        global_bytes         = nshell * 2_int64 * int(header%real_bytes, int64)
        header%global_offset = STATE_HEADER_BYTES + 1_int64
        header%file_bytes    = header%global_offset + global_bytes - 1_int64
    end subroutine set_state_layout

    subroutine sigma2_state_read_header(path, header, status, message)
        character(len=*),          intent(in)  :: path
        type(sigma2_state_header), intent(out) :: header
        integer,                   intent(out) :: status
        character(len=*),          intent(out) :: message
        character(len=16) :: magic
        integer(int64)    :: words(STATE_NWORDS)
        integer           :: funit, io_stat
        header  = sigma2_state_header()
        status  = 0
        message = ''
        if( .not. file_exists(path) )then
            status = 1; message = 'sigma2 state file does not exist:'//trim(path); return
        endif
        open(newunit=funit, file=trim(path), access='stream', form='unformatted', &
            &status='old', action='read', iostat=io_stat)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot open sigma2 state header'; return
        endif
        read(funit, pos=1, iostat=io_stat) magic
        if( io_stat == 0 ) read(funit, pos=17, iostat=io_stat) words
        close(funit)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot read sigma2 state header'; return
        endif
        if( magic /= STATE_MAGIC )then
            status = 1; message = 'invalid sigma2 state magic (not a version-3 store)'; return
        endif
        if( words(W_HEADER_BYTES) /= STATE_HEADER_BYTES )then
            status = 1; message = 'invalid sigma2 state header size'; return
        endif
        call unpack_state_header(words, header)
        call validate_header_values(header, status, message)
    end subroutine sigma2_state_read_header

    subroutine pack_state_header(header, words)
        type(sigma2_state_header), intent(in)  :: header
        integer(int64),            intent(out) :: words(STATE_NWORDS)
        words = 0_int64
        words(W_VERSION)       = int(header%version, int64)
        words(W_HEADER_BYTES)  = STATE_HEADER_BYTES
        words(W_REAL_BYTES)    = int(header%real_bytes, int64)
        words(W_KFROM)         = int(header%kfrom, int64)
        words(W_KTO)           = int(header%kto, int64)
        words(W_NPTCLS)        = int(header%nptcls, int64)
        words(W_BOX)           = int(header%box, int64)
        words(W_GENERATION)    = header%generation
        words(W_PROVENANCE)    = int(header%provenance, int64)
        words(W_STATE)         = int(header%state, int64)
        words(W_LAYOUT_DIGEST) = header%layout_digest
        words(W_GLOBAL_OFFSET) = header%global_offset
        words(W_FILE_BYTES)    = header%file_bytes
        words(W_SMPD_BITS)     = transfer(header%smpd, words(W_SMPD_BITS))
        words(W_NRECORDS_EVEN) = header%nrecords(1)
        words(W_NRECORDS_ODD)  = header%nrecords(2)
    end subroutine pack_state_header

    subroutine unpack_state_header(words, header)
        integer(int64),            intent(in)  :: words(STATE_NWORDS)
        type(sigma2_state_header), intent(out) :: header
        header%version       = int(words(W_VERSION), int32)
        header%real_bytes    = int(words(W_REAL_BYTES), int32)
        header%kfrom         = int(words(W_KFROM), int32)
        header%kto           = int(words(W_KTO), int32)
        header%nptcls        = int(words(W_NPTCLS), int32)
        header%box           = int(words(W_BOX), int32)
        header%generation    = words(W_GENERATION)
        header%provenance    = int(words(W_PROVENANCE), int32)
        header%state         = int(words(W_STATE), int32)
        header%layout_digest = words(W_LAYOUT_DIGEST)
        header%global_offset = words(W_GLOBAL_OFFSET)
        header%file_bytes    = words(W_FILE_BYTES)
        header%nrecords(1)   = words(W_NRECORDS_EVEN)
        header%nrecords(2)   = words(W_NRECORDS_ODD)
        header%smpd          = transfer(words(W_SMPD_BITS), header%smpd)
    end subroutine unpack_state_header

    subroutine validate_header_values(header, status, message)
        type(sigma2_state_header), intent(in)  :: header
        integer,                   intent(out) :: status
        character(len=*),          intent(out) :: message
        type(sigma2_state_header) :: expected
        status  = 0
        message = ''
        if( header%version /= SIGMA2_STATE_VERSION )then
            status = 1; message = 'unsupported sigma2 state version'; return
        endif
        if( header%real_bytes /= storage_size(0.0_real32)/8 )then
            status = 1; message = 'unsupported sigma2 state scalar kind'; return
        endif
        if( header%kfrom < 0 .or. header%kto < header%kfrom )then
            status = 1; message = 'invalid sigma2 state shell bounds'; return
        endif
        if( header%nptcls < 1 .or. header%box < 1 )then
            status = 1; message = 'invalid sigma2 state dimensions'; return
        endif
        if( header%smpd <= 0.0_real64 )then
            status = 1; message = 'invalid sigma2 state sampling distance'; return
        endif
        select case(header%provenance)
            case(SIGMA2_PROV_PSPEC, SIGMA2_PROV_RESIDUAL)
            case default
                status = 1; message = 'invalid sigma2 state provenance'; return
        end select
        if( header%generation < 1_int64 .or. header%layout_digest == 0_int64 )then
            status = 1; message = 'invalid sigma2 state generation or layout identity'; return
        endif
        if( header%state /= SIGMA2_STATE_CANDIDATE .and. header%state /= SIGMA2_STATE_COMMITTED )then
            status = 1; message = 'invalid sigma2 state transaction state'; return
        endif
        if( any(header%nrecords < 0_int64) )then
            status = 1; message = 'invalid sigma2 state record counts'; return
        endif
        expected = header
        call set_state_layout(expected)
        if( header%global_offset /= expected%global_offset .or. header%file_bytes /= expected%file_bytes )then
            status = 1; message = 'invalid sigma2 state section layout'; return
        endif
    end subroutine validate_header_values

    !> A fresh candidate at path: the header of the given identity and the two global spectra (shells, half: even,
    !! odd), written whole and synced once; a candidate left at path is replaced
    subroutine sigma2_state_write_store(path, header, spectra, status, message)
        character(len=*),          intent(in)    :: path
        type(sigma2_state_header), intent(inout) :: header
        real(real32),              intent(in)    :: spectra(:,:)
        integer,                   intent(out)   :: status
        character(len=*),          intent(out)   :: message
        integer :: funit, io_stat
        status  = 0
        message = ''
        header%state = SIGMA2_STATE_CANDIDATE
        call set_state_layout(header)
        call validate_header_values(header, status, message)
        if( status /= 0 ) return
        if( any(shape(spectra) /= [int(header%kto-header%kfrom+1),2]) )then
            status = 1; message = 'invalid sigma2 global section shape'; return
        endif
        open(newunit=funit, file=trim(path), access='stream', form='unformatted', &
            &status='replace', action='write', iostat=io_stat)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot create sigma2 candidate'; return
        endif
        call write_header_unit(funit, header, io_stat)
        if( io_stat == 0 ) write(funit, pos=header%global_offset, iostat=io_stat) spectra
        flush(funit)
        close(funit)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot write sigma2 candidate'; return
        endif
        call simple_sync_file(path, io_stat)
        status = io_stat
        if( status /= 0 ) message = 'cannot sync sigma2 candidate'
    end subroutine sigma2_state_write_store

    subroutine write_header_unit(funit, header, io_stat)
        integer,                   intent(in)  :: funit
        type(sigma2_state_header), intent(in)  :: header
        integer,                   intent(out) :: io_stat
        integer(int64) :: words(STATE_NWORDS)
        call pack_state_header(header, words)
        write(funit, pos=1, iostat=io_stat) STATE_MAGIC
        if( io_stat == 0 ) write(funit, pos=17, iostat=io_stat) words
    end subroutine write_header_unit

    subroutine sigma2_state_read_global(path, spectra, status, message)
        character(len=*),          intent(in)  :: path
        real(real32), allocatable, intent(out) :: spectra(:,:) !< (shells, half): even, odd
        integer,                   intent(out) :: status
        character(len=*),          intent(out) :: message
        type(sigma2_state_header) :: header
        integer                   :: funit, io_stat, nshell
        call sigma2_state_read_header(path, header, status, message)
        if( status /= 0 ) return
        nshell = int(header%kto-header%kfrom+1)
        allocate(spectra(nshell,2))
        open(newunit=funit, file=trim(path), access='stream', form='unformatted', &
            &status='old', action='read', iostat=io_stat)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot open sigma2 global section'; return
        endif
        read(funit, pos=header%global_offset, iostat=io_stat) spectra
        close(funit)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot read sigma2 global section'; return
        endif
        status  = 0
        message = ''
    end subroutine sigma2_state_read_global

    subroutine sigma2_state_validate_file(path, status, message)
        character(len=*), intent(in)  :: path
        integer,          intent(out) :: status
        character(len=*), intent(out) :: message
        type(sigma2_state_header) :: header
        integer(int64)            :: file_bytes
        call sigma2_state_read_header(path, header, status, message)
        if( status /= 0 ) return
        inquire(file=trim(path), size=file_bytes, iostat=status)
        if( status /= 0 )then
            message = 'cannot inspect sigma2 state file size'; return
        endif
        if( file_bytes /= header%file_bytes )then
            status = 1; message = 'sigma2 state file size does not match header'; return
        endif
    end subroutine sigma2_state_validate_file

    subroutine sigma2_state_publish(candidate_path, committed_path, status, message)
        character(len=*), intent(in)  :: candidate_path, committed_path
        integer,          intent(out) :: status
        character(len=*), intent(out) :: message
        type(sigma2_state_header) :: header
        type(string)              :: parent
        integer                   :: funit, io_stat
        call sigma2_state_validate_file(candidate_path, status, message)
        if( status /= 0 ) return
        call sigma2_state_read_header(candidate_path, header, status, message)
        if( status /= 0 ) return
        if( header%state /= SIGMA2_STATE_CANDIDATE )then
            status = 1; message = 'only a sigma2 candidate can be published'; return
        endif
        header%state = SIGMA2_STATE_COMMITTED
        open(newunit=funit, file=trim(candidate_path), access='stream', form='unformatted', &
            &status='old', action='readwrite', iostat=io_stat)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot open sigma2 candidate for publication'; return
        endif
        call write_header_unit(funit, header, io_stat)
        flush(funit)
        close(funit)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot mark sigma2 candidate committed'; return
        endif
        call simple_sync_file(candidate_path, io_stat)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot sync committed sigma2 candidate'; return
        endif
        call simple_atomic_replace(candidate_path, committed_path, io_stat)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot atomically publish sigma2 state'; return
        endif
        parent = get_fpath(string(committed_path))
        call simple_sync_dir(parent, io_stat)
        call parent%kill
        status = io_stat
        if( status /= 0 ) message = 'cannot sync sigma2 state directory'
    end subroutine sigma2_state_publish

    !> A part's record file at path (a new file): the residual records(kfrom:kto, i) of the particles rows(i), which
    !! increase strictly within fromp:top, for the transaction of the given generation and layout; synced once.
    !! An empty part writes no records.
    subroutine sigma2_state_write_records(path, generation, layout_digest, kfrom, kto, fromp, top, rows, records, &
        &status, message)
        character(len=*), intent(in)  :: path
        integer(int64),   intent(in)  :: generation, layout_digest
        integer,          intent(in)  :: kfrom, kto, fromp, top
        integer,          intent(in)  :: rows(:)
        real(real32),     intent(in)  :: records(:,:)
        integer,          intent(out) :: status
        character(len=*), intent(out) :: message
        integer(int64) :: words(RECORDS_NWORDS), rows_offset, data_offset
        integer        :: funit, io_stat, n
        status  = 0
        message = ''
        n = size(rows)
        if( kto < kfrom .or. top < fromp .or. size(records,1) /= kto-kfrom+1 .or. size(records,2) /= n )then
            status = 1; message = 'invalid sigma2 record set'; return
        endif
        if( n > 0 )then
            if( rows(1) < fromp .or. rows(n) > top )then
                status = 1; message = 'sigma2 records lie outside the part'; return
            endif
            if( n > 1 )then
                if( any(rows(2:n) <= rows(1:n-1)) )then
                    status = 1; message = 'sigma2 record rows do not increase'; return
                endif
            endif
        endif
        if( file_exists(path) )then
            status = 1; message = 'sigma2 record file already exists'; return
        endif
        rows_offset = RECORDS_HEADER_BYTES + 1_int64
        data_offset = rows_offset + int(n,int64)*4_int64
        words = 0_int64
        words(RW_VERSION)       = int(SIGMA2_STATE_VERSION,int64)
        words(RW_HEADER_BYTES)  = RECORDS_HEADER_BYTES
        words(RW_REAL_BYTES)    = int(storage_size(0.0_real32)/8,int64)
        words(RW_KFROM)         = int(kfrom,int64)
        words(RW_KTO)           = int(kto,int64)
        words(RW_FROMP)         = int(fromp,int64)
        words(RW_TOP)           = int(top,int64)
        words(RW_GENERATION)    = generation
        words(RW_LAYOUT_DIGEST) = layout_digest
        words(RW_NRECORDS)      = int(n,int64)
        words(RW_ROWS_OFFSET)   = rows_offset
        words(RW_DATA_OFFSET)   = data_offset
        words(RW_FILE_BYTES)    = data_offset + int(size(records),int64)*4_int64 - 1_int64
        open(newunit=funit, file=trim(path), access='stream', form='unformatted', &
            &status='new', action='write', iostat=io_stat)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot create sigma2 record file'; return
        endif
        write(funit, pos=1, iostat=io_stat) RECORDS_MAGIC
        if( io_stat == 0 ) write(funit, pos=17, iostat=io_stat) words
        ! the header's last byte, so an empty part's file has the header's full size
        if( io_stat == 0 ) write(funit, pos=RECORDS_HEADER_BYTES, iostat=io_stat) achar(0)
        if( io_stat == 0 .and. n > 0 ) write(funit, pos=rows_offset, iostat=io_stat) int(rows,int32)
        if( io_stat == 0 .and. n > 0 ) write(funit, pos=data_offset, iostat=io_stat) records
        flush(funit)
        close(funit)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot write sigma2 record file'; return
        endif
        call simple_sync_file(path, io_stat)
        status = io_stat
        if( status /= 0 ) message = 'cannot sync sigma2 record file'
    end subroutine sigma2_state_write_records

    !> The record file at path whole: its transaction (generation, layout), band kfrom:kto, part fromp:top, the rows
    !! and records(kfrom:kto, i) of row(i); the layout and the rows' order are validated
    subroutine sigma2_state_read_records(path, generation, layout_digest, kfrom, kto, fromp, top, rows, records, &
        &status, message)
        character(len=*),          intent(in)  :: path
        integer(int64),            intent(out) :: generation, layout_digest
        integer,                   intent(out) :: kfrom, kto, fromp, top
        integer,      allocatable, intent(out) :: rows(:)
        real(real32), allocatable, intent(out) :: records(:,:)
        integer,                   intent(out) :: status
        character(len=*),          intent(out) :: message
        character(len=16) :: magic
        integer(int64)    :: words(RECORDS_NWORDS), actual_bytes, expected_bytes
        integer(int32), allocatable :: rows32(:)
        integer :: funit, io_stat, n, nshell
        status  = 0
        message = ''
        generation = 0_int64; layout_digest = 0_int64
        kfrom = 0; kto = -1; fromp = 0; top = -1
        if( .not. file_exists(path) )then
            status = 1; message = 'sigma2 record file does not exist'; return
        endif
        open(newunit=funit, file=trim(path), access='stream', form='unformatted', &
            &status='old', action='read', iostat=io_stat)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot open sigma2 record file'; return
        endif
        read(funit, pos=1, iostat=io_stat) magic
        if( io_stat == 0 ) read(funit, pos=17, iostat=io_stat) words
        if( io_stat /= 0 )then
            close(funit)
            status = io_stat; message = 'cannot read sigma2 record header'; return
        endif
        if( magic /= RECORDS_MAGIC .or. words(RW_VERSION) /= SIGMA2_STATE_VERSION .or. &
            &words(RW_HEADER_BYTES) /= RECORDS_HEADER_BYTES .or. words(RW_REAL_BYTES) /= 4_int64 )then
            close(funit)
            status = 1; message = 'invalid sigma2 record header'; return
        endif
        kfrom = int(words(RW_KFROM)); kto = int(words(RW_KTO))
        fromp = int(words(RW_FROMP)); top = int(words(RW_TOP))
        generation = words(RW_GENERATION); layout_digest = words(RW_LAYOUT_DIGEST)
        n      = int(words(RW_NRECORDS))
        nshell = kto - kfrom + 1
        expected_bytes = RECORDS_HEADER_BYTES + int(n,int64)*4_int64 + int(nshell,int64)*int(n,int64)*4_int64
        inquire(file=trim(path), size=actual_bytes, iostat=io_stat)
        if( io_stat /= 0 .or. nshell < 1 .or. n < 0 .or. top < fromp .or. n > top-fromp+1 .or. &
            &words(RW_ROWS_OFFSET) /= RECORDS_HEADER_BYTES+1_int64 .or. &
            &words(RW_DATA_OFFSET) /= words(RW_ROWS_OFFSET)+int(n,int64)*4_int64 .or. &
            &words(RW_FILE_BYTES) /= expected_bytes .or. actual_bytes /= expected_bytes .or. &
            &generation < 1_int64 .or. layout_digest == 0_int64 )then
            close(funit)
            status = 1; message = 'invalid sigma2 record layout'; return
        endif
        allocate(rows32(n), records(nshell,n))
        if( n > 0 ) read(funit, pos=words(RW_ROWS_OFFSET), iostat=io_stat) rows32
        if( io_stat == 0 .and. n > 0 ) read(funit, pos=words(RW_DATA_OFFSET), iostat=io_stat) records
        close(funit)
        if( io_stat /= 0 )then
            status = io_stat; message = 'cannot read sigma2 records'; return
        endif
        rows = int(rows32)
        if( n > 0 )then
            if( rows(1) < fromp .or. rows(n) > top )then
                status = 1; message = 'sigma2 records lie outside their part'; return
            endif
            if( n > 1 )then
                if( any(rows(2:n) <= rows(1:n-1)) )then
                    status = 1; message = 'sigma2 record rows do not increase'; return
                endif
            endif
        endif
    end subroutine sigma2_state_read_records

    !> Generation of a structurally valid committed sigma2 artifact, 0 when invalid.
    !! The manifest does not compare header or payload checksums.
    integer(int64) function sigma2_state_artifact_signature( fname ) result( signature )
        class(string), intent(in) :: fname
        type(sigma2_state_header) :: header
        character(len=256)        :: message
        integer                   :: status
        signature = 0_int64
        call sigma2_state_validate_file(fname%to_char(), status, message)
        if( status /= 0 ) return
        call sigma2_state_read_header(fname%to_char(), header, status, message)
        if( status /= 0 .or. header%state /= SIGMA2_STATE_COMMITTED ) return
        signature = header%generation
    end function sigma2_state_artifact_signature

end module simple_sigma2_state_file
