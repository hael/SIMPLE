!@descr: stable 64-bit digests for files and provenance records
module simple_file_digest
use, intrinsic :: iso_fortran_env, only: int8, int64
use simple_fileio,                 only: fopen, fclose
use simple_string,                 only: string
use simple_syslib,                 only: file_exists
implicit none
private
public :: file_digest, files_digest, digest_begin, digest_text, digest_integer

integer,        parameter :: CHUNK      = 65536                           !< words a read
integer,        parameter :: NAME_LEN   = 4096                            !< longest file name files_digest takes
integer(int64), parameter :: FNV_OFFSET = int(z'CBF29CE484222325', int64)
integer(int64), parameter :: FNV_PRIME  = int(z'00000100000001B3', int64)
integer(int64), parameter :: FNV_PRIME5 = int(z'0CAEE32A7D4F6A63', int64) !< FNV_PRIME**5 modulo 2**64
integer(int64), parameter :: FNV_PRIME8 = int(z'1EFAC7090AEF4A21', int64) !< FNV_PRIME**8 modulo 2**64

contains

    pure integer(int64) function fnv_integer(seed, value, nbytes) result(hash)
        integer(int64), intent(in) :: seed, value
        integer,        intent(in) :: nbytes
        integer :: i
        hash = seed
        do i = 0, nbytes-1
            hash = ieor(hash, ibits(value, 8*i, 8))
            hash = hash * FNV_PRIME
        enddo
    end function fnv_integer

    pure integer(int64) function digest_begin() result(hash)
        hash = FNV_OFFSET
    end function digest_begin

    pure subroutine digest_text(hash, text)
        integer(int64),   intent(inout) :: hash
        character(len=*), intent(in)    :: text
        integer :: i
        do i = 1, len_trim(text)
            hash = ieor(hash, int(iachar(text(i:i)),int64))
            hash = hash * FNV_PRIME
        enddo
        hash = ieor(hash, int(10,int64))
        hash = hash * FNV_PRIME
    end subroutine digest_text

    pure subroutine digest_integer(hash, value)
        integer(int64), intent(inout) :: hash
        integer,        intent(in)    :: value
        hash = fnv_integer(hash, int(value,int64), 8)
    end subroutine digest_integer

    !> Stable on-disk digest: mix 8-byte words, signed tail bytes and the size. Zero denotes an unreadable file.
    integer(int64) function file_digest( fname ) result( digest )
        class(string), intent(in) :: fname
        integer(int64), allocatable :: words(:)
        integer(int64) :: fsize
        integer        :: funit, io_stat
        digest = 0_int64
        if( .not. file_exists(fname) ) return
        inquire(file=fname%to_char(), size=fsize)
        if( fsize < 0 ) return
        call fopen(funit, file=fname, status='OLD', action='READ', access='STREAM', iostat=io_stat)
        if( io_stat /= 0 ) return
        allocate(words(CHUNK))
        digest = unit_digest(funit, fsize, words)
        call fclose(funit)
    end function file_digest

    !> file_digest of each file, the files digested concurrently: one file a thread, opened and closed one at a time; a
    !! name given twice is digested once, as a file is connected to one unit at a time
    subroutine files_digest( fnames, digests )
        !$ use omp_lib, only: omp_get_max_threads, omp_get_thread_num
        class(string),  intent(in)  :: fnames(:)
        integer(int64), intent(out) :: digests(size(fnames))
        character(len=NAME_LEN), allocatable :: names(:)
        integer(int64),          allocatable :: words(:,:), fsizes(:)
        integer,                 allocatable :: first(:)
        integer :: i, j, n, nthr, ithr, funit, io_stat
        n = size(fnames)
        digests = 0_int64
        if( n == 0 ) return
        allocate(names(n), fsizes(n), first(n))
        do i = 1, n
            fsizes(i) = -1_int64
            names(i)  = ''
            first(i)  = i
            if( .not. file_exists(fnames(i)) ) cycle
            if( fnames(i)%strlen_trim() > NAME_LEN ) cycle
            inquire(file=fnames(i)%to_char(), size=fsizes(i))
            call fnames(i)%to_static(names(i))
            do j = 1, i-1
                if( names(j) == names(i) )then
                    first(i) = j
                    exit
                endif
            enddo
        enddo
        nthr = 1
        !$ nthr = omp_get_max_threads()
        allocate(words(CHUNK,nthr))
        !$omp parallel do default(shared) private(i,ithr,funit,io_stat) schedule(dynamic,1) num_threads(min(nthr,n))
        do i = 1, n
            if( fsizes(i) < 0 .or. first(i) /= i ) cycle
            ithr = 1
            !$ ithr = omp_get_thread_num() + 1
            !$omp critical(file_digest_unit)
            open(newunit=funit, file=names(i), status='old', action='read', access='stream', iostat=io_stat)
            !$omp end critical(file_digest_unit)
            if( io_stat /= 0 ) cycle
            digests(i) = unit_digest(funit, fsizes(i), words(:,ithr))
            !$omp critical(file_digest_unit)
            close(funit)
            !$omp end critical(file_digest_unit)
        enddo
        !$omp end parallel do
        do i = 1, n
            if( first(i) /= i ) digests(i) = digests(first(i))
        enddo
    end subroutine files_digest

    !> the digest of an open stream unit of fsize bytes, read through words; zero when a read fails
    integer(int64) function unit_digest( funit, fsize, words ) result( digest )
        integer,        intent(in)    :: funit
        integer(int64), intent(in)    :: fsize
        integer(int64), intent(inout) :: words(:)
        integer(int64) :: pos, nwords, i
        integer(int8)  :: tail(8)
        integer        :: io_stat, ntail, j
        io_stat = 0
        digest  = digest_begin()
        pos     = 1
        nwords  = fsize / 8_int64
        do while( nwords > 0 )
            i = min(int(size(words),int64), nwords)
            read(funit, pos=pos, iostat=io_stat) words(1:i)
            if( io_stat /= 0 )then
                digest = 0_int64
                exit
            endif
            do j = 1, int(i)
                call digest_word(digest, words(j))
            enddo
            pos    = pos + 8_int64*i
            nwords = nwords - i
        enddo
        ntail = int(fsize - 8_int64*(fsize/8_int64))
        if( digest /= 0_int64 .and. ntail > 0 )then
            read(funit, pos=pos, iostat=io_stat) tail(1:ntail)
            if( io_stat /= 0 )then
                digest = 0_int64
            else
                do j = 1, ntail
                    call digest_integer(digest, int(tail(j)))
                enddo
            endif
        endif
        if( digest /= 0_int64 ) call digest_integer(digest, int(mod(fsize, 2147483647_int64)))
        if( digest == 0_int64 .and. io_stat == 0 ) digest = 1_int64
    end function unit_digest

    !> digest_integer of the word's fields (bits 0-30, 31-61, 62-63): a run of zero bytes multiplies by a power of
    !! the prime in one step, so each 31-bit field takes four multiplies and the 2-bit field one
    subroutine digest_word( digest, word )
        integer(int64), intent(inout) :: digest
        integer(int64), intent(in)    :: word
        call digest_field31(digest, ibits(word, 0, 31))
        call digest_field31(digest, ibits(word, 31, 31))
        digest = ieor(digest, ibits(word, 62, 2)) * FNV_PRIME8
    end subroutine digest_word

    subroutine digest_field31( digest, field )
        integer(int64), intent(inout) :: digest
        integer(int64), intent(in)    :: field
        digest = ieor(digest, ibits(field,  0, 8)) * FNV_PRIME
        digest = ieor(digest, ibits(field,  8, 8)) * FNV_PRIME
        digest = ieor(digest, ibits(field, 16, 8)) * FNV_PRIME
        digest = ieor(digest, ibits(field, 24, 8)) * FNV_PRIME5
    end subroutine digest_field31

end module simple_file_digest
