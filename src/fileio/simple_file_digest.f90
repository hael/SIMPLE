!@descr: stable 64-bit digests for files and provenance records
module simple_file_digest
use, intrinsic :: iso_fortran_env, only: int8, int64
use simple_fileio, only: fopen, fclose
use simple_string, only: string
use simple_syslib, only: file_exists
implicit none
private
public :: file_digest, digest_begin, digest_text, digest_integer

integer(int64), parameter :: FNV_OFFSET         = int(z'CBF29CE484222325', int64)
integer(int64), parameter :: FNV_PRIME          = int(z'00000100000001B3', int64)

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
        integer,        parameter   :: CHUNK = 65536
        integer(int64), allocatable :: words(:)
        integer(int64)              :: fsize, pos, nwords, i
        integer(int8)               :: tail(8)
        integer                     :: funit, io_stat, ntail, j
        digest = 0_int64
        if( .not. file_exists(fname) ) return
        inquire(file=fname%to_char(), size=fsize)
        if( fsize < 0 ) return
        call fopen(funit, file=fname, status='OLD', action='READ', access='STREAM', iostat=io_stat)
        if( io_stat /= 0 ) return
        digest = digest_begin()
        allocate(words(CHUNK))
        pos    = 1
        nwords = fsize / 8_int64
        do while( nwords > 0 )
            i = min(int(CHUNK,int64), nwords)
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
        call fclose(funit)
        if( digest /= 0_int64 ) call digest_integer(digest, int(mod(fsize, 2147483647_int64)))
        if( digest == 0_int64 .and. io_stat == 0 ) digest = 1_int64
    end function file_digest

    subroutine digest_word( digest, word )
        integer(int64), intent(inout) :: digest
        integer(int64), intent(in)    :: word
        call digest_integer(digest, int(ibits(word, 0, 31)))
        call digest_integer(digest, int(ibits(word, 31, 31)))
        call digest_integer(digest, int(ibits(word, 62, 2)))
    end subroutine digest_word

end module simple_file_digest
