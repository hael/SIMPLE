!@descr: contains various string manipulation subroutines and functions
! adapted from George Benthien's string module http://gbenthien.net/strings/str-index.html
! modification and additions by Cyril Reboul, Michael Eager & Hans Elmlund
module simple_string_utils
use simple_error,  only: simple_exception
use simple_string, only: string
use simple_defs_string
use simple_defs
use, intrinsic :: iso_c_binding
implicit none

integer, parameter :: LOG_LABEL_LEN = 17 !< label column of an iteration's readout lines (log_item)

private :: round_sig, exp_text, strip_trailing_zeros

interface str2format
    module procedure str2format_real
    module procedure str2format_dp
end interface str2format

interface str2int
    module procedure str2int_char
    module procedure str2int_str
    module procedure str2int_str_stat
    module procedure str2int_char_stat
end interface str2int

interface str2real
    module procedure str2real_char
    module procedure str2real_str
end interface str2real

interface real2str
    module procedure realsp2str
    module procedure realdp2str
end interface real2str

interface split
    module procedure split_char
    module procedure split_string
end interface split

interface findloc_str
    module procedure findloc_str_str
    module procedure findloc_str_char
end interface findloc_str

interface lex_sort
    module procedure lex_sort_char
    module procedure lex_sort_str
end interface lex_sort

contains

    pure function spaces( n ) result( str )
        integer, intent(in) :: n
        character(len=:), allocatable :: str
        if( n <= 0 ) return
        allocate(character(len=n) :: str)
        str(:) = ' '
    end function spaces

    function cast_str_types( str ) result( str_tmp )
        class(*), intent(in) :: str
        character(len=:), allocatable :: str_tmp
        select type(str)
            type is (string)
                str_tmp = str%to_char()
            type is (character(*))
                str_tmp = trim(str)
            class default
                call simple_exception('Unsupported type', __FILENAME__ , __LINE__)
        end select
    end function cast_str_types

    !> \brief  assesses whether a string represents a filename
    subroutine str2format_real( str, format, rvar, ivar )
        character(len=*),              intent(in)               :: str
        character(len=:),              allocatable, intent(out) :: format
        real,                          intent(out)              :: rvar
        integer,                       intent(out)              :: ivar
        real(dp) :: rvar_dp
        call str2format_dp( str, format, rvar_dp, ivar )
        rvar = real(rvar_dp)
    end subroutine str2format_real

    !> \brief  assesses whether a string represents a filename
    subroutine str2format_dp( str, format, rvar, ivar )
        character(len=*),              intent(in)               :: str
        character(len=:),              allocatable, intent(out) :: format
        real(kind=dp),                 intent(out)              :: rvar
        integer,                       intent(out)              :: ivar
        integer :: iostat, i
        logical :: str_is_file
        i = index(str, '.')
        ! check if first symbol after . is a character
        str_is_file = .false.
        if( i /= 0 .and. i < len_trim(str)  )then
            if( char_is_a_letter(str(i+1:i+1)) )str_is_file = .true.
        endif
        ! file name
        if( str_is_file )then
            allocate( format, source='file' )
            return
        endif
        ! check if string contains / -> directory
        i = index(str, PATH_SEPARATOR)
        if( i /= 0 )then
            allocate(format, source='dir')
            return
        endif
        i = index(str,',')
        if( i /= 0 )then
            allocate(format,source='char')
            return
        endif
        ! real
        read(str,*,iostat=iostat) rvar
        if( iostat == 0 )then
            allocate( format, source='real' )
            return
        endif
        ! integer
        read(str,*, iostat=iostat) ivar
        if( iostat == 0 )then
            allocate( format, source='int' )
            return
        endif
        ! char is last resort
        allocate( format, source='char' )
    end subroutine str2format_dp

    pure logical function char_is_a_letter( c )
        character(len=1), intent(in) :: c
        char_is_a_letter = (scan(LOWER_CASE_LETTERS,c)>0) .or. (scan(UPPER_CASE_LETTERS,c)>0)
    end function char_is_a_letter

    pure logical function char_is_a_number( c )
        character(len=1), intent(in) :: c
        char_is_a_number = scan(INTEGERS,c) > 0
    end function char_is_a_number

    !> \brief  parses the string 'str' into arguments args(1), ..., args(nargs) based on
    !!         the delimiters contained in the string 'delim'. The integer output variable
    !!         nargs contains the number of arguments found.
    subroutine parsestr( str, delim, args, nargs )
        character(len=*), intent(inout) :: str
        character(len=*), intent(in)    :: delim
        character(len=*)                :: args(:)
        integer,          intent(out)   :: nargs
        character(len=len_trim(str))    :: strsav
        integer                         :: na, i, lenstr
        strsav=str
        call compact(str)
        na=size(args)
        do i=1,na
            args(i)=''
        end do
        nargs=0
        lenstr=len_trim(str)
        if(lenstr==0) return
        do
            if(len_trim(str) == 0) exit
            nargs=nargs+1
            call split(str, delim, args(nargs))
        end do
        str=strsav
    end subroutine parsestr

    !> \brief  converts multiple spaces and tabs to single spaces;
    !!         deletes control characters; removes initial spaces.
    subroutine compact( str )
        character(len=*), intent(inout) :: str
        character(len=1)             :: ch
        character(len=len_trim(str)) :: outstr
        integer                      :: lenstr, isp, k, i, ich
        str=adjustl(str)
        lenstr=len_trim(str)
        outstr=''
        isp=0
        k=0
        do i=1,lenstr
            ch=str(i:i)
            ich=iachar(ch)
            select case(ich)
                case(9,32) ! space or tab character
                    if(isp==0) then
                        k=k+1
                        outstr(k:k)=''
                    end if
                    isp=1
                case(33:) ! not a space, quote, or control character
                    k=k+1
                    outstr(k:k)=ch
                    isp=0
            end select
        end do
        str=adjustl(outstr)
    end subroutine compact

    !> \brief  finds the first instance of a character 'delim' in the
    !!         the string 'str'. The characters before the found delimiter are
    !!         output in 'before'. The characters after the found delimiter are
    !!         output in 'str'.
    subroutine split_str( str, delim, before )
        character(len=*), intent(inout) :: str
        character(len=1), intent(in)    :: delim
        character(len=*), intent(out)   :: before
        integer :: index
        str    = trim(str)
        index  = scan(str, delim)
        before = adjustl(trim(str(1:index-1)))
        str    = adjustl(str(index+1:))
    end subroutine split_str

    !> \brief  finds the first instance of a character 'delim' in the
    !!         the string 'str'. The characters before the found delimiter are
    !!         output in 'before'. The characters after the found delimiter are
    !!         output in 'str'.
    subroutine split_char( str, delim, before )
        character(len=*), intent(inout) :: str
        character(len=*), intent(in)    :: delim
        character(len=*), intent(out)   :: before
        character :: ch,cha
        integer   :: lenstr, k, iposa, i, ipos
        str=adjustl(str)
        call compact(str)
        lenstr=len_trim(str)
        if(lenstr == 0) return ! string str is empty
        k=0
        before=''
        do i=1,lenstr
            ch=str(i:i)
            ipos=index(delim,ch)
            if(ipos == 0)then ! character is not a delimiter
                k=k+1
                before(k:k)=ch
                cycle
            end if
            if(ch /= ' ')then ! character is a delimiter that is not a space
                str=str(i+1:)
                exit
            end if
            cha=str(i+1:i+1)  ! character is a space delimiter
            iposa=index(delim,cha)
            if(iposa > 0)then ! next character is a delimiter
                str=str(i+2:)
                exit
            else
                str=str(i+1:)
                exit
            end if
        end do
        if(i >= lenstr) str=''
        str=adjustl(str)      ! remove initial spaces
        return
    end subroutine split_char

    subroutine split_string( str_, delim, before_ )
        class(string),    intent(inout) :: str_
        character(len=*), intent(in)    :: delim
        class(string),    intent(out)   :: before_
        character             :: ch,cha
        integer               :: lenstr, k, iposa, i, ipos
        character(len=STDLEN) :: str, before
        str = str_%to_char()
        str=adjustl(str)
        call compact(str)
        lenstr=len_trim(str)
        if(lenstr == 0) return ! string str is empty
        k=0
        before=''
        do i=1,lenstr
            ch=str(i:i)
            ipos=index(delim,ch)
            if(ipos == 0)then ! character is not a delimiter
                k=k+1
                before(k:k)=ch
                cycle
            end if
            if(ch /= ' ')then ! character is a delimiter that is not a space
                str=str(i+1:)
                exit
            end if
            cha=str(i+1:i+1)  ! character is a space delimiter
            iposa=index(delim,cha)
            if(iposa > 0)then ! next character is a delimiter
                str=str(i+2:)
                exit
            else
                str=str(i+1:)
                exit
            end if
        end do
        if(i >= lenstr) str=''
        str     = adjustl(str)      ! remove initial spaces
        str_    = trim(adjustl(str))
        before_ = trim(adjustl(before))
        return
    end subroutine split_string

    !> the integers of a comma-separated list; blanks around an entry and empty entries (a
    !! trailing or doubled comma) are ignored
    function list_of_ints2arr( listofints ) result( iarr )
        character(len=*), intent(in) :: listofints
        integer, allocatable :: iarr(:)
        integer              :: i, first
        allocate(iarr(0))
        first = 1
        do i = 1, len(listofints)
            if( listofints(i:i) == ',' )then
                call add_entry(first, i - 1)
                first = i + 1
            endif
        end do
        call add_entry(first, len(listofints))

      contains

        subroutine add_entry( ifirst, ilast )
            integer, intent(in) :: ifirst, ilast
            if( ilast < ifirst ) return
            if( len_trim(listofints(ifirst:ilast)) == 0 ) return
            iarr = [iarr, str2int(listofints(ifirst:ilast))]
        end subroutine add_entry

    end function list_of_ints2arr

    !> the entries of a comma-separated list, left-adjusted; blanks around an entry and empty
    !! entries (a trailing or doubled comma) are ignored, as in list_of_ints2arr
    function list_of_strs2arr( listofstrs ) result( sarr )
        character(len=*), intent(in) :: listofstrs
        character(len=len(listofstrs)), allocatable :: sarr(:)
        integer                                     :: i, first
        allocate(sarr(0))
        first = 1
        do i = 1, len(listofstrs)
            if( listofstrs(i:i) == ',' )then
                call add_entry(first, i - 1)
                first = i + 1
            endif
        end do
        call add_entry(first, len(listofstrs))

      contains

        subroutine add_entry( ifirst, ilast )
            integer, intent(in) :: ifirst, ilast
            if( ilast < ifirst ) return
            if( len_trim(listofstrs(ifirst:ilast)) == 0 ) return
            sarr = [character(len=len(listofstrs)) :: sarr, adjustl(listofstrs(ifirst:ilast))]
        end subroutine add_entry

    end function list_of_strs2arr

    !> \brief  removes punctuation (except comma) characters in string str
    subroutine removepunct( str )
        character(len=*), intent(inout) :: str
        character(len=1)             :: ch
        character(len=len_trim(str)) :: outstr
        integer                      :: lenstr, k, i, ich
        str = adjustl(str)
        lenstr = len_trim(str)
        outstr = ''
        k = 0
        do i=1,lenstr
            ch = str(i:i)
            ich = iachar(ch)
            select case(ich)
                case(32:43)   ! exclamation double-quote hash dollar percent ampersand quote ( ) * +  characters
                    cycle
                case(45:47)   ! . - fwd-slash characters
                    cycle
                case(58:64)   ! : ; < = > question-mark at characters
                    cycle
                case(91:94)   !  _ ^ [ ] characters
                    cycle
                case(123:126) ! { | }
                    cycle
                case default
                    k = k + 1
                    outstr(k:k) = ch
            end select
        end do
        str = adjustl(outstr)
    end subroutine removepunct

    !> \brief  removes spaces, tabs, and control characters in string str
    pure subroutine removesp( str )
        character(len=*), intent(inout) :: str
        character(len=1)             :: ch
        character(len=len_trim(str)) :: outstr
        integer                      :: lenstr, k, i, ich
        str = adjustl(str)
        lenstr = len_trim(str)
        outstr = ''
        k = 0
        do i=1,lenstr
            ch = str(i:i)
            ich = iachar(ch)
            select case(ich)
                case(0:32)  ! space, tab, or control character
                    cycle
                case(33:)
                    k = k + 1
                    outstr(k:k) = ch
            end select
        end do
        str=adjustl(outstr)
    end subroutine removesp

    function str2real_char( str ) result( rval )
        character(len=*), intent(in) :: str
        type(string) :: str_cast
        real         :: rval
        str_cast = trim(adjustl(str))
        rval = str_cast%to_real()
        call str_cast%kill
    end function str2real_char

    function str2real_str( str ) result( rval )
        class(string), intent(in) :: str
        real :: rval
        rval = str%to_real()
    end function str2real_str

    !> \brief  converts a real number to a string
    function realsp2str( rval ) result( str )
        real, intent(in)  :: rval
        character(len=32) :: str
        type(string)      :: str_cast
        str_cast = string(rval)
        str = str_cast%to_char()
        call str_cast%kill
    end function realsp2str

    !> \brief  converts a real number to a string
    function realdp2str( rval ) result( str )
        real(kind=dp), intent(in) :: rval
        character(len=32)         :: str
        type(string)              :: str_cast
        str_cast = string(rval)
        str = str_cast%to_char()
        call str_cast%kill
    end function realdp2str

    !> a real with ndec decimals and its leading zero (0.04, not the .04 of the F0.d edit), no padding
    pure function fmt_dec( rval, ndec ) result( str )
        real,    intent(in) :: rval
        integer, intent(in) :: ndec
        character(len=:), allocatable :: str
        character(len=48)             :: buf
        character(len=16)             :: fmt
        if( ndec <= 0 )then
            ! the F edit keeps the decimal point at zero decimals (7.)
            write(buf,'(I0)') nint(rval)
        else
            write(fmt,'(A,I0,A)') '(F48.', ndec, ')'
            write(buf,fmt) rval
        endif
        str = trim(adjustl(buf))
    end function fmt_dec

    !> a real in scientific notation with ndec decimals (1.234E-02), no padding
    pure function fmt_sci( rval, ndec ) result( str )
        real,    intent(in) :: rval
        integer, intent(in) :: ndec
        character(len=:), allocatable :: str
        character(len=48)             :: buf
        character(len=16)             :: fmt
        write(fmt,'(A,I0,A,I0,A)') '(ES', ndec + 8, '.', max(0, ndec), ')'
        write(buf,fmt) rval
        str = trim(adjustl(buf))
    end function fmt_sci

    !> one line of an iteration's readout: '>>> ', the label padded to LOG_LABEL_LEN, then the text
    pure function log_item( label, text ) result( line )
        character(len=*), intent(in) :: label, text
        character(len=:), allocatable :: line
        line = '>>> '//label//repeat(' ', max(1, LOG_LABEL_LEN - len(label)))//text
    end function log_item

    !>  \brief  turn integer variable into character variable
    function int2str( intg ) result( str )
        integer, intent(in) :: intg
        character(len=:), allocatable :: str
        type(string)                  :: str_cast
        str_cast = string(intg)
        str = str_cast%to_char()
        call str_cast%kill
    end function int2str

    !> an integer with thousands separators (12,345)
    function int2str_sep( intg ) result( str )
        integer(kind=8), intent(in) :: intg
        character(len=:), allocatable :: str
        character(len=24) :: buf
        integer :: i, cnt
        write(buf,'(I0)') abs(intg)
        str = ''
        cnt = 0
        do i = len_trim(buf),1,-1
            str = buf(i:i)//str
            cnt = cnt + 1
            if( mod(cnt, 3) == 0 .and. i > 1 ) str = ','//str
        end do
        if( intg < 0_8 ) str = '-'//str
    end function int2str_sep

    !> a byte count in GiB with one decimal (96.0 GiB); 'unknown' for a negative count, the queries' "not known"
    function bytes2str( nbytes ) result( str )
        integer(kind=8), intent(in) :: nbytes
        character(len=:), allocatable :: str
        character(len=32) :: buf
        if( nbytes < 0_8 )then
            str = 'unknown'
        else
            write(buf,'(F0.1)') real(nbytes, dp) / 1024._dp**3
            str = trim(buf)//' GiB'
        endif
    end function bytes2str

    !> a real with nsig significant digits as Python's '%.<nsig>g': fixed notation for decimal exponents
    !! -4 .. nsig-1, else e-notation, trailing zeros dropped (8.5, 0.00123, 2.5e+05)
    function real2str_sig( rval, nsig ) result( str )
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real(dp), intent(in) :: rval
        integer,  intent(in) :: nsig
        character(len=:), allocatable :: str, digits, sgn
        character(len=24) :: buf
        integer(kind=8) :: r
        integer :: e, p
        if( .not. ieee_is_finite(rval) )then
            str = 'nan'
            return
        endif
        if( rval == 0._dp )then
            str = '0'
            return
        endif
        sgn = ''
        if( rval < 0._dp ) sgn = '-'
        p = max(nsig, 1)
        call round_sig(abs(rval), p, r, e)
        write(buf,'(I0)') r
        digits = trim(buf)
        if( e >= -4 .and. e < p )then
            if( e >= p - 1 )then
                str = digits//repeat('0', e - p + 1)
            else if( e >= 0 )then
                str = digits(1:e+1)//'.'//digits(e+2:)
            else
                str = '0.'//repeat('0', -e - 1)//digits
            endif
            str = sgn//strip_trailing_zeros(str)
        else
            str = sgn//strip_trailing_zeros(digits(1:1)//'.'//digits(2:))//exp_text(e)
        endif
    end function real2str_sig

    !> a real in e-notation with ndec decimals, as Python's '%.<ndec>e' (1.23e+05)
    function real2str_exp( rval, ndec ) result( str )
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real(dp), intent(in) :: rval
        integer,  intent(in) :: ndec
        character(len=:), allocatable :: str, digits
        character(len=24) :: buf
        integer(kind=8) :: r
        integer :: e
        if( .not. ieee_is_finite(rval) )then
            str = 'nan'
            return
        endif
        if( rval == 0._dp )then
            digits = repeat('0', max(ndec, 0) + 1)
            e      = 0
        else
            call round_sig(abs(rval), max(ndec, 0) + 1, r, e)
            write(buf,'(I0)') r
            digits = trim(buf)
        endif
        str = digits(1:1)
        if( ndec > 0 ) str = str//'.'//digits(2:)
        if( rval < 0._dp ) str = '-'//str
        str = str//exp_text(e)
    end function real2str_exp

    ! a > 0 rounded to p significant digits: r has p digits and a ~ r * 10**(e - p + 1)
    subroutine round_sig( a, p, r, e )
        real(dp),        intent(in)  :: a
        integer,         intent(in)  :: p
        integer(kind=8), intent(out) :: r
        integer,         intent(out) :: e
        e = floor(log10(a))
        r = nint(a / 10._dp**(e - p + 1), kind=8)
        if( r >= 10_8**p )then
            r = r / 10_8
            e = e + 1
        else if( r < 10_8**(p - 1) )then
            e = e - 1
            r = nint(a / 10._dp**(e - p + 1), kind=8)
        endif
    end subroutine round_sig

    ! a decimal exponent as Python prints it: e+05, e-12, e+123
    function exp_text( e ) result( str )
        integer, intent(in) :: e
        character(len=:), allocatable :: str
        character(len=12) :: buf
        if( abs(e) < 100 )then
            write(buf,'(I2.2)') abs(e)
        else
            write(buf,'(I0)') abs(e)
        endif
        str = 'e+'
        if( e < 0 ) str = 'e-'
        str = str//trim(buf)
    end function exp_text

    ! trailing zeros of a fraction and a bare decimal point removed
    function strip_trailing_zeros( str_in ) result( str )
        character(len=*), intent(in) :: str_in
        character(len=:), allocatable :: str
        integer :: n
        str = str_in
        if( index(str, '.') == 0 ) return
        n = len(str)
        do while( n > 1 )
            if( str(n:n) /= '0' ) exit
            n = n - 1
        end do
        if( str(n:n) == '.' ) n = n - 1
        str = str(1:n)
    end function strip_trailing_zeros

    !>  \brief  turn integer variable into zero padded character variable
    function int2str_pad( intg, numlen ) result( str )
        integer, intent(in)           :: intg, numlen
        character(len=:), allocatable :: str, str_tmp, str_tmp2
        integer                       :: slen
        if( numlen == 0 )then
            str = int2str(intg)
            return
        endif
        str_tmp = int2str(intg)
        slen    = len(str_tmp)
        if( slen >= numlen )then
            allocate(str, source=str_tmp)
        else
            do while( len(str_tmp) < numlen )
                allocate(str_tmp2, source='0'//str_tmp)
                if( allocated(str) ) deallocate(str)
                allocate(str, source=str_tmp2)
                deallocate(str_tmp)
                allocate(str_tmp, source=str_tmp2)
                deallocate(str_tmp2)
            end do
        endif
        deallocate(str_tmp)
    end function int2str_pad

    integer function str2int_char( str )
        character(len=*), intent(in) :: str
        type(string) :: str_cast
        str_cast  = trim(adjustl(str))
        str2int_char = str_cast%to_int()
        call str_cast%kill
    end function str2int_char

    integer function str2int_str( str )
        class(string), intent(in) :: str
        str2int_str = str%to_int()
    end function str2int_str

    integer function str2int_str_stat( str, io_stat )
        class(string), intent(in)  :: str
        integer,       intent(out) :: io_stat
        str2int_str_stat = str%to_int(io_stat)
    end function str2int_str_stat

    integer function str2int_char_stat( str, io_stat )
        character(len=*), intent(in)  :: str
        integer,          intent(out) :: io_stat
        type(string) :: str_cast
        str_cast  = trim(adjustl(str))
        str2int_char_stat = str_cast%to_int(io_stat)
        call str_cast%kill
    end function str2int_char_stat

    !>  \brief  pad string with spaces
    function str_pad( str_in, len_padded ) result( str_out )
        character(len=*), intent(in)  :: str_in
        integer,          intent(in)  :: len_padded
        character(len=:), allocatable :: str_out
        integer                       :: slen
        slen = len(str_in)
        if( slen >= len_padded )then
            str_out = str_in
        else
            str_out = str_in // spaces(len_padded - slen)
        endif
    end function str_pad

    !>  \brief  maps out the number characters in a string
    !!          .true. means is number, .false. means is not
    function map_str_nrs( str ) result( map )
        character(len=*), intent(in) :: str
        logical, allocatable :: map(:)
        integer              :: lstr, i, j, ind
        lstr = len(str)
        allocate(map(lstr))
        map = .false.
        do j=1,lstr
            do i=0,9
                ind = index(str(j:j), int2str(i))
                if( ind == 0 )then
                    cycle
                else
                    map(j) = .true.
                    exit
                endif
            end do
         end do
    end function map_str_nrs

    !>  \brief  check for presence of substring
    logical function str_has_substr( str, substr )
        character(len=*), intent(in) :: str, substr
        str_has_substr = .not. (index(str, substr) == 0)
    end function str_has_substr

    !>  \brief  Convert string to lower case
    pure function lowercase( str )
        character(len=*), intent(in) :: str
        character(len=(len(str)))    :: lowercase
        integer                      :: i, n
        lowercase = str
        do i = 1, len(str)
            n = index(UPPER_CASE_LETTERS,lowercase(i:i))
            if( n /= 0 ) lowercase(i:i) = LOWER_CASE_LETTERS(n:n)
        end do
    end function lowercase

    !>  \brief  Convert string to upper case
    pure function uppercase( str )
        character(len=*), intent(in)  ::  str
        character(len=len(str))       :: uppercase
        integer                       :: i, n
        uppercase = str
        do i=1,len(str)
            n = index(LOWER_CASE_LETTERS,uppercase(i:i))
            if( n /= 0 ) uppercase(i:i) = UPPER_CASE_LETTERS(n:n)
        enddo
    end function uppercase

    pure function fortran_symbol_from_string( str, fallback, prefix_if_invalid_start, max_symbol_len ) result( symbol )
        character(len=*), intent(in)           :: str
        character(len=*), intent(in), optional :: fallback, prefix_if_invalid_start
        integer,          intent(in), optional :: max_symbol_len
        character(len=64)         :: symbol
        character(len=LONGSTRLEN) :: lower_name, fallback_name, invalid_start_prefix
        character(len=1)          :: ch
        integer                   :: i, n, symbol_max
        lower_name           = lowercase(adjustl(trim(str)))
        fallback_name        = 'symbol'
        invalid_start_prefix = 'symbol_'
        symbol_max           = len(symbol)
        if( present(fallback) ) fallback_name = trim(fallback)
        if( present(prefix_if_invalid_start) ) invalid_start_prefix = trim(prefix_if_invalid_start)
        if( present(max_symbol_len) ) symbol_max = min(symbol_max, max(1, max_symbol_len))
        symbol = ''
        n = 0
        do i = 1, len_trim(lower_name)
            ch = lower_name(i:i)
            if( is_fortran_symbol_char(ch) )then
                call append_limited_char(symbol, n, ch, symbol_max)
            else if( n > 0 .and. symbol(n:n) /= '_' )then
                call append_limited_char(symbol, n, '_', symbol_max)
            endif
        end do
        do while( n > 1 .and. symbol(n:n) == '_' )
            symbol(n:n) = ' '
            n = n - 1
        end do
        if( n == 0 )then
            symbol = fallback_name(1:len(symbol))
        else if( .not. is_fortran_symbol_start(symbol(1:1)) )then
            symbol = trim(invalid_start_prefix)//trim(symbol)
        endif
    end function fortran_symbol_from_string

    pure subroutine append_limited_char( str, n, ch, max_len )
        character(len=*), intent(inout) :: str
        integer,          intent(inout) :: n
        character(len=1), intent(in)    :: ch
        integer,          intent(in)    :: max_len
        if( n >= min(len(str), max_len) ) return
        n = n + 1
        str(n:n) = ch
    end subroutine append_limited_char

    pure logical function is_fortran_symbol_start( ch )
        character(len=1), intent(in) :: ch
        is_fortran_symbol_start = char_is_a_letter(ch)
    end function is_fortran_symbol_start

    pure logical function is_fortran_symbol_char( ch )
        character(len=1), intent(in) :: ch
        is_fortran_symbol_char = char_is_a_letter(ch) .or. char_is_a_number(ch) .or. ch == '_'
    end function is_fortran_symbol_char

    !> str as one POSIX shell word: single-quoted, each embedded single quote closed, escaped and reopened
    pure function posix_quote( str ) result( quoted )
        character(len=*), intent(in)  :: str
        character(len=:), allocatable :: quoted
        integer                       :: i
        quoted = "'"
        do i = 1, len_trim(str)
            if( str(i:i) == "'" )then
                quoted = quoted//"'"//achar(92)//"''"
            else
                quoted = quoted//str(i:i)
            endif
        end do
        quoted = quoted//"'"
    end function posix_quote

    pure function fortran_quote( str ) result( quoted )
        character(len=*), intent(in) :: str
        character(len=XLONGSTRLEN) :: quoted
        integer                    :: i, n
        quoted = ''
        n = 1
        quoted(n:n) = ''''
        do i = 1, len_trim(str)
            if( n + 2 > len(quoted) ) exit
            if( str(i:i) == '''' )then
                quoted(n+1:n+2) = ''''''
                n = n + 2
            else
                quoted(n+1:n+1) = str(i:i)
                n = n + 1
            endif
        end do
        if( n < len(quoted) )then
            quoted(n+1:n+1) = ''''
        else
            quoted(n:n) = ''''
        endif
    end function fortran_quote

    pure function fortran_logical( val ) result( literal )
        logical, intent(in) :: val
        character(len=8) :: literal
        if( val )then
            literal = '.true.'
        else
            literal = '.false.'
        endif
    end function fortran_logical

    !>  \brief works out whether a character string is a comment line
    logical function str_is_comment( line )
        character(len=*), intent(in)  ::  line
        integer ::  pos1,linelen
        str_is_comment = .false.
        if(str_is_blank(line)) return
        pos1 = first_non_blank(line)
        ! if we didn't find a non-blank character, then the line must be blank!
        if( pos1 .eq. 0 ) return
        linelen=len_trim(line)
        if( scan(line(pos1:),'#!;', back=.false.) .eq. 1 )then
            ! the first non-blank character is a comment character.
            str_is_comment = .true.
        endif
    end function str_is_comment

    !>  \brief works out whether a character string is blank
    pure logical function str_is_blank( line )
        character(len=*),   intent(in)  ::  line
        if( len_trim(line) == 0 )then
             str_is_blank = .true.
         else
             str_is_blank = .false.
         end if
    end function str_is_blank

    !>  \brief works out whether a character string represents a true logical value
    pure logical function str_is_true( str )
        character(len=*), intent(in) :: str
        character(len=len(str))      :: tmp
        tmp = lowercase(adjustl(trim(str)))
        str_is_true = tmp == 't' .or. tmp == 'true' .or. tmp == 'yes' .or. tmp == '1' .or. tmp == '.true.'
    end function str_is_true

    pure function csv_field( line, ifield ) result( field )
        character(len=*), intent(in) :: line
        integer,          intent(in) :: ifield
        character(len=LONGSTRLEN) :: field
        integer                   :: i, start, finish, nfield, llen
        field = ''
        if( ifield < 1 ) return
        start  = 1
        nfield = 1
        llen   = len_trim(line)
        do i = 1, llen + 1
            if( i == llen + 1 .or. line(i:i) == ',' )then
                finish = i - 1
                if( nfield == ifield )then
                    if( finish >= start ) field = adjustl(trim(line(start:finish)))
                    return
                endif
                nfield = nfield + 1
                start  = i + 1
            endif
        end do
    end function csv_field

    !>  \brief  Find the first non-blank character in a string and return its position.
    pure integer function first_non_blank( str, back )
        character(len=*), intent(in)           :: str  !< input string
        logical,          optional, intent(in) :: back !<  if .true., we'll look for the last non-blank character in the string
        logical ::  bback
        ! reverse?
        bback = .false.
        if (present(back)) bback = back
        first_non_blank = verify(str,BLANKS_AND_NEW_LINES,back=bback)
    end function first_non_blank

    !>  \brief  find the first blank character in a string and return its position.
    pure integer function first_blank( str, back )
        character(len=*), intent(in)           :: str  !< input string
        logical,          optional, intent(in) :: back !<  if .true., we'll look for the last blank character in the string
        logical ::  bback
        ! reverse?
        if (present(back)) then
            bback = back
        else
            bback = .false.
        endif
        first_blank = scan(str,BLANKS_AND_NEW_LINES,back=bback)
    end function first_blank

    !>  \brief  test whether two strings are equal, ignoring blank characters
    logical function strings_are_equal( instr1, instr2, case_sensitive )
        character(len=*), intent(in)           :: instr1         !< input string
        character(len=*), intent(in)           :: instr2         !< input string
        logical,          optional, intent(in) :: case_sensitive !< is the comparison case-sensitive
        integer                       :: first_non_blank_1, first_non_blank_2
        integer                       :: last_non_blank_1, last_non_blank_2
        logical                       :: ccase_sensitive
        character(len=:), allocatable :: local_str1, local_str2
        ! Will we be case sensitive?
        ccase_sensitive = .true.
        if( present(case_sensitive) ) ccase_sensitive = case_sensitive
        ! Copy to local string, with or without capitalization
        if( ccase_sensitive )then
            local_str1 = trim(adjustl(instr1))
            local_str2 = trim(adjustl(instr2))
        else
            local_str1 = upperCase(instr1)
            local_str2 = upperCase(instr2)
        endif
        ! Find positions of first and last non-blank characters
        first_non_blank_1 = verify(local_str1,blank_characters)
        last_non_blank_1  = verify(local_str1,blank_characters,back=.true.)
        first_non_blank_2 = verify(local_str2,blank_characters)
        last_non_blank_2  = verify(local_str2,blank_characters,back=.true.)
        if( first_non_blank_1 .eq. 0 .and. first_non_blank_2 .eq. 0 )then
            ! both strings are blank
            strings_are_equal = .true.
        else if( first_non_blank_1 .eq. 0 .or. first_non_blank_2 .eq. 0 )then
            ! one string is blank, the other isn't
            strings_are_equal = .false.
        else if( index(local_str1(first_non_blank_1:last_non_blank_1), &
                       local_str2(first_non_blank_1:last_non_blank_2)) .eq. 1  &
                 .and. last_non_blank_1-first_non_blank_1 .eq. last_non_blank_2-first_non_blank_2 )then
            ! neither string is blank, and the strings match
            strings_are_equal = .true.
        else
            ! all other cases
            strings_are_equal = .false.
        endif
    end function strings_are_equal

    !>  \brief  count the number of records in a line
    function cnt_recs_per_line( line, separators ) result( nrecs )
        character(len=*)            :: line        !<  line to be split
        character(len=*), optional  :: separators  !<  characters which separate words, if not present, default is blank characters (space, tabs...)
        character(len=XLONGSTRLEN)  :: buffer
        integer                     :: nrecs, pos1, pos2
        if (str_is_blank(line) .or. str_is_comment(line)) then
            nrecs = 0
        else
            buffer = trim(line)
            nrecs = 0; pos2 = 0; pos1 = 0
            do
                if (present(separators)) then
                    ! find the first non-separator character
                    pos1 = verify(buffer,separators,back=.false.)
                    if( pos1 .ne. 0 )then
                        ! find the last non-separator character after that
                        pos2 = pos1+scan(buffer(pos1:),separators,back=.false.)-2
                    endif
                else
                    ! find the first non-blank character
                    pos1 = first_non_blank(buffer)
                    if (pos1 .ne. 0) then
                        ! find the last non-blank character after that
                        pos2 = pos1+first_blank(buffer(pos1:))-2
                    endif
                endif
                if( pos1 .ne. 0 .and. pos2 .ne. 0 )then ! if we found a word
                    nrecs = nrecs + 1
                endif
                if( pos2+1 .ge. len_trim(buffer) )then ! if we reached end of the line
                    exit
                else
                    buffer = buffer(pos2+1:)
                endif
            enddo
        endif
    end function cnt_recs_per_line

    pure function findloc_str_str( str_arr, str ) result( pos )
        class(string), intent(in) :: str_arr(:)
        class(string), intent(in) :: str
        integer :: i, pos
        pos = 0
        do i = 1, size(str_arr)
            if( str_arr(i) .eq. str )then
                pos = i
                return
            endif
        end do
    end function findloc_str_str 

    pure function findloc_str_char( str_arr, str ) result( pos )
        class(string),    intent(in) :: str_arr(:)
        character(len=*), intent(in) :: str
        integer :: i, pos
        pos = 0
        do i = 1, size(str_arr)
            if( str_arr(i) .eq. trim(adjustl(str)) )then
                pos = i
                return
            endif
        end do
    end function findloc_str_char

    !> Stable lexicographic sort:
    !>  - case-insensitive
    !>  - ignores leading/trailing spaces
    !>  - stable (preserves original order for equal keys)
    subroutine lex_sort_char( strArr, inds )
        implicit none
        character(len=*),               intent(inout)                      :: strArr(:)
        integer,                        optional, allocatable, intent(out) :: inds(:)
        integer, allocatable :: idx(:), tmp(:)
        integer              :: n, i
        n = size(strArr)
        if (n <= 1) then
            if (present(inds)) then
                if (allocated(inds)) deallocate(inds)
                allocate(inds(n))
                do i=1,n
                    inds(i) = i
                end do
            end if
            return
        end if
        allocate(idx(n), tmp(n))
        do i=1,n
            idx(i) = i
        end do
        call mergesort_idx(1, n)
        strArr = strArr(idx)
        if (present(inds)) then
            if (allocated(inds)) deallocate(inds)
            allocate(inds(n), source=idx)
        end if
        deallocate(idx, tmp)

    contains

        recursive subroutine mergesort_idx( l, r )
            integer, intent(in) :: l, r
            integer :: m
            if (l >= r) return
            m = (l + r) / 2
            call mergesort_idx(l, m)
            call mergesort_idx(m+1, r)
            call merge_idx(l, m, r)
        end subroutine mergesort_idx

        subroutine merge_idx( l, m, r )
            integer, intent(in) :: l, m, r
            integer :: i, j, k
            i = l
            j = m + 1
            k = l
            do while (i <= m .and. j <= r)
                ! STABLE: if equal, take from left (i)
                if (key_less(idx(j), idx(i))) then
                    tmp(k) = idx(j)
                    j = j + 1
                else
                    tmp(k) = idx(i)
                    i = i + 1
                end if
                k = k + 1
            end do
            do while (i <= m)
                tmp(k) = idx(i)
                i = i + 1
                k = k + 1
            end do
            do while (j <= r)
                tmp(k) = idx(j)
                j = j + 1
                k = k + 1
            end do
            idx(l:r) = tmp(l:r)
        end subroutine merge_idx

        logical function key_less( i1, i2 )
            integer, intent(in) :: i1, i2
            character(len=:), allocatable :: a, b
            a = norm_key(strArr(i1))
            b = norm_key(strArr(i2))
            key_less = (a < b)
        end function key_less

        pure function norm_key( s ) result( out )
            character(len=*), intent(in)  :: s
            character(len=:), allocatable :: out
            character(len=:), allocatable :: t
            integer                       :: k, c
            ! trim leading/trailing spaces
            t = trim(adjustl(s))
            allocate(character(len(t)) :: out)
            ! uppercase ASCII a-z -> A-Z, leave everything else unchanged
            do k = 1, len(t)
                c = iachar(t(k:k))
                if (c >= iachar('a') .and. c <= iachar('z')) then
                    out(k:k) = achar(c - 32)
                else
                    out(k:k) = t(k:k)
                end if
            end do
        end function norm_key

    end subroutine lex_sort_char

    !> Stable lexicographic sort for SIMPLE string:
    !>  - case-insensitive (ASCII a-z only)
    !>  - ignores leading/trailing spaces
    !>  - stable
    subroutine lex_sort_str( strArr, inds )
        type(string),                  intent(inout)                      :: strArr(:)
        integer,                       optional, allocatable, intent(out) :: inds(:)
        integer, allocatable :: idx(:), tmp(:)
        integer              :: n, i
        n = size(strArr)
        if (n <= 1) then
            if (present(inds)) then
                if (allocated(inds)) deallocate(inds)
                allocate(inds(n))
                do i = 1, n
                    inds(i) = i
                end do
            end if
            return
        end if
        allocate(idx(n), tmp(n))
        do i = 1, n
            idx(i) = i
        end do
        call mergesort_idx(1, n)
        strArr = strArr(idx)
        if (present(inds)) then
            if (allocated(inds)) deallocate(inds)
            allocate(inds(n), source=idx)
        end if
        deallocate(idx, tmp)

    contains

        recursive subroutine mergesort_idx( l, r )
            integer, intent(in) :: l, r
            integer :: m
            if (l >= r) return
            m = (l + r) / 2
            call mergesort_idx(l, m)
            call mergesort_idx(m+1, r)
            call merge_idx(l, m, r)
        end subroutine mergesort_idx

        subroutine merge_idx( l, m, r )
            integer, intent(in) :: l, m, r
            integer :: i, j, k
            i = l
            j = m + 1
            k = l
            do while (i <= m .and. j <= r)
                ! STABLE: if equal, take from left (i)
                if (key_less(idx(j), idx(i))) then
                    tmp(k) = idx(j)
                    j = j + 1
                else
                    tmp(k) = idx(i)
                    i = i + 1
                end if
                k = k + 1
            end do
            do while (i <= m)
                tmp(k) = idx(i)
                i = i + 1
                k = k + 1
            end do
            do while (j <= r)
                tmp(k) = idx(j)
                j = j + 1
                k = k + 1
            end do
            idx(l:r) = tmp(l:r)
        end subroutine merge_idx

        logical function key_less( i1, i2) result( tf ) 
            integer, intent(in) :: i1, i2
            tf = norm_less( strArr(i1), strArr(i2) )
        end function key_less

        ! Compare two SIMPLE strings using:
        ! - trim(adjustl())
        ! - case-insensitive ASCII
        logical function norm_less( a, b ) result( tf )
            type(string), intent(in) :: a, b
            character(len=:), allocatable :: sa, sb
            integer                       :: la, lb, k, ca, cb, ncmp
            sa = trim(adjustl(a%to_char()))
            sb = trim(adjustl(b%to_char()))
            la = len(sa)
            lb = len(sb)
            ncmp = min(la, lb)
            do k = 1, ncmp
                ca = iachar(sa(k:k))
                cb = iachar(sb(k:k))
                ! uppercase a-z
                if (ca >= iachar('a') .and. ca <= iachar('z')) ca = ca - 32
                if (cb >= iachar('a') .and. cb <= iachar('z')) cb = cb - 32
                if (ca < cb) then
                    tf = .true.
                    return
                else if (ca > cb) then
                    tf = .false.
                    return
                end if
            end do
            ! All equal up to min length -> shorter sorts first
            tf = (la < lb)
        end function norm_less

    end subroutine lex_sort_str

    !>  \brief  converst to C string
    pure function to_cstring( f_string )result( c_string )
        character(len=*),intent(in)  :: f_string
        character(len=1,kind=c_char) :: c_string(len_trim(f_string)+1)
        integer                      :: i, n
        n = len_trim(f_string)
        do i=1,n
            c_string(i) = f_string(i:i)
        enddo
        c_string(n+1) = C_NULL_CHAR
    end function to_cstring

end module simple_string_utils
