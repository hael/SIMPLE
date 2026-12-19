!@descr: 64-bit system clock ticks, elapsed seconds and Unix timestamps
! Author: Michael Eager
!
! The SIMPLE code is distributed with the hope that it will be
! useful, but WITHOUT ANY WARRANTY. Redistribution and modification is regulated
! by the GNU General Public License.
! -----------------------------------------------------------------------------!

module simple_timer
use, intrinsic :: iso_fortran_env, only: int64
use simple_defs,                   only: dp, logfhandle
implicit none
public :: simple_gettime, cast_time_char, timer_int_kind, tic, tickrate, clock_count, clock_seconds_since, toc, tdiff, &
    &tocprint, now, reset_timer
private

integer, parameter :: timer_int_kind = int64
integer(timer_int_kind) :: last_time_point = 0_int64

contains

    integer(timer_int_kind) function simple_gettime()
        simple_gettime = time8()
    end function simple_gettime

    function cast_time_char( arg )
        integer(timer_int_kind), intent(in) :: arg
        character(len=24) :: cast_time_char
        cast_time_char = ctime(arg)
    end function cast_time_char

    subroutine reset_timer
        last_time_point = 0_int64
    end subroutine reset_timer

    integer(timer_int_kind) function tic()
        tic = clock_count()
        last_time_point = tic
    end function tic

    ! The clock_count and clock_seconds_since pair keeps no shared timer state.
    integer(timer_int_kind) function clock_count()
        call system_clock(count=clock_count)
    end function clock_count

    real(dp) function clock_seconds_since( tstart )
        integer(timer_int_kind), intent(in) :: tstart
        clock_seconds_since = tdiff(clock_count(), tstart)
    end function clock_seconds_since

    integer(timer_int_kind) function tickrate()
        call system_clock(count_rate=tickrate)
    end function tickrate

    real(dp) function tdiff( tfinal, tstart )
        integer(timer_int_kind), intent(in) :: tfinal, tstart
        tdiff = real(tfinal - tstart, dp) / real(tickrate(), dp)
    end function tdiff

    real(dp) function toc( tstart )
        integer(timer_int_kind), intent(in), optional :: tstart
        integer(timer_int_kind) :: end_point
        if( present(tstart) ) last_time_point = tstart
        end_point = clock_count()
        toc = tdiff(end_point, last_time_point)
        last_time_point = end_point
    end function toc

    subroutine tocprint( tstart, comment )
        integer(timer_int_kind), intent(in), optional :: tstart
        character(len=*),        intent(in), optional :: comment
        real(dp) :: elapsed
        elapsed = toc(tstart)
        if( present(comment) )then
            write(*,'(A,A,1ES20.10)') trim(comment), " Elapsed time ", elapsed
        else
            write(*,'(A,1ES20.10)') " Simple timer Elapsed time ", elapsed
        endif
    end subroutine tocprint

    ! print current time and date
    subroutine now
        character(len=8)  :: date
        character(len=10) :: time
        write(logfhandle,*) "System_clock: ", tic()
        call date_and_time(date, time)
        write (*, '(A,A,A,A,A,A,A)') 'Date: ', date(7:8), '-', date(5:6), '-', date(1:4), '\n'
        write (*, '(A,A,A,A,A,A,A)') 'Time: ', time(1:2), ':', time(3:4), ':', time(5:10), '\n'
    end subroutine now

end module simple_timer
