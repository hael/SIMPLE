!@descr: Simple timer module: High resolution (nanoseconds) timer in Fortran
!------------------------------------------------------------------------------!
! SIMPLE              Elmlund Lab          https://github.com/hael/SIMPLE-Cryo !
!------------------------------------------------------------------------------!
! Simple timer module: High resolution (nanoseconds) timer in Fortran
!
!     use simple_timer
!     integer(8)  :: tn;
!     tn = tic()
!     ...
!     write(logfhandle,'(A,F20.10)') ">>> Elapsed time (sec) ", toc()
!
! Author: Michael Eager, 2017
! REVISIONS:
! Version 0.1:  64 bit INT implementation of system_clock
!  present in gfortran and pgfortran
!
! The SIMPLE code is distributed with the hope that it will be
! useful, but WITHOUT ANY WARRANTY. Redistribution and modification is regulated
! by the GNU General Public License.
! -----------------------------------------------------------------------------!

module simple_timer
#ifdef IFX
use IFPORT
#endif
use simple_defs, only: dp, sp, logfhandle
implicit none

#include "simple_local_flags.inc"

public :: simple_gettime, cast_time_char, timer_int_kind, tic, tickrate, clock_count, clock_seconds_since, toc, tdiff, &
    &tocprint, now, reset_timer
private

#ifndef TIMER_I4
integer, parameter :: timer_int_kind = dp
#else
integer, parameter :: timer_int_kind = sp
#endif
integer(timer_int_kind) :: clock_ticks_per_second = INT(0, timer_int_kind) ! Number of counts per second
integer(timer_int_kind) :: last_time_point        = INT(0, timer_int_kind) ! Current timesamp

contains

    integer function simple_gettime ()
        simple_gettime = time()
    end function simple_gettime

    function cast_time_char (arg)
        integer, intent(in) :: arg
        character(len=24) :: cast_time_char
        cast_time_char = ctime(arg)
    end function cast_time_char

    ! Force timestamps and clock rate to zero
    subroutine reset_timer
        last_time_point = INT(0, timer_int_kind)
    end subroutine reset_timer

    ! Get system_clock timestamp
    integer(timer_int_kind) function tic()
        call system_clock(count=tic)
        last_time_point = tic
    end function tic

    ! The clock now, leaving the module's timer state (last_time_point, the cached rate) untouched:
    !  safe from concurrent threads, unlike tic/toc
    integer(timer_int_kind) function clock_count()
        call system_clock(count=clock_count)
    end function clock_count

    ! Seconds since tstart (a clock_count), leaving the module's timer state untouched
    real(dp) function clock_seconds_since(tstart)
        integer(timer_int_kind), intent(in) :: tstart
        integer(timer_int_kind) :: tend, rate
        call system_clock(count=tend, count_rate=rate)
        clock_seconds_since = real(tend - tstart, dp)/real(rate, dp)
    end function clock_seconds_since

    ! Get the clock tick count per second
    integer(timer_int_kind) function tickrate()
        tickrate = INT(0, timer_int_kind)
        if (clock_ticks_per_second .eq. 0) call system_clock(count_rate=tickrate)
        clock_ticks_per_second = tickrate
    end function tickrate

    ! Calculate the time from two timestamps
    real(timer_int_kind) function tdiff(tfinal, tstart)
        integer(timer_int_kind), intent(in) :: tfinal
        integer(timer_int_kind), intent(in) :: tstart
        ! integer(timer_int_kind)                       ::  end_point
        ! if(present(tstart)) last_time_point = tstart
        ! if(.not. present(tfinal)) then
        !    call system_clock(count=end_point)
        !    tfinal = end_point
        ! end if
        if (clock_ticks_per_second .eq. INT(0, timer_int_kind)) call system_clock(count_rate=clock_ticks_per_second)
        ! Calulate the time difference
        tdiff = REAL(tfinal - tstart, timer_int_kind)/REAL(clock_ticks_per_second, timer_int_kind)
        !      last_time_point = tfinal
    end function tdiff

    ! Complete the timing regime using a reference timestamp or the one
    !  in last_time_point
    real(timer_int_kind) function toc(tstart)
        integer(timer_int_kind), intent(in), optional :: tstart
        integer(timer_int_kind) :: end_point
        if (present(tstart)) last_time_point = tstart
        call system_clock(count=end_point)
        toc = tdiff(end_point, last_time_point)
        last_time_point = end_point
    end function toc

    ! Complete the timing regime using a reference timestamp or the one
    !  in last_time_point
    subroutine tocprint(tstart, comment)
        character(len=*),        intent(inout), optional :: comment
        integer(timer_int_kind), intent(in), optional    :: tstart
        integer(timer_int_kind) :: end_point
        real(timer_int_kind)    :: elapsed
        if (.not. present(comment)) comment = " Simple timer "

        if (present(tstart)) last_time_point = tstart
        call system_clock(count=end_point)
        elapsed = tdiff(end_point, last_time_point)
        last_time_point = end_point
        write (*, '(A,A,1ES20.10)') trim(comment), " Elapsed time ", elapsed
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
