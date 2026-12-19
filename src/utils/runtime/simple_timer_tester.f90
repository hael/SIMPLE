!@descr: system clock rates, elapsed seconds and Unix timestamps
module simple_timer_tester
use, intrinsic :: iso_fortran_env, only: int64
use simple_defs,                   only: dp
use simple_timer,                  only: simple_gettime, cast_time_char, tickrate, tdiff, clock_count
use simple_test_utils,             only: assert_int, assert_true, assert_double, assert_char
implicit none
public :: run_all_timer_tests
private

contains

    subroutine run_all_timer_tests
        integer(int64), parameter :: START = 2_int64**40
        integer(int64)    :: rate
        character(len=24) :: stamp
        call assert_int(64, storage_size(clock_count()), 'clock ticks are 64-bit')
        call assert_int(64, storage_size(simple_gettime()), 'Unix seconds are 64-bit')
        call system_clock(count_rate=rate)
        call assert_true(rate > 0, 'system clock is available')
        if( rate <= 0 ) return
        call assert_true(tickrate() == rate, 'clock rate matches system_clock')
        call assert_true(tickrate() == rate, 'repeated reads keep the clock rate')
        call assert_double(5.0_dp, tdiff(START + 5*rate, START), 'elapsed seconds above the 32-bit range')
        ! Midyear so the year is the same in every time zone.
        stamp = cast_time_char(2224713600_int64)
        call assert_char('2040', stamp(21:24), 'format a timestamp beyond 2038')
    end subroutine run_all_timer_tests

end module simple_timer_tester
