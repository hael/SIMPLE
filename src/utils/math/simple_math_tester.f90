!@descr: unit tests of simple_math: the single-precision array exponential exp_neg_array against the double exp
! Over a million arguments drawn uniformly on [0, 80) and the edges of the range reduction, the array exponential is
! held to a fixed bound of units in the last place of the double exp of the same argument (not calibrated), exactly 1
! at 0 and exactly 0 from 80 on.
module simple_math_tester
use simple_test_utils
use simple_defs, only: dp
use simple_math, only: exp_neg_array
implicit none
private
public :: run_all_math_tests

contains

    subroutine run_all_math_tests()
        write(*,'(A)') '**** running all math tests ****'
        call test_exp_neg_array()
    end subroutine run_all_math_tests

    !> exp_neg_array over NARGS arguments uniform on [0, 80) and the reduction's edges against the double exp of the
    !! same argument: within EXP_ULP_BOUND units in the last place, exactly 1 at 0, positive below 80, 0 from 80 on
    subroutine test_exp_neg_array()
        integer,  parameter :: NARGS = 1000000, NEDGE = 10
        real,     parameter :: EXP_ULP_BOUND = 2.
        real, allocatable :: x(:), y(:)
        real(dp)          :: ref, emax
        real              :: xcut(4), ycut(4)
        integer           :: i
        write(*,'(A)') 'test_exp_neg_array'
        call set_fixed_seed(20261129)
        allocate(x(NARGS), y(NARGS))
        call random_number(x)
        x = 80. * x
        ! 0, the smallest arguments, both sides of the reduction's half step and of a step, the top of the range
        x(1:NEDGE) = [0., tiny(1.), 1.e-30, 0.3465735, 0.3465736, 0.6931472, 1.0397208, 40., 79.9999, nearest(80., -1.)]
        call exp_neg_array(NARGS, x, y)
        emax = 0.d0
        do i = 1,NARGS
            ref  = exp(-real(x(i),dp))
            emax = max(emax, abs(real(y(i),dp) - ref) / real(spacing(real(ref)),dp))
        enddo
        write(*,'(A,I8,A,F6.3)') '  ', NARGS, ' arguments on [0, 80): largest error in units in the last place ', emax
        call assert_true(emax <= EXP_ULP_BOUND, 'the array exponential is the double exp within the bound')
        call assert_true(y(1) == 1., 'the array exponential of 0 is exactly 1')
        call assert_true(y(NEDGE) >= tiny(1.), 'below 80 the array exponential is a positive normal number')
        xcut = [80., 80.5, 1.e30, huge(1.)]
        call exp_neg_array(4, xcut, ycut)
        call assert_true(all(ycut == 0.), 'from 80 on the array exponential is exactly 0')
        deallocate(x, y)
    end subroutine test_exp_neg_array

end module simple_math_tester
