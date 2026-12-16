!@descr: unit tests of OpenMP loop starts: on a team, every iteration of a loop runs exactly once
module simple_omp_loop_start_tester
use simple_test_utils, only: assert_int, assert_true
implicit none
private
public :: run_all_omp_loop_start_tests

integer, parameter :: NTHR = 4, NLOOPS = 512, NPASSES = 16, NMAX = 17
! a loop in chunks before two short ones: a thread left with its bounds would run past the end of a short one
integer, parameter :: LENS(3) = [NMAX, 3, 3], CHUNKS(3) = [16, 1, 1]

contains

    subroutine run_all_omp_loop_start_tests()
        write(*,'(A)') '**** running all OpenMP loop start tests ****'
        call test_schedule('dynamic')
        call test_schedule('guided')
        call test_ordered_loop()
    end subroutine run_all_omp_loop_start_tests

    !> Chains of loops without a barrier between them, so that the threads start each loop close together
    subroutine test_schedule( schedule )
        character(len=*), intent(in) :: schedule
        integer :: hits(NMAX,NLOOPS), noutside, nwrong, ipass, l, i, n, chunk
        logical :: l_dynamic
        l_dynamic = schedule == 'dynamic'
        noutside  = 0
        nwrong    = 0
        do ipass = 1, NPASSES
            hits = 0
            !$omp parallel default(shared) private(l,i,n,chunk) num_threads(NTHR)
            do l = 1, NLOOPS
                n     = LENS(1 + mod(l,3))
                chunk = CHUNKS(1 + mod(l,3))
                if( l_dynamic )then
                    !$omp do schedule(dynamic,chunk)
                    do i = 1, n
                        call visit(i, n, hits(:,l), noutside)
                    end do
                    !$omp end do nowait
                else
                    !$omp do schedule(guided,chunk)
                    do i = 1, n
                        call visit(i, n, hits(:,l), noutside)
                    end do
                    !$omp end do nowait
                endif
            end do
            !$omp end parallel
            do l = 1, NLOOPS
                n      = LENS(1 + mod(l,3))
                nwrong = nwrong + count(hits(1:n,l) /= 1)
            end do
        end do
        call assert_int(0, nwrong,   schedule//' loops skip and repeat no iteration')
        call assert_int(0, noutside, schedule//' loops run no iteration outside their bounds')
    end subroutine test_schedule

    !> The ordered part of a loop runs once per iteration, in the order of the iterations
    subroutine test_ordered_loop()
        integer, parameter :: N = 64
        integer :: order(N), nseen, i
        order = 0
        nseen = 0
        !$omp parallel do ordered schedule(static,1) default(shared) private(i) num_threads(NTHR)
        do i = 1, N
            !$omp ordered
            nseen = nseen + 1
            if( nseen <= N ) order(nseen) = i
            !$omp end ordered
        end do
        !$omp end parallel do
        call assert_int(N, nseen, 'an ordered loop runs each iteration once')
        call assert_true(all(order == [(i, i=1,N)]), 'an ordered loop keeps the order of its iterations')
    end subroutine test_ordered_loop

    !> Counts one run of iteration i of a loop over 1 to n
    subroutine visit( i, n, hits, noutside )
        integer, intent(in)    :: i, n
        integer, intent(inout) :: hits(NMAX), noutside
        if( i < 1 .or. i > n )then
            !$omp atomic
            noutside = noutside + 1
        else
            !$omp atomic
            hits(i) = hits(i) + 1
        endif
    end subroutine visit

end module simple_omp_loop_start_tester
