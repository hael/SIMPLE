!@descr: unit and library tests of the flex_pca PCG M-step operator (simple_flex_pca_coupled_op)
! Asserts by name the six checks (A-F) of test_flex_coupled_operator and the four (G-J) of the model gather
! (test_flex_gather_adjoint), white-box self-tests in the
! submodule simple_flex_pca_coupled_op_tester of simple_flex_pca_coupled_op because it needs flex_coupled_op's private
! components and kernels. The fast gate
! runs box 32, 200 samples and the clean baseline solve; nightly runs box 64, 400 samples (no solve)
! and the twelve-setting solve sweep at box 32.
module simple_flex_coupled_op_tester
use simple_flex_pca_coupled_op, only: test_flex_coupled_operator, test_flex_gather_adjoint
use simple_test_utils,          only: assert_true
implicit none
private
public :: run_all_flex_coupled_op_tests, run_all_flex_coupled_op_lib_tests, run_all_flex_coupled_op_sweep_tests

contains

    subroutine run_all_flex_coupled_op_tests()
        write(*,'(A)') '**** running all flex PCG operator tests ****'
        write(*,'(A)') 'test_flex_coupled_operator_box32'
        call check_operator(32, 200, .true., .false.)
        write(*,'(A)') 'test_flex_gather_adjoint_box32'
        call check_gather(32)
    end subroutine run_all_flex_coupled_op_tests

    subroutine run_all_flex_coupled_op_lib_tests()
        write(*,'(A)') '**** running all flex PCG operator library tests ****'
        write(*,'(A)') 'test_flex_coupled_operator_box64'
        call check_operator(64, 400, .false., .false.)
        write(*,'(A)') 'test_flex_gather_adjoint_box64'
        call check_gather(64)
    end subroutine run_all_flex_coupled_op_lib_tests

    subroutine run_all_flex_coupled_op_sweep_tests()
        write(*,'(A)') '**** running all flex PCG solve sweep tests ****'
        write(*,'(A)') 'test_flex_coupled_operator_box32_sweep'
        call check_operator(32, 200, .true., .true.)
    end subroutine run_all_flex_coupled_op_sweep_tests

    subroutine check_operator( box, nsamples, with_solve, sweep )
        integer, intent(in) :: box, nsamples
        logical, intent(in) :: with_solve, sweep
        logical           :: l_pass, passes(6)
        character(len=32) :: tag
        write(tag,'(A,I0,A,I0,A)') 'box ', box, ', ', nsamples, ' samples: '
        call test_flex_coupled_operator(box, nsamples, l_pass, passes=passes, sweep=sweep)
        call assert_true(passes(1), trim(tag)//' (A) kernel operator matches the exact Gram (scale 5%, residual 10%)')
        call assert_true(passes(2), trim(tag)//' (B) rhs deposit matches the exact adjoint (scale 5%, residual 10%)')
        if( with_solve )then
            if( sweep )then
                call assert_true(passes(3), trim(tag)//' (C) every clean solve of the sweep recovers the volume on its support')
            else
                call assert_true(passes(3), trim(tag)//' (C) the CG solve recovers the volume on its support')
            endif
        endif
        call assert_true(passes(4), trim(tag)//' (D) band-list kernels and rhs equal the dense fold')
        call assert_true(passes(5), trim(tag)//' (E) the unregularised operator is symmetric')
        call assert_true(passes(6), trim(tag)//' (F) the unregularised operator is PSD and the ridged operator is PD')
    end subroutine check_operator

    !> the model gather S of the probe fit is the transpose of the operator's right-hand side (tolerance of (E))
    subroutine check_gather( box )
        integer, intent(in) :: box
        logical           :: passes(4)
        character(len=16) :: tag
        write(tag,'(A,I0,A)') 'box ', box, ': '
        call test_flex_gather_adjoint(box, passes)
        call assert_true(passes(1), trim(tag)//' (G) <S u, y> equals <u, S^H y> / (padf^2 box^3) to 32 eps sqrt(box^3)')
        call assert_true(passes(2), trim(tag)//' (H) negative control: the gather without the conjugate fails (G)')
        call assert_true(passes(3), trim(tag)//' (I) the model gather equals gather_plane bit for bit')
        call assert_true(passes(4), trim(tag)//' (J) a forced team of four gathers the serial values bit for bit')
    end subroutine check_gather

end module simple_flex_coupled_op_tester
