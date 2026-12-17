!@descr: the particle batch and pass buffer sizes against the bytes prepimgbatch and the record buffer allocate
submodule (simple_matcher_ptcl_io) simple_matcher_ptcl_io_tester
use simple_test_utils, only: assert_true
implicit none

contains

    module subroutine run_all_matcher_ptcl_io_tests()
        write(*,'(A)') '**** running all matcher particle io tests ****'
        call test_imgbatch_bytes
        call test_record_buffer_bytes
    end subroutine run_all_matcher_ptcl_io_tests

    !> imgbatch_bytes is the image buffers prepimgbatch allocates, at two boxes and batch sizes
    subroutine test_imgbatch_bytes()
        integer,           parameter   :: BOXES(2) = [32, 48], NIMGS(2) = [3, 5]
        class(parameters), allocatable :: params
        class(builder),    allocatable :: build
        integer(int64) :: held
        integer        :: ib, i
        write(*,'(A)') 'test_imgbatch_bytes'
        allocate(params, build)
        do ib = 1, size(BOXES)
            call prepimgbatch(params, build, NIMGS(ib), box=BOXES(ib), smpd=1.)
            held = 0_int64
            do i = 1, size(build%imgbatch)
                held = held + 8_int64 * product(int(build%imgbatch(i)%get_array_shape(), int64))
            end do
            call assert_true(held == imgbatch_bytes(BOXES(ib), NIMGS(ib)), 'imgbatch_bytes is the batch prepimgbatch allocates')
            call killimgbatch(build)
        end do
        deallocate(params, build)
    end subroutine test_imgbatch_bytes

    !> pass_buffer_need_bytes is the slab, slot table and put flags of an open record buffer, at two crops and spans
    subroutine test_record_buffer_bytes()
        integer,           parameter   :: BOXES(2) = [32, 64], CROPS(2) = [16, 40]
        class(parameters), allocatable :: params
        integer,           allocatable :: pinds(:)
        integer(int64) :: held
        integer        :: ib, status
        write(*,'(A)') 'test_record_buffer_bytes'
        allocate(params)
        do ib = 1, size(BOXES)
            params%box      = BOXES(ib)
            params%box_crop = CROPS(ib)
            if( ib == 1 )then
                pinds = [5, 9, 12]
            else
                pinds = [2, 3, 40, 41, 77]
            endif
            status = open_record_buffer(params, size(pinds), pinds, huge(1_int64))
            call assert_true(status == BUFFER_RECORDS, 'the record buffer opens')
            held = pass_buffer_bytes() + size(pass_slot, kind=int64) * storage_size(pass_slot) / 8 + &
                &size(pass_put, kind=int64) * storage_size(pass_put) / 8
            call assert_true(held == pass_buffer_need_bytes(CROPS(ib), size(pinds), maxval(pinds) - minval(pinds) + 1, &
                &.true.), 'pass_buffer_need_bytes is the record buffer open_record_buffer holds')
            call release_pass_buffer
        end do
        deallocate(params)
    end subroutine test_record_buffer_bytes

end submodule simple_matcher_ptcl_io_tester
