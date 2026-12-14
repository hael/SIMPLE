!@descr: closed-form capacity and geometry checks for matcher memory planning
module simple_matcher_memory_tester
use, intrinsic :: iso_fortran_env, only: int64
use simple_defs,                   only: GIB
use simple_matcher_memory,         only: matcher_batch_capacity, matcher_memory_terms, matcher_block_kernel_bytes,&
    &matcher_shiftmap_bytes
use simple_parameters,             only: parameters
use simple_test_utils,             only: assert_int, assert_true
implicit none
private
public :: run_all_matcher_memory_tests

contains

    subroutine run_all_matcher_memory_tests()
        integer(int64),    parameter   :: SLOT = 256_int64*1024_int64
        class(parameters), allocatable :: params
        integer(int64) :: fixed, slot_bytes, larger_fixed, larger_slot
        write(*,'(A)') '**** running matcher memory tests ****'
        call assert_int(7, matcher_batch_capacity(1000000,1000,4,3*GIB+7*SLOT+17,3*GIB,SLOT), &
            &'capacity uses 64-bit byte counts and discards a partial slot')
        call assert_int(5, matcher_batch_capacity(5,1000,8,10*GIB,0_int64,SLOT), 'capacity is bounded by the sample')
        call assert_int(12, matcher_batch_capacity(1000,12,8,10*GIB,0_int64,SLOT), 'capacity preserves the preferred batch')
        call assert_int(1, matcher_batch_capacity(0,12,8,10*GIB,0_int64,SLOT), 'an empty part keeps one calculator slot')
        call assert_int(8, matcher_batch_capacity(1000,12,8,3*GIB+3*SLOT,3*GIB,SLOT), &
            &'a tight budget keeps one particle per thread')
        call assert_int(8, matcher_batch_capacity(1000,12,8,GIB,2*GIB,SLOT), 'fixed storage over budget keeps one particle per thread')
        call assert_int(5, matcher_batch_capacity(5,12,8,GIB,2*GIB,SLOT), 'the thread floor is bounded by the sample')
        call assert_int(4, matcher_batch_capacity(1000,4,8,GIB,2*GIB,SLOT), 'the thread floor is bounded by the preferred batch')
        call assert_int(12, matcher_batch_capacity(1000,12,8,0_int64,GIB,SLOT), 'unknown memory keeps the preferred batch')
        allocate(params)
        params%box = 128
        params%box_crop = 64
        params%box_croppd = 128
        params%pftsz = 48
        params%kfromto = [2,20]
        ! Bytes of the six new_block_work arrays: pterms, tile, prods, ct, out, norms.
        call assert_true(matcher_block_kernel_bytes(params,1) == &
            &238336 + 9728 + 200704 + 200704 + 196608 + 128, 'one block workspace, 48 polar samples and 19 shells')
        params%fromp = 1
        params%top = 1000
        call matcher_memory_terms(params,50,1000,4,0,fixed,slot_bytes)
        params%l_cont_view = .true.
        params%nstates = 3
        call matcher_memory_terms(params,50,1000,4,0,larger_fixed,larger_slot)
        call assert_true(larger_fixed-fixed == 6_int64*8*65*128*128 + 3_int64*8*65*128*128 + 4_int64*128**3 + 4_int64*64**3, &
            &'view budget includes padded half maps of all three states and the reader''s peak')
        call assert_true(larger_slot > slot_bytes, 'view budget includes the per-state solved poses')
        params%l_cont_view = .false.
        call matcher_memory_terms(params,100,1000,4,0,larger_fixed,larger_slot)
        call assert_true(larger_fixed > fixed, 'more references increase fixed storage')
        call assert_true(larger_slot > slot_bytes, 'more references increase row storage per particle')
        call matcher_memory_terms(params,50,1000,8,0,larger_fixed,larger_slot)
        call assert_true(larger_fixed > fixed, 'larger teams reserve more thread scratch')
        call assert_true(larger_slot == slot_bytes, 'thread count does not change bytes per particle')
        call matcher_memory_terms(params,50,1000,4,params%box_crop,larger_fixed,larger_slot)
        call assert_true(larger_fixed > fixed, '2D reserves the class sums')
        call assert_true(larger_slot > slot_bytes, '2D reserves batch images and candidate staging')
        call matcher_memory_terms(params,50,1000,4,params%box,fixed,slot_bytes)
        call assert_true(fixed > larger_fixed .and. slot_bytes > larger_slot, 'full-size class sums reserve more memory than cropped sums')
        params%pftsz = 108
        params%kfromto = [2,36]
        call assert_true(matcher_block_kernel_bytes(params,10) == &
            &10_int64 * (976640 + 17920 + 446464 + 446464 + 442368 + 128), 'ten block workspaces, 108 polar samples and 35 shells')
        call test_shiftmap_bytes(params)
        deallocate(params)
    end subroutine run_all_matcher_memory_tests

    !> a pass that centres reserves the shift maps' work its route sets up, as the calculator sizes it from the disk of
    !! three prior widths and the window of trs; a pass without the map reserves none
    subroutine test_shiftmap_bytes( params )
        use simple_defs,               only: dp
        use simple_polarft_calc,       only: shiftmap_work_bytes
        use simple_eul_prob_tab_utils, only: disk_radius_px
        class(parameters), intent(inout) :: params
        real(dp) :: radius_px
        params%smpd        = 1.3
        params%shift_sigma = 4.
        params%trs         = 5.
        params%l_centring  = .false.
        call assert_true(matcher_shiftmap_bytes(params,4,.true.) == 0_int64, 'no shift map, no work')
        params%l_centring  = .true.
        radius_px = real(disk_radius_px(params%shift_sigma, params%smpd, params%box), dp)
        call assert_true(matcher_shiftmap_bytes(params,4,.false.) == &
            &shiftmap_work_bytes(params%pftsz, params%kfromto, params%box, radius_px, 5.d0, 4, .false.), &
            &'the neighbourhood table reserves its two maps')
        call assert_true(matcher_shiftmap_bytes(params,4,.true.) == &
            &shiftmap_work_bytes(params%pftsz, params%kfromto, params%box, radius_px, 5.d0, 4, .true.), &
            &'the dense fill reserves its maps and rows')
        call assert_true(matcher_shiftmap_bytes(params,4,.true.) > matcher_shiftmap_bytes(params,4,.false.), &
            &'the rows cost more than the maps alone')
        call assert_true(matcher_shiftmap_bytes(params,8,.true.) == 2_int64*matcher_shiftmap_bytes(params,4,.true.), &
            &'the work is per thread')
        params%l_centring  = .false.
    end subroutine test_shiftmap_bytes

end module simple_matcher_memory_tester
