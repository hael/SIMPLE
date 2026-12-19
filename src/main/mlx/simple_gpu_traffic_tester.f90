!@descr: unit tests of the GPU traffic counters and of the GPU budget's arithmetic
module simple_gpu_traffic_tester
use, intrinsic :: iso_fortran_env, only: int64, real64
use simple_defs,                   only: GIB
use simple_gpu_budget,             only: gpu_budget, gpu_runtime_reserve
use simple_gpu_traffic,            only: gpu_traffic, GPU_SENT_REFS, GPU_SENT_PTCLS, GPU_FETCHED_DENSE, &
    &GPU_START_REFS
use simple_test_utils,             only: assert_true, assert_int
implicit none
private
public :: run_all_gpu_traffic_tests

contains

    subroutine run_all_gpu_traffic_tests()
        write(*,'(A)') '**** running all GPU traffic tests ****'
        call test_counters()
        call test_budget()
    end subroutine run_all_gpu_traffic_tests

    ! The budget's arithmetic on devices of 80, 16 and unknown bytes: the share is the device over the parts less
    ! the runtime's reserve (4 GiB of memory shared with the host, 1 GiB of a card's own), a tile is half of it
    ! between 1/16 and 1 GiB, and the cache's cap is what the tile and the resident bytes leave, never under 1/4 GiB
    subroutine test_budget()
        type(gpu_budget) :: b
        integer(int64)   :: card
        write(*,'(A)') 'test_budget'
        call b%new(80_int64 * GIB, 60_int64 * GIB, 4, .true.)
        call assert_true(b%share_bytes() == 16_int64 * GIB, 'the share: the device over the parts less the reserve')
        call assert_true(b%tile_bytes() == GIB, 'a tile is capped')
        call assert_true(b%work_bytes() == 4_int64 * GIB, 'a match''s work is capped higher')
        call assert_true(b%cache_bytes() == 15_int64 * GIB, 'the cache takes what the tile leaves')
        call assert_true(b%largest_buffer() == 60_int64 * GIB, 'the largest buffer is kept')
        call b%hold_resident(7_int64 * GIB)
        call assert_true(b%cache_bytes() == 8_int64 * GIB, 'resident bytes lower the cache''s cap')
        call b%hold_resident(20_int64 * GIB)
        call assert_true(b%cache_bytes() == GIB / 4_int64, 'never under its floor')
        call b%hold_resident(-27_int64 * GIB)
        call assert_true(b%cache_bytes() == 15_int64 * GIB, 'released bytes raise it again')
        call assert_true(b%resident_bytes() == 0_int64 .and. b%resident_top_bytes() == 27_int64 * GIB, 'the most held at once is remembered')
        call b%new(16_int64 * GIB, -1_int64, 4, .true.)
        call assert_true(b%share_bytes() == 0_int64, 'a share the reserve uses up is zero')
        call assert_true(b%resident_top_bytes() == 0_int64, 'a new budget has held nothing')
        call assert_true(b%tile_bytes() == GIB / 16_int64, 'and still gets the smallest tile')
        call b%new(16_int64 * GIB, -1_int64, 2, .true.)
        call assert_true(b%tile_bytes() == GIB, 'half a share above the cap is the cap')
        call b%new(9_int64 * GIB, -1_int64, 2, .true.)
        call assert_true(b%tile_bytes() == GIB / 4_int64, 'a small share gives half of itself')
        call assert_true(b%work_bytes() == GIB / 4_int64, 'to a match''s work too')
        call b%new(-1_int64, -1_int64, 3, .true.)
        call assert_true(b%share_bytes() == 0_int64 .and. b%tile_bytes() == GIB, 'a device that does not say its memory: the capped tile')
        call assert_true(b%work_bytes() == GIB, 'and a match''s work at the tile''s')
        ! a share of 20 GiB less its 1 GiB tile leaves 19 GiB of cache; a cap of 2 GiB holds, also after a resident hold
        call b%new(48_int64 * GIB, -1_int64, 2, .true.)
        call assert_true(b%cache_bytes() == 19_int64 * GIB, 'the cache takes the share''s remainder')
        call b%cap_cache(2_int64 * GIB)
        call assert_true(b%cache_bytes() == 2_int64 * GIB, 'a capped cache is the cap')
        call b%hold_resident(GIB)
        call assert_true(b%cache_bytes() == 2_int64 * GIB, 'the cap holds after a resident hold')
        ! fourteen parts on a card of 48 GiB: on its own memory each keeps a share above the work of a pass at a box
        ! of 100 (73,529,344 bytes); on memory shared with the host the larger reserve leaves none
        card = 48_int64 * GIB
        call b%new(card, -1_int64, 14, shares_host=.false.)
        call assert_true(b%share_bytes() == card / 14_int64 - GIB, 'a card of its own: the smaller reserve')
        call assert_true(b%work_bytes() == b%share_bytes() / 2_int64, 'half of that share is a match''s work')
        call assert_true(b%work_bytes() > 73529344_int64, 'which holds the pass')
        call b%new(card, -1_int64, 14, shares_host=.true.)
        call assert_true(b%share_bytes() == 0_int64, 'memory shared with the host: the larger reserve leaves no share')
        call assert_true(gpu_runtime_reserve(.true.) == 4_int64 * GIB .and. gpu_runtime_reserve(.false.) == GIB, &
            &'the reserves a plan counts with are the budget''s')
        call b%kill
    end subroutine test_budget

    ! calls, bytes by kind and start-up seconds add up per object; the look's calls are counted beside the
    ! device's; of the memory figures a device notes the largest peak and the last active one are kept; a new object
    ! starts at zero with no memory noted, and a record without calls is one line
    subroutine test_counters()
        type(gpu_traffic)  :: a, b
        integer            :: funit, ios, nlines
        character(len=256) :: line, last
        write(*,'(A)') 'test_counters'
        call a%new
        call b%new
        call a%called(3)
        call b%called(2)
        call a%called(1)
        call assert_true(a%calls() == 4_int64 .and. b%calls() == 2_int64, 'each object counts its own calls')
        call a%called_by_look(1)
        call assert_true(a%calls() == 4_int64 .and. a%all_calls() == 5_int64 .and. b%all_calls() == 2_int64, 'the look''s calls are counted beside the device''s')
        call a%add_sent(GPU_SENT_REFS, 1000_int64)
        call a%add_sent(GPU_SENT_REFS, 24_int64)
        call a%add_sent(GPU_SENT_PTCLS, 7_int64)
        call a%add_fetched(GPU_FETCHED_DENSE, 12_int64)
        call a%add_startup(GPU_START_REFS, 0.25_real64)
        call a%add_startup(GPU_START_REFS, 0.5_real64)
        call assert_true(a%bytes_sent(GPU_SENT_REFS) == 1024_int64 .and. a%bytes_sent(GPU_SENT_PTCLS) == 7_int64, 'bytes sent add up by kind')
        call assert_true(a%bytes_fetched(GPU_FETCHED_DENSE) == 12_int64, 'bytes fetched add up by kind')
        call assert_true(abs(a%startup_seconds(GPU_START_REFS) - 0.75_real64) < 1.e-12_real64, 'start-up seconds add up by step')
        call assert_true(a%wait_seconds() == 0._real64, 'no wait before a device records one')
        call a%add_wait(0.5_real64)
        call a%add_wait(1.0_real64)
        call a%add_wait(-3.0_real64)
        call assert_true(abs(a%wait_seconds() - 1.5_real64) < 1.e-12_real64, 'waits add up and a negative one adds nothing')
        call assert_true(abs(a%busy_fraction(6.0_real64) - 0.25_real64) < 1.e-12_real64, 'the busy fraction is the wait over the wall')
        call assert_true(a%busy_fraction(0._real64) < 0._real64, 'and is not given without a wall')
        call assert_true(b%wait_seconds() == 0._real64, 'another object''s wait is untouched')
        call assert_true(b%bytes_sent(GPU_SENT_REFS) == 0_int64, 'another object is untouched')
        call assert_true(a%peak_bytes() == -1_int64 .and. a%active_bytes() == -1_int64, 'no memory figure before a device notes one')
        call a%note_memory(-1_int64, 100_int64)
        call assert_true(a%peak_bytes() == -1_int64 .and. a%active_bytes() == 100_int64, 'a figure that was not read changes nothing')
        call a%note_memory(700_int64, 300_int64)
        call a%note_memory(500_int64, 200_int64)
        call assert_true(a%peak_bytes() == 700_int64, 'the largest peak noted is kept')
        call assert_true(a%active_bytes() == 200_int64, 'the active figure is the last one noted')
        call a%note_memory(900_int64, -1_int64)
        call assert_true(a%peak_bytes() == 900_int64 .and. a%active_bytes() == 200_int64, 'a peak alone leaves the active figure')
        call assert_true(b%peak_bytes() == -1_int64, 'another object''s memory figures are untouched')
        call assert_true(a%cache_bytes() == -1_int64, 'no cache size before a device notes one')
        call a%note_memory(-1_int64, -1_int64, cache=400_int64)
        call a%note_memory(-1_int64, -1_int64, cache=250_int64)
        call a%note_memory(-1_int64, -1_int64, cache=-1_int64)
        call assert_true(a%cache_bytes() == 400_int64, 'the largest cache size noted is kept')
        call assert_true(a%peak_bytes() == 900_int64 .and. a%active_bytes() == 200_int64, 'a cache size alone leaves the other figures')
        ! a pass with calls writes its wait, and its busy fraction when given the wall
        call assert_int(1, count_lines(a, 'GPU device wait (s)', .false.), 'a pass with calls writes its wait')
        call assert_int(0, count_lines(a, 'GPU device busy fraction', .false.), 'and no busy fraction without a wall')
        call assert_int(1, count_lines(a, 'GPU device busy fraction', .true.), 'and one with it')
        call a%new
        call assert_true(a%calls() == 0_int64 .and. a%bytes_sent(GPU_SENT_REFS) == 0_int64, 'a new object starts at zero')
        call assert_true(a%wait_seconds() == 0._real64, 'and with no wait')
        call assert_true(a%peak_bytes() == -1_int64 .and. a%active_bytes() == -1_int64 .and. a%cache_bytes() == -1_int64, &
            &'and with no memory figure noted')
        ! a pass that made no call writes its count alone
        open(newunit=funit, status='scratch', action='readwrite')
        call a%write_bench(funit, 'test')
        rewind(funit)
        nlines = 0
        do
            read(funit,'(A)',iostat=ios) line
            if( ios /= 0 ) exit
            nlines = nlines + 1
            last   = line
        end do
        close(funit)
        call assert_int(1, nlines, 'a pass without calls writes one line')
        if( nlines == 1 ) call assert_true(index(last, 'GPU library calls (look and pass)') > 0, 'which is its calls with its look''s')
        call a%kill
        call b%kill
    end subroutine test_counters

    ! the lines of t's bench record that hold what, written with a wall of 6 s (l_wall) or without one
    integer function count_lines( t, what, l_wall ) result( n )
        type(gpu_traffic), intent(in) :: t
        character(len=*),  intent(in) :: what
        logical,           intent(in) :: l_wall
        character(len=256) :: line
        integer            :: funit, ios
        open(newunit=funit, status='scratch', action='readwrite')
        if( l_wall )then
            call t%write_bench(funit, 'test', wall=6.0_real64)
        else
            call t%write_bench(funit, 'test')
        endif
        rewind(funit)
        n = 0
        do
            read(funit,'(A)',iostat=ios) line
            if( ios /= 0 ) exit
            if( index(line, what) > 0 ) n = n + 1
        end do
        close(funit)
    end function count_lines

end module simple_gpu_traffic_tester
