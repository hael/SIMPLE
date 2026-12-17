!@descr: checks process peak attribution with a known allocation between periodic memory samples
submodule (simple_memory_monitor) simple_memory_monitor_tester
use, intrinsic :: iso_fortran_env, only: int64
use, intrinsic :: iso_c_binding,   only: c_ptr, c_associated, c_size_t
use simple_syslib,                 only: begin_rss_benchmark, end_rss_benchmark
use simple_string_utils,           only: csv_field
use simple_test_utils,             only: assert_true, enter_fixture, leave_fixture, tests_failed
implicit none

type :: capture_row
    integer(int64)    :: rss, peak_rss, footprint, lifetime_footprint, interval, node_used, node_peak, group_free, headroom
    character(len=32) :: kind, group_kind
    logical           :: found = .false.
end type

#ifndef _WIN32
interface
    function map_plant(bytes) bind(C, name='simple_capture_test_map') result(region)
        import c_size_t, c_ptr
        integer(c_size_t), value :: bytes
        type(c_ptr) :: region
    end function
    function unmap_plant(region, bytes) bind(C, name='munmap') result(rc)
        import c_ptr, c_size_t, c_int
        type(c_ptr),       value :: region
        integer(c_size_t), value :: bytes
        integer(c_int) :: rc
    end function
end interface
#endif

contains

    module subroutine run_all_memory_monitor_tests()
#ifndef _WIN32
        type(capture_row) :: startup, before, live, after, quiet
        class(cmdline), allocatable :: cline
        type(string)   :: cwd, root
        type(c_ptr)    :: plant
        integer(int64) :: planted, tolerance, observed, base
#ifdef __linux__
        integer(int64) :: bench_peak
#endif
        integer             :: failures, unit, stat
        character(len=8192) :: line
        logical             :: outer_monitor
        write(*,'(A)') '**** running all memory monitor tests ****'
        write(*,'(A)') 'test_allocation_between_periodic_samples'
        failures = tests_failed
        outer_monitor = mem_monitor_is_enabled()
        call enter_fixture('memory_capture', cwd, root)
        if( .not. outer_monitor )then
            allocate(cline)
            call cline%set('memreport','yes')
            call mem_monitor_init(cline, 'fixture/capture')
            call cline%kill()
        endif
        ! The larger plant qualifies the node on a quiet machine when telemetry was requested explicitly.
        planted = merge(256_int64, 64_int64, outer_monitor) * 1024_int64**2
        tolerance = planted / 20
#ifdef MACOSX
        ! Host VM counters may be cached for a one-second window across all callers.
        if( outer_monitor ) call sleep(2)
#endif
        call mem_report('plant.begin', boundary=.true.)
        plant = map_plant(int(planted,c_size_t))
        call assert_true(c_associated(plant), 'anonymous calibration pages were mapped and touched')
#ifdef MACOSX
        if( outer_monitor ) call sleep(2)
#endif
        call mem_report('plant.live')
        if( c_associated(plant) )then
            stat = unmap_plant(plant, int(planted,c_size_t))
            call assert_true(stat == 0, 'calibration pages were unmapped before the end marker')
        endif
#ifdef __linux__
        ! A benchmark reset after unmapping must retain the enclosing monitor interval's peak.
        call begin_rss_benchmark()
#endif
        call mem_report('plant.end', boundary=.true.)
        call mem_report('plant.quiet', boundary=.true.)
#ifdef __linux__
        ! A monitor boundary after the benchmark's own plant must retain the benchmark peak.
        plant = map_plant(int(planted,c_size_t))
        call assert_true(c_associated(plant), 'benchmark calibration pages were mapped')
        if( c_associated(plant) )then
            stat = unmap_plant(plant, int(planted,c_size_t))
            call assert_true(stat == 0, 'benchmark calibration pages were released')
        endif
        call mem_report('plant.benchmark', boundary=.true.)
        bench_peak = end_rss_benchmark()
#endif
        if( .not. outer_monitor ) call mem_monitor_finish()
        open(newunit=unit, file=telemetry_path%to_char(), status='old', action='read', iostat=stat)
        call assert_true(stat == 0, 'memory telemetry file exists')
        if( stat == 0 )then
            do
                read(unit,'(A)',iostat=stat) line
                if( stat /= 0 ) exit
                select case(csv_field(line,5))
                    case('start')
                        call read_row(line, startup)
                    case('plant.begin')
                        call read_row(line, before)
                    case('plant.live')
                        call read_row(line, live)
                    case('plant.end')
                        call read_row(line, after)
                    case('plant.quiet')
                        call read_row(line, quiet)
                end select
            enddo
            close(unit)
        endif
        call assert_true(before%found .and. live%found .and. after%found .and. quiet%found, 'all four marker records are readable')
        if( before%found .and. live%found .and. after%found .and. quiet%found )then
            ! Linux accounts current RSS and its high-water mark separately.
            call assert_true(live%peak_rss >= before%rss + planted - tolerance, &
                'lifetime RSS includes at least 95 percent of the touched pages')
            call assert_true(quiet%peak_rss >= live%peak_rss, 'lifetime RSS retains the observed peak across resets')
#ifdef MACOSX
            call assert_true(before%footprint >= 0 .and. quiet%lifetime_footprint >= before%footprint + planted, &
                'lifetime footprint retains the plant across resets')
#endif
            base = before%rss
            observed = live%rss
            if( live%footprint >= 0 .and. before%footprint >= 0 )then
                base = before%footprint
                observed = live%footprint
            endif
            call assert_true(abs(observed-base-planted) <= tolerance, 'live process sample sees the touched pages within 5 percent')
            select case(after%kind)
                case('interval_footprint_hwm', 'interval_rss_hwm')
                    call assert_true(startup%found, 'start sample is readable')
                    if( startup%found ) call assert_true(startup%kind == after%kind .and. startup%interval > 0, &
                        'monitor startup opened the first interval')
                    call assert_true(before%kind == after%kind .and. before%interval > 0, 'setup interval reached the first boundary')
#ifdef __linux__
                    call assert_true(abs(bench_peak-before%rss-planted) <= tolerance, 'benchmark peak survives a monitor boundary')
#endif
                    call assert_true(abs(after%interval-base-planted) <= tolerance, 'interval peak retains the freed allocation')
                    call assert_true(abs(quiet%interval-base) <= tolerance, 'next interval excludes the released pages')
                case default
                    call assert_true(after%kind == 'missing' .and. after%interval == -1, 'unavailable interval peak is marked missing')
            end select
            if( live%node_used >= 0 ) call assert_true(after%node_peak >= live%node_used, 'sampled node maximum includes the live marker')
            write(*,'(A,I0,A,I0,A,I0,A,A)') 'plant bytes=', planted, ' process delta=', observed-base, &
                ' interval delta=', after%interval-base, ' kind=', trim(after%kind)
            write(*,'(A,3(1X,I0))') 'node in use before/live/after:', before%node_used, live%node_used, after%node_used
            write(*,'(A,3(1X,I0))') 'cgroup headroom before/live/after:', before%group_free, live%group_free, after%group_free
            write(*,'(2A)') 'cgroup kind: ', trim(before%group_kind)
            if( outer_monitor )then
                call assert_true(before%node_used >= 0 .and. abs(live%node_used-before%node_used-planted) <= tolerance, &
                    'node memory in use rises by the plant within 5 percent')
                call assert_true(before%headroom >= 0 .and. abs(before%headroom-live%headroom-planted) <= tolerance, &
                    'available headroom falls by the plant within 5 percent')
                if( before%group_free >= 0 ) call assert_true(abs(before%group_free-live%group_free-planted) <= tolerance, &
                    'finite cgroup headroom falls by the plant within 5 percent')
            endif
        endif
        call leave_fixture(cwd, root, failures)
#else
        write(*,'(A)') 'POSIX memory capture is unavailable on Windows'
#endif
    end subroutine

    subroutine read_row(line, row)
        character(len=*),  intent(in)  :: line
        type(capture_row), intent(out) :: row
        character(len=:), allocatable :: field
        integer(int64) :: integers(18)
        real(c_double) :: value
        integer        :: i, stat
        do i=1,18
            field = trim(csv_field(line,i))
            if( len(field) == 0 ) return
            select case(i)
                case(4,5) ! program and phase are text and may contain path separators
                    cycle
                case(13)
                    row%kind = field
                case(18)
                    row%group_kind = field
                case(2,8,9)
                    if( verify(field, '0123456789+-eE.') /= 0 ) return
                    read(field,*,iostat=stat) value
                    if( stat /= 0 ) return
                case default
                    if( verify(field, '0123456789-') /= 0 ) return
                    read(field,*,iostat=stat) integers(i)
                    if( stat /= 0 ) return
            end select
        enddo
        row%rss                = integers(6)
        row%peak_rss           = integers(7)
        row%footprint          = integers(10)
        row%lifetime_footprint = integers(11)
        row%interval           = integers(12)
        row%node_used          = integers(14)
        row%node_peak          = integers(15)
        row%group_free         = integers(16)
        row%headroom           = integers(17)
        row%found              = .true.
    end subroutine
end submodule
