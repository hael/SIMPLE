!@descr: unit tests of the compute route: its answer for every key, build and node
module simple_compute_route_tester
use simple_compute_route, only: compute_route, gpu_route_built
use simple_gpu_device,    only: gpu_device
use simple_test_utils,    only: assert_true, assert_false, assert_char
implicit none
private
public :: run_all_compute_route_tests, test_gpu_node

contains

    subroutine run_all_compute_route_tests()
        write(*,'(A)') '**** running all compute route tests ****'
        call test_route_table()
        call test_fall_back_and_no_form()
    end subroutine run_all_compute_route_tests

    !> This node under the key: with a usable GPU the route is the GPU; without one, or in a build without MLX,
    !! mlx=auto is the CPU route and says why, and mlx=yes fails the test
    subroutine test_gpu_node( node_key )
        character(len=*), intent(in) :: node_key
        type(compute_route) :: r
        type(gpu_device)    :: gpu
        write(*,'(A)') '**** running the GPU node test (mlx='//trim(node_key)//') ****'
        call r%new(trim(node_key), gpu_route_built())
        if( r%needs_look() )then
            call gpu%new
            ! as the polar calculator's device asks: its dense rows are custom kernels
            call r%look(gpu%is_usable(), gpu%has_kernels(), .true., gpu%why_not())
            call assert_true(r%on_gpu() .eqv. (gpu%is_usable() .and. gpu%has_kernels()), 'the route follows the look at this node')
            call check_kernel_cache(gpu)
            call gpu%kill
        endif
        write(*,'(A)') 'this node: '//r%describe()
        call assert_false(r%refused(), 'the key''s route can be had on this node: '//r%why())
        if( .not. r%on_gpu() .and. trim(node_key) == 'auto' )then
            call assert_true(index(r%describe(), 'CPU (mlx=auto: ') == 1, 'mlx=auto on the CPU route says why')
        endif
        call r%kill
    end subroutine test_gpu_node

    !> The look's kernel cache line in this process: none on a backend without a cache; on CUDA the directory MLX's
    !! variable names, else <installation>/mlx_kernels (the environment's SIMPLE_PATH when absolute, else the one
    !! compiled in) as a directory, else none with a reason
    subroutine check_kernel_cache( gpu )
        use simple_defs,       only: SIMPLE_PATH
        use simple_defs_fname, only: NIL
        use simple_string,     only: string
        use simple_syslib,     only: simple_getenv, dir_exists
        type(gpu_device), intent(in) :: gpu
        type(string),     allocatable :: labels(:), values(:)
        character(len=:), allocatable :: backend, cache, expected
        type(string) :: named, root
        integer      :: i, st
        call gpu%describe(labels, values)
        backend = ''
        cache   = ''
        do i = 1, size(labels)
            if( labels(i)%to_char() == 'backend'      ) backend = values(i)%to_char()
            if( labels(i)%to_char() == 'kernel cache' ) cache   = values(i)%to_char()
        end do
        call assert_char(cache, gpu%kernel_cache_line(), 'a part logs the kernel cache as the description has it')
        if( backend /= 'CUDA' )then
            call assert_true(len(cache) == 0, 'no kernel cache is described on a backend without one')
            return
        endif
        write(*,'(A)') 'kernel cache: '//cache
        named = simple_getenv('MLX_PTX_CACHE_DIR', st, silent=.true.)
        if( st == 0 .and. named%to_char() /= NIL )then
            call assert_char(named%to_char(), cache, 'the directory MLX''s variable names is the one in effect')
            return
        endif
        root = simple_getenv('SIMPLE_PATH', st, silent=.true.)
        if( st /= 0 .or. index(root%to_char(), '/') /= 1 ) root = SIMPLE_PATH
        expected = root%to_char()//'/mlx_kernels'
        if( cache == expected )then
            call assert_true(dir_exists(expected), 'the kernel cache named under the installation is there')
        else
            call assert_true(index(cache, 'none: ') == 1 .and. len(cache) > 6, 'a look without a kernel cache says why: '//cache)
        endif
    end subroutine check_kernel_cache

    !> the key (no, yes, auto) by the build (with or without MLX) by the node (usable or not, with or without
    !! custom kernels): the route, whether it waits for a look, whether the owner stops, and what it says
    subroutine test_route_table()
        type(compute_route) :: r
        write(*,'(A)') 'test_route_table'
        ! mlx=no: the CPU route, no look, in either build
        call r%new('no', .true.)
        call assert_false(r%on_gpu() .or. r%needs_look() .or. r%refused(), 'mlx=no: CPU, no look, no stop')
        call assert_char('CPU (mlx=no)', r%describe(), 'mlx=no says so')
        call r%new('no', .false.)
        call assert_false(r%on_gpu() .or. r%needs_look() .or. r%refused(), 'mlx=no without MLX: CPU, no look')
        ! a build without MLX: yes is refused, auto is the CPU route and says so
        call r%new('yes', .false.)
        call assert_true(r%refused() .and. .not. r%on_gpu() .and. .not. r%needs_look(), 'mlx=yes without MLX: refused')
        call r%new('auto', .false.)
        call assert_false(r%on_gpu() .or. r%needs_look() .or. r%refused(), 'mlx=auto without MLX: CPU, no look, no stop')
        call assert_char('CPU (mlx=auto: built without MLX)', r%describe(), 'mlx=auto without MLX says so')
        ! a build with MLX waits for the look
        call r%new('yes', .true.)
        call assert_true(r%needs_look() .and. .not. r%on_gpu(), 'mlx=yes with MLX: waits for the look')
        call r%look(.true., .true., .true., '')
        call assert_true(r%on_gpu() .and. .not. r%refused() .and. .not. r%needs_look() .and. r%required(), 'mlx=yes, a usable GPU: GPU')
        call assert_char('GPU (mlx=yes)', r%describe(), 'the GPU route says its key')
        call r%new('yes', .true.)
        call r%look(.false., .false., .true., 'no GPU device opens in this session')
        call assert_true(r%refused() .and. .not. r%on_gpu(), 'mlx=yes, no usable GPU: the owner stops')
        call assert_true(index(r%why(), 'no GPU device opens in this session') > 0, 'the stop carries what the look found')
        call r%new('auto', .true.)
        call r%look(.true., .false., .false., 'the GPU does not compile or run a custom kernel')
        call assert_true(r%on_gpu() .and. .not. r%required(), 'mlx=auto, a usable GPU: GPU, not required')
        call assert_char('GPU (mlx=auto, without custom kernels)', r%describe(), 'a GPU without custom kernels is named')
        ! a step whose GPU form is custom kernels does not take a GPU that runs none
        call r%new('auto', .true.)
        call r%look(.true., .false., .true., 'the GPU does not compile or run a custom kernel')
        call assert_false(r%on_gpu() .or. r%refused(), 'mlx=auto, no custom kernels where the step needs them: CPU, no stop')
        call assert_char('CPU (mlx=auto: the GPU does not compile or run a custom kernel)', r%describe(), 'and says why')
        call r%new('yes', .true.)
        call r%look(.true., .false., .true., 'the GPU does not compile or run a custom kernel')
        call assert_true(r%refused() .and. .not. r%on_gpu(), 'mlx=yes, no custom kernels where the step needs them: the owner stops')
        call assert_true(index(r%why(), 'custom kernel') > 0, 'the stop carries the driver''s refusal')
        call r%new('auto', .true.)
        call r%look(.false., .false., .true., 'no GPU device opens in this session')
        call assert_false(r%on_gpu() .or. r%refused(), 'mlx=auto, no usable GPU: CPU, no stop')
        call assert_char('CPU (mlx=auto: no GPU device opens in this session)', r%describe(), &
            &'mlx=auto on a node without a GPU takes the CPU route and says why')
        call r%kill
        call assert_false(r%on_gpu() .or. r%needs_look() .or. r%refused() .or. r%required(), 'a killed route is nothing')
    end subroutine test_route_table

    !> a GPU route that could not be built falls back under auto and is refused under yes; a step without a GPU
    !! form is the CPU route under any key
    subroutine test_fall_back_and_no_form()
        type(compute_route) :: r
        write(*,'(A)') 'test_fall_back_and_no_form'
        call r%new('auto', .true.)
        call r%look(.true., .true., .true., '')
        call r%fall_back('the device refused the references')
        call assert_false(r%on_gpu() .or. r%refused(), 'auto: a refused device is the CPU route')
        call assert_char('CPU (mlx=auto: the device refused the references)', r%describe(), 'and says why')
        call r%new('yes', .true.)
        call r%look(.true., .true., .true., '')
        call r%fall_back('the device refused the references')
        call assert_true(r%refused() .and. .not. r%on_gpu(), 'yes: a refused device stops the owner')
        call r%new('yes', .true.)
        call r%no_gpu_form('this pass')
        call assert_false(r%on_gpu() .or. r%refused() .or. r%needs_look(), 'yes: a step without a GPU form runs on the CPU')
        call assert_char('CPU (mlx=yes: this pass has no GPU route)', r%describe(), 'and says so')
        call r%kill
    end subroutine test_fall_back_and_no_form

end module simple_compute_route_tester
