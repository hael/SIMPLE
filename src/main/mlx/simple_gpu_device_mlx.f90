!@descr: gpu_device through mlx-fortran: MLX's device inquiries and the GPU's usability check; stubs without USE_MLX
! The usability check is mlx-fortran's gpu_usable (its doc/how2s/how2use_from_simple.md): four checked calls,
! none of which can stop the process.
submodule (simple_gpu_device) simple_gpu_device_mlx
#ifdef USE_MLX
use, intrinsic :: iso_fortran_env, only: real32
use mlxf, only: mlx_array, mlx_to, mlx_last_error, mlx_metal_is_available, mlx_cuda_is_available, &
                mlx_device_count, mlx_set_default_device, mlx_default_device, mlx_device_info_string, &
                mlx_device_info_size, mlx_from_checked, mlx_custom_kernel, mlx_custom_kernel_spec, matmul, &
                MLX_DEVICES, mlxf_build_description, mlxf_runtime_description
#endif
implicit none

contains

    module logical function gpu_support_built()
#ifdef USE_MLX
        gpu_support_built = .true.
#else
        gpu_support_built = .false.
#endif
    end function gpu_support_built

    module subroutine probe( self )
        class(gpu_device), intent(inout) :: self
#ifdef USE_MLX
        integer :: gpu
        gpu = MLX_DEVICES%gpu
        self%library = mlxf_build_description()
        self%runtime = mlxf_runtime_description()
        if( mlx_metal_is_available() )then
            self%backend = 'Metal'
        else if( mlx_cuda_is_available() )then
            self%backend = 'CUDA'
        else
            self%backend = 'CPU only'
        endif
        self%ndevices     = mlx_device_count(gpu)
        self%name         = ''
        self%architecture = ''
        if( self%ndevices > 0 )then
            self%name              = mlx_device_info_string(gpu, 'device_name')
            self%architecture      = mlx_device_info_string(gpu, 'architecture')
            self%memory_size       = mlx_device_info_size(gpu, 'memory_size')
            self%max_buffer_length = mlx_device_info_size(gpu, 'max_buffer_length')
            self%max_working_set   = mlx_device_info_size(gpu, 'max_recommended_working_set_size')
        endif
        call gpu_usable(self%usable, self%kernels, self%why)
#else
        self%backend      = 'none'
        self%name         = ''
        self%architecture = ''
        self%library      = ''
        self%runtime      = ''
        self%why          = 'built without MLX'
#endif
    end subroutine probe

#ifdef USE_MLX
    ! whether this process can use the GPU, and whether its driver compiles and runs a custom kernel; why says
    ! what failed. The default device is left as it was
    subroutine gpu_usable( usable, kernels, why )
        logical,                       intent(out) :: usable, kernels
        character(len=:), allocatable, intent(out) :: why
        type(mlx_array), allocatable :: outs(:)
        type(mlx_custom_kernel_spec) :: spec
        type(mlx_custom_kernel)      :: k
        type(mlx_array)              :: m, c
        real(real32)                 :: h(2,2), r(2,2)
        integer                      :: st, previous
        usable  = .false.
        kernels = .false.
        why     = ''
        ! without a GPU device a Metal or CUDA build of MLX cannot allocate at all, so this is asked first
        if( mlx_device_count(MLX_DEVICES%gpu) <= 0 )then
            why = 'no GPU device opens in this session'
            return
        endif
        previous = mlx_default_device()
        call mlx_set_default_device(MLX_DEVICES%gpu, status=st)
        if( st /= 0 )then
            why = 'the GPU cannot be selected: '//mlx_last_error()
            return
        endif
        h = reshape([1., 2., 3., 4.], [2,2])
        call mlx_from_checked(h, m, st)
        if( st == 0 )then
            c = matmul(m, m)
            call mlx_to(r, c, status=st)
        endif
        if( st /= 0 )then
            why = 'the GPU cannot allocate or evaluate: '//mlx_last_error()
        else if( .not. all(abs(r - matmul(h, h)) <= 1.e-5) )then
            why = 'the GPU evaluates a small product wrongly'
        endif
        if( len(why) > 0 )then
            call mlx_set_default_device(previous, status=st)
            return
        endif
        usable = .true.
        ! one thread an element: out = inp + 1; the source is compiled at the first evaluation
        spec%name          = 'simple_gpu_usable_probe'
        spec%input_names   = ['inp']
        spec%output_names  = ['out']
        spec%source        = 'uint elem = thread_position_in_grid.x;'//new_line('a')//'out[elem] = inp[elem] + 1.0f;'
        spec%cuda_source   = 'int elem = blockIdx.x * blockDim.x + threadIdx.x;'//new_line('a')// &
                             'if (elem >= 4) return;'//new_line('a')//'out[elem] = inp[elem] + 1.0f;'
        spec%grid          = [4, 1, 1]
        spec%threadgroup   = [4, 1, 1]
        spec%output_shapes = [2, 2]
        call k%new(spec, status=st)
        if( st == 0 ) call k%apply([m], outs, status=st)
        if( st == 0 ) call mlx_to(r, outs(1), status=st)
        if( st /= 0 )then
            why = 'the GPU does not compile or run a custom kernel: '//mlx_last_error()
        else if( .not. all(abs(r - (h + 1.)) <= 1.e-6) )then
            why = 'the GPU runs a custom kernel wrongly'
        else
            kernels = .true.
        endif
        call mlx_set_default_device(previous, status=st)
    end subroutine gpu_usable
#endif

end submodule simple_gpu_device_mlx
