!@descr: unit tests for the image class and the Fourier projector (simple_image, simple_projector)
! Expected values are closed forms or exact array operations written here; the image files are
! removed at the end.
! The padding tests pin the contract: in real space the padding of the in-place FFT buffer holds zeros.
module simple_image_tester
use, intrinsic :: ieee_exceptions, only: ieee_get_flag, ieee_set_flag, ieee_divide_by_zero
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
use, intrinsic :: iso_c_binding,   only: c_ptr, c_f_pointer, c_size_t, c_float, c_float_complex
use simple_test_utils
use simple_test_image_fixture, only: draw_square
use simple_defs
use simple_linalg,         only: hyp
use simple_string,         only: string
use simple_string_utils,   only: int2str
use simple_syslib,         only: del_file
use simple_image,          only: image, unmemoize_mask_coords
use simple_projector,      only: projector
use simple_ori,            only: ori
use simple_forked_process, only: forked_process, FORK_STATUS_FAILED
use simple_cmdline,        only: cmdline
use simple_math_ft,        only: fdim
use simple_fftw3,          only: fftwf_alloc_complex, fftwf_free, fftwf_plan_dft_r2c_3d, fftwf_execute_dft_r2c,&
    &fftwf_destroy_plan, FFTW_ESTIMATE
implicit none
private
public :: run_all_image_tests

! a CTF application to an image of another box (what=1) or sampling (what=2) than the memoised Fourier maps,
! which must stop
type, extends(forked_process) :: ctf_box_mismatch
    integer :: what = 1
  contains
    procedure :: execute => apply_ctf_other_box
end type ctf_box_mismatch

integer,          parameter :: BOX      = 64
real,             parameter :: SMPD     = 1.0
character(len=*), parameter :: STK_SPI  = 'tmp_image_tester_squares.spi'
character(len=*), parameter :: STK_MRC  = 'tmp_image_tester_squares.mrc'
character(len=*), parameter :: STK_SPI2 = 'tmp_image_tester_squares_converted.spi'
character(len=*), parameter :: STK_MRC2 = 'tmp_image_tester_squares_converted.mrc'
character(len=*), parameter :: VOL_SPI  = 'tmp_image_tester_cube.spi'
character(len=*), parameter :: VOL_MRC  = 'tmp_image_tester_cube.mrc'
! the padding tests: two 2D and two 3D boxes, even (two padding rows) and odd (one padding row)
integer,          parameter :: NPAD2D               = 2, NPAD3D = 2
integer,          parameter :: PAD_DIMS2D(3,NPAD2D) = reshape([64,64,1, 63,63,1],     [3,NPAD2D])
integer,          parameter :: PAD_DIMS3D(3,NPAD3D) = reshape([24,24,24, 23,23,23], [3,NPAD3D])

contains

    subroutine run_all_image_tests()
        write(*,'(A)') '**** running all image tests ****'
        call test_construct_and_access()
        call test_conical_fsc_reference()
        call test_copy_and_inplace_threading()
        call test_checkups_and_stats()
        call test_fft_roundtrip_and_nyquist()
        call test_volume_transform_teams()
        call test_keyed_image_phase()
        call test_bandpass()
        call test_apply_filter()
        call test_dose_weighing_modes()
        call test_frame_bfactor_weights()
        call test_power_spectrum()
        call test_shifts()
        call test_fcorr_shift_cutoff()
        call test_flip()
        call test_acf()
        call test_rotations_and_roavg()
        call test_masscen()
        call test_corr()
        call test_win2arr_rad()
        call test_file_roundtrip()
        call test_file_roundtrip_sizes()
        call test_fproject()
        call test_padding_query()
        call test_padding_after_transforms()
        call test_padding_after_entering_real_space()
        call test_padding_after_arithmetic()
        call test_padding_after_binary_ops()
        call test_padding_after_pad_and_collage()
        call test_rmat_ptr_is_box()
        call test_odd_box_shift_constant()
        call test_ctf_maps_box_check()
    end subroutine run_all_image_tests

    subroutine test_keyed_image_phase()
        use simple_rnd, only: rnd_key, rnd_scope, RND_PROG_FSC, RND_PASS_DIAG
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads, omp_get_num_threads, &
        !$     omp_get_dynamic, omp_set_dynamic
        class(image), allocatable :: a,b,c,legacy,source
        complex,      pointer     :: pixels(:,:,:)
        complex,      allocatable :: original(:,:,:),first(:,:,:)
        real,         pointer     :: real_pixels(:,:,:)
        integer,      parameter   :: FIXED_SEED=20261124, TEST_THREADS=3
        type(rnd_key) :: key
        logical       :: previous_dynamic
        complex       :: low
        real          :: amplitude
        integer       :: address(3),previous,actual
        write(*,'(A)') 'test_keyed_image_phase'
        previous_dynamic=.false.
        !$ previous_dynamic=omp_get_dynamic()
        !$ call omp_set_dynamic(.false.)
        allocate(a,b,c,legacy,source)
        call source%new([48,48,48],1.,wthreads=.false.)
        call source%get_rmat_ptr(real_pixels)
        ! An impulse supplies nonzero Fourier amplitude above and below the onset.
        real_pixels=0.
        real_pixels(25,25,25)=1.
        call a%copy(source)
        call a%fft
        call a%get_cmat_ptr(pixels)
        original=pixels
        amplitude=maxval(abs(original))
        address=a%comp_addr_phys([1,1,1])
        low=pixels(address(1),address(2),address(3))
        key%seed=offset_seed(FIXED_SEED)
        key%scope=rnd_scope(RND_PROG_FSC,RND_PASS_DIAG)
        key%reference=1
        key%family=1
        previous=1
        !$ previous=omp_get_max_threads()
        !$ call omp_set_num_threads(1)
        call a%phase_rand(8.,key)
        call a%get_cmat_ptr(pixels)
        first=pixels
        call assert_real(0.,maxval(abs(abs(first)-abs(original)))/amplitude,2.e-6, &
            'keyed phases preserve Fourier amplitudes')
        call assert_real(0.,abs(pixels(address(1),address(2),address(3))-low),0., &
            'keyed phases preserve coefficients below randomization onset')
        call b%copy(source)
        call b%fft
        !$ call omp_set_num_threads(TEST_THREADS)
        actual=1
        !$omp parallel default(shared) num_threads(TEST_THREADS)
        !$omp single
        !$ actual=omp_get_num_threads()
        !$omp end single
        !$omp end parallel
        !$ call assert_int(TEST_THREADS,actual,'keyed image phases exercise the requested OpenMP team')
        call b%phase_rand(8.,key)
        call b%get_cmat_ptr(pixels)
        call assert_real(0.,maxval(abs(pixels-first))/amplitude,2.e-6, &
            'same-key Fourier coefficients ignore thread count')
        call c%copy(source)
        call c%fft
        key%family=2
        call c%phase_rand(8.,key)
        call c%get_cmat_ptr(pixels)
        call assert_true(maxval(abs(pixels-first))/amplitude>1.e-4,'half identities select distinct phase realizations')
        key%family=1
        key%seed=offset_seed(FIXED_SEED+1)
        call c%kill
        call c%copy(source)
        call c%fft
        call c%phase_rand(8.,key)
        call c%get_cmat_ptr(pixels)
        call assert_true(maxval(abs(pixels-first))/amplitude>1.e-4,'different phase keys select distinct realizations')
        ! The existing no-key caller keeps its serial intrinsic-RNG behavior.
        !$ call omp_set_num_threads(1)
        call legacy%copy(source)
        call legacy%fft
        call set_fixed_seed(FIXED_SEED,propagate=.true.)
        call legacy%phase_rand(8.)
        call legacy%get_cmat_ptr(pixels)
        first=pixels
        call b%kill
        call b%copy(source)
        call b%fft
        call set_fixed_seed(FIXED_SEED,propagate=.true.)
        call b%phase_rand(8.)
        call b%get_cmat_ptr(pixels)
        call assert_real(0.,maxval(abs(pixels-first)),0.,'legacy no-key serial phase randomization remains repeatable')
        call a%kill
        call b%kill
        call c%kill
        call legacy%kill
        call source%kill
        deallocate(a,b,c,legacy,source)
        !$ call omp_set_num_threads(previous)
        !$ call omp_set_dynamic(previous_dynamic)
        call fix_test_seed()
    end subroutine test_keyed_image_phase

    ! the shift constant is 2 pi/n for an odd dimension too: a shift by the box length is the identity
    subroutine test_odd_box_shift_constant()
        type(image) :: img
        real        :: shc(3)
        complex     :: ph
        integer     :: h
        logical     :: l_identity
        write(*,'(A)') 'test_odd_box_shift_constant'
        call img%new([65,64,1], SMPD, wthreads=.false.)
        shc = img%get_shconst()
        call assert_real(TWOPI/65., shc(1), 1.e-7, 'the shift constant of an odd dimension is 2 pi/n')
        call assert_real(TWOPI/64., shc(2), 1.e-7, 'the shift constant of an even dimension is 2 pi/n')
        l_identity = .true.
        do h = 1, 32
            ph = img%oshift([real(h),0.,0.], [65.,0.,0.])
            if( abs(ph - cmplx(1.,0.)) > 1.e-3 ) l_identity = .false.
        end do
        call assert_true(l_identity, 'a shift by the box length is the identity on an odd box')
        call img%kill
    end subroutine test_odd_box_shift_constant

    ! apply_ctf reads Fourier maps memoised for the image's box: another box stops (in a child)
    subroutine test_ctf_maps_box_check()
        use simple_memoize_ft_maps, only: memoize_ft_maps, forget_ft_maps
        type(ctf_box_mismatch) :: child
        write(*,'(A)') 'test_ctf_maps_box_check'
        call memoize_ft_maps([BOX,BOX,1], SMPD)
        call child%start(name=string('CTF_BOX_MISMATCH'))
        call child%await_final_status()
        call assert_int(FORK_STATUS_FAILED, child%status(), 'apply_ctf on another box than the memoised maps stops')
        call assert_int(1, child%get_exit_code(), 'apply_ctf stops by its check')
        call child%destroy
        child%what = 2
        call child%start(name=string('CTF_SMPD_MISMATCH'))
        call child%await_final_status()
        call assert_int(FORK_STATUS_FAILED, child%status(), 'apply_ctf at another sampling than the memoised maps stops')
        call assert_int(1, child%get_exit_code(), 'apply_ctf stops by its sampling check')
        call child%destroy
        call forget_ft_maps
    end subroutine test_ctf_maps_box_check

    subroutine apply_ctf_other_box( self, cline )
        use simple_ctf,       only: ctf
        use simple_type_defs, only: ctfparams
        class(ctf_box_mismatch), intent(inout) :: self
        class(cmdline),          intent(inout) :: cline
        type(image)     :: img
        type(ctf)       :: tfun
        type(ctfparams) :: ctfparms
        if( self%what == 1 )then
            call img%new([BOX+32,BOX+32,1], SMPD, wthreads=.false.)
        else
            call img%new([BOX,BOX,1], 2.*SMPD, wthreads=.false.)
        endif
        call img%zero_and_flag_ft
        tfun = ctf(SMPD, 300., 2.7, 0.1)
        ctfparms%smpd    = SMPD
        ctfparms%kv      = 300.
        ctfparms%cs      = 2.7
        ctfparms%fraca   = 0.1
        ctfparms%dfx     = 2.
        ctfparms%dfy     = 2.
        ctfparms%angast  = 0.
        ctfparms%phshift = 0.
        call img%apply_ctf(tfun, 'ctf', ctfparms)
    end subroutine apply_ctf_other_box

    !---------------- construction and access ----------------

    subroutine test_construct_and_access()
        integer, parameter :: B3 = 24
        type(image) :: img, vol
        integer     :: i, j, k, cnt
        logical     :: ok2, ok3
        write(*,'(A)') 'test_construct_and_access'
        call img%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call vol%new([B3,B3,B3], SMPD, wthreads=.false.)
        call assert_true(img%exists(), 'a new 2D image exists')
        call assert_true(vol%exists(), 'a new 3D image exists')
        ok2 = .true.
        ok3 = .true.
        cnt = 0
        do i = 1,BOX
            do j = 1,BOX
                cnt = cnt + 1
                call img%set([i,j,1], real(cnt))
                if( img%get([i,j,1]) /= real(cnt) ) ok2 = .false.
            end do
        end do
        cnt = 0
        do i = 1,B3
            do j = 1,B3
                do k = 1,B3
                    cnt = cnt + 1
                    call vol%set([i,j,k], real(cnt))
                    if( vol%get([i,j,k]) /= real(cnt) ) ok3 = .false.
                end do
            end do
        end do
        call assert_true(ok2, 'set/get round trip of every pixel of a 2D image')
        call assert_true(ok3, 'set/get round trip of every voxel of a 3D image')
        call assert_real(real(BOX*BOX), maxval(img%get_rmat()), 0., 'get_rmat returns what set wrote')
        call img%kill
        call vol%kill
        call assert_false(img%exists(), 'a killed 2D image does not exist')
        call assert_false(vol%exists(), 'a killed 3D image does not exist')
    end subroutine test_construct_and_access

    ! Copying clones the source policy; fast copies and in-place replacements keep the receiver policy.
    subroutine test_copy_and_inplace_threading()
        integer, parameter   :: COPY_DIMS(3)    = [8,6,1]
        logical, parameter   :: THREAD_MODES(2) = [.false., .true.]
        real,    allocatable :: input(:,:,:), output(:,:,:)
        complex, allocatable :: source_ft(:,:,:), dest_ft(:,:,:)
        type(image) :: threaded, serial, dest, assigned, padded, filtered, upsampled
        integer     :: i, imode, nthr_saved
        write(*,'(A)') 'test_copy_and_inplace_threading'
        nthr_saved = nthr_glob
        nthr_glob  = 2
        input = reshape([(real(i), i=1,product(COPY_DIMS))], COPY_DIMS)
        call threaded%new(COPY_DIMS, SMPD, wthreads=.true.)
        call threaded%set_rmat(input, .false.)
        call serial%new(COPY_DIMS, SMPD, wthreads=.false.)
        call serial%set_rmat(input + 100., .false.)

        call dest%new(COPY_DIMS, SMPD, wthreads=.false.)
        call dest%copy(threaded)
        call assert_true(all(dest%get_rmat() == input), 'copy clones real-space data from a threaded source')
        call dest%new(COPY_DIMS, SMPD, wthreads=.true.)
        call dest%copy(serial)
        call assert_true(all(dest%get_rmat() == input + 100.), 'copy clones real-space data from a serial source')

        call assigned%new(COPY_DIMS, SMPD, wthreads=.false.)
        assigned = threaded
        call assert_true(all(assigned%get_rmat() == input), 'defined assignment clones the source data')
        call assigned%new(COPY_DIMS, SMPD, wthreads=.true.)
        assigned = serial

        call dest%new(COPY_DIMS, SMPD, wthreads=.false.)
        call dest%copy_fast(threaded)
        call assert_true(all(dest%get_rmat() == input), 'copy_fast copies real-space data')
        call threaded%fft
        call dest%copy_fast(threaded)
        source_ft = threaded%get_cmat()
        dest_ft   = dest%get_cmat()
        call assert_true(dest%is_ft(), 'copy_fast copies the Fourier-state flag')
        call assert_true(all(dest_ft == source_ft), 'copy_fast copies Fourier-space data')
        call dest%new(COPY_DIMS, SMPD, wthreads=.true.)
        call dest%copy_fast(serial)
        call assert_true(all(dest%get_rmat() == input + 100.), 'copy_fast copies into a threaded destination')

        do imode = 1,size(THREAD_MODES)
            input = reshape([(real(i), i=1,16)], [4,4,1])
            call padded%new([4,4,1], SMPD, wthreads=THREAD_MODES(imode))
            call padded%set_rmat(input, .false.)
            call padded%pad_mirr([6,6,1])
            output = padded%get_rmat()
            call assert_true(all(output(2:5,2:5,1) == input(:,:,1)), 'pad_mirr keeps the source pixels centred')
            call padded%kill

            input = 3.
            call filtered%new([4,4,1], SMPD, wthreads=THREAD_MODES(imode))
            call filtered%set_rmat(input, .false.)
            call filtered%real_space_filter(1, 'average')
            call assert_true(all(abs(filtered%get_rmat() - 3.) < 1.e-6), &
                &'an average real-space filter keeps a constant image')
            call filtered%kill

            input = 2.
            call upsampled%new([4,4,1], SMPD, wthreads=THREAD_MODES(imode))
            call upsampled%set_rmat(input, .false.)
            call upsampled%upsample_square_background([8,8])
            call assert_true(all(upsampled%get_ldim() == [8,8,1]), 'upsample_square_background changes the dimensions')
            call assert_real(2. * SMPD, upsampled%get_smpd(), 0., 'upsample_square_background changes the sampling')
            call assert_true(all(abs(upsampled%get_rmat() - 0.5) < 1.e-6), &
                &'upsample_square_background scales a constant image by the area ratio')
            call upsampled%kill
        enddo

        call threaded%kill
        call serial%kill
        call dest%kill
        call assigned%kill
        nthr_glob = nthr_saved
    end subroutine test_copy_and_inplace_threading

    !---------------- dimension checks and statistics ----------------

    ! foreground statistics of N(5,15) noise inside a disc of radius 40: about 5000 pixels, so the
    ! mean and median are within 1 of 5 and the standard deviation within 1 of 15 (5 standard errors)
    subroutine test_checkups_and_stats()
        integer, parameter :: BOXS = 100
        type(image) :: img, img2, rect
        real        :: ave, sdev, maxv, minv, med
        write(*,'(A)') 'test_checkups_and_stats'
        call img%new([BOXS,BOXS,1], SMPD, wthreads=.false.)
        call img2%copy(img)
        call rect%new([BOXS,BOXS-20,1], SMPD, wthreads=.false.)
        call assert_true(img%even_dims(),          'a 100x100 image has even dimensions')
        call assert_true(img%square_dims(),        'a 100x100 image is square')
        call assert_false(rect%square_dims(),      'a 100x80 image is not square')
        call assert_true(img .eqdims. img2,        'a copy has the same dimensions')
        call assert_false(img .eqdims. rect,       'a 100x80 image differs in dimensions')
        call assert_true(img%is_2d(),              'a single-slice image is 2D')
        call assert_false(img%is_3d(),             'a single-slice image is not 3D')
        call set_fixed_seed(20260925)
        call img%gauran(5., 15.)
        call img%stats('foreground', ave, sdev, maxv, minv, 40., med)
        call assert_real(5.,  ave,  1., 'foreground mean of N(5,15) noise')
        call assert_real(15., sdev, 1., 'foreground standard deviation of N(5,15) noise')
        call assert_real(5.,  med,  1., 'foreground median of N(5,15) noise')
        call assert_true(maxv >= ave .and. minv <= ave, 'foreground extremes bracket the mean')
        call img%kill
        call img2%kill
        call rect%kill
    end subroutine test_checkups_and_stats

    !---------------- FFT round trip, Nyquist ----------------

    subroutine test_fft_roundtrip_and_nyquist()
        real, allocatable :: before(:,:,:), after(:,:,:)
        type(image) :: img, odd
        write(*,'(A)') 'test_fft_roundtrip_and_nyquist'
        call img%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call odd%new([BOX-1,BOX-1,1], SMPD, wthreads=.false.)
        call assert_int(BOX/2,     img%get_nyq(), 'get_nyq of an even box is box/2')
        call assert_int(31,        odd%get_nyq(), 'get_nyq of an odd box (63) is 31')
        call set_fixed_seed(20260925)
        call img%gauran(0., 1.)
        before = img%get_rmat()
        call img%fft
        call img%ifft
        after = img%get_rmat()
        call assert_true(maxval(abs(after - before)) < 1.e-5 * maxval(abs(before)), 'fft followed by ifft returns the image')
        call img%kill
        call odd%kill
    end subroutine test_fft_roundtrip_and_nyquist

    ! A volume's transforms run as its planes' and z-lines' plans on its team: the same bits on teams of one to three,
    ! forward and back, and the forward one FFTW's transform of the whole volume to float rounding. Boxes whose rows of
    ! the half transform are odd (24, 25) and even (26) in length, the odd box forward only, as ifft takes even boxes;
    ! and a box of 150 on sixteen threads, where FFTW's estimated threaded plan of the whole volume changes the bits
    subroutine test_volume_transform_teams()
        !$ use omp_lib, only: omp_get_dynamic, omp_set_dynamic
        integer,                       parameter   :: NBOX = 4, BOXES(NBOX) = [24, 26, 25, 150], NTEAM = 3
        complex(kind=c_float_complex), pointer     :: cref(:,:,:)
        real(kind=c_float),            pointer     :: rref(:,:,:)
        real,                          allocatable :: input(:,:,:), back(:,:,:), back1(:,:,:)
        complex,                       allocatable :: ft(:,:,:), ft1(:,:,:)
        type(image) :: vol
        type(c_ptr) :: buf, plan
        real        :: scale
        integer     :: ib, n, iteam, nthr_team, i, j, k
        logical     :: previous_dynamic
        write(*,'(A)') 'test_volume_transform_teams'
        previous_dynamic = .false.
        !$ previous_dynamic = omp_get_dynamic()
        !$ call omp_set_dynamic(.false.)
        do ib = 1, NBOX
            n = BOXES(ib)
            allocate(input(n,n,n))
            do k = 1, n
                do j = 1, n
                    do i = 1, n
                        input(i,j,k) = sin(0.37 * real(i) + 0.11 * real(j * j)) + cos(0.23 * real(k * i)) + 0.01 * real(j - k)
                    end do
                end do
            end do
            do iteam = 1, NTEAM
                if( n > 100 .and. iteam == 2 ) cycle
                nthr_team = iteam
                if( n > 100 .and. iteam > 1 ) nthr_team = 16
                call vol%new([n,n,n], SMPD, wthreads=nthr_team > 1, fft_nthreads=nthr_team)
                call vol%set_rmat(input, .false.)
                call vol%fft_noshift
                ft = vol%get_cmat()
                if( iteam == 1 )then
                    ft1 = ft
                else
                    call assert_true(all(ft == ft1), 'box '//int2str(n)//': the forward transform''s bits on a team of '//&
                        &int2str(nthr_team)//' are those of one thread')
                endif
                if( mod(n, 2) == 0 )then
                    call vol%set_rmat(input, .false.)
                    call vol%fft
                    call vol%ifft
                    back = vol%get_rmat()
                    if( iteam == 1 )then
                        back1 = back
                        call assert_true(maxval(abs(back1 - input)) < 1.e-5 * maxval(abs(input)), &
                            &'box '//int2str(n)//': fft followed by ifft returns the volume')
                    else
                        call assert_true(all(back == back1), 'box '//int2str(n)//': the round trip''s bits on a team of '//&
                            &int2str(nthr_team)//' are those of one thread')
                    endif
                endif
                call vol%kill
            end do
            ! FFTW's plan of the whole volume, the reference
            buf = fftwf_alloc_complex(int(fdim(n) * n * n, c_size_t))
            call c_f_pointer(buf, cref, [fdim(n), n, n])
            call c_f_pointer(buf, rref, [2 * fdim(n), n, n])
            rref = 0.
            rref(1:n,:,:) = input
            plan = fftwf_plan_dft_r2c_3d(n, n, n, rref, cref, FFTW_ESTIMATE)
            call fftwf_execute_dft_r2c(plan, rref, cref)
            scale = real(n)**3
            call assert_true(maxval(abs(cref / scale - ft1)) <= 1.e-5 * maxval(abs(cref / scale)), &
                &'box '//int2str(n)//': the forward transform is FFTW''s of the whole volume')
            call fftwf_destroy_plan(plan)
            call fftwf_free(buf)
            deallocate(input)
        end do
        !$ call omp_set_dynamic(previous_dynamic)
    end subroutine test_volume_transform_teams

    !---------------- band-pass ----------------

    ! a flat spectrum (every component 1) through bp: the low-pass zeroes every component beyond
    ! its shell and keeps every one below the cosine edge, the high-pass the reverse; a limit of 0
    ! switches its side off without a division by zero in get_find(0.)
    subroutine test_bandpass()
        real, parameter :: LP = 4., HP = 8., WIDTH = 10.
        type(image) :: img
        logical     :: flag
        integer     :: lpf, hpf
        write(*,'(A)') 'test_bandpass'
        call img%new([BOX,BOX,1], SMPD, wthreads=.false.)
        lpf = img%get_find(LP)
        hpf = img%get_find(HP)
        call flat_spectrum(img)
        call ieee_set_flag(ieee_divide_by_zero, .false.)
        call img%bp(0., LP)
        call ieee_get_flag(ieee_divide_by_zero, flag)
        call assert_false(flag, 'bp(0., lp) raises no IEEE division by zero')
        call assert_true(band_equals(img, real(lpf) + 0.5, 1.e6, 0.), 'low-pass: every component beyond the limit is zero')
        call assert_true(band_equals(img, 0., real(lpf) - WIDTH - 0.5, 1.), 'low-pass: every component below the edge is kept')
        call flat_spectrum(img)
        call ieee_set_flag(ieee_divide_by_zero, .false.)
        call img%bp(HP, 0.)
        call ieee_get_flag(ieee_divide_by_zero, flag)
        call assert_false(flag, 'bp(hp, 0.) raises no IEEE division by zero')
        call assert_true(band_equals(img, 0., real(hpf) - 0.5, 0.), 'high-pass: every component below the limit is zero')
        call assert_true(band_equals(img, real(hpf) + WIDTH + 0.5, 1.e6, 1.), 'high-pass: every component beyond the edge is kept')
        call ieee_set_flag(ieee_divide_by_zero, .false.)
        call img%kill
    end subroutine test_bandpass

    !---------------- apply_filter ----------------

    ! every component 1, filtered by 1/shell: DC stays 1, shell s becomes 1/s, beyond the filter 0
    subroutine test_apply_filter()
        integer, parameter   :: B3 = 32
        real,    allocatable :: filter(:)
        type(image) :: vol
        integer     :: h, k, l, sh, sz, lims(3,2), phys(3)
        complex     :: expected
        logical     :: ok
        write(*,'(A)') 'test_apply_filter'
        call vol%new([B3,B3,B3], SMPD, wthreads=.false.)
        call vol%set_ft(.true.)
        call vol%set_cmat(cmplx(1.,0.))
        sz = vol%get_filtsz()
        allocate(filter(sz))
        do sh = 1,sz
            filter(sh) = 1. / real(sh)
        end do
        call vol%apply_filter(filter)
        lims = vol%loop_lims(2)
        ok = .true.
        do h = lims(1,1),lims(1,2)
            do k = lims(2,1),lims(2,2)
                do l = lims(3,1),lims(3,2)
                    sh   = nint(hyp(h,k,l))
                    phys = vol%comp_addr_phys(h,k,l)
                    if( sh == 0 )then
                        expected = cmplx(1.,0.)
                    else if( sh > sz )then
                        expected = cmplx(0.,0.)
                    else
                        expected = cmplx(filter(sh),0.)
                    endif
                    if( abs(vol%get_cmat_at(phys(1),phys(2),phys(3)) - expected) > 1.e-6 ) ok = .false.
                end do
            end do
        end do
        call assert_true(ok, 'apply_filter scales every component by the filter of its shell')
        call vol%kill
    end subroutine test_apply_filter

    ! Closed-form weights pin the legacy GG branch and the normalized CryoSPARC curve.
    subroutine test_dose_weighing_modes()
        integer,          parameter :: NFRAMES                  = 5
        integer,          parameter :: NVOLTAGES                = 3
        integer,          parameter :: LDIM(3)                  = [8,6,1]
        integer,          parameter :: FRANGE(2)                = [2,4]
        real,             parameter :: PIXEL_SIZE               = 1.25
        real,             parameter :: TOTAL_DOSE               = 25.
        real,             parameter :: VOLTAGES(NVOLTAGES)      = [100.,200.,300.]
        character(len=2), parameter :: CS_MODES(NVOLTAGES)      = ['CS','cs','CS']
        real(dp),         parameter :: DOSE_DIVISORS(NVOLTAGES) = [0.64d0,0.8d0,1.0d0]
        real(dp),         parameter :: A                        = 0.245d0, B = -1.665d0, C = 2.81d0
        complex,          parameter :: BASE = cmplx(1.25,-0.75)
        type(image) :: gg_upper(NFRAMES,NVOLTAGES), gg_lower(NFRAMES,NVOLTAGES)
        type(image) :: cs(NFRAMES,NVOLTAGES)
        real(dp)    :: s, freq, twoNe, critical_exposure, dose_per_frame
        real(dp)    :: r_gg, r_cs, gg_sumsq, cs_sum, expected_gg, expected_cs
        real        :: max_gg_error, max_gg_case_error, max_gg_norm_error
        real        :: max_cs_error, max_cs_norm_error, actual_gg_sumsq, actual_cs_sum
        integer     :: array_shape(3), hphys, kphys, h, k, iframe, ivoltage, j
        integer     :: ldimx_half, ldimy_half, nsel
        complex     :: actual_gg, actual_gg_lower, actual_cs
        write(*,'(A)') 'test_dose_weighing_modes'
        do ivoltage = 1,NVOLTAGES
            do iframe = 1,NFRAMES
                call gg_upper(iframe,ivoltage)%new(LDIM, PIXEL_SIZE, wthreads=.false.)
                call gg_lower(iframe,ivoltage)%new(LDIM, PIXEL_SIZE, wthreads=.false.)
                call cs(iframe,ivoltage)%new(LDIM, PIXEL_SIZE, wthreads=.false.)
                call gg_upper(iframe,ivoltage)%set_cmat(BASE)
                call gg_lower(iframe,ivoltage)%set_cmat(BASE)
                call cs(iframe,ivoltage)%set_cmat(BASE)
            enddo
            call gg_upper(1,ivoltage)%apply_dose_weighing(NFRAMES, gg_upper(:,ivoltage), FRANGE, &
                &TOTAL_DOSE, VOLTAGES(ivoltage), mode='GG')
            call gg_lower(1,ivoltage)%apply_dose_weighing(NFRAMES, gg_lower(:,ivoltage), FRANGE, &
                &TOTAL_DOSE, VOLTAGES(ivoltage), mode='gg')
            call cs(1,ivoltage)%apply_dose_weighing(NFRAMES, cs(:,ivoltage), FRANGE, &
                &TOTAL_DOSE, VOLTAGES(ivoltage), mode=CS_MODES(ivoltage))
        enddo
        array_shape      = gg_upper(1,1)%get_array_shape()
        ldimx_half       = LDIM(1) / 2
        ldimy_half       = LDIM(2) / 2
        nsel             = FRANGE(2) - FRANGE(1) + 1
        max_gg_error      = 0.
        max_gg_case_error = 0.
        max_gg_norm_error = 0.
        max_cs_error      = 0.
        max_cs_norm_error = 0.
        do ivoltage = 1,NVOLTAGES
            dose_per_frame = real(TOTAL_DOSE,dp) / real(NFRAMES,dp) / DOSE_DIVISORS(ivoltage)
            do kphys = 1,array_shape(2)
                k = kphys - 1 - merge(LDIM(2), 0, kphys - 1 > ldimy_half)
                do hphys = 1,array_shape(1)
                    h = hphys - 1 - merge(LDIM(1), 0, hphys - 1 > ldimx_half)
                    freq = sqrt((real(h,dp)/(real(LDIM(1),dp)*real(PIXEL_SIZE,dp)))**2 + &
                        &(real(k,dp)/(real(LDIM(2),dp)*real(PIXEL_SIZE,dp)))**2)
                    if( h == 0 .and. k == 0 )then
                        r_gg = 1.0d0
                        r_cs = 1.0d0
                    else
                        s                 = freq * freq
                        twoNe             = 2.0d0 * (A * s**(0.5d0*B) + C)
                        r_gg              = exp(-dose_per_frame / twoNe)
                        critical_exposure = 0.67586d0 * freq**(-1.31489d0)
                        r_cs              = exp(-dose_per_frame / (2.0d0*critical_exposure))
                    endif
                    gg_sumsq = 0.0d0
                    cs_sum   = 0.0d0
                    do j = 0,nsel-1
                        gg_sumsq = gg_sumsq + r_gg**(2*j)
                        cs_sum   = cs_sum + r_cs**j
                    enddo
                    actual_gg_sumsq = 0.
                    actual_cs_sum   = 0.
                    do iframe = 1,NFRAMES
                        if( iframe < FRANGE(1) .or. iframe > FRANGE(2) )then
                            expected_gg = 1.0d0
                            expected_cs = 1.0d0
                        else
                            j = iframe - FRANGE(1)
                            expected_gg = r_gg**j / sqrt(gg_sumsq)
                            expected_cs = real(nsel,dp) * r_cs**j / cs_sum
                        endif
                        actual_gg       = gg_upper(iframe,ivoltage)%get_cmat_at(hphys,kphys,1)
                        actual_gg_lower = gg_lower(iframe,ivoltage)%get_cmat_at(hphys,kphys,1)
                        actual_cs       = cs(iframe,ivoltage)%get_cmat_at(hphys,kphys,1)
                        max_gg_error = max(max_gg_error, abs(actual_gg-BASE*real(expected_gg)))
                        max_gg_case_error = max(max_gg_case_error, abs(actual_gg-actual_gg_lower))
                        max_cs_error = max(max_cs_error, abs(actual_cs-BASE*real(expected_cs)))
                        if( iframe >= FRANGE(1) .and. iframe <= FRANGE(2) )then
                            actual_gg_sumsq = actual_gg_sumsq + real(actual_gg/BASE)**2
                            actual_cs_sum   = actual_cs_sum + real(actual_cs/BASE)
                        endif
                    enddo
                    max_gg_norm_error = max(max_gg_norm_error, abs(actual_gg_sumsq-1.))
                    max_cs_norm_error = max(max_cs_norm_error, abs(actual_cs_sum-real(nsel)))
                enddo
            enddo
        enddo
        call assert_real(0., max_gg_error, 2.e-6, 'GG dose weights preserve the legacy closed form')
        call assert_real(0., max_gg_case_error, 0., 'gg and GG select identical dose weights')
        call assert_real(0., max_gg_norm_error, 2.e-6, 'GG dose weights have unit squared sum')
        call assert_real(0., max_cs_error, 2.e-6, 'CS dose weights match the critical-exposure closed form')
        call assert_real(0., max_cs_norm_error, 2.e-6, 'CS dose weights have mean one')
        do ivoltage = 1,NVOLTAGES
            do iframe = 1,NFRAMES
                call gg_upper(iframe,ivoltage)%kill()
                call gg_lower(iframe,ivoltage)%kill()
                call cs(iframe,ivoltage)%kill()
            enddo
        enddo
    end subroutine test_dose_weighing_modes

    ! Per-frame contrast and B-factor weights in closed form on a rectangular frame; frames outside the range
    ! are untouched, and a thread team gives the serial result bit for bit.
    subroutine test_frame_bfactor_weights()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer,  parameter :: NFRAMES        = 5
        integer,  parameter :: LDIM(3)        = [10,6,1]
        integer,  parameter :: FRANGE(2)      = [2,4]
        real,     parameter :: PIXEL_SIZE     = 1.25
        real(dp), parameter :: CFRAC(NFRAMES) = [1.0_dp, 0.9_dp, 0.8_dp, 0.6_dp, 0.5_dp]
        real(dp), parameter :: BFRAC(NFRAMES) = [0._dp, 5._dp, 20._dp, 60._dp, 90._dp]
        complex,  parameter :: BASE           = cmplx(1.25,-0.75)
        type(image) :: serial(NFRAMES), team(NFRAMES)
        real(dp)    :: s, e(NFRAMES), sumsq, expected
        real        :: max_error, max_norm_error, max_team_diff, actual_sumsq
        integer     :: array_shape(3), hphys, kphys, h, k, iframe
        complex     :: actual
        !$ integer :: nthr_saved
        write(*,'(A)') 'test_frame_bfactor_weights'
        do iframe = 1,NFRAMES
            call serial(iframe)%new(LDIM, PIXEL_SIZE, wthreads=.false.)
            call team(iframe)%new(LDIM, PIXEL_SIZE, wthreads=.false.)
            call serial(iframe)%set_cmat(BASE)
            call team(iframe)%set_cmat(BASE)
        enddo
        !$ nthr_saved = omp_get_max_threads()
        !$ call omp_set_num_threads(1)
        call serial(1)%apply_frame_bfactor_weights(NFRAMES, serial, FRANGE, CFRAC, BFRAC)
        !$ call omp_set_num_threads(4)
        call team(1)%apply_frame_bfactor_weights(NFRAMES, team, FRANGE, CFRAC, BFRAC)
        !$ call omp_set_num_threads(nthr_saved)
        array_shape    = serial(1)%get_array_shape()
        max_error      = 0.
        max_norm_error = 0.
        max_team_diff  = 0.
        do kphys = 1,array_shape(2)
            k = kphys - 1 - merge(LDIM(2), 0, kphys - 1 > LDIM(2)/2)
            do hphys = 1,array_shape(1)
                h = hphys - 1 - merge(LDIM(1), 0, hphys - 1 > LDIM(1)/2)
                s = (real(h,dp)/(real(LDIM(1),dp)*real(PIXEL_SIZE,dp)))**2 + &
                    &(real(k,dp)/(real(LDIM(2),dp)*real(PIXEL_SIZE,dp)))**2
                e     = CFRAC * exp(-BFRAC * s / 4._dp)
                sumsq = sum(e(FRANGE(1):FRANGE(2))**2)
                actual_sumsq = 0.
                do iframe = 1,NFRAMES
                    expected = 1._dp
                    if( iframe >= FRANGE(1) .and. iframe <= FRANGE(2) ) expected = e(iframe) / sqrt(sumsq)
                    actual        = serial(iframe)%get_cmat_at(hphys,kphys,1)
                    max_error     = max(max_error, abs(actual - BASE*real(expected)))
                    max_team_diff = max(max_team_diff, abs(actual - team(iframe)%get_cmat_at(hphys,kphys,1)))
                    if( iframe >= FRANGE(1) .and. iframe <= FRANGE(2) ) actual_sumsq = actual_sumsq + real(actual/BASE)**2
                enddo
                max_norm_error = max(max_norm_error, abs(actual_sumsq - 1.))
            enddo
        enddo
        call assert_real(0., max_error, 2.e-6, 'frame B-factor weights match the closed form; outside frames untouched')
        call assert_real(0., max_norm_error, 2.e-6, 'frame B-factor weights have unit squared sum')
        call assert_real(0., max_team_diff, 0., 'frame B-factor weights of a thread team equal the serial ones')
        do iframe = 1,NFRAMES
            call serial(iframe)%kill()
            call team(iframe)%kill()
        enddo
    end subroutine test_frame_bfactor_weights

    !---------------- power spectrum ----------------

    ! a plane wave cos(2 pi K0 x / box) has its power in shell K0 only
    subroutine test_power_spectrum()
        integer, parameter   :: K0 = 5
        real,    allocatable :: rmat(:,:,:)
        type(image) :: img
        real        :: spec(BOX/2)
        integer     :: i
        write(*,'(A)') 'test_power_spectrum'
        call img%new([BOX,BOX,1], SMPD, wthreads=.false.)
        allocate(rmat(BOX,BOX,1))
        do i = 1,BOX
            rmat(i,:,1) = cos(TWOPI * real(K0 * (i - 1)) / real(BOX))
        end do
        call img%set_rmat(rmat, .false.)
        call img%fft
        call img%power_spectrum(spec)
        call assert_true(spec(K0) > 0.,                             'power spectrum: the plane-wave shell carries power')
        call assert_true(maxval(spec, mask=[(i /= K0, i=1,BOX/2)]) < 1.e-6 * spec(K0), &
            &'power spectrum: every other shell is empty')
        call img%kill
    end subroutine test_power_spectrum

    !---------------- shifts ----------------

    ! the in-place and out-of-place serial Fourier shifts agree with the general image%shift; an
    ! integer shift is an exact circular shift of the pixels
    subroutine test_shifts()
        real, parameter   :: SH(2) = [2.5, -1.25]
        real, allocatable :: r0(:,:,:), ra(:,:,:), rb(:,:,:), rc(:,:,:)
        type(image) :: orig, a, b, c
        real        :: err_plus, err_minus, amax
        write(*,'(A)') 'test_shifts'
        call smooth_noise(orig, 20260925)
        r0    = orig%get_rmat()
        amax = maxval(abs(r0))
        call a%copy(orig)
        call a%shift([SH(1), SH(2), 0.])
        ra = a%get_rmat()
        call b%copy(orig)
        call b%fft
        call b%shift2Dserial(SH)
        call b%ifft
        rb = b%get_rmat()
        call assert_true(maxval(abs(rb - ra)) < 1.e-4 * amax, 'shift2Dserial (in place) agrees with shift')
        call b%copy(orig)
        call b%fft
        call c%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call c%set_ft(.true.)
        call b%shift2Dserial(SH, c)
        call c%ifft
        rc = c%get_rmat()
        call assert_true(maxval(abs(rc - ra)) < 1.e-4 * amax, 'shift2Dserial (out of place) agrees with shift')
        ! integer shift: shift(s) gives out(x) = in(x + s), circularly, i.e. the content moves by -s
        call a%copy(orig)
        call a%shift([3., -5., 0.])
        ra = a%get_rmat()
        err_plus  = maxval(abs(ra(:,:,1) - cshift(cshift(r0(:,:,1), -3, dim=1),  5, dim=2)))
        err_minus = maxval(abs(ra(:,:,1) - cshift(cshift(r0(:,:,1),  3, dim=1), -5, dim=2)))
        write(logfhandle,'(A,2ES10.2)') 'integer shift, error against the content moved by +s and by -s: ', err_plus, err_minus
        call assert_true(err_minus < 1.e-4 * amax, 'shift by an integer s is the circular shift out(x) = in(x + s)')
        call orig%kill
        call a%kill
        call b%kill
        call c%kill
    end subroutine test_shifts

    ! A four-point Fourier series gives the peak samples (-4,2,0)*a, curvature -8*a
    ! and a parabolic offset of 1/4. Test below, at and above TINY on every 2D/3D axis.
    subroutine test_fcorr_shift_cutoff()
        class(image), allocatable :: corr, ref
        complex,      pointer     :: cmat(:,:,:)
        real,         pointer     :: rmat(:,:,:)
        real,         parameter   :: OFFSET_TOL = 1.e-6
        real              :: a, shift(3), expected, alpha, beta, gamma
        integer           :: ndim, axis, iscale, dims(3), cen(3), lo(3), hi(3), freq(3)
        character(len=48) :: label
        write(*,'(A)') 'test_fcorr_shift_cutoff'
        allocate(corr, ref)
        do ndim = 2, 3
            dims = [4,4,1]
            if( ndim == 3 ) dims(3) = 4
            cen = dims/2 + 1
            call corr%new(dims, SMPD, wthreads=.false.)
            call ref%new(dims, SMPD, wthreads=.false.)
            call ref%get_cmat_ptr(cmat)
            cmat = cmplx(1.,0.) ! centred impulse: multiplication leaves the series unchanged
            nullify(cmat)
            call ref%set_ft(.true.)
            do axis = 1, ndim
                do iscale = 1, 3
                    a = (TINY/8.) * 2.**(iscale-2)
                    call corr%get_cmat_ptr(cmat)
                    cmat = cmplx(0.,0.)
                    cmat(1,1,1) = cmplx(-a,0.)
                    freq = 1
                    freq(axis) = 2
                    cmat(freq(1),freq(2),freq(3)) = cmplx(a,-a)
                    freq(axis) = 3
                    cmat(freq(1),freq(2),freq(3)) = cmplx(a,0.)
                    if( axis /= 1 )then ! x stores only the Hermitian half; y/z need the negative frequency
                        freq(axis) = 4
                        cmat(freq(1),freq(2),freq(3)) = cmplx(a,a)
                    endif
                    nullify(cmat)
                    call corr%set_ft(.true.)
                    shift = 0.
                    if( ndim == 2 )then
                        call corr%fcorr_shift(ref, 1., shift(1:2), peak_interp=.true.)
                    else
                        call corr%fcorr_shift3D(ref, 1., shift, peak_interp=.true.)
                    endif
                    write(label,'(A,I1,A,I1,A,I1)') 'fcorr cutoff: dimensions=', ndim, ' axis=', axis, ' scale=', iscale
                    if( iscale == 2 )then
                        call corr%get_rmat_ptr(rmat)
                        lo = cen
                        hi = cen
                        lo(axis) = lo(axis)-1
                        hi(axis) = hi(axis)+1
                        alpha = rmat(lo(1),lo(2),lo(3))
                        beta  = rmat(cen(1),cen(2),cen(3))
                        gamma = rmat(hi(1),hi(2),hi(3))
                        call assert_real(TINY, abs(alpha+gamma-2.*beta), 0., trim(label)//' exact boundary')
                        nullify(rmat)
                    endif
                    expected = 0.
                    if( iscale == 3 ) expected = -0.25 ! shift uses the opposite sign to the peak position
                    call assert_real(expected, shift(axis), OFFSET_TOL, trim(label)//' shift')
                enddo
            enddo
            call corr%kill
            call ref%kill
        enddo
        deallocate(corr, ref)
    end subroutine test_fcorr_shift_cutoff

    !---------------- autocorrelation ----------------

    ! the autocorrelation peaks at the origin, the centre pixel, and does not see a circular shift
    subroutine test_acf()
        real, allocatable :: ra(:,:,:), rb(:,:,:)
        type(image) :: a, b
        integer     :: loc(3)
        write(*,'(A)') 'test_acf'
        call a%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call draw_square(a, 10)
        call b%copy(a)
        call b%shift([5., -5., 0.])
        call a%acf
        call b%acf
        ra  = a%get_rmat()
        rb  = b%get_rmat()
        loc = maxloc(ra)
        call assert_int(BOX/2+1, loc(1), 'acf peaks at the centre (x)')
        call assert_int(BOX/2+1, loc(2), 'acf peaks at the centre (y)')
        call assert_true(maxval(abs(ra - rb)) < 1.e-4 * maxval(abs(ra)), 'acf is invariant to a circular shift')
        call a%kill
        call b%kill
    end subroutine test_acf

    ! Exact array sections are the oracle; copying integer-valued pixels needs no tolerance.
    subroutine test_flip()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer,          parameter   :: NDIMS         = 5
        integer,          parameter   :: DIMS(3,NDIMS) = reshape([6,4,1, 4,6,1, 2,2,1, 2,6,1, 6,2,1], [3,NDIMS])
        character(len=2), parameter   :: MODES(8)      = ['X ', 'Y ', 'XY', 'YX', 'x ', 'y ', 'xy', 'yx']
        real,             allocatable :: original(:,:,:), expected(:,:,:)
        character(len=:), allocatable :: tag
        type(image) :: img
        integer     :: id, imode, i, nx, ny
        !$ integer :: nthr_saved
        write(*,'(A)') 'test_flip'
        !$ nthr_saved = omp_get_max_threads()
        !$ call omp_set_num_threads(1)
        do id = 1,NDIMS
            nx = DIMS(1,id)
            ny = DIMS(2,id)
            original = reshape([(real(i), i=1,nx*ny)], [nx,ny,1])
            call img%new(DIMS(:,id), SMPD, wthreads=.false.)
            do imode = 1,size(MODES)
                tag = int2str(nx)//'x'//int2str(ny)//' flip '//trim(MODES(imode))
                expected = original
                select case(MODES(imode))
                    case('X','x')
                        expected = original(nx:1:-1,:,:)
                    case('Y','y')
                        expected = original(:,ny:1:-1,:)
                    case('XY','YX','xy','yx')
                        expected = original(nx:1:-1,ny:1:-1,:)
                end select
                call img%set_rmat(original, .false.)
                call img%flip(MODES(imode))
                call assert_true(all(img%get_rmat() == expected), tag//': every pixel matches exact reversal')
                call img%flip(MODES(imode))
                call assert_true(all(img%get_rmat() == original), tag//': two flips restore every pixel')
            end do
            call img%kill()
        end do
        !$ call omp_set_num_threads(nthr_saved)
    end subroutine test_flip

    !---------------- rotations, rotational average ----------------

    subroutine test_rotations_and_roavg()
        integer, parameter   :: C = BOX/2 + 1, RAD = 24
        real,    allocatable :: r0(:,:,:), r1(:,:,:), r2(:,:,:)
        type(image) :: orig, rot, back, gau, avg, sq
        real        :: err_ccw, err_cw, amax
        integer     :: i, j, r
        logical     :: sym_ok
        write(*,'(A)') 'test_rotations_and_roavg'
        ! a smooth image confined to a disc, so that a rotation keeps it inside the box
        call smooth_noise(orig, 20260926)
        r0 = orig%get_rmat()
        do i = 1,BOX
            do j = 1,BOX
                if( (i-C)**2 + (j-C)**2 > RAD**2 ) r0(i,j,1) = 0.
            end do
        end do
        call orig%set_rmat(r0, .false.)
        amax = maxval(abs(r0))
        call rot%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call orig%rtsq(0., 0., 0., rot)
        r1 = rot%get_rmat()
        call assert_true(maxval(abs(r1 - r0)) < 1.e-4 * amax, 'rtsq by 0 degrees is the identity')
        ! a quarter turn about the centre pixel lands on the grid: exact up to the interpolation
        call orig%rtsq(90., 0., 0., rot)
        r1 = rot%get_rmat()
        err_ccw = 0.
        err_cw  = 0.
        do i = C-RAD,C+RAD
            do j = C-RAD,C+RAD
                err_ccw = max(err_ccw, abs(r1(i,j,1) - r0(j, 2*C-i, 1)))
                err_cw  = max(err_cw,  abs(r1(i,j,1) - r0(2*C-j, i, 1)))
            end do
        end do
        write(logfhandle,'(A,2ES10.2)') 'rtsq by 90 degrees, error against the two quarter turns: ', err_ccw, err_cw
        call assert_true(err_cw < 1.e-3 * amax, 'rtsq by 90 degrees is the quarter turn out(i,j) = in(2c-j,i) about the centre c')
        ! a rotation and its inverse recover the image away from the sharp disc edge, which the
        ! quadratic interpolation smears (a numpy emulation of rtsq gives 0.9999 inside radius 20,
        ! 0.978 over the whole box)
        call back%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call orig%rtsq(37., 0., 0., rot)
        call rot%rtsq(-37., 0., 0., back)
        r2 = back%get_rmat()
        call assert_true(pearson(pack(r0(:,:,1), in_disc(20)), pack(r2(:,:,1), in_disc(20))) > 0.999, &
            &'rtsq by 37 and -37 degrees recovers the image inside radius 20')
        ! rotational average: an isotropic Gaussian is its own average inside the inscribed circle
        ! (the corners take in the circular wrap of the rotations: 0.022 at the corner pixel,
        ! 3e-5 inside radius 31 in the emulation); a square becomes isotropic
        call gau%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call gau%gauimg(10)
        r0 = gau%get_rmat()
        call gau%roavg(10, avg)
        r1 = avg%get_rmat()
        call assert_true(maxval(abs(r1(:,:,1) - r0(:,:,1)), mask=in_disc(30)) < 1.e-3 * maxval(r0), &
            &'roavg of an isotropic Gaussian is the Gaussian inside radius 30')
        call sq%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call draw_square(sq, 10)
        r0 = sq%get_rmat()
        call sq%roavg(5, avg)
        r1 = avg%get_rmat()
        sym_ok = .true.
        do r = 3,12,9 ! inside the square's inscribed circle about the centre, and where the circle cuts it
            if( maxval([r1(C+r,C,1), r1(C,C+r,1), r1(C-r,C,1), r1(C,C-r,1)]) - &
                &minval([r1(C+r,C,1), r1(C,C+r,1), r1(C-r,C,1), r1(C,C-r,1)]) > 2.e-2 * maxval(r0) ) sym_ok = .false.
        end do
        call assert_true(sym_ok, 'roavg of a square is the same at radius r along both axes, both signs')
        call assert_real(sum(r0), sum(r1), 0.02 * sum(r0), 'roavg keeps the integral of a square inside the box')
        call orig%kill
        call rot%kill
        call back%kill
        call gau%kill
        call avg%kill
        call sq%kill

    contains

        ! pixels within radius rad of the centre pixel
        function in_disc( rad ) result( msk )
            integer, intent(in) :: rad
            logical :: msk(BOX,BOX)
            integer :: ii, jj
            do jj = 1,BOX
                do ii = 1,BOX
                    msk(ii,jj) = (ii-C)**2 + (jj-C)**2 <= rad**2
                end do
            end do
        end function in_disc

    end subroutine test_rotations_and_roavg

    !---------------- centre of mass ----------------

    ! masscen reports positions relative to the centre pixel box/2+1: pixel i sits at i-1-box/2
    subroutine test_masscen()
        integer, parameter   :: B3 = 24
        real,    allocatable :: rmat(:,:,:), vmat(:,:,:)
        logical, allocatable :: msk(:,:,:)
        type(image) :: img, vol
        real        :: xyz(3)
        write(*,'(A)') 'test_masscen'
        call img%new([BOX,BOX,1], SMPD, wthreads=.false.)
        allocate(rmat(BOX,BOX,1), source=0.)
        call img%set_rmat(rmat, .false.)
        call img%masscen(xyz)
        call assert_true(all(xyz == 0.), 'masscen of an empty image is the origin')
        rmat(40,20,1) = 1.
        call img%set_rmat(rmat, .false.)
        call img%masscen(xyz)
        call assert_true(all(abs(xyz - [7., -13., 0.]) < 1.e-5), 'masscen of one pixel is its offset from the centre')
        rmat(24,44,1) = 3.
        call img%set_rmat(rmat, .false.)
        call img%masscen(xyz)
        call assert_true(all(abs(xyz - [-5., 5., 0.]) < 1.e-5), 'masscen of two pixels is their weighted mean offset')
        allocate(msk(BOX,BOX,1), source=.true.)
        msk(24,44,1) = .false.
        call img%masscen(xyz, msk)
        call assert_true(all(abs(xyz - [7., -13., 0.]) < 1.e-5), 'masscen ignores pixels outside mask_in')
        call vol%new([B3,B3,B3], SMPD, wthreads=.false.)
        allocate(vmat(B3,B3,B3), source=0.)
        vmat(10,20,5) = 2.
        call vol%set_rmat(vmat, .false.)
        call vol%masscen(xyz)
        call assert_true(all(abs(xyz - [-3., 7., -8.]) < 1.e-5), 'masscen of one voxel is its offset from the centre')
        call img%kill
        call vol%kill
    end subroutine test_masscen

    !---------------- correlation ----------------

    ! two centred Gaussians of widths 10 and 13 correlate at 2*10*13/(10**2+13**2) = 0.9665 (continuous
    ! closed form); corr leaves out |h|**2 < 2, so a numpy emulation of it gives 0.9672 in a box of 100.
    ! Low-passed at 20 A the value depends on where loop_lims starts h, hence the wider bound
    subroutine test_corr()
        integer, parameter :: BOXC = 100
        type(image) :: g1, g2, g3
        real        :: cc, cc_lp, cc_sym
        write(*,'(A)') 'test_corr'
        call g1%new([BOXC,BOXC,1], 2., wthreads=.false.)
        call g2%new([BOXC,BOXC,1], 2., wthreads=.false.)
        call g1%gauimg(10)
        call g2%gauimg(13)
        call g1%fft
        call g2%fft
        cc     = g1%corr(g2)
        cc_lp  = g1%corr(g2, 20.)
        cc_sym = g2%corr(g1)
        call assert_real(0.9672, cc, 0.002,               'corr of Gaussians of widths 10 and 13')
        call assert_true(cc_lp > 0.96 .and. cc_lp < 0.98, 'corr of Gaussians of widths 10 and 13, low-passed at 20 A')
        call assert_real(cc, cc_sym, 1.e-6,               'corr is symmetric')
        call g3%copy(g1)
        call assert_real(1., g1%corr(g3), 1.e-5,          'corr of an image with its copy is 1')
        call g1%kill
        call g2%kill
        call g3%kill
    end subroutine test_corr

    ! win2arr_rad returns exactly the pixels within maxrad of the centre: their count is the ball's (closed form by
    ! counting), the values are the image's, and nothing of an earlier call leaks in. Before 2026-10-26 the count was
    ! one too many, so every per-atom valid_corr of detect_atoms carried one stale pixel
    subroutine test_win2arr_rad()
        integer, parameter   :: B3     = 16, C = B3/2 + 1, WINSZ = 3
        real,    parameter   :: MAXRAD = 2.5
        real,    allocatable :: vmat(:,:,:), pix(:)
        type(image) :: vol, img
        integer     :: i, j, k, npix_in, npix_out, nball, ndisc, nmismatch
        write(*,'(A)') 'test_win2arr_rad'
        ! every voxel its own value, so a wrong pixel is seen
        allocate(vmat(B3,B3,B3))
        do k = 1,B3
            do j = 1,B3
                do i = 1,B3
                    vmat(i,j,k) = real(i + B3 * (j - 1) + B3 * B3 * (k - 1))
                end do
            end do
        end do
        call vol%new([B3,B3,B3], SMPD, wthreads=.false.)
        call vol%set_rmat(vmat, .false.)
        npix_in = (2 * WINSZ + 1)**3
        allocate(pix(npix_in), source=-1.)
        ! the count of lattice points within MAXRAD of the centre, in the order win2arr_rad visits them
        nball     = 0
        nmismatch = 0
        call vol%win2arr_rad(C, C, C, WINSZ, npix_in, MAXRAD, npix_out, pix)
        do i = C-WINSZ,C+WINSZ
            do j = C-WINSZ,C+WINSZ
                do k = C-WINSZ,C+WINSZ
                    if( real((i-C)**2 + (j-C)**2 + (k-C)**2) <= MAXRAD**2 )then
                        nball = nball + 1
                        if( nball <= npix_out )then
                            if( abs(pix(nball) - vmat(i,j,k)) > 0. ) nmismatch = nmismatch + 1
                        endif
                    endif
                end do
            end do
        end do
        call assert_int(nball, npix_out, 'win2arr_rad returns one pixel per lattice point within maxrad (3D)')
        call assert_int(0, nmismatch,    'win2arr_rad returns the image values in its visiting order (3D)')
        ! a second call at another centre overwrites every returned pixel: no stale value from the first call
        call vol%win2arr_rad(C+1, C, C, WINSZ, npix_in, MAXRAD, npix_out, pix)
        nmismatch = 0
        nball     = 0
        do i = C+1-WINSZ,C+1+WINSZ
            do j = C-WINSZ,C+WINSZ
                do k = C-WINSZ,C+WINSZ
                    if( real((i-C-1)**2 + (j-C)**2 + (k-C)**2) <= MAXRAD**2 )then
                        nball = nball + 1
                        if( nball <= npix_out )then
                            if( abs(pix(nball) - vmat(i,j,k)) > 0. ) nmismatch = nmismatch + 1
                        endif
                    endif
                end do
            end do
        end do
        call assert_int(nball, npix_out, 'win2arr_rad count at a shifted centre (3D)')
        call assert_int(0, nmismatch,    'win2arr_rad values at a shifted centre, none from the earlier call (3D)')
        ! 2D: the disc, with the squared distance (not the squared sum of displacements) as the test
        call img%new([B3,B3,1], SMPD, wthreads=.false.)
        call img%set_rmat(vmat(:,:,1:1), .false.)
        call img%win2arr_rad(C, C, 1, WINSZ, npix_in, MAXRAD, npix_out, pix)
        ndisc = 0
        do i = C-WINSZ,C+WINSZ
            do j = C-WINSZ,C+WINSZ
                if( real((i-C)**2 + (j-C)**2) <= MAXRAD**2 ) ndisc = ndisc + 1
            end do
        end do
        call assert_int(ndisc, npix_out, 'win2arr_rad returns one pixel per lattice point within maxrad (2D)')
        call vol%kill
        call img%kill
    end subroutine test_win2arr_rad

    !---------------- file I/O ----------------

    ! five images through SPIDER and MRC stacks and their conversions, and a volume through both
    ! formats, come back bit for bit
    subroutine test_file_roundtrip()
        integer, parameter   :: NIMGS = 5, B3 = 32
        real,    allocatable :: ref(:,:,:), got(:,:,:)
        type(image) :: img, back, vol, vback
        integer     :: i
        logical     :: ok
        write(*,'(A)') 'test_file_roundtrip'
        call img%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call back%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call del_all
        do i = 1,NIMGS
            call draw_square(img, 4 + 2*i)
            call img%write(string(STK_SPI), i)
            call img%write(string(STK_MRC), i)
        end do
        do i = 1,NIMGS
            call back%read(string(STK_SPI), i)
            call back%write(string(STK_MRC2), i)
            call back%read(string(STK_MRC), i)
            call back%write(string(STK_SPI2), i)
        end do
        ok = .true.
        do i = 1,NIMGS
            call draw_square(img, 4 + 2*i)
            ref = img%get_rmat()
            call back%read(string(STK_SPI), i)
            got = back%get_rmat()
            if( any(got /= ref) ) ok = .false.
            call back%read(string(STK_MRC), i)
            got = back%get_rmat()
            if( any(got /= ref) ) ok = .false.
            call back%read(string(STK_SPI2), i)
            got = back%get_rmat()
            if( any(got /= ref) ) ok = .false.
            call back%read(string(STK_MRC2), i)
            got = back%get_rmat()
            if( any(got /= ref) ) ok = .false.
        end do
        call assert_true(ok, 'SPIDER and MRC stacks and their conversions read back every image exactly')
        call vol%new([B3,B3,B3], SMPD, wthreads=.false.)
        call vback%new([B3,B3,B3], SMPD, wthreads=.false.)
        call draw_square(vol, 6)
        ref = vol%get_rmat()
        call vol%write(string(VOL_SPI))
        call vol%write(string(VOL_MRC))
        call vback%read(string(VOL_SPI))
        got = vback%get_rmat()
        ok  = all(got == ref)
        call vback%read(string(VOL_MRC))
        got = vback%get_rmat()
        ok  = ok .and. all(got == ref)
        call assert_true(ok, 'a volume reads back exactly from SPIDER and MRC')
        call del_all
        call img%kill
        call back%kill
        call vol%kill
        call vback%kill

    contains

        subroutine del_all
            call del_file(STK_SPI)
            call del_file(STK_MRC)
            call del_file(STK_SPI2)
            call del_file(STK_MRC2)
            call del_file(VOL_SPI)
            call del_file(VOL_MRC)
        end subroutine del_all

    end subroutine test_file_roundtrip

    ! round trips at the sizes where a file layout changes: a SPIDER header is
    ! labrec records of 4*nx bytes and at least 1024 bytes, so boxes below 13 and below 43 and boxes
    ! above 256 lay it out differently; odd and non-square images and volumes, stacks of three, in both formats.
    ! The pixel values are integers below 2**24, exact in single precision and distinct per pixel
    ! and per image, so a transposition or a swapped image shows
    subroutine test_file_roundtrip_sizes()
        integer,          parameter   :: N2          = 6, N3 = 3, NSTK = 3
        integer,          parameter   :: DIMS2(2,N2) = reshape([5,5, 13,13, 42,42, 43,43, 43,17, 257,9], [2,N2])
        integer,          parameter   :: DIMS3(3,N3) = reshape([5,5,5, 13,17,5, 43,43,43], [3,N3])
        character(len=4), parameter   :: EXTS(2)     = ['.mrc', '.spi']
        character(len=:), allocatable :: fname, tag
        type(image) :: img, back
        integer     :: id, ie, i, ldim(3)
        logical     :: ok
        write(*,'(A)') 'test_file_roundtrip_sizes'
        do ie = 1,size(EXTS)
            fname = 'tmp_image_tester_sizes'//EXTS(ie)
            do id = 1,N2
                ldim = [DIMS2(1,id), DIMS2(2,id), 1]
                tag  = EXTS(ie)//' '//int2str(ldim(1))//'x'//int2str(ldim(2))
                call del_file(fname)
                call img%new(ldim, SMPD, wthreads=.false.)
                call back%new(ldim, SMPD, wthreads=.false.)
                do i = 1,NSTK
                    call img%set_rmat(pattern(ldim, i), .false.)
                    call img%write(string(fname), i)
                end do
                ok = .true.
                do i = 1,NSTK
                    call back%read(string(fname), i)
                    if( any(back%get_rmat() /= pattern(ldim, i)) ) ok = .false.
                end do
                call assert_true(ok, tag//': a stack of three images reads back exactly')
            end do
            do id = 1,N3
                ldim = DIMS3(:,id)
                tag  = EXTS(ie)//' '//int2str(ldim(1))//'x'//int2str(ldim(2))//'x'//int2str(ldim(3))
                call del_file(fname)
                call img%new(ldim, SMPD, wthreads=.false.)
                call back%new(ldim, SMPD, wthreads=.false.)
                call img%set_rmat(pattern(ldim, 1), .false.)
                call img%write(string(fname))
                call back%read(string(fname))
                call assert_true(all(back%get_rmat() == pattern(ldim, 1)), tag//': a volume reads back exactly')
            end do
            call del_file(fname)
        end do
        call img%kill
        call back%kill

    contains

        function pattern( ldim, iimg ) result( p )
            integer, intent(in) :: ldim(3), iimg
            real    :: p(ldim(1),ldim(2),ldim(3))
            integer :: i, j, k
            do k = 1,ldim(3)
                do j = 1,ldim(2)
                    do i = 1,ldim(1)
                        p(i,j,k) = real(i + 1000*j + 100000*k + 1000000*iimg)
                    end do
                end do
            end do
        end function pattern

    end subroutine test_file_roundtrip_sizes

    !---------------- Fourier projector ----------------

    ! projections of a centred isotropic Gaussian: the threaded fproject and fproject_serial give the
    ! same plane, every orientation gives the same projection, and the projection is centred
    subroutine test_fproject()
        integer, parameter   :: B3    = 32, NORIS = 4
        real,    parameter   :: SIGMA = 3., EULS(3,NORIS) = reshape([0.,0.,0., 30.,40.,50., 123.,77.,200., 250.,160.,15.], [3,NORIS])
        real,    allocatable :: vmat(:,:,:), p0(:,:,:), p(:,:,:)
        type(image)     :: vol, plane_ser, plane_par, proj2d
        type(projector) :: vproj
        type(ori)       :: e
        real            :: xyz(3), dsq
        integer         :: i, j, k, iori, c
        logical         :: same_plane
        write(*,'(A)') 'test_fproject'
        c = B3/2 + 1
        allocate(vmat(B3,B3,B3))
        do i = 1,B3
            do j = 1,B3
                do k = 1,B3
                    dsq = real((i-c)**2 + (j-c)**2 + (k-c)**2)
                    vmat(i,j,k) = exp(-dsq / (2. * SIGMA**2))
                end do
            end do
        end do
        call vol%new([B3,B3,B3], SMPD, wthreads=.false.)
        call vol%set_rmat(vmat, .false.)
        call vproj%new(OSMPL_PAD_FAC*[B3,B3,B3], SMPD, wthreads=.false.)
        call vol%pad(vproj)
        call vproj%fft()
        call vproj%expand_cmat()
        call plane_ser%new([OSMPL_PAD_FAC*B3,OSMPL_PAD_FAC*B3,1], SMPD, wthreads=.false.)
        call plane_par%new([OSMPL_PAD_FAC*B3,OSMPL_PAD_FAC*B3,1], SMPD, wthreads=.false.)
        call proj2d%new([B3,B3,1], SMPD, wthreads=.false.)
        call e%new(.false.)
        same_plane = .true.
        do iori = 1,NORIS
            call e%set_euler(EULS(:,iori))
            call vproj%fproject_serial(e, plane_ser)
            call vproj%fproject(e, plane_par)
            if( maxval(abs(plane_ser%get_cmat() - plane_par%get_cmat())) > 1.e-6 ) same_plane = .false.
            call plane_ser%ifft()
            call plane_ser%clip(proj2d)
            p = proj2d%get_rmat()
            if( iori == 1 )then
                p0 = p
                call proj2d%masscen(xyz)
                call assert_true(all(abs(xyz) < 0.05), 'the projection of a centred Gaussian is centred')
            else
                call assert_true(pearson(pack(p0, .true.), pack(p, .true.)) > 0.999, &
                    &'an isotropic volume projects the same at every orientation (orientation '//int2str(iori)//')')
            endif
        end do
        call assert_true(same_plane, 'fproject (threaded) and fproject_serial give the same plane')
        call e%kill
        call vproj%kill_expanded()
        call vproj%kill()
        call vol%kill
        call plane_ser%kill
        call plane_par%kill
        call proj2d%kill
    end subroutine test_fproject

    !---------------- the padding of the real-space array ----------------

    ! rmat's first dim is the in-place FFTW buffer (n1+2 even / n1+1 odd); in real space the extra rows must be
    ! exactly zero, so every tolerance is 0. fft/ifft need even boxes; fft_noshift takes any.

    ! max_abs_padding on a planted value (set_rmat_at is not box-bounded) and, as a control, in Fourier space
    subroutine test_padding_query()
        real,             parameter   :: PLANTED = -3.
        character(len=:), allocatable :: tag
        type(image) :: img
        integer     :: id, ldim(3), ilast
        real        :: val
        write(*,'(A)') 'test_padding_query'
        do id = 1,NPAD2D + NPAD3D
            ldim = pad_dims(id)
            tag  = pad_tag(ldim)
            call img%new(ldim, SMPD, wthreads=.false.)
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding of a new image is zero')
            ilast = 2*(ldim(1)/2 + 1) ! the last row of the buffer: n1+2 for an even n1, n1+1 for an odd n1
            call img%set_rmat_at(ilast, ldim(2), ldim(3), PLANTED)
            call assert_real(abs(PLANTED), img%max_abs_padding(), 0., tag//': max_abs_padding is the magnitude of a planted value')
            call img%set_rmat_at(ilast, ldim(2), ldim(3), ieee_value(val, ieee_quiet_nan))
            call assert_true(ieee_is_nan(img%max_abs_padding()), tag//': max_abs_padding is NaN when the padding holds a NaN')
            call assert_false(img%contains_nans(), tag//': contains_nans looks at the box, not at the padding')
            call img%set_rmat_at(ilast, ldim(2), ldim(3), 0.)
            call set_fixed_seed(20260930 + id)
            call img%gauran(0., 1.)
            call img%fft_noshift
            call assert_true(img%max_abs_padding() > 0., tag//': in Fourier space the padding rows hold the last Fourier column')
        end do
        call img%kill
    end subroutine test_padding_query

    ! back to real space through a transform: FFTW leaves the padding of an in-place
    ! complex-to-real output undefined, so ifft (even boxes, 2D and 3D) and ifft_mask_pad_fft
    ! (for self; 2D, even and odd: it shifts the origin itself) clear it
    subroutine test_padding_after_transforms()
        real,             parameter   :: MSKRAD = 20.
        character(len=:), allocatable :: tag
        type(image) :: img, img_pd
        integer     :: id, ldim(3)
        write(*,'(A)') 'test_padding_after_transforms'
        do id = 1,NPAD2D + NPAD3D
            ldim = pad_dims(id)
            if( mod(ldim(1),2) /= 0 ) cycle
            tag  = pad_tag(ldim)
            call img%new(ldim, SMPD, wthreads=.false.)
            call set_fixed_seed(20260930 + id)
            call img%gauran(0., 1.)
            call img%fft
            call img%ifft
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding is zero after fft and ifft')
        end do
        do id = 1,NPAD2D
            ldim = PAD_DIMS2D(:,id)
            tag  = pad_tag(ldim)
            call img%new(ldim, SMPD, wthreads=.false.)
            call img_pd%new([2*ldim(1),2*ldim(2),1], SMPD, wthreads=.false.)
            call set_fixed_seed(20260930 + id)
            call img%gauran(0., 1.)
            call img%memoize_mask_coords
            call img%fft_noshift
            call img%ifft_mask_pad_fft(MSKRAD, img_pd)
            call assert_false(img%is_ft(),   tag//': ifft_mask_pad_fft leaves self in real space')
            call assert_true(img_pd%is_ft(), tag//': ifft_mask_pad_fft leaves the padded output in Fourier space')
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding of self is zero after ifft_mask_pad_fft')
            call unmemoize_mask_coords ! leave no module state behind
        end do
        call img%kill
        call img_pd%kill
    end subroutine test_padding_after_transforms

    ! into real space without a transform: a read fills the box, and ran, gauran and gauimg write
    ! the box, of a buffer that held Fourier coefficients
    subroutine test_padding_after_entering_real_space()
        character(len=4), parameter   :: EXTS(2) = ['.mrc', '.spi']
        character(len=:), allocatable :: tag, fname
        real,             allocatable :: ref(:,:,:)
        type(image) :: img, back
        integer     :: id, ie, ldim(3)
        write(*,'(A)') 'test_padding_after_entering_real_space'
        do id = 1,NPAD2D + NPAD3D
            ldim = pad_dims(id)
            call img%new(ldim, SMPD, wthreads=.false.)
            call back%new(ldim, SMPD, wthreads=.false.)
            do ie = 1,size(EXTS)
                tag   = pad_tag(ldim)//' '//EXTS(ie)
                fname = 'tmp_image_tester_padding'//EXTS(ie)
                call del_file(fname)
                call set_fixed_seed(20260930 + id)
                call img%gauran(0., 1.)
                ref = img%get_rmat()
                if( ldim(3) == 1 )then
                    call img%write(string(fname), 1)
                    call img%write(string(fname), 2)
                    call back%read(string(fname), 1)
                    call back%fft_noshift
                    call back%read(string(fname), 2)
                else
                    call img%write(string(fname))
                    call back%read(string(fname))
                    call back%fft_noshift
                    call back%read(string(fname))
                endif
                call assert_true(all(back%get_rmat() == ref), tag//': read, fft, read returns the image')
                call assert_real(0., back%max_abs_padding(), 0., tag//': the padding is zero after read, fft, read')
                call del_file(fname)
            end do
            tag = pad_tag(ldim)
            call set_fixed_seed(20260930 + id)
            call img%gauran(0., 1.)
            call img%fft_noshift
            call img%ran
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding is zero after ran on an image in Fourier space')
            call img%fft_noshift
            call img%gauran(0., 1.)
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding is zero after gauran on an image in Fourier space')
            call img%fft_noshift
            call img%gauimg(10)
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding is zero after gauimg on an image in Fourier space')
        end do
        call img%kill
        call back%kill
    end subroutine test_padding_after_entering_real_space

    ! real-space arithmetic with a nonzero value at zero: a scalar assignment, adding and
    ! subtracting a constant, the mean subtraction of norm, and an image division (0/0 in the
    ! padding when the whole buffer is divided)
    subroutine test_padding_after_arithmetic()
        character(len=:), allocatable :: tag
        type(image) :: img, img2, img3
        integer     :: id, ldim(3)
        write(*,'(A)') 'test_padding_after_arithmetic'
        do id = 1,NPAD2D + NPAD3D
            ldim = pad_dims(id)
            tag  = pad_tag(ldim)
            call img%new(ldim, SMPD, wthreads=.false.)
            img = 1.
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding is zero after a scalar assignment')
            call assert_true(all(img%get_rmat() == 1.),     tag//': a scalar assignment fills the box')
            call img%add(2.)
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding is zero after adding a constant (add)')
            call assert_true(all(img%get_rmat() == 3.),     tag//': adding a constant (add) adds it to the box')
            call img%subtr(1.)
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding is zero after subtracting a constant (subtr)')
            call assert_true(all(img%get_rmat() == 2.),     tag//': subtracting a constant (subtr) subtracts it from the box')
            img2 = img + 3.
            call assert_real(0., img2%max_abs_padding(), 0., tag//': the padding is zero after adding a constant (operator)')
            call assert_true(all(img2%get_rmat() == 5.),     tag//': adding a constant (operator) adds it to the box')
            img3 = img2 / img
            call assert_real(0., img3%max_abs_padding(), 0., tag//': the padding is zero after an image division')
            call assert_true(all(img3%get_rmat() == 2.5),    tag//': an image division divides the box')
            call set_fixed_seed(20260930 + id)
            call img%gauran(5., 2.)
            call img%norm
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding is zero after norm')
            call img%gauran(5., 2.)
            call img%norm([3., 2.])
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding is zero after norm to a given mean and deviation')
        end do
        call img%kill
        call img2%kill
        call img3%kill
    end subroutine test_padding_after_arithmetic

    ! maps and masked assignments that send zero to a nonzero value: bin_inv (0 becomes 1),
    ! binarize at a threshold of zero and ring with an inner radius of zero. The number of pixels
    ! of the ring is counted here by brute force over the box, with the centre n/2+1 of cendist
    subroutine test_padding_after_binary_ops()
        real,             parameter   :: OUTER_RADIUS = 10., INNER_RADIUS = 0.
        character(len=:), allocatable :: tag
        real,             allocatable :: rmat(:,:,:)
        type(image) :: img, img2
        integer     :: id, ldim(3), npix, npix_expected, i, j, k
        real        :: centre(3), d
        write(*,'(A)') 'test_padding_after_binary_ops'
        do id = 1,NPAD2D + NPAD3D
            ldim = pad_dims(id)
            tag  = pad_tag(ldim)
            call img%new(ldim, SMPD, wthreads=.false.)
            call img2%new(ldim, SMPD, wthreads=.false.)
            ! a binary image: a centred square (or cube) of ones
            call draw_square(img, 8)
            call img%bin_inv
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding is zero after bin_inv')
            rmat = img%get_rmat()
            call assert_real(real(product(ldim) - 16**count(ldim > 1)), sum(rmat), 0., tag//': bin_inv inverts the box')
            ! noise binarised at zero, in place and into another image
            call set_fixed_seed(20260930 + id)
            call img%gauran(0., 1.)
            call img%binarize(0., img2)
            call assert_real(0., img2%max_abs_padding(), 0., tag//': the padding of the output is zero after binarize at zero')
            call img%binarize(0.)
            call assert_real(0., img%max_abs_padding(), 0.,  tag//': the padding is zero after binarize at zero in place')
            ! a disc as a ring of inner radius zero
            npix = 0
            call img%ring(ldim, SMPD, OUTER_RADIUS, INNER_RADIUS, npix)
            call assert_real(0., img%max_abs_padding(), 0., tag//': the padding is zero after ring with an inner radius of zero')
            centre        = real(ldim)/2. + 1.
            npix_expected = 0
            do k = 1,ldim(3)
                do j = 1,ldim(2)
                    do i = 1,ldim(1)
                        d = (real(i) - centre(1))**2 + (real(j) - centre(2))**2
                        if( ldim(3) > 1 ) d = d + (real(k) - centre(3))**2
                        d = sqrt(d)
                        if( d <= OUTER_RADIUS .and. d >= INNER_RADIUS ) npix_expected = npix_expected + 1
                    end do
                end do
            end do
            call assert_int(npix_expected, npix,               tag//': npix of ring counts the pixels of the box')
            call assert_int(npix_expected, img%nforeground(),  tag//': ring sets npix pixels of the box')
        end do
        call img%kill
        call img2%kill
    end subroutine test_padding_after_binary_ops

    ! background fills: pad with a background value, and collage, which fills with 128
    subroutine test_padding_after_pad_and_collage()
        real,             parameter   :: BACKGR = 5.
        character(len=:), allocatable :: tag
        type(image) :: img, img2, img_pd, img_col
        integer     :: id, ldim(3), ldim_pd(3)
        write(*,'(A)') 'test_padding_after_pad_and_collage'
        do id = 1,NPAD2D + NPAD3D
            ldim    = pad_dims(id)
            tag     = pad_tag(ldim)
            ldim_pd = ldim + 8
            if( ldim(3) == 1 ) ldim_pd(3) = 1
            call img%new(ldim, SMPD, wthreads=.false.)
            call img_pd%new(ldim_pd, SMPD, wthreads=.false.)
            call set_fixed_seed(20260930 + id)
            call img%gauran(0., 1.)
            call img%pad(img_pd, backgr=BACKGR)
            call assert_real(0., img_pd%max_abs_padding(), 0., tag//': the padding is zero after pad with a background')
            call assert_real(BACKGR, img_pd%get([1,1,1]), 0., tag//': pad fills the box outside the image with the background')
        end do
        do id = 1,NPAD2D
            ldim = PAD_DIMS2D(:,id)
            tag  = pad_tag(ldim)
            call img%new(ldim, SMPD, wthreads=.false.)
            call img2%new(ldim, SMPD, wthreads=.false.)
            call set_fixed_seed(20260930 + id)
            call img%gauran(0., 1.)
            call img2%gauran(0., 1.)
            call img%collage(img2, img_col)
            call assert_real(0., img_col%max_abs_padding(), 0., tag//': the padding is zero after collage')
            ! the one-pixel border between the two panels keeps the background of 128
            call assert_real(128., img_col%get([ldim(1)+1,1,1]), 0., tag//': collage fills the border between the panels with 128')
        end do
        call img%kill
        call img2%kill
        call img_pd%kill
        call img_col%kill
    end subroutine test_padding_after_pad_and_collage

    ! get_rmat_ptr is the box, whatever the parity: it has the shape of the image and lower bounds
    ! 1, it conforms with the copy get_rmat returns, a whole-array assignment through it fills the
    ! box and leaves the padding at zero, a whole-array sum over it is the sum over the box
    ! (2 x the number of pixels here, exact in single precision), and it is the image, not a copy
    subroutine test_rmat_ptr_is_box()
        real,             parameter   :: FILL = 2., MARK = 7.
        real,             pointer     :: rmat(:,:,:)
        real,             allocatable :: ref(:,:,:)
        character(len=:), allocatable :: tag
        type(image) :: img
        integer     :: id, ldim(3)
        write(*,'(A)') 'test_rmat_ptr_is_box'
        do id = 1,NPAD2D + NPAD3D
            ldim = pad_dims(id)
            tag  = pad_tag(ldim)
            call img%new(ldim, SMPD, wthreads=.false.)
            call set_fixed_seed(20260930 + id)
            call img%gauran(0., 1.)
            ref = img%get_rmat()
            call img%get_rmat_ptr(rmat)
            call assert_true(all(shape(rmat) == ldim), tag//': the rmat pointer has the shape of the box')
            call assert_true(all(lbound(rmat) == 1),   tag//': the rmat pointer has lower bounds 1')
            call assert_true(all(rmat == ref),         tag//': the rmat pointer conforms with and equals the box')
            rmat = FILL
            call assert_real(0., img%max_abs_padding(), 0., tag//': an assignment to the whole pointer leaves the padding at zero')
            call assert_true(all(img%get_rmat() == FILL),   tag//': an assignment to the whole pointer fills the box')
            call assert_real(FILL*real(product(ldim)), sum(rmat), 0., tag//': a sum over the whole pointer is the sum over the box')
            rmat(ldim(1),ldim(2),ldim(3)) = MARK
            call assert_real(MARK, img%get(ldim), 0., tag//': a write through the pointer is a write to the image')
            nullify(rmat)
        end do
        call img%kill
    end subroutine test_rmat_ptr_is_box

    !---------------- helpers ----------------

    ! the id-th box of the padding tests: the 2D boxes first, then the 3D boxes
    pure function pad_dims( id ) result( ldim )
        integer, intent(in) :: id
        integer :: ldim(3)
        if( id <= NPAD2D )then
            ldim = PAD_DIMS2D(:,id)
        else
            ldim = PAD_DIMS3D(:,id-NPAD2D)
        endif
    end function pad_dims

    function pad_tag( ldim ) result( tag )
        integer, intent(in) :: ldim(3)
        character(len=:), allocatable :: tag
        tag = int2str(ldim(1))//'x'//int2str(ldim(2))//'x'//int2str(ldim(3))
    end function pad_tag

    ! zero-mean Gaussian noise, Gaussian low-passed: smooth enough for interpolation and shifts
    subroutine smooth_noise( img, seed )
        type(image), intent(inout) :: img
        integer,     intent(in)    :: seed
        call img%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call set_fixed_seed(seed)
        call img%gauran(0., 1.)
        call img%fft
        call img%bpgau2D(0., 6.)
        call img%ifft
    end subroutine smooth_noise

    ! every Fourier component of img set to 1
    subroutine flat_spectrum( img )
        type(image), intent(inout) :: img
        call img%set_ft(.true.)
        call img%set_cmat(cmplx(1.,0.))
    end subroutine flat_spectrum

    ! .true. when every component with lo <= |(h,k)| <= hi has modulus val
    logical function band_equals( img, lo, hi, val )
        type(image), intent(inout) :: img
        real,        intent(in)    :: lo, hi, val
        integer :: h, k, lims(3,2), phys(3)
        real    :: r
        band_equals = .true.
        lims = img%loop_lims(2)
        do h = lims(1,1),lims(1,2)
            do k = lims(2,1),lims(2,2)
                r = hyp(real(h), real(k))
                if( r < lo .or. r > hi ) cycle
                phys = img%comp_addr_phys(h,k,0)
                if( abs(abs(img%get_cmat_at(phys(1),phys(2),phys(3))) - val) > 1.e-6 ) band_equals = .false.
            end do
        end do
    end function band_equals

    real function pearson( a, b )
        real, intent(in) :: a(:), b(:)
        real(dp) :: ma, mb
        ma = sum(real(a,dp)) / real(size(a),dp)
        mb = sum(real(b,dp)) / real(size(b),dp)
        pearson = real(sum((a-ma)*(b-mb)) / sqrt(sum((a-ma)**2) * sum((b-mb)**2)))
    end function pearson

    ! conical FSC against the scan of every voxel of the half-volume for each direction, word for word, by a team of
    ! four and by one thread; the directions include the axes, the cone's critical tilt and either side of it
    subroutine test_conical_fsc_reference()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer, parameter :: NDIRS = 24, BOXES(3) = [24, 26, 64]
        real,    parameter :: ANGLES(4) = [5., 20., 45., 70.]
        type(image) :: v1, v2
        real        :: dirs(3,NDIRS), c, r(3)
        real,    allocatable :: corrs(:,:), ref_corrs(:,:)
        integer, allocatable :: counts(:,:), ref_counts(:,:)
        integer :: ibox, ia, i, n, nthr0, iteam
        logical :: l_same
        write(*,'(A)') 'test_conical_fsc_reference'
        l_same = .true.
        nthr0  = 1
        !$ nthr0 = omp_get_max_threads()
        do ibox = 1, size(BOXES)
            call v1%new([BOXES(ibox),BOXES(ibox),BOXES(ibox)], 1.)
            call v2%new([BOXES(ibox),BOXES(ibox),BOXES(ibox)], 1.)
            call v1%ran()
            call v2%ran()
            call v1%fft()
            call v2%fft()
            n = v1%get_filtsz()
            allocate(corrs(n,NDIRS), ref_corrs(n,NDIRS), counts(n,NDIRS), ref_counts(n,NDIRS))
            do ia = 1, size(ANGLES)
                c = cos(ANGLES(ia) * PI / 180.)
                dirs(:,1) = [0., 0., 1.]
                dirs(:,2) = [0., 0., -1.]
                dirs(:,3) = [1., 0., 0.]
                dirs(:,4) = [0., 1., 0.]
                dirs(:,5) = [sqrt(1. - c*c), 0., c]
                dirs(:,6) = [0., -sqrt(1. - (c+1.e-4)**2), c + 1.e-4]
                dirs(:,7) = [sqrt(0.5*(1. - (c-1.e-4)**2)), sqrt(0.5*(1. - (c-1.e-4)**2)), c - 1.e-4]
                dirs(:,8) = [sqrt(0.5), -sqrt(0.5), 0.]
                ! d3**2 - c**2 a little beyond the degenerate band on either side: the root ranges at their least exact
                dirs(:,9)  = tilted(c*c + 1.5e-3, 0.3)
                dirs(:,10) = tilted(c*c - 1.5e-3, 1.1)
                dirs(:,11) = tilted(c*c + 5.e-3, 2.0)
                dirs(:,12) = tilted(c*c - 5.e-3, 4.0)
                do i = 13, NDIRS
                    call random_number(r)
                    r = 2. * r - 1.
                    dirs(:,i) = r / max(1.e-6, sqrt(sum(r*r)))
                enddo
                call conical_fsc_reference(v1, v2, dirs, ANGLES(ia), ref_corrs, ref_counts)
                do iteam = 1, 2
                    !$ call omp_set_num_threads(merge(4, 1, iteam == 1))
                    call v1%conical_fsc(v2, dirs, ANGLES(ia), 1, corrs, counts)
                    !$ call omp_set_num_threads(nthr0)
                    if( any(counts /= ref_counts) ) l_same = .false.
                    if( any(transfer(corrs, 0, size(corrs)) /= transfer(ref_corrs, 0, size(ref_corrs))) ) l_same = .false.
                enddo
            enddo
            deallocate(corrs, ref_corrs, counts, ref_counts)
            call v1%kill
            call v2%kill
        enddo
        call assert_true(l_same, 'conical FSC equals the full scan word for word (team of 4 and one thread)')
    contains
        ! the unit direction of d3**2 = d3sq (clamped to [0,1]) at azimuth phi
        function tilted( d3sq, phi ) result( d )
            real, intent(in) :: d3sq, phi
            real :: d(3), d3, rho
            d3  = sqrt(min(1., max(0., d3sq)))
            rho = sqrt(max(0., 1. - d3*d3))
            d   = [rho*cos(phi), rho*sin(phi), d3]
        end function tilted
    end subroutine test_conical_fsc_reference

    ! every voxel of the half-volume tested for each direction, in k, h, l order (min_count 1)
    subroutine conical_fsc_reference( v1, v2, dirs, angle, corrs, counts )
        use simple_linalg,  only: deg2rad
        use simple_math_ft, only: csq
        class(image), intent(in)  :: v1, v2
        real,         intent(in)  :: dirs(:,:), angle
        real,         intent(out) :: corrs(:,:)
        integer,      intent(out) :: counts(:,:)
        complex(dp), allocatable :: nums(:)
        real(dp),    allocatable :: sumasq(:), sumbsq(:)
        complex(dp) :: comp1, comp2
        real(dp)    :: cos_half, dot, norm, dir(3)
        integer     :: n, lims(3,2), phys(3), sh, h, k, l, idir
        n        = v1%get_filtsz()
        lims     = v1%loop_lims(2)
        cos_half = cos(deg2rad(real(angle, kind=dp)))
        allocate(nums(n), sumasq(n), sumbsq(n))
        do idir = 1, size(dirs,2)
            nums   = cmplx(0.d0, 0.d0, kind=dp)
            sumasq = 0.d0
            sumbsq = 0.d0
            counts(:,idir) = 0
            dir = real(dirs(:,idir), kind=dp)
            do k = lims(2,1), lims(2,2)
                do h = lims(1,1), lims(1,2)
                    do l = lims(3,1), lims(3,2)
                        sh = nint(hyp(h,k,l))
                        if( sh == 0 .or. sh > n ) cycle
                        norm = sqrt(real(h*h + k*k + l*l, kind=dp))
                        if( norm <= 0.d0 ) cycle
                        dot = abs((real(h,kind=dp)*dir(1) + real(k,kind=dp)*dir(2) + real(l,kind=dp)*dir(3)) / norm)
                        if( dot < cos_half ) cycle
                        phys  = v1%comp_addr_phys(h,k,l)
                        comp1 = v1%get_cmat_at(phys(1),phys(2),phys(3))
                        comp2 = v2%get_cmat_at(phys(1),phys(2),phys(3))
                        nums(sh)   = nums(sh)   + comp1 * conjg(comp2)
                        sumasq(sh) = sumasq(sh) + csq(comp1)
                        sumbsq(sh) = sumbsq(sh) + csq(comp2)
                        counts(sh,idir) = counts(sh,idir) + 1
                    end do
                end do
            end do
            do sh = 1, n
                if( counts(sh,idir) >= 1 .and. sumasq(sh) > 0.d0 .and. sumbsq(sh) > 0.d0 )then
                    corrs(sh,idir) = real(real(nums(sh), kind=dp) / sqrt(sumasq(sh) * sumbsq(sh)))
                else
                    corrs(sh,idir) = 0.
                endif
            end do
        end do
    end subroutine conical_fsc_reference

end module simple_image_tester
