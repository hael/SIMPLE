!@descr: phase-randomized FSC: the correction, its guards and crossings, masking by multiplication, keyed-draw repeatability
module simple_fsc_tester
use iso_fortran_env,      only: int64
use ieee_arithmetic,      only: ieee_is_finite
use simple_string,        only: string
use simple_image,         only: image
use simple_fsc,           only: phase_rand_fsc, phase_rand_onset, correct_phase_rand_fsc
use simple_defs,          only: dp, PI
use simple_defs_fsc,      only: FSC_PHASE_SEED, FSC_RANDOMIZED_WARN, FSC_CORR_PHASE_RANDOMIZATION, &
    &FSC_CORR_NONE_NO_ONSET, FSC_CORR_NONE_NO_MASK, FSC_CORR_NONE_UNMASKED_FINER
use simple_estimate_ssnr, only: get_resolution
use simple_test_utils,    only: assert_true, assert_false, assert_real, assert_int, enter_fixture, leave_fixture, &
    &tests_failed, set_fixed_seed, fix_test_seed
!$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads, omp_get_num_threads, omp_get_dynamic, omp_set_dynamic
implicit none
private
public :: run_all_fsc_tests
integer,        parameter :: BOX=48, NSH=BOX/2, TEST_THREADS=3, NSPREAD=20
integer(int64), parameter :: FIXED_SEED=20261124_int64
real,           parameter :: TOL=2.e-6, SMALL_RADIUS=6., SMALL_CENTRE(3)=[0.,0.,10.]

type :: fsc_curves
    real, allocatable :: corrected(:), masked(:), randomized(:), unmasked(:)
    integer           :: onset = 0, status = -1
    logical           :: warning = .false.
end type fsc_curves

contains

    subroutine run_all_fsc_tests()
        class(image), allocatable :: even, odd, mask
        type(fsc_curves)          :: serial_reference
        type(string)              :: cwd_saved, fixture_root
        integer                   :: previous_threads, nfail_before
        logical                   :: previous_dynamic
        real, allocatable         :: before_even(:,:,:), before_odd(:,:,:), before_mask(:,:,:)
        real, pointer             :: pixels(:,:,:)
        write(*,'(A)') '**** running all FSC tests ****'
        write(*,'(A,1X,I0)') 'FSC_TEST_SEED',FIXED_SEED
        previous_threads=1
        previous_dynamic=.false.
        !$ previous_threads=omp_get_max_threads()
        !$ previous_dynamic=omp_get_dynamic()
        !$ call omp_set_dynamic(.false.)
        nfail_before=tests_failed
        call enter_fixture('tmp_fsc_phase',cwd_saved,fixture_root)
        allocate(even,odd,mask)
        call make_fixture(even,odd,mask)
        call even%get_rmat_ptr(pixels)
        before_even=pixels
        call odd%get_rmat_ptr(pixels)
        before_odd=pixels
        call mask%get_rmat_ptr(pixels)
        before_mask=pixels
        call test_serial_fsc(even,odd,mask,serial_reference)
        call test_seed_sensitivity(even,odd,mask,serial_reference)
        call test_threaded_fsc(even,odd,mask,serial_reference)
        call test_process_rng_independence(even,odd,mask,serial_reference)
        call test_input_isolation(even,odd,mask,before_even,before_odd,before_mask)
        call test_no_crossing_fallback(even,mask)
        call test_no_mask(even,odd)
        call test_unmasked_finer(even,odd)
        call test_constructed_guards()
        call report_seed_spread(even,odd,mask)
        call even%kill
        call odd%kill
        call mask%kill
        deallocate(even,odd,mask)
        !$ call omp_set_num_threads(previous_threads)
        !$ call omp_set_dynamic(previous_dynamic)
        call fix_test_seed()
        call leave_fixture(cwd_saved,fixture_root,nfail_before)
    end subroutine run_all_fsc_tests

    subroutine test_serial_fsc(even,odd,mask,a)
        class(image), intent(in)      :: even,odd,mask
        type(fsc_curves), intent(out) :: a
        type(fsc_curves)              :: b
        integer                       :: k,onset
        real                          :: expected,denominator
        write(*,'(A)') 'test_serial_fsc'
        !$ call omp_set_num_threads(1)
        call seeded_curves(even,odd,mask,FIXED_SEED,a)
        call seeded_curves(even,odd,mask,FIXED_SEED,b)
        call report_repeat('serial',1,a,b)
        call assert_repeat(a,b,'serial fixed seed')
        call assert_reference_curves(even,odd,mask,a)
        call assert_true(all(ieee_is_finite(a%corrected)), 'corrected FSC is finite')
        onset=0
        do k=2,NSH
            if(a%unmasked(k)<0.8)then
                onset=k
                exit
            endif
        enddo
        call assert_true(onset>=2.and.onset<=NSH-2,'fixture exercises the phase-randomization branch')
        call assert_int(onset,a%onset,'the returned onset is the first shell from 2 with unmasked FSC below 0.8')
        call assert_int(FSC_CORR_PHASE_RANDOMIZATION,a%status,'the fixture takes the corrected curve')
        if(onset>=2.and.onset<=NSH-2)then
            do k=1,NSH
                expected=a%masked(k)
                if(k>=onset+2)then
                    denominator=1.-a%randomized(k)
                    expected=0.
                    if(a%masked(k)>=a%randomized(k).and.denominator>tiny(1.)) &
                        expected=max(0.,min(1.,(a%masked(k)-a%randomized(k))/denominator))
                endif
                call assert_real(expected,a%corrected(k),TOL,'FSC follows solvent-correction equation')
            enddo
        endif
    end subroutine test_serial_fsc

    subroutine test_seed_sensitivity(even,odd,mask,a)
        class(image), intent(in)     :: even,odd,mask
        type(fsc_curves), intent(in) :: a
        type(fsc_curves)             :: b
        write(*,'(A)') 'test_seed_sensitivity'
        call seeded_curves(even,odd,mask,FIXED_SEED+1_int64,b)
        call report_repeat('changed_seed',1,a,b)
        call assert_real(0.,maxval(abs(a%unmasked-b%unmasked)),TOL,'seed leaves unmasked FSC unchanged')
        call assert_real(0.,maxval(abs(a%masked-b%masked)),TOL,'seed leaves masked FSC unchanged')
        call assert_true(maxval(abs(a%randomized-b%randomized))>1.e-5,'a different seed changes the random-phase estimate')
    end subroutine test_seed_sensitivity

    subroutine test_threaded_fsc(even,odd,mask,serial_reference)
        class(image), intent(in)     :: even,odd,mask
        type(fsc_curves), intent(in) :: serial_reference
        type(fsc_curves)             :: a,b
        integer                      :: actual
        write(*,'(A)') 'test_threaded_fsc'
        !$ call omp_set_num_threads(TEST_THREADS)
        actual=1
        !$omp parallel default(shared) num_threads(TEST_THREADS)
        !$omp single
        !$ actual=omp_get_num_threads()
        !$omp end single
        !$omp end parallel
        !$ call assert_int(TEST_THREADS,actual,'FSC repeatability exercises the requested OpenMP team')
        call seeded_curves(even,odd,mask,FIXED_SEED,a)
        call seeded_curves(even,odd,mask,FIXED_SEED,b)
        call report_repeat('threaded',actual,a,b)
        call assert_repeat(a,b,'parallel fixed seed')
        call assert_repeat(serial_reference,a,'keyed phase thread-count invariance')
        !$ call omp_set_num_threads(1)
    end subroutine test_threaded_fsc

    ! the draw is the seed's alone: the state of the process generator does not move it
    subroutine test_process_rng_independence(even,odd,mask,serial_reference)
        class(image), intent(in)     :: even,odd,mask
        type(fsc_curves), intent(in) :: serial_reference
        type(fsc_curves)             :: a
        real                         :: burn(17)
        write(*,'(A)') 'test_process_rng_independence'
        call set_fixed_seed(4242,propagate=.true.)
        call random_number(burn)
        call seeded_curves(even,odd,mask,FIXED_SEED,a)
        call assert_repeat(serial_reference,a,'another process seed and draws before the call')
    end subroutine test_process_rng_independence

    subroutine test_input_isolation(even,odd,mask,before_even,before_odd,before_mask)
        class(image), intent(in) :: even,odd,mask
        real, intent(in)         :: before_even(:,:,:),before_odd(:,:,:),before_mask(:,:,:)
        real, pointer            :: pixels(:,:,:)
        write(*,'(A)') 'test_input_isolation'
        call even%get_rmat_ptr(pixels)
        call assert_real(0.,maxval(abs(pixels-before_even)),0.,'even input remains unchanged')
        call odd%get_rmat_ptr(pixels)
        call assert_real(0.,maxval(abs(pixels-before_odd)),0.,'odd input remains unchanged')
        call mask%get_rmat_ptr(pixels)
        call assert_real(0.,maxval(abs(pixels-before_mask)),0.,'mask pixels remain unchanged')
    end subroutine test_input_isolation

    subroutine test_no_crossing_fallback(even,mask)
        class(image), intent(in) :: even,mask
        type(fsc_curves)         :: a
        write(*,'(A)') 'test_no_crossing_fallback'
        call seeded_curves(even,even,mask,FIXED_SEED,a)
        call assert_true(all(a%unmasked>0.99),'identical half maps never cross the onset threshold')
        call assert_int(0,a%onset,'no onset is reported')
        call assert_int(FSC_CORR_NONE_NO_ONSET,a%status,'no onset: none_no_onset')
        call assert_real(0.,maxval(abs(a%corrected-a%unmasked)),TOL,'no-onset fallback uses unmasked FSC')
        call assert_real(0.,maxval(abs(a%randomized)),0.,'no-onset fallback never randomizes')
        call assert_false(a%warning,'no-onset fallback sets no mask warning')
    end subroutine test_no_crossing_fallback

    ! a mask without a voxel above 0.5 is no mask: the unmasked curve, nothing masked
    subroutine test_no_mask(even,odd)
        class(image), intent(in)  :: even,odd
        class(image), allocatable :: weak
        type(fsc_curves)          :: a
        write(*,'(A)') 'test_no_mask'
        allocate(weak)
        call weak%new([BOX,BOX,BOX],1.,wthreads=.false.)
        weak = 0.5
        call seeded_curves(even,odd,weak,FIXED_SEED,a)
        call assert_int(FSC_CORR_NONE_NO_MASK,a%status,'a mask at 0.5 everywhere: none_no_mask')
        call assert_real(0.,maxval(abs(a%corrected-a%unmasked)),0.,'no mask: the corrected curve is the unmasked one')
        call assert_real(0.,maxval(abs(a%masked))+maxval(abs(a%randomized)),0.,'no mask: nothing masked or randomized')
        call weak%kill
        deallocate(weak)
    end subroutine test_no_mask

    ! a mask over a tenth of the particle, on its smooth flank, cuts its fine features: the unmasked curve crosses
    ! 0.143 beyond the corrected one and is taken instead
    subroutine test_unmasked_finer(even,odd)
        class(image), intent(in)  :: even,odd
        class(image), allocatable :: small
        type(fsc_curves)          :: a
        real                      :: res(NSH),u05,u0143
        integer                   :: k
        write(*,'(A)') 'test_unmasked_finer'
        allocate(small)
        call soft_sphere(small,SMALL_CENTRE,SMALL_RADIUS,2.)
        write(*,'(A,1X,F8.4)') 'FSC_SMALL_MASK_FRACTION_OF_PARTICLE',sum(small%get_rmat())/particle_volume()
        call assert_true(abs(sum(small%get_rmat())/particle_volume()-0.1)<0.03,'the small mask covers a tenth of the particle')
        call seeded_curves(even,odd,small,FIXED_SEED,a)
        do k=1,NSH
            res(k)=real(k)
        enddo
        call get_resolution(a%unmasked,res,u05,u0143)
        write(*,'(A,1X,I0,1X,F6.1)') 'FSC_SMALL_MASK_STATUS',a%status,u0143
        call assert_int(FSC_CORR_NONE_UNMASKED_FINER,a%status,'a mask over a tenth of the particle: none_unmasked_finer')
        call assert_real(0.,maxval(abs(a%corrected-a%unmasked)),0.,'unmasked finer: the corrected curve is the unmasked one')
        call assert_true(maxval(abs(a%randomized))>0.,'unmasked finer: every curve was computed')
        call small%kill
        deallocate(small)
    end subroutine test_unmasked_finer

    ! constructed curves: the correction from onset + 2, the crossing rule of get_resolution, the guard and the warning
    subroutine test_constructed_guards()
        real, allocatable :: u(:),t(:),n(:),c(:)
        integer           :: status,k,last_above
        logical           :: warning
        write(*,'(A)') 'test_constructed_guards'
        allocate(u(40),t(40),n(40))
        ! t above 0.143 to shell 20, below on 21-24, above on 25-27, below from 28; no randomized signal
        t = 0.05
        t(1:20) = 0.9
        t(25:27) = 0.5
        n = 0.
        u = t
        u(19:) = 0.05                                   ! the unmasked curve crosses at 18
        call correct_phase_rand_fsc(u,t,n,5,c,status,warning)
        call assert_int(FSC_CORR_PHASE_RANDOMIZATION,status,'twice-crossing curve: corrected')
        call assert_int(20,crossing(c),'twice-crossing curve: the reported shell is the one before the first fall')
        last_above=0
        do k=1,size(c)
            if(c(k)>=0.143)last_above=k
        enddo
        call assert_int(27,last_above,'the fixture tells the rules apart: the last shell above is 27')
        ! the randomized curve is read at shell 20, not 27
        n(27)=0.3
        t(27)=0.6
        call correct_phase_rand_fsc(u,t,n,5,c,status,warning)
        call assert_false(warning,'randomized curve high at shell 27 only: no warning')
        n(20)=FSC_RANDOMIZED_WARN
        t(20)=0.95
        call correct_phase_rand_fsc(u,t,n,5,c,status,warning)
        call assert_int(20,crossing(c),'the randomized curve at the threshold keeps the crossing')
        call assert_false(warning,'randomized curve at exactly 0.10 at the crossing: no warning')
        n(20)=FSC_RANDOMIZED_WARN+1.e-4
        call correct_phase_rand_fsc(u,t,n,5,c,status,warning)
        call assert_true(warning,'randomized curve above 0.10 at the crossing: warning')
        call assert_int(FSC_CORR_PHASE_RANDOMIZATION,status,'the warning keeps the corrected curve')
        ! the unmasked-finer guard compares shell 20: an unmasked crossing at 22 replaces the curve
        n(20)=0.
        u = 0.9
        u(23:) = 0.05
        call correct_phase_rand_fsc(u,t,n,5,c,status,warning)
        call assert_int(FSC_CORR_NONE_UNMASKED_FINER,status,'unmasked crossing at 22 beyond the corrected 20: guard')
        call assert_real(0.,maxval(abs(c-u)),0.,'guard: the corrected curve is the unmasked one')
        u(21:) = 0.05
        call correct_phase_rand_fsc(u,t,n,5,c,status,warning)
        call assert_int(FSC_CORR_PHASE_RANDOMIZATION,status,'unmasked crossing at 20, equal to the corrected: no guard')
        ! the correction starts at onset + 2 and is zero where the randomized curve exceeds the masked one
        u = 0.95
        u(10:) = 0.1
        t = 0.6
        n = 0.2
        n(30) = 0.7
        call correct_phase_rand_fsc(u,t,n,10,c,status,warning)
        call assert_real(0.,maxval(abs(c(1:11)-t(1:11))),0.,'the masked curve up to onset + 1')
        call assert_real(0.5,c(12),TOL,'(t - n)/(1 - n) from onset + 2')
        call assert_real(0.,c(30),0.,'zero where the randomized curve exceeds the masked one')
        call correct_phase_rand_fsc(u,t,n,size(u)-1,c,status,warning)
        call assert_int(FSC_CORR_NONE_NO_ONSET,status,'an onset after shell size-2: none_no_onset')
        ! the onset: the first shell from 2 below 0.8; shell 1 never counts, 0.8 itself is not below
        u = 0.9
        u(1) = 0.5
        u(7) = 0.8
        u(9) = 0.79
        call assert_int(9,phase_rand_onset(u),'onset: the first shell from 2 strictly below 0.8')
        u = 0.9
        call assert_int(0,phase_rand_onset(u),'onset: none when the unmasked curve stays at or above 0.8')
        deallocate(u,t,n)
    end subroutine test_constructed_guards

    ! reported: the spread of the corrected FSC=0.143 shell over NSPREAD seeds on this fixture
    subroutine report_seed_spread(even,odd,mask)
        class(image), intent(in) :: even,odd,mask
        type(fsc_curves)         :: a
        integer                  :: s,shells(NSPREAD)
        do s=1,NSPREAD
            call seeded_curves(even,odd,mask,int(s,int64),a)
            shells(s)=crossing(a%corrected)
        enddo
        write(*,'(A,1X,I0,1X,A,1X,I0,1X,I0,1X,A,1X,*(I0,1X))') 'FSC_SEED_SPREAD',NSPREAD,'min_max',minval(shells), &
            &maxval(shells),'shells',shells
        call seeded_curves(even,odd,mask,FSC_PHASE_SEED,a)
        write(*,'(A,1X,I0)') 'FSC_PHASE_SEED_SHELL',crossing(a%corrected)
    end subroutine report_seed_spread

    integer function crossing(curve)
        real, intent(in) :: curve(:)
        real, allocatable :: shells(:)
        real :: s05,s0143
        integer :: k
        shells=[(real(k),k=1,size(curve))]
        call get_resolution(curve,shells,s05,s0143)
        crossing=nint(s0143)
    end function crossing

    subroutine make_fixture(even,odd,mask)
        class(image), intent(inout) :: even,odd,mask
        real, pointer               :: ep(:,:,:),op(:,:,:)
        real                        :: x,y,z,signal
        integer                     :: i,j,k
        call even%new([BOX,BOX,BOX],1.,wthreads=.false.)
        call odd%new([BOX,BOX,BOX],1.,wthreads=.false.)
        call even%get_rmat_ptr(ep)
        call odd%get_rmat_ptr(op)
        do k=1,BOX
            do j=1,BOX
                do i=1,BOX
                    x=real(i)-0.5*real(BOX+1)
                    y=real(j)-0.5*real(BOX+1)
                    z=real(k)-0.5*real(BOX+1)
                    signal=2.*exp(-(x*x+y*y+z*z)/36.)+exp(-((x-6.)**2+(y+3.)**2+z*z)/12.) &
                        +2.*exp(-((x+5.)**2+(y-4.)**2+(z+2.)**2)/4.)
                    ep(i,j,k)=signal+0.35*fixture_noise(i,j,k,17)
                    op(i,j,k)=signal+0.35*fixture_noise(i,j,k,7919)
                enddo
            enddo
        enddo
        call soft_sphere(mask,[0.,0.,0.],13.,4.)
    end subroutine make_fixture

    ! a sphere of radius r about centre (voxels from the box centre) with a raised-cosine edge of width w
    subroutine soft_sphere(img,centre,r,w)
        class(image), intent(inout) :: img
        real,         intent(in)    :: centre(3),r,w
        real, pointer               :: mp(:,:,:)
        real                        :: d
        integer                     :: i,j,k
        call img%new([BOX,BOX,BOX],1.,wthreads=.false.)
        call img%get_rmat_ptr(mp)
        do k=1,BOX
            do j=1,BOX
                do i=1,BOX
                    d=norm2([real(i),real(j),real(k)]-0.5*real(BOX+1)-centre)
                    mp(i,j,k)=0.
                    if(d<r)then
                        mp(i,j,k)=1.
                    else if(d<r+w)then
                        mp(i,j,k)=0.5*(1.+cos(PI*(d-r)/w))
                    endif
                enddo
            enddo
        enddo
    end subroutine soft_sphere

    ! the particle's volume: the fixture mask's integral
    real function particle_volume()
        class(image), allocatable :: m
        allocate(m)
        call soft_sphere(m,[0.,0.,0.],13.,4.)
        particle_volume=sum(m%get_rmat())
        call m%kill
        deallocate(m)
    end function particle_volume

    pure real function fixture_noise(i,j,k,offset) result(value)
        integer, intent(in) :: i,j,k,offset
        integer(int64)      :: n
        n=modulo(104729_int64*i+13007_int64*j+8191_int64*k+16381_int64*offset,2147483647_int64)
        n=modulo(n*n+104729_int64,2147483647_int64)
        n=modulo(n*48271_int64,2147483647_int64)
        value=real(real(n,dp)/2147483647._dp)-0.5
    end function fixture_noise

    subroutine seeded_curves(even,odd,mask,seed,curves)
        class(image), intent(in)      :: even,odd,mask
        integer(int64), intent(in)    :: seed
        type(fsc_curves), intent(out) :: curves
        call phase_rand_fsc(even,odd,mask,1,seed,NSH,curves%corrected,curves%masked,curves%randomized,curves%unmasked, &
            &curves%onset,curves%status,curves%warning)
    end subroutine seeded_curves

    ! the unmasked and masked curves by independent shell sums of the Fourier transforms of the halves and of the
    ! halves times the mask
    subroutine assert_reference_curves(even,odd,mask,curves)
        class(image), intent(in)     :: even,odd,mask
        type(fsc_curves), intent(in) :: curves
        call assert_real(0.,maxval(abs(shell_sum_fsc(even,odd,.false.)-curves%unmasked)),TOL, &
            &'unmasked FSC matches independent shell sums')
        call assert_real(0.,maxval(abs(shell_sum_fsc(even,odd,.true.)-curves%masked)),TOL, &
            &'masked FSC matches independent shell sums of the halves times the mask')
    contains
        function shell_sum_fsc(e_in,o_in,l_mask) result(fsc)
            class(image), intent(in)  :: e_in,o_in
            logical,      intent(in)  :: l_mask
            real                      :: fsc(NSH)
            class(image), allocatable :: e,o
            real(dp)                  :: sums(3,NSH)
            complex(dp)               :: x,y
            integer                   :: h,k,l,j,py,pz
            allocate(e,o)
            call e%copy(e_in)
            call o%copy(o_in)
            if( l_mask )then
                call e%mul(mask)
                call o%mul(mask)
            endif
            call e%fft
            call o%fft
            sums=0._dp
            do pz=1,BOX
                l=modulo(pz-1+BOX/2,BOX)-BOX/2
                do py=1,BOX
                    k=modulo(py-1+BOX/2,BOX)-BOX/2
                    do h=0,BOX/2
                        j=nint(sqrt(real(h*h+k*k+l*l,dp)))
                        if( j<1 .or. j>NSH ) cycle
                        x=e%get_cmat_at(h+1,py,pz)
                        y=o%get_cmat_at(h+1,py,pz)
                        sums(:,j)=sums(:,j)+[real(x*conjg(y),dp),abs(x)**2,abs(y)**2]
                    enddo
                enddo
            enddo
            fsc=0.
            do j=1,NSH
                if( min(sums(2,j),sums(3,j))>0._dp ) fsc(j)=real(sums(1,j)/sqrt(sums(2,j)*sums(3,j)))
            enddo
            call e%kill
            call o%kill
            deallocate(e,o)
        end function shell_sum_fsc
    end subroutine assert_reference_curves

    subroutine assert_repeat(a,b,label)
        type(fsc_curves), intent(in) :: a,b
        character(len=*), intent(in) :: label
        call assert_real(0.,maxval(abs(a%unmasked-b%unmasked)),TOL,label//': unmasked')
        call assert_real(0.,maxval(abs(a%masked-b%masked)),TOL,label//': masked')
        call assert_real(0.,maxval(abs(a%randomized-b%randomized)),TOL,label//': randomized')
        call assert_real(0.,maxval(abs(a%corrected-b%corrected)),TOL,label//': corrected')
        call assert_int(a%status,b%status,label//': outcome')
    end subroutine assert_repeat

    subroutine report_repeat(label,threads,a,b)
        character(len=*), intent(in) :: label
        integer, intent(in)          :: threads
        type(fsc_curves), intent(in) :: a,b
        integer                      :: k
        write(*,'(A,1X,A,1X,I0,4(1X,ES12.4))')'FSC_REPRO',label,threads, &
            maxval(abs(a%unmasked-b%unmasked)),maxval(abs(a%masked-b%masked)), &
            maxval(abs(a%randomized-b%randomized)),maxval(abs(a%corrected-b%corrected))
        write(*,'(A,1X,A,2(1X,I0))')'FSC_CROSSING',label,crossing(a%corrected),crossing(b%corrected)
        do k=1,NSH
            write(*,'(A,1X,A,1X,I0,1X,I0,8(1X,ES16.8))')'FSC_SHELL',label,threads,k, &
                a%unmasked(k),b%unmasked(k),a%masked(k),b%masked(k), &
                a%randomized(k),b%randomized(k),a%corrected(k),b%corrected(k)
        enddo
    end subroutine report_repeat
end module simple_fsc_tester
