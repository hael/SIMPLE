!@descr: tests of the particle preparation on a device: the double-precision reference against the host's chain, the GPU device against the reference
module simple_ptcl_prep_device_tester
use, intrinsic :: iso_fortran_env,   only: int64
use simple_defs,                     only: sp, dp, PI, COSMSKHALFWIDTH
use simple_cartesian_fourier,        only: extract_native_fourier_plane
use simple_compute_route,            only: gpu_route_built
use simple_ctf,                      only: ctf
use simple_gpu_array_device,         only: gpu_array
use simple_gpu_budget,               only: gpu_budget
use simple_gpu_device,               only: gpu_device
use simple_gpu_traffic,              only: gpu_traffic, GPU_FETCHED_PTCLS, GPU_SENT_IMAGES
use simple_image,                    only: image
use simple_memoize_ft_maps,          only: memoize_ft_maps, forget_ft_maps
use simple_ptcl_prep_device,         only: ptcl_prep_device, ptcl_prep_setup, PREP_NSCALARS, PREP_SC_SHX, PREP_SC_SHY, PREP_SC_WL,&
    &PREP_SC_CS, PREP_SC_DFSUM, PREP_SC_DFDIFF, PREP_SC_ANGAST, PREP_SC_PHSHIFT, PREP_SC_AMP, PREP_SC_CTF, PREP_SC_MSK,&
    &PREP_SC_NOISE, PREP_CTF_NONE, PREP_CTF_SIGN, PREP_CTF_ABS
use simple_ptcl_prep_device_factory, only: make_ptcl_prep_device
use simple_rnd,                      only: ran3, gasdev
use simple_test_pftc_ref_fixture,    only: reference_prepare
use simple_test_utils,               only: assert_true, assert_int, set_fixed_seed
use simple_type_defs,                only: ctfparams, ctfvars, CTFFLAG_NO, CTFFLAG_YES, CTFFLAG_FLIP
implicit none

public :: run_all_ptcl_prep_tests, run_all_ptcl_prep_matrix_tests
private

integer,        parameter :: PREP_SEED = 20261217
real,           parameter :: SMPD = 1.2, SHIFT_THRESHOLD = 0.001
! relative rms of a particle's polar transform and observation: the reference against the host's float32 chain,
! and the device against the reference below the crop's last shell and on it; the transfer magnitude's largest
! difference; a particle's power a shell, relative
real(dp),       parameter :: HOST_PFT_TOL = 4.d-6, HOST_OBS_TOL = 3.d-5
real(dp),       parameter :: DEV_PFT_TOL = 1.d-5, DEV_LAST_TOL = 4.d-6, DEV_OBS_TOL = 1.5d-6
real(dp),       parameter :: DEV_CTF_TOL = 1.5d-4, DEV_POWER_TOL = 4.d-6
! the device's memory in the case that must cut a batch into chunks
integer(int64), parameter :: SMALL_GPU_BYTES = 268435456_int64
! a transfer function's magnitude below which a coefficient's sign may fall either way in float32
real(dp),       parameter :: SIGN_AMBIGUOUS  = 1.d-5

! one fixture: the boxes, the rings, the particles and their numbers
type :: prep_case
    integer                      :: box = 64, nc = 48, pftsz = 40, kfromto(2) = [2,20], n = 6, ctfflag = CTFFLAG_YES
    real                         :: msk(2) = [18., 21.] ! the two masks' radii in cropped pixels
    real,            allocatable :: imgs(:,:,:), scalars(:,:), shifts(:,:)
    logical,         allocatable :: lmsk(:,:,:,:)       ! (box, box, 1, 2) the two masks of the raw box
    integer,         allocatable :: region(:)
    type(ctfparams), allocatable :: ctfparms(:)         ! at the cropped box's sampling
end type prep_case

contains

    subroutine run_all_ptcl_prep_tests()
        type(prep_case) :: pc
        call make_case(pc, 64, 48, CTFFLAG_YES, 6)
        call test_reference_against_host(pc, 'cropped, CTF yes')
        call test_device(pc, 'cropped, CTF yes', 0)
    end subroutine run_all_ptcl_prep_tests

    subroutine run_all_ptcl_prep_matrix_tests()
        integer,          parameter :: FLAGS(3)      = [CTFFLAG_YES, CTFFLAG_FLIP, CTFFLAG_NO]
        character(len=4), parameter :: FLAG_NAMES(3) = ['yes ', 'flip', 'no  ']
        type(prep_case) :: pc
        integer         :: ic, icrop
        do icrop = 1, 2
            do ic = 1, 3
                call make_case(pc, 64, merge(48, 64, icrop == 1), FLAGS(ic), 6)
                call test_reference_against_host(pc, trim(merge('cropped  ', 'uncropped', icrop == 1))//', CTF '//trim(FLAG_NAMES(ic)))
                call test_device(pc, trim(merge('cropped  ', 'uncropped', icrop == 1))//', CTF '//trim(FLAG_NAMES(ic)), 0)
            enddo
        enddo
        ! the last shell of the cropped box, whose window wraps
        call make_case(pc, 64, 48, CTFFLAG_YES, 4, kto=24)
        call test_reference_against_host(pc, 'rings to the last shell')
        call test_device(pc, 'rings to the last shell', 0)
        ! more particles than a chunk holds, with a share that makes the chunks small
        call make_case(pc, 96, 64, CTFFLAG_YES, 23)
        call test_device(pc, 'several chunks', 1)
    end subroutine run_all_ptcl_prep_matrix_tests

    ! blobs about the centre under white noise with an offset, random shifts (the first below the host's
    ! threshold), defoci and both masks
    subroutine make_case( pc, box, nc, ctfflag, n, kto )
        type(prep_case),   intent(out) :: pc
        integer,           intent(in)  :: box, nc, ctfflag, n
        integer, optional, intent(in)  :: kto
        type(ctf)     :: tfun
        type(ctfvars) :: cv
        real          :: cx, cy, amp, r2, crop, shvec(2), smpd_c
        integer       :: i, ib, ix, iy, m
        call set_fixed_seed(PREP_SEED + box + nc + ctfflag)
        pc%box     = box
        pc%nc      = nc
        pc%n       = n
        pc%ctfflag = ctfflag
        pc%pftsz   = 40
        pc%kfromto = [2, nc/2 - 4]
        if( present(kto) ) pc%kfromto(2) = kto
        pc%msk     = [0.375, 0.44] * real(nc)
        crop       = real(nc) / real(box)
        smpd_c     = SMPD / crop
        allocate(pc%imgs(box,box,n), pc%scalars(PREP_NSCALARS,n), pc%shifts(2,n), pc%lmsk(box,box,1,2), pc%region(n), pc%ctfparms(n))
        do m = 1, 2
            do iy = 1, box
                do ix = 1, box
                    pc%lmsk(ix,iy,1,m) = real(ix - 1 - box/2)**2 + real(iy - 1 - box/2)**2 <= (pc%msk(m) / crop)**2
                enddo
            enddo
        enddo
        pc%scalars = 0.
        do i = 1, n
            pc%imgs(:,:,i) = 3.
            do ib = 1, 10
                cx  = real(box/2 + 1) + 0.25 * real(box) * (ran3() - 0.5)
                cy  = real(box/2 + 1) + 0.25 * real(box) * (ran3() - 0.5)
                amp = 0.5 + ran3()
                do iy = 1, box
                    do ix = 1, box
                        r2 = (real(ix) - cx)**2 + (real(iy) - cy)**2
                        pc%imgs(ix,iy,i) = pc%imgs(ix,iy,i) + amp * exp(-r2 / 10.)
                    enddo
                enddo
            enddo
            do iy = 1, box
                do ix = 1, box
                    pc%imgs(ix,iy,i) = pc%imgs(ix,iy,i) + 0.7 * gasdev()
                enddo
            enddo
            pc%shifts(:,i) = 6. * [ran3() - 0.5, ran3() - 0.5]
            if( i == 1 ) pc%shifts(:,i) = [4.e-4, -7.e-4] / crop
            pc%region(i) = mod(i, 2)
            ! the numbers as the host's chain takes them: the shift on the cropped box, none below its threshold
            shvec = -pc%shifts(:,i) * crop
            if( abs(shvec(1)) > SHIFT_THRESHOLD .or. abs(shvec(2)) > SHIFT_THRESHOLD )then
                pc%scalars(PREP_SC_SHX,i) = shvec(1) * 2. * PI / real(nc)
                pc%scalars(PREP_SC_SHY,i) = shvec(2) * 2. * PI / real(nc)
            endif
            pc%ctfparms(i)%smpd    = smpd_c
            pc%ctfparms(i)%kv      = 300.
            pc%ctfparms(i)%cs      = 2.7
            pc%ctfparms(i)%fraca   = 0.1
            pc%ctfparms(i)%dfx     = 1.0 + 1.5 * ran3()
            pc%ctfparms(i)%dfy     = pc%ctfparms(i)%dfx + 0.15 * ran3()
            pc%ctfparms(i)%angast  = 180. * ran3()
            pc%ctfparms(i)%phshift = 0.
            pc%ctfparms(i)%ctfflag = ctfflag
            pc%scalars(PREP_SC_CTF,i) = PREP_CTF_NONE
            if( ctfflag /= CTFFLAG_NO )then
                tfun = ctf(smpd_c, pc%ctfparms(i)%kv, pc%ctfparms(i)%cs, pc%ctfparms(i)%fraca)
                call tfun%init(pc%ctfparms(i)%dfx, pc%ctfparms(i)%dfy, pc%ctfparms(i)%angast)
                cv = tfun%get_ctfvars(pc%ctfparms(i)%phshift)
                pc%scalars(PREP_SC_WL,i)      = cv%wl
                pc%scalars(PREP_SC_CS,i)      = 0.5 * cv%wl * cv%wl * cv%cs
                pc%scalars(PREP_SC_DFSUM,i)   = cv%dfx + cv%dfy
                pc%scalars(PREP_SC_DFDIFF,i)  = cv%dfx - cv%dfy
                pc%scalars(PREP_SC_ANGAST,i)  = cv%angast
                pc%scalars(PREP_SC_PHSHIFT,i) = cv%phshift
                pc%scalars(PREP_SC_AMP,i)     = cv%amp_contr_const
                pc%scalars(PREP_SC_CTF,i)     = merge(PREP_CTF_SIGN, PREP_CTF_ABS, ctfflag == CTFFLAG_YES)
            endif
            pc%scalars(PREP_SC_MSK,i)   = pc%msk(1 + pc%region(i))
            pc%scalars(PREP_SC_NOISE,i) = real(pc%region(i))
        enddo
    end subroutine make_case

    ! particle i of the case in double: its polar transform, transfer magnitude and observation plane
    subroutine reference_particle( pc, i, pft, ctfabs, plane, cmin )
        type(prep_case), intent(in)  :: pc
        integer,         intent(in)  :: i
        complex(dp),     intent(out) :: pft(pc%pftsz,pc%kfromto(1):pc%kfromto(2)), plane(0:pc%nc/2,-pc%nc/2:pc%nc/2-1)
        real(dp),        intent(out) :: ctfabs(pc%pftsz,pc%kfromto(1):pc%kfromto(2)), cmin
        call reference_prepare(pc%box, pc%nc, real(pc%imgs(:,:,i), dp), .not. pc%lmsk(:,:,1,1+pc%region(i)), real(pc%scalars(:,i), dp),&
            &nint(COSMSKHALFWIDTH), pc%pftsz, pc%kfromto, pft, ctfabs, plane, cmin)
    end subroutine reference_particle

    ! The reference prepares a particle as the host's chain does: the polar transform of the alignment image and
    ! the observation's plane within float32
    subroutine test_reference_against_host( pc, label )
        type(prep_case),  intent(in) :: pc
        character(len=*), intent(in) :: label
        type(image) :: img, imgc, imgpd, obs
        type(ctf)   :: tfun
        complex,     allocatable :: pft4(:,:), plane4(:,:)
        complex(dp), allocatable :: pft8(:,:), plane8(:,:)
        real(dp),    allocatable :: ctf8(:,:)
        real,        allocatable :: rmat(:,:,:)
        real(dp) :: num, den, worst_pft, worst_obs, cmin, onum, oden
        real     :: shvec(2), crop, edge_mean, sdev_noise
        integer  :: i, h, k, pdim(3), lims2(2,2), r, nskip
        write(*,'(A)') 'test_reference_against_host: '//label
        crop = real(pc%nc) / real(pc%box)
        pdim = [pc%pftsz, pc%kfromto(1), pc%kfromto(2)]
        r    = pc%nc / 2
        lims2(1,:) = [-r, r]
        lims2(2,:) = [-r, r]
        allocate(pft4(pc%pftsz,pc%kfromto(1):pc%kfromto(2)), pft8(pc%pftsz,pc%kfromto(1):pc%kfromto(2)),&
            &ctf8(pc%pftsz,pc%kfromto(1):pc%kfromto(2)), plane8(0:r,-r:r-1), rmat(pc%box,pc%box,1))
        call img%new([pc%box,pc%box,1], SMPD)
        call imgc%new([pc%nc,pc%nc,1], SMPD / crop)
        call obs%new([pc%nc,pc%nc,1], SMPD / crop)
        call imgpd%new([2*pc%nc,2*pc%nc,1], SMPD / crop)
        call imgc%memoize_mask_coords
        call memoize_ft_maps([pc%nc,pc%nc,1], SMPD / crop)
        call imgpd%memoize4polarize_oversamp(pdim)
        worst_pft = 0._dp
        worst_obs = 0._dp
        nskip     = 0
        do i = 1, pc%n
            call reference_particle(pc, i, pft8, ctf8, plane8, cmin)
            ! the alignment image
            rmat(:,:,1) = pc%imgs(:,:,i)
            call img%set_rmat(rmat, .false.)
            shvec = -pc%shifts(:,i) * crop
            if( pc%ctfflag == CTFFLAG_YES )then
                tfun = ctf(pc%ctfparms(i)%smpd, pc%ctfparms(i)%kv, pc%ctfparms(i)%cs, pc%ctfparms(i)%fraca)
                call img%norm_noise_fft_clip_shift_ctf_flip(pc%lmsk(:,:,:,1+pc%region(i)), imgc, shvec, tfun, pc%ctfparms(i))
            else
                call img%norm_noise_fft_clip_shift(pc%lmsk(:,:,:,1+pc%region(i)), imgc, shvec)
            endif
            call imgc%ifft_mask_pad_fft(pc%msk(1+pc%region(i)), imgpd)
            call imgpd%polarize_oversamp(pdim, pft4)
            num = sum(abs(pft8 - cmplx(pft4, kind=dp))**2)
            den = sum(abs(pft8)**2)
            if( pc%ctfflag == CTFFLAG_YES .and. cmin < SIGN_AMBIGUOUS )then
                nskip = nskip + 1
            else
                worst_pft = max(worst_pft, sqrt(num / den))
            endif
            ! the observation
            call img%set_rmat(rmat, .false.)
            if( pc%nc < pc%box )then
                call img%norm_noise_fft_clip_shift(pc%lmsk(:,:,:,1+pc%region(i)), obs, [0.,0.])
                call obs%ifft
                call obs%taper_edges_particle(nint(COSMSKHALFWIDTH), edge_mean)
            else
                call obs%copy(img)
                call obs%taper_edges_particle(nint(COSMSKHALFWIDTH), edge_mean)
                call obs%norm_noise(pc%lmsk(:,:,:,1+pc%region(i)), sdev_noise)
            endif
            call obs%fft
            plane4 = extract_native_fourier_plane(obs, lims2, r * r)
            onum = 0._dp
            oden = 0._dp
            do k = -r, r - 1
                do h = 0, r
                    if( h * h + k * k > r * r ) cycle
                    onum = onum + abs(plane8(h,k) - cmplx(plane4(h+r+1,k+r+1), kind=dp))**2
                    oden = oden + abs(plane8(h,k))**2
                enddo
            enddo
            worst_obs = max(worst_obs, sqrt(onum / oden))
        enddo
        write(*,'(A,2(1X,ES9.2),A,I0)') '    reference against the host, largest relative rms of a particle: polar transform, observation',&
            &worst_pft, worst_obs, '; particles with a sign at zero left out ', nskip
        call assert_true(worst_pft <= HOST_PFT_TOL, 'the reference''s polar transform is the host''s within float32; '//label)
        call assert_true(worst_obs <= HOST_OBS_TOL, 'the reference''s observation is the host''s within float32; '//label)
        call forget_ft_maps
        call img%kill
        call imgc%kill
        call imgpd%kill
        call obs%kill
    end subroutine test_reference_against_host

    ! The device prepares the case's particles as the reference does. nb_force > 0: a device so small that the
    ! batch is cut into chunks
    subroutine test_device( pc, label, nb_force )
        type(prep_case),  intent(in) :: pc
        character(len=*), intent(in) :: label
        integer,          intent(in) :: nb_force
        class(ptcl_prep_device), allocatable :: device
        class(gpu_array),        allocatable :: hpft, hctf, hobs
        type(gpu_device) :: gpu
        type(gpu_budget),  target :: budget
        type(gpu_traffic), target :: traffic
        type(ptcl_prep_setup) :: setup
        character(len=:), allocatable :: message
        complex,          allocatable :: pfts(:,:,:), planes(:,:,:)
        real,             allocatable :: ctfs(:,:,:), powers(:,:)
        complex(dp),      allocatable :: pft8(:,:), plane8(:,:)
        real(dp),         allocatable :: ctf8(:,:)
        real(dp) :: num, den, worst_pft, worst_last, worst_obs, worst_ctf, worst_pow, cmin, theta, pw
        integer  :: status, i, k, p, nk, r, ix, iy, m, nskip, klast
        write(*,'(A)') 'test_device: '//label
        if( .not. gpu_route_built() )then
            write(*,'(A)') '    the preparation device: skipped, built without MLX'
            return
        endif
        call gpu%new
        if( .not. gpu%is_usable() )then
            write(*,'(A)') '    the preparation device: skipped, '//gpu%why_not()
            return
        endif
        call traffic%new
        if( nb_force > 0 )then
            call budget%new(SMALL_GPU_BYTES, SMALL_GPU_BYTES, 1, .true.)
        else
            call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1, gpu%shares_host_memory())
        endif
        call make_ptcl_prep_device(budget, traffic, device, status, message)
        call assert_int(0, status, 'the preparation device is made; '//label)
        if( status /= 0 ) return
        nk = pc%kfromto(2) - pc%kfromto(1) + 1
        r  = pc%nc / 2
        setup%box      = pc%box
        setup%box_crop = pc%nc
        setup%kfrom    = pc%kfromto(1)
        setup%edge     = nint(COSMSKHALFWIDTH)
        allocate(setup%rings(2,pc%pftsz,nk), setup%noise(pc%box*pc%box,2))
        do k = 1, nk
            do p = 1, pc%pftsz
                theta = real(p - 1, dp) * acos(-1._dp) / real(pc%pftsz, dp)
                setup%rings(:,p,k) = real([sin(theta), -cos(theta)] * real(pc%kfromto(1) + k - 1, dp))
            enddo
        enddo
        do m = 1, 2
            do iy = 1, pc%box
                do ix = 1, pc%box
                    setup%noise(ix + pc%box*(iy-1),m) = merge(0., 1., pc%lmsk(ix,iy,1,m))
                enddo
            enddo
        enddo
        call device%load(setup, status, message)
        call assert_int(0, status, 'the preparation device takes the pass; '//label)
        if( status /= 0 )then
            write(*,'(A)') '    '//message
            return
        endif
        write(*,'(A)') '    '//device%describe()
        allocate(powers(nk,pc%n), pfts(pc%pftsz,nk,pc%n), ctfs(pc%pftsz,nk,pc%n), planes(r+1,pc%nc,pc%n))
        call device%prepare(pc%n, pc%imgs, pc%scalars, .true., hpft, hctf, hobs, powers, status, message)
        call assert_int(0, status, 'the device prepares the batch; '//label)
        if( status /= 0 )then
            write(*,'(A)') '    '//message
            return
        endif
        call assert_int(pc%n, hpft%count, 'the transforms'' holder counts the batch; '//label)
        call device%fetch(hpft, hctf, pc%n, pfts, ctfs, status, message)
        call assert_int(0, status, 'the transforms come back; '//label)
        call device%fetch_obs(hobs, pc%n, planes, status, message)
        call assert_int(0, status, 'the observations come back; '//label)
        call assert_true(traffic%bytes_sent(GPU_SENT_IMAGES) == int(pc%n, int64) * 4_int64 * int(pc%box, int64)**2,&
            &'the raw images went up once; '//label)
        allocate(pft8(pc%pftsz,pc%kfromto(1):pc%kfromto(2)), ctf8(pc%pftsz,pc%kfromto(1):pc%kfromto(2)), plane8(0:r,-r:r-1))
        worst_pft  = 0._dp
        worst_last = 0._dp
        worst_obs  = 0._dp
        worst_ctf  = 0._dp
        worst_pow  = 0._dp
        nskip      = 0
        klast      = pc%kfromto(2)
        if( klast < r ) klast = klast + 1
        do i = 1, pc%n
            call reference_particle(pc, i, pft8, ctf8, plane8, cmin)
            worst_ctf = max(worst_ctf, maxval(abs(ctf8 - real(ctfs(:,:,i), dp))))
            num = sum(abs(plane8 - cmplx(planes(:,:,i), kind=dp))**2)
            den = sum(abs(plane8)**2)
            worst_obs = max(worst_obs, sqrt(num / den))
            if( pc%ctfflag == CTFFLAG_YES .and. cmin < SIGN_AMBIGUOUS )then
                nskip = nskip + 1
                cycle
            endif
            num = 0._dp
            den = 0._dp
            do k = pc%kfromto(1), klast - 1
                num = num + sum(abs(pft8(:,k) - cmplx(pfts(:,k-pc%kfromto(1)+1,i), kind=dp))**2)
                den = den + sum(abs(pft8(:,k))**2)
                pw  = sum(abs(pft8(:,k))**2)
                worst_pow = max(worst_pow, abs(real(powers(k-pc%kfromto(1)+1,i), dp) - pw) / pw)
            enddo
            worst_pft = max(worst_pft, sqrt(num / den))
            if( klast == pc%kfromto(2) )then
                num = sum(abs(pft8(:,klast) - cmplx(pfts(:,nk,i), kind=dp))**2)
                den = sum(abs(pft8(:,klast))**2)
                worst_last = max(worst_last, sqrt(num / den))
            endif
        enddo
        write(*,'(A,5(1X,ES9.2),A,I0)') '    device against the reference: polar transform below the last shell, on it, observation, |CTF|, power',&
            &worst_pft, worst_last, worst_obs, worst_ctf, worst_pow, '; particles with a sign at zero left out ', nskip
        call assert_true(worst_pft <= DEV_PFT_TOL, 'the device''s polar transform below the crop''s last shell is the reference''s; '//label)
        call assert_true(worst_last <= DEV_LAST_TOL, 'the device''s last shell is the reference''s, its wrapping window included; '//label)
        call assert_true(worst_obs <= DEV_OBS_TOL, 'the device''s observation is the reference''s; '//label)
        call assert_true(worst_ctf <= DEV_CTF_TOL, 'the device''s transfer magnitude is the reference''s; '//label)
        call assert_true(worst_pow <= DEV_POWER_TOL, 'the powers a shell are the transform''s; '//label)
        call hpft%kill
        call hctf%kill
        call hobs%kill
        call device%kill
        deallocate(device)
        call budget%kill
        call traffic%kill
    end subroutine test_device

end module simple_ptcl_prep_device_tester
