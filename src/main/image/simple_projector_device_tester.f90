!@descr: unit tests of the batch projector's device: its banks against the host loop's and a double-precision sum, its refusals, its memory
! Host code: the device comes from the projector's factory and memory is read through the traffic, so the tester
! builds without MLX, where the GPU's tests say that they were skipped and the host loop's bank is still judged.
module simple_projector_device_tester
use, intrinsic :: iso_fortran_env,   only: int64
!$ use omp_lib,                      only: omp_get_max_threads, omp_set_num_threads
use simple_defs,                     only: sp, dp, DPI, KBWINSZ, KBALPHA, OSMPL_PAD_FAC, nthr_glob
use simple_cmdline,                  only: cmdline
use simple_compute_route,            only: gpu_route_built
use simple_gpu_device,               only: gpu_device
use simple_gpu_traffic,              only: gpu_traffic, GPU_SENT_VOLUMES, GPU_FETCHED_BANKS, GPU_START_DEVICE
use simple_image,                    only: image
use simple_oris,                     only: oris
use simple_parameters,               only: parameters
use simple_polarft_calc,             only: polarft_calc, vol_pad2ref_pfts_opt
use simple_projector,                only: projector
use simple_projector_device,         only: projector_device, PROJECTOR_DEVICE_TILE_BYTES
use simple_projector_device_factory, only: make_projector_device
use simple_sym,                      only: sym
use simple_test_utils,               only: assert_true, assert_false, assert_int, assert_char, set_fixed_seed
implicit none
private
public :: run_all_projector_device_tests

! The agreement of a device's sample with the host loop's, relative to eight times the sum of its 27 absolute
! terms; a sample is a tie when a rotated coordinate is this near a half-integer, where either adjacent window may
! be taken; and the largest share of ties
real(dp),       parameter :: AGREE_BOUND   = 5.8e-5_dp
real(dp),       parameter :: TIE_MARGIN    = 1.e-4_dp
real(dp),       parameter :: TIE_SHARE_MAX = 5.e-3_dp
! A mirrored section is a unitary map of its partner (a reversal, or a rotation in the plane by phases), so the
! two routes differ there as they do in the partner, up to the transform's rounding and its Nyquist mode
real(dp),       parameter :: MIRROR_GAIN   = 2._dp, MIRROR_ROUNDING = 1.e-5_dp
! the terms of the window's series: the modified Bessel function of order zero, in powers of beta**2 u / 4
integer,        parameter :: NSERIES   = 15
integer(int64), parameter :: MIB       = 1048576_int64
! the sizes of a small, a middle and a large reprojection model of a refinement: box, rotations, shells, directions
integer,        parameter :: SMALL(5)  = [88, 72, 2, 15, 500]
integer,        parameter :: MIDDLE(5) = [130, 112, 2, 65, 2500]
integer,        parameter :: LARGE(5)  = [162, 140, 2, 81, 5000]

!> one model's fixture: the calculator, its directions, the padded and expanded volume, and what the projection
!! reads of them (the padded coordinates and the directions' rotation rows)
type :: bank_fixture
    class(parameters),   allocatable :: p
    class(cmdline),      allocatable :: cline
    class(polarft_calc), allocatable :: calc
    class(oris),         allocatable :: dirs
    class(projector),    allocatable :: padded
    complex(sp),         allocatable :: base_exp(:,:,:)
    real(sp),            allocatable :: hk(:,:,:), rots(:,:,:)
    integer                          :: pftsz = 0, kfromto(2) = 0, nspace = 0, nstates = 0, nproj = 0
end type bank_fixture

!> what judging one bank found
type :: bank_verdict
    integer(int64) :: nsamples = 0_int64, nties = 0_int64, nfail = 0_int64, ntie_fail = 0_int64, nhost_fail = 0_int64
    real(dp)       :: worst = 0._dp, worst_tie = 0._dp, worst_host = 0._dp
    integer        :: where(3) = 0
end type bank_verdict

contains

    subroutine run_all_projector_device_tests()
        integer :: saved_team, saved_global
        write(*,'(A)') '**** running all projector device tests ****'
        saved_team   = 1
        !$ saved_team = omp_get_max_threads()
        saved_global = nthr_glob
        call test_factory_without_gpu_build()
        call test_host_bank(saved_team)
        call test_feature_sections(saved_team)
        call test_gpu_refusals()
        call test_gpu_bank('small',                    SMALL,  1, .false., MIB,            saved_team)
        call test_gpu_bank('small, mirrored',          SMALL,  1, .true.,  MIB,            saved_team)
        call test_gpu_bank('small, two states',        SMALL,  2, .false., MIB,            saved_team)
        call test_gpu_bank('middle',                   MIDDLE, 1, .false., 32_int64 * MIB, saved_team)
        call test_gpu_bank('large',                    LARGE,  1, .false., 96_int64 * MIB, saved_team)
        nthr_glob = saved_global
        !$ call omp_set_num_threads(saved_team)
    end subroutine run_all_projector_device_tests

    !> whether the GPU's tests run here: a build with MLX on a node whose GPU this process can use
    logical function gpu_here( gpu, what )
        type(gpu_device), intent(inout) :: gpu
        character(len=*), intent(in)    :: what
        gpu_here = .false.
        if( .not. gpu_route_built() )then
            write(*,'(A)') what//': skipped, built without MLX'
            return
        endif
        call gpu%new
        gpu_here = gpu%is_usable() .and. gpu%has_kernels()
        if( .not. gpu_here ) write(*,'(A)') what//': skipped, '//gpu%why_not()
    end function gpu_here

    !> A calculator of sizes(2) rotations and the shells sizes(3:4) on sizes(5) spiral directions, and a volume of
    !! Gaussian noise in a box of sizes(1), padded, transformed and expanded
    subroutine make_fixture( f, sizes, nstates, mirr, nteam )
        type(bank_fixture), target, intent(inout) :: f
        integer,                    intent(in)    :: sizes(5), nstates, nteam
        logical,                    intent(in)    :: mirr
        class(image), allocatable :: volume
        class(sym),   allocatable :: group
        real(sp),     allocatable :: coords(:,:)
        real(sp) :: mat(3,3)
        integer  :: box, i
        call kill_fixture(f)
        allocate(f%p, f%cline, f%calc, f%dirs, f%padded, volume, group)
        box       = sizes(1)
        f%pftsz   = sizes(2)
        f%kfromto = sizes(3:4)
        f%nspace  = sizes(5)
        f%nstates = nstates
        f%nproj   = merge(f%nspace / 2, f%nspace, mirr)
        call f%cline%set('box',     box)
        call f%cline%set('smpd',    1.)
        call f%cline%set('mskdiam', real(box) * 0.75)
        call f%cline%set('nspace',  f%nspace)
        call f%cline%set('nstates', nstates)
        call f%cline%set('nptcls',  2)
        call f%cline%set('pftsz',   f%pftsz)
        call f%cline%set('nthr',    nteam)
        call f%cline%set('ctf',     'no')
        call f%cline%set('objfun',  'euclid')
        call f%p%new(f%cline, silent=.true.)
        call set_fixed_seed(20261211)
        f%p%mirr_proj = merge('yes', 'no ', mirr)
        call group%new('c1')
        call f%dirs%new(f%nspace, is_ptcl=.false.)
        call group%build_refspiral(f%dirs)
        call f%calc%new(f%p, f%nspace * nstates, [1,2], f%kfromto)
        call volume%new([box,box,box], 1., wthreads=.false.)
        call volume%gauran(0., 1.)
        call f%padded%new([box,box,box] * OSMPL_PAD_FAC, 1., wthreads=.false.)
        call volume%pad_fft(f%padded)
        call f%padded%expand_cmat()
        f%base_exp = f%padded%cmat_exp
        ! what the projection reads, made as the batch projection makes it
        allocate(coords(f%kfromto(1):f%kfromto(2),f%pftsz), f%hk(2,f%pftsz,f%kfromto(2)-f%kfromto(1)+1), f%rots(2,3,f%nspace))
        call f%calc%get_polar_coords(1, coords)
        f%hk(1,:,:) = real(OSMPL_PAD_FAC) * transpose(coords)
        call f%calc%get_polar_coords(2, coords)
        f%hk(2,:,:) = real(OSMPL_PAD_FAC) * transpose(coords)
        do i = 1, f%nspace
            mat           = f%dirs%get_mat(i)
            f%rots(:,:,i) = mat(1:2,:)
        end do
        call volume%kill
        call group%kill
        deallocate(volume, group, coords)
    end subroutine make_fixture

    subroutine kill_fixture( f )
        type(bank_fixture), intent(inout) :: f
        if( allocated(f%calc) )then
            call f%calc%kill
            deallocate(f%calc)
        endif
        if( allocated(f%padded) )then
            call f%padded%kill_expanded
            call f%padded%kill
            deallocate(f%padded)
        endif
        if( allocated(f%dirs) )then
            call f%dirs%kill
            deallocate(f%dirs)
        endif
        if( allocated(f%cline) )then
            call f%cline%kill
            deallocate(f%cline)
        endif
        if( allocated(f%p)        ) deallocate(f%p)
        if( allocated(f%base_exp) ) deallocate(f%base_exp)
        if( allocated(f%hk)       ) deallocate(f%hk)
        if( allocated(f%rots)     ) deallocate(f%rots)
    end subroutine kill_fixture

    !> the sections of one state and half, from the host loop or from the device handed down
    subroutine project_bank( f, state, half, bank, device )
        type(bank_fixture),                intent(inout) :: f
        integer,                           intent(in)    :: state, half
        complex(sp),                       intent(inout) :: bank(:,:,:)
        class(projector_device), optional, intent(inout) :: device
        complex(sp), allocatable :: pft(:,:)
        integer :: i
        ! each state and half its own volume
        f%padded%cmat_exp = f%base_exp * (1. + 0.2 * real(state - 1) + 0.07 * real(half - 1))
        call vol_pad2ref_pfts_opt(f%calc, f%padded, f%dirs, state, half == 1, device)
        allocate(pft(f%pftsz,f%kfromto(1):f%kfromto(2)))
        do i = 1, f%nspace
            call f%calc%get_ref_pft((state - 1) * f%nspace + i, half == 1, pft)
            bank(:,:,i) = pft
        end do
        deallocate(pft)
    end subroutine project_bank

    !> The window's series coefficients and its two scales, in double precision from the window's definition
    subroutine window_series( c, twoow, oneow )
        real(dp), intent(out) :: c(0:NSERIES-1), twoow, oneow
        real(dp) :: w, beta
        integer  :: j
        w     = 2._dp * real(KBWINSZ, dp)
        beta  = DPI * sqrt((w**2 / real(KBALPHA, dp)**2) * (real(KBALPHA, dp) - 0.5_dp)**2 - 0.8_dp)
        c(0)  = 1._dp
        do j = 1, NSERIES - 1
            c(j) = c(j-1) * (beta**2 / 4._dp) / real(j, dp)**2
        end do
        twoow = 2._dp / w
        oneow = 1._dp / w
    end subroutine window_series

    !> The sum over the window whose nearest samples are n, at the coordinate loc, in double precision: its value
    !! with the scale of a sample, and eight times the sum of its 27 absolute terms. The window's three samples an
    !! axis all count, the outer one with the window's value at its edge when it lies beyond it
    pure subroutine window_sum( cube, lb, ub, n, loc, c, twoow, oneow, val, scale )
        integer,     intent(in)  :: lb(3), ub(3), n(3)
        complex(sp), intent(in)  :: cube(lb(1):ub(1),lb(2):ub(2),lb(3):ub(3))
        real(dp),    intent(in)  :: loc(3), c(0:NSERIES-1), twoow, oneow
        complex(dp), intent(out) :: val
        real(dp),    intent(out) :: scale
        real(dp) :: w(3,3), x, u, p, ww
        integer  :: a, i, j, l, m
        do a = 1, 3
            do i = 1, 3
                x = real(n(a) - 2 + i, dp) - loc(a)
                u = max(0._dp, 1._dp - (twoow * x)**2)
                p = c(NSERIES-1)
                do m = NSERIES - 2, 0, -1
                    p = p * u + c(m)
                end do
                w(i,a) = oneow * p
            end do
            w(:,a) = w(:,a) / sum(w(:,a))
        end do
        val   = cmplx(0._dp, 0._dp, kind=dp)
        scale = 0._dp
        do l = 1, 3
            do j = 1, 3
                do i = 1, 3
                    ww    = w(i,1) * w(j,2) * w(l,3)
                    val   = val + ww * cmplx(cube(n(1)-2+i,n(2)-2+j,n(3)-2+l), kind=dp)
                    scale = scale + ww * abs(cmplx(cube(n(1)-2+i,n(2)-2+j,n(3)-2+l), kind=dp))
                end do
            end do
        end do
        val   = val * real(OSMPL_PAD_FAC**3, dp)
        scale = scale * real(OSMPL_PAD_FAC**3, dp)
    end subroutine window_sum

    !> Judges the first nproj sections of a bank, sample by sample. Away from ties the host loop's sample is held
    !! to the double-precision sum, and the device's, when given, to the host loop's; at a tie the device's is held
    !! to the double-precision sum over either adjacent window an axis that ties
    subroutine judge_bank( f, hostb, v, devb )
        type(bank_fixture),    intent(in)  :: f
        complex(sp),           intent(in)  :: hostb(:,:,:)
        type(bank_verdict),    intent(out) :: v
        complex(sp), optional, intent(in)  :: devb(:,:,:)
        integer(int64) :: nsamples, nties, nfail, ntie_fail, nhost_fail
        complex(dp)    :: val
        real(dp)       :: c(0:NSERIES-1), twoow, oneow, loc(3), scale, rel, best, worst, worst_tie, worst_host, my_worst
        integer        :: lb(3), ub(3), n(3), lo(3), where(3), my_where(3), iproj, kk, irot, a, combo, nk
        logical        :: tied(3), l_dev
        call window_series(c, twoow, oneow)
        lb    = lbound(f%padded%cmat_exp)
        ub    = ubound(f%padded%cmat_exp)
        nk    = f%kfromto(2) - f%kfromto(1) + 1
        l_dev = present(devb)
        nsamples = 0_int64; nties = 0_int64; nfail = 0_int64; ntie_fail = 0_int64; nhost_fail = 0_int64
        worst = 0._dp; worst_tie = 0._dp; worst_host = 0._dp
        where = 0
        !$omp parallel default(shared) private(iproj,kk,irot,a,combo,loc,tied,n,lo,val,scale,rel,best,my_worst,my_where) proc_bind(close)
        my_worst = 0._dp
        my_where = 0
        !$omp do schedule(static) reduction(+:nsamples,nties,nfail,ntie_fail,nhost_fail) reduction(max:worst_tie,worst_host)
        do iproj = 1, f%nproj
            do kk = 1, nk
                do irot = 1, f%pftsz
                    nsamples = nsamples + 1_int64
                    do a = 1, 3
                        loc(a)  = real(f%hk(1,irot,kk), dp) * real(f%rots(1,a,iproj), dp) + real(f%hk(2,irot,kk), dp) * real(f%rots(2,a,iproj), dp)
                        lo(a)   = floor(loc(a))
                        tied(a) = abs(loc(a) - real(lo(a), dp) - 0.5_dp) < TIE_MARGIN
                    end do
                    if( any(tied) )then
                        nties = nties + 1_int64
                        if( .not. l_dev ) cycle
                        best = huge(1._dp)
                        do combo = 0, 7
                            ! an axis that does not tie has one window: its second pass repeats the first
                            n = nint(loc)
                            do a = 1, 3
                                if( tied(a) ) n(a) = lo(a) + merge(1, 0, btest(combo, a-1))
                            end do
                            call window_sum(f%padded%cmat_exp, lb, ub, n, loc, c, twoow, oneow, val, scale)
                            if( scale > 0._dp ) best = min(best, abs(cmplx(devb(irot,kk,iproj), kind=dp) - val) / scale)
                        end do
                        if( best > AGREE_BOUND ) ntie_fail = ntie_fail + 1_int64
                        worst_tie = max(worst_tie, best)
                    else
                        n = nint(loc)
                        call window_sum(f%padded%cmat_exp, lb, ub, n, loc, c, twoow, oneow, val, scale)
                        if( .not. scale > 0._dp ) cycle
                        rel = abs(cmplx(hostb(irot,kk,iproj), kind=dp) - val) / scale
                        if( rel > AGREE_BOUND ) nhost_fail = nhost_fail + 1_int64
                        worst_host = max(worst_host, rel)
                        if( .not. l_dev ) cycle
                        rel = abs(cmplx(devb(irot,kk,iproj), kind=dp) - cmplx(hostb(irot,kk,iproj), kind=dp)) / scale
                        if( rel > AGREE_BOUND ) nfail = nfail + 1_int64
                        if( rel > my_worst )then
                            my_worst = rel
                            my_where = [iproj, kk, irot]
                        endif
                    endif
                end do
            end do
        end do
        !$omp end do
        !$omp critical (projector_device_tester_worst)
        if( my_worst > worst )then
            worst = my_worst
            where = my_where
        endif
        !$omp end critical (projector_device_tester_worst)
        !$omp end parallel
        v%nsamples = nsamples; v%nties = nties; v%nfail = nfail; v%ntie_fail = ntie_fail; v%nhost_fail = nhost_fail
        v%worst = worst; v%worst_tie = worst_tie; v%worst_host = worst_host
        v%where = where
    end subroutine judge_bank

    subroutine report_verdict( tag, v, l_dev )
        character(len=*),   intent(in) :: tag
        type(bank_verdict), intent(in) :: v
        logical,            intent(in) :: l_dev
        write(*,'(A,I0,A,I0,A,F7.4,A,ES10.3,A,ES10.3)') '  '//tag//': samples ', v%nsamples, ', ties ', v%nties, ' (', &
            &100._dp * real(v%nties, dp) / real(max(1_int64, v%nsamples), dp), ' %), host against the double sum at most ',&
            &v%worst_host, ' of the bound ', AGREE_BOUND
        if( l_dev ) write(*,'(A,ES10.3,A,I0,A,I0,A,I0,A,ES10.3)') '  '//tag//': device against host at most ', v%worst, &
            &' (direction ', v%where(1), ', shell ', v%where(2), ', rotation ', v%where(3), '), at a tie at most ', v%worst_tie
    end subroutine report_verdict

    !> without MLX the factory makes no device and says why
    subroutine test_factory_without_gpu_build()
        type(gpu_traffic),       target      :: traffic
        class(projector_device), allocatable :: device
        character(len=:),        allocatable :: message
        integer :: status
        if( gpu_route_built() ) return
        write(*,'(A)') 'test_factory_without_gpu_build'
        call traffic%new
        call make_projector_device(KBWINSZ, KBALPHA, PROJECTOR_DEVICE_TILE_BYTES, -1_int64, traffic, device, status, message)
        call assert_true(status /= 0 .and. .not. allocated(device), 'without MLX the factory makes no projector device')
        call assert_char('built without MLX', message, 'and says why')
        call assert_true(traffic%all_calls() == 0_int64, 'and calls no library')
    end subroutine test_factory_without_gpu_build

    !> The host loop's bank, with no device handed down, is the double-precision sum of each sample's window within
    !! the bound, mirrored or not: the definition the device is held to, in every build
    subroutine test_host_bank( nteam )
        integer, intent(in) :: nteam
        type(bank_fixture), allocatable, target :: f
        complex(sp),        allocatable         :: hostb(:,:,:)
        type(bank_verdict) :: v
        integer            :: imirr
        write(*,'(A)') 'test_host_bank'
        allocate(f)
        do imirr = 1, 2
            call make_fixture(f, SMALL, 1, imirr == 2, nteam)
            allocate(hostb(f%pftsz,f%kfromto(2)-f%kfromto(1)+1,f%nspace))
            call project_bank(f, 1, 1, hostb)
            call judge_bank(f, hostb, v)
            call report_verdict('host'//merge(', mirrored', '          ', imirr == 2), v, .false.)
            call assert_true(v%nsamples == int(f%nproj, int64) * int(size(hostb, 1) * size(hostb, 2), int64), 'every projected sample of the host''s bank is judged')
            call assert_true(v%nhost_fail == 0_int64, 'away from ties the host loop''s sample is the double-precision sum of its window within the bound')
            deallocate(hostb)
            call kill_fixture(f)
        end do
        deallocate(f)
    end subroutine test_host_bank

    !> Pack the physical projector's Fourier lattice into a Hermitian feature channel.
    !! Its sections must reproduce the host's bank on the same oblique views and radii.
    subroutine test_feature_sections( nteam )
        use simple_feature_volume, only: feature_volume
        integer, intent(in) :: nteam
        integer,            parameter   :: nang=16, nr=3, nc=8, klo=2, khi=klo+nr-1
        type(bank_fixture), allocatable :: f
        type(feature_volume) :: geometry
        real(sp)             :: rotations(3,3,1,nc), section(1,nang,nr,2), err
        real(sp), allocatable :: field(:,:,:)
        complex(sp) :: host(nang,nr,nc)
        integer     :: x,y,z,c,idx,b
        allocate(f)
        call make_fixture(f,[40,nang,klo,khi,nc],1,.false.,nteam)
        call project_bank(f,1,1,host)
        do c = 1,nc
            rotations(:,:,1,c) = f%dirs%get_mat(c)
        enddo
        call geometry%new(nang,real([(x,x=klo,khi)],sp),rotations)
        allocate(field(1,geometry%voxel_count(),2),source=0.)
        b = OSMPL_PAD_FAC*khi + 1
        do z = -b,b
            do y = -b,b
                do x = -b,b
                    idx = geometry%voxel_index(x,y,z)
                    if( idx <= 0 ) cycle
                    field(1,idx,:) = [real(f%padded%cmat_exp(x,y,z)),aimag(f%padded%cmat_exp(x,y,z))]
                enddo
            enddo
        enddo
        err = 0.
        do c = 1,nc
            call geometry%project(c,field,section)
            err = max(err,maxval(abs(host(:,:,c)-cmplx(section(1,:,:,1),section(1,:,:,2)))))
        enddo
        call assert_true(err < 2.e-5 * maxval(abs(host)), 'feature sections agree with the host polar projector on its Fourier lattice')
        call kill_fixture(f)
        call geometry%kill
    end subroutine test_feature_sections

    !> What the device refuses, with its reason and nothing left on the GPU: a window other than the default at its
    !! construction; at a projection a volume a sample reaches beyond, one above the largest buffer, a bank too small
    subroutine test_gpu_refusals()
        type(gpu_device) :: gpu
        type(gpu_traffic),       target      :: traffic
        class(projector_device), allocatable :: device
        character(len=:),        allocatable :: message
        complex(sp),             target      :: cube(-3:3,-3:3,-3:3)
        complex(sp) :: refs(4,2,3), mark
        real(sp)    :: hk(2,4,2), rots(2,3,3)
        integer     :: status, i
        call traffic%new
        if( .not. gpu_here(gpu, 'test_gpu_refusals') ) return
        write(*,'(A)') 'test_gpu_refusals'
        call make_projector_device(2.0, KBALPHA, PROJECTOR_DEVICE_TILE_BYTES, gpu%largest_buffer_bytes(), traffic, device, status, message)
        call assert_true(status /= 0 .and. .not. allocated(device), 'a window other than the default has no device')
        call assert_char('the interpolation window has no device form', message, 'and the factory says so')
        call assert_true(traffic%calls() == 0_int64, 'before any call of the library')
        cube = cmplx(1., 2., kind=sp)
        mark = cmplx(-7., 3., kind=sp)
        rots = 0.
        do i = 1, 3
            rots(1,1,i) = 1.
            rots(2,2,i) = 1.
        end do
        hk = 0.4
        call make_projector_device(KBWINSZ, KBALPHA, PROJECTOR_DEVICE_TILE_BYTES, gpu%largest_buffer_bytes(), traffic, device, status, message)
        call assert_true(status == 0 .and. allocated(device), 'the factory makes the projector device on the GPU')
        if( status == 0 )then
            refs = mark
            call device%project([-3,-3,-3], [3,3,3], cube, KBWINSZ, KBALPHA, 4, 2, hk, 3, rots, refs, status, message)
            call assert_true(status == 0, 'a projection inside the volume is made')
            call assert_true(all(abs(refs - cube(0,0,0) * real(OSMPL_PAD_FAC**3)) <= 1.e-4), 'and a constant volume gives the constant times the scale')
            hk(1,4,2) = 2.6
            refs = mark
            call device%project([-3,-3,-3], [3,3,3], cube, KBWINSZ, KBALPHA, 4, 2, hk, 3, rots, refs, status, message)
            call assert_true(status /= 0 .and. all(refs == mark), 'a sample that reaches beyond the expanded volume is refused, the bank untouched')
            call assert_char('a direction reaches beyond the expanded volume', message, 'with its reason')
            hk = 0.4
            call device%project([-3,-3,-3], [3,3,3], cube, 2.0, KBALPHA, 4, 2, hk, 3, rots, refs, status, message)
            call assert_true(status /= 0 .and. all(refs == mark), 'a projection through another window is refused')
            call device%project([-3,-3,-3], [3,3,3], cube, KBWINSZ, KBALPHA, 4, 2, hk, 3, rots, refs(:,:,1:2), status, message)
            call assert_true(status /= 0 .and. all(refs == mark), 'a bank smaller than the directions asked for is refused')
            call device%kill
            deallocate(device)
            call assert_true(traffic%active_bytes() == 0_int64, 'after its kill MLX''s active memory is zero')
        endif
        call make_projector_device(KBWINSZ, KBALPHA, PROJECTOR_DEVICE_TILE_BYTES, 8_int64 * int(size(cube), int64) - 1_int64, traffic, device, status, message)
        call assert_true(status == 0 .and. allocated(device), 'a device whose largest buffer is under the volume is made')
        if( status == 0 )then
            refs = mark
            call device%project([-3,-3,-3], [3,3,3], cube, KBWINSZ, KBALPHA, 4, 2, hk, 3, rots, refs, status, message)
            call assert_true(status /= 0 .and. all(refs == mark), 'and refuses the volume')
            call assert_char('the expanded volume is larger than the device''s largest buffer', message, 'with its reason')
            call device%kill
            deallocate(device)
            call assert_true(traffic%active_bytes() == 0_int64, 'and leaves nothing on the GPU')
        endif
        call gpu%kill
    end subroutine test_gpu_refusals

    !> A model's banks on the GPU against the host loop's, each state and half: the agreement sample by sample,
    !! the share of ties, the same bits from a second projection and from tiles of another size, what crossed, and
    !! MLX's memory while the device lived and after its kill
    subroutine test_gpu_bank( tag, sizes, nstates, mirr, small_tile, nteam )
        character(len=*), intent(in) :: tag
        integer,          intent(in) :: sizes(5), nstates, nteam
        logical,          intent(in) :: mirr
        integer(int64),   intent(in) :: small_tile
        type(bank_fixture),      allocatable, target :: f
        class(projector_device), allocatable         :: device, device_small
        complex(sp),             allocatable         :: hostb(:,:,:), devb(:,:,:), againb(:,:,:)
        character(len=:),        allocatable         :: message
        type(gpu_device) :: gpu
        type(gpu_traffic), target :: traffic, traffic_small
        type(bank_verdict) :: v
        integer(int64)     :: nties, nsamples, vol_bytes, bank_bytes, expect_sent, expect_fetched
        real(dp)           :: diff_proj, diff_mirr, norm_mirr
        integer            :: status, state, half, nk, nbanks
        call traffic%new
        call traffic_small%new
        if( .not. gpu_here(gpu, 'test_gpu_bank ('//tag//')') ) return
        write(*,'(A)') 'test_gpu_bank ('//tag//')'
        allocate(f)
        call make_fixture(f, sizes, nstates, mirr, nteam)
        nk = f%kfromto(2) - f%kfromto(1) + 1
        allocate(hostb(f%pftsz,nk,f%nspace), devb(f%pftsz,nk,f%nspace), againb(f%pftsz,nk,f%nspace))
        call make_projector_device(KBWINSZ, KBALPHA, PROJECTOR_DEVICE_TILE_BYTES, gpu%largest_buffer_bytes(), traffic, device, status, message)
        call assert_true(status == 0 .and. allocated(device), 'the factory makes the projector device')
        if( status == 0 ) call make_projector_device(KBWINSZ, KBALPHA, small_tile, gpu%largest_buffer_bytes(), traffic_small, device_small, status, message)
        call assert_true(status == 0 .and. allocated(device_small), 'and one of smaller tiles')
        if( status /= 0 )then
            write(*,'(A,I0,A)') '  refused: '//message//' (MLX''s active memory after it: ', max(traffic%active_bytes(), traffic_small%active_bytes()), ' bytes)'
            if( allocated(device) )then
                call device%kill
                deallocate(device)
            endif
            call gpu%kill
            call kill_fixture(f)
            deallocate(f, hostb, devb, againb)
            return
        endif
        nties = 0_int64; nsamples = 0_int64
        nbanks = 0
        do state = 1, nstates
            do half = 1, 2
                call project_bank(f, state, half, hostb)
                call project_bank(f, state, half, devb, device)
                call judge_bank(f, hostb, v, devb)
                call report_verdict(tag, v, .true.)
                nbanks   = nbanks + 1
                nties    = nties + v%nties
                nsamples = nsamples + v%nsamples
                call assert_true(v%nhost_fail == 0_int64, 'away from ties the host loop''s sample is the double-precision sum of its window within the bound')
                call assert_true(v%nfail == 0_int64, 'away from ties the device''s sample is within the bound of the host loop''s')
                call assert_true(v%ntie_fail == 0_int64, 'at a tie the device''s sample is within the bound of the double-precision sum over an adjacent window')
                if( mirr )then
                    diff_proj = sum(abs(cmplx(devb(:,:,:f%nproj) - hostb(:,:,:f%nproj), kind=dp))**2)
                    diff_mirr = sum(abs(cmplx(devb(:,:,f%nproj+1:) - hostb(:,:,f%nproj+1:), kind=dp))**2)
                    norm_mirr = sum(abs(cmplx(hostb(:,:,f%nproj+1:), kind=dp))**2)
                    call assert_true(sqrt(diff_mirr) <= MIRROR_GAIN * sqrt(diff_proj) + MIRROR_ROUNDING * sqrt(norm_mirr), &
                        &'the mirrored sections of the two routes differ as their partners do')
                endif
                if( state == 1 .and. half == 1 )then
                    call project_bank(f, state, half, againb, device)
                    call assert_true(all(againb == devb), 'a second projection gives the same bits')
                    call project_bank(f, state, half, againb, device_small)
                    call assert_true(all(againb == devb), 'tiles of another size give the same bits')
                endif
            end do
        end do
        call assert_true(real(nties, dp) < TIE_SHARE_MAX * real(nsamples, dp), 'ties are under 0.5 % of the samples')
        write(*,'(A)') '  '//tag//': '//device%describe()
        ! what crossed: a volume with its coordinates and its index of zero a bank, the rotation rows and the sections
        vol_bytes      = 8_int64 * size(f%padded%cmat_exp, kind=int64)
        bank_bytes     = 8_int64 * int(f%pftsz, int64) * int(nk, int64) * int(f%nproj, int64)
        expect_sent    = int(nbanks + 1, int64) * (vol_bytes + 8_int64 * int(f%pftsz * nk, int64) + 12_int64 + 24_int64 * int(f%nproj, int64))
        expect_fetched = int(nbanks + 1, int64) * bank_bytes
        ! the trial of the device's construction crosses too: one sample of a volume of 125
        call assert_true(traffic%bytes_sent(GPU_SENT_VOLUMES) == expect_sent + 1044_int64, 'the traffic counts the bytes of the volumes sent')
        call assert_true(traffic%bytes_fetched(GPU_FETCHED_BANKS) == expect_fetched + 8_int64, 'and of the banks fetched')
        ! the device of smaller tiles first: the other then leaves the GPU to nobody
        call device_small%kill
        call device%kill
        deallocate(device, device_small)
        write(*,'(A,I0,A,I0,A,I0,A,F0.4,A,F0.4,A)') '  '//tag//': MLX peak ', traffic%peak_bytes(), ' bytes while the device lived, a volume ', &
            &vol_bytes, ', a tile at most ', min(bank_bytes, PROJECTOR_DEVICE_TILE_BYTES), '; start-up ', &
            &traffic%startup_seconds(GPU_START_DEVICE), ' s, of a second device ', traffic_small%startup_seconds(GPU_START_DEVICE), ' s'
        call assert_true(traffic%active_bytes() == 0_int64, 'after the kill MLX''s active memory is zero')
        call assert_true(traffic%peak_bytes() <= vol_bytes + min(bank_bytes, PROJECTOR_DEVICE_TILE_BYTES) + MIB, &
            &'alive at once on the GPU: one expanded volume and one tile''s bank')
        call gpu%kill
        deallocate(hostb, devb, againb)
        call kill_fixture(f)
        deallocate(f)
    end subroutine test_gpu_bank

end module simple_projector_device_tester
