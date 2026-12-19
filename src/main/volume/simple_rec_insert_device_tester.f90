!@descr: tests of the insertion on a device: the GPU device against the insertion by direct sums in double precision, and against the host's walk
module simple_rec_insert_device_tester
use, intrinsic :: iso_fortran_env,    only: int64
use simple_defs,                      only: sp, dp, DPI, OSMPL_PAD_FAC
use simple_compute_route,             only: gpu_route_built
use simple_gpu_budget,                only: gpu_budget
use simple_gpu_device,                only: gpu_device
use simple_gpu_traffic,               only: gpu_traffic
use simple_linalg,                    only: rad2deg
use simple_ori,                       only: ori
use simple_oris,                      only: oris
use simple_rec_insert_device,         only: rec_insert_device, rec_insert_setup, INSERT_NPOSE, INSERT_PS_SHX, INSERT_PS_SHY,&
    &INSERT_PS_WL, INSERT_PS_CS, INSERT_PS_DFSUM, INSERT_PS_DFDIFF, INSERT_PS_ANGAST, INSERT_PS_PHSHIFT, INSERT_PS_AMP,&
    &INSERT_PS_CTF, INSERT_PS_WEIGHT, INSERT_PS_PLANE
use simple_rec_insert_device_factory, only: make_rec_insert_device
use simple_ptcl_prep_device,          only: ptcl_prep_device, ptcl_prep_setup, PREP_NSCALARS, PREP_SC_MSK
use simple_ptcl_prep_device_factory,  only: make_ptcl_prep_device
use simple_gpu_array_device,          only: gpu_array
use simple_reconstructor,             only: reconstructor
use simple_sym,                       only: sym
use simple_test_pftc_ref_fixture,     only: reference_insert
use simple_test_utils,                only: assert_true, assert_int, set_fixed_seed
use simple_type_defs,                 only: ctfparams
implicit none

public :: run_all_rec_insert_device_tests, run_all_rec_insert_device_matrix_tests
private

integer,  parameter :: INSERT_SEED = 20261218
real,     parameter :: INSERT_SMPD = 1.3
! the device's half lattice against the insertion in double: relative rms of the weighted sums and of the weights;
! and against the host's walk in float32, for a group without operators on the lattice
real(dp), parameter :: REF_TOL_B = 2.5d-5, REF_TOL_D = 1.7d-5
real(dp), parameter :: HOST_TOL_B = 6.d-6, HOST_TOL_D = 4.d-6
integer,  parameter :: PLANT_NONE = 0, PLANT_OPERATOR = 1, PLANT_SLOT = 2
! held observations against the same handed over as the host's planes: the same values but for the last bits
real(dp), parameter :: HELD_TOL = 1.d-6

contains

    subroutine run_all_rec_insert_device_tests()
        call test_insert_device(16, 'd2', 12, PLANT_NONE)
        call test_insert_device(16, 'd2', 12, PLANT_OPERATOR)
        call test_insert_device(16, 'c1', 12, PLANT_SLOT)
        call test_held_observations(32, 24)
        call test_held_observations(24, 24)
    end subroutine run_all_rec_insert_device_tests

    subroutine run_all_rec_insert_device_matrix_tests()
        character(len=2), parameter :: PGRPS(5) = ['c1', 'c2', 'd2', 'c3', 'o ']
        integer :: ig
        do ig = 1, size(PGRPS)
            call test_insert_device(16, trim(PGRPS(ig)), 12, PLANT_NONE)
        enddo
        ! more poses than a chunk of the device holds
        call test_insert_device(24, 'c1', 600, PLANT_NONE)
    end subroutine run_all_rec_insert_device_matrix_tests

    ! np particles of box pixels under point group pgrp, with transfer functions, shifts and weights, their planes
    ! those of real images: the device's half lattice against the reference's and the host's. plant: an operator
    ! left out of the reference's group, or every pose's plane taken one slot on in the device's batch, must show
    subroutine test_insert_device( box, pgrp, np, plant )
        integer,          intent(in) :: box, np, plant
        character(len=*), intent(in) :: pgrp
        class(reconstructor),     allocatable :: op
        class(rec_insert_device), allocatable :: device
        type(gpu_device) :: gpu
        type(gpu_budget),  target :: budget
        type(gpu_traffic), target :: traffic
        type(rec_insert_setup) :: setup
        type(oris)             :: os
        type(ori)              :: o
        type(sym)              :: se
        type(ctfparams)        :: cp
        character(len=:), allocatable :: message, label
        complex,          allocatable :: y(:,:,:), yh(:,:,:), bh(:,:,:)
        real,             allocatable :: w(:), ps(:,:), rots(:,:,:), half(:,:,:,:), dh(:,:,:), re(:,:), im(:,:)
        complex(dp),      allocatable :: bvals(:,:), b8(:,:,:)
        real(dp),         allocatable :: dvals(:,:), d8(:,:,:), symmats(:,:,:)
        real(dp)    :: eb, ed, hb, hd, sb, sd, nb, nd, hsb, hsd, hnb, hnd, padsc, v
        complex(dp) :: cv
        real        :: rnd(6), smat(3,3), off_lattice
        integer     :: lims2(2,2), r, n, i, h, k, m, g, nsym, status, hh, nref
        label = pgrp//', box '//int2char(box)//', '//int2char(np)//' particles'
        if( plant == PLANT_OPERATOR ) label = label//', planted: an operator left out'
        if( plant == PLANT_SLOT )     label = label//', planted: a slot off by one'
        write(*,'(A)') 'test_insert_device: '//label
        if( .not. gpu_route_built() )then
            write(*,'(A)') '    the insertion device: skipped, built without MLX'
            return
        endif
        call gpu%new
        if( .not. gpu%is_usable() )then
            write(*,'(A)') '    the insertion device: skipped, '//gpu%why_not()
            return
        endif
        call set_fixed_seed(INSERT_SEED + box + np)
        allocate(op)
        call op%new(box, INSERT_SMPD)
        call se%new(pgrp)
        call op%set_sym(se)
        lims2 = op%get_lims2()
        r     = lims2(1,2)
        n     = OSMPL_PAD_FAC * box
        allocate(y(-r:r,-r:r,np), yh(0:r,-r:r,np), re(-r:r,-r:r), im(-r:r,-r:r), w(np))
        call os%new(np, .true.)
        call o%new(.true.)
        cp%smpd  = INSERT_SMPD
        cp%kv    = 300.
        cp%cs    = 2.7
        cp%fraca = 0.1
        do i = 1, np
            call random_number(rnd)
            call o%set_euler([360. * rnd(1), rad2deg(acos(2. * rnd(2) - 1.)), 360. * rnd(3)])
            cp%dfx    = 0.8 + 2. * rnd(4)
            cp%dfy    = cp%dfx + 0.2 * rnd(5)
            cp%angast = 180. * rnd(6)
            call o%set_ctfvars(cp)
            call random_number(rnd(1:2))
            call o%set_shift(4. * rnd(1:2) - 2.)
            call os%set_ori(i, o)
            call random_number(re)
            call random_number(im)
            y(:,:,i) = cmplx(re - 0.5, im - 0.5)
            ! the plane of a real image
            do h = 0, r
                do k = -r, r
                    if( h == 0 .and. k > 0 ) cycle
                    y(-h,-k,i) = conjg(y(h,k,i))
                enddo
            enddo
            y(0,0,i)  = cmplx(real(y(0,0,i)), 0.)
            yh(:,:,i) = y(0:r,:,i)
        enddo
        call random_number(w)
        w = w + 0.5
        call op%prep_particles(os, use_ctf=.true., weights=w)
        ! the host's walk
        call op%begin_accum
        call op%accumulate_batch(y, np, 1)
        call op%get_raw_accum(bh, dh)
        ! the device
        call traffic%new
        call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1, gpu%shares_host_memory())
        call make_rec_insert_device(budget, traffic, device, status, message)
        call assert_int(0, status, 'the insertion device is made; '//label)
        if( status /= 0 ) return
        call op%insert_setup(setup)
        call device%open(setup, status, message)
        call assert_int(0, status, 'the insertion device opens the accumulation; '//label)
        if( status /= 0 )then
            write(*,'(A)') '    '//message
            return
        endif
        write(*,'(A)') '    '//device%describe()
        call op%insert_poses([(i, i=1,np)], [(i, i=1,np)], ps, rots)
        if( plant == PLANT_SLOT ) ps(INSERT_PS_PLANE,:) = real(modulo([(i, i=1,np)], np))
        ! in two calls, so that an accumulation takes more than one batch
        call device%add(np, yh, np / 2, ps(:,1:np/2), rots(:,:,1:np/2), status, message)
        call assert_int(0, status, 'the device takes a batch; '//label)
        call device%add(np, yh, np - np / 2, ps(:,np/2+1:), rots(:,:,np/2+1:), status, message)
        call assert_int(0, status, 'the device takes a second batch; '//label)
        allocate(half(3,n/2+1,n,n))
        call device%fetch(half, status, message)
        call assert_int(0, status, 'the half lattice comes back; '//label)
        if( status /= 0 )then
            write(*,'(A)') '    '//message
            return
        endif
        ! the reference: every pose by direct sums in double, from the numbers the device was given
        nsym = se%get_nsym()
        off_lattice = 0.
        nref = nsym
        if( plant == PLANT_OPERATOR ) nref = nsym - 1
        allocate(symmats(3,3,nsym), bvals(-r:r,-r:r), dvals(-r:r,-r:r), b8(-n/2:n/2-1,-n/2:n/2-1,-n/2:n/2-1),&
            &d8(-n/2:n/2-1,-n/2:n/2-1,-n/2:n/2-1))
        do g = 1, nsym
            call se%get_sym_rmat(g, smat)
            symmats(:,:,g) = real(smat, dp)
            ! an operator on the lattice is taken as the lattice's, as the device applies it
            if( all(abs(smat - anint(smat)) < 1.e-4) )then
                off_lattice    = max(off_lattice, maxval(abs(smat - anint(smat))))
                symmats(:,:,g) = real(anint(smat), dp)
            endif
        enddo
        write(*,'(A,ES9.2)') '    the lattice operators'' largest distance from whole numbers:', off_lattice
        b8 = cmplx(0._dp, 0._dp, kind=dp)
        d8 = 0._dp
        call op%insert_poses([(i, i=1,np)], [(i, i=1,np)], ps, rots)
        do i = 1, np
            bvals = cmplx(0._dp, 0._dp, kind=dp)
            dvals = 0._dp
            do h = -r, r
                do k = -r, r
                    if( h * h + k * k > r * r ) cycle
                    call sample_value(real(ps(:,i), dp), h, k, box, cmplx(y(h,k,i), kind=dp), real(setup%lut(3:4,merge(k, -k, h >= 0),abs(h)), dp), cv, v)
                    bvals(h,k) = cv
                    dvals(h,k) = v
                enddo
            enddo
            call reference_insert(n, r, real(rots(:,:,i), dp), nref, symmats(:,:,1:nref), bvals, dvals, b8, d8)
        enddo
        padsc = real(OSMPL_PAD_FAC, dp)**3
        sb = 0._dp; sd = 0._dp; nb = 0._dp; nd = 0._dp
        hsb = 0._dp; hsd = 0._dp; hnb = 0._dp; hnd = 0._dp
        do m = -n/2, n/2 - 1
            do k = -n/2, n/2 - 1
                do hh = 0, n/2
                    h = hh
                    if( hh == n/2 ) h = -n/2
                    cv  = padsc * cmplx(half(1,hh+1,k+n/2+1,m+n/2+1), half(2,hh+1,k+n/2+1,m+n/2+1), kind=dp)
                    v   = real(half(3,hh+1,k+n/2+1,m+n/2+1), dp)
                    sb  = sb + abs(cv - b8(h,k,m))**2
                    nb  = nb + abs(b8(h,k,m))**2
                    sd  = sd + (v - d8(h,k,m))**2
                    nd  = nd + d8(h,k,m)**2
                    hsb = hsb + abs(cv - cmplx(bh(h,k,m), kind=dp))**2
                    hnb = hnb + abs(cmplx(bh(h,k,m), kind=dp))**2
                    hsd = hsd + (v - real(dh(h,k,m), dp))**2
                    hnd = hnd + real(dh(h,k,m), dp)**2
                enddo
            enddo
        enddo
        eb = sqrt(sb / nb)
        ed = sqrt(sd / nd)
        hb = sqrt(hsb / hnb)
        hd = sqrt(hsd / hnd)
        write(*,'(A,4(1X,ES9.2))') '    device against the reference, sums and weights; against the host''s walk:', eb, ed, hb, hd
        select case( plant )
            case( PLANT_NONE )
                call assert_true(eb <= REF_TOL_B .and. ed <= REF_TOL_D, 'the device''s half lattice is the reference''s; '//label)
                ! the host walks its own operators, which sit a rounding off the lattice's: compared where it has none
                if( off_lattice == 0. )then
                    call assert_true(hb <= HOST_TOL_B .and. hd <= HOST_TOL_D, 'the device''s half lattice is the host''s walk within float32; '//label)
                endif
            case( PLANT_OPERATOR )
                call assert_true(eb > 30._dp * REF_TOL_B .and. ed > 30._dp * REF_TOL_D, 'an operator left out of the reference is seen; '//label)
            case( PLANT_SLOT )
                call assert_true(eb > 30._dp * REF_TOL_B, 'a pose that takes its neighbour''s observation is seen; '//label)
        end select
        call device%kill
        deallocate(device)
        call budget%kill
        call traffic%kill
        call op%kill
        call os%kill
        call o%kill
        call se%kill
    end subroutine test_insert_device

    ! Observations the preparation's device leaves on the GPU go into the lattice as the same observations fetched
    ! and handed over as the host's planes: raw images of box pixels cropped to nc
    subroutine test_held_observations( box, nc )
        integer, intent(in) :: box, nc
        integer,                  parameter   :: NP = 9
        class(reconstructor),     allocatable :: op
        class(rec_insert_device), allocatable :: device
        class(ptcl_prep_device),  allocatable :: prep
        class(gpu_array),         allocatable :: hpft, hctf, hobs
        type(gpu_device) :: gpu
        type(gpu_budget),  target :: budget
        type(gpu_traffic), target :: traffic
        type(rec_insert_setup) :: setup
        type(ptcl_prep_setup)  :: psetup
        type(oris)             :: os
        type(ori)              :: o
        type(ctfparams)        :: cp
        character(len=:), allocatable :: message, label
        complex,          allocatable :: planes(:,:,:), yh(:,:,:)
        real,             allocatable :: imgs(:,:,:), scalars(:,:), powers(:,:), ps(:,:), rots(:,:,:), half_held(:,:,:,:), half_host(:,:,:,:)
        real     :: rnd(6)
        real(dp) :: eb, ed
        integer  :: status, i, r, n, h, k
        label = 'box '//int2char(box)//' cropped to '//int2char(nc)
        write(*,'(A)') 'test_held_observations: '//label
        if( .not. gpu_route_built() ) return
        call gpu%new
        if( .not. gpu%is_usable() ) return
        call set_fixed_seed(INSERT_SEED + box + nc)
        r = nc / 2
        n = OSMPL_PAD_FAC * nc
        call traffic%new
        call budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), 1, gpu%shares_host_memory())
        call make_ptcl_prep_device(budget, traffic, prep, status, message)
        if( failed('the preparation device is made') ) return
        call make_rec_insert_device(budget, traffic, device, status, message)
        if( failed('the insertion device is made') ) return
        ! raw images and a preparation that only the observations are read from
        psetup%box      = box
        psetup%box_crop = nc
        psetup%kfrom    = 2
        psetup%edge     = 6
        allocate(psetup%rings(2,4,1), psetup%noise(box*box,2), imgs(box,box,NP), scalars(PREP_NSCALARS,NP), powers(1,NP))
        psetup%rings = reshape([0., -2., 2., 0., 0., 2., -2., 0.], [2,4,1])
        psetup%noise = 1.
        call random_number(imgs)
        scalars = 0.
        scalars(PREP_SC_MSK,:) = 0.4 * real(nc)
        call prep%load(psetup, status, message)
        if( failed('the preparation device takes the pass') ) return
        call prep%prepare(NP, imgs, scalars, .true., hpft, hctf, hobs, powers, status, message)
        if( failed('the observations are prepared') ) return
        allocate(planes(r+1,nc,NP), yh(0:r,-r:r,NP))
        call prep%fetch_obs(hobs, NP, planes, status, message)
        if( failed('the observations come back') ) return
        do i = 1, NP
            do k = -r, r - 1
                yh(:,k,i) = planes(:,k+r+1,i)
            enddo
            ! the last column is the first one's mate
            do h = 0, r
                yh(h,r,i) = planes(h+1,1,i)
            enddo
            yh(0,r,i) = conjg(planes(1,1,i))
        enddo
        ! poses with transfer functions, shifts and weights
        allocate(op)
        call op%new(nc, INSERT_SMPD)
        call os%new(NP, .true.)
        call o%new(.true.)
        cp%smpd  = INSERT_SMPD
        cp%kv    = 300.
        cp%cs    = 2.7
        cp%fraca = 0.1
        do i = 1, NP
            call random_number(rnd)
            call o%set_euler([360. * rnd(1), rad2deg(acos(2. * rnd(2) - 1.)), 360. * rnd(3)])
            cp%dfx    = 0.8 + 2. * rnd(4)
            cp%dfy    = cp%dfx + 0.2 * rnd(5)
            cp%angast = 180. * rnd(6)
            call o%set_ctfvars(cp)
            call random_number(rnd(1:2))
            call o%set_shift(4. * rnd(1:2) - 2.)
            call os%set_ori(i, o)
        enddo
        call op%prep_particles(os, use_ctf=.true.)
        call op%insert_setup(setup)
        call op%insert_poses([(i, i=1,NP)], [(i, i=1,NP)], ps, rots)
        allocate(half_held(3,n/2+1,n,n), half_host(3,n/2+1,n,n))
        call device%open(setup, status, message)
        if( failed('the insertion device opens for held observations') ) return
        call device%add_held(hobs, nc, NP, ps, rots, status, message)
        if( failed('the device takes held observations') ) return
        call device%fetch(half_held, status, message)
        if( failed('the held accumulation comes back') ) return
        call device%open(setup, status, message)
        if( failed('the insertion device opens for host planes') ) return
        call device%add(NP, yh, NP, ps, rots, status, message)
        if( failed('the device takes host planes') ) return
        call device%fetch(half_host, status, message)
        if( failed('the host-plane accumulation comes back') ) return
        eb = sqrt(sum(real(half_held(1:2,:,:,:) - half_host(1:2,:,:,:), dp)**2) / sum(real(half_host(1:2,:,:,:), dp)**2))
        ed = sqrt(sum(real(half_held(3,:,:,:) - half_host(3,:,:,:), dp)**2) / sum(real(half_host(3,:,:,:), dp)**2))
        write(*,'(A,2(1X,ES9.2))') '    held observations against the same as host planes, sums and weights:', eb, ed
        call assert_true(eb <= HELD_TOL .and. ed <= HELD_TOL, 'held observations go in as the host''s planes of them; '//label)
        call cleanup()
    contains
        logical function failed( step )
            character(len=*), intent(in) :: step
            call assert_int(0, status, step//'; '//label)
            failed = status /= 0
            if( failed )then
                if( allocated(message) ) write(*,'(A)') '    '//message
                call cleanup()
            endif
        end function failed

        subroutine cleanup()
            if( allocated(hpft) ) call hpft%kill
            if( allocated(hctf) ) call hctf%kill
            if( allocated(hobs) ) call hobs%kill
            if( allocated(prep) ) call prep%kill
            if( allocated(device) ) call device%kill
            call budget%kill
            call traffic%kill
            if( allocated(op) )then
                call op%kill
                call os%kill
                call o%kill
            endif
        end subroutine cleanup
    end subroutine test_held_observations

    ! A sample's weighted value and its squared transfer's weight in double from a pose's numbers q: the value
    ! y of the observation at (h,k) times the transfer function, the weight and the shell's weight wk(1), turned
    ! by the shift's phase; the squared transfer times the weight and wk(2)
    pure subroutine sample_value( q, h, k, box, y, wk, bval, dval )
        real(dp),    intent(in)  :: q(INSERT_NPOSE), wk(2)
        integer,     intent(in)  :: h, k, box
        complex(dp), intent(in)  :: y
        complex(dp), intent(out) :: bval
        real(dp),    intent(out) :: dval
        real(dp) :: c, s2, ang, df, arg
        c = 1._dp
        if( q(INSERT_PS_CTF) > 0.5_dp )then
            s2  = (real(h, dp)**2 + real(k, dp)**2) / real(box, dp)**2
            ang = atan2(real(k, dp), real(h, dp))
            df  = 0.5_dp * (q(INSERT_PS_DFSUM) + cos(2._dp * (ang - q(INSERT_PS_ANGAST))) * q(INSERT_PS_DFDIFF))
            c   = sin(DPI * q(INSERT_PS_WL) * s2 * (df - q(INSERT_PS_CS) * s2) + q(INSERT_PS_PHSHIFT) + q(INSERT_PS_AMP))
            if( q(INSERT_PS_CTF) > 1.5_dp ) c = abs(c)
        endif
        arg  = real(h, dp) * q(INSERT_PS_SHX) + real(k, dp) * q(INSERT_PS_SHY)
        bval = c * q(INSERT_PS_WEIGHT) * wk(1) * cmplx(cos(arg), -sin(arg), kind=dp) * y
        dval = c * c * q(INSERT_PS_WEIGHT) * wk(2)
    end subroutine sample_value

    pure function int2char( i ) result( c )
        integer, intent(in) :: i
        character(len=:), allocatable :: c
        character(len=12) :: buf
        write(buf,'(I0)') i
        c = trim(buf)
    end function int2char

end module simple_rec_insert_device_tester
