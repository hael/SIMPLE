!@descr: plane insertion benchmark of simple_commanders_test_highlevel (measure only, no CTest entry)
! Synthetic planes of one orientation fixture are inserted into the expanded lattice of a gridding reconstructor
! per arm (the per-plane loop, the batch entry, the batch entry per plane); every round's bytes are held to the
! per-plane loop at one thread
submodule (simple_commanders_test_highlevel) simple_commanders_test_highlevel_recbench
use, intrinsic :: iso_fortran_env, only: int32, int64
use simple_reconstructor, only: reconstructor
use simple_parameters,    only: parameters
use simple_sp_project,    only: sp_project
use simple_ftiter,        only: ftiter
use simple_math,          only: ceil_div, floor_div
use simple_bench_io,      only: load_average
implicit none
#include "simple_local_flags.inc"

character(len=*), parameter :: RECBENCH_TSV         = 'rec_insert_bench.tsv'
character(len=7), parameter :: RECBENCH_FIXTURES(5) = [character(len=7) :: 'uniform', 'top', 'side', 'tilt', 'cube']
integer,          parameter :: RECBENCH_BOXES(3)    = [96, 160, 256]
character(len=8), parameter :: RECBENCH_PGRPS(3)    = [character(len=8) :: 'c1', 'c4', 'd2']
integer,          parameter :: RECBENCH_NPLANES     = 500
integer,          parameter :: RECBENCH_NROUNDS     = 7         !< timed rounds after the warm one
integer,          parameter :: RECBENCH_NROUNDS_ONE = 3         !< at one thread
integer,          parameter :: RECBENCH_SEED        = 20261128  !< planes depend on the fixture and the box only
real,             parameter :: RECBENCH_SMPD        = 1.0
real,             parameter :: RECBENCH_CONE        = 10.       !< degrees: the normals' spread of top, side and cube
real,             parameter :: RECBENCH_TILT        = 60.       !< degrees: the half range of the tilt series
integer,          parameter :: ARM_PLANE            = 1         !< insert_plane_oversamp once per plane
integer,          parameter :: ARM_BATCH            = 2         !< insert_planes_batch with the whole batch
integer,          parameter :: ARM_BATCH1           = 3         !< insert_planes_batch once per plane
integer,          parameter :: NARMS                = 3
character(len=6), parameter :: ARM_NAMES(NARMS)     = ['plane ', 'batch ', 'batch1']

contains

module subroutine exec_test_rec_insert_bench( self, cline )
    !$ use omp_lib, only: omp_get_num_procs, omp_get_max_threads, omp_set_num_threads
    class(commander_test_rec_insert_bench), intent(inout) :: self
    class(cmdline),                         intent(inout) :: cline
    character(len=7), allocatable :: fixtures(:)
    character(len=8), allocatable :: pgrps(:)
    integer,          allocatable :: boxes(:)
    type(string) :: str
    integer      :: nplanes, nthr, nrounds, nthr0, nprocs, ifix, jfix, ibox, ipg
    fixtures = RECBENCH_FIXTURES
    if( cline%defined('suite') )then
        str = cline%get_carg('suite')
        if( str%to_char() == 'list' )then
            write(logfhandle,'(a)') 'Available fixtures for rec_insert_bench: uniform, top, side, tilt, cube'
            return
        endif
        if( .not. any(RECBENCH_FIXTURES == str%to_char()) ) THROW_HARD('no such fixture in rec_insert_bench; use suite=list')
        fixtures = [character(len=7) :: str%to_char()]
    endif
    boxes = RECBENCH_BOXES
    if( cline%defined('box') ) boxes = [cline%get_iarg('box')]
    pgrps = RECBENCH_PGRPS
    if( cline%defined('pgrp') )then
        str   = cline%get_carg('pgrp')
        pgrps = [character(len=8) :: str%to_char()]
    endif
    nplanes = RECBENCH_NPLANES
    if( cline%defined('nptcls') ) nplanes = cline%get_iarg('nptcls')
    nprocs = 1
    !$ nprocs = omp_get_num_procs()
    nthr = nprocs
    if( cline%defined('nthr') ) nthr = cline%get_iarg('nthr')
    nrounds = RECBENCH_NROUNDS
    if( nthr == 1 ) nrounds = RECBENCH_NROUNDS_ONE
    if( cline%defined('niter') ) nrounds = cline%get_iarg('niter')
    if( nplanes < 1 .or. nthr < 1 .or. nrounds < 1 ) THROW_HARD('rec_insert_bench needs nptcls, nthr and niter >= 1')
    if( any(boxes < 16) .or. any(mod(boxes, 2) /= 0) ) THROW_HARD('rec_insert_bench needs an even box of at least 16')
    nthr0 = 1
    !$ nthr0 = omp_get_max_threads()
    write(logfhandle,'(a,i0,a,i0,a,i0,a,i0)') '>>> REC_INSERT_BENCH planes ', nplanes, ' team ', nthr, ' of ', nprocs,&
        &' processors, rounds ', nrounds
    do ifix = 1,size(fixtures)
        jfix = findloc(RECBENCH_FIXTURES, fixtures(ifix), dim=1)
        do ibox = 1,size(boxes)
            do ipg = 1,size(pgrps)
                call bench_case(fixtures(ifix), jfix, boxes(ibox), trim(pgrps(ipg)), nplanes, nthr, nrounds, nprocs)
            enddo
        enddo
    enddo
    !$ call omp_set_num_threads(nthr0)
    call str%kill
    call simple_end('**** SIMPLE_TEST_REC_INSERT_BENCH NORMAL STOP ****')
end subroutine exec_test_rec_insert_bench

!> One cell: the planes and poses of the fixture, the one-thread reference, then a warm round and nrounds timed
!! rounds at the team, the arms alternating within a round; a row per arm to the TSV
subroutine bench_case( fixture, ifixture, box, pgrp, nplanes, nthr, nrounds, nprocs )
    !$ use omp_lib, only: omp_set_num_threads
    character(len=*), intent(in) :: fixture, pgrp
    integer,          intent(in) :: ifixture, box, nplanes, nthr, nrounds, nprocs
    class(parameters),    allocatable, target :: params
    class(sp_project),    allocatable :: spproj
    class(reconstructor), allocatable :: rec
    type(fplane_type),    allocatable :: fpls(:)
    type(ori),            allocatable :: poses(:)
    complex,              allocatable :: ref_cmat(:,:,:)
    real,                 allocatable :: ref_rho(:,:,:), w(:)
    type(sym)      :: se
    real(dp)       :: times(nrounds,NARMS), tarm
    integer(int64) :: ndiff(2,NARMS)
    real           :: load1
    integer        :: iround, iarm, i, nslabs(NARMS), axis(NARMS)
    load1 = load_average()
    allocate(params, spproj, rec)
    params%box        = box
    params%box_crop   = box
    params%box_croppd = OSMPL_PAD_FAC * box
    params%smpd       = RECBENCH_SMPD
    params%smpd_crop  = RECBENCH_SMPD
    params%nstates    = 1
    params%numlen     = 1
    params%oritype    = 'cls3D'
    call rec%new_accumulator(params, spproj, expand=.true., wthreads=.false.)
    call se%new(pgrp)
    call set_fixed_seed(RECBENCH_SEED + 1000 * ifixture + box)
    call make_planes(box, nplanes, fpls, w)
    call make_poses(fixture, nplanes, poses)
    ! the reference: the per-plane loop at one thread
    !$ call omp_set_num_threads(1)
    tarm = run_arm(ARM_PLANE, rec, se, poses, fpls, w, nslabs(1), axis(1))
    ref_cmat = rec%cmat_exp
    ref_rho  = rec%rho_exp
    !$ call omp_set_num_threads(nthr)
    ndiff = 0_int64
    do iround = 0,nrounds
        do iarm = 1,NARMS
            tarm = run_arm(iarm, rec, se, poses, fpls, w, nslabs(iarm), axis(iarm))
            if( iround > 0 ) times(iround,iarm) = tarm
            ndiff(1,iarm) = max(ndiff(1,iarm), count_cmat_diff(rec%cmat_exp, ref_cmat))
            ndiff(2,iarm) = max(ndiff(2,iarm), count_rho_diff(rec%rho_exp, ref_rho))
        enddo
    enddo
    do iarm = 1,NARMS
        call write_row(fixture, box, nplanes, pgrp, se%get_nsym(), nthr, nprocs, ARM_NAMES(iarm), nslabs(iarm),&
            &axis(iarm), nrounds,&
            &times(:,iarm), ndiff(:,iarm), load1)
    enddo
    call rec%kill
    call se%kill
    do i = 1,nplanes
        call poses(i)%kill
    enddo
    deallocate(params, spproj, rec, fpls, poses, ref_cmat, ref_rho, w)
end subroutine bench_case

!> One arm into the zeroed lattice; returns the seconds of the insertion alone and the slab geometry the batch entry
!! took (zero for the per-plane arm; the axis is zero for batch1, whose planes each choose it)
function run_arm( arm, rec, se, poses, fpls, w, nslabs, axis ) result( secs )
    integer,              intent(in)    :: arm
    class(reconstructor), intent(inout) :: rec
    class(sym),           intent(inout) :: se
    type(ori),            intent(inout) :: poses(:)
    type(fplane_type),    intent(in)    :: fpls(:)
    real,                 intent(in)    :: w(:)
    integer,              intent(out)   :: nslabs, axis
    real(dp)                :: secs
    integer(timer_int_kind) :: t0
    integer                 :: i
    nslabs = 0
    axis   = 0
    call rec%reset_exp
    t0 = tic()
    select case(arm)
        case(ARM_PLANE)
            do i = 1,size(fpls)
                call rec%insert_plane_oversamp(se, poses(i), fpls(i), w=w(i))
            enddo
        case(ARM_BATCH)
            call rec%insert_planes_batch(se, poses, fpls, w, nslabs=nslabs, axis=axis)
        case(ARM_BATCH1)
            do i = 1,size(fpls)
                call rec%insert_planes_batch(se, poses(i:i), fpls(i:i), w(i:i), nslabs=nslabs)
            enddo
        case DEFAULT
            THROW_HARD('unknown arm; rec_insert_bench')
    end select
    secs = real(toc(t0), dp)
end function run_arm

!> Planes as gen_fplane4rec leaves them (native lattice, k <= 0, padded limits): a random numerator, a positive
!! density term, and one weight per plane in [0.5, 1.5)
subroutine make_planes( box, nplanes, fpls, w )
    integer,                        intent(in)  :: box, nplanes
    type(fplane_type), allocatable, intent(out) :: fpls(:)
    real,              allocatable, intent(out) :: w(:)
    real, allocatable :: re(:,:), im(:,:)
    type(ftiter)      :: fit
    integer           :: frlims(3,2), nyq, hlo, hhi, klo, i
    call fit%new([OSMPL_PAD_FAC*box, OSMPL_PAD_FAC*box, 1], RECBENCH_SMPD)
    frlims = fit%loop_lims(3)
    nyq    = fit%get_lfny(1)
    hlo    = ceil_div (frlims(1,1), OSMPL_PAD_FAC)
    hhi    = floor_div(frlims(1,2), OSMPL_PAD_FAC)
    klo    = ceil_div (frlims(2,1), OSMPL_PAD_FAC)
    allocate(fpls(nplanes), w(nplanes), re(hlo:hhi,klo:0), im(hlo:hhi,klo:0))
    do i = 1,nplanes
        fpls(i)%frlims = frlims
        fpls(i)%nyq    = nyq
        ! explicit bounds: an expression assigned to an unallocated array would start at 1
        allocate(fpls(i)%cmplx_plane(hlo:hhi,klo:0), fpls(i)%ctfsq_plane(hlo:hhi,klo:0))
        call random_number(re)
        call random_number(im)
        fpls(i)%cmplx_plane = cmplx(re - 0.5, im - 0.5)
        call random_number(re)
        fpls(i)%ctfsq_plane = re + 0.01
    enddo
    call random_number(w)
    w = w + 0.5
    deallocate(re, im)
end subroutine make_planes

!> The poses of a fixture; a plane's normal is the third row of its rotation matrix (sin e2 cos e1,
!! sin e2 sin e1, cos e2), which is checked against the drawn one
subroutine make_poses( fixture, nplanes, poses )
    character(len=*),       intent(in)  :: fixture
    integer,                intent(in)  :: nplanes
    type(ori), allocatable, intent(out) :: poses(:)
    real    :: r(3), n(3), e(3), rmat(3,3), cone_cos, cone_sin, t
    integer :: i
    cone_cos = cos(deg2rad(RECBENCH_CONE))
    cone_sin = sin(deg2rad(RECBENCH_CONE))
    allocate(poses(nplanes))
    do i = 1,nplanes
        call random_number(r)
        select case(trim(fixture))
            case('uniform')
                n = normal_at(2. * r(1) - 1., 360. * r(2))
            case('top')
                n = normal_at(1. - r(1) * (1. - cone_cos), 360. * r(2))
            case('side')
                n = normal_at((2. * r(1) - 1.) * cone_sin, 360. * r(2))
            case('tilt')
                ! one axis, one in-plane angle, the tilts evenly spread
                t    = -RECBENCH_TILT + 2. * RECBENCH_TILT * real(i - 1) / real(max(1, nplanes - 1))
                n    = [sin(deg2rad(t)), 0., cos(deg2rad(t))]
                r(3) = 0.
            case('cube')
                n = normal_at(1. - r(1) * (1. - cone_cos), 360. * r(2))
                select case(mod(i, 3))
                    case(1)
                        n = [n(3), n(1), n(2)]
                    case(2)
                        n = [n(2), n(3), n(1)]
                end select
            case DEFAULT
                THROW_HARD('unknown fixture; rec_insert_bench')
        end select
        e(1) = modulo(rad2deg(atan2(n(2), n(1))), 360.)
        e(2) = rad2deg(acos(max(-1., min(1., n(3)))))
        e(3) = 360. * r(3)
        call poses(i)%new(.true.)
        call poses(i)%set_euler(e)
        rmat = poses(i)%get_mat()
        if( dot_product(rmat(3,:), n) < 0.9999 ) THROW_HARD('a fixture pose does not have its drawn normal; rec_insert_bench')
    enddo

  contains

    !> the unit normal of polar cosine c and azimuth phi (degrees)
    function normal_at( c, phi ) result( nrm )
        real, intent(in) :: c, phi
        real :: nrm(3), s
        s   = sqrt(max(0., 1. - c * c))
        nrm = [s * cos(deg2rad(phi)), s * sin(deg2rad(phi)), c]
    end function normal_at

end subroutine make_poses

integer(int64) function count_cmat_diff( a, b ) result( n )
    complex, intent(in) :: a(:,:,:), b(:,:,:)
    if( any(shape(a) /= shape(b)) ) THROW_HARD('numerators of different shape; rec_insert_bench')
    n = count(transfer(a, [0_int32]) /= transfer(b, [0_int32]), kind=int64)
end function count_cmat_diff

integer(int64) function count_rho_diff( a, b ) result( n )
    real, intent(in) :: a(:,:,:), b(:,:,:)
    if( any(shape(a) /= shape(b)) ) THROW_HARD('densities of different shape; rec_insert_bench')
    n = count(transfer(a, [0_int32]) /= transfer(b, [0_int32]), kind=int64)
end function count_rho_diff

!> one row per arm: the median, minimum and maximum of the timed rounds, the words of the numerator and of the
!! density that differ from the per-plane loop at one thread (the most over the rounds), the load before the cell
subroutine write_row( fixture, box, nplanes, pgrp, nsym, nthr, nprocs, arm, nslabs, axis, nrounds, times, ndiff, load1 )
    character(len=*), intent(in) :: fixture, pgrp, arm
    integer,          intent(in) :: box, nplanes, nsym, nthr, nprocs, nslabs, axis, nrounds
    real(dp),         intent(in) :: times(:)
    integer(int64),   intent(in) :: ndiff(2)
    real,             intent(in) :: load1
    character(len=1), parameter :: TAB = achar(9)
    integer :: funit
    logical :: l_new
    inquire(file=RECBENCH_TSV, exist=l_new)
    l_new = .not. l_new
    open(newunit=funit, file=RECBENCH_TSV, position='append', action='write', status='unknown')
    if( l_new ) write(funit,'(a)') 'fixture'//TAB//'box'//TAB//'planes'//TAB//'pgrp'//TAB//'nsym'//TAB//'nthr'//TAB//&
        &'nprocs'//TAB//'arm'//TAB//'slabs'//TAB//'axis'//TAB//'rounds'//TAB//'median_s'//TAB//'min_s'//TAB//&
        &'max_s'//TAB//'diff_words_cmat'//TAB//'diff_words_rho'//TAB//'load1'
    write(funit,'(a,2(a,i0),2a,3(a,i0),2a,3(a,i0),3(a,f10.5),2(a,i0),a,f6.2)') trim(fixture), TAB, box, TAB, nplanes,&
        &TAB, trim(pgrp), TAB, nsym, TAB, nthr, TAB, nprocs, TAB, trim(arm), TAB, nslabs, TAB, axis, TAB, nrounds,&
        &TAB, median(times), TAB, minval(times), TAB, maxval(times), TAB, ndiff(1), TAB, ndiff(2), TAB, load1
    close(funit)
    write(logfhandle,'(4x,a,a,i0,a,a,a,i0,a,a,a,f9.5,a,f9.5,a,f9.5,a,i0,a,i0,a,f6.2)') trim(fixture), ' box=', box,&
        &' pgrp=', trim(pgrp), ' nthr=', nthr, ' arm=', trim(arm), ' median=', median(times), ' min=', minval(times),&
        &' max=', maxval(times), ' s; differing words ', ndiff(1), ' and ', ndiff(2), '; load ', load1
end subroutine write_row

end submodule simple_commanders_test_highlevel_recbench
