!@descr: plane accumulation benchmark of simple_commanders_test_highlevel (measure only, no CTest entry)
! rec3D_accum_bench accumulates synthetic planes of one orientation fixture into the reconstructor's right-hand side and
! density by its walk. Every round's bytes are held to the walk at one thread
submodule (simple_commanders_test_highlevel) simple_commanders_test_highlevel_recbench
use, intrinsic :: iso_fortran_env, only: int32, int64
use simple_reconstructor,          only: reconstructor
use simple_bench_io,               only: load_average
implicit none
#include "simple_local_flags.inc"

character(len=7), parameter :: RECBENCH_FIXTURES(5)     = [character(len=7) :: 'uniform', 'top', 'side', 'tilt', 'cube']
integer,          parameter :: RECBENCH_BOXES(3)        = [96, 160, 256]
character(len=8), parameter :: RECBENCH_PGRPS(3)        = [character(len=8) :: 'c1', 'c4', 'd2']
integer,          parameter :: RECBENCH_NPLANES         = 500
integer,          parameter :: RECBENCH_NROUNDS         = 7        !< timed rounds after the warm one
integer,          parameter :: RECBENCH_NROUNDS_ONE     = 3        !< at one thread
integer,          parameter :: RECBENCH_SEED            = 20261128 !< planes depend on the fixture and the box only
real,             parameter :: RECBENCH_SMPD            = 1.0
real,             parameter :: RECBENCH_CONE            = 10.      !< degrees: the normals' spread of top, side and cube
real,             parameter :: RECBENCH_TILT            = 60.      !< degrees: the half range of the tilt series
character(len=*), parameter :: RECBENCH_TSV             = 'rec3D_accum_bench.tsv'
real,             parameter :: RECBENCH_KV          = 300., RECBENCH_CS = 2.7, RECBENCH_FRACA = 0.1
real,             parameter :: RECBENCH_DFX         = 1.5, RECBENCH_DFY = 1.7, RECBENCH_ANGAST = 30. !< microns, degrees
real,             parameter :: RECBENCH_SHIFT           = 2. !< pixels: the shifts' half range
integer,          parameter :: REC_ARM_BATCH            = 1  !< accumulate_batch's batch walk by its rule
integer,          parameter :: REC_NARMS                = 1
character(len=6), parameter :: REC_ARM_NAMES(REC_NARMS) = ['batch ']

contains

    module subroutine exec_test_rec3D_accum_bench( self, cline )
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        class(commander_test_rec3D_accum_bench), intent(inout) :: self
        class(cmdline),                          intent(inout) :: cline
        character(len=7), allocatable :: fixtures(:)
        character(len=8), allocatable :: pgrps(:)
        integer,          allocatable :: boxes(:)
        integer :: nplanes, nthr, nrounds, nthr0, nprocs, ifix, jfix, ibox, ipg
        logical :: l_list
        call read_bench_keys(cline, 'rec3D_accum_bench', fixtures, boxes, pgrps, nplanes, nthr, nrounds, nprocs, l_list)
        if( l_list ) return
        nthr0 = 1
        !$ nthr0 = omp_get_max_threads()
        write(logfhandle,'(a,i0,a,i0,a,i0,a,i0)') '>>> REC3D_ACCUM_BENCH planes ', nplanes, ' team ', nthr, ' of ', nprocs,&
            &' processors, rounds ', nrounds
        do ifix = 1,size(fixtures)
            jfix = findloc(RECBENCH_FIXTURES, fixtures(ifix), dim=1)
            do ibox = 1,size(boxes)
                do ipg = 1,size(pgrps)
                    call rec_bench_case(fixtures(ifix), jfix, boxes(ibox), trim(pgrps(ipg)), nplanes, nthr, nrounds, nprocs)
                enddo
            enddo
        enddo
        !$ call omp_set_num_threads(nthr0)
        call simple_end('**** SIMPLE_TEST_REC3D_ACCUM_BENCH NORMAL STOP ****')
    end subroutine exec_test_rec3D_accum_bench

    !> The keys both entries take: the fixture (suite=; list prints them), box, point group, planes, team and timed rounds;
    !! l_list when the caller is only to list the fixtures
    subroutine read_bench_keys( cline, prg, fixtures, boxes, pgrps, nplanes, nthr, nrounds, nprocs, l_list )
        !$ use omp_lib, only: omp_get_num_procs
        class(cmdline),                intent(inout) :: cline
        character(len=*),              intent(in)    :: prg
        character(len=7), allocatable, intent(out)   :: fixtures(:)
        integer, allocatable,          intent(out)   :: boxes(:)
        character(len=8), allocatable, intent(out)   :: pgrps(:)
        integer,                       intent(out)   :: nplanes, nthr, nrounds, nprocs
        logical,                       intent(out)   :: l_list
        type(string) :: str
        l_list   = .false.
        fixtures = RECBENCH_FIXTURES
        if( cline%defined('suite') )then
            str = cline%get_carg('suite')
            if( str%to_char() == 'list' )then
                write(logfhandle,'(a)') 'Available fixtures for '//prg//': uniform, top, side, tilt, cube'
                l_list = .true.
                call str%kill
                return
            endif
            if( .not. any(RECBENCH_FIXTURES == str%to_char()) ) THROW_HARD('no such fixture in '//prg//'; use suite=list')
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
        if( nplanes < 1 .or. nthr < 1 .or. nrounds < 1 ) THROW_HARD(prg//' needs nptcls, nthr and niter >= 1')
        if( any(boxes < 16) .or. any(mod(boxes, 2) /= 0) ) THROW_HARD(prg//' needs an even box of at least 16')
        call str%kill
    end subroutine read_bench_keys

    !> One cell of rec3D_accum_bench: the planes and particle records of the fixture (its poses, a shift each, one CTF),
    !! the walk's one-thread reference, then a warm round and nrounds timed rounds at the team; a row to the TSV
    subroutine rec_bench_case( fixture, ifixture, box, pgrp, nplanes, nthr, nrounds, nprocs )
        !$ use omp_lib, only: omp_set_num_threads
        character(len=*), intent(in) :: fixture, pgrp
        integer,          intent(in) :: ifixture, box, nplanes, nthr, nrounds, nprocs
        class(reconstructor), allocatable :: op
        type(ori),            allocatable :: poses(:)
        complex,              allocatable :: y(:,:,:), ref_b(:,:,:), b(:,:,:)
        real,                 allocatable :: ref_d(:,:,:), d(:,:,:), w(:), inv_sig2(:)
        type(oris)      :: os
        type(sym)       :: se
        type(ctfparams) :: ctfvars
        real(dp)        :: times(nrounds,REC_NARMS), tarm
        integer(int64)  :: ndiff(2,REC_NARMS)
        real            :: load1, sh(2)
        integer         :: iround, iarm, i, nranges(REC_NARMS), lindex(REC_NARMS)
        load1 = load_average()
        allocate(op)
        call op%new(box, RECBENCH_SMPD, fft_nthreads=1)
        call se%new(pgrp)
        call op%set_sym(se)
        call set_fixed_seed(RECBENCH_SEED + 1000 * ifixture + box)
        call make_rec_planes(op%get_lims2(), nplanes, y, w, inv_sig2)
        call make_poses(fixture, nplanes, poses)
        ctfvars%smpd   = RECBENCH_SMPD
        ctfvars%kv     = RECBENCH_KV
        ctfvars%cs     = RECBENCH_CS
        ctfvars%fraca  = RECBENCH_FRACA
        ctfvars%dfx    = RECBENCH_DFX
        ctfvars%dfy    = RECBENCH_DFY
        ctfvars%angast = RECBENCH_ANGAST
        call os%new(nplanes, .true.)
        do i = 1,nplanes
            call random_number(sh)
            call poses(i)%set_ctfvars(ctfvars)
            call poses(i)%set_shift(RECBENCH_SHIFT * (2. * sh - 1.))
            call os%set_ori(i, poses(i))
        enddo
        call op%prep_particles(os, use_ctf=.true., inv_sig2=inv_sig2, weights=w)
        ! the reference: the walk at one thread, whose bytes do not depend on the team or the ranges
        !$ call omp_set_num_threads(1)
        tarm = run_rec_arm(REC_ARM_BATCH, op, y, nranges(1), lindex(1))
        call op%get_raw_accum(ref_b, ref_d)
        !$ call omp_set_num_threads(nthr)
        ndiff = 0_int64
        do iround = 0,nrounds
            do iarm = 1,REC_NARMS
                tarm = run_rec_arm(iarm, op, y, nranges(iarm), lindex(iarm))
                if( iround > 0 ) times(iround,iarm) = tarm
                call op%get_raw_accum(b, d)
                ndiff(1,iarm) = max(ndiff(1,iarm), count_cmplx_diff(b, ref_b))
                ndiff(2,iarm) = max(ndiff(2,iarm), count_real_diff(d, ref_d))
                deallocate(b, d)
            enddo
        enddo
        do iarm = 1,REC_NARMS
            call write_row(RECBENCH_TSV, fixture, box, nplanes, pgrp, se%get_nsym(), nthr, nprocs, REC_ARM_NAMES(iarm),&
                &nranges(iarm), lindex(iarm), nrounds, times(:,iarm), ndiff(:,iarm), load1)
        enddo
        call op%kill
        call se%kill
        call os%kill
        do i = 1,nplanes
            call poses(i)%kill
        enddo
        deallocate(op, poses, y, ref_b, ref_d, w, inv_sig2)
    end subroutine rec_bench_case

    !> One arm of rec3D_accum_bench into zeroed accumulators (begin_accum, outside the time); returns the seconds of the
    !! batch alone and the walk's ranges and lattice index of its first chunk
    function run_rec_arm( arm, op, y, nranges, lindex ) result( secs )
        integer,              intent(in)    :: arm
        class(reconstructor), intent(inout) :: op
        complex, contiguous,  intent(in)    :: y(:,:,:)
        integer,              intent(out)   :: nranges, lindex
        real(dp)                :: secs
        integer(timer_int_kind) :: t0
        call op%begin_accum
        t0 = tic()
        select case(arm)
            case(REC_ARM_BATCH)
                call op%accumulate_batch(y, size(y,3), 1, ranges_used=nranges, index_used=lindex)
            case DEFAULT
                THROW_HARD('unknown arm; rec3D_accum_bench')
        end select
        secs = real(toc(t0), dp)
    end function run_rec_arm

    !> PCG planes on the operator's limits (the full both-sign-h disk's square): random complex values, one weight per
    !! plane in [0.5, 1.5) and an inverse noise spectrum over the native shells
    subroutine make_rec_planes( lims2, nplanes, y, w, inv_sig2 )
        integer,              intent(in)  :: lims2(2,2), nplanes
        complex, allocatable, intent(out) :: y(:,:,:)
        real, allocatable,    intent(out) :: w(:), inv_sig2(:)
        real, allocatable :: re(:,:), im(:,:)
        integer :: i, r
        allocate(y(lims2(1,1):lims2(1,2),lims2(2,1):lims2(2,2),nplanes), w(nplanes), inv_sig2(0:lims2(1,2)))
        allocate(re(lims2(1,1):lims2(1,2),lims2(2,1):lims2(2,2)), im(lims2(1,1):lims2(1,2),lims2(2,1):lims2(2,2)))
        do i = 1,nplanes
            call random_number(re)
            call random_number(im)
            y(:,:,i) = cmplx(re - 0.5, im - 0.5)
        enddo
        call random_number(w)
        w = w + 0.5
        do r = 0,lims2(1,2)
            inv_sig2(r) = 1. / (1. + 0.15 * real(r))
        enddo
        deallocate(re, im)
    end subroutine make_rec_planes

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
                    THROW_HARD('unknown fixture; rec3D_accum_bench')
            end select
            e(1) = modulo(rad2deg(atan2(n(2), n(1))), 360.)
            e(2) = rad2deg(acos(max(-1., min(1., n(3)))))
            e(3) = 360. * r(3)
            call poses(i)%new(.true.)
            call poses(i)%set_euler(e)
            rmat = poses(i)%get_mat()
            if( dot_product(rmat(3,:), n) < 0.9999 ) THROW_HARD('a fixture pose does not have its drawn normal; rec3D_accum_bench')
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

    !> the differing words of two complex volumes, one layer at a time (no copy of the whole volume)
    integer(int64) function count_cmplx_diff( a, b ) result( n )
        complex, intent(in) :: a(:,:,:), b(:,:,:)
        integer :: k
        if( any(shape(a) /= shape(b)) ) THROW_HARD('volumes of different shape; count_cmplx_diff')
        n = 0_int64
        do k = 1,size(a,3)
            n = n + count(transfer(a(:,:,k), [0_int32]) /= transfer(b(:,:,k), [0_int32]), kind=int64)
        enddo
    end function count_cmplx_diff

    !> the differing words of two real volumes, one layer at a time
    integer(int64) function count_real_diff( a, b ) result( n )
        real, intent(in) :: a(:,:,:), b(:,:,:)
        integer :: k
        if( any(shape(a) /= shape(b)) ) THROW_HARD('volumes of different shape; count_real_diff')
        n = 0_int64
        do k = 1,size(a,3)
            n = n + count(transfer(a(:,:,k), [0_int32]) /= transfer(b(:,:,k), [0_int32]), kind=int64)
        enddo
    end function count_real_diff

    !> one row per arm to the file tsv: the median, minimum and maximum of the timed rounds, the words of the numerator
    !! (the PCG's B) and of the density (its D) that differ from the first arm at one thread (the most over the rounds),
    !! the load before the cell
    subroutine write_row( tsv, fixture, box, nplanes, pgrp, nsym, nthr, nprocs, arm, nslabs, axis, nrounds, times, ndiff,&
        &load1 )
        character(len=*), intent(in) :: tsv, fixture, pgrp, arm
        integer,          intent(in) :: box, nplanes, nsym, nthr, nprocs, nslabs, axis, nrounds
        real(dp),         intent(in) :: times(:)
        integer(int64),   intent(in) :: ndiff(2)
        real,             intent(in) :: load1
        character(len=1), parameter :: TAB = achar(9)
        integer :: funit
        logical :: l_new
        inquire(file=tsv, exist=l_new)
        l_new = .not. l_new
        open(newunit=funit, file=tsv, position='append', action='write', status='unknown')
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
