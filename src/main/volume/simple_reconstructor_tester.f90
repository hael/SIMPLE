!@descr: unit tests of the weighted gridding insertion (simple_reconstructor)
! Linearity: a plane inserted with weight w equals the plane inserted with weight one and the
! accumulators scaled by w, to round-off; weight one is the unweighted insertion bit for bit.
! The batch insertion gives the per-plane insertion's bytes for every slab geometry and team.
submodule (simple_reconstructor) simple_reconstructor_tester
use, intrinsic :: iso_fortran_env, only: int32, int64
use simple_fplane_grid,     only: fplane_grid
use simple_sp_project,      only: sp_project
use simple_memoize_ft_maps, only: forget_ft_maps, memoize_ft_maps
use simple_type_defs,       only: CTFFLAG_NO
use simple_math_ft,         only: fplane_shift
use simple_test_utils
implicit none

integer, parameter :: BOX     = 16
integer, parameter :: NPLANES = 12
integer, parameter :: SEED    = 20261007
real,    parameter :: SMPD    = 2.0
real,    parameter :: RELTOL  = 1.e-6

contains

    module subroutine run_all_reconstructor_tests()
        write(*,'(A)') '**** running all reconstructor tests ****'
        call test_weighted_insertion_linearity()
        write(*,'(A)') 'test_fplane_shift'
        call test_fplane_shift()
        write(*,'(A)') 'test_wiener_ridge_scale_free'
        call test_wiener_ridge_scale_free()
        write(*,'(A)') 'test_batch_insertion_identity'
        call test_batch_insertion_identity()
        write(*,'(A)') 'test_plane_batch_pool'
        call test_plane_batch_pool()
    end subroutine run_all_reconstructor_tests

    !> The re-shift of a reconstruction plane (fplane_shift, the weighted insertion's extra poses): the plane
    !! generated at shift s1 and re-shifted by s2 - s1 is the plane generated at s2, to round-off, its CTF^2 plane
    !! the same bit for bit; a zero re-shift is the identity; and inserting the re-shifted plane equals inserting
    !! the plane generated at s2
    subroutine test_fplane_shift()
        real,             parameter :: S1(2) = [0.7, -1.3], S2(2) = [2.1, 0.4]
        type(parameters), target    :: params
        type(sp_project)            :: project
        type(reconstructor)         :: ra, rb
        type(ori)                   :: o
        type(sym)                   :: c1sym
        type(ctfparams)             :: ctfparms
        ! on the heap: gfortran 15.2.0 at -O3 falsely warns that stack planes are used uninitialized
        type(fplane_type), allocatable :: fpl1, fpl2, fpl12, fpl0
        type(fplane_grid)              :: grid
        type(image)                    :: obs, obs_pad
        complex,           allocatable :: ca(:,:,:), cb(:,:,:)
        real,              allocatable :: img(:,:,:), da(:,:,:), db(:,:,:)
        real                           :: r, cerr, derr
        integer                        :: j, k
        params%box        = BOX
        params%box_crop   = BOX
        params%box_croppd = OSMPL_PAD_FAC * BOX
        params%smpd_crop  = SMPD
        params%nstates    = 1
        params%numlen     = 1
        params%oritype    = 'cls3D'
        call obs%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call obs_pad%new([OSMPL_PAD_FAC*BOX,OSMPL_PAD_FAC*BOX,1], SMPD, wthreads=.false.)
        call grid%new(OSMPL_PAD_FAC*BOX)
        call o%new(.false.)
        call o%set_euler([37., 64., 112.])
        call c1sym%new('c1')
        call memoize_ft_maps([OSMPL_PAD_FAC*BOX,OSMPL_PAD_FAC*BOX,1], SMPD)
        ctfparms%smpd    = SMPD
        ctfparms%ctfflag = CTFFLAG_NO
        call set_fixed_seed(SEED + 1)
        allocate(img(BOX,BOX,1))
        do k = 1, BOX
            do j = 1, BOX
                call random_number(r)
                img(j,k,1) = r - 0.5
            enddo
        enddo
        call obs%set_rmat(img, .false.)
        call obs%pad(obs_pad, backgr=0., antialiasing=.false.)
        call obs_pad%fft()
        allocate(fpl1, fpl2, fpl12, fpl0)
        call obs_pad%gen_fplane4rec(SMPD, ctfparms, S1, fpl1, grid)
        call obs_pad%gen_fplane4rec(SMPD, ctfparms, S2, fpl2, grid)
        call fplane_shift(fpl1, S2 - S1, OSMPL_PAD_FAC, fpl12)
        cerr = maxval(abs(fpl12%cmplx_plane - fpl2%cmplx_plane)) / max(maxval(abs(fpl2%cmplx_plane)), TINY)
        call assert_true(cerr < 1.e-5, 'the plane re-shifted by s2 - s1 is the plane generated at s2')
        call assert_true(all(fpl12%ctfsq_plane == fpl2%ctfsq_plane), 'the CTF^2 plane is shift-free, copied bit for bit')
        call assert_true(all(fpl12%frlims == fpl2%frlims) .and. fpl12%nyq == fpl2%nyq, 'the limits and the Nyquist index are the plane''s')
        call fplane_shift(fpl1, [0.,0.], OSMPL_PAD_FAC, fpl0)
        call assert_true(all(fpl0%cmplx_plane == fpl1%cmplx_plane), 'a zero re-shift is the identity')
        ! the insertion of the re-shifted plane equals the insertion of the plane generated at s2
        call ra%new_accumulator(params, project, expand=.true., wthreads=.false.)
        call rb%new_accumulator(params, project, expand=.true., wthreads=.false.)
        call ra%insert_plane_oversamp(c1sym, o, fpl12, w=0.4)
        call rb%insert_plane_oversamp(c1sym, o, fpl2,  w=0.4)
        call ra%compress_exp()
        call rb%compress_exp()
        ca = ra%get_cmat()
        cb = rb%get_cmat()
        da = ra%rho
        db = rb%rho
        cerr = maxval(abs(ca - cb)) / max(maxval(abs(cb)), TINY)
        derr = maxval(abs(da - db)) / max(maxval(abs(db)), TINY)
        call assert_true(cerr < 1.e-5 .and. derr < RELTOL, 'inserting the re-shifted plane equals inserting the plane at s2')
        call ra%kill
        call rb%kill
        call forget_ft_maps()
        call c1sym%kill()
        call o%kill()
        call obs%kill()
        call obs_pad%kill()
    end subroutine test_fplane_shift

    !> the ML regularization's ridge (wiener_ridge): the shrinkage rho / (rho + ridge) a shell of FSC at the floor
    !! (SSNR 0.001, tau2 = 0.001 sig2 with sig2 = 1/rho) gets is about 1/1001 whatever the scale of rho, from a
    !! single particle to the 1e9 of the Euclidean weights; an unsampled shell (tau2 = 0) is shrunk the same;
    !! a shell of SSNR 1 at tau 1 is shrunk by half
    subroutine test_wiener_ridge_scale_free()
        real              :: rho(5), tau2, ridge, shrink
        integer           :: i
        character(len=96) :: msg
        rho = [1., 1.e2, 1.e4, 1.e7, 1.e9]
        do i = 1, size(rho)
            tau2   = 0.001 * (1. / rho(i))
            ridge  = wiener_ridge(tau2, 1., rho(i))
            shrink = rho(i) / (rho(i) + ridge)
            write(msg,'(A,ES8.1)') 'a shell at the SSNR floor is shrunk by 1/1001 at rho ', rho(i)
            call assert_true(abs(shrink - 1./1001.) < 1.e-5, trim(msg))
            ridge  = wiener_ridge(0., 1., rho(i))
            shrink = rho(i) / (rho(i) + ridge)
            write(msg,'(A,ES8.1)') 'an unsampled shell is shrunk by 1/1001 at rho ', rho(i)
            call assert_true(abs(shrink - 1./1001.) < 1.e-5, trim(msg))
        enddo
        ridge = wiener_ridge(1. / 1.e4, 1., 1.e4)  ! SSNR 1: tau2 = sig2 = 1/rho
        call assert_true(abs(1.e4 / (1.e4 + ridge) - 0.5) < 1.e-5, 'a shell of SSNR 1 is shrunk by half at tau 1')
    end subroutine test_wiener_ridge_scale_free

    subroutine test_weighted_insertion_linearity()
        real,             parameter   :: WEIGHTS(3) = [0.37, 0.05, 0.81]
        type(parameters), target      :: params
        type(sp_project)              :: project
        type(reconstructor)           :: rw, rs, rone, rplain
        type(oris)                    :: poses
        type(ori)                     :: o
        type(sym)                     :: c1sym
        type(ctfparams)               :: ctfparms
        type(fplane_type)             :: fplane
        type(fplane_grid)             :: grid
        type(image)                   :: obs, obs_pad
        complex,          allocatable :: cw(:,:,:), cs(:,:,:), cone(:,:,:), cplain(:,:,:)
        real,             allocatable :: img(:,:,:), dw(:,:,:), ds(:,:,:), done(:,:,:), dplain(:,:,:)
        real                          :: r, cerr, derr
        integer                       :: i, j, k, iw
        write(*,'(A)') 'test_weighted_insertion_linearity'
        params%box        = BOX
        params%box_crop   = BOX
        params%box_croppd = OSMPL_PAD_FAC * BOX
        params%smpd_crop  = SMPD
        params%nstates    = 1
        params%numlen     = 1
        params%oritype    = 'cls3D'
        call poses%new(NPLANES, .false.)
        call poses%spiral()
        call obs%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call obs_pad%new([OSMPL_PAD_FAC*BOX,OSMPL_PAD_FAC*BOX,1], SMPD, wthreads=.false.)
        call grid%new(OSMPL_PAD_FAC*BOX)
        call o%new(.false.)
        call c1sym%new('c1')
        call memoize_ft_maps([OSMPL_PAD_FAC*BOX,OSMPL_PAD_FAC*BOX,1], SMPD)
        ctfparms%smpd    = SMPD
        ctfparms%ctfflag = CTFFLAG_NO
        call set_fixed_seed(SEED)
        allocate(img(BOX,BOX,1))
        do iw = 1, size(WEIGHTS)
            call rw%new_accumulator(params, project, expand=.true., wthreads=.false.)
            call rs%new_accumulator(params, project, expand=.true., wthreads=.false.)
            call rone%new_accumulator(params, project, expand=.true., wthreads=.false.)
            call rplain%new_accumulator(params, project, expand=.true., wthreads=.false.)
            do i = 1, NPLANES
                do k = 1, BOX
                    do j = 1, BOX
                        call random_number(r)
                        img(j,k,1) = r - 0.5
                    enddo
                enddo
                call poses%get_ori(i, o)
                call obs%set_rmat(img, .false.)
                call obs%pad(obs_pad, backgr=0., antialiasing=.false.)
                call obs_pad%fft()
                call obs_pad%gen_fplane4rec(SMPD, ctfparms, [0.,0.], fplane, grid)
                call rw%insert_plane_oversamp(c1sym, o, fplane, w=WEIGHTS(iw))
                call rs%insert_plane_oversamp(c1sym, o, fplane)
                call rone%insert_plane_oversamp(c1sym, o, fplane, w=1.0)
                call rplain%insert_plane_oversamp(c1sym, o, fplane)
            enddo
            ! one plane set per weight: scaling the unweighted sums by w must equal weighting each plane
            call rs%apply_weight(WEIGHTS(iw))
            call rw%compress_exp()
            call rs%compress_exp()
            call rone%compress_exp()
            call rplain%compress_exp()
            cw = rw%get_cmat()
            cs = rs%get_cmat()
            dw = rw%rho
            ds = rs%rho
            cerr = maxval(abs(cw - cs)) / max(maxval(abs(cs)), TINY)
            derr = maxval(abs(dw - ds)) / max(maxval(abs(ds)), TINY)
            call assert_true(cerr < RELTOL .and. derr < RELTOL, &
                &'insertion with weight w equals weight one scaled by w (data and density)')
            cone   = rone%get_cmat()
            cplain = rplain%get_cmat()
            done   = rone%rho
            dplain = rplain%rho
            call assert_true(all(cone == cplain) .and. all(done == dplain), &
                &'insertion with weight one equals the unweighted insertion bit for bit')
            call rw%kill
            call rs%kill
            call rone%kill
            call rplain%kill
        enddo
        call forget_ft_maps()
        call c1sym%kill()
        call o%kill()
        call poses%kill()
        call obs%kill()
        call obs_pad%kill()
    end subroutine test_weighted_insertion_linearity

    !> insert_planes_batch against insert_plane_oversamp called once per record, word for word: c1 and d2, both slab
    !! axes, slab counts from one to n (one layer each), teams of one and four, the entry's own geometry and axis, a
    !! batch cut in two, weight one against the unweighted call; the planted control (the batch in reverse) must differ
    subroutine test_batch_insertion_identity()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer,          parameter :: BATCH_BOXES(2) = [16, 32]
        integer,          parameter :: BATCH_NREC     = 9
        integer,          parameter :: BATCH_CUT      = 4   ! an uneven cut of the batch
        integer,          parameter :: BATCH_TEAMS(2) = [1, 4]
        character(len=2), parameter :: BATCH_PGRPS(2) = ['c1', 'd2']
        class(parameters),    allocatable, target :: params
        class(sp_project),    allocatable :: project
        class(reconstructor), allocatable :: rref, rbat
        type(fplane_type),    allocatable :: fpls(:)
        type(ori),            allocatable :: poses(:)
        real,                 allocatable :: ws(:), rmats(:,:,:,:)
        type(ori),            allocatable :: tops(:), sides(:)
        type(sym)          :: se
        character(len=160) :: msg
        real               :: r(3)
        integer            :: ib, bx, ipg, it, iax, ins, nthr_prev, n, n0, nsl, ax, m, i, slab_counts(5)
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(params, project, rref, rbat)
        params%nstates = 1
        params%numlen  = 1
        params%oritype = 'cls3D'
        params%smpd_crop = SMPD
        do ib = 1,size(BATCH_BOXES)
            bx = BATCH_BOXES(ib)
            params%box        = bx
            params%box_crop   = bx
            params%box_croppd = OSMPL_PAD_FAC * bx
            call set_fixed_seed(SEED + bx)
            call make_batch(bx, BATCH_NREC, fpls, poses, ws)
            do ipg = 1,size(BATCH_PGRPS)
                call se%new(BATCH_PGRPS(ipg))
                ! the reference: the per-plane loop once per record, at one thread
                !$ call omp_set_num_threads(1)
                call rref%new_accumulator(params, project, expand=.true., wthreads=.false.)
                do i = 1,BATCH_NREC
                    call rref%insert_plane_oversamp(se, poses(i), fpls(i), w=ws(i))
                enddo
                call batch_rmats(se, poses, rmats)
                call rbat%new_accumulator(params, project, expand=.true., wthreads=.false.)
                n = rbat%ldim_exp(2,2) - rbat%ldim_exp(2,1) + 1
                slab_counts = [1, 2, max(3, n / 6), n / 3, n]
                do it = 1,size(BATCH_TEAMS)
                    !$ call omp_set_num_threads(BATCH_TEAMS(it))
                    do iax = 2,3
                        do ins = 1,size(slab_counts)
                            call rbat%reset_exp
                            call rbat%insert_planes_slabs(rmats, fpls, ws, iax, equal_slabs(slab_counts(ins)))
                            write(msg,'(a,a,4(a,i0))') 'the batch is the per-plane loop word for word: ', BATCH_PGRPS(ipg),&
                                &' box ', bx, ' axis ', iax, ' slabs ', slab_counts(ins), ' team ', BATCH_TEAMS(it)
                            call assert_true(differing_words(rbat, rref) == 0_int64, trim(msg))
                        enddo
                        ! strongly unequal slabs: one layer at either end, and one-layer slabs in the dense middle
                        n0 = rbat%ldim_exp(iax,1)
                        call rbat%reset_exp
                        call rbat%insert_planes_slabs(rmats, fpls, ws, iax, [n0, n0+1, n0+2, n0+n/2, n0+n-1, n0+n])
                        call assert_true(differing_words(rbat, rref) == 0_int64, 'unequal slabs, thin at the ends: word for word')
                        call rbat%reset_exp
                        call rbat%insert_planes_slabs(rmats, fpls, ws, iax, [n0, n0+n/2-1, n0+n/2, n0+n/2+1, n0+n])
                        call assert_true(differing_words(rbat, rref) == 0_int64, 'unequal slabs, thin in the middle: word for word')
                        call rbat%reset_exp
                        call rbat%insert_planes_slabs(rmats(:,:,:,BATCH_NREC:1:-1), fpls(BATCH_NREC:1:-1), ws(BATCH_NREC:1:-1),&
                            &iax, [n0, n0+n/2-1, n0+n/2, n0+n/2+1, n0+n])
                        call assert_true(differing_words(rbat, rref) > 0_int64, 'unequal slabs, the batch in reverse differs')
                    enddo
                    ! the entry's own geometry: one slab at a team of one, min(n/3, slabs per thread x team) at four
                    call rbat%reset_exp
                    call rbat%insert_planes_batch(se, poses, fpls, ws, nslabs=nsl, axis=ax)
                    write(msg,'(a,a,3(a,i0))') 'the entry is the per-plane loop word for word: ', BATCH_PGRPS(ipg),&
                        &' box ', bx, ' team ', BATCH_TEAMS(it), ' slabs ', nsl
                    call assert_true(differing_words(rbat, rref) == 0_int64, trim(msg))
                    if( BATCH_TEAMS(it) < REC_SLAB_MIN_THR )then
                        call assert_int(0, nsl, 'a team below the slab threshold takes the per-plane loop')
                    else
                        call assert_int(min(n / 3, REC_SLABS_PER_THR * BATCH_TEAMS(it)), nsl,&
                            &'a team of four formed and takes min(n/3, slabs per thread x team) slabs')
                        call assert_true(ax == 2 .or. ax == 3, 'the slab axis is the second or the third index')
                    endif
                    ! a batch cut in two
                    m = BATCH_CUT
                    call rbat%reset_exp
                    call rbat%insert_planes_batch(se, poses(:m), fpls(:m), ws(:m))
                    call rbat%insert_planes_batch(se, poses(m+1:), fpls(m+1:), ws(m+1:))
                    call assert_true(differing_words(rbat, rref) == 0_int64, 'the batch cut in two is the whole batch')
                enddo
                ! weight one is the unweighted per-plane call, and the planted control: the batch in reverse differs
                !$ call omp_set_num_threads(1)
                call rref%reset_exp
                do i = 1,BATCH_NREC
                    call rref%insert_plane_oversamp(se, poses(i), fpls(i))
                enddo
                !$ call omp_set_num_threads(4)
                call rbat%reset_exp
                call rbat%insert_planes_batch(se, poses, fpls, spread(1.0, 1, BATCH_NREC))
                call assert_true(differing_words(rbat, rref) == 0_int64, 'weight one in the batch is the unweighted call')
                call rbat%reset_exp
                call rbat%insert_planes_batch(se, poses(BATCH_NREC:1:-1), fpls(BATCH_NREC:1:-1), spread(1.0, 1, BATCH_NREC))
                call assert_true(differing_words(rbat, rref) > 0_int64, 'the batch in reverse differs: the check can fail')
                !$ call omp_set_num_threads(nthr_prev)
                call rref%kill
                call rbat%kill
                call se%kill
            enddo
            if( bx == BATCH_BOXES(1) )then
                ! the axis rule: near-top views (normals along the third index) take the second axis, normals near
                ! the second index the third; the bytes stay the per-plane loop's
                allocate(tops(BATCH_NREC), sides(BATCH_NREC))
                do i = 1,BATCH_NREC
                    call random_number(r)
                    call tops(i)%new(.true.)
                    call tops(i)%set_euler([360. * r(1), 5. * r(2), 360. * r(3)])
                    call sides(i)%new(.true.)
                    call sides(i)%set_euler([85. + 10. * r(1), 85. + 10. * r(2), 360. * r(3)])
                enddo
                call se%new('c1')
                call rref%new_accumulator(params, project, expand=.true., wthreads=.false.)
                call rbat%new_accumulator(params, project, expand=.true., wthreads=.false.)
                !$ call omp_set_num_threads(4)
                do i = 1,BATCH_NREC
                    call rref%insert_plane_oversamp(se, tops(i), fpls(i), w=ws(i))
                enddo
                call rbat%insert_planes_batch(se, tops, fpls, ws, nslabs=nsl, axis=ax)
                call assert_int(2, ax, 'near-top views are cut along the second index')
                call assert_true(differing_words(rbat, rref) == 0_int64, 'near-top views: the per-plane loop word for word')
                call rref%reset_exp
                call rbat%reset_exp
                do i = 1,BATCH_NREC
                    call rref%insert_plane_oversamp(se, sides(i), fpls(i), w=ws(i))
                enddo
                call rbat%insert_planes_batch(se, sides, fpls, ws, nslabs=nsl, axis=ax)
                call assert_int(3, ax, 'normals near the second index are cut along the third')
                call assert_true(differing_words(rbat, rref) == 0_int64, 'normals near the second index: word for word')
                ! normals near the second and the third index in turn load one slab of either axis (f T near 2.5):
                ! the batch takes the per-plane loop, its bytes unchanged
                do i = 1,BATCH_NREC
                    call random_number(r)
                    if( mod(i, 2) == 0 )then
                        call sides(i)%set_euler([85. + 10. * r(1), 85. + 10. * r(2), 360. * r(3)])
                    else
                        call sides(i)%set_euler([360. * r(1), 5. * r(2), 360. * r(3)])
                    endif
                enddo
                call rref%reset_exp
                call rbat%reset_exp
                do i = 1,BATCH_NREC
                    call rref%insert_plane_oversamp(se, sides(i), fpls(i), w=ws(i))
                enddo
                call rbat%insert_planes_batch(se, sides, fpls, ws, nslabs=nsl, axis=ax)
                call assert_int(0, nsl, 'a batch whose heaviest slab would idle the team takes the per-plane loop')
                call assert_true(differing_words(rbat, rref) == 0_int64, 'that batch: the per-plane loop word for word')
                !$ call omp_set_num_threads(nthr_prev)
                call rref%kill
                call rbat%kill
                call se%kill
                do i = 1,BATCH_NREC
                    call tops(i)%kill
                    call sides(i)%kill
                enddo
                deallocate(tops, sides)
            endif
            do i = 1,BATCH_NREC
                call poses(i)%kill
            enddo
            deallocate(fpls, poses, ws)
        enddo
        deallocate(params, project, rref, rbat)

      contains

        ! the first layers of ns slabs of equal thickness and one past the last
        function equal_slabs( ns ) result( lo )
            integer, intent(in) :: ns
            integer :: lo(ns+1), j
            do j = 1,ns+1
                lo(j) = rbat%ldim_exp(iax,1) + ((j - 1) * n) / ns
            enddo
        end function equal_slabs

        integer(int64) function differing_words( ra, rb ) result( nd )
            class(reconstructor), intent(in) :: ra, rb
            nd = count(transfer(ra%cmat_exp, [0_int32]) /= transfer(rb%cmat_exp, [0_int32]), kind=int64) +&
                &count(transfer(ra%rho_exp, [0_int32]) /= transfer(rb%rho_exp, [0_int32]), kind=int64)
        end function differing_words

    end subroutine test_batch_insertion_identity

    !> plane_batch against today's interleaved order (a particle's plane, then each extra pose's plane re-shifted by
    !! fplane_shift, one insert_plane_oversamp each), word for word, with a pool of two planes cut several times, c1 and
    !! d2, teams of one and four; the caller's planes come back unchanged
    subroutine test_plane_batch_pool()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer,          parameter :: PB_BOX = 32, PB_NREC = 9, PB_POOL = 2
        integer,          parameter :: PB_TEAMS(2) = [1, 4]
        character(len=2), parameter :: PB_PGRPS(2) = ['c1', 'd2']
        class(parameters),    allocatable, target :: params
        class(sp_project),    allocatable :: project
        class(reconstructor), allocatable :: rref, rbat
        type(fplane_type),    allocatable :: fpls(:), fsave(:)
        type(ori),            allocatable :: poses(:)
        real,                 allocatable :: ws(:)
        type(fplane_type) :: fpl_shifted
        type(ori)         :: o_extra
        type(plane_batch) :: batch
        type(sym)         :: se
        real              :: dsh(2,2,PB_NREC), eul(3,2,PB_NREC), wx(2,PB_NREC), r(3)
        integer           :: nx(PB_NREC), i, k, ipg, it, nthr_prev, ncut
        logical           :: l_back
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(params, project, rref, rbat)
        params%nstates    = 1
        params%numlen     = 1
        params%oritype    = 'cls3D'
        params%smpd_crop  = SMPD
        params%box        = PB_BOX
        params%box_crop   = PB_BOX
        params%box_croppd = OSMPL_PAD_FAC * PB_BOX
        call set_fixed_seed(SEED + 77)
        call make_batch(PB_BOX, PB_NREC, fpls, poses, ws)
        ! none, one or two extra poses per particle: shifts up to 3 pixels, random directions and weights
        do i = 1,PB_NREC
            fpls(i)%shconst = [2. * PI / real(OSMPL_PAD_FAC * PB_BOX), 2. * PI / real(OSMPL_PAD_FAC * PB_BOX), 0.]
            nx(i) = mod(i, 3)
            do k = 1,2
                call random_number(r)
                dsh(:,k,i) = 6. * r(1:2) - 3.
                call random_number(r)
                eul(:,k,i) = [360. * r(1), 180. * r(2), 360. * r(3)]
                call random_number(r)
                wx(k,i)    = 0.2 + r(1)
            enddo
        enddo
        fsave = fpls
        do ipg = 1,size(PB_PGRPS)
            call se%new(PB_PGRPS(ipg))
            !$ call omp_set_num_threads(1)
            call rref%new_accumulator(params, project, expand=.true., wthreads=.false.)
            do i = 1,PB_NREC
                call rref%insert_plane_oversamp(se, poses(i), fpls(i), w=ws(i))
                do k = 1,nx(i)
                    call fplane_shift(fpls(i), dsh(:,k,i), OSMPL_PAD_FAC, fpl_shifted)
                    o_extra = poses(i)
                    call o_extra%set_euler(eul(:,k,i))
                    call rref%insert_plane_oversamp(se, o_extra, fpl_shifted, w=wx(k,i))
                enddo
            enddo
            do it = 1,size(PB_TEAMS)
                !$ call omp_set_num_threads(PB_TEAMS(it))
                call rbat%new_accumulator(params, project, expand=.true., wthreads=.false.)
                call batch%new(PB_NREC, fpls(1), maxextra=PB_POOL)
                ncut = 0
                do i = 1,PB_NREC
                    if( .not. batch%room(nx(i)) )then
                        call batch%insert(rbat, se, fpls)
                        ncut = ncut + 1
                    endif
                    call batch%add(fpls, i, poses(i), ws(i))
                    do k = 1,nx(i)
                        call batch%add_extra(dsh(:,k,i), eul(:,k,i), wx(k,i))
                    enddo
                enddo
                call batch%insert(rbat, se, fpls)
                call batch%kill
                call assert_true(ncut >= 3, 'the pool of two planes was cut several times')
                call assert_true(count(transfer(rbat%cmat_exp, [0_int32]) /= transfer(rref%cmat_exp, [0_int32])) == 0 .and.&
                    &count(transfer(rbat%rho_exp, [0_int32]) /= transfer(rref%rho_exp, [0_int32])) == 0,&
                    &'the batch with its pool is the interleaved per-plane insertion word for word')
                l_back = .true.
                do i = 1,PB_NREC
                    l_back = l_back .and. allocated(fpls(i)%cmplx_plane) .and. allocated(fpls(i)%ctfsq_plane)
                enddo
                if( l_back )then
                    do i = 1,PB_NREC
                        l_back = l_back .and. all(fpls(i)%cmplx_plane == fsave(i)%cmplx_plane) .and.&
                            &all(fpls(i)%ctfsq_plane == fsave(i)%ctfsq_plane)
                    enddo
                endif
                call assert_true(l_back, 'the caller''s planes come back unchanged')
                call rbat%kill
            enddo
            !$ call omp_set_num_threads(nthr_prev)
            call rref%kill
            call se%kill
        enddo
        do i = 1,PB_NREC
            call poses(i)%kill
        enddo
        call o_extra%kill
        deallocate(fpls, fsave, poses, ws, params, project, rref, rbat)
    end subroutine test_plane_batch_pool

    !> nrec random planes laid out as gen_fplane4rec leaves them, a tenth of their samples empty, random poses with a
    !! top view (record 2) and a side view (record 3), weights in [0.5, 1.5) with the first one
    subroutine make_batch( bx, nrec, fpls, poses, ws )
        use simple_ftiter, only: ftiter
        use simple_math,   only: ceil_div, floor_div
        integer,                        intent(in)    :: bx, nrec
        type(fplane_type), allocatable, intent(inout) :: fpls(:)
        type(ori),         allocatable, intent(inout) :: poses(:)
        real,              allocatable, intent(inout) :: ws(:)
        real, allocatable :: re(:,:), im(:,:), z(:,:)
        type(ftiter)      :: fit
        real              :: r(3), e(3)
        integer           :: frlims(3,2), hlo, hhi, klo, i
        call fit%new([OSMPL_PAD_FAC*bx, OSMPL_PAD_FAC*bx, 1], SMPD)
        frlims = fit%loop_lims(3)
        hlo    = ceil_div (frlims(1,1), OSMPL_PAD_FAC)
        hhi    = floor_div(frlims(1,2), OSMPL_PAD_FAC)
        klo    = ceil_div (frlims(2,1), OSMPL_PAD_FAC)
        if( allocated(fpls)  ) deallocate(fpls)
        if( allocated(poses) ) deallocate(poses)
        if( allocated(ws)    ) deallocate(ws)
        allocate(fpls(nrec), poses(nrec), ws(nrec), re(hlo:hhi,klo:0), im(hlo:hhi,klo:0), z(hlo:hhi,klo:0))
        do i = 1,nrec
            fpls(i)%frlims = frlims
            fpls(i)%nyq    = fit%get_lfny(1)
            allocate(fpls(i)%cmplx_plane(hlo:hhi,klo:0), fpls(i)%ctfsq_plane(hlo:hhi,klo:0))
            call random_number(re)
            call random_number(im)
            call random_number(z)
            fpls(i)%cmplx_plane = cmplx(re - 0.5, im - 0.5)
            fpls(i)%ctfsq_plane = re + 0.01
            where( z < 0.1 )
                fpls(i)%cmplx_plane = cmplx(0., 0.)
                fpls(i)%ctfsq_plane = 0.
            end where
            call random_number(r)
            select case(i)
                case(2)
                    e = [360. * r(1), 0., 360. * r(3)]
                case(3)
                    e = [360. * r(1), 90., 360. * r(3)]
                case DEFAULT
                    e = [360. * r(1), rad2deg(acos(2. * r(2) - 1.)), 360. * r(3)]
            end select
            call poses(i)%new(.true.)
            call poses(i)%set_euler(e)
        enddo
        call random_number(ws)
        ws    = ws + 0.5
        ws(1) = 1.0
        deallocate(re, im, z)
    end subroutine make_batch

    !> the records' rotations per symmetry copy, as insert_planes_batch makes them
    subroutine batch_rmats( se, poses, rmats )
        class(sym),        intent(inout) :: se
        type(ori),         intent(inout) :: poses(:)
        real, allocatable, intent(inout) :: rmats(:,:,:,:)
        type(ori) :: o_sym
        integer   :: i, isym
        if( allocated(rmats) ) deallocate(rmats)
        allocate(rmats(3,3,se%get_nsym(),size(poses)))
        do i = 1,size(poses)
            rmats(:,:,1,i) = poses(i)%get_mat()
            do isym = 2,se%get_nsym()
                call se%apply(poses(i), isym, o_sym)
                rmats(:,:,isym,i) = o_sym%get_mat()
            enddo
        enddo
        call o_sym%kill
    end subroutine batch_rmats

end submodule simple_reconstructor_tester
