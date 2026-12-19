!@descr: unit tests of simple_hhcnn: the Hermitian contract of every layer, the rotation test of the template readout, the mirror invariance against the calculator's mirrored references, the gradient check with and without the reflected scores and with the log-sum-exp readout and its rotation targets, the log-sum-exp readout against a brute-force marginal and under rotation, conjugation and the mirror, the switch itself, the tiled blocks against the whole im2col matrix, the templates of a team against one thread, the toy problem, the weights' round trip; the kernel benchmark of pose_student_bench
submodule (simple_hhcnn) simple_hhcnn_tester
use simple_test_utils
use simple_cmdline,      only: cmdline
use simple_parameters,   only: parameters
use simple_image,        only: image
use simple_projector,    only: projector
use simple_oris,         only: oris
use simple_ori,          only: ori
use simple_sym,          only: sym
use simple_polar_feats,  only: polar_feats, polar_feat
use simple_polarft_calc, only: polarft_calc
use simple_string_utils, only: int2str
use simple_rnd,          only: ran3, gasdev, seed_rnd_fixed
use simple_timer,        only: tic, toc, timer_int_kind
implicit none

! the tiny network of the contract and gradient checks
integer, parameter :: T_PFTSZ = 12, T_NK = 8, T_NCLS = 5, T_WIDTH = 2

! the kernel benchmark (run_hhcnn_bench)
integer, parameter :: BENCH_BATCH = 256  ! the training step's mini-batch, the production size
integer, parameter :: BENCH_NONE  = 32   ! samples of each single-thread pass measurement
integer, parameter :: BENCH_NPRED = 2048 ! samples of the team's prediction throughput

contains

    module subroutine run_all_hhcnn_tests()
        write(*,'(A)') '**** running all hhcnn tests ****'
        call test_hermitian_contract()
        call test_mirror_invariance()
        call test_ctf_normalisation()
        call test_radial_geometry()
        call test_gradient_check(.true.,  .false., .false.)
        call test_gradient_check(.false., .false., .false.)
        call test_gradient_check(.true.,  .true.,  .false.)
        call test_gradient_check(.false., .true.,  .false.)
        call test_gradient_check(.true.,  .true.,  .true.)
        call test_gradient_check(.false., .true.,  .true.)
        call test_lse_readout(.true.)
        call test_lse_readout(.false.)
        call test_no_reflection()
        call test_tiled_blocks()
        call test_init_templates_team()
        call test_weights_roundtrip()
    end subroutine run_all_hhcnn_tests

    module subroutine run_all_hhcnn_lib_tests()
        write(*,'(A)') '**** running all hhcnn library tests ****'
        call test_toy_problem()
    end subroutine run_all_hhcnn_lib_tests

    ! Two tilted planes share their first basis vector. Sample an analytic Hermitian
    ! transform in each plane; changing any other ray cannot move that line's features.
    subroutine test_radial_geometry()
        use simple_defs, only: OSMPL_PAD_FAC
        integer, parameter :: nang=12, nk=16, nc=4, nr=2
        integer, parameter :: shared = nang/2+1
        real(sp) :: rotations(3,3,2,nc), op(3,3), x(nang,nk,3,nc), g(nk), ang, az, tilt, v(3), basis(3,3)
        real(sp) :: lines(CNN_NREAD,nang,nr,2), reference(CNN_NREAD,nr,2), residual(CNN_NREAD,nang,nr,2)
        real(sp), allocatable :: field(:,:,:), adjoint(:,:,:)
        real(dp) :: lhs,rhs
        integer  :: j,c,k,p,i
        class(hhcnn), allocatable :: net
        allocate(net)
        g = 1.
        op = 0.
        op(1,1) = -1.
        op(2,2) = -1.
        op(3,3) = 1.
        az = 0.33
        do c = 1,nc
            tilt = 0.29*c
            basis(1,:) = [cos(az),sin(az),0.]
            basis(2,:) = [-sin(az)*cos(tilt),cos(az)*cos(tilt),sin(tilt)]
            basis(3,:) = [sin(az)*sin(tilt),-cos(az)*sin(tilt),cos(tilt)]
            rotations(:,:,1,c) = basis
            rotations(:,:,2,c) = matmul(basis,op)
            do p=1,nang
                ang = real(DTWOPI*(p-1)/(2*nang))
                do k=1,nk
                    v = k*(sin(ang)*basis(1,:)-cos(ang)*basis(2,:))
                    x(p,k,1,c) = cos(dot_product(v,[0.3,0.6,0.2]))
                    x(p,k,2,c) = sin(dot_product(v,[0.1,0.5,0.2]))
                enddo
            enddo
        enddo
        x(:,:,3,:) = 1.
        call net%new(nang,nk,nc,3,97_int64,.true.,.false.,'volume')
        call net%prepare_work(1)
        do c=1,nc
            call net%forward_sample(net%work(1),x(:,:,:,c),g,0.)
            if( c == 1 ) reference = net%work(1)%line_map(:,shared,:,:)
            call assert_true(maxval(abs(reference-net%work(1)%line_map(:,shared,:,:))) < 2.e-5, &
                &'oblique clean sections have the same encoded common line')
        enddo
        call assert_real(sum(x(shared,1:8,1,nc))/8.,reference(1,1,1),2.e-6,'the first feature passes through the scaled line')
        x(shared,:,3,nc) = 0.
        call net%forward_sample(net%work(1),x(:,:,:,nc),g,0.)
        call assert_true(maxval(abs(reference(2:,:,:)-net%work(1)%line_map(2:,shared,:,:))) > 1.e-4, &
            &'the learned channels respond to the CTF on the shared line')
        ! Alternating CTF signs cancel the observed line in each band. Multiplication by the CTF
        ! recovers the clean complex amplitude (4,-8) scaled by the band's mean squared CTF.
        do k = 1,nk
            x(shared,k,3,nc) = merge(0.5,1.,k <= 8) * merge(-1.,1.,mod(k,2) == 0)
        enddo
        x(shared,:,1,nc) =  4. * x(shared,:,3,nc)
        x(shared,:,2,nc) = -8. * x(shared,:,3,nc)
        call net%forward_sample(net%work(1),x(:,:,:,nc),g,0.)
        call assert_true(all(net%work(1)%line_map(1,shared,:,1) == [1.,4.]), 'real pass-through weights each ring before pooling')
        call assert_true(all(net%work(1)%line_map(1,shared,:,2) == [-2.,-8.]), 'imaginary pass-through uses the same signed CTF')
        call net%setup_sections(1,rotations)
        allocate(field,mold=net%voxels)
        allocate(adjoint,mold=field)
        adjoint = 0.
        ! A constant real volume fixes both axis normalization and the padded projector scale.
        field(:,:,1) = 1.
        field(:,:,2) = 0.
        call net%sections%project(1,field,lines)
        call assert_true(maxval(abs(lines(:,:,:,1)-real(OSMPL_PAD_FAC**3))) < 2.e-5, 'polar sections have the padded projector scale')
        lhs = 0.d0
        do i=1,size(field,2)
            do j=1,CNN_NREAD
                field(j,i,1) = cos(0.003*i*j)
                field(j,i,2) = sin(0.007*i*j)
            enddo
        enddo
        do c=1,nc
            call net%sections%project(c,field,lines)
            do k=1,nr
                do p=1,nang
                    do j=1,CNN_NREAD
                        residual(j,p,k,:) = [sin(0.11*j*p+k*c),cos(0.09*p*k-j*c)]
                    enddo
                enddo
            enddo
            lhs = lhs + sum(real(residual,dp)*real(lines,dp))
            call net%sections%backproject(c,residual,adjoint)
        enddo
        rhs = sum(real(adjoint,dp)*real(field,dp))
        call assert_true(abs(lhs-rhs) <= 2.e-5_dp*max(1._dp,abs(lhs)), 'symmetrized polar scatter is the real adjoint of gather')
        ! Apply an arbitrary linear loss directly to the cached harmonic templates. Its voxel
        ! derivative must give the same directional derivative through the complete readout.
        net%voxels = field
        call net%project_templates
        allocate(net%gtmpl(net%ntmpl))
        do i = 1,net%ntmpl
            net%gtmpl(i) = sin(0.031*i)
        enddo
        call net%volume_gradient(adjoint)
        lhs = sum(real(net%rd%tmpl,dp)*real(net%gtmpl,dp))
        rhs = sum(real(adjoint,dp)*real(field,dp))
        call assert_true(abs(lhs-rhs) <= 3.e-5_dp*max(1._dp,abs(lhs)), 'volume gradient includes the harmonic and radial readout')
        call net%kill
        call test_volume_training_team(x, rotations)
    end subroutine test_radial_geometry

    subroutine test_volume_training_team( x, rotations )
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        real(sp), intent(in) :: x(:,:,:,:), rotations(:,:,:,:)
        class(hhcnn), allocatable :: models(:)
        real(sp) :: g(size(x,2),size(x,4)), side(size(x,4)), targets(size(x,4),size(x,4)), loss, frac
        integer  :: c, step, run, previous
        write(*,'(A)') 'test_volume_training_team'
        allocate(hhcnn :: models(2))
        previous = 1
        !$ previous = omp_get_max_threads()
        g = 1.
        side = 0.
        targets = 0.
        do c=1,size(x,4)
            targets(c,c) = 1.
        enddo
        do run=1,2
            !$ call omp_set_num_threads(2*run-1)
            call models(run)%new(size(x,1),size(x,2),size(x,4),3,97_int64,.true.,.false.,'volume')
            call models(run)%setup_sections(1,rotations)
            call models(run)%init_templates(x,g(:,1))
        enddo
        call assert_true(models(1)%weights_identical(models(2)), 'volume initialization and projected templates match on one and three threads')
        do step=1,2
            do run=1,2
                !$ call omp_set_num_threads(2*run-1)
                call models(run)%train_batch(size(x,4),x,g,side,targets,1.e-3,0.,loss,frac)
            enddo
            call assert_true(models(1)%weights_identical(models(2)), 'volume optimizer and projected templates match bitwise after each step')
        enddo
        !$ call omp_set_num_threads(previous)
        do run=1,2
            call models(run)%kill
        enddo
    end subroutine test_volume_training_team

    ! a random packed input and a positive weight profile from the tester's own generator
    subroutine random_input( x, g, side )
        real(sp), intent(out) :: x(T_PFTSZ, T_NK, 2), g(T_NK), side
        integer :: p, k, part
        do part = 1,2
            do k = 1,T_NK
                do p = 1,T_PFTSZ
                    x(p,k,part) = gasdev()
                enddo
            enddo
        enddo
        do k = 1,T_NK
            g(k) = 0.5 + ran3()
        enddo
        side = 0.3
    end subroutine random_input

    ! the templates of a tiny network from random class tensors (the geometric initialisation on random "reprojections")
    subroutine random_templates( net )
        type(hhcnn), intent(inout) :: net
        real(sp) :: xr(T_PFTSZ, T_NK, 2, T_NCLS), g(T_NK), side
        integer  :: ic
        do ic = 1,T_NCLS
            call random_input(xr(:,:,:,ic), g, side)
        enddo
        g = 1.
        call net%prepare_work(1)
        call net%init_templates(xr, g)
    end subroutine random_templates

    ! the half ring rotated by one grid step with the conjugate wrap: entry p from entry p-1, entry 1 from the
    ! conjugate of the last
    subroutine rotate_one( n1, nang, nring, a, arot )
        integer,  intent(in)  :: n1, nang, nring
        real(sp), intent(in)  :: a(n1, nang, nring, 2)
        real(sp), intent(out) :: arot(n1, nang, nring, 2)
        integer :: p
        do p = 2,nang
            arot(:,p,:,:) = a(:,p-1,:,:)
        enddo
        arot(:,1,:,1) =  a(:,nang,:,1)
        arot(:,1,:,2) = -a(:,nang,:,2)
    end subroutine rotate_one

    logical function bits_equal4( a, b )
        real(sp), intent(in) :: a(:,:,:,:), b(:,:,:,:)
        bits_equal4 = all(transfer(a, [0_int32], size(a)) == transfer(b, [0_int32], size(b)))
    end function bits_equal4

    logical function bits_equal2( a, b )
        real(sp), intent(in) :: a(:,:), b(:,:)
        bits_equal2 = all(transfer(a, [0_int32], size(a)) == transfer(b, [0_int32], size(b)))
    end function bits_equal2

    logical function bits_equal1( a, b )
        real(sp), intent(in) :: a(:), b(:)
        bits_equal1 = all(transfer(a, [0_int32], size(a)) == transfer(b, [0_int32], size(b)))
    end function bits_equal1

    ! the reference convolution of a column matrix with plain loops in a fixed order
    subroutine conv_ref( cout, nrow, ncol, w, col, out )
        integer,  intent(in)  :: cout, nrow, ncol
        real(sp), intent(in)  :: w(cout, nrow), col(nrow, ncol)
        real(sp), intent(out) :: out(cout, ncol)
        integer  :: c, q, r
        real(sp) :: s
        do q = 1,ncol
            do c = 1,cout
                s = 0.
                do r = 1,nrow
                    s = s + w(c,r) * col(r,q)
                enddo
                out(c,q) = s
            enddo
        enddo
    end subroutine conv_ref

    ! every layer commutes with conjugation (and the readout's maxima with it, the maximising rotation moving by
    ! half a turn); a rotation by one grid step rotates every feature map by one step (with the wrap) bit for bit,
    ! leaves every class's maximised score unchanged and moves its maximising rotation by one step;
    ! the half ring with the conjugate wrap equals the explicit full ring bit for bit
    subroutine test_hermitian_contract()
        real(sp), allocatable :: pre0(:,:,:,:,:), gated0(:,:,:,:,:), pooled0(:,:,:,:,:), rot(:,:,:,:)
        real(sp), allocatable :: col_h(:,:), col_f(:,:), out_h(:,:), out_f(:,:), raw0(:,:,:,:)
        type(hhcnn) :: net
        real(sp)    :: x(T_PFTSZ, T_NK, 2), xc(T_PFTSZ, T_NK, 2), xr(T_PFTSZ, T_NK, 2), g(T_NK), side
        real(sp)    :: xf(1, 2*T_PFTSZ, T_NK, 2)
        real(sp)    :: prob0(T_NCLS), smax0(T_NCLS), smax1(T_NCLS)
        integer     :: rbest0(T_NCLS), rbest1(T_NCLS), ic
        integer     :: b, cout, nkin, nkout, p, k, part, qh, qf, nposf
        logical     :: ok_re, ok_im, ok_rot, ok_col, ok_out, ok_shift
        real(sp)    :: maxdiff
        write(*,'(A)') 'test_hermitian_contract'
        call net%new(T_PFTSZ, T_NK, T_NCLS, T_WIDTH, 20261106_int64, .true., .false.)
        call random_templates(net)
        call random_input(x, g, side)
        ! the reference pass and its layers
        call net%forward_sample(net%work(1), x, g, side)
        prob0 = net%work(1)%prob
        call net%get_scores(1, smax0, rbest0)
        cout = net%conv(CNN_NBLK)%cout
        allocate(pre0(cout, T_PFTSZ, T_NK, 2, CNN_NBLK), gated0(cout, T_PFTSZ, T_NK, 2, CNN_NBLK), &
            &pooled0(cout, T_PFTSZ, T_NK, 2, CNN_NBLK), source=0.)
        do b = 1,CNN_NBLK
            cout  = net%conv(b)%cout
            nkin  = net%conv(b)%nkin
            nkout = net%conv(b)%nkout
            pre0(1:cout, :, 1:nkin, :, b)     = net%work(1)%blk(b)%pre
            gated0(1:cout, :, 1:nkin, :, b)   = net%work(1)%blk(b)%gated
            pooled0(1:cout, :, 1:nkout, :, b) = net%work(1)%blk(b)%pooled
        enddo
        raw0 = net%work(1)%blk(1)%raw
        ! conjugation: the conjugated input gives every layer's output conjugated, and the same probabilities
        xc(:,:,1) =  x(:,:,1)
        xc(:,:,2) = -x(:,:,2)
        call net%forward_sample(net%work(1), xc, g, side)
        ok_re = .true.
        ok_im = .true.
        do b = 1,CNN_NBLK
            cout  = net%conv(b)%cout
            nkin  = net%conv(b)%nkin
            nkout = net%conv(b)%nkout
            ok_re = ok_re .and. bits_equal2(reshape(net%work(1)%blk(b)%pre(:,:,:,1), [cout, T_PFTSZ*nkin]), &
                &reshape(pre0(1:cout, :, 1:nkin, 1, b), [cout, T_PFTSZ*nkin]))
            ok_im = ok_im .and. bits_equal2(reshape(net%work(1)%blk(b)%pre(:,:,:,2), [cout, T_PFTSZ*nkin]), &
                &reshape(-pre0(1:cout, :, 1:nkin, 2, b), [cout, T_PFTSZ*nkin]))
            ok_re = ok_re .and. bits_equal2(reshape(net%work(1)%blk(b)%gated(:,:,:,1), [cout, T_PFTSZ*nkin]), &
                &reshape(gated0(1:cout, :, 1:nkin, 1, b), [cout, T_PFTSZ*nkin]))
            ok_im = ok_im .and. bits_equal2(reshape(net%work(1)%blk(b)%gated(:,:,:,2), [cout, T_PFTSZ*nkin]), &
                &reshape(-gated0(1:cout, :, 1:nkin, 2, b), [cout, T_PFTSZ*nkin]))
            ok_re = ok_re .and. bits_equal2(reshape(net%work(1)%blk(b)%pooled(:,:,:,1), [cout, T_PFTSZ*nkout]), &
                &reshape(pooled0(1:cout, :, 1:nkout, 1, b), [cout, T_PFTSZ*nkout]))
            ok_im = ok_im .and. bits_equal2(reshape(net%work(1)%blk(b)%pooled(:,:,:,2), [cout, T_PFTSZ*nkout]), &
                &reshape(-pooled0(1:cout, :, 1:nkout, 2, b), [cout, T_PFTSZ*nkout]))
        enddo
        call assert_true(ok_re, 'conjugating the input leaves every layer''s real part unchanged, bit for bit')
        call assert_true(ok_im, 'conjugating the input negates every layer''s imaginary part, bit for bit')
        call net%get_scores(1, smax1, rbest1)
        maxdiff = maxval(abs(smax1 - smax0))
        call assert_true(maxdiff <= 1.e-5 * max(1., maxval(abs(smax0))), 'conjugating the input leaves every class''s maximised score unchanged')
        ok_shift = .true.
        do ic = 1,T_NCLS
            ok_shift = ok_shift .and. modulo(rbest1(ic) - rbest0(ic), 2*T_PFTSZ) == T_PFTSZ
        enddo
        call assert_true(ok_shift, 'and moves every maximising rotation by half a turn')
        maxdiff = maxval(abs(net%work(1)%prob - prob0))
        call assert_true(maxdiff <= 1.e-5, 'conjugating the input leaves the probabilities unchanged')
        ! rotation by one grid step: every feature map rotates by one step with the wrap, bit for bit
        call rotate_one(1, T_PFTSZ, T_NK, x, xr)
        call net%forward_sample(net%work(1), xr, g, side)
        ok_rot = .true.
        do b = 1,CNN_NBLK
            cout  = net%conv(b)%cout
            nkin  = net%conv(b)%nkin
            nkout = net%conv(b)%nkout
            allocate(rot(cout, T_PFTSZ, nkin, 2))
            call rotate_one(cout, T_PFTSZ, nkin, pre0(1:cout, :, 1:nkin, :, b), rot)
            ok_rot = ok_rot .and. bits_equal4(net%work(1)%blk(b)%pre, rot)
            call rotate_one(cout, T_PFTSZ, nkin, gated0(1:cout, :, 1:nkin, :, b), rot)
            ok_rot = ok_rot .and. bits_equal4(net%work(1)%blk(b)%gated, rot)
            deallocate(rot)
            allocate(rot(cout, T_PFTSZ, nkout, 2))
            call rotate_one(cout, T_PFTSZ, nkout, pooled0(1:cout, :, 1:nkout, :, b), rot)
            ok_rot = ok_rot .and. bits_equal4(net%work(1)%blk(b)%pooled, rot)
            deallocate(rot)
        enddo
        call assert_true(ok_rot, 'rotating the input by one grid step rotates every feature map by one step with the wrap, bit for bit')
        call net%get_scores(1, smax1, rbest1)
        maxdiff = maxval(abs(smax1 - smax0))
        call assert_true(maxdiff <= 1.e-5 * max(1., maxval(abs(smax0))), 'every class''s maximised score is unchanged by the rotation')
        ok_shift = .true.
        do ic = 1,T_NCLS
            ! a class scored by the reflected map turns the other way
            if( net%work(1)%refl(ic) )then
                ok_shift = ok_shift .and. modulo(rbest1(ic) - rbest0(ic), 2*T_PFTSZ) == 2*T_PFTSZ - 1
            else
                ok_shift = ok_shift .and. modulo(rbest1(ic) - rbest0(ic), 2*T_PFTSZ) == 1
            endif
        enddo
        call assert_true(ok_shift, 'and every maximising rotation moves by one step, backwards where the reflection scored')
        maxdiff = maxval(abs(net%work(1)%prob - prob0))
        call assert_true(maxdiff <= 1.e-5, 'the probabilities are unchanged by the rotation')
        ! the half ring with the conjugate wrap against the explicit full ring, bit for bit: the column matrices
        ! and the reference convolution of the first block
        nposf = 2 * T_PFTSZ * T_NK
        allocate(col_h(9, 2*T_PFTSZ*T_NK), col_f(9, 2*nposf), out_h(T_WIDTH, 2*T_PFTSZ*T_NK), out_f(T_WIDTH, 2*nposf))
        xf(1, 1:T_PFTSZ, :, :)            =  x
        xf(1, T_PFTSZ+1:2*T_PFTSZ, :, 1)  =  x(:,:,1)
        xf(1, T_PFTSZ+1:2*T_PFTSZ, :, 2)  = -x(:,:,2)
        call net%im2col(1, T_PFTSZ, T_NK, x, .true., col_h)
        call net%im2col(1, 2*T_PFTSZ, T_NK, xf, .false., col_f)
        call conv_ref(T_WIDTH, 9, 2*T_PFTSZ*T_NK, net%conv(1)%w, col_h, out_h)
        call conv_ref(T_WIDTH, 9, 2*nposf, net%conv(1)%w, col_f, out_f)
        ok_col = .true.
        ok_out = .true.
        do part = 1,2
            do k = 1,T_NK
                do p = 1,T_PFTSZ
                    qh = p + T_PFTSZ*(k-1) + T_PFTSZ*T_NK*(part-1)
                    qf = p + 2*T_PFTSZ*(k-1) + nposf*(part-1)
                    ok_col = ok_col .and. bits_equal1(col_h(:,qh), col_f(:,qf))
                    ok_out = ok_out .and. bits_equal1(out_h(:,qh), out_f(:,qf))
                enddo
            enddo
        enddo
        call assert_true(ok_col, 'the half ring''s taps with the conjugate wrap are the full ring''s taps, bit for bit')
        call assert_true(ok_out, 'the half ring''s convolution with the conjugate wrap is the full ring''s, bit for bit')
        maxdiff = maxval(abs(reshape(raw0, [T_WIDTH, 2*T_PFTSZ*T_NK]) - out_h))
        call assert_true(maxdiff <= 1.e-5 * max(1., maxval(abs(out_h))), 'the BLAS convolution agrees with the reference loops')
        deallocate(pre0, gated0, pooled0, raw0, col_h, col_f, out_h, out_f)
        call net%kill
    end subroutine test_hermitian_contract

    ! The mirror invariance: a sample mirrored by the calculator's mirror_ref_bank, at a frame of 0, 180 and a general
    ! angle on the rotation grid (the search absorbs the rotation), scores against every class as the sample does; the
    ! kernels are symmetric along the angle from the start and through training
    subroutine test_mirror_invariance()
        integer,             parameter           :: NB     = 16
        real,                parameter           :: ANG(3) = [0., 180., 75.] ! 75: a general frame on the rotation grid (5 steps of 15)
        class(parameters),   allocatable, target :: p
        class(cmdline),      allocatable         :: cline
        class(polarft_calc), allocatable         :: calc
        complex(sp),         allocatable         :: bank(:,:,:)
        real(sp),            allocatable         :: xb(:,:,:,:), gb(:,:), sb(:), tb(:,:)
        type(hhcnn) :: net
        real(sp)    :: x(T_PFTSZ, T_NK, 2), xm(T_PFTSZ, T_NK, 2), g(T_NK), side, s0(T_NCLS), s1(T_NCLS), smx, loss, fm
        real(sp)    :: loss_first
        integer     :: r0(T_NCLS), r1(T_NCLS), ia, b, ic, istep, nrots, nsteps_psi, nchk
        logical     :: refl0(T_NCLS), ok_rot
        write(*,'(A)') 'test_mirror_invariance'
        call net%new(T_PFTSZ, T_NK, T_NCLS, T_WIDTH, 20261109_int64, .true., .false.)
        call random_templates(net)
        call assert_true(kernels_symmetric(net), 'the kernels are symmetric along the angle')
        allocate(p, cline, calc)
        call cline%set('box',     32.)
        call cline%set('smpd',    1.)
        call cline%set('mskdiam', 24.)
        call cline%set('pftsz',   real(T_PFTSZ))
        call cline%set('nptcls',  2.)
        call cline%set('nthr',    1.)
        call cline%set('ctf',     'no')
        call cline%set('objfun',  'euclid')
        call p%new(cline, silent=.true.)
        call calc%new(p, 2, [1,2], [2,T_NK+1])
        allocate(bank(T_PFTSZ, T_NK, 2))
        call random_input(x, g, side)
        g = 1.
        call net%forward_sample(net%work(1), x, g, side)
        call net%get_scores(1, s0, r0)
        refl0 = net%work(1)%refl
        smx   = maxval(abs(s0))
        nrots = 2 * T_PFTSZ
        do ia = 1,size(ANG)
            bank(:,:,1) = cmplx(x(:,:,1), x(:,:,2), kind=sp)
            bank(:,:,2) = (0., 0.)
            call calc%mirror_ref_bank(bank, [2], [ANG(ia)])
            xm(:,:,1) = real(bank(:,:,2))
            xm(:,:,2) = aimag(bank(:,:,2))
            call net%forward_sample(net%work(1), xm, g, side)
            call net%get_scores(1, s1, r1)
            call assert_true(maxval(abs(s1 - s0)) <= 1.e-4 * smx, 'a mirrored sample scores against every class as the sample')
            ! the pose read-out's reflected case (pose_student%pose_of): the mirror's maximising rotation is the
            ! sample's less the frame angle, the reflection flag swapped
            nsteps_psi = nint(ANG(ia) * real(nrots) / 360.)
            ok_rot = .true.
            nchk   = 0
            do ic = 1,T_NCLS
                if( refl0(ic) .eqv. net%work(1)%refl(ic) )then
                    ok_rot = .false.
                else if( refl0(ic) )then
                    ok_rot = ok_rot .and. modulo(r1(ic) - r0(ic) - nsteps_psi, nrots) == 0
                else
                    ok_rot = ok_rot .and. modulo(r0(ic) - r1(ic) - nsteps_psi, nrots) == 0
                endif
                nchk = nchk + 1
            enddo
            call assert_true(ok_rot .and. nchk == T_NCLS, 'the mirror swaps every class''s reflection and turns its rotation by the frame angle')
        enddo
        ! a few training steps keep the kernels symmetric, bit for bit
        allocate(xb(T_PFTSZ, T_NK, 2, NB), gb(T_NK, NB), sb(NB), tb(T_NCLS, NB))
        do b = 1,NB
            call random_input(xb(:,:,:,b), gb(:,b), sb(b))
            do ic = 1,T_NCLS
                tb(ic,b) = ran3()
            enddo
            tb(:,b) = tb(:,b) / sum(tb(:,b))
        enddo
        do istep = 1,5
            call net%train_batch(NB, xb, gb, sb, tb, 1.e-2, 1.e-5, loss, fm)
            if( istep == 1 ) loss_first = loss
        enddo
        call assert_true(kernels_symmetric(net), 'training keeps the kernels symmetric, bit for bit')
        call assert_true(loss < loss_first, 'training steps on one batch lower its loss')
        call calc%kill
        call cline%kill
        call net%kill
    end subroutine test_mirror_invariance

    ! The log-sum-exp readout: each class's logit is ln sum over its rotations (and the reflection's) of exp(scale s),
    ! the in-plane marginal, against a brute-force sum in double, with each class's rotation posterior summing to one;
    ! the class posterior is unchanged by a rotation of the input by one grid step and by conjugation, and with the
    ! reflection by the calculator's mirror at frames of 0, 180 and 75 degrees (to single-precision rounding: the sums
    ! run over the same terms in another order)
    subroutine test_lse_readout( reflect )
        logical, intent(in) :: reflect
        real,                parameter           :: ANG(3) = [0., 180., 75.]
        class(parameters),   allocatable, target :: p
        class(cmdline),      allocatable         :: cline
        class(polarft_calc), allocatable         :: calc
        complex(sp),         allocatable         :: bank(:,:,:)
        type(hhcnn) :: net
        real(sp)    :: x(T_PFTSZ, T_NK, 2), xr(T_PFTSZ, T_NK, 2), xm(T_PFTSZ, T_NK, 2), g(T_NK), side, prob0(T_NCLS)
        real(dp)    :: z, mx
        integer     :: ic, side_k, jc, r, ia, nbad_lse, nbad_pi
        write(*,'(A,L1)') 'test_lse_readout reflect=', reflect
        call net%new(T_PFTSZ, T_NK, T_NCLS, T_WIDTH, 20261115_int64, reflect, .true.)
        call random_templates(net)
        call random_input(x, g, side)
        g = 1.
        call net%forward_sample(net%work(1), x, g, side)
        prob0    = net%work(1)%prob
        nbad_lse = 0
        nbad_pi  = 0
        do ic = 1,T_NCLS
            mx = -huge(mx)
            do side_k = 1,merge(2, 1, reflect)
                jc = ic + (side_k - 1) * T_NCLS
                do r = 1,net%nrots
                    mx = max(mx, real(net%rd%scale,dp) * real(net%work(1)%scores(r,jc),dp))
                enddo
            enddo
            z = 0.d0
            do side_k = 1,merge(2, 1, reflect)
                jc = ic + (side_k - 1) * T_NCLS
                do r = 1,net%nrots
                    z = z + exp(real(net%rd%scale,dp) * real(net%work(1)%scores(r,jc),dp) - mx)
                enddo
            enddo
            if( abs(real(net%work(1)%logits(ic),dp) - (mx + log(z))) > 1.d-5 * max(1.d0, abs(mx)) ) nbad_lse = nbad_lse + 1
            z = 0.d0
            do side_k = 1,merge(2, 1, reflect)
                z = z + sum(real(net%work(1)%pis(:,ic + (side_k - 1) * T_NCLS),dp))
            enddo
            if( abs(z - 1.d0) > 1.d-5 ) nbad_pi = nbad_pi + 1
        enddo
        call assert_int(0, nbad_lse, 'every class''s logit is the log of the sum over its rotations of exp(scale s), the brute-force sum''s')
        call assert_int(0, nbad_pi, 'every class''s posterior over its rotations sums to one')
        call assert_true(abs(sum(prob0) - 1.) <= 1.e-5, 'the class posterior sums to one')
        call rotate_one(1, T_PFTSZ, T_NK, x, xr)
        call net%forward_sample(net%work(1), xr, g, side)
        call assert_true(maxval(abs(net%work(1)%prob - prob0)) <= 1.e-5, 'the class posterior is unchanged by a rotation of one grid step')
        xr(:,:,1) =  x(:,:,1)
        xr(:,:,2) = -x(:,:,2)
        call net%forward_sample(net%work(1), xr, g, side)
        call assert_true(maxval(abs(net%work(1)%prob - prob0)) <= 1.e-5, 'the class posterior is unchanged by conjugation')
        if( reflect )then
            allocate(p, cline, calc)
            call cline%set('box',     32.)
            call cline%set('smpd',    1.)
            call cline%set('mskdiam', 24.)
            call cline%set('pftsz',   real(T_PFTSZ))
            call cline%set('nptcls',  2.)
            call cline%set('nthr',    1.)
            call cline%set('ctf',     'no')
            call cline%set('objfun',  'euclid')
            call p%new(cline, silent=.true.)
            call calc%new(p, 2, [1,2], [2,T_NK+1])
            allocate(bank(T_PFTSZ, T_NK, 2))
            do ia = 1,size(ANG)
                bank(:,:,1) = cmplx(x(:,:,1), x(:,:,2), kind=sp)
                bank(:,:,2) = (0., 0.)
                call calc%mirror_ref_bank(bank, [2], [ANG(ia)])
                xm(:,:,1) = real(bank(:,:,2))
                xm(:,:,2) = aimag(bank(:,:,2))
                call net%forward_sample(net%work(1), xm, g, side)
                call assert_true(maxval(abs(net%work(1)%prob - prob0)) <= 1.e-4, 'the class posterior is unchanged by the mirror at a frame on the grid')
            enddo
            call calc%kill
            call cline%kill
        endif
        call net%kill
    end subroutine test_lse_readout

    logical function kernels_symmetric( net )
        type(hhcnn), intent(in) :: net
        integer :: b, cin, ci, ik, rlo
        kernels_symmetric = .true.
        do b = 1,CNN_NBLK
            cin = net%conv(b)%cin
            do ik = -1,1
                do ci = 1,cin
                    rlo = ci + 3*cin*(ik+1)
                    if( any(net%conv(b)%w(:,rlo) /= net%conv(b)%w(:,rlo+2*cin)) ) kernels_symmetric = .false.
                enddo
            enddo
        enddo
    end function kernels_symmetric

    ! the loss of one sample at the current weights, with the rotation targets tq of classes tqc the cross-entropy of
    ! each class's rotation posterior against them added (-ln pi_c(j) = logit_c - scale s_c(j))
    subroutine sample_loss_now( net, x, g, side, t, loss, tq, tqc )
        type(hhcnn),        intent(inout) :: net
        real(sp),           intent(in)    :: x(T_PFTSZ, T_NK, 2), g(T_NK), side, t(T_NCLS)
        real(dp),           intent(out)   :: loss
        real(sp), optional, intent(in)    :: tq(:,:)
        integer,  optional, intent(in)    :: tqc(:)
        integer :: k, side_k, j, jc
        call net%forward_sample(net%work(1), x, g, side)
        call net%sample_loss(T_NCLS, net%work(1)%prob, t, loss)
        if( .not. present(tq) ) return
        do k = 1,size(tqc)
            if( tqc(k) < 1 ) cycle
            do side_k = 1,merge(2, 1, net%l_refl)
                jc = tqc(k) + (side_k - 1) * T_NCLS
                do j = 1,net%nrots
                    loss = loss + real(tq((side_k-1)*net%nrots + j, k),dp) * (real(net%work(1)%logits(tqc(k)),dp) - &
                        &real(net%rd%scale,dp) * real(net%work(1)%scores(j,jc),dp))
                enddo
            enddo
        enddo
    end subroutine sample_loss_now

    ! One weight's central difference against its analytic gradient, in single precision. The step is 1e-2: the
    ! rounding of a loss of order one divided by 2h is then about 1e-5, well below the absolute floor, and the
    ! truncation error of order h^2 as well; a kink of the gate or the rectifier inside the step is caught by the
    ! half step, which must agree instead. A weight of a large curvature (a modulus near zero within the step) keeps
    ! an h^2 error above the tolerance at every step single precision resolves; the Richardson extrapolation of two
    ! successive steps, (4 D(h/2) - D(h)) / 3, cancels it and is accepted as well
    subroutine check_entry( net, x, g, side, t, w, grad, nbad, nchk, label, tq, tqc )
        type(hhcnn),        intent(inout) :: net
        real(sp),           intent(in)    :: x(T_PFTSZ, T_NK, 2), g(T_NK), side, t(T_NCLS)
        real(sp),           intent(inout) :: w
        real(sp),           intent(in)    :: grad
        integer,            intent(inout) :: nbad, nchk
        character(len=*),   intent(in)    :: label
        real(sp), optional, intent(in)    :: tq(:,:)
        integer,  optional, intent(in)    :: tqc(:)
        real(sp), parameter :: TOL_REL = 1.e-2, TOL_ABS = 2.e-4, STEP = 1.e-2
        real(dp) :: num, num_prev, num_rich
        real(sp) :: step_here
        logical  :: ok
        integer  :: ihalf
        ! the step halved up to three times: a harmonic magnitude or modulus near zero within the step has a
        ! curvature the central difference at STEP cannot follow, below STEP/8 the single-precision loss is noise
        step_here = STEP
        num_prev  = 0.d0
        do ihalf = 0,3
            num = central_difference(net, x, g, side, t, w, step_here, tq, tqc)
            ok  = grad_agrees(num)
            if( .not. ok .and. ihalf > 0 )then
                num_rich = (4.d0 * num - num_prev) / 3.d0
                ok       = grad_agrees(num_rich)
            endif
            if( ok ) exit
            num_prev  = num
            step_here = 0.5 * step_here
        enddo
        nchk = nchk + 1
        if( .not. ok )then
            nbad = nbad + 1
            write(*,'(A,A,3(1X,ES12.4))') '  gradient mismatch ', label, num, num_rich, grad
        endif

    contains

        logical function grad_agrees( d )
            real(dp), intent(in) :: d
            grad_agrees = abs(d - real(grad,dp)) <= TOL_REL * max(abs(d), abs(real(grad,dp))) + TOL_ABS
        end function grad_agrees

    end subroutine check_entry

    real(dp) function central_difference( net, x, g, side, t, w, h, tq, tqc ) result( num )
        type(hhcnn),        intent(inout) :: net
        real(sp),           intent(in)    :: x(T_PFTSZ, T_NK, 2), g(T_NK), side, t(T_NCLS), h
        real(sp),           intent(inout) :: w
        real(sp), optional, intent(in)    :: tq(:,:)
        integer,  optional, intent(in)    :: tqc(:)
        real(dp) :: lp, lm
        real(sp) :: w0
        w0 = w
        w  = w0 + h
        call sample_loss_now(net, x, g, side, t, lp, tq, tqc)
        w = w0 - h
        call sample_loss_now(net, x, g, side, t, lm, tq, tqc)
        w  = w0
        num = (lp - lm) / (2.d0 * real(h,dp))
    end function central_difference

    ! The first block's CTF normalisation: the normalised response to a filter's own CTF-modulated template (the
    ! observation CTF u for the unit-norm filter u, so the packed input CTF^2 u) is one at every defocus where the
    ! taps' rings carry signal, and the raw response is the packed Euclidean product with the filter's footprint
    ! (the objective's cross term, by the polar features' contract)
    subroutine test_ctf_normalisation()
        integer,  parameter :: NDEFOCUS          = 4, P0 = T_PFTSZ / 2
        real(sp), parameter :: DEFOCUS(NDEFOCUS) = [0.6, 1.0, 1.5, 2.2]
        type(hhcnn) :: net
        real(sp)    :: x(T_PFTSZ, T_NK, 2), g(T_NK), ctf(T_NK), side, wnorm, resp, gbar, raw_re, raw_im
        real(sp)    :: xr(T_PFTSZ, T_NK, 2), gr(T_NK)
        integer     :: idef, c, k0, ia, ik, ntested, nbad_one, nbad_raw
        logical     :: l_signal
        write(*,'(A)') 'test_ctf_normalisation'
        call net%new(T_PFTSZ, T_NK, T_NCLS, T_WIDTH, 20261112_int64, .true., .false.)
        call random_templates(net)
        side     = 0.
        ntested  = 0
        nbad_one = 0
        do idef = 1,NDEFOCUS
            ! a CTF over the rings with zeros inside the band, its ring-averaged square the normaliser's input
            do k0 = 1,T_NK
                ctf(k0) = sin(0.11 * DEFOCUS(idef) * real(k0 + 1)**2)
            enddo
            g    = ctf**2
            gbar = sum(g) / real(T_NK)
            do c = 1,net%conv(1)%cout
                wnorm = sqrt(sum(net%conv(1)%w(c,:)**2))
                do k0 = 2,T_NK-1
                    ! the template of filter c at (P0, k0): CTF^2 times the unit-norm kernel, real channel
                    x = 0.
                    l_signal = .true.
                    do ik = -1,1
                        l_signal = l_signal .and. g(k0+ik) >= 0.2 * gbar
                        do ia = -1,1
                            x(P0+ia, k0+ik, 1) = g(k0+ik) * net%conv(1)%w(c, 1 + (ia+1) + 3*(ik+1)) / wnorm
                        enddo
                    enddo
                    if( .not. l_signal ) cycle
                    call net%forward_sample(net%work(1), x, g, side)
                    resp    = net%work(1)%blk(1)%pre(c, P0, k0, 1)
                    ntested = ntested + 1
                    if( abs(resp - 1.) > 2.e-2 ) nbad_one = nbad_one + 1
                enddo
            enddo
        enddo
        call assert_true(ntested >= NDEFOCUS * net%conv(1)%cout, 'templates tested at every defocus')
        call assert_int(0, nbad_one, 'the normalised response to the filter''s own CTF-modulated template is one at every defocus')
        ! the raw response to a random input is the packed product with the footprint, both channels
        call random_input(xr, gr, side)
        call net%forward_sample(net%work(1), xr, gr, side)
        nbad_raw = 0
        do c = 1,net%conv(1)%cout
            do k0 = 2,T_NK-1
                raw_re = 0.
                raw_im = 0.
                do ik = -1,1
                    do ia = -1,1
                        raw_re = raw_re + net%conv(1)%w(c, 1 + (ia+1) + 3*(ik+1)) * xr(P0+ia, k0+ik, 1)
                        raw_im = raw_im + net%conv(1)%w(c, 1 + (ia+1) + 3*(ik+1)) * xr(P0+ia, k0+ik, 2)
                    enddo
                enddo
                if( abs(net%work(1)%blk(1)%raw(c, P0, k0, 1) - raw_re) > 1.e-5 * max(1., abs(raw_re)) ) nbad_raw = nbad_raw + 1
                if( abs(net%work(1)%blk(1)%raw(c, P0, k0, 2) - raw_im) > 1.e-5 * max(1., abs(raw_im)) ) nbad_raw = nbad_raw + 1
            enddo
        enddo
        call assert_int(0, nbad_raw, 'the raw response is the packed Euclidean product with the filter''s footprint')
        call net%kill
    end subroutine test_ctf_normalisation

    ! the gradient check of every layer and of the readout (the pointwise map, the templates, the scale) in single
    ! precision; with the log-sum-exp readout (lse) and its rotation targets (rot: two classes' targets, one of them
    ! on both sides where the network reflects), on inputs of a fixed seed: the central differences fail across a
    ! modulus near zero on some inputs, for either readout alike
    subroutine test_gradient_check( reflect, lse, rot )
        logical, intent(in) :: reflect, lse, rot
        real(sp), allocatable :: tq(:,:)
        type(hhcnn)       :: net
        type(cnn_grad)    :: gr
        real(sp)          :: x(T_PFTSZ, T_NK, 2), g(T_NK), side, t(T_NCLS)
        integer           :: tqc(2)
        real(dp)          :: loss, loss_chk
        integer           :: b, i, nbad, nchk, c, r, n, kb, m, ic, part, it, nch
        character(len=40) :: label
        write(*,'(A,L1,A,L1,A,L1)') 'test_gradient_check reflect=', reflect, ' lse=', lse, ' rot=', rot
        if( lse ) call seed_rnd_fixed(20261101)
        call net%new(T_PFTSZ, T_NK, T_NCLS, T_WIDTH, 20261107_int64, reflect, lse)
        call random_templates(net)
        call random_input(x, g, side)
        do i = 1,T_NCLS
            t(i) = 0.1 + ran3()
        enddo
        t = t / sum(t)
        if( rot )then
            allocate(tq(net%get_nrot_targets(), 2), source=0.)
            tqc = [2, 4]
            do i = 1,size(tq,1),3
                tq(i,1) = 0.05 * ran3()
            enddo
            tq(5,2) = 0.2
            tq(size(tq,1),2) = 0.1
        endif
        ! a positive gate bias so that its branch is exercised without a kink inside the step
        do b = 1,CNN_NBLK
            net%conv(b)%b = 0.05
        enddo
        call net%alloc_grad(gr)
        call net%zero_grad(gr)
        call net%ensure_chunks(1, nch)
        call net%forward_sample(net%work(1), x, g, side)
        if( rot )then
            call net%backward_sample(net%work(1), t, gr, loss, 1, tq, tqc)
        else
            call net%backward_sample(net%work(1), t, gr, loss, 1)
        endif
        call net%template_grads(1)
        nbad = 0
        nchk = 0
        do b = 1,CNN_NBLK
            do r = 1,size(net%conv(b)%w,2)
                do c = 1,net%conv(b)%cout
                    if( b > 1 .and. mod(c + r, 5) /= 0 ) cycle
                    write(label,'(A,I0,A,I0,A,I0)') 'conv', b, ' w(', c, ',', r
                    call check_entry(net, x, g, side, t, net%conv(b)%w(c,r), gr%blk(b)%dw(c,r), nbad, nchk, trim(label), tq, tqc)
                enddo
            enddo
            do c = 1,net%conv(b)%cout
                write(label,'(A,I0,A,I0)') 'conv', b, ' b(', c
                call check_entry(net, x, g, side, t, net%conv(b)%b(c), gr%blk(b)%db(c), nbad, nchk, trim(label), tq, tqc)
            enddo
        enddo
        do c = 1,net%rd%cout
            do n = 1,CNN_NREAD
                write(label,'(A,I0,A,I0)') 'readout wread(', n, ',', c
                call check_entry(net, x, g, side, t, net%rd%wread(n,c), gr%dwread(n,c), nbad, nchk, trim(label), tq, tqc)
            enddo
        enddo
        do ic = 1,T_NCLS
            do m = 0,CNN_MREAD
                do kb = 1,net%rd%kread
                    do n = 1,CNN_NREAD
                        do part = 1,2
                            if( m == 0 .and. part == 2 ) cycle
                            if( mod(n + kb + m + ic + part, 7) /= 0 ) cycle
                            it = net%tix(n, kb, m, ic, part)
                            write(label,'(A,I0,A,I0,A,I0,A,I0,A,I0)') 'template(', n, ',', kb, ',', m, ',', ic, ',', part
                            call check_entry(net, x, g, side, t, net%rd%tmpl(it), net%gtmpl(it), nbad, nchk, trim(label), tq, tqc)
                        enddo
                    enddo
                enddo
            enddo
        enddo
        call check_entry(net, x, g, side, t, net%rd%scale, gr%dscale, nbad, nchk, 'readout scale', tq, tqc)
        write(*,'(A,I0,A,I0)') '  single-precision gradient entries checked: ', nchk, ', mismatches: ', nbad
        call assert_int(0, nbad, 'every layer''s and the readout''s analytic gradient matches the central difference at 1e-2 in single precision')
        if( rot )then
            call sample_loss_now(net, x, g, side, t, loss_chk, tq, tqc)
            call assert_true(abs(loss_chk - loss) <= 1.d-5 * max(1.d0, abs(loss)), 'the step''s loss is the class and rotation cross-entropies')
        endif
        call net%grad_kill(gr)
        call net%kill
    end subroutine test_gradient_check

    ! The reflection switch: two networks of the same weights, one scoring the reflected map too and one not. Without
    ! it no class is scored by the reflected map, each class scores at most what it scores with the reflection, the
    ! same where the reflection did not win it (to single-precision rounding: the score product's width changes the
    ! BLAS's blocking of its last columns), and the posterior still sums to one
    subroutine test_no_reflection()
        integer, parameter :: NTRY      = 20
        real,    parameter :: SCORE_TOL = 1.e-5
        type(hhcnn) :: net_r, net_n
        real(sp)    :: x(T_PFTSZ, T_NK, 2), g(T_NK), side, p_r(T_NCLS), p_n(T_NCLS), s_r(T_NCLS), s_n(T_NCLS), ang
        integer     :: rb_r(T_NCLS), rb_n(T_NCLS), it, ic, nwon
        logical     :: refl, l_none, l_le, l_eq
        write(*,'(A)') 'test_no_reflection'
        call net_r%new(T_PFTSZ, T_NK, T_NCLS, T_WIDTH, 20261113_int64, .true., .false.)
        call net_n%new(T_PFTSZ, T_NK, T_NCLS, T_WIDTH, 20261113_int64, .false., .false.)
        call random_templates(net_r)
        call net_n%copy_weights_from(net_r)
        call net_r%prepare_work(1)
        call net_n%prepare_work(1)
        l_none = .true.
        l_le   = .true.
        l_eq   = .true.
        nwon   = 0
        do it = 1,NTRY
            call random_input(x, g, side)
            call net_r%predict(1, x, g, side, p_r)
            call net_n%predict(1, x, g, side, p_n)
            call net_r%get_scores(1, s_r, rb_r)
            call net_n%get_scores(1, s_n, rb_n)
            do ic = 1,T_NCLS
                call net_n%get_class_rotation(1, ic, ang, refl)
                if( refl ) l_none = .false.
                if( s_n(ic) > s_r(ic) + SCORE_TOL * abs(s_r(ic)) ) l_le = .false.
                call net_r%get_class_rotation(1, ic, ang, refl)
                if( refl )then
                    nwon = nwon + 1
                else if( abs(s_n(ic) - s_r(ic)) > SCORE_TOL * abs(s_r(ic)) .or. rb_n(ic) /= rb_r(ic) )then
                    l_eq = .false.
                endif
            enddo
            if( abs(sum(p_n) - 1.) > 1.e-5 ) l_none = .false.
        enddo
        call assert_true(l_none, 'without the reflection no class is scored by the reflected map, and the posterior sums to one')
        call assert_true(l_le,   'each class scores at most what it scores with the reflection')
        call assert_true(l_eq,   'the same score and rotation where the reflection did not win the class')
        call assert_true(nwon > 0, 'the reflection won some classes with it on, so the switch was exercised')
        call net_r%kill
        call net_n%kill
    end subroutine test_no_reflection

    ! blocks 2 and 3 run in tiles of CNN_TILE columns (several, one across the real/imaginary boundary, the last a
    ! part tile); the responses, the weights' gradient and the input's equal the whole im2col matrix's products
    subroutine test_tiled_blocks()
        ! block 2: 384 columns, three tiles with the boundary at 192 inside the second; block 3: 192, a tile and a half
        integer, parameter :: PFTSZ = 48
        ! single-precision sums of at most 384 terms in another order, relative to the largest entry
        real(sp), parameter   :: TOL = 1.e-5
        real(sp), allocatable :: col(:,:), out(:,:), dpre(:,:), dcol(:,:), dpooled(:,:,:,:), dw(:,:)
        type(hhcnn)    :: net
        type(cnn_grad) :: gr
        real(sp)       :: x(PFTSZ, T_NK, 2), xr(PFTSZ, T_NK, 2, T_NCLS), g(T_NK), side, t(T_NCLS)
        real(dp)       :: loss
        integer        :: b, cin, cout, nkin, npos, nch, i, ic, p, k, part
        write(*,'(A)') 'test_tiled_blocks'
        call assert_true(2 * PFTSZ * (T_NK / 2) > 2 * CNN_TILE, 'the second block runs in three tiles or more')
        do ic = 0,T_NCLS
            do part = 1,2
                do k = 1,T_NK
                    do p = 1,PFTSZ
                        if( ic == 0 )then
                            x(p,k,part) = gasdev()
                        else
                            xr(p,k,part,ic) = gasdev()
                        endif
                    enddo
                enddo
            enddo
        enddo
        do i = 1,T_NK
            g(i) = 0.5 + ran3()
        enddo
        side = 0.3
        do i = 1,T_NCLS
            t(i) = 0.1 + ran3()
        enddo
        t = t / sum(t)
        call net%new(PFTSZ, T_NK, T_NCLS, T_WIDTH, 20261110_int64, .true., .false.)
        call net%prepare_work(1)
        call net%init_templates(xr, [(1., i = 1,T_NK)])
        call net%alloc_grad(gr)
        call net%zero_grad(gr)
        call net%ensure_chunks(1, nch)
        call net%forward_sample(net%work(1), x, g, side)
        call net%backward_sample(net%work(1), t, gr, loss, 1)
        do b = 2,CNN_NBLK
            cin  = net%conv(b)%cin
            cout = net%conv(b)%cout
            nkin = net%conv(b)%nkin
            npos = net%conv(b)%npos
            allocate(col(9*cin, 2*npos), out(cout, 2*npos), dcol(9*cin, 2*npos), dpooled(cin, PFTSZ, nkin, 2))
            call im2col(cin, PFTSZ, nkin, net%work(1)%blk(b-1)%pooled, .true., col)
            call conv_ref(cout, 9*cin, 2*npos, net%conv(b)%w, col, out)
            call assert_true(maxval(abs(out - reshape(net%work(1)%blk(b)%pre, [cout, 2*npos]))) <= TOL * maxval(abs(out)), &
                &'the tiled responses of block '//int2str(b)//' are the whole matrix products')
            dpre = reshape(net%work(1)%blk(b)%dpre, [cout, 2*npos])
            dw   = matmul(dpre, transpose(col))
            call assert_true(maxval(abs(dw - gr%blk(b)%dw)) <= TOL * maxval(abs(dw)), &
                &'the tiled weight gradient of block '//int2str(b)//' is the whole matrix product')
            dcol = matmul(transpose(net%conv(b)%w), dpre)
            call col2im(cin, PFTSZ, nkin, dcol, .true., dpooled)
            call assert_true(maxval(abs(dpooled - net%work(1)%blk(b-1)%dpooled)) <= TOL * maxval(abs(dpooled)), &
                &'the tiled input gradient of block '//int2str(b)//' is the whole matrix product')
            deallocate(col, out, dpre, dcol, dpooled, dw)
        enddo
        call net%grad_kill(gr)
        call net%kill
    end subroutine test_tiled_blocks

    ! the templates and the scale from the classes on a team of three are those of one thread, bit for bit
    subroutine test_init_templates_team()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        type(hhcnn) :: net1, netn
        real(sp)    :: xr(T_PFTSZ, T_NK, 2, T_NCLS), g(T_NK), side
        integer     :: ic, nthr_prev
        write(*,'(A)') 'test_init_templates_team'
        do ic = 1,T_NCLS
            call random_input(xr(:,:,:,ic), g, side)
        enddo
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        call net1%new(T_PFTSZ, T_NK, T_NCLS, T_WIDTH, 20261123_int64, .true., .false.)
        call netn%new(T_PFTSZ, T_NK, T_NCLS, T_WIDTH, 20261123_int64, .true., .false.)
        !$ call omp_set_num_threads(1)
        call net1%init_templates(xr, g)
        !$ call omp_set_num_threads(3)
        call netn%init_templates(xr, g)
        !$ call omp_set_num_threads(nthr_prev)
        call assert_true(netn%weights_identical(net1), 'the templates of a team are those of one thread, bit for bit')
        call net1%kill
        call netn%kill
    end subroutine test_init_templates_team

    ! the weights written and read back are the same bit for bit, and give the same probabilities
    subroutine test_weights_roundtrip()
        type(hhcnn)  :: net, back
        type(string) :: cwd_saved, fixture_root, fname
        real(sp)     :: x(T_PFTSZ, T_NK, 2), g(T_NK), side, prob0(T_NCLS), prob1(T_NCLS)
        integer      :: nfail0
        write(*,'(A)') 'test_weights_roundtrip'
        nfail0 = tests_failed
        call enter_fixture('hhcnn_weights', cwd_saved, fixture_root)
        call net%new(T_PFTSZ, T_NK, T_NCLS, T_WIDTH, 20261109_int64, .true., .false.)
        call random_templates(net)
        fname = 'weights.bin'
        call net%write_weights(fname)
        call back%read_weights(fname)
        call assert_true(net%weights_identical(back), 'the weights file round trip is exact')
        call assert_true(back%get_seed() == 20261109_int64, 'the seed travels with the weights')
        call random_input(x, g, side)
        call net%prepare_work(1)
        call back%prepare_work(1)
        call net%predict(1, x, g, side, prob0)
        call back%predict(1, x, g, side, prob1)
        call assert_true(bits_equal1(prob0, prob1), 'the read network predicts as the written one, bit for bit')
        call fname%kill
        call leave_fixture(cwd_saved, fixture_root, nfail0)
        call net%kill
        call back%kill
    end subroutine test_weights_roundtrip

    ! The toy problem: projections of a three-blob volume over 20 directions, each image a rotated, shifted
    ! and noisy copy at SNR 1 (add_gauran's rule: noise variance = the projection's); the network must classify
    ! held-out images at 0.95 or better
    subroutine test_toy_problem()
        real :: acc
        write(*,'(A)') 'test_toy_problem'
        call run_toy(8, 20, 1.e-2, 2.0, 1.0, 150, 32, acc)
        call assert_true(acc >= 0.95, 'the toy problem''s held-out accuracy is at least 0.95')
    end subroutine test_toy_problem

    ! one toy run: the network of width channels, nepoch epochs at rate lr in batches of nbatch, ntrain training
    ! images per direction, each shifted uniformly within shift_max pixels and noised at the image SNR snr; acc
    ! the held-out accuracy
    subroutine run_toy( width, nepoch, lr, shift_max, snr, ntrain, nbatch, acc )
        integer, intent(in)  :: width, nepoch, ntrain, nbatch
        real,    intent(in)  :: lr, shift_max, snr
        real,    intent(out) :: acc
        integer,     parameter   :: BOX  = 32, PFTSZ = 16, NDIR = 20, NTEST = 20, KFROMTO(2) = [2, 9]
        integer,     parameter   :: NK   = KFROMTO(2) - KFROMTO(1) + 1, PDIM(3) = [PFTSZ, KFROMTO(1), KFROMTO(2)]
        real,        parameter   :: SMPD = 1.0, MSKDIAM = 24.
        complex(sp), allocatable :: refs(:,:,:), pft(:,:), pft_rot(:,:), pft_sh(:,:)
        real(sp),    allocatable :: rmat(:,:,:), xtr(:,:,:,:), gtr(:,:), str(:), ttr(:,:), xte(:,:,:,:), gte(:,:), ste(:), tte(:,:)
        real(sp),    allocatable :: ctfmat(:,:), wk(:,:), noise_sd(:), xref(:,:,:,:)
        integer,     allocatable :: order(:)
        type(parameters)        :: p
        type(cmdline)           :: cline
        type(image)             :: vol, img_pad, img, noise
        type(projector)         :: vol_pad
        type(oris)              :: dirs
        type(ori)               :: o
        type(sym)               :: symop
        type(polar_feats)       :: feats
        type(polar_feat)        :: feat
        type(hhcnn)             :: net
        real(sp)                :: loss, fm, shift(2), side_mean, side_sd
        real(dp)                :: lsum, fsum
        integer                 :: i, j, k, idir, isample, ntr, nte, irot, pp, q, nrots, ib, i0, i1, nb
        integer(timer_int_kind) :: t0
        real(dp)                :: t_data, t_train
        t0 = tic()
        call cline%set('box',     real(BOX))
        call cline%set('smpd',    SMPD)
        call cline%set('mskdiam', MSKDIAM)
        call cline%set('pftsz',   real(PFTSZ))
        call cline%set('nptcls',  1.)
        call cline%set('nthr',    1.)
        call cline%set('ctf',     'no')
        call cline%set('objfun',  'euclid')
        call p%new(cline)
        call set_fixed_seed(20261110)
        ! the volume: six Gaussian blobs off centre, sharp enough to fill the band
        allocate(rmat(BOX,BOX,BOX))
        do k = 1,BOX
            do j = 1,BOX
                do i = 1,BOX
                    rmat(i,j,k) = exp(-real((i-12)**2 + (j-17)**2 + (k-14)**2) / 8.) + &
                        &0.8 * exp(-real((i-21)**2 + (j-13)**2 + (k-19)**2) / 5.) + &
                        &0.7 * exp(-real((i-16)**2 + (j-22)**2 + (k-10)**2) / 6.) + &
                        &0.6 * exp(-real((i-10)**2 + (j-12)**2 + (k-20)**2) / 5.) + &
                        &0.9 * exp(-real((i-22)**2 + (j-21)**2 + (k-15)**2) / 4.) + &
                        &0.5 * exp(-real((i-15)**2 + (j-10)**2 + (k-13)**2) / 6.)
                enddo
            enddo
        enddo
        call vol%new([BOX,BOX,BOX], SMPD)
        call vol%set_rmat(rmat, .false.)
        call vol%mask3D_soft(p%msk)
        call vol_pad%new([p%box_croppd, p%box_croppd, p%box_croppd], p%smpd_crop, wthreads=.false.)
        call vol%pad_fft(vol_pad)
        call vol_pad%expand_cmat()
        ! the directions and the clean sections, polarized from the real-space projections as particles are
        call dirs%new(NDIR, is_ptcl=.false.)
        call symop%new('c1')
        call symop%build_refspiral(dirs)
        call img_pad%new([p%box_croppd, p%box_croppd, 1], p%smpd_crop, wthreads=.false.)
        call img%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call noise%new([BOX,BOX,1], SMPD, wthreads=.false.)
        call img%memoize4polarize(PDIM)
        nrots = 2 * PFTSZ
        allocate(refs(PFTSZ, KFROMTO(1):KFROMTO(2), NDIR), pft(PFTSZ, KFROMTO(1):KFROMTO(2)), noise_sd(NDIR))
        allocate(pft_rot(PFTSZ, KFROMTO(1):KFROMTO(2)), pft_sh(PFTSZ, KFROMTO(1):KFROMTO(2)))
        do idir = 1,NDIR
            call dirs%get_ori(idir, o)
            call img_pad%zero_and_flag_ft
            call vol_pad%fproject(o, img_pad)
            call img_pad%ifft
            call img_pad%clip(img)
            ! the noise of SNR snr: its variance the clean projection's over snr (add_gauran's rule)
            noise_sd(idir) = sqrt(img%variance() / snr)
            call img%fft
            call img%polarize(PDIM, refs(:,:,idir))
        enddo
        ! the features' geometry: unit shell weights, no CTF
        allocate(wk(KFROMTO(1):KFROMTO(2),2), source=1.)
        allocate(ctfmat(PFTSZ, KFROMTO(1):KFROMTO(2)), source=1.)
        call feats%new(PFTSZ, KFROMTO, BOX, wk)
        ntr = NDIR * ntrain
        nte = NDIR * NTEST
        ! the classes are the spiral's mirror pairs: the first half's direction and its mirror (the network is
        ! invariant to the mirror)
        allocate(xtr(PFTSZ, NK, 2, ntr), gtr(NK, ntr), str(ntr), ttr(NDIR/2, ntr), source=0.)
        allocate(xte(PFTSZ, NK, 2, nte), gte(NK, nte), ste(nte), tte(NDIR/2, nte), source=0.)
        do idir = 1,NDIR
            do isample = 1,ntrain + NTEST
                ! a rotated, shifted and noisy copy of the section
                irot = 1 + int(ran3() * real(nrots))
                if( irot > nrots ) irot = nrots
                do pp = 1,PFTSZ
                    q = modulo(pp - irot, nrots) + 1
                    if( q <= PFTSZ )then
                        pft_rot(pp,:) = refs(q,:,idir)
                    else
                        pft_rot(pp,:) = conjg(refs(q-PFTSZ,:,idir))
                    endif
                enddo
                shift = [shift_max * (2. * ran3() - 1.), shift_max * (2. * ran3() - 1.)]
                call feats%shift_pft(pft_rot, shift, pft_sh)
                call noise%gauran(0., noise_sd(idir))
                call noise%fft
                call noise%polarize(PDIM, pft)
                pft = pft_sh + pft
                call feats%build_from_pft(pft, ctfmat, .true., feat)
                if( isample <= ntrain )then
                    i = (idir-1) * ntrain + isample
                    xtr(:,:,:,i) = feat%x
                    gtr(:,i)     = 1.
                    str(i)       = feat%logpow
                    ttr(min(idir, dirs%get_int(idir,'mirr')),i) = 1.
                else
                    i = (idir-1) * NTEST + isample - ntrain
                    xte(:,:,:,i) = feat%x
                    gte(:,i)     = 1.
                    ste(i)       = feat%logpow
                    tte(min(idir, dirs%get_int(idir,'mirr')),i) = 1.
                endif
            enddo
        enddo
        ! the side scalar standardised by the training set's mean and spread
        side_mean = real(sum(real(str,dp)) / real(ntr,dp))
        side_sd   = real(sqrt(sum((real(str,dp) - real(side_mean,dp))**2) / real(ntr,dp)))
        if( side_sd <= 0. ) side_sd = 1.
        str = (str - side_mean) / side_sd
        ste = (ste - side_mean) / side_sd
        t_data = toc(t0)
        t0     = tic()
        ! the templates from the clean sections (the classes' reprojections), then the training: shuffled
        ! mini-batches, a fixed order per epoch from the tester's generator
        allocate(xref(PFTSZ, NK, 2, NDIR/2), source=0.)
        do idir = 1,NDIR/2
            call feats%build_from_pft(refs(:,:,idir), ctfmat, .true., feat)
            xref(:,:,:,idir) = feat%x
        enddo
        call net%new(PFTSZ, NK, NDIR/2, width, 20261111_int64, .true., .false.)
        call net%prepare_work(1)
        call net%init_templates(xref, gtr(:,1))
        allocate(order(ntr))
        nb = (ntr + nbatch - 1) / nbatch
        do i = 1,nepoch
            call shuffle(ntr, order)
            lsum = 0.d0
            fsum = 0.d0
            do ib = 1,nb
                i0 = (ib-1) * nbatch + 1
                i1 = min(ntr, ib * nbatch)
                call net%train_batch(i1 - i0 + 1, xtr(:,:,:,order(i0:i1)), gtr(:,order(i0:i1)), str(order(i0:i1)), &
                    &ttr(:,order(i0:i1)), lr, 1.e-5, loss, fm)
                lsum = lsum + real(loss,dp) * real(i1 - i0 + 1,dp)
                fsum = fsum + real(fm,dp)   * real(i1 - i0 + 1,dp)
            enddo
            if( mod(i, 5) == 0 .or. i == nepoch ) write(*,'(A,I3,A,F7.4,A,F6.3)') '  epoch ', i, ': training loss ', &
                &real(lsum / real(ntr,dp)), ', mode ', real(fsum / real(ntr,dp))
        enddo
        t_train = toc(t0)
        call net%eval_batch(nte, xte, gte, ste, tte, loss, acc)
        write(*,'(A,I0,A,I0,A,ES9.2,A,I0,A,F4.1,A,F4.1,A,I0,A,F6.3,A,F7.4,A,F6.2,A,F6.2,A)') '  toy width ', width, &
            &', epochs ', nepoch, ', lr ', lr, ', batch ', nbatch, ', shifts within ', shift_max, ' px, SNR ', snr, ', ', &
            &ntrain, ' per direction: held-out accuracy ', acc, ', loss ', loss, ' (data ', t_data, ' s, training ', t_train, ' s)'
        call net%kill
        call feats%kill
        call feat%kill
        call img_pad%kill
        call img%kill
        call noise%kill
        call o%kill
        call vol_pad%kill_expanded
        call vol_pad%kill
        call vol%kill
        call dirs%kill
        call symop%kill
        call cline%kill
        deallocate(refs, pft, pft_rot, pft_sh, rmat, xtr, gtr, str, ttr, xte, gte, ste, tte, ctfmat, wk, order, noise_sd, xref)

    contains

        ! a random permutation of 1..n from the tester's generator
        subroutine shuffle( n, perm )
            integer, intent(in)  :: n
            integer, intent(out) :: perm(n)
            integer :: ii, jj, tmp
            do ii = 1,n
                perm(ii) = ii
            enddo
            do ii = n,2,-1
                jj = 1 + int(ran3() * real(ii))
                if( jj > ii ) jj = ii
                tmp      = perm(ii)
                perm(ii) = perm(jj)
                perm(jj) = tmp
            enddo
        end subroutine shuffle

    end subroutine run_toy

    ! One table row per ring count and width: pftsz angles, nks rings, nclasses templates; nthr_team the team of
    ! the multi-threaded measurements, nrep the repetitions averaged after one warm-up (the single-thread step is the
    ! identity check's, timed once); rows to funit and the log. ok_identity: a training step from the same weights
    ! gives the same weights at one thread and at the team. A second table gives per row the operation counts from
    ! the shapes (the blocks' products 2 cout 9 cin 2 npos per block and pass, the readout's class products and
    ! rotation scores; the gates, the pooling, im2col and the softmax are not counted), the arithmetic rates of the
    ! kernels timed alone at one thread (the blocks' products, the class products, the rotation scores) and of the
    ! passes and steps, and the training step's chunks against the team
    module subroutine run_hhcnn_bench( pftsz, nks, widths, nclasses, nthr_team, nrep, funit, ok_identity )
        !$ use omp_lib, only: omp_set_num_threads
        integer, intent(in)  :: pftsz, nks(:), widths(:), nclasses, nthr_team, nrep, funit
        logical, intent(out) :: ok_identity
        real(sp),           allocatable :: x(:,:,:,:), g(:,:), side(:), t(:,:), xr(:,:,:,:)
        character(len=256), allocatable :: rate_rows(:), other_rows(:)
        character(len=*),   parameter   :: HEAD = '# nk width weights | fwd_us blocks_us readout_us bwd_us | '//&
            &'step1_ms stepN_ms steps_per_s_N samples_per_s_N | predN_us_per_ptcl | identity'
        character(len=*),   parameter   :: HEAD_OTHER = '# nk width | forward: im2col gate pool rest | backward: '//&
            &'pool gate col2im rest (rest: the first block''s normalisation, the copies, the readout''s backward)'
        character(len=*),   parameter   :: HEAD_RATES = '# nk width | MFLOP per sample: blocks_fwd blocks_bwd products '//&
            &'rotations; per step: step | GFLOP/s at one thread: blocks_gemm_fwd blocks_gemm_bwd blocks_fwd products '//&
            &'rotations fwd bwd step1; at the team: stepN | step: chunks threads_busy occupancy'
        type(hhcnn)             :: net, net1
        real(sp)                :: loss, fm
        real(dp)                :: rt_fwd, rt_rd, rt_bwd, rt_step1, rt_stepn, rt_predn, us_fwd, us_rd, us_bwd
        real(dp)                :: us_gemm_f, us_gemm_b, us_spec, us_prod, us_rot
        real(dp)                :: f_blk_f, f_blk_b, f_spec, f_prod, f_rot, f_rd_b, f_fwd, f_bwd, f_step
        integer(timer_int_kind) :: t0
        integer                 :: ik, iw, nk, width, ns, i, irep, ic, nch, b, nchunk_step, nbusy, nrow
        logical                 :: l_id
        real(dp)                :: us_k(6)
        integer                 :: ik_k
        ok_identity = .true.
        write(funit,'(A)') HEAD
        write(logfhandle,'(A)') HEAD
        ns = max(BENCH_BATCH, BENCH_NPRED)
        allocate(rate_rows(size(nks) * size(widths)), other_rows(size(nks) * size(widths)))
        nrow = 0
        do ik = 1,size(nks)
            nk = nks(ik)
            allocate(x(pftsz, nk, 2, ns), g(nk, ns), side(ns), t(nclasses, ns), xr(pftsz, nk, 2, nclasses))
            call fill_inputs
            do iw = 1,size(widths)
                width = widths(iw)
                call net%new(pftsz, nk, nclasses, width, 20261110_int64, .true., .false.)
                call net%prepare_work(max(1, nthr_team))
                call net%init_templates(xr, g(:,1))
                ! the single-thread forward pass, the readout alone (idempotent on the last block's maps) and the backward;
                ! one thread outside a region also keeps an OpenMP BLAS on one core
                !$ call omp_set_num_threads(1)
                call net%forward_sample(net%work(1), x(:,:,:,1), g(:,1), side(1))
                t0 = tic()
                do irep = 1,nrep
                    do i = 1,BENCH_NONE
                        call net%forward_sample(net%work(1), x(:,:,:,i), g(:,i), side(i))
                    enddo
                enddo
                rt_fwd = real(toc(t0),dp)
                t0 = tic()
                do irep = 1,nrep
                    do i = 1,BENCH_NONE
                        call net%readout_forward(net%work(1))
                    enddo
                enddo
                rt_rd = real(toc(t0),dp)
                call net%ensure_chunks(1, nch) ! one chunk's gradient buffer for the backward timing
                t0 = tic()
                do irep = 1,nrep
                    do i = 1,BENCH_NONE
                        call net%forward_sample(net%work(1), x(:,:,:,i), g(:,i), side(i))
                        call bwd_one(i)
                    enddo
                enddo
                rt_bwd = real(toc(t0),dp) - rt_fwd
                us_fwd = 1.d6 * rt_fwd / real(nrep * BENCH_NONE,dp)
                us_rd  = 1.d6 * rt_rd  / real(nrep * BENCH_NONE,dp)
                us_bwd = 1.d6 * rt_bwd / real(nrep * BENCH_NONE,dp)
                ! the kernels alone on the last sample's buffers: the blocks' products forward and backward, the
                ! readout's spectrum, its class products; the rotation scores (and the maximum, the softmax) are the remainder
                t0 = tic()
                do irep = 1,nrep
                    do i = 1,BENCH_NONE
                        call blocks_gemm_fwd
                    enddo
                enddo
                us_gemm_f = 1.d6 * real(toc(t0),dp) / real(nrep * BENCH_NONE,dp)
                t0 = tic()
                do irep = 1,nrep
                    do i = 1,BENCH_NONE
                        call blocks_gemm_bwd
                    enddo
                enddo
                us_gemm_b = 1.d6 * real(toc(t0),dp) / real(nrep * BENCH_NONE,dp)
                t0 = tic()
                do irep = 1,nrep
                    do i = 1,BENCH_NONE
                        call net%readout_spectrum(net%work(1))
                    enddo
                enddo
                us_spec = 1.d6 * real(toc(t0),dp) / real(nrep * BENCH_NONE,dp)
                t0 = tic()
                do irep = 1,nrep
                    do i = 1,BENCH_NONE
                        call net%readout_products(net%work(1))
                    enddo
                enddo
                us_prod = 1.d6 * real(toc(t0),dp) / real(nrep * BENCH_NONE,dp)
                us_rot  = us_rd - us_spec - us_prod
                ! the blocks' other kernels alone on the last sample's buffers
                us_k = 0.d0
                do ik_k = 1,size(us_k)
                    t0 = tic()
                    do irep = 1,nrep
                        do i = 1,BENCH_NONE
                            call blocks_other(ik_k)
                        enddo
                    enddo
                    us_k(ik_k) = 1.d6 * real(toc(t0),dp) / real(nrep * BENCH_NONE,dp)
                enddo
                !$ call omp_set_num_threads(nthr_team)
                ! a training step at one thread, then at the team, from the same weights: the identity of the chunked
                ! reduction, and the step times
                call net1%new(pftsz, nk, nclasses, width, 20261110_int64, .true., .false.)
                call net1%prepare_work(max(1, nthr_team))
                call net1%init_templates(xr, g(:,1))
                !$ call omp_set_num_threads(1)
                t0 = tic()
                call net1%train_batch(BENCH_BATCH, x, g, side, t, 1.e-3, 1.e-5, loss, fm)
                rt_step1 = real(toc(t0),dp)
                !$ call omp_set_num_threads(nthr_team)
                call net%copy_weights_from(net1)
                call net1%new(pftsz, nk, nclasses, width, 20261110_int64, .true., .false.)
                call net1%prepare_work(max(1, nthr_team))
                call net1%init_templates(xr, g(:,1))
                call net1%train_batch(BENCH_BATCH, x, g, side, t, 1.e-3, 1.e-5, loss, fm)
                l_id = net1%weights_identical(net)
                if( .not. l_id ) ok_identity = .false.
                t0 = tic()
                do irep = 1,nrep
                    call net1%train_batch(BENCH_BATCH, x, g, side, t, 1.e-3, 1.e-5, loss, fm)
                enddo
                rt_stepn = real(toc(t0),dp) / real(nrep,dp)
                ! the team's prediction throughput
                t0 = tic()
                do irep = 1,nrep
                    !$omp parallel do default(shared) private(i,ic) schedule(static) proc_bind(close)
                    do i = 1,BENCH_NPRED
                        ic = 1
                        !$ ic = omp_get_thread_num() + 1
                        call net1%forward_sample(net1%work(ic), x(:,:,:,i), g(:,i), side(i))
                    enddo
                    !$omp end parallel do
                enddo
                rt_predn = real(toc(t0),dp) / real(nrep * BENCH_NPRED,dp)
                call write_row
                call count_flops
                call rate_row
                call other_row
                call net%kill
                call net1%kill
            enddo
            deallocate(x, g, side, t, xr)
        enddo
        write(funit,'(A)') ''
        write(funit,'(A)') '*** ARITHMETIC RATES (operations counted from the shapes) ***'
        write(funit,'(A)') HEAD_RATES
        write(logfhandle,'(A)') HEAD_RATES
        do i = 1,nrow
            write(funit,'(A)') trim(rate_rows(i))
            write(logfhandle,'(A)') trim(rate_rows(i))
        enddo
        write(funit,'(A)') ''
        write(funit,'(A)') '*** THE BLOCKS'' OTHER KERNELS (us per sample at one thread, all blocks) ***'
        write(funit,'(A)') HEAD_OTHER
        write(logfhandle,'(A)') HEAD_OTHER
        do i = 1,nrow
            write(funit,'(A)') trim(other_rows(i))
            write(logfhandle,'(A)') trim(other_rows(i))
        enddo
        flush(funit)
        deallocate(rate_rows, other_rows)

    contains

        subroutine fill_inputs
            integer :: ii, p, k, part, c
            do ii = 1,ns
                do part = 1,2
                    do k = 1,nk
                        do p = 1,pftsz
                            x(p,k,part,ii) = gasdev()
                        enddo
                    enddo
                enddo
                g(:,ii)  = 0.5 + 0.5 * ran3()
                side(ii) = 0.
                do c = 1,nclasses
                    t(c,ii) = ran3()
                enddo
                t(:,ii) = t(:,ii) / sum(t(:,ii))
            enddo
            do c = 1,nclasses
                xr(:,:,:,c) = x(:,:,:,1 + mod(c-1, ns))
            enddo
        end subroutine fill_inputs

        subroutine bwd_one( ii )
            integer, intent(in) :: ii
            real(dp) :: l
            call net%zero_grad(net%gchunk(1))
            call net%backward_sample(net%work(1), t(:,ii), net%gchunk(1), l, 1)
        end subroutine bwd_one

        ! the blocks' forward products of the sample in net's first workspace, as forward_sample computes them (blocks 2
        ! and 3 tile by tile)
        subroutine blocks_gemm_fwd
            integer :: bb, cin, cout, npos, nq, q0
            do bb = 1,CNN_NBLK
                cin  = net%conv(bb)%cin
                cout = net%conv(bb)%cout
                npos = net%conv(bb)%npos
                if( bb == 1 )then
                    call gemm_nn(cout, 2*npos, 9*cin, net%conv(bb)%w, cout, net%work(1)%blk(bb)%col, 9*cin, &
                        &net%work(1)%blk(bb)%pre, cout, 0.0)
                else
                    do q0 = 1,2*npos,size(net%work(1)%blk(bb)%col,2)
                        nq = min(size(net%work(1)%blk(bb)%col,2), 2*npos - q0 + 1)
                        call gemm_nn(cout, nq, 9*cin, net%conv(bb)%w, cout, net%work(1)%blk(bb)%col, 9*cin, &
                            &net%work(1)%blk(bb)%pre, cout, 0.0)
                    enddo
                endif
            enddo
        end subroutine blocks_gemm_fwd

        ! one of the blocks' other kernels over all blocks, as forward_sample and backward_sample call them: 1 im2col,
        ! 2 the gate's forward, 3 the pooling, 4 the pooling's backward, 5 the gate's backward, 6 col2im
        subroutine blocks_other( which )
            integer, intent(in) :: which
            integer :: bb, cin, cout, nkin, nkout
            do bb = 1,CNN_NBLK
                cin   = net%conv(bb)%cin
                cout  = net%conv(bb)%cout
                nkin  = net%conv(bb)%nkin
                nkout = net%conv(bb)%nkout
                select case(which)
                    case(1)
                        if( bb == 1 )then
                            call im2col(1, pftsz, nkin, x(:,:,:,BENCH_NONE), .true., net%work(1)%blk(1)%col)
                        else
                            call im2col_cols(cin, 3, pftsz, nkin, net%work(1)%blk(bb-1)%pooled, .true., 1, &
                                &size(net%work(1)%blk(bb)%col,2), net%work(1)%blk(bb)%col)
                        endif
                    case(2)
                        call gate_forward(cout, pftsz, nkin, net%conv(bb)%b, net%work(1)%blk(bb)%pre, net%work(1)%blk(bb)%gated)
                    case(3)
                        call pool_forward(cout, pftsz, nkin, nkout, net%work(1)%blk(bb)%gated, net%work(1)%blk(bb)%pooled)
                    case(4)
                        call pool_backward(cout, pftsz, nkin, nkout, net%work(1)%blk(bb)%dpooled, net%work(1)%blk(bb)%dgated)
                    case(5)
                        call gate_backward(cout, pftsz, nkin, net%conv(bb)%b, net%work(1)%blk(bb)%pre, &
                            &net%work(1)%blk(bb)%dgated, net%work(1)%blk(bb)%dpre, net%gchunk(1)%blk(bb)%db)
                    case(6)
                        if( bb > 1 ) call col2im_cols(cin, 3, pftsz, nkin, net%work(1)%blk(bb)%dcol, .true., 1, &
                            &size(net%work(1)%blk(bb)%dcol,2), net%work(1)%blk(bb-1)%dpooled)
                end select
            enddo
        end subroutine blocks_other

        ! the blocks' other kernels' row: each kernel, and the remainders of the blocks' forward and backward
        ! (normalisation, copies, the readout's backward)
        subroutine other_row
            character(len=256) :: line
            write(line,'(I4,1X,I5,A,4(1X,F8.1),A,4(1X,F8.1))') nk, width, ' |', us_k(1), us_k(2), us_k(3), &
                &(us_fwd - us_rd - us_gemm_f) - us_k(1) - us_k(2) - us_k(3), ' |', us_k(4), us_k(5), us_k(6), &
                &(us_bwd - us_gemm_b) - us_k(4) - us_k(5) - us_k(6)
            other_rows(nrow) = line
        end subroutine other_row

        ! the blocks' backward products (the weights' gradient, and the input's except in the first block), as
        ! backward_sample computes them, into the first chunk's buffer
        subroutine blocks_gemm_bwd
            integer :: bb, cin, cout, npos, nq, q0
            do bb = 1,CNN_NBLK
                cin  = net%conv(bb)%cin
                cout = net%conv(bb)%cout
                npos = net%conv(bb)%npos
                if( bb == 1 )then
                    call gemm_nt_acc(cout, 9*cin, 2*npos, net%work(1)%blk(bb)%dpre, cout, net%work(1)%blk(bb)%col, 9*cin, &
                        &net%gchunk(1)%blk(bb)%dw, cout)
                else
                    do q0 = 1,2*npos,size(net%work(1)%blk(bb)%col,2)
                        nq = min(size(net%work(1)%blk(bb)%col,2), 2*npos - q0 + 1)
                        call gemm_nt_acc(cout, 9*cin, nq, net%work(1)%blk(bb)%dpre, cout, net%work(1)%blk(bb)%col, 9*cin, &
                            &net%gchunk(1)%blk(bb)%dw, cout)
                        call gemm_tn(9*cin, nq, cout, net%conv(bb)%w, cout, net%work(1)%blk(bb)%dpre, cout, &
                            &net%work(1)%blk(bb)%dcol, 9*cin)
                    enddo
                endif
            enddo
        end subroutine blocks_gemm_bwd

        ! the operation counts per sample (and per step) from the shapes
        subroutine count_flops
            real(dp) :: f_one, nterm
            integer  :: nkout_last
            f_blk_f = 0.d0
            f_blk_b = 0.d0
            do b = 1,CNN_NBLK
                f_one   = 2.d0 * real(net%conv(b)%cout,dp) * 9.d0 * real(net%conv(b)%cin,dp) * 2.d0 * real(net%conv(b)%npos,dp)
                f_blk_f = f_blk_f + f_one
                f_blk_b = f_blk_b + merge(2.d0, 1.d0, b > 1) * f_one
            enddo
            nkout_last = net%conv(CNN_NBLK)%nkout
            ! the readout map (2 parts, CNN_NREAD channels from cout at every angle and ring) and its spectrum
            f_spec = 2.d0 * 2.d0 * real(CNN_NREAD,dp) * real(net%rd%cout,dp) * real(pftsz,dp) * real(nkout_last,dp) + &
                &4.d0 * real((CNN_MREAD + 1) * net%rd%kread * CNN_NREAD,dp) * real(pftsz,dp)
            ! the readout's matrix products: per order the spectrum's four columns against the templates (forward),
            ! as much again in the backward per sample and once more per sample in the templates' gradient over the
            ! batch; the rotation basis against the map's and the reflection's coefficients
            nterm  = real((CNN_MREAD + 1) * 2 * CNN_NREAD * net%rd%kread,dp) * real(nclasses,dp)
            f_prod = 2.d0 * 4.d0 * nterm
            f_rot  = 2.d0 * real(net%nrots,dp) * real(CNN_NQ,dp) * 2.d0 * real(nclasses,dp)
            f_rd_b = f_prod + f_spec
            f_fwd  = f_blk_f + f_spec + f_prod + f_rot
            f_bwd  = f_blk_b + f_rd_b
            f_step = real(BENCH_BATCH,dp) * (f_fwd + f_bwd + f_prod) ! the templates' gradient over the batch
            nchunk_step = (BENCH_BATCH + chunk_size(BENCH_BATCH) - 1) / chunk_size(BENCH_BATCH)
            nbusy       = min(nchunk_step, max(1, nthr_team))
        end subroutine count_flops

        subroutine rate_row
            character(len=256) :: line
            real(dp)           :: occ
            occ = real(nchunk_step,dp) / real(max(1, nthr_team) * ((nchunk_step + max(1, nthr_team) - 1) / max(1, nthr_team)),dp)
            write(line,'(I4,1X,I5,A,4(1X,F8.2),1X,F9.1,A,8(1X,F7.2),A,1X,F7.2,A,2(1X,I5),1X,F5.2)') nk, width, ' |', &
                &1.d-6 * f_blk_f, 1.d-6 * f_blk_b, 1.d-6 * f_prod, 1.d-6 * f_rot, 1.d-6 * f_step, ' |', &
                &gflops(f_blk_f, us_gemm_f), gflops(f_blk_b, us_gemm_b), gflops(f_blk_f, us_fwd - us_rd), &
                &gflops(f_prod, us_prod), gflops(f_rot, us_rot), gflops(f_fwd, us_fwd), gflops(f_bwd, us_bwd), &
                &gflops(f_step, 1.d6 * rt_step1), ' |', gflops(f_step, 1.d6 * rt_stepn), ' |', nchunk_step, nbusy, occ
            nrow = nrow + 1
            rate_rows(nrow) = line
        end subroutine rate_row

        ! GFLOP/s of f operations in us microseconds
        real(dp) function gflops( f, us )
            real(dp), intent(in) :: f, us
            gflops = 0.d0
            if( us > 0.d0 ) gflops = 1.d-3 * f / us
        end function gflops

        subroutine write_row
            character(len=256) :: line
            write(line,'(I4,1X,I5,1X,I9,A,4(1X,F9.1),A,2(1X,F9.2),2(1X,F10.1),A,1X,F9.1,A,1X,L1)') nk, width, &
                &net1%get_nweights(), ' |', us_fwd, us_fwd - us_rd, us_rd, us_bwd, ' |', 1.d3 * rt_step1, 1.d3 * rt_stepn, &
                &1.d0 / rt_stepn, real(BENCH_BATCH,dp) / rt_stepn, ' |', 1.d6 * rt_predn, ' |', l_id
            write(funit,'(A)') trim(line)
            write(logfhandle,'(A)') trim(line)
            flush(funit)
            flush(logfhandle)
        end subroutine write_row

    end subroutine run_hhcnn_bench

end submodule simple_hhcnn_tester
