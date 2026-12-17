!@descr: unit tests of simple_pose_student: the network classifies the mirror pairs, the cone on the folded sphere (a direction and its mirror partner one class) caps at the dense search's marker, the model file round trip is exact, the weights are the header's network wherever the model lies, the threshold and wide bands survive the round trip
submodule (simple_pose_student) simple_pose_student_tester
use simple_test_utils
use simple_syslib,      only: simple_mkdir, simple_rename, simple_chdir
use simple_rnd,         only: gasdev, ran3
use simple_polar_feats, only: polar_feats
use simple_fileio,      only: fopen, fclose
implicit none

integer, parameter :: PFTSZ = 12, KFROMTO(2) = [2, 9], NK = 8, BOX = 32, NSPACE = 100, WIDTH = 2
real,    parameter :: SMPD  = 1.0, MSKDIAM = 24., LP = 4.

contains

    module subroutine run_all_pose_student_tests()
        write(*,'(A)') '**** running all pose_student tests ****'
        call test_pairs()
        call test_cone()
        call test_radial_students()
        call test_file_roundtrip()
        call test_weights_contract()
        call test_threshold_roundtrip()
        call test_wide_band()
        call test_physical_row_audit()
    end subroutine run_all_pose_student_tests

    !> the physical teacher's audit: rows of losses at a physical temperature give the training's targets within the
    !! rounding bound, read at that temperature; the same rows read at half or twice it (a tempered teacher) exceed it;
    !! invalid entries carry no mass
    subroutine test_physical_row_audit()
        integer,  parameter :: N        = 500, NROWS = 20
        real(sp), parameter :: TEMPS(3) = [50., 800., 3000.]
        real(sp) :: dists(N), t(N)
        real(dp) :: dev(2), dev_lo(2), dev_hi(2), worst
        integer  :: irow, i, it
        write(*,'(A)') 'test_physical_row_audit'
        call set_fixed_seed(20261117)
        worst = 0.d0
        do it = 1,size(TEMPS)
            do irow = 1,NROWS
                ! losses spread over 20 / T: the posterior holds a few to a few hundred directions at any temperature
                do i = 1,N
                    dists(i) = 0.4 + (20. / TEMPS(it)) * ran3()
                enddo
                ! a few invalid entries, as a row whose references were not scored
                dists(1 + mod(13*irow, N)) = huge(1.)
                dists(1 + mod(17*irow, N)) = 0.2 * huge(1.)
                call physical_row_audit(N, dists, TEMPS(it), TEMPS(it), dev)
                worst = max(worst, dev(2))
                call physical_row_audit(N, dists, 0.5 * TEMPS(it), TEMPS(it), dev_lo)
                call physical_row_audit(N, dists, 2.0 * TEMPS(it), TEMPS(it), dev_hi)
                call assert_true(dev_lo(2) > 1.d0 .and. dev_hi(2) > 1.d0, 'a row read at another temperature exceeds the bound')
                call polar_student_targets(N, dists, TEMPS(it), t)
                call assert_true(t(1 + mod(13*irow, N)) == 0. .and. t(1 + mod(17*irow, N)) == 0., 'invalid entries carry no mass')
            enddo
        enddo
        call assert_true(worst <= 1.d0, 'rows read at the physical temperature lie within the rounding bound')
        write(*,'(A,ES10.3)') '   largest deviation over its bound at the physical temperature: ', worst
    end subroutine test_physical_row_audit

    !> a student of the tiny geometry with random positive shell weights (kfromto and box for a wider band)
    subroutine make_student( student, seed, kf, box_here )
        type(pose_student), intent(inout) :: student
        integer(int64),     intent(in)    :: seed
        integer, optional,  intent(in)    :: kf(2), box_here
        real(sp), allocatable :: wk(:,:)
        integer :: k, kf_here(2), b
        kf_here = KFROMTO
        b       = BOX
        if( present(kf) ) kf_here = kf
        if( present(box_here) ) b = box_here
        allocate(wk(kf_here(1):kf_here(2),2))
        do k = kf_here(1),kf_here(2)
            wk(k,1) = 0.5 + ran3()
            wk(k,2) = 0.5 + ran3()
        enddo
        call student%new(PFTSZ, kf_here, b, b, SMPD, MSKDIAM, 'c1', NSPACE, LP, wk, .false., WIDTH, seed)
        deallocate(wk)
    end subroutine make_student

    !> a random half-ring tensor of nk rings and its ring-averaged CTF squared
    subroutine random_tensor( nk_here, x, ctf2 )
        integer,  intent(in)  :: nk_here
        real(sp), intent(out) :: x(PFTSZ, nk_here, 2), ctf2(nk_here)
        integer :: p, k, part
        do part = 1,2
            do k = 1,nk_here
                do p = 1,PFTSZ
                    x(p,k,part) = gasdev()
                enddo
            enddo
        enddo
        ctf2 = 1.
    end subroutine random_tensor

    !> the readout's templates from random reprojections, so that networks of different seeds predict differently
    subroutine random_readout( student, nk_here )
        type(pose_student), intent(inout) :: student
        integer,            intent(in)    :: nk_here
        real(sp), allocatable :: xrefs(:,:,:,:)
        real(sp) :: ctf2(nk_here)
        integer  :: i
        allocate(xrefs(PFTSZ, nk_here, 2, NSPACE))
        do i = 1,NSPACE
            call random_tensor(nk_here, xrefs(:,:,:,i), ctf2)
        enddo
        call student%init_readout(xrefs)
        deallocate(xrefs)
    end subroutine random_readout

    !> the posterior a student gives a tensor
    subroutine posterior( student, nk_here, x, ctf2, prob )
        type(pose_student), intent(inout) :: student
        integer,            intent(in)    :: nk_here
        real(sp),           intent(in)    :: x(PFTSZ, nk_here, 2), ctf2(nk_here)
        real(sp),           intent(out)   :: prob(NSPACE)
        call student%prepare_predict(1)
        call student%predict_tensor(1, x, ctf2, 0., prob)
    end subroutine posterior

    !> The network classifies the grid's mirror pairs: a prediction puts all of its mass on the pairs' unmirrored
    !! directions (the spiral's first half), none on their mirrors, which the search tests
    subroutine test_pairs()
        type(pose_student) :: student
        real(sp)           :: x(PFTSZ, NK, 2), ctf2(NK), prob(NSPACE)
        integer            :: p, k, part, i
        logical            :: l_halves
        write(*,'(A)') 'test_pairs'
        call make_student(student, 20261109_int64)
        do part = 1,2
            do k = 1,NK
                do p = 1,PFTSZ
                    x(p,k,part) = gasdev()
                enddo
            enddo
        enddo
        ctf2 = 1.
        call student%prepare_predict(1)
        call student%predict_tensor(1, x, ctf2, 0., prob)
        call assert_real(1., sum(prob), 1.e-5, 'the posterior over the grid sums to one')
        call assert_true(all(prob(NSPACE/2+1:) == 0.), 'the mirrored half of the grid carries no mass')
        call assert_true(all(prob(1:NSPACE/2) > 0.), 'every pair''s unmirrored direction carries its class''s mass')
        l_halves = .true.
        do i = 1,NSPACE/2
            if( student%mirror_of(i) <= NSPACE/2 ) l_halves = .false.
        enddo
        call assert_true(l_halves, 'each class is one direction of the first half and its mirror in the second')
        call student%kill
    end subroutine test_pairs

    !> The cone on the folded sphere: a flat posterior folds to every mirror pair, its radius spanning the
    !! folded sphere; a peaked one gives the mode alone at full confidence and zero radius; two neighbours give a cone
    !! of two whose radius is their angle on the folded sphere; a direction and its mirror partner are one class, the
    !! heavier partner named, with the full mass and zero radius
    subroutine test_cone()
        type(pose_student) :: student
        type(student_pred) :: pred
        real(sp)           :: prob(NSPACE), euls(3), ang
        integer            :: j, m7, m30
        write(*,'(A)') 'test_cone'
        call make_student(student, 20261113_int64)
        m7  = student%mirror_of(7)
        m30 = student%mirror_of(30)
        call assert_true(m7 /= 7 .and. student%mirror_of(m7) == 7, 'the mirror partner is an involution')
        call assert_int(min(7, m7), student%fold_index(7), 'the folded class is the smaller index of the pair')
        call assert_int(student%fold_index(7), student%fold_index(m7), 'shared by both partners')
        prob = 1. / real(NSPACE)
        call student%cone_of(prob, pred)
        call assert_int(NSPACE / 2, pred%k99, 'a flat posterior needs every folded pair')
        call assert_int(min(NSPACE / 2, KMAX_STUDENT), pred%ncone, 'and the cone is the cap or every pair')
        call assert_true(pred%radius > 45., 'with a radius spanning the folded sphere')
        prob    = 0.0001
        prob(7) = 1. - 0.0001 * real(NSPACE - 1)
        call student%cone_of(prob, pred)
        call assert_int(7, pred%mode, 'the mode of a peaked posterior')
        call assert_int(1, pred%k99, 'one folded direction holds 99%')
        call assert_int(1, pred%ncone, 'the cone is the mode alone')
        call assert_true(pred%conf >= 0.99, 'at full confidence')
        call assert_real(0., pred%radius, 0., 'with zero radius')
        prob     = 0.
        prob(7)  = 0.6
        prob(30) = 0.4
        call student%cone_of(prob, pred)
        call assert_int(2, pred%ncone, 'two directions sharing the mass give a cone of two')
        call assert_true(pred%cone(1) == 7 .and. pred%cone(2) == 30, 'ordered by mass')
        euls = student%grid_euler(7)
        ang  = min(student%angle_between(30, euls), student%angle_between(m30, euls))
        call assert_real(ang, pred%radius, 1.e-4, 'whose radius is their angle on the folded sphere')
        do j = 3,KMAX_STUDENT
            if( pred%cone(j) /= 0 ) call assert_true(.false., 'the cone beyond its size is empty')
        enddo
        prob     = 0.
        prob(7)  = 0.4
        prob(m7) = 0.6
        call student%cone_of(prob, pred)
        call assert_int(1, pred%k99, 'a direction and its mirror partner are one folded class')
        call assert_int(m7, pred%mode, 'named by the heavier partner')
        call assert_real(1., pred%conf, 1.e-6, 'holding their summed mass')
        call assert_real(0., pred%radius, 0., 'at zero radius')
        call student%kill
    end subroutine test_cone

    subroutine test_radial_students()
        use simple_ori, only: ori
        integer,             parameter   :: n=12, ns=24
        character(len=6),    parameter   :: designs(2) = ['radial','volume']
        class(pose_student), allocatable :: model, loaded
        type(string)       :: cwd_saved, root, fname
        type(ori)          :: equiv
        real(sp)           :: euls(3)
        type(student_pred) :: pred, adaptive
        real(sp)           :: refs(PFTSZ,NK,3,ns), x(PFTSZ,NK,3,n), wk(NK,2), ctf2(NK,n), side(n), temp(n)
        real(sp)           :: losses(ns,n), before(ns,2), trained(ns,2), after(ns), back(ns)
        logical            :: held(n)
        integer            :: i,j,k,p,arm,nfail
        allocate(model,loaded)
        nfail = tests_failed
        call enter_fixture('radial_pose_student',cwd_saved,root)
        fname = 'model.txt'
        wk = 1.
        ctf2 = 1.
        side = 0.
        temp = 2.
        held = .false.
        held(n-1:n) = .true.
        do j=1,ns
            do k=1,NK
                do p=1,PFTSZ
                    refs(p,k,:,j) = [cos(0.1*j+k*0.3*p),sin(0.2*j*p-k*0.7),1.]
                enddo
            enddo
        enddo
        do i=1,n
            x(:,:,:,i) = refs(:,:,:,i)
            do j=1,ns
                losses(j,i) = abs(real(i-j))
            enddo
        enddo
        do arm=1,2
            call model%new(PFTSZ,KFROMTO,BOX,BOX,SMPD,MSKDIAM,'c2',ns,LP,wk,.true.,WIDTH,61_int64,designs(arm))
            call model%symop%apply(model%grid_euler(5),2,euls)
            call equiv%new_ori(.false.)
            call equiv%set_euler(euls)
            call assert_int(5,model%grid_closest(equiv),'the same reference pair is found outside the asymmetric unit')
            call equiv%kill
            call model%init_readout(refs)
            call model%prepare_predict(1)
            call model%predict_tensor(1,x(:,:,:,1),ctf2(:,1),0.,before(:,arm))
            call model%train(n,x,ctf2,side,losses,temp,held,1.,0.25,2,2,1,-1)
            call model%predict_tensor(1,x(:,:,:,1),ctf2(:,1),0.,after)
            call assert_true(maxval(abs(after-before(:,arm))) > 1.e-6,'training changes the '//designs(arm)//' posterior')
            trained(:,arm) = after
            call model%write(fname)
            call loaded%read(fname)
            call loaded%prepare_predict(1)
            call loaded%predict_tensor(1,x(:,:,:,1),ctf2(:,1),0.,back)
            call assert_true(all(after == back),'the trained '//designs(arm)//' posterior survives a model round trip')
            call loaded%cone_of(back,adaptive)
            call loaded%cone_of(back,pred,3)
            call assert_true(adaptive%conf == pred%conf .and. adaptive%radius == pred%radius, &
                &'the fixed search budget preserves the calibrated route')
            call assert_int(3,pred%ncone,'fixed search evaluates three folded pairs')
            do j=1,3
                k = maxloc(back,dim=1)
                call assert_int(k,pred%cone(j),'fixed shortlist follows descending pair mass')
                back(k) = -1.
            enddo
            call model%kill
            call loaded%kill
        enddo
        call assert_true(any(trained(:,1) /= trained(:,2)), 'independent and shared templates learn different posteriors')
        call assert_true(all(before(:,1) == before(:,2)), 'radial control and volume start with identical logits and templates')
        call leave_fixture(cwd_saved,root,nfail)
    end subroutine test_radial_students

    !> The model file: the header and the weights written and read back give the same geometry, grid, weights
    !! and, bit for bit, the same prediction
    subroutine test_file_roundtrip()
        real(sp), allocatable :: wk0(:,:), wk1(:,:)
        type(pose_student) :: student, back
        type(polar_feats)  :: feats
        type(polar_feat)   :: feat
        type(string)       :: cwd_saved, fixture_root, fname
        complex(sp)        :: pft(PFTSZ, KFROMTO(1):KFROMTO(2))
        real(sp)           :: ctfmat(PFTSZ, KFROMTO(1):KFROMTO(2)), prob0(NSPACE), prob1(NSPACE)
        integer            :: nfail0, p, k, kf(2)
        write(*,'(A)') 'test_file_roundtrip'
        nfail0 = tests_failed
        call enter_fixture('pose_student_file', cwd_saved, fixture_root)
        call make_student(student, 20261114_int64)
        fname = 'student.txt'
        call student%write(fname)
        call back%read(fname)
        call assert_int(student%get_nspace(), back%get_nspace(), 'the grid size travels')
        call assert_int(student%get_pftsz(), back%get_pftsz(), 'the half ring travels')
        kf = back%get_kfromto()
        call assert_true(all(kf == KFROMTO), 'the band travels')
        call assert_real(student%get_lp(), back%get_lp(), 0., 'the low-pass travels')
        call assert_int(student%get_box(), back%get_box(), 'the box travels')
        call assert_true(student%get_with_ctf() .eqv. back%get_with_ctf(), 'the CTF treatment travels')
        call student%get_weights(wk0)
        call back%get_weights(wk1)
        call assert_true(all(wk0 == wk1), 'the shell weights travel bit for bit')
        ! the same prediction on a random ring
        do k = KFROMTO(1),KFROMTO(2)
            do p = 1,PFTSZ
                pft(p,k) = cmplx(gasdev(), gasdev())
            enddo
        enddo
        ctfmat = 1.
        call feats%new(PFTSZ, KFROMTO, BOX, wk0)
        call feats%build_from_pft(pft, ctfmat, .true., feat)
        call student%prepare_predict(1)
        call back%prepare_predict(1)
        call student%predict_feat(1, feat, prob0)
        call back%predict_feat(1, feat, prob1)
        call assert_true(all(prob0 == prob1), 'the read model predicts as the written one, bit for bit')
        call assert_real(1., sum(prob0), 1.e-4, 'the posterior sums to one')
        call fname%kill
        call leave_fixture(cwd_saved, fixture_root, nfail0)
        call feats%kill
        call feat%kill
        call student%kill
        call back%kill
        deallocate(wk0, wk1)
    end subroutine test_file_roundtrip

    !> The weights resolve in the header's directory, never the working directory: two model directories with the
    !! same default names and a foreign network of that name in the working directory, a relocated model (the core's
    !! own checks of the weights' name and network are in simple_polar_student_tester)
    subroutine test_weights_contract()
        type(pose_student) :: sa, sb, sf, back
        type(string)       :: cwd_saved, fixture_root
        real(sp)           :: x(PFTSZ, NK, 2), ctf2(NK), pa(NSPACE), pb(NSPACE), pf(NSPACE), p1(NSPACE)
        integer            :: nfail0, funit, io_stat, status
        character(len=256) :: line
        write(*,'(A)') 'test_weights_contract'
        nfail0 = tests_failed
        call enter_fixture('pose_student_weights', cwd_saved, fixture_root)
        call random_tensor(NK, x, ctf2)
        call make_student(sa, 20261121_int64)
        call make_student(sb, 20261122_int64)
        call make_student(sf, 20261123_int64)
        call random_readout(sa, NK)
        call random_readout(sb, NK)
        call random_readout(sf, NK)
        call posterior(sa, NK, x, ctf2, pa)
        call posterior(sb, NK, x, ctf2, pb)
        call posterior(sf, NK, x, ctf2, pf)
        call assert_true(any(pa /= pb) .and. any(pa /= pf), 'the three networks predict differently')
        call simple_mkdir(string('dirA'))
        call simple_mkdir(string('dirB'))
        ! each model written in its own directory under the default names, a foreign student_weights.bin in the
        ! working directory the models are read from
        call simple_chdir(string('dirA'), status)
        call sa%write(string('student.txt'))
        call simple_chdir(string('..'), status)
        call simple_chdir(string('dirB'), status)
        call sb%write(string('student.txt'))
        call simple_chdir(string('..'), status)
        call sf%write(string('student.txt'))
        call fopen(funit, string('dirA/student.txt'), status='old', action='read', iostat=io_stat)
        do
            read(funit,'(A)',iostat=io_stat) line
            if( io_stat /= 0 ) exit
            if( index(line, 'weights_file=') == 1 ) call assert_char('weights_file=student_weights.bin', trim(line), &
                &'the header names its weights by the file name alone')
        enddo
        call fclose(funit)
        call back%read(string('dirA/student.txt'))
        call posterior(back, NK, x, ctf2, p1)
        call assert_true(all(p1 == pa), 'model A loads its own network beside a foreign one of the same name in the working directory')
        call back%read(string('dirB/student.txt'))
        call posterior(back, NK, x, ctf2, p1)
        call assert_true(all(p1 == pb), 'model B, with the same default names, loads its own network')
        call simple_rename(string('dirA'), string('dirC'))
        call back%read(string('dirC/student.txt'))
        call posterior(back, NK, x, ctf2, p1)
        call assert_true(all(p1 == pa), 'the relocated model loads its own network')
        call leave_fixture(cwd_saved, fixture_root, nfail0)
        call sa%kill
        call sb%kill
        call sf%kill
        call back%kill
    end subroutine test_weights_contract

    !> The confidence threshold survives the model file bit for bit, so that the population at or above it is the
    !! calibrated one after a reload: values the five-decimal form would merge or split, next to its boundary
    subroutine test_threshold_roundtrip()
        real(sp), parameter :: THRESHOLDS(4) = [0.990005, 0.9900049, 0.9999999, 0.31415927]
        type(pose_student) :: student, back
        type(string)       :: cwd_saved, fixture_root
        real(sp)           :: conf(5), t0, t1, cf, hs, hr
        integer            :: nfail0, it
        write(*,'(A)') 'test_threshold_roundtrip'
        nfail0 = tests_failed
        call enter_fixture('pose_student_threshold', cwd_saved, fixture_root)
        call make_student(student, 20261124_int64)
        do it = 1,size(THRESHOLDS)
            t0 = THRESHOLDS(it)
            conf = [nearest(t0, -1.), t0, nearest(t0, 1.), 0.99, 0.99001]
            call student%set_threshold(t0, 0.95, 0.5, 1.)
            call student%write(string('student.txt'))
            call back%read(string('student.txt'))
            call back%get_threshold(t1, cf, hs, hr)
            call assert_true(transfer(t0, 0) == transfer(t1, 0), 'the threshold reads back bit for bit')
            call assert_int(count(conf >= t0), count(conf >= t1), 'the population at or above it is the calibrated one')
            call back%kill
        enddo
        call leave_fixture(cwd_saved, fixture_root, nfail0)
        call student%kill
    end subroutine test_threshold_roundtrip

    !> Models of 227 and 228 shells, either side of the header's former 4,096-character line, read back exactly:
    !! the shell weights bit for bit and the same prediction
    subroutine test_wide_band()
        integer,  parameter   :: KLO = 2, NSHELLS(2) = [227, 228], BOX_WIDE = 512
        real(sp), allocatable :: x(:,:,:), ctf2(:), wk0(:,:), wk1(:,:)
        type(pose_student) :: student, back
        type(string)       :: cwd_saved, fixture_root
        real(sp)           :: p0(NSPACE), p1(NSPACE)
        integer            :: nfail0, is, kf(2), nk_here
        write(*,'(A)') 'test_wide_band'
        nfail0 = tests_failed
        call enter_fixture('pose_student_wide', cwd_saved, fixture_root)
        do is = 1,size(NSHELLS)
            kf      = [KLO, KLO + NSHELLS(is) - 1]
            nk_here = NSHELLS(is)
            call make_student(student, 20261125_int64, kf, BOX_WIDE)
            call random_readout(student, nk_here)
            allocate(x(PFTSZ, nk_here, 2), ctf2(nk_here))
            call random_tensor(nk_here, x, ctf2)
            call student%write(string('student.txt'))
            call back%read(string('student.txt'))
            call student%get_weights(wk0)
            call back%get_weights(wk1)
            call assert_true(all(wk0 == wk1), 'the shell weights of a wide band read back bit for bit')
            call posterior(student, nk_here, x, ctf2, p0)
            call posterior(back, nk_here, x, ctf2, p1)
            call assert_true(all(p0 == p1), 'the wide-band model reloads to the same prediction')
            call assert_true(maxval(p0) > 2. * minval(p0, mask=p0 > 0.), 'a prediction that tells the classes apart')
            call student%kill
            call back%kill
            deallocate(x, ctf2, wk0, wk1)
        enddo
        call leave_fixture(cwd_saved, fixture_root, nfail0)
    end subroutine test_wide_band

end submodule simple_pose_student_tester
