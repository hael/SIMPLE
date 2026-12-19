!@descr: unit tests of the PCG reconstructor's batch walk and accumulators (simple_reconstructor)
! The walk's prepared records are the base plane-value expression's words at any team and its locations plane_loc's
! (controls: another association, a rotation row one spacing off). Its right-hand side and density are the full-lattice
! accumulation's words in every kept row, in its order (rows, then samples ascending, a wrapping window in its place), for
! every range count and geometry, chunk cut, point group and team, at the edges and through a raw artifact (controls: the
! base's three-pass order, a range layer left out, the batch in reverse); end_accum's shell sums are team-independent.
submodule (simple_reconstructor) simple_reconstructor_tester
use, intrinsic :: iso_fortran_env, only: int32
use simple_test_utils
implicit none

integer,  parameter   :: TW_BOXES(2) = [16, 32]
integer,  parameter   :: TW_NP       = 20 ! particles: chunks cut at several places
integer,  parameter   :: TW_ZERO     = 5  ! a particle of weight zero: its samples are empty
integer,  parameter   :: TW_CUT      = 7  ! the batch given in two calls
! the lattice's operators against the walk of every operator, relative rms of the sums and of the weights
real(dp), parameter   :: LATOPS_TOL_B = 1.6d-4, LATOPS_TOL_D = 2.4d-5
! the teams the word-for-word identities run at, set by the entry: one thread and a team of three in the gate,
! every team of one to four in the library suite, which also walks box 32 without a transfer function
integer,  parameter   :: TW_TEAMS_GATE(2) = [1, 3], TW_TEAMS_LIB(4) = [1, 2, 3, 4]
integer,  allocatable :: tw_teams(:)
logical :: tw_box32_noctf = .false.
character(len=2), parameter :: TW_PGRPS(2) = ['c1', 'd2']
integer,          parameter :: TW_SEED     = 4711
real,             parameter :: TW_SMPD     = 2.0

contains

    ! Compare the actual transform paths on asymmetric, fixed-seed inputs at a non-power-of-two size.
    module subroutine test_rec_device_operators(device)
        use simple_pcg_workspace, only: pcg_step_norms
        class(rec_device), intent(inout) :: device
        integer,              parameter   :: N = 18, M = OSMPL_PAD_FAC*N
        real,                 parameter   :: TOL = 2.e-5
        class(reconstructor), allocatable :: op
        type(pcg_step_norms) :: step
        complex              :: packed(M/2+1,M,M)
        real                 :: re(M/2+1,M,M), im(M/2+1,M,M), diag(M/2+1,M,M)
        real                 :: x(N,N,N), expected(N,N,N), actual(N,N,N)
        real(dp)             :: rr, hh, bh, rho
        integer              :: j, k, iprior
        call set_fixed_seed(TW_SEED)
        allocate(op)
        call op%new(N,TW_SMPD,lambda=0.7,fft_nthreads=1)
        call op%begin_reduction()
        call random_number(re)
        call random_number(im)
        packed = cmplx(re - 0.5, im - 0.5)
        ! Make both self-conjugate frequency planes Hermitian, including their Nyquist corners.
        do k=1,M
            do j=1,M
                packed(1,j,k) = cmplx(re(1,j,k) + re(1,modulo(1-j,M)+1,modulo(1-k,M)+1), &
                    &im(1,j,k) - im(1,modulo(1-j,M)+1,modulo(1-k,M)+1))
                packed(M/2+1,j,k) = 0.5 * packed(1,j,k)
            enddo
        enddo
        do k=op%lims3(3,1),op%lims3(3,2)
            do j=op%lims3(2,1),op%lims3(2,2)
                op%b_work(0:M/2,j,k) = packed(:,modulo(j,M)+1,modulo(k,M)+1)
            enddo
        enddo
        expected = op%fold_half_and_ifft(op%b_work)
        call op%pack_half_accum(op%b_work, packed)
        call device%fold_rhs(packed,actual)
        call assert_true(norm2(actual-expected) < TOL*norm2(expected), 'GPU folded RHS matches the host inverse and crop')

        diag = abs(packed) + 0.25
        op%Khat = diag
        ! Bound the deapodization's condition number and exercise the guarded divide.
        op%dep1d = [(0.75 + 0.25*cos(TWOPI*real(j-1)/M),j=1,M)]
        op%dep1d(1) = 0.
        call op%finalize_khat()
        call device%finalize_kernel(diag,op%dep1d,REC_DEPOSITION_FLOOR)
        call assert_true(norm2(diag*op%padsc**2-op%Khat) < TOL*norm2(op%Khat), 'GPU finalized kernel matches the host FFT')

        call random_number(x)
        x = x - 0.5
        op%precond = abs(packed) + 0.1
        op%ml_prior = abs(real(packed)) + 0.2
        expected = op%apply_fourier_diagonal(x,op%precond)
        actual = x
        call device%filter(actual,op%precond)
        call assert_true(norm2(actual-expected) < TOL*norm2(expected), 'GPU spectral filter matches host Fourier diagonal')

        call op%set_window_sphere(real(N)/3.)
        call op%set_op_mode(REC_OP_KERNEL)
        op%l_precond = .true.
        do iprior=0,1
            op%l_ml_prior = iprior == 1
            expected = op%apply_normal(x)
            op%b_rhs = expected
            call op%load_device(device,x)
            call device%residual(.true.,rr,hh,bh)
            call assert_true(sqrt(rr) < TOL*norm2(expected), 'GPU Hx matches host for allocated prior, active flag '//int2str(iprior))
            call device%finish(actual)
        enddo
        op%b_rhs = x
        expected = op%apply_precond(x)
        actual = 0.
        call op%load_device(device,actual)
        call device%residual(.false.,rr,hh,bh)
        rho = device%precondition()
        call assert_true(abs(rho-op%dot_real_volume(x,expected)) < TOL*abs(rho), 'GPU preconditioned dot matches the host')
        call device%first_direction()
        ! Starting at zero, a unit step along z returns the whole preconditioned vector.
        call device%advance(1.,.true.,.false.,step)
        call device%finish(actual)
        call assert_true(norm2(actual-expected) < TOL*norm2(expected), 'GPU preconditioner matches the host voxel by voxel')
        call op%kill()
    end subroutine

    module subroutine run_all_reconstructor_tests()
        write(*,'(A)') '**** running all PCG reconstructor tests ****'
        tw_teams       = TW_TEAMS_GATE
        tw_box32_noctf = .false.
        write(*,'(A)') 'test_plane_value_records'
        call test_plane_value_records()
        write(*,'(A)') 'test_row_sample_loc'
        call test_row_sample_loc()
        write(*,'(A)') 'test_walk_identity'
        call test_walk_identity()
        write(*,'(A)') 'test_complete_accumulation'
        call test_complete_accumulation()
        write(*,'(A)') 'test_half_edges'
        call test_half_edges()
        write(*,'(A)') 'test_walk_planted_reverse'
        call test_walk_planted_reverse()
        write(*,'(A)') 'test_zeroed_accumulators'
        call test_zeroed_accumulators()
        write(*,'(A)') 'test_no_work_image'
        call test_no_work_image()
        write(*,'(A)') 'test_raw_half_reductions'
        call test_raw_half_reductions()
        write(*,'(A)') 'test_raw_nested_mate'
        call test_raw_nested_mate()
        write(*,'(A)') 'test_shell_statistics'
        call test_shell_statistics()
        write(*,'(A)') 'test_accum_bytes'
        call test_accum_bytes()
        call test_lattice_operators()
        deallocate(tw_teams)
    end subroutine run_all_reconstructor_tests

    ! the word-for-word identities at every team of one to four, and the box-32 walks without a transfer function
    module subroutine run_all_reconstructor_lib_tests()
        write(*,'(A)') '**** running all PCG reconstructor library tests ****'
        tw_teams       = TW_TEAMS_LIB
        tw_box32_noctf = .true.
        write(*,'(A)') 'test_plane_value_records'
        call test_plane_value_records()
        write(*,'(A)') 'test_walk_identity'
        call test_walk_identity()
        write(*,'(A)') 'test_complete_accumulation'
        call test_complete_accumulation()
        write(*,'(A)') 'test_half_edges'
        call test_half_edges()
        write(*,'(A)') 'test_zeroed_accumulators'
        call test_zeroed_accumulators()
        write(*,'(A)') 'test_shell_statistics'
        call test_shell_statistics()
        deallocate(tw_teams)
        tw_box32_noctf = .false.
    end subroutine run_all_reconstructor_lib_tests

    ! the size of an accumulating half against the bytes the operator holds after begin_accum, at two boxes: every
    ! allocatable component of the operator and its lattice, so a new array without its term fails; and the walk's
    ! plane values below and at the chunk cap
    ! The lattice's operators applied to the finished accumulators give what the walk over every operator of the group
    ! gives, for planes of real images (each sample the conjugate of its mate), to the rounding of the window's weights
    ! at a sample and at its image, with a transfer function and without. c2, c4, d2, d4 and o whole, d3 by its
    ! two-fold; c3 and t have none and are walked whole. Planted: an operator left out
    subroutine test_lattice_operators()
        integer,              parameter   :: BX       = 32
        character(len=2),     parameter   :: PGRPS(8) = ['c2', 'c4', 'd2', 'd4', 'c3', 'd3', 't ', 'o ']
        integer,              parameter   :: NLATS(8) = [2, 4, 4, 8, 1, 2, 1, 24]
        class(reconstructor), allocatable :: op
        complex,              allocatable :: y(:,:,:), bfull(:,:,:), bfold(:,:,:)
        real,                 allocatable :: w(:), isig2(:), dfull(:,:,:), dfold(:,:,:)
        type(oris)         :: os
        type(sym)          :: se
        character(len=140) :: msg
        real(dp)           :: eb, ed
        integer            :: ipg, i, h, k, nlat, nonly, ictf
        allocate(op)
        do ipg = 1, size(PGRPS)
            call se%new(trim(PGRPS(ipg)))
            do ictf = 1, 2
                call make_particles(BX, ictf == 1, op, os, y, w, isig2)
                ! planes of real images
                do i = 1, TW_NP
                    do h = 0, op%lims2(1,2)
                        do k = op%lims2(2,1), op%lims2(2,2)
                            if( h == 0 .and. k > 0 ) cycle
                            y(-h,-k,i) = conjg(y(h,k,i))
                        enddo
                    enddo
                    y(0,0,i) = cmplx(real(y(0,0,i)), 0.)
                enddo
                call op%set_sym(se, .true.)
                nlat = op%nlat
                call assert_int(NLATS(ipg), nlat, 'the lattice''s operators of '//trim(PGRPS(ipg)))
                call assert_int(se%get_nsym(), op%ncos * op%nlat, 'cosets times lattice operators make the group; '//trim(PGRPS(ipg)))
                call op%begin_accum
                call op%accumulate_batch(y(:,:,1:TW_CUT), TW_CUT, 1)
                call op%accumulate_batch(y(:,:,TW_CUT+1:), TW_NP - TW_CUT, TW_CUT + 1)
                call op%apply_lattice_ops
                call op%get_raw_accum(bfold, dfold)
                ! every operator walked
                call op%set_sym(se)
                call assert_int(1, op%nlat, 'a caller that does not ask walks every operator; '//trim(PGRPS(ipg)))
                call op%begin_accum
                call op%accumulate_batch(y, TW_NP, 1)
                call op%get_raw_accum(bfull, dfull)
                call accum_distance(op, bfold, dfold, bfull, dfull, eb, ed, nonly)
                write(msg,'(a,a,a,l1,2(a,es9.2),a,i0)') 'operators on the finished grid = every operator walked; ', trim(PGRPS(ipg)),&
                    &' ctf ', ictf == 1, ' B ', eb, ' D ', ed, ' voxels on one side only ', nonly
                write(*,'(4x,a)') trim(msg)
                call assert_true(eb <= LATOPS_TOL_B .and. ed <= LATOPS_TOL_D .and. nonly == 0, trim(msg))
                if( nlat > 1 )then
                    ! planted: the last lattice operator left out
                    call op%set_sym(se, .true.)
                    op%nlat = op%nlat - 1
                    call op%begin_accum
                    call op%accumulate_batch(y, TW_NP, 1)
                    call op%apply_lattice_ops
                    call op%get_raw_accum(bfold, dfold)
                    call accum_distance(op, bfold, dfold, bfull, dfull, eb, ed, nonly)
                    write(*,'(4x,a,2es9.2)') 'planted, an operator left out: B, D ', eb, ed
                    call assert_true(eb > 30.d0 * LATOPS_TOL_B .and. ed > 30.d0 * LATOPS_TOL_D, 'planted: an operator left out is seen; '//trim(PGRPS(ipg)))
                endif
            enddo
        enddo
        call op%kill
    end subroutine test_lattice_operators

    ! relative rms distance of two raw accumulators on the rows their readers take, and the voxels zero in one only
    subroutine accum_distance( op, b1, d1, b2, d2, eb, ed, nonly )
        class(reconstructor), intent(in)  :: op
        complex,              intent(in)  :: b1(op%lims3(1,1):,op%lims3(2,1):,op%lims3(3,1):), b2(op%lims3(1,1):,op%lims3(2,1):,op%lims3(3,1):)
        real,                 intent(in)  :: d1(op%lims3(1,1):,op%lims3(2,1):,op%lims3(3,1):), d2(op%lims3(1,1):,op%lims3(2,1):,op%lims3(3,1):)
        real(dp),             intent(out) :: eb, ed
        integer,              intent(out) :: nonly
        real(dp) :: sb, sd, nb, nd
        integer  :: h, k, m, hh
        sb = 0.d0; sd = 0.d0; nb = 0.d0; nd = 0.d0
        nonly = 0
        do m = op%lims3(3,1), op%lims3(3,2)
            do k = op%lims3(2,1), op%lims3(2,2)
                do hh = 0, op%lims3(1,2)
                    h = hh
                    if( hh == op%lims3(1,2) ) h = op%lims3(1,1)
                    sb = sb + real(abs(b1(h,k,m) - b2(h,k,m)), dp)**2
                    nb = nb + real(abs(b2(h,k,m)), dp)**2
                    sd = sd + real(d1(h,k,m) - d2(h,k,m), dp)**2
                    nd = nd + real(d2(h,k,m), dp)**2
                    if( (d1(h,k,m) == 0.) .neqv. (d2(h,k,m) == 0.) ) nonly = nonly + 1
                enddo
            enddo
        enddo
        eb = sqrt(sb / max(nb, 1.d-300))
        ed = sqrt(sd / max(nd, 1.d-300))
    end subroutine accum_distance

    subroutine test_accum_bytes()
        integer,              parameter   :: BOXES(2) = [16, 32]
        class(reconstructor), allocatable :: op
        complex,              allocatable :: y(:,:,:)
        real,                 allocatable :: w(:), isig2(:)
        type(oris)     :: os
        integer(int64) :: held, n2
        integer        :: ib
        do ib = 1, size(BOXES)
            allocate(op)
            call make_particles(BOXES(ib), .true., op, os, y, w, isig2)
            call op%begin_accum
            call assert_true(.not. op%wimg_exists, 'an accumulating half makes no work image')
            held = held_now(op)
            call assert_true(held == reconstructor_accum_bytes(BOXES(ib), TW_SMPD, 1, TW_NP), &
                &'reconstructor_accum_bytes is the bytes an accumulating half holds, box '//int2str(BOXES(ib)))
            call op%kill
            call os%kill
            deallocate(op)
        enddo
        ! a finalized half, with and without the kernel
        do ib = 1, size(BOXES)
            allocate(op)
            call make_particles(BOXES(ib), .true., op, os, y, w, isig2)
            call op%begin_accum
            call op%accumulate_batch(y, TW_NP, 1)
            call op%end_accum(ib == 2)
            call assert_true(held_now(op) == reconstructor_finalized_bytes(BOXES(ib), TW_SMPD, 1, TW_NP, ib == 2, .false.), &
                &'reconstructor_finalized_bytes is the bytes a finalized half holds, box '//int2str(BOXES(ib)))
            call op%kill
            call os%kill
            deallocate(op)
        enddo
        n2 = 33_int64**2
        call assert_true(reconstructor_walk_bytes(32, TW_NP) == 12_int64 * n2 * TW_NP, 'the walk holds a small batch whole')
        n2 = 257_int64**2
        call assert_true(reconstructor_walk_bytes(256, 500) == 12_int64 * n2 * (REC_ACC_CHUNK_BYTES / (12_int64 * n2)), &
            &'the walk cuts a large batch at its chunk')

    contains

        integer(int64) function held_now( o ) result( h )
            class(reconstructor), intent(in) :: o
            h = bytes_r3(o%env) + bytes_r3(o%invenv) + bytes_r3(o%acc_work) + bytes_r3(o%b_rhs) + &
                &bytes_r3(o%b_rhs_nosupp) + bytes_r3(o%precond) + bytes_r3(o%Khat) + bytes_r3(o%ml_prior) + &
                &bytes_r3(o%mask) + bytes_r3(o%window) + bytes_r3(o%rotmats) + bytes_r3(o%symmats)
            if( allocated(o%b_work)        ) h = h + 8_int64 * size(o%b_work, kind=int64)
            if( allocated(o%ctfparms)      ) h = h + size(o%ctfparms, kind=int64) * storage_size(o%ctfparms) / 8
            if( allocated(o%shifts)        ) h = h + 4_int64 * size(o%shifts, kind=int64)
            if( allocated(o%spafreqsq_lut) ) h = h + 4_int64 * size(o%spafreqsq_lut, kind=int64)
            if( allocated(o%ang_lut)       ) h = h + 4_int64 * size(o%ang_lut, kind=int64)
            if( allocated(o%shell_lut)     ) h = h + 4_int64 * size(o%shell_lut, kind=int64)
            h = h + bytes_r1(o%inv_sig2) + bytes_r1(o%rsqrt_sig2) + bytes_r1(o%wts) + bytes_r1(o%sqrt_wts) + &
                &bytes_r1(o%ml_fsc) + bytes_r1(o%dep1d)
            if( allocated(o%wrap) ) h = h + 4_int64 * size(o%wrap, kind=int64)
            if( allocated(o%hrow) ) h = h + 4_int64 * size(o%hrow, kind=int64)
            if( o%wimg_exists ) h = h + 8_int64 * product(int(o%wimg%get_array_shape(), int64))
        end function held_now

        integer(int64) function bytes_r3( a )
            real, allocatable, intent(in) :: a(:,:,:)
            bytes_r3 = 0_int64
            if( allocated(a) ) bytes_r3 = 4_int64 * size(a, kind=int64)
        end function bytes_r3

        integer(int64) function bytes_r1( a )
            real, allocatable, intent(in) :: a(:)
            bytes_r1 = 0_int64
            if( allocated(a) ) bytes_r1 = 4_int64 * size(a, kind=int64)
        end function bytes_r1

    end subroutine test_accum_bytes

    ! the walk's prepared records against the base expression (base_plane_values) word for word, at the teams of
    ! tw_teams: CTF on, off and flipped (which must change them), weights (one zero), a noise spectrum, boxes 16 and 32.
    ! Planted controls: the weighted value, then |T|^2, formed in another association order must each differ
    subroutine test_plane_value_records()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        class(reconstructor), allocatable :: op
        complex,              allocatable :: y(:,:,:), wref(:,:)
        real,                 allocatable :: w(:), isig2(:), pv(:,:,:,:), aref(:,:), pv_ctf(:,:,:,:)
        type(oris)         :: os
        character(len=120) :: msg
        integer(int64)     :: nd, ndc(2)
        integer            :: ibx, ictf, it, ib, nthr_prev, iplant
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(op)
        do ibx = 1,size(TW_BOXES)
            do ictf = 1,3
                call make_particles(TW_BOXES(ibx), ictf /= 2, op, os, y, w, isig2)
                ! the third pass flips every particle's CTF
                if( ictf == 3 ) op%ctfparms(:)%ctfflag = CTFFLAG_FLIP
                allocate(pv(3, op%lims2(2,1):op%lims2(2,2), op%lims2(1,1):op%lims2(1,2), TW_NP))
                allocate(wref(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2)))
                allocate(aref(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2)))
                do it = 1,size(tw_teams)
                    !$ call omp_set_num_threads(tw_teams(it))
                    pv = -1.
                    call op%prepare_chunk(y, TW_NP, 1, pv)
                    nd  = 0_int64
                    ndc = 0_int64
                    do ib = 1,TW_NP
                        call base_plane_values(op, ib, y(:,:,ib), wref, aref, 0)
                        nd = nd + record_diff(op, pv(:,:,:,ib), wref, aref)
                        do iplant = 1,2
                            call base_plane_values(op, ib, y(:,:,ib), wref, aref, iplant)
                            ndc(iplant) = ndc(iplant) + record_diff(op, pv(:,:,:,ib), wref, aref)
                        enddo
                    enddo
                    write(msg,'(a,i0,a,i0,a,i0)') 'records = base expression word for word: box ', TW_BOXES(ibx),&
                        &' ctf case ', ictf, ' team ', tw_teams(it)
                    call assert_true(nd == 0_int64, trim(msg))
                    if( ictf /= 2 )then
                        write(msg,'(a,i0,a,i0,a,i0)') 'planted controls (weighted value; |T|^2) differ: box ',&
                            &TW_BOXES(ibx), ' ctf case ', ictf, ' team ', tw_teams(it)
                        call assert_true(ndc(1) > 0_int64 .and. ndc(2) > 0_int64, trim(msg))
                    endif
                enddo
                if( ictf == 1 ) pv_ctf = pv
                if( ictf == 3 )then
                    call assert_true(any(transfer(pv, [0_int32]) /= transfer(pv_ctf, [0_int32])),&
                        &'a flipped CTF changes the records')
                    deallocate(pv_ctf)
                endif
                !$ call omp_set_num_threads(nthr_prev)
                deallocate(pv, wref, aref)
                call op%kill
                call os%kill
            enddo
        enddo
        deallocate(op)
    end subroutine test_plane_value_records

    ! the base's plane-value step (its expression before the records), serially over one plane:
    ! the reference of test_plane_value_records. iplant 1 (2) forms the weighted value (|T|^2) in another association
    ! order, the planted controls (without the CTF only copies remain, which they do not change)
    subroutine base_plane_values( op, iptcl, y_plane, weighted, absT2, iplant )
        class(reconstructor), intent(in)  :: op
        integer,              intent(in)  :: iptcl
        complex,              intent(in)  :: y_plane(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2))
        complex,              intent(out) :: weighted(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2))
        real,                 intent(out) :: absT2(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2))
        integer,              intent(in)  :: iplant
        type(ctf)     :: tfun
        type(ctfvars) :: ctfvals
        complex       :: tval
        real          :: cval, arg, sw, sum_df, diff_df, angast, wl, half_wl2_cs
        real          :: accc, phc, cterm, df, phsh, s2
        integer       :: h, k, shell
        logical       :: l_ctf, l_flip
        l_ctf  = op%ctfparms(iptcl)%ctfflag /= CTFFLAG_NO
        l_flip = op%ctfparms(iptcl)%ctfflag == CTFFLAG_FLIP
        if( l_ctf )then
            tfun = ctf(op%ctfparms(iptcl)%smpd, op%ctfparms(iptcl)%kv, op%ctfparms(iptcl)%cs, op%ctfparms(iptcl)%fraca)
            call tfun%init(op%ctfparms(iptcl)%dfx, op%ctfparms(iptcl)%dfy, op%ctfparms(iptcl)%angast)
            ctfvals     = tfun%get_ctfvars(op%ctfparms(iptcl)%phshift)
            wl          = ctfvals%wl
            half_wl2_cs = 0.5 * wl * wl * ctfvals%cs
            sum_df      = ctfvals%dfx + ctfvals%dfy
            diff_df     = ctfvals%dfx - ctfvals%dfy
            angast      = ctfvals%angast
            accc        = ctfvals%amp_contr_const
            phc         = ctfvals%phshift
        endif
        do k = op%lims2(2,1),op%lims2(2,2)
            do h = op%lims2(1,1),op%lims2(1,2)
                if( h*h + k*k > op%sqlp )then
                    weighted(h,k) = cmplx(0.,0.)
                    absT2(h,k)    = 0.
                    cycle
                endif
                if( .not. op%l_use_ctf )then
                    weighted(h,k) = y_plane(h,k)
                    absT2(h,k)    = 1.0
                    cycle
                endif
                cval = 1.0
                if( l_ctf )then
                    s2    = op%spafreqsq_lut(h,k)
                    cterm = cos(2.0 * (op%ang_lut(h,k) - angast))
                    df    = 0.5 * (sum_df + cterm * diff_df)
                    phsh  = PI * wl * s2 * (df - half_wl2_cs * s2)
                    cval  = sin(phsh + phc + accc)
                    if( l_flip ) cval = abs(cval)
                endif
                shell = op%shell_lut(h,k)
                arg   = 2.0 * PI * (real(h) * op%shifts(1,iptcl) + real(k) * op%shifts(2,iptcl)) / real(op%box)
                sw    = op%sqrt_wts(iptcl) * op%rsqrt_sig2(shell)
                tval  = cval * cmplx(cos(arg), sin(arg)) * sw
                weighted(h,k) = conjg(tval) * y_plane(h,k) * sw
                absT2(h,k)    = cval * cval * op%wts(iptcl) * op%inv_sig2(shell)
                if( iplant == 1 ) weighted(h,k) = conjg(tval) * (y_plane(h,k) * sw)
                if( iplant == 2 ) absT2(h,k)    = cval * (cval * op%wts(iptcl)) * op%inv_sig2(shell)
            enddo
        enddo
    end subroutine base_plane_values

    ! the words of one plane's records that differ from the reference values
    integer(int64) function record_diff( op, pv, weighted, absT2 ) result( nd )
        class(reconstructor), intent(in) :: op
        real,                 intent(in) :: pv(3, op%lims2(2,1):op%lims2(2,2), op%lims2(1,1):op%lims2(1,2))
        complex,              intent(in) :: weighted(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2))
        real,                 intent(in) :: absT2(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2))
        integer :: h, k
        nd = 0_int64
        do h = op%lims2(1,1),op%lims2(1,2)
            do k = op%lims2(2,1),op%lims2(2,2)
                if( transfer(pv(1,k,h), 0_int32) /= transfer(real(weighted(h,k)), 0_int32) ) nd = nd + 1_int64
                if( transfer(pv(2,k,h), 0_int32) /= transfer(aimag(weighted(h,k)), 0_int32) ) nd = nd + 1_int64
                if( transfer(pv(3,k,h), 0_int32) /= transfer(absT2(h,k), 0_int32) ) nd = nd + 1_int64
            enddo
        enddo
    end function record_diff

    ! the walk's location (row_sample_loc) against plane_loc on the rows of a box-256 disk, for random,
    ! symmetry-copied and rounding-critical rotations. Planted control: the rotation's first row one spacing off differs
    subroutine test_row_sample_loc()
        integer,              parameter   :: BX = 32, RDISK = 128
        class(reconstructor), allocatable :: op
        complex,              allocatable :: y(:,:,:)
        real,                 allocatable :: w(:), isig2(:), rots(:,:,:)
        type(oris)         :: os
        type(sym)          :: se
        character(len=200) :: msg
        real               :: loc(3), ref(3), rctl(3,3)
        integer(int64)     :: nsmp, nmiss, nctl
        integer            :: i, g, h, k, kmax, nrot, ir
        allocate(op)
        call se%new('d2')
        call make_particles(BX, .false., op, os, y, w, isig2)
        call op%set_sym(se)
        allocate(rots(3,3,TW_NP * op%nsym + 16))
        nrot = 0
        do i = 1,TW_NP
            do g = 1,op%nsym
                nrot = nrot + 1
                rots(:,:,nrot) = matmul(op%rotmats(:,:,i), op%symmats(:,:,g))
            enddo
        enddo
        do i = 1,16
            nrot = nrot + 1
            rots(:,:,nrot) = rounding_rotation(op, i)
        enddo
        nsmp  = 0_int64
        nmiss = 0_int64
        nctl  = 0_int64
        do ir = 1,nrot
            do h = -RDISK,RDISK
                kmax = int(sqrt(real(RDISK * RDISK - h * h)))
                rctl      = rots(:,:,ir)
                rctl(1,:) = nearest(rctl(1,:), 1.)
                do k = -kmax,kmax
                    ref  = plane_loc(op, h, k, rots(:,:,ir), 0.)
                    loc  = op%sample_loc(op%padf, h, k, rots(:,:,ir))
                    nsmp = nsmp + 1_int64
                    if( any(loc /= ref) ) nmiss = nmiss + 1_int64
                    loc  = op%sample_loc(op%padf, h, k, rctl)
                    if( any(loc /= ref) ) nctl = nctl + 1_int64
                enddo
            enddo
        enddo
        write(msg,'(a,i0,a,i0)') 'the walk''s location is plane_loc''s value: samples ', nsmp, ' differing ', nmiss
        call assert_true(nmiss == 0_int64, trim(msg))
        write(msg,'(a,i0)') 'planted control: the rotation''s first row one spacing off differs: samples ', nctl
        call assert_true(nctl > 0_int64, trim(msg))
        call op%kill
        call se%kill
        call os%kill
        deallocate(op, y, w, isig2, rots)
    end subroutine test_row_sample_loc

    ! the walk against the complete accumulation (accumulate_fullrow), word for word: every range count along both
    ! indices (box 16), thin ranges at the ends and in the middle, chunks of 1, 3 and all particles, the rule, two calls;
    ! boxes 16 and 32, c1 and d2, CTF on and off (box 32 without CTF in the library suite only), the teams of tw_teams
    subroutine test_walk_identity()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        class(reconstructor), allocatable :: op
        complex,              allocatable :: y(:,:,:), bref(:,:,:)
        real,                 allocatable :: w(:), isig2(:), dref(:,:,:)
        integer,              allocatable :: bounds(:)
        type(oris)         :: os
        type(sym)          :: se
        character(len=200) :: msg
        integer            :: ibx, ipg, ictf, it, idx, il, nthr_prev, n, lo, nr, ich, idxu, nru
        integer            :: chunks(3)
        logical            :: l_ctf
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(op)
        chunks = [1, 3, TW_NP]
        do ibx = 1,size(TW_BOXES)
            do ipg = 1,size(TW_PGRPS)
                call se%new(TW_PGRPS(ipg))
                do ictf = 1,2
                    l_ctf = ictf == 1
                    ! in the gate the larger box adds lattice size, not another transfer-function branch
                    if( ibx == 2 .and. .not. l_ctf .and. .not. tw_box32_noctf ) cycle
                    call make_particles(TW_BOXES(ibx), l_ctf, op, os, y, w, isig2)
                    call op%set_sym(se)
                    !$ call omp_set_num_threads(1)
                    call accumulate_fullrow(op, y, TW_NP, 1, bref, dref)
                    n  = op%wlims(2) - op%wlims(1) + 1
                    lo = op%wlims(1)
                    if( ibx == 1 .and. l_ctf )then
                        ! every range count, the teams and the chunks in turn
                        do idx = 2,3
                            do nr = 1,n
                                it  = mod(nr - 1, size(tw_teams)) + 1
                                ich = chunks(mod(nr - 1, size(chunks)) + 1)
                                !$ call omp_set_num_threads(tw_teams(it))
                                call op%begin_accum
                                call op%accumulate_walk(y, TW_NP, 1, idx_force=idx, bounds_force=equal_ranges(lo, n, nr),&
                                    &chunk_max=ich)
                                write(msg,'(2a,4(a,i0))') 'walk = complete accumulation word for word: ', TW_PGRPS(ipg),&
                                    &' index ', idx, ' ranges ', nr, ' chunk ', ich, ' team ', tw_teams(it)
                                call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                            enddo
                        enddo
                    endif
                    do it = 1,size(tw_teams)
                        !$ call omp_set_num_threads(tw_teams(it))
                        do idx = 2,3
                            do il = 1,6
                                select case(il)
                                    case(1)
                                        bounds = [lo, lo + n]
                                    case(2)
                                        bounds = equal_ranges(lo, n, 3)
                                    case(3)
                                        bounds = equal_ranges(lo, n, n)
                                    case(4)
                                        ! one layer at either end, the dense middle in one range
                                        bounds = [lo, lo + 1, lo + 2, lo + n/2, lo + n - 1, lo + n]
                                    case(5)
                                        ! one-layer ranges in the dense middle
                                        bounds = [lo, lo + n/2 - 1, lo + n/2, lo + n/2 + 1, lo + n]
                                    case DEFAULT
                                        ! two-layer ranges at the ends, where windows wrap
                                        bounds = [lo, lo + 2, lo + 4, lo + n - 4, lo + n - 2, lo + n]
                                end select
                                ich = chunks(mod(il - 1, size(chunks)) + 1)
                                call op%begin_accum
                                call op%accumulate_walk(y, TW_NP, 1, idx_force=idx, bounds_force=bounds, chunk_max=ich)
                                write(msg,'(a,a,a,l1,6(a,i0))') 'walk = complete accumulation word for word: ',&
                                    &TW_PGRPS(ipg), ' ctf ', l_ctf, ' box ', TW_BOXES(ibx), ' index ', idx, ' layout ', il,&
                                    &' ranges ', size(bounds) - 1, ' chunk ', ich, ' team ', tw_teams(it)
                                call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                            enddo
                        enddo
                        ! the rule: its own range count, one range, three ranges
                        do nr = -1,3,2
                            call op%begin_accum
                            if( nr < 0 )then
                                call op%accumulate_batch(y, TW_NP, 1, ranges_used=nru, index_used=idxu)
                            else
                                call op%accumulate_walk(y, TW_NP, 1, nranges=max(1, nr), nr_used=nru, idx_used=idxu)
                            endif
                            write(msg,'(a,a,a,l1,4(a,i0))') 'the rule = complete accumulation word for word: ',&
                                &TW_PGRPS(ipg), ' ctf ', l_ctf, ' box ', TW_BOXES(ibx), ' ranges ', nru, ' index ', idxu,&
                                &' team ', tw_teams(it)
                            call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                            call assert_true(idxu == 2 .or. idxu == 3, 'the rule reports a lattice index')
                        enddo
                        ! the batch in two calls
                        call op%begin_accum
                        call op%accumulate_batch(y(:,:,1:TW_CUT), TW_CUT, 1)
                        call op%accumulate_batch(y(:,:,TW_CUT+1:), TW_NP - TW_CUT, TW_CUT + 1)
                        write(msg,'(a,a,a,l1,2(a,i0))') 'two calls = complete accumulation word for word: ',&
                            &TW_PGRPS(ipg), ' ctf ', l_ctf, ' box ', TW_BOXES(ibx), ' team ', tw_teams(it)
                        call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                        ! the rule per chunk of three: the index may change from chunk to chunk
                        call op%begin_accum
                        call op%accumulate_walk(y, TW_NP, 1, nranges=3, chunk_max=3)
                        call assert_true(differing_words(op, bref, dref) == 0_int64, 'the rule per chunk of three: word for word')
                    enddo
                    !$ call omp_set_num_threads(nthr_prev)
                    call op%kill
                    call os%kill
                enddo
                call se%kill
            enddo
        enddo
        deallocate(op)
    end subroutine test_walk_identity

    ! the walk is the complete accumulation word for word where rounding decides a window's range (rounding_rotation),
    ! on Euler angles on 90-degree grids (in-plane angles of 180 degrees among them) and random ones; c1, c4 and d2,
    ! the teams of tw_teams. Planted controls: the base's three-pass order and a range layer left out must differ
    subroutine test_complete_accumulation()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer,              parameter   :: BX       = 32
        character(len=2),     parameter   :: PGRPS(3) = ['c1', 'c4', 'd2']
        character(len=8),     parameter   :: KINDS(3) = ['rounding', 'grid    ', 'random  ']
        class(reconstructor), allocatable :: op
        complex,              allocatable :: y(:,:,:), bref(:,:,:), bctl(:,:,:)
        real,                 allocatable :: w(:), isig2(:), dref(:,:,:), dctl(:,:,:)
        type(oris)         :: os
        type(ori)          :: o
        type(sym)          :: se
        character(len=200) :: msg
        real               :: rot(3,3), e3
        integer            :: i, ipg, ik, it, idx, n, lo, nthr_prev, nr
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(op)
        call o%new(.true.)
        do ipg = 1,size(PGRPS)
            call se%new(PGRPS(ipg))
            do ik = 1,size(KINDS)
                call make_particles(BX, .true., op, os, y, w, isig2)
                lo = op%wlims(1)
                n  = op%wlims(2) - lo + 1
                if( ik < 3 )then
                    do i = 1,TW_NP
                        if( ik == 1 )then
                            rot = rounding_rotation(op, i)
                        else
                            e3 = 90. * real(mod(i / 4, 4))
                            if( mod(i, 2) == 0 ) e3 = 180.
                            call o%set_euler([90. * real(mod(i, 4)), 9. * real(i), e3])
                            rot = o%get_mat()
                        endif
                        op%rotmats(:,:,i) = rot
                    enddo
                endif
                call op%set_sym(se)
                !$ call omp_set_num_threads(1)
                call accumulate_fullrow(op, y, TW_NP, 1, bref, dref)
                do it = 1,size(tw_teams)
                    !$ call omp_set_num_threads(tw_teams(it))
                    do idx = 2,3
                        do nr = 1,3
                            call op%begin_accum
                            select case(nr)
                                case(1)
                                    call op%accumulate_walk(y, TW_NP, 1, idx_force=idx, bounds_force=equal_ranges(lo, n, n))
                                case(2)
                                    call op%accumulate_walk(y, TW_NP, 1, idx_force=idx,&
                                        &bounds_force=equal_ranges(lo, n, 5), chunk_max=3)
                                case DEFAULT
                                    call op%accumulate_walk(y, TW_NP, 1, idx_force=idx, bounds_force=[lo, lo + 24,&
                                        &lo + 25, lo + 26, lo + n])
                            end select
                            write(msg,'(4a,3(a,i0))') 'walk = complete accumulation word for word: ', trim(KINDS(ik)),&
                                &' ', PGRPS(ipg), ' index ', idx, ' layout ', nr, ' team ', tw_teams(it)
                            call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                        enddo
                    enddo
                    call op%begin_accum
                    call op%accumulate_batch(y, TW_NP, 1)
                    write(msg,'(5a,i0)') 'the rule = complete accumulation word for word: ', trim(KINDS(ik)), ' ',&
                        &PGRPS(ipg), ' team ', tw_teams(it)
                    call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                enddo
                if( ik == 3 )then
                    ! the end ranges' rim merge is exercised: windows that reach the first layer only by wrapping
                    do idx = 2,3
                        write(msg,'(2a,i0)') 'the fixture reaches an end range by wrapping windows only: ', PGRPS(ipg),&
                            &idx
                        call assert_true(rim_only_windows(op, idx, lo, lo) > 0, trim(msg))
                    enddo
                    ! the comparison sees the order: the walk against the base's three passes
                    call accumulate_fullrow(op, y, TW_NP, 1, bctl, dctl, l_base_order=.true.)
                    write(msg,'(2a)') 'planted control: the walk differs from the base''s three-pass order: ', PGRPS(ipg)
                    call assert_true(differing_words(op, bctl, dctl) > 0_int64, trim(msg))
                    ! a range boundary moved by one layer without its deposits
                    do idx = 2,3
                        write(msg,'(2a,i0)') 'the walk''s ranges called one by one = complete accumulation: ',&
                            &PGRPS(ipg), idx
                        call assert_true(walk_gapped(op, y, idx, lo + n/2, .false., bref, dref) == 0_int64, trim(msg))
                        write(msg,'(2a,i0)') 'planted control: a range layer left out differs: ', PGRPS(ipg), idx
                        call assert_true(walk_gapped(op, y, idx, lo + n/2, .true., bref, dref) > 0_int64, trim(msg))
                    enddo
                endif
                !$ call omp_set_num_threads(nthr_prev)
                call op%kill
                call os%kill
            enddo
            call se%kill
        enddo
        call o%kill
        deallocate(op)
    end subroutine test_complete_accumulation

    ! the half accumulator at the lattice's edges (in-plane rotations reach the lowest and the highest h and h = 0): the
    ! walk at the teams of tw_teams, c1 and d2, and the raw artifact reduced into a second operator, against the
    ! full-lattice accumulation. Controls: the low end's taps on the mate row dropped; the mate row dropped on reading
    subroutine test_half_edges()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer,              parameter   :: BX         = 32
        character(len=2),     parameter   :: PGRPS(2)   = ['c1', 'd2']
        character(len=*),     parameter   :: PROVENANCE = 'reconstructor_tester'
        class(reconstructor), allocatable :: op, op2
        complex,              allocatable :: y(:,:,:), bref(:,:,:), bctl(:,:,:)
        real,                 allocatable :: w(:), isig2(:), dref(:,:,:), dctl(:,:,:)
        type(oris)         :: os
        type(sym)          :: se
        type(string)       :: fname
        character(len=200) :: msg
        real               :: rot(3,3), th, loc(3)
        integer            :: i, g, h, k, i0(3), ipg, it, idx, n, lo, nthr_prev, ncls(4), cnt
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(op)
        do ipg = 1,size(PGRPS)
            call se%new(PGRPS(ipg))
            call make_particles(BX, .true., op, os, y, w, isig2)
            do i = 1,TW_NP
                th  = deg2rad(2. * real(i - 1))
                rot = 0.
                rot(1,1) =  cos(th)
                rot(1,2) =  sin(th)
                rot(2,1) = -sin(th)
                rot(2,2) =  cos(th)
                rot(3,3) =  1.
                op%rotmats(:,:,i) = rot
            enddo
            call op%set_sym(se)
            ! the fixture reaches every edge: non-wrapping windows at the lowest h, wrapping ones below it and past
            ! the highest h, windows across h = 0
            ncls = 0
            do i = 1,TW_NP
                if( op%wts(i) == 0. ) cycle
                do g = 1,op%nsym
                    rot = matmul(op%rotmats(:,:,i), op%symmats(:,:,g))
                    do h = op%lims2(1,1),op%lims2(1,2)
                        do k = op%lims2(2,1),op%lims2(2,2)
                            if( h*h + k*k > op%sqlp ) cycle
                            loc = plane_loc(op, h, k, rot, 0.)
                            i0  = nint(loc) - op%iwinsz
                            if( win_below_fold(op, i0) ) cycle
                            if( i0(1) == op%wlims(1) .and. .not. win_wraps(op, i0) ) ncls(1) = ncls(1) + 1
                            if( i0(1) <  op%wlims(1) ) ncls(2) = ncls(2) + 1
                            if( i0(1) + op%wdim - 1 > op%wlims(2) ) ncls(3) = ncls(3) + 1
                            if( i0(1) <= 0 .and. i0(1) + op%wdim - 1 >= 0 ) ncls(4) = ncls(4) + 1
                        enddo
                    enddo
                enddo
            enddo
            write(msg,'(a,a,4(a,i0))') 'the edge fixture reaches every edge: ', PGRPS(ipg), ' lowest h ', ncls(1),&
                &' below it ', ncls(2), ' past the highest ', ncls(3), ' across h = 0 ', ncls(4)
            call assert_true(all(ncls > 0), trim(msg))
            lo = op%wlims(1)
            n  = op%wlims(2) - lo + 1
            !$ call omp_set_num_threads(1)
            call accumulate_fullrow(op, y, TW_NP, 1, bref, dref)
            call accumulate_fullrow(op, y, TW_NP, 1, bctl, dctl, l_drop_low_mate=.true.)
            do it = 1,size(tw_teams)
                !$ call omp_set_num_threads(tw_teams(it))
                call op%begin_accum
                call op%accumulate_walk(y, TW_NP, 1, idx_force=3, bounds_force=equal_ranges(lo, n, n))
                write(msg,'(3a,i0)') 'edges: walk of one-layer ranges = full-lattice accumulation word for word: ',&
                    &PGRPS(ipg), ' team ', tw_teams(it)
                call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                write(msg,'(3a,i0)') 'edges, planted control: the reference without the low end''s mate taps differs: ',&
                    &PGRPS(ipg), ' team ', tw_teams(it)
                call assert_true(differing_words(op, bctl, dctl) > 0_int64, trim(msg))
                do idx = 2,3
                    call op%begin_accum
                    call op%accumulate_walk(y, TW_NP, 1, idx_force=idx, bounds_force=equal_ranges(lo, n, 3))
                    write(msg,'(3a,i0,a,i0)') 'edges: walk = full-lattice accumulation word for word: ', PGRPS(ipg),&
                        &' index ', idx, ' team ', tw_teams(it)
                    call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
                enddo
                call op%begin_accum
                call op%accumulate_batch(y, TW_NP, 1)
                write(msg,'(3a,i0)') 'edges: the rule = full-lattice accumulation word for word: ', PGRPS(ipg),&
                    &' team ', tw_teams(it)
                call assert_true(differing_words(op, bref, dref) == 0_int64, trim(msg))
            enddo
            ! the raw artifact carries rows 0 to lims3(1,2) - 1 and the mate
            fname = string('tmp_rec_raw_edges.bin')
            call op%write_raw_accum(fname, 1, 0, 1, 1, TW_NP, PROVENANCE)
            allocate(op2)
            call op2%new(BX, TW_SMPD)
            call op2%begin_reduction
            call op2%add_raw_accum(fname, 1, 0, 1, 1, PROVENANCE, cnt)
            call del_file(fname)
            write(msg,'(2a)') 'edges: the reference has a nonzero mate row: ', PGRPS(ipg)
            call assert_true(any(dref(op%lims3(1,1),:,:) /= 0.), trim(msg))
            write(msg,'(2a)') 'edges: the raw artifact reduced = full-lattice accumulation word for word: ', PGRPS(ipg)
            call assert_true(cnt == TW_NP .and. differing_words(op2, bref, dref, l_artifact_rows=.true.) == 0_int64, trim(msg))
            op2%b_work(op2%lims3(1,2),:,:)   = cmplx(0.,0.)
            op2%acc_work(op2%lims3(1,2),:,:) = 0.
            write(msg,'(2a)') 'edges, planted control: the reduced artifact without its mate row differs: ', PGRPS(ipg)
            call assert_true(differing_words(op2, bref, dref, l_artifact_rows=.true.) > 0_int64, trim(msg))
            call op2%kill
            deallocate(op2)
            !$ call omp_set_num_threads(nthr_prev)
            call op%kill
            call os%kill
            call se%kill
        enddo
        deallocate(op)
    end subroutine test_half_edges

    ! the planted control: the same particles in reverse order, walked with the same ranges, differ from the complete
    ! accumulation in forward order (the comparison sees the order of the sums), and equal it in reverse order
    subroutine test_walk_planted_reverse()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer,              parameter   :: BX = 32
        class(reconstructor), allocatable :: ref, rev
        complex,              allocatable :: y(:,:,:), bref(:,:,:), brev(:,:,:)
        real,                 allocatable :: w(:), isig2(:), dref(:,:,:), drev(:,:,:)
        type(oris) :: os, osr
        type(ori)  :: o
        type(sym)  :: se
        integer    :: i, n, lo, nthr_prev
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(ref, rev)
        call se%new('d2')
        call make_particles(BX, .true., ref, os, y, w, isig2)
        call ref%set_sym(se)
        call accumulate_fullrow(ref, y, TW_NP, 1, bref, dref)
        call osr%new(TW_NP, .true.)
        call o%new(.true.)
        do i = 1,TW_NP
            call os%get_ori(TW_NP - i + 1, o)
            call osr%set_ori(i, o)
        enddo
        call rev%new(BX, TW_SMPD)
        call rev%set_sym(se)
        call rev%prep_particles(osr, use_ctf=.true., inv_sig2=isig2, weights=w(TW_NP:1:-1))
        n  = rev%wlims(2) - rev%wlims(1) + 1
        lo = rev%wlims(1)
        !$ call omp_set_num_threads(4)
        call rev%begin_accum
        call rev%accumulate_walk(y(:,:,TW_NP:1:-1), TW_NP, 1, idx_force=3, bounds_force=equal_ranges(lo, n, 4))
        call assert_true(differing_words(rev, bref, dref) > 0_int64, 'planted control: the batch in reverse differs')
        call accumulate_fullrow(rev, y(:,:,TW_NP:1:-1), TW_NP, 1, brev, drev)
        call assert_true(differing_words(rev, brev, drev) == 0_int64, 'the reverse walk = the reverse complete accumulation')
        !$ call omp_set_num_threads(nthr_prev)
        call o%kill
        call osr%kill
        call os%kill
        call se%kill
        call ref%kill
        call rev%kill
        deallocate(ref, rev)
    end subroutine test_walk_planted_reverse

    ! begin_accum zeroes both accumulators, word for word, at the teams of tw_teams, also after a batch
    subroutine test_zeroed_accumulators()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        class(reconstructor), allocatable :: op
        complex,              allocatable :: y(:,:,:)
        real,                 allocatable :: w(:), isig2(:)
        type(oris) :: os
        integer    :: it, nthr_prev
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(op)
        call make_particles(32, .true., op, os, y, w, isig2)
        do it = 1,size(tw_teams)
            !$ call omp_set_num_threads(tw_teams(it))
            call op%begin_accum
            call assert_true(nonzero_words(op) == 0_int64, 'begin_accum leaves zeros word for word')
            call op%accumulate_batch(y, TW_NP, 1)
            call assert_true(nonzero_words(op) > 0_int64, 'a batch adds to the accumulators')
            call op%begin_accum
            call assert_true(nonzero_words(op) == 0_int64, 'begin_accum after a batch leaves zeros word for word')
        enddo
        !$ call omp_set_num_threads(nthr_prev)
        call op%kill
        call os%kill
        deallocate(op)
    end subroutine test_zeroed_accumulators

    ! an operator that prepares, accumulates and writes its raw accumulators makes no work image; end_accum does
    subroutine test_no_work_image()
        class(reconstructor), allocatable :: op
        complex,              allocatable :: y(:,:,:)
        real,                 allocatable :: w(:), isig2(:)
        type(oris)   :: os
        type(string) :: fname
        allocate(op)
        call make_particles(32, .true., op, os, y, w, isig2)
        call assert_true(.not. op%wimg_exists, 'prep_particles makes no work image')
        call op%begin_accum
        call op%accumulate_batch(y, TW_NP, 1)
        fname = 'reconstructor_tester_raw.bin'
        call op%write_raw_accum(fname, 1, 0, 1, 1, TW_NP, 'reconstructor_tester')
        call assert_true(.not. op%wimg_exists, 'no work image after the batch and the raw write')
        call op%end_accum(.false.)
        call assert_true(op%wimg_exists, 'end_accum makes the work image it transforms with')
        call del_file(fname)
        call fname%kill
        call op%kill
        call os%kill
        deallocate(op)
    end subroutine test_no_work_image

    ! Two readers stream distinct halves concurrently, summing their parts in order on separate units.
    subroutine test_raw_half_reductions()
        integer,              parameter   :: BOX = 8, NPARTS = 2
        character(len=*),     parameter   :: PROVENANCE = 'reconstructor_tester'
        character(len=4),     parameter   :: HALVES(2)  = ['even', 'odd ']
        class(reconstructor), allocatable :: source, even, odd
        type(string) :: fnames(NPARTS,2)
        complex      :: rhs
        integer      :: half, part, repeat, counts(NPARTS,2)
        allocate(source, even, odd)
        call source%new(BOX, TW_SMPD)
        call source%begin_reduction
        do half = 1, 2
            do part = 1, NPARTS
                fnames(part,half) = string('tmp_rec_raw_')//trim(HALVES(half))//'_'//int2str(part)//'.bin'
                rhs = cmplx(half * part, -half * part)
                source%b_work(0,0,0) = rhs
                source%acc_work(0,0,0) = 2. * real(rhs)
                call source%write_raw_accum(fnames(part,half), 1, half-1, part, NPARTS, half, PROVENANCE)
            enddo
        enddo
        call source%kill
        call even%new(BOX, TW_SMPD)
        call odd%new(BOX, TW_SMPD)
        do repeat = 1, 16
            call even%begin_reduction
            call odd%begin_reduction
            !$omp parallel sections num_threads(2) default(shared) private(part)
            !$omp section
            do part = 1, NPARTS
                call even%add_raw_accum(fnames(part,1), 1, 0, part, NPARTS, PROVENANCE, counts(part,1))
            enddo
            !$omp section
            do part = 1, NPARTS
                call odd%add_raw_accum(fnames(part,2), 1, 1, part, NPARTS, PROVENANCE, counts(part,2))
            enddo
            !$omp end parallel sections
            call assert_true(all(counts(:,1) == 1) .and. all(counts(:,2) == 2), 'concurrent reads keep the part counts by half')
            call assert_true(even%b_work(0,0,0) == cmplx(3.,-3.) .and. even%acc_work(0,0,0) == 6., &
                &'concurrent reduction sums the even half RHS and density')
            call assert_true(odd%b_work(0,0,0) == cmplx(6.,-6.) .and. odd%acc_work(0,0,0) == 12., &
                &'concurrent reduction sums the odd half RHS and density')
        enddo
        do half = 1, 2
            do part = 1, NPARTS
                call del_file(fnames(part,half))
            enddo
        enddo
        call even%kill
        call odd%kill
    end subroutine test_raw_half_reductions

    ! a smaller lattice's raw artifact added with a weight (constant field of view) lands on its rows 0 to lims3(1,2) - 1
    ! of the larger lattice word for word, and its mate, which the larger lattice does not read, on no row a reader
    ! takes. Planted control: that mate added to the larger lattice's mate row differs
    subroutine test_raw_nested_mate()
        integer,              parameter   :: BOX_SMALL = 16, BOX_LARGE = 32
        character(len=*),     parameter   :: PROVENANCE = 'reconstructor_tester'
        real,                 parameter   :: WEIGHT     = 0.75
        class(reconstructor), allocatable :: small, large
        complex,              allocatable :: bs(:,:,:), be(:,:,:)
        real,                 allocatable :: ds(:,:,:), de(:,:,:), re(:,:,:), im(:,:,:)
        type(string) :: fname
        integer      :: ns, cnt, kl, kh, ml, mh
        allocate(small, large)
        call small%new(BOX_SMALL, TW_SMPD * real(BOX_LARGE) / real(BOX_SMALL))
        call small%begin_reduction
        ns = small%lims3(1,2)
        kl = small%lims3(2,1)
        kh = small%lims3(2,2)
        ml = small%lims3(3,1)
        mh = small%lims3(3,2)
        allocate(re(0:ns,kl:kh,ml:mh), im(0:ns,kl:kh,ml:mh))
        call random_number(re)
        call random_number(im)
        small%b_work(0:ns,:,:)   = cmplx(re - 0.5, im - 0.5)
        small%acc_work(0:ns,:,:) = re
        call small%get_raw_accum(bs, ds)
        fname = string('tmp_rec_raw_nested.bin')
        call small%write_raw_accum(fname, 1, 0, 1, 1, 1, PROVENANCE)
        call large%new(BOX_LARGE, TW_SMPD)
        call large%begin_reduction
        call large%add_raw_accum_weighted(fname, 1, 0, 1, 1, PROVENANCE, WEIGHT, cnt)
        call del_file(fname)
        allocate(be(large%lims3(1,1):large%lims3(1,2), large%lims3(2,1):large%lims3(2,2), large%lims3(3,1):large%lims3(3,2)),&
            &source=cmplx(0.,0.))
        allocate(de(large%lims3(1,1):large%lims3(1,2), large%lims3(2,1):large%lims3(2,2), large%lims3(3,1):large%lims3(3,2)),&
            &source=0.)
        be(0:ns-1,kl:kh,ml:mh) = be(0:ns-1,kl:kh,ml:mh) + WEIGHT * bs(0:ns-1,:,:)
        de(0:ns-1,kl:kh,ml:mh) = de(0:ns-1,kl:kh,ml:mh) + WEIGHT * ds(0:ns-1,:,:)
        call assert_true(cnt == 1 .and. differing_words(large, be, de) == 0_int64,&
            &'a smaller artifact adds into its rows of a larger lattice word for word, its mate on no row read')
        be(large%lims3(1,1),kl:kh,ml:mh) = be(large%lims3(1,1),kl:kh,ml:mh) + WEIGHT * bs(small%lims3(1,1),:,:)
        de(large%lims3(1,1),kl:kh,ml:mh) = de(large%lims3(1,1),kl:kh,ml:mh) + WEIGHT * ds(small%lims3(1,1),:,:)
        call assert_true(differing_words(large, be, de) > 0_int64,&
            &'planted control: the smaller lattice''s mate on the larger mate row differs')
        call small%kill
        call large%kill
        deallocate(small, large)
    end subroutine test_raw_nested_mate

    ! the shell sums of D (the data scale's, the prior's, the floor's) and what end_accum forms from them (the data
    ! scale, the real-space diagonal, the ML prior, the preconditioner) are the same words at the teams of tw_teams.
    ! Planted control: the layers' sums added per block of contiguous layers (a static team of four) differ
    subroutine test_shell_statistics()
        !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
        integer,              parameter   :: BX = 32, NBLK = 4, CONTROL_RADIUS = 5
        integer,              parameter   :: KINDS(3)      = [DSUM_SCALE, DSUM_PRIOR, DSUM_FLOOR]
        real,                 parameter   :: SMALL_DENSITY = real(0.375_dp * spacing(1.0_dp))
        class(reconstructor), allocatable :: op
        complex,              allocatable :: y(:,:,:), b0(:,:,:)
        real,                 allocatable :: w(:), isig2(:), d0(:,:,:), fsc(:), prior1(:,:,:), precond1(:,:,:)
        real(dp),             allocatable :: s1(:), st(:), lsum(:,:)
        integer,              allocatable :: c1(:), ct(:), lcnt(:,:)
        type(oris)         :: os
        type(sym)          :: se
        character(len=200) :: msg
        real               :: dsc1, rsd1
        real(dp)           :: block_sum, grouped_sum
        integer            :: it, ik, nsh(3), s, nthr_prev, ib, m, nlay, mlo, control_shell
        logical            :: l_inv, l_same
        nthr_prev = 1
        !$ nthr_prev = omp_get_max_threads()
        allocate(op)
        call se%new('d2')
        call make_particles(BX, .true., op, os, y, w, isig2)
        call op%set_sym(se)
        call op%begin_accum
        call op%accumulate_batch(y, TW_NP, 1)
        b0 = op%b_work
        d0 = op%acc_work
        allocate(fsc(op%Rnat))
        do s = 1,op%Rnat
            fsc(s) = 1. / (1. + exp((real(s) - 0.6 * real(op%Rnat)) / 4.))
        enddo
        nsh  = [op%Rnat, min(size(fsc), op%Rnat), op%padf * op%Rnat]
        do ik = 1,size(KINDS)
            allocate(s1(0:nsh(ik)), st(0:nsh(ik)), c1(0:nsh(ik)), ct(0:nsh(ik)))
            do it = 1,size(tw_teams)
                !$ call omp_set_num_threads(tw_teams(it))
                call op%density_shell_sums(d0, KINDS(ik), nsh(ik), st, ct)
                if( it == 1 )then
                    s1 = st
                    c1 = ct
                else
                    write(msg,'(a,i0,a,i0)') 'shell sums word for word at every team: kind ', KINDS(ik), ' team ', tw_teams(it)
                    call assert_true(all(transfer(st, [0_int64]) == transfer(s1, [0_int64])) .and. all(ct == c1), trim(msg))
                endif
            enddo
            deallocate(s1, st, c1, ct)
        enddo
        ! Three voxels share radius five. The two 3/8-ULP terms vanish separately and round up together.
        op%acc_work = 0.
        op%acc_work(0,0,-CONTROL_RADIUS) = 1.
        op%acc_work(0,3,4)               = SMALL_DENSITY
        op%acc_work(0,0,CONTROL_RADIUS)  = SMALL_DENSITY
        control_shell = ceiling(real(CONTROL_RADIUS) / real(op%padf))
        mlo  = op%lims3(3,1)
        nlay = op%lims3(3,2) - mlo + 1
        allocate(s1(0:op%Rnat), c1(0:op%Rnat))
        allocate(lsum(0:op%Rnat,mlo:op%lims3(3,2)), lcnt(0:op%Rnat,mlo:op%lims3(3,2)))
        call op%density_shell_sums(op%acc_work, DSUM_SCALE, op%Rnat, s1, c1)
        call op%layer_shell_sums(op%acc_work, DSUM_SCALE, op%Rnat, lsum, lcnt, l_inv)
        grouped_sum = 0.0_dp
        do ib = 0,NBLK-1
            block_sum = 0.0_dp
            do m = mlo + (ib * nlay) / NBLK, mlo + ((ib + 1) * nlay) / NBLK - 1
                block_sum = block_sum + lsum(control_shell,m)
            enddo
            grouped_sum = grouped_sum + block_sum
        enddo
        call assert_true(.not. l_inv .and. s1(control_shell) == 1.0_dp .and. grouped_sum == 1.0_dp + spacing(1.0_dp), &
            &'planted control: grouping layers by thread adds one ULP to the shell sum')
        ! the statistics end_accum forms from the same raw B and D
        do it = 1,size(tw_teams)
            !$ call omp_set_num_threads(tw_teams(it))
            call op%begin_reduction
            op%b_work   = b0
            op%acc_work = d0
            call op%set_ml_prior(fsc, 1.0, 100.)
            call op%end_accum(.true.)
            if( it == 1 )then
                dsc1     = op%data_scale
                rsd1     = op%realspace_diag
                prior1   = op%ml_prior
                precond1 = op%precond
            else
                l_same = transfer(op%data_scale, 0_int32) == transfer(dsc1, 0_int32) .and.&
                    &transfer(op%realspace_diag, 0_int32) == transfer(rsd1, 0_int32)
                l_same = l_same .and. all(transfer(op%ml_prior, [0_int32]) == transfer(prior1, [0_int32]))
                l_same = l_same .and. all(transfer(op%precond, [0_int32]) == transfer(precond1, [0_int32]))
                write(msg,'(a,i0)') 'data scale, real-space diagonal, prior and preconditioner word for word: team ',&
                    &tw_teams(it)
                call assert_true(l_same, trim(msg))
            endif
        enddo
        !$ call omp_set_num_threads(nthr_prev)
        call op%kill
        call os%kill
        call se%kill
        deallocate(op)
    end subroutine test_shell_statistics

    ! ---- helpers ----

    ! TW_NP particles at box bx, prepared on op: random orientations, shifts and defocus, one weight each (one of
    ! them zero), a noise spectrum, random planes on the operator's limits
    subroutine make_particles( bx, l_ctf, op, os, y, w, isig2 )
        integer,              intent(in)    :: bx
        logical,              intent(in)    :: l_ctf
        class(reconstructor), intent(inout) :: op
        type(oris),           intent(inout) :: os
        complex, allocatable, intent(out)   :: y(:,:,:)
        real,    allocatable, intent(out)   :: w(:), isig2(:)
        real, allocatable :: re(:,:), im(:,:)
        type(ori)       :: o
        type(ctfparams) :: cp
        real            :: r(6)
        integer         :: i, s
        call set_fixed_seed(TW_SEED + bx)
        call op%new(bx, TW_SMPD)
        allocate(y(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2), TW_NP))
        allocate(re(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2)))
        allocate(im(op%lims2(1,1):op%lims2(1,2), op%lims2(2,1):op%lims2(2,2)))
        allocate(w(TW_NP), isig2(0:op%lims2(1,2)))
        call os%new(TW_NP, .true.)
        call o%new(.true.)
        cp%smpd  = TW_SMPD
        cp%kv    = 300.
        cp%cs    = 2.7
        cp%fraca = 0.1
        do i = 1,TW_NP
            call random_number(r)
            call o%set_euler([360. * r(1), rad2deg(acos(2. * r(2) - 1.)), 360. * r(3)])
            cp%dfx    = 0.8 + 2. * r(4)
            cp%dfy    = cp%dfx + 0.2 * r(5)
            cp%angast = 180. * r(6)
            call o%set_ctfvars(cp)
            call random_number(r(1:2))
            call o%set_shift(4. * r(1:2) - 2.)
            call os%set_ori(i, o)
            call random_number(re)
            call random_number(im)
            y(:,:,i) = cmplx(re - 0.5, im - 0.5)
        enddo
        call random_number(w)
        w = w + 0.5
        w(TW_ZERO) = 0.
        do s = 0,op%lims2(1,2)
            isig2(s) = 1. / (1. + 0.15 * real(s))
        enddo
        call op%prep_particles(os, use_ctf=l_ctf, inv_sig2=isig2, weights=w)
        call o%kill
        deallocate(re, im)
    end subroutine make_particles

    ! particle i's rotation where rounding decides a window's layer or range: in row h a layer threshold of the third index
    ! or a range threshold of the second far from the centre with a tiny slope (an in-plane angle of 180 degrees in
    ! single precision gives one; columns of norm at most one keep every point on the lattice), or axis-aligned
    function rounding_rotation( op, i ) result( rot )
        class(reconstructor), intent(in) :: op
        integer,              intent(in) :: i
        real    :: rot(3,3)
        integer :: h, lo
        lo  = op%wlims(1)
        h   = 12 + mod(i, 4)
        rot = reshape([0.2, 0.9, 0.1, 0.1, 0.3, 0.9, 0., 0., 0.4], [3,3])
        select case(mod(i, 4))
            case(0)
                ! a layer threshold of the third index (nint at a layer's lower edge) in row h
                rot(1,3) = (real(lo + 3 * (14 + mod(i, 4)) + op%iwinsz) - 0.5) / real(op%padf * h)
                rot(2,3) = 1.e-7 * real(1 + mod(i, 3))
            case(1)
                rot(1,3) = (real(lo + 3 * (16 + mod(i, 3)) + op%iwinsz) - 0.5) / real(op%padf * h)
                rot(2,3) = -8.742278e-8
            case(2)
                ! a range threshold of the second index in row h
                rot(1,2) = (real(lo + 24 + i) - 0.5) / real(op%padf * h)
                rot(2,2) = 1.e-7
                rot(1,3) = 0.3
                rot(2,3) = 0.2
            case DEFAULT
                ! axis-aligned: no slope along either index
                rot = 0.
                rot(1,1) = 1.
                rot(2,2) = 1.
                rot(3,3) = 1.
                if( mod(i, 8) == 3 )then
                    rot = 0.
                    rot(3,1) = 1.
                    rot(1,2) = 1.
                    rot(2,3) = 1.
                endif
        end select
    end function rounding_rotation

    ! particles ifrom to ifrom + nb - 1 accumulated serially on the full lattice in the walk's order (rows, then samples
    ! ascending, wrapping windows in place). Controls: l_base_order, the base's three passes (even slabs, odd slabs,
    ! wrapping windows); l_drop_low_mate, the lowest-h tap of each window starting at or below it at weight zero
    subroutine accumulate_fullrow( op, y, nb, ifrom, bfull, dfull, l_base_order, l_drop_low_mate )
        class(reconstructor), intent(inout) :: op
        complex,              intent(in)    :: y(:,:,:)
        integer,              intent(in)    :: nb, ifrom
        complex, allocatable, intent(out)   :: bfull(:,:,:)
        real,    allocatable, intent(out)   :: dfull(:,:,:)
        logical, optional,    intent(in)    :: l_base_order, l_drop_low_mate
        real, allocatable :: pv(:,:,:)
        real    :: loc(3), w(op%wdim,op%wdim,op%wdim), rot(3,3)
        integer :: ib, i, g, ipass, npass, h, k, i0(3)
        logical :: l_base, l_drop, l_wrap
        l_base = .false.
        if( present(l_base_order) ) l_base = l_base_order
        l_drop = .false.
        if( present(l_drop_low_mate) ) l_drop = l_drop_low_mate
        npass = 1
        if( l_base ) npass = 3
        allocate(pv(3, op%lims2(2,1):op%lims2(2,2), op%lims2(1,1):op%lims2(1,2)))
        allocate(bfull(op%lims3(1,1):op%lims3(1,2), op%lims3(2,1):op%lims3(2,2), op%lims3(3,1):op%lims3(3,2)),&
            &source=cmplx(0.,0.))
        allocate(dfull(op%lims3(1,1):op%lims3(1,2), op%lims3(2,1):op%lims3(2,2), op%lims3(3,1):op%lims3(3,2)),&
            &source=0.)
        do ib = 1,nb
            i = ifrom + ib - 1
            call op%plane_values(i, y(:,:,ib), pv)
            do g = 1,op%ncos
                rot = matmul(op%rotmats(:,:,i), op%cosets(:,:,g))
                do ipass = 0,npass-1
                    do h = op%lims2(1,1),op%lims2(1,2)
                        do k = op%lims2(2,1),op%lims2(2,2)
                            if( h*h + k*k > op%sqlp ) cycle
                            if( pv(3,k,h) == 0. .and. pv(1,k,h) == 0. .and. pv(2,k,h) == 0. ) cycle
                            loc    = plane_loc(op, h, k, rot, 0.)
                            i0     = nint(loc) - op%iwinsz
                            l_wrap = win_wraps(op, i0)
                            if( l_base )then
                                ! passes 0 and 1: the windows of even and of odd slabs; pass 2: the wrapping windows
                                if( (ipass == 2) .neqv. l_wrap ) cycle
                                if( .not. l_wrap .and. mod((i0(3) - op%wlims(1)) / op%wdim, 2) /= ipass ) cycle
                            endif
                            if( win_below_fold(op, i0) ) cycle
                            call op%kbwin%apod_mat_3d_fast(loc, op%iwinsz, op%wdim, w)
                            if( l_drop .and. i0(1) <= op%wlims(1) ) w(op%wlims(1) - i0(1) + 1,:,:) = 0.
                            if( l_wrap )then
                                call scatter_window_pair(op, i0, w, op%padsc * cmplx(pv(1,k,h), pv(2,k,h)), pv(3,k,h),&
                                    &bfull, dfull)
                            else
                                call scatter_window_pair_nowrap(op, i0, w, op%padsc * cmplx(pv(1,k,h), pv(2,k,h)),&
                                    &pv(3,k,h), bfull, dfull)
                            endif
                        enddo
                    enddo
                enddo
            enddo
        enddo
        deallocate(pv)
    end subroutine accumulate_fullrow

    ! nr ranges of n layers from lo, of equal thickness to a layer, and one past the last
    function equal_ranges( lo, n, nr ) result( bounds )
        integer, intent(in) :: lo, n, nr
        integer, allocatable :: bounds(:)
        integer :: i
        allocate(bounds(nr+1))
        do i = 1,nr+1
            bounds(i) = lo + ((i - 1) * n) / nr
        enddo
    end function equal_ranges

    ! the walk's two ranges [wlims(1), b - 1] and [b, wlims(2)] along idx, called one by one on op's zeroed
    ! accumulators (l_gap: the second from b + 1, layer b left out); the words that differ from bref and dref
    integer(int64) function walk_gapped( op, y, idx, b, l_gap, bref, dref ) result( nd )
        class(reconstructor), intent(inout) :: op
        complex,              intent(in)    :: y(:,:,:)
        integer,              intent(in)    :: idx, b
        logical,              intent(in)    :: l_gap
        complex,              intent(in)    :: bref(op%lims3(1,1):,op%lims3(2,1):,op%lims3(3,1):)
        real,                 intent(in)    :: dref(op%lims3(1,1):,op%lims3(2,1):,op%lims3(3,1):)
        complex, allocatable :: bacc(:,:,:)
        real,    allocatable :: dacc(:,:,:), pv(:,:,:,:)
        integer :: nb, b2
        nb = size(y,3)
        allocate(pv(3, op%lims2(2,1):op%lims2(2,2), op%lims2(1,1):op%lims2(1,2), nb))
        call op%begin_accum
        call op%prepare_chunk(y, nb, 1, pv)
        call move_alloc(op%b_work, bacc)
        call move_alloc(op%acc_work, dacc)
        b2 = b
        if( l_gap ) b2 = b + 1
        call op%walk_range(nb, 1, pv, idx, op%wlims(1), b - 1, bacc, dacc)
        call op%walk_range(nb, 1, pv, idx, b2, op%wlims(2), bacc, dacc)
        call move_alloc(bacc, op%b_work)
        call move_alloc(dacc, op%acc_work)
        nd = differing_words(op, bref, dref)
        deallocate(pv)
    end function walk_gapped

    ! the samples of op's particles whose window reaches the layers [lo, hi] along idx only by wrapping and whose k lies
    ! outside the range's k-interval: an end range takes them from the rows' rim (walk_range)
    integer function rim_only_windows( op, idx, lo, hi ) result( n )
        class(reconstructor), intent(in) :: op
        integer,              intent(in) :: idx, lo, hi
        real    :: loc(3), rot(3,3)
        integer :: i, g, h, k, i0(3), klo, khi, d, j
        logical :: l_reach
        n = 0
        do i = 1,op%nptcls
            do g = 1,op%ncos
                rot = matmul(op%rotmats(:,:,i), op%cosets(:,:,g))
                do h = op%lims2(1,1),op%lims2(1,2)
                    call range_k_interval(op, h, rot, idx, lo, hi, klo, khi)
                    do k = op%lims2(2,1),op%lims2(2,2)
                        if( h*h + k*k > op%sqlp ) cycle
                        if( k >= klo .and. k <= khi ) cycle
                        loc = plane_loc(op, h, k, rot, 0.)
                        i0  = nint(loc) - op%iwinsz
                        if( win_below_fold(op, i0) ) cycle
                        if( .not. win_wraps(op, i0) ) cycle
                        l_reach = .false.
                        do d = 0,op%wdim-1
                            j = op%wrap(i0(idx) + d)
                            if( j >= lo .and. j <= hi ) l_reach = .true.
                        enddo
                        if( l_reach ) n = n + 1
                    enddo
                enddo
            enddo
        enddo
    end function rim_only_windows

    ! the words of op's open accumulators that differ from b and d (both on the full lattice lims3), over the rows
    ! the half accumulator keeps: hlims(1) to lims3(1,2) - 1 and the mate at lims3(1,1); l_artifact_rows leaves out
    ! the margin rows below h = 0, which a raw artifact does not carry
    integer(int64) function differing_words( op, b, d, l_artifact_rows ) result( nd )
        class(reconstructor), intent(in) :: op
        complex,              intent(in) :: b(op%lims3(1,1):,op%lims3(2,1):,op%lims3(3,1):)
        real,                 intent(in) :: d(op%lims3(1,1):,op%lims3(2,1):,op%lims3(3,1):)
        logical, optional,    intent(in) :: l_artifact_rows
        complex, allocatable :: bo(:,:,:)
        real,    allocatable :: dd(:,:,:)
        integer :: m, hl, hm, hn
        call op%get_raw_accum(bo, dd)
        hl = op%hlims(1)
        if( present(l_artifact_rows) )then
            if( l_artifact_rows ) hl = 0
        endif
        hm = op%lims3(1,2) - 1
        hn = op%lims3(1,1)
        nd = 0_int64
        do m = op%lims3(3,1),op%lims3(3,2)
            nd = nd + count(transfer(bo(hl:hm,:,m), [0_int32]) /= transfer(b(hl:hm,:,m), [0_int32]), kind=int64)
            nd = nd + count(transfer(dd(hl:hm,:,m), [0_int32]) /= transfer(d(hl:hm,:,m), [0_int32]), kind=int64)
            nd = nd + count(transfer(bo(hn,:,m), [0_int32]) /= transfer(b(hn,:,m), [0_int32]), kind=int64)
            nd = nd + count(transfer(dd(hn,:,m), [0_int32]) /= transfer(d(hn,:,m), [0_int32]), kind=int64)
        enddo
    end function differing_words

    ! the words of op's open accumulators that are not the zero word
    integer(int64) function nonzero_words( op ) result( nz )
        class(reconstructor), intent(in) :: op
        integer :: k
        nz = 0_int64
        do k = op%lims3(3,1),op%lims3(3,2)
            nz = nz + count(transfer(op%b_work(:,:,k), [0_int32]) /= 0_int32, kind=int64)
            nz = nz + count(transfer(op%acc_work(:,:,k), [0_int32]) /= 0_int32, kind=int64)
        enddo
    end function nonzero_words

    ! the whole-window deposits of the reference accumulation

    ! B and D through one wrapped KB-window traversal
    pure subroutine scatter_window_pair( self, i0, w, bval, dval, bacc, dacc )
        class(rec_lattice), intent(in)    :: self
        integer,            intent(in)    :: i0(3)
        real,               intent(in)    :: w(self%wdim,self%wdim,self%wdim), dval
        complex,            intent(in)    :: bval
        complex,            intent(inout) :: bacc(self%lims3(1,1):self%lims3(1,2),&
                                                                  &self%lims3(2,1):self%lims3(2,2),&
                                                                  &self%lims3(3,1):self%lims3(3,2))
        real,               intent(inout) :: dacc(self%lims3(1,1):self%lims3(1,2),&
                                                                     &self%lims3(2,1):self%lims3(2,2),&
                                                                     &self%lims3(3,1):self%lims3(3,2))
        integer :: di, dj, dk, hh, kk, mm
        do dk = 1, self%wdim
            mm = self%wrap(i0(3)+dk-1)
            do dj = 1, self%wdim
                kk = self%wrap(i0(2)+dj-1)
                do di = 1, self%wdim
                    hh = self%wrap(i0(1)+di-1)
                    bacc(hh,kk,mm) = bacc(hh,kk,mm) + w(di,dj,dk) * bval
                    dacc(hh,kk,mm) = dacc(hh,kk,mm) + w(di,dj,dk) * dval
                end do
            end do
        end do
    end subroutine scatter_window_pair

    ! B and D through one non-wrapping, contiguous KB-window traversal
    pure subroutine scatter_window_pair_nowrap( self, i0, w, bval, dval, bacc, dacc )
        class(rec_lattice), intent(in)    :: self
        integer,            intent(in)    :: i0(3)
        real,               intent(in)    :: w(self%wdim,self%wdim,self%wdim), dval
        complex,            intent(in)    :: bval
        complex,            intent(inout) :: bacc(self%lims3(1,1):self%lims3(1,2),&
                                                                  &self%lims3(2,1):self%lims3(2,2),&
                                                                  &self%lims3(3,1):self%lims3(3,2))
        real,               intent(inout) :: dacc(self%lims3(1,1):self%lims3(1,2),&
                                                                     &self%lims3(2,1):self%lims3(2,2),&
                                                                     &self%lims3(3,1):self%lims3(3,2))
        integer :: di, dj, dk, h0, kk, mm
        h0 = i0(1)
        do dk = 1, self%wdim
            mm = i0(3) + dk - 1
            do dj = 1, self%wdim
                kk = i0(2) + dj - 1
                do di = 1, self%wdim
                    bacc(h0+di-1,kk,mm) = bacc(h0+di-1,kk,mm) + w(di,dj,dk) * bval
                    dacc(h0+di-1,kk,mm) = dacc(h0+di-1,kk,mm) + w(di,dj,dk) * dval
                end do
            end do
        end do
    end subroutine scatter_window_pair_nowrap

end submodule simple_reconstructor_tester
