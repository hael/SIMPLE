!@descr: polarft class submodule for memoization for performance
submodule (simple_polarft_calc) simple_polarft_memo
#include "simple_local_flags.inc"
implicit none

contains

    module subroutine memoize_sqsum_ptcl(self, iptcl)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
        real(dp) :: sumsqk
        integer  :: i, ik, ih
        logical  :: l_sigma
        i       = self%pinds(iptcl)
        ih      = merge(1, 2, self%iseven(i))
        l_sigma = associated(self%sigma2_noise)
        self%sqsums_ptcls(i)  = 0.d0
        self%ksqsums_ptcls(i) = 0.d0
        if( l_sigma ) self%wsqsums_ptcls(i) = 0.d0
        do ik = self%kfromto(1),self%kfromto(2)
            sumsqk                = sum(real(self%pfts_ptcls(:,ik,i)*conjg(self%pfts_ptcls(:,ik,i)),dp))
            self%sqsums_ptcls(i)  = self%sqsums_ptcls(i) + sumsqk
            sumsqk                = real(ik,dp) * sumsqk
            self%ksqsums_ptcls(i) = self%ksqsums_ptcls(i) + sumsqk
            self%kshell_sqsums_ptcls(ik,i) = sumsqk
            if( l_sigma ) self%wsqsums_ptcls(i) = self%wsqsums_ptcls(i) + sumsqk / real(self%sigma2_noise(ik,ih),dp)
        enddo
    end subroutine memoize_sqsum_ptcl

    !> The Euclidean shell weights k/sigma2(k,half) of the two spectra the calculator points at, in single
    !! and double precision (each kernel keeps the precision it always used), and the weighted self-terms of
    !! the memoised particles under them. Called when the spectra are assigned and again whenever their
    !! values change (prep_sigmas_objfun after read_global), so the self-term is never stale.
    module subroutine memoize_sigma2_weights(self)
        class(polarft_calc), intent(inout) :: self
        integer :: i, ik, ih
        if( allocated(self%sigma2_wk)  ) deallocate(self%sigma2_wk)
        if( allocated(self%sigma2_wk8) ) deallocate(self%sigma2_wk8)
        ! a calculator that has not been constructed (a pass that only reconstructs) has no kernels to serve
        if( .not. self%existence .or. .not. associated(self%sigma2_noise) ) return
        ! spectra not filled yet (euclid_sigma2 allocates them zeroed): the weights come with the values
        if( any(self%sigma2_noise(self%kfromto(1):self%kfromto(2),:) <= 0.) ) return
        if( associated(self%sigma2_gen) ) self%sigma2_gen_memo = self%sigma2_gen
        allocate(self%sigma2_wk(self%kfromto(1):self%kfromto(2),2), self%sigma2_wk8(self%kfromto(1):self%kfromto(2),2))
        do ih = 1, 2
            do ik = self%kfromto(1), self%kfromto(2)
                self%sigma2_wk(ik,ih)  = real(ik,sp) / self%sigma2_noise(ik,ih)
                self%sigma2_wk8(ik,ih) = real(ik,dp) / real(self%sigma2_noise(ik,ih),dp)
            enddo
        enddo
        ! the self-term exactly as memoize_sqsum_ptcl forms it, from the sigma2-independent shell sums
        do i = 1, size(self%wsqsums_ptcls)
            ih = merge(1, 2, self%iseven(i))
            self%wsqsums_ptcls(i) = 0.d0
            do ik = self%kfromto(1), self%kfromto(2)
                self%wsqsums_ptcls(i) = self%wsqsums_ptcls(i) + self%kshell_sqsums_ptcls(ik,i) / &
                    &real(self%sigma2_noise(ik,ih),dp)
            enddo
        enddo
        ! the memoised particle terms carry the weights
        if( self%ptcl_gen_memo == self%ptcl_gen ) call memoize_ptcl_terms(self)
    end subroutine memoize_sigma2_weights

    !> The particle self-term under the current sigma2: memoised by memoize_sqsum_ptcl and refreshed by
    !! memoize_sigma2_weights whenever the spectra change. Any normalisation that restores the residual via
    !! the "+1" identity must use it, or the loss becomes unbounded below (and exp(-loss) scores exceed 1).
    module function wsqsum_ptcl_now(self, iptcl) result(wsq)
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: iptcl
        real(dp) :: wsq
        wsq = self%wsqsums_ptcls(self%pinds(iptcl))
    end function wsqsum_ptcl_now

    module subroutine memoize_ptcls(self)
        class(polarft_calc), intent(inout) :: self
        integer :: ithr, i, k, kk, k0
        if( OMP_IN_PARALLEL() )then
            THROW_HARD('No memoization inside OpenMP regions')
        endif
        k0 = self%kfromto(1)
        !$omp parallel do private(i,k,kk,ithr) default(shared) proc_bind(close) schedule(static)
        do i = 1, self%nptcls
            ithr = omp_get_thread_num() + 1
            ! ========================================================================
            ! Batched computation of FT(X.CTF) for all k shells
            ! ========================================================================
            if( self%with_ctf )then
                do k = self%kfromto(1), self%kfromto(2)
                    kk = k - k0 + 1
                    self%cmat2_many(ithr)%c(1:self%pftsz, kk) = self%pfts_ptcls(:,k,i) * self%ctfmats(:,k,i)
                    self%cmat2_many(ithr)%c(self%pftsz+1:self%nrots, kk) = conjg(self%cmat2_many(ithr)%c(1:self%pftsz, kk))
                end do
            else
                do k = self%kfromto(1), self%kfromto(2)
                    kk = k - k0 + 1
                    self%cmat2_many(ithr)%c(1:self%pftsz, kk) = self%pfts_ptcls(:,k,i)
                    self%cmat2_many(ithr)%c(self%pftsz+1:self%nrots, kk) = conjg(self%cmat2_many(ithr)%c(1:self%pftsz, kk))
                end do
            endif
            ! Execute batched C2C FFT
            call fftwf_execute_dft(self%plan_fwd1_many, self%cmat2_many(ithr)%c, self%cmat2_many(ithr)%c)
            ! Extract and store FT(X.CTF) results
            do k = self%kfromto(1), self%kfromto(2)
                kk = k - k0 + 1
                self%ft_ptcl_ctf(:,k,i) = self%cmat2_many(ithr)%c(1:self%pftsz+1, kk)
            end do
            ! ========================================================================
            ! Batched computation of FT(CTF2) for all k shells
            ! ========================================================================
            if( self%with_ctf )then
                do k = self%kfromto(1), self%kfromto(2)
                    kk = k - k0 + 1
                    self%crmat1_many(ithr)%r(1:self%pftsz, kk)            = self%ctfmats(:,k,i) * self%ctfmats(:,k,i)
                    self%crmat1_many(ithr)%r(self%pftsz+1:self%nrots, kk) = self%crmat1_many(ithr)%r(1:self%pftsz, kk)
                end do
            else
                self%crmat1_many(ithr)%r = 1.0
            endif
            ! Execute batched R2C FFT (requires plan_mem_r2c_many)
            call fftwf_execute_dft_r2c(self%plan_mem_r2c_many, self%crmat1_many(ithr)%r, self%crmat1_many(ithr)%c)
            ! Extract and store FT(CTF2) results
            do k = self%kfromto(1), self%kfromto(2)
                kk = k - k0 + 1
                self%ft_ctf2(:,k,i) = self%crmat1_many(ithr)%c(:,kk)
            end do
        enddo
        !$omp end parallel do
        self%ptcl_gen_memo = self%ptcl_gen
        call memoize_ptcl_terms(self)
    end subroutine memoize_ptcls

    !> The particle terms the memo kernels sum against the reference terms, from the finished ft_ctf2 and
    !! ft_ptcl_ctf: per particle and bin FT(CTF2) and FT(X.CTF) for the cc kernels, and w_k FT(CTF2) and
    !! -2 w_k FT(X.CTF) under the weights of the particle's half for the Euclidean ones, made when the weights exist
    !! (memoize_sigma2_weights calls again when they change)
    subroutine memoize_ptcl_terms( self )
        class(polarft_calc), intent(inout) :: self
        real(sp) :: a(self%nk), b(self%nk)
        integer  :: i, ih, p, k, kk, k0
        logical  :: l_weights
        if( .not. allocated(self%ft_ptcl_terms) ) return
        l_weights = allocated(self%sigma2_wk)
        k0 = self%kfromto(1)
        !$omp parallel do private(i,ih,p,k,kk,a,b) default(shared) proc_bind(close) schedule(static)
        do i = 1, self%nptcls
            do p = 1, self%pftsz+1
                do k = self%kfromto(1), self%kfromto(2)
                    kk = k - k0 + 1
                    self%ft_ptcl_terms(kk,p,i)         = self%ft_ctf2(p,k,i)
                    self%ft_ptcl_terms(self%nk+kk,p,i) = self%ft_ptcl_ctf(p,k,i)
                enddo
            enddo
            if( .not. l_weights ) cycle
            ih = merge(1, 2, self%iseven(i))
            a  = self%sigma2_wk(:,ih)
            b  = -2._sp * a
            do p = 1, self%pftsz+1
                do k = self%kfromto(1), self%kfromto(2)
                    kk = k - k0 + 1
                    self%ft_ptcl_wterms(kk,p,i)         = a(kk) * self%ft_ctf2(p,k,i)
                    self%ft_ptcl_wterms(self%nk+kk,p,i) = b(kk) * self%ft_ptcl_ctf(p,k,i)
                enddo
            enddo
        enddo
        !$omp end parallel do
    end subroutine memoize_ptcl_terms

    !> a scorer reads the memoised particle transforms: they must be those of the particles set now
    module subroutine check_ptcl_memo(self)
        class(polarft_calc), intent(in) :: self
        if( self%ptcl_gen_memo /= self%ptcl_gen ) THROW_HARD('particles changed after memoize_ptcls: memoize before scoring')
    end subroutine check_ptcl_memo

    !> a Euclidean scorer needs the sigma2 weights of the current spectra
    module subroutine check_euclid_weights(self)
        class(polarft_calc), intent(in) :: self
        if( .not. allocated(self%sigma2_wk) ) THROW_HARD('Euclidean score without sigma2 weights: prep_sigmas_objfun after pftc%new')
        if( associated(self%sigma2_gen) )then
            if( self%sigma2_gen /= self%sigma2_gen_memo ) THROW_HARD('sigma2 spectra changed after memoize_sigma2_weights')
        endif
    end subroutine check_euclid_weights

    !> every particle write (also from threads of a parallel loop) makes the particle memo stale
    module subroutine bump_ptcl_gen(self)
        class(polarft_calc), intent(inout) :: self
        !$omp atomic update
        self%ptcl_gen = self%ptcl_gen + 1_int64
    end subroutine bump_ptcl_gen

    !> The particle's terms with FT(X.CTF) shifted by -shift in its own (particle) frame, in the layout of the
    !! particle terms of the calculator's objective: bank(2nk, pftsz+1), rows 1..nk the memoised FT(CTF2) terms, rows
    !! nk+1..2nk the shifted FT(X.CTF) weighted alike. Scored against an unshifted reference it equals the reference
    !! shifted by +shift. Thread-safe: works in the calling thread's FFT buffers, writes only bank.
    module subroutine memoize_shifted_ptcl(self, iptcl, shift, bank)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
        real(sp),            intent(in)    :: shift(2)
        complex(sp),         intent(out)   :: bank(:,:)
        complex(sp), pointer :: shmat(:,:)
        real(sp) :: b(self%nk)
        integer  :: ithr, i, k, kk, k0, p
        logical  :: l_euclid
        if( size(bank,1) /= 2*self%nk .or. size(bank,2) /= self%pftsz+1 )then
            THROW_HARD('shifted particle bank has the wrong shape; memoize_shifted_ptcl')
        endif
        call self%check_ptcl_memo
        ithr  =  omp_get_thread_num() + 1
        i     =  self%pinds(iptcl)
        k0    =  self%kfromto(1)
        l_euclid = self%is_euclid_objfun()
        if( l_euclid )then
            call self%check_euclid_weights
            b = -2._sp * self%sigma2_wk(:,merge(1, 2, self%iseven(i)))
        endif
        shmat => self%heap_vars(ithr)%shmat
        call self%gen_shmat4aln(ithr, shift, shmat)
        do k = self%kfromto(1), self%kfromto(2)
            kk = k - k0 + 1
            if( self%with_ctf )then
                self%cmat2_many(ithr)%c(1:self%pftsz, kk) = self%pfts_ptcls(:,k,i) * self%ctfmats(:,k,i) * conjg(shmat(:,k))
            else
                self%cmat2_many(ithr)%c(1:self%pftsz, kk) = self%pfts_ptcls(:,k,i) * conjg(shmat(:,k))
            endif
            self%cmat2_many(ithr)%c(self%pftsz+1:self%nrots, kk) = conjg(self%cmat2_many(ithr)%c(1:self%pftsz, kk))
        end do
        call fftwf_execute_dft(self%plan_fwd1_many, self%cmat2_many(ithr)%c, self%cmat2_many(ithr)%c)
        if( l_euclid )then
            do p = 1, self%pftsz+1
                bank(1:self%nk,p) = self%ft_ptcl_wterms(1:self%nk,p,i)
                do kk = 1, self%nk
                    bank(self%nk+kk,p) = b(kk) * self%cmat2_many(ithr)%c(p,kk)
                end do
            end do
        else
            do p = 1, self%pftsz+1
                bank(1:self%nk,p) = self%ft_ptcl_terms(1:self%nk,p,i)
                do kk = 1, self%nk
                    bank(self%nk+kk,p) = self%cmat2_many(ithr)%c(p,kk)
                end do
            end do
        endif
    end subroutine memoize_shifted_ptcl

    module subroutine memoize_refs(self, eulspace)
        use simple_ori_utils, only: canonical_mirror_frame_angle
        class(polarft_calc),   intent(inout) :: self
        class(oris), optional, intent(in)    :: eulspace
        integer, allocatable :: partners(:)
        real,    allocatable :: frame_angles(:)
        integer  :: ithr, iref, mref, bank, iproj, offset, nhalf, nspace
        real(dp) :: psi
        logical  :: l_mirr_proj, half_turn
        if( OMP_IN_PARALLEL() ) THROW_HARD('No memoization inside OpenMP regions')
        if( .not. self%existence ) THROW_HARD('reference memoisation requires an initialized polar calculator')
        if( .not. associated(self%p_ptr) ) THROW_HARD('reference memoisation requires polar parameters')
        if( omp_get_max_threads() > size(self%cmat2_many) ) THROW_HARD('reference memoisation team exceeds its workspace')
        l_mirr_proj = .false.
        if( present(eulspace) ) l_mirr_proj = trim(self%p_ptr%mirr_proj)=='yes'
        if( l_mirr_proj )then
            call eulspace%get_mirror_pairs(partners, frame_angles)
            nspace = self%p_ptr%nspace
            nhalf  = size(partners)
            if( 2*nhalf /= nspace ) THROW_HARD('mirror orientation count differs from nspace')
            if( mod(self%nrefs,nspace) /= 0 ) THROW_HARD('mirrored references must contain complete nspace banks')
            !$omp parallel do collapse(2) private(bank,iproj,offset,iref,mref,ithr,psi,half_turn) default(shared) proc_bind(close) schedule(static)
            do bank = 0,self%nrefs/nspace-1
                do iproj = 1,nhalf
                    ithr = omp_get_thread_num()+1
                    offset = bank*nspace
                    iref = offset+iproj
                    mref = offset+partners(iproj)
                    call memoize_one_ref(self,iref,ithr)
                    psi = canonical_mirror_frame_angle(frame_angles(iproj))
                    half_turn = psi == 180._dp
                    if( psi == 0._dp .or. half_turn )then
                        ! the mirror's FT(REF) and FT(REF2) are the conjugates; a half turn flips FT(REF)'s odd orders
                        self%ft_ref_terms(:,:,mref,:) = conjg(self%ft_ref_terms(:,:,iref,:))
                        if( half_turn ) self%ft_ref_terms(self%nk+1:,2:self%pftsz+1:2,mref,:) = &
                            &-self%ft_ref_terms(self%nk+1:,2:self%pftsz+1:2,mref,:)
                    else
                        ! Form the power memo from the resampled reference, preserving its actual squared modulus.
                        call memoize_one_ref(self,mref,ithr)
                    endif
                enddo
            enddo
            !$omp end parallel do
        else
            !$omp parallel do private(iref,ithr) default(shared) proc_bind(close) schedule(static)
            do iref = 1,self%nrefs
                ithr = omp_get_thread_num()+1
                call memoize_one_ref(self,iref,ithr)
            enddo
            !$omp end parallel do
        endif
        self%ref_gen  = self%ref_gen + 1_int64
        self%ref_life = self%ref_life + 1_int64
        if( allocated(self%device) ) call self%load_device
    end subroutine memoize_refs

    !> The memoised reference terms of both halves to the device. A refusal of the first load stops when the device
    !! is required; otherwise the device is dropped with the reason in the log, and the calculator is on the CPU
    !! route. A refused later load always stops: the route does not change once it has been taken
    module subroutine load_device( self )
        class(polarft_calc), intent(inout) :: self
        character(len=:), allocatable :: message
        integer :: status
        call self%device%load_refs(self%pftsz, self%nk, self%nrefs, self%ft_ref_terms, status, message)
        if( status == 0 ) return
        message = 'the GPU device refused the references: '//message
        if( self%device_required .or. self%ref_gen > 1_int64 ) THROW_HARD(message)
        write(logfhandle,'(A)') '>>> POLAR CALCULATOR: '//message//'; CPU route'
        call self%device%kill
        deallocate(self%device)
    end subroutine load_device

    !> Transform one reference's two halves using the calling thread's existing FFT workspace.
    subroutine memoize_one_ref(self, iref, ithr)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, ithr
        integer :: ieo, p, kk
        do ieo = REF_EVEN,REF_ODD
            self%cmat2_many(ithr)%c(1:self%pftsz,:) = self%pfts_refs(:,self%kfromto(1):self%kfromto(2),iref,ieo)
            self%cmat2_many(ithr)%c(self%pftsz+1:self%nrots,:) = conjg(self%cmat2_many(ithr)%c(1:self%pftsz,:))
            call fftwf_execute_dft(self%plan_fwd1_many,self%cmat2_many(ithr)%c,self%cmat2_many(ithr)%c)
            self%crmat1_many(ithr)%r(1:self%pftsz,:) = real( &
                self%pfts_refs(:,self%kfromto(1):self%kfromto(2),iref,ieo)* &
                conjg(self%pfts_refs(:,self%kfromto(1):self%kfromto(2),iref,ieo)))
            self%crmat1_many(ithr)%r(self%pftsz+1:self%nrots,:) = self%crmat1_many(ithr)%r(1:self%pftsz,:)
            call fftwf_execute_dft_r2c(self%plan_mem_r2c_many,self%crmat1_many(ithr)%r,self%crmat1_many(ithr)%c)
            ! FT(REF2) is the conjugate of the power's r2c transform, so its conjugate is the transform itself
            do p = 1,self%pftsz+1
                do kk = 1,self%nk
                    self%ft_ref_terms(kk,p,iref,ieo)         = self%crmat1_many(ithr)%c(p,kk)
                    self%ft_ref_terms(self%nk+kk,p,iref,ieo) = self%cmat2_many(ithr)%c(p,kk)
                enddo
            enddo
        enddo
    end subroutine memoize_one_ref

    module subroutine alloc_memo_ptcls(self)
        class(polarft_calc), intent(inout) :: self
        real(dp)              :: array_gb, total_gb
        integer               :: alloc_stat
        integer(kind=longer)  :: nelems
        character(len=STDLEN) :: alloc_msg
        call self%kill_memo_ptcls
        nelems   = int(self%pftsz+1,kind=longer) * int(self%nk,kind=longer) * int(self%nptcls,kind=longer)
        array_gb = real(nelems,dp) * 8.d0 / (1024.d0**3)
        total_gb = 6.d0 * array_gb
        alloc_msg = ''
        allocate(self%ft_ptcl_ctf(self%pftsz+1,self%kfromto(1):self%kfromto(2),self%nptcls),&
                &stat=alloc_stat, errmsg=alloc_msg)
        if( alloc_stat /= 0 )then
            call memo_ptcls_alloc_error('ft_ptcl_ctf', array_gb, total_gb, trim(alloc_msg))
        endif
        alloc_msg = ''
        allocate(self%ft_ctf2(self%pftsz+1,self%kfromto(1):self%kfromto(2),self%nptcls),&
                &stat=alloc_stat, errmsg=alloc_msg)
        if( alloc_stat /= 0 )then
            if( allocated(self%ft_ptcl_ctf) ) deallocate(self%ft_ptcl_ctf)
            call memo_ptcls_alloc_error('ft_ctf2', array_gb, total_gb, trim(alloc_msg))
        endif
        alloc_msg = ''
        allocate(self%ft_ptcl_terms(2*self%nk,self%pftsz+1,self%nptcls),&
                &self%ft_ptcl_wterms(2*self%nk,self%pftsz+1,self%nptcls), stat=alloc_stat, errmsg=alloc_msg)
        if( alloc_stat /= 0 )then
            deallocate(self%ft_ptcl_ctf, self%ft_ctf2)
            call memo_ptcls_alloc_error('ft_ptcl_terms', 4.d0 * array_gb, total_gb, trim(alloc_msg))
        endif

    contains

        subroutine memo_ptcls_alloc_error(arrname, array_gb, total_gb, alloc_msg)
            character(len=*), intent(in) :: arrname, alloc_msg
            real(dp),         intent(in) :: array_gb, total_gb
            character(len=XLONGSTRLEN) :: err_msg
            err_msg = 'alloc_memo_ptcls failed allocating '//trim(arrname)//&
                ' ('//trim(real2str(array_gb))//' GB; particle memo total '//trim(real2str(total_gb))//' GB); '//&
                'dims='//int2str(self%pftsz+1)//' x '//int2str(self%nk)//' x '//int2str(self%nptcls)//&
                '. Increase nparts/reduce batch size or reduce pftsz/k range. '//trim(alloc_msg)
            THROW_HARD(trim(err_msg))
        end subroutine memo_ptcls_alloc_error
        
    end subroutine alloc_memo_ptcls

    module subroutine alloc_memo_refs(self)
        class(polarft_calc), intent(inout) :: self
        call self%kill_memo_refs
        allocate(self%ft_ref_terms(2*self%nk,self%pftsz+1,self%nrefs,N_REF_PARITIES))
    end subroutine alloc_memo_refs

    module subroutine allocate_memo_workspace(self, nmany_refs)
        use simple_rnd, only: has_global_seed
        class(polarft_calc), intent(inout) :: self
        integer, optional,   intent(in)    :: nmany_refs
        character(kind=c_char, len=:), allocatable :: fft_wisdoms_fname ! FFTW wisdoms (per part or suffer I/O lag)
        integer(kind=c_int) :: wsdm_ret, rank, howmany, n(1),  inembed(1), onembed(1), istride, ostride, idist, odist
        integer             :: ithr, nthr_team
        integer(c_int)      :: plan_flags
        logical             :: l_fixed_seed
        integer(int64)      :: plan_start, plan_end, clock_rate
        call self%kill_memo_workspace
        ! one workspace per thread of the team in use
        nthr_team = 1
        !$ nthr_team = omp_get_max_threads()
        allocate(self%drvec(nthr_team), self%cmat2_many(nthr_team), self%cmat_joint_many(nthr_team),&
            &self%crmat1_many(nthr_team), self%crvec1(nthr_team))
        ! convenience objects
        do ithr = 1,nthr_team
            self%drvec(ithr)%p = fftw_alloc_real(int(self%nrots, c_size_t))
            call c_f_pointer(self%drvec(ithr)%p, self%drvec(ithr)%r, [self%nrots])
            self%cmat2_many(ithr)%p = fftwf_alloc_complex(int(self%nrots * self%nk, c_size_t))
            call c_f_pointer(self%cmat2_many(ithr)%p, self%cmat2_many(ithr)%c, [self%nrots, self%nk])
            self%cmat_joint_many(ithr)%p = fftwf_alloc_complex(int(self%nrots * 3 * self%nk, c_size_t))
            call c_f_pointer(self%cmat_joint_many(ithr)%p, self%cmat_joint_many(ithr)%c, [self%nrots, 3*self%nk])
            ! Allocate complex storage for (pftsz+1) * nk transforms
            self%crmat1_many(ithr)%p = fftwf_alloc_complex(int((self%pftsz+1) * self%nk, c_size_t))
            ! Complex view: (pftsz+1, nk)
            call c_f_pointer(self%crmat1_many(ithr)%p, self%crmat1_many(ithr)%c, [self%pftsz+1, self%nk])
            ! Real in-place view on same memory: (nrots+2, nk)
            call c_f_pointer(self%crmat1_many(ithr)%p, self%crmat1_many(ithr)%r, [self%nrots+2, self%nk])
            self%crvec1(ithr)%p = fftwf_alloc_complex(int(self%pftsz+1, c_size_t))
            call c_f_pointer(self%crvec1(ithr)%p, self%crvec1(ithr)%c, [self%pftsz+1])
            call c_f_pointer(self%crvec1(ithr)%p, self%crvec1(ithr)%r, [self%nrots+2])
        enddo
        ! plans & FFTW3 wisdoms
        if( self%p_ptr%l_distr_worker )then
            allocate(fft_wisdoms_fname, source='fft_wisdoms_part'//int2str_pad(self%p_ptr%part,self%p_ptr%numlen)//'.dat'//c_null_char)
        else
            allocate(fft_wisdoms_fname, source='fft_wisdoms.dat'//c_null_char)
        endif
        l_fixed_seed = has_global_seed()
        plan_flags = FFTW_MEASURE
        if( l_fixed_seed )then
            ! Use estimated plans for reproducible tests unless the benchmark requests measured plans.
            call fftwf_forget_wisdom()
            if( .not. self%benchmark_measure_fft ) plan_flags = FFTW_ESTIMATE
        else
            wsdm_ret = fftwf_import_wisdom_from_filename(fft_wisdoms_fname)
        endif
        ! plan the many
        rank       = 1_c_int
        n(1)       = int(self%nrots, c_int)
        howmany    = int(self%nk, c_int)
        ! Layout: cmat2_many(:,:) is (nrots, nk) column-major, each column contiguous
        istride    = 1_c_int
        ostride    = 1_c_int
        idist      = int(self%nrots, c_int)
        odist      = int(self%nrots, c_int)
        inembed(1) = n(1)
        onembed(1) = n(1)
        plan_start = 0_int64
        clock_rate = 1_int64
        if( self%benchmark_measure_fft ) call system_clock(plan_start, clock_rate)
        self%plan_fwd1_many = fftwf_plan_many_dft( rank, n, howmany, &
            &self%cmat2_many(1)%c, inembed, istride, idist, &
            &self%cmat2_many(1)%c, onembed, ostride, odist, FFTW_FORWARD, plan_flags)
        if( .not. c_associated(self%plan_fwd1_many) ) THROW_HARD('FFTW failed to create plan_fwd1_many')
        ! joint continuous evaluator: objective + d/dsx + d/dsy sections in
        ! one batched execution over 3*nk contiguous columns
        howmany = int(3 * self%nk, c_int)
        self%plan_fwd3_many = fftwf_plan_many_dft( rank, n, howmany, &
            &self%cmat_joint_many(1)%c, inembed, istride, idist, &
            &self%cmat_joint_many(1)%c, onembed, ostride, odist, FFTW_FORWARD, plan_flags)
        if( .not. c_associated(self%plan_fwd3_many) ) THROW_HARD('FFTW failed to create plan_fwd3_many')
        howmany = int(self%nk, c_int)
        ! Input complex length is (n/2+1) = pftsz+1
        inembed(1) = int(self%pftsz+1, c_int)
        idist      = int(self%pftsz+1, c_int)
        ! Output real is in-place, but FFTW still wants the logical "n" length.
        ! We use the same in-place padding convention as your existing code (nrots+2),
        ! but for plan_many we pass onembed=n (FFTW uses stride/dist to walk outputs).
        self%plan_bwd1_single = fftwf_plan_dft_c2r_1d( int(self%nrots, c_int), &
            &self%crvec1(1)%c, self%crvec1(1)%r, plan_flags )
        if( .not. c_associated(self%plan_bwd1_single) ) THROW_HARD('FFTW failed to create plan_bwd1_single')
        ! Plan the many R2C transforms for CTF2 memoization
        rank       = 1_c_int
        n(1)       = int(self%nrots, c_int)
        howmany    = int(self%nk, c_int)
        ! Input real layout: (nrots+2, nk) with padding
        inembed(1) = int(self%nrots, c_int)
        istride    = 1_c_int
        idist      = int(self%nrots+2, c_int)
        ! Output complex layout: (pftsz+1, nk)
        onembed(1) = int(self%pftsz+1, c_int)
        ostride    = 1_c_int
        odist      = int(self%pftsz+1, c_int)
        self%plan_mem_r2c_many = fftwf_plan_many_dft_r2c( rank, n, howmany, &
            &self%crmat1_many(1)%r, inembed, istride, idist, &
            &self%crmat1_many(1)%c, onembed, ostride, odist, plan_flags )
        if( .not. c_associated(self%plan_mem_r2c_many) ) THROW_HARD('FFTW failed to create plan_mem_r2c_many')
        if( present(nmany_refs) )then
            if( nmany_refs < 1 )then
                THROW_HARD('Invalid nmany_refs: '//int2str(nmany_refs))
            endif
            ! R2C plan & memory for 1 particle to all refs evaluations
            allocate(self%crmat_many(nthr_team))
            do ithr = 1,nthr_team
                ! Allocate complex storage for (pftsz+1) * nmany_refs transforms
                self%crmat_many(ithr)%p = fftwf_alloc_complex(int((self%pftsz+1) * nmany_refs, c_size_t))
                ! Complex view: (pftsz+1, nmany_refs)
                call c_f_pointer(self%crmat_many(ithr)%p, self%crmat_many(ithr)%c, [self%pftsz+1, nmany_refs])
                ! Real in-place view on same memory: (nrots+2, nmany_refs)
                call c_f_pointer(self%crmat_many(ithr)%p, self%crmat_many(ithr)%r, [self%nrots+2, nmany_refs])
            enddo
            n(1)       = int(self%nrots, c_int)
            howmany    = int(nmany_refs, c_int)
            onembed(1) = n(1)
            odist      = int(self%nrots+2, c_int)
            idist      = int(self%pftsz+1, c_int)
            inembed(1) = idist
            self%plan_bwd_many_refs = fftwf_plan_many_dft_c2r( 1_c_int, n, howmany, &
                                    &self%crmat_many(1)%c, inembed, 1_c_int, idist, &
                                    &self%crmat_many(1)%r, onembed, 1_c_int, odist, plan_flags )
            if( .not. c_associated(self%plan_bwd_many_refs) ) THROW_HARD('FFTW failed to create plan_bwd_many_refs')
        endif
        if( self%benchmark_measure_fft )then
            call system_clock(plan_end)
            write(logfhandle,'(a,f12.6)') 'FFTW memo planning seconds: ', real(plan_end-plan_start,dp)/real(clock_rate,dp)
        endif
        ! the block kernel's work and plan, planned as the others (and kept in the wisdom below)
        call self%new_block_work(nthr_team, plan_flags)
        ! Retain FFTW wisdom
        if( .not. l_fixed_seed )then
            wsdm_ret = fftwf_export_wisdom_to_filename(fft_wisdoms_fname)
            if( wsdm_ret == 0 )then
                write (*, *) 'Error: could not write FFTW3 wisdom file! Check permissions.'
            endif
        endif
        deallocate(fft_wisdoms_fname)
    end subroutine allocate_memo_workspace

    module subroutine kill_memo_ptcls(self)
        class(polarft_calc), intent(inout) :: self
        if( allocated(self%ft_ptcl_ctf) )    deallocate(self%ft_ptcl_ctf,self%ft_ctf2)
        if( allocated(self%ft_ptcl_terms) )  deallocate(self%ft_ptcl_terms)
        if( allocated(self%ft_ptcl_wterms) ) deallocate(self%ft_ptcl_wterms)
    end subroutine kill_memo_ptcls

    module subroutine kill_memo_refs(self)
        class(polarft_calc), intent(inout) :: self
        if( allocated(self%ft_ref_terms) ) deallocate(self%ft_ref_terms)
    end subroutine kill_memo_refs

    module subroutine kill_memo_workspace(self)
        class(polarft_calc), intent(inout) :: self
        integer :: ithr
        if( allocated(self%cmat2_many) )then
            do ithr = 1,size(self%drvec)
                call fftw_free( self%drvec(ithr)%p)
                call fftwf_free(self%cmat2_many(ithr)%p)
                call fftwf_free(self%cmat_joint_many(ithr)%p)
                call fftwf_free(self%crmat1_many(ithr)%p)
                call fftwf_free(self%crvec1(ithr)%p)
            enddo
            deallocate(self%drvec, self%cmat2_many, self%cmat_joint_many, self%crmat1_many, self%crvec1)
            call fftwf_destroy_plan(self%plan_mem_r2c_many)
            call fftwf_destroy_plan(self%plan_fwd1_many)
            call fftwf_destroy_plan(self%plan_fwd3_many)
            call fftwf_destroy_plan(self%plan_bwd1_single)
        endif
        if( allocated(self%crmat_many) )then
            do ithr = 1,size(self%crmat_many)
                call fftwf_free(self%crmat_many(ithr)%p)
            enddo
            deallocate(self%crmat_many)
            call fftwf_destroy_plan(self%plan_bwd_many_refs)
        endif
        call self%kill_block_work
        ! the rows of shifted particles share the block kernel's work and plan
        call self%kill_shiftrows
    end subroutine kill_memo_workspace

end submodule simple_polarft_memo
