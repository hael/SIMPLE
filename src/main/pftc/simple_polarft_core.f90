!@descr: polarft class core submodule: object lifecycle etc.
submodule (simple_polarft_calc) simple_polarft_core
#include "simple_local_flags.inc"
implicit none

contains

    ! ===== CORE (new, kill, setters, getters, pointer helpers) =====

    module subroutine new(self, params, nrefs, pfromto, kfromto, nmany_refs, fftw_measure)
        use simple_rnd, only: has_global_seed
        class(polarft_calc), target,   intent(inout) :: self
        class(parameters),   target,   intent(in)    :: params
        integer,                       intent(in)    :: nrefs
        integer,                       intent(in)    :: pfromto(2), kfromto(2)
        integer,             optional, intent(in)    :: nmany_refs
        logical,             optional, intent(in)    :: fftw_measure
        real(sp), allocatable :: polar_here(:)
        real(dp) :: A(2)
        integer  :: irot, k, ithr, i, nthr_team
        logical  :: even_dims, test(2)
        call self%kill
        self%benchmark_measure_fft = .false.
        if( present(fftw_measure) )then
            if( has_global_seed() ) self%benchmark_measure_fft = fftw_measure
        endif
        ! per-thread work buffers, one per thread of the team in use
        nthr_team = 1
        !$ nthr_team = omp_get_max_threads()
        ! set params pointer
        self%p_ptr      => params
        ! set particle index range
        self%pfromto    =  pfromto
        ! set band-pass Fourier index limits
        self%kfromto    =  kfromto
        self%nk         =  self%kfromto(2) - self%kfromto(1) + 1
        ! set particle PFTs interpolation limit
        self%interpklim =  fdim(self%p_ptr%box_crop) - 1
        ! error check
        if( self%kfromto(1) < 1 .or. self%kfromto(1) > self%kfromto(2) )then
            write(logfhandle,*) 'kfromto: ', self%kfromto
            THROW_HARD('invalid kfromto; new')
        endif
        if( self%kfromto(2) > self%interpklim )then
            write(logfhandle,*) 'kfromto(2), interpklim, box_crop: ', self%kfromto(2), self%interpklim, self%p_ptr%box_crop
            THROW_HARD('kfromto exceeds cropped interpolation range; new')
        endif
        if( self%pfromto(2) - self%pfromto(1) + 1 < 1 )then
            write(logfhandle,*) 'pfromto: ', self%pfromto(1), self%pfromto(2)
            THROW_HARD ('nptcls (# of particles) must be > 0; new')
        endif
        if( nrefs < 1 )then
            write(logfhandle,*) 'nrefs: ', nrefs
            THROW_HARD ('nrefs (# of reference sections) must be > 0; new')
        endif
        self%ldim = [self%p_ptr%box,self%p_ptr%box,1] !< logical dimensions of original cartesian image
        test      = .false.
        test(1)   = is_even(self%ldim(1))
        test(2)   = is_even(self%ldim(2))
        even_dims = all(test)
        if( .not. even_dims )then
            write(logfhandle,*) 'self%ldim: ', self%ldim
            THROW_HARD ('only even logical dims supported; new')
        endif
        ! set constants
        self%nptcls = self%pfromto(2) - self%pfromto(1) + 1 !< the total number of particles in partition
        self%nrefs  = nrefs !< the number of references (logically indexded [1,nrefs])
        if( params%pftsz < 1 ) THROW_HARD('Illegal value for params%pftsz')
        self%pftsz  = params%pftsz !< size of reference (number of vectors used for matching,determined by radius of molecule)
        self%nrots  = 2 * self%pftsz !< number of in-plane rotations for one pft  (pftsz*2)
        ! generate polar coordinates
        allocate( self%polar(2,self%kfromto(1):self%interpklim,self%nrots),&
                    &self%angtab(self%nrots), polar_here(2*self%nrots))
        self%dang = twopi/real(self%nrots)
        do irot=1,self%nrots
            self%angtab(irot) = real(irot-1)*self%dang
            ! cycling over non-redundant logical dimensions
            do k=self%kfromto(1),self%interpklim
                self%polar(1,k,irot) =  sin(self%angtab(irot))*real(k) ! h-coordinate
                self%polar(2,k,irot) = -cos(self%angtab(irot))*real(k) ! k-coordinate
            end do
            ! for k = 1
            polar_here(irot)            =  sin(real(self%angtab(irot)))
            polar_here(irot+self%nrots) = -cos(real(self%angtab(irot)))
            ! angle (in degrees) from now
            self%angtab(irot) = rad2deg(self%angtab(irot))
        end do
        self%dang = rad2deg(self%dang)
        ! index translation table
        allocate( self%pinds(self%pfromto(1):self%pfromto(2)), self%iseven(1:self%nptcls))
        self%pinds  = (/(i,i=1,self%nptcls)/)
        self%iseven = .true.
        ! generate the argument transfer constants for shifting reference polarfts
        allocate( self%argtransf(self%nrots,self%kfromto(1):self%interpklim), self%argtransf_shellone(self%nrots) )
        A = DPI / (real(self%ldim(1:2),dp)/2._dp) ! argument transfer normalization: 2 pi/n, odd boxes too
        ! shell = 1
        self%argtransf_shellone(:self%pftsz  ) = real(polar_here(:self%pftsz),dp)                        * A(1) ! x-part
        self%argtransf_shellone(self%pftsz+1:) = real(polar_here(self%nrots+1:self%nrots+self%pftsz),dp) * A(2) ! y-part
        ! all shells in resolution range
        self%argtransf(:self%pftsz,:)     = transpose(real(self%polar(1,self%kfromto(1):self%interpklim,:self%pftsz),dp)) * A(1) ! h-part
        self%argtransf(self%pftsz + 1:,:) = transpose(real(self%polar(2,self%kfromto(1):self%interpklim,:self%pftsz),dp)) * A(2) ! k-part
        ! allocate others
        allocate(self%pfts_refs(self%pftsz,self%kfromto(1):self%interpklim,self%nrefs,N_REF_PARITIES),&
                &self%pfts_ptcls(self%pftsz,self%kfromto(1):self%interpklim,1:self%nptcls),&
                &self%ctfmats(self%pftsz,self%kfromto(1):self%interpklim,1:self%nptcls),&
                &self%sqsums_ptcls(1:self%nptcls),self%ksqsums_ptcls(1:self%nptcls),self%wsqsums_ptcls(1:self%nptcls),&
                &self%kshell_sqsums_ptcls(self%kfromto(1):self%kfromto(2),1:self%nptcls),&
                &self%heap_vars(nthr_team))
        do ithr=1,nthr_team
            allocate(self%heap_vars(ithr)%shvec(self%pftsz),&
                    &self%heap_vars(ithr)%shmat(self%pftsz,self%kfromto(1):self%interpklim),&
                    &self%heap_vars(ithr)%pft_ref_8(self%pftsz,self%kfromto(1):self%kfromto(2)),&
                    &self%heap_vars(ithr)%pft_ref_tmp_8(self%pftsz,self%kfromto(1):self%kfromto(2)),&
                    &self%heap_vars(ithr)%pft_ref_aln_8(self%pftsz,self%kfromto(1):self%kfromto(2)),&
                    &self%heap_vars(ithr)%shmat_8(self%pftsz,self%kfromto(1):self%interpklim),&
                    &self%heap_vars(ithr)%rot_dists(self%nrots), self%heap_vars(ithr)%rot_cdf(self%nrots),&
                    &self%heap_vars(ithr)%joint_coeffs(self%pftsz+1,3),&
                    &self%heap_vars(ithr)%inframe_inc(self%pftsz),self%heap_vars(ithr)%inframe_arg(self%pftsz,3),&
                    &self%heap_vars(ithr)%joint_curv_8(self%pftsz,self%kfromto(1):self%kfromto(2),3))
        end do
        self%pfts_refs      = zero
        self%pfts_ptcls     = zero
        self%sqsums_ptcls        = 0.d0
        self%ksqsums_ptcls       = 0.d0
        self%wsqsums_ptcls       = 0.d0
        self%kshell_sqsums_ptcls = 0.d0
        ! CTF
        self%ctfmats = 1.0
        self%with_ctf = .false.
        if( self%p_ptr%ctf .ne. 'no' ) self%with_ctf = .true.
        ! Eagerly initialize memoization buffers/plans at construction time.
        call self%allocate_memo_workspace(nmany_refs=nmany_refs)
        call self%alloc_memo_ptcls
        call self%alloc_memo_refs
        ! flag existence
        self%existence = .true.
    end subroutine new

    module subroutine kill(self)
        class(polarft_calc), intent(inout) :: self
        integer :: ithr
        if( self%existence )then
            do ithr=1,size(self%heap_vars)
                deallocate(self%heap_vars(ithr)%shvec,&
                    &self%heap_vars(ithr)%shmat,&
                    &self%heap_vars(ithr)%pft_ref_8,self%heap_vars(ithr)%pft_ref_tmp_8,&
                    &self%heap_vars(ithr)%pft_ref_aln_8,&
                    &self%heap_vars(ithr)%shmat_8,&
                    &self%heap_vars(ithr)%rot_dists,self%heap_vars(ithr)%rot_cdf,&
                    &self%heap_vars(ithr)%joint_coeffs,&
                    &self%heap_vars(ithr)%inframe_inc,self%heap_vars(ithr)%inframe_arg,&
                    &self%heap_vars(ithr)%joint_curv_8)
            end do
            if( allocated(self%ctfmats) ) deallocate(self%ctfmats)
            deallocate(self%sqsums_ptcls, self%ksqsums_ptcls, self%wsqsums_ptcls, &
                &self%kshell_sqsums_ptcls, self%angtab,&
                &self%argtransf, self%pfts_ptcls, self%polar, self%pfts_refs,&
                &self%iseven, self%pinds, self%heap_vars, self%argtransf_shellone)
            call self%kill_memo_ptcls
            call self%kill_memo_refs
            call self%kill_memo_workspace
            call self%kill_shiftmap
            nullify(self%sigma2_noise)
            if( allocated(self%sigma2_wk)  ) deallocate(self%sigma2_wk)
            if( allocated(self%sigma2_wk8) ) deallocate(self%sigma2_wk8)
            self%p_ptr => null()
            self%existence = .false.
        endif
        self%l_rnd_scope     = .false.
        self%ptcl_gen        = 0_int64
        self%ptcl_gen_memo   = -1_int64
        self%sigma2_gen_memo = -1_int64
        nullify(self%sigma2_gen)
        if( allocated(self%device) )then
            call self%device%kill
            deallocate(self%device)
        endif
        self%device_required = .false.
        self%ref_gen         = 0_int64
        ! ref_life is kept: a tile opened before this kill does not pass for one of the calculator made next
    end subroutine kill

    !> Takes the calculator's device for the GPU route (the caller's is left unallocated), after new and before
    !! memoize_refs, which loads it. required: a refused load stops; otherwise the calculator drops the device, says
    !! why in the log and stays on the CPU route
    module subroutine adopt_device( self, device, required )
        class(polarft_calc),             intent(inout) :: self
        class(pftc_device), allocatable, intent(inout) :: device
        logical,                         intent(in)    :: required
        if( .not. self%existence ) THROW_HARD('a device is adopted after new; polarft_calc%adopt_device')
        if( self%ref_gen > 0_int64 ) THROW_HARD('a device is adopted before memoize_refs; polarft_calc%adopt_device')
        if( .not. allocated(device) ) THROW_HARD('no device given; polarft_calc%adopt_device')
        if( allocated(self%device) ) THROW_HARD('the calculator holds a device already; polarft_calc%adopt_device')
        call move_alloc(device, self%device)
        self%device_required = required
    end subroutine adopt_device

    !> whether the calculator holds a device: the GPU route
    module logical function on_device( self )
        class(polarft_calc), intent(in) :: self
        on_device = allocated(self%device)
    end function on_device

    !> the device's line for a log; 'no device' on the CPU route
    module function describe_device( self ) result( line )
        class(polarft_calc), intent(in) :: self
        character(len=:), allocatable :: line
        if( allocated(self%device) )then
            line = self%device%describe()
        else
            line = 'no device'
        endif
    end function describe_device

    module subroutine reallocate_ptcls(self, nptcls, pinds)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: nptcls
        integer,             intent(in)    :: pinds(nptcls)
        integer :: i,iptcl
        self%pfromto(1) = minval(pinds)
        self%pfromto(2) = maxval(pinds)
        if( allocated(self%pinds) ) deallocate(self%pinds)
        if( self%nptcls == nptcls )then
            ! just need to update particles indexing
        else
            ! re-index & reallocate
            self%nptcls = nptcls
            call self%kill_memo_ptcls
            if( allocated(self%sqsums_ptcls) ) deallocate(self%sqsums_ptcls)
            if( allocated(self%ksqsums_ptcls)) deallocate(self%ksqsums_ptcls)
            if( allocated(self%wsqsums_ptcls)) deallocate(self%wsqsums_ptcls)
            if( allocated(self%kshell_sqsums_ptcls)) deallocate(self%kshell_sqsums_ptcls)
            if( allocated(self%iseven) )       deallocate(self%iseven)
            if( allocated(self%pfts_ptcls) )   deallocate(self%pfts_ptcls)
            if( allocated(self%ctfmats) )      deallocate(self%ctfmats)
            allocate( self%pfts_ptcls(self%pftsz,self%kfromto(1):self%interpklim,1:self%nptcls),&
                     &self%ctfmats(self%pftsz,self%kfromto(1):self%interpklim,1:self%nptcls),&
                     &self%sqsums_ptcls(1:self%nptcls),self%ksqsums_ptcls(1:self%nptcls),&
                     &self%wsqsums_ptcls(1:self%nptcls),self%iseven(1:self%nptcls),&
                     &self%kshell_sqsums_ptcls(self%kfromto(1):self%kfromto(2),1:self%nptcls))
            self%kshell_sqsums_ptcls = 0.d0
            call self%alloc_memo_ptcls
        endif
        self%pfts_ptcls    = zero
        self%ctfmats       = 1.0
        self%sqsums_ptcls  = 0.d0
        self%ksqsums_ptcls = 0.d0
        self%wsqsums_ptcls = 0.d0
        self%iseven        = .true.
        allocate(self%pinds(self%pfromto(1):self%pfromto(2)), source=0)
        do i = 1,self%nptcls
            iptcl = pinds(i)
            self%pinds( iptcl ) = i
        enddo
        call self%bump_ptcl_gen
    end subroutine reallocate_ptcls

    module subroutine set_ref_pft(self, iref, pft, iseven)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref
        complex(sp),         intent(in)    :: pft(self%pftsz,self%kfromto(1):self%interpklim)
        logical,             intent(in)    :: iseven
        integer :: ieo
        ieo = merge(REF_EVEN, REF_ODD, iseven)
        self%pfts_refs(:,:,iref,ieo) = pft
    end subroutine set_ref_pft

    module subroutine set_ptcl_pft(self, iptcl, pft)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
        complex(sp),         intent(in)    :: pft(self%pftsz,self%kfromto(1):self%interpklim)
        self%pfts_ptcls(:,:,self%pinds(iptcl)) = pft
        call self%memoize_sqsum_ptcl(iptcl)
        call self%bump_ptcl_gen
    end subroutine set_ptcl_pft

    !> one particle's |CTF| on the polar grid (the tests' angularly varying CTF; production fills every particle's
    !! from the project, create_polar_absctfmats); turns the CTF on
    module subroutine set_ptcl_ctfmat(self, iptcl, ctfmat)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
        real(sp),            intent(in)    :: ctfmat(self%pftsz,self%kfromto(1):self%interpklim)
        self%ctfmats(:,:,self%pinds(iptcl)) = ctfmat
        self%with_ctf = .true.
        call self%bump_ptcl_gen
    end subroutine set_ptcl_ctfmat

    module subroutine polarize_ref_pft(self, img, iref, iseven, pdim, oversamp)
        class(polarft_calc), intent(inout) :: self
        class(image),        intent(in)    :: img
        integer,             intent(in)    :: iref, pdim(3)
        logical,             intent(in)    :: iseven, oversamp
        integer :: ieo
        call assert_polarize_pdim(self, pdim, 'polarize_ref_pft')
        if( iref < 1 .or. iref > self%nrefs ) THROW_HARD('iref out of range; polarize_ref_pft')
        ieo = merge(REF_EVEN, REF_ODD, iseven)
        if( oversamp )then
            call img%polarize_oversamp(pdim, self%pfts_refs(:,pdim(2):pdim(3),iref,ieo))
        else
            call img%polarize(pdim, self%pfts_refs(:,pdim(2):pdim(3),iref,ieo))
        endif
    end subroutine polarize_ref_pft

    module subroutine polarize_ptcl_pft(self, img, iptcl, pdim, oversamp)
        class(polarft_calc), intent(inout) :: self
        class(image),        intent(in)    :: img
        integer,             intent(in)    :: iptcl, pdim(3)
        logical,             intent(in)    :: oversamp
        call assert_polarize_pdim(self, pdim, 'polarize_ptcl_pft')
        if( iptcl < self%pfromto(1) .or. iptcl > self%pfromto(2) ) THROW_HARD('iptcl out of range; polarize_ptcl_pft')
        if( self%pinds(iptcl) < 1 .or. self%pinds(iptcl) > self%nptcls ) THROW_HARD('particle not indexed; polarize_ptcl_pft')
        if( oversamp )then
            call img%polarize_oversamp(pdim, self%pfts_ptcls(:,pdim(2):pdim(3),self%pinds(iptcl)))
        else
            call img%polarize(pdim, self%pfts_ptcls(:,pdim(2):pdim(3),self%pinds(iptcl)))
        endif
        call self%memoize_sqsum_ptcl(iptcl)
        call self%bump_ptcl_gen
    end subroutine polarize_ptcl_pft

    subroutine assert_polarize_pdim(self, pdim, caller)
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: pdim(3)
        character(len=*),    intent(in) :: caller
        if( pdim(1) /= self%pftsz ) THROW_HARD('pft size mismatch; '//caller)
        if( pdim(2) /= self%kfromto(1) ) THROW_HARD('k lower bound mismatch; '//caller)
        if( pdim(3) < self%kfromto(1) .or. pdim(3) > self%interpklim ) THROW_HARD('k upper bound mismatch; '//caller)
    end subroutine assert_polarize_pdim

    module pure subroutine set_ref_fcomp(self, iref, irot, k, comp, iseven)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, irot, k
        complex(sp),         intent(in)    :: comp
        logical,             intent(in)    :: iseven
        self%pfts_refs(irot,k,iref,merge(REF_EVEN, REF_ODD, iseven)) = comp
    end subroutine set_ref_fcomp

    module subroutine set_ptcl_fcomp(self, iptcl, irot, k, comp)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl, irot, k
        complex(sp),         intent(in)    :: comp
        self%pfts_ptcls(irot,k,self%pinds(iptcl)) = comp
        call self%bump_ptcl_gen
    end subroutine set_ptcl_fcomp

    module subroutine cp_even2odd_ref(self, iref)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref
        self%pfts_refs(:,:,iref,REF_ODD) = self%pfts_refs(:,:,iref,REF_EVEN)
    end subroutine cp_even2odd_ref

    module subroutine cp_odd2even_ref(self, iref)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref
        self%pfts_refs(:,:,iref,REF_EVEN) = self%pfts_refs(:,:,iref,REF_ODD)
    end subroutine cp_odd2even_ref

    module subroutine cp_refs(self, self2)
        class(polarft_calc), intent(inout) :: self, self2
        self%pfts_refs = self2%pfts_refs
    end subroutine cp_refs

    module subroutine cp_even_ref2ptcl(self, iref, iptcl)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        self%pfts_ptcls(:,:,self%pinds(iptcl)) = self%pfts_refs(:,:,iref,REF_EVEN)
        call self%memoize_sqsum_ptcl(self%pinds(iptcl))
        call self%bump_ptcl_gen
    end subroutine cp_even_ref2ptcl

    module subroutine set_eo(self, iptcl, is_even)
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
        logical,             intent(in)    :: is_even
        self%iseven(self%pinds(iptcl)) = is_even
    end subroutine set_eo

    !> the scope of the keyed posterior draws (gen_posterior_val, gen_posterior_val_bank, shiftmap_draw)
    module subroutine set_rnd_scope(self, scope)
        class(polarft_calc), intent(inout) :: self
        type(rnd_key),       intent(in)    :: scope
        self%rnd_scope   = scope
        self%l_rnd_scope = .true.
    end subroutine set_rnd_scope

    module subroutine assign_sigma2_noise(self, sigma2_noise, spectra_gen)
        class(polarft_calc),                 intent(inout) :: self
        real,           allocatable, target, intent(inout) :: sigma2_noise(:,:)
        integer(int64), optional, target,    intent(inout) :: spectra_gen
        if( size(sigma2_noise,2) /= 2 ) THROW_HARD('sigma2 must hold one spectrum per even/odd half')
        self%sigma2_noise => sigma2_noise
        ! the owner's generation of the spectra: a score on spectra newer than the weights stops
        nullify(self%sigma2_gen)
        if( present(spectra_gen) ) self%sigma2_gen => spectra_gen
        ! the weights of the spectra as they are now; whoever fills them later refreshes the weights
        call self%memoize_sigma2_weights
    end subroutine assign_sigma2_noise

    module subroutine vol_pad2ref_pfts_opt(self, vol_pad, eulspace, state, iseven, device)
        use simple_projector,           only: projector
        use simple_projector_device,    only: projector_device
        use simple_projector_pft_batch, only: fproject_polar_batch_opt
        class(polarft_calc),               intent(inout) :: self
        class(projector),                  intent(in)    :: vol_pad
        class(oris),                       intent(in)    :: eulspace
        integer,                           intent(in)    :: state
        logical,                           intent(in)    :: iseven
        class(projector_device), optional, intent(inout) :: device
        integer :: iref_from, iref_to, kproj(2), ieo
        if( state < 1 .or. state > self%p_ptr%nstates ) THROW_HARD('state out of range in vol_pad2ref_pfts_opt')
        if( trim(self%p_ptr%mirr_proj) == 'yes' )then
            if( self%p_ptr%nspace < 1 ) THROW_HARD('mirrored reference banks require positive nspace')
            if( mod(self%nrefs,self%p_ptr%nspace) /= 0 ) THROW_HARD('mirrored references must contain complete nspace banks')
        endif
        iref_from = (state - 1) * self%p_ptr%nspace + 1
        iref_to   = iref_from + self%p_ptr%nspace - 1
        kproj     = self%kfromto
        ieo       = merge(REF_EVEN, REF_ODD, iseven)
        if( iref_to > self%nrefs ) THROW_HARD('reference range exceeds allocated bank in vol_pad2ref_pfts_opt')
        call fproject_polar_batch_opt(vol_pad, eulspace, self%p_ptr%nspace, self, &
            &self%pfts_refs(:, kproj(1):kproj(2), iref_from:iref_to, ieo), trim(self%p_ptr%mirr_proj)=='yes', device)
    end subroutine vol_pad2ref_pfts_opt

    !> the bytes of the reference bank new allocates: both halves of nrefs references, pftsz rotations, shells kfrom to
    !! the interpolation limit of the cropped box
    pure module function polarft_refs_bytes( pftsz, kfrom, box_crop, nrefs ) result( nbytes )
        integer, intent(in) :: pftsz, kfrom, box_crop, nrefs
        integer(int64) :: nbytes
        nbytes = 8_int64 * int(N_REF_PARITIES, int64) * int(pftsz, int64) * int(fdim(box_crop) - kfrom, int64) * &
            &int(nrefs, int64)
    end function polarft_refs_bytes

end submodule simple_polarft_core
