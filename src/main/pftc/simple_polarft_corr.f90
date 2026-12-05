!@descr: polarft class submodule for objective function evaluations
submodule (simple_polarft_calc) simple_polarft_corr
use simple_defs, only: DTWOPI
use simple_eul_prob_tab_utils, only: sample_bounded_dists, sample_power_dists, draw_posterior_row, posterior_temperature
use simple_rnd,                only: rnd_keyed, rnd_draw_key, RND_FAM_INPL
use simple_linalg,             only: cdotc_sub
#include "simple_local_flags.inc"
implicit none

contains

    !> acc(p) = sum_k conj(g(k,p)) t(k,p) over n shell terms of the bins 1..np, one BLAS dot product per bin: the
    !! reference terms g and the particle terms t keep the shells of a bin contiguous
    module subroutine term_sums( n, np, g, ldg, t, ldt, acc )
        use, intrinsic :: iso_c_binding, only: c_int
        integer,     intent(in)    :: n, np, ldg, ldt
        complex(sp), intent(in)    :: g(ldg,*), t(ldt,*)
        complex(sp), intent(inout) :: acc(np)
        integer :: p
        do p = 1,np
            call cdotc_sub(int(n,c_int), g(1,p), 1_c_int, t(1,p), 1_c_int, acc(p))
        enddo
    end subroutine term_sums

    module subroutine calc_frc( self, iref, iptcl, irot, shvec, frc )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl, irot
        real(sp),            intent(in)    :: shvec(2)
        real(sp),            intent(out)   :: frc(self%kfromto(1):self%kfromto(2))
        complex(dp), pointer :: pft_ref(:,:), shmat(:,:), pft_rot_ref(:,:)
        real(dp)             :: sumsqref, sumsqptcl, denom, num
        integer              :: k, ithr, i, ieo
        i    =  self%pinds(iptcl)
        ithr = omp_get_thread_num() + 1
        pft_ref     => self%heap_vars(ithr)%pft_ref_8
        pft_rot_ref => self%heap_vars(ithr)%pft_ref_tmp_8
        shmat       => self%heap_vars(ithr)%shmat_8
        ieo          = merge(REF_EVEN, REF_ODD, self%iseven(i))
        pft_ref      = self%pfts_refs(:,self%kfromto(1):self%kfromto(2),iref,ieo)
        call self%gen_shmat4aln_8(ithr, real(shvec,dp), shmat)
        pft_ref = pft_ref * shmat(:,:self%kfromto(2))
        call self%rotate_ref_8(pft_ref, irot, pft_rot_ref)
        pft_rot_ref = pft_rot_ref * real(self%ctfmats(:,:self%kfromto(2),i),dp)
        do k = self%kfromto(1),self%kfromto(2)
            num       = real(sum(pft_rot_ref(:,k)       * conjg(self%pfts_ptcls(:,k,i))),dp)
            sumsqptcl = real(sum(self%pfts_ptcls(:,k,i) * conjg(self%pfts_ptcls(:,k,i))),dp)
            sumsqref  = real(sum(pft_rot_ref(:,k)       * conjg(pft_rot_ref(:,k))),dp)
            denom     = sumsqptcl * sumsqref
            if( denom < 1.d-16 )then
                frc(k) = 0.
            else
                frc(k) = real(num / sqrt(denom))
            endif
        end do
    end subroutine calc_frc

    module subroutine gen_objfun_vals( self, iref, iptcl, shift, vals )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        real(sp),            intent(in)    :: shift(2)
        real(sp),            intent(out)   :: vals(self%nrots)
         select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                call self%gen_corrs(iref, iptcl, shift, vals)
            case(OBJFUN_EUCLID)
                call self%gen_euclids(iref, iptcl, shift, vals)
        end select
    end subroutine gen_objfun_vals

    module subroutine gen_best_objfun_val( self, iref, iptcl, shift, dist, irot )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        real(sp),            intent(in)    :: shift(2)
        real(sp),            intent(out)   :: dist
        integer,             intent(out)   :: irot
        select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                THROW_HARD('gen_best_objfun_val not implemented for OBJFUN_CC')
            case(OBJFUN_EUCLID)
                call self%gen_best_euclid_val(iref, iptcl, shift, dist, irot)
        end select
    end subroutine gen_best_objfun_val

    module subroutine gen_prob_objfun_val( self, iref, iptcl, shift, athres_ub, prob_athres, dist, irot, pvec_sorted, sorted_inds )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        real(sp),            intent(in)    :: shift(2)
        real(sp),            intent(in)    :: athres_ub, prob_athres
        real(sp),            intent(out)   :: dist
        integer,             intent(out)   :: irot
        real(sp),            intent(inout) :: pvec_sorted(self%nrots)
        integer,             intent(inout) :: sorted_inds(self%nrots)
        select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                THROW_HARD('gen_prob_objfun_val not implemented for OBJFUN_CC')
            case(OBJFUN_EUCLID)
                call self%gen_prob_euclid_val(iref, iptcl, shift, athres_ub, prob_athres, dist, irot, pvec_sorted, sorted_inds)
        end select
    end subroutine gen_prob_objfun_val

    module subroutine gen_prob_power_objfun_val( self, iref, iptcl, shift, power, nsample, dist, corr, irot,&
        &pvec_sorted, sorted_inds )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl, nsample
        real(sp),            intent(in)    :: shift(2)
        real(sp),            intent(in)    :: power
        real(sp),            intent(out)   :: dist, corr
        integer,             intent(out)   :: irot
        real(sp),            intent(inout) :: pvec_sorted(self%nrots)
        integer,             intent(inout) :: sorted_inds(self%nrots)
        select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                THROW_HARD('gen_prob_power_objfun_val not implemented for OBJFUN_CC')
            case(OBJFUN_EUCLID)
                call self%gen_prob_power_euclid_val(iref, iptcl, shift, power, nsample, dist, corr, irot, &
                    &pvec_sorted, sorted_inds)
        end select
    end subroutine gen_prob_power_objfun_val

    module subroutine gen_corrs( self, iref, iptcl, shift, cc )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(sp),                    intent(in)            :: shift(2)
        real(sp),                    intent(out)           :: cc(self%nrots)
        complex(sp), pointer :: shmat(:,:)
        real(sp)             :: shift_mag_sq
        integer              :: i, ithr, k, kk, k0, ieo
        call self%check_ptcl_memo
        ithr    =  omp_get_thread_num() + 1
        i       =  self%pinds(iptcl)
        k0      =  self%kfromto(1)
        ieo     =  merge(REF_EVEN, REF_ODD, self%iseven(i))
        shmat   => self%heap_vars(ithr)%shmat
        ! IFFT( sum_k FT(CTF2) x FT(REF2) )
        call term_sums(self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk,&
            &self%ft_ptcl_terms(1,1,i), 2*self%nk, self%crvec1(ithr)%c)
        call fftwf_execute_dft_c2r(self%plan_bwd1_single, self%crvec1(ithr)%c, self%crvec1(ithr)%r)
        cc = self%crvec1(ithr)%r(1:self%nrots)
        ! IFFT( sum_k FT(X.CTF) x FT(S.REF)* ), the memoized FT(REF) when there is no shift
        shift_mag_sq = shift(1)*shift(1) + shift(2)*shift(2)
        if( shift_mag_sq > SHERRSQ )then
            call self%gen_shmat4aln(ithr, shift, shmat)
            do k = self%kfromto(1), self%kfromto(2)
                kk = k - k0 + 1
                self%cmat2_many(ithr)%c(1:self%pftsz,kk) = shmat(:,k) * self%pfts_refs(:,k,iref,ieo)
                self%cmat2_many(ithr)%c(self%pftsz+1:self%nrots,kk) = &
                    conjg(self%cmat2_many(ithr)%c(1:self%pftsz,kk))
            enddo
            call fftwf_execute_dft(self%plan_fwd1_many, self%cmat2_many(ithr)%c, self%cmat2_many(ithr)%c)
            call cc_sums(self%pftsz+1, self%nrots, self%nk, self%ft_ptcl_ctf(:,:,i), self%cmat2_many(ithr)%c,&
                &self%crvec1(ithr)%c)
        else
            call term_sums(self%nk, self%pftsz+1, self%ft_ref_terms(self%nk+1,1,iref,ieo), 2*self%nk,&
                &self%ft_ptcl_terms(self%nk+1,1,i), 2*self%nk, self%crvec1(ithr)%c)
        endif
        call fftwf_execute_dft_c2r(self%plan_bwd1_single, self%crvec1(ithr)%c, self%crvec1(ithr)%r)
        ! Final correlation computation
        cc = self%crvec1(ithr)%r(1:self%nrots) / &
            &sqrt(cc * real(self%sqsums_ptcls(i), sp) * real(2*self%nrots, sp))
    end subroutine gen_corrs

    module subroutine gen_euclids( self, iref, iptcl, shift, euclids )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(sp),                    intent(in)            :: shift(2)
        real(sp),                    intent(out)           :: euclids(self%nrots)
        real(sp) :: raw_losses(self%nrots)
        real(dp) :: direct_loss, direct_grad(2)
        integer  :: irot
        ! Preserve the historical matcher score: the shared implementation
        ! returns the normalized loss L, while this legacy API returns exp(-L).
        call gen_raw_euclid_vals_impl(self, iref, iptcl, shift, raw_losses)
        do irot = 1, self%nrots
            if( raw_losses(irot) < 0._sp )then
                call self%gen_raw_euclid_grad_for_rot_8(iref, iptcl, real(shift,dp), irot, &
                    &direct_loss, direct_grad)
                raw_losses(irot) = real(max(0.d0, direct_loss),sp)
            endif
        enddo
        euclids = exp(-raw_losses)
    end subroutine gen_euclids

    ! Private implementation of the classical Euclidean score.
    !
    ! All mutable FFT work arrays are per-OpenMP-thread.  In particular,
    ! crvec1(ithr) aliases one FFT allocation as complex input and real output;
    ! heap_vars(ithr)%shmat and cmat2_many(ithr) hold shifted-reference work.
    ! Keep the thread index local to this call.  Sharing these buffers across
    ! threads can corrupt FFT state and cause a late segmentation fault.
    subroutine gen_raw_euclid_vals_impl( self, iref, iptcl, shift, losses )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(sp),                    intent(in)            :: shift(2)
        real(sp),                    intent(out)           :: losses(self%nrots)
        complex(sp), pointer :: shmat(:,:)
        real(dp)             :: ptcl_sqsum
        real(sp)             :: A_sp, shift_mag_sq
        integer              :: k, i, ithr, kk, k0, ieo, ih
        call self%check_ptcl_memo
        call self%check_euclid_weights
        ithr         =  omp_get_thread_num() + 1
        i            =  self%pinds(iptcl)
        ih = merge(1, 2, self%iseven(i))
        k0           =  self%kfromto(1)
        ieo          =  merge(REF_EVEN, REF_ODD, self%iseven(i))
        ptcl_sqsum   =  self%wsqsum_ptcl_now(iptcl)
        shmat        => self%heap_vars(ithr)%shmat
        shift_mag_sq = shift(1)*shift(1) + shift(2)*shift(2)
        if ( shift_mag_sq > SHERRSQ ) then
            ! Reference is shifted first
            call self%gen_shmat4aln(ithr, shift, shmat)
            ! Shift reference
            do k = self%kfromto(1), self%kfromto(2)
                kk = k - k0 + 1
                self%cmat2_many(ithr)%c(1:self%pftsz,kk) = shmat(:,k) * self%pfts_refs(:,k,iref,ieo)
                self%cmat2_many(ithr)%c(self%pftsz+1:self%nrots,kk) = &
                    conjg(self%cmat2_many(ithr)%c(1:self%pftsz,kk))
            enddo
            ! Calculate FT(S.REF)
            call fftwf_execute_dft(self%plan_fwd1_many, self%cmat2_many(ithr)%c, self%cmat2_many(ithr)%c)
            ! sum_k w_k * (FT(CTF2) x FT(REF2) - 2*FT(X.CTF) x FT(S.REF)*): the reference power from the memoised
            ! terms, the cross term shell by shell
            call term_sums(self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk,&
                &self%ft_ptcl_wterms(1,1,i), 2*self%nk, self%crvec1(ithr)%c)
            call euclid_cross_sums(self%pftsz+1, self%pftsz+1, self%nrots, self%nk, self%ft_ptcl_ctf(:,:,i),&
                &self%cmat2_many(ithr)%c, self%sigma2_wk(:,ih), self%crvec1(ithr)%c)
        else
            ! The reference is not shifted: sum_k w_k * (FT(CTF2) x FT(REF2) - 2*FT(X.CTF) x FT(REF)*) is one dot
            ! product per bin of the memoised terms
            call term_sums(2*self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk,&
                &self%ft_ptcl_wterms(1,1,i), 2*self%nk, self%crvec1(ithr)%c)
        endif
        A_sp = real(ptcl_sqsum * real(2*self%nrots, dp), sp)
        ! IFFT
        call fftwf_execute_dft_c2r(self%plan_bwd1_single, self%crvec1(ithr)%c, self%crvec1(ithr)%r)
        ! Normalize the shared raw Euclidean residual.  The IFFT contains the
        ! reference and cross terms; adding one restores the complete
        ! normalized squared residual:
        !
        !   L_r = 1 + crvec1_r / (wsqsums_ptcl * 2*nrots).
        !
        ! Do not exponentiate here: continuous optimization consumes the raw
        ! loss, while gen_euclids applies the legacy monotone score transform
        ! in its wrapper above.
        ! For each discrete rotation r, expose the finite Gaussian loss
        !
        !   L_r = sum_k w_k |X_k - CTF_k R_r S_s A_k|^2 / wsqsum(X).
        !
        ! The leading one is the normalized particle-only term; crvec1 holds
        ! the reference and cross terms.  Streaming selection takes argmin L_r
        ! without SoftMax, top-K truncation, or an exponentiation.
        losses(1:self%nrots) = 1. + self%crvec1(ithr)%r(1:self%nrots) / A_sp
    end subroutine gen_raw_euclid_vals_impl

    !> cross=.true. scores against the other half's reference; the particle's own noise weights (ih) and
    !! self-term are unchanged (prob_post_diag: the posterior against a reference the particle did not enter)
    subroutine gen_euclid_crvec( self, iref, iptcl, shift, norm, ithr, cross )
        class(polarft_calc),         target, intent(inout)          :: self
        integer,                     intent(in)                     :: iref, iptcl
        real(sp),                    intent(in)                     :: shift(2)
        real(dp),                    intent(out)                    :: norm
        integer,                     intent(out)                    :: ithr
        logical,                     optional,           intent(in) :: cross
        complex(sp), pointer :: shmat(:,:)
        real(sp)             :: shift_mag_sq
        integer              :: k, i, kk, k0, ieo, ih
        call self%check_ptcl_memo
        call self%check_euclid_weights
        ithr         = omp_get_thread_num() + 1
        i            = self%pinds(iptcl)
        ih = merge(1, 2, self%iseven(i))
        k0           = self%kfromto(1)
        ieo          = merge(REF_EVEN, REF_ODD, self%iseven(i))
        if( present(cross) )then
            if( cross ) ieo = merge(REF_ODD, REF_EVEN, self%iseven(i))
        endif
        norm         = self%wsqsum_ptcl_now(iptcl) * real(2*self%nrots, dp)
        shmat        => self%heap_vars(ithr)%shmat
        shift_mag_sq = shift(1)*shift(1) + shift(2)*shift(2)
        if( shift_mag_sq > SHERRSQ )then
            call self%gen_shmat4aln(ithr, shift, shmat)
            do k = self%kfromto(1), self%kfromto(2)
                kk = k - k0 + 1
                self%cmat2_many(ithr)%c(1:self%pftsz,kk) = shmat(:,k) * self%pfts_refs(:,k,iref,ieo)
                self%cmat2_many(ithr)%c(self%pftsz+1:self%nrots,kk) = &
                    conjg(self%cmat2_many(ithr)%c(1:self%pftsz,kk))
            enddo
            call fftwf_execute_dft(self%plan_fwd1_many, self%cmat2_many(ithr)%c, self%cmat2_many(ithr)%c)
            ! the reference power from the memoised terms, the cross term against the shifted reference
            call term_sums(self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk,&
                &self%ft_ptcl_wterms(1,1,i), 2*self%nk, self%crvec1(ithr)%c)
            call euclid_cross_sums(self%pftsz+1, self%pftsz+1, self%nrots, self%nk, self%ft_ptcl_ctf(:,:,i),&
                &self%cmat2_many(ithr)%c, self%sigma2_wk(:,ih), self%crvec1(ithr)%c)
        else
            call term_sums(2*self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk,&
                &self%ft_ptcl_wterms(1,1,i), 2*self%nk, self%crvec1(ithr)%c)
        endif
        call fftwf_execute_dft_c2r(self%plan_bwd1_single, self%crvec1(ithr)%c, self%crvec1(ithr)%r)
    end subroutine gen_euclid_crvec

    !> acc(p) = acc(p) - 2 sum_k w_k FT(X.CTF) x FT(REF)* over the angular bins 1..np, the cross term against a
    !! reference transformed on the fly (ref: bins by shells), one shell per call of euclid_cross_shell: with the shell
    !! loop around the bin loop in one procedure gcc unroll-and-jams two shells, which on x86 vectorizes with lane
    !! permutes and reads twice the memory streams
    subroutine euclid_cross_sums( np, n1, ldr, nk, xctf, ref, wk, acc )
        integer,     intent(in)    :: np, n1, ldr, nk
        complex(sp), intent(in)    :: xctf(n1,nk), ref(ldr,nk)
        real(sp),    intent(in)    :: wk(nk)
        complex(sp), intent(inout) :: acc(n1)
        integer :: kk
        do kk = 1,nk
            call euclid_cross_shell(np, xctf(:,kk), ref(:,kk), wk(kk), acc)
        enddo
    end subroutine euclid_cross_sums

    !> One shell of euclid_cross_sums: plain array dummies, unit stride and no overlap; the weight single precision
    !! as the data (sigma2_wk), so the loop runs at the full single-precision vector width
    subroutine euclid_cross_shell( np, xctf, ref, wk, acc )
        integer,     intent(in)    :: np
        complex(sp), intent(in)    :: xctf(np), ref(np)
        real(sp),    intent(in)    :: wk
        complex(sp), intent(inout) :: acc(np)
        integer :: p
        do p = 1,np
            acc(p) = acc(p) - wk * (2.0 * xctf(p) * conjg(ref(p)))
        enddo
    end subroutine euclid_cross_shell

    !> The euclid distances of the n rotations from the inverse FFT r of gen_euclid_crvec, huge above -log(TINY).
    !! Single precision, the reciprocal of norm and the bound rounded once; a select, not if/else, lets the loop vectorize
    module subroutine euclid_dists_from_crvec( n, r, norm, dists )
        integer,  intent(in)  :: n
        real(sp), intent(in)  :: r(n)
        real(dp), intent(in)  :: norm
        real(sp), intent(out) :: dists(n)
        real(sp) :: rnorm, vmax, v
        integer  :: p
        rnorm = real(1.d0 / norm, sp)
        vmax  = real(-log(real(TINY,dp)), sp)
        do p = 1,n
            v        = 1. + r(p) * rnorm
            dists(p) = merge(huge(dists), v, v > vmax)
        enddo
    end subroutine euclid_dists_from_crvec

    module subroutine gen_best_euclid_val( self, iref, iptcl, shift, dist, irot )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(sp),                    intent(in)            :: shift(2)
        real(sp),                    intent(out)           :: dist
        integer,                     intent(out)           :: irot
        real(dp) :: norm
        integer  :: ithr, p
        call gen_euclid_crvec(self, iref, iptcl, shift, norm, ithr)
        call euclid_dists_from_crvec(self%nrots, self%crvec1(ithr)%r, norm, self%heap_vars(ithr)%rot_dists)
        irot = 1
        dist = self%heap_vars(ithr)%rot_dists(1)
        do p = 2,self%nrots
            if( self%heap_vars(ithr)%rot_dists(p) < dist )then
                irot = p
                dist = self%heap_vars(ithr)%rot_dists(p)
            endif
        enddo
    end subroutine gen_best_euclid_val

    module subroutine gen_best_euclid_val_cross( self, iref, iptcl, shift, dist, irot )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(sp),                    intent(in)            :: shift(2)
        real(sp),                    intent(out)           :: dist
        integer,                     intent(out)           :: irot
        real(dp) :: norm
        integer  :: ithr, p
        call gen_euclid_crvec(self, iref, iptcl, shift, norm, ithr, cross=.true.)
        call euclid_dists_from_crvec(self%nrots, self%crvec1(ithr)%r, norm, self%heap_vars(ithr)%rot_dists)
        irot = 1
        dist = self%heap_vars(ithr)%rot_dists(1)
        do p = 2,self%nrots
            if( self%heap_vars(ithr)%rot_dists(p) < dist )then
                irot = p
                dist = self%heap_vars(ithr)%rot_dists(p)
            endif
        enddo
    end subroutine gen_best_euclid_val_cross

    !> The Euclidean loss at one grid rotation irot and shift (the kernel's own frame: the reference is
    !! shifted, then rotated), own slot or, with cross, the other half's; huge outside 1..nrots
    module subroutine gen_euclid_val_at( self, iref, iptcl, shift, irot, dist, cross )
        class(polarft_calc),         target, intent(inout)          :: self
        integer,                     intent(in)                     :: iref, iptcl, irot
        real(sp),                    intent(in)                     :: shift(2)
        real(sp),                    intent(out)                    :: dist
        logical,                     optional,           intent(in) :: cross
        real(dp) :: norm
        integer  :: ithr
        logical  :: l_cross
        l_cross = .false.
        if( present(cross) ) l_cross = cross
        dist = huge(dist)
        if( irot < 1 .or. irot > self%nrots ) return
        call gen_euclid_crvec(self, iref, iptcl, shift, norm, ithr, cross=l_cross)
        call euclid_dists_from_crvec(self%nrots, self%crvec1(ithr)%r, norm, self%heap_vars(ithr)%rot_dists)
        dist = self%heap_vars(ithr)%rot_dists(irot)
    end subroutine gen_euclid_val_at

    !> The Euclidean loss of a bank entry (the particle shifted by its particle-frame seed, memoize_shifted_ptcl)
    !! at its best grid rotation, own slot or, with cross, the other half's: the deterministic row of the
    !! pose-posterior diagnostic at the seed the production search scored at. Every Euclidean kernel sums the
    !! angular Nyquist bin.
    module subroutine gen_best_euclid_val_bank( self, iref, iptcl, bank, dist, irot, cross )
        class(polarft_calc),         target, intent(inout)          :: self
        integer,                     intent(in)                     :: iref, iptcl
        complex(sp),                 intent(in)                     :: bank(:,:)
        real(sp),                    intent(out)                    :: dist
        integer,                     intent(out)                    :: irot
        logical,                     optional,           intent(in) :: cross
        real(dp) :: norm
        integer  :: ithr, p
        logical  :: l_cross
        l_cross = .false.
        if( present(cross) ) l_cross = cross
        call gen_euclid_crvec_bank(self, iref, iptcl, bank, norm, ithr, cross=l_cross)
        call euclid_dists_from_crvec(self%nrots, self%crvec1(ithr)%r, norm, self%heap_vars(ithr)%rot_dists)
        irot = 1
        dist = self%heap_vars(ithr)%rot_dists(1)
        do p = 2,self%nrots
            if( self%heap_vars(ithr)%rot_dists(p) < dist )then
                irot = p
                dist = self%heap_vars(ithr)%rot_dists(p)
            endif
        enddo
    end subroutine gen_best_euclid_val_bank

    !> The Euclidean loss of a bank entry at one grid rotation, own slot or the other half's; huge outside 1..nrots
    module subroutine gen_euclid_val_at_bank( self, iref, iptcl, bank, irot, dist, cross )
        class(polarft_calc),         target, intent(inout)          :: self
        integer,                     intent(in)                     :: iref, iptcl, irot
        complex(sp),                 intent(in)                     :: bank(:,:)
        real(sp),                    intent(out)                    :: dist
        logical,                     optional,           intent(in) :: cross
        real(dp) :: norm
        integer  :: ithr
        logical  :: l_cross
        l_cross = .false.
        if( present(cross) ) l_cross = cross
        dist = huge(dist)
        if( irot < 1 .or. irot > self%nrots ) return
        call gen_euclid_crvec_bank(self, iref, iptcl, bank, norm, ithr, cross=l_cross)
        call euclid_dists_from_crvec(self%nrots, self%crvec1(ithr)%r, norm, self%heap_vars(ithr)%rot_dists)
        dist = self%heap_vars(ithr)%rot_dists(irot)
    end subroutine gen_euclid_val_at_bank

    !> whether the two half slots of reference iref hold the same section (solve3D's LP-set stages put one
    !! merged map in both, so a cross-slot score is then the same reference; prob_post_diag records it)
    module logical function ref_slots_identical( self, iref )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: iref
        ref_slots_identical = .false.
        if( .not. allocated(self%pfts_refs) ) return
        if( iref < 1 .or. iref > self%nrefs ) return
        ref_slots_identical = all(self%pfts_refs(:,:,iref,REF_EVEN) == self%pfts_refs(:,:,iref,REF_ODD))
    end function ref_slots_identical

    !> The temperature every in-plane posterior draw of particle iptcl runs at (the probability tables' fills): the
    !! Gaussian noise model's pi wsqsum / (2 pftsz) from the memoized self-term under the current sigma2
    !! (posterior_temperature) times the iteration's tempering factor prob_beta (T_eff = beta T, below one hotter),
    !! the one factor every draw of the tables runs at, so the annealing tail cools the in-plane draws with the
    !! direction and class draws. The tables keep the untempered value with the row
    module real function ptcl_posterior_temp( self, iptcl )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: iptcl
        ptcl_posterior_temp = self%p_ptr%prob_beta * posterior_temperature(self%wsqsum_ptcl_now(iptcl), self%pftsz)
    end function ptcl_posterior_temp

    module subroutine gen_prob_euclid_val( self, iref, iptcl, shift, athres_ub, prob_athres, dist, irot, pvec_sorted, sorted_inds )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(sp),                    intent(in)            :: shift(2)
        real(sp),                    intent(in)            :: athres_ub, prob_athres
        real(sp),                    intent(out)           :: dist
        integer,                     intent(out)           :: irot
        real(sp),                    intent(inout)         :: pvec_sorted(self%nrots)
        integer,                     intent(inout)         :: sorted_inds(self%nrots)
        real(dp)    :: norm
        integer     :: ithr
        call gen_euclid_crvec(self, iref, iptcl, shift, norm, ithr)
        call euclid_dists_from_crvec(self%nrots, self%crvec1(ithr)%r, norm, self%heap_vars(ithr)%rot_dists)
        call sample_bounded_dists(self%nrots, self%heap_vars(ithr)%rot_dists, athres_ub, prob_athres, dist, irot,&
            &pvec_sorted, sorted_inds)
    end subroutine gen_prob_euclid_val

    module subroutine gen_prob_power_euclid_val( self, iref, iptcl, shift, power, nsample, dist, corr, irot,&
        &pvec_sorted, sorted_inds )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl, nsample
        real(sp),                    intent(in)            :: shift(2)
        real(sp),                    intent(in)            :: power
        real(sp),                    intent(out)           :: dist, corr
        integer,                     intent(out)           :: irot
        real(sp),                    intent(inout)         :: pvec_sorted(self%nrots)
        integer,                     intent(inout)         :: sorted_inds(self%nrots)
        real(dp) :: norm
        integer  :: ithr
        call gen_euclid_crvec(self, iref, iptcl, shift, norm, ithr)
        call euclid_dists_from_crvec(self%nrots, self%crvec1(ithr)%r, norm, self%heap_vars(ithr)%rot_dists)
        call sample_power_dists(self%nrots, self%heap_vars(ithr)%rot_dists, power, nsample, dist, corr, irot,&
            &pvec_sorted, sorted_inds, self%heap_vars(ithr)%rot_cdf)
    end subroutine gen_prob_power_euclid_val

    ! Kernels of a particle bank entry (memoize_shifted_ptcl): the shifted particle against the unshifted
    ! memoised reference, so there is no reference shift and no shift matrix. The cross term sums the angular
    ! Nyquist bin (p = 1..pftsz+1), as every Euclidean kernel does, which makes the loss exact against the true
    ! shifted loss.

    !> cross=.true. scores the bank entry against the other half's reference (prob_post_diag), as gen_euclid_crvec
    subroutine gen_euclid_crvec_bank( self, iref, iptcl, bank, norm, ithr, cross )
        class(polarft_calc), intent(inout)          :: self
        integer,             intent(in)             :: iref, iptcl
        complex(sp),         intent(in)             :: bank(:,:)
        real(dp),            intent(out)            :: norm
        integer,             intent(out)            :: ithr
        logical,             optional,   intent(in) :: cross
        integer :: i, ieo
        call self%check_ptcl_memo
        call self%check_euclid_weights
        if( size(bank,1) /= 2*self%nk .or. size(bank,2) /= self%pftsz+1 ) THROW_HARD('the bank has the wrong shape')
        ithr = omp_get_thread_num() + 1
        i    = self%pinds(iptcl)
        ieo  = merge(REF_EVEN, REF_ODD, self%iseven(i))
        if( present(cross) )then
            if( cross ) ieo = merge(REF_ODD, REF_EVEN, self%iseven(i))
        endif
        norm = self%wsqsum_ptcl_now(iptcl) * real(2*self%nrots, dp)
        ! the bank holds the particle's terms: both sums are one dot product per bin
        call term_sums(2*self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk, bank, 2*self%nk,&
            &self%crvec1(ithr)%c)
        call fftwf_execute_dft_c2r(self%plan_bwd1_single, self%crvec1(ithr)%c, self%crvec1(ithr)%r)
    end subroutine gen_euclid_crvec_bank

    subroutine gen_corrs_bank( self, iref, iptcl, bank, cc )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        complex(sp),         intent(in)    :: bank(2*self%nk,self%pftsz+1)
        real(sp),            intent(out)   :: cc(self%nrots)
        integer :: i, ithr, ieo
        call self%check_ptcl_memo
        ithr = omp_get_thread_num() + 1
        i    = self%pinds(iptcl)
        ieo  = merge(REF_EVEN, REF_ODD, self%iseven(i))
        ! IFFT( sum_k FT(CTF2) x FT(REF2) )
        call term_sums(self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk, bank, 2*self%nk,&
            &self%crvec1(ithr)%c)
        call fftwf_execute_dft_c2r(self%plan_bwd1_single, self%crvec1(ithr)%c, self%crvec1(ithr)%r)
        cc = self%crvec1(ithr)%r(1:self%nrots)
        ! IFFT( sum_k FT(S.X.CTF) x FT(REF)* )
        call term_sums(self%nk, self%pftsz+1, self%ft_ref_terms(self%nk+1,1,iref,ieo), 2*self%nk,&
            &bank(self%nk+1,1), 2*self%nk, self%crvec1(ithr)%c)
        call fftwf_execute_dft_c2r(self%plan_bwd1_single, self%crvec1(ithr)%c, self%crvec1(ithr)%r)
        cc = self%crvec1(ithr)%r(1:self%nrots) / &
            &sqrt(cc * real(self%sqsums_ptcls(i), sp) * real(2*self%nrots, sp))
    end subroutine gen_corrs_bank

    !> sum_k a_k x b_k* over the n1 angular bins into acc, the cc cross term against a reference transformed on the
    !! fly (b: bins by shells), two shells per call of cc_shells_sum (a shell loop here would be unroll-and-jammed,
    !! see euclid_cross_sums)
    subroutine cc_sums( n1, ldb, nk, a, b, acc )
        integer,     intent(in)    :: n1, ldb, nk
        complex(sp), intent(in)    :: a(n1,nk), b(ldb,nk)
        complex(sp), intent(inout) :: acc(n1)
        integer :: kk
        acc = cmplx(0.,0.,kind=sp)
        do kk = 1,nk-1,2
            call cc_shells_sum(n1, ldb, 2, a(:,kk:kk+1), b(:,kk:kk+1), acc)
        enddo
        if( mod(nk,2) == 1 ) call cc_shells_sum(n1, ldb, 1, a(:,nk:nk), b(:,nk:nk), acc)
    end subroutine cc_sums

    !> One or two shells of cc_sums in one pass over acc, summed in shell order; plain array dummies
    subroutine cc_shells_sum( n1, ldb, ns, a, b, acc )
        integer,     intent(in)    :: n1, ldb, ns
        complex(sp), intent(in)    :: a(n1,ns), b(ldb,ns)
        complex(sp), intent(inout) :: acc(n1)
        integer :: p
        if( ns == 2 )then
            do p = 1,n1
                acc(p) = (acc(p) + a(p,1) * conjg(b(p,1))) + a(p,2) * conjg(b(p,2))
            enddo
        else
            acc = acc + a(:,1) * conjg(b(1:n1,1))
        endif
    end subroutine cc_shells_sum

    !> The objective over all rotations (gen_objfun_vals' convention: exp(-loss) for Euclid, cc) of a bank entry.
    module subroutine gen_objfun_vals_bank( self, iref, iptcl, bank, vals )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        complex(sp),         intent(in)    :: bank(:,:)
        real(sp),            intent(out)   :: vals(self%nrots)
        real(dp) :: norm, v
        integer  :: ithr, irot
        if( size(bank,1) /= 2*self%nk .or. size(bank,2) /= self%pftsz+1 ) THROW_HARD('the bank has the wrong shape')
        select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                call gen_corrs_bank(self, iref, iptcl, bank, vals)
            case(OBJFUN_EUCLID)
                call gen_euclid_crvec_bank(self, iref, iptcl, bank, norm, ithr)
                do irot = 1,self%nrots
                    ! the loss is a squared residual: a negative value is rounding
                    v = max(0.d0, 1.d0 + real(self%crvec1(ithr)%r(irot), dp) / norm)
                    vals(irot) = real(exp(-v), sp)
                enddo
        end select
    end subroutine gen_objfun_vals_bank

    !> The row the posterior draws run over: the Euclidean loss of reference iref against the particle shifted by
    !! shift (the shifted-reference kernel) at every grid rotation, the invalid marker where the loss is not finite
    !! (euclid_dists_from_crvec). The posterior draws below compute this row into the thread's buffer and draw
    !! from it; the bench and the testers read it through here. objfun=euclid only.
    module subroutine gen_euclid_dists( self, iref, iptcl, shift, dists )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(sp),                    intent(in)            :: shift(2)
        real(sp),                    intent(out)           :: dists(self%nrots)
        real(dp) :: norm
        integer  :: ithr
        if( self%p_ptr%cc_objfun /= OBJFUN_EUCLID ) THROW_HARD('gen_euclid_dists requires objfun=euclid')
        call gen_euclid_crvec(self, iref, iptcl, shift, norm, ithr)
        call euclid_dists_from_crvec(self%nrots, self%crvec1(ithr)%r, norm, dists)
    end subroutine gen_euclid_dists

    !> gen_euclid_dists for a bank entry (the particle shifted once by its seed, with the angular Nyquist bin)
    module subroutine gen_euclid_dists_bank( self, iref, iptcl, bank, dists )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        complex(sp),         intent(in)    :: bank(:,:)
        real(sp),            intent(out)   :: dists(self%nrots)
        real(dp) :: norm
        integer  :: ithr
        if( self%p_ptr%cc_objfun /= OBJFUN_EUCLID ) THROW_HARD('gen_euclid_dists_bank requires objfun=euclid')
        call gen_euclid_crvec_bank(self, iref, iptcl, bank, norm, ithr)
        call euclid_dists_from_crvec(self%nrots, self%crvec1(ithr)%r, norm, dists)
    end subroutine gen_euclid_dists_bank

    !> One in-plane rotation drawn from the posterior over the nrots Euclidean losses of reference iref against
    !! the particle shifted by shift (the shifted-reference kernel) at temperature temp (the probability tables'
    !! fill): p_r proportional to
    !! exp(-temp (L_r - L_min)) over every grid rotation, no angular threshold and no truncation to a best subset.
    !! dist is the drawn rotation's loss. objfun=euclid only: the temperature is the Gaussian noise model's
    !! (posterior_temperature). The draw's variate is keyed on the calculator's scope, the particle (the
    !! project index) and the reference: the same pair in the same pass draws the same variate on any thread.
    !! dmin, when present, takes the row's least loss over the rotations beside the draw (the map paths' origin:
    !! minimize_in_cell's origin_corr, as score_block_posterior's dmins)
    module subroutine gen_posterior_val( self, iref, iptcl, shift, temp, dist, irot, dmin )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(sp),                    intent(in)            :: shift(2), temp
        real(sp),                    intent(out)           :: dist
        integer,                     intent(out)           :: irot
        real(sp),          optional, intent(out)           :: dmin
        real(dp) :: norm, u
        integer  :: ithr
        if( self%p_ptr%cc_objfun /= OBJFUN_EUCLID ) THROW_HARD('gen_posterior_val requires objfun=euclid')
        if( .not. self%l_rnd_scope ) THROW_HARD('the posterior draw needs the calculator''s scope (set_rnd_scope); gen_posterior_val')
        u = rnd_keyed(rnd_draw_key(self%rnd_scope, iptcl, RND_FAM_INPL, reference=iref))
        call gen_euclid_crvec(self, iref, iptcl, shift, norm, ithr)
        call draw_posterior_crvec(self, ithr, norm, temp, u, dist, irot)
        if( present(dmin) ) dmin = minval(self%heap_vars(ithr)%rot_dists)
    end subroutine gen_posterior_val

    !> gen_posterior_val for a bank entry (the particle shifted once by its seed, with the angular Nyquist bin)
    module subroutine gen_posterior_val_bank( self, iref, iptcl, bank, temp, dist, irot, dmin )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        complex(sp),         intent(in)    :: bank(:,:)
        real(sp),            intent(in)    :: temp
        real(sp),            intent(out)   :: dist
        integer,             intent(out)   :: irot
        real(sp), optional,  intent(out)   :: dmin
        real(dp) :: norm, u
        integer  :: ithr
        if( self%p_ptr%cc_objfun /= OBJFUN_EUCLID ) THROW_HARD('gen_posterior_val_bank requires objfun=euclid')
        if( .not. self%l_rnd_scope ) THROW_HARD('the posterior draw needs the calculator''s scope (set_rnd_scope); gen_posterior_val_bank')
        u = rnd_keyed(rnd_draw_key(self%rnd_scope, iptcl, RND_FAM_INPL, reference=iref))
        call gen_euclid_crvec_bank(self, iref, iptcl, bank, norm, ithr)
        call draw_posterior_crvec(self, ithr, norm, temp, u, dist, irot)
        if( present(dmin) ) dmin = minval(self%heap_vars(ithr)%rot_dists)
    end subroutine gen_posterior_val_bank

    !> the posterior draw over the Euclidean distances of the calling thread's crvec1 (gen_euclid_crvec or its bank
    !! form) with the variate u
    subroutine draw_posterior_crvec( self, ithr, norm, temp, u, dist, irot )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: ithr
        real(dp),            intent(in)    :: norm, u
        real(sp),            intent(in)    :: temp
        real(sp),            intent(out)   :: dist
        integer,             intent(out)   :: irot
        call draw_posterior_rvec(self, ithr, self%crvec1(ithr)%r, norm, temp, u, dist, irot)
    end subroutine draw_posterior_crvec

    !> the posterior draw over the Euclidean distances of the inverse FFT r of one pair's sums (draw_posterior_crvec,
    !! the block kernel) with the variate u, rot_cdf the work array; a row without a valid rotation (every loss above
    !! -log(TINY)) returns rotation 1 at the invalid marker
    module subroutine draw_posterior_rvec( self, ithr, r, norm, temp, u, dist, irot )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: ithr
        real(sp),            intent(in)    :: r(self%nrots)
        real(dp),            intent(in)    :: norm, u
        real(sp),            intent(in)    :: temp
        real(sp),            intent(out)   :: dist
        integer,             intent(out)   :: irot
        call euclid_dists_from_crvec(self%nrots, r, norm, self%heap_vars(ithr)%rot_dists)
        call draw_posterior_row(self%nrots, self%heap_vars(ithr)%rot_dists, temp, self%heap_vars(ithr)%rot_cdf, u, irot, dist)
        if( irot < 1 )then
            irot = 1
            dist = huge(dist)
        endif
    end subroutine draw_posterior_rvec

    module real(dp) function gen_corr_for_rot_8_noshift( self, iref, iptcl, irot )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl, irot
        complex(dp), pointer :: pft_ref_8(:,:)
        integer              :: ithr, i, ieo
        i         = self%pinds(iptcl)
        ithr      = omp_get_thread_num() + 1
        pft_ref_8 => self%heap_vars(ithr)%pft_ref_8
        ieo       = merge(REF_EVEN, REF_ODD, self%iseven(i))
        pft_ref_8 = self%pfts_refs(:,self%kfromto(1):self%kfromto(2),iref,ieo)
        gen_corr_for_rot_8_noshift = 0.d0
        select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                gen_corr_for_rot_8_noshift = self%gen_corr_cc_for_rot_8_noshift(pft_ref_8, i, irot)
            case(OBJFUN_EUCLID)
                gen_corr_for_rot_8_noshift = self%gen_euclid_for_rot_8_noshift(pft_ref_8, iptcl, irot)
        end select
    end function gen_corr_for_rot_8_noshift

    module real(dp) function gen_corr_for_rot_8_shifted( self, iref, iptcl, shvec, irot )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(dp),                    intent(in)            :: shvec(2)
        integer,                     intent(in)            :: irot
        complex(dp), pointer :: pft_ref_8(:,:)
        integer              :: ithr, i, ieo
        i         = self%pinds(iptcl)
        ithr      = omp_get_thread_num() + 1
        pft_ref_8 => self%heap_vars(ithr)%pft_ref_8
        ieo       = merge(REF_EVEN, REF_ODD, self%iseven(i))
        pft_ref_8 = self%pfts_refs(:,self%kfromto(1):self%kfromto(2),iref,ieo)
        gen_corr_for_rot_8_shifted = 0.d0
        select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                gen_corr_for_rot_8_shifted = self%gen_corr_cc_for_rot_8_shifted(pft_ref_8, i, shvec, irot)
            case(OBJFUN_EUCLID)
                gen_corr_for_rot_8_shifted = self%gen_euclid_for_rot_8_shifted(pft_ref_8, iptcl, shvec, irot)
        end select
    end function gen_corr_for_rot_8_shifted

    module real(dp) function gen_corr_cc_for_rot_8_noshift( self, pft_ref, i, irot )
        class(polarft_calc),  intent(inout)          :: self
        complex(dp),          pointer, intent(inout) :: pft_ref(:,:)
        integer,              intent(in)             :: i, irot
        complex(dp) :: crefctf
        real(dp)    :: sqsum_ref, sqsumk, wk, fk
        integer     :: k, p, rp
        sqsum_ref = 0.d0
        gen_corr_cc_for_rot_8_noshift = 0.d0
        if( irot <= self%pftsz )then
            do k = self%kfromto(1),self%kfromto(2)
                sqsumk = 0.d0
                wk     = real(k, dp)
                fk     = 0.d0
                do p = 1, irot-1
                    ! rotation index
                    rp = p + self%pftsz - irot + 1
                    ! Rot(REFp).CTFp x PTCLp*
                    crefctf = conjg(pft_ref(rp,k)) * real(self%ctfmats(p,k,i),dp)
                    fk      = fk     + real(crefctf * conjg(self%pfts_ptcls(p,k,i)), dp)
                    ! |Rot(REFp).CTFp|^2
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                enddo
                do p = irot, self%pftsz
                    rp = p - irot + 1
                    crefctf = pft_ref(rp,k) * real(self%ctfmats(p,k,i),dp)
                    fk      = fk     + real(crefctf * conjg(self%pfts_ptcls(p,k,i)), dp)
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                enddo
                gen_corr_cc_for_rot_8_noshift = gen_corr_cc_for_rot_8_noshift + wk * fk
                sqsum_ref = sqsum_ref + wk * sqsumk
            enddo
        else
            do k = self%kfromto(1),self%kfromto(2)
                sqsumk = 0.d0
                wk     = real(k, dp)
                fk     = 0.d0
                do p = 1, irot-self%pftsz-1
                    rp = p + self%nrots - irot + 1
                    crefctf = pft_ref(rp,k) * real(self%ctfmats(p,k,i),dp)
                    fk      = fk     + real(crefctf * conjg(self%pfts_ptcls(p,k,i)), dp)
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                enddo
                do p = irot-self%pftsz, self%pftsz
                    rp = p - irot + self%pftsz + 1
                    crefctf = conjg(pft_ref(rp,k)) * real(self%ctfmats(p,k,i),dp)
                    fk      = fk     + real(crefctf * conjg(self%pfts_ptcls(p,k,i)), dp)
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                enddo
                gen_corr_cc_for_rot_8_noshift = gen_corr_cc_for_rot_8_noshift + wk * fk
                sqsum_ref = sqsum_ref + wk * sqsumk
            enddo
        endif
        gen_corr_cc_for_rot_8_noshift = gen_corr_cc_for_rot_8_noshift / sqrt(sqsum_ref * self%ksqsums_ptcls(i))
    end function gen_corr_cc_for_rot_8_noshift

    module real(dp) function gen_corr_cc_for_rot_8_shifted( self, pft_ref, i, shvec, irot )
        class(polarft_calc),         target, intent(inout)  :: self
        complex(dp),                 pointer, intent(inout) :: pft_ref(:,:)
        integer,                     intent(in)             :: i, irot
        real(dp),                    intent(in)             :: shvec(2)
        complex(dp), pointer :: shmat_8(:,:)
        complex(dp)          :: crefctf
        real(dp)             :: sqsum_ref, sqsumk, wk, fk
        integer              :: k, p, rp, ithr
        ithr      = omp_get_thread_num() + 1
        sqsum_ref = 0.d0
        shmat_8 => self%heap_vars(ithr)%shmat_8
        ! shift matrix
        call self%gen_shmat4aln_8(ithr, shvec, shmat_8)
        ! evaluation
        gen_corr_cc_for_rot_8_shifted = 0.d0
        if( irot <= self%pftsz )then
            do k = self%kfromto(1),self%kfromto(2)
                sqsumk = 0.d0
                wk     = real(k, dp)
                fk     = 0.d0
                do p = 1, irot-1
                    ! rotation index
                    rp = p + self%pftsz - irot + 1
                    ! Rot(REFp).CTFp x PTCLp*
                    crefctf = conjg(pft_ref(rp,k) * shmat_8(rp,k)) * real(self%ctfmats(p,k,i),dp)
                    fk      = fk     + real(crefctf * conjg(self%pfts_ptcls(p,k,i)), dp)
                    ! |Rot(REFp).CTFp|^2
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                enddo
                do p = irot, self%pftsz
                    rp = p - irot + 1
                    crefctf = pft_ref(rp,k) * shmat_8(rp,k) * real(self%ctfmats(p,k,i),dp)
                    fk      = fk     + real(crefctf * conjg(self%pfts_ptcls(p,k,i)), dp)
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                enddo
                gen_corr_cc_for_rot_8_shifted = gen_corr_cc_for_rot_8_shifted + wk * fk
                sqsum_ref = sqsum_ref + wk * sqsumk
            enddo
        else
            do k = self%kfromto(1),self%kfromto(2)
                sqsumk = 0.d0
                wk     = real(k, dp)
                fk     = 0.d0
                do p = 1, irot-self%pftsz-1
                    rp = p + self%nrots - irot + 1
                    crefctf = pft_ref(rp,k) * shmat_8(rp,k) * real(self%ctfmats(p,k,i),dp)
                    fk      = fk     + real(crefctf * conjg(self%pfts_ptcls(p,k,i)), dp)
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                enddo
                do p = irot-self%pftsz, self%pftsz
                    rp = p - irot + self%pftsz + 1
                    crefctf = conjg(pft_ref(rp,k) * shmat_8(rp,k)) * real(self%ctfmats(p,k,i),dp)
                    fk      = fk     + real(crefctf * conjg(self%pfts_ptcls(p,k,i)), dp)
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                enddo
                gen_corr_cc_for_rot_8_shifted = gen_corr_cc_for_rot_8_shifted + wk * fk
                sqsum_ref = sqsum_ref + wk * sqsumk
            enddo
        endif
        gen_corr_cc_for_rot_8_shifted = gen_corr_cc_for_rot_8_shifted / sqrt(sqsum_ref * self%ksqsums_ptcls(i))
    end function gen_corr_cc_for_rot_8_shifted

    module real(dp) function gen_euclid_for_rot_8_noshift( self, pft_ref, iptcl, irot )
        class(polarft_calc),         target, intent(inout)  :: self
        complex(dp),                 pointer, intent(inout) :: pft_ref(:,:)
        integer,                     intent(in)             :: iptcl, irot
        complex(dp) :: c
        real(dp)    :: sumsq, wk
        integer     :: ithr, p, rp, k, i, ih
        ithr = omp_get_thread_num() + 1
        i = self%pinds(iptcl)
        ih = merge(1, 2, self%iseven(i))
        gen_euclid_for_rot_8_noshift = 0.d0
        if( irot <= self%pftsz )then
            do k = self%kfromto(1),self%kfromto(2)
                wk    = self%sigma2_wk8(k,ih)
                sumsq = 0.d0
                do p = 1, irot-1
                    ! rotation index
                    rp = p + self%pftsz - irot + 1
                    !  Rot(REFp).CTFp - PTCLp
                    c  = conjg(pft_ref(rp,k)) * real(self%ctfmats(p,k,i),dp) - cmplx(self%pfts_ptcls(p,k,i),kind=dp)
                    ! SUMp | Rot(REFp).CTFp - PTCLp |^2
                    sumsq = sumsq + real(c * conjg(c), dp)
                enddo
                do p = irot, self%pftsz
                    rp = p - irot + 1
                    c  = pft_ref(rp,k) * real(self%ctfmats(p,k,i),dp) - cmplx(self%pfts_ptcls(p,k,i),kind=dp)
                    sumsq = sumsq + real(c * conjg(c), dp)
                enddo
                ! DIST^2 = SUMk weightk SUMp |Rot(REFkp).CTFkp - PTCLkp|^2
                gen_euclid_for_rot_8_noshift = gen_euclid_for_rot_8_noshift + wk * sumsq
            enddo
        else
            do k = self%kfromto(1),self%kfromto(2)
                wk    = self%sigma2_wk8(k,ih)
                sumsq = 0.d0
                do p = 1, irot-self%pftsz-1
                    rp = p + self%nrots - irot + 1
                    c  = pft_ref(rp,k) * real(self%ctfmats(p,k,i),dp) - cmplx(self%pfts_ptcls(p,k,i),kind=dp)
                    sumsq = sumsq + real(c * conjg(c), dp)
                enddo
                do p = irot-self%pftsz, self%pftsz
                    rp = p - irot + self%pftsz + 1
                    c  = conjg(pft_ref(rp,k)) * real(self%ctfmats(p,k,i),dp) - cmplx(self%pfts_ptcls(p,k,i),kind=dp)
                    sumsq = sumsq + real(c * conjg(c), dp)
                enddo
                ! accumulate weighted sum over k
                gen_euclid_for_rot_8_noshift = gen_euclid_for_rot_8_noshift + wk * sumsq
            enddo
        endif
        ! EUCL = EXP( -DIST^2 / |PTCL|^2 )
        gen_euclid_for_rot_8_noshift = exp(-gen_euclid_for_rot_8_noshift / self%wsqsums_ptcls(i))
    end function gen_euclid_for_rot_8_noshift

    module real(dp) function gen_euclid_for_rot_8_shifted( self, pft_ref, iptcl, shvec, irot )
        class(polarft_calc),         target, intent(inout)  :: self
        complex(dp),                 pointer, intent(inout) :: pft_ref(:,:)
        integer,                     intent(in)             :: iptcl, irot
        real(dp),                    intent(in)             :: shvec(2)
        complex(dp), pointer :: shmat_8(:,:)
        complex(dp)          :: c
        real(dp)             :: sumsq, wk
        integer              :: ithr, p, rp, k, i, ih
        ithr    = omp_get_thread_num() + 1
        i       = self%pinds(iptcl)
        ih = merge(1, 2, self%iseven(i))
        shmat_8 => self%heap_vars(ithr)%shmat_8
        call self%gen_shmat4aln_8(ithr, shvec, shmat_8)
        ! splitting both the compute based on irot and the loop avoids branching,
        ! and optimizes for memory access patterns & vectorization
        gen_euclid_for_rot_8_shifted = 0.d0
        if( irot <= self%pftsz )then
            do k = self%kfromto(1),self%kfromto(2)
                wk    = self%sigma2_wk8(k,ih)
                sumsq = 0.d0
                do p = 1, irot-1
                    ! rotation index
                    rp = p + self%pftsz - irot + 1
                    ! Rot(Shift(REFp))
                    c  = conjg(pft_ref(rp,k) * shmat_8(rp,k))
                    !  Rot(Shift(REFp)).CTFp - PTCLp
                    c  = c * real(self%ctfmats(p,k,i),dp) - cmplx(self%pfts_ptcls(p,k,i),kind=dp)
                    ! SUMp | Rot(Shift(REFp)).CTFp - PTCLp |^2
                    sumsq = sumsq + real(c * conjg(c), dp)
                enddo
                do p = irot, self%pftsz
                    rp = p - irot + 1
                    c  = pft_ref(rp,k) * shmat_8(rp,k)
                    c  = c * real(self%ctfmats(p,k,i),dp) - cmplx(self%pfts_ptcls(p,k,i),kind=dp)
                    sumsq = sumsq + real(c * conjg(c), dp)
                enddo
                ! DIST^2 = SUMk weightk SUMp |Rot(Shift(REFkp)).CTFkp - PTCLkp|^2
                gen_euclid_for_rot_8_shifted = gen_euclid_for_rot_8_shifted + wk * sumsq
            enddo
        else
            do k = self%kfromto(1),self%kfromto(2)
                wk    = self%sigma2_wk8(k,ih)
                sumsq = 0.d0
                do p = 1, irot-self%pftsz-1
                    rp = p + self%nrots - irot + 1
                    c  = pft_ref(rp,k) * shmat_8(rp,k)
                    c  = c * real(self%ctfmats(p,k,i),dp) - cmplx(self%pfts_ptcls(p,k,i),kind=dp)
                    sumsq = sumsq + real(c * conjg(c), dp)
                enddo
                do p = irot-self%pftsz, self%pftsz
                    rp = p - irot + self%pftsz + 1
                    c  = conjg(pft_ref(rp,k) * shmat_8(rp,k))
                    c  = c * real(self%ctfmats(p,k,i),dp) - cmplx(self%pfts_ptcls(p,k,i),kind=dp)
                    sumsq = sumsq + real(c * conjg(c), dp)
                enddo
                ! accumulate weighted sum over k
                gen_euclid_for_rot_8_shifted = gen_euclid_for_rot_8_shifted + wk * sumsq
            enddo
        endif
        ! EUCL = EXP( -DIST^2 / |PTCL|^2 )
        gen_euclid_for_rot_8_shifted = exp(-gen_euclid_for_rot_8_shifted / self%wsqsums_ptcls(i))
    end function gen_euclid_for_rot_8_shifted

    module subroutine gen_corr_cc_grad_for_rot_8( self, pft_ref, i, shvec, irot, f, grad )
        class(polarft_calc),         target, intent(inout)         :: self
        complex(dp),                 pointer,        intent(inout) :: pft_ref(:,:)
        integer,                     intent(in)                    :: i, irot
        real(dp),                    intent(in)                    :: shvec(2)
        real(dp),                    intent(out)                   :: f, grad(2)
        real(dp),    pointer :: argtransf(:,:)
        complex(dp), pointer :: shmat_8(:,:)
        complex(dp)          :: crefctf, cg, cptcl
        real(dp)             :: fk, wk, gkx, gky, sqsumk, sqsum, denom
        integer              :: k, ithr, p, rp
        ithr      = omp_get_thread_num() + 1
        denom     = self%wsqsums_ptcls(i)
        f         = 0.d0
        grad      = 0.d0
        sqsum     = 0.d0
        shmat_8   => self%heap_vars(ithr)%shmat_8
        argtransf => self%argtransf
        ! shift matrix
        call self%gen_shmat4aln_8(ithr, shvec, shmat_8)
        if( irot <= self%pftsz )then
            do k = self%kfromto(1),self%kfromto(2)
                fk     = 0.d0
                sqsumk = 0.d0
                gkx    = 0.d0
                gky    = 0.d0
                do p = 1, irot-1
                    ! rotation index
                    rp      = p + self%pftsz - irot + 1
                    ! Rot(Shift(REF)).CTF.PTCL*
                    crefctf = conjg(pft_ref(rp,k) * shmat_8(rp,k)) * real(self%ctfmats(p,k,i), dp)
                    cptcl   = conjg(cmplx(self%pfts_ptcls(p,k,i), kind=dp))
                    fk      = fk     + real(crefctf * cptcl, dp)
                    ! |Rot(Shift(REF)).CTF|^2
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                    ! gradient along x
                    cg      = cmplx(0.d0, -argtransf(rp,k), kind=dp) * crefctf
                    gkx     = gkx + real(cg * cptcl, dp)
                    ! gradient along y
                    cg      = cmplx(0.d0, -argtransf(self%pftsz+rp,k), kind=dp) * crefctf
                    gky     = gky + real(cg * cptcl, dp)
                enddo
                do p = irot, self%pftsz
                    rp      = p - irot + 1
                    crefctf = pft_ref(rp,k) * shmat_8(rp,k) * real(self%ctfmats(p,k,i), dp)
                    cptcl   = conjg(cmplx(self%pfts_ptcls(p,k,i), kind=dp))
                    fk      = fk     + real(crefctf * cptcl, dp)
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                    cg      = cmplx(0.d0, argtransf(rp,k), kind=dp) * crefctf
                    gkx     = gkx + real(cg * cptcl, dp)
                    cg      = cmplx(0.d0, argtransf(self%pftsz+rp,k), kind=dp) * crefctf
                    gky     = gky + real(cg * cptcl, dp)
                enddo
                wk      = real(k, dp)
                f       = f       + wk * fk
                sqsum   = sqsum   + wk * sqsumk
                grad(1) = grad(1) + wk * gkx
                grad(2) = grad(2) + wk * gky
            enddo
        else
            do k = self%kfromto(1),self%kfromto(2)
                fk     = 0.d0
                sqsumk = 0.d0
                gkx    = 0.d0
                gky    = 0.d0
                do p = 1, irot-self%pftsz-1
                    rp      = p + self%nrots - irot + 1
                    crefctf = pft_ref(rp,k) * shmat_8(rp,k) * real(self%ctfmats(p,k,i), dp)
                    cptcl   = conjg(cmplx(self%pfts_ptcls(p,k,i), kind=dp))
                    fk      = fk     + real(crefctf * cptcl, dp)
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                    cg      = cmplx(0.d0, argtransf(rp,k), kind=dp) * crefctf
                    gkx     = gkx + real(cg * cptcl, dp)
                    cg      = cmplx(0.d0, argtransf(self%pftsz+rp,k), kind=dp) * crefctf
                    gky     = gky + real(cg * cptcl, dp)
                enddo
                do p = irot-self%pftsz, self%pftsz
                    rp     = p - irot + self%pftsz + 1
                    crefctf = conjg(pft_ref(rp,k) * shmat_8(rp,k)) * real(self%ctfmats(p,k,i), dp)
                    cptcl   = conjg(cmplx(self%pfts_ptcls(p,k,i), kind=dp))
                    fk      = fk     + real(crefctf * cptcl, dp)
                    sqsumk  = sqsumk + real(crefctf * conjg(crefctf), dp)
                    cg      = cmplx(0.d0, -argtransf(rp,k), kind=dp) * crefctf
                    gkx     = gkx + real(cg * cptcl, dp)
                    cg      = cmplx(0.d0, -argtransf(self%pftsz+rp,k), kind=dp) * crefctf
                    gky     = gky + real(cg * cptcl, dp)
                enddo
                wk      = real(k, dp)
                f       = f       + wk * fk
                sqsum   = sqsum   + wk * sqsumk
                grad(1) = grad(1) + wk * gkx
                grad(2) = grad(2) + wk * gky
            enddo
        endif
        denom = sqrt(sqsum * self%ksqsums_ptcls(i))
        f     = f    / denom
        grad  = grad / denom
    end subroutine gen_corr_cc_grad_for_rot_8

    ! Shared weighted Fourier residual and shift-gradient accumulation.
    ! This helper deliberately returns the unnormalized residual.  The legacy
    ! routine below applies its established exp(-L) score conversion, while
    ! the stream-only wrapper above applies the finite raw-loss normalization.
    subroutine gen_euclid_residual_grad(self, pft_ref, iptcl, shvec, irot, f, grad)
        class(polarft_calc),          target, intent(inout)  :: self
        complex(dp),                  pointer, intent(inout) :: pft_ref(:,:)
        integer,                      intent(in)             :: iptcl, irot
        real(dp),                     intent(in)             :: shvec(2)
        real(dp),                     intent(out)            :: f, grad(2)
        real(dp),    pointer :: argtransf(:,:)
        complex(dp), pointer :: shmat_8(:,:)
        complex(dp)          :: crefctf, cdiff, cg
        real(dp)             :: fk, wk, gkx, gky
        integer              :: k, i, ithr, p, rp, ih

        ithr      = omp_get_thread_num() + 1
        i         = self%pinds(iptcl)
        ih = merge(1, 2, self%iseven(i))
        f         = 0.d0
        grad      = 0.d0
        argtransf => self%argtransf
        shmat_8 => self%heap_vars(ithr)%shmat_8
        call self%gen_shmat4aln_8(ithr, shvec, shmat_8)
        ! Splitting both computations by irot avoids branching in the inner
        ! loops and preserves the upstream memory-access/vectorization pattern.
        if( irot <= self%pftsz )then
            do k = self%kfromto(1),self%kfromto(2)
                fk = 0.d0; gkx = 0.d0; gky = 0.d0
                do p = 1, irot-1
                    rp = p + self%pftsz - irot + 1
                    ! |Rot(Shift(REF)).CTF - PTCL|^2
                    crefctf = conjg(pft_ref(rp,k) * shmat_8(rp,k)) * real(self%ctfmats(p,k,i), dp)
                    cdiff   = crefctf - self%pfts_ptcls(p,k,i)
                    fk      = fk + real(cdiff * conjg(cdiff), dp)
                    ! gradient along x
                    cg  = cmplx(0.d0, -argtransf(rp,k), kind=dp) * crefctf
                    gkx = gkx + real(cg * conjg(cdiff), dp)
                    ! gradient along y
                    cg  = cmplx(0.d0, -argtransf(self%pftsz+rp,k), kind=dp) * crefctf
                    gky = gky + real(cg * conjg(cdiff), dp)
                enddo
                do p = irot, self%pftsz
                    rp = p - irot + 1
                    crefctf = pft_ref(rp,k) * shmat_8(rp,k) * real(self%ctfmats(p,k,i), dp)
                    cdiff   = crefctf - self%pfts_ptcls(p,k,i)
                    fk      = fk + real(cdiff * conjg(cdiff), dp)
                    cg  = cmplx(0.d0, argtransf(rp,k), kind=dp) * crefctf
                    gkx = gkx + real(cg * conjg(cdiff), dp)
                    cg  = cmplx(0.d0, argtransf(self%pftsz+rp,k), kind=dp) * crefctf
                    gky = gky + real(cg * conjg(cdiff), dp)
                enddo
                wk      = self%sigma2_wk8(k,ih)
                f       = f       + wk * fk
                grad(1) = grad(1) + wk * gkx
                grad(2) = grad(2) + wk * gky
            enddo
        else
            do k = self%kfromto(1),self%kfromto(2)
                fk    = 0.d0
                gkx   = 0.d0
                gky   = 0.d0
                do p = 1, irot-self%pftsz-1
                    rp = p + self%nrots - irot + 1
                    crefctf = pft_ref(rp,k) * shmat_8(rp,k) * real(self%ctfmats(p,k,i), dp)
                    cdiff   = crefctf - self%pfts_ptcls(p,k,i)
                    fk      = fk + real(cdiff * conjg(cdiff), dp)
                    cg  = cmplx(0.d0, argtransf(rp,k), kind=dp) * crefctf
                    gkx = gkx + real(cg * conjg(cdiff), dp)
                    cg  = cmplx(0.d0, argtransf(self%pftsz+rp,k), kind=dp) * crefctf
                    gky = gky + real(cg * conjg(cdiff), dp)
                enddo
                do p = irot-self%pftsz, self%pftsz
                    rp = p - irot + self%pftsz + 1
                    crefctf = conjg(pft_ref(rp,k) * shmat_8(rp,k)) * real(self%ctfmats(p,k,i), dp)
                    cdiff   = crefctf - self%pfts_ptcls(p,k,i)
                    fk      = fk + real(cdiff * conjg(cdiff), dp)
                    cg  = cmplx(0.d0, -argtransf(rp,k), kind=dp) * crefctf
                    gkx = gkx + real(cg * conjg(cdiff), dp)
                    cg  = cmplx(0.d0, -argtransf(self%pftsz+rp,k), kind=dp) * crefctf
                    gky = gky + real(cg * conjg(cdiff), dp)
                enddo
                wk      = self%sigma2_wk8(k,ih)
                f       = f       + wk * fk
                grad(1) = grad(1) + wk * gkx
                grad(2) = grad(2) + wk * gky
            enddo
        endif
    end subroutine gen_euclid_residual_grad

    module subroutine gen_euclid_grad_for_rot_8( self, pft_ref, iptcl, shvec, irot, f, grad )
        class(polarft_calc),          target, intent(inout)  :: self
        complex(dp),                  pointer, intent(inout) :: pft_ref(:,:)
        integer,                      intent(in)             :: iptcl, irot
        real(dp),                     intent(in)             :: shvec(2)
        real(dp),                     intent(out)            :: f, grad(2)
        real(dp) :: denom
        integer  :: i
        i = self%pinds(iptcl)
        denom = self%wsqsums_ptcls(i)
        call gen_euclid_residual_grad(self, pft_ref, iptcl, shvec, irot, f, grad)
        f     = exp(-f / denom)
        grad  = -f * 2.d0 * grad / denom
    end subroutine gen_euclid_grad_for_rot_8

    ! Continuous-optimization API: return the finite Gaussian loss L and grad(L).
    ! The matcher score is exp(-L), which is monotonic but can underflow.
    module subroutine gen_raw_euclid_grad_for_rot_8(self, iref, iptcl, shvec, irot, f, grad)
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl, irot
        real(dp),                    intent(in)            :: shvec(2)
        real(dp),                    intent(out)           :: f, grad(2)
        complex(dp), pointer :: pft_ref_8(:,:)
        real(dp)             :: denom
        integer              :: ithr, ieo
        ithr = omp_get_thread_num() + 1
        pft_ref_8 => self%heap_vars(ithr)%pft_ref_8
        ieo       = merge(REF_EVEN, REF_ODD, self%iseven(self%pinds(iptcl)))
        pft_ref_8 = self%pfts_refs(:,self%kfromto(1):self%kfromto(2),iref,ieo)
        call gen_euclid_residual_grad(self, pft_ref_8, iptcl, shvec, irot, f, grad)
        denom = self%wsqsum_ptcl_now(iptcl)
        f    = f / denom
        grad = 2.d0 * grad / denom
    end subroutine gen_raw_euclid_grad_for_rot_8

    ! Normalized raw Euclidean residual and gradient at a continuous rotation index: S*REF and its x/y shift
    ! derivatives (anti-Friedel -conjg extension, as the shift phase flips sign) share one batched angular FFT,
    ! and the coefficient series evaluate at rotind_frac in O(pftsz), with no inverse FFT or temporary allocation.
    module subroutine gen_raw_euclid_grad_at_angle(self, iref, iptcl, shvec, rotind_frac, f, grad)
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(dp),                    intent(in)            :: shvec(2), rotind_frac
        real(dp),                    intent(out)           :: f, grad(3)
        complex(sp), pointer :: coeffs(:,:)
        complex(sp), pointer :: shmat(:,:)
        complex(sp), pointer :: cjoint(:,:)
        complex(sp)          :: cross_term, ref2_sums(self%pftsz+1)
        real(sp)             :: A_sp, shift(2), shift_mag_sq, wk
        real(dp)             :: wsq_now
        integer              :: i, ithr, k, k0, kk, p, ieo, ih
        logical              :: shifted

        call self%check_ptcl_memo
        call self%check_euclid_weights
        if( .not. self%is_euclid_objfun() )then
            THROW_HARD('continuous Euclidean gradient requires objfun=euclid')
        endif
        ithr         = omp_get_thread_num() + 1
        i            = self%pinds(iptcl)
        ih = merge(1, 2, self%iseven(i))
        k0           = self%kfromto(1)
        ieo          = merge(REF_EVEN, REF_ODD, self%iseven(i))
        shift        = real(shvec,sp)
        shift_mag_sq = sum(shift*shift)
        ! gate on exact zero: it only skips the shift-phase multiplication,
        ! so the evaluator remains smooth in the shift variables; a
        ! SHERRSQ-style dead zone would return the zero-shift derivative
        ! for small nonzero shifts and break smoothness for L-BFGS-B
        shifted      = shift_mag_sq > 0._sp
        coeffs       => self%heap_vars(ithr)%joint_coeffs
        coeffs       = cmplx(0._sp,0._sp,kind=sp)
        cjoint       => self%cmat_joint_many(ithr)%c
        if( shifted )then
            shmat => self%heap_vars(ithr)%shmat
            call self%gen_shmat4aln(ithr, shift, shmat)
        endif
        ! column sections: objective (kk), d/dsx (nk+kk), d/dsy (2*nk+kk)
        do k = self%kfromto(1), self%kfromto(2)
            kk = k - k0 + 1
            if( shifted )then
                cjoint(1:self%pftsz,kk) = shmat(:,k) * self%pfts_refs(:,k,iref,ieo)
            else
                cjoint(1:self%pftsz,kk) = self%pfts_refs(:,k,iref,ieo)
            endif
            cjoint(self%pftsz+1:self%nrots,kk) = conjg(cjoint(1:self%pftsz,kk))
            cjoint(1:self%pftsz,self%nk+kk) = &
                &real(self%argtransf(1:self%pftsz,k),sp) * cjoint(1:self%pftsz,kk)
            cjoint(self%pftsz+1:self%nrots,self%nk+kk) = &
                &-conjg(cjoint(1:self%pftsz,self%nk+kk))
            cjoint(1:self%pftsz,2*self%nk+kk) = &
                &real(self%argtransf(self%pftsz+1:self%nrots,k),sp) * cjoint(1:self%pftsz,kk)
            cjoint(self%pftsz+1:self%nrots,2*self%nk+kk) = &
                &-conjg(cjoint(1:self%pftsz,2*self%nk+kk))
        enddo
        call fftwf_execute_dft(self%plan_fwd3_many, cjoint, cjoint)
        ! the reference power sum_k w_k FT(CTF2) x FT(REF2) from the memoised terms, the cross terms shell by shell
        call term_sums(self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk,&
            &self%ft_ptcl_wterms(1,1,i), 2*self%nk, ref2_sums)
        coeffs(1:self%pftsz+1,1) = ref2_sums
        do k = self%kfromto(1), self%kfromto(2)
            wk = self%sigma2_wk(k,ih)
            kk = k - k0 + 1
            do p = 1,self%pftsz+1
                cross_term = self%ft_ptcl_ctf(p,k,i) * conjg(cjoint(p,kk))
                coeffs(p,1) = coeffs(p,1) - wk * (2._sp*cross_term)
                cross_term = self%ft_ptcl_ctf(p,k,i) * conjg(cjoint(p,self%nk+kk))
                coeffs(p,2) = coeffs(p,2) + wk * cmplx(0._sp,2._sp,kind=sp) * cross_term
                cross_term = self%ft_ptcl_ctf(p,k,i) * conjg(cjoint(p,2*self%nk+kk))
                coeffs(p,3) = coeffs(p,3) + wk * cmplx(0._sp,2._sp,kind=sp) * cross_term
            enddo
        enddo
        ! normalize with the CURRENT sigma2: the +1 particle self-term below
        ! encodes sum(wk*|ptcl|^2)/normalization == 1, which only holds when
        ! both use the same sigma2 (see wsqsum_ptcl_now)
        wsq_now = self%wsqsum_ptcl_now(iptcl)
        A_sp = real(wsq_now * real(2*self%nrots,dp),sp)
        coeffs = coeffs / A_sp
        coeffs(1,1) = coeffs(1,1) + cmplx(1._sp,0._sp,kind=sp)
        call eval_joint_coeffs_at_rotind(self, coeffs, rotind_frac, f, grad)
    end subroutine gen_raw_euclid_grad_at_angle

    subroutine eval_joint_coeffs_at_rotind(self, coeffs, rotind_frac, f, grad)
        class(polarft_calc), intent(in)  :: self
        complex(sp),         intent(in)  :: coeffs(:,:)
        real(dp),            intent(in)  :: rotind_frac
        real(dp),            intent(out) :: f, grad(3)
        complex(dp) :: phase_factor, z
        real(dp)    :: phase, dphase, frequency
        integer     :: m, component

        phase  = DTWOPI * (rotind_frac - 1.d0) / real(self%nrots,dp)
        dphase = DTWOPI / real(self%nrots,dp)
        f       = real(coeffs(1,1),dp)
        grad(1) = real(coeffs(1,2),dp)
        grad(2) = real(coeffs(1,3),dp)
        grad(3) = 0.d0
        do m = 1,self%pftsz-1
            frequency = real(m,dp) * dphase
            phase_factor = exp(cmplx(0.d0,real(m,dp)*phase,kind=dp))
            z = cmplx(real(coeffs(m+1,1),dp),aimag(coeffs(m+1,1)),kind=dp) * phase_factor
            f       = f       + 2.d0 * real(z,dp)
            grad(3) = grad(3) - 2.d0 * frequency * aimag(z)
            do component = 1,2
                z = cmplx(real(coeffs(m+1,component+1),dp), &
                    &aimag(coeffs(m+1,component+1)),kind=dp) * phase_factor
                grad(component) = grad(component) + 2.d0 * real(z,dp)
            enddo
        enddo
        m = self%pftsz
        if( abs(coeffs(m+1,1)) > 0._sp .or. abs(coeffs(m+1,2)) > 0._sp .or. &
            &abs(coeffs(m+1,3)) > 0._sp )then
            frequency = real(m,dp) * dphase
            phase_factor = exp(cmplx(0.d0,real(m,dp)*phase,kind=dp))
            z = cmplx(real(coeffs(m+1,1),dp),aimag(coeffs(m+1,1)),kind=dp) * phase_factor
            f       = f       + real(z,dp)
            grad(3) = grad(3) - frequency * aimag(z)
            do component = 1,2
                z = cmplx(real(coeffs(m+1,component+1),dp), &
                    &aimag(coeffs(m+1,component+1)),kind=dp) * phase_factor
                grad(component) = grad(component) + real(z,dp)
            enddo
        endif
    end subroutine eval_joint_coeffs_at_rotind

    ! cc counterpart of gen_raw_euclid_grad_at_angle in loss orientation (f=-cc, grad=-dcc); on integer
    ! grid indices it reproduces gen_corrs (unweighted shells, Nyquist included).
    module subroutine gen_corr_grad_at_angle(self, iref, iptcl, shvec, rotind_frac, f, grad)
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(dp),                    intent(in)            :: shvec(2), rotind_frac
        real(dp),                    intent(out)           :: f, grad(3)
        if( .not. self%is_cc_objfun() )then
            THROW_HARD('gen_corr_grad_at_angle requires objfun=cc')
        endif
        call gen_normalized_corr_grad_at_angle(self, iref, iptcl, shvec, rotind_frac, f, grad)
    end subroutine gen_corr_grad_at_angle

    ! cc = N/sqrt(D*C); D is shift-independent, so the quotient rule enters only d/dtheta
    subroutine gen_normalized_corr_grad_at_angle(self, iref, iptcl, shvec, rotind_frac, f, grad)
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(dp),                    intent(in)            :: shvec(2), rotind_frac
        real(dp),                    intent(out)           :: f, grad(3)
        complex(sp), pointer :: coeffs(:,:)
        complex(sp), pointer :: shmat(:,:)
        complex(sp), pointer :: cjoint(:,:)
        complex(sp)          :: denom_coeffs(self%pftsz+1)
        complex(sp)          :: cross_term
        real(sp)             :: shift(2), shift_mag_sq
        real(dp)             :: numer, ngrad(3), denom_val, denom_dtheta, scale_fac, ptcl_sumsq
        integer              :: i, ithr, k, k0, kk, p, ieo
        logical              :: shifted

        call self%check_ptcl_memo
        ithr         = omp_get_thread_num() + 1
        i            = self%pinds(iptcl)
        k0           = self%kfromto(1)
        ieo          = merge(REF_EVEN, REF_ODD, self%iseven(i))
        shift        = real(shvec,sp)
        shift_mag_sq = sum(shift*shift)
        ! gate on exact zero for smoothness in the shift variables (see
        ! gen_raw_euclid_grad_at_angle; a SHERRSQ dead zone would break
        ! L-BFGS-B)
        shifted      = shift_mag_sq > 0._sp
        coeffs       => self%heap_vars(ithr)%joint_coeffs
        coeffs       = cmplx(0._sp,0._sp,kind=sp)
        denom_coeffs = cmplx(0._sp,0._sp,kind=sp)
        denom_val     = 0.d0
        denom_dtheta  = 0.d0
        cjoint       => self%cmat_joint_many(ithr)%c
        if( shifted )then
            shmat => self%heap_vars(ithr)%shmat
            call self%gen_shmat4aln(ithr, shift, shmat)
        endif
        ! column sections: numerator (kk), d/dsx (nk+kk), d/dsy (2*nk+kk)
        do k = self%kfromto(1), self%kfromto(2)
            kk = k - k0 + 1
            if( shifted )then
                cjoint(1:self%pftsz,kk) = shmat(:,k) * self%pfts_refs(:,k,iref,ieo)
            else
                cjoint(1:self%pftsz,kk) = self%pfts_refs(:,k,iref,ieo)
            endif
            cjoint(self%pftsz+1:self%nrots,kk) = conjg(cjoint(1:self%pftsz,kk))
            cjoint(1:self%pftsz,self%nk+kk) = &
                &real(self%argtransf(1:self%pftsz,k),sp) * cjoint(1:self%pftsz,kk)
            cjoint(self%pftsz+1:self%nrots,self%nk+kk) = &
                &-conjg(cjoint(1:self%pftsz,self%nk+kk))
            cjoint(1:self%pftsz,2*self%nk+kk) = &
                &real(self%argtransf(self%pftsz+1:self%nrots,k),sp) * cjoint(1:self%pftsz,kk)
            cjoint(self%pftsz+1:self%nrots,2*self%nk+kk) = &
                &-conjg(cjoint(1:self%pftsz,2*self%nk+kk))
        enddo
        call fftwf_execute_dft(self%plan_fwd3_many, cjoint, cjoint)
        ! N series coefficient is +ft_ptcl*conjg(FT(S*REF)); its shift
        ! derivative follows from dFT(S*REF)/ds = i*FT(argtransf*S*REF), hence
        ! the -i on the conjugated derivative sections
        do k = self%kfromto(1), self%kfromto(2)
            kk = k - k0 + 1
            do p = 1,self%pftsz+1
                cross_term = self%ft_ptcl_ctf(p,k,i) * conjg(cjoint(p,kk))
                coeffs(p,1) = coeffs(p,1) + cross_term
                cross_term = self%ft_ptcl_ctf(p,k,i) * conjg(cjoint(p,self%nk+kk))
                coeffs(p,2) = coeffs(p,2) - cmplx(0._sp,1._sp,kind=sp) * cross_term
                cross_term = self%ft_ptcl_ctf(p,k,i) * conjg(cjoint(p,2*self%nk+kk))
                coeffs(p,3) = coeffs(p,3) - cmplx(0._sp,1._sp,kind=sp) * cross_term
            enddo
        enddo
        ! the denominator series sum_k FT(CTF2) x FT(REF2) from the memoised terms
        call term_sums(self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk,&
            &self%ft_ptcl_terms(1,1,i), 2*self%nk, denom_coeffs)
        ! numer = N(theta), ngrad(1:2) = dN/dshift, ngrad(3) = dN/dtheta
        call eval_joint_coeffs_at_rotind(self, coeffs, rotind_frac, numer, ngrad)
        call eval_series_at_rotind(self, denom_coeffs, rotind_frac, denom_val, denom_dtheta)
        ! Guard: interpolated reference and particle power must be strictly
        ! positive (the comparisons also catch NaN). The finite penalty sits
        ! outside the physical [-1,1] loss range and is rejected by minimize_joint.
        ptcl_sumsq = self%sqsums_ptcls(i)
        if( .not. (denom_val > 0.d0 .and. ptcl_sumsq > 0.d0) )then
            f    = 2.d0
            grad = 0.d0
            return
        endif
        scale_fac = 1.d0 / sqrt(denom_val * ptcl_sumsq * real(2*self%nrots,dp))
        f       = -(numer * scale_fac)
        grad(1) = -(ngrad(1) * scale_fac)
        grad(2) = -(ngrad(2) * scale_fac)
        grad(3) = -((ngrad(3) - numer*denom_dtheta/(2.d0*denom_val)) * scale_fac)
    end subroutine gen_normalized_corr_grad_at_angle

    ! Evaluate one angular coefficient series and its theta-derivative at a
    ! fractional rotation index, in the same half-spectrum convention as
    ! eval_joint_coeffs_at_rotind (interior weight 2, Nyquist weight 1).
    subroutine eval_series_at_rotind(self, coeffs, rotind_frac, val, dval)
        class(polarft_calc), intent(in)  :: self
        complex(sp),         intent(in)  :: coeffs(:)
        real(dp),            intent(in)  :: rotind_frac
        real(dp),            intent(out) :: val, dval
        complex(dp) :: phase_factor, z
        real(dp)    :: phase, dphase, frequency
        integer     :: m

        phase  = DTWOPI * (rotind_frac - 1.d0) / real(self%nrots,dp)
        dphase = DTWOPI / real(self%nrots,dp)
        val    = real(coeffs(1),dp)
        dval   = 0.d0
        do m = 1,self%pftsz-1
            frequency    = real(m,dp) * dphase
            phase_factor = exp(cmplx(0.d0,real(m,dp)*phase,kind=dp))
            z    = cmplx(real(coeffs(m+1),dp),aimag(coeffs(m+1)),kind=dp) * phase_factor
            val  = val  + 2.d0 * real(z,dp)
            dval = dval - 2.d0 * frequency * aimag(z)
        enddo
        m = self%pftsz
        frequency    = real(m,dp) * dphase
        phase_factor = exp(cmplx(0.d0,real(m,dp)*phase,kind=dp))
        z    = cmplx(real(coeffs(m+1),dp),aimag(coeffs(m+1)),kind=dp) * phase_factor
        val  = val  + real(z,dp)
        dval = dval - frequency * aimag(z)
    end subroutine eval_series_at_rotind

    !> The Levenberg-Marquardt terms of the shift search at grid rotation irot, with the reference load_ref_aln_8 holds:
    !! euclid, the loss L/W the score exp(-L/W) is made of, its gradient and Gauss-Newton matrix (2/W) J^T W J; cc, -cc,
    !! its gradient and the Gauss-Newton matrix of the equivalent least squares. Both matrices are shift-independent.
    module subroutine gen_shift_curv_for_rot_8_aln( self, iref, iptcl, shvec, irot, f, grad, curv )
        class(polarft_calc),         target, intent(inout)          :: self
        integer,                     intent(in)                     :: iref, iptcl, irot
        real(dp),                    intent(in)                     :: shvec(2)
        real(dp),                    intent(out)                    :: f, grad(2)
        real(dp),                    optional,          intent(out) :: curv(2,2)
        complex(dp), pointer :: pft_ref_8(:,:)
        real(dp)             :: ax, ay, amp2, gk(3), g(3), wk, sqsum, ctf8
        integer              :: ithr, i, ih, k, p, rp
        ithr = omp_get_thread_num() + 1
        call check_ref_aln_8(self, ithr, iref, iptcl)
        pft_ref_8 => self%heap_vars(ithr)%pft_ref_aln_8
        i  = self%pinds(iptcl)
        ih = merge(1, 2, self%iseven(i))
        select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                call self%gen_corr_cc_grad_for_rot_8(pft_ref_8, i, shvec, irot, f, grad)
                f    = -f
                grad = -grad
            case(OBJFUN_EUCLID)
                call gen_euclid_residual_grad(self, pft_ref_8, iptcl, shvec, irot, f, grad)
                f    = f / self%wsqsums_ptcls(i)
                grad = 2.d0 * grad / self%wsqsums_ptcls(i)
            case DEFAULT
                THROW_HARD('gen_shift_curv_for_rot_8_aln supports cc and euclid only')
        end select
        if( .not. present(curv) ) return
        ! sum over shells and the rotated ring of a a^T |REF.CTF|^2 (xx, xy, yy); |shift phase| = 1
        g     = 0.d0
        sqsum = 0.d0
        do k = self%kfromto(1),self%kfromto(2)
            gk   = 0.d0
            amp2 = 0.d0
            do p = 1, self%pftsz
                rp   = ring_partner(self, p, irot)
                ctf8 = real(self%ctfmats(p,k,i), dp)
                ax   = self%argtransf(rp,k)
                ay   = self%argtransf(self%pftsz+rp,k)
                amp2 = real(pft_ref_8(rp,k) * conjg(pft_ref_8(rp,k)), dp) * ctf8 * ctf8
                gk   = gk + amp2 * [ax*ax, ax*ay, ay*ay]
                sqsum = sqsum + real(k,dp) * amp2
            enddo
            if( self%p_ptr%cc_objfun == OBJFUN_EUCLID )then
                wk = self%sigma2_wk8(k,ih)
            else
                wk = real(k, dp)
            endif
            g = g + wk * gk
        enddo
        if( self%p_ptr%cc_objfun == OBJFUN_CC )then
            g = g / sqrt(sqsum * self%ksqsums_ptcls(i))
        else
            g = 2.d0 * g / self%wsqsums_ptcls(i)
        endif
        curv(1,1) = g(1)
        curv(1,2) = g(2)
        curv(2,1) = g(2)
        curv(2,2) = g(3)
    end subroutine gen_shift_curv_for_rot_8_aln

    !> the reference ring index paired with particle ring index p at grid rotation irot (as the shift evaluators pair them)
    pure integer function ring_partner( self, p, irot ) result( rp )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: p, irot
        if( irot <= self%pftsz )then
            if( p < irot )then
                rp = p + self%pftsz - irot + 1
            else
                rp = p - irot + 1
            endif
        else
            if( p <= irot - self%pftsz - 1 )then
                rp = p + self%nrots - irot + 1
            else
                rp = p - irot + self%pftsz + 1
            endif
        endif
    end function ring_partner

    !> the joint curvature's shift-independent terms of reference iref, of the parity of particle iptcl, into the calling
    !! thread's buffer, once per solve: REF' is the derivative along the Friedel-extended ring by one FFT batch (the inverse
    !! through the forward plan by conjugation)
    module subroutine load_ref_joint_curv_8( self, iref, iptcl )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        complex(sp), pointer :: cmat(:,:)
        real(dp),    pointer :: terms(:,:,:)
        complex(dp)          :: u, du
        real(dp)             :: w2pi, freq
        integer              :: ithr, ieo, k, kk, k0, m, r
        ithr  = omp_get_thread_num() + 1
        ieo   = merge(REF_EVEN, REF_ODD, self%iseven(self%pinds(iptcl)))
        k0    = self%kfromto(1)
        cmat  => self%cmat2_many(ithr)%c
        terms => self%heap_vars(ithr)%joint_curv_8
        do k = self%kfromto(1), self%kfromto(2)
            kk = k - k0 + 1
            cmat(1:self%pftsz,kk)            = self%pfts_refs(:,k,iref,ieo)
            cmat(self%pftsz+1:self%nrots,kk) = conjg(self%pfts_refs(:,k,iref,ieo))
        enddo
        call fftwf_execute_dft(self%plan_fwd1_many, cmat, cmat)
        w2pi = DTWOPI / real(self%nrots,dp)
        do m = 1, self%nrots
            if( m - 1 <= self%nrots/2 )then
                freq = real(m - 1, dp)
            else
                freq = real(m - 1 - self%nrots, dp)
            endif
            do kk = 1, self%nk
                du = cmplx(cmat(m,kk), kind=dp) * cmplx(0.d0, freq*w2pi, kind=dp)
                cmat(m,kk) = cmplx(conjg(du), kind=sp)
            enddo
        enddo
        call fftwf_execute_dft(self%plan_fwd1_many, cmat, cmat)
        do k = self%kfromto(1), self%kfromto(2)
            kk = k - k0 + 1
            do r = 1, self%pftsz
                u  = cmplx(self%pfts_refs(r,k,iref,ieo), kind=dp)
                du = conjg(cmplx(cmat(r,kk), kind=dp)) / real(self%nrots,dp)
                terms(r,k,1) = real(u * conjg(u), dp)
                terms(r,k,2) = aimag(conjg(u) * du)
                terms(r,k,3) = real(du * conjg(du), dp)
            enddo
        enddo
        self%heap_vars(ithr)%jc_iref = iref
        self%heap_vars(ithr)%jc_ieo  = ieo
    end subroutine load_ref_joint_curv_8

    !> The Gauss-Newton matrix of the joint objective (x, y, rotation index) at a continuous rotation index, prior
    !! excluded, from the terms load_ref_joint_curv_8 holds: |shift phase| = 1 leaves the shift only in the ring derivative
    !! of the phase, and the CTF^2 is taken at the rotated position; euclid (1/W) J^T W J, cc the normalised J_n^T J_n.
    module subroutine gen_joint_curv_at_angle( self, iref, iptcl, shvec, rotind_frac, curv )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl
        real(dp),                    intent(in)            :: shvec(2), rotind_frac
        real(dp),                    intent(out)           :: curv(3,3)
        real(dp),    pointer :: terms(:,:,:)
        complex(sp)          :: denom_coeffs(self%pftsz+1)
        real(dp)             :: tau, w2pi, rx, ry, x0, fr, ctf2, ax, ay, phi, t0, t1, t2, ph, wk, gk(6), g(6)
        real(dp)             :: dm, dm_dtau, jtm(3), scale
        integer              :: i, ithr, k, ieo, ih, r, i0, p1, p2, a, b
        logical              :: l_cc
        call self%check_ptcl_memo
        l_cc = self%is_cc_objfun()
        if( .not. l_cc ) call self%check_euclid_weights
        ithr = omp_get_thread_num() + 1
        i    = self%pinds(iptcl)
        ih   = merge(1, 2, self%iseven(i))
        ieo  = merge(REF_EVEN, REF_ODD, self%iseven(i))
        if( self%heap_vars(ithr)%jc_iref /= iref .or. self%heap_vars(ithr)%jc_ieo /= ieo )then
            THROW_HARD('the joint curvature evaluates a reference load_ref_joint_curv_8 did not load')
        endif
        terms => self%heap_vars(ithr)%joint_curv_8
        tau  = rotind_frac - 1.d0
        w2pi = DTWOPI / real(self%nrots,dp)
        ! argtransf is (A1 k sin, -A2 k cos) with A = 2 pi/ldim: the phase's ring derivative is (rx (-a_y), ry a_x) . shift
        rx = w2pi * real(self%ldim(2),dp) / real(self%ldim(1),dp)
        ry = w2pi * real(self%ldim(1),dp) / real(self%ldim(2),dp)
        ! d_x = i a_x S REF, d_y = i a_y S REF, d_tau = -S (i phi REF + REF'): products of (xx, xy, yy, x tau, y tau, tau tau)
        g = 0.d0
        do k = self%kfromto(1), self%kfromto(2)
            gk = 0.d0
            do r = 1, self%pftsz
                ! reference ring position r meets the particle at r + tau (CTF period pftsz), linearly interpolated
                x0   = modulo(real(r - 1, dp) + tau, real(self%pftsz, dp))
                i0   = min(int(x0), self%pftsz - 1)
                fr   = x0 - real(i0, dp)
                p1   = i0 + 1
                p2   = modulo(p1, self%pftsz) + 1
                ctf2 = (1.d0 - fr) * real(self%ctfmats(p1,k,i), dp)**2 + fr * real(self%ctfmats(p2,k,i), dp)**2
                ax   = self%argtransf(r,k)
                ay   = self%argtransf(self%pftsz+r,k)
                phi  = -rx * ay * shvec(1) + ry * ax * shvec(2)
                t0   = terms(r,k,1)
                t1   = terms(r,k,2)
                t2   = terms(r,k,3)
                ph   = phi * t0 + t1
                gk(1) = gk(1) + ctf2 * ax * ax * t0
                gk(2) = gk(2) + ctf2 * ax * ay * t0
                gk(3) = gk(3) + ctf2 * ay * ay * t0
                gk(4) = gk(4) - ctf2 * ax * ph
                gk(5) = gk(5) - ctf2 * ay * ph
                gk(6) = gk(6) + ctf2 * (phi * phi * t0 + 2.d0 * phi * t1 + t2)
            enddo
            if( l_cc )then
                wk = 1.d0
            else
                wk = real(self%sigma2_wk(k,ih), dp)
            endif
            g = g + wk * gk
        enddo
        ! the Friedel half carries the same products: the full ring is twice the half
        g = 2.d0 * g
        curv(1,1) = g(1)
        curv(1,2) = g(2)
        curv(2,2) = g(3)
        curv(1,3) = g(4)
        curv(2,3) = g(5)
        curv(3,3) = g(6)
        do b = 1, 3
            do a = b + 1, 3
                curv(a,b) = curv(b,a)
            enddo
        enddo
        if( l_cc )then
            ! |model|^2 and its tau derivative from the denominator series of gen_normalized_corr_grad_at_angle
            call term_sums(self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk,&
                &self%ft_ptcl_terms(1,1,i), 2*self%nk, denom_coeffs)
            call eval_series_at_rotind(self, denom_coeffs, rotind_frac, dm, dm_dtau)
            dm      = dm / real(self%nrots,dp)
            dm_dtau = dm_dtau / real(self%nrots,dp)
            if( .not. dm > 0.d0 )then
                curv = 0.d0
                return
            endif
            jtm = [0.d0, 0.d0, 0.5d0*dm_dtau]
            do b = 1, 3
                do a = 1, 3
                    curv(a,b) = curv(a,b)/dm - jtm(a)*jtm(b)/(dm*dm)
                enddo
            enddo
        else
            ! the raw loss is (1/(2W)) sum_k w_k sum over the full ring, so its Gauss-Newton matrix is (1/W) J^T W J
            scale = 1.d0 / self%wsqsum_ptcl_now(iptcl)
            curv  = scale * curv
        endif
    end subroutine gen_joint_curv_at_angle

    !> gen_raw_euclid_grad_at_angle's loss against a supplied section and its two view derivatives (polarft_cont_calc):
    !! grad and the optional Gauss-Newton matrix in (shift x, shift y, rotation index, tilt 1, tilt 2). The bank reference
    !! supplied gives gen_raw_euclid_grad_at_angle and gen_joint_curv_at_angle; the view columns extend by +conjg.
    module subroutine gen_sect_euclid_grad_at_angle( self, iptcl, sect, dsect, shvec, rotind_frac, f, grad, curv )
        class(polarft_calc),         target, intent(inout)          :: self
        integer,                     intent(in)                     :: iptcl
        complex(sp),                 intent(in)                     :: sect(self%pftsz,self%kfromto(1):self%kfromto(2))
        complex(sp),                 intent(in)                     :: dsect(self%pftsz,self%kfromto(1):self%kfromto(2),2)
        real(dp),                    intent(in)                     :: shvec(2), rotind_frac
        real(dp),                    intent(out)                    :: f, grad(5)
        real(dp),                    optional,          intent(out) :: curv(5,5)
        complex(sp), pointer :: coeffs(:,:), vcoeffs(:,:), shmat(:,:), cjoint(:,:), cmat(:,:)
        complex(sp)          :: cross_term, ref2_term
        complex(dp)          :: u, du, jv(5)
        real(sp)             :: A_sp, shift(2), shift_mag_sq, wk
        real(dp)             :: wsq_now, val, dval, tau, w2pi, rx, ry, x0, fr, ctf2, ax, ay, phi, freq, gk(5,5), g(5,5)
        integer              :: i, ithr, k, k0, kk, p, ih, a, b, m, r, i0, p1, p2
        logical              :: shifted
        call self%check_ptcl_memo
        call self%check_euclid_weights
        if( .not. self%is_euclid_objfun() ) THROW_HARD('the supplied-section evaluator requires objfun=euclid')
        ithr         = omp_get_thread_num() + 1
        i            = self%pinds(iptcl)
        ih           = merge(1, 2, self%iseven(i))
        k0           = self%kfromto(1)
        shift        = real(shvec,sp)
        shift_mag_sq = sum(shift*shift)
        shifted      = shift_mag_sq > 0._sp
        coeffs       => self%heap_vars(ithr)%joint_coeffs
        vcoeffs      => self%heap_vars(ithr)%view_coeffs
        coeffs       = cmplx(0._sp,0._sp,kind=sp)
        vcoeffs      = cmplx(0._sp,0._sp,kind=sp)
        cjoint       => self%cmat_joint_many(ithr)%c
        cmat         => self%cmat2_many(ithr)%c
        if( shifted )then
            shmat => self%heap_vars(ithr)%shmat
            call self%gen_shmat4aln(ithr, shift, shmat)
        endif
        ! objective, d/dsx, d/dsy: the column sections of gen_raw_euclid_grad_at_angle
        do k = self%kfromto(1), self%kfromto(2)
            kk = k - k0 + 1
            if( shifted )then
                cjoint(1:self%pftsz,kk) = shmat(:,k) * sect(:,k)
            else
                cjoint(1:self%pftsz,kk) = sect(:,k)
            endif
            cjoint(self%pftsz+1:self%nrots,kk) = conjg(cjoint(1:self%pftsz,kk))
            cjoint(1:self%pftsz,self%nk+kk) = &
                &real(self%argtransf(1:self%pftsz,k),sp) * cjoint(1:self%pftsz,kk)
            cjoint(self%pftsz+1:self%nrots,self%nk+kk) = &
                &-conjg(cjoint(1:self%pftsz,self%nk+kk))
            cjoint(1:self%pftsz,2*self%nk+kk) = &
                &real(self%argtransf(self%pftsz+1:self%nrots,k),sp) * cjoint(1:self%pftsz,kk)
            cjoint(self%pftsz+1:self%nrots,2*self%nk+kk) = &
                &-conjg(cjoint(1:self%pftsz,2*self%nk+kk))
        enddo
        call fftwf_execute_dft(self%plan_fwd3_many, cjoint, cjoint)
        ! the section's power along the full ring, transformed as memoize_one_ref transforms a bank reference's
        self%crmat1_many(ithr)%r(1:self%pftsz,:)            = real(sect * conjg(sect))
        self%crmat1_many(ithr)%r(self%pftsz+1:self%nrots,:) = self%crmat1_many(ithr)%r(1:self%pftsz,:)
        call fftwf_execute_dft_r2c(self%plan_mem_r2c_many, self%crmat1_many(ithr)%r, self%crmat1_many(ithr)%c)
        do k = self%kfromto(1), self%kfromto(2)
            wk = self%sigma2_wk(k,ih)
            kk = k - k0 + 1
            do p = 1,self%pftsz+1
                ref2_term  = self%ft_ctf2(p,k,i) * conjg(self%crmat1_many(ithr)%c(p,kk))
                cross_term = self%ft_ptcl_ctf(p,k,i) * conjg(cjoint(p,kk))
                coeffs(p,1) = coeffs(p,1) + wk * (ref2_term - 2._sp*cross_term)
                cross_term = self%ft_ptcl_ctf(p,k,i) * conjg(cjoint(p,self%nk+kk))
                coeffs(p,2) = coeffs(p,2) + wk * cmplx(0._sp,2._sp,kind=sp) * cross_term
                cross_term = self%ft_ptcl_ctf(p,k,i) * conjg(cjoint(p,2*self%nk+kk))
                coeffs(p,3) = coeffs(p,3) + wk * cmplx(0._sp,2._sp,kind=sp) * cross_term
            enddo
        enddo
        ! the view columns: the cross term of the shifted section derivative and the power term 2 Re(conj(S) dS)
        do a = 1, 2
            do k = self%kfromto(1), self%kfromto(2)
                kk = k - k0 + 1
                if( shifted )then
                    cmat(1:self%pftsz,kk) = shmat(:,k) * dsect(:,k,a)
                else
                    cmat(1:self%pftsz,kk) = dsect(:,k,a)
                endif
                cmat(self%pftsz+1:self%nrots,kk) = conjg(cmat(1:self%pftsz,kk))
                self%crmat1_many(ithr)%r(1:self%pftsz,kk) = 2._sp * real(conjg(sect(:,k)) * dsect(:,k,a))
                self%crmat1_many(ithr)%r(self%pftsz+1:self%nrots,kk) = self%crmat1_many(ithr)%r(1:self%pftsz,kk)
            enddo
            call fftwf_execute_dft(self%plan_fwd1_many, cmat, cmat)
            call fftwf_execute_dft_r2c(self%plan_mem_r2c_many, self%crmat1_many(ithr)%r, self%crmat1_many(ithr)%c)
            do k = self%kfromto(1), self%kfromto(2)
                wk = self%sigma2_wk(k,ih)
                kk = k - k0 + 1
                do p = 1,self%pftsz+1
                    ref2_term  = self%ft_ctf2(p,k,i) * conjg(self%crmat1_many(ithr)%c(p,kk))
                    cross_term = self%ft_ptcl_ctf(p,k,i) * conjg(cmat(p,kk))
                    vcoeffs(p,a) = vcoeffs(p,a) + wk * (ref2_term - 2._sp*cross_term)
                enddo
            enddo
        enddo
        ! normalise with the current sigma2, as gen_raw_euclid_grad_at_angle does (the +1 particle self-term)
        wsq_now = self%wsqsum_ptcl_now(iptcl)
        A_sp    = real(wsq_now * real(2*self%nrots,dp),sp)
        coeffs  = coeffs  / A_sp
        vcoeffs = vcoeffs / A_sp
        coeffs(1,1) = coeffs(1,1) + cmplx(1._sp,0._sp,kind=sp)
        call eval_joint_coeffs_at_rotind(self, coeffs, rotind_frac, f, grad(1:3))
        do a = 1, 2
            call eval_series_at_rotind(self, vcoeffs(:,a), rotind_frac, val, dval)
            grad(3+a) = val
        enddo
        if( .not. present(curv) ) return
        ! the Gauss-Newton matrix (1/W) J^T W J by the direct sum of gen_joint_curv_at_angle, the view columns added:
        ! REF' (the ring derivative of the unshifted section) by one FFT batch and its inverse through the forward plan
        do k = self%kfromto(1), self%kfromto(2)
            kk = k - k0 + 1
            cmat(1:self%pftsz,kk)            = sect(:,k)
            cmat(self%pftsz+1:self%nrots,kk) = conjg(sect(:,k))
        enddo
        call fftwf_execute_dft(self%plan_fwd1_many, cmat, cmat)
        w2pi = DTWOPI / real(self%nrots,dp)
        do m = 1, self%nrots
            if( m - 1 <= self%nrots/2 )then
                freq = real(m - 1, dp)
            else
                freq = real(m - 1 - self%nrots, dp)
            endif
            do kk = 1, self%nk
                du = cmplx(cmat(m,kk), kind=dp) * cmplx(0.d0, freq*w2pi, kind=dp)
                cmat(m,kk) = cmplx(conjg(du), kind=sp)
            enddo
        enddo
        call fftwf_execute_dft(self%plan_fwd1_many, cmat, cmat)
        tau = rotind_frac - 1.d0
        rx  = w2pi * real(self%ldim(2),dp) / real(self%ldim(1),dp)
        ry  = w2pi * real(self%ldim(1),dp) / real(self%ldim(2),dp)
        g   = 0.d0
        do k = self%kfromto(1), self%kfromto(2)
            kk = k - k0 + 1
            gk = 0.d0
            do r = 1, self%pftsz
                ! reference ring position r meets the particle at r + tau (CTF period pftsz), linearly interpolated
                x0   = modulo(real(r - 1, dp) + tau, real(self%pftsz, dp))
                i0   = min(int(x0), self%pftsz - 1)
                fr   = x0 - real(i0, dp)
                p1   = i0 + 1
                p2   = modulo(p1, self%pftsz) + 1
                ctf2 = (1.d0 - fr) * real(self%ctfmats(p1,k,i), dp)**2 + fr * real(self%ctfmats(p2,k,i), dp)**2
                ax   = self%argtransf(r,k)
                ay   = self%argtransf(self%pftsz+r,k)
                phi  = -rx * ay * shvec(1) + ry * ax * shvec(2)
                u    = cmplx(sect(r,k), kind=dp)
                du   = conjg(cmplx(cmat(r,kk), kind=dp)) / real(self%nrots,dp)
                ! the shift phase is common to every column and drops out of the products
                jv(1) = cmplx(0.d0, ax, kind=dp) * u
                jv(2) = cmplx(0.d0, ay, kind=dp) * u
                jv(3) = -(cmplx(0.d0, phi, kind=dp) * u + du)
                jv(4) = cmplx(dsect(r,k,1), kind=dp)
                jv(5) = cmplx(dsect(r,k,2), kind=dp)
                do b = 1, 5
                    do a = 1, b
                        gk(a,b) = gk(a,b) + ctf2 * real(conjg(jv(a)) * jv(b), dp)
                    enddo
                enddo
            enddo
            g = g + real(self%sigma2_wk(k,ih), dp) * gk
        enddo
        ! the Friedel half carries the same products: the full ring is twice the half
        g = 2.d0 * g / self%wsqsum_ptcl_now(iptcl)
        do b = 1, 5
            do a = 1, b
                curv(a,b) = g(a,b)
                curv(b,a) = g(a,b)
            enddo
        enddo
    end subroutine gen_sect_euclid_grad_at_angle

    !> copies reference iref, of the parity of particle iptcl, to the calling thread's buffer of the shift search:
    !! the reference is fixed during one minimisation and the copy to double precision is exact
    module subroutine load_ref_aln_8( self, iref, iptcl )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iref, iptcl
        integer :: ithr, ieo
        ithr = omp_get_thread_num() + 1
        ieo  = merge(REF_EVEN, REF_ODD, self%iseven(self%pinds(iptcl)))
        self%heap_vars(ithr)%pft_ref_aln_8 = self%pfts_refs(:,self%kfromto(1):self%kfromto(2),iref,ieo)
        self%heap_vars(ithr)%aln_iref      = iref
        self%heap_vars(ithr)%aln_ieo       = ieo
    end subroutine load_ref_aln_8

    !> stops unless the calling thread's buffer holds reference iref of the parity of particle iptcl
    subroutine check_ref_aln_8( self, ithr, iref, iptcl )
        class(polarft_calc), intent(in) :: self
        integer,             intent(in) :: ithr, iref, iptcl
        if( self%heap_vars(ithr)%aln_iref /= iref .or. &
            &self%heap_vars(ithr)%aln_ieo /= merge(REF_EVEN, REF_ODD, self%iseven(self%pinds(iptcl))) )then
            THROW_HARD('the shift search evaluates a reference load_ref_aln_8 did not load')
        endif
    end subroutine check_ref_aln_8

    !> gen_corr_for_rot_8 with the reference load_ref_aln_8 holds
    module real(dp) function gen_corr_for_rot_8_aln( self, iref, iptcl, shvec, irot )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl, irot
        real(dp),                    intent(in)            :: shvec(2)
        complex(dp), pointer :: pft_ref_8(:,:)
        integer              :: ithr
        ithr = omp_get_thread_num() + 1
        call check_ref_aln_8(self, ithr, iref, iptcl)
        pft_ref_8 => self%heap_vars(ithr)%pft_ref_aln_8
        gen_corr_for_rot_8_aln = 0.d0
        select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                gen_corr_for_rot_8_aln = self%gen_corr_cc_for_rot_8_shifted(pft_ref_8, self%pinds(iptcl), shvec, irot)
            case(OBJFUN_EUCLID)
                gen_corr_for_rot_8_aln = self%gen_euclid_for_rot_8_shifted(pft_ref_8, iptcl, shvec, irot)
        end select
    end function gen_corr_for_rot_8_aln

    !> the objective and its shift gradient at one rotation, with the reference load_ref_aln_8 holds
    module subroutine gen_corr_grad_for_rot_8_aln( self, iref, iptcl, shvec, irot, f, grad )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iref, iptcl, irot
        real(dp),                    intent(in)            :: shvec(2)
        real(dp),                    intent(out)           :: f, grad(2)
        complex(dp), pointer :: pft_ref_8(:,:)
        integer              :: ithr
        ithr = omp_get_thread_num() + 1
        call check_ref_aln_8(self, ithr, iref, iptcl)
        pft_ref_8 => self%heap_vars(ithr)%pft_ref_aln_8
        select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                call self%gen_corr_cc_grad_for_rot_8(pft_ref_8, self%pinds(iptcl), shvec, irot, f, grad)
            case(OBJFUN_EUCLID)
                call self%gen_euclid_grad_for_rot_8(pft_ref_8, iptcl, shvec, irot, f, grad)
        end select
    end subroutine gen_corr_grad_for_rot_8_aln

    !> Evaluation of sigma2 noise particle contribution
    !> Optional scale diagnostics at the SAME orientation (see
    !> doc/implementation_notes/completed/drop_legacy_box_division.md, plan step 1):
    !>   ref_pow(k)  mean |CTF*ref|^2 per polar component in shell k
    !>   ptcl_pow(k) mean |ptcl|^2    per polar component in shell k
    !>   v           the euclid objective value at this orientation,
    !>               sum_k (k/sigma2_k) sum_p |ptcl - CTF*ref|^2 / sum_k (k/sigma2_k) sum_p |ptcl|^2,
    !>               algebraically identical to 1 + crvec/norm in euclid_dists_from_crvec
    module subroutine gen_sigma_contrib( self, iref, iptcl, shvec, irot, sigma_contrib, ref_pow, ptcl_pow, v)
        class(polarft_calc),         target, intent(inout)         :: self
        integer,                     intent(in)                    :: iref, iptcl
        real(sp),                    intent(in)                    :: shvec(2)
        integer,                     intent(in)                    :: irot
        real(sp),                    intent(out)                   :: sigma_contrib(self%kfromto(1):self%kfromto(2))
        real(sp),                    optional,         intent(out) :: ref_pow(self%kfromto(1):self%kfromto(2))
        real(sp),                    optional,         intent(out) :: ptcl_pow(self%kfromto(1):self%kfromto(2))
        real(sp),                    optional,         intent(out) :: v
        integer :: i, ithr, ieo
        i    = self%pinds(iptcl)
        ithr = omp_get_thread_num() + 1
        ieo  = merge(REF_EVEN, REF_ODD, self%iseven(i))
        self%heap_vars(ithr)%pft_ref_8 = self%pfts_refs(:,self%kfromto(1):self%kfromto(2),iref,ieo)
        call sigma_contrib_of_loaded_ref(self, iptcl, shvec, irot, sigma_contrib, ref_pow, ptcl_pow, v)
    end subroutine gen_sigma_contrib

    !> gen_sigma_contrib against a supplied section instead of a bank reference (the continuous view refinement's final
    !! section, polarft_cont_calc)
    module subroutine gen_sigma_contrib_sect( self, iptcl, sect, shvec, irot, sigma_contrib )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: iptcl
        complex(sp),                 intent(in)            :: sect(self%pftsz,self%kfromto(1):self%kfromto(2))
        real(sp),                    intent(in)            :: shvec(2)
        integer,                     intent(in)            :: irot
        real(sp),                    intent(out)           :: sigma_contrib(self%kfromto(1):self%kfromto(2))
        integer :: ithr
        ithr = omp_get_thread_num() + 1
        self%heap_vars(ithr)%pft_ref_8 = sect
        call sigma_contrib_of_loaded_ref(self, iptcl, shvec, irot, sigma_contrib)
    end subroutine gen_sigma_contrib_sect

    !> the residual of the reference in the calling thread's pft_ref_8 at (shvec, irot) per shell, with the optional
    !! scale diagnostics of gen_sigma_contrib
    subroutine sigma_contrib_of_loaded_ref( self, iptcl, shvec, irot, sigma_contrib, ref_pow, ptcl_pow, v )
        class(polarft_calc),         target, intent(inout)         :: self
        integer,                     intent(in)                    :: iptcl
        real(sp),                    intent(in)                    :: shvec(2)
        integer,                     intent(in)                    :: irot
        real(sp),                    intent(out)                   :: sigma_contrib(self%kfromto(1):self%kfromto(2))
        real(sp),                    optional,         intent(out) :: ref_pow(self%kfromto(1):self%kfromto(2))
        real(sp),                    optional,         intent(out) :: ptcl_pow(self%kfromto(1):self%kfromto(2))
        real(sp),                    optional,         intent(out) :: v
        complex(dp), pointer :: pft_ref_8(:,:), shmat_8(:,:), pft_ref_tmp_8(:,:)
        real(dp)             :: norm_factor, wk, vnum, vden, ppow
        integer              :: i, ithr, k, ih
        i    = self%pinds(iptcl)
        ih = merge(1, 2, self%iseven(i))
        ithr = omp_get_thread_num() + 1
        pft_ref_8     => self%heap_vars(ithr)%pft_ref_8
        pft_ref_tmp_8 => self%heap_vars(ithr)%pft_ref_tmp_8
        shmat_8       => self%heap_vars(ithr)%shmat_8
        ! shift
        call self%gen_shmat4aln_8(ithr, real(shvec,dp), shmat_8)
        pft_ref_8 = pft_ref_8 * shmat_8(:,:self%kfromto(2))
        ! rotation
        call self%rotate_ref_8(pft_ref_8, irot, pft_ref_tmp_8)
        ! ctf
        pft_ref_tmp_8 = pft_ref_tmp_8 * real(self%ctfmats(:,:self%kfromto(2),i), dp)
        ! scale diagnostics: per-shell reference and particle power at the assigned orientation
        if( present(ref_pow) )then
            ref_pow = real(sum(real(pft_ref_tmp_8 * conjg(pft_ref_tmp_8), dp), dim=1) / real(self%pftsz, dp))
        endif
        if( present(ptcl_pow) )then
            ptcl_pow = real(sum(real(self%pfts_ptcls(:,:self%kfromto(2),i) * &
                &conjg(self%pfts_ptcls(:,:self%kfromto(2),i)), dp), dim=1) / real(self%pftsz, dp))
        endif
        ! difference
        pft_ref_tmp_8 = pft_ref_tmp_8 - self%pfts_ptcls(:,:self%kfromto(2),i)
        ! scale diagnostics: euclid objective value at the assigned orientation
        if( present(v) )then
            vnum = 0.d0
            vden = 0.d0
            do k = self%kfromto(1), self%kfromto(2)
                if( self%sigma2_noise(k,ih) <= 0. ) cycle
                wk   = real(k, dp) / real(self%sigma2_noise(k,ih), dp)
                ppow = sum(real(self%pfts_ptcls(:,k,i) * conjg(self%pfts_ptcls(:,k,i)), dp))
                vnum = vnum + wk * sum(real(pft_ref_tmp_8(:,k) * conjg(pft_ref_tmp_8(:,k)), dp))
                vden = vden + wk * ppow
            enddo
            if( vden > 0.d0 )then
                v = real(vnum / vden, sp)
            else
                v = -1.
            endif
        endif
        ! sigma2 - pre-compute normalization factor
        norm_factor = 2.d0 * real(self%pftsz, dp)
        sigma_contrib = real(sum(real(pft_ref_tmp_8 * conjg(pft_ref_tmp_8), dp), dim=1) / norm_factor)
    end subroutine sigma_contrib_of_loaded_ref

    ! the values are stored in self%crmat_many(ithr)%r( 1:nrots, ind )
    ! ind is not the natural reference index (iref) and is left to the user
    ! to access correctly with get_precalc_objfun_vals( ind, ithr, vals),
    ! the vector irefs maps ind to iref.
    ! ithr book-keeping is also left to the user
    ! TODO: add logical mask to handle empty classes
    module subroutine gen_many_objfun_vals( self, nr, irefs, iptcl, shift )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: nr
        integer,             intent(in)    :: irefs(nr)
        integer,             intent(in)    :: iptcl
        real(sp),            intent(in)    :: shift(2)
         select case(self%p_ptr%cc_objfun)
            case(OBJFUN_CC)
                THROW_HARD('Not implemented yet')
            case(OBJFUN_EUCLID)
                call self%gen_many_euclids(nr, irefs, iptcl, shift)
        end select
    end subroutine gen_many_objfun_vals

    module subroutine gen_many_euclids( self, nr, irefs, iptcl, shift )
        class(polarft_calc),         target, intent(inout) :: self
        integer,                     intent(in)            :: nr
        integer,                     intent(in)            :: irefs(nr)
        integer,                     intent(in)            :: iptcl
        real(sp),                    intent(in)            :: shift(2)
        complex(sp), pointer :: shmat(:,:)
        complex(sp)          :: acc(self%pftsz+1)
        real(dp)             :: A, v
        real(sp)             :: shift_mag_sq
        integer              :: k, kk, k0, i, j, ithr, iref, p, ieo, ih
        call self%check_ptcl_memo
        call self%check_euclid_weights
        ithr  = omp_get_thread_num() + 1
        i     = self%pinds(iptcl)
        ih = merge(1, 2, self%iseven(i))
        ieo   = merge(REF_EVEN, REF_ODD, self%iseven(i))
        k0    = self%kfromto(1)
        shmat => self%heap_vars(ithr)%shmat
        ! zero output
        self%crmat_many(ithr)%r(:,:) = ZERO
        ! Main branch: shift?
        shift_mag_sq = shift(1)*shift(1) + shift(2)*shift(2)
        if ( shift_mag_sq > SHERRSQ ) then
            ! Obtain shift matrix to apply all references
            call self%gen_shmat4aln(ithr, shift, shmat)
            ! Reference loop
            do j = 1, nr
                iref = irefs(j)
                ! S.REF
                do k = self%kfromto(1), self%kfromto(2)
                    kk = k - k0 + 1
                    self%cmat2_many(ithr)%c(1:self%pftsz,kk) = shmat(:,k) * self%pfts_refs(:,k,iref,ieo)
                    self%cmat2_many(ithr)%c(self%pftsz+1:self%nrots,kk) = &
                        conjg(self%cmat2_many(ithr)%c(1:self%pftsz,kk))
                enddo
                ! FT(S.REF)
                call fftwf_execute_dft(self%plan_fwd1_many, self%cmat2_many(ithr)%c, self%cmat2_many(ithr)%c)
                ! sum_k w_k * (FT(CTF2) x FT(REF2) - 2*FT(X.CTF) x FT(S.REF)*): the reference power from the
                ! memoised terms, the cross term shell by shell
                call term_sums(self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk,&
                    &self%ft_ptcl_wterms(1,1,i), 2*self%nk, acc)
                call euclid_cross_sums(self%pftsz+1, self%pftsz+1, self%nrots, self%nk, self%ft_ptcl_ctf(:,:,i),&
                    &self%cmat2_many(ithr)%c, self%sigma2_wk(:,ih), acc)
                self%crmat_many(ithr)%c(1:self%pftsz+1,j) = acc
            enddo
        else
            ! No shift: sum_k w_k * (FT(CTF2) x FT(REF2) - 2*FT(X.CTF) x FT(REF)*) is one dot product per bin of
            ! the memoised terms
            do j = 1, nr
                iref = irefs(j)
                call term_sums(2*self%nk, self%pftsz+1, self%ft_ref_terms(1,1,iref,ieo), 2*self%nk,&
                    &self%ft_ptcl_wterms(1,1,i), 2*self%nk, acc)
                self%crmat_many(ithr)%c(1:self%pftsz+1,j) = acc
            enddo
        endif
        ! iFFT for all references: IFFT(sum_k w_k*(FT(CTF2) x FT(REF2) - 2*FT(X.CTF) x FT(S.REF)*))
        call fftwf_execute_dft_c2r(self%plan_bwd_many_refs, &
                                    &self%crmat_many(ithr)%c, self%crmat_many(ithr)%r)
        ! normalization & exponentiation
        A = self%wsqsum_ptcl_now(iptcl) * real(2*self%nrots, dp)
        do j = 1, nr
            do p = 1, self%nrots
                v = 1.d0 + real(self%crmat_many(ithr)%r(p,j), dp) / A
                self%crmat_many(ithr)%r(p,j) = real(exp(-v),sp)
            enddo
        enddo
    end subroutine gen_many_euclids

    ! Benchmark for comparison of euclid calculation between
    ! openmp offload gpu and cpu host
    module subroutine gen_many_euclids_gpu( self, iptcl )
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: iptcl
#ifdef USE_OPENMP_OFFLOAD
        complex(sp), allocatable :: pft_ptcl(:,:)
        real(sp),    allocatable :: ref_vals(:,:), absctf(:,:)
        complex(sp)              :: crefctf, cdiff
        real                     :: ftvals(self%nrots), w(self%kfromto(1):self%kfromto(2))
        real                     :: sqsumptcl, acc, acc_c
        integer(dp)              :: t
        integer                  :: i, k, rot, rot_c, ir, jr, ref, ih
        ! particle index
        i = self%pinds(iptcl)
        ih = merge(1, 2, self%iseven(i))
        ! particle variance and shell weights
        sqsumptcl = 0.0
        do k = self%kfromto(1),self%kfromto(2)
            w(k)      = self%sigma2_wk(k,ih)
            sqsumptcl = sqsumptcl + w(k) * sum(real(self%pfts_ptcls(:,k,i)*conjg(self%pfts_ptcls(:,k,i))))
        enddo
        ! convenience allocation
        allocate(ref_vals(self%nrots,self%nrefs),source=0.0)
        allocate(pft_ptcl(self%kfromto(1):self%kfromto(2), 1:self%pftsz),&
            &absctf(self%kfromto(1):self%kfromto(2), 1:self%pftsz))
        ! tranposed particle and corresponding CTF prior to device upload
        pft_ptcl(self%kfromto(1):self%kfromto(2), 1:self%pftsz) = transpose(self%pfts_ptcls(:,self%kfromto(1):self%kfromto(2),i))
        absctf(self%kfromto(1):self%kfromto(2),   1:self%pftsz) = transpose(self%ctfmats(:,self%kfromto(1):self%kfromto(2),i))
        t = tic()
        !$omp target teams distribute&
        !$omp& map(to:self%kfromto,self%pftsz,self%nrots,self%nrefs,sqsumptcl,w)&
        !$omp& map(to:self%pfts_refs(:,self%kfromto(1):self%kfromto(2),:,REF_EVEN),pft_ptcl,absctf)&
        !$omp& map(tofrom:ref_vals)&
        !$omp& num_teams(self%nrefs)
        do ref = 1,self%nrefs               ! reference
            !$omp parallel do collapse(2) schedule(static)&
            !$omp& private(ir,jr,rot,rot_c,acc,acc_c,k,crefctf,cdiff)
            do ir = 1,self%pftsz            ! reference rotation
                do jr = 1,self%pftsz        ! particle rotation
                    rot   = modulo(jr - ir, self%nrots) + 1
                    rot_c = merge(rot + self%pftsz, rot - self%pftsz, rot <= self%pftsz)
                    acc   = 0.
                    acc_c = 0.
                    do k = self%kfromto(1), self%kfromto(2)
                        crefctf = self%pfts_refs(ir,k,ref,REF_EVEN) * absctf(k,jr)
                        cdiff   = crefctf - pft_ptcl(k, jr)
                        acc     = acc   + w(k) * real(cdiff * conjg(cdiff))
                        cdiff   = conjg(crefctf) - pft_ptcl(k, jr)
                        acc_c   = acc_c + w(k) * real(cdiff * conjg(cdiff))
                    end do
                    !$omp atomic
                    ref_vals(rot,   ref) = ref_vals(rot,  ref)  + acc
                    !$omp atomic
                    ref_vals(rot_c, ref) = ref_vals(rot_c, ref) + acc_c
                enddo
            enddo
            !$omp parallel do private(rot)
            do rot = 1, self%nrots
                ref_vals(rot, ref) = exp(-ref_vals(rot, ref) / real(sqsumptcl))
            enddo
        enddo
        !$omp end target teams distribute
        print *,'GPU: ',toc(t)
        t = tic()
        do ref = self%nrefs, 1, -1
            call self%gen_euclids(ref, iptcl, [0.,0.], ftvals)
        end do
        print *,'CPU: ',toc(t)
        print *,ref_vals(1:10,1)
        print *,ftvals(1:10)
        print *,ref_vals(self%nrots-10:,1)
        print *,ftvals(self%nrots-10:)
#endif
    end subroutine gen_many_euclids_gpu

    ! Benchmark for comparison of euclid calculation between
    ! openmp offload gpu and cpu host
    module subroutine gen_many2many_euclids_cufft( self, pfromto )
        use simple_gpu_utils
        use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer
        class(polarft_calc), intent(inout) :: self
        integer,             intent(in)    :: pfromto(2)
#ifdef USE_OPENMP_OFFLOAD
        type(c_ptr)                                  :: p_c
        complex(sp),             allocatable, target :: buffer_c(:,:)
        real(sp),                pointer             :: buffer_r(:,:)
        real(sp),                allocatable         :: ftvals(:,:), wks(:,:)
        real(dp),                allocatable         :: wsq_now(:)
        integer,                 allocatable         :: halves(:)
        real(dp)                                     :: df, max_abs, max_rel, rms, sumsq, f_gpu, f_cpu
        integer(dp)                                  :: t
        integer                                      :: i, iref, p, j, iptcl, nptcls
        integer(c_int)                               :: plan_cufft, ierr
        integer(c_int)                               :: n(1), inembed(1), onembed(1), howmany, idist, odist
        nptcls = pfromto(2) - pfromto(1) + 1
        ! Planning
        howmany = int(self%nrefs*nptcls, c_int)
        idist   = int(self%pftsz+1, c_int)
        odist   = int(self%nrots+2, c_int)
        allocate(buffer_c(idist, howmany), source=cmplx(0.,0.,sp))
        p_c     = c_loc(buffer_c(1,1))
        call c_f_pointer(p_c, buffer_r, [odist, int(howmany)])
        n(1)       = int(self%nrots, c_int)
        inembed(1) = idist
        onembed(1) = int(self%nrots, c_int)
        ! In-place batched c2R
        ierr = cufftPlan1d(plan_cufft, n(1), CUFFT_C2R, howmany)
        ! ierr = cufftPlanMany(plan_cufft, 1_c_int, n, inembed, 1_c_int, idist,&
        !       &onembed, 1_c_int, odist, CUFFT_C2R, howmany)
        if (ierr /= 0) stop 6
        ! the two per-half weight vectors and each particle's half, not a weight per shell and particle;
        ! the memoised self-terms follow the current spectra (memoize_sigma2_weights)
        wks = self%sigma2_wk
        allocate(halves(nptcls), wsq_now(nptcls))
        do iptcl = 1,nptcls
            i  = self%pinds(pfromto(1) + iptcl - 1)
            halves(iptcl)  = merge(1, 2, self%iseven(i))
            wsq_now(iptcl) = self%wsqsums_ptcls(i)
        enddo
        ! associate arays to avoid memory allocation, device attachment issues
        ! and the self object inside of the kernel
        t = tic()
        associate(ft_ref_terms => self%ft_ref_terms)
        !$omp target enter data map(to:ft_ref_terms)&
        !$omp& map(alloc:buffer_c)
        print *,'GPU - persistent data transfer time: ',toc(t)
        t = tic()
        call gen_many2many_euclids_cufft_kernel( self%kfromto, self%pftsz, self%nrefs,&
            &nptcls, self%nrots, plan_cufft, wks, halves, howmany, wsq_now,&
            &ft_ref_terms,&
            &self%ft_ctf2(:,:,pfromto(1):pfromto(2)), self%ft_ptcl_ctf(:,:,pfromto(1):pfromto(2)),&
            &buffer_c, ierr)
        if (ierr /= 0) stop 7
        ! transfer computed values to host
        !$omp target update from(buffer_c)
        ! frees up device memory and association
        !$omp target exit data map(delete:ft_ref_terms)
        !$omp target exit data map(delete:buffer_c)
        end associate
        print *,'GPU: ',toc(t)
        ierr = cufftDestroy(plan_cufft)
        if (ierr /= 0) stop 9
        ! Host computation for comparison
        allocate(ftvals(self%nrots,howmany))
        t = tic()
        do iptcl = pfromto(1), pfromto(2)
            do iref = 1, self%nrefs
                j = (iptcl - pfromto(1))*self%nrefs + iref
                call self%gen_euclids(iref, iptcl, [0.,0.], ftvals(:,j))
            enddo
        enddo
        print *,'CPU: ',toc(t)
        max_abs   = 0.d0
        max_rel   = 0.d0
        sumsq     = 0.d0
        do j = 1, howmany
            do p = 1, self%nrots
                f_gpu = real(buffer_r(p,j), dp)
                f_cpu = real(ftvals(p,j), dp)
                df = abs(f_gpu - f_cpu)
                sumsq = sumsq + df * df
                if (df > max_abs) then
                    max_abs = df
                endif
                max_rel = max(max_rel, df / max(abs(f_cpu), 1.d-14))
            enddo
        enddo
        rms = sqrt(sumsq / real(howmany * self%nrots, dp))
        print '(a,3es16.7)', 'CUFFT/gen_euclids max_abs/max_rel/rms=', max_abs, max_rel, rms
        deallocate(buffer_c, ftvals, wks, halves, wsq_now)
#endif
    end subroutine gen_many2many_euclids_cufft

    subroutine gen_many2many_euclids_cufft_kernel( kfromto, pftsz, nrefs, nptcls, nrots,&
        &plan_cufft, wks, halves, howmany, wsqsums_ptcls, &
        &ft_ref_terms,&
        &ft_ctf2, ft_ptcl_ctf, buffer_c, ierr )
        use  simple_gpu_utils
        use, intrinsic :: iso_c_binding, only: c_loc, c_int, c_ptr
        integer,             intent(in)            :: kfromto(2), pftsz, nrefs, nptcls, nrots, howmany
        integer(c_int),      intent(in)            :: plan_cufft
        real(sp),            intent(in)            :: wks(kfromto(1):kfromto(2), 2) !< k/sigma2 of the two halves
        integer,             intent(in)            :: halves(nptcls)                !< each particle's half (column of wks)
        real(dp),            intent(in)            :: wsqsums_ptcls(nptcls)
        !> the reference terms: conj(FT(REF2)) on rows 1..nk, FT(REF) on rows nk+1..2nk of every bin
        complex(sp),         intent(in)            :: ft_ref_terms(2*(kfromto(2)-kfromto(1)+1),pftsz+1,nrefs,N_REF_PARITIES)
        complex(sp),         intent(in)            :: ft_ctf2 (    pftsz+1, kfromto(1):kfromto(2), nptcls)
        complex(sp),         intent(in)            :: ft_ptcl_ctf( pftsz+1, kfromto(1):kfromto(2), nptcls)
        complex(sp),         target, intent(inout) :: buffer_c(pftsz+1,howmany)
        integer(c_int),      intent(out)           :: ierr
#ifdef USE_OPENMP_OFFLOAD
        type(c_ptr) :: p_c
        complex(sp) :: c, d
        real(dp)    :: A
        integer     :: iptcl, iref, p, k, kk, nk, j
        nk = kfromto(2) - kfromto(1) + 1
        !$omp target teams distribute parallel do collapse(3)&
        !$omp& map(to:kfromto, pftsz, nrefs, nptcls, wks, halves, nk)&
        !$omp& map(present, to:ft_ref_terms)&
        !$omp& map(present, alloc:buffer_c)&
        !$omp& map(to:ft_ctf2, ft_ptcl_ctf)&
        !$omp& private(k,kk,c,d,iref,iptcl,p,j)
        do iptcl = 1, nptcls
            do iref = 1, nrefs
                do p = 1, pftsz+1
                    j = (iptcl - 1)*nrefs + iref
                    d = cmplx(0.,0.,sp)
                    do k = kfromto(1), kfromto(2)
                        kk = k - kfromto(1) + 1
                        c = ft_ctf2(p,k,iptcl) * conjg(ft_ref_terms(kk,p,iref,REF_EVEN))
                        c = c - 2.0_sp * ft_ptcl_ctf(p,k,iptcl) * conjg(ft_ref_terms(nk+kk,p,iref,REF_EVEN))
                        d = d + wks(k,halves(iptcl)) * c
                    end do
                    buffer_c(p,j) = d
                enddo
            enddo
        enddo
        !$omp end target teams distribute parallel do
        ! backwards FT
        p_c  = omp_get_mapped_ptr(c_loc(buffer_c(1,1)), 0)
        ierr = cufftExecC2R(plan_cufft, p_c, p_c)
        ! Normalization is performed on complex values for convenience
        !$omp target teams distribute parallel do collapse(2)&
        !$omp& map(to:nrots, wsqsums_ptcls)&
        !$omp& private(iptcl,A,iref,j,p)
        do iptcl = 1,nptcls
            do iref = 1,nrefs
                A = wsqsums_ptcls(iptcl) * real(2*nrots, dp)
                j = (iptcl-1) * nrefs + iref
                do p = 1, pftsz
                    buffer_c(p,j)%re = real(exp(-(1.d0 + real(buffer_c(p,j)%re, dp) / A)), sp)
                    buffer_c(p,j)%im = real(exp(-(1.d0 + real(buffer_c(p,j)%im, dp) / A)), sp)
                enddo
            enddo
        enddo
        !$omp end target teams distribute parallel do
#else
        ierr = 0_c_int
#endif
    end subroutine gen_many2many_euclids_cufft_kernel

end submodule simple_polarft_corr
