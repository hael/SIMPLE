!@descr: flex_pca: the M-step backend -- storage and lifecycle of one fit's coupled M-step system on the PCG lattice
module simple_flex_pca_mstep
use simple_core_module_api,               only: dp, fplane_type, logfhandle, ori, simple_exception
use simple_parameters,                    only: parameters
use simple_builder,                       only: builder
use simple_image,                         only: image
use simple_ori,                           only: ori
use simple_flex_pca_coupled_op,                  only: flex_coupled_op, flex_mstep_outcome_t, flex_support_environment
use simple_flex_reconstructor_latent_ops, only: projected_model_kfromto
implicit none

public :: flex_fit_mstep
private
#include "simple_local_flags.inc"

!> the M-step system: the PCG operator, its packed pair kernels and right-hand sides per half, the solved
!! halves and the paired-merge snapshot
type :: flex_fit_mstep
    integer                                 :: npairs     = 0
    logical                                 :: l_mg_stash = .false.             !< stash present (driver-gated)
    integer                                 :: mg_ncomp   = 0, mg_npairs = 0    !< entry rank of the stashed iteration
    real,                       allocatable :: mg_kpe(:,:), mg_kpo(:,:)         !< (npairs, npk) packed pair kernels on the band list
    complex,                    allocatable :: mg_rpe(:,:), mg_rpo(:,:)         !< (ncomp, npk) packed right-hand sides on the band list
    type(flex_support_environment), allocatable :: env                              !< support/window state owned by this fit
    type(flex_coupled_op)                        :: pcg                              !< lattice, envelopes, support, finalized kernels
    real,                       allocatable :: kacc_e(:,:), kacc_o(:,:)         !< expanded-lattice accumulators on the band list (inserting processes)
    real,                       allocatable :: kpk_e(:,:), kpk_o(:,:)           !< packed pair kernels on the physical band list: transport, reduction and merge form
    complex,                    allocatable :: racc_e(:,:), racc_o(:,:)         !< right-hand-side accumulators on the band list
    complex,                    allocatable :: rpk_e(:,:), rpk_o(:,:)           !< packed right-hand sides on the physical band list
    real,                       allocatable :: u_e(:,:,:,:), u_o(:,:,:,:)       !< (box,box,box,ncomp) the solved halves
    type(image),                allocatable :: mg_prev(:)                       !< entry-frame orthonormal basis images
  contains
    procedure :: begin_iteration         => mstep_begin_iteration          !< the operator and the packed sums at this rank
    procedure :: accumulate_batch        => mstep_accumulate_batch         !< the PCG kernels and rhs += one batch
    procedure :: reduce_local            => mstep_reduce_local             !< fold this process's accumulators into the packed sums
    procedure :: apply_ridge             => mstep_apply_ridge              !< the cross-fit SSNR ridge on the operator
    procedure :: solve_halves            => mstep_solve_halves             !< the coupled per-halfset solve
    procedure :: snapshot_for_pair_merge => mstep_snapshot_for_pair_merge  !< raw statistics + entry frame for the paired merge
    procedure :: kill_iteration          => mstep_kill_iteration           !< free the solved halves
    procedure :: kill                    => mstep_kill
end type flex_fit_mstep


contains

    !> The system at this rank: the solver's lattice and support with the packed kernel and right-hand-side
    !! sums zeroed (the full-range accumulators are allocated by the first batch of an inserting process)
    subroutine mstep_begin_iteration( self, params, ncomp )
        class(flex_fit_mstep), intent(inout) :: self
        class(parameters),     intent(inout) :: params
        integer,               intent(in)    :: ncomp
        integer :: kfr_rec(2)
        self%npairs = (ncomp*(ncomp+1))/2
        if( .not. allocated(self%env) )then
            allocate(self%env)
            call self%env%new(params%mskfile, params%box, params%smpd, &
                &params%mskdiam, params%box_crop, params%smpd_crop)
        endif
        if( allocated(self%kacc_e) ) deallocate(self%kacc_e)
        if( allocated(self%kacc_o) ) deallocate(self%kacc_o)
        if( allocated(self%kpk_e) ) deallocate(self%kpk_e)
        if( allocated(self%kpk_o) ) deallocate(self%kpk_o)
        if( allocated(self%racc_e) ) deallocate(self%racc_e)
        if( allocated(self%racc_o) ) deallocate(self%racc_o)
        if( allocated(self%rpk_e) ) deallocate(self%rpk_e)
        if( allocated(self%rpk_o) ) deallocate(self%rpk_o)
        call self%pcg%new(params%box_crop, params%smpd_crop, ncomp)
        kfr_rec = projected_model_kfromto(params%box_crop, params%smpd_crop, params%lp)
        call self%env%install_window(self%pcg, kfr_rec(2), params%msk_crop)
        call self%pcg%alloc_packed(self%kpk_e)
        call self%pcg%alloc_packed(self%kpk_o)
        call self%pcg%alloc_rhs_packed(self%rpk_e)
        call self%pcg%alloc_rhs_packed(self%rpk_o)
        write(logfhandle,'(A,F8.2,A,F8.2,A,F8.2,A,F8.2,A)') '>>> FLEX_PCA PROBE PCG pair kernels: packed even+odd ', &
            &2.d0*self%pcg%bytes_packed()/1.d9, ' GB, accumulators even+odd ', 2.d0*self%pcg%bytes_accum()/1.d9, &
            &' GB; right-hand sides: packed ', 2.d0*self%pcg%bytes_rhs_packed()/1.d9, ' GB, accumulators ', &
            &2.d0*self%pcg%bytes_rhs_accum()/1.d9, ' GB'
        call flush(logfhandle)
    end subroutine mstep_begin_iteration

    !> One batch's pair-weighted Gram kernels and right-hand sides at doubled coordinates, per half
    !! (the accumulators live only on inserting processes; the master reduces the packed sums)
    subroutine mstep_accumulate_batch( self, build, orientations, fpls, zbatch, dens, valid_e, valid_o, batchsz )
        class(flex_fit_mstep), intent(inout) :: self
        type(builder),         intent(inout) :: build
        type(ori),             intent(inout) :: orientations(:)
        type(fplane_type),     intent(inout) :: fpls(:)
        real(dp),              intent(in)    :: zbatch(:,:), dens(:,:,:)
        logical,               intent(in)    :: valid_e(:), valid_o(:)
        integer,               intent(in)    :: batchsz
        if( .not. allocated(self%kacc_e) ) call self%pcg%alloc_accum(self%kacc_e)
        if( .not. allocated(self%kacc_o) ) call self%pcg%alloc_accum(self%kacc_o)
        if( .not. allocated(self%racc_e) ) call self%pcg%alloc_rhs_accum(self%racc_e)
        if( .not. allocated(self%racc_o) ) call self%pcg%alloc_rhs_accum(self%racc_o)
        call self%pcg%accumulate(self%kacc_e, build%pgrpsyms, orientations(:batchsz), fpls(:batchsz), &
            &dens(:,:,:batchsz), valid_e(:batchsz), batchsz)
        call self%pcg%accumulate(self%kacc_o, build%pgrpsyms, orientations(:batchsz), fpls(:batchsz), &
            &dens(:,:,:batchsz), valid_o(:batchsz), batchsz)
        call self%pcg%accumulate_rhs(self%racc_e, build%pgrpsyms, orientations(:batchsz), fpls(:batchsz), &
            &zbatch(:,:batchsz), valid_e(:batchsz), batchsz)
        call self%pcg%accumulate_rhs(self%racc_o, build%pgrpsyms, orientations(:batchsz), fpls(:batchsz), &
            &zbatch(:,:batchsz), valid_o(:batchsz), batchsz)
    end subroutine mstep_accumulate_batch

    !> Fold this process's kernel and right-hand-side accumulators into the packed sums (adds; the
    !! distributed master has no accumulators and receives the parts' packed sums instead)
    subroutine mstep_reduce_local( self )
        class(flex_fit_mstep), intent(inout) :: self
        if( allocated(self%kacc_e) ) call self%pcg%fold_accum(self%kacc_e, self%kpk_e)
        if( allocated(self%kacc_o) ) call self%pcg%fold_accum(self%kacc_o, self%kpk_o)
        if( allocated(self%racc_e) ) call self%pcg%fold_rhs(self%racc_e, self%rpk_e)
        if( allocated(self%racc_o) ) call self%pcg%fold_rhs(self%racc_o, self%rpk_o)
    end subroutine mstep_reduce_local

    !> The cross-fit SSNR shrinkage ridge: per component and shell in the operator and its preconditioner
    subroutine mstep_apply_ridge( self, invtau2 )
        class(flex_fit_mstep), intent(inout) :: self
        real,                  intent(in)    :: invtau2(:,:)
        call self%pcg%set_ridge(invtau2)
    end subroutine mstep_apply_ridge

    !> Coupled M-step solve: the components share one k x k normal matrix sum_i |CTF|^2 E[z_i z_i'],
    !! so the basis volumes are solved together per halfset, into u_e and u_o.
    subroutine mstep_solve_halves( self, params, ncomp, it_eff )
        class(flex_fit_mstep), intent(inout) :: self
        class(parameters),     intent(in)    :: params
        integer,               intent(in)    :: ncomp, it_eff
        type(flex_mstep_outcome_t) :: rec_out
        if( allocated(self%u_e) ) deallocate(self%u_e)
        if( allocated(self%u_o) ) deallocate(self%u_o)
        allocate(self%u_e(params%box_crop,params%box_crop,params%box_crop,ncomp))
        allocate(self%u_o, mold=self%u_e)
        ! each half from zero on its own kernels, on the support
        call self%pcg%finalize(self%kpk_e)
        call self%pcg%solve(self%rpk_e, params%maxits_rec, params%rtol, self%u_e, rec_out, 'FLEX_PCA PCG MSTEP even')
        call log_rec_outcome('even', rec_out)
        call self%pcg%finalize(self%kpk_o)
        call self%pcg%solve(self%rpk_o, params%maxits_rec, params%rtol, self%u_o, rec_out, 'FLEX_PCA PCG MSTEP odd')
        call log_rec_outcome('odd', rec_out)
        call self%pcg%clear_ridge

    contains

        subroutine log_rec_outcome( half, res )
            character(len=*),         intent(in) :: half
            type(flex_mstep_outcome_t), intent(in) :: res
            write(logfhandle,'(A,I0,A,A,A,I0,A,ES10.3,A,ES10.3,A,ES10.3,A,A,A,ES10.3,A,ES10.3,A,F7.4,A,ES10.3,A,F8.1)') &
                &'>>> FLEX_PCA PCG MSTEP it=', it_eff, ' ', trim(half), '  iters=', res%iteration_count, &
                &'  init=', res%initial_rel_residual, '  resid=', res%final_rel_residual, '  update=', &
                &res%final_rel_update, '  stop=', trim(res%stop_reason), '  |b|=', res%rhs_norm, '  |x0|=', &
                &res%start_norm, '  corr(b,Bx0)=', res%start_corr, '  scale=', res%start_scale, '  seconds=', res%seconds
            call flush(logfhandle)
        end subroutine log_rec_outcome

    end subroutine mstep_solve_halves

    !> Snapshot the LAST-iteration raw M-step sufficient statistics (packed kernels and right-hand sides) and
    !! the entry frame for the paired merge: after the reductions, before solve_halves. Overwrites every
    !! iteration: any iteration can turn out to be the last. prev_real holds the PREVIOUS iteration's
    !! delivered basis == the frame the statistics' latents live in.
    subroutine mstep_snapshot_for_pair_merge( self, ncomp, prev_real )
        class(flex_fit_mstep),    intent(inout)           :: self
        integer,                  intent(in)              :: ncomp
        type(image),              allocatable, intent(in) :: prev_real(:)
        integer :: q
        if( .not. (allocated(self%kpk_e) .and. allocated(self%rpk_e)) ) &
            &THROW_HARD('snapshot_for_pair_merge: no live M-step sums to stash')
        if( allocated(self%mg_kpe) ) deallocate(self%mg_kpe)
        if( allocated(self%mg_kpo) ) deallocate(self%mg_kpo)
        if( allocated(self%mg_rpe) ) deallocate(self%mg_rpe)
        if( allocated(self%mg_rpo) ) deallocate(self%mg_rpo)
        allocate(self%mg_kpe, source=self%kpk_e)
        allocate(self%mg_kpo, source=self%kpk_o)
        allocate(self%mg_rpe, source=self%rpk_e)
        allocate(self%mg_rpo, source=self%rpk_o)
        self%mg_ncomp  = ncomp
        self%mg_npairs = self%npairs
        ! entry-frame basis images (absent only at iteration 1; the driver requires >= 2 iterations)
        if( allocated(self%mg_prev) )then
            do q = 1, size(self%mg_prev)
                call self%mg_prev(q)%kill
            end do
            deallocate(self%mg_prev)
        endif
        if( allocated(prev_real) )then
            if( size(prev_real) /= ncomp ) &
                &THROW_HARD('snapshot_for_pair_merge: entry frame rank /= accumulator rank')
            allocate(self%mg_prev(ncomp))
            do q = 1, ncomp
                call self%mg_prev(q)%copy(prev_real(q))
            end do
        endif
        self%l_mg_stash = .true.
    end subroutine mstep_snapshot_for_pair_merge

    !> Free the solved halves after the tail (the packed kernels persist to the next begin_iteration,
    !! which reallocates them at the new rank)
    subroutine mstep_kill_iteration( self )
        class(flex_fit_mstep), intent(inout) :: self
        if( allocated(self%u_e) ) deallocate(self%u_e)
        if( allocated(self%u_o) ) deallocate(self%u_o)
    end subroutine mstep_kill_iteration

    subroutine mstep_kill( self )
        class(flex_fit_mstep), intent(inout) :: self
        integer :: q
        if( allocated(self%u_e)    ) deallocate(self%u_e)
        if( allocated(self%u_o)    ) deallocate(self%u_o)
        ! ---- paired-merge stash ----
        self%l_mg_stash = .false.
        self%mg_ncomp   = 0
        self%mg_npairs  = 0
        if( allocated(self%mg_prev) )then
            do q = 1, size(self%mg_prev)
                call self%mg_prev(q)%kill
            end do
            deallocate(self%mg_prev)
        endif
        ! accumulators and packed sums (kernel and rhs, per half, plus the pair-merge stash) and the operator
        if( allocated(self%kacc_e) ) deallocate(self%kacc_e)
        if( allocated(self%kacc_o) ) deallocate(self%kacc_o)
        if( allocated(self%kpk_e)  ) deallocate(self%kpk_e)
        if( allocated(self%kpk_o)  ) deallocate(self%kpk_o)
        if( allocated(self%mg_kpe) ) deallocate(self%mg_kpe)
        if( allocated(self%mg_kpo) ) deallocate(self%mg_kpo)
        if( allocated(self%racc_e) ) deallocate(self%racc_e)
        if( allocated(self%racc_o) ) deallocate(self%racc_o)
        if( allocated(self%rpk_e)  ) deallocate(self%rpk_e)
        if( allocated(self%rpk_o)  ) deallocate(self%rpk_o)
        if( allocated(self%mg_rpe) ) deallocate(self%mg_rpe)
        if( allocated(self%mg_rpo) ) deallocate(self%mg_rpo)
        call self%pcg%kill
        if( allocated(self%env) )then
            call self%env%kill
            deallocate(self%env)
        endif
        self%npairs = 0
    end subroutine mstep_kill

end module simple_flex_pca_mstep
