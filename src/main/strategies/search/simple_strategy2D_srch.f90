!@descr: common strategy2D methods and type specification for polymorphic strategy2D object creation are delegated to this class
module simple_strategy2D_srch
use simple_core_module_api, only: dp
use simple_pftc_srch_api
use simple_strategy2D_alloc,   only: prep_strategy2D_thread, s2D, is_fresh_2D_start
use simple_eul_prob_tab2D,     only: eul_prob_tab2D
use simple_eul_prob_tab_utils, only: record_shift_state, prob_rnd_scope, prob_insert_inpl
use simple_rnd,                only: rnd_keyed_int, rnd_draw_key, RND_FAM_ASSIGN
use simple_pftc_shsrch_grad,   only: pftc_shsrch_grad
use simple_shiftmap_srch,      only: shiftmap_srch
use simple_builder,            only: builder
implicit none

public :: strategy2D_srch, strategy2D_spec
private
#include "simple_local_flags.inc"

type strategy2D_spec
    type(eul_prob_tab2D),   pointer :: eulprob_obj_part2D => null()
    type(prob_insert_inpl), pointer :: inpl_ins           => null() ! the batch's posterior-weighted in-plane insertion, else null
    real                            :: stoch_bound        = 0.
    integer                         :: iptcl              = 0       ! global particle index
    integer                         :: iptcl_batch        = 0       ! maps to index in batch
    integer                         :: iptcl_map          = 0       ! index in all contiguous batches
end type strategy2D_spec

type strategy2D_srch
    class(parameters),   pointer     :: p_ptr => null()       ! pointer to parameters
    class(builder),      pointer     :: b_ptr => null()       ! build handle for access to pftc
    type(pftc_shsrch_grad)           :: grad_shsrch_obj       ! origin shift search object, L-BFGS with gradient
    type(pftc_shsrch_grad)           :: grad_shsrch_obj2      ! fixed-angle origin shift search object
    type(pftc_shsrch_grad)           :: grad_shsrch_first_obj ! initial shift search on the previous reference
    type(shiftmap_srch), allocatable :: smap                  ! the polar shift map under the key (l_map_run)
    integer                          :: nrefs           = 0   ! number of references
    integer                          :: nrots           = 0   ! number of in-plane rotations in polar representation
    integer                          :: nrefs_eval      = 0   ! nr of references evaluated
    integer                          :: nsolns          = 0   ! # distinct refs with a stored solution this search
    integer                          :: prev_class      = 0   ! previous class index
    integer                          :: prev_class_mi   = 0   ! previous class used for overlap reporting
    integer                          :: best_class      = 0   ! best class index found by search
    integer                          :: best_rot        = 0   ! best in-plane rotation found by search
    integer                          :: prev_rot        = 0   ! previous in-plane rotation found by search
    integer                          :: iptcl           = 0   ! global particle index
    integer                          :: iptcl_batch     = 0   ! index in pre-allocated batch array
    integer                          :: iptcl_map       = 0   ! index in all contiguous batches combined
    integer                          :: ithr            = 0   ! current thread
    real                             :: prev_shvec(2)   = 0.  ! previous origin shift vector
    real                             :: best_shvec(2)   = 0.  ! best shift vector found by search
    real                             :: xy_first(2)     = 0.  ! initial shifts identified by searching the previous best reference
    real                             :: xy_first_rot(2) = 0.  ! initial shifts identified by searching the previous best reference, rotated
    real                             :: prev_corr       = -1. ! previous best correlation
    real                             :: best_corr       = -1. ! best corr found by search
    real                             :: trs             = 0.  ! shift boundary
    logical                          :: l_sh_first      = .false. ! Whether to search the shifts on previous best reference
    logical                          :: l_fresh_start   = .false. ! Whether previous alignment parameters are intentionally ignored
    logical                          :: l_map_run       = .false. ! the classic search centres with the polar shift map (shift_sigma)
    logical                          :: l_map           = .false. ! ... and searches this particle's shifts this iteration
    logical                          :: l_peaks_mapped  = .false. ! the peaks' joint in-plane screen refined the classes this search
  contains
    procedure          :: new
    procedure          :: prep4srch
    procedure          :: inpl_srch_first
    procedure          :: inpl_srch
    procedure          :: inpl_srch_peaks
    procedure, private :: map_srch
    procedure          :: store_solution
    procedure          :: note_origin_best
    procedure          :: assign_ori
    procedure          :: kill
end type strategy2D_srch

contains

    subroutine new( self, params, spec, build )
        class(strategy2D_srch),    intent(inout) :: self
        class(parameters), target, intent(in)    :: params
        class(strategy2D_spec),    intent(in)    :: spec
        class(builder),    target, intent(in)    :: build
        real :: lims(2,2), lims_init(2,2)
        call self%kill
        ! set pointer to parameters
        self%p_ptr => params
        ! set pointer to builder
        self%b_ptr => build
        ! set constants
        self%iptcl       = spec%iptcl
        self%iptcl_batch = spec%iptcl_batch
        self%iptcl_map   = spec%iptcl_map
        self%nrefs       = self%p_ptr%ncls
        self%nrots       = self%b_ptr%pftc%get_nrots()
        if( self%nrots < 1 ) THROW_HARD('strategy2D_srch constructed before PFTC rotations were initialized')
        self%nrefs_eval  = 0
        ! the polar shift map under the key: the classic modes' own path (the probability tables' consumer reads
        ! its poses from the table)
        self%l_map_run = self%p_ptr%l_centring .and. (.not. self%p_ptr%l_prob_align_mode) .and. &
            &trim(self%p_ptr%tseries) /= 'yes'
        if( self%l_map_run )then
            if( .not. allocated(self%smap) ) allocate(self%smap)
            call self%smap%new(params, build)
        endif
        ! construct composites
        self%trs        =  self%p_ptr%trs
        lims(:,1)       = -self%p_ptr%trs
        lims(:,2)       =  self%p_ptr%trs
        lims_init(:,1)  = -SHC_INPL_TRSHWDTH
        lims_init(:,2)  =  SHC_INPL_TRSHWDTH
        if( trim(self%p_ptr%tseries).eq.'yes' )then
            ! shift only search
            call self%grad_shsrch_obj%new_fixed(self%b_ptr, lims, lims_init=lims_init,&
                maxits=self%p_ptr%maxits_sh)
            call self%grad_shsrch_first_obj%new_fixed(self%b_ptr, lims, lims_init=lims_init,&
                maxits=self%p_ptr%maxits_sh, coarse_init=.true.)
        else
            call self%grad_shsrch_obj%new_alternating(self%b_ptr, lims, lims_init=lims_init,&
                &maxits=self%p_ptr%maxits_sh)
            if( .not. self%l_map_run ) call self%grad_shsrch_first_obj%new_alternating(self%b_ptr, lims,&
                &lims_init=lims_init, maxits=self%p_ptr%maxits_sh, coarse_init=.true.)
        endif
        call self%grad_shsrch_obj2%new_fixed(self%b_ptr, lims, lims_init=lims_init,&
            &maxits=self%p_ptr%maxits_sh)
    end subroutine new

    subroutine prep4srch( self, os )
        class(strategy2D_srch), intent(inout) :: self
        class(oris),            intent(inout) :: os
        real    :: corrs(self%nrots)
        logical :: has_been_searched
        self%nrefs_eval = 0
        self%nsolns     = 0
        self%ithr       = omp_get_thread_num() + 1
        ! find previous discrete alignment parameters
        self%l_fresh_start = is_fresh_2D_start(self%p_ptr, self%p_ptr%which_iter, os%isthere(self%iptcl,'class'))
        if( self%l_fresh_start )then
            self%prev_class    = 0
            self%prev_class_mi = 0
            self%prev_rot      = 1
            self%prev_shvec    = 0.
        else
            self%prev_class_mi = nint(os%get(self%iptcl,'class')) ! class index before any fallback
            self%prev_class    = self%prev_class_mi
            self%prev_rot      = self%b_ptr%pftc%get_roind(360.-os%e3get(self%iptcl)) ! in-plane angle index
            if( self%prev_rot < 1 .or. self%prev_rot > self%nrots ) &
                THROW_HARD('Invalid previous in-plane rotation index')
            self%prev_shvec = os%get_2Dshift(self%iptcl) ! shift vector
        endif
        self%best_shvec = 0.
        if( self%prev_class > 0 )then
            if( s2D%cls_pops(self%prev_class) > 0 )then
                ! all done
            else
                ! for limiting cases
                call pick_populated_class
            endif
        else
            ! initialization
            call pick_populated_class
        endif
        ! set best to previous best by default
        self%best_class = self%prev_class
        self%best_rot   = self%prev_rot
        ! calculate previous best corr (treshold for better)
        call self%b_ptr%pftc%gen_objfun_vals(self%prev_class, self%iptcl, [0.,0.], corrs)
        if( self%p_ptr%cc_objfun == OBJFUN_CC )then
            self%prev_corr  = max(0., corrs(self%prev_rot))
        else
            self%prev_corr  = corrs(self%prev_rot)
        endif
        self%best_corr = self%prev_corr
        ! whether to search shifts first
        has_been_searched = (.not. self%l_fresh_start) .and. os%has_been_searched(self%iptcl)
        self%l_sh_first   = s2D%do_inplsrch(self%iptcl_batch) .and. self%p_ptr%l_doshift &
            &.and. has_been_searched
        ! under the key no seed at the previous class: the candidates are scored at the stored shift and the map
        ! locates the shift
        self%l_map          = self%l_map_run .and. s2D%do_inplsrch(self%iptcl_batch)
        self%l_peaks_mapped = .false.
        if( self%l_map )then
            self%l_sh_first = .false.
            call self%smap%prep(self%iptcl)
        endif
        self%xy_first     =  0.
        self%xy_first_rot =  0.
        ! init per-thread class-space arrays
        call prep_strategy2D_thread(self%ithr)
        ! under the key the previous class competes in the joint in-plane screen at its stored-shift score
        if( self%l_map )then
            call self%store_solution(self%prev_class, self%prev_rot, self%prev_corr)
            call self%note_origin_best(self%prev_class, [0.,0.], corrs)
        endif
    contains

        ! a populated class drawn uniformly until one is found: on the probabilistic routes keyed on the particle
        ! (family ASSIGN with the pick's ordinal from 1; the assignment draw is ordinal 0), so the pick depends on
        ! the particle and the iteration alone; on the classic routes the intrinsic stream, as before
        subroutine pick_populated_class
            integer :: ipick
            ipick = 0
            do
                ipick = ipick + 1
                if( self%p_ptr%l_prob_align_mode )then
                    self%prev_class = rnd_keyed_int(rnd_draw_key(prob_rnd_scope(self%p_ptr%which_iter, .true.), &
                        &self%iptcl, RND_FAM_ASSIGN, ordinal=ipick), self%nrefs)
                else
                    self%prev_class = irnd_uni(self%nrefs)
                endif
                if( s2D%cls_pops(self%prev_class) > 0 ) exit
            enddo
        end subroutine pick_populated_class

    end subroutine prep4srch

    subroutine inpl_srch_first( self )
        class(strategy2D_srch), intent(inout) :: self
        real    :: cxy(3), rotmat(2,2)
        integer :: irot
        self%best_shvec = [0.,0.]
        if( .not. self%l_sh_first ) return
        irot = 0
        call self%grad_shsrch_first_obj%set_indices(self%prev_class, self%iptcl)
        if( .not.self%grad_shsrch_first_obj%does_opt_angle() )then
            ! shift-only optimization
            irot = self%prev_rot
        endif
        cxy = self%grad_shsrch_first_obj%minimize(irot=irot, sh_rot=.false.)
        if( irot == 0 ) cxy(2:3) = 0.
        self%xy_first = cxy(2:3)
        self%xy_first_rot = 0.
        if( irot > 0 )then
            ! rotate the shift vector to the frame of reference
            call rotmat2d(self%b_ptr%pftc%get_rot(irot), rotmat)
            self%xy_first_rot = matmul(cxy(2:3), rotmat)
            ! update best
            self%best_corr  = cxy(1)
            self%best_rot   = irot
            self%best_shvec = self%xy_first_rot
        endif
    end subroutine inpl_srch_first

    subroutine inpl_srch( self )
        class(strategy2D_srch), intent(inout) :: self
        real    :: cxy(3)
        integer :: irot
        irot = 0
        if( self%l_map )then
            ! the joint in-plane screen of the scored classes and the committed pose (the peaks' joint in-plane screen already ran when it did)
            if( .not. self%l_peaks_mapped ) call self%map_srch(1, .false.)
            call commit_mapped_class
        else if( s2D%do_inplsrch(self%iptcl_batch) )then
            self%best_shvec = [0.,0.]
            call self%grad_shsrch_obj%set_indices(self%best_class, self%iptcl)
            if( .not.self%grad_shsrch_obj%does_opt_angle() )then
                ! shift-only optimization
                irot = self%best_rot
            endif
            if( self%l_sh_first )then
                cxy = self%grad_shsrch_obj%minimize(irot=irot, xy_in=self%xy_first)
            else
                cxy = self%grad_shsrch_obj%minimize(irot=irot)
            endif
            if( irot > 0 )then
                self%best_corr  = cxy(1)
                self%best_rot   = irot
                self%best_shvec = cxy(2:3)
            endif
        endif

    contains

        ! the committed pose under the key: the class the peaks' sampling chose, else the best class entry after the
        ! joint in-plane screen (the mode's choice or a screened class that beat it); its mapped pose when the refinement (or its cell)
        ! beat its stored-shift score, else the stored shift
        subroutine commit_mapped_class
            real    :: corr, sh(2), sdev
            integer :: irot_m, iref
            logical :: found, valid
            if( .not. self%l_peaks_mapped )then
                do iref = 1, self%nrefs
                    if( s2D%cls_pops(iref) <= 0 .or. s2D%class_space_inplinds(iref,self%ithr) <= 0 ) cycle
                    if( s2D%class_space_corrs(iref,self%ithr) > self%best_corr )then
                        self%best_class = iref
                        self%best_rot   = s2D%class_space_inplinds(iref,self%ithr)
                        self%best_corr  = s2D%class_space_corrs(iref,self%ithr)
                    endif
                enddo
            endif
            self%best_shvec = 0.
            call self%smap%get_result(self%best_class, found, valid, irot_m, corr, sh, sdev)
            if( found .and. valid )then
                self%best_rot   = irot_m
                self%best_corr  = corr
                self%best_shvec = sh
            endif
        end subroutine commit_mapped_class

    end subroutine inpl_srch

    ! The joint in-plane screen and the refinement of the polar shift map over the classes scored at the stored shift, the
    ! previous one included, as the tables screen their rows: one refined for the committed pose, npeaks for the
    ! peaks, whose entries then are the only valid ones, as in the legacy peaks. A refined pose that beat its
    ! class's stored-shift score replaces the class's entry
    subroutine map_srch( self, npeaks, l_peaks )
        class(strategy2D_srch), intent(inout) :: self
        integer,                intent(in)    :: npeaks
        logical,                intent(in)    :: l_peaks
        integer, allocatable :: refs(:), irots0(:)
        real,    allocatable :: corrs0(:), best0(:)
        real    :: corr, sh(2), sdev
        integer :: iref, irot_m, i, n
        logical :: found, valid
        n = count(s2D%cls_pops > 0 .and. s2D%class_space_inplinds(:,self%ithr) > 0)
        allocate(refs(n), irots0(n), corrs0(n), best0(n))
        n = 0
        do iref = 1, self%nrefs
            if( s2D%cls_pops(iref) <= 0 .or. s2D%class_space_inplinds(iref,self%ithr) <= 0 ) cycle
            n = n + 1
            refs(n)   = iref
            irots0(n) = s2D%class_space_inplinds(iref,self%ithr)
            corrs0(n) = s2D%class_space_corrs(iref,self%ithr)
            best0(n)  = s2D%class_space_best0(iref,self%ithr)
        enddo
        if( n == 0 )then
            ! the committed class alone, also when the strategy stored no class entry
            if( allocated(refs) ) deallocate(refs, irots0, corrs0, best0)
            refs   = [self%best_class]
            irots0 = [self%best_rot]
            corrs0 = [self%best_corr]
            best0  = [s2D%class_space_best0(self%best_class,self%ithr)]
        endif
        call self%smap%srch(refs, corrs0, npeaks, best0=best0)
        if( l_peaks )then
            s2D%class_space_corrs(   :,self%ithr) = -1.
            s2D%class_space_inplinds(:,self%ithr) = 0
        endif
        do i = 1, size(refs)
            call self%smap%get_result(refs(i), found, valid, irot_m, corr, sh, sdev)
            if( .not. found ) cycle
            if( valid )then
                call self%store_solution(refs(i), irot_m, corr)
            else if( l_peaks )then
                call self%store_solution(refs(i), irots0(i), corrs0(i))
            endif
        enddo
        deallocate(refs, irots0, corrs0, best0)
    end subroutine map_srch

    subroutine inpl_srch_peaks( self, npeaks_inpl )
        class(strategy2D_srch), intent(inout) :: self
        integer,                intent(in)    :: npeaks_inpl
        real    :: sorted_cls_corrs(self%nrefs), cxy(3)
        integer :: sorted_cls_inds(self%nrefs), saved_inpl_inds(self%nrefs), iref, isample, inpl_ind
        if( .not. s2D%do_inplsrch(self%iptcl_batch) ) return
        if( self%l_map )then
            call self%map_srch(npeaks_inpl, .true.)
            self%l_peaks_mapped = .true.
            return
        endif
        sorted_cls_corrs         = s2D%class_space_corrs(   :, self%ithr)
        saved_inpl_inds          = s2D%class_space_inplinds(:, self%ithr)
        sorted_cls_inds          = (/(iref,iref=1,self%nrefs)/)
        call hpsort(sorted_cls_corrs, sorted_cls_inds)
        ! reset class-space arrays so only shift-refined entries will be valid
        s2D%class_space_corrs(   :,self%ithr) = -1.
        s2D%class_space_inplinds(:,self%ithr) = 0
        do isample = self%nrefs-npeaks_inpl+1,self%nrefs
            iref     = sorted_cls_inds(isample)
            inpl_ind = saved_inpl_inds(iref)
            if( s2D%cls_pops(iref) == 0 ) cycle
            if( inpl_ind == 0 ) cycle
            call self%grad_shsrch_obj2%set_indices(iref, self%iptcl)
            if( self%l_sh_first )then
                cxy = self%grad_shsrch_obj2%minimize(irot=inpl_ind, xy_in=self%xy_first)
                if( inpl_ind == 0 )then
                    inpl_ind = saved_inpl_inds(iref)
                    cxy(1)   = real(self%b_ptr%pftc%gen_corr_for_rot_8(iref, self%iptcl, real(self%xy_first,dp), inpl_ind))
                    cxy(2:3) = self%xy_first_rot
                endif
            else
                cxy = self%grad_shsrch_obj2%minimize(irot=inpl_ind)
                if( inpl_ind == 0 )then
                    inpl_ind = saved_inpl_inds(iref)
                    cxy      = [real(self%b_ptr%pftc%gen_corr_for_rot_8(iref, self%iptcl, inpl_ind)), 0.,0.]
                endif
            endif
            call self%store_solution(iref, inpl_ind, cxy(1))
        enddo
    end subroutine inpl_srch_peaks

    subroutine store_solution( self, ref, inpl_ind, corr )
        class(strategy2D_srch), intent(inout) :: self
        integer,                intent(in)    :: ref, inpl_ind
        real,                   intent(in)    :: corr
        if( inpl_ind < 1 .or. inpl_ind > self%nrots )then
            return
        endif
        if( s2D%class_space_corrs(ref, self%ithr) <= -huge(1.0)/2.0 )then
            self%nsolns = self%nsolns + 1
        elseif( corr <= s2D%class_space_corrs(ref, self%ithr) )then
            return
        endif
        s2D%class_space_inplinds(ref,self%ithr) = inpl_ind
        s2D%class_space_corrs(   ref,self%ithr) = corr
    end subroutine store_solution

    ! under the map, the stored shift's best over the rotations of class ref from a row the strategy scored
    ! (row at shift: kept only at the stored shift, the origin the map's cell refinement compares with, which
    ! shiftmap_srch passes as minimize_in_cell's origin_corr in place of its scan)
    subroutine note_origin_best( self, ref, shift, row )
        class(strategy2D_srch), intent(inout) :: self
        integer,                intent(in)    :: ref
        real,                   intent(in)    :: shift(2), row(:)
        if( .not. self%l_map ) return
        if( any(shift /= 0.) ) return
        s2D%class_space_best0(ref,self%ithr) = max(s2D%class_space_best0(ref,self%ithr), maxval(row))
    end subroutine note_origin_best

    subroutine assign_ori( self, os )
        class(strategy2D_srch), intent(in)    :: self
        class(oris),            intent(inout) :: os
        real    :: dist, mat(2,2), u(2), x1(2), x2(2)
        real    :: e3, mi_class, frac
        real    :: best_corr_local, shvec_incr(2), sh_m(2), corr_m, sdev
        integer :: iref, best_class_local, best_rot_local, irot_m
        logical :: found_valid, found, valid
        integer :: ithr
        ithr = self%ithr
        found_valid = .false.
        best_corr_local = -huge(1.0)
        if( self%prev_rot   <= 0 ) THROW_HARD('Previous in-plane rotation index is invalid, cannot assign orientation.')
        if( self%prev_class <= 0 ) THROW_HARD('Previous in-plane class index is invalid, cannot assign orientation.')
        best_class_local = self%prev_class
        best_rot_local   = self%prev_rot
        do iref = 1, self%nrefs
            if( s2D%cls_pops(iref) <= 0 ) cycle
            if( s2D%class_space_inplinds(iref,ithr) <= 0 ) cycle
            if( s2D%class_space_corrs(iref,ithr) > best_corr_local )then
                best_corr_local  = s2D%class_space_corrs(iref,ithr)
                best_class_local = iref
                best_rot_local   = s2D%class_space_inplinds(iref,ithr)
                found_valid      = .true.
            endif
        enddo
        if( .not. found_valid )then
            best_class_local = self%prev_class
            best_rot_local   = self%prev_rot
            best_corr_local  = self%prev_corr
        endif
        e3 = 360. - self%b_ptr%pftc%get_rot(best_rot_local)
        ! Measure the in-plane rotation distance in radians between the two grid angles.
        if( self%l_fresh_start )then
            dist = 0.
        else
            u(1) = 0.
            u(2) = 1.
            call rotmat2d(360. - self%b_ptr%pftc%get_rot(best_rot_local), mat)
            x1   = matmul(u,mat)
            call rotmat2d(360. - self%b_ptr%pftc%get_rot(self%prev_rot), mat)
            x2   = matmul(u,mat)
            dist = myacos(dot_product(x1,x2))
        endif
        ! calculate overlap between distributions
        mi_class = 0.
        if( (.not. self%l_fresh_start) .and. self%prev_class_mi == best_class_local ) mi_class = 1.
        ! search space explored
        frac = 100.*(real(self%nrefs_eval)/real(self%nrefs))
        ! under the key the written class carries its own mapped shift (a peaks' class need not be the sampled one)
        shvec_incr = self%best_shvec
        sdev       = -1.
        if( self%l_map )then
            call self%smap%get_result(best_class_local, found, valid, irot_m, corr_m, sh_m, sdev)
            if( best_class_local /= self%best_class )then
                shvec_incr = 0.
                if( found .and. valid ) shvec_incr = sh_m
            endif
        endif
        ! update parameters
        call os%e3set(self%iptcl, e3)
        call os%set_shift(self%iptcl, self%prev_shvec + shvec_incr)
        call os%set(self%iptcl, 'shincarg',   arg(shvec_incr))
        call os%set(self%iptcl, 'inpl',       real(best_rot_local))
        call os%set(self%iptcl, 'class',      real(best_class_local))
        call os%set(self%iptcl, 'corr',       best_corr_local)
        call os%set(self%iptcl, 'dist_inpl',  rad2deg(dist))
        call os%set(self%iptcl, 'mi_class',   mi_class)
        call os%set(self%iptcl, 'frac',       frac)
        ! the dynamic centring's state: this iteration's move and the prior width of the next search
        if( self%l_map ) call record_shift_state(os, self%iptcl, norm2(shvec_incr), sdev, self%p_ptr%shift_sigma,&
            &self%p_ptr%smpd, self%p_ptr%box, self%p_ptr%trs, self%b_ptr%pftc%get_kfromto())
    end subroutine assign_ori

    subroutine kill( self )
        class(strategy2D_srch), intent(inout) :: self
        call self%grad_shsrch_obj%kill
        call self%grad_shsrch_obj2%kill
        call self%grad_shsrch_first_obj%kill
        if( allocated(self%smap) )then
            call self%smap%kill
            deallocate(self%smap)
        endif
        self%l_map_run         = .false.
        self%l_map             = .false.
    end subroutine kill

end module simple_strategy2D_srch
