!@descr: array allocation for concrete strategy3D extensions to improve caching and reduce alloc overheads
module simple_strategy3D_alloc
use simple_pftc_srch_api
use simple_builder, only: builder
implicit none
#include "simple_local_flags.inc"

public :: s3D, clean_strategy3D, prep_strategy3D, prep_strategy3D_thread, closest_direction
public :: ref_state_from_index, ref_proj_from_index
private

type strategy3D_alloc
    ! global parameters
    real,           allocatable :: smpl_inpl_athres(:)             ! angular threshold of in-plane rotation sampling
    real                        :: shift_prior_sigma2      = 0.    ! shift prior variance per axis for the view solve
    real(dp)                    :: cont_shift_prior_sigma2 = 0._dp ! Cartesian variance in native pixels
    logical,        allocatable :: state_exists(:)                 ! indicates state existence
    real,           allocatable :: dir_normals(:,:)                ! the projection directions' normals (3, directions)
    ! per thread allocation
    type(ran_tabu), allocatable :: rts(:)                          ! stochastic search order generators
    type(ran_tabu), allocatable :: rts_inpl(:)                     ! stochastic search order generators for inpls
    type(ran_tabu), allocatable :: rts_sub(:)                      ! stochastic search order generators, subspace
    real,           allocatable :: proj_space_shift(:,:,:)         ! shift vectors
    real,           allocatable :: proj_space_corrs(:,:)           ! reference vs. particle correlations
    real,           allocatable :: proj_space_best0(:,:)           ! the stored shift's best over the rotations (the map's origin)
    integer,        allocatable :: proj_space_inplinds(:,:)        ! in-plane indices
    integer,        allocatable :: srch_order(:,:)                 ! stochastic search index
    integer,        allocatable :: inpl_order(:,:)                 ! stochastic inpl search index
    integer,        allocatable :: srch_order_sub(:,:)             ! stochastic search index, subspace
end type strategy3D_alloc

type(strategy3D_alloc) :: s3D ! singleton
logical                :: srch_order_allocated = .false.

contains

    subroutine prep_strategy3D( params, build )
        use simple_eul_prob_tab_utils, only: calc_athres, shift_prior_sigma2, cart_shift_prior_sigma2
        !$ use omp_lib,                only: omp_get_max_threads
        class(parameters), intent(in)    :: params
        class(builder),    intent(inout) :: build
        integer :: istate, ithr, nrefs, nrefs_sub, nteam
        real    :: areal
        logical :: l_prob_mode
        ! clean all class arrays & types
        call clean_strategy3D()
        ! the per-thread state is sized by the team the pass's regions run
        nteam = nthr_glob
        !$ nteam = omp_get_max_threads()
        ! a Cartesian pass (l_cart_refine) searches no projection grid: no polar search state
        if( params%l_cart_refine )then
            if( trim(params%cont_prior) /= 'none' )then
                if( params%smpd <= 0. ) THROW_HARD('Cartesian shift prior requires positive sampling')
                if( params%cont_prior_shift_sigma > 0. )then
                    s3D%cont_shift_prior_sigma2 = (real(params%cont_prior_shift_sigma,dp)/real(params%smpd,dp))**2
                else
                    s3D%cont_shift_prior_sigma2 = cart_shift_prior_sigma2(build%spproj_field, &
                        &real(params%lp,dp)/real(params%smpd,dp))
                endif
                write(logfhandle,'(a,f10.4)') '>>> CARTESIAN SHIFT PRIOR VARIANCE (native pixels squared): ', &
                    &s3D%cont_shift_prior_sigma2
            endif
            return
        endif
        ! parameters
        nrefs     = params%nspace     * params%nstates
        nrefs_sub = params%nspace_sub * params%nstates
        l_prob_mode = str_has_substr(params%refine,'prob')
        ! Probabilistic matching consumes an assignment map directly and never
        ! produces a per-thread reference-search solution table.
        if( .not. l_prob_mode )then
            allocate(s3D%proj_space_shift(2,nrefs,nteam),&
                &s3D%proj_space_corrs(nrefs,nteam), s3D%proj_space_best0(nrefs,nteam),&
                &s3D%proj_space_inplinds(nrefs,nteam))
        endif
        ! states existence
        if( .not.build%spproj%is_virgin_field(params%oritype) )then
            if( str_has_substr(params%refine,'greedy') )then
                allocate(s3D%state_exists(params%nstates), source=.true.)
            else
                s3D%state_exists = build%spproj_field%states_exist(params%nstates)
            endif
        else
            allocate(s3D%state_exists(params%nstates), source=.true.)
        endif
        if( allocated(s3D%proj_space_shift) ) s3D%proj_space_shift = 0.
        if( allocated(s3D%proj_space_corrs) ) s3D%proj_space_corrs = -HUGE(areal)
        if( allocated(s3D%proj_space_best0) ) s3D%proj_space_best0 = -HUGE(areal)
        ! search orders allocation
        select case( trim(params%refine) )
            case( 'cluster','clustersym','clustersoft','prob','prob_neigh')
                srch_order_allocated = .false.
            case DEFAULT
                allocate(s3D%srch_order(nrefs,nteam), s3D%rts(nteam),&
                    &s3D%rts_inpl(nteam), s3D%inpl_order(build%pftc%get_nrots(),nteam))
                if( params%l_neigh )then
                    allocate(s3D%srch_order_sub(nrefs_sub,nteam), s3D%rts_sub(nteam))
                endif
                do ithr=1,nteam
                    s3D%rts(ithr)      = ran_tabu(nrefs)
                    s3D%rts_inpl(ithr) = ran_tabu(build%pftc%get_nrots())
                    if( params%l_neigh ) s3D%rts_sub(ithr) = ran_tabu(nrefs_sub)
                end do
                srch_order_allocated = .true.
                s3D%srch_order       = 0
                s3D%inpl_order       = 1
                if( allocated(s3D%srch_order_sub) ) s3D%srch_order_sub = 0
        end select
        ! the directions' normals, made once for every particle's nearest direction
        if( allocated(s3D%dir_normals) ) deallocate(s3D%dir_normals)
        allocate(s3D%dir_normals(3,build%eulspace%get_noris()))
        do istate = 1, size(s3D%dir_normals,2)
            s3D%dir_normals(:,istate) = build%eulspace%get_normal(istate)
        enddo
        ! The view solve uses the same shift prior variance as the probability table.
        s3D%shift_prior_sigma2 = 0.
        if( params%l_shift_prior .and. l_prob_mode ) s3D%shift_prior_sigma2 = shift_prior_sigma2(build%spproj_field, params%lp / params%smpd)
        ! calculate peak thresholds for probabilistic searches
        if( allocated(s3D%smpl_inpl_athres) ) deallocate(s3D%smpl_inpl_athres)
        if( .not. l_prob_mode )then
            allocate(s3D%smpl_inpl_athres(params%nstates))
            do istate = 1, params%nstates
                s3D%smpl_inpl_athres(istate) = calc_athres(os=build%spproj_field, field_str='dist_inpl', prob_athres=params%prob_athres, state=istate)
            enddo
        endif
    end subroutine prep_strategy3D

    ! The direction of eulspace nearest to a pose, the first of equals: find_closest_proj with the directions'
    ! normals of the pass's table, or the search itself where no pass made the table of these directions
    integer function closest_direction( eulspace, o ) result( closest )
        class(oris), intent(in) :: eulspace
        class(ori),  intent(in) :: o
        real    :: normal(3), dist, dist_min
        integer :: i
        closest = 0
        if( allocated(s3D%dir_normals) )then
            if( size(s3D%dir_normals,2) == eulspace%get_noris() ) closest = 1
        endif
        if( closest == 0 )then
            closest = eulspace%find_closest_proj(o)
            return
        endif
        normal   = o%get_normal()
        dist_min = myacos(dot_product(s3D%dir_normals(:,1), normal))
        do i = 2, size(s3D%dir_normals,2)
            dist = myacos(dot_product(s3D%dir_normals(:,i), normal))
            if( dist < dist_min )then
                dist_min = dist
                closest  = i
            endif
        enddo
    end function closest_direction

    ! init thread specific search arrays
    subroutine prep_strategy3D_thread( ithr )
        integer, intent(in) :: ithr
        real(sp) :: areal
        if( allocated(s3D%proj_space_corrs) )    s3D%proj_space_corrs(:,ithr)       = -HUGE(areal)
        if( allocated(s3D%proj_space_best0) )    s3D%proj_space_best0(:,ithr)       = -HUGE(areal)
        if( allocated(s3D%proj_space_shift) )    s3D%proj_space_shift(:,:,ithr)     = 0.
        if( allocated(s3D%proj_space_inplinds) ) s3D%proj_space_inplinds(:,ithr)    = 0
        if(srch_order_allocated)then
            s3D%srch_order(    :,ithr) = 0
            if( allocated(s3D%srch_order_sub) ) s3D%srch_order_sub(:,ithr) = 0
        endif
    end subroutine prep_strategy3D_thread

    subroutine clean_strategy3D
        integer :: ithr
        s3D%cont_shift_prior_sigma2 = 0._dp
        if( allocated(s3D%state_exists)        ) deallocate(s3D%state_exists)
        if( allocated(s3D%dir_normals)         ) deallocate(s3D%dir_normals)
        if( allocated(s3D%srch_order)          ) deallocate(s3D%srch_order)
        if( allocated(s3D%inpl_order)          ) deallocate(s3D%inpl_order)
        if( allocated(s3D%srch_order_sub)      ) deallocate(s3D%srch_order_sub)
        if( allocated(s3D%proj_space_shift)    ) deallocate(s3D%proj_space_shift)
        if( allocated(s3D%proj_space_corrs)    ) deallocate(s3D%proj_space_corrs)
        if( allocated(s3D%proj_space_best0)    ) deallocate(s3D%proj_space_best0)
        if( allocated(s3D%proj_space_inplinds) ) deallocate(s3D%proj_space_inplinds)
        if( allocated(s3D%smpl_inpl_athres)    ) deallocate(s3D%smpl_inpl_athres)
        if( allocated(s3D%rts) )then
            do ithr=1,size(s3D%rts)
                call s3D%rts(ithr)%kill
                call s3D%rts_inpl(ithr)%kill
            enddo
            deallocate(s3D%rts, s3D%rts_inpl)
        endif
        if( allocated(s3D%rts_sub) )then
            do ithr=1,size(s3D%rts_sub)
                call s3D%rts_sub(ithr)%kill
            enddo
            deallocate(s3D%rts_sub)
        endif
        srch_order_allocated = .false.
    end subroutine clean_strategy3D

    pure integer function ref_state_from_index( iref, nspace ) result( state )
        integer, intent(in) :: iref, nspace
        state = (iref - 1) / nspace + 1
    end function ref_state_from_index

    pure integer function ref_proj_from_index( iref, nspace ) result( proj )
        integer, intent(in) :: iref, nspace
        proj = modulo(iref - 1, nspace) + 1
    end function ref_proj_from_index

end module simple_strategy3D_alloc
