!@descr: 3D strategy for exhaustive in-plane matching of a single re-projection
module simple_strategy3D_greedy_inpl
use simple_core_module_api
use simple_strategy3D_utils, only: extract_peak_ori, assign_ori
use simple_ori_utils,        only: euler_about_cell
use simple_parameters,       only: parameters
use simple_pftc_shsrch_grad, only: pftc_shsrch_grad
use simple_oris,             only: oris
use simple_strategy3D_pftc,  only: strategy3D_pftc
use simple_strategy3D_srch,  only: strategy3D_spec
implicit none

public :: strategy3D_greedy_inpl
private
#include "simple_local_flags.inc"

type, extends(strategy3D_pftc) :: strategy3D_greedy_inpl
    type(pftc_shsrch_grad), private, allocatable :: shift_optimizer
  contains
    procedure :: new         => new_greedy_inpl
    procedure :: srch        => srch_greedy_inpl
    procedure :: kill        => kill_greedy_inpl
    procedure :: oris_assign => oris_assign_greedy_inpl
end type strategy3D_greedy_inpl

contains

    subroutine new_greedy_inpl( self, params, spec, build )
        use simple_builder, only: builder
        class(strategy3D_greedy_inpl), intent(inout) :: self
        class(parameters),             intent(in)    :: params
        class(strategy3D_spec),        intent(inout) :: spec
        class(builder),                intent(in)    :: build
        real :: lims(3,2)
        call self%s%new(params, spec, build)
        self%spec = spec
        if( self%s%refine == 'shift' )then
            if( .not. allocated(self%shift_optimizer) ) allocate(self%shift_optimizer)
            lims(1:2,1) = -params%trs
            lims(1:2,2) =  params%trs
            lims(3,:)   = 1. ! the per-particle search sets the stored angle here
            call self%shift_optimizer%new_joint(self%s%b_ptr, lims, params%maxits_sh)
        endif
    end subroutine new_greedy_inpl

    subroutine srch_greedy_inpl( self, os, ithr )
        class(strategy3D_greedy_inpl), intent(inout) :: self
        class(oris),                   intent(inout) :: os
        integer,                       intent(in)    :: ithr
        real     :: euler(3), local_euler(3), coord, lims(3,2), cxy(3)
        real(dp) :: refined_coord
        integer  :: irot
        logical  :: valid
        if( os%get_state(self%s%iptcl) > 0 )then
            ! set thread index
            self%s%ithr = ithr
            ! prep
            call self%s%prep4srch
            if( self%s%refine == 'shift' )then
                ! Constrained diagnostic: retain the stored pose and state. References use the
                ! nearest bank direction, so exact-direction simulations isolate translations.
                euler = os%get_euler(self%s%iptcl)
                local_euler = euler_about_cell(euler, self%s%b_ptr%eulspace%get_euler(self%s%prev_proj))
                coord = modulo(360. - local_euler(3), 360.) / self%s%b_ptr%pftc%get_dang() + 1.
                lims(1:2,1) = -self%s%p_ptr%trs
                lims(1:2,2) =  self%s%p_ptr%trs
                lims(3,:)   = coord
                call self%shift_optimizer%set_limits(lims)
                call self%shift_optimizer%set_indices(self%s%prev_ref, self%s%iptcl)
                cxy = self%shift_optimizer%minimize_joint(irot, [0.,0.], sh_rot=.true., &
                    &rotind_frac=refined_coord, evaluation_valid=valid, irot_in=self%s%prev_roind, rotind_seed=coord)
                if( .not. valid ) cxy(2:3) = 0.
                self%s%nrefs_eval = 1
                call assign_ori(self%s, self%s%prev_ref, self%s%prev_roind, cxy(1), cxy(2:3))
                call os%set(self%s%iptcl, 'dist', 0.)
                call os%set(self%s%iptcl, 'dist_inpl', 0.)
                return
            endif
            ! the single reference is the whole search space
            self%s%nrefs_eval = self%s%nrefs
            ! shift search of previous best reference
            call self%s%store_solution(self%s%prev_ref, self%s%prev_roind, self%s%prev_corr)
            call self%s%inpl_srch
            ! prepare orientation
            call self%oris_assign
        else
            call os%reject(self%s%iptcl)
        endif
    end subroutine srch_greedy_inpl

    subroutine oris_assign_greedy_inpl( self )
        class(strategy3D_greedy_inpl), intent(inout) :: self
        call extract_peak_ori(self%s)
    end subroutine oris_assign_greedy_inpl

    subroutine kill_greedy_inpl( self )
        class(strategy3D_greedy_inpl), intent(inout) :: self
        call self%s%kill
        if( allocated(self%shift_optimizer) )then
            call self%shift_optimizer%kill
            deallocate(self%shift_optimizer)
        endif
    end subroutine kill_greedy_inpl

end module simple_strategy3D_greedy_inpl
