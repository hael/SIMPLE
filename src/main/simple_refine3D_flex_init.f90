!@descr: flex_pca state initialization of a single-state project, shared by refine3D_states and the state sweep
! The caller runs flex_pca in place (mkdir=no) on its own project and gets the hard labels, the state maps
! and, when it keeps them, the state weight set.
module simple_refine3D_flex_init
use simple_defs,   only: STDLEN
use simple_string, only: string
implicit none
private
#include "simple_local_flags.inc"

public :: refine3D_flex_init_policy, run_refine3D_flex_init, refine3D_flex_init_input_ok

!> the flex_pca settings that differ between the callers
type :: refine3D_flex_init_policy
    character(len=STDLEN) :: rec_backend        = 'gridding' !< rec_backend of the basis M-step
    character(len=STDLEN) :: rec_states_backend = ''         !< backend of the state maps; blank keeps flex's default
    integer               :: min_neff           = 0          !< minimum effective state size; 0 keeps flex's default
    logical               :: l_native_box       = .false.    !< flex works at the native box
    logical               :: l_lp_lpstart       = .false.    !< flex's covariance band is params%lpstart
    logical               :: l_shmem            = .false.    !< flex runs in shared memory
    logical               :: l_pop_floor        = .true.     !< population floor: exactly nstates hard-labelled states
    logical               :: l_keep_weights     = .false.    !< the state weight set stays registered (m_estimator=flex)
end type refine3D_flex_init_policy

contains

    !> A project flex_pca may initialize: state=0/1 labels in ptcl3D
    logical function refine3D_flex_init_input_ok( project ) result( l_ok )
        use simple_sp_project, only: sp_project
        class(sp_project), intent(in) :: project
        integer :: nactive_labels
        l_ok = .true.
        if( .not. project%os_ptcl3D%isthere('state') ) return
        nactive_labels = project%os_ptcl3D%count_state_gt_zero()
        if( nactive_labels > 0 ) l_ok = project%os_ptcl3D%get_n('state') <= 1
    end function refine3D_flex_init_input_ok

    !> flex_pca with nstates states on params%projfile, which it labels and gives one map per state;
    !! state_vols returns the absolute paths of the maps, one per delivered state
    subroutine run_refine3D_flex_init( policy, label, params, cline, nstates, state_vols, flex_mean )
        use simple_commanders_flex_pca, only: commander_flex_pca
        use simple_state_weight_set,    only: discard_state_weight_set
        use simple_defs_flex,           only: FLEX_INIT_MIN_NSTATES, FLEX_INIT_MIN_STATE_FRAC
        use simple_parameters,          only: parameters
        use simple_sp_project,          only: sp_project
        use simple_cmdline,             only: cmdline
        use simple_syslib,              only: file_exists, simple_abspath
        use simple_defs,                only: logfhandle
        use simple_error,               only: simple_exception
        type(refine3D_flex_init_policy), intent(in)           :: policy
        character(len=*),                intent(in)           :: label
        class(parameters),               intent(in)           :: params
        class(cmdline),                  intent(in)           :: cline
        integer,                         intent(in)           :: nstates
        type(string), allocatable,       intent(out)          :: state_vols(:)
        class(string),                   optional, intent(in) :: flex_mean
        type(commander_flex_pca) :: xflex
        type(cmdline)            :: cline_flex
        type(sp_project)         :: flex_proj
        integer                  :: state, flex_box, nstates_flex
        real                     :: flex_smpd
        if( nstates < FLEX_INIT_MIN_NSTATES ) THROW_HARD(trim(label)//' flex_pca initialization requires nstates >= 3')
        call flex_proj%read_segment('ptcl3D', params%projfile)
        if( .not. refine3D_flex_init_input_ok(flex_proj) )then
            THROW_HARD(trim(label)//' flex_pca initialization requires an input project with a single state')
        endif
        call flex_proj%kill
        ! execution prg=flex_pca; without flex_mean it picks up the project consensus map
        ! (out segment, state 1) itself and validates it at native sampling
        cline_flex = cline
        call cline_flex%set('prg',        'flex_pca')
        call cline_flex%set('projfile',   params%projfile)
        call cline_flex%set('mkdir',      'no')
        call cline_flex%set('npreimages', nstates)
        call cline_flex%set('rec_backend', trim(policy%rec_backend))
        call cline_flex%delete('nstates')
        ! the refinement's own keys: flex labels every particle and reads no weight set
        call cline_flex%delete('m_estimator')
        call cline_flex%delete('state')
        call cline_flex%delete('outdir')
        call cline_flex%delete('dir_exec')
        if( policy%l_pop_floor )then
            ! exactly nstates delivered states, none under-populated; the floor's placement makes the weights one-hot
            if( .not. cline_flex%defined('min_state_frac') ) call cline_flex%set('min_state_frac', FLEX_INIT_MIN_STATE_FRAC)
        else
            ! soft kernel weights: nstates is a ceiling, states below min_neff are dropped
            if( cline_flex%defined('min_state_frac') )then
                if( cline_flex%get_rarg('min_state_frac') > 0. ) THROW_HARD(trim(label)//' min_state_frac makes hard states; remove it')
            endif
        endif
        if( len_trim(policy%rec_states_backend) > 0 ) &
            &call cline_flex%set('rec_states_backend', trim(policy%rec_states_backend))
        if( policy%min_neff > 0 ) call cline_flex%set('min_neff', policy%min_neff)
        if( policy%l_native_box ) call cline_flex%set('box_crop', params%box)
        if( policy%l_lp_lpstart ) call cline_flex%set('lp', params%lpstart)
        if( policy%l_shmem )then
            call cline_flex%delete('nparts')
            call cline_flex%delete('numlen')
        endif
        if( present(flex_mean) ) call cline_flex%set('vol1', simple_abspath(flex_mean))
        call xflex%execute(cline_flex)
        ! output parsing
        call flex_proj%read_segment('ptcl3D', params%projfile)
        if( .not. flex_proj%os_ptcl3D%isthere('state') )then
            THROW_HARD(trim(label)//' flex_pca did not write particle state labels')
        endif
        nstates_flex = flex_proj%os_ptcl3D%get_n('state')
        call flex_proj%kill
        if( nstates_flex <= 1 ) THROW_HARD(trim(label)//' flex_pca produced fewer than two states')
        allocate(state_vols(nstates_flex))
        call flex_proj%read_segment('out', params%projfile)
        do state = 1,nstates_flex
            if( .not. flex_proj%isthere_in_osout('vol', state) )then
                THROW_HARD(trim(label)//' flex_pca did not write every state volume')
            endif
            call flex_proj%get_vol('vol', state, state_vols(state), flex_smpd, flex_box)
            if( .not. file_exists(state_vols(state)) )then
                THROW_HARD(trim(label)//' flex_pca state volume does not exist')
            endif
            if( flex_box /= params%box .or. flex_smpd <= 0. .or. abs(flex_smpd - params%smpd) > 1.e-6 )then
                THROW_HARD(trim(label)//' flex_pca state volumes must match the project particle sampling')
            endif
            state_vols(state) = simple_abspath(state_vols(state))
        enddo
        ! a labelling caller keeps the hard labels alone: the weights describe labels its search moves
        if( .not. policy%l_keep_weights ) call discard_state_weight_set(flex_proj, params%projfile)
        call flex_proj%kill
        write(logfhandle,'(A,I0)') '>>> '//trim(label)//' FLEX_PCA INITIALIZED NSTATES: ', nstates_flex
        call cline_flex%kill
    end subroutine run_refine3D_flex_init

end module simple_refine3D_flex_init
