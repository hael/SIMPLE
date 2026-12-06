!@descr: postprocess_nu FSC fallback, density-windowed Guinier fit and frozen PCG display support
module simple_commanders_postprocess_nu_tester
use simple_cmdline,          only: cmdline
use simple_defs,             only: CWD_GLOB
use simple_exec_filter,      only: exec_filter_commander
use simple_fileio,           only: arr2file, del_file, file_exists
use simple_image,            only: image
use simple_sp_project,       only: sp_project
use simple_string,           only: string
use simple_test_rec_fixture, only: rec_bench_phantom
use simple_test_utils,       only: assert_real, assert_true, enter_fixture, leave_fixture, tests_failed
implicit none
private
public :: run_all_postprocess_nu_tests

integer, parameter :: BOX = 48, CUTOFF = 12, STATE = 2
real,    parameter :: SMPD = 1., TOL = 2.e-5

contains

    subroutine run_all_postprocess_nu_tests()
        class(sp_project), allocatable :: project
        type(string) :: saved, root
        real         :: curve(BOX/2)
        integer      :: nfail0
        print *, '**** running all postprocess_nu tests ****'
        nfail0 = tests_failed
        call enter_fixture('postprocess_nu', saved, root)
        CWD_GLOB = root%to_char()
        allocate(project)
        ! The odd half equals the even half through CUTOFF and changes sign above it.
        curve = -1.
        curve(1:CUTOFF) = 1.
        call make_pair(curve)
        call project%add_vol2os_out(string('pair.mrc'), SMPD, STATE, 'vol', box=BOX)
        call project%update_projinfo(string('pair.simple'))
        call test_fsc_fallback(project, curve)
        call test_density_guinier_fit(project, curve)
        call test_frozen_support(project, curve, 'nu',      'nu_envmask3D_state02.mrc', 1)
        call test_frozen_support(project, curve, 'order',   'order_envmask3D_state02.mrc', 2)
        call test_frozen_support(project, curve, 'density', 'automask3D_state02.mrc', 3)
        call project%kill
        call leave_fixture(saved, root, nfail0)
        CWD_GLOB = saved%to_char()
    end subroutine run_all_postprocess_nu_tests

    subroutine make_pair( curve )
        real, intent(in)  :: curve(:)
        type(image)       :: half, avg
        real, allocatable :: signal(:,:,:)
        call rec_bench_phantom('atoms', BOX, signal)
        call half%new([BOX,BOX,BOX], SMPD)
        call half%set_rmat(signal, .false.)
        call half%write(string('pair_even_unfil.mrc'))
        call avg%copy(half)
        call half%apply_filter(curve)
        call half%write(string('pair_odd_unfil.mrc'))
        call avg%add(half)
        call avg%mul(0.5)
        call avg%write(string('pair.mrc'))
        call half%kill
        call avg%kill
    end subroutine make_pair

    subroutine test_fsc_fallback( project, curve )
        class(sp_project), intent(inout) :: project
        real,              intent(in)    :: curve(:)
        real, allocatable :: ref(:,:,:), actual(:,:,:)
        real              :: peak
        print *, 'test_fsc_fallback'
        ! An unrelated state's registered curve cannot supply this state's missing FSC.
        call arr2file(curve / 3., string('other.bin'))
        call project%add_fsc2os_out(string('other.bin'), 1, BOX)
        call run_map(project, 'no_record', ref, bfac=0.)
        peak = maxval(abs(ref))
        call assert_true(peak > 1.e-4, 'the fallback retains the shared low-frequency signal')
        call assert_true(file_exists(string('pair_locres_nu.mrc')), 'the base pair also produces the local-cutoff map')
        call arr2file(curve, string('state.bin'))
        call project%add_fsc2os_out(string('state.bin'), STATE, BOX)
        call run_map(project, 'closed_form', actual, bfac=0.)
        call assert_real(0., maxval(abs(actual-ref)), TOL*peak, 'absent FSC row reproduces the known half-pair FSC')
        ! Same crossing and labels, but FSC=1/3 gives Cref=sqrt(1/2) in the passband.
        call arr2file(curve / 3., string('state.bin'))
        call run_map(project, 'weighted', actual, bfac=0.)
        call assert_real(0., maxval(abs(actual-ref*sqrt(0.5))), TOL*peak, 'registered FSC weights the map exactly once')
        call project%add_fsc2os_out(string('state.bin'), STATE, BOX/2)
        call run_map(project, 'wrong_box', actual, bfac=0.)
        call assert_real(0., maxval(abs(actual-ref)), TOL*peak, 'FSC registered at another box uses the half pair')
        call project%add_fsc2os_out(string('state.bin'), STATE, BOX)
        call arr2file(curve(:BOX/4), string('state.bin'))
        call run_map(project, 'wrong_shell_count', actual, bfac=0.)
        call assert_real(0., maxval(abs(actual-ref)), TOL*peak, 'FSC with the wrong shell count uses the half pair')
        call del_file('state.bin')
        call run_map(project, 'missing_file', actual, bfac=0.)
        call assert_real(0., maxval(abs(actual-ref)), TOL*peak, 'missing registered FSC file uses the half pair')
    end subroutine test_fsc_fallback

    subroutine test_density_guinier_fit( project, curve )
        use simple_defs,       only: HPLIM_GUINIER
        use simple_image_msk,  only: image_msk
        use simple_parameters, only: parameters
        class(sp_project), intent(inout) :: project
        real,              intent(in)    :: curve(:)
        class(parameters), allocatable :: params
        type(image_msk)   :: envelope
        type(image)       :: mask, avg
        real, allocatable :: density(:,:,:), actual(:,:,:), zero_b(:,:,:)
        real              :: reference_b
        integer, parameter :: CENTER = BOX/2+1
        print *, 'test_density_guinier_fit'
        call arr2file(curve, string('state.bin'))
        call project%add_fsc2os_out(string('state.bin'), STATE, BOX)
        ! The fixture average and known last correlated shell give an independent fit window and range.
        allocate(params)
        call avg%new([BOX,BOX,BOX], SMPD)
        call avg%read(string('pair.mrc'))
        call envelope%automask3D(params, avg, .false., lp_override=params%envmsklp, l_report=.false.)
        call envelope%apply_3Dmask(avg)
        reference_b = avg%guinier_bfac(HPLIM_GUINIER, BOX*SMPD/CUTOFF)
        call avg%kill
        call envelope%kill_bimg
        call run_map(project, 'density_reference', density, bfac=reference_b)
        call run_map(project, 'density_window', actual)
        call assert_real(0., maxval(abs(actual-density)), TOL*maxval(abs(density)), &
            &'automatic sharpening uses the B fitted through the half-pair density envelope')
        call run_map(project, 'zero_b', zero_b, bfac=0.)
        ! The single skirt voxel supplies its own background, leaving a central
        ! impulse. Its amplitude spectrum is flat, so its fitted B is zero.
        call mask%new([BOX,BOX,BOX], SMPD)
        call mask%set_rmat_at(CENTER,CENTER,CENTER, 1.)
        call mask%set_rmat_at(2,2,2, 0.5)
        call mask%write(string('window.mrc'))
        call mask%kill
        call project%add_vol2os_out(string('window.mrc'), SMPD, 1, 'vol_msk', box=BOX)
        call run_map(project, 'other_state_window', actual)
        call assert_real(0., maxval(abs(actual-density)), TOL*maxval(abs(density)), &
            &'another state project mask leaves the density-windowed fit unchanged')
        call project%add_vol2os_out(string('window.mrc'), SMPD, STATE, 'vol_msk', box=BOX)
        call run_map(project, 'own_window', actual)
        call assert_real(0., maxval(abs(actual-density)), TOL*maxval(abs(density)), &
            &'a compatible project mask for this state also leaves the density-windowed fit unchanged')
        call assert_true(maxval(abs(density-zero_b)) > 1.e-3*maxval(abs(zero_b)), &
            &'the density window and the flat-spectrum state window give distinguishable maps')
    end subroutine test_density_guinier_fit

    subroutine test_frozen_support( project, curve, kind, mask_file, axis )
        use simple_halfmap_diagnostics, only: write_support_provenance
        class(sp_project), intent(inout) :: project
        real,              intent(in)    :: curve(:)
        character(len=*),  intent(in)    :: kind, mask_file
        integer,           intent(in)    :: axis
        character(len=20), parameter :: MAPS(3) = [character(len=20) :: 'pair.mrc','pair_even_unfil.mrc','pair_odd_unfil.mrc']
        type(image)       :: mask, vol
        real, allocatable :: weights(:,:,:), control(:,:,:), display(:,:,:), cutoffs(:,:,:), control_cutoffs(:,:,:)
        real              :: peak
        integer           :: i, j, k, pos(3)
        print *, 'test_frozen_support ', kind
        allocate(weights(BOX,BOX,BOX))
        do k = 1,BOX
            do j = 1,BOX
                do i = 1,BOX
                    pos = [i,j,k]
                    select case(pos(axis)-BOX/2)
                    case(:-2)
                        weights(i,j,k) = 1.
                    case(-1:1)
                        weights(i,j,k) = 0.25
                    case(2)
                        weights(i,j,k) = 1.e-12
                    case default
                        weights(i,j,k) = 0.
                    end select
                enddo
            enddo
        enddo
        call mask%new([BOX,BOX,BOX], SMPD)
        call mask%set_rmat(weights, .false.)
        call mask%write(string(mask_file))
        call make_pair(curve)
        call vol%new([BOX,BOX,BOX], SMPD)
        do i = 1,size(MAPS)
            call vol%read(string(trim(MAPS(i))))
            call vol%mul(mask)
            call vol%write(string(trim(MAPS(i))), del_if_exists=.true.)
        enddo
        call vol%kill
        call mask%kill
        ! Both runs start from PCG-windowed halves. The lagged record gives the unclipped filtered control.
        ! An unrelated registered project mask cannot identify frozen support.
        call project%add_vol2os_out(string('window.mrc'), SMPD, 1, 'vol_msk', box=BOX)
        call write_support_provenance(string('pair.mrc'), .true., 'regularized', 'density')
        call run_map(project, kind//'_control', control, bfac=-12., locres=control_cutoffs)
        if( kind == 'density' )then
            call write_support_provenance(string('pair.mrc'), .true., 'regularized', kind, frozen=.true.)
        else
            ! The first native NU/order reconstructions recorded the kind alone.
            call write_support_provenance(string('pair.mrc'), .true., 'regularized', kind)
        endif
        call run_map(project, kind//'_display', display, bfac=-12., locres=cutoffs)
        peak = maxval(abs(control))
        call assert_true(maxval(abs(control), mask=weights == 0.) > TOL*peak .and. &
            &any(control_cutoffs > 0. .and. weights == 0.), kind//' control has filtered density and cutoffs outside support')
        call assert_true(any(control_cutoffs > 0. .and. weights == 1.e-12) .and. &
            &maxval(abs(control), mask=weights == 1.e-12) > TOL*peak .and. &
            &maxval(abs(control), mask=weights == 0.25) > 2.*TOL*peak, kind//' control resolves both fractional rim weights')
        call assert_true(all(cutoffs == merge(control_cutoffs, 0., weights > 0.)), &
            &kind//' local cutoffs survive at every positive weight and are zero outside')
        call assert_true(all(display == 0. .or. weights > 0.), kind//' display vanishes outside frozen support')
        call assert_real(0., maxval(abs(display-control), mask=weights > 0.), TOL*peak, &
            &kind//' filtered density is preserved throughout positive support, including the rim')
    end subroutine test_frozen_support

    subroutine run_map( project, name, values, bfac, locres )
        class(sp_project), intent(inout) :: project
        character(len=*),  intent(in)    :: name
        real, allocatable, intent(out)   :: values(:,:,:)
        real, optional,    intent(in)    :: bfac
        real, allocatable, optional, intent(out) :: locres(:,:,:)
        class(cmdline), allocatable :: cline
        type(image) :: result
        logical     :: silent, executed
        call project%write(string('pair.simple'))
        allocate(cline)
        call cline%set('prg', 'postprocess_nu')
        call cline%set('projfile', 'pair.simple')
        call cline%set('state', STATE)
        call cline%set('mskdiam', 36.)
        call cline%set('nthr', 1)
        call cline%set('mkdir', 'no')
        call cline%set('mirr', 'no')
        call cline%set('outvol', name//'.mrc')
        if( present(bfac) ) call cline%set('bfac', bfac)
        executed = .false.
        call exec_filter_commander('postprocess_nu', cline, silent, executed)
        call cline%kill
        call result%new([BOX,BOX,BOX], SMPD)
        call result%read(string(name//'.mrc'))
        values = result%get_rmat()
        if( present(locres) )then
            call result%read(string('pair_locres_nu.mrc'))
            locres = result%get_rmat()
        endif
        call result%kill
    end subroutine run_map

end module simple_commanders_postprocess_nu_tester
