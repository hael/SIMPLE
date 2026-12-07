!@descr: postprocess FSC fallback, density-windowed Guinier fit and frozen PCG display support
module simple_commanders_postprocess_tester
use simple_cmdline,          only: cmdline
use simple_defs,             only: CWD_GLOB
use simple_exec_refine3D,    only: exec_refine3D_commander
use simple_fileio,           only: arr2file, del_file, file_exists
use simple_image,            only: image
use simple_sp_project,       only: sp_project
use simple_string,           only: string
use simple_test_rec_fixture, only: rec_bench_phantom
use simple_test_utils,       only: assert_real, assert_true, enter_fixture, leave_fixture, tests_failed
implicit none
private
public :: run_all_postprocess_tests

integer, parameter :: BOX = 48, CUTOFF = 12, STATE = 2
real,    parameter :: SMPD = 1., TOL = 2.e-5

contains

    subroutine run_all_postprocess_tests()
        class(sp_project), allocatable :: project
        type(string)                   :: saved, root
        real                           :: curve(BOX/2)
        integer                        :: nfail0
        print *, '**** running all postprocess tests ****'
        nfail0 = tests_failed
        call enter_fixture('postprocess', saved, root)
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
        call test_two_state_fit(project, curve)
        call test_single_map(project, curve)
        call test_composite_mask()
        call test_frozen_support(project, curve, 'nu',      'nu_envmask3D_state02.mrc', 1)
        call test_frozen_support(project, curve, 'order',   'order_envmask3D_state02.mrc', 2)
        call test_frozen_support(project, curve, 'density', 'automask3D_state02.mrc', 3)
        call project%kill
        call leave_fixture(saved, root, nfail0)
        CWD_GLOB = saved%to_char()
    end subroutine run_all_postprocess_tests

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
        call run_map(project, 'no_record', ref, bfac=-12.)
        peak = maxval(abs(ref))
        call assert_true(peak > 1.e-4, 'the fallback retains the shared low-frequency signal')
        call assert_true(file_exists(string('pair_pproc_nu.mrc')) .and. .not. file_exists(string('pair_pproc_nu_locres.mrc')), &
            &'the base pair produces the NU density and no display cutoff map')
        call arr2file(curve, string('state.bin'))
        call project%add_fsc2os_out(string('state.bin'), STATE, BOX)
        call run_map(project, 'closed_form', actual, bfac=-12.)
        call assert_real(0., maxval(abs(actual-ref)), TOL*peak, 'absent FSC row reproduces the known half-pair FSC')
        ! Same crossing and labels, but FSC=1/3 gives Cref=sqrt(1/2) in the passband.
        call arr2file(curve / 3., string('state.bin'))
        call run_map(project, 'weighted', actual, bfac=-12.)
        call assert_real(0., maxval(abs(actual-ref*sqrt(0.5))), TOL*peak, 'registered FSC weights the map exactly once')
        call project%add_fsc2os_out(string('state.bin'), STATE, BOX/2)
        call run_map(project, 'wrong_box', actual, bfac=-12.)
        call assert_real(0., maxval(abs(actual-ref)), TOL*peak, 'FSC registered at another box uses the half pair')
        call project%add_fsc2os_out(string('state.bin'), STATE, BOX)
        call arr2file(curve(:BOX/4), string('state.bin'))
        call run_map(project, 'wrong_shell_count', actual, bfac=-12.)
        call assert_real(0., maxval(abs(actual-ref)), TOL*peak, 'FSC with the wrong shell count uses the half pair')
        call del_file('state.bin')
        call run_map(project, 'missing_file', actual, bfac=-12.)
        call assert_real(0., maxval(abs(actual-ref)), TOL*peak, 'missing registered FSC file uses the half pair')
    end subroutine test_fsc_fallback

    subroutine test_density_guinier_fit( project, curve )
        use simple_linalg,     only: fit_straight_line
        use simple_defs,       only: HPLIM_GUINIER
        use simple_image_msk,  only: image_msk
        use simple_vol_pproc_policy, only: nu_display_bfac
        use simple_parameters, only: parameters
        class(sp_project), intent(inout) :: project
        real,              intent(in)    :: curve(:)
        class(parameters), allocatable :: params
        type(image_msk)                :: envelope
        type(image)                    :: mask, avg
        type(string)                   :: fit_source
        real, allocatable              :: density(:,:,:), actual(:,:,:), zero_b(:,:,:), classical_fit(:,:,:)
        real                           :: coarse_curve(size(curve))
        real                           :: reference_b
        real, allocatable              :: legacy_plot(:,:)
        real                           :: slope, intercept, corr
        integer                        :: first, last
        integer, parameter             :: CENTER = BOX/2+1
        print *, 'test_density_guinier_fit'
        call arr2file(curve, string('state.bin'))
        call project%add_fsc2os_out(string('state.bin'), STATE, BOX)
        ! The fixture average and known last correlated shell give an independent fit window and range.
        allocate(params)
        call avg%new([BOX,BOX,BOX], SMPD)
        call avg%read(string('pair.mrc'))
        call envelope%automask3D(params, avg, .false., lp_override=params%envmsklp, l_report=.false.)
        call envelope%apply_3Dmask(avg)
        ! Original estimator: four times the fitted slope on the inclusive Guinier interval.
        call avg%fft
        legacy_plot = avg%guinier(.false.)
        first = avg%get_find(HPLIM_GUINIER)
        last  = avg%get_find(BOX*SMPD/CUTOFF)
        call fit_straight_line(last-first+1, legacy_plot(first:last,:), slope, intercept, corr)
        reference_b = 4. * slope
        call assert_true(abs(reference_b) > 1., 'fixed density-windowed phantom has a nonzero Guinier fit')
        call assert_real(reference_b, avg%guinier_bfac(HPLIM_GUINIER, BOX*SMPD/CUTOFF), &
            &8.*epsilon(reference_b)*abs(reference_b), 'valid B agrees with the original Guinier fit')
        call avg%kill
        call envelope%kill_bimg
        call run_map(project, 'density_reference', density, bfac=reference_b)
        call run_map(project, 'density_window', actual, mirror=.true.)
        call assert_real(0., maxval(abs(actual-density)), TOL*maxval(abs(density)), &
            &'automatic sharpening uses the B fitted through the half-pair density envelope')
        call read_product('pair_pproc.mrc',classical_fit)
        call assert_true(file_exists(string('pair_pproc_nu_mirr.mrc')), 'accepted fit produces the requested NU mirror')
        call run_map(project, 'zero_b', zero_b, bfac=0., expect_nu=.false.)
        call read_product('pair_lp.mrc',actual)
        call assert_real(0.,maxval(abs(actual-zero_b)),0., 'explicit zero B produces the no-B classical map')
        coarse_curve = -1.
        coarse_curve(:8) = 1. ! 6 A, inside the band and too coarse for automatic B
        call arr2file(coarse_curve,string('state.bin'))
        call run_map(project, 'explicit B at coarse resolution', actual, bfac=12., mirror=.true.)
        call run_map(project, 'no fit at coarse resolution', actual, expect_nu=.false.)
        call arr2file(curve,string('state.bin'))
        ! A one-pixel cosine edge reaches zero at the first exterior voxel, leaving no soft rim for the fit.
        call run_map(project, 'rejected fit at fine resolution', actual, edge=1, expect_nu=.false.)
        call assert_real(0.,maxval(abs(actual-zero_b)),0.,'a rejected fit reproduces the explicit zero-B display')
        call mask%new([BOX,BOX,BOX], SMPD)
        call mask%set_rmat_at(CENTER,CENTER,CENTER, 1.)
        call mask%set_rmat_at(2,2,2, 0.5)
        call avg%new([BOX,BOX,BOX], SMPD)
        call envelope%new([BOX,BOX,BOX], SMPD)
        call assert_real(0.,nu_display_bfac(avg,envelope,4.,fit_source),0.,'an envelope without a soft rim rejects the fit')
        call envelope%copy(mask)
        call assert_real(0.,nu_display_bfac(avg,envelope,4.,fit_source),0.,'zero in-band amplitudes reject the fit')
        call avg%kill
        call envelope%kill_bimg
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
        call assert_true(maxval(abs(classical_fit-zero_b)) > 1.e-3*maxval(abs(zero_b)), &
            &'fitting B changes the classical map relative to explicit zero B')
    end subroutine test_density_guinier_fit

    subroutine test_two_state_fit(project,curve)
        use simple_defs,       only: HPLIM_GUINIER
        use simple_image_msk,  only: image_msk
        use simple_parameters, only: parameters
        class(sp_project), intent(inout) :: project
        real,              intent(in)    :: curve(:)
        class(parameters), allocatable :: params
        type(image)                    :: vol
        type(image_msk)                :: envelope
        type(string)                   :: prefix, product
        character(len=16), parameter   :: tails(*) = [character(len=16) :: '.mrc','_even_unfil.mrc','_odd_unfil.mrc']
        real, allocatable              :: ref(:,:,:), actual(:,:,:), classic(:,:,:), classic_ref(:,:,:)
        real                           :: b(2)
        integer                        :: i, state_here, owner
        allocate(params)
        call vol%new([BOX,BOX,BOX],SMPD)
        do i=1,size(tails)
            call vol%read(string('pair'//trim(tails(i))))
            call vol%apply_bfac(20.)
            call vol%write(string('second'//trim(tails(i))))
        enddo
        call project%add_vol2os_out(string('second.mrc'),SMPD,1,'vol',box=BOX)
        call arr2file(curve,string('second.bin'))
        call project%add_fsc2os_out(string('second.bin'),1,BOX)
        do state_here=1,2
            prefix = trim(merge('second','pair  ',state_here == 1))
            call vol%read(prefix//'.mrc')
            call envelope%automask3D(params,vol,.false.,lp_override=params%envmsklp,l_report=.false.)
            call envelope%apply_3Dmask(vol)
            b(state_here) = vol%guinier_bfac(HPLIM_GUINIER,BOX*SMPD/CUTOFF)
            call envelope%kill_bimg
            call run_map(project,'per-state reference',ref,bfac=b(state_here),state_here=state_here,prefix=prefix%to_char())
            product = prefix//'_pproc.mrc'
            call read_product(product%to_char(),classic_ref)
            do owner=1,2
                call project%add_vol2os_out(string('window.mrc'),SMPD,owner,'vol_msk',box=BOX)
                call run_map(project,'per-state automatic',actual,state_here=state_here,prefix=prefix%to_char())
                call read_product(product%to_char(),classic)
                call assert_real(0.,maxval(abs(ref-actual)),TOL*maxval(abs(ref)),'NU uses the source state fit')
                call assert_real(0.,maxval(abs(classic_ref-classic)),TOL*maxval(abs(classic_ref)), &
                    &'classical uses the same source state fit')
            enddo
        enddo
        call assert_true(abs(b(1)-b(2)) > 1.,'the two state fit controls are distinct')
        call vol%kill
    end subroutine test_two_state_fit

    subroutine test_single_map(project,curve)
        class(sp_project), intent(inout) :: project
        real,              intent(in)    :: curve(:)
        class(cmdline), allocatable :: cline
        type(image)                 :: vol
        real, allocatable           :: expected(:,:,:), actual(:,:,:)
        logical                     :: silent, executed
        integer                     :: i
        call vol%new([BOX,BOX,BOX],SMPD)
        call vol%read(string('pair.mrc'))
        call vol%write(string('single.mrc'))
        ! A retry without NU prerequisites must retire the previously published pair.
        call vol%write(string('single_pproc_nu.mrc'))
        call vol%kill
        allocate(cline)
        call cline%set('prg','postprocess')
        call cline%set('projfile','pair.simple')
        call cline%set('vol1','single.mrc')
        call cline%set('state',1)
        call cline%set('nthr',1)
        call cline%set('mkdir','no')
        call cline%set('mirr','no')
        call cline%set('lp',6.)
        call project%write(string('pair.simple'))
        do i=1,3
            if( i == 2 )then
                call arr2file(curve,string('single.bin'))
                call cline%set('fsc','single.bin')
                call cline%delete('lp')
            else if( i == 3 )then
                call make_pair(curve)
                call vol%new([BOX,BOX,BOX],SMPD)
                call vol%read(string('pair_even_unfil.mrc'))
                call vol%write(string('single_even_unfil.mrc'))
                call vol%read(string('pair_odd_unfil.mrc'))
                call vol%write(string('single_odd_unfil.mrc'))
                call vol%kill
                call arr2file(0.*curve+1.,string('single.bin'))
            endif
            executed = .false.
            call exec_refine3D_commander('postprocess',cline,silent,executed)
            call assert_true(executed .and. file_exists(string('single_lp.mrc')) .and. &
                &file_exists(string('single_pproc.mrc')),'single map produces both classical products')
            call assert_true(.not. file_exists(string('single_pproc_nu.mrc')),'missing pair or absent FSC crossing retires the NU product')
            call del_file('single_lp.mrc')
            call del_file('single_pproc.mrc')
        enddo
        ! A zero shipped map and nonzero raw halves distinguish the requested source.
        call read_product('pair.mrc',expected)
        call vol%new([BOX,BOX,BOX],SMPD)
        call vol%zero_and_unflag_ft()
        call vol%write(string('single.mrc'),del_if_exists=.true.)
        call vol%kill
        call arr2file(curve,string('single.bin'))
        call cline%set('imgkind','unfil')
        call cline%set('mskdiam',36.)
        call cline%set('bfac',0.)
        executed = .false.
        call exec_refine3D_commander('postprocess',cline,silent,executed)
        call assert_true(executed,'postprocess accepts imgkind=unfil')
        call read_product('single_unfil.mrc',actual)
        call assert_real(0.,maxval(abs(actual-expected)),0.,'unfil writes the prior-free half-pair average')
        call assert_true(file_exists(string('single_unfil_pproc.mrc')) .and. file_exists(string('single_unfil_lp.mrc')) .and. &
            &.not. file_exists(string('single_unfil_pproc_nu.mrc')), &
            &'unfil with zero B writes its classical products only')
        call cline%kill
    end subroutine test_single_map

    subroutine test_composite_mask()
        use simple_vol_pproc_policy, only: mask_display
        type(image)       :: density, mask, skirt
        real              :: d(4,1,1), o(4,1,1)
        real, allocatable :: actual(:,:,:)
        d(:,1,1) = [0.,1.e-12,0.25,1.]
        o(:,1,1) = [0.5,0.75,0.5,1.]
        call density%new([4,1,1],SMPD)
        call mask%new([4,1,1],SMPD)
        call skirt%new([4,1,1],SMPD)
        call skirt%set_rmat(d,.false.)
        call mask%set_rmat(d*o,.false.)
        call density%set_rmat(2.+0.*d,.false.)
        call mask_display(density,mask,.false.)
        actual = density%get_rmat()
        call assert_true(all(actual == 2.*d*o),'independent order envelope applies both weights')
        call density%set_rmat(2.+0.*d,.false.)
        call mask_display(density,mask,.false.,skirt)
        actual = density%get_rmat()
        call assert_true(all(actual == merge(2.*o,0.,d>0.)),'bootstrap ML rim retains only the independent order factor')
        call density%kill
        call mask%kill
        call skirt%kill
    end subroutine test_composite_mask

    subroutine test_frozen_support( project, curve, kind, mask_file, axis )
        use simple_halfmap_diagnostics, only: write_support_provenance
        class(sp_project), intent(inout) :: project
        real,              intent(in)    :: curve(:)
        character(len=*),  intent(in)    :: kind, mask_file
        integer,           intent(in)    :: axis
        character(len=20), parameter :: MAPS(3) = [character(len=20) :: 'pair.mrc','pair_even_unfil.mrc','pair_odd_unfil.mrc']
        type(image)                  :: mask, vol
        real, allocatable            :: weights(:,:,:), control(:,:,:), display(:,:,:)
        real, allocatable            :: class_ref(:,:,:), lp_ref(:,:,:), actual(:,:,:), reflected(:,:,:)
        real                         :: peak
        integer                      :: i, j, k, pos(3)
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
        call run_map(project, kind//'_control', control, bfac=-12.)
        call read_product('pair_pproc.mrc',class_ref)
        call read_product('pair_lp.mrc',lp_ref)
        if( kind == 'density' )then
            call write_support_provenance(string('pair.mrc'), .true., 'regularized', kind, frozen=.true.)
        else
            ! The first native NU/order reconstructions recorded the kind alone.
            call write_support_provenance(string('pair.mrc'), .true., 'regularized', kind)
        endif
        call run_map(project, kind//'_display', display, bfac=-12., mirror=.true.)
        call read_product('pair_pproc.mrc',actual)
        call check_classical_rim(class_ref,actual,'sharpened')
        call read_product('pair_pproc_mirr.mrc',reflected)
        call assert_true(all(reflected == actual(BOX:1:-1,:,:)),kind//' classical mirror follows clipping')
        call read_product('pair_pproc_nu_mirr.mrc',reflected)
        call assert_true(all(reflected == display(BOX:1:-1,:,:)),kind//' NU mirror follows clipping')
        call read_product('pair_lp.mrc',actual)
        call check_classical_rim(lp_ref,actual,'no-B')
        peak = maxval(abs(control))
        call assert_true(maxval(abs(control), mask=weights == 0.) > TOL*peak, kind//' control has filtered density outside support')
        call assert_true(maxval(abs(control), mask=weights == 1.e-12) > TOL*peak .and. &
            &maxval(abs(control), mask=weights == 0.25) > 2.*TOL*peak, kind//' control resolves both fractional rim weights')
        call assert_true(all(display == 0. .or. weights > 0.), kind//' display vanishes outside frozen support')
        call assert_real(0., maxval(abs(display-control), mask=weights > 0.), TOL*peak, &
            &kind//' filtered density is preserved throughout positive support, including the rim')
    contains
        subroutine check_classical_rim(ref, result, role)
            real,             intent(in) :: ref(:,:,:), result(:,:,:)
            character(len=*), intent(in) :: role
            call assert_true(maxval(abs(ref),mask=weights == 0.) > TOL*maxval(abs(ref)), kind//' '//role//' control leaks')
            call assert_true(all(result == merge(ref,0.,weights > 0.)),kind//' '//role//' preserves rim and clips exterior')
        end subroutine check_classical_rim
    end subroutine test_frozen_support

    subroutine read_product(name, values)
        character(len=*), intent(in)               :: name
        real,             allocatable, intent(out) :: values(:,:,:)
        type(image) :: product
        call product%new([BOX,BOX,BOX],SMPD)
        call product%read(string(name))
        values = product%get_rmat()
        call product%kill
    end subroutine read_product

    subroutine run_map( project, name, values, bfac, state_here, prefix, mirror, expect_nu, edge )
        class(sp_project), intent(inout)                      :: project
        character(len=*),  intent(in)                         :: name
        real,              allocatable, intent(out)           :: values(:,:,:)
        real,              optional, intent(in)               :: bfac
        integer,           optional, intent(in)               :: state_here, edge
        character(len=*),  optional, intent(in)               :: prefix
        logical,           optional, intent(in)               :: mirror, expect_nu
        type(string)                :: stem
        class(cmdline), allocatable :: cline
        logical                     :: silent, executed
        call project%write(string('pair.simple'))
        allocate(cline)
        call cline%set('prg', 'postprocess')
        call cline%set('projfile', 'pair.simple')
        call cline%set('state', STATE)
        if( present(state_here) ) call cline%set('state',state_here)
        stem = 'pair'
        if( present(prefix) ) stem = prefix
        call cline%set('mskdiam', 36.)
        call cline%set('nthr', 1)
        call cline%set('mkdir', 'no')
        call cline%set('mirr', 'no')
        if( present(mirror) )then
            if( mirror ) call cline%set('mirr','yes')
        endif
        if( present(bfac) ) call cline%set('bfac', bfac)
        if( present(edge) ) call cline%set('edge', edge)
        executed = .false.
        call exec_refine3D_commander('postprocess', cline, silent, executed)
        call cline%kill
        call assert_true(executed, 'unified command dispatched for '//name)
        if( present(expect_nu) )then
            if( .not. expect_nu )then
                call assert_true(.not. file_exists(stem//'_pproc_nu.mrc') .and. .not. file_exists(stem//'_pproc_nu_mirr.mrc'), &
                    &'NU density and mirror absent for '//name)
                call read_product(stem%to_char()//'_pproc.mrc',values)
                return
            endif
        endif
        call read_product(stem%to_char()//'_pproc_nu.mrc',values)
    end subroutine run_map

end module simple_commanders_postprocess_tester
