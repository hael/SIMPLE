!@descr: postprocess FSC fallback, Guinier fit, composite display masks, the final's recipe, class-average low-pass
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
        type(string) :: saved, root
        real         :: curve(BOX/2)
        integer      :: nfail0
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
        call test_final_bfac_fit()
        call test_final_recipe()
        call test_class_average_lowpass(curve)
        call project%kill
        call leave_fixture(saved, root, nfail0)
        CWD_GLOB = saved%to_char()
    end subroutine run_all_postprocess_tests

    subroutine make_pair( curve )
        real, intent(in) :: curve(:)
        real, allocatable :: signal(:,:,:)
        type(image) :: half, avg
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
        real :: peak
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
        use simple_linalg,           only: fit_straight_line
        use simple_defs,             only: HPLIM_GUINIER
        use simple_image_msk,        only: image_msk
        use simple_vol_pproc_policy, only: nu_display_bfac
        use simple_parameters,       only: parameters
        class(sp_project), intent(inout) :: project
        real,              intent(in)    :: curve(:)
        class(parameters), allocatable :: params
        real,              allocatable :: density(:,:,:), actual(:,:,:), zero_b(:,:,:), classical_fit(:,:,:)
        real,              allocatable :: legacy_plot(:,:)
        integer,           parameter   :: CENTER = BOX/2+1
        type(image_msk) :: envelope
        type(image)     :: mask, avg
        type(string)    :: fit_source
        real            :: coarse_curve(size(curve))
        real            :: reference_b
        real            :: slope, intercept, corr
        integer         :: first, last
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
        character(len=16), parameter   :: tails(*) = [character(len=16) :: '.mrc','_even_unfil.mrc','_odd_unfil.mrc']
        real,              allocatable :: ref(:,:,:), actual(:,:,:), classic(:,:,:), classic_ref(:,:,:)
        type(image)     :: vol
        type(image_msk) :: envelope
        type(string)    :: prefix, product
        real            :: b(2)
        integer         :: i, state_here, owner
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
        real,           allocatable :: expected(:,:,:), actual(:,:,:)
        type(image) :: vol
        logical     :: silent, executed
        integer     :: i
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
        real, allocatable :: actual(:,:,:)
        type(image) :: density, mask, skirt
        real        :: d(4,1,1), o(4,1,1)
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

    !> A6: RELION's B fit of a final. (a) a noise-free map with a planted B of -100 A^2 and a unit FSC; (b) a noisy
    !! pair crossing near 3.5 A against a replica of makeGuinierPlot and fitStraightLine; (c) the fit without the FSC
    !! weight and the fit stopped at the cutoff each differ from it
    subroutine test_final_bfac_fit()
        use simple_vol_pproc_policy, only: final_bfac_fit
        use simple_defs,             only: dp
        real, parameter   :: B_PLANTED = -100., REL_TOL = 1.e-3
        real, allocatable :: signal(:,:,:)
        type(image) :: vol, noise
        real        :: ones(BOX/2), c(BOX/2), bfac, fit_from, fit_to, b_rep, b_unw, b_d
        complex     :: comp
        integer     :: h, k, l, py, pz, sh, kd
        print *, 'test_final_bfac_fit'
        ! (a) the amplitude of every coefficient exp(B/4 s^2) at its shell, the phases of noise
        call vol%new([BOX,BOX,BOX], SMPD)
        call vol%gauran(0., 1.)
        call vol%fft()
        do pz = 1,BOX
            l = modulo(pz-1+BOX/2,BOX)-BOX/2
            do py = 1,BOX
                k = modulo(py-1+BOX/2,BOX)-BOX/2
                do h = 0,BOX/2
                    sh   = nint(sqrt(real(h*h+k*k+l*l)))
                    comp = vol%get_cmat_at(h+1,py,pz)
                    if( abs(comp) > 0. ) comp = comp / abs(comp) * exp(B_PLANTED/4. * (real(sh)/(real(BOX)*SMPD))**2)
                    call vol%set_cmat_at(h+1,py,pz,comp)
                enddo
            enddo
        enddo
        call vol%ifft()
        ones = 1.
        call final_bfac_fit(vol, ones, bfac, fit_from, fit_to)
        write(*,'(A,F12.6,2F8.3)') 'FINAL_BFAC_PLANTED', bfac, fit_from, fit_to
        call assert_real(B_PLANTED, bfac, 1., 'A6a: the fit returns the planted B within 1 A^2')
        call assert_real(10., fit_from, 0.5, 'A6a: the fit starts at the first shell from 10 A')
        call assert_real(2.*SMPD, fit_to, 1.e-5, 'A6a: a unit FSC weights every shell: the fit ends at Nyquist')
        ! (b) a noisy pair, its FSC crossing near 3.5 A, against the replica
        call rec_bench_phantom('atoms', BOX, signal)
        call vol%new([BOX,BOX,BOX], SMPD)
        call vol%set_rmat(signal, .false.)
        call noise%new([BOX,BOX,BOX], SMPD)
        call noise%gauran(0., 0.3*maxval(abs(signal)))
        call vol%add(noise)
        do k = 1,BOX/2
            c(k) = 0.95 / (1. + exp((real(k) - 12.) / 1.2))
        enddo
        call final_bfac_fit(vol, c, bfac, fit_from, fit_to)
        b_rep = replica_bfac(vol, c, .true., BOX/2)
        write(*,'(A,2F12.4)') 'FINAL_BFAC_REPLICA', bfac, b_rep
        call assert_true(abs(bfac - b_rep) <= REL_TOL * abs(b_rep), 'A6b: the fit equals the replica within 1e-3')
        ! (c) the negative controls
        kd = 0
        do k = 1,BOX/2
            if( c(k) < 0.143 ) exit
            kd = k
        enddo
        b_unw = replica_bfac(vol, c, .false., BOX/2)
        b_d   = replica_bfac(vol, c, .true., kd)
        write(*,'(A,2F12.4)') 'FINAL_BFAC_CONTROLS', b_unw, b_d
        call assert_true(abs(b_unw - bfac) > REL_TOL * abs(bfac), 'A6c: the fit without the FSC weight differs')
        call assert_true(abs(b_d - bfac) > REL_TOL * abs(bfac), 'A6c: the fit stopped at the cutoff differs')
        call vol%kill
        call noise%kill
    contains
        !> applyFscWeighting, makeGuinierPlot and fitStraightLine: ln of the shell mean |F| (after sqrt(2c/(1+c)) up to
        !! the shell before the first c < 1e-4, 0 beyond, if weighted) against 1/res^2, unweighted least squares from
        !! the first shell at or finer than 10 A to shell khi or the last weighted one; B = 4 x slope
        real function replica_bfac( map, curve, weighted, khi ) result( b )
            type(image), intent(in) :: map
            real,        intent(in) :: curve(:)
            logical,     intent(in) :: weighted
            integer,     intent(in) :: khi
            type(image) :: ft
            real(dp)    :: amp(BOX/2), cnt(BOX/2), x, y, sx, sy, sxx, sxy, n
            real        :: wt, wts(BOX/2)
            integer     :: hh, kk, ll, qy, qz, s, ires_max, slast
            ires_max = 0
            do s = 1,BOX/2
                if( curve(s) < 1.e-4 ) exit
                ires_max = s
            enddo
            wts = 0.
            do s = 1,ires_max
                wts(s) = sqrt(2.*curve(s)/(1.+curve(s)))
            enddo
            slast = khi
            if( weighted ) slast = min(khi, ires_max)
            call ft%copy(map)
            call ft%fft()
            amp = 0._dp
            cnt = 0._dp
            do qz = 1,BOX
                ll = modulo(qz-1+BOX/2,BOX)-BOX/2
                do qy = 1,BOX
                    kk = modulo(qy-1+BOX/2,BOX)-BOX/2
                    do hh = 0,BOX/2
                        s = nint(sqrt(real(hh*hh+kk*kk+ll*ll)))
                        if( s < 1 .or. s > BOX/2 ) cycle
                        wt = 1.
                        if( weighted ) wt = wts(s)
                        amp(s) = amp(s) + real(wt * abs(ft%get_cmat_at(hh+1,qy,qz)), dp)
                        cnt(s) = cnt(s) + 1._dp
                    enddo
                enddo
            enddo
            call ft%kill
            sx = 0._dp; sy = 0._dp; sxx = 0._dp; sxy = 0._dp; n = 0._dp
            do s = 1,slast
                if( real(BOX)*SMPD/real(s) > 10. ) cycle
                x = (real(s,dp)/(real(BOX,dp)*real(SMPD,dp)))**2
                y = log(amp(s)/cnt(s))
                sx = sx + x; sy = sy + y; sxx = sxx + x*x; sxy = sxy + x*y; n = n + 1._dp
            enddo
            b = real(4._dp * (n*sxy - sx*sy) / (n*sxx - sx*sx))
        end function replica_bfac
    end subroutine test_final_bfac_fit

    !> The final's display recipe (decision 17): the masked displays are the unmasked ones times the mask voxel for
    !! voxel; on the twice-crossing curve the NU bank stops at shell 20, where its finest member is the classical
    !! display itself; B = 0, a cutoff of 5 A or coarser and no mask write the classical displays only (without a
    !! mask the unmasked one alone)
    subroutine test_final_recipe()
        use simple_vol_pproc_policy, only: write_final_displays
        integer, parameter   :: BOX2 = 64
        real,    allocatable :: signal(:,:,:), unmasked(:,:,:), masked(:,:,:), weights(:,:,:), locres(:,:,:), classical(:,:,:)
        logical, allocatable :: at_cutoff(:,:,:)
        type(image)  :: even, odd, mask, noise
        type(string) :: source
        real         :: c2(BOX2/2), c3(BOX2/2), bfac, fit_from, fit_to
        print *, 'test_final_recipe'
        call rec_bench_phantom('atoms', BOX2, signal)
        call even%new([BOX2,BOX2,BOX2], SMPD)
        call odd%new([BOX2,BOX2,BOX2], SMPD)
        call noise%new([BOX2,BOX2,BOX2], SMPD)
        call even%set_rmat(signal, .false.)
        call odd%set_rmat(signal, .false.)
        call noise%gauran(0., 0.2*maxval(abs(signal)))
        call even%add(noise)
        call noise%gauran(0., 0.2*maxval(abs(signal)))
        call odd%add(noise)
        call mask%new([BOX2,BOX2,BOX2], SMPD)
        mask = 1.
        call mask%mask3D_soft(20., backgr=0.)
        weights = mask%get_rmat()
        ! the twice-crossing curve of the corrected FSC: above 0.143 to shell 20, below on 21-24, above on 25-27
        c2 = 0.05
        c2(1:20)  = 0.9
        c2(25:27) = 0.5
        call write_final_displays(string('recipe'), even, odd, mask, .true., c2, 50., .true., -50., .false., &
            &bfac, source, fit_from, fit_to)
        call read_vol('recipe_pproc_unmasked.mrc', unmasked)
        call read_vol('recipe_pproc.mrc', masked)
        call assert_true(all(masked == unmasked * weights), 'recipe: _pproc is _pproc_unmasked times the mask, voxel for voxel')
        classical = unmasked
        call read_vol('recipe_pproc_nu_unmasked.mrc', unmasked)
        call read_vol('recipe_pproc_nu.mrc', masked)
        call assert_true(all(masked == unmasked * weights), 'recipe: _pproc_nu is _pproc_nu_unmasked times the mask')
        call read_vol('recipe_nu_locres.mrc', locres)
        call assert_true(any(locres > 0.), 'recipe: the NU cutoff map is written')
        call assert_true(all(locres == 0. .or. locres >= real(BOX2)*SMPD/20. - 1.e-4), &
            &'recipe: on the twice-crossing curve the NU bank stops at shell 20 (no cutoff finer)')
        ! the bank's member at the cutoff is the classical display: no rung lies at shell 20 (the ladder ends at 16)
        at_cutoff = abs(locres - real(BOX2)*SMPD/20.) < 1.e-4
        call assert_true(any(at_cutoff), 'recipe: the classical member holds voxels of the NU display')
        call assert_true(all(unmasked == classical .or. .not. at_cutoff), &
            &'recipe: where the classical member wins, the NU display is the classical display voxel for voxel')
        call assert_true(any(unmasked /= classical .and. locres > 0. .and. .not. at_cutoff), &
            &'recipe: where a rung wins, the NU display is filtered')
        ! B = 0: the classical displays only
        call write_final_displays(string('zero_b'), even, odd, mask, .true., c2, 50., .true., 0., .false., &
            &bfac, source, fit_from, fit_to)
        call assert_true(file_exists(string('zero_b_pproc_unmasked.mrc')) .and. file_exists(string('zero_b_pproc.mrc')) .and. &
            &.not. file_exists(string('zero_b_pproc_nu.mrc')) .and. .not. file_exists(string('zero_b_pproc_nu_unmasked.mrc')) &
            &.and. .not. file_exists(string('zero_b_nu_locres.mrc')), 'recipe: B = 0 writes the two classical displays only')
        ! a cutoff of 5 A or coarser: no automatic B, the classical displays only
        c3 = 0.05
        c3(1:10) = 0.9
        call write_final_displays(string('coarse'), even, odd, mask, .true., c3, 50., .false., 0., .false., &
            &bfac, source, fit_from, fit_to)
        call assert_real(0., bfac, 0., 'recipe: no automatic B at a cutoff of 6.4 A')
        call assert_true(file_exists(string('coarse_pproc_unmasked.mrc')) .and. file_exists(string('coarse_pproc.mrc')) .and. &
            &.not. file_exists(string('coarse_pproc_nu.mrc')), 'recipe: a cutoff of 5 A or coarser writes the classical displays only')
        ! without a mask: the unmasked classical display alone
        call write_final_displays(string('nomask'), even, odd, mask, .false., c2, 50., .true., -50., .false., &
            &bfac, source, fit_from, fit_to)
        call assert_true(file_exists(string('nomask_pproc_unmasked.mrc')) .and. .not. file_exists(string('nomask_pproc.mrc')) &
            &.and. .not. file_exists(string('nomask_pproc_nu.mrc')), 'recipe: without a mask the unmasked display alone')
        call even%kill
        call odd%kill
        call mask%kill
        call noise%kill
    contains
        subroutine read_vol( name, values )
            character(len=*),  intent(in)  :: name
            real, allocatable, intent(out) :: values(:,:,:)
            type(image) :: v
            call v%new([BOX2,BOX2,BOX2], SMPD)
            call v%read(string(name))
            values = v%get_rmat()
            call v%kill
        end subroutine read_vol
    end subroutine test_final_recipe

    subroutine read_product(name, values)
        character(len=*),  intent(in)  :: name
        real, allocatable, intent(out) :: values(:,:,:)
        type(image) :: product
        call product%new([BOX,BOX,BOX],SMPD)
        call product%read(string(name))
        values = product%get_rmat()
        call product%kill
    end subroutine read_product

    !> Ruling C1: a class-average volume (its vol_cavg entry, or a vol1 naming that file) is only low-passed: at its
    !! FSC=0.143 resolution, or at lp=; no _pproc product is written.
    subroutine test_class_average_lowpass( curve )
        use simple_math_ft,       only: get_resarr
        use simple_estimate_ssnr, only: get_resolution
        real, intent(in) :: curve(:)
        class(sp_project), allocatable :: cavg_project
        real,              allocatable :: res(:)
        real :: fsc05, fsc0143
        print *, 'test_class_average_lowpass'
        allocate(cavg_project)
        call arr2file(curve, string('cavg_fsc.bin'))
        call cavg_project%add_vol2os_out(string('pair.mrc'), SMPD, 1, 'vol_cavg', box=BOX)
        call cavg_project%add_fsc2os_out(string('cavg_fsc.bin'), 1, BOX)
        call cavg_project%update_projinfo(string('cavg.simple'))
        call cavg_project%write(string('cavg.simple'))
        res = get_resarr(BOX, SMPD)
        call get_resolution(curve, res, fsc05, fsc0143)
        call assert_true(fsc0143 > 2.*SMPD, 'the class-average curve crosses inside the band')
        call check_lowpass('vol_cavg entry', 'imgkind', 'vol_cavg', fsc0143)
        call check_lowpass('vol1 naming the class-average file', 'vol1', 'pair.mrc', fsc0143)
        call check_lowpass('lp= given', 'imgkind', 'vol_cavg', 8., lp=8.)
        call cavg_project%kill
        call del_file('cavg.simple')
        call del_file('cavg_fsc.bin')
    contains
        subroutine check_lowpass( name, key, val, lp_expected, lp )
            character(len=*), intent(in) :: name, key, val
            real,             intent(in) :: lp_expected
            real, optional,   intent(in) :: lp
            character(len=24), parameter   :: PPROC_NAMES(4) = [character(len=24) :: 'pair_pproc.mrc', &
                &'pair_pproc_nu.mrc', 'pair_pproc_unmasked.mrc', 'pair_pproc_nu_locres.mrc']
            class(cmdline),    allocatable :: cline
            real,              allocatable :: expected(:,:,:), actual(:,:,:)
            type(image) :: ref
            integer     :: i
            logical     :: silent, executed
            do i = 1,size(PPROC_NAMES)
                call del_file(trim(PPROC_NAMES(i)))
            enddo
            call del_file('pair_lp.mrc')
            allocate(cline)
            call cline%set('prg',      'postprocess')
            call cline%set('projfile', 'cavg.simple')
            call cline%set('state',    1)
            call cline%set('nthr',     1)
            call cline%set('mkdir',    'no')
            call cline%set(key,        val)
            if( present(lp) ) call cline%set('lp', lp)
            executed = .false.
            call exec_refine3D_commander('postprocess', cline, silent, executed)
            call cline%kill
            call assert_true(executed, 'postprocess dispatched for the '//name)
            call assert_true(file_exists(string('pair_lp.mrc')), 'class-average low-pass written for the '//name)
            do i = 1,size(PPROC_NAMES)
                call assert_true(.not. file_exists(string(trim(PPROC_NAMES(i)))), &
                    &'no '//trim(PPROC_NAMES(i))//' for the '//name)
            enddo
            call ref%new([BOX,BOX,BOX], SMPD)
            call ref%read(string('pair.mrc'))
            call ref%fft()
            call ref%bp(0., lp_expected)
            call ref%ifft()
            expected = ref%get_rmat()
            call ref%kill
            call read_product('pair_lp.mrc', actual)
            call assert_real(0., maxval(abs(actual-expected)), TOL*maxval(abs(expected)), &
                &'the '//name//' is the plain low-pass at its limit')
        end subroutine check_lowpass
    end subroutine test_class_average_lowpass

    subroutine run_map( project, name, values, bfac, state_here, prefix, mirror, expect_nu, edge )
        class(sp_project),          intent(inout) :: project
        character(len=*),           intent(in)    :: name
        real, allocatable,          intent(out)   :: values(:,:,:)
        real, optional,             intent(in)    :: bfac
        integer, optional,          intent(in)    :: state_here, edge
        character(len=*), optional, intent(in)    :: prefix
        logical, optional,          intent(in)    :: mirror, expect_nu
        class(cmdline), allocatable :: cline
        type(string) :: stem
        logical      :: silent, executed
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
