!@descr: postprocess FSC fallback, Guinier fit, the unmasked display, the final's recipe, class-average low-pass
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
        call test_display_unmasked(project)
        call test_two_state_fit(project, curve)
        call test_single_map(project, curve)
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
        use simple_defs,             only: HPLIM_GUINIER
        use simple_image_msk,        only: image_msk
        use simple_vol_pproc_policy, only: envelope_guinier_bfac
        use simple_parameters,       only: parameters
        class(sp_project), intent(inout) :: project
        real,              intent(in)    :: curve(:)
        class(parameters), allocatable :: params
        real,              allocatable :: density(:,:,:), actual(:,:,:), zero_b(:,:,:), classical_fit(:,:,:), coarse_zero(:,:,:)
        integer,           parameter   :: CENTER = BOX/2+1
        type(image_msk) :: envelope
        type(image)     :: mask, avg
        type(string)    :: fit_source
        real            :: coarse_curve(size(curve))
        real            :: reference_b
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
        call assert_true(abs(reference_b) > 1., 'fixed density-windowed phantom has a nonzero Guinier fit')
        call avg%kill
        call envelope%kill_bimg
        call run_map(project, 'density_reference', density, bfac=reference_b)
        call run_map(project, 'density_window', actual, mirror=.true.)
        call assert_real(0., maxval(abs(actual-density)), TOL*maxval(abs(density)), &
            &'automatic sharpening uses the B fitted through the half-pair density envelope')
        classical_fit = actual
        call assert_true(file_exists(string('pair_pproc_mirr.mrc')), 'the requested mirror is written')
        call run_map(project, 'zero_b', zero_b, bfac=0.)
        call read_product('pair_lp.mrc',actual)
        call assert_real(0.,maxval(abs(actual-zero_b)),0., 'explicit zero B produces the no-B classical map')
        coarse_curve = -1.
        coarse_curve(:8) = 1. ! 6 A, inside the band and too coarse for automatic B
        call arr2file(coarse_curve,string('state.bin'))
        call run_map(project, 'zero B at coarse resolution', coarse_zero, bfac=0.)
        call run_map(project, 'no fit at coarse resolution', actual)
        call assert_real(0.,maxval(abs(actual-coarse_zero)),0.,'a cutoff of 5 A or coarser takes no automatic B')
        call arr2file(curve,string('state.bin'))
        ! A one-pixel cosine edge reaches zero at the first exterior voxel, leaving no soft rim for the fit.
        call run_map(project, 'rejected fit at fine resolution', actual, edge=1)
        call assert_real(0.,maxval(abs(actual-zero_b)),0.,'a rejected fit reproduces the explicit zero-B display')
        call mask%new([BOX,BOX,BOX], SMPD)
        call mask%set_rmat_at(CENTER,CENTER,CENTER, 1.)
        call mask%set_rmat_at(2,2,2, 0.5)
        call avg%new([BOX,BOX,BOX], SMPD)
        call envelope%new([BOX,BOX,BOX], SMPD)
        call assert_real(0.,envelope_guinier_bfac(avg,envelope,4.,fit_source),0.,'an envelope without a soft rim rejects the fit')
        call envelope%copy(mask)
        call assert_real(0.,envelope_guinier_bfac(avg,envelope,4.,fit_source),0.,'zero in-band amplitudes reject the fit')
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

    !> The ordinary display takes no mask: a mskdiam on the command line changes nothing and the density outside its
    !! sphere stays
    subroutine test_display_unmasked( project )
        use simple_defs, only: COSMSKHALFWIDTH
        class(sp_project), intent(inout) :: project
        real,    allocatable :: plain(:,:,:), narrow(:,:,:)
        logical, allocatable :: outside(:,:,:)
        integer, parameter   :: CENTER      = BOX/2+1
        real,    parameter   :: NARROW_DIAM = 24.
        real    :: r
        integer :: i, j, k
        print *, 'test_display_unmasked'
        call run_map(project, 'no mskdiam', plain, bfac=0.)
        call run_map(project, 'narrow mskdiam', narrow, bfac=0., mskdiam=NARROW_DIAM)
        allocate(outside(BOX,BOX,BOX))
        do k = 1,BOX
            do j = 1,BOX
                do i = 1,BOX
                    r = sqrt(real((i-CENTER)**2 + (j-CENTER)**2 + (k-CENTER)**2))
                    outside(i,j,k) = r >= 0.5*NARROW_DIAM/SMPD + COSMSKHALFWIDTH
                enddo
            enddo
        enddo
        call assert_real(0., maxval(abs(narrow-plain)), 0., 'a mskdiam on the command line does not change the display')
        call assert_true(maxval(abs(pack(narrow,outside))) > 0., 'the display keeps the density outside that sphere')
    end subroutine test_display_unmasked

    subroutine test_two_state_fit(project,curve)
        use simple_defs,       only: HPLIM_GUINIER
        use simple_image_msk,  only: image_msk
        use simple_parameters, only: parameters
        class(sp_project), intent(inout) :: project
        real,              intent(in)    :: curve(:)
        class(parameters), allocatable :: params
        character(len=16), parameter   :: tails(*) = [character(len=16) :: '.mrc','_even_unfil.mrc','_odd_unfil.mrc']
        real,              allocatable :: ref(:,:,:), actual(:,:,:)
        type(image)     :: vol
        type(image_msk) :: envelope
        type(string)    :: prefix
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
            do owner=1,2
                call project%add_vol2os_out(string('window.mrc'),SMPD,owner,'vol_msk',box=BOX)
                call run_map(project,'per-state automatic',actual,state_here=state_here,prefix=prefix%to_char())
                call assert_real(0.,maxval(abs(ref-actual)),TOL*maxval(abs(ref)),'the display uses the source state fit')
            enddo
        enddo
        call assert_true(abs(b(1)-b(2)) > 1.,'the two state fit controls are distinct')
        call vol%kill
    end subroutine test_two_state_fit

    subroutine test_single_map(project,curve)
        class(sp_project), intent(inout) :: project
        real,              intent(in)    :: curve(:)
        class(cmdline), allocatable :: cline
        type(image) :: vol
        logical     :: silent, executed
        integer     :: i
        call vol%new([BOX,BOX,BOX],SMPD)
        call vol%read(string('pair.mrc'))
        call vol%write(string('single.mrc'))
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
            call del_file('single_lp.mrc')
            call del_file('single_pproc.mrc')
        enddo
        call cline%kill
    end subroutine test_single_map

    !> A planted decay and the B applied to its display, plus an independent fit of a noisy FSC-weighted map.
    subroutine test_final_bfac_fit()
        use simple_vol_pproc_policy, only: final_bfac_fit, write_final_displays
        use simple_defs,             only: dp, HPLIM_GUINIER
        use simple_test_utils,       only: set_fixed_seed
        real,    parameter   :: B_PLANTED = -100., REL_TOL = 1.e-3
        integer, parameter   :: LAST_WEIGHTED = CUTOFF+5
        real,    allocatable :: signal(:,:,:)
        type(image)  :: vol, noise
        type(string) :: source
        real         :: ones(BOX/2), c(BOX/2), bfac, fit_from, fit_to, b_rep, b_unw, b_cutoff, amp
        integer      :: h, k, l, py, pz, sh
        print *, 'test_final_bfac_fit'
        ! An integer translation rotates the phases while preserving every planted amplitude.
        call vol%new([BOX,BOX,BOX], SMPD)
        call vol%set_ft(.true.)
        do pz = 1,BOX
            l = modulo(pz-1+BOX/2,BOX)-BOX/2
            do py = 1,BOX
                k = modulo(py-1+BOX/2,BOX)-BOX/2
                do h = 0,BOX/2
                    sh   = nint(sqrt(real(h*h+k*k+l*l)))
                    amp = exp(B_PLANTED/4. * (real(sh)/(real(BOX)*SMPD))**2)
                    call vol%set_cmat_at(h+1,py,pz,cmplx(amp,0.))
                enddo
            enddo
        enddo
        call vol%shift([1.,0.,0.])
        call assert_real(B_PLANTED, vol%guinier_bfac(HPLIM_GUINIER, BOX*SMPD/CUTOFF), 1., &
            &'ordinary Guinier fit recovers the planted B after translation')
        call vol%ifft()
        ones = 1.
        call final_bfac_fit(vol, ones, bfac, fit_from, fit_to)
        write(*,'(A,F12.6,2F8.3)') 'FINAL_BFAC_PLANTED', bfac, fit_from, fit_to
        call assert_real(B_PLANTED, bfac, 1., 'A6a: the fit returns the planted B within 1 A^2')
        call assert_real(10., fit_from, 0.5, 'A6a: the fit starts at the first shell from 10 A')
        call assert_real(2.*SMPD, fit_to, 1.e-5, 'A6a: a unit FSC weights every shell: the fit ends at Nyquist')
        call write_final_displays(string('planted'), vol, vol, BOX*SMPD/2., ones, .false., 0., .false., &
            &bfac, source, fit_from, fit_to)
        call assert_real(-50., bfac, 0.5, 'a planted B of -100 gives an automatic final display B of -50')
        ! Compare the weighted fit on a noisy map with independent shell sums.
        call rec_bench_phantom('atoms', BOX, signal)
        call vol%new([BOX,BOX,BOX], SMPD)
        call vol%set_rmat(signal, .false.)
        call noise%new([BOX,BOX,BOX], SMPD)
        call set_fixed_seed(813)
        call noise%gauran(0., 0.3*maxval(abs(signal)))
        call vol%add(noise)
        do k = 1,BOX/2
            c(k) = 0.95 / (1. + exp((real(k) - 12.) / 1.2))
        enddo
        ! Both thresholds are reached exactly, then crossed. A later rebound cannot reopen the weight.
        c(CUTOFF)   = 0.143
        c(CUTOFF+1) = 0.12
        c(CUTOFF+2) = 0.3
        c(LAST_WEIGHTED)   = 1.e-4
        c(LAST_WEIGHTED+1) = 0.9e-4
        c(LAST_WEIGHTED+2) = 0.3
        call final_bfac_fit(vol, c, bfac, fit_from, fit_to)
        call assert_real(BOX*SMPD/LAST_WEIGHTED, fit_to, 1.e-5, 'final B fit ends at the shell before the first FSC < 1e-4')
        b_rep = replica_bfac(vol, c, .true., LAST_WEIGHTED)
        write(*,'(A,2F12.4)') 'FINAL_BFAC_REPLICA', bfac, b_rep
        call assert_true(abs(bfac - b_rep) <= REL_TOL * abs(b_rep), 'A6b: the fit equals the replica within 1e-3')
        ! (c) the negative controls
        b_unw    = replica_bfac(vol, c, .false., LAST_WEIGHTED)
        b_cutoff = replica_bfac(vol, c, .true., CUTOFF)
        write(*,'(A,2F12.4)') 'FINAL_BFAC_CONTROLS', b_unw, b_cutoff
        call assert_true(abs(b_unw - bfac) > REL_TOL * abs(bfac), 'A6c: the fit without the FSC weight differs')
        call assert_true(abs(b_cutoff - bfac) > REL_TOL * abs(bfac), 'stopping at FSC=0.143 would change the slope')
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

    !> The final's display recipe: the FSC-weighted, sharpened average in the soft sphere of mskdiam, voxel for
    !! voxel, and its mirror on request; a cutoff of 5 A or coarser takes no automatic B
    subroutine test_final_recipe()
        use simple_vol_pproc_policy, only: write_final_displays
        use simple_estimate_ssnr,    only: fsc2cref
        integer, parameter   :: BOX2        = 64
        real,    parameter   :: RECIPE_DIAM = 40.
        real,    allocatable :: signal(:,:,:), expected(:,:,:), display(:,:,:), weights(:,:,:)
        type(image)  :: even, odd, sphere, noise, p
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
        call sphere%new([BOX2,BOX2,BOX2], SMPD)
        sphere = 1.
        call sphere%mask3D_soft(0.5*RECIPE_DIAM/SMPD, backgr=0.)
        weights = sphere%get_rmat()
        ! a corrected curve above 0.143 to shell 20 (3.2 A)
        c2 = 0.05
        c2(1:20) = 0.9
        call write_final_displays(string('recipe'), even, odd, RECIPE_DIAM, c2, .true., -50., .true., &
            &bfac, source, fit_from, fit_to)
        call assert_real(-50., bfac, 0., 'recipe: the command line B is the display B')
        call p%copy(even)
        call p%add(odd)
        call p%mul(0.5)
        call p%fft()
        call p%apply_filter(fsc2cref(c2))
        call p%apply_bfac(-50.)
        call p%ifft()
        expected = p%get_rmat() * weights
        call read_vol('recipe_pproc.mrc', display)
        call assert_real(0., maxval(abs(display - expected)), TOL*maxval(abs(expected)), &
            &'recipe: _pproc is the weighted, sharpened average times the soft sphere of mskdiam')
        call assert_true(any(weights == 0.) .and. all(pack(display, weights == 0.) == 0.), &
            &'recipe: _pproc is zero outside its sphere')
        call assert_true(file_exists(string('recipe_pproc_mirr.mrc')), 'recipe: the requested mirror is written')
        ! a cutoff of 5 A or coarser: no automatic B
        c3 = 0.05
        c3(1:10) = 0.9
        call write_final_displays(string('coarse'), even, odd, RECIPE_DIAM, c3, .false., 0., .false., &
            &bfac, source, fit_from, fit_to)
        call assert_real(0., bfac, 0., 'recipe: no automatic B at a cutoff of 6.4 A')
        call assert_true(file_exists(string('coarse_pproc.mrc')) .and. .not. file_exists(string('coarse_pproc_mirr.mrc')), &
            &'recipe: a cutoff of 5 A or coarser writes its display, no mirror unless requested')
        call even%kill
        call odd%kill
        call sphere%kill
        call noise%kill
        call p%kill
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

    !> A class-average volume (its vol_cavg entry, or a vol1 naming that file) is only low-passed: at its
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
            class(cmdline), allocatable :: cline
            real,           allocatable :: expected(:,:,:), actual(:,:,:)
            type(image) :: ref
            logical     :: silent, executed
            call del_file('pair_pproc.mrc')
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
            call assert_true(.not. file_exists(string('pair_pproc.mrc')), 'no pair_pproc.mrc for the '//name)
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

    subroutine run_map( project, name, values, bfac, state_here, prefix, mirror, edge, mskdiam )
        class(sp_project),             intent(inout) :: project
        character(len=*),              intent(in)    :: name
        real,             allocatable, intent(out)   :: values(:,:,:)
        real,             optional,    intent(in)    :: bfac, mskdiam
        integer,          optional,    intent(in)    :: state_here, edge
        character(len=*), optional,    intent(in)    :: prefix
        logical,          optional,    intent(in)    :: mirror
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
        if( present(mskdiam) ) call cline%set('mskdiam', mskdiam)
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
        call read_product(stem%to_char()//'_pproc.mrc',values)
    end subroutine run_map

end module simple_commanders_postprocess_tester
