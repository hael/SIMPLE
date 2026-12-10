!@descr: tests for assembly-owned NU cutoff envelopes and reference composition
module simple_nu_state_filter_tester
use simple_test_utils, only: assert_true, enter_fixture, leave_fixture, tests_failed
implicit none
private
public :: test_nu_envelope_fallback, test_density_cutoff_taper

contains

    subroutine test_nu_envelope_fallback()
        use simple_string,          only: string
        use simple_syslib,          only: file_exists
        use simple_parameters,      only: parameters
        use simple_image,           only: image
        use simple_image_msk,       only: image_msk
        use simple_nu_state_filter, only: prepare_nu_reference_envelope
        use simple_nu_filter,       only: setup_nu_dmats, optimize_nu_cutoff_finds, get_nu_local_resolution_map, cleanup_nu_filter
        integer,           parameter   :: N = 40
        real,              parameter   :: SMPD = 2., DIAM = 60.
        class(parameters), allocatable :: params
        type(image)     :: even, odd, support, actual, field
        type(image_msk) :: expected
        type(string)    :: saved, root, fname
        real, allocatable :: values(:,:,:), weights(:,:,:)
        integer :: i, j, k, r2, nfail0
        nfail0 = tests_failed
        call enter_fixture('nu_envelope_fallback', saved, root)
        allocate(params, values(N,N,N))
        do k = 1,N
            do j = 1,N
                do i = 1,N
                    r2 = (i-N/2)**2 + (j-N/2)**2 + (k-N/2)**2
                    values(i,j,k) = exp(-real(r2)/16.)
                enddo
            enddo
        enddo
        call even%new([N,N,N], SMPD)
        call even%set_rmat(values,.false.)
        call odd%copy(even)
        call support%copy(even)
        support = 0.5 ! no full-weight null voxel anywhere
        params%envmsklp = 10.
        params%binwidth = 2
        params%edge = 3
        call expected%automask3D(params, even, .false., lp_override=params%envmsklp, l_report=.false.)
        weights = expected%get_rmat()
        call assert_true(any(weights == 0.) .and. any(weights == 1.), 'the density fallback has background and core')
        call setup_nu_dmats(even, odd, DIAM, [real ::])
        call optimize_nu_cutoff_finds()
        params%automsk = 'nu'
        fname = 'applied_envelope.mrc'
        call prepare_nu_reference_envelope(params, even, odd, fname, support)
        call assert_true(file_exists(fname), 'insufficient calibration still writes the applied envelope')
        if( file_exists(fname) )then
            call actual%new([N,N,N], SMPD)
            call actual%read(fname)
            call assert_true(all(actual%get_rmat() == weights), 'saved fallback equals the conservative density mask of the pair')
        endif
        call get_nu_local_resolution_map(field)
        values = field%get_rmat()
        ! 40 pixels at 2 A per pixel place the 20 A rung exactly at shell 4.
        call assert_true(all(pack(values, weights == 0.) == 20.), 'the fallback applies rung 1 throughout its background')
        params%automsk = 'density'
        fname = 'bootstrap_density.mrc'
        call prepare_nu_reference_envelope(params, even, odd, fname)
        call actual%new([N,N,N], SMPD)
        call actual%read(fname)
        call assert_true(all(actual%get_rmat() == weights), 'a spherical bootstrap saves the prior-free density envelope')
        call get_nu_local_resolution_map(field)
        values = field%get_rmat()
        call assert_true(all(pack(values, weights == 0.) == 20.), 'bootstrap density puts the background on rung 1')
        call cleanup_nu_filter()
        call expected%kill_bimg
        call actual%kill
        call field%kill
        call even%kill
        call odd%kill
        call support%kill
        call leave_fixture(saved, root, nfail0)
    end subroutine test_nu_envelope_fallback

    !> A two-rung bank on a 120 A grid has exact cutoffs at shells 6 and 8. Compare each
    !! published half with whole-volume Fourier candidates blended at the saved cutoff.
    subroutine test_density_cutoff_taper()
        use simple_defs,             only: COSMSKHALFWIDTH
        use simple_string,           only: string
        use simple_image,            only: image
        use simple_parameters,       only: parameters
        use simple_butterworth,      only: butterworth_filter
        use simple_vol_pproc_policy, only: state_envelope_fname
        use simple_nu_state_filter,  only: nonuniform_filter_state
        integer,           parameter   :: N = 60
        real,              parameter   :: SMPD = 2., PI = acos(-1.)
        class(parameters), allocatable :: params
        type(image)  :: halves(2), even, odd, aux_even, aux_odd, window, result, candidate
        type(string) :: saved, root, vol, names(2)
        real, allocatable :: values(:,:,:), weights(:,:,:), raw_lp(:,:,:), fine_fraction(:,:,:), expected(:,:,:)
        real    :: handoff, filt(N), edge_mean
        integer :: i, j, k, h, nfail0
        nfail0 = tests_failed
        call enter_fixture('density_cutoff_taper', saved, root)
        allocate(params, values(N,N,N), weights(N,N,N))
        params%mskdiam = 100.
        vol = 'map.mrc'
        names(1) = 'even.mrc'
        names(2) = 'odd.mrc'
        do h = 1,2
            do k = 1,N
                do j = 1,N
                    do i = 1,N
                        values(i,j,k) = 2. + cos(2.*PI*7.*i/N) + 0.5*sin(2.*PI*6.*(j+k)/N) + 0.1*h
                    enddo
                enddo
            enddo
            call halves(h)%new([N,N,N], SMPD)
            call halves(h)%set_rmat(values, .false.)
        enddo
        call even%copy(halves(1))
        call odd%copy(halves(2))
        params%automsk = 'no'
        call nonuniform_filter_state(params, 1, even, odd, aux_even, aux_odd, .false., 30., vol, names, handoff)
        call result%new([N,N,N], SMPD)
        call result%read(string('map_nu_locres.mrc'))
        raw_lp = result%get_rmat()
        ! A known soft edge crosses voxels that win the fine rung on both sides.
        do i = 1,N
            weights(i,:,:) = max(0., min(1., real(i-N/3)/(N/3)))
        enddo
        call window%new([N,N,N], SMPD)
        call window%set_rmat(weights, .false.)
        call window%write(state_envelope_fname(1))
        call even%copy(halves(1))
        call odd%copy(halves(2))
        params%automsk = 'density'
        call nonuniform_filter_state(params, 1, even, odd, aux_even, aux_odd, .false., 30., vol, names, handoff, &
            &density_window=window)
        call assert_true(handoff == 15., 'the density taper keeps the finest admitted matching band')
        call assert_true(any(raw_lp == 15. .and. weights == 0.) .and. any(raw_lp == 15. .and. weights == 1.) .and. &
            &any(raw_lp == 15. .and. weights > 0. .and. weights < 1.), 'the test exercises fine winners across the soft edge')
        fine_fraction = merge(weights, 0., raw_lp == 15.)
        call result%read(string('map_nu_locres.mrc'))
        call assert_true(maxval(abs(result%get_rmat() - (20.-5.*fine_fraction))) < 3.e-6, &
            &'density weights taper the winning cutoff throughout the grid')
        do h = 1,2
            call candidate%copy(halves(h))
            call candidate%set_wthreads(.true.)
            call candidate%taper_edges_vol(nint(COSMSKHALFWIDTH), edge_mean)
            call candidate%fft
            call result%copy(candidate)
            call butterworth_filter(6, filt)
            call result%apply_filter(filt)
            call result%ifft
            expected = (1.-fine_fraction)*result%get_rmat()
            call assert_true(maxval(abs(expected), mask=weights == 0.) > 0.1, 'the exterior has low-pass density')
            call butterworth_filter(8, filt)
            call candidate%apply_filter(filt)
            call candidate%ifft
            expected = expected + fine_fraction*candidate%get_rmat()
            if( h == 1 )then
                call result%read(string('even_nu_filt.mrc'))
            else
                call result%read(string('odd_nu_filt.mrc'))
            endif
            call assert_true(maxval(abs(result%get_rmat()-expected)) < 1.e-5, 'the half-map blends its own bank candidates')
            call halves(h)%kill
        enddo
        call result%kill
        call candidate%kill
        call window%kill
        call leave_fixture(saved, root, nfail0)
    end subroutine test_density_cutoff_taper

end module simple_nu_state_filter_tester
