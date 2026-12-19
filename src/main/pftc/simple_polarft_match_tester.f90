!@descr: unit tests of the shift lattices of the device's match (spacing, the cap on a window's shifts, the covered radius) and of its work
module simple_polarft_match_tester
use simple_defs_pftc,    only: PFTC_MAP_WINDOW, PFTC_MAP_DISK, PFTC_MAP_CENTRED, PFTC_MAP_CENTRING, PFTC_NMAPS,&
    &PFTC_SCREEN_SPACING, PFTC_SCREEN_MAX_SHIFTS, PFTC_SCREEN_MIN_SHIFTS, PFTC_MATCH_NFLIGHT
use iso_fortran_env,     only: int64
use simple_pftc_device,  only: pftc_shift_lattice, pftc_match_setup, pftc_match_work_bytes, pftc_match_flight_bytes,&
    &pftc_match_alive_chunk_bytes
use simple_polarft_calc, only: match_screen_shell, hex_shift_count, hex_shift_lattice, match_shift_lattices
use simple_test_utils,   only: assert_true, assert_int
implicit none
private
public :: run_all_polarft_match_tests

contains

    subroutine run_all_polarft_match_tests()
        write(*,'(A)') '**** running all polar match tests ****'
        call test_hex_lattice()
        call test_screen_shell()
        call test_pass_lattices()
        call test_work_bytes()
    end subroutine run_all_polarft_match_tests

    ! the largest distance of a point of the disk of radius from its nearest lattice shift, over a fine grid
    real function covered( lattice, radius )
        type(pftc_shift_lattice), intent(in) :: lattice
        real,                     intent(in) :: radius
        integer, parameter :: NG = 60
        real    :: x, y, d2
        integer :: ix, iy
        covered = 0.
        do ix = -NG, NG
            do iy = -NG, NG
                x = radius * real(ix) / real(NG)
                y = radius * real(iy) / real(NG)
                if( x*x + y*y > radius*radius ) cycle
                d2      = minval((lattice%sh(1,:) - x)**2 + (lattice%sh(2,:) - y)**2)
                covered = max(covered, sqrt(d2))
            enddo
        enddo
    end function covered

    ! a hexagonal lattice: the origin first, every shift inside the radius, six neighbours a spacing from the
    ! origin, no two shifts closer than the spacing, and the disk's interior within spacing / sqrt(3) of a shift
    subroutine test_hex_lattice()
        type(pftc_shift_lattice) :: lat
        real                     :: dmin, d
        integer                  :: i, j, nnear
        write(*,'(A)') 'test_hex_lattice'
        call hex_shift_lattice(1.3, 5., lat)
        call assert_int(hex_shift_count(1.3, 5.), lat%nsh, 'the lattice holds the count of its shifts')
        call assert_true(all(lat%sh(:,1) == 0.), 'the origin is the first shift')
        call assert_true(maxval(lat%sh(1,:)**2 + lat%sh(2,:)**2) <= (1.0001 * 5.)**2, 'every shift lies within the radius')
        nnear = count(abs(sqrt(lat%sh(1,:)**2 + lat%sh(2,:)**2) - 1.3) < 1.e-4)
        call assert_int(6, nnear, 'the origin has six neighbours a spacing away')
        dmin = huge(dmin)
        do i = 1, lat%nsh
            do j = i + 1, lat%nsh
                d    = sqrt(sum((lat%sh(:,i) - lat%sh(:,j))**2))
                dmin = min(dmin, d)
            enddo
        enddo
        call assert_true(abs(dmin - 1.3) < 1.e-4, 'no two shifts are closer than the spacing')
        call assert_true(all(abs(lat%logarea - log(1.3**2 * sqrt(0.75))) < 1.e-6) .and. all(lat%logmult == 0.), 'a cell''s area is spacing squared times sqrt(3)/2')
        ! away from the rim the farthest point of a cell is its corner, spacing / sqrt(3) from three shifts
        call assert_true(covered(lat, 5. - 1.3) <= 1.3 / sqrt(3.) + 1.e-3, 'the disk''s interior lies within spacing / sqrt(3) of a shift')
        ! a spacing wider than the radius leaves one shift: the lattice takes the radius instead
        call hex_shift_lattice(4., 3., lat)
        call assert_int(PFTC_SCREEN_MIN_SHIFTS, lat%nsh, 'a lattice of one shift becomes the origin and its six neighbours')
        call assert_true(abs(lat%step - 3.) < 1.e-6, 'whose spacing is the radius')
    end subroutine test_hex_lattice

    ! a window's last shell: the cap on its shifts holds, the shell above breaks it or is the band's last, and it
    ! never falls below half the band
    subroutine test_screen_shell()
        integer, parameter :: BOXES(4) = [128, 160, 256, 288], KTOS(5) = [12, 20, 34, 43, 65]
        real,    parameter :: TRSS(3) = [2., 5., 9.]
        integer :: ib, ik, it, k, k_half, kfromto(2), n, nabove
        logical :: l_cap, l_tight, l_floor
        write(*,'(A)') 'test_screen_shell'
        l_cap   = .true.
        l_tight = .true.
        l_floor = .true.
        do ib = 1, size(BOXES)
            do ik = 1, size(KTOS)
                do it = 1, size(TRSS)
                    kfromto = [2, KTOS(ik)]
                    k_half  = max(kfromto(1) + 1, kfromto(2) / 2)
                    k       = match_screen_shell(kfromto, BOXES(ib), TRSS(it))
                    n       = hex_shift_count(PFTC_SCREEN_SPACING * real(BOXES(ib)) / real(k), TRSS(it))
                    if( k < k_half .or. k > kfromto(2) ) l_floor = .false.
                    if( k > k_half .and. n > PFTC_SCREEN_MAX_SHIFTS ) l_cap = .false.
                    if( k < kfromto(2) )then
                        nabove = hex_shift_count(PFTC_SCREEN_SPACING * real(BOXES(ib)) / real(k + 1), TRSS(it))
                        if( nabove <= PFTC_SCREEN_MAX_SHIFTS ) l_tight = .false.
                    endif
                enddo
            enddo
        enddo
        call assert_true(l_floor, 'the screen''s last shell lies between half the band and the band''s last')
        call assert_true(l_cap, 'above half the band a window''s lattice keeps to the largest count')
        call assert_true(l_tight, 'the shell above the screen''s last would exceed the largest count')
        call assert_int(21, match_screen_shell([2, 43], 128, 20.), 'a wide window is screened on half the band')
        call assert_int(15, match_screen_shell([2, 15], 128, 3.), 'a small lattice is screened on the whole band')
    end subroutine test_screen_shell

    ! the pass's hexagonal lattices: spacings, bands and bounds
    subroutine test_pass_lattices()
        integer, parameter :: KFROMTO(2) = [2, 43], BOX = 128, BOX_CROP = 104, PFTSZ = 88
        real,    parameter :: TRS = 5., RDISK = 23.
        type(pftc_shift_lattice) :: maps(PFTC_NMAPS)
        integer                  :: k_screen
        write(*,'(A)') 'test_pass_lattices'
        call match_shift_lattices(KFROMTO, BOX, BOX_CROP, PFTSZ, TRS, RDISK, maps)
        k_screen = match_screen_shell(KFROMTO, BOX, TRS)
        call assert_int(k_screen, maps(PFTC_MAP_WINDOW)%kstop, 'the window is screened to its last shell')
        call assert_true(abs(maps(PFTC_MAP_WINDOW)%step - PFTC_SCREEN_SPACING * real(BOX) / real(k_screen)) < 1.e-5,&
            &'a window''s spacing is the fraction of the wavelength of its last shell, in pixels of the shifts'' box')
        call assert_true(maps(PFTC_MAP_WINDOW)%nsh <= PFTC_SCREEN_MAX_SHIFTS, 'the window keeps to the largest count')
        call assert_int(21, maps(PFTC_MAP_DISK)%kstop, 'the disk is screened on half the band')
        call assert_true(abs(maps(PFTC_MAP_DISK)%step - PFTC_SCREEN_SPACING * real(BOX) / 21.) < 1.e-5, 'at that band''s spacing')
        call assert_true(maxval(maps(PFTC_MAP_DISK)%sh(1,:)**2 + maps(PFTC_MAP_DISK)%sh(2,:)**2) > (RDISK - maps(PFTC_MAP_DISK)%step)**2,&
            &'the disk''s lattice reaches its rim')
        call assert_true(maps(PFTC_MAP_CENTRED)%nsh == maps(PFTC_MAP_WINDOW)%nsh .and. maps(PFTC_MAP_CENTRED)%fit_radius == RDISK .and.&
            &maps(PFTC_MAP_WINDOW)%fit_radius == TRS, 'a centred particle has the window''s shifts and the disk as its fit''s bound')
        call assert_true(all(maps%nfives >= 1) .and. all(maps%nfives <= 3), 'the fit starts from one to three fives of rotations')
        call assert_true(maps(PFTC_MAP_DISK)%centre_max < 0. .and. maps(PFTC_MAP_WINDOW)%centre_max < 0., 'no hexagonal lattice centres')
        call assert_int(0, maps(PFTC_MAP_CENTRING)%nsh, 'the centring lattice is not a hexagonal one: the load takes the host''s')
    end subroutine test_pass_lattices

    ! The work a pass puts on the device: a centred tile's chunk holds the centring lattice's arrays beside its own, no
    ! other tile's does; a held batch counts three times, itself and once more in each of the two tiles whose rows are alive
    subroutine test_work_bytes()
        integer,        parameter :: KFROMTO(2) = [2, 43], BOX = 128, BOX_CROP = 104, PFTSZ = 88
        real,           parameter :: TRS = 5., RDISK = 23.
        integer(int64), parameter :: HELD = 1000000_int64
        type(pftc_match_setup) :: setup
        integer(int64)         :: plain, centred, step, chunks(PFTC_NMAPS)
        write(*,'(A)') 'test_work_bytes'
        chunks = 0_int64
        chunks([PFTC_MAP_WINDOW, PFTC_MAP_DISK, PFTC_MAP_CENTRED, PFTC_MAP_CENTRING]) = [5_int64, 10_int64, 5_int64, 7_int64]
        call assert_true(pftc_match_alive_chunk_bytes(chunks) == 12_int64, 'a centred chunk holds the centring lattice''s too')
        chunks(PFTC_MAP_CENTRING) = 3_int64
        call assert_true(pftc_match_alive_chunk_bytes(chunks) == 10_int64, 'no other chunk holds it')
        allocate(setup%maps(PFTC_NMAPS))
        call match_shift_lattices(KFROMTO, BOX, BOX_CROP, PFTSZ, TRS, RDISK, setup%maps)
        setup%pftsz   = PFTSZ
        setup%kfromto = KFROMTO
        setup%box     = BOX
        setup%nspace  = 100
        setup%nstates = 1
        setup%nper    = 100
        setup%rim     = 0.45 * real(BOX)
        plain = pftc_match_work_bytes(setup)
        setup%maps(PFTC_MAP_CENTRING) = setup%maps(PFTC_MAP_DISK)
        centred = pftc_match_work_bytes(setup)
        step    = centred - plain
        call assert_true(step > 0_int64 .and. mod(step, int(PFTC_MATCH_NFLIGHT, int64)) == 0_int64,&
            &'a centring lattice adds to each chunk in flight where the centred chunk is the largest')
        call assert_true(pftc_match_flight_bytes(1000_int64, 100_int64, 2, HELD) -&
            &pftc_match_flight_bytes(1000_int64, 100_int64, 2, 0_int64) == 3_int64 * HELD,&
            &'a held batch counts once and once more for each of the two tiles'' rows')
    end subroutine test_work_bytes

end module simple_polarft_match_tester
