!@descr: tests of the density-domain order envelope and its fine-signal guard
submodule (simple_nu_filter) simple_nu_filter_ordermask_tester
use simple_test_utils, only: assert_true
implicit none
contains

    !> Fixture: a 32^3 box, a 16^3 core (voxels 9-24; margin 0.9-1.1 rising in array order, unit fine products)
    !! inside a 4-voxel shell of dense voxels (5-28; margin 0-0.05), unit half-map products throughout. With no
    !! fine signal in the shell the guard needs 3892 of the 4096 core voxels: f = 0.29 is the first grid fraction
    !! whose threshold reaches that far.
    !! Morphology: grow max(1,nint(1 A/smpd)) layers, cosine edge max(1,nint(6 A/smpd)), nonzero below it.
    module subroutine run_all_nu_order_mask_tests()
        integer, parameter   :: n = 32, ncore = 4096
        real,    parameter   :: SMPD_FINE = 2., SMPD_COARSE = 4.
        real                 :: margin(n,n,n), fine_even(n,n,n), fine_odd(n,n,n), even(n,n,n), odd(n,n,n)
        real                 :: factor(n,n,n), ref(n,n,n), core_margin(n,n,n)
        logical              :: dense(n,n,n), core(n,n,n), peri(n,n,n)
        type(nu_order_stats) :: st, base
        real(dp)             :: measured
        integer              :: i, j, k, icore, iperi, nperi
        dense     = .false.
        core      = .false.
        peri      = .false.
        margin    = 0.
        fine_even = 0.
        fine_odd  = 0.
        even      = 1.
        odd       = 1.
        nperi     = 24**3 - ncore
        icore     = 0
        iperi     = 0
        do k = 1, n
            do j = 1, n
                do i = 1, n
                    if( all([i,j,k] >= 9) .and. all([i,j,k] <= 24) )then
                        icore = icore + 1
                        dense(i,j,k)     = .true.
                        core(i,j,k)      = .true.
                        fine_even(i,j,k) = 1.
                        fine_odd(i,j,k)  = 1.
                        margin(i,j,k)    = 0.9 + 0.2 * real(icore-1) / real(ncore-1)
                    else if( all([i,j,k] >= 5) .and. all([i,j,k] <= 28) )then
                        iperi = iperi + 1
                        dense(i,j,k)  = .true.
                        peri(i,j,k)   = .true.
                        margin(i,j,k) = 0.05 * real(iperi-1) / real(nperi-1)
                    endif
                enddo
            enddo
        enddo
        core_margin = margin
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_FINE, factor, st)
        call assert_true(.not.st%l_off, 'membrane order envelope is active')
        call assert_true(abs(st%fraction-0.29) < 1.e-6, 'the first qualifying fraction is 0.29')
        call assert_true(st%n_ordered == 4010 .and. st%n_ccs_kept == 1, 'the ordered set is one component of 4010 voxels')
        call assert_true(all(factor == 1. .or. .not.(dense .and. margin >= st%threshold)), &
            &'ordered voxels keep full weight')
        call assert_true(all(factor >= 0. .and. factor <= 1.), 'the envelope is a mask')
        measured = sum(real(factor,dp)**2, mask=core) / real(ncore,dp)
        call assert_true(st%kept_fine >= 0.95 .and. abs(measured-real(st%kept_fine,dp)) < 1.e-4_dp*measured, &
            &'reported fine retention is the envelope''s and meets the guard')
        measured = 1._dp - sum(real(factor,dp)**2, mask=dense) / real(count(dense),dp)
        call assert_true(st%l_density .and. abs(measured-real(st%removed_density,dp)) < 1.e-4_dp .and. &
            &st%removed_density > 0.25, 'the envelope removes the outer layers of a shell as dense as the core')
        ! 2 A: one grown layer and a 3-voxel edge reach 3 voxels past the top face (k=24), not 4
        call assert_true(factor(16,16,27) > 0. .and. factor(16,16,28) == 0., 'the outline at 2 A reaches 3 voxels')
        ref  = factor
        base = st
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_COARSE, factor, st)
        ! 4 A: one grown layer and a 2-voxel edge, the same lengths in A on a coarser grid
        call assert_true(st%fraction == base%fraction .and. st%n_ordered == base%n_ordered, &
            &'the ordered fraction does not depend on the sampling')
        call assert_true(factor(16,16,26) > 0. .and. factor(16,16,27) == 0., 'the outline at 4 A reaches 2 voxels')
        where( .not.dense ) margin = 0.37
        where( .not.dense ) even   = 0.
        where( .not.dense ) odd    = 0.
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_FINE, factor, st)
        call assert_true(st%fraction == base%fraction .and. all(factor == ref), &
            &'constrained and unconstrained twins agree')
        where( .not.dense ) even = 1.
        where( .not.dense ) odd  = 1.
        ! a shell as dense as the core with a fiftieth of its fine signal per voxel: 95 % of the total needs every
        ! core voxel, which f = 0.30 is the first to reach, and no more of the shell than that fraction carries
        where( peri ) fine_even = sqrt(0.02)
        where( peri ) fine_odd  = sqrt(0.02)
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_FINE, factor, st)
        call assert_true(.not.st%l_off .and. abs(st%fraction-0.30) < 1.e-6, 'a weakly ordered dense shell does not hold the mask')
        call assert_true(count(peri .and. margin >= st%threshold) == 52 .and. st%removed_density > 0.25, &
            &'the shell is cut although it is as dense as the core')
        ! a shell with the core's fine signal is ordered density and stays
        where( peri ) fine_even = 1.
        where( peri ) fine_odd  = 1.
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_FINE, factor, st)
        call assert_true(.not.st%l_off .and. abs(st%fraction-0.95) < 1.e-6, 'an ordered shell is kept: f = 0.95')
        where( peri ) fine_even = 0.
        where( peri ) fine_odd  = 0.
        ! equal margins: the guard reads the set the envelope is made from, every voxel at the threshold
        where( core ) margin = 1.
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_FINE, factor, st)
        call assert_true(.not.st%l_off .and. abs(st%fraction-0.01) < 1.e-6 .and. st%n_ordered == ncore, &
            &'tied margins enter the ordered set together')
        where( core ) margin = core_margin
        dense = core
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_FINE, factor, st)
        call assert_true(.not.st%l_off .and. abs(st%fraction-0.95) < 1.e-6 .and. st%kept_fine >= 0.95, &
            &'soluble fixture keeps its ordered density')
        ! an ordered island below a tenth of the main component is dropped; holding 900 of the 4996 fine-signal
        ! units, its loss takes the envelope below the guard and the order envelope is off
        dense = core .or. peri
        dense(3,3,3)     = .true.
        margin(3,3,3)    = 1.1
        fine_even(3,3,3) = 30.
        fine_odd(3,3,3)  = 30.
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_FINE, factor, st)
        call assert_true(st%l_off .and. all(factor == 1.), 'fine signal lost to a dropped component disables the envelope')
        dense(3,3,3)     = .false.
        fine_even(3,3,3) = 0.
        fine_odd(3,3,3)  = 0.
        where( core ) margin = -1.
        where( peri ) margin = 1.
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_FINE, factor, st)
        call assert_true(st%l_off .and. all(factor == 1.), 'no fraction keeping the fine signal disables the envelope')
        where( core ) margin = core_margin
        dense = .false.
        dense(9:17,9:17,9:17) = .true.
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_FINE, factor, st)
        call assert_true(st%l_off .and. all(factor == 1.), 'too few dense voxels disables the envelope')
        dense = core .or. peri
        where( core ) fine_odd = -1.
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_FINE, factor, st)
        call assert_true(st%l_off .and. all(factor == 1.), 'nonpositive fine signal disables the envelope')
        where( core ) fine_odd = 1.
        margin = 0.
        call select_nu_order_mask(margin, dense, fine_even, fine_odd, even, odd, SMPD_FINE, factor, st)
        call assert_true(st%l_off .and. all(factor == 1.), 'no positive threshold disables the envelope')
    end subroutine run_all_nu_order_mask_tests

end submodule simple_nu_filter_ordermask_tester
