!@descr: tests of the density-domain order envelope and its per-level core signal guard
submodule (simple_nu_filter) simple_nu_filter_ordermask_tester
use simple_test_utils, only: assert_true
implicit none
contains

    !> Fixture: a 32^3 box, a 16^3 core (voxels 9-24; margin 0.9-1.1 rising in array order, label 6 A) inside a
    !! 4-voxel shell of dense voxels (5-28; margin 0-0.05, label 20 A), unit half-map products. The guard keeps
    !! 3892 of the 4096 core voxels: f = 0.29 is the first grid fraction whose threshold reaches that far.
    !! A second core level (4 A) tests that the guard holds per level.
    !! Morphology: grow max(1,nint(1 A/smpd)) layers, cosine edge max(1,nint(6 A/smpd)), nonzero below it.
    module subroutine run_all_nu_order_mask_tests()
        integer, parameter   :: n = 32, ncore = 4096
        real,    parameter   :: SMPD_FINE = 2., SMPD_COARSE = 4.
        real, allocatable    :: sorted(:)
        real                 :: thres28
        real                 :: margin(n,n,n), locres(n,n,n), even(n,n,n), odd(n,n,n), factor(n,n,n), ref(n,n,n)
        logical              :: dense(n,n,n), core(n,n,n), peri(n,n,n), fine_lev(n,n,n)
        type(nu_order_stats) :: st, base
        real(dp)             :: measured
        integer              :: i, j, k, icore, iperi, nperi
        dense  = .false.
        core   = .false.
        peri   = .false.
        margin = 0.
        locres = 20.
        even   = 1.
        odd    = 1.
        nperi  = 24**3 - ncore
        icore  = 0
        iperi  = 0
        do k = 1, n
            do j = 1, n
                do i = 1, n
                    if( all([i,j,k] >= 9) .and. all([i,j,k] <= 24) )then
                        icore = icore + 1
                        dense(i,j,k)  = .true.
                        core(i,j,k)   = .true.
                        locres(i,j,k) = 6.
                        margin(i,j,k) = 0.9 + 0.2 * real(icore-1) / real(ncore-1)
                    else if( all([i,j,k] >= 5) .and. all([i,j,k] <= 28) )then
                        iperi = iperi + 1
                        dense(i,j,k)  = .true.
                        peri(i,j,k)   = .true.
                        margin(i,j,k) = 0.05 * real(iperi-1) / real(nperi-1)
                    endif
                enddo
            enddo
        enddo
        call select_nu_order_mask(margin, locres, dense, even, odd, 6., SMPD_FINE, factor, st)
        call assert_true(.not.st%l_off, 'membrane order envelope is active')
        call assert_true(abs(st%fraction-0.29) < 1.e-6, 'the first qualifying fraction is 0.29')
        call assert_true(st%n_ordered == 4010 .and. st%n_ccs_kept == 1, 'the ordered set is one component of 4010 voxels')
        call assert_true(all(factor == 1. .or. .not.(dense .and. margin >= st%threshold)), &
            &'ordered voxels keep full weight')
        call assert_true(all(factor >= 0. .and. factor <= 1.), 'the envelope is a mask')
        measured = sum(real(factor,dp)**2, mask=core) / real(ncore,dp)
        call assert_true(st%kept_core >= 0.95 .and. abs(measured-real(st%kept_core,dp)) < 1.e-4_dp*measured, &
            &'reported core retention is the envelope''s and meets the guard')
        call assert_true(st%l_peri_signal .and. st%removed_peri > 0.25, 'the envelope removes the shell''s outer layers')
        call assert_true(.not.st%l_fine_signal, 'a coarse shell has no fine signal outside the core')
        ! 2 A: one grown layer and a 3-voxel edge reach 3 voxels past the top face (k=24), not 4
        call assert_true(factor(16,16,27) > 0. .and. factor(16,16,28) == 0., 'the outline at 2 A reaches 3 voxels')
        ref  = factor
        base = st
        call select_nu_order_mask(margin, locres, dense, even, odd, 6., SMPD_COARSE, factor, st)
        ! 4 A: one grown layer and a 2-voxel edge, the same lengths in A on a coarser grid
        call assert_true(st%fraction == base%fraction .and. st%n_ordered == base%n_ordered, &
            &'the ordered fraction does not depend on the sampling')
        call assert_true(factor(16,16,26) > 0. .and. factor(16,16,27) == 0., 'the outline at 4 A reaches 2 voxels')
        where( peri ) locres = 19.
        call select_nu_order_mask(margin, locres, dense, even, odd, 6., SMPD_FINE, factor, st, coarsest_lp=18.)
        call assert_true(.not.st%l_fine_signal, 'fine-region diagnostic uses the actual coarsest bank cutoff')
        where( peri ) locres = 20.
        where( .not.dense ) margin = 0.37
        where( .not.dense ) even   = 0.
        where( .not.dense ) odd    = 0.
        call select_nu_order_mask(margin, locres, dense, even, odd, 6., SMPD_FINE, factor, st)
        call assert_true(st%fraction == base%fraction .and. all(factor == ref), &
            &'constrained and unconstrained twins agree')
        where( .not.dense ) even = 1.
        where( .not.dense ) odd  = 1.
        ! two core levels: the finer (k >= 17) carries nine times the signal per voxel. At f = 0.28 the threshold drops
        ! 225 voxels of the coarser level, which holds the low margins: the core's total keeps 0.989, that level 0.89
        fine_lev = .false.
        fine_lev(:,:,17:) = core(:,:,17:)
        where( fine_lev ) locres = 4.
        where( fine_lev ) even   = 3.
        where( fine_lev ) odd    = 3.
        call select_nu_order_mask(margin, locres, dense, even, odd, 6., SMPD_FINE, factor, st)
        sorted = pack(margin, dense)
        call hpsort(sorted)
        thres28 = sorted(nint(0.72*real(size(sorted))))
        call assert_true(9*count(fine_lev .and. margin >= thres28) + count(core .and. .not.fine_lev .and. &
            &margin >= thres28) >= nint(0.95*real(10*ncore/2)) .and. &
            &count(core .and. .not.fine_lev .and. margin >= thres28) < nint(0.95*real(ncore/2)), &
            &'f = 0.28 keeps the core''s total but not the coarser level')
        call assert_true(.not.st%l_off .and. abs(st%fraction-0.29) < 1.e-6, 'the guard holds per level: f = 0.29')
        call assert_true(st%kept_core >= 0.95, 'the reported retention is the least kept level''s')
        where( fine_lev ) locres = 6.
        where( fine_lev ) even   = 1.
        where( fine_lev ) odd    = 1.
        dense = core
        call select_nu_order_mask(margin, locres, dense, even, odd, 6., SMPD_FINE, factor, st)
        call assert_true(.not.st%l_off .and. st%kept_core >= 0.95, 'soluble fixture keeps its ordered core')
        call assert_true(.not.st%l_peri_signal, 'an empty peripheral region has no retention ratio')
        ! an ordered island below a tenth of the main component is dropped; holding 900 of the core's 4996
        ! signal units, its loss takes the envelope below the guard and the order envelope is off
        dense = core .or. peri
        dense(3,3,3) = .true.
        core(3,3,3)  = .true.
        locres(3,3,3) = 6.
        margin(3,3,3) = 1.1
        even(3,3,3)   = 30.
        odd(3,3,3)    = 30.
        call select_nu_order_mask(margin, locres, dense, even, odd, 6., SMPD_FINE, factor, st)
        call assert_true(st%l_off .and. all(factor == 1.), 'core signal lost to a dropped component disables the envelope')
        dense(3,3,3) = .false.
        core(3,3,3)  = .false.
        even(3,3,3)  = 1.
        odd(3,3,3)   = 1.
        where( core ) margin = -1.
        where( peri ) margin = 1.
        call select_nu_order_mask(margin, locres, dense, even, odd, 6., SMPD_FINE, factor, st)
        call assert_true(st%l_off .and. all(factor == 1.), 'no fraction satisfying the core guard disables the envelope')
        locres = 20.
        call select_nu_order_mask(margin, locres, dense, even, odd, 6., SMPD_FINE, factor, st)
        call assert_true(st%l_off .and. all(factor == 1.), 'too few core voxels disables the envelope')
        where( core ) locres = 6.
        where( core ) odd    = -1.
        call select_nu_order_mask(margin, locres, dense, even, odd, 6., SMPD_FINE, factor, st)
        call assert_true(st%l_off .and. all(factor == 1.), 'nonpositive core signal disables the envelope')
        where( core ) odd = 1.
        margin = 0.
        call select_nu_order_mask(margin, locres, dense, even, odd, 6., SMPD_FINE, factor, st)
        call assert_true(st%l_off .and. all(factor == 1.), 'no positive threshold disables the envelope')
    end subroutine run_all_nu_order_mask_tests

end submodule simple_nu_filter_ordermask_tester
