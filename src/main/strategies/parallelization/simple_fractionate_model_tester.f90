!@descr: tests of fraction dose metadata and the unmasked reconstruction-to-manifest workflow
submodule (simple_fractionate_model_strategy) simple_fractionate_model_tester
use simple_defs,                       only: CWD_GLOB
use simple_image,                      only: image
use simple_dose_series_manifest,       only: dose_series_manifest
use simple_test_fraction_dose_fixture, only: check_fraction_dose_export, write_saved_model, MOVIE_NFRAMES,&
    &RECON_NPTCLS, SAVED_FRACTION_DOSE
use simple_test_utils,                 only: assert_true, assert_false, assert_int, assert_char, &
    &enter_fixture, leave_fixture, tests_failed
implicit none

integer, parameter :: METADATA_BOX  = 8
real,    parameter :: METADATA_SMPD = 2.

contains

    !> Exercise metadata from the actual selected state-1 particles and saved decoded-fraction models.
    module subroutine run_all_fractionate_model_tests()
        class(parameters),           allocatable :: params
        class(sp_project),           allocatable :: project
        class(dose_series_manifest), allocatable :: manifest
        integer,                     allocatable :: rows(:), halves(:), pinds(:)
        type(string) :: cwd, root, model1, model2, message, even, odd
        integer      :: nfail0, i, a, b, nselected
        integer      :: ranges(2,2)
        real(dp)     :: dlo, dhi, smpd, kv
        integer      :: box
        logical      :: ok
        nfail0 = tests_failed
        call enter_fixture('fraction_dose_metadata', cwd, root)
        allocate(params, project, manifest)
        params%box = METADATA_BOX
        params%smpd = METADATA_SMPD
        model1 = root//'/motion1.bin'
        model2 = root//'/motion2.bin'
        call write_saved_model(params, model1, MOVIE_NFRAMES, SAVED_FRACTION_DOSE, 300.)
        call write_saved_model(params, model2, MOVIE_NFRAMES, SAVED_FRACTION_DOSE, 300.)
        call project%os_mic%new(2, is_ptcl=.false.)
        call project%os_stk%new(2, is_ptcl=.false.)
        call project%os_ptcl3D%new(4, is_ptcl=.true.)
        do i = 1, 2
            call project%os_mic%set(i, 'nptcls', 2)
            call project%os_mic%set_state(i, 1)
            call project%os_stk%set(i, 'nptcls', 2)
            call project%os_stk%set_state(i, 1)
        enddo
        call project%os_mic%set(1, 'mcmodel', model1)
        call project%os_mic%set(2, 'mcmodel', model2)
        do i = 1, 4
            call project%os_ptcl3D%set_state(i, 1)
            call project%os_ptcl3D%set(i, 'eo', mod(i-1,2))
            call project%os_ptcl3D%set(i, 'stkind', (i-1)/2+1)
        enddo
        pinds = [1,2,3,4]
        ranges = reshape([4,6,7,9], [2,2])
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_true(ok, 'fraction metadata: valid saved models')
        call assert_int(4, size(rows), 'fraction metadata: actual state-1 particle count')
        call assert_true(all(rows == [1,2,3,4]), 'fraction metadata: selected row identity')
        call assert_true(all(halves == [0,1,0,1]), 'fraction metadata: saved half labels')
        if( ok )then
            call manifest%get_geometry(box, smpd, kv)
            call assert_int(METADATA_BOX, box, 'fraction metadata: native box')
            call assert_true(abs(kv-300._dp) < 1.e-12_dp, 'fraction metadata: voltage from saved model')
            call manifest%get_window(1, a, b, dlo, dhi, even, odd)
            call assert_int(4, a, 'fraction metadata: original start fraction')
            call assert_true(abs(dlo-3.75_dp) < 1.e-12_dp, 'fraction metadata: preserves dose before fromf')
            call assert_true(abs(dhi-7.5_dp) < 1.e-12_dp, 'fraction metadata: EER grouping is not applied twice')
            call assert_char('rec_frames_04-06/recvol_state01_even_unfil.mrc', even%to_char(), 'fraction metadata: portable half path')
            call manifest%get_window(2, a, b, dlo, dhi, even, odd)
            call assert_true(abs(dlo-7.5_dp) < 1.e-12_dp, 'fraction metadata: adjacent physical dose boundary')
            call assert_true(abs(dhi-11.25_dp) < 1.e-12_dp, 'fraction metadata: saved dose wins over target dose')
            call check_manifest_partition(manifest, root)
        endif
        call write_saved_model(params, model2, MOVIE_NFRAMES, 2., 300.)
        call project%os_ptcl3D%set_state(3, 2)
        call project%os_ptcl3D%set_state(4, 2)
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_true(ok, 'fraction metadata: another state with a different dose is irrelevant')
        call assert_int(2, size(rows), 'fraction metadata: counts describe state 1 only')
        call project%os_ptcl3D%set_state(3, 1)
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_false(ok, 'fraction metadata: contributing micrograph dose mismatch is rejected')
        call assert_true(message%has_substr('dose per fraction differs'), 'fraction metadata: dose rejection explains the reason')
        call project%os_ptcl3D%set_state(4, 1)
        call project%os_ptcl3D%set(1, 'updatecnt', 1)
        call project%os_ptcl3D%set(2, 'updatecnt', 1)
        nselected = 0
        call project%os_ptcl3D%sample4rec([1,4], nselected, pinds)
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_true(ok, 'fraction metadata: unselected rows cannot invalidate the dose')
        call assert_int(2, size(rows), 'fraction metadata: uses sample4rec update coverage')
        pinds = [1,2,3,4]
        call write_saved_model(params, model2, MOVIE_NFRAMES, SAVED_FRACTION_DOSE, 200.)
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_false(ok, 'fraction metadata: contributing voltage mismatch is rejected')
        call assert_true(message%has_substr('voltage differs'), 'fraction metadata: voltage rejection explains the reason')
        call write_saved_model(params, model2, MOVIE_NFRAMES, 0., 300.)
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_false(ok, 'fraction metadata: zero saved dose has no physical manifest')
        call write_saved_model(params, model2, MOVIE_NFRAMES, ieee_value(0.,ieee_quiet_nan), 300.)
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_false(ok, 'fraction metadata: nonfinite saved dose is rejected')
        call write_saved_model(params, model2, 6, SAVED_FRACTION_DOSE, 300.)
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_false(ok, 'fraction metadata: model must cover the requested last fraction')
        call assert_true(message%has_substr('does not cover'), 'fraction metadata: coverage rejection explains the reason')
        call project%os_mic%set(2, 'mcmodel', root//'/missing.bin')
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_false(ok, 'fraction metadata: missing model skips metadata without reading it')
        call project%os_ptcl3D%set_state(3, 2)
        call project%os_ptcl3D%set_state(4, 2)
        call project%os_ptcl3D%set(2, 'eo', 0)
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_false(ok, 'fraction metadata: both state-1 halves need contributors')
        call project%os_ptcl3D%set_state(1, 2)
        call project%os_ptcl3D%set_state(2, 2)
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_false(ok, 'fraction metadata: absent state 1 has no manifest')
        call project%os_ptcl3D%set_state(1, 1)
        call project%os_ptcl3D%set_state(2, 1)
        call project%os_ptcl3D%set(2, 'eo', 1)
        call project%os_mic%new(3, is_ptcl=.false.)
        ok = prepare_fraction_dose_manifest(params, project, pinds, ranges, manifest, rows, halves, message)
        call assert_false(ok, 'fraction metadata: missing particle counts cannot define a sparse stack mapping')
        call assert_false(file_exists(root//'/dose_series.txt'), 'fraction metadata: preparation alone never publishes a manifest')
        call manifest%kill
        call project%kill
        call test_remove_fraction_stacks()
        call test_fraction_map_roundtrip()
        call test_partition_after_mic_cleanup(root)
        call leave_fixture(cwd, root, nfail0)
    end subroutine run_all_fractionate_model_tests

    subroutine test_partition_after_mic_cleanup( root )
        type(string), intent(in) :: root
        integer,                                 parameter   :: BOX = 32, NFRAMES = 3
        class(fractionate_model_distr_strategy), allocatable :: master
        class(fractionate_model_inmem_strategy), allocatable :: worker
        class(parameters),                       allocatable :: params
        class(sp_project),                       allocatable :: project
        class(cmdline),                          allocatable :: cline
        character(len=:),                        allocatable :: saved_worker_projfile
        type(string) :: projfile, saved_cwd, movie, model, partfile, stack
        integer      :: i, saved_part, ldim(3), nimages
        logical      :: saved_is_worker
        write(*,'(A)') 'test_partition_after_mic_cleanup'
        allocate(master, worker, params, project, cline)
        saved_cwd = CWD_GLOB
        saved_part = part_glob
        saved_is_worker = l_distr_worker_glob
        if( allocated(worker_projfile_glob) ) saved_worker_projfile = worker_projfile_glob
        projfile = root//'/partition_movies.simple'
        movie    = root//'/partition_movie.mrc'
        model    = root//'/partition_movie.bin'
        partfile = root//'/partition_worker.simple'
        call write_partition_movie(movie, model, NFRAMES)
        call cline%set('prg', 'fractionate_model')
        call cline%set('projfile', projfile)
        call cline%set('mkdir', 'no')
        call cline%set('oritype', 'ptcl3D')
        call cline%set('pgrp', 'c1')
        call cline%set('mskdiam', 40.)
        call cline%set('nthr', 1)
        call cline%set('nparts', 3)
        call cline%set('fromf', 1)
        call cline%set('tof', NFRAMES)
        call cline%set('stepf', 2)
        call project%os_mic%new(3, is_ptcl=.false.)
        call project%os_stk%new(2, is_ptcl=.false.)
        call project%os_ptcl2D%new(2, is_ptcl=.true.)
        call project%os_ptcl3D%new(2, is_ptcl=.true.)
        do i = 1, 3
            call project%os_mic%set(i, 'imgkind', 'mic')
            call project%os_mic%set(i, 'micid', i)
            call project%os_mic%set(i, 'nptcls', 1)
            call project%os_mic%set_state(i, 1)
        enddo
        call project%os_mic%set(2, 'nptcls', 0)
        call project%os_mic%set(3, 'movie', movie)
        call project%os_mic%set(3, 'mcmodel', model)
        do i = 1, 2
            call project%os_stk%set(i, 'nptcls', 1)
            call project%os_stk%set(i, 'nptcls_stk', 1)
            call project%os_stk%set(i, 'fromp', i)
            call project%os_stk%set(i, 'top', i)
            call project%os_stk%set(i, 'box', BOX)
            call project%os_stk%set(i, 'smpd', METADATA_SMPD)
            call project%os_stk%set_state(i, 1)
            call project%os_ptcl2D%set_stkind(i, i)
            call project%os_ptcl3D%set_stkind(i, i)
            call project%os_ptcl2D%set_state(i, 1)
            call project%os_ptcl3D%set_state(i, 1)
            call project%set_boxcoords(i, [24 + i, 24])
        enddo
        call project%update_projinfo(projfile)
        call project%update_compenv(cline)
        call project%write(projfile)
        call master%initialize(params, cline)
        call assert_int(2, params%nparts, 'the master limits partitions to the compacted movie count')
        call assert_true(allocated(master%parts), 'the master partitions the surviving movies')
        if( allocated(master%parts) )then
            call assert_true(all(shape(master%parts) == [2,2]), 'the master splits two movies into two ranges')
            if( all(shape(master%parts) == [2,2]) )then
                call assert_true(all(master%parts(1,:) == [1,1]), 'the first partition covers the first kept movie')
                call assert_true(all(master%parts(2,:) == [2,2]), 'the last partition covers the compacted movie index')
            endif
        endif
        call project%read(projfile)
        call assert_int(2, project%os_mic%get_noris(), 'workers see the compacted micrograph segment on disk')
        call assert_int(3, project%os_mic%get_int(2, 'micid'), 'the second stored micrograph was row three')
        call assert_int(2, project%os_stk%get_noris(), 'micrograph cleanup preserves stack rows on disk')
        call assert_int(2, project%os_ptcl3D%get_int(2, 'stkind'), 'micrograph cleanup preserves particle stack indices')
        call project%kill
        call master%cleanup(params, cline)

        ! The first retained micrograph has no movie metadata but still owns stack one.
        call cline%set('nparts', 2)
        call cline%set('part', 2)
        call cline%set('fromp', 2)
        call cline%set('top', 2)
        call cline%set('outfile', partfile)
        deallocate(params)
        allocate(params)
        call worker%initialize(params, cline)
        call worker%execute(params, cline)
        call project%read(partfile)
        call assert_int(1, project%os_ptcl3D%get_noris(), 'the worker extracts one particle for the assigned movie')
        if( project%os_ptcl3D%get_noris() == 1 )then
            call assert_int(2, project%os_ptcl3D%get_int(1, 'stkind'), 'a skipped movie cannot shift the worker onto stack one')
        endif
        call project%kill
        do i = 1,2
            partfile = PTCLS_FRACTIONS_FBODY//int2str(i)//'-'//int2str(i+1)//'_part2'//METADATA_EXT
            call project%read_segment('stk', partfile)
            call assert_int(1, project%os_stk%get_noris(), 'the worker writes a stack record for each overlapping interval')
            if( project%os_stk%get_noris() == 1 )then
                stack = project%os_stk%get_str(1, 'stk')
                call assert_true(stack%has_substr('frames_'//int2str(i)//'-'//int2str(i+1)//'/'), &
                    &'the stack record refers to its own interval')
                call find_ldim_nptcls(stack, ldim, nimages)
                call assert_int(1, nimages, 'each overlapping interval stack contains the assigned particle')
            endif
            call project%kill
        enddo
        call worker%cleanup(params, cline)
        CWD_GLOB = saved_cwd%to_char()
        part_glob = saved_part
        l_distr_worker_glob = saved_is_worker
        if( allocated(worker_projfile_glob) ) deallocate(worker_projfile_glob)
        if( allocated(saved_worker_projfile) ) call move_alloc(saved_worker_projfile, worker_projfile_glob)
    end subroutine test_partition_after_mic_cleanup

    subroutine write_partition_movie( movie, model_file, nframes )
        type(string), intent(in) :: movie, model_file
        integer,      intent(in) :: nframes
        integer,             parameter   :: SIDE = 48
        class(parameters),   allocatable :: params
        class(motion_model), allocatable :: model
        class(image),        pointer     :: frames(:)
        real    :: pixels(SIDE,SIDE,1)
        integer :: i, j, iframe
        allocate(params, model, frames(nframes))
        params%fraction_dose_target = 0.
        params%total_dose = 0.
        do j = 1, SIDE
            do i = 1, SIDE
                pixels(i,j,1) = sin(0.3*real(i)) + cos(0.5*real(j))
            enddo
        enddo
        do iframe = 1, nframes
            call frames(iframe)%new([SIDE,SIDE,1], METADATA_SMPD, wthreads=.false.)
            call frames(iframe)%set_rmat(pixels, .false.)
            call frames(iframe)%write(movie, iframe, del_if_exists=(iframe == 1))
        enddo
        call model%new(params, movie, [SIDE,SIDE], METADATA_SMPD, frames, nframes, 1, 300., 0., 0)
        call model%write(model_file//'.star', model_file, .false.)
        call model%kill
        do iframe = 1, nframes
            call frames(iframe)%kill
        enddo
        deallocate(frames)
    end subroutine write_partition_movie

    !> Project sampling survives the disk-grid check when the MRC cell length rounds.
    subroutine test_fraction_map_roundtrip()
        use simple_imghead, only: find_img_smpd
        integer,      parameter   :: BOX  = 30
        real,         parameter   :: SMPD = 1.2275
        class(image), allocatable :: volume
        type(string) :: fname
        real         :: header_smpd
        allocate(volume)
        fname = 'fraction_map.mrc'
        call volume%new([BOX,BOX,BOX], SMPD, wthreads=.false.)
        call volume%write(fname)
        call volume%kill
        header_smpd = find_img_smpd(fname)
        call assert_true(abs(header_smpd-SMPD) == spacing(SMPD), 'fraction map: header rounds by one ULP')
        call validate_fraction_map_geometry(fname, BOX, SMPD)
    end subroutine test_fraction_map_roundtrip

    !> every interval's stack folder goes, the overlapping last one included; the reconstructions and an
    !! unrelated frames_* folder stay
    subroutine test_remove_fraction_stacks()
        type(string) :: dirs(3)
        integer      :: ind
        logical      :: l_gone
        write(*,'(A)') 'test_remove_fraction_stacks'
        ! fromf=1, tof=8, stepf=3: the last window is anchored at tof and overlaps its predecessor
        dirs = [string('frames_1-3'), string('frames_4-6'), string('frames_6-8')]
        do ind = 1, 3
            call simple_mkdir(dirs(ind))
            call simple_touch(dirs(ind)//'/particles.mrcs')
        enddo
        call simple_mkdir(string('rec_frames_01-03'))
        call simple_touch(string('rec_frames_01-03/recvol_state01_even_unfil.mrc'))
        call simple_mkdir(string('frames_9-10'))
        call remove_fraction_stacks(1, 8, 3)
        l_gone = .true.
        do ind = 1, 3
            if( dir_exists(dirs(ind)) ) l_gone = .false.
        enddo
        call assert_true(l_gone, 'stack removal: every interval stack folder removed')
        call assert_true(file_exists(string('rec_frames_01-03/recvol_state01_even_unfil.mrc')), &
            &'stack removal: the reconstructions stay')
        call assert_true(dir_exists(string('frames_9-10')), 'stack removal: a folder of no interval stays')
    end subroutine test_remove_fraction_stacks

    !> Verify serialized particle counts and the independently computed fingerprint of this fixture.
    subroutine check_manifest_partition(manifest, root)
        class(dose_series_manifest), intent(inout) :: manifest
        type(string),                intent(in)    :: root
        class(image), allocatable :: volume
        type(string)       :: even, odd, message, fname
        real(dp)           :: dlo, dhi
        integer            :: a, b, i, funit, ios, count_value
        character(len=512) :: line
        character(len=32)  :: prefix, key
        logical            :: ok, found_digest, found_count
        allocate(volume)
        call volume%new([METADATA_BOX,METADATA_BOX,METADATA_BOX], METADATA_SMPD)
        volume = 1.
        do i = 1, manifest%get_nwindows()
            call manifest%get_window(i, a, b, dlo, dhi, even, odd)
            call simple_mkdir(string('rec_frames_'//int2str_pad(a,2)//'-'//int2str_pad(b,2)))
            call volume%write(even)
            call volume%write(odd)
        enddo
        fname = root//'/metadata_roundtrip.txt'
        ok = manifest%write(fname, message)
        call assert_true(ok, 'fraction metadata: complete manifest can be published')
        if( ok )then
            found_digest = .false.
            found_count = .false.
            open(newunit=funit, file=fname%to_char(), status='old', action='read')
            do
                read(funit,'(A)',iostat=ios) line
                if( ios /= 0 ) exit
                if( index(line,'eo_digest') > 0 ) found_digest = index(line,'6C4DD423214CC38D') > 0
                if( index(line,'nptcls') > 0 )then
                    read(line,*,iostat=ios) prefix, key, count_value
                    if( ios == 0 ) found_count = count_value == 4
                endif
            enddo
            close(funit)
            call assert_true(found_digest, 'fraction metadata: stable ordered particle/half fingerprint')
            call assert_true(found_count, 'fraction metadata: serialized state-1 particle count')
        endif
        call volume%kill
    end subroutine check_manifest_partition

    !> Verify retained interval reconstructions and their exported raw FSCs and dose manifest.
    module subroutine run_all_fractionate_model_lib_tests()
        use simple_test_flex_phantom_fixture, only: create_flex_pca_phantom_fixture
        type(string) :: cwd, root, truth_a, truth_b, truth_mean, truth_diff, oritab, stack
        integer      :: nfail0
        nfail0 = tests_failed
        call enter_fixture('fraction_dose_export', cwd, root)
        call create_flex_pca_phantom_fixture(root, 1, truth_a, truth_b, truth_mean, truth_diff, oritab, stack, nptcls=RECON_NPTCLS)
        call check_fraction_dose_export(root, 'valid', stack, oritab, .true., .false.)
        call check_fraction_dose_export(root, 'missing_dose', stack, oritab, .false., .false.)
        call check_fraction_dose_export(root, 'changed_state', stack, oritab, .true., .true.)
        call simple_chdir(root)
        CWD_GLOB = root%to_char()
        call leave_fixture(cwd, root, nfail0)
        CWD_GLOB = cwd%to_char()
    end subroutine run_all_fractionate_model_lib_tests

end submodule simple_fractionate_model_tester
