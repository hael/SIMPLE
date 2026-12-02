!@descr: module defining the user interfaces for highlevel test programs in the simple_test_exec suite
module simple_test_ui_highlevel
use simple_ui_modules
implicit none

type(category_descriptor), parameter :: UI_CATEGORY = category_descriptor('highlevel', 'High-level tests', 40)
type(ui_program),          target    :: mini_stream
type(ui_program),          target    :: simulated_workflow
type(ui_program),          target    :: simulate_particles
type(ui_program),          target    :: solve3D_addon
type(ui_program),          target    :: solve3D_addon_snapshots
type(ui_program),          target    :: cont_refine3D_1jxy
type(ui_program),          target    :: cont_refine3D_bench
type(ui_program),          target    :: pose_student
type(ui_program),          target    :: pose_student_bench
type(ui_program),          target    :: center_ptcls
type(ui_program),          target    :: class_student
type(ui_program),          target    :: particle_sieving_2
type(ui_program),          target    :: polar_matching_bench
type(ui_program),          target    :: rec_insert_bench
type(ui_program),          target    :: pcg_accum_bench
type(ui_program),          target    :: multistate_workflows
type(ui_program),          target    :: state_fixture
type(ui_program),          target    :: pcg_recon
type(ui_program),          target    :: pcg_precond_bench
type(ui_program),          target    :: pcg_frac_update
type(ui_program),          target    :: rec3D_backends
type(ui_program),          target    :: single_atoms_stats
type(ui_program),          target    :: species_discovery
type(ui_program),          target    :: single_workflow
type(ui_program),          target    :: stream_preproc
type(ui_program),          target    :: stream_chains
type(ui_program),          target    :: flex_pca_blobs
type(ui_program),          target    :: write_state_weights_labels
type(ui_program),          target    :: write_state_weights_mixed
type(ui_program),          target    :: nightly
type(ui_program),          target    :: profile
type(ui_program),          target    :: identity

contains

    subroutine construct_test_highlevel_programs( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call new_mini_stream(tsttab)
        call new_simulate_particles(tsttab)
        call new_solve3D_addon(tsttab)
        call new_solve3D_addon_snapshots(tsttab)
        call new_cont_refine3D_1jxy(tsttab)
        call new_cont_refine3D_bench(tsttab)
        call new_pose_student(tsttab)
        call new_pose_student_bench(tsttab)
        call new_center_ptcls(tsttab)
        call new_class_student(tsttab)
        call new_particle_sieving_2(tsttab)
        call new_polar_matching_bench(tsttab)
        call new_rec_insert_bench(tsttab)
        call new_pcg_accum_bench(tsttab)
        call new_multistate_workflows(tsttab)
        call new_state_fixture(tsttab)
        call new_simulated_workflow(tsttab)
        call new_pcg_recon(tsttab)
        call new_pcg_precond_bench(tsttab)
        call new_pcg_frac_update(tsttab)
        call new_rec3D_backends(tsttab)
        call new_single_atoms_stats(tsttab)
        call new_species_discovery(tsttab)
        call new_single_workflow(tsttab)
        call new_stream_preproc(tsttab)
        call new_stream_chains(tsttab)
        call new_flex_pca_blobs(tsttab)
        call new_write_state_weights(tsttab)
        call new_nightly(tsttab)
        call new_profile(tsttab)
        call new_identity(tsttab)
    end subroutine construct_test_highlevel_programs

    subroutine print_test_highlevel_programs( logfhandle)
        integer, intent(in) :: logfhandle
        write(logfhandle,'(A)') format_str('High-level tests:', C_UNDERLINED)
        write(logfhandle,'(A)') mini_stream%name%to_char()
        write(logfhandle,'(A)') simulate_particles%name%to_char()
        write(logfhandle,'(A)') solve3D_addon%name%to_char()
        write(logfhandle,'(A)') solve3D_addon_snapshots%name%to_char()
        write(logfhandle,'(A)') cont_refine3D_1jxy%name%to_char()
        write(logfhandle,'(A)') cont_refine3D_bench%name%to_char()
        write(logfhandle,'(A)') pose_student%name%to_char()
        write(logfhandle,'(A)') pose_student_bench%name%to_char()
        write(logfhandle,'(A)') center_ptcls%name%to_char()
        write(logfhandle,'(A)') class_student%name%to_char()
        write(logfhandle,'(A)') particle_sieving_2%name%to_char()
        write(logfhandle,'(A)') polar_matching_bench%name%to_char()
        write(logfhandle,'(A)') rec_insert_bench%name%to_char()
        write(logfhandle,'(A)') pcg_accum_bench%name%to_char()
        write(logfhandle,'(A)') multistate_workflows%name%to_char()
        write(logfhandle,'(A)') state_fixture%name%to_char()
        write(logfhandle,'(A)') simulated_workflow%name%to_char()
        write(logfhandle,'(A)') pcg_recon%name%to_char()
        write(logfhandle,'(A)') pcg_precond_bench%name%to_char()
        write(logfhandle,'(A)') pcg_frac_update%name%to_char()
        write(logfhandle,'(A)') rec3D_backends%name%to_char()
        write(logfhandle,'(A)') single_atoms_stats%name%to_char()
        write(logfhandle,'(A)') species_discovery%name%to_char()
        write(logfhandle,'(A)') single_workflow%name%to_char()
        write(logfhandle,'(A)') stream_preproc%name%to_char()
        write(logfhandle,'(A)') stream_chains%name%to_char()
        write(logfhandle,'(A)') flex_pca_blobs%name%to_char()
        write(logfhandle,'(A)') write_state_weights_labels%name%to_char()
        write(logfhandle,'(A)') write_state_weights_mixed%name%to_char()
        write(logfhandle,'(A)') nightly%name%to_char()
        write(logfhandle,'(A)') profile%name%to_char()
        write(logfhandle,'(A)') identity%name%to_char()
        write(logfhandle,'(A)') ''
    end subroutine print_test_highlevel_programs

    subroutine new_mini_stream( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call mini_stream%new(&
        &'mini_stream',&                       ! name
        &'validate mini-stream with the embedded 6VXX and 1JXY systems',&
        &'runs molecular 6VXX and 1JXY suites and validates CTF recovery, picking, extraction, '//&
        &'solve2D class averages, and shape ranking',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Mini Stream Validation')                                   ! requires sp_project
        ! INPUT PARAMETER SPECIFICATIONS
        call mini_stream%add_input(UI_PARM, 'suite', 'str', 'Run one molecular suite', &
            &'Choose 6vxx or 1jxy for a focused run; use list to print the accepted names', &
            &'', .false., '')
        ! image input/output
        !call mini_stream%add_input(UI_IO, )
        ! parameter input/output
        !call mini_stream%add_input(UI_IMG, )
        ! <no additional inputs>
        !call mini_stream%add_input(UI_PARM, )
        ! search controls
        !call mini_stream%add_input(UI_SRCH, )
        ! filter controls
        !call mini_stream%add_input(UI_FILT, )
        ! mask controls
        !call mini_stream%add_input(UI_MASK, )
        ! computer controls
        !call mini_stream%add_input(UI_COMP, )
        ! add to ui_hash
        call add_ui_program('mini_stream', mini_stream, tsttab, UI_CATEGORY)
    end subroutine new_mini_stream

    subroutine new_simulate_particles( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call simulate_particles%new(&
        &'simulate_particles',&                     ! name
        &'quantitatively validate particle simulation from embedded 6VXX',&
        &'checks volume and stack metadata, every image variance, orientation diversity, shifts, '//&
        &'and CTF parameter bounds against deterministic inputs; a mixture of three states with given '//&
        &'populations (exact counts, each image from its own state''s volume); and the multi-state test '//&
        &'fixture in its families and modes, its cache and the point groups of its truths',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Particle Simulation Validation')                                   ! requires sp_project
        ! add to ui_hash
        call add_ui_program('simulate_particles', simulate_particles, tsttab, UI_CATEGORY)
    end subroutine new_simulate_particles

    subroutine new_solve3D_addon( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call solve3D_addon%new(&
        &'solve3D_addon',&                          ! name
        &'validate solve3D_addon end to end on simulated particles',&
        &'solve3D on a seeded subset of simulated particles of a symmetry-broken 6VXX map, then '//&
        &'solve3D_addon on all of them, checked against the simulation truth (poses, map) and the base run',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='solve3D Add-On Validation')                                   ! requires sp_project
        ! add to ui_hash
        call add_ui_program('solve3D_addon', solve3D_addon, tsttab, UI_CATEGORY)
    end subroutine new_solve3D_addon

    subroutine new_solve3D_addon_snapshots( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call solve3D_addon_snapshots%new(&
        &'solve3D_addon_snapshots',&
        &'generate cumulative projects for solve3D_addon stream tests',&
        &'splits all input particle images into append-only physical stacks and writes snapshot1.simple through snapshotN.simple',&
        &'simple_test_exec',&
        &.true., display_name='solve3D Add-On Snapshots')
        call solve3D_addon_snapshots%add_input(UI_PARM, 'nptcls_base', 'num', 'Base particle count', &
            &'Particles in snapshot1 and the parent solve3D run', 'particles', .true., 0.)
        call solve3D_addon_snapshots%add_input(UI_PARM, 'nsnapshots', 'num', 'Snapshot count', &
            &'Number of cumulative projects, including the base project', 'projects', .true., 0.)
        call add_ui_program('solve3D_addon_snapshots', solve3D_addon_snapshots, tsttab, UI_CATEGORY)
    end subroutine new_solve3D_addon_snapshots

    subroutine new_cont_refine3D_1jxy( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call cont_refine3D_1jxy%new(&
        &'cont_refine3D_1jxy',&                     ! name
        &'validate continuous Cartesian pose refinement end to end on simulated 1JYX particles',&
        &'refine3D refine=cont (euclid, cc, distributed) and refine3D_local on 1 000 simulated 1JYX '//&
        &'particles from poses perturbed by 15 degrees and 2 pixels, and as the continuation of a polar refine3D_auto, '//&
        &'checked against the simulation truth',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Continuous Refinement Validation')                                   ! requires sp_project
        call cont_refine3D_1jxy%add_input(UI_PARM, 'suite', 'str', 'Run one integration case', &
            &'all (default) runs the complete gate; nu_handoff runs only verified NU-bundle continuation', '', .false., '')
        ! add to ui_hash
        call add_ui_program('cont_refine3D_1jxy', cont_refine3D_1jxy, tsttab, UI_CATEGORY)
    end subroutine new_cont_refine3D_1jxy

    subroutine new_pose_student( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call pose_student%new(&
        &'pose_student',&                           ! name
        &'validate the pose student''s split-half protocol in miniature on simulated blob-phantom particles',&
        &'learn_pose_student on the training half of 2 000 simulated blob-phantom particles against the truth map, '//&
        &'predict_poses on the blank test half, refine3D refine=prob_neigh prob_neigh_mode=geom from the students'' '//&
        &'cones and the coarse cells, the half reconstructed: the route''s and the fold''s contracts, the fallback '//&
        &'identical to a search without student records, the reads against the truth reported',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Pose Student Validation')                                           ! requires sp_project
        call add_ui_program('pose_student', pose_student, tsttab, UI_CATEGORY)
    end subroutine new_pose_student

    subroutine new_center_ptcls( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call center_ptcls%new(&
        &'center_ptcls',&                           ! name
        &'validate center_ptcls in miniature on simulated beta-galactosidase particles with planted shifts',&
        &'center_ptcls on 2 000 simulated beta-galactosidase particles whose project holds no shift: every particle '//&
        &'centred in both fields with a width, nothing else changed, every shift within the disk, the centring '//&
        &'better than the planted error; the residual against the planted shifts reported',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Particle Centring Validation')                                    ! requires sp_project
        call add_ui_program('center_ptcls', center_ptcls, tsttab, UI_CATEGORY)
    end subroutine new_center_ptcls

    subroutine new_class_student( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call class_student%new(&
        &'class_student',&                          ! name
        &'validate the class student in miniature on simulated beta-galactosidase particles',&
        &'validate_class_student on 2 000 simulated beta-galactosidase particles: a solve2D teacher on half, the '//&
        &'student trained on it, center_ptcls on all, the unseen half predicted and searched densely; the model reads '//&
        &'back, every unseen particle carries a prediction, the student agrees with the dense pass above chance; the '//&
        &'reads reported',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Class Student Validation')                                        ! requires sp_project
        call add_ui_program('class_student', class_student, tsttab, UI_CATEGORY)
    end subroutine new_class_student

    subroutine new_particle_sieving_2( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call particle_sieving_2%new(&
        &'particle_sieving_2_mini',&                ! name
        &'particle_sieving_2 in miniature on simulated beta-galactosidase particles in 20 stacks',&
        &'particle_sieving_2 on 2 000 simulated beta-galactosidase particles cut into 20 stacks: a seed of five, '//&
        &'batches of 300, a greedy round every two batches, the CNN fixture at a frozen threshold; the batches, the '//&
        &'rounds and the accepted particles gated, the junk classes per round reported; the run directory kept',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Particle Sieving 2 Validation')                                  ! requires sp_project
        call add_ui_program('particle_sieving_2_mini', particle_sieving_2, tsttab, UI_CATEGORY)
    end subroutine new_particle_sieving_2

    subroutine new_pose_student_bench( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call pose_student_bench%new(&
        &'pose_student_bench',&                     ! name
        &'benchmark the pose student''s HHCNN kernels on synthetic tensors',&
        &'Per ring count (12, 18, 25, 37 rings of a 160-angle half ring) and width (16, 32, 64): the forward pass '//&
        &'split into the blocks and the readout, the backward pass, a training step of 256 samples at one thread '//&
        &'and at the team, the team''s prediction throughput and the training step''s identity across threads; '//&
        &'then the operation counts from the shapes, the arithmetic rates of the blocks'' products, the readout''s '//&
        &'class products and rotation scores, the passes and the steps, and the step''s chunks against the team. '//&
        &'A measurement with no thresholds and no CTest entry: rows to BENCH/POSE_STUDENT_KERNELS_BENCH.txt '//&
        &'(doc/algorithms/pose_student.md)',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Pose Student Kernel Benchmark')                                     ! requires sp_project
        call pose_student_bench%add_input(UI_PARM, 'nspace', 'num', 'Directions', &
            &'Directions of the student grid; the classes are its mirror pairs', '# directions{1000}', .false., 1000.)
        call pose_student_bench%add_input(UI_COMP, nthr, required_override=.false.)
        call add_ui_program('pose_student_bench', pose_student_bench, tsttab, UI_CATEGORY)
    end subroutine new_pose_student_bench

    subroutine new_cont_refine3D_bench( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call cont_refine3D_bench%new(&
        &'cont_refine3D_bench',&                    ! name
        &'benchmark continuous Cartesian pose refinement on simulated 1JYX particles',&
        &'One refine3D refine=cont pass per regime and objective on simulated 1JYX particles at box 256, '//&
        &'against the reconstruction at the truth poses: '//&
        &'local (poses 2 degrees and 1 A from the truth, lp 3 A) and capture (15 degrees and 2.6 A, lp 8 A). '//&
        &'A measurement with no thresholds and no CTest entry: run directories, BENCH/ and the pose errors '//&
        &'(metrics.tsv) stay in ./cont_refine3D_bench '//&
        &'(doc/implementation_notes/completed/cont_lm_acceleration.md, section 6.3)',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Continuous Refinement Benchmark')                                ! requires sp_project
        call cont_refine3D_bench%add_input(UI_PARM, 'suite', 'str', 'Regime', &
            &'Run one regime: local or capture; list prints them. Default runs both', '', .false., '')
        call cont_refine3D_bench%add_input(UI_PARM, 'objfun', 'str', 'Objective', &
            &'Run one objective: euclid or cc. Default runs both', '', .false., '')
        call cont_refine3D_bench%add_input(UI_PARM, 'nptcls', 'num', 'Particles', &
            &'Number of simulated particles', '# particles{10000}', .false., 10000.)
        call cont_refine3D_bench%add_input(UI_PARM, 'snr', 'num', 'SNR', &
            &'Signal-to-noise ratio of the simulated particles; cryo-EM particles are 0.02 or better', &
            &'signal-to-noise ratio{0.05}', .false., 0.05)
        call cont_refine3D_bench%add_input(UI_COMP, nparts, required_override=.false.)
        call cont_refine3D_bench%add_input(UI_COMP, nthr, required_override=.false.)
        ! add to ui_hash
        call add_ui_program('cont_refine3D_bench', cont_refine3D_bench, tsttab, UI_CATEGORY)
    end subroutine new_cont_refine3D_bench

    subroutine new_polar_matching_bench( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call polar_matching_bench%new(&
        &'polar_matching_bench',&                   ! name
        &'benchmark the layouts of the dense probability table''s euclid scoring',&
        &'Synthetic references and CTF-weighted particles at production polar sizes (box 180 at 2.055 A, '//&
        &'crop 160, mask 270 A, lp 6 A), scored as the dense probability table scores them, per layout, '//&
        &'case (1000 and 2500 directions; 1, 2 and 4 states) and team (1, 5 and nthr threads). '//&
        &'A measurement with no thresholds and no CTest entry: rows are appended to ./polar_matching_bench.tsv '//&
        &'(./polar_matching_check.tsv for suite=check) '//&
        &'(doc/implementation_notes/completed/polar_matching_layout_bench.md)',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Polar Matching Benchmark')                                       ! requires sp_project
        call polar_matching_bench%add_input(UI_PARM, 'suite', 'str', 'Layout', &
            &'Run one layout (per_pair, replica, blocked, states_inner, matrix, matrix_t, block_prod: production''s '//&
            &'block kernel, per_pair_cc), the dense table''s shift search (shsrch: 4 references per particle, the '//&
            &'alternating L-BFGS-B search from each pair''s best rotation; per-search records to '//&
            &'./polar_matching_shsrch_t<nthr>.bin for comparing builds), the identity '//&
            &'checks of the layouts (check) or of the production kernels (identity, 32 particles unless nptcls is '//&
            &'given, one-thread results written to ./polar_kernel_identity_*.bin), or the frozen-input harness of '//&
            &'the probabilistic routes (fills: each route''s batch pipeline, the fill, selection and extras, in parts at '//&
            &'one thread against the full team, batches of a third and three parts, 200 directions, 1 and 2 states '//&
            &'and 64 particles unless given; rows to ./polar_fill_identity.tsv), or the neighbourhood route (neigh: '//&
            &'the state and geom candidates at 5000 directions, C1 and D2, 1 and 2 states unless given, nthr x 50 '//&
            &'particles unless given, scored per pair and by the block kernel''s paths at nthr and one thread; rows to '//&
            &'./polar_neigh_bench.tsv and ./polar_neigh_check.tsv), or the shift maps (shiftmap: the dense fill''s '//&
            &'window and screen maps, 16 candidates per particle, each map''s mode and physical width, at 2500 '//&
            &'directions and 4 states unless given; rows to ./polar_shiftmap_bench.tsv, one-thread results of 64 '//&
            &'particles to ./polar_shiftmap_identity_*.bin for comparing builds under fftw_plans=estimate); list '//&
            &'prints them. Default times all euclid layouts', '', .false., '')
        call polar_matching_bench%add_input(UI_PARM, 'nspace', 'num', 'Directions', &
            &'Run one number of projection directions. Default runs 1000 and 2500', '', .false., 0.)
        call polar_matching_bench%add_input(UI_PARM, 'nstates', 'num', 'States', &
            &'Run one number of states. Default runs 1, 2 and 4', '', .false., 0.)
        call polar_matching_bench%add_input(UI_PARM, 'nptcls', 'num', 'Particles', &
            &'Particles per measurement (at most 200 at one thread)', '# particles{2000}', .false., 2000.)
        call polar_matching_bench%add_input(UI_PARM, 'fftw_plans', 'str', 'FFTW planner', &
            &'FFTW plans of block_prod and shiftmap(measure|estimate){measure}: measure as production; estimate '//&
            &'gives reproducible output and the identity files for comparing builds', '', .false., '')
        call polar_matching_bench%add_input(UI_COMP, nthr, required_override=.false.)
        ! add to ui_hash
        call add_ui_program('polar_matching_bench', polar_matching_bench, tsttab, UI_CATEGORY)
    end subroutine new_polar_matching_bench

    subroutine new_rec_insert_bench( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call rec_insert_bench%new(&
        &'rec_insert_bench',&                       ! name
        &'time the gridding reconstructor''s plane insertion per team',&
        &'Synthetic planes (random numerator, positive density, one weight per plane, fixed seed) of one orientation '//&
        &'fixture inserted into the expanded lattice by three arms alternating within each round: the per-plane loop '//&
        &'(insert_plane_oversamp), the batch entry with the whole batch (insert_planes_batch, its slab count and axis '//&
        &'reported) and the batch entry once per plane; per fixture, box and point group, at the team nthr: a warm '//&
        &'round, then niter timed rounds; each round''s bytes are compared word for word with the per-plane loop at one '//&
        &'thread. Pin the team with taskset. A measurement with no '//&
        &'thresholds and no CTest entry: rows are appended to ./rec_insert_bench.tsv '//&
        &'(doc/implementation_notes/completed/batch_threaded_plane_insertion.md)',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Plane Insertion Benchmark')                                      ! requires sp_project
        call rec_insert_bench%add_input(UI_PARM, 'suite', 'str', 'Orientation fixture', &
            &'Run one fixture of plane normals: uniform (uniformly random), top (within 10 degrees of the third lattice '//&
            &'axis), side (within 10 degrees of the plane across it), tilt (a single-axis series from -60 to 60 degrees) '//&
            &'or cube (three clusters within 10 degrees of the lattice axes); list prints them. Default runs all five', &
            &'', .false., '')
        call rec_insert_bench%add_input(UI_PARM, 'box', 'num', 'Box', &
            &'Run one box (even, at least 16). Default runs 96, 160 and 256', 'pixels', .false., 0.)
        call rec_insert_bench%add_input(UI_PARM, 'pgrp', 'str', 'Point group', &
            &'Run one point group. Default runs c1, c4 and d2', '', .false., '')
        call rec_insert_bench%add_input(UI_PARM, 'nptcls', 'num', 'Planes', &
            &'Planes per batch', '# planes{500}', .false., 500.)
        call rec_insert_bench%add_input(UI_PARM, 'niter', 'num', 'Timed rounds', &
            &'Timed rounds after the warm one; the median, minimum and maximum are written', &
            &'# rounds{7; 3 at one thread}', .false., 7.)
        call rec_insert_bench%add_input(UI_COMP, nthr, required_override=.false.)
        ! add to ui_hash
        call add_ui_program('rec_insert_bench', rec_insert_bench, tsttab, UI_CATEGORY)
    end subroutine new_rec_insert_bench

    subroutine new_pcg_accum_bench( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call pcg_accum_bench%new(&
        &'pcg_accum_bench',&                        ! name
        &'time the PCG reconstructor''s batch accumulation per team',&
        &'Synthetic planes (random complex values, one weight per plane, a noise spectrum, one CTF, random shifts, '//&
        &'fixed seed) of one orientation fixture accumulated into the PCG reconstructor''s right-hand side and '//&
        &'density by accumulate_batch, two arms alternating within each round: the per-particle loop (plane) and the '//&
        &'batch walk by its rule (batch, its range count and lattice index reported); per fixture, box and point '//&
        &'group, at the team nthr: a warm round, then niter timed rounds; each round''s bytes are compared word for '//&
        &'word with the first arm at one thread. Pin the team with taskset. A measurement with no thresholds and no '//&
        &'CTest entry: rows are appended to ./pcg_accum_bench.tsv in rec_insert_bench''s columns '//&
        &'(doc/implementation_notes/completed/pcg_batch_accumulation.md)',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='PCG Accumulation Benchmark')                                     ! requires sp_project
        call pcg_accum_bench%add_input(UI_PARM, 'suite', 'str', 'Orientation fixture', &
            &'Run one fixture of plane normals: uniform (uniformly random), top (within 10 degrees of the third lattice '//&
            &'axis), side (within 10 degrees of the plane across it), tilt (a single-axis series from -60 to 60 degrees) '//&
            &'or cube (three clusters within 10 degrees of the lattice axes); list prints them. Default runs all five', &
            &'', .false., '')
        call pcg_accum_bench%add_input(UI_PARM, 'box', 'num', 'Box', &
            &'Run one box (even, at least 16). Default runs 96, 160 and 256', 'pixels', .false., 0.)
        call pcg_accum_bench%add_input(UI_PARM, 'pgrp', 'str', 'Point group', &
            &'Run one point group. Default runs c1, c4 and d2', '', .false., '')
        call pcg_accum_bench%add_input(UI_PARM, 'nptcls', 'num', 'Planes', &
            &'Planes per batch', '# planes{500}', .false., 500.)
        call pcg_accum_bench%add_input(UI_PARM, 'niter', 'num', 'Timed rounds', &
            &'Timed rounds after the warm one; the median, minimum and maximum are written', &
            &'# rounds{7; 3 at one thread}', .false., 7.)
        call pcg_accum_bench%add_input(UI_COMP, nthr, required_override=.false.)
        ! add to ui_hash
        call add_ui_program('pcg_accum_bench', pcg_accum_bench, tsttab, UI_CATEGORY)
    end subroutine new_pcg_accum_bench

    subroutine new_multistate_workflows( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call multistate_workflows%new(&
        &'multistate_workflows',&                   ! name
        &'validate multi-state solve3D and refine3D_states against known beta-galactosidase states',&
        &'On 3 000 simulated particles of the tetramer, the tetramer less a chain and a dimer of '//&
        &'beta-galactosidase (populations 50, 30 and 20 %): solve3D_cavgs then solve3D cavg_ini_ext=yes on the '//&
        &'class averages of an oracle 2D classification, solve3D from the particles, and refine3D_states '//&
        &'from a single-state solution; the state labels, the maps (docked in both hands) and the poses '//&
        &'checked against the simulation truth, with shuffled-label and duplicated-maps controls; the solve3D '//&
        &'route from the particles is held to floors, the other two are robustness profiles',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Multi-State Workflow Validation')                              ! requires sp_project
        call multistate_workflows%add_input(UI_PARM, 'suite', 'str', 'Sub-suite', &
            &'Run one workflow: cavgs, shc or states; <workflow>_identical runs it on identical states (a control), '//&
            &'hard_<workflow> on the conformational states (a robustness profile); list prints them. '//&
            &'Default (the CTest entry) runs shc, the route held to floors', '', .false., '')
        call multistate_workflows%add_input(UI_COMP, nthr, required_override=.false.)
        ! add to ui_hash
        call add_ui_program('multistate_workflows', multistate_workflows, tsttab, UI_CATEGORY)
    end subroutine new_multistate_workflows

    subroutine new_state_fixture( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call state_fixture%new(&
        &'state_fixture',&                          ! name
        &'validate the multi-state test fixture: its modes, its cache and the point groups of its truths',&
        &'The blob family in its search, known-pose and exact-view modes, each built twice (the second from the '//&
        &'cache), with exact state counts and the project each mode promises; the compositional and '//&
        &'conformational beta-galactosidase states, each truth holding its declared point group and not the next '//&
        &'larger one',&
        &'simple_test_exec',&                       ! executable
        &.false., display_name='Multi-State Fixture Validation')                               ! requires sp_project
        call state_fixture%add_input(UI_COMP, nthr, required_override=.false.)
        ! add to ui_hash
        call add_ui_program('state_fixture', state_fixture, tsttab, UI_CATEGORY)
    end subroutine new_state_fixture

    subroutine new_simulated_workflow( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call simulated_workflow%new(&
        &'simulated_workflow',&                          ! name
        &'validate simulated workflows for embedded 6VXX and 1JXY systems',&
        &'runs one molecular suite through preprocessing and initial-model reconstruction, then validates map quality and profiles pose recovery; '//&
        &'1jxy uses a two-orbit D2-preserving fiducial reference and repeats solve3D over two worker processes from the same input and seed',&
        &'simple_test_exec',&                            ! executable
        &.false., display_name='Simulated Workflow Validation')                                        ! requires sp_project
        ! INPUT PARAMETER SPECIFICATIONS
        ! image input/output
        !call simulated_workflow%add_input(UI_IO, )
        ! parameter input/output
        call simulated_workflow%add_input(UI_PARM, 'suite', 'multi', 'Molecular suite', &
            &'The simulated system: 6vxx (SARS-CoV-2 spike, c3) or 1jxy (beta-galactosidase, d2); '//&
            &'refinement_loop isolates shifts and orientations in iterative polar refinement; '//&
            &'list prints the accepted names(6vxx|1jxy|refinement_loop|list)', '', .true., '', &
            &choices=ui_choices([character(len=15) :: '6vxx', '1jxy', 'refinement_loop', 'list']))
        call simulated_workflow%add_input(UI_PARM, 'picker', 'multi', 'Picker under test', &
            &'Particle picker used by the simulated workflow(segdiam|new){segdiam}','', .false., 'segdiam', &
        &choices=ui_choices([character(len=7) :: 'segdiam', 'new']), preserve_default=.true.)
        ! <no additional inputs>
        !call simulated_workflow%add_input(UI_PARM, )
        ! search controls
        !call simulated_workflow%add_input(UI_SRCH, )
        ! filter controls
        !call simulated_workflow%add_input(UI_FILT, )
        ! mask controls
        !call simulated_workflow%add_input(UI_MASK, )
        ! computer controls
        !call simulated_workflow%add_input(UI_COMP, nthr)
        ! add to ui_hash
        call add_ui_program('simulated_workflow', simulated_workflow, tsttab, UI_CATEGORY)
    end subroutine new_simulated_workflow

    subroutine new_pcg_recon( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call pcg_recon%new(&
        &'pcg_recon',&                               ! name
        &'PCG reconstruction operator and solver validation',&
        &'Single in-memory gate for the PCG reconstruction path, against a deterministic '//&
        &'asymmetric phantom and no project, deapodized as shipped. Twelve fail-fast stages in increasing '//&
        &'cost: operator symmetry and positive-definiteness, phantom recovery from envelope-free sections, '//&
        &'kernel against matrix-free operator, kernel invariants and preconditioner, streaming and raw '//&
        &'reduction, deapodization, symmetry replication, relative lambda, cropped accumulators, ML prior, '//&
        &'cropped observations and support semantics (doc/policies/3D/reconstruct3D_pcg_policy.md, section 9).',&
        &'simple_test_exec',&                        ! executable
        &.false., display_name='PCG Reconstruction Validation')                                    ! requires sp_project
        ! add to ui_hash
        call add_ui_program('pcg_recon', pcg_recon, tsttab, UI_CATEGORY)
    end subroutine new_pcg_recon

    subroutine new_pcg_precond_bench( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        ! PROGRAM SPECIFICATION
        call pcg_precond_bench%new(&
        &'pcg_precond_bench',&                       ! name
        &'benchmark the PCG preconditioner: iterates, residuals and seconds per system',&
        &'Solves PCG reconstruction systems through the production calls (raw accumulation, kernel operator, '//&
        &'sphere support) with 2 iterations, the production budget, and 5 from zero; the PCG overfits from about '//&
        &'ten iterations, so no longer solve is run. Per system and iteration count: the solve''s seconds, the '//&
        &'engine''s relative residual and preconditioned residual, the true relative residual, the distance to the '//&
        &'synthetic system''s truth and the seconds of one preconditioner application; each iterate is written as '//&
        &'<system>_it<k>.mrc and each synthetic system''s truth as <system>_truth.mrc. '//&
        &'A measurement with no thresholds and no CTest entry: rows are appended to ./pcg_precond_bench.tsv, the '//&
        &'half pairs'' FSC to ./pcg_precond_fsc.tsv and the comparisons to ./pcg_precond_compare.tsv '//&
        &'(doc/implementation_notes/planned/float32_kernels_and_pcg_precond.md, decision 9)',&
        &'simple_test_exec',&                        ! executable
        &.false., display_name='PCG Preconditioner Benchmark')                                     ! requires sp_project
        call pcg_precond_bench%add_input(UI_PARM, 'suite', 'str', 'Suite', &
            &'control: a fully covered set at box 32 (4 x box plane normals on a golden-angle spiral over the '//&
            &'hemisphere, two Gaussian blobs, CTF, no noise); systems: dense, preferred-orientation and single-axis '//&
            &'tilt view sets of an atomic phantom with CTF and noise, two halves each, at box (each set''s raw '//&
            &'accumulator written and listed in ./pcg_precond_systems.txt); raw: the sets listed in fname (one per '//&
            &'line: label, support radius in pixels, its raw accumulator files in part order); compare: each '//&
            &'iterate in dir1 against dir2''s volume of the same name (another build''s iterate at the same count) '//&
            &'or, without one, its system''s truth in dir2; list prints them. '//&
            &'Default control', '', .false., '')
        call pcg_precond_bench%add_input(UI_PARM, 'box', 'num', 'Box', &
            &'Box of suite=systems in pixels. Default 32', '', .false., 0.)
        call pcg_precond_bench%add_input(UI_PARM, 'fftw_plans', 'str', 'FFTW planner', &
            &'FFTW plans of the operator(estimate|measure){estimate}: estimate as a seeded run, reproducible for '//&
            &'comparing builds; measure as a run without SIMPLE_SEED', '', .false., '')
        call pcg_precond_bench%add_input(UI_PARM, 'fname', 'file', 'Raw sets', &
            &'The list of raw accumulator sets of suite=raw', 'e.g. pcg_precond_systems.txt', .false., '')
        call pcg_precond_bench%add_input(UI_PARM, 'dir1', 'dir', 'Iterates', &
            &'The directory whose iterates suite=compare measures', 'directory', .false., '')
        call pcg_precond_bench%add_input(UI_PARM, 'dir2', 'dir', 'Reference', &
            &'The directory holding the reference volumes of suite=compare', 'directory', .false., '')
        call pcg_precond_bench%add_input(UI_COMP, nthr, required_override=.false.)
        ! add to ui_hash
        call add_ui_program('pcg_precond_bench', pcg_precond_bench, tsttab, UI_CATEGORY)
    end subroutine new_pcg_precond_bench

    subroutine new_pcg_frac_update( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call pcg_frac_update%new(&
        &'pcg_frac_update',&
        &'Project-backed PCG fractional-update validation',&
        &'Uses reconstruct3D inputs (projfile=, or without it a project of known inputs the multi-state '//&
        &'test fixture builds: 600 blob particles at their true poses, objfun=cc) and internally partitions '//&
        &'every populated state/half into two '//&
        &'deterministic complementary subsets. Validates raw (B,D) additivity, u/f continuation '//&
        &'weighting, full-mass ensemble preservation, and continuation artifact replay.',&
        &'simple_test_exec',&
        &.false., display_name='PCG Fractional Update Validation')
        call pcg_frac_update%add_input(UI_PARM, 'box_crop', 'num', 'Reconstruction box', &
        &'Even Fourier-cropped reconstruction box; native project geometry remains authoritative', &
        &'pixels{native box}', .false., 0.0)
        call pcg_frac_update%add_input(UI_SRCH, trs)
        call pcg_frac_update%add_input(UI_SRCH, pgrp, required_override=.false.)
        call pcg_frac_update%add_input(UI_SRCH, objfun)
        call pcg_frac_update%add_input(UI_FILT, ml_reg)
        call pcg_frac_update%add_input(UI_FILT, 'postprocess', 'binary', 'Postprocess final map', &
        &'Accepted for reconstruct3D command compatibility; no production maps are written by this test', &
        &'', .false., 'no', choices=ui_choices([character(len=3) :: 'yes', 'no']))
        call pcg_frac_update%add_input(UI_FILT, 'maxits_pcg', 'num', 'PCG maximum iterations', &
        &'Iterations used for the continuation replay comparison', 'iterations{2}', .false., 2.)
        call pcg_frac_update%add_input(UI_FILT, 'rtol', 'num', 'PCG relative residual tolerance', &
        &'Tolerance used for the continuation replay comparison', 'tolerance{0}', .false., 0.0)
        call pcg_frac_update%add_input(UI_MASK, mskdiam, required_override=.false.)
        call pcg_frac_update%add_input(UI_COMP, nparts, required_override=.false.)
        call pcg_frac_update%add_input(UI_COMP, nthr)
        call add_ui_program('pcg_frac_update', pcg_frac_update, tsttab, UI_CATEGORY)
    end subroutine new_pcg_frac_update


    subroutine new_rec3D_backends( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call rec3D_backends%new(&
        &'rec3D_backends',&
        &'Same-inputs gridding vs PCG reconstruction comparison',&
        &'Minimal invocation is projfile+pgrp+mskdiam+nthr: defaults to objfun=euclid ml_reg=yes '//&
        &'maxits_pcg=5 rtol=1e-3. '//&
        &'Reconstructs one fixed set of particles/orientations/sigma2 with reconstruct3D using the gridding '//&
        &'and the PCG backend, in a numbered execution directory named after the run settings (run it inside '//&
        &'a refine3D run directory; the sigma2 store is the project''s registered one; '//&
        &'mkdir=no runs in the current directory instead), and compares the merged maps: per-shell amplitude '//&
        &'ratio and FSC between '//&
        &'backends, and the radial real-space profile ratio that exposes a deapodization mismatch. Writes '//&
        &'recvol_stateXX_gridding.mrc and recvol_stateXX_pcg.mrc. Measurement only, no thresholds '//&
        &'(doc/implementation_notes/completed/drop_legacy_box_division.md, plan step 2).',&
        &'simple_test_exec',&
        &.true., display_name='Reconstruction Backend Comparison')
        call rec3D_backends%add_input(UI_PARM, 'box_crop', 'num', 'Reconstruction box', &
        &'Even Fourier-cropped reconstruction box; native project geometry remains authoritative', &
        &'pixels{native box}', .false., 0.0)
        call rec3D_backends%add_input(UI_SRCH, trs)
        call rec3D_backends%add_input(UI_SRCH, pgrp)
        call rec3D_backends%add_input(UI_SRCH, objfun)
        call rec3D_backends%add_input(UI_FILT, ml_reg)
        call rec3D_backends%add_input(UI_FILT, 'maxits_pcg', 'num', 'PCG maximum iterations', &
        &'PCG iterations for the comparison', 'iterations{5}', .false., 5.)
        call rec3D_backends%add_input(UI_FILT, 'rtol', 'num', 'PCG relative residual tolerance', &
        &'Tolerance for the comparison', 'tolerance{1e-3}', .false., 1.e-3)
        call rec3D_backends%add_input(UI_IMG, 'vol1', 'file', 'Ground-truth volume', &
        &'Known volume the particles were simulated from; enables the radial recon/truth table', &
        &'e.g. truth.mrc', .false., '')
        call rec3D_backends%add_input(UI_FILT, 'lp', 'num', 'Low-pass limit for the truth comparison', &
        &'Applied identically to the truth and both reconstructions before the radial comparison', &
        &'Angstroms{0}', .false., 0.0)
        call rec3D_backends%add_input(UI_MASK, mskdiam)
        call rec3D_backends%add_input(UI_COMP, nthr)
        call add_ui_program('rec3D_backends', rec3D_backends, tsttab, UI_CATEGORY)
    end subroutine new_rec3D_backends

    subroutine new_single_atoms_stats( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call single_atoms_stats%new(&
        &'single_atoms_stats',&
        &'SINGLE nanoparticle atom statistics',&
        &'validates species-free atom detection, the products of the atomic density model and the statistics of atoms_stats with the element against a simulated nanoparticle',&
        &'simple_test_exec',&
        &.false., display_name='SINGLE Atom Statistics Test')
        call single_atoms_stats%add_input(UI_PARM, 'smpd', 'num', 'Sampling distance', &
        &'Distance between neighbouring pixels in Angstroms', 'pixel size in Angstroms{0.358}', .false., 0.358)
        call single_atoms_stats%add_input(UI_FILT, 'element', 'str', 'Atom element name: Au, Pt etc.', &
        &'Atom element name: Au, Pt etc.', 'atom composition{Pt}', .false., 'Pt')
        call add_ui_program('single_atoms_stats', single_atoms_stats, tsttab, UI_CATEGORY)
    end subroutine new_single_atoms_stats

    subroutine new_species_discovery( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call species_discovery%new(&
        &'species_discovery',&
        &'species discovery in atom detection',&
        &'validates detect_atoms and then detect_atomic_species (the residual recovery of weak atoms, the species list and the class call) on Pt, Pt/Ni and Pt/Al nanoparticles rendered with element kernels and surface B factors, and the atomic density model of detect_atoms on a Pt particle rendered by the model',&
        &'simple_test_exec',&
        &.false., display_name='Species Discovery Test')
        call species_discovery%add_input(UI_COMP, nthr)
        call add_ui_program('species_discovery', species_discovery, tsttab, UI_CATEGORY)
    end subroutine new_species_discovery

    subroutine new_single_workflow( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call single_workflow%new(&
        &'single_workflow',&
        &'validate SINGLE reconstruction for FCC Pt, FCC Pt/Ni and wurtzite CdSe',&
        &'runs focused Pt, random-site Pt/Ni and CdSeW nanoparticle suites and validates each final map against its known truth; fcc runs '//&
        &'trajectory_solve3D and checks that its gates lose at most 5% of the frames, '//&
        &'alloy and wurtzite run the stages by hand with the atomicity-prior refinement',&
        &'simple_test_exec',&
        &.false., display_name='SINGLE Workflow Validation')
        call single_workflow%add_input(UI_PARM, 'suite', 'multi', 'Nanoparticle suite', &
        &'The simulated nanoparticle: fcc (platinum), alloy (FCC with a random quarter Ni), or wurtzite (CdSe); '//&
        &'list prints the accepted names(fcc|alloy|wurtzite|list)', '', .true., '', &
        &choices=ui_choices([character(len=9) :: 'fcc', 'alloy', 'wurtzite', 'list']))
        call single_workflow%add_input(UI_PARM, 'smpd', 'num', 'Sampling distance', &
        &'Distance between neighbouring pixels in Angstroms', 'pixel size in Angstroms{0.358}', .false., 0.358)
        call add_ui_program('single_workflow', single_workflow, tsttab, UI_CATEGORY)
    end subroutine new_single_workflow

    subroutine new_stream_preproc( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call stream_preproc%new('stream_preproc', 'stream-preproc', &
            &'generates five synthetic movies and validates streaming motion-correction and CTF outputs', &
            &'simple_test_exec', .false., display_name='Stream Preprocessing Validation')
        call add_ui_program('stream_preproc', stream_preproc, tsttab, UI_CATEGORY)
    end subroutine new_stream_preproc

    subroutine new_stream_chains( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call stream_chains%new('stream_chains', 'stream-chains', &
            &'runs worker-backed sieve-to-3D and full p01-p07 movie stream chains and validates their state maps against truth', &
            &'simple_test_exec', .false., display_name='Stream Chain Validation')
        call stream_chains%add_input(UI_PARM, 'suite', 'str', 'Run one chain', &
            &'Choose sieve_to_3d or movies_to_3d for a focused run; list prints the accepted names', &
            &'chain name{sieve_to_3d|movies_to_3d|list}', .false., 'sieve_to_3d')
        call add_ui_program('stream_chains', stream_chains, tsttab, UI_CATEGORY)
    end subroutine new_stream_chains

    subroutine new_flex_pca_blobs( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call flex_pca_blobs%new(&
        &'flex_pca_blobs',&
        &'FLEX PCA shared/distributed workflow validation',&
        &'runs one deterministic two-state phantom through shared memory and two real local workers, '//&
        &'then checks each result against truth and records cross-mode agreement; then refines each '//&
        &'truth-matched state with refine3D_auto state=X, with the frozen FLEX weights and with the hard labels; '//&
        &'then runs cls_expansion and refine3D_states_cavgs on three beta-galactosidase states in exact views '//&
        &'and checks the class-average '//&
        &'states against truth',&
        &'simple_test_exec',&
        &.false., display_name='FLEX PCA Workflow Validation')
        call flex_pca_blobs%add_input(UI_COMP, nthr)
        call add_ui_program('flex_pca_blobs', flex_pca_blobs, tsttab, UI_CATEGORY)
    end subroutine new_flex_pca_blobs

    !> manual test tools (not registered with CTest): state weight sets for weighted reconstruct3D runs
    subroutine new_write_state_weights( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call write_state_weights_labels%new(&
        &'write_state_weights_labels',&
        &'state weight set equal to the hard labels',&
        &'publishes a 0/1 state weight set equal to the project''s hard state labels, for weighted '//&
        &'reconstruct3D comparisons against hard runs',&
        &'simple_test_exec',&
        &.true., display_name='Write Hard-Label State Weights')
        call write_state_weights_labels%add_input(UI_SRCH, nstates)
        call add_ui_program('write_state_weights_labels', write_state_weights_labels, tsttab, UI_CATEGORY)
        call write_state_weights_mixed%new(&
        &'write_state_weights_mixed',&
        &'fractional state weight set from the hard labels',&
        &'publishes a fractional state weight set: 0.7 on each particle''s labelled state and 0.3 spread over '//&
        &'the other states, for fractional reconstruct3D tests',&
        &'simple_test_exec',&
        &.true., display_name='Write Mixed State Weights')
        call write_state_weights_mixed%add_input(UI_SRCH, nstates)
        call add_ui_program('write_state_weights_mixed', write_state_weights_mixed, tsttab, UI_CATEGORY)
    end subroutine new_write_state_weights

    subroutine new_nightly( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call nightly%new(&
        &'nightly',&
        &'the whole high-level suite, packed by CPU reservation',&
        &'runs every correctness entry of the test registry once, each in its own directory under dir= as a child '//&
        &'process in its own session with its deadline, packed so that the peak CPU reservations of the running '//&
        &'entries stay within ncunits= cores; writes nightly_report.tsv (one row per entry and gate metric, with '//&
        &'outcome, wall time and peak CPU use) and fails if an entry or a gate failed',&
        &'simple_test_exec',&
        &.false., display_name='Nightly Test Suite')
        call nightly%add_input(UI_PARM, 'ncunits', 'num', 'Core budget', &
            &'Cores the running entries may reserve together{the processors of the machine}', '# cores', .false., 0.)
        call nightly%add_input(UI_PARM, 'dir', 'dir', 'Output directory', &
            &'Directory of the run{nightly_<date>_<time>}', 'directory', .false., '')
        call add_ui_program('nightly', nightly, tsttab, UI_CATEGORY)
    end subroutine new_nightly

    subroutine new_profile( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call profile%new(&
        &'profile',&
        &'robustness profile of high-level test entries over seeds and thread counts',&
        &'runs a registry entry (or all) at seed offsets 0 to nseeds-1 and each thread count of nthr=, as children '//&
        &'of the test dispatcher packed within ncunits= cores, and writes per entry and thread count the '//&
        &'distribution of every gate metric (runs, median, robust spread, worst, failure rate against its floor); '//&
        &'with dir1= and dir2= it compares two profile directories instead',&
        &'simple_test_exec',&
        &.false., display_name='Test Robustness Profile')
        call profile%add_input(UI_PARM, 'target', 'str', 'Registry entry', &
            &'The registry entries to profile, comma-separated, or all', 'entry', .false., '')
        call profile%add_input(UI_PARM, 'suite', 'str', 'Sub-suite', &
            &'Replaces the suite= of the entry', 'sub-suite', .false., '')
        call profile%add_input(UI_PARM, 'nseeds', 'num', 'Seed offsets', &
            &'Number of seed offsets, 0 to nseeds-1 (0 draws what CTest draws)', '# seeds', .false., 20.)
        call profile%add_input(UI_PARM, 'nthr', 'str', 'Thread counts', &
            &'Comma-separated OMP_NUM_THREADS settings{the entry''s CTest setting}', 'e.g. 1,8', .false., '')
        call profile%add_input(UI_PARM, 'ncunits', 'num', 'Core budget', &
            &'Cores the running executions may reserve together{the processors of the machine}', '# cores', .false., 0.)
        call profile%add_input(UI_PARM, 'dir', 'dir', 'Output directory', &
            &'Directory of the profile{profile_<date>_<time>}', 'directory', .false., '')
        call profile%add_input(UI_PARM, 'keep_outputs', 'binary', 'Keep the outputs', &
            &'Keep every execution''s outputs; no deletes them as it ends (run.log and metrics.tsv stay), and the disk '//&
            &'budget counts only the running executions', '', .false., 'yes', &
            &choices=ui_choices([character(len=3) :: 'yes', 'no']))
        call profile%add_input(UI_PARM, 'dir1', 'dir', 'First profile', &
            &'A profile directory to compare with dir2=', 'directory', .false., '')
        call profile%add_input(UI_PARM, 'dir2', 'dir', 'Second profile', &
            &'A profile directory to compare with dir1=', 'directory', .false., '')
        call add_ui_program('profile', profile, tsttab, UI_CATEGORY)
    end subroutine new_profile

    subroutine new_identity( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call identity%new(&
        &'identity',&
        &'byte identity of two run directories of a high-level entry',&
        &'compares the outputs the test registry declares for the entry in two run directories byte for byte, '//&
        &'ignoring the declared run-specific fields (the run identifier, path digests and checksum of '//&
        &'solve3D_manifest.txt and the paths of its artifacts, the layout digest of sigma2_state.bin; project '//&
        &'files by the records of their particle and class segments); writes identity_report.txt and fails on '//&
        &'any difference',&
        &'simple_test_exec',&
        &.false., display_name='Test Run Identity')
        call identity%add_input(UI_PARM, 'target', 'str', 'Registry entry', &
            &'The registry entry whose declared outputs are compared', 'entry', .true., '')
        call identity%add_input(UI_PARM, 'dir1', 'dir', 'First run directory', &
            &'The run directory of the first execution', 'directory', .true., '')
        call identity%add_input(UI_PARM, 'dir2', 'dir', 'Second run directory', &
            &'The run directory of the second execution', 'directory', .true., '')
        call add_ui_program('identity', identity, tsttab, UI_CATEGORY)
    end subroutine new_identity

end module simple_test_ui_highlevel
