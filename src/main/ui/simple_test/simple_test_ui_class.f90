!@descr: user interfaces of the unit-test suites: the fast gate (unit_<area>), its umbrella (units), the library suites (lib_<area>) and the platform-tier forked-process suite
module simple_test_ui_class
use simple_ui_modules
implicit none

type(category_descriptor), parameter :: UI_CATEGORY = category_descriptor('class', 'Unit tests', 10)
type(ui_program),          target    :: units
type(ui_program),          target    :: unit_core
type(ui_program),          target    :: unit_ori
type(ui_program),          target    :: unit_image
type(ui_program),          target    :: unit_numerics
type(ui_program),          target    :: unit_project
type(ui_program),          target    :: unit_motion
type(ui_program),          target    :: unit_ui
type(ui_program),          target    :: unit_ipc
type(ui_program),          target    :: unit_reconstruction
type(ui_program),          target    :: lib_reconstruction
type(ui_program),          target    :: unit_pftc_align2D3D
type(ui_program),          target    :: unit_cart_align3D
type(ui_program),          target    :: lib_cart_align3D
type(ui_program),          target    :: lib_polar_matching
type(ui_program),          target    :: unit_heterogeneity
type(ui_program),          target    :: unit_parallel
type(ui_program),          target    :: unit_single
type(ui_program),          target    :: lib_single
type(ui_program),          target    :: unit_stream
type(ui_program),          target    :: lib_stream
type(ui_program),          target    :: lib_heterogeneity
type(ui_program),          target    :: forked_process
type(ui_program),          target    :: gtk
type(ui_program),          target    :: gpu_route

contains

    subroutine construct_test_class_programs( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call new_units(tsttab)
        call new_unit_core(tsttab)
        call new_unit_ori(tsttab)
        call new_unit_image(tsttab)
        call new_unit_numerics(tsttab)
        call new_unit_project(tsttab)
        call new_unit_motion(tsttab)
        call new_unit_ui(tsttab)
        call new_unit_ipc(tsttab)
        call new_unit_reconstruction(tsttab)
        call new_lib_reconstruction(tsttab)
        call new_unit_pftc_align2D3D(tsttab)
        call new_unit_cart_align3D(tsttab)
        call new_lib_cart_align3D(tsttab)
        call new_lib_polar_matching(tsttab)
        call new_unit_heterogeneity(tsttab)
        call new_lib_heterogeneity(tsttab)
        call new_unit_parallel(tsttab)
        call new_unit_single(tsttab)
        call new_lib_single(tsttab)
        call new_unit_stream(tsttab)
        call new_lib_stream(tsttab)
        call new_forked_process(tsttab)
        call new_gtk(tsttab)
        call new_gpu_route(tsttab)
    end subroutine construct_test_class_programs

    subroutine new_units( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call units%new(&
            &'units',&
            &'every fast-gate unit suite in sequence',&
            &'runs all unit_<area> suites in one process; a developer convenience, the build gate runs the area suites separately',&
            &'simple_test_exec',&
            &.false., display_name='All Unit Suites')
        call add_ui_program('units', units, tsttab, UI_CATEGORY)
    end subroutine new_units

    subroutine new_unit_core( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_core%new(&
            &'unit_core',&
            &'unit tests: core containers, strings, file I/O and the command line',&
            &'is the fast-gate unit suite for core containers, strings, file I/O and the command line',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: Core')
        call unit_core%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (ansi_formatting, string, timer, syslib, fileio, epu_xml, stack_io, &
            &class_sample_io, character_hash, hash, value_reference_hash, linked_list, record_list, &
            &command_line, parameters)', '', .false., '')
        call add_ui_program('unit_core', unit_core, tsttab, UI_CATEGORY)
    end subroutine new_unit_core

    subroutine new_unit_ori( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_ori%new(&
            &'unit_ori',&
            &'unit tests: orientations',&
            &'is the fast-gate unit suite for orientations',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: Orientations')
        call unit_ori%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (orientation, orientation_collection, symmetry, euler_shift)', '', .false., '')
        call add_ui_program('unit_ori', unit_ori, tsttab, UI_CATEGORY)
    end subroutine new_unit_ori

    subroutine new_unit_image( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_image%new(&
            &'unit_image',&
            &'unit tests: images, Fourier transforms and B-spline smoothing',&
            &'is the fast-gate unit suite for images, Fourier transforms and B-spline smoothing',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: Images')
        call unit_image%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (image, mrc2jpeg, mrc_validate, image_header, fourier_iterator, b_spline_smoother, masks, nano_mask, volume_shape, binary_image, segmentation, ctf, image_serialisation, reference_picking_correlation, manual_picking)', '', .false., '')
        call add_ui_program('unit_image', unit_image, tsttab, UI_CATEGORY)
    end subroutine new_unit_image

    subroutine new_unit_numerics( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_numerics%new(&
            &'unit_numerics',&
            &'unit tests: numerics: variance, random draws, fitting, clustering',&
            &'is the fast-gate unit suite for numerics: variance, random draws, fitting, clustering',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: Numerics')
        call unit_numerics%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (online_variance, random_draws, affinity_propagation, hierarchical_clustering, k_means, k_center, gaussian_mixture, extreme_deconvolution, statistics, linear_algebra, math, kaiser_bessel_kernel, search_sort_locate, decay_schedules, cavg_quality_relations, cavg_quality_selection, cavg_quality_nano, quality_logistic, optimisers, nonlinear_conjugate_gradient, low_pass_stages, dose_series, dose_curve, shift_search, truth_metrics, polar_features, hhcnn, polar_student, class_student, class_student_alignment, pose_student, pose_student_alignment, student_strategy, cavg_cnn, cavg_cnn_input)', '', .false., '')
        call add_ui_program('unit_numerics', unit_numerics, tsttab, UI_CATEGORY)
    end subroutine new_unit_numerics

    subroutine new_unit_project( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_project%new(&
            &'unit_project',&
            &'unit tests: projects, STAR files, class compatibility, sieving',&
            &'is the fast-gate unit suite for projects, STAR files, class compatibility, sieving',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: Projects')
        call unit_project%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (star_file, star_project, star_stream_export, binoris, project_records, project_merge, class_compatibility, particle_sieve, particle_sieve2, micrograph_import, micrograph_selection, micrograph_subset, particle_subset, optics_groups, optics_maps, solve3d_manifest, project_superset, solve3d_addon_report, state_weight_set, class_candidates, cavgs_work_project, eo_partition, select2d_save)', '', .false., '')
        call add_ui_program('unit_project', unit_project, tsttab, UI_CATEGORY)
    end subroutine new_unit_project

    subroutine new_unit_motion( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_motion%new(&
            &'unit_motion',&
            &'unit tests: motion and particle extraction',&
            &'tests motion gain, saved-model geometry and particle extraction',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: Motion')
        call unit_motion%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (motion_gain, motion_alignment, motion_model, particle_extractor, fraction_dose_metadata)', '', .false., '')
        call add_ui_program('unit_motion', unit_motion, tsttab, UI_CATEGORY)
    end subroutine new_unit_motion

    subroutine new_unit_ui( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_ui%new(&
            &'unit_ui',&
            &'unit tests: the UI registry and GUI metadata',&
            &'is the fast-gate unit suite for the UI registry and GUI metadata',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: UI')
        call unit_ui%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (gui_metadata, gui_assembler, ui_hash, ui_visibility)', '', .false., '')
        call add_ui_program('unit_ui', unit_ui, tsttab, UI_CATEGORY)
    end subroutine new_unit_ui

    subroutine new_unit_ipc( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_ipc%new(&
            &'unit_ipc',&
            &'unit tests: localhost IPC: sockets, HTTP POST and persistent-worker messaging',&
            &'is the fast-gate unit suite for localhost IPC: sockets, HTTP POST, persistent-worker messaging, the stream pipes and the framing they share with the resident lanes',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: IPC')
        call unit_ipc%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (ipc_tcp_socket, http_post, persistent_worker_message, persistent_worker_server, stream_pipe, framed_pipe)', '', .false., '')
        call add_ui_program('unit_ipc', unit_ipc, tsttab, UI_CATEGORY)
    end subroutine new_unit_ipc

    subroutine new_unit_reconstruction( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_reconstruction%new(&
            &'unit_reconstruction',&
            &'unit tests: 3D reconstruction backends and observation noise',&
            &'is the fast-gate unit suite for 3D reconstruction: the rec3D backend selector, the Gaussian observation-noise contracts, the nonuniform filter competition, the PCG atomicity prior, the PCG lattice''s flat and curved plane gather and scatter, the wave field, the wave imaging, the multislice chain, the wave projector and the wave mode of simulate_particles',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: Reconstruction')
        call unit_reconstruction%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (rec3d_backend, observation_noise, class_average_carry_over, class_average_in_plane_entries, &
            &trailing_chain_identity, trailing_chain_store, refine3d_provenance, dose_series_manifest, frozen_accumulator, volume_pair_metrics, mask_metrics, symmetry_axis_candidates, fsc_phase_repeatability, iteration_fsc_correction, &
            &nonuniform_filtering, nu_envelope_fallback, density_cutoff_taper, half_map_enhancement, solve3d_cavgs_stage_rules, state_assignment_rules, atomic_prior, rec_lattice, &
            &batch_accumulation, wave_field, wave_imaging, wave_multislice, wave_projector, wave_simulation)', '', .false., '')
        call add_ui_program('unit_reconstruction', unit_reconstruction, tsttab, UI_CATEGORY)
    end subroutine new_unit_reconstruction

    subroutine new_lib_reconstruction( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call lib_reconstruction%new(&
            &'lib_reconstruction',&
            &'library tests: half-set PCG reconstruction against gridding, map docking',&
            &'is the nightly library suite for 3D reconstruction: independent half-set PCG solves, lambda sweep and FSC against gridding; PCG from sparse and preferred-orientation view sets against gridding; the solve3D_addon report docking a moved map; reconstruct3D_wave on a multislice-imaged phantom; symaxis_search, dock_volpair and centervol on phantoms of known symmetry, rotation and offset; the NU label field over twenty runs, the wave operators at 1, 11, 16 and 24 threads the dose series'' step exposure errors over 64 Monte Carlo repeats and the batch accumulation''s identities at every team of one to four',&
            &'simple_test_exec',&
            &.false., display_name='Library Tests: Reconstruction')
        call lib_reconstruction%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this suite to run alone (half_set, sparse_sampling, addon_report_docking, truth_map_docking, postprocess, postprocess_pdb, fractional_reconstruction, symmetry_trailing_handoff, fraction_dose_export, dose_filter3d, wave_reconstruction, volume_programs, nu_label_field_repeats, wave_projector_teams, dose_series_exposure_errors, batch_accumulation_teams)', '', .false., '')
        call add_ui_program('lib_reconstruction', lib_reconstruction, tsttab, UI_CATEGORY)
    end subroutine new_lib_reconstruction

    subroutine new_unit_pftc_align2D3D( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_pftc_align2D3D%new(&
            &'unit_pftc_align2D3D',&
            &'unit tests: registration on the polar Fourier transform (2D and 3D)',&
            &'is the fast-gate unit suite for polar Fourier registration: the continuous in-plane evaluators and joint route, and the refine3D in-plane search state and policy',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: Polar Alignment')
        call unit_pftc_align2D3D%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (polar_correlation, mirrored_references, polar_shift_map, polar_shift_map_kernel, polar_shift_rows, continuous_in_plane, polar_match, polar_device, polar_reference, refine3d_in_plane_state, 2d_probability_table, 3d_probability_table, fill_flow, matcher_memory, sigma2_state, sigma2_bootstrap, sigma2_anchor, cavg_registration, cavgs_state_match, solve2d_stage_rules)', '', .false., '')
        call add_ui_program('unit_pftc_align2D3D', unit_pftc_align2D3D, tsttab, UI_CATEGORY)
    end subroutine new_unit_pftc_align2D3D

    subroutine new_unit_cart_align3D( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_cart_align3D%new(&
            &'unit_cart_align3D',&
            &'unit tests: Cartesian (continuous) 3D registration',&
            &'is the fast-gate unit suite for Cartesian 3D registration: Fourier operations, pose refinement, '//&
            &'refine3D integration and reporting',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: Cartesian Alignment')
        call unit_cart_align3D%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (local_startup, registration_pass, local_staging, startup_state, &
            &cartesian_fourier, cart_calculator, pose_optimizer, pose_strategy, pose_statistics)', '', .false., '')
        call add_ui_program('unit_cart_align3D', unit_cart_align3D, tsttab, UI_CATEGORY)
    end subroutine new_unit_cart_align3D

    subroutine new_lib_cart_align3D( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call lib_cart_align3D%new(&
            &'lib_cart_align3D',&
            &'library tests: Cartesian pose refinement on simulated 1JYX particles',&
            &'is the nightly library suite for Cartesian 3D registration: 1000 simulated 1JYX particles refined by the Cartesian 3D strategy from perturbed poses under objfun cc and euclid at lp 8 and 4 A, and reconstructed; the Cartesian calculator''s single-precision kernels on every calibration and judged seed',&
            &'simple_test_exec',&
            &.false., display_name='Library Tests: Cartesian Alignment')
        call lib_cart_align3D%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this suite to run alone (pose_1jyx_recovery, single_precision_kernel_seeds)', '', .false., '')
        call add_ui_program('lib_cart_align3D', lib_cart_align3D, tsttab, UI_CATEGORY)
    end subroutine new_lib_cart_align3D

    subroutine new_lib_polar_matching( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call lib_polar_matching%new(&
            &'lib_polar_matching',&
            &'library tests: polar matching too heavy for the fast gate',&
            &'is the nightly library suite of polar matching: the dense table''s fill on the matching device''s stand-in against its block fill at one to three states and on the GPU where one is usable, the double-precision reference against the host, the device''s stages on the GPU against the reference, the nearest-direction table on production-sized grids and the pose network''s toy problem',&
            &'simple_test_exec',&
            &.false., display_name='Library Tests: Polar Matching')
        call lib_polar_matching%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this suite to run alone (fill_flow_matrix, polar_reference_matrix, matching_device_matrix, particle_preparation_matrix, insertion_device_matrix, nearest_direction_table, hhcnn_toy_problem)', '', .false., '')
        call add_ui_program('lib_polar_matching', lib_polar_matching, tsttab, UI_CATEGORY)
    end subroutine new_lib_polar_matching

    subroutine new_unit_single( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_single%new(&
            &'unit_single',&
            &'unit tests: SINGLE (nanoparticles, atomic models)',&
            &'is the fast-gate unit suite for SINGLE: the atoms module, the C-alpha candidate search on a synthetic three-residue map, the species-discovery numerics and the atomic density fitting primitives',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: SINGLE')
        call unit_single%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (atoms, cif2mrc, c_alpha_finder, species, density, tracking_denoise)', '', .false., '')
        call add_ui_program('unit_single', unit_single, tsttab, UI_CATEGORY)
    end subroutine new_unit_single

    subroutine new_lib_single( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call lib_single%new(&
            &'lib_single',&
            &'library tests: SINGLE molecular models and density fits',&
            &'is the nightly library suite for pdb2mrc coverage of the built-in 6VXX and 1JYX models and rendered nanoparticle density fits with known and measured transfer',&
            &'simple_test_exec',&
            &.false., display_name='Library Tests: SINGLE')
        call lib_single%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this suite to run alone (pdb2mrc, density_particles, prep4tracking)', '', .false., '')
        call add_ui_program('lib_single', lib_single, tsttab, UI_CATEGORY)
    end subroutine new_lib_single
    
    subroutine new_unit_stream( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_stream%new(&
            &'unit_stream',&
            &'unit tests: STREAM (in-process) stages',&
            &'is the fast-gate unit suite for the steps of the stream stages, without a queue or waits: preprocessing, optics assignment, initial analysis, reference picking, particle sieving, pool 2D and its pool object, solve 3D, their job sets and GUI plots, and the stream master',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: STREAM')
        call unit_stream%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (preprocessing, optics_assignment, initial_analysis, reference_picking, particle_sieving, pool_2d, pool_2d_object, solve_3d, stream_master, job_sets, meta_plots, stream_watcher)', '', .false., '')
        call add_ui_program('unit_stream', unit_stream, tsttab, UI_CATEGORY)
    end subroutine new_unit_stream

    subroutine new_lib_stream( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call lib_stream%new(&
            &'lib_stream',&
            &'library tests: in-process stream stages',&
            &'is the nightly library suite for the stream stages that run in-process: optics assignment on two beam-shift clusters, picking-reference generation and reference picking with extraction on a synthetic micrograph, and the docking of multistate 3D''s reference volumes',&
            &'simple_test_exec',&
            &.false., display_name='Library Tests: Stream')
        call lib_stream%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this suite to run alone (optics_assignment, picking_references, pick_and_extract, solve_3d_reference_docking)', '', .false., '')
        call add_ui_program('lib_stream', lib_stream, tsttab, UI_CATEGORY)
    end subroutine new_lib_stream

    subroutine new_unit_parallel( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_parallel%new(&
            &'unit_parallel',&
            &'unit tests: distributed execution',&
            &'is the fast-gate unit suite for distributed execution: the job controller on the local backend (its scripts, and local parts run by a stand-in), the installation-path policy of the queue-system environment, the resident lanes'' frames and their DONE checks on in-process pipes, and the test tooling (profile statistics, packing by CPU reservation, identity rules, the test registry)',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: Distributed Execution')
        call unit_parallel%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (qsys_control, qsys_environment, qsys_resident, test_tools, compute_route, gpu_traffic, memory_capture, particle_memory, resource_plan, openmp_loops)', '', .false., '')
        call add_ui_program('unit_parallel', unit_parallel, tsttab, UI_CATEGORY)
    end subroutine new_unit_parallel

    subroutine new_unit_heterogeneity( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call unit_heterogeneity%new(&
            &'unit_heterogeneity',&
            &'unit tests: heterogeneity analysis (flex_pca, cls_expansion)',&
            &'is the fast-gate unit suite for flex_pca: latent model, state weights and the PCG M-step operator at box 32 with the baseline solve; and the cls_expansion subclass budget and its kernel route (coefficient split, ML latents, CV split decision, representatives, Stein-corrected averages)',&
            &'simple_test_exec',&
            &.false., display_name='Unit Tests: Heterogeneity')
        call unit_heterogeneity%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this area to run alone (flex_pca, flex_probe_fit, flex_coupled_operator, flex_cls_expansion, flex_cls_expansion_kernel)', '', .false., '')
        call add_ui_program('unit_heterogeneity', unit_heterogeneity, tsttab, UI_CATEGORY)
    end subroutine new_unit_heterogeneity

    subroutine new_lib_heterogeneity( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call lib_heterogeneity%new(&
            &'lib_heterogeneity',&
            &'library tests: flex_pca application, deconvolution and PCG operator',&
            &'is the nightly library suite for flex_pca: a project-backed two-state application phantom &
        &across the four basis/state backend combinations, deconvolution of 4000 and of 20000 particles at &
        &realistic noise, the PCG M-step operator at box 64 against the exact Gram and the PCG solve &
        &sweep at box 32',&
            &'simple_test_exec',&
            &.false., display_name='Library Tests: Heterogeneity')
        call lib_heterogeneity%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this suite to run alone (flex_pca_two_state_phantom, &
            &flex_pca_deconvolution_20k, flex_coupled_operator_64, flex_coupled_solve_sweep)', &
            &'', .false., '')
        call add_ui_program('lib_heterogeneity', lib_heterogeneity, tsttab, UI_CATEGORY)
    end subroutine new_lib_heterogeneity

    subroutine new_forked_process( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call forked_process%new(&
            &'forked_process',&
            &'unit tests of forked child processes',&
            &'exercises real child processes with clock-based polling (the forked-process lifecycle, the stream heartbeat, the test dispatcher with failing, hanging and worker-hanging children, the local queue submission and the resident lanes: dispatch on completion, lanes and masters that die, protocol edges); not part of the build gate, run under the platform label',&
            &'simple_test_exec',&
            &.false., display_name='Forked Process Test')
        call forked_process%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this suite to run alone (forked_process, stream_heartbeat, test_dispatcher, local_submission, resident_lanes)', '', .false., '')
        call add_ui_program('forked_process', forked_process, tsttab, UI_CATEGORY)
    end subroutine new_forked_process

    subroutine new_gtk( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call gtk%new(&
            &'gtk',&
            &'GTK 3 through gtk-fortran',&
            &'checks an 8-bit tile painted with cairo offscreen and a GTK window that opens, draws the tile and closes itself after 1.5 s (needs a display, otherwise skipped); platform label',&
            &'simple_test_exec',&
            &.false., display_name='GTK Test')
        call gtk%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this suite to run alone (cairo_tile, window)', '', .false., '')
        call add_ui_program('gtk', gtk, tsttab, UI_CATEGORY)
    end subroutine new_gtk

    subroutine new_gpu_route( tsttab )
        class(ui_hash), intent(inout) :: tsttab
        call gpu_route%new(&
            &'gpu_route',&
            &'the GPU route through MLX on this node',&
            &'checks the compute route for every key, build and node, the traffic counters, this node under the key mlx (the GPU route where a GPU can be used, otherwise the CPU route with its reason) and the polar calculator and PCG reconstruction on the GPU; platform label',&
            &'simple_test_exec',&
            &.false., display_name='GPU Route Test')
        call gpu_route%add_input(UI_PARM, 'suite', 'str', 'Run one sub-suite', &
            &'One sub-suite of this suite to run alone (compute_route, gpu_traffic, polar_device, polar_matching_device, projector_device, particle_preparation, insertion_device, continuous_view, pcg_reconstruction, gpu_node)', '', .false., '')
        call gpu_route%add_input(UI_PARM, 'mlx', 'multi', 'Key the node is looked at with', &
            &'auto = the CPU route with its reason passes where no GPU can be used, yes = a node without a usable GPU '//&
            &'fails(yes|auto){auto}', '', .false., 'auto', choices=ui_choices([character(len=4) :: 'yes', 'auto']))
        call add_ui_program('gpu_route', gpu_route, tsttab, UI_CATEGORY)
    end subroutine new_gpu_route

end module simple_test_ui_class
