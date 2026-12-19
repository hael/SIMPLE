!@descr: the unit-test suites: the build's fast gate (test=unit_<area>), its umbrella (test=units) and the platform-tier forked-process suite
module simple_commanders_test_class
use simple_commanders_api
use simple_test_utils, only: begin_test_suite, end_test_suite, reset_test_report, report_summary, &
    &set_fixed_seed
! core library tester modules
use simple_ansi_ctrls_tester,                 only: run_all_ansi_ctrls_tests
use simple_string_tester,                     only: run_all_string_tests
use simple_timer_tester,                      only: run_all_timer_tests
use simple_syslib_tester,                     only: run_all_syslib_tests
use simple_fileio_tester,                     only: run_all_fileio_tests
use simple_epu_xml_tester,                    only: run_all_epu_xml_tests
use simple_stack_io_tester,                   only: run_all_stack_io_tests
use simple_class_sample_io_tester,            only: run_all_class_sample_io_tests
use simple_chash_tester,                      only: run_all_chash_tests
use simple_vrefhash_tester,                   only: run_all_vrefhash_tests
use simple_hash_tester,                       only: run_all_hash_tests
use simple_linked_list_tester,                only: run_all_list_tests
use simple_cmdline_tester,                    only: run_all_cmdline_tests
use simple_rec_list_tester,                   only: run_all_rec_list_tests
use simple_ori_tester,                        only: run_all_ori_tests
use simple_oris_tester,                       only: run_all_oris_tests
use simple_sym_tester,                        only: run_all_sym_tests
use simple_stat_tester,                       only: run_all_stat_tests
use simple_linalg_tester,                     only: run_all_linalg_tests
use simple_math_tester,                       only: run_all_math_tests
use simple_kbinterpol_tester,                 only: run_all_kbinterpol_tests
use simple_srch_sort_loc_tester,              only: run_all_srch_sort_loc_tests
use simple_decay_funs_tester,                 only: run_all_decay_funs_tests
use simple_opt_tester,                        only: run_all_opt_tests
use simple_nlcg_solver_tester,                only: run_all_nlcg_solver_tests
use simple_lpstages_tester,                   only: run_all_lpstages_tests
use simple_dose_series,                       only: run_all_dose_series_tests, run_all_dose_series_lib_tests
use simple_dose_curve,                        only: run_all_dose_curve_tests
use simple_image_msk_tester,                  only: run_all_mask_tests, run_all_nano_mask_tests, run_all_image_bin_tests
use simple_segmentation_tester,               only: run_all_segmentation_tests
use simple_ctf_tester,                        only: run_all_ctf_tests
use simple_pickref_corr_batch_tester,         only: run_all_pickref_corr_batch_tests
use simple_starfile_tester,                   only: run_all_starfile_tests
use simple_starproject_tester,                only: run_all_starproject_tests
use simple_starproject_stream_tester,         only: run_all_starproject_stream_tests
use simple_binoris_tester,                    only: run_all_binoris_tests
use simple_sp_project_tester,                 only: run_all_sp_project_tests
use simple_project_merge_tester,              only: run_all_project_merge_tests
use simple_state_weight_set,                  only: run_all_state_weight_set_tests
use simple_class_candidates,                  only: run_all_class_candidates_tests
use simple_cavgs_work_project_tester,         only: run_all_cavgs_work_project_tests
use simple_eo_partition,                      only: run_all_eo_partition_tests
use simple_select2D_tester,                   only: run_all_select2D_tests
use simple_manual_picker_tester,              only: run_all_manual_picker_tests
use simple_class_compatibility,               only: run_all_class_compatibility_tests
use simple_ptcl_sieve,                        only: run_all_ptcl_sieve_tests
use simple_ptcl_sieve2,                       only: run_all_ptcl_sieve2_tests
use simple_mic_import_tester,                 only: run_all_mic_import_tests
use simple_mic_selection_tester,              only: run_all_mic_selection_tests
use simple_mic_subset_tester,                 only: run_all_mic_subset_tests
use simple_ptcl_subset_tester,                only: run_all_ptcl_subset_tests
use simple_optics_groups_tester,              only: run_all_optics_groups_tests
use simple_optics_maps_tester,                only: run_all_optics_maps_tests
use simple_motion_gain_tester,                only: run_all_motion_gain_tests
use simple_motion_model_tester,               only: run_all_motion_model_tests
use simple_particle_extractor,                only: run_all_particle_extractor_tests
use simple_gui_metadata_tester,               only: run_all_gui_metadata_tests
use simple_gui_assembler_tester,              only: run_all_gui_assembler_tests
use simple_ui_hash_tester,                    only: run_all_ui_hash_tests
use simple_ui_visibility_tester,              only: run_all_ui_visibility_tests
use simple_rnd,                               only: run_all_rnd_tests
use simple_qsys_ctrl,                         only: run_all_qsys_ctrl_tests
use simple_framed_pipe_tester,                only: run_all_framed_pipe_tests
use simple_qsys_resident,                     only: run_all_qsys_resident_tests, run_qsys_resident_process_cases,&
    &is_resident_fixture_lane, serve_resident_fixture_lane
use simple_qsys_env,                          only: run_all_qsys_env_tests
use simple_cavg_quality_relations,            only: run_all_cavg_quality_relations_tests
use simple_cavg_quality_selection_tester,     only: run_all_cavg_quality_selection_tests
use simple_cavg_quality_lattice,              only: run_all_cavg_quality_lattice_tests
use simple_quality_logistic,                  only: run_all_quality_logistic_tests
use simple_sigma2_state,                      only: run_all_sigma2_state_tests
use simple_sigma2_bootstrap_tester,           only: run_all_sigma2_bootstrap_tests
use simple_sigma2_anchor_tester,              only: run_all_sigma2_anchor_tests
use simple_eul_prob_tab2D_tester,             only: run_all_eul_prob_tab2D_tests
use simple_eul_prob_tab_tester,               only: run_all_eul_prob_tab_tests
use simple_eul_prob_fill_tester,              only: run_all_eul_prob_fill_tests, run_all_eul_prob_fill_matrix_tests
use simple_matcher_memory_tester,             only: run_all_matcher_memory_tests
use simple_cavg_sums,                         only: run_all_cavg_sums_tests
use simple_classaverager,                     only: run_all_cavger_insert_tests
use simple_trail_chain_manifest,              only: run_all_trail_chain_manifest_tests
use simple_rec_trail_store,                   only: run_all_rec_trail_store_tests
use simple_gauran_tester,                     only: run_all_gauran_tests
use simple_rec3D_strategy,                    only: run_all_rec3D_strategy_tests
use simple_frozen_accum,                      only: run_all_frozen_accum_tests
use simple_rec3D_service_tester,              only: run_all_rec3D_service_lib_tests, test_rec_gpu
use simple_solve3D_symmetry_tester,           only: run_all_solve3D_symmetry_tests
use simple_rec3D_wave_strategy_tester,        only: run_all_rec3D_wave_lib_tests
use simple_solve3D_manifest_tester,           only: run_all_solve3D_manifest_tests
use simple_solve3D_reseed_tester,             only: run_all_solve3D_reseed_tests
use simple_solve2D_controller,                only: run_all_solve2D_stage_rule_tests
use simple_state_assignment,                  only: run_all_state_assignment_tests
use simple_project_superset_tester,           only: run_all_project_superset_tests
use simple_solve3D_addon_report_tester,       only: run_all_solve3D_addon_report_tests
use simple_volpair_metrics_tester,            only: run_all_volpair_metrics_tests
use simple_test_mask_metrics_fixture_tester,  only: run_all_mask_metrics_tests
use simple_volpft_symsrch,                    only: run_all_volpft_symsrch_tests
use simple_fsc_tester,                        only: run_all_fsc_tests
use simple_halfmap_diagnostics_tester,        only: run_all_halfmap_diagnostics_tests
use simple_nu_state_filter_tester,            only: test_nu_envelope_fallback, test_density_cutoff_taper
use simple_nu_filter,                         only: run_all_nu_filter_tests, run_all_nu_filter_lib_tests
use simple_halfmap_enhancer_tester,           only: run_all_halfmap_enhancer_tests
use simple_solve3D_addon_report,              only: run_all_solve3D_addon_dock_tests
use simple_rec_halfset_tester,                only: run_all_rec_halfset_tests
use simple_rec_sparse_tester,                 only: run_all_rec_sparse_tests
use simple_rec_atomic_prior,                  only: run_all_rec_atomic_prior_tests
use simple_rec_lattice_tester,                only: run_all_rec_lattice_tests
use simple_reconstructor,                     only: run_all_reconstructor_tests, run_all_reconstructor_lib_tests
use simple_wave_field_tester,                 only: run_all_wave_field_tests
use simple_wave_imaging_tester,               only: run_all_wave_imaging_tests
use simple_wave_multislice_tester,            only: run_all_wave_multislice_tests
use simple_wave_projector,                    only: run_all_wave_projector_tests, run_all_wave_projector_lib_tests
use simple_simulator_tester,                  only: run_all_simulator_tests
use simple_pftc_inplane_tester,               only: run_all_pftc_inplane_tests
use simple_polarft_match_tester,              only: run_all_polarft_match_tests
use simple_ptcl_prep_device_tester,           only: run_all_ptcl_prep_tests, run_all_ptcl_prep_matrix_tests
use simple_rec_insert_device_tester,          only: run_all_rec_insert_device_tests, run_all_rec_insert_device_matrix_tests
use simple_polarft_mlx_tester,                only: run_all_polarft_mlx_tests,&
    &run_all_polarft_match_device_tests, run_all_polarft_match_device_matrix_tests
use simple_projector_device_tester,           only: run_all_projector_device_tests
use simple_polarft_cont_calc,                 only: run_gpu_view_tests
use simple_compute_route_tester,              only: run_all_compute_route_tests, test_gpu_node
use simple_gpu_traffic_tester,                only: run_all_gpu_traffic_tests
use simple_strategy3D_inplane_tester,         only: run_all_strategy3D_inplane_tests, run_all_strategy3D_inplane_lib_tests
use simple_refine3D_local_tester,             only: run_all_refine3D_local_tests, test_registration_pass_skips
use simple_refine3D_startup,                  only: run_all_refine3D_startup_tests
use simple_strategy3D_cont_tester,            only: run_all_strategy3D_cont_tests
use simple_convergence,                       only: run_all_convergence_tests
use simple_strategy3D_cont_1jyx_tester,       only: run_all_strategy3D_cont_1jyx_tests
use simple_cartesian_fourier_tester,          only: run_all_cartesian_fourier_tests
use simple_cartft_calc,                       only: run_all_cartft_calc_tests, run_all_cartft_calc_lib_tests
use simple_cartft_pose_opt,                   only: run_all_cartft_pose_opt_tests
use simple_flex_pca_tester,                   only: run_all_flex_pca_tests, run_all_flex_pca_lib_tests
use simple_flex_cls_expansion_tester,         only: run_all_flex_cls_expansion_tests
use simple_flex_cls_kernel,                   only: run_all_flex_cls_kernel_tests
use simple_flex_probe_fit,                    only: run_all_flex_probe_fit_tests
use simple_flex_pca_application,              only: run_all_flex_pca_application_tests
use simple_flex_coupled_op_tester,            only: run_all_flex_coupled_op_tests, run_all_flex_coupled_op_lib_tests, &
    &run_all_flex_coupled_op_sweep_tests
use simple_ipc_tcp_socket_tester,             only: run_all_ipc_tcp_socket_tests
use simple_http_post_tester,                  only: run_all_http_post_tests
use simple_persistent_worker_message_tester,  only: run_all_persistent_worker_message_tests
use simple_persistent_worker_server_tester,   only: run_all_persistent_worker_server_tests
use simple_stream_pipe_tester,                only: run_all_stream_pipe_tests
use simple_forked_process_tester,             only: run_all_forked_process_tests
use simple_gtk_tester,                        only: run_all_gtk_tile_tests, run_all_gtk_window_tests
use simple_test_dispatch_tester,              only: run_all_test_dispatch_tests, run_dispatch_worker_if_requested
use simple_test_pftc_ref_fixture_tester,      only: run_all_pftc_reference_tests, run_all_pftc_reference_matrix_tests
use simple_test_tools_tester,                 only: run_all_test_tools_tests
use simple_test_truth_metrics_tester,         only: run_all_truth_metrics_tests, run_all_truth_docking_tests
use simple_imghead_tester,                    only: run_all_imghead_tests
use simple_image_tester,                      only: run_all_image_tests
use simple_jpg_tester,                        only: run_all_mrc2jpeg_tests
use simple_mrc_validate_tester,               only: run_all_mrc_validate_tests
use simple_volume_shape_tester,               only: run_all_volume_shape_tests
use simple_ftiter_tester,                     only: run_all_ftiter_tests
use simple_ftexp_shsrch_tester,               only: run_all_ftexp_shsrch_tests
use simple_motion_align_hybrid_tester,        only: run_all_motion_align_hybrid_tests
use simple_bspline_smoother_tester,           only: run_all_bspline_smoother_tests
use simple_online_var_tester,                 only: run_all_online_var_tests
use simple_polar_feats_tester,                only: run_all_polar_feats_tests
use simple_polar_student,                     only: run_all_polar_student_tests
use simple_class_student,                     only: run_all_class_student_tests
use simple_class_student_align_tester,        only: run_all_class_student_align_tests
use simple_pose_student_align_tester,         only: run_all_pose_student_align_tests
use simple_hhcnn,                             only: run_all_hhcnn_tests, run_all_hhcnn_lib_tests
use simple_cavg_cnn,                          only: run_all_cavg_cnn_tests
use simple_cavg_cnn_input,                    only: run_all_cavg_cnn_input_tests
use simple_pose_student,                      only: run_all_pose_student_tests
use simple_strategy_student_common,           only: run_all_student_strategy_tests
use simple_aff_prop_tester,                   only: run_all_aff_prop_tests
use simple_hac_tester,                        only: run_all_hac_tests
use simple_kmeans_tester,                     only: run_all_kmeans_tests
use simple_kcenter_tester,                    only: run_all_kcenter_tests
use simple_gmm_tester,                        only: run_all_gmm_tests
use simple_xd_gmm_tester,                     only: run_all_xd_gmm_tests
use simple_atoms_tester,                      only: run_all_atoms_tests
use simple_cif2mrc_tester,                    only: run_all_cif2mrc_tests
use simple_calpha_finder_tester,              only: run_all_calpha_finder_tests
use simple_nano_species,                      only: run_all_nano_species_tests
use simple_commanders_postprocess_tester,     only: run_all_postprocess_tests
use simple_commanders_postprocess_pdb_tester, only: run_all_postprocess_pdb_tests
use simple_commanders_volops_tester,          only: run_all_volops_lib_tests
use simple_nano_density,                      only: run_all_nano_density_tests, run_all_nano_density_lib_tests
use simple_tseries_denoise_tester,            only: run_all_tseries_denoise_tests
use simple_tseries_prep4tracking_tester,      only: run_all_tseries_prep4tracking_tests
use simple_pdb2mrc_tester,                    only: run_all_pdb2mrc_tests
use simple_image_serialize_tester,            only: run_all_image_serialize_tests
use simple_cavg_registration_tester,          only: run_all_cavg_registration_tests
use simple_cavgs_state_match,                 only: run_all_cavgs_state_match_tests
use simple_polarft_corr_tester,               only: run_all_polarft_corr_tests
use simple_polar_shiftmap,                    only: run_all_polar_shiftmap_tests
use simple_polarft_calc,                      only: run_all_polarft_shiftmap_tests, run_all_polarft_mirr_tests,&
    &run_all_polarft_shiftrows_tests
use simple_stream_tester,                     only: run_all_stream_optics_tests, run_all_stream_pickrefs_tests, &
    &run_all_stream_pick_extract_tests
use simple_stream_chain_tester,               only: run_all_stream_chain_sieve_tests, run_all_stream_chain_movie_tests
use simple_stream_stage_preprocess,           only: run_all_stream_stage_preprocess_tests
use simple_stream_stage_optics,               only: run_all_stream_stage_optics_tests
use simple_stream_stage_initial_analysis,     only: run_all_stream_stage_initial_analysis_tests
use simple_stream_stage_refpick,              only: run_all_stream_stage_refpick_tests
use simple_stream_stage_sieve,                only: run_all_stream_stage_sieve_tests
use simple_stream_stage_pool2D,               only: run_all_stream_stage_pool2D_tests
use simple_stream_pool2D,                     only: run_all_stream_pool2D_tests
use simple_stream_stage_solve3D,              only: run_all_stream_stage_solve3D_tests, run_all_stream_stage_solve3D_lib_tests
use simple_stream_master_tester,              only: run_all_stream_master_tests, run_stream_heartbeat_tests
use simple_stream_job_sets_tester,            only: run_all_stream_job_sets_tests
use simple_stream_meta_plots_tester,          only: run_all_stream_meta_plots_tests
use simple_stream_watcher,                    only: run_all_stream_watcher_tests
use simple_dose_filter3D_tester,              only: run_all_dose_filter3D_tests
use simple_dose_series_manifest_tester,       only: run_all_dose_series_manifest_tests
use simple_fractionate_model_strategy,        only: run_all_fractionate_model_tests, run_all_fractionate_model_lib_tests
use simple_refine3D_provenance,               only: run_all_refine3D_provenance_tests
use simple_refine3D_strategy,                 only: run_all_refine3D_staging_tests
use simple_parameters_tester,                 only: run_all_parameters_tests
implicit none
#include "simple_local_flags.inc"

! Fast gate: the fifteen test=unit_<area> suites, one CTest entry each, label `fast`: assertions
! through simple_test_utils, localhost only, no downloads or user data, one OpenMP thread.
! suite=<name> runs one sub-suite (suite=list names them); test=units runs every area (not the gate);
! lib_<area> are nightly library suites; forked_process and gtk are label
! `platform`. SIMPLE_UNIT_ORDER=reverse runs a table backwards: a differing result is a state leak.

type, extends(commander_base) :: commander_test_units
  contains
    procedure :: execute      => exec_test_units
end type commander_test_units

type, extends(commander_base) :: commander_test_unit_core
  contains
    procedure :: execute      => exec_test_unit_core
end type commander_test_unit_core

type, extends(commander_base) :: commander_test_unit_ori
  contains
    procedure :: execute      => exec_test_unit_ori
end type commander_test_unit_ori

type, extends(commander_base) :: commander_test_unit_image
  contains
    procedure :: execute      => exec_test_unit_image
end type commander_test_unit_image

type, extends(commander_base) :: commander_test_unit_numerics
  contains
    procedure :: execute      => exec_test_unit_numerics
end type commander_test_unit_numerics

type, extends(commander_base) :: commander_test_unit_project
  contains
    procedure :: execute      => exec_test_unit_project
end type commander_test_unit_project

type, extends(commander_base) :: commander_test_unit_motion
  contains
    procedure :: execute      => exec_test_unit_motion
end type commander_test_unit_motion

type, extends(commander_base) :: commander_test_unit_ui
  contains
    procedure :: execute      => exec_test_unit_ui
end type commander_test_unit_ui

type, extends(commander_base) :: commander_test_unit_ipc
  contains
    procedure :: execute      => exec_test_unit_ipc
end type commander_test_unit_ipc

type, extends(commander_base) :: commander_test_unit_reconstruction
  contains
    procedure :: execute      => exec_test_unit_reconstruction
end type commander_test_unit_reconstruction

type, extends(commander_base) :: commander_test_lib_reconstruction
  contains
    procedure :: execute      => exec_test_lib_reconstruction
end type commander_test_lib_reconstruction

type, extends(commander_base) :: commander_test_unit_pftc_align2D3D
  contains
    procedure :: execute      => exec_test_unit_pftc_align2D3D
end type commander_test_unit_pftc_align2D3D

type, extends(commander_base) :: commander_test_lib_polar_matching
  contains
    procedure :: execute      => exec_test_lib_polar_matching
end type commander_test_lib_polar_matching

type, extends(commander_base) :: commander_test_unit_cart_align3D
  contains
    procedure :: execute      => exec_test_unit_cart_align3D
end type commander_test_unit_cart_align3D

type, extends(commander_base) :: commander_test_lib_cart_align3D
  contains
    procedure :: execute      => exec_test_lib_cart_align3D
end type commander_test_lib_cart_align3D

type, extends(commander_base) :: commander_test_unit_single
  contains
    procedure :: execute      => exec_test_unit_single
end type commander_test_unit_single

type, extends(commander_base) :: commander_test_lib_single
  contains
    procedure :: execute      => exec_test_lib_single
end type commander_test_lib_single

type, extends(commander_base) :: commander_test_unit_stream
  contains
    procedure :: execute      => exec_test_unit_stream
end type commander_test_unit_stream

type, extends(commander_base) :: commander_test_lib_stream
  contains
    procedure :: execute      => exec_test_lib_stream
end type commander_test_lib_stream

type, extends(commander_base) :: commander_test_stream_chains
  contains
    procedure :: execute      => exec_test_stream_chains
end type commander_test_stream_chains

type, extends(commander_base) :: commander_test_unit_parallel
  contains
    procedure :: execute      => exec_test_unit_parallel
end type commander_test_unit_parallel

type, extends(commander_base) :: commander_test_unit_heterogeneity
  contains
    procedure :: execute      => exec_test_unit_heterogeneity
end type commander_test_unit_heterogeneity

type, extends(commander_base) :: commander_test_lib_heterogeneity
  contains
    procedure :: execute      => exec_test_lib_heterogeneity
end type commander_test_lib_heterogeneity

type, extends(commander_base) :: commander_test_forked_process
  contains
    procedure :: execute      => exec_test_forked_process
end type commander_test_forked_process

type, extends(commander_base) :: commander_test_gtk
  contains
    procedure :: execute      => exec_test_gtk
end type commander_test_gtk

type, extends(commander_base) :: commander_test_gpu_route
  contains
    procedure :: execute      => exec_test_gpu_route
end type commander_test_gpu_route

! A registered sub-suite asserts through simple_test_utils and may consume a command argument.
abstract interface
    subroutine no_arg_test()
    end subroutine no_arg_test
    subroutine arg_test(arg)
        character(len=*), intent(in) :: arg
    end subroutine
end interface

type :: unit_suite
    character(len=32)                       :: name         = ''
    procedure(no_arg_test), pointer, nopass :: run          => null()
    procedure(arg_test),    pointer, nopass :: run_with_arg => null()
end type unit_suite

integer, parameter :: MAX_SUITES = 200 ! must hold every sub-suite of `units`; add_suite stops on overflow

contains

    ! ---- area tables ---------------------------------------------------------
    ! One function per area returns its sub-suites in table order. The umbrella
    ! (test=units) is the concatenation of all thirteen.

    subroutine suites_core( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'ANSI formatting',      run_all_ansi_ctrls_tests)
        call add_suite(s, n, 'string',               run_all_string_tests)
        call add_suite(s, n, 'timer',                run_all_timer_tests)
        call add_suite(s, n, 'syslib',               run_all_syslib_tests)
        call add_suite(s, n, 'fileio',               run_all_fileio_tests)
        call add_suite(s, n, 'EPU XML',              run_all_epu_xml_tests)
        call add_suite(s, n, 'stack I/O',            run_all_stack_io_tests)
        call add_suite(s, n, 'class sample I/O',     run_all_class_sample_io_tests)
        call add_suite(s, n, 'character hash',       run_all_chash_tests)
        call add_suite(s, n, 'hash',                 run_all_hash_tests)
        call add_suite(s, n, 'value-reference hash', run_all_vrefhash_tests)
        call add_suite(s, n, 'linked list',          run_all_list_tests)
        call add_suite(s, n, 'record list',          run_all_rec_list_tests)
        call add_suite(s, n, 'command line',         run_all_cmdline_tests)
        call add_suite(s, n, 'parameters',           run_all_parameters_tests)
    end subroutine suites_core

    subroutine suites_ori( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'orientation',            run_all_ori_tests)
        call add_suite(s, n, 'orientation collection', run_all_oris_tests)
        call add_suite(s, n, 'symmetry',               run_all_sym_tests)
        call add_suite(s, n, 'Euler shift',            test_euler_shift)
    end subroutine suites_ori

    subroutine suites_image( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'image',                run_all_image_tests)
        call add_suite(s, n, 'mrc2jpeg',             run_all_mrc2jpeg_tests)
        call add_suite(s, n, 'mrc validate',          run_all_mrc_validate_tests)
        call add_suite(s, n, 'image header',         run_all_imghead_tests)
        call add_suite(s, n, 'Fourier iterator',     run_all_ftiter_tests)
        call add_suite(s, n, 'B-spline smoother',    run_all_bspline_smoother_tests)
        call add_suite(s, n, 'masks',                run_all_mask_tests)
        call add_suite(s, n, 'nano mask',            run_all_nano_mask_tests)
        call add_suite(s, n, 'volume shape',         run_all_volume_shape_tests)
        call add_suite(s, n, 'binary image',         run_all_image_bin_tests)
        call add_suite(s, n, 'segmentation',         run_all_segmentation_tests)
        call add_suite(s, n, 'CTF',                  run_all_ctf_tests)
        call add_suite(s, n, 'image serialisation',  run_all_image_serialize_tests)
        call add_suite(s, n, 'reference picking correlation', run_all_pickref_corr_batch_tests)
        call add_suite(s, n, 'manual picking',       run_all_manual_picker_tests)
    end subroutine suites_image

    subroutine suites_numerics( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'online variance',         run_all_online_var_tests)
        call add_suite(s, n, 'random draws',            run_all_rnd_tests)
        call add_suite(s, n, 'affinity propagation',    run_all_aff_prop_tests)
        call add_suite(s, n, 'hierarchical clustering', run_all_hac_tests)
        call add_suite(s, n, 'k-means',                 run_all_kmeans_tests)
        call add_suite(s, n, 'k-center',                run_all_kcenter_tests)
        call add_suite(s, n, 'Gaussian mixture',        run_all_gmm_tests)
        call add_suite(s, n, 'extreme deconvolution',   run_all_xd_gmm_tests)
        call add_suite(s, n, 'statistics',              run_all_stat_tests)
        call add_suite(s, n, 'linear algebra',          run_all_linalg_tests)
        call add_suite(s, n, 'math',                    run_all_math_tests)
        call add_suite(s, n, 'Kaiser-Bessel kernel',    run_all_kbinterpol_tests)
        call add_suite(s, n, 'search, sort, locate',    run_all_srch_sort_loc_tests)
        call add_suite(s, n, 'decay schedules',         run_all_decay_funs_tests)
        call add_suite(s, n, 'cavg quality relations',  run_all_cavg_quality_relations_tests)
        call add_suite(s, n, 'cavg quality selection',  run_all_cavg_quality_selection_tests)
        call add_suite(s, n, 'cavg quality nano',       run_all_cavg_quality_lattice_tests)
        call add_suite(s, n, 'quality logistic',        run_all_quality_logistic_tests)
        call add_suite(s, n, 'optimisers',              run_all_opt_tests)
        call add_suite(s, n, 'nonlinear conjugate gradient', run_all_nlcg_solver_tests)
        call add_suite(s, n, 'low-pass stages',         run_all_lpstages_tests)
        call add_suite(s, n, 'dose series',             run_all_dose_series_tests)
        call add_suite(s, n, 'dose curve',              run_all_dose_curve_tests)
        ! motion-correction shift search on expanded Fourier transforms (an optimiser, not an image test)
        call add_suite(s, n, 'shift search',            run_all_ftexp_shsrch_tests)
        call add_suite(s, n, 'truth metrics',           run_all_truth_metrics_tests)
        ! the pose student's input tensor and its HHCNN, the Harmonic Hermitian convolutional neural network (the learned pose assignment)
        call add_suite(s, n, 'polar features',          run_all_polar_feats_tests)
        call add_suite(s, n, 'HHCNN',                   run_all_hhcnn_tests)
        call add_suite(s, n, 'polar student',           run_all_polar_student_tests)
        call add_suite(s, n, 'class student',           run_all_class_student_tests)
        call add_suite(s, n, 'class student alignment', run_all_class_student_align_tests)
        call add_suite(s, n, 'pose student',            run_all_pose_student_tests)
        call add_suite(s, n, 'pose student alignment',  run_all_pose_student_align_tests)
        call add_suite(s, n, 'student strategy',        run_all_student_strategy_tests)
        ! the class-average CNN of scripts/sscnn (junk, secondary structure, likely protein)
        call add_suite(s, n, 'cavg CNN',                run_all_cavg_cnn_tests)
        call add_suite(s, n, 'cavg CNN input',          run_all_cavg_cnn_input_tests)
    end subroutine suites_numerics

    subroutine suites_project( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'STAR file',               run_all_starfile_tests)
        call add_suite(s, n, 'STAR project',            run_all_starproject_tests)
        call add_suite(s, n, 'STAR stream export',      run_all_starproject_stream_tests)
        call add_suite(s, n, 'binoris',                 run_all_binoris_tests)
        call add_suite(s, n, 'project records',         run_all_sp_project_tests)
        call add_suite(s, n, 'project merge',           run_all_project_merge_tests)
        call add_suite(s, n, 'class compatibility',     run_all_class_compatibility_tests)
        call add_suite(s, n, 'particle sieve',          run_all_ptcl_sieve_tests)
        call add_suite(s, n, 'particle sieve2',         run_all_ptcl_sieve2_tests)
        call add_suite(s, n, 'micrograph import',       run_all_mic_import_tests)
        call add_suite(s, n, 'micrograph selection',    run_all_mic_selection_tests)
        call add_suite(s, n, 'micrograph subset',       run_all_mic_subset_tests)
        call add_suite(s, n, 'particle subset',         run_all_ptcl_subset_tests)
        call add_suite(s, n, 'optics groups',           run_all_optics_groups_tests)
        call add_suite(s, n, 'optics maps',             run_all_optics_maps_tests)
        call add_suite(s, n, 'solve3D manifest',        run_all_solve3D_manifest_tests)
        call add_suite(s, n, 'project superset',        run_all_project_superset_tests)
        call add_suite(s, n, 'solve3D addon report', run_all_solve3D_addon_report_tests)
        call add_suite(s, n, 'state weight set',        run_all_state_weight_set_tests)
        call add_suite(s, n, 'class candidates',        run_all_class_candidates_tests)
        call add_suite(s, n, 'cavgs work project',      run_all_cavgs_work_project_tests)
        call add_suite(s, n, 'eo partition',            run_all_eo_partition_tests)
        call add_suite(s, n, 'select2D save',           run_all_select2D_tests)
    end subroutine suites_project

    subroutine suites_motion( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'motion gain',             run_all_motion_gain_tests)
        call add_suite(s, n, 'motion alignment',        run_all_motion_align_hybrid_tests)
        call add_suite(s, n, 'motion model',            run_all_motion_model_tests)
        call add_suite(s, n, 'particle extractor',      run_all_particle_extractor_tests)
        call add_suite(s, n, 'fraction dose metadata',  run_all_fractionate_model_tests)
    end subroutine suites_motion

    subroutine suites_ui( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'GUI metadata',  run_all_gui_metadata_tests)
        call add_suite(s, n, 'GUI assembler', run_all_gui_assembler_tests)
        call add_suite(s, n, 'UI hash',       run_all_ui_hash_tests)
        call add_suite(s, n, 'UI visibility', run_all_ui_visibility_tests)
    end subroutine suites_ui

    subroutine suites_ipc( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        ! localhost only, bounded; `forked process` is deliberately not here
        call add_suite(s, n, 'IPC TCP socket',            run_all_ipc_tcp_socket_tests)
        call add_suite(s, n, 'HTTP POST',                 run_all_http_post_tests)
        call add_suite(s, n, 'persistent worker message', run_all_persistent_worker_message_tests)
        call add_suite(s, n, 'persistent worker server',  run_all_persistent_worker_server_tests)
        call add_suite(s, n, 'stream pipe',               run_all_stream_pipe_tests)
        call add_suite(s, n, 'framed pipe',               run_all_framed_pipe_tests)
    end subroutine suites_ipc

    subroutine suites_reconstruction( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'rec3D backend',             run_all_rec3D_strategy_tests)
        call add_suite(s, n, 'observation noise',         run_all_gauran_tests)
        call add_suite(s, n, 'class-average carry-over',  run_all_cavg_sums_tests)
        call add_suite(s, n, 'class-average in-plane entries', run_all_cavger_insert_tests)
        call add_suite(s, n, 'trailing chain identity',   run_all_trail_chain_manifest_tests)
        call add_suite(s, n, 'trailing chain store',      run_all_rec_trail_store_tests)
        call add_suite(s, n, 'refine3D provenance',        run_all_refine3D_provenance_tests)
        call add_suite(s, n, 'dose series manifest',        run_all_dose_series_manifest_tests)
        call add_suite(s, n, 'frozen accumulator',        run_all_frozen_accum_tests)
        call add_suite(s, n, 'volume pair metrics',       run_all_volpair_metrics_tests)
        call add_suite(s, n, 'mask metrics',              run_all_mask_metrics_tests)
        call add_suite(s, n, 'symmetry axis candidates',  run_all_volpft_symsrch_tests)
        call add_suite(s, n, 'FSC phase repeatability',   run_all_fsc_tests)
        call add_suite(s, n, 'iteration FSC correction',  run_all_halfmap_diagnostics_tests)
        call add_suite(s, n, 'nonuniform filtering',      run_all_nu_filter_tests)
        call add_suite(s, n, 'NU envelope fallback',      test_nu_envelope_fallback)
        call add_suite(s, n, 'density cutoff taper',      test_density_cutoff_taper)
        call add_suite(s, n, 'half-map enhancement',      run_all_halfmap_enhancer_tests)
        call add_suite(s, n, 'solve3D_cavgs stage rules', run_all_solve3D_reseed_tests)
        call add_suite(s, n, 'state assignment rules',    run_all_state_assignment_tests)
        call add_suite(s, n, 'atomic prior',              run_all_rec_atomic_prior_tests)
        call add_suite(s, n, 'rec lattice',               run_all_rec_lattice_tests)
        call add_suite(s, n, 'batch accumulation',        run_all_reconstructor_tests)
        call add_suite(s, n, 'wave field',                run_all_wave_field_tests)
        call add_suite(s, n, 'wave imaging',              run_all_wave_imaging_tests)
        call add_suite(s, n, 'wave multislice',           run_all_wave_multislice_tests)
        call add_suite(s, n, 'wave projector',            run_all_wave_projector_tests)
        call add_suite(s, n, 'wave simulation',           run_all_simulator_tests)
    end subroutine suites_reconstruction

    ! registration on the polar Fourier transform, shared by the 2D and 3D searches
    subroutine suites_pftc_align2D3D( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'polar correlation',        run_all_polarft_corr_tests)
        call add_suite(s, n, 'mirrored references',      run_all_polarft_mirr_tests)
        call add_suite(s, n, 'polar shift map',          run_all_polar_shiftmap_tests)
        call add_suite(s, n, 'polar shift map kernel',   run_all_polarft_shiftmap_tests)
        call add_suite(s, n, 'polar shift rows',         run_all_polarft_shiftrows_tests)
        call add_suite(s, n, 'continuous in-plane',      run_all_pftc_inplane_tests)
        call add_suite(s, n, 'polar match',              run_all_polarft_match_tests)
        call add_suite(s, n, 'polar device',             run_all_polarft_mlx_tests)
        call add_suite(s, n, 'polar reference',          run_all_pftc_reference_tests)
        call add_suite(s, n, 'refine3D in-plane state',  run_all_strategy3D_inplane_tests)
        call add_suite(s, n, '2D probability table',     run_all_eul_prob_tab2D_tests)
        call add_suite(s, n, '3D probability table',     run_all_eul_prob_tab_tests)
        call add_suite(s, n, 'fill flow',                run_all_eul_prob_fill_tests)
        call add_suite(s, n, 'matcher memory',           run_all_matcher_memory_tests)
        call add_suite(s, n, 'sigma2 state',             run_all_sigma2_state_tests)
        call add_suite(s, n, 'sigma2 bootstrap',         run_all_sigma2_bootstrap_tests)
        call add_suite(s, n, 'sigma2 anchor',            run_all_sigma2_anchor_tests)
        call add_suite(s, n, 'cavg registration',          run_all_cavg_registration_tests)
        call add_suite(s, n, 'cavgs state match',          run_all_cavgs_state_match_tests)
        call add_suite(s, n, 'solve2D stage rules',        run_all_solve2D_stage_rule_tests)
    end subroutine suites_pftc_align2D3D

    ! nightly: the polar matching tests too heavy for the fast gate: the dense table's fill on the matching device's
    ! stand-in against its block fill and on the GPU, the reference against the host, the device's stages on the GPU,
    ! the nearest-direction table on production-sized grids, the pose network's toy problem
    subroutine suites_lib_polar_matching( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'fill flow matrix',       run_all_eul_prob_fill_matrix_tests)
        call add_suite(s, n, 'polar reference matrix', run_all_pftc_reference_matrix_tests)
        call add_suite(s, n, 'matching device matrix', run_all_polarft_match_device_matrix_tests)
        call add_suite(s, n, 'particle preparation matrix', run_all_ptcl_prep_matrix_tests)
        call add_suite(s, n, 'insertion device matrix', run_all_rec_insert_device_matrix_tests)
        call add_suite(s, n, 'nearest direction table', run_all_strategy3D_inplane_lib_tests)
        call add_suite(s, n, 'HHCNN toy problem',       run_all_hhcnn_lib_tests)
    end subroutine suites_lib_polar_matching

    ! the Cartesian (continuous) 3D registration: the neutral Cartesian Fourier layer (shared
    ! with PCG), the Cartesian calculator and pose optimizer, the Cartesian 3D strategy, and
    ! the pose statistics of the convergence report
    subroutine suites_cart_align3D( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'local startup',   run_all_refine3D_local_tests)
        call add_suite(s, n, 'registration pass', test_registration_pass_skips)
        call add_suite(s, n, 'local staging',   run_all_refine3D_staging_tests)
        call add_suite(s, n, 'startup state', run_all_refine3D_startup_tests)
        call add_suite(s, n, 'Cartesian Fourier', run_all_cartesian_fourier_tests)
        call add_suite(s, n, 'cart calculator',   run_all_cartft_calc_tests)
        call add_suite(s, n, 'pose optimizer',    run_all_cartft_pose_opt_tests)
        call add_suite(s, n, 'pose strategy',     run_all_strategy3D_cont_tests)
        call add_suite(s, n, 'pose statistics',   run_all_convergence_tests)
    end subroutine suites_cart_align3D

    ! nightly: 1 000 simulated 1JYX particles through the Cartesian 3D strategy under both
    ! objectives at lp 8 A and 4 A, minutes; the calculator's single-precision kernels on every seed
    subroutine suites_lib_cart_align3D( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'pose 1JYX recovery', run_all_strategy3D_cont_1jyx_tests)
        call add_suite(s, n, 'single-precision kernel seeds', run_all_cartft_calc_lib_tests)
    end subroutine suites_lib_cart_align3D

    ! SINGLE (nanoparticles, atomic models): the atoms module, the C-alpha candidate search, the
    ! species-discovery numerics and the atomic density model
    subroutine suites_single( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'atoms',          run_all_atoms_tests)
        call add_suite(s, n, 'cif2mrc',        run_all_cif2mrc_tests)
        call add_suite(s, n, 'C-alpha finder', run_all_calpha_finder_tests)
        call add_suite(s, n, 'species',        run_all_nano_species_tests)
        call add_suite(s, n, 'density',        run_all_nano_density_tests)
        call add_suite(s, n, 'tracking denoise', run_all_tseries_denoise_tests)
    end subroutine suites_single

    ! nightly molecular maps and full-particle atomic density fits
    subroutine suites_lib_single( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'pdb2mrc', run_all_pdb2mrc_tests)
        call add_suite(s, n, 'density particles', run_all_nano_density_lib_tests)
        call add_suite(s, n, 'prep4tracking', run_all_tseries_prep4tracking_tests)
    end subroutine suites_lib_single

    ! STREAM stages (src/main/stream/stages), step by step without a queue or waits:
    ! preprocessing, optics assignment, initial analysis, reference picking, particle sieving,
    ! pool 2D, solve 3D, the job sets preprocessing and reference picking run on, the GUI plots
    ! preprocessing fills, the master's GUI commands, metadata store and stage pipes, and the
    ! watcher's history
    subroutine suites_stream( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'preprocessing',      run_all_stream_stage_preprocess_tests)
        call add_suite(s, n, 'optics assignment',  run_all_stream_stage_optics_tests)
        call add_suite(s, n, 'initial analysis',   run_all_stream_stage_initial_analysis_tests)
        call add_suite(s, n, 'reference picking',  run_all_stream_stage_refpick_tests)
        call add_suite(s, n, 'particle sieving',   run_all_stream_stage_sieve_tests)
        call add_suite(s, n, 'pool 2D',            run_all_stream_stage_pool2D_tests)
        call add_suite(s, n, 'pool 2D object',     run_all_stream_pool2D_tests)
        call add_suite(s, n, 'solve 3D',        run_all_stream_stage_solve3D_tests)
        call add_suite(s, n, 'stream master',      run_all_stream_master_tests)
        call add_suite(s, n, 'job sets',           run_all_stream_job_sets_tests)
        call add_suite(s, n, 'meta plots',         run_all_stream_meta_plots_tests)
        call add_suite(s, n, 'stream watcher',     run_all_stream_watcher_tests)
    end subroutine suites_stream

    ! nightly: the stream stages that run in-process, with the arguments the stream gives them
    ! (Ruben's stream tests; optics assignment waits a minute for the stream watcher)
    subroutine suites_lib_stream( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'optics assignment',  run_all_stream_optics_tests)
        call add_suite(s, n, 'picking references', run_all_stream_pickrefs_tests)
        call add_suite(s, n, 'pick and extract',   run_all_stream_pick_extract_tests)
        call add_suite(s, n, 'solve 3D reference docking', run_all_stream_stage_solve3D_lib_tests)
    end subroutine suites_lib_stream

    ! high-level: production stream stages chained without the master. Both cases submit local
    ! worker jobs and compare the recovered multistate maps with their planted volumes.
    subroutine suites_stream_chains( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'sieve to 3D',  run_all_stream_chain_sieve_tests)
        call add_suite(s, n, 'movies to 3D', run_all_stream_chain_movie_tests)
    end subroutine suites_stream_chains

    ! distributed execution: the job controller and the queue-system environment
    subroutine suites_parallel( s, n )
        use simple_memory_monitor,        only: run_all_memory_monitor_tests
        use simple_matcher_ptcl_io,       only: run_all_matcher_ptcl_io_tests
        use simple_resource_plan,         only: run_all_resource_plan_tests
        use simple_omp_loop_start_tester, only: run_all_omp_loop_start_tests
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'qsys control',     run_all_qsys_ctrl_tests)
        call add_suite(s, n, 'qsys environment', run_all_qsys_env_tests)
        call add_suite(s, n, 'qsys resident',    run_all_qsys_resident_tests)
        call add_suite(s, n, 'test tools',       run_all_test_tools_tests)
        call add_suite(s, n, 'compute route',    run_all_compute_route_tests)
        call add_suite(s, n, 'GPU traffic',      run_all_gpu_traffic_tests)
        call add_suite(s, n, 'memory capture',   run_all_memory_monitor_tests)
        call add_suite(s, n, 'particle memory',  run_all_matcher_ptcl_io_tests)
        call add_suite(s, n, 'resource plan',    run_all_resource_plan_tests)
        call add_suite(s, n, 'OpenMP loops',     run_all_omp_loop_start_tests)
    end subroutine suites_parallel

    ! heterogeneity analysis (flex_pca): latent model, state weights, deconvolution,
    ! the PCG M-step operator, the cls_expansion subclass budget and its kernel route
    subroutine suites_heterogeneity( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'flex PCA',          run_all_flex_pca_tests)
        call add_suite(s, n, 'flex probe fit',    run_all_flex_probe_fit_tests)
        call add_suite(s, n, 'flex coupled operator', run_all_flex_coupled_op_tests)
        call add_suite(s, n, 'flex cls_expansion', run_all_flex_cls_expansion_tests)
        call add_suite(s, n, 'flex cls_expansion kernel', run_all_flex_cls_kernel_tests)
    end subroutine suites_heterogeneity

    ! nightly: application-level two-state phantom, deconvolution of 4000 and of 20000 particles at realistic
    ! noise, the PCG M-step operator at box 64, and the twelve-setting PCG solve sweep at box 32
    subroutine suites_lib_heterogeneity( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'flex PCA two-state phantom', run_all_flex_pca_application_tests)
        call add_suite(s, n, 'flex PCA deconvolution 20k', run_all_flex_pca_lib_tests)
        call add_suite(s, n, 'flex coupled operator 64',   run_all_flex_coupled_op_lib_tests)
        call add_suite(s, n, 'flex coupled solve sweep',   run_all_flex_coupled_op_sweep_tests)
    end subroutine suites_lib_heterogeneity

    ! nightly library suite: minutes, full boxes allowed, same assertions and runner
    subroutine suites_lib_reconstruction( s, n )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        call add_suite(s, n, 'half-set',             run_all_rec_halfset_tests)
        call add_suite(s, n, 'sparse sampling',      run_all_rec_sparse_tests)
        call add_suite(s, n, 'addon report docking', run_all_solve3D_addon_dock_tests)
        call add_suite(s, n, 'truth map docking', run_all_truth_docking_tests)
        call add_suite(s, n, 'postprocess', run_all_postprocess_tests)
        call add_suite(s, n, 'postprocess_pdb', run_all_postprocess_pdb_tests)
        call add_suite(s, n, 'fractional reconstruction', run_all_rec3D_service_lib_tests)
        call add_suite(s, n, 'symmetry trailing handoff', run_all_solve3D_symmetry_tests)
        call add_suite(s, n, 'fraction dose export',    run_all_fractionate_model_lib_tests)
        call add_suite(s, n, 'dose filter3D',           run_all_dose_filter3D_tests)
        call add_suite(s, n, 'wave reconstruction',  run_all_rec3D_wave_lib_tests)
        call add_suite(s, n, 'volume programs',      run_all_volops_lib_tests)
        call add_suite(s, n, 'NU label field repeats', run_all_nu_filter_lib_tests)
        call add_suite(s, n, 'wave projector teams',  run_all_wave_projector_lib_tests)
        call add_suite(s, n, 'dose series exposure errors', run_all_dose_series_lib_tests)
        call add_suite(s, n, 'batch accumulation teams', run_all_reconstructor_lib_tests)
    end subroutine suites_lib_reconstruction

    subroutine add_suite( s, n, name, proc, with_arg )
        type(unit_suite), intent(inout) :: s(:)
        integer,          intent(inout) :: n
        character(len=*), intent(in)    :: name
        procedure(no_arg_test), optional :: proc
        procedure(arg_test),    optional :: with_arg
        type(string) :: errstr
        if( n >= size(s) )then
            errstr = 'too many unit sub-suites; raise MAX_SUITES: '//int2str(n)
            THROW_HARD(errstr%to_char())
        endif
        n = n + 1
        s(n)%name = name
        if( present(proc) .eqv. present(with_arg) ) THROW_HARD('a test suite needs exactly one procedure: '//name)
        if( present(proc) ) s(n)%run => proc
        if( present(with_arg) ) s(n)%run_with_arg => with_arg
    end subroutine add_suite

    ! ---- commanders ----------------------------------------------------------

    subroutine exec_test_units( self, cline )
        class(commander_test_units), intent(inout) :: self
        class(cmdline),              intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_core(s, n)
        call suites_ori(s, n)
        call suites_image(s, n)
        call suites_numerics(s, n)
        call suites_project(s, n)
        call suites_motion(s, n)
        call suites_ui(s, n)
        call suites_ipc(s, n)
        call suites_reconstruction(s, n)
        call suites_pftc_align2D3D(s, n)
        call suites_cart_align3D(s, n)
        call suites_heterogeneity(s, n)
        call suites_parallel(s, n)
        call suites_single(s, n)
        call suites_stream(s, n)
        call run_unit_suites('units', cline, s(1:n))
    end subroutine exec_test_units

    subroutine exec_test_unit_core( self, cline )
        class(commander_test_unit_core), intent(inout) :: self
        class(cmdline),                  intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_core(s, n)
        call run_unit_suites('unit_core', cline, s(1:n))
    end subroutine exec_test_unit_core

    subroutine exec_test_unit_ori( self, cline )
        class(commander_test_unit_ori), intent(inout) :: self
        class(cmdline),                 intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_ori(s, n)
        call run_unit_suites('unit_ori', cline, s(1:n))
    end subroutine exec_test_unit_ori

    subroutine exec_test_unit_image( self, cline )
        class(commander_test_unit_image), intent(inout) :: self
        class(cmdline),                   intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_image(s, n)
        call run_unit_suites('unit_image', cline, s(1:n))
    end subroutine exec_test_unit_image

    subroutine exec_test_unit_numerics( self, cline )
        class(commander_test_unit_numerics), intent(inout) :: self
        class(cmdline),                      intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_numerics(s, n)
        call run_unit_suites('unit_numerics', cline, s(1:n))
    end subroutine exec_test_unit_numerics

    subroutine exec_test_unit_project( self, cline )
        class(commander_test_unit_project), intent(inout) :: self
        class(cmdline),                     intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_project(s, n)
        call run_unit_suites('unit_project', cline, s(1:n))
    end subroutine exec_test_unit_project

    subroutine exec_test_unit_motion( self, cline )
        class(commander_test_unit_motion), intent(inout) :: self
        class(cmdline),                    intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_motion(s, n)
        call run_unit_suites('unit_motion', cline, s(1:n))
    end subroutine exec_test_unit_motion

    subroutine exec_test_unit_ui( self, cline )
        class(commander_test_unit_ui), intent(inout) :: self
        class(cmdline),                intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_ui(s, n)
        call run_unit_suites('unit_ui', cline, s(1:n))
    end subroutine exec_test_unit_ui

    subroutine exec_test_unit_ipc( self, cline )
        class(commander_test_unit_ipc), intent(inout) :: self
        class(cmdline),                 intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_ipc(s, n)
        call run_unit_suites('unit_ipc', cline, s(1:n))
    end subroutine exec_test_unit_ipc

    subroutine exec_test_unit_reconstruction( self, cline )
        class(commander_test_unit_reconstruction), intent(inout) :: self
        class(cmdline),                            intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_reconstruction(s, n)
        call run_unit_suites('unit_reconstruction', cline, s(1:n))
    end subroutine exec_test_unit_reconstruction

    subroutine exec_test_unit_pftc_align2D3D( self, cline )
        class(commander_test_unit_pftc_align2D3D), intent(inout) :: self
        class(cmdline),                            intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_pftc_align2D3D(s, n)
        call run_unit_suites('unit_pftc_align2D3D', cline, s(1:n))
    end subroutine exec_test_unit_pftc_align2D3D

    subroutine exec_test_lib_polar_matching( self, cline )
        class(commander_test_lib_polar_matching), intent(inout) :: self
        class(cmdline),                           intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_lib_polar_matching(s, n)
        call run_unit_suites('lib_polar_matching', cline, s(1:n))
    end subroutine exec_test_lib_polar_matching

    subroutine exec_test_unit_cart_align3D( self, cline )
        class(commander_test_unit_cart_align3D), intent(inout) :: self
        class(cmdline),                          intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_cart_align3D(s, n)
        call run_unit_suites('unit_cart_align3D', cline, s(1:n))
    end subroutine exec_test_unit_cart_align3D

    subroutine exec_test_lib_cart_align3D( self, cline )
        class(commander_test_lib_cart_align3D), intent(inout) :: self
        class(cmdline),                         intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_lib_cart_align3D(s, n)
        call run_unit_suites('lib_cart_align3D', cline, s(1:n))
    end subroutine exec_test_lib_cart_align3D

    subroutine exec_test_unit_single( self, cline )
        class(commander_test_unit_single), intent(inout) :: self
        class(cmdline),                    intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_single(s, n)
        call run_unit_suites('unit_single', cline, s(1:n))
    end subroutine exec_test_unit_single

    subroutine exec_test_lib_single( self, cline )
        class(commander_test_lib_single), intent(inout) :: self
        class(cmdline),                   intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_lib_single(s, n)
        call run_unit_suites('lib_single', cline, s(1:n))
    end subroutine exec_test_lib_single

    subroutine exec_test_unit_stream( self, cline )
        class(commander_test_unit_stream), intent(inout) :: self
        class(cmdline),                    intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_stream(s, n)
        call run_unit_suites('unit_stream', cline, s(1:n))
    end subroutine exec_test_unit_stream

    subroutine exec_test_lib_stream( self, cline )
        class(commander_test_lib_stream), intent(inout) :: self
        class(cmdline),                   intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_lib_stream(s, n)
        call run_unit_suites('lib_stream', cline, s(1:n))
    end subroutine exec_test_lib_stream

    subroutine exec_test_stream_chains( self, cline )
        class(commander_test_stream_chains), intent(inout) :: self
        class(cmdline),                      intent(inout) :: cline
        type(unit_suite) :: s(2)
        integer          :: n
        n = 0
        call suites_stream_chains(s, n)
        call run_unit_suites('stream_chains', cline, s(1:n))
    end subroutine exec_test_stream_chains

    subroutine exec_test_unit_parallel( self, cline )
        class(commander_test_unit_parallel), intent(inout) :: self
        class(cmdline),                      intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_parallel(s, n)
        call run_unit_suites('unit_parallel', cline, s(1:n))
    end subroutine exec_test_unit_parallel

    subroutine exec_test_unit_heterogeneity( self, cline )
        class(commander_test_unit_heterogeneity), intent(inout) :: self
        class(cmdline),                           intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_heterogeneity(s, n)
        call run_unit_suites('unit_heterogeneity', cline, s(1:n))
    end subroutine exec_test_unit_heterogeneity

    subroutine exec_test_lib_heterogeneity( self, cline )
        class(commander_test_lib_heterogeneity), intent(inout) :: self
        class(cmdline),                          intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_lib_heterogeneity(s, n)
        call run_unit_suites('lib_heterogeneity', cline, s(1:n))
    end subroutine exec_test_lib_heterogeneity

    subroutine exec_test_lib_reconstruction( self, cline )
        class(commander_test_lib_reconstruction), intent(inout) :: self
        class(cmdline),                           intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        integer          :: n
        n = 0
        call suites_lib_reconstruction(s, n)
        call run_unit_suites('lib_reconstruction', cline, s(1:n))
    end subroutine exec_test_lib_reconstruction

    subroutine exec_test_forked_process( self, cline )
        use simple_qsys_ctrl, only: run_local_submission_tests
        class(commander_test_forked_process), intent(inout) :: self
        class(cmdline),                       intent(inout) :: cline
        type(unit_suite) :: s(5)
        type(string)     :: dir
        integer          :: n
        call run_dispatch_worker_if_requested()
        ! a fixture lane of the resident lane cases serves its master and ends
        if( is_resident_fixture_lane() )then
            dir = '.'
            if( cline%defined('dir') ) dir = cline%get_carg('dir')
            call exit(serve_resident_fixture_lane(dir%to_char()))
        endif
        n = 0
        call add_suite(s, n, 'forked process',   run_all_forked_process_tests)
        call add_suite(s, n, 'stream heartbeat', run_stream_heartbeat_tests)
        call add_suite(s, n, 'test dispatcher',  run_all_test_dispatch_tests)
        call add_suite(s, n, 'local submission', run_local_submission_tests)
        call add_suite(s, n, 'resident lanes',   run_qsys_resident_process_cases)
        call run_unit_suites('forked_process', cline, s(1:n))
    end subroutine exec_test_forked_process

    ! GTK 3 through gtk-fortran: the cairo tile offscreen and a window that closes itself (needs a
    ! display, otherwise skipped); label `platform`
    subroutine exec_test_gtk( self, cline )
        class(commander_test_gtk), intent(inout) :: self
        class(cmdline),            intent(inout) :: cline
        type(unit_suite) :: s(2)
        integer          :: n
        n = 0
        call add_suite(s, n, 'cairo tile', run_all_gtk_tile_tests)
        call add_suite(s, n, 'window',     run_all_gtk_window_tests)
        call run_unit_suites('gtk', cline, s(1:n))
    end subroutine exec_test_gtk

    ! The GPU route on this node: the route's table, the traffic counters, the look at the node under the key
    ! mlx (auto unless given: the CPU route with its reason where no GPU can be used; mlx=yes fails there) and
    ! the calculator's device; label `platform`, registered with USE_MLX
    subroutine exec_test_gpu_route( self, cline )
        class(commander_test_gpu_route), intent(inout) :: self
        class(cmdline),                  intent(inout) :: cline
        type(unit_suite) :: s(MAX_SUITES)
        type(string)     :: key
        integer          :: n
        key = 'auto'
        if( cline%defined('mlx') ) key = cline%get_carg('mlx')
        n = 0
        call add_suite(s, n, 'compute route', run_all_compute_route_tests)
        call add_suite(s, n, 'GPU traffic',   run_all_gpu_traffic_tests)
        call add_suite(s, n, 'polar device',  run_all_polarft_mlx_tests)
        call add_suite(s, n, 'polar matching device', run_all_polarft_match_device_tests)
        call add_suite(s, n, 'projector device', run_all_projector_device_tests)
        call add_suite(s, n, 'particle preparation', run_all_ptcl_prep_tests)
        call add_suite(s, n, 'insertion device', run_all_rec_insert_device_tests)
        call add_suite(s, n, 'continuous view', with_arg=run_gpu_view_tests)
        if( key /= 'auto' .and. key /= 'yes' ) THROW_HARD('mlx must be yes or auto; test=gpu_route')
        call add_suite(s, n, 'PCG reconstruction', with_arg=test_rec_gpu)
        call add_suite(s, n, 'GPU node',           with_arg=test_gpu_node)
        call run_unit_suites('gpu_route', cline, s(1:n), key%to_char())
    end subroutine exec_test_gpu_route

    ! ---- the runner ----------------------------------------------------------

    ! Runs the sub-suites of one area in this process, in its own dated
    ! directory, accumulating failures through simple_test_utils; exits
    ! non-zero if any check failed. `suite=<name>` (from the command line)
    ! runs one sub-suite, and `suite=list` prints the accepted names without
    ! starting a test run; SIMPLE_UNIT_ORDER=reverse walks the table backwards.
    subroutine run_unit_suites( label, cline, suites, arg )
        character(len=*),           intent(in)    :: label
        class(cmdline),             intent(inout) :: cline
        type(unit_suite),           intent(in)    :: suites(:)
        character(len=*), optional, intent(in)    :: arg
        character(8)          :: datestr
        character(len=STDLEN) :: folder
        type(string)          :: original_cwd, report_file, only_suite
        character(len=32)     :: order_env
        logical               :: test_failed, l_reverse
        integer               :: i, isuite, nrun, iostat
        only_suite = ''
        if( cline%defined('suite') )then
            only_suite = cline%get_carg('suite')
            only_suite = suite_id(only_suite%to_char())
        endif
        if( only_suite == 'list' )then
            write(logfhandle,'(A)') 'Available suites for '//trim(label)//':'
            do i = 1, size(suites)
                write(logfhandle,'(A)') '  '//trim(suite_id(suites(i)%name))
            end do
            return
        endif
        call date_and_time(date=datestr)
        folder = 'SIMPLE_TEST_'//trim(label)//'_'//datestr
        call simple_getcwd(original_cwd)
        report_file = original_cwd//'/'//trim(folder)//'/simple_test_'//trim(label)//'_report.txt'
        call simple_mkdir(folder)
        call simple_chdir(folder)
        call reset_test_report(report_file%to_char())
        ! an optional developer switch: read directly so that an unset variable is silent
        call get_environment_variable('SIMPLE_UNIT_ORDER', value=order_env, status=iostat)
        l_reverse = iostat == 0 .and. trim(order_env) == 'reverse'
        nrun = 0
        do i = 1, size(suites)
            isuite = i
            if( l_reverse ) isuite = size(suites) + 1 - i
            if( only_suite%strlen_trim() > 0 )then
                if( .not. (only_suite == suite_id(suites(isuite)%name)) ) cycle
            endif
            ! every sub-suite starts from one fixed seed, so the full run, a focused run
            ! (suite=<name>) and a reversed run draw the same numbers in it; the seed also restarts
            ! the SIMPLE_SEED count of seed_rnd, which production code calls (parameters%new)
            call set_fixed_seed(20260923)
            call begin_test_suite(trim(suites(isuite)%name))
            if( associated(suites(isuite)%run_with_arg) )then
                if( .not. present(arg) ) THROW_HARD('missing argument for suite '//trim(suites(isuite)%name))
                call suites(isuite)%run_with_arg(arg)
            else
                call suites(isuite)%run()
            endif
            call end_test_suite
            nrun = nrun + 1
        end do
        call report_summary(failed=test_failed)
        call simple_chdir(original_cwd%to_char())
        if( nrun == 0 ) THROW_HARD('no sub-suite '//only_suite%to_char()//' in '//trim(label)//'; use suite=list')
        if( test_failed ) error stop 1
        call simple_end('**** SIMPLE_TEST_'//trim(label)//' NORMAL STOP ****')
    end subroutine run_unit_suites

    ! command-line spelling of a sub-suite name: lowercase, blanks and hyphens as underscores,
    ! commas and slashes dropped ('search, sort, locate' -> search_sort_locate, 'stack I/O' ->
    ! stack_io). Only the name up to its last non-blank counts: the stored names are character(32),
    ! and their padding must not become underscores, or suite= matches nothing;
    ! scripts/simple_check.py test_registry applies the same rule to the lists in the test UI
    function suite_id( name ) result( id )
        character(len=*), intent(in) :: name
        character(len=len(name)) :: id, lname
        integer                  :: i, j
        lname = lowercase(adjustl(name))
        id    = ''
        j     = 0
        do i = 1, len_trim(lname)
            select case( lname(i:i) )
                case( ',', '/' )
                    cycle
                case( ' ', '-' )
                    j = j + 1
                    id(j:j) = '_'
                case default
                    j = j + 1
                    id(j:j) = lname(i:i)
            end select
        end do
    end function suite_id

    ! ---- wrappers for test procedures that take arguments -----------------------

    ! ---- local sub-suites (formerly contained in exec_test_units) -----------------

    subroutine test_euler_shift
        type(ori) :: o
        integer   :: i
        real      :: euls(3), euls_shifted(3)
        logical   :: doshift
        call o%new(is_ptcl=.false.)
        do i=1,100000
            euls(1) = ran3()*800.-400.
            euls(2) = ran3()*500-250.
            euls(3) = ran3()*800.-400.
            call o%set_euler(euls)
            euls_shifted = o%get_euler()
            doshift = .false.
            if( euls_shifted(1) < 0. .or. euls_shifted(1) > 360. ) doshift = .true.
            if( euls_shifted(2) < 0. .or. euls_shifted(2) > 180. ) doshift = .true.
            if( euls_shifted(3) < 0. .or. euls_shifted(3) > 360. ) doshift = .true.
            if( doshift ) THROW_HARD('euler shifting does not work!')
        end do
    end subroutine test_euler_shift

end module simple_commanders_test_class
