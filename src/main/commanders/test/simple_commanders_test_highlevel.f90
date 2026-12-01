!@descr: for all highlevel tests
module simple_commanders_test_highlevel
use simple_commanders_api
use simple_commanders_project_core, only: commander_new_project
use simple_commanders_reproject,    only: commander_reproject
use simple_commanders_sim,          only: commander_simulate_particles, commander_simulate_movie
use simple_commanders_solve3D,      only: commander_solve3D
use simple_test_utils,              only: set_fixed_seed
implicit none
#include "simple_local_flags.inc"

type, extends(commander_base) :: commander_test_mini_stream
  contains
    procedure :: execute      => exec_test_mini_stream_quantitative
end type commander_test_mini_stream

type, extends(commander_base) :: commander_test_simulate_particles
  contains
    procedure :: execute      => exec_test_simulate_particles
end type commander_test_simulate_particles

type, extends(commander_base) :: commander_test_solve3D_addon
  contains
    procedure :: execute      => exec_test_solve3D_addon
end type commander_test_solve3D_addon

type, extends(commander_base) :: commander_generate_solve3D_addon_snapshots
    contains
        procedure :: execute      => exec_generate_solve3D_addon_snapshots
end type commander_generate_solve3D_addon_snapshots

type, extends(commander_base) :: commander_test_simulated_workflow
  contains
    procedure :: execute      => exec_test_simulated_workflow
end type commander_test_simulated_workflow

type, extends(commander_base) :: commander_test_pcg_recon
  contains
    procedure :: execute      => exec_test_pcg_recon
end type commander_test_pcg_recon

type, extends(commander_base) :: commander_test_pcg_precond_bench
  contains
    procedure :: execute      => exec_test_pcg_precond_bench
end type commander_test_pcg_precond_bench

type, extends(commander_base) :: commander_test_pcg_frac_update
  contains
    procedure :: execute      => exec_test_pcg_frac_update
end type commander_test_pcg_frac_update

type, extends(commander_base) :: commander_test_rec3D_backends
  contains
    procedure :: execute      => exec_test_rec3D_backends
end type commander_test_rec3D_backends

type, extends(commander_base) :: commander_test_cont_refine3D_1jxy
  contains
    procedure :: execute      => exec_test_cont_refine3D_1jxy
end type commander_test_cont_refine3D_1jxy

type, extends(commander_base) :: commander_test_cont_refine3D_bench
  contains
    procedure :: execute      => exec_test_cont_refine3D_bench
end type commander_test_cont_refine3D_bench

type, extends(commander_base) :: commander_test_pose_student
  contains
    procedure :: execute      => exec_test_pose_student
end type commander_test_pose_student

type, extends(commander_base) :: commander_test_pose_student_bench
  contains
    procedure :: execute      => exec_test_pose_student_bench
end type commander_test_pose_student_bench

type, extends(commander_base) :: commander_test_center_ptcls
  contains
    procedure :: execute      => exec_test_center_ptcls
end type commander_test_center_ptcls

type, extends(commander_base) :: commander_test_class_student
  contains
    procedure :: execute      => exec_test_class_student
end type commander_test_class_student

type, extends(commander_base) :: commander_test_particle_sieving_2
  contains
    procedure :: execute      => exec_test_particle_sieving_2
end type commander_test_particle_sieving_2

type, extends(commander_base) :: commander_test_polar_matching_bench
  contains
    procedure :: execute      => exec_test_polar_matching_bench
end type commander_test_polar_matching_bench

!> the gridding reconstructor's plane insertion timed per team on synthetic planes (measure only)
type, extends(commander_base) :: commander_test_rec_insert_bench
  contains
    procedure :: execute      => exec_test_rec_insert_bench
end type commander_test_rec_insert_bench

!> the PCG reconstructor's batch accumulation timed per team on synthetic planes (measure only)
type, extends(commander_base) :: commander_test_pcg_accum_bench
  contains
    procedure :: execute      => exec_test_pcg_accum_bench
end type commander_test_pcg_accum_bench

type, extends(commander_base) :: commander_test_flex_pca_blobs
  contains
    procedure :: execute      => exec_test_flex_pca_blobs
end type commander_test_flex_pca_blobs

!> test tools: publish a state weight set from the project's hard labels (0/1, equal to the labels;
!! or mixed, 0.7 on the labelled state and 0.3 spread over the others), for weighted reconstruct3D runs
type, extends(commander_base) :: commander_test_write_state_weights_labels
  contains
    procedure :: execute      => exec_test_write_state_weights_labels
end type commander_test_write_state_weights_labels

type, extends(commander_base) :: commander_test_write_state_weights_mixed
  contains
    procedure :: execute      => exec_test_write_state_weights_mixed
end type commander_test_write_state_weights_mixed

!> the whole suite: every correctness entry of the registry once, packed by CPU reservation
type, extends(commander_base) :: commander_test_nightly
  contains
    procedure :: execute      => exec_test_nightly
end type commander_test_nightly

!> a robustness profile: entries over seed offsets and thread counts
type, extends(commander_base) :: commander_test_profile
  contains
    procedure :: execute      => exec_test_profile
end type commander_test_profile

!> the multi-state fixture: its modes, its cache and the declared point groups of its truths
type, extends(commander_base) :: commander_test_state_fixture
  contains
    procedure :: execute      => exec_test_state_fixture
end type commander_test_state_fixture

!> solve3D and refine3D_states with several states against the known states of beta-galactosidase
type, extends(commander_base) :: commander_test_multistate_workflows
  contains
    procedure :: execute      => exec_test_multistate_workflows
end type commander_test_multistate_workflows

!> byte identity of two run directories of one entry
type, extends(commander_base) :: commander_test_identity
  contains
    procedure :: execute      => exec_test_identity
end type commander_test_identity

interface

    module subroutine run_polar_refinement_loop( cline )
        class(cmdline), intent(inout) :: cline
    end subroutine run_polar_refinement_loop

    module subroutine exec_test_nightly( self, cline )
        class(commander_test_nightly), intent(inout) :: self
        class(cmdline),                intent(inout) :: cline
    end subroutine exec_test_nightly

    module subroutine exec_test_profile( self, cline )
        class(commander_test_profile), intent(inout) :: self
        class(cmdline),                intent(inout) :: cline
    end subroutine exec_test_profile

    module subroutine exec_test_state_fixture( self, cline )
        class(commander_test_state_fixture), intent(inout) :: self
        class(cmdline),                      intent(inout) :: cline
    end subroutine exec_test_state_fixture

    module subroutine exec_test_multistate_workflows( self, cline )
        class(commander_test_multistate_workflows), intent(inout) :: self
        class(cmdline),                             intent(inout) :: cline
    end subroutine exec_test_multistate_workflows

    module subroutine exec_test_identity( self, cline )
        class(commander_test_identity), intent(inout) :: self
        class(cmdline),                 intent(inout) :: cline
    end subroutine exec_test_identity

    module subroutine exec_test_mini_stream_quantitative( self, cline )
        class(commander_test_mini_stream), intent(inout) :: self
        class(cmdline),                    intent(inout) :: cline
    end subroutine exec_test_mini_stream_quantitative

    module subroutine exec_test_simulate_particles( self, cline )
        class(commander_test_simulate_particles), intent(inout) :: self
        class(cmdline),                           intent(inout) :: cline
    end subroutine exec_test_simulate_particles

    module subroutine exec_test_simulated_workflow( self, cline )
        class(commander_test_simulated_workflow), intent(inout) :: self
        class(cmdline),                           intent(inout) :: cline
    end subroutine exec_test_simulated_workflow

    module subroutine exec_test_pcg_recon( self, cline )
        class(commander_test_pcg_recon), intent(inout) :: self
        class(cmdline),                  intent(inout) :: cline
    end subroutine exec_test_pcg_recon

    module subroutine exec_test_pcg_precond_bench( self, cline )
        class(commander_test_pcg_precond_bench), intent(inout) :: self
        class(cmdline),                          intent(inout) :: cline
    end subroutine exec_test_pcg_precond_bench

    module subroutine exec_test_pcg_frac_update( self, cline )
        class(commander_test_pcg_frac_update), intent(inout) :: self
        class(cmdline),                        intent(inout) :: cline
    end subroutine exec_test_pcg_frac_update

    module subroutine exec_test_rec3D_backends( self, cline )
        class(commander_test_rec3D_backends), intent(inout) :: self
        class(cmdline),                       intent(inout) :: cline
    end subroutine exec_test_rec3D_backends

    module subroutine exec_test_solve3D_addon( self, cline )
        class(commander_test_solve3D_addon), intent(inout) :: self
        class(cmdline),                      intent(inout) :: cline
    end subroutine exec_test_solve3D_addon

    module subroutine exec_generate_solve3D_addon_snapshots( self, cline )
        class(commander_generate_solve3D_addon_snapshots), intent(inout) :: self
        class(cmdline),                                    intent(inout) :: cline
    end subroutine exec_generate_solve3D_addon_snapshots

    module subroutine exec_test_cont_refine3D_1jxy( self, cline )
        class(commander_test_cont_refine3D_1jxy), intent(inout) :: self
        class(cmdline),                           intent(inout) :: cline
    end subroutine exec_test_cont_refine3D_1jxy

    module subroutine exec_test_cont_refine3D_bench( self, cline )
        class(commander_test_cont_refine3D_bench), intent(inout) :: self
        class(cmdline),                            intent(inout) :: cline
    end subroutine exec_test_cont_refine3D_bench

    module subroutine exec_test_pose_student( self, cline )
        class(commander_test_pose_student), intent(inout) :: self
        class(cmdline),                     intent(inout) :: cline
    end subroutine exec_test_pose_student

    module subroutine exec_test_pose_student_bench( self, cline )
        class(commander_test_pose_student_bench), intent(inout) :: self
        class(cmdline),                           intent(inout) :: cline
    end subroutine exec_test_pose_student_bench

    module subroutine exec_test_center_ptcls( self, cline )
        class(commander_test_center_ptcls), intent(inout) :: self
        class(cmdline),                     intent(inout) :: cline
    end subroutine exec_test_center_ptcls

    module subroutine exec_test_class_student( self, cline )
        class(commander_test_class_student), intent(inout) :: self
        class(cmdline),                      intent(inout) :: cline
    end subroutine exec_test_class_student

    module subroutine exec_test_particle_sieving_2( self, cline )
        class(commander_test_particle_sieving_2), intent(inout) :: self
        class(cmdline),                           intent(inout) :: cline
    end subroutine exec_test_particle_sieving_2

    module subroutine exec_test_polar_matching_bench( self, cline )
        class(commander_test_polar_matching_bench), intent(inout) :: self
        class(cmdline),                             intent(inout) :: cline
    end subroutine exec_test_polar_matching_bench

    module subroutine exec_test_rec_insert_bench( self, cline )
        class(commander_test_rec_insert_bench), intent(inout) :: self
        class(cmdline),                         intent(inout) :: cline
    end subroutine exec_test_rec_insert_bench

    module subroutine exec_test_pcg_accum_bench( self, cline )
        class(commander_test_pcg_accum_bench), intent(inout) :: self
        class(cmdline),                        intent(inout) :: cline
    end subroutine exec_test_pcg_accum_bench

    module subroutine exec_test_flex_pca_blobs( self, cline )
        class(commander_test_flex_pca_blobs), intent(inout) :: self
        class(cmdline),                       intent(inout) :: cline
    end subroutine exec_test_flex_pca_blobs

    module subroutine exec_test_write_state_weights_labels( self, cline )
        class(commander_test_write_state_weights_labels), intent(inout) :: self
        class(cmdline),                                   intent(inout) :: cline
    end subroutine exec_test_write_state_weights_labels

    module subroutine exec_test_write_state_weights_mixed( self, cline )
        class(commander_test_write_state_weights_mixed), intent(inout) :: self
        class(cmdline),                                  intent(inout) :: cline
    end subroutine exec_test_write_state_weights_mixed

end interface

end module simple_commanders_test_highlevel
