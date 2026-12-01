!@descr: execution of test highlevel processing commanders
module simple_test_exec_highlevel
use simple_cmdline,                   only: cmdline
use simple_commanders_test_highlevel, only: commander_test_mini_stream, commander_test_simulate_particles, &
                                            commander_test_simulated_workflow, commander_test_pcg_recon, &
                                            commander_test_pcg_precond_bench, &
                                            commander_test_pcg_frac_update, commander_test_rec3D_backends, &
                                            commander_test_solve3D_addon, commander_test_cont_refine3D_1jxy, &
                                            commander_test_cont_refine3D_bench, commander_test_polar_matching_bench, &
                                            commander_test_rec_insert_bench, commander_test_pcg_accum_bench, &
                                            commander_test_pose_student, commander_test_pose_student_bench, &
                                            commander_test_center_ptcls, commander_test_class_student, &
                                            commander_test_particle_sieving_2, &
                                            commander_test_multistate_workflows, &
                                            commander_test_state_fixture, &
                                            commander_generate_solve3D_addon_snapshots, &
                                            commander_test_flex_pca_blobs, &
                                            commander_test_write_state_weights_labels, &
                                            commander_test_write_state_weights_mixed, &
                                            commander_test_nightly, commander_test_profile, commander_test_identity
implicit none

public :: exec_test_highlevel_commander
private

type(commander_test_mini_stream)                 :: xmini_stream
type(commander_test_simulated_workflow)          :: xsimulated_workflow
type(commander_test_simulate_particles)          :: xsimulate_particles
type(commander_test_solve3D_addon)               :: xsolve3D_addon
type(commander_generate_solve3D_addon_snapshots) :: xaddon_snapshots
type(commander_test_cont_refine3D_1jxy)          :: xcont_refine3D_1jxy
type(commander_test_cont_refine3D_bench)         :: xcont_refine3D_bench
type(commander_test_pose_student)                :: xpose_student
type(commander_test_pose_student_bench)          :: xpose_student_bench
type(commander_test_center_ptcls)                :: xcenter_ptcls
type(commander_test_class_student)               :: xclass_student
type(commander_test_particle_sieving_2)          :: xparticle_sieving_2
type(commander_test_polar_matching_bench)        :: xpolar_matching_bench
type(commander_test_rec_insert_bench)            :: xrec_insert_bench
type(commander_test_pcg_accum_bench)             :: xpcg_accum_bench
type(commander_test_multistate_workflows)        :: xmultistate_workflows
type(commander_test_state_fixture)               :: xstate_fixture
type(commander_test_pcg_recon)                   :: xpcg_recon
type(commander_test_pcg_precond_bench)           :: xpcg_precond_bench
type(commander_test_pcg_frac_update)             :: xpcg_frac_update
type(commander_test_rec3D_backends)              :: xrec3D_backends
type(commander_test_flex_pca_blobs)              :: xflex_pca_blobs
type(commander_test_write_state_weights_labels)  :: xwrite_state_weights_labels
type(commander_test_write_state_weights_mixed)   :: xwrite_state_weights_mixed
type(commander_test_nightly)                     :: xnightly
type(commander_test_profile)                     :: xprofile
type(commander_test_identity)                    :: xidentity

contains

    subroutine exec_test_highlevel_commander( which, cline, l_silent, l_did_execute )
        character(len=*),    intent(in)    :: which
        class(cmdline),      intent(inout) :: cline
        logical,             intent(inout) :: l_did_execute
        logical,             intent(out)   :: l_silent
        if( l_did_execute )return
        l_silent      = .false.
        l_did_execute = .true.
        select case(trim(which))
            case( 'mini_stream' )
                call xmini_stream%execute(cline)
            case( 'simulate_particles' )
                call xsimulate_particles%execute(cline)
            case( 'solve3D_addon' )
                call xsolve3D_addon%execute(cline)
            case( 'solve3D_addon_snapshots' )
                call xaddon_snapshots%execute(cline)
            case( 'cont_refine3D_1jxy' )
                call xcont_refine3D_1jxy%execute(cline)
            case( 'cont_refine3D_bench' )
                call xcont_refine3D_bench%execute(cline)
            case( 'pose_student' )
                call xpose_student%execute(cline)
            case( 'pose_student_bench' )
                call xpose_student_bench%execute(cline)
            case( 'center_ptcls' )
                call xcenter_ptcls%execute(cline)
            case( 'class_student' )
                call xclass_student%execute(cline)
            case( 'particle_sieving_2_mini' )
                call xparticle_sieving_2%execute(cline)
            case( 'polar_matching_bench' )
                call xpolar_matching_bench%execute(cline)
            case( 'rec_insert_bench' )
                call xrec_insert_bench%execute(cline)
            case( 'pcg_accum_bench' )
                call xpcg_accum_bench%execute(cline)
            case( 'multistate_workflows' )
                call xmultistate_workflows%execute(cline)
            case( 'state_fixture' )
                call xstate_fixture%execute(cline)
            case( 'simulated_workflow' )
                call xsimulated_workflow%execute(cline)
            case( 'pcg_recon' )
                call xpcg_recon%execute(cline)
            case( 'pcg_precond_bench' )
                call xpcg_precond_bench%execute(cline)
            case( 'pcg_frac_update' )
                call xpcg_frac_update%execute(cline)
            case( 'rec3D_backends' )
                call xrec3D_backends%execute(cline)
            case( 'flex_pca_blobs' )
                call xflex_pca_blobs%execute(cline)
            case( 'write_state_weights_labels' )
                call xwrite_state_weights_labels%execute(cline)
            case( 'write_state_weights_mixed' )
                call xwrite_state_weights_mixed%execute(cline)
            case( 'nightly' )
                call xnightly%execute(cline)
            case( 'profile' )
                call xprofile%execute(cline)
            case( 'identity' )
                call xidentity%execute(cline)
            case default
                l_did_execute = .false.
        end select
    end subroutine exec_test_highlevel_commander

end module simple_test_exec_highlevel
