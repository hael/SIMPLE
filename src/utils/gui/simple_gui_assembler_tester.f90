!@descr: Unit tests for gui_assembler — lifecycle, hash suppression, the stream heartbeat and all assemble_* procedures
! JSON is pinned by an FNV-1a hash where it is deterministic (no live timestamps); otherwise its
! fixed fields are read back. The heartbeat is assembled from plain stage-status records; reading
! live forked processes into them is tested with the stream master (fork_gui_status).
module simple_gui_assembler_tester
use simple_timer,               only: timer_int_kind
use simple_defs,                only: dp
use simple_gui_metadata_api,    only: gui_metadata_stream_preprocess,                      &
    gui_metadata_micrograph,                             &
    gui_metadata_histogram,                              &
    gui_metadata_timeplot,                               &
    gui_metadata_stream_optics_assignment,               &
    gui_metadata_optics_group,                           &
    gui_metadata_stream_picking,                         &
    gui_metadata_stream_initial_analysis,                &
    gui_metadata_stream_particle_sieving,                &
    gui_metadata_stream_pool2D,                          &
    GUI_METADATA_STREAM_PREPROCESS_TYPE,                 &
    GUI_METADATA_MICROGRAPH_TYPE,                        &
    GUI_METADATA_HISTOGRAM_TYPE,                         &
    GUI_METADATA_STREAM_OPTICS_ASSIGNMENT_TYPE,          &
    GUI_METADATA_OPTICS_GROUP_TYPE,                      &
    GUI_METADATA_STREAM_INITIAL_PICKING_TYPE,            &
    GUI_METADATA_STREAM_REFERENCE_PICKING_TYPE,          &
    GUI_METADATA_STREAM_REFERENCE_PICKING_CLS2D_TYPE,    &
    GUI_METADATA_STREAM_INITIAL_ANALYSIS_TYPE,           &
    GUI_METADATA_STREAM_INITIAL_ANALYSIS_CLS2D_TYPE,     &
    GUI_METADATA_STREAM_PARTICLE_SIEVING_TYPE,           &
    GUI_METADATA_STREAM_PARTICLE_SIEVING_CLS2D_TYPE,     &
    GUI_METADATA_STREAM_PARTICLE_SIEVING_CLS2D_REF_TYPE, &
    GUI_METADATA_STREAM_POOL2D_TYPE,                     &
    GUI_METADATA_STREAM_POOL2D_CLS2D_TYPE,               &
    gui_metadata_stream_snapshot,                 &
    GUI_METADATA_STREAM_POOL2D_SNAPSHOT_TYPE,            &
    gui_metadata_cavg2D,                                 &
    gui_metadata_vol3D,                                  &
    gui_metadata_stream_solve3D_multistate,              &
    GUI_METADATA_STREAM_SOLVE3D_MULTISTATE_TYPE,         &
    GUI_METADATA_STREAM_SOLVE3D_MULTISTATE_REPROJ_TYPE,  &
    GUI_METADATA_STREAM_SOLVE3D_SNAPSHOT_TYPE,           &
    GUI_METADATA_VOL3D_TYPE,                             &
    sprite_sheet_pos
use simple_gui_metadata_api,    only: gui_metadata_project, GUI_METADATA_PROJECT_TYPE
use simple_gui_metadata_api,    only: CK, json_core, json_value
use simple_gui_assembler,       only: gui_assembler, gui_stage_status, GUI_STAGE_STATUS_RUNNING,&
    GUI_STAGE_STATUS_FAILED, GUI_STAGE_STATUS_FINISHED
use simple_gui_project_builder, only: gui_project_builder
use simple_sp_project,          only: sp_project
use simple_test_utils,          only: assert_true, assert_char, assert_int
use simple_string,              only: string
implicit none

public :: run_all_gui_assembler_tests
private
#include "simple_local_flags.inc"

! the stream heartbeat: the job id and the sections every payload carries
integer(timer_int_kind), parameter :: START_2040        = 2224713600_timer_int_kind
integer,                 parameter :: HEARTBEAT_JOB_ID  = 42
integer,                 parameter :: NHEARTBEAT_STAGES = 9
character(len=24),       parameter :: HEARTBEAT_STAGES(NHEARTBEAT_STAGES) = [character(len=24) :: &
    &'preprocessing', 'assign_optics', 'initial_picking', 'opening2D', 'reference_picking', &
    &'particle_sieving', 'pool2D', 'solve3D_multistate', 'master']

contains

    ! Run the complete gui_assembler test suite.
    subroutine run_all_gui_assembler_tests()
        write(*,'(A)') '**** running all gui assembler tests ****'
        call test_new_kill()
        call test_new_kill_reuse()
        call test_set_stoptime()
        call test_clear_hashes()
        call test_batch_heartbeat()
        call test_stream_heartbeat()
        call test_preprocess()
        call test_optics_assignment()
        call test_initial_picking()
        call test_reference_picking()
        call test_initial_analysis()
        call test_particle_sieving()
        call test_pool2D()
        call test_solve3D_multistate()
        call test_project()
    end subroutine run_all_gui_assembler_tests

    !---------------- lifecycle ----------------

    ! Verify that a single new/kill cycle leaves the assembler in a clean state.
    subroutine test_new_kill()
        type(gui_assembler) :: assembler
        write(*,'(A)') 'test_new_kill'
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
    end subroutine test_new_kill

    ! Verify that the assembler can be re-initialised after being killed.
    subroutine test_new_kill_reuse()
        type(gui_assembler) :: assembler
        write(*,'(A)') 'test_new_kill_reuse'
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
        call assembler%new(1)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
    end subroutine test_new_kill_reuse

    ! Verify that set_stoptime can be called without error and the assembler
    ! remains initialised.
    subroutine test_set_stoptime()
        type(gui_assembler) :: assembler
        write(*,'(A)') 'test_set_stoptime'
        call assembler%new(0)
        call assembler%set_stoptime()
        call assert_true(assembler%is_associated(), 'assembler still associated after set_stoptime')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
    end subroutine test_set_stoptime

    !---------------- clear_hashes ----------------

    ! Verify that clear_hashes resets content-hash suppression so that an unchanged
    ! section is retransmitted on the next assembly call.
    subroutine test_clear_hashes()
        type(gui_metadata_micrograph), allocatable :: meta_micrographs(:)
        type(gui_metadata_histogram),  allocatable :: meta_histograms(:)
        type(gui_metadata_timeplot),   allocatable :: meta_timeplots(:)
        type(gui_assembler)                  :: assembler
        type(gui_metadata_stream_preprocess) :: meta_preprocess
        type(string)                         :: json_str1, json_str2, json_str3
        write(*,'(A)') 'test_clear_hashes'
        call meta_preprocess%new(GUI_METADATA_STREAM_PREPROCESS_TYPE)
        call meta_preprocess%set(stage=string('test stage'), movies_imported=100, movies_processed=50, &
                                 movies_rejected=10, movies_rate=5, average_ctf_res=4.0,               &
                                 average_ice_score=0.1, average_astigmatism=0.5,                       &
                                 cutoff_ctf_res=8.0, cutoff_ice_score=0.2, cutoff_astigmatism=0.5)
        call assembler%new(0)
        ! first assembly — section included
        call assembler%assemble_stream_preprocess(meta_preprocess, meta_micrographs, meta_histograms, meta_timeplots)
        json_str1 = assembler%to_string()
        ! second identical assembly — section suppressed (hash unchanged)
        call assembler%assemble_stream_preprocess(meta_preprocess, meta_micrographs, meta_histograms, meta_timeplots)
        json_str2 = assembler%to_string()
        call assert_true(json_str2%strlen() < json_str1%strlen(), 'second identical assembly shorter (suppressed)')
        ! after clear_hashes the section is retransmitted
        call assembler%clear_hashes()
        call assembler%assemble_stream_preprocess(meta_preprocess, meta_micrographs, meta_histograms, meta_timeplots)
        json_str3 = assembler%to_string()
        call assert_true(json_str3%strlen() == json_str1%strlen(), 'assembly after clear_hashes same length as first')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
    end subroutine test_clear_hashes

    !---------------- batch heartbeat assembly ----------------

    ! Assemble a batch_heartbeat JSON payload and verify the section is non-empty
    ! and changes once set_stoptime has been called (status running -> finished).
    ! An exact hash comparison is not possible because the section embeds a live
    ! Unix timestamp and pid.
    subroutine test_batch_heartbeat()
        type(gui_assembler) :: assembler
        type(string)        :: json_str1, json_str2
        write(*,'(A)') 'test_batch_heartbeat'
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%assemble_batch_heartbeat()
        json_str1 = assembler%to_string()
        call assert_true(json_str1%strlen() > 0, 'json length greater than 0')
        call assembler%set_stoptime()
        call assembler%assemble_batch_heartbeat()
        json_str2 = assembler%to_string()
        call assert_true(json_str2%strlen() > 0, 'json length greater than 0')
        call assert_true(json_str1%to_char() /= json_str2%to_char(), 'batch heartbeat differs before/after set_stoptime')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
    end subroutine test_batch_heartbeat

    !---------------- preprocess assembly ----------------

    ! Assemble a stream-preprocess JSON payload from synthetic metadata and verify
    ! its structure is stable via an FNV-1a hash of the serialised output.
    subroutine test_preprocess()
        type(gui_metadata_micrograph), allocatable :: meta_micrographs(:)
        type(gui_metadata_histogram),  allocatable :: meta_histograms(:)
        type(gui_metadata_timeplot),   allocatable :: meta_timeplots(:)
        real,                          allocatable :: labels(:)
        integer,                       allocatable :: data(:)
        type(gui_assembler)                  :: assembler
        type(gui_metadata_stream_preprocess) :: meta_preprocess
        type(string)                         :: json_str, json_hash
        integer                              :: i
        write(*,'(A)') 'test_preprocess'
        call meta_preprocess%new(GUI_METADATA_STREAM_PREPROCESS_TYPE)
        call meta_preprocess%set(stage=string('test stage'), movies_imported=100000, movies_processed=50000, movies_rejected=1000,&
                                 movies_rate=400, average_ctf_res=4.5, average_ice_score=0.15, average_astigmatism=0.75, cutoff_ctf_res=8.0,&
                                 cutoff_ice_score=0.2, cutoff_astigmatism=0.5)
        ! micrographs
        allocate(meta_micrographs(5))
        do i=1, size(meta_micrographs)
            call meta_micrographs(i)%new(GUI_METADATA_MICROGRAPH_TYPE)
        enddo
        call meta_micrographs(1)%set(path=string('/test/path/to/micrograph1.mrc'), dfx=1.0, dfy=1.1, ctfres=0.1, i_max=5, i=1)
        call meta_micrographs(2)%set(path=string('/test/path/to/micrograph2.mrc'), dfx=2.0, dfy=1.2, ctfres=0.2, i_max=5, i=2)
        call meta_micrographs(3)%set(path=string('/test/path/to/micrograph3.mrc'), dfx=3.0, dfy=1.3, ctfres=0.3, i_max=5, i=3)
        call meta_micrographs(4)%set(path=string('/test/path/to/micrograph4.mrc'), dfx=4.0, dfy=1.4, ctfres=0.4, i_max=5, i=4)
        call meta_micrographs(5)%set(path=string('/test/path/to/micrograph5.mrc'), dfx=5.0, dfy=1.5, ctfres=0.5, i_max=5, i=5)
        ! histograms
        allocate(meta_histograms(5), labels(10), data(10))
        do i=1, 10
            labels(i) = 1.0/i
            data(i)   = i
        enddo
        do i=1, size(meta_histograms)
            call meta_histograms(i)%new(GUI_METADATA_HISTOGRAM_TYPE)
        enddo
        call meta_histograms(1)%set(name=string('histogram1'), labels=labels, data=data)
        call meta_histograms(2)%set(name=string('histogram2'), labels=labels, data=data)
        call meta_histograms(3)%set(name=string('histogram3'), labels=labels, data=data)
        call meta_histograms(4)%set(name=string('histogram4'), labels=labels, data=data)
        call meta_histograms(5)%set(name=string('histogram5'), labels=labels, data=data)
        ! timeplots
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%assemble_stream_preprocess(meta_preprocess, meta_micrographs, meta_histograms, meta_timeplots)
        json_str = assembler%to_string()
        call assert_true(json_str%strlen() > 0, 'json length greater that 0')
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), 'DE931F774EBE58C2', 'assembler json hash matches')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
        deallocate(meta_micrographs, meta_histograms, labels, data)
    end subroutine test_preprocess

    !---------------- optics assignment assembly ----------------

    ! Assemble a stream optics-assignment JSON payload from synthetic metadata and
    ! verify the section is non-empty. An exact hash comparison is not possible
    ! because the section now embeds a live Unix timestamp (last_import_time).
    subroutine test_optics_assignment()
        type(gui_metadata_optics_group), allocatable :: meta_optics_groups(:)
        real,                            allocatable :: xshifts(:), yshifts(:)
        type(gui_assembler)                         :: assembler
        type(gui_metadata_stream_optics_assignment) :: meta_optics_assignment
        type(string)                                :: json_str
        integer                                     :: i
        write(*,'(A)') 'test_optics_assignment'
        allocate(xshifts(10), yshifts(10))
        do i=1, 10
            xshifts(i) = 1.0/i
            yshifts(i) = i
        enddo
        call meta_optics_assignment%new(GUI_METADATA_STREAM_OPTICS_ASSIGNMENT_TYPE)
        call meta_optics_assignment%set(stage=string('test stage'), micrographs_assigned=100, optics_groups_assigned=5, micrographs_imported=200)
        allocate(meta_optics_groups(5))
        do i=1, size(meta_optics_groups)
            call meta_optics_groups(i)%new(GUI_METADATA_OPTICS_GROUP_TYPE)
            call meta_optics_groups(i)%set(i=i, i_max=size(meta_optics_groups), xshifts=xshifts, yshifts=yshifts, n_shifts=size(xshifts))
        enddo
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%assemble_stream_optics_assignment(meta_optics_assignment, meta_optics_groups)
        json_str = assembler%to_string()
        call assert_true(json_str%strlen() > 0, 'json length greater than 0')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
        deallocate(xshifts, yshifts)
    end subroutine test_optics_assignment

    !---------------- initial picking assembly ----------------

    ! Assemble a stream initial-picking JSON payload from synthetic metadata and
    ! verify the section is non-empty.  An exact hash comparison is not possible
    ! because the section embeds a live Unix timestamp (last_micrograph_imported).
    subroutine test_initial_picking()
        type(gui_metadata_micrograph), allocatable :: meta_micrographs(:)
        type(gui_assembler)               :: assembler
        type(gui_metadata_stream_picking) :: meta_initial_picking
        type(string)                      :: json_str
        integer                           :: i
        write(*,'(A)') 'test_initial_picking'
        call meta_initial_picking%new(GUI_METADATA_STREAM_INITIAL_PICKING_TYPE)
        call meta_initial_picking%set(stage=string('test stage'), micrographs_imported=200, &
                                      micrographs_accepted=180, particles_extracted=36000, box_size=256)
        allocate(meta_micrographs(3))
        do i=1, size(meta_micrographs)
            call meta_micrographs(i)%new(GUI_METADATA_MICROGRAPH_TYPE)
        enddo
        call meta_micrographs(1)%set(path=string('/test/path/mic1.mrc'), dfx=1.0, dfy=1.1, ctfres=3.5, i_max=3, i=1)
        call meta_micrographs(2)%set(path=string('/test/path/mic2.mrc'), dfx=2.0, dfy=1.2, ctfres=4.0, i_max=3, i=2)
        call meta_micrographs(3)%set(path=string('/test/path/mic3.mrc'), dfx=3.0, dfy=1.3, ctfres=4.5, i_max=3, i=3)
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%assemble_stream_initial_picking(meta_initial_picking, meta_micrographs)
        json_str = assembler%to_string()
        call assert_true(json_str%strlen() > 0, 'json length greater than 0')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
        deallocate(meta_micrographs)
    end subroutine test_initial_picking

    !---------------- reference picking assembly ----------------

    ! Assemble a stream reference-picking JSON payload from synthetic metadata and
    ! verify the section is non-empty.  An exact hash comparison is not possible
    ! because the section embeds a live Unix timestamp (last_micrograph_imported).
    subroutine test_reference_picking()
        type(gui_metadata_micrograph), allocatable :: meta_micrographs(:)
        type(gui_metadata_cavg2D),     allocatable :: meta_cavgs2D(:)
        type(gui_assembler)               :: assembler
        type(gui_metadata_stream_picking) :: meta_reference_picking
        type(string)                      :: json_str
        integer                           :: i
        write(*,'(A)') 'test_reference_picking'
        call meta_reference_picking%new(GUI_METADATA_STREAM_REFERENCE_PICKING_TYPE)
        call meta_reference_picking%set(stage=string('test stage'), micrographs_imported=200, &
                                        micrographs_accepted=180, particles_extracted=36000, box_size=256)
        allocate(meta_micrographs(3))
        do i=1, size(meta_micrographs)
            call meta_micrographs(i)%new(GUI_METADATA_MICROGRAPH_TYPE)
        enddo
        call meta_micrographs(1)%set(path=string('/test/path/mic1.mrc'), dfx=1.0, dfy=1.1, ctfres=3.5, i_max=3, i=1)
        call meta_micrographs(2)%set(path=string('/test/path/mic2.mrc'), dfx=2.0, dfy=1.2, ctfres=4.0, i_max=3, i=2)
        call meta_micrographs(3)%set(path=string('/test/path/mic3.mrc'), dfx=3.0, dfy=1.3, ctfres=4.5, i_max=3, i=3)
        allocate(meta_cavgs2D(3))
        do i=1, size(meta_cavgs2D)
            call meta_cavgs2D(i)%new(GUI_METADATA_STREAM_REFERENCE_PICKING_CLS2D_TYPE)
        enddo
        call meta_cavgs2D(1)%set(path=string('/test/path/ref.jpeg'), mrcpath=string('/test/path/ref.mrc'), &
                                 idx=1, sprite=sprite_sheet_pos(x=0.0,  y=0.0, h=256, w=768), i=1, i_max=3)
        call meta_cavgs2D(2)%set(path=string('/test/path/ref.jpeg'), mrcpath=string('/test/path/ref.mrc'), &
                                 idx=2, sprite=sprite_sheet_pos(x=33.3, y=0.0, h=256, w=768), i=2, i_max=3)
        call meta_cavgs2D(3)%set(path=string('/test/path/ref.jpeg'), mrcpath=string('/test/path/ref.mrc'), &
                                 idx=3, sprite=sprite_sheet_pos(x=66.6, y=0.0, h=256, w=768), i=3, i_max=3)
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%assemble_stream_reference_picking(meta_reference_picking, meta_micrographs, meta_cavgs2D)
        json_str = assembler%to_string()
        call assert_true(json_str%strlen() > 0, 'json length greater than 0')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
        deallocate(meta_micrographs, meta_cavgs2D)
    end subroutine test_reference_picking

    !---------------- initial analysis assembly ----------------

    ! Assemble a stream initial analysis JSON payload from synthetic metadata and verify
    ! the section is non-empty.  An exact hash comparison is not possible because
    ! the section embeds a live Unix timestamp (last_particles_imported).
    subroutine test_initial_analysis()
        type(gui_metadata_cavg2D), allocatable :: meta_cavgs2D(:), meta_final_cavgs2D(:)
        type(gui_assembler)                        :: assembler
        type(gui_metadata_stream_initial_analysis) :: meta_initial_analysis
        type(string)                               :: json_str
        integer                                    :: i
        write(*,'(A)') 'test_initial_analysis'
        call meta_initial_analysis%new(GUI_METADATA_STREAM_INITIAL_ANALYSIS_TYPE)
        call meta_initial_analysis%set(stage=string('test stage'), particles_imported=50000, &
                                particles_accepted=42000, mask_diam=160, box_size=256, mask_scale=0.75, cycle=2)
        allocate(meta_cavgs2D(3))
        do i=1, size(meta_cavgs2D)
            call meta_cavgs2D(i)%new(GUI_METADATA_STREAM_INITIAL_ANALYSIS_CLS2D_TYPE)
        enddo
        call meta_cavgs2D(1)%set(path=string('/test/path/cls.jpeg'), mrcpath=string('/test/path/cls.mrc'), &
                                 idx=1, sprite=sprite_sheet_pos(x=0.0,  y=0.0, h=256, w=768), i=1, i_max=3)
        call meta_cavgs2D(2)%set(path=string('/test/path/cls.jpeg'), mrcpath=string('/test/path/cls.mrc'), &
                                 idx=2, sprite=sprite_sheet_pos(x=33.3, y=0.0, h=256, w=768), i=2, i_max=3)
        call meta_cavgs2D(3)%set(path=string('/test/path/cls.jpeg'), mrcpath=string('/test/path/cls.mrc'), &
                                 idx=3, sprite=sprite_sheet_pos(x=66.6, y=0.0, h=256, w=768), i=3, i_max=3)
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%assemble_stream_initial_analysis(meta_initial_analysis, meta_cavgs2D, meta_final_cavgs2D)
        json_str = assembler%to_string()
        call assert_true(json_str%strlen() > 0, 'json length greater than 0')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
        deallocate(meta_cavgs2D)
    end subroutine test_initial_analysis

    !---------------- particle sieving assembly ----------------

    ! Assemble a stream particle-sieving JSON payload from synthetic metadata and
    ! verify the section is non-empty.  An exact hash comparison is not possible
    ! because the section embeds a live Unix timestamp (last_import_time).
    subroutine test_particle_sieving()
        type(gui_metadata_cavg2D), allocatable :: meta_ref_cavgs(:)
        type(gui_metadata_cavg2D), allocatable :: meta_latest_cavgs2D(:)
        type(gui_assembler)                        :: assembler
        type(gui_metadata_stream_particle_sieving) :: meta_particle_sieving
        type(string)                               :: json_str
        integer                                    :: i
        write(*,'(A)') 'test_particle_sieving'
        call meta_particle_sieving%new(GUI_METADATA_STREAM_PARTICLE_SIEVING_TYPE)
        call meta_particle_sieving%set(stage=string('sieving'), particles_imported=10000, &
                                       particles_accepted=8000, particles_rejected=2000)
        ! reference class averages
        allocate(meta_ref_cavgs(3))
        do i=1, size(meta_ref_cavgs)
            call meta_ref_cavgs(i)%new(GUI_METADATA_STREAM_PARTICLE_SIEVING_CLS2D_REF_TYPE)
        enddo
        call meta_ref_cavgs(1)%set(path=string('/test/path/ref.jpeg'), mrcpath=string('/test/path/ref.mrc'), &
                                   idx=1, sprite=sprite_sheet_pos(x=0.0,  y=0.0, h=256, w=768), i=1, i_max=3)
        call meta_ref_cavgs(2)%set(path=string('/test/path/ref.jpeg'), mrcpath=string('/test/path/ref.mrc'), &
                                   idx=2, sprite=sprite_sheet_pos(x=33.3, y=0.0, h=256, w=768), i=2, i_max=3)
        call meta_ref_cavgs(3)%set(path=string('/test/path/ref.jpeg'), mrcpath=string('/test/path/ref.mrc'), &
                                   idx=3, sprite=sprite_sheet_pos(x=66.6, y=0.0, h=256, w=768), i=3, i_max=3)
        ! latest class averages
        allocate(meta_latest_cavgs2D(3))
        do i=1, size(meta_latest_cavgs2D)
            call meta_latest_cavgs2D(i)%new(GUI_METADATA_STREAM_PARTICLE_SIEVING_CLS2D_TYPE)
        enddo
        call meta_latest_cavgs2D(1)%set(path=string('/test/path/cls.jpeg'), mrcpath=string('/test/path/cls.mrc'), &
                                        idx=1, sprite=sprite_sheet_pos(x=0.0,  y=0.0, h=256, w=768), i=1, i_max=3)
        call meta_latest_cavgs2D(2)%set(path=string('/test/path/cls.jpeg'), mrcpath=string('/test/path/cls.mrc'), &
                                        idx=2, sprite=sprite_sheet_pos(x=33.3, y=0.0, h=256, w=768), i=2, i_max=3)
        call meta_latest_cavgs2D(3)%set(path=string('/test/path/cls.jpeg'), mrcpath=string('/test/path/cls.mrc'), &
                                        idx=3, sprite=sprite_sheet_pos(x=66.6, y=0.0, h=256, w=768), i=3, i_max=3)
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%assemble_stream_particle_sieving(meta_particle_sieving, meta_latest_cavgs2D, meta_ref_cavgs)
        json_str = assembler%to_string()
        call assert_true(json_str%strlen() > 0, 'json length greater than 0')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
        deallocate(meta_ref_cavgs, meta_latest_cavgs2D)
    end subroutine test_particle_sieving

    !---------------- pool2D assembly ----------------

    ! Assemble a stream pool-2D JSON payload from synthetic metadata and verify
    ! the section is non-empty.  An exact hash comparison is not possible because
    ! the section embeds a live Unix timestamp (last_import_time).
    subroutine test_pool2D()
        type(gui_metadata_cavg2D), allocatable :: meta_latest_cavgs2D(:)
        type(gui_assembler)                :: assembler
        type(gui_metadata_stream_pool2D)   :: meta_pool2D
        type(gui_metadata_stream_snapshot) :: meta_snapshot
        type(string)                       :: json_str
        integer                            :: i
        write(*,'(A)') 'test_pool2D'
        call meta_pool2D%new(GUI_METADATA_STREAM_POOL2D_TYPE)
        call meta_pool2D%set(stage=string('pool2D'), iteration=3, particles_imported=20000, &
                             particles_accepted=16000, particles_rejected=4000, mskdiam=180, mskscale=0.5, resolution=3.5)
        call meta_snapshot%new(GUI_METADATA_STREAM_POOL2D_SNAPSHOT_TYPE)
        call meta_snapshot%set(id=3, snapshot_filename=string('snapshot_3.simple'), snapshot_nptcls=16000)
        allocate(meta_latest_cavgs2D(3))
        do i=1, size(meta_latest_cavgs2D)
            call meta_latest_cavgs2D(i)%new(GUI_METADATA_STREAM_POOL2D_CLS2D_TYPE)
        enddo
        call meta_latest_cavgs2D(1)%set(path=string('/test/path/cls.jpeg'), mrcpath=string('/test/path/cls.mrc'), &
                                        idx=1, sprite=sprite_sheet_pos(x=0.0,  y=0.0, h=256, w=768), i=1, i_max=3)
        call meta_latest_cavgs2D(2)%set(path=string('/test/path/cls.jpeg'), mrcpath=string('/test/path/cls.mrc'), &
                                        idx=2, sprite=sprite_sheet_pos(x=33.3, y=0.0, h=256, w=768), i=2, i_max=3)
        call meta_latest_cavgs2D(3)%set(path=string('/test/path/cls.jpeg'), mrcpath=string('/test/path/cls.mrc'), &
                                        idx=3, sprite=sprite_sheet_pos(x=66.6, y=0.0, h=256, w=768), i=3, i_max=3)
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%assemble_stream_pool2D(meta_pool2D, meta_latest_cavgs2D, meta_snapshot)
        json_str = assembler%to_string()
        call assert_true(json_str%strlen() > 0, 'json length greater than 0')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
        deallocate(meta_latest_cavgs2D)
    end subroutine test_pool2D

    !---------------- solve3D_multistate assembly ----------------

    ! Assemble a multistate solve3D JSON payload with a per-state 'state_volumes' vol3D array, the
    ! reprojection tiles of state 1 and a 3D snapshot report, and read back where they land: the
    ! tiles nested in the entry of their state, none in the entry of a state without tiles, and the
    ! snapshot with its states under 'snapshot'.
    subroutine test_solve3D_multistate()
        type(gui_metadata_vol3D),  allocatable :: meta_states_vol3D(:)
        type(gui_metadata_cavg2D), allocatable :: meta_reprojtiles(:)
        type(gui_assembler)                          :: assembler
        type(gui_metadata_stream_solve3D_multistate) :: meta_solve3D_multistate
        type(gui_metadata_stream_snapshot)           :: meta_snapshot
        type(string)                                 :: json_str
        integer                                      :: i
        write(*,'(A)') 'test_solve3D_multistate'
        call meta_solve3D_multistate%new(GUI_METADATA_STREAM_SOLVE3D_MULTISTATE_TYPE)
        call meta_solve3D_multistate%set(stage=string('refine3D'), solve3D_stage=1, refine_iteration=5, &
                                            nstates=2, particles_imported=20000, particles_at_last_refine=18000, &
                                            resolution=3.5)
        allocate(meta_states_vol3D(2))
        do i=1, size(meta_states_vol3D)
            call meta_states_vol3D(i)%new(GUI_METADATA_VOL3D_TYPE)
        enddo
        call meta_states_vol3D(1)%set(reprojpath=string('/test/path/reproj_state01.mrc'), volpath=string('/test/path/vol_state01.mrc'), &
                                      pprocpath=string('/test/path/vol_state01_pproc.mrc'), lppath=string('/test/path/vol_state01_lp.mrc'), &
                                      pprocmirrpath=string('/test/path/vol_state01_pproc_mirr.mrc'), state=1, box=256, smpd=1.5, &
                                      i=1, i_max=2, res0143=3.5, res05=6.5, pop=9000)
        call meta_states_vol3D(2)%set(reprojpath=string('/test/path/reproj_state02.mrc'), volpath=string('/test/path/vol_state02.mrc'), &
                                      pprocpath=string('/test/path/vol_state02_pproc.mrc'), lppath=string('/test/path/vol_state02_lp.mrc'), &
                                      pprocmirrpath=string('/test/path/vol_state02_pproc_mirr.mrc'), state=2, box=256, smpd=1.5, &
                                      i=2, i_max=2, res0143=4.5, res05=7.5, pop=9000)
        ! three tiles of state 1 (idx is the state)
        allocate(meta_reprojtiles(3))
        do i=1, size(meta_reprojtiles)
            call meta_reprojtiles(i)%new(GUI_METADATA_STREAM_SOLVE3D_MULTISTATE_REPROJ_TYPE)
            call meta_reprojtiles(i)%set(path=string('/test/path/reprojs_state01.jpg'), mrcpath=string('/test/path/vol_state01.mrc'), &
                                         idx=1, sprite=sprite_sheet_pos(x=real(i-1)*50., y=0.0, h=100, w=300), i=i, i_max=3)
        enddo
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call meta_snapshot%new(GUI_METADATA_STREAM_SOLVE3D_SNAPSHOT_TYPE)
        call meta_snapshot%set(id=2, snapshot_filename=string('/test/path/snapshots/snapshot_2/snapshot_2.simple'),&
                              &snapshot_nptcls=12000, states=[1, 3])
        call assembler%assemble_stream_solve3D_multistate(meta_solve3D_multistate, meta_snapshot, meta_states_vol3D, meta_reprojtiles)
        json_str = assembler%to_string()
        call assert_int(2, json_count(json_str, 'solve3D_multistate.state_volumes'),                 'one entry per state volume')
        call assert_int(1, json_int(json_str, 'solve3D_multistate.state_volumes(1).state'),          'the first is state 1')
        call assert_int(3, json_count(json_str, 'solve3D_multistate.state_volumes(1).reprojtiles'),  'state 1 holds its three tiles')
        call assert_int(-1, json_count(json_str, 'solve3D_multistate.state_volumes(2).reprojtiles'), 'state 2 has no tiles array')
        call assert_int(2,     json_int(json_str,   'solve3D_multistate.snapshot.id'),              'the 3D snapshot report')
        call assert_int(12000, json_int(json_str,   'solve3D_multistate.snapshot.snapshot_nptcls'), 'with its particles')
        call assert_int(2,     json_count(json_str, 'solve3D_multistate.snapshot.states'),          'and its two states')
        call assert_int(3,     json_int(json_str,   'solve3D_multistate.snapshot.states(2)'),       'the second being state 3')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
        deallocate(meta_states_vol3D, meta_reprojtiles)
    end subroutine test_solve3D_multistate

    !---------------- project assembly ----------------

    ! Build a minimal project, fill gui_metadata_project through the project builder, and read
    ! the assembled project section's fixed fields back. The builder's build leaves the record
    ! alone (the communicator runs it outside the metadata lock); its apply fills it. An exact hash
    ! comparison is not possible because the section embeds a live Unix timestamp (created).
    subroutine test_project()
        type(gui_assembler)        :: assembler
        type(gui_metadata_project) :: meta_project_inmem
        type(gui_project_builder)  :: builder
        type(sp_project)           :: proj
        type(string)               :: projfile, projname, json_str
        integer                    :: nmics, nstks, nptcls
        integer(timer_int_kind)    :: created
        write(*,'(A)') 'test_project'
        projfile = 'gui_assembler_tester_project.simple'
        call proj%os_mic%new(2, is_ptcl=.false.)
        call proj%os_ptcl2D%new(10, is_ptcl=.true.)
        call proj%update_projinfo(projfile)
        call meta_project_inmem%new(GUI_METADATA_PROJECT_TYPE)
        call builder%build(proj, 'all', 1, .false.)
        call assert_true(.not. meta_project_inmem%assigned(), 'build leaves the record alone')
        call builder%apply(meta_project_inmem)
        call builder%kill()
        call assert_true(meta_project_inmem%get(projname, projfile, nmics, nstks, nptcls, created), &
            &'meta_project_inmem assigned')
        call assert_int(2,  nmics,  'meta_project_inmem nmics from in-memory project')
        call assert_int(10, nptcls, 'meta_project_inmem nptcls from in-memory project')
        call proj%kill
        call assembler%new(0)
        call assert_true(assembler%is_associated(), 'assembler json associated')
        call assembler%assemble_batch_metadata(meta_project_inmem)
        json_str = assembler%to_string()
        call assert_int(2,  json_int(json_str, 'project_metadata.nmics'),  'the section holds the micrograph count')
        call assert_int(10, json_int(json_str, 'project_metadata.nptcls'), 'and the particle count')
        call assert_true(json_time(json_str, 'project_metadata.created') == created, 'and the time the record was made')
        call assembler%kill()
        call assert_true(.not.assembler%is_associated(), 'assembler json destroyed')
        call meta_project_inmem%kill()
    end subroutine test_project

    !---------------- stream heartbeat ----------------

    ! The stream heartbeat from stage-status records: while the stages run, every stage and the
    ! master report 'running' with pid and start time but no stop time; once they have finished,
    ! 'finished' with a stop time. A failed stage beside running ones makes the master report an error.
    subroutine test_stream_heartbeat()
        type(gui_assembler)    :: assembler
        type(gui_stage_status) :: running, finished, failed
        type(string)           :: payload
        write(*,'(A)') 'test_stream_heartbeat'
        running  = gui_stage_status(pid=4242, queuetime=100, starttime=101, failtime=0,   stoptime=0,   status=GUI_STAGE_STATUS_RUNNING)
        finished = gui_stage_status(pid=4242, queuetime=100, starttime=101, failtime=0,   stoptime=200, status=GUI_STAGE_STATUS_FINISHED)
        failed   = gui_stage_status(pid=4242, queuetime=100, starttime=101, failtime=150, stoptime=0,   status=GUI_STAGE_STATUS_FAILED)
        running%starttime = START_2040
        finished%starttime = START_2040
        finished%stoptime = START_2040 + 99
        call assembler%new(HEARTBEAT_JOB_ID)
        call assembler%assemble_stream_heartbeat(running, running, running, running, running, running, running)
        payload = assembler%to_string()
        call assert_char('', heartbeat_mismatch(payload, 'running'), &
            &'running heartbeat: every stage and the master running, with pid and start time, no stop time')
        call assembler%assemble_stream_heartbeat(running, failed, running, running, running, running, running)
        payload = assembler%to_string()
        call assert_char('failed', json_str_field(payload, 'stream_heartbeat.assign_optics.status'), 'the failed stage reports it')
        call assert_char('error',  json_str_field(payload, 'stream_heartbeat.master.status'),        'and the master an error')
        call assembler%set_stoptime()
        call assembler%assemble_stream_heartbeat(finished, finished, finished, finished, finished, finished, finished)
        payload = assembler%to_string()
        call assert_char('', heartbeat_mismatch(payload, 'finished'), &
            &'finished heartbeat: every stage and the master finished, with pid, start and stop time')
        call assembler%kill()
    end subroutine test_stream_heartbeat

    ! '' when the payload carries the job id and, for every stage and the master,
    ! the expected status, a positive pid and start time, and a stop time that is 0
    ! while running and positive once finished; otherwise the first field that does not
    function heartbeat_mismatch( payload, expected_status ) result( what )
        type(string),     intent(in) :: payload
        character(len=*), intent(in) :: expected_status
        character(len=:),         allocatable :: what
        type(json_value),         pointer     :: root
        character(kind=CK,len=:), allocatable :: actual_status
        character(len=:),         allocatable :: path
        type(json_core) :: json
        integer         :: i, job_id, pid
        real(dp)        :: starttime, stoptime
        logical         :: found
        nullify(root)
        call json%initialize()
        call json%parse(root, payload%to_char())
        if( json%failed() .or. .not. associated(root) )then
            what = 'the payload does not parse'
            if( associated(root) ) call json%destroy(root)
            return
        endif
        what = ''
        call json%get(root, 'jobid', job_id, found)
        if( .not. found )then
            what = 'jobid missing'
        else if( job_id /= HEARTBEAT_JOB_ID )then
            what = 'jobid'
        endif
        do i = 1, NHEARTBEAT_STAGES
            if( len(what) > 0 ) exit
            path = 'stream_heartbeat.'//trim(HEARTBEAT_STAGES(i))
            call json%get(root, path//'.status', actual_status, found)
            if( .not. found )then
                what = path//'.status missing'
            else if( actual_status /= expected_status )then
                what = path//'.status '//actual_status
            endif
            if( len(what) > 0 ) exit
            call json%get(root, path//'.pid', pid, found)
            if( .not. found .or. pid <= 0 ) what = path//'.pid'
            if( len(what) > 0 ) exit
            call json%get(root, path//'.starttime', starttime, found)
            if( .not. found .or. starttime <= 0 ) what = path//'.starttime'
            if( i < NHEARTBEAT_STAGES .and. found )then
                if( nint(starttime, timer_int_kind) /= START_2040 ) what = path//'.starttime truncated'
            endif
            if( len(what) > 0 ) exit
            call json%get(root, path//'.stoptime', stoptime, found)
            if( .not. found )then
                what = path//'.stoptime missing'
            else if( expected_status == 'running' .and. abs(stoptime) >= 0.5_dp )then
                what = path//'.stoptime set while running'
            else if( expected_status == 'finished' .and. stoptime <= 0 )then
                what = path//'.stoptime not set when finished'
            else if( expected_status == 'finished' .and. i < NHEARTBEAT_STAGES )then
                if( nint(stoptime, timer_int_kind) /= START_2040 + 99 ) what = path//'.stoptime truncated'
            endif
        enddo
        call json%destroy(root)
    end function heartbeat_mismatch

    !---------------- reading the payload back ----------------

    ! JSON numbers use real64 for Unix times because json-fortran has 32-bit integers.
    integer(timer_int_kind) function json_time( payload, path )
        type(string),     intent(in) :: payload
        character(len=*), intent(in) :: path
        type(json_value), pointer :: root
        type(json_core) :: json
        logical         :: found
        real(dp)        :: seconds
        json_time = -1
        call parse_payload(json, root, payload)
        if( .not. associated(root) ) return
        call json%get(root, path, seconds, found)
        if( found ) json_time = nint(seconds, timer_int_kind)
        call json%destroy(root)
    end function json_time

    ! The integer at `path` of payload; -1 when there is none
    function json_int( payload, path ) result( val )
        type(string),     intent(in) :: payload
        character(len=*), intent(in) :: path
        type(json_value), pointer :: root
        integer         :: val
        type(json_core) :: json
        logical         :: found
        val = -1
        call parse_payload(json, root, payload)
        if( .not. associated(root) ) return
        call json%get(root, path, val, found)
        if( .not. found ) val = -1
        call json%destroy(root)
    end function json_int

    ! The string at `path` of payload; '' when there is none
    function json_str_field( payload, path ) result( val )
        type(string),     intent(in) :: payload
        character(len=*), intent(in) :: path
        character(len=:),         allocatable :: val
        character(kind=CK,len=:), allocatable :: cval
        type(json_value),         pointer     :: root
        type(json_core) :: json
        logical         :: found
        val = ''
        call parse_payload(json, root, payload)
        if( .not. associated(root) ) return
        call json%get(root, path, cval, found)
        if( found .and. allocated(cval) ) val = cval
        call json%destroy(root)
    end function json_str_field

    ! The number of children at `path` of payload; -1 when there is nothing there
    function json_count( payload, path ) result( n )
        type(string),     intent(in) :: payload
        character(len=*), intent(in) :: path
        type(json_value), pointer :: root, node
        integer         :: n
        type(json_core) :: json
        logical         :: found
        n = -1
        call parse_payload(json, root, payload)
        if( .not. associated(root) ) return
        nullify(node)
        call json%get(root, path, node, found)
        if( found .and. associated(node) ) n = json%count(node)
        call json%destroy(root)
    end function json_count

    subroutine parse_payload( json, root, payload )
        type(json_core), intent(inout) :: json
        type(string),    intent(in)    :: payload
        type(json_value), pointer :: root
        nullify(root)
        call json%initialize()
        call json%parse(root, payload%to_char())
        if( json%failed() )then
            call json%clear_exceptions()
            if( associated(root) ) call json%destroy(root)
            nullify(root)
        endif
    end subroutine parse_payload

end module simple_gui_assembler_tester
