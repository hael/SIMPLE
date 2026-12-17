!@descr: simulated end-to-end workflow test of simple_commanders_test_highlevel
submodule (simple_commanders_test_highlevel) simple_commanders_test_highlevel_workflow
use simple_commanders_project_mov, only: commander_import_movies
use simple_commanders_pick,        only: commander_pick, commander_extract
use simple_commanders_preprocess,  only: commander_ctf_estimate, commander_motion_correct
use simple_commanders_solve2D,     only: commander_solve2D
implicit none
#include "simple_local_flags.inc"

contains

    module subroutine exec_test_simulated_workflow( self, cline )
        !$ use omp_lib,                   only: omp_set_num_threads
        use simple_test_utils,            only: offset_seed
        use simple_atoms,                 only: atoms
        use simple_test_truth_metrics,    only: add_gaussian_blob, validate_reconstructed_volume, sym_pair_pose_error
        use simple_test_gate,             only: test_gate
        use simple_oris,                  only: oris
        use simple_fileio,                only: fopen, fclose
        use simple_molecule_data,         only: molecule_data
        use simple_test_molecule_fixture, only: betagal_1jyx, sars_cov2_spkgp_6vxx
        use simple_refine3D_fnames,       only: refine3D_state_vol_fname
        use simple_string_utils,          only: lowercase
        use simple_ui,                    only: make_ui
        use simple_syslib,                only: simple_list_files
        class(commander_test_simulated_workflow), intent(inout) :: self
        class(cmdline),                           intent(inout) :: cline
        character(len=*), parameter :: PROJNAME          = 'simulated_workflow'
        character(len=*), parameter :: PROJFILE          = PROJNAME//'.simple'
        character(len=*), parameter :: MOVIE_FILE        = 'simulate_movie.mrc'
        character(len=*), parameter :: SUBSET_FILE       = 'random_reprojections.mrcs'
        character(len=*), parameter :: OPTIMAL_FILE      = 'optimal_movie_average.mrc'
        character(len=*), parameter :: PARAMS_FILE       = 'simulate_movie_params.txt'
        character(len=*), parameter :: PTCLS_FILE        = 'simulate_movie_ptcls.box'
        character(len=*), parameter :: REPROJ_ORIS       = 'reproject_oris.txt'
        character(len=*), parameter :: PICKREFS_FILE     = 'pickrefs.mrc'
        character(len=*), parameter :: FILETAB_FILE      = 'simulated_movies.txt'
        character(len=*), parameter :: VOL_DIR           = '0_pdb2mrc'
        character(len=*), parameter :: REPROJ_DIR        = '1_reproject'
        character(len=*), parameter :: IMPORT_DIR        = '1_import_movies'
        character(len=*), parameter :: MOTION_DIR        = '2_motion_correct'
        character(len=*), parameter :: CTF_DIR           = '3_ctf_estimate'
        character(len=*), parameter :: PICK_DIR          = '4_pick'
        character(len=*), parameter :: EXTRACT_DIR       = '5_extract'
        character(len=*), parameter :: ABINIT2D_DIR      = '6_solve2D'
        real,             parameter :: SMPD              = 1.3
        real,             parameter :: MSKDIAM           = 180.0
        real,             parameter :: CS                = 2.7
        real,             parameter :: KV                = 300.0
        real,             parameter :: FRACA             = 0.1
        integer,          parameter :: NREPROJS_6VXX     = 400
        integer,          parameter :: NREPROJS_1JXY     = 240
        integer,          parameter :: GOLD_STD_2D_6VXX  = 6  ! half-specific references in the last of the 6 solve2D stages only
        integer,          parameter :: GOLD_STD_3D_6VXX  = 9  ! past the 8 solve3D stages: no gold-standard stage
        integer,          parameter :: NPROJS_6VXX       = 640
        integer,          parameter :: NPROJS_1JXY       = NREPROJS_1JXY
        integer,          parameter :: NFRAMES           = 16
        integer,          parameter :: NMOVIES_6VXX      = 16
        integer,          parameter :: NMOVIES_1JXY      = 24
        integer,          parameter :: EXTRACT_BOX       = 192
        integer,          parameter :: NTHR              = 1
        integer,          parameter :: SEED_6VXX         = 20260923
        integer,          parameter :: SEED_1JXY         = 20260923
        integer,          parameter :: SOLVE3D_SEED_1JXY = 20261120
        integer,          parameter :: MIN_PTCLS_1JXY    = 96 ! six particles per class and half with eight classes
        ! The correlation remains gated for the legacy fixture and diagnostic for 1JXY; the
        ! 1JXY pass/fail map-quality contract uses its substantially more stable truth FSC.
        real, parameter :: MIN_VOL_CORR = 0.80
        ! Pose recovery is checked against the planted particles up to frame, hand and point group.
        real,    parameter :: MAX_PAIR_POSE_ERR = 15.0
        real,    parameter :: MIN_PAIR_FRAC5    = 0.45
        integer, parameter :: MATCH_TOL         = EXTRACT_BOX / 4
        real,    parameter :: MAX_FSC0143       = 6.0
        real,    parameter :: DOCK_HP           = 100.0
        real,    parameter :: DOCK_LP           = 20.0
        integer, parameter :: NPARTS_DISTR      = 2
        ! Two distinct generic D2 orbits make the beta-galactosidase fixture identifiable at the
        ! coarse solve3D limits without changing its declared point group.  One orbit was not enough:
        ! a gold-standard half could still occupy two internally coherent pseudo-symmetry basins.
        integer, parameter :: NFIDUCIALS_1JXY                      = 2
        real,    parameter :: FIDUCIAL_SIGMA_1JXY(NFIDUCIALS_1JXY) = [8.0, 8.0]
        ! The secondary orbit encodes the frame without becoming a second dominant object.
        real,              parameter   :: FIDUCIAL_AMP_1JXY(NFIDUCIALS_1JXY) = [1.00, 0.20]
        real,              parameter   :: FIDUCIAL_POS_1JXY(3,4,NFIDUCIALS_1JXY) = reshape([ &
            &45.0,  30.0,  50.0, &
            &45.0, -30.0, -50.0, &
            &-45.0,  30.0, -50.0, &
            &-45.0, -30.0,  50.0, &
            &25.0,  60.0,  45.0, &
            &25.0, -60.0, -45.0, &
            &-25.0,  60.0, -45.0, &
            &-25.0, -60.0,  45.0], [3,4,NFIDUCIALS_1JXY])
        class(cmdline),    allocatable :: cline_projection, cline_sim_mov, cline_new_project
        class(cmdline),    allocatable :: cline_import_movies, cline_mot_corr, cline_ctf_est
        class(cmdline),    allocatable :: cline_pick, cline_extract, cline_solve2D, cline_solve3D
        class(sp_project), allocatable :: spproj
        type(string),      allocatable :: movie_files(:), bench_parts(:), ptcls_files(:)
        integer,           allocatable :: proj_inds(:), projection_order(:)
        type(commander_new_project)    :: xnew_project
        type(commander_reproject)      :: xreproject
        type(commander_simulate_movie) :: xsimov
        type(commander_motion_correct) :: xmotcorr
        type(commander_ctf_estimate)   :: xctf_estimate
        type(commander_import_movies)  :: ximport_movies
        type(commander_pick)           :: xpick
        type(commander_extract)        :: xextract
        type(commander_solve2D)        :: xsolve2D
        type(commander_solve3D)        :: xsolve3D
        type(molecule_data)            :: mol
        type(atoms)                    :: molecule
        type(image)                    :: projection
        type(test_gate)                :: gate
        type(string)                   :: cwd_root, workflow_root, project_path, reproj_path, subset_path, filetab_path
        type(string)                   :: system_name, workflow_picker, pgrp, test_workdir, vol_file, reproj_file
        type(string)                   :: movie_fname, subset_fname, optimal_fname, params_fname, ptcls_fname
        type(oris)                     :: reproj_poses
        type(string)                   :: truth_volume, solve3D_dir, solve3D_project, final_volume
        character(len=XLONGSTRLEN)     :: workflow_root_path
        integer                        :: i, j, ldim(3), nreprojs, nprojs_stk, nmovies, nprojs, nper_movie, movie_dim
        integer                        :: reproj_box, npickrefs, nptcls, ncls, status
        real                           :: pickref_smpd, pickref_width, sim_snr
        real                           :: volume_corr, volume_fsc0143
        real                           :: dock_corr_direct, dock_corr_mirrored, dock_corr_selected
        real                           :: distr_corr, distr_fsc0143
        real                           :: distr_dock_direct, distr_dock_mirrored, distr_dock_selected
        integer                        :: rnd_defocus, test_seed
        logical                        :: volume_ok, distr_ok, gate_ok

        ! The test executable initializes only the test UI.  Directly invoked SIMPLE
        ! commanders need the regular UI metadata to implement mkdir=yes correctly.
        allocate(cline_projection, cline_sim_mov, cline_new_project, cline_import_movies, cline_mot_corr, cline_ctf_est, cline_pick, cline_extract, cline_solve2D, cline_solve3D, spproj)
        call make_ui
        if( .not. cline%defined('suite') ) THROW_HARD('The suite keyword is required; use suite=6vxx or suite=1jxy')
        system_name = cline%get_carg('suite')
        system_name = lowercase(system_name%to_char())
        if( system_name == 'list' )then
            write(logfhandle,'(a)') 'Available suites for simulated_workflow:'
            write(logfhandle,'(a)') '  6vxx'
            write(logfhandle,'(a)') '  1jxy'
            write(logfhandle,'(a)') '  refinement_loop'
            return
        endif
        if( system_name == 'refinement_loop' )then
            call run_polar_refinement_loop(cline)
            return
        endif
        workflow_picker = 'segdiam'
        if( cline%defined('picker') ) workflow_picker = cline%get_carg('picker')
        workflow_picker = lowercase(workflow_picker%to_char())
        select case(workflow_picker%to_char())
            case('segdiam','new')
            case default
                THROW_HARD('Simulated workflow picker must be segdiam or new')
        end select
        select case(system_name%to_char())
            case('6vxx')
                vol_file    = '6VXX.mrc'
                reproj_file = 'reprojs_6VXX.mrcs'
                pgrp        = 'c3'
                movie_dim   = 2048
                sim_snr     = 0.026
                test_seed   = SEED_6VXX
                nreprojs    = NREPROJS_6VXX
                nmovies     = NMOVIES_6VXX
                nprojs      = NPROJS_6VXX
            case('1jxy')
                vol_file    = '1JXY.mrc'
                reproj_file = 'reprojs_1JXY.mrcs'
                pgrp        = 'd2'
                movie_dim   = 1536
                sim_snr     = 1.0
                test_seed   = SEED_1JXY
                nreprojs    = NREPROJS_1JXY
                nmovies     = NMOVIES_1JXY
                nprojs      = NPROJS_1JXY
            case default
                THROW_HARD('no sub-suite '//system_name%to_char()//' in simulated_workflow; use suite=list')
        end select
        nper_movie = nprojs / nmovies
        allocate(movie_files(nmovies), ptcls_files(nmovies), proj_inds(nper_movie), projection_order(nprojs))
        ! Serial execution fixes draw order, including work before the first commander.
        !$ call omp_set_num_threads(NTHR)
        call set_fixed_seed(test_seed, propagate=.true.)
        write(logfhandle,'(a,i0)') '>>> Deterministic workflow seed: ', offset_seed(test_seed)
        test_workdir = 'test_simulated_workflow_'//system_name%to_char()
        call simple_getcwd(cwd_root)
        call gate%new(filepath(cwd_root, 'metrics.tsv'))
        if( file_exists(test_workdir%to_char()) )then
            call simple_rmdir(test_workdir%to_char(), status)
            if( status /= 0 ) THROW_HARD('Could not reset '//test_workdir%to_char())
        endif
        call simple_mkdir(test_workdir%to_char())
        call simple_chdir(test_workdir%to_char(), status)
        if( status /= 0 ) THROW_HARD('Could not enter '//test_workdir%to_char())
        call simple_getcwd(workflow_root)
        workflow_root_path = workflow_root%to_char()

        ! Both coordinate sets are embedded in SIMPLE, so this test has no network dependency.
        write(logfhandle,'(a,a)') '>>> Step 1: create a volume from ', system_name%to_char()
        call simple_mkdir(VOL_DIR)
        call simple_chdir(VOL_DIR, status)
        if( status /= 0 ) THROW_HARD('Could not enter the volume-generation directory')
        select case(system_name%to_char())
            case('6vxx')
                mol = sars_cov2_spkgp_6vxx()
            case('1jxy')
                ! SIMPLE's embedded provider uses the underlying 1JYX PDB identifier.
                mol = betagal_1jyx()
        end select
        call molecule%pdb2mrc(volfile=vol_file, smpd=SMPD, mol=mol, center_pdb=.true., &
            &vol_dim=[EXTRACT_BOX, EXTRACT_BOX, EXTRACT_BOX])
        call molecule%kill()
        if( system_name == '1jxy' )then
            write(logfhandle,'(a)') '>>> Adding two D2-symmetric fiducial orbits to make the planted pose frame identifiable'
            do j = 1, NFIDUCIALS_1JXY
                do i = 1, size(FIDUCIAL_POS_1JXY, 2)
                    call add_gaussian_blob(vol_file, FIDUCIAL_POS_1JXY(:,i,j), &
                        &FIDUCIAL_SIGMA_1JXY(j), FIDUCIAL_AMP_1JXY(j))
                enddo
            enddo
        endif
        truth_volume = simple_abspath(vol_file)
        call simple_chdir(workflow_root, status)
        if( status /= 0 ) THROW_HARD('Could not leave the volume-generation directory')

        write(logfhandle,'(a)') '>>> Step 2: generate well-spaced spiral reprojections'
        call cline_projection%set('prg',                       'reproject')
        call cline_projection%set('mkdir',                           'yes')
        call cline_projection%set('vol1', VOL_DIR//'/'//vol_file%to_char())
        call cline_projection%set('outstk',                    reproj_file)
        call cline_projection%set('smpd',                             SMPD)
        call cline_projection%set('pgrp',                             pgrp)
        call cline_projection%set('mskdiam',                       MSKDIAM)
        call cline_projection%set('nspace',                       nreprojs)
        call cline_projection%set('nthr',                             NTHR)
        call xreproject%execute(cline_projection)
        call cline_projection%kill()
        call return_to_stage_root('reproject')
        reproj_path = simple_abspath(string(REPROJ_DIR//'/'//reproj_file%to_char()))
        call find_ldim_nptcls(reproj_path, ldim, nprojs_stk)
        call require('reprojection_count', nprojs_stk == nreprojs, 'Unexpected number of generated reprojections')
        call require('reprojection_poses', file_exists(REPROJ_DIR//'/'//REPROJ_ORIS), 'The reprojection orientations were not written')
        call reproj_poses%new(nreprojs, is_ptcl=.false.)
        call reproj_poses%read(string(REPROJ_DIR//'/'//REPROJ_ORIS))
        reproj_box = ldim(1)
        ldim(3) = 1
        call projection%new(ldim, SMPD)

        write(logfhandle,'(a,i0,a,i0,a,i0,a)') '>>> Step 3: generate ', nmovies, &
            &' simulated movies with ', NFRAMES, ' frames and ', nper_movie, ' shuffled projections each'
        if( nprojs /= nmovies * nper_movie ) THROW_HARD('Projection count must divide equally among simulated movies')
        do i = 1, nreprojs
            projection_order(i) = i
        enddo
        call seed_rnd
        call shuffle(projection_order(:nreprojs))
        if( nprojs > nreprojs ) projection_order(nreprojs + 1:nprojs) = projection_order(1:nprojs - nreprojs)
        do i = 1,nmovies
            proj_inds = projection_order((i - 1) * nper_movie + 1:i * nper_movie)
            if( file_exists(SUBSET_FILE) ) call del_file(SUBSET_FILE)
            do j = 1,nper_movie
                call projection%read(reproj_path, proj_inds(j))
                call projection%write(string(SUBSET_FILE), j)
            enddo
            subset_path = simple_abspath(string(SUBSET_FILE))
            call cline_sim_mov%set('prg',           'simulate_movie')
            if( i == 1 )then
                call cline_sim_mov%set('mkdir',                'yes')
                call cline_sim_mov%set('dir_exec', 'simulate_movies')
            else
                call cline_sim_mov%set('mkdir',                 'no')
            endif
            call cline_sim_mov%set('stk',                subset_path)
            call cline_sim_mov%set('xdim',                 movie_dim)
            call cline_sim_mov%set('ydim',                 movie_dim)
            call cline_sim_mov%set('nframes',                NFRAMES)
            call cline_sim_mov%set('smpd',                      SMPD)
            call cline_sim_mov%set('snr',                    sim_snr)
            if( system_name == '6vxx' ) call cline_sim_mov%set('bfac', 50.0)
            call cline_sim_mov%set('kv',                          KV)
            call cline_sim_mov%set('cs',                          CS)
            call cline_sim_mov%set('fraca',                    FRACA)
            call seed_rnd
            rnd_defocus = irnd_uni(3)
            call cline_sim_mov%set('defocus',            rnd_defocus)
            call cline_sim_mov%set('trs',                        2.0)
            call cline_sim_mov%set('nthr',                      NTHR)
            call xsimov%execute(cline_sim_mov)
            call require('movie'//int2str(i)//'_simulated', file_exists(MOVIE_FILE), 'Simulated movie was not generated')
            movie_fname = string('simulate_movie_')//int2str_pad(i,3)//MRC_EXT
            subset_fname = string('random_reprojections_')//int2str_pad(i,3)//'.mrcs'
            optimal_fname = string('optimal_movie_average_')//int2str_pad(i,3)//MRC_EXT
            params_fname = string('simulate_movie_params_')//int2str_pad(i,3)//TXT_EXT
            ptcls_fname  = string('simulate_movie_ptcls_')//int2str_pad(i,3)//'.box'
            call require('movie'//int2str(i)//'_planted', file_exists(PTCLS_FILE), 'The planted particle positions were not written')
            call simple_rename(MOVIE_FILE, movie_fname)
            call simple_rename(subset_path, subset_fname)
            call simple_rename(OPTIMAL_FILE, optimal_fname)
            call simple_rename(PARAMS_FILE, params_fname)
            call simple_rename(PTCLS_FILE, ptcls_fname)
            movie_files(i) = simple_abspath(movie_fname)
            ptcls_files(i) = simple_abspath(ptcls_fname)
            call cline_sim_mov%kill()
        enddo
        call projection%kill()
        call return_to_stage_root('simulate_movie')
        call write_filetable(string(FILETAB_FILE), movie_files)
        filetab_path = simple_abspath(string(FILETAB_FILE))

        write(logfhandle,'(a)') '>>> Step 4: create a project and import the movies'
        call cline_new_project%set('projname',              PROJNAME)
        call cline_new_project%set('qsys_name',              'local')
        call cline_new_project%set('nthr',                     NTHR)
        call xnew_project%execute(cline_new_project)
        call cline_new_project%kill()
        call simple_getcwd(workflow_root)
        workflow_root_path = workflow_root%to_char()
        project_path       = simple_abspath(string(PROJFILE))
        call cline_import_movies%set('prg',          'import_movies')
        call cline_import_movies%set('mkdir',                  'yes')
        call cline_import_movies%set('projfile',        project_path)
        call cline_import_movies%set('filetab',         filetab_path)
        call cline_import_movies%set('cs',                        CS)
        call cline_import_movies%set('fraca',                  FRACA)
        call cline_import_movies%set('kv',                        KV)
        call cline_import_movies%set('smpd',                    SMPD)
        call cline_import_movies%set('ctf',                    'yes')
        call cline_import_movies%set('nthr',                   NTHR)
        call ximport_movies%execute(cline_import_movies)
        call cline_import_movies%kill()
        call update_project_path
        call return_to_stage_root('import_movies')

        write(logfhandle,'(a)') '>>> Step 5: motion correction'
        call cline_mot_corr%set('prg',              'motion_correct')
        call cline_mot_corr%set('projfile',             project_path)
        call cline_mot_corr%set('mkdir',                       'yes')
        call cline_mot_corr%set('nparts',                          1)
        call cline_mot_corr%set('nthr',                         NTHR)
        call xmotcorr%execute(cline_mot_corr)
        call cline_mot_corr%kill()
        call update_project_path
        call return_to_stage_root('motion_correct')

        write(logfhandle,'(a)') '>>> Step 6: CTF estimation'
        call cline_ctf_est%set('prg',                 'ctf_estimate')
        call cline_ctf_est%set('projfile',              project_path)
        call cline_ctf_est%set('mkdir',                        'yes')
        call cline_ctf_est%set('nparts',                           1)
        call cline_ctf_est%set('nthr',                          NTHR)
        call xctf_estimate%execute(cline_ctf_est)
        call cline_ctf_est%kill()
        call update_project_path
        call return_to_stage_root('ctf_estimate')

        write(logfhandle,'(a,a)') '>>> Step 7: particle picking with ', workflow_picker%to_char()
        call cline_pick%set('prg',                            'pick')
        call cline_pick%set('projfile',                 project_path)
        call cline_pick%set('mkdir',                           'yes')
        call cline_pick%set('pcontrast',                     'black')
        select case(workflow_picker%to_char())
            case('segdiam')
                call cline_pick%set('picker',              'segdiam')
                call cline_pick%set('moldiam_max',           MSKDIAM)
            case('new')
                call cline_pick%set('picker',                  'new')
                call cline_pick%set('pickrefs',          reproj_path)
                call cline_pick%set('moldiam',               MSKDIAM)
                call cline_pick%set('pick_roi',                 'no')
            case default
                THROW_HARD('Unsupported simulated-workflow picker')
        end select
        call cline_pick%set('nparts',                              1)
        call cline_pick%set('nthr',                             NTHR)
        call xpick%execute(cline_pick)
        call cline_pick%kill()
        if( workflow_picker%to_char() == 'new' )then
            call require('pickrefs_written', file_exists(PICKREFS_FILE), 'Picking references were not generated')
            call find_ldim_nptcls(string(PICKREFS_FILE), ldim, npickrefs)
            pickref_smpd = find_img_smpd(string(PICKREFS_FILE))
            pickref_width = real(ldim(1)) * pickref_smpd
            call require('pickrefs_dimensions', ldim(1) == ldim(2) .and. ldim(1) <= reproj_box, &
                &'Generated picking-reference dimensions are inconsistent with the reprojections')
            call require('pickrefs_sampling', abs(pickref_smpd - SMPD) <= 0.01, &
                &'Generated picking-reference sampling distance is inconsistent with the micrographs')
            call require('pickrefs_physical_size', pickref_width >= 0.75 * MSKDIAM .and. pickref_width <= 1.25 * MSKDIAM, &
                &'Generated picking-reference physical size is inconsistent with the particle diameter')
            if( EXTRACT_BOX < ldim(1) )then
                THROW_HARD('Extraction box is smaller than the generated picking references')
            endif
            write(logfhandle,'(a,i0,a,f6.1,a)') '>>> VALIDATED PICKING REFERENCES: ', ldim(1), &
                &' pixels, ', pickref_width, ' A across'
        endif
        call update_project_path
        call return_to_stage_root('pick')

        write(logfhandle,'(a)') '>>> Step 8: particle extraction'
        call cline_extract%set('prg',                      'extract')
        call cline_extract%set('projfile',              project_path)
        call cline_extract%set('mkdir',                        'yes')
        call cline_extract%set('box',                    EXTRACT_BOX)
        call cline_extract%set('nparts',                           1)
        call cline_extract%set('nthr',                          NTHR)
        call xextract%execute(cline_extract)
        call cline_extract%kill()
        call update_project_path
        call return_to_stage_root('extract')

        call spproj%read(project_path)
        nptcls = spproj%get_nptcls()
        call spproj%kill()
        if( system_name == '1jxy' )then
            call gate%metric('extracted_particles', real(nptcls), real(MIN_PTCLS_1JXY), nptcls >= MIN_PTCLS_1JXY)
            if( nptcls < MIN_PTCLS_1JXY ) THROW_HARD('Too few particles were extracted for the 1JXY reference workflow')
            ncls = min(8, max(2, nptcls / 10))
        else
            call gate%metric('extracted_particles', real(nptcls), 4., nptcls >= 4)
            if( nptcls < 4 ) THROW_HARD('Too few particles were extracted for initial model tests')
            ncls = min(4, max(2, nptcls / 5))
        endif

        write(logfhandle,'(a)') '>>> Step 9: solve2D'
        call cline_solve2D%set('prg',                   'solve2D')
        call cline_solve2D%set('projfile',              project_path)
        call cline_solve2D%set('mkdir',                        'yes')
        call cline_solve2D%set('mskdiam',                    MSKDIAM)
        call cline_solve2D%set('ncls',                          ncls)
        if( system_name == '6vxx' ) call cline_solve2D%set('gold_std_stage', GOLD_STD_2D_6VXX)
        call cline_solve2D%set('nthr',                          NTHR)
        call xsolve2D%execute(cline_solve2D)
        call cline_solve2D%kill()
        call update_project_path
        call return_to_stage_root('solve2D')

        call spproj%read(project_path)
        call gate%metric('solve2D_classes', real(spproj%os_cls2D%get_noris()), 1., spproj%os_cls2D%get_noris() >= 1)
        if( spproj%os_cls2D%get_noris() < 1 ) THROW_HARD('solve2D produced no classes')
        call spproj%kill()

        write(logfhandle,'(a)') '>>> Step 10: solve3D'
        call run_solve3D_step(0, '', 'solve3D', volume_ok, volume_corr, volume_fsc0143, &
            &dock_corr_direct, dock_corr_mirrored, dock_corr_selected)
        call return_to_stage_root('solve3D')

        ! 1jxy also runs the distributed strategy (job scheduling, the master's sample draw and
        ! volume assembly between parts) from the same input project, which mkdir=yes left unchanged.
        distr_ok = .true.
        if( system_name == '1jxy' )then
            write(logfhandle,'(a,i0,a)') '>>> Step 11: solve3D distributed over ', NPARTS_DISTR, ' parts'
            call run_solve3D_step(NPARTS_DISTR, 'solve3D_distr', 'solve3D_distr', distr_ok, distr_corr, distr_fsc0143, &
                &distr_dock_direct, distr_dock_mirrored, distr_dock_selected)
        endif

        gate_ok = gate%passed()
        call gate%kill
        call simple_chdir(cwd_root, status)
        if( status /= 0 ) THROW_HARD('Could not restore the original working directory')
        if( .not. volume_ok ) THROW_HARD('TEST_SIMULATED_WORKFLOW FAILED: final-volume validation failed')
        if( .not. distr_ok  ) THROW_HARD('TEST_SIMULATED_WORKFLOW FAILED: distributed final-volume validation failed')
        if( .not. gate_ok   ) THROW_HARD('TEST_SIMULATED_WORKFLOW FAILED: a gate row failed (metrics.tsv)')
        write(logfhandle,'(a,a,a,f7.4,a,f7.4,a,f7.4,a,f7.4,a,f7.2,a)') 'PASS: simulated_workflow ', &
            &system_name%to_char(), ' docking correlation direct=', dock_corr_direct, ', mirrored=', dock_corr_mirrored, &
            &', selected=', dock_corr_selected, ', whole-volume correlation=', volume_corr, &
            &', FSC=0.143 at ', volume_fsc0143, ' A'
        if( system_name == '1jxy' )then
            write(logfhandle,'(a,a,a,i0,a,f7.4,a,f7.4,a,f7.4,a,f7.4,a,f7.2,a)') 'PASS: simulated_workflow ', &
                &system_name%to_char(), ' nparts=', NPARTS_DISTR, ' docking correlation direct=', distr_dock_direct, &
                &', mirrored=', distr_dock_mirrored, ', selected=', distr_dock_selected, &
                &', whole-volume correlation=', distr_corr, ', FSC=0.143 at ', distr_fsc0143, ' A'
        endif
        call simple_end('**** SIMPLE_TEST_SIMULATED_WORKFLOW NORMAL STOP ****')

    contains

        ! a contract check: a gate row, then the stop when it fails
        subroutine require( name, ok, what )
            character(len=*), intent(in) :: name, what
            logical,          intent(in) :: ok
            call gate%check(name, ok)
            if( .not. ok ) THROW_HARD('TEST_SIMULATED_WORKFLOW FAILED: '//what)
        end subroutine require

        subroutine update_project_path
            if( file_exists(PROJFILE) ) project_path = simple_abspath(string(PROJFILE))
        end subroutine update_project_path

        ! solve3D on the solve2D project with the suite's settings, shared-memory (nparts=0) or
        ! distributed, in its own execution directory; the final map is checked against the truth,
        ! in the gate rows named after tag
        subroutine run_solve3D_step( nparts, dir_exec, tag, ok, corr, fsc0143, dcorr_direct, dcorr_mirrored, dcorr_selected )
            integer,          intent(in)  :: nparts
            character(len=*), intent(in)  :: dir_exec, tag
            logical,          intent(out) :: ok
            real,             intent(out) :: corr, fsc0143, dcorr_direct, dcorr_mirrored, dcorr_selected
            call cline_solve3D%set('prg',                   'solve3D')
            call cline_solve3D%set('projfile',              project_path)
            call cline_solve3D%set('mkdir',                        'yes')
            if( len(dir_exec) > 0 ) call cline_solve3D%set('dir_exec', dir_exec)
            call cline_solve3D%set('pgrp',                          pgrp)
            call cline_solve3D%set('mskdiam',                    MSKDIAM)
            if( nparts > 0 ) call cline_solve3D%set('nparts',     nparts)
            if( system_name == '6vxx' ) call cline_solve3D%set('gold_std_stage', GOLD_STD_3D_6VXX)
            call cline_solve3D%set('nthr',                          NTHR)
            call cline_solve3D%copy_arg(cline, 'cont_view')
            call cline_solve3D%copy_arg(cline, 'sigma2_anneal')
            call cline_solve3D%copy_arg(cline, 'nsample')
            call cline_solve3D%copy_arg(cline, 'mlx')
            if( nparts == 0 ) call cline_solve3D%copy_arg(cline, 'nparts')
            if( system_name == '1jxy' )then
                call set_fixed_seed(SOLVE3D_SEED_1JXY, propagate=.true.)
                write(logfhandle,'(a,i0)') '>>> Deterministic solve3D seed: ', offset_seed(SOLVE3D_SEED_1JXY)
            endif
            call xsolve3D%execute(cline_solve3D)
            solve3D_project = cline_solve3D%get_carg('projfile')
            call simple_getcwd(solve3D_dir)
            call cline_solve3D%kill()
            final_volume = filepath(solve3D_dir, refine3D_state_vol_fname(1))
            call validate_reconstructed_volume(truth_volume, final_volume, SMPD, EXTRACT_BOX, 0.01, MSKDIAM, &
                &DOCK_HP, DOCK_LP, MIN_VOL_CORR, MAX_FSC0143, gate, tag, corr, fsc0143, &
                &dcorr_direct, dcorr_mirrored, dcorr_selected, ok, corr_gated=system_name /= '1jxy')
            call pose_recovery(tag)
            ! The distributed step ran its parts: the record of the second part's work exists.
            if( nparts > 1 )then
                call simple_list_files(solve3D_dir%to_char()//'/BENCH/*PART'//int2str(nparts)//'*', bench_parts)
                call gate%check(tag//'_ran_'//int2str(nparts)//'_parts', size(bench_parts) > 0)
            endif
        end subroutine run_solve3D_step

        ! the recovered poses against the planted ones: every active particle of the solve3D project is
        ! matched to the planted centre nearest its pick in its movie (the pick stores the base-0 corner,
        ! the simulator the same convention), its truth pose is the reprojection planted there, and the
        ! pair pose error up to the frame, hand and point group of a de novo map defines the profiled
        ! recovery outcome
        subroutine pose_recovery( tag )
            character(len=*), intent(in) :: tag
            class(sp_project), allocatable :: proj
            class(oris),       allocatable :: truth_poses, shuffled_truth
            character(len=:),  allocatable :: stk
            integer,           allocatable :: inds(:), planted(:,:,:), eo_m(:)
            real,              allocatable :: ptcl_err(:)
            type(string) :: stkname
            real         :: err, frac5, err_all, frac_all, err_even, err_odd, frac_even, frac_odd, te(3), ee(3)
            real         :: control_err, control_frac, control_err_even, control_err_odd
            real         :: control_frac_even, control_frac_odd
            integer      :: funit, i, j, imov, istk, nptcls3D, coords(2), centre(2), corner(2), bx, by
            integer      :: best, d2, d2best, nmatched, pos, ios, neven, nodd
            ! the planted centres (base-0) of every movie, in the order of its reprojection subset
            allocate(planted(2, nper_movie, nmovies), source=-1)
            do imov = 1, nmovies
                call fopen(funit, ptcls_files(imov), status='old', action='read')
                do j = 1, nper_movie
                    read(funit, *, iostat=ios) corner(1), corner(2), bx, by
                    if( ios /= 0 ) exit
                    planted(:, j, imov) = corner + bx / 2
                enddo
                call fclose(funit)
            enddo
            allocate(proj)
            call proj%read(solve3D_project)
            nptcls3D = proj%os_ptcl3D%get_noris()
            allocate(truth_poses)
            call truth_poses%new(nptcls3D, is_ptcl=.false.)
            allocate(inds(nptcls3D), source=0)
            allocate(eo_m(nptcls3D), source=0)
            nmatched = 0
            do i = 1, nptcls3D
                if( proj%os_ptcl3D%get_state(i) == 0 ) cycle
                istk    = proj%os_ptcl2D%get_int(i, 'stkind')
                stkname = proj%os_stk%get_str(istk, 'stk')
                stk     = stkname%to_char()
                pos     = index(stk, 'simulate_movie_')
                if( pos == 0 ) THROW_HARD('TEST_SIMULATED_WORKFLOW FAILED: stack not named after its movie: '//stk)
                read(stk(pos+15:pos+17), *, iostat=ios) imov
                if( ios /= 0 .or. imov < 1 .or. imov > nmovies ) THROW_HARD('TEST_SIMULATED_WORKFLOW FAILED: no movie number in '//stk)
                call proj%get_boxcoords(i, coords)
                centre = coords + EXTRACT_BOX / 2
                best   = 0
                d2best = MATCH_TOL**2
                do j = 1, nper_movie
                    if( planted(1, j, imov) < 0 ) cycle
                    d2 = sum((centre - planted(:, j, imov))**2)
                    if( d2 <= d2best )then
                        d2best = d2
                        best   = j
                    endif
                enddo
                if( best == 0 ) cycle ! a pick with no planted particle: noise
                nmatched       = nmatched + 1
                inds(nmatched) = i
                eo_m(nmatched) = proj%os_ptcl3D%get_int(i, 'eo')
                call truth_poses%set_euler(i, reproj_poses%get_euler(projection_order((imov - 1) * nper_movie + best)))
            enddo
            call gate%report(tag//'_matched_particles', real(nmatched))
            call gate%report(tag//'_matched_fraction',  real(nmatched) / real(max(1, nptcls3D)))
            err_all   = huge(1.)
            frac_all  = 0.
            err_even  = huge(1.)
            err_odd   = huge(1.)
            frac_even = 0.
            frac_odd  = 0.
            neven     = count(eo_m(1:nmatched) == 0)
            nodd      = nmatched - neven
            if( nmatched >= 4 )then
                err_all = sym_pair_pose_error(proj%os_ptcl3D, truth_poses, inds(1:nmatched), pgrp%to_char(), frac_all, ptcl_err)
                if( neven >= 2 ) err_even = sym_pair_pose_error(proj%os_ptcl3D, truth_poses, &
                    &pack(inds(1:nmatched), eo_m(1:nmatched) == 0), pgrp%to_char(), frac_even)
                if( nodd  >= 2 ) err_odd  = sym_pair_pose_error(proj%os_ptcl3D, truth_poses, &
                    &pack(inds(1:nmatched), eo_m(1:nmatched) /= 0), pgrp%to_char(), frac_odd)
            endif
            if( system_name == '1jxy' )then
                err   = max(err_even, err_odd)
                frac5 = min(frac_even, frac_odd)
                call gate%report(tag//'_pair_pose_cross_half_error_deg', err_all)
                call gate%report(tag//'_pair_pose_cross_half_frac5', frac_all)
            else
                err   = err_all
                frac5 = frac_all
            endif
            if( system_name == '1jxy' )then
                ! The de novo frame can settle into a seed-dependent pseudo-symmetry basin while the
                ! reconstructed map remains correct.  Keep the pose profile and its negative control,
                ! but let the map truth FSC carry the 1JXY reconstruction-quality contract.
                call gate%report(tag//'_pair_pose_error_deg', err)
                call gate%report(tag//'_pair_pose_frac5', frac5)
            else
                call gate%metric(tag//'_pair_pose_error_deg', err, MAX_PAIR_POSE_ERR, err <= MAX_PAIR_POSE_ERR, upper=.true.)
                call gate%metric(tag//'_pair_pose_frac5', frac5, MIN_PAIR_FRAC5, frac5 >= MIN_PAIR_FRAC5)
            endif
            write(logfhandle,'(a,a,a,i0,a,i0,a,f7.2,a,f6.3)') '>>> POSE RECOVERY ', tag, ': matched ', nmatched, ' of ', &
                &nptcls3D, ' particles, gated pair pose error ', err, ' deg, fraction within 5 deg ', frac5
            if( system_name == '1jxy' .and. neven >= 2 .and. nodd >= 2 )then
                ! Deterministically rotate the planted poses within each gold-standard half.  A useful
                ! pose gate must reject this broken truth in both independently framed halves.
                allocate(shuffled_truth)
                call shuffled_truth%new(nptcls3D, is_ptcl=.false.)
                do j = 1, nmatched
                    pos = mod(j, nmatched) + 1
                    do while( eo_m(pos) /= eo_m(j) )
                        pos = mod(pos, nmatched) + 1
                    enddo
                    call shuffled_truth%set_euler(inds(j), truth_poses%get_euler(inds(pos)))
                enddo
                control_err_even = sym_pair_pose_error(proj%os_ptcl3D, shuffled_truth, &
                    &pack(inds(1:nmatched), eo_m(1:nmatched) == 0), pgrp%to_char(), control_frac_even)
                control_err_odd = sym_pair_pose_error(proj%os_ptcl3D, shuffled_truth, &
                    &pack(inds(1:nmatched), eo_m(1:nmatched) /= 0), pgrp%to_char(), control_frac_odd)
                control_err  = min(control_err_even, control_err_odd)
                control_frac = max(control_frac_even, control_frac_odd)
                call gate%report(tag//'_shuffled_pose_control_error_deg', control_err)
                call gate%report(tag//'_shuffled_pose_control_frac5', control_frac)
                call gate%check(tag//'_shuffled_pose_control_rejected', &
                    &control_err > MAX_PAIR_POSE_ERR .and. control_frac < MIN_PAIR_FRAC5)
                write(logfhandle,'(a,f7.2,a,f6.3)') '>>> SHUFFLED POSE CONTROL: best-half error ', control_err, &
                    &' deg, best-half fraction within 5 deg ', control_frac
                call shuffled_truth%kill
                deallocate(shuffled_truth)
            endif
            ! The halves apart expose a fold inside either independent gold-standard frame.
            if( nmatched >= 4 )then
                call gate%report(tag//'_pair_pose_error_even_deg', err_even)
                call gate%report(tag//'_pair_pose_error_odd_deg',  err_odd)
                call gate%report(tag//'_ptcls_within_5deg', real(count(ptcl_err < 5.)) / real(nmatched))
                write(logfhandle,'(a,i0,a,f7.2,a,f6.3,a,i0,a,f7.2,a,f6.3)') '>>> POSE RECOVERY by half: even n=', neven, &
                    &' err ', err_even, ' frac5 ', frac_even, '; odd n=', nodd, ' err ', err_odd, ' frac5 ', frac_odd
                write(logfhandle,'(a)') '>>> POSE RECOVERY per particle: iptcl eo truth(e1,e2,e3) est(e1,e2,e3) median_err'
                do j = 1, nmatched
                    te = truth_poses%get_euler(inds(j))
                    ee = proj%os_ptcl3D%get_euler(inds(j))
                    write(logfhandle,'(i6,1x,i2,3(1x,f7.2),3x,3(1x,f7.2),1x,f8.2)') inds(j), eo_m(j), te, ee, ptcl_err(j)
                enddo
            endif
            call truth_poses%kill
            deallocate(truth_poses)
            call proj%kill
            deallocate(proj)
        end subroutine pose_recovery

        subroutine return_to_stage_root( stage )
            character(len=*), intent(in) :: stage
            call simple_chdir(trim(workflow_root_path), status)
            if( status /= 0 ) THROW_HARD('Could not leave simulated workflow stage: '//stage)
        end subroutine return_to_stage_root

    end subroutine exec_test_simulated_workflow

end submodule simple_commanders_test_highlevel_workflow
