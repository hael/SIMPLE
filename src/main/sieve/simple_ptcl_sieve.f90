!@descr: multi-tier particle sieve with coarse/fine 2D chunking and rejection
! cycle() = collect_and_reject -> generate_chunks_coarse -> generate_chunks_fine (unless single_pass)
! -> submit (fine first) -> hand_off_final_set (final ingestion, nothing pending). Restart state
! comes from per-chunk sentinels
! (SOLVE2D_FINISHED, REJECTION_FINISHED, COMPLETE, and FINAL_INGESTION for a chunk final
! ingestion staged without coarse 2D). A chunk exists once its project is written (by temporary
! and rename); what it took is listed in its folder before that (CHUNK_MICS, CONSUMED_COARSE), so
! a restart can redo whatever followed. Chunk ids continue past the highest folder on disk.
! Contract: doc/policies/sieving_and_rejection/ptcl_sieve_policy.md
module simple_ptcl_sieve
use simple_defs,            only: logfhandle, CWD_GLOB, JPEG_DIM
use simple_error,           only: simple_exception
use simple_image,           only: image
use simple_jpg,             only: jpg_rgb_code
use simple_timer,           only: timer_int_kind, tic, toc
use simple_fileio,          only: swap_suffix, simple_copy_file, simple_touch, basename, simple_list_files
use simple_string,          only: string
use simple_syslib,          only: simple_mkdir, simple_abspath, simple_chdir, &
    simple_getcwd, file_exists, del_file, dir_exists, simple_rename,&
    simple_list_dirs
use simple_cmdline,         only: cmdline
use simple_qsys_env,        only: qsys_env
use simple_rec_list,        only: rec_list, rec_iterator, project_rec
use simple_qsys_job_record, only: cancel_queued_job, job_left_unfinished, set_aside_dir
use simple_qsys_async_job,  only: qsys_async_job, ASYNC_JOB_DONE, ASYNC_JOB_FAILED
use simple_image_bin,       only: image_bin
use simple_gui_utils,       only: mrc2jpeg_tiled
use simple_defs_fname,      only: METADATA_EXT, SOLVE2D_FINISHED, FRCS_FILE, JPG_EXT, MRC_EXT
! in the hand-off folder: the empty final set (hand_off_final_set), named by the chunk counts
use simple_defs_stream,            only: SIEVE_FINAL_SET_FBODY
use simple_parameters,             only: parameters
use simple_sp_project,             only: sp_project
use simple_imgarr_utils,           only: dealloc_imgarr, write_imgarr
use simple_string_utils,           only: int2str
use simple_projfile_utils,         only: merge_chunk_projfiles, merge_chunk_projfiles_without_sigma2
use simple_cavg_quality_model,     only: CAVG_QUALITY_MODEL_SIEVE_DEFAULT, cavg_quality_model
use simple_cavg_quality_types,     only: cavg_quality_result, CAVG_QUALITY_CONTEXT_SIEVE, &
    CAVG_REJECT_REASON_POP, CAVG_REJECT_REASON_BAD_PIXELS, &
    CAVG_REJECT_REASON_NO_COMPONENT, CAVG_REJECT_REASON_MASK_GEOMETRY, &
    CAVG_REJECT_REASON_MODEL
use simple_class_compatibility,    only: class_compatibility, support_model_metrics, PREPROCESS_MORPH_SIZE
use simple_cavg_quality_helpers,   only: cavg_rejection_reason_string
use simple_cavg_quality_selection, only: score_project_cavgs
use simple_segmentation,           only: otsu_img
use simple_optics_maps,            only: copy_project_with_optics_map

implicit none
public :: ptcl_sieve, ptcl_sieve_settings, sieve_settings
public :: CHUNKED_MICS, CHUNK_MICS, read_chunked_mics, rebuild_chunked_mics
public :: DEFAULT_COARSE_POP_THRESHOLD
public :: DEFAULT_FINE_POP_THRESHOLD
public :: DEFAULT_NCLS
public :: DEFAULT_COARSE_BOX
public :: DEFAULT_FINE_BOX
public :: DEFAULT_COARSE_NSAMPLE
public :: DEFAULT_FINE_NSAMPLE
public :: DEFAULT_LPSTART
public :: DEFAULT_COARSE_LP
public :: DEFAULT_FINE_LP
public :: run_all_ptcl_sieve_tests
public :: sieve_lpstart

private
#include "simple_local_flags.inc"

logical, parameter :: DEBUG                        = .false.
integer, parameter :: DEFAULT_COARSE_POP_THRESHOLD = 5000
integer, parameter :: DEFAULT_FINE_POP_THRESHOLD   = 10000
integer, parameter :: DEFAULT_NCLS                 = 100
integer, parameter :: DEFAULT_WALLTIME             = 29 * 60 ! 29 minutes in seconds
integer, parameter :: DEFAULT_COARSE_BOX           = 128
integer, parameter :: DEFAULT_FINE_BOX             = 128
integer, parameter :: DEFAULT_COARSE_NSAMPLE       = 2000
integer, parameter :: DEFAULT_FINE_NSAMPLE         = 10000
real,    parameter :: DEFAULT_LPSTART              = 0.0
real,    parameter :: DEFAULT_COARSE_LP            = 15.0
real,    parameter :: DEFAULT_FINE_LP              = 10.0

! Labels used to route rejection strategy inside reject_cavgs
character(len=*), parameter :: LABEL_COARSE     = 'COARSE CHUNK'
character(len=*), parameter :: LABEL_FINE       = 'FINE CHUNK'
character(len=*), parameter :: REJECTION_FAILED = 'REJECTION_FAILED'
! in the folder of a coarse chunk final ingestion staged for pass 2 without coarse 2D: on a
! restart the chunk counts as classified and rejection-complete, as it did when staged
character(len=*), parameter :: FINAL_INGESTION_MARKER = 'FINAL_INGESTION'
! a chunk's 2D job: the exit status its script writes in the chunk folder, the chunk's project as
! made (kept for a retry), and the suffix of the folder a failed first attempt is moved to
character(len=*), parameter :: CHUNK_JOB_LABEL      = 'solve2D'
character(len=*), parameter :: CHUNK_EXIT_CODE      = 'EXIT_CODE_'//CHUNK_JOB_LABEL ! the job's (qsys_async_job)
character(len=*), parameter :: CHUNK_INPUT_PROJFILE = 'chunk_input'//METADATA_EXT
character(len=*), parameter :: CHUNK_ATTEMPT1       = '_attempt1'
! in the working directory: every micrograph put in a chunk, one "<project file> <micrograph
! index>" line each, in project_list order (write_chunked_mics, read_chunked_mics)
character(len=*), parameter :: CHUNKED_MICS = 'chunked_mics.txt'
! in a coarse chunk's folder: the micrographs it took, in CHUNKED_MICS' format, written before
! its project; a restart rebuilds CHUNKED_MICS from the chunks that exist (rebuild_chunked_mics)
character(len=*), parameter :: CHUNK_MICS = 'chunk_mics.txt'
! in a fine chunk's folder: the ids of the coarse chunks it merged, one per line, written before
! its project; a restart marks them complete when the fine chunk exists
character(len=*), parameter :: CONSUMED_COARSE = 'consumed_coarse.txt'
! a chunk's folder and project: <prefix><id>
character(len=*), parameter :: COARSE_PREFIX = 'chunk_coarse_'
character(len=*), parameter :: FINE_PREFIX   = 'chunk_fine_'

type :: chunk2D_state
    private
    type(string)               :: projfile
    type(string)               :: folder
    type(cmdline), allocatable :: cline ! the chunk's 2D job command line (generate_chunk_*_cline)
    type(qsys_async_job)       :: job   ! the chunk's 2D job, while this process runs it
    integer                    :: id                 = 0
    integer                    :: nptcls             = 0
    integer                    :: nptcls_selected    = 0
    integer                    :: nattempts          = 0 ! submissions of the 2D job: a failed first is retried once
    logical                    :: solve2D_running    = .false.
    logical                    :: solve2D_complete   = .false.
    logical                    :: rejection_complete = .false.
    logical                    :: complete           = .false.
    logical                    :: failed             = .false.
end type chunk2D_state

! What the sieve reads, filled by the stage that drives it (stream fix plan, decision 12): the
! mask diameter (A) chunks are classified and scored with (0: the box's disc), the starting
! low-pass limit (0: the chunks' solve2D derives it), the chunk jobs' resources and queue
! partition (empty: the environment's), the mode, the compatibility references, and the tier
! overrides (0: the default). sieve_settings fills it from a parameters object.
type :: ptcl_sieve_settings
    real         :: mskdiam        = 0.
    real         :: lpstart        = 0.
    integer      :: nchunks        = 1
    integer      :: nthr           = 1
    integer      :: nparts         = 1
    logical      :: single_pass    = .false.
    logical      :: use_model      = .true.
    type(string) :: refs
    type(string) :: partition
    integer      :: pop_coarse     = 0
    integer      :: pop_fine       = 0
    real         :: lpstop_coarse  = 0.
    real         :: lpstop_fine    = 0.
    integer      :: box_coarse     = 0
    integer      :: box_fine       = 0
    integer      :: nsample_coarse = 0
    integer      :: nsample_fine   = 0
    integer      :: ncls_coarse    = 0
    integer      :: ncls_fine      = 0
end type ptcl_sieve_settings

type :: chunk2D_coarse_defaults
    integer :: pop_threshold = DEFAULT_COARSE_POP_THRESHOLD
    integer :: ncls          = DEFAULT_NCLS
    integer :: nsample       = DEFAULT_COARSE_NSAMPLE
    integer :: box_crop      = DEFAULT_COARSE_BOX
    real    :: lpstart       = DEFAULT_LPSTART
    real    :: lpstop        = DEFAULT_COARSE_LP
end type chunk2D_coarse_defaults

type :: chunk2D_fine_defaults
    integer :: pop_threshold = DEFAULT_FINE_POP_THRESHOLD
    integer :: ncls          = DEFAULT_NCLS
    integer :: nsample       = DEFAULT_FINE_NSAMPLE
    integer :: box_crop      = DEFAULT_FINE_BOX
    real    :: lpstart       = DEFAULT_LPSTART
    real    :: lpstop        = DEFAULT_FINE_LP
end type chunk2D_fine_defaults

type :: ptcl_sieve
    private
    type(chunk2D_state), allocatable :: chunks_coarse(:)
    type(chunk2D_state), allocatable :: chunks_fine(:)
    integer,             allocatable :: latest_jpeg_inds(:)
    integer,             allocatable :: latest_jpeg_pops(:)
    integer,             allocatable :: latest_jpeg_selection(:)
    real,                allocatable :: latest_jpeg_res(:)
    type(class_compatibility)        :: coarse_compatibility_model
    type(class_compatibility)        :: fine_compatibility_model
    type(chunk2D_coarse_defaults)    :: coarse_defaults
    type(chunk2D_fine_defaults)      :: fine_defaults
    type(qsys_env),      allocatable :: qenv       ! new..kill (compile-time policy)
    type(string)                     :: outdir_chunks_coarse
    type(string)                     :: outdir_chunks_fine
    type(string)                     :: completedir
    type(string)                     :: optics_dir ! optics maps for the handed-off chunks; empty: none
    type(string)                     :: partition  ! queue partition of the chunk jobs; empty: the environment's
    type(string)                     :: latest_jpeg
    type(string)                     :: latest_stkname
    logical                          :: coarse_only             = .false.
    logical                          :: pre_chunked             = .false.
    logical                          :: final_ingestion         = .false.
    logical                          :: model_rejection_enabled = .true.
    integer                          :: nparallel               = 1
    integer                          :: nthr                    = 1
    integer                          :: nparts                  = 1
    integer                          :: n_coarse_accepted_ptcls = 0
    integer                          :: n_coarse_rejected_ptcls = 0
    integer                          :: n_fine_accepted_ptcls   = 0
    integer                          :: n_fine_rejected_ptcls   = 0
    integer                          :: n_accepted_ptcls        = 0
    integer                          :: n_accepted_mics         = 0
    integer                          :: n_rejected_ptcls        = 0
    integer                          :: n_failed_chunks         = 0 ! chunks dropped after a failed retry
    integer                          :: n_failed_ptcls          = 0 ! their particles, never handed on
    integer                          :: latest_jpeg_xtiles      = 0
    integer                          :: latest_jpeg_ytiles      = 0
    integer                          :: last_id_coarse          = 0 ! the highest chunk id on disk or made
    integer                          :: last_id_fine            = 0
    real                             :: mskdiam                 = 0.0
  contains
    procedure          :: new
    procedure          :: kill
    procedure          :: cycle
    procedure          :: import_existing_chunks_coarse
    procedure          :: import_existing_chunks_fine
    procedure          :: reconcile_consumed_coarse
    procedure          :: restore_counters
    procedure          :: get_n_chunks_coarse
    procedure, private :: get_n_chunks_fine
    procedure, private :: get_n_chunks_running
    procedure, private :: get_n_pass_1_non_rejected_ptcls
    procedure          :: get_n_pass_2_non_rejected_ptcls
    procedure          :: get_n_coarse_accepted_ptcls
    procedure          :: get_n_coarse_rejected_ptcls
    procedure          :: get_n_fine_accepted_ptcls
    procedure          :: get_n_accepted_ptcls
    procedure          :: get_n_accepted_micrographs
    procedure          :: get_n_rejected_ptcls
    procedure          :: get_n_total_particles
    procedure          :: get_n_failed_chunks
    procedure          :: get_n_failed_ptcls
    procedure          :: get_latest
    procedure          :: get_finished
    procedure          :: set_final_ingestion
    procedure          :: unset_final_ingestion
    procedure          :: append_chunk_coarse
    procedure          :: append_chunk_fine
    procedure, private :: generate_chunks_coarse
    procedure          :: generate_chunk_coarse_cline
    procedure          :: generate_chunks_fine
    procedure          :: generate_chunk_fine_cline
    procedure          :: combine_completed_chunks
    procedure          :: submit
    procedure          :: cancel
    procedure, private :: collect_and_reject
    procedure          :: reject_cavgs
    procedure          :: fail_chunk
    procedure          :: cleanup_chunk
    procedure          :: hand_off
    procedure          :: hand_off_final_set
end type ptcl_sieve

interface
    !> white-box tests (submodule simple_ptcl_sieve_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_ptcl_sieve_tests()
    end subroutine run_all_ptcl_sieve_tests
end interface

contains

    ! --------------------------------------------------------------------------
    ! LIFECYCLE
    ! --------------------------------------------------------------------------

    ! Initializes from @p settings (concurrency, mask, threads, per-tier overrides); @p params gives
    ! the queue environment only. Re-imports chunks from a previous run, then creates the two chunk
    ! directories under the CWD; starts the queue environment and pretrains the compatibility
    ! models when settings%refs exists.
    subroutine new( self, params, settings, completedir, pre_chunked, optics_dir )
        class(ptcl_sieve),         intent(inout) :: self
        type(parameters),          intent(in)    :: params
        type(ptcl_sieve_settings), intent(in)    :: settings
        type(string),              intent(in)    :: completedir
        logical, optional,         intent(in)    :: pre_chunked
        class(string), optional,   intent(in)    :: optics_dir
        type(string)            :: cwd
        integer(timer_int_kind) :: t0
        t0 = timer_start()
        call self%kill()
        ! before the imports, whose chunk command lines read it
        allocate(self%qenv)
        call simple_getcwd(cwd)
        self%completedir = completedir
        self%nparallel   = max(1, settings%nchunks)
        self%mskdiam     = settings%mskdiam
        self%nthr        = settings%nthr
        self%nparts      = settings%nparts
        self%partition   = settings%partition
        if( present(pre_chunked) ) self%pre_chunked = pre_chunked
        if( present(optics_dir)  ) self%optics_dir  = optics_dir
        self%coarse_only             = settings%single_pass
        self%model_rejection_enabled = settings%use_model
        ! a starting low-pass limit only when one was given: the chunks' solve2D derives it otherwise
        if( settings%lpstart > 0.0 ) then
            self%coarse_defaults%lpstart = settings%lpstart
            self%fine_defaults%lpstart   = settings%lpstart
        end if
        if( settings%pop_coarse     > 0   ) self%coarse_defaults%pop_threshold = settings%pop_coarse
        if( settings%pop_fine       > 0   ) self%fine_defaults%pop_threshold   = settings%pop_fine
        if( settings%lpstop_coarse  > 0.0 ) self%coarse_defaults%lpstop        = settings%lpstop_coarse
        if( settings%lpstop_fine    > 0.0 ) self%fine_defaults%lpstop          = settings%lpstop_fine
        if( settings%box_coarse     > 0   ) self%coarse_defaults%box_crop      = settings%box_coarse
        if( settings%box_fine       > 0   ) self%fine_defaults%box_crop        = settings%box_fine
        if( settings%nsample_coarse > 0   ) self%coarse_defaults%nsample       = settings%nsample_coarse
        if( settings%nsample_fine   > 0   ) self%fine_defaults%nsample         = settings%nsample_fine
        if( settings%ncls_coarse    > 0   ) self%coarse_defaults%ncls          = settings%ncls_coarse
        if( settings%ncls_fine      > 0   ) self%fine_defaults%ncls            = settings%ncls_fine
        self%outdir_chunks_coarse = string(cwd%to_char() // '/chunks_coarse')
        self%outdir_chunks_fine   = string(cwd%to_char() // '/chunks_fine')
        allocate(self%chunks_coarse(0))
        allocate(self%chunks_fine(0))
        ! Import existing chunks before creating directories.
        if( dir_exists(self%outdir_chunks_coarse) ) call self%import_existing_chunks_coarse()
        if( dir_exists(self%outdir_chunks_fine)   ) call self%import_existing_chunks_fine()
        call self%reconcile_consumed_coarse()
        call self%restore_counters()
        call simple_mkdir(self%outdir_chunks_coarse)
        call simple_mkdir(self%outdir_chunks_fine)
        ! the chunk jobs' threads and partition, whatever the driving stage's own
        if( self%partition%strlen() > 0 ) then
            call self%qenv%new(params, 1, exec_bin=string('simple_exec'), qsys_nthr=self%nthr, qsys_partition=self%partition)
        else
            call self%qenv%new(params, 1, exec_bin=string('simple_exec'), qsys_nthr=self%nthr)
        end if
        call self%coarse_compatibility_model%new()
        call self%fine_compatibility_model%new()
        if( settings%refs%strlen() > 0 ) then
            if( file_exists(settings%refs) ) then
                call self%coarse_compatibility_model%train(settings%refs)
                call self%fine_compatibility_model%train(settings%refs)
            else
                write(logfhandle,'(A,A)') '>>> WARNING: compatibility refs not found, skipping pretraining: ', settings%refs%to_char()
            end if
        end if
        call timer_stop(t0, string('new'))
    end subroutine new

    ! Kills all live command lines for coarse and fine chunks, deallocates
    ! all chunk arrays,
    ! and resets all scalar state so the object can be safely reused via new().
    subroutine kill( self )
        class(ptcl_sieve), intent(inout) :: self
        integer(timer_int_kind) :: t0
        integer                 :: i
        t0 = timer_start()
        if( allocated(self%chunks_coarse) ) then
            do i = 1, self%get_n_chunks_coarse()
                if( allocated(self%chunks_coarse(i)%cline) ) call self%chunks_coarse(i)%cline%kill()
            end do
            deallocate(self%chunks_coarse)
        end if
        if( allocated(self%chunks_fine) ) then
            do i = 1, self%get_n_chunks_fine()
                if( allocated(self%chunks_fine(i)%cline) ) call self%chunks_fine(i)%cline%kill()
            end do
            deallocate(self%chunks_fine)
        end if
        if( allocated(self%qenv) )then
            call self%qenv%kill()
            deallocate(self%qenv)
        end if
        call self%coarse_compatibility_model%kill()
        call self%fine_compatibility_model%kill()
        self%n_coarse_accepted_ptcls = 0
        self%n_coarse_rejected_ptcls = 0
        self%n_fine_accepted_ptcls   = 0
        self%n_fine_rejected_ptcls   = 0
        self%n_accepted_ptcls        = 0
        self%n_accepted_mics         = 0
        self%n_rejected_ptcls        = 0
        self%n_failed_chunks         = 0
        self%n_failed_ptcls          = 0
        self%coarse_only             = .false.
        self%pre_chunked             = .false.
        self%final_ingestion         = .false.
        self%model_rejection_enabled = .true.
        call self%optics_dir%kill
        call self%partition%kill
        self%coarse_defaults = chunk2D_coarse_defaults()
        self%fine_defaults   = chunk2D_fine_defaults()
        self%mskdiam         = 0.
        self%last_id_coarse  = 0
        self%last_id_fine    = 0
        ! the previews
        if( allocated(self%latest_jpeg_inds)      ) deallocate(self%latest_jpeg_inds)
        if( allocated(self%latest_jpeg_pops)      ) deallocate(self%latest_jpeg_pops)
        if( allocated(self%latest_jpeg_selection) ) deallocate(self%latest_jpeg_selection)
        if( allocated(self%latest_jpeg_res)       ) deallocate(self%latest_jpeg_res)
        call self%latest_jpeg%kill
        call self%latest_stkname%kill
        self%latest_jpeg_xtiles = 0
        self%latest_jpeg_ytiles = 0
        call timer_stop(t0, string('kill'))
    end subroutine kill

    ! Sets the object's final-ingestion flag. Once enabled, fine-tier final
    ! flushing logic is allowed to run without waiting on timeout.
    subroutine set_final_ingestion(self)
        class(ptcl_sieve), intent(inout) :: self
        self%final_ingestion = .true.
    end subroutine set_final_ingestion

    ! Clears the object's final-ingestion flag.
    subroutine unset_final_ingestion(self)
        class(ptcl_sieve), intent(inout) :: self
        self%final_ingestion = .false.
    end subroutine unset_final_ingestion

    ! --------------------------------------------------------------------------
    ! IMPORT FROM PREVIOUS RUN
    ! --------------------------------------------------------------------------

    ! Scans the coarse output directory for existing chunk subdirectories and
    ! populates the coarse array with chunk records whose state is inferred from
    ! sentinel files (SOLVE2D_FINISHED, REJECTION_FINISHED, COMPLETE). A chunk
    ! final ingestion staged (FINAL_INGESTION_MARKER) is classified and
    ! rejection-complete, as when it was staged.
    ! Regenerates the cline for any chunk that has not yet completed solve2D,
    ! so that interrupted chunks can be resubmitted after a restart; such a chunk
    ! whose job may still run is made afresh first (renew_unfinished_chunk).
    ! Every chunk folder on disk is looked at, in id order, and new ids continue past the highest:
    ! a folder without its project (a chunk whose making was cut short) is skipped, never reused.
    subroutine import_existing_chunks_coarse( self )
        class(ptcl_sieve), intent(inout) :: self
        integer, allocatable :: ids(:)
        type(sp_project)        :: chunk_project
        type(chunk2D_state)     :: new_chunk
        type(string)            :: chunk_folder
        integer(timer_int_kind) :: t0
        integer                 :: chunk_id, iid
        logical                 :: l_staged
        t0  = timer_start()
        ids = chunk_folder_ids(self%outdir_chunks_coarse, COARSE_PREFIX)
        if( size(ids) > 0 ) self%last_id_coarse = maxval(ids)
        do iid = 1, size(ids)
            chunk_id     = ids(iid)
            chunk_folder = string(self%outdir_chunks_coarse%to_char() // &
                                  '/' // COARSE_PREFIX // int2str(chunk_id))
            new_chunk%id       = chunk_id
            new_chunk%folder   = simple_abspath(chunk_folder)
            new_chunk%projfile = string(new_chunk%folder%to_char() // &
                                        '/' // COARSE_PREFIX // int2str(chunk_id) // METADATA_EXT)
            if( .not. file_exists(new_chunk%projfile) ) then
                write(logfhandle,'(A,I6,A)') '>>> WARNING: missing project file for coarse chunk #', chunk_id, ', skipping'
                cycle
            end if
            call chunk_project%read(new_chunk%projfile)
            new_chunk%nptcls              = chunk_project%os_ptcl2D%get_noris()
            new_chunk%nptcls_selected     = chunk_project%os_ptcl2D%count_state_gt_zero()
            l_staged                      = file_exists(new_chunk%folder%to_char() // '/' // FINAL_INGESTION_MARKER)
            new_chunk%solve2D_running  = .false.
            ! a kept first attempt means the chunk has used its retry
            new_chunk%nattempts        = merge(1, 0, dir_exists(new_chunk%folder//CHUNK_ATTEMPT1))
            new_chunk%solve2D_complete = file_exists(new_chunk%folder%to_char() // '/' // SOLVE2D_FINISHED) .or. l_staged
            new_chunk%failed              = file_exists(new_chunk%folder%to_char() // '/' // REJECTION_FAILED)
            new_chunk%rejection_complete  = file_exists(new_chunk%folder%to_char() // '/REJECTION_FINISHED') .or. new_chunk%failed&
                                            &.or. l_staged
            new_chunk%complete            = file_exists(new_chunk%folder%to_char() // '/COMPLETE') .or. new_chunk%failed
            call chunk_project%kill()
            if( .not. new_chunk%solve2D_complete .and. .not. new_chunk%failed ) then
                call renew_unfinished_chunk(new_chunk, LABEL_COARSE)
                call self%generate_chunk_coarse_cline(new_chunk, new_chunk%nptcls_selected)
            end if
            call self%append_chunk_coarse(new_chunk)
            write(logfhandle,'(A,I6,A,I8,A)') &
                '>>> IMPORTED EXISTING COARSE CHUNK # ', chunk_id, ' WITH ', new_chunk%nptcls, ' PARTICLES'
        end do
        call timer_stop(t0, string('import_existing_chunks_coarse'))
    end subroutine import_existing_chunks_coarse

    ! Scans the fine output directory for existing chunk subdirectories and
    ! populates the fine array with chunk records whose state is inferred from
    ! sentinel files. Regenerates the cline for any chunk that has not yet
    ! completed solve2D, so that interrupted chunks can be resubmitted; such a
    ! chunk whose job may still run is made afresh first (renew_unfinished_chunk).
    subroutine import_existing_chunks_fine( self )
        class(ptcl_sieve), intent(inout) :: self
        integer, allocatable :: ids(:)
        type(sp_project)        :: chunk_project
        type(chunk2D_state)     :: new_chunk
        type(string)            :: chunk_folder
        integer(timer_int_kind) :: t0
        integer                 :: chunk_id, iid
        t0  = timer_start()
        ids = chunk_folder_ids(self%outdir_chunks_fine, FINE_PREFIX)
        if( size(ids) > 0 ) self%last_id_fine = maxval(ids)
        do iid = 1, size(ids)
            chunk_id     = ids(iid)
            chunk_folder = string(self%outdir_chunks_fine%to_char() // &
                                  '/' // FINE_PREFIX // int2str(chunk_id))
            new_chunk%id       = chunk_id
            new_chunk%folder   = simple_abspath(chunk_folder)
            new_chunk%projfile = string(new_chunk%folder%to_char() // &
                                        '/' // FINE_PREFIX // int2str(chunk_id) // METADATA_EXT)
            if( .not. file_exists(new_chunk%projfile) ) then
                write(logfhandle,'(A,I6,A)') '>>> WARNING: missing project file for fine chunk #', chunk_id, ', skipping'
                cycle
            end if
            call chunk_project%read(new_chunk%projfile)
            new_chunk%nptcls              = chunk_project%os_ptcl2D%get_noris()
            new_chunk%nptcls_selected     = chunk_project%os_ptcl2D%count_state_gt_zero()
            new_chunk%solve2D_running     = .false.
            new_chunk%nattempts           = merge(1, 0, dir_exists(new_chunk%folder//CHUNK_ATTEMPT1))
            new_chunk%solve2D_complete = file_exists(new_chunk%folder%to_char() // '/' // SOLVE2D_FINISHED)
            new_chunk%failed              = file_exists(new_chunk%folder%to_char() // '/' // REJECTION_FAILED)
            new_chunk%rejection_complete  = file_exists(new_chunk%folder%to_char() // '/REJECTION_FINISHED') .or. new_chunk%failed
            new_chunk%complete            = file_exists(new_chunk%folder%to_char() // '/COMPLETE') .or. new_chunk%failed
            call chunk_project%kill()
            if( .not. new_chunk%solve2D_complete .and. .not. new_chunk%failed ) then
                call renew_unfinished_chunk(new_chunk, LABEL_FINE)
                call self%generate_chunk_fine_cline(new_chunk, new_chunk%nptcls_selected)
            end if
            call self%append_chunk_fine(new_chunk)
            write(logfhandle,'(A,I6,A,I8,A)') &
                '>>> IMPORTED EXISTING FINE CHUNK # ', chunk_id, ' WITH ', new_chunk%nptcls, ' PARTICLES'
        end do
        call timer_stop(t0, string('import_existing_chunks_fine'))
    end subroutine import_existing_chunks_fine

    ! On restart, after the imports: the coarse chunks a fine chunk that exists merged (its
    ! CONSUMED_COARSE) are complete, also when a crash came between the fine chunk's project and
    ! their COMPLETE markers; otherwise they would be merged again.
    subroutine reconcile_consumed_coarse( self )
        class(ptcl_sieve), intent(inout) :: self
        integer, allocatable :: consumed(:)
        integer :: i, j, k
        do i = 1, self%get_n_chunks_fine()
            call read_consumed_coarse(self%chunks_fine(i)%folder//'/'//CONSUMED_COARSE, consumed)
            do j = 1, size(consumed)
                do k = 1, self%get_n_chunks_coarse()
                    if( self%chunks_coarse(k)%id /= consumed(j) ) cycle
                    if( .not. self%chunks_coarse(k)%complete )then
                        call simple_touch(self%chunks_coarse(k)%folder%to_char() // '/COMPLETE')
                        self%chunks_coarse(k)%complete = .true.
                        write(logfhandle,'(A,I6,A,I6)') '>>> COARSE CHUNK # ', consumed(j), ' MARKED COMPLETE: MERGED INTO FINE CHUNK # ',&
                            &self%chunks_fine(i)%id
                    endif
                    exit
                end do
            end do
        end do
    end subroutine reconcile_consumed_coarse

    ! On restart, after the imports: the cumulative counters as the run counted them. Per tier, the
    ! chunks whose rejection ran (REJECTION_FINISHED; a chunk staged for final ingestion had none);
    ! terminal, the finalised chunks of the terminal tier (coarse in coarse-only mode, fine
    ! otherwise), and in two-tier mode the coarse chunks finalised empty; the failed chunks.
    subroutine restore_counters( self )
        class(ptcl_sieve), intent(inout) :: self
        type(sp_project) :: spproj
        integer          :: i
        do i = 1, self%get_n_chunks_coarse()
            call count_chunk(self%chunks_coarse(i), .true.)
        end do
        do i = 1, self%get_n_chunks_fine()
            call count_chunk(self%chunks_fine(i), .false.)
        end do
        if( self%get_n_chunks_coarse() + self%get_n_chunks_fine() > 0 )then
            write(logfhandle,'(A,I8,A,I8,A)') '>>> RESTORED COUNTS: ', self%n_accepted_ptcls, ' PARTICLES ACCEPTED, ',&
                &self%n_rejected_ptcls, ' REJECTED'
        endif

    contains

        subroutine count_chunk( chunk, l_coarse )
            type(chunk2D_state), intent(in) :: chunk
            logical,             intent(in) :: l_coarse
            integer :: nrejected
            if( chunk%failed )then
                self%n_failed_chunks = self%n_failed_chunks + 1
                self%n_failed_ptcls  = self%n_failed_ptcls  + chunk%nptcls
                return
            endif
            nrejected = chunk%nptcls - chunk%nptcls_selected
            if( file_exists(chunk%folder%to_char() // '/REJECTION_FINISHED') )then
                if( l_coarse )then
                    self%n_coarse_accepted_ptcls = self%n_coarse_accepted_ptcls + chunk%nptcls_selected
                    self%n_coarse_rejected_ptcls = self%n_coarse_rejected_ptcls + nrejected
                else
                    self%n_fine_accepted_ptcls   = self%n_fine_accepted_ptcls   + chunk%nptcls_selected
                    self%n_fine_rejected_ptcls   = self%n_fine_rejected_ptcls   + nrejected
                endif
            endif
            if( .not. chunk%complete ) return
            if( l_coarse .and. .not. self%coarse_only )then
                ! merged into a fine chunk, which counts its particles; one finalised empty is counted here
                if( chunk%rejection_complete .and. chunk%nptcls_selected == 0 ) self%n_rejected_ptcls = self%n_rejected_ptcls + chunk%nptcls
                return
            endif
            call spproj%read_segment('mic', chunk%projfile)
            self%n_accepted_mics  = self%n_accepted_mics + spproj%os_mic%count_state_gt_zero()
            call spproj%kill()
            self%n_accepted_ptcls = self%n_accepted_ptcls + chunk%nptcls_selected
            self%n_rejected_ptcls = self%n_rejected_ptcls + nrejected
        end subroutine count_chunk

    end subroutine restore_counters

    ! --------------------------------------------------------------------------
    ! MAIN LOOP WRAPPER
    ! --------------------------------------------------------------------------

    ! Convenience wrapper for the main processing loop: collects completed jobs
    ! and runs rejection, generates new chunks at all tiers in tier order, then
    ! submits any pending chunks to the queue.
    subroutine cycle( self, project_list )
        class(ptcl_sieve), intent(inout) :: self
        type(rec_list),    intent(inout) :: project_list
        integer(timer_int_kind) :: t0
        t0 = timer_start()
        call self%collect_and_reject()
        call self%generate_chunks_coarse(project_list)
        if( .not. self%coarse_only ) call self%generate_chunks_fine()
        call self%submit()
        if( self%final_ingestion ) call self%hand_off_final_set(project_list)
        call timer_stop(t0, string('cycle'))
    end subroutine cycle

    ! --------------------------------------------------------------------------
    ! QUERIES
    ! --------------------------------------------------------------------------

    ! Returns the total number of coarse chunks; zero if unallocated.
    pure integer function get_n_chunks_coarse( self )
        class(ptcl_sieve), intent(in) :: self
        get_n_chunks_coarse = 0
        if( allocated(self%chunks_coarse) ) get_n_chunks_coarse = size(self%chunks_coarse)
    end function get_n_chunks_coarse

    ! Returns the total number of fine chunks; zero if unallocated.
    pure integer function get_n_chunks_fine( self )
        class(ptcl_sieve), intent(in) :: self
        get_n_chunks_fine = 0
        if( allocated(self%chunks_fine) ) get_n_chunks_fine = size(self%chunks_fine)
    end function get_n_chunks_fine

    ! Returns the combined number of currently running coarse and fine chunks.
    pure integer function get_n_chunks_running( self )
        class(ptcl_sieve), intent(in) :: self
        integer :: i
        get_n_chunks_running = 0
        do i = 1, self%get_n_chunks_coarse()
            if( self%chunks_coarse(i)%solve2D_running ) get_n_chunks_running = get_n_chunks_running + 1
        end do
        do i = 1, self%get_n_chunks_fine()
            if( self%chunks_fine(i)%solve2D_running ) get_n_chunks_running = get_n_chunks_running + 1
        end do
    end function get_n_chunks_running

    ! Returns the total selected-particle count across all coarse chunks
    ! that have completed rejection but have not yet been consumed into a
    ! fine chunk.
    pure integer function get_n_pass_1_non_rejected_ptcls( self )
        class(ptcl_sieve), intent(in) :: self
        integer :: i
        get_n_pass_1_non_rejected_ptcls = 0
        do i = 1, self%get_n_chunks_coarse()
            associate( chunk => self%chunks_coarse(i) )
                if( chunk%rejection_complete .and. .not. chunk%complete .and. .not. chunk%failed ) &
                    get_n_pass_1_non_rejected_ptcls = &
                    get_n_pass_1_non_rejected_ptcls + chunk%nptcls_selected
            end associate
        end do
    end function get_n_pass_1_non_rejected_ptcls

    ! Returns the total selected-particle count across all fine chunks
    ! that have completed rejection but are not yet finalised.
    pure integer function get_n_pass_2_non_rejected_ptcls( self )
        class(ptcl_sieve), intent(in) :: self
        integer :: i
        get_n_pass_2_non_rejected_ptcls = 0
        do i = 1, self%get_n_chunks_fine()
            associate( chunk => self%chunks_fine(i) )
                if( chunk%rejection_complete .and. .not. chunk%complete .and. .not. chunk%failed ) &
                    get_n_pass_2_non_rejected_ptcls = &
                    get_n_pass_2_non_rejected_ptcls + chunk%nptcls_selected
            end associate
        end do
    end function get_n_pass_2_non_rejected_ptcls

    ! Returns the cumulative number of coarse-tier accepted particles after
    ! coarse rejection and compatibility filtering.
    pure integer function get_n_coarse_accepted_ptcls( self )
        class(ptcl_sieve), intent(in) :: self
        get_n_coarse_accepted_ptcls = self%n_coarse_accepted_ptcls
    end function get_n_coarse_accepted_ptcls

    ! Returns the cumulative number of coarse-tier rejected particles after
    ! coarse rejection and compatibility filtering.
    pure integer function get_n_coarse_rejected_ptcls( self )
        class(ptcl_sieve), intent(in) :: self
        get_n_coarse_rejected_ptcls = self%n_coarse_rejected_ptcls
    end function get_n_coarse_rejected_ptcls

    ! Returns the cumulative number of fine-tier accepted particles after
    ! fine rejection and compatibility filtering.
    pure integer function get_n_fine_accepted_ptcls( self )
        class(ptcl_sieve), intent(in) :: self
        get_n_fine_accepted_ptcls = self%n_fine_accepted_ptcls
    end function get_n_fine_accepted_ptcls

    ! Returns the cumulative number of particles accepted (state > 0) across all
    ! finalised fine chunks. Updated by collect_and_reject when each fine chunk
    ! is marked complete. Coarse rejections are not included; use
    ! get_n_pass_1/2_non_rejected_ptcls for unconsumed per-chunk selected counts.
    pure integer function get_n_accepted_ptcls( self )
        class(ptcl_sieve), intent(in) :: self
        get_n_accepted_ptcls = self%n_accepted_ptcls
    end function get_n_accepted_ptcls

    ! Returns the cumulative number of accepted micrographs across all
    ! finalised fine chunks.
    pure integer function get_n_accepted_micrographs( self )
        class(ptcl_sieve), intent(in) :: self
        get_n_accepted_micrographs = self%n_accepted_mics
    end function get_n_accepted_micrographs

    ! Returns the cumulative number of particles rejected (state = 0) across all
    ! finalised fine chunks. Updated alongside n_accepted_ptcls by
    ! collect_and_reject when each fine chunk is marked complete.
    pure integer function get_n_rejected_ptcls( self )
        class(ptcl_sieve), intent(in) :: self
        get_n_rejected_ptcls = self%n_rejected_ptcls
    end function get_n_rejected_ptcls

    ! Returns the cumulative total number of particles in finalised chunks,
    ! computed as accepted + rejected.
    pure integer function get_n_total_particles( self )
        class(ptcl_sieve), intent(in) :: self
        get_n_total_particles = self%n_accepted_ptcls + self%n_rejected_ptcls
    end function get_n_total_particles

    ! The chunks dropped after their retry failed too (fail_chunk), and their particles, none of
    ! which was handed on.
    pure integer function get_n_failed_chunks( self )
        class(ptcl_sieve), intent(in) :: self
        get_n_failed_chunks = self%n_failed_chunks
    end function get_n_failed_chunks

    pure integer function get_n_failed_ptcls( self )
        class(ptcl_sieve), intent(in) :: self
        get_n_failed_ptcls = self%n_failed_ptcls
    end function get_n_failed_ptcls

    logical function get_latest( self, jpeg_inds, jpeg_pops, jpeg_res, jpeg, stk, xtiles, ytiles, selection )
        class(ptcl_sieve),    intent(in)    :: self
        integer, allocatable, intent(inout) :: jpeg_inds(:), jpeg_pops(:), selection(:) ! class indices and populations in the JPEG tile order
        real, allocatable,    intent(inout) :: jpeg_res(:)    ! resolution (Angstrom) per class, same order
        type(string),         intent(out)   :: jpeg, stk      ! paths to the JPEG contact sheet and MRC reference stack
        integer,              intent(out)   :: xtiles, ytiles ! tile grid dimensions of the JPEG contact sheet
        ! release any prior allocations so the caller gets a clean result on .false. return
        if( allocated(jpeg_inds)  ) deallocate(jpeg_inds)
        if( allocated(jpeg_pops)  ) deallocate(jpeg_pops)
        if( allocated(jpeg_res)   ) deallocate(jpeg_res)
        if( allocated(selection)  ) deallocate(selection)
        jpeg   = ''
        stk    = ''
        xtiles = 0
        ytiles = 0
        if( self%latest_jpeg%strlen() == 0 ) then
            get_latest = .false.
            return
        end if
        ! guard against inconsistent state where latest_jpeg is set but the
        ! latest arrays have not yet been populated
        if( .not. (allocated(self%latest_jpeg_inds) .and. allocated(self%latest_jpeg_pops) .and. allocated(self%latest_jpeg_res) .and. allocated(self%latest_jpeg_selection)) ) then
            get_latest = .false.
            return
        end if
        allocate(jpeg_inds, source=self%latest_jpeg_inds)
        allocate(jpeg_pops, source=self%latest_jpeg_pops)
        allocate(jpeg_res,  source=self%latest_jpeg_res )
        allocate(selection, source=self%latest_jpeg_selection)
        stk    = self%latest_stkname
        jpeg   = self%latest_jpeg
        xtiles = self%latest_jpeg_xtiles
        ytiles = self%latest_jpeg_ytiles
        get_latest = .true.
    end function get_latest

    ! Returns true when all required tiers are complete.
    ! In coarse_only mode, only coarse chunks are required.
    ! In two-tier mode, coarse must be complete and fine must be complete
    ! when present; if no fine chunks were generated, coarse completion is
    ! treated as terminal.
    logical function get_finished( self )
        class(ptcl_sieve), intent(in) :: self
        ! Coarse tier: must have at least one chunk and all must be complete.
        get_finished = self%get_n_chunks_coarse() > 0
        if( .not. get_finished ) return
        get_finished = all(self%chunks_coarse(:)%complete .or. self%chunks_coarse(:)%failed)
        if( .not. get_finished ) return
        ! Coarse-only runs terminate once all coarse chunks are done.
        if( self%coarse_only ) return
        ! Fine tier: when absent, coarse completion is terminal.
        if( self%get_n_chunks_fine() == 0 )then
            get_finished = .true.
            return
        endif
        get_finished = all(self%chunks_fine(:)%complete .or. self%chunks_fine(:)%failed)
    end function get_finished

    ! --------------------------------------------------------------------------
    ! APPEND HELPERS
    ! --------------------------------------------------------------------------

    ! Appends a single chunk2D_state to the end of the coarse chunk array.
    subroutine append_chunk_coarse( self, new_chunk )
        class(ptcl_sieve),   intent(inout) :: self
        type(chunk2D_state), intent(in)    :: new_chunk
        type(chunk2D_state), allocatable :: tmp(:)
        integer :: i, n
        n = self%get_n_chunks_coarse()
        allocate(tmp(n + 1))
        do i = 1, n
            tmp(i) = self%chunks_coarse(i)
        enddo
        tmp(n + 1) = new_chunk
        call move_alloc(tmp, self%chunks_coarse)
    end subroutine append_chunk_coarse

    ! Appends a single chunk2D_state to the end of the fine chunk array.
    subroutine append_chunk_fine( self, new_chunk )
        class(ptcl_sieve),   intent(inout) :: self
        type(chunk2D_state), intent(in)    :: new_chunk
        type(chunk2D_state), allocatable :: tmp(:)
        integer :: i, n
        n = self%get_n_chunks_fine()
        allocate(tmp(n + 1))
        do i = 1, n
            tmp(i) = self%chunks_fine(i)
        enddo
        tmp(n + 1) = new_chunk
        call move_alloc(tmp, self%chunks_fine)
    end subroutine append_chunk_fine


    ! --------------------------------------------------------------------------
    ! GENERATION
    ! --------------------------------------------------------------------------

    ! Partitions un-included records from project_list into coarse chunks,
    ! each holding up to coarse_defaults%pop_threshold particles. For each chunk:
    ! creates its subdirectory, accumulates micrographs until the threshold is
    ! reached, builds and writes a project file, applies any
    ! queue partition the stage gives, configures the command line,
    ! marks the consumed records as included in project_list, and rewrites CHUNKED_MICS.
    subroutine generate_chunks_coarse( self, project_list )
        class(ptcl_sieve), intent(inout) :: self
        type(rec_list),    intent(inout) :: project_list
        type(string), allocatable :: projfiles(:), projfiles_all(:)
        type(string), allocatable :: unique_projfiles(:)
        logical,      allocatable :: included(:)
        integer,      allocatable :: ids(:), nptcls(:)
        type(chunk2D_state)     :: new_chunk
        type(sp_project)        :: chunk_project
        type(rec_list)          :: chunk_project_list
        type(string)            :: chunk_folder
        integer(timer_int_kind) :: t0
        integer                 :: i, j, imic, chunk_nptcls, chunk_id

        t0 = timer_start()
        ! the chunks slice from the first record not included: an included record after it would be chunked again
        call check_included_prefix(project_list)

        ! Pre-chunked mode: import existing per-chunk project files from
        ! project_list instead of creating new coarse chunks from particle slices.
        if( self%pre_chunked ) then
            if( self%get_n_chunks_coarse() > 0 ) then
                call timer_stop(t0, string('generate_chunks_coarse'))
                return
            end if

            included      = project_list%get_included_flags()
            ids           = pack(project_list%get_ids(),       .not. included)
            projfiles_all = project_list%get_projnames()
            projfiles     = pack(projfiles_all, .not. included)
            if( size(ids) == 0 ) then
                call timer_stop(t0, string('generate_chunks_coarse'))
                return
            end if

            unique_projfiles = remove_duplicates(projfiles)
            do i = 1, size(unique_projfiles)
                if( .not. file_exists(unique_projfiles(i)) ) then
                    THROW_HARD('missing pre-chunked project file: '//unique_projfiles(i)%to_char())
                end if

                self%last_id_coarse       = self%last_id_coarse + 1
                chunk_id                  = self%last_id_coarse
                chunk_folder              = string(self%outdir_chunks_coarse%to_char() // &
                                                   '/' // COARSE_PREFIX // int2str(chunk_id))
                call simple_mkdir(chunk_folder)
                new_chunk%id              = chunk_id
                new_chunk%folder          = simple_abspath(chunk_folder)
                new_chunk%projfile        = string(new_chunk%folder%to_char() // &
                                                   '/' // COARSE_PREFIX // int2str(chunk_id) // METADATA_EXT)
                call simple_copy_file(unique_projfiles(i), new_chunk%projfile)
                call chunk_project%read(new_chunk%projfile)
                new_chunk%nptcls          = chunk_project%os_ptcl2D%get_noris()
                new_chunk%nptcls_selected = chunk_project%os_ptcl2D%count_state_gt_zero()
                chunk_project%os_ptcl3D   = chunk_project%os_ptcl2D
                call chunk_project%write()
                call chunk_project%kill()
                call self%generate_chunk_coarse_cline(new_chunk, new_chunk%nptcls_selected)
                call self%append_chunk_coarse(new_chunk)

                do j = 1, size(ids)
                    if( projfiles(j) == unique_projfiles(i) ) call project_list%set_included_flags([ids(j), ids(j)])
                end do
            end do

            call write_chunked_mics(project_list)

            call timer_stop(t0, string('generate_chunks_coarse'))
            return
        end if

        ! NOTE: coarse chunking uses a soft cap. The trigger micrograph that crosses the
        ! threshold is included in the current chunk to preserve contiguous slices.
        do while( project_list%get_nptcls_tot(l_not_included=.true.) > self%coarse_defaults%pop_threshold )
            included = project_list%get_included_flags()
            ids      = pack(project_list%get_ids(),    .not. included)
            nptcls   = pack(project_list%get_nptcls(), .not. included)
            if( size(ids) == 0 ) exit

            ! Accumulate micrographs until the soft cap is exceeded.
            chunk_nptcls = 0
            do imic = 1, size(nptcls)
                chunk_nptcls = chunk_nptcls + nptcls(imic)
                if( chunk_nptcls > self%coarse_defaults%pop_threshold ) exit
            end do
            if( chunk_nptcls == 0 ) exit

            ! Create the chunk folder and populate chunk fields
            self%last_id_coarse       = self%last_id_coarse + 1
            chunk_id                  = self%last_id_coarse
            chunk_folder              = string(self%outdir_chunks_coarse%to_char() // &
                                               '/' // COARSE_PREFIX // int2str(chunk_id))
            call simple_mkdir(chunk_folder)
            new_chunk%id              = chunk_id
            new_chunk%nptcls          = chunk_nptcls
            new_chunk%nptcls_selected = chunk_nptcls
            new_chunk%folder          = simple_abspath(chunk_folder)
            new_chunk%projfile        = string(new_chunk%folder%to_char() // &
                                               '/' // COARSE_PREFIX // int2str(chunk_id) // METADATA_EXT)
            call self%generate_chunk_coarse_cline(new_chunk, new_chunk%nptcls_selected)

            ! Build the project file from the sliced record list, the list of its micrographs first
            call project_list%slice(ids(1), ids(imic), chunk_project_list)
            call write_chunk_mics(new_chunk%folder//'/'//CHUNK_MICS, chunk_project_list)
            call chunk_project%projrecords2proj(chunk_project_list)
            call chunk_project_list%kill()
            call chunk_project%update_projinfo(new_chunk%cline)
            call chunk_project%update_compenv(new_chunk%cline)

            ! the chunk jobs' queue partition, when the stage gives one
            if( self%partition%strlen() > 0 ) call chunk_project%compenv%set(1, 'qsys_partition', self%partition%to_char())

            ! the chunk exists from here on
            call chunk_project%write(new_chunk%projfile, tempfile=.true.)
            call chunk_project%kill()

            call self%append_chunk_coarse(new_chunk)
            call project_list%set_included_flags([ids(1), ids(imic)])

            call write_chunked_mics(project_list)

            write(logfhandle,'(A,I6,A,I8,A)') &
                '>>> COARSE CHUNK # ', chunk_id, ' GENERATED WITH ', chunk_nptcls, ' PARTICLES'
        end do

        ! Final ingestion: sweep any remaining sub-threshold un-included particles
        ! into a coarse chunk flagged as rejection-complete so the fine-tier final
        ! flush consumes them without a coarse 2D classification. The flags are
        ! recorded by FINAL_INGESTION_MARKER so a restart restores them.
        if( self%final_ingestion ) then
            included = project_list%get_included_flags()
            ids      = pack(project_list%get_ids(),    .not. included)
            nptcls   = pack(project_list%get_nptcls(), .not. included)
            if( size(ids) > 0 ) then
                self%last_id_coarse       = self%last_id_coarse + 1
                chunk_id                  = self%last_id_coarse
                chunk_folder              = string(self%outdir_chunks_coarse%to_char() // &
                                                   '/' // COARSE_PREFIX // int2str(chunk_id))
                call simple_mkdir(chunk_folder)
                new_chunk%id              = chunk_id
                new_chunk%nptcls          = sum(nptcls)
                new_chunk%nptcls_selected = sum(nptcls)
                new_chunk%folder          = simple_abspath(chunk_folder)
                new_chunk%projfile        = string(new_chunk%folder%to_char() // &
                                                   '/' // COARSE_PREFIX // int2str(chunk_id) // METADATA_EXT)
                call self%generate_chunk_coarse_cline(new_chunk, new_chunk%nptcls_selected)
                call project_list%slice(ids(1), ids(size(ids)), chunk_project_list)
                call write_chunk_mics(new_chunk%folder//'/'//CHUNK_MICS, chunk_project_list)
                call chunk_project%projrecords2proj(chunk_project_list)
                call chunk_project_list%kill()
                call chunk_project%update_projinfo(new_chunk%cline)
                call chunk_project%update_compenv(new_chunk%cline)
                ! the marker before the project: a staged chunk exists only with it
                call simple_touch(new_chunk%folder%to_char() // '/' // FINAL_INGESTION_MARKER)
                call chunk_project%write(new_chunk%projfile, tempfile=.true.)
                call chunk_project%kill()
                new_chunk%solve2D_complete = .true.
                new_chunk%rejection_complete  = .true.
                call self%append_chunk_coarse(new_chunk)
                call project_list%set_included_flags([ids(1), ids(size(ids))])
                call write_chunked_mics(project_list)
                write(logfhandle,'(A,I8,A)') &
                    '>>> FINAL INGESTION: STAGED ', new_chunk%nptcls, ' REMAINING PARTICLES FOR PASS 2'
            end if
        end if
        call timer_stop(t0, string('generate_chunks_coarse'))
    end subroutine generate_chunks_coarse

    ! Merges rejection-complete coarse chunks into fine chunks,
    ! each accumulating up to fine_defaults%pop_threshold selected particles.
    subroutine generate_chunks_fine( self )
        class(ptcl_sieve), intent(inout) :: self
        type(string), allocatable :: projfiles(:)
        integer,      allocatable :: consumed(:)
        type(chunk2D_state)     :: new_chunk
        type(sp_project)        :: chunk_project
        type(string)            :: chunk_folder
        integer(timer_int_kind) :: t0
        integer                 :: i, chunk_nptcls, chunk_nptcls_selected, chunk_id, n_consumed

        t0 = timer_start()
        do while( self%get_n_pass_1_non_rejected_ptcls() > self%fine_defaults%pop_threshold )
            allocate(projfiles(self%get_n_chunks_coarse()), consumed(self%get_n_chunks_coarse()))
            chunk_nptcls          = 0
            chunk_nptcls_selected = 0
            n_consumed            = 0

            do i = 1, self%get_n_chunks_coarse()
                associate( src => self%chunks_coarse(i) )
                    if( src%rejection_complete .and. .not. src%complete .and. .not. src%failed ) then
                        n_consumed            = n_consumed            + 1
                        chunk_nptcls_selected = chunk_nptcls_selected + src%nptcls_selected
                        chunk_nptcls          = chunk_nptcls          + src%nptcls
                        projfiles(n_consumed) = src%projfile
                        consumed(n_consumed)  = i
                    end if
                    if( chunk_nptcls_selected > self%fine_defaults%pop_threshold ) exit
                end associate
            end do
            if( n_consumed == 0 ) then
                deallocate(projfiles, consumed)
                exit
            end if
            projfiles = projfiles(:n_consumed)
            consumed  = consumed(:n_consumed)

            self%last_id_fine         = self%last_id_fine + 1
            chunk_id                  = self%last_id_fine
            chunk_folder              = string(self%outdir_chunks_fine%to_char() // &
                                               '/' // FINE_PREFIX // int2str(chunk_id))
            call simple_mkdir(chunk_folder)
            new_chunk%id              = chunk_id
            new_chunk%nptcls          = chunk_nptcls
            new_chunk%nptcls_selected = chunk_nptcls_selected
            new_chunk%folder          = simple_abspath(chunk_folder)
            new_chunk%projfile        = string(new_chunk%folder%to_char() // &
                                               '/' // FINE_PREFIX // int2str(chunk_id) // METADATA_EXT)
            call self%generate_chunk_fine_cline(new_chunk, new_chunk%nptcls_selected)

            call merge_and_clear(projfiles, chunk_folder, chunk_project, new_chunk%cline, self%partition)
            call write_consumed_coarse(new_chunk%folder//'/'//CONSUMED_COARSE, self%chunks_coarse(consumed)%id)

            ! The last fine chunk once final ingestion is signaled and every coarse chunk but those merged
            ! here is done. It carries no final flag: chunks end in any order, so the end of the intake is
            ! the empty final set, handed on once every chunk has ended (hand_off_final_set).
            if( self%final_ingestion .and. all_done_but(consumed) )then
                write(logfhandle,'(A,I6,A,I8,A,I8,A)') '>>> FINAL FINE CHUNK # ', chunk_id, &
                    ' GENERATED WITH ', chunk_nptcls_selected, '/', chunk_nptcls, ' PARTICLES'
            else
                write(logfhandle,'(A,I6,A,I8,A,I8,A)') '>>> FINE CHUNK # ', chunk_id, &
                    ' GENERATED WITH ', chunk_nptcls_selected, '/', chunk_nptcls, ' PARTICLES'
            end if

            ! the fine chunk exists from here on; then the coarse chunks it merged are complete (a
            ! restart completes them from CONSUMED_COARSE when a crash comes in between)
            call chunk_project%write(new_chunk%projfile, tempfile=.true.)
            call chunk_project%kill()
            do i = 1, size(consumed)
                self%chunks_coarse(consumed(i))%complete = .true.
                call simple_touch(self%chunks_coarse(consumed(i))%folder%to_char() // '/COMPLETE')
            end do

            call self%append_chunk_fine(new_chunk)
            deallocate(projfiles, consumed)

        end do

        ! Flush a final small fine chunk when final ingestion is signaled.
        ! NB: nested if statements are used here (rather than a single .and.-combined
        ! condition) because Fortran does not guarantee short-circuit evaluation of
        ! .and./.or.; referencing self%chunks_coarse(:) when chunks_coarse is
        ! unallocated (e.g. before any coarse chunk has been generated) is undefined
        ! behaviour and previously caused a segfault here.
        if( self%final_ingestion .and. self%get_n_chunks_coarse() > 0 ) then
            if( self%get_n_pass_1_non_rejected_ptcls() > 0 .and. &
                all(self%chunks_coarse(:)%rejection_complete .or. self%chunks_coarse(:)%failed) ) then
                allocate(projfiles(self%get_n_chunks_coarse()), consumed(self%get_n_chunks_coarse()))
                chunk_nptcls          = 0
                chunk_nptcls_selected = 0
                n_consumed            = 0
                do i = 1, self%get_n_chunks_coarse()
                    associate( src => self%chunks_coarse(i) )
                        if( src%rejection_complete .and. .not. src%complete .and. .not. src%failed ) then
                            n_consumed            = n_consumed + 1
                            chunk_nptcls_selected = chunk_nptcls_selected + src%nptcls_selected
                            chunk_nptcls          = chunk_nptcls + src%nptcls
                            projfiles(n_consumed) = src%projfile
                            consumed(n_consumed)  = i
                        end if
                    end associate
                end do
                if( n_consumed > 0 ) then
                    projfiles = projfiles(:n_consumed)
                    consumed  = consumed(:n_consumed)
                    self%last_id_fine         = self%last_id_fine + 1
                    chunk_id                  = self%last_id_fine
                    chunk_folder              = string(self%outdir_chunks_fine%to_char() // &
                                                       '/' // FINE_PREFIX // int2str(chunk_id))
                    call simple_mkdir(chunk_folder)
                    new_chunk%id              = chunk_id
                    new_chunk%nptcls          = chunk_nptcls
                    new_chunk%nptcls_selected = chunk_nptcls_selected
                    new_chunk%folder          = simple_abspath(chunk_folder)
                    new_chunk%projfile        = string(new_chunk%folder%to_char() // &
                                                       '/' // FINE_PREFIX // int2str(chunk_id) // METADATA_EXT)
                    call self%generate_chunk_fine_cline(new_chunk, new_chunk%nptcls_selected)
                    call merge_and_clear(projfiles, chunk_folder, chunk_project, new_chunk%cline, self%partition)
                    call write_consumed_coarse(new_chunk%folder//'/'//CONSUMED_COARSE, self%chunks_coarse(consumed)%id)
                    ! no final flag here either: the empty final set follows once every chunk has ended
                    call chunk_project%write(new_chunk%projfile, tempfile=.true.)
                    call chunk_project%kill()
                    do i = 1, size(consumed)
                        self%chunks_coarse(consumed(i))%complete = .true.
                        call simple_touch(self%chunks_coarse(consumed(i))%folder%to_char() // '/COMPLETE')
                    end do
                    call self%append_chunk_fine(new_chunk)
                    write(logfhandle,'(A,I6,A,I8,A,I8,A)') '>>> FINAL FINE CHUNK # ', chunk_id, &
                        ' GENERATED WITH ', chunk_nptcls_selected, '/', chunk_nptcls, ' PARTICLES'
                end if
                deallocate(projfiles, consumed)
            end if
        end if

        call timer_stop(t0, string('generate_chunks_fine'))

    contains

        ! .true. when every coarse chunk is complete or failed, or among @p merged (the ones the fine
        ! chunk being made consumes, marked complete once it exists)
        logical function all_done_but( merged )
            integer, intent(in) :: merged(:)
            integer :: k
            all_done_but = .true.
            do k = 1, self%get_n_chunks_coarse()
                if( self%chunks_coarse(k)%complete .or. self%chunks_coarse(k)%failed ) cycle
                if( any(merged == k) ) cycle
                all_done_but = .false.
                return
            end do
        end function all_done_but

    end subroutine generate_chunks_fine

    ! --------------------------------------------------------------------------
    ! COMMAND-LINE BUILDERS
    ! --------------------------------------------------------------------------

    ! The starting low-pass limit (A) the sieve gives its chunks' solve2D: the one given, or 0 when
    ! none was, and solve2D then derives it from the mask diameter. Parameter validation lifts an
    ! unset lpstart (0) to Nyquist (fny, twice the pixel size), so only a limit above Nyquist counts
    ! as given; testing for a positive value passed Nyquist to every chunk as its starting limit.
    pure real function sieve_lpstart( params )
        type(parameters), intent(in) :: params
        sieve_lpstart = 0.
        if( params%lpstart > params%fny ) sieve_lpstart = params%lpstart
    end function sieve_lpstart

    ! The settings a parameters object gives the sieve: the standalone sieve commander and the
    ! tests. The streaming stages fill their own (their mask diameter is not a parameter there).
    function sieve_settings( params ) result( settings )
        type(parameters), intent(in) :: params
        type(ptcl_sieve_settings) :: settings
        settings%mskdiam        = params%mskdiam
        settings%lpstart        = sieve_lpstart(params)
        settings%nchunks        = params%nchunks
        settings%nthr           = params%nthr
        settings%nparts         = params%nparts
        settings%single_pass    = params%single_pass == 'yes'
        settings%use_model      = params%use_model   /= 'no'
        settings%refs           = params%refs
        settings%pop_coarse     = params%nptcls_coarse
        settings%pop_fine       = params%nptcls_fine
        settings%lpstop_coarse  = params%lpstop_coarse
        settings%lpstop_fine    = params%lpstop_fine
        settings%box_coarse     = params%box_coarse
        settings%box_fine       = params%box_fine
        settings%nsample_coarse = params%nsample_coarse
        settings%nsample_fine   = params%nsample_fine
        settings%ncls_coarse    = params%ncls_coarse
        settings%ncls_fine      = params%ncls_fine
    end function sieve_settings

    ! Populates the solve2D command line for a coarse chunk with:
    ! program name, project file and name, no-mkdir flag, thread count, mask
    ! diameter, class count, low-pass stop cutoff (DEFAULT_MICRO_P1_LP), and
    ! wall-time limit.
    subroutine generate_chunk_coarse_cline( self, new_chunk, nptcls )
        class(ptcl_sieve),   intent(inout) :: self
        type(chunk2D_state), intent(inout) :: new_chunk
        integer,             intent(in)    :: nptcls
        type(string) :: server_address
        if( .not. allocated(new_chunk%cline) ) allocate(new_chunk%cline)
        server_address = self%qenv%get_persistent_worker_server_address()
        associate( cline => new_chunk%cline )
            call cline%set('prg',                               'solve2D')
            call cline%set('projfile',                    new_chunk%projfile)
            call cline%set('projname',                        'chunk_coarse')
            call cline%set('mkdir',                                     'no')
            call cline%set('nthr',                                 self%nthr)
            call cline%set('mskdiam',                           self%mskdiam)
            call cline%set('box_crop',         self%coarse_defaults%box_crop)
            call cline%set('nsample', min(self%coarse_defaults%nsample, nptcls))
            call cline%set('ncls',             self%coarse_defaults%ncls)
            if( self%coarse_defaults%lpstart > 0.0 ) call cline%set('lpstart', self%coarse_defaults%lpstart)
            if( self%coarse_defaults%lpstop  > 0.0 ) call cline%set('lpstop',  self%coarse_defaults%lpstop)
            call cline%set('walltime',                      DEFAULT_WALLTIME)
            if( self%nparts > 1             ) call cline%set('nparts',           self%nparts)
            if( server_address%strlen() > 0 ) call cline%set('worker_server', server_address)
            if( self%qenv%get_persistent_worker_nthr() > 0 ) call cline%set('worker_server_nthr', self%qenv%get_persistent_worker_nthr())
        end associate
        call server_address%kill()
    end subroutine generate_chunk_coarse_cline

    ! Populates the solve2D command line for a fine chunk.
    subroutine generate_chunk_fine_cline( self, new_chunk, nptcls )
        class(ptcl_sieve),   intent(inout) :: self
        type(chunk2D_state), intent(inout) :: new_chunk
        integer,             intent(in)    :: nptcls
        type(string) :: server_address
        if( .not. allocated(new_chunk%cline) ) allocate(new_chunk%cline)
        server_address = self%qenv%get_persistent_worker_server_address()
        associate( cline => new_chunk%cline )
            call cline%set('prg',                               'solve2D')
            call cline%set('projfile',                    new_chunk%projfile)
            call cline%set('projname',                          'chunk_fine')
            call cline%set('mkdir',                                     'no')
            call cline%set('nthr',                                 self%nthr)
            call cline%set('mskdiam',                           self%mskdiam)
            call cline%set('box_crop',            self%fine_defaults%box_crop)
            call cline%set('nsample',   min(self%fine_defaults%nsample, nptcls))
            call cline%set('ncls',                  self%fine_defaults%ncls)
            if( self%fine_defaults%lpstart > 0.0 ) call cline%set('lpstart', self%fine_defaults%lpstart)
            if( self%fine_defaults%lpstop  > 0.0 ) call cline%set('lpstop',  self%fine_defaults%lpstop)
            call cline%set('walltime',                      DEFAULT_WALLTIME)
            if( self%nparts > 1             ) call cline%set('nparts',           self%nparts)
            if( server_address%strlen() > 0 ) call cline%set('worker_server', server_address)
            if( self%qenv%get_persistent_worker_nthr() > 0 ) call cline%set('worker_server_nthr', self%qenv%get_persistent_worker_nthr())
        end associate
        call server_address%kill()
    end subroutine generate_chunk_fine_cline

    ! --------------------------------------------------------------------------
    ! COMBINATION
    ! --------------------------------------------------------------------------

    ! Merges completed chunk project files into a single combined project
    ! written to completedir. In coarse_only mode, combines rejection-complete
    ! coarse chunks; otherwise combines complete fine chunks.
    ! No-op if no eligible chunks exist or if the combined file already exists.
    subroutine combine_completed_chunks( self, combined_projfile, with_sigma2 )
        class(ptcl_sieve), intent(inout)        :: self
        type(string),      intent(in)           :: combined_projfile
        logical,           intent(in), optional :: with_sigma2
        type(string), allocatable :: projfiles(:)
        type(sp_project)        :: combined_project
        integer(timer_int_kind) :: t0
        integer                 :: i, nptcls_tot, nptcls_sel_tot, n_complete, n_chunks
        logical                 :: use_pass_1, l_with_sigma2
        l_with_sigma2 = .true.
        if( present(with_sigma2) ) l_with_sigma2 = with_sigma2

        use_pass_1 = self%coarse_only
        if( use_pass_1 ) then
            n_chunks = self%get_n_chunks_coarse()
        else
            n_chunks = self%get_n_chunks_fine()
        end if

        if( n_chunks == 0 ) return
        if( file_exists(combined_projfile) )       return

        t0 = timer_start()

        ! Collect projfiles from eligible completed chunks.
        allocate(projfiles(n_chunks))
        nptcls_tot     = 0
        nptcls_sel_tot = 0
        n_complete     = 0
        if( use_pass_1 ) then
            do i = 1, self%get_n_chunks_coarse()
                associate( chunk => self%chunks_coarse(i) )
                    if( chunk%rejection_complete .and. .not. chunk%failed ) then
                        n_complete            = n_complete + 1
                        projfiles(n_complete) = chunk%projfile
                        nptcls_tot            = nptcls_tot     + chunk%nptcls
                        nptcls_sel_tot        = nptcls_sel_tot + chunk%nptcls_selected
                    end if
                end associate
            end do
        else
            do i = 1, self%get_n_chunks_fine()
                associate( chunk => self%chunks_fine(i) )
                    if( chunk%complete .and. .not. chunk%failed ) then
                        n_complete            = n_complete + 1
                        projfiles(n_complete) = chunk%projfile
                        nptcls_tot            = nptcls_tot     + chunk%nptcls
                        nptcls_sel_tot        = nptcls_sel_tot + chunk%nptcls_selected
                    end if
                end associate
            end do
        end if
        if( n_complete == 0 ) then
            deallocate(projfiles)
            return
        end if
        projfiles = projfiles(:n_complete)
        if( l_with_sigma2 ) then
            call merge_chunk_projfiles(projfiles, simple_abspath(self%completedir), combined_project, write_proj=.false.)
        else
            call merge_chunk_projfiles_without_sigma2(projfiles, simple_abspath(self%completedir), combined_project)
        end if
        call combined_project%write(combined_projfile)
        call combined_project%kill()
        deallocate(projfiles)

        if( use_pass_1 ) then
            write(logfhandle,'(A,I6,A,I8,A,I8,A)') '>>> COMBINED ', n_complete, &
                ' COARSE CHUNKS INTO ', nptcls_sel_tot, '/', nptcls_tot, ' PARTICLES'
        else
            write(logfhandle,'(A,I6,A,I8,A,I8,A)') '>>> COMBINED ', n_complete, &
                ' FINE CHUNKS INTO ', nptcls_sel_tot, '/', nptcls_tot, ' PARTICLES'
        end if
        call timer_stop(t0, string('combine_completed_chunks'))
    end subroutine combine_completed_chunks

    ! --------------------------------------------------------------------------
    ! SUBMISSION AND COLLECTION
    ! --------------------------------------------------------------------------

    ! Submits pending chunks to the queue asynchronously, up to the nparallel
    ! concurrency limit. Priority order: fine > coarse.
    ! Skips chunks that are already running or complete. For each submitted
    ! chunk: changes into its working directory, dispatches the job, marks it
    ! as running, and releases its command line. Restores the original working
    ! directory on completion.
    subroutine submit( self )
        class(ptcl_sieve), intent(inout) :: self
        type(string)            :: cwd
        integer(timer_int_kind) :: t0
        integer                 :: i
        t0 = timer_start()
        call simple_getcwd(cwd)

        ! Submit fine chunks first.
        do i = 1, self%get_n_chunks_fine()
            if( self%get_n_chunks_running() >= self%nparallel ) exit
            associate( chunk => self%chunks_fine(i) )
                if( chunk%failed .or. chunk%complete ) cycle
                if( chunk%solve2D_running .or. chunk%solve2D_complete ) cycle
                call prepare_chunk_attempt(chunk)
                call chunk%job%start(self%qenv, chunk%cline, chunk%folder, CHUNK_JOB_LABEL)
                chunk%solve2D_running = .true.
                call chunk%cline%kill()
                write(logfhandle,'(A,I6)') '>>> INITIATED 2D ANALYSIS OF FINE CHUNK # ', chunk%id
            end associate
        end do

        ! Submit coarse chunks last (lowest priority).
        do i = 1, self%get_n_chunks_coarse()
            if( self%get_n_chunks_running() >= self%nparallel ) exit
            associate( chunk => self%chunks_coarse(i) )
                ! a complete chunk has been consumed and is never classified (a guard: one is normally
                ! classified already)
                if( chunk%failed .or. chunk%complete ) cycle
                if( chunk%solve2D_running .or. chunk%solve2D_complete ) cycle
                call prepare_chunk_attempt(chunk)
                call chunk%job%start(self%qenv, chunk%cline, chunk%folder, CHUNK_JOB_LABEL)
                chunk%solve2D_running = .true.
                call chunk%cline%kill()
                write(logfhandle,'(A,I6)') '>>> INITIATED 2D ANALYSIS OF COARSE CHUNK # ', chunk%id
            end associate
        end do

        call simple_chdir(cwd)
        CWD_GLOB = cwd%to_char()
        call timer_stop(t0, string('submit'))

    contains

        ! Before a submission: the chunk's project as made is kept for a retry (first attempt only),
        ! a stale exit status is removed, and the attempt is counted.
        subroutine prepare_chunk_attempt( chunk )
            type(chunk2D_state), intent(inout) :: chunk
            type(string) :: input, exit_code
            input     = chunk%folder//'/'//CHUNK_INPUT_PROJFILE
            exit_code = chunk%folder//'/'//CHUNK_EXIT_CODE
            if( .not. file_exists(input) ) call simple_copy_file(chunk%projfile, input)
            if( file_exists(exit_code) ) call del_file(exit_code)
            chunk%nattempts = chunk%nattempts + 1
        end subroutine prepare_chunk_attempt

    end subroutine submit

    ! Cancels the 2D jobs of the running chunks, when the stage stops (simple_qsys_job_record). A
    ! cancelled chunk writes no SOLVE2D_FINISHED, so a restart makes it afresh and submits it again.
    subroutine cancel( self )
        class(ptcl_sieve), intent(inout) :: self
        integer :: i, ncancelled
        ncancelled = 0
        do i = 1, self%get_n_chunks_fine()
            if( .not. self%chunks_fine(i)%solve2D_running ) cycle
            call self%chunks_fine(i)%job%cancel()
            ncancelled = ncancelled + 1
            self%chunks_fine(i)%solve2D_running = .false.
        end do
        do i = 1, self%get_n_chunks_coarse()
            if( .not. self%chunks_coarse(i)%solve2D_running ) cycle
            call self%chunks_coarse(i)%job%cancel()
            ncancelled = ncancelled + 1
            self%chunks_coarse(i)%solve2D_running = .false.
        end do
        if( ncancelled > 0 ) write(logfhandle,'(A,I6,A)') '>>> CANCELLED THE 2D JOBS OF ', ncancelled, ' RUNNING CHUNK(S)'
    end subroutine cancel

    ! Polls all running coarse and fine chunks for SOLVE2D_FINISHED,
    ! sentinel file. For each newly completed chunk: transitions it from running
    ! to complete and immediately runs class-average rejection.
    subroutine collect_and_reject( self )
        class(ptcl_sieve), intent(inout) :: self
        logical, allocatable :: cls_msk(:)
        type(sp_project)        :: spproj
        integer(timer_int_kind) :: t0
        integer                 :: i, non_zero, ncls
        real                    :: smpd_dummy
        t0 = timer_start()

        do i = 1, self%get_n_chunks_coarse()
            associate( chunk => self%chunks_coarse(i) )
                if( chunk%failed ) cycle
                if( chunk%solve2D_running ) then
                    if( file_exists(chunk%folder%to_char() // '/' // SOLVE2D_FINISHED) ) then
                        chunk%solve2D_running     = .false.
                        chunk%solve2D_complete = .true.
                        write(logfhandle,'(A,I6)') '>>> COMPLETED 2D ANALYSIS OF COARSE CHUNK # ', chunk%id
                    else if( chunk_job_failed(chunk) ) then
                        call self%fail_chunk(chunk, string(LABEL_COARSE), 'its 2D job ended without finishing')
                    end if
                end if
                call self%reject_cavgs(chunk, string(LABEL_COARSE))
                if( self%coarse_only .and. chunk%rejection_complete .and. .not. chunk%complete ) then
                    call spproj%read_segment('mic',    chunk%projfile)
                    call spproj%read_segment('ptcl2D', chunk%projfile)
                    call spproj%read_segment('cls2D',  chunk%projfile)
                    call spproj%read_segment('out',    chunk%projfile)
                    non_zero = spproj%os_ptcl2D%count_state_gt_zero()
                    self%n_accepted_ptcls = self%n_accepted_ptcls + non_zero
                    self%n_accepted_mics  = self%n_accepted_mics + spproj%os_mic%count_state_gt_zero()
                    self%n_rejected_ptcls = self%n_rejected_ptcls + spproj%os_ptcl2D%get_noris() - non_zero
                    ! chunks fast-tracked by final-ingestion (or with no surviving classes) may have
                    ! an empty os_out/cls2D segment; skip the jpeg preview refresh for those
                    if( spproj%os_out%get_noris() > 0 )then
                        call spproj%get_cavgs_stk(self%latest_stkname, ncls, smpd_dummy)
                        self%latest_jpeg = swap_suffix(self%latest_stkname, JPG_EXT, MRC_EXT)
                        call spproj%cavgs2jpg(self%latest_jpeg_inds, self%latest_jpeg, self%latest_jpeg_xtiles, self%latest_jpeg_ytiles, ignore_states=.true.)
                        self%latest_jpeg_pops       = spproj%os_cls2D%get_all_asint('pop')
                        self%latest_jpeg_res        = spproj%os_cls2D%get_all('res')
                        self%latest_jpeg_selection  = spproj%os_cls2D%get_all_asint('state')
                        allocate(cls_msk, source=self%latest_jpeg_inds /= 0)
                        self%latest_jpeg_inds       = pack(self%latest_jpeg_inds, cls_msk)
                        self%latest_jpeg_pops       = pack(self%latest_jpeg_pops, cls_msk)
                        self%latest_jpeg_res        = pack(self%latest_jpeg_res,  cls_msk)
                        self%latest_jpeg_selection  = pack(self%latest_jpeg_selection, cls_msk)
                        deallocate(cls_msk)
                    end if
                    call spproj%kill()
                    call self%hand_off(chunk%projfile)
                    call simple_touch(chunk%folder%to_char() // '/COMPLETE')
                    chunk%complete = .true.
                    write(logfhandle,'(A,I6)') '>>> FINALISED COARSE CHUNK # ', chunk%id
                end if
                if( (.not. self%coarse_only) .and. chunk%rejection_complete .and. .not. chunk%complete ) then
                    if( self%get_n_chunks_fine() == 0 ) then
                        call spproj%read_segment('cls2D',  chunk%projfile)
                        call spproj%read_segment('out',    chunk%projfile)
                        ! chunks fast-tracked by final-ingestion skip 2D classification entirely, so
                        ! their os_out/cls2D segments are empty; skip the jpeg preview refresh for those
                        if( spproj%os_out%get_noris() > 0 )then
                            call spproj%get_cavgs_stk(self%latest_stkname, ncls, smpd_dummy)
                            self%latest_jpeg = swap_suffix(self%latest_stkname, JPG_EXT, MRC_EXT)
                            call spproj%cavgs2jpg(self%latest_jpeg_inds, self%latest_jpeg, self%latest_jpeg_xtiles, self%latest_jpeg_ytiles, ignore_states=.true.)
                            self%latest_jpeg_pops       = spproj%os_cls2D%get_all_asint('pop')
                            self%latest_jpeg_res        = spproj%os_cls2D%get_all('res')
                            self%latest_jpeg_selection  = spproj%os_cls2D%get_all_asint('state')
                            allocate(cls_msk, source=self%latest_jpeg_inds /= 0)
                            self%latest_jpeg_inds       = pack(self%latest_jpeg_inds, cls_msk)
                            self%latest_jpeg_pops       = pack(self%latest_jpeg_pops, cls_msk)
                            self%latest_jpeg_res        = pack(self%latest_jpeg_res,  cls_msk)
                            self%latest_jpeg_selection  = pack(self%latest_jpeg_selection, cls_msk)
                            deallocate(cls_msk)
                        end if
                        call spproj%kill()
                    end if
                    if( chunk%nptcls_selected == 0 ) then
                        call simple_touch(chunk%folder%to_char() // '/COMPLETE')
                        chunk%complete = .true.
                        ! no fine chunk will count its particles: all rejected
                        self%n_rejected_ptcls = self%n_rejected_ptcls + chunk%nptcls
                        write(logfhandle,'(A,I6,A)') '>>> FINALISED EMPTY COARSE CHUNK # ', chunk%id, ' (NO SELECTED PARTICLES)'
                    end if
                end if
            end associate
        end do

        do i = 1, self%get_n_chunks_fine()
            associate( chunk => self%chunks_fine(i) )
                if( chunk%failed ) cycle
                if( chunk%solve2D_running ) then
                    if( file_exists(chunk%folder%to_char() // '/' // SOLVE2D_FINISHED) ) then
                        chunk%solve2D_running     = .false.
                        chunk%solve2D_complete = .true.
                        write(logfhandle,'(A,I6)') '>>> COMPLETED 2D ANALYSIS OF FINE CHUNK # ', chunk%id
                    else if( chunk_job_failed(chunk) ) then
                        call self%fail_chunk(chunk, string(LABEL_FINE), 'its 2D job ended without finishing')
                    end if
                end if
                call self%reject_cavgs(chunk, string(LABEL_FINE))
                if( chunk%rejection_complete .and. .not. chunk%complete ) then
                    call spproj%read_segment('mic',    chunk%projfile)
                    call spproj%read_segment('ptcl2D', chunk%projfile)
                    call spproj%read_segment('cls2D',  chunk%projfile)
                    call spproj%read_segment('out',    chunk%projfile)
                    non_zero = spproj%os_ptcl2D%count_state_gt_zero()
                    self%n_accepted_ptcls = self%n_accepted_ptcls + non_zero
                    self%n_accepted_mics  = self%n_accepted_mics + spproj%os_mic%count_state_gt_zero()
                    self%n_rejected_ptcls = self%n_rejected_ptcls + spproj%os_ptcl2D%get_noris() - non_zero
                    ! chunks with no surviving classes (e.g. all classes rejected) may have an
                    ! empty os_out/cls2D segment; skip the jpeg preview refresh for those
                    if( spproj%os_out%get_noris() > 0 )then
                        call spproj%get_cavgs_stk(self%latest_stkname, ncls, smpd_dummy)
                        self%latest_jpeg = swap_suffix(self%latest_stkname, JPG_EXT, MRC_EXT)
                        call spproj%cavgs2jpg(self%latest_jpeg_inds, self%latest_jpeg, self%latest_jpeg_xtiles, self%latest_jpeg_ytiles, ignore_states=.true.)
                        self%latest_jpeg_pops       = spproj%os_cls2D%get_all_asint('pop')
                        self%latest_jpeg_res        = spproj%os_cls2D%get_all('res')
                        self%latest_jpeg_selection  = spproj%os_cls2D%get_all_asint('state')
                        allocate(cls_msk, source=self%latest_jpeg_inds /= 0)
                        self%latest_jpeg_inds      = pack(self%latest_jpeg_inds, cls_msk)
                        self%latest_jpeg_pops      = pack(self%latest_jpeg_pops, cls_msk)
                        self%latest_jpeg_res       = pack(self%latest_jpeg_res,  cls_msk)
                        self%latest_jpeg_selection = pack(self%latest_jpeg_selection, cls_msk)
                        deallocate(cls_msk)
                    end if
                    call spproj%kill()
                    call self%hand_off(chunk%projfile)
                    call simple_touch(chunk%folder%to_char() // '/COMPLETE')
                    chunk%complete = .true.
                    write(logfhandle,'(A,I6)') '>>> FINALISED FINE CHUNK # ', chunk%id
                end if
            end associate
        end do

        call timer_stop(t0, string('collect_and_reject'))
    end subroutine collect_and_reject

    ! Alternate rejection path mirroring run_cavg_quality_selection logic:
    ! class-average quality model scoring, state mapping via map_cavgs_selection,
    ! and selected/rejected stack export.
    subroutine reject_cavgs( self, chunk, label )
        class(ptcl_sieve),   intent(inout) :: self
        type(chunk2D_state), intent(inout) :: chunk
        type(string),        intent(in)    :: label
        type(image), allocatable :: cavg_imgs(:), out_imgs(:)
        integer,     allocatable :: states(:)
        type(support_model_metrics) :: compat_metrics
        ! allocatable: a plain local is set from gfortran's default-initialiser copy, whose array
        ! descriptors -Wuninitialized reports at -O3 as read before set
        type(cavg_quality_result), allocatable :: quality
        type(string),              allocatable :: overlay_reasons(:)
        type(cavg_quality_model) :: model
        type(sp_project)         :: spproj
        type(string)             :: stkname, jpgname, stk_score
        integer(timer_int_kind)  :: t0
        integer                  :: iimg, nout, non_zero_ptcls, n_total_ptcls, ncls_score
        real                     :: smpd_score

        if( .not. chunk%solve2D_complete ) return
        if( chunk%failed )                    return
        if( chunk%rejection_complete )        return

        t0 = timer_start()

        call spproj%read(chunk%projfile)
        ! what scoring needs, checked first: a 2D run that left no usable class averages is a failure
        ! of the chunk, not of the stage
        if( .not. chunk_has_cavgs(spproj) ) then
            call spproj%kill()
            call self%fail_chunk(chunk, label, 'its 2D run left no usable class averages')
            call timer_stop(t0, string('reject_cavgs'))
            return
        end if
        ! Initialize the coarse/fine quality model and evaluate the class averages.
        call model%init_preset(CAVG_QUALITY_MODEL_SIEVE_DEFAULT)
        write(logfhandle,'(A,A,A,I6,A,L1,A,A,A,A)') '>>> ', label%to_char(), ' # ', chunk%id, &
            ' USING REJECTION MODEL=', self%model_rejection_enabled, ' NAME=', trim(model%name), ' CONTEXT=', trim(model%context)
        ! scored with the configured mask diameter, or the box's disc when it is 0 (stream fix plan,
        ! decision 7); the relational feature's mask radius needs the class averages' pixel size
        call spproj%get_cavgs_stk(stk_score, ncls_score, smpd_score)
        allocate(quality)
        if( self%model_rejection_enabled ) then
            call score_project_cavgs(spproj, model, self%mskdiam, cavg_imgs, quality, smpd=smpd_score)
        else
            call score_project_cavgs(spproj, model, self%mskdiam, cavg_imgs, quality, hard_gate_context=CAVG_QUALITY_CONTEXT_SIEVE)
        end if

        if( label == LABEL_COARSE ) then
            do iimg = 1, size(cavg_imgs)
                if( quality%states(iimg) == 0 ) then
                    call spproj%os_cls2D%set(iimg, 'state', 0)
                    call spproj%os_cls2D%set(iimg, 'rejection_reason', reason_token('coarse_reject', quality%reasons(iimg)))
                end if
            end do
            ! Map the coarse selection to the cluster-average level and write out the updated project file.
            states = spproj%os_cls2D%get_all_asint('state')
            call spproj%map_cavgs_selection(states)
            ! Train the coarse compatibility model if it has not yet converged, then infer the coarse compatibility scores for all class averages.
            if( .not. self%coarse_compatibility_model%converged() ) then
                call self%coarse_compatibility_model%train(spproj)
                call self%coarse_compatibility_model%get_support_model_metrics(compat_metrics)
                write(logfhandle,'(A,I6,A,3(F10.4,1X),A,3(F10.4,1X),A,L1,A,L1,A,L1)') &
                    '>>> COARSE COMPAT METRICS CHUNK # ', chunk%id, ' a/b/c=', &
                    compat_metrics%axis_a, compat_metrics%axis_b, compat_metrics%axis_c, ' da/db/dc=', &
                    compat_metrics%delta_a, compat_metrics%delta_b, compat_metrics%delta_c, ' valid=', &
                    compat_metrics%valid, ' delta_valid=', compat_metrics%delta_valid, ' converged=', compat_metrics%converged
                if( compat_metrics%converged ) then
                    write(logfhandle,'(A,I6)') '>>> COARSE COMPATIBILITY MODEL CONVERGED AT CHUNK # ', chunk%id
                end if
            end if
            call self%coarse_compatibility_model%infer(spproj)
        else
            do iimg = 1, size(cavg_imgs)
                if( quality%states(iimg) == 0 ) then
                    call spproj%os_cls2D%set(iimg, 'state', 0)
                    call spproj%os_cls2D%set(iimg, 'rejection_reason', reason_token('fine_reject', quality%reasons(iimg)))
                end if
            end do
            ! Train the fine compatibility model if it has not yet converged, then infer the fine compatibility scores for all class averages.
            if( .not. self%fine_compatibility_model%converged() ) then
                call self%fine_compatibility_model%train(spproj)
                call self%fine_compatibility_model%get_support_model_metrics(compat_metrics)
                write(logfhandle,'(A,I6,A,3(F10.4,1X),A,3(F10.4,1X),A,L1,A,L1,A,L1)') &
                    '>>> FINE COMPAT METRICS CHUNK # ', chunk%id, ' a/b/c=', &
                    compat_metrics%axis_a, compat_metrics%axis_b, compat_metrics%axis_c, ' da/db/dc=', &
                    compat_metrics%delta_a, compat_metrics%delta_b, compat_metrics%delta_c, ' valid=', &
                    compat_metrics%valid, ' delta_valid=', compat_metrics%delta_valid, ' converged=', compat_metrics%converged
                if( compat_metrics%converged ) then
                    write(logfhandle,'(A,I6)') '>>> FINE COMPATIBILITY MODEL CONVERGED AT CHUNK # ', chunk%id
                end if
            end if
            call self%fine_compatibility_model%infer(spproj)
        end if
        call model%kill()
        states = spproj%os_cls2D%get_all_asint('state')
        call spproj%map_cavgs_selection(states)
        non_zero_ptcls = spproj%os_ptcl2D%count_state_gt_zero()
        n_total_ptcls  = spproj%os_ptcl2D%get_noris()
        if( label == LABEL_COARSE ) then
            self%n_coarse_accepted_ptcls = self%n_coarse_accepted_ptcls + non_zero_ptcls
            self%n_coarse_rejected_ptcls = self%n_coarse_rejected_ptcls + n_total_ptcls - non_zero_ptcls
        else
            self%n_fine_accepted_ptcls   = self%n_fine_accepted_ptcls + non_zero_ptcls
            self%n_fine_rejected_ptcls   = self%n_fine_rejected_ptcls + n_total_ptcls - non_zero_ptcls
        end if
        call spproj%write(chunk%projfile)

        ! write selected
        allocate(out_imgs(count(states > 0)))
        nout    = 0
        stkname = swap_suffix(chunk%projfile, '_selected'//MRC_EXT, METADATA_EXT)
        jpgname = swap_suffix(stkname, JPG_EXT, MRC_EXT)
        do iimg = 1, size(states)
            if( states(iimg) > 0 ) then
                nout = nout + 1
                call out_imgs(nout)%copy(cavg_imgs(iimg))
            end if
        end do
        call write_imgarr(out_imgs, stkname)
        call dealloc_imgarr(out_imgs)
        call mrc2jpeg_tiled(stkname, jpgname)
        write(logfhandle,'(A,A)') '>>> JPEG ', jpgname%to_char()

        allocate(overlay_reasons(size(states)))
        do iimg = 1, size(states)
            overlay_reasons(iimg) = spproj%os_cls2D%get_str(iimg, 'rejection_reason')
        end do
        call write_rejection_reason_overlay_jpg(chunk, label, cavg_imgs, states, quality, overlay_reasons)
        deallocate(overlay_reasons)

        ! write rejected
        allocate(out_imgs(count(states == 0)))
        nout    = 0
        stkname = swap_suffix(chunk%projfile, '_rejected'//MRC_EXT, METADATA_EXT)
        jpgname = swap_suffix(stkname, JPG_EXT, MRC_EXT)
        do iimg = 1, size(states)
            if( states(iimg) == 0 ) then
                nout = nout + 1
                call out_imgs(nout)%copy(cavg_imgs(iimg))
            end if
        end do
        call write_imgarr(out_imgs, stkname)
        call dealloc_imgarr(out_imgs)
        call mrc2jpeg_tiled(stkname, jpgname)
        write(logfhandle,'(A,A)') '>>> JPEG ', jpgname%to_char()

        call simple_touch(chunk%folder%to_char() // '/REJECTION_FINISHED')
        chunk%nptcls_selected    = spproj%os_ptcl2D%count_state_gt_zero()
        chunk%rejection_complete = .true.
        write(logfhandle,'(A,A,A,I6,A,I8,A,I8,A)') '>>> COMPLETED REJECTION FOR ', &
            label%to_char(), ' # ', chunk%id, ' : ', &
            chunk%nptcls_selected, '/', chunk%nptcls, ' PARTICLES SELECTED'

        call self%cleanup_chunk(chunk, label, stk_score)
        call dealloc_imgarr(cavg_imgs)
        call spproj%kill()
        if( allocated(states) ) deallocate(states)
        call quality%kill()
        deallocate(quality)
        call timer_stop(t0, string('reject_cavgs'))
    end subroutine reject_cavgs

    ! A chunk whose 2D job failed, or whose result rejection cannot use. The first failure retries
    ! it in a fresh folder: the failed attempt's folder is kept as <folder>_attempt1, and the chunk
    ! starts again from the project it was made with. The second marks it failed and complete, and
    ! none of its particles is handed on.
    subroutine fail_chunk( self, chunk, label, reason )
        class(ptcl_sieve),   intent(inout) :: self
        type(chunk2D_state), intent(inout) :: chunk
        type(string),        intent(in)    :: label
        character(len=*),    intent(in)    :: reason
        type(string) :: attempt1, input
        chunk%solve2D_running  = .false.
        chunk%solve2D_complete = .false.
        attempt1 = chunk%folder//CHUNK_ATTEMPT1
        input    = chunk%folder//'/'//CHUNK_INPUT_PROJFILE
        if( chunk%nattempts < 2 .and. .not. dir_exists(attempt1) .and. file_exists(input) ) then
            write(logfhandle,'(A,A,A,I6,A,A,A)') '>>> WARNING: ', label%to_char(), ' # ', chunk%id, ' FAILED (', reason,&
                &'); RETRYING IT ONCE'
            call simple_rename(chunk%folder, attempt1)
            call simple_mkdir(chunk%folder)
            call carry_chunk_lists(attempt1, chunk%folder)
            input = attempt1//'/'//CHUNK_INPUT_PROJFILE
            call simple_copy_file(input, chunk%projfile)
            call simple_copy_file(input, chunk%folder//'/'//CHUNK_INPUT_PROJFILE)
            if( allocated(chunk%cline) ) call chunk%cline%kill()
            if( label == LABEL_COARSE ) then
                call self%generate_chunk_coarse_cline(chunk, chunk%nptcls_selected)
            else
                call self%generate_chunk_fine_cline(chunk, chunk%nptcls_selected)
            end if
            return
        end if
        write(logfhandle,'(A,A,A,I6,A,A,A,I8,A)') '>>> WARNING: ', label%to_char(), ' # ', chunk%id, ' FAILED AGAIN (', reason,&
            &'); DROPPING ITS ', chunk%nptcls, ' PARTICLES'
        call simple_touch(chunk%folder%to_char() // '/' // REJECTION_FAILED)
        call simple_touch(chunk%folder%to_char() // '/COMPLETE')
        chunk%failed             = .true.
        chunk%rejection_complete = .true.
        chunk%complete           = .true.
        self%n_failed_chunks     = self%n_failed_chunks + 1
        self%n_failed_ptcls      = self%n_failed_ptcls  + chunk%nptcls
    end subroutine fail_chunk

    subroutine cleanup_chunk( self, chunk, label, cavgs_stk )
        use simple_sigma2_state_file, only: SIGMA2_STATE_FNAME
        class(ptcl_sieve),   intent(inout) :: self
        type(chunk2D_state), intent(inout) :: chunk
        type(string),        intent(in)    :: label
        type(string),        intent(in)    :: cavgs_stk
        type(string), allocatable :: files(:)
        type(string)            :: fname_keep, fname_keep_cavgs, fname_keep_last_iter_jpeg, fname_keep_last_iter_stk
        type(string)            :: fname_keep_last_iter_even_stk, fname_keep_last_iter_odd_stk
        type(string)            :: fname_keep_sigma_final, fname_keep_sigma_iter_1, fname_keep_sigma_iter_2, fname
        integer(timer_int_kind) :: t0
        integer                 :: i, ndeleted, iter_idx, sigma_rank
        integer                 :: max_sigma_final_rank, max_sigma_iter_rank_1, max_sigma_iter_rank_2
        integer                 :: max_iter_even_stk, max_iter_odd_stk, max_iter_stk, max_iter_jpeg
        t0 = timer_start()

        call simple_list_files(chunk%folder%to_char() // '/*', files)
        if( .not. allocated(files) ) then
            call timer_stop(t0, string('cleanup_chunk'))
            return
        end if

        fname_keep                = basename(chunk%projfile)
        fname_keep_cavgs          = basename(cavgs_stk)
        fname_keep_last_iter_jpeg = ''
        fname_keep_last_iter_stk  = ''
        fname_keep_last_iter_even_stk = ''
        fname_keep_last_iter_odd_stk  = ''
        fname_keep_sigma_final    = ''
        fname_keep_sigma_iter_1   = ''
        fname_keep_sigma_iter_2   = ''
        max_iter_jpeg             = -1
        max_iter_stk              = -1
        max_iter_even_stk         = -1
        max_iter_odd_stk          = -1
        max_sigma_final_rank      = -1
        max_sigma_iter_rank_1     = -1
        max_sigma_iter_rank_2     = -1
        do i = 1, size(files)
            fname = basename(files(i))

            iter_idx = iter_jpeg_index(fname)
            if( iter_idx > max_iter_jpeg ) then
                max_iter_jpeg             = iter_idx
                fname_keep_last_iter_jpeg = fname
            end if

            iter_idx = iter_stack_index(fname)
            if( .not. (fname%has_substr('_even') .or. fname%has_substr('_odd')) ) then
                if( iter_idx > max_iter_stk ) then
                    max_iter_stk             = iter_idx
                    fname_keep_last_iter_stk = fname
                end if
            end if
            if( fname%has_substr('_even') ) then
                if( iter_idx > max_iter_even_stk ) then
                    max_iter_even_stk         = iter_idx
                    fname_keep_last_iter_even_stk = fname
                end if
            end if
            if( fname%has_substr('_odd') ) then
                if( iter_idx > max_iter_odd_stk ) then
                    max_iter_odd_stk         = iter_idx
                    fname_keep_last_iter_odd_stk = fname
                end if
            end if

            sigma_rank = sigma_file_rank(fname)
            if( sigma_rank >= 1000000 ) then
                if( sigma_rank > max_sigma_final_rank ) then
                    max_sigma_final_rank = sigma_rank
                    fname_keep_sigma_final = fname
                end if
            else if( sigma_rank > 0 ) then
                if( sigma_rank > max_sigma_iter_rank_1 ) then
                    max_sigma_iter_rank_2   = max_sigma_iter_rank_1
                    fname_keep_sigma_iter_2 = fname_keep_sigma_iter_1
                    max_sigma_iter_rank_1   = sigma_rank
                    fname_keep_sigma_iter_1 = fname
                else if( sigma_rank > max_sigma_iter_rank_2 ) then
                    max_sigma_iter_rank_2   = sigma_rank
                    fname_keep_sigma_iter_2 = fname
                end if
            end if
        end do

        ndeleted   = 0
        do i = 1, size(files)
            fname = basename(files(i))
            if( fname == fname_keep ) cycle
            if( fname == fname_keep_cavgs ) cycle
            if( fname == string(SOLVE2D_FINISHED) ) cycle
            if( fname == string('REJECTION_FINISHED') ) cycle
            if( fname == string('COMPLETE') ) cycle
            if( fname == string(REJECTION_FAILED) ) cycle
            if( fname == string(FINAL_INGESTION_MARKER) ) cycle
            if( fname == string(FRCS_FILE) ) cycle
            if( fname == string(SIGMA2_STATE_FNAME) ) cycle
            ! what the chunk took: a restart rebuilds chunked_mics.txt from it (policy section 4)
            if( fname == string(CHUNK_MICS)      ) cycle
            if( fname == string(CONSUMED_COARSE) ) cycle
            if( fname_keep_last_iter_jpeg%strlen() > 0 .and. fname == fname_keep_last_iter_jpeg ) cycle
            if( fname_keep_last_iter_stk%strlen()  > 0 .and. fname == fname_keep_last_iter_stk  ) cycle
            if( fname_keep_last_iter_even_stk%strlen() > 0 .and. fname == fname_keep_last_iter_even_stk ) cycle
            if( fname_keep_last_iter_odd_stk%strlen()  > 0 .and. fname == fname_keep_last_iter_odd_stk  ) cycle
            if( fname_keep_sigma_final%strlen()    > 0 .and. fname == fname_keep_sigma_final    ) cycle
            if( fname_keep_sigma_iter_1%strlen()   > 0 .and. fname == fname_keep_sigma_iter_1   ) cycle
            if( fname_keep_sigma_iter_2%strlen()   > 0 .and. fname == fname_keep_sigma_iter_2   ) cycle
            if( fname%has_substr('_selected.jpg') .or. fname%has_substr('_rejected.jpg') ) cycle
            if( fname%has_substr('_selected.jpeg') .or. fname%has_substr('_rejected.jpeg') ) cycle
            if( fname%has_substr('_all_reasons') ) cycle
            if( file_exists(files(i)) ) then
                call del_file(files(i))
                ndeleted = ndeleted + 1
            end if
        end do

        if( ndeleted > 0 ) then
            write(logfhandle,'(A,A,A,I6,A)') '>>> CLEANED ', label%to_char(), ' # ', chunk%id, ' (REMOVED NON-ESSENTIAL FILES)'
        end if

        call timer_stop(t0, string('cleanup_chunk'))

    contains

        ! Returns the iteration index for chunk-local JPEGs that follow the
        ! '*_iterNNN.jpg' or '*_iterNNN.jpeg' naming convention.
        ! Returns -1 when the file is not an iteration JPEG.
        pure integer function iter_jpeg_index( fname )
            type(string), intent(in) :: fname
            character(len=:), allocatable :: s
            integer :: n, p_iter, i, ch

            iter_jpeg_index = -1
            s = fname%to_char()
            n = len_trim(s)
            if( n < 4 ) return
            if( .not. ((n >= 4 .and. s(n-3:n) == '.jpg') .or. (n >= 5 .and. s(n-4:n) == '.jpeg')) ) return

            p_iter = index(s, '_iter', back=.true.)
            if( p_iter == 0 ) return
            i = p_iter + 5
            if( i > n ) return

            do while( i <= n )
                ch = iachar(s(i:i))
                if( ch < iachar('0') .or. ch > iachar('9') ) exit
                if( iter_jpeg_index < 0 ) iter_jpeg_index = 0
                iter_jpeg_index = 10 * iter_jpeg_index + ch - iachar('0')
                i = i + 1
            end do

            if( i == p_iter + 5 ) iter_jpeg_index = -1
        end function iter_jpeg_index

        ! Returns the iteration index for chunk-local stack files that follow the
        ! '*_iterNNN.mrc' or '*_iterNNN.mrcs' naming convention.
        ! Returns -1 when the file is not an iteration stack.
        pure integer function iter_stack_index( fname )
            type(string), intent(in) :: fname
            character(len=:), allocatable :: s
            integer :: n, p_iter, i, ch

            iter_stack_index = -1
            s = fname%to_char()
            n = len_trim(s)
            if( n < 4 ) return
            if( .not. ((n >= 4 .and. s(n-3:n) == '.mrc') .or. (n >= 5 .and. s(n-4:n) == '.mrcs')) ) return

            p_iter = index(s, '_iter', back=.true.)
            if( p_iter == 0 ) return
            i = p_iter + 5
            if( i > n ) return

            do while( i <= n )
                ch = iachar(s(i:i))
                if( ch < iachar('0') .or. ch > iachar('9') ) exit
                if( iter_stack_index < 0 ) iter_stack_index = 0
                iter_stack_index = 10 * iter_stack_index + ch - iachar('0')
                i = i + 1
            end do

            if( i == p_iter + 5 ) iter_stack_index = -1
        end function iter_stack_index

        ! Returns a rank for sigma candidate files.
        ! -1: not a sigma .star file
        ! >0 and <1000000: sigma .star with _iterNNN or _it_NNN (rank = NNN + 1)
        ! 1000000: sigma .star without an iteration suffix
        ! 2000000: sigma .star explicitly marked as final/combined
        pure integer function sigma_file_rank( fname )
            type(string), intent(in) :: fname
            character(len=:), allocatable :: s
            integer :: n, p_iter, i, ch, iter_val, ndigits

            sigma_file_rank = -1
            s = fname%to_char()
            n = len_trim(s)
            if( n < 5 ) return
            if( s(n-4:n) /= '.star' ) return
            if( index(s, 'sigma') == 0 ) return

            ! Explicit final/combined files should win over all iter files.
            if( index(s, 'final') > 0 .or. index(s, 'combined') > 0 ) then
                sigma_file_rank = 2000000
                return
            end if

            p_iter = index(s, '_iter', back=.true.)
            if( p_iter > 0 ) then
                i = p_iter + 5
            else
                p_iter = index(s, '_it_', back=.true.)
                if( p_iter > 0 ) then
                    i = p_iter + 4
                else
                    sigma_file_rank = 1000000
                    return
                end if
            end if
            if( i > n ) then
                sigma_file_rank = 1000000
                return
            end if

            iter_val = 0
            ndigits = 0
            do while( i <= n )
                ch = iachar(s(i:i))
                if( ch < iachar('0') .or. ch > iachar('9') ) exit
                iter_val = 10 * iter_val + ch - iachar('0')
                ndigits = ndigits + 1
                i = i + 1
            end do

            if( ndigits > 0 ) then
                sigma_file_rank = iter_val + 1
            else
                sigma_file_rank = 1000000
            end if
        end function sigma_file_rank

    end subroutine cleanup_chunk

    ! Writes a third JPEG containing all class averages with reason-coded borders
    ! and emits a sidecar key file documenting the color mapping.
    subroutine write_rejection_reason_overlay_jpg( chunk, label, cavg_imgs, states, quality, rejection_reasons )
        type(chunk2D_state),       intent(in)    :: chunk
        type(string),              intent(in)    :: label
        type(image),               intent(inout) :: cavg_imgs(:)
        integer,                   intent(in)    :: states(:)
        type(cavg_quality_result), intent(in)    :: quality
        type(string),              intent(in)    :: rejection_reasons(:)
        real, allocatable :: rgb_map(:,:,:)
        type(image)  :: tile_img, work_img
        type(string) :: jpgname, keyname
        integer      :: ncls, xtiles, ytiles
        integer      :: icls, ix, iy, ldim(3), borderw, g8
        integer      :: x_start, x_end, y_start, y_end, iu
        integer      :: reason_code

        ncls = size(cavg_imgs)
        if( ncls == 0 ) return

        xtiles = max(1, floor(sqrt(real(ncls))))
        ytiles = ceiling(real(ncls) / real(xtiles))
        call tile_img%new([xtiles * JPEG_DIM, ytiles * JPEG_DIM, 1], cavg_imgs(1)%get_smpd())

        ldim = cavg_imgs(1)%get_ldim()
        call work_img%new(ldim, cavg_imgs(1)%get_smpd())

        do icls = 1, ncls
            call work_img%copy(cavg_imgs(icls))
            call work_img%fft
            if( ldim(1) > JPEG_DIM ) then
                call work_img%clip_inplace([JPEG_DIM, JPEG_DIM, 1])
            else
                call work_img%pad_inplace([JPEG_DIM, JPEG_DIM, 1], backgr=0., antialiasing=.false.)
            end if
            call work_img%ifft
            ix = mod(icls - 1, xtiles) + 1
            iy = (icls - 1) / xtiles + 1
            call tile_img%tile(work_img, ix, iy)
        end do

        rgb_map = tile_img%get_rmat()
        rgb_map(:,:,1) = max(0.0, min(255.0, rgb_map(:,:,1))) / 255.0

        ! Encode all class pixels as neutral RGB so the tile content stays grayscale
        ! while allowing colored overlays on selected border pixels.
        do iy = 1, size(rgb_map,2)
            do ix = 1, size(rgb_map,1)
                g8 = nint(max(0.0, min(1.0, rgb_map(ix,iy,1))) * 255.0)
                rgb_map(ix,iy,1) = jpg_rgb_code(g8, g8, g8)
            end do
        end do

        borderw = 3
        do icls = 1, ncls
            ix = mod(icls - 1, xtiles) + 1
            iy = (icls - 1) / xtiles + 1
            x_start = (ix - 1) * JPEG_DIM + 1
            x_end   = ix * JPEG_DIM
            y_start = (iy - 1) * JPEG_DIM + 1
            y_end   = iy * JPEG_DIM

            call paint_mask_outline(rgb_map, cavg_imgs(icls), x_start, y_start)

            if( states(icls) > 0 ) then
                reason_code = -1
            else if( rejection_reasons(icls)%strlen() > 0 ) then
                reason_code = reason_code_from_text(rejection_reasons(icls))
            else if( quality%states(icls) == 0 ) then
                reason_code = quality%reasons(icls)
            else
                reason_code = 100
            end if
            call paint_reason_border(rgb_map, x_start, x_end, y_start, y_end, borderw, reason_code)
        end do

        call draw_reason_key_swatches(rgb_map)
        ! Force deterministic [0,1] range for RGB packing in simple_jpg.
        rgb_map(1,1,1) = 0.0
        rgb_map(1,2,1) = 1.0

        call tile_img%set_rmat(rgb_map, .false.)
        jpgname = swap_suffix(chunk%projfile, '_all_reasons'//JPG_EXT, METADATA_EXT)
        call tile_img%write_jpg(jpgname, colorspec=3)
        write(logfhandle,'(A,A)') '>>> JPEG ', jpgname%to_char()

        keyname = string(jpgname%to_char() // '.key.txt')
        open(newunit=iu, file=keyname%to_char(), status='replace', action='write')
        write(iu,'(A)') 'Rejection Reason Color Key'
        write(iu,'(A)') 'Selected (state>0): green'
        write(iu,'(A)') 'Compatibility reject: orange'
        write(iu,'(A)') 'POP: red'
        write(iu,'(A)') 'BAD_PIXELS: magenta'
        write(iu,'(A)') 'NO_COMPONENT: cyan'
        write(iu,'(A)') 'MASK_GEOMETRY: yellow'
        write(iu,'(A)') 'MODEL_REJECT: blue'
        close(iu)
        write(logfhandle,'(A,A)') '>>> KEY  ', keyname%to_char()

        if( allocated(rgb_map) ) deallocate(rgb_map)
        call tile_img%kill()
        call work_img%kill()

    contains

        pure real function reason_color(code)
            integer, intent(in) :: code
            select case(code)
                case(-1)
                    reason_color = jpg_rgb_code( 46, 204, 113) ! selected
                case(100)
                    reason_color = jpg_rgb_code(255, 165,   0) ! compatibility reject
                case(CAVG_REJECT_REASON_POP)
                    reason_color = jpg_rgb_code(220,  20,  60)
                case(CAVG_REJECT_REASON_BAD_PIXELS)
                    reason_color = jpg_rgb_code(255,   0, 255)
                case(CAVG_REJECT_REASON_NO_COMPONENT)
                    reason_color = jpg_rgb_code(  0, 200, 200)
                case(CAVG_REJECT_REASON_MASK_GEOMETRY)
                    reason_color = jpg_rgb_code(255, 220,   0)
                case(CAVG_REJECT_REASON_MODEL)
                    reason_color = jpg_rgb_code( 30, 144, 255)
                case default
                    reason_color = jpg_rgb_code(180, 180, 180)
            end select
        end function reason_color

        ! the reason's code from its text, written with underscores for blanks (reason_token) or not
        integer function reason_code_from_text(reason_text)
            type(string), intent(in) :: reason_text
            type(string) :: txt
            txt = blanks_for_underscores(reason_text%to_char())
            reason_code_from_text = 100
            if( txt%has_substr('low population') ) then
                reason_code_from_text = CAVG_REJECT_REASON_POP
            else if( txt%has_substr('bad pixels') ) then
                reason_code_from_text = CAVG_REJECT_REASON_BAD_PIXELS
            else if( txt%has_substr('no mask component') ) then
                reason_code_from_text = CAVG_REJECT_REASON_NO_COMPONENT
            else if( txt%has_substr('mask geometry issues') ) then
                reason_code_from_text = CAVG_REJECT_REASON_MASK_GEOMETRY
            else if( txt%has_substr('learned model') ) then
                reason_code_from_text = CAVG_REJECT_REASON_MODEL
            end if
        end function reason_code_from_text

        pure subroutine paint_reason_border(rmap, xs, xe, ys, ye, width, code)
            real,    intent(inout) :: rmap(:,:,:)
            integer, intent(in)    :: xs, xe, ys, ye, width, code
            integer :: i, j
            real    :: col
            col = reason_color(code)
            do j = ys, ye
                do i = xs, min(xe, xs + width - 1)
                    rmap(i,j,1) = col
                end do
                do i = max(xs, xe - width + 1), xe
                    rmap(i,j,1) = col
                end do
            end do
            do i = xs, xe
                do j = ys, min(ye, ys + width - 1)
                    rmap(i,j,1) = col
                end do
                do j = max(ys, ye - width + 1), ye
                    rmap(i,j,1) = col
                end do
            end do
        end subroutine paint_reason_border

        ! Paint a 1px contour of the Otsu binary mask in light blue on one tile.
        subroutine paint_mask_outline(rmap, src_img, x_start, y_start)
            real,        intent(inout) :: rmap(:,:,:)
            type(image), intent(inout) :: src_img
            integer,     intent(in)    :: x_start, y_start
            real,    allocatable :: mask_vals(:,:,:)
            real,    allocatable :: weight_vals(:,:,:)
            integer, allocatable :: cc_sizes(:)
            type(image)     :: local_img, mask_img
            type(image_bin) :: mask_bin, cc_img
            integer         :: ldim_local(3), i, j, imorph
            integer         :: nx, ny
            real            :: cx, cy, r2, r2max, radial_w
            logical         :: boundary

            ldim_local = src_img%get_ldim()
            call local_img%copy(src_img)
            call local_img%zero_edgeavg()
            call local_img%bp(0., 10.)
            call local_img%fft
            if( ldim_local(1) > JPEG_DIM ) then
                call local_img%clip_inplace([JPEG_DIM, JPEG_DIM, 1])
            else
                call local_img%pad_inplace([JPEG_DIM, JPEG_DIM, 1], backgr=0., antialiasing=.false.)
            end if
            call local_img%ifft

            ! Center-weight intensities before Otsu so dark/bright edge backgrounds
            ! are less likely to dominate the selected foreground component.
            weight_vals = local_img%get_rmat()
            nx = size(weight_vals, 1)
            ny = size(weight_vals, 2)
            cx = 0.5 * real(nx + 1)
            cy = 0.5 * real(ny + 1)
            r2max = max(1.0, (0.5 * real(min(nx, ny)))**2)
            do j = 1, ny
                do i = 1, nx
                    r2 = (real(i) - cx)**2 + (real(j) - cy)**2
                    radial_w = 0.1 + 0.9 * max(0.0, 1.0 - min(1.0, r2 / r2max))
                    weight_vals(i,j,1) = weight_vals(i,j,1) * radial_w
                end do
            end do

            call mask_img%copy(local_img)
            call mask_img%set_rmat(weight_vals, .false.)
            call otsu_img(mask_img)
            ! Apply 5 px morphological closing to the binary Otsu mask.
            call mask_bin%transfer2bimg(mask_img)
            do imorph = 1, PREPROCESS_MORPH_SIZE
                call mask_bin%dilate()
            end do
            do imorph = 1, PREPROCESS_MORPH_SIZE
                call mask_bin%erode()
            end do

            ! Keep only the largest connected foreground component in the mask.
            call mask_bin%find_ccs(cc_img)
            cc_sizes = cc_img%size_ccs()
            if( size(cc_sizes) > 0 .and. maxval(cc_sizes) > 0 )then
                call cc_img%cc2bin(maxloc(cc_sizes, dim=1))
                call mask_bin%copy_bimg(cc_img)
            end if

            mask_vals = mask_bin%get_rmat()

            do j = 1, JPEG_DIM
                do i = 1, JPEG_DIM
                    if( mask_vals(i,j,1) < 0.5 ) cycle
                    boundary = (i == 1) .or. (i == JPEG_DIM) .or. (j == 1) .or. (j == JPEG_DIM)
                    if( .not. boundary ) then
                        boundary = mask_vals(i-1,j,1) < 0.5 .or. mask_vals(i+1,j,1) < 0.5 .or. &
                                   mask_vals(i,j-1,1) < 0.5 .or. mask_vals(i,j+1,1) < 0.5
                    end if
                    if( boundary ) rmap(x_start + i - 1, y_start + j - 1, 1) = jpg_rgb_code(120, 205, 255)
                end do
            end do
            if( allocated(weight_vals) ) deallocate(weight_vals)
            if( allocated(cc_sizes)  ) deallocate(cc_sizes)
            if( allocated(mask_vals) ) deallocate(mask_vals)
            call mask_bin%kill_bimg()
            call mask_img%kill()
            call local_img%kill()
        end subroutine paint_mask_outline

        pure subroutine draw_reason_key_swatches(rmap)
            real, intent(inout) :: rmap(:,:,:)
            integer, parameter :: ncolors = 7, box = 12, gap = 4, margin = 6
            integer :: i, x0, y0, x1, y1, c
            integer :: codes(ncolors)
            codes = [ -1, 100, CAVG_REJECT_REASON_POP, CAVG_REJECT_REASON_BAD_PIXELS, &
                      CAVG_REJECT_REASON_NO_COMPONENT, CAVG_REJECT_REASON_MASK_GEOMETRY, &
                  CAVG_REJECT_REASON_MODEL ]
            y0 = margin
            do i = 1, ncolors
                x0 = margin + (i - 1) * (box + gap)
                x1 = min(size(rmap,1), x0 + box - 1)
                y1 = min(size(rmap,2), y0 + box - 1)
                do c = x0, x1
                    rmap(c, y0:y1, 1) = reason_color(codes(i))
                end do
            end do
        end subroutine draw_reason_key_swatches

    end subroutine write_rejection_reason_overlay_jpg

    ! ============================================================================
    ! MODULE-LEVEL HELPERS
    ! ============================================================================

    ! Merges a list of source project files into chunk_project within the given
    ! output directory, updates projinfo and compenv from cline, kills stale 2D
    ! orientation sets and output oris, and removes intermediate files (FRCs,
    ! class-average stacks, sigma2 star file) carried over from the merge.
    ! Sets the chunk jobs' queue partition @p partition when one is given.
    subroutine merge_and_clear( projfiles, outdir, chunk_project, cline, partition )
        type(string),     intent(in)    :: projfiles(:)
        type(string),     intent(in)    :: outdir
        type(sp_project), intent(inout) :: chunk_project
        type(cmdline),    intent(inout) :: cline
        type(string),     intent(in)    :: partition
        !call merge_chunk_projfiles(projfiles, outdir, chunk_project, write_proj=.false.)
        call merge_chunk_projfiles_without_sigma2(projfiles, outdir, chunk_project)
        call chunk_project%update_projinfo(cline)
        call chunk_project%update_compenv(cline)
        call chunk_project%os_cls2D%kill()
        call chunk_project%os_cls3D%kill()
        call chunk_project%os_out%kill()
        if( file_exists(string(outdir%to_char() // '/' // FRCS_FILE))        ) call del_file(string(outdir%to_char() // '/' // FRCS_FILE))
        if( file_exists(string(outdir%to_char() // '/cavgs.mrc'))            ) call del_file(string(outdir%to_char() // '/cavgs.mrc'))
        if( file_exists(string(outdir%to_char() // '/cavgs_odd.mrc'))        ) call del_file(string(outdir%to_char() // '/cavgs_odd.mrc'))
        if( file_exists(string(outdir%to_char() // '/cavgs_even.mrc'))       ) call del_file(string(outdir%to_char() // '/cavgs_even.mrc'))
        if( file_exists(string(outdir%to_char() // '/sigma2_combined.star')) ) call del_file(string(outdir%to_char() // '/sigma2_combined.star'))
        if( partition%strlen() > 0 ) call chunk_project%compenv%set(1, 'qsys_partition', partition%to_char())
    end subroutine merge_and_clear

    ! Returns a copy of arr with duplicate string entries removed, preserving
    ! the order of first occurrence.
    function remove_duplicates( arr ) result( unique )
        type(string), allocatable, intent(in) :: arr(:)
        type(string), allocatable :: unique(:)
        integer :: i, j, n, new_size
        logical :: is_duplicate
        n        = size(arr)
        new_size = 0
        allocate(unique(n))
        do i = 1, n
            is_duplicate = .false.
            do j = 1, new_size
                if( arr(i) == unique(j) ) then
                    is_duplicate = .true.
                    exit
                end if
            end do
            if( .not. is_duplicate ) then
                new_size         = new_size + 1
                unique(new_size) = arr(i)
            end if
        end do
        unique = unique(1 : new_size)
    end function remove_duplicates

    ! Starts a timer and returns the tick value.
    integer(timer_int_kind) function timer_start()
        timer_start = tic()
    end function timer_start

    ! Stops the timer and, when DEBUG is true, logs the elapsed time with the
    ! provided subroutine name to logfhandle.
    subroutine timer_stop( t0, routine_name )
        integer(timer_int_kind), intent(in) :: t0
        type(string),            intent(in) :: routine_name
        real(timer_int_kind) :: elapsed
        if( .not. DEBUG ) return
        elapsed = toc(t0)
        write(logfhandle,'(A,A,A,F8.1)') 'simple_ptcl_sieve->', routine_name%to_char(), ' execution time:', elapsed
        call flush(logfhandle)
    end subroutine timer_stop

    ! Hands a finished chunk's project to the next stage: a copy in completedir, with the groups of
    ! the newest optics map applied by import index when the sieve was given an optics directory
    ! (the chunks themselves carry no optics groups; merged fine chunks would offset them). Either
    ! way the copy is written as <stem>.tmp and renamed, so the stage watching completedir for
    ! *.simple never reads a partial project.
    subroutine hand_off( self, projfile )
        class(ptcl_sieve), intent(in) :: self
        type(string),      intent(in) :: projfile
        type(string) :: dst, tmp
        dst = self%completedir // '/' // basename(projfile)
        if( self%optics_dir%strlen() > 0 )then
            call copy_project_with_optics_map(projfile, dst, self%optics_dir)
        else
            tmp = swap_suffix(dst, '.tmp', METADATA_EXT)
            call simple_copy_file(projfile, tmp)
            call simple_rename(tmp, dst)
        endif
    end subroutine hand_off

    ! With final ingestion set and every particle through (no record left to chunk, every chunk
    ! complete or failed), an empty project with sieve_final=yes is handed on, once per chunk count.
    ! It is the sieve's only final signal; no chunk carries the flag. Chunks end in any order, so a
    ! flag on the last chunk made could reach the pool before an earlier chunk still running, and the
    ! pool would publish its final result without that chunk's particles. Written in the cycle that
    ! hands off the last chunk (collect_and_reject runs first), it follows every chunk's hand-off,
    ! and the pool takes final sets last (pool2D_policy.md). New chunks after a retraction change the
    ! name, so the next final ingestion hands on a new one.
    subroutine hand_off_final_set( self, project_list )
        class(ptcl_sieve), intent(inout) :: self
        type(rec_list),    intent(in)    :: project_list
        logical, allocatable :: included(:)
        type(sp_project) :: final_set
        type(string)     :: dst
        if( project_list%size() > 0 ) then
            included = project_list%get_included_flags()
            if( .not. all(included) ) return
        end if
        if( self%get_n_chunks_coarse() > 0 ) then
            if( .not. all(self%chunks_coarse(:)%complete .or. self%chunks_coarse(:)%failed) ) return
        end if
        if( self%get_n_chunks_fine() > 0 ) then
            if( .not. all(self%chunks_fine(:)%complete .or. self%chunks_fine(:)%failed) ) return
        end if
        dst = self%completedir//'/'//SIEVE_FINAL_SET_FBODY//'c'//int2str(self%get_n_chunks_coarse())//&
            &'_f'//int2str(self%get_n_chunks_fine())//METADATA_EXT
        if( file_exists(dst) ) return
        call final_set%os_out%new(1, is_ptcl=.false.)
        call final_set%os_out%set(1, 'sieve_final', 'yes')
        call final_set%write(dst, tempfile=.true.)
        call final_set%kill()
        write(logfhandle,'(A,A)') '>>> EVERY PARTICLE IS THROUGH THE SIEVE; FINAL SET HANDED ON: ', dst%to_char()
    end subroutine hand_off_final_set

    ! A restart: an unfinished chunk whose 2D job recorded itself and wrote no exit status may still
    ! run (a stopped stage cancels its jobs, a crashed one does not). The job is cancelled, the folder
    ! set aside, and the chunk made afresh from its project as made, so the resubmitted job never
    ! shares a folder with the old one. A kept first attempt stays where it is.
    subroutine renew_unfinished_chunk( chunk, label )
        type(chunk2D_state), intent(inout) :: chunk
        character(len=*),    intent(in)    :: label
        type(string) :: exit_code, aside, input
        exit_code = chunk%folder//'/'//CHUNK_EXIT_CODE
        if( .not. job_left_unfinished(exit_code) ) return
        if( .not. file_exists(chunk%folder//'/'//CHUNK_INPUT_PROJFILE) ) return
        if( cancel_queued_job(exit_code) ) write(logfhandle,'(A,A,A,I6)') '>>> CANCELLED THE 2D JOB LEFT RUNNING BY ', label, ' # ', chunk%id
        call set_aside_dir(chunk%folder, aside)
        call simple_mkdir(chunk%folder)
        call carry_chunk_lists(aside, chunk%folder)
        input = aside//'/'//CHUNK_INPUT_PROJFILE
        call simple_copy_file(input, chunk%projfile)
        call simple_copy_file(input, chunk%folder//'/'//CHUNK_INPUT_PROJFILE)
    end subroutine renew_unfinished_chunk

    ! What a chunk took (CHUNK_MICS, CONSUMED_COARSE), from the folder @p from it was made in to the
    ! folder @p to it is made again in.
    subroutine carry_chunk_lists( from, to )
        class(string), intent(in) :: from, to
        if( file_exists(from//'/'//CHUNK_MICS)      ) call simple_copy_file(from//'/'//CHUNK_MICS,      to//'/'//CHUNK_MICS)
        if( file_exists(from//'/'//CONSUMED_COARSE) ) call simple_copy_file(from//'/'//CONSUMED_COARSE, to//'/'//CONSUMED_COARSE)
    end subroutine carry_chunk_lists

    ! The micrographs of @p chunk_list (a chunk's records), in CHUNKED_MICS' format, to @p fname.
    subroutine write_chunk_mics( fname, chunk_list )
        class(string),  intent(in)    :: fname
        type(rec_list), intent(inout) :: chunk_list
        type(rec_iterator) :: it
        type(project_rec)  :: prec
        integer            :: funit, ios
        open(newunit=funit, file=fname%to_char(), status='replace', action='write', iostat=ios)
        if( ios /= 0 )then
            THROW_WARN('cannot write '//fname%to_char())
            return
        endif
        it = chunk_list%begin()
        do while( it%valid() )
            call it%get(prec)
            write(funit,'(A,1X,I0)') prec%projname%to_char(), prec%micind
            call it%next()
        end do
        close(funit)
    end subroutine write_chunk_mics

    ! On restart, before CHUNKED_MICS is read (the particle-sieving stage): rebuilt in the working
    ! directory from the lists of the coarse chunks that exist (their project written), in id order,
    ! so a crash between a chunk's project and CHUNKED_MICS neither imports its micrographs again nor
    ! loses them. Left as it is when a chunk that exists has no list.
    subroutine rebuild_chunked_mics()
        integer, allocatable :: ids(:)
        character(len=4096) :: line
        type(string)        :: dir, folder, projfile
        integer             :: i, funit_out, funit_in, ios
        logical             :: l_chunk
        dir = string('chunks_coarse')
        if( .not. dir_exists(dir) ) return
        ids = chunk_folder_ids(dir, COARSE_PREFIX)
        do i = 1, size(ids)
            call chunk_paths(ids(i), folder, projfile, l_chunk)
            if( .not. l_chunk ) cycle
            if( .not. file_exists(folder//'/'//CHUNK_MICS) )then
                THROW_WARN('a coarse chunk without its micrograph list: '//CHUNKED_MICS//' is kept as it is')
                return
            endif
        end do
        open(newunit=funit_out, file=CHUNKED_MICS//'.tmp', status='replace', action='write', iostat=ios)
        if( ios /= 0 )then
            THROW_WARN('cannot write '//CHUNKED_MICS//'.tmp')
            return
        endif
        do i = 1, size(ids)
            call chunk_paths(ids(i), folder, projfile, l_chunk)
            if( .not. l_chunk ) cycle
            open(newunit=funit_in, file=folder%to_char()//'/'//CHUNK_MICS, status='old', action='read', iostat=ios)
            if( ios /= 0 ) cycle
            do
                read(funit_in,'(A)',iostat=ios) line
                if( ios /= 0 ) exit
                if( len_trim(line) > 0 ) write(funit_out,'(A)') trim(line)
            end do
            close(funit_in)
        end do
        close(funit_out)
        call simple_rename(CHUNKED_MICS//'.tmp', CHUNKED_MICS)

    contains

        subroutine chunk_paths( id, folder, projfile, l_chunk )
            integer,      intent(in)  :: id
            type(string), intent(out) :: folder, projfile
            logical,      intent(out) :: l_chunk
            folder   = dir//'/'//COARSE_PREFIX//int2str(id)
            projfile = folder//'/'//COARSE_PREFIX//int2str(id)//METADATA_EXT
            l_chunk  = file_exists(projfile)
        end subroutine chunk_paths

    end subroutine rebuild_chunked_mics

    ! The coarse chunk ids @p ids, one per line, to @p fname.
    subroutine write_consumed_coarse( fname, ids )
        class(string), intent(in) :: fname
        integer,       intent(in) :: ids(:)
        integer :: funit, ios, i
        open(newunit=funit, file=fname%to_char(), status='replace', action='write', iostat=ios)
        if( ios /= 0 )then
            THROW_WARN('cannot write '//fname%to_char())
            return
        endif
        do i = 1, size(ids)
            write(funit,'(I0)') ids(i)
        end do
        close(funit)
    end subroutine write_consumed_coarse

    ! The coarse chunk ids in @p fname (a CONSUMED_COARSE); none when it is missing.
    subroutine read_consumed_coarse( fname, ids )
        class(string),        intent(in)  :: fname
        integer, allocatable, intent(out) :: ids(:)
        integer :: funit, ios, id, n
        allocate(ids(0))
        if( .not. file_exists(fname) ) return
        open(newunit=funit, file=fname%to_char(), status='old', action='read', iostat=ios)
        if( ios /= 0 ) return
        n = 0
        do
            read(funit,*,iostat=ios) id
            if( ios /= 0 ) exit
            n = n + 1
        end do
        deallocate(ids)
        allocate(ids(n))
        rewind(funit)
        do n = 1, size(ids)
            read(funit,*,iostat=ios) ids(n)
            if( ios /= 0 ) ids(n) = 0
        end do
        close(funit)
    end subroutine read_consumed_coarse

    ! The ids of the chunk folders <dir>/<prefix><id> on disk, ascending; a folder set aside
    ! (<prefix><id>_unfinished<k>, <prefix><id>_attempt1) is not a chunk's.
    function chunk_folder_ids( dir, prefix ) result( ids )
        class(string),    intent(in) :: dir
        character(len=*), intent(in) :: prefix
        integer,          allocatable :: ids(:)
        type(string),     allocatable :: dirs(:)
        character(len=:), allocatable :: name
        type(string) :: bname
        integer      :: i, j, id, ios, n
        allocate(ids(0))
        if( .not. dir_exists(dir) ) return
        dirs = simple_list_dirs(dir)
        if( .not. allocated(dirs) ) return
        deallocate(ids)
        allocate(ids(size(dirs)))
        n = 0
        do i = 1, size(dirs)
            bname = basename(dirs(i))
            name  = trim(bname%to_char())
            if( len(name) <= len(prefix) ) cycle
            if( name(1:len(prefix)) /= prefix ) cycle
            if( verify(name(len(prefix)+1:), '0123456789') /= 0 ) cycle
            read(name(len(prefix)+1:),*,iostat=ios) id
            if( ios /= 0 ) cycle
            ! insertion in ascending order
            j = n
            do while( j > 0 )
                if( ids(j) <= id ) exit
                ids(j+1) = ids(j)
                j = j - 1
            end do
            ids(j+1) = id
            n = n + 1
        end do
        ids = ids(:n)
    end function chunk_folder_ids

    ! The reason a class was rejected, @p tier then the reason's text, with no blank: the orientation
    ! reader splits values at blanks.
    function reason_token( tier, reason_code ) result( token )
        character(len=*), intent(in) :: tier
        integer,          intent(in) :: reason_code
        type(string) :: token, reason
        reason = cavg_rejection_reason_string(reason_code)
        token  = underscores_for_blanks(tier//':'//reason%to_char())
    end function reason_token

    function underscores_for_blanks( txt ) result( token )
        character(len=*), intent(in) :: txt
        type(string)                 :: token
        character(len=len_trim(txt)) :: buf
        integer                      :: i
        buf = trim(txt)
        do i = 1, len(buf)
            if( buf(i:i) == ' ' ) buf(i:i) = '_'
        end do
        token = buf
    end function underscores_for_blanks

    function blanks_for_underscores( txt ) result( token )
        character(len=*), intent(in) :: txt
        type(string)                 :: token
        character(len=len_trim(txt)) :: buf
        integer                      :: i
        buf = trim(txt)
        do i = 1, len(buf)
            if( buf(i:i) == '_' ) buf(i:i) = ' '
        end do
        token = buf
    end function blanks_for_underscores

    ! Rewrites CHUNKED_MICS from the records of @p project_list put in a chunk, by temporary and
    ! rename, so a restart never reads a half-written list.
    subroutine write_chunked_mics( project_list )
        type(rec_list), intent(in) :: project_list
        type(rec_iterator) :: it
        type(project_rec)  :: prec
        integer            :: funit, ios
        call check_included_prefix(project_list)
        open(newunit=funit, file=CHUNKED_MICS//'.tmp', status='replace', action='write', iostat=ios)
        if( ios /= 0 )then
            THROW_WARN('cannot write '//CHUNKED_MICS//'.tmp')
            return
        endif
        it = project_list%begin()
        do while( it%valid() )
            call it%get(prec)
            if( prec%included ) write(funit,'(A,1X,I0)') prec%projname%to_char(), prec%micind
            call it%next()
        end do
        close(funit)
        call simple_rename(CHUNKED_MICS//'.tmp', CHUNKED_MICS)
    end subroutine write_chunked_mics

    !> stops unless the records marked included are a prefix of @p project_list (the rule of policy section 6.1)
    subroutine check_included_prefix( project_list )
        type(rec_list), intent(in) :: project_list
        logical, allocatable :: included(:)
        type(string) :: msg
        integer      :: n_inc
        included = project_list%get_included_flags()
        n_inc    = count(included)
        if( all(included(:n_inc)) ) return
        msg = 'the records put in a chunk are not a prefix of the record list (record '//&
            &int2str(findloc(included, .false., dim=1))//' is not, '//int2str(n_inc)//' are); check '//CHUNKED_MICS
        THROW_HARD(msg%to_char())
    end subroutine check_included_prefix

    ! The micrographs a previous run put in a chunk, from @p fname (a CHUNKED_MICS): their project
    ! files and micrograph indices, in the order they were chunked. Unallocated when the file is
    ! missing.
    subroutine read_chunked_mics( fname, projnames, micinds )
        class(string),             intent(in)    :: fname
        type(string), allocatable, intent(inout) :: projnames(:)
        integer, allocatable,      intent(inout) :: micinds(:)
        character(len=4096) :: line
        integer             :: funit, ios, n, i, isep
        if( allocated(projnames) ) deallocate(projnames)
        if( allocated(micinds)   ) deallocate(micinds)
        if( .not. file_exists(fname) ) return
        open(newunit=funit, file=fname%to_char(), status='old', action='read', iostat=ios)
        if( ios /= 0 ) return
        n = 0
        do
            read(funit,'(A)',iostat=ios) line
            if( ios /= 0 ) exit
            if( len_trim(line) > 0 ) n = n + 1
        end do
        allocate(projnames(n), micinds(n))
        rewind(funit)
        i = 0
        do while( i < n )
            read(funit,'(A)',iostat=ios) line
            if( ios /= 0 ) exit
            if( len_trim(line) == 0 ) cycle
            i    = i + 1
            ! the index follows the last blank, so a path may hold blanks
            isep = index(trim(line), ' ', back=.true.)
            projnames(i) = line(:isep-1)
            read(line(isep+1:),*,iostat=ios) micinds(i)
            if( ios /= 0 ) micinds(i) = 0
        end do
        close(funit)
        if( i < n )then
            projnames = projnames(:i)
            micinds   = micinds(:i)
        endif
    end subroutine read_chunked_mics

    ! .true. when the chunk's 2D job has ended without the program finishing (no SOLVE2D_FINISHED):
    ! it exited, whatever its status, or vanished without one, which the job's liveness check finds
    ! (qsys_async_job, simple_qsys_job_record: a walltime kill, a lost node).
    logical function chunk_job_failed( chunk )
        type(chunk2D_state), intent(inout) :: chunk
        integer :: job_status
        chunk_job_failed = .false.
        job_status = chunk%job%status()
        if( job_status /= ASYNC_JOB_DONE .and. job_status /= ASYNC_JOB_FAILED ) return
        ! the program writes its marker before it exits and the script the status after: look again
        if( file_exists(chunk%folder%to_char() // '/' // SOLVE2D_FINISHED) ) return
        chunk_job_failed = .true.
    end function chunk_job_failed

    ! .true. when @p spproj holds class averages scoring can read: an output stack on disk with at
    ! least as many images as classes, and a class row per class average.
    logical function chunk_has_cavgs( spproj )
        use simple_imghead, only: find_ldim_nptcls
        type(sp_project), intent(inout) :: spproj
        type(string) :: stk
        integer      :: ncls, ldim(3), nimgs
        real         :: smpd
        chunk_has_cavgs = .false.
        if( spproj%os_out%get_noris() == 0 ) return
        call spproj%get_cavgs_stk(stk, ncls, smpd, fail=.false.)
        if( ncls <= 0 ) return
        if( .not. file_exists(stk) ) return
        call find_ldim_nptcls(stk, ldim, nimgs)
        if( nimgs < ncls ) return
        chunk_has_cavgs = spproj%os_cls2D%get_noris() == ncls
    end function chunk_has_cavgs

end module simple_ptcl_sieve
