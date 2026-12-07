!@descr: unit test routines for the project container as a whole (sp_project)
! The phase-shift policy across the record front doors (add_single_movie/add_stk/add_stktab,
! get_micparams/get_ctfparams, text and binary serialisation), the write/read round trip of the mic and
! particle segments, what the project file must not persist, partial alignment documents merged back
! (merge_algndocs), the GUI's JSON view of a segment (print_segment_json: windows, sorting, histogram and
! plot blocks, absent optionals), the hand-back of class states to particles (map_cls3D_states2ptcls), the
! metadata-only prune of deselected stacks and particles (prune_particles), its row map (ptcl_rows_match) and
! the fold of a state's work project back into its parent (merge_state_rows).
module simple_sp_project_tester
use simple_core_module_api   ! string, oris, ctfparams, del_file, filepath, syslib, PI, ran3, logfhandle
use simple_test_utils        ! assertions etc.
use simple_sp_project,       only: sp_project
use simple_binoris_io,       only: binwrite_oritab
use simple_image,            only: image
use json_kinds,              only: RK, IK
use json_module,             only: json_core, json_value
use simple_forked_process,   only: forked_process, FORK_STATUS_FAILED, FORK_STATUS_STOPPED
use simple_cmdline,          only: cmdline
!$ use omp_lib,              only: omp_set_num_threads
implicit none
private
public :: run_all_sp_project_tests

!> a partition worker of the project in projfile writing what = 1 the project, 2 a part file, 3 a segment
type, extends(forked_process) :: worker_writer
    integer      :: what = 1
    type(string) :: projfile
contains
    procedure :: execute => worker_writes
end type worker_writer

!> adds a stack of box-pixel images through add_stk, which must stop on an odd box (working grids are even)
type, extends(forked_process) :: stack_adder
    integer :: box = 8
contains
    procedure :: execute => add_stack
end type stack_adder

!> reads the mic segment of projfile with a row range, which must stop (ranges are for ptcl2D, ptcl3D, cls3D)
type, extends(forked_process) :: range_reader
    type(string) :: projfile
contains
    procedure :: execute => read_mic_range
end type range_reader

type, extends(forked_process) :: mic_mapping_validator
    class(sp_project), allocatable :: project
    logical                        :: remove_unmapped
contains
    procedure :: execute => validate_mic_mapping
end type mic_mapping_validator

integer,          parameter :: NMICS      = 7
integer,          parameter :: NPTCLS     = 300
real,             parameter :: TOL        = 1.0e-6
character(len=*), parameter :: PROJ_FILE  = 'sp_project_tester.simple'
character(len=*), parameter :: JSON_FILE  = 'sp_project_tester.json'
character(len=*), parameter :: IMG_FILE   = 'sp_project_tester_record.mrc'
character(len=*), parameter :: STK_FILE   = 'sp_project_tester_stack.mrc'
character(len=*), parameter :: MIC_TXT    = 'sp_project_tester_mic.txt'
character(len=*), parameter :: PHASE_PROJ = 'sp_project_tester_phase.simple'
character(len=*), parameter :: MERGE_PROJ = 'sp_project_tester_merge.simple'

contains

    subroutine run_all_sp_project_tests()
        write(*,'(A)') '**** running all project record tests ****'
        call set_fixed_seed(20260924)   ! the round-trip records are random draws; seed_rnd read /dev/urandom
        call test_phase_records()
        call test_phase_serialisation()
        call test_write_read_roundtrip()
        call test_read_segment_range()
        call test_rnd_seed_roundtrip()
        call test_read_does_not_mutate_projinfo()
        call test_map_cls3D_states2ptcls()
        call test_remove_duplicate_particles()
        call test_validate_mic2stk()
        call test_prune_particles()
        call test_ptcl_rows_match()
        call test_merge_state_rows()
        call test_partial_docs_merge()
        call test_partial_docs_merge_uneven()
        call test_print_segment_json()
        call test_worker_writes_no_project()
        call test_odd_box_refused()
        call cleanup()
    end subroutine run_all_sp_project_tests

    subroutine test_remove_duplicate_particles()
        class(sp_project), allocatable :: proj
        integer                        :: i, istk, nrejected
        integer, parameter             :: X(13) = [10,13,20,22,23,10,40,43,62,61,60,62,62]
        integer, parameter             :: Y(13) = [10,10,20,21,21,10,40,40,60,60,60,60,60]
        write(*,'(A)') 'test_remove_duplicate_particles'
        allocate(proj)
        call proj%os_mic%new(3, is_ptcl=.false.)
        call proj%os_stk%new(2, is_ptcl=.false.)
        call proj%os_ptcl2D%new(13, is_ptcl=.true.)
        call proj%os_ptcl3D%new(13, is_ptcl=.true.)
        do i = 1, 3
            call proj%os_mic%set_state(i, 1)
        enddo
        call proj%os_mic%set(1, 'nptcls', 5)
        call proj%os_mic%set(2, 'nptcls', 0)
        call proj%os_mic%set(3, 'nptcls', 8)
        do i = 1, 2
            call proj%os_stk%set_state(i, 1)
        enddo
        call proj%os_stk%set(1, 'nptcls', 5)
        call proj%os_stk%set(2, 'nptcls', 8)
        do i = 1, 13
            istk = 1
            if( i > 5 ) istk = 2
            call proj%os_ptcl2D%set(i, 'stkind', istk)
            call proj%set_boxcoords(i, [X(i), Y(i)])
            call proj%os_ptcl2D%set_state(i, 1)
            call proj%os_ptcl3D%set_state(i, 1)
        enddo
        call proj%os_ptcl2D%set_state(12, 0)
        call proj%os_ptcl3D%set_state(12, 0)
        call proj%os_ptcl3D%set_shift(2, [2., 0.])
        call proj%os_ptcl3D%set_shift(5, [-3., 0.])
        call proj%os_ptcl3D%set_shift(8, [1.9, 0.])
        call proj%remove_duplicate_particles('ptcl3D', nrejected)
        call assert_int(4, nrejected, '3D shifts reject later rows at the 1.1-pixel cutoff and exact ties')
        do i = 1, 13
            if( i == 2 .or. i == 8 .or. i == 10 .or. i == 12 .or. i == 13 )then
                call assert_int(0, proj%os_ptcl2D%get_state(i), 'rejected particle has 2D state zero')
                call assert_int(0, proj%os_ptcl3D%get_state(i), 'rejected particle has 3D state zero')
            else
                call assert_int(1, proj%os_ptcl2D%get_state(i), 'surviving particle keeps 2D state')
                call assert_int(1, proj%os_ptcl3D%get_state(i), 'surviving particle keeps 3D state')
            endif
        enddo
        call proj%remove_duplicate_particles('ptcl3D', nrejected)
        call assert_int(0, nrejected, 'repeating rejection finds no new pairs')
        call proj%remove_duplicate_particles('ptcl2D', nrejected)
        call assert_int(1, nrejected, '2D shifts reject their distinct close pair')
        call assert_int(0, proj%os_ptcl2D%get_state(5), '2D duplicate has 2D state zero')
        call assert_int(0, proj%os_ptcl3D%get_state(5), '2D duplicate has 3D state zero')
        call proj%kill
        deallocate(proj)
    end subroutine test_remove_duplicate_particles

    !> one owner per project: a partition worker writes its part files, never its master's project
    subroutine test_worker_writes_no_project()
        type(sp_project)            :: proj
        type(worker_writer)         :: child
        character(len=*), parameter :: WPROJ = 'worker_owner.simple', WPART = 'worker_algndoc_1.simple'
        write(*,'(A)') 'test_worker_writes_no_project'
        call proj%os_ptcl2D%new(4, is_ptcl=.true.)
        call proj%os_ptcl2D%set_all2single('state', 1.)
        call proj%projinfo%new(1, is_ptcl=.false.)
        call proj%projinfo%set(1, 'projfile', WPROJ)
        call proj%write(string(WPROJ))
        child%projfile = simple_abspath(string(WPROJ))
        child%what = 1
        call child%start(name=string('WORKER_WRITES_PROJECT'))
        call child%await_final_status()
        call assert_int(FORK_STATUS_FAILED, child%status(), 'a worker writing its master''s project stops')
        call child%destroy
        child%what = 2
        call child%start(name=string('WORKER_WRITES_PART'))
        call child%await_final_status()
        call assert_int(FORK_STATUS_STOPPED, child%status(), 'a worker writes its part file')
        call child%destroy
        child%what = 3
        call child%start(name=string('WORKER_WRITES_SEGMENT'))
        call child%await_final_status()
        call assert_int(FORK_STATUS_FAILED, child%status(), 'a worker writing a segment of its master''s project stops')
        call child%destroy
        call proj%kill
        call del_file(string(WPROJ))
        call del_file(string(WPART))
    end subroutine test_worker_writes_no_project

    subroutine test_odd_box_refused()
        type(stack_adder) :: child
        write(*,'(A)') 'test_odd_box_refused'
        child%box = 9
        call child%start(name=string('ADD_STK_ODD_BOX'))
        call child%await_final_status()
        call assert_int(FORK_STATUS_FAILED, child%status(), 'add_stk refuses an odd box')
        call child%destroy
        child%box = 8
        call child%start(name=string('ADD_STK_EVEN_BOX'))
        call child%await_final_status()
        call assert_int(FORK_STATUS_STOPPED, child%status(), 'add_stk takes an even box')
        call child%destroy
        call del_file(string(STK_FILE))
    end subroutine test_odd_box_refused

    subroutine add_stack( self, cline )
        class(stack_adder), intent(inout) :: self
        class(cmdline),     intent(inout) :: cline
        type(sp_project) :: proj
        type(ctfparams)  :: ctfvars
        !$ call omp_set_num_threads(1)
        call write_dummy_stack(STK_FILE, 1, box=self%box)
        ctfvars = zero_phase_ctf()
        call proj%add_stk(string(STK_FILE), ctfvars)
        call proj%kill
    end subroutine add_stack

    subroutine worker_writes( self, cline )
        class(worker_writer), intent(inout) :: self
        class(cmdline),       intent(inout) :: cline
        type(sp_project) :: proj
        ! one thread: the writers open OpenMP regions, and the parent's thread pool is not in the child
        !$ call omp_set_num_threads(1)
        call proj%read(self%projfile)
        l_distr_worker_glob  = .true.
        worker_projfile_glob = self%projfile%to_char()
        select case(self%what)
            case(1)
                call proj%write
            case(2)
                call proj%write(string('worker_algndoc_1.simple'))
            case(3)
                call proj%write_segment_inside('ptcl2D')
        end select
        call proj%kill
    end subroutine worker_writes

    subroutine cleanup()
        call del_file(string(PROJ_FILE))
        call del_file(string(JSON_FILE))
        call del_file(string(IMG_FILE))
        call del_file(string(STK_FILE))
        call del_file(string(MIC_TXT))
        call del_file(string(PHASE_PROJ))
        call del_file(string(MERGE_PROJ))
    end subroutine cleanup

    !---------------- fixtures ----------------

    function zero_phase_ctf() result( ctfvars )
        type(ctfparams) :: ctfvars
        ctfvars%smpd     = 1.
        ctfvars%kv       = 300.
        ctfvars%cs       = 2.7
        ctfvars%fraca    = 0.1
        ctfvars%dfx      = 1.5
        ctfvars%dfy      = 1.6
        ctfvars%angast   = 5.
        ctfvars%ctfflag  = CTFFLAG_YES
        ctfvars%phshift  = 0.
    end function zero_phase_ctf

    ! writes an 8x8 image (or box x box) to fname (nimgs times) so the add_* front doors find a stack on disk
    subroutine write_dummy_stack( fname, nimgs, box )
        character(len=*),  intent(in)           :: fname
        integer,           intent(in)           :: nimgs
        integer,           optional, intent(in) :: box
        type(image) :: img
        integer     :: i, bbox
        bbox = 8
        if( present(box) ) bbox = box
        call img%new([bbox,bbox,1], 1.)
        do i = 1,nimgs
            call img%write(string(fname), i)
        end do
        call img%kill
    end subroutine write_dummy_stack

    ! a project with NMICS micrographs (CTF + file names) and NPTCLS particles in ptcl2D and ptcl3D
    subroutine make_project( proj )
        type(sp_project), intent(inout) :: proj
        type(string) :: template
        real         :: eullims(3,2)
        integer      :: i
        eullims(1,:) = [0.,360.]
        eullims(2,:) = [0.,180.]
        eullims(3,:) = [0.,360.]
        call proj%os_mic%new(NMICS, is_ptcl=.false.)
        do i = 1,NMICS
            template = 'FoilHole_'//int2str_pad(i,16)
            call proj%os_mic%set(i, 'movie',    template%to_char()//'_fractions.tiff')
            call proj%os_mic%set(i, 'intg',     template%to_char()//'_intg.mrc')
            call proj%os_mic%set(i, 'forctf',   template%to_char()//'_forctf.mrc')
            call proj%os_mic%set(i, 'thumb',    template%to_char()//'_thumb.jpg')
            call proj%os_mic%set(i, 'smpd',     1.34)
            call proj%os_mic%set(i, 'kv',       300.)
            call proj%os_mic%set(i, 'cs',       2.7 )
            call proj%os_mic%set(i, 'fraca',    0.1 )
            call proj%os_mic%set(i, 'dfx',      1.+ran3())
            call proj%os_mic%set(i, 'dfy',      1.+ran3())
            call proj%os_mic%set(i, 'angast',   360.*ran3())
            call proj%os_mic%set(i, 'phshift',  0.)
        enddo
        call proj%os_ptcl2D%new(NPTCLS, .true.)
        do i = 1,NPTCLS
            call proj%os_ptcl2D%set_dfx(i, 1.+ran3())
            call proj%os_ptcl2D%set_dfy(i, 1.+ran3())
            call proj%os_ptcl2D%set(i, 'corr',    ran3())
            call proj%os_ptcl2D%set_class(i, nint(ran3()*100.))
            call proj%os_ptcl2D%set_state(i, nint(ran3()))
        enddo
        proj%os_ptcl3D = proj%os_ptcl2D
        call proj%os_ptcl2D%rnd_oris( trs=5.0, eullims=eullims)
        call proj%os_ptcl2D%delete_entry('z')
        call proj%os_ptcl3D%rnd_oris( trs=5.0, eullims=eullims)
        call proj%os_ptcl3D%delete_entry('class')
        call proj%os_ptcl3D%delete_entry('z')
        do i = 1,NPTCLS
            call proj%os_ptcl3D%set(i, 'proj', nint(1000.*ran3()))
        enddo
        call proj%update_projinfo(string(PROJ_FILE))
    end subroutine make_project

    subroutine assert_segments_equal( os1, os2, n, label )
        class(oris),      intent(inout) :: os1, os2
        integer,          intent(in)    :: n
        character(len=*), intent(in)    :: label
        type(string) :: str1, str2
        integer      :: i, nbad
        call assert_int(n, os2%get_noris(), label//': record count')
        if( os2%get_noris() /= n ) return
        nbad = 0
        do i = 1,n
            str1 = os1%ori2str(i)
            str2 = os2%ori2str(i)
            if( str1 /= str2 ) nbad = nbad + 1
            call str1%kill
            call str2%kill
        enddo
        call assert_int(0, nbad, label//': every record is identical (ori2str)')
    end subroutine assert_segments_equal

    subroutine assert_phase_at( os, i, label, expected )
        class(oris),      intent(in) :: os
        integer,          intent(in) :: i
        character(len=*), intent(in) :: label
        real,             intent(in) :: expected
        call assert_true(os%isthere(i, 'phshift'), label//': phshift present')
        if( os%isthere(i, 'phshift') ) call assert_real(expected, os%get(i, 'phshift'), TOL, label//': phshift value')
    end subroutine assert_phase_at

    !---------------- phase shift policy ----------------

    ! New CTF-bearing records always carry an explicit numerical phase. Zero is the conventional CTF
    ! value, not an absent or provenance-dependent value. A phase beyond pi must survive every mapping
    ! boundary unchanged: folding it into [0,pi) would negate the transfer function, which is what makes
    ! particles fitted either side of the pi wrap cancel each other in 2D class averages. Only a full turn
    ! is the identity, and it must reduce rather than accumulate.
    subroutine test_phase_records()
        type(sp_project) :: proj
        type(ctfparams)  :: ctfvars, mapped
        type(oris)       :: ptcl_oris
        type(string)     :: stknames(1)
        write(*,'(A)') 'test_phase_records'
        call write_dummy_stack(IMG_FILE, 1)
        ! zero phase through the movie and stack front doors
        ctfvars = zero_phase_ctf()
        call proj%add_single_movie(string(IMG_FILE), ctfvars)
        call proj%add_stk(string(IMG_FILE), ctfvars)
        call assert_phase_at(proj%os_mic,    1, 'zero phase os_mic',    0.)
        call assert_phase_at(proj%os_stk,    1, 'zero phase os_stk',    0.)
        call assert_phase_at(proj%os_ptcl2D, 1, 'zero phase os_ptcl2D', 0.)
        call assert_phase_at(proj%os_ptcl3D, 1, 'zero phase os_ptcl3D', 0.)
        call assert_int(1, proj%os_mic%get_noris(),    'add_single_movie adds one micrograph')
        call assert_int(1, proj%os_stk%get_noris(),    'add_stk adds one stack')
        call assert_int(1, proj%os_ptcl2D%get_noris(), 'add_stk adds the stack particles to ptcl2D')
        call assert_int(1, proj%os_ptcl3D%get_noris(), 'add_stk adds the stack particles to ptcl3D')
        call proj%kill
        ! per-particle phases remain authoritative when a stack contains mixed phases; prepending an
        ! existing stack also exercises local input versus global project particle indexing in add_stktab
        call write_dummy_stack(STK_FILE, 2)
        call ptcl_oris%new(2, is_ptcl=.true.)
        call ptcl_oris%set_dfx(1, ctfvars%dfx)
        call ptcl_oris%set_dfy(1, ctfvars%dfy)
        call ptcl_oris%set(1, 'phshift', PI/4.)
        call ptcl_oris%set_dfx(2, ctfvars%dfx)
        call ptcl_oris%set_dfy(2, ctfvars%dfy)
        call ptcl_oris%set(2, 'phshift', PIO2)
        stknames(1) = STK_FILE
        call proj%add_stk(string(IMG_FILE), ctfvars)
        call proj%add_stktab(stknames, ctfvars, ptcl_oris)
        call assert_int(2, proj%os_stk%get_noris(),    'add_stktab appends a second stack')
        call assert_int(3, proj%os_ptcl2D%get_noris(), 'add_stktab appends its two particles after the first stack')
        call assert_phase_at(proj%os_stk,    2, 'heterogeneous os_stk',           0.)
        call assert_phase_at(proj%os_ptcl2D, 2, 'heterogeneous os_ptcl2D first',  PI/4.)
        call assert_phase_at(proj%os_ptcl2D, 3, 'heterogeneous os_ptcl2D second', PIO2)
        call ptcl_oris%kill
        call proj%kill
        ! a phase beyond pi survives every mapping boundary
        mapped = ctfvars
        mapped%phshift = PI + PI/4.
        call proj%add_single_movie(string(IMG_FILE), mapped)
        call proj%add_stk(string(IMG_FILE), mapped)
        call assert_phase_at(proj%os_mic,    1, 'mapped os_mic',    PI + PI/4.)
        call assert_phase_at(proj%os_stk,    1, 'mapped os_stk',    PI + PI/4.)
        call assert_phase_at(proj%os_ptcl2D, 1, 'mapped os_ptcl2D', PI + PI/4.)
        call assert_phase_at(proj%os_ptcl3D, 1, 'mapped os_ptcl3D', PI + PI/4.)
        mapped = proj%get_micparams(1)
        call assert_real(PI + PI/4., mapped%phshift, TOL, 'os_mic -> ctfparams keeps the phase beyond pi')
        call assert_real(300., mapped%kv,    TOL, 'os_mic -> ctfparams carries the voltage')
        call assert_real(2.7,  mapped%cs,    TOL, 'os_mic -> ctfparams carries Cs')
        call assert_real(0.1,  mapped%fraca, TOL, 'os_mic -> ctfparams carries the amplitude contrast')
        call assert_real(0.,   mapped%dfx,   TOL, 'a movie record has no defocus yet (add_single_movie stores optics only)')
        call assert_real(0.,   mapped%angast, TOL, 'a movie record has no astigmatism angle yet')
        mapped = proj%get_ctfparams('stk', 1)
        call assert_real(PI + PI/4., mapped%phshift, TOL, 'os_stk -> ctfparams keeps the phase beyond pi')
        mapped = proj%get_ctfparams('ptcl2D', 1)
        call assert_real(PI + PI/4., mapped%phshift, TOL, 'os_ptcl2D -> ctfparams keeps the phase beyond pi')
        call assert_real(1.6, mapped%dfy, TOL, 'os_ptcl2D -> ctfparams carries dfy')
        mapped = proj%get_ctfparams('ptcl3D', 1)
        call assert_real(PI + PI/4., mapped%phshift, TOL, 'os_ptcl3D -> ctfparams keeps the phase beyond pi')
        call assert_true(mapped%ctfflag == CTFFLAG_YES, 'os_ptcl3D -> ctfparams carries the CTF flag')
        call proj%kill
        ! only a full turn is the identity, and it reduces rather than accumulates
        mapped%phshift = TWOPI + PI + PI/4.
        mapped%dfx     = ctfvars%dfx
        mapped%dfy     = ctfvars%dfy
        call proj%add_single_movie(string(IMG_FILE), mapped)
        call proj%add_stk(string(IMG_FILE), mapped)
        call assert_phase_at(proj%os_ptcl2D, 1, 'wrapped os_ptcl2D', PI + PI/4.)
        call assert_phase_at(proj%os_mic,    1, 'wrapped os_mic',    PI + PI/4.)
        call proj%kill
    end subroutine test_phase_records

    ! serialisation is the final schema boundary: even partially assembled project records materialise
    ! the identity phase rather than persisting an absent field, on the text and the binary route
    subroutine test_phase_serialisation()
        type(sp_project) :: proj, proj_read
        write(*,'(A)') 'test_phase_serialisation'
        call proj%os_mic%new(1, is_ptcl=.false.)
        call proj%os_stk%new(1, is_ptcl=.false.)
        call proj%os_ptcl2D%new(1, is_ptcl=.true.)
        call proj%os_ptcl3D%new(1, is_ptcl=.true.)
        call proj%os_mic%set(1, 'smpd', 1.)
        call proj%os_mic%write(string(MIC_TXT))
        call proj_read%os_mic%new(1, is_ptcl=.false.)
        call proj_read%read_segment('mic', string(MIC_TXT))
        call assert_phase_at(proj_read%os_mic, 1, 'text read os_mic', 0.)
        call proj_read%kill
        call proj%update_projinfo(string(PHASE_PROJ))
        call proj%write(string(PHASE_PROJ))
        call proj_read%read(string(PHASE_PROJ))
        call assert_phase_at(proj_read%os_mic,    1, 'serialised os_mic',    0.)
        call assert_phase_at(proj_read%os_stk,    1, 'serialised os_stk',    0.)
        call assert_phase_at(proj_read%os_ptcl2D, 1, 'serialised os_ptcl2D', 0.)
        call assert_phase_at(proj_read%os_ptcl3D, 1, 'serialised os_ptcl3D', 0.)
        call proj%kill
        call proj_read%kill
    end subroutine test_phase_serialisation

    !---------------- write / read ----------------

    subroutine test_write_read_roundtrip()
        type(sp_project) :: proj, proj_read
        write(*,'(A)') 'test_write_read_roundtrip'
        call make_project(proj)
        call del_file(string(PROJ_FILE))
        call proj%write(string(PROJ_FILE))
        call assert_true(file_exists(string(PROJ_FILE)), 'write creates the project file')
        call proj_read%read(string(PROJ_FILE))
        call assert_segments_equal(proj%os_mic,    proj_read%os_mic,    NMICS,  'os_mic')
        call assert_segments_equal(proj%os_ptcl2D, proj_read%os_ptcl2D, NPTCLS, 'os_ptcl2D')
        call assert_segments_equal(proj%os_ptcl3D, proj_read%os_ptcl3D, NPTCLS, 'os_ptcl3D')
        call assert_int(0, proj_read%os_stk%get_noris(), 'an empty segment stays empty')
        call assert_false(proj_read%compenv%isthere('simple_path'), 'the project does not persist compenv simple_path')
        call assert_true(proj_read%projinfo%isthere(1, 'projname'), 'projinfo carries the project name')
        call assert_string_eq('FoilHole_0000000000000003_intg.mrc', proj_read%os_mic%get_str(3, 'intg'), 'os_mic string values survive')
        call assert_real(proj%os_mic%get(5, 'dfx'), proj_read%os_mic%get(5, 'dfx'), TOL, 'os_mic real values survive')
        call proj%kill
        call proj_read%kill
    end subroutine test_write_read_roundtrip

    !> read_segment(..., fromto) of a .simple file fills only the range's rows, at their index in the segment, of a
    !! field sized to the segment: the particle (binary) records and the class (string) records alike
    subroutine test_read_segment_range()
        type(sp_project)   :: proj, proj_read
        type(range_reader) :: child
        type(string)       :: str1, str2
        integer            :: i, nbad
        write(*,'(A)') 'test_read_segment_range'
        call make_project(proj)
        call proj%os_cls3D%new(6, is_ptcl=.false.)
        do i = 1,6
            call proj%os_cls3D%set(i, 'res',   10. + real(i))
            call proj%os_cls3D%set(i, 'state', 1.)
        enddo
        call del_file(string(PROJ_FILE))
        call proj%write(string(PROJ_FILE))
        call proj_read%read_segment('ptcl3D', string(PROJ_FILE), fromto=[3,5])
        call assert_int(NPTCLS, proj_read%os_ptcl3D%get_noris(), 'a ranged read keeps the field at the segment''s size')
        nbad = 0
        do i = 3,5
            str1 = proj%os_ptcl3D%ori2str(i)
            str2 = proj_read%os_ptcl3D%ori2str(i)
            if( str1 /= str2 ) nbad = nbad + 1
        enddo
        call assert_int(0, nbad, 'the particle rows of the range are read')
        call assert_true(abs(proj%os_ptcl3D%get(2, 'e2')) > TOL, 'the fixture''s row 2 has a pose')
        call assert_real(0., proj_read%os_ptcl3D%get(2, 'e2'), TOL, 'a particle row before the range is not read')
        call assert_real(0., proj_read%os_ptcl3D%get(6, 'e2'), TOL, 'a particle row after the range is not read')
        call proj_read%read_segment('cls3D', string(PROJ_FILE), fromto=[2,3])
        call assert_int(6, proj_read%os_cls3D%get_noris(), 'a ranged class read keeps the field at the segment''s size')
        call assert_real(12., proj_read%os_cls3D%get(2, 'res'), TOL, 'class row 2 of the range is at index 2')
        call assert_real(13., proj_read%os_cls3D%get(3, 'res'), TOL, 'class row 3 of the range is at index 3')
        call assert_false(proj_read%os_cls3D%isthere(1, 'res'), 'a class row before the range is not read')
        call assert_false(proj_read%os_cls3D%isthere(4, 'res'), 'a class row after the range is not read')
        child%projfile = string(PROJ_FILE)
        call child%start(name=string('READ_MIC_RANGE'))
        call child%await_final_status()
        call assert_int(FORK_STATUS_FAILED, child%status(), 'a row range of the mic segment stops')
        call child%destroy
        call proj%kill
        call proj_read%kill
    end subroutine test_read_segment_range

    subroutine read_mic_range( self, cline )
        class(range_reader), intent(inout) :: self
        class(cmdline),      intent(inout) :: cline
        type(sp_project) :: proj
        !$ call omp_set_num_threads(1)
        call proj%read_segment('mic', self%projfile, fromto=[1,2])
        call proj%kill
    end subroutine read_mic_range

    !> the run seed and the generator version of the keyed draws survive the project file: a 63-bit seed with
    !! all four 16-bit words set and a negative seed (a user's SIMPLE_SEED may be negative) read back exactly, and a
    !! project without the restart fields reports none
    subroutine test_rnd_seed_roundtrip()
        use, intrinsic :: iso_fortran_env, only: int64
        type(sp_project) :: proj, proj_read
        integer(int64)   :: seeds(2), seed_read
        integer          :: version, icase
        logical          :: found
        write(*,'(A)') 'test_rnd_seed_roundtrip'
        call make_project(proj)
        call proj%get_rnd_seed(seed_read, version, found)
        call assert_false(found, 'a project without the restart fields records no seed')
        seeds(1) = huge(0_int64) - 12345_int64
        seeds(2) = -987654321987_int64
        do icase = 1, 2
            call proj%set_rnd_seed(seeds(icase), 6 + icase)
            call del_file(string(PROJ_FILE))
            call proj%write(string(PROJ_FILE))
            call proj_read%read_segment('projinfo', string(PROJ_FILE))
            call proj_read%get_rnd_seed(seed_read, version, found)
            call assert_true(found, 'the restart fields are read back')
            call assert_true(seed_read == seeds(icase), 'the 64-bit run seed survives the project file exactly')
            call assert_int(6 + icase, version, 'the generator version survives the project file')
            call proj_read%kill
        enddo
        call proj%kill
        call del_file(string(PROJ_FILE))
    end subroutine test_rnd_seed_roundtrip

    ! reading a project through an absolute path from another working directory must not rewrite
    ! the on-disk projinfo (cwd bookkeeping is the caller's business)
    subroutine test_read_does_not_mutate_projinfo()
        type(sp_project) :: proj, probe
        type(string)     :: cwd_orig, probe_dir, proj_abs, projinfo_before, projinfo_after
        integer          :: status
        write(*,'(A)') 'test_read_does_not_mutate_projinfo'
        call make_project(proj)
        call del_file(string(PROJ_FILE))
        call proj%write(string(PROJ_FILE))
        call probe%read_segment('projinfo', string(PROJ_FILE))
        projinfo_before = probe%projinfo%ori2str(1)
        call probe%kill
        call simple_getcwd(cwd_orig)
        proj_abs  = filepath(cwd_orig, string(PROJ_FILE))
        probe_dir = filepath(cwd_orig, string('sp_project_read_probe_'//int2str(get_process_id())))
        call simple_mkdir(probe_dir)
        call simple_chdir(probe_dir, status)
        call assert_int(0, status, 'chdir into the probe directory')
        if( status /= 0 ) return
        call probe%read(proj_abs)
        call assert_int(NMICS, probe%os_mic%get_noris(), 'the project reads through its absolute path')
        call probe%kill
        call simple_chdir(cwd_orig, status)
        call assert_int(0, status, 'chdir back out of the probe directory')
        if( status /= 0 ) return
        call simple_rmdir(probe_dir, status)
        call probe%read_segment('projinfo', string(PROJ_FILE))
        projinfo_after = probe%projinfo%ori2str(1)
        call assert_true(projinfo_before == projinfo_after, 'sp_project%read leaves the on-disk projinfo unchanged')
        call probe%kill
        call proj%kill
    end subroutine test_read_does_not_mutate_projinfo

    !---------------- class states handed to particles ----------------

    ! classes 1-3 at states 2, 0 and 1; particle 4 is inactive and particle 5 has no class, so both end at
    ! state 0; the poses and the ptcl2D states are not touched
    subroutine test_map_cls3D_states2ptcls()
        integer,           parameter   :: N           = 6
        integer,           parameter   :: CLASSES(N)  = [1, 2, 3, 3, 0, 1]
        integer,           parameter   :: EXPECTED(N) = [2, 0, 1, 0, 0, 2]
        class(sp_project), allocatable :: proj
        logical                        :: active(N)
        real                           :: e1_before(N)
        integer                        :: i
        write(*,'(A)') 'test_map_cls3D_states2ptcls'
        allocate(proj)
        call proj%os_ptcl2D%new(N, is_ptcl=.true.)
        call proj%os_ptcl3D%new(N, is_ptcl=.true.)
        call proj%os_cls3D%new(3, is_ptcl=.false.)
        call proj%os_cls3D%set_state(1, 2)
        call proj%os_cls3D%set_state(2, 0)
        call proj%os_cls3D%set_state(3, 1)
        do i = 1,N
            if( CLASSES(i) > 0 ) call proj%os_ptcl2D%set_class(i, CLASSES(i))
            call proj%os_ptcl2D%set_state(i, 1)
            call proj%os_ptcl3D%set_state(i, 1)
            call proj%os_ptcl3D%set_euler(i, [10.*real(i), 20., 30.])
            e1_before(i) = proj%os_ptcl3D%e1get(i)
        enddo
        active    = .true.
        active(4) = .false.
        call proj%map_cls3D_states2ptcls(active)
        do i = 1,N
            call assert_int(EXPECTED(i), proj%os_ptcl3D%get_state(i), 'particle state from its class')
            call assert_int(1, proj%os_ptcl2D%get_state(i), 'the ptcl2D selection is left alone')
            call assert_real(e1_before(i), proj%os_ptcl3D%e1get(i), TOL, 'the pose is left alone')
        enddo
        call proj%kill
        deallocate(proj)
    end subroutine test_map_cls3D_states2ptcls

    subroutine test_validate_mic2stk()
        class(mic_mapping_validator), allocatable, target :: child
        class(sp_project), pointer                        :: proj
        integer                                           :: i, nremoved
        integer, parameter                                :: MIC_COUNTS(4) = [0, 2, 0, 1]
        integer, parameter                                :: STK_COUNTS(2) = [2, 1]
        integer, parameter                                :: STKINDS(3)    = [1, 1, 2]
        write(*,'(A)') 'test_validate_mic2stk'
        allocate(child)
        allocate(child%project)
        proj => child%project
        call proj%os_mic%new(4, is_ptcl=.false.)
        do i = 1,4
            call proj%os_mic%set(i, 'nptcls', MIC_COUNTS(i))
            call proj%os_mic%set(i, 'micid', i)
            call proj%os_mic%set_state(i, 1)
        enddo
        call proj%os_mic%set_state(3, 0)
        call proj%validate_mic2stk(nremoved, remove_unmapped=.true.)
        call assert_int(0, nremoved, 'cleanup reports zero removals for a project without stacks')
        call assert_int(4, proj%os_mic%get_noris(), 'cleanup preserves the micrographs of a project without stacks')
        call proj%os_stk%new(2, is_ptcl=.false.)
        do i = 1,2
            call proj%os_stk%set(i, 'nptcls', STK_COUNTS(i))
            call proj%os_stk%set_state(i, 1)
        enddo
        call proj%os_stk%set(1, 'fromp', 1)
        call proj%os_stk%set(1, 'top',   2)
        call proj%os_stk%set(2, 'fromp', 3)
        call proj%os_stk%set(2, 'top',   3)
        call proj%os_ptcl2D%new(3, is_ptcl=.true.)
        call proj%os_ptcl3D%new(3, is_ptcl=.true.)
        do i = 1,3
            call proj%os_ptcl2D%set_stkind(i, STKINDS(i))
            call proj%os_ptcl3D%set_stkind(i, STKINDS(i))
        enddo
        call proj%validate_mic2stk(nremoved)
        call assert_int(0, nremoved, 'read-only validation reports no micrographs removed')
        call assert_int(4, proj%os_mic%get_noris(), 'validation alone preserves the micrograph rows')
        call assert_int(1, proj%os_mic%get_state(1), 'validation alone preserves the state of an unpaired row')

        call proj%os_mic%set(4, 'nptcls', 0)
        call assert_mapping_refused(.false., 'a stack without a micrograph is diagnosed')
        call proj%os_mic%set(4, 'nptcls', 1)
        call proj%os_mic%delete_entry(1, 'nptcls')
        call assert_mapping_refused(.true., 'an unknown count cannot prove a row is unpaired')
        call proj%os_mic%set(1, 'nptcls', 0)
        call proj%os_mic%set(4, 'nptcls', 2)
        call assert_mapping_refused(.false., 'different counts on paired rows are diagnosed')
        call proj%os_mic%set(4, 'nptcls', 1)
        call proj%os_mic%set_state(4, 0)
        call assert_mapping_refused(.false., 'different states on paired rows are diagnosed')
        call proj%os_stk%set_state(2, 0)
        call proj%validate_mic2stk(nremoved)
        call assert_int(0, nremoved, 'read-only validation accepts an inactive pair')
        call assert_mapping_refused(.true., 'cleanup refuses to remove an inactive paired row')
        call proj%os_mic%set_state(4, 1)
        call proj%os_stk%set_state(2, 1)

        call proj%os_stk%set(2, 'fromp', 2)
        call assert_mapping_refused(.false., 'overlapping stack ranges are diagnosed')
        call proj%os_stk%set(2, 'fromp', 3)
        call proj%os_ptcl3D%set_stkind(3, 1)
        call assert_mapping_refused(.true., 'incorrect particle ownership blocks compaction')
        call proj%os_ptcl3D%set_stkind(3, 2)

        call proj%validate_mic2stk(nremoved, remove_unmapped=.true.)
        call assert_int(2, nremoved, 'cleanup reports exactly two unpaired micrographs removed')
        call assert_int(2, proj%os_mic%get_noris(), 'cleanup keeps one micrograph per stack')
        call assert_int(2, proj%os_mic%get_int(1, 'micid'), 'the first surviving micrograph keeps its metadata')
        call assert_int(4, proj%os_mic%get_int(2, 'micid'), 'the surviving micrographs keep their order')
        call assert_int(2, proj%os_stk%get_noris(), 'cleanup preserves the stacks')
        call assert_int(3, proj%os_ptcl2D%get_noris(), 'cleanup preserves the 2D particle rows')
        call assert_int(3, proj%os_ptcl3D%get_noris(), 'cleanup preserves the 3D particle rows')
        call proj%validate_mic2stk(nremoved, remove_unmapped=.true.)
        call assert_int(0, nremoved, 'repeating cleanup on a compacted project removes no rows')
        call proj%kill

        contains

            subroutine assert_mapping_refused( remove_unmapped, reason )
                logical,          intent(in) :: remove_unmapped
                character(len=*), intent(in) :: reason
                child%remove_unmapped = remove_unmapped
                call child%start(name=string('VALIDATE_MIC_MAPPING'))
                call child%await_final_status()
                call assert_int(1, child%get_exit_code(), reason)
                call child%destroy
            end subroutine assert_mapping_refused
    end subroutine test_validate_mic2stk

    subroutine validate_mic_mapping( self, cline )
        class(mic_mapping_validator), intent(inout) :: self
        class(cmdline),               intent(inout) :: cline
        integer :: nremoved
        call self%project%validate_mic2stk(nremoved, remove_unmapped=self%remove_unmapped)
    end subroutine validate_mic_mapping

    !---------------- metadata-only prune ----------------

    ! stack 1 is intact, stack 2 has state 0 while its particles are active, stack 3 has one inactive particle;
    ! the prune drops stack 2 with its particles and particle 8, renumbers the rest and keeps the physical indstk
    subroutine test_prune_particles()
        integer,           parameter   :: N              = 10
        integer,           parameter   :: STK_FROMP(3)   = [1, 4, 7]
        integer,           parameter   :: STK_TOP(3)     = [3, 6, 10]
        integer,           parameter   :: STK_STATE(3)   = [1, 0, 1]
        integer,           parameter   :: STKINDS(N)     = [1,1,1, 2,2,2, 3,3,3,3]
        integer,           parameter   :: INDSTKS(N)     = [1,2,3, 1,2,3, 1,2,3,4]
        integer,           parameter   :: KEPT(6)        = [1,2,3, 7,9,10]
        integer,           parameter   :: NEW_STKINDS(6) = [1,1,1, 2,2,2]
        integer,           parameter   :: NEW_INDSTKS(6) = [1,2,3, 1,3,4]
        class(sp_project), allocatable :: proj
        integer                        :: i
        write(*,'(A)') 'test_prune_particles'
        allocate(proj)
        call proj%os_stk%new(3, is_ptcl=.false.)
        do i = 1,3
            call proj%os_stk%set(i, 'fromp',      STK_FROMP(i))
            call proj%os_stk%set(i, 'top',        STK_TOP(i))
            call proj%os_stk%set(i, 'nptcls',     STK_TOP(i) - STK_FROMP(i) + 1)
            call proj%os_stk%set(i, 'nptcls_stk', STK_TOP(i) - STK_FROMP(i) + 1)
            call proj%os_stk%set_state(i, STK_STATE(i))
        enddo
        call proj%os_ptcl2D%new(N, is_ptcl=.true.)
        call proj%os_ptcl3D%new(N, is_ptcl=.true.)
        do i = 1,N
            call proj%os_ptcl2D%set(i, 'stkind', STKINDS(i))
            call proj%os_ptcl3D%set(i, 'stkind', STKINDS(i))
            call proj%os_ptcl2D%set(i, 'indstk', INDSTKS(i))
            call proj%os_ptcl3D%set(i, 'indstk', INDSTKS(i))
            call proj%os_ptcl2D%set(i, 'corr',   real(i))
            call proj%os_ptcl2D%set_state(i, 1)
            call proj%os_ptcl3D%set_state(i, 1)
        enddo
        call proj%os_ptcl2D%set_state(8, 0)
        call proj%os_ptcl3D%set_state(8, 0)
        call proj%prune_particles
        call assert_int(2, proj%get_nstks(),            'the state 0 stack is dropped')
        call assert_int(6, proj%os_ptcl2D%get_noris(),  'ptcl2D rows: only the particles of kept stacks')
        call assert_int(6, proj%os_ptcl3D%get_noris(),  'ptcl3D rows: only the particles of kept stacks')
        call assert_int(6, proj%os_stk%get_top(2),      'the stack ranges cover every particle row')
        call assert_int(1, proj%os_stk%get_fromp(1),    'first stack from')
        call assert_int(3, proj%os_stk%get_top(1),      'first stack to')
        call assert_int(4, proj%os_stk%get_fromp(2),    'second stack from')
        call assert_int(3, proj%os_stk%get_int(2, 'nptcls'), 'second stack particle count')
        do i = 1,6
            call assert_real(real(KEPT(i)), proj%os_ptcl2D%get(i, 'corr'), TOL, 'the record of the surviving particle')
            call assert_int(NEW_STKINDS(i), proj%os_ptcl2D%get_int(i, 'stkind'), 'ptcl2D stkind renumbered')
            call assert_int(NEW_STKINDS(i), proj%os_ptcl3D%get_int(i, 'stkind'), 'ptcl3D stkind renumbered')
            call assert_int(NEW_INDSTKS(i), proj%os_ptcl2D%get_int(i, 'indstk'), 'ptcl2D physical index preserved')
            call assert_int(NEW_INDSTKS(i), proj%os_ptcl3D%get_int(i, 'indstk'), 'ptcl3D physical index preserved')
        enddo
        call proj%kill
        deallocate(proj)
    end subroutine test_prune_particles

    !> the row map of a state's work project (ptcl_rows_match): the pruned selection of rows that drops a whole
    !! earlier stack and keeps sparse images of later ones matches its source rows in both particle fields; each
    !! planted disagreement is refused, and the selection is accepted again once the plant is removed
    subroutine test_ptcl_rows_match()
        integer,           parameter   :: N               = 10
        integer,           parameter   :: STK_FROMP(3)    = [1, 4, 7]
        integer,           parameter   :: STK_TOP(3)      = [3, 6, 10]
        integer,           parameter   :: STKINDS(N)      = [1,1,1, 2,2,2, 3,3,3,3]
        integer,           parameter   :: INDSTKS(N)      = [1,2,3, 1,2,3, 1,2,3,4]
        integer,           parameter   :: SELECTED(5)     = [4,6, 7,9,10]
        integer,           parameter   :: WORK_STKINDS(5) = [1,1, 2,2,2]
        integer,           parameter   :: WORK_INDSTKS(5) = [1,3, 1,3,4]
        character(len=11), parameter   :: STKS(3)         = ['stack_a.mrc', 'stack_b.mrc', 'stack_c.mrc']
        class(sp_project), allocatable :: parent, work
        character(len=STDLEN)          :: msg
        integer                        :: i
        write(*,'(A)') 'test_ptcl_rows_match'
        allocate(parent, work)
        call make_rows_project(parent)
        call make_rows_project(work)
        do i = 1,N
            if( any(SELECTED == i) ) cycle
            call work%os_ptcl2D%set_state(i, 0)
            call work%os_ptcl3D%set_state(i, 0)
        enddo
        call work%prune_particles
        ! the selection as the work project holds it: stacks renumbered, physical indices sparse
        call assert_int(2, work%get_nstks(), 'the pruned selection drops the first stack')
        do i = 1,size(SELECTED)
            call assert_int(WORK_STKINDS(i), work%os_ptcl3D%get_int(i, 'stkind'), 'work stkind renumbered')
            call assert_int(WORK_INDSTKS(i), work%os_ptcl3D%get_int(i, 'indstk'), 'work indstk sparse')
        enddo
        call assert_true(work%ptcl_rows_match(parent, 'ptcl3D', SELECTED, msg), 'renumbered stacks and sparse indices match')
        call assert_true(len_trim(msg) == 0, 'a match names no disagreement')
        call assert_true(work%ptcl_rows_match(parent, 'ptcl2D', SELECTED, msg), 'the ptcl2D rows match as well')
        ! plant: a stack of the selection is another file
        call work%os_stk%set(2, 'stk', 'stack_x.mrc')
        call assert_refused('a foreign stack')
        call work%os_stk%set(2, 'stk', trim(STKS(3)))
        call assert_accepted('the foreign stack removed')
        ! plant: the selection's stacks reordered (each row now resolves to the other file)
        call work%os_stk%set(1, 'stk', trim(STKS(3)))
        call work%os_stk%set(2, 'stk', trim(STKS(2)))
        call assert_refused('reordered stacks')
        call work%os_stk%set(1, 'stk', trim(STKS(2)))
        call work%os_stk%set(2, 'stk', trim(STKS(3)))
        call assert_accepted('the stack order restored')
        ! plant: two rows of one stack reordered
        call work%os_ptcl3D%set(3, 'indstk', WORK_INDSTKS(4))
        call work%os_ptcl3D%set(4, 'indstk', WORK_INDSTKS(3))
        call assert_refused('rows reordered within a stack')
        call work%os_ptcl3D%set(3, 'indstk', WORK_INDSTKS(3))
        call work%os_ptcl3D%set(4, 'indstk', WORK_INDSTKS(4))
        call assert_accepted('the row order restored')
        ! plant: two rows of different stacks reordered
        call work%os_ptcl3D%set(2, 'stkind', WORK_STKINDS(3))
        call work%os_ptcl3D%set(2, 'indstk', WORK_INDSTKS(3))
        call work%os_ptcl3D%set(3, 'stkind', WORK_STKINDS(2))
        call work%os_ptcl3D%set(3, 'indstk', WORK_INDSTKS(2))
        call assert_refused('rows reordered across stacks')
        do i = 2,3
            call work%os_ptcl3D%set(i, 'stkind', WORK_STKINDS(i))
            call work%os_ptcl3D%set(i, 'indstk', WORK_INDSTKS(i))
        enddo
        call assert_accepted('the rows restored')
        ! plant: another image of the same stack
        call work%os_ptcl3D%set(5, 'indstk', 2)
        call assert_refused('a shifted image index')
        call work%os_ptcl3D%set(5, 'indstk', WORK_INDSTKS(5))
        call assert_accepted('the image index restored')
        ! plants in the source selection: a short selection, a row outside the source
        call assert_false(work%ptcl_rows_match(parent, 'ptcl3D', SELECTED(1:4), msg), 'a short selection is refused')
        call assert_false(work%ptcl_rows_match(parent, 'ptcl3D', [SELECTED(1:4), N + 1], msg), &
            &'a selection beyond the source rows is refused')
        call assert_accepted('the full selection')
        call parent%kill
        call work%kill
        deallocate(parent, work)

    contains

        subroutine make_rows_project( proj )
            class(sp_project), intent(inout) :: proj
            integer :: istk, iptcl
            call proj%os_stk%new(3, is_ptcl=.false.)
            do istk = 1,3
                call proj%os_stk%set(istk, 'stk',        trim(STKS(istk)))
                call proj%os_stk%set(istk, 'fromp',      STK_FROMP(istk))
                call proj%os_stk%set(istk, 'top',        STK_TOP(istk))
                call proj%os_stk%set(istk, 'nptcls',     STK_TOP(istk) - STK_FROMP(istk) + 1)
                call proj%os_stk%set(istk, 'nptcls_stk', STK_TOP(istk) - STK_FROMP(istk) + 1)
                call proj%os_stk%set_state(istk, 1)
            enddo
            call proj%os_ptcl2D%new(N, is_ptcl=.true.)
            call proj%os_ptcl3D%new(N, is_ptcl=.true.)
            do iptcl = 1,N
                call proj%os_ptcl2D%set(iptcl, 'stkind', STKINDS(iptcl))
                call proj%os_ptcl3D%set(iptcl, 'stkind', STKINDS(iptcl))
                call proj%os_ptcl2D%set(iptcl, 'indstk', INDSTKS(iptcl))
                call proj%os_ptcl3D%set(iptcl, 'indstk', INDSTKS(iptcl))
                call proj%os_ptcl2D%set_state(iptcl, 1)
                call proj%os_ptcl3D%set_state(iptcl, 1)
            enddo
        end subroutine make_rows_project

        subroutine assert_refused( plant )
            character(len=*), intent(in) :: plant
            call assert_false(work%ptcl_rows_match(parent, 'ptcl3D', SELECTED, msg), trim(plant)//' is refused')
            call assert_true(len_trim(msg) > 0, trim(plant)//': the refusal names the disagreement')
        end subroutine assert_refused

        subroutine assert_accepted( what )
            character(len=*), intent(in) :: what
            call assert_true(work%ptcl_rows_match(parent, 'ptcl3D', SELECTED, msg), trim(what)//': accepted again')
        end subroutine assert_accepted

    end subroutine test_ptcl_rows_match

    !> a state's work project folded back into its parent (merge_state_rows): the rows labelled with the state take
    !! the child's records with the parent's label, stack number and identity; other rows stay as they are; a
    !! reordered or foreign work project, or a changed half, is refused and leaves the parent unchanged
    subroutine test_merge_state_rows()
        integer,           parameter   :: N             = 10
        integer,           parameter   :: STATE         = 2
        integer,           parameter   :: STK_FROMP(3)  = [1, 4, 7]
        integer,           parameter   :: STK_TOP(3)    = [3, 6, 10]
        integer,           parameter   :: STKINDS(N)    = [1,1,1, 2,2,2, 3,3,3,3]
        integer,           parameter   :: INDSTKS(N)    = [1,2,3, 1,2,3, 1,2,3,4]
        integer,           parameter   :: LABELS(N)     = [1,1,1, 2,1,2, 2,1,2,2]
        ! the hard selection of the state, and a weighted one that also holds row 5, labelled with another state
        integer,           parameter   :: HARD_ROWS(5)  = [4,6, 7,9,10]
        integer,           parameter   :: FLEX_ROWS(6)  = [4,5,6, 7,9,10]
        character(len=11), parameter   :: STKS(3)       = ['stack_a.mrc', 'stack_b.mrc', 'stack_c.mrc']
        class(sp_project), allocatable :: parent, merged, work
        character(len=STDLEN)          :: msg
        type(string)                   :: stk
        integer                        :: i, j, stkind, ind
        write(*,'(A)') 'test_merge_state_rows'
        allocate(parent, merged, work)
        call make_merge_project(parent)
        ! hard: the rows labelled with the state, every one of them taken from the child
        call make_merge_project(merged)
        call make_work(work, HARD_ROWS)
        call assert_int(2, work%get_nstks(), 'the selection drops the first stack')
        call assert_true(merged%merge_state_rows(work, STATE, HARD_ROWS, msg), 'a matching work project merges')
        do i = 1,size(HARD_ROWS)
            j = HARD_ROWS(i)
            call assert_real(work%os_ptcl3D%get(i, 'e1'),   merged%os_ptcl3D%get(j, 'e1'),   TOL, 'the child''s pose is copied')
            call assert_real(work%os_ptcl3D%get(i, 'x'),    merged%os_ptcl3D%get(j, 'x'),    TOL, 'the child''s shift is copied')
            call assert_real(work%os_ptcl3D%get(i, 'corr'), merged%os_ptcl3D%get(j, 'corr'), TOL, 'the child''s score is copied')
            call assert_int(work%os_ptcl3D%get_int(i, 'updatecnt'), merged%os_ptcl3D%get_int(j, 'updatecnt'), &
                &'the child''s update count is copied')
            call assert_int(STATE, merged%os_ptcl3D%get_state(j), 'the parent''s label is kept')
            call assert_int(STKINDS(j), merged%os_ptcl3D%get_int(j, 'stkind'), 'the parent''s stack number is kept')
            call assert_int(parent%os_ptcl3D%get_eo(j), merged%os_ptcl3D%get_eo(j), 'the parent''s half is kept')
            call assert_int(100 + j, merged%os_ptcl3D%get_int(j, 'pind'), 'the parent''s particle index is kept')
            call merged%map_ptcl_ind2stk_ind('ptcl3D', j, stkind, ind)
            stk = merged%os_stk%get_str(stkind, 'stk')
            call assert_true(stk%to_char() == trim(STKS(STKINDS(j))) .and. ind == INDSTKS(j), &
                &'the merged row resolves to its original stack file and index')
        enddo
        call assert_true(rows_unchanged([1,2,3,5,8]), 'rows with other labels are unchanged')
        call merged%kill
        call work%kill
        ! weighted: row 5 is in the child but labelled with another state, so it keeps the parent's record
        call make_merge_project(merged)
        call make_work(work, FLEX_ROWS)
        call assert_true(merged%merge_state_rows(work, STATE, FLEX_ROWS, msg), 'a weighted work project merges')
        call assert_true(rows_unchanged([1,2,3,5,8]), 'a selected row labelled with another state keeps its record')
        call assert_real(work%os_ptcl3D%get(4, 'e1'), merged%os_ptcl3D%get(7, 'e1'), TOL, 'the state''s rows are copied')
        call merged%kill
        call work%kill
        ! refusals: the parent is left as it was
        call make_merge_project(merged)
        call make_work(work, HARD_ROWS)
        call swap_rows(work, 3, 4)
        call assert_false(merged%merge_state_rows(work, STATE, HARD_ROWS, msg), 'a reordered work project is refused')
        call assert_true(rows_unchanged([(i, i = 1,N)]), 'a refused merge leaves the parent unchanged')
        call swap_rows(work, 3, 4)
        call work%os_stk%set(2, 'stk', 'stack_x.mrc')
        call assert_false(merged%merge_state_rows(work, STATE, HARD_ROWS, msg), 'a foreign work project is refused')
        call work%os_stk%set(2, 'stk', trim(STKS(3)))
        call work%os_ptcl3D%set(2, 'eo', 1 - work%os_ptcl3D%get_eo(2))
        call assert_false(merged%merge_state_rows(work, STATE, HARD_ROWS, msg), 'a changed half is refused')
        call assert_true(index(msg, 'eo') > 0, 'the refusal names the half')
        call assert_true(rows_unchanged([(i, i = 1,N)]), 'the parent is unchanged after the refusals')
        call work%os_ptcl3D%set(2, 'eo', parent%os_ptcl3D%get_eo(HARD_ROWS(2)))
        call assert_true(merged%merge_state_rows(work, STATE, HARD_ROWS, msg), 'the restored work project merges')
        call parent%kill
        call merged%kill
        call work%kill
        call stk%kill
        deallocate(parent, merged, work)

    contains

        subroutine make_merge_project( proj )
            class(sp_project), intent(inout) :: proj
            integer :: istk, iptcl
            call proj%os_stk%new(3, is_ptcl=.false.)
            do istk = 1,3
                call proj%os_stk%set(istk, 'stk',        trim(STKS(istk)))
                call proj%os_stk%set(istk, 'fromp',      STK_FROMP(istk))
                call proj%os_stk%set(istk, 'top',        STK_TOP(istk))
                call proj%os_stk%set(istk, 'nptcls',     STK_TOP(istk) - STK_FROMP(istk) + 1)
                call proj%os_stk%set(istk, 'nptcls_stk', STK_TOP(istk) - STK_FROMP(istk) + 1)
                call proj%os_stk%set_state(istk, 1)
            enddo
            call proj%os_ptcl2D%new(N, is_ptcl=.true.)
            call proj%os_ptcl3D%new(N, is_ptcl=.true.)
            do iptcl = 1,N
                call proj%os_ptcl2D%set(iptcl, 'stkind', STKINDS(iptcl))
                call proj%os_ptcl3D%set(iptcl, 'stkind', STKINDS(iptcl))
                call proj%os_ptcl2D%set(iptcl, 'indstk', INDSTKS(iptcl))
                call proj%os_ptcl3D%set(iptcl, 'indstk', INDSTKS(iptcl))
                call proj%os_ptcl2D%set_state(iptcl, 1)
                call proj%os_ptcl3D%set_state(iptcl, LABELS(iptcl))
                call proj%os_ptcl3D%set(iptcl, 'eo',   mod(iptcl, 2))
                call proj%os_ptcl3D%set(iptcl, 'pind', 100 + iptcl)
                call proj%os_ptcl3D%set(iptcl, 'dfx',  1. + 0.1 * real(iptcl))
                call proj%os_ptcl3D%set(iptcl, 'e1',   10. * real(iptcl))
                call proj%os_ptcl3D%set(iptcl, 'corr', 0.1)
            enddo
        end subroutine make_merge_project

        !> the child of the state: the parent pruned to rows, every row relabelled 1 (as its work project holds
        !! them), then refined (new poses, shifts, scores and update counts)
        subroutine make_work( proj, rows )
            class(sp_project), intent(inout) :: proj
            integer,           intent(in)    :: rows(:)
            integer :: iptcl
            call make_merge_project(proj)
            do iptcl = 1,N
                if( any(rows == iptcl) ) cycle
                call proj%os_ptcl2D%set_state(iptcl, 0)
                call proj%os_ptcl3D%set_state(iptcl, 0)
            enddo
            call proj%prune_particles
            do iptcl = 1,size(rows)
                call proj%os_ptcl3D%set_state(iptcl, 1)
                call proj%os_ptcl3D%set(iptcl, 'e1',        500. + real(iptcl))
                call proj%os_ptcl3D%set(iptcl, 'x',         0.25 * real(iptcl))
                call proj%os_ptcl3D%set(iptcl, 'corr',      0.5 + 0.01 * real(iptcl))
                call proj%os_ptcl3D%set(iptcl, 'updatecnt', 5)
            enddo
        end subroutine make_work

        subroutine swap_rows( proj, a, b )
            class(sp_project), intent(inout) :: proj
            integer,           intent(in)    :: a, b
            type(oris) :: tmp
            call tmp%new(1, is_ptcl=.true.)
            call tmp%transfer_ori(1, proj%os_ptcl3D, a)
            call proj%os_ptcl3D%transfer_ori(a, proj%os_ptcl3D, b)
            call proj%os_ptcl3D%transfer_ori(b, tmp, 1)
            call tmp%kill
        end subroutine swap_rows

        !> every listed row of merged holds the parent's record
        logical function rows_unchanged( which ) result( l_same )
            integer, intent(in) :: which(:)
            type(string) :: a, b
            integer      :: k
            l_same = .true.
            do k = 1,size(which)
                a = merged%os_ptcl3D%ori2str(which(k))
                b = parent%os_ptcl3D%ori2str(which(k))
                if( .not. (a == b) ) l_same = .false.
            enddo
        end function rows_unchanged

    end subroutine test_merge_state_rows

    !---------------- partial alignment documents ----------------

    ! three partial ptcl2D documents written by binwrite_oritab (as the distributed workflow does) merged
    ! back into an empty project reproduce the source segment record for record
    subroutine test_partial_docs_merge()
        type(sp_project) :: proj, merged
        write(*,'(A)') 'test_partial_docs_merge'
        call make_project(proj)
        call merged%os_ptcl2D%new(NPTCLS, .true.)
        call merged%update_projinfo(string(MERGE_PROJ))
        call binwrite_oritab(string('doc_1.simple'), proj, proj%os_ptcl2D, [  1, 100],    isegment=PTCL2D_SEG)
        call binwrite_oritab(string('doc_2.simple'), proj, proj%os_ptcl2D, [101, 200],    isegment=PTCL2D_SEG)
        call binwrite_oritab(string('doc_3.simple'), proj, proj%os_ptcl2D, [201, NPTCLS], isegment=PTCL2D_SEG)
        call assert_true(file_exists(string('doc_2.simple')), 'partial documents are written')
        call merged%merge_algndocs(NPTCLS, 3, 'ptcl2D', 'doc_', 1)
        call del_file(string('doc_1.simple'))
        call del_file(string('doc_2.simple'))
        call del_file(string('doc_3.simple'))
        call assert_segments_equal(proj%os_ptcl2D, merged%os_ptcl2D, NPTCLS, 'merged os_ptcl2D')
        call assert_int(0, merged%os_ptcl3D%get_noris(), 'merging ptcl2D documents leaves ptcl3D alone')
        call proj%kill
        call merged%kill
    end subroutine test_partial_docs_merge

    ! documents from active-balanced partitions have uneven ranges (here a long first part of mostly
    ! inactive rows); the merge takes each document's own range and reproduces the source segment
    subroutine test_partial_docs_merge_uneven()
        type(sp_project) :: proj, merged
        write(*,'(A)') 'test_partial_docs_merge_uneven'
        call make_project(proj)
        call merged%os_ptcl2D%new(NPTCLS, .true.)
        call merged%update_projinfo(string(MERGE_PROJ))
        call binwrite_oritab(string('doc_1.simple'), proj, proj%os_ptcl2D, [  1, 250],    isegment=PTCL2D_SEG)
        call binwrite_oritab(string('doc_2.simple'), proj, proj%os_ptcl2D, [251, 260],    isegment=PTCL2D_SEG)
        call binwrite_oritab(string('doc_3.simple'), proj, proj%os_ptcl2D, [261, NPTCLS], isegment=PTCL2D_SEG)
        call merged%merge_algndocs(NPTCLS, 3, 'ptcl2D', 'doc_', 1)
        call del_file(string('doc_1.simple'))
        call del_file(string('doc_2.simple'))
        call del_file(string('doc_3.simple'))
        call assert_segments_equal(proj%os_ptcl2D, merged%os_ptcl2D, NPTCLS, 'merged os_ptcl2D from uneven ranges')
        call proj%kill
        call merged%kill
    end subroutine test_partial_docs_merge_uneven

    !---------------- JSON view ----------------

    ! print_segment_json writes the GUI's view of a segment to logfhandle; divert it to a file and parse
    ! it back: the data window, the indices before/after it, sorting in both directions, and the
    ! histogram and plot blocks
    subroutine test_print_segment_json()
        type(sp_project)              :: proj
        type(json_core)               :: json
        type(json_value), pointer     :: root, data, child, block
        real(RK)                      :: dval, prev
        real(RK),         allocatable :: dvec(:)
        integer(IK),      allocatable :: ivec(:)
        real                          :: dfx_sorted(NMICS)
        integer                       :: order(NMICS), i, unit, logfhandle_saved, n
        logical                       :: found, l_sorted
        write(*,'(A)') 'test_print_segment_json'
        call make_project(proj)
        dfx_sorted = proj%os_mic%get_all('dfx')
        order      = [(i, i=1,NMICS)]
        call hpsort(dfx_sorted, order)
        ! plain window [2,5], no sorting
        call dump_json(proj, 'mic', fromto=[2,5], sort_key='n', sort_asc='yes', hist='no', plot_key='')
        call json%initialize()
        call json%parse(file=JSON_FILE, p=root)
        call assert_false(json%failed(), 'the JSON output parses')
        call json%get(root, 'data', data, found)
        call assert_true(found, 'a data array is present')
        if( found )then
            call assert_int(4, json%count(data), 'the window [2,5] holds four records')
            do i = 1,json%count(data)
                call json%get_child(data, i, child)
                call json%get(child, 'dfx', dval, found)
                call assert_true(found, 'record '//int2str(i)//' carries dfx')
                if( found ) call assert_real(proj%os_mic%get(i+1, 'dfx'), real(dval), 1.e-5, 'record '//int2str(i)//' is micrograph '//int2str(i+1))
            end do
            call json%get_child(data, 1, child)
            call json%get(child, 'intg', block, found)
            call assert_true(found, 'string keys are emitted')
        endif
        call json%get(root, 'indices_pre', ivec, found)
        call assert_true(found, 'indices_pre is present for a window starting after 1')
        if( found )then
            call assert_int(1, size(ivec), 'one index precedes the window')
            call assert_int(1, int(ivec(1)), 'index 1 precedes the window')
        endif
        call json%get(root, 'indices_post', ivec, found)
        call assert_true(found, 'indices_post is present for a window ending before the last record')
        if( found )then
            call assert_int(2, size(ivec), 'two indices follow the window')
            call assert_int(6, int(ivec(1)), 'index 6 follows the window')
            call assert_int(7, int(ivec(2)), 'index 7 follows the window')
        endif
        call json%get(root, 'histogram', block, found)
        call assert_false(found, 'no histogram block unless asked for')
        call json%destroy(root)
        ! sorted ascending on dfx with histogram and plot blocks, whole segment
        call dump_json(proj, 'mic', sort_key='dfx', sort_asc='yes', hist='yes', plot_key='dfy')
        call json%parse(file=JSON_FILE, p=root)
        call json%get(root, 'data', data, found)
        call assert_int(NMICS, json%count(data), 'no window: every record is emitted')
        l_sorted = .true.
        prev     = -huge(prev)
        do i = 1,json%count(data)
            call json%get_child(data, i, child)
            call json%get(child, 'dfx', dval, found)
            if( dval < prev ) l_sorted = .false.
            prev = dval
        end do
        call assert_true(l_sorted, 'records come out in ascending dfx order')
        call json%get_child(data, 1, child)
        call json%get(child, 'dfx', dval, found)
        call assert_real(dfx_sorted(1), real(dval), 1.e-5, 'the first record has the smallest dfx')
        call json%get(root, 'histogram', block, found)
        call assert_true(found, 'a histogram block is present')
        if( found )then
            call json%get(block, 'data', dvec, found)
            call assert_int(20, size(dvec), 'the histogram has 20 bins')
            call assert_real(real(NMICS), real(sum(dvec)), 1.e-5, 'the histogram counts every record')
            call json%get(block, 'labels', dvec, found)
            call assert_int(20, size(dvec), 'the histogram has 20 bin labels')
        endif
        call json%get(root, 'plot', block, found)
        call assert_true(found, 'a plot block is present')
        if( found )then
            call json%get(block, 'data', data, found)
            call assert_int(NMICS, json%count(data), 'the plot has one point per record')
            call json%get_child(data, 1, child)
            call json%get(child, 'x', dval, found)
            call assert_real(proj%os_mic%get(1, 'dfx'), real(dval), 1.e-5, 'plot x is the sort key of the record')
            call json%get(child, 'y', dval, found)
            call assert_real(proj%os_mic%get(1, 'dfy'), real(dval), 1.e-5, 'plot y is the plot key of the record')
        endif
        call json%destroy(root)
        ! descending on dfx with a window: positions 2..5 of the descending order; indices_pre and
        ! indices_post are the records above and below the window as displayed, in display order
        ! (the GUI's reading; guards against the swapped ascending head and tail)
        call dump_json(proj, 'mic', fromto=[2,5], sort_key='dfx', sort_asc='no', hist='no', plot_key='')
        call json%parse(file=JSON_FILE, p=root)
        call assert_false(json%failed(), 'the descending-window JSON parses')
        call json%get(root, 'data', data, found)
        call assert_int(4, json%count(data), 'descending window [2,5] holds four records')
        l_sorted = .true.
        prev     = huge(prev)
        do i = 1,json%count(data)
            call json%get_child(data, i, child)
            call json%get(child, 'dfx', dval, found)
            if( dval > prev ) l_sorted = .false.
            prev = dval
        end do
        call assert_true(l_sorted, 'records come out in descending dfx order')
        call json%get_child(data, 1, child)
        call json%get(child, 'dfx', dval, found)
        call assert_real(dfx_sorted(NMICS-1), real(dval), 1.e-5, 'the window starts at the second largest dfx')
        n = 0
        call json%get(root, 'indices_pre', ivec, found)
        call assert_true(found, 'descending window: indices_pre present')
        if( found )then
            n = n + size(ivec)
            call assert_int(1, size(ivec), 'descending window: one record above the window')
            if( size(ivec) == 1 ) call assert_int(order(NMICS), int(ivec(1)), 'descending window: the largest dfx is above the window')
        endif
        call json%get(root, 'indices_post', ivec, found)
        call assert_true(found, 'descending window: indices_post present')
        if( found )then
            n = n + size(ivec)
            call assert_int(2, size(ivec), 'descending window: two records below the window')
            if( size(ivec) == 2 )then
                call assert_int(order(2), int(ivec(1)), 'descending window: the second smallest dfx comes first below the window')
                call assert_int(order(1), int(ivec(2)), 'descending window: the smallest dfx is last')
            endif
        endif
        call assert_int(NMICS - 4, n, 'the indices outside the window account for the other records')
        call json%destroy(root)
        ! histogram and plot asked for without a sort key: neither block, no dereference of the absent key
        ! (guards calculate_histogram/calculate_plot against reading sort_key unguarded)
        call dump_json(proj, 'mic', hist='yes', plot_key='dfy')
        call json%parse(file=JSON_FILE, p=root)
        call assert_false(json%failed(), 'JSON without a sort key parses')
        call json%get(root, 'data', data, found)
        call assert_int(NMICS, json%count(data), 'no sort key: every record is emitted in file order')
        call json%get(root, 'histogram', block, found)
        call assert_false(found, 'no sort key: no histogram block')
        call json%get(root, 'plot', block, found)
        call assert_false(found, 'no sort key: no plot block')
        call json%destroy(root)
        ! a particle segment without a window
        call dump_json(proj, 'ptcl3D', sort_key='n', sort_asc='yes', hist='no', plot_key='')
        call json%parse(file=JSON_FILE, p=root)
        call json%get(root, 'data', data, found)
        call assert_int(NPTCLS, json%count(data), 'ptcl3D: one entry per particle')
        call json%get_child(data, 7, child)
        call json%get(child, 'proj', dval, found)
        call assert_real(proj%os_ptcl3D%get(7, 'proj'), real(dval), 1.e-5, 'ptcl3D: particle values are emitted')
        call json%destroy(root)
        call proj%kill

        contains

            ! absent optionals are passed on as absent
            subroutine dump_json( proj, oritype, fromto, sort_key, sort_asc, hist, plot_key )
                type(sp_project),           intent(inout)        :: proj
                character(len=*),           intent(in)           :: oritype
                integer,                    optional, intent(in) :: fromto(2)
                character(len=*),           optional, intent(in) :: sort_key, sort_asc, hist, plot_key
                logfhandle_saved = logfhandle
                open(newunit=unit, file=JSON_FILE, status='replace', action='write')
                logfhandle = unit
                call proj%print_segment_json(oritype, string(PROJ_FILE), fromto=fromto, sort_key=sort_key,&
                    &sort_asc=sort_asc, hist=hist, plot_key=plot_key)
                close(unit)
                logfhandle = logfhandle_saved
            end subroutine dump_json

    end subroutine test_print_segment_json

end module simple_sp_project_tester
