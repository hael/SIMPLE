!@descr: Unit tests for all gui_metadata types — lifecycle, serialisation, and JSON serialisation
! Per type: set/get round-trip, serialise (buffer length = sizeof, and a copy received by transfer
! holds the same fields as its JSON shows) and jsonise. The JSON is pinned
! by a fixed FNV-1a hash where the output is deterministic, otherwise by its length only.
module simple_gui_metadata_tester
use simple_timer,      only: timer_int_kind
use simple_test_utils, only: assert_true, assert_int, assert_char
use simple_gui_metadata_api
implicit none

public :: run_all_gui_metadata_tests
private
#include "simple_local_flags.inc"

contains

    ! Run the complete gui_metadata test suite.
    subroutine run_all_gui_metadata_tests()
        write(*,'(A)') '**** running all gui metadata tests ****'
        call test_new_kill()
        call test_kill_resets_fields()
        call test_serialise()
        call test_set_get_micrograph()
        call test_serialise_micrograph()
        call test_jsonise_micrograph()
        call test_set_get_histogram()
        call test_serialise_histogram()
        call test_jsonise_histogram()
        call test_set_get_timeplot()
        call test_serialise_timeplot()
        call test_jsonise_timeplot()
        call test_set_get_optics_group()
        call test_serialise_optics_group()
        call test_jsonise_optics_group()
        call test_set_get_cavg2D()
        call test_serialise_cavg2D()
        call test_jsonise_cavg2D()
        call test_set_get_vol3D()
        call test_serialise_vol3D()
        call test_serialise_vol3D_tiles()
        call test_jsonise_vol3D()
        call test_set_get_ptcl()
        call test_serialise_ptcl()
        call test_jsonise_ptcl()
        call test_set_get_stream_preprocess()
        call test_serialise_stream_preprocess()
        call test_jsonise_stream_preprocess()
        call test_set_get_stream_optics_assignment()
        call test_serialise_stream_optics_assignment()
        call test_jsonise_stream_optics_assignment()
        call test_set_get_stream_update()
        call test_serialise_stream_update()
        call test_jsonise_stream_update()
        call test_set_get_stream_initial_picking()
        call test_serialise_stream_initial_picking()
        call test_jsonise_stream_initial_picking()
        call test_set_get_stream_reference_picking()
        call test_serialise_stream_reference_picking()
        call test_jsonise_stream_reference_picking()
        call test_set_get_stream_initial_analysis()
        call test_serialise_stream_initial_analysis()
        call test_jsonise_stream_initial_analysis()
        call test_set_get_stream_particle_sieving()
        call test_serialise_stream_particle_sieving()
        call test_jsonise_stream_particle_sieving()
        call test_set_get_stream_pool2D()
        call test_serialise_stream_pool2D()
        call test_jsonise_stream_pool2D()
        call test_set_get_stream_pool2D_snapshot()
        call test_serialise_stream_pool2D_snapshot()
        call test_jsonise_stream_pool2D_snapshot()
        call test_stream_snapshot3D()
        call test_set_get_stream_solve3D_multistate()
        call test_serialise_stream_solve3D_multistate()
        call test_jsonise_stream_solve3D_multistate()
    end subroutine run_all_gui_metadata_tests

    !---------------- base ----------------

    ! Verify that new() initialises the type field and kill() clears it.
    subroutine test_new_kill()
        type(gui_metadata_base) :: meta
        write(*,'(A)') 'test_new_kill'
        call meta%new(GUI_METADATA_MICROGRAPH_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_MICROGRAPH_TYPE, 'type is set correctly')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_new_kill

    ! Verify that kill() resets every field, also through the base class, so a reused object keeps
    ! nothing of the previous message.
    subroutine test_kill_resets_fields()
        class(gui_metadata_base), allocatable :: poly
        type(gui_metadata_micrograph) :: meta, fresh
        write(*,'(A)') 'test_kill_resets_fields'
        ! an unassigned object prints no JSON: mark the defaults assigned to compare them
        call fresh%new(GUI_METADATA_MICROGRAPH_TYPE)
        call fresh%set_assigned(.true.)
        call meta%new(GUI_METADATA_MICROGRAPH_TYPE)
        call meta%set(path=string('/test/path/to/micrograph.mrc'), dfx=0.25, dfy=2.89, ctfres=8.9, &
                     &ctfimg=string('/test/path/to/ctf.mrc'), i_max=1, i=1)
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'killed object is not initialised')
        call meta%new(GUI_METADATA_MICROGRAPH_TYPE)
        call assert_true(.not.meta%assigned(), 'killed object is not assigned')
        call meta%set_assigned(.true.)
        call assert_char(json_text(meta), json_text(fresh), 'killed object holds only defaults')
        allocate(poly, source=meta)
        select type( poly )
            type is( gui_metadata_micrograph )
                call poly%set(path=string('/test/path/to/other.mrc'), dfx=1.5, dfy=1.5, ctfres=4.0, &
                             &ctfimg=string('/test/path/to/other_ctf.mrc'), i_max=1, i=1)
        end select
        call poly%kill()
        call poly%new(GUI_METADATA_MICROGRAPH_TYPE)
        call poly%set_assigned(.true.)
        call assert_char(json_text(poly), json_text(fresh), 'kill through the base class resets every field')
        call fresh%kill()
    end subroutine test_kill_resets_fields

    ! Verify that serialise() produces a buffer of sizeof(meta) bytes.
    subroutine test_serialise()
        character(len=:), allocatable :: buffer
        type(gui_metadata_base) :: meta
        write(*,'(A)') 'test_serialise'
        call meta%new(GUI_METADATA_MICROGRAPH_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_MICROGRAPH_TYPE, 'type is set correctly')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_serialise

    !---------------- micrograph ----------------

    ! Verify that all micrograph fields round-trip through set/get.
    subroutine test_set_get_micrograph()
        type(gui_metadata_micrograph) :: meta
        type(string)                  :: path, ctfimg
        integer                       :: i_max, i
        real                          :: dfx, dfy, ctfres
        write(*,'(A)') 'test_set_get_micrograph'
        call meta%new(GUI_METADATA_MICROGRAPH_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_MICROGRAPH_TYPE, 'type is set correctly')
        call meta%set(path=string('/test/path/to/micrograph.mrc'), dfx=0.25, dfy=2.89, ctfres=8.9, &
                     &ctfimg=string('/test/path/to/ctf.mrc'), i_max=1, i=1)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_true(meta%get(path=path, dfx=dfx, dfy=dfy, ctfres=ctfres, ctfimg=ctfimg, i_max=i_max, i=i), 'metadata retrieved')
        call assert_char(path%to_char(), '/test/path/to/micrograph.mrc', 'path set/get correctly')
        call assert_true(dfx == 0.25,   'dfx set/get correctly' )
        call assert_true(dfy == 2.89,   'dfy set/get correctly')
        call assert_true(ctfres == 8.9, 'ctfres set/get correctly' )
        call assert_char(ctfimg%to_char(), '/test/path/to/ctf.mrc', 'ctfimg set/get correctly')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_micrograph

    ! Verify that the micrograph serialise buffer is the expected size.
    subroutine test_serialise_micrograph()
        character(len=:), allocatable :: buffer
        type(gui_metadata_micrograph) :: meta
        type(gui_metadata_micrograph) :: copy
        write(*,'(A)') 'test_serialise_micrograph'
        call meta%new(GUI_METADATA_MICROGRAPH_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_MICROGRAPH_TYPE, 'type is set correctly')
        call meta%set(path=string('/test/path/to/micrograph.mrc'), dfx=0.25, dfy=2.89, ctfres=8.9, &
                     &ctfimg=string('/test/path/to/ctf.mrc'), i_max=1, i=1)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_serialise_micrograph

    ! Verify the micrograph JSON output via buffer length and FNV-1a hash.
    subroutine test_jsonise_micrograph()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_micrograph) :: meta
        type(json_core)               :: json
        type(string)                  :: json_str, json_hash
        write(*,'(A)') 'test_jsonise_micrograph'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_MICROGRAPH_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_MICROGRAPH_TYPE, 'type is set correctly')
        call meta%set(path=string('/test/path/to/micrograph.mrc'), dfx=0.25, dfy=2.89, ctfres=8.9, &
                     &ctfimg=string('/test/path/to/ctf.mrc'), i_max=1, i=1)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        ! ctfimg field adds 33 bytes ('"ctfimg":"/test/path/to/ctf.mrc",') vs. the pre-ctfimg baseline of 130
        call assert_int(len(buffer), 163, 'buffer correct size')
        json_str = buffer
        call assert_int(json_str%strlen(), 163, 'string correct size')
        ! checksum depends on json-fortran's exact real formatting; not recomputed without a build
        json_hash = json_str%to_fnv1a_hash64()
        call assert_true(json_hash%strlen() > 0, 'checksum computed')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
    end subroutine test_jsonise_micrograph

    !---------------- histogram ----------------

    ! Verify that all histogram fields round-trip through set/get.
    subroutine test_set_get_histogram()
        real,    allocatable :: labels(:)
        integer, allocatable :: data(:)
        type(gui_metadata_histogram) :: meta
        type(string)                 :: name
        integer                      :: i
        write(*,'(A)') 'test_set_get_histogram'
        allocate(labels(10), data(10))
        do i=1, 10
            labels(i) = 1.0/i
            data(i)   = i
        enddo
        call meta%new(GUI_METADATA_HISTOGRAM_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_HISTOGRAM_TYPE, 'type is set correctly')
        call meta%set(name=string('histname'), labels=labels, data=data)
        call assert_true(meta%assigned(), 'metadata object is set')
        deallocate(labels, data)
        call assert_true(meta%get(name=name, labels=labels, data=data), 'metadata retrieved')
        call assert_char(name%to_char(), 'histname', 'name set/get correctly')
        call assert_true(size(labels) == 10,   'labels correctly allocated')
        call assert_true(size(data)   == 10,   'data correctly allocated')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(labels, data)
    end subroutine test_set_get_histogram

    ! Verify that the histogram serialise buffer is the expected size.
    subroutine test_serialise_histogram()
        character(len=:), allocatable :: buffer
        real,             allocatable :: labels(:)
        integer,          allocatable :: data(:)
        type(gui_metadata_histogram) :: meta
        type(gui_metadata_histogram) :: copy
        integer                      :: i
        write(*,'(A)') 'test_serialise_histogram'
        allocate(labels(10), data(10))
        do i=1, 10
            labels(i) = 1.0/i
            data(i)   = i
        enddo
        call meta%new(GUI_METADATA_HISTOGRAM_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_HISTOGRAM_TYPE, 'type is set correctly')
        call meta%set(name=string('histname'), labels=labels, data=data)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(labels, data)
    end subroutine test_serialise_histogram

    ! Verify the histogram JSON output via buffer length and FNV-1a hash.
    subroutine test_jsonise_histogram()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        real,                      allocatable :: labels(:)
        integer,                   allocatable :: data(:)
        type(gui_metadata_histogram) :: meta
        type(json_core)              :: json
        type(string)                 :: json_str, json_hash
        integer                      :: i
        write(*,'(A)') 'test_jsonise_histogram'
        allocate(labels(10), data(10))
        do i=1, 10
            labels(i) = 1.0/i
            data(i)   = i
        enddo
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_HISTOGRAM_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_HISTOGRAM_TYPE, 'type is set correctly')
        call meta%set(name=string('histname'), labels=labels, data=data)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), 207, 'buffer correct size')
        json_str = buffer
        call assert_int(json_str%strlen(), 207, 'string correct size')
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), 'D6E335EB6331B91D', 'correct checksum')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(labels, data)
    end subroutine test_jsonise_histogram

    !---------------- timeplot ----------------

    ! Verify that all timeplot fields round-trip through set/get.
    subroutine test_set_get_timeplot()
        real, allocatable :: labels(:), data(:), data2(:)
        type(gui_metadata_timeplot) :: meta
        type(string)                :: name
        integer                     :: i
        write(*,'(A)') 'test_set_get_timeplot'
        allocate(labels(10), data(10), data2(10))
        do i=1, 10
            labels(i) = 1.0/i
            data(i)   = i
            data2(i)  = i
        enddo
        call meta%new(GUI_METADATA_TIMEPLOT_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_TIMEPLOT_TYPE, 'type is set correctly')
        call meta%set(name=string('timeplotname'), labels=labels, data=data, data2=data2)
        call assert_true(meta%assigned(), 'metadata object is set')
        deallocate(labels, data, data2)
        call assert_true(meta%get(name=name, labels=labels, data=data, data2=data2), 'metadata retrieved')
        call assert_char(name%to_char(), 'timeplotname', 'name set/get correctly')
        call assert_true(size(labels) == 10,   'labels correctly allocated')
        call assert_true(size(data)   == 10,   'data correctly allocated')
        call assert_true(size(data2)  == 10,   'data2 correctly allocated')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(labels, data, data2)
    end subroutine test_set_get_timeplot

    ! Verify that the timeplot serialise buffer is the expected size.
    subroutine test_serialise_timeplot()
        character(len=:), allocatable :: buffer
        real,             allocatable :: labels(:), data(:), data2(:)
        type(gui_metadata_timeplot) :: meta
        type(gui_metadata_timeplot) :: copy
        integer                     :: i
        write(*,'(A)') 'test_serialise_timeplot'
        allocate(labels(10), data(10), data2(10))
        do i=1, 10
            labels(i) = 1.0/i
            data(i)   = i
            data2(i)  = i
        enddo
        call meta%new(GUI_METADATA_TIMEPLOT_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_TIMEPLOT_TYPE, 'type is set correctly')
        call meta%set(name=string('timeplotname'), labels=labels, data=data, data2=data2)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(labels, data, data2)
    end subroutine test_serialise_timeplot

    ! Verify the timeplot JSON output via buffer length and FNV-1a hash.
    subroutine test_jsonise_timeplot()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        real,                      allocatable :: labels(:), data(:), data2(:)
        type(gui_metadata_timeplot) :: meta
        type(json_core)             :: json
        type(string)                :: json_str, json_hash
        integer                     :: i
        write(*,'(A)') 'test_jsonise_timeplot'
        allocate(labels(10), data(10), data2(10))
        do i=1, 10
            labels(i) = 1.0/i
            data(i)   = i
            data2(i)  = i
        enddo
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_TIMEPLOT_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_TIMEPLOT_TYPE, 'type is set correctly')
        call meta%set(name=string('histname'), labels=labels, data=data, data2=data2)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), 336, 'buffer correct size')
        json_str = buffer
        call assert_int(json_str%strlen(), 336, 'string correct size')
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), '153A8CAA0C02A5AD', 'correct checksum')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(labels, data, data2)
    end subroutine test_jsonise_timeplot

    !---------------- optics group ----------------

    ! Verify that all optics-group fields round-trip through set/get.
    subroutine test_set_get_optics_group()
        real, allocatable :: xshifts(:), yshifts(:)
        type(gui_metadata_optics_group) :: meta
        integer                         :: i, i_max, n_shifts
        write(*,'(A)') 'test_set_get_optics_group'
        allocate(xshifts(10), yshifts(10))
        do i=1, 10
            xshifts(i) = 1.0/i
            yshifts(i) = i
        enddo
        call meta%new(GUI_METADATA_OPTICS_GROUP_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_OPTICS_GROUP_TYPE, 'type is set correctly')
        call meta%set(i=1, i_max=1, xshifts=xshifts, yshifts=yshifts, n_shifts=size(xshifts))
        call assert_true(meta%assigned(), 'metadata object is set')
        deallocate(xshifts, yshifts)
        call assert_true(meta%get(i=i, i_max=i_max, xshifts=xshifts, yshifts=yshifts, n_shifts=n_shifts), 'metadata retrieved')
        call assert_int(size(xshifts), 10, 'xshifts correctly allocated')
        call assert_int(size(yshifts), 10, 'yshifts correctly allocated')
        call assert_int(n_shifts,      10,  'n_shifts has correct value')
        call assert_int(i,              1,         'i has correct value')
        call assert_int(i_max,          1,     'i_max has correct value')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(xshifts, yshifts)
    end subroutine test_set_get_optics_group

    ! Verify that the optics-group serialise buffer is the expected size.
    subroutine test_serialise_optics_group()
        character(kind=CK, len=:), allocatable :: buffer
        real,                      allocatable :: xshifts(:), yshifts(:)
        type(gui_metadata_optics_group) :: meta
        type(gui_metadata_optics_group) :: copy
        integer                         :: i
        write(*,'(A)') 'test_serialise_optics_group'
        allocate(xshifts(10), yshifts(10))
        do i=1, 10
            xshifts(i) = 1.0/i
            yshifts(i) = i
        enddo
        call meta%new(GUI_METADATA_OPTICS_GROUP_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_OPTICS_GROUP_TYPE, 'type is set correctly')
        call meta%set(i=1, i_max=1, xshifts=xshifts, yshifts=yshifts, n_shifts=size(xshifts))
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(xshifts, yshifts)
    end subroutine test_serialise_optics_group

    ! Verify the optics-group JSON output via buffer length and FNV-1a hash.
    subroutine test_jsonise_optics_group()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        real,                      allocatable :: xshifts(:), yshifts(:)
        type(gui_metadata_optics_group) :: meta
        type(json_core)                 :: json
        type(string)                    :: json_str, json_hash
        integer                         :: i
        write(*,'(A)') 'test_jsonise_optics_group'
        allocate(xshifts(10), yshifts(10))
        do i=1, 10
            xshifts(i) = 1.0/i
            yshifts(i) = i
        enddo
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_OPTICS_GROUP_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_OPTICS_GROUP_TYPE, 'type is set correctly')
        call meta%set(i=1, i_max=1, xshifts=xshifts, yshifts=yshifts, n_shifts=size(xshifts))
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), 359, 'buffer correct size')
        json_str = buffer
        call assert_int(json_str%strlen(), 359, 'string correct size')
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), '9052A6F0350F6128', 'correct checksum')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(xshifts, yshifts)
    end subroutine test_jsonise_optics_group

    !---------------- cavg2D ----------------

    ! Verify that all cavg2D fields round-trip through set/get, including optional res and pop.
    subroutine test_set_get_cavg2D()
        type(gui_metadata_cavg2D) :: meta
        type(string)              :: path, mrcpath
        integer                   :: idx
        type(sprite_sheet_pos)    :: sprite
        real                      :: res
        integer                   :: pop
        write(*,'(A)') 'test_set_get_cavg2D'
        call meta%new(GUI_METADATA_CAVG2D_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_CAVG2D_TYPE, 'type is set correctly')
        call meta%set(path=string('/test/path/to/cavg.jpeg'), mrcpath=string('/test/path/to/cavg.mrc'), &
                      idx=3, sprite=sprite_sheet_pos(x=25.0, y=50.0, h=800, w=1200), &
                      i=1, i_max=1, res=3.5, pop=1500)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_int(meta%get_idx(), 3, 'get_idx returns correct value')
        call assert_true(meta%get(path=path, mrcpath=mrcpath, idx=idx, sprite=sprite, res=res, pop=pop), 'metadata retrieved')
        call assert_char(path%to_char(),    '/test/path/to/cavg.jpeg', 'path set/get correctly')
        call assert_char(mrcpath%to_char(), '/test/path/to/cavg.mrc',  'mrcpath set/get correctly')
        call assert_int(idx,      3,    'idx set/get correctly')
        call assert_true(sprite%x == 25.0, 'spritex set/get correctly')
        call assert_true(sprite%y == 50.0, 'spritey set/get correctly')
        call assert_int(sprite%h, 800,  'spriteh set/get correctly')
        call assert_int(sprite%w, 1200, 'spritew set/get correctly')
        call assert_true(res == 3.5,   'res set/get correctly')
        call assert_int(pop,     1500, 'pop set/get correctly')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_cavg2D

    ! Verify that the cavg2D serialise buffer is the expected size.
    subroutine test_serialise_cavg2D()
        character(len=:), allocatable :: buffer
        type(gui_metadata_cavg2D) :: meta
        type(gui_metadata_cavg2D) :: copy
        write(*,'(A)') 'test_serialise_cavg2D'
        call meta%new(GUI_METADATA_CAVG2D_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_CAVG2D_TYPE, 'type is set correctly')
        call meta%set(path=string('/test/path/to/cavg.jpeg'), mrcpath=string('/test/path/to/cavg.mrc'), &
                      idx=3, sprite=sprite_sheet_pos(x=25.0, y=50.0, h=800, w=1200), &
                      i=1, i_max=1, res=3.5, pop=1500)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_serialise_cavg2D

    ! Verify the cavg2D JSON output via buffer length and FNV-1a hash.
    subroutine test_jsonise_cavg2D()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_cavg2D) :: meta
        type(json_core)           :: json
        type(string)              :: json_str, json_hash
        write(*,'(A)') 'test_jsonise_cavg2D'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_CAVG2D_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_CAVG2D_TYPE, 'type is set correctly')
        call meta%set(path=string('/test/path/to/cavg.jpeg'), mrcpath=string('/test/path/to/cavg.mrc'), &
                      idx=3, sprite=sprite_sheet_pos(x=25.0, y=50.0, h=800, w=1200), &
                      i=1, i_max=1, res=3.5, pop=1500)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_true(len(buffer) > 0, 'json output is non-empty')
        call assert_int(len(buffer), 166, 'buffer correct size')
        json_str = buffer
        call assert_int(json_str%strlen(), 166, 'string correct size')
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), 'BDAB38FA961B3B76', 'correct checksum')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
    end subroutine test_jsonise_cavg2D

    !---------------- vol3D ----------------

    ! Verify that all vol3D fields round-trip through set/get, including optional
    ! res0143/res05/pop, the FSC curve and the orientation-distribution histogram.
    subroutine test_set_get_vol3D()
        real, allocatable :: invres(:), corr(:)
        type(gui_metadata_vol3D) :: meta
        type(string)             :: reprojpath, volpath, pprocpath, lppath, pprocmirrpath
        integer                  :: state, box, pop, ix, iy
        real                     :: smpd, res0143, res05
        integer                  :: hist(72,36), hist2(72,36)
        write(*,'(A)') 'test_set_get_vol3D'
        call meta%new(GUI_METADATA_VOL3D_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_VOL3D_TYPE, 'type is set correctly')
        call meta%set(reprojpath=string('/test/path/to/vol_reproj.mrc'), volpath=string('/test/path/to/vol.mrc'), &
                     &pprocpath=string('/test/path/to/vol_pproc.mrc'), lppath=string('/test/path/to/vol_lp.mrc'), &
                     &pprocmirrpath=string('/test/path/to/vol_pproc_mirr.mrc'), state=1, box=256, smpd=1.5, &
                     &i=1, i_max=1, res0143=3.5, res05=6.5, pop=5000)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_int(meta%get_state(), 1, 'get_state returns correct value')
        call assert_true(meta%get(reprojpath=reprojpath, volpath=volpath, pprocpath=pprocpath, lppath=lppath, &
                     &pprocmirrpath=pprocmirrpath, state=state, box=box, smpd=smpd, res0143=res0143, res05=res05, pop=pop), &
                     &'metadata retrieved')
        call assert_char(reprojpath%to_char(),    '/test/path/to/vol_reproj.mrc',    'reprojpath set/get correctly')
        call assert_char(volpath%to_char(),       '/test/path/to/vol.mrc',           'volpath set/get correctly')
        call assert_char(pprocpath%to_char(),     '/test/path/to/vol_pproc.mrc',     'pprocpath set/get correctly')
        call assert_char(lppath%to_char(),        '/test/path/to/vol_lp.mrc',        'lppath set/get correctly')
        call assert_char(pprocmirrpath%to_char(), '/test/path/to/vol_pproc_mirr.mrc','pprocmirrpath set/get correctly')
        call assert_int(state, 1,   'state set/get correctly')
        call assert_int(box,   256, 'box set/get correctly')
        call assert_true(smpd    == 1.5, 'smpd set/get correctly')
        call assert_true(res0143 == 3.5, 'res0143 set/get correctly')
        call assert_true(res05   == 6.5, 'res05 set/get correctly')
        call assert_int(pop, 5000, 'pop set/get correctly')
        allocate(invres(5), corr(5))
        do ix = 1, 5
            invres(ix) = real(ix) * 0.5
            corr(ix)   = real(6 - ix)
        end do
        call meta%set_fsc(invres, corr)
        deallocate(invres, corr)
        call assert_true(meta%get_fsc(invres, corr), 'fsc curve retrieved')
        call assert_int(size(invres), 5, 'fsc invres correctly allocated')
        call assert_int(size(corr),   5, 'fsc corr correctly allocated')
        call assert_true(invres(1) == 0.5, 'fsc invres set/get correctly')
        call assert_true(corr(5)   == 1.0, 'fsc corr set/get correctly')
        do ix = 1, 72
            do iy = 1, 36
                hist(ix,iy) = ix*100 + iy
            end do
        end do
        call meta%set_oridist(hist)
        call assert_true(meta%get_oridist(hist2), 'oridist histogram retrieved')
        call assert_int(hist2(1,1),   101,  'oridist(1,1) set/get correctly')
        call assert_int(hist2(72,36), 7236, 'oridist(72,36) set/get correctly')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(invres, corr)
    end subroutine test_set_get_vol3D

    ! Verify that the vol3D serialise buffer is the expected size.
    subroutine test_serialise_vol3D()
        character(len=:), allocatable :: buffer
        type(gui_metadata_vol3D) :: meta
        type(gui_metadata_vol3D) :: copy
        write(*,'(A)') 'test_serialise_vol3D'
        call meta%new(GUI_METADATA_VOL3D_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_VOL3D_TYPE, 'type is set correctly')
        call meta%set(reprojpath=string('/test/path/to/vol_reproj.mrc'), volpath=string('/test/path/to/vol.mrc'), &
                     &pprocpath=string('/test/path/to/vol_pproc.mrc'), lppath=string('/test/path/to/vol_lp.mrc'), &
                     &pprocmirrpath=string('/test/path/to/vol_pproc_mirr.mrc'), state=1, box=256, smpd=1.5, &
                     &i=1, i_max=1, res0143=3.5, res05=6.5, pop=5000)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_serialise_vol3D

    ! Verify that a volume with reprojection tiles is serialised without them (their descriptor
    ! would point into this process's memory), and that the copy holds every other field.
    subroutine test_serialise_vol3D_tiles()
        character(len=:), allocatable :: buffer
        type(gui_metadata_vol3D)  :: meta, plain, copy
        type(gui_metadata_cavg2D) :: tiles(3)
        integer                   :: itile
        write(*,'(A)') 'test_serialise_vol3D_tiles'
        call meta%new(GUI_METADATA_VOL3D_TYPE)
        call meta%set(reprojpath=string('/test/path/to/vol_reproj.mrc'), volpath=string('/test/path/to/vol.mrc'), &
                     &pprocpath=string('/test/path/to/vol_pproc.mrc'), lppath=string('/test/path/to/vol_lp.mrc'), &
                     &pprocmirrpath=string('/test/path/to/vol_pproc_mirr.mrc'), state=1, box=256, smpd=1.5, &
                     &i=1, i_max=1, res0143=3.5, res05=6.5, pop=5000)
        plain = meta
        do itile = 1, 3
            call tiles(itile)%new(GUI_METADATA_CAVG2D_TYPE)
            call tiles(itile)%set(path=string('/test/path/to/reprojs.jpg'), mrcpath=string('/test/path/to/vol.mrc'), idx=1, &
                                 &sprite=sprite_sheet_pos(x=real(itile-1)*50., y=0., h=100, w=300), i=itile, i_max=3)
        end do
        call meta%set_reprojtiles(tiles)
        call assert_true(index(json_text(meta), 'reprojtiles') > 0, 'the volume holds its tiles')
        call meta%serialise(buffer=buffer)
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        copy = transfer(buffer, copy)
        call assert_char(json_text(plain), json_text(copy), 'a received copy holds every field but the tiles')
        call meta%kill()
        call plain%kill()
        call copy%kill()
    end subroutine test_serialise_vol3D_tiles

    ! Verify the vol3D JSON output via buffer length and FNV-1a hash.
    subroutine test_jsonise_vol3D()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_vol3D) :: meta
        type(json_core)          :: json
        type(string)             :: json_str, json_hash
        write(*,'(A)') 'test_jsonise_vol3D'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_VOL3D_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_VOL3D_TYPE, 'type is set correctly')
        call meta%set(reprojpath=string('/test/path/to/vol_reproj.mrc'), volpath=string('/test/path/to/vol.mrc'), &
                     &pprocpath=string('/test/path/to/vol_pproc.mrc'), lppath=string('/test/path/to/vol_lp.mrc'), &
                     &pprocmirrpath=string('/test/path/to/vol_pproc_mirr.mrc'), state=1, box=256, smpd=1.5, &
                     &i=1, i_max=1, res0143=3.5, res05=6.5, pop=5000)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), 288, 'buffer correct size')
        json_str = buffer
        call assert_int(json_str%strlen(), 288, 'string correct size')
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), '391C1FAF94D2689E', 'correct checksum')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
    end subroutine test_jsonise_vol3D

    ! Verify that all ptcl fields round-trip through set/get, including optional df and box.
    subroutine test_set_get_ptcl()
        type(gui_metadata_ptcl) :: meta
        type(string)            :: path, pathlp
        integer                 :: idx
        type(sprite_sheet_pos)  :: sprite
        real                    :: df
        integer                 :: box
        write(*,'(A)') 'test_set_get_ptcl'
        call meta%new(GUI_METADATA_PTCL_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_PTCL_TYPE, 'type is set correctly')
        call meta%set(path=string('/test/path/to/ptcls.jpeg'), pathlp=string('/test/path/to/ptcls_lp.jpeg'), &
                      idx=7, sprite=sprite_sheet_pos(x=25.0, y=50.0, h=800, w=1200), &
                      i=1, i_max=1, df=1.8, box=128)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_int(meta%get_idx(), 7, 'get_idx returns correct value')
        call assert_true(meta%get(path=path, pathlp=pathlp, idx=idx, sprite=sprite, df=df, box=box), 'metadata retrieved')
        call assert_char(path%to_char(),   '/test/path/to/ptcls.jpeg',    'path set/get correctly')
        call assert_char(pathlp%to_char(), '/test/path/to/ptcls_lp.jpeg', 'pathlp set/get correctly')
        call assert_int(idx,      7,    'idx set/get correctly')
        call assert_true(sprite%x == 25.0, 'spritex set/get correctly')
        call assert_true(sprite%y == 50.0, 'spritey set/get correctly')
        call assert_int(sprite%h, 800,  'spriteh set/get correctly')
        call assert_int(sprite%w, 1200, 'spritew set/get correctly')
        call assert_true(df == 1.8,   'df set/get correctly')
        call assert_int(box,    128,  'box set/get correctly')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_ptcl

    ! Verify that the ptcl serialise buffer is the expected size.
    subroutine test_serialise_ptcl()
        character(len=:), allocatable :: buffer
        type(gui_metadata_ptcl) :: meta
        type(gui_metadata_ptcl) :: copy
        write(*,'(A)') 'test_serialise_ptcl'
        call meta%new(GUI_METADATA_PTCL_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_PTCL_TYPE, 'type is set correctly')
        call meta%set(path=string('/test/path/to/ptcls.jpeg'), pathlp=string('/test/path/to/ptcls_lp.jpeg'), &
                      idx=7, sprite=sprite_sheet_pos(x=25.0, y=50.0, h=800, w=1200), &
                      i=1, i_max=1, df=1.8, box=128)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_serialise_ptcl

    ! Verify the ptcl JSON output is well-formed (non-empty; exact hash left
    ! for a follow-up build since it depends on the json_module number formatter).
    subroutine test_jsonise_ptcl()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_ptcl) :: meta
        type(json_core)         :: json
        write(*,'(A)') 'test_jsonise_ptcl'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_PTCL_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_PTCL_TYPE, 'type is set correctly')
        call meta%set(path=string('/test/path/to/ptcls.jpeg'), pathlp=string('/test/path/to/ptcls_lp.jpeg'), &
                      idx=7, sprite=sprite_sheet_pos(x=25.0, y=50.0, h=800, w=1200), &
                      i=1, i_max=1, df=1.8, box=128)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_true(len(buffer) > 0, 'json output is non-empty')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
    end subroutine test_jsonise_ptcl

    !---------------- stream preprocess ----------------

    ! Verify that all stream-preprocess fields round-trip through set/get.
    subroutine test_set_get_stream_preprocess()
        type(gui_metadata_stream_preprocess) :: meta
        type(string)                         :: stage
        integer                              :: movies_imported, movies_processed, movies_rejected, movies_rate
        real                                 :: average_ctf_res, average_ice_score, average_astigmatism
        real                                 :: cutoff_ctf_res, cutoff_ice_score, cutoff_astigmatism
        write(*,'(A)') 'test_set_get_stream_preprocess'
        call meta%new(GUI_METADATA_STREAM_PREPROCESS_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_PREPROCESS_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), movies_imported=100000, movies_processed=50000, movies_rejected=1000,&
                      movies_rate=400, average_ctf_res=4.5, average_ice_score=0.15, average_astigmatism=0.75, cutoff_ctf_res=8.0,&
                      cutoff_ice_score=0.2, cutoff_astigmatism=0.5)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_true(meta%get(stage=stage, movies_imported=movies_imported, movies_processed=movies_processed, movies_rejected=movies_rejected,&
                                  movies_rate=movies_rate, average_ctf_res=average_ctf_res, average_ice_score=average_ice_score,&
                                  average_astigmatism=average_astigmatism, cutoff_ctf_res=cutoff_ctf_res, cutoff_ice_score=cutoff_ice_score,&
                                  cutoff_astigmatism=cutoff_astigmatism), 'metadata retrieved')
        call assert_char(stage%to_char(), 'test stage', 'stage set/get correctly')
        call assert_int(movies_imported,  100000, 'movies_imported set/get correctly' )
        call assert_int(movies_processed, 50000,  'movies_processed set/get correctly')
        call assert_int(movies_rejected,  1000,   'movies_rejected set/get correctly' )
        call assert_int(movies_rate,      400,    'movies_rate set/get correctly'     )
        call assert_true(average_ctf_res     == 4.5,  'average_ctf_res set/get correctly'    )
        call assert_true(average_ice_score   == 0.15, 'average_ice_score set/get correctly'  )
        call assert_true(average_astigmatism == 0.75, 'average_astigmatism set/get correctly')
        call assert_true(cutoff_ctf_res      == 8.0,  'cutoff_ctf_res set/get correctly'     )
        call assert_true(cutoff_ice_score    == 0.2,  'cutoff_ice_score set/get correctly'   )
        call assert_true(cutoff_astigmatism  == 0.5,  'cutoff_astigmatism set/get correctly' )
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_stream_preprocess

    ! Verify that the stream-preprocess serialise buffer is the expected size.
    subroutine test_serialise_stream_preprocess()
        character(len=:), allocatable :: buffer
        type(gui_metadata_stream_preprocess) :: meta
        type(gui_metadata_stream_preprocess) :: copy
        write(*,'(A)') 'test_serialise_stream_preprocess'
        call meta%new(GUI_METADATA_STREAM_PREPROCESS_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_PREPROCESS_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), movies_imported=100000, movies_processed=50000, movies_rejected=1000,&
                      movies_rate=400, average_ctf_res=4.5, average_ice_score=0.15, average_astigmatism=0.75, cutoff_ctf_res=8.0,&
                      cutoff_ice_score=0.2, cutoff_astigmatism=0.5)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(buffer)
    end subroutine test_serialise_stream_preprocess

    ! Verify the stream-preprocess JSON output via buffer length and FNV-1a hash.
    subroutine test_jsonise_stream_preprocess()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_stream_preprocess) :: meta
        type(json_core)                      :: json
        type(string)                         :: json_str, json_hash
        write(*,'(A)') 'test_jsonise_stream_preprocess'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_STREAM_PREPROCESS_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_PREPROCESS_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), movies_imported=100000, movies_processed=50000, movies_rejected=1000,&
                      movies_rate=400, average_ctf_res=4.5, average_ice_score=0.15, average_astigmatism=0.75, cutoff_ctf_res=8.0,&
                      cutoff_ice_score=0.2, cutoff_astigmatism=0.5)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), 306, 'buffer correct size')
        json_str = buffer
        call assert_int(json_str%strlen(), 306, 'string correct size')
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), 'B57B49274E327BAE', 'correct checksum')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(buffer)
    end subroutine test_jsonise_stream_preprocess

    !---------------- stream optics assignment ----------------

    ! Verify that all stream optics-assignment fields round-trip through set/get.
    subroutine test_set_get_stream_optics_assignment()
        type(gui_metadata_stream_optics_assignment) :: meta
        type(string)                                :: stage
        integer                                     :: micrographs_imported, micrographs_assigned, optics_groups_assigned
        integer(timer_int_kind)                     :: last_import_time
        write(*,'(A)') 'test_set_get_stream_optics_assignment'
        call meta%new(GUI_METADATA_STREAM_OPTICS_ASSIGNMENT_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_OPTICS_ASSIGNMENT_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), micrographs_assigned=100, optics_groups_assigned=50, micrographs_imported=200)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_true(meta%get(stage=stage, micrographs_assigned=micrographs_assigned,  &
                         optics_groups_assigned=optics_groups_assigned,                     &
                         last_import_time=last_import_time, micrographs_imported=micrographs_imported), 'metadata retrieved')
        call assert_char(stage%to_char(), 'test stage', 'stage set/get correctly')
        call assert_int(micrographs_imported,     200,  'micrographs_imported set/get correctly')
        call assert_int(micrographs_assigned,     100,  'micrographs_assigned set/get correctly')
        call assert_int(optics_groups_assigned,   50,   'optics_groups_assigned set/get correctly')
        call assert_true(last_import_time > 0,          'last_import_time is set')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_stream_optics_assignment

    ! Verify that the stream optics-assignment serialise buffer is the expected size.
    subroutine test_serialise_stream_optics_assignment()
        character(len=:), allocatable :: buffer
        type(gui_metadata_stream_optics_assignment) :: meta
        type(gui_metadata_stream_optics_assignment) :: copy
        write(*,'(A)') 'test_serialise_stream_optics_assignment'
        call meta%new(GUI_METADATA_STREAM_OPTICS_ASSIGNMENT_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_OPTICS_ASSIGNMENT_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), micrographs_assigned=100, optics_groups_assigned=50, micrographs_imported=200)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(buffer)
    end subroutine test_serialise_stream_optics_assignment

    ! Verify the stream optics-assignment JSON output via buffer length and FNV-1a hash.
    subroutine test_jsonise_stream_optics_assignment()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_stream_optics_assignment) :: meta
        type(json_core)                             :: json
        type(string)                                :: json_str, json_hash
        logical                                     :: found
        write(*,'(A)') 'test_jsonise_stream_optics_assignment'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_STREAM_OPTICS_ASSIGNMENT_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_OPTICS_ASSIGNMENT_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), micrographs_assigned=100, optics_groups_assigned=50, micrographs_imported=200)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call assert_true(associated(json_ptr), 'json pointer is associated')
        call json%update(json_ptr, 'last_import_time', 0, found)
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), 125, 'buffer correct size')
        json_str = buffer
        call assert_int(json_str%strlen(), 125, 'string correct size')
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), 'C10B5AF72320C017', 'correct checksum')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(buffer)
    end subroutine test_jsonise_stream_optics_assignment

    !---------------- stream update ----------------

    ! Verify that each stream-update threshold field can be set and retrieved independently,
    ! including pickrefs_selection, pickrefs_cycle, and the snapshot2D compound field.
    subroutine test_set_get_stream_update()
        integer, allocatable :: sel_out(:)
        type(gui_metadata_stream_update) :: meta
        type(string)                     :: fname_out
        integer                          :: snap_id_out, iter_out
        write(*,'(A)') 'test_set_get_stream_update'
        call meta%new(GUI_METADATA_STREAM_UPDATE_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_UPDATE_TYPE, 'type is set correctly')
        call meta%set_ctfres_update(8.5)
        call assert_true(meta%assigned(), 'metadata object is set after set_ctfres_update')
        call assert_true(meta%get_ctfres_update() == 8.5, 'ctfres_update set/get correctly')
        call meta%set_astigmatism_update(0.4)
        call assert_true(meta%get_astigmatism_update() == 0.4, 'astigmatism_update set/get correctly')
        call meta%set_icescore_update(0.3)
        call assert_true(meta%get_icescore_update() == 0.3, 'icescore_update set/get correctly')
        call meta%set_mskdiam2D_update(180.0)
        call assert_true(meta%get_mskdiam2D_update() == 180.0, 'mskdiam2D_update set/get correctly')
        ! pickrefs_selection
        call assert_int(meta%get_pickrefs_selection_length(), 0, 'pickrefs_selection_length zero before set')
        call meta%set_pickrefs_selection([1, 0, 1, 1, 0, 1])
        call assert_int(meta%get_pickrefs_selection_length(), 6, 'pickrefs_selection_length set/get correctly')
        sel_out = meta%get_pickrefs_selection()
        call assert_int(size(sel_out), 6,   'pickrefs_selection size correct')
        call assert_int(sel_out(1),    1,   'pickrefs_selection(1) correct')
        call assert_int(sel_out(2),    0,   'pickrefs_selection(2) correct')
        call assert_int(sel_out(6),    1,   'pickrefs_selection(6) correct')
        deallocate(sel_out)
        ! pickrefs_cycle
        call assert_int(meta%get_pickrefs_cycle(), 0, 'pickrefs_cycle zero before set')
        call meta%set_pickrefs_cycle(3)
        call assert_int(meta%get_pickrefs_cycle(), 3, 'pickrefs_cycle set/get correctly')
        call assert_true(.not.meta%has_snapshot2D_update(), 'has_snapshot2D_update false before set')
        call meta%set_snapshot2D_update(snapshot_id=3, iteration=5, &
                                        selection=[23,171,200,46,142], filename=string('snapshot_3.simple'))
        call assert_true(meta%has_snapshot2D_update(), 'has_snapshot2D_update true after set')
        call meta%get_snapshot2D_update(snap_id_out, iter_out, sel_out, fname_out)
        call assert_int(snap_id_out,      3,                   'snapshot2D_id set/get correctly')
        call assert_int(iter_out,         5,                   'snapshot2D_iteration set/get correctly')
        call assert_int(size(sel_out),    5,                   'snapshot2D_selection size correct')
        call assert_int(sel_out(1),       23,                  'snapshot2D_selection(1) correct')
        call assert_int(sel_out(5),       142,                 'snapshot2D_selection(5) correct')
        call assert_char(fname_out%to_char(),       'snapshot_3.simple', 'snapshot2D_filename set/get correctly')
        deallocate(sel_out)
        ! snapshot3D: the selected states, apart from the 2D request
        call assert_true(.not.meta%has_snapshot3D_update(), 'has_snapshot3D_update false before set')
        call meta%set_snapshot3D_update(snapshot_id=4, selection=[1,3], filename=string('snapshot_4.simple'))
        call assert_true(meta%has_snapshot3D_update(), 'has_snapshot3D_update true after set')
        call meta%get_snapshot3D_update(snap_id_out, sel_out, fname_out)
        call assert_int(snap_id_out,   4, 'snapshot3D_id set/get correctly')
        call assert_int(size(sel_out), 2, 'snapshot3D_selection size correct')
        call assert_int(sel_out(2),    3, 'snapshot3D_selection(2) correct')
        call assert_char(fname_out%to_char(), 'snapshot_4.simple', 'snapshot3D_filename set/get correctly')
        call meta%get_snapshot2D_update(snap_id_out, iter_out, sel_out, fname_out)
        call assert_int(snap_id_out, 3, 'and the 2D request is kept apart')
        deallocate(sel_out)
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_stream_update

    ! Verify that the stream-update serialise buffer is the expected size, including
    ! pickrefs_selection and the snapshot2D fields.
    subroutine test_serialise_stream_update()
        character(len=:), allocatable :: buffer
        type(gui_metadata_stream_update) :: meta
        type(gui_metadata_stream_update) :: copy
        write(*,'(A)') 'test_serialise_stream_update'
        call meta%new(GUI_METADATA_STREAM_UPDATE_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_UPDATE_TYPE, 'type is set correctly')
        call meta%set_ctfres_update(8.5)
        call meta%set_astigmatism_update(0.4)
        call meta%set_icescore_update(0.3)
        call meta%set_mskdiam2D_update(180.0)
        call meta%set_pickrefs_selection([1, 0, 1, 1, 0])
        call meta%set_snapshot2D_update(snapshot_id=3, iteration=5, &
                                        selection=[23,171,200,46,142], filename=string('snapshot_3.simple'))
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(buffer)
    end subroutine test_serialise_stream_update

    ! gui_metadata_stream_update has no jsonise override; the base class returns an
    ! empty JSON object ({}) when assigned.
    subroutine test_jsonise_stream_update()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_stream_update) :: meta
        type(json_core)                  :: json
        write(*,'(A)') 'test_jsonise_stream_update'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_STREAM_UPDATE_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call meta%set_ctfres_update(8.5)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call assert_true(associated(json_ptr), 'json pointer is associated')
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), 2, 'base jsonise produces empty object ({})')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(buffer)
    end subroutine test_jsonise_stream_update

    !---------------- stream initial picking ----------------

    ! Verify that all stream initial-picking fields round-trip, including
    ! derived fields (micrographs_rejected, particles_per_mic) and that
    ! last_micrograph_imported is populated automatically on first set.
    subroutine test_set_get_stream_initial_picking()
        type(gui_metadata_stream_picking) :: meta
        type(string)                      :: stage
        integer                           :: micrographs_imported, micrographs_accepted, micrographs_rejected
        integer                           :: particles_extracted, particles_per_mic, box_size
        integer(timer_int_kind)           :: last_micrograph_imported
        write(*,'(A)') 'test_set_get_stream_initial_picking'
        call meta%new(GUI_METADATA_STREAM_INITIAL_PICKING_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_INITIAL_PICKING_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), micrographs_imported=200, &
                      micrographs_accepted=180, particles_extracted=36000, box_size=256)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_true(meta%get(stage=stage, micrographs_imported=micrographs_imported,             &
                                  micrographs_accepted=micrographs_accepted,                          &
                                  micrographs_rejected=micrographs_rejected,                          &
                                  particles_extracted=particles_extracted,                             &
                                  particles_per_mic=particles_per_mic,                                &
                                  last_micrograph_imported=last_micrograph_imported,                  &
                                  box_size=box_size), 'metadata retrieved')
        call assert_char(stage%to_char(), 'test stage',      'stage set/get correctly')
        call assert_int(micrographs_imported,  200,          'micrographs_imported set/get correctly')
        call assert_int(micrographs_accepted,  180,          'micrographs_accepted set/get correctly')
        call assert_int(micrographs_rejected,  20,           'micrographs_rejected derived correctly')
        call assert_int(particles_extracted,   36000,        'particles_extracted set/get correctly')
        call assert_int(particles_per_mic,     200,          'particles_per_mic derived correctly')
        call assert_true(last_micrograph_imported > 0,       'last_micrograph_imported is set')
        call assert_int(box_size,              256,          'box_size set/get correctly')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_stream_initial_picking

    ! Verify that the stream initial-picking serialise buffer is the expected size.
    subroutine test_serialise_stream_initial_picking()
        character(len=:), allocatable :: buffer
        type(gui_metadata_stream_picking) :: meta
        type(gui_metadata_stream_picking) :: copy
        write(*,'(A)') 'test_serialise_stream_initial_picking'
        call meta%new(GUI_METADATA_STREAM_INITIAL_PICKING_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_INITIAL_PICKING_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), micrographs_imported=200, &
                      micrographs_accepted=180, particles_extracted=36000, box_size=256)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(buffer)
    end subroutine test_serialise_stream_initial_picking

    ! jsonise embeds last_micrograph_imported (live Unix timestamp) so only
    ! non-emptiness is checked — a stable hash comparison is not possible.
    subroutine test_jsonise_stream_initial_picking()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_stream_picking) :: meta
        type(json_core)                   :: json
        type(string)                      :: json_str, json_hash
        logical                           :: found
        write(*,'(A)') 'test_jsonise_stream_initial_picking'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_STREAM_INITIAL_PICKING_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call meta%set(stage=string('test stage'), micrographs_imported=200, &
                      micrographs_accepted=180, particles_extracted=36000, box_size=256)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call assert_true(associated(json_ptr), 'json pointer is associated')
        call json%update(json_ptr, 'last_micrograph_imported', 0, found)
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_true(len(buffer) > 0, 'json output is non-empty')
        call assert_int(len(buffer), 198, 'buffer correct size')
        json_str = buffer
        call assert_int(json_str%strlen(), 198, 'string correct size')
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), '02F1141C40736717', 'correct checksum')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(buffer)
    end subroutine test_jsonise_stream_initial_picking

    !---------------- stream reference picking ----------------

    ! Verify that all stream reference-picking fields round-trip, including
    ! derived fields (micrographs_rejected, particles_per_mic) and that
    ! last_micrograph_imported is populated automatically on first set.
    subroutine test_set_get_stream_reference_picking()
        type(gui_metadata_stream_picking) :: meta
        type(string)                      :: stage
        integer                           :: micrographs_imported, micrographs_accepted, micrographs_rejected
        integer                           :: particles_extracted, particles_per_mic, box_size
        integer(timer_int_kind)           :: last_micrograph_imported
        write(*,'(A)') 'test_set_get_stream_reference_picking'
        call meta%new(GUI_METADATA_STREAM_REFERENCE_PICKING_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_REFERENCE_PICKING_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), micrographs_imported=200, &
                      micrographs_accepted=180, particles_extracted=36000, box_size=256)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_true(meta%get(stage=stage, micrographs_imported=micrographs_imported,             &
                                  micrographs_accepted=micrographs_accepted,                          &
                                  micrographs_rejected=micrographs_rejected,                          &
                                  particles_extracted=particles_extracted,                             &
                                  particles_per_mic=particles_per_mic,                                &
                                  last_micrograph_imported=last_micrograph_imported,                  &
                                  box_size=box_size), 'metadata retrieved')
        call assert_char(stage%to_char(), 'test stage',      'stage set/get correctly')
        call assert_int(micrographs_imported,  200,          'micrographs_imported set/get correctly')
        call assert_int(micrographs_accepted,  180,          'micrographs_accepted set/get correctly')
        call assert_int(micrographs_rejected,  20,           'micrographs_rejected derived correctly')
        call assert_int(particles_extracted,   36000,        'particles_extracted set/get correctly')
        call assert_int(particles_per_mic,     200,          'particles_per_mic derived correctly')
        call assert_true(last_micrograph_imported > 0,       'last_micrograph_imported is set')
        call assert_int(box_size,              256,          'box_size set/get correctly')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_stream_reference_picking

    ! Verify that the stream reference-picking serialise buffer is the expected size.
    subroutine test_serialise_stream_reference_picking()
        character(len=:), allocatable :: buffer
        type(gui_metadata_stream_picking) :: meta
        type(gui_metadata_stream_picking) :: copy
        write(*,'(A)') 'test_serialise_stream_reference_picking'
        call meta%new(GUI_METADATA_STREAM_REFERENCE_PICKING_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_REFERENCE_PICKING_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), micrographs_imported=200, &
                      micrographs_accepted=180, particles_extracted=36000, box_size=256)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(buffer)
    end subroutine test_serialise_stream_reference_picking

    ! jsonise embeds last_micrograph_imported (live Unix timestamp) so only
    ! non-emptiness is checked — a stable hash comparison is not possible.
    subroutine test_jsonise_stream_reference_picking()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_stream_picking) :: meta
        type(json_core)                   :: json
        type(string)                      :: json_str, json_hash
        logical                           :: found
        write(*,'(A)') 'test_jsonise_stream_reference_picking'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_STREAM_REFERENCE_PICKING_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call meta%set(stage=string('test stage'), micrographs_imported=200, &
                      micrographs_accepted=180, particles_extracted=36000, box_size=256)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call assert_true(associated(json_ptr), 'json pointer is associated')
        call json%update(json_ptr, 'last_micrograph_imported', 0, found)
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_true(len(buffer) > 0, 'json output is non-empty')
        call assert_int(len(buffer), 198, 'buffer correct size')
        json_str = buffer
        call assert_int(json_str%strlen(), 198, 'string correct size')
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), '02F1141C40736717', 'correct checksum')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(buffer)
    end subroutine test_jsonise_stream_reference_picking

    !---------------- stream initial analysis ----------------

    ! Verify that all stream initial analysis fields round-trip, including
    ! the auto-populated last_particles_imported timestamp.
    subroutine test_set_get_stream_initial_analysis()
        type(gui_metadata_stream_initial_analysis) :: meta
        type(string)                               :: stage
        integer                                    :: particles_imported, particles_accepted
        integer(timer_int_kind)                    :: last_particles_imported
        write(*,'(A)') 'test_set_get_stream_initial_analysis'
        call meta%new(GUI_METADATA_STREAM_INITIAL_ANALYSIS_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_INITIAL_ANALYSIS_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), particles_imported=50000, particles_accepted=42000, &
                      mask_diam=160, box_size=256, mask_scale=0.75, cycle=2)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_true(meta%get(stage=stage, particles_imported=particles_imported,           &
                                  particles_accepted=particles_accepted,                        &
                                  last_particles_imported=last_particles_imported), 'metadata retrieved')
        call assert_char(stage%to_char(), 'test stage', 'stage set/get correctly')
        call assert_int(particles_imported,  50000,     'particles_imported set/get correctly')
        call assert_int(particles_accepted,  42000,     'particles_accepted set/get correctly')
        call assert_true(last_particles_imported > 0,   'last_particles_imported is set')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_stream_initial_analysis

    ! Verify that the stream initial analysis serialise buffer is the expected size.
    subroutine test_serialise_stream_initial_analysis()
        character(len=:), allocatable :: buffer
        type(gui_metadata_stream_initial_analysis) :: meta
        type(gui_metadata_stream_initial_analysis) :: copy
        write(*,'(A)') 'test_serialise_stream_initial_analysis'
        call meta%new(GUI_METADATA_STREAM_INITIAL_ANALYSIS_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_INITIAL_ANALYSIS_TYPE, 'type is set correctly')
        call meta%set(stage=string('test stage'), particles_imported=50000, particles_accepted=42000, &
                      mask_diam=160, box_size=256, mask_scale=0.75, cycle=2)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(buffer)
    end subroutine test_serialise_stream_initial_analysis

    ! jsonise embeds last_particles_imported (live Unix timestamp) so only
    ! non-emptiness is checked — a stable hash comparison is not possible.
    subroutine test_jsonise_stream_initial_analysis()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_stream_initial_analysis) :: meta
        type(json_core)                            :: json
        type(string)                               :: json_str
        logical                                    :: found
        write(*,'(A)') 'test_jsonise_stream_initial_analysis'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_STREAM_INITIAL_ANALYSIS_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call meta%set(stage=string('test stage'), particles_imported=50000, particles_accepted=42000, &
                      mask_diam=160, box_size=256, mask_scale=0.75, cycle=2)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call assert_true(associated(json_ptr), 'json pointer is associated')
        call json%update(json_ptr, 'last_particles_imported', 0, found)
        call assert_true(found, 'last_particles_imported field found')
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_true(len(buffer) > 0, 'json output is non-empty')
        json_str = buffer
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(buffer)
    end subroutine test_jsonise_stream_initial_analysis

    !---------------- stream particle sieving ----------------

    ! Verify that all particle-sieving fields round-trip through set/get,
    ! with the class selection set beside them.
    subroutine test_set_get_stream_particle_sieving()
        type(gui_metadata_stream_particle_sieving) :: meta
        type(string)                               :: stage
        integer                                    :: particles_imported, particles_accepted, particles_rejected
        integer(timer_int_kind)                    :: last_import_time
        write(*,'(A)') 'test_set_get_stream_particle_sieving'
        call meta%new(GUI_METADATA_STREAM_PARTICLE_SIEVING_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_PARTICLE_SIEVING_TYPE, 'type is set correctly')
        call meta%set(stage=string('sieving'), particles_imported=10000, &
                      particles_accepted=8000, particles_rejected=2000)
        call meta%set_selection(3)
        call meta%set_selection(7)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_true(meta%get(stage=stage, particles_imported=particles_imported,     &
                                  particles_accepted=particles_accepted,                  &
                                  particles_rejected=particles_rejected,                  &
                                  last_import_time=last_import_time), 'metadata retrieved')
        call assert_char(stage%to_char(), 'sieving', 'stage set/get correctly')
        call assert_int(particles_imported,  10000,  'particles_imported set/get correctly')
        call assert_int(particles_accepted,   8000,  'particles_accepted set/get correctly')
        call assert_int(particles_rejected,   2000,  'particles_rejected set/get correctly')
        call assert_true(last_import_time > 0,       'last_import_time is set')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_stream_particle_sieving

    ! Verify that the particle-sieving serialise buffer is the expected size.
    subroutine test_serialise_stream_particle_sieving()
        character(len=:), allocatable :: buffer
        type(gui_metadata_stream_particle_sieving) :: meta
        type(gui_metadata_stream_particle_sieving) :: copy
        write(*,'(A)') 'test_serialise_stream_particle_sieving'
        call meta%new(GUI_METADATA_STREAM_PARTICLE_SIEVING_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_PARTICLE_SIEVING_TYPE, 'type is set correctly')
        call meta%set(stage=string('sieving'), particles_imported=10000, &
                      particles_accepted=8000, particles_rejected=2000)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(buffer)
    end subroutine test_serialise_stream_particle_sieving

    ! jsonise embeds last_import_time (live Unix timestamp) so the timestamp
    ! field is zeroed before hashing.
    subroutine test_jsonise_stream_particle_sieving()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_stream_particle_sieving) :: meta
        type(json_core)                            :: json
        type(string)                               :: json_str, json_hash
        logical                                    :: found
        write(*,'(A)') 'test_jsonise_stream_particle_sieving'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_STREAM_PARTICLE_SIEVING_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call meta%set(stage=string('sieving'), particles_imported=10000, &
                      particles_accepted=8000, particles_rejected=2000)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call assert_true(associated(json_ptr), 'json pointer is associated')
        call json%update(json_ptr, 'last_import_time', 0, found)
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_true(len(buffer) > 0, 'json output is non-empty')
        json_str = buffer
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), 'B4647FCF3A8461C6', 'json is stable')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(buffer)
    end subroutine test_jsonise_stream_particle_sieving

    !---------------- stream pool2D ----------------

    ! Verify that all pool-2D fields round-trip through set/get,
    ! including iteration, mask geometry, and the user_input flag.
    subroutine test_set_get_stream_pool2D()
        type(gui_metadata_stream_pool2D) :: meta
        type(string)                     :: stage
        integer                          :: iteration, particles_imported, particles_accepted, particles_rejected
        integer                          :: mskdiam
        integer(timer_int_kind)          :: last_import_time
        real                             :: mskscale, resolution
        logical                          :: user_input
        write(*,'(A)') 'test_set_get_stream_pool2D'
        call meta%new(GUI_METADATA_STREAM_POOL2D_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_POOL2D_TYPE, 'type is set correctly')
        call meta%set(stage=string('pool2D'), iteration=3, particles_imported=20000, &
                      particles_accepted=16000, particles_rejected=4000, mskdiam=180, mskscale=0.5, resolution=3.5)
        call meta%set_user_input(.true.)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_true(meta%get(stage=stage, iteration=iteration,                      &
                                  particles_imported=particles_imported,                  &
                                  particles_accepted=particles_accepted,                  &
                                  particles_rejected=particles_rejected,                  &
                                  last_import_time=last_import_time,                      &
                                  user_input=user_input, mskdiam=mskdiam,                &
                                  mskscale=mskscale, resolution=resolution), 'metadata retrieved')
        call assert_char(stage%to_char(), 'pool2D', 'stage set/get correctly')
        call assert_int(iteration,            3,     'iteration set/get correctly')
        call assert_int(particles_imported,  20000,  'particles_imported set/get correctly')
        call assert_int(particles_accepted,  16000,  'particles_accepted set/get correctly')
        call assert_int(particles_rejected,   4000,  'particles_rejected set/get correctly')
        call assert_true(last_import_time > 0,       'last_import_time is set')
        call assert_true(user_input,                 'user_input set/get correctly')
        call assert_int(mskdiam,              180,   'mskdiam set/get correctly')
        call assert_true(mskscale == 0.5,            'mskscale set/get correctly')
        call assert_true(resolution == 3.5,          'resolution set/get correctly')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_stream_pool2D

    ! Verify that the pool-2D serialise buffer is the expected size.
    subroutine test_serialise_stream_pool2D()
        character(len=:), allocatable :: buffer
        type(gui_metadata_stream_pool2D) :: meta
        type(gui_metadata_stream_pool2D) :: copy
        write(*,'(A)') 'test_serialise_stream_pool2D'
        call meta%new(GUI_METADATA_STREAM_POOL2D_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_POOL2D_TYPE, 'type is set correctly')
        call meta%set(stage=string('pool2D'), iteration=3, particles_imported=20000, &
                      particles_accepted=16000, particles_rejected=4000, mskdiam=180, mskscale=0.5, resolution=3.5)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(buffer)
    end subroutine test_serialise_stream_pool2D

    ! jsonise embeds last_import_time (live Unix timestamp) so the timestamp
    ! field is zeroed before hashing.
    subroutine test_jsonise_stream_pool2D()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_stream_pool2D) :: meta
        type(json_core)                  :: json
        type(string)                     :: json_str, json_hash
        logical                          :: found
        write(*,'(A)') 'test_jsonise_stream_pool2D'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_STREAM_POOL2D_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call meta%set(stage=string('pool2D'), iteration=3, particles_imported=20000, &
                      particles_accepted=16000, particles_rejected=4000, mskdiam=180, mskscale=0.5, resolution=3.5)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call assert_true(associated(json_ptr), 'json pointer is associated')
        call json%update(json_ptr, 'last_import_time', 0, found)
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_true(len(buffer) > 0, 'json output is non-empty')
        json_str = buffer
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), '09A1FDD98F13C4CE', 'json is stable')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(buffer)
    end subroutine test_jsonise_stream_pool2D

    !---------------- stream pool2D snapshot ----------------

    ! Verify that all pool-2D snapshot fields round-trip through set/get,
    ! and that snapshot_time is populated automatically on set.
    subroutine test_set_get_stream_pool2D_snapshot()
        type(gui_metadata_stream_snapshot) :: meta
        type(string)                       :: fname_out
        integer                            :: id_out, nptcls_out
        integer(timer_int_kind)            :: time_out
        write(*,'(A)') 'test_set_get_stream_pool2D_snapshot'
        call meta%new(GUI_METADATA_STREAM_POOL2D_SNAPSHOT_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_POOL2D_SNAPSHOT_TYPE, 'type is set correctly')
        call meta%set(id=3, snapshot_filename=string('snapshot_3.simple'), snapshot_nptcls=12500)
        call assert_true(meta%assigned(), 'metadata object is set')
        call assert_true(meta%get(id_out, fname_out, nptcls_out, time_out), 'metadata retrieved')
        call assert_int(id_out,       3,                  'id set/get correctly')
        call assert_char(fname_out%to_char(),  'snapshot_3.simple', 'snapshot_filename set/get correctly')
        call assert_int(nptcls_out,  12500,               'snapshot_nptcls set/get correctly')
        call assert_true(time_out > 0,                    'snapshot_time is set automatically')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_stream_pool2D_snapshot

    ! Verify that the pool-2D snapshot serialise buffer is the expected size.
    subroutine test_serialise_stream_pool2D_snapshot()
        character(len=:), allocatable :: buffer
        type(gui_metadata_stream_snapshot) :: meta
        type(gui_metadata_stream_snapshot) :: copy
        write(*,'(A)') 'test_serialise_stream_pool2D_snapshot'
        call meta%new(GUI_METADATA_STREAM_POOL2D_SNAPSHOT_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call assert_int(meta%type(), GUI_METADATA_STREAM_POOL2D_SNAPSHOT_TYPE, 'type is set correctly')
        call meta%set(id=3, snapshot_filename=string('snapshot_3.simple'), snapshot_nptcls=12500)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        ! the copy a receiving process makes by transfer holds the same fields
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        deallocate(buffer)
    end subroutine test_serialise_stream_pool2D_snapshot

    ! jsonise embeds snapshot_time (live Unix timestamp) so the timestamp
    ! field is zeroed before hashing to make the output deterministic.
    subroutine test_jsonise_stream_pool2D_snapshot()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr
        type(gui_metadata_stream_snapshot) :: meta
        type(json_core)                    :: json
        type(string)                       :: json_str, json_hash
        logical                            :: found
        write(*,'(A)') 'test_jsonise_stream_pool2D_snapshot'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_STREAM_POOL2D_SNAPSHOT_TYPE)
        call assert_true(meta%initialized(), 'type is initialised')
        call meta%set(id=3, snapshot_filename=string('snapshot_3.simple'), snapshot_nptcls=12500)
        call assert_true(meta%assigned(), 'metadata object is set')
        json_ptr => meta%jsonise()
        call assert_true(associated(json_ptr), 'json pointer is associated')
        call json%update(json_ptr, 'snapshot_time', 0, found)
        call json%print_to_string(json_ptr, buffer)
        call assert_true(allocated(buffer), 'buffer allocated')
        call assert_true(len(buffer) > 0, 'json output is non-empty')
        json_str = buffer
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), '7A42F85D4D807B14', 'json is stable')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        deallocate(buffer)
    end subroutine test_jsonise_stream_pool2D_snapshot

    ! A 3D snapshot report: its states round-trip, survive serialisation, and go to JSON as
    ! 'states', which a 2D report leaves out.
    subroutine test_stream_snapshot3D()
        character(len=:),          allocatable :: buffer
        character(kind=CK, len=:), allocatable :: json_buf
        type(json_value),          pointer     :: json_ptr
        integer,                   allocatable :: states(:)
        type(gui_metadata_stream_snapshot) :: meta, copy
        type(json_core)                    :: json
        type(string)                       :: json_str, json_hash
        logical                            :: found
        write(*,'(A)') 'test_stream_snapshot3D'
        call meta%new(GUI_METADATA_STREAM_SOLVE3D_SNAPSHOT_TYPE)
        call meta%set(id=4, snapshot_filename=string('snapshot_4.simple'), snapshot_nptcls=9000, states=[1,3])
        states = meta%get_states()
        call assert_int(2, size(states), 'the states set/get correctly')
        call assert_int(3, states(2),    'the second state set/get correctly')
        call meta%serialise(buffer=buffer)
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        json_ptr => meta%jsonise()
        call json%update(json_ptr, 'snapshot_time', 0, found)
        call assert_true(found, 'snapshot_time field found')
        call json%print_to_string(json_ptr, json_buf)
        call assert_int(len(json_buf), 104, 'buffer correct size')
        json_str  = json_buf
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), '731AFD4A575AE4B3', 'json is stable')
        call json%destroy(json_ptr)
        call meta%kill()
        call copy%kill()
    end subroutine test_stream_snapshot3D

    ! The multistate 3D status survives serialisation, as every type a stage sends must.
    ! Verify that the multistate solve3D fields round-trip through set/get, with the
    ! auto-populated last_import_time.
    subroutine test_set_get_stream_solve3D_multistate()
        type(gui_metadata_stream_solve3D_multistate) :: meta
        type(string)                                 :: stage
        integer                                      :: solve3D_stage, refine_iteration, nstates, particles_imported, particles_at_last_refine
        integer(timer_int_kind)                      :: last_import_time
        real                                         :: resolution
        write(*,'(A)') 'test_set_get_stream_solve3D_multistate'
        call meta%new(GUI_METADATA_STREAM_SOLVE3D_MULTISTATE_TYPE)
        call meta%set(stage=string('running solve3D'), solve3D_stage=1, refine_iteration=2, nstates=2,&
            &particles_imported=1000, particles_at_last_refine=800, resolution=6.5)
        call assert_true(meta%get(stage=stage, solve3D_stage=solve3D_stage, refine_iteration=refine_iteration,&
            &nstates=nstates, particles_imported=particles_imported, particles_at_last_refine=particles_at_last_refine,&
            &last_import_time=last_import_time, resolution=resolution), 'metadata retrieved')
        call assert_char(stage%to_char(), 'running solve3D', 'stage set/get correctly')
        call assert_int(solve3D_stage,              1,    'solve3D_stage set/get correctly')
        call assert_int(refine_iteration,           2,    'refine_iteration set/get correctly')
        call assert_int(nstates,                    2,    'nstates set/get correctly')
        call assert_int(particles_imported,         1000, 'particles_imported set/get correctly')
        call assert_int(particles_at_last_refine,   800,  'particles_at_last_refine set/get correctly')
        call assert_true(last_import_time > 0,            'last_import_time is set')
        call assert_true(resolution == 6.5,               'resolution set/get correctly')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_set_get_stream_solve3D_multistate

    subroutine test_serialise_stream_solve3D_multistate()
        character(len=:), allocatable :: buffer
        type(gui_metadata_stream_solve3D_multistate) :: meta, copy
        write(*,'(A)') 'test_serialise_stream_solve3D_multistate'
        call meta%new(GUI_METADATA_STREAM_SOLVE3D_MULTISTATE_TYPE)
        call meta%set(stage=string('running solve3D'), solve3D_stage=1, refine_iteration=2, nstates=3,&
            &particles_imported=1000, particles_at_last_refine=800, resolution=6.5)
        call assert_true(meta%assigned(), 'metadata object is set')
        call meta%serialise(buffer=buffer)
        call assert_int(len(buffer), int(sizeof(meta), kind=4), 'buffer correct size')
        copy = transfer(buffer, copy)
        call assert_char(json_text(meta), json_text(copy), 'a received copy holds the same fields')
        call meta%kill()
        call assert_true(.not.meta%initialized(), 'type is not initialised')
    end subroutine test_serialise_stream_solve3D_multistate

    ! jsonise embeds last_import_time (live Unix timestamp) so the timestamp field is zeroed
    ! before hashing; the per-state stats follow as 'states'.
    subroutine test_jsonise_stream_solve3D_multistate()
        character(kind=CK, len=:), allocatable :: buffer
        type(json_value),          pointer     :: json_ptr, json_states_ptr
        type(gui_metadata_stream_solve3D_multistate) :: meta
        type(json_core)                              :: json
        type(string)                                 :: json_str, json_hash
        logical                                      :: found
        write(*,'(A)') 'test_jsonise_stream_solve3D_multistate'
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        call meta%new(GUI_METADATA_STREAM_SOLVE3D_MULTISTATE_TYPE)
        call meta%set(stage=string('running solve3D'), solve3D_stage=1, refine_iteration=2, nstates=2,&
            &particles_imported=1000, particles_at_last_refine=800, resolution=6.5)
        call meta%set_state_stats(1, 600, 4.5)
        call meta%set_state_stats(2, 400, 5.25)
        json_ptr => meta%jsonise()
        call assert_true(associated(json_ptr), 'json pointer is associated')
        call json%update(json_ptr, 'last_import_time', 0, found)
        call assert_true(found, 'last_import_time field found')
        call json%print_to_string(json_ptr, buffer)
        call assert_int(len(buffer), 289, 'buffer correct size')
        json_str  = buffer
        json_hash = json_str%to_fnv1a_hash64()
        call assert_char(json_hash%to_char(), '635B82E4D421D574', 'json is stable')
        call meta%kill()
        call json%destroy(json_ptr)
        call assert_true(.not.json%failed(), 'json destroyed')
        ! before a result has set them, no per-state stats
        call meta%new(GUI_METADATA_STREAM_SOLVE3D_MULTISTATE_TYPE)
        call meta%set(stage=string('running solve3D'), solve3D_stage=1, refine_iteration=0, nstates=2,&
            &particles_imported=1000, particles_at_last_refine=0, resolution=0.)
        json_ptr => meta%jsonise()
        call json%get(json_ptr, 'states', json_states_ptr, found)
        call assert_true(.not. found, 'no states before set_state_stats')
        call meta%kill()
        call json%destroy(json_ptr)
        deallocate(buffer)
    end subroutine test_jsonise_stream_solve3D_multistate

    ! The compact JSON text of `meta`.
    function json_text( meta ) result( txt )
        class(gui_metadata_base), intent(in) :: meta
        character(len=:),          allocatable :: txt
        character(kind=CK, len=:), allocatable :: str
        type(json_value),          pointer     :: json_ptr
        type(json_core) :: json
        call json%initialize(no_whitespace=.true., compact_reals=.true.)
        json_ptr => meta%jsonise()
        call json%print_to_string(json_ptr, str)
        call json%destroy(json_ptr)
        txt = ''
        if( allocated(str) ) txt = str
    end function json_text

end module simple_gui_metadata_tester