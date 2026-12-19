!@descr: GUI metadata for the stream pool-2D stage — particle counts, mask geometry, and user-input flag
! Filled by stream p06: all counts are passed in (rejected is not derived); mskdiam is in A and
! mskscale is the box size in A. p06 sets user_input once the pool is past iteration 1.
! set() stamps last_import_time (Unix time) when particles_imported changes.
module simple_gui_metadata_stream_pool2D
use simple_timer,             only: timer_int_kind, simple_gettime
use simple_error,             only: simple_exception
use json_module,              only: json_core, json_value
use simple_defs,              only: STDLEN
use simple_string,            only: string
use simple_gui_metadata_base, only: gui_metadata_base

implicit none

public :: gui_metadata_stream_pool2D
private
#include "simple_local_flags.inc"

type, extends(gui_metadata_base) :: gui_metadata_stream_pool2D
    private
    
    character(len=STDLEN)   :: stage              = 'unknown'
    integer                 :: iteration          = 0       ! current 2-D classification iteration
    integer                 :: particles_imported = 0       ! total particles received from upstream
    integer                 :: particles_accepted = 0       ! particles passing 2-D selection criteria
    integer                 :: particles_rejected = 0       ! rejected pool particles (caller-supplied)
    integer(timer_int_kind) :: last_import_time   = 0       ! Unix timestamp of most recent import event
    integer                 :: mskdiam            = 0
    logical                 :: user_input         = .false. ! .true. once the user has supplied input
    real                    :: mskscale           = 0.0
    real                    :: resolution         = 0.0
  contains
    procedure :: kill    => kill_override
    procedure :: set
    procedure :: set_user_input
    procedure :: get
    procedure :: jsonise => jsonise_override
end type gui_metadata_stream_pool2D

contains

    ! Assign particle counts and masking fields. Updates last_import_time only when the import
    ! count changes.
    subroutine set( self, stage, iteration, particles_imported, particles_accepted, particles_rejected, mskdiam, mskscale, resolution )
        class(gui_metadata_stream_pool2D), intent(inout) :: self
        type(string),                      intent(in)    :: stage
        integer,                           intent(in)    :: iteration
        integer,                           intent(in)    :: particles_imported, particles_accepted, particles_rejected
        integer,                           intent(in)    :: mskdiam
        real,                              intent(in)    :: mskscale, resolution
        if( .not. self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        self%l_assigned         = .true.
        self%stage              = stage%to_char()
        self%iteration          = iteration
        if( particles_imported /= self%particles_imported ) &
            self%last_import_time = simple_gettime()
        self%particles_imported = particles_imported
        self%particles_accepted = particles_accepted
        self%particles_rejected = particles_rejected
        self%mskdiam            = mskdiam
        self%mskscale           = mskscale
        self%resolution         = resolution
    end subroutine set

    ! Set the user-input flag. May be called independently of set().
    subroutine set_user_input( self, user_input )
        class(gui_metadata_stream_pool2D), intent(inout) :: self
        logical,                           intent(in)    :: user_input
        if( .not. self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        self%l_assigned = .true.
        self%user_input = user_input
    end subroutine set_user_input

    ! Retrieve particle counts, user-input flag, and the last-import timestamp.
    ! Returns .true. if the object has been assigned.
    function get( self, stage, iteration, particles_imported, particles_accepted, particles_rejected, last_import_time, user_input, mskdiam, mskscale, resolution ) result( l_assigned )
        class(gui_metadata_stream_pool2D), intent(in)  :: self
        type(string),                      intent(out) :: stage
        integer,                           intent(out) :: iteration
        integer,                           intent(out) :: particles_imported, particles_accepted, particles_rejected
        integer(timer_int_kind),           intent(out) :: last_import_time
        logical,                           intent(out) :: user_input
        integer,                           intent(out) :: mskdiam
        real,                              intent(out) :: mskscale, resolution
        logical :: l_assigned
        if( .not. self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        l_assigned         = self%l_assigned
        stage              = trim(self%stage)
        iteration          = self%iteration
        particles_imported = self%particles_imported
        particles_accepted = self%particles_accepted
        particles_rejected = self%particles_rejected
        last_import_time   = self%last_import_time
        user_input         = self%user_input
        mskdiam            = self%mskdiam
        mskscale           = self%mskscale
        resolution         = self%resolution
    end function get

    ! Serialise all fields to a JSON object. Returns a null pointer when
    ! the object has not yet been assigned.
    function jsonise_override( self ) result( json_ptr )
        class(gui_metadata_stream_pool2D), intent(in) :: self
        type(json_value), pointer :: json_ptr
        type(json_core) :: json
        if( .not. self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        if( self%l_assigned ) then
            call json%create_object(json_ptr, '')
            call json%add(json_ptr, 'stage',                   trim(self%stage)        )
            call json%add(json_ptr, 'iteration',               self%iteration          )
            call json%add(json_ptr, 'particles_imported',      self%particles_imported )
            call json%add(json_ptr, 'particles_accepted',      self%particles_accepted )
            call json%add(json_ptr, 'particles_rejected',      self%particles_rejected )
            call json%add(json_ptr, 'last_import_time',        dble(self%last_import_time)   )
            call json%add(json_ptr, 'user_input',              self%user_input         )
            call json%add(json_ptr, 'mskdiam',                 self%mskdiam            )
            call json%add(json_ptr, 'mskscale',                dble(self%mskscale)     )
            call json%add(json_ptr, 'resolution',              dble(self%resolution)   )
        else
            nullify(json_ptr)
        end if
    end function jsonise_override

    ! Resets every field to its default, so a reused object keeps nothing of an earlier message,
    ! and marks the object uninitialised.
    subroutine kill_override( self )
        class(gui_metadata_stream_pool2D), intent(inout) :: self
        select type( self )
            type is( gui_metadata_stream_pool2D )
                self = gui_metadata_stream_pool2D()
            class default
                call self%gui_metadata_base%kill()
        end select
    end subroutine kill_override

end module simple_gui_metadata_stream_pool2D
