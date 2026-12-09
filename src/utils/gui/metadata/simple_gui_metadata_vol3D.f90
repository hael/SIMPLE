!@descr: GUI metadata type for a single 3D volume entry (product paths + stats).
! Optional fields (res0143/res05/pop, cfar when > 0, FSC, 72x36 oridist, oridistpath, per-kind MRC
! min/max, reprojtiles) are emitted only when set; i/i_max route IPC batches.
! reprojtiles is allocatable and jsonised in-process only: serialise() sends a copy without it,
! the stream sends the tiles as messages of their own. The orientation histogram is binned by
! oridist_from_oris (simple_oris_utils) on a grid of ORIDIST_NBINS_X x ORIDIST_NBINS_Y.
module simple_gui_metadata_vol3D
use json_module,                only: json_core, json_value
use simple_defs,                only: LONGSTRLEN
use simple_error,               only: simple_exception
use simple_string,              only: string
use simple_gui_metadata_base,   only: gui_metadata_base
use simple_gui_metadata_cavg2D, only: gui_metadata_cavg2D

implicit none

public :: gui_metadata_vol3D, MAX_FSC_VOL3D, ORIDIST_NBINS_X, ORIDIST_NBINS_Y
private
#include "simple_local_flags.inc"

integer, parameter :: MAX_FSC_VOL3D    = 1000 ! points an FSC curve holds
integer, parameter :: ORIDIST_BINWIDTH = 5
integer, parameter :: ORIDIST_NBINS_X  = 360 / ORIDIST_BINWIDTH ! azimuth,   -180..180
integer, parameter :: ORIDIST_NBINS_Y  = 180 / ORIDIST_BINWIDTH ! elevation, -90..90

type, extends( gui_metadata_base ) :: gui_metadata_vol3D
    private
    character(len=LONGSTRLEN)              :: reprojpath                                = ''  ! absolute path to the reprojections image
    character(len=LONGSTRLEN)              :: volpath                                   = ''  ! absolute path to the raw reconstructed volume
    character(len=LONGSTRLEN)              :: pprocpath                                 = ''  ! absolute path to the postprocessed volume (_pproc)
    character(len=LONGSTRLEN)              :: lppath                                    = ''  ! absolute path to the low-pass filtered volume (_lp)
    character(len=LONGSTRLEN)              :: pprocmirrpath                             = ''  ! absolute path to the mirrored postprocessed volume (_pproc_mirr)
    character(len=LONGSTRLEN)              :: oridistpath                               = ''  ! absolute path to the orientation-distribution histogram image; empty means unset
    integer                                :: state                                     = 1   ! state index (multistate reconstructions)
    integer                                :: box                                       = 0   ! volume box size in pixels
    real                                   :: smpd                                      = 0.0 ! pixel size (Angstroms)
    real                                   :: res0143                                   = 0.0 ! FSC=0.143 resolution estimate (Angstroms); valid only when l_res0143
    real                                   :: res05                                     = 0.0 ! FSC=0.5 resolution estimate (Angstroms); valid only when l_res05
    real                                   :: cfar                                      = 0.0 ! conical FSC area ratio of the half maps (anisotropy, 0..1); set when > 0
    integer                                :: pop                                       = 0   ! particle population count; valid only when l_pop
    logical                                :: l_res0143                                 = .false.
    logical                                :: l_res05                                   = .false.
    logical                                :: l_pop                                     = .false.
    real                                   :: fsc_invres(MAX_FSC_VOL3D)                 = 0.0 ! FSC curve x-axis, 1/resolution
    real                                   :: fsc_corr(MAX_FSC_VOL3D)                   = 0.0 ! FSC curve correlation values
    integer                                :: n_fsc                                     = 0   ! number of populated FSC points
    integer                                :: oridist(ORIDIST_NBINS_X, ORIDIST_NBINS_Y) = 0   ! orientation distribution histogram
    logical                                :: l_oridist                                 = .false.
    type(gui_metadata_cavg2D), allocatable :: reprojtiles(:) ! orthogonal reprojection sprite-sheet tiles; unset when unallocated
    integer                                :: i                                         = 1 ! index of this entry within the current batch (IPC routing)
    integer                                :: i_max                                     = 1 ! total entries in the current batch (IPC routing)
    ! per-kind MRC header min/max (dmin/dmax); recorded only for kinds present on disk
    real                                   :: volpath_min            = 0.0, volpath_max = 0.0
    real                                   :: pprocpath_min          = 0.0, pprocpath_max = 0.0
    real                                   :: lppath_min             = 0.0, lppath_max = 0.0
    real                                   :: pprocmirrpath_min      = 0.0, pprocmirrpath_max = 0.0
    logical                                :: l_volpath_minmax                          = .false.
    logical                                :: l_pprocpath_minmax                        = .false.
    logical                                :: l_lppath_minmax                           = .false.
    logical                                :: l_pprocmirrpath_minmax                    = .false.
  contains
    procedure :: kill      => kill_override
    procedure :: set
    procedure :: set_fsc
    procedure :: set_oridist
    procedure :: set_reprojtiles
    procedure :: set_minmax
    procedure :: get
    procedure :: get_fsc
    procedure :: get_oridist
    procedure :: get_state
    procedure :: get_i
    procedure :: get_i_max
    procedure :: serialise => serialise_override
    procedure :: jsonise   => jsonise_override
end type gui_metadata_vol3D

contains

    !---------------- serialisation ----------------

    ! The base serialisation copies the object's bytes. For the allocatable
    ! reprojtiles those would be a descriptor of this process's memory, which the
    ! receiving process's transfer would then follow (and free); so the copy that
    ! is sent never holds them. Tiles travel as their own messages, and the
    ! in-process reprojtiles are jsonised, not serialised.
    subroutine serialise_override( self, buffer )
        class(gui_metadata_vol3D),     intent(in)    :: self
        character(len=:), allocatable, intent(inout) :: buffer
        type(gui_metadata_vol3D) :: sent
        if( .not.self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        select type( self )
            type is( gui_metadata_vol3D )
                sent = self
            class default
                THROW_HARD('serialise: an extension of gui_metadata_vol3D needs its own serialisation')
        end select
        if( allocated(sent%reprojtiles) ) deallocate(sent%reprojtiles)
        if( allocated(buffer) ) deallocate(buffer)
        allocate(character(len=sizeof(sent)) :: buffer)
        buffer = transfer(sent, buffer)
    end subroutine serialise_override

    !---------------- setters ----------------

    ! Set all volume fields and mark the object as assigned.
    ! res0143, res05, cfar and pop are optional; omitting one clears it.
    ! An omitted oridistpath keeps its previous value.
    ! i and i_max are required IPC routing fields (batch index / batch size).
    subroutine set( self, reprojpath, volpath, pprocpath, lppath, pprocmirrpath, state, box, smpd, i, i_max, res0143, res05, cfar, pop, oridistpath )
        class(gui_metadata_vol3D), intent(inout) :: self
        type(string),              intent(in)    :: reprojpath, volpath, pprocpath, lppath, pprocmirrpath
        integer,                   intent(in)    :: state, box
        real,                      intent(in)    :: smpd
        integer,                   intent(in)    :: i, i_max
        real, optional,            intent(in)    :: res0143, res05, cfar
        integer, optional,         intent(in)    :: pop
        type(string), optional,    intent(in)    :: oridistpath
        if( .not.self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        self%l_assigned    = .true.
        self%reprojpath    = reprojpath%to_char()
        self%volpath       = volpath%to_char()
        self%pprocpath     = pprocpath%to_char()
        self%lppath        = lppath%to_char()
        self%pprocmirrpath = pprocmirrpath%to_char()
        if( present(oridistpath) ) self%oridistpath = oridistpath%to_char()
        self%state      = state
        self%box        = box
        self%smpd       = smpd
        self%i          = i
        self%i_max      = i_max
        self%l_res0143  = present(res0143)
        if( self%l_res0143 ) self%res0143 = res0143
        self%l_res05    = present(res05)
        if( self%l_res05 ) self%res05 = res05
        self%cfar       = 0.0
        if( present(cfar) ) self%cfar = cfar
        self%l_pop      = present(pop)
        if( self%l_pop ) self%pop = pop
    end subroutine set

    ! Store the FSC curve. invres and corr must be the same length and not
    ! exceed MAX_FSC_VOL3D points.
    subroutine set_fsc( self, invres, corr )
        class(gui_metadata_vol3D), intent(inout) :: self
        real,                      intent(in)    :: invres(:), corr(:)
        if( .not.self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        if( size(invres) /= size(corr) ) THROW_HARD('invres and corr differ in size')
        if( size(invres) > MAX_FSC_VOL3D ) THROW_HARD('fsc curve exceeds maximum size')
        self%l_assigned = .true.
        self%n_fsc      = size(invres)
        self%fsc_invres(1:self%n_fsc) = invres
        self%fsc_corr(1:self%n_fsc)   = corr
    end subroutine set_fsc

    ! Store the orientation distribution histogram. hist must be shaped
    ! (ORIDIST_NBINS_X, ORIDIST_NBINS_Y) (azimuth x elevation, 5 degree bins).
    subroutine set_oridist( self, hist )
        class(gui_metadata_vol3D), intent(inout) :: self
        integer,                   intent(in)    :: hist(ORIDIST_NBINS_X, ORIDIST_NBINS_Y)
        if( .not.self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        self%l_assigned = .true.
        self%l_oridist  = .true.
        self%oridist    = hist
    end subroutine set_oridist

    ! Store the orthogonal reprojection sprite-sheet tiles for this state, nested
    ! as a 'reprojtiles' array by jsonise_override; matches the streaming assembler's
    ! merge of gui_metadata_cavg2D reprojection tiles into each state_volumes entry.
    subroutine set_reprojtiles( self, tiles )
        class(gui_metadata_vol3D), intent(inout) :: self
        type(gui_metadata_cavg2D), intent(in)    :: tiles(:)
        if( .not.self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        self%l_assigned   = .true.
        self%reprojtiles  = tiles
    end subroutine set_reprojtiles

    ! Store the MRC header min/max density values (dmin/dmax) for one of this
    ! volume's kind paths. kind must be one of 'volpath', 'pprocpath', 'lppath',
    ! 'pprocmirrpath'. Only call for kinds actually present on disk; callers
    ! typically source minval/maxval from simple_imghead's get_mrc_minmax.
    subroutine set_minmax( self, kind, minval, maxval )
        class(gui_metadata_vol3D), intent(inout) :: self
        character(len=*),          intent(in)    :: kind
        real,                      intent(in)    :: minval, maxval
        if( .not.self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        self%l_assigned = .true.
        select case( trim(kind) )
            case('volpath')
                self%volpath_min = minval; self%volpath_max = maxval; self%l_volpath_minmax = .true.
            case('pprocpath')
                self%pprocpath_min = minval; self%pprocpath_max = maxval; self%l_pprocpath_minmax = .true.
            case('lppath')
                self%lppath_min = minval; self%lppath_max = maxval; self%l_lppath_minmax = .true.
            case('pprocmirrpath')
                self%pprocmirrpath_min = minval; self%pprocmirrpath_max = maxval; self%l_pprocmirrpath_minmax = .true.
            case DEFAULT
                THROW_HARD('unknown volume kind: '//trim(kind))
        end select
    end subroutine set_minmax

    !---------------- getters ----------------

    ! Return all fields; result is .true. if the object has been assigned.
    ! res0143, res05, pop and oridistpath are set only when the corresponding
    ! optional was supplied to set() (oridistpath returns '' otherwise), cfar only when positive.
    function get( self, reprojpath, volpath, pprocpath, lppath, pprocmirrpath, state, box, smpd, res0143, res05, cfar, pop, oridistpath ) result( l_assigned )
        class(gui_metadata_vol3D), intent(in)  :: self
        type(string),              intent(out) :: reprojpath, volpath, pprocpath, lppath, pprocmirrpath
        integer,                   intent(out) :: state, box
        real,                      intent(out) :: smpd
        real, optional,            intent(out) :: res0143, res05, cfar
        integer, optional,         intent(out) :: pop
        type(string), optional,    intent(out) :: oridistpath
        logical :: l_assigned
        if( .not.self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        l_assigned    = self%l_assigned
        reprojpath    = trim(self%reprojpath)
        volpath       = trim(self%volpath)
        pprocpath     = trim(self%pprocpath)
        lppath        = trim(self%lppath)
        pprocmirrpath = trim(self%pprocmirrpath)
        if( present(oridistpath) ) oridistpath = trim(self%oridistpath)
        state      = self%state
        box        = self%box
        smpd       = self%smpd
        if( present(res0143) .and. self%l_res0143 ) res0143 = self%res0143
        if( present(res05)   .and. self%l_res05   ) res05   = self%res05
        if( present(cfar)    .and. self%cfar > 0. ) cfar    = self%cfar
        if( present(pop)     .and. self%l_pop     ) pop     = self%pop
    end function get

    ! Return the FSC curve; result is .true. if a curve has been set.
    function get_fsc( self, invres, corr ) result( l_set )
        class(gui_metadata_vol3D), intent(in)  :: self
        real, allocatable,         intent(out) :: invres(:), corr(:)
        logical :: l_set
        if( .not.self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        l_set = self%n_fsc > 0
        allocate(invres(self%n_fsc), corr(self%n_fsc))
        invres = self%fsc_invres(1:self%n_fsc)
        corr   = self%fsc_corr(1:self%n_fsc)
    end function get_fsc

    ! Return the orientation distribution histogram; result is .true. if set.
    function get_oridist( self, hist ) result( l_set )
        class(gui_metadata_vol3D), intent(in)  :: self
        integer,                   intent(out) :: hist(ORIDIST_NBINS_X, ORIDIST_NBINS_Y)
        logical :: l_set
        if( .not.self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        l_set = self%l_oridist
        hist  = self%oridist
    end function get_oridist

    ! Return the state index.
    function get_state( self ) result( state )
        class(gui_metadata_vol3D), intent(in) :: self
        integer :: state
        state = self%state
    end function get_state

    ! Return the index of this entry within the current IPC batch.
    function get_i( self ) result( i )
        class(gui_metadata_vol3D), intent(in) :: self
        integer :: i
        i = self%i
    end function get_i

    ! Return the total number of entries in the current IPC batch.
    function get_i_max( self ) result( i_max )
        class(gui_metadata_vol3D), intent(in) :: self
        integer :: i_max
        i_max = self%i_max
    end function get_i_max

    !---------------- serialisation ----------------

    ! Emit the mandatory fields plus every optional field that is set (cfar when > 0) as a JSON object.
    ! Returns a null pointer when the object has not been assigned.
    function jsonise_override( self ) result( json_ptr )
        class(gui_metadata_vol3D), intent(in) :: self
        type(json_value), pointer :: json_ptr, json_invres_ptr, json_corr_ptr
        type(json_value), pointer :: json_oridist_ptr, json_row_ptr, json_tiles_ptr
        type(json_core) :: json
        integer         :: i_fsc, ix, iy, i_tile
        if( .not.self%l_initialized ) THROW_HARD('gui metadata object is uninitialised')
        if( .not.self%l_assigned ) then
            nullify(json_ptr)
            return
        endif
        call json%create_object(json_ptr, '')
        call json%add(json_ptr, "reprojpath",    trim(self%reprojpath))
        call json%add(json_ptr, "volpath",       trim(self%volpath))
        call json%add(json_ptr, "pprocpath",     trim(self%pprocpath))
        call json%add(json_ptr, "lppath",        trim(self%lppath))
        call json%add(json_ptr, "pprocmirrpath", trim(self%pprocmirrpath))
        if( len_trim(self%oridistpath) > 0 ) call json%add(json_ptr, "oridistpath", trim(self%oridistpath))
        call json%add(json_ptr, "state",   self%state)
        call json%add(json_ptr, "box",     self%box)
        call json%add(json_ptr, "smpd",    dble(self%smpd))
        if( self%l_res0143 ) call json%add(json_ptr, "res0143", dble(self%res0143))
        if( self%l_res05   ) call json%add(json_ptr, "res05",   dble(self%res05))
        if( self%cfar > 0.0) call json%add(json_ptr, "cfar",    dble(self%cfar))
        if( self%l_pop ) call json%add(json_ptr, "pop", self%pop)
        if( self%l_volpath_minmax ) then
            call json%add(json_ptr, "volpath_min", dble(self%volpath_min))
            call json%add(json_ptr, "volpath_max", dble(self%volpath_max))
        endif
        if( self%l_pprocpath_minmax ) then
            call json%add(json_ptr, "pprocpath_min", dble(self%pprocpath_min))
            call json%add(json_ptr, "pprocpath_max", dble(self%pprocpath_max))
        endif
        if( self%l_lppath_minmax ) then
            call json%add(json_ptr, "lppath_min", dble(self%lppath_min))
            call json%add(json_ptr, "lppath_max", dble(self%lppath_max))
        endif
        if( self%l_pprocmirrpath_minmax ) then
            call json%add(json_ptr, "pprocmirrpath_min", dble(self%pprocmirrpath_min))
            call json%add(json_ptr, "pprocmirrpath_max", dble(self%pprocmirrpath_max))
        endif
        if( self%n_fsc > 0 ) then
            call json%create_array(json_invres_ptr, 'fsc_invres')
            call json%create_array(json_corr_ptr,   'fsc_corr')
            do i_fsc = 1, self%n_fsc
                call json%add(json_invres_ptr, '', dble(self%fsc_invres(i_fsc)))
                call json%add(json_corr_ptr,   '', dble(self%fsc_corr(i_fsc)))
            end do
            call json%add(json_ptr, json_invres_ptr)
            call json%add(json_ptr, json_corr_ptr)
        endif
        if( self%l_oridist ) then
            call json%create_array(json_oridist_ptr, 'oridist')
            do ix = 1, ORIDIST_NBINS_X
                call json%create_array(json_row_ptr, '')
                do iy = 1, ORIDIST_NBINS_Y
                    call json%add(json_row_ptr, '', self%oridist(ix, iy))
                end do
                call json%add(json_oridist_ptr, json_row_ptr)
            end do
            call json%add(json_ptr, json_oridist_ptr)
        endif
        if( allocated(self%reprojtiles) ) then
            call json%create_array(json_tiles_ptr, 'reprojtiles')
            do i_tile = 1, size(self%reprojtiles)
                if( self%reprojtiles(i_tile)%assigned() ) call json%add(json_tiles_ptr, self%reprojtiles(i_tile)%jsonise())
            end do
            call json%add(json_ptr, json_tiles_ptr)
        endif
    end function jsonise_override

    ! Resets every field to its default, so a reused object keeps nothing of an earlier message,
    ! and marks the object uninitialised.
    subroutine kill_override( self )
        class(gui_metadata_vol3D), intent(inout) :: self
        select type( self )
            type is( gui_metadata_vol3D )
                self = gui_metadata_vol3D()
            class default
                call self%gui_metadata_base%kill()
        end select
    end subroutine kill_override

end module simple_gui_metadata_vol3D
