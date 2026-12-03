!@descr: frozen accumulator store of one solve3D_addon run: run context, per-box sets, writers and validated adds into a reduction
! Raw frozen-particle accumulators (the even and odd raw (B,D) reductions of the reconstruction), one
! set per state and box, added with coefficient one before any finalization or prior; nothing here
! scales or solves. Sets are bound to the run context (run id, states, row counts, weighting, and the
! state weight set identity of the loading reconstruction, zero under hard labels) and validated
! against it and the consumer grid before any payload is read; defects are fatal.
! A carried store holds the union's raw sums an add-on publishes for the next add-on of its chain
! (carried_* names), with the rows they contain and a bundle manifest (carried_bundle), validated by
! headers, sizes and lineage, never by reading the payload.
! Contract: doc/policies/3D/solve3D_addon_policy.md sec. 5, 7 and 8.
module simple_frozen_accum
use simple_core_module_api
use simple_reconstructor, only: reconstructor
use simple_fileio,            only: fname_size
use simple_refine3D_fnames,   only: refine3D_frozen_rec_fbody, refine3D_carried_rec_fbody, &
    &refine3D_carried_membership_fname
implicit none

public :: frozen_accum, carried_bundle, write_carried_membership, read_carried_membership
public :: run_all_frozen_accum_tests
private
#include "simple_local_flags.inc"

character(len=*), parameter :: FROZEN_CONTEXT_SCHEMA = 'solve3D_addon_frozen_context'
character(len=*), parameter :: FROZEN_SET_SCHEMA     = 'solve3D_addon_frozen_set'
real,             parameter :: SMPD_RELTOL           = 1.e-5
character(len=*), parameter :: BUNDLE_SCHEMA         = 'solve3D_addon_carried_bundle'

!> one add-on run's frozen contribution: its identity (the run context) and
!! the per-box accumulator sets bound to it
type :: frozen_accum
    private
    character(len=64)    :: run_id       = ''
    integer              :: nstates      = 0       !< inherited state count
    integer              :: nrows        = 0       !< rows of the add-on's working project (the consumers' index space)
    integer              :: nrows_frozen = 0       !< rows of the frozen project (the producers' index space)
    integer              :: nfrozen      = 0       !< frozen particles (state > 0 and updatecnt > 0 in the frozen project)
    integer, allocatable :: nfrozen_state(:)
    character(len=8)     :: weighting    = ''      !< the loading run's reconstruction weighting (euclid|cc)
    integer(kind=8)      :: wset_id(2)   = 0_8     !< the loading run's state weight set identity (0 under hard labels)
    logical              :: l_carried    = .false. !< a carried store: carried_* sets
    type(string)         :: dir                    !< directory of the sets, the working directory when empty
  contains
    ! the run context
    procedure          :: new
    procedure          :: write
    procedure          :: read
    procedure          :: validate
    procedure          :: load
    procedure          :: set_weighting
    procedure, private :: set_dir
    procedure          :: get_nfrozen_state
    ! sets
    procedure, private :: component
    procedure, private :: set_manifest
    procedure, private :: write_set_manifest
    procedure          :: write_set_half
    procedure          :: publish_set
    procedure          :: set_status
    procedure          :: add_set_half
    procedure          :: import_set
    procedure          :: kill
end type frozen_accum

!> The carried bundle of one add-on run: what its carried sets are bound to (run, rows, per-state
!! counts, weighting), where they are (states x boxes at one sampling), the run it continued (parent)
!! and the sigma2 generation it published with them; the membership file names the rows inside the sums
type :: carried_bundle
    character(len=64)    :: run_id            = ''
    character(len=64)    :: parent_run        = ''
    character(len=8)     :: route             = '' !< first: the frozen particles were read once; carried: none was read
    integer              :: nstates           = 0
    integer              :: nrows             = 0
    integer, allocatable :: boxes(:)               !< the stage box and the native box (one when equal)
    real,    allocatable :: smpds(:)               !< the sampling at each box
    integer, allocatable :: ncarried_state(:)
    character(len=8)     :: weighting         = ''
    integer(kind=8)      :: wset_id(2)        = 0_8
    integer(kind=8)      :: sigma2_generation = 0_8
  contains
    procedure :: write    => write_bundle
    procedure :: read     => read_bundle
    procedure :: store    => bundle_store
    procedure :: validate => validate_bundle
    procedure :: kill     => kill_bundle
end type carried_bundle

interface
    !> white-box tests (submodule simple_frozen_accum_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_frozen_accum_tests()
    end subroutine run_all_frozen_accum_tests
end interface

contains

    ! RUN CONTEXT

    !> the store of one add-on run: nrows and nrows_frozen are the row counts
    !! of the working and the frozen project, nstates is the length of the
    !! per-state frozen counts and nfrozen their sum
    subroutine new( self, run_id, nrows, nrows_frozen, nfrozen_state, carried )
        class(frozen_accum), intent(inout)          :: self
        character(len=*),    intent(in)             :: run_id
        integer,             intent(in)             :: nrows, nrows_frozen
        integer,             intent(in)             :: nfrozen_state(:)
        logical,             optional,   intent(in) :: carried
        call self%kill
        if( present(carried) ) self%l_carried = carried
        if( len_trim(run_id) == 0 .or. index(trim(run_id), ' ') > 0 ) &
            &THROW_HARD('frozen context requires a blank-free run identifier')
        if( size(nfrozen_state) < 1 ) THROW_HARD('frozen context has no state layout')
        if( nrows < 1 .or. any(nfrozen_state < 0) ) THROW_HARD('frozen context particle counts are invalid')
        if( nrows_frozen < 1 ) THROW_HARD('frozen context row counts are invalid')
        self%run_id        = run_id
        self%nstates       = size(nfrozen_state)
        self%nrows         = nrows
        self%nrows_frozen  = nrows_frozen
        self%nfrozen_state = nfrozen_state
        self%nfrozen       = sum(nfrozen_state)
    end subroutine new

    !> atomically publish the run context (written to .tmp, then renamed)
    subroutine write( self, fname )
        class(frozen_accum), intent(in) :: self
        class(string),       intent(in) :: fname
        type(string) :: tmpname
        integer      :: funit, io_stat, s
        if( self%nstates < 1 .or. .not. allocated(self%nfrozen_state) ) THROW_HARD('frozen context has no state layout')
        tmpname = fname//'.tmp'
        call del_file(tmpname)
        call fopen(funit, file=tmpname, status='REPLACE', action='WRITE', iostat=io_stat)
        call fileiochk('frozen_accum%write opening '//tmpname%to_char(), io_stat)
        write(funit,'(A)')       FROZEN_CONTEXT_SCHEMA
        write(funit,'(A,1X,A)')  'run_id',  trim(self%run_id)
        write(funit,'(A,1X,I0)') 'nstates', self%nstates
        write(funit,'(A,1X,I0)') 'nrows',   self%nrows
        write(funit,'(A,1X,I0)') 'nrows_frozen', self%nrows_frozen
        write(funit,'(A,1X,I0)') 'nfrozen', self%nfrozen
        do s = 1, self%nstates
            write(funit,'(A,1X,I0,1X,I0)') 'nfrozen_state', s, self%nfrozen_state(s)
        enddo
        write(funit,'(A)') 'end'
        call fclose(funit)
        call simple_rename(tmpname, fname)
        call tmpname%kill
    end subroutine write

    !> parse a run context; status /= 0 with a message on any defect
    subroutine read( self, fname, status, msg )
        class(frozen_accum), intent(inout) :: self
        class(string),       intent(in)    :: fname
        integer,             intent(out)   :: status
        character(len=*),    intent(out)   :: msg
        character(len=XLONGSTRLEN) :: line
        character(len=64)          :: key
        integer                    :: funit, io_stat, s, cnt, nseen
        logical                    :: l_end, l_seen(5)
        call self%kill
        status = 1
        msg    = ''
        l_end  = .false.
        l_seen = .false.
        nseen  = 0
        if( .not. file_exists(fname) )then
            msg = 'frozen context file is missing: '//fname%to_char()
            return
        endif
        call fopen(funit, file=fname, status='OLD', action='READ', iostat=io_stat)
        if( io_stat /= 0 )then
            msg = 'frozen context file is unreadable'
            return
        endif
        read(funit,'(A)',iostat=io_stat) line
        if( io_stat /= 0 .or. trim(line) /= FROZEN_CONTEXT_SCHEMA )then
            msg = 'not a frozen context file'
            call fclose(funit)
            return
        endif
        do
            read(funit,'(A)',iostat=io_stat) line
            if( io_stat /= 0 ) exit
            if( len_trim(line) == 0 ) cycle
            read(line,*,iostat=io_stat) key
            if( io_stat /= 0 ) exit
            select case(trim(key))
                case('run_id')
                    read(line,*,iostat=io_stat) key, self%run_id
                    l_seen(1) = .true.
                case('nstates')
                    read(line,*,iostat=io_stat) key, self%nstates
                    if( io_stat == 0 .and. self%nstates >= 1 .and. self%nstates <= MAXS )then
                        allocate(self%nfrozen_state(self%nstates), source=-1)
                        l_seen(2) = .true.
                    else
                        io_stat = 1
                    endif
                case('nrows')
                    read(line,*,iostat=io_stat) key, self%nrows
                    l_seen(3) = .true.
                case('nrows_frozen')
                    read(line,*,iostat=io_stat) key, self%nrows_frozen
                    l_seen(5) = .true.
                case('nfrozen')
                    read(line,*,iostat=io_stat) key, self%nfrozen
                    l_seen(4) = .true.
                case('nfrozen_state')
                    read(line,*,iostat=io_stat) key, s, cnt
                    if( io_stat == 0 )then
                        if( .not. allocated(self%nfrozen_state) )then
                            io_stat = 1
                        else if( s < 1 .or. s > self%nstates )then
                            io_stat = 1
                        else
                            self%nfrozen_state(s) = cnt
                            nseen = nseen + 1
                        endif
                    endif
                case('end')
                    l_end = .true.
                    exit
                case DEFAULT
                    msg = 'unknown frozen context field: '//trim(key)
                    call fclose(funit)
                    call self%kill
                    return
            end select
            if( io_stat /= 0 ) exit
        enddo
        call fclose(funit)
        if( io_stat /= 0 )then
            msg = 'corrupt frozen context record'
        else if( .not. l_end )then
            msg = 'truncated frozen context file'
        else if( .not. all(l_seen) )then
            msg = 'incomplete frozen context file'
        else if( nseen /= self%nstates .or. any(self%nfrozen_state < 0) )then
            msg = 'frozen context state counts are incomplete'
        else if( self%nrows < 1 .or. self%nfrozen < 1 .or. sum(self%nfrozen_state) /= self%nfrozen )then
            msg = 'frozen context particle counts are inconsistent'
        else if( self%nrows_frozen < 1 )then
            msg = 'frozen context row counts are inconsistent'
        else
            status = 0
        endif
        if( status /= 0 ) call self%kill
    end subroutine read

    !> the context must describe the loading run: state layout and particle
    !! index space, which is the frozen project's for a producer (a
    !! reconstruct3D on the frozen project) and the working project's for a
    !! consumer (an add-on reconstruction)
    subroutine validate( self, nstates, nrows, producer, status, msg )
        class(frozen_accum), intent(in)  :: self
        integer,             intent(in)  :: nstates, nrows
        logical,             intent(in)  :: producer
        integer,             intent(out) :: status
        character(len=*),    intent(out) :: msg
        status = 1
        msg    = ''
        if( self%nstates /= nstates )then
            msg = 'frozen context state layout differs from the reconstruction'
        else if( producer .and. self%nrows_frozen /= nrows )then
            msg = 'frozen context particle index space differs from the frozen project'
        else if( .not. producer .and. self%nrows /= nrows )then
            msg = 'frozen context particle index space differs from the reconstruction project'
        else
            status = 0
        endif
    end subroutine validate

    !> Read and validate the context named by a handshake; any defect is fatal:
    !! a consumer never falls back to a reconstruction without its frozen term.
    !! cc_objfun is the loading run's reconstruction weighting; producer is
    !! true for the frozen_seed handshake, false for frozen_rec.
    subroutine load( self, fname, nstates, nrows, cc_objfun, producer, wset_id, carried )
        class(frozen_accum), intent(inout)          :: self
        class(string),       intent(in)             :: fname
        integer,             intent(in)             :: nstates, nrows, cc_objfun
        logical,             intent(in)             :: producer
        integer(kind=8),     intent(in)             :: wset_id(2)
        logical,             optional,   intent(in) :: carried
        character(len=STDLEN) :: msg
        integer               :: status
        call self%read(fname, status, msg)
        if( status /= 0 ) THROW_HARD(trim(msg))
        call self%validate(nstates, nrows, producer, status, msg)
        if( status /= 0 ) THROW_HARD(trim(msg))
        call self%set_weighting(cc_objfun, wset_id)
        if( present(carried) ) self%l_carried = carried
    end subroutine load

    !> the reconstruction weighting and state weight set identity the sets are bound to
    subroutine set_weighting( self, cc_objfun, wset_id )
        class(frozen_accum), intent(inout) :: self
        integer,             intent(in)    :: cc_objfun
        integer(kind=8),     intent(in)    :: wset_id(2)
        self%weighting = trim(merge('euclid', 'cc    ', cc_objfun == OBJFUN_EUCLID))
        self%wset_id   = wset_id
    end subroutine set_weighting

    !> the directory holding the sets (a carried bundle of an earlier run)
    subroutine set_dir( self, dir )
        class(frozen_accum), intent(inout) :: self
        class(string),       intent(in)    :: dir
        self%dir = dir
    end subroutine set_dir

    !> frozen particles of one inherited state
    integer function get_nfrozen_state( self, state ) result( n )
        class(frozen_accum), intent(in) :: self
        integer,             intent(in) :: state
        if( state < 1 .or. state > self%nstates ) THROW_HARD('state is outside the frozen context layout')
        n = self%nfrozen_state(state)
    end function get_nfrozen_state

    subroutine kill( self )
        class(frozen_accum), intent(inout) :: self
        self%run_id  = ''
        self%nstates = 0
        self%nrows   = 0
        self%nrows_frozen = 0
        self%nfrozen = 0
        if( allocated(self%nfrozen_state) ) deallocate(self%nfrozen_state)
        self%weighting = ''
        self%wset_id   = 0_8
        self%l_carried = .false.
        call self%dir%kill
    end subroutine kill

    ! SETS

    !> one of the two components (eo 0: even, 1: odd) of the set of state at box, in the store's directory
    function component( self, state, box, eo ) result( fname )
        class(frozen_accum), intent(in) :: self
        integer,             intent(in) :: state, box, eo
        type(string) :: fname, fbody
        if( self%l_carried )then
            fbody = refine3D_carried_rec_fbody(state, box)
        else
            fbody = refine3D_frozen_rec_fbody(state, box)
        endif
        select case(eo)
            case(0)
                fname = fbody//'_even'//BIN_EXT
            case(1)
                fname = fbody//'_odd'//BIN_EXT
            case DEFAULT
                THROW_HARD('invalid frozen set half')
        end select
        if( self%dir%is_allocated() ) fname = self%dir//'/'//fname
        call fbody%kill
    end function component

    !> the manifest of the set of state at box, written last
    function set_manifest( self, state, box ) result( fname )
        class(frozen_accum), intent(in) :: self
        integer,             intent(in) :: state, box
        type(string) :: fname
        if( self%l_carried )then
            fname = refine3D_carried_rec_fbody(state, box)//TXT_EXT
        else
            fname = refine3D_frozen_rec_fbody(state, box)//TXT_EXT
        endif
        if( self%dir%is_allocated() ) fname = self%dir//'/'//fname
    end function set_manifest

    !> One half of the set of state at box: rec's open raw reduction, written as part 1 of 1 with its
    !! contributors and applied mass. The set's manifest is removed here and written by publish_set
    !! after both halves, so an interrupted write leaves no valid set.
    subroutine write_set_half( self, state, box, eo, rec, nptcls, mass, provenance )
        class(frozen_accum),      intent(in) :: self
        integer,                  intent(in) :: state, box, eo, nptcls
        class(reconstructor), intent(in) :: rec
        real(dp),                 intent(in) :: mass
        character(len=*),         intent(in) :: provenance
        type(string) :: manifest
        if( state < 1 .or. state > self%nstates ) THROW_HARD('frozen set state is outside the context layout')
        manifest = self%set_manifest(state, box)
        call del_file(manifest)
        call rec%write_raw_accum(self%component(state, box, eo), state, eo, 1, 1, nptcls, provenance, &
            &mass=mass, wset_id=self%wset_id)
        call manifest%kill
    end subroutine write_set_half

    !> publish the set of state at (box, smpd) whose two halves write_set_half wrote
    subroutine publish_set( self, state, box, smpd )
        class(frozen_accum), intent(in) :: self
        integer,             intent(in) :: state, box
        real,                intent(in) :: smpd
        integer(kind=8) :: sizes(2)
        integer         :: eo
        do eo = 0, 1
            sizes(eo+1) = fname_size(self%component(state, box, eo))
        enddo
        if( any(sizes <= 0_8) ) THROW_HARD('a frozen set half is missing; publish_set')
        call self%write_set_manifest(state, box, smpd, sizes)
        if( self%l_carried )then
            write(logfhandle,'(A,I0,A,I0)') '>>> CARRIED SET WRITTEN, STATE ', state, ', BOX ', box
        else
            write(logfhandle,'(A,I0,A,I0)') '>>> FROZEN SET WRITTEN, STATE ', state, ', BOX ', box
        endif
    end subroutine publish_set

    !> the manifest of the set of state at box, bound to this store, through a temporary name
    subroutine write_set_manifest( self, state, box, smpd, sizes )
        class(frozen_accum), intent(in) :: self
        integer,             intent(in) :: state, box
        real,                intent(in) :: smpd
        integer(kind=8),     intent(in) :: sizes(2)
        type(string) :: manifest, tmpname
        integer      :: funit, io_stat
        manifest = self%set_manifest(state, box)
        tmpname  = manifest//'.tmp'
        call del_file(tmpname)
        call fopen(funit, file=tmpname, status='REPLACE', action='WRITE', iostat=io_stat)
        call fileiochk('frozen_accum%write_set_manifest opening '//tmpname%to_char(), io_stat)
        write(funit,'(A)')           FROZEN_SET_SCHEMA
        write(funit,'(A,1X,A)')      'run_id',  trim(self%run_id)
        write(funit,'(A,1X,I0)')     'state',   state
        write(funit,'(A,1X,I0)')     'nstates', self%nstates
        write(funit,'(A,1X,I0)')     'box',     box
        write(funit,'(A,1X,ES16.9)') 'smpd',    smpd
        write(funit,'(A,1X,I0)')     'nrows',   self%nrows
        write(funit,'(A,1X,I0)')     'nfrozen_state', self%nfrozen_state(state)
        write(funit,'(A,1X,A)')      'weighting', trim(merge(self%weighting, 'none    ', len_trim(self%weighting) > 0))
        write(funit,'(A,2(1X,I0))')  'wset',    self%wset_id
        write(funit,'(A,2(1X,I0))')  'sizes',   sizes
        write(funit,'(A)')           'end'
        call fclose(funit)
        call simple_rename(tmpname, manifest)
        call manifest%kill
        call tmpname%kill
    end subroutine write_set_manifest

    !> The set of state at (box, smpd) of another store (a carried bundle), validated against that
    !! store, becomes this store's set: its components are copied under this store's names and its
    !! manifest is bound to this store (run, rows, counts, weighting). No component is decoded.
    subroutine import_set( self, src, state, box, smpd )
        class(frozen_accum), intent(in) :: self
        class(frozen_accum), intent(in) :: src
        integer,             intent(in) :: state, box
        real,                intent(in) :: smpd
        character(len=STDLEN) :: msg
        integer(kind=8)       :: sizes(2)
        integer               :: status, eo
        if( state < 1 .or. state > self%nstates ) THROW_HARD('imported set state is outside the context layout')
        if( self%nfrozen_state(state) /= src%nfrozen_state(state) ) &
            &THROW_HARD('an imported set must keep its particle count')
        if( trim(self%weighting) /= trim(src%weighting) .or. any(self%wset_id /= src%wset_id) ) &
            &THROW_HARD('an imported set must keep its weighting and state weight set')
        call src%set_status(state, box, smpd, status, msg)
        if( status /= 0 ) THROW_HARD(trim(msg))
        call del_file(self%set_manifest(state, box))
        do eo = 0, 1
            call simple_copy_file(src%component(state, box, eo), self%component(state, box, eo))
            sizes(eo+1) = fname_size(self%component(state, box, eo))
        enddo
        call self%write_set_manifest(state, box, smpd, sizes)
        write(logfhandle,'(A,I0,A,I0,A,I0,A)') '>>> CARRIED SET ADOPTED, STATE ', state, ', BOX ', box, ' (', &
            &self%nfrozen_state(state), ' PARTICLES, NO PARTICLE READ)'
    end subroutine import_set

    !> Validate the set a consumer at (box, smpd) would read for state: the manifest must be
    !! complete and bound to the context, the grid must be exactly the consumer's and both
    !! components must have their recorded sizes.
    subroutine set_status( self, state, box, smpd, status, msg )
        class(frozen_accum), intent(in)  :: self
        integer,             intent(in)  :: state, box
        real,                intent(in)  :: smpd
        integer,             intent(out) :: status
        character(len=*),    intent(out) :: msg
        character(len=XLONGSTRLEN) :: line
        character(len=64)          :: key, run_id, weighting
        type(string)               :: manifest
        integer(kind=8)            :: sizes(2), wset_set(2)
        integer                    :: funit, io_stat, state_set, nstates_set, box_set, nrows_set, nfrozen_set, eo
        real                       :: smpd_set
        logical                    :: l_end
        status = 1
        msg    = ''
        l_end  = .false.
        run_id = ''; weighting = ''
        state_set = -1; nstates_set = -1; box_set = -1; nrows_set = -1; nfrozen_set = -1; smpd_set = -1.; sizes = -2
        wset_set = -1_8
        manifest = self%set_manifest(state, box)
        if( .not. file_exists(manifest) )then
            msg = 'frozen set is missing: '//manifest%to_char()
            call manifest%kill
            return
        endif
        call fopen(funit, file=manifest, status='OLD', action='READ', iostat=io_stat)
        if( io_stat /= 0 )then
            msg = 'frozen set manifest is unreadable'
            call manifest%kill
            return
        endif
        read(funit,'(A)',iostat=io_stat) line
        if( io_stat /= 0 .or. trim(line) /= FROZEN_SET_SCHEMA )then
            msg = 'not a frozen set manifest'
            call fclose(funit)
            call manifest%kill
            return
        endif
        do
            read(funit,'(A)',iostat=io_stat) line
            if( io_stat /= 0 ) exit
            if( len_trim(line) == 0 ) cycle
            read(line,*,iostat=io_stat) key
            if( io_stat /= 0 ) exit
            select case(trim(key))
                case('run_id');        read(line,*,iostat=io_stat) key, run_id
                case('state');         read(line,*,iostat=io_stat) key, state_set
                case('nstates');       read(line,*,iostat=io_stat) key, nstates_set
                case('box');           read(line,*,iostat=io_stat) key, box_set
                case('smpd');          read(line,*,iostat=io_stat) key, smpd_set
                case('nrows');         read(line,*,iostat=io_stat) key, nrows_set
                case('nfrozen_state'); read(line,*,iostat=io_stat) key, nfrozen_set
                case('weighting');     read(line,*,iostat=io_stat) key, weighting
                case('wset');          read(line,*,iostat=io_stat) key, wset_set
                case('sizes');         read(line,*,iostat=io_stat) key, sizes
                case('end')
                    l_end = .true.
                    exit
                case DEFAULT
                    io_stat = 1
            end select
            if( io_stat /= 0 ) exit
        enddo
        call fclose(funit)
        call manifest%kill
        if( io_stat /= 0 .or. .not. l_end )then
            msg = 'corrupt or truncated frozen set manifest'
        else if( trim(run_id) /= trim(self%run_id) )then
            msg = 'frozen set belongs to another add-on run'
        else if( state_set /= state .or. nstates_set /= self%nstates )then
            msg = 'frozen set state layout mismatch'
        else if( box_set /= box )then
            msg = 'frozen set box differs from the consuming grid'
        else if( abs(smpd_set - smpd) > SMPD_RELTOL * smpd )then
            msg = 'frozen set sampling differs from the consuming grid'
        else if( nrows_set /= self%nrows )then
            msg = 'frozen set particle index space mismatch'
        else if( nfrozen_set /= self%nfrozen_state(state) )then
            msg = 'frozen set frozen count differs from the run context'
        else if( trim(weighting) /= trim(merge(self%weighting, 'none    ', len_trim(self%weighting) > 0)) )then
            msg = 'frozen set was accumulated with another objective-function weighting'
        else if( any(wset_set /= self%wset_id) )then
            msg = 'frozen set was accumulated under another state weight set'
        else
            status = 0
            do eo = 0, 1
                if( fname_size(self%component(state, box, eo)) /= sizes(eo+1) )then
                    msg    = 'frozen set component size mismatch (incomplete or mixed set)'
                    status = 1
                    exit
                endif
            enddo
        endif
    end subroutine set_status

    !> Add half eo of the validated set of state at (box, smpd) into rec's open raw reduction with
    !! coefficient one; nadded and mass_added are the set's contributors and applied mass.
    !! A missing or invalid set is fatal.
    subroutine add_set_half( self, state, box, smpd, eo, rec, provenance, nadded, mass_added )
        class(frozen_accum),      intent(in)    :: self
        integer,                  intent(in)    :: state, box, eo
        real,                     intent(in)    :: smpd
        class(reconstructor), intent(inout) :: rec
        character(len=*),         intent(in)    :: provenance
        integer,                  intent(out)   :: nadded
        real(dp),                 intent(out)   :: mass_added
        character(len=STDLEN) :: msg
        integer               :: status
        call self%set_status(state, box, smpd, status, msg)
        if( status /= 0 ) THROW_HARD(trim(msg))
        call rec%add_raw_accum_weighted(self%component(state, box, eo), state, eo, 1, 1, provenance, 1.0, &
            &nadded, mass=mass_added)
    end subroutine add_set_half

    ! CARRIED BUNDLE

    !> publish the bundle manifest atomically: the sets and the membership are complete before it
    subroutine write_bundle( self, fname )
        class(carried_bundle), intent(in) :: self
        class(string),         intent(in) :: fname
        type(string) :: tmpname
        integer      :: funit, io_stat, s
        if( self%nstates < 1 .or. .not. allocated(self%ncarried_state) .or. .not. allocated(self%boxes) ) &
            &THROW_HARD('carried bundle has no layout')
        tmpname = fname//'.tmp'
        call del_file(tmpname)
        call fopen(funit, file=tmpname, status='REPLACE', action='WRITE', iostat=io_stat)
        call fileiochk('carried_bundle%write opening '//tmpname%to_char(), io_stat)
        write(funit,'(A)')           BUNDLE_SCHEMA
        write(funit,'(A,1X,A)')      'run_id',     trim(self%run_id)
        write(funit,'(A,1X,A)')      'parent_run', trim(self%parent_run)
        write(funit,'(A,1X,A)')      'route',      trim(self%route)
        write(funit,'(A,1X,I0)')     'nstates',    self%nstates
        write(funit,'(A,1X,I0)')     'nrows',      self%nrows
        write(funit,'(A,1X,A)')      'weighting',  trim(self%weighting)
        write(funit,'(A,2(1X,I0))')  'wset',       self%wset_id
        write(funit,'(A,1X,I0)')     'sigma2_generation', self%sigma2_generation
        write(funit,'(A,*(1X,I0))')  'boxes',      size(self%boxes), self%boxes
        write(funit,'(A,*(1X,ES16.9))') 'smpds',   self%smpds
        do s = 1, self%nstates
            write(funit,'(A,1X,I0,1X,I0)') 'ncarried_state', s, self%ncarried_state(s)
        enddo
        write(funit,'(A)') 'end'
        call fclose(funit)
        call simple_rename(tmpname, fname)
        call tmpname%kill
    end subroutine write_bundle

    !> parse a bundle manifest; status /= 0 with a message on any defect
    subroutine read_bundle( self, fname, status, msg )
        class(carried_bundle), intent(inout) :: self
        class(string),         intent(in)    :: fname
        integer,               intent(out)   :: status
        character(len=*),      intent(out)   :: msg
        character(len=XLONGSTRLEN) :: line
        character(len=64)          :: key
        integer                    :: funit, io_stat, s, cnt, nboxes, nseen
        logical                    :: l_end, l_states, l_boxes, l_smpds
        call self%kill
        l_states = .false.
        l_boxes  = .false.
        l_smpds  = .false.
        status  = 1
        msg     = ''
        l_end   = .false.
        nseen   = 0
        if( .not. file_exists(fname) )then
            msg = 'carried bundle manifest is missing: '//fname%to_char()
            return
        endif
        call fopen(funit, file=fname, status='OLD', action='READ', iostat=io_stat)
        if( io_stat /= 0 )then
            msg = 'carried bundle manifest is unreadable'
            return
        endif
        read(funit,'(A)',iostat=io_stat) line
        if( io_stat /= 0 .or. trim(line) /= BUNDLE_SCHEMA )then
            msg = 'not a carried bundle manifest'
            call fclose(funit)
            return
        endif
        do
            read(funit,'(A)',iostat=io_stat) line
            if( io_stat /= 0 ) exit
            if( len_trim(line) == 0 ) cycle
            read(line,*,iostat=io_stat) key
            if( io_stat /= 0 ) exit
            select case(trim(key))
                case('run_id');            read(line,*,iostat=io_stat) key, self%run_id
                case('parent_run');        read(line,*,iostat=io_stat) key, self%parent_run
                case('route');             read(line,*,iostat=io_stat) key, self%route
                case('smpds')
                    if( l_boxes .and. .not. l_smpds )then
                        l_smpds = .true.
                        allocate(self%smpds(size(self%boxes)))
                        read(line,*,iostat=io_stat) key, self%smpds
                    else
                        io_stat = 1
                    endif
                case('weighting');         read(line,*,iostat=io_stat) key, self%weighting
                case('wset');              read(line,*,iostat=io_stat) key, self%wset_id
                case('sigma2_generation'); read(line,*,iostat=io_stat) key, self%sigma2_generation
                case('nrows');             read(line,*,iostat=io_stat) key, self%nrows
                case('nstates')
                    if( l_states ) io_stat = 1
                    if( io_stat == 0 ) read(line,*,iostat=io_stat) key, self%nstates
                    l_states = .true.
                    if( io_stat == 0 .and. self%nstates >= 1 .and. self%nstates <= MAXS )then
                        allocate(self%ncarried_state(self%nstates), source=-1)
                    else
                        io_stat = 1
                    endif
                case('boxes')
                    if( l_boxes ) io_stat = 1
                    if( io_stat == 0 ) read(line,*,iostat=io_stat) key, nboxes
                    l_boxes = .true.
                    if( io_stat == 0 .and. nboxes >= 1 .and. nboxes <= 2 )then
                        allocate(self%boxes(nboxes))
                        read(line,*,iostat=io_stat) key, nboxes, self%boxes
                    else
                        io_stat = 1
                    endif
                case('ncarried_state')
                    read(line,*,iostat=io_stat) key, s, cnt
                    if( io_stat == 0 )then
                        if( .not. allocated(self%ncarried_state) )then
                            io_stat = 1
                        else if( s < 1 .or. s > self%nstates )then
                            io_stat = 1
                        else
                            self%ncarried_state(s) = cnt
                            nseen = nseen + 1
                        endif
                    endif
                case('end')
                    l_end = .true.
                    exit
                case DEFAULT
                    io_stat = 1
            end select
            if( io_stat /= 0 ) exit
        enddo
        call fclose(funit)
        if( io_stat /= 0 .or. .not. l_end )then
            msg = 'corrupt or truncated carried bundle manifest'
        else if( len_trim(self%run_id) == 0 .or. self%nrows < 1 .or. .not. l_states .or. .not. l_boxes .or. &
            &.not. l_smpds .or. self%sigma2_generation < 1_8 )then
            msg = 'incomplete carried bundle manifest'
        else if( nseen /= self%nstates )then
            msg = 'carried bundle state counts are incomplete'
        else if( trim(self%route) /= 'first' .and. trim(self%route) /= 'carried' )then
            msg = 'carried bundle route is unknown'
        else if( any(self%smpds <= 0.) )then
            msg = 'carried bundle sampling is invalid'
        else if( any(self%ncarried_state < 0) .or. sum(self%ncarried_state) < 1 )then
            msg = 'carried bundle particle counts are invalid'
        else
            status = 0
        endif
        if( status /= 0 ) call self%kill
    end subroutine read_bundle

    !> the carried store the bundle describes, its sets in dir
    function bundle_store( self, dir ) result( store )
        class(carried_bundle), intent(in) :: self
        class(string),         intent(in) :: dir
        type(frozen_accum) :: store
        call store%new(self%run_id, self%nrows, self%nrows, self%ncarried_state, carried=.true.)
        store%weighting = self%weighting
        store%wset_id   = self%wset_id
        call store%set_dir(dir)
    end function bundle_store

    !> every set (state x box) of the bundle in dir is complete and bound to it, and the
    !! membership file has the bundle's row count: headers and sizes only
    subroutine validate_bundle( self, dir, status, msg )
        class(carried_bundle), intent(in)  :: self
        class(string),         intent(in)  :: dir
        integer,               intent(out) :: status
        character(len=*),      intent(out) :: msg
        type(frozen_accum)   :: store
        integer, allocatable :: states(:)
        integer              :: s, b
        store = self%store(dir)
        do s = 1, self%nstates
            do b = 1, size(self%boxes)
                call store%set_status(s, self%boxes(b), self%smpds(b), status, msg)
                if( status /= 0 )then
                    msg = 'carried bundle: '//trim(msg)
                    call store%kill
                    return
                endif
            enddo
        enddo
        call store%kill
        call read_carried_membership(dir//'/'//refine3D_carried_membership_fname(), self%nrows, states, status)
        if( status /= 0 )then
            msg = 'carried bundle membership is missing or does not have the bundle''s rows'
            return
        endif
        do s = 1, self%nstates
            if( count(states == s) /= self%ncarried_state(s) )then
                status = 1
                msg    = 'carried bundle membership disagrees with its particle counts'
                return
            endif
        enddo
        status = 0
        msg    = ''
    end subroutine validate_bundle

    subroutine kill_bundle( self )
        class(carried_bundle), intent(inout) :: self
        self%run_id     = ''
        self%parent_run = ''
        self%route      = ''
        self%nstates    = 0
        self%nrows      = 0
        if( allocated(self%boxes) )          deallocate(self%boxes)
        if( allocated(self%smpds) )          deallocate(self%smpds)
        if( allocated(self%ncarried_state) ) deallocate(self%ncarried_state)
        self%weighting = ''
        self%wset_id   = 0_8
        self%sigma2_generation = 0_8
    end subroutine kill_bundle

    ! MEMBERSHIP

    !> the rows inside a carried bundle's sums: one int32 state label per row (0: not inside),
    !! written through a temporary name
    subroutine write_carried_membership( fname, states )
        class(string), intent(in) :: fname
        integer,       intent(in) :: states(:)
        type(string) :: tmpname
        integer      :: funit, io_stat
        tmpname = fname//'.tmp'
        call del_file(tmpname)
        call fopen(funit, file=tmpname, status='REPLACE', action='WRITE', access='STREAM', iostat=io_stat)
        call fileiochk('write_carried_membership opening '//tmpname%to_char(), io_stat)
        write(funit) int(states, kind=4)
        call fclose(funit)
        call simple_rename(tmpname, fname)
        call tmpname%kill
    end subroutine write_carried_membership

    !> the membership of nrows rows; status /= 0 when the file is missing or of another size
    subroutine read_carried_membership( fname, nrows, states, status )
        class(string),        intent(in)               :: fname
        integer,              intent(in)               :: nrows
        integer,              allocatable, intent(out) :: states(:)
        integer,              intent(out)              :: status
        integer(kind=4), allocatable :: buf(:)
        integer                      :: funit, io_stat
        status = 1
        if( nrows < 1 ) return
        if( fname_size(fname) /= 4_8 * int(nrows,8) ) return
        call fopen(funit, file=fname, status='OLD', action='READ', access='STREAM', iostat=io_stat)
        if( io_stat /= 0 ) return
        allocate(buf(nrows))
        read(funit, iostat=io_stat) buf
        call fclose(funit)
        if( io_stat /= 0 ) return
        allocate(states(nrows))
        states = int(buf)
        if( any(states < 0) ) return
        status = 0
    end subroutine read_carried_membership

end module simple_frozen_accum
