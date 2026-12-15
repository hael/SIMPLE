!@descr: the trailing chain of one refine3D run, held by its PCG master: each state's even/odd raw records
! The records are those a chain half file holds (pack_raw_records), blended with the file path's arithmetic
! (add_raw_records) and written at the run's end with the bytes, manifest and provenance record the last
! trailing iteration that published the pair would have written.
module simple_rec_trail_store
use simple_core_module_api
use simple_reconstructor,       only: reconstructor
use simple_refine3D_provenance, only: provenance_stamp
implicit none

public :: rec_trail_store, run_all_rec_trail_store_tests, rec_trail_half_bytes
private
#include "simple_local_flags.inc"

!> one half's raw records and the header they are written with
type :: chain_half
    integer, allocatable :: lens(:,:)
    complex, allocatable :: bpack(:)
    real,    allocatable :: dpack(:)
    real(dp)             :: mass       = 0._dp
    integer(int64)       :: wset_id(2) = 0_int64
    integer              :: nptcls     = 0, box = 0, boxpd = 0, padf = 0, lims(3,2) = 0
    real                 :: smpd       = 0.
    character(len=256)   :: provenance = ''
    logical              :: l_set      = .false.
end type chain_half

!> a state's pair, the manifest that publishes it and its provenance record as of its publication
type :: chain_state
    type(chain_half)       :: halves(2)
    type(provenance_stamp) :: stamp
    integer(int64)         :: wset_id(2) = 0_int64
    integer                :: gen        = 0, ncontrib = 0, box = 0, nptcls = 0, nstates = 0
    real                   :: smpd       = 0., mrep = 0.
    logical                :: l_published = .false.
end type chain_state

type :: rec_trail_store
    private
    type(chain_state), allocatable :: states(:)
    integer                        :: nstates = 0
  contains
    procedure :: new
    procedure :: holds
    procedure :: compatible
    procedure :: drop
    procedure :: get_gen
    procedure :: get_mrep
    procedure :: put_half
    procedure :: add_half
    procedure :: publish
    procedure :: write_half
    procedure :: write
    procedure :: kill
end type rec_trail_store

interface
    !> white-box tests (submodule simple_rec_trail_store_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_rec_trail_store_tests()
    end subroutine run_all_rec_trail_store_tests
end interface

contains

    subroutine new( self, nstates )
        class(rec_trail_store), intent(inout) :: self
        integer,                intent(in)    :: nstates
        call self%kill
        if( nstates < 1 ) THROW_HARD('a trailing chain store needs a state; new')
        allocate(self%states(nstates))
        self%nstates = nstates
    end subroutine new

    !> the store holds a published pair of state
    logical function holds( self, state )
        class(rec_trail_store), intent(in) :: self
        integer,                intent(in) :: state
        holds = .false.
        if( state < 1 .or. state > self%nstates ) return
        holds = self%states(state)%l_published
    end function holds

    !> the held pair of state may be blended at this geometry and identity: what a chain file on disk is checked
    !! for (a crop no larger, the same field of view, provenance, weight set and state layout)
    logical function compatible( self, state, box, smpd, provenance, wset_id, nstates ) result( l_ok )
        class(rec_trail_store), intent(in) :: self
        integer,                intent(in) :: state, box, nstates
        real,                   intent(in) :: smpd
        character(len=*),       intent(in) :: provenance
        integer(int64),         intent(in) :: wset_id(2)
        real    :: fov_chain, fov_cur
        integer :: eo
        l_ok = .false.
        if( .not. self%holds(state) ) return
        if( self%states(state)%nstates /= nstates .or. any(self%states(state)%wset_id /= wset_id) ) return
        do eo = 1, 2
            associate( h => self%states(state)%halves(eo) )
                if( .not. h%l_set ) return
                if( h%box > box .or. h%padf /= OSMPL_PAD_FAC .or. h%boxpd /= h%padf * h%box ) return
                fov_chain = real(h%box) * h%smpd
                fov_cur   = real(box) * smpd
                if( abs(fov_chain - fov_cur) > 1.0e-4 * fov_cur ) return
                if( trim(h%provenance) /= trim(provenance) ) return
                if( any(h%wset_id /= wset_id) ) return
            end associate
        enddo
        l_ok = .true.
    end function compatible

    subroutine drop( self, state )
        class(rec_trail_store), intent(inout) :: self
        integer,                intent(in)    :: state
        integer :: eo
        if( state < 1 .or. state > self%nstates ) return
        do eo = 1, 2
            call kill_half(self%states(state)%halves(eo))
        enddo
        self%states(state)%l_published = .false.
        self%states(state)%gen         = 0
        call self%states(state)%stamp%kill
    end subroutine drop

    integer function get_gen( self, state )
        class(rec_trail_store), intent(in) :: self
        integer,                intent(in) :: state
        if( .not. self%holds(state) ) THROW_HARD('no trailing chain held for this state; get_gen')
        get_gen = self%states(state)%gen
    end function get_gen

    !> M(s), the mass the held pair represents, as its manifest reads it back
    real function get_mrep( self, state )
        class(rec_trail_store), intent(in) :: self
        integer,                intent(in) :: state
        if( .not. self%holds(state) ) THROW_HARD('no trailing chain held for this state; get_mrep')
        get_mrep = self%states(state)%mrep
    end function get_mrep

    !> recop's open accumulators become half eo (0 even, 1 odd) of state, with the header a chain half file carries
    subroutine put_half( self, state, eo, recop, nptcls, mass, wset_id, provenance )
        class(rec_trail_store), intent(inout) :: self
        integer,                intent(in)    :: state, eo, nptcls
        class(reconstructor),   intent(in)    :: recop
        real(dp),               intent(in)    :: mass
        integer(int64),         intent(in)    :: wset_id(2)
        character(len=*),       intent(in)    :: provenance
        if( state < 1 .or. state > self%nstates .or. eo < 0 .or. eo > 1 ) THROW_HARD('invalid chain half; put_half')
        if( nptcls < 0 .or. mass < 0._dp ) THROW_HARD('invalid chain half population; put_half')
        associate( h => self%states(state)%halves(eo+1) )
            call kill_half(h)
            ! a half without contributors is a header alone, as on disk
            if( nptcls > 0 )then
                call recop%pack_raw_records(h%lims, h%lens, h%bpack, h%dpack, h%box, h%boxpd, h%padf, h%smpd)
            else
                h%lims  = recop%lims3
                h%box   = recop%box
                h%boxpd = recop%boxpd
                h%padf  = recop%padf
                h%smpd  = recop%smpd
            endif
            h%nptcls     = nptcls
            h%mass       = mass
            h%wset_id    = wset_id
            h%provenance = provenance
            h%l_set      = .true.
        end associate
    end subroutine put_half

    !> adds weight times half eo of the held pair of state into recop's open accumulators; nptcls and mass are the
    !! half's header values, rt_sum the seconds of the summation
    subroutine add_half( self, state, eo, recop, weight, nptcls, mass, rt_sum )
        use simple_timer, only: clock_count, clock_seconds_since
        class(rec_trail_store), intent(in)    :: self
        integer,                intent(in)    :: state, eo
        class(reconstructor),   intent(inout) :: recop
        real,                   intent(in)    :: weight
        integer,                intent(out)   :: nptcls
        real(dp), optional,     intent(out)   :: mass
        real(dp), optional,     intent(out)   :: rt_sum
        integer(timer_int_kind) :: t_sum
        ! may run for both halves at once: the clock calls hold no module state
        if( .not. self%holds(state) ) THROW_HARD('no trailing chain held for this state; add_half')
        if( eo < 0 .or. eo > 1 ) THROW_HARD('invalid chain half; add_half')
        if( present(rt_sum) ) rt_sum = 0._dp
        associate( h => self%states(state)%halves(eo+1) )
            nptcls = h%nptcls
            if( present(mass) ) mass = h%mass
            if( h%nptcls > 0 )then
                if( present(rt_sum) ) t_sum = clock_count()
                call recop%add_raw_records(h%lims, h%lens, h%bpack, h%dpack, weight)
                if( present(rt_sum) ) rt_sum = clock_seconds_since(t_sum)
            endif
        end associate
    end subroutine add_half

    !> both halves of state are in place: the numbers its manifest records and its provenance stamp
    subroutine publish( self, state, gen, box, smpd, nptcls, nstates, mrep, ncontrib, wset_id, stamp )
        class(rec_trail_store), intent(inout) :: self
        integer,                intent(in)    :: state, gen, box, nptcls, nstates, ncontrib
        real,                   intent(in)    :: smpd, mrep
        integer(int64),         intent(in)    :: wset_id(2)
        type(provenance_stamp), intent(in)    :: stamp
        if( state < 1 .or. state > self%nstates ) THROW_HARD('invalid chain state; publish')
        if( .not. (self%states(state)%halves(1)%l_set .and. self%states(state)%halves(2)%l_set) ) &
            &THROW_HARD('a chain pair is published with both halves; publish')
        if( mrep < 0. ) THROW_HARD('negative represented population; publish')
        self%states(state)%gen         = gen
        self%states(state)%box         = box
        self%states(state)%smpd        = smpd
        self%states(state)%nptcls      = nptcls
        self%states(state)%nstates     = nstates
        self%states(state)%mrep        = mrep
        self%states(state)%ncontrib    = ncontrib
        self%states(state)%wset_id     = wset_id
        self%states(state)%stamp       = stamp
        self%states(state)%l_published = .true.
    end subroutine publish

    !> half eo of state as a chain half file (part 1 of 1)
    subroutine write_half( self, state, eo, fname )
        use simple_reconstructor, only: write_raw_records
        class(rec_trail_store), intent(in) :: self
        integer,                intent(in) :: state, eo
        class(string),          intent(in) :: fname
        if( state < 1 .or. state > self%nstates .or. eo < 0 .or. eo > 1 ) THROW_HARD('invalid chain half; write_half')
        associate( h => self%states(state)%halves(eo+1) )
            if( .not. h%l_set ) THROW_HARD('no chain half to write; write_half')
            if( h%nptcls > 0 )then
                call write_raw_records(fname, state, eo, 1, 1, h%nptcls, h%provenance, h%mass, h%wset_id, h%box, &
                    &h%boxpd, h%padf, h%lims, h%smpd, h%lens, h%bpack, h%dpack)
            else
                call write_header_only(h)
            endif
        end associate

    contains

        subroutine write_header_only( h )
            type(chain_half), intent(in) :: h
            integer, allocatable :: lens0(:,:)
            complex :: b0(0)
            real    :: d0(0)
            allocate(lens0(h%lims(2,1):h%lims(2,2),h%lims(3,1):h%lims(3,2)), source=0)
            call write_raw_records(fname, state, eo, 1, 1, 0, h%provenance, h%mass, h%wset_id, h%box, h%boxpd, h%padf, &
                &h%lims, h%smpd, lens0, b0, d0)
            deallocate(lens0)
        end subroutine write_header_only

    end subroutine write_half

    !> every published pair to disk as the master's last trailing iteration that published it would have left it: the
    !! manifest deleted, both halves written, the manifest written last, then the chain's provenance record
    subroutine write( self )
        use simple_trail_chain_manifest, only: trail_chain_manifest
        use simple_refine3D_fnames,      only: refine3D_rec_trail_accum_fname, refine3D_rec_trail_manifest_fname
        use simple_refine3D_provenance,  only: publish_stamped_provenance
        use simple_string_utils,         only: log_item, fmt_dec
        class(rec_trail_store), intent(in) :: self
        type(trail_chain_manifest) :: man
        type(string)               :: manifest, files(3)
        integer(int64)             :: sizes(4)
        integer(timer_int_kind)    :: t_write
        integer                    :: state, io_stat
        do state = 1, self%nstates
            if( .not. self%holds(state) ) cycle
            t_write  = tic()
            manifest = refine3D_rec_trail_manifest_fname(state)
            files(1) = manifest
            files(2) = refine3D_rec_trail_accum_fname(state, 'even')
            files(3) = refine3D_rec_trail_accum_fname(state, 'odd')
            call del_file(manifest)
            call self%write_half(state, 0, files(2))
            call self%write_half(state, 1, files(3))
            sizes = 0_int64
            inquire(file=files(2)%to_char(), size=sizes(1))
            inquire(file=files(3)%to_char(), size=sizes(2))
            associate( s => self%states(state) )
                call man%new(s%box, s%smpd, s%nptcls, s%nstates, state, s%gen, sizes, s%mrep, s%ncontrib, s%wset_id)
            end associate
            call man%write(manifest, io_stat)
            if( io_stat /= 0 ) THROW_WARN('failed to write the PCG trailing chain manifest; the chain will be re-seeded')
            if( io_stat == 0 ) call publish_stamped_provenance(self%states(state)%stamp, manifest, files)
            call man%kill
            write(logfhandle,'(A)') log_item('PCG TRAIL STORE', 'state '//int2str(state)//', chain pair written '//&
                &'at the end of the run, generation '//int2str(self%states(state)%gen)//', '//&
                &fmt_dec(real(toc(t_write)), 2)//' s')
        enddo
        call manifest%kill
        call files(1)%kill
        call files(2)%kill
        call files(3)%kill
    end subroutine write

    subroutine kill( self )
        class(rec_trail_store), intent(inout) :: self
        integer :: state, eo
        if( allocated(self%states) )then
            do state = 1, size(self%states)
                do eo = 1, 2
                    call kill_half(self%states(state)%halves(eo))
                enddo
                call self%states(state)%stamp%kill
            enddo
            deallocate(self%states)
        endif
        self%nstates = 0
    end subroutine kill

    subroutine kill_half( h )
        type(chain_half), intent(inout) :: h
        if( allocated(h%lens)  ) deallocate(h%lens)
        if( allocated(h%bpack) ) deallocate(h%bpack)
        if( allocated(h%dpack) ) deallocate(h%dpack)
        h%nptcls     = 0
        h%mass       = 0._dp
        h%wset_id    = 0_int64
        h%l_set      = .false.
        h%provenance = ''
    end subroutine kill_half

    !> the most bytes one half of a state's chain holds at the box: the row lengths and, every row kept whole, the
    !! packed right-hand side and density
    integer(int64) function rec_trail_half_bytes( box, smpd ) result( b )
        use simple_rec_lattice, only: rec_lattice
        integer, intent(in) :: box
        real,    intent(in) :: smpd
        type(rec_lattice) :: lat
        integer(int64)    :: nyz
        call lat%new_lattice(box, smpd)
        nyz = int(lat%lims3(2,2) - lat%lims3(2,1) + 1, int64) * int(lat%lims3(3,2) - lat%lims3(3,1) + 1, int64)
        b   = 4_int64 * nyz + 12_int64 * int(lat%lims3(1,2) + 1, int64) * nyz
        call lat%kill_lattice
    end function rec_trail_half_bytes

end module simple_rec_trail_store
