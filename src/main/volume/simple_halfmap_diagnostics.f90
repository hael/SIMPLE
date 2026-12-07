!@descr: half-map FSC, cFAR and resolution diagnostics of the reconstruction, and the support-provenance sidecar
module simple_halfmap_diagnostics
use simple_core_module_api
use simple_parameters, only: parameters
use simple_image,      only: image
use simple_fsc,        only: fsc_area_score_result
use simple_string_utils, only: fmt_dec, log_item
implicit none

public :: halfmap_diagnostics_result, evaluate_halfmap_pair, write_halfmap_diagnostics
public :: write_base_halfmap_fsc
public :: support_provenance_fname, write_support_provenance, read_support_provenance
public :: copy_support_provenance, rename_support_provenance, remove_support_provenance
private
#include "simple_local_flags.inc"

! cFAR cone construction shared by every half-map diagnostic site
integer, parameter :: CFAR_NDIRS               = 256
real,    parameter :: CFAR_CONE_HALF_ANGLE_DEG = 20.
real,    parameter :: CFAR_FSC_THRESHOLD       = 0.143
integer, parameter :: CFAR_MIN_COUNT           = 1
character(len=*), parameter :: FSC_MODE_UNKNOWN = 'support=unknown'

type :: halfmap_diagnostics_result
    real, allocatable  :: fsc(:)
    real               :: res_fsc05   = 0.
    real               :: res_fsc0143 = 0.
    real               :: cfar        = 0.
    character(len=200) :: fsc_mode    = FSC_MODE_UNKNOWN
  contains
    procedure :: kill => kill_halfmap_diagnostics_result
end type halfmap_diagnostics_result

contains

    ! Raw saved-half FSC only: preserves the startup fallback without adding mask or filtering policy.
    subroutine write_base_halfmap_fsc( even_file, odd_file, dims, smpd, fsc_file )
        use simple_fileio, only: arr2file
        type(string), intent(in) :: even_file, odd_file, fsc_file
        integer,      intent(in) :: dims(3)
        real,         intent(in) :: smpd
        class(image), allocatable :: even, odd
        real,         allocatable :: fsc(:)
        allocate(even, odd)
        call even%new(dims, smpd)
        call odd%new(dims, smpd)
        call even%read(even_file)
        call odd%read(odd_file)
        allocate(fsc(even%get_lfny(1)), source=0.)
        call even%fft
        call odd%fft
        call even%fsc(odd, fsc)
        call arr2file(fsc, fsc_file)
        call even%kill
        call odd%kill
    end subroutine write_base_halfmap_fsc

    !> Evaluate the half-map FSC, cFAR, and Nyquist-clamped FSC=0.5/0.143 resolutions of one real-space
    !! pair as supplied. The solve support is reported alongside the curve.
    subroutine evaluate_halfmap_pair( params, state, even, odd, diagnostics, support_kind, with_cfar )
        class(parameters),                intent(in)           :: params
        integer,                          intent(in)           :: state
        class(image),                     intent(in)           :: even, odd
        type(halfmap_diagnostics_result), intent(out)          :: diagnostics
        character(len=*),                 optional, intent(in) :: support_kind
        logical,                          optional, intent(in) :: with_cfar
        logical                     :: l_cfar
        type(image)                 :: work_even, work_odd
        type(fsc_area_score_result) :: cones
        real, allocatable           :: res(:)
        integer                     :: nyq
        nyq = even%get_filtsz()
        diagnostics%fsc_mode = 'support=as supplied'
        if( present(support_kind) ) diagnostics%fsc_mode = 'support='//trim(support_kind)
        call work_even%copy(even)
        call work_odd%copy(odd)
        allocate(diagnostics%fsc(nyq), source=0.)
        l_cfar = .true.
        if( present(with_cfar) ) l_cfar = with_cfar
        if( l_cfar )then
            ! The cone calculation also puts the work maps in Fourier space.
            call cones%new(work_even, CFAR_NDIRS, CFAR_CONE_HALF_ANGLE_DEG, CFAR_FSC_THRESHOLD, CFAR_MIN_COUNT)
            call cones%calc_fsc_area_score(work_even, work_odd)
            diagnostics%cfar = cones%cfar
            write(logfhandle,'(A)') log_item('FSC (STATE '//int2str(state)//')', &
                &trim(diagnostics%fsc_mode)//', cFAR '//fmt_dec(cones%cfar, 4))
            call cones%kill
        else
            call work_even%fft
            call work_odd%fft
        endif
        call work_even%fsc(work_odd, diagnostics%fsc)
        res = get_resarr(params%box_crop, params%smpd_crop)
        call get_resolution(diagnostics%fsc, res, diagnostics%res_fsc05, diagnostics%res_fsc0143)
        diagnostics%res_fsc05   = max(diagnostics%res_fsc05,   2. * params%smpd_crop)
        diagnostics%res_fsc0143 = max(diagnostics%res_fsc0143, 2. * params%smpd_crop)
        call work_even%kill
        call work_odd%kill
        deallocate(res)
    end subroutine evaluate_halfmap_pair

    !> Write the half-map resolution text report to an explicit filename; filename selection stays
    !! with the workflow caller.
    subroutine write_halfmap_diagnostics( diagnostics, box, smpd, fname )
        class(halfmap_diagnostics_result), intent(in) :: diagnostics
        integer,                           intent(in) :: box
        real,                              intent(in) :: smpd
        class(string),                     intent(in) :: fname
        real, allocatable :: res(:)
        integer           :: k, fnr
        if( .not. allocated(diagnostics%fsc) ) THROW_HARD('No half-map FSC available to write')
        res = get_resarr(box, smpd)
        call fopen(fnr, FILE=fname, STATUS='REPLACE', action='WRITE')
        do k = 1, min(size(res), size(diagnostics%fsc))
            write(fnr,'(A,1X,F6.2,1X,A,1X,F7.3)') &
                &'>>> RESOLUTION:', res(k), '>>> CORRELATION:', diagnostics%fsc(k)
        end do
        write(fnr,'(A,1X,F6.2)') '>>> RESOLUTION AT FSC=0.500 DETERMINED TO:', diagnostics%res_fsc05
        write(fnr,'(A,1X,F6.2)') '>>> RESOLUTION AT FSC=0.143 DETERMINED TO:', diagnostics%res_fsc0143
        write(fnr,'(A,1X,F6.2)') '>>> CONICAL FSC AREA RATIO (cFAR) SCORE  :', diagnostics%cfar
        write(fnr,'(A,1X,A)')    '>>> FSC MODE                             :', trim(diagnostics%fsc_mode)
        call fclose(fnr)
        deallocate(res)
    end subroutine write_halfmap_diagnostics

    ! DIAGNOSTIC LIFECYCLE

    !> Support-provenance sidecar of a shipped state volume (<vol>_support.txt):
    !! the pair's support and solve kind. Postprocess skips its FSC weighting for the regularized kind,
    !! whose prior already did it.
    function support_provenance_fname( volname ) result( fname )
        type(string), intent(in) :: volname
        type(string) :: fname
        fname = swap_suffix(add2fbody(volname, MRC_EXT, '_support'), TXT_EXT, MRC_EXT)
    end function support_provenance_fname

    subroutine write_support_provenance( volname, l_constrained, solve_kind, support_kind, atomic_prior, frozen, current_density )
        type(string),     intent(in)           :: volname
        logical,          intent(in)           :: l_constrained
        character(len=*), intent(in)           :: solve_kind
        character(len=*), optional, intent(in) :: support_kind
        character(len=*), optional, intent(in) :: atomic_prior  !< e.g. 'lambda_rel=0.50 natoms=23000' (atm_prior=yes)
        logical,          optional, intent(in) :: current_density
        logical,          optional, intent(in) :: frozen       !< native envelope installed in the base solve and kept on disk
        type(string)      :: fname
        character(len=16) :: support_kind_here
        integer           :: funit
        select case( trim(solve_kind) )
            case( 'base', 'regularized' )
            case default
                THROW_HARD('invalid solve kind for the support provenance sidecar')
        end select
        fname = support_provenance_fname(volname)
        support_kind_here = merge('density', 'sphere ', l_constrained)
        if( present(support_kind) ) support_kind_here = trim(support_kind)
        select case(trim(support_kind_here))
            case('none','sphere','density','nu','order','explicit')
            case default
                THROW_HARD('invalid support kind for the support provenance sidecar')
        end select
        call fopen(funit, file=fname, status='replace', action='write')
        write(funit,'(A)') 'solve_support='//trim(support_kind_here)
        write(funit,'(A)') 'solve_kind='//trim(solve_kind)
        if( present(frozen) )then
            if( frozen ) write(funit,'(A)') 'frozen_support=yes'
        endif
        if( present(current_density) ) write(funit,'(A,L1)') 'current_density_skirt=', current_density
        if( present(atomic_prior)  ) write(funit,'(A)') 'atomic_prior='//trim(atomic_prior)
        call fclose(funit)
        call fname%kill
    end subroutine write_support_provenance

    subroutine read_support_provenance( volname, l_constrained, l_found, solve_kind, l_kind_found, &
        &support_kind, frozen, current_density, atomic )
        type(string),               intent(in)            :: volname
        logical,                    intent(out)           :: l_constrained, l_found
        character(len=*),           optional, intent(out) :: solve_kind
        logical,                    optional, intent(out) :: l_kind_found
        character(len=*),           optional, intent(out) :: support_kind
        logical,                    optional, intent(out) :: frozen, atomic
        integer,                    optional, intent(out) :: current_density
        type(string)      :: fname
        character(len=64) :: line
        character(len=16) :: support_here
        integer           :: funit, io_stat
        l_constrained = .false.
        l_found       = .false.
        support_here  = ''
        if( present(current_density) ) current_density = -1
        if( present(atomic) ) atomic = .false.
        if( present(frozen) ) frozen = .false.
        if( present(solve_kind) )   solve_kind   = ''
        if( present(l_kind_found) ) l_kind_found = .false.
        if( present(support_kind) ) support_kind = ''
        fname = support_provenance_fname(volname)
        if( .not. file_exists(fname) )then
            call fname%kill
            return
        endif
        call fopen(funit, file=fname, status='old', action='read')
        do
            read(funit,'(A)',iostat=io_stat) line
            if( io_stat /= 0 ) exit
            if( index(line, 'solve_support=') == 1 )then
                support_here = adjustl(line(len('solve_support=')+1:))
                l_found = .true.
                select case(trim(support_here))
                    case('none','sphere')
                        l_constrained = .false.
                    case('density','nu','order','explicit')
                        l_constrained = .true.
                    case default
                        l_found = .false.
                        l_constrained = .false.
                        support_here = ''
                end select
                if( present(support_kind) ) support_kind = support_here
            else if( index(line, 'atomic_prior=') == 1 )then
                if( present(atomic) ) atomic = .true.
            else if( trim(line) == 'current_density_skirt=T' .or. trim(line) == 'current_density_skirt=F' )then
                if( present(current_density) ) current_density = merge(1,0,trim(line) == 'current_density_skirt=T')
            else if( trim(line) == 'frozen_support=yes' )then
                if( present(frozen) ) frozen = .true.
            else if( index(line, 'solve_kind=') == 1 )then
                if( present(solve_kind) ) solve_kind = adjustl(line(len('solve_kind=')+1:))
                if( present(l_kind_found) ) l_kind_found = .true.
            endif
        enddo
        call fclose(funit)
        call fname%kill
        ! NU and order were only ever installed by the frozen native solve. Older density
        ! records can also name lagged iterative support, whose on-disk mask has since advanced.
        if( present(frozen) ) frozen = support_here == 'nu' .or. support_here == 'order' .or. &
            &(frozen .and. support_here == 'density')
    end subroutine read_support_provenance

    !> The volume and its sidecar are one artifact: every copy, rename or
    !! fresh write of a state volume goes through these so no valid map loses
    !! its provenance and no stale sidecar survives beside a map that has none
    !! (stage snapshots, final copies, start volumes)
    subroutine copy_support_provenance( src_vol, dest_vol )
        type(string), intent(in) :: src_vol, dest_vol
        type(string) :: src, dest
        src  = support_provenance_fname(src_vol)
        dest = support_provenance_fname(dest_vol)
        if( file_exists(src) )then
            call simple_copy_file(src, dest)
        else if( file_exists(dest) )then
            call del_file(dest)
        endif
        call src%kill
        call dest%kill
    end subroutine copy_support_provenance

    subroutine rename_support_provenance( src_vol, dest_vol )
        type(string), intent(in) :: src_vol, dest_vol
        type(string) :: src, dest
        src  = support_provenance_fname(src_vol)
        dest = support_provenance_fname(dest_vol)
        if( file_exists(src) )then
            call simple_rename(src, dest)
        else if( file_exists(dest) )then
            call del_file(dest)
        endif
        call src%kill
        call dest%kill
    end subroutine rename_support_provenance

    subroutine remove_support_provenance( vol )
        type(string), intent(in) :: vol
        type(string) :: fname
        fname = support_provenance_fname(vol)
        if( file_exists(fname) ) call del_file(fname)
        call fname%kill
    end subroutine remove_support_provenance

    subroutine kill_halfmap_diagnostics_result( self )
        class(halfmap_diagnostics_result), intent(inout) :: self
        if( allocated(self%fsc) ) deallocate(self%fsc)
        self%res_fsc05   = 0.
        self%res_fsc0143 = 0.
        self%cfar        = 0.
        self%fsc_mode    = FSC_MODE_UNKNOWN
    end subroutine kill_halfmap_diagnostics_result

end module simple_halfmap_diagnostics
