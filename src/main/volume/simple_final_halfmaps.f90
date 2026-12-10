!@descr: a particle final's measurement: the mask, the four FSC curves of the full-box pair and their record
! RELION's postprocessing measurement: the mask M of
! the full-box average or the explicit mskfile, the unmasked, masked, randomized and corrected curves, the record
! (TSV) that binds them to the published files, and its validation. Under automsk=nu M is the last refinement's
! nu envelope, kept before the final's reconstructions, and the working solve keeps the density support.
module simple_final_halfmaps
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
use, intrinsic :: iso_fortran_env, only: iostat_end, int64
use simple_core_module_api
use simple_defs_solve3D, only: FINAL_FSC_SUFFIX, FINAL_MASK_SUFFIX, FINAL_RESOLUTION_FBODY
use simple_image,        only: image
use simple_image_msk,    only: image_msk
use simple_parameters,   only: parameters
use simple_imghead,      only: MrcImgHead, MRCHEADSZ, MRC_MODE_FLOAT32
use simple_syslib,       only: simple_atomic_replace
use simple_string_utils, only: fmt_dec, log_item
implicit none
private
public :: final_measurement, build_final_mask, final_window_on_mask, final_voxel_digest
public :: publish_final_fsc, reset_final_halfmaps, final_fsc_valid, find_final_record, read_final_record
public :: remove_stale_final_names, retain_final_nu_envelopes, read_final_nu_envelope
public :: fsc_curve_digest
#include "simple_local_flags.inc"

character,        parameter :: TAB = achar(9)
character(len=*), parameter :: FINAL_FSC_COLUMNS = 'frequency_A^-1'//TAB//'resolution_A'//TAB//'unmasked'//TAB// &
    &'masked'//TAB//'randomized'//TAB//'corrected'
character(len=*), parameter :: EVEN_SUFFIX = '_even.mrc', ODD_SUFFIX = '_odd.mrc'
! the final's displays, written only with postprocess=yes
character(len=*), parameter :: DISPLAY_SUFFIXES(2) = [character(len=24) :: PPROC_SUFFIX//MRC_EXT, &
    &PPROC_SUFFIX//MIRR_SUFFIX//MRC_EXT]
real,             parameter :: FINAL_FSC_TOL = 2.e-6 !< the scorer's same-seed tolerance (A2)

!> One state's measurement at a particle final: made by measure, read by the master, staged last by stage
type :: final_measurement
    private
    type(image)        :: mask
    real, allocatable  :: u(:), t(:), n(:), c(:)
    character(len=16)  :: origin = 'none'
    integer            :: state = 0, box = 0, onset = 0, status = -1, shell_read = 0
    real               :: smpd = 0., envmsklp = 0., mskdiam = 0.
    logical            :: l_mask = .false., l_warning = .false.
    integer(int64)     :: average_digest = 0_int64, mask_digest = 0_int64
    real               :: bfac = 0., bfac_from = 0., bfac_to = 0. !< the displays' B and its fit range (A)
    character(len=32)  :: bfac_source = ''                        !< empty: no display (B fields NA)
    ! the working solve's support: M, or the density support beside an nu envelope M
    type(image)        :: support
    character(len=16)  :: support_origin = 'none'
    logical            :: l_support      = .false.
    integer(int64)     :: support_digest = 0_int64
    character(len=256) :: mask_source    = 'NA'                   !< the refinement envelope an nu envelope M was resampled from
  contains
    procedure :: measure
    procedure :: has_support
    procedure :: get_support
    procedure :: get_support_origin
    procedure :: get_corrected
    procedure :: window_is_support
    procedure :: mask_digest_text
    procedure :: support_digest_text
    procedure :: log_check
    procedure :: display_inputs
    procedure :: set_display
    procedure :: stage
    procedure :: kill => kill_measurement
end type final_measurement

contains

    function final_stem( state ) result( stem )
        integer, intent(in) :: state
        type(string) :: stem
        stem = FINAL_STATE_FBODY//int2str_pad(state,2)
    end function final_stem

    !> the digest of a volume's voxels, the float32 bit patterns in array order: the same for an image in memory
    !! and for the file it is written to
    integer(int64) function final_voxel_digest( vol ) result( digest )
        use simple_file_digest, only: digest_begin, digest_integer
        class(image), intent(in) :: vol
        real, allocatable :: vals(:,:,:)
        integer :: i, j, k
        vals   = vol%get_rmat()
        digest = digest_begin()
        do k = 1,size(vals,3)
            do j = 1,size(vals,2)
                do i = 1,size(vals,1)
                    call digest_integer(digest, transfer(vals(i,j,k), 0))
                enddo
            enddo
        enddo
    end function final_voxel_digest

    !> the mask M and the working solve's support: the explicit mskfile (values in [0,1] within 1e-6, clipped, a
    !! voxel above 0.5) or the conservative density envelope of the full-box average; origin is explicit or
    !! density_envelope
    subroutine build_final_mask( params, avg, mask, origin )
        class(parameters), intent(in)    :: params
        class(image),      intent(in)    :: avg
        class(image),      intent(inout) :: mask
        character(len=*),  intent(out)   :: origin
        real, allocatable :: vals(:,:,:)
        type(image_msk) :: envelope
        if( .not. params%mskfile%is_blank() )then
            call mask%new(avg%get_ldim(), avg%get_smpd())
            call mask%read_and_crop(params%mskfile, params%smpd, avg%get_box(), avg%get_smpd())
            vals = mask%get_rmat()
            if( minval(vals) < -1.e-6 .or. maxval(vals) > 1. + 1.e-6 ) &
                &THROW_HARD('explicit final mask has values outside [0,1]: '//params%mskfile%to_char())
            vals = min(1., max(0., vals))
            if( .not. any(vals > 0.5) ) THROW_HARD('explicit final mask has no voxel above 0.5: '//params%mskfile%to_char())
            call mask%set_rmat(vals, .false.)
            origin = 'explicit'
        else
            call envelope%automask3D(params, avg, .false., lp_override=params%envmsklp, l_report=.false.)
            call mask%copy(envelope)
            call envelope%kill_bimg
            call envelope%kill
            origin = 'density_envelope'
        endif
    end subroutine build_final_mask

    !> the working solve's window is its support when a usable one exists and it is the explicit mask or
    !! automsk is not no; otherwise the sphere
    pure logical function final_window_on_mask( automsk, origin, l_mask ) result( on_mask )
        character(len=*), intent(in) :: automsk, origin
        logical,          intent(in) :: l_mask
        on_mask = l_mask .and. (trim(origin) == 'explicit' .or. trim(automsk) /= 'no')
    end function final_window_on_mask

    !> The four curves of the full-box pair in M (a mask without a voxel above 0.5 is none: the unmasked curve),
    !! the pair and M written under the final stem; origin as build_final_mask returned it, or nu_envelope with its
    !! source and the density support beside it (without a support M is the working solve's support too)
    subroutine measure( self, params, state, even, odd, mask, origin, support, support_origin, mask_source )
        use simple_fsc,      only: phase_rand_fsc, fsc_correction_name
        use simple_defs_fsc, only: FSC_PHASE_SEED
        class(final_measurement),   intent(inout) :: self
        class(parameters),          intent(in)    :: params
        integer,                    intent(in)    :: state
        class(image),               intent(inout) :: even, odd
        class(image),               intent(in)    :: mask
        character(len=*),           intent(in)    :: origin
        class(image),     optional, intent(in)    :: support
        character(len=*), optional, intent(in)    :: support_origin, mask_source
        type(image)  :: avg
        type(string) :: stem
        call self%kill
        self%state    = state
        self%box      = even%get_box()
        self%smpd     = even%get_smpd()
        self%envmsklp = params%envmsklp
        self%mskdiam  = params%mskdiam
        if( any(odd%get_ldim() /= even%get_ldim()) .or. any(mask%get_ldim() /= even%get_ldim()) ) &
            &THROW_HARD('final pair and mask grids differ; measure')
        call avg%copy(even)
        call avg%add(odd)
        call avg%mul(0.5)
        self%average_digest = final_voxel_digest(avg)
        stem = final_stem(state)
        call avg%write(stem//MRC_EXT, del_if_exists=.true.)
        call avg%kill
        call self%mask%copy(mask)
        self%l_mask = any(self%mask%get_rmat() > 0.5)
        self%origin = origin
        if( present(support) )then
            if( .not. present(support_origin) .or. .not. present(mask_source) ) &
                &THROW_HARD('a final support beside its mask needs its origin and the mask its source; measure')
            if( any(support%get_ldim() /= even%get_ldim()) ) THROW_HARD('final pair and support grids differ; measure')
            call self%support%copy(support)
            self%support_origin = support_origin
            self%mask_source    = mask_source
        else
            call self%support%copy(mask)
            self%support_origin = origin
        endif
        self%l_support = any(self%support%get_rmat() > 0.5)
        if( self%l_support )then
            self%support_digest = final_voxel_digest(self%support)
        else
            self%support_origin = 'none'
        endif
        if( .not. self%l_mask )then
            self%origin      = 'none'
            self%mask_source = 'NA'
            if( self%l_support )then
                write(logfhandle,'(A)') log_item('FINAL MASK', 'state '//int2str(state)//' has no usable mask (no voxel '//&
                    &'above 0.5): the unmasked curve')
            else
                write(logfhandle,'(A)') log_item('FINAL MASK', 'state '//int2str(state)//' has no usable mask (no voxel '//&
                    &'above 0.5): the unmasked curve, the sphere for the working solve')
            endif
        else
            self%mask_digest = final_voxel_digest(self%mask)
        endif
        call phase_rand_fsc(even, odd, self%mask, state, FSC_PHASE_SEED, even%get_filtsz(), self%c, self%t, self%n, &
            &self%u, self%onset, self%status, self%l_warning, self%shell_read)
        write(logfhandle,'(A)') log_item('FINAL FSC', 'state '//int2str(state)//', mask '//trim(self%origin)//&
            &', onset shell '//int2str(self%onset)//', correction '//fsc_correction_name(self%status))
        if( self%l_warning ) write(logfhandle,'(A)') log_item('FINAL FSC', 'state '//int2str(state)//&
            &': WARNING, the randomized masked FSC exceeds 0.10 at the FSC=0.143 shell; the mask may be too tight')
        call even%write(stem//EVEN_SUFFIX, del_if_exists=.true.)
        call odd%write(stem//ODD_SUFFIX, del_if_exists=.true.)
        if( self%l_mask )then
            call self%mask%write(stem//FINAL_MASK_SUFFIX, del_if_exists=.true.)
        else
            call del_file(stem//FINAL_MASK_SUFFIX)
        endif
    end subroutine measure

    logical function has_support( self )
        class(final_measurement), intent(in) :: self
        has_support = self%l_support
    end function has_support

    subroutine get_support( self, support )
        class(final_measurement), intent(in)    :: self
        class(image),             intent(inout) :: support
        call support%copy(self%support)
    end subroutine get_support

    function get_support_origin( self ) result( origin )
        class(final_measurement), intent(in) :: self
        character(len=16) :: origin
        origin = self%support_origin
    end function get_support_origin

    function get_corrected( self ) result( c )
        class(final_measurement), intent(in) :: self
        real, allocatable :: c(:)
        c = self%c
    end function get_corrected

    !> an operator's window equals the support voxel for voxel (a sphere's never does when the support is usable)
    logical function window_is_support( self, window )
        class(final_measurement), intent(in) :: self
        real, allocatable,        intent(in) :: window(:,:,:)
        real, allocatable :: vals(:,:,:)
        window_is_support = .false.
        if( .not. self%l_support .or. .not. allocated(window) ) return
        vals = self%support%get_rmat()
        if( any(shape(window) /= shape(vals)) ) return
        window_is_support = all(window == vals)
    end function window_is_support

    !> the displays' inputs as the record binds them: the written pair (the files a replay reads) and the
    !! display sphere's diameter (A)
    subroutine display_inputs( self, even, odd, mskdiam )
        class(final_measurement), intent(in)    :: self
        class(image),             intent(inout) :: even, odd
        real,                     intent(out)   :: mskdiam
        type(string) :: stem
        stem = final_stem(self%state)
        call even%new([self%box,self%box,self%box], self%smpd)
        call odd%new([self%box,self%box,self%box], self%smpd)
        call even%read(stem//EVEN_SUFFIX)
        call odd%read(stem//ODD_SUFFIX)
        mskdiam = self%mskdiam
    end subroutine display_inputs

    !> the B the displays used, for the record (no call: no display, the B fields NA)
    subroutine set_display( self, bfac, source, fit_from, fit_to )
        class(final_measurement), intent(inout) :: self
        real,                     intent(in)    :: bfac, fit_from, fit_to
        class(string),            intent(in)    :: source
        self%bfac        = bfac
        self%bfac_source = source%to_char()
        self%bfac_from   = fit_from
        self%bfac_to     = fit_to
    end subroutine set_display

    !> M's voxel digest as the record writes it, NA without a usable mask
    function mask_digest_text( self ) result( text )
        class(final_measurement), intent(in) :: self
        character(len=24) :: text
        text = 'NA'
        if( self%l_mask ) write(text,'(I0)') self%mask_digest
    end function mask_digest_text

    !> the support's voxel digest, NA without a usable support
    function support_digest_text( self ) result( text )
        class(final_measurement), intent(in) :: self
        character(len=24) :: text
        text = 'NA'
        if( self%l_support ) write(text,'(I0)') self%support_digest
    end function support_digest_text

    !> FINAL FSC CHECK: the base pair's direct crossings and cisTEM's analytic curve from the unmasked one with
    !! f the share of box voxels where M > 0.5; reported, never a gate
    subroutine log_check( self, base_fsc )
        class(final_measurement), intent(in) :: self
        real,                     intent(in) :: base_fsc(:)
        real,             allocatable :: analytic(:)
        character(len=:), allocatable :: line
        real    :: f
        integer :: k05, k0143
        call crossing_shells(base_fsc, k05, k0143)
        line = 'state '//int2str(self%state)//': base pair direct FSC=0.5/0.143 at shells '//int2str(k05)//'/'// &
            &int2str(k0143)//' ('//fmt_dec(shell_res(k05),2)//'/'//fmt_dec(shell_res(k0143),2)//' A)'
        call crossing_shells(self%c, k05, k0143)
        line = line//'; corrected FSC=0.143 at shell '//int2str(k0143)//' ('//fmt_dec(shell_res(k0143),2)//' A)'
        if( self%l_mask )then
            f = real(count(self%mask%get_rmat() > 0.5)) / real(self%box)**3
            analytic = self%u / f / (1. + (1./f - 1.) * abs(self%u))
            call crossing_shells(analytic, k05, k0143)
            line = line//'; cisTEM analytic (f='//fmt_dec(f,4)//') FSC=0.143 at shell '//int2str(k0143)//' ('// &
                &fmt_dec(shell_res(k0143),2)//' A)'
        endif
        write(logfhandle,'(A)') log_item('FINAL FSC CHECK', line)
    contains
        real function shell_res( k )
            integer, intent(in) :: k
            shell_res = 0.
            if( k > 0 ) shell_res = real(self%box) * self%smpd / real(k)
        end function shell_res
    end subroutine log_check

    !> The record, staged as .pending beside the products, last: the curves, the files it binds and
    !! their voxel digests and the displays' B (NA without displays); publish_final_fsc validates and publishes it.
    subroutine stage( self, working_map, working )
        use simple_fsc,      only: fsc_correction_name
        use simple_defs_fsc, only: FSC_PHASE_SEED, FSC_CORR_NONE_NO_MASK, FSC_CORR_NONE_NO_ONSET
        class(final_measurement), intent(in) :: self
        class(string),            intent(in) :: working_map !< the working map's name
        class(image),             intent(in) :: working     !< the working map
        type(string)      :: stem, map_name
        character(len=24) :: crossing
        character(len=17) :: fields(6)
        real              :: res
        integer           :: u, k, k05, k0143
        logical           :: l_phases
        stem     = final_stem(self%state)
        l_phases = self%status /= FSC_CORR_NONE_NO_MASK .and. self%status /= FSC_CORR_NONE_NO_ONSET
        ! a pass without displays leaves none of an earlier one (the display recipe removes the ones it skips)
        if( len_trim(self%bfac_source) == 0 )then
            do k = 1,size(DISPLAY_SUFFIXES)
                call del_file(stem//trim(DISPLAY_SUFFIXES(k)))
            enddo
        endif
        call fopen(u, file=stem//FINAL_FSC_SUFFIX//'.pending', status='replace', action='write')
        write(u,'(A,I0)') '# state=', self%state
        write(u,'(A,I0)') '# average_digest=', self%average_digest
        map_name = basename(working_map)
        write(u,'(2A)')   '# working_map=', map_name%to_char()
        write(u,'(A,I0)') '# working_map_digest=', final_voxel_digest(working)
        write(u,'(2A)')   '# even=', stem%to_char()//EVEN_SUFFIX
        write(u,'(2A)')   '# odd=', stem%to_char()//ODD_SUFFIX
        if( self%l_mask )then
            write(u,'(2A)')   '# mask=', stem%to_char()//FINAL_MASK_SUFFIX
            write(u,'(A,I0)') '# mask_digest=', self%mask_digest
        else
            write(u,'(A)') '# mask=none'
            write(u,'(A)') '# mask_digest=NA'
        endif
        write(u,'(2A)') '# mask_origin=', trim(self%origin)
        if( trim(self%origin) == 'nu_envelope' ) write(u,'(2A)') '# mask_source=', trim(self%mask_source)
        if( trim(self%origin) == 'explicit' .or. trim(self%origin) == 'nu_envelope' )then
            write(u,'(A)') '# envmsklp_A=NA'
        else
            write(u,'(A,G0)') '# envmsklp_A=', self%envmsklp
        endif
        write(u,'(A,G0)') '# mskdiam_A=', self%mskdiam
        if( l_phases )then
            write(u,'(A,I0)') '# phase_onset_shell=', self%onset
            write(u,'(A,I0)') '# phase_seed=', FSC_PHASE_SEED
        else
            write(u,'(A)') '# phase_onset_shell=NA'
            write(u,'(A)') '# phase_seed=NA'
        endif
        write(u,'(2A)') '# correction=', fsc_correction_name(self%status)
        if( l_phases .and. self%shell_read > 0 )then
            write(u,'(A,ES17.9)') '# randomized_at_crossing=', self%n(self%shell_read)
        else
            write(u,'(A)') '# randomized_at_crossing=NA'
        endif
        if( l_phases )then
            write(u,'(2A)') '# mask_warning=', trim(merge('yes','no ', self%l_warning))
        else
            write(u,'(A)') '# mask_warning=NA'
        endif
        if( len_trim(self%bfac_source) > 0 )then
            write(u,'(A,ES17.9)') '# bfac_A2=', self%bfac
            write(u,'(2A)')       '# bfac_source=', trim(self%bfac_source)
            if( self%bfac_to > 0. )then
                write(u,'(A,ES17.9)') '# bfac_fit_from_A=', self%bfac_from
                write(u,'(A,ES17.9)') '# bfac_fit_to_A=', self%bfac_to
            else
                write(u,'(A)') '# bfac_fit_from_A=NA'
                write(u,'(A)') '# bfac_fit_to_A=NA'
            endif
        else
            write(u,'(A)') '# bfac_A2=NA'
            write(u,'(A)') '# bfac_source=NA'
            write(u,'(A)') '# bfac_fit_from_A=NA'
            write(u,'(A)') '# bfac_fit_to_A=NA'
        endif
        call crossing_shells(self%c, k05, k0143)
        call crossing_word(k05, crossing, res)
        if( res > 0. )then
            write(u,'(3A,ES17.9)') '# FSC0.500=', trim(crossing), ' ', res
        else
            write(u,'(3A)') '# FSC0.500=', trim(crossing), ' NA'
        endif
        call crossing_word(k0143, crossing, res)
        if( res > 0. )then
            write(u,'(3A,ES17.9)') '# FSC0.143=', trim(crossing), ' ', res
        else
            write(u,'(3A)') '# FSC0.143=', trim(crossing), ' NA'
        endif
        write(u,'(A)') FINAL_FSC_COLUMNS
        do k = 1,size(self%c)
            res = real(self%box) * self%smpd / real(k)
            write(fields(1),'(ES17.9)') 1./res
            write(fields(2),'(ES17.9)') res
            write(fields(3),'(ES17.9)') self%u(k)
            fields(4:5) = 'NA'
            if( self%status /= FSC_CORR_NONE_NO_MASK ) write(fields(4),'(ES17.9)') self%t(k)
            if( l_phases ) write(fields(5),'(ES17.9)') self%n(k)
            write(fields(6),'(ES17.9)') self%c(k)
            write(u,'(A)') trim(adjustl(fields(1)))//TAB//trim(adjustl(fields(2)))//TAB//trim(adjustl(fields(3)))//TAB//&
                &trim(adjustl(fields(4)))//TAB//trim(adjustl(fields(5)))//TAB//trim(adjustl(fields(6)))
        enddo
        call fclose(u)
    contains
        subroutine crossing_word( k, word, res_out )
            integer,          intent(in)  :: k
            character(len=*), intent(out) :: word
            real,             intent(out) :: res_out
            res_out = 0.
            word    = 'absent'
            if( k < 1 ) return
            res_out = real(self%box) * self%smpd / real(k)
            word    = 'crossed'
            if( k == size(self%c) ) word = 'through_nyquist'
        end subroutine crossing_word
    end subroutine stage

    subroutine kill_measurement( self )
        class(final_measurement), intent(inout) :: self
        call self%mask%kill
        call self%support%kill
        self%support_origin = 'none'
        self%l_support      = .false.
        self%support_digest = 0_int64
        self%mask_source    = 'NA'
        if( allocated(self%u) ) deallocate(self%u, self%t, self%n, self%c)
        self%average_digest = 0_int64
        self%mask_digest    = 0_int64
        self%onset          = 0
        self%shell_read     = 0
        self%bfac           = 0.
        self%bfac_from      = 0.
        self%bfac_to        = 0.
        self%bfac_source    = ''
        self%origin    = 'none'
        self%l_mask    = .false.
        self%l_warning = .false.
        self%status    = -1
    end subroutine kill_measurement

    !> the FSC=0.5 and FSC=0.143 shells of a curve by get_resolution's rule, 0 when absent
    subroutine crossing_shells( curve, k05, k0143 )
        real,    intent(in)  :: curve(:)
        integer, intent(out) :: k05, k0143
        real, allocatable :: shell_nos(:)
        real    :: s05, s0143
        integer :: k
        shell_nos = [(real(k), k = 1,size(curve))]
        call get_resolution(curve, shell_nos, s05, s0143)
        k05   = nint(s05)
        k0143 = nint(s0143)
    end subroutine crossing_shells

    !> the earlier generation of every state's final measurement, before the master writes this one's
    subroutine reset_final_halfmaps( nstates )
        integer, intent(in) :: nstates
        character(len=30), parameter :: suffixes(*) = [character(len=30) :: FINAL_FSC_SUFFIX, FINAL_FSC_SUFFIX//'.pending', &
            &MRC_EXT, EVEN_SUFFIX, ODD_SUFFIX, FINAL_MASK_SUFFIX]
        type(string) :: stem
        integer      :: s, i
        do s = 1,nstates
            stem = final_stem(s)
            do i = 1,size(suffixes)
                call del_file(stem//trim(suffixes(i)))
            enddo
        enddo
    end subroutine reset_final_halfmaps

    !> After a particle final's pass, before its record is published: every rec_final_stateSS* name in the working
    !! directory outside the final's set (an earlier generation's, a class-average final's) and the resolution
    !! document of a class-average final are removed; with l_written false (no products this pass) the whole set goes
    subroutine remove_stale_final_names( state, l_written )
        use simple_syslib, only: simple_list_files
        integer, intent(in) :: state
        logical, intent(in) :: l_written
        character(len=*), parameter   :: SET_SUFFIXES(6) = [character(len=24) :: MRC_EXT, EVEN_SUFFIX, ODD_SUFFIX, &
            &FINAL_MASK_SUFFIX, FINAL_FSC_SUFFIX, FINAL_FSC_SUFFIX//'.pending']
        type(string),     allocatable :: names(:)
        type(string) :: stem, name
        integer      :: i, k
        logical      :: l_keep
        stem = final_stem(state)
        call del_file(FINAL_RESOLUTION_FBODY//'_STATE'//int2str_pad(state,2))
        call simple_list_files(stem%to_char()//'*', names)
        if( .not. allocated(names) ) return
        do i = 1,size(names)
            name   = basename(names(i))
            l_keep = .false.
            if( l_written )then
                do k = 1,size(SET_SUFFIXES)
                    if( name == stem//trim(SET_SUFFIXES(k)) ) l_keep = .true.
                enddo
                do k = 1,size(DISPLAY_SUFFIXES)
                    if( name == stem//trim(DISPLAY_SUFFIXES(k)) ) l_keep = .true.
                enddo
            endif
            if( .not. l_keep ) call del_file(name)
        enddo
    end subroutine remove_stale_final_names

    function final_nu_envelope_fname( state ) result( fname )
        use simple_defs_fsc, only: FINAL_NU_ENVELOPE_FBODY
        integer, intent(in) :: state
        type(string) :: fname
        fname = FINAL_NU_ENVELOPE_FBODY//int2str_pad(state,2)//MRC_EXT
    end function final_nu_envelope_fname

    !> Before a particle final's reconstructions can replace it: each state's nu envelope that the reference set of
    !! its last refinement volume records, kept under the final's name beside the final (none for a state without
    !! one). A recorded set with a missing or changed constituent stops the run.
    subroutine retain_final_nu_envelopes( nstates )
        use simple_refine3D_provenance, only: refine3D_provenance, REFSET_OK, REFSET_LEGACY
        use simple_refine3D_fnames,     only: refine3D_nu_envmask_fname, refine3D_state_vol_fname
        use simple_file_digest,         only: file_digest
        integer, intent(in) :: nstates
        type(refine3D_provenance) :: record
        type(string)              :: anchor, envelope, retained, recorded_fsc
        character(len=STDLEN)     :: message
        character(len=24)         :: digest
        character(len=:), allocatable :: errmsg
        integer :: s, status
        logical :: l_support_verified
        do s = 1,nstates
            retained = final_nu_envelope_fname(s)
            call del_file(retained)
            anchor = refine3D_state_vol_fname(s)
            if( .not. file_exists(anchor) ) cycle
            envelope = refine3D_nu_envmask_fname(s)
            call record%new(anchor, 'reference', message)
            status = record%validate_reference_set(recorded_fsc, l_support_verified, message)
            if( status == REFSET_OK )then
                if( record%contains_file(envelope) )then
                    call simple_copy_file(envelope, retained)
                    write(digest,'(I0)') file_digest(retained)
                    write(logfhandle,'(A)') log_item('FINAL NU ENVELOPE', 'state '//int2str(s)//': '// &
                        &envelope%to_char()//' recorded with '//anchor%to_char()//', digest '//trim(digest)// &
                        &', kept as '//retained%to_char())
                endif
            else if( status /= REFSET_LEGACY )then
                errmsg = 'reference integrity failure of '//anchor%to_char()//': '//trim(message)
                THROW_HARD(errmsg)
            endif
            call record%kill
        enddo
    end subroutine retain_final_nu_envelopes

    !> A state's kept nu envelope on the final's grid, resampled by read_and_crop and clipped to [0,1], and the
    !! kept file with the refinement envelope it copies; found is false when none was kept
    subroutine read_final_nu_envelope( state, box, smpd, mask, source, found )
        use simple_refine3D_fnames, only: refine3D_nu_envmask_fname, refine3D_state_vol_fname
        use simple_file_digest,     only: file_digest
        integer,      intent(in)    :: state, box
        real,         intent(in)    :: smpd
        class(image), intent(inout) :: mask
        type(string), intent(out)   :: source
        logical,      intent(out)   :: found
        real, allocatable :: vals(:,:,:)
        type(string)      :: retained
        character(len=24) :: digest
        retained = final_nu_envelope_fname(state)
        found    = file_exists(retained)
        if( .not. found ) return
        call mask%read_and_crop(retained, smpd, box, smpd)
        ! resampling to another box rings slightly past the envelope's [0,1]
        vals = mask%get_rmat()
        vals = min(1., max(0., vals))
        call mask%set_rmat(vals, .false.)
        write(digest,'(I0)') file_digest(retained)
        source = retained//', a copy of '//refine3D_nu_envmask_fname(state)//' recorded with '// &
            &refine3D_state_vol_fname(state)//', file digest '//trim(digest)
    end subroutine read_final_nu_envelope

    !> the digest of a curve, the float32 bit patterns in order: the same for an array and the file it is written to
    integer(int64) function fsc_curve_digest( curve ) result( digest )
        use simple_file_digest, only: digest_begin, digest_integer
        real, intent(in) :: curve(:)
        integer :: k
        digest = digest_begin()
        do k = 1,size(curve)
            call digest_integer(digest, transfer(curve(k), 0))
        enddo
    end function fsc_curve_digest

    !> the state of the valid final record in dir whose average or working map has the voxel
    !! digest of vol, 0 when no record binds it
    integer function find_final_record( dir, vol ) result( state )
        use simple_syslib, only: simple_list_files
        class(string), intent(in) :: dir
        class(image),  intent(in) :: vol
        type(string),     allocatable :: reports(:)
        character(len=:), allocatable :: base
        type(string)      :: name
        character(len=24) :: digest
        integer           :: i, s, box, ios
        real              :: smpd
        state = 0
        box   = vol%get_box()
        smpd  = vol%get_smpd()
        write(digest,'(I0)') final_voxel_digest(vol)
        call simple_list_files(dir%to_char()//'/'//FINAL_STATE_FBODY//'*'//FINAL_FSC_SUFFIX, reports)
        if( .not. allocated(reports) ) return
        do i = 1,size(reports)
            name = basename(reports(i))
            base = name%to_char()
            if( len(base) < len(FINAL_STATE_FBODY) + 2 ) cycle
            read(base(len(FINAL_STATE_FBODY)+1:len(FINAL_STATE_FBODY)+2),*,iostat=ios) s
            if( ios /= 0 ) cycle
            if( name%to_char() /= FINAL_STATE_FBODY//int2str_pad(s,2)//FINAL_FSC_SUFFIX ) cycle
            if( trim(record_field(reports(i),'average_digest')) /= trim(digest) .and. &
                &trim(record_field(reports(i),'working_map_digest')) /= trim(digest) ) cycle
            if( .not. final_fsc_valid(dir, s, box, smpd) ) cycle
            state = s
            return
        enddo
    end function find_final_record

    !> a valid record's display inputs: the pair, the corrected curve, the display sphere's diameter (A)
    !! and the record's B when it came from the command line
    subroutine read_final_record( dir, state, box, smpd, even, odd, fsc, mskdiam, l_explicit, bfac )
        class(string),     intent(in)    :: dir
        integer,           intent(in)    :: state, box
        real,              intent(in)    :: smpd
        class(image),      intent(inout) :: even, odd
        logical,           intent(out)   :: l_explicit
        real, allocatable, intent(out)   :: fsc(:)
        real,              intent(out)   :: mskdiam, bfac
        type(string)       :: report, stem
        character(len=512) :: line, fields(6)
        integer            :: u, io, k, i, first, last
        stem   = final_stem(state)
        report = dir//'/'//stem//FINAL_FSC_SUFFIX
        if( .not. final_fsc_valid(dir, state, box, smpd) ) THROW_HARD('invalid final record '//report%to_char())
        call even%new([box,box,box], smpd)
        call odd%new([box,box,box], smpd)
        call even%read(dir//'/'//stem//EVEN_SUFFIX)
        call odd%read(dir//'/'//stem//ODD_SUFFIX)
        line = record_field(report,'mskdiam_A')
        read(line,*,iostat=io) mskdiam
        if( io /= 0 ) THROW_HARD('no display sphere diameter in final record '//report%to_char())
        l_explicit = trim(record_field(report,'bfac_source')) == 'command line'
        bfac = 0.
        if( l_explicit )then
            line = record_field(report,'bfac_A2')
            read(line,*,iostat=io) bfac
            if( io /= 0 ) THROW_HARD('no command-line B-factor in final record '//report%to_char())
        endif
        allocate(fsc(box/2), source=0.)
        call fopen(u, file=report, status='old', action='read')
        do
            read(u,'(A)',iostat=io) line
            if( io /= 0 .or. line(1:2) /= '# ' ) exit
        enddo
        do k = 1,box/2
            read(u,'(A)') line
            first = 1
            do i = 1,6
                last = index(line(first:), TAB) + first - 2
                if( i == 6 ) last = len_trim(line)
                fields(i) = line(first:last)
                first = last + 2
            enddo
            read(fields(6),*) fsc(k)
        enddo
        call fclose(u)
    end subroutine read_final_record

    !> one header field of a record file, '<missing>' when absent
    function record_field( report, key ) result( value )
        class(string),    intent(in) :: report
        character(len=*), intent(in) :: key
        character(len=512) :: value, line
        integer            :: u, io
        value = '<missing>'
        call fopen(u, file=report, status='old', action='read', iostat=io)
        if( io /= 0 ) return
        do
            read(u,'(A)',iostat=io) line
            if( io /= 0 .or. line(1:2) /= '# ' ) exit
            if( index(line,'# '//key//'=') == 1 ) value = adjustl(line(len(key)+4:))
        enddo
        call fclose(u)
    end function record_field

    subroutine publish_final_fsc( nstates, box, smpd )
        integer, intent(in) :: nstates, box
        real,    intent(in) :: smpd
        type(string) :: report
        integer      :: s, status
        do s = 1,nstates
            report = final_stem(s)//FINAL_FSC_SUFFIX
            if( .not. file_exists(report//'.pending') )then
                ! A carried or empty state has no products from this pass: reset_final_halfmaps retired
                ! the old generation before the master wrote, and remove_stale_final_names its set after.
                if( file_exists(final_stem(s)//EVEN_SUFFIX) .or. file_exists(final_stem(s)//ODD_SUFFIX) ) &
                    &THROW_HARD('missing staged report for '//report%to_char())
                cycle
            endif
            if( .not. final_fsc_valid(string('.'), s, box, smpd, pending=.true.) ) &
                &THROW_HARD('invalid final record for '//report%to_char())
            call simple_atomic_replace(report//'.pending', report, status)
            if( status /= 0 ) THROW_HARD('cannot publish '//report%to_char())
        enddo
    end subroutine publish_final_fsc

    !> A record is valid when it binds this state's files in dir on the box/smpd grid (the mask by its voxel
    !! digest), its fields follow the outcome it names, its unmasked and masked columns, recomputed from the bound
    !! files, and its onset, corrected column, warning and crossings, recomputed by the library, agree (2e-6).
    logical function final_fsc_valid( dir, state, box, smpd, pending ) result( valid )
        use simple_fsc,      only: correct_phase_rand_fsc, fsc_correction_name, phase_rand_onset
        use simple_defs_fsc, only: FSC_CORR_NONE_NO_MASK, FSC_CORR_NONE_NO_ONSET, FSC_CORR_PHASE_RANDOMIZATION, &
            &FSC_CORR_NONE_UNMASKED_FINER
        class(string),     intent(in) :: dir
        integer,           intent(in) :: state, box
        real,              intent(in) :: smpd
        logical, optional, intent(in) :: pending
        integer, parameter   :: MAXHEAD = 64
        real,    allocatable :: cols(:,:), corrected(:)
        logical, allocatable :: na(:,:)
        character(len=512) :: keys(MAXHEAD), values(MAXHEAD), line
        character(len=512) :: correction
        type(string)       :: stem, report, even_file, odd_file, mask_file
        type(image)        :: even, odd, mask
        integer            :: u, io, nhead, status, onset, k, expected_status, shell_read, k05, k0143
        logical            :: l_mask, l_phases, warning
        character(len=512) :: onset_text, value_text
        real               :: value
        valid = .false.
        stem   = final_stem(state)
        report = dir//'/'//stem//FINAL_FSC_SUFFIX
        if( present(pending) )then
            if( pending ) report = report//'.pending'
        endif
        if( .not. file_exists(report) ) return
        call fopen(u, file=report, status='old', action='read', iostat=io)
        if( io /= 0 ) return
        nhead = 0
        do
            read(u,'(A)',iostat=io) line
            if( io /= 0 )then
                call fclose(u)
                return
            endif
            if( line(1:2) /= '# ' ) exit
            if( nhead == MAXHEAD .or. index(line,'=') == 0 )then
                call fclose(u)
                return
            endif
            nhead = nhead + 1
            keys(nhead)   = line(3:index(line,'=')-1)
            values(nhead) = line(index(line,'=')+1:)
        enddo
        if( trim(line) /= FINAL_FSC_COLUMNS )then
            call fclose(u)
            return
        endif
        allocate(cols(box/2,6), source=0.)
        allocate(na(box/2,6), source=.false.)
        do k = 1,box/2
            read(u,'(A)',iostat=io) line
            if( io /= 0 .or. .not. parse_row(line, cols(k,:), na(k,:)) )then
                call fclose(u)
                return
            endif
        enddo
        read(u,'(A)',iostat=io) line
        call fclose(u)
        if( io /= iostat_end ) return
        ! the bound files and the fields of the outcome
        if( trim(field('state')) /= int2str(state) ) return
        even_file = stem//EVEN_SUFFIX
        odd_file  = stem//ODD_SUFFIX
        if( trim(field('even')) /= even_file%to_char() .or. trim(field('odd')) /= odd_file%to_char() ) return
        if( .not. on_grid(even_file) .or. .not. on_grid(odd_file) ) return
        correction = field('correction')
        expected_status = -1
        do k = FSC_CORR_PHASE_RANDOMIZATION, FSC_CORR_NONE_UNMASKED_FINER
            if( trim(correction) == fsc_correction_name(k) ) expected_status = k
        enddo
        if( expected_status < 0 ) return
        l_mask   = expected_status /= FSC_CORR_NONE_NO_MASK
        l_phases = l_mask .and. expected_status /= FSC_CORR_NONE_NO_ONSET
        if( l_mask )then
            mask_file = stem//FINAL_MASK_SUFFIX
            if( trim(field('mask')) /= mask_file%to_char() .or. .not. on_grid(mask_file) ) return
            select case(trim(field('mask_origin')))
                case('density_envelope', 'explicit')
                case('nu_envelope')
                    ! an nu envelope names the refinement envelope it was resampled from
                    if( trim(field('mask_source')) == '<missing>' .or. trim(field('mask_source')) == 'NA' ) return
                case default
                    return
            end select
        else
            if( trim(field('mask')) /= 'none' .or. trim(field('mask_origin')) /= 'none' ) return
            if( trim(field('mask_digest')) /= 'NA' ) return
        endif
        if( any(na(:,1:3)) .or. any(na(:,6)) ) return
        if( any(na(:,4) .neqv. .not. l_mask) .or. any(na(:,5) .neqv. .not. l_phases) ) return
        onset = 0
        if( l_phases )then
            onset_text = field('phase_onset_shell')
            read(onset_text,*,iostat=status) onset
            if( status /= 0 ) return
        else
            if( trim(field('phase_onset_shell')) /= 'NA' ) return
        endif
        do k = 1,box/2
            if( abs(cols(k,2)/(real(box)*smpd/real(k)) - 1.) > 1.e-5 .or. abs(cols(k,1)*cols(k,2) - 1.) > 1.e-5 ) return
        enddo
        ! the onset is the unmasked column's; none_no_onset has none before shell size-2
        if( l_phases )then
            if( onset /= phase_rand_onset(cols(:,3)) ) return
        else if( l_mask )then
            k = phase_rand_onset(cols(:,3))
            if( k >= 2 .and. k <= box/2-2 ) return
        endif
        ! the crossings of the corrected column, by get_resolution's rule
        call crossing_shells(cols(:,6), k05, k0143)
        if( .not. crossing_matches('FSC0.500', k05) .or. .not. crossing_matches('FSC0.143', k0143) ) return
        ! the columns against the bound files and against the library's correction of the record's own curves
        if( .not. on_grid(stem//MRC_EXT) ) return
        call even%new([box,box,box], smpd)
        call odd%new([box,box,box], smpd)
        call even%read(dir//'/'//even_file)
        call odd%read(dir//'/'//odd_file)
        ! the average first: columns_match multiplies the halves by the mask
        valid = average_matches()
        if( valid ) valid = columns_match()
        call even%kill
        call odd%kill
        call mask%kill
    contains
        !> rec_final_stateSS.mrc is (E + O)/2 of the bound pair, voxel for voxel, with the record's average_digest
        logical function average_matches() result( ok )
            type(image)       :: avg, published
            character(len=24) :: digest
            ok = .false.
            call avg%copy(even)
            call avg%add(odd)
            call avg%mul(0.5)
            call published%new([box,box,box], smpd)
            call published%read(dir//'/'//stem//MRC_EXT)
            write(digest,'(I0)') final_voxel_digest(avg)
            ok = trim(field('average_digest')) == trim(digest) .and. final_voxel_digest(published) == final_voxel_digest(avg)
            call avg%kill
            call published%kill
        end function average_matches

        !> the columns against the bound files and the library's correction of the record's own curves
        logical function columns_match() result( ok )
            real, allocatable :: curve(:)
            ok = .false.
            curve = pair_fsc(even, odd)
            if( maxval(abs(curve - cols(:,3))) > FINAL_FSC_TOL ) return
            if( l_mask )then
                call mask%new([box,box,box], smpd)
                call mask%read(dir//'/'//mask_file)
                if( trim(field('mask_digest')) /= int2str_long(final_voxel_digest(mask)) ) return
                call even%mul(mask)
                call odd%mul(mask)
                curve = pair_fsc(even, odd)
                if( maxval(abs(curve - cols(:,4))) > FINAL_FSC_TOL ) return
                call correct_phase_rand_fsc(cols(:,3), cols(:,4), merge(cols(:,5), 0., l_phases), onset, corrected, &
                    &status, warning, shell_read)
            else
                corrected  = cols(:,3)
                status     = FSC_CORR_NONE_NO_MASK
                warning    = .false.
                shell_read = 0
            endif
            if( status /= expected_status ) return
            if( maxval(abs(corrected - cols(:,6))) > FINAL_FSC_TOL ) return
            ! the warning and the randomized value it read
            if( l_phases )then
                if( trim(field('mask_warning')) /= trim(merge('yes','no ', warning)) ) return
                value_text = field('randomized_at_crossing')
                if( shell_read > 0 )then
                    read(value_text,*,iostat=io) value
                    if( io /= 0 ) return
                    if( abs(value - cols(shell_read,5)) > FINAL_FSC_TOL ) return
                else if( trim(value_text) /= 'NA' )then
                    return
                endif
            else
                if( trim(field('mask_warning')) /= 'NA' .or. trim(field('randomized_at_crossing')) /= 'NA' ) return
            endif
            ok = .true.
        end function columns_match

        !> a crossing field: crossed, through_nyquist or absent at the shell given, with its resolution
        logical function crossing_matches( key, kshell ) result( ok )
            character(len=*), intent(in) :: key
            integer,          intent(in) :: kshell
            character(len=512) :: text
            character(len=24)  :: word, expected
            real               :: res
            integer            :: ios
            ok = .false.
            text = field(key)
            read(text,*,iostat=ios) word
            if( ios /= 0 ) return
            expected = 'absent'
            if( kshell > 0 ) expected = 'crossed'
            if( kshell == box/2 ) expected = 'through_nyquist'
            if( trim(word) /= trim(expected) ) return
            if( kshell == 0 )then
                ok = index(text, 'NA') > 0
                return
            endif
            read(text,*,iostat=ios) word, res
            if( ios /= 0 ) return
            ok = abs(res/(real(box)*smpd/real(kshell)) - 1.) <= 1.e-5
        end function crossing_matches

        function field( key ) result( value )
            character(len=*), intent(in) :: key
            character(len=512) :: value
            integer            :: i
            value = '<missing>'
            do i = 1,nhead
                if( trim(keys(i)) == key ) value = adjustl(values(i))
            enddo
        end function field

        logical function parse_row( text, vals, missing ) result( ok )
            character(len=*), intent(in)  :: text
            real,             intent(out) :: vals(6)
            logical,          intent(out) :: missing(6)
            integer :: i, first, last, ios
            ok      = .false.
            vals    = 0.
            missing = .false.
            if( count([(text(i:i) == TAB, i=1,len_trim(text))]) /= 5 ) return
            first = 1
            do i = 1,6
                last = index(text(first:), TAB) + first - 2
                if( i == 6 ) last = len_trim(text)
                if( trim(text(first:last)) == 'NA' )then
                    missing(i) = .true.
                else
                    vals(i) = ieee_value(0., ieee_quiet_nan)
                    read(text(first:last),*,iostat=ios) vals(i)
                    if( ios /= 0 .or. .not. ieee_is_finite(vals(i)) ) return
                endif
                first = last + 2
            enddo
            ok = .true.
        end function parse_row

        function pair_fsc( e, o ) result( curve )
            type(image), intent(in) :: e, o
            real, allocatable :: curve(:)
            type(image) :: ef, of
            call ef%copy(e)
            call of%copy(o)
            call ef%fft()
            call of%fft()
            allocate(curve(ef%get_filtsz()), source=0.)
            call ef%fsc(of, curve)
            call ef%kill
            call of%kill
        end function pair_fsc

        function int2str_long( value ) result( text )
            integer(int64), intent(in) :: value
            character(len=24) :: text
            write(text,'(I0)') value
        end function int2str_long

        logical function on_grid( fname )
            type(string), intent(in) :: fname
            type(MrcImgHead) :: header
            type(string)     :: path
            integer(int64)   :: bytes
            integer          :: unit, ios
            logical          :: exists
            path = dir//'/'//fname
            on_grid = .false.
            inquire(file=path%to_char(), exist=exists, size=bytes)
            if( .not. exists ) return
            if( bytes < MRCHEADSZ ) return
            call fopen(unit, file=path, status='old', action='read', access='stream', iostat=ios)
            if( ios /= 0 ) return
            call header%new
            call header%read(unit)
            call fclose(unit)
            if( header%getMode() == MRC_MODE_FLOAT32 .and. all(header%getDims() == box) )then
                on_grid = abs(header%getPixSz() - smpd) <= 1.e-6 .and. &
                    &bytes == int(header%firstDataByte()-1,int64) + int(box,int64)**3 * header%bytesPerPix()
            endif
            call header%kill
        end function on_grid
    end function final_fsc_valid

end module simple_final_halfmaps
