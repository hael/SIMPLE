!@descr: native particle-final half-map products, three FSC measurements and their publication record
module simple_final_halfmaps
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
use, intrinsic :: iso_fortran_env, only: iostat_end
use simple_core_module_api
use simple_defs_solve3D, only: FINAL_FSC_SUFFIX, FINAL_DENSITY_MSK_SUFFIX, FINAL_AUTO_WINDOW_SUFFIX
use simple_image, only: image
use simple_image_msk, only: image_msk
use simple_parameters, only: parameters
use simple_halfmap_diagnostics, only: evaluate_halfmap_pair, halfmap_diagnostics_result
use simple_imghead, only: MrcImgHead, MRCHEADSZ, MRC_MODE_FLOAT32
use simple_file_digest, only: file_digest
use simple_syslib, only: simple_atomic_replace
implicit none
private
public :: stage_final_fsc, publish_final_fsc, reset_final_halfmaps, final_fsc_valid
#include "simple_local_flags.inc"

character, parameter :: TAB = achar(9)
character(len=*), parameter :: BASE_COLUMNS = 'frequency_A^-1'//TAB//'resolution_A'//TAB//'fullbox_unmasked'//TAB
character(len=*), parameter :: MASKED_COLUMN = 'fullbox_density_masked_uncorrected'
character(len=*), parameter :: HEADER = BASE_COLUMNS//MASKED_COLUMN//TAB//'automsk'
character(len=*), parameter :: LEGACY_HEADER = BASE_COLUMNS//'fullbox_density_masked'//TAB//'automsk'

contains

    function final_stem(state) result(stem)
        integer, intent(in) :: state
        type(string) :: stem
        stem = FINAL_STATE_FBODY//int2str_pad(state,2)
    end function

    subroutine reset_final_halfmaps(nstates)
        integer, intent(in) :: nstates
        character(len=30), parameter :: suffixes(*) = [character(len=30) :: FINAL_FSC_SUFFIX, FINAL_FSC_SUFFIX//'.pending', &
            &'_fullbox_even_unfil.mrc','_fullbox_odd_unfil.mrc','_automsk_even_unfil.mrc','_automsk_odd_unfil.mrc', FINAL_DENSITY_MSK_SUFFIX, FINAL_AUTO_WINDOW_SUFFIX]
        type(string) :: stem
        integer :: s,i
        do s=1,nstates
            stem = final_stem(s)
            do i=1,size(suffixes)
                call del_file(stem//trim(suffixes(i)))
            enddo
        enddo
    end subroutine

    ! The published FSCs are measured on unfiltered real-space halves. Only the full-box work
    ! pair is disposable after publication; apply the scoring mask to it once for the second FSC.
    subroutine stage_final_fsc(params,state,full_even,full_odd,auto_even,auto_odd,support,support_kind,base_diagnostics)
        class(parameters), intent(in) :: params
        integer, intent(in) :: state
        class(image), intent(inout) :: full_even,full_odd
        class(image), intent(inout) :: auto_even,auto_odd
        class(image), intent(in) :: support
        character(len=*), intent(in) :: support_kind
        type(halfmap_diagnostics_result), optional, intent(in) :: base_diagnostics
        real(c_float), pointer :: weights(:,:,:)
        type(string) :: stem, auto, window_file
        type(image) :: avg
        type(image_msk) :: mask
        type(halfmap_diagnostics_result) :: curve(3)
        character(len=len(MASKED_COLUMN)), parameter :: labels(*) = [character(len=len(MASKED_COLUMN)) :: &
            &'fullbox_unmasked',MASKED_COLUMN,'automsk']
        integer :: u,k,i,j
        real :: value
        character(len=24) :: crossing
        character(len=5), parameter :: thresholds(*) = ['0.500','0.143']
        stem = final_stem(state)
        auto = stem
        if( .not.present(base_diagnostics) ) auto = stem//'_automsk'
        if( any(full_even%get_ldim() /= auto_even%get_ldim()) .or. abs(full_even%get_smpd()-auto_even%get_smpd()) > 1.e-6 ) &
            &THROW_HARD('full-box and automsk halves use different sampling')
        call full_even%write(stem//'_fullbox_even_unfil.mrc',del_if_exists=.true.)
        call full_odd%write(stem//'_fullbox_odd_unfil.mrc',del_if_exists=.true.)
        if( .not.present(base_diagnostics) )then
            call auto_even%write(auto//'_even_unfil.mrc',del_if_exists=.true.)
            call auto_odd%write(auto//'_odd_unfil.mrc',del_if_exists=.true.)
        endif
        window_file = 'sphere'
        if( support_kind /= 'sphere' )then
            call mask%copy(support)
            call mask%get_rmat_ptr(weights)
            weights = min(1.,max(0.,weights))
            window_file = stem//FINAL_AUTO_WINDOW_SUFFIX
            if( support_kind == 'density' ) window_file = stem//FINAL_DENSITY_MSK_SUFFIX
            call mask%write(window_file,del_if_exists=.true.)
        endif
        if( support_kind /= 'density' )then
            call avg%copy(full_even)
            call avg%add(full_odd)
            call avg%mul(0.5)
            call mask%automask3D(params,avg,.false.,lp_override=params%envmsklp,l_report=.false.)
            call mask%write(stem//FINAL_DENSITY_MSK_SUFFIX,del_if_exists=.true.)
            call avg%kill
        endif
        call evaluate_halfmap_pair(state,full_even,full_odd,curve(1),with_cfar=.false.)
        call full_even%mul(mask)
        call full_odd%mul(mask)
        call evaluate_halfmap_pair(state,full_even,full_odd,curve(2),with_cfar=.false.)
        if( present(base_diagnostics) )then
            curve(3) = base_diagnostics
        else
            call evaluate_halfmap_pair(state,auto_even,auto_odd,curve(3),with_cfar=.false.)
        endif
        call mask%kill_bimg
        call fopen(u,file=stem//FINAL_FSC_SUFFIX//'.pending',status='replace',action='write')
        write(u,'(A,I0)') '# state=',state
        write(u,'(2A)') '# fullbox_even=',(stem%to_char()//'_fullbox_even_unfil.mrc')
        write(u,'(2A)') '# fullbox_odd=',(stem%to_char()//'_fullbox_odd_unfil.mrc')
        write(u,'(2A)') '# automsk_even=',(auto%to_char()//'_even_unfil.mrc')
        write(u,'(2A)') '# automsk_odd=',(auto%to_char()//'_odd_unfil.mrc')
        write(u,'(2A)') '# density_mask=',stem%to_char()//FINAL_DENSITY_MSK_SUFFIX
        write(u,'(A,I0)') '# density_digest=',file_digest(stem//FINAL_DENSITY_MSK_SUFFIX)
        write(u,'(A)') '# fullbox_support=none'
        write(u,'(2A)') '# realized_support=',trim(support_kind)
        write(u,'(2A)') '# automsk_window=',window_file%to_char()
        if( support_kind == 'sphere' ) write(u,'(A,G0)') '# sphere_radius_px=',params%msk_crop
        write(u,'(2A)') '# requested_automsk=',trim(params%automsk)
        if( support_kind == 'density' )then
            write(u,'(A)') '# density_origin=installed solve window'
            if( params%automsk == 'nu' .or. params%automsk == 'order' ) write(u,'(A)') '# fallback=density'
        else
            write(u,'(A)') '# density_origin=fullbox half-map average'
        endif
        do i=1,3
            do j=1,2
                value = curve(i)%threshold_res(j)
                crossing = 'crossed'
                if( value <= 0. ) crossing = 'absent'
                if( value == curve(i)%res(size(curve(i)%res)) ) crossing = 'through_nyquist'
                if( value > 0. )then
                    write(u,'(5A,1X,ES16.9)') '# ',trim(labels(i)),'_FSC',thresholds(j),'='//trim(crossing),value
                else
                    write(u,'(5A)') '# ',trim(labels(i)),'_FSC',thresholds(j),'=absent NA'
                endif
            enddo
        enddo
        write(u,'(A)') HEADER
        do k=1,size(curve(1)%res)
            write(u,'(ES17.9,4(A,ES17.9))') 1./curve(1)%res(k),TAB,curve(1)%res(k),(TAB,curve(i)%fsc(k),i=1,3)
        enddo
        call fclose(u)
    end subroutine

    subroutine publish_final_fsc(nstates,box,smpd)
        integer, intent(in) :: nstates,box
        real, intent(in) :: smpd
        type(string) :: report
        integer :: s,status
        do s=1,nstates
            report = final_stem(s)//FINAL_FSC_SUFFIX
            if( .not.file_exists(report//'.pending') )then
                ! A carried or empty state has no products from this pass. reset_final_halfmaps
                ! retired the old generation before the master started writing either pair.
                if( file_exists(final_stem(s)//'_fullbox_even_unfil.mrc') .or. &
                    &file_exists(final_stem(s)//'_fullbox_odd_unfil.mrc') ) &
                    &THROW_HARD('missing staged report for '//report%to_char())
                cycle
            endif
            if( .not.final_fsc_valid(string('.'),s,box,smpd,pending=.true.) ) &
                &THROW_HARD('invalid native half-map set for '//report%to_char())
            call simple_atomic_replace(report//'.pending',report,status)
            if( status /= 0 ) THROW_HARD('cannot publish '//report%to_char())
        enddo
    end subroutine

    ! Used at publication and when resolving a state through a sweep. All constituent names
    ! must belong to this state in the directory containing the report.
    logical function final_fsc_valid(dir,state,box,smpd,pending) result(valid)
        class(string), intent(in) :: dir
        integer, intent(in) :: state,box
        real, intent(in) :: smpd
        logical, optional, intent(in) :: pending
        type(string) :: stem, report
        integer :: u, io
        valid = .false.
        stem = final_stem(state)
        report = dir//'/'//stem//FINAL_FSC_SUFFIX
        if( present(pending) )then
            if( pending ) report = report//'.pending'
        endif
        if( .not.file_exists(report) ) return
        call fopen(u,file=report,status='old',action='read',iostat=io)
        if( io /= 0 ) return
        valid = valid_pairs()
        if( valid ) valid = valid_density_mask()
        if( valid ) valid = valid_support()
        if( valid ) valid = valid_shell_table()
        call fclose(u)
    contains
        logical function valid_pairs() result(ok)
            type(string) :: auto
            character(len=512) :: filename
            ok = .false.
            if( .not.matches('# state='//int2str(state)) ) return
            if( .not.valid_product('fullbox_even',stem//'_fullbox_even_unfil.mrc') ) return
            if( .not.valid_product('fullbox_odd',stem//'_fullbox_odd_unfil.mrc') ) return
            if( .not.read_field('automsk_even',filename) ) return
            auto = stem
            if( filename == stem%to_char()//'_automsk_even_unfil.mrc' ) auto = stem//'_automsk'
            if( filename /= auto%to_char()//'_even_unfil.mrc' ) return
            if( .not.on_grid(auto//'_even_unfil.mrc') ) return
            ok = valid_product('automsk_odd',auto//'_odd_unfil.mrc')
        end function valid_pairs

        logical function valid_density_mask() result(ok)
            type(string) :: mask_file
            character(len=512) :: field
            integer(int64) :: digest
            integer :: status
            ok = .false.
            mask_file = stem//FINAL_DENSITY_MSK_SUFFIX
            if( .not.valid_product('density_mask',mask_file) ) return
            if( .not.read_field('density_digest',field) ) return
            digest = 0_int64
            read(field,*,iostat=status) digest
            if( status /= 0 ) return
            if( digest == 0_int64 ) return
            ok = digest == file_digest(dir//'/'//mask_file)
        end function valid_density_mask

        logical function valid_support() result(ok)
            character(len=512) :: field
            real :: radius
            integer :: status
            ok = .false.
            if( .not.matches('# fullbox_support=none') ) return
            if( .not.read_field('realized_support',field) ) return
            select case(field)
                case('sphere')
                    if( .not.matches('# automsk_window=sphere') ) return
                    if( .not.read_field('sphere_radius_px',field) ) return
                    radius = 0.
                    read(field,*,iostat=status) radius
                    if( status /= 0 ) return
                    if( .not.ieee_is_finite(radius) ) return
                    ok = radius > 0.
                case('density')
                    ok = valid_product('automsk_window',stem//FINAL_DENSITY_MSK_SUFFIX)
                case('nu','order','explicit')
                    ok = valid_product('automsk_window',stem//FINAL_AUTO_WINDOW_SUFFIX)
            end select
        end function valid_support

        logical function valid_shell_table() result(ok)
            character(len=512) :: line
            real :: vals(5), res
            integer :: status, i, k
            ok = .false.
            do
                read(u,'(A)',iostat=status) line
                if( status /= 0 ) return
                if( line == HEADER .or. line == LEGACY_HEADER ) exit
                if( line(1:1) /= '#' ) return
            enddo
            do k=1,box/2
                read(u,'(A)',iostat=status) line
                if( status /= 0 ) return
                if( count([(line(i:i) == TAB, i=1,len_trim(line))]) /= 4 ) return
                ! List-directed input can succeed on null fields or a slash without assigning all five values.
                vals = ieee_value(0.,ieee_quiet_nan)
                read(line,*,iostat=status) vals
                if( status /= 0 ) return
                if( .not.all(ieee_is_finite(vals)) ) return
                res = real(box)*smpd/real(k)
                if( abs(vals(2)/res-1.) > 1.e-5 .or. abs(vals(1)*res-1.) > 1.e-5 ) return
            enddo
            read(u,'(A)',iostat=status) line
            ok = status == iostat_end
        end function valid_shell_table

        logical function read_field(key,value) result(ok)
            character(len=*), intent(in) :: key
            character(len=*), intent(out) :: value
            character(len=512) :: line
            integer :: status
            character(len=*), parameter :: PREFIX = '# '
            ok = .false.
            read(u,'(A)',iostat=status) line
            if( status /= 0 ) return
            if( index(line,PREFIX//key//'=') /= 1 ) return
            value = line(len(PREFIX)+len(key)+2:)
            ok = .true.
        end function read_field

        logical function matches(expected)
            character(len=*), intent(in) :: expected
            character(len=512) :: line
            integer :: status
            read(u,'(A)',iostat=status) line
            matches = .false.
            if( status == 0 ) matches = line == expected
        end function matches

        logical function on_grid(fname)
            type(string), intent(in) :: fname
            type(MrcImgHead) :: header
            type(string) :: path
            integer(int64) :: bytes
            integer :: unit, status
            logical :: exists
            path = dir//'/'//fname
            on_grid = .false.
            inquire(file=path%to_char(),exist=exists,size=bytes)
            if( .not.exists ) return
            if( bytes < MRCHEADSZ ) return
            call fopen(unit,file=path,status='old',action='read',access='stream',iostat=status)
            if( status /= 0 ) return
            call header%new
            call header%read(unit)
            call fclose(unit)
            if( header%getMode() == MRC_MODE_FLOAT32 .and. all(header%getDims() == box) )then
                on_grid = abs(header%getPixSz()-smpd) <= 1.e-6 .and. &
                    &bytes == int(header%firstDataByte()-1,int64) + int(box,int64)**3 * header%bytesPerPix()
            endif
            call header%kill
        end function
        logical function valid_product(key,fname)
            character(len=*), intent(in) :: key
            type(string), intent(in) :: fname
            valid_product = matches('# '//key//'='//fname%to_char())
            if( valid_product ) valid_product = on_grid(fname)
        end function
    end function
end module simple_final_halfmaps
