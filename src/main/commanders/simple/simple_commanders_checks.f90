!@descr: checking info about images, project, or checking update calculations
module simple_commanders_checks
use simple_commanders_api
implicit none
#include "simple_local_flags.inc"

type, extends(commander_base) :: commander_check_box
  contains
    procedure :: execute      => exec_check_box
end type commander_check_box

type, extends(commander_base) :: commander_check_nptcls
  contains
    procedure :: execute      => exec_check_nptcls
end type commander_check_nptcls

type, extends(commander_base) :: commander_check_stoch_update
  contains
    procedure :: execute      => exec_check_stoch_update
end type commander_check_stoch_update

type, extends(commander_base) :: commander_check_update_frac
  contains
    procedure :: execute      => exec_check_update_frac
end type commander_check_update_frac

type, extends(commander_base) :: commander_info_image
  contains
    procedure :: execute      => exec_info_image
end type commander_info_image

type, extends(commander_base) :: commander_info_stktab
  contains
    procedure :: execute      => exec_info_stktab
end type commander_info_stktab

type, extends(commander_base) :: commander_info_machine
  contains
    procedure :: execute      => exec_info_machine
end type commander_info_machine

contains

    !> for checking the image dimensions of MRC and SPIDER stacks and volumes
    subroutine exec_check_box( self, cline )
        class(commander_check_box), intent(inout) :: self
        class(cmdline),             intent(inout) :: cline
        type(parameters) :: params
        if( cline%defined('stk') .or. cline%defined('vol1') )then
            ! all ok
        else
            THROW_HARD('Either stack (stk) or volume (vol1) needs to be defined on command line!')
        endif
        call params%new(cline)
        call cline%set('box', params%box)
        write(logfhandle,'(A,1X,I7)') '>>> BOX:', params%box
        ! end gracefully
        call simple_end('**** SIMPLE_CHECK_BOX NORMAL STOP ****', print_simple=.false.)
    end subroutine exec_check_box

    !> for checking the number of images in MRC and SPIDER stacks
    subroutine exec_check_nptcls( self, cline )
        class(commander_check_nptcls), intent(inout) :: self
        class(cmdline),                intent(inout) :: cline
        type(parameters) :: params
        call params%new(cline)
        call cline%set('nptcls', params%nptcls)
        write(logfhandle,'(A,1X,I7)') '>>> NPTCLS:', params%nptcls
        call check_euler_shift
        ! end gracefully
        call simple_end('**** SIMPLE_CHECK_NPTCLS NORMAL STOP ****', print_simple=.false.)
    end subroutine exec_check_nptcls

    !> Regression check executed in each coarray workflow partition. This must
    !! run in simple_private_exec so it exercises the coarray-enabled ori code.
    subroutine check_euler_shift
        use simple_ori, only: ori
        use simple_rnd, only: ran3
        type(ori) :: o
        integer   :: i
        real      :: euls(3), euls_shifted(3)
        call o%new(is_ptcl=.false.)
        do i = 1, 100000
            euls(1) = ran3() * 800. - 400.
            euls(2) = ran3() * 500. - 250.
            euls(3) = ran3() * 800. - 400.
            call o%set_euler(euls)
            euls_shifted = o%get_euler()
            if( euls_shifted(1) < 0. .or. euls_shifted(1) > 360. .or. &
                euls_shifted(2) < 0. .or. euls_shifted(2) > 180. .or. &
                euls_shifted(3) < 0. .or. euls_shifted(3) > 360. )then
                THROW_HARD('coarray Euler shifting does not work')
            endif
        end do
        call o%kill
        write(logfhandle,'(A)') '>>> COARRAY EULER SHIFT CHECK: PASSED'
    end subroutine check_euler_shift

    subroutine exec_check_stoch_update( self, cline )
        use simple_decay_funs
        class(commander_check_stoch_update), intent(inout) :: self
        class(cmdline),                      intent(inout) :: cline
        type(parameters) :: params
        integer          :: i, nsampl_fromto(2), nsampl
        call params%new(cline)
        nsampl_fromto = calc_nsampl_fromto(params%nptcls, NSAMPLE_MINMAX_DEFAULT)
        write(logfhandle,'(A,1X,I7,1X,I7)') '>>> NSAMPLE, FROM/TO:', nsampl_fromto(1), nsampl_fromto(2)
        do i = 1, params%maxits
            nsampl = inv_nsampl_decay(i, params%maxits, params%nptcls, NSAMPLE_MINMAX_DEFAULT)
            write(logfhandle,'(A,1X,I7,1X,I7)') 'ITER/NSAMPLE:', i, nsampl
        end do
        ! end gracefully
        call simple_end('**** SIMPLE_CHECK_STOCH_UPDATE NORMAL STOP ****', print_simple=.false.)
    end subroutine exec_check_stoch_update

    subroutine exec_check_update_frac( self, cline )
        use simple_decay_funs
        class(commander_check_update_frac), intent(inout) :: self
        class(cmdline),                     intent(inout) :: cline
        type(parameters) :: params
        integer          :: minmax(2), nsampl, i
        real             :: update_frac
        call params%new(cline)
        minmax = NSAMPLE_MINMAX_DEFAULT
        if( cline%defined('nsample_start') .and. cline%defined('nsample_stop') )then
            do i = 1, params%maxits
                update_frac = calc_update_frac_dyn(params%nptcls, 1, [params%nsample_start,params%nsample_stop], i, params%maxits)
                nsampl      = int(update_frac * real(params%nptcls))
                write(logfhandle,'(A,1X,I7,1X,A,1X,I7)') 'ITER:', i, 'NSAMPLE:', nsampl
            enddo
        else
            if( cline%defined('nsample_max') ) minmax(2) = params%nsample_max
            update_frac = calc_update_frac(params%nptcls, 1, minmax)
            nsampl      = int(update_frac * real(params%nptcls))
            write(logfhandle,'(A,1X,I7)') 'NSAMPLE:', nsampl
        endif
        ! end gracefully
        call simple_end('**** SIMPLE_CHECK_UPDATE_FRAC NORMAL STOP ****', print_simple=.false.)
    end subroutine exec_check_update_frac

    !> for printing header information in MRC and SPIDER stacks and volumes
    subroutine exec_info_image( self, cline)
        class(commander_info_image), intent(inout) :: self
        class(cmdline),              intent(inout) :: cline
        type(parameters) :: params
        type(image)      :: img
        integer          :: ldim(3), maxim, i, n_nans
        real             :: sdev, ave, minv, maxv
        call params%new(cline)
        if( cline%defined('fname') )then
            call find_ldim_nptcls(params%fname, ldim, maxim, doprint=.true.)
        endif
        if( params%vis .eq. 'yes' .or. params%stats .ne. 'no' )then
            params%box = ldim(1)
            call img%new([ldim(1),ldim(2),1],params%smpd)
            do i=1,maxim
                call img%read(params%fname, i)
                if( params%stats .ne. 'no' )then
                    call img%cure(maxv, minv, ave, sdev, n_nans)
                    if( params%stats .eq. 'print' .or. n_nans > 0 )then
                        write(logfhandle,*) '*********IMAGE********', i, '*******'
                        write(logfhandle,*) 'maxv = ',   maxv
                        write(logfhandle,*) 'minv = ',   minv
                        write(logfhandle,*) 'ave = ',    ave
                        write(logfhandle,*) 'sdev = ',   sdev
                        write(logfhandle,*) 'n_nans = ', n_nans
                    endif
                endif
                if( params%vis .eq. 'yes' ) call img%vis()
            end do
        endif
        call simple_end('**** SIMPLE_INFO_IMAGE NORMAL STOP ****')
    end subroutine exec_info_image

    !> for printing information about stktab
    subroutine exec_info_stktab( self, cline )
        class(commander_info_stktab), intent(inout) :: self
        class(cmdline),               intent(inout) :: cline
        type(string), allocatable :: stkfnames(:)
        type(parameters) :: params
        integer          :: ldim(3), box, istk, np_stk
        call params%new(cline)
        if( .not. file_exists(params%stktab) )then
            THROW_HARD('file: '//params%stktab%to_char()//' not in cwd; exec_info_stktab')
        endif
        call read_filetable(params%stktab, stkfnames)
        params%nmics  = size(stkfnames)
        if( params%nmics < 1 ) THROW_HARD('Nonsensical # of stacks: '//int2str(params%nmics))
        params%nptcls = 0
        do istk = 1, params%nmics
            ! get dimension of stack and # ptcls
            call find_ldim_nptcls(stkfnames(istk), ldim, np_stk)
            if( istk == 1 )then
                box         = ldim(1)
                params%ldim = ldim
            else
                if( box /= ldim(1) )then
                    THROW_HARD('Box size of stk #'//int2str(istk)//' is '//int2str(ldim(1))//' which is inconsistent with box='//int2str(box)//' of stk #1')
                endif
            endif
            ! update nptcls
            params%nptcls = params%nptcls + np_stk
        end do
        params%box = box
        write(logfhandle,*) '# micrograps   : ', params%nmics
        write(logfhandle,*) '# particles    : ', params%nptcls
        write(logfhandle,*) 'ldim of stk #1 : ', params%ldim
        write(logfhandle,*) 'box size       : ', params%box
        call simple_end('**** SIMPLE_INFO_STKTAB NORMAL STOP ****')
    end subroutine exec_info_stktab

    !> for printing the node's CPU and GPU configuration, the survey and the allowance under the caps ncpus, ngpus
    subroutine exec_info_machine( self, cline )
        use simple_syslib,       only: get_cpu_info, get_node_mem_total_bytes
        use simple_string_utils, only: bytes2str
        use simple_node,         only: node, allowance
        !$ use omp_lib,          only: omp_get_num_procs, omp_get_max_threads
        class(commander_info_machine), intent(inout) :: self
        class(cmdline),                intent(inout) :: cline
        character(len=*), parameter   :: FMT = '(4x,a,t32,": ",a)'
        type(string),     allocatable :: level_names(:)
        integer,          allocatable :: level_cores(:)
        character(len=:), allocatable :: model
        type(node)      :: survey
        type(allowance) :: allowed
        integer         :: nlogical, nphysical, npackages, i, nprocs, nthr, ncpus, ngpus
        call get_cpu_info(model, nlogical, nphysical, npackages, level_names, level_cores)
        nprocs = 1
        nthr   = 1
        !$ nprocs = omp_get_num_procs()
        !$ nthr   = omp_get_max_threads()
        write(logfhandle,'(a)') '>>> CPU'
        write(logfhandle,FMT) 'model',             known(model)
        write(logfhandle,FMT) 'packages',          count_str(npackages)
        write(logfhandle,FMT) 'physical cores',    count_str(nphysical)
        write(logfhandle,FMT) 'logical cores',     count_str(nlogical)
        do i = 1, size(level_names)
            write(logfhandle,FMT) known(level_names(i)%to_char())//' cores', count_str(level_cores(i))
        end do
        write(logfhandle,FMT) 'memory',            bytes2str(get_node_mem_total_bytes())
        write(logfhandle,FMT) 'OpenMP processors', int2str(nprocs)
        write(logfhandle,FMT) 'OpenMP threads',    int2str(nthr)
        ncpus = 0
        ngpus = -1
        if( cline%defined('ncpus') ) ncpus = cline%get_iarg('ncpus')
        if( cline%defined('ngpus') ) ngpus = cline%get_iarg('ngpus')
        ! the GPU is looked at unless the caps leave none
        call survey%new(look_gpu=ngpus /= 0)
        write(logfhandle,'(a)') '>>> NODE'
        call survey%print(logfhandle, FMT)
        call allowed%new(survey, ncpus, ngpus)
        write(logfhandle,'(a)') '>>> ALLOWANCE'
        call allowed%print(logfhandle, FMT)
        call allowed%kill
        call survey%kill
        call simple_end('**** SIMPLE_INFO_MACHINE NORMAL STOP ****', print_simple=.false.)

    contains

        function known( str ) result( out )
            character(len=*), intent(in) :: str
            character(len=:), allocatable :: out
            if( len_trim(str) > 0 )then
                out = trim(str)
            else
                out = 'unknown'
            endif
        end function known

        function count_str( n ) result( out )
            integer, intent(in) :: n
            character(len=:), allocatable :: out
            if( n < 0 )then
                out = 'unknown'
            else
                out = int2str(n)
            endif
        end function count_str

    end subroutine exec_info_machine

end module simple_commanders_checks
