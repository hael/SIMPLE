!@descr: constructor and semantic execution, source, derivation, and validation phases for SIMPLE parameters
submodule(simple_parameters) simple_parameters_phases
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use simple_sp_project,             only: sp_project
use simple_atoms,                  only: parse_element_list
implicit none
#include "simple_local_flags.inc"

contains

    module subroutine new(self, cline, silent)
        class(parameters), intent(inout)        :: self
        class(cmdline),    intent(inout)        :: cline
        logical,           optional, intent(in) :: silent
        character(len=1) :: checkupfile(50)
        integer          :: cntfile
        logical          :: ssilent
        select type(self)
            type is(parameters)
                self = parameters(box_extract=0, hpind_fsc=0, kfromto=[0,0], lplims2D=[0.,0.,0.], &
                    &smpd_downscale=0., smpd_targets2D=[0.,0.], total_dose=0.)
            class default
                THROW_HARD('Unsupported parameters dynamic type; simple_parameters_ctor')
        end select
        call self%init_dynamic_defaults()
        ssilent = .false.
        if( present(silent) ) ssilent = silent
        call seed_rnd
        cntfile = 0
        call self%parse_inputs(cline, cntfile, checkupfile)
        call self%setup_execution_context(cline, ssilent)
        call self%resolve_parameter_sources(cline, cntfile, checkupfile)
        call self%derive_sampling_settings(cline)
        call self%derive_parallel_settings(cline)
        call self%derive_image_settings(cline)
        call self%validate_parameter_consistency(cline)
        if( L_VERBOSE_GLOB ) write(logfhandle,'(A)') '>>> DONE PROCESSING PARAMETERS'
    end subroutine new

    module subroutine setup_execution_context(self, cline, silent)
        use simple_syslib, only: resolve_project_files
        use simple_fileio, only: executable_name
        class(parameters), intent(inout) :: self
        class(cmdline),    intent(inout) :: cline
        logical,           intent(in)    :: silent
        type(string), allocatable :: sp_files(:)
        type(string)              :: str_tmp, absname
        integer                   :: i, idir, nsp_files
        call simple_getcwd(self%cwd)
        if( .not. allocated(CWD_GLOB_ORIG) ) allocate(CWD_GLOB_ORIG, source=self%cwd%to_char())
        CWD_GLOB = self%cwd%to_char()
        self%pid = get_process_id()
        ! Directory names do not determine whether this is a public command, worker or stream.
        self%executable = executable_name()
        if( cline%defined('part') )then
            self%l_distr_worker = .true.
            part_glob = self%part
        else
            self%l_distr_worker = .false.
            part_glob = 1
        endif
        l_distr_worker_glob = self%l_distr_worker
        ! Test commands use the same parameters lifecycle as production
        ! commands, including mkdir=yes project copying and input-path
        ! resolution.  Their UI records live in the test table rather than
        ! the production table, so fall back to that table when needed.
        call get_prg_ptr(self%prg, self%ptr2prg)
        if( .not.associated(self%ptr2prg) ) call get_test_prg_ptr(self%prg, self%ptr2prg)
        call self%last_prev_dir%kill
        if( .not. cline%defined('projfile') )then
            call resolve_project_files(self%cwd, self%last_prev_dir, idir, sp_files)
            if( allocated(sp_files) )then
                nsp_files = size(sp_files)
            else
                nsp_files = 0
            endif
        else
            idir = find_next_int_dir_prefix(self%cwd, self%last_prev_dir)
            nsp_files = 0
        endif
        if( associated(self%ptr2prg) .and. self%executable /= 'simple_private_exec' )then
            self%sp_required = self%ptr2prg%requires_sp_project()
            if( trim(self%prg%to_char()) == 'model_cavgs_rejection' .and. &
                (trim(self%quality_mode) == 'learn' .or. trim(self%quality_mode) == 'promote' .or. &
                 (trim(self%quality_mode) == 'evaluate' .and. cline%defined('filetab'))) ) &
                self%sp_required = .false.
            if( .not. cline%defined('projfile') .and. self%sp_required )then
                if( nsp_files > 1 )then
                    write(logfhandle,*) 'Multiple *simple project files detected'
                    do i=1,nsp_files
                        write(logfhandle,*) sp_files(i)%to_char()
                    end do
                    THROW_HARD('a unique *.simple project could NOT be identified; setup_execution_context')
                endif
            endif
        else
            self%sp_required = .false.
        endif
        if( nsp_files == 0 .and. self%sp_required .and. .not. cline%defined('projfile') )then
            write(logfhandle,*) 'program: ', self%prg%to_char(), ' requires a project file!'
            write(logfhandle,*) 'cwd:     ', self%cwd%to_char()
            THROW_HARD('no *.simple project file identified; setup_execution_context')
        endif
        if( nsp_files == 1 .and. self%sp_required )then
            if( .not. cline%defined('projfile') ) self%projfile = sp_files(1)%to_char()
            str_tmp       = get_fbody(basename(self%projfile), string('simple'))
            self%projname = str_tmp%to_char()
            if( .not. cline%defined('projfile') ) call cline%set('projfile', self%projname//'.simple')
            if( .not. cline%defined('projname') ) call cline%set('projname', self%projname)
        endif
        if( self%projfile .ne. '' )then
            if( file_exists(self%projfile) )then
                absname       = simple_abspath(self%projfile)
                self%projfile = absname%to_char()
                str_tmp       = get_fbody(basename(absname), string('simple'))
                self%projname = str_tmp%to_char()
            endif
        endif
        ! a partition worker reads its master's project and writes part files (a stream job owns its job project)
        if( allocated(worker_projfile_glob) ) deallocate(worker_projfile_glob)
        if( self%l_distr_worker .and. self%stream .ne. 'yes' .and. self%projfile .ne. '' )then
            worker_projfile_glob = self%projfile%to_char()
        endif
        if( self%mkdir .eq. 'yes' )then
            if( associated(self%ptr2prg) .and. self%executable /= 'simple_private_exec' )then
                if( self%prg .eq. 'mkdir' )then
                    self%exec_dir = int2str(idir)//'_'//self%dir%to_char()
                else if( cline%defined('dir_exec') )then
                    if( self%executable == 'simple_stream' )then
                        self%exec_dir = self%dir_exec
                    else
                        self%exec_dir = int2str(idir)//'_'//self%dir_exec%to_char()
                    endif
                else
                    if( self%outdir .eq. '' )then
                        self%exec_dir = int2str(idir)//'_'//self%prg%to_char()
                    else
                        self%exec_dir = self%outdir
                    endif
                endif
                call simple_mkdir(filepath(string(PATH_HERE), self%exec_dir))
                if( self%prg .eq. 'mkdir' ) return
                if( .not. silent ) write(logfhandle,'(a)') '>>> EXECUTION DIRECTORY: '//self%exec_dir%to_char()
                call simple_chdir(filepath(string(PATH_HERE), self%exec_dir))
                if( self%sp_required )then
                    call simple_copy_file(self%projfile, filepath(string(PATH_HERE), basename(self%projfile)))
                    self%projfile = filepath(string(PATH_HERE), basename(self%projfile))
                    absname       = simple_abspath(self%projfile)
                    self%projfile = absname
                    str_tmp       = get_fbody(basename(self%projfile), string('simple'))
                    self%projname = str_tmp%to_char()
                    call cline%set('projfile', self%projfile)
                endif
                call simple_getcwd(self%cwd)
                CWD_GLOB = self%cwd%to_char()
            endif
        endif
        if( self%executable /= 'simple_private_exec' .and. STDOUT2LOG )then
            call fopen(logfhandle, status='replace', file=string(LOGFNAME), action='write')
        endif
    end subroutine setup_execution_context

    module subroutine resolve_parameter_sources(self, cline, cntfile, checkupfile)
        class(parameters), intent(inout) :: self
        class(cmdline),    intent(inout) :: cline
        integer,           intent(in)    :: cntfile
        character(len=1),  intent(in)    :: checkupfile(:)
        logical                   :: vol_defined(MAXS)
        type(binoris)             :: bos
        type(sp_project)          :: spproj
        type(ori)                 :: o
        type(string)              :: ctfflag
        real                      :: smpd
        integer                   :: i, ifoo, lfoo(3), box, nptcls, istate, cntfile_loc
        logical                   :: def_vol1, def_even, def_odd
        character(len=1)          :: checkupfile_loc(size(checkupfile))
        cntfile_loc = cntfile
        checkupfile_loc = checkupfile
        vol_defined = .false.
        do i=1,size(vol_defined)
            if( cline%defined(trim('vol')//int2str(i)) ) vol_defined(i) = .true.
        end do
        if( any(vol_defined) )then
            do i=1,size(vol_defined)
                if( vol_defined(i) ) call check_vol(self%vols(i))
            end do
        endif
        if( cline%defined('msklist') )then
            if( nlines(self%msklist) < MAXS ) call read_masks
        endif
        if( self%stk .eq. '' .and. cline%defined('vol_even') )then
            call find_ldim_nptcls(self%vol_even, self%ldim, ifoo)
            if( .not. cline%defined('box')      ) self%box      = self%ldim(1)
            if( .not. cline%defined('box_crop') ) self%box_crop = self%box
        else if( self%stk .eq. '' .and. vol_defined(1) )then
            call find_ldim_nptcls(self%vols(1), self%ldim, ifoo)
            if( .not. cline%defined('box')      ) self%box      = self%ldim(1)
            if( .not. cline%defined('box_crop') ) self%box_crop = self%box
        endif
        if( self%mkdir.eq.'yes' )then
            if( self%dir_meta%to_char([1,1])   .ne. PATH_SEPARATOR ) self%dir_meta   = PATH_PARENT//self%dir_meta%to_char()
            if( self%dir_movies%to_char([1,1]) .ne. PATH_SEPARATOR ) self%dir_movies = PATH_PARENT//self%dir_movies%to_char()
            if( self%dir_target%to_char([1,1]) .ne. PATH_SEPARATOR ) self%dir_target = PATH_PARENT//self%dir_target%to_char()
        endif
        if( cline%defined('oritype') )then
            select case(trim(self%oritype))
                case('mic')
                    self%spproj_iseg = MIC_SEG
                case('stk')
                    self%spproj_iseg = STK_SEG
                case('ptcl2D')
                    self%spproj_iseg = PTCL2D_SEG
                case('cls2D')
                    self%spproj_iseg = CLS2D_SEG
                case('cls3D')
                    self%spproj_iseg = CLS3D_SEG
                case('ptcl3D')
                    self%spproj_iseg = PTCL3D_SEG
                case('out')
                    self%spproj_iseg = OUT_SEG
                case('optics')
                    self%spproj_iseg = OPTICS_SEG
                case('projinfo')
                    self%spproj_iseg = PROJINFO_SEG
                case('jobproc')
                    self%spproj_iseg = JOBPROC_SEG
                case('compenv')
                    self%spproj_iseg = COMPENV_SEG
                case DEFAULT
                    write(logfhandle,*) 'oritype: ', trim(self%oritype)
                    THROW_HARD('unsupported oritype; resolve_parameter_sources')
            end select
        else
            self%oritype     = 'ptcl3D'
            self%spproj_iseg = PTCL3D_SEG
        endif
        if( file_exists(self%projfile) )then
            if( self%stream.eq.'no' )then
                if( self%spproj_iseg==OUT_SEG .or. self%spproj_iseg==CLS3D_SEG )then
                    call spproj%read_segment('out', self%projfile)
                    call spproj%get_imginfo_from_osout(smpd, box, nptcls)
                    call spproj%kill
                    if( .not. cline%defined('smpd') )   self%smpd   = smpd
                    if( .not. cline%defined('box') )    self%box    = box
                    if( .not. cline%defined('nptcls') ) self%nptcls = nptcls
                else
                    call bos%open(self%projfile)
                    if( .not. cline%defined('nptcls') ) self%nptcls = bos%get_n_records(self%spproj_iseg)
                    call o%new(is_ptcl=.false.)
                    select case(self%spproj_iseg)
                        case(MIC_SEG)
                            call bos%read_first_segment_record(MIC_SEG, o)
                        case DEFAULT
                            call bos%read_first_segment_record(STK_SEG, o)
                    end select
                    if( o%isthere('smpd') .and. .not. cline%defined('smpd') ) self%smpd = o%get('smpd')
                    if( o%isthere('box')  .and. .not. cline%defined('box')  ) self%box  = nint(o%get('box'))
                    call o%kill
                endif
            endif
            if( .not. bos%is_opened() ) call bos%open(self%projfile)
            select case(trim(self%oritype))
                case('ptcl2D', 'ptcl3D')
                    call bos%read_first_segment_record(STK_SEG, o)
            end select
            if( .not. cline%defined('ctf') )then
                if( o%exists() )then
                    if( o%isthere('ctf') )then
                        call o%getter('ctf', ctfflag)
                        self%ctf = ctfflag%to_char()
                    endif
                endif
            endif
            call bos%close
        else if( self%stk .ne. '' )then
            if( file_exists(self%stk) )then
                if( .not. cline%defined('nptcls') ) call find_ldim_nptcls(self%stk, lfoo, self%nptcls)
            else
                THROW_HARD('input stack (stk) '//self%stk%to_char()//' does not exist')
            endif
        else if( self%oritab .ne. '' )then
            if( .not. cline%defined('nptcls') .and. self%oritab%has_substr('.txt') ) self%nptcls = nlines(self%oritab)
        else if( self%refs .ne. '' )then
            if( file_exists(self%refs) )then
                if( .not. cline%defined('box') )then
                    call find_ldim_nptcls(self%refs, self%ldim, ifoo)
                    self%ldim(3) = 1
                    self%box = self%ldim(1)
                endif
                if( .not. cline%defined('box_crop') )then
                    call find_ldim_nptcls(self%refs, self%ldim, ifoo)
                    self%ldim(3) = 1
                    self%box_crop = self%ldim(1)
                endif
            endif
        endif
        call set_ldim_box_from_stk
        self%scale_movies = 1.0
        if( trim(self%downscale).eq.'yes' )then
            if( .not. cline%defined('smpd_downscale') ) self%smpd_downscale = self%smpd
            self%scale_movies = self%smpd / self%smpd_downscale
            if( self%scale_movies > 1.0 )then
                self%smpd_downscale = self%smpd
                self%scale_movies   = 1.0
            endif
        endif
        ! The reconstruct3D UI uses zero as the sentinel for the native box.
        ! Normalize it to an omitted value before deriving smpd_crop so the
        ! generic source-resolution logic never divides by zero.
        if( trim(self%prg%to_char()) == 'reconstruct3D' )then
            if( cline%defined('box_crop') .and. self%box_crop == 0 ) call cline%delete('box_crop')
        endif
        if( .not. cline%defined('box_crop') ) self%box_crop = self%box
        if( .not. cline%defined('smpd_crop') )then
            if( cline%defined('box_crop') )then
                self%smpd_crop = real(self%box)/real(self%box_crop) * self%smpd
            else
                self%smpd_crop = self%smpd
            endif
        endif
        call check_file_formats
        call double_check_file_formats
        call mkfnames
        if( self%box > 0 .and. self%box < 26 )then
            THROW_HARD('box needs to be larger than 26')
        endif
        if( self%box_crop > 0 .and. self%box_crop < 26 )then
            THROW_HARD('box_crop needs to be larger than 26')
        endif
        if( cline%defined('refs') )then
            self%refs_even = add2fbody(self%refs, self%ext, '_even')
            self%refs_odd  = add2fbody(self%refs, self%ext, '_odd')
        endif
        def_vol1 = cline%defined('vol1')
        def_even = cline%defined('vol_even')
        def_odd  = cline%defined('vol_odd')
        if( def_vol1 )then
            if( def_even )then
                THROW_HARD('vol1 and vol_even cannot be simultaneously part of the command line')
            endif
            if( def_odd )then
                THROW_HARD('vol1 and vol_odd cannot be simultaneously part of the command line')
            endif
        else
            if( def_even .and. def_odd )then
                if( def_vol1 )then
                    THROW_HARD('vol1 cannot be part of command line when vol_even and vol_odd are')
                endif
            else
                if( (def_even .eqv. .false.) .and. (def_odd .eqv. .false.) )then
                else
                    THROW_HARD('vol_even and vol_odd must be simultaneously part of the command line')
                endif
            endif
        endif
        if( def_even .or. def_odd .or. def_vol1 )then
            if( def_even .and. def_odd )then
                if( def_vol1 )then
                    THROW_HARD('vol1 cannot be part of command line when vol_even and vol_odd are')
                endif
                self%vols_even(1) = self%vol_even
                self%vols_odd(1)  = self%vol_odd
                self%vols(1)      = self%vol_even
            else
                if( def_vol1 )then
                    do istate=1,self%nstates
                        self%vols_even(istate) = add2fbody(self%vols(istate), self%ext, '_even')
                        self%vols_odd(istate)  = add2fbody(self%vols(istate), self%ext, '_odd')
                        if( self%prg%has_substr('refine') )then
                            if( .not. file_exists(self%vols_even(istate)) ) call simple_copy_file(self%vols(istate), self%vols_even(istate))
                            if( .not. file_exists(self%vols_odd(istate))  ) call simple_copy_file(self%vols(istate), self%vols_odd(istate))
                        endif
                    end do
                else
                    THROW_HARD('both vol_even and vol_odd need to be part of the command line')
                endif
            endif
        endif

    contains

        subroutine check_vol(volname, is_even)
            class(string),     intent(inout)        :: volname
            logical,           optional, intent(in) :: is_even
            type(string) :: vol, key
            if( present(is_even) )then
                if( is_even )then
                    key = 'vol_even'
                else
                    key = 'vol_odd'
                endif
            else
                key = 'vol'//int2str(i)
            endif
            if( cline%defined(key%to_char()) )then
                vol = cline%get_carg(key%to_char())
                if( vol%to_char([1,1]).eq.PATH_SEPARATOR )then
                    volname = vol
                    if( .not. file_exists(volname) ) THROW_HARD('input volume '//volname%to_char()//' does not exist')
                else
                    if( self%mkdir .eq. 'yes' ) call cline%set(key%to_char(), PATH_PARENT//vol%to_char())
                    volname = cline%get_carg(key%to_char())
                    if( .not. file_exists(volname) )then
                        THROW_HARD('input volume '//volname%to_char()//' does not exist')
                    else
                        call cline%set(key%to_char(), simple_abspath(volname, check_exists=.false.))
                    endif
                endif
            endif
        end subroutine check_vol

        subroutine read_masks
            type(string) :: filename, name
            integer      :: nl, fnr, i, io_stat, ios
            filename = cline%get_carg('msklist')
            if( filename%to_char([1,1]).ne.PATH_SEPARATOR )then
                if( self%mkdir.eq.'yes' ) filename = PATH_PARENT//filename%to_char()
            endif
            nl = nlines(filename)
            call fopen(fnr, file=filename, iostat=io_stat)
            if(io_stat /= 0) call fileiochk("parameters ; read_masks error opening "//filename%to_char(), io_stat)
            do i=1,nl
                call name%readline(fnr, ios)
                if( ios /= 0 ) exit
                self%mskvols(i) = trim(name%to_char())
            end do
            call fclose(fnr)
        end subroutine read_masks

        subroutine check_file_formats
            integer :: ii, jj
            if( cntfile_loc > 0 )then
                do ii=1,cntfile_loc
                    do jj=1,cntfile_loc
                        if( ii == jj ) cycle
                        if( checkupfile_loc(ii) == checkupfile_loc(jj) ) cycle
                    end do
                end do
                call self%set_img_format(checkupfile_loc(1))
            endif
        end subroutine check_file_formats

        subroutine double_check_file_formats
            type(string)     :: fname
            character(len=1) :: form
            integer          :: funit, io_stat, ios
            if( cntfile_loc == 0 )then
                if( cline%defined('filetab') )then
                    if( trim(self%prg%to_char()) == 'model_cavgs_rejection' .and. &
                        (trim(self%quality_mode) == 'learn' .or. trim(self%quality_mode) == 'evaluate') ) return
                    call fopen(funit, status='old', file=self%filetab, iostat=io_stat)
                    call fileiochk("In parameters::double_check_file_formats fopen failed "//self%filetab%to_char(), io_stat)
                    call fname%readline(funit, ios)
                    form = fname2format(fname)
                    call fclose(funit)
                    call self%set_img_format(form)
                endif
            endif
        end subroutine double_check_file_formats

        subroutine mkfnames
            if( .not. cline%defined('outstk') ) self%outstk = 'outstk'//self%ext%to_char()
            if( .not. cline%defined('outvol') ) self%outvol = 'outvol'//self%ext%to_char()
        end subroutine mkfnames

        subroutine set_ldim_box_from_stk
            integer :: ifoo
            if( cline%defined('stk') )then
                if( file_exists(self%stk) )then
                    if( .not. cline%defined('box') )then
                        call find_ldim_nptcls(self%stk, self%ldim, ifoo)
                        self%ldim(3) = 1
                        self%box     = self%ldim(1)
                        if( .not. cline%defined('box_crop') ) self%box_crop = self%box
                    endif
                else
                    write(logfhandle,'(a)')      'simple_parameters :: set_ldim_box_from_stk'
                    write(logfhandle,'(a,1x,a)') 'Stack file does not exist!', self%stk%to_char()
                    THROW_HARD("set_ldim_box_from_stk")
                endif
            endif
        end subroutine set_ldim_box_from_stk

    end subroutine resolve_parameter_sources

    module subroutine derive_sampling_settings(self, cline)
        class(parameters), intent(inout) :: self
        class(cmdline),    intent(inout) :: cline
        self%l_ufrac_trec_defined = cline%defined('ufrac_trec')
        self%l_state_defined      = cline%defined('state')
        if( self%update_frac <= .99 )then
            self%l_update_frac = .true.
            self%l_trail_rec   = trim(self%trail_rec).eq.'yes'
            self%l_assign_all  = trim(self%assign_all).eq.'yes'
        else
            self%update_frac   = 1.0
            self%l_update_frac = .false.
            self%l_trail_rec   = .false.
            self%l_assign_all  = .false.
        endif
        self%l_update_missing = trim(self%update_missing).eq.'yes'
        self%l_greedy_smpl = trim(self%greedy_sampling).eq.'yes'
        self%l_sticky_sampling       = trim(self%sticky_sampling).eq.'yes' .or. trim(self%sticky_sampling).eq.'keep' &
            &.or. trim(self%sticky_sampling).eq.'best'
        self%l_sticky_keep           = trim(self%sticky_sampling).eq.'keep'
        self%l_sticky_best           = trim(self%sticky_sampling).eq.'best'
        self%l_scan_exit             = trim(self%scan_exit).eq.'yes'
    end subroutine derive_sampling_settings

    module subroutine derive_parallel_settings(self, cline)
        use simple_gpu_utils, only: set_offload_device
        class(parameters), intent(inout) :: self
        class(cmdline),    intent(inout) :: cline
        logical :: nparts_set
        integer :: nthr
        ! 'even' unless the command line asks for another (the streaming stages ask for 'stream')
        if( .not. cline%defined('split_mode') ) self%split_mode = 'even'
        nparts_set      = .false.
        if( cline%defined('nparts') ) nparts_set = .true.
        if( .not. cline%defined('numlen') )then
            if( nparts_set ) self%numlen = len(int2str(self%nparts))
        endif
        if( .not. cline%defined('ncunits') ) self%ncunits = self%nparts
        if( cline%defined('nthr') )then
            nthr = cline%get_iarg('nthr')
            if( nthr == 0 )then
                !$ self%nthr = omp_get_max_threads()
                !$ call omp_set_num_threads(self%nthr)
            else
                !$ call omp_set_num_threads(self%nthr)
            endif
        else
            !$ self%nthr = omp_get_max_threads()
            !$ call omp_set_num_threads(self%nthr)
        endif
        nthr_glob = self%nthr
        call set_offload_device(cline, self%device)
    end subroutine derive_parallel_settings

    module subroutine derive_image_settings(self, cline)
        class(parameters), intent(inout) :: self
        class(cmdline),    intent(inout) :: cline
        real    :: mskdiam_default, msk_default
        integer :: lfoo(3), ncls
        if( .not. cline%defined('xdim') ) self%xdim = self%box / 2
        self%xdimpd     = round2even(KBALPHA*real(self%box/2))
        self%boxpd      = 2*self%xdimpd
        self%box_croppd = 2*round2even(KBALPHA*real(self%box_crop/2))
        self%dstep   = real(self%box-1)   * self%smpd
        self%dsteppd = real(self%boxpd-1) * self%smpd
        if( .not. cline%defined('hp') ) self%hp = 0.5*self%dstep
        self%fny = 2.*self%smpd
        if( .not. cline%defined('lpstop') ) self%lpstop = self%fny
        if( self%fny > 0. ) self%tofny = nint(self%dstep/self%fny)
        self%lpstart = max(self%lpstart, self%fny)
        self%lpstop  = max(self%lpstop,  self%fny)
        self%lplims2D(1)       = max(self%fny, self%lpstart)
        self%lplims2D(2)       = max(self%fny, self%lplims2D(1) - (self%lpstart - self%lpstop)/2.)
        self%lplims2D(3)       = max(self%fny, self%lpstop)
        self%smpd_targets2D(1) = min(MAX_SMPD, self%lplims2D(2)*LP2SMPDFAC2D)
        self%smpd_targets2D(2) = min(MAX_SMPD, self%lplims2D(3)*LP2SMPDFAC2D)
        mskdiam_default = (real(self%box) - COSMSKHALFWIDTH) * self%smpd
        msk_default     = round2even((real(self%box) - COSMSKHALFWIDTH) / 2.)
        if( cline%defined('mskdiam') )then
            self%msk = round2even((self%mskdiam / self%smpd) / 2.)
            if( self%msk > msk_default )then
                if( msk_default > 0. )then
                    THROW_WARN('Mask diameter too large, falling back on default value')
                    self%mskdiam = mskdiam_default
                    self%msk     = msk_default
                endif
            endif
            if( self%msk < 0.1 )then
                if( msk_default > 0. )then
                    THROW_WARN('Mask diameter zero, falling back on default value: '//trim(real2str(mskdiam_default))//' A')
                    self%mskdiam = mskdiam_default
                    self%msk     = msk_default
                endif
            endif
        else
            self%mskdiam = mskdiam_default
            self%msk     = msk_default
        endif
        if( self%box > 0 )then
            if( .not. cline%defined('msk_crop') )then
                self%msk_crop = min(round2even((real(self%box_crop)-COSMSKHALFWIDTH)/2.), &
                    &round2even(self%msk * real(self%box_crop) / real(self%box)))
            endif
            ! the box's mask, under which a particle searching the polar shift map's disk is prepared
            self%msk_box      = round2even((real(self%box) - COSMSKHALFWIDTH) / 2.)
            self%msk_box_crop = round2even((real(self%box_crop) - COSMSKHALFWIDTH) / 2.)
        endif
        if( self%box > 0 )then
            if( .not. cline%defined('pftsz') ) self%pftsz = magic_pftsz(self%msk_crop)
        endif
        self%l_lpset  = cline%defined('lp')
        self%l_envfsc = self%envfsc .ne. 'no'
        if( cline%defined('preimage_auto') ) self%l_preimage_auto = (trim(self%preimage_auto).eq.'yes')
        if( cline%defined('gauref') ) self%l_gauref = (trim(self%gauref).eq.'yes')
        if( self%wcrit .ne. 'no' )then
            select case(trim(self%wcrit))
                case('softmax')
                    self%wcrit_enum = CORRW_CRIT
                case('zscore')
                    self%wcrit_enum = CORRW_ZSCORE_CRIT
                case('sum')
                    self%wcrit_enum = RANK_SUM_CRIT
                case('cen')
                    self%wcrit_enum = RANK_CEN_CRIT
                case('exp')
                    self%wcrit_enum = RANK_EXP_CRIT
                case('inv')
                    self%wcrit_enum = RANK_INV_CRIT
                case('uniform')
                    self%wcrit_enum = UNIFORM_CRIT
                case DEFAULT
                    THROW_HARD('unsupported correlation weighting method')
            end select
        endif
        select case(trim(self%regpass))
            case('yes','no')
            case DEFAULT
                THROW_HARD('regpass must be yes or no')
        end select
        self%l_regpass        = trim(self%regpass).eq.'yes'
        if( self%regpass_fsc <= 0. .or. self%regpass_fsc >= 1. ) THROW_HARD('regpass_fsc must be in (0,1)')
        self%l_autoscale      = self%autoscale .eq. 'yes'
        if( .not. cline%defined('newbox') )then
            if( cline%defined('scale') ) self%newbox = find_magic_box(nint(self%scale*real(self%box)))
        endif
        self%kfromto = 2
        if( cline%defined('hp') ) self%kfromto(1) = max(2, int(self%dstep/self%hp))
        self%lp         = max(self%fny, self%lp)
        self%kfromto(2) = int(self%dstep/self%lp)
        if( .not. cline%defined('ydim') ) self%ydim = self%xdim
        if( cline%defined('xdim') ) self%ldim = [self%xdim, self%ydim, 1]
        if( cline%defined('box') )  self%ldim = [self%box, self%box, 1]
        self%eullims(:,1) = 0.
        self%eullims(:,2) = 359.99
        self%eullims(2,2) = 180.
        if( .not. cline%defined('nran') ) self%nran = self%nptcls
        if( .not. cline%defined('clip') ) self%clip = self%box
        if( file_exists(self%refs) )then
            call find_ldim_nptcls(self%refs, lfoo, ncls)
            if( cline%defined('ncls') )then
                if( ncls /= self%ncls )then
                    write(logfhandle,*)'ncls in ', self%refs%to_char(), ' : ', ncls
                    write(logfhandle,*)'self%ncls : ', self%ncls
                    THROW_HARD('input number of clusters (ncls) not consistent with the number of references in stack (p%refs)')
                endif
            else
                self%ncls = ncls
            endif
        endif
        self%l_remap_cls = self%remap_cls .eq. 'yes'
        if( .not. cline%defined('top') )   self%top   = self%nptcls
        if( .not. cline%defined('noris') ) self%noris = self%nptcls
        if( .not. cline%defined('moldiam') ) self%moldiam = 2. * self%msk * self%smpd
    end subroutine derive_image_settings

    module subroutine validate_parameter_consistency(self, cline)
        class(parameters), intent(inout) :: self
        class(cmdline),    intent(inout) :: cline
        type(atoms)                   :: atoms_obj
        type(string)                  :: errmsg
        character(len=2), allocatable :: symbols(:)
        character(len=5)              :: selector
        integer                       :: binwidth_min
        logical                       :: l_box_from_stk
        select case(trim(self%mirr_proj))
            case('no','yes')
            case DEFAULT
                THROW_HARD('mirr_proj must be no or yes')
        end select
        if( self%mirr_proj == 'yes' )then
            if( self%nspace < 2 ) THROW_HARD('mirr_proj=yes requires positive even nspace')
            if( mod(self%nspace,2) /= 0 ) THROW_HARD('mirr_proj=yes requires even nspace')
        endif
        if( self%prg == 'select_micrographs' )then
            if( self%nmics < 1 .or. self%state < 1 .or. self%nspace < 1 .or. self%subset_max_nodes < 1 )then
                THROW_HARD('select_micrographs requires positive nmics, state, nspace and subset_max_nodes')
            endif
            select case(trim(self%subset_mode))
                case('quality_coverage','particles')
                case default
                    THROW_HARD('subset_mode must be quality_coverage or particles')
            end select
            select case(trim(self%subset_score))
                case('corr','corr_cart','none')
                case default
                    THROW_HARD('subset_score must be corr, corr_cart or none')
            end select
            if( trim(self%subset_mode) == 'quality_coverage' .and. mod(self%nspace,2) /= 0 )then
                THROW_HARD('quality_coverage requires an even nspace')
            endif
        endif
        select case(trim(self%memreport))
            case('yes','no')
            case DEFAULT
                THROW_HARD('memreport must be yes or no')
        end select
        select case(trim(self%sticky_sampling))
            case('yes','no','keep','best')
            case DEFAULT
                THROW_HARD('sticky_sampling must be yes, no, keep or best')
        end select
        if( self%nu_stage < 0 ) THROW_HARD('nu_stage must be non-negative (0 = default)')
        if( self%gold_std_stage < 0 ) THROW_HARD('gold_std_stage must be non-negative (0 = workflow default)')
        ! 5 is the earliest NU filtering works: the alignment must be good enough for
        ! the local-resolution estimate, or the filter reinforces it into a hole.
        ! nu_stage 3 and 4 were tried on PfCRT and streptavidin (2026-10-19)
        if( self%nu_stage > 0 .and. self%nu_stage < 5 ) &
            &THROW_HARD('nu_stage must be at least 5: earlier stages do not support NU filtering')
        select case(trim(self%scan_exit))
            case('yes','no')
            case DEFAULT
                THROW_HARD('scan_exit must be yes or no')
        end select
        select case(trim(self%prob_post_diag))
            case('yes')
                self%l_prob_post_diag = .true.
            case('no')
                self%l_prob_post_diag = .false.
            case DEFAULT
                THROW_HARD('prob_post_diag must be yes or no')
        end select
        select case(trim(self%shift_prior))
            case('yes')
                self%l_shift_prior = .true.
            case('no')
                self%l_shift_prior = .false.
            case DEFAULT
                THROW_HARD('shift_prior must be yes or no')
        end select
        ! the probability tables' posterior draws: their tempering factor, and no ramp unless an end is given (the
        ! run stays at prob_beta)
        if( .not. (self%prob_beta > 0.) ) THROW_HARD('prob_beta must be positive')
        if( .not. (self%prob_beta_end > 0.) ) self%prob_beta_end = self%prob_beta
        if( .not. all(ieee_is_finite([self%sigma2_weight_start,self%sigma2_weight_end,self%sigma2_weight])) ) &
            &THROW_HARD('sigma2 annealing weights must be finite')
        if( self%sigma2_anneal == 'no' )then
            if( min(self%sigma2_weight_start,self%sigma2_weight_end,self%sigma2_weight) < 0. ) &
                &THROW_HARD('sigma2 annealing weights below 0 need sigma2_anneal=yes')
        endif
        if( min(self%sigma2_weight_start,self%sigma2_weight_end,self%sigma2_weight) < -1. .or. &
            &max(self%sigma2_weight_start,self%sigma2_weight_end,self%sigma2_weight) > 1. ) &
            &THROW_HARD('sigma2 annealing weights must be in [-1,1]')
        if( self%sigma2_weight_start > self%sigma2_weight_end ) THROW_HARD('sigma2 annealing weights must increase')
        if( self%topk < 1 ) THROW_HARD('topk must be 1 (the committed pose alone) or more')
        select case(trim(self%balance))
            case('none','class','cavg')
            case DEFAULT
                THROW_HARD('balance must be none, class or cavg')
        end select
        select case(trim(self%ref_pose_init))
            case('cc','none')
            case DEFAULT
                THROW_HARD('ref_pose_init must be cc or none')
        end select
        select case(trim(self%cc_emit_sigma))
            case('yes','no')
            case DEFAULT
                THROW_HARD('internal cc_emit_sigma must be yes or no')
        end select
        select case(trim(self%sigma_commit_deferred))
            case('yes','no')
            case DEFAULT
                THROW_HARD('internal sigma_commit_deferred must be yes or no')
        end select
        if( self%memreport_interval < 1 ) THROW_HARD('memreport_interval must be at least 1 second')
        if( self%walltime <= 0 )then
            THROW_HARD('Walltime cannot be negative!')
        else if( self%walltime > WALLTIME_DEFAULT )then
            THROW_WARN('Walltime is superior to maximum allowed of 23h59mins, resetting it to this value')
            self%walltime = WALLTIME_DEFAULT
        endif
        if( self%scale < 0.00001 )then
            THROW_HARD('scale out if range, should be > 0')
        endif
        ! CTF phase-shift search window, in degrees. The fitting objective is |CTF|,
        ! which is periodic in the phase with period 180 degrees, so a window spanning
        ! 180 degrees or more admits two solutions 180 degrees apart that score
        ! identically but give transfer functions of opposite sign. Which one is found
        ! is then decided by noise, and mixing both across a data set makes 2D class
        ! averages cancel. A narrower window contains a single branch.
        if( self%phshift_min < 0. .or. self%phshift_min >= 360. )then
            THROW_HARD('phshift_min must be in [0,360) degrees')
        endif
        if( self%phshift_max < 0. .or. self%phshift_max > 360. )then
            THROW_HARD('phshift_max must be in [0,360] degrees')
        endif
        if( self%phshift_min > self%phshift_max ) THROW_HARD('phshift_min must not exceed phshift_max')
        if( self%phshift_step <= 0. ) THROW_HARD('phshift_step must be positive')
        if( trim(self%fit_phshift) .eq. 'yes' .and. (self%phshift_max - self%phshift_min) >= 180. )then
            THROW_WARN('phshift search window spans >= 180 degrees, so the sign of the fitted CTF &
                &is ambiguous and may differ between micrographs. Narrow phshift_min/phshift_max to &
                &less than 180 degrees around the expected phase (e.g. 120 to 179 for a phase near 180).')
        endif

        if( cline%defined('msk') )then
            THROW_HARD('msk (mask radius in pixels) is deprecated! Use mskdiam (mask diameter in A)')
        endif
        select case(trim(self%automsk))
            case('density','nu','order','tight','no')
            case DEFAULT
                THROW_HARD('Unsupported automsk mode: '//trim(self%automsk))
        end select
        if( trim(self%prg%to_char()) == 'mask' .or. trim(self%prg%to_char()) == 'automask' )then
            if( trim(self%automsk) == 'nu' .or. trim(self%automsk) == 'order' ) &
                &THROW_HARD('standalone masking accepts automsk=no, density or tight')
        endif
        select case(trim(self%nu_envmsk))
            case('yes','no')
            case DEFAULT
                THROW_HARD('nu_envmsk must be yes or no')
        end select
        select case(trim(self%objfun))
            case('cc')
                self%cc_objfun = OBJFUN_CC
            case('euclid')
                self%cc_objfun = OBJFUN_EUCLID
            case DEFAULT
                write(logfhandle,*) 'objfun flag: ', trim(self%objfun)
                THROW_HARD('unsupported objective function')
        end select
        select case(trim(self%rec_backend))
            case('gridding','pcg')
            case DEFAULT
                THROW_HARD('rec_backend must be gridding or pcg')
        end select
        select case(trim(self%wave_model))
            case('projection','first_born','rytov','multislice')
            case DEFAULT
                THROW_HARD('wave_model must be projection, first_born, rytov or multislice')
        end select
        select case(trim(self%ewald))
            case('neg','pos','no')
            case DEFAULT
                THROW_HARD('ewald must be neg, pos or no')
        end select
        select case(trim(self%m_estimator))
            case('no','flex')
            case DEFAULT
                THROW_HARD('m_estimator must be no or flex')
        end select
        self%l_m_estimator_flex = trim(self%m_estimator) == 'flex'
        select case(trim(self%rec_states_backend))
            case('gridding','pcg')
            case DEFAULT
                THROW_HARD('rec_states_backend must be gridding or pcg')
        end select
        select case(trim(self%mode))
            case('single','tree')
            case DEFAULT
                THROW_HARD('mode must be single or tree')
        end select
        select case(trim(self%state_placement))
            case('kcenter','equal_occ')
            case DEFAULT
                THROW_HARD('state_placement must be kcenter or equal_occ')
        end select
        if( trim(self%state_placement) == 'equal_occ' .and. self%state_axis < 0 )then
            THROW_HARD('state_placement=equal_occ needs state_axis >= 0; a negative state_axis selects the density-spread path')
        endif
        select case(trim(self%rec_states))
            case('yes','no')
            case DEFAULT
                THROW_HARD('rec_states must be yes or no')
        end select
        ! automsk=density|nu implies envfsc=yes on both backends.
        ! On PCG the density envelope is the solve support of BOTH the base
        ! and the ML-regularized solve, so the FSC pair is envelope-constrained
        ! in the estimator; on gridding the same envelope (automask3D at
        ! envmsklp) is applied post hoc to the FSC pair with the
        ! phase-randomized correction. envfsc=yes is the closest post-hoc
        ! counterpart of the constrained estimate and keeps the two backends'
        ! FSCs, and therefore their ML regularization, on the same footing;
        ! it is derived here rather than requested separately.
        if( trim(self%automsk) == 'density' .or. trim(self%automsk) == 'nu' .or. trim(self%automsk) == 'order' )then
            if( .not. self%l_envfsc ) write(logfhandle,'(A)') '>>> automsk='//trim(self%automsk)//&
                &' implies envfsc=yes (rec_backend='//trim(self%rec_backend)//'); envfsc promoted'
            self%envfsc   = 'yes'
            self%l_envfsc = .true.
        endif
        ! The density envelope (envfsc mask, PCG solve support, NU evidence
        ! null shell) is dilated by at least ENVMSKWIDTH_A_MIN, converted to
        ! layers at the sampling the envelope is built at (smpd_crop) and
        ! rounded UP so the minimum is a lower bound, so the same physical
        ! envelope comes out at every crop level and in every program.
        ! The minimum replaces the DEFAULT only: an
        ! explicit binwidth on the command line wins in either direction, so
        ! a tighter envelope can be tested without touching the constant.
        if( self%l_envfsc .and. self%smpd_crop > TINY .and. .not. cline%defined('binwidth') )then
            binwidth_min = max(1, ceiling(ENVMSKWIDTH_A_MIN / self%smpd_crop - 1.e-4))
            if( self%binwidth < binwidth_min )then
                ! reported once, by the workflow driver; every subprocess
                ! applies the same rule silently
                select case(trim(self%prg%to_char()))
                    case('refine3D_auto','refine3D_local','solve3D','solve3D_cavgs','refine3D_states','classify3D_refs')
                        write(logfhandle,'(A,I0,A,F5.2,A,F6.3,A)') '>>> DENSITY ENVELOPE DILATION: ', binwidth_min, &
                            &' layers (', ENVMSKWIDTH_A_MIN, ' A at ', self%smpd_crop, ' A/pixel)'
                end select
                self%binwidth = binwidth_min
            endif
        endif
        ! even working grids only (doc/policies/even_working_grid_policy.md); a box read from a
        ! plain stk= header is checked by the transform, so image utilities still take any image
        l_box_from_stk = cline%defined('stk') .and. .not. cline%defined('box')
        if( .not. l_box_from_stk )then
            if( mod(self%box,2) /= 0 ) THROW_HARD('box must be even; working grids are transformed with an even phase origin')
            if( mod(self%box_crop,2) /= 0 ) THROW_HARD('box_crop must be even; working grids are transformed with an even phase origin')
        else if( cline%defined('box_crop') )then
            if( mod(self%box_crop,2) /= 0 ) THROW_HARD('box_crop must be even; working grids are transformed with an even phase origin')
        endif
        if( trim(self%prg%to_char()) == 'reconstruct3D' )then
            if( self%box_crop > self%box ) THROW_HARD('reconstruct3D box_crop cannot exceed the native box')
        endif
        ! pose_cont: no|yes on refine3D (yes, the scheduled Cartesian followup, from Phase 9 of the pose_cont
        ! refactoring); continuation uses refine3D_local, which derives refine
        select case(trim(self%pose_cont))
            case('yes','no')
            case('only')
                THROW_HARD('pose_cont=only is retired; use prg=refine3D_local without pose_cont')
            case DEFAULT
                THROW_HARD('pose_cont must be no or yes; use refine3D_local for continuous-only refinement')
        end select
        self%l_dose_weight = cline%defined('total_dose')
        if( self%fraction_dose_target < 0.01 )then
            THROW_HARD('Invalid : fraction_dose_target'//real2str(self%fraction_dose_target))
        endif
        self%l_eer_fraction = cline%defined('eer_fraction')
        select case(self%eer_upsampling)
            case(1,2)
            case DEFAULT
                THROW_HARD('eer_upsampling not supported: '//int2str(self%eer_upsampling))
        end select
        select case(trim(self%center_type))
            case('mass','seg','params')
            case DEFAULT
                THROW_HARD('Unsupported centering scheme: '//trim(self%center_type))
        end select
        self%l_lpauto           = .false.
        self%l_nonuniform       = .false.
        self%l_nonuniform_lpset = .false.
        select case(trim(self%filt_mode))
            case('none')
            case('uniform')
                self%l_lpauto = .true.
                self%l_lpset = .true.
            case('fsc')
                self%l_lpauto = .true.
                self%l_lpset = .true.
            case('nonuniform')
                self%l_nonuniform = .true.
            case('nonuniform_lpset')
                self%l_nonuniform       = .true.
                self%l_nonuniform_lpset = .true.
            case DEFAULT
                THROW_HARD('unsupported filt_mode flag')
        end select
        if( trim(self%automsk) == 'nu' .or. trim(self%automsk) == 'order' )then
            if( .not. self%l_nonuniform ) &
                &THROW_HARD('automsk=nu or order requires filt_mode=nonuniform or nonuniform_lpset')
        endif
        if( self%l_envfsc .and. self%envmsklp <= 0. ) &
            &THROW_HARD('envmsklp must be positive when envfsc=yes')
        ! automsk=tight only ever meant Otsu tightness in the standalone density
        ! masker. In 3D refinement density and nu select explicit envelope policies;
        ! their tightness controls are envmsklp/binwidth and nu_msk_sig.
        if( trim(self%automsk).eq.'tight' )then
            if( self%l_nonuniform )then
                THROW_HARD('automsk=tight is incompatible with nonuniform filtering; use automsk=density or nu')
            endif
        endif
        if( trim(self%nu_envmsk).eq.'yes' .or. &
            &(self%l_nonuniform .and. trim(self%automsk).ne.'no') )then
            if( self%nu_msk_sig < 0. ) THROW_HARD('nu_msk_sig must be non-negative')
            if( self%amsklp <= 0. ) THROW_HARD('amsklp must be positive for NU evidence masking')
        endif
        self%l_noise_reg = cline%defined('snr_noise_reg')
        if( self%l_noise_reg )then
            self%eps_bounds(2) = self%snr_noise_reg
            self%eps_bounds(1) = self%eps_bounds(2) / 2.
            self%eps           = self%eps_bounds(1)
        endif
        self%l_lam_anneal = trim(self%lam_anneal).eq.'yes'
        self%l_ml_reg     = trim(self%ml_reg).eq.'yes'
        if( self%l_ml_reg ) self%l_ml_reg = self%cc_objfun == OBJFUN_EUCLID
        self%l_gold_standard_resolved = self%stage > 0 .and. self%gold_std_stage > 0
        self%l_gold_standard = self%l_gold_standard_resolved .and. self%stage >= self%gold_std_stage
        select case(trim(self%unfil_unmasked))
            case('yes')
                if( trim(self%rec_backend) /= 'gridding' ) THROW_HARD('unfil_unmasked=yes requires gridding reconstruction')
                if( self%l_ml_reg ) THROW_HARD('unfil_unmasked=yes requires nonregularized reconstruction')
            case('no')
            case default
                THROW_HARD('internal unfil_unmasked must be yes or no')
        end select
        if( cline%defined('pcg_mskfile') )then
            ! accepted on both backends: the solve support under pcg, the envelope window under gridding
            if( .not. file_exists(self%pcg_mskfile) ) &
                &THROW_HARD('pcg_mskfile does not exist: '//self%pcg_mskfile%to_char())
        endif
        ! opt-in atomicity prior of the PCG reconstruction (simple_pcg_atomic_prior)
        select case(trim(self%atm_prior))
            case('yes')
                self%l_atm_prior = .true.
            case('no')
                self%l_atm_prior = .false.
            case DEFAULT
                THROW_HARD('atm_prior must be yes or no')
        end select
        if( self%l_atm_prior )then
            if( trim(self%rec_backend) /= 'pcg' ) THROW_HARD('atm_prior=yes requires rec_backend=pcg')
            if( cline%defined('pdbfile') )then
                if( .not. file_exists(self%pdbfile) ) THROW_HARD('atm_prior=yes: pdbfile does not exist')
            else
                if( trim(self%prg%to_char()) /= 'autorefine3D_nano' ) &
                    &THROW_HARD('atm_prior=yes requires the atom model pdbfile; program is '//trim(self%prg%to_char()))
            endif
            if( self%l_ml_reg )    THROW_HARD('atm_prior=yes requires ml_reg=no')
            if( self%l_nonuniform ) THROW_HARD('atm_prior=yes takes no nonuniform filtering')
        endif
        if( self%lambda_atm < 0. ) THROW_HARD('lambda_atm must be non-negative (0 = estimated)')
        if( self%bfac_data < 0. )  THROW_HARD('bfac_data must be non-negative')
        if( self%maxits_atm < 1 )  THROW_HARD('maxits_atm must be at least 1')
        self%l_bfac_data_fit = .not. cline%defined('bfac_data')
        self%l_incrreslim = trim(self%incrreslim) == 'yes' .and. .not. self%l_lpset
        self%l_bfac       = cline%defined('bfac')
        if( self%nspecies < 0 .or. self%nspecies > 3 ) THROW_HARD('nspecies must be 0 (from the data) to 3')
        if( self%min_nbrs < 0 ) THROW_HARD('min_nbrs must be 0 (no requirement) or positive')
        if( cline%defined('element') )then
            if( index(self%element, ',') > 0 )then
                ! a species list, brightest first: its length is the number of classes
                if( trim(self%prg%to_char()) /= 'detect_atomic_species' ) THROW_HARD('a list of elements is accepted by detect_atomic_species only')
                if( .not. parse_element_list(self%element, self%species, selector, errmsg) ) THROW_HARD(errmsg%to_char())
                self%l_species_list     = .true.
                self%nspecies           = size(self%species)
                self%element            = self%species(1)
            else
                if( .not. atoms_obj%element_exists(self%element) )then
                    THROW_HARD('Element: '//trim(self%element)//' unsupported for now')
                endif
                if( trim(self%prg%to_char()) == 'detect_atomic_species' )then
                    ! a compound selector names its two species
                    if( parse_element_list(self%element, symbols, selector, errmsg) )then
                        if( len_trim(selector) > 0 )then
                            if( cline%defined('nspecies') ) THROW_HARD('nspecies is set by the compound selector, do not give it')
                            self%species  = symbols
                            self%nspecies = size(symbols)
                        endif
                    endif
                endif
            endif
        endif
        select case(trim(self%pdb_bfac))
            case('yes')
                if( .not. cline%defined('pdbfile') ) THROW_HARD('pdb_bfac=yes needs pdbfile')
                self%l_pdb_bfac = .true.
            case('no')
                self%l_pdb_bfac = .false.
            case DEFAULT
                THROW_HARD('pdb_bfac must be yes or no')
        end select
        select case(trim(self%imgkind))
            case('movie','mic','ptcl','cavg','cavg3D','vol','vol_cavg')
            case DEFAULT
                write(logfhandle,*) 'imgkind: ', trim(self%imgkind)
                THROW_HARD('unsupported imgkind')
        end select
        self%l_prob_align_mode = .false.
        select case(trim(self%refine))
            case('prob','prob_neigh')
                self%l_prob_align_mode = .true.
            case DEFAULT
        end select
        ! the representation switch of a pass, derived once (plan section 6.4)
        select case(trim(self%cont_prior))
            case('none','shift','pose')
            case DEFAULT
                THROW_HARD('cont_prior must be none, shift or pose')
        end select
        if( .not. ieee_is_finite(self%cont_prior_shift_sigma) .or. self%cont_prior_shift_sigma < 0. ) &
            &THROW_HARD('cont_prior_shift_sigma must be finite and nonnegative')
        if( trim(self%cont_prior) /= 'none' )then
            if( trim(self%prg%to_char()) == 'refine3D_auto' ) &
                &THROW_HARD('Cartesian priors are not supported by refine3D_auto')
            if( trim(self%pose_cont) == 'yes' ) THROW_HARD('Cartesian priors do not support pose_cont=yes')
            if( trim(self%cont_prior) == 'pose' )then
                if( .not. ieee_is_finite(self%cont_prior_rot_sigma) .or. self%cont_prior_rot_sigma <= 0. ) &
                    &THROW_HARD('cont_prior=pose requires positive finite cont_prior_rot_sigma in degrees')
            endif
            if( self%cc_objfun /= OBJFUN_EUCLID ) THROW_HARD('Cartesian prior requires objfun=euclid')
            if( self%nstates /= 1 ) THROW_HARD('Cartesian prior requires one state')
            if( trim(self%prg%to_char()) == 'refine3D' .and. trim(self%refine) /= 'cont' ) &
                &THROW_HARD('Cartesian prior requires refine=cont')
        endif
        ! the continuous view refinement on polar sections (polar_continuous_view.md): the drawn pose of the local polar search,
        ! one state, a bank that is the coarse grid itself (nspace_sub = nspace, decision 8)
        select case(trim(self%cont_view))
            case('no','lbfgsb','lm')
            case DEFAULT
                THROW_HARD('cont_view must be no, lbfgsb or lm')
        end select
        self%l_cont_view = trim(self%cont_view) /= 'no'
        if( self%l_cont_view )then
            select case(trim(self%prg%to_char()))
                case('refine3D_local','refine3D')
                    if( trim(self%refine) /= 'prob_neigh' ) THROW_HARD('cont_view requires refine3D_local refine=prob_neigh')
                    if( self%nstates /= 1 ) THROW_HARD('cont_view refines one state')
                    if( self%cc_objfun /= OBJFUN_EUCLID ) THROW_HARD('cont_view requires objfun=euclid')
                    if( trim(self%oritype) /= 'ptcl3D' ) THROW_HARD('cont_view refines 3D particle poses')
                    if( self%prob_neigh_mode /= 'geom' .and. self%prob_neigh_mode /= 'state' ) THROW_HARD('cont_view supports prob_neigh_mode=geom|state')
                case DEFAULT
                    ! the master's reconstruction and assembly children inherit its command line and ignore the key
                    self%l_cont_view = .false.
            end select
        endif
        self%l_cart_refine = trim(self%refine) == 'cont'
        if( self%prg == 'refine3D' .and. self%sigma2_anneal == 'yes' )then
            if( self%cc_objfun /= OBJFUN_EUCLID ) THROW_HARD('sigma2_anneal requires objfun=euclid')
        endif
        self%l_cont_followup = .false.
        if( self%l_cart_refine )then
            ! a Cartesian pass refines the stored ptcl3D poses: the polar in-plane refinement is
            ! part of its five-parameter solve (the internal inpl_cont=yes default is overridden)
            ! (children of a refine3D run, assembly and postprocessing on other segments, inherit
            ! refine with the command line; the matcher's strategy checks its segment as well)
            if( trim(self%prg%to_char()) == 'refine3D' .and. trim(self%oritype) /= 'ptcl3D' ) &
                &THROW_HARD('refine=cont requires oritype=ptcl3D')
            ! its own rotation bound (also geom's cone): athres and prob_athres size the other polar searches
            if( .not. (self%athres_cont > 0. .and. self%athres_cont <= 180.) ) THROW_HARD('athres_cont must be in (0,180] degrees')
            if( .not. self%cont_conv_rot   > 0. ) THROW_HARD('cont_conv_rot must be positive')
            if( .not. self%cont_conv_shift > 0. ) THROW_HARD('cont_conv_shift must be positive')
            if( .not. (self%cont_conv_frac > 0. .and. self%cont_conv_frac <= 1.) ) THROW_HARD('cont_conv_frac must be in (0,1]')
            ! with pose_cont=yes it is the Cartesian followup the iteration strategy schedules after a
            ! discrete pass (C8, C19); the strategy refuses the pair on its own command line
            self%l_cont_followup = trim(self%pose_cont) == 'yes'
            self%inpl_cont = 'no'
        endif
        ! 2D's neighbourhood table (refine=prob_neigh on ptcl2D) draws the stochastic class neighbourhood only
        if( trim(self%oritype) == 'ptcl2D' .and. trim(self%refine) == 'prob_neigh' )then
            if( cline%defined('prob_neigh_mode') .and. trim(self%prob_neigh_mode) /= 'snhc' )&
                &THROW_HARD('2D refine=prob_neigh supports prob_neigh_mode=snhc only')
            self%prob_neigh_mode = 'snhc'
        endif
        select case(trim(self%prob_neigh_mode))
            case('state','geom','shc','snhc')
            case DEFAULT
                THROW_HARD('unsupported prob_neigh_mode; expected state|geom|shc|snhc')
        end select
        ! geom searches the directions within athres_cont of the previous orientation, refine=cont's bound
        if( trim(self%refine) == 'prob_neigh' .and. trim(self%prob_neigh_mode) == 'geom' )then
            if( .not. (self%athres_cont > 0. .and. self%athres_cont <= 180.) ) THROW_HARD('athres_cont must be in (0,180] degrees')
        endif
        select case(trim(self%pose_policy))
            case('local','global')
            case DEFAULT
                THROW_HARD('unsupported pose_policy; expected local|global')
        end select
        ! negative values other than the -1. automatic sentinel are invalid
        if( (self%local_ang_bound   < 0. .and. abs(self%local_ang_bound   + 1.) > 1.e-6) .or. &
            (self%local_shift_bound < 0. .and. abs(self%local_shift_bound + 1.) > 1.e-6) )then
            THROW_HARD('local pose bounds must be -1 (automatic) or non-negative')
        endif
        if( self%min_state_frac < 0. .or. self%min_state_frac >= 1. )then
            THROW_HARD('min_state_frac must be in [0,1)')
        endif
        self%l_neigh = .false.
        ! the 3D projection-direction neighbourhood (2D's prob_neigh searches classes, not directions)
        if( str_has_substr(self%refine, 'neigh') .and. trim(self%oritype) /= 'ptcl2D' )then
            if( .not. cline%defined('nspace_sub') ) self%nspace_sub = 500
            if( .not. cline%defined('nspace') )     self%nspace     = 20000
            self%nspace_sub = round2even(real(self%nspace_sub))
            self%nspace     = round2even(real(self%nspace))
            self%l_neigh    = .true.
        endif
        if( self%l_cont_view .and. self%nspace_sub /= self%nspace ) THROW_HARD('cont_view requires nspace_sub = nspace')
        if( .not. cline%defined('trs') )then
            select case(trim(self%refine))
                case('snhc','snhc_smpl','snhc_smpl_many')
                    self%trs = 0.
                case DEFAULT
                    if( trim(self%refine) == 'prob_neigh' .and. trim(self%prob_neigh_mode) == 'snhc' .and. &
                        &trim(self%oritype) /= 'ptcl2D' )then
                        self%trs = 0.
                    else
                        self%trs = MINSHIFT
                    endif
            end select
        endif
        self%trs = abs(self%trs)
        self%l_doshift = .true.
        if( self%trs < 0.1 )then
            self%trs = 0.
            self%l_doshift = .false.
        endif
        if( trim(self%refine) == 'shift' )then
            if( trim(self%prg%to_char()) /= 'refine3D' ) THROW_HARD('refine=shift is a base refine3D diagnostic')
            if( .not. self%l_doshift ) THROW_HARD('refine=shift requires trs > 0')
            if( trim(self%pose_cont) == 'yes' ) THROW_HARD('refine=shift cannot use pose_cont: orientations are fixed')
        endif
        if( self%l_cont_view .and. .not. self%l_doshift ) THROW_HARD('cont_view refines the drawn pose with its shift: trs > 0')
        ! the polar shift map: a positive prior width is the key (the default), under the Euclidean objective, whose
        ! posterior the map draws (an explicit key under cc is refused); a run centres with it when its mode searches
        ! shifts on the polar grid, a probability table or a classic mode (ruling 20), and a workflow's master carries
        ! the key to the stages that do
        self%l_shift_map = self%shift_sigma > 0.01
        if( self%l_shift_map .and. self%cc_objfun /= OBJFUN_EUCLID )then
            if( cline%defined('shift_sigma') ) THROW_HARD('shift_sigma needs objfun=euclid: the map draws the tempered posterior')
            self%l_shift_map = .false.
        endif
        select case(trim(self%refine))
            case('prob', 'prob_neigh', 'snhc', 'snhc_smpl', 'snhc_smpl_many', 'greedy', 'shc', 'neigh',&
                &'greedy_inpl')
                self%l_centring = self%l_shift_map .and. self%l_doshift .and. trim(self%tseries) /= 'yes'
            case DEFAULT
                self%l_centring = .false.
        end select
        ! under the map every refinement is the data's alone (the map's prior enters the first centring's coarse draw and
        ! the insertion's loss): the window search's prior on the increment is off
        if( self%l_centring ) self%l_shift_prior = .false.
        self%l_prob_inpl = trim(self%prob_inpl).eq.'yes'
        if( self%mcpatch.eq.'yes' .and. self%nxpatch*self%nypatch <= 1 ) self%mcpatch = 'no'
        if( self%mcpatch.eq.'no' )then
            self%nxpatch = 0
            self%nypatch = 0
        endif
        if( trim(self%prg%to_char()) == 'model_cavgs_rejection' )then
            select case(trim(self%score_states))
                case('yes','no')
                case DEFAULT
                    THROW_HARD('model_cavgs_rejection score_states must be yes or no')
            end select
            if( trim(self%score_states) == 'yes' )then
                if( trim(self%quality_mode) /= 'apply' ) &
                    THROW_HARD('model_cavgs_rejection score_states=yes requires quality_mode=apply')
                if( cline%defined('quality_model') .or. cline%defined('infile') .or. &
                    cline%defined('quality_context') .or. cline%defined('filetab') .or. cline%defined('fname') ) &
                    THROW_HARD('model_cavgs_rejection score_states=yes scores all built-in models and accepts no model overrides')
                if( trim(self%prune) == 'yes' ) &
                    THROW_HARD('model_cavgs_rejection score_states=yes does not support prune=yes')
            endif
            select case(trim(self%quality_mode))
                case('apply')
                    if( cline%defined('fname') ) &
                        THROW_HARD('quality_mode=apply uses infile for model input; fname is output-only')
                    if( cline%defined('quality_context') ) &
                        THROW_HARD('quality_mode=apply gets quality_context from the selected model: choose it with quality_model=chunk100mics|sieve|pool|nano (or infile=)')
                case('analyze')
                    if( cline%defined('fname') ) &
                        THROW_HARD('quality_mode=analyze uses infile for model input; fname is output-only')
                    if( .not. cline%defined('quality_context') ) &
                        THROW_HARD('quality_mode=analyze requires quality_context for its hard gates')
                case('learn')
                    if( cline%defined('quality_model') ) &
                        THROW_HARD('quality_mode=learn uses ab initio training; quality_model is unsupported')
                    if( cline%defined('infile') ) &
                        THROW_HARD('quality_mode=learn uses ab initio training; infile is unsupported')
                    if( cline%defined('quality_context') ) &
                        THROW_HARD('quality_mode=learn infers quality_context from its training files')
                case('evaluate')
                    if( cline%defined('quality_context') ) &
                        THROW_HARD('quality_mode=evaluate does not accept a quality_context override')
                case('promote')
                    if( cline%defined('quality_model') ) &
                        THROW_HARD('quality_mode=promote requires infile; quality_model is unsupported')
                    if( cline%defined('quality_context') ) &
                        THROW_HARD('quality_mode=promote preserves infile context; quality_context is unsupported')
            end select
            select case(trim(self%quality_context))
                case('chunk','pool','sieve','nano')
                case DEFAULT
                    THROW_HARD('model_cavgs_rejection quality_context must be chunk, pool, sieve or nano')
            end select
        endif
        select case(trim(self%umap))
            case('yes','no')
            case DEFAULT
                THROW_HARD('Unsupported umap='//trim(self%umap)//'; expected yes|no')
        end select
        self%l_umap = trim(self%umap) == 'yes'
        select case(trim(self%mcconvention))
            case('simple','unblur','motioncorr','relion','first','central','cryosparc','cs')
            case DEFAULT
                THROW_HARD('Invalid entry for MCCONVENTION='//trim(self%mcconvention))
        end select
        if( cline%defined('cls_init') )then
            select case(trim(self%cls_init))
                case('ptcl','rand','randcls','prev')
                case DEFAULT
                    THROW_HARD('Unsupported mode of initial class generation CLS_INIT='//trim(self%cls_init))
            end select
        endif
    end subroutine validate_parameter_consistency

end submodule simple_parameters_phases
