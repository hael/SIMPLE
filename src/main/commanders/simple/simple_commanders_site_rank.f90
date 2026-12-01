!@descr: the FLEX tree's site ranking stage: a node fit's latent-tail starts ranked by site_ranker's image-space EM in one site mask
module simple_commanders_site_rank
use simple_commanders_api, only: builder, cmdline, commander_base, parameters, simple_end, image, string, file_exists, &
    &find_ldim_nptcls, get_fpath, int2str_pad, maxnloc, logfhandle, MRC_EXT
use simple_error,          only: simple_exception
implicit none

public :: commander_site_rank
private
#include "simple_local_flags.inc"

type, extends(commander_base) :: commander_site_rank
  contains
    procedure :: execute => exec_site_rank
end type commander_site_rank

contains

    !> the node's particles (projfile) inside the site mask (pcg_mskfile), started from the tails of the fit's latent
    !! (infile = its flex_pca_coordinates.txt) -> site_seeds.txt, site_poles.txt and site_pole_rule.txt in the cwd
    subroutine exec_site_rank( self, cline )
        use simple_site_rank,                 only: site_ranker
        use simple_eo_partition,              only: ensure_field_halves
        use simple_sp_project,                only: sp_project
        use simple_string_utils,              only: int2str
        use simple_flex_tree_project_gateway, only: read_flex_coords
        class(commander_site_rank), intent(inout) :: self
        class(cmdline),             intent(inout) :: cline
        type(parameters)     :: params
        type(builder)        :: build
        type(sp_project)     :: spproj
        type(site_ranker)    :: site
        real,    allocatable :: z(:,:), zq(:,:)
        integer, allocatable :: pinds(:)
        real    :: smpd
        integer :: box, nrows, k, dirs(2)
        if( .not. cline%defined('mkdir') ) call cline%set('mkdir', 'yes')
        if( .not. cline%defined('lp')    ) call cline%set('lp',    10.)
        call cline%set('hp',      40.)
        call cline%set('oritype', 'ptcl3D')
        call cline%set('objfun',  'cc')
        if( .not. cline%defined('infile')      ) THROW_HARD('site_rank needs infile (the fit''s flex_pca_coordinates.txt)')
        if( .not. cline%defined('pcg_mskfile') ) THROW_HARD('site_rank needs pcg_mskfile (the site mask)')
        if( .not. cline%defined('box_crop') )then
            call spproj%read_segment('stk', cline%get_carg('projfile'))
            box  = spproj%get_box()
            smpd = spproj%get_smpd()
            call spproj%kill
            call cline%set('box_crop', min(box, max(26, 2*ceiling(real(box)*smpd/cline%get_rarg('lp')))))
        endif
        call build%init_params_and_build_general_tbox(cline, params, do3d=.false.)
        call ensure_field_halves(build%spproj, params%oritype, params%projfile)
        nrows = build%spproj_field%get_noris()
        call site%new(params, build, em_lim=15.)
        ! z(row,:) = the fit's latent at the site's two directions, zero where the fit holds no coordinate for the row
        call read_flex_coords(params%infile%to_char(), pinds, zq)
        if( size(zq,2) < 2 ) THROW_HARD('site_rank: the fit has '//int2str(size(zq,2))//' latent directions')
        dirs = site_dirs(params, zq)
        allocate(z(nrows,2), source=0.)
        do k = 1, size(pinds)
            if( pinds(k) >= 1 .and. pinds(k) <= nrows ) z(pinds(k),:) = zq(k,dirs)
        end do
        call site%rank(params, nrows, z, dirs)
        call site%kill
        call build%kill_general_tbox
        call simple_end('**** SIMPLE_SITE_RANK NORMAL STOP ****')
    end subroutine exec_site_rank

    ! the two latent directions that change the site most: var(z_k) * |site mask * basis_k|^2, on the fit's basis box
    function site_dirs( params, zq ) result( dirs )
        type(parameters), intent(in) :: params
        real,             intent(in) :: zq(:,:)
        integer           :: dirs(2)
        type(image)       :: img
        type(string)      :: fname
        real, allocatable :: m(:,:,:), score(:)
        real    :: smpd_b
        integer :: ldim(3), nimgs, k
        allocate(score(size(zq,2)))
        do k = 1, size(zq,2)
            fname = get_fpath(params%infile)//'flex_pca_fullset_pc'//int2str_pad(k, 3)//MRC_EXT
            if( .not. file_exists(fname) ) THROW_HARD('site_rank: no basis map '//fname%to_char())
            call find_ldim_nptcls(fname, ldim, nimgs)
            smpd_b = params%smpd * real(params%box) / real(ldim(1))
            if( k == 1 )then
                call img%read_and_crop(params%pcg_mskfile, params%smpd, ldim(1), smpd_b)
                m = min(max(img%get_rmat(), 0.), 1.)
            endif
            call img%new(ldim, smpd_b)
            call img%read(fname)
            score(k) = sum((zq(:,k) - sum(zq(:,k)) / real(size(zq,1)))**2) * sum((m * img%get_rmat())**2)
        end do
        call img%kill
        dirs = maxnloc(score, 2)
        dirs = [minval(dirs), maxval(dirs)]
        write(logfhandle,'(A,I0,A,I0)') '>>> SITE_RANK latent directions ', dirs(1), ' and ', dirs(2)
    end function site_dirs

end module simple_commanders_site_rank
