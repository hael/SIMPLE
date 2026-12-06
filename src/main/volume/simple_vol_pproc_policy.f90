!@descr: per-state mask artifact compatibility check shared by volume assembly, postprocess and the solve3D final rec
module simple_vol_pproc_policy
use simple_core_module_api
implicit none

private
#include "simple_local_flags.inc"

public :: state_envelope_fname, state_mask_is_compatible

contains

    function state_envelope_fname( kind, state ) result(fname)
        use simple_defs_automask, only: ORDER_ENVMASK_FBODY
        character(len=*), intent(in) :: kind
        integer,          intent(in) :: state
        type(string) :: fname
        select case(kind)
        case('nu')
            fname = NU_ENVMASK_FBODY//int2str_pad(state,2)//MRC_EXT
        case('order')
            fname = ORDER_ENVMASK_FBODY//int2str_pad(state,2)//MRC_EXT
        case('density')
            fname = AUTOMASK_FBODY//int2str_pad(state,2)//MRC_EXT
        case default
            THROW_HARD('no state envelope for support kind '//trim(kind))
        end select
    end function state_envelope_fname

    subroutine state_mask_is_compatible( mskfile_state, box, smpd, exists, compatible )
        class(string), intent(in)  :: mskfile_state
        integer,       intent(in)  :: box
        real,          intent(in)  :: smpd
        logical,       intent(out) :: exists
        logical,       intent(out) :: compatible
        real    :: smpd_mask
        integer :: ldim_mask(3), nptcls_mask
        exists      = file_exists(mskfile_state)
        compatible  = .false.
        if( .not. exists ) return
        call find_ldim_nptcls(mskfile_state, ldim_mask, nptcls_mask)
        smpd_mask  = find_img_smpd(mskfile_state)
        compatible = all(ldim_mask == box) .and.  abs(smpd_mask - smpd) <= 1.e-6
    end subroutine state_mask_is_compatible

end module simple_vol_pproc_policy
