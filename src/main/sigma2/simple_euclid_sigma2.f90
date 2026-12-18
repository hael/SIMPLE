!@descr: the abstract data type for sigma2 used when objfun=euclid
module simple_euclid_sigma2
use, intrinsic :: iso_fortran_env, only: int64, real32
use simple_core_module_api
use simple_polarft_calc,      only: polarft_calc, shift_ptcl2ref
use simple_cartft_calc,       only: cartft_calc
use simple_polarft_cont_calc, only: polarft_cont_calc
use simple_fplane_grid,       only: fplane_grid
use simple_parameters,        only: parameters
use simple_syslib,            only: simple_atomic_replace
use simple_sigma2_state,      only: sigma2_state_records_path, sigma2_state_next_generation
use simple_sigma2_state_file, only: sigma2_state_header, sigma2_state_read_header, &
    &sigma2_state_read_global, sigma2_state_write_records, sigma2_state_read_records, SIGMA2_STATE_COMMITTED
implicit none
private

#include "simple_local_flags.inc"

public :: euclid_sigma2, sigma2_commit_iter, sigma2_half

type euclid_sigma2
    private
    class(parameters), pointer             :: p_ptr => null()
    real,              allocatable, public :: sigma2_noise(:,:)          ! the two global spectra (shell, half): column sigma2_half(eo)
    real,              allocatable         :: sigma2_part(:,:)           ! the residual records of this part (matchers only)
    logical,           allocatable         :: has_record(:)              ! the particles of this part with a residual record
    real,              allocatable         :: sigma2_scoring(:,:)        ! anchor/measured log blend of scoring-noise annealing
    integer                                :: fromp
    integer                                :: top
    integer                                :: kfromto(2) = 0
    type(string)                           :: binfname
    logical                                :: exists           = .false.
    integer(int64)                         :: spectra_gen      = 0_int64 ! bumped whenever the spectra change; never reset
    logical                                :: replaces_records = .false. ! started from the open transaction's records (read_pending_records)
    ! the reconstruction-plane grid of the spectra (shell table, resampled inverse spectra), memoised by
    ! prep_fplane_grid for one padded box and lowest shell; dropped whenever the spectra are (re)loaded
    type(fplane_grid), public              :: fplane
  contains
    ! constructor
    procedure, private :: new_pftc
    procedure, private :: new_cart
    generic            :: new => new_pftc, new_cart
    ! utils
    procedure          :: get_kfromto
    procedure          :: set_kfromto
    ! I/O
    procedure          :: start_records
    procedure          :: read_pending_records
    procedure          :: read_global
    procedure          :: anneal_for_scoring
    procedure          :: form_scoring_sigma2
    procedure          :: set_cart_sigma2
    procedure          :: prep_fplane_grid
    procedure, private :: calc_sigma2_pftc
    procedure, private :: calc_sigma2_cart
    procedure, private :: calc_sigma2_cart_residual
    procedure, private :: calc_sigma2_view
    generic            :: calc_sigma2 => calc_sigma2_pftc, calc_sigma2_cart, calc_sigma2_cart_residual, calc_sigma2_view
    procedure          :: residual_pose
    procedure          :: take_residual
    procedure, private :: check_record
    procedure          :: get_sigma2_part
    procedure          :: write_sigma2
    ! destructor
    procedure          :: kill
end type euclid_sigma2

contains

    pure integer function sigma2_commit_iter( matcher_iter, matcher_completed ) result( commit_iter )
        integer, intent(in) :: matcher_iter
        logical, intent(in) :: matcher_completed
        commit_iter = matcher_iter
        if( matcher_completed ) commit_iter = commit_iter + 1
    end function sigma2_commit_iter

    ! The column of a particle's half (eo 0 even, 1 odd) in the two global spectra; any other
    ! assignment is refused, as the reduction refuses it
    integer function sigma2_half( eo ) result( half )
        integer, intent(in) :: eo
        if( eo < 0 .or. eo > 1 ) THROW_HARD('particle without an even/odd assignment (eo='//int2str(eo)//') has no sigma2 spectrum')
        half = eo + 1
    end function sigma2_half

    ! Polar pass: the noise table is shared with the polar calculator.
    subroutine new_pftc( self, params, pftc, binfname, box )
        class(euclid_sigma2), target, intent(inout) :: self
        class(parameters),    target, intent(in)    :: params
        class(polarft_calc),          intent(inout) :: pftc
        class(string),                intent(in)    :: binfname
        integer,                      intent(in)    :: box
        call self%new_cart(params, binfname, box)
        call pftc%assign_sigma2_noise(self%sigma2_noise, self%spectra_gen)
    end subroutine new_pftc

    ! The two global spectra of a pass: a Cartesian pass, which constructs no polar calculator,
    ! uses them alone; the polar constructor shares them with the calculator.
    subroutine new_cart( self, params, binfname, box )
        class(euclid_sigma2), target, intent(inout) :: self
        class(parameters),    target, intent(in)    :: params
        class(string),                intent(in)    :: binfname
        integer,                      intent(in)    :: box

        call self%kill
        self%p_ptr => params
        self%kfromto = [1, fdim(box)-1]
        allocate(self%sigma2_noise(self%kfromto(1):self%kfromto(2),2), source=0.)
        self%spectra_gen = self%spectra_gen + 1_int64
        self%binfname = binfname
        self%fromp = self%p_ptr%fromp
        self%top = self%p_ptr%top
        self%exists = .true.
    end subroutine new_cart

    pure function get_kfromto( self )result( kfromto )
        class(euclid_sigma2), intent(in) :: self
        integer :: kfromto(2)
        kfromto = self%kfromto
    end function get_kfromto

    !  Set the reconstruction/alignment band. Used by workflows (e.g. flex_pca)
    !  that reconstruct at a cropped box without loaded sigma2 spectra, so the
    !  reconstruction backend uses the correct box_crop spectral range.
    subroutine set_kfromto( self, kfromto )
        class(euclid_sigma2), intent(inout) :: self
        integer,              intent(in)    :: kfromto(2)
        self%kfromto = kfromto
    end subroutine set_kfromto

    ! I/O

    ! An empty record set for this part's rows (shells kfromto, rows fromp:top): a matcher stores the residual
    ! of each particle it updates (calc_sigma2) and writes those records (write_sigma2)
    subroutine start_records( self )
        class(euclid_sigma2), intent(inout) :: self
        if( allocated(self%sigma2_part) ) deallocate(self%sigma2_part)
        if( allocated(self%has_record)  ) deallocate(self%has_record)
        allocate(self%sigma2_part(self%kfromto(1):self%kfromto(2),self%fromp:self%top), source=0.)
        allocate(self%has_record(self%fromp:self%top), source=.false.)
    end subroutine start_records

    ! The records an earlier pass of the open transaction wrote for this part (the discrete pass the continuous
    ! follow-up starts from), so a particle the later pass leaves untouched keeps the residual of its current pose
    subroutine read_pending_records( self )
        class(euclid_sigma2), intent(inout) :: self
        real(real32), allocatable :: records(:,:)
        integer,      allocatable :: rows(:)
        type(string)          :: records_path
        integer(int64)        :: next_gen, generation, layout_digest
        integer               :: kfrom, kto, fromp, top, status, i
        character(len=STDLEN) :: message
        if( .not. allocated(self%sigma2_part) ) THROW_HARD('particle sigma2 storage is not allocated')
        call sigma2_state_next_generation(self%binfname%to_char(), next_gen, status, message)
        if( status /= 0 ) THROW_HARD(trim(message))
        records_path = sigma2_state_records_path(self%binfname%to_char(), next_gen, self%p_ptr%part, self%p_ptr%numlen)
        call sigma2_state_read_records(records_path%to_char(), generation, layout_digest, kfrom, kto, fromp, top, &
            &rows, records, status, message)
        if( status /= 0 ) THROW_HARD('no sigma2 records of the open transaction for this part: '//trim(message))
        if( generation /= next_gen ) THROW_HARD('pending sigma2 records belong to another transaction')
        if( fromp /= self%fromp .or. top /= self%top ) THROW_HARD('pending sigma2 records are of another part')
        if( kfrom /= self%p_ptr%kfromto(1) .or. kto /= self%p_ptr%kfromto(2) ) THROW_HARD('pending sigma2 records have another band')
        do i = 1, size(rows)
            self%sigma2_part(kfrom:kto,rows(i)) = real(records(:,i))
            self%has_record(rows(i))            = .true.
        enddo
        self%replaces_records = .true.
        call records_path%kill
    end subroutine read_pending_records

    ! The two global spectra of the committed state, one per half
    subroutine read_global( self )
        class(euclid_sigma2), intent(inout) :: self
        real(real32), allocatable :: spectra(:,:)
        integer               :: status
        character(len=STDLEN) :: message
        if( .not.associated(self%p_ptr) )then
            THROW_HARD('euclid_sigma2: params pointer is not set')
        endif
        call sigma2_state_read_global(self%binfname%to_char(), spectra, status, message)
        if( status /= 0 ) THROW_HARD(trim(message))
        if( size(spectra,1) /= self%kfromto(2)-self%kfromto(1)+1 ) &
            &THROW_HARD('canonical global sigma2 has incompatible shell bounds')
        self%sigma2_noise(:,:) = real(spectra)
        self%spectra_gen = self%spectra_gen + 1_int64
        deallocate(spectra)
        call self%fplane%kill
    end subroutine read_global

    ! Attach the scoring spectra of weight (form_scoring_sigma2) to the polar calculator.
    subroutine anneal_for_scoring( self, pftc, weight )
        class(euclid_sigma2), target, intent(inout) :: self
        class(polarft_calc),          intent(inout) :: pftc
        real,                         intent(in)    :: weight
        call self%form_scoring_sigma2(weight)
        self%spectra_gen = self%spectra_gen + 1_int64
        if( allocated(self%sigma2_scoring) )then
            call pftc%assign_sigma2_noise(self%sigma2_scoring, self%spectra_gen)
        else
            call pftc%assign_sigma2_noise(self%sigma2_noise, self%spectra_gen)
        endif
    end subroutine anneal_for_scoring

    ! The anchor/measured log blend of scoring; none at weight 1 (measured). Reconstruction and residuals retain
    ! measured spectra. A weight in [-1,0) blends the flat ceiling of the anchor over the matching band (-1) into the anchor (0).
    subroutine form_scoring_sigma2( self, weight )
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use simple_sigma2_anchor,          only: read_sigma2_anchor, blend_sigma2, sigma2_flat_ceiling
        class(euclid_sigma2), intent(inout) :: self
        real,                 intent(in)    :: weight
        real(real32), allocatable :: spectra(:,:), flat(:,:)
        integer               :: status, band(2)
        character(len=STDLEN) :: message
        if( .not. associated(self%p_ptr) ) THROW_HARD('sigma2 scoring needs an initialized noise model')
        if( .not. ieee_is_finite(weight) ) THROW_HARD('sigma2 scoring weight must be finite')
        if( weight < -1. .or. weight > 1. ) THROW_HARD('sigma2 scoring weight must be in [-1,1]')
        if( self%p_ptr%oritype /= 'ptcl2D' .and. self%p_ptr%oritype /= 'ptcl3D' ) &
            &THROW_HARD('sigma2_anneal requires particle matching')
        if( allocated(self%sigma2_scoring) ) deallocate(self%sigma2_scoring)
        if( weight == 1. ) return
        call read_sigma2_anchor(self%binfname%to_char(), spectra, status, message)
        if( status /= 0 ) THROW_HARD(trim(message))
        if( size(spectra,1) /= self%kfromto(2)-self%kfromto(1)+1 ) &
            &THROW_HARD('sigma2 anchor has incompatible shell bounds')
        allocate(self%sigma2_scoring(self%kfromto(1):self%kfromto(2),2))
        if( weight < 0. )then
            band = self%p_ptr%kfromto
            if( band(1) < self%kfromto(1) .or. band(2) > self%kfromto(2) .or. band(2) < band(1) ) &
                &THROW_HARD('matching band outside the sigma2 anchor; form_scoring_sigma2')
            band = band + lbound(spectra,1) - self%kfromto(1)
            allocate(flat, mold=spectra)
            call sigma2_flat_ceiling(spectra(band(1):band(2),:), flat, status)
            if( status /= 0 ) THROW_HARD('invalid flat sigma2 ceiling')
            call blend_sigma2(flat, spectra, 1.+weight, self%sigma2_scoring, status)
        else
            call blend_sigma2(spectra, self%sigma2_noise, weight, self%sigma2_scoring, status)
        endif
        if( status /= 0 ) THROW_HARD('invalid sigma2 scoring blend')
    end subroutine form_scoring_sigma2

    ! A Cartesian batch's spectra: the scoring blend while annealing, otherwise the measured spectra.
    subroutine set_cart_sigma2( self, cftc )
        class(euclid_sigma2), intent(in)    :: self
        class(cartft_calc),   intent(inout) :: cftc
        if( allocated(self%sigma2_scoring) )then
            call cftc%set_sigma2(lbound(self%sigma2_scoring,1), self%sigma2_scoring)
        else
            if( .not. allocated(self%sigma2_noise) ) THROW_HARD('a Euclidean Cartesian batch requires sigma2')
            call cftc%set_sigma2(lbound(self%sigma2_noise,1), self%sigma2_noise)
        endif
    end subroutine set_cart_sigma2

    ! The reconstruction-plane grid of a padded box box_croppd with the two spectra attached from shell
    ! kfrom (fplane): built once and kept while the box, the shell and the spectra stay the same
    subroutine prep_fplane_grid( self, box_croppd, kfrom )
        class(euclid_sigma2), intent(inout) :: self
        integer,              intent(in)    :: box_croppd, kfrom
        if( .not. allocated(self%sigma2_noise) ) THROW_HARD('euclid_sigma2 holds no spectra; prep_fplane_grid')
        if( self%fplane%matches(box_croppd, kfrom) ) return
        call self%fplane%new(box_croppd)
        call self%fplane%set_sigma2(lbound(self%sigma2_noise,1), self%sigma2_noise, kfrom)
    end subroutine prep_fplane_grid

    !  Calculates and updates sigma2 within search resolution range
    ! The sigma2 contribution of particle iptcl at its assigned polar orientation o; with eulspace (refkind 'proj', the
    ! directions o's proj indexes) o's in-plane angle is read about its direction, since at a pole e3 sits in e1.
    ! o's shift is the search's increment as stored (the particle frame); gen_sigma_contrib takes the shift of the
    ! reference at the evaluated rotation (shift_ptcl2ref)
    subroutine calc_sigma2_pftc( self, pftc, iptcl, o, refkind, eulspace )
        use simple_ori_utils, only: euler_about_cell
        class(euclid_sigma2),  intent(inout) :: self
        class(polarft_calc),   intent(inout) :: pftc
        integer,               intent(in)    :: iptcl
        class(ori),            intent(in)    :: o
        character(len=*),      intent(in)    :: refkind ! 'proj' or 'class'
        class(oris), optional, intent(in)    :: eulspace
        integer :: iref, irot, kfromto(2)
        real    :: shvec(2)
        if( .not.associated(self%p_ptr) )then
            THROW_HARD('euclid_sigma2: params pointer is not set')
        endif
        if ( o%isstatezero() ) return
        call self%check_record(iptcl)
        kfromto = self%p_ptr%kfromto
        if( present(eulspace) )then
            call self%residual_pose(pftc, o, refkind, iref, irot, shvec, eulspace)
        else
            call self%residual_pose(pftc, o, refkind, iref, irot, shvec)
        endif
        ! the residual goes straight into the particle's record over the pass's band
        call pftc%gen_sigma_contrib(iref, iptcl, shvec, irot, self%sigma2_part(kfromto(1):kfromto(2),iptcl))
        self%has_record(iptcl) = .true.
    end subroutine calc_sigma2_pftc

    ! The pose a polar residual is taken at for orientation o: the calculator's reference, the grid rotation and the
    ! reference's shift at that rotation (calc_sigma2's reading of o, refkind and eulspace)
    subroutine residual_pose( self, pftc, o, refkind, iref, irot, shvec, eulspace )
        use simple_ori_utils, only: euler_about_cell
        class(euclid_sigma2),  intent(in)  :: self
        class(polarft_calc),   intent(in)  :: pftc
        class(ori),            intent(in)  :: o
        character(len=*),      intent(in)  :: refkind
        integer,               intent(out) :: iref, irot
        real,                  intent(out) :: shvec(2)
        class(oris), optional, intent(in)  :: eulspace
        real :: euls(3)
        iref = nint(o%get(trim(refkind)))
        euls = o%get_euler()
        if( present(eulspace) ) euls = euler_about_cell(euls, eulspace%get_euler(iref))
        if( trim(refkind) == 'proj' .and. self%p_ptr%nstates > 1 )then
            iref = (o%get_state() - 1) * self%p_ptr%nspace + iref
        endif
        irot  = pftc%get_roind(360. - euls(3))
        ! the stored shift as the shift of the reference at the evaluated rotation, the evaluators' frame
        shvec = shift_ptcl2ref(o%get_2Dshift(), pftc%get_rot(irot))
    end subroutine residual_pose

    ! particle iptcl's residual over the pass's band, computed elsewhere at its committed pose, into its record
    subroutine take_residual( self, iptcl, contrib )
        class(euclid_sigma2), intent(inout) :: self
        integer,              intent(in)    :: iptcl
        real,                 intent(in)    :: contrib(self%p_ptr%kfromto(1):self%p_ptr%kfromto(2))
        call self%check_record(iptcl)
        self%sigma2_part(self%p_ptr%kfromto(1):self%p_ptr%kfromto(2),iptcl) = contrib
        self%has_record(iptcl) = .true.
    end subroutine take_residual

    ! The sigma2 contribution of particle iptcl at the point x = (shift in the reference frame, rotation index, tilts)
    ! of a valid view solve (cont_view) on the B-spline section of its reference (state, the particle's half, rotation rref)
    subroutine calc_sigma2_view( self, pcont, iptcl, state, iseven, rref, x )
        class(euclid_sigma2),     intent(inout) :: self
        class(polarft_cont_calc), intent(inout) :: pcont
        integer,                  intent(in)    :: iptcl, state
        logical,                  intent(in)    :: iseven
        real(dp),                 intent(in)    :: rref(3,3), x(5)
        if( .not.associated(self%p_ptr) )then
            THROW_HARD('euclid_sigma2: params pointer is not set')
        endif
        call self%check_record(iptcl)
        call pcont%sigma_contrib(iptcl, state, iseven, rref, x, self%sigma2_part(self%p_ptr%kfromto(1):self%p_ptr%kfromto(2),iptcl))
        self%has_record(iptcl) = .true.
    end subroutine calc_sigma2_view

    ! The sigma2 contribution of particle iptcl at the committed Cartesian pose, from particle
    ! slot islot of the Cartesian calculator (prepared for objfun=euclid; sigma2 belongs to the
    ! Euclidean objective only, C5): the mean squared residual over two per sample per shell
    ! of the slot's shell range (cartft_calc%sigma_contribution). rotmat and shift (cropped
    ! pixels, the model shift relative to the slot's observation) are the committed pose;
    ! state and iseven select the reference. THROW_HARD when the slot's shell range is not the
    ! pass's band.
    subroutine calc_sigma2_cart( self, cftc, islot, iptcl, state, iseven, rotmat, shift )
        class(euclid_sigma2), intent(inout) :: self
        class(cartft_calc),   intent(in)    :: cftc
        integer,              intent(in)    :: islot, iptcl, state
        logical,              intent(in)    :: iseven
        real(dp),             intent(in)    :: rotmat(3,3), shift(2)
        real, allocatable :: sigma_contrib(:)
        if( .not.associated(self%p_ptr) )then
            THROW_HARD('euclid_sigma2: params pointer is not set')
        endif
        if( .not. cftc%ptcl_is_valid(islot) ) return
        ! residual only: the diagnostic outputs of sigma_contribution are test instruments
        call cftc%sigma_contribution(state, iseven, islot, rotmat, shift, sigma_contrib)
        if( lbound(sigma_contrib,1) /= self%p_ptr%kfromto(1) .or. ubound(sigma_contrib,1) /= self%p_ptr%kfromto(2) ) &
            &THROW_HARD('Cartesian sigma contribution does not span the band of the pass')
        call self%check_record(iptcl)
        self%sigma2_part(self%p_ptr%kfromto(1):self%p_ptr%kfromto(2),iptcl) = sigma_contrib
        self%has_record(iptcl) = .true.
    end subroutine calc_sigma2_cart

    ! calc_sigma2_cart from the shell residual of the evaluation that chose the committed pose
    ! (cartft_pose_opt%get_shell_residual), without a pass of its own
    subroutine calc_sigma2_cart_residual( self, cftc, islot, iptcl, shell_residual )
        class(euclid_sigma2), intent(inout) :: self
        class(cartft_calc),   intent(in)    :: cftc
        integer,              intent(in)    :: islot, iptcl
        real(dp),             intent(in)    :: shell_residual(:)
        real, allocatable :: sigma_contrib(:)
        if( .not.associated(self%p_ptr) )then
            THROW_HARD('euclid_sigma2: params pointer is not set')
        endif
        if( .not. cftc%ptcl_is_valid(islot) ) return
        call cftc%sigma_from_shell_residual(islot, shell_residual, sigma_contrib)
        if( lbound(sigma_contrib,1) /= self%p_ptr%kfromto(1) .or. ubound(sigma_contrib,1) /= self%p_ptr%kfromto(2) ) &
            &THROW_HARD('Cartesian sigma contribution does not span the band of the pass')
        call self%check_record(iptcl)
        self%sigma2_part(self%p_ptr%kfromto(1):self%p_ptr%kfromto(2),iptcl) = sigma_contrib
        self%has_record(iptcl) = .true.
    end subroutine calc_sigma2_cart_residual

    ! The particle's sigma2 contribution of this part over the pass's band (as calc_sigma2 stored it).
    function get_sigma2_part( self, iptcl ) result( sigma2 )
        class(euclid_sigma2), intent(in) :: self
        integer,              intent(in) :: iptcl
        real, allocatable :: sigma2(:)
        if( .not. allocated(self%sigma2_part) ) THROW_HARD('particle sigma2 storage is not allocated')
        if( iptcl < lbound(self%sigma2_part,2) .or. iptcl > ubound(self%sigma2_part,2) ) &
            &THROW_HARD('particle index is outside sigma2 storage')
        sigma2 = self%sigma2_part(self%p_ptr%kfromto(1):self%p_ptr%kfromto(2),iptcl)
    end function get_sigma2_part

    ! A residual can be stored for particle iptcl: the records are started and the row is this part's.
    subroutine check_record( self, iptcl )
        class(euclid_sigma2), intent(in) :: self
        integer,              intent(in) :: iptcl
        if( .not. allocated(self%sigma2_part) ) THROW_HARD('particle sigma2 storage is not allocated')
        if( iptcl < lbound(self%sigma2_part,2) .or. iptcl > ubound(self%sigma2_part,2) ) &
            &THROW_HARD('particle index is outside sigma2 storage')
    end subroutine check_record

    ! This part's records for the next generation: the residuals of the particles the pass updated, over its band
    subroutine write_sigma2( self )
        class(euclid_sigma2), intent(inout) :: self
        real(real32), allocatable :: records(:,:)
        integer,      allocatable :: rows(:)
        type(sigma2_state_header) :: header
        type(string)              :: records_path, staged_path
        integer                   :: status, i, kfromto(2)
        character(len=STDLEN)     :: message
        if( .not. allocated(self%has_record) ) THROW_HARD('particle sigma2 storage is not allocated')
        ! the records carry the identity of the committed store and the generation the master's
        ! commit will make, so nothing of another transaction can be merged into it
        call sigma2_state_read_header(self%binfname%to_char(), header, status, message)
        if( status /= 0 ) THROW_HARD(trim(message))
        if( header%state /= SIGMA2_STATE_COMMITTED ) THROW_HARD('canonical sigma2 update source is not committed')
        header%generation = header%generation + 1_int64
        kfromto = self%p_ptr%kfromto
        rows    = pack([(i, i=self%fromp,self%top)], self%has_record)
        allocate(records(kfromto(1):kfromto(2),size(rows)))
        do i = 1, size(rows)
            records(:,i) = real(self%sigma2_part(kfromto(1):kfromto(2),rows(i)), real32)
        enddo
        records_path = sigma2_state_records_path(self%binfname%to_char(), header%generation, self%p_ptr%part, &
            &self%p_ptr%numlen)
        if( self%replaces_records )then
            ! the records this pass started from stay until their successor is complete
            staged_path = records_path%to_char()//'.tmp'
            call del_file(staged_path)
            call sigma2_state_write_records(staged_path%to_char(), header%generation, header%layout_digest, &
                &kfromto(1), kfromto(2), self%fromp, self%top, rows, records, status, message)
            if( status /= 0 ) THROW_HARD(trim(message))
            call simple_atomic_replace(staged_path, records_path, status)
            if( status /= 0 ) THROW_HARD('cannot replace the pending sigma2 records')
            call staged_path%kill
        else
            call sigma2_state_write_records(records_path%to_char(), header%generation, header%layout_digest, &
                &kfromto(1), kfromto(2), self%fromp, self%top, rows, records, status, message)
            if( status /= 0 ) THROW_HARD(trim(message))
        endif
        call records_path%kill
    end subroutine write_sigma2

    ! Destructor

    subroutine kill( self )
        class(euclid_sigma2), intent(inout) :: self
        if( self%exists )then
            if(allocated(self%sigma2_noise))  deallocate(self%sigma2_noise)
            if( allocated(self%sigma2_part) ) deallocate(self%sigma2_part)
            if( allocated(self%has_record) ) deallocate(self%has_record)
            if( allocated(self%sigma2_scoring) ) deallocate(self%sigma2_scoring)
            self%kfromto     = 0
            self%fromp       = -1
            self%top         = -1
            self%exists      = .false.
        endif
        call self%fplane%kill
        ! a calculator still pointing at the freed spectra then stops at its next Euclidean score
        self%spectra_gen    = self%spectra_gen + 1_int64
        self%replaces_records = .false.
        self%p_ptr => null()
    end subroutine kill

end module simple_euclid_sigma2
