!@descr: a pass's particles on the GPU: their preparation, the observations kept for the insertion, and the insertion of a half set
! One object a pass, made by the pass's GPU object or by a reconstruction of its own. A batch's raw images go up
! once; the polar transforms stay in holders for the batch in hand, the observations for the pass's insertion
! while the device's share has room. The insertion takes kept observations where they are and prepares the others
! again from their images.
module simple_matcher_gpu_ptcls
use, intrinsic :: iso_fortran_env,    only: int64
use simple_defs,                      only: PI, COSMSKHALFWIDTH, MAXIMGBATCHSZ
use simple_error,                     only: simple_exception
use simple_builder,                   only: builder
use simple_ctf,                       only: ctf
use simple_gpu_array_device,          only: gpu_array
use simple_allocation_record,         only: allocation_record
use simple_compute_route,             only: compute_route
use simple_defs,                      only: logfhandle
use simple_gpu_budget,                only: gpu_budget, gpu_share_count
use simple_gpu_open,                  only: open_gpu_route
use simple_gpu_traffic,               only: gpu_traffic
use simple_image,                     only: image
use simple_matcher_2Dprep,            only: ptcl_on_disk
use simple_matcher_ptcl_io,           only: ptcl_read_session
use simple_parameters,                only: parameters
use simple_ptcl_prep_device,          only: ptcl_prep_device, ptcl_prep_setup, PREP_NSCALARS, PREP_SC_SHX, PREP_SC_SHY, PREP_SC_WL,&
    &PREP_SC_CS, PREP_SC_DFSUM, PREP_SC_DFDIFF, PREP_SC_ANGAST, PREP_SC_PHSHIFT, PREP_SC_AMP, PREP_SC_CTF, PREP_SC_MSK,&
    &PREP_SC_NOISE, PREP_CTF_NONE, PREP_CTF_SIGN, PREP_CTF_ABS
use simple_ptcl_prep_device_factory,  only: make_ptcl_prep_device
use simple_rec_insert_device,         only: rec_insert_device, rec_insert_setup
use simple_rec_insert_device_factory, only: make_rec_insert_device
use simple_reconstructor,             only: reconstructor
use simple_type_defs,                 only: ctfparams, ctfvars, CTFFLAG_NO, CTFFLAG_YES
implicit none

public :: gpu_ptcl_flow
private
#include "simple_local_flags.inc"

! a shift of the alignment image below this (cropped pixels, either axis) is not applied, as the host's chain
real, parameter :: PREP_SHIFT_THRESHOLD = 0.001

! a batch's observations on the device
type :: kept_obs
    class(gpu_array), allocatable :: obs
end type kept_obs

type :: gpu_ptcl_flow
    private
    type(gpu_budget),         pointer     :: budget  => null() ! the pass's
    type(gpu_traffic),        pointer     :: traffic => null() ! the pass's
    type(gpu_budget),         allocatable :: own_budget        ! of a reconstruction outside a matcher pass
    type(gpu_traffic),        allocatable :: own_traffic
    class(ptcl_prep_device),  allocatable :: prep
    class(rec_insert_device), allocatable :: insert
    class(gpu_array),         allocatable :: pft, ctf          ! the batch in hand
    type(kept_obs),           allocatable :: kept(:)           ! the pass's batches whose observations stay
    integer,                  allocatable :: kept_batch(:)     ! by particle: its batch in kept (0: none)
    integer,                  allocatable :: kept_slot(:)      ! by particle: its place in that batch, from 1
    integer(int64)                        :: kept_bytes = 0_int64
    integer                               :: nkept = 0, nrefused = 0
    integer                               :: box = 0, box_crop = 0, pftsz = 0, nk = 0, kfrom = 0, nheld = 0
    logical                               :: exists = .false., loaded = .false.
    logical                               :: l_keep = .false.  ! the pass inserts: a batch's observations are kept
  contains
    procedure          :: new
    procedure          :: new_alone
    procedure          :: load
    procedure          :: keep_obs
    procedure          :: keeps
    procedure          :: held_bytes
    procedure          :: prepare_batch
    procedure          :: batch_in_hand
    procedure          :: insert_half
    procedure          :: drop_obs
    procedure          :: kept_count
    procedure          :: write_bench
    procedure          :: kill
    procedure, private :: numbers
    procedure, private :: raw_batch
end type gpu_ptcl_flow

contains

    ! the two devices within budget's share, counting on traffic; status 0, or message says why not
    subroutine new( self, budget, traffic, status, message )
        class(gpu_ptcl_flow),           intent(inout) :: self
        type(gpu_budget),  target,      intent(inout) :: budget
        type(gpu_traffic), target,      intent(inout) :: traffic
        integer,                        intent(out)   :: status
        character(len=:),  allocatable, intent(out)   :: message
        call self%kill
        self%budget  => budget
        self%traffic => traffic
        call make_ptcl_prep_device(budget, traffic, self%prep, status, message)
        if( status == 0 ) call make_rec_insert_device(budget, traffic, self%insert, status, message)
        if( status /= 0 )then
            call self%kill
            return
        endif
        self%exists = .true.
    end subroutine new

    ! The flow of a reconstruction outside a matcher pass, with a budget and traffic of its own: where the key asks
    ! for the GPU (a planned part on a CPU lane never does) and the node has one, the devices are made and loaded
    ! for observations alone. status 0: ready; otherwise nothing is held and message says why (empty: the key did
    ! not ask). A key that requires the GPU stops where it cannot be had
    subroutine new_alone( self, params, build, status, message )
        class(gpu_ptcl_flow), target,      intent(inout) :: self
        class(parameters),                 intent(in)    :: params
        class(builder),                    intent(in)    :: build
        integer,                           intent(out)   :: status
        character(len=:),     allocatable, intent(out)   :: message
        type(allocation_record) :: alloc
        type(compute_route)     :: route
        character(len=:), allocatable :: key
        real           :: ring(2,4,1)
        integer(int64) :: cache_cap
        integer        :: alloc_status, nshare
        call self%kill
        status  = 1
        message = ''
        if( trim(params%oritype) /= 'ptcl3D' ) return
        key          = trim(params%mlx)
        nshare       = gpu_share_count(params%nparts, params%ncunits)
        cache_cap    = -1_int64
        alloc_status = 1
        if( params%l_distr_worker ) call alloc%read_part(alloc_status)
        ! a planned part takes the key as the pass does (yes stops where the GPU cannot be had); a CPU lane none
        if( alloc_status == 0 )then
            if( .not. alloc%is_gpu() ) key = 'no'
            nshare    = gpu_share_count(params%nparts, alloc%gpu_lanes())
            cache_cap = alloc%cache_bytes()
        endif
        if( key == 'no' ) return
        allocate(self%own_budget, self%own_traffic)
        call self%own_traffic%new
        call open_gpu_route(key, .true., nshare, route, self%own_budget, self%own_traffic, cache_cap=cache_cap)
        if( route%refused() ) THROW_HARD(route%why())
        if( .not. route%on_gpu() )then
            message = route%describe()
            call self%kill
            return
        endif
        call make_ptcl_prep_device(self%own_budget, self%own_traffic, self%prep, status, message)
        if( status == 0 ) call make_rec_insert_device(self%own_budget, self%own_traffic, self%insert, status, message)
        if( status == 0 )then
            self%budget  => self%own_budget
            self%traffic => self%own_traffic
            self%exists  = .true.
            ! no rings are read: one shell of four angles
            ring = reshape([0., -2., 2., 0., 0., 2., -2., 0.], [2,4,1])
            call self%load(params, build, 2, ring, status, message)
        endif
        if( status /= 0 )then
            if( route%required() ) THROW_HARD('the particles'' devices refused the reconstruction: '//message)
            call self%kill
        endif
    end subroutine new_alone

    ! The pass's geometry on the preparation's device: the boxes, the masks' noise regions and the rings (2, pftsz,
    ! shells from kfrom) in Fourier pixels of the cropped box; a reconstruction without rings hands one shell.
    ! What an earlier pass kept is dropped
    subroutine load( self, params, build, kfrom, rings, status, message )
        class(gpu_ptcl_flow),          intent(inout) :: self
        class(parameters),             intent(in)    :: params
        class(builder),                intent(in)    :: build
        integer,                       intent(in)    :: kfrom
        real,                          intent(in)    :: rings(:,:,:)
        integer,                       intent(out)   :: status
        character(len=:), allocatable, intent(out)   :: message
        type(ptcl_prep_setup) :: setup
        integer               :: n2
        status  = 1
        message = 'the particles'' devices were not made'
        if( .not. self%exists ) return
        call self%drop_obs
        self%loaded = .false.
        n2 = params%box * params%box
        setup%box      = params%box
        setup%box_crop = params%box_crop
        setup%kfrom    = kfrom
        setup%edge     = nint(COSMSKHALFWIDTH)
        setup%rings    = rings
        allocate(setup%noise(n2,2), source=1.)
        setup%noise(:,1) = merge(0., 1., reshape(build%lmsk(:,:,1), [n2]))
        if( allocated(build%lmsk_box) ) setup%noise(:,2) = merge(0., 1., reshape(build%lmsk_box(:,:,1), [n2]))
        call self%prep%load(setup, status, message)
        if( status /= 0 ) return
        self%box      = params%box
        self%box_crop = params%box_crop
        self%pftsz    = size(rings,2)
        self%nk       = size(rings,3)
        self%kfrom    = kfrom
        allocate(self%kept_batch(build%spproj_field%get_noris()), self%kept_slot(build%spproj_field%get_noris()), source=0)
        self%loaded = .true.
    end subroutine load

    ! whether the pass's batches keep their observations for an insertion
    subroutine keep_obs( self, l_keep )
        class(gpu_ptcl_flow), intent(inout) :: self
        logical,              intent(in)    :: l_keep
        self%l_keep = l_keep
    end subroutine keep_obs

    logical function keeps( self )
        class(gpu_ptcl_flow), intent(in) :: self
        keeps = self%l_keep
    end function keeps

    ! the bytes a prepared batch of n particles holds on the device; none without a loaded preparation
    integer(int64) function held_bytes( self, n )
        class(gpu_ptcl_flow), intent(in) :: self
        integer,              intent(in) :: n
        held_bytes = 0_int64
        if( allocated(self%prep) ) held_bytes = self%prep%held_bytes(n)
    end function held_bytes

    ! a particle's numbers for the preparation: l_align, the alignment image's shift and the mask of its search
    ! (noted for the observation); otherwise the observation's noted mask alone
    subroutine numbers( self, params, build, iptcl, l_align, sc )
        class(gpu_ptcl_flow), intent(in)    :: self
        class(parameters),    intent(in)    :: params
        class(builder),       intent(inout) :: build
        integer,              intent(in)    :: iptcl
        logical,              intent(in)    :: l_align
        real,                 intent(out)   :: sc(PREP_NSCALARS)
        type(ctf)       :: tfun
        type(ctfparams) :: ctfparms
        type(ctfvars)   :: cv
        real            :: crop, shvec(2)
        logical         :: l_box
        sc   = 0.
        crop = real(self%box_crop) / real(self%box)
        if( l_align )then
            l_box = ptcl_on_disk(params, build, iptcl)
            call build%note_obs_mask(iptcl, l_box)
            shvec = -[build%spproj_field%get(iptcl, 'x'), build%spproj_field%get(iptcl, 'y')] * crop
            if( abs(shvec(1)) > PREP_SHIFT_THRESHOLD .or. abs(shvec(2)) > PREP_SHIFT_THRESHOLD )then
                sc(PREP_SC_SHX) = shvec(1) * 2. * PI / real(self%box_crop)
                sc(PREP_SC_SHY) = shvec(2) * 2. * PI / real(self%box_crop)
            endif
        else
            l_box = build%obs_on_box(iptcl)
        endif
        sc(PREP_SC_MSK)   = merge(params%msk_box_crop, params%msk_crop, l_box)
        sc(PREP_SC_NOISE) = merge(1., 0., l_box)
        sc(PREP_SC_CTF)   = PREP_CTF_NONE
        ctfparms = build%spproj%get_ctfparams(params%oritype, iptcl)
        if( ctfparms%ctfflag /= CTFFLAG_NO )then
            tfun = ctf(ctfparms%smpd / crop, ctfparms%kv, ctfparms%cs, ctfparms%fraca)
            call tfun%init(ctfparms%dfx, ctfparms%dfy, ctfparms%angast)
            cv = tfun%get_ctfvars(ctfparms%phshift)
            sc(PREP_SC_WL)      = cv%wl
            sc(PREP_SC_CS)      = 0.5 * cv%wl * cv%wl * cv%cs
            sc(PREP_SC_DFSUM)   = cv%dfx + cv%dfy
            sc(PREP_SC_DFDIFF)  = cv%dfx - cv%dfy
            sc(PREP_SC_ANGAST)  = cv%angast
            sc(PREP_SC_PHSHIFT) = cv%phshift
            sc(PREP_SC_AMP)     = cv%amp_contr_const
            sc(PREP_SC_CTF)     = merge(PREP_CTF_SIGN, PREP_CTF_ABS, ctfparms%ctfflag == CTFFLAG_YES)
        endif
    end subroutine numbers

    ! the n raw images as one array and their numbers
    subroutine raw_batch( self, params, build, n, pinds, imgs, l_align, raw, scalars )
        class(gpu_ptcl_flow), intent(in)    :: self
        class(parameters),    intent(in)    :: params
        class(builder),       intent(inout) :: build
        integer,              intent(in)    :: n, pinds(n)
        class(image),         intent(inout) :: imgs(n)
        logical,              intent(in)    :: l_align
        real, allocatable,    intent(out)   :: raw(:,:,:), scalars(:,:)
        real, pointer :: rmat(:,:,:)
        integer :: i
        allocate(raw(self%box,self%box,n), scalars(PREP_NSCALARS,n))
        !$omp parallel do default(shared) private(i,rmat) schedule(static) proc_bind(close)
        do i = 1, n
            call imgs(i)%get_rmat_ptr(rmat)
            raw(:,:,i) = rmat(1:self%box,1:self%box,1)
            call self%numbers(params, build, pinds(i), l_align, scalars(:,i))
        enddo
        !$omp end parallel do
    end subroutine raw_batch

    ! A batch's raw images (unnormalised, in real space) prepared on the device: its transforms and transfer
    ! magnitudes are the batch in hand, powers (shells, n) each particle's power a shell. With l_keep its
    ! observations stay for the pass's insertion while the share has room. A refusal stops
    subroutine prepare_batch( self, params, build, n, pinds, imgs, l_keep, powers )
        class(gpu_ptcl_flow), intent(inout) :: self
        class(parameters),    intent(in)    :: params
        class(builder),       intent(inout) :: build
        integer,              intent(in)    :: n, pinds(n)
        class(image),         intent(inout) :: imgs(n)
        logical,              intent(in)    :: l_keep
        real,                 intent(out)   :: powers(:,:)
        class(gpu_array), allocatable :: obs
        type(kept_obs),   allocatable :: grown(:)
        character(len=:), allocatable :: message
        real,             allocatable :: raw(:,:,:), scalars(:,:)
        integer(int64) :: room
        integer        :: status, i
        if( .not. self%loaded ) THROW_HARD('no pass is loaded on the particles'' devices; gpu_ptcl_flow%prepare_batch')
        call self%raw_batch(params, build, n, pinds, imgs, .true., raw, scalars)
        call self%prep%prepare(n, raw, scalars, l_keep, self%pft, self%ctf, obs, powers, status, message)
        if( status /= 0 )then
            message = 'the preparation''s device refused a batch: '//message
            THROW_HARD(message)
        endif
        self%nheld = n
        if( .not. l_keep ) return
        ! kept while the share holds it beside what is resident and the work in flight
        room = self%budget%share_bytes() - self%budget%resident_bytes() - self%budget%work_bytes()
        if( obs%nbytes > room )then
            self%nrefused = self%nrefused + 1
            call obs%kill
            deallocate(obs)
            return
        endif
        if( .not. allocated(self%kept) ) allocate(self%kept(64))
        if( self%nkept == size(self%kept) )then
            allocate(grown(2 * size(self%kept)))
            do i = 1, self%nkept
                call move_alloc(self%kept(i)%obs, grown(i)%obs)
            enddo
            call move_alloc(grown, self%kept)
        endif
        self%nkept = self%nkept + 1
        call self%budget%hold_resident(obs%nbytes)
        self%kept_bytes = self%kept_bytes + obs%nbytes
        call move_alloc(obs, self%kept(self%nkept)%obs)
        do i = 1, n
            self%kept_batch(pinds(i)) = self%nkept
            self%kept_slot(pinds(i))  = i
        enddo
    end subroutine prepare_batch

    ! the holders of the batch in hand (not associated: none), the particles they hold and their shells
    subroutine batch_in_hand( self, pft, ctf, n, nk )
        class(gpu_ptcl_flow), target,  intent(in)  :: self
        class(gpu_array),     pointer, intent(out) :: pft, ctf
        integer,                       intent(out) :: n, nk
        pft => null()
        ctf => null()
        n   = 0
        nk  = self%nk
        if( .not. allocated(self%pft) .or. .not. allocated(self%ctf) ) return
        pft => self%pft
        ctf => self%ctf
        n   = self%nheld
    end subroutine batch_in_hand

    ! The poses set in recop (its particles pinds first, then the extra entries; pose_ptcl gives each pose's
    ! place in pinds) inserted on the device and added to recop's open accumulators: kept observations where they
    ! are, the others prepared again from their images, read through rsess into the builder's batch images
    subroutine insert_half( self, params, build, rsess, pinds, pose_ptcl, recop )
        class(gpu_ptcl_flow),     intent(inout) :: self
        class(parameters),        intent(in)    :: params
        class(builder),           intent(inout) :: build
        class(ptcl_read_session), intent(inout) :: rsess
        integer,                  intent(in)    :: pinds(:), pose_ptcl(:)
        class(reconstructor),     intent(inout) :: recop
        class(gpu_array), allocatable :: obs, pft_unused, ctf_unused
        type(rec_insert_setup) :: setup
        character(len=:), allocatable :: message
        real,             allocatable :: ps(:,:), rots(:,:,:), half(:,:,:,:), raw(:,:,:), scalars(:,:), powers(:,:)
        integer,          allocatable :: ipose(:), iplane(:), miss(:), where_miss(:), batch_of(:)
        integer :: status, n, npose, ib, p, np, i, i0, i1, nb, nmiss, boxpd
        if( .not. self%loaded ) THROW_HARD('no pass is loaded on the particles'' devices; gpu_ptcl_flow%insert_half')
        n     = size(pinds)
        npose = size(pose_ptcl)
        if( npose < 1 ) return
        call recop%insert_setup(setup)
        call self%insert%open(setup, status, message)
        if( status /= 0 )then
            message = 'the insertion''s device refused an accumulation: '//message
            THROW_HARD(message)
        endif
        allocate(ipose(npose), iplane(npose), batch_of(n), where_miss(n), source=0)
        do i = 1, n
            batch_of(i) = self%kept_batch(pinds(i))
        enddo
        ! the kept batches
        do ib = 1, self%nkept
            np = 0
            do p = 1, npose
                if( batch_of(pose_ptcl(p)) /= ib ) cycle
                np         = np + 1
                ipose(np)  = p
                iplane(np) = self%kept_slot(pinds(pose_ptcl(p)))
            enddo
            if( np < 1 ) cycle
            call recop%insert_poses(ipose(1:np), iplane(1:np), ps, rots)
            call self%insert%add_held(self%kept(ib)%obs, self%box_crop, np, ps, rots, status, message)
            if( status /= 0 ) exit
        enddo
        ! the others, a batch of images at a time
        nmiss = count(batch_of == 0)
        if( status == 0 .and. nmiss > 0 )then
            miss = pack([(i, i=1,n)], batch_of == 0)
            allocate(powers(self%nk,MAXIMGBATCHSZ))
            do i0 = 1, nmiss, MAXIMGBATCHSZ
                i1 = min(nmiss, i0 + MAXIMGBATCHSZ - 1)
                nb = i1 - i0 + 1
                call rsess%read(params, build, nb, pinds(miss(i0:i1)), [1,nb])
                call self%raw_batch(params, build, nb, pinds(miss(i0:i1)), build%imgbatch(:nb), .false., raw, scalars)
                call self%prep%prepare(nb, raw, scalars, .true., pft_unused, ctf_unused, obs, powers, status, message)
                if( status /= 0 ) exit
                where_miss = 0
                do i = i0, i1
                    where_miss(miss(i)) = i - i0 + 1
                enddo
                np = 0
                do p = 1, npose
                    if( where_miss(pose_ptcl(p)) == 0 ) cycle
                    np         = np + 1
                    ipose(np)  = p
                    iplane(np) = where_miss(pose_ptcl(p))
                enddo
                if( np > 0 )then
                    call recop%insert_poses(ipose(1:np), iplane(1:np), ps, rots)
                    call self%insert%add_held(obs, self%box_crop, np, ps, rots, status, message)
                endif
                call obs%kill
                call pft_unused%kill
                call ctf_unused%kill
                deallocate(obs, pft_unused, ctf_unused)
                if( status /= 0 ) exit
            enddo
        endif
        if( status == 0 )then
            boxpd = setup%boxpd
            allocate(half(3,boxpd/2+1,boxpd,boxpd))
            call self%insert%fetch(half, status, message)
        endif
        if( status /= 0 )then
            message = 'the insertion''s device refused: '//message
            THROW_HARD(message)
        endif
        call recop%add_device_accum(half)
    end subroutine insert_half

    ! the kept observations released: the pass's insertion is done, or another pass begins
    subroutine drop_obs( self )
        class(gpu_ptcl_flow), intent(inout) :: self
        integer :: i
        if( allocated(self%kept) )then
            do i = 1, self%nkept
                if( allocated(self%kept(i)%obs) ) call self%kept(i)%obs%kill
            enddo
            deallocate(self%kept)
        endif
        if( associated(self%budget) .and. self%kept_bytes > 0_int64 ) call self%budget%hold_resident(-self%kept_bytes)
        self%kept_bytes = 0_int64
        self%nkept      = 0
        self%nrefused   = 0
        if( allocated(self%kept_batch) ) self%kept_batch = 0
        if( allocated(self%kept_slot)  ) self%kept_slot  = 0
    end subroutine drop_obs

    ! the batches whose observations are kept, and those that found no room
    subroutine kept_count( self, nkept, nrefused, nbytes )
        class(gpu_ptcl_flow), intent(in)  :: self
        integer,              intent(out) :: nkept, nrefused
        integer(int64),       intent(out) :: nbytes
        nkept    = self%nkept
        nrefused = self%nrefused
        nbytes   = self%kept_bytes
    end subroutine kept_count

    ! the lines of a reconstruction's bench record for a flow with a budget and traffic of its own: the route, what
    ! the memory rule reads, and what crossed
    subroutine write_bench( self, fnr, label )
        class(gpu_ptcl_flow), intent(in) :: self
        integer,              intent(in) :: fnr
        character(len=*),     intent(in) :: label
        if( .not. allocated(self%own_budget) .or. .not. allocated(self%own_traffic) ) return
        write(fnr,'(a,a)')  label//' compute route                 : ', 'GPU (the insertion and its observations)'
        write(fnr,'(a,a)')  label//' GPU budget                    : ', self%own_budget%describe()
        write(fnr,'(a,i0)') label//' GPU work share (bytes)        : ', self%own_budget%work_bytes()
        write(fnr,'(a,i0)') label//' GPU resident (bytes)          : ', self%own_budget%resident_bytes()
        call self%own_traffic%write_bench(fnr, label)
    end subroutine write_bench

    subroutine kill( self )
        class(gpu_ptcl_flow), intent(inout) :: self
        call self%drop_obs
        if( allocated(self%kept_batch) ) deallocate(self%kept_batch, self%kept_slot)
        if( allocated(self%pft) )then
            call self%pft%kill
            deallocate(self%pft)
        endif
        if( allocated(self%ctf) )then
            call self%ctf%kill
            deallocate(self%ctf)
        endif
        if( allocated(self%prep) )then
            call self%prep%kill
            deallocate(self%prep)
        endif
        if( allocated(self%insert) )then
            call self%insert%kill
            deallocate(self%insert)
        endif
        self%budget  => null()
        self%traffic => null()
        if( allocated(self%own_budget) )then
            call self%own_budget%kill
            deallocate(self%own_budget)
        endif
        if( allocated(self%own_traffic) )then
            call self%own_traffic%kill
            deallocate(self%own_traffic)
        endif
        self%nheld   = 0
        self%exists  = .false.
        self%loaded  = .false.
        self%l_keep  = .false.
    end subroutine kill

end module simple_matcher_gpu_ptcls
