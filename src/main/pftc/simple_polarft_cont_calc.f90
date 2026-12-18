!@descr: continuous view refinement on polar sections: B-spline sections cut from cartft_calc's references in the particle's frame, their pose derivatives and the five-variable cost of a drawn pose
! A section is cut from cartft_calc's B-spline references (gather_ref) at the frame F = T(w) R_ref, T(w) =
! exp([wx, wy, 0]x) a tilt about the drawn reference's in-plane axes; the pose is Rz(psi) T(w) R_ref. The cost cuts it
! at polarft_calc's ring positions turned by the rotation index, so each sample meets the particle's own sample and
! nothing is interpolated along the ring; its variables are (shift x, shift y, rotation index) and the two tilts (rad),
! every column an exact derivative of the section. polarft_calc scores the supplied section; cartft_calc and
! polarft_calc do not import each other. With a device adopted, eval_many evaluates many poses at once on it.
module simple_polarft_cont_calc
use, intrinsic :: iso_fortran_env, only: int64
use simple_core_module_api,        only: dp, sp, simple_exception, DTWOPI
use simple_polarft_calc,           only: polarft_calc
use simple_cartft_calc,            only: cartft_calc
use simple_pftc_view_device,       only: pftc_view_device, VIEW_NGEOM, VIEW_NSUMS, VIEW_NLANE, VIEW_NSOL
use simple_gpu_array_device,       only: gpu_array
!$ use omp_lib,                    only: omp_get_thread_num, omp_get_max_threads
implicit none
private
public :: polarft_cont_calc
public :: run_all_polarft_cont_calc_tests, run_view_fill_tests, run_gpu_view_tests

#include "simple_local_flags.inc"

! one thread's drawn reference and the section it last cut; the residual's section on the grid is reused while its
! tilts stay unchanged
type :: cont_sect_cache
    complex(sp), allocatable :: sect(:,:)           ! (pftsz, kfrom:kto) the section last cut
    complex(sp), allocatable :: dsect(:,:,:)        ! (pftsz, kfrom:kto, 3) its derivatives: rotation index, the two tilts
    real(dp)                 :: rref(3,3) = 0.d0    ! the drawn reference's rotation
    real(dp)                 :: omega(2)  = 0.d0    ! the tilts of the cached section
    integer                  :: state     = 0
    logical                  :: iseven    = .true.
    logical                  :: l_ref     = .false. ! a reference is set
    logical                  :: l_sect    = .false. ! sect holds the section on the grid at the tilts omega
    integer(int64)           :: nsections = 0_int64 ! sections cut since new
    integer(int64)           :: nsolves   = 0_int64 ! drawn references set since new (one per solve)
    integer(int64)           :: nevals    = 0_int64 ! cost evaluations since new
end type cont_sect_cache

type :: polarft_cont_calc
    private
    class(polarft_calc),     pointer     :: pftc       => null()
    class(cartft_calc),      pointer     :: cftc       => null()
    integer                              :: pftsz      = 0
    integer                              :: kfromto(2) = 0
    real(sp),                allocatable :: q(:,:,:)                  ! (2, pftsz, kfrom:kto) polar sample positions in the section frame
    real(dp)                             :: dang = 0.d0               ! the ring's angular step (rad)
    type(cont_sect_cache),   allocatable :: cache(:)                  ! one per thread of the team at new
    class(pftc_view_device), allocatable :: device                    ! allocated: eval_many's GPU route
    integer,                 allocatable :: slots(:)                  ! particle index -> its slot among the device's particles (0: absent)
    real(sp),                allocatable :: wk(:,:)                   ! (kfrom:kto, 2) the shell weights of the device's particles
    integer(int64)                       :: ndevice_evals   = 0_int64 ! evaluations on the device since new
    logical                              :: device_required = .false. ! a device failure stops instead of falling back
    logical                              :: exists          = .false.
  contains
    procedure          :: new
    procedure          :: kill
    procedure          :: set_view_ref
    procedure, private :: section
    procedure          :: eval
    procedure          :: eval_many
    procedure          :: solve_many
    procedure          :: residuals_many
    procedure          :: adopt_device
    procedure          :: on_device
    procedure          :: describe_device
    procedure          :: load_device_ptcls
    procedure, private :: drop_device
    procedure          :: sigma_contrib
    procedure          :: get_counts
    procedure, nopass  :: view_frame
    procedure, private :: thread_cache
    procedure, private :: check_solve
    procedure, private :: ensure_section
    procedure, private :: ensure_ref
end type polarft_cont_calc

interface
    ! white-box tests (submodule simple_polarft_cont_calc_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_polarft_cont_calc_tests()
    end subroutine run_all_polarft_cont_calc_tests

    module subroutine run_view_fill_tests()
    end subroutine run_view_fill_tests

    module subroutine run_gpu_view_tests(key)
        character(len=*), intent(in) :: key
    end subroutine run_gpu_view_tests
end interface

contains

    ! On the polar grid of pftc (its half ring and searched shells) and the references of cftc (made on pftc's box);
    ! one cache per thread of the team in use. Both must outlive this object, renewed with pftc; kills a previous one.
    subroutine new( self, pftc, cftc )
        class(polarft_cont_calc),    intent(inout) :: self
        class(polarft_calc), target, intent(inout) :: pftc
        class(cartft_calc),  target, intent(inout) :: cftc
        real(sp), allocatable :: tmp(:,:)
        integer :: nthr, ithr, k
        call self%kill
        self%pftc    => pftc
        self%cftc    => cftc
        self%pftsz   =  pftc%get_pftsz()
        self%kfromto =  pftc%get_kfromto()
        if( self%kfromto(2) > cftc%get_box()/2 ) THROW_HARD('polar shells beyond the Cartesian references')
        allocate(tmp(self%kfromto(1):self%kfromto(2),self%pftsz), self%q(2,self%pftsz,self%kfromto(1):self%kfromto(2)))
        call pftc%get_polar_coords(1, tmp)
        do k = self%kfromto(1), self%kfromto(2)
            self%q(1,:,k) = tmp(k,:)
        enddo
        call pftc%get_polar_coords(2, tmp)
        do k = self%kfromto(1), self%kfromto(2)
            self%q(2,:,k) = tmp(k,:)
        enddo
        deallocate(tmp)
        nthr = 1
        !$ nthr = omp_get_max_threads()
        allocate(self%cache(nthr))
        do ithr = 1, nthr
            allocate(self%cache(ithr)%sect(self%pftsz,self%kfromto(1):self%kfromto(2)), &
                &self%cache(ithr)%dsect(self%pftsz,self%kfromto(1):self%kfromto(2),3))
        enddo
        self%dang   = DTWOPI / real(pftc%get_nrots(), dp)
        self%exists = .true.
    end subroutine new

    subroutine kill( self )
        class(polarft_cont_calc), intent(inout) :: self
        if( allocated(self%cache) ) deallocate(self%cache)
        if( allocated(self%q)     ) deallocate(self%q)
        call self%drop_device
        self%ndevice_evals = 0_int64
        self%pftc    => null()
        self%cftc    => null()
        self%pftsz   = 0
        self%kfromto = 0
        self%dang    = 0.d0
        self%exists  = .false.
    end subroutine kill

    ! The drawn reference of the calling thread's solve (state, half, rotation); empties the thread's section cache
    subroutine set_view_ref( self, state, iseven, rref )
        class(polarft_cont_calc), intent(inout) :: self
        integer,                  intent(in)    :: state
        logical,                  intent(in)    :: iseven
        real(dp),                 intent(in)    :: rref(3,3)
        integer :: ithr
        ithr = self%thread_cache()
        self%cache(ithr)%state  = state
        self%cache(ithr)%iseven = iseven
        self%cache(ithr)%rref   = rref
        self%cache(ithr)%l_ref  = .true.
        self%cache(ithr)%l_sect = .false.
        self%cache(ithr)%nsolves = self%cache(ithr)%nsolves + 1_int64
    end subroutine set_view_ref

    ! The section and its normal derivative dV/dn = grad V . n, n = F^T z, at the frame F (the tester's point query,
    ! T1 and T2), in the native scale of a polar reference section and per native lattice unit
    subroutine section( self, state, iseven, frame, sect, dnv )
        class(polarft_cont_calc), intent(in)  :: self
        integer,                  intent(in)  :: state
        logical,                  intent(in)  :: iseven
        real(dp),                 intent(in)  :: frame(3,3)
        complex(sp),              intent(out) :: sect(self%pftsz,self%kfromto(1):self%kfromto(2))
        complex(sp),              intent(out) :: dnv(self%pftsz,self%kfromto(1):self%kfromto(2))
        complex(sp), allocatable :: dsect(:,:,:)
        real(dp) :: v(3,2)
        allocate(dsect(self%pftsz,self%kfromto(1):self%kfromto(2),2))
        v = 0.d0
        call cut(self%cftc, self%q, state, iseven, frame, v, sect, dsect, dnv=dnv)
    end subroutine section

    ! The cost of the calling thread's drawn reference at x = (shift x, shift y, rotation index, tilt x, tilt y): the raw
    ! Euclidean loss f, its gradient and, when curv is present, its Gauss-Newton matrix in the same order. The section
    ! is cut at the ring positions turned by the rotation index, one cut an evaluation.
    subroutine eval( self, iptcl, x, f, grad, curv )
        class(polarft_cont_calc), intent(inout) :: self
        integer,                  intent(in)    :: iptcl
        real(dp),                 intent(in)    :: x(5)
        real(dp),                 intent(out)   :: f, grad(5)
        real(dp), optional,       intent(out)   :: curv(5,5)
        real(dp) :: frame(3,3), v(3,2)
        integer  :: ithr
        ithr = self%thread_cache()
        associate( c => self%cache(ithr) )
            call self%check_solve(c, iptcl)
            call view_frame_jacobian(c%rref, x(4:5), frame, v)
            call cut(self%cftc, self%q, c%state, c%iseven, frame, v, c%sect, c%dsect(:,:,2:3), tau=x(3) - 1.d0, &
                &dang=self%dang, drot=c%dsect(:,:,1))
            c%l_sect    = .false.
            c%nsections = c%nsections + 1_int64
            c%nevals    = c%nevals + 1_int64
            call self%pftc%gen_sect_euclid_inframe(iptcl, c%sect, c%dsect, x(1:2), x(3), f, grad, curv)
        end associate
    end subroutine eval

    ! THE DEVICE

    ! Takes the device and loads every reference of both halves on it, out to the window the searched shells
    ! reach. status 0: eval_many runs on it once a batch's particles are loaded; otherwise the device is released
    ! and message says why. required: a later failure of the device stops instead of falling back to the host.
    subroutine adopt_device( self, device, required, status, message )
        class(polarft_cont_calc),             intent(inout) :: self
        class(pftc_view_device), allocatable, intent(inout) :: device
        logical,                              intent(in)    :: required
        integer,                              intent(out)   :: status
        character(len=:),        allocatable, intent(out)   :: message
        complex(sp), allocatable, target :: cube(:,:,:,:)
        integer :: lw, nstates, state, padf
        if( .not. self%exists ) THROW_HARD('polarft_cont_calc adopts a device before new')
        call self%drop_device
        padf    = self%cftc%get_padf()
        nstates = self%cftc%get_nstates()
        ! a tap lies within one lattice point of a sample's nearest one
        lw      = padf * self%kfromto(2) + 1
        call device%check_refs(lw, 2*nstates, padf, status, message)
        if( status == 0 )then
            allocate(cube(0:lw,-lw:lw,-lw:lw,2*nstates), stat=status)
            if( status /= 0 ) message = 'cannot allocate the host buffer for the view references'
        endif
        if( status == 0 )then
            do state = 1, nstates
                call self%cftc%ref_window(state, .true.,  lw, cube(:,:,:,2*state-1))
                call self%cftc%ref_window(state, .false., lw, cube(:,:,:,2*state))
            enddo
            call device%load_refs(lw, 2*nstates, cube, padf, status, message)
        endif
        if( status /= 0 )then
            call device%kill
            deallocate(device)
            return
        endif
        call move_alloc(device, self%device)
        self%device_required = required
    end subroutine adopt_device

    logical function on_device( self )
        class(polarft_cont_calc), intent(in) :: self
        on_device = allocated(self%device)
    end function on_device

    function describe_device( self ) result( line )
        class(polarft_cont_calc), intent(in) :: self
        character(len=:), allocatable :: line
        line = 'no device'
        if( allocated(self%device) ) line = self%device%describe()
    end function describe_device

    subroutine drop_device( self )
        class(polarft_cont_calc), intent(inout) :: self
        if( allocated(self%device) )then
            call self%device%kill
            deallocate(self%device)
        endif
        if( allocated(self%slots) ) deallocate(self%slots)
        if( allocated(self%wk)    ) deallocate(self%wk)
        self%device_required = .false.
    end subroutine drop_device

    ! The prepared particles pinds of the batch in pftc replace the device's; nothing without a device. A refusal
    ! releases the device (eval_many then runs on the host) or, when it is required, stops.
    subroutine load_device_ptcls( self, pinds )
        class(polarft_cont_calc), intent(inout) :: self
        integer,                  intent(in)    :: pinds(:)
        complex(sp),      allocatable, target :: pfts(:,:,:)
        real(sp),         allocatable         :: ctfs(:,:,:), ring(:,:), wnone(:)
        integer,          allocatable         :: places(:)
        character(len=:), allocatable         :: message
        class(gpu_array), pointer             :: hpft, hctf
        real(sp) :: axy(2)
        integer  :: n, nk, i, p, status, nkh
        logical  :: l_held
        if( .not. allocated(self%device) ) return
        n  = size(pinds)
        nk = self%kfromto(2) - self%kfromto(1) + 1
        if( n < 1 ) return
        allocate(ring(2,self%pftsz), places(n))
        do p = 1, self%pftsz
            ring(:,p) = real([sin(real(p - 1, dp) * self%dang), -cos(real(p - 1, dp) * self%dang)], sp)
        enddo
        axy    = real(DTWOPI / real(self%cftc%get_box(), dp), sp)
        l_held = self%pftc%ptcls_held()
        if( l_held )then
            ! the particles a device prepared and holds: taken where they are, by their places there
            allocate(wnone(nk))
            call self%pftc%match_held(n, pinds, 1, hpft, hctf, nkh, places, wnone)
            call self%device%load_held(hpft, hctf, nkh, self%pftsz, nk, maxval(places), self%kfromto(1), ring, axy, real(self%dang, sp),&
                &status, message)
        else
            allocate(pfts(self%pftsz,nk,n), ctfs(self%pftsz,nk,n))
            !$omp parallel do default(shared) private(i) schedule(static) proc_bind(close)
            do i = 1, n
                call self%pftc%get_ptcl_pft(pinds(i), pfts(:,:,i))
                call self%pftc%get_ptcl_ctfmat(pinds(i), ctfs(:,:,i))
                places(i) = i
            enddo
            !$omp end parallel do
            call self%device%load_ptcls(self%pftsz, nk, n, self%kfromto(1), pfts, ctfs, ring, axy, real(self%dang, sp), status, message)
            deallocate(pfts, ctfs)
        endif
        deallocate(ring)
        if( status /= 0 )then
            message = 'the view cost''s device refused a batch: '//message
            if( self%device_required .or. l_held ) THROW_HARD(message)
            THROW_WARN(message)
            call self%drop_device
            return
        endif
        if( allocated(self%slots) ) deallocate(self%slots)
        allocate(self%slots(minval(pinds):maxval(pinds)), source=0)
        do i = 1, n
            self%slots(pinds(i)) = places(i)
        enddo
        if( allocated(self%wk) ) deallocate(self%wk)
        call self%pftc%get_sigma2_weights(self%wk)
    end subroutine load_device_ptcls

    ! eval at n poses, each with its particle and its drawn reference (state, rotation), on the device when it
    ! holds the batch's particles, else by the team on the host. The matrix is always returned.
    subroutine eval_many( self, n, iptcls, states, rrefs, x, f, grad, curv )
        class(polarft_cont_calc), intent(inout) :: self
        integer,                  intent(in)    :: n, iptcls(n), states(n)
        real(dp),                 intent(in)    :: rrefs(3,3,n), x(5,n)
        real(dp),                 intent(out)   :: f(n), grad(5,n), curv(5,5,n)
        character(len=:), allocatable :: message
        real(sp),         allocatable :: geom(:,:), sums(:,:,:)
        integer,          allocatable :: slots(:), refs(:)
        real(dp) :: frame(3,3), v(3,2), ang, w, wsq, acc(VIEW_NSUMS)
        integer  :: i, k, ia, ib, o, ih, ithr, nk, status
        logical  :: l_host, l_held
        if( n < 1 ) return
        l_host = .true.
        if( allocated(self%device) ) l_host = .not. allocated(self%slots)
        if( .not. l_host )then
            nk = self%kfromto(2) - self%kfromto(1) + 1
            allocate(geom(VIEW_NGEOM,n), sums(VIEW_NSUMS,nk,n), slots(n), refs(n))
            l_held = .true.
            do i = 1, n
                slots(i) = 0
                if( iptcls(i) >= lbound(self%slots,1) .and. iptcls(i) <= ubound(self%slots,1) ) slots(i) = self%slots(iptcls(i))
                if( slots(i) < 1 )then
                    l_held = .false.
                    cycle
                endif
                refs(i)  = 2*states(i) - merge(1, 0, self%pftc%ptcl_iseven(iptcls(i)))
                call view_frame_jacobian(rrefs(:,:,i), x(4:5,i), frame, v)
                ang = (x(3,i) - 1.d0) * self%dang
                geom(1:9,i)   = real([frame(1,:), frame(2,:), frame(3,:)], sp)
                geom(10:15,i) = real([v(:,1), v(:,2)], sp)
                geom(16:17,i) = real([cos(ang), sin(ang)], sp)
                geom(18:19,i) = real(x(1:2,i), sp)
            enddo
            if( .not. l_held ) THROW_HARD('a view pose of a particle the device does not hold')
            call self%device%eval(n, slots, refs, geom, sums, status, message)
            if( status /= 0 )then
                message = 'the view cost''s device failed: '//message
                if( self%device_required ) THROW_HARD(message)
                THROW_WARN(message)
                call self%drop_device
                l_host = .true.
            endif
        endif
        if( l_host )then
            !$omp parallel do default(shared) private(i,ithr) schedule(dynamic) proc_bind(close)
            do i = 1, n
                ithr = self%thread_cache()
                call self%ensure_ref(ithr, states(i), self%pftc%ptcl_iseven(iptcls(i)), rrefs(:,:,i))
                call self%eval(iptcls(i), x(:,i), f(i), grad(:,i), curv(:,:,i))
            enddo
            !$omp end parallel do
            return
        endif
        ! the shells' sums weighted and normalised as the host's kernel does, in double
        do i = 1, n
            ih  = merge(1, 2, self%pftc%ptcl_iseven(iptcls(i)))
            acc = 0.d0
            do k = 1, nk
                w   = real(self%wk(self%kfromto(1) + k - 1, ih), dp)
                acc = acc + w * real(sums(:,k,i), dp)
            enddo
            wsq       = self%pftc%wsqsum_ptcl_now(iptcls(i))
            f(i)      = acc(1) / wsq
            grad(:,i) = 2.d0 * acc(2:6) / wsq
            o = 6
            do ib = 1, 5
                do ia = 1, ib
                    o = o + 1
                    curv(ia,ib,i) = 2.d0 * acc(o) / wsq
                    curv(ib,ia,i) = curv(ia,ib,i)
                enddo
            enddo
        enddo
        self%ndevice_evals = self%ndevice_evals + int(n, int64)
    end subroutine eval_many

    ! n solves run to their ends on the device that holds the batch's particles: each from x0 in its box under the
    ! prior's weight and the stops opts (most iterations, predicted and accepted relative reduction, free gradient),
    ! with the step rule of the host's solver in the device's precision. x, f (the prior included), initial and
    ! nevals are a solve's end; nrounds the rounds of evaluations. l_done is false, and nothing is set, where no
    ! device runs them: the caller's rounds do
    subroutine solve_many( self, n, iptcls, states, rrefs, x0, lower, upper, prior_w, opts, x, f, initial, nevals, seeded, &
        &nrounds, l_done )
        class(polarft_cont_calc), intent(inout) :: self
        integer,                  intent(in)    :: n, iptcls(n), states(n)
        real(dp),                 intent(in)    :: rrefs(3,3,n), x0(5,n), lower(5,n), upper(5,n), prior_w(n), opts(4,n)
        real(dp),                 intent(out)   :: x(5,n), f(n), initial(n)
        integer,                  intent(out)   :: nevals(n), nrounds
        logical,                  intent(out)   :: seeded(n), l_done
        character(len=:), allocatable :: message
        real(sp),         allocatable :: geom(:,:), lanes(:,:), sols(:,:), wk(:,:)
        integer,          allocatable :: slots(:), refs(:)
        real(dp) :: frame(3,3), v(3,2), ang
        integer  :: i, nk, status
        l_done  = .false.
        nrounds = 0
        if( n < 1 ) return
        if( .not. allocated(self%device) .or. .not. allocated(self%slots) ) return
        nk = self%kfromto(2) - self%kfromto(1) + 1
        allocate(geom(VIEW_NGEOM,n), lanes(VIEW_NLANE,n), sols(VIEW_NSOL,n), slots(n), refs(n), wk(nk,2))
        wk = self%wk(self%kfromto(1):self%kfromto(2),1:2)
        do i = 1, n
            slots(i) = 0
            if( iptcls(i) >= lbound(self%slots,1) .and. iptcls(i) <= ubound(self%slots,1) ) slots(i) = self%slots(iptcls(i))
            if( slots(i) < 1 ) THROW_HARD('a view solve of a particle the device does not hold')
            refs(i) = 2*states(i) - merge(1, 0, self%pftc%ptcl_iseven(iptcls(i)))
            call view_frame_jacobian(rrefs(:,:,i), x0(4:5,i), frame, v)
            ang = (x0(3,i) - 1.d0) * self%dang
            geom(1:9,i)    = real([frame(1,:), frame(2,:), frame(3,:)], sp)
            geom(10:15,i)  = real([v(:,1), v(:,2)], sp)
            geom(16:17,i)  = real([cos(ang), sin(ang)], sp)
            geom(18:19,i)  = real(x0(1:2,i), sp)
            lanes(1:9,i)   = real(reshape(rrefs(:,:,i), [9]), sp)
            lanes(10:14,i) = real(x0(:,i), sp)
            lanes(15:19,i) = real(lower(:,i), sp)
            lanes(20:24,i) = real(upper(:,i), sp)
            lanes(25,i)    = real(prior_w(i), sp)
            lanes(26,i)    = real(1.d0 / self%pftc%wsqsum_ptcl_now(iptcls(i)), sp)
            lanes(27,i)    = merge(1., 2., self%pftc%ptcl_iseven(iptcls(i)))
            lanes(28:31,i) = real(opts(:,i), sp)
        enddo
        call self%device%solve(n, slots, refs, geom, lanes, wk, sols, nrounds, status, message)
        if( status /= 0 )then
            message = 'the view cost''s device ran no solves: '//message
            if( self%device_required ) THROW_HARD(message)
            THROW_WARN(message)
            call self%drop_device
            return
        endif
        x       = real(sols(1:5,:), dp)
        f       = real(sols(6,:), dp)
        initial = real(sols(7,:), dp)
        nevals  = nint(sols(8,:))
        seeded  = sols(9,:) > 0.5
        self%ndevice_evals = self%ndevice_evals + int(sum(nevals), int64)
        l_done = .true.
    end subroutine solve_many

    ! The residuals a shell of n view poses (eval_many's arguments) at the poses themselves, from the device that
    ! holds the batch's particles: resid (band, n) = sum_p |CTF S - X|^2 / (2 pftsz) of the section S cut at the
    ! pose. l_done is false, and resid untouched, where no device holds the particles: the caller takes the host's
    subroutine residuals_many( self, n, iptcls, states, rrefs, x, resid, l_done )
        class(polarft_cont_calc), intent(inout) :: self
        integer,                  intent(in)    :: n, iptcls(n), states(n)
        real(dp),                 intent(in)    :: rrefs(3,3,n), x(5,n)
        real(sp),                 intent(inout) :: resid(self%kfromto(1):self%kfromto(2),n)
        logical,                  intent(out)   :: l_done
        character(len=:), allocatable :: message
        real(sp),         allocatable :: geom(:,:), sums(:,:,:)
        integer,          allocatable :: slots(:), refs(:)
        real(dp) :: frame(3,3), v(3,2), ang
        integer  :: i, nk, status
        l_done = .false.
        if( n < 1 ) return
        if( .not. allocated(self%device) .or. .not. allocated(self%slots) ) return
        nk = self%kfromto(2) - self%kfromto(1) + 1
        allocate(geom(VIEW_NGEOM,n), sums(VIEW_NSUMS,nk,n), slots(n), refs(n))
        do i = 1, n
            slots(i) = 0
            if( iptcls(i) >= lbound(self%slots,1) .and. iptcls(i) <= ubound(self%slots,1) ) slots(i) = self%slots(iptcls(i))
            if( slots(i) < 1 ) return
            refs(i) = 2*states(i) - merge(1, 0, self%pftc%ptcl_iseven(iptcls(i)))
            call view_frame_jacobian(rrefs(:,:,i), x(4:5,i), frame, v)
            ang = (x(3,i) - 1.d0) * self%dang
            geom(1:9,i)   = real([frame(1,:), frame(2,:), frame(3,:)], sp)
            geom(10:15,i) = real([v(:,1), v(:,2)], sp)
            geom(16:17,i) = real([cos(ang), sin(ang)], sp)
            geom(18:19,i) = real(x(1:2,i), sp)
        enddo
        call self%device%eval(n, slots, refs, geom, sums, status, message)
        if( status /= 0 ) return
        resid(:,:) = sums(1,:,:) / real(2 * self%pftsz, sp)
        self%ndevice_evals = self%ndevice_evals + int(n, int64)
        l_done = .true.
    end subroutine residuals_many

    ! The per-shell residual of the reference (state, half, rotation rref) at x (the sigma2 contribution of a view
    ! solve's point): the section at the tilts x(4:5), shifted by x(1:2), at the rotation x(3) rounded to its grid
    ! index; the calling thread's cache takes the reference when another solve ran on the thread since
    subroutine sigma_contrib( self, iptcl, state, iseven, rref, x, contrib )
        class(polarft_cont_calc), intent(inout) :: self
        integer,                  intent(in)    :: iptcl, state
        logical,                  intent(in)    :: iseven
        real(dp),                 intent(in)    :: rref(3,3), x(5)
        real(sp),                 intent(out)   :: contrib(self%kfromto(1):self%kfromto(2))
        integer :: ithr, irot, nrots
        ithr  = self%thread_cache()
        call self%ensure_ref(ithr, state, iseven, rref)
        call self%ensure_section(ithr, iptcl, x(4:5))
        nrots = self%pftc%get_nrots()
        irot  = modulo(nint(x(3)) - 1, nrots) + 1
        call self%pftc%gen_sigma_contrib_sect(iptcl, self%cache(ithr)%sect, real(x(1:2),sp), irot, contrib)
    end subroutine sigma_contrib

    ! solves (drawn references set), sections cut and cost evaluations since new, over every thread and the
    ! device (ndevice, when asked for, is the device's share of the evaluations)
    subroutine get_counts( self, nsolves, nsections, nevals, ndevice )
        class(polarft_cont_calc), intent(in)  :: self
        integer(int64),           intent(out) :: nsolves, nsections, nevals
        integer(int64), optional, intent(out) :: ndevice
        nsolves = 0_int64; nsections = 0_int64; nevals = 0_int64
        if( present(ndevice) ) ndevice = 0_int64
        if( .not. allocated(self%cache) ) return
        nsolves   = sum(self%cache(:)%nsolves)
        nsections = sum(self%cache(:)%nsections) + self%ndevice_evals
        nevals    = sum(self%cache(:)%nevals)    + self%ndevice_evals
        if( present(ndevice) ) ndevice = self%ndevice_evals
    end subroutine get_counts

    ! the frame F = T(omega) R_ref at which the section of tilts omega is cut
    function view_frame( rref, omega ) result( frame )
        real(dp), intent(in) :: rref(3,3), omega(2)
        real(dp) :: frame(3,3), v(3,2)
        call view_frame_jacobian(rref, omega, frame, v)
    end function view_frame

    ! PRIVATE

    ! stops unless the cache holds a drawn reference of the particle's half on the polar grid of new
    subroutine check_solve( self, c, iptcl )
        class(polarft_cont_calc), intent(in) :: self
        type(cont_sect_cache),    intent(in) :: c
        integer,                  intent(in) :: iptcl
        if( .not. c%l_ref ) THROW_HARD('polarft_cont_calc evaluated without a drawn reference')
        if( self%pftc%get_pftsz() /= self%pftsz .or. any(self%pftc%get_kfromto() /= self%kfromto) )then
            THROW_HARD('polar grid changed after polarft_cont_calc%new')
        endif
        if( self%pftc%ptcl_iseven(iptcl) .neqv. c%iseven ) THROW_HARD('drawn reference and particle of different halves')
    end subroutine check_solve

    ! the calling thread's section on the grid at the tilts omega of its drawn reference, cut unless cached
    subroutine ensure_section( self, ithr, iptcl, omega )
        class(polarft_cont_calc), intent(inout) :: self
        integer,                  intent(in)    :: ithr, iptcl
        real(dp),                 intent(in)    :: omega(2)
        real(dp) :: frame(3,3), v(3,2)
        associate( c => self%cache(ithr) )
            call self%check_solve(c, iptcl)
            if( .not. c%l_sect .or. any(omega /= c%omega) )then
                call view_frame_jacobian(c%rref, omega, frame, v)
                call cut(self%cftc, self%q, c%state, c%iseven, frame, v, c%sect, c%dsect(:,:,2:3))
                c%omega     = omega
                c%l_sect    = .true.
                c%nsections = c%nsections + 1_int64
            endif
        end associate
    end subroutine ensure_section

    ! the calling thread's cache on the reference (state, half, rotation) unless it holds it already; no solve counted
    subroutine ensure_ref( self, ithr, state, iseven, rref )
        class(polarft_cont_calc), intent(inout) :: self
        integer,                  intent(in)    :: ithr, state
        logical,                  intent(in)    :: iseven
        real(dp),                 intent(in)    :: rref(3,3)
        associate( c => self%cache(ithr) )
            if( c%l_ref .and. c%state == state .and. (c%iseven .eqv. iseven) )then
                if( all(c%rref == rref) ) return
            endif
            c%state  = state
            c%iseven = iseven
            c%rref   = rref
            c%l_ref  = .true.
            c%l_sect = .false.
        end associate
    end subroutine ensure_ref

    integer function thread_cache( self ) result( ithr )
        class(polarft_cont_calc), intent(in) :: self
        if( .not. self%exists ) THROW_HARD('polarft_cont_calc used before new')
        ithr = 1
        !$ ithr = omp_get_thread_num() + 1
        if( ithr > size(self%cache) ) THROW_HARD('polarft_cont_calc thread beyond the team at new')
    end function thread_cache

    ! The section at the frame F and its derivatives along the rotation directions v(:,a) (left increments F ->
    ! exp([v_a]x) F, in the section frame): with q the polar sample in the section frame and g = F grad V its gradient
    ! in that frame, dS = -g . (v_a x q); dnv (optional) is g(3). With tau the samples are the ring's turned by -tau
    ! steps of dang (the section a particle at rotation index tau + 1 meets sample for sample) and drot is the
    ! derivative in tau.
    subroutine cut( cftc, q, state, iseven, frame, v, sect, dsect, dnv, tau, dang, drot )
        class(cartft_calc),    intent(in)  :: cftc
        real(sp),              intent(in)  :: q(:,:,:)
        integer,               intent(in)  :: state
        logical,               intent(in)  :: iseven
        real(dp),              intent(in)  :: frame(3,3), v(3,2)
        complex(sp),           intent(out) :: sect(:,:), dsect(:,:,:)
        complex(sp), optional, intent(out) :: dnv(:,:)
        real(dp),    optional, intent(in)  :: tau, dang
        complex(sp), optional, intent(out) :: drot(:,:)
        complex(sp) :: val, grad(3), gs(3)
        real(sp)    :: f(3,3), vs(3,2), loc(3), q1, q2, turn(2,2), dstep
        real(dp)    :: ang
        integer     :: k, irot, a
        logical     :: l_turn
        f      = real(frame, sp)
        vs     = real(v, sp)
        l_turn = present(tau)
        dstep  = 0._sp
        if( l_turn )then
            ! a sample at ring angle t moves to t - tau dang: (sin t, -cos t) turned in the section plane
            ang   = tau * dang
            turn  = real(reshape([cos(ang), -sin(ang), sin(ang), cos(ang)], [2,2]), sp)
            dstep = real(dang, sp)
        endif
        ! q, sect, dsect and dnv share the shape (:, pftsz, nk) of the searched shells, from 1
        do k = 1, size(q,3)
            do irot = 1, size(q,2)
                q1  = q(1,irot,k)
                q2  = q(2,irot,k)
                if( l_turn )then
                    q1 = turn(1,1)*q(1,irot,k) + turn(1,2)*q(2,irot,k)
                    q2 = turn(2,1)*q(1,irot,k) + turn(2,2)*q(2,irot,k)
                endif
                loc = q1*f(1,:) + q2*f(2,:)
                call cftc%gather_ref(state, iseven, loc, val, grad)
                gs  = f(:,1)*grad(1) + f(:,2)*grad(2) + f(:,3)*grad(3)
                sect(irot,k) = val
                do a = 1, 2
                    dsect(irot,k,a) = -(vs(3,a)*(q1*gs(2) - q2*gs(1)) + (vs(1,a)*q2 - vs(2,a)*q1)*gs(3))
                enddo
                if( present(dnv)  ) dnv(irot,k)  = gs(3)
                if( present(drot) ) drot(irot,k) = dstep*(q2*gs(1) - q1*gs(2))
            enddo
        enddo
    end subroutine cut

    ! F = exp([w]x) R_ref for w = (omega, 0) and the left-Jacobian columns v(:,a) = J_l(w) e_a: a change d of omega
    ! moves the frame by exp([J_l d]x) to first order, J_l = I + (1 - cos t)/t^2 [w]x + (t - sin t)/t^3 [w]x^2
    pure subroutine view_frame_jacobian( rref, omega, frame, v )
        real(dp), intent(in)  :: rref(3,3), omega(2)
        real(dp), intent(out) :: frame(3,3), v(3,2)
        real(dp) :: w(3), wx(3,3), wx2(3,3), t, t2, s1, c1, a1, e(3,3), jl(3,3)
        integer  :: i
        w  = [omega(1), omega(2), 0.d0]
        wx = reshape([0.d0, w(3), -w(2), -w(3), 0.d0, w(1), w(2), -w(1), 0.d0], [3,3])
        wx2 = matmul(wx, wx)
        t2 = sum(w*w)
        t  = sqrt(t2)
        if( t < 1.d-4 )then
            s1 = 1.d0 - t2/6.d0 ! sin t/t
            c1 = 0.5d0 - t2/24.d0 ! (1 - cos t)/t^2
            a1 = 1.d0/6.d0 - t2/120.d0 ! (t - sin t)/t^3
        else
            s1 = sin(t)/t
            c1 = (1.d0 - cos(t))/t2
            a1 = (t - sin(t))/(t2*t)
        endif
        e  = s1*wx + c1*wx2
        jl = c1*wx + a1*wx2
        do i = 1, 3
            e(i,i)  = e(i,i)  + 1.d0
            jl(i,i) = jl(i,i) + 1.d0
        enddo
        frame = matmul(e, rref)
        v     = jl(:,1:2)
    end subroutine view_frame_jacobian

end module simple_polarft_cont_calc
