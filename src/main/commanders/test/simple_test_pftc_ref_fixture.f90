!@descr: test fixture: polar matching in double precision by direct sums, and calculators of planted particles
! pftc_reference holds a calculator's references, particles, transfer functions and noise spectra in double and
! gives a pair's loss, row, keyed draw, pool and residual by sums over rings and angles: no transform along the
! rotations and none of the calculator's kernels. pftc_planted makes a calculator whose particles are references
! at known poses under noise, at a chosen crop, rotation count, number of states and transfer-function mode.
module simple_test_pftc_ref_fixture
use simple_defs,               only: sp, dp, DPI, DTWOPI, KBWINSZ, KBALPHA, OSMPL_PAD_FAC
use simple_defs_pftc,          only: PFTC_SCREEN_ROT_STRIDE, PFTC_FIT_NODE_STEP, PFTC_FIT_QUAD_REACH, PFTC_FIT_STEP_REACH, PFTC_FIT_NPASS
use simple_pftc_device,        only: pftc_shift_lattice, PFTC_POOL_STATE_CAP
use simple_cmdline,            only: cmdline
use simple_error,              only: simple_exception
use simple_eul_prob_tab_utils, only: JOINT_INPL_SCREEN_QUANTILE
use simple_parameters,         only: parameters
use simple_polarft_calc,       only: polarft_calc
use simple_rnd,                only: rnd_key, rnd_keyed, rnd_draw_key, RND_FAM_INPL, ran3, gasdev
use simple_sp_project,         only: sp_project
use simple_test_polar_fixture, only: shift_args, rotate_half_ring
use simple_test_utils,         only: set_fixed_seed
implicit none

public :: pftc_reference, pftc_planted, pftc_planted_spec, reference_draw, reference_pool
public :: reference_polarize, reference_insert, scatterer_rings
public :: reference_prepare
public :: PFTC_REF_PLANT_NONE, PFTC_REF_PLANT_OTHER_HALF_WEIGHTS, PFTC_REF_PLANT_ROTATION_OFF, PFTC_REF_PLANT_SCREEN_ROTATIONS
private
#include "simple_local_flags.inc"

! the errors a test plants in the reference to show that its comparisons can fail
integer, parameter :: PFTC_REF_PLANT_NONE               = 0
integer, parameter :: PFTC_REF_PLANT_OTHER_HALF_WEIGHTS = 1 ! the other half's noise weights
integer, parameter :: PFTC_REF_PLANT_ROTATION_OFF       = 2 ! the reference turned one grid rotation too far
integer, parameter :: PFTC_REF_PLANT_SCREEN_ROTATIONS   = 3 ! the screen without two of its rotations, a quarter turn to either side of the half turn
! the planted particles' e-fold of the references' radial amplitude (shells)
real,    parameter :: PLANT_FALLOFF                     = 40.
! the point scatterers a planted reference is the transform of
integer, parameter :: PLANT_NSCATTER                    = 48

type :: pftc_reference
    private
    complex(dp), allocatable :: refs(:,:,:,:) ! (pftsz, kfrom:kto, nrefs, 2): even, odd
    complex(dp), allocatable :: ptcls(:,:,:)  ! (pftsz, kfrom:kto, nptcls)
    real(dp),    allocatable :: ctfs(:,:,:)   ! (pftsz, kfrom:kto, nptcls)
    real(dp),    allocatable :: wk(:,:)       ! (kfrom:kto, 2): k / sigma2(k, half)
    real(dp),    allocatable :: ax(:), ay(:)  ! (pftsz) the shift's phase per pixel at shell one
    logical,     allocatable :: l_even(:)     ! (nptcls)
    integer                  :: pftsz = 0, nrots = 0, kfromto(2) = 0
    integer                  :: nrefs = 0, nptcls = 0
    integer                  :: plant = PFTC_REF_PLANT_NONE
  contains
    procedure          :: new         => new_reference
    procedure          :: kill        => kill_reference
    procedure          :: set_plant
    procedure          :: get_nrots
    procedure          :: is_even
    procedure          :: wsqsum
    procedure          :: temperature
    procedure          :: loss
    procedure          :: row
    procedure          :: keyed_draw
    procedure          :: residual
    procedure          :: screen
    procedure          :: fit
    procedure, private :: loss_slope
    procedure, private :: shifted_pair
    procedure, private :: shell_sums
    procedure, private :: weights_half
end type pftc_reference

! a planted calculator's shape: the boxes, the mask radius on the cropped grid (it sets the rotation count), the
! band, the references (directions by states), the particles and the transfer-function mode
type :: pftc_planted_spec
    integer          :: box        = 96, box_crop = 80
    real             :: smpd       = 2.
    real             :: msk_crop   = 36.
    integer          :: kfromto(2) = [2, 14]
    integer          :: nspace     = 6, nstates = 2, nptcls = 6
    character(len=4) :: ctf   = 'yes'
    real             :: trs   = 3.
    real             :: noise = 3.
    integer          :: seed  = 20261216
end type pftc_planted_spec

! a calculator of planted particles with what it was made from: particle i is reference true_ref(i) of its half,
! shifted by true_shift(:,i) in the reference's axes, turned to grid rotation true_rot(i), under its transfer
! function, plus noise of the half's spectrum. Odd particles are in the even half.
type :: pftc_planted
    class(parameters),   allocatable :: p
    class(polarft_calc), allocatable :: calc
    real,                allocatable :: sigma2(:,:) ! (kfrom:kto, 2) the two spectra the calculator points at
    integer,             allocatable :: true_ref(:), true_rot(:)
    real,                allocatable :: true_shift(:,:)
    integer                          :: nrefs = 0, nptcls = 0
  contains
    procedure :: new  => new_planted
    procedure :: kill => kill_planted
end type pftc_planted

contains

    ! ===== the reference =====

    ! Takes the calculator's references, particles, transfer functions and the two spectra as they are, in double.
    ! box is the box the shifts are measured in.
    subroutine new_reference( self, calc, sigma2, box )
        class(pftc_reference), intent(inout) :: self
        class(polarft_calc),   intent(in)    :: calc
        real,                  intent(in)    :: sigma2(:,:)
        integer,               intent(in)    :: box
        complex(sp), allocatable :: pft(:,:)
        real(sp),    allocatable :: ctfmat(:,:)
        real(dp) :: theta
        integer  :: iref, i, k, p
        call self%kill
        self%pftsz   = calc%get_pftsz()
        self%nrots   = 2 * self%pftsz
        self%kfromto = calc%get_kfromto()
        self%nrefs   = calc%get_nrefs()
        self%nptcls  = calc%get_nptcls()
        if( size(sigma2,1) /= self%kfromto(2) - self%kfromto(1) + 1 .or. size(sigma2,2) /= 2 )then
            THROW_HARD('the spectra do not span the band; new_reference')
        endif
        associate( k1 => self%kfromto(1), k2 => self%kfromto(2) )
            allocate(self%refs(self%pftsz,k1:k2,self%nrefs,2), self%ptcls(self%pftsz,k1:k2,self%nptcls),&
                &self%ctfs(self%pftsz,k1:k2,self%nptcls), self%wk(k1:k2,2), self%ax(self%pftsz), self%ay(self%pftsz),&
                &self%l_even(self%nptcls), pft(self%pftsz,k1:k2), ctfmat(self%pftsz,k1:k2))
            do iref = 1, self%nrefs
                call calc%get_ref_pft(iref, .true., pft)
                self%refs(:,:,iref,1) = cmplx(pft, kind=dp)
                call calc%get_ref_pft(iref, .false., pft)
                self%refs(:,:,iref,2) = cmplx(pft, kind=dp)
            enddo
            self%ctfs = 1._dp
            do i = 1, self%nptcls
                call calc%get_ptcl_pft(i, pft)
                self%ptcls(:,:,i) = cmplx(pft, kind=dp)
                if( calc%is_with_ctf() )then
                    call calc%get_ptcl_ctfmat(i, ctfmat)
                    self%ctfs(:,:,i) = real(ctfmat, dp)
                endif
                self%l_even(i) = calc%ptcl_iseven(i)
            enddo
            do k = k1, k2
                self%wk(k,:) = real(k, dp) / real(sigma2(k-k1+1,:), dp)
            enddo
        end associate
        do p = 1, self%pftsz
            theta      = real(p-1, dp) * DPI / real(self%pftsz, dp)
            self%ax(p) =  sin(theta) * DTWOPI / real(box, dp)
            self%ay(p) = -cos(theta) * DTWOPI / real(box, dp)
        enddo
        deallocate(pft, ctfmat)
    end subroutine new_reference

    subroutine kill_reference( self )
        class(pftc_reference), intent(inout) :: self
        if( allocated(self%refs)   ) deallocate(self%refs)
        if( allocated(self%ptcls)  ) deallocate(self%ptcls)
        if( allocated(self%ctfs)   ) deallocate(self%ctfs)
        if( allocated(self%wk)     ) deallocate(self%wk)
        if( allocated(self%ax)     ) deallocate(self%ax)
        if( allocated(self%ay)     ) deallocate(self%ay)
        if( allocated(self%l_even) ) deallocate(self%l_even)
        self%pftsz   = 0
        self%nrots   = 0
        self%kfromto = 0
        self%nrefs   = 0
        self%nptcls  = 0
        self%plant   = PFTC_REF_PLANT_NONE
    end subroutine kill_reference

    subroutine set_plant( self, plant )
        class(pftc_reference), intent(inout) :: self
        integer,               intent(in)    :: plant
        self%plant = plant
    end subroutine set_plant

    pure integer function get_nrots( self )
        class(pftc_reference), intent(in) :: self
        get_nrots = self%nrots
    end function get_nrots

    pure logical function is_even( self, i )
        class(pftc_reference), intent(in) :: self
        integer,               intent(in) :: i
        is_even = self%l_even(i)
    end function is_even

    ! the half whose noise weights particle i takes: its own
    pure integer function weights_half( self, i ) result( ih )
        class(pftc_reference), intent(in) :: self
        integer,               intent(in) :: i
        ih = merge(1, 2, self%l_even(i))
        if( self%plant == PFTC_REF_PLANT_OTHER_HALF_WEIGHTS ) ih = 3 - ih
    end function weights_half

    ! the particle's weighted power on the band up to shell kstop: sum_k w_k sum_p |X|^2, a loss's normalisation
    pure real(dp) function wsqsum( self, i, kstop )
        class(pftc_reference), intent(in) :: self
        integer,               intent(in) :: i, kstop
        integer :: k, ih
        ih     = self%weights_half(i)
        wsqsum = 0._dp
        do k = self%kfromto(1), kstop
            wsqsum = wsqsum + self%wk(k,ih) * sum(real(self%ptcls(:,k,i) * conjg(self%ptcls(:,k,i)), dp))
        enddo
    end function wsqsum

    ! the temperature of the particle's draws on the band up to kstop: prob_beta pi wsqsum / (2 pftsz)
    pure real(dp) function temperature( self, i, kstop, prob_beta )
        class(pftc_reference), intent(in) :: self
        integer,               intent(in) :: i, kstop
        real(dp),              intent(in) :: prob_beta
        temperature = prob_beta * DPI * self%wsqsum(i, kstop) / (2._dp * real(self%pftsz, dp))
    end function temperature

    ! The pair's rings up to shell kstop before the rotation: the reference of the particle's half shifted by sref
    ! in its own axes, the particle shifted by sptcl in its own
    pure subroutine shifted_pair( self, iref, i, sref, sptcl, kstop, a, x )
        class(pftc_reference), intent(in)  :: self
        integer,               intent(in)  :: iref, i, kstop
        real(dp),              intent(in)  :: sref(2), sptcl(2)
        complex(dp),           intent(out) :: a(self%pftsz,self%kfromto(1):kstop), x(self%pftsz,self%kfromto(1):kstop)
        real(dp) :: arg
        integer  :: k, p, ih
        ih = merge(1, 2, self%l_even(i))
        do k = self%kfromto(1), kstop
            do p = 1, self%pftsz
                arg    = real(k, dp) * (self%ax(p) * sref(1) + self%ay(p) * sref(2))
                a(p,k) = self%refs(p,k,iref,ih) * cmplx(cos(arg), sin(arg), kind=dp)
                arg    = real(k, dp) * (self%ax(p) * sptcl(1) + self%ay(p) * sptcl(2))
                x(p,k) = self%ptcls(p,k,i) * cmplx(cos(arg), -sin(arg), kind=dp)
            enddo
        enddo
    end subroutine shifted_pair

    ! Per shell sum_p |CTF_p Rot(A)_p - X_p|^2 over the half ring, the reference ring a turned to grid rotation
    ! irot: entry p of the turned ring is entry p - irot + 1 of the full ring, whose second half is the conjugate
    ! of the first
    pure subroutine shell_sums( self, i, irot, kstop, a, x, shell )
        class(pftc_reference), intent(in)  :: self
        integer,               intent(in)  :: i, irot, kstop
        complex(dp),           intent(in)  :: a(self%pftsz,self%kfromto(1):kstop), x(self%pftsz,self%kfromto(1):kstop)
        real(dp),              intent(out) :: shell(self%kfromto(1):kstop)
        complex(dp) :: c
        integer     :: qs(self%pftsz), k, p, q, ir
        ir = irot
        if( self%plant == PFTC_REF_PLANT_ROTATION_OFF ) ir = irot + 1
        ! the turned ring's entries, the same on every shell
        do p = 1, self%pftsz
            qs(p) = modulo(p - ir, self%nrots) + 1
        enddo
        do k = self%kfromto(1), kstop
            shell(k) = 0._dp
            do p = 1, self%pftsz
                q = qs(p)
                if( q <= self%pftsz )then
                    c = self%ctfs(p,k,i) * a(q,k) - x(p,k)
                else
                    c = self%ctfs(p,k,i) * conjg(a(q-self%pftsz,k)) - x(p,k)
                endif
                shell(k) = shell(k) + real(c * conjg(c), dp)
            enddo
        enddo
    end subroutine shell_sums

    ! The pair's loss at grid rotation irot on the band up to kstop, the reference shifted by sref in its axes and
    ! the particle by sptcl in its own: sum_k w_k sum_p |CTF Rot(S A) - S' X|^2 over the particle's weighted power
    pure real(dp) function loss( self, iref, i, irot, sref, sptcl, kstop )
        class(pftc_reference), intent(in) :: self
        integer,               intent(in) :: iref, i, irot, kstop
        real(dp),              intent(in) :: sref(2), sptcl(2)
        complex(dp), allocatable :: a(:,:), x(:,:)
        real(dp),    allocatable :: shell(:)
        integer :: ih
        allocate(a(self%pftsz,self%kfromto(1):kstop), x(self%pftsz,self%kfromto(1):kstop), shell(self%kfromto(1):kstop))
        call self%shifted_pair(iref, i, sref, sptcl, kstop, a, x)
        call self%shell_sums(i, irot, kstop, a, x, shell)
        ih   = self%weights_half(i)
        loss = sum(self%wk(self%kfromto(1):kstop,ih) * shell) / self%wsqsum(i, kstop)
    end function loss

    ! the pair's loss at every grid rotation, as loss gives it
    pure subroutine row( self, iref, i, sref, sptcl, kstop, dists )
        class(pftc_reference), intent(in)  :: self
        integer,               intent(in)  :: iref, i, kstop
        real(dp),              intent(in)  :: sref(2), sptcl(2)
        real(dp),              intent(out) :: dists(self%nrots)
        complex(dp), allocatable :: a(:,:), x(:,:)
        real(dp),    allocatable :: shell(:)
        real(dp) :: wsq
        integer  :: ih, irot
        allocate(a(self%pftsz,self%kfromto(1):kstop), x(self%pftsz,self%kfromto(1):kstop), shell(self%kfromto(1):kstop))
        call self%shifted_pair(iref, i, sref, sptcl, kstop, a, x)
        ih  = self%weights_half(i)
        wsq = self%wsqsum(i, kstop)
        do irot = 1, self%nrots
            call self%shell_sums(i, irot, kstop, a, x, shell)
            dists(irot) = sum(self%wk(self%kfromto(1):kstop,ih) * shell) / wsq
        enddo
    end subroutine row

    ! The pair's keyed in-plane draw from a row: the variate of the scope, the particle's index and the reference,
    ! in single precision as every route takes it
    subroutine keyed_draw( self, scope, iptcl, iref, dists, temp, irot, dist, dmin )
        class(pftc_reference), intent(in)  :: self
        type(rnd_key),         intent(in)  :: scope
        integer,               intent(in)  :: iptcl, iref
        real(dp),              intent(in)  :: dists(self%nrots), temp
        integer,               intent(out) :: irot
        real(dp),              intent(out) :: dist, dmin
        real(dp) :: u
        u = real(real(rnd_keyed(rnd_draw_key(scope, iptcl, RND_FAM_INPL, reference=iref)), sp), dp)
        call reference_draw(self%nrots, dists, temp, u, irot, dist, dmin)
    end subroutine keyed_draw

    ! One entry of n drawn with p_r proportional to exp(-temp (d_r - d_min)): the first whose cumulative mass
    ! reaches u times the total
    pure subroutine reference_draw( n, dists, temp, u, which, dist, dmin )
        integer,  intent(in)  :: n
        real(dp), intent(in)  :: dists(n), temp, u
        integer,  intent(out) :: which
        real(dp), intent(out) :: dist, dmin
        real(dp) :: w(n), tgt, acc
        integer  :: r
        dmin  = minval(dists)
        w     = exp(-max(0._dp, temp) * (dists - dmin))
        tgt   = u * sum(w)
        acc   = 0._dp
        which = minloc(dists, dim=1)
        do r = 1, n
            acc = acc + w(r)
            if( acc >= tgt )then
                which = r
                exit
            endif
        enddo
        dist = dists(which)
    end subroutine reference_draw

    ! A particle's pool from its references' losses (nspace directions by nstates states) at temperature temp: the
    ! smallest leading set of the ascending losses holding the pool's quantile of exp(-temp (d - d_min)), at least
    ! twice projs_ns; with several states the same count divided over the states, each state's best
    pure subroutine reference_pool( nspace, nstates, dists, temp, projs_ns, pool )
        integer,              intent(in)  :: nspace, nstates, projs_ns
        real(dp),             intent(in)  :: dists(nspace*nstates), temp
        integer, allocatable, intent(out) :: pool(:)
        integer, allocatable :: order(:)
        real(dp) :: tot, acc
        integer  :: nrefs, ncand, nblk, k, s, nrow
        nrefs = nspace * nstates
        ! the references with a row, in every state
        nrow = nspace
        do s = 1, nstates
            nrow = min(nrow, count(dists((s-1)*nspace+1:s*nspace) < huge(tot)))
        enddo
        if( nrow < 1 )then
            allocate(pool(0))
            return
        endif
        call ascending(nrefs, dists, nrefs, order)
        tot = 0._dp
        do k = 1, nrefs
            if( .not. (dists(order(k)) < huge(tot)) ) exit
            tot = tot + exp(-max(0._dp, temp) * (dists(order(k)) - dists(order(1))))
        enddo
        acc   = 0._dp
        ncand = nrefs
        do k = 1, nrefs
            if( .not. (dists(order(k)) < huge(tot)) ) exit
            acc = acc + exp(-max(0._dp, temp) * (dists(order(k)) - dists(order(1))))
            if( acc >= real(JOINT_INPL_SCREEN_QUANTILE, dp) * tot )then
                ncand = k
                exit
            endif
        enddo
        ncand = min(nrefs, max(2 * projs_ns, ncand))
        if( nstates == 1 )then
            pool = order(1:min(ncand, nrow, PFTC_POOL_STATE_CAP))
            return
        endif
        nblk = min(nrow, min(nspace, (ncand + nstates - 1) / nstates), PFTC_POOL_STATE_CAP)
        allocate(pool(nblk*nstates))
        do s = 1, nstates
            call ascending(nspace, dists((s-1)*nspace+1:s*nspace), nblk, order)
            pool((s-1)*nblk+1:s*nblk) = order(1:nblk) + (s - 1) * nspace
        enddo
    end subroutine reference_pool

    ! the places of the nfirst smallest of n values in ascending order, the first place of equal values first
    pure subroutine ascending( n, vals, nfirst, order )
        integer,              intent(in)  :: n, nfirst
        real(dp),             intent(in)  :: vals(n)
        integer, allocatable, intent(out) :: order(:)
        logical :: taken(n)
        integer :: j
        allocate(order(nfirst))
        taken = .false.
        do j = 1, nfirst
            order(j)        = minloc(vals, dim=1, mask=.not. taken)
            taken(order(j)) = .true.
        enddo
    end subroutine ascending

    ! The pair's residual per shell at grid rotation irot and the reference's shift sref:
    ! sum_p |CTF Rot(S A) - X|^2 / (2 pftsz), from which the noise spectra are made
    pure subroutine residual( self, iref, i, irot, sref, sig )
        class(pftc_reference), intent(in)  :: self
        integer,               intent(in)  :: iref, i, irot
        real(dp),              intent(in)  :: sref(2)
        real(dp),              intent(out) :: sig(self%kfromto(1):self%kfromto(2))
        complex(dp), allocatable :: a(:,:), x(:,:)
        allocate(a(self%pftsz,self%kfromto(1):self%kfromto(2)), x(self%pftsz,self%kfromto(1):self%kfromto(2)))
        call self%shifted_pair(iref, i, sref, [0._dp,0._dp], self%kfromto(2), a, x)
        call self%shell_sums(i, irot, self%kfromto(2), a, x, sig)
        sig = sig / (2._dp * real(self%pftsz, dp))
    end subroutine residual

    ! The screen of a pair on a lattice about centre (the particle's axes): every shift of the lattice at every
    ! stride-th grid rotation on the band up to the lattice's last shell. The mode is the shift and rotation of the
    ! least loss - (log cell area - prior |shift|^2) / temp, the first of equals: node and irot from 1, its loss and
    ! that criterion. sdev is the spread of the lattice's shifts under exp(log area - prior |shift|^2 - temp_phys loss)
    ! times the count of cells a shift stands for
    subroutine screen( self, iref, i, lattice, centre, temp, temp_phys, prior, node, irot, loss, crit, sdev )
        class(pftc_reference),    intent(in)  :: self
        integer,                  intent(in)  :: iref, i
        type(pftc_shift_lattice), intent(in)  :: lattice
        real(dp),                 intent(in)  :: centre(2), temp, temp_phys, prior
        integer,                  intent(out) :: node, irot
        real(dp),                 intent(out) :: loss, crit, sdev
        real(dp), allocatable :: dists(:), rows(:,:), ct(:)
        real(dp) :: u(2), l, d0, base, w, mom(4)
        integer  :: m, r, nr, rmin
        nr = self%nrots / PFTC_SCREEN_ROT_STRIDE
        allocate(dists(self%nrots), rows(nr,lattice%nsh), ct(lattice%nsh))
        crit = huge(crit)
        base = huge(base)
        node = 0
        do m = 1, lattice%nsh
            u = real(lattice%sh(:,m), dp) + centre
            call self%row(iref, i, [0._dp,0._dp], u, lattice%kstop, dists)
            rows(:,m) = dists(1:self%nrots:PFTC_SCREEN_ROT_STRIDE)
            if( self%plant == PFTC_REF_PLANT_SCREEN_ROTATIONS )then
                rows(nr/2 - nr/4 + 1,m) = huge(1._dp)
                rows(nr/2 + nr/4 + 1,m) = huge(1._dp)
            endif
            ct(m)     = real(lattice%logarea(m), dp) - prior * sum(u * u)
            rmin      = minloc(rows(:,m), dim=1)
            l         = rows(rmin,m)
            d0        = l - ct(m) / temp
            if( d0 < crit )then
                crit = d0
                node = m
                irot = (rmin - 1) * PFTC_SCREEN_ROT_STRIDE + 1
                loss = l
            endif
            base = min(base, l - ct(m) / temp_phys)
        enddo
        mom = 0._dp
        do m = 1, lattice%nsh
            do r = 1, nr
                if( rows(r,m) > 0.1_dp * huge(1._dp) ) cycle
                w   = exp(ct(m) + real(lattice%logmult(m), dp) - (rows(r,m) - base) * temp_phys)
                mom = mom + w * [1._dp, real(lattice%sh(1,m), dp), real(lattice%sh(2,m), dp), real(sum(lattice%sh(:,m)**2), dp)]
            enddo
        enddo
        sdev = 0._dp
        if( mom(1) > 0._dp ) sdev = sqrt(max(0._dp, mom(4) / mom(1) - sum((mom(2:3) / mom(1))**2)))
        deallocate(dists, rows, ct)
    end subroutine screen

    ! the pair's loss on the whole band at grid rotation irot and the particle's shift u, with its slope and its
    ! curvature (xx, xy, yy) in the shift
    pure subroutine loss_slope( self, iref, i, irot, u, val, slope, curv )
        class(pftc_reference), intent(in)  :: self
        integer,               intent(in)  :: iref, i, irot
        real(dp),              intent(in)  :: u(2)
        real(dp),              intent(out) :: val, slope(2), curv(3)
        complex(dp) :: g, v, c
        real(dp)    :: wsq, a(2), arg, t
        integer     :: k, p, q, ih, iw
        ih    = merge(1, 2, self%l_even(i))
        iw    = self%weights_half(i)
        wsq   = self%wsqsum(i, self%kfromto(2))
        val   = 0._dp
        slope = 0._dp
        curv  = 0._dp
        do k = self%kfromto(1), self%kfromto(2)
            do p = 1, self%pftsz
                q = modulo(p - irot, self%nrots) + 1
                if( q <= self%pftsz )then
                    g = self%refs(q,k,iref,ih)
                else
                    g = conjg(self%refs(q-self%pftsz,k,iref,ih))
                endif
                a   = real(k, dp) * [self%ax(p), self%ay(p)]
                arg = sum(a * u)
                v   = self%ptcls(p,k,i) * cmplx(cos(arg), -sin(arg), kind=dp)
                c   = self%ctfs(p,k,i) * g - v
                val = val + self%wk(k,iw) * real(c * conjg(c), dp)
                ! the cross term -2 w CTF Re(v conj(g)) alone depends on the shift
                t     = -2._dp * self%wk(k,iw) * self%ctfs(p,k,i)
                slope = slope + t * a * aimag(v * conjg(g))
                curv  = curv - t * real(v * conjg(g), dp) * [a(1)*a(1), a(1)*a(2), a(2)*a(2)]
            enddo
        enddo
        val   = val / wsq
        slope = slope / wsq
        curv  = curv / wsq
    end subroutine loss_slope

    ! The fit of a screened pair on the whole band, from the particle's shift s0 and grid rotation irot0. First nine
    ! shifts half a lattice spacing apart about s0 at five rotations nfives times over: the rotation of the least
    ! value keeps its nine, a least-squares quadratic through them gives a step held to its reach of the best of the
    ! nine. Then passes of one step each: the loss's slope and curvature at three rotations, the step of the least
    ! predicted loss, held to its reach. The shift stays within radius. loss is the loss at the end
    subroutine fit( self, iref, i, step, radius, nfives, s0, irot0, loss, irot, shift )
        class(pftc_reference), intent(in)  :: self
        integer,               intent(in)  :: iref, i, nfives, irot0
        real(dp),              intent(in)  :: step, radius, s0(2)
        real(dp),              intent(out) :: loss, shift(2)
        integer,               intent(out) :: irot
        real(dp) :: h, f9(0:8), b9(0:8), best1, lo, gx, gy, xx, yy, xy, det, dl(2), nd(2), s(2), val, slope(2), curv(3)
        real(dp) :: best, pv, bs(2), len
        integer  :: jc, bj, ig, d, j, ia, ib, ibest, ipass, bd
        h     = real(PFTC_FIT_NODE_STEP, dp) * step
        s     = s0
        jc    = irot0 - 1
        best1 = huge(best1)
        bj    = jc
        b9    = 0._dp
        do ig = 0, nfives - 1
            do d = 0, 4
                j = jc - (5 * nfives - 1) / 2 + 5 * ig + d
                do ib = -1, 1
                    do ia = -1, 1
                        f9((ib+1)*3 + ia+1) = self%loss(iref, i, modulo(j, self%nrots) + 1, [0._dp,0._dp],&
                            &s + h * [real(ia, dp), real(ib, dp)], self%kfromto(2))
                    enddo
                enddo
                lo = minval(f9)
                if( lo < best1 )then
                    best1 = lo
                    bj    = j
                    b9    = f9
                endif
            enddo
        enddo
        jc    = bj
        gx    = (b9(2) + b9(5) + b9(8) - b9(0) - b9(3) - b9(6)) / 6._dp
        gy    = (b9(6) + b9(7) + b9(8) - b9(0) - b9(1) - b9(2)) / 6._dp
        xx    = (b9(0) + b9(2) + b9(3) + b9(5) + b9(6) + b9(8) - 2._dp * (b9(1) + b9(4) + b9(7))) / 3._dp
        yy    = (b9(0) + b9(1) + b9(2) + b9(6) + b9(7) + b9(8) - 2._dp * (b9(3) + b9(4) + b9(5))) / 3._dp
        xy    = (b9(8) + b9(0) - b9(2) - b9(6)) / 4._dp
        det   = xx * yy - xy * xy
        ibest = minloc(b9, dim=1) - 1
        nd    = [real(modulo(ibest, 3) - 1, dp), real(ibest / 3 - 1, dp)]
        dl    = nd
        if( det > 0._dp .and. xx > 0._dp ) dl = [-(yy * gx - xy * gy), -(xx * gy - xy * gx)] / det
        dl  = max(nd - real(PFTC_FIT_QUAD_REACH, dp), min(nd + real(PFTC_FIT_QUAD_REACH, dp), dl))
        s   = s + h * dl
        len = sqrt(sum(s * s))
        if( len > radius ) s = s * radius / len
        do ipass = 1, PFTC_FIT_NPASS
            best = huge(best)
            bd   = 0
            bs   = 0._dp
            do d = -1, 1
                call self%loss_slope(iref, i, modulo(jc + d, self%nrots) + 1, s, val, slope, curv)
                det = curv(1) * curv(3) - curv(2) * curv(2)
                dl  = 0._dp
                if( det > 0._dp .and. curv(1) > 0._dp )then
                    dl = [-(curv(3) * slope(1) - curv(2) * slope(2)), -(curv(1) * slope(2) - curv(2) * slope(1))] / det
                endif
                len = sqrt(sum(dl * dl))
                if( len > real(PFTC_FIT_STEP_REACH, dp) * h ) dl = dl * real(PFTC_FIT_STEP_REACH, dp) * h / len
                pv = val + sum(dl * slope) + 0.5_dp * (curv(1) * dl(1)**2 + 2._dp * curv(2) * dl(1) * dl(2) + curv(3) * dl(2)**2)
                if( pv < best )then
                    best = pv
                    bd   = d
                    bs   = dl
                endif
            enddo
            jc  = jc + bd
            s   = s + bs
            len = sqrt(sum(s * s))
            if( len > radius ) s = s * radius / len
        enddo
        irot  = modulo(jc, self%nrots) + 1
        shift = s
        loss  = self%loss(iref, i, irot, [0._dp,0._dp], s, self%kfromto(2))
    end subroutine fit

    ! ===== a prepared image's polar transform, an observation's insertion =====

    ! the interpolation kernel in double: I0(beta sqrt(1 - (2x/W)^2)) / W inside the window of width W, the
    ! modified Bessel function by its power series
    pure real(dp) function kernel_weight( x ) result( w )
        real(dp), intent(in) :: x
        real(dp) :: width, beta, arg, term, q
        integer  :: m
        width = 2._dp * real(KBWINSZ, dp)
        w     = 0._dp
        if( abs(x) > 0.5_dp * width ) return
        beta = DPI * sqrt((width / real(KBALPHA, dp))**2 * (real(KBALPHA, dp) - 0.5_dp)**2 - 0.8_dp)
        arg  = beta * sqrt(max(0._dp, 1._dp - (2._dp * x / width)**2))
        q    = 0.25_dp * arg * arg
        term = 1._dp
        w    = 1._dp
        do m = 1, 200
            term = term * q / real(m * m, dp)
            w    = w + term
            if( term < 1.e-17_dp * w ) exit
        enddo
        w = w / width
    end function kernel_weight

    ! the three kernel weights about loc of a window that starts at the lattice point lo, summing to one
    pure function window_weights( lo, loc ) result( w )
        integer,  intent(in) :: lo
        real(dp), intent(in) :: loc
        real(dp) :: w(3)
        integer  :: t
        do t = 1, 3
            w(t) = kernel_weight(real(lo + t - 1, dp) - loc)
        enddo
        w = w / sum(w)
    end function window_weights

    ! The polar transform of a prepared image of n by n pixels, its centre at pixel n/2+1, padded already: for bin
    ! i of pftsz and shell k the kernel-weighted sum of the nine transform values about (sin, -cos)(angle) times the
    ! padding times k. The transform is the direct sum over the pixels divided by their number. A window that
    ! passes the lattice's last column takes the first, as the host's does.
    subroutine reference_polarize( n, img, pftsz, kfromto, pft )
        integer,     intent(in)  :: n, pftsz, kfromto(2)
        real(dp),    intent(in)  :: img(n,n)
        complex(dp), intent(out) :: pft(pftsz,kfromto(1):kfromto(2))
        complex(dp), allocatable :: ft(:,:), half(:,:), ph(:,:)
        complex(dp) :: acc
        real(dp)    :: x, y, wx(3), wy(3), arg, theta
        integer     :: nh, h, k, i, kk, ix, l, m, h0, k0, ht, kt
        nh = n / 2
        allocate(ft(-nh:nh,-nh:nh-1), half(-nh:nh,n), ph(-nh:nh,n))
        do ix = 1, n
            do h = -nh, nh
                arg      = -DTWOPI * real(h, dp) * real(ix - 1 - nh, dp) / real(n, dp)
                ph(h,ix) = cmplx(cos(arg), sin(arg), kind=dp)
            enddo
        enddo
        ! along the first axis, then along the second
        do ix = 1, n
            do h = -nh, nh
                half(h,ix) = sum(img(:,ix) * ph(h,:))
            enddo
        enddo
        do k = -nh, nh - 1
            do h = -nh, nh
                ft(h,k) = sum(half(h,:) * ph(k,:)) / real(n, dp)**2
            enddo
        enddo
        do kk = kfromto(1), kfromto(2)
            do i = 1, pftsz
                theta = real(i - 1, dp) * DPI / real(pftsz, dp)
                x     =  sin(theta) * real(OSMPL_PAD_FAC * kk, dp)
                y     = -cos(theta) * real(OSMPL_PAD_FAC * kk, dp)
                h0    = nint(x) - 1
                k0    = nint(y) - 1
                wx    = window_weights(h0, x)
                wy    = window_weights(k0, y)
                acc   = cmplx(0._dp, 0._dp, kind=dp)
                do m = 1, 3
                    kt = k0 + m - 1
                    if( kt > nh - 1 ) kt = kt - n
                    if( kt < -nh    ) kt = kt + n
                    do l = 1, 3
                        ht = h0 + l - 1
                        if( ht > nh ) ht = ht - n - 1
                        acc = acc + wx(l) * wy(m) * ft(ht,kt)
                    enddo
                enddo
                pft(i,kk) = acc * real(OSMPL_PAD_FAC**2, dp)
            enddo
        enddo
        deallocate(ft, half, ph)
    end subroutine reference_polarize

    ! The transform of a real image of n by n pixels with its centre at pixel n/2+1, the direct sum over the pixels
    ! divided by their number: f(h,k) for h from 0 to n/2 and k from -n/2 to n/2-1
    subroutine centred_transform( n, img, f )
        integer,     intent(in)  :: n
        real(dp),    intent(in)  :: img(n,n)
        complex(dp), intent(out) :: f(0:n/2,-n/2:n/2-1)
        complex(dp), allocatable :: half(:,:), ph(:,:)
        real(dp) :: arg
        integer  :: h, k, ix
        allocate(half(0:n/2,n), ph(-n/2:n/2,n))
        do ix = 1, n
            do h = -n/2, n/2
                arg      = -DTWOPI * real(h, dp) * real(ix - 1 - n/2, dp) / real(n, dp)
                ph(h,ix) = cmplx(cos(arg), sin(arg), kind=dp)
            enddo
        enddo
        do ix = 1, n
            do h = 0, n/2
                half(h,ix) = sum(img(:,ix) * ph(h,:))
            enddo
        enddo
        do k = -n/2, n/2 - 1
            do h = 0, n/2
                f(h,k) = sum(half(h,:) * ph(k,:)) / real(n, dp)**2
            enddo
        enddo
        deallocate(half, ph)
    end subroutine centred_transform

    ! The real image of n by n pixels, its centre at pixel n/2+1, that a half transform a(h,k) (h from 0 to n/2, k
    ! from -n/2 to n/2-1) stands for when each coefficient with h strictly between counts with its mate: the real
    ! part of the sum, not divided
    subroutine centred_image( n, a, img )
        integer,     intent(in)  :: n
        complex(dp), intent(in)  :: a(0:n/2,-n/2:n/2-1)
        real(dp),    intent(out) :: img(n,n)
        complex(dp), allocatable :: half(:,:), ph(:,:)
        real(dp) :: arg, c
        integer  :: h, ix, iy
        allocate(half(0:n/2,n), ph(-n/2:n/2,n))
        do ix = 1, n
            do h = -n/2, n/2
                arg      = DTWOPI * real(h, dp) * real(ix - 1 - n/2, dp) / real(n, dp)
                ph(h,ix) = cmplx(cos(arg), sin(arg), kind=dp)
            enddo
        enddo
        do iy = 1, n
            do h = 0, n/2
                half(h,iy) = sum(a(h,:) * ph(-n/2:n/2-1,iy))
            enddo
        enddo
        do iy = 1, n
            do ix = 1, n
                img(ix,iy) = 0._dp
                do h = 0, n/2
                    c = 2._dp
                    if( h == 0 .or. h == n/2 ) c = 1._dp
                    img(ix,iy) = img(ix,iy) + c * real(half(h,iy) * ph(h,ix), dp)
                enddo
            enddo
        enddo
        deallocate(half, ph)
    end subroutine centred_image

    ! The transfer function's value at squared frequency s2 and angle ang for the numbers q of a particle (the
    ! wavelength, half its square times the spherical aberration, the defoci's sum and difference, the
    ! astigmatism's angle, the phase shift, the amplitude contrast's phase: q(3) to q(9))
    pure real(dp) function reference_ctf( q, s2, ang ) result( c )
        real(dp), intent(in) :: q(12), s2, ang
        real(dp) :: df
        df = 0.5_dp * (q(5) + cos(2._dp * (ang - q(7))) * q(6))
        c  = sin(DPI * q(3) * s2 * (df - q(4) * s2) + q(8) + q(9))
    end function reference_ctf

    ! A raw particle image of box by box pixels prepared in double, as the host's chain does it. Its noise region's
    ! mean and deviation normalise it; its transform is cropped to nc. The alignment image takes the shift's phase
    ! (q(1), q(2) a step of h and k) and, where q(10) is one, loses the transfer function's sign; it is masked at
    ! radius q(11) with a cosine edge of edge pixels against the mean outside, set in a box of twice the size on
    ! its border's mean, and sampled on the rings: pft, with the transfer function's magnitude ctfabs there (one
    ! where q(10) is zero). The observation is the cropped image without shift or sign, tapered over edge pixels:
    ! plane is its transform with the centre at the origin (an uncropped image is tapered first and normalised
    ! after, as the host does it). cmin is the transfer function's least magnitude over the coefficients whose
    ! sign is taken out: at zero to rounding a sign may fall either way
    subroutine reference_prepare( box, nc, img, noise, q, edge, pftsz, kfromto, pft, ctfabs, plane, cmin )
        integer,     intent(in)  :: box, nc, edge, pftsz, kfromto(2)
        real(dp),    intent(in)  :: img(box,box), q(12)
        logical,     intent(in)  :: noise(box,box)
        complex(dp), intent(out) :: pft(pftsz,kfromto(1):kfromto(2)), plane(0:nc/2,-nc/2:nc/2-1)
        real(dp),    intent(out) :: ctfabs(pftsz,kfromto(1):kfromto(2)), cmin
        complex(dp), allocatable :: f(:,:), a(:,:), o(:,:)
        real(dp),    allocatable :: y(:,:), z(:,:), w(:,:), pd(:,:), t(:,:)
        real(dp) :: mean, var, sdev, arg, ang, ave, rad, maxrad, width, r0, r2, e, v, edge_mean, theta, x, yy, s0, s1
        real(dp) :: ai, aj, am, sm, cnt, cv
        integer  :: npix, h, k, m, i, j, np, wb, nb, kk, mm
        ! the noise region's mean and deviation
        npix = count(noise)
        mean = 0._dp
        sdev = 1._dp
        if( npix > 1 )then
            mean = sum(img, mask=noise) / real(npix, dp)
            var  = sum((img - mean)**2, mask=noise) / real(npix - 1, dp)
            if( var > 0._dp ) sdev = sqrt(var)
        endif
        allocate(y(box,box), f(0:box/2,-box/2:box/2-1), a(0:nc/2,-nc/2:nc/2-1), o(0:nc/2,-nc/2:nc/2-1), z(nc,nc), w(nc,nc))
        y = (img - mean) / sdev
        call centred_transform(box, y, f)
        ! the crop, with the shift's phase and without the transfer function's sign
        cmin = 1._dp
        do k = -nc/2, nc/2 - 1
            do h = 0, nc/2
                arg    = real(h, dp) * q(1) + real(k, dp) * q(2)
                a(h,k) = f(h,k) * cmplx(cos(arg), sin(arg), kind=dp)
                o(h,k) = f(h,k)
                if( nint(q(10)) == 1 )then
                    ang = 0._dp
                    if( h /= 0 .or. k /= 0 ) ang = atan2(real(k, dp), real(h, dp))
                    cv   = reference_ctf(q, (real(h, dp)**2 + real(k, dp)**2) / real(nc, dp)**2, ang)
                    cmin = min(cmin, abs(cv))
                    if( cv < 0._dp ) a(h,k) = -a(h,k)
                endif
            enddo
        enddo
        call centred_image(nc, a, z)
        call centred_image(nc, o, w)
        ! the soft mask against the mean outside its radius
        rad    = q(11)
        maxrad = 0.5_dp * real(min(nint(2._dp * (rad + real(edge, dp))), nc), dp)
        width  = 2._dp * (maxrad - rad)
        r0     = maxrad - width
        ave    = 0._dp
        np     = 0
        do j = 1, nc
            do i = 1, nc
                r2 = real(i - 1 - nc/2, dp)**2 + real(j - 1 - nc/2, dp)**2
                if( r2 > rad * rad )then
                    ave = ave + z(i,j)
                    np  = np + 1
                endif
            enddo
        enddo
        if( np > 0 ) ave = ave / real(np, dp)
        do j = 1, nc
            do i = 1, nc
                r2 = real(i - 1 - nc/2, dp)**2 + real(j - 1 - nc/2, dp)**2
                if( r2 >= maxrad * maxrad )then
                    e = 0._dp
                else if( r2 <= r0 * r0 )then
                    e = 1._dp
                else
                    e = 0.5_dp * (cos((sqrt(r2) - r0) / width * DPI) + 1._dp)
                endif
                v = z(i,j)
                if( e < 1.e-4_dp )then
                    v = ave
                else if( e < 1._dp - 1.e-4_dp )then
                    v = e * v + (1._dp - e) * ave
                endif
                z(i,j) = v
            enddo
        enddo
        ! the padded box on the masked border's mean
        wb        = min(max(1, edge / 2), nc / 2)
        edge_mean = 0._dp
        nb        = 0
        do j = 1, nc
            do i = 1, nc
                if( i > wb .and. i <= nc - wb .and. j > wb .and. j <= nc - wb ) cycle
                edge_mean = edge_mean + z(i,j)
                nb        = nb + 1
            enddo
        enddo
        edge_mean = edge_mean / real(nb, dp)
        allocate(pd(OSMPL_PAD_FAC*nc,OSMPL_PAD_FAC*nc), source=edge_mean)
        m = (OSMPL_PAD_FAC * nc - nc) / 2
        pd(m+1:m+nc,m+1:m+nc) = z
        call reference_polarize(OSMPL_PAD_FAC * nc, pd, pftsz, kfromto, pft)
        do kk = kfromto(1), kfromto(2)
            do i = 1, pftsz
                theta = real(i - 1, dp) * DPI / real(pftsz, dp)
                x     =  sin(theta) * real(kk, dp)
                yy    = -cos(theta) * real(kk, dp)
                ctfabs(i,kk) = 1._dp
                if( nint(q(10)) > 0 ) ctfabs(i,kk) = abs(reference_ctf(q, (x * x + yy * yy) / real(nc, dp)**2, atan2(yy, x)))
            enddo
        enddo
        ! the observation: tapered; an uncropped one from the raw image, normalised after
        allocate(t(nc,nc))
        if( nc == box )then
            w = img
            call taper(w, t)
            mean = 0._dp
            sdev = 1._dp
            if( npix > 1 )then
                mean = sum(t, mask=noise) / real(npix, dp)
                var  = sum((t - mean)**2, mask=noise) / real(npix - 1, dp)
                if( var > 0._dp ) sdev = sqrt(var)
            endif
            t = (t - mean) / sdev
        else
            call taper(w, t)
        endif
        call centred_transform(nc, t, plane)
        deallocate(y, f, a, o, z, w, pd, t)

    contains

        ! half the opposite edges' difference taken off either edge, rows first
        subroutine taper( w, t )
            real(dp), intent(in)  :: w(nc,nc)
            real(dp), intent(out) :: t(nc,nc)
            do j = 1, nc
                do i = 1, nc
                    v  = w(i,j)
                    ai = ramp(i)
                    aj = ramp(j)
                    if( ai /= 0._dp )then
                        sm  = 0._dp
                        cnt = 0._dp
                        do mm = max(1, j - 1), min(nc, j + 1)
                            sm  = sm + w(1,mm) - w(nc,mm)
                            cnt = cnt + 1._dp
                        enddo
                        v = v - ai * 0.5_dp * sm / cnt
                    endif
                    if( aj /= 0._dp )then
                        s0  = 0.25_dp * ((w(1,1) - w(nc,1)) + (w(1,2) - w(nc,2)))
                        s1  = 0.25_dp * ((w(1,nc-1) - w(nc,nc-1)) + (w(1,nc) - w(nc,nc)))
                        sm  = 0._dp
                        cnt = 0._dp
                        do mm = max(1, i - 1), min(nc, i + 1)
                            am  = ramp(mm)
                            sm  = sm + (w(mm,1) - am * s0) - (w(mm,nc) - am * s1)
                            cnt = cnt + 1._dp
                        enddo
                        v = v - aj * 0.5_dp * sm / cnt
                    endif
                    t(i,j) = v
                enddo
            enddo
        end subroutine taper

        ! the taper's weight at pixel p of a row: one at the first pixel falling to none past the edge, its negative
        ! rising towards the last
        pure real(dp) function ramp( p )
            integer, intent(in) :: p
            ramp = 0._dp
            if( p <= edge )then
                ramp = real(edge - p + 1, dp) / real(edge, dp)
            else if( p > nc - edge )then
                ramp = -real(edge + p - nc, dp) / real(edge, dp)
            endif
        end function ramp

    end subroutine reference_prepare

    ! One observation's plane into a periodic lattice of npd points a side, indices -npd/2 to npd/2-1: sample (h,k)
    ! of the disk of radius r goes to the padding times (h,k,0) turned by rot and by each symmetry operator, spread
    ! over the 27 lattice points about it with the kernel's weights; b takes the value times the padding cubed, d
    ! the weight's value. Both are added to.
    subroutine reference_insert( npd, r, rot, nsym, symmats, bvals, dvals, b, d )
        integer,     intent(in)    :: npd, r, nsym
        real(dp),    intent(in)    :: rot(3,3), symmats(3,3,nsym), dvals(-r:r,-r:r)
        complex(dp), intent(in)    :: bvals(-r:r,-r:r)
        complex(dp), intent(inout) :: b(-npd/2:npd/2-1,-npd/2:npd/2-1,-npd/2:npd/2-1)
        real(dp),    intent(inout) :: d(-npd/2:npd/2-1,-npd/2:npd/2-1,-npd/2:npd/2-1)
        real(dp) :: rg(3,3), loc(3), w(3,3), wt, scale
        integer  :: g, h, k, j, i0(3), di, dj, dk, hh, kk, mm
        scale = real(OSMPL_PAD_FAC, dp)**3
        do g = 1, nsym
            rg = matmul(rot, symmats(:,:,g))
            do h = -r, r
                do k = -r, r
                    if( h * h + k * k > r * r ) cycle
                    do j = 1, 3
                        loc(j) = real(OSMPL_PAD_FAC, dp) * (real(h, dp) * rg(1,j) + real(k, dp) * rg(2,j))
                        i0(j)  = nint(loc(j)) - 1
                        w(:,j) = window_weights(i0(j), loc(j))
                    enddo
                    do dk = 1, 3
                        mm = modulo(i0(3) + dk - 1 + npd / 2, npd) - npd / 2
                        do dj = 1, 3
                            kk = modulo(i0(2) + dj - 1 + npd / 2, npd) - npd / 2
                            do di = 1, 3
                                hh = modulo(i0(1) + di - 1 + npd / 2, npd) - npd / 2
                                wt = w(di,1) * w(dj,2) * w(dk,3)
                                b(hh,kk,mm) = b(hh,kk,mm) + wt * scale * bvals(h,k)
                                d(hh,kk,mm) = d(hh,kk,mm) + wt * dvals(h,k)
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
    end subroutine reference_insert

    ! ===== the planted calculators =====

    ! The calculator of spec, memoised and ready to score; the caller sets the draws' scope. The object is a target:
    ! the calculator points at its spectra.
    subroutine new_planted( self, spec, nthr )
        class(pftc_planted), target, intent(inout) :: self
        type(pftc_planted_spec),     intent(in)    :: spec
        integer,                     intent(in)    :: nthr
        class(cmdline),    allocatable :: cline
        class(sp_project), allocatable :: spproj
        complex(sp),       allocatable :: pft(:,:), ring(:,:), turned(:,:), halves(:,:,:)
        real(sp),          allocatable :: ctfmat(:,:)
        real(dp),          allocatable :: ax(:,:), ay(:,:)
        real    :: dfx, rho, phi, sdev
        integer :: pftsz, iref, ieo, i, k, p, ih, interpklim
        call self%kill
        self%nrefs  = spec%nspace * spec%nstates
        self%nptcls = spec%nptcls
        allocate(cline, self%p, self%calc, spproj)
        call cline%set('box',      real(spec%box))
        call cline%set('box_crop', real(spec%box_crop))
        call cline%set('smpd',     spec%smpd)
        call cline%set('mskdiam',  2. * spec%msk_crop * spec%smpd * real(spec%box) / real(spec%box_crop))
        call cline%set('nspace',   real(spec%nspace))
        call cline%set('nstates',  real(spec%nstates))
        call cline%set('nptcls',   real(spec%nptcls))
        call cline%set('nthr',     real(nthr))
        call cline%set('trs',      spec%trs)
        call cline%set('ctf',      trim(spec%ctf))
        call cline%set('objfun',   'euclid')
        call self%p%new(cline, silent=.true.)
        call set_fixed_seed(spec%seed)
        call self%calc%new(self%p, self%nrefs, [1,spec%nptcls], spec%kfromto)
        pftsz      = self%calc%get_pftsz()
        interpklim = spec%box_crop / 2
        associate( k1 => spec%kfromto(1), k2 => spec%kfromto(2) )
            allocate(pft(pftsz,k1:interpklim), ring(pftsz,k1:k2), turned(pftsz,k1:k2), ctfmat(pftsz,k1:k2),&
                &ax(pftsz,k1:k2), ay(pftsz,k1:k2), self%sigma2(k1:k2,2), self%true_ref(spec%nptcls),&
                &self%true_rot(spec%nptcls), self%true_shift(2,spec%nptcls))
            pft = cmplx(0., 0., kind=sp)
            allocate(halves(pftsz,k1:k2,2))
            do iref = 1, self%nrefs
                call scatterer_rings(pftsz, k1, k2, spec%box_crop, spec%msk_crop, halves)
                do ieo = 1, 2
                    pft(:,k1:k2) = halves(:,:,ieo)
                    call self%calc%set_ref_pft(iref, pft, iseven=(ieo == 1))
                enddo
            enddo
            deallocate(halves)
            do k = k1, k2
                self%sigma2(k,1) = spec%noise * (0.05 + exp(-real(k) / (0.5 * PLANT_FALLOFF)))
                self%sigma2(k,2) = (1.02 + 0.01 * real(k - k1)) * self%sigma2(k,1)
            enddo
            do i = 1, spec%nptcls
                call self%calc%set_eo(i, mod(i,2) == 1)
            enddo
            ! every particle's transfer function through the project, as a pass makes it
            if( trim(spec%ctf) /= 'no' )then
                call spproj%os_stk%new(1, is_ptcl=.false.)
                call spproj%os_stk%set(1, 'fromp',      1)
                call spproj%os_stk%set(1, 'top',        spec%nptcls)
                call spproj%os_stk%set(1, 'nptcls_stk', spec%nptcls)
                call spproj%os_stk%set(1, 'box',        spec%box)
                call spproj%os_stk%set(1, 'smpd',       spec%smpd)
                call spproj%os_stk%set(1, 'ctf',        trim(spec%ctf))
                call spproj%os_stk%set(1, 'kv',         300.)
                call spproj%os_stk%set(1, 'cs',         2.7)
                call spproj%os_stk%set(1, 'fraca',      0.1)
                call spproj%os_ptcl3D%new(spec%nptcls, is_ptcl=.true.)
                do i = 1, spec%nptcls
                    dfx = 0.8 + 1.7 * ran3()
                    call spproj%os_ptcl3D%set(i, 'stkind', 1)
                    call spproj%os_ptcl3D%set(i, 'indstk', i)
                    call spproj%os_ptcl3D%set(i, 'dfx',    dfx)
                    call spproj%os_ptcl3D%set(i, 'dfy',    dfx + 0.05 + 0.1 * ran3())
                    call spproj%os_ptcl3D%set(i, 'angast', 180. * ran3())
                    call spproj%os_ptcl3D%set_state(i, 1)
                enddo
                call self%calc%create_polar_absctfmats(spproj, 'ptcl3D')
            endif
            call shift_args(pftsz, spec%kfromto, spec%box, ax, ay)
            ctfmat = 1.
            do i = 1, spec%nptcls
                ih                   = merge(1, 2, mod(i,2) == 1)
                self%true_ref(i)     = 1 + mod(7 * i, self%nrefs)
                self%true_rot(i)     = 1 + min(2 * pftsz - 1, int(ran3() * real(2 * pftsz)))
                rho                  = 0.8 * spec%trs * sqrt(ran3())
                phi                  = 2. * real(DPI) * ran3()
                self%true_shift(:,i) = [rho * cos(phi), rho * sin(phi)]
                call self%calc%get_ref_pft(self%true_ref(i), ih == 1, ring)
                ring = ring * cmplx(cos(ax * self%true_shift(1,i) + ay * self%true_shift(2,i)),&
                    &sin(ax * self%true_shift(1,i) + ay * self%true_shift(2,i)), kind=sp)
                call rotate_half_ring(pftsz, k2 - k1 + 1, ring, self%true_rot(i), turned)
                if( self%calc%is_with_ctf() ) call self%calc%get_ptcl_ctfmat(i, ctfmat)
                do k = k1, k2
                    sdev = sqrt(self%sigma2(k,ih))
                    do p = 1, pftsz
                        pft(p,k) = ctfmat(p,k) * turned(p,k) + sdev * cmplx(gasdev(), gasdev(), kind=sp)
                    enddo
                enddo
                call self%calc%set_ptcl_pft(i, pft)
            enddo
        end associate
        call self%calc%assign_sigma2_noise(self%sigma2)
        call self%calc%memoize_refs
        call self%calc%memoize_ptcls
        call spproj%kill
        call cline%kill
        deallocate(spproj, cline, pft, ring, turned, ctfmat, ax, ay)
    end subroutine new_planted

    subroutine kill_planted( self )
        class(pftc_planted), intent(inout) :: self
        if( allocated(self%calc) )then
            call self%calc%kill
            deallocate(self%calc)
        endif
        if( allocated(self%p)          ) deallocate(self%p)
        if( allocated(self%sigma2)     ) deallocate(self%sigma2)
        if( allocated(self%true_ref)   ) deallocate(self%true_ref)
        if( allocated(self%true_rot)   ) deallocate(self%true_rot)
        if( allocated(self%true_shift) ) deallocate(self%true_shift)
        self%nrefs  = 0
        self%nptcls = 0
    end subroutine kill_planted

    ! A reference's two halves on rings of pftsz angles and shells k1:k2: the transform of point scatterers drawn
    ! inside the mask of radius msk in a box of box pixels, of unit scale falling with the shell. A ring then holds
    ! the angular orders of an object of that radius and no more. The odd half's scatterers weigh a tenth apart
    subroutine scatterer_rings( pftsz, k1, k2, box, msk, halves )
        integer,     intent(in)  :: pftsz, k1, k2, box
        real,        intent(in)  :: msk
        complex(sp), intent(out) :: halves(pftsz,k1:k2,2)
        real        :: sx(PLANT_NSCATTER), sy(PLANT_NSCATTER), sa(PLANT_NSCATTER,2), rho, phi, amp
        real(dp)    :: theta, arg
        complex(dp) :: acc
        integer     :: j, ieo, k, p
        do j = 1, PLANT_NSCATTER
            rho     = msk * sqrt(ran3())
            phi     = 2. * real(DPI) * ran3()
            sx(j)   = rho * cos(phi)
            sy(j)   = rho * sin(phi)
            sa(j,1) = 2. * ran3() - 1.
            sa(j,2) = sa(j,1) + 0.1 * (2. * ran3() - 1.)
        enddo
        do ieo = 1, 2
            do k = k1, k2
                amp = exp(-real(k) / PLANT_FALLOFF) * sqrt(3. / real(PLANT_NSCATTER))
                do p = 1, pftsz
                    theta = real(p-1, dp) * DPI / real(pftsz, dp)
                    acc   = cmplx(0._dp, 0._dp, kind=dp)
                    do j = 1, PLANT_NSCATTER
                        arg = -DTWOPI * real(k, dp) * (sin(theta) * real(sx(j), dp) - cos(theta) * real(sy(j), dp)) / real(box, dp)
                        acc = acc + real(sa(j,ieo), dp) * cmplx(cos(arg), sin(arg), kind=dp)
                    enddo
                    halves(p,k,ieo) = amp * cmplx(acc, kind=sp)
                enddo
            enddo
        enddo
    end subroutine scatterer_rings

end module simple_test_pftc_ref_fixture
