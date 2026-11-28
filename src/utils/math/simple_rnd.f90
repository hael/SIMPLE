!@descr: random number generation module
module simple_rnd
use simple_defs
use simple_error,  only: simple_exception
use simple_syslib, only: get_process_id
use omp_lib,       only: omp_in_parallel
use, intrinsic :: iso_fortran_env, only: int64
implicit none

public :: get_rnd_state, put_rnd_state
public :: seed_rnd, seed_rnd_fixed, ran3, ran3arr, randn, multinomal, greedy_sampling, gasdev, irnd_uni, irnd_uni_pair
public :: irnd_gasdev, rnd_4dim_sphere_pnt, shcloc, mnorm_smp, r8po_fa, rnd_inds
public :: shuffle, partial_shuffle, has_global_seed, poisson_rnd
public :: rnd_key, rnd_keyed, rnd_keyed_int, rnd_keyed_partial_shuffle
public :: RND_KEYED_VERSION
public :: rnd_run_seed, ensure_run_seed, set_run_seed, unset_run_seed, rnd_scope_key, rnd_draw_key
public :: RND_FAM_SAMPLE, RND_FAM_INPL, RND_FAM_DISK, RND_FAM_CAND, RND_FAM_ASSIGN, RND_FAM_DIAG, RND_FAM_INPLQ
public :: RND_PROG_REFINE3D, RND_PROG_REFINE2D, RND_PROG_FSC, RND_PASS_ALIGN, RND_PASS_CONT, RND_PASS_FINAL, RND_PASS_DIAG
public :: run_all_rnd_tests
public :: rnd_keyed_bits, rnd_key_lanes, rnd_bits_to_unit, rnd_scope
private
#include "simple_local_flags.inc"

interface seed_rnd_fixed
    module procedure seed_rnd_fixed_i4
    module procedure seed_rnd_fixed_i8
end interface

interface ran3arr
    module procedure ran3arr_1d
    module procedure ran3arr_2d
end interface

interface gasdev
    module procedure gasdev_std
    module procedure gasdev_mean_sdev
    module procedure gasdev_bounded
end interface

interface randn
    module procedure randn_1d
    module procedure randn_2d
end interface

interface shuffle
    module procedure shuffle_int
    module procedure shuffle_real
end interface

interface partial_shuffle
    module procedure partial_shuffle_int
    module procedure partial_shuffle_real
end interface

interface greedy_sampling
    module procedure greedy_sampling_alloc
    module procedure greedy_sampling_prealloc
end interface

integer :: nseed_rnd_calls = 0 ! seed_rnd calls under SIMPLE_SEED since the last seed_rnd_fixed
! the run seed, cached by the serial code that sets or reads SIMPLE_SEED (seed_rnd at every commander's start,
! put_simple_seed, ensure_run_seed, set_run_seed, a serial rnd_run_seed call), so that a keyed draw inside a
! parallel region reads no environment and takes no lock
integer(int64) :: run_seed_cache    = 0_int64
logical        :: l_run_seed_cached = .false.

! ---- the keyed, stateless generator of the probabilistic alignment (prob_align_batch_pipeline.md, section 4) ----
! A draw is a pure function of its key: the run's seed, the generator's version, the logical pass (scope), the
! iteration, the particle, the family of the draw, the reference and the draw's ordinal. The key's nine 32-bit
! lanes (seed low word, seed high word, version, scope, iteration, particle, family, reference, ordinal, in that
! order) are absorbed into two 32-bit lanes by a multiply-xor-shift mixer whose constants lie below 2^31, so that a
! lane times a constant stays below 2^63 in a signed 64-bit integer: no step relies on integer overflow. The word
! is the two lanes, and the unit variate is the word's top 53 bits over 2^53 (0 is possible, 1 is not). The
! constants, the lane order, the finaliser and the mapping are pinned by the vectors of simple_rnd_tester; changing
! any of them changes every probabilistic trajectory and bumps RND_KEYED_VERSION.
integer,        parameter :: RND_KEYED_VERSION = 1
integer,        parameter :: RND_KEY_NLANES    = 9
integer(int64), parameter :: RND_MASK32        = 4294967295_int64     !< 2^32 - 1
integer(int64), parameter :: RND_MIX_C1        = 569420461_int64      !< 0x21f0aaad, the mixer's first multiplier (lowbias32)
integer(int64), parameter :: RND_MIX_C2        = 1935289751_int64     !< 0x735a2d97, its second
integer(int64), parameter :: RND_LANE_A0       = 1779033703_int64     !< 0x6a09e667, the first lane's initial value (fractional part of sqrt 2)
integer(int64), parameter :: RND_LANE_B0       = 1359893119_int64     !< 0x510e527f, the second lane's (fractional part of sqrt 11)
real(dp),       parameter :: RND_TWO53         = 9007199254740992._dp !< 2^53
! the families of section 4.3
integer, parameter :: RND_FAM_SAMPLE = 1 !< the sample (the project owner's draws: particle 0, the sampler's ordinal)
integer, parameter :: RND_FAM_INPL   = 2 !< the in-plane draw per scored reference (keyed on the reference)
integer, parameter :: RND_FAM_DISK   = 3 !< the polar shift map's disk draw (the screen's ordinal)
integer, parameter :: RND_FAM_CAND   = 4 !< the sparse fills' candidate picks (the swap's ordinal of the keyed permutation)
integer, parameter :: RND_FAM_ASSIGN = 5 !< the assignment draw (ordinal 0)
integer, parameter :: RND_FAM_DIAG   = 6 !< the diagnostics' draws (their own ordinals)
integer, parameter :: RND_FAM_INPLQ  = 7 !< the phase of a particle's in-plane quadrature (the 2D class sums; the 3D insertion, per inserted pose with its reference)
! the scope of a logical pass (section 4.2): the program and the pass kind, packed by rnd_scope
integer, parameter :: RND_PROG_REFINE3D = 1, RND_PROG_REFINE2D = 2, RND_PROG_FSC = 3 !< FSC: reference=state, family=even/odd (1/2), iteration/particle/ordinal=h/k/l.
integer, parameter :: RND_PASS_ALIGN    = 1 !< the discrete alignment
integer, parameter :: RND_PASS_CONT     = 2 !< the pose_cont follow-up
integer, parameter :: RND_PASS_FINAL    = 3 !< the final full-population assignment
integer, parameter :: RND_PASS_DIAG     = 4 !< a diagnostic evaluation
integer, parameter :: RND_SCOPE_STRIDE  = 16

!> the key of one draw (section 4.2); a field the family has no use for stays 0
type :: rnd_key
    integer(int64) :: seed      = 0_int64           !< the run's seed (SIMPLE_SEED)
    integer        :: version   = RND_KEYED_VERSION !< the generator's schema version
    integer        :: scope     = 0                 !< the logical pass: rnd_scope(program, pass)
    integer        :: iteration = 0                 !< which_iter within the scope
    integer        :: particle  = 0                 !< the particle's row in the run's particle field (0: the project owner's draws)
    integer        :: family    = 0                 !< RND_FAM_*
    integer        :: reference = 0                 !< the canonical reference (state, direction or class), where the family has one
    integer        :: ordinal   = 0                 !< the sub-draw's ordinal within the family for the particle
end type rnd_key

interface
    !> white-box tests (submodule simple_rnd_tester, built only with BUILD_TESTS=ON)
    module subroutine run_all_rnd_tests()
    end subroutine run_all_rnd_tests
end interface

contains

    !>  \brief  random seed
    !>  solution from https://stackoverflow.com/questions/34797938/random-number-generator-in-pgi-fortran-not-so-random
    !>  the old version was replaced because the bug described in the thread was observed with GCC and PGI
    !>  When the environment variable SIMPLE_SEED holds an integer, the seed is fixed instead:
    !>  SIMPLE_SEED advanced by 7919 for every earlier call since the last seed_rnd_fixed, so that
    !>  successive commanders in one process draw different but reproducible numbers. simple_test_exec
    !>  sets it (fix_test_seed); distributed workers inherit it. Calls from an OpenMP team take distinct
    !>  counts, in no fixed order, so only a one-thread run is reproducible.
    subroutine seed_rnd
        use iso_fortran_env, only: int64
        integer, allocatable :: seed(:)
        integer              :: i, n, istat, dt(8), pid, icall
        integer(int64)       :: t, base
        integer, parameter   :: un=703
        if( simple_seed_base(base) )then
            run_seed_cache    = base
            l_run_seed_cached = .true.
            !$omp atomic capture
            icall = nseed_rnd_calls
            nseed_rnd_calls = nseed_rnd_calls + 1
            !$omp end atomic
            call put_fixed_seed(base + 7919_int64 * int(icall, int64))
            return
        endif
        call random_seed(size = n)
        allocate(seed(n))
        ! First try if the OS provides a random number generator
        open(unit=un, file="/dev/urandom", access="stream", &
            form="unformatted", action="read", status="old", iostat=istat)
        if (istat == 0) then
            read(un) seed
            close(un)
        else
            ! The PID is
            ! useful in case one launches multiple instances of the same
            ! program in parallel.
            call system_clock(t)
            if (t == 0) then
                call date_and_time(values=dt)
                t = (dt(1) - 1970) * 365_int64 * 24 * 60 * 60 * 1000 &
                    + dt(2) * 31_int64 * 24 * 60 * 60 * 1000 &
                    + dt(3) * 24_int64 * 60 * 60 * 1000 &
                    + dt(5) * 60 * 60 * 1000 &
                    + dt(6) * 60 * 1000 + dt(7) * 1000 &
                    + dt(8)
            end if
            pid = get_process_id()
            t = ieor( t, int(pid, kind(t)) )
            do i = 1, n
                seed(i) = lcg(t)
            end do
        end if
        call random_seed(put=seed)

    contains

        function lcg(s) result(res)
            integer                       :: res
            integer(int64), intent(inout) :: s
            if (s == 0) then
                s = 104729
            else
                s = mod(s, 4294967296_int64)
            end if
            s = mod(s * 279470273_int64, 4294967291_int64)
            res = int(mod(s, int(huge(0), 8)), kind(0))
        end function lcg

    end subroutine seed_rnd

    !> Seed the intrinsic generator and restart the library reseed counter.
    !! propagate exports the root seed for subsequent library reseeds and child processes.
    !! Without propagation, only the calling thread's intrinsic state is seeded.
    subroutine seed_rnd_fixed_i4( base, propagate )
        use iso_fortran_env, only: int64
        integer, intent(in)           :: base
        logical, optional, intent(in) :: propagate
        call seed_rnd_fixed_i8(int(base, int64), propagate)
    end subroutine seed_rnd_fixed_i4

    !> as seed_rnd_fixed_i4, for a 64-bit base (SIMPLE_SEED and the generator take one)
    subroutine seed_rnd_fixed_i8( base, propagate )
        use iso_fortran_env, only: int64
        integer(int64),    intent(in)           :: base
        logical,           optional, intent(in) :: propagate
        if( present(propagate) )then
            if( propagate ) call put_simple_seed(base)
        endif
        call put_fixed_seed(base)
        nseed_rnd_calls = 0
    end subroutine seed_rnd_fixed_i8

    subroutine put_simple_seed( seed )
        use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
        use iso_fortran_env, only: int64
        integer(int64), intent(in) :: seed
        character(len=32)   :: seed_string
        integer(c_int)      :: status
        interface
            function c_setenv( name, value, overwrite ) bind(C, name='setenv') result(ierr)
                import :: c_char, c_int
                character(kind=c_char), intent(in)        :: name(*), value(*)
                integer(c_int),         intent(in), value :: overwrite
                integer(c_int)                      :: ierr
            end function c_setenv
        end interface
        write(seed_string,'(i0)') seed
        status = c_setenv('SIMPLE_SEED'//c_null_char, trim(seed_string)//c_null_char, 1_c_int)
        if( status /= 0_c_int ) error stop 'Could not set SIMPLE_SEED for the SIMPLE process'
        run_seed_cache    = seed
        l_run_seed_cached = .true.
    end subroutine put_simple_seed

    !> the intrinsic generator's state and the reseed count: a routine that must build a parameters object
    !! (which reseeds) puts them back, so its caller's stream is as if it had not
    subroutine get_rnd_state( seed, ncalls )
        integer,              allocatable, intent(out) :: seed(:)
        integer,              intent(out)              :: ncalls
        integer :: n
        call random_seed(size=n)
        allocate(seed(n))
        call random_seed(get=seed)
        ncalls = nseed_rnd_calls
    end subroutine get_rnd_state

    subroutine put_rnd_state( seed, ncalls )
        integer, intent(in) :: seed(:)
        integer, intent(in) :: ncalls
        call random_seed(put=seed)
        nseed_rnd_calls = ncalls
    end subroutine put_rnd_state

    subroutine put_fixed_seed( base )
        use iso_fortran_env, only: int64
        integer(int64), intent(in) :: base
        integer, allocatable :: seed(:)
        integer              :: i, n
        call random_seed(size=n)
        allocate(seed(n))
        do i = 1, n
            seed(i) = int(modulo(base + 104729_int64 * int(i - 1, int64), int(huge(0) - 1, int64)) + 1_int64)
        enddo
        call random_seed(put=seed)
    end subroutine put_fixed_seed

    !>  \brief  .true. with the base when SIMPLE_SEED is set; unset or empty leaves seed_rnd on
    !>  /dev/urandom, anything that is not an integer stops with an error
    logical function simple_seed_base( base )
        use iso_fortran_env, only: int64
        integer(int64), intent(out) :: base
        character(len=64) :: val
        integer           :: status, ios
        simple_seed_base = .false.
        base = 0_int64
        call get_environment_variable('SIMPLE_SEED', value=val, status=status)
        if( status /= 0 .or. len_trim(val) == 0 ) return
        read(val, *, iostat=ios) base
        if( ios /= 0 ) THROW_HARD('SIMPLE_SEED must be an integer: '//trim(val))
        simple_seed_base = .true.
    end function simple_seed_base

    !> Whether the process has opted into a reproducible library root seed.
    logical function has_global_seed()
        use iso_fortran_env, only: int64
        integer(int64) :: base
        has_global_seed = simple_seed_base(base)
    end function has_global_seed

    !>  \brief  wrapper for the intrinsic Fortran random number generator
    function ran3( ) result( harvest )
        real :: harvest
        call random_number(harvest)
    end function ran3

    !>  \brief  returns a random matrix
    subroutine ran3arr_1d( harvest )
        real, intent(inout) :: harvest(:)
        call random_number(harvest)
    end subroutine ran3arr_1d

     !>  \brief  returns a random matrix
    subroutine ran3arr_2d( harvest )
        real, intent(inout) :: harvest(:,:)
        call random_number(harvest)
    end subroutine ran3arr_2d

    !>  \brief  returns a random array [-1,1]
    !! \param n dimension of required rand array
    function randn_1d( n ) result( a )
        integer, intent(in) :: n
        real, allocatable   :: a(:)
        allocate( a(n) )
        call random_number(a)
        a = a * 2. - 1.
    end function randn_1d

    !>  \brief  returns a random matrix [-1,1]
    !! \param n1,n2 dimensions of required rand array
    function randn_2d( n1, n2 ) result( a )
        integer, intent(in) :: n1, n2
        real, allocatable   :: a(:,:)
        allocate( a(n1,n2) )
        call random_number(a)
        a = a * 2. - 1.
    end function randn_2d

    !>  \brief  shuffles an integer array using Fisher-Yates
    subroutine shuffle_int( shuffled )
        integer, intent(inout) :: shuffled(:)
        integer :: tmp, irnd, i
        do i=size(shuffled),2,-1
            irnd           = irnd_uni(i)
            tmp            = shuffled(i)
            shuffled(i)    = shuffled(irnd)
            shuffled(irnd) = tmp
        enddo
    end subroutine shuffle_int

    !>  \brief  shuffles a real array using Fisher-Yates
    subroutine shuffle_real( shuffled )
        real, intent(inout) :: shuffled(:)
        real    :: tmp
        integer :: irnd, i
        do i=size(shuffled),2,-1
            irnd           = irnd_uni(i)
            tmp            = shuffled(i)
            shuffled(i)    = shuffled(irnd)
            shuffled(irnd) = tmp
        enddo
    end subroutine shuffle_real

    !>  \brief  partially shuffles an integer array using Fisher-Yates
    !!  The first nshuffle positions form a uniformly ordered sample without
    !!  replacement. The unselected elements remain in the trailing positions.
    subroutine partial_shuffle_int( shuffled, nshuffle )
        integer, intent(inout) :: shuffled(:)
        integer, intent(in)    :: nshuffle
        integer :: tmp, irnd, i, n
        n = size(shuffled)
        if( nshuffle < 0 .or. nshuffle > n )&
        &THROW_HARD('partial shuffle size must be between zero and the array size; partial_shuffle_int')
        do i=1,min(nshuffle,n-1)
            irnd           = i - 1 + irnd_uni(n - i + 1)
            tmp            = shuffled(i)
            shuffled(i)    = shuffled(irnd)
            shuffled(irnd) = tmp
        enddo
    end subroutine partial_shuffle_int

    !>  \brief  partially shuffles a real array using Fisher-Yates
    !!  The first nshuffle positions form a uniformly ordered sample without
    !!  replacement. The unselected elements remain in the trailing positions.
    subroutine partial_shuffle_real( shuffled, nshuffle )
        real,    intent(inout) :: shuffled(:)
        integer, intent(in)    :: nshuffle
        real    :: tmp
        integer :: irnd, i, n
        n = size(shuffled)
        if( nshuffle < 0 .or. nshuffle > n )&
        &THROW_HARD('partial shuffle size must be between zero and the array size; partial_shuffle_real')
        do i=1,min(nshuffle,n-1)
            irnd           = i - 1 + irnd_uni(n - i + 1)
            tmp            = shuffled(i)
            shuffled(i)    = shuffled(irnd)
            shuffled(irnd) = tmp
        enddo
    end subroutine partial_shuffle_real

    !> A Poisson deviate of the given mean: multiplication of uniforms below 30, the transformed
    !! rejection of Hormann (1993, PTRS) above
    integer function poisson_rnd( mean )
        real, intent(in) :: mean
        ! the smallest normal single (tiny(1.0); simple_defs' TINY shadows the intrinsic here)
        real, parameter :: FLT_MIN = scale(1.0, minexponent(1.0) - 1)
        real            :: a, b, inv_alpha, kreal, log_mean, product, sqrt_mean, u, us, v, vr
        integer         :: k
        if( mean <= 0.0 )then
            poisson_rnd = 0
        else if( mean < 30.0 )then
            product = 1.0
            k = 0
            do
                k = k + 1
                product = product * max(ran3(), FLT_MIN)
                if( product <= exp(-mean) ) exit
            enddo
            poisson_rnd = k - 1
        else
            sqrt_mean = sqrt(mean)
            log_mean  = log(mean)
            b         = 0.931 + 2.53 * sqrt_mean
            a         = -0.059 + 0.02483 * b
            inv_alpha = 1.1239 + 1.1328 / (b - 3.4)
            vr        = 0.9277 - 3.6224 / (b - 2.0)
            do
                u  = ran3() - 0.5
                v  = ran3()
                us = 0.5 - abs(u)
                if( us <= FLT_MIN ) cycle
                kreal = floor((2.0 * a / us + b) * u + mean + 0.43)
                k  = int(kreal)
                if( us >= 0.07 .and. v <= vr ) exit
                if( k < 0 .or. (us < 0.013 .and. v > us) ) cycle
                if( log(v * inv_alpha / (a / (us * us) + b)) <= &
                    &-mean + kreal * log_mean - log_gamma(kreal + 1.0) ) exit
            enddo
            poisson_rnd = k
        endif
    end function poisson_rnd

    !>  \brief  generates a multinomal 1-of-K random number according to the
    !!          distribution in pvec
    function multinomal( pvec ) result( which )
        use simple_math, only: hpsort
        real,     intent(in) :: pvec(:) !< probabilities
        real,    allocatable :: pvec_sorted(:)
        integer, allocatable :: inds(:)
        integer              :: i, n, which
        real                 :: rnd, bound
        n = size(pvec)
        allocate(pvec_sorted(n), source=pvec)
        inds = (/(i,i=1,n)/)
        call hpsort(pvec_sorted, inds)
        rnd = ran3()
        do which=n,1,-1
            bound = sum(pvec_sorted(which:n))
            if( rnd <= bound )exit
        enddo
        which = inds(max(which,1))
        deallocate(pvec_sorted,inds)
    end function multinomal

    ! using the multinomal sampling idea to be more greedy towards the best probabilistic candidates
    function greedy_sampling_alloc( pvec, nsmpl_ub, nsmpl_lb ) result( which )
        use simple_math, only: hpsort
        real,              intent(in)           :: pvec(:) !< probabilities
        integer,           intent(in)           :: nsmpl_ub
        integer,           optional, intent(in) :: nsmpl_lb
        real,    allocatable :: pvec_sorted(:)
        integer, allocatable :: sorted_inds(:)
        integer              :: which, n
        n = size(pvec)
        allocate(pvec_sorted(n),sorted_inds(n))
        which = greedy_sampling_prealloc(pvec, pvec_sorted, sorted_inds, nsmpl_ub, nsmpl_lb)
    end function greedy_sampling_alloc

    function greedy_sampling_prealloc( pvec, pvec_sorted, sorted_inds, nsmpl_ub, nsmpl_lb_in ) result( which )
        use simple_math, only: hpsort
        real,              intent(in)           :: pvec(:)        !< probabilities
        real,              intent(inout)        :: pvec_sorted(:) !< sorted probabilities
        integer,           intent(inout)        :: sorted_inds(:)
        integer,           intent(in)           :: nsmpl_ub
        integer,           optional, intent(in) :: nsmpl_lb_in
        integer :: which, i, nsmpl_lb
        real    :: sum_pvec, rnd
        nsmpl_lb = 1
        if( present(nsmpl_lb_in) ) nsmpl_lb = nsmpl_lb_in
        pvec_sorted = pvec
        sorted_inds = (/(i,i=1,size(pvec))/)
        rnd         = ran3()
        call hpsort(pvec_sorted, sorted_inds)
        sum_pvec = sum(pvec_sorted(1:nsmpl_ub))
        if( sum_pvec < TINY )then
            ! uniform sampling
            which = sorted_inds(1 + floor(real(nsmpl_ub) * rnd))
        else
            pvec_sorted = pvec_sorted/sum_pvec
            ! doing probabilistic greedy assignment
            if( rnd > sum(pvec_sorted(1:nsmpl_lb)) )then
                ! choosing the best one within the nsmpl_lb prob
                which = sorted_inds(1)
            else
                ! push to the boundary of the sample space (exploitation)
                which = sorted_inds(nsmpl_ub)
            endif
        endif
    end function greedy_sampling_prealloc

    !>  \brief  random number generator yielding normal distribution
    !!          with zero mean and unit variance (from NR)
    !!  Edited for thread safety
    real function gasdev_std()
        real :: v1, v2, r, fac
        r = 99.
        do while( r >= 1. .or. r < TINY )
            v1 = 2.*ran3( )-1.
            v2 = 2.*ran3( )-1.
            r  = v1**2.+v2**2.
        end do
        fac = sqrt(-2.*log(r)/r)
        ! Now make Box-Muller transformation to get the two normal deviates.
        ! Return one, no saving is performed as this is not thread safe
        gasdev_std = v2*fac
    end function gasdev_std

    !>  \brief  random number generator yielding normal distribution
    !!          with given _mean_ and _stdev_ (from NR). standard _mean_
    !!          and _stdev_ values are 0 and 1, respectively
    function gasdev_mean_sdev( mean, stdev ) result( harvest )
        real, intent(in) :: mean, stdev
        real             :: harvest
        harvest = stdev * gasdev( ) + mean
    end function gasdev_mean_sdev

    !>  \brief  random number generator yielding normal distribution with
    !!          given mean and stdev (from NR). Added acceptance-rejection
    !!          according to limits (for constrained CE optimization)
    function gasdev_bounded( mean, stdev, limits ) result( harvest )
        real, intent(in)   :: mean, stdev
        real, intent(in)   :: limits(2)
        real               :: harvest
        integer, parameter :: maxits=500
        integer            :: cnt
        harvest = limits(2) + 99.
        cnt = 0
        do while( harvest < limits(1) .or. harvest > limits(2) )
            harvest = gasdev( mean, stdev )
            cnt = cnt + 1
            if( cnt == maxits )then
                THROW_WARN('gasdev_bounded exceeding maxits')
                return
             endif
        end do
    end function gasdev_bounded

    !>  \brief  generate a uniformly distributed random integer [_1_,_NP_]
    function irnd_uni( NP ) result( irnd )
        integer, intent(in) :: NP
        integer             :: irnd
        real(dp)            :: harvest
        irnd = 1
        if( NP <= 0 )then
            write(logfhandle,*) 'Uniform random integer requires a positive upper bound!'
            write(logfhandle,*) 'In: irnd_uni, module: simple_rnd'
            stop
        else if( NP == 1 )then
            irnd = 1
        else
            ! Draw and scale in double precision to retain coverage of large integer ranges.
            call random_number(harvest)
            irnd = min(NP, 1 + int(harvest * real(NP, dp)))
        endif
    end function irnd_uni

    !>  \brief  generate a pair of disjoint uniformly distributed random integers [_1_,_NP_]
    function irnd_uni_pair( NP ) result( rp )
        integer, intent(in) :: NP
        integer             :: rp(2)
        rp(1) = irnd_uni( NP )
        rp(2) = irnd_uni( NP )
        do while( rp(1) == rp(2) )
            rp(2) = irnd_uni( NP )
        end do
    end function irnd_uni_pair

    !>  \brief  generates a normally distributed random integer [_1_,_NP_]
    function irnd_gasdev( mean, stdev, NP )result( irnd )
        real,    intent(in) :: mean, stdev
        integer, intent(in) :: NP
        integer             :: irnd
        real                :: limits(2)
        irnd = 1
        if( NP == 0 )then
            write(logfhandle,*) 'Gaussian random integer must be generated from a non-empty (.ne. 0) set!'
            write(logfhandle,*) 'In: irnd_gasdev, module: simple_rnd'
            stop
        else if( NP == 1 )then
            irnd = 1
        else
            limits(1) = 1.
            limits(2) = real(NP)
            irnd      = max(1,nint(gasdev( mean, stdev, limits )))
        endif
    end function irnd_gasdev

    !>  \brief  pick a random point on the surface of the 4-dimensional sphere
    function rnd_4dim_sphere_pnt( ) result( rsph )
        real :: u0, u1, u2, u3, rsph(4), sca
        ! generate 4 uniform random deviates in [-1,1]
        u0      = 2.0*ran3()-1.0
        u1      = 2.0*ran3()-1.0
        u2      = 2.0*ran3()-1.0
        u3      = 2.0*ran3()-1.0
        ! the first two dimensions are deviates u0 & u1
        rsph(1) = u0
        rsph(2) = u1
        ! the next two dimensions are the remaining deviates scaled by the below
        sca     = sqrt((1.0-u0*u0-u1*u1)/(u2*u2+u3*u3))
        rsph(3) = u2*sca
        rsph(4) = u3*sca
    end function rnd_4dim_sphere_pnt

    !>  \brief  pick a random improving correlation, given the previous
    function shcloc( ncorrs, corrs, corr_prev ) result( this )
        integer, intent(in) :: ncorrs
        real,    intent(in) :: corrs(ncorrs)
        real,    intent(in) :: corr_prev
        real    :: diffs(ncorrs)
        logical :: avail(ncorrs)
        integer :: this
        this  = 0
        diffs = corrs-corr_prev
        avail = .true.
        where( diffs < 0. ) avail = .false. ! diffs < 0. means corr_prev > all(corrs)
        if( .not. any(avail) )then          ! if no one is avalable, we return
            return
        else if( all(avail) )then
            this = irnd_uni(ncorrs)         ! if all are available, we pick a random one
            return
        else                                ! if only some are available, we pick a random of the ones available
            this = irnd_uni(ncorrs)
            do while( .not. avail(this) )
                this = irnd_uni(ncorrs)
            end do
        endif
    end function shcloc

    !>  \brief  return integer array of random values 1 to num.
    function rnd_inds( num ) result(array)
        integer, intent(in)  :: num
        integer, allocatable :: array(:)
        integer              :: i, j, k, m, n, temp
        real                 :: u
        array = [(i,i=1,num)]
        n     = 1
        m     = num
        do k=1,2
            do i=1,m
            call random_number(u)
            j        = n + floor((m+1-n)*u)
            ! switch values
            temp     = array(j)
            array(j) = array(i)
            array(i) = temp
            enddo
        enddo
    end function rnd_inds

    !>  \brief  mnorm_smp samples a multivariate normal distribution.
    !!          The multivariate normal distribution for the M dimensional vector X has the form:
    !!          pdf(X) = (2*pi*det(A))**(-M/2) * exp(-0.5*(X-MU)'*inverse(A)*(X-MU))
    !!          where MU is the mean vector, and A is a positive definite symmetric
    !!          matrix called the variance-covariance matrix. M=the dimension of the space.
    !!          N=the number of points. Input, real A(M,M), the variance-covariance
    !!          matrix.  A must be positive definite symmetric. Input, real MU(M), the mean vector.
    !!          Output, real X(M), the points.
    function mnorm_smp( cov, m, means ) result( x )
        integer, intent(in) :: m
        real,    intent(in) :: cov(m,m), means(m)
        integer             :: info, i
        real                :: r(m,m), x(m), xtmp(1,m)
        ! Compute the upper triangular Cholesky factor R of the variance-covariance matrix.
        r = cov
        call r8po_fa ( m, r, info )
        if ( info /= 0 ) then
            write ( *, '(a)' ) 'mnorm_smp - Fatal error!'
            write ( *, '(a)' ) 'The variance-covariance matrix is not positive definite symmetric'
            stop
        end if
        ! Samples of the 1D normal distribution with mean 0 and variance 1.
        do i=1,m
            x(i) = gasdev()
        end do
        ! Compute R' * X.
        xtmp(1,:) = x
        xtmp = matmul(xtmp,r)
        x = xtmp(1,:)+means
    end function mnorm_smp

    !>  \brief  In-place Cholesky factorisation A = R'R of a symmetric positive definite matrix from its diagonal
    !!          and upper triangle; R overwrites A and the lower triangle is zeroed. info = j > 0 if the leading
    !!          minor of order j is not positive definite. After LINPACK (Dongarra et al., SIAM 1979).
    subroutine r8po_fa( n, a, info )
       integer, intent(in)    :: n
       real,    intent(inout) :: a(n,n)
       integer, intent(out)   :: info
       integer :: i, j, k
       real    :: s
       do j = 1, n
           do k = 1, j - 1
               a(k,j) = ( a(k,j) - sum ( a(1:k-1,k) * a(1:k-1,j) ) ) / a(k,k)
           end do
           s = a(j,j) - sum ( a(1:j-1,j)**2 )
           if ( s <= 0.0D+00 ) then
               info = j
               return
           end if
           a(j,j) = sqrt(s)
       end do
       info = 0
       ! Since the Cholesky factor is stored in R8GE format, be sure to
       ! zero out the lower triangle
       do i = 1, n
           do j = 1, i-1
               a(i,j) = 0.0D+00
           end do
       end do
    end subroutine r8po_fa

    ! ---- the keyed generator ----

    !> the scope of a logical pass: the program (RND_PROG_*) and the pass kind (RND_PASS_*)
    pure integer function rnd_scope( program, pass )
        integer, intent(in) :: program, pass
        rnd_scope = RND_SCOPE_STRIDE * program + pass
    end function rnd_scope

    !> the key's nine 32-bit lanes in the pinned order, each as a non-negative 64-bit integer below 2^32 (a negative
    !! field contributes its two's-complement low word)
    pure function rnd_key_lanes( key ) result( lanes )
        type(rnd_key), intent(in) :: key
        integer(int64) :: lanes(RND_KEY_NLANES)
        lanes(1) = iand(key%seed, RND_MASK32)
        lanes(2) = iand(shiftr(key%seed, 32), RND_MASK32)
        lanes(3) = iand(int(key%version,   int64), RND_MASK32)
        lanes(4) = iand(int(key%scope,     int64), RND_MASK32)
        lanes(5) = iand(int(key%iteration, int64), RND_MASK32)
        lanes(6) = iand(int(key%particle,  int64), RND_MASK32)
        lanes(7) = iand(int(key%family,    int64), RND_MASK32)
        lanes(8) = iand(int(key%reference, int64), RND_MASK32)
        lanes(9) = iand(int(key%ordinal,   int64), RND_MASK32)
    end function rnd_key_lanes

    !> the 32-bit mixer (lowbias32): two multiply-xor-shift rounds on a lane below 2^32; each product is below
    !! 2^32 x 2^31 = 2^63, so it fits the signed 64-bit integer and the low 32 bits are taken by a mask
    pure integer(int64) function rnd_mix32( x_in ) result( x )
        integer(int64), intent(in) :: x_in
        x = ieor(x_in, shiftr(x_in, 16))
        x = iand(x * RND_MIX_C1, RND_MASK32)
        x = ieor(x, shiftr(x, 15))
        x = iand(x * RND_MIX_C2, RND_MASK32)
        x = ieor(x, shiftr(x, 15))
    end function rnd_mix32

    !> the 64-bit word of a key: the lanes absorbed in order into two 32-bit lanes (a takes the lane, b chains on a
    !! and the lane's position), then cross-finalised; a is the word's high 32 bits
    pure integer(int64) function rnd_keyed_bits( key ) result( word )
        type(rnd_key), intent(in) :: key
        integer(int64) :: lanes(RND_KEY_NLANES), a, b
        integer        :: i
        lanes = rnd_key_lanes(key)
        a = RND_LANE_A0
        b = RND_LANE_B0
        do i = 1, RND_KEY_NLANES
            a = rnd_mix32(ieor(a, lanes(i)))
            b = rnd_mix32(ieor(ieor(b, a), int(i, int64)))
        enddo
        a = rnd_mix32(ieor(a, b))
        b = rnd_mix32(ieor(b, a))
        word = ior(shiftl(a, 32), b)
    end function rnd_keyed_bits

    !> the unit variate of a 64-bit word: its top 53 bits over 2^53, in [0,1)
    pure real(dp) function rnd_bits_to_unit( word )
        integer(int64), intent(in) :: word
        rnd_bits_to_unit = real(shiftr(word, 11), dp) / RND_TWO53
    end function rnd_bits_to_unit

    !> the keyed uniform variate in [0,1)
    pure real(dp) function rnd_keyed( key )
        type(rnd_key), intent(in) :: key
        rnd_keyed = rnd_bits_to_unit(rnd_keyed_bits(key))
    end function rnd_keyed

    !> the keyed uniform integer in 1..n: the variate's equal-width bin, as irnd_uni
    integer function rnd_keyed_int( key, n )
        type(rnd_key), intent(in) :: key
        integer,       intent(in) :: n
        if( n < 1 ) THROW_HARD('a keyed integer draw needs a positive upper bound; rnd_keyed_int')
        rnd_keyed_int = min(n, 1 + int(rnd_keyed(key) * real(n, dp)))
    end function rnd_keyed_int

    !> the keyed partial Fisher-Yates permutation: the first nshuffle positions of arr become a uniformly ordered
    !! sample without replacement of its values (as partial_shuffle), the rest keep the unselected values; the
    !! swap's ordinal keys its uniform (key%ordinal is overridden by the swap index), so the permutation depends on
    !! the key alone, never on the order of other draws
    subroutine rnd_keyed_partial_shuffle( key, arr, nshuffle )
        type(rnd_key), intent(in)    :: key
        integer,       intent(inout) :: arr(:)
        integer,       intent(in)    :: nshuffle
        type(rnd_key) :: k
        integer       :: tmp, irnd, i, n
        n = size(arr)
        if( nshuffle < 0 .or. nshuffle > n )&
        &THROW_HARD('partial shuffle size must be between zero and the array size; rnd_keyed_partial_shuffle')
        k = key
        do i = 1, min(nshuffle, n - 1)
            k%ordinal = i
            irnd      = i - 1 + rnd_keyed_int(k, n - i + 1)
            tmp       = arr(i)
            arr(i)    = arr(irnd)
            arr(irnd) = tmp
        enddo
    end subroutine rnd_keyed_partial_shuffle

    ! ---- the run's seed and the scope of a logical pass ----

    !> the run's 64-bit seed: SIMPLE_SEED, which the project owner sets before any draw (ensure_run_seed) and the
    !! parts inherit, cached when it is set or first read in serial code (seed_rnd at every commander's start
    !! primes it), so a call inside a parallel region reads no environment and takes no lock; unset is a
    !! programming error, not a fallback
    integer(int64) function rnd_run_seed()
        if( .not. l_run_seed_cached )then
            if( omp_in_parallel() )&
                &THROW_HARD('the run seed is read inside a parallel region before any serial code set it; rnd_run_seed')
            if( .not. simple_seed_base(run_seed_cache) )&
                &THROW_HARD('SIMPLE_SEED is not set: the project owner draws and exports the run seed before any keyed draw; rnd_run_seed')
            l_run_seed_cached = .true.
        endif
        rnd_run_seed = run_seed_cache
    end function rnd_run_seed

    !> the project owner's call at the start of a run: when SIMPLE_SEED is unset, draw a 64-bit seed (from the
    !! operating system's generator, else the clock and the process id) and export it, so that every part and
    !! every keyed draw of the run reads the same seed; a set SIMPLE_SEED is kept. Returns the run's seed.
    integer(int64) function ensure_run_seed() result( seed )
        integer(int64) :: t
        integer        :: un, istat, dt(8)
        if( simple_seed_base(seed) )then
            run_seed_cache    = seed
            l_run_seed_cached = .true.
            return
        endif
        open(newunit=un, file='/dev/urandom', access='stream', form='unformatted', action='read', status='old', iostat=istat)
        if( istat == 0 )then
            read(un, iostat=istat) seed
            close(un)
        endif
        if( istat /= 0 )then
            call system_clock(t)
            call date_and_time(values=dt)
            seed = ieor(t, int(get_process_id(), int64) * 1000003_int64) + int(dt(7), int64) * 1000_int64 + int(dt(8), int64)
        endif
        ! a non-negative seed reads back through the environment as it was written
        seed = iand(seed, huge(0_int64))
        call put_simple_seed(seed)
    end function ensure_run_seed

    !> the project owner's call when a run continues from recorded restart metadata: the recorded seed becomes the
    !! run's; a SIMPLE_SEED already set to another value is inconsistent restart metadata and stops the run
    subroutine set_run_seed( seed )
        integer(int64), intent(in) :: seed
        integer(int64)     :: current
        character(len=160) :: msg
        if( simple_seed_base(current) )then
            if( current /= seed )then
                write(msg,'(a,i0,a,i0)') 'SIMPLE_SEED ', current, ' differs from the recorded run seed ', seed
                THROW_HARD(msg)
            endif
            run_seed_cache    = seed
            l_run_seed_cached = .true.
            return
        endif
        call put_simple_seed(seed)
    end subroutine set_run_seed

    !> back to the state of a process that was given no seed: SIMPLE_SEED unset, no cached run seed and no
    !! reseed counted, so the next run draws and exports a seed of its own (ensure_run_seed), as a fresh process does
    subroutine unset_run_seed
        use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
        integer(c_int) :: status
        interface
            function c_unsetenv( name ) bind(C, name='unsetenv') result(ierr)
                import :: c_char, c_int
                character(kind=c_char), intent(in) :: name(*)
                integer(c_int)                     :: ierr
            end function c_unsetenv
        end interface
        status = c_unsetenv('SIMPLE_SEED'//c_null_char)
        if( status /= 0_c_int ) error stop 'Could not unset SIMPLE_SEED for the SIMPLE process'
        run_seed_cache    = 0_int64
        l_run_seed_cached = .false.
        nseed_rnd_calls   = 0
    end subroutine unset_run_seed

    !> the scope of a logical pass of a run: the seed, the generator's version, the program and pass kind, the
    !! iteration; the draw sites complete it with the particle, the family, the reference and the ordinal
    function rnd_scope_key( seed, program, pass, iteration ) result( key )
        integer(int64), intent(in) :: seed
        integer,        intent(in) :: program, pass, iteration
        type(rnd_key) :: key
        key%seed      = seed
        key%version   = RND_KEYED_VERSION
        key%scope     = rnd_scope(program, pass)
        key%iteration = iteration
    end function rnd_scope_key

    !> the key of one draw within a scope
    pure function rnd_draw_key( scope, particle, family, reference, ordinal ) result( key )
        type(rnd_key),     intent(in)           :: scope
        integer,           intent(in)           :: particle, family
        integer,           optional, intent(in) :: reference, ordinal
        type(rnd_key) :: key
        key           = scope
        key%particle  = particle
        key%family    = family
        key%reference = 0
        key%ordinal   = 0
        if( present(reference) ) key%reference = reference
        if( present(ordinal)   ) key%ordinal   = ordinal
    end function rnd_draw_key


end module simple_rnd
