!@descr: the engine of the polar calculator's dense rows on the GPU: one tile's sums, inverse transforms and the kernel that draws
! For a tile of ROWS_TILE particles and one tile of references: every angular bin's complex sums come from a
! custom kernel of the engine's own (each pair's sum over the band in float32, in a fixed order), the inverse
! transform gives each pair's row over the rotations, and a second custom kernel reads each row in three sweeps:
! the distances with the invalid marker and their minimum, the weights' compensated sum, and the sum again up to
! the rotation the variate draws. It is the host's draw_posterior_rvec in float32, with the row minimum as a third
! result. Both kernels are Metal and CUDA sources of one text. The library's matrix product is not used: on a GPU
! with matrix units it is not full float32 unless the environment says so, and SIMPLE sets no variable.
module simple_pftc_rows_mlx
use, intrinsic :: iso_fortran_env, only: int64, real32
use mlxf,                          only: mlx_array, mlx_custom_kernel, mlx_custom_kernel_spec, mlx_from, mlx_slice, mlx_permute, mlx_ifft, &
    &mlx_eval, mlx_last_error, cmplx, real, reshape, MLX_DTYPES
use simple_defs,                   only: EXP_NEG_XCUT
use simple_defs_pftc,              only: PFTC_DIST_INVALID, PFTC_DIST_VALID_BELOW, PFTC_DIST_CEILING
implicit none

public :: pftc_rows_mlx, ROWS_TILE
private

integer,          parameter :: ROWS_TILE   = 64 !< particles a tile of the engine
integer,          parameter :: THREADGROUP = 64
integer,          parameter :: SUMS_BLOCK  = 4  !< the sums' kernel: a thread's block of particles and of reference rows
character(len=1), parameter :: NL          = achar(10)
! the draw's target is never below the smallest real. The host's rules the kernel takes with it are the defs
! modules': the distances' ceiling, the invalid distance and the bound below which one is valid
! (simple_defs_pftc), and the weights' argument bound (EXP_NEG_XCUT)
real(real32),     parameter :: DRAW_FLOOR  = tiny(1._real32)
! a distance below every finite one is not finite: invalid, as the host's draw has it
real(real32),     parameter :: DIST_LOWEST = -huge(1._real32)

! the kernel's text in pieces, each backend's spelling where they differ. The rows (nrots, rt, bt) are MLX's
! [bt, rt, nrots]: pair e of the element order of (rt, bt) reads raw[e nrots + i]
character(len=*), parameter :: SRC_SETUP = &
    &'uint nrots = raw_shape[2];'//NL// &
    &'uint rt = raw_shape[1];'//NL// &
    &'if (e >= raw_shape[0] * rt) return;'//NL// &
    &'uint base = e * nrots;'//NL// &
    &'float w = iw[e / rt];'//NL// &
    &'float tmp = temps[e / rt];'//NL// &
    &'float uu = u[e];'//NL// &
    &'float dmax = par[0];'//NL// &
    &'float dbad = par[1];'//NL// &
    &'float dvalid = par[2];'//NL// &
    &'float cut = par[3];'//NL// &
    &'float flr = par[4];'//NL// &
    &'float dlow = par[5];'//NL// &
    &'float dmin = dbad;'//NL// &
    &'uint imin = 0;'//NL// &
    &'for (uint i = 0; i < nrots; ++i) {'//NL
character(len=*), parameter :: SRC_MIN = &
    &'  if (!(d <= dmax) || d < dlow) d = dbad;'//NL// &
    &'  if (d < dvalid && d < dmin) { dmin = d; imin = i; }'//NL// &
    &'}'//NL// &
    &'float s = 0.0f;'//NL// &
    &'float c = 0.0f;'//NL// &
    &'for (uint i = 0; i < nrots; ++i) {'//NL
character(len=*), parameter :: SRC_VALID = &
    &'  if (!(d <= dmax) || d < dlow) d = dbad;'//NL// &
    &'  if (!(d < dvalid)) continue;'//NL// &
    &'  float a = (d - dmin) * tmp;'//NL// &
    &'  if (!(a < cut)) continue;'//NL
character(len=*), parameter :: SRC_SUM = &
    &'  float t = s + y;'//NL// &
    &'  c = (t - s) - y;'//NL// &
    &'  s = t;'//NL
character(len=*), parameter :: SRC_DRAW = &
    &'uint pick = imin;'//NL// &
    &'s = 0.0f;'//NL// &
    &'c = 0.0f;'//NL// &
    &'for (uint i = 0; i < nrots; ++i) {'//NL
character(len=*), parameter :: SRC_PICK = &
    &'  if (s >= tgt) { pick = i; break; }'//NL// &
    &'}'//NL
character(len=*), parameter :: SRC_RESULT = &
    &'if (!(dp <= dmax) || dp < dlow) dp = dbad;'//NL// &
    &'dists[e] = dp;'//NL// &
    &'irots[e] = int(pick) + 1;'//NL// &
    &'dmins[e] = dmin;'//NL
! The sums' kernel: g (P, J, K) the references' tile, pt (T, P, K, 1) the particles', sums (T, P, J) in MLX's order,
! K = 4nk the packed band, J = 2 rt the real and imaginary rows, P = pftsz+1 the bins, T = ROWS_TILE. A thread
! sums a block of SUMS_BLOCK particles by SUMS_BLOCK rows of one bin, each sum over k in order with fused
! multiply-adds, so that a pair's sums depend neither on the other pairs nor on the device's matrix units
character(len=*), parameter :: SRC_SUMS = &
    &'uint P = g_shape[0];'//NL// &
    &'uint J = g_shape[1];'//NL// &
    &'uint K = g_shape[2];'//NL// &
    &'uint T = pt_shape[0];'//NL// &
    &'uint njb = (J + 3) / 4;'//NL// &
    &'uint ntb = (T + 3) / 4;'//NL// &
    &'if (e >= njb * P * ntb) return;'//NL// &
    &'uint jb = e % njb;'//NL// &
    &'uint p = (e / njb) % P;'//NL// &
    &'uint tb = e / (njb * P);'//NL// &
    &'float acc[4][4];'//NL// &
    &'for (uint q = 0; q < 4; ++q) for (uint r = 0; r < 4; ++r) acc[q][r] = 0.0f;'//NL// &
    &'uint ia[4];'//NL// &
    &'uint ib[4];'//NL// &
    &'for (uint q = 0; q < 4; ++q) {'//NL// &
    &'  uint t = min(tb * 4 + q, T - 1);'//NL// &
    &'  uint j = min(jb * 4 + q, J - 1);'//NL// &
    &'  ia[q] = (t * P + p) * K;'//NL// &
    &'  ib[q] = (p * J + j) * K;'//NL// &
    &'}'//NL// &
    &'for (uint k = 0; k < K; ++k) {'//NL// &
    &'  float a[4];'//NL// &
    &'  float b[4];'//NL// &
    &'  for (uint q = 0; q < 4; ++q) { a[q] = pt[ia[q] + k]; b[q] = g[ib[q] + k]; }'//NL// &
    &'  for (uint q = 0; q < 4; ++q) for (uint r = 0; r < 4; ++r) acc[q][r] = FMA(a[q], b[r], acc[q][r]);'//NL// &
    &'}'//NL// &
    &'for (uint q = 0; q < 4; ++q) {'//NL// &
    &'  uint t = tb * 4 + q;'//NL// &
    &'  if (t >= T) break;'//NL// &
    &'  for (uint r = 0; r < 4; ++r) {'//NL// &
    &'    uint j = jb * 4 + r;'//NL// &
    &'    if (j < J) sums[(t * P + p) * J + j] = acc[q][r];'//NL// &
    &'  }'//NL// &
    &'}'//NL
character(len=*), parameter :: METAL_FMA = '#define FMA(x, y, z) metal::fma(x, y, z)'//NL
character(len=*), parameter :: CUDA_FMA  = '#define FMA(x, y, z) fmaf(x, y, z)'//NL
! Metal's and CUDA's spellings: the pair's index, the fused distance, the exponential, the larger of two
character(len=*), parameter :: METAL_E   = 'uint e = thread_position_in_grid.x;'//NL
character(len=*), parameter :: CUDA_E    = 'typedef unsigned int uint;'//NL//'uint e = blockIdx.x * blockDim.x + threadIdx.x;'//NL
character(len=*), parameter :: METAL_D   = '  float d = fma(raw[base + i], w, 1.0f);'//NL
character(len=*), parameter :: CUDA_D    = '  float d = fmaf(raw[base + i], w, 1.0f);'//NL
character(len=*), parameter :: METAL_Y   = '  float y = metal::precise::exp(-a) - c;'//NL
character(len=*), parameter :: CUDA_Y    = '  float y = expf(-a) - c;'//NL
character(len=*), parameter :: METAL_T   = 'float tgt = metal::max(uu * s, flr);'//NL
character(len=*), parameter :: CUDA_T    = 'float tgt = fmaxf(uu * s, flr);'//NL
character(len=*), parameter :: METAL_P   = 'float dp = fma(raw[base + pick], w, 1.0f);'//NL
character(len=*), parameter :: CUDA_P    = 'float dp = fmaf(raw[base + pick], w, 1.0f);'//NL

type :: pftc_rows_mlx
    private
    type(mlx_custom_kernel) :: sums_kernel  !< each pair's sums over the band
    type(mlx_custom_kernel) :: kernel       !< each pair's draw from its row
    type(mlx_array)         :: par          !< the kernel's constants
    type(mlx_array)         :: half_weights !< (pftsz+1, 1, 1): what each bin of a half spectrum counts in the real transform
    integer                 :: pftsz  = 0
    integer                 :: nrots  = 0
    integer                 :: rt     = 0   !< references a tile
    logical                 :: exists = .false.
  contains
    procedure :: new
    procedure :: prove
    procedure :: score
    procedure :: transient_bytes
    procedure :: kill
end type pftc_rows_mlx

contains

    !> the kernel for tiles of ROWS_TILE particles by rt references of pftsz bins; status 0, or the library's refusal
    subroutine new( self, pftsz, rt, status, message, ncalls )
        class(pftc_rows_mlx),          intent(inout) :: self
        integer,                       intent(in)    :: pftsz, rt
        integer,                       intent(out)   :: status, ncalls
        character(len=:), allocatable, intent(out)   :: message
        type(mlx_custom_kernel_spec) :: spec, sums
        real(real32), allocatable :: hw(:,:,:)
        real(real32) :: par(6)
        integer      :: np, nsums
        call self%kill
        message = ''
        ncalls  = 0
        np      = rt * ROWS_TILE
        if( int(np, int64) * int(2*pftsz, int64) > 4294967295_int64 )then
            status  = 1
            message = 'a tile''s rows do not fit the kernel''s 32-bit index'
            return
        endif
        ! the sums: one thread a block of particles by a block of reference rows of one bin
        nsums              = ((2*rt + SUMS_BLOCK - 1) / SUMS_BLOCK) * (pftsz + 1) * (ROWS_TILE / SUMS_BLOCK)
        sums%name          = 'simple_pftc_rows_sums'
        sums%source        = METAL_E//METAL_FMA//SRC_SUMS
        sums%cuda_source   = CUDA_E//CUDA_FMA//SRC_SUMS
        sums%input_names   = [character(len=2) :: 'pt', 'g']
        sums%output_names  = [character(len=4) :: 'sums']
        sums%grid          = [nsums, 1, 1]
        sums%threadgroup   = [min(THREADGROUP, nsums), 1, 1]
        sums%output_shapes = [2*rt, pftsz+1, ROWS_TILE]
        sums%output_ranks  = [3]
        sums%output_dtypes = [MLX_DTYPES%float32]
        call self%sums_kernel%new(sums, status=status)
        ncalls = 1
        if( status /= 0 )then
            message = 'the dense rows'' sums kernel is refused: '//mlx_last_error()
            return
        endif
        spec%name          = 'simple_pftc_rows_draw'
        spec%source        = kernel_source(METAL_E, METAL_D, METAL_Y, METAL_T, METAL_P)
        spec%cuda_source   = kernel_source(CUDA_E, CUDA_D, CUDA_Y, CUDA_T, CUDA_P)
        spec%input_names   = [character(len=5) :: 'raw', 'iw', 'temps', 'u', 'par']
        spec%output_names  = [character(len=5) :: 'dists', 'irots', 'dmins']
        spec%grid          = [np, 1, 1]
        spec%threadgroup   = [min(THREADGROUP, np), 1, 1]
        spec%output_shapes = [rt, ROWS_TILE, rt, ROWS_TILE, rt, ROWS_TILE]
        spec%output_ranks  = [2, 2, 2]
        spec%output_dtypes = [MLX_DTYPES%float32, MLX_DTYPES%int32, MLX_DTYPES%float32]
        call self%kernel%new(spec, status=status)
        ncalls = 2
        if( status /= 0 )then
            message = 'the dense rows'' kernel is refused: '//mlx_last_error()
            return
        endif
        par      = [real(PFTC_DIST_CEILING, real32), PFTC_DIST_INVALID, PFTC_DIST_VALID_BELOW, EXP_NEG_XCUT, DRAW_FLOOR, DIST_LOWEST]
        self%par = mlx_from(par)
        ! a real transform's half spectrum: the first and the last bin once, the others twice
        allocate(hw(pftsz+1,1,1), source=2._real32)
        hw(1,1,1)       = 1._real32
        hw(pftsz+1,1,1) = 1._real32
        self%half_weights = mlx_from(hw)
        deallocate(hw)
        ncalls   = 4
        self%pftsz  = pftsz
        self%nrots  = 2 * pftsz
        self%rt     = rt
        self%exists = .true.
    end subroutine new

    !> Scores one tile of zero particles against the reference tile g (nk shells) and evaluates it: the kernels'
    !! sources are compiled at their first evaluation, so this is where a driver that refuses one says so. status
    !! 0, or the library's message; nothing of the trial stays on the device
    subroutine prove( self, nk, g, status, message, ncalls )
        class(pftc_rows_mlx),          intent(inout) :: self
        integer,                       intent(in)    :: nk
        type(mlx_array),               intent(in)    :: g
        integer,                       intent(out)   :: status, ncalls
        character(len=:), allocatable, intent(out)   :: message
        real(real32), allocatable :: packed(:,:,:), row(:), u(:,:)
        type(mlx_array) :: pall, pt, rall, iw, uu, dists, irots, dmins
        message = ''
        allocate(packed(4*nk,self%pftsz+1,ROWS_TILE), row(ROWS_TILE), u(self%rt,ROWS_TILE), source=0._real32)
        pall = mlx_from(packed)
        pt   = reshape(pall, [1, 4*nk, self%pftsz+1, ROWS_TILE])
        rall = mlx_from(row)
        iw   = reshape(rall, [1, 1, ROWS_TILE])
        uu   = mlx_from(u)
        deallocate(packed, row, u)
        call self%score(pt, g, iw, iw, uu, dists, irots, dmins, status)
        if( status == 0 ) call mlx_eval([dists, irots, dmins], status=status)
        if( status /= 0 ) message = 'the dense rows'' kernels do not compile or run: '//mlx_last_error()
        ncalls = 14
        call pall%kill()
        call pt%kill()
        call rall%kill()
        call iw%kill()
        call uu%kill()
        call dists%kill()
        call irots%kill()
        call dmins%kill()
    end subroutine prove

    !> the kernel's text of one backend, from the shared pieces and that backend's five spellings
    function kernel_source( e, d, y, t, p ) result( src )
        character(len=*), intent(in) :: e, d, y, t, p
        character(len=:), allocatable :: src
        src = e//SRC_SETUP//d//SRC_MIN//d//SRC_VALID//y//SRC_SUM//'}'//NL//t//SRC_DRAW//d//SRC_VALID//y//SRC_SUM//&
            &SRC_PICK//p//SRC_RESULT
    end function kernel_source

    !> One tile of particles against one tile of references, queued on the device: pt the particles' packed terms
    !! (1, 4nk, pftsz+1, ROWS_TILE), g the references' tile (4nk, 2 rt, pftsz+1), iw the particles' inverse
    !! normalisations and temps their temperatures (1, 1, ROWS_TILE), u the pairs' variates (rt, ROWS_TILE). Each
    !! result is (rt, ROWS_TILE): the drawn distance, the drawn rotation, the row minimum
    subroutine score( self, pt, g, iw, temps, u, dists, irots, dmins, status )
        class(pftc_rows_mlx), intent(inout) :: self
        type(mlx_array),      intent(in)    :: pt, g, iw, temps, u
        type(mlx_array),      intent(inout) :: dists, irots, dmins
        integer,              intent(out)   :: status
        type(mlx_array), allocatable :: outs(:), souts(:)
        type(mlx_array) :: prod, re, im, cplx, bins, weighted, full, raw
        ! (2 rt, pftsz+1, ROWS_TILE): the real parts of the pairs' sums, then the imaginary ones
        call self%sums_kernel%apply([pt, g], souts, status)
        if( status /= 0 )then
            call release
            return
        endif
        prod  = souts(1)
        re    = mlx_slice(prod, 1, 1, self%rt)
        im    = mlx_slice(prod, 1, self%rt + 1, 2 * self%rt)
        cplx  = cmplx(re, im)
        bins  = mlx_permute(cplx, [2, 1, 3])
        ! Each pair's row over the rotations is the real part of the complex inverse transform of its weighted
        ! half spectrum, padded with zeros. MLX's inverse real transform is not used: it computes two batch
        ! elements together, so that a pair's row would depend on its neighbour in the tile
        weighted = bins * self%half_weights
        full     = mlx_ifft(weighted, 1, n=self%nrots)
        raw      = real(full)
        call self%kernel%apply([raw, iw, temps, u, self%par], outs, status)
        if( status == 0 )then
            dists = outs(1)
            irots = outs(2)
            dmins = outs(3)
        endif
        call release
    contains
        subroutine release
            integer :: i
            call prod%kill()
            call re%kill()
            call im%kill()
            call cplx%kill()
            call bins%kill()
            call weighted%kill()
            call full%kill()
            call raw%kill()
            if( allocated(outs) )then
                do i = 1, size(outs)
                    call outs(i)%kill()
                end do
                deallocate(outs)
            endif
            if( allocated(souts) )then
                do i = 1, size(souts)
                    call souts(i)%kill()
                end do
                deallocate(souts)
            endif
        end subroutine release
    end subroutine score

    !> the bytes one engine tile scored against one reference tile may hold on the device while it is evaluated,
    !! every array of score counted as if all were alive at once: a pair's sums (8 a bin), their complex bins, a
    !! contiguous copy of them and the weighted ones (8 a bin each), the full-length complex transform (8 a
    !! rotation) and its real part (4 a rotation), the variates' contiguous copy (4) and the results (12); and a
    !! contiguous copy of the engine tile's particle terms
    integer(int64) function transient_bytes( self, nk )
        class(pftc_rows_mlx), intent(in) :: self
        integer,              intent(in) :: nk
        integer(int64) :: pairs
        pairs = int(self%rt, int64) * int(ROWS_TILE, int64)
        transient_bytes = pairs * (32_int64 * int(self%pftsz + 1, int64) + 12_int64 * int(self%nrots, int64) + 16_int64) +&
            &16_int64 * int(nk, int64) * int(self%pftsz + 1, int64) * int(ROWS_TILE, int64)
    end function transient_bytes

    subroutine kill( self )
        class(pftc_rows_mlx), intent(inout) :: self
        call self%sums_kernel%kill()
        call self%kernel%kill()
        call self%par%kill()
        call self%half_weights%kill()
        self%pftsz  = 0
        self%nrots  = 0
        self%rt     = 0
        self%exists = .false.
    end subroutine kill

end module simple_pftc_rows_mlx
