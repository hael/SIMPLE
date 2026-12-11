!@descr: numerical and memory-budget constants of padded volume reconstruction
module simple_defs_volume
use, intrinsic :: iso_fortran_env, only: int64, real32
implicit none
private
public :: REC_DEPOSITION_FLOOR, REC_REAL_BYTES, REC_COMPLEX_BYTES, REC_FFT_PEAK_BYTES, REC_CACHE_SETS
public :: REC_NATIVE_VECTORS, REC_PACKED_DIAGONALS

real,           parameter :: REC_DEPOSITION_FLOOR = 1.e-8
integer(int64), parameter :: REC_REAL_BYTES       = storage_size(0._real32) / 8
integer(int64), parameter :: REC_COMPLEX_BYTES    = 2 * REC_REAL_BYTES
integer(int64), parameter :: REC_FFT_PEAK_BYTES   = 128 !< live allowance per padded voxel, including FFT scratch
integer(int64), parameter :: REC_CACHE_SETS       = 2   !< retain up to two working sets for forward and inverse FFT reuse
integer(int64), parameter :: REC_NATIVE_VECTORS   = 8   !< b, x, r, p, Hp, z, envelope and mask
integer(int64), parameter :: REC_PACKED_DIAGONALS = 2   !< kernel including prior, and preconditioner
end module simple_defs_volume
