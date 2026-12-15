!@descr: constants of the resources subsystem: reserves, headroom, safety factors, parts per lane and a lane's least team
module simple_defs_resources
use, intrinsic :: iso_fortran_env, only: int64
implicit none
private

public :: RES_HOST_RESERVE_FRAC, RES_GPU_RESERVE_BYTES, RES_NODE_READING_TOL, RES_SAFETY_HEADROOM, RES_SAFETY_REFIT
public :: RES_PARTS_PER_LANE, RES_LANE_MIN_NTHR
public :: RES_SAFETY_PART, RES_SAFETY_MASTER, RES_SAFETY_FINAL

! what the plan never hands out: a fraction of host memory, and device memory per GPU lane
real,           parameter :: RES_HOST_RESERVE_FRAC = 0.10
integer(int64), parameter :: RES_GPU_RESERVE_BYTES = 4_int64 * 1024_int64**3
! a node reading moved by a planted allocation must move by its size within this fraction
real,           parameter :: RES_NODE_READING_TOL  = 0.05
! the safety factor: the largest measured over estimated ratio of a role times this headroom; above the refit bound
! the estimate misses a term
real,           parameter :: RES_SAFETY_HEADROOM   = 1.05
real,           parameter :: RES_SAFETY_REFIT      = 1.5
! the safety factor of each role: a part's iteration, the master's iteration, the master's native final
real,           parameter :: RES_SAFETY_PART       = 1.10
real,           parameter :: RES_SAFETY_MASTER     = 1.0
real,           parameter :: RES_SAFETY_FINAL      = 1.0
! the parts of a run per lane admitted at its start: one, while every part starts a process (more parts than lanes
! wait for lanes that stay resident)
integer,        parameter :: RES_PARTS_PER_LANE    = 1
! the least threads of a lane's team: the plan makes at most one lane per this many cores. On the M5 a lane of 5
! threads fills as many particles per thread as one of 10 (bgal, first look of 2026-12-14)
integer,        parameter :: RES_LANE_MIN_NTHR     = 5

end module simple_defs_resources
