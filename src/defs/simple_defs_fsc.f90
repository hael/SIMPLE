!@descr: constants of the phase-randomization-corrected FSC: the seed of its one draw, its guards, outcomes and final mask copy
module simple_defs_fsc
use, intrinsic :: iso_fortran_env, only: int64
implicit none
private

public :: FSC_PHASE_SEED, FSC_RANDOMIZED_WARN
public :: FSC_CORR_PHASE_RANDOMIZATION, FSC_CORR_NONE_NO_ONSET, FSC_CORR_NONE_NO_MASK, FSC_CORR_NONE_UNMASKED_FINER
public :: FINAL_NU_ENVELOPE_FBODY

! one deterministic draw, RELION's default --random_seed 0
integer(int64), parameter :: FSC_PHASE_SEED               = 0_int64
! RELION's warning: the randomized masked FSC above this at the reported shell
real,           parameter :: FSC_RANDOMIZED_WARN          = 0.10
! the curve the corrected FSC took (phase_rand_fsc)
integer,        parameter :: FSC_CORR_PHASE_RANDOMIZATION = 0
integer,        parameter :: FSC_CORR_NONE_NO_ONSET       = 1
integer,        parameter :: FSC_CORR_NONE_NO_MASK        = 2
integer,        parameter :: FSC_CORR_NONE_UNMASKED_FINER = 3

! a particle final's copy of the last refinement's nu envelope, kept through the reconstructions before the final
character(len=*), parameter :: FINAL_NU_ENVELOPE_FBODY = 'final_nu_envmask3D_state'

end module simple_defs_fsc
