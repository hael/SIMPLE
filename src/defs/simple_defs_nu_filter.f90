!@descr: null calibration and morphology settings for the NU cutoff envelope
module simple_defs_nu_filter
implicit none
! Minimum full-weight dilation-ring population for the solvent median and MAD.
integer, parameter :: NU_ENV_MIN_NULL_VOXELS        = 1000
real,    parameter :: NU_ENV_MIN_NULL_FRACTION      = 0.02
real,    parameter :: NU_ENV_MIN_COMPONENT_FRACTION = 0.1
real,    parameter :: NU_ENV_GROW_A                 = 1.
real,    parameter :: NU_ENV_EDGE_A                 = 6.
end module simple_defs_nu_filter
