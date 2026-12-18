# Cartesian scale invariance: centered B-spline contraction

## Contract and correction

Keep the existing correlation objective, gradient, Gauss-Newton matrix, precision kinds,
scale-invariance fixtures and tolerances. The failed Linux check measured 1.8747247e-7
against 1.73e-7. Its end-to-end comparison includes reference preparation and the
single-precision B-spline contraction shared by the float32 and double-accumulation
calculators; it does not isolate the correlation kernel's reduction.

`bspline3_gather` now subtracts the stencil's central Fourier coefficient from all
27 taps before the separable contraction. It adds that coefficient back only to the
value. B-spline weights sum to one and their derivatives sum to zero, so this preserves
the exact-arithmetic interpolant while removing the common component from cancelling
float32 derivative sums. The central coefficient follows the same packed/Friedel
conjugation as the other taps. Both point and array entry points use this body.

The production change is local to `simple_cartesian_fourier.f90`. Neither correlation
normalization nor the solver's stopping floor changes. Other gathers in that module
are untouched; continuous Euclidean and correlation refinement both use the changed
B-spline body and are both in the validation scope. Temporary calculator instrumentation
was removed. No existing assertion, tolerance or fixture was weakened.

## Regression and negative control

`test_bspline3_constant_offset` adds 84 assertions to the existing Cartesian Fourier
tester: exact value and zero gradient for constant real fields at three amplitudes;
gradient identity and value restoration for an exactly representable real offset of
an asymmetric complex field. Locations include negative/Friedel coordinates, periodic
edges and both sides of stencil switches. The offset fixture preserves all stored
coefficient differences exactly, so exact derivative identity is the relevant contract.

The accompanying `cartesian_scale_invariance_negative.patch` restores the original
contraction while retaining the new test. That control fails 22 of the 455 Fourier
assertions on this host; the original scale-invariance failure was also reproduced
before the change. The corrected complete Cartesian unit suite passes 1709/1709.

## Validation

Observed on Linux x86-64, Intel Xeon Platinum 8268, GNU Fortran 15.2.0,
Release `-O3 -march=native`, using the existing `/home/cyril/Simple/build`.

- Incremental complete build and complete UI validation: pass.
- `unit_cart_align3D`: 1709/1709, normal and reverse suite order.
- Scale-invariance objective / gradient-step / matrix errors:
  2.970e-9 / 6.731e-8 / 1.451e-7; unchanged ceilings 5.12e-8 / 1e-7 / 1.73e-7.
- Independent-oracle LM decision checks: no acceptance changes; both margins pass.
- Fast gate, including all source checks: 15/15, 22.49 s. Restricted execution initially
  failed local socket/process checks; the complete rerun with host access passed.
- `lib_cart_align3D`: pass, 25.96 s.
- Normal installation into the existing build prefix: pass; installed/build executable
  build IDs match (installation changes RPATH, so file hashes differ).
- Full `cont_refine3D_1jxy`: pass, 754.61 s; 79 asserted checks and 113 metric
  rows, none failed. Includes both objectives, distributed workers, polar/Cartesian
  continuation, in-place continuation and nonuniform reconstruction handoff.
- `cont_refine3D_bench nthr=1 nptcls=500`: normal completion, 293.5 s; both
  local and capture regimes, both objectives. Each case accepted all 500 solves,
  had no invalid numerics and put all 500 particles inside the truth basin.

Benchmark work counts (one thread; no before/after speedup claim):

| Case | LM iterations | Calculator passes | Passes/solve | Pixel evaluations |
|---|---:|---:|---:|---:|
| Local Euclidean | 1974 | 1980 | 3.960 | 24298560 |
| Local correlation | 1988 | 1992 | 3.984 | 24445824 |
| Capture Euclidean | 3075 | 3088 | 6.176 | 5348416 |
| Capture correlation | 3128 | 3156 | 6.312 | 5466192 |

The first full workflow attempt was stopped after detecting older installed workers;
only the rerun after installation counts as validation. The precision policy's legacy
`simulated_workflow suite=1jxy` entry is retired by the current test-environment policy;
the active Cartesian 1JXY gate is used here. No macOS or real experimental-data result
is claimed. Logs and diagnostic controls are under `/tmp/simple-cc-analysis.A0D4G5`.
