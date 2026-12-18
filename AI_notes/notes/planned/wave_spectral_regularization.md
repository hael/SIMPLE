# Spectral regularization for wave reconstruction

Base SIMPLE `0d98910cbf7ecedaf0731b2f7d8b9522172bf1a0` with the working-tree
wave input checks. Reference SPECTER `4edbfe157397f8061302d718765aca081c7e2b1f`.

**Open.** With the dedicated calibration keys the prior-free flat pair gives 0.1822
and 0.1828 against the original truth-FSC floor of 0.21. The three-step wave pair
clears the floor on one sign. The [source and smoothing controls](#source-and-smoothing-controls)
leave the default estimator unchanged. The ribosome and Pt reruns, Dell calibration
timings and a decision on acceptance remain open.

1. Share the exact relativistic electron wavelength between CTF fitting, CTF application
   and wave propagation. Check the CTF and wave-forward suites.
2. Project both sides of nonlinear preconditioning. A nonzero supported gradient with
   a nonpositive preconditioned norm yields an indefinite solver result. The supported
   quadratic regression must reproduce the early stop on the base solver and reach
   the known minimum after the fix.
3. Calibrate the half-set wave prior and preconditioner at its independently reconstructed
   flat PCG start. Use two normalized directions per band, up to 45 bands, and one
   probe per shell from 0 through 8. Estimate SSNR from the paired flat starts with a
   five-shell mean and FSC bounds of 0.001 to 0.999. Preserve the meaning of `tau`
   as an SSNR multiplier and keep the existing particle preprocessing.
4. Run the same 64³ four-Gaussian phantom at 100 kV and 0.55 Å sampling, with the
   same 192 projections for each input hand, 30 Å support, C1 and four iterations.
   Primary acceptance is pooled masked FSC to the known potential at 1.35–1.17 Å.
   Require at least 0.21 on both hands, within 0.015 of live SPECTER from the matching
   flat starts (0.225407 negative and 0.224722 positive). The previous SIMPLE baseline
   was 0.125617 and 0.123520. The floor allows for local curvature estimation relative
   to the earlier joint-diagonal control (0.223063 and 0.222309). Require four accepted
   solver iterations and no false convergence.

| Phase | Owner | Exit |
| --- | --- | --- |
| Shared physics | `simple_math_ctf`, CTF fit and tests | Exact wavelength and CTF tests pass |
| Solver | `simple_nlcg_solver` and its existing suite | Regression fails on base and passes with the fix |
| Integration | Wave regularizer in volume and `simple_rec3D_wave_strategy` | Native wave run meets both FSC floors and retains half-map provenance |
| Verification | Static and fast gates, wave reconstruction integration test, same-phantom comparison | Record scores, stop reasons and any open validation |

## Initial results on the four-Gaussian phantom

Pooled masked FSC to the known potential at 1.35–1.17 Å, using the same poses,
noise draws and masks for each fit:

| Fit | Negative data | Positive data |
| --- | ---: | ---: |
| Original SIMPLE, matching sign | 0.125617 | 0.123520 |
| SIMPLE with exact wavelength alone, matching sign | 0.161717 | 0.165094 |
| SIMPLE with native wave calibration, matching sign | 0.223581 | 0.222809 |
| SIMPLE with native wave calibration, opposite sign | 0.108163 | 0.110180 |
| SPECTER, matching sign, from the same flat starts | 0.225407 | 0.224722 |

The flat-start voxel hashes match the exact-wavelength control for all four
halves. Each native solve accepted four steps with decreasing objective and
reported `maxits`. The two-iteration stop in the original SIMPLE runs reported
`converged`. The quadratic regression reproduced the premature stop on the
old solver independently of the microscopy model.

The native calibration uses SIMPLE's FSC shells, the fixed solve support,
and analytic tangent norms. The SPECTER reference uses its own grid, probes
and image preprocessing. The remaining FSC differences are 0.001826 and
0.001913. This experiment validates the potential map against truth with a
fixed dose. The fitted-gain diagnostic was zero for this phantom before and
after the changes.

The forward reference arrays were regenerated with
`scripts/tools/generate_wave_projector_golden.py` in the pinned SPECTER
environment. Replaying the historical wavelength and interaction constant
reproduced the old arrays to 2.85e-6 relative RMS or better. The acceptance
tolerances stayed at their original values. With the exact wavelength, the
largest relative RMS error was 0.0103 with the default interpolation window
and 5.84e-5 with the seven-tap window.

The macOS Release build and installation passed with GNU Fortran 16.2.0.
The static gate, all 15 fast tests, the PCG `rec3D_solve` test, the wave
projector thread-identity cases, the wave reconstruction library sub-suite
and the strict documentation build passed.
Curvature calibration took 6.4–6.8 seconds per half on the matched 64³ runs,
using four threads per reconstruction.

The wave library sub-suite used its 128³ multislice phantom. Beyond the
curvature limit, truth FSC was 0.7967 for the flat start, 0.8353 for matching
Rytov and 0.5836 for the opposite sign. All 12 assertions passed, including
the output provenance checks.

The full reconstruction library suite completed with 10 passing groups and
2 failing groups. The 12 failures were PNG plot assertions in fraction dose
export and dose filter. The EPS renderer ran and PNG conversion requires
Ghostscript (`gs`), which was unavailable. An earlier unmodified build
(`ed2d37181`) reproduced all 12 failures.

## Pre-commit review

The prior-free PCG pair now supplies `diag%fsc` for both prior estimates. The wave
Jacobian is still evaluated at the regularised flat start of each half. The wave SSNR
uses a centered five-shell average with constant edge extension and copies shell 1's
estimate to DC. A local mean lets SSNR recover above a dip. A cumulative minimum
would give every higher shell the strongest penalty seen so far. Both estimates
can over-penalise a whole band where the flat model has lost signal.

The signed four-Gaussian experiment uses the same inputs, masks, four Rytov steps and
`tau=1`. The isolated FSC-source control retains the previous probes, DC and monotonic
smoothing. The next two rows share run seed 20260923, half-specific probes, shell-1
DC and the corrected unfilter. Scores use the regularised mean against known truth,
pooled over 1.35–1.17 Å.

| Reconstruction | Negative data | Positive data |
| --- | ---: | ---: |
| Flat start | 0.144962 | 0.148082 |
| Before review, regularised-start FSC | 0.223581 | 0.222809 |
| Change only the FSC source to the prior-free pair | 0.181737 | 0.182577 |
| Prior-free FSC with cumulative minimum | 0.182077 | 0.182737 |
| Prior-free FSC with local mean | 0.182077 | 0.182737 |
| Local mean, opposite Ewald sign | 0.097823 | 0.103350 |

In the top shell the regularised-start half-pair FSC was 0.7503 and 0.7449,
respectively. The prior-free pair gave −0.0116 and −0.0100. Its smoothed FSC
reached the 0.001 floor and stayed there. Both smoothing rules produced voxel-identical
regularised and unfiltered halves. The corrected estimator misses the original
0.21 floor and the 0.015 SPECTER agreement margin on both signs. All eight
matched and opposite half solves accepted four loss-decreasing steps. The SPECTER
comparison conditions on the regularised flat starts and cannot establish SSNR accuracy.

For a corner-only comparison, the same final regularised maps and SSNR were
unshrunk in double precision, with the identical spatial support and scoring mask.
Zeroing radii strictly greater than the Nyquist radius reproduced the unfiltered
production maps to relative RMS below 2.2e-5 after support.

| Near-Nyquist score of unfiltered maps | Negative, corners amplified | Negative, corners zeroed | Positive, corners amplified | Positive, corners zeroed |
| --- | ---: | ---: | ---: | ---: |
| Even–odd FSC | 0.0833 | 0.0560 | 0.0632 | 0.0380 |
| Mean-to-truth FSC | 0.2058 | 0.1587 | 0.2064 | 0.1579 |

Corner amplification raised both correlations on this particular phantom. Either
direction of change in truth FSC is possible when support mixes Fourier modes.
The zero outside the measured sphere enforces the output bandwidth. The production
half-map FSC=0.143 crossing moved from 1.47 Å before review to 1.53 Å for both signs.

Each half diagnostic records the run seed, base FSC, effective SSNR, band radius
limits and curvatures, low-shell curvatures, particle evaluations and calibration
time. On the 64³ matched runs, 96 particles per half took 7,008 curvature evaluations
and 6.7–9.3 s per half with four threads. A separate production run repeated the
input rows to 1,000 per half to exercise subset calibration. It used 256 particles
for both probe samples, 18,688 evaluations and 14.9–18.4 s of calibration per half,
and took 48.5 s overall. Repeated observations test runtime and scaling only.
For 45 bands and two 256-row samples the calibration count is 25,344 per half.

The wave projector unit suite covers the local FSC rebound, DC, the exact Nyquist
boundary, separate band and low-shell particle-count scaling on identical views,
and seeded particle and Fourier draws. A 20,000-row sample checks nested prefixes
of 256, 400 and 1,000. Restoring the cumulative minimum and corner amplification
made the two corresponding regression assertions fail. With a preconditioner forced
to zero in a scratch build, the production command warned for both halves, reported
`indefinite` with zero accepted steps and returned each flat start to scale-conversion
roundoff (relative RMS below 1.7e-8).

The macOS arm64 Release build and install, all 15 fast suites, the PCG solve test,
the static gate and the strict documentation build passed. The 128³ wave reconstruction
library test passed all 12 checks. Between 2.72 Å and Nyquist it gave truth FSC
0.7967 for the flat start, 0.8355 for matching Rytov and 0.5817 for the opposite sign.
Its effective SSNR was already monotone. Calibration took 49.5–52.7 s per half on
four threads.

The 100 kV ribosome beyond 4.7 Å and Pt near 1 Å are still open for this estimator.
The local archive holds benchmark records. The original stacks and truth maps are on
the benchmark host, which timed out over SSH. The historical results above use an
earlier prior.

## Source and smoothing controls

The same 192 views of the four-Gaussian phantom were scored against the known
potential. The primary measure remains pooled masked truth FSC at 1.35–1.17 Å.
The 100 kV comparison reads the original signed stacks. Independent multislice
simulation at 300 kV keeps the potential, poses, CTF settings other than voltage,
noise draws, half assignments, sampling, support and dose. The noiseless image
standard deviation in noise units falls from 1.048 to 0.741. A second 300 kV
control increases the gain from 450 to 636.09 and 635.99 respectively, matching
that standard deviation for each sign. Neither control holds the lens transfer
function fixed. A 100 kV planar control simulates a projected phase object and
reconstructs with Rytov and `ewald=no`, keeping the 100 kV lens and dose.

Each condition uses the same prior-free flat PCG halves and the same regularised
flat starts for all six comparisons. The run seed remains 20260923. Moving the
draws into the calibration pass and Fourier probe family changes their keys.
Each half's curvature at its regularised start was stored at full precision and
reused after checking the start voxel by voxel. Both the prior and preconditioner
use the selected SSNR. The source and smoothing variants are experimental builds.

For the wave pair, start from the **prior-free** flat halves, omit the penalty
from the objective and the preconditioner, and take three independent Rytov
steps using data curvature alone. Compute SIMPLE's FSC on these two supported
maps before unshrinking. This costs four extra full gradient passes per half
plus subset work. The final solve always starts over from the regularised flat
halves, with `tau=1` and four undamped steps. All seven C1 conditions completed
every pilot and final step with decreasing objective and stopped at `maxits`.

The local rule uses the centred five-shell mean. The minimum rule takes the
running minimum of that same smoothed FSC. Both copy shell 1 to DC.

| Input | Regularised flat, local | Regularised flat, minimum | Prior-free flat, local | Prior-free flat, minimum | Prior-free wave, local | Prior-free wave, minimum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 kV negative | 0.163181 | 0.223489 | 0.182172 | 0.182172 | 0.213288 | 0.213288 |
| 100 kV positive | 0.165810 | 0.222619 | 0.182828 | 0.182828 | 0.184219 | 0.184219 |
| 300 kV negative | 0.158644 | 0.173686 | 0.104864 | 0.102528 | 0.144728 | 0.145076 |
| 300 kV positive | 0.154934 | 0.170088 | 0.104254 | 0.102143 | 0.108171 | 0.106237 |
| 300 kV negative, matched contrast | 0.213788 | 0.235310 | 0.187876 | 0.188199 | 0.200112 | 0.201175 |
| 300 kV positive, matched contrast | 0.210501 | 0.232166 | 0.187225 | 0.187563 | 0.176702 | 0.177011 |
| 100 kV planar | 0.168446 | 0.218979 | 0.196452 | 0.196452 | 0.198933 | 0.198933 |

The regularised source with a running minimum still wins in the planar control.
Curvature is therefore unnecessary for this advantage. At 100 kV the ranking
of the two flat sources reverses with smoothing. On the negative data, the
regularised source gives SSNR 0.167 at shell 26 and 0.879 at shell 30. The
running minimum holds it at 0.167 across that band. The prior-free flat estimate
falls from 0.076 to 0.001. The wave pair gives 0.064 to 0.007 on the negative
data and 0.054 to 0.0026 on the positive data. The historical comparison
therefore tests a particular combination of bias and smoothing.

This effect also appears within shells. The mean of the five shell FSCs restricted
to the scored band on the negative data was 0.225 for the regularised source
with the minimum, 0.131 for the prior-free flat pair and 0.188 for the wave pair.
The wave pair raises pooled truth FSC on both 100 kV signs, but the masked
relative error in volts rises from about 0.4315 to 0.445 on both. Only the negative
sign clears both the 0.21 floor and the 0.015 agreement margin to the earlier
matching SPECTER run. Retain the original acceptance criteria and keep the
wave-pair pilot experimental.

## Point-group and thread checks

The C2 control uses a quarter of the sum of the original potential and its
180° rotation around the z axis. Simulate negative-sign 100 kV multislice data
with the same poses and reconstruct with C2. At gain 450 the smoothed prior-free
flat curve was monotone. Both four-step results scored 0.123759. To exercise
near-zero fluctuations, reduce the gain to 150 and use four independent unit
Gaussian noise draws. Each rule uses the same data, calibration and starts
within a row. Scores use the original mask and frequency band after 16 steps.

| Noise seed | Local mean | Running minimum |
| --- | ---: | ---: |
| 47934 | 0.046485 | 0.046530 |
| 47935 | 0.057977 | 0.057977 |
| 47936 | 0.083308 | 0.083307 |
| 47937 | 0.050309 | 0.051334 |

All 16 half solves accepted 16 loss-decreasing steps with no restarts or
backtracks. At seed 47937 the last-shell SSNR rebounded to 0.030565 locally
and stayed at 0.001924 with the minimum. The final projected gradient norms
relative to their own initial values were 0.078 and 0.078 locally, 0.243 and
0.239 with the minimum. Each rule changes the objective as well as the
preconditioner. These histories show no solver breakdown on this C2 test.
They do not establish a condition number or generalise to other groups.

The native 100 kV negative solve produced byte-identical spectrum records at
1, 11, 16 and 24 threads in each half. The comparison covers the evaluation
count, 33 FSC and SSNR rows, 32 band rows and 9 low-shell rows. Timing is
excluded. The flat, regularised and unfiltered half-map voxels also agreed
exactly. The native solves reproduced the experimental prior-free flat control
on both signs.

The wave projector suite repeats the impulse responses of the two calibrated
diagonals and the unfilter twice at each thread count. Doubling the prior at
11 threads in a scratch build failed the assertion. An extra inverse-SSNR
element passed silently before the constructor check and now stops before
calibration. The installed reconstruction and numerics suites passed 3,472 and
2,725 assertions respectively. The 128³ wave integration suite passed all
12 assertions with truth FSC 0.7967 for the flat start, 0.8355 for matching
Rytov and 0.5817 for the opposite sign. The PCG solve test passed.
