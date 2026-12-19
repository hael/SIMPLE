# Precision validation policy

Scope: how a change to the arithmetic precision of a numerical path is validated. That covers a float32 kernel,
a reduction order, a stored grid's kind, or a host/device boundary. It applies to the CPU kernels that mirror the
GPU route's numerics and to any later backend. The precision each path uses today is stated where the path is
owned (`3D/refine3D_policy.md`: the matching tail and the continuous Cartesian kernel). This policy states what a
change must show.

## 1. The arithmetic contract

- Bulk per-element work and bounded partial sums are float32; small host-side constants, the combination of the
  partials and the final decisions are double. This is the GPU route's boundary (`mlx-fortran`,
  `docs/algorithms/11_precision.md`), and the CPU exercises it now.
- **Centre before rounding.** Never round a large absolute quantity to float32 and then take a small difference
  of it. Remove the common part first: a per-row anchor of log scores, a residual instead of a difference of
  powers (1 - cc = |m - x|^2/2), spatial moments about a point near the mass. A scale factor rounded to float32
  gets its exact ratio restored in double.
- A compensated float32 sum (`sum_compensated`, `cumsum_compensated` in `simple_math.f90`) loses its correction
  under reassociation: never in an `!$omp simd` reduction, never under fast maths.
- Double is an oracle and a host-side finaliser, never a production fallback or a switch.

## 2. What a precision change must show

Every rule below is a gate, judged on the change before it is committed.

1. **An independent oracle.** The reference computes in double from the inputs (the stored float32 coefficients
   and observations are data) and shares no intermediate with the production path: not its FFT, its gather, its
   grid, its location or its memo. A "double" production kernel that reads float32 intermediates is not an oracle.
   Truth-based checks complement it: noise-free data at the exact pose, finite differences, closed forms.
2. **Judge the decision.** For each float32 quantity, name what consumes it: an argmax, an accept/reject test, a
   stopping test, a cumulative-probability draw, a width. Assert that the decision agrees with the oracle's
   wherever the oracle resolves it. Judge a stochastic decision by its distribution (total variation, log odds in
   nats), never by identical draws at unresolved cumulative-probability boundaries. A bound on a scalar error is
   evidence, not a gate.
3. **Errors in the consumer's units, with a margin of 10.** Express the float32 error in the units of the
   threshold it feeds and keep it at a tenth of that threshold, at the smallest value the consumer acts on.
   Section 3 lists the consumers.
4. **Invariances.** Every offset or scale the mathematics ignores must leave the decision unchanged across
   representable extremes. Examples: a common energy offset of log scores; the amplitudes of observation and
   reference under cc; the whitening scale under euclid; the shift origin of a moment. Use factors that are not
   powers of two, so the inputs really round.
5. **The adversarial range.** Test beyond observed production values, and say which cases are stress cases:
   - temperatures up to 1e6;
   - high signal-to-noise (a small 1 - cc);
   - large boxes and high frequencies (large |loc|);
   - bands with DC;
   - narrow posteriors far from the origin;
   - an annealed mode apart from the physical one.

   Agreement on a typical fixture or a benchmark (for example "0.016 % of draws changed") is a measurement, not a
   guarantee.
6. **Tolerances fixed before the run that judges them.** A tolerance in a consumer's units follows from rule 3. A
   tolerance calibrated on seeds is frozen from seeds never run before, and then judged on other seeds. A
   calibration whose largest error exceeds its ceiling is a stop, not a cap at the ceiling. Never relax a
   tolerance to pass.
7. **A negative control.** Keep the replaced arithmetic as a patch beside the change. It must fail the same
   assertions, at the same tolerances, that the change passes, with the mechanism stated.
8. **Workflow and order.**
   - the touched area's unit suites, also with `SIMPLE_UNIT_ORDER=reverse`;
   - the fast gate;
   - `simulated_workflow suite=1jxy` against the truth (FSC 0.143);
   - the area's behaviour gate (for the continuous kernel: `lib_cart_align3D`, `cont_refine3D_1jxy`,
     `cont_refine3D_bench` work counts);
   - byte identity on every path the change claims not to touch, at one thread on frozen installs.

## 3. Decision consumers

| Consumer | Decision | Threshold | Where |
|---|---|---|---|
| `shiftmap_draw` | rotation and shift mode, posterior mass, evidence, width | resolved log-mass gaps; total variation | `simple_polarft_shiftmap.f90` |
| `draw_posterior_row` | keyed draw from a row | cumulative-probability spacing | `simple_eul_prob_tab_utils.f90` |
| `lm_solve` acceptance | accept a trial | actual/predicted >= 0.25 | `simple_lm_solver.f90` |
| `lm_solve` stop | end a solve unevaluated | predicted < 3e-5 of abs(f) for the pose solves (library default 1e-6) | `simple_defs_cartft.f90` (`CARTFT_LM_RELATIVE_TOL`), `simple_lm_solver.f90` |
| `cartft_pose_opt` | an accepted step ends a solve | 1e-8 rad or px (`NEGLIGIBLE_STEP`) | `simple_cartft_pose_opt.f90` |
| continuous pose endpoint | the pose committed | Gauss-Newton step against the oracle's, 1e-7 rad or px | `simple_cartft_calc_tester.f90` |

## 4. Mechanisms found

Each was missed by a check that met at least one rule of section 2 but not all.

- **Absolute log masses stored in float32** (`shiftmap_draw`). At temperature 1e6 the log masses lie near
  -1e7, where adjacent float32 values are 1 apart. A planted gap of 0.03 disappeared, so a common energy offset
  changed the mode. Then the mode was taken from that rounded grid as well. The fix is centred scores. Earlier
  checks bounded scalar errors on typical inputs and reused the production FFT and grid.
  (`AI_notes/notes/completed/float32_precision_diagnosis.md`)
- **Uncentred spatial moments.** A two-point width at radius 16 cancelled to zero. The fix is centring near the
  physical mode, not the annealed one.
- **1 - cc from float32 sums of the cross term and the power.** The Gauss-Newton step was accurate to 2e-8, but
  the objective's absolute error of about 1e-8 broke finite-difference checks and LM acceptance near a clean
  optimum. The fix is the residual form. A gate on the step alone could not see it.
  (`AI_notes/notes/completed/cont_cc_residual_kernel.md`)
- **Normalisation by float32-rounded scales** (the residual form's first version). This gave a coherent
  relative error along the model gradient, which the tangential Gauss-Newton matrix amplified. The fix is the
  exact ratios restored in double.
- **A double kernel used as the oracle while it reads float32 data paths** (`pose_normal_terms_dp`). It takes
  the location in float32 (its rounding step is about 8e-6 at |loc| ≈ 92) and contracts the B-spline in
  float32. Both float32 kernels were judged against it. Against the double oracle of `oracle_objective` the
  gradient step still holds (section 5). The objective comparison does not.

## 5. Rulings and open items

- **The LM acceptance margin** (`test_sp_kernels_lm_decision`, box 96, band to 46, noise from 0.05 to 4 times the signal's rms).
  The trials are the damped Gauss-Newton steps that `lm_solve` would evaluate, down to its floor of 1e-6 of
  abs(f). The largest change of the acceptance ratio against the double oracle:

  | kernel | euclid | cc |
  |---|---|---|
  | production float32 | 0.42 | 0.164 |
  | double kernel (float32 location and gather) | 0.34 | 0.163 |
  | double oracle with only the location rounded to float32 | 0.14 | 0.145 |

  The margin of rule 3 is 0.025. No acceptance changed in about 1,000 trials, because real trials rarely sit near
  0.25. The location's absolute rounding is most of the error; the float32 contraction is the rest for euclid.

  **Resolved (2026-11-30): the pose solves stop at 3e-5** (`CARTFT_LM_RELATIVE_TOL`, both `predicted_tol` and
  `accepted_tol`); other LM clients keep 1e-6. The error falls as the floor rises (production kernel, calibration
  seeds 20261130/31):

  | floor | euclid | cc |
  |---|---|---|
  | 1e-6 | 0.42 | 0.164 |
  | 7e-6 | 0.060 | 0.015 |
  | 2e-5 | 0.031 | 0.0066 |

  3e-5 was chosen from that trend and judged on seeds 20261201/02 never run before: 0.016 (euclid) and 0.0093
  (cc), no decision changed. The test now asserts the margin on all four seeds (largest 0.018). On
  `cont_refine3D_bench` seed 2 the floor cuts LM passes per solve by 11 to 14 % with median errors and basin
  fractions unchanged to the third digit; `lib_cart_align3D` and `cont_refine3D_1jxy` pass. Not taken: (a) the
  gather's fractional offset in double (0.36 and 0.122 at 1e-6, and an exact-pose rollback test broke), and (c)
  documenting a missed margin.
- **The Gauss-Newton step against the double oracle** (`test_sp_kernels_oracle_step`) reached 6.7e-8 (euclid)
  and 4.2e-8 (cc) in the original validation. On Ubuntu the 64-pixel cc reduction later reached 1.062e-7
  away from the truth. The cc kernel now combines 8-pixel partials in double, with the Release ceiling
  unchanged at 1e-7 (`AI_notes/notes/completed/cartesian_cc_block.md`).
- **The cc step tolerance** sits at its ceiling: one calibration seed of twenty gave 1.078e-7. The maintainer
  ruled (2026-11-30) that it stays capped at 1e-7 and the judged seeds decide, which pass. An exception for this
  kernel's calibration: rule 6 holds for later ones.
- **Not yet covered:** GPU FFT and reduction behaviour, reduced-precision matrix product modes, device bit
  identity.

## 6. Where the checks live

- PFTC: `simple_polarft_shiftmap_tester.f90` (`test_residual_precision_oracle`, `test_shiftmap_energy_offset`,
  `test_narrow_offset_width`), `simple_eul_prob_tab_tester.f90`, `simple_math_tester.f90` (compensated sums).
- Continuous pose: `simple_cartft_calc_tester.f90`:
  - `test_euclid_kernel_single_precision` and `test_cc_kernel_single_precision` (against the double kernel);
  - `test_sp_kernels_oracle_step`, `test_sp_kernels_lm_decision` and `test_cc_kernel_scale_invariance` (against
    the double oracle);
  - the unit suite's noise-free, finite-difference and Hessian oracle checks.
