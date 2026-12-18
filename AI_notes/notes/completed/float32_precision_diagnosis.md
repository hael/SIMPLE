# Float32 precision diagnosis

Completed 2026-11-30: PFTC CPU precision policy implemented and simulated tests
passed. Historical PfCRT attribution and GPU execution remain unverified.

## Contract

Diagnose the PfCRT regression with deterministic simulations and independent
truth calculations. Preserve the shared PFTC reference memo and float32 hot
loops. Higher precision is an oracle, not a production fallback. Keep the disk
policy fixed at starting commit `fbd0050ed`; the experimental logs used
`36107a9b`, so a simulated finding alone does not attribute that run's failure.

## Why the PFTC memo/summation rewrite stays

Commit `23eb95cc2` consolidated duplicated reference caches into one layout
read by both block and per-pair kernels. Its documented motivation was the
Slurm memory ceiling: the duplicate cost 6.6 GiB per part at 20,000 directions,
100 shells and 111 bins. The particle memo grew by about 0.14 GiB at batch 400.
Those are the commit's measurements, not new measurements here. The per-pair
dot-product summation order changed and therefore changed last bits; the
rewrite was not intended to change the matching objective. This investigation
retains that layout and those summations and tests them against direct residuals.

## Implementation and validation

1. Extend the existing polar shift-map kernel suite with direct residual
   calculations on planted, CTF-modulated polar observations. Compare the full
   memo/FFT/scoring path with an independent double loop and compare posterior
   odds, including ambiguous references, colored noise and amplitude scaling.
2. Test shift-map decisions and probabilities with controlled cross terms and
   common energy offsets. The probability law must be independent of a common
   energy offset. Assert resolved modes and distribution errors, not identical
   draws at every cumulative-probability boundary.
3. Isolate any red test before changing production arithmetic. Fix the owning
   numerical routine in float32, retain a failing old-arithmetic control, and
   exercise the relevant simulated workflow and existing area/fast gates.
4. Record measured errors, limits and remaining coverage here. No new CTest
   entries, tolerance relaxation, memory-layout rollback or experimental-data
   campaign is part of this change.

## Findings and runs

- Existing precision checks reuse the computed FFT/grid and only bound final
  scalar error; they do not independently test the memo path or the sensitivity
  of posterior decisions to a common log-mass offset.
- The new fixed-seed direct-residual test exercises both halves, three amplitude
  scales, three noise levels, a nearby and unrelated reference, and unshifted
  and shifted particle memo paths. The independent complex-double residual
  calculation does not use the production FFT scores. Maximum normalized-loss
  error is `3.7360e-7`; populated relative-logit error is `3.8243e-3` nat;
  posterior total variation is `9.5581e-4` at inverse temperatures 100, 1000
  and 10000. These maxima include the joint distribution over competing
  references and rotations, as well as each conditional rotation row. This
  supports the current memo arithmetic on these cases, without
  claiming that all possible inputs or the historical rewrite are exonerated.
- The four-state posterior test checks 49,152 stratified draws across four
  inverse temperatures and three representable common score offsets. All
  decisions separated from CDF boundaries agree; maximum probability error is
  `1.3812e-9`. It deliberately does not require identical stochastic decisions
  at numerically unresolved boundaries.
- The controlled shift-map test exposes a defect in `shiftmap_draw`: forming
  large absolute log masses in float32 erases small resolved differences. A
  common reference-energy offset changes the selected rotation/shift, posterior
  mass, evidence and physical width. Two cross-term baselines, inverse
  temperatures 128, 8192 and 1048576, and energy offsets 0, 1 and 8 are tested.
  The largest temperature is an adversarial stress case, not an observed
  PfCRT temperature. The unrounded scalar oracle resolves the planted mode in
  every case.
- For example, `T=1048576` and common loss 10 put the absolute log mass near
  minus 10.5 million, where adjacent float32 values are 1 apart. The planted
  neighbouring log-mass gap is only `0.03125`. Rounding before removing the
  offset destroys that distinction; normalizing the rounded scores afterward
  cannot recover it.
- The 1,236-check score-centering suite, built against the unchanged starting
  `shiftmap_draw`, fails 37 assertions; maximum total variation is `0.17923`.
  Restoring only the correction makes all 1,236 pass, with maximum total
  variation `1.0589e-8`. Assertions and tolerances are identical in this
  before/after control. The old ordinary scoring check now compares relative
  log masses, since the private work grid intentionally omits a common
  constant; its tolerance is unchanged, and absolute evidence is checked
  separately.
- Source comparison with `df7810e2f^` separates two issues. Before that commit,
  `shiftmap_draw` selected its mode from an unrounded double scalar but already
  stored absolute log masses in a float32 grid for probabilities and moments.
  The commit moved the mode selection onto the rounded grid as well. The
  scalar oracle in the new test resolves all planted modes; the starting
  float32 implementation does not. Probability sensitivity from storing
  absolute scores therefore predates that change, while the mode-selection
  change exposes an additional failure. This is source/controlled-fixture
  evidence, not a reconstruction run of the historical binary.

## Correction and numerical contract

### CPU policy before GPU integration (maintainer clarification, 2026-11-30)

The `mlx-fortran` toys are prototypes, not an integrated SIMPLE backend. Their
`doc/algorithms/11_precision.md` explicitly permits host double constants and
final decisions, with bulk products, exponentials and partial sums in float32.
The CPU must exercise those boundaries now. The centered coefficients follow
that policy, but the current per-cell double exponentials and moment sums do
not. Extend this change in the PFTC path as follows:

- Form centered cell weights and moment terms in float32. Accumulate bounded
  float32 partials with compensation, then combine only those partials on the
  host in double. Center spatial moments as well as energy scores to avoid
  variance cancellation for concentrated posteriors away from the origin.
- Use compensated float32 totals/CDFs in the row draw, matching the toy's
  arithmetic boundary for the fused posterior tail.
- Keep helpers in the existing mathematical owner, with closed-form reduction
  tests. Add a narrow spatial-posterior test and rerun the precision, area and
  workflow checks. No blanket kind substitution, backend switch or MLX dependency.
- This scope is PFTC matching/posterior arithmetic; the toy PCG, projector and
  continuous-pose kernels are not being integrated by this change. CPU testing
  cannot reproduce MLX-specific FFT errors or establish device bit identity.

### Centered scores

For rotation `r`, write the loss as `o(r) + s(r)*g(j,r,k)`, where `s < 0`.
Let `a(r) = max(g(:,r,:))`, `b(r) = o(r) + s(r)*a(r)`, and `c = min(b)`.
The same law can be evaluated using

```
relative_log_mass = log_area - prior
                  - T*(b(r)-c) - T*s(r)*(g(j,r,k)-a(r))
log_evidence = -T*c + logsumexp(relative_log_mass) - log_prior_normalizer
```

The row anchors are subtracted before the float32 cell arithmetic. The two
data penalties have the same sign, avoiding cancellation between a large
reference energy and a large cross term in each cell. Each rotation gets its
own anchor: a single cross-term anchor can leave cancellation between
rotation-dependent reference/cross energies.

The reference memo layout, shell summation and float32 grids remain unchanged.
New scratch consists of one float32 and one double vector of length `nrots`,
plus one angular row of float32 work. The old double moment vector is removed;
there is no second reference memo.

### Float32 reductions and spatial centering

`shiftmap_draw` now forms relative weights, physical-temperature weights and
weighted spatial moments in float32. `simple_math` owns compensated float32
totals and prefixes. A row's total and moments are finalized in float32; only
those bounded partials are combined in host double, including the final
variance and evidence. Sampling selects a row from those partials, then uses
its float32 CDF. `draw_posterior_row` uses float32 compensated totals and CDFs,
including the cast of the keyed variate, as in the toy's fused tail.

Spatial moments are formed relative to a point near the posterior mass rather
than as absolute second moments. The narrow-width test puts two peaks at
radii 16 and 16 + 1/1024 pixels, in three rotation frames. Its independent
two-point formula gives a width of `4.8828124977e-4` pixels. The observed error
is `2.2736e-13`. A control that disables only the spatial centering fails four
of 1,242 kernel assertions (exit 1), with maximum width error `2.4314e-3`.
This demonstrates why merely changing moment accumulator kinds is insufficient.
The second spatial control adds a prior that puts the annealed mode at zero
and the physical posterior at radius 16. Centering on the annealed mode returns
zero width and fails one of 1,244 assertions; centering on the physical mode
recovers `1.2264e-5` pixels with error `7.6053e-12`.

Host double constants, row-partial combination and final decisions follow the
hybrid policy explicitly documented in `mlx-fortran/doc/algorithms/11_precision.md`.
No double per-cell exponential or moment product remains in this shift-map
path. The current toy map graph's absolute scores and raw moments will need
the centered formulation when integrated. No MLX source was changed here.

## Validation status

Observed on macOS, gfortran 16, existing Release build, starting `fbd0050ed`:

- Incremental build: PASS, including the restored implementation after all
  negative controls. Release uses `-O3 -mtune=native -fPIC`, without fast math.
- `unit_pftc_align2D3D` with `SIMPLE_UNIT_ORDER=reverse`: PASS, 15 groups and
  8,072 assertions, now exercising float32 bulk reductions.
- `unit_numerics` with reversed suite order: PASS, 2,384 assertions, including
  exact binary increment and prefix checks for the compensated sums.
- Initial centered-score implementation: fast gate PASS (15/15, 56.92 s),
  installed `simulated_workflow suite=1jxy` PASS (1,225.8 s), with truth
  FSC=0.143 at 4.16 A in both shared and two-part reconstruction. This run
  predates the additional float32 reduction changes.
- Final-policy fast gate: PASS, 15/15 entries in 59.11 seconds, including all
  static checks. Installation: PASS.
- Final-policy `simulated_workflow suite=1jxy`: PASS, exit 0, 1,288.4 seconds.
  Shared and two-part truth FSC=0.143 both 4.16 A; whole-volume correlations
  0.8498717 and 0.8498107. The complete recorded `metrics.tsv` is byte-identical
  to the initial centered-score run. This is a comparison of recorded metrics,
  not a claim that reconstructed maps are byte-identical or a timing benchmark.
- No Linux/BOX run, GPU execution, PfCRT rerun, commit or push.

Local logs: `/private/tmp/simple_precision_kernel_joint_control.log` (old score
arithmetic, exit 1), `/private/tmp/simple_precision_policy_uncentered.log`
(uncentered float32 moments, exit 1), and
`/private/tmp/simple_precision_policy_anchor_control.log` (annealed anchor,
exit 1), `/private/tmp/simple_precision_policy_area_final.log` and
`/private/tmp/simple_precision_policy_numerics.log` (final-policy areas),
`/private/tmp/simple_precision_workflow.log` (initial integration run), and
`/private/tmp/simple_precision_policy_workflow.log` (final policy).

The simulations prove float32 failure mechanisms and their local corrections.
They do not establish that these caused the historical PfCRT failure: that requires
a matched-seed reconstruction comparison. The PFTC memory improvements remain
intact, and no experimental-data campaign was needed to diagnose this defect.
