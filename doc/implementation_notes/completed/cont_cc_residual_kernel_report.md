# Report: a float32 correlation kernel in residual form for continuous pose refinement

**Ready to commit, in two commits (section 9).** The Apple-silicon read was done on 2026-11-30 (section 6), the
open rulings were made, and the pose solves' floor was raised in a second change. This run is the Dell's half of
the plan. Run `cc_resid`, the Dell, 2026-11-30, base
`d860f264e`. The plan, [`cont_cc_residual_kernel.md`](cont_cc_residual_kernel.md), holds the detail in its Progress
section.

On the Dell the change is complete and passes every gate. Under the correlation objective (`objfun=cc`), continuous
pose refinement (`refine=cont` and the `pose_cont` follow-up) now runs a single-precision (float32) kernel. It works
on the per-pixel residual of two unit-norm images: m = M/|M|, the model M (the reference projected at the pose)
scaled to unit norm, and x = X/|X|, the observed particle X likewise, so that 1 - cc = |m - x|^2/2. The kernel is
the central processing unit's (CPU's) mirror of the numerics the graphics processing unit (GPU) route will run.

Terms used below. A pixel-evaluation is one pixel of one objective pass. Passes per solve count the objective passes
of one particle's pose search. The benchmark `cont_refine3D_bench` has two regimes: local (poses 2 degrees off the
truth) and capture (15 degrees off). LM is the Levenberg-Marquardt optimiser of that search, and DC is the
zero-frequency pixel.

## 1. What was learned

- **The naive float32 correlation kernel resolves the gradient but not the objective.** The naive form builds
  1 - cc = 1 - cross/sqrt(power_X power_M) from float32 partial sums added in double.
  - Its Gauss-Newton step is the pose change that a gradient error causes through the curvature matrix. It is
    within 2.2e-8 radians or pixels of the double kernel's at the true pose on the tester's three seeds, and within
    4.0e-8 over twenty. The 1e-7 ceiling is therefore met.
  - The plan's premise was that it would not be. The pre-registered negative control, which had to exceed 1e-6,
    stayed about 45 times below it; in the plan's words, the control passed.
  - Its objective, though, carries an absolute error of about 1e-8 whatever the value of 1 - cc. Where noise-free
    data equal the model it gave -4.4e-8, a correlation above one, against about 1e-15 in double.
  - Dispatched, it failed eight unchanged assertions of the unit suite `unit_cart_align3D`, all on noise-free
    particles:
    - three that 1 - cc be below 1e-10 at the exact pose;
    - three centred-difference gradient checks, with errors up to 0.63 against a tolerance of 0.03;
    - two second-difference Hessian oracle checks, 6.4e-2 against 2e-3.
  - In the benchmark's capture regime it rejected 61, 49 and 70 LM steps per 10,000 solves on seeds 0 to 2, where
    the base rejects none. That added 56, 48 and 66 passes, about one each, and lifted passes per solve out of the
    base's range on two of the three seeds.
  - A control that measures only the gradient step could not see any of this.
- **The residual form removes that error near a clean optimum.** The model's norm is summed first, then one pass
  forms the sums of r = m - x.
  - At the noise-free exact pose, 1 - cc becomes 3e-15.
  - The gradient check's worst error becomes 5.4e-3, against 5.8e-3 for the Euclidean float32 kernel.
  - The Hessian oracle gives 4.7e-5 and 8.4e-6, against the double base's 4.6e-5 and 4.9e-6.
  - In the capture regime the LM rejects no step. Passes per solve, pixel-evaluations and committed solves equal the
    base's on every seed.
  - On noisy particles (1 - cc of 0.03 to 0.6) the residual is not small. There the residual form's objective error
    is about half the naive's (2.6e-8 against 5.4e-8, largest over 20 seeds), and the pose that a comparison of
    objectives resolves is about 2.5e-4 radians for the residual form against 2.7e-4 for the naive.
- **Normalising inside a float32 pass leaves a coherent error.**
  - The first residual version scaled M and X by 1/|M| and 1/|X| rounded to float32. That gives m and x a common
    relative error of up to about 6e-8, lying along the model-gradient direction, which the tangential Gauss-Newton
    matrix inverts poorly. Its step error away from the truth reached 1.22e-7.
  - Correcting the sums in double for the exact scale ratios costs one more sum. On the same seeds it brought the
    largest step error to 8.7e-8. On fresh seeds the largest was 1.078e-7 on one seed of twenty, with a median of
    4.7e-8.
- **The cost.** The residual kernel takes 13.8 % (local) and 19.1 % (capture) less time per pixel-evaluation at 24
  threads, and 18.6 % and 22.5 % less at one pinned thread. The naive kernel was 3.4 points cheaper in the local
  regime at 24 threads and 1.8 points at one thread. Presumably that is the residual kernel's first pass over the
  stored band; no timer split was measured.
- **The same work.** With the residual kernel, `cont_refine3D_1jxy` writes a `metrics.tsv` identical to the base's.
  The benchmark's passes per solve, pixel-evaluations and committed solves equal the base's on all three seeds, while
  LM iterations per solve differ in the fourth decimal. The project stores Euler angles in float32 degrees, so
  endpoint changes of the order of 1e-8 radians vanish.

## 2. What changed, phase by phase

The phase diffs are under `/home/elmlundho/agent_runs/cc_resid/review/`; `phase_3.diff` is written when this phase
ends.

- **Phase 0** (`phase_0.diff`, the plan only): the base measured, the negative control run, and the run stopped on
  it. The maintainer ruled the naive form; the ruling was written into the plan.
- **Phase 1** (`phase_1.diff`; the calculator, its tester and the plan):
  - the naive kernel, not dispatched;
  - the pixel table for cc slots;
  - the shared test fixture, with the Euclidean test's output unchanged line for line;
  - the block constants renamed `CART_POSE_BLOCK` and `CART_POSE_CHUNK`;
  - its calibration and its judged seeds.

  Byte identity of both objectives was shown against Phase 0.
- **Phase 2** (`phase_2.diff`; the calculator, its tester, `simple_cartesian_fourier.f90` and the plan):
  - the naive kernel dispatched, judged and restored, then kept as a loser;
  - the maintainer's second ruling, "Residual form";
  - the residual kernel built, recalibrated on fresh seeds, dispatched and judged: kept.
  - The cost was measured for both kernels.
- **Phase 3** (`phase_3.diff`, documents): the precision paragraph of `refine3D_policy.md`, the README row, the
  plan's status line and Progress, and this report.

Against the base the change touches seven files:
- `src/main/cftc/simple_cartft_calc.f90`: the kernel, the table for every slot and the dispatch;
- `src/main/cftc/simple_cartft_calc_tester.f90`;
- `src/main/interp/simple_cartesian_fourier.f90`: one comment;
- `doc/policies/3D/refine3D_policy.md`;
- `doc/implementation_notes/README.md`;
- the plan;
- this report.

The loser is kept outside the diff:
- the naive kernel as dispatched, against the base: `scratch/keep/patches/naive_cc.patch`;
- its frozen install: `scratch/keep/frozen/p2_dispatch`;
- Phase 0's control: `scratch/keep/patches/negctl.patch`.

## 3. Decisions taken under delegation

Each is recorded in the plan's Progress entry of the phase named.

- **Phase 0.**
  - The control's verdict rule was fixed in the journal before the control ran. The largest step error at the true
    pose, at the production block of 64 pixels, over the tester's three seeds, noise levels and bands, had to exceed
    1e-6. A diagnostic beside it was reported only.
  - The one-thread byte references use 500 particles, not 10,000: the timing protocol's size, where a 10,000-particle
    run at one thread costs about half an hour.
- **Phase 1.**
  - The naive kernel's calibration used seeds 20263001 to 20263020.
  - The cc check runs only the two judged seeds, 20261130 and 20261131.
  - The kernel takes no shell-residual argument. The double kernel's cc branch only zeroes it, and the dispatch now
    does that.
  - The cc test asserts finite values, since `max` drops a NaN (not-a-number) and the error measures alone would
    pass one. A reviewer found the gap.
  - The block constant is renamed together with the chunk constant.
- **Phase 2.**
  - The naive kernel's unit-test failures were reported in the journal as a stop condition. Its failure of the
    behaviour gate also restored it under the run's rule, and its measurements were finished as information before
    the maintainer's ruling arrived.
  - At 24 threads the exclusion covers every noise-spectrum file `sigma2_state.bin`. A second base run differs from
    the first in the same three files, which are summed in thread order.
  - The first residual version's coherent scale error was corrected in double, as the plan's pass already required.
    Seeds 20264001 to 20264020 then counted as development evidence. The frozen tolerances come from 20265001 to
    20265020, never run before.
  - For both kernels one calibration seed of twenty put the step at a perturbed pose just above the 1e-7 ceiling.
    Both times the tolerance was capped at the ceiling and the judged seeds decided, following the plan's text.
  - During the residual kernel's timing two foreign processes each showed in one 30-second sample, a `du` and a
    Python 3.6 process. The foreign load stayed below 2, so nothing was retaken.
  - Names: `pose_normal_terms_cc_sp` and `cc_pose_pass` (the plan's defaults), with `cc_model_power_pass` (the norm
    pass) and `finalize_cc_residual_terms` (the finaliser).
  - The gathered band lives in allocatable arrays of each call, as proposed. Their reuse across calls was not tried.

## 4. Deviations from the plan

- **The route through the rulings.** The plan's premise, that the naive form cannot resolve the pose, failed on the
  gradient step. Phases 1 and 2 therefore first built the naive kernel. The residual form came back only after the
  naive kernel failed on its objective. Both rulings are written into the plan where they apply.
- **An expected effect that did not occur.** The naive kernel was expected to miss the step ceiling by a factor of
  ten; it met it. The cancellation the plan describes is real, but it lies in the objective, not in the gradient.
- **The file table.** Two rows changed, each before its edit:
  - the tester gained Phase 2, for the dispatch's assertions;
  - `src/main/interp/simple_cartesian_fourier.f90` was added for one comment that named the cc route as the point
    gather's user.

  No file was changed outside the table.
- **Comment-only edits after the frozen judged build.** A review's comment fixes came after the frozen judged
  install (`scratch/keep/frozen/p2_residual`). The final tree was rebuilt and re-tested with the same test numbers
  (`scratch/keep/frozen/p2_final`).
- **The Apple-silicon half** of every gate is left to the read after the run, as ruled at launch.

## 5. Evidence against the baseline

Paths are under `/home/elmlundho/agent_runs/cc_resid/scratch/` unless stated; the scripts are in `keep/tools/`.

**The base** (Phase 0, `keep/bench/p0_*`). On `cont_refine3D_bench objfun=cc` at 24 threads every solve commits and
every particle ends in the basin. Passes per solve range over 4.6786 to 4.6820 (local) and 7.3007 to 7.3073 (capture)
for seeds 0 to 2. `lib_cart_align3D` passes 52 of 52. `cont_refine3D_1jxy` passes, with a median rotation error of
0.2290 degrees in its correlation stage.

**Accuracy against the double kernel** (`test_cc_kernel_single_precision`, block of 64 pixels). Ceilings: objective
1e-7 absolute, Gauss-Newton step 1e-7, Gauss-Newton matrix 4e-6 of its diagonal. Each value is the largest over the
seeds; "away" means the two perturbed poses.

| kernel | 20-seed calibration: objective / step at the truth / step away / matrix | frozen tolerances | judged seeds |
|---|---|---|---|
| naive | 5.39e-8 / 4.02e-8 / 1.001e-7 / 9.10e-8 | 1e-7 / 1e-7 / 1.82e-7 | 5.6e-8 / 1.6e-8 / 5.1e-8 / 7.6e-8 |
| residual | 2.56e-8 / 4.48e-8 / 1.078e-7 / 8.66e-8 | 5.12e-8 / 1e-7 / 1.73e-7 | 2.3e-8 / 4.2e-8 / 6.7e-8 / 7.5e-8 |

**Naive against residual where the naive kernel failed.** Noise-free particles; logs `keep/p2/diag/p2diag.log` and
`keep/p2/cal/residual_v2_dev_unit_cart_align3D.log`.

| measure | double (base) | naive float32 | residual float32 |
|---|---|---|---|
| 1 - cc where the data equal the model (assertion below 1e-10) | about 1e-15 | -4.4e-8 | 2.8e-15 |
| centred-difference gradient check, worst cc error (tolerance 3e-2) | passes | 0.63 | 5.4e-3 |
| Hessian oracle, pose and shift blocks (tolerance 2e-3) | 4.6e-5, 4.9e-6 | 6.4e-2, 1.5e-2 | 4.7e-5, 8.4e-6 |
| `unit_cart_align3D` dispatched | 1,541 of 1,541 | 8 failures in 1,569 | 1,569 of 1,569 |
| LM steps rejected per solve, capture, seeds 0-2 | 0 | 0.0061, 0.0049, 0.0070 | 0 |
| passes per solve, capture, seeds 0-2 | 7.3007, 7.3073, 7.3014 | 7.3063, 7.3121, 7.3080 | 7.3007, 7.3073, 7.3014 |

**Behaviour of the residual kernel** (`keep/bench/p2r_*`):
- `lib_cart_align3D` passes;
- `cont_refine3D_1jxy` passes with a `metrics.tsv` identical to the base's;
- on the benchmark at seeds 0 to 2 every solve commits, and passes per solve and pixel-evaluations equal the base's.

**Byte identity.** At one pinned thread the Euclidean benchmark matches Phase 0's in every file after Phase 1, with
the naive dispatch and with the residual dispatch (`keep/bench/p1_ident.txt`, `p2_ident_eu_pin.txt`,
`p2r_ident_eu_pin.txt`). Before the dispatch (Phase 1) the cc route matched too.

**Vectorisation.** The calculator was compiled alone in scratch with the build's flags plus `-fopt-info-vec-optimized`
(`keep/p2/vec_residual`). Both new loops, the norm pass and the residual pass, vectorise with 32-byte vectors, and
both are inlined into the kernel.

**Gate.** The fast gate passes 15 of 15 on the final tree (`logs/fast_gate_p3.log`).

**Cost** (reported, not gated). The table gives the search's thread-nanoseconds per pixel-evaluation, as medians.
Runs were interleaved in rounds of three: base, new kernel, base again. The A-A spread is the gap between the two base
medians, and the base column pools them. The naive kernel's change, measured the same way, is in brackets. Values per
repeat, with the load beside each, are in `keep/bench/p2r_time_*_table.txt` and `p2_time_*_table.txt`. The
Apple-silicon columns are left for the Mac read.

| setting | regime | Dell base | Dell residual | change (naive) | A-A spread | Apple base | Apple residual | change |
|---|---|---|---|---|---|---|---|---|
| full team (Dell 24 threads), 10,000 particles, 6 rounds | local | 76.46 | 65.89 | -13.8 % (-17.2 %) | 0.7 % | | | |
| full team, 10,000 particles, 6 rounds | capture | 54.52 | 44.11 | -19.1 % (-19.8 %) | 0.1 % | | | |
| one thread (Dell: CPU 0), 500 particles, 3 rounds | local | 48.41 | 39.39 | -18.6 % (-20.4 %) | 0.1 % | | | |
| one thread, 500 particles, 3 rounds | capture | 40.32 | 31.24 | -22.5 % (-24.1 %) | 0.1 % | | | |

The commands behind the table, on each build, interleaved:
- `simple_test_exec test=cont_refine3D_bench objfun=cc nthr=<cores> seed_offset=0`
- `taskset -c 0 simple_test_exec test=cont_refine3D_bench objfun=cc nthr=1 nptcls=500 seed_offset=0`

macOS has no `taskset`, so the one-thread case runs unpinned there.

## 6. Left open for the maintainer

**Follow-up run: the Apple-silicon read, before any commit.** From a scratch copy of this tree and of its base, both
built Release:
- `simple_test_exec test=unit_cart_align3D`: the judged seeds and every assertion;
- `ctest -R '^lib_cart_align3D$'` and `ctest -R '^cont_refine3D_1jxy$'`;
- `simple_test_exec test=cont_refine3D_bench objfun=cc nthr=<cores> seed_offset=0|1|2`: every solve committed,
  passes per solve as on the Mac's base;
- `simple_test_exec test=cont_refine3D_bench objfun=euclid nthr=1 nptcls=500 seed_offset=0` on both builds, then
  compare `metrics.tsv` and `print_project_field oritype=ptcl3D` for each case. Euclidean byte identity is a gate no
  ruling may waive;
- the cost table above.

If a judged seed misses on the Mac, the plan's Progress gives the Dell's calibration recipe: 20 seeds through
`test_cc_kernel_single_precision` with the assertions lifted.

**The Apple-silicon read, 2026-11-30** (M5 Ultra, 30 cores, gfortran 16, Release). The base is a scratch build
of `36107a9b7`, the same code as `d860f264e`.
- Fast gate 15 of 15. `unit_cart_align3D` passes every suite it runs, also in reverse order. Its `local startup`
  suite is skipped on macOS: it needs the Linux test dispatcher.
- The judged seeds at block 64: objective 1.3e-8 and 1.7e-8; step at the truth 2.7e-8 and 4.2e-8; step away
  6.9e-8 and 5.7e-8; Gauss-Newton 6.7e-8 and 8.6e-8. All are within the frozen tolerances.
- `lib_cart_align3D` and `cont_refine3D_1jxy` pass. The latter's `metrics.tsv` differs from the Mac base's in
  one row: the correlation stage's median shift error is 5.778928e-2 against 5.778930e-2 pixels.
- `cont_refine3D_bench objfun=cc` at 30 threads, seeds 0 to 2: every solve committed and every particle in the
  basin.
  - Passes per solve and pixel-evaluations equal the base's on seeds 1 and 2.
  - On seed 0, capture has one pass fewer in about 73,000 (7.3006 against 7.3007). That is 1e-4 below the base's
    range of 7.3007 to 7.3074: the gate's letter is missed narrowly, in the direction of less work.
- Euclidean byte identity holds at one thread with 500 particles: `metrics.tsv`, every case's ptcl3D fields, and
  37 bulky outputs.
- The cost table's Apple columns follow from the interleaved timing.

**Precision follow-up on the Mac** (`doc/policies/precision_validation_policy.md`). Three tests were added to
`simple_cartft_calc_tester.f90`. They judge both float32 kernels against `oracle_objective`, a double objective
that shares no gather or location with the kernels.
- `test_sp_kernels_oracle_step`: the Gauss-Newton step against the oracle's gradient. Euclid gives 2.3e-8 at the
  truth and 6.7e-8 away; cc gives 2.3e-8 and 4.2e-8. Both are within the 1e-7 ceiling.
- `test_cc_kernel_scale_invariance`: observation scales 3.1e-6 to 2.7e5 and reference scales 1.3e-3 to 7.9e3.
  The errors are an objective of 3.2e-9, a step of 4.2e-8 and a Gauss-Newton matrix error of 1.6e-7, all
  within the frozen tolerances.
- `test_sp_kernels_lm_decision`: the LM's acceptance ratio at its evaluation floor moves by up to 0.42 (euclid)
  and 0.16 (cc) against the oracle. The double kernel moves it by 0.34 and 0.16, so the error is mostly older
  than both runs: the double kernel takes its location in float32. The test asserts that no acceptance changes
  (none did in about 1,000 trials). The margin was then met by raising the pose solves' floor (below).
- The Dell has not run these tests. With them `unit_cart_align3D` counts 54 more assertions in the calculator
  suite.

**The raised floor, 2026-11-30: a separate commit** (the maintainer chose option (b) of the policy's section 5).
Both pose solves stop at `CARTFT_LM_RELATIVE_TOL` = 3e-5 of abs(f) (`predicted_tol` and `accepted_tol`, new
`src/defs/simple_defs_cartft.f90`); the library default stays 1e-6. It changes behaviour under both objectives, so it
is not part of the kernel commit, whose byte-identity and equal-work claims hold without it. Scratch builds of the
kernel tree with the floor at 7e-6, 2e-5 and 3e-5 (Mac, 30 threads, unpinned; runs in the session scratch):
- Margin, production kernel against the oracle, at the calibration seeds: euclid 0.42, 0.060, 0.031; cc 0.164,
  0.015, 0.0066 at 1e-6, 7e-6, 2e-5. 3e-5 was set from that trend and judged on seeds 20261201/02: euclid 0.016,
  cc 0.0093, no decision changed. `test_sp_kernels_lm_decision` now runs all four seeds and asserts the margin
  (largest 0.018, euclid).
- `cont_refine3D_bench` seed 2, 1e-6 against 3e-5, passes per solve: cc local 4.68 to 4.02, capture 7.30 to 6.25;
  euclid local 4.72 to 4.04, capture 6.95 to 6.15 (11 to 14 % fewer pixel-evaluations). Median rotation errors
  0.0861/0.0865, 0.3417/0.3413, 0.0850/0.0850, 0.2687/0.2683; basin fractions unchanged. Seeds 0 and 1 at 7e-6 and
  2e-5 agree.
- `lib_cart_align3D` and `cont_refine3D_1jxy` pass at every floor; 1jxy case a 0.962 against 0.958 degrees, shift
  0.069 against 0.067 px, cases e, f and g unchanged.
- Wall time: search thread-seconds fall 3 to 10 %; the refine3D wall times on the loaded Mac show no gain beyond
  noise. A pinned Dell read would settle it.
- On the final tree: `unit_cart_align3D` 1323 of 1323 assertions in both orders, fast gate 15 of 15.

**For you to decide: two calibrations sit at their ceilings.** The step error at a perturbed pose exceeds 1e-7 on one
calibration seed in twenty for each kernel: 1.001e-7 naive, 1.078e-7 residual. Under the plan's text the tolerance is
capped and the judged seeds decide. The earlier run whose tolerance rule the plan cites (`f32_pcg`) called a
calibration above its ceiling a stop. **Ruled 2026-11-30:** the plan's reading; the tolerance stays at 1e-7.

**Reported, not gated:**
- The cost (section 5).
- The objective-comparison resolution, sqrt(2 dobj/H_aa): the pose an objective error dobj leaves unresolved,
  with H_aa the Gauss-Newton curvature along that axis. On noisy particles it is still about 2.5e-4 radians in both
  forms, so near convergence the LM's acceptance there rests on the objective's float32 error. The benchmark at a
  signal-to-noise ratio of 0.05 shows no rejected step; a harder data set might.

**Data-dependent:** the maintainer's real-data read under `objfun=cc` follows the commit, as planned, on
beta-galactosidase (bgal) or PfCRT. The run read no experimental data.

**Older than this run:** the Euclidean float32 test (`test_euclid_kernel_single_precision`) would pass a NaN, as the
cc test did before its finiteness check. It is outside this plan.

**Skill lines (applied 2026-11-30, with the floor's line and the precision policy's pointers):**
- `simple-main-cftc`, replacing the dispatch bullet: "`pose_normal_terms` dispatches on the slot's objective, both in
  float32 from the pixel table that `fill_ptcl` builds for every slot. Euclid runs `pose_normal_terms_sp` (the array
  gather in passes of `CART_POSE_CHUNK` pixels, float32 partials per block of `CART_POSE_BLOCK` added in double). cc
  runs `pose_normal_terms_cc_sp` in residual form, 1 - cc = |m - x|^2/2: the band gathered once, |M|^2 first, then 27
  sums on r = m - x, corrected in double for the exact normalisation. `pose_normal_terms_dp` is both kernels'
  reference (`test_*_kernel_single_precision`: the gradient judged as the Gauss-Newton step). Never form 1 - cc from
  float32 sums of the cross term and the power: its absolute error, about 1e-8, breaks finite differences and the
  LM's acceptance near a clean optimum."
- `simple-modern-fortran`, Vectorisation: "A float32 pass that normalises by float32-rounded scale factors carries a
  coherent relative error of up to a few 1e-8; correct its sums in double for the exact scale ratio when a tangential
  or ill-conditioned matrix follows."

## 7. For mlx-fortran

- **The finding.** On SIMPLE's operator the naive float32 correlation kernel is the form the cartft toy runs:
  per-pixel terms in float32, partials added in double on the host.
  - It resolves the Gauss-Newton step to a few 1e-8 at the true pose: 2.2e-8 on the tester's seeds and 4.0e-8 over
    twenty, about the residual form's 4.2 to 4.5e-8.
  - Its objective it resolves only to about 1e-8 absolute. That breaks finite-difference and objective comparisons
    near a clean optimum, where the comparison resolution sqrt(2 dobj/H_aa) is about 2e-4 radians.
  - The toy's "about 1e-4 rad" is probably this resolution, a hypothesis that these numbers support.
- **The fix.** The residual form removes the error: 1 - cc at the exact noise-free pose becomes 3e-15, the
  noise-free resolution about 5e-8 radians, and the capture regime's rejected steps none.
- **For the port.** Do not apply the scale factors 1/|M| and 1/|X| in float32 alone. Correct the sums for the exact
  ratios on the host, with one extra sum, Re<r, m>.
- **The routine.** `pose_normal_terms_cc_sp` in `src/main/cftc/simple_cartft_calc.f90`, with `cc_model_power_pass`,
  `cc_pose_pass` and `finalize_cc_residual_terms`, at base `d860f264e` with this run's diff; the commit is pending.
  Both forms' numbers are in section 5.

## 8. `git status --porcelain` at the end of the run

```
 M doc/implementation_notes/README.md
 M doc/implementation_notes/planned/cont_cc_residual_kernel.md
 M doc/policies/3D/refine3D_policy.md
 M src/main/cftc/simple_cartft_calc.f90
 M src/main/cftc/simple_cartft_calc_tester.f90
 M src/main/interp/simple_cartesian_fourier.f90
?? doc/implementation_notes/planned/cont_cc_residual_kernel_report.md
```

## 9. Commit message

```
cftc: float32 correlation kernel in residual form for continuous pose refinement

Under objfun=cc, pose_normal_terms now runs pose_normal_terms_cc_sp: the
slot's pixel table (built for every slot) gathered once, |M|^2 summed first
in float32 blocks added in double, then one float32 pass of 27 sums on the
residual r = m - x of the unit-norm model and observation, corrected in
double for the exact normalisation; 1 - cc = |r|^2/2 and the tangential
Gauss-Newton matrix are finalised in double. The double kernel stays as the
testers' reference.

Tolerances against the double kernel, calibrated on 20 seeds: 5.12e-8 on
1 - cc, 1e-7 on the Gauss-Newton step, 1.73e-7 of the matrix's diagonal
(test_cc_kernel_single_precision). Every existing assertion of
unit_cart_align3D passes; cont_refine3D_bench does the same work as before
(passes per solve, pixel-evaluations, committed solves); lib_cart_align3D
and cont_refine3D_1jxy pass; objfun=euclid is byte-identical. 14-19 %
cheaper per pixel-evaluation at 24 threads on the Dell, 19-23 % at one
thread.

The naive float32 form (1 - cc from float32 sums of the cross term and the
power) was tried and dropped: its objective's 1e-8 absolute error broke the
finite-difference and oracle checks near a noise-free optimum and added LM
step rejections in the capture regime. CART_EUCLID_BLOCK/CHUNK are now
CART_POSE_BLOCK/CHUNK.

Both float32 kernels are also judged against oracle_objective, a double
objective that shares no gather or location with them: the Gauss-Newton
step within 1e-7 (test_sp_kernels_oracle_step), cc invariant under input
scales (test_cc_kernel_scale_invariance), and no LM acceptance changed at
the solver's evaluation floor (test_sp_kernels_lm_decision, which reports
the acceptance margin the double kernel misses too). Plan:
doc/implementation_notes/planned/cont_cc_residual_kernel.md; its report,
the Mac read and the precision rules come with the next commit.
```

The second commit, the raised floor:

```
cftc: the continuous pose solves stop at 3e-5 of |f|

Both LM solves of cartft_pose_opt set predicted_tol and accepted_tol to
CARTFT_LM_RELATIVE_TOL = 3e-5 (new simple_defs_cartft); other LM clients
keep the library's 1e-6. Near 1e-6 the float32 objectives move the LM's
acceptance ratio by up to 0.42 (euclid) and 0.16 (cc) against a double
oracle, against a margin of 0.025; at 3e-5 by at most 0.018 on seeds the
floor was not set on. test_sp_kernels_lm_decision now asserts the margin.

cont_refine3D_bench: 11-14 % fewer passes per solve under both
objectives, median pose errors and basin fractions unchanged;
lib_cart_align3D and cont_refine3D_1jxy pass.

Documents: doc/policies/precision_validation_policy.md (new: the rules a
precision change must meet, the decision consumers, the mechanisms found,
the floor's measurements and the rulings); the kernel's report with the
Apple-silicon read; refine3D_policy's continuous kernel and stops; the
skills simple-main-cftc and simple-modern-fortran.
```
