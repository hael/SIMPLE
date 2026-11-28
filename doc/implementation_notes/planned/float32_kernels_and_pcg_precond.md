# Float32 partial sums in the CPU hot loops, and the PCG preconditioner

Status, 2026-11-28: planned and ruled, for the autonomous run `f32_pcg` on the Dell; not launched. Decisions 1
to 14 ruled by Hans 2026-11-28.
Base: `d416d2898` (the commit that adds this plan sits on top; the launch copies the checkout at that commit
and Phase 0 records the base it got). Supersedes: none. Reopens section 4.5 ("Precision") of
`../completed/cont_lm_acceleration.md` for `objfun=euclid` (decision 2; a pointer is added there).
Depends on: the block kernel of `prob_table_matrix_scoring.md` (`simple_polarft_block.f90`, in the tree at the
base; validated: yes, Dell, run `table_gemm`); the library LM engine `lm_solve` (validated: yes, `lm_optimizer.md`
Phases 0-4); the measurements of the mlx-fortran reference implementations (`~/src/mlx-fortran/doc/algorithms/`,
pages 8, 9 and 11; validated: on the GPU and on MLX's CPU device, never on SIMPLE's CPU code).
Integration owners: `polarft_calc` (`src/main/pftc`) for the distance conversion, the shift-map scoring and the
Euclidean shift-search kernels; `simple_eul_prob_tab_utils.f90` for the posterior draw; `cartft_calc`
(`src/main/cftc`) for the continuous kernel; `reconstructor_pcg` (`src/main/volume`) and `pcg_solve`
(`src/main/opt`) for the PCG. No layer changes: every edit is inside a domain object's kernel.
Queue: `polar_continuous_view.md` edits `simple_polarft_cont_calc.f90`, which this plan does not touch;
`refine3d_local_cartesian_priors_todo.md` is active in `simple_cartft_pose_opt*.f90`, and this plan edits the
calculator, not the optimizer (one call site, "if needed"); `multistate_sigma2_anneal_validation.md` runs on dell2
and edits nothing here. Master is not frozen and the run does not sync with it: its diff applies to the base, and
the files of the table should not be edited on master while it runs (section 7).

## 1. Why

Three observations from the mlx-fortran work may carry to SIMPLE's CPU code. None is measured there.

- **The probability tables are the largest measured share of refinement, and what is left of their score loop
  is in double precision.** On beta-galactosidase (box 256, 4 parts of 6 threads, Dell) the tables took 1,158 of
  1,450 s of a three-state refinement and 310 of 870 s of a single-state one
  (`multistate_speed_run_completed.md`). The sums are single-precision `cgemm` since `table_gemm`; the distances
  and the keyed draw, "the same code in every layout", cost 2.9 µs per pair at one thread beside 6.7 to 9.6 µs
  for the whole block kernel (`prob_table_matrix_scoring.md`, section 1). They convert every rotation to double
  (`euclid_dists_from_crvec`) and take one double `exp` per rotation behind two branches
  (`draw_posterior_row`). In the same record (stage 5, dense table) the shift refinement cost 54 thread-seconds
  per iteration and part beside the score loop's 79; its L-BFGS-B kernels (`gen_euclid_residual_grad`, the
  `_8` cost kernels) form every term in `complex(dp)`.
- **Continuous pose refinement evaluates one pixel at a time in double.** `pose_normal_terms` calls the gather
  across a module boundary per pixel and carries about 25 double accumulators; it runs at 62 thread-ns per
  pixel-evaluation and 4.70 passes per solve (`cont_lm_acceleration.md`, stage L, M2 Ultra). The mlx-fortran
  kernel evaluates the same 23 sums in float32 with the decisions in double and agrees with a double oracle to
  2.4e-7 (objective), 1.3e-7 (gradient) and 1.0e-6 (matrix); SIMPLE's stopping tests are relative reductions of
  1e-6. The share of continuous refinement in a run has not been measured since its search fell from 19.3 to
  1.9 s.
- **The PCG preconditioner may slow the solve it preconditions.** It is zero outside the native Nyquist sphere
  and on unmeasured voxels by design (`finalize_density_accum`). On mlx-fortran's fully covered fixture the
  preconditioned block's condition number was 1.3e6 against 122 without it, and after 2 and 5 iterations the
  iterates were 0.68 and 0.36 from the exact solution with it against 0.31 and 0.19 without (N = 32).
  SIMPLE's own record has no with/without comparison; it has a preconditioned residual of 0.18 to 0.31 after two
  iterations of an operator the decision log calls "the identity up to the support crop"
  (`pcg_decision_log.md`). At two iterations from a zero start three of the solve's five padded FFT pairs are
  preconditioner applications, the last of them for the reported `MRES` only.

Release is `-O3` without `-ffast-math` and without LTO (`cmake/CompilerConfig.cmake`), so a double sum is a serial
chain of additions whatever its vector width, and a per-pixel call into another module is not inlined. Float32
terms alone therefore buy little: the recipe below is float32 terms **and** sums written so that they vectorise.
No gain is estimated here. Phase 0 measures each loop's share, and the order of the phases follows it.

### What the code check changed (at `d416d2898`)

1. `rec_backend` defaults to `gridding` (`simple_parameters.f90`): no default workflow runs the PCG. Its phases
   are gated on runs with `rec_backend=pcg`, and the gridding runs must stay byte-identical through them.
2. The parts' raw PCG accumulators are deleted when every state has been solved
   (`simple_rec3D_pcg_strategy.f90`, "Delete raw artifacts only after every state has completed"). Real
   accumulators for the comparison are therefore captured by a patched export that skips that deletion
   (decision 9); no production switch is added for it.
3. The array `precond` is also the closed-form regularised map's factor (`1 - P_tau*precond`, the comment above
   the closed-form solve in `simple_reconstructor_pcg.f90`). An arm of the comparison changes only what
   `apply_precond` multiplies by, never the array the closed form reads.
4. Production reaches `shiftmap_draw` through `shiftmap_mode` (greedy): its cell-scoring loop runs for every
   mapped pair, its disk draw never. Only the scoring loop is in scope.
5. The distance conversion and the draw are one compiled procedure for the 2D and the 3D tables
   (`simple_eul_prob_tab2D.f90`, `simple_eul_prob_tab.f90`, `_neigh`, `_marginal`): a change moves the last
   bits of `solve2D` as well. `simulated_workflow` runs `solve2D` and `solve3D`, so its profile judges both.
6. The Euclidean shift-search kernel already sums per shell (`fk`, `gkx`, `gky`) and applies the double weight
   `sigma2_wk8(k)` to each shell's sum: the per-shell partial is there, only its terms are double.
7. `!$omp simd` appears three times in `src` (the gridding density update, the polarizer gather); `-fopenmp`
   honours it. On Apple silicon the build passes no `-march` or `-mcpu` (`ARCH_FLAG` is `-mtune=generic`), on
   Linux `-march=native`.

## 2. Contract

- **The recipe.** Terms and their products in single precision; sums as float32 partial sums whose length is
  fixed by the data (a shell, a line of a volume, a block of pixels), each written as an `!$omp simd` reduction
  over a contiguous index; the partials added in double in a fixed order. Constants are computed in double and
  rounded once. Every quantity that decides a result stays double: the PCG's alpha, beta and stopping tests;
  the 5 x 5 LM system, its finalisers and every accept or reject; L-BFGS-B's cost and gradient; the draw's
  cumulative sum and target.
- **What changes.** The last bits of the distances, the drawn rotations on rare near-ties, the shift search's
  cost and gradient, the continuous kernel's terms under `objfun=euclid`, the PCG's scalars; and, if decision 9
  rules for it, the PCG iterates themselves.
- **What stays byte-identical at one thread with a fixed seed.** Every `objfun=cc` path (the cc kernels of
  `pftc` and `cftc` are not edited); every run with `rec_backend=gridding` through the PCG phases; the LM
  curvature kernels of the polar joint mode; the gridding reconstructor, the projector, class averaging.
- **Thread identity.** A result depends on no team size, batch or part: partial sums are cut by the data's
  layout, never by the thread that computes them, and each is computed whole by one thread
  (`polar_matching_bench suite=fills`; the PCG solve at one thread against the team).
- **Off-state.** There is no switch and no new parameter. A change that fails its bar is restored, not hidden
  behind a flag. Experimental variants (the preconditioner arms, the capture of decision 9) are patches on a
  `git archive` export in the run's scratch and never enter the diff.
- **No new compile flags**, no per-file options, no new CMake target (`doc/policies/compile_time_policy.md`).

## 3. Decisions and rulings

Ruled 2026-11-28 by Hans: decisions 1 and 2 by explicit choice, decisions 3 to 14 as proposed, each with the
origin of its numbers. Never renumbered.

1. (Hans) The run may adopt in production every change of the five areas that passes its bar, the PCG
   preconditioner included, under the verdict rule of decision 9.
2. (Hans) Section 4.5 of `cont_lm_acceleration.md` is reopened for `objfun=euclid`: float32 terms with partial
   sums added in double. The correlation objective keeps its double kernel (1 - cc cancels near the optimum:
   measured in mlx-fortran, a pose stops resolving at about 1e-4 rad in float32 against 1e-7 for Euclid).
3. Order and the reorder clause. Phase 0 measures, per area, the target loop's thread-seconds as a share of
   its production entry on bgal. Phases 4 to 8 run in the order of those shares, largest first; the order
   written in section 8 is the default if the shares are within two points of each other. An area whose loop
   is below 3 % of its entry's thread-seconds on every Phase 0 case (guessed) is skipped with a Progress entry
   "measured out". The preconditioner comparison (Phases 1 and 2) runs regardless: it is a convergence
   question.
4. Partial sums. Polar shift search: one partial per shell, as the code has it. PCG inner products: one
   partial per line of the volume (dimension 1), box x box of them (mlx-fortran measured 5.9e-9 and 6.4e-9
   against a double sum at N = 160 and 256). Continuous kernel: blocks of B pixels of the slot's pixel table,
   B taken from a measured table over 64, 256, 1,024 and the whole band as the largest B whose errors are
   within 1.5 times the best (the rule mlx-fortran used; its CPU answer was 32 partials for 6,144 terms).
5. Kernel tolerances. Each new kernel is judged in its tester against the double kernel it replaces, fed the
   same single-precision inputs, by a measure at the quantity's scale. The tolerance is twice the largest
   error measured on the calibration seed on the Dell (four times for a quantity at float32's floor), frozen
   in Progress before the judged seeds (two further seeds) run, and never above these ceilings (guessed, from
   mlx-fortran's measured values times four): continuous objective and gradient 1e-6, Gauss-Newton matrix
   4e-6 of its diagonal; PCG inner product 1e-6 relative (mlx-fortran's own acceptance); Euclidean distance
   4.8e-7 absolute (four float32 epsilons); shift-search cost and gradient 1e-6 relative to the cost and to
   the largest gradient component. A calibration error above its ceiling is a stop.
6. The speed bar (guessed; frozen now). A kernel change is kept if and only if (i) on the area's benchmark the
   target loop's thread-seconds at the team of 24 fall by at least 10 % and by more than twice the A-A spread,
   (ii) at one thread pinned to a P core it is not more than 2 % slower, both as medians of at least three
   interleaved repeats each way, six for the team, with the machine's load beside them, and (iii) the area's
   production entry on bgal, twice, is not more than 2 % slower in wall time. Otherwise the change is restored
   and recorded as a loser with its mechanism.
7. The array exponential. The draw's weights `exp(-arg)` for `arg` in [0, 80) are computed by one
   array-in, array-out single-precision routine in `simple_math.f90` (range reduction and a polynomial, its
   loop inside the routine so that it vectorises without inlining), accurate to 2 units in the last place of
   float32 against the double `exp` (guessed; measured by its tester over 1e6 arguments; a larger error is a
   stop). Weights below `exp(-80)` stay exactly zero.
8. Map tolerance for a last-bits change (ruling R5 of `prob_table_matrix_scoring.md`, 2026-11-21, reused):
   the bgal run's final FSC at 0.143 and at 0.5 within one Fourier shell of the base's, and its final map's
   correlation with the base's at least 0.98 over the whole map and within the mask. Phase 0 measures the
   base's own last-bits perturbation (three parts of eight threads) at this base for scale.
9. The preconditioner verdict (pre-registered; thresholds guessed, fixed by the control).
   - Arms: P0, the code as it is; P1, no preconditioner (the mask only: the path `apply_precond` takes when
     `l_precond` is false); P2, P0 with every zero of its diagonal on the padded lattice replaced by the
     diagonal's smallest positive value, which makes it positive definite without amplifying an unmeasured
     mode more than the best-measured one. Each arm is a patch of `apply_precond`'s multiplier on an export.
   - Systems: from one bgal `solve3D` with `rec_backend=pcg`, built from an export that keeps the parts' raw
     accumulators (code check 2): the last iteration of the first, a middle and the last stage (three boxes),
     state 1, both halves, so at least six systems; summed by `begin_reduction`, `add_raw_accum`, `end_accum`.
   - Reference: per system, x* is the arm's solution with the smallest true relative residual
     `|b - H x| / |b|` after 200 iterations from zero, computed by the benchmark with `apply_normal`. It must
     be at most 1e-4 and two arms must agree on x* within 1e-3 relative; otherwise there is no reference and
     the run stops.
   - Measures, at 2 and at 5 iterations from zero: e_k = |x_k - x*| / |x*| over the support; the half pair's
     FSC = 0.143 shell of x_k; the true relative residual; the solve's seconds.
   - Control, before any real system is read: on a fully covered synthetic set at box 32, built as
     mlx-fortran's fixture is (4N plane normals on a golden-angle spiral over the hemisphere, two Gaussian
     blobs, with CTF; added to `simple_test_pcg_fixture.f90`), P1 must beat P0 in e_2 and e_5 as mlx-fortran
     measured (0.31 and 0.19 against 0.68 and 0.36). If it does not, the harness or the premise is wrong:
     stop. If the control's ratio e_2(P1)/e_2(P0) is r, the adoption threshold below is max(0.8, (1 + r)/2),
     fixed in Progress then and never moved.
   - Rule: an arm A replaces P0 if and only if on every system e_2(A) <= threshold x e_2(P0) and
     e_5(A) <= e_5(P0), and A's half-pair FSC = 0.143 shell at two iterations is not lower than P0's by more
     than one shell. If both arms pass, the lower median e_2 wins, and P1 on a tie (one padded FFT pair
     fewer per iteration). If the systems disagree, nothing changes and the table is the result.
   - After adoption the production gate of section 6 applies. The maps are not judged here (section 6).
10. The diagnostic application. If decision 9 keeps a preconditioner, the application that only fills the
    last iteration's `MRES` is dropped at fixed iterations (`rtol <= 0`) in refinement, where `MRES` is then
    reported for the iteration before the last and marked so; the final reconstruction keeps it. Adopted only
    if Phase 0 shows that application to be at least 5 % of the master's PCG solve time on bgal (guessed).
11. PCG host arithmetic. `dot_real_volume` becomes line partials (decision 4), computed in parallel over
    lines and added serially in line order; the engine's whole-array updates and the operator's element-wise
    passes are threaded where the result is bit for bit the serial one. The bar is decision 6 on the
    benchmark's solve seconds, with (iii) on the bgal PCG run.
12. Both architectures. Nothing of this run is committed before the Mac read: the benchmarks of each adopted
    area, before and after, on Apple silicon (owner: Hans or a Mac session; the report lists the commands and
    the Dell's numbers beside empty Mac columns). A kernel that is slower on the Mac by more than 2 % at the
    team is restored before the commit. Until then the gain on Apple silicon is unmeasured.
13. The continuous kernel's layout. Per slot, a table of the band's half-plane pixels built when the slot is
    prepared (h, k, the frequency factors, the shell); per evaluation, a gather pass that fills the value and
    the three derivatives of every pixel into contiguous single-precision arrays through an array form of the
    B-spline gather in `simple_cartesian_fourier.f90`, then an arithmetic pass over those arrays. The double
    kernel stays as the cc kernel and as the tester's reference. Two forms are measured and closed in
    `cont_lm_acceleration.md` and are not retried without a new mechanism: the centred full cube (12 and 18 %
    slower on bgal) and collecting the 27 taps before contracting them.
14. Real-data reads. bgal on the Dell is the run's read (`/data/bgal/tst`). PfCRT, the set the PCG record is
    written on, is read by Hans before a commit of Phase 2 or 3; this run does not claim it.

Defaults taken without a question: the run name `f32_pcg`; the benchmark entry `pcg_precond_bench`; the routine
name of decision 7; the pixel-table component's name; the three stages of decision 9 taken as the first, the
middle one by count and the last; the calibration seed and the two judged seeds as the benchmarks' defaults
and the next two offsets.

## 4. Not in this plan

The cc objective anywhere; the block kernel's sums (`cgemm`) and the tables' fills; the 2D or 3D search
strategies; the LM curvature kernels of the polar joint mode and `simple_polarft_cont_calc.f90`;
`simple_lm_solver.f90` and `simple_opt_lbfgsb.f90`; the pose optimizer's step control, guard and priors (the
10-degree guard that mlx-fortran reports sending one start in eight to another minimum is a separate note);
the PCG's ridge, iteration budgets, priors, closed form and accumulation; the gridding reconstructor; the
matrix-free operator; `flex`'s PCG client beyond what the engine's identical threading gives it; motion
correction and CTF fitting; compile flags; the skills (the report proposes their lines; the maintainer applies
them). Batching continuous refinement across particles in lockstep rounds is the GPU's unit of work and is not
built: on the CPU a thread already holds a particle and the vector dimension is the pixels of one evaluation.
Out of bounds: every file not in the table.

## 5. Change types and gates

| Phase | Kind | Gate |
|---|---|---|
| 0 | measurement | base builds kept; shares, spreads and A-A floors recorded before any edit |
| 1 | tests-only (benchmark entry, no production caller) | fast gate with the registry check; the control of decision 9 |
| 2 | measurement, then result-changing if decision 9 rules | decision 9; then `pcg_recon` with a stage for the adopted arm, `unit_reconstruction`, `rec3D_backends`, the bgal PCG pair of section 6 |
| 3 | identical (threading), then result-changing, last bits (inner products, decision 10) | iterates byte-identical at one thread and at the team for the identical part; decision 5; decision 6; gridding runs byte-identical |
| 4 | result-changing, last bits | decisions 5 to 7; `suite=fills` identity; `unit_pftc_align2D3D` |
| 5 | result-changing, last bits | decision 5; the shift-search suites; evaluation counts of section 6 |
| 6 | measurement (workflow) | the 6vxx after-profile inside the before-profile's spread; the bgal pair by decision 8 |
| 7 | result-changing, last bits (`objfun=euclid` only) | decisions 5 and 6; `unit_cart_align3D`, `lib_cart_align3D`, `cont_refine3D_1jxy`; cc byte-identical |
| 8 | docs | fast gate |

## 6. Acceptance

- Kernel tolerances: decision 5 (measured on the calibration seed, frozen before the judged seeds; ceilings
  guessed). The exponential: decision 7.
- Speed: decision 6 (guessed, frozen now), per area on its benchmark: `polar_matching_bench` (the block
  kernel's layout and `suite=shiftmap` for Phase 4; the per-pair route with the shift search for Phase 5),
  `cont_refine3D_bench` (its regimes `suite=local` and `suite=capture`) for Phase 7, `pcg_precond_bench` for
  Phases 2 and 3.
- Thread identity: `polar_matching_bench suite=fills` reports zero differing entries (measured: the base
  passes; recorded in Phase 0); the PCG benchmark's iterates at one thread equal the team's, byte for byte.
- Shift search (Phase 5): on the benchmark's pairs the cost-and-gradient evaluations per search do not rise
  by more than 5 % and no search ends in a line-search failure the base did not have (guessed; the base's
  counts and their spread over three seeds are recorded in Phase 0, and the bound becomes that spread if it
  is larger).
- Continuous refinement (Phase 7): `cont_refine3D_1jxy` passes its floors as they are (median rotation error
  at most 1.5 degrees, shift 0.2 px, 95 % in the basin; origin: the entry's profile); `lib_cart_align3D`
  passes; on `cont_refine3D_bench` the committed fraction and the passes per solve stay within the spread of
  three base seeds (measured in Phase 0).
- Workflows: `simulated_workflow_6vxx`, 20 seeds at one thread, gate rows inside the before-profile's spread
  and a failure rate not above it; bgal `solve3D` twice by decision 8. For the PCG phases the same bgal
  project with `rec_backend=pcg`: after a last-bits change, decision 8; after an adopted arm of decision 9,
  the final FSC at 0.143 and at 0.5 not worse than the base's by more than one Fourier shell, and the gridding
  pair byte-identical.
- Preconditioner: decision 9.
- Reported, not gated: the bgal PCG run's final maps and FSC curves before and after an adopted arm, with
  their paths, for the maintainer's eye; the per-system table of decision 9 for all three arms; the PCG
  profile's unaccounted time (iteration seconds minus the accounted subtotal) before and after Phase 3; each
  benchmark's breakdown before and after; the bgal runs' whole wall time; the vectoriser's report
  (`-fopt-info-vec`, from an export build) for each rewritten loop.
- The base's known failures are recorded in Phase 0 and left (`nightly_suite_triage.md` lists them).

## 7. Common rules and stop conditions

No new parameter. No floor or tolerance relaxed; a failed tolerance is a diagnosis, and a failed speed bar is
a recorded loser, not a stop. Fix as you go, with a file-table row before the edit. One thread for every
identity comparison. Builds for before/after timings from one snapshot of the tree, interleaved, with the
load recorded; no speed verdict on a loaded machine. Every parallel region added or changed follows the
Fortran guide (per-thread arrays sized by the team at the region, no strings inside, a per-task status raised
after), is checked in its tester with a forced team against the serial result, and is run by hand at the full
thread count, repeated. New scratch in `pftc` goes into the calculator's per-thread buffers, never a per-call
allocation. The run never uses the maintainer's checkout or its build; `/data/bgal` and earlier runs'
directories are read only, and a project is copied into the run's scratch before a run writes it. Comments
follow the Fortran guide (no measurements, dates or note paths in code).

A byte-identity exit that fails because the replaced path was wrong: record the defect with its evidence,
keep the correct result, and continue; the report lists it under decisions taken under delegation.

Sync: the run is long (nine phases, two 20-seed profiles and several bgal pairs; its length is not
estimated). It does not merge master. If master
changes a file of the table meanwhile, the maintainer rebases the diff; the run is not re-profiled for a
change outside the table.

Stops: a calibration error above its ceiling (decision 5) or the exponential above its bound (decision 7)
after diagnosis; the control of decision 9 not reproduced, or no reference solution; an identical part not
byte-identical after diagnosis; a gridding or cc result changed; a file outside the table; a fixed decision
the code contradicts; `/data/bgal/tst/3_selection/tst.simple` absent or a command the UI refuses (Phase 0);
`cont_refine3D_1jxy` failing after Phase 7 (its profile passes every run, so one failure is a regression);
the 6vxx after-profile outside the before-profile's spread.
Gates no ruling may waive: the fast gate after every edit; `suite=fills` identity; the cc and gridding
byte-identity; `cont_refine3D_1jxy`; the 6vxx profile of Phase 6; the control of decision 9 before any
verdict; decision 12 before a commit.

## 8. Phases

- Phase 0, baseline and shares (measurement, no edit).
  Release and Debug builds, the fast gate, the machine (compiler, cores, load), a base build kept. The
  command lines of `phases.md` checked against the UI's required keys. Twice each with a fixed seed: bgal
  `solve3D` from `/data/bgal/tst/3_selection/tst.simple` (four parts of six threads); the same with
  `rec_backend=pcg`, the second of them from the capture export of decision 9; bgal `refine3D` with
  `refine=cont` from the first run's result. Once: the last-bits perturbation of decision 8;
  `polar_matching_bench` (`per_pair`, the block kernel's layout `block_prod`, `fills`, `shiftmap`) at 2,500
  directions, at 1, 12 and 24 threads, A against A; `cont_refine3D_bench` (both regimes, both objectives) on
  three seeds (`seed_offset=0` to `2`);
  `unit_pftc_align2D3D`, `unit_cart_align3D`, `unit_reconstruction`, `unit_numerics`, `lib_cart_align3D`,
  `cont_refine3D_1jxy`, `pcg_recon`, `rec3D_backends` on the bgal project;
  `test=profile target=simulated_workflow_6vxx nseeds=20 nthr=1 ncunits=24` as the before-profile.
  From the records: per area the target loop's thread-seconds and its share of the entry (the tail and the
  shift refinement from `BENCH/REFINE3D_BENCH_PART*.txt` and the benchmark's breakdown; the shift map's
  scoring from its phase timers; the continuous kernel from the `CONTINUOUS POSE WORK` section; the PCG from
  its profile, its finalisation profile and the unaccounted time; the diagnostic application's share).
  Exit: the numbers in Progress with their paths; which outputs are deterministic; the two-run spreads; the
  order of Phases 4 to 8 and the areas measured out (decision 3); decision 10's condition answered.
- Phase 1, the preconditioner benchmark.
  `pcg_precond_bench` (measure only, no CTest entry): a synthetic fully covered set and a list of raw
  accumulator files as its two sources; per system the solves of decision 9 through the operator's public
  calls; its rows appended to a `.tsv`; the iterates written as volumes for the comparison across the arms'
  builds.
  Exit: fast gate with the registry check; the entry runs on the base (arm P0) on the synthetic set and on
  one captured system; the control of decision 9 run on the three arm builds and recorded, the threshold
  fixed.
- Phase 2, the preconditioner verdict.
  The three arm builds on the six systems; the table and the verdict of decision 9. If an arm wins: it is
  written into `apply_precond` (the array of code check 3 untouched), `pcg_recon` gains its stage, the policy
  and the decision log their entry. If none wins: a Progress entry and a decision-log entry, no source edit.
  Exit: the table and the verdict in Progress; if adopted, `pcg_recon`, `unit_reconstruction`,
  `rec3D_backends` and the bgal PCG pair inside section 6, the gridding pair byte-identical; fast gate.
- Phase 3, the PCG's host arithmetic.
  The identical threading first, judged by bytes; then the line-partial inner product with its tester check
  (decision 5) and decision 10 if its condition holds.
  Exit: the identical part byte-identical at one thread and at the team on the benchmark's systems and for
  `flex`'s client (`unit_heterogeneity`); decisions 5 and 6 for the rest; the bgal PCG pair by decision 8;
  the unaccounted time before and after; fast gate.
- Phase 4, the polar tail.
  The single-precision distance conversion; the array exponential with its tester (decision 7); the draw and
  the quadrature's weights on it, cumulative sums in double; the shift map's cell scoring in single precision
  with the maximum found in a second pass. Each of the three is judged and kept or restored on its own.
  Exit: decisions 5 to 7 per item; `suite=fills` zero differing entries; `unit_pftc_align2D3D`; fast gate.
- Phase 5, the Euclidean shift-search kernels.
  `gen_euclid_residual_grad` and the Euclidean `_8` cost kernels with single-precision terms against the
  single-precision reference, their per-shell sums weighted in double; the single-precision shift matrix
  without the double pass only if Phase 0 shows that pass above decision 3's 3 %. The cc kernels and the
  curvature kernels keep the double reference buffer.
  Exit: decision 5; the evaluation counts of section 6; decision 6; `unit_pftc_align2D3D`; fast gate.
- Phase 6, the workflow gate of the polar changes.
  The 6vxx after-profile; bgal `solve3D` twice. Skipped with a Progress entry if Phases 4 and 5 kept nothing.
  Exit: inside the before-profile's spread, no gate row failing; decision 8; decision 6 (iii).
- Phase 7, the continuous kernel.
  The slot's pixel table; the array gather; the float32 Euclidean kernel with the block size of decision 4
  from its measured table; the shell residual from the same pass; the cc route on the double kernel as it is.
  Exit: decision 5 on three seeds; the cc terms and a cc `cont_refine3D_bench` byte-identical to the base;
  `unit_cart_align3D`, `lib_cart_align3D`, `cont_refine3D_1jxy`; section 6's continuous items; decision 6
  with the bgal `refine=cont` pair as its production entry; fast gate.
- Phase 8, docs and report.
  `reconstruct3D_pcg_policy.md` (the preconditioner as it then is, the inner product, `MRES`),
  `refine3D_policy.md` (the continuous kernel's precision; the tail), a dated entry in `pcg_decision_log.md`
  with the arms' table whatever the verdict, the losers with their mechanisms, this note's status line and
  README row, and `float32_kernels_and_pcg_precond_report.md` beside this note in the order of the how-to's
  section 8, with the Mac commands of decision 12, the proposed skill lines and a commit message.
  Exit: the files of the table changed and nothing else; the report written; the fast gate.

### File table

| File | What | Phases |
|---|---|---|
| `src/main/commanders/test/simple_commanders_test_highlevel_pcg.f90` | new entry `pcg_precond_bench`; the `pcg_recon` stage of an adopted arm | 1, 2, 3 |
| `src/main/commanders/test/simple_commanders_test_highlevel.f90` | the entry's commander type and interface | 1 |
| `src/main/commanders/test/simple_test_registry.f90` | the entry's registry row, if the registry lists measure-only entries | 1 |
| `src/main/commanders/test/simple_test_pcg_fixture.f90` | the fully covered synthetic set of decision 9's control | 1 |
| `src/main/exec/simple_test_exec_highlevel.f90` | the entry's route | 1 |
| `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | the entry's UI and help | 1 |
| `src/main/volume/simple_reconstructor_pcg.f90` | an adopted arm in `apply_precond`; the line-partial inner product; threaded element-wise passes | 2, 3 |
| `src/main/opt/simple_pcg_solver.f90` | threaded whole-array updates; decision 10 | 3 |
| `src/main/strategies/parallelization/simple_rec3D_pcg_strategy.f90` | the report line of `MRES` under decision 10, if needed | 3 |
| `src/main/pftc/simple_polarft_corr.f90` | the distance conversion; the Euclidean shift-search kernels | 4, 5 |
| `src/main/pftc/simple_polarft_shiftmap.f90` | the cell scoring of `shiftmap_draw` | 4 |
| `src/main/pftc/simple_polarft_calc.f90` | interfaces and per-thread components, if needed | 4, 5 |
| `src/main/pftc/simple_polarft_core.f90` | per-thread buffers at `new`/`kill`, if needed | 5 |
| `src/main/pftc/simple_polarft_geom.f90` | the single-precision shift matrix, if measured in | 5 |
| `src/main/pftc/simple_polarft_block.f90` | the block kernel's call of the shared tail, if its signature changes | 4 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | `draw_posterior_row`, the quadrature's weights | 4 |
| `src/utils/math/simple_math.f90` | the array exponential (decision 7) | 4 |
| `src/main/commanders/test/simple_polar_matching_bench.f90` | the benchmark's breakdown rows for the tail and the shift search, if needed | 4, 5 |
| `src/main/cftc/simple_cartft_calc.f90` | the pixel table; the float32 Euclidean kernel | 7 |
| `src/main/cftc/simple_cartft_pose_opt_system.f90` | the kernel's call site, if its signature changes | 7 |
| `src/main/interp/simple_cartesian_fourier.f90` | the array form of the B-spline gather | 7 |
| `src/main/commanders/test/simple_commanders_test_highlevel_cont.f90` | the benchmark's rows, if needed | 7 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_tester.f90` | the draw's check against the double draw | 4 |
| `src/main/pftc/simple_pftc_shsrch_grad_tester.f90` | the shift search's evaluation counts, if needed | 5 |
| `src/main/commanders/test/simple_commanders_test_class.f90` | the suite row of a new tester (the array exponential's, beside `simple_math`; a PCG tester if `pcg_recon` cannot hold the inner product's check) | 3, 4 |
| `src/main/ui/simple_test/simple_test_ui_class.f90` | the `suite=` help of that suite | 3, 4 |
| `doc/policies/3D/reconstruct3D_pcg_policy.md` | the preconditioner, the inner product, `MRES` | 2, 3, 8 |
| `doc/policies/3D/refine3D_policy.md` | the continuous kernel's precision; the tail | 8 |
| `doc/implementation_notes/completed/pcg_decision_log.md` | the dated entry | 2, 8 |
| `doc/implementation_notes/README.md` | this note's row | 8 |
| `doc/implementation_notes/planned/float32_kernels_and_pcg_precond.md` | this note: Progress | each |
| `doc/implementation_notes/planned/float32_kernels_and_pcg_precond_report.md` | new: the run's report | 8 |

A listed `x.f90` also covers `x_tester.f90` (the fence's companion rule).

## Progress

(one entry per phase, written by the run)
