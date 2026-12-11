# A float32 correlation kernel in residual form for continuous pose refinement

Planned 2026-11-29; ruled by Hans 2026-11-30 (decisions 1-5, 7 and 8 as proposed, decision 6 replaced: ruling R1 in
Progress); launched on the Dell 2026-11-30 (run `cc_resid`). Phase 0's negative control showed that the naive float32
kernel already resolves the Gauss-Newton step, and ruling R6 (Hans, 2026-11-30) reduced the plan to that naive form,
as decision 5 provides. Dispatched in Phase 2, the naive kernel failed eight unchanged assertions of
`unit_cart_align3D` and decision 7 in the capture regime. Ruling R7 (Hans, 2026-11-30) withdrew R6 and returned the
plan to the residual form. Phase 2 built, calibrated and dispatched it and kept it: decisions 4 and 7 are met and
every existing assertion passes (Progress). The report is `cont_cc_residual_kernel_report.md`. Nothing is committed
before the Apple-silicon read; the plan stays in `planned/` until then. It builds on the float32 kernels run
(`float32_kernels_and_pcg_precond.md`, run `f32_pcg`): its pixel table and array gather.

**Base.** Master `d860f264e` (2026-11-30): `df7810e2f` lands `f32_pcg` with the Apple-silicon read's gather fix and
the PCG chain fix, `d860f264e` its skill lines. "What the code check found" was re-checked there on 2026-11-30.
Launch ruling R4 (2026-11-30): the run's base is the copy's HEAD, `d860f264e`, so no re-pin; Phase 0 re-checked
section 5 on the Dell.

**Purpose (R1).** The kernel is the CPU mirror of the numerics the GPU route will run, so the CPU path can test them
at length before the integration (`mlx_fortran_division_of_work.md`). mlx-fortran's cartft toy (K5) computes the
per-pixel terms in float32 with partials added in double on the host, and its correlation does not resolve a pose
closer than about 1e-4 rad in float32 (a claim of that repository, not measured in SIMPLE: decision 5 measures it).
It is adopted on its numerics, not on its speed. Ruling R7 (after R6, withdrawn): the kernel is the residual form.
The naive float32 cc kernel, the form the toy runs, resolves the Gauss-Newton step to about 2e-8 on SIMPLE's operator,
but its objective only to about 1e-8 absolute. Near a clean optimum that error breaks finite-difference and objective
comparisons, at about 1e-4 rad: probably the toy's figure (a hypothesis). The residual form is to remove it
(Progress).

## 1. Why

Continuous pose refinement (`refine=cont`, the `pose_cont` follow-up) spends most of its search in one kernel,
`pose_normal_terms` in `src/main/cftc/simple_cartft_calc.f90`. The `f32_pcg` run gave the Euclidean objective a
float32 version of that kernel: a pixel table per particle slot, an array gather, one vectorised pass whose float32
partial sums are added in double. It costs 18-24 % fewer thread-seconds per pixel-evaluation at 24 threads on the Dell
and 23-29 % at one thread (measured, `f32_pcg` Phase 7). The correlation objective (`objfun=cc`) kept the double
kernel, because it forms 1 - cc from large sums: near the optimum the difference cancels, and in float32 a pose stops
resolving at about 1e-4 rad against 1e-7 for Euclid (measured on mlx-fortran's reference implementation, not on
SIMPLE). The cc kernel is now the larger of the two: 13.1 % of the local regime's thread-seconds and 2.3 % of the
capture regime's in `cont_refine3D_bench` on the Dell (measured, `f32_pcg` Phase 0 timer tree; Euclid 11.8 % and
2.0 %), 13.2-13.7 % of the local regime after Phase 7.

As planned before Phase 0, a residual form was to remove the cancellation without changing the objective. With
unit-norm images x = X/|X| and m = M/|M| over the band (the Friedel mates and the DC pixel counted as the kernel
counts them),

    1 - cc = (1/2) |m - x|^2,

so the pass can work on the per-pixel residual r = m - x, which is small near the optimum, exactly as the Euclidean
pass works on M - X. The gradient follows from dm = (dM - m Re<m, dM>)/|M|:
g_a = Re<r, J_a>/|M| - (1 - cc) Re<m, J_a>/|M|, the second term small by its factor (1 - cc). The Gauss-Newton
matrix is the same tangential form the double kernel builds (`finalize_cc_normal_terms`). What the per-pixel pass
needs and the current layout does not give is |M|, the model's norm at the current pose, before the pass.

Phase 0 measured the premise on the Gauss-Newton step. There it does not hold: the naive float32 correlation kernel
(the Euclidean kernel's frame with the cc sums, partials per block added in double) moves the step at the truth pose by
at most 2.2e-8 on the tester's particles and 1.9e-8 on a noise-free one, within the 1e-7 ceiling that the residual
form was to reach. Ruling R6 (Hans, 2026-11-30, "Naive form (a)") reduced the plan to the naive form.

Phase 2 dispatched that kernel and found the cancellation in its objective instead. 1 - cc carries an absolute float32
error of about 1e-8 whatever its value. On noise-free particles near the optimum that error fails eight unchanged
assertions of `unit_cart_align3D`, the centred and second differences of the objective. In the capture regime it
decides some of the optimiser's step acceptances, which fails decision 7. Ruling R7 (Hans, 2026-11-30, "Residual
form") withdrew R6: the plan builds the residual form and judges it with those assertions unchanged.

## 2. Contract

- **The objective does not change.** The new kernel computes the same 1 - cc, gradient and Gauss-Newton matrix as
  `pose_normal_terms_dp` on a cc slot, to the tolerances of decision 4, with the same `curvature_scale`. The score
  (`score`), the statuses of `cartft_pose_opt` and the transaction are untouched.
- **What changes.** The last bits of every cc continuous solve: its poses, scores and the iteration counts of its LM
  solves.
- **What stays byte-identical at one thread with a fixed seed.** Every `objfun=euclid` path (the float32 Euclidean
  kernel is not edited), the polar matching, `refine_shift` (`shift_normal_terms`), the reference files and their
  materializer.
- **Thread identity.** Partial sums are cut by the pixel table's order (blocks of a fixed count), never by the
  thread; a cc solve's result does not depend on the team.
- **Off-state.** None: no parameter, no switch, no compile flag. `pose_normal_terms_dp` stays as the reference of
  the testers, as for Euclid. A kernel that fails decision 4 or 7 is restored.
- **Both architectures.** Nothing is committed before the Dell and the Mac both pass decisions 4 and 7 (decision 5
  was closed in Phase 0). Launch ruling R2 (2026-11-30): the run is the Dell's half; the Mac's part is
  done at the read after the run, from the report's commands, and a Mac column the run cannot fill is not a stop.

## 3. Decisions (proposed 2026-11-29, ruled 2026-11-30; numbers tagged by origin)

1. **Norm first, by two passes over gathered arrays.** *Lapsed by ruling R6 (2026-11-30) for the naive kernel;
   restored by ruling R7 (2026-11-30), with R1's norm sum.* The pass that
   needs |M| gathers the whole band first into arrays of the table's length (value and three derivatives), sums
   |M|^2 = sum |wp V|^2 as float32 partials per block of `CART_POSE_BLOCK` added in double (the GPU's form, R1:
   no per-pixel double), then runs the float32 residual pass over the stored arrays. The gather is the kernel's
   dominant cost, so it runs once. The arrays are allocatable locals of the call (heap, not stack: macOS gives
   secondary threads 512 KB), sized by the table: about 0.7 MB per thread at `box_crop` 256 (guessed, from about
   22,600 half-plane pixels at shell 120). Rejected before the run: a norm carried from the previous evaluation (it
   changes the objective between evaluations, so the LM acceptance would compare two definitions).
2. **The pixel table for cc slots.** `fill_ptcl` builds the table for cc slots too, from the unwhitened observation
   and transfer; no new field (the `f32_pcg` Phase 7 record: the table holds every input a cc pass reads). |X| is
   the slot's `power`, already computed.
3. **The pass (proposed 2026-11-29; replaced by the naive pass under ruling R6 in Phases 1 and 2; restored by ruling
   R7).** Terms in float32: r = m - x per pixel with m = wp V / |M|, x = X/|X|; the objective's sum (1/2) sum |r|^2,
   the gradient's sum Re<r, J_a> and the model-gradient sum Re<m, J_a>, the 15 Gauss-Newton entries and the two
   curvature-scale sums. Float32 partials per block of `CART_POSE_BLOCK` pixels added in double, as the Euclidean
   pass (Phase 1 renamed `CART_EUCLID_BLOCK` and `CART_EUCLID_CHUNK` to `CART_POSE_BLOCK` and `CART_POSE_CHUNK`, since
   both kernels use them; they stay, ruling R7). The DC pixel, the Friedel factor, the normalisation and the
   finaliser stay double. A second routine beside `euclid_pose_pass` (the sums differ), not a branch inside it. It
   replaces the naive pass in the calculator. The naive pass (ruling R6: the 27 cc sums, model power, cross term,
   gradient against the observation, model gradient, Gauss-Newton entries and curvature-scale sums, finalised by
   `finalize_cc_normal_terms`) stays as `scratch/keep/patches/naive_cc.patch` (ruling R7).
4. **Tolerances (decision 5 of `f32_pcg`, with its 2026-11-29 rulings).** Each measure is calibrated on 20 seeds
   (lesson of the PCG inner product and of the Euclidean gradient, where one calibration seed was too tight for
   float32's seed-to-seed spread), the tolerance twice their largest error, capped at its ceiling, frozen in Progress,
   then judged on the tester's two judged seeds; a miss there restores the kernel. Ceilings: the objective's error
   1e-7 absolute on 1 - cc (guessed: Euclid's measured objective error is 2-4e-8 relative); the gradient as the
   Gauss-Newton step it moves, max |H^-1 (g_sp - g_dp)|, 1e-7 radians or pixels at every pose including the truth
   (ruled for Euclid 2026-11-29: the float32 Euclidean pose resolution); the Gauss-Newton matrix 4e-6 of its diagonal
   (as for Euclid). Ruling R6: applies as written to the naive kernel, with a fresh 20-seed calibration of the
   repository's kernel (not Phase 0's prototype numbers), the tolerances frozen in Progress before the judged seeds,
   the ceilings unchanged. Ruling R7: recalibrated in the same way for the residual kernel, on 20 seeds not used
   before.
5. **Negative control (pre-registered).** In Phase 0, a scratch patch computes the cc kernel naively in float32
   (1 - cc from float32 partial sums of the cross term and the power) and runs decision 4's step measure on it. It
   must fail the step ceiling at the truth pose, by at least a factor of 10 (guessed, from mlx-fortran's 1e-4 against
   1e-7). If it passes, the premise does not hold for SIMPLE's operator: stop, and the plan reduces to the naive form,
   which the maintainer rules on. Done in Phase 0 on the Dell: the control passed (2.2e-8 at the truth pose), the
   run stopped, and ruling R6 adopted the naive form; the decision is closed. Phase 2 found what the step measure
   does not see: the naive objective's absolute error (about 1e-8) breaks objective comparisons near a clean
   optimum. Ruling R7 withdrew R6 on that evidence.
6. **Speed, reported, not gated (R1).** On `cont_refine3D_bench objfun=cc`, the search's thread-nanoseconds per
   pixel-evaluation in the local and capture regimes, at the full team on the Dell (24 threads) and on the Mac (its
   core count), six interleaved rounds each way, and at one pinned thread, beside the A-A spread. A slower kernel is
   kept and its cost stated in the report. Proposed before the ruling: a 10 % bar in the local regime. Launch ruling
   R1 (2026-11-30): the Dell is also the maintainer's machine; `uptime`'s load goes beside every timing, and a timing
   taken while the load that is not the run's own is above 2 is retaken. Ruling R6 adds two items, information and
   not gated: the objective-comparison resolution sqrt(2 dobj/H_aa) of the repository's kernel at the truth pose (the
   pose its objective's float32 error dobj leaves unresolved, H_aa the Gauss-Newton diagonal; Phase 0's diagnostic),
   and on `cont_refine3D_bench objfun=cc` the LM steps rejected per solve before and after (the BENCH records' trial
   evaluations less accepted steps: none on the base). Ruling R7 reports these naive against residual, with 1 - cc at
   the exact noise-free pose and the errors of the gradient and oracle assertions that the naive kernel failed.
7. **Behaviour.** `lib_cart_align3D` (cc at 8 and 4 Angstrom, gated on the truth) and `cont_refine3D_1jxy` (its
   stage b is `objfun=cc`: median rotation error 0.229 degrees on the base, floor 1.5) pass on both machines; on
   `cont_refine3D_bench objfun=cc`, seeds 0-2, every solve commits as on the base and the passes per solve stay
   within the base's range over those seeds (measured in Phase 0).
8. **No experimental data.** The run reads none; the maintainer's bgal or PfCRT read under `objfun=cc` follows the
   commit.

Defaults taken without a question: the routine names `pose_normal_terms_cc_sp` and `cc_pose_pass`; the block is
`CART_EUCLID_BLOCK` (renamed `CART_POSE_BLOCK` if both kernels use it; done in Phase 1, the chunk with it; undone
by Phase 2's restore of the naive kernel and brought back under ruling R7); the tester extends
`test_euclid_kernel_single_precision`'s fixture rather than copying it.

## 4. Not in this plan

The Euclidean kernel and its tester's tolerances; `shift_normal_terms` and `refine_shift`; the polar cc kernels of
`pftc`; the reference layout; a carried norm (decision 1); the naive pass (kept as a patch, ruling R7); any new
parameter. Every file not in the table.

## 5. What the code check found (at the base)

- `pose_normal_terms` dispatches on the slot's objective: Euclid to `pose_normal_terms_sp`, cc to
  `pose_normal_terms_dp`, which accumulates `prediction_power`, `cross_real`, `model_gradient` and the gradient
  against the observation, then `finalize_cc_normal_terms` forms 1 - cc as `1 - cross_real/sqrt(P_X P_M)`.
- The pixel table (`tab_h`, `tab_k`, `tab_shell`, `tab_fh`, `tab_fk`, `tab_observed`, `tab_transfer`) is built in
  `fill_ptcl` for Euclidean slots only.
- The double kernel's per-point gather is `gather_packed_bspline3_window_grad` again (restored at the Apple-silicon
  read, a thin public form over the same private body as the array gather). On the Mac the cc route's local regime is
  then master's (+1.0 %) and its capture regime 10 % slower per pixel (measured 2026-11-30): the body inlines into
  neither gather, so a point costs one more call than on master. Phase 0 measures this base, not master.
- The float32 Euclidean tester judges the gradient as a Gauss-Newton step (`H^-1 dg` via `matinv`), tolerance 1e-7.

## 6. Change types and gates

| phase | type | gate |
|---|---|---|
| 0 | measurement | builds, fast gate, the base's cc A-A on both machines, the negative control |
| 1 | tests and a new kernel, not dispatched | decision 4 on the tester; Euclid byte-identical |
| 2 | result-changing (cc only) | decision 7 on both machines, decision 6 reported; Euclid byte-identical; under ruling R7 the residual kernel recalibrated (decision 4) and `unit_cart_align3D` with every existing assertion unchanged |
| 3 | documents | the report |

## 7. Rules and stops

- Common rules of `f32_pcg` section 7: no new parameter, no relaxed tolerance without a ruling, a file-table row
  before an edit, experimental variants as patches under scratch, `!$omp simd` loops checked vectorised in a scratch
  build before timing.
- Stops: the negative control passes (decision 5; met in Phase 0 and answered by ruling R6); an Euclidean output
  changes; a file outside the table; the base fails decision 7 on either machine; a residual kernel that fails an
  unchanged assertion of `unit_cart_align3D` (ruling R7).
- Gates no ruling may waive: Euclid byte identity, `cont_refine3D_1jxy`, `lib_cart_align3D`, both architectures.

## 8. Phases

### Phase 0: the base and the control

On the Dell and the Mac: Release build, fast gate; `cont_refine3D_bench objfun=cc` at the full team on seeds 0-2 and
seed 0 twice (A-A), at one pinned thread with `nptcls=500` twice; `lib_cart_align3D`; `cont_refine3D_1jxy`. The
negative control of decision 5 on the Mac and the Dell (`local_inplace_preserved_update_history` passes at the base
since `df7810e2f`). Exit: the A-A spreads, the passes per solve per seed, the control's step error at the truth pose, in
Progress. Done on the Dell 2026-11-30; its measurements and its control stand as its exit (ruling R6).

### Phase 1: the kernel and its tester

The table for cc slots (decision 2), `pose_normal_terms_cc_sp` with `cc_pose_pass`, the naive kernel of decision 3
(ruling R6; decision 1 lapsed), a tester check beside the Euclidean one (objective, step, Gauss-Newton matrix against
`pose_normal_terms_dp` on cc slots, the production block and three others, the 20-seed calibration in a scratch run,
then the two judged seeds), and the objective-comparison resolution at the truth pose reported (ruling R6). Not
dispatched yet. Exit: decision 4 met on both machines; `unit_cart_align3D` passes; the Euclidean benchmark's poses
and metrics byte-identical to the base at seed 0. Ruling R7 moved the residual kernel's construction, calibration and
judgement into Phase 2.

### Phase 2: dispatch and judgement

`pose_normal_terms` dispatches cc slots to the new kernel. Decision 6 measured on both machines (frozen builds,
interleaved, the load beside each number), with the LM steps rejected per solve before and after (ruling R6);
decision 7. Exit: decision 7 met and decision 6 recorded, or the kernel restored and recorded with its numbers.

Ruling R7 (2026-11-30) adds to Phase 2 the residual kernel, in this order:
- finish the naive kernel's behaviour series (information for the report);
- replace its pass by the residual form of decisions 1 and 3;
- recalibrate decision 4 on 20 fresh seeds, frozen in Progress before the judged seeds run;
- dispatch the kernel and judge it, with these gates: `unit_cart_align3D` with every existing assertion unchanged,
  decision 7, and Euclid byte identity; decision 6 reported, naive against residual.

Exit: those gates met and decision 6 recorded, or the residual kernel restored and recorded with its numbers. A
residual kernel that fails an unchanged assertion is a stop.

### Phase 3: documents and report

`refine3D_policy.md` (the continuous kernel's precision paragraph), the skill line proposed for `simple-main-cftc`,
the README row, the report beside this plan (`doc/how2s/how2write_agent_plans.md` section 8) with a section "For
mlx-fortran" (`mlx_fortran_division_of_work.md` section 5). Under ruling R7 it says: the naive float32 cc kernel
resolves the Gauss-Newton step to about 2e-8 but its objective only to about 1e-8 absolute, which breaks
finite-difference and objective comparisons near a clean optimum (about 1e-4 rad); the residual form removes that.
It gives both forms' numbers, the routine, the commit, and the kernel's step errors at the truth pose. Exit: the
report.

### File table

| file | what | phases |
|---|---|---|
| `src/main/cftc/simple_cartft_calc.f90` | the table for cc slots; `pose_normal_terms_cc_sp`, `cc_pose_pass`; the dispatch | 1, 2 |
| `src/main/cftc/simple_cartft_calc_tester.f90` | the kernel's check against the double kernel; the dispatch's checks | 1, 2 |
| `src/main/commanders/test/simple_commanders_test_highlevel_cont.f90` | the benchmark's rows, if needed | 0, 2 |
| `src/main/interp/simple_cartesian_fourier.f90` | the point gather's comment, which named the cc route (comment only) | 2 |
| `doc/policies/3D/refine3D_policy.md` | the continuous kernel's precision | 3 |
| `doc/implementation_notes/README.md` | the row | 3 |
| `doc/implementation_notes/planned/cont_cc_residual_kernel.md` | Progress | each |
| `doc/implementation_notes/planned/cont_cc_residual_kernel_report.md` | the report | 3 |

## Progress

- **Rulings (Hans, 2026-11-30, before launch).** Decisions 1-5, 7 and 8 adopted as proposed. **R1**, on decision 6:
  "I think it is important for robustness testing that we mirror the numerics that we will have in place on the GPU
  side of things, so that we can test it extensively before integration using the CPU code path." Taken as: the
  kernel's purpose is the GPU's numerics on the CPU path; speed is reported, not gated (decision 6); the norm's sum
  takes the GPU's form, float32 partials added in double (decision 1); the report carries the form back to
  mlx-fortran (Phase 3). Base re-pinned to `d860f264e`.
- **2026-11-30, Phase 0 on the Dell (the base and the control): the base measured, then STOPPED at the negative
  control.** The naive float32 correlation kernel resolves the Gauss-Newton step at the truth pose to 2.2e-8, not
  worse than 1e-6 as decision 5 requires of it, and within decision 4's ceiling of 1e-7. The premise of the plan does
  not hold for SIMPLE's operator, and section 7 makes that a stop for the maintainer's ruling. Nothing in `src/` was
  changed.
  - Setting. Base: the copy's HEAD `d860f264e`, the plan's Base line (launch ruling R4: no re-pin), with the plan's
    ruling edits and its README row as uncommitted documents. The Dell: Oracle Linux 8.10, Intel Core Ultra 9 285
    (24 cores: 0-7 performance, 8-23 efficiency, no hyperthreading), 62 GB, no GPU. gfortran 15.2.1
    (gcc-toolset-15), CMake 3.26.5. Every tree is configured with `cmake -S <src> -B <tree>
    -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF
    -DPython3_EXECUTABLE=/usr/bin/python3.12`, then `make -j20`, `make install` and `scripts/run_fast_gate.sh`.
    The Dell has GTK 3's runtime but not its development files, so a runtime-only pkg-config file (copied from run
    `f32_pcg`) is on `PKG_CONFIG_PATH`. The OpenBLAS cache came from the maintainer's checkout and the gtk-fortran
    cache from `f32_pcg`, both read only, so neither was rebuilt. Load: no job but the run's own ran during the
    phase (checked with `ps`). The 1-minute load printed before a run, up to 18, is the tail of the run's previous
    benchmark. Paths below are under `/home/elmlundho/agent_runs/cc_resid/scratch`: scripts in `keep/tools/`, runs
    in `keep/bench/`, logs in `logs/`; the journal is `state/journal_phase_0.md`. Files changed: this note only
    (the launch rulings R1, R2 and R4 written into the Base line, the contract and decision 6; this entry).
  - Build and fast gate. The base export `keep/src_base` (`git archive d860f264e` plus the two launch documents) is
    built Release in `keep/build_base`, kept for the later phases and never rebuilt. Fast gate 15 of 15
    (`logs/build_base.log`).
  - Section 5 re-checked on the base's code; all four findings hold. `pose_normal_terms` sends Euclidean slots to
    `pose_normal_terms_sp` and cc slots to `pose_normal_terms_dp`, whose finaliser forms 1 - cross/sqrt(P_X P_M).
    `fill_ptcl` builds the pixel table only when a half is given, that is for Euclidean slots. The double kernel's
    one-point gather is a thin public form over the same private body as the array gather. The float32 Euclidean
    tester judges the gradient as the Gauss-Newton step H^-1 dg through `matinv`, with tolerance 1e-7.
  - The continuous benchmark on the base. `cont_refine3D_bench` simulates 1JYX particles at box 256 (10,000 unless
    stated), perturbs their poses by 2 degrees and 1 Angstrom (the local regime) or 15 degrees and 2.6 Angstroms
    (the capture regime), and runs one continuous refinement pass per objective. Committed is the fraction of
    solves whose pose was accepted. The cost measure is the search's thread-seconds over its pixel-evaluations (a
    pixel-evaluation is one pixel of one objective pass), in nanoseconds. Basin: the fraction within lp/(mask
    radius) of the truth. Runs `keep/bench/p0_*`, table from `keep/tools/p0_table.py`:

    | run | threads | regime | committed | passes per solve | pixel-evaluations | ns per pixel-evaluation | basin | median rotation error (deg) |
    |---|---|---|---|---|---|---|---|---|
    | cc seed 0 (A) | 24 | local | 1.000 | 4.6820 | 574,575,040 | 78.45 | 1.000 | 0.0865 |
    | cc seed 0 (A again) | 24 | local | 1.000 | 4.6820 | 574,575,040 | 76.65 | 1.000 | 0.0865 |
    | cc seed 1 | 24 | local | 1.000 | 4.6786 | 574,157,792 | 74.41 | 1.000 | 0.0861 |
    | cc seed 2 | 24 | local | 1.000 | 4.6790 | 574,206,880 | 76.92 | 1.000 | 0.0861 |
    | cc seed 0 (A) | 24 | capture | 1.000 | 7.3007 | 126,448,124 | 54.62 | 1.000 | 0.3435 |
    | cc seed 0 (A again) | 24 | capture | 1.000 | 7.3007 | 126,448,124 | 53.15 | 1.000 | 0.3435 |
    | cc seed 1 | 24 | capture | 1.000 | 7.3073 | 126,562,436 | 52.79 | 1.000 | 0.3457 |
    | cc seed 2 | 24 | capture | 1.000 | 7.3014 | 126,460,248 | 53.53 | 1.000 | 0.3417 |
    | Euclid seed 0 | 24 | local / capture | 1.000 / 1.000 | 4.7199 / 6.9624 | 579,226,128 / 120,588,768 | 63.71 / 42.99 | 1.000 / 1.000 | 0.0844 / 0.2695 |
    | cc, 500 particles, CPU 0 (A, A) | 1 | local | 1.000 | 4.6200 | 28,348,320 | 48.63 / 48.45 | 1.000 | 0.0876 |
    | cc, 500 particles, CPU 0 (A, A) | 1 | capture | 1.000 | 7.4100 | 6,417,060 | 40.88 / 40.38 | 1.000 | 0.3506 |
    | Euclid, 500 particles, CPU 0 (A, A) | 1 | local | 1.000 | 4.5420 | 27,869,712 | 38.78 / 38.92 | 1.000 | 0.0865 |
    | Euclid, 500 particles, CPU 0 (A, A) | 1 | capture | 1.000 | 6.9920 | 6,055,072 | 30.64 / 30.95 | 1.000 | 0.2795 |

    The A-A spreads of the cost: 2.3 % (local) and 2.7 % (capture) at 24 threads, single runs; 0.4 % and 1.2 % at
    one pinned thread. Over seeds 0, 1 and 2 at 24 threads every cc solve commits and every particle ends in the
    basin. Passes per solve range over 4.6786-4.6820 (local, a range of 0.0034) and 7.3007-7.3073 (capture, 0.0066):
    this is decision 7's range. The cost spreads 5.3 % (local) and 3.4 % (capture) over the three seeds.
  - Byte identity (`keep/tools/ident.sh`, `keep/bench/p0_ident.txt`). The two cc runs at seed 0 and 24 threads agree
    in `metrics.tsv` and in every particle's 3D record of the reference, local and capture cases. Of their 38 large
    output files only the reference's `sigma2_state.bin` differs: the reconstruction's noise spectra are summed in
    thread order, and no cc case reads them. That file is a declared exclusion for comparisons at 24 threads. The
    one-thread pairs (cc twice, Euclid twice, 500 particles, CPU 0) agree in every file. These one-thread runs
    (`keep/bench/p0_cc_pin_a` and `p0_eu_pin_a`) are the byte references of the later phases, and the 24-thread
    seed-0 runs a second comparison. Taken under delegation: one-thread references of 500 particles rather than
    10,000, which would cost about half an hour per run and phase.
  - Behaviour on the base. `lib_cart_align3D` passes (52 of 52 assertions, `keep/bench/p0_lib_cart_align3D_report.txt`).
    `cont_refine3D_1jxy` passes every one of its 113 rows in 381 s at its registered 8 threads
    (`keep/bench/p0_cont_refine3D_1jxy_metrics.tsv`). Stage b, `objfun=cc`, has a median rotation error of 0.2290
    degrees (floor 1.5), shift 0.058 pixels (floor 0.2) and basin 1.000; stage a has 0.959 degrees.
    `local_inplace_preserved_update_history` passes.
  - The negative control (decision 5). It ran in a scratch copy of the base, `keep/src_negctl` built in
    `keep/build_negctl` (fast gate 15 of 15), with the patch `keep/patches/negctl.patch`; it never entered the
    repository. `fill_ptcl` builds the pixel table for cc slots too. `pose_normal_terms_cc_naive` runs the
    Euclidean kernel's frame (the table in passes of 64 pixels, the array gather) with one float32 pass of the 27
    cc sums: model power, cross term, gradient against the observation, model gradient, the 15 Gauss-Newton entries
    and the two curvature-scale sums. The partials are added in double per block, and the DC pixel, the Friedel
    factor and `finalize_cc_normal_terms` stay double. Its tester routine uses the fixture of
    `test_euclid_kernel_single_precision`: box 96 and band to shell 46, about 3,300 half-plane pixels;
    CTF-weighted Gaussian-blob particles at noise 0.5 and 4 times the signal's rms; bands from shell 2 and from
    DC; the truth pose and two perturbed ones; the tester's seeds 20261129, 20261130 and 20261131. It compares cc
    slots against `pose_normal_terms_dp` with decision 4's measures. The verdict was written in the journal before
    the first control run: the largest step error at the truth pose, block 64, over the tester's seeds, noise
    levels and bands; the premise holds if it exceeds 1e-6. Largest errors over the tester's seeds
    (`keep/negctl_run/negctl_cart_calculator.log`):

    | block of float32 partials | step at the truth pose | step at the perturbed poses | objective, absolute on 1 - cc | Gauss-Newton, of sqrt(H_aa H_bb) |
    |---|---|---|---|---|
    | 64 (production) | **2.20e-8** | 6.10e-8 | 5.56e-8 | 7.61e-8 |
    | 256 | 8.56e-8 | 7.32e-8 | 6.94e-8 | 1.53e-7 |
    | 1,024 | 8.92e-8 | 7.69e-8 | 1.02e-7 | 2.29e-7 |
    | the whole band | 6.88e-8 | 1.79e-7 | 1.32e-7 | 3.26e-7 |

    **Verdict: 2.20e-8 does not exceed 1e-6, so the premise does not hold: stop.** On the same particles the
    float32 Euclidean kernel's step at the truth pose is 1.41e-8, so the naive cc kernel is at most about 1.6 times
    it. On 20 further seeds (20262001 to 20262020, information only) the naive kernel at block 64 gives 3.84e-8 at
    the truth pose, 9.14e-8 away from it, 5.26e-8 on the objective and 8.07e-8 on the Gauss-Newton matrix. Each is
    inside decision 4's ceilings (1e-7, 1e-7 and 4e-6), so the naive form would very likely pass decision 4
    itself. An independent read of the patch found no defect: the naive kernel computes the double kernel's cc
    quantities term by term with float32 terms and block partials, on cc slots, against the double kernel's own
    matrix. It noted that the tester's noise keeps 1 - cc at the truth pose at 0.03 or more. The near-noise-free
    case, which the plan's premise is about, is covered only by the diagnostic below (noise 0 and 0.05: steps
    1.9e-8 and 0.6-3.2e-8).
  - What the control shows (`keep/negctl_run/negctl_cart_calculator_2.log`; the same patch adds this diagnostic,
    information only). The step error is set by the float32 rounding of the per-pixel terms. With noise, the
    residual m - x is not much smaller than x (|r|^2 = 2(1 - cc), and 1 - cc is 0.03 to 0.6 on this fixture), so
    the residual form would remove little of that rounding. On a noise-free particle (1 - cc = 1.8e-15), where the
    residual form would gain most, the naive step error at the truth is still 1.9e-8. The cancellation does show
    in the objective. Its float32 error, 0.2-4e-8 at block 64 at the truth pose, bounds the pose that a comparison
    of objectives can resolve: sqrt(2 dobj/H_aa) with the Gauss-Newton diagonal H_aa is 0.6-2.6e-4 radians and
    2-10e-4 pixels. That is the order of mlx-fortran's "about 1e-4 rad" (a claim). A hypothesis, not measured
    here: the toy's figure is this objective-comparison resolution, not the Gauss-Newton step that decisions 4
    and 5 judge. The LM transaction of `cartft_pose_opt` compares objectives when it accepts a step and at commit.
  - For the maintainer to rule (decision 5: "the plan reduces to the naive form, which the maintainer rules on"):
    (a) the naive form, which is the Euclidean kernel's frame with the cc sums, one gather, no second pass and
    no norm first, judged by decisions 4 and 7 as written; (b) the residual form anyway, for ruling R1's mirror of
    the GPU route's numerics, with decision 5's control replaced by one that measures what the residual form changes
    (the objective's error near the optimum, or the objective-comparison resolution above, with a ceiling to set);
    or (c) closing the plan. Phases 1 to 3 have not started. `keep/build_base`, the byte references and this
    entry's runs stay for whichever follows. Answered by ruling R6, option (a): the next entry.
- **2026-11-30, ruling R6 (Hans, after Phase 0's stop: "Naive form (a)"), applied here for the first time; Phase 0
  DONE.** The plan reduces to the naive float32 correlation kernel, as decision 5 provides. Written into the title, the
  purpose paragraph and section 1, the contract (decision 5 no longer among the gates of both architectures),
  decisions 1 (lapsed), 3 (the naive pass, with Phase 0's control patch as its prototype), 4 (a fresh 20-seed
  calibration of the repository's kernel, ceilings unchanged), 5 (closed) and 6 (two items reported besides the cost:
  the objective-comparison resolution at the truth pose, and the LM steps rejected per solve), section 4, the stops
  and Phases 0 to 3. Phase 0's measurements and its control stand as its exit. One base figure for ruling R6's
  second item, from the same runs' BENCH records: the base rejects no LM step. Every trial evaluation is accepted
  in every case run (cc at seeds 0-2 and Euclid at seed 0 at 24 threads, both at one thread; local cc 36,820 of
  36,820 at seed 0, capture cc 63,007 of 63,007), and LM iterations per solve are 4.654-4.657 (local cc) and
  7.219-7.225 (capture cc) at 24 threads. The README row (Phase 3 in the file table) still reads as before; Phase 3
  rewrites it. Phase 0's exit items, all in the entry above:
  - the A-A spreads: 2.3 % (local) and 2.7 % (capture) at 24 threads, 0.4 % and 1.2 % at one thread;
  - the passes per solve for each of seeds 0, 1 and 2, in its table;
  - the control's step errors: 2.20e-8 at the truth pose and 6.10e-8 away from it, at block 64.

  The Mac's part of Phase 0 is left for the read after the run (launch ruling R2).
- **2026-11-30, about 07:12, Phase 1: decision 4's calibration, with the tolerances frozen before the judged seeds
  run.** The kernel is `pose_normal_terms_cc_sp` in the repository, not yet dispatched. It was calibrated in a scratch
  copy of the repository tree (`/home/elmlundho/agent_runs/cc_resid/scratch/keep/src_p1cal`, built in `build_p1cal`).
  That copy adds the tester's cc check with 20 fresh seeds, 20263001 to 20263020, and no assertion; the patch is
  `scratch/keep/patches/p1_calibration.patch` and the log `scratch/keep/p1/cal/calibration_cart_calculator.log`.
  - The fixture is that of `test_euclid_kernel_single_precision`: box 96 and band to shell 46, about 3,300
    half-plane pixels, CTF-weighted Gaussian-blob particles, noise 0.5 and 4 times the signal's rms, bands from shell
    2 and from DC, the truth pose and two perturbed ones. The particles are prepared as cc slots and compared against
    `pose_normal_terms_dp` on the same slots.
  - The calibration rule was written in the journal before the run: per measure, the tolerance is twice the largest
    error over the 20 seeds at block 64, capped at the ceiling. The production block stays 64 unless a larger block
    is within 1.5 times the best on every measure.

  Largest errors over the 20 seeds:

  | block of float32 partials | objective, absolute on 1 - cc | step at the truth pose | step at the perturbed poses | Gauss-Newton, of sqrt(H_aa H_bb) |
  |---|---|---|---|---|
  | 64 | 5.39e-8 | 4.02e-8 | 1.001e-7 | 9.10e-8 |
  | 256 | 8.66e-8 | 1.25e-7 | 1.14e-7 | 1.66e-7 |
  | 1,024 | 1.60e-7 | 1.37e-7 | 1.57e-7 | 2.71e-7 |
  | the whole band | 1.68e-7 | 1.30e-7 | 2.50e-7 | 4.42e-7 |

  Block 64 is the best on every measure, so the production block stays `CART_POSE_BLOCK` = 64.

  **Frozen tolerances at block 64:**
  - **objective 1e-7**: twice 5.39e-8 is 1.08e-7, capped at the ceiling;
  - **gradient step 1e-7** at every pose: twice 1.001e-7, capped at the ceiling;
  - **Gauss-Newton matrix 1.82e-7 of its diagonal**: twice 9.10e-8, ceiling 4e-6.

  The judged seeds are the tester's, 20261130 and 20261131.

  The step at the perturbed poses sits at its ceiling: on one seed of 20 (20263010) the largest is 1.001e-7, 0.1 %
  above 1e-7. The other 19 stay at or below 7.9e-8, with a median of 5.5e-8. At the truth pose the largest is 4.0e-8,
  2.5 times below the ceiling.

  Taken under delegation: the judgement follows the text of decision 4. The tolerance is twice the largest error,
  capped at the ceiling, and the verdict is on the judged seeds, where a miss restores the kernel (the run's
  instructions also make a decision-4 failure a restore, not a stop). The `f32_pcg` rule that decision 4's heading
  cites calls a calibration error above its ceiling a stop. That clause is not in this plan's text or its section 7,
  and is left to the maintainer's review.

  Reported, not gated (ruling R6): over the 20 calibration seeds, the pose that the objective's float32 error leaves
  unresolved at the truth, sqrt(2 dobj/H_aa), is at most 3.4e-4 radians and 1.3e-3 pixels.
- **2026-11-30, Phase 1 on the Dell (the kernel and its tester, not dispatched): DONE.** (Superseded in part:
  Phase 2 restored this kernel and its tester after decision 7; see the Phase 2 entry.) The naive float32 correlation
  kernel `pose_normal_terms_cc_sp` is in the calculator and meets decision 4 on the judged seeds. It is not dispatched:
  every cc and Euclidean result is unchanged, and the one-thread benchmark runs are byte-identical to Phase 0's.
  Files changed: `src/main/cftc/simple_cartft_calc.f90`, `src/main/cftc/simple_cartft_calc_tester.f90` and this note
  (this entry, the calibration entry above, the rename in decision 3 and the defaults). Paths below are under
  `/home/elmlundho/agent_runs/cc_resid/scratch`; the journal is `state/journal_phase_1.md`.
  - The calculator.
    - `fill_ptcl` builds the pixel table for every slot. A cc slot's table holds its unwhitened observation and
      transfer, because only a Euclidean slot is whitened by its noise spectrum.
    - `pose_normal_terms_cc_sp` (private) takes that table in passes of at most `CART_POSE_CHUNK` pixels: the
      locations and the shift phase times the transfer, the array gather, then `cc_pose_pass`.
    - `cc_pose_pass` is one `!$omp simd` pass of the 27 cc sums in float32: model power, cross term, gradient
      against the observation, model gradient, the 15 Gauss-Newton entries and the two curvature-scale sums.
    - The partials are added in double per block of `nblock` pixels. The Friedel doubling, the DC pixel, the
      symmetrisation and `finalize_cc_normal_terms` stay double, as in the double kernel's cc branch.
    - `pose_normal_terms` still sends cc slots to `pose_normal_terms_dp`.
    - `CART_EUCLID_BLOCK` and `CART_EUCLID_CHUNK` are now `CART_POSE_BLOCK` and `CART_POSE_CHUNK` (64 and 256),
      since both kernels use them.
  - The tester. The particles of `test_euclid_kernel_single_precision` come from two shared helpers,
    `sp_kernel_fixture` and `sp_kernel_particle`, with the same draws in the same order. The Euclidean test's
    printed errors are identical to the base's, line for line (`keep/p1/base_cart_calculator.log` against
    `keep/p1/refactor_cart_calculator.log`). `test_cc_kernel_single_precision` runs the same particles as cc slots
    against `pose_normal_terms_dp`. At every block length (64, 256, 1,024 and the whole band) it measures the
    objective (absolute on 1 - cc), the Gauss-Newton step at the truth pose and away from it, and the Gauss-Newton
    matrix. It asserts the frozen tolerances at block 64 on the judged seeds 20261130 and 20261131, and it reports
    the pose that the objective's float32 error leaves unresolved at the truth (ruling R6). It also asserts that both
    kernels return finite terms, since `max` drops a NaN and the error measures alone would pass one. An independent
    read of the diff found that gap. The Euclidean test has the same gap; it predates this run and is left as it is,
    since its tester is outside this plan.
  - Decision 4 met on the judged seeds (`keep/p1/judged_cart_calculator.log`), errors at block 64 against the frozen
    tolerances:

    | seed | objective (tolerance 1e-7) | step at the truth (1e-7) | step away (1e-7) | Gauss-Newton (1.82e-7) |
    |---|---|---|---|---|
    | 20261130 | 4.83e-8 | 1.58e-8 | 5.12e-8 | 5.48e-8 |
    | 20261131 | 5.56e-8 | 1.61e-8 | 4.37e-8 | 7.61e-8 |

    These equal Phase 0's prototype on the same seeds, digit for digit. The objective-comparison resolution at the
    truth on these seeds is 2.7e-4 radians and 1.0e-3 pixels.
  - Vectorisation (`keep/p1/vec`): the calculator was compiled alone with the build's own flags and
    `-fopt-info-vec-optimized`, its module files written to scratch.
    - The cc pass loop vectorises with 32-byte vectors, as the Euclidean pass does, and so does the preparation loop.
    - `cc_pose_pass` is inlined into `pose_normal_terms_cc_sp`: it has no symbol in the object, and the kernel holds
      208 packed 256-bit instructions.
  - Byte identity (`keep/tools/ident.sh`, `keep/bench/p1_ident.txt`, frozen install `keep/frozen/p1_kernel` against
    the base build).
    - One pinned thread, 500 particles, seed 0, for both `objfun=euclid` and `objfun=cc`, against Phase 0's
      references: `metrics.tsv`, every particle's 3D record of the reference and of both cases, and all 37 large
      output files are identical.
    - 24 threads, seed 0, 10,000 particles: `metrics.tsv` and every pose record are identical. The noise-spectrum
      files `sigma2_state.bin` differ (the reference's in both runs, and the Euclidean cases' own two), and the
      base does the same against itself: a second base Euclidean run at 24 threads differs from Phase 0's in the
      same three files (`keep/bench/p1_base_eu_AA.txt`), which are summed in thread order. That makes every
      `sigma2_state.bin` the declared exclusion at 24 threads.
  - Tests: `unit_cart_align3D` passes 1,569 of 1,569 on the final frozen install `keep/frozen/p1_final`
    (`keep/p1/unit/unit_cart_align3D_final.log`). The fast gate passes 15 of 15 (`logs/fast_gate_p1_final.log`). The
    finiteness assertion was added after the identity runs; the calculator's source did not change after them.
  - The independent read of the diff found no defect in the kernel or the Euclidean path. Two of its notes are for
    later phases:
    - Production passes a shell-residual array for every slot, so Phase 2's dispatch must zero it for cc slots, as
      the double kernel does.
    - The skill `simple-main-cftc` still names `CART_EUCLID_BLOCK` and `CART_EUCLID_CHUNK`, and
      `refine3D_policy.md` says that only a Euclidean slot carries a pixel table. Phase 3 updates the policy and the
      report proposes the skill line.
  - Decisions taken under delegation:
    - both block constants are renamed, the chunk with the block;
    - the fixture is moved into helpers rather than duplicated;
    - the calibration seeds 20263001 to 20263020 were run on no cc kernel before;
    - the cc check runs only the two judged seeds, not the Euclidean calibration seed;
    - the step calibration sits at its ceiling and is judged by decision 4's text (entry above);
    - the kernel takes no shell-residual argument: the double kernel's cc branch only zeroes it, and Phase 2's
      dispatch will zero it.
  - Phase 1's exit, item by item:
    - decision 4 is met;
    - `unit_cart_align3D` passes;
    - `cont_refine3D_bench objfun=euclid` at seed 0 is byte-identical to Phase 0's, in both regimes, in pose records
      and `metrics.tsv` (one thread: every file);
    - `objfun=cc` at seed 0 is byte-identical too.
- **2026-11-30, Phase 2 on the Dell, first part: the naive kernel dispatched and judged; a loser.** The naive float32
  cc kernel of ruling R6 was dispatched and judged.
  - It fails eight unchanged assertions of `unit_cart_align3D` and decision 7 in the capture regime: passes per solve
    leave the base's three-seed range on two of three seeds.
  - The journal reported the unit-test failures as a stop condition. Under the run's rule for a decision-7 failure,
    the kernel was restored (`git show d860f264e:<path>` of the calculator and its tester), which superseded Phase 1's
    kernel and tester.
  - Ruling R7 then withdrew R6 (next entry).
  - This entry is the loser's record: the naive pass, in Phase 1's tree with the dispatch, is
    `keep/patches/naive_cc.patch`.

  Paths below are under `/home/elmlundho/agent_runs/cc_resid/scratch`; the journal is `state/journal_phase_2.md`.
  - The dispatch as judged: `pose_normal_terms` sent cc slots to `pose_normal_terms_cc_sp` at the block
    `CART_POSE_BLOCK`, zeroing a requested shell residual as the double kernel does. The cc test asserted that the
    production entry equals the kernel at its block bit for bit; the Euclidean test lost its now-false assertion that
    a cc slot runs the double kernel. Built, frozen as `keep/frozen/p2_dispatch`. The kept diff of both files,
    Phase 1's work included, is `keep/patches/p2_naive_cc_kernel_dispatched.patch`, with the files in
    `keep/p2/loser_src/`.
  - Decision 7 on the frozen dispatched build:
    - `lib_cart_align3D` passes (52 of 52, `keep/bench/p2_lib_cart_align3D_report.txt`).
    - `cont_refine3D_1jxy` passes all 113 rows, and its `metrics.tsv` equals the base's in every row: stage b
      (`objfun=cc`) has a median rotation error of 0.2290 degrees. The project stores Euler angles in float32
      degrees, so changes of the order of 1e-8 radians vanish (`keep/bench/p2_cont_refine3D_1jxy_metrics.tsv`).
    - `cont_refine3D_bench objfun=cc`, seeds 0, 1 and 2 at 24 threads (`keep/bench/p2_cc_s*`): every solve commits
      and every particle ends in the basin, with the base's median errors. In the local regime, passes per solve and
      pixel-evaluations equal the base's on all three seeds. **In the capture regime, passes per solve are 7.3063,
      7.3121 and 7.3080 against the base's 7.3007, 7.3073 and 7.3014; seeds 1 and 2 leave the base's range
      (7.3007 to 7.3073). Decision 7 is not met.**
  - The mechanism. The base rejects no Levenberg-Marquardt step: every trial evaluation is accepted in every case.
    In the capture regime the float32 kernel rejects 61, 49 and 70 steps over 10,000 solves, and the extra passes
    over the base are 56, 48 and 66: each rejected step costs one pass. The objective is formed as
    1 - cross/sqrt(power_X power_M) from float32 partial sums, so it carries an absolute error of about 1e-8 whatever
    the value of 1 - cc. Near convergence the decrease a step brings falls to that level, and the comparison of
    objectives that accepts or rejects a step becomes the float32 error's. Phase 0's diagnostic predicted this
    scale: the objective-comparison resolution, sqrt(2 dobj/H_aa) = 3e-4 radians. The gradient-step control of
    decision 5, which passed, could not see it.
  - The same mechanism fails existing unit tests that the dispatch exercises (`keep/p2/unit_cart_align3D_first.log`;
    the diagnostic copy `keep/src_p2diag` with `keep/patches/p2_diag.patch`, log `keep/p2/diag/p2diag.log`). 8 of
    1,569 assertions of `unit_cart_align3D` fail, all on noise-free cc particles:
    - `test_five_parameter_gradient` compares the gradient with centred differences of the objective at steps of
      1e-4 radians and 1e-3 pixels, 0.01 radians from the truth. Relative errors reach 0.63 against its tolerance
      of 0.03; the Euclidean cases' worst is 5.8e-3.
    - `test_gauss_newton_oracle` requires 1 - cc below 1e-10 where the data equal the model. The float32 objective
      gives -4.4e-8 and -2.6e-8, a correlation above one. The Hessian from second differences at 1e-3 radians
      differs from the Gauss-Newton matrix by 6.4e-2 and 1.5e-2 (pose and shift blocks; tolerance 2e-3; base
      4.6e-5 and 4.9e-6).

    These failures alone would have stopped the phase, since passing would need an assertion change that nothing
    authorizes. The restore that decision 7 requires removes them with the kernel.
  - Euclid byte identity with the dispatch: at one pinned thread with 500 particles, every file of the Euclidean
    benchmark equals Phase 0's (`keep/bench/p2_ident_eu_pin.txt`).
  - The vectoriser on the dispatched source (`keep/p2/vec`, the build's flags plus `-fopt-info-vec-optimized`): the
    cc pass loop vectorises with 32-byte vectors, and both passes are inlined into their kernels.
  - Decision 6, measured and reported (not gated) on the frozen base `keep/build_base` against
    `keep/frozen/p2_dispatch`, `objfun=cc`, rounds A1 B A2 interleaved (`keep/tools/time_p2.sh`, `time_p2.py`;
    `keep/bench/p2_time_team`, `p2_time_pin`; foreign load `logs/p2_time_loadwatch.log`). The search's thread-ns per
    pixel-evaluation, medians, base (pooled A1 and A2) against the naive kernel:

    | setting | regime | base A1 / A2 | naive kernel | change | A-A spread |
    |---|---|---|---|---|---|
    | 24 threads, 10,000 particles, 6 rounds | local | 76.38 / 75.95 | 63.22 | -17.2 % | 0.6 % |
    | 24 threads, 10,000 particles, 6 rounds | capture | 55.38 / 54.36 | 44.09 | -19.8 % | 1.9 % |
    | 1 thread on CPU 0, 500 particles, 3 rounds | local | 48.60 / 48.90 | 38.69 | -20.4 % | 0.6 % |
    | 1 thread on CPU 0, 500 particles, 3 rounds | capture | 40.40 / 40.66 | 30.70 | -24.1 % | 0.7 % |

    The load in every row is the run's own; no foreign process appeared (`logs/p2_time_loadwatch.log`). The work is
    identical round to round for each build. The local regime's work equals the base's; in the capture regime the
    naive kernel makes 7.3063 passes per solve against 7.3007 at 24 threads, and 7.4140 against 7.4100 at one thread.
  - LM steps rejected per solve (ruling R6, information): base 0 in every case; the naive kernel 0 in the local
    regime, and in the capture regime 0.0061, 0.0049 and 0.0070 at 24 threads (seeds 0, 1, 2) and 0.0040 at one
    thread.
  - After the restore: the tree builds; the fast gate passes 15 of 15 (`logs/fast_gate_p2_restored.log`); and
    `unit_cart_align3D` passes 1,541 of 1,541, the base's count, with the oracle back at 4.6e-5
    (`keep/p2/unit_cart_align3D_restored.log`, frozen `keep/frozen/p2_restored`).
  - What it means, in short: on SIMPLE's operator the naive float32 correlation kernel is accurate in its gradient
    (2e-8) and about a fifth cheaper per pixel. Its objective, though, cannot rank two poses closer than about 1e-4
    radians, and the optimiser's step acceptance and the formula tests both rank poses that close. The residual
    form of the plan before ruling R6 targets exactly this objective error. Not measured here.
- **2026-11-30, ruling R7 (Hans, on Phase 2's unit-test failures: "Residual form"), applied here for the first
  time.** R6 is withdrawn and the plan returns to the residual form. Written into the title, the status line, the
  purpose paragraph and section 1, the contract, decisions 1 (restored, with R1's norm sum), 3 (the residual pass;
  the naive pass kept as a patch), 4 (recalibrated on fresh seeds), 5 and 6 (naive against residual), the defaults,
  sections 4, 6 and 7, and Phases 1 to 3. Phase 1's pixel table for cc slots, the shared tester fixture and the
  renamed block constants come back with the residual kernel.
- **2026-11-30, about 09:20, Phase 2 under ruling R7: the residual kernel's calibration, with the tolerances frozen
  before the judged seeds run.** The kernel is `pose_normal_terms_cc_sp` in residual form, dispatched. It replaces the
  naive pass and keeps Phase 1's pixel table for cc slots, the shared tester fixture and the `CART_POSE_*` constants.
  Paths below are under `/home/elmlundho/agent_runs/cc_resid/scratch`.
  - The kernel. The slot's band is gathered once into heap arrays of the table's length. A first float32 pass sums
    |M|^2 per block of 64 pixels, added in double; the DC pixel joins in double. Then one float32 pass forms 27 sums
    on the residual r = m - x of the unit-norm model and observation:
    - |r|^2, Re<r, J_a> (with i f M for the shifts) and Re<m, J_a>;
    - the 15 Gauss-Newton entries and the two curvature-scale sums;
    - Re<r, m>, which serves the correction below.
    A finaliser in double forms 1 - cc = |r|^2/2, the gradient (Re<r, J> - (1 - cc) Re<m, J>)/|M| and the
    tangential Gauss-Newton matrix.
  - A first version normalised inside the float32 pass, by the two scale factors 1/|M| and 1/|X| rounded to float32.
    On 20 seeds (20264001 to 20264020) it passed every existing assertion, but its Gauss-Newton step away from the
    truth reached 1.22e-7. The rounding of the two factors gives m and x a common relative scale error of up to
    about 6e-8. That error lies along the model-gradient direction, which the tangential Gauss-Newton matrix inverts
    poorly. Decision 3 keeps the normalisation in double, so the sums are now corrected in double for the exact
    scale ratios alpha and beta: r = (r_s - (alpha - beta) m)/beta. On the same seeds, the step away fell to 8.7e-8
    and the objective's error from 5.0e-8 to 2.4e-8. Those 20 seeds then count as development evidence only.
  - The calibration of the corrected kernel. The rule was written in the journal before the run. It uses 20 seeds
    never run before, 20265001 to 20265020, in a scratch copy of the repository
    (`keep/src_p2cal`, patch `keep/patches/p2_residual_calibration.patch`, log `keep/p2/cal/residual_calibration.log`).
    The fixture is Phase 1's, and the 1,785 assertions of `unit_cart_align3D` pass with it, every existing one
    unchanged. Largest errors over the 20 seeds:

    | block of float32 partials | objective, absolute on 1 - cc | step at the truth pose | step at the perturbed poses | Gauss-Newton, of sqrt(H_aa H_bb) |
    |---|---|---|---|---|
    | 64 | 2.56e-8 | 4.48e-8 | 1.078e-7 | 8.66e-8 |
    | 256 | 3.13e-8 | 8.22e-8 | 1.42e-7 | 1.34e-7 |
    | 1,024 | 1.25e-7 | 1.30e-7 | 4.66e-7 | 3.54e-7 |
    | the whole band | 3.59e-7 | 1.90e-7 | 5.46e-7 | 7.92e-7 |

    Block 64 is the best on every measure, so the production block stays 64.

    **Frozen tolerances at block 64:**
    - **objective 5.12e-8**: twice 2.56e-8;
    - **gradient step 1e-7** at every pose: twice 1.078e-7, capped at the ceiling;
    - **Gauss-Newton matrix 1.73e-7 of its diagonal**: twice 8.66e-8.

    The judged seeds are 20261130 and 20261131. As in Phase 1, the step at the perturbed poses sits at its ceiling:
    one seed of 20 (20265014) reaches 1.078e-7, 8 % above it, while the median is 4.7e-8 and the largest at the
    truth pose is 4.5e-8. The judgement again follows decision 4's text: a capped tolerance, the verdict on the
    judged seeds. This is left to the maintainer, as in Phase 1. Reported: the objective-comparison resolution at the
    truth over these seeds is 2.8e-4 radians and 1.0e-3 pixels. The tester's particles are noisy (1 - cc of 0.03 to
    0.6), and the residual form gains near a clean optimum, not on noisy particles.
- **2026-11-30, Phase 2 under ruling R7: the residual kernel dispatched and judged. DONE: kept.** Under
  `objfun=cc`, continuous pose refinement now runs the float32 kernel in residual form:
  - `unit_cart_align3D` passes with every existing assertion unchanged;
  - decision 4 is met on the judged seeds;
  - decision 7 is met, with passes per solve, pixel-evaluations and committed solves equal to the base's on all
    three seeds;
  - the Euclidean route is byte-identical;
  - the cost per pixel-evaluation falls (decision 6 below).

  Files changed in Phase 2, against the base:
  - `src/main/cftc/simple_cartft_calc.f90`: Phase 1's pixel table for every slot and the `CART_POSE_*` constants;
    the residual kernel `pose_normal_terms_cc_sp` with `cc_model_power_pass`, `cc_pose_pass` and
    `finalize_cc_residual_terms`; the dispatch of cc slots in `pose_normal_terms`.
  - `src/main/cftc/simple_cartft_calc_tester.f90`: Phase 1's shared fixture and `test_cc_kernel_single_precision`,
    with the residual kernel's tolerances and the dispatch's checks.
  - `src/main/interp/simple_cartesian_fourier.f90`: one comment that named the cc route; a row was added to the file
    table first.
  - This note.

  Paths below are under `/home/elmlundho/agent_runs/cc_resid/scratch`; the journal is `state/journal_phase_2.md`.
  - The kernel, for a cc slot's band (the half plane counted twice, DC once):
    - the pixel table is gathered once into heap arrays of the table's length;
    - |M|^2 is summed in float32 per block of 64 pixels, added in double, with DC in double;
    - one float32 pass forms 27 sums on r = m - x, where m = M/|M| and x = X/|X| are the unit-norm model and
      observation, normalised by float32 scale factors;
    - in double, the sums are corrected for the exact ratio of those scales (r = (r_s - (alpha - beta) m)/beta),
      the half plane is doubled and the DC residual added;
    - `finalize_cc_residual_terms` forms 1 - cc = |r|^2/2, the gradient (Re<r, J> - (1 - cc) Re<m, J>)/|M| and the
      tangential Gauss-Newton matrix, with the double kernel's curvature scale.

    `pose_normal_terms` sends cc slots there at `CART_POSE_BLOCK` and zeroes a requested shell residual. The double
    kernel stays as the testers' reference.
  - The vectoriser (`keep/p2/vec_residual`; the build's flags plus `-fopt-info-vec-optimized`, compiled in scratch):
    both new loops, `cc_model_power_pass` and `cc_pose_pass`, vectorise with 32-byte vectors, as does the
    preparation loop. Both passes are inlined into the kernel.
  - `unit_cart_align3D`, all assertions unchanged: 1,569 of 1,569 with the kernel dispatched
    (`keep/p2/residual_judged_unit_cart_align3D.log`, and after the comment edits
    `keep/p2/residual_final_unit_cart_align3D.log`). The fast gate passes 15 of 15 (`logs/fast_gate_p2_final.log`).
  - Decision 4 on the judged seeds at block 64, against the frozen tolerances (entry above):

    | seed | objective (5.12e-8) | step at the truth (1e-7) | step away (1e-7) | Gauss-Newton (1.73e-7) |
    |---|---|---|---|---|
    | 20261130 | 2.26e-8 | 4.17e-8 | 6.68e-8 | 5.37e-8 |
    | 20261131 | 1.72e-8 | 2.34e-8 | 3.87e-8 | 7.49e-8 |

  - Naive against residual (ruling R7). Noise-free particles come from `keep/p2/diag/p2diag.log` (naive) and
    `keep/p2/cal/residual_v2_dev_unit_cart_align3D.log` (residual), with the diagnostic patch
    `keep/patches/p2_diag.patch`:

    | measure | double kernel (base) | naive float32 | residual float32 |
    |---|---|---|---|
    | 1 - cc where noise-free data equal the model (assertion: below 1e-10) | about 1e-15 | -4.4e-8, -2.6e-8 | 6.9e-16, 2.8e-15 |
    | centred-difference gradient check, worst relative error of cc (tolerance 3e-2) | passes | 0.63 | 5.4e-3 |
    | Gauss-Newton oracle, pose and shift blocks (tolerance 2e-3) | 4.6e-5, 4.9e-6 | 6.4e-2, 1.5e-2 | 4.7e-5, 8.4e-6 |
    | `unit_cart_align3D` with the kernel dispatched | passes | 8 failures | passes |
    | objective-comparison resolution at the truth, noise-free | - | about 2e-4 rad | about 5e-8 rad |
    | the same on the tester's noisy particles (judged seeds) | - | 2.7e-4 rad | 2.5e-4 rad |
    | Gauss-Newton step at the truth pose, judged seeds (largest) | - | 1.6e-8 | 4.2e-8 |
    | LM steps rejected per solve, capture regime, seeds 0-2 | 0 | 0.0061, 0.0049, 0.0070 | 0, 0, 0 |
    | passes per solve, capture regime, seeds 0-2 | 7.3007, 7.3073, 7.3014 | 7.3063, 7.3121, 7.3080 | 7.3007, 7.3073, 7.3014 |

    The noise-free resolutions are sqrt(2 dobj/H_aa) with H_aa of about 2.4. The residual form removes the
    objective's absolute error near a clean optimum, where 1 - cc is small. On noisy particles |r|^2 = 2(1 - cc) is
    not small, and both forms carry about the same relative float32 error in the objective.
  - Decision 7 on the frozen install `keep/frozen/p2_residual`:
    - `lib_cart_align3D` passes 52 of 52 (`keep/bench/p2r_lib_cart_align3D_report.txt`).
    - `cont_refine3D_1jxy` passes every row, its `metrics.tsv` equal to the base's: stage b's median rotation error
      is 0.2290 degrees (`keep/bench/p2r_cont_refine3D_1jxy_metrics.tsv`).
    - `cont_refine3D_bench objfun=cc`, seeds 0 to 2 at 24 threads (`keep/bench/p2r_cc_s*`): every solve commits
      and every particle ends in the basin. Passes per solve and pixel-evaluations equal the base's on every seed,
      in both regimes, so they sit inside the base's range. No LM step is rejected, as on the base, and the median
      errors are the base's to six digits. LM iterations per solve move in the fourth decimal (local 4.6566, 4.6542,
      4.6552 against 4.6568, 4.6540, 4.6556).
    - Met.
  - Euclid byte identity on `keep/frozen/p2_residual`: at one pinned thread with 500 particles, every file of the
    Euclidean benchmark equals Phase 0's (`keep/bench/p2r_ident_eu_pin.txt`).
  - Decision 6, reported (not gated). The frozen base `keep/build_base` against `keep/frozen/p2_residual`,
    `objfun=cc`, rounds A1 B A2 interleaved (`keep/tools/time_p2r_all.sh`, `time_p2.py`; tables
    `keep/bench/p2r_time_team_table.txt` and `p2r_time_pin_table.txt`). The search's thread-ns per
    pixel-evaluation, medians, with the naive kernel's figures from the first part of this phase beside them:

    | setting | regime | base A1 / A2 | residual kernel | change | A-A spread | naive kernel |
    |---|---|---|---|---|---|---|
    | 24 threads, 10,000 particles, 6 rounds | local | 76.06 / 76.60 | 65.89 | -13.8 % | 0.7 % | -17.2 % |
    | 24 threads, 10,000 particles, 6 rounds | capture | 54.47 / 54.52 | 44.11 | -19.1 % | 0.1 % | -19.8 % |
    | 1 thread on CPU 0, 500 particles, 3 rounds | local | 48.43 / 48.39 | 39.39 | -18.6 % | 0.1 % | -20.4 % |
    | 1 thread on CPU 0, 500 particles, 3 rounds | capture | 40.34 / 40.29 | 31.24 | -22.5 % | 0.1 % | -24.1 % |

    - Work: the residual kernel's passes per solve and pixel-evaluations equal the base's in every round, with no
      LM step rejected.
    - Cost against the naive kernel: the norm pass and the stored band cost about 3 points in the local regime;
      the rest of the gain is the float32 pass.
    - Load: the load printed beside each run is the run's own. Two foreign processes each showed in one
      30-second sample (`du` at 10:10, a Python 3.6 process at 10:30; `logs/p2r_time_loadwatch.log`). The foreign
      load stayed below 2, so nothing was retaken (launch ruling R1).
  - Decisions taken under delegation:
    - **The normalisation in double.** The first residual version normalised inside the float32 pass; its
      development calibration showed the step error at the perturbed poses at 1.22e-7, and the mechanism is in the
      entry above. Decision 3 keeps the normalisation double, so the pass's sums are corrected in double, at the
      cost of one more sum. The final calibration used seeds not seen before.
    - **The step tolerance capped at its ceiling**, as in Phase 1 (one calibration seed of 20 at 1.078e-7).
    - **Decision 1's arrays** are allocatable locals of each call, as the plan said; their reuse across calls is not
      tried.
    - **The kernel's three private routines.** `cc_model_power_pass` is the norm pass, `cc_pose_pass` the residual
      pass, and `finalize_cc_residual_terms` the finaliser beside `finalize_cc_normal_terms`, which the double kernel
      still uses.
    - **A comment in `simple_cartesian_fourier.f90`**, which named the cc route as the point gather's user; a
      file-table row was added before the edit.
    - **Comment-only edits after the frozen judged install** (`keep/frozen/p2_final` holds the final tree; the
      test numbers are unchanged).
  - Phase 2's exit: decision 7 met; decision 6 recorded; Euclid byte-identical; and under ruling R7,
    `unit_cart_align3D` with every assertion unchanged and decision 4 recalibrated and met.
- **2026-11-30, Phase 3 on the Dell (documents and report): DONE.**

  Files changed in this phase:
  - `doc/policies/3D/refine3D_policy.md`: the continuous kernel's precision paragraph now covers both objectives in
    float32 and the cc pass in residual form, with its agreement and cost, and warns against forming 1 - cc from
    float32 sums.
  - `doc/implementation_notes/README.md`: the row, linked to the report.
  - This note: the status line and this entry.
  - `doc/implementation_notes/planned/cont_cc_residual_kernel_report.md`: the report, new.

  Exit items:
  - The policy paragraph is written.
  - The skill lines are proposed in the report: `simple-main-cftc`, and a Vectorisation line for
    `simple-modern-fortran`. The interp skill's point-form wording stays accurate, since the point gather still serves
    `predict`, the shift kernel, the sigma contribution, `gather_ref`, the double reference and the DC pixel. No skill
    was edited.
  - The report was fact-checked against Progress, the journals and the logs by an independent read, and its
    corrections were applied: a maximum no longer compared with a median, the two brief foreign processes of the
    timing named, the naive kernel's step at the truth given over twenty seeds, the loser's artefacts, the
    vectoriser evidence, and the Euclidean identity in the Mac commands.
  - The README row is written.
  - The report holds everything Phase 3 asks of it: the section "For mlx-fortran" (both forms' numbers, the routine,
    the base commit, the step errors at the truth pose), the cost table with empty Apple-silicon columns beside the
    commands, `git status --porcelain`, and a commit message. Its first paragraph says that nothing is ready to
    commit before the Mac read.

  The fast gate passes 15 of 15 on the final tree, whose source equals the frozen `keep/frozen/p2_final`
  (`/home/elmlundho/agent_runs/cc_resid/scratch/logs/fast_gate_p3.log`). No job of the run is left running.
  `scratch/keep/` holds what the report points to: the base build `build_base`, the frozen installs, the benchmark
  runs and their tables, the patches (`negctl.patch`, `naive_cc.patch`, the calibration and diagnostic patches), the
  logs and the scripts in `tools/`.
- **2026-12-01, ruling R8 (Hans, on `unit_cart_align3D` failing in the Debug build: "Calibrate Debug tolerances").**
  The Mac's Debug build (`-O0`, the gate `./compile_debug.sh` runs) failed three assertions on the judged seeds.
  The cc step at the perturbed poses was 1.56e-7 and 1.27e-7, and the scale-invariance step and Gauss-Newton matrix
  were 1.07e-7 and 2.20e-7. A Release build of the same commit on the same Mac passed with 8.5e-8, 6.6e-8, 6.1e-8 and
  1.51e-7. At `-O0` the `!$omp simd` reductions sum serially and nothing is contracted to FMA, so the float32 partials
  round differently. Decision 4's tolerances remain the tolerances of the `-O3` build. A build without `-O3` takes
  its own tolerances, written here before the calibration runs:
  - The kernel is unchanged; this is a tester-only change.
  - The seeds are 20266001 to 20266020, never run before. The calibration runs in a scratch Debug build of
    `2edcf3de0`, with both cc tests looping over those seeds and their assertions ignored.
  - Each tolerance is twice the largest error at block 64 over the 20 seeds. Scale invariance uses the largest error
    of both tests.
  - Decision 4's ceilings do not cap these tolerances: the ruling accepts a step above 1e-7 in an unoptimised build.
  - The judged seeds stay 20261130 and 20261131. Their Debug values above were seen before this calibration, but
    they do not enter it.
- **2026-12-01, ruling R8 applied: the Debug calibration and its verdict. DONE.** Mac, gfortran 16, a scratch Debug
  build of `2edcf3de0` with the calibration patch. Only the 33 tolerance assertions failed in the run. Largest
  errors at block 64 over seeds 20266001 to 20266020, with medians in brackets:

  | test | objective | step at the truth | step at the perturbed poses | Gauss-Newton |
  |---|---|---|---|---|
  | `test_cc_kernel_single_precision` | 5.71e-8 (3.6e-8) | 1.322e-7 (7.7e-8) | 1.267e-7 (9.6e-8) | 1.793e-7 (1.39e-7) |
  | `test_cc_kernel_scale_invariance` | 1.03e-8 (6.4e-9) | 1.280e-7 (1.00e-7), all poses | | 2.668e-7 (2.11e-7) |

  **Frozen tolerances without `-O3`:** objective 1.142e-7, gradient step 2.644e-7, Gauss-Newton matrix 5.336e-7 of
  its diagonal. Each is twice the largest error over both tests.

  The tester takes `SPK_CC_TOLS` from `compiler_options()`: decision 4's set when the options hold `-O3`, R8's set
  otherwise. On the judged seeds:
  - Debug (`build/`, 1,407 of 1,407 in `unit_cart_align3D`): step away 1.56e-7 and 1.27e-7; Gauss-Newton 1.60e-7
    and 1.25e-7; scale invariance 1.07e-7 and 2.20e-7.
  - Release (scratch build, same 1,407): unchanged from the start of this entry, with decision 4's tolerances.

  Linux Debug (`-fcheck=all`) has not been run against R8's set. A miss there would mean recalibrating on that
  platform, not widening these tolerances by hand.
- **2026-12-01, R8 on the Dell's Debug build, and the assertion it left out.** Hans's Linux Debug run of `454cdef5e`
  held R8's set on the judged seeds:
  - step away: 1.452e-7 and 1.240e-7;
  - Gauss-Newton: 2.068e-7;
  - scale invariance: step 6.565e-8, Gauss-Newton 2.175e-7.

  It failed one assertion R8 had not reached. `test_sp_kernels_oracle_step` held the cc step against the double
  oracle to decision 4's fixed 1e-7. That assertion is the same step measure, so in a build without `-O3` it falls
  under R8. Its value was 1.126e-7 away from the truth (6.06e-8 at the truth), inside R8's 2.644e-7 and below the
  Mac's calibrated step errors of up to 1.32e-7.

  The test's cc ceiling is now `SPK_CC_TOLS(2)`: 1e-7 with `-O3`, as before, and R8's step tolerance without it.
  Euclid keeps 1e-7. No tolerance is recalibrated or widened. On the Mac (Debug, `build/`), `unit_cart_align3D`
  passes 1,407 of 1,407, with the cc oracle step at 3.84e-8 and 8.10e-8, and the fast gate passes 15 of 15.
  Not yet rerun on the Dell.
