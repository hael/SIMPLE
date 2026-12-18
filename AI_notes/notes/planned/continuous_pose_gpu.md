# Continuous pose refinement on the GPU

**Status, 2026-12-11.** The host LM engine is in SIMPLE `ba607ffdd`, the five-coordinate polar change in `c846a19e9`, and the Cartesian seed rule in `285282d7d`. The fused toy is in mlx-fortran `a26c526`. Production Cartesian device selection is pending. The source baselines are SIMPLE `f4976e714d0cede6f5fb29319fe0cc714d1e0303` and mlx-fortran `55f27a07b08441ecaf04fe32bc80c1b004ba4e31`. Reproduce the historical measurements with those sources. Record the candidate diff and build options for each subsequent phase.

## Decisions and acceptance criteria

1. Keep one host LM implementation for the five-coordinate search. The numerical device port belongs to the Cartesian calculator. The matcher owns the batch and the project update. With `mlx=no`, the calculator uses the packed CPU reference and performs zero GPU probes, allocations and transfers. Both backends use the same seed decision for CC and Euclidean loss.
2. At a valid transaction seed with normalized loss from zero through `(2 × epsilon(float32))² = 5.684341886080802e-14`, retain its pose and measured loss, record no improvement and issue zero trials. CC is half the squared distance between unit-normalized Fourier vectors. Euclidean loss is squared whitened residual divided by whitened particle power. Two float32 rounding units in normalized amplitude set the scale. The transaction's prior is zero at its seed. The generic LM and relative stopping rules are unchanged. The first production device route will use the packed CPU seed terms for both the floor decision and initial LM model, including at the threshold. Count that evaluation in its timing. **Revision after the first holdout:** the CC-only guard passed the original 144 cases. In a further 144 cases, both CC routes agreed, but one planted unit-gain Euclidean seed had losses of 3.15e-14 and 5.66e-14 with different commit decisions. Extend the same threshold to both normalized transaction losses. Freeze that rule before replaying seeds 1–6 and checking fresh seeds 7–12. Require exact transaction-status agreement on both sets.
3. For the first production Euclidean route, recompute shell powers **on the CPU at the returned pose**, including a retained seed. Only this vector may feed `sigma_from_shell_residual`. Compare it byte for byte with a fresh packed-host evaluation at that same pose for every shell on the one-thread fixture. The measured graph error of 0.00134 of whitened particle power is unacceptable for this handoff. Qualifying a device shell implementation requires a separate precision decision before it can replace this reference path. Include the cost of the host pass in timings.
4. The constant and offset checks exercise exactly representable impulse transforms. Use exact equality for those analytic coefficient patterns. If reference preparation changes FFT, verify that it still generates the exact patterns or supply those coefficients directly to the gather test. Use the existing tolerance-based oracle checks for general maps. SIMPLE's Cartesian route also uses a quadratic B-spline gather. It packs the Hermitian half and preweights the reference by the KB-to-spline envelope ratio to match the KB response on grid. An expanded toy bank exercises different storage, interpolation rounding and FFT preparation.
5. Freeze the numerical gates before implementing the device port. Run the existing independent calculator objective, gradient, curvature and LM-ratio tests with their checked-in limits on both backends. Require byte-identical one-thread `mlx=no` outputs against the CPU control built with decision 2. For the switchable route require zero status disagreements on the decision fixtures and exactly zero out-of-bounds or invalid-slot commits. Preserve all frozen toy tolerances, including the graph matrix and scale.
6. Toy pass timings cover the solver window. For production compare paired whole iterations (reference preparation, slot upload, host residual pass, synchronization and teardown included). Before measuring a candidate, collect two CPU repeats per fixed seed on beta-galactosidase and streptavidin and record their FSC crossings, half-map comparisons, pose differences, wall times and memory. Freeze quality bounds from the CPU repeat spread and the existing workflow gates in this note before running the device arm. Promotion requires a smaller median whole-iteration wall on **both** data sets with all quality gates passing. This is the proposed keep rule. Metal and CUDA qualify independently.
7. For the next device implementation, apply the existing Cartesian recovery limits (8e-4 radians and 2e-3 pixels) as maximum **paired endpoint** differences on the 576 stress cases as well. This extends an existing physical tolerance to a new comparison. Freeze it before changing the evaluator. The current toy exceeds both limits on the high-gain cases. Track the first divergent trial, damping step and bound decision on those cases before scheduling a production batch.

## Solver and ownership

Use LM for the five-parameter Cartesian pose search and continuous polar view refinement. Both can evaluate the objective, gradient and Gauss–Newton matrix for many trial poses together. Each particle keeps its own bounds, damping, convergence status and accepted pose. L-BFGS-B can also request batched evaluations, but its line searches require a varying number of gradient evaluations. In the planted multi-state comparison LM used about 16 sections per solve, versus 53–54 for L-BFGS-B, with the same labels and essentially the same median pose errors. The two- and three-coordinate polar searches have different costs and recovery behavior. [Measurements](multistate_continuous_view.md)

The optimizer owns step control on the host. The Cartesian calculator owns reference layout, particle slots and numerical evaluation. The strategy owns batch scheduling and the project update. A device evaluator must observe the class port, factory and traffic/budget accounting used by the other MLX classes. The process's primary thread submits device work. [MLX policy](../../policies/mlx_backend_policy.md)

## Review chunks on the M2 Ultra

1. **Shared LM engine.** One caller-owned `lm_state` per solve. `begin` takes seed terms. `advance` returns a trial, a refresh after a callback changes the objective, or completion. A caller can poll an outstanding request and supply independent evaluations in any order. The existing blocking `lm_solve` entry point drives the same state machine. Analytic tests exercise interleaved lanes, unequal iteration limits, repeated polling and a restarted lane with an invalid seed. The existing callback, rejection, prior, bound and pose-rollback tests still run through the blocking interface.
2. **Polar view solver.** `cont_view=no|lm` across the CLI, UI, search constructor and tests. The five-coordinate constructor registers one curvature callback. Existing commands requesting `lbfgsb` fail at parameter validation. The planted comparison at `f4976e714` remains available for replay.
3. **Fused Cartesian toy.** For the M2 experiment, subtract the central complex Fourier coefficient from each of the 27 stencil taps. Accumulate the weighted value and its three derivatives, then add the coefficient back to the value. Apply this to both the model-power and derivative passes of the fused pose evaluator. The SIMPLE CPU gather already uses this identity. mlx-fortran commit `a26c526` applies the change to `55f27a0`. Its graph and polar-cut counterparts are separate kernels.

## Numerical evidence

The independent constant-reference control uses a real-space impulse at the FFT origin. Every Fourier coefficient equals the same real number. With a matching observation and zero shift, the exact residual, rotation gradient and rotation curvature are all zero. The check has 64 samples, box 16, a 60-degree rotation about (1,1,1), and asserts that the fused GPU kernel actually ran.

| Constant | Original Metal residual power | Original maximum rotational diagonal | Centered Metal residual power and rotation curvature |
| ---: | ---: | ---: | ---: |
| 1 | 7.1765e-13 | 1.8808e-11 | 0 |
| 8192 | 4.8161e-5 | 1.2622e-3 | 0 |

Values are raw sums before objective normalization. SIMPLE's packed gather returned exactly zero derivative on both fixtures. A half-period displaced impulse gives an alternating-sign Fourier reference. Adding a constant of 8192 changed the original toy's rotation curvature partials by up to 0.598 at a peak of 7,364. The centered evaluator preserved every rotation curvature partial bit for bit. The new controls failed five assertions on the original fused kernel. All 7,194 assertions passed on the patched M2 run. The patch also includes CUDA source, which still requires a device run.

A scratch adapter drove SIMPLE’s `cartft_pose_opt%refine_pose` transaction twice. In the first run SIMPLE evaluated the pose terms from its packed Fourier references. In the second run the centered Metal evaluator supplied those terms. Both used the production host LM and commit logic. Three fixture seeds, both objectives and both halves provided 72 paired transactions with a noiseless observation and 72 with an astigmatic CTF and deterministic noise. The noisy Euclidean arm also used a shift prior. All 72 noisy cases agreed on the transaction status. Four noiseless CC seeds committed a minute improvement on the CPU and retained the seed on Metal. The initial CC losses of those cases ranged from 5e-15 to 1.4e-14. Across all 144 cases the maximum difference in the returned pose was 1.9e-5 degrees and 3.5e-6 pixels.

The adapter used the toy’s existing MLX graph for Euclidean shell residuals. At the returned pose the largest absolute difference in any shell was 0.00134 times the slot’s total whitened power. A separate trial centered the graph gather as well. This reduced that maximum to 0.00098, but the graph exceeded two frozen tolerances for the Euclidean matrix and scale. The review patch therefore covers only the fused pose evaluator. The production port needs a consistent shell residual at the accepted pose before it can feed a subsequent sigma2 update.

The revised adapter exercised 12 seeds, 576 paired transactions, of which 288 used held-out seeds 7–12. Independent seed evaluations straddled the frozen threshold in four noiseless Euclidean cases. Using the common packed seed and Metal trial terms gave identical transaction status in all 576 cases. The largest endpoint difference was **0.6012° and 0.03413 px** on seed 9, a displaced Euclidean pose at observation gain 40. Both solves hit a bound twice. The CPU accepted eight steps in twelve iterations and Metal seven in ten. Seed 11 produced a second difference of 0.403° at the same gain. These cases remain required replay fixtures for the calculator port. The Euclidean graph residual at a returned pose still differed by as much as 0.00135 times particle power. Route qualification requires the packed host residual at that pose.

At box 160, the toy refined 320 particles with four host threads. The initial three timed passes gave 39.3 / 39.0 ms before / after centering for Euclidean loss and 26.3 / 27.7 ms for CC. The repeat used eight alternating before/after pairs per objective, each in a new process with one warm-up and nine timed passes. Reference preparation was measured separately. Both variants committed all 320 poses with 925 Euclidean or 986 CC evaluations per pass.

| Objective | Original median pass | Centered median pass | Median paired slowdown (range) | Median setup, original / centered |
| --- | ---: | ---: | ---: | ---: |
| CC | 23.55 ms | 24.90 ms | 5.10% (2.05–8.58%) | 114.65 / 114.00 ms |
| Euclidean | 35.35 ms | 37.10 ms | 4.96% (3.10–6.88%) | 114.40 / 114.55 ms |

The columns give medians across process medians; the slowdown uses the eight within-pair ratios. Centering cost time in every pair. Its benefit in this toy is the vanishing derivative of a constant reference. Whole-iteration performance remains to be measured.

The SIMPLE macOS Release build with MLX enabled passed all 15 fast suites and 198 required-device assertions. In a one-thread 48-particle Cartesian replay, Euclidean and CC each reproduced the pristine `f4976e714` build’s exported particle fields, map voxels (combined and both halves), FSC bytes and reported metrics. Two repeats with the previously installed `287e7e09` executable gave the same results. The comparison covers one seeded iteration. `lib_cart_align3D`, the shared/distributed `multistate_assignment` workflow and the polar matching `fills` comparison passed.

On pristine `f4976e714`, the full `cont_refine3D_1jxy` workflow failed ten assertions in the two positive nonuniform handoffs. Both producers recorded a direct spherical FSC. The local consumer requested `nu` and correctly took the base-half fallback. The positive fixture now requests the producer’s automask and direct FSC explicitly. Both mask modes staged all four derived files with their original digests in `suite=nu_handoff`; the production provenance check is intact.

On the M2 Ultra, the final host changes passed the complete 1JXY workflow and all 52 Cartesian alignment library assertions. For both objectives the final one-thread replay matched two pristine runs on the 48 exported particle records, three map voxel arrays, FSC and metrics. The Euclidean sigma2 spectral payload also matched byte for byte. Only its eight-byte particle-layout digest depends on the run directory, including between pristine repeats.

The Release builds with MLX enabled and with `--exclude-mlx` each passed all 15 fast suites in 19.36 s and 18.88 s respectively with the repository’s normal parallelism. The pristine CPU-only Debug build with bounds checks also passed all 15 suites. Its serial run took 224.68 s and triggered the 60 s budget warning. The required-device suite passed 198 assertions. In the two-state PCG phantom, `mlx=auto` selected Metal for both halves and both solve stages. The largest relative L2 map error across ten products was 1.8964e-6 against the frozen limit of 6e-6. In the CPU-only build the automatic route selected the CPU and reproduced every map exactly. The CPU-only `lib_reconstruction`, `rec3D_solve` and `rec3D_frac_update` entries all passed. The first library run lacked Ghostscript for its cFAR PNG checks. The rerun used a temporary Ghostscript installation.

### First divergent LM step at gain 40

On the M2 Ultra, SIMPLE `b706cd601` supplied the host LM and packed CPU calculator. The fused mlx-fortran toy at `f0c2ac2` supplied the Metal terms. Both runs used the same packed seed, odd half, slot 4, unit CTF and noiseless Euclidean observation. Iteration 1 is the first trial after the seed.

| Seed / entry | First different decision | CPU | Metal |
| --- | --- | --- | --- |
| 9 / 12 | Iteration 10, accepted-step relative reduction (stop below 3e-5) | 3.0085824e-5, accept and continue | 2.9915713e-5, accept and stop |
| 11 / 8 | Iteration 7, actual / predicted reduction (accept at 0.25 or above) | 0.2511713, accept and stop | 0.2496882, reject and increase damping |

On seed 9 the first trial pose was identical. Its normalized loss differed by 3.93e-8, and the next trial poses differed by 4.28e-6° and 1.78e-7 px. Both lanes capped iterations 1 and 2 and made the same acceptance and damping decisions through iteration 9. At iteration 10 both steps were uncapped, damping was 0.256, and both acceptance ratios passed (CPU 0.257589, Metal 0.256130). The CPU then rejected trial 11 and accepted trial 12, reproducing the 0.6012° and 0.03413 px endpoint gap.

Evaluating both losses at the **same** accepted and trial poses reproduced the split. On seed 9, Metal minus CPU loss was −1.326e-7 at the accepted pose and +2.914e-8 at the trial. Exchanging the loss and derivative sources in full solves confirmed that the decision followed the loss source in all four combinations on both seeds.

### Seed 9 loss at fixed poses

Reference preparation produced the first numerical difference. At gain 40, 4,057 of the 32³ weighted input voxels differed before the FFT, after aligning the origins. The prepared Fourier banks differed by 3.58e-7 in relative L2. Even with the CPU bank supplied exactly, 77 of 88 interpolated values differed at accepted pose 9 and 75 at trial 10.

The final summation alone reproduced the iteration-10 stop split. The probe supplied Metal successively with the CPU weighted volume, Fourier bank, interpolated values and per-pixel squared residuals. All four substitutions reproduced Metal’s original scalar loss exactly at the seed and trials 1, 9 and 10. In the last arm, all 88 summands, their multiplicities and the particle-power denominator agreed exactly. A separate control zeroed the summands and returned zero loss.

| Iteration-10 relative reduction at the saved poses | CPU | Metal |
| --- | ---: | ---: |
| Each backend’s native sum | 3.0085824e-5 | 2.9915713e-5 |
| Accurate host sum of each backend’s native float32 pixel powers | 3.0004062e-5 | 3.0025508e-5 |

With accurate summation both reductions clear the fixed 3e-5 continuation threshold. This checks a single decision at fixed poses. All 20 stage comparisons reproduced byte for byte on the M2 Ultra.

### Packed CPU loss with batched Metal derivatives

**Keep Euclidean Cartesian pose refinement on the CPU for this workload.** On the M2 Ultra the mixed route took longer in all six alternating process pairs. The paired median slowdown was 31.7% (range 26.5–33.9%). Defer the Euclidean calculator port until a different implementation beats the packed CPU in this same inclusive window. [Review patch for the loss-only pass](continuous_pose_packed_loss.patch)

The prototype uses the packed calculator's coordinates, phase and whitening, gathers only the interpolated value, and sums float32 residual powers in the original 64-pixel blocks. At the four saved seed-9 poses it reproduced the recorded CPU loss bits. Including the DC shell also reproduced the full packed loss and all shell bytes. With the original LM thresholds, the 576-transaction replay reproduced the previous full-CPU-loss control, including the gain-40 cases and the noisy shift-prior cases. The 288 Euclidean transactions exercised the prototype. The other 288 exercised the existing CC control.

| Median time per 320 particles | Packed CPU | CPU loss + Metal derivatives |
| --- | ---: | ---: |
| Calculator and reference setup, both halves | 591 ms | 730 ms |
| Particle staging, two batches | 8 ms | 12 ms |
| Seed and LM solve | 168 ms including shell handoff | 211 ms |
| Returned-pose CPU pass and sigma2 handoff | Included above | 55 ms |
| **Total, including teardown** | **767 ms** | **1,008 ms** |

SIMPLE `cbc2aa800` and mlx-fortran `f0c2ac2` used four host threads, box 160 padded to 320, shells 2–62, two batches of 160 distinct noisy particles, unit CTF and unit shell variance. Each arm started in a fresh process with the same seeded toy inputs in host memory. Fixture generation and diagnostic file I/O were outside the clock. The packed CPU ran its production optimizer and reused the accepted or retained shell vector. The mixed route prepared both reference representations, used a full packed CPU seed, and overlapped batched fused Metal gradient and curvature evaluations with CPU scalar losses. The primary thread joined the remaining CPU work after readback. Both arms passed each returned shell vector to `sigma_from_shell_residual`.

The stock CPU executable independently reproduced the loss bits at all 623 mixed trial evaluations and all 320 returned poses, including every returned shell byte. Both arms accepted the same 319 particles and retained the seed for the remaining particle. Maximum paired endpoint differences were 8.91e-8 radians and 9.70e-7 pixels. These timings cover the synthetic Euclidean pose stage. Real-data iteration timing and CUDA qualification remain open.

## Production phases and exits

| Phase | Change and owner | Exit |
| --- | --- | --- |
| 0. Freeze controls | Measure the pinned CPU source. Archive toolchain, keys, ordered particles, seeds, map payloads, FSC, shell contributions and outcomes. Also freeze the CPU control containing decision 2 for comparisons after the intentional floor change. | Release and bounds-checked builds pass their fast gate. Two fixed-seed one-thread CPU runs per objective agree byte for byte on exported particle fields, combined and half-map voxels, FSC and sigma2 spectral data. In the sigma2 v2 header only the path-dependent particle-layout digest may differ across directories. Record full bounds and timing inputs before the corresponding candidate run. |
| 1. Host contract | Share the LM step control, narrow the five-coordinate polar interface and apply the normalized-loss rule at the Cartesian transaction seed. | Optimizer and Cartesian library tests, shared/distributed polar assignment, the 1JXY workflow and the 48-particle replay pass. At both matched objectives the seed loss and pose are retained after exactly one evaluation. Check decision 2 against all captured and held-out cases. |
| 2. Calculator port | Put reference and particle setup, the device implementation, budget check and traffic counters behind a Cartesian class port. Prepare each state and half once. Test both objectives, odd tiles, Hermitian wrapping and Nyquist, DC, both halves and invalid slots against the packed calculator and its independent double-precision oracle. | The device identifies its backend. All existing objective, derivative, curvature and acceptance-ratio limits in `simple_cartft_calc_tester` pass. Measure bytes of resident references, host copies, peak tile and transfers. Verify preflight refusal and absence of device work with `mlx=no`. |
| 3. Matcher integration | The primary thread submits active lanes from the matcher. The host optimizer owns bounds, priors, damping and rollback. The calculator supplies the host seed and the final Euclidean shell evaluation. The strategy commits the pose, then consumes its sigma2 contribution. | Recover the planted poses within the existing 8e-4 radian and 2e-3 pixel library limits. Exercise active/fixed shifts, invalid slots, seed retention, nonuniform batch completion, shift and rotation priors and both halves. Check status, retained pose, correct final-shell bytes and half assignment. Pass the existing shared and distributed 1JXY gates, the required-device suite and CPU-off build. |
| 4. Whole-iteration qualification | Run the same fixed inputs, threads and ten paired seeds on each real data set. Alternate CPU and device order. Time from reference preparation through the last particle commit and sigma2 handoff. | Apply the matched-table plan's ten-seed FSC rule to each crossing (0.143 and 0.5). The device median must lie within the CPU range and at most one seed may fall outside that range widened by one sampled Fourier shell. For each half, freeze the minimum same-frame correlation between distinct seeds of the CPU baseline, using the same mask, grid and band. Each device half must correlate at least that well with its same-seed CPU half. Record the paired median rotation and shift differences and each stage's time. Decision 6 must pass on both data sets. The maintainer reviews maps and default selection. Repeat the numerical and transaction gates on CUDA before qualifying that backend. |

### File table

Paths below are relative to SIMPLE except for the expressly named toy. The existing matcher owns the batch and the existing calculator owns the bank for the lifetime of the stage.

| File | Purpose | Phase |
| --- | --- | --- |
| `src/utils/math/simple_lm_solver.f90` | Per-lane host requests | 1 |
| `src/main/opt/simple_opt_tester.f90` | Independent solver tests | 1 |
| `src/defs/simple_defs_cartft.f90` | Absolute transaction seed floor | 1 |
| `src/main/cftc/simple_cartft_pose_opt.f90` | Seed decision, staged pose and rollback | 1, 3 |
| `src/main/cftc/simple_cartft_pose_opt_system.f90` | Pose and prior callbacks | 3 |
| `src/main/cftc/simple_cartft_pose_opt_tester.f90` | Transaction checks | 1, 3 |
| `src/main/pftc/simple_pftc_shsrch_grad.f90` | Five-coordinate polar solver selection (completed interface change, including parser/UI and callers) | 1 |
| `src/main/cftc/simple_cartft_calc.f90` | Reference and slot lifecycle; packed CPU seed and returned-pose shell powers | 2, 3 |
| `src/main/cftc/simple_cartft_calc_tester.f90` | Device terms against the existing double and independent oracles | 2, 3 |
| `src/main/cftc/simple_cartft_device.f90` | Proposed class port | 2 |
| `src/main/cftc/simple_cartft_device_factory.f90` | Proposed route selection and refusal | 2 |
| `src/main/cftc/mlx/` | Proposed backend implementation in the class-owned device directory | 2 |
| `src/main/strategies/search/simple_strategy3D_cont.f90` | Commit each returned pose and pass its shell vector to the existing sigma owner | 3 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90` | Collect active particles and schedule the primary thread's device work | 3 |
| `src/main/commanders/test/simple_commanders_test_highlevel_cont.f90` | Planted pose, NU handoff, shared/distributed and production replay | 0, 1, 3, 4 |
| `src/main/strategies/search/simple_strategy3D_cont_tester.f90` | Candidate/commit and sigma handoff | 3 |
| `src/main/strategies/search/simple_strategy3D_cont_1jyx_tester.f90` | Planted recovery | 3 |
| mlx-fortran `src/test/toys/cartft/mlxf_toy_cartft_workspace_fused.f90` and `mlxf_toy_cartft_calc_tester.f90` beside it | Fused centering change and analytic controls | 1, 2 |
| This note, the implementation index and the applicable refine3D / MLX policy | Record evidence, gates, route and rollout status | 0–4 |

### Stop conditions

Keep production Cartesian device selection disabled until phases 2 and 3 pass. Stop promotion if a comparison requires relaxing a frozen test, a backend silently falls back in a required-device arm, a half or rollback disagrees, a shell check fails, or peak memory exceeds the device budget. If an architectural change requires another file owner, record that change before editing. A missing data set or backend leaves the corresponding qualification open. Report failed experiments alongside the passing arm. The CPU-off fast gate, required-device assertions on the backend being qualified, retained-pose shell check and real-data quality checks are mandatory for promotion.

## Other GPU candidates

Beyond continuous pose refinement, reference-bank projection has a separate toy counterpart for `fproject_polar_batch_opt`. The sparse neighborhood and 2D tables and classic search strategies have their own batch shapes. The windowed in-plane search is a separate candidate with a real-data table-step speedup requirement of 1.30×. Dense polar rows, the joint shift screen and master-side kernel PCG already have SIMPLE device routes. [Polar matching plan](mlx_backend_polar_matching.md) · [Tile pipeline](../completed/mlx_backend_tile_pipeline.md) · [Reference projection](next_release/apple_silicon_gpu_port.md) · [Reconstruction policy](../../policies/mlx_reconstruction_policy.md)
