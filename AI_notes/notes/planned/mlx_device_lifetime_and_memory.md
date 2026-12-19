# MLX device lifetime and memory decisions in SIMPLE

**Planned, 2026-12-19.** Base `e099d925e3c31bc94d00da3c608b7ac60ec041c8`. Supersedes no plan. Implementation and qualification are open.

**Deliver in two increments.** First make each GPU pass restore the library state it acquired. Then make
the resource planner and the devices use the same memory checks. Qualify each increment on the M5 with
Metal and on Blackwell with CUDA. Keep automatic parts and threads enabled for the production comparison.

## 1. Why

The maintainer reports successful `nparts=0 mlx=yes` runs on multiple datasets on both the M5 and Blackwell.
Keep that path as the production control. Six devices currently save and restore the same library setting in
different orders. Separately, three extra assertions run against this base on described nodes failed. Two plans
admitted work the device would refuse, and an iteration admitted 69 GB against 60 GB of current headroom.
The aim is to make a pass safe to reuse and its resource decision trustworthy before more workflows adopt it.

## 2. Contract and ownership

Follow the [MLX backend](../../policies/mlx_backend_policy.md), [reprojection](../../policies/mlx_reprojection_policy.md),
[reconstruction](../../policies/mlx_reconstruction_policy.md), [resources](../../policies/resources_policy.md) and
[layering](../../policies/layering_and_project_ownership_policy.md) policies. Keep the domain ports, factories,
opaque arrays, resident particle flow, project owner, numerical algorithms, update order and random draws.
The strategy owns the step, the domain owns what its allocations require, and resources owns layout selection.

- A successful or recoverably refused step returns the original default device and allocator cache limit.
  A second step in the same process cannot inherit a setting, handle or charge from the first.
- For identical inputs, planning, admission and setup agree on every known memory limit. An accepted plan
  must satisfy the actual device tests for its declared workload. Driver failures and memory taken by other
  processes after admission remain possible. Retain runtime checks and their diagnostics.
- `mlx=no` makes zero MLX calls, including probes and cleanup. An unsupported step stays on the host.
  `mlx=yes` requires the GPU for supported work. Preserve the master's single route for all workers and
  existing pre-commit `auto` fallback. After commitment a failed worker stops the run. No partial CPU replay.

## 3. Proposed decisions, 2026-12-19

1. **One owner per lifetime.** Put a small explicit `gpu_session` with `new` and idempotent `kill` in
   `simple_gpu_device`, the existing general module allowed to call `mlxf`. One owner per matcher pass,
   standalone particle flow, model projection or PCG solve. The probe uses the same save/restore primitive
   for its own temporary selection. Route inspection alone never leaves a session open. No global session,
   reference counter, finalizer dependency or per-batch open. Use the thread allowed by the existing MLX guard.
2. **Control allocator state at the same boundary.** Capture the previous device before selection and the
   previous cap at the first change via `mlx_set_cache_limit(..., previous=...)`. Track acquisition explicitly.
   A previous cap of zero is valid. Subsequent changes follow the budget without replacing the saved value.
   Close after the last borrower releases its arrays and outstanding work completes. Restore cap then device
   exactly once. Preserve the existing buffer-release points and the CUDA compiled-kernel cache independently.
3. **One implementation of each fit test.** Keep byte arithmetic in checked 64-bit device-independent routines
   beside the allocation. Pass plain shape and budget values to them. Both the device and the estimator call
   them. A fit supplies the limiting term, required and available bytes, and effective cache or chunk count
   where relevant. No MLX calls, device allocations or workflow imports in a domain fit routine. Keep
   `gpu_budget` responsible for the share, reserve, work and cache limits.
4. **Keep scheduling policy fixed.** Retain one part per initial lane, equal teams, the existing five-core
   heuristic when `nthr` is absent, and the existing search order. Preserve given layouts. At readmission
   keep the route, part IDs, team and part count fixed. Recompute the limits for each possible active count
   from the original maximum down to one. Zero feasible lanes stops before dispatch with the binding reason.
5. **Count each allocation once.** Carry the master charge beside the workers on unified memory at startup
   and readmission. Use distinct peaks for sequential projection and PCG. Keep live objects and retained cache
   across boundaries until actually released. On discrete cards check each master step against its own
   device budget and each worker against its concurrent share. Account for idle resident contexts when
   measuring headroom. Avoid adding footprints already reflected in the node reading a second time.
6. **Sequence.** Build the lifetime change and the budget change as separately testable increments. Run both
   before extending master residency in [gpu_master_flow](gpu_master_flow.md). If that work has started,
   reconcile the overlap and repin before editing shared owners. Record any launch-base change and repeat
   the baseline for affected cases. The previous [distributed review](review_gpu_distributed_dead_code.md)
   identified the teardown order and already consolidated route opening and several size functions.
7. **Judge route quality separately from the two changes.** Compare CPU and GPU on the same build at
   fixed parts and threads, even when the planner changes nothing. Compare each increment to the base
   on the same backend. A faster solve cannot compensate for a poorer reconstruction. Keep the production
   `nparts=0 mlx=yes` comparison in both increments.

The name `gpu_session`, the run counts and the performance rule below are planning choices. The local
mlx-fortran checkout at `0667bfa16360` provides the previous-cap result. Verify it on both target builds.
The setter has no recoverable status in that checkout. Test recoverable failures around it without claiming
recovery from a library abort.

### Review of Joe's GPU findings, 2026-12-19

Joe's `GPU_findings.md` covers one RTX A6000 on 15–16 December. His starting point was `f42ec4861`
with mlx-fortran `6a12aaec1065`. Sections 11–21 used uncommitted variants. These are his measurements
on beta-galactosidase at `nparts=3 nthr=10`. Establish independent baselines on M5 and Blackwell.

| Report | CPU wall / GPU wall | CPU / GPU iterations | CPU / GPU corrected FSC 0.143 |
| --- | --- | --- | --- |
| §1, original build | 41:42 / 45:25 | 117 / 112 | 4.55 / 5.39 Å |
| §21, experimental build | 39:03 / 29:06 | 112 / 112 | 4.62 / 5.60 Å |

Five of the seven GPU results listed in §21 were coarser than both CPU results. They span several
builds and two layouts. The report gives one seed and identifies it by the stored project value.
At both revisions `adopt_run_seed` reads that value only for `continue=yes`. These data warrant a
paired trial. They cannot establish the spread of one build or attribute a loss to a kernel.
The later [M5 particle-flow report](gpu_particle_flow_report.md) found a better median **direct** FSC
0.143 shell on beta-galactosidase (GPU 83, CPU 81) and a poorer one on FlhB (62 against 64) over
three seeds each. Keep the FlhB question open and the two FSC measures separate.

| Finding | Check against the pinned base and decision |
| --- | --- |
| Rows and screen (§6–19) | Commit `3a1a91f19` replaced the rows, joint screen and tile modules. The old `simple_pftc_rows_sums` took 85.3% of GPU kernel time in the synthetic `polar_matching_bench suite=mlx`, since removed. Profile `eul_prob_fill_flow` and `simple_pftc_match_device_mlx` before considering a library product, data layout or reduction change. CUDA's `simdgroup_multiply_accumulate` still loops over float products. |
| Precision (§9–11, 19) | Joe's library product failed numerical checks with TF32 enabled. Current matching uses custom kernels. `simple_gpu_device` probes library products for reporting. Keep `mlx_seam` rule 7, its direct and renamed import tests and the current backend policy. No `matmul` exemption or process change to `MLX_ENABLE_TF32`. |
| Parts, caps and startup (§2–5, 15, 20) | Larger tiles cut calls but slowed Joe's run. The current matcher checks `work_bytes()` separately from the tile cap and local jobs use resident lanes. Four parts of eight finished sooner overall than three of ten in §20 despite slower dense iterations. Keep scheduling policy and caps unchanged. Measure both iteration and run time. |
| Screen (§13–19) | The library product lost its benchmark gain on uneven real pools. Revisit adjacent reads, a split reduction or one shifted copy per thread only if the current screen dominates a production trace. Retain the memory and numerical checks on both backends. |
| Remaining cost (§21) | The current path can keep observations and insert on the GPU. Measure the fill between device calls and partial reconstruction before assigning either cost to the host. |

## 4. Boundaries

No new key, change of defaults, mixed lanes, scheduler tuning, new CTest process, kernel rewrite, change to
SINGLE or edit to mlx-fortran. Leave explicit CPU/GPU cap precedence and forwarding of arbitrary child
command lines to separate work. Test the planned child layout through the native final here. A reproducible
preparation-compiler failure on an M3 Pro is a separate portability issue. A clean M5 or Blackwell baseline
does not require that patch. Keep the starting revision and dependencies identical within each comparison.

## 5. Implementation and exits

### Phase 0 — freeze the base on both hosts

Run section 6 on the unmodified base first. Keep separate base and candidate builds, installations, input copies
and evidence directories. Record the commit, source diff, library revisions, compiler and flags, backend, OS,
driver, visible card, CPU set, cgroup limits, thread environment, load, free space and `info_machine` output.
Resolve the actual data selections, verify every stack and dry-run each command. Capture two runs per production
case with the same seed. Test the comparison rules on the base against itself and with a changed byte, a
missing worker record and a forced CPU route. For the route comparison below, also reject a mismatched
seed and flag a planted two-shell loss. Freeze all masks, thresholds and exclusions before editing.

**Exit.** Both hosts have a reproducible manifest, usable controls, a measured spread and a working rejection
for each planted fault. Record any pre-existing failures and their scope. The maintainer's successful runs
are context. No phase takes them as a measured baseline.

### Phase 1 — prove the failures in existing suites

Extend `unit_parallel` and `gpu_route` in place. Keep the tests executable with MLX compiled out where the
inputs are synthetic. Use `node%new_described`, the real domain sizing routines and independent expected
limits. The following first three rows reproduce the review probes on unchanged production code.

| Case and origin | Expected result |
| --- | --- |
| Measured synthetic child plan. Use `test_planned_children` with 112 cores, 256 GB host, 2 GB held, 150,000 particles, box 240, 8 GiB discrete card, `mlx=yes`. | Base grants two lanes. PCG needs 13.18 GiB for the padded live set against 7 GiB. Refuse before workers start, even with one lane. |
| Measured synthetic child plan. Same fixture, box and crop 384, full band, 96 GiB discrete card. | Base grants nine lanes. Reject 4,513,324,032 lattice bytes against 4,294,967,296 work bytes. Also test a narrower band that fits when its radius is known. |
| Measured synthetic admission. Extend the unified fixture in `test_admission` with 20 GB master device work beside 4 GB host and 22.5 GB per lane. Reduce headroom to 60 GB. | Base admits two and reports 69.0/92.8 GB. Admit one and report 46.5/60.0 GB. Test recovery to the original ceiling and refusal below one lane. |
| Contract boundaries. Exercise one byte below, exactly at and one byte above the live, single-buffer and work limits. Include zero PCG cache, unknown limits, overflow and a batch just across a chunk boundary. | Same predicate and reason in planner and device setup. Exact fit is allowed. Unknown stays explicit. Overflow refuses before arithmetic wraps. |
| Lifetime. Start from a CPU default on a usable GPU host and a distinct known cache limit. Use overlapping view, match, preparation and insertion devices. Release in production order and reverse order. | GPU remains selected through the last operation. The original device and cap return after close, including a second close. Verify the test restores its own caller's state. |

Inject a recoverable refusal after selection, after the first cap change, on partial construction and on load.
Run a successful second job in the same process after each. Check the original error, cleanup and outputs.
Prove sensitivity to an early device restore and a lost cache restore with isolated mutations if the base
does not expose them on a given runtime. The test reads the old cap via a reversible setter exchange in the
allowed MLX owner. No driver fault or physical allocation of the synthetic lattices is needed.

**Exit.** Capture the three baseline disagreements, the lifetime reproducer or planted failures, and unchanged
passing controls. Keep the two test diffs separate in scratch copies of the base. Introduce each in the
checkout with its fix so each increment can pass the full fast gate.

### Phase 2 — centralize device selection and cache lifetime

Keep `open_gpu_route` as the route and budget owner. Start the session only for a selected GPU step.
Factories pass a reference to the session to concrete devices that need cache updates. Keep the abstract
numerical interfaces free of runtime state. A borrower cannot end the session or outlive its owner.

| Owner | Lifetime to implement |
| --- | --- |
| `matcher_gpu_pass` and `simple_strategy3D_matcher` | Open before the first factory. View and match can die before insertion. Close after the last use of held observations, including exits without partial reconstruction. Drop particles before killing the budget. Keep traffic and peak data for reporting. |
| `gpu_ptcl_flow` | Borrow the matcher's session when supplied. Only `new_alone` owns a separate session. Unwind partial creation and failed loads before returning or propagating a refusal. |
| Both callers of `open_model_projector` | Hold the session beside traffic through `close_model_projector`. The local budget in the opener dies before projection. Preserve synchronization and release after each model. |
| `simple_rec3D_exec` | Keep the selected device and effective PCG cap through sequential half solves. Release even on a failed startup trial. Keep host-only prior fits unchanged. |
| `run_resident_job` | Preserve the single release before DONE and the active/cached byte readings. Distinguish use in this job from the process-wide `l_looked` history when a CPU job follows a GPU job. |

Move direct writes of the default and allocator limit out of all six concrete devices. Give direct factory
clients in tests and benchmarks an explicit owner too. Keep the owner alive through the last borrow,
including after adoption by a calculator. Make close safe after partial setup. Extend `mlx_seam` to
reject a stray mutation or cache clear outside the owner, with a plant per rule. Preserve the probe's checked
failure paths, caller-visible reasons, existing synchronization boundaries and the primary-thread constraint.
Do not add a wait per particle, batch or tile.

**Exit.** Lifecycle tests and the static plants pass. The isolated lifetime build passes the unchanged-layout
gates in section 6 on both hosts. Keep the memory test diff for Phase 3.

### Phase 3 — share feasibility decisions from planning to setup

At the base, `plan_allowed` already uses domain sizes. The gaps are what fits in a particular share, which
phases overlap and which figures survive admission. Keep `resource_plan` independent of domain objects.
Have `simple_refine3D_demand` assemble plain requirements from the ports. Use `gpu_budget` to derive limits
for each candidate. Reuse the following checks at setup, including on fixed layouts.

| Operation | Shared decision |
| --- | --- |
| PCG | Extract the arithmetic of `plan_rec_fft` from route mutation. Use the padded live peak, largest single buffer, resident vectors and the cache clipped to remaining room. Exact fit permits zero cache. Keep the startup FFT trial. |
| Projection and continuous view | Check expanded volume, reference bank, largest buffer and tile bounds for the actual form. Carry references that coexist with the matcher. Keep index and geometry checks at the device. |
| Particle preparation and matching | Expose `chunk_bytes`, chunk selection and held-batch rounding beside `ptcl_prep_held_bytes`. Exercise one short, exact and one over a chunk. Use `pftc_match_flight_bytes` for rows, the held batch and at least one live screen chunk. Preserve reduction from three chunks to one. |
| Insertion | Compare `rec_insert_lattice_bytes` at the required radius with `work_bytes()` even on a large card. When only the box is known use the existing full-band bound. Retain the ability to prepare discarded observations again. |

Carry the surveyed largest-buffer limit and custom-kernel capability into the allowance and synthetic
description. Require kernels only where the step needs them. Preserve unknown markers and runtime checks.
Separate hard incompatibility from a conservative estimate. A known failing master cannot be fixed by
adding workers. Under `yes`, refuse an impossible plan before dispatch. Under `auto`, retry feasible GPU
counts first, then recompute CPU demands including host PCG vectors if the plan falls back. A master step
falling back independently must fit its host budget and report its actual route.

Keep the distinction between planned and explicit layouts. An explicit part count still bypasses planning.
Its devices use the same setup tests. An estimate alone cannot shrink or veto that layout.

Use one candidate evaluation for `resource_plan%new` and `%admit`. Reuse the initial device facts at
admission, refresh host headroom and demands, and recompute shares against the admitted count. Keep the
original ceiling separate from the current decision. Publish a consistent snapshot to `describe`,
`allocation`, `fill_lanes`, the JOB and the part's echo. On refusal print the limiting role, phase,
requested bytes and available bytes for the actual route. The base's `admit_refine3D` can name CPU
terms on a GPU refusal. Verify `plan_children` separately from the cropped stage plans. Trace the child plan to
the actual worker budget. The base copies parts, concurrency, threads and route in
`resolve_planned_children`, then discards the plan. Carry any missing limit, including the cache cap,
through the existing allocation record where required. Record the route actually used by the master and
final instead of inferring GPU use from the requested key and build.

**Exit.** All Phase 1 tests pass. Reintroducing each old rule makes its own check fail. Exercise the
admission sequence full → reduced → full → none with fixed part IDs. No rejected JOB is sent. A synthetic
node can change its admitted count without reusing startup headroom in the log. Every changed real layout
has an explanation in bytes and passes the comparison below.

### Phase 4 — qualify and close

The implementer runs the complete matrix on both hosts before closure. Compare the base, the lifetime-only
build and the combined build. Record the machine and date of each run in Progress. Retain per-host evidence
and update the affected policies in the phase that changes the behavior. Reconcile the pending master-flow
plan with the new lifetime boundary before it starts.

**Exit.** Both host columns of the matrix have evidence for every required gate. Include base failures,
negative controls, per-phase changes, decisions, deviations, open work and a proposed commit message in
the closing report in this note. Leave unmeasured cells open. Move the note and update links only on closure.

## 6. Validation on the M5 and Blackwell

### Builds and tests

Use the [hardware handoff](../../guides/blackwell_test_handoff.md) for setup. Keep the same revision of
mlx-fortran and MLX within a host. For each build use its own environment and binaries. Set `BUILD_TESTS=ON`.
On each host build Release and Debug with MLX, plus Release with `USE_MLX=OFF`. Run the static and fast
gates, install to separate prefixes and verify the executable and worker stamps. Choose the matching
qualification mode per build. The script prints its report directory and writes `status.tsv`. Use fresh
scratch directories for the standalone suites.

```bash
scripts/check_tree.sh
scripts/run_fast_gate.sh "$build"
# Set mode to metal on the M5, cuda on Blackwell or cpu on either MLX-off build.
bash scripts/run_mlx_qualification.sh "$mode" "$build"
```

Run `simple_test_exec test=unit_parallel`, `test=unit_reconstruction`, `test=unit_pftc_align2D3D`,
`test=forked_process` and `test=lib_reconstruction`. On enabled builds also run the full
`test=gpu_route mlx=auto` alongside the script's required `mlx=yes` and `lib_polar_matching`.
Require the correct backend, actual hardware work and the existing numerical limits, including the
PCG phantom's relative L2 ceiling of `6e-6` (reconstruction policy). On disabled builds test CPU
fallback and an expected nonzero refusal for required MLX. Preserve the script's CUDA text and host
negative controls. They complement actual device execution.

Within these runs retain the outputs of `test=gpu_route suite=polar_matching_device mlx=yes` and
`test=lib_polar_matching suite=fill_flow_matrix`. Verify the GPU cases executed. The latter checks the
whole fill at one to three states, including repeatability and a team against one thread. Use the
weight bound in `extras_weight_tol` (commit `2b5a72cd8`). Reconcile the older blanket `2e-6` wording
in the backend policy when updating it. Keep the existing distance and assignment checks.

| Evidence | M5 with Metal | Blackwell with CUDA |
| --- | --- | --- |
| Baseline | Record chip, OS, CPU mix, recommended working set, maximum buffer and physical footprint. | Record GPU model and UUID, VRAM, driver, CUDA, MPS state, CPU affinity, cgroup and linked libraries. Make one card visible. Verify runtime compilation from an empty cache and record the CUDA header search path if it fails (Joe hit a missing `cuda_bf16.h`). |
| Lifetime | Force a CPU default before the test. Check restoration with overlapping devices, projector cleanup and a second pass. Expect no CUDA cache-directory line. | Repeat the same tests. Run the script's empty and populated kernel-cache cases. Require identical test counts and no second write. Separate compilation time from warm runs. |
| Memory | Compare host plus unified device charges with process footprints and node headroom. Run the 60 GB admission sequence synthetically. | Measure host RSS separately from device memory. Collect timestamped `nvidia-smi` samples alongside allocator records. Run the 8 and 96 GiB boundaries synthetically. |
| Real workflow | Include cropped stages, a continuous-view pass, native final and repeated jobs on the same PID. | Cover the same phases and replay the 240-pixel native-box case behind the previous Blackwell refusal when available. |

Run all synthetic cases on both hosts. The two memory models are fixture inputs. Do not exhaust a real
machine to force a refusal. At the historic 112-core, 47.8 GiB fixture, retain a positive 240-pixel case
beside the two negative cases. The base chose 14 lanes of eight threads for those children. Judge the
actual fit and record any justified change of count.

### Production controls

Run on an idle host with `SIMPLE_QSYS=local` and the matching installation. Keep qualification-script
thread limits out of production runs. Use fresh copies of the same prepared selections within each host.
Save the selection and stack identifiers. The historical streptavidin selections differ across hosts.
Compare builds within one host, never raw times or FSC shells across different selections.

```bash
# In separate fresh directories, with input.simple pointing to that directory's copy
SIMPLE_SEED=1 simple_exec prg=solve3D projfile=input.simple pgrp=d2 pgrp_start=c1 \
    nsample=1500 mskdiam=180 nparts=0 mlx=yes memreport=yes
SIMPLE_SEED=1 simple_exec prg=solve3D projfile=input.simple pgrp=d2 pgrp_start=c1 \
    nsample=5000 mskdiam=85 nparts=0 mlx=yes memreport=yes
```

The first command uses beta-galactosidase and the second streptavidin. Keep `nthr` and `ncunits` absent
in the primary comparison. For each host also retain a short three-state `refine3D` pass from
`test=multistate_workflows suite=labels_prepare` and a standalone `reconstruct3D` using its saved input.
Freeze those commands in Phase 0. Test two parts through one resident lane (`nparts=2 ncunits=1`),
the planned path, and `mlx=no`, `auto` and `yes` where supported. Include a CPU job after GPU use in the
same-process fixture. Check both the startup and steady-state records. Run the native final to completion.

### Paired route check on each host

1. For the base and the combined build, run each Release binary with `mlx=no` and `mlx=yes`. Replace
   `nparts=0` in the two commands with one common explicit layout per host. Prefer `nparts=3 nthr=10`
   where both fit. Freeze the feasible layout and CPU allowance before running. Alternate route order
   by seed. Use `SIMPLE_SEED=1` through `10` on beta-galactosidase, with two runs per route at seed 1.
   Keep the seed 1 pair on streptavidin as a routing check. Reuse matching controls. Verify the run seed and
   generator version in the project, half membership, actual teams and routes. Keep these results
   separate from the automatic layout comparison. Run the seed 1 pairs on the lifetime build too.
2. If Joe's exact input is available, repeat the beta-galactosidase block separately on it. Require
   53,050 particles in 233 stacks, box 224 at 1.3 Å, all 100 classes retained and matching input
   identifiers. Use `pgrp=d2 mskdiam=195 qsys_name=local` with `pgrp_start` and `nsample` omitted.
   Record resolved defaults. Mark missing inputs as unavailable. The standard case above remains required.
3. For each native final save the direct crossings from `FINAL FSC CHECK` and corrected `FSC0.143`
   from the validated `simple_final_halfmaps` TSV, in shells and Å. Record mask, randomization onset and
   warnings. Compare like curves only. Report GPU minus CPU shells by seed. For each ten-seed block
   give the count of poorer GPU outcomes, each route's median, worst and range, and the seed 1
   repeat difference. A missing crossing or unmatched pair leaves the comparison open. Retain failures.

**If the route check flags a gap**, find the earliest stage where samples, poses, losses or half-maps
diverge on the affected seed. Replay the first suspect dense pass from one common input in a scratch
test build. Freeze particle IDs and halves, prepared observations, references, crop, band, weights,
sigma², temperatures, priors and keyed draws. Include a tile with uneven pool sizes.

- Follow `run_gpu_match` and `compare_match_records` to compare the current GPU search to its
  double-precision stand-in on identical inputs. Check rows and draws, pools, screen modes and widths,
  fits and shifts in order, then assignments and extras. Use the existing tester limits and report the
  first failure. The fixtures use planted inputs. Production capture and replay require test work.
- Compare the production CPU search by best loss on the same particles. Its lattice and gradient
  search differ from the GPU's hexagonal screen and quadratic fit. Check backend policy §1 on the
  real distribution of particles. At most 1% may lose more than one nat and fewer may lose than gain
  that much. Report window and prior disk separately with denominators. The planted fill assigns half
  its particles to the disk and checks the loss count only on the window.
  If matching agrees, inspect preparation, view refinement, insertion and the final masks at the first
  divergent stage. Retain the failing input locally. Keep diagnostic runs out of timing samples.

### Acceptance rules frozen before the candidate

| Phase and kind | Decision rule and origin |
| --- | --- |
| 0 and 1, controls and tests | Two unchanged runs per case at seed 1 and one negative control per gate (planning choices). A broken comparator blocks that comparison. |
| 0 and 4, CPU versus GPU | Check the CPU resolution range required by backend policy §6. On the ten paired beta-galactosidase seeds flag a GPU median or worst corrected FSC 0.143 shell more than one below its CPU counterpart, or a GPU range wider by more than one shell. Use the first run of seed 1 in the ten and its repeat for noise only. These diagnostic thresholds adapt the particle-flow margin to Joe's endpoint. A single pair cannot establish a range. |
| 2 and 3, unchanged computation | For the small fixed-layout controls use one part, `nthr=1 ncpus=1`, one OpenMP and BLAS thread and the same seed. Require byte identity against the same backend's base for deterministic half-map payloads, state and update rows, sigma² and FSC data (identity contract). Exclude only recorded paths, identifiers, timings and resource diagnostics. Diagnose an unstable base before judging. |
| 3 and 4, a changed layout or order | In Phase 0 collect the automatic GPU profile for seeds 1–10 on both real sets per host. Pair the combined build by seed. Require the median direct FSC 0.143 shell and worst shell each no more than one shell poorer than the corresponding base statistic. Report paired differences and the count below direct FSC 0.5 shell 38 on streptavidin. The one-shell margin and tail diagnostic come from [particle-flow validation](gpu_particle_flow.md), the ten-seed sample is a planning choice. This is a regression screen. |
| 4, performance | In Release on each real set use six warm base pairs to establish timing noise, then six interleaved base/candidate pairs, alternating order at seed 1 (planning choices). Freeze the largest absolute base/base relative difference in Phase 0. Investigate a median paired slowdown beyond that spread. If work counts differ, also replay the same stage at fixed parts and team to isolate overhead. Report noisy or mismatched timings as inconclusive. No speedup is required. |

Check each production run against `BENCH/RESOURCES_BENCH*.txt`, the resident JOB/DONE rows in
`QSYS_RESIDENT_BENCH.txt`, `REFINE3D_BENCH_PART*.txt`, `REC_ASSEMBLE_BENCH.txt`, logs and per-half
routes. Match records by run, stage, iteration and part. At the base the final resource writer supplies
`-1` for GPU measurements. Use the corresponding assembly record for PCG peaks. Flag a missing or
ambiguous match and add the missing evidence in Phase 3 before judging that case.

- Exactly one completion per expected part in each dispatched pass. Every planned allocation echo matches its current
  decision, including effective share, batch, team, admitted count and cache cap. Check the chosen
  route for each supported step. A CPU fallback cannot qualify required GPU work.
- Zero unintended transform or observation round trips on the resident particle path. Every measured
  peak fits the charged estimate for its role. For GPU matching require
  `allocator_peak - resident_top <= work_share` (backend policy §5). Compare repeated DONE active and
  cached bytes by PID against the base's post-release range. Investigate growth or a new retained allocation. A missing
  measurement (`-1`) leaves the corresponding gate unverified. Never add a sampled GPU peak to an
  already unified footprint.
- Preserve final maps and FSC curves for maintainer review. Save commands, environment, checksums,
  route and allocation tables, per-stage wall times, paired statistics and failing examples beneath
  `<run>/<host>/<build>/<case>/<seed>/<repeat>/`. Keep machine-specific paths in the local record.

Run the production blocks in Release. Use the short controls to diagnose Debug failures. Require unchanged
scientific results at fixed layout after Phase 2. If Phase 3 changes selection, compare both the selected
layout and a fixed common layout. If a formerly accepted layout is impossible, the correct early refusal
and the next feasible case are the controls. Do not require reproducing the old allocation failure.

### Where the time goes

Alongside total wall and iteration counts, match dense iterations by stage, mode, symmetry, crop,
`nspace`, `nstates`, `kfrom:kto` and particle count. Report the number matched and retain unmatched
work separately. Compare master wall and the slowest part, including startup, particle reads, table
fill, `fill device match (s)`, transfers, kept and re-prepared batches and partial reconstruction.
`GPU device wait (s)` includes queueing. Partial reconstruction thread-seconds multiply wall by team
size. Neither measures CPU work between calls.

On each host replay one representative dense iteration at the automatic layout and one feasible
neighbouring part count under the same CPU and memory caps where possible. Record actual concurrency,
team sizes, pool widths, chunks and peaks. Collect missing counters in a scratch build. Keep this
diagnostic separate from the speed gate. To identify a bottleneck, trace the same work with Metal
System Trace or Nsight Systems as available.
Separate host work and queueing from `simple_match_sums`, `simple_match_rows` or its wide form,
`simple_match_ssums`, `simple_match_screen`, fitting and insertion. Include uneven pools. Leave the
cause open without a trace. Require a real `solve3D` gain and passing quality checks before proposing
any kernel change. A second path for the same computation needs a measured gain above 30%.

## 7. Rules and stops

Use existing suites and [test policy](../../policies/test_environment_policy.md). Format only touched
Fortran files. Refresh the generated map and indexes after source changes. Keep scratch outputs outside
the checkout. Check space for the next block before starting it and retain failures. Review drift in the
shared files before each phase. No new dependencies, test processes, optimization flags or import exceptions.

Stop the affected phase if an owner must change outside the table, the backend cannot be verified, a
required selection is missing, a previous default or limit cannot be restored, or passing requires a
different algorithm, tolerance, reserve or safety factor. Record the cause and continue independent checks.
Never reseed, hide a fallback or rerun until green. Static checks, planted violations, fast suites, CPU identity,
actual required-device execution, scientific and memory gates and both hardware reports are mandatory for
closure. Report pre-existing failures separately and leave any affected exit open.

If a route gap is present on the base, investigate it separately before recommending this route for
SINGLE. Continue independent lifetime and memory work. A new gap on a candidate holds that increment
for the replay above. Record which comparison failed and preserve its seed and inputs.

## 8. File table

Paths are relative to `src/main/` unless rooted at the repository with `/`. Braces group existing owners.

| Owner or file | Purpose | Phase |
| --- | --- | --- |
| `mlx/simple_gpu_{device,open,budget}.f90` | Test access to saved settings if needed, scope, probe, route entry, share and cache calculations | 1–3 |
| `strategies/search/simple_{matcher_gpu_pass,matcher_gpu_ptcls,strategy3D_matcher}.f90` | Pass and standalone ownership, cleanup, reporting | 2–3 |
| `strategies/parallelization/simple_{refine3D_strategy,rec3D_exec}.f90` | Projection and PCG lifetime, readmission and actual routes | 2–3 |
| `{image,pftc,volume}/simple_*_device{,_factory}.f90` and corresponding `mlx/simple_*_device_mlx.f90` | The six ports, factories and implementations for projection, preparation, matching, view, insertion and PCG | 2–3 |
| `pftc/simple_polarft_{calc,match}.f90` | Match geometry and sizes if needed | 3 |
| `resources/simple_{node,resource_demand,refine3D_demand,resource_plan,resource_records}.f90` | Survey facts, fit, charges, admission and records | 3 |
| `solve/simple_solve3D_utils.f90`, `refine3D/simple_final_rec.f90`, `/src/utils/qsys/simple_allocation_record.f90` | Planned child limits and actual final record if needed. Keep queue data plain. | 3 |
| `/production/simple_private_exec_driver.f90`, `/src/utils/qsys/simple_qsys_ctrl.f90` | Resident release and evidence if needed | 2–3 |
| `mlx/simple_{compute_route,gpu_traffic}_tester.f90`, `resources/simple_resource_plan_tester.f90`, `/src/utils/qsys/simple_qsys_resident_tester.f90` | Life cycle, synthetic cases and JOB echo | 1–3 |
| `strategies/search/probabilistic/simple_eul_prob_fill_{flow,tester}.f90`, `commanders/test/simple_test_pftc_{match,ref}_fixture.f90`, `volume/simple_final_halfmaps.f90` | Inspect dense inputs, reference comparisons and final crossings. Use scratch instrumentation only for diagnosis. | 0, 4 |
| `image/simple_{projector,ptcl_prep}_device_tester.f90`, `pftc/simple_polarft_{mlx,cont_calc}_tester.f90`, `volume/simple_rec_insert_device_tester.f90`, `strategies/parallelization/simple_rec3D_service_tester.f90`, `commanders/test/simple_polar_matching_bench.f90` | Device fixtures and direct factory clients | 1–3 |
| `/scripts/checks/mlx_seam.py` | Mutation restrictions and plants | 2 |
| `/AI_notes/policies/{mlx_backend,mlx_reprojection,mlx_reconstruction,resources}_policy.md`, this note and `/AI_notes/notes/README.md` | Living contracts, results and index | 0–4 |

## Progress

2026-12-19 — Plan written against the pinned base. Verified the six device owners, four production
lifetimes, resident release, allocator setter, qualification script and existing test registrations. The
three synthetic failures are review evidence from an isolated tester build. No implementation phase or
new hardware qualification has been completed. Append dated entries with host, base, changed files,
exit evidence, exceptions and the next action.

2026-12-19 — Reviewed Joe's A6000 results against `f42ec4861` and `e099d925e`. Added decision 7 and
the paired quality and timing checks. On an M3 Pro with Metal at `e099d925`, `polar_matching_device`
passed 74 checks and `fill_flow_matrix` passed 167 with GPU work at one, two and three states. The
largest refined shift difference in the dense matrix was `1.97e-5` pixels against a `2e-5` limit.
The two-state extra weight difference of `3.07e-6` passed the temperature-dependent bound. Against
the CPU block fill, the stand-in lost by more than one nat for 0/24 window particles at each state
count and 9/24, 4/24 and 6/24 disk particles respectively. These planted cases motivate the split
above. They cannot establish the cause of a final FSC gap. Joe's variants were not rerun.
Next run Phase 0 on M5 and Blackwell.
