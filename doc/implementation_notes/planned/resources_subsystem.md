# One resources subsystem: what the node has, what a step needs, and the plan made from them

Status, 2026-12-13: planned; revised the same day on review (measurement before gates, decisions 14–19). No frozen
base (ruled 2026-12-13: "We cannot freeze. The code is changing too much for that"): the plan follows master's
head; decision 14 says how its measurements stay valid. Supersedes: none; section B of the
[thread budget proposal](thread_budget_and_safety.md) moves here for `refine3D` and `solve3D`. Depends on: the
[mixed-lanes plan](mixed_cpu_gpu_parts.md)'s Phase 2 for the team sizes (validated: no; decision 9 says what runs
without it). The mixed-lanes plan depends on this one from its Phase 1.

## 1. Why

SIMPLE decides cores, memory and devices in at least seven places, each with its own rule. Threads: `NTHR_SHMEM_MAX`
(20, `simple_defs.f90`) in `set_master_num_threads` (six strategies), `REC_MASTER_NTHR_CAP` (32) in
`rec3D_master_nthr`, the class sampler's copy. Memory: `ptcl_buffer_budget` (node memory / `2 × (nparts + 1)`,
counting every part as running at once), `simple_mem_estimator.f90` (queue memory for 2D, power spectra and
scaling only), `gpu_budget` (the card divided by `nparts`), and the Python `memory_estimator.py` and
`hardware_resource_planner.py`, which SIMPLE never reads. None of them knows what another decided, none is checked
against what was measured, and the user supplies `nparts`, `ncunits`, `nthr` and `mlx` by hand. On the M5 the GPU
route of `refine3D` already gains 19–30 % per dense iteration; using the node fully, GPU and CPU together
([mixed lanes](mixed_cpu_gpu_parts.md)), needs one owner that knows the node, estimates each iteration's memory and
decides the layout while the run goes, since memory changes with the iterations (band, references, box, sample).

What SIMPLE cannot measure today, found on review: on macOS the node's memory in use reads -1
(`simple_node_mem_in_use_bytes`); nothing in `src/main` calls the memory monitor's named sample (`mem_report`), so a
master's allocation made and released between two 30 s samples leaves no trace beside the lifetime high-water mark;
the PCG device (`make_rec_device`) reports no device memory. The plan builds that measurement first (Phase 0).

## 2. Contract

- **Off state.** Without `nparts=0`, `refine3D` and `solve3D` run as before the change: the same thread counts,
  budgets, part counts and outputs, byte for byte against the same build without the change (decision 14). On that
  path the subsystem's only code that may run is the survey without the GPU probe, the estimates and the
  measurement, written to the `RESOURCES` records; no decision reads them.
- **One owner.** On the planned path (`nparts=0`) every number about cores, threads, memory shares, devices and
  concurrency comes from the plan. No strategy, matcher or device code computes one of its own.
- **Estimates are checked, measurements are labelled.** Every estimate is written beside its measured peak, and every
  measured value names its kind: a sampled maximum, a lifetime high-water mark or an allocator peak. A value that
  could not be measured is recorded as missing, and a gate that needs it is unverified, never passed.
- **Fit or stop.** The planned path never admits a layout whose charged estimate does not fit the current headroom
  (decision 16). An iteration that admits no lane stops with the estimate, the headroom and the largest term.
- SIMPLE sets no environment variable. The caps are optional and only caps.

## 3. Decisions and rulings

1. **Scope** (ruled 2026-12-13: "solve3D/refine3D. Once we get that working we can transfer the same concept to
   other areas"). Distributed `refine3D` on the local backend and the `refine3D` stages of `solve3D`, master and
   parts, one node, at most one GPU. Every lane is of one kind in this plan (GPU when the node has a usable one and
   `ngpus` allows it, CPU otherwise); two kinds at once are the mixed-lanes plan's.
2. **Home** (ruled 2026-12-13). `src/main/resources/`, with `resources.inf`, a `CLAUDE.md` importing the folder
   guide `simple-main-resources`, and testers beside their modules. The lane table is the one piece outside, plain
   data in `src/utils/qsys` (ruled with the mixed-lanes plan): `qsys` knows nothing of GPUs, matchers or memory.
3. **Domain types** (proposed). Each an encapsulated class named after its module, with `new`/`kill`:
   - `node` (`simple_node.f90`): what this process may use, surveyed once: logical and physical cores, core kinds
     and their counts (`get_cpu_info`), physical memory (`get_node_mem_total_bytes`); on Linux the process's CPU
     set (`sched_getaffinity`) and the memory groups of decision 16; the GPU from `gpu_device` (usable,
     `memory_bytes`, `largest_buffer_bytes`, Metal's `max_working_set`) and whether its memory is the host's
     (Metal: yes). With `ngpus=0`, or `mlx=no` on the legacy path, no `gpu_device` is made: its probe opens the
     device, uploads and evaluates.
   - `allowance` (in `simple_node.f90`): the node under the caps `ncpus` and `ngpus` (decision 8), its memory being
     the current headroom of decision 16, less the reserves: 4 GiB of device memory per GPU lane (*measured* on the
     CUDA toy, 0.5–3.7 GB of headroom; *guessed* on Metal) and 10 % of host memory (the 90 % ceiling, *guessed*,
     ruled "ok" 2026-12-13).
   - `demand` (`simple_resource_demand.f90`): what one process of one role needs for one step: host bytes fixed,
     per batch particle and per thread; device bytes fixed and per batch particle; the useful thread range of its
     route (minimum, and the measured saturation of decision 9).
   - `resource_plan` (`simple_resource_plan.f90`): the decision, made by pure type-bound procedures from an
     allowance and demands: the lanes (kind, threads, cores, host and device share), the master's threads per phase,
     the run's part count, the batch, and per iteration the lanes admitted. It writes the `qsys` lane table and
     the parts' allocation records (decision 17), and describes itself in one log line.
4. **Sizes stay with the code that allocates; the subsystem adds them up** (proposed). A step's estimator
   (`simple_refine3D_demand.f90`) composes size functions owned beside each allocation, so a change of an allocation
   and of its size is one edit:
   - existing: `matcher_memory_terms`, `matcher_block_kernel_bytes` (`strategies/search`), the `gpu_budget` terms
     (resident references, tile, cache);
   - new, each with an exact tester (the function against the bytes of the objects it describes, made at two
     sizes): the raw accumulators of a state half (`simple_reconstructor.f90`), the trailing chain
     (`simple_rec_trail_store.f90`), the sigma2 store (`simple_sigma2_state.f90`), the master's reprojection model
     and PCG working set, at the cropped and at the native box of the final reconstruction (their owners in `volume`
     and `strategies/parallelization`), the particle buffer (`simple_matcher_ptcl_io.f90`).
   Roles: a part's iteration (matching, then its share of reconstruction under the raw hand-off), and the master's
   phases (sample and sigma2 preparation, waiting, merge, assembly with PCG and the NU filter, reprojection, the
   final reconstruction at the native box).
5. **Measured peaks** (proposed; the capture is decision 15). A part runs one process per iteration: its peak is its
   lifetime high-water mark at its end. The master's peak per phase comes from decision 15's markers. Device memory
   is MLX's allocator peak through `gpu_traffic`, for the matcher's device and the PCG device alike.
6. **Safety factor** (proposed; *measured* within a measurement block, decision 14). S = the largest measured /
   estimated ratio over the block's records per role, times 1.05 (*guessed* headroom), floored at 1.0; only
   verified measurements count. The plan charges S × estimate. If S exceeds 1.5 for a role, the estimate misses a
   term: find it and fix the estimator instead of using that S. The median over-estimate is reported, not gated.
7. **Records** (proposed). A BENCH family `RESOURCES`: the survey and allowance once per run; per iteration the plan
   (lanes, threads, cores, shares, batch, admitted lanes) and per part and master phase the estimate, the charged
   estimate, the measured value and its kind; each part's allocation record as it read it (decision 17). One log
   line per iteration: `RESOURCES <iter>: <lanes>×<nthr> <kind>, parts <n>, admitted <m>, host <charged>/<headroom>
   GB, device <charged>/<allowance> GB`.
8. **Keys** (ruled 2026-12-13 with the mixed-lanes plan, decision 15). `ncpus` caps the CPU threads of the whole
   run, master and lanes together; absent, every core of the allowance. `ngpus` caps the GPUs; absent, every usable
   one; 0, the CPU route everywhere. `nparts=0` asks for the plan. With `nparts=0` the `refine3D` and `solve3D`
   masters refuse `nthr`, `mlx` and `ncunits` in their command-line normalization, before `params%new`; workers
   receive `nthr` and `mlx` in their job description. `qsys_env` refuses `nparts=0` on any backend but the local
   one.
9. **Lanes and teams** (ruled 2026-12-13 with the mixed-lanes plan, decisions 4 and 6: "memory should dictate").
   The lanes are as many as the headroom holds at S × the part estimate and the cores hold at the route's team
   size, but no more GPU lanes than the GPU's saturation needs. Team sizes and saturation are constants per route
   in `src/defs/simple_defs_resources.f90`, taken from the mixed-lanes plan's Phase 2 on the build in use; if it has
   not run, this plan's Phase 1 runs its decision 7 sweep on bgal.
10. **Parts per run, lanes per iteration** (ruled 2026-12-13). The part count is fixed for a `refine3D` run (a
    `solve3D` stage is one run): K × the lanes admitted at its start, K = 2 (*guessed*; the mixed-lanes plan's
    Phase 5 measures K = 1, 2, 3). Before each iteration's sigma2 preparation the plan re-estimates the iteration
    against the current headroom and admits as many lanes as fit, never more than at the start, never changing the
    parts; the controller starts no part beyond the admitted lanes.
11. **Cores** (ruled 2026-12-13 with the mixed-lanes plan, decision 16; revised on review). The master's team gets
    the lowest cores, each lane a disjoint set of the rest. On Linux the local backend submits a part under its
    lane's set with `taskset -c`; where `taskset` is missing it goes on unmasked unless `OMP_PROC_BIND` or
    `OMP_PLACES` is set, then refuses the planned layout. While parts run the master keeps to its set: with no
    binding variable set each of its threads restricts its own affinity to the set (Linux affinity is per thread)
    and widens it again for master-only phases; with binding set, its close places start at the lowest cores, which
    are its set. macOS: nothing is masked. Decision 19 says how this is verified.
12. **The master's threads** (proposed; section B of the thread budget proposal, for this scope). On the planned
    path: while parts run, the master's team (its set, the team size of the CPU route); in master-only phases, every
    core of the allowance, capped by the phase's measured saturation where Phase 1 found one (PCG accumulation).
    `set_master_num_threads`, `rec3D_master_nthr` and their caps stay for the legacy path and the other programs.
13. **Budgets** (proposed; the one owner of the particle buffer's formula on the planned path). `ptcl_buffer_budget`
    returns the lane's host share less its other terms, and `gpu_budget` divides the card by the GPU lanes admitted
    this iteration, both read from the part's allocation record. The legacy path keeps today's formulas.
14. **Measurement blocks, no frozen base** (ruled 2026-12-13). Every number a gate uses (identity exclusions,
    timing spread, S, saturation, team sizes) is measured in a block: one build, its SIMPLE and mlx-fortran commits
    recorded, the control and the candidate both run from that build (the control is the same commit without the
    change, or the legacy path, as the gate says), the control first. A gate judges only runs of its own block. When
    master moves before a phase closes, the phase's block is rerun on the new head; numbers from an earlier build
    are motivation, never a criterion. Each phase's Progress entry names its block's commits.
15. **Capture** (proposed on review). Before any number is taken from a run:
    - the master marks each phase of decision 4 with `mem_report` at its start and end, and inside it while its large
      objects are live (after the PCG working set and the accumulators are allocated, before they are released),
      also in the final reconstruction at the native box;
    - on Linux each marker also reads and resets the process's high-water mark (`/proc/self/clear_refs`), so a phase
      gets its own high-water mark; on macOS the marker reads the footprint and its peak (`task_info`,
      `TASK_VM_INFO`), and Phase 0 establishes whether that peak can be reset and whether it includes MLX's buffers;
    - `make_rec_device` takes the pass's `gpu_traffic`, so the PCG device records MLX's peak like the matcher's;
    - the capture is tested before it is used: a planted allocation of known size, made and released between two
      periodic samples inside a marked phase, must appear in that phase's record, by the kind of value the record
      names; a capture that misses it marks that kind unverified on that platform.
16. **Node memory and headroom** (proposed on review). Admission reads the current headroom, not a share of the
    total. macOS: memory in use from `host_statistics64` (`HOST_VM_INFO64`): wired + compressor-occupied + internal
    − purgeable pages, what Activity Monitor calls Memory Used. Linux: `MemTotal − MemAvailable`, and for the
    process's cgroup v2 group and each ancestor `memory.max − memory.current` where `memory.max` is set; the headroom
    is the least of them. SIMPLE's master is already resident: the headroom adds its own current footprint back and
    the plan charges the master's estimate once. Phase 0 validates each reading by a planted allocation of known
    size, which must move it by that size within 5 % (*guessed*). The node's peak during a run is the maximum of the
    master's sampler over this reading (a sampled maximum, named so).
17. **A part's allocation** (proposed on review). When the controller submits a part to a lane it writes the part's
    allocation record beside its script, named by the part number and iteration: lane kind, threads, cores, host
    share, device share, GPU lanes admitted this iteration and batch. The job description carries `nthr` and `mlx`
    as today; the worker reads the rest from the record by its part number, builds its budgets from it and echoes it
    in its `RESOURCES` record. No new key. The gate: every worker's echoed record equals the master's plan for that
    iteration, including iterations whose admission changed.
18. **Routes** (proposed on review). A GPU lane runs `mlx=auto`, a CPU lane `mlx=no`: under `mlx=yes` a refused
    device stops the part (`compute_route`'s `fall_back`), under `auto` the part takes the CPU route. A GPU lane's
    host share covers its CPU route at its threads, so a fallback fits. Phase 5 exercises one real refusal (a device
    budget smaller than the tile, in a scratch patch) and checks the part's fallback, its record and its memory.
19. **Verifying cores and threads** (proposed on review). Linux: each worker records its process mask before its
    first parallel region (the launch mask, which must be its lane's set), and during its main compute regions the
    masks of its threads (`/proc/<pid>/task/<tid>/status`, `Cpus_allowed_list`): every thread within the lane's set,
    no two lanes' threads and no master thread on the same core while parts run. Thread cap: every compute region of
    the master and the parts records its start, end and the team size it entered with (`omp_get_num_threads` at
    entry); the largest sum of the teams of regions open at the same time, over all processes, must not exceed
    `ncpus`. Process-table sampling is not used: it misses short overlaps and counts idle runtime threads.

Defaults taken without a question: the names `node`, `allowance`, `demand`, `resource_plan`, the BENCH family
`RESOURCES`, `simple_defs_resources.f90`, the folder guide `simple-main-resources` (a new skill, created in Phase 2),
K = 2, the 1.05 headroom on S, the 5 % tolerance of decision 16.

## 4. Not in this plan

- Other programs' resources: `refine2D`, `reconstruct3D`, `make_cavgs`, `cls_expansion`, `flex_pca`, the stream.
  They keep `set_master_num_threads`, `simple_mem_estimator.f90` and their own rules until their own plans move
  them here, one client at a time (ruled: the concept moves once `refine3D`/`solve3D` work).
- The Python planner and memory estimator (ruled 2026-12-13: "It can be left for now"). Nothing here edits them.
- Clusters, the persistent-worker and coarray backends, several GPUs, two lane kinds at once, the plane hand-off,
  the GPU batch policy: the mixed-lanes plan or later plans.
- Sections A (thread safety) and C (scheduler backends) of the thread budget proposal.
- Retiring `nparts`, `ncunits`, `nthr` and `mlx` outside `refine3D`/`solve3D` (ruled: a separate plan).

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | Measurement system (identical) | Planted-allocation tests, the traced iteration and final reconstruction, legacy identity |
| 1 | Base measurements | A block: identity exclusions, memory tables, saturation, timing spread |
| 2 | Survey, keys, folder (identical) | Fast gate, `unit_parallel`, legacy identity, `info_machine` on the M5 and the dell |
| 3 | Size functions and estimates, recorded only (identical) | Exact size testers, legacy identity, S in a block |
| 4 | Plan, lane table and allocation records (identical on the legacy path) | Planner table tests with mutation checks, `unit_parallel`, legacy identity |
| 5 | Planned path in `refine3D` and `solve3D` (result-changing on the planned path only) | Section 6's planned-run gates, legacy identity |
| 6 | Measurement and policy | Section 6's timing rule; the policy page |

## 6. Acceptance

- **Legacy identity** (every phase from 0). In the phase's block, bgal and strep `solve3D` seed 1 at `nparts=3
  nthr=10 mlx=yes`, twice on the control, show which outputs repeat byte for byte (the merged row table, the
  half-maps); those are compared with the candidate's, the rest are excluded for that block.
- **Measurement** (Phase 0, then every run). Every value has its kind or is recorded missing; the gates below that
  need a missing value are unverified.
- **Estimates.** Phase 3: every verified record within S (decision 6). Phases 5–6: no verified measured peak above
  its charged estimate, on every run.
- **Planned runs** (Phase 5). Complete `solve3D` with `nparts=0` on bgal and strep, seeds 1 and 2, at `ngpus=0` and
  `ngpus=1`, and once at `ncpus=8`: final FSC 0.143 within 3.886–5.022 Å and 2.984–3.710 Å (*measured*: two pooled
  ten-seed CPU profiles widened by one shell, [tile pipeline report](mlx_backend_tile_pipeline_report.md); the
  block's controls must fall inside them, or the bounds are re-derived from the block's controls first); the
  thread cap of decision 19 at `ncpus=8`; at `ngpus=0` no `gpu_device` made and no GPU call; routes and allocation
  records as planned (decisions 17, 18); one refused device falling back (decision 18). On the dell, the same at
  `ngpus=0`, once without binding variables and once with `OMP_PROC_BIND=close OMP_PLACES=cores` in the starting
  shell, with decision 19's core checks.
- **Memory stress** (Phase 5). The export gate (`~/data/exp_gate_FlhB`, all 162,408 particles, `nsample=10000`,
  `mskdiam=155`, the project built as in the mixed-lanes plan's Phase 0) completes one planned `solve3D` with the
  node's sampled peak (decision 16) below 90 % of physical memory and no verified record above its charged
  estimate. Run only once Phase 0 has validated the node reading on the M5.
- **Timing** (Phase 6). In one block: the spread is two repeats of the best legacy layout, their median
  dense-iteration walls' difference over their mean; on bgal and strep the planned layout's median dense-iteration
  wall is within that spread of the best legacy layout, or faster; three alternating pairs.

## 7. Common rules and stop conditions

- No new parameter beyond `ncpus`, `ngpus` and `nparts=0`; a layout forced for a measurement is a scratch patch,
  never a key; no tolerance relaxed; fix as you go with a file-table row first; `scripts/align_fortran_decls.py` on
  every touched `.f90`. Code comments are self-contained: none cites this plan, a decision, a section or another
  document.
- Testers go into the existing `unit_parallel` suite (the CTest budget stays).
- Timing on an idle machine with the load recorded, compared layouts in alternating order, per-iteration medians
  beside sums. A number judges only runs of its own block (decision 14).
- Stop for: changed legacy outputs; a capture that misses a planted allocation by every kind on a platform; an S
  above 1.5 that a missing term does not explain; a verified measured peak above its charged estimate in Phases
  5–6; a worker's allocation record that differs from the plan; a planned decision that needs a key beyond
  decision 8; an edit outside the file table; missing data.
- Gates no ruling waives: legacy identity, the planted-allocation tests, the exact size testers, the estimate gate
  of Phases 5–6, the allocation-record gate, the fast gate.

## 8. Phases

The M5 runs every phase; the dell runs Phase 0's Linux capture tests, Phase 2's survey and Phase 5's Linux checks.

- **Phase 0, measurement system.** Decision 15's markers, high-water resets and the PCG device's traffic; decision
  16's node reading on macOS and the cgroup reading on Linux; the planted-allocation tests of both, on the M5 and
  the dell. Then one captured dense iteration (a `refine3D maxits=1` replay of bgal's last dense stage, `nparts=3
  nthr=10 mlx=yes`) and one final reconstruction at the native box, traced from the settings the master used (part
  count, threads, route key, buffer budget, GPU share, batch, tile) to each worker's effective values, its actual
  route and its observed memory with the kind of each value.
  Exit: the planted allocations seen or the kind marked unverified, per platform; whether the M5's footprint
  includes MLX's buffers and whether its peak resets; the trace table for the iteration and the final
  reconstruction; legacy identity.
- **Phase 1, baseline.** One block: the identity cases of section 6; per iteration each part's and each master
  phase's memory; one export-gate `solve3D` at `nparts=3 nthr=10 mlx=yes`; on bgal, PCG accumulation wall at 4, 8,
  16 and 30 master threads; if the mixed-lanes plan's Phase 2 has not run on this build, its decision 7 sweep on
  bgal.
  Exit: the identity exclusions; per role and dataset a table of peak memory per iteration with its spread within
  each stage (largest over smallest); PCG saturation; team sizes; the timing spread.
- **Phase 2, survey, keys and folder.** `src/main/resources/` with `resources.inf`, `CLAUDE.md` and the skill;
  `node` and `allowance`; `info_machine` prints the survey and allowance; `ncpus`, `ngpus` and `nparts=0` parsed,
  in the UI, and refused as decision 8 says (`nparts=0` stops with "not yet" until Phase 5).
  Exit: fast gate (including `guide_imports`), `unit_parallel` with the survey's table tests on synthetic nodes,
  `info_machine` on the M5 and the dell, no `gpu_device` made at `mlx=no`, legacy identity.
- **Phase 3, size functions and estimates.** Decision 4's new size functions with exact testers; `demand` and
  `simple_refine3D_demand.f90`; the `RESOURCES` records written on the legacy path (estimates only). Rerun Phase
  1's memory runs in a block and take S per role (decision 6).
  Exit: the size testers pass; every verified record within S; S per role, the median over-estimate and the
  largest term per role in the Progress entry with the block's commits; legacy identity.
- **Phase 4, plan, lane table and allocation records.** `resource_plan` (decisions 9–13) and the lane table in
  `src/utils/qsys`; `qsys_ctrl` writes a part's script and allocation record when it submits it to a free lane,
  under the lane's cores; admitted lanes bound the controller. Table tests on synthetic allowances: the M5 (30
  cores of two kinds, 96 GB shared with the GPU), the Blackwell workstation (96 cores, 47.8 GiB card), a 16-core
  64 GB Linux box without GPU, each also with `ncpus=8` and `ngpus=0` and with half its memory already in use;
  each test mutation-checked (plant a wrong lane count, a core overlap, a share above the headroom; the test fails;
  remove the plant).
  Exit: `unit_parallel` with the planner, lane-table and allocation-record cases; legacy identity.
- **Phase 5, the planned path.** Wire `refine3D` (master: plan at the start, admission each iteration, allocation
  records, job descriptions per lane, the master's threads and cores per phase) and the workers (budgets from the
  record, decision 13) and `solve3D` (caps and `nparts=0` to each stage; the final reconstruction child gets the
  master's allocation).
  Exit: section 6's planned runs, the dell's checks and the memory stress run; legacy identity.
- **Phase 6, timing and policy.** Section 6's timing rule. Write `doc/policies/resources_policy.md` (the subsystem,
  its records, the kinds of measurement, how a new client adds its estimator), and mark section B of the thread
  budget proposal as moved for this scope. Report in `resources_subsystem_report.md`.
  Exit: the timing verdict recorded either way; the policy page; the report.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/utils/runtime/simple_memory_monitor.f90`, `src/fileio/simple_posix.c`, `src/fileio/simple_syslib.f90` | phase markers with high-water resets and footprint peaks; the macOS node reading; the Linux cgroup reading; the CPU set | 0, 2 |
| `src/main/volume/simple_rec_device_factory.f90`, `simple_rec_device.f90` | the PCG device records MLX's peak in `gpu_traffic` | 0 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90`, `simple_rec3D_exec.f90` | markers (0); size functions of the reprojection model and PCG (3); the planned path: admission, allocation records, job descriptions, the master's threads and cores (5) | 0, 3, 5 |
| `src/main/refine3D/simple_final_rec.f90` | markers at the native box (0); the master's allocation for the final child (5) | 0, 5 |
| the planted-allocation tests' module and tester, in `src/main/resources/` or `src/utils/runtime/` | the capture's tests (new) | 0 |
| `src/main/resources/resources.inf`, `src/main/resources/CLAUDE.md`, `.github/skills/simple-main-resources/SKILL.md` | the folder and its guide (new) | 2 |
| `src/main/resources/simple_node.f90`, `simple_node_tester.f90` | `node` and `allowance` (new) | 2 |
| `src/main/resources/simple_resource_demand.f90`, `simple_refine3D_demand.f90`, `simple_refine3D_demand_tester.f90` | demands and the refine3D estimators (new) | 3 |
| `src/main/resources/simple_resource_plan.f90`, `simple_resource_plan_tester.f90` | the plan, the allocation records and their table tests (new) | 4 |
| `src/main/resources/simple_resource_bench.f90` | the `RESOURCES` records (new, if not in the plan's module) | 3, 4 |
| `src/defs/simple_defs_resources.f90` | reserves, headroom, K, team sizes and saturation (new) | 2–4 |
| `src/main/mlx/simple_gpu_device.f90`, `simple_compute_route.f90` | no probe at `ngpus=0` or `mlx=no`, if needed | 2, 5 |
| `src/main/commanders/simple/simple_commanders_checks.f90` | `info_machine` prints the survey | 2 |
| `src/main/params/simple_parameters.f90`, `simple_parameters_parse.f90`, `simple_parameters_phases.f90` | `ncpus`, `ngpus`, `nparts=0` | 2 |
| `src/main/ui/simple_ui_params_common.f90`, `src/main/ui/simple/simple_ui_refine3D.f90`, `simple_ui_solve3D.f90` | the keys and the help of `nparts` | 2 |
| `src/main/commanders/simple/simple_commanders_refine3D.f90`, `simple_commanders_solve3D.f90` | the master's refusal; the plan at the start | 2, 5 |
| `src/main/volume/simple_reconstructor.f90`, `simple_rec_trail_store.f90`, `src/main/sigma2/simple_sigma2_state.f90` | size functions and their testers' cases | 3 |
| `src/main/strategies/search/simple_matcher_memory.f90`, `simple_matcher_ptcl_io.f90`, `simple_matcher_ptcl_batch.f90` | sizes if needed; the budgets from the allocation record | 3, 5 |
| `src/main/mlx/simple_gpu_budget.f90` | its terms as sizes; divided by the GPU lanes admitted | 3, 5 |
| `src/utils/qsys/simple_qsys_lanes.f90`, `simple_qsys_lanes_tester.f90` | the lane table (new) | 4 |
| `src/utils/qsys/simple_qsys_ctrl.f90`, `simple_qsys_local.f90`, `simple_qsys_env.f90`, `simple_qsys_ctrl_tester.f90` | submission by lane with the allocation record, the cores, the backend check | 2, 4 |
| `src/main/solve/` | caps and `nparts=0` to the stages | 5 |
| `src/main/commanders/test/simple_commanders_test_class.f90`, `src/main/ui/simple_test/simple_test_ui_class.f90` | the new testers in `unit_parallel` | 0–4 |
| `docs/` pages naming `nparts`, `ncunits`, `nthr` or `mlx` for `refine3D`/`solve3D` | the planned path, if needed (skill `simple-docs-site`) | 6 |
| `doc/policies/resources_policy.md` (new), `doc/implementation_notes/planned/thread_budget_and_safety.md`, this note, `resources_subsystem_report.md` | policy, the move of section B, progress, report | all; 6 |

## Progress

(one entry per phase, written by the run, with its block's SIMPLE and mlx-fortran commits)
