# One resources subsystem: what the node has, what a step needs, and the plan made from them

Delivered, 2026-12-14: the run `resources_a` carried the plan out ([report](resources_subsystem_report.md)) and
its work is on master (`39ef204f5`). Still open, in their own note: the planned layout's checks on the M2 and a
Blackwell ([resources_planned_layout_checks.md](../planned/resources_planned_layout_checks.md)).

Prepared on 2026-12-13 as one unattended run on the M5 (arun `resources_a`), in three phases (section 8). Every
decision is ruled. The capture is implemented; the M5 and Dell qualification runs are the run's first work.
The review added decisions 14–19. The plan follows master's head under the 2026-12-13 ruling, "We cannot
freeze. The code is changing too much for that." Decision 14 defines when to repeat a measurement block. Section B of the
[thread budget proposal](../planned/thread_budget_and_safety.md) moves here for `refine3D` and `solve3D`. Depends on: the
[mixed-lanes plan](../rejected/mixed_cpu_gpu_parts.md)'s Phase 2 for the team sizes (validated: no; decision 9 says what runs
without it). The mixed-lanes plan depends on this one from its Phase 1.

After the run (2026-12-14) the planned layout and decision 12's master team were replaced: see section 9 of the
[report](resources_subsystem_report.md) and the [policy](../../policies/resources_policy.md).

## 1. Why

SIMPLE decides cores, memory and devices in at least seven places, each with its own rule. Threads: `NTHR_SHMEM_MAX`
(20, `simple_defs.f90`) in `set_master_num_threads` (six strategies), `REC_MASTER_NTHR_CAP` (32) in
`rec3D_master_nthr`, the class sampler's copy. Memory: `ptcl_buffer_budget` (node memory / `2 × (nparts + 1)`,
counting every part as running at once), `simple_mem_estimator.f90` (queue memory for 2D, power spectra and
scaling only), `gpu_budget` (the card divided by `nparts`), and the Python `memory_estimator.py` and
`hardware_resource_planner.py`, which SIMPLE never reads. None of them knows what another decided, none is checked
against what was measured, and the user supplies `nparts`, `ncunits`, `nthr` and `mlx` by hand. On the M5 the GPU
route of `refine3D` already gains 19–30 % per dense iteration; using the node fully, GPU and CPU together
([mixed lanes](../rejected/mixed_cpu_gpu_parts.md)), needs one owner that knows the node, estimates each iteration's memory and
decides the layout while the run goes, since memory changes with the iterations (band, references, box, sample).

At the start of Phase 0, `simple_node_mem_in_use_bytes` returned -1 on macOS. The master had no named samples,
so an allocation made and released between two 30 s samples appeared only in the lifetime high-water mark.
The PCG device reported no allocator memory. Phase 0 adds the readings needed to attribute these costs.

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
3. **Domain types** (ruled 2026-12-13 as written). Each an encapsulated class named after its module, with `new`/`kill`:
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
4. **Sizes stay with the code that allocates; the subsystem adds them up** (ruled 2026-12-13 as written). A step's estimator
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
5. **Measured peaks** (ruled 2026-12-13, amended; the capture is decision 15). A part's peaks are per phase: the interval
   peaks of its alignment and of its reconstruction from the markers, with its lifetime high-water mark recorded beside
   them (macOS keeps freed memory in the footprint, so the lifetime peak mixes the phases). The master's peak per phase comes from decision 15's markers. Device memory
   is MLX's allocator peak through `gpu_traffic`, for the matcher's device and the PCG device alike.
6. **Safety factor** (ruled 2026-12-13; *measured* within a measurement block, decision 14). S = the largest measured /
   estimated ratio over the block's records per role, times 1.05 (*guessed* headroom), floored at 1.0; only
   verified measurements count. The plan charges S × estimate. If S exceeds 1.5 for a role, the estimate misses a
   term: find it and fix the estimator instead of using that S. The median over-estimate is reported, not gated.
   An unattended run finds and fixes that term itself and stops only when no term explains the excess.
7. **Records** (ruled 2026-12-13 as written). A BENCH family `RESOURCES`: the survey and allowance once per run; per iteration the plan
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
   not run, this plan's Phase 0 runs its decision 7 sweep on bgal. Ruling R10 (2026-12-14): the GPU's two constants
   are the fastest GPU-only layout that uses every core (3 × 10 on the M5), not the GPU's saturation, and are named
   `RES_GPU_ONLY_LANES` and `RES_GPU_ONLY_NTHR`; the one-kind planner uses them for GPU-only plans, and nothing in
   this plan caps a two-kind plan with them.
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
12. **The master's threads** (ruled 2026-12-13 as written; section B of the thread budget proposal, for this scope). On the planned
    path: while parts run, the master's team (its set, the team size of the CPU route); in master-only phases, every
    core of the allowance, capped by the phase's measured saturation where Phase 0 found one (PCG accumulation).
    `set_master_num_threads`, `rec3D_master_nthr` and their caps stay for the legacy path and the other programs.
13. **Budgets** (ruled 2026-12-13 as written; the one owner of the particle buffer's formula on the planned path). `ptcl_buffer_budget`
    returns the lane's host share less its other terms, and `gpu_budget` divides the card by the GPU lanes admitted
    this iteration, both read from the part's allocation record. The legacy path keeps today's formulas.
14. **Measurement blocks, no frozen base** (ruled 2026-12-13). Every number a gate uses (timing spread, S, saturation, team sizes) is measured in a block: one build, its SIMPLE and mlx-fortran commits
    recorded, the control and the candidate both run from that build (the control is the same commit without the
    change, or the legacy path, as the gate says), the control first. A gate judges only runs of its own block. When
    master moves before a phase closes, the phase's block is rerun on the new head; numbers from an earlier build
    are motivation, never a criterion. Each phase's Progress entry names its block's commits.
15. **Capture** (ruled 2026-12-13 as written). Before any number is taken from a run:
    - the master marks each phase of decision 4 with `mem_report` at its start and end, and inside it while its large
      objects are live (after the PCG working set and the accumulators are allocated, before they are released),
      also in the final reconstruction at the native box;
    - monitor startup opens the first interval. A boundary reports the interval that just ended and starts
      the next one. Live and periodic samples observe the open interval. On Linux the monitor preserves the
      lifetime RSS peak across `clear_refs` resets and accounts for a benchmark interval spanning phase
      boundaries. On macOS it reads the footprint and records its lifetime and resettable interval peaks
      when available. Phase 0 checks footprint inclusion of MLX buffers and interval reset on each Metal host;
    - `make_rec_device` takes the pass's `gpu_traffic`, so the PCG device records MLX's peak like the matcher's;
    - the capture is tested before it is used: a planted allocation of known size, made and released between two
      periodic samples inside a marked phase, must appear in that phase's record, by the kind of value the record
      names; a capture that misses it marks that kind unverified on that platform.
16. **Node memory and headroom** (ruled 2026-12-13 as written). Admission reads the current headroom, not a share of the
    total. macOS: memory in use from `host_statistics64` (`HOST_VM_INFO64`): wired + compressor-occupied + internal
    − purgeable pages, what Activity Monitor calls Memory Used. Linux: `MemTotal − MemAvailable`, and for the
    process's cgroup v2 group and each ancestor `memory.max − memory.current` where `memory.max` is set; the headroom
    is the least of them. SIMPLE's master is already resident: the headroom adds its own current footprint back and
    the plan charges the master's estimate once. Phase 0 validates each reading by a planted allocation of known
    size, which must move it by that size within 5 % (*guessed*). The node's peak during a run is the maximum of the
    master's sampler over this reading (a sampled maximum, named so).
17. **A part's allocation** (ruled 2026-12-13 as written). When the controller submits a part to a lane it writes the part's
    allocation record beside its script, named by the part number and iteration: lane kind, threads, cores, host
    share, device share, GPU lanes admitted this iteration and batch. The job description carries `nthr` and `mlx`
    as today; the worker reads the rest from the record by its part number, builds its budgets from it and echoes it
    in its `RESOURCES` record. No new key. The gate: every worker's echoed record equals the master's plan for that
    iteration, including iterations whose admission changed.
18. **Routes** (ruled 2026-12-13 as written). A GPU lane runs `mlx=auto`, a CPU lane `mlx=no`: under `mlx=yes` a refused
    device stops the part (`compute_route`'s `fall_back`), under `auto` the part takes the CPU route. A GPU lane's
    host share covers its CPU route at its threads, so a fallback fits. Phase 2 exercises one real refusal (a device
    budget smaller than the tile, in a scratch patch) and checks the part's fallback, its record and its memory.
19. **Verifying cores and threads** (ruled 2026-12-13 as written). Linux: each worker records its process mask before its
    first parallel region (the launch mask, which must be its lane's set), and during its main compute regions the
    masks of its threads (`/proc/<pid>/task/<tid>/status`, `Cpus_allowed_list`): every thread within the lane's set,
    no two lanes' threads and no master thread on the same core while parts run. Thread cap: every compute region of
    the master and the parts records its start, end and the team size it entered with (`omp_get_num_threads` at
    entry); the largest sum of the teams of regions open at the same time, over all processes, must not exceed
    `ncpus`. Process-table sampling is not used: it misses short overlaps and counts idle runtime threads.
20. **The MLX cache** (ruled 2026-12-13). On Metal the cache of freed MLX buffers counts in the process footprint
    (1.27 GB in a dense worker and 1.70 GB in the native-final master on the M5, bounded only by the 20.9 GiB cap).
    The allocation record sets each process's MLX cache limit through the library's API; the charged device estimate
    is the demand plus that limit, and the `RESOURCES` record reports the cache's size.
21. **Timing on a working machine** (ruled 2026-12-13). Phase 2's timing block runs when the run reaches it, on the
    M5 the maintainer uses, with the load of every run recorded; the verdict states the load it was taken under.

Defaults taken without a question: the names `node`, `allowance`, `demand`, `resource_plan`, the BENCH family
`RESOURCES`, `simple_defs_resources.f90`, the folder guide `simple-main-resources` (a new skill, created in Phase 1),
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

One unattended run on the M5 carries out the plan in three phases, one session continued from phase to phase. The
earlier draft's seven phases map onto them: 0 and 1 are Phase 0, 2 to 4 are Phase 1, 5 and 6 are Phase 2.

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | Measurement and baseline (identical) | Planted-allocation verdicts per platform; the open gaps of the estimate checks attributed; the baseline tables, team sizes and saturation |
| 1 | The subsystem: survey, keys, size functions, estimates, plan, lane table, allocation records (identical on the legacy path) | Fast gate, `unit_parallel`, exact size testers, planner table tests with mutation checks, S per role, `info_machine` on the M5 and the dell |
| 2 | Planned path in `refine3D` and `solve3D` (result-changing on the planned path only), policy and report | Section 6's planned-run, allocation-record, memory-stress and timing gates; the policy page and the report |

## 6. Acceptance

- **Legacy path** (every phase; ruled 2026-12-14). The fast gate and `unit_parallel` pass on the phase's tree.
  Real-data outputs are not compared byte for byte: this plan is about resources, not results, and the base does
  not repeat with several threads (the symmetry-axis search after stage 4), so such a comparison judges nothing.
- **Measurement** (Phase 0, then every run). Every value has its kind or is recorded missing; the gates below that
  need a missing value are unverified.
- **Estimates.** Phase 1: every verified record within S (decision 6). Phase 2: no verified measured peak above
  its charged estimate, on every run.
- **Planned runs** (Phase 2). Complete `solve3D` with `nparts=0` on bgal and strep, seeds 1 and 2, at `ngpus=0` and
  `ngpus=1`, and seed 1 of each at `ncpus=8`: final FSC 0.143 within 3.886–5.022 Å and 2.984–3.710 Å (*measured*: two pooled
  ten-seed CPU profiles widened by one shell, [tile pipeline report](mlx_backend_tile_pipeline_report.md); the
  block's controls must fall inside them, or the bounds are re-derived from the block's controls first); the
  thread cap of decision 19 at `ncpus=8`; at `ngpus=0` no `gpu_device` made and no GPU call; routes and allocation
  records as planned (decisions 17, 18); one refused device falling back (decision 18). On the dell, bgal and strep seed 1 at
  `ngpus=0`, once without binding variables and once with `OMP_PROC_BIND=close OMP_PLACES=cores` in the starting
  shell, with decision 19's core checks.
- **Memory stress** (Phase 2). The export gate (`~/data/exp_gate_FlhB`, all 162,408 particles, `nsample=10000`,
  `mskdiam=155`, the project built as in the mixed-lanes plan's Phase 0) completes one planned `solve3D` with the
  node's sampled peak (decision 16) below 90 % of physical memory and no verified record above its charged
  estimate. Run only once Phase 0 has validated the node reading on the M5.
- **Timing** (Phase 2; decision 21). In one block, three alternating pairs of the planned layout and the best
  legacy layout on bgal and strep: the spread is the legacy runs' largest minus smallest median dense-iteration
  wall over their mean; the planned layout's median dense-iteration wall is within that spread of the legacy
  layout's, or faster. The verdict names the load it was taken under.

## 7. Common rules and stop conditions

- No new parameter beyond `ncpus`, `ngpus` and `nparts=0`; a layout forced for a measurement is a scratch patch,
  never a key; no tolerance relaxed; `scripts/align_fortran_decls.py` on every touched `.f90`. Code comments are
  self-contained: none cites this plan, a decision, a section or another document.
- Testers go into the existing `unit_parallel` suite (the CTest budget stays).
- The file table guides the work; it is not a list of reasons to stop. A file the work needs beyond its rows (a
  registry entry, a UI help string, a tester, a skill, a documentation page, a size function beside its allocation)
  is edited and recorded in Progress with its reason.
- A bound that was not measured before the run (a tolerance, a margin, a team size, a wait) is set by the run:
  measured, frozen where it is a tolerance at about three times the measured spread, and recorded in Progress with
  its origin. It is never a stop.
- An estimate that misses (S above 1.5 for a role, or in Phase 2 a verified peak above its charged estimate) is a
  missing term: find it, give it a size function beside its allocation (decision 4) with an exact tester, and rerun
  the records that judged it.
- Real-data runs are the ones section 8 lists and no more. A run that fails for a reason of the machine (disk, a
  process of the maintainer's) is repeated once in a fresh folder, and both are kept.
- Timing follows decision 21: the load of every run recorded, compared layouts in alternating order,
  per-iteration medians beside sums. A number judges only runs of its own block (decision 14).
- The dell is reached over ssh from the M5, its sources copied by `git archive` into the run's own folder there
  (never `~/src/SIMPLE` on the dell). If it is unreachable, or busy for an hour, its checks are recorded as open
  for the maintainer; that is not a stop.
- Stop only for: a fast-gate or legacy-path unit test that fails and that undoing the phase's last change does
  not fix; a gate no ruling waives that cannot be made to pass; a planned run whose final FSC 0.143 falls outside
  its range on its rerun; a change needed outside SIMPLE (mlx-fortran, Homebrew, the system).
- Gates no ruling waives: the planted-allocation tests on the M5, the exact size testers, the
  estimate gate of Phase 2, the allocation-record gate, the fast gate.

## 8. Phases

The M5 runs every phase; the dell runs Phase 0's Linux capture tests, Phase 1's survey and gate and Phase 2's
Linux checks. Every real-data run is `solve3D` (or `refine3D` where a phase says so) from the inputs of
`~/data/README.md`, `SIMPLE_SEED=1` unless a seed is named, `memreport=yes`, and records its load.

- **Phase 0, measurement and baseline** (the earlier Phases 0 and 1).
  - The heads: SIMPLE and mlx-fortran commits, the machine, MLX's version, the load. The base tree (the run's
    launch) is built and kept for every block's control.
  - Sensors (decisions 15, 16): on the M5 `unit_parallel suite=memory_capture` and `gpu_route
    suite=pcg_reconstruction` with their planted allocations; on the dell the host test, and again inside a
    finite cgroup v2 scope (`systemd-run --user --scope -p MemoryMax=2G`) if the dell offers one.
  - The capture's remaining pieces: decision 15's master markers that are still missing, decision 5's per-phase
    part peaks, and the MLX cache's size in the BENCH records of the matcher and the PCG device (decision 20's
    reading).
  - The open gaps of "Worker and native-final estimates against measured bytes": the native-final worker's
    0.52 GB, the partial reconstruction's 116 MB at box_crop 108, the two-batch parts' extra and the Metal
    allocator's excess over the resident set, each split by markers on the smallest run that resolves it and
    attributed to an allocation, or recorded as unexplained with what was tried.
  - The block (decision 14): bgal and strep `nparts=3 nthr=10 mlx=yes`, the base tree and the phase's tree once
    each (four runs; Phase 0's block ran six, with a second base run); their records give per role and dataset
    the peak memory of every iteration and master phase with its spread within each stage.
  - The export gate (`~/data/exp_gate_FlhB`), once Phase 0 has validated the node reading on the M5: its project
    built in the run folder as the mixed-lanes plan's Phase 0 says, one legacy `solve3D` at `nparts=3 nthr=10
    mlx=yes nsample=10000 mskdiam=155` for its memory table.
  - Team sizes and saturation (decision 9; the mixed-lanes plan's Phase 2 has not run): on bgal, the
    homogeneous layouts 3 × 10, 6 × 5 and 10 × 3 on each route, one GPU lane at 10, 20 and 30 threads and one at
    one thread (ten runs); the PCG accumulation wall at 4, 8, 16 and 30 master threads from bgal's final
    reconstruction (scratch patch for the thread count).
  - Exit: a verdict per planted allocation and platform; each gap attributed or marked unexplained; the
    memory tables; team sizes and saturation in `src/defs/simple_defs_resources.f90`'s proposed values.
- **Phase 1, the subsystem** (the earlier Phases 2 to 4).
  - The folder `src/main/resources/` with `resources.inf`, `CLAUDE.md` and the skill `simple-main-resources`;
    `node` and `allowance`; `info_machine` prints the survey and the allowance; `ncpus`, `ngpus` and `nparts=0`
    parsed, in the UI and refused as decision 8 says (`nparts=0` stops with "not yet").
  - Decision 4's size functions beside their allocations, each with an exact tester at two sizes; `demand` and
    `simple_refine3D_demand.f90`; the `RESOURCES` records on the legacy path (estimates and measured values).
  - `resource_plan` (decisions 9–13, 17, 20) and the lane table in `src/utils/qsys`; `qsys_ctrl` writes a
    part's script and allocation record when it submits it to a free lane. Table tests on synthetic allowances:
    the M5 (30 cores of two kinds, 96 GB shared with the GPU), the Blackwell workstation (96 cores, 47.8 GiB
    card), a 16-core 64 GB Linux box without GPU, each also with `ncpus=8`, `ngpus=0` and half its memory in use;
    each test mutation-checked (plant a wrong lane count, a core overlap, a share above the headroom; the test
    fails; remove the plant).
  - The block: the four runs of the block (base and this phase's tree); S per role from its records (decision 6).
    The dell: its Linux gate and `info_machine`.
  - Exit: fast gate (including `guide_imports`), `unit_parallel` with the survey, size, planner, lane-table and
    allocation-record cases; every verified record within S; S per role, the median over-estimate and the
    largest term per role in Progress; `info_machine` on the M5 and the dell; no `gpu_device` made at `mlx=no`.
- **Phase 2, the planned path, verification and report** (the earlier Phases 5 and 6).
  - Wire `refine3D` (master: plan at the start, admission each iteration, allocation records, job descriptions
    per lane, the master's threads and cores per phase), the workers (budgets and the MLX cache limit from the
    record, decisions 13 and 20) and `solve3D` (caps and `nparts=0` to each stage; the final reconstruction's
    child gets the master's allocation).
  - The runs: section 6's planned runs (bgal and strep, seeds 1 and 2, `ngpus=0` and `ngpus=1`; bgal and strep
    seed 1 at `ncpus=8`; ten runs), one refusal on bgal (decision 18, a scratch patch), the memory stress on the
    export gate, the timing block (three alternating pairs of the planned layout and the best legacy layout from
    Phase 0, on bgal and strep; twelve runs), and on the dell bgal and strep seed 1 at `ngpus=0`, once without
    binding variables and once with `OMP_PROC_BIND=close OMP_PLACES=cores` (decision 19's core checks).
  - The block: the four runs of the block (base and the final tree).
  - `AI_notes/policies/resources_policy.md` (the subsystem, its records, the kinds of measurement, how a new client
    adds its estimator); section B of the thread budget proposal marked as moved for this scope; the `docs/`
    pages that name `nparts`, `ncunits`, `nthr` or `mlx` for `refine3D`/`solve3D`; the report
    `resources_subsystem_report.md` beside this plan.
  - Exit: section 6's gates (planned runs, estimates, memory stress, timing verdict either way), the
    allocation-record gate, the dell's checks or their record as open, the fast gate on a Release
    build with MLX and one without, the policy page and the report.

### File table

Phases are those of section 8. The rows name the intended files; the folder rows at the end cover what section 7
allows beyond them (markers, readings and size functions beside their allocations, testers, registries, help
strings, skills and pages).

| File | What | Phases |
| --- | --- | --- |
| `src/utils/runtime/simple_memory_monitor.f90`, `src/fileio/simple_posix.c`, `src/fileio/simple_syslib.f90` | phase markers with high-water resets and footprint peaks; the macOS node reading; the Linux cgroup reading; the CPU set | 0, 1 |
| `src/utils/runtime/simple_memory_monitor_tester.f90` | planted allocations, interval and lifetime peaks, node and cgroup readings | 0 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90`, `simple_rec3D_exec.f90` | markers (0); size functions of the reprojection model and PCG (1); the planned path: admission, allocation records, job descriptions, the master's threads and cores (2) | 0, 1, 2 |
| `src/main/refine3D/simple_final_rec.f90` | markers at the native box (0); the native final's `RESOURCES` record (1); the master's allocation for the final child (2) | 0, 1, 2 |
| `src/main/volume/simple_rec_device_factory.f90`, `simple_rec_device.f90`, `src/main/volume/mlx/simple_rec_device_mlx.f90` | the PCG device's allocator peak and cache size (0); its cache limit from the allocation record (2) | 0, 2 |
| `src/main/pftc/mlx/simple_pftc_refs_mlx.f90`, `src/main/mlx/simple_gpu_traffic.f90` | the matcher device's cache size in its records (0); its cache limit from the allocation record (2) | 0, 2 |
| `src/main/pftc/mlx/simple_pftc_tile_mlx.f90`, `simple_pftc_view_device_mlx.f90`, `src/main/mlx/simple_gpu_traffic_tester.f90` | the matcher devices note the MLX cache beside their allocator peak, and its tester (added in Phase 0: the notes are made there) | 0, 2 |
| `src/main/opt/simple_pcg_solver.f90`, `src/main/strategies/search/simple_matcher_refvol_utils.f90` | sample the live PCG vectors and reprojection model before teardown | 0 |
| `src/main/opt/simple_pcg_solver.f90`, `src/fileio/simple_stack_read_session.f90` | the host work vectors of a solve and the read session's prefetch window as sizes the allocations share (added in Phase 1) | 1 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90`, `simple_matcher_3Drec.f90` | the trace's records (0); the part's `RESOURCES` record (1); the part's allocation record read and echoed (2) | 0, 1, 2 |
| `src/main/commanders/test/simple_commanders_test_highlevel_cont.f90` | final benchmark uses the process-wide RSS counter owner | 0 |
| `src/main/resources/` | the folder: its description file and folder guide import, `node` and `allowance`, `demand`, the refine3D estimators, `resource_plan`, the `RESOURCES` records, their testers (new) | 1, 2 |
| `.github/skills/simple-main-resources/SKILL.md` | the folder guide (new) | 1, 2 |
| `src/defs/simple_defs_resources.f90` | reserves, headroom, K, team sizes and saturation (new) | 0, 1, 2 |
| `src/main/mlx/simple_gpu_device.f90`, `simple_compute_route.f90` | no probe at `ngpus=0` or `mlx=no`, if needed | 1, 2 |
| `src/main/commanders/simple/simple_commanders_checks.f90` | `info_machine` prints the survey | 1 |
| `src/main/params/simple_parameters.f90`, `simple_parameters_parse.f90`, `simple_parameters_phases.f90` | `ncpus`, `ngpus`, `nparts=0` | 1, 2 |
| `src/main/ui/simple_ui_params_common.f90`, `src/main/ui/simple/simple_ui_refine3D.f90`, `simple_ui_solve3D.f90` | the keys and the help of `nparts` | 1, 2 |
| `src/main/commanders/simple/simple_commanders_refine3D.f90`, `simple_commanders_solve3D.f90` | the master's refusal (1); the plan at the start (2) | 1, 2 |
| `src/main/volume/simple_reconstructor.f90`, `simple_rec_trail_store.f90`, `src/main/sigma2/simple_sigma2_state.f90` | size functions and their testers' cases | 0, 1 |
| `src/main/strategies/search/simple_matcher_memory.f90`, `simple_matcher_ptcl_io.f90`, `simple_matcher_ptcl_batch.f90` | markers for the batch gap (0); sizes (1); the budgets from the allocation record (2) | 0, 1, 2 |
| `src/main/pftc/simple_polarft_calc.f90`, `simple_polarft_core.f90`, `simple_polarft_shiftmap_tester.f90` | the reference bank's size beside its allocation and its exact test (added in Phase 1: the bank is the master's reprojection model and the parts' references) | 1 |
| `src/main/mlx/simple_gpu_budget.f90` | its terms as sizes (1); divided by the GPU lanes admitted (2) | 1, 2 |
| `src/utils/qsys/simple_qsys_lanes.f90` | the lane table (new) | 1, 2 |
| `src/utils/qsys/simple_qsys_ctrl.f90`, `simple_qsys_local.f90`, `simple_qsys_env.f90` | submission by lane with the allocation record, the cores, the backend check | 1, 2 |
| `src/main/solve/` | caps and `nparts=0` to the stages | 2 |
| `src/main/strategies/search/`, `src/main/strategies/parallelization/`, `src/main/volume/`, `src/main/mlx/` | markers, readings and size functions beside their allocations where the work finds them (decision 4, section 7) | 0, 1, 2 |
| `src/main/commanders/test/`, `src/main/ui/simple_test/` | the new testers' registration in `unit_parallel` | each |
| `docs/` | pages naming `nparts`, `ncunits`, `nthr` or `mlx` for `refine3D`/`solve3D` (skill `simple-docs-site`) | 2 |
| `AI_notes/policies/resources_policy.md` | the policy page (new) | 2 |
| `AI_notes/policies/README.md` | the policy page's row in the index of policies (added in Phase 2) | 2 |
| `AI_notes/notes/completed/resources_subsystem.md`, `resources_subsystem_report.md`, `thread_budget_and_safety.md` | progress, the report, the move of section B | each |
| `AI_notes/notes/README.md` | the plan's row | 2 |
| `AI_notes/specification/code_base_map.md` | the constants module's description line, regenerated after ruling R10's renaming (added in Phase 2) | 2 |

## Progress

### Phase 0 · capture implemented, target measurements pending

The M2 Ultra development build used SIMPLE `8de9383d68f20e023886a09e783f43f3df1edc88` with the capture
changes and mlx-fortran `f0c2ac227fdaf72b4ca0f1fa13e2dff04c67b04c`. The CPU-only hans-box build used the
six capture and unit-test files over `8327fdef7df2794ec1ed81604f09407c8706d82b`. These are development
measurements. The M5 control and candidate and the Dell qualification each need their own recorded build.

| M2 test | Known allocation | Observed increase |
| --- | ---: | ---: |
| Touched anonymous pages, released before the closing marker | 268,435,456 B | Live footprint and closing interval peak both rose 268,583,128 B. The next interval returned to baseline. |
| Node memory in use during the same allocation | 268,435,456 B | 272,203,776 B (1.40% above the plant). Available headroom fell by the same amount. |
| Three MLX buffers with the host inputs already resident | 170,459,136 B | Active allocator bytes were 170,459,136. Footprint rose 170,557,584 B (0.058% above the plant). |

The M2 answers both Metal capture questions. The footprint includes the planted MLX buffers, and the
interval footprint peak resets to baseline after release. The M5 run will check these properties on that machine.

The M2 passed the revised capture test (15 checks), the PCG GPU route (45 checks), `unit_parallel` (299 checks),
`forked_process` (40 checks), the `solve3D_addon` integration and the 15-entry fast gate. The CPU comparison
reported a missing allocator peak. The GPU reconstruction at box 64 reported a 163,381,780 B allocator peak.
The revised tests verify lifetime RSS and macOS lifetime footprint after release and reset. The PCG test
reports the MLX footprint comparison directly. On george-box (RTX PRO 5000 Blackwell) the Linux capture
passed 17 checks, including resets inside overlapping benchmark and monitor intervals. CUDA PCG passed all
43 checks. Two box-64 runs reported allocator peaks of 170,934,296 B and 163,381,792 B.

On hans-box the 268,435,456 B plant raised live RSS and the closing interval RSS high-water mark by
268,996,608 B. Node memory in use rose 270,196,736 B (0.66% above the plant). The next interval excluded the
released pages. The dedicated test passed all 10 checks, `unit_parallel` passed and all 15 fast suites passed. The machine
reported `no_v2`. Five separate filesystem fixtures exercised a finite parent, a tighter child, an over-limit
parent, an unlimited tree and unreadable usage. Live finite cgroup headroom still needs qualification.

A scratch copy of an M2 bgal project exercised the worker trace with `nparts=3 nthr=10 mlx=yes`, a 5% sample,
200 directions and a 12 Å low-pass. Each matcher took the GPU route, received a 53,429,392,725 B device share
and used a 1,073,741,824 B tile. The raw workers use the host accumulation implementation. The box-256 master reported
a PCG allocator peak of 9,826,207,752 B in both the dense iteration and the standalone native reconstruction.
The end-to-end add-on test separately exercised the `solve3D` final entry point. The M5 replay uses its saved
last-stage sampling and search settings.

| Part | Matcher batch | Buffer budget (B) | Matcher allocator peak (B) | Worker lifetime RSS (B) | Standalone native worker batch | Native worker lifetime RSS (B) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 67 | 25,479,532,800 | 352,111,756 | 1,606,172,672 | 35 | 1,463,517,184 |
| 2 | 76 | 25,471,515,904 | 365,141,016 | 1,605,156,864 | 38 | 1,467,990,016 |
| 3 | 71 | 25,475,911,424 | 363,600,936 | 1,611,612,160 | 38 | 1,496,875,008 |

Each boundary row's interval peak covers the time **since the preceding boundary** in the same process and run.
Use the largest of the constituent intervals for an enclosing phase such as assembly with NU. A live or periodic
row leaves the interval running. Use the worker's finish row for lifetime RSS, the master's sampled maximum for
node memory, and the `PCG ALLOCATOR PEAK` line or BENCH allocator field for device memory. Missing byte counts
are `-1`. In the cgroup column, `-1` also represents the absence of a finite restriction. Consult `cgroup_kind`
to distinguish `unlimited`, `no_v2`, `not_applicable` and a failed reading (`missing`). Raw available headroom
in Phase 0 is the minimum of available node memory and visible finite cgroup headrooms. Reserves and the
master's resident credit belong to the later allowance.

#### Runs for the maintainer

Superseded on 2026-12-13: the unattended run's Phase 0 (section 8) takes these runs on the M5 and the dell.

1. **M5 controls first.** Record the SIMPLE and mlx-fortran commits, Release build settings, machine and load.
   On the unmodified build, use the bgal and strep inputs in `~/data/README.md` and their saved `solve3D`
   commands. The earlier M5 run kept its real-data runs under `~/agent_runs/mlx_backend_d/scratch/keep/real/`.
   Run each recipe twice from fresh identical inputs, in separate directories, with `SIMPLE_SEED=1`,
   `nparts=3 nthr=10 mlx=yes memreport=yes`. Keep the final result project and its `rec_final_state01_{even,odd}.mrc` siblings.
2. **Build the candidate and qualify the sensors on each idle host.** Apply the capture patch on the same
   SIMPLE revision as the controls. Use the same Release build recipe on the M5 and a CPU build on the Dell.
   From the checkout root, with tests installed, run the following in Bash. Each host writes a fresh results
   directory and preserves its CSVs and logs.

   ```bash
   source build/add2.bashrc
   capture_dir=$(mktemp -d "$PWD/phase0-capture.XXXXXXXX")
   cd "$capture_dir"
   set -o pipefail
   simple_test_exec test=unit_parallel suite=memory_capture memreport=yes nthr=1 | tee host.log
   ```

   On the **M5**, also run `simple_test_exec test=gpu_route suite=pcg_reconstruction mlx=yes memreport=yes nthr=4 | tee gpu.log`.
   Keep the logged MLX footprint inclusion verdict, plant size and the two `pcg.plant.begin` and `pcg.plant.live`
   footprint rows. On the **Dell**, run the host test in a cgroup v2 scope with a finite memory limit if available
   (for example `systemd-run --user --scope -p MemoryMax=2G "$SIMPLE_PATH/bin/simple_test_exec" test=unit_parallel suite=memory_capture memreport=yes nthr=1 | tee cgroup.log`).
   Qualifying a finite limit needs a `finite` row and the observed headroom change. `no_v2`, `unlimited` and
   `missing` leave that measurement open.
3. **M5 trace and identity.** Replay the input to bgal's last dense stage with the saved stage settings and
   `prg=refine3D maxits=1 nparts=3 nthr=10 mlx=yes memreport=yes`. Run each full seed-1 candidate with the
   controls' recipe and telemetry enabled. Capture the native-box final from the full bgal candidate. Keep the
   invocation, master and part logs, `memory_usage_*.csv`, `BENCH/` and any retained worker scripts from both the
   replay and the final. Join the matcher records to CSVs by PID and to the launch by iteration and part.
   For each dataset run the following from the candidate checkout with the three result project paths.

   ```bash
   python3 scripts/memory/compare_resource_identity.py "$control1" "$control2" "$candidate"
   ```

Return the two identity tables and the trace and sensor files. The M5 and Dell results, the real-data trace
table and the legacy identity verdict are the outstanding Phase 0 gates before baseline collection.

### Estimate checks from existing records

The M2's three dense workers had host buffer budgets totalling 76,426,960,128 B and GPU shares totalling
160,288,178,175 B. The combined 236.72 GB exceeds the machine's 206.16 GB of unified memory by 30.56 GB
(14.8%), before accounting for the master. The workers' individual lifetime RSS peaks were 1.61 GB and their
allocator peaks were 0.35–0.37 GB. These peaks can overlap on Metal. Phase 1 should compare estimates with the
corresponding measured allocations and count shared memory once.

| Existing estimate | Comparison with measured bytes | Finding |
| --- | --- | --- |
| Host particle slab at box 256, four bytes per pixel | For 67, 76 and 71 particles the predictions were 17,563,648, 19,922,944 and 18,612,224 B. All three matched the filled buffer and the particle bytes requested. | Exact for the slab payload in these workers. The host matcher context and reconstruction need their own terms. |
| PCG device allowance, 128 B per padded voxel | At native box 64 the 256 MiB allowance covered 155.8 MiB on Metal and 155.8–163.0 MiB on Blackwell CUDA. At native box 256 the 16 GiB allowance covered 9.15 GiB on Metal. | The allocator used 57–64% of the allowance in these cases. This checks device memory only. |
| Published Python `solve3D` host model | The archived M2 bgal `25_solve3D` run had 5,513 project rows, 4,274 searched, `nsample=10000`, box 256, 1.275 Å/pixel, a 180 Å mask, one state, four parts and six worker threads. Even using all 5,513 rows the raw fit gave 7.95 GiB and the recommendation 10 GiB. The archived master peak plus the largest four distinct worker-PID peaks was **at least 17.58 GiB**. | The recommendation underestimates its own process-tree target on this run. The box, mask and particle count exceed the model's calibration range. The individual peaks can occur at different times. |

The archived host comparison uses the maximum master RSS in `BENCH/REFINE3D_STRATEGY_BENCH.txt` and the
maximum RSS per worker PID across both the matcher and reconstruction BENCH files, then takes the largest four.
These archived comparisons establish scope and identify a shortfall. They do not establish a safety
factor or a total host requirement for the planned allocator.

### Dense worker and native final on the M3 Pro

One bgal worker reached **1.51 GiB** at working box 120. The native-box-256 CPU final reached **6.23 GiB**
in the master. At box 128 a complete Metal final reached **2.20 GiB** in the master. These are macOS physical
footprints for individual processes. The M2's native-box-256 Metal measurement covers the device allocator only.

The M3 Pro has 18 GiB of unified memory and 11 CPU cores. The Release build used SIMPLE `65fe06d35` with
the worker instrumentation and mlx-fortran `f0c2ac2`. The October bgal archive's last dense stage was stage 4.
The replay used the copied `4_solve3D_cavgs/pft_io.simple` and stage-3 half maps from `5_solve3D`, with
`D2`, a 180 Å mask, 1.275 Å/pixel, `lp=9.066666603 trs=4.411764622 refine=prob`, and a fresh sigma2 bootstrap.
With `SIMPLE_SEED=1 maxits=1 nparts=3 nthr=10 mlx=yes memreport=yes`, all three workers used Metal.
Each searched 1,494 particles in three batches of 498. There were 1,000 directions, one state and 5,513
project rows. The native CPU benchmark used the final bgal project and all 4,482 active particles with
`test=cont_refine3D_bench suite=final`, C1, a 120 Å mask, `automsk=no ml_reg=yes`, and five cold iterations.
The smaller Metal final used an 80-particle C1 fixture with native box 128, working box 64 and two parts.
At box 256 the device admission test requests 16 GiB. The M3 offers about 9.3 GiB after the runtime reserve.

**How to read the table.** Predicted bytes sum the listed coexisting payloads. Measured bytes come from
the indicated process and instrument. The last column gives measured minus predicted. A peak compared with
a named checkpoint leaves later temporaries and allocator retention in the residual. The live rows compare
arrays with the footprint at the marker itself. On this M3, a 170,459,136 B MLX plant raised footprint by
170,557,584 B. Each Metal process peak therefore includes its device allocations once. Device rows give a
second view of that same memory. The host pipeline budget, slab budget, device share and tile limit overlap.

| Role and phase | Predicted B | Measured B | Measurement kind | Meas./pred. | Budget or cap B | Difference and attribution |
| --- | ---: | ---: | --- | ---: | --- | --- |
| Dense worker 3, alignment through teardown | 1,074,155,584 | 1,624,852,160 | Interval footprint peak | 1.51 | Pipeline 2,415,919,104 · slab 1,904,651,088 | 550,696,576 unexplained after matcher context, shift work, slab, read window and packed Metal references. |
| Dense worker 3, Metal scoring | 226,240,000 | 360,796,524 | MLX allocator peak | 1.59 | Share 472,449,024 · tile 236,224,512 | 134,556,524 above the resident reference tiles. Particle tiles, screening and draw intermediates share this pool. The split is unmeasured. |
| Same worker, raw accumulation at 120 | 464,854,492 | 1,569,310,424 | Interval footprint peak after alignment | 3.38 | Plane-value chunk 268,435,456 | 1,104,455,932 unexplained against live payload. The process already carried 1,447,233,144 B at teardown. The new interval rose 122,077,280 B above that reading. |
| Native raw worker 1, box 256 | 1,751,324,548 | 1,757,954,048 | BENCH process lifetime RSS peak | 1.004 | Plane-value chunk 268,435,456 | 6,629,500 net unexplained. Includes one half accumulator, batch and prefetch window. RSS measures resident pages and can omit allocated pages. |
| Native master 256 CPU, both raw accumulators | 2,174,234,648 | 2,430,863,712 | Live footprint at `assembly.accumulators.live` | 1.12 | — | 256,629,064 unexplained after both padded halves, envelopes, windows and lookup tables. |
| Same master, full-box PCG | 3,231,199,256 | 3,675,245,808 | Live footprint, second `pcg.vectors.live` | 1.14 | — | 444,046,552 unexplained with both five-thread solves active. |
| Same master, spherical PCG for the base pair | 4,314,378,264 | 5,342,876,040 | Live footprint, second base vector marker | 1.24 | — | 1,028,497,776 unexplained after including raw densities and unmasked RHS retained for regularization. |
| Same master, whole native final | 4,314,378,264 | 6,691,083,616 | `final.native.begin` to `end`, interval footprint peak | 1.55 | — | 2,376,705,352 unexplained against the base-PCG subtotal. The peak was later, after the base vector markers. |
| Native master 128 Metal, both raw accumulators | 275,126,296 | 1,107,690,528 | Live footprint at `assembly.accumulators.live` | 4.03 | — | 832,564,232 unexplained after host reduction arrays. This process also ran the working-grid iteration. |
| Same master, spherical PCG for the base pair | 474,093,592 | 2,248,378,072 | Live footprint, second base vector marker | 4.74 | Device 2,147,483,648 | 1,774,284,480 unexplained after both host jobs and a single resident device solve. |
| Same master, whole native final | 474,093,592 | 2,358,675,256 | Native interval footprint peak | 4.98 | Device 2,147,483,648 | 1,884,581,664 unexplained against the base-PCG subtotal, including later ML/filter work and retained allocations. |
| Native PCG device, 128 M3 | 134,742,016 | 1,265,632,276 | MLX allocator peak | 9.39 | 2,147,483,648 | 1,130,890,260 above the resident set. The padded FFT and transient MLX graphs run here. Per-operation bytes remain unexplained. |
| Native PCG device, 256 M2 | 1,075,838,976 | 9,826,207,752 | Archived MLX allocator peak | 9.13 | 17,179,869,184 | 8,750,368,776 above the resident set, with the same attribution limit. Combined native Metal footprint at 256 is open. |

**Dense alignment.** The reprojection header records 100 polar samples, shells 2–36 and 1,000 references.
The two complex-float reference banks extend through interpolation shell 60. Their payload is
`16 × 1000 × 100 × 59 = 94,400,000` B. The two-parity memo has shape `(70,101,1000,2)` at eight bytes
per element, or 113,120,000 B. The batch contributes 536,984 B per slot, from the complex polar image and
real CTF (70,800), six complex memo planes (169,680), shell sums and bookkeeping (312), the padded
native input image (264,192), and candidate staging (32,000). Part 3 has 1,875 partition rows. Adding
382,464 B of pass staging, 960,000 B for row spectra, 13,387,520 B of estimated thread scratch and
21,600,000 B of block work gives the BENCH pipeline context of 511,268,016 B. This is a model readout.
The block workspace in `simple_polarft_block:new_block_work` also holds 16 double-precision normalizers
per thread. The corrected `matcher_block_kernel_bytes` includes those 1,280 B at ten threads.
The 64-box working pass of the smaller fixture provides a second shape check. With 48 polar samples,
30 scored shells, 31 interpolation shells, 100 references, four threads and 40 slots, the two host reference
terms are 2,380,800 and 4,704,000 B. Including that pass's continuous-view volumes and pose staging gives
29,537,024 fixed bytes plus 158,904 B per slot, recovering the 35,893,184 B BENCH context. Its filled
cropped slab also matches `4 × 64² × 40 = 655,360` B.

The model needs additional arrays during the fill. The three grids (disk, window, centring) have respectively
7/24/23, 2/7/10 and 6/20/21 radii/directions/maximum harmonic order, with 17, 17 and 14 active shells.
`simple_polarft_shiftrows:setup_shiftrows` keeps the shifted copies, bank, reference tile, two rotation rows
and accumulators for all ten threads. A map has `1 + (radii−1) × directions` distinct shifts rounded up to
16 for the copy bank. The three workspaces occupy 53,350,880, 13,791,200 and 33,183,200 B. A fresh one-iteration
replay measured the six allocated array extents over all maps and threads. The new `fill shift row work (bytes)`
field gave exactly 100,325,280 B in all three BENCH records. The largest alignment footprint was 1,612,760,696 B,
0.74% below the first replay. The per-thread
FFT grids, spectra, harmonic sums and weights in `simple_polarft_shiftmap:new_shiftmap` add 16,050,160 B
over those maps. The cropped float slab is `4 × 120² × 1494 = 86,054,400` B. The stack reader requests
`min(2 × 498 × 4 × 256², 128 MiB) = 134,217,728` B for read-ahead. The two packed device banks occupy
226,240,000 B (reference tiles of width 250). The one-half host upload buffer is released before scoring.
The stack reader and polar calculator release their work at the end of alignment. The cropped records
survive into reconstruction, which reports 1,494 buffer hits and zero stack requests.

**Reconstruction shapes.** For these even boxes let `c` be the reconstruction side, `U=4c³` one native
real volume, `I=4(c+2)c²` an in-place native FFT image, `H=4(c+1)(2c)²` a packed real diagonal,
`D=4(c+4)(2c)²` a raw real density with the Kaiser–Bessel guard rows, and `L=12(c+1)²` the three plane
lookup tables. At 128 and 256 the respective `(U,H,D)` values are (8,388,608, 33,816,576, 34,603,008)
and (67,108,864, 269,484,032, 272,629,760) B. The complex RHS accumulator takes `2D`.

- **Raw worker.** `simple_rec3D_exec` processes one half at a time. The raw operator, two envelopes
  and lookup tables take `3D+2U+L`. Add ten observation images of `4(c+2)c` B, 500 native 256-box input
  images, 500 complex Fourier planes of `8(c+1)²` B and the `simple_reconstructor:accumulate_walk`
  chunk of `L × min(500, floor(268435456/L))` B. The dense worker also retains the cropped slab.
  Native part 1 has 743 even and 751 odd rows. Its larger second batch requests a 131,596,288 B read
  window for 251 float images at twice their on-disk size. Its lifetime RSS leads the three parts.
- **Native master.** `simple_rec3D_exec` reduces both halves into `2(3D+4U+L)` bytes. Finalization folds
  and releases the complex RHS, then builds Khat and the preconditioner. The full-box CPU solve holds
  `2(8U+4H+L)` bytes including four native `simple_pcg_solver` work vectors per half and an in-place
  padded FFT image of `2H` per half. The spherical pair adds the window, mask, unmasked RHS and saved
  raw density per half plus the two native mask images kept by `simple_final_halfmaps`, giving
  `2(11U+4H+D+L)+2I`. Regularization consumes the saved density and uses a packed ML prior, a shrink
  diagonal, filtered-volume temporaries and the prior-free maps. The 1 s telemetry leaves their individual
  contributions at the later peak unresolved. The CPU master's lifetime RSS was 5,344,739,328 B.
- **Metal master.** Both host half-jobs persist while the device solves them sequentially. The spherical
  host subtotal is `2(7U+2H+D+L)+2I`. `simple_rec_device_factory:plan_rec_fft` models one device's
  resident vectors, envelope, mask and packed diagonals as `8U+2H`. MLX can alias vectors and retains
  temporary storage for the padded FFT graph. As a separate check on *peak* demand, scaling the box-64
  M3 allocator reading of 163,381,776 B by voxel count predicts 1,307,054,208 B at 128 (observed/predicted
  0.968). Scaling the measured 128 peak predicts 10,125,058,208 B at 256 on the M2 (0.970). This
  cross-size check applies to allocator bytes only.

The dense numbers above join `REFINE3D_BENCH_PART3` and `REC3D_BENCH_PART3` to PID 56751. The three
workers' alignment footprint peaks were 1,592,854,208, 1,587,955,392 and 1,624,852,160 B. Their largest
lifetime RSS was 1,081,868,288 B in part 2. The native master CSVs were PIDs 56897 (CPU) and 57276 (Metal).
The Blackwell box-64 CUDA allocator observations above have no matching dense bgal host RSS trace here.
Simultaneous box-256 Metal host/device attribution and a Blackwell host RSS trace remain open.

### Worker and native-final estimates against measured bytes (M5, 2026-12-13)

The M3 Pro section above replays one dense iteration; this one runs whole bgal `solve3D` runs on another machine,
so its shapes, particle counts and final settings differ and its rows do not compare one for one with those.

The runs used the M5 Ultra (96 GB) with SIMPLE `65fe06d35` plus this change's working-tree edits (each
directory's `run_info.txt` lists them). All runs were full bgal `solve3D` with `SIMPLE_SEED=1`,
`nsample=1500 mskdiam=180 pgrp=d2 pgrp_start=c1 nparts=3 nthr=10 memreport=yes`. They took about 3.5 min on
Metal and 4 min on the CPU. The run directories under `~/agent_runs/resources_memtrace/` are `bgal_s1_markers_gpu`,
`bgal_s1_markers_cpu`, `bgal_s1_fine_cpu` (temporary markers through the matcher's set-up),
`bgal_s1_estimate_cpu` (corrected estimate) and `bgal_s1_rechalf_cpu` (worker half markers). The full runs
replace the planned `maxits=1` replay because each costs four minutes and covers every stage. The last dense stage is
it70 (box_crop 130, 2,500 directions, pftsz 112, 10 threads). The native final uses box 256 (padded 512).

The predictions add each array's element count and element size at the run's shapes. The matcher rows use the
code's own context (`match3D pipeline context` plus the particle buffer). The other rows are traced sums of the
arrays the code allocates (listed per row). "Baseline" is the process before the matcher reads its model
(project, builder), 35–75 MB, measured at the fine markers. It is not modelled. Unexplained = measured −
predicted − baseline. MB is 10^6 B. Footprint is macOS `phys_footprint`, which counts MLX buffers on Metal.

| Role · phase (shape) | Predicted (MB) | Measured (MB) | Kind | Meas./pred. | Allocation behind the gap | Unexplained (MB) | Cap that applies |
| --- | ---: | ---: | --- | ---: | --- | ---: | --- |
| Dense worker, CPU · alignment (it70, batch 492) | 1,707.6 | 1,717.9 | footprint interval peak | 1.006 | baseline 58 | −48 | pipeline budget 12,884.9 |
| Same, before the correction | 1,331.1 | 1,725.0 | footprint interval peak | 1.296 | shift maps' per-thread work, 376.6 (rows 344.9, maps 34.3) | — | — |
| Dense worker, CPU · partial reconstruction (it70) | 1,902.5 | 1,958.3 | footprint at `rec.half.accumulated` (first half) | 1.029 | accumulators 108.7, observation planes 68.6 (131² × 8 B × 500), deposition envelope and its inverse 17.6; the second half reuses the first's memory (+4.8) | −2 | — |
| Dense worker, CPU · alignment, second size (it41, box_crop 108, 1,000 directions) | 409.6 | 458.9 | footprint interval peak | 1.120 | baseline 35 | +14 | pipeline budget 12,884.9 |
| Dense worker, CPU · partial reconstruction (it41) | 529.9 | 680.5 | footprint at `rec.half.accumulated` (first half) | 1.284 | traced half 120.3 (accumulators 62.7, planes 47.5, envelopes 10.1) against +221.6 measured | **+116** | — |
| Neighbourhood worker with `cont_view`, CPU · alignment (it90, box_crop 162) | 2,005.6 | 2,073.1 | footprint interval peak | 1.034 | baseline 65; the corrected context counts the Cartesian reader's peak | +3 | pipeline budget 12,884.9 |
| Two-batch part, CPU · alignment (it41 part 3, 591 particles, batch 296) | 349.1 | 542.1 | footprint interval peak | 1.553 | baseline 35; the second batch adds 18 | **+158** (the first batch's build adds 194 against 81 in a one-batch part) | pipeline budget 12,884.9 |
| Dense worker, Metal · alignment (it70, batch 481) | 3,761.0 | 5,087.4 | footprint interval peak | 1.353 | host 1,698.4 (corrected context, recomputed for this batch); device references 1,157.1 (twice the host memo); host staging 578.6; MLX transient over resident 326.9 | **+1,268** (MLX cache: align peaks 4.55–6.17 GB over it66–76 at flat RSS 3.93 GB) | GPU share 23,536.4; tile 1,073.7; MLX cache cap 22,441 (20.9 GiB) |
| Native-final worker, CPU · one half (box 256, batch 460; three workers) | 1,348.4 | 1,930.9–1,934.1 | footprint at `rec.half.accumulated` (first half) | 1.43 | accumulators 817.9, observation planes 264.2 (257² × 8 B × 500), image batch 132.1 (500 images), deposition envelope and its inverse 134.2; the second half reuses the first's memory (+3 to +17) | **+520 to +526** (60 MB of process baseline assumed from the matchers, not measured here) | — |
| Native-final master, CPU · PCG (two halves at 15 threads) | 4,177.5 | 4,448.0 | footprint interval peak − `final.native.begin` | 1.065 | per half: work image 539.0, preconditioner 269.5, kernel 269.5, raw density 272.6, two right-hand sides 134.2, solution and four PCG vectors 335.5, four box³ volumes 268.4 | **+270** (candidates: replay scratch 865.1 freed before the solve, box³ temporaries of the operator) | — |
| Native-final master, Metal · PCG | 13,332.7 | 15,028.1 | footprint interval peak − `final.native.begin` | 1.127 | host 3,506.5 (CPU set without the host PCG vectors); MLX allocator peak 9,826.2 | **+1,695** (MLX cache) | PCG allowance 17,179.9 per half (allocator peak 0.57 of it) |
| Master assembly, Metal · PCG device, second size (box_crop 162, padded 324) | 4,353.7 (allowance) | 2,562.9 | MLX allocator peak | 0.589 | the allowance is 128 B per padded voxel, the allocator used 57–59% at both sizes | — | PCG allowance 4,353.7 per half |

What one worker and the native final need on this run:

- **Dense `refine3D` worker** at the last dense stage: 1.96 GB host footprint on the CPU (1.72 GB alignment plus 0.24 GB partial
  reconstruction). The corrected context predicts the alignment peak within 1% at batch 492 and 3–12% at the other stages, with the
  baseline excluded. On Metal the same worker reaches 5.09 GB of unified memory. The prediction is 3.76 GB, and the MLX cache explains
  1.27 GB of the gap. The host estimate does not cover the cache, which is bounded only by its 20.9 GiB cap.
- **Native-final worker**: 1.93–1.96 GB per process on both routes (accumulation is on the host). The traced half is 1.35 GB, so
  about 0.52 GB is unexplained. Its peak is set by the first half; the second reuses the freed memory. There is no estimator
  for this worker in the code.
- **Native-final master**: +4.45 GB on the CPU over its carried 2.71 GB (7.15 GB process peak), and +15.03 GB on Metal over 5.41 GB
  (20.44 GB process peak). The traced CPU set is 4.18 GB (ratio 1.065). There is no host estimator for the PCG; the device
  allowance is 1.7 times its allocator peak at both sizes.
- **Process tree**: the master's footprint while the dense workers run was not traced. With its 2.71 GB at the final's start,
  the native final needs about 8.5 GB if its three workers overlap, then 7.15 GB for the master alone. On Metal the native-final master alone
  reaches 20.44 GB. The archived M2 comparison (Python model 10 GiB, at least 17.58 GiB measured) is another configuration;
  recalibrating the model is left for later.

Corrected in this change (working tree, not committed):

- `matcher_memory_terms` and the 3D matcher's context missed the polar shift maps' per-thread work of a pass that centres:
  the dense fill's three maps with their rows, the neighbourhood table's two maps (376.6 MB at it70, 10 threads). The geometry
  and byte count now live beside the allocations, `shiftmap_work_bytes` in the shift-map submodule of `src/main/pftc/simple_polarft_calc.f90`;
  `setup_shiftmaps` and the estimate share one lattice rule, and `matcher_shiftmap_bytes` (`simple_matcher_memory.f90`) adds it.
  Tests: `test_work_bytes` (polar shift map kernel suite) sums the arrays the set-up allocates and matches the estimate to the
  byte for both routes; `test_shiftmap_bytes` (matcher memory suite) checks the route and thread scaling.
- `matcher_memory_terms` under `cont_view` missed the Cartesian reader's peak (`cartft_calc%set_ref`, `src/main/cftc`): the last
  reference's padded volume, its transform's image, two half-complex temporaries and the volume read (364–564 MB at box_crop
  140–162), which stayed in the footprint for the rest of the pass. The matcher memory suite's `cont_view` check now includes it.
- The reconstruction worker reports `rec.half.accumulated` and `rec.half.released` per half (`rec3D_worker_exec`).

Open, with the owner and the smallest run that would close each:

- Parts that run two batches carry 73–158 MB beyond the prediction and baseline (one-batch parts: −48 to +14). At it41 the
  first batch's build adds 194 MB against 81 MB in a one-batch part (`simple_matcher_ptcl_batch.f90`,
  `simple_matcher_ptcl_io.f90`): a marker inside `build_batch_particles3D` on one two-batch part would split it.
- The partial reconstruction at box_crop 108 and the native-final worker leave 116 MB and 0.52 GB unexplained
  (`simple_rec3D_exec.f90`, `simple_reconstructor.f90`, the read session of `simple_matcher_ptcl_io.f90`, which read 378.5 MB
  for 240.9 MB requested in the native worker): markers between the operator's set-up and the first batch of
  `accumulate_worker_state_half` would split it.
- MLX cache occupancy is in the Metal footprint but has no reading, so the 1.27 GB (worker) and 1.70 GB (master) gaps are attributed,
  not measured.
- Freed host memory sometimes stays in the macOS footprint (the `cont_view` reader's peak, the matcher's arrays under the partial
  reconstruction) and is sometimes reused (it90's partial reconstruction added 28 MB). Linux, where glibc returns large blocks,
  was not measured; the reader's peak may be over-counted there.
- The 2D matcher sets up the two maps too, but its context does not add them yet (not measured).

### Phase 0 · run `resources_a` on the M5 and the dell, 2026-12-13 to 14: done

**In short.** The sensors pass on the M5 and on the dell, every open gap of the estimate checks is attributed to
an allocation, the memory tables, team sizes and saturation are measured, and the Metal allocator's cache now has a
reading. The biggest new number: on the GPU route, MLX's cache of freed buffers is most of a process's footprint
(13.8 GB in bgal's native-final master beside a 9.8 GB allocator peak; 7.6 GB in an export-gate dense worker
beside 1.0 GB). The phase first stopped at legacy identity, because two runs of the unchanged base differ in every
compared product. Ruling R9 then dropped legacy identity from every phase (below).

**Base, machine and builds.** SIMPLE `275496e6fd0d670f0f1ab4615d2600b0085df7a0` (the copy's head, no launch
differences); mlx-fortran `f0c2ac227fdaf72b4ca0f1fa13e2dff04c67b04c` (the head of the maintainer's checkout, clean,
exported with `git archive` and built through `SIMPLE_MLXF_SOURCE_DIR`); Homebrew MLX 0.32.4 and mlx-c 0.8.0, GNU
Fortran 16.2.0, CMake 4.5.1. The Apple M5 Ultra has 30 cores (10 Super, 20 Performance) and 96 GiB of unified
memory; `info_machine` on the base build reports the Metal GPU usable with custom kernels, a 58.3 GiB largest buffer
and a 77.8 GiB recommended working set. Release builds with tests and `USE_ARCHOPT=ON`: the base tree
(`scratch/keep/build_base`, kept for every block's control), the Phase 0 tree (`repo/build`) and the Phase 0 tree
without MLX (`repo/build_nomlx`). The fast gate passed on all three (15 of 15 suites, `unit_parallel` among them;
logs `scratch/logs/gate_{base,p0_d,nomlx}.log`; paths here are under `/Users/hael/agent_runs/resources_a`). Every
real-data run records its start and end load in its `run_info.txt`; the load during the timed runs came from the
run itself (about 15 for 30 busy threads) and a system media-analysis daemon (about 1.6 cores).

**Rulings applied.** R1: the run is on the M5 with the load of every real-data run recorded. R2 and R3: nothing is
pinned; one block, whose base and Phase 0 trees are built from the same mlx-fortran export, controls first. R4: a
file-table row was added before two device files and a tester were edited (below). R5: only the runs section 8
lists (one export-gate command line refused for a missing key before anything ran is kept as
`real/flhb_gate_refused_no_pgrp`). R6: the dell was first unreachable through the fence, then reached under R9; its cgroup hierarchy is v1, so the finite
cgroup v2 check is open. R7: every run started with
`env -u MLX_ENABLE_TF32 -u MallocNanoZone`. R9 (2026-12-14, on this phase's stop): legacy identity is dropped in
every phase. There is no byte comparison of real-data outputs and no second base run in a block, and the legacy
path is guarded by the fast gate and `unit_parallel`. A block is the base and the phase's tree once each on bgal and
strep. Phase 0 closes after the dell's checks, and the fence lets the run reach the dell by `ssh`. The identity
findings below stay as a record.

**Files changed.**
- `src/main/mlx/simple_gpu_traffic.f90` and its tester: the largest MLX cache size a device notes, written as
  `GPU cache memory (bytes)` in the pass's BENCH lines; the tester checks that the largest value is kept and that
  the other figures are untouched.
- `src/main/pftc/mlx/simple_pftc_tile_mlx.f90`, `simple_pftc_view_device_mlx.f90`,
  `src/main/volume/mlx/simple_rec_device_mlx.f90`: each reads `mlx_cache_memory` where it already notes the
  allocator peak (decision 20's reading). The first two and the tester were not in the file table; their row was
  added first, because the matcher's notes are made in those files.
- `src/main/strategies/parallelization/simple_rec3D_exec.f90`: the `PCG ALLOCATOR PEAK` line and the
  `REC_ASSEMBLE` record carry the PCG device's cache size.
- `src/defs/simple_defs_resources.f90` (new): the proposed reserves, headroom, parts per lane, team sizes and GPU
  saturation, used by nothing yet.
- This plan: the file-table row and this entry.

The markers that split the gaps stayed in a scratch copy (`scratch/keep/gap_markers.patch`); the BENCH counters and
the sizes below explain every gap without them, so none entered the repository. The per-step PCG device probe
(`scratch/keep/mlx_pcg_probe.patch`) and the master-thread override of the PCG sweep (`scratch/keep/master_nthr.patch`)
are scratch patches too.

**Exit 1, sensors.** M5 host (`unit_parallel suite=memory_capture memreport=yes nthr=1`, load 3.8): pass, 16
checks. A 268,435,456 B plant raised the live footprint and the closing interval peak by 268,583,128 B (+0.055 %,
kind `interval_footprint_hwm`), and the next interval returned to the baseline. Node memory in use (decision 16's
macOS reading) rose 267,337,728 B (−0.41 %, inside the 5 % tolerance) and fell back. M5 Metal (`gpu_route
suite=pcg_reconstruction mlx=yes memreport=yes nthr=4`, load 3.4): pass, 45 checks; a 170,459,136 B MLX plant
showed 170,459,136 B active in the allocator and raised the footprint by 170,557,584 B (+0.058 %), so the footprint
includes MLX buffers; the box-64 PCG device reported an allocator peak of 163,381,780 B and, with this phase's
reading, 379,965,572 B of cached freed buffers. Logs `scratch/sensors/{host,gpu}.log`. Dell (Intel Core
Ultra 9 285, 24 cores, 62.3 GiB, load 6.1 from its own build), the Phase 0 working tree built in
`~/agent_runs/resources_a_linux/` there with gcc-toolset-15 GNU Fortran 15.2.1 (Release, tests, `USE_ARCHOPT=ON`,
`USE_MLX=OFF`), fast gate 15 of 15. Then `unit_parallel suite=memory_capture memreport=yes nthr=1` passes, 18
checks: the 268,435,456 B plant raised RSS and the closing interval peak by 268,496,896 B (+0.023 %, kind
`interval_rss_hwm`), node memory in use (`MemTotal − MemAvailable`) rose 268,111,872 B (−0.12 %) and fell back, and
the cgroup reading is `no_v2`. The finite cgroup v2 check is open (R6).

**Exit 2, the open gaps.** Split on one CPU bgal `solve3D` (`nparts=3 nthr=10 mlx=no`, 254 s, final FSC 0.143 at
3.89 Å) from the scratch copy with markers; footprints in MB of 10^6 B.
- *Native-final worker, 0.52 GB.* The worker's 1,931 MB is its footprint at entry, 234.5 (the project and
  builder at the native box 256, not the 60 MB assumed from the matchers), plus the image batch 141.9, the
  reconstructor's set-up 202.3 (two deposition envelopes 134.2, the reconstructor's own in-place volume 67.6 and the
  lookup tables 0.8), the accumulators 818.4, per-thread observation images 2.9, the first batch's Fourier planes
  263, and the `accumulate_walk` chunk 268.1 (the 268,435,456 B plane-value chunk). The sum is the measured peak.
  The gap is the walk chunk, the reconstructor's volume and 174.5 MB of entry footprint that the earlier trace left out.
- *Partial reconstruction at box_crop 108, 116 MB.* `rec3D_worker_exec` allocates the native-box image batch
  (`prepimgbatch`, 264,192 B per particle, 448 particles: +117.1 MB at the marker) although a cropped pass reads its
  observations from the particle buffer's records. That is the 116 MB.
- *Two-batch parts, 73–158 MB.* At every box from 88 to 140, a part with two batches adds 112–140 MB during its
  first batch's polarization, against 15–41 MB in a one-batch part. The BENCH record shows the cause: the read session
  prefetches the second batch while the first is polarized (`search particle bytes prefetched` 129,761,280 B in the
  two-batch part, 0 in the one-batch part), a window of at most 128 MiB that the matcher's context does not count.
- *Metal allocator's excess over the resident set.* The PCG device's per-step probe at box 64 (padded 128; one
  padded real cube is 8.39 MB) puts the allocator peak in `finalize_kernel`: 19.5 cubes of transient graph (the
  complex cube made from the kernel, the envelope division and its temporaries) over 5 cubes live. The PCG
  iterations' steps peak at 16 cubes over 2 live. That is 78 B per padded voxel against the 128 B allowance. The
  cache reading measures what was attributed before: the native final at box 256 holds 13.84 GB of cached MLX
  buffers at the device's teardown beside its 9.83 GB allocator peak (its cache limit is 34.36 GB), and the dense
  bgal workers hold a median 1.48 GB (up to 3.17 GB) beside a 1.47 GB allocator peak. The matcher's excess of
  allocator peak over its resident reference tiles was not split per operation.

**Exit 3, identity exclusions (dropped by R9; kept as a record).** `compare_resource_identity.py` over the two base controls and the Phase 0
candidate: bgal and strep each exclude all three products (`ptcl3D` table, both final half-maps) because the controls
differ; the script reports "No control product repeated. Identity is unverified." (tables
`scratch/keep/tables/identity_{bgal,strep}.tsv`). The two bgal controls print identical statistics through stage 4
and differ from the line after `MAP SYMMETRIZATION` (stage 4's end: cFAR 0.1150 against 0.4282, FSC 0.143 at 7.10
against 7.25 Å). Their workers' BENCH contexts are identical until iteration 65, where the band follows the drifted
FSC. Two CPU-route runs differ as well (`real/gap_bgal_cpu` against `real/sat_cpu_3x10`), so the cause is not the GPU
route. Both datasets use `pgrp_start=c1 pgrp=d2`, so both run the search.

**Exit 4, memory tables.** The block's six runs (`nparts=3 nthr=10 mlx=yes`, seed 1): bgal 212 s on all three
runs, final FSC 0.143 at 3.89 Å; strep 239–241 s, 3.05–3.12 Å. Per role, the stage with the largest median, in GB,
median over its iterations (min–max): the base controls and the Phase 0 candidate agree within their spread. The
per-iteration tables for every stage are `scratch/keep/tables/mem_block_*.txt`
(`scratch/tools/mem_tables.py`).

| bgal: role, phase (stage) | control 1 | control 2 | Phase 0 |
| --- | --- | --- | --- |
| dense worker, alignment interval peak (prob, box_crop 130) | 5.24 (4.41–6.73) | 5.07 (4.22–6.87) | 5.07 (4.22–6.87) |
| dense worker, lifetime footprint (prob, 130) | 5.44 (4.71–7.03) | 5.33 (4.78–6.91) | 5.28 (4.74–6.87) |
| dense worker, MLX allocator peak (prob, 130) | 1.47 (0.91–1.49) | 1.47 (0.92–1.49) | 1.47 (0.92–1.49) |
| dense worker, MLX cache (prob, 130) | — | — | 1.48 (0.83–3.17) |
| neighbourhood worker, alignment (prob_neigh, 162) | 2.74 (2.67–3.00) | 2.74 (2.68–3.01) | 2.74 (2.68–3.01) |
| master, reprojection (prob_neigh, 162) | 5.65 (5.60–8.01) | 5.80 (5.59–8.04) | 5.64 (5.52–8.10) |
| master, assembly (prob_neigh, 162) | 5.23 (4.94–5.46) | 5.30 (4.96–5.46) | 5.26 (4.86–5.53) |
| master, merge (prob_neigh, 162) | 2.20 (2.11–2.38) | 2.28 (2.13–2.42) | 2.24 (2.12–2.38) |
| master, native final at box 256 | 20.50 | 20.60 | 20.55 |
| PCG device, native final allocator peak / cache | 9.83 / — | 9.83 / — | 9.83 / 13.84 |
| native-final reconstruction worker, lifetime | 0.51 (0.29–1.95) | 0.51 (0.29–1.95) | 0.51 (0.30–1.95) |
| node memory in use, sampled peak (whole machine) | 40.20 | 40.26 | 40.70 |

| strep: role, phase (stage) | control 1 | control 2 | Phase 0 |
| --- | --- | --- | --- |
| dense worker, alignment interval peak (prob, box_crop 88) | 5.53 (3.24–7.56) | 5.47 (3.23–6.77) | 5.47 (3.24–7.21) |
| dense worker, MLX allocator peak / cache (prob, 88) | 0.42 / — | 0.42 / — | 0.42 / 4.17 (2.45–5.80) |
| neighbourhood worker, alignment (prob_neigh, 88) | 0.34 (0.28–1.02) | 0.34 (0.28–1.02) | 0.34 (0.28–1.02) |
| master, reprojection (prob_neigh, 88) | 1.16 (0.49–1.51) | 1.15 (0.49–1.46) | 1.13 (0.49–1.47) |
| master, assembly (prob_neigh, 88) | 1.10 (1.04–1.43) | 1.10 (1.03–1.38) | 1.08 (1.03–1.36) |
| master, native final at box 128 | 3.03 | 3.07 | 3.06 |
| PCG device, native final allocator peak / cache | 1.27 / — | 1.27 / — | 1.27 / 1.84 |
| node memory in use, sampled peak (whole machine) | 39.20 | 39.28 | 41.83 |

The node peak includes about 19.4 GB in use by the rest of the machine before the runs. On strep, the MLX cache is
most of the dense worker's footprint: 4.17 GB of cache beside a 0.42 GB allocator peak.

**Exit 5, team sizes and saturation** (decision 9; the mixed-lanes plan's Phase 2 has not run). Ten bgal runs on the
Phase 0 tree, one at a time; median wall of the dense (`refine=prob`) iterations, from `REFINE3D_STRATEGY_BENCH`
(`scratch/tools/iter_walls.py`):

| Layout (lanes × threads) | CPU route | GPU route |
| --- | ---: | ---: |
| 3 × 10 | 2.12 s | 1.41 s |
| 6 × 5 | 2.09 s | 1.52 s |
| 10 × 3 | 2.16 s | 1.56 s |
| 1 × 30 | — | 1.56 s |
| 1 × 20 | — | 1.72 s |
| 1 × 10 | — | 2.26 s |
| 1 × 1 | — | 13.24 s (1,844 s whole run) |

The CPU route is flat between 3 and 10 threads a lane (3 % spread), so the proposed CPU team is 10: the fewest lanes,
and so the least memory, for the same throughput. The GPU route is fastest at three lanes of 10. Six and ten lanes
are 8 % and 11 % slower, and one lane is slower at any thread count, so the proposed GPU team is 10 in three GPU
lanes. Every multi-lane layout used all 30 cores, so this is the fastest GPU-only layout that uses every core, not the
GPU's saturation (ruling R10, applied in Phase 2). The two base controls of the same layout repeat their median within 0.7 % on bgal (1.42 and 1.42 s)
and 4 % on strep (3.14 and 3.02 s). In `simple_defs_resources.f90`: `RES_CPU_LANE_NTHR = 10`, `RES_GPU_ONLY_NTHR = 10`,
`RES_GPU_ONLY_LANES = 3` (named so in Phase 2 under R10), beside decision 3's reserves (10 % of host memory, 4 GiB of device memory per GPU lane),
K = 2, the 1.05 headroom and 1.5 refit bound of decision 6, and the 5 % node-reading tolerance.

**PCG accumulation wall.** The native final of bgal's first control replayed by `simple_test_exec
test=cont_refine3D_bench suite=final` (C1, 120 Å mask, `ml_reg=yes automsk=no`, `nparts=3 nthr=10`, the CPU
PCG at box 256, five cold iterations) with the master's thread count forced by a scratch patch:

| Master threads | 4 | 8 | 16 | 30 |
| --- | ---: | ---: | ---: | ---: |
| Assembly total (s) | 39.6 | 22.6 | 14.4 | 10.4 |
| Base PCG solve, both halves (s) | 23.6 | 12.2 | 6.9 | 4.2 |
| Operator finalization (s) | 6.5 | 3.6 | 2.0 | 1.3 |

The solve still runs at 87 % parallel efficiency from 16 to 30 threads, so there is no saturation on this node. By
decision 12 the master-only phases take every core of the allowance, and the defs carry no cap. Loads 2.0–5.1.

**Export gate** (`~/data/exp_gate_FlhB`, after the node reading passed above). One legacy `solve3D` on the Phase 0
tree, `nparts=3 nthr=10 mlx=yes nsample=10000 mskdiam=155 pgrp=c1`, seed 1, from a project built in
`scratch/keep/flhb/` with `import_particles stk=BestFlhBparticles.mrcs deftab=… smpd=0.822 kv=300 cs=2.7 fraca=0.1
ctf=yes` holding 162,408 particles (box 288). It took 698 s (start load 7.0) and reached a final FSC 0.143 at 6.96 Å
(6.23 Å corrected) at the native box 288. Memory, in GB, median over the stage's iterations (min–max)
(`scratch/keep/tables/mem_flhb_gate.txt`):

| FlhB: role, phase (stage) | GB |
| --- | --- |
| dense worker, alignment interval peak (prob, box_crop 108) | 10.65 (5.80–12.41) |
| dense worker, lifetime footprint (prob, 108) | 10.97 (6.17–12.79) |
| dense worker, MLX allocator peak / cache (prob, 108) | 1.02 (0.72–1.17) / 7.56 (3.67–9.31) |
| neighbourhood worker, alignment (prob_neigh, 120) | 2.06 (1.81–2.08) |
| master, reprojection (prob_neigh, 120) | 3.08 (2.92–4.13) |
| master, assembly (prob_neigh, 120) | 2.80 (2.52–3.19) |
| master, native final at box 288 | 25.72 |
| PCG device, native final allocator peak / cache | 13.99 / 16.85 |
| native-final reconstruction worker, lifetime | 0.78 (0.73–2.92) |
| node memory in use, sampled peak (whole machine) | 48.13 |

The node's sampled peak is 47 % of physical memory. The dense worker's footprint is mostly MLX's cache of freed
buffers: 7.56 GB beside a 1.02 GB allocator peak. Decision 20 charges that cache, and its limit is what bounds it.

**Decisions taken under delegation.**
- A dense iteration is one whose record says `refine mode prob`; the saturation compares their medians.
- The PCG sweep uses the final benchmark's fixed set-up (C1, 120 Å) on bgal's final project instead of bgal's own
  final settings, so that only the thread count changes. It measures the CPU PCG, where the master's team governs
  the solve.
- The export gate's project strips RELION's shifts and angles (`x y e1 e2 e3`) from `deftab.txt` at the import
  (`scratch/keep/flhb/deftab_ctf.txt`, 162,408 rows) and imports 162,408 particles with the stack read in place. No
  document records FlhB's point group, so the run uses C1 (`pgrp` is a required key).
- No gap marker entered the repository (above). No PCG thread cap entered the defs (no saturation found).

**Left open.** The Linux cgroup v2 check (R6). The per-operation split of the matcher's
allocator excess over its resident references. A memory saving the gaps expose, not taken here: the
native-box image batch a cropped partial reconstruction allocates without reading from it.

**Stop and resumption.** The phase stopped on 2026-12-14 because legacy identity could not be judged: the controls
repeated no product, at the multithreaded symmetry-axis search after stage 4. R9 dropped the gate, and the dell's
checks then closed the phase.

### Phase 1 · run `resources_a` on the M5 and the dell, 2026-12-14: the subsystem behind the legacy path

**In short.** SIMPLE now has one place that knows the node and what `refine3D` needs. The survey reads the cores,
the memory in use and the headroom, and looks at the GPU only when asked. The keys `ncpus`, `ngpus` and `nparts=0`
are parsed, shown in the user interface and refused as decision 8 says. Every size the estimators add up is a
function beside the allocation it describes. The resource plan, the lane table and the allocation records exist
and pass their table tests, but nothing on the legacy path reads them. On the legacy path each worker, the master and
the native final write a `RESOURCES` record, which puts every estimate beside the peak measured in that process. On
bgal and strep the largest ratio of measured to estimated memory is 1.041 for a part (S = 1.093), 0.626 for the master
and 0.428 for the native final (S = 1.0). Every estimate errs on the safe side: the median over-estimate is 4.2×
for a part, 2.1× for the master and 2.5× for the final, mostly because the legacy MLX cache limits are charged in
full.

**Base and builds.** SIMPLE `275496e6fd0d670f0f1ab4615d2600b0085df7a0` with Phases 0 and 1 in the working tree;
mlx-fortran `f0c2ac227fdaf72b4ca0f1fa13e2dff04c67b04c`, the same export as Phase 0. On the M5 the Release tree with MLX
(`repo/build`) and the one without (`repo/build_nomlx`) were built, and the fast gate passed 15 of 15 on each
(`scratch/logs/p1_gate5.log`, `scratch/logs/gate_nomlx.log`). On the dell the same tree was copied to
`~/agent_runs/resources_a_linux/src_p1` and built with gcc-toolset-15 GNU Fortran 15.2.1, without MLX. Its fast gate passed 15 of 15 and `unit_parallel` 452 of 452 (dell `~/agent_runs/resources_a_linux/gate_p1.log`, `p1/unit_parallel.log`).
All paths here are under `/Users/hael/agent_runs/resources_a`.

**Rulings applied.** R4: rows were added to the file table before the work edited files outside it, each with its
reason below. R9: the block is the base and the Phase 1 tree once each on bgal and strep, with no byte comparison.

**What was added, in the order of the phase's gates.**
1. *The folder.* `src/main/resources/` with `resources.inf` and a `CLAUDE.md` that imports the new skill
   `simple-main-resources` (`.github/skills/simple-main-resources/SKILL.md`). `guide_imports` passes.
2. *The node and the allowance* (`simple_node.f90`).
   - `node%new(look_gpu)` surveys this process's processors (`omp_get_num_procs`, which on Linux honours the
     process's CPU set) and the core kinds. It also reads the physical memory, the memory in use (decision 16's
     reading), the process's own footprint and, on Linux, the headroom under finite cgroup v2 limits. Two
     readings are new in `simple_posix.c` and `simple_syslib.f90` for this:
     `simple_current_footprint_bytes` and `simple_cgroup_headroom_bytes`. The GPU is described through
     `gpu_device`, which gained `shares_host_memory` (Metal: yes).
   - `node%new_described` builds a node from its numbers, to plan a machine other than this one and for the
     table tests.
   - `allowance%new(node, ncpus, ngpus)` caps the cores and GPUs. Its host memory is the headroom (free memory
     plus the process's own footprint) less the 10 % host reserve.
   - `info_machine` prints a `>>> NODE` and a `>>> ALLOWANCE` block after the CPU block, under the caps given on
     its command line. M5: 30 processors, 19.2 GiB in use, headroom 76.8 GiB, Metal GPU usable with 77.8 GiB to
     plan with and shared with the host; allowance 30 threads, 1 GPU, 67.2 GiB of host memory
     (`scratch/p1/info_machine_m5.log`). With `ncpus=8 ngpus=0` the allowance is 8 threads and no GPU, and the
     GPU is not looked at (`info_machine_m5_caps.log`). Dell: 24 processors, 62.3 GiB, 2.9 GiB in use, cgroup `no v2`, headroom 59.4 GiB, no GPU (built without MLX); allowance 24 threads, 53.2 GiB (dell `~/agent_runs/resources_a_linux/p1/info_machine.log`).
3. *The keys.*
   - `ncpus` (default 0, every processor) and `ngpus` (default -1, every usable GPU; 0, none) are declared, bound and
     validated. `nparts` below 0 is refused. Both keys are in the `refine3D` and `solve3D` user interfaces.
   - Under `nparts=0` the two masters refuse `nthr`, `mlx` and `ncunits` before anything else reads the command
     line (`check_plan_keys`). Without those keys they stop with "nparts=0, the planned layout, is not available
     yet". `qsys_env` refuses `nparts=0` on any backend but the local one. Each refusal was run by hand on bgal's
     project.
   - `nthr` was a required input of `refine3D` and `solve3D`, which made a planned command line impossible. It is
     optional now, and the legacy path then takes it from the processor count, as `parameters` already did.
4. *The size functions*, each beside its allocation:
   - `reconstructor_accum_bytes`, `reconstructor_finalized_bytes` and `reconstructor_walk_bytes`
     (`simple_reconstructor.f90`; the batch walk now sizes its chunk through the same helper). They are tested
     exactly against every allocatable component of the operator at boxes 16 and 32 (`unit_reconstruction`,
     suite `batch accumulation`).
   - `polarft_refs_bytes` (the reference bank of the master's reprojection model and of the parts). It is tested
     exactly at one and three references (`unit_pftc_align2D3D`, `polar shift map kernel`). Its files got a file-table row, since the bank is allocated in `src/main/pftc`.
   - `imgbatch_bytes` and `pass_buffer_need_bytes` (`simple_matcher_ptcl_io.f90`), tested exactly through
     `prepimgbatch` and `open_record_buffer` at two sizes by a new submodule tester (`unit_parallel`, suite
     `particle memory`).
   - `rec_trail_half_bytes`, the trailing chain's bound with every row kept whole. A held half never exceeds it,
     and its row table is exact.
   - `sigma2_commit_bytes`, `pcg_host_bytes`, `prefetch_held_bytes` (the read session's prefetch now calls it) and
     `rec_obs_batch_bytes`. These allocations are locals or a C buffer that no tester can read, so their closed
     forms are tested against the allocation statements in `unit_parallel`, suite `resource plan`.
   - New file-table rows: `simple_pcg_solver.f90` and `simple_stack_read_session.f90`, so that each allocation
     and its size share one rule.
5. *The demand, the estimators and the records.*
   - `demand` (`simple_resource_demand.f90`) holds named host and device terms, each fixed, per batch particle or
     per thread.
   - `simple_refine3D_demand.f90` adds up a part's iteration: the matcher's context, block-kernel and shift-map
     work, its batch, the particle buffer, the prefetch window, the native image batch, one half of the
     reconstruction with its walk and planes, and on the GPU route the resident references, the tile and the MLX
     cache limit. It also adds up the master's iteration (reference bank and volumes, sigma2 commit, both halves of
     every state with the PCG work vectors or the device's allowance and cache) and the native final.
   - The records (`simple_resource_records.f90`) go to `BENCH/RESOURCES_BENCH*.txt`. Each lists the terms, the
     estimate, the safety factor, the charged estimate, the measured value with its kind, their ratio and the
     largest term.
   - How each role is measured:
     - A part: the process's lifetime footprint, since a worker lives one iteration. `memory_sample` now carries
       the lifetime and interval high-water marks and their kind.
     - The master: the largest interval peak over its iteration's boundaries, which now pass their samples back,
       closed by a new `iteration.end` boundary.
     - The native final: its interval peak.
   - A footprint counts the GPU's buffers on unified memory, so it is compared with the host and device terms
     together. The survey and the allowance are written once per run without looking at the GPU.
   - File-table rows were extended to Phase 1 for the matcher and `simple_final_rec.f90`, where the records are
     written.
6. *The plan, the lane table and the allocation records.*
   - `resource_plan` (`simple_resource_plan.f90`) makes the decisions:
     - Lanes are GPU lanes when the allowance has a GPU and the step a GPU route.
     - A lane's team is 10, and the master gets the lowest 10 cores while parts run. A node smaller than both
       teams splits its cores in half.
     - The lanes are as many as the cores and the charged memory hold, at most three on the GPU route. Each GPU
       lane's device share must hold its charged device demand and its MLX cache limit.
     - Parts are two per lane, and the batch is the route's preferred batch where the host share holds it.
     - Each iteration admits the lanes its current headroom holds. A plan that fits no lane names the estimate,
       the headroom and the largest term.
     - `consistent` checks the plan against the allowance.
   - `qsys_lanes` (`src/utils/qsys/simple_qsys_lanes.f90`) is plain data: threads, cores, a label and the
     record's text per lane. `qsys_ctrl` submits a part only to a free admitted lane, writes the lane's
     allocation record beside the part's script, and frees the lane when the part ends.
     `allocation_record` writes, reads back and compares a record.
   - The suite `resource plan` checks the plan on twelve allowances worked out by hand: the M5 (30 cores, 96 GB
     shared with the GPU), the Blackwell workstation (96 cores, a 47.8 GiB card) and a 16-core 64 GB Linux box,
     each at full size, at `ncpus=8`, at `ngpus=0` and with half its memory in use. The lanes come out 2 GPU, 1,
     2 CPU, 1 on the M5; 3 GPU, 1, 8 CPU, 3 on the Blackwell; 1 on the Linux box in every case.
   - It plants an extra lane, two lanes on one core, a lane on the master's cores and a share above the
     headroom, and each plant is caught. It also checks admission at four headrooms and two safety factors.
   - Through a real local submission (four parts that fail at once, two admitted lanes), two records are written
     and read back equal to the plan's. The third part waits, and the freed lanes take parts 3 and 4.
   - `unit_parallel` passes 450 checks (`scratch/logs/p1_unit_parallel.log`).

**The block** (R9; `scratch/real/p1block_*`, start loads 3.7–27). Each dataset's base run came first, then the
Phase 1 run. The base runs come from `scratch/keep/build_base` and the Phase 1 runs from a snapshot of this tree
(`scratch/keep/p1_snap_a`); `nparts=3 nthr=10 mlx=yes`, seed 1.

| Run | Wall (s) | Final FSC 0.143 (Å) | Dense median wall (s) |
| --- | ---: | ---: | ---: |
| bgal base | 203 | 3.98 | 1.48 |
| bgal Phase 1 | 206 | 3.89 | 1.38 |
| strep base | 270 | 3.12 | 3.58 |
| strep Phase 1 | 249 | 3.05 | 3.11 |

The memory tables of both trees agree within their spread between iterations (`scratch/keep/tables/mem_p1block_*.txt`).
For example, bgal's native-final master peaks at 20.64 and 20.49 GB, and strep's dense workers at a median of 5.51 GB
on both trees.

**S per role** (decision 6; `scratch/tools/safety.py`, `scratch/keep/tables/safety_p1.txt`), from the Phase 1 runs'
records, all of them verified (each has a measured value):

| Role | Records | Largest measured / estimate | S | Median over-estimate | Largest term (records) |
| --- | ---: | ---: | ---: | ---: | --- |
| part | 567 | 1.041 (bgal it12 part 3, `prob_neigh`/88: 564.5 MB against 542.4 MB) | 1.093 | 4.2× | MLX cache limit (327), matcher batch (140) |
| master | 189 | 0.626 (strep it70, `prob`/88) | 1.000 | 2.1× | PCG MLX cache (189) |
| final | 2 | 0.428 (strep, box 128) | 1.000 | 2.5× | PCG MLX cache (2) |

Every verified record is within its S, and no role comes near the 1.5 bound of a missing term. The CPU-route parts
(`prob_neigh` at box 88 and 100) are estimated within 2–22 %. The over-estimates come from charging the MLX cache
limits the legacy path sets (a GPU part's share of the card, a PCG cache of twice its working set). Phase 2 sets
these limits from the allocation record. `simple_defs_resources.f90` now holds S = 1.10 for a part (1.093 rounded
up) and 1.0 for the master and the final.

**Exit items.**
- Fast gate, including `guide_imports`: passed on the M5 with and without MLX and on the dell. Locally the static
  checks read only tracked files, so they were also run over an untracked copy of the whole tree, where all of
  them pass (`comment_refs` there caught two comments, now fixed).
- `unit_parallel` with the survey, size, planner, lane-table and allocation-record cases: 450 of 450.
- Every verified record within S; S, the median over-estimate and the largest term per role: the table above.
- `info_machine` on the M5 and the dell: above.
- No `gpu_device` at `mlx=no`: the Phase 1 survey never looks on the legacy path (`test_survey` asserts it). The CPU
  route makes no library call: all 303 worker records of Phase 0's CPU run count 0, and that code is unchanged here.

**Decisions taken under delegation.**
- `info_machine` reads `ncpus` and `ngpus` from its command line without listing them in its user interface: a
  program with listed inputs prints its usage when run bare, which would have changed `simple_exec
  prg=info_machine`.
- `nthr` is optional in `refine3D` and in the shared `solve3D` inputs, which `validate_pose_student` also uses.
- The process's CPU set is counted through OpenMP. Lists of cores are left to Phase 2, which pins lanes.
- On a node smaller than a master team and a lane team, the plan splits the cores in half. A GPU lane's MLX cache
  limit is one more working set of its device demand (*guessed*; Phase 2 measures it).
- The trailing chain's size is a bound, because its packed rows depend on the data.
- The master's measured peak is the largest interval of its iteration's boundaries. On macOS a footprint keeps freed
  memory, so a later phase's interval includes what an earlier one freed.

**Left open.** The finite cgroup v2 check on Linux (R6). The planned path itself (Phase 2).

### Phase 2 · run `resources_a` on the M5 and the dell, 2026-12-14: the planned path, verified, with the policy page and the report

**In short.** `refine3D` and `solve3D` now run with `nparts=0`. The master surveys the node, plans its lanes,
threads, part count and memory shares from the estimates, re-admits lanes before every iteration, and writes each
part's allocation record. The part reads that record for its particle-buffer budget, its GPU share and its MLX cache
limit, and echoes it. All ten planned runs, the refused device, the export gate's memory stress and the dell's four
runs pass their gates: no verified record measured above its charged estimate on any final-code run, every part
echoed its allocation, and the thread cap held. The planned layout is not as fast as the best legacy one: 33.6 %
(bgal) and 40.1 % (strep) slower per dense iteration, because it keeps a ten-thread master team beside two GPU
lanes where the legacy layout runs three.

**Rulings applied.** R10 (2026-12-14): the GPU constants are the fastest GPU-only layout that uses every core, not
the GPU's saturation. They are renamed `RES_GPU_ONLY_LANES` and `RES_GPU_ONLY_NTHR`, and the wording is corrected in
decision 9, in Phase 0's Progress, in the folder guide and in the policy page. R9: a block is the base and the final
tree once each on bgal and strep, legacy layout.

**What was added.**
1. *The planned `refine3D` master* (`simple_refine3D_strategy.f90`):
   - `apply_plan` runs right after the parameters exist. It sets the run's parts, units (one per lane), the
     lanes' threads and the route (`auto` for GPU lanes, `no` for CPU lanes) on `params` and on the command line
     the parts and nested children inherit.
   - The lane table goes to the controller (`qsys_ctrl%set_lanes`).
   - Before each iteration's sigma2 preparation, `admit_lanes` re-estimates the iteration against the headroom
     now and admits the lanes that fit, or stops with the charged estimates, the headroom and the largest term.
     It writes the plan's one-line description to the log and to a `plan` record.
   - While parts run, the master keeps to its team; on Linux every thread of the process is confined to the
     master's cores, and widened again afterwards.
   - `exec_refine3D` restores `nparts=0` on its caller's command line at the end, so the next `solve3D` stage
     plans again.
2. *The planned part* (`simple_strategy3D_matcher.f90`):
   - It reads its allocation record (`allocation_record%read_part`).
   - `ptcl_buffer_budget` returns the lane's host share.
   - `prep_pftc_device` divides the card by the GPU lanes admitted and caps MLX's cache at the record's limit
     (`gpu_budget%cap_cache`).
   - Its `RESOURCES` record echoes the record. On Linux it records its CPU set before its first parallel region
     and its threads' sets.
3. *`solve3D`*:
   - The `refine3D` stages keep `nparts=0` and plan each stage.
   - The children that do not plan (symmetry search, reconstructions, reprojection, the native final) take one
     layout of the node's cores and GPU, made when the master starts (`resolve_planned_children`, `plan_cores`).
   - The native final takes the master's resolved route when its stage's command line holds none.
4. *The estimators*:
   - `plan_refine3D` and `admit_refine3D` (`simple_refine3D_demand.f90`) estimate a part at the plan's own part
     count, in a second pass.
   - The master's and the native final's demands charge what the process holds when the iteration (or the
     final) starts. A part's record charges what the worker holds when its pass starts.
   - The part's record is evaluated at the band its calculator really holds.
5. *Linux lanes*: `qsys_ctrl` submits a pinned lane's part under `taskset -c` where the shell has it (nothing on
   macOS).
6. *Documents*: `AI_notes/policies/resources_policy.md` and its row in the policy index; section B of
   `thread_budget_and_safety.md` marked as moved for this scope; `nparts=0` in `docs/installation.md`,
   `docs/guides/project_workflows.md` and `docs/tutorials/betagal/index.md` (`check_docs_site.py`: 0 problems);
   the plan's row in `AI_notes/notes/README.md`; the report.

**Defects found and fixed on the way** (each run that judged a fix was rerun on the final code; superseded runs are
kept under `scratch/real/superseded_*`):
- **GPU references term:** a dense GPU part's record charged no GPU references, because they are released before
  the record is written. It now uses the figure taken while they were resident.
- **Crash in submission:** the controller crashed in `string`'s `//` when it was handed the deferred-length result
  of a type-bound function directly. The fast gate's local-submission test found it; the result now goes through
  a local variable.
- **The master's held memory:** the master's iterations measured up to twice their estimate on the CPU route
  (595 MB against 297 MB at box 88). The missing term is what the master process already holds (project, builder,
  memory earlier `solve3D` stages left in the footprint). No single allocation owns it, so the estimate charges
  the process's own footprint at the iteration's start, the reading decision 16 already takes for the headroom.
- **The worker's held memory:** in the first dense iteration of a stage, part records on the CPU route measured
  2–14 % above their estimate, by amounts that varied between parts. The part's record now charges the worker's
  footprint at the start of its pass (its project and builder, 35–235 MB in Phase 0's trace). A part not yet
  launched has no such reading, so the plan charges none there and relies on S.
- **The refused part's record:** a GPU lane whose device refused its references fell back to the CPU route, and
  its record then charged no tile and no cache, so 54 such records measured above their estimate. The record now
  charges the tile and cache of the GPU budget the part made, whatever route it ended on.
- **Confining the master:** confining the master in a parallel region left the process's helper threads (the
  memory sampler) on every core. Every thread of the process is now confined by its id, and the parallel region
  is gone.

**Decisions taken under delegation.**
- `solve3D`'s non-planning children run one layout of the node's cores and GPU under the caps, made at the
  master's start, with no memory charged (`plan_cores`). A first version charged them `refine3D`'s demand at the
  native box with every particle; on FlhB that came to 29.1 GB per part beside 83.0 GB for the master against 71.9 GB
  of headroom, and the run stopped at its start.
- A planned final reconstruction keeps the legacy final's shape (parts and threads of that layout), and its
  master phases take every core.
- The master's affinity is restricted for every thread of the process by thread id, outside any parallel region.
  Under OpenMP binding (`omp_get_proc_bind`) nothing is restricted.
- Decision 19's launch reading under OpenMP binding: `libgomp` binds the main thread to its first place before
  any region. So with binding, a part's launch set is checked to lie inside its lane's set; without binding it
  must equal it.
- Decision 19's thread cap is checked from what the master and the parts declare: each iteration's master team
  plus its admitted lanes' threads, and each part's threads, against `ncpus`. Region-by-region records were not
  added.
- Decision 11: SIMPLE reads no environment variable, so a missing `taskset` while binding variables are set is
  not refused. The part runs on the lane's cores wherever `taskset` exists.
- A GPU lane's MLX cache limit is one more working set of its device demand (*guessed*).
- The refusal of decision 18 is a scratch patch (`scratch/keep/refusal.patch`) that shrinks the tile a device's
  load is checked against, 4096-fold, so every dense load is really refused.

**Base and builds.** SIMPLE `275496e6fd0d670f0f1ab4615d2600b0085df7a0` with Phases 0 to 2 in the working tree;
mlx-fortran `f0c2ac227fdaf72b4ca0f1fa13e2dff04c67b04c` (the same export). M5: `repo/build` (MLX) and
`repo/build_nomlx`; the runs used a copy of the final tree's install (`scratch/keep/p2_snap_b`), the refusal a copy
of the source with `scratch/keep/refusal.patch` (`scratch/keep/build_refusal`), the block's control
`scratch/keep/build_base`. Dell: the final tree in `~/agent_runs/resources_a_linux/src_p2`, built with
gcc-toolset-15 without MLX. Every run started with `env -u MLX_ENABLE_TF32 -u MallocNanoZone` and records its start
and end load in its `run_info.txt` (paths under `/Users/hael/agent_runs/resources_a/scratch/real` unless named).

**Planned runs** (`solve3D nparts=0`, plus the key named; FSC 0.143 inside 3.886–5.022 Å for bgal and 2.984–3.710 Å
for strep; gates: every part's record echoes its allocation and runs its threads, no verified record above its
charged estimate, the thread cap; `scratch/tools/p2_gates.py`):

| run | plan | FSC 0.143 | wall | dense median | load at start |
| --- | --- | ---: | ---: | ---: | --- |
| bgal s1 `ngpus=1` | 2×10 GPU, 4 parts | 3.98 Å | 292 s | 1.88 s | 9.3 |
| bgal s2 `ngpus=1` | 2×10 GPU, 4 parts | 4.03 Å | 270 s | 1.89 s | 11.8 |
| strep s1 `ngpus=1` | 2×10 GPU, 4 parts | 3.05 Å | 341 s | 4.51 s | 9.6 |
| strep s2 `ngpus=1` | 2×10 GPU, 4 parts | 3.12 Å | 343 s | 4.50 s | 17.7 |
| bgal s1 `ngpus=0` | 2×10 CPU, 4 parts | 3.98 Å | 341 s | 2.56 s | 14.0 |
| bgal s2 `ngpus=0` | 2×10 CPU, 4 parts | 4.03 Å | 331 s | 2.57 s | 14.2 |
| strep s1 `ngpus=0` | 2×10 CPU, 4 parts | 3.27 Å | 523 s | 7.68 s | 10.5 |
| strep s2 `ngpus=0` | 2×10 CPU, 4 parts | 3.12 Å | 531 s | 5.48 s | 19.2 |
| bgal s1 `ncpus=8` | 1×4 GPU, 2 parts | 3.89 Å | 614 s | 4.46 s | 19.8 |
| strep s1 `ncpus=8` | 1×4 GPU, 2 parts | 3.12 Å | 1057 s | 13.56 s | 4.4 |

Every gate passes on every run; at `ncpus=8` the largest master team plus admitted lanes' threads is 8. At `ngpus=0`
the survey records the GPU as not looked at, no `gpu_device` is made and no GPU library call is counted. The four
GPU runs ran before the part's held term was added; that term only raises a part's charge, so their estimate gate
can only pass more widely. Peaks over seeds 1 and 2 (GB = 10^9 B, measured against charged, largest):

| set, route | part | master | native final |
| --- | --- | --- | --- |
| bgal, GPU | 5.70 / 6.48 | 8.23 / 22.77 | 20.69 / 61.80 |
| bgal, CPU | 2.15 / 2.84 | 2.86 / 5.09 | 6.87 / 7.77 |
| strep, GPU | 4.30 / 4.88 | 1.53 / 3.95 | 3.09 / 8.24 |
| strep, CPU | 1.46 / 1.56 | 0.68 / 1.17 | 1.09 / 1.22 |

The largest measured/estimate ratio of a part is 1.093 (strep, CPU, inside S = 1.10); of the master 0.921 and of the
final 0.934, both on the CPU route.

**Refused device** (`refusal_bgal_s1`, bgal s1 `ngpus=1` on the refusal build): FSC 4.03 Å; 164 part records ran on
the CPU route with "the device refused the references", 108 on the GPU route and 160 in passes without a GPU route;
all 432 allocations echoed; 0 of 541 verified records above charged; the largest part peak is 0.118 of its host
share. Before the fix of the refused part's record, 54 records measured above (`superseded_round4/`).

**Export gate's memory stress** (`flhb_plan`, all 162,408 particles, `nsample=10000 mskdiam=155 pgrp=c1`): complete
in 984 s (load 12.2 at start, 26.7 at end), FSC 0.143 4.30 Å; plan 2×10 GPU, 4 parts, host 9.8 of 71.3 GB, device
4.8 of 83.5 GB. The node's sampled peak was 43.60 GB, 42.3 % of 103.08 GB physical (limit 90 %). 368 of 368
allocations echoed, 0 of 461 verified records above charged. Peaks against charged: part 5.52 / 6.24 GB, master
3.75 / 9.60 GB, native final 25.15 / 82.88 GB. Phase 0's legacy run (`flhb_gate`, `nparts=3 nthr=10 mlx=yes`) took
698 s to 6.96 Å; the first planned attempt stopped at its start (*Decisions*, first item; `superseded_round4/`).

**Dell** (`ngpus=0`; plan 1×10 CPU lane, 2 parts, master team 10; decision 19's checks with
`scratch/tools/core_checks.py`; dell `~/agent_runs/resources_a_linux/runs/`, copied to `scratch/dell/`):

| run | FSC 0.143 | wall | checks |
| --- | ---: | ---: | --- |
| bgal, no binding | 4.03 Å | 13:09 | parts launched on their lane's cores, threads inside them, no core shared, master on its own: pass |
| bgal, `OMP_PROC_BIND=close OMP_PLACES=cores` | 4.03 Å | 17:32 | launch set inside the lane (libgomp binds to the first place), rest pass |
| strep, no binding | 3.12 Å | 18:52 | pass |
| strep, binding | 3.12 Å | 19:05 | the master's threads on 0–23 in 7 of 100 iterations, rest pass |

The bgal runs ran on the tree before the part's held term (bgal without binding also before the record's band);
their allocation, estimate and thread-cap gates pass. In strep with binding the 7 iterations are the first of
stages: idle OpenMP pool threads that the `solve3D` master's 24-thread children left bound to cores 10–23. SIMPLE
does not confine under binding (*Decisions*), so this is reported, not fixed.

**Timing** (decision 21; `time_<set>_{legacy,plan}_{1,2,3}`, alternating, the legacy layout `nparts=3 nthr=10
mlx=yes`; `scratch/tools/timing_verdict.py`): load at start 9.4–26.7
(`scratch/keep/tables/timing_verdict.txt`):

| set | legacy dense medians | planned dense medians | planned against legacy | legacy spread | whole run, legacy / planned |
| --- | --- | --- | ---: | ---: | --- |
| bgal | 1.410, 1.415, 1.420 s | 1.890, 1.895, 1.890 s | +33.6 % | 0.7 % | 197–200 s / 279–284 s |
| strep | 3.010, 3.130, 3.120 s | 4.380, 4.360, 4.370 s | +40.1 % | 3.9 % | 243–244 s / 341–346 s |

Verdict: slower than the spread on both sets. The planned plan is 2 GPU lanes × 10 threads and 4 parts beside the
master's 10-thread team (decision 12); the legacy layout is 3 × 10 with the waiting master on the lanes' cores.
Phase 0 measured the same gap per dense iteration on bgal (3 × 10 at 1.41 s). The exit takes the verdict either way;
the gap is left for a ruling on decision 12 for GPU-only plans.

**Block** (R9: the base and the final tree once each, legacy layout `nparts=3 nthr=10 mlx=yes`): `scratch/real/p2block_*`, start loads 12.2–22.2; each dataset's base run first, from
`scratch/keep/build_base`, then the final tree from `scratch/keep/p2_snap_b`; seed 1.

| run | wall (s) | final FSC 0.143 (Å) | dense median wall (s) |
| --- | ---: | ---: | ---: |
| bgal base | 206 | 3.89 | 1.41 |
| bgal final tree | 199 | 3.89 | 1.41 |
| strep base | 248 | 3.05 | 3.02 |
| strep final tree | 242 | 3.12 | 3.15 |

Both controls lie inside the FSC ranges, so the ranges stand. The memory tables of the two trees agree within their
spread between iterations, about 3 % (`scratch/keep/tables/mem_p2block_*.txt`); bgal's native-final master peaks at
20.47 and 20.83 GB, strep's dense workers at 7.06 and 7.02 GB. S per role on the final tree's legacy-path records
(`scratch/keep/tables/safety_p2block.txt`): part 1.055 (largest ratio 1.005, median over-estimate 4.3×), master
1.0 (0.451, 3.0×), final 1.0 (0.372, 2.8×); every verified record within the S in force (1.10, 1.0, 1.0). The
snapshot predates two edits of the final tree, a tester case and a line wrap, neither of which runs in `solve3D`.

**Gates.** Fast gate 15 of 15 on the three final trees: the M5 with MLX (`scratch/logs/p2_gate9.log`), the M5
without MLX (`scratch/logs/gate_nomlx.log`) and the dell (`~/agent_runs/resources_a_linux/gate_p2.log`).
`unit_parallel` passes 455 of 455 assertions on the M5 and 457 of 457 on the dell. `scripts/simple_check.py all`
passes on a copy of the tree without git, `check_docs_site.py` finds no problem, and
`scripts/align_fortran_decls.py --check` passes on every touched `.f90`.

**Files changed** (31 files, two of them new): `src/defs/simple_defs_resources.f90`; `src/fileio/simple_posix.c`,
`simple_syslib.f90`; `src/main/commanders/simple/simple_commanders_refine3D.f90`, `simple_commanders_solve3D.f90`;
`src/main/mlx/simple_gpu_budget.f90`, `simple_gpu_traffic_tester.f90`; `src/main/refine3D/simple_final_rec.f90`;
`src/main/resources/` (`simple_allocation_record.f90`, `simple_node.f90`, `simple_refine3D_demand.f90`,
`simple_resource_plan.f90` and its tester, `simple_resource_records.f90`); `src/main/solve/simple_solve3D_utils.f90`;
`src/main/strategies/parallelization/simple_refine3D_strategy.f90`; `src/main/strategies/search/`
(`simple_matcher_ptcl_batch.f90`, `simple_matcher_ptcl_io.f90`, `simple_strategy3D_matcher.f90`);
`src/utils/qsys/simple_qsys_ctrl.f90`; `.github/skills/simple-main-resources/SKILL.md`; the documents named above;
`AI_notes/specification/code_base_map.md` (the constants module's description, regenerated; its table row was added
first). Rows were added to the file table before `AI_notes/policies/README.md` and `code_base_map.md` were edited.

**Left open.** The planned GPU layout's 34–40 % gap to the best legacy layout (decision 12 for GPU-only plans). The
finite cgroup v2 check on Linux (R6). Under OpenMP binding the master's threads can share the
lanes' cores while parts run. The GPU route's master and final estimates are 2.5–3× their use (the MLX cache limit
charged in full). The report: [resources_subsystem_report.md](resources_subsystem_report.md).
