# One resources subsystem: what the node has, what a step needs, and the plan made from them

Status, 2026-12-13: planned. Base: `328a5b728`. Supersedes: none; section B of the
[thread budget proposal](thread_budget_and_safety.md) moves here for `refine3D` and `solve3D`. Depends on: Phases 0
and 2 of [mixed CPU and GPU lanes](mixed_cpu_gpu_parts.md) for the measured team sizes (validated: no; decision 9
says what runs without them). The mixed-lanes plan depends on this one from its Phase 3.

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

## 2. Contract

- **Off state.** Without `nparts=0`, `refine3D` and `solve3D` run as at the base: the same thread counts, budgets,
  part counts and outputs, byte for byte on Phase 0's deterministic outputs. On that path the subsystem's only
  code that may run is the survey and the estimates, written to the `RESOURCES` BENCH records (decision 7); no
  decision reads them.
- **One owner.** On the planned path (`nparts=0`) every number about cores, threads, memory shares, devices and
  concurrency comes from the plan. No strategy, matcher or device code computes one of its own.
- **Estimates are checked.** Every part's and the master's estimate is written beside its measured peak in the same
  record. An estimate under its measured peak after the frozen safety factor (decision 6) is a defect.
- **Fit or stop.** The planned path never admits a layout whose estimate does not fit the allowance. An iteration
  that admits no lane stops with the estimate, the allowance and the largest term in the message.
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
     set (`sched_getaffinity`) and the memory group's limit (`memory.max` of cgroup v2, when set), ported from the
     Python `hardware.py`; the GPU from `gpu_device` (usable, `memory_bytes`, `largest_buffer_bytes`, Metal's
     `max_working_set`) and whether its memory is the host's (Metal: yes).
   - `allowance` (in `simple_node.f90`): the node under the caps `ncpus` and `ngpus` (decision 8), less the reserves:
     4 GiB of device memory per GPU lane (*measured* on the CUDA toy, 0.5–3.7 GB of headroom; *guessed* on Metal) and
     10 % of host memory (the 90 % ceiling, *guessed*, ruled "ok" 2026-12-13).
   - `demand` (`simple_resource_demand.f90`): what one process of one role needs for one step: host bytes fixed,
     per batch particle and per thread; device bytes fixed and per batch particle; the useful thread range of its
     route (minimum, and the measured saturation of decision 9).
   - `resource_plan` (`simple_resource_plan.f90`): the decision, made by pure type-bound procedures from an
     allowance and demands: the lanes (kind, threads, cores, host and device share), the master's threads per phase,
     the run's part count, the batch, and per iteration the lanes admitted. It writes the `qsys` lane table and
     describes itself in one log line.
4. **Sizes stay with the code that allocates; the subsystem adds them up** (proposed). A step's estimator
   (`simple_refine3D_demand.f90`) composes size functions owned beside each allocation, so a change of an allocation
   and of its size is one edit:
   - existing: `matcher_memory_terms`, `matcher_block_kernel_bytes` (`strategies/search`), the `gpu_budget` terms
     (resident references, tile, cache);
   - new, each with an exact tester (the function against the bytes of the objects it describes, made at two
     sizes): the raw accumulators of a state half (`simple_reconstructor.f90`), the trailing chain
     (`simple_rec_trail_store.f90`), the sigma2 store (`simple_sigma2_state.f90`), the master's reprojection model
     and PCG working set (their owners in `volume` and `strategies/parallelization`), the particle buffer
     (`simple_matcher_ptcl_io.f90`).
   Roles: a part's iteration (matching, then its share of reconstruction under the raw hand-off), and the master's
   phases (sample and sigma2 preparation, waiting, merge, assembly with PCG and the NU filter, reprojection).
5. **Measured peaks** (proposed). A part runs one process per iteration, so its peak is `get_peak_rss_bytes` at its
   end. The master lives through the run, so its peak per phase is the largest `get_current_rss_bytes` sampled at the
   phase's start and end and by the `memreport` sampler, which the planned path turns on for the master at its
   default interval of 30 s. Device memory is `gpu_traffic`'s peak. On the M5, where the GPU's memory is the
   host's, Phase 0 shows whether MLX's buffers appear in the resident size; the record keeps the two apart either way.
6. **Safety factor** (proposed; *measured*, frozen at Phase 2's exit). S = the largest measured / estimated ratio
   over Phase 2's records per role, times 1.05 (*guessed* headroom), floored at 1.0. The plan charges S × estimate.
   If S exceeds 1.5 for a role, the estimate misses a term: find it and fix the estimator instead of freezing that S.
   The median over-estimate (estimate / measured) is reported, not gated.
7. **Records** (proposed). A BENCH family `RESOURCES`: the survey and allowance once per run; per iteration the plan
   (lanes, threads, cores, shares, batch, admitted lanes) and per part and master phase the estimate, the charged
   estimate and the measured peak. One log line per iteration: `RESOURCES <iter>: <lanes>×<nthr> <kind>, parts
   <n>, admitted <m>, host <charged>/<allowance> GB, device <charged>/<allowance> GB`.
8. **Keys** (ruled 2026-12-13 with the mixed-lanes plan, decision 15). `ncpus` caps the CPU threads of the whole
   run, master and lanes together; absent, every core of the allowance. `ngpus` caps the GPUs; absent, every usable
   one; 0, the CPU route everywhere. `nparts=0` asks for the plan. With `nparts=0` the `refine3D` and `solve3D`
   masters refuse `nthr`, `mlx` and `ncunits` in their command-line normalization, before `params%new`; workers
   receive `nthr` and `mlx` in their job description. `qsys_env` refuses `nparts=0` on any backend but the local
   one.
9. **Lanes and teams** (ruled 2026-12-13 with the mixed-lanes plan, decisions 4 and 6: "memory should dictate").
   The lanes are as many as the allowance holds at S × the part estimate and the cores hold at the route's team
   size, but no more GPU lanes than the GPU's saturation needs. Team sizes and saturation are constants per route
   in `src/defs/simple_defs_resources.f90`, frozen from the mixed-lanes plan's Phase 2; if it has not run, this
   plan's Phase 0 runs its decision 7 sweep on bgal and freezes them from that.
10. **Parts per run, lanes per iteration** (ruled 2026-12-13). The part count is fixed for a `refine3D` run (a
    `solve3D` stage is one run): K × the lanes admitted at its start, K = 2 (*guessed*; the mixed-lanes plan's
    Phase 5 measures K = 1, 2, 3). Before each iteration's sigma2 preparation the plan re-estimates the iteration
    and admits as many lanes as fit, never more than at the start, never changing the parts; the controller starts
    no part beyond the admitted lanes.
11. **Cores** (ruled 2026-12-13 with the mixed-lanes plan, decision 16). The master's team gets the lowest cores,
    each lane a disjoint set of the rest; on Linux the local backend submits a part under its lane's set with
    `taskset -c`; where `taskset` is missing it goes on unmasked unless `OMP_PROC_BIND` or `OMP_PLACES` is set,
    then refuses the planned layout. macOS: nothing is masked.
12. **The master's threads** (proposed; section B of the thread budget proposal, for this scope). On the planned
    path: while parts run, the master's team (its lowest cores, the team size of the CPU route); in master-only
    phases, every core of the allowance, capped by the phase's measured saturation where Phase 0 found one (PCG
    accumulation). `set_master_num_threads`, `rec3D_master_nthr` and their caps stay for the legacy path and the
    other programs.
13. **Budgets** (proposed). On the planned path `ptcl_buffer_budget` returns the lane's host share less its other
    terms, and `gpu_budget` divides the card by the GPU lanes running at once, both read from the plan.

Defaults taken without a question: the names `node`, `allowance`, `demand`, `resource_plan`, the BENCH family
`RESOURCES`, `simple_defs_resources.f90`, the folder guide `simple-main-resources` (a new skill, created in Phase 1),
K = 2, the 1.05 headroom.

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
| 0 | Base measurements | Identity cases, per-iteration memory tables, saturation, timing spread |
| 1 | Survey, keys, folder (identical) | Fast gate, `unit_parallel`, legacy identity, `info_machine` on the M5 and the dell |
| 2 | Size functions and estimates, recorded only (identical) | Exact size testers, legacy identity, S frozen |
| 3 | Plan and lane table (identical on the legacy path) | Planner table tests with mutation checks, `unit_parallel`, legacy identity |
| 4 | Planned path in `refine3D` and `solve3D` (result-changing on the planned path only) | Section 6's planned-run gates, legacy identity |
| 5 | Measurement and policy | Section 6's timing rule; the policy page |

## 6. Acceptance

- **Legacy identity** (every phase). Phase 0 runs bgal and strep `solve3D` seed 1 at `nparts=3 nthr=10 mlx=yes`
  twice and records which outputs repeat byte for byte (the merged row table, the half-maps); the exclusions are
  frozen there. Each later phase reruns both and requires those outputs unchanged.
- **Estimates.** Phase 2: every record's estimate within S (decision 6). Phases 4–5: no record's measured peak above
  its charged estimate, on every run.
- **Planned runs** (Phase 4). Complete `solve3D` with `nparts=0` on bgal and strep, seeds 1 and 2, at `ngpus=0` and
  `ngpus=1`, and once at `ncpus=8`: final FSC 0.143 within 3.886–5.022 Å and 2.984–3.710 Å (*measured*: two pooled
  ten-seed CPU profiles widened by one shell, [tile pipeline report](mlx_backend_tile_pipeline_report.md)); at
  `ncpus=8` never more than eight compute threads at once (sampled every 5 s from the process table); at
  `ngpus=0` no GPU call (`gpu_traffic`); routes as planned in BENCH. On the dell, the same at `ngpus=0` with
  `OMP_PROC_BIND=close OMP_PLACES=cores` in the starting shell, every running part's `Cpus_allowed_list` its lane's
  set.
- **Memory stress** (Phase 4). The export gate (`~/data/exp_gate_FlhB`, all 162,408 particles, `nsample=10000`,
  `mskdiam=155`, the project built as in the mixed-lanes plan's Phase 0) completes one planned `solve3D` with the
  node's peak below 90 % of physical memory and no record above its charged estimate.
- **Timing** (Phase 5; *measured* spread). The relative spread is Phase 0's two repeats' median dense-iteration
  walls, their difference over their mean. On bgal and strep the planned layout's median dense-iteration wall is
  within that spread of the best legacy layout measured (Phase 0, and the mixed-lanes plan's Phase 2), or faster;
  three alternating pairs.

## 7. Common rules and stop conditions

- No new parameter beyond `ncpus`, `ngpus` and `nparts=0`; a layout forced for a measurement is a scratch patch,
  never a key; no tolerance relaxed; fix as you go with a file-table row first; `scripts/align_fortran_decls.py` on
  every touched `.f90`. Code comments are self-contained: none cites this plan, a decision, a section or another
  document.
- Testers go into the existing `unit_parallel` suite (the CTest budget stays).
- Timing on an idle machine with the load recorded, compared layouts in alternating order, per-iteration medians
  beside sums.
- Stop for: changed legacy outputs; an S above 1.5 that a missing term does not explain; a measured peak above its
  charged estimate in Phases 4–5; a planned decision that needs a key beyond decision 8; an edit outside the file
  table; missing data.
- Gates no ruling waives: legacy identity, the exact size testers, the estimate gate of Phases 4–5, the fast gate.

## 8. Phases

The M5 runs every phase; the dell runs Phase 1's survey and Phase 4's Linux check.

- **Phase 0, baseline.** Release build with MLX, the fast gate, `unit_parallel`; the machine (cores by kind, memory,
  MLX version, load). The identity runs of section 6 with `memreport=yes`, keeping per iteration each part's peak
  RSS, the master's RSS at its phase ends and the GPU's peak. One export-gate `solve3D` at `nparts=3 nthr=10
  mlx=yes`, recorded the same way. On bgal, PCG accumulation wall at 4, 8, 16 and 30 master threads. If the
  mixed-lanes plan's Phase 2 has not run, its decision 7 sweep on bgal.
  Exit: the identity exclusions; per role and dataset a table of peak memory per iteration with its spread within
  each stage (largest over smallest); whether MLX's buffers show in the M5's resident size; PCG saturation; team
  sizes; the timing spread.
- **Phase 1, survey, keys and folder.** `src/main/resources/` with `resources.inf`, `CLAUDE.md` and the skill;
  `node` and `allowance`; the Linux CPU-set and memory-group reads in `simple_posix.c` if missing;
  `info_machine` prints the survey and allowance; `ncpus`, `ngpus` and `nparts=0` parsed, in the UI, and refused as
  decision 8 says (planned path not yet reachable: `nparts=0` stops with "not yet" until Phase 4).
  Exit: fast gate (including `guide_imports`), `unit_parallel` with the survey's table tests on synthetic nodes,
  `info_machine` on the M5 and the dell, legacy identity.
- **Phase 2, size functions and estimates.** Decision 4's new size functions with exact testers; `demand` and
  `simple_refine3D_demand.f90`; the `RESOURCES` records written on the legacy path (estimates only). Rerun Phase
  0's runs; freeze S per role (decision 6).
  Exit: the size testers pass; every Phase 2 record within S; S per role, the median over-estimate and the largest
  term per role recorded here; legacy identity.
- **Phase 3, plan and lane table.** `resource_plan` (decisions 9–12) and the lane table in `src/utils/qsys`;
  `qsys_ctrl` writes a part's script when it submits it to a free lane, from the lane's values, under its cores;
  admitted lanes bound the controller. Table tests on synthetic allowances: the M5 (30 cores of two kinds, 96 GB
  shared with the GPU), the Blackwell workstation (96 cores, 47.8 GiB card), a 16-core 64 GB Linux box without GPU,
  and each with `ncpus=8` and `ngpus=0`; each test mutation-checked (plant a wrong lane count, a core overlap, a
  share above the allowance; the test fails; remove the plant).
  Exit: `unit_parallel` with the planner and lane-table cases; legacy identity.
- **Phase 4, the planned path.** Wire `refine3D` (master: plan at the start, admission each iteration, job
  descriptions per lane, the master's threads per phase, the budgets of decision 13) and `solve3D` (caps and
  `nparts=0` to each stage; the final reconstruction child gets the master's allocation).
  Exit: section 6's planned runs, the Linux check on the dell and the memory stress run; legacy identity.
- **Phase 5, timing and policy.** Section 6's timing rule. Write `doc/policies/resources_policy.md` (the subsystem,
  its records, how a new client adds its estimator), and mark section B of the thread budget proposal as moved for
  this scope. Report in `resources_subsystem_report.md`.
  Exit: the timing verdict recorded either way; the policy page; the report.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/resources/resources.inf`, `src/main/resources/CLAUDE.md`, `.github/skills/simple-main-resources/SKILL.md` | the folder and its guide (new) | 1 |
| `src/main/resources/simple_node.f90`, `simple_node_tester.f90` | `node` and `allowance` (new) | 1 |
| `src/main/resources/simple_resource_demand.f90`, `simple_refine3D_demand.f90`, `simple_refine3D_demand_tester.f90` | demands and the refine3D estimators (new) | 2 |
| `src/main/resources/simple_resource_plan.f90`, `simple_resource_plan_tester.f90` | the plan and its table tests (new) | 3 |
| `src/main/resources/simple_resource_bench.f90` | the `RESOURCES` records (new, if not in the plan's module) | 2, 3 |
| `src/defs/simple_defs_resources.f90` | reserves, headroom, K, team sizes and saturation (new) | 1–3 |
| `src/fileio/simple_posix.c`, `src/fileio/simple_syslib.f90` | the Linux CPU set and memory-group limit, if missing | 1 |
| `src/main/commanders/simple/simple_commanders_checks.f90` | `info_machine` prints the survey | 1 |
| `src/main/params/simple_parameters.f90`, `simple_parameters_parse.f90`, `simple_parameters_phases.f90` | `ncpus`, `ngpus`, `nparts=0` | 1 |
| `src/main/ui/simple_ui_params_common.f90`, `src/main/ui/simple/simple_ui_refine3D.f90`, `simple_ui_solve3D.f90` | the keys and the help of `nparts` | 1 |
| `src/main/commanders/simple/simple_commanders_refine3D.f90`, `simple_commanders_solve3D.f90` | the master's refusal; the plan at the start | 1, 4 |
| `src/main/volume/simple_reconstructor.f90`, `simple_rec_trail_store.f90`, `src/main/sigma2/simple_sigma2_state.f90` | size functions and their testers' cases | 2 |
| `src/main/strategies/search/simple_matcher_memory.f90`, `simple_matcher_ptcl_io.f90`, `simple_matcher_ptcl_batch.f90` | sizes if needed; the budgets from the plan | 2, 4 |
| `src/main/mlx/simple_gpu_budget.f90` | its terms as sizes; divided by the GPU lanes at once | 2, 4 |
| `src/utils/qsys/simple_qsys_lanes.f90`, `simple_qsys_lanes_tester.f90` | the lane table (new) | 3 |
| `src/utils/qsys/simple_qsys_ctrl.f90`, `simple_qsys_local.f90`, `simple_qsys_env.f90`, `simple_qsys_ctrl_tester.f90` | submission by lane, the cores, the backend check | 1, 3 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90`, `simple_rec3D_exec.f90` | the planned path: admission, job descriptions, the master's threads; size functions of the reprojection model and PCG | 2, 4 |
| `src/main/solve/`, `src/main/refine3D/simple_final_rec.f90` | caps and `nparts=0` to the stages and the final child | 4 |
| `src/main/commanders/test/simple_commanders_test_class.f90`, `src/main/ui/simple_test/simple_test_ui_class.f90` | the new testers in `unit_parallel` | 1–3 |
| `docs/` pages naming `nparts`, `ncunits`, `nthr` or `mlx` for `refine3D`/`solve3D` | the planned path, if needed (skill `simple-docs-site`) | 5 |
| `doc/policies/resources_policy.md` (new), `doc/implementation_notes/planned/thread_budget_and_safety.md`, this note, `resources_subsystem_report.md` | policy, the move of section B, progress, report | all; 5 |

## Progress

(one entry per phase, written by the run)
