# Resources subsystem: report of run `resources_a` (2026-12-13 to 14)

Plan: [resources_subsystem.md](resources_subsystem.md). Base SIMPLE `275496e6fd0d670f0f1ab4615d2600b0085df7a0`,
mlx-fortran `f0c2ac227fdaf72b4ca0f1fa13e2dff04c67b04c`; Apple M5 Ultra (30 cores, 96 GiB unified) and the dell
(Intel Core Ultra 9 285, 24 cores, 62.3 GiB, no GPU). Nothing is committed. Paths under `scratch/`, `review/` and
`state/` are under `/Users/hael/agent_runs/resources_a`.

## 1. What was learned

**Memory per process, estimated and measured** (planned runs, seeds 1 and 2; GB = 10^9 B; measured is the
process's footprint high-water mark on macOS; the charged estimate includes the safety factor S = 1.10 for a part
and 1.0 for the master and the final):

| set, route | part: measured / charged (largest) | master: measured / charged | native final: measured / charged |
| --- | --- | --- | --- |
| bgal, GPU (`ngpus=1`) | 5.70 / 6.48 GB | 8.23 / 22.77 GB | 20.69 / 61.80 GB |
| bgal, CPU (`ngpus=0`) | 2.15 / 2.84 GB | 2.86 / 5.09 GB | 6.87 / 7.77 GB |
| strep, GPU | 4.30 / 4.88 GB | 1.53 / 3.95 GB | 3.09 / 8.24 GB |
| strep, CPU | 1.46 / 1.56 GB | 0.68 / 1.17 GB | 1.09 / 1.22 GB |
| export gate (FlhB, 162,408 particles), planned | 5.52 / 6.24 GB | 3.75 / 9.60 GB | 25.15 / 82.88 GB |

No verified record measured above its charged estimate in any final-code run (461 verified records on the export
gate, 541 on the refused device, and every planned run's). The largest measured/estimate ratio of a part is 1.093
(strep, CPU), inside S. On the GPU route the master's and the final's estimates are 2.5–3× what they use, because
MLX's cache limit is charged in full. **The planned layout is not as fast as the best legacy one**: its median dense
iteration is 33.6 % slower on bgal and 40.1 % slower on strep, far outside the legacy runs' spreads (0.7 % and
3.9 %), because it runs two GPU lanes of ten threads beside a reserved ten-thread master team where the best legacy
layout runs three lanes and lets the waiting master share their cores.

Findings, with their evidence:
1. *MLX's cache of freed buffers is most of a GPU process's footprint* (Phase 0): 13.8 GB in bgal's native-final
   master beside a 9.8 GB allocator peak; 7.6 GB in an export-gate dense worker beside 1.0 GB. An estimate that
   leaves the cache out is wrong by a factor; capping it through `gpu_budget%cap_cache` is what makes a GPU lane's
   charge small enough to plan.
2. *The process's held memory is a term of its own* (Phase 2). The master's iterations on the CPU route measured
   twice their summed size functions (595 MB against 297 MB at box 88), and the first dense iteration of a stage
   measured 2–14 % above a part's estimate. What a process already holds (project, builder, memory earlier stages left in the
   footprint) belongs to no allocation, so the estimate charges the footprint at the iteration's start.
3. *A refused device must keep its charge.* A GPU lane whose references are refused falls back to the CPU route
   inside its host share; its record must keep the GPU budget's tile and cache, or the fallback measures above it
   (54 of 541 records before the fix, 0 after).
4. *Charging non-planning children `refine3D`'s demand at the native box refuses large sets*: FlhB was refused
   before its first stage (29.1 GB per part beside 83.0 GB for the master, against 71.9 GB). Those children size
   their own buffers; they now get a layout of cores and GPU only.
5. *On Linux, OpenMP binding and lane pinning interact.* With `OMP_PROC_BIND=close`, libgomp binds the main thread
   to the first place before any region, so a part's launch set is one core of its lane; and idle pool threads of
   the `solve3D` master's 24-thread children stay on cores 10–23, so in 7 of 100 strep iterations the master's
   threads were seen outside its own cores while parts ran.
6. *Two runs of the unchanged base differ in every compared product* (Phase 0): the symmetry-axis search after
   stage 4 does not repeat with several threads. Ruling R9 dropped byte identity; the legacy path is guarded by
   the fast gate and `unit_parallel`.

## 2. What changed, phase by phase

| phase | files | diff | what |
| --- | ---: | --- | --- |
| 0 | 8 | `review/phase_0.diff` | MLX cache readings beside the allocator peaks (matcher devices, PCG device), the PCG record's cache, the constants module (unused) |
| 1 | 45 | `review/phase_1.diff` | `src/main/resources/` (node, allowance, demand, refine3D estimators, plan, allocation records, `RESOURCES` records, testers), keys `ncpus`, `ngpus`, `nparts=0`, size functions beside their allocations, the lane table, the folder guide |
| 2 | 31 | `review/phase_2.diff` | the planned path in `refine3D` and `solve3D`, the part's allocation record read and echoed, the MLX cache cap, Linux lane pinning, the policy page, the docs pages |

Phase 2 in detail: the plan's Progress entry "Phase 2".

## 3. Decisions taken under delegation

Each is recorded in the plan's Progress entry of its phase.
- Phase 1: on a node smaller than a master team and a lane team the plan halves the cores; a GPU lane's MLX cache
  limit is one more working set of its device demand (*guessed*); the trailing chain's size is a bound.
- Phase 2:
  - `solve3D`'s non-planning children (symmetry search, reconstructions, reprojection, the native final) run one
    layout of the node's cores and GPU under the caps, with no memory charged (`plan_cores`), made at the
    master's start. Charging them `refine3D`'s demand refused FlhB (finding 4).
  - A planned final reconstruction keeps the legacy final's shape (parts and threads of that layout); its master
    phases take every core.
  - The master's affinity on Linux is restricted for every thread of the process by thread id, outside any
    parallel region; under OpenMP binding nothing is restricted.
  - Decision 19's launch check under binding: the launch set lies inside the lane's set (equal without binding).
  - Decision 19's thread cap is checked from what the master and the parts declare (master team plus admitted
    lanes' threads, each part's threads), not from region-by-region records.
  - Decision 11: SIMPLE reads no environment variable, so a missing `taskset` with binding variables set is not
    refused; a part runs on its lane's cores wherever `taskset` exists.
  - The master's, the final's and a part's estimates charge the footprint held at their start (finding 2); a part
    not yet launched has no such reading, so the plan charges none there and relies on S.
  - The refusal of decision 18 is exercised by a scratch patch (`scratch/keep/refusal.patch`) that shrinks the
    tile a device load is checked against 4096-fold.

## 4. Deviations from the plan

- Ruling R9: no byte identity in any phase; a block is the base and the phase's tree once each on bgal and strep.
- Ruling R10: the GPU constants are the fastest GPU-only layout that uses every core, renamed
  `RES_GPU_ONLY_LANES`/`RES_GPU_ONLY_NTHR`; never the GPU's saturation.
- The "held at start" terms are readings of the process's footprint, not size functions beside an allocation.
- The non-planning children of `solve3D` take cores and threads from the plan, but their memory budgets are their
  own programs' (contract "one owner" holds for cores, threads and routes there, not for memory shares).
- The master's thread confinement is not applied under OpenMP binding, and its 24-thread children's idle pool
  threads stay where binding put them (finding 5).
- Files changed outside the table, each added to the table first: Phase 0 the matcher device files and the GPU
  traffic tester; Phase 1 `simple_polarft_calc.f90`, `simple_polarft_core.f90` and the shift-map tester (the
  reference bank's size); Phase 2 `AI_notes/policies/README.md` and `AI_notes/specification/code_base_map.md` (the
  constants module's description, regenerated after R10).
- The planned GPU layout is 2 lanes × 10 threads with 4 parts, not the legacy best 3 × 10: the plan keeps a
  10-thread master team beside its lanes. The timing gate of section 6 is therefore not met: the planned layout is slower than the best legacy layout
  (section 5). The exit takes the verdict either way; it is reported, not fixed (section 6).

## 5. Evidence against the baseline

- **Fast gate and `unit_parallel`**: 15 of 15 suites on the M5 with MLX, the M5 without MLX and the dell (final
  trees); `unit_parallel` 455 of 455 assertions on the M5 and 457 of 457 on the dell; `simple_check.py all` and
  `check_docs_site.py` clean.
- **Planned runs** (final FSC 0.143 inside 3.886–5.022 Å for bgal and 2.984–3.710 Å for strep; every gate: each part's
  record equals its allocation, part threads equal the allocation's, no verified record above its charged
  estimate, the thread cap):

  | run | FSC 0.143 | wall | dense median | gates |
  | --- | ---: | ---: | ---: | --- |
  | bgal s1 GPU | 3.98 Å | 292 s | 1.88 s | pass |
  | bgal s2 GPU | 4.03 Å | 270 s | 1.89 s | pass |
  | strep s1 GPU | 3.05 Å | 341 s | 4.51 s | pass |
  | strep s2 GPU | 3.12 Å | 343 s | 4.50 s | pass |
  | bgal s1 CPU | 3.98 Å | 341 s | 2.56 s | pass |
  | bgal s2 CPU | 4.03 Å | 331 s | 2.57 s | pass |
  | strep s1 CPU | 3.27 Å | 523 s | 7.68 s | pass |
  | strep s2 CPU | 3.12 Å | 531 s | 5.48 s | pass |
  | bgal s1 `ncpus=8` | 3.89 Å | 614 s | 4.46 s | pass; thread cap 8 ≤ 8 |
  | strep s1 `ncpus=8` | 3.12 Å | 1057 s | 13.56 s | pass; thread cap 8 ≤ 8 |

  At `ngpus=0` no GPU device was made and no GPU library call was made. Loads at start 4–20 (`run_info.txt`).
- **Refusal** (bgal s1 GPU, refusal patch): FSC 4.03 Å; 164 part records on the CPU route with "the device refused
  the references", 108 on the GPU route; all 432 allocations echoed; 0 of 541 verified records above charged;
  the largest part peak 0.118 of its host share.
- **Memory stress** (FlhB, 162,408 particles, `nparts=0`): complete in 984 s, load 12.2 at start and 26.7 at end, final FSC 0.143
  4.30 Å; plan 2×10 GPU, 4 parts, host 9.8 of 71.3 GB, device 4.8 of 83.5 GB; the node's sampled peak 43.60 GB, 42.3 %
  of 103.08 GB physical (gate: below 90 %); 368 of 368 allocations echoed; 0 of 461 verified records above charged.
  Phase 0's legacy run (`nparts=3 nthr=10 mlx=yes`) took 698 s and reached 6.96 Å.
- **Timing** (decision 21): three alternating pairs per set on the final tree, legacy `nparts=3
  nthr=10 mlx=yes` against `nparts=0`, load at start 9.4–26.7 (`scratch/keep/tables/timing_verdict.txt`):

  | set | legacy dense medians | planned dense medians | planned against legacy | legacy spread | whole run, legacy / planned |
  | --- | --- | --- | ---: | ---: | --- |
  | bgal | 1.410, 1.415, 1.420 s | 1.890, 1.895, 1.890 s | +33.6 % | 0.7 % | 197–200 s / 279–284 s |
  | strep | 3.010, 3.130, 3.120 s | 4.380, 4.360, 4.370 s | +40.1 % | 3.9 % | 243–244 s / 341–346 s |

  Verdict: the planned layout is slower than the spread on both sets.
- **Dell** (`ngpus=0`, 1 lane × 10 threads and a 10-thread master):

  | run | FSC 0.143 | wall | decision 19 checks |
  | --- | ---: | ---: | --- |
  | bgal, no binding | 4.03 Å | 13:09 | all pass |
  | bgal, `OMP_PROC_BIND=close OMP_PLACES=cores` | 4.03 Å | 17:32 | launch within lane (bound to its first core); rest pass |
  | strep, no binding | 3.12 Å | 18:52 | all pass |
  | strep, binding | 3.12 Å | 19:05 | master outside its cores in 7 of 100 iterations (finding 5); rest pass |

- **Block** (base and final tree, legacy layout `nparts=3 nthr=10 mlx=yes`): bgal 206 / 199 s, 3.89 / 3.89 Å, dense median 1.41 / 1.41 s;
  strep 248 / 242 s, 3.05 / 3.12 Å, 3.02 / 3.15 s (base / final, start loads 12.2–22.2). The memory tables agree
  within about 3 %. S per role on the final tree's legacy records: part 1.055, master 1.0, final 1.0; every verified
  record within S.

## 6. Left open for the maintainer

- *Reported, not gated*: the planned GPU layout is 34–40 % slower than the best legacy layout on the M5. Under
  decision 12 the master keeps a ten-thread team while parts run, leaving 20 cores for two GPU lanes; the best
  legacy layout is three lanes of ten with the master waiting on their cores (R10's 3 × 10). Closing the gap needs
  a ruling on decision 12 for GPU-only plans (the master's team while parts run, or a third lane sharing it).
  Under OpenMP binding the master's threads can share the lanes' cores while parts run
  (finding 5); options are to confine under binding too, or to shrink the OpenMP pool after a 24-thread child.
  The master's and the final's GPU-route estimates are 2.5–3× their use, which costs lanes on smaller cards.
- *Data-dependent*: the MLX cache limit of a GPU lane is a guess (one more working set); the first dense iteration
  of a stage is the tightest a part gets (ratio up to 1.093).
- *Follow-up runs*: the finite cgroup v2 check on a Linux node with cgroup v2 (R6); a planned run on a 96-core
  node with a discrete card.
- *For mlx-fortran*: nothing found missing; the cache limit is set through the library's existing API.

## 7. Commit message

```
Resources: plan refine3D and solve3D from the node (nparts=0)

refine3D and solve3D with nparts=0 survey the node, plan lanes, threads, part
count and memory shares from estimates of every allocation, re-admit lanes
before each iteration and write each part's allocation record, which the part
reads for its particle buffer, its GPU share and its MLX cache limit. ncpus
and ngpus cap the plan. Every process writes a RESOURCES record that puts its
estimate beside its measured peak. Without nparts=0 the legacy path is
unchanged apart from those records. Policy: AI_notes/policies/resources_policy.md.
```

## 8. Working tree against the base

`git status --porcelain`:

```
 M AI_notes/notes/README.md
 M doc/implementation_notes/planned/resources_subsystem.md
 M AI_notes/notes/planned/thread_budget_and_safety.md
 M AI_notes/policies/README.md
 M docs/guides/project_workflows.md
 M docs/installation.md
 M docs/tutorials/betagal/index.md
 M src/fileio/simple_posix.c
 M src/fileio/simple_stack_read_session.f90
 M src/fileio/simple_syslib.f90
 M src/main/commanders/simple/simple_commanders_checks.f90
 M src/main/commanders/simple/simple_commanders_refine3D.f90
 M src/main/commanders/simple/simple_commanders_solve3D.f90
 M src/main/commanders/test/simple_commanders_test_class.f90
 M src/main/mlx/simple_gpu_budget.f90
 M src/main/mlx/simple_gpu_device.f90
 M src/main/mlx/simple_gpu_traffic.f90
 M src/main/mlx/simple_gpu_traffic_tester.f90
 M src/main/opt/simple_pcg_solver.f90
 M src/main/params/simple_parameters.f90
 M src/main/params/simple_parameters_parse.f90
 M src/main/params/simple_parameters_phases.f90
 M src/main/pftc/mlx/simple_pftc_tile_mlx.f90
 M src/main/pftc/mlx/simple_pftc_view_device_mlx.f90
 M src/main/pftc/simple_polarft_calc.f90
 M src/main/pftc/simple_polarft_core.f90
 M src/main/pftc/simple_polarft_shiftmap_tester.f90
 M src/main/refine3D/simple_final_rec.f90
 M src/main/sigma2/simple_sigma2_state.f90
 M src/main/solve/simple_solve3D_utils.f90
 M src/main/strategies/parallelization/simple_rec3D_exec.f90
 M src/main/strategies/parallelization/simple_refine3D_strategy.f90
 M src/main/strategies/search/simple_matcher_ptcl_batch.f90
 M src/main/strategies/search/simple_matcher_ptcl_io.f90
 M src/main/strategies/search/simple_strategy3D_matcher.f90
 M src/main/ui/simple/simple_ui_refine3D.f90
 M src/main/ui/simple/simple_ui_solve3D.f90
 M src/main/ui/simple_test/simple_test_ui_class.f90
 M src/main/ui/simple_ui_params_common.f90
 M src/main/volume/mlx/simple_rec_device_mlx.f90
 M src/main/volume/simple_rec_trail_store.f90
 M src/main/volume/simple_rec_trail_store_tester.f90
 M src/main/volume/simple_reconstructor.f90
 M src/main/volume/simple_reconstructor_tester.f90
 M src/utils/qsys/simple_qsys_ctrl.f90
 M src/utils/qsys/simple_qsys_env.f90
?? .github/skills/simple-main-resources/
?? doc/implementation_notes/planned/resources_subsystem_report.md
?? AI_notes/policies/resources_policy.md
?? src/defs/simple_defs_resources.f90
?? src/main/resources/
?? src/main/strategies/search/simple_matcher_ptcl_io_tester.f90
?? src/utils/qsys/simple_qsys_lanes.f90
```

`git diff --stat 275496e6` (tracked files; the new files are listed above):

```
 AI_notes/notes/README.md                 |   2 +-
 .../planned/resources_subsystem.md                 | 651 ++++++++++++++++++++-
 .../planned/thread_budget_and_safety.md            |   6 +
 AI_notes/policies/README.md                             |   1 +
 docs/guides/project_workflows.md                   |   8 +
 docs/installation.md                               |   7 +
 docs/tutorials/betagal/index.md                    |   3 +
 src/fileio/simple_posix.c                          | 114 +++-
 src/fileio/simple_stack_read_session.f90           |  10 +-
 src/fileio/simple_syslib.f90                       |  47 ++
 .../commanders/simple/simple_commanders_checks.f90 |  31 +-
 .../simple/simple_commanders_refine3D.f90          |  12 +
 .../simple/simple_commanders_solve3D.f90           |   4 +
 .../test/simple_commanders_test_class.f90          |   6 +-
 src/main/mlx/simple_gpu_budget.f90                 |  28 +-
 src/main/mlx/simple_gpu_device.f90                 |   8 +
 src/main/mlx/simple_gpu_traffic.f90                |  26 +-
 src/main/mlx/simple_gpu_traffic_tester.f90         |  16 +-
 src/main/opt/simple_pcg_solver.f90                 |  10 +-
 src/main/params/simple_parameters.f90              |   2 +
 src/main/params/simple_parameters_parse.f90        |   2 +
 src/main/params/simple_parameters_phases.f90       |   4 +
 src/main/pftc/mlx/simple_pftc_tile_mlx.f90         |  16 +-
 src/main/pftc/mlx/simple_pftc_view_device_mlx.f90  |   6 +-
 src/main/pftc/simple_polarft_calc.f90              |   7 +-
 src/main/pftc/simple_polarft_core.f90              |   9 +
 src/main/pftc/simple_polarft_shiftmap_tester.f90   |   8 +
 src/main/refine3D/simple_final_rec.f90             |  33 +-
 src/main/sigma2/simple_sigma2_state.f90            |   9 +
 src/main/solve/simple_solve3D_utils.f90            |  37 ++
 .../parallelization/simple_rec3D_exec.f90          |  19 +-
 .../parallelization/simple_refine3D_strategy.f90   | 176 +++++-
 .../search/simple_matcher_ptcl_batch.f90           |  26 +-
 .../strategies/search/simple_matcher_ptcl_io.f90   |  34 +-
 .../search/simple_strategy3D_matcher.f90           |  95 ++-
 src/main/ui/simple/simple_ui_refine3D.f90          |   4 +-
 src/main/ui/simple/simple_ui_solve3D.f90           |   4 +-
 src/main/ui/simple_test/simple_test_ui_class.f90   |   2 +-
 src/main/ui/simple_ui_params_common.f90            |   9 +
 src/main/volume/mlx/simple_rec_device_mlx.f90      |   4 +-
 src/main/volume/simple_rec_trail_store.f90         |  16 +-
 src/main/volume/simple_rec_trail_store_tester.f90  |  25 +
 src/main/volume/simple_reconstructor.f90           |  64 +-
 src/main/volume/simple_reconstructor_tester.f90    |  78 +++
 src/utils/qsys/simple_qsys_ctrl.f90                |  46 +-
 src/utils/qsys/simple_qsys_env.f90                 |   2 +
 46 files changed, 1592 insertions(+), 135 deletions(-)
```

## 9. After the run: the layout rule (2026-12-14)

The run's work was put on master `ca91f2bf2` (two documentation conflicts) and its layout rule replaced in the
same change. Decision 12's reserved master team and the constants of the one-kind layouts (a CPU lane's ten
threads, three GPU lanes of ten, two parts per lane) are gone. The rule is now the policy's
([resources_policy.md](../../policies/resources_policy.md), "The planned layout"):

- as many lanes as the charged memory holds, at most one per five cores;
- the cores split evenly over the lanes;
- no cores reserved for the master, which computes only while no lane does;
- GPU lanes first, as many as host and device memory hold, the other lanes on the CPU;
- one part per lane.

Why: the master's reservation cost the planned path the 34–40 % of section 1. In the M5's first look of the same
day (bgal, 1,500 sampled particles) the master's log showed it and the parts computing in turn, and a lane of five
threads filled as many particles per thread as one of ten (GPU lanes 99–107 against 96 particles per second and
thread; a CPU lane 76).

What changed in code: `resource_plan%new` plans one lane count and `plan_refine3D` searches the counts downwards;
a plan holds the GPU lanes among its lanes; a part takes its route from its allocation record; the master's
confinement to its team and the call that did it (`simple_process_affinity`) are removed.

Checked on dell2 (16 cores, no GPU; gfortran 15.2.0, Release, `USE_MLX=OFF`): the build has linker warnings
only, the fast gate passes 15 of 15, `unit_parallel` passes 8 groups (the planner's suite 260 checks), and a
planned `solve3D` on bgal (`nparts=0`, 1,500 sampled particles, seed 1) ran three CPU lanes of five threads to
3.89 Å at FSC 0.143 in 12 min 52 s.

Not checked: a build with MLX, a GPU lane, and a layout of both kinds; no timed comparison of this rule with a
legacy layout exists. Sections 1 and 5 describe the layout as the run left it.

