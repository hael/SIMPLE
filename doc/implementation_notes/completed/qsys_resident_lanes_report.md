# Resident worker lanes in local qsys: report of the run of Phases 0-2

Run `qsys_resident`, 2026-12-14/15, on the dell (Oracle Linux 8.10, Core Ultra 9 285: CPUs 0-7 performance, 8-23
efficiency cores, no GPU; gfortran 15.2.1). Base: master `130961d73` (ruling R4). Plan:
[qsys_resident_lanes.md](qsys_resident_lanes.md); its Progress section holds the detail of each phase. Nothing is
committed; the whole change is the working tree.

## 1. What was learned

- **At one thread, resident CPU refinement reproduces the script path byte for byte.** The Phase 0 labels job (three
  states, 3 000 particles, `refine=prob`, `nparts=6 ncunits=2`) on `qsys_name=local_resident` agrees with the Phase 0
  local control in all 115 per-iteration scientific products of 49 files over three iterations (half-maps, sigma2 store
  and part records, pose documents, readouts, state files, FSCs); the project differs only in the job record of the
  command line, which names the queue. The same holds for the inherited selection (a project saved as resident), a
  pass with three empty parts followed by the continuous follow-up at the same iteration, and one lane running the same
  part twice or two parts in either order against fresh processes. At eight threads every truth gate of the route
  passes with the local control's values.
- **What residency removes from the master's wait here.** The bgal replay of Phase 0 (`solve3D` stages 1-3, 53 passes
  of six parts on two units of six threads), the two paths alternating, twice each, on the final build: local 247.3 and
  247.2 s, resident 218.8 and 222.0 s (-10.9 %); the master's summed wait 136.1/135.2 s against 109.9/111.6 s
  (-18.4 %). Two effects are in that: residency, and the lanes' placement (`taskset`: the unmasked script parts spent
  77-80 % of their samples on the efficiency cores, the lanes 42 %, the first lane's six CPUs being performance cores).
  With both paths inside one mask of CPUs 0-11 (the lanes then unmasked, as the scripts), residency alone: 214.7 against
  203.7 s (-5.1 %), waits 130.3 against 119.5 s, 0.20 s a pass. On one monotonic clock JOB and DONE cross the pipes in
  0.1 ms and a lane's next JOB leaves 0.2 ms after its DONE (the scripts: a unit's next part 45-47 ms after a sentinel);
  a part's handler takes 0.51 s where its process lived 0.87-0.89 s.
- **A lane kept the memory its parts freed; it now hands it back.** Part 1 five times on one lane grew 26 MiB beyond
  an allowance of 4 MiB fixed beforehand from fresh lanes; the same lanes under glibc settings that return freed memory
  stayed flat, so the C library, not the parts, kept it. A lane now calls `malloc_trim` after each part, before DONE
  (6-7 ms a part at six threads, timestamped in DONE): growth 0.6 MiB, and over the bgal stages a lane holds 26-35 MiB
  between parts where it held up to 414 MiB.
- **Open for the Mac:** the process cases (R2), the C code's guarded places (listed in Phase 1's Progress), lanes
  unmasked there (no CPU mask), and all of Phase 3 (GPU lanes).

## 2. What changed, phase by phase

Diffs: `review/phase_0.diff`, `review/phase_1.diff`, `review/phase_2.diff` under the run directory.

- **Phase 0 (3 files):** the plan (rulings R1, R3, R4), the labels workflow test (the public-entry suites
  `labels_prepare` and `labels_public`), the `qsys control` tester (the local and persistent-worker part scripts pinned,
  real local parts and a failing part).
- **Phase 1 (7 new files, 10 edited):** the framed pipe (extracted from the stream pipe, which is now an adapter), the
  resident frame codec, the lane side (`simple_private_exec --resident`), the pool (an allocatable component of
  `qsys_env`), dispatch on completion in `qsys_ctrl`, the C block in `simple_posix.c` (spawn on descriptors 3/4,
  SIGPIPE-safe writes, reaping, the parent watchdog, the CPU mask), the process cases under `forked_process`.
- **Phase 2 (20 files edited, 1 new):** `qsys_name=local_resident` (selection and refusal in `qsys_env`, the pool
  started by distributed `refine3D` and stopped in its cleanup, the sentinel skipped in a lane, the master's thread
  budgets and the buffer budget on the local base, CPU blocks per lane, the heap handed back after each part and its
  time in DONE, the pass record), the UI choice, script generation, the environment, control and resident testers, the
  labels test's `labels_public_named` and `labels_lane_reset` suites, the plan's Progress, this report.

## 3. Decisions taken under delegation

Each with its reason in the Progress entry of its phase. Phase 0: snapshots from an external watcher compared per
iteration window; one thread for every role by `OMP_THREAD_LIMIT=1`; three iterations at one thread, ten at eight; the
`local_worker` base defect captured as it is and with a launch assist; failure injected by a stand-in executable; a
public run's queue in the copy's project. Phase 1: the fixture lanes are the test program itself; the per-job reset in
the shared lane loop; a live master stops the other lanes itself; a part's log in the run directory, checked by the
lane; a part's command built per assignment from a copy of the description. Phase 2: the explicit selection carried as
`qsys_request` (a resident name in the parameters also counts as named); the resolved description says `local`; only
the first client starts lanes, after its nested steps; the sentinel exemption scoped to the lane process; the CPU
blocks (lowest CPU to the master, unmasked when it does not fit); a lane's thread count applied only where it differs;
the pass record as a bench report; the project compared segment by segment; the zero-sampled range at `nparts=8`;
the heap handed back after each part.

## 4. Deviations from the plan

- The sentinel exemption is scoped to the lane process (its `--resident` argument), not to each accepted JOB: no module
  state is allowed and a lane runs nothing outside its JOBs.
- No refusal under an inherited `OMP_PROC_BIND`/`OMP_PLACES` without `taskset` (the mixed plan's rule): SIMPLE may not
  read environment variables for this; the log line names the consequence instead.
- The zero-sampled range is shown with `nparts=8`: with this fixture's seed no update fraction leaves one of six parts
  empty while every state keeps both halves (the master's PCG then stops on both queues).
- The retained-memory check failed its allowance on the first build; the heap release was added (not in the plan's
  design, which releases only an MLX cache) and the same frozen rule then passed.
- The stack prefetcher thread (existing code) sets its own affinity to every CPU, so that one I/O thread of a lane runs
  outside the lane's mask; the compute threads stay inside.
- `simple_strategy3D_matcher.f90` and `simple_gpu_device.f90`, listed for Phase 2, were not edited: their GPU accounting
  is Phase 3's, and a CPU lane makes no MLX call.
- Files changed outside the original table: none; rows were added or widened first (R3): `simple_matcher_ptcl_io.f90`,
  the qsys definitions and `simple_posix.c`/`simple_syslib.f90` to Phase 2, the frame codec and the lane side in
  Phase 1, this report.

## 5. Evidence against the baseline

- **Script regression gates** on the final build: 23 of 23 (`local` and `local_worker` byte-identical to their Phase 0
  controls in all 119 products of 50 files, their part scripts byte for byte, failures file-backed before any merge,
  the owner and client as before, `script=yes` the base's outer scripts and modes; the `local_worker` base defect
  unchanged).
- **Resident at one thread** against the Phase 0 control: 115 products of 49 files byte for byte over three iterations
  (twice more on earlier builds); the project only in the job record naming the queue. Zero-sampled range and
  continuous follow-up: 51 products of 41 files against their local control. One lane against fresh processes: six of
  six. Inherited selection: identical in both windows.
- **Resident at eight threads:** every truth gate with the local control's values (accuracy 0.9953, ARI 0.9889, median
  rotation error 1.84 deg, shift 0.067 px).
- **Coverage on every resident run:** every part once per pass on its range, fresh pass identities, the same lanes
  across iterations (a new pair per `solve3D` stage), clock order, merge in part order, no script, record, status or
  sentinel; lanes on disjoint CPUs with the master's CPU outside them.
- **Selection rows** through the public entry: all of the plan's table, plus `slurm_resident` refused before any worker.
- **Seeds:** unset, explicit 64-bit and restored from the project, each reaching every JOB; directly on lanes, unset
  versus set and back.
- **Timing:** section 1 (two runs an arm and one isolation pair on the final build; the earlier build's runs agree).
- **Suites:** `unit_parallel`, `unit_ipc`, `forked_process` (all), the fast gate on Release and Debug,
  `simple_check.py all` and `test_registry`; every touched Fortran file aligned; no new compiler warning.

## 6. Left open for the maintainer

- **Reported, not gated:** the timing (one machine, alternated, two runs an arm and one in the isolation pair); the
  lanes' memory over varying shapes; the bench record's size (one command a part and pass).
- **Data-dependent:** the zero-sampled range needed `nparts=8` with this fixture's seed.
- **Follow-up runs:** the process cases on macOS (R2), with the retained-memory check there (no `malloc_trim`);
  Phase 3 (GPU and CPU lanes on the M2, the GPU cache release before DONE, BENCH accounting gated by GPU use); Phase 4
  (the planned path, the `nparts=0` default).
- **Outside this plan, found on the way:** `local_worker` cannot start its workers on a local base (Phase 0: launch
  scripts not executable); `solve3D_addon`'s residual sigma pass builds its command line without `qsys_name`, so a named
  queue does not reach it; `flex_tree` stages always send `qsys_name=` and, with `flex_pca`, compare it to `local`; a
  named non-resident queue over a project saved as resident leaves nested steps on the local base; `exec_refine3D`
  validates some keys after its strategy started lanes (they leave by the watchdog); OpenMP worker threads keep their
  random state from one part to the next (threaded runs only); a full-node layout (`ncunits*nthr` equal to the CPUs)
  starts unmasked because the master keeps one CPU.

## 7. Commit message

```
qsys: resident worker lanes for local distributed refinement

qsys_name=local_resident runs a distributed refine3D's parts on
ncunits resident simple_private_exec processes fed whole parts over
pipes: the next part goes to the lane whose DONE arrives, no part
script, job record or sentinel is written, a lane hands the memory a
part freed back before its DONE, and every lane is stopped and reaped
with the run (or ends within 250 ms of losing its master).

- simple_framed_pipe: length-prefixed framing shared with the stream
  pipe, which keeps its policy as an adapter
- simple_qsys_resident(_frame, _lane): the pool, the frame codec and
  the lane loop; simple_posix.c spawns lanes on descriptors 3 and 4,
  writes without SIGPIPE, reaps, watches the parent, reads the CPU mask
- qsys_ctrl schedules a pass on the lanes and records it in BENCH;
  qsys_env resolves saved and named queues, refuses _resident on other
  bases and starts lanes under taskset on disjoint CPUs
- refine3D starts and stops the lanes; the master's thread and buffer
  budgets treat local_resident as local
- tests: process cases (deaths, protocol edges, seeds), selection rows,
  the labels job's public-entry and lane-reset suites

At one thread the resident path reproduces the script path byte for
byte; on a three-stage bgal replay on the dell it shortens the run by
11 % (5 % with both paths on the same CPUs).
```

## 8. Working tree against the base

`git status --porcelain`:

```
 M doc/implementation_notes/planned/qsys_resident_lanes.md
 M production/simple_private_exec.f90
 M production/simple_private_exec_driver.f90
 M src/fileio/simple_posix.c
 M src/fileio/simple_syslib.f90
 M src/main/commanders/simple/simple_commanders_solve3D.f90
 M src/main/commanders/test/simple_commanders_test_class.f90
 M src/main/commanders/test/simple_commanders_test_highlevel_msworkflows.f90
 M src/main/exec/simple_exec_helpers.f90
 M src/main/strategies/parallelization/simple_rec3D_exec.f90
 M src/main/strategies/parallelization/simple_refine3D_strategy.f90
 M src/main/strategies/search/simple_matcher_ptcl_io.f90
 M src/main/stream/shared/simple_stream_pipe.f90
 M src/main/ui/simple_test/simple_test_ui_class.f90
 M src/main/ui/simple_ui_params_common.f90
 M src/utils/qsys/simple_qsys_ctrl.f90
 M src/utils/qsys/simple_qsys_ctrl_tester.f90
 M src/utils/qsys/simple_qsys_env.f90
 M src/utils/qsys/simple_qsys_env_tester.f90
 M src/utils/qsys/simple_qsys_funs.f90
?? doc/implementation_notes/planned/qsys_resident_lanes_report.md
?? src/defs/simple_defs_qsys.f90
?? src/utils/comm/simple_framed_pipe.f90
?? src/utils/comm/simple_framed_pipe_tester.f90
?? src/utils/qsys/simple_qsys_resident.f90
?? src/utils/qsys/simple_qsys_resident_frame.f90
?? src/utils/qsys/simple_qsys_resident_lane.f90
?? src/utils/qsys/simple_qsys_resident_tester.f90
```

`git diff --stat 130961d73` (tracked files):

```
 .../planned/qsys_resident_lanes.md                 | 457 +++++++++++++++++++-
 production/simple_private_exec.f90                 |   5 +-
 production/simple_private_exec_driver.f90          |  33 ++
 src/fileio/simple_posix.c                          | 354 +++++++++++++++
 src/fileio/simple_syslib.f90                       | 135 ++++++
 .../simple/simple_commanders_solve3D.f90           |   3 +-
 .../test/simple_commanders_test_class.f90          |  15 +-
 ...imple_commanders_test_highlevel_msworkflows.f90 | 478 ++++++++++++++++++++-
 src/main/exec/simple_exec_helpers.f90              |   7 +-
 .../parallelization/simple_rec3D_exec.f90          |   6 +-
 .../parallelization/simple_refine3D_strategy.f90   |  14 +-
 .../strategies/search/simple_matcher_ptcl_io.f90   |   3 +-
 src/main/stream/shared/simple_stream_pipe.f90      | 259 +++--------
 src/main/ui/simple_test/simple_test_ui_class.f90   |  12 +-
 src/main/ui/simple_ui_params_common.f90            |   4 +-
 src/utils/qsys/simple_qsys_ctrl.f90                | 241 ++++++++++-
 src/utils/qsys/simple_qsys_ctrl_tester.f90         | 357 ++++++++++++++-
 src/utils/qsys/simple_qsys_env.f90                 | 173 +++++++-
 src/utils/qsys/simple_qsys_env_tester.f90          | 119 ++++-
 src/utils/qsys/simple_qsys_funs.f90                |  12 +-
 20 files changed, 2409 insertions(+), 278 deletions(-)
```

The new files (untracked, so not in the stat), in lines:

```
   224 doc/implementation_notes/planned/qsys_resident_lanes_report.md
    26 src/defs/simple_defs_qsys.f90
   278 src/utils/comm/simple_framed_pipe.f90
   197 src/utils/comm/simple_framed_pipe_tester.f90
   613 src/utils/qsys/simple_qsys_resident.f90
   358 src/utils/qsys/simple_qsys_resident_frame.f90
   205 src/utils/qsys/simple_qsys_resident_lane.f90
  1186 src/utils/qsys/simple_qsys_resident_tester.f90
  3087 total
```
