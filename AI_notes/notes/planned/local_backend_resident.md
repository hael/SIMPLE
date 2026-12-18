# Resident lanes as the local backend

Planned, 2026-12-15. Base: the run's own HEAD, recorded in Progress; it must hold the resident lanes of
[qsys_resident_lanes.md](../completed/qsys_resident_lanes.md) (Phase 0 checks that `src/utils/qsys/simple_qsys_resident.f90`
exists and that `qsys_env` has `runs_resident`). Written against `9c2ca0097` with that work merged on top.
Supersedes Phases 3 and 4 of that plan, which this one carries. Depends on: resident lanes for distributed
`refine3D` (validated: Linux, CPU, yes; macOS and GPU, no) and the resources planner (validated: Linux, CPU, yes;
a build with MLX, no).

## 1. Why

A local distributed run starts a new process for every part of every iteration. With resident lanes the same
`solve3D` on bgal took 218.8 and 222.0 s against 247.3 and 247.2 s on the dell (10.9 % less; the master's wait
18.4 % less) with byte-identical products at one thread, and 757 s against 833 s on dell2 with the work merged on
master. Today only distributed `refine3D` can use them, under a second queue name, and the tree holds three ways to run parts on
one node (part scripts, the persistent worker, resident lanes) and two ways to place a lane's cores
(`qsys_lanes` for the planned layout, `resident_lane_cores` for resident lanes), which is why `nparts=0` is
refused on resident lanes.

## 2. Contract

- **End state.** `qsys_name=local` runs every distributed part on resident lanes. The name `local_resident` is
  gone and no second local variant is selectable for parts.
- **Parts, not programs.** A queued program (a `solve2D` chunk, a stream job, `exec_simple_prg_in_queue*`,
  `gen_script`) is a master of its own: a script still starts it, and it starts lanes for its own parts.
- **One owner, one placement.** `qsys_env` starts and ends the lanes; no strategy or commander does. A lane's
  cores, threads and route come from one `qsys_lanes` table, whether the resource plan made it (`nparts=0`) or
  the command line did (positive `nparts`).
- **Identity.** At one compute thread and a fixed seed, every client's scientific products on resident lanes equal
  its fresh-process products byte for byte.
- **No files for a resident part.** No part script, job record, exit-code file, sentinel or allocation record
  file. The part products the master merges stay files.
- **Unchanged.** `script=yes` generates scripts and starts no lane. The cluster bases (`slurm`, `lsf`, `pbs`,
  `sge`) and the `_worker` overlay on them write the same script bytes as the base.
- **During the run.** A client not yet moved runs its script path unchanged. Until Phase 4 the switch stays
  `qsys_name=local_resident`.

## 3. Decisions and rulings

1. (2026-12-15, maintainer) One local backend: resident lanes become `local`, the other local variants go.
2. (2026-12-15, maintainer) The whole refactoring is one plan.
3. Lanes start at the first `gen_scripts_and_schedule_jobs` of a `qsys_env` on the local base and end with it.
   A pool is restarted only when its launch settings change (lane count, threads, cores, route; cores no longer
   since decision 12).
4. Under positive `nparts` the table holds `min(ncunits, nparts)` lanes of `nthr` threads on consecutive blocks of
   the allowed CPUs, with the route of `mlx`. Under `nparts=0` it is the resource plan's table as it stands;
   this plan does not choose between one lane kind and both, nor `RES_PARTS_PER_LANE`. The blocks are replaced
   by decision 12.
5. A lane's allocation travels in its JOB frame (`allocation_record%to_text`, `read`); the matcher takes it from
   one accessor however it arrived.
6. A GPU lane hands its buffer cache back before DONE; a CPU lane makes no call to the GPU library.
7. The master keeps a core to itself only if that is measured faster (section 6); otherwise lanes take the
   plan's cores from the first allowed CPU and the master is unpinned. Since decision 12 no lane is pinned either.
8. The persistent worker (TCP) stays for the cluster bases and the stream pipeline: its code, policy and tests
   are not edited. `local_worker` is refused in Phase 4, with a message naming `local`, only if Phase 0 shows that
   its workers do not start on the base (recorded so on 2026-12-14); if they start, it is left and reported.
9. No alias for a retired name (release 4 keeps no backwards compatibility).
10. The script path's lane claim, its core-range argument and the `pin` lines of the local part script go in
    Phase 4; the script regression pin is updated once, there, with the diff in Progress.
11. (2026-12-15, maintainer) On the Blackwell host (fwl-c143206) the real-data set is PfCRT (EMPIAR-10330) in place
    of bgal: the project `/home/elmlundho/data/10330/PfCRT/3_selection/PfCRT.simple` (box 300, 1.035 Å, one 6.1 GB
    stack on a rotating disk), run as `simple_exec prg=solve3D pgrp=c1 mskdiam=160 nsample=25000 automsk=nu
    envfsc=yes` with the arm's `nparts`, `nthr` and `mlx`. Every run takes a fresh copy of the project in its own
    directory; nothing is written under the PfCRT folder, which the maintainer's own runs use.
12. (2026-12-16, maintainer) Even lanes: every lane starts unmasked and the operating system spreads its threads;
    the lane table carries no cores and the allocation record no core fields. It replaces decision 4's
    consecutive blocks and the cores of decision 7. Basis: Phase 5's timing block (unmasked lanes against the
    blocks) and the placement follow-up (Progress).

Defaults taken without a question: the note's file name; the client order of Phase 3; the lanes of a pass are
ended with the pass for a client whose retained memory fails its allowance after diagnosis (section 6). Before a
timed run the particle stack is read once into the page cache, and the run waits until no other SIMPLE process
runs and the 1-minute load is below 4; the processes outside the run above one core are sampled beside it, and a
run they disturbed is repeated, both records kept. [G] One `mlx=yes` run fills `<SIMPLE_PATH>/mlx_kernels` before
any timed GPU arm: a cold cache compiles every kernel once.

## 4. Not in this plan

Keeping a part's data, references or GPU buffers for the next part. Part products over pipes. A cluster form of
resident lanes. The persistent worker's defects. `qsys_coarray` and its branches. The lane rule (CPU lanes beside
GPU lanes, parts per lane). Any change to what a program computes. `src/utils/persistent_worker/`,
`src/main/stream/` and `src/main/resources/simple_resource_plan.f90` are out of bounds.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | none; it freezes the numbers of section 6 |
| 1 | identical on CPU; GPU lanes new | one-thread identity; process cases; GPU checks of section 6 |
| 2 | identical; placement changes timing only | one-thread identity; planned whole runs; the master-core rule |
| 3 | identical, client by client | one-thread identity per client; zero files per resident part |
| 4 | identical; names and dead paths removed | every Phase 0 snapshot through `qsys_name=local`; retired names absent |
| 5 | tests and report | fast gate, the registry's distributed entries, timing reported |

## 6. Acceptance

- **Identity** (bytes; origin: Phase 0). Each client's fixture runs twice on the base through local scripts at one
  thread per role with `SIMPLE_SEED` set; the files equal in both runs are its identity set, and the exclusions
  are declared there and never extended. `simple_test_exec test=identity` compares run directories. A resident
  run must equal the snapshot on the whole set; in one lane, the same part twice and two parts in both orders
  must equal fresh processes.
- **Threads** (origin: the fixture's own truth gates). At the fixture's normal threads: complete coverage, no
  duplicate part, the truth gates with the base's values.
- **Process cases** (origin: `RESIDENT_SHUTDOWN_DEADLINE_MS` in `simple_defs_qsys.f90`). The `resident lanes`
  suite of `forked_process` passes on the run's platform; run it in the foreground, since a background shell
  ignores the interrupt its dispatcher suite sends.
- **GPU lanes** (origin: measured in Phase 0 on the script path, frozen before Phase 1). The final FSC lies in the
  range of the two Phase 0 controls widened by its own width; `GPU library calls (look and pass)` is 0 in every
  CPU lane's record; the library's active memory at DONE is at most the pre-job level plus the control's largest
  difference.
- **Retained memory** (origin: measured control, frozen before the judged run). A lane's resident memory after a
  repeated fixed-shape job stays within the allowance. A failure is diagnosed; if it stands, that client's lanes
  end with each pass, and the report says so.
- **Timing** (origin: Phase 0 spread; reported, gated only as stated). Alternate the arms on an idle machine,
  twice each, load recorded. A client on resident lanes must not be slower than on scripts by more than twice the
  spread. The master keeps its core only if that arm is faster by more than twice the spread on every set run.
- **Reported, not gated.** Whole-run walls, the master's wait, first and later GPU start-up, `GPU device wait (s)`
  and `GPU device busy fraction`, each lane's parts, busy fraction and tail.

## 7. Common rules and stop conditions

No new key or parameter. No environment variable set by SIMPLE code. No floor or tolerance relaxed. A file the
work needs beyond the table gets a row first, with its reason in Progress. Code comments are self-contained: none
cites this plan, a decision or another document. The pool stays an allocatable component
(`AI_notes/policies/compile_time_policy.md`). Nothing is committed; the result stays in the working tree with the
review diffs. While the run is out, `src/utils/qsys/`, `production/simple_private_exec*` and the clients'
scheduling calls should stay quiet on master; otherwise the result is merged by hand, as on 2026-12-15.

Stop the phase on: a one-thread byte difference in `refine3D`'s products that diagnosis does not resolve; changed
bytes in a cluster script; a lane alive after the shutdown deadline once a fix was tried; a fixed decision the code
contradicts. Do not stop for a client without a fixture on the machine (record it as not judged) or for a client
that cannot be made identical: restore its script path, record the mechanism, go on with the next, and then
skip Phase 4, so that the run ends with `local_resident` kept and the report names what blocks the switch.

No ruling may waive: one-thread identity per client; the process cases on the run's platform; the cluster
scripts' bytes; the fast gate with `simple_check.py all`; zero files per resident part.

## 8. Phases

One machine per launch. Items tagged [L] need Linux, [M] macOS, [G] a build with MLX and a GPU; a launch runs the
tags its machine has and lists the others as not run.

- **Phase 0, baseline.** Build Release and Debug ([G]: with MLX and its qualification script), fast gate,
  `unit_parallel`, `unit_ipc`, `forked_process`. Record the machine. Fill the client table: for every caller of
  `gen_scripts_and_schedule_jobs`, its worker program and the fixture that runs it with two or more parts (a row
  of `simple_test_registry.f90` with workers, else an existing test fixture, else `none on this machine`), and
  take its identity snapshot. Time `solve3D` on bgal (and strep where present; PfCRT on the Blackwell host,
  decision 11) on `local` and `local_resident`, and [G] with `mlx=yes`; record the project's checksum, particle
  count and stack path, and if the project or its stack does not resolve, stop and say so. Capture `script=yes` output for `local`, `slurm` and `slurm_worker`. Start a stream
  smoke job on `local_worker` and record whether its workers start.
  Exit: the table, the snapshots, the spreads and the frozen numbers of section 6 are in Progress.
- **Phase 1, GPU lanes and the platform's process cases.** Typed lanes with a route each, the cache release before
  DONE, the BENCH and cache accounting gated by actual GPU use; [M] the process cases and the guarded places of
  the C block. Exit: `refine3D` identity at one thread; the process cases; [G] the GPU checks, on two GPU lanes
  and on one GPU lane with two CPU lanes.
- **Phase 2, one placement.** The pool takes its lanes from `qsys_lanes`; the allocation rides the JOB frame;
  `nparts=0` runs on resident lanes and the refusal in `simple_refine3D_strategy.f90` goes; `resident_lane_cores`
  goes. Exit: identity; `rg resident_lane_cores src` empty; whole `solve3D` runs with `nparts=0` and with
  `nparts=3`, [G] with and without a GPU, across stage changes and one interruption, all lanes gone afterwards;
  the master-core rule applied and recorded.
- **Phase 3, the other clients.** Move the pool's start into `qsys_env` (decision 3), then take the clients in the
  table's order, one at a time. A difference is a state leak in the worker or its modules: fix it there, per job.
  Exit, per client: its identity set equal; zero scripts, records and sentinels; `rg start_resident_pool src`
  names `src/utils/qsys` only.
- **Phase 4, the switch.** Runs only if every client with a fixture is identical. `local` selects the lanes; the
  suffix logic, `local_resident`, the script path's lane claim and `pin` lines go (decision 10); decision 8 is
  applied; UI metadata, `AI_notes/policies/resources_policy.md`, `mlx_backend_policy.md` (section 8) and the pages of
  `docs/` that name a local queue follow. A check in an existing module of `scripts/checks/` keeps the retired
  names out. Exit: every Phase 0 snapshot reproduced through `qsys_name=local`; the cluster scripts' bytes equal
  Phase 0's; `rg -w local_resident src production docs` empty; the check fails on a planted name.
- **Phase 5, close.** Fast gate, Release and Debug; the registry's entries with workers; the timing block of
  section 6 on the final build; the report `local_backend_resident_report.md` in the order of
  `AI_notes/guides/how2write_agent_plans.md`, section 8, with the tags not run and the command lines for the other
  platform. Exit: the report and a recorded run of each item.
- **Phase 6, the other platform** (a second launch, from the first one's committed result). Phase 0's builds and
  controls, then the gates of Phases 1 to 4 on the final code. Edits only for a platform fault, each with a table
  row. Exit: the report's platform section filled.

### Clients (order of Phase 3)

`simple_refine3D_strategy.f90` (done), then in `src/main/strategies/parallelization/`: `simple_refine2D_strategy`,
`simple_make_cavgs_strategy`, `simple_rec3D_service`, `simple_strategy_student_common`,
`simple_cls_expansion_strategy`, `simple_flex_pca_strategy`, `simple_fractionate_model_strategy`,
`simple_preprocess_strategy`, `simple_motion_correct_strategy`, `simple_ctf_estimate_strategy`,
`simple_gen_pspecs_and_thumbs_strategy`, `simple_pick_strategy`, `simple_extract_strategy`,
`simple_reextract_strategy`; then `src/main/commanders/simple/simple_commanders_project_ptcl.f90` (two calls),
`src/main/commanders/single/single_commanders_tseries.f90` and `single_commanders_trajectory.f90`.

### File table

| File or folder | What | Phases |
| --- | --- | --- |
| `src/utils/qsys/` (not `simple_qsys_coarray.f90`) and its testers | Pool ownership, the lane table as the one placement, the allocation in the JOB frame, the switch, removals | 1, 2, 3, 4 |
| `src/defs/simple_defs_qsys.f90` | Protocol bounds and names | 1, 2, 4 |
| `production/simple_private_exec.f90`, `simple_private_exec_driver.f90` | Per-job reset, the allocation's hand-over, cache release | 1, 2, 3 |
| `src/fileio/simple_posix.c`, `simple_syslib.f90` | Guarded places on macOS; nothing new unless a platform fault needs it | 1, 6 |
| `src/main/resources/simple_allocation_record.f90`, `src/utils/qsys/simple_qsys_lanes.f90` | The record as text in a frame; the table built from the command line | 2 |
| `src/main/resources/simple_resource_plan_tester.f90` (added by the run, Phase 2) | The allocation record's tester: the record read back from a lane's text | 2 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90`, `simple_matcher_ptcl_batch.f90`, `simple_matcher_ptcl_io.f90`, `src/main/mlx/simple_gpu_device.f90` | One accessor for the allocation; accounting gated by GPU use | 1, 2 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90`, `simple_rec3D_exec.f90` | The pool's start and the refusal leave the strategy | 2, 3 |
| The clients listed above and their worker modules | A per-job state leak, if needed | 3 |
| `src/main/commanders/simple/simple_commanders_solve3D.f90`, `src/main/exec/simple_exec_helpers.f90`, `src/main/ui/simple_ui_params_common.f90` | The queue name's choices and its hand-over to nested steps | 4 |
| `src/main/commanders/test/`, `src/main/ui/simple_test/simple_test_ui_class.f90` | Cases in existing suites; no new CTest entry | 1, 2, 3, 4 |
| `scripts/checks/` (an existing module) | Retired names stay out | 4 |
| `AI_notes/policies/resources_policy.md`, `mlx_backend_policy.md`, `persistent_worker_policy.md` (one sentence on `local_worker`, if decision 8 applies), `docs/` pages naming a local queue, `.github/skills/simple-utils/SKILL.md` and `simple-main-resources/SKILL.md` (if needed) | The living description | 4 |
| This note, `local_backend_resident_report.md` (new), `../completed/qsys_resident_lanes.md` (banner only), `AI_notes/notes/README.md` | Progress, report, index | all |

## Progress

(one entry per phase, written by the run)

Run directory of the launch on fwl-c143206: `~/agent_runs/local_backend_resident` (R below): `logs/`, `tools/`
(the harness: `runfix.sh`, `fixtures.sh`, `snapcmp.py`, `timed_run.sh`, `scriptcap.sh`, `stream_smoke.sh`),
`snaps/<client>/<tag>` (run directories), `runs/`, `timing/`.

### Phase 0, baseline (2026-12-15, fwl-c143206)

- **Machine.** Linux 4.18 (el8), 2 x Xeon Platinum 8268, 96 CPUs (NUMA 0: 0-23,48-71; NUMA 1: 24-47,72-95),
  251 GiB, one RTX PRO 5000 Blackwell 48 GB (driver 580.105.08, CUDA 13.0, MPS not running, 1 520 MiB in use
  idle), gfortran 15.2.0, CMake 3.26.5, Python 3.12 for the build. `taskset` present.
- **Builds.** Base 21de7e53d. Release `build/` (MLX, tests) rebuilt, 0 warnings; its install copied to
  `R/base_install` and the sources to `R/base_src` (git archive), so that the base arms run from a frozen copy.
  Debug in `build_debug/` (MLX, tests, `FORTLS=OFF`), built, not installed.
- **Gates.** Fast gate Release 15/15 (28 s), Debug 15/15 (95 s). `unit_parallel` 9 groups, 720 assertions;
  `unit_ipc` 6 groups, 319; `forked_process` in the foreground 5 groups, 213 (resident lanes 120). MLX
  qualification (`scripts/run_mlx_qualification.sh cuda build`): PASS, 17 steps.
- **Cluster scripts** (`script=yes`, solve3D on PfCRT, nparts=4 nthr=8, the queue saved in the project;
  `tools/scriptcap.sh`, at one fixed directory so that two captures differ only by the install prefix):
  `local` 353 bytes, `slurm` 596, `slurm_worker` 603 (md5 of the prefix-normalised bytes 2ad9d8175105,
  601ef7eb4e11, a0975d2a909c), in `R/runs/scriptyes/p0/`. Only the saved queue writes queue headers; a queue named
  on the command line gives a plain bash script for every base.
- **Stream smoke on `local_worker`** (`simple_stream prg=preproc` on the 16 simulated 6vxx movies, 240 s): the
  server starts and writes `workers/worker_0001.script`, but no worker process starts and no worker log appears;
  the movies pile up unprocessed. As recorded on 2026-12-14: decision 8 applies (refused in Phase 4).
- **PfCRT** (decision 11): `R/pfcrt/PfCRT_input.simple`, a copy of the maintainer's project (md5
  aab96160a937dc08d4b35b321ca9dcc4), 16 905 particles, box 300, 1.035 Å; stack
  `/usr/local/data/hans/10330/03_Final_Refined_Particle_Stack/FinalRefinement-OriginalParticles-PfCRT.mrcs`
  (6 085 801 024 bytes; `/home/elmlundho/data` links to `/usr/local/data/hans`). It resolves.
- **Identity rules** (declared here, never extended; `tools/snapcmp.py`): a `.simple` file is compared segment by
  segment, particle segments byte for byte, string segments record by record without the `jobproc` date/time
  tokens; the install prefix reads as `<SIMPLE_PATH>`; in Phases 1-3 the token `qsys_name=local_resident` reads
  as `qsys_name=local`. Excluded as script-path bookkeeping: part scripts, `JOB_FINISHED_*`, `EXIT_CODE_JOB_*` and
  `*.job`, allocation records, `RESIDENT_PART_*`, `SIMPLE_SUBPROC_OUTPUT`, `BENCH/` at any depth, `*.log`,
  `stderrout/`, `nohup.out`, `WORKERS/`; and the harness's own `run.out` (the console, with times) and `run.txt`.
  A file that differs between the two base runs is outside the set (pid-named particle thumbnails,
  `metadata.json`, plots, reconstruction diagnostics that print times).
- **Fixtures.** Every fixture runs at one thread per role (`nthr=1`, `OMP_THREAD_LIMIT=1`), `SIMPLE_SEED=20261215`,
  more parts than units (four parts on two units; refine3D six on two), at a fixed work path per client
  (`tools/fixtures.sh`). The 6vxx fixtures start from the stage projects of one base run of
  `test=simulated_workflow suite=6vxx` (`R/fixtures/sw6vxx`, read-only once complete).

- **Client table** (Phase 3 order; worker program as the resident pass record names it; identity set: files in the
  set / differing between the base runs / excluded by the rules above; base wall of run a at one thread):

  | Caller | Worker program | Fixture | Identity set | Base wall |
  | --- | --- | --- | --- | --- |
  | `simple_refine3D_strategy` | `refine3D` | `test=multistate_workflows suite=labels_public`, 6 parts | 124 / 31 / 37 | 444 s |
  | `simple_refine2D_strategy` | `refine2D` | 6vxx `5_extract`, `ncls=4 maxits=3` | 28 / 0 / 18 | 11 s |
  | `simple_make_cavgs_strategy` | `make_cavgs` | 6vxx `6_solve2D` | 6 / 0 / 16 | 3 s |
  | `simple_rec3D_service` | `reconstruct3D` | 6vxx `7_solve3D`, `pgrp=c3` | 13 / 5 / 15 | 35 s |
  | `simple_strategy_student_common` | the class student's parts | `test=class_student` (its gates compare the master's table, candidates and records with shared memory byte for byte; the test removes its directory) | 4 byte gates | 121 s |
  | `simple_cls_expansion_strategy` | `cls_expansion` | 6vxx `6_solve2D`, `ncls=8` | 41 / 0 / 10 | 9 s |
  | `simple_flex_pca_strategy` | `flex_pca`, `reconstruct3D` | the `flex_pca_blobs` test's command line on its phantom (`R/keep/flex_inputs`) | 66 / 10 / 15 | 22 s |
  | `simple_fractionate_model_strategy` | `fractionate_model` | 6vxx `7_solve3D`, fractions 1-16 step 8 | 64 / 6 / 39 | 82 s |
  | `simple_preprocess_strategy` | `preprocess` | 6vxx `1_import_movies` | 97 / 17 / 10 | 240 s |
  | `simple_motion_correct_strategy` | `motion_correct` | 6vxx `1_import_movies` | 81 / 17 / 10 | 170 s |
  | `simple_ctf_estimate_strategy` | `ctf_estimate` | 6vxx `2_motion_correct` | 33 / 1 / 10 | 71 s |
  | `simple_gen_pspecs_and_thumbs_strategy` | `gen_pspecs_and_thumbs` | 6vxx `2_motion_correct` | 33 / 0 / 10 | 10 s |
  | `simple_pick_strategy` | `pick` | 6vxx `3_ctf_estimate`, `picker=segdiam` | 33 / 1 / 10 | 94 s |
  | `simple_extract_strategy` | `extract` | 6vxx `4_pick`, `box=192` | 17 / 21 / 10 | 2 s |
  | `simple_reextract_strategy` | `reextract` | 6vxx `6_solve2D`, `box=160` | 17 / 0 / 10 | 1 s |
  | `simple_commanders_project_ptcl` (prune) | `prune_project` | 6vxx `6_solve2D` | 18 / 0 / 10 | 1 s |
  | `simple_commanders_project_ptcl` (scale) | `scale` | 6vxx `5_extract`, `newbox=96`, `mkdir=yes` (D5) | 17 / 0 / 10 | 1 s |
  | `single_commanders_tseries` | `motion_correct` (time series) | none on this machine (D4) | not judged | |
  | `single_commanders_trajectory` | its tracking parts | none on this machine (D4) | not judged | |

  The preprocess set was built from its two base runs after its candidate run had started (the second base run
  ended after the loop that built the others); it reads the base runs only.

### Decisions under delegation (Phase 0)

- D1. The base is frozen as an install copy and a source archive, so that code work may go on before the base
  timing runs; their numbers are frozen before any run they judge.
- D2. Order of work: the CPU-bound identity work of Phases 1-3 first, then one session on an idle machine for every
  PfCRT run (the base arms and GPU controls first), so that no fixture run or build overlaps a timed run.
- D3. The refine3D fixture is the multistate labels route (`suite=labels_public`, refine=prob, three states) on a
  prepared start (`R/keep/labels_prepared`, read-only), three iterations, six parts on two units.
- D4. Clients without a fixture that runs them with two or more parts on this machine: `tseries` and
  `trajectory` (`single_exec prg=tseries_motion_correct` refuses a project of movies that is not a time series).
  They are not judged.
- D5. `scale_project` runs one directory below its work directory with `mkdir=yes`: with `mkdir=no` it writes
  its scaled stacks beside the source stacks (into the fixture), and its `dir_target` fails in `simple_mkdir` on
  the base. The stray stacks one run wrote into the fixture were removed before the snapshots.

### Phase 1, GPU lanes (2026-12-15)

- **Changes** (7 files): a lane has a kind (`gpu`, `cpu` or blank) and a route (`mlx=no` on a CPU lane's part
  command line); after its part a lane that looked at the GPU synchronises, gives the library's buffer cache back
  and reports the library's active and cached bytes in DONE (`release_gpu_cache`, `simple_gpu_device.f90`); a
  lane that never looked makes no library call and reports -1. The pass record (`RESIDENT_BENCH`) carries both
  sizes per part. Files: `simple_gpu_device.f90`, `simple_private_exec_driver.f90`,
  `simple_qsys_resident_frame.f90`, `simple_qsys_resident_lane.f90`, `simple_qsys_resident.f90`,
  `simple_qsys_ctrl.f90`, `simple_qsys_resident_tester.f90`.
- **Gates.** Build 0 warnings. `unit_parallel` 9/9 (qsys resident 64 checks, was 60). `forked_process` in the
  foreground 5/5, 213 (resident lanes 120). refine3D identity (`snaps/refine3D/p1_res`, six parts on two lanes, one
  thread): 124 of 124 files equal, no part script, record, exit code or sentinel. One lane against fresh processes
  (`suite=labels_lane_reset` on `R/keep/lane_reset_src`, a base local run copied when its part 1 started, on the
  frozen Phase 1 install `R/p1_install`): 37 checks pass, part 1 twice, 1 then 2 and 2 then 1 equal the fresh
  processes byte for byte; retained memory 0.6 MiB after five repeats against an allowance of 4.0 MiB fixed from
  three fresh lanes before the repeats.
- **GPU checks:** run after this entry, passed; see the entry of the GPU session below.
- **Decisions under delegation.** D6: "the process looked at the GPU" is a process-wide flag in
  `simple_gpu_device` set by the look: the library is process-wide and every GPU step looks first, and a library
  inquiry would itself start the library in a CPU lane. D7: the GPU checks use the 6vxx solve3D from its 2D stage
  (`tools/gpu_run.sh`: three parts on two units of eight threads, `mlx=yes`), not PfCRT, so that the two controls
  and the candidates take minutes; the final FSC is the corrected FSC=0.143 resolution of the run's `FINAL FSC
  CHECK` line, and the memory allowance is the largest `GPU active memory (bytes)` of a control part's record (a
  fresh process starts at 0). D8: the mixed check (GPU lanes beside CPU lanes) runs on the planner's table as it
  stands (`nparts=0`): on this host it plans 11 lanes of 8 threads, 8 of them GPU lanes, and no setting gives one
  GPU lane with two CPU lanes without changing the planner, which is out of bounds; decision 4 leaves the table
  as it stands.
- **Incident.** An edit to `tools/runfix.sh` while one of its runs was in progress cut that run's record (bash reads
  a script as it runs); the run had ended normally, its directory was moved by hand and the judge read it whole.
  Chains run frozen copies of the tools since.

### Phase 2, one placement (2026-12-15)

- **Changes** (9 files, 4 of them also in Phase 1): the JOB frame carries the part's allocation record as text
  (`RESIDENT_MAX_ALLOC_CHARS` = 4096); the lane keeps it while the part runs and `allocation_record%read_part`
  reads it there (`read_text`), the file beside the script otherwise, so the matcher keeps its one accessor. The
  lane table gains the command line's even layout (`qsys_lanes%new_even`: `min(ncunits, nparts)` lanes of `nthr`
  threads on consecutive blocks of the allowed CPUs from the first, unpinned when they do not fit, `gpu` under
  `mlx=yes`, untyped otherwise) and `lane_record`. `qsys_env` starts the pool from the planner's table when one is
  set, else from the even layout, restarting it only when threads, cores or kinds change; `resident_lane_cores`
  and `runs_resident` are gone, and the dispatcher sends parts only to admitted lanes with their record. The
  refusal of `nparts=0` on lanes is gone from `simple_refine3D_strategy.f90`. Files: `simple_defs_qsys.f90`,
  `simple_allocation_record.f90`, `simple_resource_plan_tester.f90` (row added), `simple_qsys_lanes.f90`,
  `simple_qsys_env.f90`, `simple_qsys_env_tester.f90`, `simple_qsys_ctrl.f90`, `simple_qsys_resident*.f90`,
  `simple_refine3D_strategy.f90`.
- **A fault found by the identity run.** The first Phase 2 refine3D run crashed the master at the pool start: a
  deferred-length function result passed straight to the string type's `class(*)` assignment is not seen as
  character by gfortran 15.2 (Debug: "Unsupported assignment"; Release: segfault). Both places now go through a
  local character variable; Phase 3 adds a unit check of the launch settings (`test_lane_launch_settings`).
- **Gates.** Build 0 warnings. `unit_parallel` 9/9, 737 (qsys resident 72, resource plan 264). `forked_process`
  in the foreground 5/5, 213. refine3D identity (`p2_res`): 124 of 124 equal, no script-path file; lanes on CPUs 0
  and 1 with the master unpinned. Lane reset on the Phase 2 install: 37 checks pass, growth 0.6 MiB within 4.0 MiB.
  `rg resident_lane_cores src`: empty.
- **Whole runs, interruption, master-core rule:** run after this entry, passed; the whole runs and the interruption
  in the GPU session entry, the master-core rule in Phase 5's. The Phase 2 install is frozen
  as `R/p2_install` for them.

### Phase 3, the other clients (2026-12-15)

- **Changes.** `qsys_env` starts the pool at the first `gen_scripts_and_schedule_jobs` of an environment whose
  queue selected lanes (now a private binding) and ends it in `kill`; `simple_refine3D_strategy.f90` no longer
  starts it. The comments the move falsified were rewritten. Four client callers that never ended their
  environment now call `qenv%kill` after their parts (`simple_commanders_project_ptcl.f90`: prune and scale;
  `single_commanders_tseries.f90`, `single_commanders_trajectory.f90`), so their lanes end with the environment as
  decision 3 says, not at process exit. No client needed a per-job fix.
- **Gates.** Build 0 warnings; `unit_parallel` 9/9, 743 (qsys environment 101, with the new launch-settings case);
  `forked_process` in the foreground 5/5, 213. All 17 clients with a fixture ran on lanes (`tag p3_res`, four at a
  time beside the GPU controls, so their walls are not timings): each equals its identity set on every file
  (refine3D 124/124, refine2D 28/28, make_cavgs 6/6, rec3D_service 13/13, cls_expansion 41/41, flex_pca 66/66,
  fractionate_model 64/64, preprocess 97/97, motion_correct 81/81, ctf_estimate 33/33, gen_pspecs_and_thumbs
  33/33, pick 33/33, extract 17/17, reextract 17/17, prune_project 18/18, scale_project 17/17), with no part
  script, job record, exit-code file, sentinel or allocation record file in any of them; student_common passed its
  four byte gates and left no part file. `rg start_resident_pool src` names `src/utils/qsys` only (the
  environment and its tester). No lane outlived its master.
- **Not judged:** `tseries` and `trajectory` (D4).
- **Exit:** passed for every client with a fixture; Phase 4 may run.

### Phase 4, the switch (2026-12-15)

- **Changes.** `qsys_name=local` runs the parts on resident lanes (`qsys_env%new`: the local queue and no
  `script=yes`); the `_resident` suffix, `RESIDENT_QSYS_SUFFIX`, `is_resident_qsys`, the queue request
  (`qsys_request`, `apply_explicit_request`) and its two callers' branches (`simple_refine3D_strategy.f90`,
  `simple_exec_helpers.f90`, which is back to its form before the resident lanes) are gone; `qsys_local_base`
  is `qsys_name == 'local'`. The UI's queue choices are `local|coarray|slurm|pbs|lsf|sge` again. Decision 10: the
  script path's lane claim, its CPU-range argument and the local part script's `pin` lines are gone from
  `simple_qsys_ctrl.f90` (the local submission line is again the one before the lane table); with them the lane
  table's `claim`, `release`, `lane_of`, `record_fname`, `write_record` and holder, and the allocation record's
  file reader (`read`), lost every caller and were deleted (the build is the proof: nothing else names them);
  `read_part` reads the record its lane's JOB carries and nothing else. Decision 8: `qsys_name=local_worker` is
  refused (`qsys_name=local_worker is not supported; use qsys_name=local`).
- **Script regression pin**, updated once (`test_part_script_bytes`, `simple_qsys_ctrl_tester.f90`): the local
  part script loses three lines, the worker part script is unchanged:

  ```text
  -pin=()
  -if [[ -n ${1:-} ]] && command -v taskset >/dev/null; then pin=(taskset -c "$1"); fi
  -"${pin[@]}" /opt/simple/bin/simple_private_exec prg=refine3D ... >> SIMPLE_SUBPROC_OUTPUT 2>&1
  +/opt/simple/bin/simple_private_exec prg=refine3D ... >> SIMPLE_SUBPROC_OUTPUT 2>&1
  ```
- **Living description.** `AI_notes/policies/resources_policy.md` (the record travels in the JOB; the tests),
  `mlx_backend_policy.md` section 8 (start-up on lanes, measured), `persistent_worker_policy.md` (`local_worker`
  refused, in the example list and the overlay's first step), `docs/guides/project_workflows.md` (how the local
  queue runs parts), `.github/skills/simple-main-resources/SKILL.md` (the record and its test). The UI metadata is
  the queue choices of `simple_ui_params_common.f90`. `docs/installation.md` and `docs/reference/update_project.md`
  name `local` only and stay as they are.
- **Retired names check.** `scripts/checks/cli_chain.py` (`RETIRED_VALUES`): a retired value of a key named as a
  word under `src/`, `production/` or `docs/` fails the check; `local_resident` is the one entry.
- **Tests adapted.** `test_resident_selection` (the queue selection: saved, blank and overridden local resident,
  `script=yes` and a saved cluster queue not); the local submission suite keeps the failing-part status on two
  units without lanes; the planner's record test reads the records from the lanes' text; `flex_pca_blobs`'s path
  gate looks for each part's lane log and no part script, where it read exit-code files the lanes do not write.
- **Gates.** Build Release 0 warnings; fast gate Release 15/15 (with `simple_check.py all`: the command-line
  chain consistent); Debug build and fast gate 15/15; `unit_parallel` 9/9 (qsys control 81, qsys environment 76,
  qsys resident 72, resource plan 256); `forked_process` in the foreground 5/5 (local submission 8, resident lanes
  120).
- **Exit.** Every Phase 0 snapshot reproduced through `qsys_name=local` on lanes (`tag p4_local`, the queue named on
  the command line, each run's pass record present): refine3D 124/124, refine2D 28/28, make_cavgs 6/6,
  rec3D_service 13/13, cls_expansion 41/41, flex_pca 66/66, fractionate_model 64/64, preprocess 97/97,
  motion_correct 81/81, ctf_estimate 33/33, gen_pspecs_and_thumbs 33/33, pick 33/33, extract 17/17, reextract
  17/17, prune_project 18/18, scale_project 17/17, student_common its four byte gates; no script-path file in any.
  Cluster scripts (`tools/scriptcap.sh p4 cand`, `R/runs/scriptyes/p4/`): `local` 323 bytes, `slurm` 566,
  `slurm_worker` 573, each 30 bytes shorter than Phase 0's by the install prefix alone; the prefix-normalised md5s
  are Phase 0's (2ad9d8175105, 601ef7eb4e11, a0975d2a909c), and `script=yes` started no lane. `rg -w local_resident
  src production docs`: empty. A file planted under `src/utils/qsys/` naming `qsys_name=local_resident` makes
  `simple_check.py cli_chain` fail with exit 1 and that line; removed, it passes (`R/logs/check_planted.log`).
- **Decisions under delegation.** D9: the lane table's claim, release, holder and record files and the record's
  file reader are deleted with the claim (no caller is left; a rule of the code base is that no entity stays for its
  tester); `set_record_stem` and the stem stay, because the planner (`simple_resource_plan.f90`, out of bounds)
  calls it, and nothing reads the stem now: left for the maintainer. D10: `qsys_local_base` is kept as the one
  predicate its three callers use (`== 'local'` now), so that `simple_rec3D_exec.f90`,
  `simple_matcher_ptcl_io.f90` and `simple_commanders_solve3D.f90` need no edit. D11: `persistent_worker_policy.md`
  changes in two places for the one fact (the example list and the overlay's first step named `local_worker`).
  D12: the `flex_pca_blobs` path gate is a test of the backend, not a floor: it now checks the parts' lane logs.
- **Deviation.** `simple_strategy3D_matcher.f90` (in the table for Phases 1-2) and `simple_refine3D_strategy.f90`
  (2-3) change in Phase 4: the `read_part` call loses its file arguments, and the queue request goes.
- **Left open.** `suite=labels_lane_reset` reads a frozen pass's part scripts; after the switch a local run writes
  none, so only a pass frozen on an earlier build (`R/keep/lane_reset_src`) feeds it.

### GPU checks of Phase 1 and whole runs of Phase 2 (2026-12-15)

All on the 6vxx `solve3D` from its 2D stage (`tools/gpu_run.sh`: `pgrp=c3 mskdiam=180 gold_std_stage=9`,
`SIMPLE_SEED=20261215`), in `R/runs/gpu/`, beside other runs (walls are not timings).

- **Controls** (base install, local scripts, `nparts=3 ncunits=2 nthr=8 mlx=yes`): corrected FSC=0.143 at shell 54
  (4.62 Å) in both (`p0_gpu_ctl_a`, `p0_gpu_ctl_b`). The range of the two is 4.62-4.62 Å, of width 0; widened by its
  own width it stays shell 54. `GPU active memory (bytes)` is 0 in every control part record (303 records), so the
  allowance on a lane's active memory at DONE is its pre-job level plus 0. The rule (D7) was in Progress before the
  candidate ran; the numbers were read from the finished control files after it, which it cannot change.
- **Two GPU lanes** (Phase 1 install, `p1_gpu_2lanes`, `qsys_name=local_resident`): shell 54 (4.62 Å), in range.
  Every part that looked at the GPU ended with 0 bytes active and 0 cached at DONE; the parts that never looked
  report -1 (no library call).
- **GPU lanes beside CPU lanes** (D8: the planner's table on the Phase 2 install, `p2_w_n0_gpu`, `nparts=0`): the
  planner gave 7 GPU and 5 CPU lanes of 5 threads in its first stage (152 lane starts over 8 stages: 55 GPU, 97 CPU).
  Shell 54 (4.62 Å). All 1 073 part records of the CPU lanes (route `CPU (mlx=no)`) and 280 parts of passes without
  a GPU route show `GPU library calls (look and pass)` 0; the 338 GPU-route parts ended at 0 bytes active and
  cached.
- **Whole runs on lanes** (Phase 2 install): `nparts=3` with the GPU (`p2_w_n3_gpu`, two GPU lanes on CPUs 0-7 and
  8-15) and without (`p2_w_n3_cpu`), `nparts=0` with the GPU (above) and with `ngpus=0` (`p2_w_n0_cpu`, CPU lanes
  only): each ran its 8 refine3D stages, a new pool per stage, ended 0 at shell 54 (4.62 Å), and no lane of its
  master was alive 2 s after it. The scripts these runs left (`EXIT_CODE_JOB_1-3`) are the reconstruction service's
  parts, still on scripts in Phase 2; the final build runs them on lanes.
- **Interruption** (`p2_w_int`, `nparts=3 mlx=no`): SIGTERM to the master 5 s after the lanes of its second stage
  were up (two lanes); the master ended with 143 and no lane of it was alive 1, 5 or 15 s later (deadline 10 s).
  A first try (`p2_w_int_nolanes`) sent the signal between two stages, when no lane was up, and judges nothing;
  `p2_w_n0_*_badkeys` passed `mlx=yes` with `nparts=0`, which the planner refuses, and judge nothing either.
- **Kernel cache.** The base install's and the Phase 1 install's `mlx_kernels` were group-writable (made so by the
  copy), so MLX refused them and every process compiled its kernels (`GPU start-up, device` up to 10 s a process):
  the controls' walls (1 130 s, 1 109 s) and the lanes' (353 s) are not comparable. Both directories are private
  now; the timing session's warm-up fills the base's. On lanes 120 of 132 refine3D part passes started in under
  0.5 s; the 12 others are each lane's first part of a stage.
- **Master-core rule:** applied with the timing session (B against the final build's F arm).
- **Phase 1 exit:** passed (identity, process cases, GPU checks on two GPU lanes and on GPU lanes beside CPU lanes,
  D8). **Phase 2 exit:** passed except the master-core rule, recorded with the timing session.

### Phase 5, close (2026-12-15)

- **Final build.** The working tree at the end of Phase 4, rebuilt (Release, 0 warnings) and installed; its install
  is frozen as `R/final_install` with the tree's diff against 21de7e53d (`final_tree.diff`), so that the timing runs
  read a fixed build. Debug (`build_debug/`) built with 0 warnings; fast gate Debug 15/15 (91 s). After the
  timing session, on the idle machine: `scripts/run_mlx_qualification.sh cuda build` PASS, the 17 steps of
  Phase 0 (`R/logs/p5_mlx_qualification.log`).
- **Registry entries with workers** (final build, through CTest, its environment `SIMPLE_QSYS=local`, the four at
  once, `R/logs/registry_p5.log`): `stream_preproc` passed (93 s), `flex_pca_blobs` passed (460 s),
  `cont_refine3D_1jxy` passed (464 s), `stream_chains` passed (954 s). `flex_pca_blobs`'s own gate requires a lane
  log for every part; the other entries remove their run directories on a pass, so their lanes are shown by the
  path the queue selects, not by a file. `stream_preproc` left one script of a preprocess batch: a stream job is a
  queued program, which a script still starts (the contract's "parts, not programs"). A first, serial attempt was
  stopped after a minute to run the four at once (`registry_p5_serial_stopped.log`). Fast gate Release 15/15 again
  on the final build (`simple_check.py all` passing); `check_docs_site.py` 0 problems; the declaration layout and
  comment-reference checks pass on every touched source.
- **Timing rules, frozen before the base arms ran** (decisions under delegation):
  - D13. Arms (PfCRT `solve3D`, `nparts=10 nthr=8`, decision 11's command): A base `local` (scripts), B base
    `local_resident` (lanes, the master on its own core), C base `local mlx=yes` (scripts); F final `local` (lanes
    from the first CPU, the master unpinned), G final `local mlx=yes`. Order A, B, C twice after one untimed base
    `mlx=yes` run, then F, G twice. The spread of an arm is the difference of its two base walls. Resident lanes
    pass if mean(F) - mean(A) <= 2 spread(A), and on the GPU mean(G) - mean(C) <= 2 spread(C). The master keeps
    its core only if B_k < F_k - 2 spread(B) for k = 1 and 2; otherwise the final layout stands.
  - D14. A run is disturbed when outside processes above one core appear in more than 5 % of its 15-s samples or
    the idle check waited for another user's SIMPLE process during it; a disturbed run is repeated once, both
    records kept.
  - D15. The idle check counts SIMPLE processes of every user by process name (a program started by its bare
    name has no path in its command line), changed before any timed run.
  - D16. The final install's kernel cache is the build's (filled by the 6vxx GPU runs) plus the base warm-up's
    PfCRT kernels: no kernel source differs between base and final, and the kernels' file names carry the hash of
    their source, so no second warm-up run is made. The G runs' `GPU start-up` lines show whether a kernel compiled.
  - D17. This note and its report stay in `planned/` until Phase 6 (the other platform) closes.
  - D18 (after the untimed warm-up, before any timed run ended). The sampler's own count in `run.txt`
    (`outside_samples_above_one_core`) also counts top's `MiB Swap` line, so it reads every sample as disturbed.
    D14 is judged instead from each run's raw `top.log.gz` by `tools/outside.py`, which reads process lines only
    and counts a defunct part process as SIMPLE's. The warm-up: 0 of 125 samples.
  - D19 (after base B1, before any final run). In B1 the ten lanes of eight threads on CPUs 1-80 put eight lanes
    on physical cores whose hyperthread siblings another lane uses (this host numbers the siblings of CPUs 0-47
    as 48-95); those took 9.8-11.0 ms a particle, the two lanes on CPUs 33-48 7.0-7.2, and each pass waited for
    the slow lanes (B1 2 773 s against A1 2 482 s). The final layout (blocks from CPU 0) has the same shape. A
    diagnostic arm U separates residency from placement: the final install with the lanes started unmasked, by
    a `taskset` shim first on `PATH` (`tools/noaffinity/taskset`, which drops `-c <list>`; lanes start through
    `posix_spawnp`), so no code changes; `tools/affinity_watch.sh` records each lane's allowed CPUs. The final
    session alternates F, G, U twice. U judges nothing; it is reported.
- **Base arms and frozen numbers** (base install, `R/timing/`, written before the final session started; no run
  disturbed, 0 outside samples above one core in each; iterations vary between runs at eight threads):

  | Arm | Run 1 (s) | Run 2 (s) | Mean (s) | Spread (s) | Iterations | Final (Å) |
  | --- | --- | --- | --- | --- | --- | --- |
  | A base `local`, scripts | 2 481.9 | 2 367.0 | 2 424.5 | 114.9 | 107, 104 | 3.79, 3.79 |
  | B base `local_resident`, master's core | 2 772.8 | 2 494.8 | 2 633.8 | 278.0 | 111, 106 | 3.88, 3.83 |
  | C base `local mlx=yes`, scripts | 1 784.1 | 1 974.1 | 1 879.1 | 190.0 | 106, 115 | 3.88, 3.79 |

  The untimed warm-up (`mlx=yes`): 1 876 s, 110 iterations, 3.83 Å. Frozen by D13: F passes if mean(F) <= 2 654.3 s
  (2 424.5 + 2 x 114.9); G passes if mean(G) <= 2 259.1 s (1 879.1 + 2 x 190.0); the master keeps its core only if
  F1 > 3 328.8 s and F2 > 3 050.8 s (B_k + 2 x 278.0).

- **Final arms** (`R/final_install`, alternated F, G, U twice after the base session; none disturbed: the most was
  G1, 5 of 138 samples (3.6 %) with a root scanner above one core). Every run of the table, from
  `tools/timing_table.py` (master wait: refine3D `matcher/scheduler` summed; lane busy: part time over pass time;
  tail: pass end minus the moment the first lane ran out of parts, summed; GPU: the parts' look at the GPU and
  device start-up, summed):

  | Run | Wall (s) | Iterations | s per iteration | Master wait (s) | Lane busy (mean) | Tail (s) | GPU look, device (s) | Device wait (s) | Final (Å) |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | base_A1 | 2481.9 | 107 | 23.20 | 1842 |  |  |  |  | 3.79 |
  | base_B1 | 2772.8 | 111 | 24.98 | 2070 | 0.905 | 757 |  |  | 3.88 |
  | base_C1 | 1784.1 | 106 | 16.83 | 1414 |  |  | 629, 127 | 895 | 3.88 |
  | base_A2 | 2367.0 | 104 | 22.76 | 1758 |  |  |  |  | 3.79 |
  | base_B2 | 2494.8 | 106 | 23.54 | 1891 | 0.906 | 692 |  |  | 3.83 |
  | base_C2 | 1974.1 | 115 | 17.17 | 1558 |  |  | 709, 128 | 931 | 3.79 |
  | final_F1 | 2470.7 | 106 | 23.31 | 1884 | 0.911 | 699 |  |  | 3.83 |
  | final_G1 | 2071.7 | 118 | 17.56 | 1645 | 0.930 | 368 | 57, 18 | 1807 | 3.74 |
  | final_U1 | 2357.4 | 107 | 22.03 | 1714 | 0.963 | 114 |  |  | 3.74 |
  | final_F2 | 2465.2 | 104 | 23.70 | 1872 | 0.903 | 708 |  |  | 3.79 |
  | final_G2 | 1881.2 | 109 | 17.26 | 1503 | 0.926 | 344 | 58, 18 | 1681 | 3.83 |
  | final_U2 | 2510.0 | 110 | 22.82 | 1814 | 0.971 | 124 |  |  | 3.83 |

- **Gates** (D13). CPU: mean(F) 2 468.0 s against mean(A) 2 424.5 s, +43.5 s (+1.8 %) <= 229.8 s: **pass**. GPU:
  mean(G) 1 976.5 s against mean(C) 1 879.1 s, +97.4 s (+5.2 %) <= 380.0 s: **pass**. Master's core: B1 2 772.8 s
  and B2 2 494.8 s are slower than F1 2 470.7 s and F2 2 465.2 s, not faster by 556.0 s: the master does not keep
  a core and the final layout stands (decision 7). No final run left a script-path file (the base runs: 20 each,
  the reconstruction service's).
- **Reported.** Per iteration (the iterations vary, 104-118): scripts 23.20 and 22.76 s, masked lanes 23.31 and
  23.70 s, unmasked lanes (U) 22.03 and 22.82 s. The masks cost about 5 % an iteration here: lanes 5 and 6 (CPUs
  32-47, siblings idle) take 6.6-6.7 ms a particle, the eight lanes on shared physical cores 9.4-10.6, and a pass
  waits for the slow ones (tail 699-708 s a run); unmasked, all ten take 9.1-9.2 ms and the tail is 114-124 s.
  Unmasked lanes are about 2.4 % under the scripts an iteration; their walls (2 357.4, 2 510.0 s) equal the
  scripts' within the spread. GPU: on scripts each part looks at the GPU for about 1 s (629-709 s a run), on
  lanes once per lane and pool (57-58 s), and device start-up falls from 128 to 18 s; the median device wait of a
  part doubles (0.61-0.69 to 1.43-1.44 s; sums 895-931 to 1 681-1 807 s), so the GPU lanes gain nothing on the
  whole run. The GPU lanes' lanes 5 and 6 are faster too (6.5 against 7.6-8.1 ms a particle).
- **Exit:** passed: fast gate Release and Debug, the registry's four entries with workers, the timing block
  recorded on the final build with both gates passing, the report
  ([local_backend_resident_report.md](local_backend_resident_report.md)). With it the master-core rule of Phase 2
  is applied, and Phase 2's exit is passed.

### Placement follow-up (2026-12-16)

- **Scope.** The lane placement left open in the report (section 6: decision 4's consecutive blocks put eight of
  ten lanes on shared physical cores at `nparts=10 nthr=8`), measured on fwl-c143206 with the frozen final
  install, no code change. Brief, harness and full report: `~/agent_runs/local_backend_placement/` (`report.md`).
  Arms on PfCRT, two runs each, alternated: W lanes on whole physical cores with their siblings (option 1, by a
  `taskset` shim), U unmasked (option 2 at this layout), P4 the build's blocks at `nthr=4` (each lane its own
  physical cores), U4 unmasked at `nthr=4`; judged on seconds per iteration with the brief's frozen noise rule.
- **Whole cores against unmasked (10 x 8): W slower.** 23.40 against 22.62 s per iteration, +0.78 s (+3.5 %),
  noise 0.32 s. W removes the blocks' tail (65-80 s a run against 699-829 s), but every lane is slower (10.0-10.3
  against 9.4-9.6 ms a particle): ten lanes of four whole cores use 40 of the 48 physical cores. At a common
  stage mix W is 6.0 % over unmasked lanes and equal to the blocks.
- **Pinned against unmasked (10 x 4): equal.** 27.52 against 26.61 s per iteration, +0.91 s (+3.4 %), noise
  2.08 s; +1.0 % at a common stage mix. The blocks put six lanes on socket 0, whose lanes run about 8 % slower a
  particle than socket 1's.
- **Did not count.** The first W run: the stand-in as delivered rewrote only `a-b` CPU lists, the build passes
  comma lists, and its lanes ran the blocks; repeated with a fixed stand-in. No run disturbed; every exit 0.
- **Left open.** The choice among option 1, option 2 and the middle path changes decision 4 and is the
  maintainer's. The follow-up's report recommends option 2 as its own reading of these numbers.

### Cleanup after the run (2026-12-16, maintainer)

- **Dead code deleted.** `qsys_lanes%set_record_stem` and its `stem` component, the planner's call in
  `fill_lanes` (`simple_resource_plan.f90`, out of bounds for the run, changed at the maintainer's request),
  `allocation_stem` and `fill_lanes`'s iteration argument, which only named the stem; the callers in
  `simple_refine3D_strategy.f90` and `simple_resource_plan_tester.f90` follow. Nothing read the stem since D9.
- **`mixed_cpu_gpu_parts.md`.** Its introduction names `qsys_name=local` in place of `qsys_name=local_resident`.

### Even lanes (2026-12-16, maintainer)

- **Ruling.** Decision 12: every lane starts unmasked and the operating system spreads its threads. Basis: the
  timing block of Phase 5 (unmasked lanes 22.0-22.8 s per iteration against 23.3-23.7 for the blocks at 10 x 8)
  and the placement follow-up (whole cores slower than unmasked at 10 x 8, pinned equal to unmasked at 10 x 4).
  No timed run of this build: it starts lanes as the U arms' `taskset` stand-in did.
- **Code.** `simple_qsys_lanes.f90` (no cores; `new_even` takes no CPU count), `simple_qsys_env.f90` (no
  `taskset`, no CPU list; a log line names `OMP_PROC_BIND`, `OMP_PLACES` or `GOMP_CPU_AFFINITY` when they bind
  threads, since every unmasked lane would then take the same first places), `simple_qsys_resident.f90` (no
  `taskset -c` prefix, no `lane_cores`), `simple_resource_plan.f90` (no `lane_core_first`),
  `simple_allocation_record.f90` (seven fields: no `core first`, `cores`), their testers;
  `AI_notes/policies/resources_policy.md`, `docs/guides/project_workflows.md`.
- **Gates.** Release and Debug builds 0 warnings; fast gate Release 15/15 (28 s) and Debug 15/15 (89 s, over the
  60 s budget as before the change); `unit_parallel` 9/9, 663 (qsys environment 73, qsys resident 71, resource
  plan 213: the core checks gone); `forked_process` in the foreground 5/5 (local submission 8, resident lanes
  120). `refine3D` identity at one thread (the labels fixture, six parts on two lanes), the frozen final install
  against this build at one work path (`~/agent_runs/local_backend_even`): 124 of 124 identity-set files equal;
  the other differences are the base runs' nondeterministic and excluded files and the lanes' timing records
  and part logs (execution times, load). This build's lanes ran with every CPU allowed (0-95); the final
  install's lane 1 on CPU 0.
