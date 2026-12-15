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
   A pool is restarted only when its launch settings change (lane count, threads, cores, route).
4. Under positive `nparts` the table holds `min(ncunits, nparts)` lanes of `nthr` threads on consecutive blocks of
   the allowed CPUs, with the route of `mlx`. Under `nparts=0` it is the resource plan's table as it stands;
   this plan does not choose between one lane kind and both, nor `RES_PARTS_PER_LANE`.
5. A lane's allocation travels in its JOB frame (`allocation_record%to_text`, `read`); the matcher takes it from
   one accessor however it arrived.
6. A GPU lane hands its buffer cache back before DONE; a CPU lane makes no call to the GPU library.
7. The master keeps a core to itself only if that is measured faster (section 6); otherwise lanes take the
   plan's cores from the first allowed CPU and the master is unpinned.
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
(`doc/policies/compile_time_policy.md`). Nothing is committed; the result stays in the working tree with the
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
  applied; UI metadata, `doc/policies/resources_policy.md`, `mlx_backend_policy.md` (section 8) and the pages of
  `docs/` that name a local queue follow. A check in an existing module of `scripts/checks/` keeps the retired
  names out. Exit: every Phase 0 snapshot reproduced through `qsys_name=local`; the cluster scripts' bytes equal
  Phase 0's; `rg -w local_resident src production docs` empty; the check fails on a planted name.
- **Phase 5, close.** Fast gate, Release and Debug; the registry's entries with workers; the timing block of
  section 6 on the final build; the report `local_backend_resident_report.md` in the order of
  `doc/how2s/how2write_agent_plans.md`, section 8, with the tags not run and the command lines for the other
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
| `src/main/strategies/search/simple_strategy3D_matcher.f90`, `simple_matcher_ptcl_batch.f90`, `simple_matcher_ptcl_io.f90`, `src/main/mlx/simple_gpu_device.f90` | One accessor for the allocation; accounting gated by GPU use | 1, 2 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90`, `simple_rec3D_exec.f90` | The pool's start and the refusal leave the strategy | 2, 3 |
| The clients listed above and their worker modules | A per-job state leak, if needed | 3 |
| `src/main/commanders/simple/simple_commanders_solve3D.f90`, `src/main/exec/simple_exec_helpers.f90`, `src/main/ui/simple_ui_params_common.f90` | The queue name's choices and its hand-over to nested steps | 4 |
| `src/main/commanders/test/`, `src/main/ui/simple_test/simple_test_ui_class.f90` | Cases in existing suites; no new CTest entry | 1, 2, 3, 4 |
| `scripts/checks/` (an existing module) | Retired names stay out | 4 |
| `doc/policies/resources_policy.md`, `mlx_backend_policy.md`, `persistent_worker_policy.md` (one sentence on `local_worker`, if decision 8 applies), `docs/` pages naming a local queue, `.github/skills/simple-utils/SKILL.md` and `simple-main-resources/SKILL.md` (if needed) | The living description | 4 |
| This note, `local_backend_resident_report.md` (new), `../completed/qsys_resident_lanes.md` (banner only), `doc/implementation_notes/README.md` | Progress, report, index | all |

## Progress

(one entry per phase, written by the run)
