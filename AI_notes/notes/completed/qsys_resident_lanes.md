# Resident CPU and GPU worker lanes in local qsys

Phases 0 to 2 delivered, 2026-12-15 ([report](qsys_resident_lanes_report.md)). Phases 3 and 4 are carried by
[local_backend_resident.md](../planned/local_backend_resident.md), which made resident lanes the local backend on
Linux on 2026-12-15 ([report](../planned/local_backend_resident_report.md)): `qsys_name=local` runs every distributed
part on them and `local_resident` is gone.

Planned, 2026-12-14 (revised the same day after review and the maintainer's rulings). Base `ca48b078f`, where it was
written; a run's base is its own HEAD, recorded in Progress (ruling R4, 2026-12-14). Replaces
[coarray_spmd_execution.md](../rejected/coarray_spmd_execution.md), rejected for now, for local runs (decision 6). First client: distributed
`refine3D`, including its runs as `solve3D` stages. Depends on: the [resources plan](resources_subsystem.md) and the
[mixed-lane plan](../rejected/mixed_cpu_gpu_parts.md)'s lane table (validated: no), for Phase 4 only.

## Why

Every part is a new process every iteration ([MLX policy](../../policies/mlx_backend_policy.md), section 8). On the
M2 trace (`codex_logs/resources-phase0/m2-trace`, iteration 1, 3 parts of 10 threads) a part's BENCH GPU start-up was
0.10 s (look 0.05, device and kernel compilation 0.03, references 0.02). Master wait was 2.121 s and the longest
worker's monitored life was 1.117 s. Each process recorded its own elapsed time. Phase 2 uses timestamps on a shared
monotonic clock to measure how much of that gap residency removes. On the M5 the BENCH GPU start-up is about 0.1 s
a part and iteration, 2–8 % of a part's dense time. Over-splitting pays startup on each successive part. Residency
allows reuse of the process, OpenMP team and MLX runtime. Phase 3 measures the actual first and subsequent kernel
setup costs. Each part still reads, prepares and uploads its references.

## Contract

- **Selection.** For positive `nparts`, the opt-in is `qsys_name=local_resident` on a local distributed refinement.
  Both ordinary `local` and `local_worker` must pass their own [script regression gates](#script-regression-gates).
  Only an assignment received through a resident lane pipe uses DONE as its completion authority.
- A lane is one `simple_private_exec --resident` process with a core set, a thread count and a route, started once
  per `refine3D` run (each `solve3D` stage starts its own) and replaced only when its launch settings change. It runs
  one whole part at a time, with the part's number, range, job description, output names and log. There may be more
  parts than lanes: the next unstarted part goes to the first lane that frees (decision 8); batches and tiles stay
  inside the matcher.
- At one actual compute thread per role, a fixed-seed resident CPU job reproduces the fresh-process scientific
  products byte for byte. Threaded and mixed runs must pass the coverage and scientific checks in Phases 2 and 3.
  The master merges in part order after accepting one matching DONE for every part, including an empty one.
- On Linux a lane starts under `taskset -c <its cores>` before the OpenMP runtime (mixed plan, decision 16).
  macOS uses an unmasked launch. Lane placement and routing use the job description and launch settings.
  Lanes ignore SIGINT, as forked stream stages do (`simple_forked_process`).
- Normal completion drains the pass. On cancellation, lane failure or master loss, even a lane in a running
  matcher must exit within the [shutdown deadline](#shutdown-and-parent-loss). The master fails an incomplete
  pass, records the lane, part and log, and skips merge and replay because part filenames are reused.

## Decisions and rulings

1. **Transport: pipes** (ruled 2026-12-14). The master spawns each lane with a pipe pair. No TCP and no worker
   server: the persistent worker, its script path and its policy are untouched. A cluster form is a later plan.
2. **Every lane is resident, CPU-only lanes included** (ruled 2026-12-14). One mechanism for both kinds.
3. **No scripts and no completion files** (ruled 2026-12-14: "without scripts and touching the disk for every job
   completion"). The resident path writes no part script, job record, `EXIT_CODE_JOB_*` or `JOB_FINISHED_*`. A JOB
   frame goes down the pipe and a DONE frame comes back. Unexpected EOF or exit during an assignment fails the pass.
   `qsys_declare_part_finished` skips the sentinel inside a resident JOB handler. The existing coarray
   exemption and file-backed declarations keep their own completion rules. The part
   products (orientations, partial reconstructions, sigma2 rows) stay files the master merges, as today.
4. **Nothing of a part outlives it** (ruled 2026-12-14: allocation is not a significant part of the total, and the
   cropped box changes all the time). Each part allocates, builds and uploads its references and frees as today; no
   GPU session, no references or buffers kept across parts. A lane that used MLX releases its buffer cache before
   DONE to make memory available for the master's PCG. A CPU-only lane makes zero MLX calls, including telemetry.
5. **Build now** (ruled 2026-12-14). No go/no-go gate; Phase 0 measures the base only for the acceptance rules.
6. **Replaces the coarray SPMD plan for local runs** (ruled 2026-12-14; the plan moved to `rejected/` the same day);
   SPMD may return for clusters.
7. **The switch is the qsys name** (ruled 2026-12-14). `qsys_name=local_resident` runs a positive `nparts` on
   `ncunits` resident lanes of `nthr` threads with the given `mlx`: today's layout, resident. It follows the
   `_worker` overlay idiom and adds no key; `qsys_env` refuses `_resident` on any other backend. Phase 4 decides
   whether `nparts=0` on the local backend is resident by default.
8. **Balance by more parts than lanes, dispatched on completion** (the maintainer's aim, 2026-12-14: more parts
   than worker lanes, so that a much faster GPU lane takes another part as soon as its previous one completes; the
   mixed plan's decision 2). `nparts = K × lanes`. At the start every lane takes a part; afterwards a lane gets the
   next unstarted part when its DONE arrives. The master polls the lanes' read ends for DONE or EOF. Close-on-exec
   prevents a subsequent executable from holding a lane's pipe open. Each pass logs how many parts each lane ran,
   its busy fraction and its idle time after the last part.
9. **Identity is judged at one thread** (`how2write_agent_plans.md`, item 7). Phase 2's byte comparison runs lanes
   of one thread; multithreaded runs are judged by coverage and the fixture's truth gates.

Proposed internal names are `qsys_resident`, `simple_framed_pipe` and `release_gpu_cache`. The qsys
domain definitions own `RESIDENT_MAX_FRAME_BYTES = 65536`, a protocol bound independent of OS pipe capacity.

## Not in this plan

Keeping a part's data, references or GPU buffers for the next part (decision 4). Part products over pipes. Clusters,
TCP and the persistent worker. Choosing lanes of two kinds, K, and end-game rules (the mixed plan; Phase 3 types
lanes with that plan's scratch patch). Coarrays.

## Design

### Backend selection and completion

Resolve the base launcher, part dispatch and completion authority together in `qsys_env`. Carry whether the
CLI key was explicitly supplied (`cline%defined`). The default value in `params%qsys_name` cannot convey that.
Keep the existing internal `qsys_env%new(..., qsys_name=...)` launcher override highest. At the first client's
public entry, an explicit resident request overrides a saved project backend. An explicit ordinary backend on
a project saved as resident likewise opts out. In the absence of either resident case, use the existing selection
order. In particular, keep a nonblank project `compenv` and the existing fallback for a blank name. Retain
project queue metadata when overriding the name. [Environment selection](../../../src/utils/qsys/simple_qsys_env.f90)

| Saved project / request | Expected execution | Completion observed by the caller |
| --- | --- | --- |
| `local` or `local_worker`, inherited | Existing local script launcher or TCP script overlay, respectively | Existing file-backed status |
| `local`, explicit `local_resident` | Local launcher starts the resident refinement pool | Matching DONE on the assigned pipe |
| `local_resident`, inherited | Same pool for eligible distributed refinement | Matching DONE |
| `local_resident`, explicit `local` or `local_worker` | Requested script path | Existing file-backed status |
| Resident request, `script=yes` | Generate the outer submission script through the local backend. Start zero lanes during generation. | Script generation returns |
| Resident refinement invokes a nested startup reconstruction or another script-only step | Use the local base for that step and its workers | That step's ordinary completion contract |

Check an unsupported name such as `slurm_resident` before starting any worker. In the private executor, enter a
scoped pipe-dispatch context only after accepting JOB and clear it on return. Use that context for the resident
exemption in `qsys_declare_part_finished`. A command line naming a queue cannot by itself suppress a sentinel.
Keep the existing coarray branch. In the master, use the resolved local base when selecting reconstruction and
`solve3D` class-sampling threads for resident runs. Preserve the established allocation of existing backends,
including `local_worker`. [Completion declaration](../../../src/utils/qsys/simple_qsys_funs.f90) · [Master reconstruction](../../../src/main/strategies/parallelization/simple_rec3D_exec.f90)

### Pool and worker

| Owner | Implementation |
| --- | --- |
| `src/utils/comm` | Extract length-prefixed framing from `stream_pipe`. Keep its GUI `send_meta`, nonblocking behavior and recovery from a bad stream frame. Expose distinct results for a complete frame, would-block, clean EOF, truncated frame, invalid length and I/O error. Retry interrupted calls. Reuse the existing `poll_fds` binding for pipe descriptors. |
| `src/fileio` | Use `posix_spawn` file actions for the two pipes. Give each child only its own ends, close unused copies, and set close-on-exec on retained descriptors after mapping. Apply SIGINT policy in the lane; handle SIGPIPE on resident writes so a closed reader reports failure to the caller. Guard POSIX-specific code and provide unsupported-platform stubs for Windows builds. |
| `src/utils/qsys` | A `qsys_resident` allocatable component of `qsys_env` owns PIDs and descriptors. `qsys_ctrl` uses `augment_partition_job_descr` and `chash2str` on a clean per-assignment description, applying lane `nthr`, `mlx` and eventually the allocation record. The blocking scheduler sends whole parts and accepts results. qsys has no dependency on commanders or MLX. |
| `production/simple_private_exec` | Register READY, reset per-job state, call `run_private_exec_line(line, part_log)` on the main thread, close outputs, release any MLX cache used, then send DONE. The existing parser, dispatcher and worker body execute the part. |
| Distributed refinement | Start the eligible pool through the run's `qsys_env`. Keep sample publication, pass scheduling, part-ordered merge and reconstruction in the strategy. Call `qsys_env%kill` in `distr_cleanup`. |

For positive `nparts` before the planner lands, derive Linux lane core lists from the process's allowed CPU mask.
Use the scalar layout of decision 7. Take disjoint subsets for admitted lane teams and account for the master's
share while parts run. Diagnose a requested layout that cannot fit. Apply the mixed plan's `taskset` availability
and inherited binding rules. On macOS launch without a core mask. Phase 4 consumes the planner's lists through
the same interface. [Core placement](../rejected/mixed_cpu_gpu_parts.md) · [Poll binding](../../../src/utils/comm/simple_ipc_tcp_socket_helpers.f90)

| Frame | Direction | Payload |
| --- | --- | --- |
| READY | lane to master | Lane ID and PID after initialization and parent monitoring are active |
| JOB | master to lane | Pass ID, part, seed-present flag and optional 64-bit seed, log path, private command |
| DONE | lane to master | Pass ID, part, job start/end RSS, optional MLX active and cached bytes where supported |
| STOP | master to lane | Orderly shutdown of an idle lane |

Treat the command as a distinct payload field with an explicit boundary. Validate the frame size before allocating
and the command length and argument count before copying into the private parser (currently 8,192 characters
and 100 arguments). Drain complete frames before acting on hangup. Treat a truncated or malformed resident
frame as a failed channel. Accept DONE exactly once for the outstanding assignment on that lane. Allocate a
fresh pass ID for every scheduling call, including the continuous follow-up at the same `which_iter`. An unexpected
exit while the pool is needed fails the run. [Private parser](../../../src/main/params/simple_cmdline.f90)

**Job reset.** Capture `get_rnd_state` at lane startup. Before each job restore the intrinsic state and call
counter, clear the cached run seed, then propagate a seed through the existing RNG API only when JOB carries
one. This reproduces the conditional `write_seed_export` of the script path. Check the inherited run directory,
give each part its own log, restore redirection and close task-owned units before DONE. Record memory-monitor
boundaries per invocation and synchronize outstanding device work before measuring release. Query and clear
the MLX allocator only for a job that used MLX. [Seed export](../../../src/utils/qsys/simple_qsys_ctrl.f90) · [Device accounting](../../../src/main/pftc/mlx/simple_pftc_device_mlx.f90)

### Shutdown and parent loss

- **Normal completion.** After all parts in the last pass return, send STOP to idle lanes, close descriptors
  and reap every child with `waitpid`. Track children immediately after each successful spawn, even before READY.
  The same cleanup handles partial startup and repeated `kill`.
- **Cancellation or a failed lane with a live master.** Stop dispatch immediately, record the affected pass, lane,
  part and log, and send SIGTERM to every outstanding lane by PID, including one inside the matcher. Use a monotonic
  grace period, then SIGKILL surviving children and reap them before reporting failure. Skip the incomplete
  pass's merge. EOF and STOP remain sufficient for an idle reader.
- **Abrupt master loss.** Pass the spawning master's PID to each lane. A small native watchdog in the lane checks
  its actual parent before READY and independently during work on Linux and macOS. On reparenting it exits the
  lane process directly, including when the main thread is blocked inside the part. Join the watchdog on normal
  shutdown. It neither consumes JOB frames nor calls Fortran or MLX.
- **Proposed bounds.** Use a 250 ms parent check, a two-second grace period for termination by a live master,
  and a ten-second outer deadline for the supervised shutdown tests on both systems. These are initial design
  values for failure handling. Start the test deadline at cancellation or peer death. Work assignment wakes on DONE.

## Phases

### Phase 0. Capture the controls

Build the recorded base in Release and run the fast gate, `unit_ipc` and `unit_parallel`. Capture the two
script controls below on this build. Prepare the [multistate labels fixture](../../../src/main/commanders/test/simple_commanders_test_highlevel_msworkflows.f90)
once and use fresh project copies. The fixture currently calls the commander and supplies no part count.
Drive its `refine3D refine=prob` command through the public `simple_exec` entry with `nparts=6 ncunits=2`.
Run at least two iterations, twice under the one-thread CPU configuration and twice at the fixture's thread
count. Record the resolved backend and effective layout. For the byte comparison set `mlx=no` and constrain
each actual worker, master and reconstruction compute team to one thread. Verify team sizes inside the
regions. `nthr=1` alone specifies only a part's team. Snapshot committed poses, sigma2 records and both
half-maps per pass or iteration as each product becomes available, before reuse of its filename. The two
single-thread controls must agree byte for byte. [Master team selection](../../../src/main/exec/simple_exec_helpers.f90)

On the M2 run the prepared [beta-galactosidase dense replay](../rejected/mixed_cpu_gpu_parts/m2_development_metal.md)
twice with `nparts=6 ncunits=2 mlx=yes`. Record machine, SIMPLE and MLX revisions, per-iteration and
whole-run walls, master waits and worker lifetimes in Progress. Ruling R1 (2026-12-14): the run of Phases 0-2 is on
the dell (Linux, no GPU); the M2 replay moves to Phase 3, and a CPU replay of beta-galactosidase on the dell
(`solve3D` stages 1-3, `nparts=6 ncunits=2 nthr=6`, twice) takes its place for Phase 2's timing.

### Script regression gates

Capture expected scripts and observations in Phase 0. Repeat the following checks on the candidate after
pool/framing work (Phase 1), public selection (Phase 2) and planner integration (Phase 4). Run base and
candidate with identical seed, paths, project metadata, part overrides and team settings. Compare representative
generated **part script bytes** against the base for each backend separately. For real execution, observe
submission, status files and scheduler decisions before `qsys_cleanup` removes evidence. Use the success and
failure cases as assertions in the existing test suites.

| Path | Real successful job | Failure, isolation and ownership |
| --- | --- | --- |
| `local` | Execute the generated scripts directly through local qsys. Verify the private commands, row ranges, part outputs, per-part job records, zero `EXIT_CODE_JOB_*` and `JOB_FINISHED_*`. Require the master's file-based completion and expected merge. | Fail one submitted part before its sentinel. Require its nonzero exit-code file, identification of that part and failure before merge. Check that neither a TCP worker server nor a resident lane starts. |
| `local_worker` | Launch an owned `simple_persistent_worker` through the local base. Confirm a real TCP task delivers the generated script path, the worker executes it in its script slot, and the existing scheduler observes the same per-part products, job records, exit codes and sentinels. Run enough parts to reuse a worker and check the expected merge. | Fail a script before its sentinel and require the master to report file-backed failure. Assert zero resident lane starts. Exercise a client reusing the owner's server, close the client, and submit another job through the owner. Confirm owner shutdown terminates its script workers. |

Run success and deliberate failure in separate fixtures. For each backend compare the fixed-seed scientific
products to its own Phase 0 control. Test the client/owner lifecycle in a successful fixture so the intentional
job failure cannot end the server before the reuse check. Give each real job a supervisor deadline so a missing
sentinel fails the test.

Also compare generation with `script=yes` for both existing backends against their respective base artifacts.
Assert that generation launches zero workers and executes zero parts. Run the existing stream pipe tests and a
stream worker smoke case after extracting the shared framing. [Existing worker contract](../../policies/persistent_worker_policy.md)

### Phase 1. Pool mechanics and deterministic dispatch

Implement framing, spawn, poll, pool ownership, the library scheduler and the private worker loop. Keep the
unit tests short. Put cases that deliberately terminate processes under an external supervisor in the existing
`simple_test_exec test=forked_process` platform entry. The supervisor owns a deadline and cleanup even if the
candidate hangs or exits by signal.

1. **Six parts on two lanes.** Use six known part IDs and row ranges. Dispatch one to each lane and wait for
   acknowledgements that both have entered their first part. Hold lane A at a fixture handshake. Allow lane B
   to finish, then wait for B to acknowledge entry to its second part **before releasing A**. Use a test-owned
   control channel for the handshake. Run the same blocking scheduler and assignment path used by refinement.
   Record pass, part, range and PID. Independently require the six expected assignments and six matching
   completions exactly once, correct ranges, two distinct initial PIDs, both busy at the barrier, peak concurrency
   of two, and successful drain before the pass returns. Deadlines detect hangs; the release condition is an event.
2. **Death during work.** In one supervised run, wait until both parts have acknowledged entry and kill the
   master abruptly. Observe every recorded worker PID exit by the shutdown deadline, including the held worker.
   In a second run, kill one working lane while its sibling is held. Require nonzero master exit with the
   failed lane, part and log, sibling termination and reaping, and zero entry to the merge. Also cancel a
   live master with work in flight. Test loss before READY, idle EOF, second-spawn failure and repeated cleanup.
   Run these process cases on Linux and macOS. Ruling R2 (2026-12-14): the run of Phases 0-2 runs them on Linux;
   their macOS runs are left open, with the C code guarded so that it builds there.
3. **Protocol edges.** Split headers and payloads, deliver a final complete frame with hangup, truncate a frame,
   supply a malformed length, and close the reader during JOB. Assert the expected receive/send status and
   bounded failure, including survival of the master on a broken write. Inject duplicate, wrong-part and old-pass
   DONEs. None advances the completion count. Test the maximum supported command length and argument count
   through dispatch and `parse_private_line`, then each limit plus one and an oversized outer frame. Reject
   invalid jobs before invocation. Exercise the stream's existing resynchronisation behavior separately.
4. **Exit.** Run the script regression gates, `unit_ipc`, `unit_parallel`, the process cases, the fast gate
   and `python3 scripts/simple_check.py --verbose test_registry`. Record platform results individually.

### Phase 2. Public selection and CPU refinement

- Implement and test every row of the backend selection table through the public entry, including a saved
  `local` project with an explicit resident request, a saved resident project with explicit `local_worker`,
  nested startup reconstruction, an unsupported suffix and `script=yes`. Check the resolved base,
  actual process launched and observed completion mechanism. Cover blank saved scheduler names and existing qsys
  overrides in the environment tester. Re-run both script regression gates.
- Run the Phase 0 job with `qsys_name=local_resident nparts=6 ncunits=2` on a fresh copy. Verify six distinct
  logical parts of the expected ranges each pass, the same two PIDs over at least two iterations, and a PID
  processing successive parts. Include a range with zero sampled particles and a continuous follow-up with the
  same `which_iter` and a new pass ID, each with a matching local script control. Compare sampled IDs and halves.
  Assert one merge per complete pass in part order. Count file creation at the script, job-record and completion
  writers during resident part dispatch. Require zero part scripts, job records, exit-code files and sentinels
  before cleanup, while still checking that the expected scientific part files exist.
- At one actual compute thread per role require byte identity to the Phase 0 scientific snapshots. With
  threads, require coverage and the fixture's truth gates. In one lane run the same part twice from identical
  inputs, then different parts in both orders against fresh workers. Check per-job logs, redirected output
  restoration and seed handling for unset, explicit 64-bit and project-restored seeds. Check unset versus set
  propagation directly; use fixed seeds for scientific byte identity.
- Timestamp send, receipt, handler entry, return, cache release and master wake on the same monotonic clock.
  Compare with the correspondingly instrumented local control. After warm-up repeat a fixed-shape job to
  test retained memory, freezing its allowance from control measurements before judging the candidate.
  Record varying-shape RSS separately. Record outcomes in Progress.

### Phase 3. GPU and CPU lanes on the M2

Repeat Phase 0's dense replay in alternating pairs, each arm twice. Compare two GPU lanes at `nparts=6`
on `local_resident` and `local`. Then use the mixed plan's scratch layout with one GPU lane (`mlx=yes` to
prove actual GPU work) and two CPU lanes (`mlx=no`), at K = 1, 3 and 6 (3, 9 and 18 parts). Match
inputs, seed, teams, batch, resource caps, handoff, actual master team and master route between arms.
Require correct route, coverage and halves, zero MLX calls on CPU lanes, GPU active memory back to its
pre-job level at DONE and cache release before master PCG. Record active and cached memory separately where
available, first and later GPU startup, whole-run and iteration walls with the block's spread, and the balance
line for each layout. The GPU's part count, busy fraction and tail are performance observations. Phase 1's
handshake decides whether scheduling follows completion.

### Phase 4. Planned path

After the resources plan's Phase 2 and the mixed plan's lane table, use the same pool with planned teams,
cores, route and per-lane allocation record. Run whole `solve3D` jobs with and without a GPU, across stage
changes and interruption. Require the stage to release its workers, apply the mixed plan's whole-run criteria
(section 6), and repeat both script regression gates. Record the decision on the `nparts=0` default and update
the MLX and resources policies with the qualified behavior.

**Stop conditions.** Stop the affected phase on a nonrepeatable single-thread CPU control, a Phase 2 scientific
byte difference, either failed script regression, incomplete or duplicate coverage, a merge after failure, or
a worker surviving its shutdown deadline. Add a file-table row before widening implementation scope. Keep
the existing scientific tolerances. Alternate timed arms on an idle machine and report per-iteration medians
alongside whole-run walls. Record the results and any deviations in Progress.

### File disposition

Phases are listed as digits separated by commas; a file the work needs beyond these rows gets a row here first, with its
reason in Progress, and is edited after (ruling R3, 2026-12-14).

| File or owner | Change | Phases |
| --- | --- | --- |
| `src/utils/comm/simple_framed_pipe.f90`, its tester, `src/main/stream/shared/simple_stream_pipe.f90` and its tester | Shared framing and resident error states. Preserve the stream adapter and its bad-frame recovery tests. Use the existing arbitrary-descriptor poll binding. | 1 |
| `src/fileio/simple_posix.c`, `simple_syslib.f90`, `posix_stubs_win32.c` as needed | Spawn, descriptor ownership, local signal handling, in-flight parent-loss watchdog, termination/reaping, allowed Linux CPU mask and platform guards; the CPU list empty, not unallocated, where there is no mask; a lane's release of the heap's free memory | 1, 2 |
| `src/defs/simple_defs_qsys.f90` (new) | Resident frame limit and proposed lifecycle timing constants; the queue-name suffix and the scheduler's bench record name | 1, 2 |
| `src/utils/qsys/simple_qsys_resident.f90`, `simple_qsys_resident_tester.f90` (new) | Pool lifecycle, assignment results, platform fixture and failure supervision | 1, 2 |
| `src/utils/qsys/simple_qsys_resident_frame.f90` (new) | The four frames' one encoder and decoder, shared by master and lane, with their payload bounds | 1, 2 |
| `src/utils/qsys/simple_qsys_resident_lane.f90` (new) | The lane side of the protocol (READY, JOB to handler to DONE, STOP and EOF, the parent watchdog), shared by `simple_private_exec --resident` and the process cases' fixture lanes | 1, 2 |
| `src/utils/qsys/simple_qsys_env.f90` and its tester | Backend resolution, saved/explicit names and overrides, pool ownership, script generation and cleanup | 1, 2 |
| `src/utils/qsys/simple_qsys_ctrl.f90` and its tester | Reuse part descriptions, refill on DONE, pass validation, timing and balance records, direct and TCP script regression fixtures | 0, 1, 2 |
| `src/utils/qsys/simple_qsys_funs.f90` | Scope sentinel exemption to the worker's active pipe assignment | 2 |
| `production/simple_private_exec.f90`, `simple_private_exec_driver.f90` | Resident entry, frame and parser bounds, private execution, reset and per-part diagnostics | 1, 2 |
| `src/main/exec/simple_exec_helpers.f90`, `src/main/ui/simple_ui_params_common.f90` | Carry explicit selection at script generation and list the new queue choice | 2 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90`, `simple_rec3D_exec.f90`, `src/main/commanders/simple/simple_commanders_solve3D.f90` | Pass the resolved execution setting across refinement and nested steps, preserve local master team sizing, start and stop the pool | 2, 4 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90`, `src/main/mlx/simple_gpu_device.f90` | Per-job BENCH and cache accounting gated by actual GPU use | 2, 3 |
| `src/main/strategies/search/simple_matcher_ptcl_io.f90` | A project saved as `local_resident` budgets the parts' particle buffers as `local` does | 2 |
| `src/main/commanders/test/simple_commanders_test_class.f90`, `src/main/ui/simple_test/simple_test_ui_class.f90` | Register cases in existing suites and platform entry and list sub-suites | 1 |
| `src/main/commanders/test/simple_commanders_test_highlevel_msworkflows.f90` | Prepared labels fixture, public-entry control and resident run, pass snapshots | 0, 2 |
| `AI_notes/policies/mlx_backend_policy.md`, `AI_notes/policies/resources_policy.md` | Qualified device and planner behavior | 4 |
| This note | Results, comparison evidence and outstanding platform runs | All |
| `doc/implementation_notes/planned/qsys_resident_lanes_report.md` (new) | The review report of the run of Phases 0-2 | 2 |

## Progress

Pre-implementation checks on macOS using the existing build reporting `ca48b078` passed
`qsys_environment` (43/43), `qsys_control` (60/60) and `stream_pipe` (61/61).
The paired script executions, six-part resident fixture and Linux/macOS shutdown cases above are
planned gates. Record the base captures and subsequent results here, one entry per phase.

### Phase 0, 2026-12-14, dell: the controls

**Base and machine.** The run's base is its own HEAD, master `130961d73` (ruling R4). The dell: Oracle Linux 8.10,
Intel Core Ultra 9 285 with 24 cores and no hyperthreading (CPUs 0-7 performance, 8-23 efficiency cores), 62 GB, no
GPU; gfortran 15.2.1 of gcc-toolset-15, CMake 3.26.5. `taskset` is present (`/usr/bin/taskset`); the shell leaves
`OMP_PROC_BIND` and `OMP_PLACES` unset. The base tree is `git archive HEAD` with the maintainer's `.deps/` copied in
(no OpenBLAS build), configured with `cmake -S <src> -B <tree> -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DNICE=OFF
-DUSE_ARCHOPT=ON -DFORTLS=OFF -DPython3_EXECUTABLE=/usr/bin/python3.12`; it built in about 100 s at a load of 0.14 and
is kept unchanged as `scratch/keep/build_base`. On it the fast gate passed 15 of 15, `unit_ipc` 5 groups with 279
assertions and `unit_parallel` 6 groups with 307 assertions.

**Files changed (3).** This note: the file-table row whose phases read `0–2` now reads `0, 1, 2` (R3), and rulings
R1, R3 and R4 are recorded where they apply. `simple_commanders_test_highlevel_msworkflows.f90`: the labels route is
split into its start (drawn labels and starting maps), its `refine3D` command line and the copy of its final maps,
called in the same order as before; `suite=labels_prepare dir=` makes that start once, and `suite=labels_public dir=
nparts= [ncunits= maxits= qsys_name= mlx=]` runs the route's command through `$SIMPLE_PATH/bin/simple_exec` on a fresh
copy at the same path every run (`<cwd>/labels_public`), writes `qsys_name` into the copy's project (the inherited
selection) and checks the path and labels, gating the truth at the route's own ten iterations. `simple_qsys_ctrl_tester.f90`:
the part script of the local queue and of the persistent workers' dispatch pinned line by line (only the local one
executable); four local parts on two computing units through a stand-in executable (ranges, job records, exit status
0, sentinels, never more than two at once, no worker server); a part that exits 3 before its sentinel is identified
with its status. `qsys control` holds 78 checks; twelve concurrent runs of `unit_parallel` passed.

**The labels controls on the base.** The fixture is prepared once (`scratch/keep/labels_prepared`, read-only: the
beta-galactosidase known-pose fixture of three compositional states, 3 000 particles, the drawn labels and their
starting maps). Each run copies it and runs `simple_exec prg=refine3D ... refine=prob nstates=3 lp=8 nspace=1000
update_frac=0.9 objfun=euclid ml_reg=yes prob_beta_end=1 nparts=6 ncunits=2 mlx=no` with `SIMPLE_SEED=20261019`. The
resolved backend is the project's saved `local`; six parts per pass ran as six processes, never more than two at once,
and no worker server or other process started. One thread for every role: `nthr=1` and `OMP_THREAD_LIMIT=1`, because
on `local` the master's reconstruction asks for `max(nthr, min(32, nparts*nthr))` threads (it logs "on 6 threads") and
nothing else caps it. Team sizes were verified inside the regions with libgomp's affinity display, which prints a line
for every thread of every team larger than one: none in the master's, the workers' or the test's log of any one-thread
run, against 3 878 master lines (teams of 24, 20, 8, 7 and 2) and 480 worker lines (teams of 8) at eight threads. Every
part process had at most one other OS thread, idle in a futex (the stack prefetcher or memory monitor).
- Two runs at one thread, three iterations (`t1_local_a` 230 s, `t1_local_b` 232 s): every scientific product agrees
  byte for byte, compared as the last snapshot of each file in each iteration window (the windows bounded by the writes
  of `states_iterNNN.txt`): 50 files, 119 products (both half-maps of each state, filtered and unfiltered, the sigma2
  store and the parts' records, the parts' pose documents and readouts, the state files, the FSCs and the project). The
  one declared exclusion is the wall-clock `date=`/`time=` of the job records programs append to the project. The
  control repeats; the stop condition is not met.
- Two runs at eight threads per part, the route's ten iterations (`t8_local_a` 111.7 s, `t8_local_b` 111.0 s; a first
  run 111.9 s validated the pipeline): every truth gate of the route passes with identical values (accuracy 0.9953,
  adjusted Rand index 0.9889, median rotation error 1.84 deg, median shift error 0.067 px, largest population error
  0.0047, every state resolved), and 94 of 99 scientific files agree byte for byte; the five that differ are part
  readouts whose threaded sum `neff_sum_phys` differs in the last digits. Master waits per pass: 37-54 s at one thread,
  5.2-8.4 s at eight threads.

**Script regression captures (the base's expected scripts and observations).** A watcher (inotify on the run tree,
CLOCK_MONOTONIC, versioned copies, and `/proc` sampled every 50 ms for this run's SIMPLE processes) records every
script, job record, exit status, sentinel and deletion, and every process with its parents and lifetime.
- `local`, success: each pass writes six executable part scripts, six job records, six exit statuses (all 0) and six
  sentinels, which the next pass's cleanup deletes; each part process starts within 4 ms of its script; part script
  bytes repeat run to run (compared with the build tree's path replaced, so a candidate tree compares). Failure: a
  stand-in `simple_private_exec` (`scratch/keep/fail_tree`) makes part 3 exit 7 before its sentinel; the master stops
  with "REFINE3D: 1 PART(S) FAILED; part 3 (exit status 7, script distr_simple_script_3)" before any merge (no
  completed pass) and cancels the part in flight; no worker server or lane starts.
- `local_worker` has a base defect, recorded and left (the persistent-worker path is outside this plan): the queue
  description keeps the name `local_worker`, `qsys_ctrl` makes a generated script executable only for the name
  `local`, so the workers' launch scripts are not executable, the local backend's `setsid nohup <script> &` fails in
  the background, no `simple_persistent_worker` starts and the master waits indefinitely (captured as such). The TCP
  path is therefore captured with a launch assist (`worker_launch_assist.sh`) that runs each generated launch script
  with `bash`, as the local backend would were it executable; later phases rerun the same assisted captures. Assisted,
  two runs at one thread agree with each other byte for byte (50 files) and with the `local` control in every
  scientific product except the project, whose saved queue name differs; their part scripts differ from `local` only by
  the header `#WRITTEN FOR EXECUTION BY SIMPLE_WORKER` and the missing execute bit. Two workers ran all 18 parts as
  `bash <script>` in their script slots (each worker reused three times a pass) with the same records, statuses and
  sentinels, and ended with the master. With part 3 failing, the master reported the file-backed failure before any
  merge. Owner and client: while the owner's first pass ran, a client `reconstruct3D` (two parts, `worker_server=`)
  connected in client-only mode, its parts ran under the owner's two workers, it exited normally and wrote no worker
  scripts; the owner then ran 14 of its 18 parts and ended normally, and both workers were gone after it.
- `script=yes`: both backends write the same outer `refine3D_script` and run nothing else (no part script, no worker,
  one `simple_exec`); the `local` script is executable, the `local_worker` one is not (the same defect).

**Timing replay for Phase 2 (R1).** No finished `solve3D` stage directory with its project survives in earlier runs'
evidence, so the replay is the first three stages of a beta-galactosidase `solve3D` (`/data/bgal/tst/3_selection`
copied; two `shc` stages, then the first dense `refine=prob` stage; `nsample=1500 mskdiam=180 pgrp=d2 pgrp_start=c1
mlx=no nthr=6 nparts=6 ncunits=2`, fixed seed), at the same path every run, on an otherwise idle machine (load 1.0
before; the run's own lanes and master raise it to 7-11). Two runs: 243.9 s and 244.9 s (spread 0.4 %). Per pass
(53 passes of six parts): the longest part lives 0.89 s (median), the pass spans 2.2 s, the master waits 2.2 s, and a
freed computing unit gets its next part 0.043 s after the finished part's sentinel (median of four refills a pass);
the summed master wait, 134 s, equals the parts' summed span. Iterations: 51, median 5.07 s.

**Exit.** Base Release build, fast gate, `unit_ipc`, `unit_parallel`: passed (above). Controls: the one-thread pair
repeats byte for byte; the threaded pair passes the route's gates. Script regression captures for both backends,
success, failure, owner/client and `script=yes`: recorded. Repository Release tree with the Phase 0 tests: fast gate
15/15; Debug tree (`build_debug`): fast gate 15/15; `scripts/simple_check.py all` passes; the declarations of both
Fortran files are aligned; the refactored in-process labels route passes its gates (accuracy 0.9953).

**Decisions taken under delegation.** (1) Snapshots come from an external watcher, the same for the script and the
resident path, and are compared per iteration window, because the number of close events of one file varies (inotify
merges identical unread events; some files are written in several steps). (2) One thread for every role is
`OMP_THREAD_LIMIT=1`, the only cap the base's local master boost has. (3) The one-thread controls run three
iterations; the threaded ones the route's ten, so its truth gates apply; "the fixture's thread count" is read as eight
threads per part, the route's profile. (4) `local_worker`'s base defect is captured as it is and with the launch
assist. (5) Failure is injected by a stand-in executable in a linked copy of the install tree. (6) A public run's
`qsys_name` goes into the copy's project, the inherited selection, since on the base a saved queue overrides the
command line. (7) The zero-sample range and the continuous follow-up, with their local script controls, are left to
Phase 2, which asks for them. (8) The local cases are assertions of the `qsys control` suite; the TCP path's real
executions (success, failure, owner and client) stay driver captures here, because they need installed binaries and
the launch assist; Phase 1, which owns the platform entry's registration, decides whether they join it.

**Evidence.** Under `/home/elmlundho/agent_runs/qsys_resident/scratch/`: `keep/controls/<tag>/` for `t1_local_a`,
`t1_local_b`, `t8_local_a`, `t8_local_b`, `t8_local_pre`, `t1_worker_a`, `t1_worker_b`, `fail_local`, `fail_worker`,
`worker_noassist_defect`, `life_owner`, `life_client`, `sy_local`, `sy_worker` (run.txt, logs, `watch/events.tsv`,
`watch/procs.json`, snapshots); `keep/bgal/bgal_local_{a,b}/` (logs, BENCH, events, `pass_report.txt`); the tools in
`keep/tools/` (`watch_run.py`, `run_labels.sh`, `compare_snaps.py`, `compare_scripts.py`, `analyze_run.py`,
`pass_report.py`, `worker_launch_assist.sh`, `life_capture.sh`, `script_yes.sh`, `run_bgal.sh`); build and gate logs in
`logs/` (`base_*`, `p0_fast_gate_2.log`, `debug2_fast_gate.log`, `p0_unit_parallel_1.log`, `labels_route_repo.log`).

**In short.** On this machine the distributed labels job at one thread repeats byte for byte, so Phase 2's identity
test has a sound reference, and at eight threads it differs only in part readouts. The script path's evidence is
captured for both backends, but `local_worker` cannot start its workers on a local base without help, which the
maintainer should know independently of this plan. In the replay the master's wait is the parts' own span: a freed
unit is refilled within about 40 ms, so what residency can still remove on the dell is each part's process start
inside those 0.3-1.6 s part lives, which Phase 2 measures.

### Phase 1, 2026-12-14, dell: the pool, the framing, dispatch on completion, the process cases

**What was built.** Seven new files and nine edited, on base `130961d73`. `src/utils/comm/simple_framed_pipe.f90`: the
length-prefixed framing extracted from the stream pipe, telling apart a frame, nothing yet, a clean end, an end
mid-frame, a bad length and a read error, and on writes a frame sent, skipped, dropped (not begun within the retry
budget), abandoned part-written (the channel then broken), a reader that is gone, and a write error; interrupted
calls are retried; with `no_sigpipe` a reader that is gone is reported instead of raising SIGPIPE.
`simple_stream_pipe.f90` is now an adapter over it with the stream's policy unchanged: the same warnings, the same
non-blocking behaviour, `send_meta`, `discard`, the partial-frame limit, a bad length dropped and the pipe read again
in the same call, and plain writes (a stream writer is still ended by SIGPIPE, as before). `src/fileio/simple_posix.c`
gained one block (bound in `simple_syslib.f90`): pipes that close on exec, `posix_spawn` of a lane with its two pipe
ends as descriptors 3 and 4 and every other descriptor left behind, a write that reports a reader that is gone, reaping,
a monotonic clock, the lane's parent watchdog thread, the allowed CPU list and the program's own path.
`src/defs/simple_defs_qsys.f90` holds the bounds: frames of at most 65 536 bytes, commands of at most 8 192 characters
and 100 arguments (the private parser's arrays, which it does not check), the 250 ms parent check, the two-second
grace, the ten-second test deadline. `simple_qsys_resident_frame.f90` is the one encoder and decoder of READY, JOB,
DONE and STOP (fixed binary fields, the log path and the command as counted strings, a payload of exactly their size).
`simple_qsys_resident_lane.f90` is the lane side, shared by `simple_private_exec --resident <lane> <master pid>` and the
test fixture lanes: SIGINT and SIGHUP ignored, its pipes kept from what a part starts, the watchdog started and the
master checked to be its parent before READY; each JOB starts from the lane's starting random state with SIMPLE_SEED
set only when the JOB carries a seed; a command the parser cannot take is answered REJECTED without running; it ends
with status 0 on STOP or the end of its JOB pipe, 3 on a broken channel, 75 when its master is gone.
`simple_qsys_resident.f90` is the pool, an allocatable component of `qsys_env` released by its `kill`: it starts the
lanes and waits for their READY, sends a JOB to an idle lane, returns each accepted DONE or lane failure after draining
the complete frames that came first, accepts a DONE only for the pass and part the lane runs, notices a lane that
ended without an end of file, and stops lanes in order (STOP, the end of their pipe, SIGTERM, SIGKILL after the grace,
all reaped). `simple_qsys_ctrl.f90` builds each part's command from a copy of the job description, so a resident part
runs exactly the command its script would, applying the lane's threads and route where they differ, and its blocking
scheduler gives every idle lane a part, then the next unstarted part to the lane whose DONE arrives, with a fresh pass
identity per call, each part's log `RESIDENT_PART_<n>.log` in the run directory, one line per lane (parts run, busy
fraction, idle time after its last part) and the usual `PARTS COMPLETED` line; it returns the failure instead of
stopping, for its caller to stop. `simple_private_exec --resident` serves its parts with `run_private_exec_line`, its
output in the part's log, and refuses a part whose log lies outside the run directory it inherited.

**Files.** New: `src/defs/simple_defs_qsys.f90`, `src/utils/comm/simple_framed_pipe.f90` and its tester,
`src/utils/qsys/simple_qsys_resident.f90` and its tester (a submodule), `simple_qsys_resident_frame.f90`,
`simple_qsys_resident_lane.f90`. Edited: `src/fileio/simple_posix.c`, `simple_syslib.f90`,
`src/main/stream/shared/simple_stream_pipe.f90`, `src/utils/qsys/simple_qsys_ctrl.f90`, `simple_qsys_env.f90`,
`production/simple_private_exec.f90`, `simple_private_exec_driver.f90`,
`src/main/commanders/test/simple_commanders_test_class.f90`, `src/main/ui/simple_test/simple_test_ui_class.f90`, and
this note. Two rows were added to the file table before their files were made (R3): the frame codec and the lane
side, each a class in a module of its own, because master and lane must share one encoder and the production lane and
the test fixture lane must share one loop.

**Item 1, six parts on two lanes** (`forked_process suite=resident_lanes`). A forked master starts two fixture lanes
(this test program again, serving the production lane loop with a handler that leaves enter and exit markers and waits
at a hold marker) and runs the production scheduler over six parts of 100 particles. Both lanes are held at their first
part; the test sees both enter with two different pids and neither leave, releases lane B, sees B enter part 3 while
A still holds part 1, then releases A. Every part ran once, on its range, in the one pass; at most two ran at once,
and two did; all six exits came before the master returned; six DONEs accepted, none rejected; both lanes
gone afterwards. Lane 1 ran 1 part, busy 99.9 % of the pass; lane 2 ran the other 5.

**Item 2, deaths.** The master killed (SIGKILL) while both lanes are inside a held part: both lanes are gone 253 ms
later, every run, by the watchdog. One lane killed while its sibling is held: the master stops the sibling with
SIGTERM 20 ms later, reaps both and ends non-zero, its failure naming the lane, its pid, part 2 and
`RESIDENT_PART_2.log`, and the merge marker it writes after a completed pass is absent. Cancellation, which SIMPLE
sends to a local job's process group, reaches master and lanes alike: all gone in 10 ms. Lanes that end before READY
(`false`) fail the start, reaped; a JOB pipe closed under an idle lane ends it with status 0 and is reported; the
second lane failing to start leaves the first stopped and reaped; a JOB to a lane already killed is reported and the
master lives on (no SIGPIPE); stopping twice, after a failure or before a start is harmless; lanes survive SIGHUP.
After every case the test finds none of its lanes alive (by recorded pid) and, on Linux, no process left in the
case's directory; a lane alive past the deadline would fail the case and be killed by its recorded pid.

**Item 3, protocol edges.** In one process (`unit_ipc suite=framed_pipe`, 40 checks): a header and a payload split
over writes, two frames then the writer's end (both frames, then a clean end), a frame cut short (truncated), lengths
of zero and beyond the bound (bad length, buffered bytes dropped, the next frame read), a reader that is gone (reported
twice, the process unharmed), a full pipe (an unbegun frame dropped, the channel not broken). On played lanes
(`unit_parallel suite=qsys_resident`, 58 checks): another part's, an earlier pass's and a duplicate DONE complete
nothing and are counted rejected; a DONE then the lane's end come in that order; a command beyond either bound and a
log path beyond its bound are refused before anything is written; a busy lane takes no second part; a lane that ends
while its pipe is held elsewhere is still seen; the scheduler on a pool without lanes fails at once. With real
`simple_private_exec --resident` lanes: READY; a command of exactly 8 192 characters and 100 arguments runs through
dispatch, `parse_private_line` and `print_ui_json` (also in the Debug build, with runtime bounds checking); one
character more is refused by the master; one argument more, sent past the master's check, is refused by the lane
unrun; a log outside the lane's run directory is refused; a frame header of 65 537 bytes ends the lane that reads it
(status 3); STOP ends the other with status 0. The stream's own resynchronisation tests (`stream_pipe`, 61 checks) pass
unchanged.

**Gates checked by planting faults.** Each planted fault made its gate fail, then the source was restored byte for
byte (`scratch/keep/p1_mutation_summary.txt`): a scheduler that refills only after a whole round fails "the lane that
finished takes the next part"; lanes without the watchdog fail "both lanes end within the deadline" (and the test
kills them); a pool accepting any DONE fails the validation checks.

**Exit.** Script regression gates on the final build (`scratch/keep/p1b_gates_verdicts.txt`, 23 gates, none failed):
`local` at one thread reproduces the Phase 0 control in every scientific product (50 files, 119 per-iteration
products) with byte-identical part scripts (the build's path aside), six scripts, job records, exit statuses 0 and
sentinels per pass, never more than two parts at once, no worker and no lane; its injected failure is reported as
before; `local_worker` unassisted still starts no worker (the base's defect, unchanged), assisted it reproduces its
own control byte for byte with every part in a worker slot, its failure is file-backed as before, and the owner and
client behave as in Phase 0; `script=yes` writes the base's outer script with the base's mode for both, running
nothing. `unit_ipc`, `unit_parallel` and every `forked_process` sub-suite pass; `lib_stream` and the stream worker smoke
case `stream_preproc` pass; the fast gate passes 15 of 15 on Release and on the Debug tree; `simple_check.py
--verbose test_registry` is consistent (run with the build's Python 3.12: `python3` here is 3.6, below the floor);
`simple_check.py all` passes; every touched Fortran file is aligned. The process cases are Linux results; their macOS
runs are open (R2).

**Places for the Mac check** (all in the new block of `simple_posix.c` unless named): `simple_pipe_cloexec` uses
`pipe2` on Linux and `pipe` then `fcntl` elsewhere (a fork in another thread between the two could inherit a lane's
end there); `simple_write_nosigpipe` sets `F_SETNOSIGPIPE` where it exists, because macOS signals the whole process on
a broken pipe; `simple_spawn_lane` (`posix_spawn`, `F_DUPFD_CLOEXEC`, `environ`); `simple_monotonic_ns`
(`clock_gettime`); the watchdog (`pthread`, `__atomic` builtins, `getppid`); `simple_allowed_cpus` (Linux
`sched_getaffinity`, minus ENOSYS elsewhere); `simple_self_exe_path` (`/proc/self/exe`, `_NSGetExecutablePath`); in
the tester the `/proc` scans and the zombie check are Linux-only. Windows builds get minus ENOSYS from every new
function, so `posix_stubs_win32.c` needed nothing.

**Decisions taken under delegation.** (1) The fixture lanes of the process cases are this test program, started by
the production pool with `test=forked_process dir=<case> --resident`, serving the production lane loop with a marker
handler; the real `simple_private_exec --resident` is exercised separately with real private commands, since no
private program can be held at a handshake. (2) The per-job reset lives in the shared lane loop: the starting random
state with a zero reseed count, SIMPLE_SEED unset, then set only from the JOB, as the script path's conditional
export. (3) A live master that sees a lane fail stops the others itself (SIGTERM, grace, SIGKILL); a cancellation
reaches the master's process group, lanes included, and the master installs no handler of its own. (4) Each part has
its own log in the run directory, deleted when the part is sent; a lane refuses a log outside its working directory,
which is how it checks the run directory it inherited. (5) A part's command is built per assignment from a copy of the
description, so it equals the script's command. (6) The proposed names and bounds are kept as proposed; the GPU cache
release and MLX accounting are Phase 3's. (7) An independent review of the code found and had fixed: the process-wide
SIGPIPE of macOS pipes, lanes dying on a hang-up their master survives, a scheduler that could wait with no lane, SIGKILL
without SIGTERM in the orderly stop, a lane's end unnoticed while another process holds its pipe, a failure message
overwritten, and the log length unchecked. Left as notes for Phase 2: an OpenMP worker thread keeps its own random
state from one part to the next (one-thread identity is unaffected).

**In short.** The pool runs whole parts on resident lanes, gives the next part to the lane that finishes first, and
fails cleanly, with the lane, part and log named and every process reaped, when a lane or its master dies; lanes leave
within 253 ms of losing their master. The script paths of `local` and `local_worker` reproduce their Phase 0 captures
byte for byte; nothing selects the resident path yet, which is Phase 2.

### Phase 2, 2026-12-14, dell: public selection and CPU refinement

**What was built.** `qsys_name=local_resident` selects the resident lanes; it adds no key. `qsys_env%new` takes the
queue the command line names (`qsys_request`, passed by the first client and by script generation when
`cline%defined('qsys_name')`): a resident request overrides the project's saved queue, an ordinary one opts a project
saved as resident out, the internal `qsys_name=` override stays highest, and otherwise the existing order holds (a
nonblank saved name, then the parameters' name, then `SIMPLE_QSYS`); the project's queue metadata stays. A resident name
in the parameters counts as named too (their default is `local`), so a nested step that inherits the command line
follows it. The suffix resolves to the local base, whose name the queue description then carries, so nested and
script-only steps write the local queue's scripts; any other base is refused before any worker (`resident lanes run on
the local queue only; qsys_name=...`); `script=yes` generates through the local base and starts no lane. Only the first
client starts lanes: distributed `refine3D` (and so every `solve3D` stage) starts `min(ncunits, nparts)` lanes at the
end of its initialisation, after the startup's nested steps, and stops and reaps them in `distr_cleanup`
(`qsys_env%kill`); `gen_scripts_and_schedule_jobs` sends a pass to the lanes when they run (after `qsys_cleanup`, as
before) and stops the run with the scheduler's failure. On Linux each lane starts under `taskset -c` on a block of
`nthr` CPUs of the master's allowed mask, the lowest CPU left to the master, blocks disjoint and in order; a layout that
does not fit with the master, or a machine without `taskset`, starts unmasked with a log line; macOS has no mask and
starts unmasked. A lane applies its thread count only where it differs from the job description's, so a part runs its
script's command byte for byte. After each part a lane gives the heap's free memory back to the system before its DONE
(`malloc_trim` under glibc), which DONE timestamps as the release. The sentinel is skipped in a process started as a
lane (its own `--resident` argument). The master's reconstruction threads, `solve3D`'s class-sampling threads and the
particle buffer budget of a project saved as resident follow the local base (`qsys_local_base`). Each resident pass
appends a bench record (`BENCH/QSYS_RESIDENT_BENCH.txt`): identity, program, lanes, parts, seed, load, start and master
wake, then per part its lane, pid, range, the times of JOB sent, handler entry, handler return, memory released and DONE
accepted on one monotonic clock, the lane's memory at entry and at DONE, and its command.

**Files (Phase 2).** Edited: `simple_qsys_env.f90` and its tester, `simple_qsys_ctrl.f90` and its tester,
`simple_qsys_funs.f90`, `simple_qsys_resident.f90` and its tester, `simple_qsys_resident_frame.f90`,
`simple_qsys_resident_lane.f90`, `src/defs/simple_defs_qsys.f90`, `src/fileio/simple_posix.c`, `simple_syslib.f90`,
`simple_refine3D_strategy.f90`, `simple_rec3D_exec.f90`, `simple_commanders_solve3D.f90`, `simple_matcher_ptcl_io.f90`,
`simple_exec_helpers.f90`, `simple_ui_params_common.f90`, `simple_commanders_test_highlevel_msworkflows.f90`, this note;
new: the review report. File-table rows changed before their files were edited (R3): `simple_matcher_ptcl_io.f90` added
(a project saved as resident budgets the parts' buffers as `local`); the qsys definitions widened to Phase 2 (the
queue-name suffix and the bench family are workflow constants, which belong there); `simple_posix.c`/`simple_syslib.f90`
widened to Phase 2 (the allowed CPU list was unallocated where there is no mask, and assigning an unallocated function
result is not conforming: it is now empty; the heap release the retained-memory check called for); the review report
added. Not edited: `simple_strategy3D_matcher.f90` and `simple_gpu_device.f90` (their per-job BENCH and cache accounting
gated by GPU use is Phase 3's; a CPU lane makes no MLX call, and this machine builds no MLX).

**Selection through the public entry** (each a real `simple_exec` run under the watcher, on the labels fixture): saved
`local`, named `local_resident`: two lanes, DONE completion, no script file (below); saved `local_resident`, inherited:
the same; saved `local_resident`, named `local`: six part scripts, records, statuses 0 and sentinels a pass, no lane;
saved `local_resident`, named `local_worker` (with the Phase 0 launch assist): two `simple_persistent_worker` processes
ran all six parts as scripts in their slots, no lane; named `slurm_resident`: refused with the message above, only
`simple_exec` ran, no script file; `script=yes` named over saved `local` and saved `local_resident`: one executable
outer script each, only `simple_exec` ran, the saved one equal to Phase 0's local script after the build path, the named
one differing only by `qsys_name=local_resident` on its command line; nested steps: in every resident labels run the
sigma2 bootstrap (`calc_pspec`) ran in the master before the lanes started, and in the resident bgal replay the twelve
`reconstruct3D` parts of its nested reconstructions ran as local scripts while the `refine3D` passes ran on lanes (each
stage its own two). The environment tester (`qsys environment`, 95 checks) covers every row in process, blank saved
names and the internal override; `qsys control` (84) pins a lane's command against the description.

**Byte identity at one thread** (`p2f_t1_res`, final build: the Phase 0 job, `qsys_name=local_resident` named over a
project saved as `local`, `nparts=6 ncunits=2 nthr=1`, `OMP_THREAD_LIMIT=1`, three iterations): against the Phase 0
control `t1_local_a`, 49 of the 50 scientific files agree byte for byte in every iteration window (115 products: both
half-maps of every state, filtered and not, the sigma2 store and the parts' records, the pose documents and readouts,
the state files, the FSCs); the project agrees in windows 0-2 and in the last differs only in the job record of the
command line, which names the queue: every segment printed at full single precision (6 010 lines), nothing else. The
parts' commands equal the control's scripts' but for that key. Each pass: six parts with ranges 1-500 ... 2501-3000,
each once; the same two lane pids all three iterations, each running three parts in a row; never more than two parts in
handlers at once; JOB sent < handler entry < return <= memory released < DONE accepted <= master wake for every part;
zero part scripts, job records, exit statuses and sentinels in the whole run while every pass closed all six pose
documents, readouts and sigma2 records; after each pass the master read the six pose documents once each, in part order;
each part's log holds its own output only (redirection restored between parts). Two earlier builds (`p2_t1_res`,
`p2_t1_res_final`) gave the same products; the inherited form (`p2_t1_res_inh`, two iterations) agrees in both windows,
its project differing only in the saved queue name.

**Zero-sampled range and continuous follow-up** (`p2_zc_local`, `p2_zc_res`: `update_frac=0.0047 pose_cont=yes`, one
iteration, one thread, `nparts=8`): the two runs agree in 41 of 42 scientific files (51 products), the project only in
its job record, so the sampled ids, update counts and halves are the same. The resident run had two passes at
`which_iter=1`, identities 1 and 2 (the discrete pass and the continuous follow-up); parts 2, 4 and 7 held no sampled
particle in either (their logs: "no particles of this partition selected for update") and still returned their documents
and sigma2 records, merged in part order. Why `nparts=8`: this fixture's keyed draws are nested (the 14-sample set holds
the 10-sample one), and at `nparts=6` every fraction that leaves a part empty (9-13 samples) leaves a state sampled in
one half only, where the master's PCG stops on both queues (`distributed PCG requires both halfsets`, with
`trail_rec=no` too); at 14 samples every state has both halves and eight parts leave three empty.

**Threads** (`p2_t8_res`: eight threads a part, the route's ten iterations, named): every truth gate passes with values
identical to `t8_local_a` (accuracy 0.995333, adjusted Rand index 0.988892, median rotation error 1.83941 deg, shift
0.0670775 px, largest population error 0.0047); 93 of 99 scientific files agree byte for byte, the others being five
part readouts (their threaded sums, as between the two local controls, which agree in 94) and the project's job record;
coverage, lanes (CPUs 1-8 and 9-16, the master's 0 outside both), merge order and zero script files as above.

**One lane against fresh processes** (`suite=labels_lane_reset` on the first pass of a one-thread local run copied when
its part 1 started, part scripts included): parts 1 and 2 each in a fresh process, then on one lane part 1 twice, 1 then
2, and 2 then 1, each scenario in a fresh copy with the part's products removed before every job: all six lane runs'
products (pose document, readout, six partial reconstructions, sigma2 record) equal the fresh process's byte for byte.

**Seeds.** Directly on fixture lanes (`forked_process suite=resident_lanes`, 120 checks): a JOB without a seed leaves
`SIMPLE_SEED` unset in the part, a 64-bit seed (4611686018427400000) reaches it unchanged, the next JOB without one
leaves it unset again, and every job starts from the lane's starting draw. On real runs (four threads, one iteration):
unset, the master drew 5210144484472220524 and every JOB carried it, as the project records; with
`SIMPLE_SEED=4611686018427400000` every JOB and the project carry that; `continue=yes` on the first run's project
without `SIMPLE_SEED`, every JOB carries the restored 5210144484472220524.

**Memory.** Retained memory, the fixed-shape job (part 1 of the frozen pass) at one thread, the rule fixed in code
before any measurement: the allowance is the spread of the fresh lanes' memory at DONE (three lanes), at least 4 MiB,
and a lane's memory at entry and at DONE after its first job may not grow by more. The first build failed it: fresh
lanes 60.1-60.4 MiB, so 4.0 MiB; one lane, five jobs, 60.4, 79.5, 82.1, 86.4, 89.0 MiB at DONE, 26.1 MiB of growth. The
same lanes under glibc settings that return freed memory (`MALLOC_MMAP_THRESHOLD_=131072 MALLOC_TRIM_THRESHOLD_=0
MALLOC_TOP_PAD_=0`, a diagnosis run only) held 54.7, 58.3, 58.2, 58.3, 58.3 MiB: the growth was freed memory the
allocator kept, not memory the parts kept. A lane now gives the heap's free memory back to the system after each part,
before its DONE (`malloc_trim` under glibc, 2.0 ms a part, timestamped in DONE as the release); on the final build the
same rule passes: fresh lanes 26.2-26.4 MiB at DONE, one lane 26.3, 26.6, 26.7, 26.9, 27.0 MiB, 0.6 MiB of growth.
Varying shapes: in the labels job (`p2f_t1_res`) a lane holds 25.8 MiB after its first part and 27.3 MiB after nine; in
the bgal replay, where the box changes between stages, a lane holds 26-35 MiB at DONE over each stage's 33-60 parts (the
build without the release: 172-414 MiB); a lane's peak is that of its largest part (largest 928 MiB, the script path's
part processes 897 MiB).

**Timestamps and the master's wait** (the bgal replay of Phase 0 on the final build: `solve3D` stages 1-3, 53 passes of
six parts, `ncunits=2 nthr=6 mlx=no`, fixed seed, the script path and the resident path alternating, twice each, each
run started at a one-minute load below 2). Whole run: local 247.3 and 247.2 s, resident 218.8 and 222.0 s (-10.9 %); the
master's waits summed over the passes 136.1 and 135.2 s against 109.9 and 111.6 s (-18.4 %), the pass span's median
2.20-2.23 against 1.95-1.96 s, an iteration's median 5.12/5.04 against 4.74/4.79 s. On one monotonic clock a resident
part's JOB arrives 0.1 ms after it is sent, its handler runs 0.51 s (median), the lane gives the freed memory back in
6-7 ms, its DONE arrives 0.1 ms later and the lane's next JOB leaves 0.2 ms after that; on the script path (the
watcher's timestamps) a part's process lived 0.87-0.89 s and a freed unit's next part was started 45-47 ms after its
sentinel. Two effects are in the gain: residency and placement (the script parts ran 20-23 % of their samples on the
performance cores 0-7, the lanes 58 %, the first lane's six CPUs all performance cores). Inside one outer mask of CPUs
0-11 for both paths, where two lanes of six and the master do not fit and the lanes start unmasked as the scripts do,
residency alone: 214.7 against 203.7 s (-5.1 %), waits 130.3 against 119.5 s, 0.20 s a pass. Both masked runs also show
the master's own steps faster on CPUs 0-11 than spread over all 24 (an iteration's median 3.78/3.48 s). Earlier build
without the release (two of each and an isolation pair): 247.1/248.5 against 220.4/219.9 s, the same picture.

**Gates and exit.** The script regression gates on the final build (`scratch/keep/p2f_gates_verdicts.txt`): 23, none
failed. `local` at one thread reproduces the Phase 0 control in all 119 products of 50 files, its part scripts byte for
byte, six scripts, records, statuses 0 and sentinels a pass, never more than two parts at once, no worker and no lane;
its injected failure names part 3, status 7 and its script before any merge; `local_worker` unassisted still starts no
worker (the base's defect, unchanged), assisted it reproduces its own control with every part in a worker slot, its
failure is file-backed, and the owner and client behave as in Phase 0; `script=yes` writes the base's outer scripts with
the base's modes and runs nothing else. `unit_parallel` (`qsys control` 84, `qsys environment` 95, `qsys resident` 57
checks), `unit_ipc` (`framed pipe` 40, `stream pipe` 61), every `forked_process` sub-suite (`resident lanes` 120), the
fast gate 15 of 15 on the Release tree and on the Debug tree rebuilt from the final source, `simple_check.py all`,
`simple_check.py --verbose test_registry` consistent, every touched Fortran file aligned, no compiler warning from the
new code.

**Evidence.** Under `/home/elmlundho/agent_runs/qsys_resident/scratch/keep/`: `controls/p2f_t1_res`, `p2_t1_res`,
`p2_t1_res_final`, `p2_t1_res_inh`, `p2_t8_res`, `p2_zc_local`, `p2_zc_res`, `p2_sel_resnamed_local`,
`p2_sel_resnamed_worker`, `p2_sel_slurm_res`, `p2_sy_named_res`, `p2_sy_saved_res`, `p2_freeze_local`, the `p2f_*` gate
captures (each with `run.txt`, logs, the scheduler's `BENCH`, `watch/events.tsv`, `watch/procs.json`, `analysis.txt` or
`resident_report.json`); `bgal/p2f_bgal_*`, `bgal/p2_bgal_*` and the two `*_compare.jsonl`; `seeds/`; the tools
(`resident_report.py`, `compare_projects.py`, `bgal_compare.py`, `make_freeze_tree.sh`, `seed_runs.sh`, `p2_memdiag.sh`,
`zs_trial.sh`, the chain scripts); logs in `scratch/logs/` (`p2f_lane_reset.log`, `p2_memdiag.log`, `p2_zs_trial*.log`,
`p2f_fast_gate.log`, `debug_p2f_fast_gate.log`, `p2_unit_*`, `p2_proc_*`).

**In short.** Named on the command line or saved in the project, `local_resident` runs a distributed `refine3D`'s parts,
and every `solve3D` stage's, on resident lanes: at one thread its products are the script path's byte for byte, at eight
threads its truth gates have the same values, nested steps keep their scripts, and no part writes a script, record,
status or sentinel. On this machine the bgal replay is 11 % shorter; with both paths confined to the same CPUs,
residency alone makes it 5 % shorter, the rest is the lanes' placement on cores of their own; and a lane hands its
parts' freed memory back so that it stays near 30 MiB between parts. Open: the Mac's process cases and guarded places,
and the GPU lanes of Phase 3.

**Places for the Mac check** (new in Phase 2): `allowed_cpus` returns an empty list there, so lanes start unmasked
without looking for `taskset`; `simple_release_free_heap` (`simple_posix.c`) calls `malloc_trim` only under glibc and
does nothing elsewhere, so on macOS a lane keeps what its allocator keeps (the retained-memory check there is open).

**Decisions taken under delegation.** (1) The explicit selection is the queue the command line names, carried as
`qsys_request` by the first client and by script generation; a resident name in the parameters counts as named, since
their default is `local`, so nested steps that inherit the command line resolve to the local base even over a saved
non-local queue. (2) The resolved description carries `local`, so nested and script-only steps write the local queue's
scripts. (3) Only the first client starts lanes, after its startup's nested steps. (4) The sentinel exemption's scope is
the lane process (its own `--resident` argument, which only the pool passes), not a flag around each JOB: no module
state is allowed, a lane runs nothing outside its JOBs, and no part's command line reaches a process's arguments. (5)
Core lists: the lowest allowed CPU is the master's; blocks of `nthr` in order; unmasked with a log line when the layout
and the master do not fit (2 x 12 threads on this machine's 24 CPUs is unmasked) or without `taskset`. (6) A lane
applies its thread count only where it differs from the description's, keeping the script's bytes. (7) The pass record
is a bench report (`QSYS_RESIDENT` family, under `L_BENCH_GLOB` as every bench report). (8) The project records the
queue a run was named, so it is compared segment by segment (`compare_projects.py`), every other product byte for byte.
(9) The zero-sampled range is shown at `nparts=8` (above). (10) Process identity and placement come from an external
watcher (CPU mask, per-thread CPU, peak memory per process; the master's reads of the part documents give the merge
order); the scheduler's record gives the timestamps. (11) A CPU lane's release before DONE is the C library's free heap,
the counterpart of the GPU cache release Phase 3 adds: the retained-memory check failed without it and the diagnosis
showed allocator retention.

**Deviations.** The sentinel exemption is scoped to the lane process, not to each accepted JOB (decision 4). The mixed
plan's refusal of a planned layout under an inherited `OMP_PROC_BIND`/`OMP_PLACES` without `taskset` is not applied:
this run forbids SIMPLE reading environment variables for this; the log line says that an inherited binding then places
every lane over the whole node. The zero-sampled range runs at `nparts=8`, not 6. The stack prefetcher thread sets its
own affinity to every online CPU (existing code: it frees the producer from a bound OpenMP master), so that one I/O
thread of a lane runs outside the lane's mask; the compute threads stay inside.

**Review.** An independent review of the Phase 2 diff found nothing serious on the first client's path; applied: the CPU
list above, a getter with no caller removed, the lane module imported in the one procedure of `simple_qsys_funs` that
needs it, the pass record under `L_BENCH_GLOB`, two environment-tester rows that passed without the request now depend
on it, the lane suite deletes a part's products before each job and judges memory only when every job ran. Left as
notes: `solve3D_addon`'s residual sigma pass builds its own command line without `qsys_name` (`prep_final_rec_cline`),
so a named queue does not reach it; `flex_tree` stages always send `qsys_name=` and, with `flex_pca`, compare it to
`local`; a named non-resident queue over a saved resident project leaves nested steps on the local base; `exec_refine3D`
validates some keys after the strategy started its lanes (they leave by the watchdog); OpenMP worker threads keep their
random state from one part to the next (threaded runs only).
