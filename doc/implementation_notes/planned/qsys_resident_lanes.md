# Resident CPU and GPU worker lanes in local qsys

Planned, 2026-12-14 (revised the same day after review and the maintainer's rulings). Base `ca48b078f`. Replaces
[coarray_spmd_execution.md](../rejected/coarray_spmd_execution.md), rejected for now, for local runs (decision 6). First client: distributed
`refine3D`, including its runs as `solve3D` stages. Depends on: the [resources plan](resources_subsystem.md) and the
[mixed-lane plan](mixed_cpu_gpu_parts.md)'s lane table (validated: no), for Phase 4 only.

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
the same interface. [Core placement](mixed_cpu_gpu_parts.md) · [Poll binding](../../../src/utils/comm/simple_ipc_tcp_socket_helpers.f90)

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

On the M2 run the prepared [beta-galactosidase dense replay](mixed_cpu_gpu_parts/m2_development_metal.md)
twice with `nparts=6 ncunits=2 mlx=yes`. Record machine, SIMPLE and MLX revisions, per-iteration and
whole-run walls, master waits and worker lifetimes in Progress.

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
   Run these process cases on Linux and macOS.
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

| File or owner | Change | Phases |
| --- | --- | --- |
| `src/utils/comm/simple_framed_pipe.f90`, its tester, `src/main/stream/shared/simple_stream_pipe.f90` and its tester | Shared framing and resident error states. Preserve the stream adapter and its bad-frame recovery tests. Use the existing arbitrary-descriptor poll binding. | 1 |
| `src/fileio/simple_posix.c`, `simple_syslib.f90`, `posix_stubs_win32.c` as needed | Spawn, descriptor ownership, local signal handling, in-flight parent-loss watchdog, termination/reaping, allowed Linux CPU mask and platform guards | 1 |
| `src/defs/simple_defs_qsys.f90` (new) | Resident frame limit and proposed lifecycle timing constants | 1 |
| `src/utils/qsys/simple_qsys_resident.f90`, `simple_qsys_resident_tester.f90` (new) | Pool lifecycle, assignment results, platform fixture and failure supervision | 1, 2 |
| `src/utils/qsys/simple_qsys_env.f90` and its tester | Backend resolution, saved/explicit names and overrides, pool ownership, script generation and cleanup | 1, 2 |
| `src/utils/qsys/simple_qsys_ctrl.f90` and its tester | Reuse part descriptions, refill on DONE, pass validation, timing and balance records, direct and TCP script regression fixtures | 0–2 |
| `src/utils/qsys/simple_qsys_funs.f90` | Scope sentinel exemption to the worker's active pipe assignment | 2 |
| `production/simple_private_exec.f90`, `simple_private_exec_driver.f90` | Resident entry, frame and parser bounds, private execution, reset and per-part diagnostics | 1, 2 |
| `src/main/exec/simple_exec_helpers.f90`, `src/main/ui/simple_ui_params_common.f90` | Carry explicit selection at script generation and list the new queue choice | 2 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90`, `simple_rec3D_exec.f90`, `src/main/commanders/simple/simple_commanders_solve3D.f90` | Pass the resolved execution setting across refinement and nested steps, preserve local master team sizing, start and stop the pool | 2, 4 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90`, `src/main/mlx/simple_gpu_device.f90` | Per-job BENCH and cache accounting gated by actual GPU use | 2, 3 |
| `src/main/commanders/test/simple_commanders_test_class.f90`, `src/main/ui/simple_test/simple_test_ui_class.f90` | Register cases in existing suites and platform entry and list sub-suites | 1 |
| `src/main/commanders/test/simple_commanders_test_highlevel_msworkflows.f90` | Prepared labels fixture, public-entry control and resident run, pass snapshots | 0, 2 |
| `doc/policies/mlx_backend_policy.md`, `doc/policies/resources_policy.md` | Qualified device and planner behavior | 4 |
| This note | Results, comparison evidence and outstanding platform runs | All |

## Progress

Pre-implementation checks on macOS using the existing build reporting `ca48b078` passed
`qsys_environment` (43/43), `qsys_control` (60/60) and `stream_pipe` (61/61).
The paired script executions, six-part resident fixture and Linux/macOS shutdown cases above are
planned gates. Record the base captures and subsequent results here, one entry per phase.
