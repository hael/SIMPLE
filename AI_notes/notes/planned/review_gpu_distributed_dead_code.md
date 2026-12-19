# Review of the GPU route, the distributed execution model and dead code (2026-12-18)

A read-only review of master at `fedd07571` (after the pull of the memory-rule commits `bb5fef9c3` and `4eb325dff`)
together with the unmerged Phase 5 of `gpu_particle_flow`, before the nightly tests and the start of
[the master GPU flow run](master_gpu_flow.md). Three reviewing agents read the code; the findings marked *verified* were
checked in the source by the session that wrote this note, the others are the reviewers' reading. The maintainer
ruled "fix and delete" the same day; what was done is marked *done* and section 6 records the change and its tests.

## 1. Phase 5's memory count, refitted (done)

Master had moved the matching device's sizes into the port (`src/main/pftc/simple_pftc_device.f90`), one formula
for the device and the resource plan. Phase 5's count went there:

- `pftc_match_alive_chunk_bytes`: a centred tile's chunk holds the centring lattice's arrays beside the centred
  lattice's, every other tile's its own lattice's alone. Phase 5 had added the centring chunk to the largest
  lattice's, one centring chunk a chunk in flight too many where the disk's is the largest (*verified*: only
  `PFTC_MAP_CENTRED` tiles name a centring lattice, `simple_eul_prob_fill_flow.f90`, and the centred lattice is the
  window's, `match_shift_lattices`).
- `pftc_match_flight_bytes(rows, chunk, nflight, held)`: a held batch counts once and once more for each of the
  `PFTC_MATCH_NROWS` (2) tiles whose rows are alive; the match lowers its chunks in flight by it.
- `gpu_budget%resident_top_bytes`: the most held resident at once; the pass's record sets its peak against it.
- The wait between chunks where only one fits (`mlx_synchronize` after `collect`).

Tests: `polar match` `test_work_bytes` (planted chunk sizes, the lattices of a pass, the held batch), shown to fail
3 of 3 with the old rule planted; `GPU traffic` asserts the most resident. Mac (Release, MLX): `unit_pftc_align2D3D`
9,997 of 9,997, `unit_parallel` 770, `gpu_route mlx=yes` 2,159, `lib_polar_matching mlx=yes` 1,745.

*Done* (section 6): the planner charges the held batch per particle, and the load refuses a pass whose largest held
batch leaves no room for one chunk.

## 2. The GPU route

1. *Done.* A planned GPU part under `mlx=yes` built its standalone flow's route as `auto`
   (`simple_matcher_gpu_ptcls.f90` `new_alone`), so it fell back silently where the key requires the GPU
   (*verified*). It now takes the key as the matcher pass does; a CPU lane's part takes `no`.
2. *Done.* Two formulas for the bytes a device holds resident: the match device computes its own inline in `load`, the
   planner charges twice the host bank (`polarft_refs_bytes`). The PCG device the same (`rec_device_factory` inline,
   `simple_refine3D_demand.f90` from the same constants). Proposed: size functions beside the allocations
   (`pftc_match_resident_bytes(setup)`, `rec_device_resident_bytes`), called by the device and the plan.
3. *Done* (one routine, `gpu_part_device`, charges the plan and the record). A part's RESOURCES record sets the work share (`gpu_pass%budget%work_bytes()`, `simple_strategy3D_matcher.f90`)
   beside its measurement, the planner charges `match_work_bytes`: the record and the plan disagree.
4. *Done* (`open_gpu_route`, `gpu_share_count`). Route, look and budget are made in four places with different rules: the matcher pass (device shared by
   `min(nparts, ncunits)`), `new_alone` (`max(1, nparts)`, no `ncunits`), the model's route in
   `simple_refine3D_strategy.f90` (no traffic, no budget), `rec_device_factory` (a budget of one part). The
   master flow's decision 4 would add a fifth. Proposed: one owner in `src/main/mlx` beside `compute_route`.
5. *Done* (`simple_gpu_kernel_text.f90`). Three styles of kernel prefix (the match device's `HDR`, `GPU_KERNEL_PLAIN`, the view and projector devices'
   `METAL_PREFIX`/`CUDA_PREFIX`). Settle one before the master flow adds kernels.
6. *Done.* Policy text left from the removed tile route in `mlx_backend_policy.md` sections 3 and 8 ("the least chunk of
   the joint in-plane screen", `test_tile_fill_nested`, which no longer exists); `mlx_seam.py` exempts
   `src/main/opt/simple_pcg_workspace.f90` besides the holder, which no document states.
7. Open, listed as a known limit in the backend policy. Every device saves and restores MLX's default device; the kill order is not the reverse of the making order.
   Harmless while the default is the GPU.

## 3. The distributed execution model

1. *Done* (`parts_mlx_key`). *One route per run is not enforced* (*verified*). Under `mlx=auto` every part receives `auto`
   (`simple_refine3D_strategy.f90` changes `mlx` only for a CPU plan) and decides alone; one part whose device
   refuses runs on the CPU beside GPU parts. Proposed: the master decides once (the plan, or one look of its own when
   `nparts` is given), parts receive only `yes` or `no` and fail rather than fall back; under `auto` the master
   reruns the pass on the CPU or stops. The lane kinds left from the rejected mixed lanes then go (section 4).
2. *Done.* *A refused persistent-worker task hangs the master* (*verified*): `dispatch_task_to_persistent_worker`
   (`simple_qsys_ctrl.f90`) only logs a task the queue drops, or one it ignores with no server; the task writes no job
   record, `query_job` answers `JOB_UNKNOWN`, and the master waits for ever.
3. *Done* (three planted checks). Three completion rules: scripts are done on `JOB_FINISHED` (a part that exits 0 without it is neither done nor
   failed: the master loops), lanes on the return of `run_private_exec_line` whether or not the part declared
   itself finished, workers as above. Proposed: done if and only if the part declared itself finished; an exit 0
   without it, a DONE frame without it and a refused enqueue are failures; a test plants each.
4. Open. Any failed part stops the run; nothing retries a part or resumes an iteration; lanes are restarted for every
   refine3D run, so for every solve3D stage.
5. Open. Layout independence: the `prob*` draws are keyed, the classic modes' are not; no registered entry compares
   `nparts=a` with `nparts=b`. Proposed: a layout-identity entry (`refine=prob`, one thread, two parts against three).
6. *Done* (`simple_master_layout.f90`; the maintainer accepted that the master takes every core under `ncpus`). The master's threads and memory have five owners (`set_master_num_threads`, `rec3D_master_nthr`, an inline copy in
   `simple_commanders_solve3D.f90`, `ptcl_buffer_budget`, the plan's `master_threads`), three of them branching on
   the queue's name. The GPU master's device demand charges only the PCG device.
7. No new breach of the one-owner rule was found.

## 4. Dead code and leftovers

Proof by `scripts/probe_entity_users.py` on a copy of HEAD (three rounds, about 260 entities; every production file
compiled, the remaining errors were in testers); the table of results was not kept. A deletion is probed again
before it is made.

From earlier attempts, no user:
- `simple_testfuns` (861 lines) and nine commander types nobody instantiates (about 440 lines): dead by the three
  signs of [the November inventory](../completed/dead_code_inventory_2026-11-02.md), section 9, still present.
- SLURM array jobs: `L_USE_SLURM_ARR` is a `.false.` parameter and the only value its 20 callers pass (*verified*);
  `generate_array_script`, `schedule_array_jobs`, the back ends' `write_array_instr` and the `array` argument.
- The per-lane kinds of the rejected mixed lanes: `qsys_lanes` labels, `qsys_resident` slot kinds and
  `get_lane_route`, `allocation_record%lane_kind`, `resource_plan%lane_on_gpu` and the charged CPU/GPU split, the
  "lanes of more than one kind" log line (reachable but redundant; goes with section 3 item 1).
- 32 UI parameter objects no program uses (`simple_ui_params_common.f90`, which also lacks its `public`/`private`
  block) and 22 parameter keys nothing reads.
- `simple_stream_communicator` (461 lines): its last user went in the stream refactor of 2026-10-05;
  `docs/guides/gui_onboarding.md` still says stream stages use it.
- The coarray back end (about 450 lines, a second library build, a CI job, `qsys_name=coarray` in the UI): its SPMD
  design is [rejected](../rejected/coarray_spmd_execution.md) and resident lanes are the local route.

*Done*, all of the above (the maintainer: "Co-arrays can be deleted. I want nothing left of them"), and of what
follows all but the `refine_shift` chain, which the maintainer keeps for the motion-polishing code
([lm_optimizer](lm_optimizer.md), decision 10). General-class API without callers, which the November ruling
left to the owner: 26 image bindings (about 940
lines), 11 `oris` procedures, 7 `sp_project` procedures, about 20 utilities (about 1,000 lines), the polar
calculator's 10 unused and 10 test-only bindings, the timer's profile API.

The probe misses types declared `type name` without `::` (`sp_project`, `qsys_ctrl`, ...): the reviewer's patched
copy makes the `::` optional; it needs a planted check before it goes into `scripts/`. *Done*, with
`scripts/tests/test_probe_entity_users.py` in the static gate.

## 5. Order before the master-flow run

Items 1-5 are done (section 6), in the working tree, not committed.

1. Commit Phase 5's refit and the route fix (section 1, section 2 item 1).
2. One route per run decided by the master (section 3 item 1), with the lane kinds removed.
3. One completion rule and a failing refused enqueue (section 3 items 2-3).
4. Size functions for the resident bytes and one route/budget owner (section 2 items 2-4); one kernel prefix.
5. The deletions the maintainer approves (section 4).
6. *Done* (2026-12-19, in the working tree for the maintainer's review). The master-flow plan corrected: its PfCRT
   shares predate `4eb325dff` (NU candidates 3.63 to 0.11 s, assembly 9.84 to 4.79 s an iteration at 24 threads), its
   section 4 and decision 4 are partly out of date, and its contract names one seam exception where there are two.
   The revision also rescoped it from the M5's measurements at `2eeb9713e` and applied the rulings of 2026-12-17 (its
   section 1 and decisions 3 to 6, 18 to 20).

## 6. The change (2026-12-18, working tree on `a8b242ed4`)

Three agents worked in copies of the tree, one area each; their patches were merged three-way (two conflicts: the
planner's GPU part terms, the `qsys_name` comment) with the two fixes below. 209 files, 2,739 lines added and 9,198
removed; four new files (`simple_master_layout.f90`, `simple_gpu_open.f90`, `simple_gpu_kernel_text.f90`,
`scripts/tests/test_probe_entity_users.py`).

- Distributed model: coarrays (code, tests, `compile_coarrays.sh`, the CMake option, the CI job, the policy) and SLURM
  array jobs removed; one lane kind (the allocation record's `l_gpu`); one completion rule: a script that exits 0
  without its finish sentinel, a lane part that returns undeclared (`RESIDENT_JOB_UNDECLARED`) and a refused worker
  task (`JOB_REFUSED_EXIT_CODE`) fail the pass; the master's threads and particle buffer in `simple_master_layout.f90`
  (every core under `ncpus`, no longer `min(20, ...)` or `SLURM_CPUS_PER_TASK`; the reconstruction phase's 32 cap
  kept).
- GPU route: `parts_mlx_key` gives the parts `yes` or `no`; `open_gpu_route` makes route, look and budget for the
  matcher pass, `new_alone`, the model projector and `rec3D_master_exec`; size functions for the match device's
  resident bytes, the PCG device and the held batch (the load refuses a pass whose held batch leaves no chunk);
  one kernel text; dead and test-only bindings removed.
- Dead code: section 4 but `refine_shift`; the HHCNN bench and test-only cartft and lattice references moved into
  their testers; the probe fix.
- The final reconstruction's layout (the maintainer's run on the 47.8 GiB Blackwell card failed: 22 resident lanes of
  5 threads, each part's insertion refused, "the lattice does not fit the device's work share"). `solve3D` planned its
  children from cores alone, and the planner's insertion estimate (0.77 GB at box 240) was not the device's count of
  its blocks (about 1.2 GB). Now the device and the plan use one count (`rec_insert_blocks`,
  `rec_insert_lattice_bytes`), and `plan_children` charges each child part a reconstruction at the particles' box
  and the master the native final's assembly: 14 lanes of 8 threads on the described workstation. The plan tester
  checks the count voxel by voxel and that a planned part's work share holds the insertion; with both old rules
  planted it gives 22 lanes of 5 and fails 3 checks.
- RELION import (the maintainer's ruling on a finding of the dead-code agent): `rlnMicrographPixelSize` maps to `smpd`;
  where a file has both pixel sizes, the column listed first (`rlnImagePixelSize`, the one an export writes) is taken.
  The micrograph import test covers each column and both; each old rule planted fails 3 checks.

Tests on the merged copy (Mac, Release, MLX): build without new warnings, fast gate 15 of 15, `unit_project` 3,328,
`unit_parallel` 711, `unit_pftc_align2D3D` 9,997, `unit_reconstruction` 3,556, `gpu_route mlx=yes` 2,165, static
gate (ledger 1,062 to 1,035). Each agent also ran its own area's suites (`forked_process` 165, a distributed
`multistate_assignment` at `nparts=2`, a distributed refine3D under `mlx=auto` and `mlx=yes`, `lib_single`,
`lib_heterogeneity`, `lib_cart_align3D`, `pose_student_bench`). The Linux gate on dell2 and the run of the checkout's
own build are recorded below when they end.

Still open: section 2 item 7 (the master GPU flow plan's pass takes it), section 3 items 4-5; the flex tree and
`flex_pca` still branch on the queue's name; the refine3D master's general team with `nparts` given is still
`params%nthr`; the server-side refusal suite (`unit_ipc`) does not run on the Mac.
