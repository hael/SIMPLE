# Mixed CPU and GPU lanes in distributed SIMPLE

Review draft, 2026-12-13. No frozen base (ruled 2026-12-13: "We cannot freeze. The code is changing too much for
that"): measurements are taken in blocks, one build for the control and the candidate with its SIMPLE and
mlx-fortran commits recorded, and a number judges only runs of its own block ([resources plan](resources_subsystem.md),
decision 14). The figures of section 1 come from earlier builds and motivate; none is a criterion. The maintainer
proposed decision 2, ruled on 3–7, 11, 15 and the defaults,
and set the planner's scope and request in 14. On review the same day the maintainer ruled the raw-file K sweep
(8), the export gate as the adoption set (section 6), the refusal's scope (15) and the lanes' core sets (16).
Decision 8 follows from 6. The experiments and adoption criteria below are proposals. On architecture (section 2,
*Ownership*) the maintainer ruled the part count fixed per run (13), one resources subsystem for every resource
decision, the lane table in `qsys`, the refusal in the commanders, and the backend check.
Depends on: the [resources subsystem](resources_subsystem.md) (validated: no), whose plan this note's lanes, caps and
memory checks consume; and `rec_resident` merged (the plane hand-off edits its files). Order (revised on review):
the resources plan's Phase 0 (the measurement system) first; then Phases 0 and 2 here in one block with the
resources plan's Phase 1 (its team sizes come from Phase 2); then the resources plan's Phases 2–6; then Phases 1
and 3–7 here.
The dense tile pipeline (`287e7e096`) has M5 real-data and CUDA synthetic results. SIMPLE already uses the
`ncunits` slot loop. Phase 0 checks over-split `refine3D`. The Dell plane prototype was measured at an earlier base.
Its patch is `~/agent_runs/rec_resident/scratch/keep/phase5/master_accumulation.patch` on that machine.

Terms. A *lane* is a worker process slot of one kind, GPU or CPU, with its threads and its memory. A *part* is a
contiguous range of project rows that one process in one lane matches in one iteration. The *fill* is a part's dense
table: the rows, the joint in-plane screen and the shift searches. The *planes* are the Fourier planes of a part's
reconstruction observations, what the reconstruction's accumulation consumes.

## 1. Why

On the M5 Ultra (30 cores of two kinds, 10 and 20; 96 GB of unified memory) the GPU route takes 19 % off the dense
iterations' wall on beta-galactosidase (bgal) and 30 % on streptavidin (strep), with 3 parts of 10 threads, every
part on the GPU route ([MLX policy](../../policies/mlx_backend_policy.md), section 7). The question is whether a
node finishes the same iteration sooner when some of its cores run whole parts on the CPU route beside the GPU
lanes. On the Blackwell workstation it is also a question of memory: before the device budget existed, its card
(47.8 GiB) held two or three parts in mlx-fortran's toy, and the host's searches ran on 16 or 24 of its 96 cores
([MLX plan](mlx_backend_polar_matching.md), decision 29).

Across dense iterations, the slowest part's fill took 36 s on the GPU route and 66 s on the CPU route for bgal,
and 173 s and 292 s for strep. About 6.9 s and 45.8 s of device calls, respectively, fell outside the searches.
These are elapsed times for ten-thread teams. A single host thread must both drive the GPU and run shift searches.
Measure that lane alone and alongside CPU workers. Small CPU teams are also worth measuring given the M5's poor
scaling beyond four threads in one PCG accumulation loop. [PCG decision log](../completed/pcg_decision_log.md)

XEMA assigns the next part to the next free slot (`~/src/X/src/execution/qsys/xema_qsys_ctrl.f90`).
SIMPLE's `qsys_ctrl` already supports `ncunits` concurrent slots for `nparts` parts. By default the counts are equal.
Using more parts gives faster lanes another range to claim while slower lanes finish theirs.

What grows with the part count is the reconstruction hand-off. Each part sets up and writes raw accumulators sized by
the box, not by the part: one set per part, state and half, 111 MB a half at bgal's `box_crop` of 162. On the Dell
(bgal, 3 parts of 6 threads, the 27 late iterations of a run, medians) the slowest part spent 2.67 s on accumulator
set-up and 2.41 s on the raw write against 24.10 s of accumulation, and the master read 14.9 GB and summed it in
2.16 s of an 87.3 s assembly ([resident volume assembly](../../refactoring_notes/planned/resident_volume_assembly.md),
Phase 5). The solves do not depend on the part count; the set-up and write are paid again for every part a lane
runs, and the bytes scale with parts × states × box³. The planes scale with particles × box² instead: 213 kB a
particle at `box_crop` 162, so a part of fewer than about 1,000 particles a state hands over fewer bytes as planes
(at `box_crop` 256 about 1,650, scaling the measured sizes). Balancing makes parts that small.

## 2. Contract

- Request the planner with `nparts=0`. Optional `ncpus` and `ngpus` cap the whole run. SIMPLE chooses the lanes,
  threads per part (`nthr`) and batch each iteration, and the part count once per run.
- During the trial, omitting `nparts` or supplying a positive count selects the base behavior, including legacy
  budgets, batch sizing and raw handoff. Phase 0 identifies deterministic outputs for bytewise comparison.
- For the same sample, reference bank and ranges, each mixed particle row must match its actual route's control.
  The ranges cover every project row once, including inactive rows. Every sampled particle enters its own half.
  A range with no sampled particles publishes the existing empty-part outputs for the chosen handoff.
- The master merges orientations, readouts and sigma2 records in part order. Assembly must reproduce identical
  half-maps from identical planes, committed poses, reconstruction settings and part order. In a live run, timing
  can change a part's route and hence its poses. Check live coverage, route-specific rows on replays and map quality.
- During post-merge assembly the master can use the full CPU allocation and the permitted GPU for PCG. Its
  reprojection and reconstruction routes follow the run's GPU cap. [MLX reconstruction policy](../../policies/mlx_reconstruction_policy.md)
- A GPU lane is planned only after the master's look at the node found a usable GPU. A GPU lane's part runs
  `mlx=auto`: a device refused at its load falls back to the CPU route with the library's message in its log and
  BENCH record, within the lane's host share, which covers the CPU route at its threads. A CPU lane's part runs
  `mlx=no` and never looks at the GPU; at `ngpus=0` nobody does, not even the master's survey (resources plan,
  decisions 3 and 18). SIMPLE sets no environment variable for a lane.

### Ownership (ruled 2026-12-13)

The flow stays `ui -> exec -> commander -> strategy -> domain`; this plan adds no rule about resources of its own.

- **Resources.** Every decision about cores, memory and devices belongs to one subsystem in `src/main/resources/`
  (ruled 2026-12-13), planned in [resources_subsystem.md](resources_subsystem.md) for `refine3D` and `solve3D` first
  (ruled: other areas follow once these work): what the node has, the caps, the per-iteration memory estimates and
  the plan made from them. That plan delivers the survey, the caps and the refusal (decision 15 here), the budgets
  (4), one lane kind at a time (6 for one kind), the parts per run (13), the master's threads, the core sets (16),
  the lane table and the `RESOURCES` records. This plan adds, on top: the second lane kind and the controller's
  choice by kind (3), the GPU batch (5), the plane hand-off (12) and the two-kind rule of the plan (6, 8).
- **Lane table.** Plain data in `src/utils/qsys`: each lane's kind, threads and cores, and each kind's job-description
  values (`nthr`, `mlx`). `qsys_ctrl` writes a part's script when it submits the part to a free lane, from that lane's
  values, and starts it under the lane's cores; it knows nothing of GPUs, matchers or memory.
- **Route.** `compute_route` stays the only owner of a step's CPU or GPU route. The master writes `mlx=auto` (a GPU
  lane) or `mlx=no` (a CPU lane) into each part's job description, never `mlx=yes`, under which a refused device
  stops the part; `ngpus` is the master's input to the route. `gpu_budget` divides the card by the GPU lanes
  admitted this iteration, which the part reads from its allocation record (resources plan, decision 17).
- **Refusal.** In the `refine3D` and `solve3D` commanders' command-line normalization, before `params%new`, and only
  on the master (no `part` key): workers receive `nthr` and `mlx` in their job description and keep accepting them.
- **Planes.** The plane file belongs to `volume`; the master's accumulation is a strategy routine in
  `simple_rec3D_exec.f90` on the master's `(params, build)`. Phase 4 starts after `rec_resident` is merged, on its
  code.
- **Backend.** `qsys_env` refuses `nparts=0` on any backend but the local one, with a message.

## 3. Decisions and rulings

1. **Scope** (proposed). One node with one GPU, the local backend, distributed `refine3D` and the `refine3D` runs of
   `solve3D`. Every pass with a GPU form takes its lane's route; the dense pass is what is measured.
2. **Balance by over-splitting, no rates** (the maintainer's proposal, 2026-12-13). `ncunits` lanes run at once and the
   controller starts the next unstarted part in the next free lane. `nparts = K × ncunits`, K = 1, 2 or 3 measured
   here. No calibration iteration, no weights.
3. **No layout keys; SIMPLE plans the lanes** (ruled 2026-12-13: "new keys are fine (I would call it nthr_per_gpu)
   but this should really be dealt with internally", then: "the only thing a user should be able to control is a cap
   on the number of CPU threads used and a cap on the number of GPUs used (in case the machine has several), but even
   these ought to be optional"). The planner (decision 14) chooses the lanes of each kind and their threads. The master
   gives the controller a lane table holding each kind's route and threads; the controller writes a part's script
   when it submits the part, with the free lane's values in the job description, as the per-part arguments of
   today; at the start the GPU lanes fill first. Before Phase 6, construct experimental layouts internally in a
   scratch build. Normal invocations use the
   legacy path.
4. **Budgets count the processes that run at once** (ruled 2026-12-13: "yes, correct. The CPU worker lanes and GPU
   worker lanes should be set up based on memory considerations and then it's a matter of keeping them as busy as
   possible throughout an iteration"). Only a planned layout uses concurrent lane counts. For G active GPU lanes
   on a card, each gets device memory / G less 4 GiB. The particle buffer's formula on the planned path is the
   resources plan's (its decision 13: the lane's host share less its other terms, read from the part's allocation
   record); the legacy path keeps today's. The 4 GiB reserve covers the CUDA toy's measured 0.5–3.7 GB headroom
   and awaits measurement on Metal. The 1 GiB tile cap requires a share of at least 2 GiB. Actual lane admission
   also requires decision 14's memory checks.
5. **The GPU route's batch does not follow the thread count** (ruled 2026-12-13: "500 or whatever number is
   suitable"). On a planned GPU route, start at 500 sampled particles, subject to memory. The CPU route and legacy
   layouts keep `50 × nthr` (`BATCHTHRSZ`).
6. **Memory dictates the lanes** (ruled 2026-12-13: "Small teams make more sense in the CPU world because OpenMP
   scales poorly with the number of threads. Memory should dictate."). The GPU lanes are as many as the card holds at
   its tile cap (decision 4), but no more than the GPU's saturation point needs (Phase 2: the host threads past which
   GPU-only layouts stop gaining by more than twice Phase 0's repeat spread), at the measured threads per GPU lane.
   The remaining cores take CPU lanes of a small team, as many as the node's memory holds.
7. **Team sizes** (ruled sweep, with a proposed one-thread control). On M5, time homogeneous 3 × 10, 6 × 5 and
   10 × 3 layouts on each route. Sweep the best GPU team size over one third, two thirds and all available cores.
   Also time one GPU lane with one host thread alone. Keep its batch policy when adding CPU lanes in decision 8.
8. **Mixed layouts** (follows decision 6). Test both the single-thread GPU lane and the memory/saturation-limited
   GPU layout, filling each remaining CPU budget with the best small CPU team. Test K = 1, 2 and 3 with planes where
   eligible, and K = 1, 2 and 3 with raw accumulators on the ineligible stages (`topk > 1`: `solve3D`'s early
   stages), where each part's set-up and write grow with parts × states × box³ (ruled 2026-12-13: "ok"). Record
   each stage's actual handoff. Earlier bgal runs used raw in
   stages 1–5 and planes in 6–8. For the winning mix, run a homogeneous control at identical part count, ranges,
   handoff, master routes and resource caps to isolate the scheduling gain.
9. **Screen for whole runs** (proposed). Against the fastest homogeneous dense layout under the same caps, require a
   median paired dense-iteration wall saving over three alternating repeats greater than twice Phase 0's relative
   spread. Use relative savings and keep peak node memory below 90 % of physical RAM.
10. **Whole-run verdict** (proposed). Compare complete `solve3D` walls and final FSC 0.143, paired by seed and caps.
    Choose the fastest eligible homogeneous layout by end-to-end pilot timing. Seeds 1–4 on bgal and strep screen
    candidates. Fix the layout, confirmation seeds and sample size before collecting independent pairs, all in one
    block.
    Set the allowable paired FSC loss in shells from homogeneous repeat variability before testing.
    Promote on a machine only if the lower one-sided 95 % confidence bound for median paired wall saving exceeds
    zero on each set, median paired FSC loss stays within that margin, and all final resolutions meet section 6's
    bounds. Apply both gates to the export gate too (section 6). Keep `nparts=0` opt-in pending a pass on all three.
    Report iteration counts and peak memory alongside each pair.
11. **Records, not replay** (ruled 2026-12-13: "ok"). In a mixed run the route a part takes depends on timing. Each
    part's BENCH record names its lane kind beside its route and threads. The controller logs a balance line each
    time it schedules: the parts' walls (least, mean, most), the lanes' busy fraction and the lanes' idle seconds
    after their last part (the tail). No replay key.
12. **Plane handoff** (proposed). On an eligible local iteration (`topk=1` or `cont_view`, with neither insertion
    extras nor a state weight set), each part publishes its Fourier planes and particle IDs. After merging the
    committed poses, the master runs `accumulate_rec_state_half` in part order, one state half at a time. Other
    iterations use raw files. The Dell prototype saved 1.08 s per iteration on the slowest part and added 0.99 s
    on the master at three parts. Measure serial assembly first. If accumulation exceeds 10 % of an eligible
    iteration's wall, test overlap on reserved master threads. Accept a part only once its planes and committed
    pose document are both published for the same iteration, pass and part, and the IDs and halves agree. Use
    the final matching pass's poses in part order.
    Overlap must reproduce serial post-merge half-maps byte for byte on the same saved inputs.
13. **Parts per run, lanes per iteration** (ruled 2026-12-13: the per-iteration part count dropped; "memory
    requirements will change as the iterations progress"). The part count, filename width and ranges are fixed for
    one `refine3D` run; each `solve3D` stage is one run, since each runs `commander_refine3D`, which makes its own
    `params`. `params%nparts` (read in 49 files) never changes within a run. Every iteration the resources
    subsystem estimates the iteration's memory and admits lanes from it without changing the parts: how many of
    each kind run at once, their threads, the GPU batch and tile. The run's part count is K × the lanes admitted at
    its start. An iteration that admits no lane stops with the estimate and the node's memory in the message.
    Phase 0 records each iteration's peak memory per part and on the master, to show how much it moves within a stage.
14. **Planner** (request and scope ruled; computed by the resources subsystem, which owns its design). What the
    plan must cover for this client: core kinds, node memory and GPU capability, read once from SIMPLE's own probes
    (`simple_cpu_info`, the node's physical memory in `simple_posix.c`, `gpu_device`). Size each iteration with
    `matcher_memory_terms` and `matcher_block_kernel_bytes` for its references, band, box and search mode.
    Include particle buffers, raw accumulators when used, resident GPU references, tile,
    cache and reserve, and the master's trailing chain and accumulators. On M5 charge host and MLX allocations
    once against the same physical pool, respecting Metal's working-set limit. On Blackwell require host RAM
    and per-card VRAM to fit independently. Budget each phase, including any overlap. The pure planner returns
    lane counts, team sizes and GPU batch each iteration, and the parts once per run. K follows the run's handoff:
    the K Phase 5 measured fastest for planes on eligible runs and for raw files on the others. The master logs the
    plan each iteration. The master's threads are the subsystem's too: section B of the
    [thread budget proposal](thread_budget_and_safety.md) moves into it. Decision 10 governs any change of default.
15. **The two caps** (ruled 2026-12-13, with the GPU cap replacing `mlx`; revised the same day: "nthr should not
    change meaning. Today it means # CPU threads per part"). `ncpus` (new) caps the CPU threads of the whole run, the
    master's and every lane's together; absent, every core of the node. `ngpus` (new) caps the GPUs; absent, every
    usable GPU (today's `mlx=auto`); 0, the CPU route everywhere. With one GPU in this plan's scope only 0 and 1
    differ. `nthr` stays the threads of one part: under the planner the master sets it in each part's job
    description. With `nparts=0`, `refine3D` and `solve3D` refuse `nthr`, `mlx` and `ncunits` on the command line
    with a message naming the caps; without it (the legacy path of section 2) they accept them as today (ruled
    2026-12-13: "ok"). Propagate effective thread and device allocations through reprojection, PCG and the final
    reconstruction child. Check actual routes in BENCH records. The separate `test=gpu_route mlx=yes` remains available.
16. **Each lane on its own cores** (ruled 2026-12-13, with no environment variable set by SIMPLE). With
    `OMP_PROC_BIND` and `OMP_PLACES` unset, libgomp binds nothing and the `proc_bind(close)` clauses of SIMPLE's
    parallel regions (469 in 137 files) are ignored; set by a user's environment or a site profile, every part
    process lays its places over the whole node and the parts that run at once bind to the same first cores. The
    planner gives the master the lowest cores (where a bound master's close policy starts) and every lane a disjoint
    set of the rest, in its lane table. On Linux the local backend submits a part under its free lane's set: the
    submit line that already starts `$(command -v setsid) nohup` gains `taskset -c <the lane's cores>`, so the mask
    is in place before the OpenMP runtime starts and an inherited binding lays its places within the lane. The
    lane's cores come from the lane table, like its threads (decision 3). Where `taskset` is missing the planner
    logs it and goes on unmasked,
    unless `OMP_PROC_BIND` or `OMP_PLACES` is set (SIMPLE reads them, never sets them): then it refuses the planned
    layout with a message naming the two variables. On macOS no call binds a thread to a core; nothing is masked
    and the planner records that. The master process is not masked (the user starts it): while parts run it keeps to
    its team on the lowest cores, and its post-merge steps (section 2) use the whole allocation.

Defaults taken without a question: the names `ncpus`, `ngpus` and `GPU_PTCL_BATCH` (in `simple_defs_pftc.f90`); the
GPU lanes first at the start; the balance line's wording; the 90 % memory ceiling and the 10 % threshold of decision
12 (*guessed*; both ruled "ok" on 2026-12-13).

## 4. Not in this plan

- Retiring `nparts`, `ncunits`, `mlx` and the per-part thread count across SIMPLE (`refine2D`, `reconstruct3D`, the
  stream, NICE, cluster queues): a separate plan (ruled 2026-12-13). This plan applies the two caps to `refine3D` and
  `solve3D` only.
- Clusters. A SLURM array of identical jobs cannot hold two kinds of lane. The persistent-worker backend, where a task
  claims a worker's threads, is the likely home, in a later plan.
- Coarrays. Nothing prevents the same lanes on coarray images, which would replace the script route; not for now
  (ruled 2026-12-13). Today's coarray transport hands parts to images round-robin before any part runs
  (`submit_coarray_jobs`), so it would not balance; [the SPMD plan](coarray_spmd_execution.md) owns it.
- Nodes with more than one GPU, and choosing a device.
- Planes for iterations with weighted-insertion extras (`topk > 1`, `solve3D`'s early stages on bgal) or a state
  weight set. The planes carry no weights; those iterations keep the raw files. A later plan if Phase 5 shows the raw
  route's per-part cost matters there.
- The work-claim variant: one process a lane and iteration that claims chunks of the sample until none are left,
  which also removes the per-part start-up (the process, the reference read, the GPU's start-up of 0.1 s a part and
  iteration on the M5). A later plan if Phase 5 shows those costs limit K.
- Overlapping batches inside a part belongs to the [tile pipeline follow-up](mlx_backend_tile_pipeline_report.md).
  Repeat Phase 2 if that implementation lands first.
- GPU insertion, `refine2D` and GPU kernel changes.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | Base measurements, in a block | Identity outputs, route controls and timing spread for that block |
| 1 | Planned GPU batch | Fast gate, `unit_pftc_align2D3D`, `lib_polar_matching`, `unit_parallel`, legacy identity and planned batch parity |
| 2 | Homogeneous layouts | Measure team sizes and saturation |
| 3 | Typed lanes | `unit_parallel`, legacy identity, per-route rows, coverage and disjoint lane masks on Linux |
| 4 | Plane handoff changes rounding | `unit_reconstruction`, raw-route identity, fixed-input assembly identity and seeds 1–2 within quality bounds |
| 5 | Mixed layouts | Decision 9 and the matched homogeneous control |
| 6 | Two-kind plan | `unit_parallel` two-kind planner cases, actual caps, legacy identity and timing against best measured layout |
| 7 | Whole runs | Decision 10 |

## 6. Acceptance

- Each set's relative repeat spread is the absolute difference between two median dense-iteration walls of the
  control, divided by their mean, measured in the block of the phase that uses it. Decisions 6 and 9 and the
  Phase 6 comparison use the spread of their own block.
- Run each legacy identity case twice on the block's control. Record which outputs (merged row table and
  half-maps) repeat byte for byte; those are the block's identity outputs, the rest its exclusions.
- For each Phase 3 dataset, snapshot one dense iteration immediately after master reprojection and sample selection.
  Reuse its exact reference bank, project, sample, seed and matching inputs. At both 6 and 12 parts, run homogeneous
  CPU and GPU workers over the exact mixed-test ranges. Select only the worker route. Verify bank and sample
  checksums and actual routes. Compare each mixed row byte for byte to the control for its range and executed route.
- In every mixed run, verify complete range coverage, one accepted result per part and each sampled particle
  matched once in its own half. Use decision 12's fixed inputs to verify assembly repeatability.
- Bgal and strep quality bounds are 3.886–5.022 Å and 2.984–3.710 Å, respectively, at FSC 0.143. They pool two
  ten-seed CPU profiles and widen by one shell. [Tile pipeline report](mlx_backend_tile_pipeline_report.md)
- Bgal and strep sample about 1,600 and 5,000 particles per dense iteration. With 3 lanes and K = 3, bgal averages
  180 particles per part against a preferred batch of 500. For adoption, use the FlhB export gate
  (`~/data/exp_gate_FlhB`: 162,408 particles, 0.822 Å, box 288; ruled 2026-12-13), all of its particles (ruled
  2026-12-13: not the 111,099 of the earlier `solve3D` regression runs, which are not on the M5), at
  `nsample=10000` and `mskdiam=155` as in those runs, so 10,000 sampled per dense iteration. Its resolutions and
  walls are therefore not comparable with those runs. No CPU result for it exists on the M5: take its FSC bounds
  from homogeneous controls in the block, before the comparison they judge. For confirmation use
  an exact sign-based bound on paired whole-run savings, computed separately for each dataset.

## 7. Common rules and stop conditions

- No new parameter beyond `ncpus` and `ngpus` (decision 15) and the internal plane key of decision 12; a layout
  forced for a measurement is a scratch patch, never a key; no tolerance relaxed; fix as you go with a file-table row
  first. Code comments are self-contained: none cites this plan, a decision, a section or any other document.
- Timing: an idle machine with the load recorded; compared layouts run in alternating order; per-iteration medians
  beside sums, since iteration counts differ between runs.
- On Linux, record `OMP_PROC_BIND`, `OMP_PLACES` and the per-thread masks of decision 19 of the resources plan:
  parts that run at once must not share cores (decision 16). A thread outside its lane's set is a stop.
- Stop the affected phase for missing inputs, an unreproducible baseline, changed legacy outputs, a planned batch
  changing a particle row, a mixed row differing from its control, or unequal fixed-input assemblies. Stop if the
  plane patch requires a different file contract or an edit falls outside the file table.
- Required gates are legacy identity, per-route row identity, coverage, fixed-input plane determinism, disjoint lane
  masks on Linux and the fast gate.

## 8. Phases

The M5 runs Phases 0 to 7. The Blackwell workstation repeats Phases 0, 2, 5, 6's planned-layout check and 7 once the
[qualification guide](../../for_developers/guides/blackwell_test_handoff.md)'s CUDA real-data follow-up has run
there; nothing about CUDA is claimed from the M5. On CUDA, record whether NVIDIA's Multi-Process Service (MPS) runs:
without it the processes on one card take turns.

- **Phase 0, baseline.** A Release build with MLX, the fast gate, `unit_parallel`, `unit_pftc_align2D3D`; the machine
  (cores, memory, MLX version, load); the block's SIMPLE and mlx-fortran commits; the bgal and strep inputs
  (`~/data/README.md`), with the resources plan's capture (its Phase 0) in place. On each set, `solve3D`
  seed 1: (a) 3 parts of 10 threads, `mlx=yes`, twice; (b) the same with `mlx=no`, once; (c)
  `nparts=3 ncunits=1 nthr=10 mlx=yes`, once. Sum the elapsed device-call times with one part active and compare
  with (a)'s slowest fill. Run (d) on strep,
  `nparts=6 ncunits=3 nthr=10 mlx=yes`, once: the cost of over-splitting on today's code, split into the parts'
  accumulator set-up and raw write and the master's raw read and sum, reported apart for the plane-eligible and
  ineligible stages. Verify the tile size in `GPU BUDGET`.
  Reproduce one `refine3D maxits=1` iteration from (a)'s last dense stage; it is section 6's worker control for
  this block. Repeat the default replay and `nparts=6 ncunits=3 nthr=5 mlx=yes` on the block's build. Save
  deterministic outputs, batch and budget records. Record each stage's reconstruction eligibility on each set.
  The export gate's `proc/proc.simple` is empty: build its project in the run directory with `import_particles
  stk=BestFlhBparticles.mrcs deftab=deftab.txt smpd=0.822 kv=300 cs=2.7 fraca=0.1 ctf=yes`, never in
  `~/data`, and check that it holds 162,408 particles. `deftab.txt` also carries RELION's angles (`e1`–`e3`):
  verify from stage 1's log that `solve3D` does not start from them, or strip them at the import.
  Exit with the median and summed dense-iteration wall, slowest fill, device and overlapping search seconds,
  reconstruction times and bytes, peak part RSS and node memory. Record (c)'s ratio to (a)'s fill and (d)'s extra wall.
- **Phase 1, batch.** After the resources plan (which delivers decision 4's budgets). The plan's GPU lanes take
  decision 5's batch; the legacy path keeps `50 × nthr`. Run the listed suites. In both Phase 0 legacy cases, match
  outputs and batch sizes. On identical GPU worker inputs at five threads, compare planned batches of 500 against
  legacy 250, verifying actual batch sizes and identical particle rows. Use a range large enough to exercise both.
- **Phase 2, homogeneous layouts.** In Phase 0's block. Run decision 7 on both sets at seed 1, the scratch layouts
  taking the intended batch policy (decision 5: 500 sampled particles on a GPU lane, subject to memory; `50 × nthr`
  on a CPU lane), not the legacy one, which gives a one-thread GPU lane 50. Alternate order and repeat the best
  CPU-only and GPU-only layouts twice more. Record dense-iteration wall, whole-run wall, fill throughput, peak
  memory, and the actual batch and tile sizes of every GPU part, for the one-thread GPU lane alone and beside CPU
  lanes. Report saturation and the one-thread GPU result.
- **Phase 3, typed lanes.** Extend the resources plan's lane table to two kinds and log decision 11's records. Test
  selection by free lane kind and GPU-first startup in `unit_parallel`, and that decision 16's core sets stay
  disjoint across kinds. Run two GPU and four CPU lanes at 6 and 12 parts on section 6's snapshot.
  Require legacy identity, actual-route row identity and coverage at both counts. On the Linux machines run the
  same layout twice, once with `OMP_PROC_BIND=close OMP_PLACES=cores` in the shell that starts it, with the
  resources plan's decision 19 checks: each part's launch mask its lane's set, every active thread of every part
  within its lane's set, and no master thread on a lane's core while parts run. A process's own status line shows
  only its leading thread's mask, which binding narrows to one core, so it is not the check.
- **Phase 4, planes.** Once `rec_resident` is merged, port the Dell patch onto its code and test the file in
  `unit_reconstruction`. Verify raw-route identity and repeat serial assembly on identical saved planes and poses.
  On eligible
  strep iterations compare raw and planes at 3, 6 and 9 parts on three lanes. Record worker and master seconds
  and bytes, and apply decision 12's overlap threshold and identity check. Check bgal and strep seeds 1 and 2
  against section 6's quality bounds.
- **Phase 5, mixed layouts.** Run decision 8, including the one-thread GPU lane beside CPU lanes. Run three
  alternating pairs against the best homogeneous layout. Repeat the winner against the matched handoff/part-count
  control and report both comparisons, the actual routes and handoffs, lane utilization and tail seconds.
- **Phase 6, the two-kind plan.** The keys, the refusal, the caps and one-kind planning are the resources plan's.
  Add the two-kind rule to its `resource_plan` (decisions 6 and 8: GPU lanes up to the card and the saturation, CPU
  lanes of the best small team in the rest, the K of Phase 5) with table tests for both memory models (the M5's
  shared pool, the Blackwell's separate card), mutation-checked. Verify both legacy replays. Run complete
  `solve3D` jobs with `nparts=0` at `ngpus=1`, uncapped and at `ncpus=8`: at most eight compute threads at once by
  the resources plan's decision 19 (team sizes at region entry, not process-table samples),
  routes per lane as planned in BENCH, no record above its charged estimate. On both sets require median
  dense-iteration wall within Phase 0's relative spread of the fastest layout from Phases 2 and 5, or faster.
- **Phase 7, whole runs.** Apply decision 10. Record per-seed wall times, quality, iterations, peak memory and the
  adoption verdict in `mixed_cpu_gpu_parts_report.md`. Update the matching, reconstruction and `refine3D` policies
  with the measured scope, resource caps and handoff.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/strategies/search/simple_strategy3D_matcher.f90` | the GPU route's batch; the lane kind in the BENCH record | 1, 3 |
| `src/defs/simple_defs_pftc.f90` | `GPU_PTCL_BATCH` | 1 |
| `src/utils/qsys/simple_qsys_lanes.f90`, `simple_qsys_lanes_tester.f90` | the second lane kind (the table is the resources plan's) | 3 |
| `src/utils/qsys/simple_qsys_ctrl.f90`, `simple_qsys_ctrl_tester.f90` | submission by the free lane's kind, GPU lanes first, the balance line | 3 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90` | each kind's route and threads in the job descriptions; the plane route | 3, 4 |
| `src/main/resources/simple_resource_plan.f90`, `simple_resource_plan_tester.f90` | the two-kind rule and its table tests | 6 |
| `src/main/params/simple_parameters.f90`, `simple_parameters_parse.f90`, `simple_parameters_phases.f90` | the internal plane key | 4 |
| `src/main/volume/simple_rec_obs_planes.f90`, `simple_rec_obs_planes_tester.f90` | the parts' plane file and its tester (new) | 4 |
| `src/main/strategies/parallelization/simple_rec3D_exec.f90` | worker planes and the master's accumulation | 4 |
| `src/defs/simple_refine3D_fnames.f90` | the plane file's name | 4 |
| `src/main/commanders/test/simple_commanders_test_class.f90`, `src/main/ui/simple_test/simple_test_ui_class.f90` | the plane file's tester in an existing suite | 4 |
| `doc/policies/mlx_backend_policy.md`, `doc/policies/mlx_reconstruction_policy.md`, `doc/policies/3D/refine3D_policy.md`, `doc/policies/resources_policy.md` | the batch; lanes of two kinds; the plane hand-off | 1, 7 |
| this note; `mixed_cpu_gpu_parts_report.md` | Progress; the report | all; 7 |

## Progress

(one entry per phase, written by the run)
