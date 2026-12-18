# Mixed CPU and GPU lanes in distributed SIMPLE

Rejected 2026-12-17 by maintainer decision: "The whole idea of having mixed lanes is not going to fly. It is not
going to be possible to balance it". A run's parts are all on the route its `mlx` key names
([resources policy](../../policies/resources_policy.md), *The keys*): they are of equal size and an iteration waits
for the last one, so parts of two kinds run at the pace of the slower kind. The measurement block of section 8 ran
on the M5 (run `mixed_m5`, 2026-12-15: [review report](mixed_cpu_gpu_parts_report.md),
[measurements](mixed_cpu_gpu_parts/m5_block.md), Progress below) and failed decision 9's screen on every set: the
best mix's dense iterations were 12 % slower on bgal and 51 % slower on streptavidin than three GPU lanes of ten
threads. The resources planner made lanes of both kinds under `nparts=0` until this ruling: on the M5 (streptavidin,
seed 1) its lanes waited 46 % of their time for the slowest part and the run took 200 s, against 2 to 6 % and 112 s
with lanes of one kind. The bundle's runner and table tool stay in use
([planned layout checks](../planned/resources_planned_layout_checks.md)).

Review draft, 2026-12-13; revised 2026-12-14 (section 1's capacity model, decisions 2, 6–8, 11, 12 and 17, the
measurement block first, no real-data byte comparison). No frozen base (ruled 2026-12-13: "We cannot freeze. The code
is changing too much for that"): measurements are taken in blocks, one build for the control and the candidate with
its SIMPLE and mlx-fortran commits recorded, and a number judges only runs of its own block ([resources plan](../completed/resources_subsystem.md),
decision 14). The figures of section 1 come from earlier builds and motivate; none is a criterion. The maintainer
proposed decision 2, ruled on 3–7, 11, 15 and the defaults,
and set the planner's scope and request in 14. On review the same day the maintainer ruled the raw-file K sweep
(8), the export gate as the adoption set (section 6), the refusal's scope (15) and the lanes' core sets (16).
Decision 8 follows from 6. The experiments and adoption criteria below are proposals. On architecture (section 2,
*Ownership*) the maintainer ruled the part count fixed per run (13), one resources subsystem for every resource
decision, the lane table in `qsys`, the refusal in the commanders, and the backend check.
Depends on: the [resources subsystem](../completed/resources_subsystem.md) (validated: no), whose plan this note's lanes, caps and
memory checks consume; and `rec_resident` merged (the plane hand-off edits its files). Order (revised 2026-12-14
for speed): the measurements first, on every machine at once. Phases 0, 2 and 5 are one measurement block per
machine. A scratch patch types the controller's slots, and the block needs no production code, so it runs now on the
Blackwell workstation and the M2 Ultra, and on the M5 once run `resources_a` frees it. Their verdict decides whether
the code phases are built and gives them their team sizes. Phases 1 and 3 follow the resources plan's Phase 1 (the
lane table); Phases 6 and 7 follow its Phase 2 (the planned path). Phase 4 runs only if Phase 5 calls for it
(decision 12). Ruled 2026-12-14 for this note as for the resources plan (its ruling R9): no byte comparison of
real-data outputs; the legacy path is guarded by the fast gate and the unit suites.
The dense tile pipeline (`287e7e096`) has M5 real-data and CUDA synthetic results. SIMPLE already uses the
`ncunits` slot loop. Phase 0 checks over-split `refine3D`. The Dell plane prototype was measured at an earlier base.
Its patch is `~/agent_runs/rec_resident/scratch/keep/phase5/master_accumulation.patch` on that machine.

Terms. A *lane* is a worker process slot of one kind, GPU or CPU, with its threads and its memory. A *part* is a
contiguous range of project rows that one process in one lane matches in one iteration. The *fill* is a part's dense
table: the rows, the joint in-plane screen and the shift searches. The *planes* are the Fourier planes of a part's
reconstruction observations, what the reconstruction's accumulation consumes.

The [resident qsys plan](../completed/qsys_resident_lanes.md) runs successive whole parts in long-lived local lane processes,
across iterations, over pipes; since [the local backend plan](../planned/local_backend_resident.md) they are what
`qsys_name=local` runs every distributed part on. It removes the per-part start-up that over-splitting
multiplies by K, and its planned path uses this plan's lane table. The work-claim variant of section 4 changes the
unit of work and remains a separate proposal.

## 1. Why

On the M5 Ultra (30 cores of two kinds, 10 and 20; 96 GB of unified memory) the GPU route takes 19 % off the dense
iterations' wall on beta-galactosidase (bgal) and 30 % on streptavidin (strep), with 3 parts of 10 threads, every
part on the GPU route ([MLX policy](../../policies/mlx_backend_policy.md), section 7). The question is whether a
node finishes the same iteration sooner when some of its cores run whole parts on the CPU route beside the GPU
lanes. On the Blackwell workstation it is also a question of memory: before the device budget existed, its card
(47.8 GiB) held two or three parts in mlx-fortran's toy, and the host's searches ran on 16 or 24 of its 96 cores
([MLX plan](../planned/mlx_backend_polar_matching.md), decision 29).

**The opportunity: a node's capacity.** Measured on the M5 in run `resources_a`'s Phase 0 block (bgal, median wall
of the dense iterations, so the rate is passes over the iteration's sample per second):

| Layout (lanes × threads) | Route | Wall | Rate |
| --- | --- | ---: | ---: |
| 3 × 10, 6 × 5, 10 × 3 | CPU | 2.09–2.16 s | 0.46–0.48, about 0.016 a thread |
| 1 × 10 | GPU | 2.26 s | 0.44 |
| 1 × 20, 1 × 30 | GPU | 1.72, 1.56 s | 0.58, 0.64 |
| 3 × 10 | GPU | 1.41 s | 0.71 |
| 1 × 1 | GPU | 13.24 s | 0.08 |

Ten host threads with the GPU do the work of thirty CPU threads: a core that feeds the GPU is worth about three CPU
cores. The node does not gain three times, for two reasons. GPU lanes share one device, so three lanes give 1.6
times one lane's rate, not three. And every multi-lane GPU layout measured used all 30 cores, so the 3 × 10 optimum
may be where the cores run out, not where the GPU saturates. A node's capacity is the GPU's rate at saturation, fed by
the fewest host cores that reach it, plus every other core at the CPU route's rate. Each core belongs to whichever
kind it adds more throughput to (decision 6). Estimates from the table, not measurements: one GPU lane of 10 beside
20 CPU threads gives about 0.44 + 0.31 = 0.76, 1.32 s, 7 % under 1.41 s; if 10 to 15 host threads saturate the GPU,
the remaining cores lift the M5 to about 0.9–1.0 s, up to 1.5 times. The first M5 question is how few host threads
saturate the GPU, which no layout measured so far answers.

The gain is largest where something other than cores caps the GPU lanes. On the Blackwell workstation the card's
memory holds two or three parts, which used 16–24 of its 96 cores; the other 70-odd cores add CPU parts without taking
anything from the GPU lanes. On the M5, 3 × 10 was the fastest GPU layout tested, and the GPU saturation point
is still unknown. If a GPU lane is worth about three CPU cores on Blackwell and three lanes saturate its card,
the GPU lanes do the work of about 48 CPU threads and the idle cores take the node to two or three
times that. Neither ratio is measured on CUDA; Phase 2 measures both there.

Core kinds matter too. The M5 has 10 Super and 20 Performance cores; the dell's Core Ultra 9 285 has 8 performance and
16 efficient cores. A lone 10-thread GPU lane probably ran on the 10 Super cores, which flatters its three-to-one
against a 30-thread CPU team on both kinds. The threads that feed the GPU belong on the fastest cores (decision 17).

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
2.16 s of an 87.3 s assembly ([resident volume assembly](../../refactoring_notes/completed/resident_volume_assembly.md),
Phase 5). The solves do not depend on the part count; the set-up and write are paid again for every part a lane
runs, and the bytes scale with parts × states × box³. The planes scale with particles × box² instead: 213 kB a
particle at `box_crop` 162, so a part of fewer than about 1,000 particles a state hands over fewer bytes as planes
(at `box_crop` 256 about 1,650, scaling the measured sizes). Balancing makes parts that small.

## 2. Contract

- Request the planner with `nparts=0`. Optional `ncpus` and `ngpus` cap the whole run. SIMPLE chooses the lanes,
  threads per part (`nthr`) and batch each iteration, and the part count once per run.
- During the trial, omitting `nparts` or supplying a positive count selects the base behavior, including legacy
  budgets, batch sizing and raw handoff, guarded by the fast gate and the unit suites (no real-data byte
  comparison; ruled 2026-12-14).
- Each part takes the route of the lane it ran in, as its BENCH record shows. The ranges cover every project row
  once, including inactive rows. Every sampled particle enters its own half.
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
  (ruled 2026-12-13), planned in [resources_subsystem.md](../completed/resources_subsystem.md) for `refine3D` and `solve3D` first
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
   controller starts the next unstarted part in the next free lane. `nparts = K × ncunits`, K = 1, 2, 3 and 6 measured
   here (6 added 2026-12-14: with lanes three times apart in rate, equal parts leave the GPU lanes idle while the last
   CPU part finishes, a tail that shrinks as 1/K). No calibration iteration, no weights in the balance.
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
   its tile cap (decision 4), but no more than the GPU's saturation point needs, at the measured threads per GPU lane.
   The remaining cores take CPU lanes of a small team, as many as the node's memory holds. Saturation is measured
   with cores left idle (decision 7), never from layouts that use every core: there the cores run out first, and a
   GPU-only optimum such as the M5's 3 × 10 would hand the GPU every core and leave no CPU lane. The rule (revised
   2026-12-14): a core goes to the GPU lanes while the GPU-only rate it adds, from decision 7's idle-core sweep,
   exceeds one CPU thread's rate from the homogeneous CPU layouts; the rest go to CPU lanes. The resources plan's
   one-kind constants (`RES_GPU_LANES_MAX`, `RES_GPU_LANE_NTHR`: the best GPU-only layout on all cores) are not this
   saturation and do not cap the GPU lanes of a two-kind plan.
7. **Team sizes** (ruled sweep, with a proposed one-thread control; idle-core sweep added 2026-12-14). Time
   homogeneous 3 × 10, 6 × 5 and 10 × 3 layouts on each route. Sweep the best GPU team size over one third, two
   thirds and all available cores. (The one-thread GPU lane alone is dropped, ruled 2026-12-14: a
   one-thread GPU lane starves the GPU and is no layout worth scheduling; `resources_a` measured 13.24 s a dense bgal
   iteration against 1.41 s for 3 × 10. The smallest GPU team measured is the idle-core sweep's 5.) Then the GPU-only layouts with
   the other cores idle: 1 × 5, 2 × 5, 3 × 5 and 2 × 10 beside the 1 × 10 and 3 × 10 above, on each machine with its
   own counts scaled to its cores (on the Blackwell up to the lanes its card holds). Each layout's rate (passes over
   the sample per second) and its rate per host thread go into Progress. On the M5 the run `resources_a` measured the
   ruled sweep on bgal (section 1); its block adds only the idle-core layouts and strep.
8. **Mixed layouts** (follows decision 6; widened 2026-12-14). Test the GPU layouts of decision 7 that come nearest
   saturation with the fewest host threads (on the M5 at least 1 × 10, 2 × 5 and 3 × 5), each with the remaining
   cores filled by the best small CPU team (the one-thread GPU lane control is dropped, ruled 2026-12-14 as in
   decision 7). Test K = 1, 2, 3 and 6 with raw
   accumulators on every stage first; with planes where eligible only if Phase 4 runs (decision 12). Test one
   end-game rule beside the plain one: no part starts on a CPU lane when the parts left are fewer than the GPU lanes
   (scratch patch). Raw accumulators stay on the ineligible stages (`topk > 1`: `solve3D`'s early
   stages), where each part's set-up and write grow with parts × states × box³ (ruled 2026-12-13: "ok"). Record
   each stage's actual handoff. Earlier bgal runs used raw in
   stages 1–5 and planes in 6–8. For the winning mix, run a homogeneous control at identical part count, ranges,
   handoff, master routes and resource caps to isolate the scheduling gain.
   On the M5 (ruled 2026-12-14) the maintainer's expected optimum is the even split, 3 GPU + 3 CPU lanes of 5 threads:
   enough threads a lane for OpenMP's linear range, enough GPU lanes to keep the GPU busy, CPU lanes on the rest,
   both kinds at the same team (cores ÷ lanes). Phase 5 carries it through the K sweep, the end-game rule and the
   three alternating pairs whatever its rank at K = 3 (narrowed the same day to K = 1 and 3, no end-game rule: see
   the M5's Phase 5 in section 8), and ranks its even-split neighbours beside it at K = 3 on both
   sets (3 GPU + 2 CPU of 6, 2 GPU + 4 CPU of 5, 2 GPU + 3 CPU of 6, 4 GPU + 2 CPU of 5). The M5 report says whether
   3 + 3 of 5 is the fastest layout measured, and by how much against the best neighbour and the best homogeneous one.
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
11. **Records, not replay** (ruled 2026-12-13: "ok"; rates added 2026-12-14). In a mixed run the route a part takes
    depends on timing. Each part's BENCH record names its lane kind beside its route and threads, and its rate:
    sampled particles matched per second, in total and per thread. These are what the planner's later choices rest
    on, from the machine that ran them, not from one machine's constants. The controller logs a balance line each
    time it schedules: the parts' walls (least, mean, most), the lanes' busy fraction and the lanes' idle seconds
    after their last part (the tail). No replay key.
12. **Plane handoff** (proposed; made conditional 2026-12-14). Phase 4 runs only if Phase 5 shows the raw route's
    per-part set-up and write limiting K: the best K's dense-iteration wall loses more than twice the block's spread
    to the hand-off. The run `rec_resident` found that accumulating in the master moves the work and does not shorten
    it (below). On an eligible local iteration (`topk=1` or `cont_view`, with neither insertion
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
    [thread budget proposal](../planned/thread_budget_and_safety.md) moves into it. Decision 10 governs any change of default.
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

17. **Core kinds** (proposed 2026-12-14). The node's survey (`get_cpu_info`) names its core kinds on macOS
    (`hw.perflevel<i>`) and none on Linux. On Linux it gains them from `/sys/devices/cpu_core/cpus` and
    `/sys/devices/cpu_atom/cpus` where present (Intel's hybrid parts; elsewhere one kind). The planner gives the GPU
    lanes the fastest kind's cores first, the master the lowest cores as decision 16 says, the CPU lanes the rest.
    On Linux each lane's kind follows from its `taskset` set. macOS binds no thread to a core, so there Phase 0 records
    the node's busy time per core kind over each layout (per-processor ticks of `host_processor_info`) instead,
    and decision 7's rates are read with that split beside them.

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
  (`submit_coarray_jobs`), so it would not balance; [the SPMD plan](coarray_spmd_execution.md) owned it
  and is rejected for now (2026-12-14) in favour of the [resident lanes](../completed/qsys_resident_lanes.md).
- Nodes with more than one GPU, and choosing a device.
- Planes for iterations with weighted-insertion extras (`topk > 1`, `solve3D`'s early stages on bgal) or a state
  weight set. The planes carry no weights; those iterations keep the raw files. A later plan if Phase 5 shows the raw
  route's per-part cost matters there.
- The work-claim variant: one process a lane and iteration that claims chunks of the sample until none are left,
  which also removes the per-part start-up (the process, the reference read, the GPU's start-up of 0.1 s a part and
  iteration on the M5) and the tail of decision 2. A later plan if Phase 5 shows those costs or the tail limit K:
  its balance line (decision 11) gives the lanes' idle seconds after their last part.
- Overlapping batches inside a part belongs to the [tile pipeline follow-up](../completed/mlx_backend_tile_pipeline_report.md).
  Repeat Phase 2 if that implementation lands first.
- GPU insertion, `refine2D` and GPU kernel changes.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | Base measurements, in a block (scratch patches only) | Route controls, timing spread and core-kind split for that block |
| 1 | Planned GPU batch | Fast gate, `unit_pftc_align2D3D`, `lib_polar_matching`, `unit_parallel`, planned batch sizes in BENCH |
| 2 | Homogeneous layouts (scratch patches only) | Team sizes, the idle-core saturation sweep and rates per thread |
| 3 | Typed lanes | `unit_parallel`, routes per lane kind in BENCH, coverage and disjoint lane masks on Linux |
| 4 | Plane handoff changes rounding (conditional, decision 12) | `unit_reconstruction`, fixed-input assembly identity and seeds 1–2 within quality bounds |
| 5 | Mixed layouts (scratch patches only) | Decision 9 and the matched homogeneous control |
| 6 | Two-kind plan | `unit_parallel` two-kind planner cases, actual caps and timing against best measured layout |
| 7 | Whole runs | Decision 10 |

## 6. Acceptance

- Each set's relative repeat spread is the absolute difference between two median dense-iteration walls of the
  control, divided by their mean, measured in the block of the phase that uses it. Decisions 6 and 9 and the
  Phase 6 comparison use the spread of their own block.
- No real-data byte comparison (ruled 2026-12-14): the plan is about throughput, and the base does not repeat with
  several threads (the symmetry-axis search after stage 4). Quality is judged by the FSC bounds below.
- In every mixed run, verify complete range coverage, one accepted result per part, each part's route that of its
  lane kind, and each sampled particle matched once in its own half. If Phase 4 runs, decision 12's fixed inputs
  verify assembly repeatability.
- Bgal and strep quality bounds are 3.886–5.022 Å and 2.984–3.710 Å, respectively, at FSC 0.143. They pool two
  ten-seed CPU profiles and widen by one shell. [Tile pipeline report](../completed/mlx_backend_tile_pipeline_report.md)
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
- Stop the affected phase for missing inputs, a fast-gate or unit-suite failure that undoing the phase's last change
  does not fix, a part on the wrong route for its lane, a coverage failure, a final FSC outside its range on its rerun,
  or (Phase 4) unequal fixed-input assemblies. Stop if the plane patch requires a different file contract.
- Required gates are coverage, routes per lane kind, fixed-input plane determinism when Phase 4 runs, disjoint lane
  masks on Linux and the fast gate.

## 8. Phases

Standalone assignments cover [M2 development and Metal testing](mixed_cpu_gpu_parts/m2_development_metal.md),
[Blackwell 1 CUDA qualification and bgal](mixed_cpu_gpu_parts/blackwell_1_cuda_bgal.md),
[Blackwell 2 strep and Linux core placement](mixed_cpu_gpu_parts/blackwell_2_strep_affinity.md), and
[Blackwell 3 FlhB and whole-run confirmation](mixed_cpu_gpu_parts/blackwell_3_flhb_confirmation.md).

Phases 0, 2 and 5 are one measurement block per machine, needing no production code: the scratch patch of decision 3
types the local controller's slots (the first G slots a GPU lane's `nthr` and `mlx=auto`, the rest a CPU lane's
`nthr` and `mlx=no`), and the end-game rule of decision 8 is a second scratch patch. The block runs on each machine
as soon as it is free and on its own build: the Blackwell workstation (after the
[qualification guide](../../for_developers/guides/blackwell_test_handoff.md)'s CUDA real-data follow-up, its first
item there), the M2 Ultra, and the M5 after run `resources_a`. Nothing about CUDA is claimed from a Mac, nor about
the M5 from the M2 Ultra. On CUDA, record whether NVIDIA's Multi-Process Service (MPS) runs: without it the processes
on one card take turns; and measure on a filled kernel cache ([plan](../planned/mlx_kernel_disk_cache.md)): without one a dense
part compiles its kernels for 8.5 s in every iteration. The code phases run on the M5, the Blackwell repeating Phase 6's planned-layout check and
Phase 7. Each machine's block ends in a verdict in Progress: the fastest mixed layout against the fastest homogeneous
one (decision 9), the saturation point, and the rates per thread of each kind. Ruled 2026-12-14 for the M5's block
(run `mixed_m5`, base `130961d73`): it runs Phases 0, 2 and 5 only, and the code phases wait for the three machines'
verdicts and for the resources subsystem to reach master. Team sizes, K, the mix and the master's threads while
parts run are what the block measures. The resources plan's one-kind defaults (its master team, `RES_GPU_ONLY_*`)
neither cap nor set them.

- **Phase 0, baseline.** A Release build with MLX, the fast gate, `unit_parallel`, `unit_pftc_align2D3D`; the machine
  (cores and their kinds, memory, GPU, MLX version, load); the block's SIMPLE and mlx-fortran commits; the bgal and
  strep inputs (`~/data/README.md` on the M5; the machine's own copies elsewhere, recorded), with the resources plan's
  capture in place. On each set, `solve3D` seed 1: (a) 3 parts of 10 threads, `mlx=yes`, twice (the block's repeat
  spread); (b) the same with `mlx=no`, once; (c) `nparts=3 ncunits=1 nthr=10 mlx=yes`, once. Sum the elapsed
  device-call times with one part active and compare with (a)'s slowest fill. Run (d) on strep,
  `nparts=6 ncunits=3 nthr=10 mlx=yes`, once: the cost of over-splitting on today's code, split into the parts'
  accumulator set-up and raw write and the master's raw read and sum. On macOS, the busy time per core kind
  over each run (decision 17). Verify the tile size in `GPU BUDGET`. Record each stage's reconstruction
  eligibility for planes on each set (decision 12). On the Blackwell, (a) and (c) at the lanes its
  card holds and their threads scaled to its cores. Exit with the median and summed dense-iteration wall, slowest
  fill, device and overlapping search seconds, reconstruction times and bytes, peak part RSS and node memory, (c)'s
  ratio to (a)'s fill and (d)'s extra wall. On the M5, run `resources_a`'s Phase 0 supplies (a) on bgal and strep.
- **Phase 2, homogeneous layouts.** Decision 7 on both sets at seed 1, the GPU layouts taking decision 5's batch
  (500 sampled particles a GPU lane, subject to memory; `50 × nthr` on a CPU lane), not the legacy one. The
  idle-core sweep comes first: it locates saturation (decision 6). Alternate order and repeat the best CPU-only and
  GPU-only layouts twice more. Record dense-iteration wall, whole-run wall, the rate in total and per thread, peak
  memory, and the actual batch and tile sizes of every GPU part. Exit with the saturation point, the GPU host threads
  decision 6's rule gives, and the CPU team size. On the M5 (ruled 2026-12-14) a first look precedes the rest of the
  sweep: on bgal then strep, the reference `nparts=3 ncunits=3 nthr=10 mlx=yes` at the legacy batch twice and
  3 GPU + 3 CPU lanes of 5 threads at K = 3 twice, alternating, then the mixed layout at K = 1 once; its table (dense
  median, whole wall, FSC, node peak, load, routes per lane kind, the balance line) goes to the M5 report with the
  mixed layout's dense median against the reference's beside the references' spread. No verdict is taken from it. A
  tenfold re-check follows it (ruled 2026-12-14): at `nsample=1500` a part's fixed costs (reference preparation,
  process start, project read) exceed its table fill and do not grow with the particles, so the reference, 3 + 3 lanes
  of 5 at K = 1 twice and at K = 3 once run on `bgal10`, bgal's 5,513 particles ten times at `nsample=15000`, with
  each layout's part wall split into reference preparation, table fill and the rest. The repeated particles sit in
  both halves, so its FSC is recorded and not judged. Phase 5 runs its layouts on it as a third set.
- **Phase 5, mixed layouts.** Decision 8 with Phase 2's numbers, K = 1, 2, 3 and 6, the end-game rule beside the
  plain one, with the balance line of decision 11 (the lanes' busy fractions and tails). Run three alternating
  pairs of the best mixed layout against the best homogeneous one. Repeat the winner against the matched
  part-count control. Exit with decision 9's screen per set, and whether the hand-off limits K (decision 12) or the
  tail does (section 4's work-claim variant).
  Cut on the M5 (ruled 2026-12-14): on today's script path every part of every iteration starts a new process, a cost
  the resident lanes remove, so the best K and the end-game rule are measured again on them. The M5's Phase 5 runs
  only the 3 + 3 layout of 5 threads and its four even-split neighbours at K = 1 and K = 3, plain dispatch, on bgal,
  strep and bgal10, then three alternating pairs of the best of them against the best homogeneous layout and the
  winner against the homogeneous control at the same part count. No K = 2 or 6, no end-game rule, no other mixed
  layout. Its report says which numbers hold whatever the transport (Phase 2's rates, the first look) and which wait
  for the resident lanes (K, the end-game rule).
- **Phase 1, batch.** After the resources plan's Phase 1 (decision 4's budgets). The plan's GPU lanes take decision
  5's batch; the legacy path keeps `50 × nthr`. Run the listed suites. On a replay at five threads, verify planned
  batches of 500 against legacy 250 in the BENCH records, on a range large enough to exercise both.
- **Phase 3, typed lanes.** After the resources plan's Phase 1. Extend its lane table to two kinds and log decision
  11's records, rates included. Test selection by free lane kind, GPU-first startup and the end-game rule if Phase 5
  kept it in `unit_parallel`, and that decision 16's core sets stay disjoint across kinds and follow decision 17's
  kinds. Run two GPU and four CPU lanes at 6 and 12 parts on bgal: coverage, routes per lane kind in BENCH. On the
  Linux machines run the same layout twice, once with `OMP_PROC_BIND=close OMP_PLACES=cores` in the shell that
  starts it, with the resources plan's decision 19 checks: each part's launch mask its lane's set, every active
  thread of every part within its lane's set, and no master thread on a lane's core while parts run. A process's own
  status line shows only its leading thread's mask, which binding narrows to one core, so it is not the check.
- **Phase 4, planes** (only if Phase 5 calls for it, decision 12). Port the dell's patch onto `rec_resident`'s merged
  code and test the file in `unit_reconstruction`. Repeat serial assembly on identical saved planes and poses. On
  eligible strep iterations compare raw and planes at Phase 5's K on its winning layout. Record worker and master
  seconds and bytes, and apply decision 12's overlap threshold and identity check. Check bgal and strep seeds 1 and
  2 against section 6's quality bounds.
- **Phase 6, the two-kind plan.** After the resources plan's Phase 2. The keys, the refusal, the caps and one-kind
  planning are the resources plan's. Add the two-kind rule to its `resource_plan` (decisions 6, 8 and 17: GPU lanes up
  to the card and the saturation by decision 6's rule, CPU lanes of the best small team in the rest, the K of
  Phase 5) with table tests for both memory models (the M5's shared pool, the Blackwell's separate card) and for a
  hybrid-core Linux node, mutation-checked. Run complete `solve3D` jobs with `nparts=0` at `ngpus=1`, uncapped and at
  `ncpus=8`: at most eight compute threads at once by the resources plan's decision 19 (team sizes at region entry,
  not process-table samples), routes per lane as planned in BENCH, no record above its charged estimate. On both
  sets require median dense-iteration wall within the block's relative spread of the fastest layout from Phases 2
  and 5, or faster.
- **Phase 7, whole runs.** Apply decision 10. The export gate's `proc/proc.simple` is empty: build its project in
  the run directory with `import_particles stk=BestFlhBparticles.mrcs deftab=deftab.txt smpd=0.822 kv=300 cs=2.7
  fraca=0.1 ctf=yes`, never in `~/data`, and check that it holds 162,408 particles. `deftab.txt` also carries
  RELION's angles (`e1`–`e3`): verify from stage 1's log that `solve3D` does not start from them, or strip them at
  the import. Record per-seed wall times, quality, iterations, peak memory and the
  adoption verdict in `mixed_cpu_gpu_parts_report.md`. Update the matching, reconstruction and `refine3D` policies
  with the measured scope, resource caps and handoff.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/strategies/search/simple_strategy3D_matcher.f90` | the GPU route's batch; the lane kind and the part's rate in the BENCH record | 1, 3 |
| `src/defs/simple_defs_pftc.f90` | `GPU_PTCL_BATCH` | 1 |
| `src/utils/qsys/simple_qsys_lanes.f90`, `simple_qsys_lanes_tester.f90` | the second lane kind (the table is the resources plan's) | 3 |
| `src/utils/qsys/simple_qsys_ctrl.f90`, `simple_qsys_ctrl_tester.f90` | submission by the free lane's kind, GPU lanes first, the balance line | 3 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90` | each kind's route and threads in the job descriptions; the plane route | 3, 4 |
| `src/main/resources/simple_resource_plan.f90`, `simple_resource_plan_tester.f90` | the two-kind rule and its table tests | 6 |
| `src/fileio/simple_posix.c`, `src/fileio/simple_syslib.f90` | Linux core kinds from `/sys/devices/cpu_core` and `cpu_atom` (decision 17) | 3 |
| `src/main/params/simple_parameters.f90`, `simple_parameters_parse.f90`, `simple_parameters_phases.f90` | the internal plane key | 4 |
| `src/main/volume/simple_rec_obs_planes.f90`, `simple_rec_obs_planes_tester.f90` | the parts' plane file and its tester (new) | 4 |
| `src/main/strategies/parallelization/simple_rec3D_exec.f90` | worker planes and the master's accumulation | 4 |
| `src/defs/simple_refine3D_fnames.f90` | the plane file's name | 4 |
| `src/main/commanders/test/simple_commanders_test_class.f90`, `src/main/ui/simple_test/simple_test_ui_class.f90` | the plane file's tester in an existing suite | 4 |
| `doc/policies/mlx_backend_policy.md`, `doc/policies/mlx_reconstruction_policy.md`, `doc/policies/3D/refine3D_policy.md`, `doc/policies/resources_policy.md` | the batch; lanes of two kinds; the plane hand-off | 1, 7 |
| this note; `mixed_cpu_gpu_parts_report.md` | Progress; the report | all; 7 |

## Progress

(one entry per phase, written by the run)

**Phase 0, M5 Ultra baseline** (2026-12-14, run `mixed_m5`, SIMPLE `130961d73`, mlx-fortran `2b19d74`; the table,
the numbers and the evidence's paths are in [m5_block.md](mixed_cpu_gpu_parts/m5_block.md); paths below are under
`~/agent_runs/mixed_m5/`). Files changed: this Progress entry, the block ruling in section 8, and the new
`mixed_cpu_gpu_parts/m5_block.md`. Rulings applied: the block's scope and its team sizes (both recorded in section 8),
and no real-data byte comparison (section 2).

- Build and gates: a Release build with MLX (Metal) of an export of the base, `scratch/keep/build_base`. The fast gate
  passed 15 of 15. `unit_parallel` and `unit_pftc_align2D3D` passed with no failed assertion, and
  `info_machine` ran (`scratch/keep/logs/`).
- The machine: 10 Super and 20 Performance cores, 96 GiB unified memory, Metal working set 77.8 GiB, MLX 0.32.4. The
  load was below 4 at every run's start, with the machine's own background at about one busy core.
- Decided under delegation: mlx-fortran is GitHub's main at `2b19d74`, not the local checkout's `f0c2ac2`, which
  lacks the kernel-cache calls the base has needed since `f8ac36221`. This is the source SIMPLE's own configure
  fetches.
- Busy time per core kind: a small C tool reads each processor's ticks before and after a run. On a known load of
  10 spinning threads for 60 s it gave 600 Super core-seconds.
- Runs (a)–(d) on bgal and strep, seed 1: all 9 completed, every part on its requested route, and every final
  FSC 0.143 within section 6's bounds (bgal 3.89–3.93 Å, strep 3.05–3.12 Å).
- The block's relative spread (a's two dense medians): bgal 1.4 % (1.42 and 1.40 s), strep 0.0 % (3.05 and 3.05 s,
  below the records' 0.01 s; the dense sums differ by 0.3 %). Decided under delegation: decision 9 uses 2.8 % on bgal
  and 0.66 % (two record steps) on strep.
- GPU against CPU route at 3 × 10: dense median 1.41 against 2.13 s on bgal, 3.05 against 3.96 s on strep.
- (c), one part at a time: its device calls sum to 0.29 s (bgal) and 2.26 s (strep) a dense iteration. (a)'s slowest
  fill is 0.55 and 2.20 s, so the GPU is near saturation on strep at 3 × 10. (c)'s fill is 0.87 and 0.77 times
  (a)'s.
- (d), strep at 6 parts on 3 lanes: +0.46 s a dense iteration (+15 %). The raw hand-off (the parts' set-up and write,
  the master's read and sum) is about 0.05 s of it; the rest is each lane's second part start-up and launch.
- Plane eligibility: stages 1–5 raw (`topk 3`), stages 6–8 eligible, on both sets.
- The `GPU BUDGET` tile was 1.0 GiB in every GPU part. The base's share divides the working set by the part count,
  not by the parts that run at once.
- Peak memory: per part, per iteration and on the node in the report. No run came near 90 % of memory.

**Phase 2, M5 Ultra homogeneous layouts** (2026-12-14/15, run `mixed_m5`, same base and mlx-fortran; the tables
and the evidence's paths are in [m5_block.md](mixed_cpu_gpu_parts/m5_block.md); paths below are under
`~/agent_runs/mixed_m5/scratch/keep/`). Files changed: this entry, decisions 7 and 8 and section 8's Phase 2 and 5
text (the rulings of 2026-12-14 on the one-thread GPU lane, the even split, the first look, the cut Phase 5 and the
tenfold re-check), and `mixed_cpu_gpu_parts/m5_block.md`.

- The scratch patch (`mixed.patch`, 595 lines, five files, one new) types the local controller's slots from a layout
  file in the run folder. GPU lanes first: `mlx=auto` and a batch of 500 on a GPU lane, `mlx=no` on a CPU lane. The
  device share is divided by the GPU lanes, and the patch writes the balance line, the lane kind and rate in BENCH,
  and coverage records. It is built once (`build_mixed`), and the fast gate (15 of 15), `unit_parallel` and
  `unit_pftc_align2D3D` pass on it.
- Smoke run (bgal, one GPU and one CPU lane of 10, 4 parts): every dense part on its lane kind's route, a freed lane
  takes the next part, 110 iterations pass `tools/check_coverage.py`. The checker fails on a dropped particle, a
  duplicated one and a flipped half (`logs/coverage_doctored/`).
- The sweep: GPU 1 × 5, 1 × 10, 2 × 5, 3 × 5, 1 × 20 and 2 × 10 with the other cores idle; GPU and CPU 3 × 10, 6 × 5
  and 10 × 3; CPU 15 × 2 and 30 × 1 on strep, where 10 × 3 was the fastest CPU layout. The one-thread GPU lane is
  dropped by ruling. Phase 0's layout at the legacy batch ties the builds: 1.40 s against 1.42 and 1.40 s on the
  base. All 51 timed runs of the phase, first look and tenfold set included, started below a one-minute load
  of 4.
- The best GPU-only (3 × 10) and CPU-lane layouts (3 × 10 on bgal, 15 × 2 on strep) ran three times each,
  alternating. Their stage medians agree within 3 %, apart from a
  stage 5 median taken over fewer iterations. The first look's references (3 × 10, legacy) spread by 3.5 %
  (bgal) and 4.0 % (strep).
- Decided under delegation:
  - A CPU-lane layout's master keeps the GPU, as the run's GPU cap allows.
  - Layouts are ranked on the dense stages 4 and 5 separately: the whole-run dense median varies with the length of
    stage 3 (4 to 17 dense iterations) and is kept beside them.
- Saturation and decision 6: the GPU's rate grows up to 30 host threads, mostly with the number of lanes. In stage 5
  each of the first 15 host threads (three lanes of 5) adds 18–31 particles a second, against 11–12 for one CPU
  thread; the next five add 7–9. The rule gives the GPU lanes 15 threads as 3 × 5 and the CPU lanes the other 15.
  Any CPU team from 2 to 10 threads is within 4–5 % of the best; 5 threads is within 4 %.
- First look (ruled): 3 GPU + 3 CPU lanes of 5 against GPU 3 × 10 took +9 % (bgal), +76 % (strep) and +32 % (bgal ten
  times over) at K = 1, and +52 %, +63 % and +43 % at K = 3. At K = 1 its GPU lanes idle 30–42 % of the parts' phase.
  The fixed share of a part's wall is 22–45 % at 1,500 sampled particles and 4–11 % at 15,000. No verdict is taken
  from it.
- Not explained, recorded: one part of `p2_strep_g3x5` died of a segmentation fault in a CPU-route pass on a GPU
  lane. Its rerun at the same seed completed, and every other run completed.
- A deviation of the patch, kept to keep one block: a GPU lane's batch of 500 also applies to its passes without a
  GPU form, where decision 5 keeps `50 × nthr`. The dense pass is unaffected.
- Every final FSC 0.143 is within section 6's bounds (bgal 3.89–4.03 Å, strep 3.05–3.27 Å). Node peaks stayed at
  28–69 GB, under 90 % of memory. Every GPU tile was 1.0 GiB.

**Phase 5, M5 Ultra mixed layouts** (2026-12-15, run `mixed_m5`, the patched build of Phase 2; the tables and the
evidence's paths are in [m5_block.md](mixed_cpu_gpu_parts/m5_block.md), the run's review in
[mixed_cpu_gpu_parts_report.md](mixed_cpu_gpu_parts_report.md); paths below are under
`~/agent_runs/mixed_m5/scratch/keep/`). Files changed: this entry, `mixed_cpu_gpu_parts/m5_block.md` and the new
`mixed_cpu_gpu_parts_report.md`. Run as cut by the ruling of 2026-12-14 (no K = 2 or 6, no end-game rule).

- The even split (3 GPU + 3 CPU lanes of 5) and its four neighbours ran at K = 1 and 3 on bgal, strep and bgal10
  (bgal's particles ten times). The even split's six runs are the first look's. Then three alternating pairs of each
  set's best mix against GPU 3 × 10, and the matched control (the mix's lanes and parts, every lane GPU). Every run
  started below a one-minute load of 4, and every finished run passes the coverage check: routes per lane kind,
  ranges, each sampled particle once in its own half.
- Decision 9's screen fails on every set. The best mix's median paired saving on the dense median is −12.0 % on bgal
  (3 GPU + 2 CPU of 6, K = 1), −50.6 % on strep (4 GPU + 2 CPU of 5, K = 3) and −45.7 % on bgal10 (3 GPU + 2 CPU of 6,
  K = 3); twice the block's spread is 7.0, 8.0 and 5.4 %. On stages 4 + 5 it is −31, −38 and −42 %. Node peaks
  stayed at 35–72 GB, under 90 % of memory.
- The even split is not the fastest layout measured. It is 2–11 % slower than its best neighbour and 33–46 % slower
  than GPU 3 × 10. The matched control is 16–38 % faster than the mix at equal parts. The cause is equal parts on lanes
  of unequal speed: the GPU lanes idle 27–44 % of each round at K = 1, and K = 3 pays three part start-ups a lane.
- Decision 12: the raw hand-off is 0.6–2.4 % of the dense iteration at each set's best K (`logs/p5_handoff.md`), so it
  does not limit K and Phase 4 is not called for. Best K for the mixes: 1 on bgal, 3 on strep and bgal10.
- Decided under delegation:
  - Each set's best mix was taken on the sum of its stage 4 and 5 medians.
  - The homogeneous side of the pairs is GPU 3 × 10 on every set, bgal10 included, where Phase 2 ran no sweep.
  - The matched control is the mix's lanes, team and part count, every lane GPU.
- A driver error, repaired: the first pairs script ran every mix of bgal and strep as GPU 3 × 10. Those 14 runs are
  kept as extra GPU 3 × 10 repeats; the pairs were run again with the fixed script, and the other runs were checked
  against their names.
- Not explained, recorded (outside the run's files): one bgal10 mix run stopped when a part on a CPU lane of 6
  threads read particle index 0 inside the OpenMP fill of `simple_eul_prob_tab_neigh.f90` (`fill_tab_stoch_range`),
  base code. Its rerun completed. It is the second intermittent fault in 112 runs, both in `prob_neigh` passes on lanes
  of fewer than 10 threads.
