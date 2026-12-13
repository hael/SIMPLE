# Mixed CPU and GPU lanes in distributed SIMPLE

Review draft, 2026-12-13. Base `6a230d6c7`. The maintainer proposed decision 2, ruled on 3–7, 11, 15 and the defaults,
and set the planner's scope and request in 14. Decision 8 follows from 6. The experiments and adoption criteria below are proposals.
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
  threads per part (`nthr`), part count and batch each iteration.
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
- A GPU lane is planned only after the master's look at the node found a usable GPU. A part in a GPU lane whose device
  is refused at its load falls back to the CPU route with the library's message in its log and BENCH record, as
  `mlx=auto` does today. A part in a CPU lane never looks at the GPU. SIMPLE sets no environment variable for a lane.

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
   writes each part's route and threads into its job description, as the per-part arguments of today; the controller
   writes both scripts of a part up front and submits the one of the free lane's kind; at the start the GPU lanes fill
   first. Before Phase 6, construct experimental layouts internally in a scratch build. Normal invocations use the
   legacy path.
4. **Budgets count the processes that run at once** (ruled 2026-12-13: "yes, correct. The CPU worker lanes and GPU
   worker lanes should be set up based on memory considerations and then it's a matter of keeping them as busy as
   possible throughout an iteration"). Only a planned layout uses concurrent lane counts. For G active GPU lanes
   on a card, each gets device memory / G less 4 GiB. On the local backend with multiple parts, the particle buffer
   limit per process is node memory / `(2 × (min(ncunits, nparts) + 1))`. The single-process budget still applies
   to one part. The 4 GiB reserve covers the CUDA toy's measured 0.5–3.7 GB headroom and awaits measurement on Metal.
   The 1 GiB tile cap requires a share of at least 2 GiB. Actual lane admission also requires decision 14's memory checks.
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
   eligible, and K = 1 with raw accumulators. Record each stage's actual handoff. Earlier bgal runs used raw in
   stages 1–5 and planes in 6–8. For the winning mix, run a homogeneous control at identical part count, ranges,
   handoff, master routes and resource caps to isolate the scheduling gain.
9. **Screen for whole runs** (proposed). Against the fastest homogeneous dense layout under the same caps, require a
   median paired dense-iteration wall saving over three alternating repeats greater than twice Phase 0's relative
   spread. Use relative savings and keep peak node memory below 90 % of physical RAM.
10. **Whole-run verdict** (proposed). Compare complete `solve3D` walls and final FSC 0.143, paired by seed and caps.
    Choose the fastest eligible homogeneous layout by end-to-end pilot timing. Seeds 1–4 on bgal and strep screen
    candidates. Freeze the layout, confirmation seeds and sample size before collecting independent pairs.
    Set the allowable paired FSC loss in shells from homogeneous repeat variability before testing.
    Promote on a machine only if the lower one-sided 95 % confidence bound for median paired wall saving exceeds
    zero on each set, median paired FSC loss stays within that margin, and all final resolutions meet section 6's
    bounds. Apply both gates to a production-size set too. Keep `nparts=0` opt-in pending a pass on all three.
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
13. **Part count per iteration** (proposed). Build the queue environment before each iteration's sigma2 preparation.
    Use one positive part count, filename width and range table through both matching passes, merges, residual
    commit and assembly. Exercise a change of count across a filename-width boundary.
14. **Planner** (request and scope ruled, design proposed). Read core kinds, node memory and GPU capability once.
    Follow XEMA's `xema_fdr_boost_memory.f90` pattern. Size each iteration with `matcher_memory_terms` and
    `matcher_block_kernel_bytes` for its references, band,
    box and search mode. Include particle buffers, raw accumulators when used, resident GPU references, tile,
    cache and reserve, and the master's trailing chain and accumulators. On M5 charge host and MLX allocations
    once against the same physical pool, respecting Metal's working-set limit. On Blackwell require host RAM
    and per-card VRAM to fit independently. Budget each phase, including any overlap. The pure planner returns
    lane counts, team sizes, parts and GPU batch. The master logs them each iteration. Its thread allocation feeds the
    [thread budget proposal](thread_budget_and_safety.md). Decision 10 governs any change of default.
15. **The two caps** (ruled 2026-12-13, with the GPU cap replacing `mlx`; revised the same day: "nthr should not
    change meaning. Today it means # CPU threads per part"). `ncpus` (new) caps the CPU threads of the whole run, the
    master's and every lane's together; absent, every core of the node. `ngpus` (new) caps the GPUs; absent, every
    usable GPU (today's `mlx=auto`); 0, the CPU route everywhere. With one GPU in this plan's scope only 0 and 1
    differ. `nthr` stays the threads of one part: under the planner the master sets it in each part's job
    description, and `refine3D` and `solve3D` refuse `nthr`, `mlx` and `ncunits` on the command line with a message
    naming the caps. Propagate effective thread and device allocations through reprojection, PCG and the final
    reconstruction child. Check actual routes in BENCH records. The separate `test=gpu_route mlx=yes` remains available.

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
| 0 | Base measurements | Freeze identity outputs, route controls and timing spread |
| 1 | Planned budgets and batch | Fast gate, `unit_pftc_align2D3D`, `lib_polar_matching`, `unit_parallel`, legacy identity and planned batch parity |
| 2 | Homogeneous layouts | Measure team sizes and saturation |
| 3 | Typed lanes | `unit_parallel`, legacy identity, per-route rows and coverage |
| 4 | Plane handoff changes rounding | `unit_reconstruction`, raw-route identity, fixed-input assembly identity and seeds 1–2 within quality bounds |
| 5 | Mixed layouts | Decision 9 and the matched homogeneous control |
| 6 | Opt-in planner | `unit_parallel` planner cases, actual caps, legacy identity and timing against best measured layout |
| 7 | Whole runs | Decision 10 |

## 6. Acceptance

- Freeze each set's relative repeat spread as the absolute difference between Phase 0's two median dense-iteration
  walls divided by their mean. Decisions 6 and 9
  and the Phase 6 comparison use this spread.
- Run each legacy identity case twice on the base. Record which outputs (merged row table and half-maps) repeat
  byte for byte, and freeze exclusions before testing changes.
- For each Phase 3 dataset, snapshot one dense iteration immediately after master reprojection and sample selection.
  Reuse its exact reference bank, project, sample, seed and matching inputs. At both 6 and 12 parts, run homogeneous
  CPU and GPU workers over the exact mixed-test ranges. Select only the worker route. Verify bank and sample
  checksums and actual routes. Compare each mixed row byte for byte to the control for its range and executed route.
- In every mixed run, verify complete range coverage, one accepted result per part and each sampled particle
  matched once in its own half. Use decision 12's fixed inputs to verify assembly repeatability.
- Bgal and strep quality bounds are 3.886–5.022 Å and 2.984–3.710 Å, respectively, at FSC 0.143. They pool two
  ten-seed CPU profiles and widen by one shell. [Tile pipeline report](mlx_backend_tile_pipeline_report.md)
- Bgal and strep sample about 1,600 and 5,000 particles per dense iteration. With 3 lanes and K = 3, bgal averages
  180 particles per part against a preferred batch of 500. For adoption, select a set with at least 10,000 sampled
  per dense iteration and freeze its FSC bounds from homogeneous controls before comparison. For confirmation use
  an exact sign-based bound on paired whole-run savings, computed separately for each dataset.

## 7. Common rules and stop conditions

- No new parameter beyond `ncpus` and `ngpus` (decision 15) and the internal plane key of decision 12; a layout
  forced for a measurement is a scratch patch, never a key; no tolerance relaxed; fix as you go with a file-table row
  first. Code comments are self-contained: none cites this plan, a decision, a section or any other document.
- Timing: an idle machine with the load recorded; compared layouts run in alternating order; per-iteration medians
  beside sums, since iteration counts differ between runs.
- On Linux, record `OMP_PROC_BIND`, `OMP_PLACES` and each running part's CPU affinity: parts that run at once must not
  share cores.
- Stop the affected phase for missing inputs, an unreproducible baseline, changed legacy outputs, a planned batch
  changing a particle row, a mixed row differing from its control, or unequal fixed-input assemblies. Stop if the
  plane patch requires a different file contract or an edit falls outside the file table.
- Required gates are legacy identity, per-route row identity, coverage, fixed-input plane determinism and the fast gate.

## 8. Phases

The M5 runs Phases 0 to 7. The Blackwell workstation repeats Phases 0, 2, 5, 6's planned-layout check and 7 once the
[qualification guide](../../for_developers/guides/blackwell_test_handoff.md)'s CUDA real-data follow-up has run
there; nothing about CUDA is claimed from the M5. On CUDA, record whether NVIDIA's Multi-Process Service (MPS) runs:
without it the processes on one card take turns.

- **Phase 0, baseline.** A Release build with MLX, the fast gate, `unit_parallel`, `unit_pftc_align2D3D`; the machine
  (cores, memory, MLX version, load); the frozen bgal and strep inputs (`~/data/README.md`). On each set, `solve3D`
  seed 1: (a) 3 parts of 10 threads, `mlx=yes`, twice; (b) the same with `mlx=no`, once; (c)
  `nparts=3 ncunits=1 nthr=10 mlx=yes`, once. Sum the elapsed device-call times with one part active and compare
  with (a)'s slowest fill. Run (d) on strep,
  `nparts=6 ncunits=3 nthr=10 mlx=yes`, once: the cost of over-splitting on today's code, split into the parts'
  accumulator set-up and raw write and the master's raw read and sum. Verify the tile size in `GPU BUDGET`.
  Reproduce one `refine3D maxits=1` iteration from (a)'s last dense stage. Freeze section 6's worker controls.
  Repeat the default replay and `nparts=6 ncunits=3 nthr=5 mlx=yes` on the base. Save deterministic outputs,
  batch and budget records. Record each stage's reconstruction eligibility on each set.
  Exit with the median and summed dense-iteration wall, slowest fill, device and overlapping search seconds,
  reconstruction times and bytes, peak part RSS and node memory. Record (c)'s ratio to (a)'s fill and (d)'s extra wall.
- **Phase 1, budgets and batch.** Activate decisions 4 and 5 only when an internal plan is supplied, using a scratch
  harness until Phase 6. Run the listed suites. In both Phase 0 legacy cases, match outputs, batch sizes and budgets.
  On identical GPU worker inputs at five threads, compare planned batches of 500 against legacy 250, verifying
  actual batch sizes and identical particle rows. Use a range large enough to exercise both sizes.
- **Phase 2, homogeneous layouts.** Run decision 7 on both sets at seed 1. Alternate order and repeat the best
  CPU-only and GPU-only layouts twice more. Record dense-iteration wall, whole-run wall, fill throughput and peak
  memory. Report saturation and the one-thread GPU result.
- **Phase 3, typed lanes.** Give the controller the master's lane table and log decision 11's records. Test one
  script per homogeneous part, selection by free lane kind and GPU-first startup in `unit_parallel`.
  Run two GPU and four CPU lanes at 6 and 12 parts on section 6's snapshot. Require legacy identity, actual-route
  row identity and coverage at both counts.
- **Phase 4, planes.** Port the Dell patch and test the file in `unit_reconstruction`. Apply decision 13 between
  iterations. Verify raw-route identity and repeat serial assembly on identical saved planes and poses. On eligible
  strep iterations compare raw and planes at 3, 6 and 9 parts on three lanes. Record worker and master seconds
  and bytes, and apply decision 12's overlap threshold and identity check. Check bgal and strep seeds 1 and 2
  against section 6's quality bounds.
- **Phase 5, mixed layouts.** Run decision 8, including the one-thread GPU lane beside CPU lanes. Run three
  alternating pairs against the best homogeneous layout. Repeat the winner against the matched handoff/part-count
  control and report both comparisons, the actual routes and handoffs, lane utilization and tail seconds.
- **Phase 6, planner and caps.** Enable `nparts=0`. Mutation-check the planner's table tests for both memory models.
  Verify both legacy replays and the planner's refusal of user `nthr`, `mlx` and `ncunits`. Run complete capped
  `solve3D` jobs with `ncpus=8` at `ngpus=0` and `ngpus=1`. Observe actual OpenMP team sizes and simultaneous
  worker and master activity, including the final child. Require at most eight concurrent compute threads. Verify
  executed matching, reprojection and PCG routes, including final PCG and any device refusal. At zero GPUs require
  CPU execution throughout. Check stage plans against changing sizes. On both sets require median dense-iteration
  wall within Phase 0's relative spread of the fastest layout from Phases 2 and 5, or faster.
- **Phase 7, whole runs.** Apply decision 10. Record per-seed wall times, quality, iterations, peak memory and the
  adoption verdict in `mixed_cpu_gpu_parts_report.md`. Update the matching, reconstruction and `refine3D` policies
  with the measured scope, resource caps and handoff.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/strategies/search/simple_matcher_ptcl_io.f90` | `ptcl_buffer_budget` counts the processes that run at once | 1 |
| `src/main/strategies/search/simple_matcher_ptcl_batch.f90` | `prep_pftc_device` passes the GPU lanes on the card | 1 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90` | the GPU route's batch; the lane kind in the BENCH record | 1, 3 |
| `src/defs/simple_defs_pftc.f90` | `GPU_PTCL_BATCH` | 1 |
| `src/main/mlx/simple_gpu_budget.f90` | the count's wording in `describe`, if needed | 1 |
| `src/main/params/simple_parameters.f90`, `simple_parameters_parse.f90`, `simple_parameters_phases.f90` | `ncpus`, `ngpus`, `nparts=0`, the plane key, their checks | 4, 6 |
| `src/main/ui/simple_ui_params_common.f90`, `src/main/ui/simple/simple_ui_refine3D.f90`, `simple_ui_solve3D.f90` | `ncpus`, `ngpus`; the help text of `nparts` | 6 |
| `src/utils/qsys/simple_qsys_ctrl.f90` | lane kinds, two scripts a part, submission by the free lane's kind, the balance line | 3 |
| `src/utils/qsys/simple_qsys_env.f90` | the lane counts into the controller; an environment per iteration | 3, 4 |
| `src/utils/qsys/simple_qsys_ctrl_tester.f90` | the typed-lane cases | 3 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90` | the lane table and the parts' routes and threads in their job descriptions; the plane route; the per-iteration part count and plan | 3, 4, 6 |
| `src/main/volume/simple_rec_obs_planes.f90`, `simple_rec_obs_planes_tester.f90` | the parts' plane file and its tester (new) | 4 |
| `src/main/strategies/parallelization/simple_rec3D_exec.f90` | Worker planes, master accumulation and capped PCG team | 4, 6 |
| `src/defs/simple_refine3D_fnames.f90` | the plane file's name | 4 |
| `src/main/strategies/parallelization/simple_lane_plan.f90`, `simple_lane_plan_tester.f90` | the planner and its table test (new) | 6 |
| `src/main/commanders/test/simple_commanders_test_class.f90` | the planner's and the plane file's suites registered | 4, 6 |
| `src/main/exec/simple_exec_helpers.f90`, `src/main/commanders/simple/simple_commanders_solve3D.f90`, `src/main/solve/`, `src/main/refine3D/simple_final_rec.f90` | Effective caps for master, stages and final child | 6 |
| `doc/policies/mlx_backend_policy.md`, `doc/policies/mlx_reconstruction_policy.md`, `doc/policies/3D/refine3D_policy.md` | the budget's count; lanes; the plane hand-off | 1, 7 |
| this note; `mixed_cpu_gpu_parts_report.md` | Progress; the report | all; 7 |

## Progress

(one entry per phase, written by the run)
