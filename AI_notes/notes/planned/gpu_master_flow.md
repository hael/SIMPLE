# The master's work flows through the GPU: from the solved half maps to the next pass's model on the card

Status, 2026-12-18: planned, for one unattended run on the M5 Ultra (`gpu_master_flow`). Base: SIMPLE's master at the
launch, which must hold the particle flow's Phase 3 (decision 2); mlx-fortran: the head of `main` that SIMPLE's build
fetches, recorded by Phase 0. Supersedes: none. Depends on: the particle flow's Phases 0 to 3
([`gpu_particle_flow.md`](gpu_particle_flow.md); Phases 0 to 2 landed in `3a1a91f19`, validated on the M5: yes, and
their flow route ran every dense pass of the maintainer's PfCRT `solve3D` on the Blackwell host on 2026-12-17: yes;
Phase 3 validated on the M5: yes, on CUDA: no); resident lanes
as the local backend ([`local_backend_resident.md`](local_backend_resident.md), `a3f7502ee`; Linux CPU and CUDA: yes;
macOS: as that plan records); the PCG master's GPU route ([MLX reconstruction policy](../../policies/mlx_reconstruction_policy.md);
validated on the M2, the M5 and the Blackwell: yes) and the model's projector device
([MLX reprojection policy](../../policies/mlx_reprojection_policy.md); yes). Queue: after the particle flow's Phase 3
is in master and after that run has left the M5 (decision 2, section 4).

Terms. The *master's step* is what the distributed `refine3D` master does between two passes of its parts, while
they wait: the volume assembly (read and sum the parts' raw accumulators, solve each half by PCG, FSC and cFAR, the
mask-corrected FSC, the ML replay, the nonuniform (NU) filter, the writes, the display, the reference set's
publication) and, at the next iteration's start, the reprojection model. *Flow*: a state's half maps stay on the card
from the PCG solution to the model. The *holder* keeps an array one device leaves on the card for another, opaque to
the host. *Human-only* outputs are those nothing in the next iteration reads before its parts are dispatched.

## 1. Why

The maintainer's PfCRT run on the Blackwell host (fwl-c143206), 2026-12-17, at this base:
`simple_exec prg=solve3D pgrp=c1 mskdiam=160 nparts=0 mlx=yes nsample=25000 nstarts=3 automsk=nu envfsc=yes`,
resident lanes, the planner's 4 parts of 24 threads after the starts. Its first two restarts (evidence and scripts in
`~/agent_runs/master_flow_evidence` on that host, copied from the run's `BENCH` folders and logs) spend 1,658 and
1,591 s in the eight stages. Of that, 670 and 662 s (40 and 42 %) is the master's step, during which the parts are idle:

| Master's step, all stages, the final reconstruction left out (s) | Restart 1 | Restart 2 | Where it runs today |
| --- | ---: | ---: | --- |
| Volume assembly (`REFINE3D_STRATEGY`, assembly/postprocess) | 522.5 | 517.1 | |
| · NU filter | 230.5 | 225.0 | host |
| · · of it, filtering the candidates | 177.3 | 174.6 | host: two transforms of each half, a multiply, two inverse transforms per candidate |
| · · the rest: envelope, label optimisation, objective, composition, writes | 53.2 | 50.4 | host |
| · PCG: operator finalize, base and ML solves, solve finish | 118.4 | 115.3 | the solves' operators on the card, the rest on the host |
| · FSC with cFAR, and the mask correction | 66.6 | 64.4 | host |
| · display, map output, project write | 47.2 | 54.1 | host and disk |
| · the rest: support, raw read and sum, operator setup, publication | 59.8 | 58.3 | host and disk |
| Reprojection model | 147.8 | 145.0 | host; the projection on the card |

The card does little of it. At the largest model of the run (2,500 references) the projector device sent 454 MB in
0.18 s, ran its kernels in 0.036 s and fetched 142 MB in 0.066 s of a 3 s model step: the host reads the halves back
from the files the assembly just wrote, transforms, pads, transforms again and expands each into a 227 MB cube before
it uploads it. The assembly's PCG device downloads its solution at the end of each half's solve and is made and killed
in every assembly. Everything after the solve runs on the host at the cropped box, and one item looks wrong there:
filtering the eight NU candidates takes 0.40 to 0.58 s a candidate at `box_crop` 130 to 160 in both restarts, not
rising with the box (140 is the cheapest), where the work is two inverse transforms of 2 to 4 million voxels and a
multiply on 32 threads. That is a hypothesis for Phase 0, not a finding.

On the M5 the particle flow's prototype gave volume assembly 54 of TRPV1's 241 s
([`gpu_particle_flow.md`](gpu_particle_flow.md), section 4, which names the master as the next limit). Phase 3 of that
plan took the parts' preparation and partial reconstruction to the card (253 and about 147 s of PfCRT's slowest
parts before it), after which the master's step is the larger part of the wall. The particle flow's gain came from ending
millions of small round trips; the master makes a few large ones, so its gain, if any, comes from moving its
transform-heavy host steps to the card. No saving is estimated here: each step is measured before and after.

## 2. Contract

- With `mlx=no`, and wherever `mlx=auto` takes the CPU route, results are byte for byte the base's at one thread. No
  line of the flow runs but the route decision; the master's traffic record shows no library call. Phase 1's host
  fixes keep the bytes as well.
- On the GPU route the master writes the same files under the same names and formats; their contents are the CPU
  route's within section 6's frozen numbers. A file the master writes holds exactly the array the holder keeps.
- The CPU route stays the definition of every step (as in the MLX policies). The GPU route is judged against it on the
  same inputs and against a double-precision reference in the tests.
- No kernel adds atomically. A reduction over voxels is a set of fixed-order partials combined on the host in double
  precision in a fixed order, as the PCG device's dot products are. The GPU route gives the same bits in a second run
  and at any host team, except where a host step already depends on the team (the Potts beta of the NU filter, an
  OpenMP reduction, as on the CPU route).
- Nothing of the flow is alive while the parts run: the master's devices and the holder are released, and MLX's cache
  cleared, before the parts are dispatched. The memory rule (MLX's peak less the holder's bytes within the master's
  work share) holds at every exit and is read from every record.
- The seam (`scripts/checks/mlx_seam.py`) holds as it is: its one exception, the holder's (decision 2), and that
  exception's plants exist. Refusals are statuses and SIMPLE's errors, never `error stop`.
- No new command-line key, no environment variable, and `mlx` keeps its default `no`.

## 3. Decisions and rulings

Decision 1 is the maintainer's. The others are proposed with this draft and stand unless ruled otherwise; 2, 3 and
15 are the ones to look at.

1. (2026-12-18, maintainer) The master's step goes on the card as one flow, as the particle's work did: from the PCG
   solution to the next pass's model, a state's half maps stay on the card.
2. Queue (2026-12-18, maintainer: Phase 3 first). This run goes after the particle flow's Phase 3, which built the
   array holder: `gpu_array` (`src/main/mlx/simple_gpu_array_device.f90`), its device part `gpu_array_mlx` with
   `hold_array` and `held_array` (`src/main/mlx/mlx/simple_gpu_array_mlx.f90`), the one exception to the seam's rule
   3 and its plants. This run uses that holder as it is and builds no second one; a need the holder does not meet is
   added to it there. The two runs never edit one tree at once and never time on the M5 at once: this run starts
   when the particle flow's run has ended, and merges that run's later phases at the read if they land meanwhile.
   Section 4 lists the files they share.
3. Measure first, and fix the host first. Phase 0 profiles the master on the M5's four sets. Phase 1 makes the host
   fixes that keep the bytes, and every GPU step is then judged against a control that has them. Named candidates:
   (a) the NU candidate filter, where if on the M5 a candidate takes more than three times (guessed) its own two
   inverse transforms and multiply timed alone at the same box and team, the cause is found and fixed; (b) the
   master's calculator for the model (`pftc%new` in `read_filter_reproject_refvols`), which allocates a bank up to the
   interpolation limit, a reference memo and per-thread FFTW plans the master never uses; (c) the padded path's serial
   passes (the zero fills of `image%new`, `pad_fft` and `expand_cmat`, the scaling in `pad_fft`). A fix that changes
   a byte at one thread is restored and recorded. *Reorder clause:* a step that takes less than 5 % of the master's
   step on every set after Phase 1 is not moved; its phase item is skipped and recorded, which is a success.
4. One master GPU pass, the only construction site on the master, in `strategies/parallelization`: one route decision
   for the step from `mlx` (today the PCG and the model decide apart), one look at the node a run (today the model
   looks in every iteration and records neither the look nor its traffic), one budget, one traffic record, the
   holder's lifetime and the order of the devices. It makes the PCG device and the projector device, which today are
   made and killed once an assembly and once a model. It lives from the assembly to the next iteration's model in the
   same `refine3D` run, then releases everything (`release_gpu_cache`, which today only a resident lane calls).
5. The steps on the card, in this order, each judged before the next:
   - Phase 2: the PCG solution left in the holder (the base pair, and the ML pair under `ml_reg`); the direct FSC of
     the pair the host measures (the spherical pair under `sphere_replay`, the base pair otherwise); the mask
     correction's transforms and shell sums. cFAR (256 cones, human-only) moves too only if Phase 1's timers give it
     more than a quarter of `fsc and cfar` on some set.
   - Phase 3: the NU candidates from the two transforms, the cross-half objective, the tent smoothing at each
     candidate's scale, the packing to the sphere, and the composition from the kept candidates.
   - Phase 4: the model from the holder: the low-resolution blend, the padding, the transform at twice the box and the
     expanded cube, built on the card; the projection kernel unchanged.
6. On the host under any key: the raw read and summation; the PCG's operator finalize, its scalar driver and window
   steps (their own policy); the atomic prior; `automask3D` and its Otsu threshold, connected components, growth and
   edge; the NU noise level (median and MAD), the level loop, the Potts smoothing and the evidence envelope; the
   display; the writes and digests; the bank's mirror. The host fetches what these need once a state (the pair's
   average, the packed costs) and uploads what the card needs (labels, masks, the keyed phases).
7. The phase randomization uses the host's keyed draws (`FSC_PHASE_SEED` plus `which_iter`, state, family), uploaded,
   so both routes randomize the same phases.
8. The model takes the holder only when the holder carries the digest of the reference set the model's guard reads
   (`spherical_fsc_valid`); otherwise it reads the files, as at a run's or stage's first iteration, after a restart,
   and for a state the holder lacks. The file path stays and stays the definition.
9. Memory. On a card of its own the master's step may use the card less the resident lanes' contexts (0.34 GB each,
   idle, on the Blackwell host) and the runtime reserve; on shared memory its device bytes are charged to the host, as
   today. Every array of the flow has a size function beside its allocation, tested exactly at two sizes (resources
   policy). The master's demand counts the holder, each device's work and the projector's cube, which has no term
   today. The master's `RESOURCES` record carries its MLX peak and cache, which it writes as missing today.
10. Several states: one state at a time on the card, as today. The holder keeps each state's halves until the model;
    a state's work arrays are released before the next state.
11. The objects, each behind a port and a factory of the class that owns the step:

    | Object | Owner | Does |
    | --- | --- | --- |
    | the master's pass | `strategies/parallelization` | route, look, budget, traffic, the holder's lifetime, the order of the devices |
    | the holder (`gpu_array`, existing) | `mlx` | an array one device leaves on the card for another; shared with the particle flow |
    | the PCG device, extended | `volume` | leaves its solution in the holder |
    | the half-map device | `volume` | a pair's transforms, shell FSC and the phase-randomized FSC |
    | the NU device | `nu_filt` | candidates, costs, smoothing, packing, composition |
    | the projector device, extended | `image` | the padded, expanded cube from a holder's volume, then the projection |

12. Tests. A stand-in implements each port in test code. A double-precision reference in test code gives each new
    step by direct sums (shell FSC, phase-randomized FSC, the NU objective, the tent smoothing, the composition, the
    padding, transform and expansion) and judges every stage, not only the answer. Each of these planted errors must
    turn a test red: a shell index off by one; the other half's transform; the mask not applied before the masked FSC;
    phases randomized from the wrong onset; a candidate filtered at the next rung; the tent's width off by one; a label
    off by one in the composition; the padded volume not centred; a Friedel mate not conjugated in the cube; the
    holder's array of the other half or of the previous iteration.
13. CUDA. Every kernel carries its CUDA text; `scripts/mlx_cuda_text.py` checks it through clang's CUDA front end and
    runs its unit cases on the host, with the new device folders in `DEVICE_GLOBS`. Nothing is claimed for CUDA: the
    report lists the steps for the Blackwell host (decision 17).
14. Blocks, as the particle flow's decision 17. Control and candidate are built from one tree pair, run interleaved on
    a quiet machine (one-minute load at most 3 before a run, `uptime` in every log). The main layout is `nparts=3
    ncunits=3 nthr=10 mlx=yes` on resident lanes. Streptavidin and beta-galactosidase run at seeds 1, 1, 2 and 3
    (judged), TRPV1 and FlhB at seed 1 (reported). A number judges only its block.
15. Every set of the blocks runs with `automsk=nu envfsc=yes`, the maintainer's PfCRT setting, so that the mask
    correction and the NU envelope run; the sets' other keys are those of the particle flow's tools.
16. No change in mlx-fortran is expected: the flow needs transforms, elementwise work and custom kernels, which it
    has. If one is needed, the run works on an export of the clone SIMPLE's build keeps (`.deps/mlx/src`), through
    `SIMPLE_MLXF_SOURCE_DIR`, follows that library's gates and delivers a second diff. Nothing is committed or pushed.
17. The Blackwell host's check is the maintainer's, after the run: PfCRT, the command of section 1 with `nparts=4
    nthr=24` given, both builds, seed 1 twice each, with the master's step split as in section 1's table.

Defaults taken without a question: the names of the run, files and types (`simple_master_gpu_pass`,
`simple_halfmap_device`, `simple_nu_filter_device` and their factories and `_mlx` devices); constants in the owning
`simple_defs_<domain>.f90`; the fixtures' iterations (Phase 0 picks one dense and one late iteration a set and records
which).

## 4. Not in this plan

- The parts: their preparation, partial reconstruction, residual, memos and their read of the model, which the
  particle flow's Phase 3 owns. Handing the model to an in-process matcher without its files (shared-memory
  `refine3D`) is not attempted either.
- The PCG's own steps on the host (operator finalize, the scalar driver, solve finish: 118 s on PfCRT). They are the
  next lead and are recorded with Phase 1's split.
- Moving human-only outputs off the critical path (the display, cFAR when it stays on the host, the diagnostics text,
  `report_beyond_band_excess`, the FSC plot through `gs`). It needs the master to work while its parts run, which the
  queue layer does not offer. Phase 1 records their seconds for a later ruling.
- The final reconstruction's part layout and its raw I/O. On PfCRT the planner gave it 19 parts of 5 threads; the
  master's raw read was 28.9 GB from 42 files (38 part files and 4 reads of its own snapshot) in 94.5 s once and 4 s
  the next time.
- The planner's device charge per part (`GPU_WORK_CAP` charged whole and the cache limit set to the whole demand) and
  the master's thread cap (`REC_MASTER_NTHR_CAP`, which the M5's 30 cores never reach). Both are measured on the
  Blackwell host first.
- Device memory shared across processes: the parts read the model from its files.
- Files out of bounds: `src/utils/qsys/`, the parts' matcher files (`src/main/strategies/search/` but
  `simple_matcher_refvol_utils.f90`), `src/main/pftc/mlx/`.
- Shared with the particle flow, whose Phase 3 edited them first and whose later phases may again: `src/main/mlx/`
  (the holder, traffic kinds, the budget), `scripts/checks/mlx_seam.py`, `scripts/mlx_cuda_text.py`, `scripts/run_mlx_qualification.sh`,
  `src/main/strategies/parallelization/simple_rec3D_exec.f90`, `src/main/volume/mlx/`, `src/main/image/mlx/`,
  `src/main/pftc/simple_polarft_core.f90`, `src/main/resources/simple_refine3D_demand.f90`, the `gpu_route` suite
  table and the MLX policies.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement and tests | builds, gates, the control block, the master's profile, the fixtures, the references against today's host code |
| 1 | identical | identity at one thread; each fix's measured gain, or the fix restored |
| 2 | identical within tolerance on the GPU route | stage tests and plants; key-off identity; memory rule; quality and speed rules |
| 3 | identical within tolerance on the GPU route | as Phase 2, with the label agreement |
| 4 | identical within tolerance on the GPU route | as Phase 2, with the reprojection policy's tolerances against the file path |
| 5 | measurement and documents | the final block, every gate once more, the report |

## 6. Acceptance

*Measured by the phase that introduces the step, on Phase 0's fixtures, against the host's float32 on the same
inputs, and frozen there at about three times the measured value (origin: measured):* the direct and the corrected
FSC, per shell; the NU costs and smoothed costs, relative rms over the sphere; the composed NU maps, relative rms; the
model's cube, relative rms. *Kept from the policies:* the PCG phantom, 6e-6 (MLX reconstruction policy); the projected
bank against the host's from the same volume, 5.8e-5 with ties at most 0.5 % (MLX reprojection policy).

- *NU labels (measured, frozen in Phase 3):* the share of sphere voxels whose label differs from the host's on the
  same inputs, at most three times the share measured on the fixtures; no voxel more than one rung away. The host's
  own share between one thread and the full team is reported beside it.
- *Model through the holder (measured, frozen in Phase 4):* the bank from the holder against the bank from the files
  the same assembly wrote, relative rms at most three times the measured.
- *Quality rule (from the particle flow's section 6):* over seeds 1 to 3 the median resolution at FSC 0.143 within one
  shell of the control's, and no seed more than one shell beyond the control's worst; where the control's own seeds
  span more, its span holds. Phases 2 to 4 judge streptavidin and beta-galactosidase and report TRPV1 and FlhB; Phase 5
  judges all four.
- *Speed rule (fixed now):* a GPU phase is kept if the master's time in the steps it moves falls by at least 30 %
  (origin: the repository's rule for a second code path) against the control with Phase 1's fixes, as the median over
  the judged runs, and no set's whole run is slower by more than 2 % (guessed). A phase that misses is restored and
  recorded with its mechanism, and the run goes on.
- *Identity, one thread, across builds (`test=identity`):* `simulated_workflow suite=6vxx` (its 189 files), and a
  distributed `solve3D` of streptavidin at `nparts=2 nthr=1 mlx=no` by hand, since no registered entry runs the
  distributed master. Each is run twice on the base first; only what the base repeats is gated, with the exclusions
  declared in Phase 0.
- *Memory:* the master's MLX peak less the holder within its work share in every record; MLX's active memory zero after
  the release, before the parts are dispatched.
- *Reported, not gated:* the final maps of every block, with their paths; the PfCRT check on the Blackwell host.
- *Guessed, so set by the run and never a stop:* the factor 3 of decision 3, 5 %, 2 %, a quarter. One that blocks a
  gain the records show is corrected, the block rerun, and both numbers reported.

## 7. Common rules and stop conditions

- A candidate that fails its rule is restored, recorded with its mechanism, and the run goes on. The file table is a
  guide: registry rows, help strings, `.inf` files and documents a change needs are allowed; the report lists every
  file outside the table.
- The run works on its launch snapshot and its diffs are against it; a master that moved is merged at the read. Every
  phase ends on a tree that builds, passes its gates and could be committed as it is.
- The policies change in the phase that changes what they describe: the MLX backend and reconstruction policies
  (Phase 2), the NU policy (Phase 3; its section 8 still says the composition filters again, which the code no longer
  does), the reprojection policy (Phase 4: today it requires the device dead after every model), the resources policy
  (each phase that adds a term). Code comments cite no document. Declarations are formatted with
  `scripts/house/align_fortran_decls.py`.
- Stop only for: key-off identity lost and not restorable; a gate below that cannot pass on a restored tree;
  streptavidin or beta-galactosidase outside the quality rule with the cause not found; a change needed in MLX or
  mlx-c themselves; a second seam exception beyond the holder's; the sets or the M5's GPU absent; another run's driver
  editing section 4's shared files on the machine.
- No ruling waives: the fast gate; `mlx_seam` with the holder's plant; `test=gpu_route` under `mlx=yes` and
  `mlx=auto`; `unit_reconstruction`; `lib_reconstruction` (its two plot suites fail on the M5 at any commit); the
  identity of section 6; the memory rule; the build with `USE_MLX=OFF`; the planted errors of decision 12; the CUDA
  texts of a phase's kernels through clang and their unit cases at that phase's exit.

## 8. Phases

- **Phase 0, the base.** Build Release with and without MLX and Debug with MLX; run the gates of section 7 and record
  base failures. Record the commits, the machine and its load. Run the control block of decisions 14 and 15 on the
  base's frozen install, and one more streptavidin run at seed 1 with `memreport=yes` for the model's markers, not
  timed. Split the master's step per set and stage group as in section 1's table. Profile the master (`sample` on its
  pid) over one dense and one late assembly. Time one NU candidate's transforms and multiply alone, at the late box and
  the master's team, in a scratch program outside the repository, against `nu filter candidate filter` over its
  candidates. Save the fixtures: per set, one dense and one late iteration's inputs to the FSC, the correction, NU and
  the model (the pairs, the window and masks, the FSC files, the previous envelope), with today's outputs from them.
  Write decision 12's reference and judge it against today's host code on the fixtures.
  Exit: the base equals itself on section 6's identity cases; section 1's table measured on the M5 with spreads; the
  candidate filter's time explained or the question stated with the numbers; the reference within 1e-6 of the host's
  float32 on every step it gives (guessed, set here); every input found.
- **Phase 1, the host.** Split the model's timer (read, filter, pad and transform, expand, project, mirror, write) and
  the PCG's `solve finish`, and give the master's `RESOURCES` record its MLX peak and cache. Then decision 3's fixes,
  each judged alone.
  Exit: identity at one thread; each fix kept with its gain in a block, or restored; the split timers in the
  records; the reorder clause applied and its result written down.
- **Phase 2, the pass and the half maps.** The master's pass, the PCG device leaving its solution in the existing
  holder, the half-map device. The master's demand gains the terms
  of decision 9 for these arrays.
  Exit: the stage tests and their plants red, then green; key-off identity; the memory rule; quality and speed
  rules; the MLX backend and reconstruction policies describe the pass and the holder.
- **Phase 3, the NU filter.** The NU device behind its port, fed from the holder; the host keeps decision 6's steps.
  Exit: as Phase 2, with the label agreement; the NU policy describes the GPU route.
- **Phase 4, the model.** The projector device builds the cube from the holder's halves; decision 8's guard. Exit:
  as Phase 2, with the model's tolerances; the reprojection policy describes the flow.
- **Phase 5, the final block and the report.** Both routes on all four sets at the seeds of decision 14, plus seeds
  4 and 5 of streptavidin and beta-galactosidase; every gate once more; the CUDA texts. Skill edits are proposed in
  the report, not applied.
  Exit: the report in the how-to's order, with the master's step per set before and after, decision 17's steps for the
  Blackwell host, and what the particle flow's later phases must take over from the shared files.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/strategies/parallelization/simple_master_gpu_pass.f90` | new: the master's pass | 2, 3, 4 |
| `src/main/strategies/parallelization/simple_rec3D_exec.f90`, `simple_rec3D_service.f90` | the assembly's steps on either route; the devices from the pass | 1, 2, 3 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90` | the pass's lifetime across the iteration; the model's route and timers | 1, 2, 4 |
| `src/main/strategies/search/simple_matcher_refvol_utils.f90` | the model's steps on either route; its timers | 1, 4 |
| `src/main/volume/simple_rec_device.f90`, `simple_rec_device_factory.f90`, `src/main/volume/mlx/simple_rec_device_mlx.f90` | the solution left in the holder | 2 |
| `src/main/volume/simple_halfmap_device.f90`, `simple_halfmap_device_factory.f90`, `simple_halfmap_device_tester.f90`, `src/main/volume/mlx/simple_halfmap_device_mlx.f90` | new: the half-map port, factory, tests and device | 2 |
| `src/main/volume/simple_halfmap_diagnostics.f90`, `src/utils/filter/simple_fsc.f90` | the FSC and the correction on either route | 1, 2 |
| `src/main/volume/simple_nu_state_filter.f90`, `src/main/nu_filt/simple_nu_filter*.f90` | the NU filter on either route; the host's fixes | 1, 3 |
| `src/main/nu_filt/simple_nu_filter_device.f90`, `simple_nu_filter_device_factory.f90`, `simple_nu_filter_device_tester.f90`, `src/main/nu_filt/mlx/` | new: the NU port, factory, tests and device | 3 |
| `src/main/image/simple_projector_device.f90`, `simple_projector_device_factory.f90`, `simple_projector_device_tester.f90`, `src/main/image/mlx/simple_projector_device_mlx.f90` | the cube from a holder's volume | 4 |
| `src/main/image/simple_image_core.f90`, `simple_image_fft.f90`, `simple_projector.f90` | the padded path's serial passes | 1 |
| `src/main/pftc/simple_polarft_core.f90` | the master's calculator for the model | 1 |
| `src/main/mlx/simple_gpu_array_device.f90`, `src/main/mlx/mlx/simple_gpu_array_mlx.f90` | the existing holder, extended only if a volume needs it | 2, 3, 4 |
| `src/main/mlx/simple_gpu_traffic.f90`, `simple_gpu_budget.f90`, `simple_gpu_device.f90` | the master's traffic kinds, budget and cache release | 2, 3, 4 |
| `src/main/resources/simple_refine3D_demand.f90`, `simple_resource_plan.f90` (if needed), `simple_resource_plan_tester.f90`, the size functions' owners | the master's device terms and their checks | 2, 3, 4 |
| `src/defs/simple_defs_volume.f90` and the other owning `simple_defs_<domain>.f90` (if needed) | the flow's constants | 2, 3, 4 |
| `src/main/commanders/test/`, `src/main/ui/simple_test/` | the references, stand-ins, suite rows, the fixtures' replay | 0, 1, 2, 3, 4, 5 |
| `scripts/checks/mlx_seam.py`, `src/CMakeLists.txt` (if needed) | the new device folders in the seam's lists | 2, 3 |
| `scripts/mlx_cuda_text.py`, `scripts/mlx_cuda_shim.cpp`, `scripts/run_mlx_qualification.sh` | the new folders and kernels' cases | 2, 3, 4, 5 |
| `AI_notes/policies/mlx_backend_policy.md`, `mlx_reconstruction_policy.md`, `mlx_reprojection_policy.md`, `NU/nonuniform_filtering_policy.md`, `resources_policy.md` | each in the phase that changes what it describes | 2, 3, 4 |
| `AI_notes/specification/` (by its generators), `AI_notes/guides/blackwell_test_handoff.md`, `AI_notes/notes/README.md` | the map, the Blackwell steps, the index row | 2, 5 |
| `AI_notes/notes/planned/gpu_master_flow_report.md` | new: the report | 5 |
| `AI_notes/notes/planned/gpu_master_flow.md` | Progress | each |

## Progress

(one entry per phase, written by the run)
