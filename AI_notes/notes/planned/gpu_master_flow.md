# The master's work flows through the GPU: from the solved half maps to the next pass's model on the card

Status, 2026-12-19: planned, for one unattended run on the M5 Ultra (`gpu_master_flow`); corrected and rescoped on
2026-12-19 for the maintainer's review, ruled the same day (section 3) and reconciled with the MLX device lifetime and
memory plan, which runs first; not to be launched before that plan closes. The revision checked every premise
against `2eeb9713e`, redrew the scope and the order of the phases from the M5's measurements (section 1) and applied
the rulings of 2026-12-17 (decisions 18 and 19). No pinned base (ruled 2026-12-08 and 2026-12-13; this departs from
`AI_notes/guides/how2write_agent_plans.md`, "Pin the base"): SIMPLE's master at the launch and the head of mlx-fortran's
`main` that SIMPLE's build fetches (`0667bfa` on 2026-12-19), both recorded by Phase 0. Supersedes: none. Depends on:
the particle flow's Phases 0 to 5 ([`gpu_particle_flow.md`](gpu_particle_flow.md); in master since `5a218c85d`,
`7446cea62` and `739a9aabc`; validated on the M5: yes, on CUDA: no); the review of 2026-12-18 and its fixes
([`review_gpu_distributed_dead_code.md`](review_gpu_distributed_dead_code.md), in `739a9aabc`: one route owner, size
functions, one kernel text, one route per run); resident lanes as the local backend
([`local_backend_resident.md`](local_backend_resident.md)); the PCG master's GPU route
([MLX reconstruction policy](../../policies/mlx_reconstruction_policy.md); validated on the M2, the M5 and the
Blackwell: yes) and the model's projector device ([MLX reprojection policy](../../policies/mlx_reprojection_policy.md);
yes); both increments of the MLX device lifetime and memory plan
([`mlx_device_lifetime_and_memory.md`](mlx_device_lifetime_and_memory.md): one `gpu_session` owner a GPU step, one
fit test from planning to device setup; planned 2026-12-19, not started).
Queue: not met (decision 2).

Terms. The *master's step* is what the distributed `refine3D` master does between two passes of its parts, while
they wait: the volume assembly (read and sum the parts' raw accumulators, finalize each half's operator, solve it by
PCG, FSC and cFAR, the mask-corrected FSC, the ML replay, the nonuniform (NU) filter, the writes, the display, the
reference set's publication) and, at the next iteration's start, the reprojection model. *Flow*: a state's half maps
stay on the card from the PCG solution to the model. The *holder* keeps an array one device leaves on the card for
another, opaque to the host. *Human-only* outputs are those nothing in the next iteration reads before its parts are
dispatched.

## 1. Why

On the M5 the master's step is now 42 and 65 % of the refine3D stages of two sets. One `solve3D` a set, 2026-12-19,
at the checkout's build of `739a9aabc` (HEAD `2eeb9713e` only deletes an unused routine), G3 (`nparts=3 ncunits=3
nthr=10 mlx=yes`), seed 1, `automsk=nu envfsc=yes`, one-minute load 2.0 and 4.8 at the starts (records and scripts
in `~/agent_runs/master_flow_probe`):

| Seconds | Streptavidin | Beta-galactosidase | This plan |
| --- | ---: | ---: | --- |
| refine3D stages (`REFINE3D_STRATEGY` total) | 76.4 | 99.4 | |
| · the parts' pass, the master waiting (`matcher/scheduler`) | 43.3 | 33.9 | |
| · the master's step (assembly 25.9 and 53.1, model 5.8 and 11.8) | 31.7 | 64.9 | |
| The master's step by group (`REC_ASSEMBLE`, which includes the final reconstruction's assembly) | | | |
| reprojection model | 5.8 | 11.8 | Phase 1, Phase 2 |
| NU: candidates, objective, level loop and Potts sweeps, composition | 6.8 | 8.9 | Phase 3 |
| NU: evidence envelope, noise level, writes | 2.0 | 8.4 | Phase 1 |
| PCG: operator finalize | 2.3 | 6.2 | Phase 1, Phase 4 |
| PCG: base and ML solves (their operators on the card today) | 2.7 | 8.1 | the pass keeps the device |
| PCG: solve finish (checks, closed-form agreement, diagnostics) | 1.2 | 2.4 | Phase 1 |
| FSC and cFAR; mask-corrected FSC | 0.7; 0.8 | 1.6; 4.5 | Phase 1, Phase 4 |
| map output, display and its removal, publication, project write | 4.2 | 7.3 | Phase 1 |
| init, solve support, operator setup, raw read and sum, trailing chain | 3.4 | 9.4 | Phase 1 (the support's `automask3D`) |

A profile of the beta-galactosidase master (`sample` at 1 ms on its pid over 150 s of the run; `bgal_prof/` there)
shows what the time inside those groups is. Sampling slowed the run from 114 to 181 s, most in multi-threaded code,
so the profile ranks the work inside a group and the timers above give the shares; the unwinding through gfortran's
frames is approximate, the leaves are exact. On the master thread the NU filter's candidates' setup, the level
loop's tent smoothing and the evidence envelope (mostly `automask3D` and the envelope's growth and edge,
`set_edgecc2background`) take about equal parts. The envelope runs on that thread alone; the smoothing and the Potts
sweeps run on all 30 of the master's threads, and counted over every thread the Potts sweeps hold the most samples of
the filter (16,708, against 12,662 for the level loop's smoothing). Inside the model: `pad_fft`, then
`expand_cmat`, then the projection with its upload, then the polar and Cartesian reference writes. The mask-corrected
FSC is almost all (86 % of its samples) a second digest of the reference set's files, read one after another when it
looks up the previous envelope's record. Every MRC write spends a share in `wmrcslices` and another in a serial `rmsd`
pass for the header. The display clean-up lists files by running a shell. By the timers, the groups that are host
work no GPU step of the first draft touched (the envelope, the outputs, the mask correction, the solve support) are
7.6 of 31.7 s on streptavidin and 22.6 of 64.9 s on beta-galactosidase. That is why Phase 1 comes first and is
broader than in the first draft.

The first draft started from the maintainer's PfCRT run on the Blackwell host (2026-12-17, before `4eb325dff`), where
the master's step was 670 and 662 s of 1,658 and 1,591 s in the eight stages (40 and 42 %). `4eb325dff` transforms
volumes by planes and lines; at stage 8's sizes on 24 threads it cut an iteration's assembly from 9.84 to 4.79 s, the
model from 3.55 to 1.24 s and the NU candidates from 3.63 to 0.11 s, which was the anomaly the first draft called a
hypothesis (FFTW's threaded 3D plans). PfCRT's split has not been measured since; decision 17 does it.

The particle flow's gain came from ending millions of small round trips; the master makes a few large ones, so its
gain comes from fixing its host steps and moving its transform-heavy and voxel-parallel steps to the card. No saving
is estimated here: each step is measured before and after.

## 2. Contract

- With `mlx=no`, and wherever `mlx=auto` takes the CPU route, results are byte for byte the base's at one thread. No
  line of the flow runs but the route decision; the master's traffic record shows no library call. Phase 1's host
  fixes keep the bytes as well.
- On the GPU route the master writes the same files under the same names and formats; their contents are the CPU
  route's within section 6's frozen numbers. A file the master writes holds exactly the array the holder keeps.
- The CPU route stays the definition of every step (as in the MLX policies). The GPU route is judged against it on the
  same inputs and against a double-precision reference in the tests, and its maps against the CPU-only route's
  (decision 18).
- No kernel adds atomically. A reduction over voxels is a set of fixed-order partials combined on the host in double
  precision in a fixed order, as the PCG device's dot products are. The GPU route gives the same bits in a second run
  and at any host team. The Potts beta, an OpenMP reduction that depends on the team on the CPU route, is one of these
  fixed-order reductions on the card.
- Nothing of the flow is alive while the parts run: the master's devices and the holder are released, MLX's cache
  cleared and the session closed (the default device and the cache limit restored) before the parts are dispatched. The
  memory rule (MLX's peak less the holder's bytes within the master's work share) holds at every exit and is read from
  every record.
- The seam (`scripts/checks/mlx_seam.py`) holds as the lifetime plan leaves it, with its rule that only the session's
  owner sets the device or the cache limit, and with the exceptions the MLX backend policy states in its section 4 and
  their plants: device files may import the folder `src/main/mlx/mlx/` (the holder and the kernels'
  shared text), and `src/main/opt/simple_pcg_workspace.f90` is checked as a port of the class `opt`. Refusals are
  statuses and SIMPLE's errors, never `error stop`.
- A guard keeps its meaning: a host fix may make a check cheaper, never weaker (decision 20).
- No new command-line key, no environment variable, and `mlx` keeps its default `no`.

## 3. Decisions and rulings

Decisions 1, 2, 18 and 19 are the maintainer's or follow the maintainer's rulings. So, since 2026-12-19, are decision
2's queue behind the lifetime and memory plan, decision 5's order, the move of the PCG operator's finalize in decision
6, decision 14's ten seeds and decision 20; the place of the Potts sweeps was left to the plan that day (decision 5,
Phase 3). The others are proposed with this revision and stand unless ruled
otherwise; 3, 5 and 6 carry the rescoping.

1. (2026-12-18, maintainer) The master's step goes on the card as one flow, as the particle's work did: from the PCG
   solution to the next pass's model, a state's half maps stay on the card.
2. Queue (2026-12-18, maintainer: the particle flow first, met 2026-12-19; 2026-12-19, maintainer: then both
   increments of the MLX device lifetime and memory plan, not met). The particle flow's run ended on 2026-12-18 and all
   its phases are in master, with the array holder it built: `gpu_array` (`src/main/mlx/simple_gpu_array_device.f90`),
   its device part `gpu_array_mlx` with `hold_array` and `held_array` (`src/main/mlx/mlx/simple_gpu_array_mlx.f90`).
   This run uses that holder as it is and builds no second one; a need the holder does not meet is added to it there.
   The lifetime and memory plan lands first: a `gpu_session` in `simple_gpu_device` owns a GPU step's default device
   and allocator cache limit and restores both once, the devices no longer set either, and planning, admission and
   device setup call one fit test per allocation. This run builds on both and makes no second form of either
   (decisions 4 and 9). One run at a time works and times on the M5.
3. Measure first, and fix the host first. Phase 0 profiles the master on the four sets; Phase 1 makes the host fixes
   that keep the bytes, and every GPU step is then judged against a control that has them. Named candidates, from
   section 1's profile:
   (a) the reference set's digests: the mask-corrected FSC looks up the previous iteration's NU envelope
   (`iteration_nu_envelope`), whose record read (`refine3D_provenance%new`, `read_record`) digests every constituent
   again, one file after another, after the publication digested them (`files_digest`); the fix digests the read's
   files in parallel, values unchanged (decision 20 keeps the digest);
   (b) the master's calculator for the model (`pftc%new` in `read_filter_reproject_refvols`), which allocates a bank
   up to the interpolation limit, a reference memo and per-thread FFTW plans the master never uses;
   (c) the padded path's serial passes (the zero fills of `image%new`, `pad_fft` and `expand_cmat`, the scaling in
   `pad_fft`);
   (d) the MRC writes (`wmrcslices`, and the header statistics' `rmsd` pass over each volume written);
   (e) the display clean-up's directory listing through a shell (`remove_iteration_displays`, `simple_list_files`,
   `execute_command_line`);
   (f) `automask3D` and the envelope's growth and edge (`envmask3D_from_lmask`, `set_edgecc2background`,
   `cos_edge`), which the NU envelope and the density support run every iteration;
   (g) the Fourier addressing called in scalar loops on the master's path (`comp_addr_phys2`, `comp_addr_logi`,
   `get_fcomp`, `is_zero_dp`), whose callers Phase 0's profile names;
   (h) the solve finish (`finish_distributed_half_job`: the solved map's checks, the closed-form agreement,
   `report_beyond_band_excess`, the diagnostics writes).
   A fix that changes a byte at one thread is restored and recorded. The first draft's candidate (a), the NU
   candidate filter's time, was found and fixed by `4eb325dff` and is closed.
4. One master GPU pass, the only construction site of the master's devices, in `strategies/parallelization`. It opens
   the route once for the master's step through the existing owner, `open_gpu_route`
   (`src/main/mlx/simple_gpu_open.f90`), and holds the step's one `gpu_session`, where the PCG master
   (`rec3D_master_exec`) and the model (`open_model_projector`) each hold a route, a budget, a traffic record and, after
   the lifetime and memory plan, a session of their own for every assembly and every model. It owns one budget, one
   traffic record, one session, the holder's lifetime and the devices: the PCG device and the projector device, which
   today are made and killed once an assembly and once a model, and the new half-map and NU devices. The devices
   borrow the session from their factories and set neither the default device nor the cache limit. It lives from the
   assembly to the next iteration's model in the same `refine3D` run. It then kills the devices in the reverse of
   their making order (the review's open item 2.7), releases the holder, calls `release_gpu_cache`, which today the
   distributed master never calls (a resident lane does after its part, the matcher and the reconstruction where they
   are not a distributed worker), and closes the session last, which restores the cache limit and then the device.
   This widens the lifetime plan's one owner a model projection or a PCG solve to one owner for both; that plan's
   tests of a second job in the same process and of a recoverable refusal after selection hold for the pass. The
   projector device takes the pass's budget where today it takes `budget%largest_buffer()`.
5. (Ruled 2026-12-19: by measured size.) The steps on the card, ordered by the M5's measurements (section 1), each
   judged before the next:
   - Phase 2: the pass, and the model on the card: the padding, the transform at twice the box and the expanded cube
     built on the card from the volume the host read and filtered; the projection kernel unchanged. The polar
     references are fetched and written as today, since the parts read them from their files.
   - Phase 3: the NU filter's array work: the candidates (two transforms of each half, the bank's filters, the inverse
     transforms), the cross-half objective, the level loop's smoothing of each lower candidate at each level's radius
     and its comparisons, the Potts beta and sweeps, the packing to the sphere, and the composition from the kept
     candidates. Its input is the pair uploaded from the host (the flow comes in Phase 4). The Potts sweeps go on the
     card because their host form is already the device's: each of the eight parity colours of the 26-neighbourhood
     holds no two neighbours, so a colour's voxels update independently and in any order, at most six iterations of
     eight kernels and one changed-voxel count each; counted over every thread they are the NU filter's largest host
     cost (section 1); and on the card the packed costs stay there and the labels go on to the composition without
     a round trip. They are judged as a step of their own under section 6's speed rule.
   - Phase 4: the half maps, the operator and the flow: the PCG operator's finalize on the card (the right-hand
     side's packing, deapodization and mask, the density's finalize and preconditioner, the ML prior's shell sums),
     its solution left in the holder; the half-map device (the direct FSC of the pair the host measures, cFAR's cones,
     the mask correction's transforms and shell sums); then the NU device and the model take the holder's arrays
     under decision 8's guard, and the host fetches only what decision 6's steps need.
6. On the host under any key: the raw read and summation; the PCG's scalar driver and window steps; the atomic prior;
   `automask3D` and its Otsu threshold, connected components, growth and edge (made fast in Phase 1); the NU noise
   level (median and MAD) and the evidence segmentation; the solve finish; the display; the writes and digests; the
   bank's mirror. The host fetches what these need once a state (the pair's average, the final labels for the
   local-cutoff map) and uploads what the card needs (the noise level, masks, the keyed phases). The first draft also
   kept the NU level loop, the Potts sweeps and the PCG operator's finalize here; they move (Phases 3 and 4; the
   finalize by the maintainer's ruling of 2026-12-19): the NU optimisation took 4.1 and 5.1 s, the operator's finalize
   2.3 and 6.2 s (section 1).
7. The phase randomization uses the host's keyed draws (`FSC_PHASE_SEED` plus `which_iter`, state, family), uploaded,
   so both routes randomize the same phases.
8. The model takes the holder only when the holder carries the digest of the reference set the model's guard reads
   (`spherical_fsc_valid`); otherwise it reads the files, as at a run's or stage's first iteration, after a restart,
   and for a state the holder lacks. The file path stays and stays the definition.
9. Memory. On a card of its own the master's step may use the card less the resident lanes' contexts (0.34 GB each,
   idle, on the Blackwell host) and the runtime reserve; on shared memory its device bytes are charged to the host, as
   today. Every array of the flow has a fit routine of the lifetime plan's form beside its allocation: checked 64-bit
   arithmetic on plain shapes and budget values, no MLX call, the limiting term with its required and available
   bytes; the device's setup and the master's demand call the same routine, tested exactly at two sizes and one byte
   below, at and above each limit (resources policy). After the lifetime plan the master's demand
   (`refine3D_master_demand`, which charges only the PCG device today) carries the projection's and the PCG's peaks
   as distinct sequential peaks; this run adds the cube on the card, the half-map and NU devices' work and the holder,
   which lives across the assembly and the model, so the step's peak is its largest device's plus the holder's. The
   master's `RESOURCES` record carries its MLX peak and cache, which it writes as -1 today (every master record of
   section 1's runs); Phase 1 adds what the lifetime plan leaves out.
10. Several states: one state at a time on the card, as today. The holder keeps each state's halves until the model;
    a state's work arrays are released before the next state.
11. The objects, each behind a port and a factory of the class that owns the step:

    | Object | Owner | Does |
    | --- | --- | --- |
    | the master's pass | `strategies/parallelization` | the route through `open_gpu_route`, budget, traffic, the holder's lifetime, the order of the devices |
    | the holder (`gpu_array`, existing) | `mlx` | an array one device leaves on the card for another; shared with the particle flow |
    | the PCG device, extended | `volume` | the operator's finalize; leaves its solution in the holder |
    | the half-map device | `volume` | a pair's transforms, shell FSC, cFAR's cones and the phase-randomized FSC |
    | the NU device | `nu_filt` | candidates, costs, the level loop's smoothing, the Potts beta and sweeps, packing, composition |
    | the projector device, extended | `image` | the padded, expanded cube from a volume, then the projection |

12. Tests. A stand-in implements each port in test code. A double-precision reference in test code gives each new
    step by direct sums (the padding, transform and expansion; the NU objective, the tent smoothing at each radius,
    the level selection, the composition; the right-hand side's deapodization and mask, the preconditioner, the ML
    prior's shell sums; shell FSC, phase-randomized FSC) and judges every stage, not only the answer; the Potts
    sweeps' reference is the host's routine at the same beta. Each of these
    planted errors must turn a test red: the padded volume not centred; a Friedel mate not conjugated in the cube; a
    candidate filtered at the next rung; a lower candidate smoothed at its own radius instead of the level's; the
    tent's width off by one; a Potts colour that holds two neighbours; a voxel moved finer than the label it entered
    the sweeps with; a label off by one in the composition; the deapodization's stencil of the unpadded box;
    the preconditioner from the other half's density; a shell sum over the wrong shell; a shell index off by one in
    the FSC; the other half's transform; the mask not applied before the masked FSC; phases randomized from the wrong
    onset; the holder's array of the other half or of the previous iteration.
13. CUDA. Every kernel carries its CUDA text with the one shared prefix
    (`src/main/mlx/mlx/simple_gpu_kernel_text.f90`); `scripts/mlx_cuda_text.py` checks it through clang's CUDA front
    end and runs its unit cases on the host, with the new device folders in `DEVICE_GLOBS`. Scan new texts for CUDA's
    vector type names (NVRTC refused a `struct ulong2` that clang on the Mac accepted, fixed in `1e45b8498`). Nothing
    is claimed for CUDA: the report lists the steps for the Blackwell host (decision 17).
14. Blocks, as the particle flow's decision 17. Control (the tree before the phase) and candidate are built from one
    tree pair and run interleaved on a quiet machine (one-minute load at most 3 before a run, `uptime` in every log).
    The main layout is G3 on resident lanes. Beta-galactosidase runs at seeds 1 to 10 with seed 1 twice and
    streptavidin at seeds 1, 1, 2 and 3 (judged; ten seeds as the lifetime plan's paired route check, ruled
    2026-12-19), TRPV1 and FlhB at seed 1, and `refine3D_states` on a three-state project at seed 1 (reported: it runs
    the master's step once a state). Seeds are set with `SIMPLE_SEED`, and each run's seed is checked in its project
    afterwards: `adopt_run_seed` reads a seed stored in the project only under `continue=yes`. A number judges only
    its block.
15. Every set of the blocks runs with `automsk=nu envfsc=yes`, the maintainer's PfCRT setting, so that the mask
    correction and the NU envelope run; the sets' other keys are those of the particle flow's tools.
16. No change in mlx-fortran is expected: the flow needs transforms, elementwise work and custom kernels, which it
    has. If one is needed, the run works on an export of the clone SIMPLE's build keeps (`.deps/mlx/src`), through
    `SIMPLE_MLXF_SOURCE_DIR`, follows that library's gates and delivers a second diff. Nothing is committed or pushed.
17. The Blackwell host's check is the maintainer's, after the run: PfCRT, `simple_exec prg=solve3D pgrp=c1
    mskdiam=160 nparts=4 nthr=24 mlx=yes nsample=25000 nstarts=3 automsk=nu envfsc=yes`, both builds, seed 1 twice
    each, with the master's step split as in section 1's table.
18. (Ruling of 2026-12-17) The quality reference is the CPU-only route (`mlx=no`) of the same tree, not the GPU route
    the phase replaces. Resolutions are the corrected FSC 0.143 of the line `FINAL FSC CHECK`, with the direct one
    beside it, labelled. Since the CPU route's bytes do not change in this plan (section 2), Phase 0's CPU-only runs
    serve every phase; Phase 5 repeats seed 1 of the two judged sets to show it. The lifetime plan reviews a report
    from one RTX A6000 (older builds, one seed) whose GPU route ended coarser than its CPU route; the maintainer's runs
    of three data sets at the head of 2026-12-19 show no quality drop, so this plan carries no clause for a gap in the
    base.
19. (Ruling of 2026-12-17) No step is skipped or kept by its share of the master's step or of `solve3D`: a step that is
    built is kept if it is faster at equal quality, whatever its share. Faster means the repository's rule for a
    second code path (a measured gain above 30 % in the step's own time). The first draft's reorder clause (skip a step
    under 5 %) contradicted this ruling and is gone.
20. (Ruled 2026-12-19: keep the digest.) The re-read of a reference set stays a digest of every constituent; Phase 1
    only digests the files in parallel (decision 3(a)). Checking a set this master published in the same run by its
    files' sizes and modification times instead was proposed and not taken.

Defaults taken without a question: the names of the run, files and types (`simple_master_gpu_pass`,
`simple_halfmap_device`, `simple_nu_filter_device` and their factories and `_mlx` devices); constants in the owning
`simple_defs_<domain>.f90`; the fixtures' iterations (Phase 0 picks one dense and one late iteration a set and records
which); the three-state project (made as the particle flow's Phase 4 made it, a `solve3D nstates=3` of the
several-state package `~/data2/multistate_bench/snr005_nightly_package`, untimed, unless that run's project is still
under `~/agent_runs/gpu_particle_flow`).

## 4. Not in this plan

- The parts: their preparation, partial reconstruction, residual, memos and their read of the model, which the
  particle flow owns. Handing the model to an in-process matcher without its files (shared-memory `refine3D`) is not
  attempted either.
- The PCG's scalar driver and its window steps, the solves already on the card, the atomic prior.
- The NU noise level on the card (decision 6): one scalar a state, from the pair the host holds for its writes.
- Moving human-only outputs off the critical path (the display, the diagnostics text, `report_beyond_band_excess`,
  the FSC plot through `gs`). It needs the master to work while its parts run, which the queue layer does not offer.
  Phase 1 makes them faster on the host and records their seconds.
- The stage's start-up reconstruction (`ensure_spherical_startup`, 4 % of the profiled master thread's samples on
  beta-galactosidase) and the final reconstruction's part layout and raw I/O. Phase 0 records their seconds.
- The planner's device charges and the master's thread rule (`simple_master_layout.f90`), changed in `4eb325dff` and
  `739a9aabc`.
- The lifetime plan's work: the session, the shared fit tests, admission and readmission, the planner's limits. This
  run adds its terms and changes none of their rules.
- Device memory shared across processes: the parts read the model from its files.
- Files out of bounds: `src/utils/qsys/`, the parts' matcher files (`src/main/strategies/search/` but
  `simple_matcher_refvol_utils.f90`), `src/main/pftc/mlx/`.
- No other run edits this plan's files; a master that moved meanwhile is merged at the read (section 7).

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement and tests | builds, gates, the control block, the CPU-only references, the master's profile, the fixtures, the references against today's host code |
| 1 | identical | identity at one thread; each fix's measured gain, or the fix restored |
| 2 | identical within tolerance on the GPU route | stage tests and plants; key-off identity; memory rule; quality and speed rules; the reprojection policy's tolerances against the host's cube |
| 3 | identical within tolerance on the GPU route | as Phase 2, with the label agreement |
| 4 | identical within tolerance on the GPU route | as Phase 2, with the model through the holder against the file path |
| 5 | measurement and documents | the final block, every gate once more, the report |

## 6. Acceptance

*Measured by the phase that introduces the step, on Phase 0's fixtures, against the host's float32 on the same
inputs, and frozen there at about three times the measured value (origin: measured):* the model's cube, relative rms;
the NU costs and smoothed costs at each level, relative rms over the sphere; the composed NU maps, relative rms; the
operator's right-hand side and preconditioner, relative rms; the direct and the corrected FSC, per shell. *Kept from
the policies:* the PCG phantom, 6e-6 (MLX reconstruction policy); the projected bank against the host's from the same
volume, 5.8e-5 with ties at most 0.5 % (MLX reprojection policy).

- *NU labels (measured, frozen in Phase 3):* the share of sphere voxels whose label differs from the host's on the
  same inputs after the Potts sweeps, at most three times the share measured on the fixtures; no voxel more than one
  rung away (guessed). The host's own share between one thread and the full team is reported beside it.
- *Model through the holder (measured, frozen in Phase 4):* the bank from the holder against the bank from the files
  the same assembly wrote, relative rms at most three times the measured.
- *Quality rule (decision 18; the lifetime plan's route rule):* over the judged seeds (decision 14; the repeat of seed 1
  measures noise only), paired by seed, the GPU route's median corrected resolution at FSC 0.143 within one shell of the
  CPU-only route's median, its worst within one shell of the CPU-only route's worst, and its range at most one shell
  wider. The GPU minus CPU shells by seed and the count of poorer GPU seeds are reported. Phases 2 to 4 judge
  streptavidin and beta-galactosidase and report TRPV1, FlhB and `refine3D_states` (its states' FSC shells and state
  accuracy beside the CPU-only run's); Phase 5 judges all four `solve3D` sets.
- *Speed rule (decision 19):* each step a phase moves is kept if its own time on the master falls by more than 30 %
  against the control with Phase 1's fixes, as the median over the judged runs, and no set's whole run is slower by
  more than 2 % (guessed); Phase 4's flow through the holder is judged as one step. A step that misses is restored and
  recorded with its mechanism, the phase keeps the others, and the run goes on.
- *Identity, one thread, across builds (`test=identity`):* `simulated_workflow suite=6vxx` (its 189 files), and a
  distributed `solve3D` of streptavidin at `nparts=2 nthr=1 mlx=no` by hand, since no registered entry runs the
  distributed master. Each is run twice on the base first; only what the base repeats is gated, with the exclusions
  declared in Phase 0.
- *Memory:* the master's MLX peak less the holder within its work share in every record; MLX's active memory zero after
  the release, before the parts are dispatched.
- *Reported, not gated:* the final maps of every block, with their paths; `refine3D_auto` on a streptavidin project
  in Phase 5; the M5's `nparts=0` layout on streptavidin and beta-galactosidase in Phase 5; the PfCRT check on the
  Blackwell host.
- *Guessed, so set by the run and never a stop:* the 2 % of the speed rule, the labels' one rung and Phase 0's 1e-6
  for the reference. One
  that blocks a gain the records show is corrected, the block rerun, and both numbers reported.

## 7. Common rules and stop conditions

- A candidate that fails its rule is restored, recorded with its mechanism, and the run goes on. The file table is a
  guide: registry rows, help strings, `.inf` files and documents a change needs are allowed; the report lists every
  file outside the table.
- The run works on its launch snapshot and its diffs are against it; a master that moved is merged at the read. Every
  phase ends on a tree that builds, passes its gates and could be committed as it is.
- The policies change in the phase that changes what they describe: the MLX backend and reprojection policies
  (Phase 2: today the reprojection policy requires the device dead after every model), the NU policy (Phase 3; its
  section 8 still says the composition filters again, which the code no longer does), the MLX reconstruction policy
  (Phase 4), the resources policy (each phase that adds a term). Code comments cite no document. Declarations are
  formatted with `scripts/house/align_fortran_decls.py`.
- Stop only for: key-off identity lost and not restorable; a gate below that cannot pass on a restored tree;
  streptavidin or beta-galactosidase outside the quality rule with the cause not found; a change needed in MLX or
  mlx-c themselves; a seam exception beyond those of the backend policy's section 4; a change needed in the rules of
  the session or of the shared fit tests beyond this plan's terms; the sets or the M5's GPU absent;
  another run's driver editing this plan's files on the machine. A host fix that would weaken a guard is not a stop:
  it is recorded for the maintainer and not applied.
- No ruling waives: the fast gate; `mlx_seam` with its plants; `test=gpu_route` under `mlx=yes` and `mlx=auto`;
  `unit_reconstruction`; `lib_reconstruction` (its two plot suites fail on the M5 at any commit); the identity of
  section 6; the memory rule; the build with `USE_MLX=OFF`; the planted errors of decision 12; the CUDA texts of a
  phase's kernels through clang and their unit cases at that phase's exit.

## 8. Phases

- **Phase 0, the base.** Build Release with and without MLX and Debug with MLX; run the gates of section 7 and record
  base failures. Record the commits, the machine and its load, the lifetime plan's closing report (its commit and open
  items) with the session and the shared fit tests in the base, and the layout `nparts=0` plans for each set on the
  M5. Run the control block of decisions 14 and 15 on the base's frozen install, and one more streptavidin run at
  seed 1 with `memreport=yes` for the model's markers, not timed. Run the CPU-only references (decision 18) in C3
  (`nparts=3 ncunits=3 nthr=10 mlx=no`): beta-galactosidase at seeds 1 to 10, streptavidin at seeds 1 to 3, TRPV1
  and FlhB at seed 1,
  `refine3D_states` at seed 1. Split the master's step per set and stage group as in section 1's table, with the
  spread of the repeated seed, and record the stage start-up and the final reconstruction beside it. Profile the
  master (`sample` on its pid, as `~/agent_runs/master_flow_probe/prof.sh` does) over one dense and one late assembly
  and model on each judged set, and name the callers of decision 3(g)'s calls. Save the fixtures: per set, one dense
  and one late iteration's inputs to the operator's finalize, the FSC, the correction, NU and the model (the raw
  sums, the pairs, the window and masks, the FSC files, the previous envelope), with today's outputs from them. Write
  decision 12's reference and judge it against today's host code on the fixtures.
  Exit: the base equals itself on section 6's identity cases; section 1's table measured on the four sets with
  spreads; the CPU-only references' corrected and direct FSC 0.143 per set and seed in one table; every candidate of
  decision 3 measured or recorded as absent; the reference within 1e-6 of the host's float32 on every step it gives
  (guessed, set here); every input found.
- **Phase 1, the host.** Split the timers that section 1 had to profile, into the `REC_ASSEMBLE` and
  `REFINE3D_STRATEGY` records: the NU optimisation's level loop and Potts sweeps (`nu_rt_opt_levels` and
  `nu_rt_opt_potts`, collected today but not written), the envelope (`automask3D`, the segmentation, growth and edge,
  the write), the model (read, filter, pad and transform, expand, project, the polar and Cartesian writes), the
  operator's finalize (the right-hand side, the density, the kernel), the solve finish, and the digests. Give the
  master's `RESOURCES` record its MLX peak and cache where the lifetime plan has not. Then decision 3's fixes, each
  judged alone.
  Exit: identity at one thread; each fix kept with its gain in a block, or restored; the split timers in the records;
  the master's step per set before and after.
- **Phase 2, the pass and the model.** The master's pass (decision 4), with the PCG device made once a step; the
  projector device builds the padded, transformed and expanded cube on the card from the volume the host read and
  filtered, then projects as today. The master's demand gains the cube's term and the pass's.
  Exit: the stage tests and their plants red, then green; key-off identity; the memory rule; quality and speed rules;
  the MLX backend and reprojection policies describe the pass and the cube on the card.
- **Phase 3, the NU filter.** The NU device behind its port, fed with the pair the host uploads once a state, the
  Potts sweeps included; the host keeps decision 6's steps, uploads the noise level and fetches the final labels. The
  Potts sweeps are judged as their own step against Phase 1's `nu_rt_opt_potts`. The master's demand gains its terms.
  Exit: as Phase 2, with the label agreement; the NU policy describes the GPU route.
- **Phase 4, the half maps, the operator and the flow.** The PCG device's finalize and its solution left in the
  holder; the half-map device; the NU device and the model fed from the holder under decision 8's guard. The master's
  demand gains the holder and the half-map device.
  Exit: as Phase 2, with the model through the holder within its frozen number against the file path; the MLX
  reconstruction policy describes the pass, the operator on the card and the holder.
- **Phase 5, the final block and the report.** Both GPU trees (the base's and the final) on all four sets at the seeds
  of decision 14, plus seeds 4 and 5 of streptavidin; the final tree's CPU-only route at seed
  1 of the two judged sets; `refine3D_states` and `refine3D_auto` on the base's and the final GPU trees; the final
  tree at `nparts=0` on streptavidin and beta-galactosidase; every gate once more; the CUDA texts. Skill edits are
  proposed in the report, not applied.
  Exit: the report in the how-to's order, with the master's step per set before and after each phase, decision 17's
  steps for the Blackwell host, and the seconds of what this plan left on the host (section 4).

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/strategies/parallelization/simple_master_gpu_pass.f90` | new: the master's pass | 2, 3, 4 |
| `src/main/strategies/parallelization/simple_rec3D_exec.f90`, `simple_rec3D_service.f90` | the assembly's steps on either route; its timers; the devices from the pass | 1, 2, 3, 4 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90` | the pass's lifetime across the iteration; the model's route and timers | 1, 2, 4 |
| `src/main/strategies/parallelization/simple_postprocess_strategy.f90`, `src/main/volume/simple_vol_pproc_policy.f90` | the display's host path (if needed) | 1 |
| `src/main/strategies/search/simple_matcher_refvol_utils.f90` | the model's steps on either route; its timers | 1, 2, 4 |
| `src/main/mlx/simple_gpu_open.f90` | the route of the pass (if needed) | 2 |
| `src/main/volume/simple_rec_device.f90`, `simple_rec_device_factory.f90`, `src/main/volume/mlx/simple_rec_device_mlx.f90` | the device from the pass; the operator's finalize; the solution left in the holder | 2, 4 |
| `src/main/volume/simple_reconstructor.f90`, `simple_rec_lattice.f90` | the operator's finalize on either route; its timers | 1, 4 |
| `src/main/volume/simple_halfmap_device.f90`, `simple_halfmap_device_factory.f90`, `simple_halfmap_device_tester.f90`, `src/main/volume/mlx/simple_halfmap_device_mlx.f90` | new: the half-map port, factory, tests and device | 4 |
| `src/main/volume/simple_halfmap_diagnostics.f90`, `src/utils/filter/simple_fsc.f90` | the FSC and the correction on either route | 1, 4 |
| `src/main/volume/simple_refine3D_provenance.f90`, `src/fileio/simple_file_digest.f90` | the reference set's digests | 1 |
| `src/fileio/simple_imgfile.f90`, `src/main/image/simple_image_io.f90`, `src/main/image/simple_image_calc.f90` | the MRC writes and their statistics | 1 |
| `src/fileio/simple_syslib.f90` | the directory listing without a shell (if needed) | 1 |
| `src/main/image/simple_image_msk.f90`, `src/main/image/simple_image_bin.f90` | `automask3D`, the envelope's growth and edge | 1 |
| `src/main/volume/simple_nu_state_filter.f90`, `src/main/nu_filt/simple_nu_filter*.f90`, `src/utils/filter/simple_tent_smooth.f90` | the NU filter on either route; its timers; the host's fixes | 1, 3, 4 |
| `src/main/nu_filt/simple_nu_filter_device.f90`, `simple_nu_filter_device_factory.f90`, `simple_nu_filter_device_tester.f90`, `src/main/nu_filt/mlx/` | new: the NU port, factory, tests and device | 3, 4 |
| `src/main/image/simple_projector_device.f90`, `simple_projector_device_factory.f90`, `simple_projector_device_tester.f90`, `src/main/image/mlx/simple_projector_device_mlx.f90` | the cube from a volume or the holder | 2, 4 |
| `src/main/image/simple_image_core.f90`, `simple_image_fft.f90`, `simple_projector.f90`, `simple_ftiter.f90` | the padded path's serial passes; the Fourier addressing in loops | 1 |
| `src/main/pftc/simple_polarft_core.f90` | the master's calculator for the model | 1 |
| `src/main/mlx/simple_gpu_array_device.f90`, `src/main/mlx/mlx/simple_gpu_array_mlx.f90` | the existing holder, extended only if a volume needs it | 4 |
| `src/main/mlx/simple_gpu_traffic.f90`, `simple_gpu_budget.f90`, `simple_gpu_device.f90`, `src/main/mlx/mlx/simple_gpu_kernel_text.f90` | the master's traffic kinds and budget; the session's use by the pass, never its rules; the kernels' prefix (if needed) | 2, 3, 4 |
| `src/main/resources/simple_refine3D_demand.f90`, `simple_resource_records.f90`, `simple_resource_plan.f90` (if needed), `simple_resource_plan_tester.f90`, the size functions' owners | the master's device terms, its record's MLX peak, their checks | 1, 2, 3, 4 |
| `src/defs/simple_defs_volume.f90` and the other owning `simple_defs_<domain>.f90` (if needed) | the flow's constants | 1, 2, 3, 4 |
| `src/main/commanders/test/`, `src/main/ui/simple_test/` | the references, stand-ins, suite rows, the fixtures' replay | 0, 1, 2, 3, 4, 5 |
| `scripts/checks/mlx_seam.py`, `src/CMakeLists.txt` (if needed) | the new device folders in the seam's lists | 2, 3, 4 |
| `scripts/mlx_cuda_text.py`, `scripts/mlx_cuda_shim.cpp`, `scripts/run_mlx_qualification.sh` | the new folders and kernels' cases | 2, 3, 4, 5 |
| `AI_notes/policies/mlx_backend_policy.md`, `mlx_reconstruction_policy.md`, `mlx_reprojection_policy.md`, `NU/nonuniform_filtering_policy.md`, `resources_policy.md` | each in the phase that changes what it describes | 1, 2, 3, 4 |
| `AI_notes/specification/` (by its generators), `AI_notes/guides/blackwell_test_handoff.md`, `AI_notes/notes/README.md` | the map, the Blackwell steps, the index row | 1, 2, 3, 4, 5 |
| `AI_notes/notes/planned/gpu_master_flow_report.md` | new: the report | 5 |
| `AI_notes/notes/planned/gpu_master_flow.md` | Progress | each |

## Progress

(one entry per phase, written by the run)
