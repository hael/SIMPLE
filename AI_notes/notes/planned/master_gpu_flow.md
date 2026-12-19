# Master GPU flow: device lifetime and memory, then the master's step on the card

Status, 2026-12-19: planned, for one unattended run on the M5 Ultra (`master_gpu_flow`), awaiting the maintainer's
review. Replaces the MLX device lifetime and memory plan (`401296b3d`) and the master-flow plan (`982b00562`). Base:
SIMPLE's master at the launch and the head of mlx-fortran's `main` that SIMPLE's build fetches, both recorded in
Phase 0; no pin (ruled). Depends on: the particle flow ([`gpu_particle_flow.md`](gpu_particle_flow.md), in master)
and the fixes of [`review_gpu_distributed_dead_code.md`](review_gpu_distributed_dead_code.md) (`739a9aabc`).

Terms. The *master's step* is what the distributed `refine3D` master does between two passes of its parts: the
volume assembly (raw sums, each half's PCG operator and solve, FSC and cFAR, the mask-corrected FSC, the ML replay,
the nonuniform (NU) filter, the writes, the display, the reference set's publication) and, at the next iteration's
start, the reprojection model. The *session* (`gpu_session`) owns a GPU step's default device and allocator cache
limit. A *fit test* decides whether an allocation fits a budget. The *holder* (`gpu_array`) keeps an array one device
leaves on the card for another. G3, C3 and A0 are the layouts of section 5.

## 1. Why

Six devices set the default device and three the cache limit, each in its own order, and planning admits work the
devices refuse (Phase 1's first three cases). On the M5 the master's step is 31.7 of 76.4 s of the refine3D stages on
streptavidin and 64.9 of 99.4 s on beta-galactosidase (`739a9aabc`, G3, seed 1, `automsk=nu envfsc=yes`; records and
profile in `~/agent_runs/master_flow_probe`):

| Seconds, `REC_ASSEMBLE` groups | Streptavidin | Beta-galactosidase | Phase |
| --- | ---: | ---: | --- |
| reprojection model | 5.8 | 11.8 | 5, 6 |
| NU: candidates, objective, level loop and Potts sweeps, composition | 6.8 | 8.9 | 7 |
| NU: evidence envelope, noise level, writes | 2.0 | 8.4 | 5 |
| PCG: operator finalize | 2.3 | 6.2 | 5, 8 |
| PCG: base and ML solves (on the card today) | 2.7 | 8.1 | 6 (device made once a step) |
| PCG: solve finish | 1.2 | 2.4 | 5 |
| FSC and cFAR; mask-corrected FSC | 0.7; 0.8 | 1.6; 4.5 | 5, 8 |
| map output, display and its removal, publication, project write | 4.2 | 7.3 | 5 |
| init, solve support, operator setup, raw read and sum, trailing chain | 3.4 | 9.4 | 5 |

## 2. Contract

- `mlx=no` makes no MLX call (probes and clean-up included) and gives the base's bytes at one thread, in every phase.
  `mlx=yes` requires the GPU for supported work; an unsupported step stays on the host. The master decides one route
  for all workers; `auto` falls back only before the commitment; after it a failed worker stops the run, with no
  partial CPU replay.
- At a fixed layout Phases 1 to 5 change no result on either route.
- A step that succeeds or is refused recoverably returns the original default device and cache limit; a second step
  in the same process inherits no setting, handle or charge.
- For identical inputs planning, admission and device setup agree on every known memory limit, and an accepted plan
  passes the device's tests for its declared workload. Runtime checks and their diagnostics stay.
- From Phase 6 the master writes the same files under the same names and formats on the GPU route, their contents the
  CPU route's within section 6's numbers; a file the master writes holds exactly the array the holder keeps. The CPU
  route stays the definition of every step.
- No kernel adds atomically. A reduction over voxels is fixed-order partials combined on the host in double in a fixed
  order, so the GPU route gives the same bits in a second run and at any host team (the Potts beta included).
- Nothing of the master's flow is alive while the parts run: its devices killed, the holder released, the cache
  released and its session closed before the parts are dispatched.
- The seam (`scripts/checks/mlx_seam.py`) holds with Phase 2's rule (only a session's owner sets the device or the
  cache limit) and the backend policy's section 4 exceptions; rule 7 (no library matrix product in a device file)
  stands. Refusals are statuses and SIMPLE's errors, never `error stop`.
- A host fix may make a check cheaper, never weaker. Ports, factories, opaque arrays, the resident particle flow, the
  project owner, the numerical algorithms, the update order and the random draws are kept.
- No new command-line key, environment variable or default; `mlx` keeps its default `no`.

## 3. Decisions and rulings

1. (2026-12-19, maintainer) One run, in this order: Phase 0 the base; Phases 1 to 4 the session and the fit tests;
   Phases 5 to 8 the master's step, host first, then the GPU steps by measured size; Phase 9 the final block and the
   report.
2. (2026-12-19, maintainer) No pin, measured in blocks: control and candidate are built from one tree pair and run
   interleaved, and a number judges only its block. Identity exclusions, masks and the comparators' rules are frozen
   in Phase 0; spreads are measured in each block.
3. (2026-12-19, maintainer) The M5 works and judges; the Blackwell host is the maintainer's check after the run. The
   synthetic discrete-card cases (8 and 96 GiB) run on the M5 as fixture inputs. The report lists the Blackwell steps:
   decisions 4 to 7's tests on CUDA, the kernel cache empty and populated, `nvidia-smi` samples beside the allocator
   records, the 240-pixel native-box case behind the earlier refusal, and PfCRT (`simple_exec prg=solve3D pgrp=c1
   mskdiam=160 nparts=4 nthr=24 mlx=yes nsample=25000 nstarts=3 automsk=nu envfsc=yes`, base and final, seed 1 twice).
4. The session: a `gpu_session` with `new` and an idempotent `kill` in `simple_gpu_device`. One owner per matcher
   pass, standalone particle flow, model projection and PCG solve, and from Phase 6 one per master's step. The probe
   uses the same save and restore; route inspection never leaves a session open. Factories pass the session to the
   devices that change the cache; the numerical ports hold no runtime state; a borrower cannot end the session or
   outlive its owner. No global session, reference counter, finalizer dependency or per-batch open; the thread the MLX
   guard allows. It saves the previous device
   before selecting and the previous cap at the first change (`mlx_set_cache_limit(..., previous=...)`; zero is
   valid), closes after the last borrower has released its arrays and its work has completed, and restores the cap,
   then the device, once. Buffer-release points and the CUDA kernel cache stay. The setter has no recoverable status
   in mlx-fortran `0667bfa`: recoverable failures are tested around it, recovery from a library abort is not claimed.
5. The fit tests: checked 64-bit routines beside the allocation, on plain shapes and budget values, with no MLX call,
   device allocation or workflow import, returning the limiting term, the required and available bytes and the
   effective cache or chunk count. The device's setup and the estimator call the same routine; `gpu_budget` owns the
   share, reserve, work and cache limits. Every array Phases 6 to 8 add has one, tested at two sizes and one byte below,
   at and above each limit.
6. Scheduling stays: one part per initial lane, equal teams, the five-core rule when `nthr` is absent, the search
   order, given layouts. At readmission the route, part IDs, team and part count stay; the limits are recomputed for
   each active count from the original maximum down to one; zero feasible lanes stops before dispatch with the binding
   reason. An explicit part count bypasses planning, its devices run the same setup tests, and no estimate alone
   shrinks or vetoes it.
7. Each allocation is counted once: the master's charge beside the workers on unified memory at start-up and
   readmission; distinct peaks for the sequential projection and PCG; live objects and kept cache until released; on a
   discrete card each master step against its own budget and each worker against its concurrent share; idle resident
   contexts (0.34 GB each on the Blackwell host) in the headroom; nothing the node reading already holds counted again.
   From Phase 6 the master's peak is its largest device's plus the holder's, which lives across the assembly and the
   model.
8. Host first. Phase 5's candidates, each kept only with a measured gain and byte identity: (a) the reference set's
   re-read digests every file serially (`refine3D_provenance%new`, `read_record`, under `iteration_nu_envelope`):
   digest them in parallel, values unchanged (ruled 2026-12-19: the digest stays); (b) the model's `pftc%new` in
   `read_filter_reproject_refvols` allocates a bank, a reference memo and per-thread plans the master never uses;
   (c) the serial zero fills and scaling of `image%new`, `pad_fft` and `expand_cmat`; (d) `wmrcslices` and the header's
   `rmsd` pass; (e) `remove_iteration_displays` listing files through `execute_command_line`; (f) `automask3D`,
   `envmask3D_from_lmask`, `set_edgecc2background`, `cos_edge`; (g) `comp_addr_phys2`, `comp_addr_logi`, `get_fcomp`
   and `is_zero_dp` in scalar loops, callers named by Phase 0's profile; (h) `finish_distributed_half_job` (the
   checks, the closed-form agreement, `report_beyond_band_excess`, the diagnostics writes).
9. The master's pass, in `strategies/parallelization`, is the only construction site of the master's devices. It
   opens the route once through `open_gpu_route` and holds one session, one budget and one traffic record for the
   step, the holder and the devices (PCG, projector, half-map, NU), which borrow the session from their factories. It
   lives from the assembly to the next iteration's model, then kills the devices in reverse order, releases the
   holder, calls `release_gpu_cache` and closes the session last. The projector takes the pass's budget instead of
   `budget%largest_buffer()`.
10. (Ruled 2026-12-19) The GPU steps, each judged before the next: Phase 6, the model's padding, transform at twice
    the box and expanded cube on the card from the volume the host read and filtered, the projection unchanged, the
    polar references written as today; Phase 7, the NU filter's candidates, cross-half objective, level loop
    smoothing and comparisons, Potts beta and sweeps (eight parity colours of the 26-neighbourhood, at most six
    iterations), packing and composition, from the pair the host uploads; Phase 8, the PCG operator's finalize
    (right-hand side packing, deapodization and mask, density finalize and preconditioner, ML prior shell sums) with
    its solution in the holder, a half-map device (direct FSC, cFAR's cones, the mask correction's transforms and shell
    sums), and the NU device and the model fed from the holder.
11. On the host under any key: the raw read and sum; the PCG's scalar driver and window steps; the atomic prior;
    `automask3D` and its threshold, components, growth and edge; the NU noise level and evidence segmentation; the
    solve finish; the display; the writes and digests. The host fetches once a state what these need (the pair's
    average, the final labels) and uploads the noise level, masks and keyed phases.
12. The phase randomization uses the host's keyed draws (`FSC_PHASE_SEED` with `which_iter`, state, family), uploaded.
13. The model takes the holder only when it carries the digest of the reference set the model's guard reads
    (`spherical_fsc_valid`); otherwise, and at a first iteration, after a restart or for a missing state, it reads
    the files, which stay the definition.
14. Several states: one state at a time on the card; the holder keeps each state's halves until the model.
15. Objects, each behind a port and a factory of its owner: the pass (`strategies/parallelization`); the holder,
    existing (`mlx`); the PCG device, extended (`volume`); the half-map device (`volume`); the NU device (`nu_filt`);
    the projector device, extended (`image`).
16. Tests: a stand-in per port; a double-precision reference in test code for each new step, judged stage by stage,
    the host's routine at the same beta for the Potts sweeps. Each planted error turns a test red: the padded volume
    not centred; a Friedel mate not conjugated; a candidate filtered at the next rung; a lower candidate smoothed at its
    own radius; the tent's width off by one; a Potts colour holding two neighbours; a voxel moved finer than it entered
    the sweeps; a label off by one in the composition; the unpadded box's deapodization stencil; the preconditioner
    from the other half; a shell sum over the wrong shell; a shell index off by one in the FSC; the other half's
    transform; the mask not applied before the masked FSC; phases randomized from the wrong onset; the holder's array
    of the other half or the previous iteration.
17. CUDA: every kernel carries its text with the shared prefix (`simple_gpu_kernel_text.f90`), checked by
    `scripts/mlx_cuda_text.py` with the new folders in `DEVICE_GLOBS`; no CUDA vector type names in kernel texts.
18. mlx-fortran: Phases 1 to 4 change nothing in it; if Phases 6 to 8 need a change, the run works on an export of
    `.deps/mlx/src` through `SIMPLE_MLXF_SOURCE_DIR`, follows its gates and delivers a second diff.
19. (Ruling of 2026-12-17) The quality reference is the CPU-only route (`mlx=no`). Resolutions are the corrected FSC
    0.143 of `FINAL FSC CHECK` with the direct one beside it. The maintainer's runs at the head of 2026-12-19 show no
    quality drop on the GPU route.
20. (Ruling of 2026-12-17) No step is kept or skipped by its share: a step is kept if it is faster at equal quality,
    faster meaning a gain above 30 % in its own time.

Defaults taken without a question: the names `simple_master_gpu_pass`, `simple_halfmap_device`,
`simple_nu_filter_device` with their factories and `_mlx` devices; constants in the owning `simple_defs_<domain>.f90`;
the fixtures' iterations (one dense, one late a set, recorded in Phase 0).

## 4. Not in this plan

- The parts' preparation, partial reconstruction, residual and memos; handing the model to an in-process matcher.
- The PCG's scalar driver, the solves already on the card, the atomic prior; the NU noise level on the card.
- Moving human-only outputs off the critical path; the stage's start-up reconstruction and the final's part layout.
- The master's thread rule (`simple_master_layout.f90`); scheduler tuning; mixed lanes; CPU/GPU cap precedence;
  forwarding arbitrary child command lines; device memory shared across processes; SINGLE.
- Kernel rewrites of the particle path, library matrix products, TF32 (no `matmul` exemption, no change to
  `MLX_ENABLE_TF32`); a new CTest process.
- Files out of bounds: `src/utils/qsys/` but the three files of the table; `src/main/strategies/search/` and
  `src/main/pftc/mlx/` but in Phases 1 to 4, and `simple_matcher_refvol_utils.f90`.

## 5. Sets, layouts and blocks

- Beta-galactosidase `prg=solve3D pgrp=d2 pgrp_start=c1 nsample=1500 mskdiam=180`, streptavidin the same with
  `nsample=5000 mskdiam=85`, both `automsk=nu envfsc=yes memreport=yes`; the set's `input.simple` from
  `~/data2/agent_runs/nightly_triage/scratch/keep/real/inputs/<set>/` remapped into a fresh directory by
  `~/data/mac_project.sh` (as `~/agent_runs/master_flow_probe/run.sh`). TRPV1 from the same folder; FlhB and the
  three-state project with the particle flow's tools (`~/agent_runs/gpu_particle_flow/scratch/keep/tools/`,
  `run_flhb.sh`, `chain_p0_ms_prep.sh`), with `automsk=nu envfsc=yes` added.
- Layouts: G3 `nparts=3 ncunits=3 nthr=10 mlx=yes`; C3 the same with `mlx=no`; A0 `nparts=0 mlx=yes` without `nthr`
  or `ncunits`. Other controls: `nparts=2 ncunits=1`; `mlx=auto`; the three-state `refine3D` pass of
  `test=multistate_workflows suite=labels_prepare`; a standalone `reconstruct3D` from its saved input; a CPU job after
  a GPU job in the same process.
- Seeds through `SIMPLE_SEED`; each run's seed and generator version checked in its project afterwards
  (`adopt_run_seed` reads a stored seed only under `continue=yes`). A quiet machine: one-minute load at most 3 before a
  run, `uptime` in every log; qualification-script thread limits stay out of production runs.
- Blocks. Phase 0: G3 and C3 on beta-galactosidase at seeds 1 to 10 with seed 1 twice, on streptavidin at 1, 1, 2, 3,
  on TRPV1, FlhB and the three-state project at seed 1; A0 at seeds 1 to 10 on both judged sets; six warm G3 base/base
  pairs a set at seed 1. Phases 2 and 3: the identity controls, the seed 1 G3 pair on both sets, six interleaved G3
  base/candidate pairs a set; Phase 3 adds A0 at seeds 1 to 10 on both sets if its plans change a layout. Phases 6 to
  8: G3 as Phase 0 against the tree before the phase. Phase 0's C3 block serves every phase; Phase 9 repeats C3 at
  seed 1 on both judged sets.
- The A6000 report's exact input (53,050 particles in 233 stacks, box 224 at 1.3 Å, `pgrp=d2 mskdiam=195`) runs as a
  separate route block only if it is on the M5; otherwise it is recorded as unavailable.
- Disk (132 GB free on 2026-12-19): a run keeps its logs, `BENCH` records, FSC files and final maps with checksums,
  under `<run>/m5/<build>/<case>/<seed>/<repeat>/`; the rest goes once its numbers are taken. Free space is checked
  before each block; a block that would not fit first deletes the run's own earlier volumes.

## 6. Acceptance

- *Identity (Phases 1 to 5, fixed layout):* one part, `nthr=1 ncpus=1`, one OpenMP and BLAS thread, the same seed;
  the deterministic half-map payloads, state and update rows, sigma2 and FSC data byte for byte against the same
  backend's base, paths, identifiers, timings and resource diagnostics excluded; `simulated_workflow suite=6vxx` and a
  distributed streptavidin `solve3D` at `nparts=2 nthr=1 mlx=no`; each case run twice on the base first, only what
  the base repeats gated.
- *Measured tolerances (frozen by the phase that adds the step, at about three times the value measured on Phase 0's
  fixtures against the host's float32):* the cube, the NU costs and smoothed costs, the composed maps, the right-hand
  side and preconditioner (relative rms); the direct and corrected FSC per shell; the share of sphere voxels whose NU
  label differs from the host's after the Potts sweeps, with no voxel more than one rung away (guessed), the host's
  own one-thread/team share beside it; the bank from the holder against the bank from the same assembly's files.
  *Kept from the policies:* the PCG phantom 6e-6; the projected bank 5.8e-5 with ties at most 0.5 %.
- *Route quality (Phases 0, 4, 6 to 9):* G3 against Phase 0's C3, paired by seed, the repeat of seed 1 for noise
  only: the GPU's median and worst corrected FSC 0.143 each within one shell of the CPU's, its range at most one shell
  wider; GPU minus CPU shells by seed, the count of poorer GPU seeds and the count outside the CPU-only range (the
  backend policy's section 6 check) reported. Judged on beta-galactosidase and streptavidin; TRPV1, FlhB and the
  three-state project reported (Phase 9 judges all four `solve3D` sets).
- *Layout (Phase 3, where a layout changed):* at A0 the median and the worst direct FSC 0.143 shell each no more than
  one shell poorer than Phase 0's A0 block; paired differences and the count below direct FSC 0.5 shell 38 on
  streptavidin reported.
- *Speed:* Phases 2 and 3 need no gain; a median paired slowdown beyond the block's base/base spread is investigated
  and reported. Phase 5 keeps each fix with its measured gain. Phases 6 to 8 keep a moved step above a 30 % gain in its
  own time (the median over the judged runs), no set's whole run more than 2 % slower (guessed), Phase 8's flow
  through the holder judged as one step.
- *Records,* every G3 or A0 run: `RESOURCES_BENCH`, `QSYS_RESIDENT_BENCH` (JOB and DONE rows), `REFINE3D_BENCH_PART*`,
  `REC_ASSEMBLE_BENCH`, matched by run, stage, iteration and part; exactly one completion per expected part; every
  allocation echo matches its decision (share, batch, team, admitted count, cache cap); the chosen route of each step;
  no unintended round trips on the resident path; every peak within its charge (`allocator_peak - resident_top <=
  work_share` for matching); repeated DONE active and cached bytes within the base's range; a `-1` leaves its gate
  unverified. From Phase 6 the master's MLX peak less the holder within its share, and MLX's active memory zero before
  the parts are dispatched.
- *Guessed, so set by the run and never a stop:* the 2 %, the one rung, Phase 0's 1e-6 for the reference. One that
  blocks a gain the records show is corrected, the block rerun, both numbers reported.
- *Reported, not gated:* the final maps and FSC curves of every block with their paths; `refine3D_auto` on
  streptavidin and A0 on both judged sets in Phase 9; the master's step per set and group before and after each phase.
- *A route gap* (a judged set outside the route rule): find the earliest stage where samples, poses, losses or half
  maps diverge on the seed, replay that pass from one common input in a scratch build (`run_gpu_match`,
  `compare_match_records` against the double-precision stand-in, then the CPU search by best loss), keep the failing
  input, keep diagnostic runs out of timing.

## 7. Rules and stops

- Never reseed, hide a fallback or rerun until green. A gate that fails on the base is recorded in Phase 0 and judged
  against the base afterwards. A candidate that fails its rule is restored, recorded with its mechanism, and the run
  goes on. The file table
  guides: registry rows, help strings, `.inf` files and documents a change needs are allowed, the row added first.
- The run works on its launch snapshot; a master that moved is merged at the read. Every phase ends on a tree that
  builds, passes its gates and could be committed. Code comments cite no document, plan, decision or phase.
  Declarations are formatted with `scripts/house/align_fortran_decls.py`. The policies change in the phase that changes
  what they describe. No new dependency, test process, optimization flag or import exception.
- If Phase 2 or 3 cannot reach its exit, Phases 6 to 8 do not run; Phases 5 and 9 still do.
- Stop only for: key-off identity lost and not restorable; a gate that cannot pass on a restored tree; streptavidin or
  beta-galactosidase outside the route rule with the cause not found; a previous device or cache limit that cannot be
  restored; a pass that needs a different algorithm or a looser existing tolerance, reserve or safety factor; a seam
  exception beyond the backend policy's section 4; a change needed in MLX or mlx-c; the sets, the tools or the M5's GPU
  absent; another run editing this plan's files. A host fix that would weaken a guard is recorded, not applied.
- No ruling waives: `scripts/check_tree.sh` and the fast gate; `mlx_seam` with its plants;
  `scripts/run_mlx_qualification.sh metal` (Release and Debug with MLX) and `cpu` (Release without); `test=gpu_route`
  under `mlx=yes` and `mlx=auto` with `suite=polar_matching_device`; `unit_parallel`, `unit_reconstruction`,
  `unit_pftc_align2D3D`, `forked_process`; `lib_reconstruction` (its two plot suites fail on the M5 at any commit) and
  `lib_polar_matching suite=fill_flow_matrix` (the weight bound `extras_weight_tol`); section 6's identity; the memory
  checks; the planted errors; the CUDA texts of every phase's kernels.

## 8. Phases

- **Phase 0, the base.** Build Release with and without MLX and Debug with MLX, each into its own prefix
  (`BUILD_TESTS=ON`); run section 7's gates and record base failures. Record the commits, compiler and flags, OS, CPU
  mix, recommended working set, largest buffer, load and free space. Re-read every premise of this plan at the base.
  Test the comparators on the base against itself and with a changed byte, a missing worker record, a forced CPU
  route, a mismatched seed and a planted two-shell loss. Run section 5's Phase 0 blocks and the other controls. Split
  the master's step per set and group as section 1's table; profile the master (`sample`, as
  `~/agent_runs/master_flow_probe/prof.sh`) over one dense and one late assembly and model on each judged set, naming
  decision 8(g)'s callers. Save per set one dense and one late iteration's inputs to the operator's finalize, the FSC,
  the correction, NU and the model, with today's outputs; write decision 16's reference and judge it on them.
  Exit: the base equals itself on the identity cases; every comparator rejects its plant; the blocks complete with
  spreads; the route rule's verdict on the base; every decision 8 candidate measured; the reference within 1e-6 of the
  host's float32 (guessed); every input found or recorded absent.
- **Phase 1, the failures proven.** Extend `unit_parallel` and `gpu_route` in place, runnable with MLX compiled out
  where inputs are synthetic, with `node%new_described`, the real sizing routines and independent expected limits:

  | Case | Expected |
  | --- | --- |
  | `test_planned_children`: 112 cores, 256 GB host, 2 GB held, 150,000 particles, box 240, 8 GiB discrete card, `mlx=yes` | the base grants two lanes; PCG needs 13.18 GiB against 7 GiB: refuse before workers start, even at one lane |
  | the same, box and crop 384, full band, 96 GiB card | the base grants nine lanes; reject 4,513,324,032 lattice bytes against 4,294,967,296; a narrower band that fits passes |
  | `test_admission`, unified: 20 GB master device work beside 4 GB host and 22.5 GB a lane, headroom 60 GB | the base admits two (69.0/92.8 GB); admit one (46.5/60.0 GB); recovery to the ceiling; refusal below one lane |
  | one byte below, at and above the live, single-buffer and work limits; zero PCG cache; unknown limits; overflow; a batch across a chunk boundary | one predicate and reason in planner and setup; exact fit allowed; unknown explicit; overflow refused before wrapping |
  | lifetime: a CPU default and a distinct cache limit; overlapping view, match, preparation and insertion devices released in production and reverse order | the GPU selected through the last operation; device and cap restored after close and a second close |

  At the 112-core, 47.8 GiB fixture keep a positive 240-pixel case beside the two negative ones (the base chose 14
  lanes of eight threads). Inject a recoverable refusal after selection, after the first cap change, on partial
  construction and on load, each followed by a second job in the same process. Show sensitivity to an early device
  restore and a lost cache restore by isolated mutations where the base does not expose them.
  Exit: the three disagreements and the lifetime failures red on the base, the controls green; each test diff kept
  apart to land with its fix.
- **Phase 2, one session a GPU step.** Decision 4, with `open_gpu_route` the route and budget owner:

  | Owner | Lifetime |
  | --- | --- |
  | `matcher_gpu_pass`, `simple_strategy3D_matcher` | open before the first factory; close after the last use of held observations, partial reconstruction or not; particles dropped before the budget |
  | `gpu_ptcl_flow` | borrows the matcher's session; `new_alone` owns one; partial creation and failed loads unwound |
  | both callers of `open_model_projector` | hold the session beside traffic through `close_model_projector`; release after each model |
  | `rec3D_exec` | device and PCG cap kept through the sequential half solves; released after a failed start-up trial |
  | `run_resident_job` | one release before DONE; this job's use told apart from the process's `l_looked` history |

  Move the default-device and cache-limit writes out of the six devices; give the tests' and benchmarks' direct
  factory clients an owner; extend `mlx_seam` to reject a stray mutation or cache clear outside the owner, a plant a
  rule. No wait per particle, batch or tile.
  Exit: Phase 1's lifetime tests and the seam plants pass; identity; section 6's speed check.
- **Phase 3, one fit test from planning to setup.** Decisions 5 to 7. `simple_refine3D_demand` assembles plain
  requirements from the ports; `gpu_budget` derives each candidate's limits; setup reuses the checks on fixed layouts:
  PCG from `plan_rec_fft`'s arithmetic (padded live peak, largest buffer, resident vectors, cache clipped to the room
  left; exact fit allows zero cache; the FFT trial stays); projection and view (expanded volume, bank, largest buffer,
  tile bounds, references beside the matcher); preparation and matching (`chunk_bytes` and held-batch rounding beside
  `ptcl_prep_held_bytes`, `pftc_match_flight_bytes`, the three-to-one chunk reduction); insertion
  (`rec_insert_lattice_bytes` at the needed radius against `work_bytes()`, the full-band bound when only the box is
  known). The survey's largest buffer and kernel capability enter the allowance. Under `yes` an impossible plan is
  refused before dispatch, and adding workers never admits a master that cannot fit; under `auto` feasible GPU counts
  first, then CPU demands with the host PCG vectors; a master step that falls back alone fits its host budget. One
  evaluation serves `resource_plan%new` and `%admit`; admission reuses the device facts, refreshes host headroom and
  recomputes the shares; `describe`, `allocation`, `fill_lanes`, the JOB and the part's echo show one snapshot; a
  refusal prints role, phase, requested and available bytes for the route used. The child plan's limits reach the
  worker budget through the allocation record; the master's and the final's actual routes are recorded.
  Exit: Phase 1's tests pass; each old rule reintroduced fails its check; admission full, reduced, full, none with
  fixed part IDs; no rejected JOB sent; a synthetic node changes its admitted count without reusing start-up
  headroom; every changed layout explained in bytes and within the layout rule.
- **Phase 4, the M5 qualification of Phases 1 to 3.** The base, the tree after Phase 2 and the tree after Phase 3,
  installed side by side, through section 7's gates, the other controls of section 5 (startup and steady-state
  records, the native final to completion, a CPU job after a GPU job) and the route rule; the policies (MLX backend,
  reprojection, reconstruction, resources) describe the session and the fit tests. As a diagnostic outside the speed
  rule, replay one dense iteration at A0 and at a neighbouring part count and record concurrency, teams, pool widths,
  chunks and peaks.
  Exit: every M5 cell measured or recorded; the Blackwell cells listed open.
- **Phase 5, the master's host.** Write the timers the profile needed into `REC_ASSEMBLE` and `REFINE3D_STRATEGY`:
  `nu_rt_opt_levels` and `nu_rt_opt_potts`, the envelope (`automask3D`, segmentation, growth and edge, write), the
  model (read, filter, pad and transform, expand, project, polar and Cartesian writes), the operator's finalize, the
  solve finish, the digests; the master's MLX peak and cache in `RESOURCES` where Phase 3 left `-1`. Then decision 8's
  fixes, each judged alone.
  Exit: identity; each fix kept with its gain or restored; the timers in the records; the master's step per set before
  and after.
- **Phase 6, the pass and the model.** Decision 9's pass with the PCG device made once a step; the projector builds
  the padded, transformed, expanded cube on the card. The master's demand gains the cube and the pass.
  Exit: the tests and plants red, then green; key-off identity; the memory checks; the route and speed rules; the MLX
  backend and reprojection policies describe the pass and the cube.
- **Phase 7, the NU filter.** The NU device, Potts sweeps included, fed with the pair the host uploads; the Potts
  sweeps judged as their own step against `nu_rt_opt_potts`. The master's demand gains its terms.
  Exit: as Phase 6, with the label agreement; the NU policy describes the GPU route.
- **Phase 8, the half maps, the operator and the flow.** The PCG finalize with its solution in the holder; the
  half-map device; the NU device and the model fed from the holder under decision 13. The demand gains the holder and
  the half-map device.
  Exit: as Phase 6, with the model through the holder against the file path; the MLX reconstruction policy describes
  the pass, the operator on the card and the holder.
- **Phase 9, the final block and the report.** The base's and the final GPU trees on the four `solve3D` sets at
  section 5's seeds plus seeds 4 and 5 of streptavidin; C3 at seed 1 on the judged sets; `refine3D_states` and
  `refine3D_auto` on both trees; A0 on the judged sets; every gate once more; the CUDA texts. The report,
  `master_gpu_flow_report.md`, in the guide's order, with the Blackwell steps of decision 3 and skill edits proposed,
  not applied.
  Exit: the report; the master's step per set before and after each phase; this note's Progress complete.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/mlx/simple_gpu_device.f90`, `src/main/mlx/simple_gpu_open.f90`, `src/main/mlx/simple_gpu_budget.f90`, `src/main/mlx/simple_gpu_traffic.f90` | the session, probe, route entry, share and cache limits; the master's traffic and budget | 1, 2, 3, 6, 7, 8 |
| `src/main/mlx/mlx/simple_gpu_kernel_text.f90` | the kernels' shared prefix (if needed) | 6, 7, 8 |
| `src/main/strategies/search/simple_matcher_gpu_pass.f90`, `src/main/strategies/search/simple_matcher_gpu_ptcls.f90`, `src/main/strategies/search/simple_strategy3D_matcher.f90` | the pass's and the standalone flow's ownership, clean-up, reporting | 2, 3 |
| `src/main/strategies/search/simple_matcher_refvol_utils.f90` | the model's steps on either route; its timers | 5, 6, 8 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90`, `src/main/strategies/parallelization/simple_rec3D_exec.f90`, `src/main/strategies/parallelization/simple_rec3D_service.f90` | projection and PCG lifetime, readmission, routes; the assembly's steps and timers; the pass's lifetime | 2, 3, 5, 6, 7, 8 |
| `src/main/strategies/parallelization/simple_master_gpu_pass.f90` | new: the master's pass | 6, 7, 8 |
| `src/main/strategies/parallelization/simple_postprocess_strategy.f90`, `src/main/volume/simple_vol_pproc_policy.f90` | the display's host path (if needed) | 5 |
| `src/main/image/simple_projector_device.f90`, `src/main/image/simple_projector_device_factory.f90`, `src/main/image/simple_projector_device_tester.f90`, `src/main/image/mlx/simple_projector_device_mlx.f90` | the projector's session and fit; the cube on the card | 1, 2, 3, 6, 8 |
| `src/main/image/simple_ptcl_prep_device.f90`, `src/main/image/simple_ptcl_prep_device_factory.f90`, `src/main/image/simple_ptcl_prep_device_tester.f90`, `src/main/image/mlx/simple_ptcl_prep_device_mlx.f90` | the preparation's session and fit | 1, 2, 3 |
| `src/main/pftc/simple_pftc_device.f90`, `src/main/pftc/simple_pftc_device_factory.f90`, `src/main/pftc/mlx/simple_pftc_match_device_mlx.f90`, `src/main/pftc/simple_pftc_view_device.f90`, `src/main/pftc/simple_pftc_view_device_factory.f90`, `src/main/pftc/mlx/simple_pftc_view_device_mlx.f90` | the matching's and the view's session and fit | 1, 2, 3 |
| `src/main/pftc/simple_polarft_calc.f90`, `src/main/pftc/simple_polarft_match.f90` | match geometry and sizes (if needed) | 3 |
| `src/main/pftc/simple_polarft_mlx_tester.f90`, `src/main/pftc/simple_polarft_cont_calc_tester.f90`, `src/main/commanders/test/simple_polar_matching_bench.f90` | direct factory clients | 1, 2, 3 |
| `src/main/pftc/simple_polarft_core.f90` | the master's calculator for the model | 5 |
| `src/main/volume/simple_rec_insert_device.f90`, `src/main/volume/simple_rec_insert_device_factory.f90`, `src/main/volume/simple_rec_insert_device_tester.f90`, `src/main/volume/mlx/simple_rec_insert_device_mlx.f90` | the insertion's session and fit | 1, 2, 3 |
| `src/main/volume/simple_rec_device.f90`, `src/main/volume/simple_rec_device_factory.f90`, `src/main/volume/mlx/simple_rec_device_mlx.f90`, `src/main/strategies/parallelization/simple_rec3D_service_tester.f90` | the PCG's session and fit; the operator's finalize; the solution in the holder | 1, 2, 3, 6, 8 |
| `src/main/volume/simple_reconstructor.f90`, `src/main/volume/simple_rec_lattice.f90` | the operator's finalize on either route; its timers | 5, 8 |
| `src/main/volume/simple_halfmap_device.f90`, `src/main/volume/simple_halfmap_device_factory.f90`, `src/main/volume/simple_halfmap_device_tester.f90`, `src/main/volume/mlx/simple_halfmap_device_mlx.f90` | new: the half-map port, factory, tests and device | 8 |
| `src/main/volume/simple_halfmap_diagnostics.f90`, `src/utils/filter/simple_fsc.f90` | the FSC and the correction on either route | 5, 8 |
| `src/main/volume/simple_final_halfmaps.f90`, `src/main/strategies/search/probabilistic/simple_eul_prob_fill_flow.f90`, `src/main/strategies/search/probabilistic/simple_eul_prob_fill_tester.f90`, `src/main/commanders/test/simple_test_pftc_match_fixture.f90`, `src/main/commanders/test/simple_test_pftc_ref_fixture.f90` | final crossings, dense inputs, reference comparisons; diagnosis only | 0, 4 |
| `src/main/volume/simple_refine3D_provenance.f90`, `src/fileio/simple_file_digest.f90` | the reference set's digests | 5 |
| `src/fileio/simple_imgfile.f90`, `src/main/image/simple_image_io.f90`, `src/main/image/simple_image_calc.f90` | the MRC writes and their statistics | 5 |
| `src/fileio/simple_syslib.f90` | the directory listing without a shell (if needed) | 5 |
| `src/main/image/simple_image_msk.f90`, `src/main/image/simple_image_bin.f90` | the masks, the envelope's growth and edge | 5 |
| `src/main/image/simple_image_core.f90`, `src/main/image/simple_image_fft.f90`, `src/main/image/simple_projector.f90`, `src/main/image/simple_ftiter.f90` | the padded path's serial passes; the addressing in loops | 5 |
| `src/main/volume/simple_nu_state_filter.f90`, `src/main/nu_filt/`, `src/utils/filter/simple_tent_smooth.f90` | the NU filter on either route, its timers and host fixes; the NU port, factory, tests and device | 5, 7, 8 |
| `src/main/mlx/simple_gpu_array_device.f90`, `src/main/mlx/mlx/simple_gpu_array_mlx.f90` | the holder, extended only if a volume needs it | 8 |
| `src/main/resources/simple_node.f90`, `src/main/resources/simple_resource_demand.f90`, `src/main/resources/simple_refine3D_demand.f90`, `src/main/resources/simple_resource_plan.f90`, `src/main/resources/simple_resource_records.f90`, `src/main/resources/simple_resource_plan_tester.f90` | survey, fit, charges, admission, records; the master's device terms and MLX peak | 1, 2, 3, 5, 6, 7, 8 |
| `src/main/solve/simple_solve3D_utils.f90`, `src/main/refine3D/simple_final_rec.f90`, `src/utils/qsys/simple_allocation_record.f90` | the child plan's limits and the final's record (if needed) | 3 |
| `production/simple_private_exec_driver.f90`, `src/utils/qsys/simple_qsys_ctrl.f90`, `src/utils/qsys/simple_qsys_resident_tester.f90` | the resident release, its evidence, the JOB echo (if needed) | 1, 2, 3 |
| `src/main/mlx/simple_compute_route_tester.f90`, `src/main/mlx/simple_gpu_traffic_tester.f90` | the session's life cycle, the synthetic cases | 1, 2, 3 |
| `src/defs/simple_defs_volume.f90` and the owning defs module of a new constant (if needed) | the constants | 2, 3, 5, 6, 7, 8 |
| `src/main/commanders/test/`, `src/main/ui/simple_test/` | references, stand-ins, suite rows, the fixtures' replay | 0, 1, 2, 3, 5, 6, 7, 8, 9 |
| `scripts/checks/mlx_seam.py`, `src/CMakeLists.txt` (if needed) | the session's rule and its plants; the new device folders | 2, 6, 7, 8 |
| `scripts/mlx_cuda_text.py`, `scripts/mlx_cuda_shim.cpp`, `scripts/run_mlx_qualification.sh` | the new folders and kernels' cases | 2, 6, 7, 8, 9 |
| `AI_notes/policies/mlx_backend_policy.md`, `AI_notes/policies/mlx_reconstruction_policy.md`, `AI_notes/policies/mlx_reprojection_policy.md`, `AI_notes/policies/NU/nonuniform_filtering_policy.md`, `AI_notes/policies/resources_policy.md` | each in the phase that changes what it describes | 2, 3, 4, 5, 6, 7, 8 |
| `AI_notes/specification/` (by its generators), `AI_notes/guides/blackwell_test_handoff.md`, `AI_notes/notes/README.md` | the map, the Blackwell steps, the index row | 2, 3, 4, 5, 6, 7, 8, 9 |
| `AI_notes/notes/planned/master_gpu_flow_report.md` | new: the report | 9 |
| `AI_notes/notes/planned/master_gpu_flow.md` | Progress | each |

## Progress

(one entry per phase, written by the run)
