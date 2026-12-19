# The particle's work flows through the GPU: `prob` and `prob_neigh` in one pass over the card

Status, 2026-12-16: approved for one unattended run on the M5 Ultra (`gpu_particle_flow`). Supersedes
[`relion_gpu_practices.md`](relion_gpu_practices.md) (its run ended on 2026-12-16 and kept nothing) and the held Phase
6 of [`mlx_backend_polar_matching.md`](mlx_backend_polar_matching.md). No pinned base (ruled 2026-12-08 and
2026-12-13; this departs from `AI_notes/guides/how2write_agent_plans.md`, "Pin the base"): written against SIMPLE
`5c9de89d7` plus the loop-start guard (`ba6814dd7` on GitHub, where it has a newer parent) and mlx-fortran `6a12aae`,
the head of its `main` on GitHub that SIMPLE's build fetches (the checkout `~/src/mlx-fortran` is three commits behind
and cannot build this base); Phase 0 re-reads every premise on the two heads and records the commits it builds.
Depends on: the prototype of section 1 (validated on the M5 with four real sets: yes; several states, `geom`,
uncropped passes, CUDA: no) and the resident lanes as the local backend
([`local_backend_resident.md`](local_backend_resident.md), on the run's base; Linux, CPU and CUDA: yes; macOS: only
this launch's check, the fast gate, `test=gpu_route` and one streptavidin `solve3D` on three GPU lanes). Queue: before
[`mixed_cpu_gpu_parts.md`](../rejected/mixed_cpu_gpu_parts.md), which edits the same matcher files and whose case for CPU lanes
beside GPU lanes has to be read again afterwards, because a GPU lane gets several times faster.

Terms. A *part* is the share of the particles one worker matches in an iteration. Matching a particle scores it
against every reference at every in-plane rotation (its *rows*), keeps its likely references (its *pool*), *screens*
each pooled pair over a lattice of shifts, and *refines* the best `projs_ns` pairs. The *residual* is the particle
less its reference at the committed pose, shell by shell, from which the noise model is made. A particle's
*observation* is its cropped half transform, which the partial reconstruction inserts. *Early*, *dense* and *late*
are stages 1 and 2, 3 to 5, and 6 to 8 of `solve3D`. Losses are in nats, at the particle's temperature.

## 1. Why

On today's GPU route a particle goes in and out of the card at every step: the host prepares it, the card scores it,
the host pools it, the card screens it, the host refines it, computes its residual and inserts it. A prototype that
keeps it on the card ran whole `solve3D` jobs on the M5 (seconds, three parts of ten threads, each part a new process
in every iteration, as the local backend worked then):

| Set, particles a pass | CPU route | GPU route today | Prototype | Today over prototype |
| --- | ---: | ---: | ---: | ---: |
| Streptavidin, 5,004 (mean of 3 seeds) | 387 | 258 | 87 | 3.0 |
| Beta-galactosidase, 1,519 (mean of 3 seeds) | 259 | 204 | 134 | 1.5 |
| TRPV1, 10,000 (1 seed) | not run | 876 | 241 | 3.6 |
| FlhB, 10,000 (1 seed) | 1,730 | 837 | 272 | 3.1 |

The first two rows' controls are three-seed runs of 2026-12-15 at `9c2ca0097`; at `5c9de89d7` plus the guard seed 1
takes 236 and 200 s on today's route, ratios of 2.8 and 1.5. FlhB's CPU run is of 2026-12-13 (`d062988d`), and today's
route made 17 more late passes there than the prototype (of 6.7 s each): at equal passes its ratio is 2.7. TRPV1's two
runs made the same 110. Final resolution (FSC 0.143) agrees within a shell on the first three sets; on FlhB the
prototype ended three shells finer, which one seed does not settle.

On resident lanes, the local backend of this plan's base, seed 1 took 232 s on that day's route and 68 s on the
prototype for streptavidin (3.4 times), 176 and 113 s for beta-galactosidase (1.5 times), and 215 s on the prototype
for TRPV1. FlhB has not run on them.

| Matcher, microseconds a particle and pass, today and prototype | Early | Dense | Late |
| --- | ---: | ---: | ---: |
| Streptavidin | 80, 41 | 863, 106 | 372, 82 |
| Beta-galactosidase | 151, 125 | 815, 267 | 978, 404 |
| TRPV1 | 125, 49 | 1,179, 124 | 657, 164 |
| FlhB | 112, 63 | 999, 127 | 493, 126 |

What it taught:

- The stages had been judged one at a time, each by its share of a part's wall (1 to 12 %), and struck. The gain
  comes from joining them.
- The card's search finds lower losses than the host's. In the same passes the best pair is better by more than 1
  nat for 6 to 39 % of streptavidin's particles and 1 to 3 % of beta-galactosidase's, and worse by as much for at
  most 0.45 %. The lattice does it: it covers more of the band than the host can afford. On the host, from the
  host's own screen, the same fit gained nothing.
- Final resolution is a poor test. An angular cut-off taken from the uncropped box put rows off by up to 2.3 nats
  (rms), and the maps came out as before. Only a comparison in double precision showed it.
- The last stage hides the one before. The prototype's coarse screen leaves out two rotations when their number is
  not a multiple of eight (mask radii of 48, 52 and 58 pixels, for example); the fit that follows covers for it.

The prototype is a patch of 20 files on `5c9de89d7` plus the guard,
`~/agent_runs/gpu_flow/handover/gpu_flow_v6d.patch` (sha256 `ea3bb227…dd2c`), its build `~/agent_runs/gpu_flow/v6d`,
its log `~/agent_runs/gpu_flow/NOTES.md`; the scripts in `~/agent_runs/gpu_flow/tools` run the sets and split the
matcher's time. It is Metal only, for one state and cropped passes, up to 508 rotations, with module-level state, no
port, no budget and no tests.

## 2. Contract

- From the end of Phase 3 nothing but this crosses on the GPU route, and the traffic record of every real run shows
  it:

| Direction | What | Bytes a particle |
| --- | --- | --- |
| up | its raw image | 4 a pixel |
| up | its scalars; its keyed variates; in `geom` mode its cone | under 1 kB; 4 a reference; 1 bit a reference |
| down | each reference's drawn loss and rotation (in the early walk also its least loss) | 8 (12) a reference |
| down | its refined pairs; its refined views | 32 a pair; under 200 a view |
| down | its residual | 4 a shell |
| once a pass | references, shift lattices and noise weights up; each state's two half-set accumulators down | |

- With `mlx=no`, and wherever `mlx=auto` takes the CPU route, results are byte for byte the base's at one thread.
  The one exception is decision 12's second saving (rounding), after which the identity base is recorded again.
- Every draw stays keyed. A batch gives the same bits at one thread, at any team and in a second run: no kernel adds
  atomically. Batches, tiles and parts change float32 rounding only.
- The seam (`mlx_seam`), the checker of handle lifetimes and the memory rule (MLX's peak less the resident bytes
  within the budget's work share) hold at every exit. Refusals are statuses and SIMPLE's errors, never `error stop`.
- No new command-line key, no environment variable, and `mlx` keeps its default `no`.

## 3. Decisions and rulings

Decision 1 is the maintainer's. The others are proposed with this draft and stand unless ruled otherwise; 5, 7 and
16 are the ones to look at.

1. (2026-12-16, maintainer) More of a particle's work goes on the card, so that it flows straight through. The shift
   search of the dense stages may be redesigned for that, with discrete shifts and a quadratic fit in place of the
   continuous search, and the GPU route's search may differ from the CPU route's, which keeps `minimize_in_cell`.
   The policy's "The CPU route is the definition" becomes: the CPU route defines the model (loss, priors,
   temperatures, draws, reconstruction); the shift search is each route's own, judged by the loss it reaches.
2. The prototype is a reference, not code to copy. Its kernels, layouts and constants may be taken over; its seams,
   its `FLOW` switches and its checking code may not. Its log holds what the card punishes: a wait costs 0.2 ms, so
   nothing waits for a tile and two or three chunks of 50 to 64 MB are in flight; a kernel has 32 KiB of on-chip
   memory; a kernel input of fewer than eight numbers changes its address space.
3. The screen. A hexagonal lattice of shifts, 0.36 of a wavelength of the screen's last shell apart, at every second
   rotation. A window's last shell is the highest up to `kto` at which its lattice holds at most 96 shifts, but
   never below max(`kfrom`+1, `kto`/2); the centring disk is screened at that lowest shell. Today's three kinds
   stay: the window of radius `trs`, the centring disk, the window about the centre it finds. The pool's rule, the
   priors, the temperatures and `projs_ns` stay as they are.
4. The fit. Nine nodes half a lattice step apart about a pair's best node, at 5 to 15 grid rotations about its best
   rotation (half a period of the screen's highest angular order to either side); a least-squares quadratic whose
   step is held to 0.75 of a node; two passes with the loss's own slope and curvature at three rotations, each step
   at most half a node, the shift kept inside its window; the full loss at the end. A pair is kept where that loss
   is below its drawn row's, as today.
5. One GPU form. The new route replaces the tile route (`pftc_tile`, `simple_polarft_tiles.f90`,
   `eul_prob_fill_tiles`, the rows, screen, reference and tile engines, `GPU_FORM_*`) at the end of Phase 1, once it
   is faster on every set and covers what that route covers: several states (each state's `nper` best), passes
   cropped or not, every rotation count `magic_pftsz` returns up to 2,044 (mask radii to 325 pixels on the working
   grid). A larger one is refused by a status at the load. *Consequence:* the CUDA form of the tile route goes too,
   so from the commit until the check on the Blackwell host the NVIDIA route is unproven.
6. Paths that stay on the CPU route under any key: `prob_post_diag`, `objfun=cc`, `shift_sigma=0`, the modes `shc`
   and `snhc` with shifts, the 2D tables, `refine=cont` and the classic strategies (so also stages 1 and 2 of a
   `solve3D` with several states, which run `refine=shc`). Passes on class averages hand host-prepared arrays to the
   same device calls.
7. The neighbourhood tables. `state` mode scores every reference of every state, in place of the CPU route's coarse
   representatives and pooled cells: a pair costs 5 ns, and no likely reference is left out. The view seeds are
   drawn from the refined pairs, one keyed draw a state. In `geom` mode a reference outside the host's cone gets no
   row and no place in the pool. Without shifts (`shc`, `snhc`) the card scores and the host walks the keyed order
   with its stop rule.
8. The objects, each behind a port and a factory of the class that owns the step:

   | Object | Owner | Does |
   | --- | --- | --- |
   | the calculator's device, rewritten | `pftc` | holds references and lattices; matches a batch; residuals at given poses |
   | the preparation device | `image` | raw images to polar transforms and observations |
   | the insertion device | `volume` | observations at their poses and weights to a half set's accumulators |
   | an array holder | `mlx` | an array one device leaves on the card for another, opaque to the host |
   | the pass | `strategies/search` | owns route, budget, traffic, the order of the devices, the kept observations |

   The holder's device module is the one exception to the seam check's rule 3, with a plant of its own.
9. Memory. The card's share, less the references and the work of the chunks in flight, holds the pass's observations
   (106 kB each at box 162). Those that do not fit are prepared again from their images at the insertion, by the
   same calls, which also serve stage starts, final reconstructions and `reconstruct3D`. MLX's cache goes back at
   the end of every pass: without that a long-lived worker grew to 22 GB. A resident lane returns it before it reports
   a part done (`release_gpu_cache` in `simple_gpu_device.f90`); the run uses that release and adds a second one only
   where no lane runs the pass. The resources' estimates count all of it.
10. The residual is taken on the card, at the committed pose itself; the CPU route keeps the nearest grid rotation.
    It is judged against double precision at the same pose, not against the CPU route's.
11. On the GPU route the host makes no transform that only the CPU route's rows read (today it still transforms
    every reference).
12. Two savings found on the way serve both routes and go in first, judged alone: the table of nearest directions
    (identical), and a point group applied once to the finished grid where its operators map the lattice onto itself
    (rounding), the latter kept on the CPU route if it is faster there on the d2 sets.
13. One reference in double precision, test code by direct sums, is what the device is measured against and, behind
    the same port, the stand-in that tests the host code without a GPU. The search oracle the run `relion_gpu` wrote
    into the bench (uncommitted, in `~/agent_runs/relion_gpu/repo`) is a start. The reference compares every stage,
    not only the answer. Every stage is tested cropped (`box_crop` < `box`) and not, with one, two and three states,
    both halves, CTF `yes`, `flip` and `no`, and 224, 300, 324, 676 and 704 rotations. Each of these planted errors
    must turn a test red: the cut-off from the uncropped box; the other half's noise weights; a doubled lattice
    spacing; two rotations left out of the screen; a shift not scaled to the crop; a residual one rotation off; a
    symmetry operator dropped; an observation's slot off by one.
14. The continuous view refinement's loop moves to the card (rounds queued together, statuses read after a group) if
    its host part and its waits are at least 15 % of a late pass's matcher time on any set after Phase 3. In the
    prototype they were 24 % on TRPV1, 22 % on streptavidin and 10 % on beta-galactosidase.
    *Ruling R15 (2026-12-17) takes the condition away:* the loop is built on the card and kept if it is faster,
    whatever its share and however small the gain, because `refine3D_states` and `refine3D_auto` spend far more
    of their time there than `solve3D` does. Faster is judged on the view pass itself and on the walls of those
    two programs; their quality reference is the CPU-only route of the same tree. Where the card's loop is kept,
    the host-driven rounds leave the GPU route.
15. Every kernel carries its CUDA text. What CUDA lacks (SIMD-group reductions, the 8 by 8 matrix products) sits
    behind the prefixes' macros with a plain form. On the Mac the CUDA texts pass clang's CUDA front end and run on
    the CPU through a small shim on unit cases. That shows the text is right, not that it is fast: nothing is
    claimed for CUDA, and the report lists the steps for the Blackwell host.
16. The final block asks how often each route ends in a poorer solution. That needs many seeds of both, 24 of
    streptavidin and 10 of TRPV1, and takes about eight hours of the machine, most of it today's route. The
    several-state runs come on top: 6 to 7.5 hours each on dell2's CPU, timed here by Phase 0.
17. Blocks, as before: control and candidate built from one tree pair, run interleaved on a quiet machine (load at
    most 3 before a run, `uptime` in every log); a number judges only its block. Main layout, with `mlx=yes`:
    `nparts=3 ncunits=3 nthr=10`, its parts on resident lanes (`qsys_name=local` on this base); also one part of ten
    threads. The prototype's build is older: there `local` starts a new process for every part, so each of its runs
    carries `qsys_name=local_resident`, a name this base does not know.
18. No change in mlx-fortran is expected: the prototype needed none. If one is, the run works on an export of the
    clone SIMPLE's build keeps (`.deps/mlx/src`), through `SIMPLE_MLXF_SOURCE_DIR`, follows that library's gates and
    delivers a second diff. No repository is committed or pushed by the run.

Defaults taken without a question: the names of the run, files and types; the constants of decisions 3 and 4 in
`simple_defs_pftc.f90`; the fitted shift bounded by a disk where the CPU route's search has a square; FlhB as the
fourth set.

## 4. Not in this plan

- The CPU route's shift search: the fit on the host, started from its own screen, cost 413 against 389 microseconds
  a refined reference on streptavidin and 416 against 350 on beta-galactosidase, and was worse more often than
  better.
- The 2D tables, and the paths decision 6 leaves on the CPU route.
- Refining the whole pool in place of `projs_ns` pairs. It is cheap on the card and streptavidin's budget binds (56,
  20 and 4 % of the draws in its three dense stages commit an unrefined reference), but it changes the search on
  purpose: a run of its own.
- The master: volume assembly (54 of TRPV1's 241 s), process start and project I/O (about 44 s). With the matcher at
  half of the wall they are the next limit. Files under `src/utils/qsys/` are the resident-backend plan's.
- `memoize4polarize_oversamp`'s wrap at the last shell (a CPU fault reported on 2026-12-16): the card follows the
  host as it stands.
- Runs on the Blackwell host; PorF, PfCRT and msp1, which are not on the M5.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement and tests | builds, gates, control block, the reference against today's host code |
| 1 | result-changing on the GPU route | stage tests, plants, search rule, key-off identity, quality rule |
| 2 | result-changing on the GPU route | the same, for the neighbourhood tables; truth and several-state entries |
| 3 | identical within tolerance; residual at another pose; decision 12 on both routes | stage tests, identity, traffic, memory, quality rule |
| 4 | identical within tolerance | the view policy's tolerances, quality rule |
| 5 | measurement and documents | the final block, the seed rule, every gate once more |

## 6. Acceptance

*Measured again, against decision 13's reference, by the phase that uses it, and frozen there at about three times:*

| What | Measured on the prototype | Frozen, against double precision at the same pose, at about |
| --- | --- | ---: |
| rows, rms in nats (beta-galactosidase at shell 65) | 2e-4 (2e-3), against double precision | 6e-4 (6e-3) |
| particle preparation, relative rms below the crop's last shell | 2.7e-6, against the host's float32 | 1e-5 |
| insertion, relative rms, sums and weights | 6.2e-5, 1.8e-5, against the host's float32 | 2e-4, 6e-5 |
| residual, relative rms a particle | 5e-3 to 9e-3, against the host's at its nearest grid rotation; for poses on one, 1e-3 to 2e-3 in the median pass and 1e-2 in the worst: not settled | by Phase 3 |

- *Kept from the policy:* changed draws at most 10 in 10,000 (measured 0.4 to 1.0); the view cost's tolerances (its
  section 10). The early walk may keep another reference for as many (measured 0 to 4 in 10,000 particles).
- *Replaced in the policy,* because decision 1 ends what they compare: a dense row within 2e-6 of its largest
  distance of the host's (now the table above, in nats, which is what a draw sees); the screen's loss and width
  against the host's rows (now against the reference on the same nodes); the outcome of the refinement against the
  host's (now the search rule). No other floor moves.
- *Search rule (guessed, above the measured 0.45 %):* from the same rows, a particle's best pair is worse than the
  CPU route's by more than 1 nat for at most 1 % of particles, and for fewer than it is better. It runs on the
  fixtures and, by hand, on batches saved from real passes (`~/agent_runs/gpu_flow/runs/dump_strep`, `dump_bgal`).
- *Speed (reported; a miss is profiled once and recorded, not a stop):* microseconds a particle in each stage group
  within 1.25 of the prototype's in the same block; walls as ratios to the block's control.
- *Quality rule:* over three seeds the median resolution at FSC 0.143 within one FSC shell of the control's, and no
  seed more than one shell beyond the control's worst; where the control's own seeds span more, its span holds.
  Phases 1 to 4 judge streptavidin and beta-galactosidase by it and report TRPV1 and FlhB at one seed; Phase 5
  judges all four.
- *Seed rule, Phase 5, fixed now:* a streptavidin run is poorer if FSC 0.5 falls below shell 38 (3.6 Å), a TRPV1 run
  if FSC 0.143 falls below shell 70 (4.4 Å). The route fails if it has more poorer runs than the control at p < 0.05
  (one-sided Fisher): with 24 seeds each 5 against 0, 6 against 1 or 8 against 2; with 10 each 4 against 0 or
  6 against 1. Power: a rise from 5 % to 30 % is caught two times in three with 24 seeds; with 10 only a rise to 50 %
  is. Known so far on streptavidin: the prototype 3 poorer in 44 runs, the CPU route 1 in 20 (dell's nightly), today's
  GPU route none in 42, all of them at seeds 1 to 3. A failure stops nothing; the report then says first that the
  route is not ready.
- *Several states:* the simulated set of 80,000 particles and three states at SNR 0.05
  (`~/data2/multistate_bench/snr005_nightly_package`), scored by its `acc3.py`; five CPU runs gave four separated
  and one partial. One run a route, three if Phase 0's control takes under an hour: a lead, not a finding.
- *Identity, one thread, across builds (`test=identity`):* `simulated_workflow suite=6vxx`, the bench's
  `suite=shsrch` and `suite=identity` files, and `suite=fills` without its wall-time column.
- *Reported, not gated:* the final maps of every block, with their paths.
- *Guessed, so set by the run and never a stop:* 15 % (decision 14), 1.25, 1 %, 1 nat. One that blocks a gain the
  records show is corrected, the block rerun, and both numbers reported.

## 7. Common rules and stop conditions

- A candidate that fails its rule is restored, recorded with its mechanism, and the run goes on. The file table is a
  guide: registry rows, help strings, `.inf` files and documents a change needs are allowed, and the report lists
  every file outside the table.
- The run works on its launch snapshot and its diffs are against it; a master that moved is merged at the read.
  Every phase ends on a tree that builds, passes its gates and could be committed as it is.
- The policies change in the phase that changes what they describe. Code comments cite no document. Declarations are
  formatted with `scripts/house/align_fortran_decls.py`. No large type is a plain component, no concrete type is without
  data.
- Stop only for: key-off identity lost and not restorable; a gate below that cannot be made to pass on a restored
  tree; streptavidin or beta-galactosidase outside the quality rule with the cause not found; a change needed in MLX
  or mlx-c themselves; the sets or the M5's GPU absent.
- No ruling waives: the fast gate; `mlx_seam`; `test=gpu_route` under `mlx=yes` and `mlx=auto`;
  `lib_polar_matching`; `lib_reconstruction` (its two plot suites fail on this Mac at any commit); the identity of
  section 6; the memory rule in every GPU record; the build with `USE_MLX=OFF`; the planted errors of decision 13;
  the CUDA texts of a phase's kernels through clang and the shim at that phase's exit.

## 8. Phases

- **Phase 0, the base.** Build Release with and without MLX and run the gates. Control block in the main layout:
  today's route and the prototype's build on the four sets, three seeds and the first twice on streptavidin and
  beta-galactosidase, one seed on TRPV1 and FlhB. Make the several-state project (import, `solve2D`) and time one
  control run. Write decision 13's reference and fixtures, and decision 15's shim.
  Exit: section 1's GPU columns measured again, with spreads; the reference agrees with today's host rows, screen
  loss and residual within the MLX policy's tolerances; every input found; the number of several-state runs fixed,
  and the share of their wall that stages 1 and 2 take on the host.
- **Phase 1, the dense table.** The rewritten port with its Metal device, the stand-in, the fill that uses it,
  several states, uncropped passes, every rotation count; the host still prepares the particles. Then the tile route
  goes.
  Exit: every stage inside section 6 on fixtures and saved batches; decision 13's plants for rows, screen and fit
  red; key-off identity; quality rule; `rg` finds no `pftc_tile`, `eul_prob_fill_tiles` or `GPU_FORM_` in `src`; the
  MLX policy's sections 1, 4, 5 and 6 describe the new route.
- **Phase 2, the neighbourhood tables.** `shc`, `snhc`, `state` and `geom` through the same device calls.
  Exit: as Phase 1 for these modes. With `mlx=yes`, a key the run gives these entries: the planted poses come back
  inside the ceilings of `simulated_workflow suite=refinement_loop` (`geom` and `state`, cropped and not);
  `multistate_workflows` (`shc`, `states`, `consensus`), `cont_refine3D_1jxy` and `pose_student` pass. The refine3D
  policy says what each route scores in `state` mode.
- **Phase 3, the particle stays on the card.** In this order, each step judged before the next: decision 12's
  savings; the preparation; the insertion with the kept observations; the residual; the view device fed from the
  card; the remaining reconstructions.
  Exit: section 2's table read from the traffic records of real runs, with no particle transform fetched; the
  remaining plants red; the residual settled against double precision; a pass whose observations do not fit gives
  the same map within the insertion's tolerance (a unit test with a small budget); FlhB's final reconstruction of
  all 162,408 particles inside the memory rule; a resident lane's footprint in its last iteration within 10 % of its
  first late one's; quality rule; both MLX policies and the resources' estimates updated.
- **Phase 4, the view refinement's loop** (ruling R15: built whatever decision 14's share says). Exit: the view
  policy's tolerances; quality rule; kept if it is faster (R15, in place of "at least 5 % off a late pass on one
  set and no set 2 % slower"), otherwise restored and recorded.
- **Phase 5, the final block and the report.** In the main layout, both routes: streptavidin at seeds 1 to 24, TRPV1
  at 1 to 10, beta-galactosidase and FlhB at 1 to 3, the several-state set. Then the new route with one part, at
  seed 1. Skill edits are proposed in the report, not applied.
  Exit: the seed rule's verdict at the top of the report, whatever it is; every gate of section 7 once more; the
  report in the how-to's order, with the steps for the Blackwell host.

After the run, before a commit: the Linux gate on dell, by the session that merges it. After the commit, launched by
the maintainer: the Blackwell host's qualification, and PorF, PfCRT and msp1.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/pftc/simple_pftc_device.f90`, `src/main/pftc/simple_pftc_device_factory.f90` | the calculator's port, rewritten, and its factory | 1, 2, 3 |
| `src/main/pftc/mlx/` | the devices of the calculator and of the view cost; the tile route's engines deleted | 1, 2, 3, 4, 5 |
| `src/main/pftc/simple_polarft_match.f90` | new: the calculator's calls to its device, the shift lattices | 1, 2, 3 |
| `src/main/pftc/simple_polarft_tiles.f90` | deleted | 1 |
| `src/main/pftc/simple_polarft_calc.f90`, `src/main/pftc/simple_polarft_core.f90`, `src/main/pftc/simple_polarft_memo.f90` | the calculator's interface; its memos on the GPU route | 1, 2, 3 |
| `src/main/pftc/simple_polarft_cont_calc.f90`, `src/main/pftc/simple_pftc_view_device.f90`, `src/main/pftc/simple_pftc_view_device_factory.f90`, `src/main/pftc/simple_pftc_view_lane.f90` | the view cost fed from the card; its loop | 3, 4 |
| `src/main/pftc/simple_polarft_mlx_tester.f90`, `src/main/pftc/simple_polarft_cont_calc_tester.f90` | the devices' tests, stage by stage | 0, 1, 2, 3, 4 |
| `src/defs/simple_defs_pftc.f90` | the constants of the lattice and the fit | 1 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill_flow.f90` | new: the dense table's fill on the GPU route; in Phase 3 (ruling R14) the batch's answer for held particles (`batch_held`: the holders, their slots and the half's weights from the calculator) | 1, 2, 3 |
| `src/main/pftc/simple_polarft_access.f90` | added in Phase 3 under rulings R4 and R14: `get_ptcl_pft` stops on particles held on a device instead of reading zeros | 3 |
| `src/main/pftc/simple_polarft_corr.f90` | added in Phase 3 under rulings R4 and R14: `sigma_contrib_of_loaded_ref` stops on particles held on a device (their residual comes from the device) | 3 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill_tiles.f90` | deleted | 1 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90`, `src/main/strategies/search/probabilistic/simple_eul_prob_fill_blocks.f90`, `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90`, `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | the fill's shared stages; the profile's lines; in Phase 3 (ruling R4) the fill's use of the table of nearest directions and the profile's lines of the new steps | 1, 2, 3 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_neigh.f90` | the neighbourhood modes on the device; the view solves | 2, 3, 4 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill_tester.f90`, `src/main/strategies/search/probabilistic/simple_eul_prob_tab_tester.f90` | the tables' tests through the stand-in | 0, 1, 2 |
| `src/main/strategies/search/simple_matcher_gpu_pass.f90` | new: the pass's route, budget, traffic, devices and kept observations | 1, 2, 3, 4, 5 |
| `src/main/strategies/search/simple_matcher_gpu_ptcls.f90` | new in Phase 3 (ruling R4): the pass's particles on the card (the preparation's and the insertion's devices, the kept observations), a module of its own so that the reconstruction worker imports it without the tables | 3, 4 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90`, `src/main/strategies/search/simple_matcher_ptcl_batch.f90`, `src/main/strategies/search/simple_matcher_ptcl_io.f90`, `src/main/strategies/search/simple_matcher_pftc_prep.f90`, `src/main/strategies/search/simple_matcher_3Drec.f90` | the pass's steps on either route | 1, 2, 3, 4 |
| `src/main/strategies/search/simple_matcher_memory.f90`, `src/main/strategies/search/simple_matcher_memory_tester.f90`, `src/main/resources/simple_refine3D_demand.f90`, `src/main/resources/simple_resource_plan_tester.f90` | host and device bytes of a pass | 1, 3 |
| `src/main/strategies/search/simple_strategy3D_inplane_tester.f90` | the table of nearest directions against the search it replaces (added in Phase 3 under ruling R4) | 3 |
| `src/main/strategies/search/simple_strategy3D_alloc.f90`, `src/main/strategies/search/simple_strategy3D_srch.f90` | the table of nearest directions; in Phase 2 (ruling R4) the joint optimiser of the `refine=shift` diagnostic, which the base no longer made and without which `simulated_workflow suite=refinement_loop` stops in its first case | 2, 3 |
| `src/main/sigma2/simple_euclid_sigma2.f90` | the residual taken over from the card | 3 |
| `src/main/image/simple_ptcl_prep_device.f90`, `src/main/image/simple_ptcl_prep_device_factory.f90`, `src/main/image/simple_ptcl_prep_device_tester.f90` | new: the preparation's port, factory and tests | 3 |
| `src/main/image/mlx/` | the preparation's device | 3, 5 |
| `src/main/volume/simple_rec_insert_device.f90`, `src/main/volume/simple_rec_insert_device_factory.f90`, `src/main/volume/simple_rec_insert_device_tester.f90` | new: the insertion's port, factory and tests | 3 |
| `src/main/volume/mlx/` | the insertion's device | 3, 5 |
| `src/main/volume/simple_reconstructor.f90`, `src/main/volume/simple_reconstructor_tester.f90`, `src/main/volume/simple_rec_lattice.f90` | the point group on the finished grid; the accumulators taken over | 3 |
| `src/main/strategies/parallelization/simple_rec3D_exec.f90`, `src/main/strategies/parallelization/simple_rec3D_strategy.f90` | the reconstructions outside the matcher | 3 |
| `src/main/strategies/parallelization/simple_rec3D_service_tester.f90` | the pass whose kept observations do not fit the share (added in Phase 3 under ruling R4: the exit's unit test needs a project with particles, which this tester makes) | 3 |
| `src/main/mlx/` | the array holder (its device part in a new folder `mlx` below), the budget and traffic kinds | 1, 3, 4, 5 |
| `src/main/commanders/test/`, `src/main/ui/simple_test/` | the double-precision reference and stand-in, the bench, the suites, the key of the high-level entries | 0, 1, 2, 3, 4, 5 |
| `scripts/checks/mlx_seam.py`, `production/CMakeLists.txt` | the holder's exception and its plant; names and comments of the tile route | 1, 3 |
| `scripts/run_mlx_qualification.sh`, `scripts/mlx_cuda_text.py`, `scripts/mlx_cuda_shim.cpp` | the CUDA texts on the Mac; the last two new | 0, 1, 2, 3, 4, 5 |
| `AI_notes/policies/mlx_backend_policy.md`, `AI_notes/policies/mlx_reconstruction_policy.md`, `AI_notes/policies/3D/refine3D_policy.md`, `AI_notes/policies/3D/reconstruct3D_policy.md`, `AI_notes/policies/resources_policy.md` | each in the phase that changes what it describes | 1, 2, 3, 4, 5 |
| `AI_notes/specification/code_base_map.md`, `AI_notes/guides/blackwell_test_handoff.md`, `AI_notes/notes/README.md` | the map, the Blackwell host's steps, the index row | 1, 3, 5 |
| `AI_notes/policies/test_environment_policy.md` | the names of the suites that test the route (added in Phase 1 under ruling R4: its table named the removed tile suites) |1, 3 (Phase 3 under R4: the two matrix suites of the particle's devices) |
| `AI_notes/notes/planned/gpu_particle_flow_report.md` | new: the report | 5 |
| `AI_notes/notes/planned/gpu_particle_flow.md` | Progress | each |

## Progress

(one entry per phase, written by the run)

### Phase 0, the base (2026-12-16 and 17, M5 Ultra, unattended)

**Base and machine.** SIMPLE `27b64b4eb` with one launch difference (this plan's lane lines, uncommitted);
mlx-fortran `6a12aae` (2026-12-14), exported from the clone SIMPLE's build keeps into the run's
`scratch/keep/src_mlxf` and built by every tree from there; MLX 0.32.4 and mlx-c 0.8.0 from Homebrew; GNU Fortran
16.2.0, Apple clang 21.0.0, CMake 4.5.1; 30 cores, 96 GB. `simple_exec prg=info_machine` of the base build reports
the GPU "usable: yes, custom kernels included" (Metal). No other run's driver was on the machine. The maintainer's
machine was in use: macOS's `mediaanalysisd` took about one core in a third of the half-minute samples of the
control block; the one-minute load before every timed run was at most 3.0. Paths below are under
`~/agent_runs/gpu_particle_flow`.

**Rulings applied here for the first time.** R1 (this machine, the load recorded with every run, no build beside
another run's driver). R2 (nothing pinned: the two commits above are recorded in every frozen install,
`scratch/keep/frozen/*/commits.txt`). R3 (the control block: frozen installs, alternating). R4 (no file outside the
table's rows was needed). R5 (the numbers under "Frozen numbers" below). R8 (every run is started with
`env -u MLX_ENABLE_TF32 -u MallocNanoZone`). R12 (`test=forked_process` was not run: it is not a gate of this
plan). R6 was not used: mlx-fortran is unchanged.

**What the reading found.** The premises hold on this base, with these differences and additions:

- Decision 5 names 2,044 rotations as the largest count. `magic_pftsz` never returns 2,044: its largest value below
  2,048 is 2,040 (mask radii of 324 and 325 pixels), and it returns 2,048 from 326 on. Decision 5 is read as "up to
  2,040".
- Rotation counts that are no multiple of eight (where the prototype's coarse screen leaves two rotations out) are
  132, 140, 260, 300, 324, 364, 676, 900, 924, 972, 1,092, 1,300, 1,372, 1,404, 1,452, 1,500, 1,540, 1,620, 1,764,
  1,820 and 2,028. The fixture counts come from mask radii of 36 (224), 48 (300), 52 (324), 108 (676) and 112 (704)
  pixels on the cropped grid.
- `PROB_REFINE_STAGE` is 3, `PROB_NEIGH_REFINE_STAGE` is 6. The neighbourhood modes are the strings `shc`, `snhc`,
  `state` and `geom`, with no named constants. One state: stages 1 and 2 run `prob_neigh` in mode `shc`; several
  states: `refine=shc`. Stages 6 to 8 run mode `state`.
- The host's screen runs on the band up to max(`kfrom`+1, `kto`/2) for the window and the disk, on a polar lattice
  of step box/(4 times the band's last shell), at every rotation; the centring disk on the band up to
  max(`kfrom`+1, ceiling(box/(4 `trs`))), only where that is below the screen's. A loss on a band is normalised by
  the particle's weighted power on that band, and its temperature is taken from the same.
- The pool is taken from the drawn losses of the rows, not from their minima: the smallest leading set with 0.99
  of the mass at `prob_beta` times the particle's temperature, at least twice `projs_ns`; with several states the
  same count divided over the states.
- `minimize_in_cell` is handed the screen's rotation, the screen's shift in the reference's frame, the map's
  radial step as the half width of its box, the disk's radius (0 for a window), and exp(-least loss of the row) as
  the value to beat. A refined pair is kept when the search beat that value or when its loss is below the drawn
  row's.
- The calculator's shifts are in pixels of the uncropped box: its phase is 2 pi k s / `box`, whatever the crop.
  The planted error "a shift not scaled to the crop" is about this.
- The tile route covers several states (each state's block of the pool, each state's `nper` best) and uncropped
  passes (no code names the crop). It has no limit on the rotation count but its rows kernel's 32-bit index.
- `pftc_tile`, `eul_prob_fill_tiles`, `simple_polarft_tiles` and `GPU_FORM_` are named by twelve source files, as
  the plan says (two under `src/main/commanders/test/`, one tester in `src/main/pftc/`), by the MLX policy and by
  the plants of `scripts/checks/mlx_seam.py`; besides, eleven dated notes under `AI_notes/notes/` name
  them and are left as history.
- Passes on the device today: the dense table's rows and screen (`refine=prob` with shifts and `shift_sigma` > 0,
  `objfun=euclid`); the view cost of `prob_neigh` in modes `state` and `geom` with `cont_view=lm`; the reprojection
  model; the PCG reconstruction. A part planned by the resources takes its route from its lane, not from the key.
- The key `mlx` is taken by `test=gpu_route`, and `test=multistate_workflows` forwards it to its `refine3D` (it is
  not in that entry's UI). `simulated_workflow`, `cont_refine3D_1jxy` and `pose_student` do not take it.
- The partial reconstruction of a pass is the PCG reconstructor's walk (`accumulate_batch`): the observation is
  the tapered image's transform on a disk, the transfer function and the shift are applied as plane values, and
  each sample is spread over 27 points of the twice-padded lattice. The reconstructor's tester already holds a
  serial walk in the host's own order; the reference of this phase is independent of it.
- On the base, `unit_pftc_align2D3D` with its sub-suites in reverse order (`SIMPLE_UNIT_ORDER=reverse`) fails in
  `cavgs state match` (10 of 32 assertions; 14 with this phase's suite before it, the same sub-suite): that
  sub-suite depends on what ran before it. It is outside this plan's files and is left as found; in the gate's own
  order everything passes.
- The several-state package's `commands.sh` expects the imported project one folder deeper than this base writes
  it; the run's copy of the script reads `work/PZ05/PZ05.simple`.

**Builds and gates.** The base (`scratch/keep/src_base`, an export of HEAD plus the launch difference) in Release
with MLX, Release without MLX and Debug with MLX: no compiler warning, fast gate 15 of 15 in each
(`scratch/keep/build_base*.logs`). On the base's frozen install (`scratch/keep/runs/p0_checks/`):
`test=gpu_route mlx=yes` and `mlx=auto` pass (2,100 assertions each); `unit_pftc_align2D3D` and
`lib_polar_matching` pass; `lib_reconstruction` fails 12 assertions in its two plot suites (`fraction dose export`,
`dose filter3D`), the known failure on this Mac; without MLX `test=gpu_route` passes on the CPU route (1,655
assertions) and `test=gpu_route mlx=yes` fails 5 by design (three of the continuous view, one of the PCG
reconstruction, one of the GPU node). The base equals itself: two runs of `simulated_workflow suite=6vxx` at one
thread (1,323 and 1,325 s) are identical in all 189 files under `test=identity`; the bench's `suite=shsrch nthr=1`
file and the twelve `suite=identity` files are the same bytes; the 96 rows of `suite=fills` are the same without
the wall-time column.

**The control block** (2026-12-16 22:42 to 2026-12-17 00:36; `scratch/keep/runs/p0_control/`: `table.txt`,
`tables.md`, `chain.log`, `load_watch.log`, `gpu_records.txt`). Today's route is the base's frozen install; the
prototype is `~/agent_runs/gpu_flow/v6d` with `qsys_name=local_resident`. Three parts of ten threads on resident
lanes, `mlx=yes`, the two arms alternating, seeds 1, 1, 2 and 3 on streptavidin and beta-galactosidase and seed 1
on TRPV1 and FlhB. Section 1's first table again, in seconds:

| Set, particles a pass | GPU route today | Prototype | Today over prototype | Seed 1 twice, difference (today, prototype) |
| --- | ---: | ---: | ---: | ---: |
| Streptavidin, 5,004 (mean of 221.9, 232.0, 242.6, 252.9 and of 65.7, 68.6, 66.0, 66.2) | 237.3 | 66.6 | 3.6 | 10.1, 2.9 |
| Beta-galactosidase, 1,519 (183.4, 174.2, 183.9, 181.1 and 106.5, 104.7, 105.4, 109.7) | 180.7 | 106.6 | 1.7 | 9.2, 1.9 |
| TRPV1, 10,000 (1 seed) | 849.9 | 213.9 | 4.0 | |
| FlhB, 10,000 (1 seed) | 819.8 | 250.4 | 3.3 | |

Today's streptavidin walls rise with the number of dense passes (29, 31, 39 and 41), so their spread is passes
more than noise. FlhB's two runs differ in passes as in section 1: today's made 42 late passes of 6.35 s, the
prototype's 25; at equal passes the ratio is 2.8. TRPV1's made 110 passes each. The CPU route was not run (it
runs on dell and dell2). Final resolution, as shells at a Fourier shell correlation (FSC) of 0.5 and of 0.143 and
of the corrected curve at 0.143: streptavidin today 38-39/44-45/49-51, prototype 38-39/45/49-51;
beta-galactosidase 69-70/81-84/88-90 and 69-70/81-84/89-90; TRPV1 68/78/84 on both; FlhB today 53/59/63,
prototype 56/62/67 (three shells finer again, at one seed). By the quality rule, over seeds 1 to 3 at FSC 0.143,
the prototype is inside today's route on both judged sets: streptavidin 45, 45, 45 against 44, 44, 44, and
beta-galactosidase 84, 81, 81 against 81, 84, 81.

Section 1's second table again: the matcher's microseconds a particle and pass, today and prototype, the mean of
the runs with their range in brackets:

| Set | Early | Dense | Late |
| --- | ---: | ---: | ---: |
| Streptavidin | 76 (76-76), 38 (38-39) | 881 (820-944), 95 (89-102) | 363 (361-365), 70 (70-71) |
| Beta-galactosidase | 141 (138-143), 96 (95-97) | 769 (718-808), 226 (221-231) | 903 (894-916), 350 (339-360) |
| TRPV1 | 121, 43 | 1,160, 114 | 644, 152 |
| FlhB | 111, 58 | 994, 119 | 486, 121 |

Every record of every part of today's ten runs was read: the dense passes ran on the GPU route, the late
neighbourhood passes on it for their view cost, the early ones on the CPU route ("this pass has no GPU route"),
as the base has it; MLX's peak less the resident bytes was at most 0.31 of the budget's tile, with no breach.
The prototype has no budget and is not judged by the memory rule. The bulky outputs of the runs are deleted;
the logs, the records and the last seed's final half maps are kept in each run's folder.

**The several-state set** (`scratch/keep/multistate/`, `scratch/keep/runs/p0_ms/`). The project and its
`solve2D` were made with the base build from copies of the package's script and text files and links to its
particle stack and truth maps (`solve2D`: 11 minutes at 16 threads). The control, a copy of that project,
`SIMPLE_SEED=1 simple_exec prg=solve3D pgrp=c1 mskdiam=300 nstates=3 print_states=yes projfile=P2_05.simple
memreport=yes nparts=3 ncunits=3 nthr=10 mlx=yes` on today's route (2026-12-17 00:44 to 01:38, load 2.1 before it):
3,231 s, 85 iterations in five stages (a several-state `solve3D` ends with stage 5). Stage walls: 81, 208, 503,
669 and 1,444 s, and 326 s for the final reconstruction. Stages 1 and 2, which run `refine=shc` on the host under
any key (decision 6), take 289 s, 9 % of the wall; the three dense stages, on the GPU route today, take 2,616 s,
81 %, at 65 s an iteration against 7 s in the first two. In the last dense passes (7,500 references, band to
shell 64) a part's table fill is 112 of its 117 s, the host's shift searches; that is where the new route has
most to gain. Every dense record is on the GPU route and inside the memory rule (0.30 of the tile). The last
`states_iter` file scored by `acc3.py`: accuracy 0.904, adjusted Rand index 0.771, recalls 0.948, 0.897 and
0.815, verdict "separated", three of three states recovered. The control took under an hour, so Phase 5 runs
the set three times a route.

**The reference in double precision** (decision 13). `pftc_reference`
(`src/main/commanders/test/simple_test_pftc_ref_fixture.f90`) takes a calculator's references, particles,
transfer functions and the two noise spectra as they are and gives, by sums over shells and angles with no
transform along the rotations and no kernel of the calculator: a pair's loss at a grid rotation with the
reference shifted in its axes or the particle in its own, on the band up to any shell (the screen's loss at a
node, the fit's final loss); its row over the rotations; the keyed draw from a row; the particle's weighted
power and temperature on a band; the pool; the residual a shell at a pose. For Phase 3 the same file holds the
polar transform of a prepared image (the transform as a direct sum over the pixels, then the kernel-weighted
gather, with the host's wrap at the lattice's last column) and the insertion of an observation's plane into a
periodic lattice under a point group. The fixtures are `pftc_planted` in the same file: a calculator whose
particles are references at known rotations and shifts under their transfer functions and noise, at a chosen
box and crop, mask radius (which sets the rotation count), band, number of directions and states, and
transfer-function mode. A pose between two grid rotations is not in the reference yet: Phase 3 adds it when it
settles the residual. The stand-in behind the port is Phase 1's, with the port.

Before it judges anything the reference was judged against today's host code
(`simple_test_pftc_ref_fixture_tester.f90`): one case in the fast gate (suite `polar reference` of
`unit_pftc_align2D3D`, 19 assertions, 0.3 s) and 90 cases in `lib_polar_matching` (suite
`polar reference matrix`: 224, 300, 324, 676 and 704 rotations, cropped and not, one, two and three states,
CTF `yes`, `flip` and `no`, both halves in each; 1,080 assertions, 15 s). Largest differences over the 90 cases,
each relative to the row's largest loss or to max(1, value): rows 8.7e-8 unshifted and 1.1e-7 shifted, drawn
loss and least loss 7.5e-8, loss at a shift and rotation 8.8e-8, the screen's loss at the host's node on the
window, the disk and the centring disk 8.8e-8, residual a shell 6.1e-8; no keyed draw of 2,880 differs; the
pools are the same; the planted reference has the least loss at the planted pose for every particle. The polar
transform agrees to 6.4e-7 (relative root mean square) below the last shell and 2.9e-6 on it; the inserted sums
and weights to 4.0e-7 and 3.7e-7 without symmetry and 4.5e-7 and 3.9e-7 under d2. Two errors planted in the
reference are seen by these comparisons, and the test asserts it: the other half's noise weights, and the
reference one rotation off. The first plant showed a weakness of the first fixture: with two proportional
spectra the loss, a ratio, does not change; the planted calculators' two spectra now differ in shape.
Logs: `scratch/keep/runs/p0_ref/`, `scratch/keep/runs/p0_exit2/`.

**The CUDA texts on the Mac** (decision 15). `scripts/mlx_cuda_text.py` reads every kernel's texts and buffers
from the Fortran device sources (it evaluates the character constants and the functions that join them), wraps
the CUDA text as MLX 0.32.4 wraps it, and has two checks, both run by `scripts/run_mlx_qualification.sh` where a
clang is found. `check` is clang's CUDA front end (parse and type check, nothing compiled for a device) against
the declarations of `scripts/mlx_cuda_shim.cpp`. `run` compiles the same text as C++ against the shim's host form
and runs it one thread at a time over whole blocks with every buffer index checked, then runs the kernel's Metal
text the same way on the same inputs and compares the outputs. On today's nine kernels: all nine pass the front
end (the two first failures were the shim's: the block and thread indices declared as host variables, and
`isfinite` missing); three have unit cases (the node's probe, the rows' sums, the rows' draw) and give the Metal
text's outputs exactly. Each check fails on its planted error: an undeclared name; the draw kernel without the
guard of its index, which stops with "kernel index outside its buffer: iw[4] of 4". Logs:
`scratch/keep/runs/p0_cuda/`.

**Decisions taken under delegation.**

1. The CPU run of a CUDA text is compared with the Metal text of the same kernel on generated inputs, not with
   outputs fetched from the GPU. Fetching them needs a hook in production device code that only a test would
   call. What this cannot show is a plain CUDA form that differs from a Metal group form in a way both texts
   share on the CPU; where a kernel of Phases 1 to 3 has such a pair of forms, its unit case gets an expectation
   of its own.
2. A kernel's inputs are float32 in the script unless its table says otherwise (one today: the screen's complex
   transform). The outputs' types are read from the spec.
3. The reference's draw takes the variate in single precision, as both routes do; its weights and sums are
   double.
4. The reference-against-host tolerances: the MLX policy's 2e-6 for rows, losses, the screen's loss and the
   residual; 10 changed draws in 10,000 plus two; for the two Phase 3 pieces three times the measurement
   (below).
5. The several-state control was run once; Phase 5 runs three a route (below).
6. `test=forked_process` (ruling R12) was not run in this phase: it is not a gate of this plan and its one failure
   on macOS is known. `scripts/run_mlx_qualification.sh metal` was run whole on the working tree's build and
   passes, its two new steps included (`scratch/keep/runs/p0_qual/`).

**Frozen numbers.** Each with its origin and the runs it came from; none is taken from a first run of new code.

| Number | Value | Origin |
| --- | --- | --- |
| Reference against host: row, loss, screen loss, residual | 2e-6 of the row's largest loss or of max(1, value) | the MLX policy's tolerance; measured 6e-8 to 1.1e-7 (`runs/p0_exit2/lib_polar_matching`) |
| Reference against host: changed draws | 10 in 10,000 pairs plus 2 | the MLX policy; measured 0 of 2,880 |
| Reference against host: polar transform, relative rms | 1e-5 | three times the measured 2.9e-6 on the last shell (6.4e-7 below it); `runs/p0_ref/fast_4` |
| Reference against host: inserted sums and weights, relative rms | 1.5e-6 | three times the measured 4.5e-7 and 3.9e-7; `runs/p0_ref/fast_4` |
| CUDA text against Metal text on the host | 1e-5 of max(1, value) | guessed (float32 mathematics in two spellings); measured 0 |
| Device against reference, section 6's table | 6e-4 (6e-3) nats for rows, 1e-5 preparation, 2e-4 and 6e-5 insertion | the plan's; measured again by the phase that uses each |
| Search rule | worse by more than 1 nat for at most 1 % of particles, and for fewer than better | the plan's, guessed |
| Speed, reported | each stage group within 1.25 of the prototype's in the same block | the plan's, guessed; this block's prototype: the table above |
| Decision 14's share | 15 % of a late pass's matcher time | the plan's, guessed |
| Quality rule | median shell at FSC 0.143 within one of the control's over three seeds, no seed more than one beyond its worst; the control's own span where wider | the plan's, fixed. This block's controls: streptavidin 44, 44, 44 (45 in the repeat of seed 1), beta-galactosidase 81, 84, 81 (84 in the repeat): the control's own span on beta-galactosidase is three shells |
| Seed rule | streptavidin poorer below shell 38 at FSC 0.5, TRPV1 below shell 70 at FSC 0.143; Fisher, one-sided, p < 0.05 | the plan's, fixed |
| Memory rule today | peak less resident at most the tile; measured at most 0.31 of it | the MLX policy; `runs/p0_control/gpu_records.txt` |
| Known failures | `lib_reconstruction`: 12 assertions in two plot suites; without MLX `test=gpu_route mlx=yes`: 5; `unit_pftc_align2D3D` under `SIMPLE_UNIT_ORDER=reverse`: the sub-suite `cavgs state match` (10 assertions on the base) | `runs/p0_checks/` |
| Several-state runs in Phase 5 | three a route | the control's wall, 3,231 s, under one hour (`runs/p0_ms/`) |
| Rotation counts covered | to 2,040; 2,048 and above refused at the load | `magic_pftsz` read on this base |

**Files changed** (8): new `src/main/commanders/test/simple_test_pftc_ref_fixture.f90` and
`simple_test_pftc_ref_fixture_tester.f90`, `scripts/mlx_cuda_text.py` and `scripts/mlx_cuda_shim.cpp`; edited
`src/main/commanders/test/simple_commanders_test_class.f90` (two suites),
`src/main/ui/simple_test/simple_test_ui_class.f90` (their names in the `suite=` lists),
`scripts/run_mlx_qualification.sh` (the two CUDA text steps), and this plan. No production code. The working tree
builds in the three configurations without a warning and passes the fast gate in each
(`scratch/keep/build_repo*.logs`); on it `test=gpu_route` passes under `mlx=yes` and `mlx=auto`,
`lib_polar_matching` passes with and without MLX (1,194 and 1,167 assertions), the Debug build passes the
reference's two suites, and `mlx_seam` and `simple_check.py all` pass (`scratch/keep/runs/p0_exit2/`, after the last edit).

**Exit.**

- Section 1's GPU columns measured again, with spreads: the two tables above.
- The reference agrees with today's host rows, screen loss and residual within the MLX policy's tolerances: 90
  cases, largest difference 1.1e-7 against 2e-6.
- Every input found: the four real sets, the prototype's install and its saved batches, the several-state
  package, the tools.
- The number of several-state runs fixed, and the share of stages 1 and 2: the paragraph on that set above.

**What it means, in short.** On resident lanes the prototype is 3.6, 1.7, 4.0 and 3.3 times faster than today's
route on the four sets, a little more than section 1 had, and inside the quality rule. The measure for the new
device exists and agrees with the host to a tenth of a millionth, so a device's error will be its own. The
frozen install of the base is `scratch/keep/frozen/today_p0`; Phase 1 starts from it.

### Phase 1, the dense table (2026-12-17, M5 Ultra, unattended)

**What was done.** The dense table of `refine=prob` is filled on the card in one flow: rows with their keyed
draws, pools, the screen on hexagonal lattices and the quadratic fit, behind a new port, transcribed from the
prototype's kernels and tested stage by stage against Phase 0's reference. The tile route is removed with its
engines, fill, bench and tester code. Paths below are under `~/agent_runs/gpu_particle_flow/scratch/keep/`.

- *The port* (`simple_pftc_device.f90`): `pftc_match_device` (`load`, `match`, `describe`, `kill`), the pass's
  set-up and lattices (`pftc_match_setup`, `pftc_shift_lattice`), and `pftc_match_source`, through which the device
  asks the host for a tile's labels and terms and hands back its rows and refined pairs. The calculator holds the
  device (`adopt_matcher`, `load_matcher`, `match`; `simple_polarft_match.f90`, with the lattice rules).
- *The device* (`mlx/simple_pftc_match_device_mlx.f90`): sixteen kernels (spectra over the truncated angular
  domain, the power terms, the references' screen copy, the rows' sums and draw, the pool's sort and count, the
  copies, the screen's sums and tail, the centre, each state's best, the fit). Tiles of 64 particles of one half,
  chunks of at most 32 particles, 32 references a block, up to three chunks in flight, nothing waited for a tile.
- *The fill* (`simple_eul_prob_fill_flow.f90`): seeds on the host, one `match` a batch, the rows and the refined
  pairs taken into the table by the base's keep rule. *The pass's object* (`simple_matcher_gpu_pass.f90`): route,
  budget, traffic and which steps are on the card; `GPU_FORM_*` and `prep_pftc_device` are gone.
- *What the prototype lacked.* Several states (the pool a state, each state's best fitted, as the block fill
  divides its budget); uncropped passes; rings above 508 rotations: to 1,020 eight columns a group of the
  transforms, to 2,040 the spectra in two passes over the component pairs, the screen's quarter turn in two halves
  and the rows' draw over two halves in three passes (a row in the order of its rotations is eight runs; the
  first two passes take each half's least loss and its runs' masses, the draw is picked in the half in hand);
  a larger ring is refused by a status at the load. Metal has no 4 by 4 group matrix: it was tried first.
- *The CUDA texts.* A kernel has one text for both backends; a prefix gives Metal's group vocabulary a plain CUDA
  form (below).

**The order of work** was the notes' but for one swap: the tile route went out (step 8) and the saved batches
were checked before the block (step 7), so that the block and the frozen install are of the tree handed over.

**Decisions taken under delegation.**

1. *Lattices as the prototype's* (decisions 3 and 4): the window on the shift range at the screen's last shell
   (0.36 wavelengths, at most 96 shifts, the shell lowered to no less than half the band); the disk of the prior
   at half the band; the window again about a centre for a particle centred first, whose centring lattice is the
   host's centring map (taken at the load from `setup_shiftmaps`). A hexagonal centring lattice of this run's own
   was tried and dropped.
2. *The load is an explicit call* after the iteration's model is set (it needs the refined count), not a side
   effect of `memoize_refs`; a refused load leaves the block fill under `mlx=auto` and stops under `mlx=yes`.
3. *The refined pair's record* is eight numbers: loss, rotation, shift, table reference, width, the screen's mode
   (rotation and node packed) and the screen's loss; the last two serve the tests.
4. *Several states:* the device's unit is a particle and state: the pool a state is `min(nspace, ceil(pool /
   nstates))`, the fitted pairs a state `ceil(projs_ns / nstates)`.
5. *The work share.* A chunk must hold a whole pool on the disk's lattice (streptavidin: 544 to 592 shifts, 0.9
   to 1.1 GB), above the tile route's 1 GiB tile: the budget gained `work_bytes`, half the share between 64 MiB
   and 4 GiB (`GPU_WORK_CAP`), which the matching device counts on and the memory rule reads (the record's new
   line `match3D GPU work share (bytes)`). The planned demand of a GPU part charges the cap (`GPU work`, was `GPU
   tile` at 1 GiB). The cache's cap is still what the 1 GiB tile leaves (the view device keeps the tile): on a
   small share the work share and the cache can add up to more than the share; left for Phase 3, which touches
   the budget's kinds.
6. *One text a kernel.* `cuda_source` is `source`. The prefix (`HDR` of the device file) includes Metal's group
   matrices under `__METAL_VERSION__`; otherwise it defines the same names in plain CUDA: threadgroup memory as
   `__shared__`, the barrier as `__syncthreads`, the indices from `threadIdx` and `blockIdx`, `float2` to `float4`
   as structs, a group's reductions as warp shuffles, and `simdgroup_float8x8` as a plain form in which each of a
   warp's 32 threads holds two elements of a product and reads its operands where they lie. For it the texts lost
   their swizzles, `row_at` returns an index, and two kernels gained a guard for whole blocks (the screen copy,
   the screen's power term). The rows' kernel has two names (`simple_match_rows`, `simple_match_rows_wide`).
7. *The fixtures' references are physical.* The device keeps on each shell the angular orders an object inside
   the mask holds; random rings hold more. On the first fixture the rows were off by 8.6 nats, and on the bench's
   planted harness the fill on the device and on the stand-in differed in 3,249 of 4,320 draws. Both now take the
   transforms of 48 point scatterers inside the mask (`scatterer_rings`); Phase 0's plant test "one rotation off"
   lost its side condition that the planted reference is not always the best.
8. *A device refused where a GPU is usable fails its test* (it was a printed line: the 4 by 4 attempt passed that
   way once).

**The stages against the reference, on fixtures** (`runs/p1_step8/lib_pm3`, `gpu_yes3`; suites `polar matching
device` in `test=gpu_route` and `matching device matrix` in `test=lib_polar_matching`). The device on the GPU
against its stand-in, the port implemented by Phase 0's double-precision reference, on planted calculators: 18
cases (224, 300 and 324 rotations; cropped and not; one to three states; the three transfer-function modes
cycling; both halves in every case) and four larger rings (676, 704, 1,068 and 2,040 rotations), and the refusal
of a ring above 2,040 (mask radius 330 px). Largest over all cases: drawn losses rms 8.7e-5 nats (largest single 1.4e-4), changed draws 1
in about 10,000 pairs, every pool's size, every refined pair, its screen mode and its rotation the same, a
mode's loss 1.2e-7, its width 6.9e-4 px, the fitted losses' rms 3.9e-5 nats, a fitted shift 6.3e-6 px, MLX's peak
less the resident bytes 0.06 of the work share. At 2,040 rotations the differences are zero: the losses agree to
the float32 unit, the comparison's quantum.

The fill through the route (`fill flow` and `fill flow matrix`): on the stand-in against the block fill, a row no
search touched is the block fill's (0 changed draws of 3,002 to 11,420, loss within 1.2e-7); on the GPU against
the stand-in, one to three states: the same bytes run again and at a team of four, 0 changed draws, distances
within 1.2e-7, refined shifts 4.4e-6 px, assignments 2.9e-7, extras 5.4e-7, widths 4.9e-4 px.

**Decision 13's plants** for rows, screen and fit, all red (`test_gpu_match_plants`): in the reference the other
half's noise weights (rows) and two rotations left out of the screen at 300 rotations (screen); at the device's
load, through a test wrapper of the port and no production hook, the cut-off from the uncropped box (rows), a
doubled lattice spacing (screen) and a shift not scaled to the crop (screen and fit).

**Saved batches of real passes** (by hand, section 6; scratch only: `src_check`, `saved_batch_check.patch`,
`runs/p1_batches/run_1`). The bench's fill harness loads a batch (references, particles, transfer functions,
weights; one half; odd particles declared not yet centred, so that half search the disk's lattice and half the
window). (A) twelve particles, the fill on the GPU against the fill on the stand-in; (B) all 181 to 243
particles, the fill on the GPU against the block fill at ten threads.

| Batch | (A) rows rms, nats; other draws | (B) rows rms; other draws | (B) best pair worse, better by a nat: window; disk |
| --- | --- | --- | --- |
| strep, shell 15, 1,000 refs | 1.0e-4; 1 of 12,000 | 1.0e-4; 18 of 217,201 | 0, 42 of 116; 9, 25 of 116 |
| strep, shell 20, 2,500 | 1.0e-4; 1 of 30,000 | 1.1e-4; 38 of 562,143 | 1, 21 of 121; 3, 13 of 122 |
| strep, shell 35, 2,500 | 1.5e-4; 2 | 1.5e-4; 55 of 545,186 | 0, 2 of 116; 4, 4 of 117 |
| strep, shell 44, 2,500 | 1.8e-4; 4 | 1.7e-4; 51 of 544,192 | 1, 12 of 116; 0, 10 of 116 |
| bgal, shell 18, 1,000 | 2.1e-4; 0 | 2.1e-4; 9 of 171,538 | 0, 2 of 91; 0, 1 of 92 |
| bgal, shell 34, 2,500 | 1.5e-3; 8 | 1.7e-3; 102 of 425,182 | 0, 0 of 90; 0, 4 of 91 |
| bgal, shell 65, 2,500 | 4.0e-4; 2 | 4.4e-4; 19 of 434,638 | 0, 0 of 92; 0, 2 of 92 |

In (A) the assigned reference and rotation are the same for every particle, a refined shift within 6.7e-6 px, a
width within 4.3e-4 px. Two findings:

- *Rows.* Inside 6e-4 nats on six batches. Beta-galactosidase at shell 34 is at 1.5e-3: above 6e-4 and below the
  6e-3 the plan gives that set at shell 65, where this device measures 4.0e-4 (the prototype: 2e-4 at shells 18 to
  21, 2e-3 at 65). The draws that change stay at or below 2.7 in 10,000. No tolerance was changed; the tests'
  bound on fixtures is 6e-4.
- *Search rule.* On the window, which is what a centred particle searches, the best pair is worse by a nat for 0
  or 1 of 90 to 121 particles and better for far more: the rule holds. On the disk's lattice (0.36 wavelengths of
  half the band, decision 3 and the prototype's) it is worse for 9, 3, 4 and 0 of about 116 streptavidin particles
  (better for 25, 13, 4, 10) and for none of beta-galactosidase's. Over a whole batch of this harness that is 3.9,
  1.6, 1.7 and 0.4 % on streptavidin: above the guessed 1 % in three batches, by the disk alone. A particle is on
  the disk once in a run, before it is centred; the harness declares half of its particles so. The rule is
  guessed and no stop; the lattice was not changed here. On the synthetic fixtures the same picture: window worse
  for 0 of 24 and better for 17 to 19, disk worse for 4 to 9 and better for 2 to 7, the planted reference found by
  33 to 36 of 48 particles against the block fill's 27 to 34 (asserted: window worse no more often than better, the
  planted reference found no less often).

**The CUDA texts** (decision 15; `runs/p1_step8/cuda_check.log`, `cuda_run.log`). `scripts/mlx_cuda_text.py` now
reads a kernel where it is constructed (so one spec that serves two kernels gives two), takes the template
integers from the unit case, and treats the header's plain functions as device code, as NVRTC does.
`scripts/mlx_cuda_shim.cpp` runs a block's threads as threads of the host, one at a time, meeting at barriers and
at a group's exchanges (the warp shuffles of the CUDA reading, the group reductions of the Metal reading, whose
group matrices are whole 8 by 8 matrices there); threads that wait on each other for ever end the run; buffers
are checked views and the run is built with the address sanitizer. `check`: all 19 texts of the tree pass clang's
CUDA front end (it found one real error: CUDA refuses shared arrays of a type with a constructor). `run`: 24
unit cases, every matching kernel at each form of its template integers (16, 8 columns; one and two parts), the
CUDA reading against the Metal reading on the same inputs, largest difference 1.8e-7. Plants, all seen: an
undeclared name (front end); two kernels without the guard of their index (the sanitizer; "kernel index outside
its buffer: blk[8] of 8"); a transposed matrix read as stored in the plain form; a barrier left out. What this
does not show: that a CUDA card computes the same, or fast. Nothing is claimed for CUDA.

**Identity with the key off** (`runs/p1_identity`; the frozen install against Phase 0's runs of today's):
`simulated_workflow suite=6vxx` at one thread, `test=identity`: 189 files the same, none differing. The bench's
`suite=shsrch nthr=1` file and the twelve files of `suite=identity nthr=1` byte for byte; the 96 rows of
`suite=fills` equal without the wall-time column.

**The block** (2026-12-17 05:22 to 07:59; `runs/p1_block/`: `table.txt`, `records.txt`, `chain.log`,
`load_watch.log`). Today's route (`frozen/today_p0`) and the new one (`frozen/p1_final`) alternating, the
prototype (`~/agent_runs/gpu_flow/v6d`, `qsys_name=local_resident`) at seed 1; resident lanes; the one-minute load
at most 3.0 before every run (22 of 22); `mediaanalysisd` took one to two cores in a few of the half-minute
samples. Walls in seconds, then FSC 0.5 / 0.143 shells of the final check and the corrected shell:

| Run | Today | New | Prototype |
| --- | --- | --- | --- |
| streptavidin G3, seed 1 | 228.5; 38/45, 49 | 123.1; 39/44, 49 | 69.4; 39/44, 50 |
| seed 2 | 234.2; 38/44, 49 | 117.6; 39/44, 49 | |
| seed 3 | 253.1; 39/44, 51 | 122.3; 39/44, 49 | |
| beta-galactosidase G3, seed 1 | 173.9; 70/82, 89 | 156.0; 65/82, 88 | 104.1; 69/83, 89 |
| seed 2 | 189.1; 71/81, 89 | 155.1; 64/85, 90 | |
| seed 3 | 181.7; 70/81, 90 | 159.5; 69/84, 88 | |
| TRPV1 G3, seed 1 (reported) | 853.3; 68/78, 84 | 475.1; 68/77, 84 | (Phase 0: 213.9; 68/78, 84) |
| FlhB G3, seed 1 (reported) | 818.4; 53/59, 63 | 511.3; 38/57, 60 | (Phase 0: 250.4; 56/62, 67) |
| streptavidin G1, seed 1 | 547.9; 38/44, 50 | 211.1; 39/44, 50 | |
| beta-galactosidase G1, seed 1 | 306.5; 70/84, 89 | 225.1; 72/81, 89 | |

The dense passes, the stage group this phase moved: passes; microseconds a particle and pass in the table's fill;
in the whole matcher (`perptcl.py`):

| Run | Today | New | Prototype |
| --- | --- | --- | --- |
| streptavidin G3, seeds 1, 2, 3 | 31, 37, 41; 796, 701, 705; 937, 824, 830 | 44, 42, 39; 49, 44, 50; 182, 171, 187 | 44; 44; 89 |
| beta-galactosidase G3 | 36, 36, 41; 521, 509, 481; 797, 770, 720 | 40, 35, 37; 35, 31, 35; 285, 262, 287 | 35; 51; 226 |
| TRPV1 G3 | 36; 979; 1,173 | 31; 56; 264 | (Phase 0) 37; 52; 114 |
| FlhB G3 | 31; 863; 1,004 | 20; 125; 271 | (Phase 0) 31; 42; 119 |
| streptavidin, beta-galactosidase G1 | 44, 40; 1,573, 1,243; 1,839, 1,744 | 39, 37; 71, 64; 364, 567 | |

- *Quality rule* (three seeds, FSC 0.143 shell): streptavidin today 45, 44, 44 and new 44, 44, 44: medians equal,
  no seed below the control's worst. Beta-galactosidase today 82, 81, 81 and new 82, 85, 84: the median three
  shells better, no seed below the control's worst. The rule holds on both. Beside it: beta-galactosidase's
  FSC 0.5 shell is lower on two seeds (65 and 64 against 70 and 71) at equal or better 0.143 and corrected shells.
- *Speed, the fill of the dense passes against the prototype's in the same block:* streptavidin 49, 44, 50
  against 44 (1.11, 1.00, 1.14); beta-galactosidase 35, 31, 35 against 51 (0.69, 0.61, 0.69); TRPV1 56 against
  Phase 0's 52 (1.08): inside 1.25. FlhB 125 against Phase 0's 42 is a miss, profiled once from the BENCH records:
  the new run's stages 3 and 4 (1,000 directions) left by their plateau rule after four passes each, so 12 of its
  20 dense passes are stage 5's at 2,500 directions (1.7 to 2.2 s a part and pass) and the eight others are the
  first passes of a stage, where most particles are not yet centred and search the disk's lattice (0.34 to 0.45 s
  a part and pass; a streptavidin part is at 0.17 s in such a pass and 0.08 s later in the stage). The
  prototype's run made 31 dense passes, most of them late in stage 4 at 1,000 directions. A pass for a pass the
  numbers were not compared: the prototype's records hold no fill lines.
- *Walls as ratios to the control:* streptavidin 0.54, 0.50, 0.48; beta-galactosidase 0.90, 0.82, 0.88; TRPV1 0.56;
  FlhB 0.62; G1 0.39 and 0.73. The rest of the prototype's lead is in the stage groups of Phases 2 and 3
  (preparation, the searches, reconstruction: 12, 2 and 14 microseconds against 17, 18 and 86 on streptavidin).
- *FlhB at seed 1 ends lower* (FSC 0.5 shell 38 against 53, FSC 0.143 57 against 59), reported and not judged
  here. Its course: stage 3 left by the plateau rule in all three arms; stage 4 left by it after four passes on
  the new route (11.27, 11.27, 11.84, 11.84 A; today's run and the prototype's ran the stage out); stage 5 then
  gained faster than either (7.2 A at iteration 56 against 10.8 and 9.9); the neighbourhood stages 6 to 8, on
  today's route in this phase, ended lower. One seed; whether the early exit or the disk's lattice (finding
  above) costs resolution there is for Phase 2's block, which moves those stages, and Phase 5's seeds.
- *Memory rule and route:* in every GPU record of the ten new runs MLX's peak less the resident bytes is within the
  work share (largest 0.33 to 0.46 of it), and every `prob` record is on the GPU route (`records.txt`; the
  prototype's records lack the lines).

**Builds and gates at the exit** (`build_repo`, `build_repo_nomlx`, `build_repo_dbg`; `runs/p1_step8/rebuild5.log`
and the `*3` folders): Release with MLX, Release without, Debug with MLX: built without warnings, fast gate 15 of
15 in each. `mlx_seam` passes with its plants renamed to living modules. `test=gpu_route` with `mlx=yes` and
`mlx=auto`: 2,044 of 2,044; `test=lib_polar_matching mlx=yes`: 1,330 of 1,330 (152 s). Without MLX
`test=gpu_route` 1,640 of 1,640 and `mlx=yes` fails five assertions by design, the same five as in Phase 0. The
fast gate takes 15.5 s in Release (12 before) and 65 s in Debug (38): the contract's five scenarios each build a
planted calculator in a process of their own. `rg` finds no `pftc_tile`, `eul_prob_fill_tiles` or `GPU_FORM_`
in `src`. `test=lib_reconstruction` fails 12 of 4,806 assertions, the base's own twelve of Phase 0 ("fraction
cFAR: default plot retained" in two suites); `test=lib_polar_matching` without MLX 1,098 of 1,098;
`scripts/run_mlx_qualification.sh metal` passes whole on the working tree's build (`runs/p1_exit/`).

**Frozen numbers** (R5; none from the first run of the code it judges):

| Number | Value | Origin |
| --- | --- | --- |
| Device against reference, rows | rms 6e-4 nats; changed draws 10 in 10,000 plus 2 | the plan's; measured 8.7e-5 and 1 in 10,655 (`lib_pm3`) |
| pools, refined pairs, modes, rotations | none differing | measured 0 |
| a screen mode's loss, width | 4e-7 of max(1, loss); 3e-3 px | three times 1.2e-7 and 6.9e-4 (`runs/p1_step3/matrix_1`) |
| the fit's loss, shift | rms 1e-4 nats; 2e-5 px | three times 3.9e-5 and 6.3e-6 (same) |
| Fill on the GPU against fill on the stand-in | distance, assignment, extras 2e-6; refined shift 2e-5 px; width 3e-3 px | measured 1.2e-7, 2.9e-7, 5.4e-7, 4.4e-6, 4.9e-4 in `runs/p1_step8/fillm_3`, frozen in the journal before the judging run |
| Work share's cap | 4 GiB | a chunk of the disk's lattice on streptavidin, 0.9 to 1.1 GB, three in flight and two tiles' rows; largest use in the block 0.46 |
| Largest ring | 2,040 rotations (the largest `magic_pftsz` gives below 2,048) | the kernels' 32 KiB of on-chip memory in two parts |
| CUDA reading against Metal reading on the host | 1e-5 (Phase 0's) | measured 1.8e-7 |

**Open, for the phases that follow.**

- The disk's lattice and the 1 % clause of the search rule (finding above); FlhB's course at seed 1.
- Beta-galactosidase's rows at shell 34 (1.5e-3 nats).
- The fill's set-up still makes the host's shift maps on the flow route (`setup_shiftmaps` in
  `eul_prob_fill%new`; `fill shift row work (bytes)` in the record is allocated and unused there but for the
  centring lattice, which the load takes from it).
- The budget's cache cap still counts the tile, not the work share (decision 5 above).
- The policy's sections 7 and 8 report the tile route (marked so); section 7 wants this block's numbers once the
  report exists.
- Proposed, not applied (the skills are edited only on request): `simple-main-pftc` and
  `simple-main-strategies-probabilistic` should name the matching device (the port's calls and their order, the
  fixtures' physical references, the suites `polar match`, `polar device`, `fill flow`), and
  `simple-main-strategies-search` the pass's object.

**Files changed.** New: `src/main/pftc/simple_polarft_match.f90`, `simple_polarft_match_tester.f90`,
`mlx/simple_pftc_match_device_mlx.f90`; `src/main/strategies/search/probabilistic/simple_eul_prob_fill_flow.f90`;
`src/main/strategies/search/simple_matcher_gpu_pass.f90`; `src/main/commanders/test/simple_test_pftc_match_fixture.f90`.
Deleted: `src/main/pftc/simple_polarft_tiles.f90`, `mlx/simple_pftc_device_mlx.f90`, `_tile_mlx`, `_rows_mlx`,
`_refs_mlx`, `_joint_inpl_screen_mlx`; `probabilistic/simple_eul_prob_fill_tiles.f90`;
`commanders/test/simple_test_pftc_host_device_fixture.f90`. Changed: the port and its factory; the calculator
(`simple_polarft_calc.f90`, `_core`, `_memo`); `simple_defs_pftc.f90`; the fill's base, its block route (one
call), the profile's lines (`simple_eul_prob_tab_utils.f90`), the fill's tester; the matcher and its batch module;
the budget and its test (`src/main/mlx/`); the demand estimate (`simple_refine3D_demand.f90`); the device
tester (`simple_polarft_mlx_tester.f90`); in the test folders the reference fixture (the stand-in's needs, the
scatterer rings), the bench and its high-level entry, the suite tables and the test UI; `scripts/mlx_cuda_text.py`,
`mlx_cuda_shim.cpp`, `checks/mlx_seam.py`; `production/CMakeLists.txt` (a comment);
`AI_notes/policies/mlx_backend_policy.md` (sections 1, 4, 5, 6; a line on 7 and 8) and
`AI_notes/policies/test_environment_policy.md` (a row of the file table added for it under R4: its table named the
removed suites); this plan.

**Exit.** Every stage is inside section 6's numbers on the fixtures; on the saved batches all but
beta-galactosidase's rows at shell 34 and the search rule's 1 % clause on the disk's lattice (both findings
above, neither a stop). Decision 13's plants for rows, screen and fit are red. Identity with the key off holds.
The quality rule holds on streptavidin and beta-galactosidase. The three names are gone from `src`; the policy's
sections 1, 4, 5 and 6 describe the new route. The install is frozen as `frozen/p1_final` (Phase 2's
phase-start build); `scratch/keep/phase1_start/` holds the tree this phase started from. No job of the run is
left running.

**What it means, in short.** The dense table costs 31 to 56 microseconds a particle and pass on the card where
today's route takes 480 to 980, the prototype's figure on three of the four sets, with the answers of the
double-precision reference stage by stage, several states, uncropped passes and rings to 2,040 rotations, which
the prototype did not have. A streptavidin run is twice as fast as today's; the neighbourhood passes, the
preparation and the reconstruction, still today's, now hold most of the time.

### Phase 2, the neighbourhood tables (2026-12-17, M5 Ultra, unattended)

**What was done.** The neighbourhood table of `refine=prob_neigh` is filled through the matching device's calls of
Phase 1 in its four modes, and four high-level test entries take the key `mlx`. Paths below are under
`~/agent_runs/gpu_particle_flow/scratch/keep/`.

- *The port gained two things and no call.* A negative variate marks a pair that is not scored (it gets no row and
  no place in a pool: `geom`'s cone). A pass that refines no pair (`nper` 0) is one of rows alone: its tiles name no
  lattice, nothing is screened or fitted, and `take_rows` also hands over every pair's least loss over the
  rotations (`shc` and `snhc` without shifts: the stop rule of the walk compares with the current pose's least
  loss).
- *The table* (`simple_eul_prob_tab_neigh.f90`): `neigh_match_form` says which form a pass takes, `load_match` loads
  the pass, `fill_tab_match_range` fills a batch. *Walk* (`shc`, `snhc`, no shift search): the card scores every
  reference of every state, the host walks each particle's keyed order over the card's rows with the CPU route's
  stop rule and bound, and keeps the references the CPU route keeps. *Flow* (`state`; `geom` without the view
  solves): rows, pools, screens and fits as in the dense table; the candidates are the refined pairs that beat
  their row and the rows within 18 tempered units of the best (the prototype's cut, `NEIGH_MATCH_ROW_CUT`); under
  `cont_view` the refined pairs alone, which seed the view solves. `geom`'s cone is computed by the routine the
  host's fill uses (`cone_members`, taken out of `evaluate_cone`) and handed over as pairs without a row.
- *The pass's object* loads either table (`matcher_gpu_pass%load_match`); the matcher asks `neigh_match_form`.
- *The key `mlx`* for `simulated_workflow suite=refinement_loop` (and the entry's `solve3D` step),
  `multistate_workflows`, `cont_refine3D_1jxy` and `pose_student`: each hands the key it was given to the aligning
  programs it runs; without the key their command lines are those of the base. The test UI lists the key for the
  four.

**Decisions taken under delegation.**

1. *What stays on the CPU table under `mlx=yes`:* a neighbourhood pass that is not `objfun=euclid`; `state` and
   `geom` without a shift search or off the map path (the device's screen is the search); `geom` under `cont_view`
   (it scores nothing: the view solves start from the cone's nearest views); `shc` and `snhc` with a shift search
   (the CPU walk refines inside the walk). A refused load leaves the CPU table under `mlx=auto` and stops under
   `mlx=yes`, as for the dense table.
2. *`state` mode scores every reference of every state* (decision 7); the pairs refined a particle and state are
   `npeaks_inpl`. The view solves' grid state is the state of the least drawn row.
3. *The cone as the sign of the variate,* not as bits of its own: the rows' kernels read the variate already, so
   the port and the tile's traffic keep their shape. The pool's count is capped by the references with a row in
   every state.
4. *The least losses come only in a pass of rows alone:* no other pass reads them.
5. *Rows longer than 4,096 references a state.* `pose_student` under `mlx=yes` (20,000 directions) ended in Metal's
   compiler: the pools' sort held a whole row in a group's on-chip memory. A hole of Phase 1's device as well. The
   sort now takes chunks of at most 4,096 references and the count merges the chunks (the lower place first of
   equals, as one sort gives); a pool holds at most 4,096 references a state (`PFTC_POOL_STATE_CAP`, the port's;
   the reference caps the same; inert up to 4,096 directions); more than 65,536 directions are refused at the load.
6. *A repair of the base, needed to run an exit entry* (ruling R4; the file table's row of
   `simple_strategy3D_srch.f90` gained Phase 2). `simulated_workflow suite=refinement_loop` stops in its first
   case, `refine=shift`, on the base and on the CPU route (`runs/p2_entries/loop_base`, `loop_lldb/lldb.log`): the
   diagnostic solves one pair jointly with an optimiser that `strategy3D_srch%new` makes only when `inpl_cont` is
   `yes`, whose default 2a8a3a9ba turned to `no`. `new` now makes it for `refine=shift` too: one condition; no
   other mode's objects change, and key-off identity holds.
7. *How the key travels.* In `cont_refine3D_1jxy` and `pose_student` as a dummy argument (`mlx_route`); in
   `multistate_workflows` as module state (`mlx_routes`) beside `states_cont_view` and `states_pose_policy`, which
   that entry's helpers share already. A name ending in `_mlx` in a host file is refused by the seam check, hence
   the names.

**The stages against the reference, on fixtures** (`runs/p2_gates/lib_polar_matching`, `gpu_route_yes2`;
`runs/p2_s1`, `runs/p2_s2`). The device on the GPU against the stand-in, in the two new forms, one to three states
at 224 rotations and two states on a ring in two parts: *rows alone*, drawn losses rms at most 3.6e-5 nats, no
changed draw, every pair's least loss within 1.25e-4 nats, no pair refined; *pairs without a row* (a third of each
particle's references), none with a row on one side only, none refined, pools and fits as before. *Rows of 4,200
references* (the chunked sort): no particle with another pool, rows rms 3.5e-5 nats, 2 other draws of 16,798 (also
run once with pairs without a row and with two states, 8,400 references: the same; `runs/p2_s2/matrix_4`; one case
of two particles stays in the matrix, which takes 177 s, 122 before).

The fill through the route (`fill flow`, one case in the fast gate; `fill flow matrix`): *walk*, `shc` and `snhc`,
one and two states, on the stand-in against the CPU table: the kept references are the CPU route's (none on one
side only of 288 to 1,028), no changed draw, losses within 1.2e-7; on the GPU against the stand-in the same
references and rotations. *`state`*, GPU against stand-in: refined shifts within 4.4e-6 px, widths 4.9e-4 px; the
planted reference is the best candidate for 34 and 36 of 48 particles, for 14 and 13 on the CPU table (which
searches three peaks' cells). *`geom`*: no candidate outside the CPU route's cone, the same sets.

**Plants** (`test_gpu_match_plants`, with Phase 1's five): in the stand-in's record every pair scored where a third
get no row (seen as pairs with a row on one side only), and the drawn loss given as the least (the least losses
leave their bound). Written after the block; the frozen install of the block lacks these two test cases and nothing
else (`frozen/p2_final`; the tree handed over is `frozen/p2_exit`).

**The entries with the key** (`runs/p2_entries`; each first without the key, on the CPU route, exit 0; then
`mlx=yes`, exit 0, every aligning pass on the GPU route by its log):

| Entry | CPU route | `mlx=yes` |
| --- | --- | --- |
| `simulated_workflow suite=refinement_loop` (after decision 6's repair) | 1,180 checks pass | 1,180 pass; 20 passes on the device |
| its ceilings, box 64 and cropped to 44: `geom` with shifts | shift 0.067, 0.074 px of 0.2; rotation 0.70, 0.85 deg of 1.25 | 0.074, 0.078; 0.70, 0.88 |
| `state` with shifts | 0.125, 0.133 px; 0.80, 1.01 deg | 0.104, 0.126; 0.80, 0.99 |
| `geom` and `state` without shifts (CPU table on both routes, decision 1) | 0.70, 0.85 deg | 0.70, 0.85 |
| `multistate_workflows suite=shc`, `states`, `consensus` | pass | pass (18, 11 and 77 passes on the device) |
| `cont_refine3D_1jxy` | pass | pass |
| `pose_student` | pass | pass (after decision 5) |

**`state` mode, every reference scored** (decision 7; scratch only: `state_pool_check.patch`, `build_check2`,
`runs/p2_pool`; G3, seed 1). For every committed particle of the late passes the instrument asks whether the
committed reference lies in a cell the CPU route would have pooled from the same rows (the three best cells a state
and the current pose's; on these sets a cell is one direction of 1,000). Streptavidin: 2,850 of 80,064 commits
outside (3.56 %): 8.4 % in the first late pass, falling to 0.8 % in the sixteenth. Beta-galactosidase: 206 of 42,532
(0.48 %; 0.1 to 0.9 % a pass, 28 passes). The least drawn row is never outside (it is a peak by definition where
cells are single directions). So one commit in 30 on streptavidin and one in 200 on beta-galactosidase takes a
reference the CPU route does not search. The two runs ended at 38/44, 51 and 70/81, 90.

**The block** (2026-12-17 09:56 to 12:38; `runs/p2_block/`: `table.txt`, `records.txt`, `chain.log`,
`load_watch.log`). Today's route (`frozen/today_p0`) and the new one (`frozen/p2_final`) alternating, the prototype
at seed 1; the one-minute load at most 2.99 before every run (22 of 22). Outside load: `mediaanalysisd` in a third
of the half-minute samples; another session of the maintainer's (`~/agent_runs/gpu_push`) compiled at 10:32 (between
runs; the next run waited 940 s for the load) and at 11:41 to 11:43 (the end of TRPV1's new run), and one Python
process took a core from 11:56 to 12:29 (FlhB's and streptavidin's one-part runs). Walls in seconds, then FSC 0.5 /
0.143 shells of the final check and the corrected shell:

| Run | Today | New | Prototype |
| --- | --- | --- | --- |
| streptavidin G3, seed 1 | 228.4; 38/44, 50 | 102.6; 38/44, 51 | 70.4; 39/44, 49 |
| seed 2 | 248.2; 38/45, 49 | 101.8; 39/45, 49 | |
| seed 3 | 253.0; 39/44, 51 | 104.7; 38/44, 50 | |
| beta-galactosidase G3, seed 1 | 183.6; 70/81, 89 | 127.6; 70/83, 88 | 108.3; 70/81, 90 |
| seed 2 | 184.4; 72/81, 90 | 132.8; 69/83, 90 | |
| seed 3 | 183.4; 71/81, 88 | 134.2; 70/84, 88 | |
| TRPV1 G3, seed 1 (reported) | 868.3; 68/78, 84 | 447.5; 68/78, 84 | (Phase 0: 213.9; 68/78, 84) |
| FlhB G3, seed 1 (reported) | 836.4; 53/59, 63 | 403.5; 57/63, 68 | (Phase 0: 250.4; 56/62, 67) |
| streptavidin G1, seed 1 | 534.6; 38/44, 49 | 184.8; 38/44, 49 | |
| beta-galactosidase G1, seed 1 | 307.0; 70/81, 89 | 172.6; 70/81, 88 | |

The stage groups this phase moved: passes; microseconds a particle and pass in the table's fill; in the whole
matcher (`perptcl.py`):

| Run | Today | New | Prototype |
| --- | --- | --- | --- |
| *early*, streptavidin G3, seeds 1, 2, 3 | 40 each; 17, 17, 17; 79, 77, 77 | 40; 18, 16, 18; 78, 78, 78 | 40; 5; 38 |
| beta-galactosidase G3 | 40; 37, 37, 36; 143, 144, 141 | 40; 15, 14, 13; 123, 123, 121 | 40; 10; 102 |
| TRPV1, FlhB G3 | 40; 26, 20; 121, 111 | 40; 17, 18; 112, 113 | (Phase 0) 40; 4, 4; 43, 58 |
| *late*, streptavidin G3 | 16 each; 209, 207, 207; 369, 367, 363 | 16; 17, 16, 17; 168, 174, 170 | 18; 18; 71 |
| beta-galactosidase G3 | 27, 26, 24; 313, 311, 317; 901, 919, 920 | 23, 24, 27; 52, 41, 37; 641, 664, 642 | 24; 43; 357 |
| TRPV1, FlhB G3 | 34, 42; 325, 292; 667, 497 | 36, 24; 44, 34; 434, 245 | (Phase 0) 33, 25; 39, 26; 152, 121 |
| streptavidin, beta-galactosidase G1 | 16, 28; 519, 929; 897, 2,125 | 20, 24; 52, 110; 401, 1,240 | |

- *Quality rule* (three seeds, FSC 0.143 shell): streptavidin today 44, 45, 44 and new 44, 45, 44: equal seed by
  seed. Beta-galactosidase today 81, 81, 81 and new 83, 83, 84: the median two shells better, no seed below the
  control's worst. The rule holds on both. Beta-galactosidase's FSC 0.5 shell, lower on two seeds in Phase 1's
  block, is now 70, 69, 70 against 70, 72, 71.
- *Speed, the late fill against the prototype's:* streptavidin 17, 16, 17 against 18 (0.94, 0.89, 0.94);
  beta-galactosidase 52, 41, 37 against 43 (1.21, 0.95, 0.86); TRPV1 44 against Phase 0's 39 (1.13): inside 1.25.
  FlhB 34 against Phase 0's 26 (1.31), another block's number.
- *Speed, the early fill: a miss,* profiled once from the BENCH records (`runs/p2_s2/strep_c`, part 1): streptavidin
  18, 16, 18 against 5, beta-galactosidase 15, 14, 13 against 10, TRPV1 and FlhB 17 and 18 against Phase 0's 4. A
  pass of 1,671 particles takes 0.06 s over 500 references and 0.12 s over 1,000; the device's match is 0.028 and
  0.065 s of it (32 tiles, about 33 library calls a tile), the rest the host's keyed order, walk and candidate
  lists, as many thread-seconds as the CPU table's whole early fill on streptavidin (17). Not chased: the group is
  18 of 78 microseconds of an early pass and 2 to 3 s of a streptavidin run; a correction would need the block
  again. Open for Phase 3, which moves the rest of the early pass.
- *Walls as ratios to the control:* streptavidin 0.45, 0.41, 0.41; beta-galactosidase 0.69, 0.72, 0.73; TRPV1 0.52;
  FlhB 0.48; G1 0.35 and 0.56. What the prototype still leads by is Phase 3's: preparation, the view solves'
  host part and reconstruction (late streptavidin: 18, 40 and 62 microseconds against 11, 2 and 10).
- *FlhB at seed 1,* which ended lower in Phase 1's block (38/57), ends at 57/63 against today's 53/59 and the
  prototype's 56/62 of Phase 0. One seed; its dense passes are 32 now (20 then), at 52 microseconds.
- *Memory rule and route:* in every GPU record of the ten new runs MLX's peak less the resident bytes is within the
  work share (largest 0.33 to 0.45 of it), and every `prob` and `prob_neigh` record is on the GPU route (today's
  runs: 120 `prob_neigh` records each on the CPU table, 40 with one part).

**Builds and gates at the exit** (`build_repo`, `build_repo_nomlx`, `build_repo_dbg`; `runs/p2_s2/rebuild2.log`,
`runs/p2_gates`): Release with MLX, Release without, Debug with MLX: built without warnings, fast gate 15 of 15 in
each (18 s in Release, 77 s in Debug, with another session's runs on the machine). `mlx_seam` and the declaration layout pass.
`test=gpu_route` with `mlx=yes` 2,052 of 2,052 in Release and Debug (`mlx=auto` 2,048 of 2,048 before the two
plants); `test=unit_pftc_align2D3D` 10,151; `test=lib_polar_matching mlx=yes` 1,585 of 1,585. Without MLX
`test=gpu_route` 1,640, `mlx=yes` the same five failures by design, `lib_polar_matching` 1,142.
`test=lib_reconstruction`: the base's own 12 failures in its two plot suites, the same counts as in Phase 0.
The CUDA texts: `check` 19 kernels, `run` 26 unit cases (the rows' cases with negative variates, the pools' with
infinite losses, and the chunked sort and count at 32 references a chunk over 44 directions), every plant seen.
Not run: `scripts/run_mlx_qualification.sh` whole (its two CUDA steps were run by their commands).

**Identity with the key off** (`runs/p2_identity`; `frozen/p2_final` against Phase 0's runs of today's):
`simulated_workflow suite=6vxx` at one thread, `test=identity`: 189 files the same, none differing. The bench's
`suite=shsrch nthr=1` file and the twelve files of `suite=identity nthr=1` byte for byte; the 96 rows of
`suite=fills` equal without the wall-time column. This covers the CPU table's `evaluate_cone` through
`cone_members` and decision 6's condition.

**Frozen numbers** (R5):

| Number | Value | Origin |
| --- | --- | --- |
| A pair's least loss, device against reference (a pass of rows alone) | 4e-4 nats | three times the 1.25e-4 measured in `runs/p2_s1/matrix_3`, a run without a bound on it; frozen in the journal before the judging run |
| A candidate row's distance from the best | 18 tempered units (`NEIGH_MATCH_ROW_CUT`) | the prototype's |
| A pool's references a state at most | 4,096 (`PFTC_POOL_STATE_CAP`) | what a group's 32 KiB of on-chip memory sorts |
| The other bounds | Phase 1's | unchanged |

**Open, for the phases that follow.**

- The early fill's host half (above), and the 33 library calls a tile in a pass of rows alone.
- `shc` and `snhc` with a shift search, `geom` under `cont_view` and the modes without a shift search stay on the
  CPU table (decision 1); no production stage of `solve3D` uses them (its records: every pass on the GPU route).
- A refusal above 65,536 directions has no test (the fixture would be the largest of the suite).
- Phase 1's open points stand but FlhB's course: the disk's lattice and the search rule's 1 % clause,
  beta-galactosidase's rows at shell 34, the fill's unused shift maps, the cache cap, the policy's sections 7 and 8.
- Proposed, not applied: `simple-main-strategies-probabilistic` should say that the neighbourhood table has a
  device form (`neigh_match_form`, what each form scores, the candidates' rule) and `simple-main-commanders` that
  the four entries take `mlx`.

**Files changed in this phase.** The port (`simple_pftc_device.f90`), the calculator's match calls
(`simple_polarft_match.f90`), the device (`mlx/simple_pftc_match_device_mlx.f90`), its tester
(`simple_polarft_mlx_tester.f90`); the fill (`simple_eul_prob_fill_flow.f90`), the neighbourhood table
(`simple_eul_prob_tab_neigh.f90`), the fill's tester; the pass's object and the matcher
(`simple_matcher_gpu_pass.f90`, `simple_strategy3D_matcher.f90`); `simple_strategy3D_srch.f90` (decision 6); in the
test folders the two fixtures, the bench, and the entries `simple_commanders_test_highlevel_refinement_loop.f90`,
`_workflow`, `_msworkflows`, `_cont`, `_pose`; the test UI (`simple_test_ui_highlevel.f90`);
`scripts/mlx_cuda_text.py`; `AI_notes/policies/3D/refine3D_policy.md` (what each route scores in the neighbourhood
modes) and `AI_notes/policies/mlx_backend_policy.md` (sections 1 and 4); this plan (the file table's row of
`simple_strategy3D_srch.f90`).

**Exit.** The four modes run through the device's calls and agree with the reference on the fixtures inside
section 6's numbers; the walk keeps the CPU route's references; the plants for the two new forms are red. With
`mlx=yes` the planted poses come back inside the ceilings of `simulated_workflow suite=refinement_loop` (`geom` and
`state`, cropped and not), and `multistate_workflows` (`shc`, `states`, `consensus`), `cont_refine3D_1jxy` and
`pose_student` pass; all pass on the CPU route. Identity with the key off holds. The quality rule holds on
streptavidin and beta-galactosidase. The refine3D policy says what each route scores in `state` mode. The install
of the block is `frozen/p2_final`, that of the tree handed over `frozen/p2_exit` (Phase 3's phase-start build);
`scratch/keep/phase2_start/` holds the texts this phase started from. No job of the run is left running.

**What it means, in short.** Every pass of a `solve3D` run now fills its table on the card. A late pass's fill
costs 16 to 52 microseconds a particle where today's takes 207 to 325, the prototype's figure, and a run takes
0.41 to 0.73 of today's wall at the same resolution on three seeds of two sets; TRPV1 and FlhB halve. What is left
between this route and the prototype is on the host: the preparation, the view solves' host part and the
reconstruction, which are Phase 3.

### Phase 3, the particle stays on the card (2026-12-17, M5 Ultra, unattended)

**What was done.** On a pass whose table is matched on the card, a particle's raw image goes up once; its polar
transform, its transfer magnitude and its observation are made there and stay there; the match, the view solves
and the residual read them where they are; the pass's half-set sums are made there and come down once. The
reconstructions outside a matcher pass insert through the same calls. Paths below are under
`~/agent_runs/gpu_particle_flow/scratch/keep/`.

- *An array left on the card* (`simple_gpu_array_device.f90`, `mlx/mlx/simple_gpu_array_mlx.f90`): what one device
  hands another without a fetch. The seam's rule 3 gained one exception (any class's device file may import the
  holder's folder; a host file, a port or a factory may not), with two plants.
- *The preparation* (`simple_ptcl_prep_device.f90`, its factory, `image/mlx/simple_ptcl_prep_device_mlx.f90`): six
  kernels (noise normalisation, crop with shift and transfer sign, soft mask, rings with the host's 3 by 3 stencil
  and its wrap at the last shell, power a shell, taper), chunks of at most 64 particles, three in flight.
- *The insertion* (`simple_rec_insert_device.f90`, its factory, `volume/mlx/simple_rec_insert_device_mlx.f90`): three
  kernels (planes, a gather a voxel in blocks of 8 by 8 by 4, the fold over the lattice's operators);
  `reconstructor%insert_setup`, `insert_poses`, `add_device_accum`.
- *The flow* (`simple_matcher_gpu_ptcls.f90`, `gpu_ptcl_flow`): owns both devices, the batch in hand and the kept
  observations; `matcher_gpu_pass` owns one (`load_particles`, `drop_particles`); `rec3D_worker_exec` takes the
  pass's or makes its own (`new_alone`: `reconstruct3D`, stage starts, final reconstructions).
- *The residual on the card*: at a grid pose from the matching device (`residuals`, kernel `simple_match_resid`),
  after a view solve from the view device at the committed pose (`polarft_cont_calc%residuals_many`);
  `euclid_sigma2%residual_pose` and `take_residual`.
- *Nothing fetched*: the calculator's held state (`set_ptcls_held`: norms from the powers; host readers of a
  particle's transform stop), a tile's terms made by a kernel from the holders (`simple_match_terms`), the view
  device loaded from the holders (`load_held`).
- *Decision 12*: `closest_direction` (a table of the directions' normals) and, on the CPU route,
  `reconstructor%apply_lattice_ops`.
- *The estimates* (`refine3D_part_demand`, `l_card`): a part on the card has no host walk, planes or records; the
  half lattice that comes down on the host, the insertion's work on the device.
- Eleven new kernels carry their CUDA text and a unit case (`scripts/mlx_cuda_text.py`: 30 kernels, 37 cases).

**The steps, each judged before the next** (G3, seed 1, control = the frozen tree before the step; `runs/p3_<tag>/`
`table.txt`, `records.txt`, `chain.log`; load at most 3 before each run; no memory-rule breach in any record):

| Step (frozen install) | Key-off identity against Phase 0's files | streptavidin: wall s; FSC 0.5/0.143 shells, corrected | beta-galactosidase |
| --- | --- | --- | --- |
| 1a nearest directions (`p3_s1`, `runs/p3_s1`) | identical (189 files, the bench's files, fills) | 108.6 -> 100.2; 38/44, 50 -> 39/44, 50 | 137.4 -> 124.4; 69/82, 90 -> 70/83, 88 |
| 1b lattice operators on the finished grid, CPU route, C3 (`p3_s2`) | identical (6vxx's group has no operator on the lattice) | 392.0 -> 401.2 (16 -> 18 late passes); 38/44, 49 both; reconstruction 76 -> 51 (dense), 72 -> 29 (late) us a particle and pass | 240.5 -> 207.2; 66/84, 88 -> 69/85, 89; 148 -> 97, 301 -> 154 |
| preparation and insertion on the card, transforms fetched back (`p3_s5`, `runs/p3_s5c`) | identical | 86.6 -> 76.8; 38/44, 51 -> 36/43, 47 | 111.8 -> 106.4; 69/83, 90 -> 71/81, 90 |
| reconstructions outside the matcher (`p3_s6`) | (final tree's, below) | 76.4 -> 75.2; 36/43, 48 -> 36/42, 45 | 114.1 -> 115.1; 70/81, 90 both |
| residual at grid poses (`p3_s7`) | | 75.0 -> 73.3; 36/42, 45 -> 36/43, 47 | 113.2 -> 105.1; 70/81, 90 -> 71/81, 88 |
| residual at view poses (`p3_s8`) | | 75.8 -> 75.2; 37/43, 48 -> 37/44, 45 | 118.6 -> 107.8; 72/81, 90 -> 70/84, 89 |
| nothing fetched on a pass without view solves (`p3_s9`) | | 77.3 -> 69.6; 36/42, 44 -> 39/44, 51 | 113.3 -> 104.9; 72/81, 90 -> 70/81, 89 |
| the view device fed from the card (`p3_s10`) | | 66.9 -> 66.0; 38/44, 51 -> 39/44, 50 | 104.0 -> 114.5; 70/81, 89 -> 71/84, 89 |
| records, cache release (`p3_s11`) | | 63.6 -> 64.0; 38/44, 50 -> 38/44, 52 | 100.3 -> 119.6 (22 -> 33 late passes; a pass 364 -> 353 us a particle); 69/84, 89 -> 70/81, 88 |

The pairs of `p3_s6` to `p3_s11` ran without their own identity run (they change the GPU route's code alone); the
final tree's identity covers them. During the chains a `solve3D` of another directory (`~/agent_runs/gpu_push`, not
a driver) ran on the machine for some minutes; the chain waited for the load (900 s before `p3_s7c`'s control).

**A loss found on the way, and what was done about it.** With `p3_s5` streptavidin ended two shells lower (36 or 37
at FSC 0.5 against 38 or 39) and stayed there through `p3_s8`; `p3_s9` brought it back. Nine runs of nine with the
transforms fetched back to a table gathered on the host end low; fourteen of fourteen with nothing fetched, or with
the host's own transforms in the calculator, end at 38 to 39/44. The diagnostics (scratch tree `src_check2`,
`runs/p3_diag/`, nothing of them in the diff):

| Run | What | streptavidin |
| --- | --- | --- |
| `d2_no`, `d2_yes`, `crop_no`, `crop_yes` | `reconstruct3D` of a finished run's project, host against card, box 128 and cropped to 88 | the same FSC shells; half maps within 2.0e-6 to 2.9e-6 |
| `A_nokeep_strep` | no observation kept (every insertion prepares again) | 38/44, 51 |
| `E_half_strep` | after every kept-path half, the same half prepared again | 416 halves within 3.4e-7 (sums), 1e-7 (weights); 39/44, 49 |
| `U1_s11_strep`, `U2_s11_strep` | `p3_s11` as it is, twice | 38/44, 50 twice |
| `F_fetch_strep`, `G_fetch_half_strep` | the fetch path forced on in the final tree | 36/42, 44 and 36/42, 45; the insertion's halves still within 3.4e-7 |
| `H_hostover_strep`, `F2_shell_strep` | the fetch path, then the host's own chain written over the calculator's particles | 39/44, 51 and 39/45, 51 |

So the insertion and the kept observations are right, and the loss is in a host table fed from the fetched copy.
The fetched transforms equal the host's on every shell to 2.5e-6 in 1,103 of 1,195 batches; the other 92 hold one
particle (10014, stored shift -13.5, 14.9 pixels) whose top shells differ by up to 20 %. One particle does not
explain two shells, and the held path reads the same device arrays and is healthy: **the cause was not found.**
The fetch path was therefore taken out (decision 6 below): the tree handed over has no code that feeds a host
table from the card, and the runs of the block below judge the tree as it is.

**Decisions taken under delegation.**

1. *Each particle's power a shell comes down* (4 bytes a shell): an addition to the contract's table. The
   calculator's norms and the temperatures need it once no transform comes back.
2. *The preparation and the insertion were wired into the matcher together and judged by one pair.* The host's
   insertion reads the records the host's preparation makes; the card's preparation alone would have had to fetch
   them back. Each device was judged against the reference on its own first.
3. *Decision 12's second saving is an opt-in of the caller* (`set_sym(pgrpsyms, .true.)`, then
   `apply_lattice_ops`), with every reader of the accumulators stopping while the operators are pending; the
   matrix-free operator and every existing test keep the replication. Kept on the CPU route: faster on both d2
   sets (table above). *The identity base stands:* the identity entries run 6vxx, whose group has no operator on
   the lattice, so `p3_s2` equals Phase 0's files; a run under c2, c4, d2, d4, t or o now differs from the base's
   by float32 rounding (`test_lattice_operators`: at most 5.5e-5 on the sums, of o; bound 1.6e-4).
4. *A finding on the way:* SIMPLE's symmetry matrices are off the lattice by up to 5.6e-7, so a sample at a
   window's rounding boundary takes another window under the stored operator than under the exact permutation
   (2e-4 to 3e-4 at a handful of voxels of a 16-pixel fixture). The device and `apply_lattice_ops` use the exact
   permutation; the reference does where an operator is on the lattice; the device is held against the host's walk
   only where the group has no such operator.
5. *The residual, settled* (decision 10): against the cost in double precision at the same pose the device is
   within 2.0e-7 at a grid pose and 2.1e-7 at a view pose (relative rms a particle). The host's residual at its
   nearest grid rotation is within 3.4e-7 on a grid rotation and off by up to 1.4e-2 between rotations (offsets of
   0.37 to 0.5 of a grid step): that is the CPU route's own distance from the committed pose, not the device's.
6. *The particles go on the card only in a pass whose table is matched there.* A pass whose table the host fills
   (`shc` and `snhc` with shifts, `shift_sigma=0`, `geom` under `cont_view`, `objfun=cc`, a table load refused under
   `mlx=auto`) prepares, records and inserts on the host as before this phase; its view solves read the host's
   copy as in Phase 2. Reason: the loss above. `gpu_ptcl_flow` lost `host_copy` and `fetch_batch`; the port's
   `fetch` now serves the device's tests alone.
7. *The view rounds still cross:* a round's entries go up (21 numbers an entry, counted under `candidate pairs`)
   and its sums come down (`view cost sums`). They are decision 14's subject and are not in the contract's table;
   their bytes are in the table below.
8. *Steps `p3_s6` to `p3_s11` without a key-off identity run of their own* (see above).
9. *The room test* (`test_obs_without_room`) lives in `simple_rec3D_service_tester.f90` (row added, R4): it needs
   a project with particles on disk. "Small budget" is another tenant of the share (`hold_resident`), not a
   smaller device.
10. *Rows added to the file table* (R4): `simple_eul_prob_fill.f90`'s group and
    `simple_strategy3D_inplane_tester.f90` (the table of nearest directions and its test),
    `simple_matcher_gpu_ptcls.f90`, `simple_rec3D_service_tester.f90`, `test_environment_policy.md` for Phase 3.
    Under ruling R14 (2026-12-17, after the driver's file check stopped the phase at its first status): rows for
    `simple_polarft_access.f90` and `simple_polarft_corr.f90` (one stop each for a host reader of held particles),
    and Phase 3 on the row of `simple_eul_prob_fill_flow.f90` (`batch_held`). Nothing else was reopened.

**The devices against the reference, on fixtures** (`runs/p3_gates/gpu_route_yes`, `lib_polar_matching`; first runs
without bounds in `runs/p3_s3/prep_measure`, `p3_s4/ins_measure2`, `p3_s7/resid_measure`, `p3_s8/view_measure2`,
`p3_s10/gpu_route`, `p3_s12/room_chunks_unfixed`):

| What | Measured | Bound |
| --- | --- | --- |
| nearest direction from the table against the search (c1, d2, c2 grids of 500 to 2,500; 4,000 poses, the directions, mirrors, the pole) | the same direction for every pose | identical |
| polar transform, device against reference, below the last shell; on it | 4.1e-7 to 5.7e-7; 1.1e-6 | 1e-5 (the plan's); 4e-6 |
| observation; transfer magnitude (largest difference); power a shell | 2.3e-7 to 4.9e-7; 1.6e-5 to 4.6e-5; 8e-7 to 1.3e-6 | 1.5e-6; 1.5e-4; 4e-6 |
| the reference against the host's chain: polar transform; observation cropped, uncropped | 6.7e-7 to 1.2e-6; 3.3e-7, 8.7e-6 | 4e-6; 3e-5 |
| insertion, device against reference, sums and weights (c1, c2, d2, c3, o; 600 poses) | 6.7e-6 to 7.8e-6; 1.6e-6 to 5.6e-6 | 2.5e-5; 1.7e-5 (the plan's 2e-4, 6e-5) |
| insertion against the host's walk, no lattice operator | 1.1e-6 to 2.0e-6; 0.5e-6 to 1.3e-6 | 6e-6; 4e-6 |
| held observations against handed ones | the same bits | 1e-6 |
| lattice operators on the finished grid against every operator walked (CPU route) | 5.5e-5; 7.7e-6 (o; the others below 1e-5) | 1.6e-4; 2.4e-5 |
| residual at a grid pose; at a view pose, against the cost in double precision | 2.0e-7; 2.1e-7 | 6e-7; 6.5e-7 |
| the host's residual on a grid rotation; between rotations (reported) | 3.4e-7; up to 1.4e-2 | 1.1e-6; none |
| a tile matched from held particles against the same handed over (576 rows) | 0 other draws, drawn losses 2.1e-5 nats rms, the same pools and pairs | 6.5e-5 nats |
| a pass that kept one batch of four against one that kept all (384 particles, batches of two chunks), maps | 7.2e-7 | 2.2e-6 |
| CUDA reading against Metal reading, 37 unit cases | at most 7.5e-8 | 1e-5 |

Every bound was frozen at about three times a first run without bounds, before the run that judged it (R5); the
journal has each with its time. **Plants, all red:** an operator left out of the fold (sums 0.59, weights 0.40;
CPU route 0.19 to 0.70), a plane's slot off by one (1.4), the residual one rotation off (at least 1.0e-2 against
6e-7), the seam's two holder plants, the CUDA texts' planted names, transposed matrix and missing barrier. A fault
the fixtures had missed was found by the first wired pass and given a test: the planes kernel read held (complex)
observations with a float stride (`test_held_observations`).

**The entries with the key** (`runs/p3_s12/entries/entries.txt`, the final tree): `gpu_route mlx=yes` 2,122 of
2,122; `simulated_workflow suite=refinement_loop` 1,180 pass with the key and without; `cont_refine3D_1jxy`,
`pose_student`, `multistate_workflows suite=states` and `suite=shc` pass with the key. No host reader of a held
particle stopped.

**The block** (2026-12-17 18:49 to 21:44; `runs/p3_block/`: `table.txt`, `records.txt`, `traffic.txt`,
`footprint.txt`, `chain.log`; today = `frozen/today_p0`, new = `frozen/p3_final`, prototype = `~/agent_runs/gpu_flow/v6d`
with `qsys_name=local_resident`; seconds; FSC 0.5/0.143 shells, corrected shell):

| Run | Today | New | Prototype |
| --- | --- | --- | --- |
| streptavidin G3, seed 1 | 225.7; 38/44, 50 | 68.8; 39/44, 49 | 72.2; 38/44, 50 |
| seed 2 | 252.6 (a); 39/44, 49 | 72.4; 39/44, 49 | |
| seed 3 | 255.2; 38/44, 49 | 67.7; 39/44, 50 | |
| beta-galactosidase G3, seed 1 | 175.0; 69/84, 88 | 112.3; 70/84, 89 | 112.5; 66/81, 90 |
| seed 2 | 168.8 (b); 70/81, 90 | 111.9; 69/84, 88 | |
| seed 3 | 197.9; 71/81, 88 | 108.9; 69/81, 88 | |
| TRPV1 G3, seed 1 (reported) | 864.8 (c); 68/78, 84 | 220.7; 68/77, 82 | (Phase 0: 213.9; 68/78, 84) |
| FlhB G3, seed 1 (reported) | 821.3; 53/59, 63 | 264.5; 55/62, 65 | (Phase 0: 250.4; 56/62, 67) |
| streptavidin G1, seed 1 | 558.5; 38/44, 51 | 85.7; 39/44, 50 | |
| beta-galactosidase G1, seed 1 | 298.0; 70/81, 89 | 120.8; 70/82, 90 | |

Outside load (another directory's `solve3D` runs, `~/agent_runs/gpu_push`, not a driver; `host_probe` printed this
run alone): (a) overlapped them (load 27 at its end); the next run waited 1,340 s for the load; (b) started at load
3.43 after the 30 minutes' wait; (c) ended at load 24. The other runs started at a load of at most 3. Their
resolutions are not touched by load; those three walls are.

Microseconds a particle and pass (`perptcl.py`), passes; preparation; fill; reconstruction; the matcher's time:

| Run | Today | New | Prototype |
| --- | --- | --- | --- |
| *early*, streptavidin G3, seed 1 | 40; 18; 17; 29; 77 | 40; 11; 9; 16; 46 | 40; 13; 6; 14; 41 |
| beta-galactosidase | 40; 31; 40; 46; 149 | 40; 29; 8; 32; 105 | 40; 36; 7; 32; 97 |
| *dense*, streptavidin | 29; 16; 839; 88; 981 | 33; 9; 54; 16; 98 | 44; 13; 46; 14; 97 |
| beta-galactosidase | 36; 37; 523; 143; 809 | 40; 34; 53; 46; 198 | 36; 41; 60; 47; 244 |
| *late*, streptavidin | 17; 20; 204; 64; 371 | 21; 9; 16; 10; 76 | 16; 11; 20; 10; 79 |
| beta-galactosidase | 23; 58; 317; 273; 929 | 27; 43; 57; 66; 370 | 27; 53; 68; 64; 374 |
| TRPV1 early, dense, late | 121, 1,183, 665 | 53, 118, 163 | (Phase 0) 43, -, 152 |
| FlhB early, dense, late | 111, 1,006, 486 | 69, 144, 142 | (Phase 0) 58, -, 121 |

- *Quality rule:* met. FSC 0.143 shells over seeds 1 to 3: streptavidin 44, 44, 44 on both routes;
  beta-galactosidase today 84, 81, 81, new 84, 84, 81. At FSC 0.5 streptavidin is at 39 on every new run (38 or
  39 today): no run below shell 38.
- *Speed* (the matcher's time of a stage group over the prototype's in the block, bound 1.25): streptavidin 1.12,
  1.01, 0.96; beta-galactosidase 1.08, 0.81, 0.99. Walls against today's: 0.27 to 0.30 (streptavidin), 0.55 to
  0.66 (beta-galactosidase), 0.26 (TRPV1), 0.32 (FlhB), 0.15 and 0.41 (one part).
- *Routes and the memory rule:* every part record of every new run is on the GPU route (2,652 records, no
  breach; largest peak less resident over the work share 0.53). The reconstructions with a flow of their own: no
  breach in 152 records. **FlhB's final reconstruction**: three parts of 54,136 particles (162,408) at box 288 on
  the card, MLX's peak 4,257,614,060 bytes of a work share of 4,294,967,296 (0.991: inside, with little room). The
  prototype's records breach the rule (8 and 81 records), as in Phase 0.
- *The contract's table, from the traffic records* (`traffic.txt`; bytes a particle and pass, seed 1):

| Direction | What | streptavidin | beta-galactosidase | TRPV1 | FlhB |
| --- | --- | --- | --- | --- | --- |
| up | raw image (4 a pixel) | 65,536 | 262,144 | 262,144 | 331,776 |
| up | its numbers (preparation, tile, poses) | 48 + 89 + 191 | 48 + 83 + 153 | 48 + 79 + 164 | 48 + 80 + 147 |
| up | keyed variates | 6,256 | 5,843 | 5,575 | 5,787 |
| down | rows; refined pairs | 14,122; 920 | 13,046; 738 | 12,420; 916 | 12,986; 615 |
| down | residual; power a shell (decision 1) | 54; 172 | 69; 232 | 71; 234 | 75; 197 |
| down | **particle transforms; observations** | **0; 0** | **0; 0** | **0; 0** | **0; 0** |
| once a pass | references and the view cost's lattices up; accumulators down | 24,735 + 5,988; 39,667 | 168,333 + 114,500; 350,926 | 27,837 + 19,217; 54,542 | 20,996 + 7,490; 30,473 |
| outside the table (decision 7) | the view rounds: entries up; sums down | 1,208; 5,241 | 1,971; 11,665 | 1,681; 14,762 | 1,673; 11,939 |

- *A lane's footprint* (`footprint.txt`, `tools/lane_footprint2.py`; the largest sample of a part, MiB): **the 10 %
  is not met as worded, on either route.** Last late part over first: new at most 1.40 (TRPV1) and 1.62 (FlhB);
  today's route at most 1.30 and 1.04 there, and 1.39 and 1.97 on streptavidin and beta-galactosidase. A lane's
  first parts are not its steady state: on the new route the footprint rises over three to five parts and then
  stays (FlhB lane 53664: 6,190, 6,177, 7,345, 8,663, 9,955, 9,931, 9,931, 10,042; from the third part last over
  third is 0.91 to 1.19 on TRPV1 and 0.92 to 1.37 on FlhB). What MLX holds does not move from a lane's first part
  to its last (FlhB: active 372 MiB, peak 1.4 to 1.5 GB, cache 2.8 GB in each of the eight; TRPV1: active 619 MiB
  in each of twelve): what one pass leaves on the card is dropped. What rises is the process's own footprint
  between parts (211 MiB to 6.6 GB at a part's start, flat from the fifth), and its last-pass level is the
  number to know: **7.6 to 10.0 GB a lane on FlhB and 8.6 to 10.1 GB on TRPV1, against 1.8 to 1.9 GB and 2.9 to
  3.1 GB on today's route.** The parts' estimates cover it (measured over estimate at most 0.34; the term `held at
  start` carries it). Which host memory it is was not found (the raw pass buffer, 1.1 GB a pass on FlhB, is
  released every pass); see the open items.

**Builds and gates at the exit** (`runs/p3_s12/rebuild_exit2.log`, `runs/p3_gates/summary.txt`): the three trees
build without a warning, fast gate 15 of 15 on each; `mlx_seam`, the declarations' check on the 62 Fortran files
the run added or edited and the comment checks pass. `gpu_route` under `mlx=yes` and `auto` 2,122 of 2,122
(Debug the same); without MLX 1,642 of 1,642 on the CPU route and five failures by design under `mlx=yes` (the
base's five; the count of evaluated assertions rose with the new suites, which skip there);
`unit_pftc_align2D3D` 10,166; `lib_polar_matching` 1,734 (1,156 without MLX); `unit_reconstruction` 3,536 on the
three trees; `unit_parallel` 673; `lib_reconstruction` fails its two plot suites (12 assertions) as on the base.
CUDA texts: 30 kernels through clang's front end, 37 unit cases, every plant red.

**Identity with the key off** (`runs/p3_identity`; `frozen/p3_final` against Phase 0's runs of today's): 6vxx 189
files identical; `suite=shsrch` and the twelve `suite=identity` files byte for byte; `suite=fills` no differing
row.

**Frozen numbers** (R5; each from a first run without a bound, in the journal with its time):

| Number | Value | Origin |
| --- | --- | --- |
| `LATOPS_TOL_B`, `LATOPS_TOL_D` | 1.6e-4, 2.4e-5 | three times 5.54e-5 and 7.71e-6 (o), `runs/p3_s2/unit_vol_measure` |
| `HOST_PFT_TOL`, `HOST_OBS_TOL` | 4e-6, 3e-5 | 1.2e-6 and 8.7e-6, `runs/p3_s3/prep_measure` |
| `DEV_PFT_TOL`; `DEV_LAST_TOL`, `DEV_OBS_TOL`, `DEV_CTF_TOL`, `DEV_POWER_TOL` | 1e-5 (the plan's); 4e-6, 1.5e-6, 1.5e-4, 4e-6 | 5.7e-7; 1.1e-6, 4.9e-7, 4.6e-5, 1.3e-6, the same run |
| `REF_TOL_B`, `REF_TOL_D`; `HOST_TOL` | 2.5e-5, 1.7e-5; 6e-6, 4e-6 | 7.8e-6, 5.6e-6; 2.0e-6, 1.3e-6, `runs/p3_s4/ins_measure2` |
| `HELD_TOL` | 1e-6 | the same bits measured |
| `RESID_TOL` | 6e-7 | 2.0e-7, `runs/p3_s7/resid_measure` |
| `VIEW_RESID_COST_TOL`, `VIEW_RESID_GRID_TOL` | 6.5e-7, 1.1e-6 | 2.1e-7, 3.4e-7, `runs/p3_s8/view_measure2` |
| `HELD_ROWS_NATS` | 6.5e-5 | 2.1e-5, `runs/p3_s10/gpu_route` |
| `ROOM_MAP_RTOL` | 2.2e-6 | 7.2e-7, `runs/p3_s12/room_chunks_unfixed` (first frozen at 1.9e-6 from 6.2e-7 with batches of one chunk; the test was then given batches of two chunks and measured again before it judged) |

**Open, for the phases that follow and for the reading.**

- *Why a host table fed from fetched transforms ends lower on streptavidin* (above). The path is gone; the
  diagnostics are `runs/p3_diag/` (`DIAGPFT.txt`, `DIAGSHELL.txt`, `DIAGHALF.txt` in the runs' `1_solve3D`). If a
  host reader of card-prepared particles is ever wanted again, this must be found first.
- *One real particle's top shells* (10014 of the streptavidin set, stored shift -13.5, 14.9 pixels): the card's
  transform differs from the host's by up to 20 % on the last shells; every other particle agrees to 2.5e-6. A
  fixture particle with that shift passes every bound (`runs/p3_diag/shift_big`), so the shift alone is not it.
  The held path reads that transform in every run of the block.
- *The host memory a lane keeps on the new route* (7 to 10 GB a lane on TRPV1 and FlhB against 2 to 3 GB).
- *FlhB's final reconstruction leaves 0.9 % of the work share.* A larger box or part would be refused by the
  budget, not overrun; the chunking of the insertion at such sizes deserves a look before PfCRT.
- *Decision 14's share* is Phase 4's first reading, from this block's records.
- The first frozen install of the phase whose pair showed the loss (`p3_s5`) was not stopped on: the cause was
  looked for only after the second pair. A pair that moves the resolution by two shells should be read at once.

**Files changed in this phase.** New: `src/main/mlx/simple_gpu_array_device.f90`,
`src/main/mlx/mlx/simple_gpu_array_mlx.f90` (and `mlx.inf`); `src/main/image/simple_ptcl_prep_device.f90`, its
factory, tester and `mlx/simple_ptcl_prep_device_mlx.f90`; `src/main/volume/simple_rec_insert_device.f90`, its
factory, tester and `mlx/simple_rec_insert_device_mlx.f90`;
`src/main/strategies/search/simple_matcher_gpu_ptcls.f90`. Changed: the reconstructor and its tester; the polar
calculator (`simple_polarft_calc.f90`, `_core`, `_access`, `_corr`, `_memo`, `_match`), the two ports
(`simple_pftc_device.f90`, `simple_pftc_view_device.f90`) and their MLX devices, `simple_polarft_cont_calc.f90`
with its tester, `simple_polarft_mlx_tester.f90`; `simple_euclid_sigma2.f90`; the matcher
(`simple_strategy3D_matcher.f90`, `simple_matcher_gpu_pass.f90`, `simple_matcher_ptcl_batch.f90`,
`simple_matcher_3Drec.f90`, `simple_strategy3D_alloc.f90`, `simple_strategy3D_srch.f90`,
`simple_strategy3D_inplane_tester.f90`) and the tables (`simple_eul_prob_fill.f90`, `simple_eul_prob_fill_flow.f90`,
`simple_eul_prob_tab_neigh.f90`, the last with ruling R13's line); `simple_rec3D_exec.f90` and
`simple_rec3D_service_tester.f90`; `simple_refine3D_demand.f90`; `simple_gpu_traffic.f90`; the test fixtures
(`simple_test_pftc_ref_fixture.f90`, `simple_test_pftc_match_fixture.f90`), the suite table and the test UI;
`scripts/checks/mlx_seam.py`, `scripts/mlx_cuda_text.py`, `scripts/mlx_cuda_shim.cpp`; the policies
(`mlx_backend_policy.md` with its new section 11, `mlx_reconstruction_policy.md`, `3D/refine3D_policy.md`,
`3D/reconstruct3D_policy.md` section 6, `resources_policy.md`, `test_environment_policy.md`); this plan (rows of
the file table, this entry).

**Exit.**

- *Section 2's table read from the traffic records of real runs, with no particle transform fetched:* met (the
  table above; zero bytes of particle transforms and of observations in every record of the block), with two
  things said: a power a shell comes down (decision 1), and the view rounds still cross (decision 7).
- *The remaining plants red:* met.
- *The residual settled against double precision:* met (decision 5).
- *A pass whose observations do not fit gives the same map within the insertion's tolerance:* met
  (`test_obs_without_room`: one batch kept of four, 7.2e-7).
- *FlhB's final reconstruction of all 162,408 particles inside the memory rule:* met (0.991).
- *A resident lane's footprint in its last iteration within 10 % of its first late one's:* **not met as worded**,
  on the new route or on today's; what the card holds is constant over a lane's passes, the process's own
  footprint settles after three to five parts at 7 to 10 GB a lane (above).
- *Quality rule:* met.
- *Both MLX policies and the resources' estimates updated:* done.
- Not a stop of section 7: key-off identity holds, the gates pass on the three trees, both judged sets are inside
  the quality rule, nothing in MLX or mlx-c changed, the sets and the GPU were there.

**What it means, in short.** A streptavidin run takes 68 to 72 s where today's route takes 226 to 255 s, with the
same or a slightly better resolution at each of three seeds; TRPV1 221 s against 865 s, FlhB 265 s against 821 s.
The new code is at the prototype's speed in every stage group, inside the memory rule the prototype breaks, with
every stage held against a reference in double precision. Two things did not come out as planned and are stated
above: a lane's footprint is three to four times today's, and one path (a host table fed from the card) had to be
removed because it lost resolution for a reason that was not found.

### Phase 4, the view refinement's loop on the card (2026-12-17 and 18, M5 Ultra, unattended)

**What was done.** The continuous view solves of `prob_neigh` (`cont_view=lm`: one five-parameter solve a particle
and state, shift, in-plane rotation and two tilts) run their whole loop on the card. Ruling R15 took decision
14's condition away (the loop is built and kept if it is faster, whatever its share); it is recorded under
decision 14 and in Phase 4's line of section 8. Paths below are under `~/agent_runs/gpu_particle_flow/scratch/keep/`.

- *Before the phase* the batch's solves advanced in rounds driven by the host: each round one device call
  evaluated every unfinished solve's point, 21 sums a shell and solve came down, the host reduced them in double
  and stepped each solve (`lm_state`).
- *Now* `solve_view_lanes` hands the batch's solves to `polarft_cont_calc%solve_many`, which calls the view port's
  new `solve`. The device runs a solve's loop in one kernel call (`simple_view_solve`,
  `src/main/pftc/mlx/simple_pftc_view_device_mlx.f90`): a threadgroup of 128 threads a solve; each round the
  threads sum their share of the ring samples of all shells under the shell weights (the cost kernel's own sample
  text, now a shared constant) and meet at a barrier; thread 0 reduces with compensated sums, adds the shift
  prior and takes the solver's step; the next point's geometry reaches the threads through threadgroup memory; a
  solve leaves the loop at its end. A solve goes up as 31 numbers and its start's geometry (19) and comes back
  as 44 numbers; nothing crosses between its rounds.
- *The step rule, its limits and its stopping rule are the host solver's* (`simple_lm_solver.f90`, `lm_state` on a
  box problem): the trial taken when the reduction is positive and at least a quarter of the predicted, the
  damping halved above three quarters and multiplied by 4, 8, 16, ... over consecutive refusals, eight refusals at
  most, the stops on the free gradient, on the predicted and on the accepted relative reduction, the coordinates
  on a bound frozen while the gradient points outward, the step held in the box, the damped system by Cholesky
  with the solver's pivot rule.
- *The round-by-round loop stays* in `solve_view_lanes` for a calculator whose device failed (its team then
  evaluates on the host), and `eval_many` on the device stays what the tests compare the cost with. No pass of a
  healthy GPU route drives rounds from the host any more.
- The kernel carries its CUDA text (one text, header `GPU_KERNEL_PLAIN`) and a unit case in
  `scripts/mlx_cuda_text.py`; the shim gained `metal::fmin`, `fmax`, `cos` and `sin`.

**The reading asked for first** (the view pass's share of the matcher's time in the records that solve views, all
parts, from Phase 3's block `runs/p3_block`, `tools/view_pass.py`): streptavidin 24.5, 25.4, 24.5 %;
beta-galactosidase 12.6, 12.7, 12.2 %; TRPV1 25.7 %; FlhB 21.2 %. It is the ruling's own reading, confirmed. In
those records a solve takes 6.6 to 10.1 evaluations; 69 to 87 % of the view pass is the evaluation calls.

**Decisions taken under delegation.**

1. *Float32 on the card.* Metal has no double precision. The three stops are the host's numbers as they are;
   the numeric floor and the largest damping are float32's (epsilon squared, one over epsilon); the shells' sums
   are reduced with compensated summation. Two floors had to be set with care (the fault found below): the
   damping's floor keeps the host's number, 1.5e-8 of the matrix's largest entry, and a Cholesky pivot is refused
   below 16 float32 epsilons of it. The result is held against the host's solves on the cost in double precision.
2. *Two forms were built and the second kept.* The first queued rounds of two kernels (the cost, then a step
   kernel a solve), six rounds before the solves' phases were read (`frozen/p4_s1`). On streptavidin it took the
   view pass from 55 to 43 microseconds a solve: the host's part went (1.7 s to 0.3 s a run) but a round still
   cost 0.64 ms. The reading of Phase 3's records explains it: a round costs about 0.3 ms whatever it holds (the
   dispatches) plus about 0.9 ns a ring sample evaluated, so queueing rounds removes neither. The second form
   (one dispatch a batch, no round for a solve that ended) took it to 24 microseconds. The first form is not in
   the tree.
3. *128 threads a solve* (`SOLVE_THREADS`, a number of the device, not of the kernel's text: ruling R9). Not
   tuned further in this phase.
4. *What the BENCH record's lines mean now:* `view evaluation rounds` is the most evaluations a solve of a batch
   took, summed over the batches; `view evaluation wall seconds` the solves' calls; the fetched solutions are
   counted under `view cost sums`, the solves' numbers sent under `candidate pairs`. No line was renamed (the
   run's tools read them).
5. *R15's two programs, the data chosen:* `refine3D_auto` on the project a streptavidin run of Phase 3's block
   left (11,402 particles, d2); `refine3D_states` on a three-state project: Phase 0's solved project had been
   cleaned away, so one `solve3D nstates=3` of the several-state set was run first, untimed, by the control tree,
   and its project is the common input of the three arms.
6. *A fault found by R15's runs, and its test.* The first candidate (`frozen/p4_final`) passed every gate and a
   block of eighteen `solve3D` runs, and then `refine3D_states` showed it wrong: 74.7 % of its view solves improved
   their seed against 93.0 % on the control and 93.1 % on the CPU-only route, and the smallest state's FSC 0.5
   fell from shell 57 to 50. Cause: I had taken the solver's square-root-of-epsilon floors with float32's
   epsilon (3.5e-4). The damping `mu * max(C_ii, floor * max|C|)` then over-damped every weak axis of a system
   whose axes differ in scale by more than that, which a three-state run produces (two of a particle's three
   solves are against another state's map) and the single-state sets and the first fixtures did not. With the
   damping's floor at the host's number and the pivot's at 16 float32 epsilons the three-state run is the
   control's again (93.05 % improved, 13.19 evaluations a solve against 13.20, the state's FSC back at 57/64).
   `test_view_solves` gained 96 ill-conditioned solves (references that fit no pose, every other one under a
   stiff shift prior): with the old floors planted the device gains 3 % of what the host gains on the start's
   cost and 48 of 96 end above the host's cost; with the new ones 100.00 % and none. The first candidate's block
   is kept as evidence (`runs/p4_block`) and judged nothing: the block below is the corrected tree's
   (`frozen/p4_final2`, `runs/p4_block2`).
7. *A reading of my own that was wrong and is withdrawn:* that the tiles of one batch overwrote each other's
   inputs. A test with 2,500 solves (three kernel calls) passed on the faulty tree; it stays as a test.

**The solves against the host's, on fixtures** (`runs/p4_gates2/gpu_route_yes`; first runs in `runs/p4_s1/gpu_route3`,
`runs/p4_s2/gpu_route`, `runs/p4_s3/hard3_new`). The bounds are the view policy's own (`DEVICE_POSE_TOL`: 0.05 degrees, 0.01 pixels, 1e-3
of the score or cost); the phase set two numbers of its own, for the ill-conditioned solves (under "Frozen numbers").

| What | Measured | Bound |
| --- | --- | --- |
| 96 solves run whole by the device against the host's lanes on the cost in double precision (`test_view_solves`): rotation and tilts; shifts; cost | 2.3e-2 degrees; 1.8e-3 pixels; 3.3e-7 | 0.05; 0.01; 1e-3 |
| their evaluations, device against host | 1,945 against 1,859 | reported |
| the same against another solve's end (negative control) | 4.5 pixels | above 1 |
| 96 ill-conditioned solves (references that fit no pose; every other one under a stiff shift prior): the device's mean gain on the start's cost over the host's; solves ending above the host's cost by more than 1e-3 | 1.0000 (5.418 both); 0 | at least 0.99; at most 2 |
| the same with the first candidate's floors planted | 0.03; 48 of 96 | red |
| 2,500 solves, three kernel calls, against their first copies | every copy the same bits | identical |
| the batch pipeline on the device against the host's commits (`test_view_pipeline`, one and three states) | 1.9e-5 and 1.1e-5 degrees; 4.8e-7 and 2.4e-7 pixels; 0 | 0.05; 0.01; 1e-3 |
| `simple_view_solve`, CUDA reading against Metal reading on the host (threads meeting at the barriers, every index checked) | 0 | 1e-5 |

**The entries with the key** (`runs/p4_s3/entries/entries.txt`, the corrected tree): `gpu_route mlx=yes` 2,131 of
2,131; `simulated_workflow suite=refinement_loop` with the key and without, `cont_refine3D_1jxy`, `pose_student` and
`multistate_workflows suite=states` pass. **`multistate_workflows suite=shc` failed once and is reported as it
is:** its shift ceiling (0.15 pixels) was missed at 0.178 in a run that ended in another solution of the workflow
(the first state's map correlates 0.83 with its truth against 0.99 in every other run). It was not rerun into a
pass; six more runs of the new tree and six of the control were made to count (`tools/ms_shc_rep.sh`,
`runs/p4_s3/ms_shc_*`): new 0.061 to 0.096 pixels, control 0.062 to 0.081, none missing. One miss in seven
against none in six says nothing either way (one-sided Fisher p about 0.5); it is an open point below. The entry
is not one of section 7's gates.

**The block** (2026-12-18 04:31 to 05:32, the corrected tree; `runs/p4_block2/`: `table.txt`, `records.txt`,
`traffic.txt`, `r15.txt`, `chain.log`; control = `frozen/p3_final`, the tree before the phase; new = `frozen/p4_final2`;
G3, alternating; every run started at a load of at most 3.0; no memory-rule breach in any record). Seconds; FSC
0.5/0.143 shells, corrected shell:

| Run | Control | New |
| --- | --- | --- |
| streptavidin, seed 1 | 66.1; 38/44, 50 | 66.8; 38/44, 51 |
| seed 2 | 73.6; 38/44, 51 | 72.6; 39/44, 49 |
| seed 3 | 67.8; 39/44, 50 | 67.1; 39/44, 50 |
| TRPV1, seed 1 | 220.3; 68/77, 82 | 211.0; 68/77, 83 |
| seed 2 | 189.7; 41/59, 68 | 187.5; 41/62, 69 |
| seed 3 | 191.8; 40/49, 66 | 190.0; 40/48, 64 |
| beta-galactosidase, seed 1 | 112.5; 72/82, 89 | 115.4; 71/84, 89 |
| seed 2 | 103.1; 70/82, 91 | 109.8; 70/82, 90 |
| seed 3 | 106.4; 70/82, 88 | 101.8; 69/83, 89 |

The view pass (`match3D view pass wall seconds` summed over the records with view solves, all parts), seconds a
run; its share of the matcher's time in those records; the share of its solves that improve their seed; and a
late pass's matcher time, microseconds a particle (`perptcl.py`); seeds 1, 2, 3:

| Set | View pass, control | new | Share, control | new | Improved, control | new | Late pass, control | new |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| streptavidin | 5.00, 5.03, 4.65 s (52.6 us a solve at seed 1) | 1.93, 1.89, 1.56 s (21.5) | 23.9, 22.7, 24.3 % | 10.4, 10.5, 9.6 % | 0.986, 0.988, 0.988 | 0.986, 0.988, 0.988 | 74, 79, 75 | 70, 65, 68 |
| TRPV1 | 41.4, 25.9, 25.6 s (124.7) | 18.2, 12.0, 12.0 s (58.3) | 25.7, 24.9, 24.2 % | 12.8, 12.3, 12.2 % | 0.977, 0.977, 0.976 | 0.977, 0.978, 0.976 | 161, 145, 140 | 151, 129, 130 |
| beta-galactosidase | 5.86, 5.19, 5.16 s | 3.28, 2.99, 2.52 s | 12.6, 12.4, 11.8 % | 6.7, 6.4, 6.5 % | 0.996, 0.995, 0.993 | 0.996, 0.995, 0.996 | 361, 354, 359 | 348, 347, 345 |

- *Faster on the view pass, which is R15's first measure,* in every run of the block: 2.6 to 3.0 times on
  streptavidin, 2.1 to 2.3 on TRPV1, 1.7 to 2.1 on beta-galactosidase (whose solves are compute-bound: 16
  microseconds an evaluation). A late pass is
  5 to 18 % shorter on streptavidin, 6 to 11 % on TRPV1, 2 to 4 % on beta-galactosidase.
- *Walls of `solve3D`:* within the runs' own scatter. Streptavidin 0.7 s longer to 1.0 s shorter, TRPV1 1.8 to
  9.3 s shorter, beta-galactosidase 4.6 s shorter to 6.7 s longer (its runs differ by two to four late passes).
  The view pass is 2 to 6 % of a `solve3D` run, as the ruling says.
- *Quality rule:* met. FSC 0.143 shells over seeds 1 to 3: streptavidin 44, 44, 44 on both trees;
  beta-galactosidase control 82, 82, 82, new 84, 82, 83.
- *A finding that is not this phase's:* **TRPV1 at seeds 2 and 3 ends in a poor solution on both trees** (FSC
  0.143 at shells 59 to 62 and 48 to 49, against 77 at seed 1; the plan's seed rule calls a TRPV1 run poorer below
  shell 70), in both blocks of this phase. No block before this phase ran TRPV1 at another seed than 1. The two
  reference runs are below.

**Ruling R15's two programs** (`runs/p4_block2/r15.txt`, `r15_auto2.txt`; seed 1 unless said; control and new in G3,
the CPU-only route = the new tree with `mlx=no` in C3; the CPU-only runs of `refine3D_auto` on streptavidin and
of `refine3D_states` are the first block's, `runs/p4_block/r15.txt`: the CPU route did not change between the two
candidates). `refine3D_states` runs on a three-state project of 80,000 simulated particles (a `solve3D nstates=3`
by the control tree, 658 s; the same run took 3,231 s on Phase 0's route), `refine3D_auto` on the project a
block run left.

| Run | Control | New | CPU-only |
| --- | --- | --- | --- |
| `refine3D_states`, seed 1: wall s | 304.6 | 297.3 | 2,881.3 |
| view pass, s over the parts (us a solve); share of the matcher | 301.5 (109.2); 48.9 % | 184.2 (66.7); 30.6 % | 3,670.8 (1,330); 44.6 % |
| solves that improve; evaluations a solve | 0.9302; 13.20 | 0.9305; 13.19 | 0.9308; 14.17 |
| final FSC 0.5/0.143 shells, states 1, 2, 3 | 64/64, 63/64, 57/64 | 64/64, 63/64, 57/64 | 64/64, 63/64, 57/64 |
| state accuracy against the truth; adjusted Rand index (`acc3.py`) | 0.9012; 0.7680 | 0.9013; 0.7682 | not printed |
| `refine3D_states`, seed 2: wall s; view pass | 304.0; 301.4 | 301.4; 184.2 | |
| state 3's shells; accuracy | 58/64; 0.9017 | 58/64; 0.9015 | |
| `refine3D_auto`, streptavidin (11,402 particles, d2): wall s | 11.5 | 12.1 | 25.4 |
| view pass s (us a solve); final shells | 1.60 (58.6); 41/45 | 0.66 (24.0); 41/45 | 9.12 (334); 40/47 |
| `refine3D_auto`, TRPV1 (the project a block run left, c2; 200,000 view solves): wall s | 187.0 | 167.7 | 452.2 |
| view pass s (us a solve); share of the matcher; final shells | 39.5 (197.6); 17.3 %; 75/80 | 16.2 (81.0); 8.6 %; 75/81 | 295.7 (1,478); 31.1 %; 75/80 |

- *The view pass* is 1.6 times faster in `refine3D_states` and 2.4 times in both `refine3D_auto` runs.
- *The walls:* `refine3D_auto` on TRPV1 19.3 s shorter (10 %); `refine3D_states` 7.3 s and 2.7 s shorter (2.4 and
  0.9 %). The streptavidin `refine3D_auto` is a 12 s run and its wall says nothing (11.5 against 12.1 here, 12.3
  against 11.8 in the first block).
- *Why the wall moves so little where the view pass is half of the matcher:* the three lanes share one device,
  and in these runs it is busy. The control's view pass was mostly the device's work too; what the new loop takes
  away is the per-round dispatch and the rounds of solves that had ended. Summed over the parts the view pass
  falls by 117 s and the matcher's total by about 14 s: the other device steps of the other lanes wait for the
  device instead. The next gain there is the cost's compute itself (about 0.9 ns a ring sample; 16 microseconds
  an evaluation on beta-galactosidase), not the loop.
- *Quality against the CPU-only route (R16's reference):* the same shells in every state; the improved share and
  the evaluations a solve agree to the third digit.
- *R15's rule:* faster on the view pass in every run of every program and set; the walls of `refine3D_states`
  shorter at both seeds and of the larger `refine3D_auto` by a tenth. **Kept.** The host-driven rounds have left the GPU route (they remain for a calculator
  whose device failed).

**TRPV1 at seed 2, three reference runs** (`runs/p4_block2/table.txt`; reported, not judged): Phase 0's base on its
GPU route (`frozen/today_p0`, G3) 759.8 s, 41/55, corrected shell 69; the new tree's CPU-only route (C3) 934.3 s,
42/63, corrected 69; the control and the new tree on the GPU route 41/59 and 41/62 (above). At seed 2 this set
ends in the poor solution on every route, the base's and the CPU-only one included: it is the seed's, not the
GPU route's. Phase 5's seed rule compares the routes seed by seed and will see it on both arms.

**Builds and gates at the exit** (`runs/p4_s3/rebuild_exit.log`, `runs/p4_gates2/summary.txt`, the corrected tree): the
three trees build without a warning, fast gate 15 of 15 on each; `mlx_seam` and the declarations' check pass;
the fence's file check for the phase returns 0. `gpu_route` under `mlx=yes` and `auto` 2,131 of 2,131 (Debug the
same); without MLX 1,642 of 1,642 on the CPU route and the five failures by design under `mlx=yes`;
`unit_pftc_align2D3D` 10,175; `lib_polar_matching` 1,734 (1,156 without MLX); `unit_reconstruction` 3,536 on the
three trees; `unit_parallel` 673; `lib_reconstruction` fails its two plot suites as on the base. CUDA texts: 31
kernels through clang's front end, 38 unit cases, every plant red.

**Identity with the key off** (`runs/p4_identity2`; `frozen/p4_final2` against Phase 0's runs of today's): 6vxx 189
files identical; `suite=shsrch` and the twelve `suite=identity` files byte for byte; `suite=fills` no differing
row.

**Frozen numbers** (R5):

| Number | Value | Origin |
| --- | --- | --- |
| `HARD_GAIN_FRAC` (the device's mean gain on ill-conditioned solves over the host's) | 0.99 | measured 1.0000 (`runs/p4_s3/hard3_new`); the planted old floors give 0.03 (`hard3_old`) |
| `HARD_NWORSE` (of 96, ending above the host's cost by more than 1e-3) | 2 | measured 0; the plant 48 |
| `HARD_PRIOR_W` (the stiff shift prior of every other such solve) | 20 | chosen so that the system's scales differ as a three-state run's do; without it the fixture did not separate the floors |
| the damping's floor; the pivot's floor (the kernel) | 1.49e-8; 1.9e-6 of the matrix's largest entry | the host's number; 16 float32 epsilons |
| `SOLVE_THREADS` | 128 | not tuned |
| the solves' pose and cost bounds | 0.05 degrees, 0.01 pixels, 1e-3 | the view policy's (`DEVICE_POSE_TOL`), unchanged |

**Open, for the phase that follows and for the reading.**

- *`multistate_workflows suite=shc` missed once in seven runs of the new tree* (above); the control none in six.
  Worth a profile of twenty runs a tree before the commit.
- *The first candidate passed every gate and a block and was wrong.* What caught it was a line of the BENCH
  record nobody gated (`view improved solve fraction`) in a program no gate runs (`refine3D_states`). The test
  added covers the mechanism found; a several-state entry that compares that line between the routes would
  cover the class.
- *TRPV1 at seeds 2 and 3* (above): the poor solution is there on every route.
- *The device is the limit in three-lane runs with many view solves:* the cost's compute per ring sample is
  what a further gain has to come from; `SOLVE_THREADS` and the tile were not tuned.
- *`refine3D_auto` takes streptavidin to FSC 0.143 at shell 45 to 47 (3.05 to 2.92 A direct) from the 44 where
  `solve3D` leaves it*, on both routes: for ruling R16's remark that 3.12 A is not where this set ends.
- The skill `simple-main-pftc` still describes the view device's order as `load_device_ptcls` then `eval_many`:
  a proposed edit for the report, not applied.

**Files changed in this phase.** `src/main/pftc/simple_pftc_view_device.f90` (the port's `solve`, `VIEW_NLANE`,
`VIEW_NSOL`); `src/main/pftc/mlx/simple_pftc_view_device_mlx.f90` (the cost kernel's text split into
`VIEW_PARAMS` and `VIEW_SAMPLE`, the kernel `simple_view_solve`, `solve`); `src/main/pftc/simple_pftc_view_lane.f90`
(`get_start`, `take_solution`); `src/main/pftc/simple_polarft_cont_calc.f90` (`solve_many`);
`src/main/pftc/simple_polarft_cont_calc_tester.f90` (`test_view_solves` with its ill-conditioned set,
`test_many_solves`); `src/main/strategies/search/probabilistic/simple_eul_prob_tab_neigh.f90` (`solve_view_lanes`);
`scripts/mlx_cuda_text.py` (the kernel's unit case), `scripts/mlx_cuda_shim.cpp` (four Metal functions);
`doc/policies/mlx_backend_policy.md` (section 10), `doc/policies/3D/refine3D_policy.md` (the view solves on the
GPU route); this plan (ruling R15 under decision 14 and in section 8, this entry).

**Exit.**

- *The view policy's tolerances:* met (the table of the fixtures).
- *Quality rule:* met on streptavidin and beta-galactosidase; for the two programs against the CPU-only route of
  the same tree, the same shells.
- *Kept if it is faster (R15):* faster, kept.
- *Section 7's gates:* pass on the three trees; key-off identity holds; the memory rule holds in every GPU
  record of the block; the CUDA text of the phase's kernel passes clang and the shim with its plants.
- Not a stop of section 7.

**What it means, in short.** The view solves no longer go back and forth between host and card: a batch's solves
run in one kernel call and are 1.6 to 3 times faster, with the host solver's step rule and results that match
the CPU-only route's. In a `solve3D` run that is a few per cent of a late pass; a `refine3D_auto` run on TRPV1 is
a tenth shorter. In `refine3D_states`, where the view solves are half of the matcher, the run is only 1 to 2 %
shorter because three lanes share one busy device: the loop's overhead is gone and what remains is the cost's
own compute.

### Phase 5, the final block and the report (2026-12-18, M5 Ultra, unattended)

*Refit onto master (2026-12-18, in session).* Master had meanwhile moved the matching device's sizes into the
port (`simple_pftc_device.f90`) so that the device and the resource plan share one formula. Phase 5's count went
there, not into the device: `pftc_match_flight_bytes` takes the held batch and `PFTC_MATCH_NROWS`, and
`pftc_match_alive_chunk_bytes`, which the device's load and `pftc_match_work_bytes` both call, adds the centring
lattice's chunk to the centred lattice's only (only centred tiles screen it first), so the plan's charge includes
it too. Phase 5 had added it to the largest lattice's, one centring chunk a chunk in flight too many where the
disk's is the largest. The device's `work_alive` below is that function now; the budget's most resident bytes,
the record's use of them and the wait between chunks are as described. Still open: the planner charges no held
batch, and the load refuses no pass whose held batch leaves no room for one chunk (the match lowers the chunks in
flight to one and goes on).

**What was done.** The final block was run under ruling R16 on the tree Phase 4 handed over (`frozen/p4_final2`).
Reading its records found the memory rule broken in the several-state runs, the first several-state runs of any
block; the cause was found and fixed in four files, which makes a new final tree (`frozen/p5_final`). Every gate
of section 7 and the identity then ran on that tree, and a confirmation block set it beside the tree the final
block ran on. The policies were read once more against the code by a reviewing agent and corrected, and the index
row and the report were written. Paths below are under `~/agent_runs/gpu_particle_flow/scratch/keep/`.

**Ruling R16, applied here for the first time.** The control arm of the seed block is the final tree's CPU-only
route (`mlx=no`, three parts of ten threads, "C3"), not the GPU route of Phase 0's base, which Phase 1 removed.
The new arm is the same tree on the GPU route (`mlx=yes`, three parts of ten threads on resident lanes, "G3").
The base's frozen install ran streptavidin's seeds 1 to 3 only, as the tie to the earlier blocks. Resolutions are
quoted as the final check prints them, the direct FSC 0.5 and 0.143 shells and the corrected FSC 0.143 shell.

**Decisions taken under delegation.**

1. *The block's size* (R16, R7). The CPU-only arm costs about 330 s a streptavidin run and 1,000 s a TRPV1 run,
   against 69 s and 190 s on the new route, and every run waits one to three minutes for the load. The plan's 24
   and 10 seeds on both arms would have taken about eleven hours. Run instead, on both arms: streptavidin seeds 1
   to 16, TRPV1 seeds 1 to 6, beta-galactosidase and FlhB seeds 1 to 3 (FlhB's third seed after the block
   proper); then the new route with one part at seed 1 on the four sets; then the several-state set, the new
   route at seeds 1 to 3 and the CPU-only route at seeds 1 and 2 (the second beside the gates, its wall not a
   timing). The seed rule's two limits and its test were written into `tools/seed_rule.py` before the first run;
   its Fisher test reproduces the plan's thresholds for 24 and 10 seeds, and with 16 seeds five poorer runs
   against none would fail (p 0.022), with 6 seeds four against none (p 0.030).
2. *The memory rule's breach is fixed, not reported* (section 7 names the rule a gate that no ruling waives): the
   section after the block.
3. *The final block is not run again on the fixed tree.* The fix changes what a pass does only where the count of
   a match's work reaches the work share, which no single-state pass of the block does (their records and a
   call-by-call run say so, below); the seed rule and the walls therefore stand on `p4_final2`, and a
   confirmation block of nine runs sets the two trees side by side.

**The block** (2026-12-18 06:55 to 17:07; `runs/p5_block/`: `table.tsv` (one row a run, appended by the chain),
`seed_rule.txt`, `stages.txt`, `records.txt`, `traffic.txt`, `ms.txt`, `chain.log`; `tools/chain_p5_block.sh`,
`chain_p5_extra.sh`, `p5_row.py`, `p5_summary.py`; SIMPLE `27b64b4eb` with the run's working tree as Phase 4 left
it, mlx-fortran `6a12aae`; every run started at a one-minute load of at most 3.0; no load from outside the run
was seen). The table holds every number; what follows is `p5_summary.py`'s reading of it.

*The seed rule* (`seed_rule.txt`): **passed.**

| Set | Seeds on both arms | Poorer, new route | Poorer, CPU-only control | One-sided Fisher p |
| --- | --- | --- | --- | --- |
| streptavidin (poorer: direct FSC 0.5 below shell 38) | 16 | 0 | 1 (seed 14: 36/42) | 1.00 |
| TRPV1 (poorer: direct FSC 0.143 below shell 70) | 6 | 4 (seeds 2, 3, 4, 6) | 4 (seeds 2, 3, 4, 6) | 0.73 |

TRPV1 ends in the poorer solution at four of six seeds on both routes, the same four; seed 1, the only seed the
earlier blocks ran, is one of the two good ones. That is a property of this set under `nsample=10000` and these
seeds, on the CPU-only route as on the card, and it means the six seeds have little power to tell the routes
apart: both arms sit at four of six.

*Walls and resolutions, three parts* (seconds: median, least to most; direct FSC 0.143 shells by seed):

| Set | CPU-only (C3) | New (G3) | New over CPU-only | Base's GPU route (G3) |
| --- | --- | --- | --- | --- |
| streptavidin, 16 seeds | 331.8 (304.3 to 378.9) | 68.7 (64.1 to 74.2) | 0.21 (0.18 to 0.23) | seeds 1 to 3: 218.3, 257.6, 253.7 (new over base 0.30, 0.28, 0.25) |
| its FSC 0.143 shells | 44 at fourteen seeds, 45 at one, 42 at seed 14 | 44 at nine, 45 at six, 43 at one | | 44, 44, 44 |
| TRPV1, 6 seeds | 999.2 (940.3 to 1,080.4) | 190.3 (185.7 to 213.1) | 0.20 (0.18 to 0.21) | |
| its FSC 0.143 shells | 77, 63, 49, 47, 78, 60 | 77, 62, 48, 47, 78, 64 | | |
| beta-galactosidase, 3 seeds | 220.1 (209.6 to 221.3) | 109.2 (104.2 to 110.3) | 0.49 (0.47 to 0.53) | |
| its FSC 0.143 shells | 85, 81, 81 | 83, 82, 84 | | |
| FlhB, 3 seeds | 1,241.3 (1,185.9 to 1,252.5) | 273.9 (264.8 to 286.9) | 0.22 (0.21 to 0.23) | |
| its FSC 0.5/0.143 shells (corrected) | 58/64 (68), 57/63 (67), 58/64 (68) | 55/61 (65), 56/62 (66), 56/62 (67) | | |

- *Quality rule against the CPU-only control* (the median FSC 0.143 shell within one shell of the control's, no
  seed more than one shell beyond the control's worst): streptavidin met (median 44 on both; the new route's
  worst 43, the control's 42); beta-galactosidase met (median 83 against 81); TRPV1 met (the same class at every
  seed; medians 63 against 61.5). **FlhB not met: the new route's median is shell 62 against 64**, two shells lower,
  at every seed one to three shells (the direct FSC 0.5 two to three shells lower, the corrected FSC 0.143 one
  to three). FlhB is one of the two reported sets and not a section 7 stop; in Phase 3's block the base's GPU
  route ended at 59 and the prototype at 62 at seed 1, so the gap is to the CPU-only route, which no earlier
  block ran on this set. Not explained.
- *One part of ten threads, the new route, seed 1* (G1): streptavidin 80.9 s, 39/45; beta-galactosidase 131.2 s,
  69/83; TRPV1 294.4 s, 68/78; FlhB 381.8 s, **40/57** (its three-part run at the same seed ends at 55/61: the
  one-part run found a poorer solution; one run, reported).
- *Routes and the memory rule* (`records.txt`): every part of every run on the route its arm names; the 127
  single-state runs' records without a breach (the largest peak less resident 0.991 of the work share, FlhB's final
  reconstruction as in Phase 3; the matcher's passes at most half of it); the
  three several-state runs with 36, 36 and 27 breaching records each: the next section.

*The several-state set* (80,000 simulated particles, three states at a signal-to-noise ratio of 0.05;
`ms.txt`, each run's `score.txt` by the package's `acc3.py`; a lead, not a finding, as section 6 says):

| Run | Wall, s | Accuracy | Adjusted Rand index | Verdict of `acc3.py` |
| --- | --- | --- | --- | --- |
| new route (`p4_final2`), seed 1 | 643.0 | 0.889 | 0.742 | partial (2 of 3 true states recovered) |
| seed 2 | 645.2 | 0.752 | 0.598 | partial (1 of 3) |
| seed 3 | 584.5 | 0.772 | 0.630 | partial (1 of 3) |
| CPU-only route, seed 1 | 5,903.7 | 0.898 | 0.758 | partial (2 of 3) |
| CPU-only route, seed 2 (beside the gates: no timing) | 7,718 | 0.796 | 0.622 | partial (1 of 3) |
| (Phase 0: the base's GPU route, seed 1) | 3,231 | 0.904 | 0.771 | separated |
| (2026-11-11, dell2, five CPU runs) | 6 to 7.5 hours | | | four separated, one partial |

At seed 1 the two routes of one tree are alike: 0.889 and 0.898, two of three true states each, the same final
shells (64/64, 63/64 and 39/58 against 39/57). At seed 2 both recover one of three (0.752 and 0.796), and the new
route's seed 3 does too. Neither route separates the three states at any seed here, where Phase 0's control on
the base's GPU route did at seed 1 and four of five CPU runs on dell2 did in November: three seeds a route at
most, so a lead and no more. The new route takes a ninth of the CPU-only wall (643 s against 5,904 s), where the
base's GPU route took 3,231 s: `solve3D`'s stages 1 and 2 of a several-state run stay on the host (`shc` with
shifts), and the dense passes are where the time went.

**The memory rule in the several-state records: found, cause, fix** (`runs/p5_mem/`; `tools/chain_p5_mem*.sh`;
scratch trees `src_check`, `src_check2` with prints of the load's count and of each match call's memory, which
are not in the diff).

- *Found.* In the dense passes over 2,500 directions and three states (7,500 references, 64 shells, cropped box
  128) the records read MLX's peak at 7,130 MiB with 2,740 resident: 1.07 to 1.08 of the 4 GiB work share, in 27
  to 36 records a run. Phase 4's untimed several-state run (`frozen/p3_final`) has the same 36, so it is not
  Phase 4's; no block before this one held a several-state run, and no single-state record of any block breaches.
- *Cause, two parts.* (1) The record. The pass took the budget's resident bytes after the references had left
  the card, so the observations kept for the insertion, which the budget and the policy count as resident, were
  missing from the line the rule reads: 650 MiB of the excess. (2) The device's count. Call by call against the
  resident bytes of that call, the peak was still 1.002 of the work share. The count at the load (two tiles'
  rows and the chunks in flight within the work share) left out three things, each measured with the device
  synchronised after every submission on three sizes and four other sets: a chunk that centres first holds the
  centring lattice's arrays beside the main lattice's (the count took the larger: 66 to 247 MB); a batch held on
  the card is alive beside the work (20 to 70 MB); and a tile's terms take the batch's bytes once more. With
  them the count is 4,336 MB at two chunks in flight where 4,303 were measured, against a share of 4,295: with
  7,500 references the old count (3,960 MB) chose two chunks where one fits. A third thing showed once one chunk
  was in flight: the peak stayed 0.91 of the share and 1.05 of the count in some calls, because the library
  releases a collected chunk's arrays late and the next chunk is made beside them.
- *Fix.* `gpu_budget` remembers the most it held resident at once (`resident_top_bytes`, with two test lines) and
  the pass's record takes that. The matching device counts a chunk as the main lattice's arrays plus the
  centring lattice's, counts a held batch at each match (once as it stands, once for each of two tiles' rows)
  and lowers the chunks in flight of that call (`work_alive`); and where one chunk fits it waits for the device
  after each collected chunk. A first form with a third tile's rows as an allowance lowered streptavidin's
  widest passes to two chunks for nothing (their real use is 0.42 of the share) and was dropped.
- *After the fix, call by call* (`runs/p5_mem/strep_fin`, `ms_fin`, the fixed code with the prints): the
  several-state 7,500-reference passes run one chunk in flight and peak at 0.48 of the work share (0.70 of the
  count); its 3,000-reference passes at 0.26 and 0.52; streptavidin keeps three chunks in flight in every call
  and peaks at 0.46.
- *What is not covered* (the policy's section 5 says it): with two or three chunks in flight nothing waits, and
  the peak was once 1.09 of the count where the count is a quarter of the share. A pass with whole pools whose
  count is within a tenth of the work share at two or three chunks in flight could therefore still exceed it;
  no set of this run is one. The device tests assert the rule far below the share only; a test at the share
  needs references by the thousand and is not in the gate. In `prob_neigh` passes the view device's loaded
  particles (to 760 MB on TRPV1) are alive outside the resident count as well; those passes peak at 0.52 of the
  share at most.
- *Ruling R4:* Phase 5 added to the row of `src/main/strategies/search/simple_matcher_gpu_pass.f90` (the record's
  resident line is taken there).

**The confirmation block** (2026-12-18 19:29 to 20:42; `runs/p5_confirm/`: `table.tsv`, `records.txt`, `stages.txt`, `ms.txt`,
`chain.log`; `tools/chain_p5_confirm.sh`; the tree of the final block, `frozen/p4_final2`, and the final tree,
`frozen/p5_final`, both on the GPU route in three parts, alternating; every run started at a load of at most 3.0):

| Run | The block's tree (`p4_final2`) | The final tree (`p5_final`) |
| --- | --- | --- |
| streptavidin, seed 1 (wall; FSC 0.5/0.143 shells, corrected) | 66.3 s; 38/44, 51 | 64.0 s; 38/44, 50 |
| seed 2 | 70.7 s; 39/44, 49 | 69.8 s; 38/45, 50 |
| seed 3 | 66.0 s; 38/44, 50 | 66.2 s; 39/45, 51 |
| several states, seed 1 (wall; accuracy, adjusted Rand index, states recovered) | 644.4 s; 0.894, 0.752, 2 of 3 | 638.5 s; 0.891, 0.745, 2 of 3 |
| its records: the largest peak less resident over the work share; breaching records | 1.080; 36 | 0.503; none |
| several states, seed 2 | (in the final block: 645.2 s; 0.752, 0.598, 1 of 3) | 634.5 s; 0.854, 0.669, 2 of 3; 0.503, none |
| seed 3 | (584.5 s; 0.772, 0.630, 1 of 3) | 632.2 s; 0.814, 0.657, 1 of 3; 0.503, none |
| TRPV1, seed 1 | (211.0 s; 68/77, 83) | 211.9 s; 68/77, 83 |
| beta-galactosidase, seed 1 | (109.2 s; 70/83, 88) | 107.4 s; 70/84, 90 |
| FlhB, seed 1 | (264.8 s; 55/61, 65) | 260.3 s; 55/61, 65 |

- *Walls and resolutions are the block's.* Streptavidin's three seeds differ by 2.4, 0.9 and -0.2 s between the
  trees, inside the block's own spread at one seed (64.1 to 74.2 s over sixteen); the several-state run is 6 s
  shorter on the final tree, its dense passes at 58 microseconds a particle and pass against 59 (`stages.txt`):
  one chunk in flight with a wait between chunks costs nothing measurable there, because a chunk with whole
  pools of 7,500 references fills the device by itself.
- *The memory rule* (`records.txt`): no breaching record in any run of the final tree (streptavidin at most 0.46
  of the work share in the matcher's passes, TRPV1 0.36, beta-galactosidase 0.42, FlhB 0.38, the several-state
  set 0.50 at its three seeds; the reconstructions outside a pass at most 0.991, FlhB's final one, as before);
  the block's tree repeats its 36 breaching records at 1.080.
- *The several-state scores move from run to run at a fixed seed and tree* (a run at ten threads does not repeat
  bit for bit): 0.889 and 0.894 on the block's tree at seed 1; at seed 2 the final tree recovers two of three
  states where the block's tree recovered one. No run of either tree separates the three.
- The block's first run started while a file comparison of the identity summary was still running (a few
  seconds of one core); no other load beside the runs.

**The policies against the code.** A reviewing agent read `mlx_backend_policy.md` (sections 1, 3 to 6, 8, 10, 11),
`mlx_reconstruction_policy.md` and the GPU passages of `refine3D_policy.md` against the sources and found nine
statements at odds with the code and one stale constant; all ten are corrected (the refusals at the load and the
trial that no longer exists; where a route is chosen by an `if`; the budget's divisor for a planned part; the
record's names; `reconstruct3D` as a taker of the key; the view device's second kernel; what a pass does after
a refused load; `shc` without shifts under `shift_sigma=0`; `ROOM_MAP_RTOL`). Every other quoted constant was
found in the code as written. Section 5 of the MLX policy was then rewritten for the count's fix.

**Builds and gates at the exit** (`logs/rebuild_p5_fix3.out`, `runs/p5_gates2/summary.txt`; the final tree; the
same gates had passed on `p4_final2` before the fix, `runs/p5_gates`): the
three trees build without a warning, fast gate 15 of 15 on each; `mlx_seam` and the declarations' check pass; the
fence's file check for the phase returns 0. `gpu_route` under `mlx=yes` and `auto` 2,133 of 2,133 (Debug the
same; two more than Phase 4's, the budget's new lines); without MLX 1,644 of 1,644 on the CPU route and the five
failures by design under `mlx=yes`; `unit_pftc_align2D3D` 10,175; `lib_polar_matching` 1,734 (1,156 without MLX);
`unit_reconstruction` 3,536 on the three trees; `unit_parallel` 675; `lib_reconstruction` fails its two plot
suites as on the base (12 of 4,806 assertions). CUDA texts: 31 kernels through clang's front end, 38 unit cases,
every plant red.

**Identity with the key off** (`runs/p5_identity2`; `frozen/p5_final` against Phase 0's runs of today's): 6vxx 189
files identical; `suite=shsrch` and the twelve `suite=identity` files byte for byte; `suite=fills` no differing
row of 97.

**The diff against the base** (`27b64b4eb` with its launch difference): `git status
--porcelain` lists 56 files modified, 8 deleted and 23 new (10,366 lines, the report among them); `git diff --stat`
over the tracked ones: 64 files changed, 5,844 insertions, 5,245 deletions. Nothing is staged or committed.

**Files changed in this phase.** Code: `src/main/mlx/simple_gpu_budget.f90`, `src/main/mlx/simple_gpu_traffic_tester.f90`,
`src/main/strategies/search/simple_matcher_gpu_pass.f90`, `src/main/pftc/mlx/simple_pftc_match_device_mlx.f90` (the
fix above). Documents: `AI_notes/policies/mlx_backend_policy.md`, `AI_notes/policies/mlx_reconstruction_policy.md`,
`AI_notes/policies/3D/refine3D_policy.md` (the corrections); `AI_notes/guides/blackwell_test_handoff.md` (the
steps for the particle flow on CUDA); `AI_notes/notes/README.md` (the index row);
`AI_notes/notes/planned/gpu_particle_flow_report.md` (new); this plan (the file table's row, this entry).

**Exit.**

- *The seed rule's verdict at the top of the report, whatever it is:* passed; it is the report's first sentence,
  with the number of seeds it rests on and the tree it was run on.
- *Every gate of section 7 once more:* above, on the final tree; the memory rule in every GPU record of the
  confirmation block.
- *The report in the how-to's order, with the steps for the Blackwell host:* `gpu_particle_flow_report.md`.
- Not a stop of section 7: the memory rule's breach was a gate that could be made to pass, and passes.

**What it means, in short.** On this Mac a `solve3D` run on the new GPU route takes about a fifth of the CPU-only
wall on streptavidin, TRPV1 and FlhB and half on beta-galactosidase, and seed by seed it ends where the CPU-only
route ends on three of the four sets; on FlhB it ends one to three shells lower, which is not explained. The
last block also showed that the several-state passes had been over their memory share since Phase 1 without a
gate noticing; that is fixed and confirmed, at no cost in time. What nobody has run: an NVIDIA card, Linux, and
the seed rule at the plan's full number of seeds.
