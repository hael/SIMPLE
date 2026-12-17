# The particle's work flows through the GPU: `prob` and `prob_neigh` in one pass over the card

Status, 2026-12-16: approved for one unattended run on the M5 Ultra (`gpu_particle_flow`). Supersedes
[`relion_gpu_practices.md`](relion_gpu_practices.md) (its run ended on 2026-12-16 and kept nothing) and the held
Phase 6 of [`mlx_backend_polar_matching.md`](mlx_backend_polar_matching.md). No pinned base (ruled 2026-12-08 and
2026-12-13; this departs from `doc/how2s/how2write_agent_plans.md`, "Pin the base"): written against SIMPLE
`ca9675e8c` and mlx-fortran `6a12aae`, the head of its `main` on GitHub that SIMPLE's build fetches (the checkout
`~/src/mlx-fortran` is three commits behind and cannot build this base); Phase 0 re-reads every premise on the two
heads and records the commits it builds. Depends on: the prototype of section 1 (validated on the M5 with four real
sets: yes; several states, `geom`, uncropped passes, CUDA: no). Queue:
[`local_backend_resident.md`](local_backend_resident.md) has been running on a machine at work since 2026-12-15 and
edits `simple_strategy3D_matcher.f90` and `src/main/mlx/simple_gpu_device.f90` too, so whichever lands second is merged
by hand. This plan goes before [`mixed_cpu_gpu_parts.md`](mixed_cpu_gpu_parts.md), which edits the same matcher files
and whose case for CPU lanes beside GPU lanes has to be read again afterwards, because a GPU lane gets several times
faster.

Terms. A *part* is the share of the particles one worker matches in an iteration. Matching a particle scores it
against every reference at every in-plane rotation (its *rows*), keeps its likely references (its *pool*), *screens*
each pooled pair over a lattice of shifts, and *refines* the best `projs_ns` pairs. The *residual* is the particle
less its reference at the committed pose, shell by shell, from which the noise model is made. A particle's
*observation* is its cropped half transform, which the partial reconstruction inserts. *Early*, *dense* and *late*
are stages 1 and 2, 3 to 5, and 6 to 8 of `solve3D`. Losses are in nats, at the particle's temperature.

## 1. Why

On today's GPU route a particle goes in and out of the card at every step: the host prepares it, the card scores it,
the host pools it, the card screens it, the host refines it, computes its residual and inserts it. A prototype that
keeps it on the card ran whole `solve3D` jobs on the M5 (seconds, three parts of ten threads):

| Set, particles a pass | CPU route | GPU route today | Prototype | Today over prototype |
| --- | ---: | ---: | ---: | ---: |
| Streptavidin, 5,004 (mean of 3 seeds) | 387 | 258 | 87 | 3.0 |
| Beta-galactosidase, 1,519 (mean of 3 seeds) | 259 | 204 | 134 | 1.5 |
| TRPV1, 10,000 (1 seed) | not run | 876 | 241 | 3.6 |
| FlhB, 10,000 (1 seed) | 1,730 | 837 | 272 | 3.1 |

The first two rows' controls are three-seed runs of 2026-12-15 at `9c2ca0097`; at `ca9675e8c` seed 1 takes 236 and
200 s on today's route, ratios of 2.8 and 1.5. FlhB's CPU run is of 2026-12-13 (`d062988d`), and today's route made 17
more late passes there than the prototype (of 6.7 s each): at equal passes its ratio is 2.7. TRPV1's two runs made the
same 110. Final resolution (FSC 0.143) agrees within a shell on the first three sets; on FlhB the prototype ended
three shells finer, which one seed does not settle.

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

The prototype is a patch of 20 files on `ca9675e8c`, `~/agent_runs/gpu_flow/handover/gpu_flow_v6d.patch` (sha256
`ea3bb227…dd2c`), its build `~/agent_runs/gpu_flow/v6d`, its log `~/agent_runs/gpu_flow/NOTES.md`; the scripts in
`~/agent_runs/gpu_flow/tools` run the sets and split the matcher's time. It is Metal only, for one state and cropped
passes, up to 508 rotations, with module-level state, no port, no budget and no tests.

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
   the end of every pass: without that a long-lived worker grew to 22 GB. The resources' estimates count all of it.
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
15. Every kernel carries its CUDA text. What CUDA lacks (SIMD-group reductions, the 8 by 8 matrix products) sits
    behind the prefixes' macros with a plain form. On the Mac the CUDA texts pass clang's CUDA front end and run on
    the CPU through a small shim on unit cases. That shows the text is right, not that it is fast: nothing is
    claimed for CUDA, and the report lists the steps for the Blackwell host.
16. The final block asks how often each route ends in a poorer solution. That needs many seeds of both, 24 of
    streptavidin and 10 of TRPV1, and takes about eight hours of the machine, most of it today's route. The
    several-state runs come on top: 6 to 7.5 hours each on dell2's CPU, timed here by Phase 0.
17. Blocks, as before: control and candidate built from one tree pair, run interleaved on a quiet machine (load at
    most 3 before a run, `uptime` in every log); a number judges only its block. Main layout, with `mlx=yes`:
    `nparts=3 ncunits=3 nthr=10`; also one part of ten threads, and resident lanes (`qsys_name=local_resident`).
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
- **Phase 4, the view refinement's loop,** if decision 14 says so. Exit: the view policy's tolerances; quality rule;
  kept if it takes at least 5 % off a late pass on one set and costs no set 2 %, otherwise restored and recorded.
- **Phase 5, the final block and the report.** In the main layout, both routes: streptavidin at seeds 1 to 24, TRPV1
  at 1 to 10, beta-galactosidase and FlhB at 1 to 3, the several-state set. Then the new route with one part, and
  both routes on resident lanes, at seed 1. Skill edits are proposed in the report, not applied.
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
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill_flow.f90` | new: the dense table's fill on the GPU route | 1, 2 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill_tiles.f90` | deleted | 1 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90`, `src/main/strategies/search/probabilistic/simple_eul_prob_fill_blocks.f90`, `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90`, `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | the fill's shared stages; the profile's lines | 1, 2 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_neigh.f90` | the neighbourhood modes on the device; the view solves | 2, 3, 4 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill_tester.f90`, `src/main/strategies/search/probabilistic/simple_eul_prob_tab_tester.f90` | the tables' tests through the stand-in | 0, 1, 2 |
| `src/main/strategies/search/simple_matcher_gpu_pass.f90` | new: the pass's route, budget, traffic, devices and kept observations | 1, 2, 3, 4 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90`, `src/main/strategies/search/simple_matcher_ptcl_batch.f90`, `src/main/strategies/search/simple_matcher_ptcl_io.f90`, `src/main/strategies/search/simple_matcher_pftc_prep.f90`, `src/main/strategies/search/simple_matcher_3Drec.f90` | the pass's steps on either route | 1, 2, 3, 4 |
| `src/main/strategies/search/simple_matcher_memory.f90`, `src/main/strategies/search/simple_matcher_memory_tester.f90`, `src/main/resources/simple_refine3D_demand.f90`, `src/main/resources/simple_resource_plan_tester.f90` | host and device bytes of a pass | 1, 3 |
| `src/main/strategies/search/simple_strategy3D_alloc.f90`, `src/main/strategies/search/simple_strategy3D_srch.f90` | the table of nearest directions | 3 |
| `src/main/sigma2/simple_euclid_sigma2.f90` | the residual taken over from the card | 3 |
| `src/main/image/simple_ptcl_prep_device.f90`, `src/main/image/simple_ptcl_prep_device_factory.f90`, `src/main/image/simple_ptcl_prep_device_tester.f90` | new: the preparation's port, factory and tests | 3 |
| `src/main/image/mlx/` | the preparation's device | 3, 5 |
| `src/main/volume/simple_rec_insert_device.f90`, `src/main/volume/simple_rec_insert_device_factory.f90`, `src/main/volume/simple_rec_insert_device_tester.f90` | new: the insertion's port, factory and tests | 3 |
| `src/main/volume/mlx/` | the insertion's device | 3, 5 |
| `src/main/volume/simple_reconstructor.f90`, `src/main/volume/simple_reconstructor_tester.f90`, `src/main/volume/simple_rec_lattice.f90` | the point group on the finished grid; the accumulators taken over | 3 |
| `src/main/strategies/parallelization/simple_rec3D_exec.f90`, `src/main/strategies/parallelization/simple_rec3D_strategy.f90` | the reconstructions outside the matcher | 3 |
| `src/main/mlx/` | the array holder (its device part in a new folder `mlx` below), the budget and traffic kinds | 1, 3, 4, 5 |
| `src/main/commanders/test/`, `src/main/ui/simple_test/` | the double-precision reference and stand-in, the bench, the suites, the key of the high-level entries | 0, 1, 2, 3, 4, 5 |
| `scripts/checks/mlx_seam.py`, `production/CMakeLists.txt` | the holder's exception and its plant; names and comments of the tile route | 1, 3 |
| `scripts/run_mlx_qualification.sh`, `scripts/mlx_cuda_text.py`, `scripts/mlx_cuda_shim.cpp` | the CUDA texts on the Mac; the last two new | 0, 1, 2, 3, 4, 5 |
| `doc/policies/mlx_backend_policy.md`, `doc/policies/mlx_reconstruction_policy.md`, `doc/policies/3D/refine3D_policy.md`, `doc/policies/3D/reconstruct3D_policy.md`, `doc/policies/resources_policy.md` | each in the phase that changes what it describes | 1, 2, 3, 4, 5 |
| `doc/code_overview/code_base_map.md`, `doc/for_developers/guides/blackwell_test_handoff.md`, `doc/implementation_notes/README.md` | the map, the Blackwell host's steps, the index row | 1, 3, 5 |
| `doc/implementation_notes/planned/gpu_particle_flow_report.md` | new: the report | 5 |
| `doc/implementation_notes/planned/gpu_particle_flow.md` | Progress | each |

## Progress

(one entry per phase, written by the run)
