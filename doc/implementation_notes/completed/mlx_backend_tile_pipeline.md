# The MLX backend's tile pipeline: the copies made on the device, their shared half, the device beside the team's searches

Delivered, 2026-12-11: the fourth run (`mlx_backend_d`) carried the plan out
([report](mlx_backend_tile_pipeline_report.md)) and its work is on master (`287e7e096`). The status line below is
the plan's own, as written.

Status, 2026-12-10: planned. Base: `93c642052` (the code check and the gates below were made at `5748397c7`;
the one commit between, on the wave reference sets and the stage-7 FSC handoff, touches no file of this plan).
Supersedes: none; it continues
[`mlx_backend_polar_matching.md`](../planned/mlx_backend_polar_matching.md) ("the first plan": its decisions are cited as
"first plan's decision N", and its Phase 6, the searches on the device, stays held). Depends on: the GPU route of
the dense table as committed at the base (validated: yes, the third run's two ten-seed verdicts and this
session's gates); mlx-fortran at the head of the maintainer's checkout, `c7f3058` when this was written
(validated: yes for what the route uses today; its forward complex transform `mlx_fft` is unused by SIMPLE so far).
To be run unattended on the Apple M5 Ultra as `mlx_backend_d`.

## 1. Why

*Measured* by the third run (`mlx_backend_c`, its tree at `8a9cb7f03`; beta-galactosidase (bgal) and streptavidin
(strep), 3 parts of 10 threads, read from the parts' BENCH records by the maintainer's session on 2026-12-10):

- The dense rows on the device are worth their place: bgal's host score loop is 530 thread-seconds a run over
  the parts, 53 s of a team's wall, and the device's rows take 16 s.
- The joint in-plane screen on the device takes the wall a ten-thread team took: bgal 34 s on the device against
  33 s of team wall (332 thread-seconds), strep 270 s against 351 s. The route's whole gain on bgal, 17 s of the
  140 s of a run's dense iterations, is the rows'.
- While the device works the team waits. Of the slowest part's fill region, summed over a run's dense
  iterations, the device's calls are 17 s of 49 s on bgal and 96 to 98 s of 209 to 215 s on strep. If the device
  worked beside the team's searches the region could fall to 33 s on bgal and to 143 to 147 s on strep (the
  ceiling: all of the device's seconds beside host work).
- The host makes every shifted copy of a tile's particles and sends them: 0.62 GB a part and dense iteration on
  bgal against 32 MB of particle terms for the rows, and a part's resident set grows from 3.9 to 7.3 GB at 3
  parts (11 GB at one part). No budget counts those bytes, on a machine whose GPU shares the host's memory.
- Half of every copy does not depend on its shift (below, "What the code check found").

The maintainer's rulings on direction are decisions 1 and 2. These numbers say where to look; none is a floor.
The ceiling is a hypothesis that Phase 3's wall account tests.

## What the code check found (at `5748397c7`)

- *A copy.* `shiftrows_copies` (`simple_polarft_shiftrows.f90`) fills `copies(2 nkb, copy, rotation bin)`: copy 1
  from the particle's memoised terms, copies 2 to `nsh` from `memoize_shifted_ptcl` (`simple_polarft_memo.f90`).
  That routine multiplies the particle's polar transform by its CTF and by the conjugated shift phases
  (`gen_shmat4aln`) over rotations 1 to `pftsz`, mirrors the conjugate to `nrots`, transforms along the rotation
  (FFTW) and writes rows `nk+1..2nk` as that transform times `-2 sigma2` weights of the particle's half. Rows
  `1..nk` are `ft_ptcl_wterms(1:nk,...)`, the same for every shift. So of a copy's `2 nkb` band rows the first
  `nkb` are shared by all the copies of a particle. A shifted copy is not a phase factor on the memoised terms:
  the phases multiply before the transform.
- *The host's sums.* `tile_rows` forms every bin's product with `cgemm` over all `2 nkb` rows. Splitting it would
  change the CPU route's rounding (decision 5).
- *The device's sums.* Kernel `simple_pftc_joint_inpl_screen_sums` (`simple_pftc_joint_inpl_screen_mlx.f90`) sums
  each copy's terms with the reference's over `K = 2 nkb` rows in order, with fused multiply-adds, the shared
  rows first. A sum of the shared rows taken once a pair and bin and used as the start of every copy's sum is
  the same sequence of operations: the device's sums can keep their bits.
- *Who makes the copies today.* `submit_tile_joint_inpl_screen` (`simple_polarft_tiles.f90`) allocates the whole
  tile's copies and fills them on the team inside the submit; the port's `submit_joint_inpl_screen`
  (`simple_pftc_device.f90`) takes them. The stand-in device (`simple_test_pftc_host_device_fixture.f90`) runs
  the host's rows on the copies it is given.
- *The tile loop.* `eul_prob_fill_tiles%run`: for each half, for each tile: the seeds on the team; the rows
  submitted and collected; the candidate pools on the team; the joint in-plane screen submitted and collected;
  the tile killed; `keep` and `refine` on the team. One tile is alive at a time. All four tile calls stop when
  called inside a parallel region (`OMP_IN_PARALLEL`), and a submit evaluates what it submits (first plan's
  decision 48).
- *The timers.* `tile_times(1:4)` are the submitting thread's seconds for the rows' and the screen's submits
  and collects; the screen's submit includes the copies made on the team, and its wall is also added to the
  refinement's thread-seconds.
- *Tiles a pass.* The tile loop is inside the loop over the two halves. In the third run's records a part's
  pass is 2 tiles on bgal (one a half; 4 in a few iterations) and 8 on strep; a bgal part fills 448 to 496
  particles a dense iteration. The seeds and the candidate pools are loops on the team.
- *The library.* mlx-fortran `c7f3058` binds `mlx_fft` and `mlx_ifft`; the screen's engine uses `mlx_ifft`.

## 2. Contract

- With the key off (`mlx=no`, the default) every result is the base's, byte for byte, and no line of this plan's
  code runs: the CPU route's files are not edited (the file table has none of them) and a part record shows zero
  library calls.
- The host's rows (`simple_polarft_shiftrows.f90`) and the shifted memo (`simple_polarft_memo.f90`) are the
  definition of the joint in-plane screen. Neither is edited.
- The GPU route's results: after Phase 1 the base's GPU route bit for bit; after Phase 2 inside the screen's
  frozen acceptance (section 6); after Phase 3 Phase 2's bit for bit, at one thread and at a team.
- The seam's rules as `simple_check.py mlx_seam` holds them; one tile on the device at a time; the memory rule
  (MLX's peak less the resident references within the budget's tile); every kernel proven at the load, from one
  text for Metal and CUDA.
- The library is called from one thread only: the thread that runs the fill outside its parallel regions, which
  is the primary thread inside them (decision 6).
- No new command-line key, no environment variable, no edit of mlx-fortran.

## 3. Decisions and rulings

1. (2026-12-10, Hans: "M5 first, NVIDIA second"; then "It is a priority ranking, not a "make it run but don't
   care about performance" situation. We know that NVIDIA chips would benefit from having the data transferred
   once and all compute executed on the device. The question is if we can make that run well on the M5?")
   **Ruled.** The route is judged on the M5 at 3 parts of 10 threads. Its form is the one a card needs: what a
   tile needs is sent once, and the rows, the copies and the screen are computed on the device.
2. (2026-12-10, Hans: "we should select a middle way, not over-optimize, but also not leave performance
   optimizations that are straightforward to make hanging since we are anyway working in the area") **Ruled.**
   This plan takes the three changes of decisions 3, 4 and 6 and tunes nothing else.
3. **The copies are made on the device. Ruled.** For a tile the host sends once, beside what the
   rows already took: each particle's CTF-weighted polar transform on the map's band (`pftsz` by `nkb` complex),
   the half's `-2 sigma2` weights, and each map's shift phases as the host computes them (`gen_shmat4aln`, single
   precision: `pftsz` by `nkb` by `nsh` complex a map). The device multiplies, mirrors, transforms along the
   rotation with `mlx_fft` and weights, in chunks the budget counts. The host uploads no copy and holds none.
   What is given up: the device's screen no longer starts from the host's copies bit for bit. The frozen
   acceptance of section 6 is not moved for it. If the device's copies cannot meet it after diagnosis, the
   fallback is the host's shifted half uploaded (half of today's bytes), recorded as such: not a stop.
4. **The shared half is summed once on the device. Ruled.** The shift-independent rows of a
   particle's copies are held once a particle, not once a copy; a pair's sum over them is taken once a bin and
   starts each copy's sum, in today's order. Phase 1 does this with the host's copies still uploaded (the shared
   rows once a particle, the shifted rows a copy), so that its gate is bit identity.
5. **The shared half on the CPU route is another run's. Ruled.** It would save about half of
   the host's products (*measured*: products are 186 of bgal's 1,700 and 1,279 of strep's 7,156 fill
   thread-seconds a run, so about 5 and 9 % of the fill), but it changes the rounding of the default route for
   every user, and a change of a CPU kernel is measured on both architectures before a commit
   (`doc/how2s/how2write_agent_plans.md`, section 6). This run is on the M5 alone and keeps the key-off
   identity. A short plan for the Dell and the Mac follows this one.
6. **The device works beside the team's searches, driven by the primary thread. Ruled.** While
   the other threads run `keep` and `refine` of tile t, the primary thread runs tile t+1's device lane: its
   seeds, its rows submitted and collected, its candidate pools, its joint in-plane screen submitted and
   collected; then it joins the searches. The tiles of a pass are one sequence across the two halves (bgal has
   one tile a half: within a half nothing would overlap). The next tile's seeds and candidate pools, loops on
   the team today, run on the primary thread alone in the lane: their cost there is not measured yet, Phase 0
   measures it, and the keep rule judges the net. In OpenMP terms: one parallel region, a `masked` block for the device
   lane without a barrier, then the dynamic loop of the searches. The first tile's device lane runs alone; the
   last tile's searches have the whole team. The submits stay evaluating (first plan's decision 48): nothing
   asynchronous is asked of the library. The four tile calls change their rule from "outside every parallel
   region" to "from the primary thread". The device holds one tile at a time, as now; the host holds the
   records of two. Every draw is keyed on the particle and the reference, so the results do not change.
7. **Tiles a half. Ruled.** The tile's capacity stays the budget's. Phase 3 measures bgal and strep seed 1 with
   a half cut into at least 1, 2 and 4 tiles (an instrumented copy, never the repository) and reports the fill
   region's wall; the cut is adopted in the repository only by decision 10's rule, as a named constant in
   `simple_defs_pftc.f90`.
8. **The screen's acceptance is the first plan's, frozen.** Section 6 quotes it with its origins.
9. **The real-data verdict is the first plan's, read once.** Section 6.
10. **Keep rules, fixed before the data. Ruled.** (*guessed* margins on *measured* noise floors):
    - Phase 1 is kept if the screen's device seconds of bgal seed 1 (the parts' `fill joint screen submits (s)`
      and `collects (s)`, summed) are at most Phase 0's larger of two runs plus their difference.
    - Phase 2 is kept if the same sum is at most 1.10 of Phase 1's and the particle bytes sent a part and dense
      iteration fall below 100 MB on bgal (*derived*: 32 MB today for the rows, twice that with the transform).
    - Phase 3 is kept if the slowest part's fill region wall, summed over the dense iterations, falls on bgal
      seed 1 by more than Phase 0's difference between its two GPU runs, and on strep seed 1 by at least 10 %.
    - A cut of decision 7 is adopted if it lowers that wall by at least 5 % on both sets against the next
      coarser cut.
    A change that fails its rule is restored and recorded with its numbers and its mechanism; that is a result,
    not a stop.
11. **The Blackwell visit stays the maintainer's, beside the run** (first plan's decision 57). Every new kernel
    is written once for Metal and CUDA as the engine's are; nothing about NVIDIA is claimed from the M5.

Decisions 3 to 7 and 10 were put to Hans as recommended on 2026-12-10, after a walk through each, and ruled
together: "Rule as recommended".

Defaults taken without a question: the run's name `mlx_backend_d`; the transform sent for the copies is counted
under the traffic's `particle terms` and the phases under `reference terms` (no new BENCH key); the constant of
decision 7, if adopted, is `PFTC_TILES_PER_HALF`.

## 4. Not in this plan

- The searches in the cells on the device (first plan's Phase 6, held; the toy gained 1.10 on the disk).
- The shared half on the CPU route (decision 5); any edit of `simple_polarft_shiftrows.f90`,
  `simple_polarft_memo.f90`, the block fill or any CPU kernel.
- A device state that outlives an iteration (a part's GPU start-up is about 4 s of bgal's 123 s of dense
  iterations: a persistent worker is a later plan).
- A tandem one level up, in the matcher: the next batch read and prepared, or the previous one reconstructed,
  while the device works. On bgal a part runs one batch an iteration, and reading with preparation is about 4 s
  of a part's 75 s. It is the pairing that matters once the searches leave the host; nothing here precludes it.
- An asynchronous submit; more than one tile alive on the device.
- The neighbourhood and 2D tables, the seeded path, the students' fills, the classic strategies.
- Any toy or oracle; any edit in mlx-fortran (a defect or a missing procedure goes under "For mlx-fortran" in
  the report).
- A recommendation of `mlx=auto` on NVIDIA nodes.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement only | builds, gates, counts, identity base against base, the two profiles |
| 1 | identical on the GPU route; nothing on the CPU route | GPU route bit for bit against Phase 0; key off byte for byte; keep rule |
| 2 | rounding changes on the GPU route; nothing on the CPU route | the screen's acceptance; the memory rule; key off byte for byte; keep rule |
| 3 | identical on the GPU route; nothing on the CPU route | GPU route bit for bit against Phase 2 at one thread and a team; stress; key off byte for byte; keep rule |
| 4 | measurement only | the two ten-seed verdicts; the wall account; the layouts |
| 5 | documents | the fast gate; the docs checks |

## 6. Acceptance

Every number here was frozen by the first plan's section 6 before the run it judged, or is written by Phase 0
before the phase it judges.

- *Key off.* The sixteen `suite=fills` identity files of `polar_matching_bench` at one thread and the
  `simulated_workflow suite=6vxx` identity, each against Phase 0's (base against base first); zero library calls
  in every part record of one `solve3D` run.
- *GPU route, bit for bit* (Phases 1 and 3). The tile fill on the device at the bench's cases with fixed tiles:
  every distance, rotation, shift and width of its output, one thread and a team of ten, against the earlier
  phase's dump (Phase 0 makes the dump on the base and proves it repeatable, base against base, before it is a
  gate). An item that cannot be made identical is restored and recorded; nothing is rerun until it passes.
- *The screen's acceptance* (Phase 2; suite `mlx` at its twelve half-cases and the device's tester). A mode's
  loss within 2e-6 of the host's rows' and its width within 1e-3 pixels (*measured* headroom: 1.7e-7 and 3.3e-4
  with the host's copies; the toy's float32 copies measured 1e-6); what the refinement ends with after either
  form, the pairs worse less those better beyond 0.01 of a log-probability, within twice the root of their sum
  plus one; a pair without a finite loss invalid as the host makes it; repeatable; independent of the tile.
- *The memory rule.* MLX's peak less the resident references is at most the budget's tile, in the device's
  tests and in every part record of every GPU run; the chunk count names every array alive while copies are
  made, the full-length transform included.
- *The real-data verdict* (Phase 4, read once). Bgal and strep, seeds 1 to 10, `mlx=yes`, 3 parts of 10 threads,
  on a frozen install of the final tree, against Phase 0's CPU before-profile of the same seeds: a set passes if
  the median final resolution of the ten is inside the profile's range and at most one run is outside the range
  widened by one Fourier shell.
- *The fast gate's entry.* `unit_pftc_align2D3D` within 12 s in Release and 40 s in Debug (*measured* at
  `5748397c7`: 11.6 to 12.0 s idle, 35.6 s). No case is added to it; new cases go to `gpu_route` and
  `lib_polar_matching`.
- *Reported, not gated.* The wall account (four runs of bgal seed 1 and of strep seed 1, CPU and GPU
  interleaved; the table of the third run's `notes_p4_account.md`); the layouts 1 part of 10 threads and 6 of 5;
  bytes sent and fetched by kind; a part's resident set; decision 7's cuts.

## 7. Common rules and stop conditions

- Nothing is done before it is built in the three trees (Release and Debug with MLX, Release without) and run
  with its exit checked. The fast gate after every edit that compiles.
- No floor, tolerance or bound is moved. A comparison is never rerun until it passes. A failing acceptance is
  diagnosed; decision 3's fallback and decision 10's restores are the only ways around one.
- Fix as you go only inside the file table. A defect of the base outside it is recorded for the maintainer.
- Code comments are self-contained: none cites this plan, a decision, a section or any other document.
- Timed steps: the one-minute load at most 2.0 before each (wait at most 30 minutes), nothing else of the run's
  on the machine or the GPU, `env -u MLX_ENABLE_TF32`, `uptime` recorded.
- Experimental variants and instrumented builds are copies under the run's scratch with their patch beside
  them; the repository holds only what the plan adopts.

Stops: a file outside the table; the contract's key-off identity failing; a section-6 acceptance failing after
its fallback; the real-data verdict failing; the base not building or not passing its gate; the GPU not usable
with custom kernels at Phase 0; a decision the code contradicts (say what was found); the library lacking a
procedure decision 3 needs (then decision 3's fallback is taken and the lack is reported, which is not a stop).

Gates no ruling may waive: the key-off identity; the build without MLX passing the fast gate at each phase's
exit; the memory rule; `simple_check.py all` and the formatter's `--check` on every file touched.

## 8. Phases

- **Phase 0, the base measured.** No edit but Progress. The three trees and the fast gate on each (twice on the
  Release ones). `info_machine`: the GPU usable with custom kernels. `test=gpu_route` under both keys and
  `test=lib_polar_matching` in the three trees (*measured* by the maintainer's session at `5748397c7`: 156 of
  156 under either key and 78 of 78 with MLX; 89 of 89, 87 of 88 by design, and 60 of 60 without). The sixteen
  identity files and the 6vxx identity, base against base. The GPU route's dump (section 6), base against base.
  Suite `mlx`. The CPU before-profile (bgal and strep, seeds 1 to 10, and bgal seed 1 once more) and its
  distance from the third run's, seed by seed. The GPU route as it stands on the ten seeds of both sets: its
  verdict must pass. The wall account's base: bgal seed 1 and strep seed 1, CPU, GPU, CPU, GPU. The seeds' and the
  candidate pools' thread-seconds on the GPU route (an instrumented copy if the profile does not hold them). The
  numbers of decision 10 written now.
  Exit: every item recorded with its log; the keep rules' numbers in Progress.
- **Phase 1, the shared half on the device.** The engine holds the shared rows once a particle and sums them
  once a pair and bin; the calculator's submit hands them once.
  Exit: GPU route bit for bit against Phase 0; key off byte for byte; the memory rule; the three trees' gates;
  decision 10's rule, kept or restored.
- **Phase 2, the copies made on the device.** The port's submit takes the transform, the weights and the phases
  in place of the copies; the engine makes the shifted rows in chunks; the stand-in keeps the host's rows bit
  for bit (it makes its copies with the calculator's own `shiftrows_copies`; how it reaches them is read and
  listed in Progress before the first edit). The load proves the new kernel or step, and the one-tile check
  counts it.
  Exit: the screen's acceptance; the stand-in's matrix byte for byte; key off byte for byte; the memory rule;
  no copy allocated on the host on the GPU route (`rg` and the part's resident set); the three trees' gates; the
  probe of skill `simple-dead-code` on every entity that lost its last caller; decision 10's rule, or the
  fallback.
- **Phase 3, the pipeline.** Decision 6 in `eul_prob_fill_tiles%run` and the tile calls' rule; the fill's
  profile gains the seconds of the device lane that ran beside the team. Then decision 7's measurement.
  Exit: GPU route bit for bit against Phase 2 at one thread and at a team; the fill's tester and
  `lib_polar_matching` at 30 threads ten times, bit for bit; a planted call of the device from another thread
  stops with its message, then the plant is removed; key off byte for byte; the three trees' gates; decision
  10's rules, kept or restored.
- **Phase 4, real data.** A frozen install of the final tree. The two ten-seed verdicts. The wall account and
  the layouts. The fill by stage beside Phase 0's GPU runs of the same seeds.
  Exit: both verdicts read once and passed; the tables in Progress.
- **Phase 5, the record.** `doc/policies/mlx_backend_policy.md` (what the route is, the form of decision 1, the
  limits that fell and those that stand), `doc/policies/test_environment_policy.md` where a test changed, the
  index row, and the report `mlx_backend_tile_pipeline_report.md` as `doc/how2s/how2write_agent_plans.md`,
  section 8, orders it: what was learned first, with the wall account's answer in its first paragraph.
  Exit: the fast gate on the three final trees; `git status --porcelain` and `git diff --stat` in the report.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/pftc/mlx/simple_pftc_joint_inpl_screen_mlx.f90` | the engine: the shared rows summed once; the copies made in chunks; the chunk count | 1, 2 |
| `src/main/pftc/mlx/simple_pftc_tile_mlx.f90` | the tile's screen bindings; the thread rule | 1, 2, 3 |
| `src/main/pftc/mlx/simple_pftc_device_mlx.f90` | the load's trial and one-tile check, if needed | 2 |
| `src/main/pftc/simple_pftc_device.f90` | the port: what the screen's submit takes; the thread rule's words | 1, 2, 3 |
| `src/main/pftc/simple_polarft_tiles.f90` | the calculator's tile calls: what it gathers; the thread rule | 1, 2, 3 |
| `src/main/pftc/simple_polarft_calc.f90` | the tile calls' interfaces, if needed | 1, 2, 3 |
| `src/main/pftc/simple_polarft_mlx_tester.f90` | the device's tester | 1, 2, 3 |
| `src/main/commanders/test/simple_test_pftc_host_device_fixture.f90` | the stand-in device | 1, 2, 3 |
| `src/main/mlx/simple_gpu_budget.f90`, `src/main/mlx/simple_gpu_traffic.f90` | the count and the bytes, if needed | 2 |
| `src/defs/simple_defs_pftc.f90` | a shared constant, if needed; the constant of the tiles' cut, if adopted | 2, 3 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90` | the fill's submit and collect of the screen; the device lane's seconds | 1, 2, 3 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill_tiles.f90` | the tile loop | 3 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | the fill profile's lines | 2, 3 |
| `src/main/commanders/test/simple_polar_matching_bench.f90`, `src/main/commanders/test/simple_commanders_test_highlevel_matchbench.f90` | suite mlx and the device checks | 1, 2, 3 |
| `scripts/checks/mlx_seam.py` | the seam check, if a rule's words change | 2, 3 |
| `doc/policies/mlx_backend_policy.md`, `doc/policies/test_environment_policy.md`, `doc/implementation_notes/README.md` | the policy page, the tests' page, the index row | 5 |
| `doc/implementation_notes/completed/mlx_backend_tile_pipeline_report.md` | new: the report | 5 |
| `doc/implementation_notes/completed/mlx_backend_tile_pipeline.md` | Progress | each |

## Progress

(one entry per phase, written by the run)

### 2026-12-10, Phase 0, the base measured: done (real-data runs cut by ruling R12)

The fourth unattended run (`mlx_backend_d`), on the Apple M5 Ultra. Paths below are under the run's directory
`~/agent_runs/mlx_backend_d/`; `keep/` is its `scratch/keep/`, and `C/` is the third run's directory
`~/agent_runs/mlx_backend_c/` (read only). The phase measured and changed no code: the only file it edited is this
note. Words used below: a *part* is one of the worker processes a distributed `solve3D` iteration starts (3 parts
of 10 threads here); the *dense table* is the probability table of `refine=prob`, and its *fill* scores every
particle against every reference direction (the *rows*), then runs the *joint in-plane screen* on each particle's
*candidate pool* (its best references) and the shift *searches*; a *tile* is the run of one half's particles the
device holds at a time; the *device's seconds* are the wall time of the four tile calls (the rows' and the screen's
submits and collects) on the thread that calls the GPU; the fill's *region* is the wall time of the fill in a
part; *thread-seconds* add the time of every thread; *bgal* is beta-galactosidase, *strep* streptavidin; *FSC
0.143* is the resolution, in Ångström, where the Fourier shell correlation of the two half maps falls to 0.143
(smaller is better); *key off* is `mlx=no`, the default CPU route.

*In short.* The base builds in the three trees and passes every gate with the counts the plan names. Key off
repeats itself and the third run's base byte for byte. The GPU route's dump (the tile fill on the device, tiles
fixed at 64 particles) is bit for bit the same from two runs and from one thread and ten: it is a gate for Phases
1 and 3. On real data the GPU route as it stands takes the slowest part's fill region from 65 to 45 s on bgal
seed 1 and from 292 to 217 s on strep seed 1, summed over the dense iterations; of those 45 and 217 s the device's
calls are 18 and 105 s, during which the team waits. The keep rules' numbers are below. One finding needs the
maintainer's eye before Phase 4: this run's CPU before-profile of strep is narrow (3.05 to 3.12 Å on all ten
seeds), and the third run's own GPU runs would fail the verdict against it (see "A risk for Phase 4").

*Rulings applied here for the first time* (`spec/rulings.md`). R1 (the maintainer's checkout only read, its
`.deps/` copied without `mlx/`; the load recorded with every timing). R2 (each timed run waited for a one-minute
load of at most 2.0; the waits were 120 to 360 s, recorded in each run's `run_info.txt`). R3 (HEAD is
`8d0f69a59`, one commit after the plan's `93c642052`: `git diff --stat` between them is this plan, one row of
`doc/implementation_notes/README.md` and four lines of the first plan, no code; mlx-fortran is the plan's
`c7f3058`). R6 (data, mlx-fortran and the earlier runs only read). R7 (this note's Progress is the only edit; the
rows of the file table above and of `spec/file_table.md` are the same). R8 (every run started with
`env -u MLX_ENABLE_TF32`). R9 (the before-profile below is the reference; `C/`'s is its control). **R12**, given
by the maintainer at 16:10 while the phase ran ("this is too extensive testing. It is taking too long"): the
before-profile was finished (strep seeds 9 and 10 in fresh folders, without a load wait, R12e; the interrupted
seed 9 is kept as `keep/real/build_base/strep_s9_lost_r12`, logs only); the GPU route's ten seeds a set were not
run (R12b); the wall account is the GPU route twice a set with the profile's seed-1 runs as its CPU side (R12c);
the two runs that time the seeds and the candidate pools were kept. Numbers the plan asks for and R12 cut are
marked "not measured (R12)". R10 had no run to apply to.

*The commits and the machine.* SIMPLE `8d0f69a596840d050b9a034534219cb57201ef15`, no launch difference
(`state/launch_status.txt` is empty). mlx-fortran `c7f3058bc7f3f06939d660983eff64b207eec831`, its checkout
clean, exported to `keep/src_mlxf`. Homebrew's MLX 0.32.4 and mlx-c 0.8.0; gfortran 16.2.0 (Homebrew GCC), Apple
clang 21.0.0, CMake 4.5.1, Python 3.15.2; macOS 27.2.1 on the Apple M5 Ultra (30 cores, 96 GB). Load at the start
3.40; the idle one-minute load sat near 2 all day (the maintainer's session).

*The base builds and gates* (`keep/build_base*.logs/`, `keep/logs/quiet_gates_p0.log`), from one export of HEAD
(`keep/src_base`). No compiler warning; the linker's two lines about Homebrew's harfbuzz in each tree.

| Tree | Fast gate | `unit_pftc_align2D3D` in the gate (bound) | `gpu_route mlx=auto` | `gpu_route mlx=yes` | `lib_polar_matching` |
| --- | --- | --- | --- | --- | --- |
| Release with MLX (`keep/build_base`) | 15 of 15, four times | 11.47 and 11.49 s after a load of at most 2.0; 11.73 and 11.34 s under the builds (12 s) | 156 of 156 | 156 of 156 | 78 of 78, 29.8 s |
| Release without MLX (`keep/build_base_off`) | 15 of 15, four times | 11.27 and 11.26 s quiet; 11.23 and 11.45 s under the builds (12 s) | 89 of 89, the CPU route | 87 of 88, by design | 60 of 60, 26.4 s |
| Debug with MLX (`keep/build_base_debug`) | 15 of 15, twice | 34.79 s quiet; 36.80 s under the builds (40 s) | 156 of 156 | 156 of 156 | 78 of 78, 100.4 s |

Every count is the plan's. `scripts/simple_check.py all` in the repository passes. `simple_exec prg=info_machine`
of the base build (`keep/logs/info/info_machine_base.log`): Metal, `applegpu_g17d`, 96.0 GiB, largest buffer 58.3
GiB, working set 77.8 GiB, "usable: yes, custom kernels included". `unit_pftc_align2D3D` alone: 18 groups, 8,237
assertions pass. Logs: `keep/logs/chain_p0_checks.log`, `keep/bench/p0_*`.

*Key off, base against base.* `suite=fills` at one thread from the instrumented copy (`keep/src_base_dump`, built
as `keep/build_base_dump`), run twice: sixteen identity files, 16 of 16 the same between the two runs
(`keep/identity/base/fills_t1` is the base for the later phases, `fills_t1_b` the second), and 16 of 16 the same
as the third run's base files (`C/scratch/keep/identity/base/fills_t1`): no commit since then changed a result of
the CPU fill. The suite's own team comparison at 30 threads: every configuration gives the one-thread entries
(`keep/bench/p0_fills_t30`). `simulated_workflow suite=6vxx` at one thread, twice: `test=identity` finds 187
files the same and none differing (`keep/identity/6vxx/cmp_base_a_b`; `base_a` is kept as the base), and all 88
part records of `base_a` show zero library calls.

*The GPU route's dump* (`keep/patches/base_dump.patch`, 125 lines, on the same instrumented copy). The third
run's patch dumps the CPU fills only, so it was extended: a bench suite `gpudump` builds the dense harness with
the GPU as its device and runs the tile fill (`run_fill` with `l_tiles`) at one thread and at the team, writing
every array of the fill's result (each row's distance and drawn rotation, each refined shift, the temperatures,
the seeds, each particle's assigned reference, rotation, distance, shift and shift width, and the insertion's
extras); and the device's tile capacity is fixed at one engine tile (64 particles) so that the dump does not
depend on the budget and a half is several tiles. Run as `suite=gpudump nthr=10 nptcls=320` (the fills suite's
cases: 200 directions, one and two states; 160 particles a half in tiles of 64, 64 and 32). Two runs of the base:
the four files are the same bytes (`keep/identity/base/gpudump_a` and `_b`), and in each run the one-thread file
equals the ten-thread file, for both cases. The dump is therefore a gate for Phases 1 and 3. A later phase
applies the patch to a copy of its tree; the hunk in `simple_pftc_device_mlx.f90` is two lines in
`tile_capacity`.

*Suite `mlx` on the base* (`keep/bench/p0_mlx`, 30 threads, load 1.48 before and 2.26 after): all twelve
half-cases pass, with the numbers of the third run's final tree. Every rule of the screen's acceptance:

| Rule (bound) | Over the twelve half-cases |
| --- | --- |
| a mode's loss against the host's rows (2e-6) | 1.68e-7 to 1.72e-7 |
| its width (1e-3 pixels) | 7.5e-5 to 3.3e-4 |
| modes changed (counted) | 0 in nine, 1 in one, 2 in one of about 14,100 pairs a half |
| the refinement's outcome, pairs worse less better beyond 0.01 (twice the root of their sum plus one) | 0 worse and 0 better on both maps of all six cases (bound 1.0) |
| a pair without a finite loss invalid as the host makes it | held (the device's tester, in `gpu_route`'s 156) |
| repeatable and independent of the tile | true in all twelve |
| memory: MLX's peak less the resident references (the budget's tile, 1,074 MB) | 651 MB (the screen), 235 to 254 MB (the rows) |

The rows' own table: largest relative difference 1.6e-7 (2e-6), changed draws 2.5 to 4.1 in 10,000 pairs and
inside the rate rule in all twelve, no kind mismatch.

*The CPU before-profile* (ruling R9; `keep/real/build_base/<set>_s<seed>`, rows in `keep/real/runs.tsv`, table
`keep/notes_p0_tables.md`, log `keep/logs/chain_p0_real.log`). Twenty-one runs, one at a time, all exit 0.

| Set | FSC 0.143 by seed 1 to 10, Å | Range (in shells) | Widened by one shell | Median | Third run's profile | Seeds that differ from it |
| --- | --- | --- | --- | --- | --- | --- |
| bgal | 4.03 on nine seeds, 4.95 on seed 6; seed 1 again 4.03 | 4.03 to 4.95 (shells 81 to 66 of 326.4 Å) | 3.98 to 5.02 | 4.03 | 3.93 to 4.53, median 4.03 | 6 (4.95 here, 4.53 there), 8 (4.03, 3.93) |
| strep | 3.05 on seed 1, 3.12 on seeds 2 to 10 | 3.05 to 3.12 (shells 45 and 44 of 137.3 Å) | 2.98 to 3.19 | 3.12 | 3.12 to 3.61, median 3.12 | 1 (3.05, 3.12), 5 (3.12, 3.61), 9 (3.12, 3.52) |

The seeds that differ are listed, not judged (R9). The two bgal seed-1 runs: 300.2 and 277.6 s of wall, 99 and 95
iterations, 35 dense in both; the fill's thread-seconds 1,974.6 and 1,894.5 and its region summed over the parts
228.4 and 218.4 s. Strep seeds 9 and 10 started without a load wait (R12e): a profile run's wall is not a timing.

*A risk for Phase 4, for the maintainer.* Section 6 passes a set if the median of its ten `mlx=yes` runs is
inside the profile's range and at most one run is outside the range widened by one shell. On strep that widened
range is now 2.98 to 3.19 Å. The third run saw strep end at 3.52 or 3.61 Å in two of ten runs every time it ran
ten: on the CPU route (3.61 and 3.52) and in both of its GPU sets (3.52 twice in each). Its final GPU set, read
against this profile, has two runs outside and would fail, with nothing changed in the code. So the Phase 4
verdict on strep can fail by the chance of this profile having drawn no such run. The rule is frozen and this
run does not touch it; if it fails that way the plan's stop applies and the numbers will say so. A ruling before
Phase 4 (for example on what the strep range is) would remove the exposure. Bgal has no such exposure (the third
run's GPU sets lie inside 3.98 to 5.02).

*The GPU route as it stands, ten seeds a set:* not measured (R12). By R12b its verdict stands on the third run's
(`C/scratch/keep/real/p4final`: bgal median 4.03 Å, strep 3.12 Å, passed against that run's profile) together
with the finding above that the sixteen key-off identity files are byte-identical to that run's base. What this
phase has of its own: six `mlx=yes` runs (the four of the wall account and the two instrumented ones), all exit
0, in which every part's dense record is on the GPU route and on the tile fill (105 of 105 records in each bgal
run, 129 of 129 in each strep run) and the memory rule holds in every record (MLX's peak less the resident
references at most 0.74 GB on bgal and 0.91 GB on strep, against the tile's 1.07 GB). Their resolutions: bgal
4.03, 3.98 and 4.03 Å, strep 3.12 Å three times.

*The wall account's base* (R12c; `keep/notes_p0_account.md`, made by `keep/tools/wall_account.py` as the third
run's `notes_p4_account.md`; GPU runs `keep/real/build_base/<set>_s1_acct_gpu1` and `_acct_gpu2`, each started
after a load of at most 2.0, part processes watched). The CPU side is the profile's seed-1 runs (bgal two, strep
one), which also waited for the load. Dense iterations only, seconds:

| Item | bgal CPU | bgal CPU again | bgal GPU 1 | bgal GPU 2 | strep CPU | strep GPU 1 | strep GPU 2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| dense iterations | 35 | 35 | 35 | 35 | 43 | 43 | 43 |
| master's wall over them | 125.0 | 123.4 | 108.8 | 108.5 | 366.7 | 299.2 | 296.8 |
| of which the master waits for the parts | 91.8 | 90.4 | 75.3 | 75.0 | 348.0 | 279.5 | 277.1 |
| slowest part, its record's total | 85.2 | 83.8 | 68.9 | 68.2 | 338.1 | 271.7 | 269.0 |
| slowest part: table fill | 66.0 | 65.1 | 45.5 | 45.0 | 292.0 | 217.9 | 216.9 |
| slowest part: reference preparation (holds the GPU's start-up) | 1.5 | 1.5 | 5.8 | 5.7 | 0.9 | 6.0 | 4.5 |
| slowest part: partial reconstruction | 10.0 | 9.7 | 10.1 | 10.0 | 23.6 | 25.5 | 25.5 |
| fill region, summed over the three parts | 176.8 | 174.6 | 123.0 | 122.2 | 857.6 | 638.9 | 635.9 |
| fill thread-seconds, summed over the parts | 1,565 | 1,552 | 767 | 772 | 7,552 | 3,561 | 3,580 |
| whole run's wall | 300.2 | 277.6 | 281.3 | 273.4 | 494.9 | 431.4 | 423.3 |

On the dense iterations the GPU route takes 15.6 s off bgal's 124 s of master wall (13 %) and 68.7 s off
strep's 367 s (19 %); the whole run's wall also moves with the iterations the GPU route does not touch (bgal's
two CPU runs differ by 22.6 s). The full tables, with the neighbourhood iterations and the whole run, are in the
notes file. The wall account's second CPU run of strep and the interleaving CPU, GPU, CPU, GPU: not measured
(R12).

*From the two GPU runs of each set* (`keep/tools/p0_numbers.py`, proven first on the third run's records, where
it gives the plan's section 1 numbers; output beside each run as `p0_numbers.txt`). Sums over the dense
iterations:

| Number | bgal GPU 1 | bgal GPU 2 | strep GPU 1 | strep GPU 2 |
| --- | --- | --- | --- | --- |
| slowest part's fill region wall (per iteration the largest of the parts, summed), s | 45.28 | 44.75 | 217.95 | 216.78 |
| device's seconds in that slowest part, all four calls, s | 18.46 | 17.63 | 105.77 | 103.62 |
| of which the joint in-plane screen, s | 12.60 | 12.07 | 93.46 | 91.57 |
| device's seconds summed over the parts: rows' submits, s | 14.90 | 14.44 | 34.53 | 34.06 |
| rows' collects, s | 0.36 | 0.36 | 1.30 | 1.34 |
| screen's submits, s | 33.44 | 32.25 | 268.95 | 263.76 |
| screen's collects, s | 0.07 | 0.08 | 0.40 | 0.43 |
| screen's submits and collects, s | 33.51 | 32.33 | 269.35 | 264.19 |
| particle bytes sent a part and dense iteration, mean, MB | 754 | 739 | 3,023 | 2,743 |
| the largest such record, MB | 9,248 | 9,629 | 25,563 | 23,544 |
| reference bytes sent a part and dense iteration, MB | 464 | 464 | 224 | 220 |
| candidate pairs sent / variates sent / rows fetched / screen results fetched, MB | 1.2 / 3.6 / 10.8 / 0.9 | 1.2 / 3.6 / 10.8 / 0.9 | 8.6 / 11.6 / 34.7 / 6.0 | 8.6 / 11.6 / 34.7 / 6.1 |
| particles a part and dense iteration; tiles a record | 448 to 591; 2 to 4 | the same | 1,626 to 1,707; 8 | the same |
| a part's peak resident set, GB | 9.48 | 9.35 | 6.69 | 6.05 |
| MLX's peak less the resident references (tile 1.07 GB), GB | 0.74 | 0.74 | 0.91 | 0.91 |

Two things differ from the plan's section 1, which read the third run's tree: the particle bytes on bgal are 0.75
GB a part and dense iteration, not 0.62, and a part's peak resident set is 9.4 GB, not 7.3 (the base is another
commit and this seed-1 run has other iterations; a single record sends up to 9.6 GB). Both make decision 3's
case stronger; neither is a premise the code contradicts.

*The seeds and the candidate pools on one thread* (decision 6; the base's profile folds the pools into the
refinement's thread-seconds and its seed timer reads zero on this path, so an instrumented copy
`keep/src_base_lane` with `keep/patches/lane_times.patch`, 88 lines, built as `keep/build_base_lane`, times each
call of the two loops in `eul_prob_fill_tiles%run` by thread and each loop's wall; runs
`keep/real/build_base_lane/<set>_s1_lane`, `mlx=yes`, load waited). Summed over the dense iterations:

| | bgal seed 1 | strep seed 1 |
| --- | --- | --- |
| seeds: thread-seconds, the three parts / the slowest part | 0.03 / 0.01 | 0.12 / 0.04 |
| candidate pools: thread-seconds, the three parts / the slowest part | 4.25 / 1.55 | 15.74 / 5.25 |
| candidate pools: the team's wall for the loop today, the slowest part | 0.18 | 0.60 |
| slowest part's fill region wall in this run, s | 44.82 | 216.34 |

So the device lane of Phase 3 will carry, on the primary thread, about 1.5 s more on bgal and 5.2 s more on strep
than the 0.2 and 0.6 s the team takes for them today: 1.4 and 4.6 s added to a lane of about 18 and 105 s. The
seeds cost nothing on this path. If every second of the device's calls ran beside host work, the slowest part's
region could fall from 45 to about 27 s on bgal and from 217 to about 113 s on strep, before the pools' 1.4 and
4.6 s; that is the ceiling Phase 3 tests, not a floor.

*Decision 10's numbers, written before the phases they judge* (origin: *measured* here, on `keep/build_base`,
bgal seed 1 and strep seed 1, the two GPU runs above).

- Phase 1 is kept if the screen's device seconds of bgal seed 1 (the parts' `fill joint screen submits (s)` and
  `collects (s)`, summed over the dense iterations) are at most **34.69 s**: the larger of the two runs, 33.51,
  plus their difference, 1.18.
- Phase 2 is kept if the same sum is at most 1.10 of Phase 1's and bgal's particle bytes a part and dense
  iteration fall below 100 MB (the plan's bound); today 754 and 739 MB.
- Phase 3 is kept if the slowest part's fill region wall, summed over the dense iterations, falls on bgal seed 1
  by more than **0.53 s** (45.28 less 44.75, the two runs' difference) and on strep seed 1 to at most
  **195.10 s** (90 % of the smaller run, 216.78).

*Kept for the later phases* (`keep/`, 23 GB): the three base trees and the two instrumented ones with their
sources and patches; `identity/base/fills_t1`, `identity/base/gpudump_a`, `identity/6vxx/base_a`; `real/` with
the 27 finished runs (logs, part records, final maps) and `runs.tsv`; `tools/` (the third run's scripts with
this run's paths and the renamed record keys, and `p0_numbers.py`, `p0_tables.py`, `acct_tables_r12.py`,
`chain_p0_*.sh`); the notes files. No job of the run is left running.

*Exit items.* Builds, gates and counts: the table above, with logs. `info_machine`: usable with custom kernels.
Identity base against base: the sixteen files, the 6vxx run and the GPU dump, all identical. Suite `mlx`: passes.
The before-profile: 21 runs, with its distance from the third run's. The GPU route on ten seeds: not measured
(R12), standing on the third run's verdict. The wall account's base: the R12 form. The seeds' and the pools'
thread-seconds: measured. Decision 10's numbers: written above. The file table's rows equal
`spec/file_table.md`'s.

### 2026-12-10, Phase 1, the shared half summed once on the device: done, kept

Same run, same machine; paths as in the entry above (`keep/` is `~/agent_runs/mlx_backend_d/scratch/keep/`). A
*copy* is a particle's polar transform shifted to one point of a shift lattice, as the joint in-plane screen
scores it: `2 nkb` band rows a rotation bin, of which the first `nkb` do not depend on the shift (the *shared
rows*) and the last `nkb` do (the *shifted rows*).

*In short.* The device now holds a particle's shared rows once, sums them with each reference once a pair and
bin, and starts every copy's sum from that value. The GPU route's results are bit for bit Phase 0's, key off is
byte for byte, and the screen's device seconds on bgal seed 1 fell from 33.5 and 32.3 s to 29.2 s (bound 34.69 s):
kept. The particle bytes sent a part and dense iteration fell from 754 and 739 MB to 387 MB.

*Read before the first edit* (the code at the phase's start, `keep/phase1_start/`).

- *The layout of the copies.* The calculator's `submit_tile_joint_inpl_screen` gathered
  `copies(2 nkb, pftsz+1, ncopies)` from each thread's rows work, one array for the whole tile. The device's tile
  cut the pairs of a map into chunks and uploaded for each chunk `cp(2, 2 nkb, ncp, pftsz+1)` in float32 (real and
  imaginary parts; MLX sees it as `(n1, ncp, K, 2)` with `K = 2 nkb` and `n1 = pftsz+1` bins), a particle's copies
  once however many of its pairs the chunk holds.
- *Which rows are shared.* Rows `1..nkb` of every copy of a particle are the same bits: `memoize_shifted_ptcl`
  copies `ft_ptcl_wterms(1:nk,...)` into each bank and `shiftrows_copies` takes rows `1..nkb` of it; only rows
  `nkb+1..2 nkb` carry the shift.
- *The kernel `simple_pftc_joint_inpl_screen_sums`.* One thread took a block of 4 copies by 4 pairs of one
  particle at one bin, set 16 real and 16 imaginary sums to zero, and for `kk = 0..K-1` in order (the shared rows
  first, the reference's row `kk` for them and row `nk + kk - nkb` for the shifted ones) added four fused
  multiply-adds a sum: `re += cr*gr`, `re += ci*gi`, `im += ci*gr`, `im -= cr*gi`. Each sum is its own chain, so
  a pair's value does not depend on its block. The bins are then weighted (1 at the ends, 2 between) for the
  inverse transform.
- *What a chunk uploads:* the copies, three group labels a particle, a reference and four parameters a pair, and
  the map's five measures a copy.
- *What `chunk_bytes` counts:* the copies and a contiguous copy of them, a pair's sums, complex bins and their
  copy, the transform's input, output and two work buffers, its real part and a copy, the pairs' parameters and
  results, the groups' labels and the map's measures, as if all were alive at once.

*What changed* (6 source files, 176 lines added, 88 removed; nothing of the CPU route).

- `src/main/pftc/mlx/simple_pftc_joint_inpl_screen_mlx.f90`: a new kernel `simple_pftc_joint_inpl_screen_shared`
  sums the shared rows of 4 pairs of one particle at one bin, from zero, in the old order, and writes them
  unweighted; the sums kernel starts each of its 16 sums at its pair's shared sum and adds the copy's `nkb`
  shifted rows in the old order. Together they are the old sequence of operations, split where the value is
  stored. Both are one text for Metal and CUDA, as the others. The load's trial (`prove`) runs both.
  `chunk_bytes` counts the shifted rows a copy and the shared rows a particle (each with a contiguous copy) and
  the shared sums (16 bytes a pair and bin).
- `src/main/pftc/mlx/simple_pftc_tile_mlx.f90`: a chunk uploads `sh(2, nkb, ng, pftsz+1)`, the shared rows once
  a particle, and `cp(2, nkb, ncp, pftsz+1)`, the shifted rows a copy; both are counted under the traffic's
  particle terms.
- `src/main/pftc/simple_pftc_device.f90` (the port): the screen's submit takes `shared(nkb, pftsz+1, nptcls)`
  and `copies(nkb, pftsz+1, ncopies)`; its words say so, in host terms.
- `src/main/pftc/simple_polarft_tiles.f90` (the calculator): the submit gathers the shared rows from each
  particle's first copy and the shifted rows of every copy; the host's array of copies is half its size.
- `src/main/commanders/test/simple_test_pftc_host_device_fixture.f90` (the stand-in): the new argument; it
  reads neither, as before (it runs the host's rows on the calculator it holds).
- `src/main/pftc/simple_polarft_mlx_tester.f90`: the direct call of the port in the kinds test passes the shared
  rows (finite for one particle, not finite for the other).

The thread rule, the tile calls' order and the fill are untouched. `simple_polarft_calc.f90`, the fill and the
bench needed no edit.

*Exit items.*

| Item | Result | Evidence |
| --- | --- | --- |
| GPU route bit for bit against Phase 0 | the four dump files (tile fill on the device, tiles fixed at 64, one thread and ten, one and two states) are Phase 0's bytes; run once | `keep/logs/phase_dump_p1.log`, `keep/identity/p1/gpudump` |
| key off byte for byte | the sixteen `suite=fills` files at one thread: 16 of 16 the same; `simulated_workflow suite=6vxx` at one thread: 187 files the same, none differing, and zero library calls in its 88 part records | the same log, `keep/identity/p1/fills_t1`; `keep/identity/6vxx/cmp_base_a_p1` |
| the memory rule | suite `mlx`: MLX's peak less the resident references 655 MB (651 at Phase 0) against the tile's 1,074 MB; the real-data run: at most 0.90 GB (0.74 at Phase 0) in its 105 dense records, all inside | `keep/bench/p1_mlx`, `keep/real/p1/bgal_s1_keep/p0_numbers.txt` |
| the three trees' gates | fast gate 15 of 15 in each; `unit_pftc_align2D3D` after a load of at most 2.0: 11.60 and 11.75 s (with MLX), 11.22 and 11.24 s (without), 34.63 s (Debug); bounds 12 and 40 s | `keep/build_p1*.logs/`, `keep/logs/chain_p1_checks.log` |
| the tests' counts | `gpu_route` 156 of 156 under both keys (Release and Debug), 89 of 89 and 87 of 88 by design without MLX; `lib_polar_matching` 78, 60, 78 | `keep/bench/p1_*` |
| decision 10's rule | kept: 29.19 s against the bound of 34.69 s | below |

The chunks are larger than before for the same budget (a pair's counted bytes fell), which is why MLX's peak
rose while staying inside the tile; the results do not depend on where a chunk is cut. Suite `mlx` (30 threads,
load 1.61 before): every judged column of both tables equals Phase 0's (losses, widths, changed modes, outcomes,
repeatable, independent of the tile); the device's screen takes 31 to 43 microseconds a pair against 40 to 50.
`scripts/simple_check.py all` (with `mlx_seam`, `comment_refs`) and the formatter's `--check` on the six files
pass. The gates under the builds' own load read 11.94, 12.10 and 40.79 s; the quiet ones above are the measure.
After the dump one comment of the port was reflowed (no statement changed); the trees were rebuilt and every
check after it ran on the rebuilt trees.

*The keep rule's run* (one run, as the rule needs one number; frozen install `keep/frozen/p1`;
`keep/real/p1/bgal_s1_keep`, bgal seed 1, `mlx=yes`, 3 parts of 10 threads, started after a wait of 180 s at a
load of 1.90, load 10.76 at its end; exit 0, 4.03 Å, 35 dense iterations, all 105 dense records on the GPU
route). Sums over the dense iterations, beside Phase 0's two runs:

| | Phase 0, run 1 | Phase 0, run 2 | Phase 1 |
| --- | --- | --- | --- |
| screen's submits and collects, the parts summed, s (the rule; bound 34.69) | 33.51 | 32.33 | **29.19** |
| rows' submits and collects, the parts summed, s | 15.27 | 14.80 | 14.29 |
| slowest part's fill region wall, s | 45.28 | 44.75 | 43.39 |
| device's seconds in the slowest part, s | 18.46 | 17.63 | 16.22 |
| particle bytes sent a part and dense iteration, mean, MB | 754 | 739 | 387 |
| the largest such record, MB | 9,248 | 9,629 | 4,690 |
| reference bytes sent a part and dense iteration, MB | 464 | 464 | 463 |
| a part's peak resident set, GB | 9.48 | 9.35 | 6.60 |

The screen's device time fell by about 4 s of 33, not by half: the submit also holds the copies the team makes
on the host and their upload, which Phase 2 removes, and the transform and the reduction, which this phase does
not touch.

*For Phase 2:* the phase-start copies of this phase are in `keep/phase1_start/`; this phase's tree is
`keep/src_p1` with its three build trees and the frozen install `keep/frozen/p1`; `keep/tools/sync_build.sh`,
`phase_dump.sh`, `chain_phase_checks.sh` and `chain_phase_timing.sh` take the phase's tag. No job is left running.

### 2026-12-10, Phase 2, the copies made on the device: done, kept (no fallback)

Same run, same machine; paths as above. *In short:* the host no longer makes, holds or uploads a shifted copy on
the GPU route. For a tile it sends once what a copy is made from, and the device multiplies, mirrors, transforms
and weights. The screen's frozen acceptance passes unmoved on all twelve half-cases, key off is byte for byte, and
on bgal seed 1 the screen's device seconds fell from 29.2 to 20.7 s (bound 32.11 s) and the particle bytes a part
and dense iteration from 387 to 49 MB (bound 100 MB): kept. Decision 3's fallback was not needed.

*Rulings.* R13 (given after Phase 0, on its finding about streptavidin) was read at this phase's start: the
ten-seed verdict is no longer a gate, Phase 4's check is its four wall-account runs, and by R13c the resolutions
of the `mlx=yes` runs of Phases 1 to 3 are listed, not judged: Phase 1's keep run 4.03 Å, this phase's 4.03 Å
(bgal seed 1; Phase 0's CPU range for bgal is 4.03 to 4.95 Å).

*Read before the first edit.*

- *`gen_shmat4aln`* makes a shift's phases in double precision (`gen_shmat4aln_8`): for each of the `pftsz`
  rotations of the first half turn, the phase of the first shell from its angle (`cos`, `sin`), and every further
  shell by multiplying with a per-rotation increment (de Moivre); the result is rounded once to single on the
  shells `kfromto(1)..kfromto(2)`.
- *`memoize_shifted_ptcl`*, all in single precision: for each shell the particle's polar transform times its
  contrast transfer function (real) times the conjugate of the phases, over rotations `1..pftsz`; rotations
  `pftsz+1..nrots` are the complex conjugate of the first half (the mirror); FFTW's forward transform along the
  rotations, unnormalised (`plan_fwd1_many`, `FFTW_FORWARD`); then for bins `1..pftsz+1` the bank's rows `1..nk`
  are copied from `ft_ptcl_wterms(1:nk,...)` and rows `nk+1..2nk` are the transform times `-2` times the half's
  `sigma2` weight of the shell.
- *What the device already holds for the rows:* the resident references of both halves; the particles' weighted
  terms are uploaded for the rows' engine tiles in its own packed form and released when the rows are collected,
  so the screen's submit sends what it needs itself.
- *How the stand-in makes the host's copies bit for bit:* it holds a pointer to the calculator it stands in for
  and already calls that calculator's `shiftrows_copies` and `shiftrows_joint_inpl_screen` on the particles'
  labels; it never read the copies the port carried. So the port can change what it carries without the stand-in
  changing its arithmetic, and the port names no device.

*What changed* (7 source files, 333 lines added, 198 removed against Phase 1; nothing of the CPU route).

- The port (`simple_pftc_device.f90`): the screen's submit carries, in host terms, `shared(nkb, pftsz+1, nptcls)`
  (the rows that do not depend on a shift), `ptcl_ctf(pftsz, nkb, nptcls)` (the particle's transform under its
  transfer function on the band), `weights(nkb)` (the half's `-2 sigma2` weights) and
  `phases(pftsz, nkb, nsh_max, nmaps)` (each copy's shift phases, single precision as `gen_shmat4aln` gives
  them), beside the measures and shifts as before. It carries no copy.
- The calculator (`simple_polarft_tiles.f90`): the submit gathers those four from its memo; it calls no
  `shiftrows_copies` and allocates no copy.
- The engine (`simple_pftc_joint_inpl_screen_mlx.f90`): a new kernel `simple_pftc_joint_inpl_screen_copies`
  multiplies a particle's transform by the conjugate of a copy's phases and writes it with its conjugate half a
  turn on; the library's forward transform `mlx_fft` along the rotations follows; the sums kernel reads the
  first `pftsz+1` bins and scales each band row by the half's weight as it adds it. The shared-sums kernel and
  the reduction are Phase 1's. All kernels are one text for Metal and CUDA; the load's trial runs all four.
  `chunk_bytes` now counts, a copy, band row and rotation, the two parts before the transform, their complex
  form, the transform's output and its two work buffers, and the output's two parts with a contiguous copy (64
  bytes), the full-length transform included; a new `tile_bytes` counts what the tile holds for all its chunks.
- The device's tile (`simple_pftc_tile_mlx.f90`): the particles' shared rows and transforms, the weights and
  each map's phases and measures are uploaded once a tile; a chunk uploads only its pairs' labels and
  parameters, and is cut to the budget's tile less `tile_bytes`. The transform and the shared rows count as
  particle terms and the phases as reference terms in the traffic (the plan's default).
- The device (`simple_pftc_device_mlx.f90`): the load's one-tile check adds `tile_bytes` of one particle and one
  copy to the one-pair chunk.
- The stand-in (`simple_test_pftc_host_device_fixture.f90`) and the device's tester
  (`simple_polarft_mlx_tester.f90`): the new arguments; the kinds test passes a particle whose transform is not
  finite.

`simple_polarft_calc.f90`, the budget, the traffic, the fill, the profile's lines, the bench and the seam check
needed no edit. The phase notes' three steps (the port and stand-in; the engine; the calculator) were made as one
edit, because the port's arguments cannot change without the tile and the calculator following; the gates were
then run in the notes' order on that one tree.

*The screen's acceptance* (section 6, unmoved; suite `mlx`, 30 threads, started at a load of 1.78;
`keep/bench/p2_mlx`), over the twelve half-cases, beside Phase 0's with the host's copies:

| Rule (bound) | Phase 0 | Phase 2 |
| --- | --- | --- |
| a mode's loss against the host's rows (2e-6) | 1.68e-7 to 1.72e-7 | 1.68e-7 to 1.72e-7 |
| its width (1e-3 pixels) | 7.5e-5 to 3.3e-4 | 7.6e-5 to 3.3e-4 |
| modes changed (counted) | 0, 1 and 2 | the same three cases: 0 in nine, 1 in one, 2 in one |
| outcome of the refinement, pairs worse less better beyond 0.01 (bound 1.0) | 0 on both maps of six cases | 0 on both maps of six cases |
| repeatable and independent of the tile | true | true in all twelve |
| a pair without a finite loss invalid as the host makes it | held | held (`gpu_route`, the kinds test) |
| MLX's peak less the resident references (tile 1,074 MB) | 651 MB | 660 MB |
| device, microseconds a pair (reported) | 40 to 50 | 23 to 35 |

The rows' table of the suite is Phase 0's in every judged column. The device's tester passes inside `gpu_route`
(156 of 156), with its assertions on a reference tile no pair names, on the invalid pair and on the tile without
a pair unchanged.

*How far the device's copies are from the host's* (a number, not a gate; an instrumented copy of this phase's
tree with `keep/patches/copies_cmp.patch`, which writes the device's rows of the first chunk and the host's
`shiftrows_copies` of the same particle; `keep/bench/p2_copies_cmp/copies_cmp.txt`, tool
`keep/tools/copies_cmp.py`): over the 351 copies of one particle on 30 band rows and 364 rotations, the largest
difference of a copy is 1.05e-6 of that copy's largest row magnitude (8.4e-7 for the unshifted copy). That is
float32 rounding of two different transforms of length 364, and it leaves the modes' losses where they were.

*Exit items.*

| Item | Result | Evidence |
| --- | --- | --- |
| the screen's acceptance | passes, the table above | `keep/bench/p2_mlx`, `keep/logs/chain_p2_checks.log` |
| the stand-in's matrix byte for byte | the fill's tester in `lib_polar_matching` (the tile fill on the stand-in against the block fill at one, two and four states, three tile sizes, one thread and a team; the screen through the port against the host's rows, every bit): 78 of 78 with MLX, 60 of 60 without, 78 of 78 in Debug | `keep/bench/p2_lib_*` |
| key off byte for byte | the sixteen fills files 16 of 16 the same as Phase 0's; 6vxx at one thread 187 files the same, none differing, zero library calls in 88 part records | `keep/logs/phase_dump_p2.log`, `keep/identity/6vxx/cmp_base_a_p2` |
| the memory rule | suite `mlx` 660 MB and 235 to 254 MB of 1,074 MB; the real-data run at most 0.88 GB of 1.07 GB in its 105 dense records; `chunk_bytes` names the full-length transform | `keep/bench/p2_mlx`, `keep/real/p2/bgal_s1_keep/p0_numbers.txt` |
| no copy allocated on the host on the GPU route | `rg "copies\(|copy0|ncopies"` finds nothing in the calculator's tile calls, the port or the device's tile; a part's peak resident set fell from 6.60 to 4.05 GB. One remainder, outside this phase's files: `setup_shiftrows` (the CPU route's `simple_polarft_shiftrows.f90`) still allocates each thread's work for one particle's copies when the fill sets up the maps; the GPU route never fills it | the diff; `p0_numbers.txt` |
| the three trees' gates | fast gate 15 of 15 in each; `unit_pftc_align2D3D` after a load of at most 2.0: 11.59 and 11.25 s (with MLX), 11.22 and 11.03 s (without), 34.29 s (Debug); `gpu_route` 156 of 156 under both keys (89 of 89 and 87 of 88 by design without MLX) | `keep/build_p2*.logs/`, `keep/logs/chain_p2_checks.log` |
| the dead-code probe | no entity lost its last caller: `shiftrows_copies`, which the calculator's submit no longer calls, is still called by the CPU route's screen stage (`eul_prob_fill%joint_inpl_screen`); nothing was made private, deleted or renamed, so the probe had no target | `rg` on the tree |
| decision 10's rule | kept, below | |

`scripts/simple_check.py all` and `mlx_seam`, and the formatter's `--check` on the seven files, pass.

*The GPU route's dump for Phase 3.* The rounding changed, so this phase's dump differs from Phase 0's, as its
change type says. Made twice on this phase's tree (`keep/identity/p2/gpudump` and `gpudump_b`): the four files
are the same bytes in both runs, and one thread equals ten. `keep/identity/p2/gpudump` is Phase 3's base.

*The keep rule's run* (one run; frozen install `keep/frozen/p2`; `keep/real/p2/bgal_s1_keep`, bgal seed 1,
`mlx=yes`, 3 parts of 10 threads, started after 90 s at a load of 1.71, 19.31 at its end; exit 0, 4.03 Å, 35
dense iterations, all 105 dense records on the GPU route). Sums over the dense iterations:

| | Phase 0 (two runs) | Phase 1 | Phase 2 |
| --- | --- | --- | --- |
| screen's submits and collects, the parts summed, s (rule: at most 1.10 of Phase 1's, 32.11) | 33.51, 32.33 | 29.19 | **20.75** |
| particle bytes sent a part and dense iteration, mean, MB (rule: below 100) | 754, 739 | 387 | **49** |
| the largest such record, MB | 9,248, 9,629 | 4,690 | 119 |
| reference bytes sent a part and dense iteration, MB (the phases are counted here) | 464 | 463 | 474 |
| rows' submits and collects, the parts summed, s | 15.27, 14.80 | 14.29 | 14.59 |
| slowest part's fill region wall, s | 45.28, 44.75 | 43.39 | 40.07 |
| device's seconds in the slowest part, s | 18.46, 17.63 | 16.22 | 13.26 |
| a part's peak resident set, GB | 9.48, 9.35 | 6.60 | 4.05 |
| MLX's peak less the resident references, GB (tile 1.07) | 0.74 | 0.90 | 0.88 |

The rule's bytes are the mean a part and dense iteration, as Phase 0 wrote them; the largest single record is
119 MB (a part of 591 particles in four tiles).

*For Phase 3:* phase-start copies `keep/phase2_start/`; this phase's tree `keep/src_p2`, its trees
`keep/build_p2*`, the frozen install `keep/frozen/p2`; the comparison base of the keep rule's fill region is this
phase's 40.07 s on bgal seed 1 (one run). No job is left running.

### 2026-12-10 and 11, Phase 3, the device beside the team's searches: done, kept; no cut of the tiles adopted

Same run, same machine; paths as above. A tile's *device lane* is what the fill does for a tile before its
searches: the particles' seeds, the dense rows submitted to the device and collected, the candidate pools, the
joint in-plane screen submitted and collected, the tile killed. The *searches* are each particle's budget
(`keep`) and shift refinements (`refine`).

*In short.* While the team searches a tile, the primary thread now runs the next tile's device lane and joins the
searches after it. The GPU route's results are bit for bit Phase 2's at one thread, ten and thirty; key off is
byte for byte. On the slowest part, summed over the dense iterations, the fill region fell from 40.1 to 35.9 s on
bgal seed 1 and to 175 and 172 s on strep seed 1 (217 s at Phase 0): kept by decision 10's rule. Two things
happened on the way that the maintainer should read first: the phase stopped once on mlx-fortran's thread guard
and went on under ruling R14, which needs a change of the library; and the first round of timed runs broke the
memory rule, which was diagnosed and fixed in the device's tile before the rounds that count.

*Ruling R14, applied here for the first time.* The first GPU run of the phase stopped inside the library:
mlx-fortran at `c7f3058` refused every call made inside an OpenMP parallel region, at any level, which is what
decision 6's form asks for. The phase was stopped with that finding; the maintainer ruled "Yes, relax it" and
changed the guard in his checkout so that it admits the thread that is thread 0 of every enclosing level and
still stops every other thread. From here on the library is the export `keep/src_mlxf`: `git archive` of head
`c7f3058bc7f3f06939d660983eff64b207eec831` with the checkout's uncommitted difference applied
(`keep/patches/mlxf_r14_worktree.diff`, sha256
`6f2e4b8836f6f54165fca3ff2d54e2f56086c16a683770e72f3f51ec7e1ca203`); its `mlxf_guard_thread` holds the loop
over the levels. **SIMPLE's Phase 3 needs mlx-fortran with this change.** The earlier export is kept as
`keep/src_mlxf_p0`; Phases 0 to 2 stand on it, and outside a parallel region the guard does what it did. The
phase's three trees were rebuilt against the new export before any gate. By R14c the scratch experiment begun
before the ruling was deleted (its patch is kept as a record, nothing of it adopted). By R14d SIMPLE's own check
tests every enclosing level, as the library does. By R14e the lane's parallel loops were read before the first
gate: there are eight (the tile's packing at three places in `simple_pftc_tile_mlx.f90`, the calculator's
gathering at three in `simple_polarft_tiles.f90`, the seeds' and the candidate pools' loops in
`simple_eul_prob_fill_tiles.f90`), and none holds a call of the library, a release of a handle or a call of the
engines or the traffic; they gather and pack only. R13c: the resolutions of this phase's `mlx=yes` runs are in
the tables below.

*Read before the first edit.*

- *`eul_prob_fill_tiles%run`* looped over the two halves and, in a half, over its tiles; for each tile it ran
  the seeds on the team, opened a tile, submitted and collected the rows, ran the candidate pools on the team,
  submitted and collected the screen, killed the tile, and ran `keep` and `refine` on the team.
- *What each stage touches.* `seed` (the map path): reads the particle's field, writes the particle's
  temperature, seed shift and its two flags (disk, prior). `submit_tile` and `collect_tile`: the calculator and
  the device; the collect writes the particles' rows in the batch and the tile's row minima into a lane of
  `dmins_blk`. `candidate_pool`: reads the particle's row, uses the calling thread's slot as scratch, writes the
  particle's record. `submit_joint_inpl_screen` and its collect: read and write the records of the tile's
  particles. `keep`: reads the record, writes the thread's slot. `refine`: reads the slot, the record, the
  particle's flag and the tile's row minima, uses the thread's search object, writes the particle's rows and
  refined entries. Timers and counters are a thread's own; the profile's tile timers are written by the lane.
- *What two tiles would share:* the lane of row minima (the next tile's collect would overwrite what the
  searches read), the particles' records and the two flags. Everything else is a thread's or a particle's. So
  the fill keeps two sets of those three, one for the tile searched and one for the tile in its lane; the
  primary thread's slot is used by its lane and then by its searches, in turn.
- *The halves.* The device holds both halves' references at once (the load sends both; a tile names its half),
  so the odd half's first lane can run beside the even half's last searches.
- *Nested loops.* The tile calls hold `omp parallel do` loops. Inside the fill's region they run on the calling
  thread alone (nesting is inactive in SIMPLE's passes), whose thread number is 0 there, so they use the primary
  thread's own work buffers; when the first lane runs alone they take the team as before.

*What changed* (5 source files against Phase 2: 161 lines added, 92 removed; nothing of the CPU route).

- `simple_eul_prob_fill_tiles.f90`: the pass's tiles are listed as one sequence over both halves. `device_lane`
  is the lane of the open tile into one of the two sets. The first tile's lane runs alone. Then, a tile at a
  time: the next tile is opened (outside the region, so the device object itself is still called outside every
  region), and one parallel region holds a `masked` block, in which the primary thread runs the next tile's lane,
  and without a barrier the dynamic loop of the searches, which the primary thread joins when its lane is done.
  With one thread the lanes and the searches run in turn and give the same bits.
- `simple_eul_prob_fill.f90`: the route's work can have two lanes of row minima; `collect_tile` takes the lane;
  the words of the thread rule.
- `simple_polarft_tiles.f90`: the four tile calls stop unless the caller is outside every parallel region or the
  primary thread of every region that encloses it (`a tile is submitted from the primary thread; ...`).
- `simple_eul_prob_tab_utils.f90`: the profile's new line `fill device lane beside searches (s)`, the seconds
  of the lanes that ran beside the team.
- `simple_pftc_tile_mlx.f90`: `mlx_synchronize()` after each chunk of the screen and after each product of the
  rows (the memory rule, below).

The port, the stand-in, the testers, the bench, the definitions and the seam check needed no edit. The comment
at the head of `simple_pftc_device_mlx.f90` ("one thread calls it, outside every parallel region") stays true
of the device object because tiles are opened outside the region; that file is not this phase's.

*The memory rule: found failing, diagnosed, fixed.* The first round of timed runs (kept as
`keep/real/p3_round1`, logs `keep/p3_round1/`) passed the keep rule (bgal 35.74 and 35.65 s, strep 176.47 and
174.32 s) but MLX's peak less the resident references was above the budget's tile (1.07 GB) in 1 of 105 dense
records of one bgal run (1.10 GB) and in 3 and 6 of 129 of the strep runs (1.34 and 1.31 GB). The device's code
was Phase 2's, so the cause had to be timing. Test (`keep/tools/busy_peak.sh`, suite `mlx` at one case, which
does not use the pipeline at all): the screen's peak is 660 MB on an idle machine and 1,082 MB with thirty busy
loops beside it, above the tile. When every core is taken the device's buffer releases lag behind the
evaluation, so a chunk's arrays are still alive when the next chunk is made; Phase 3 takes every core during the
lane by design, and the earlier phases never did. The fix waits for the device after each chunk's handles are
released (`mlx_synchronize`), and after each product of the rows, whose peak also moved under load (235 to 339
MB with the wait once an engine tile; 235 MB idle and busy with it after every product). With it the screen's
peak is 660,350,128 bytes idle and busy, and the device's time a pair is unchanged (23.2 microseconds idle).
The results do not change (the dump below). Every gate and all four timed runs were then run again on the fixed
tree; those are the ones reported. This lag is a property of the base as well: on a machine loaded by other
work, Phase 0's tree could exceed the tile in the same way.

*Exit items* (the final tree: `keep/src_p3`, built as `keep/build_p3`, `_off`, `_debug`, frozen as
`keep/frozen/p3`).

| Item | Result | Evidence |
| --- | --- | --- |
| GPU route bit for bit against Phase 2, one thread and a team | the four dump files (tiles fixed at 64, 1 and 10 threads, one and two states) are Phase 2's bytes | `keep/logs/phase_dump_p3.log`, `keep/identity/p3/gpudump` |
| stress at 30 threads, ten times | `lib_polar_matching` 78 of 78 ten times; the fill's tester ten times; the GPU dump at 1 and 30 threads identical to Phase 2's bytes ten times | `keep/logs/chain_p3_stress.log` |
| a planted call from another thread stops | a scratch copy (`keep/patches/thread_plant.patch`: thread 2 of the searches calls `submit_tile`) stops with `a tile is submitted from the primary thread; submit_tile_rows`, on the stand-in and on the GPU, by SIMPLE's check before the library's; the repository never held the plant | `keep/bench/p3_plant/run.log`, `gpu.log` |
| key off byte for byte | 16 of 16 fills files; 6vxx at one thread 187 files the same, none differing, zero library calls in 88 part records | `keep/logs/phase_dump_p3.log`, `keep/identity/6vxx/cmp_base_a_p3` |
| the three trees' gates | fast gate 15 of 15 in each; `unit_pftc_align2D3D` after a load of at most 2.0: 11.61 and 11.43 s (with MLX), 11.56 and 11.23 s (without), 34.89 s (Debug); `gpu_route` 156 of 156 under both keys (89 of 89 and 87 of 88 by design without MLX); `lib_polar_matching` 78, 60, 78; suite `mlx` equal to Phase 2's in every judged column, the screen's peak 660 MB | `keep/build_p3*.logs/`, `keep/logs/chain_p3_checks.log`, `keep/bench/p3_mlx` |
| the memory rule | holds in every dense record of the four timed runs (at most 0.88 GB on bgal, 0.90 GB on strep, of 1.07 GB) and under thirty busy loops | `keep/real/p3/*/p0_numbers.txt`, `keep/bench/p3_mem_busy` |
| decision 10's rules | kept; no cut adopted | below |

`scripts/simple_check.py all` (with `mlx_seam`, `omp_allocatable`, `comment_refs`) and the formatter's `--check`
pass.

*The keep rule* (fixed before the data: bgal's larger run below Phase 2's 40.07 s less Phase 0's difference of
0.53 s, that is below 39.54 s; strep at most 195.10 s). Frozen install `keep/frozen/p3`; `keep/real/p3`; seed 1,
`mlx=yes`, 3 parts of 10 threads, each run started after a wait at a load of at most 2.0 (1.93, 1.89, 1.63,
1.93); all exit 0, every dense record on the GPU route and the tile fill. Sums over the dense iterations, the
slowest part:

| | bgal run 1 | bgal run 2 | strep run 1 | strep run 2 |
| --- | --- | --- | --- | --- |
| fill region wall, s (bound 39.54 / 195.10) | **35.89** | **35.86** | **175.38** | **172.10** |
| before: Phase 2 (bgal, one run), Phase 0 (strep, two runs) | 40.07 | | 217.95 | 216.78 |
| device's seconds, all four calls, s | 14.59 | 14.60 | 91.85 | 91.56 |
| of which beside the team's searches, s | 7.80 | 7.78 | 45.93 | 46.05 |
| dense iterations | 35 | 35 | 43 | 42 |
| screen's device seconds, the parts summed, s | 21.87 | 22.46 | 226.20 | 227.05 |
| rows' device seconds, the parts summed, s | 16.89 | 16.63 | 42.26 | 39.51 |
| particle bytes a part and dense iteration, MB | 49 | 49 | 88 | 86 |
| a part's peak resident set, GB | 4.04 | 4.03 | 2.65 | 2.63 |
| MLX's peak less the resident references, GB | 0.877 | 0.877 | 0.899 | 0.899 |
| final resolution, Å | 3.98 | 4.03 | 3.12 | 3.12 |

Bgal falls by 4.2 s against Phase 2 (more than 0.53 s) and strep is 20 to 23 s under its bound: kept. The device's
own seconds rose a little (the rows' from 14.6 to 16.8 s summed over bgal's parts): inside the region the tile
calls' gathering and packing loops run on one thread. Half of the device's seconds run beside the searches,
not all, and the reason is a premise worth correcting: a part fills its particles in batches, and in these runs
every batch is one tile a half (a bgal part has one or two batches an iteration, a strep part four). A batch of
two tiles can overlap only the second tile's lane with the first tile's searches; the first lane of every batch
has the team idle. The plan's "8 tiles a pass on strep" are four batches of two, not eight tiles in one
sequence. Overlapping across batches is the matcher's level, which section 4 leaves out.

*Decision 7's measurement* (after the keep rule; an instrumented copy `keep/src_p3_cut` with
`keep/patches/tile_cut.patch`, 24 lines, which cuts a half of a batch into at least N tiles and never raises the
capacity above the budget's; each cut once, seed 1, `mlx=yes`, load waited; `keep/real/build_p3_cut`, log
`keep/logs/chain_p3_cuts.log`; the uncut runs are the keep rule's). The slowest part, summed over the dense
iterations:

| Tiles a half of a batch | bgal: fill region s | device s (beside the team) | MLX peak GB | strep: fill region s | device s (beside the team) | MLX peak GB |
| --- | --- | --- | --- | --- | --- | --- |
| 1 (uncut) | 35.89, 35.86 | 14.6 (7.8) | 0.88 | 175.38, 172.10 | 91.8 (45.9) | 0.90 |
| 2 | 35.10 | 16.2 (12.0) | 0.73 | 162.76 | 90.8 (67.8) | 0.90 |
| 4 | 35.46 | 17.2 (15.8) | 0.73 | 161.06 | 94.4 (84.3) | 0.90 |
| 8 | | | | 170.14 | 110.4 (106.1) | 0.80 |
| 16 | | | | 199.92 | 142.4 (141.7) | 0.81 |

Two tiles a half lower the wall by 2.1 % on bgal and by 5 to 7 % on strep; four add nothing on either; more cost
device time faster than they gain overlap. Decision 10's last rule wants at least 5 % on both sets against the
next coarser cut: bgal does not reach it, so **no cut is adopted**, the tile's capacity stays the budget's and
`PFTC_TILES_PER_HALF` is not introduced. All six cut runs hold the memory rule; their resolutions are 3.89 and
4.03 Å (bgal) and 3.12 Å four times (strep). Strep was first run at 8 and 16 by a misreading of its uncut layout
(eight tiles a record are four batches of one tile a half); 2 and 4 were then added.

*Every `mlx=yes` run of the phase, with its resolution* (R13c; Phase 0's CPU ranges: bgal 4.03 to 4.95 Å, strep
3.05 to 3.12 Å): first round, superseded by the memory fix: bgal 3.98 and 4.03, strep 3.12 twice; the keep
rule's: bgal 3.98 and 4.03, strep 3.12 twice; the cuts': bgal 3.89 and 4.03, strep 3.12 four times.

*For Phase 4:* the final tree is `keep/src_p3` with the frozen install `keep/frozen/p3`, built against
`keep/src_mlxf` (the R14 export). No job is left running.

### 2026-12-11, Phase 4, the real-data check on the final tree

Same run, same machine; paths as above. By rulings R12 and R13 this phase is not the plan's: the two ten-seed
verdicts are not run and are not a gate (R13: streptavidin's outcome is bimodal on both routes, so a range from
ten seeds cannot tell a rounding change from chance), the layouts are not run (R12d), and the phase's check is
its four wall-account runs: bgal seed 1 and strep seed 1 with `mlx=yes`, each twice, on the frozen install of
the final tree, the load waited for. Each must exit 0, have every part's dense record on the GPU route and the
tile fill, hold the memory rule in every record, and end at a final resolution inside the pooled range below.
The phase edits nothing but this entry.

*The two pooled ranges, written before the first of the four runs* (R13b). A set's range is what the CPU route
produced over seeds 1 to 10 in this run's before-profile (Phase 0) and in the third run's
(`~/agent_runs/mlx_backend_c/scratch/keep/real/runs.tsv`, its `build_base` rows) together, as the final FSC 0.143
resolution, widened by one Fourier shell at each end (a shell is the box length in Ångström over the resolution:
326.43 Å for bgal, 137.28 Å for strep, from the runs' final FSC lines).

| Set | This run's CPU profile, Å | The third run's, Å | Pooled range (shells) | Widened by one shell: the check's range |
| --- | --- | --- | --- | --- |
| bgal | 4.03 nine times, 4.95 | 4.03 eight times, 4.53, 3.93 | 3.93 to 4.95 (83 to 66) | **3.886 to 5.022 Å** |
| strep | 3.05, 3.12 nine times | 3.12 eight times, 3.61, 3.52 | 3.05 to 3.61 (45 to 38) | **2.984 to 3.710 Å** |

*The final tree.* The frozen install is `keep/frozen/p3`, made at Phase 3's exit: its `simple_private_exec` has
the md5 of `keep/build_p3`'s, and the tree's difference from HEAD recorded with it is the working tree's now
(no source changed since). It is built against the library export of ruling R14 (`keep/src_mlxf`).

*The check: passed.* The four runs (`keep/real/p3/<set>_s1_acct_gpu1` and `_acct_gpu2`, log
`keep/logs/chain_p4.log`; seed 1, `mlx=yes`, 3 parts of 10 threads, one at a time, each started after a wait at
a load of at most 2.0, the part processes watched, `env -u MLX_ENABLE_TF32`):

| Run | Exit | Dense records on the GPU route and the tile fill | Memory rule: MLX's peak less the resident references (tile 1.07 GB) | Final FSC 0.143 (shell) | The check's range, Å | Load at start, at end |
| --- | --- | --- | --- | --- | --- | --- |
| bgal 1 | 0 | 105 of 105 | holds in all; at most 0.877 GB | 3.89 Å (84) | 3.886 to 5.022 | 1.83, 17.28 |
| bgal 2 | 0 | 105 of 105 | holds in all; at most 0.877 GB | 4.03 Å (81) | 3.886 to 5.022 | 1.89, 18.43 |
| strep 1 | 0 | 126 of 126 | holds in all; at most 0.899 GB | 3.12 Å (44) | 2.984 to 3.710 | 1.95, 17.03 |
| strep 2 | 0 | 126 of 126 | holds in all; at most 0.899 GB | 3.12 Å (44) | 2.984 to 3.710 | 2.00, 21.39 |

All four meet the four conditions. One sits on the edge and is said plainly: bgal's first run ends at shell 84,
which is the lower end of the widened range itself (the pooled range's best shell is 83; one shell wider is 84,
3.886 Å, printed as 3.89). It is inside the range as R13b defines it, and it is a better resolution than any CPU
run of either profile gave, not a worse one. Bgal's GPU runs of Phases 1 to 3 ended at 3.89, 3.98 or 4.03 Å
(listed in Phase 3's entry).

*The wall account* (R12d: the GPU route twice a set, beside Phase 0's GPU runs and the before-profile's CPU
seed 1; `keep/notes_p4_account.md`, made as Phase 0's `keep/notes_p0_account.md`). Dense iterations only,
seconds; "CPU" and "GPU at Phase 0" are Phase 0's runs on the base, "final" this phase's:

| Item | bgal CPU (two runs) | bgal GPU at Phase 0 (two) | bgal final (two) | strep CPU (one) | strep GPU at Phase 0 (two) | strep final (two) |
| --- | --- | --- | --- | --- | --- | --- |
| dense iterations | 35, 35 | 35, 35 | 35, 35 | 43 | 43, 43 | 42, 42 |
| master's wall over them | 125.0, 123.4 | 108.8, 108.5 | 101.5, 100.8 | 366.7 | 299.2, 296.8 | 251.3, 251.6 |
| the same an iteration | 3.57, 3.53 | 3.11, 3.10 | 2.90, 2.88 | 8.53 | 6.96, 6.90 | 5.98, 5.99 |
| of which the master waits for the parts | 91.8, 90.4 | 75.3, 75.0 | 68.0, 67.5 | 348.0 | 279.5, 277.1 | 232.3, 232.6 |
| slowest part, its record's total | 85.2, 83.8 | 68.9, 68.2 | 60.1, 59.8 | 338.1 | 271.7, 269.0 | 223.1, 223.5 |
| slowest part: table fill | 66.0, 65.1 | 45.5, 45.0 | 36.2, 36.3 | 292.0 | 217.9, 216.9 | 173.0, 173.6 |
| slowest part: reference preparation (holds the GPU's start-up) | 1.5, 1.5 | 5.8, 5.7 | 5.9, 5.6 | 0.9 | 6.0, 4.5 | 4.0, 4.0 |
| slowest part: partial reconstruction | 10.0, 9.7 | 10.1, 10.0 | 10.3, 10.2 | 23.6 | 25.5, 25.5 | 25.1, 24.8 |
| fill region, summed over the three parts | 176.8, 174.6 | 123.0, 122.2 | 99.1, 99.5 | 857.6 | 638.9, 635.9 | 507.1, 507.7 |
| fill thread-seconds, summed over the parts | 1,565, 1,552 | 767, 772 | 766, 769 | 7,552 | 3,561, 3,580 | 3,511, 3,515 |
| whole run's wall | 300.2, 277.6 | 281.3, 273.4 | 264.5, 295.5 | 494.9 | 431.4, 423.3 | 378.6, 379.1 |

*The answer.* On the dense iterations of bgal seed 1 the GPU route took 15.6 s off 124 s of master wall at Phase
0 (13 %) and takes 23.1 s off now (19 %): this run added 7.5 s. On strep seed 1 it took 1.6 s an iteration off
8.5 s at Phase 0 (19 %) and takes 2.5 s off now (30 %); strep's final runs have one dense iteration fewer than
the others, so its totals are compared an iteration. The slowest part's table fill fell from 66 to 45 to 36 s on
bgal and from 292 to 217 to 173 s on strep. The whole run's wall follows only loosely: it also holds the
neighbourhood iterations, which the GPU route does not touch and whose count varies from run to run (bgal's two
final runs differ by 31 s of whole wall with the same dense seconds). The GPU's start-up, about 4 s on the
slowest part, is unchanged and is now a tenth of what the route gains on bgal.

*The fill by stage and the device, beside Phase 0's GPU runs of the same seeds* (sums over the dense
iterations; two runs each):

| | bgal at Phase 0 | bgal final | strep at Phase 0 | strep final |
| --- | --- | --- | --- | --- |
| slowest part's fill region wall, s | 45.28, 44.75 | 35.93, 36.01 | 217.95, 216.78 | 173.01, 173.41 |
| device's seconds in the slowest part, all four calls, s | 18.46, 17.63 | 14.91, 14.91 | 105.77, 103.62 | 92.42, 92.61 |
| of which beside the team's searches, s | none | 7.96, 8.05 | none | 46.63, 46.77 |
| rows' submits and collects, the parts summed, s | 15.27, 14.80 | 17.32, 17.24 | 35.83, 35.40 | 40.13, 40.31 |
| screen's submits and collects, the parts summed, s | 33.51, 32.33 | 22.58, 22.68 | 269.35, 264.19 | 229.94, 229.88 |
| particle bytes sent a part and dense iteration, MB | 754, 739 | 49, 49 | 3,023, 2,743 | 86, 86 |
| the largest such record, MB | 9,248, 9,629 | 119, 119 | 25,563, 23,544 | 175, 175 |
| reference bytes sent (the copies' phases counted here), MB | 464, 464 | 474, 474 | 224, 220 | 243, 243 |
| candidate pairs / variates sent, MB | 1.2 / 3.6 | 1.1 / 3.6 | 8.6 / 11.6 | 7.7 / 11.3 |
| rows / screen results fetched, MB | 10.8 / 0.9 | 10.8 / 0.9 | 34.7 / 6.0 | 34.0 / 6.1 |
| a part's peak resident set, GB | 9.48, 9.35 | 4.04, 4.03 | 6.69, 6.05 | 2.62, 2.62 |
| MLX's peak less the resident references, GB | 0.74, 0.74 | 0.88, 0.88 | 0.91, 0.91 | 0.90, 0.90 |

The screen on strep is still most of the device's time (230 s over the parts against 40 s of rows); making its
copies on the device took 14 % off it, less than on bgal (31 %), because strep's lattice has more copies a
particle and the sums, the two transforms and the reduction a copy stay. The rows' seconds rose by about 2 s on
bgal and 5 s on strep over the parts: inside the fill's region their gathering and packing loops run on the
primary thread alone. Strep's two final runs are the same in every count of the fill (47,871,980 screened
pairs in both).

*Not measured (R12, R13):* the ten-seed `mlx=yes` sets and their verdicts; the layouts of 1 part of 10 threads
and 6 of 5; a second CPU run of strep and the interleaved CPU runs of the wall account. Streptavidin's bimodal
outcome, which is why the verdict was replaced, is for the report (R13d).

*Exit.* R13b's check passed on all four runs; the tables are above; the only file edited is this note. No job
is left running.

### 2026-12-11, Phase 5, the record: done

Same run. Documents only; no source changed since Phase 3's exit, so the three final trees are Phase 3's
(`keep/build_p3`, `_off`, `_debug`, built against the library export of ruling R14).

*Files.* `doc/policies/mlx_backend_policy.md`: section 1 (who makes the copies, what is sent once a tile, the
thread that drives the device), section 3 (what the load's trial and one-tile check cover), section 4 (the tile
calls' thread rule and the library it needs; the notes named sections 1, 3, 5, 7 and 8, and this sentence of
section 4 would have been false), section 5 (what a chunk and a tile count, the wait on the device, the new line
of a part's record), section 6 (the real-data row, after ruling R13), section 7 (the fourth run's measurements)
and section 8 (the limits that fell: the uploaded copies, the team waiting for the device; and those that
stand). `doc/implementation_notes/README.md`: the row. New:
`doc/implementation_notes/completed/mlx_backend_tile_pipeline_report.md`, in the order of
`doc/how2s/how2write_agent_plans.md`, section 8, with "For mlx-fortran" and a commit message.
`doc/policies/test_environment_policy.md` is not edited: no test changed its name, its place or what it holds.

*Rulings.* R5 (the Linux gate cannot be met here) and R14f (Phase 3 needs mlx-fortran with the guard's change:
head `c7f3058bc7f3f06939d660983eff64b207eec831` and the checkout's uncommitted difference, sha256
`6f2e4b8836f6f54165fca3ff2d54e2f56086c16a683770e72f3f51ec7e1ca203`, unchanged when read again in this phase)
are in the report's first section; R13d (the verdict replaced, and streptavidin's bimodal outcome listed) in its
section 6.

*Exit: the fast gate on the three final trees* (`keep/logs/chain_p5_gates.log`, each started after a wait at a
load of at most 2.0): 15 of 15 in each. `unit_pftc_align2D3D`: 11.37 s without MLX and 34.98 s in Debug, inside
their bounds; 12.22 s in the Release tree with MLX, above the 12 s bound. That reading was taken nine seconds
after the phase began, with the one-minute load at 1.60 and the five-minute load at 6.85. The gate was run twice
more on the same tree, each started only when the five-minute load was also at most 3.0: 11.81 and 11.40 s. All
three readings stand in the record; the bound is met on a quiet machine and was not moved.
`scripts/simple_check.py all` passes in the repository. `git status --porcelain` and `git diff --stat` are in the
report's section 9. No job is left running.

### 2026-12-11, the read after the run (interactive, on the M5 and dell)

The run's diff was applied to master `83a963c97`, nine commits past the run's base `8d0f69a59`. Two context
conflicts were resolved by hand: the index row, and the fill profile's two lines in
`simple_eul_prob_tab_utils.f90`. mlx-fortran was head `c7f3058` with the thread guard of ruling R14, uncommitted at the read and committed there
as `55f27a0` before this work was committed.

*Found and fixed.*

- **With OpenMP nesting allowed the pipeline changed the table without a message.** Inside the fill's region the
  device lane's loops opened a second team whose threads took the thread slots of the searches. Shown by running
  `lib_polar_matching` with `OMP_MAX_ACTIVE_LEVELS=2`: 76 of 78 on the run's tree (the stand-in's table against
  the block fill's, and the GPU's table at one thread against a team), 78 of 78 on the plain head. Fixed with
  `if(omp_get_level() == 0)` on the four loops that use a thread's work (the seeds and the candidate pools in
  `device_lane`, the shift phases in `submit_tile_joint_inpl_screen`, the stand-in's screen). The new
  `test_tile_fill_nested` (suite `fill tiles matrix`) failed in 2 of 3 runs before the fix and passes 6 of 6
  after; the whole suite passes with nesting on for the process.
- **An unused variable** in `simple_pftc_joint_inpl_screen_mlx.f90` (a compiler warning) removed.

*Built and run on the tree with these fixes.*

| What | Result |
| --- | --- |
| Release with MLX (`build_review`, against the local mlx-fortran) | builds without a warning; fast gate 15 of 15 |
| `gpu_route`, `mlx=auto` and `mlx=yes` | 156 of 156 each |
| `lib_polar_matching` | 91 of 91, twice (78 and the nested test's 13) |
| Release without MLX (`build_nomlx`) | fast gate 15 of 15; `gpu_route` 89 of 89 and 87 of 88 by design; `lib_polar_matching` 64 of 64 |
| Key off, the sixteen fill files, plain head against this tree (both with the run's dump patch) | 16 of 16 the same bytes |
| `unit_pftc_align2D3D`, plain head against this tree, twice each | 11.84 and 11.78 s against 11.93 and 11.76 s |
| The Linux gate on dell (GCC 15.2, clean tree, `USE_MLX=OFF`) | no warning in 988 objects; fast gate 15 of 15 |
| `scripts/simple_check.py all` | passes |

*An independent read for races* between a tile's device lane and the searches of the tile before found no
shared state that is not separated by the thread, the set or the particle, with nesting inactive; the nesting
case above was its one finding.

*Not done at this read:* a Debug build; any real-data run on the new master or after the fix (the added clause
is false only inside the region, where the loops already ran on one thread); the 6vxx identity; anything on
NVIDIA.
