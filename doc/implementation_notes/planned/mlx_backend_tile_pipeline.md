# The MLX backend's tile pipeline: the copies made on the device, their shared half, the device beside the team's searches

Status, 2026-12-10: planned. Base: `93c642052` (the code check and the gates below were made at `5748397c7`;
the one commit between, on the wave reference sets and the stage-7 FSC handoff, touches no file of this plan).
Supersedes: none; it continues
[`mlx_backend_polar_matching.md`](mlx_backend_polar_matching.md) ("the first plan": its decisions are cited as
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
| `doc/implementation_notes/planned/mlx_backend_tile_pipeline_report.md` | new: the report | 5 |
| `doc/implementation_notes/planned/mlx_backend_tile_pipeline.md` | Progress | each |

## Progress

(one entry per phase, written by the run)
