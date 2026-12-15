# The MLX backend's tile pipeline: report of the fourth run

The report of the unattended run `mlx_backend_d` (2026-12-10 and 11, Apple M5 Ultra) on the plan
[`mlx_backend_tile_pipeline.md`](mlx_backend_tile_pipeline.md), whose Progress section holds every table and log
path. Paths named `keep/` are under `~/agent_runs/mlx_backend_d/scratch/keep/`; the phases' raw diffs are
`~/agent_runs/mlx_backend_d/review/phase_N.diff`. Words: the *dense table* is the probability table of
`refine=prob`; its *fill* scores every particle against every reference (the *rows*), runs the *joint in-plane
screen* on each particle's best references over shifted *copies* of the particle, and refines the best few by
shift *searches*; a *part* is one worker process of a distributed iteration (3 parts of 10 threads here); a
*tile* is the run of particles the device (the GPU) holds at a time; *bgal* is beta-galactosidase and *strep*
streptavidin; FSC 0.143 is the resolution where the Fourier shell correlation of the half maps falls to 0.143.

## 1. What was learned

**The answer of the wall account.** On the dense iterations of a `solve3D` run the GPU route now takes 19 % off
the master's wall on bgal seed 1 (124 s on the CPU route, 109 s on the GPU route as it stood, 101 s now) and 30 %
on strep seed 1 (8.5, 6.9 and 6.0 s an iteration). The slowest part's table fill fell from 66 to 45 to 36 s on
bgal and from 292 to 217 to 173 s on strep. The key-off route is byte for byte the base's. Three things stand
beside that answer and should be read with it:

- **Phase 3 needs a change of mlx-fortran** (ruling R14): its thread guard must admit the initial thread inside
  a parallel region. The run built against head `c7f3058bc7f3f06939d660983eff64b207eec831` of the maintainer's
  checkout with its uncommitted difference applied (sha256
  `6f2e4b8836f6f54165fca3ff2d54e2f56086c16a683770e72f3f51ec7e1ca203`, still uncommitted and unchanged when this
  was written). The library's change is to be committed before or with SIMPLE's.
- **The Linux gate is open** (ruling R5): a build without MLX passing the fast gate on x86 Linux cannot be run on
  this machine and was not.
- **The ten-seed real-data verdict was replaced** (ruling R13) by a check of four final runs, which passed;
  section 6 says why and lists streptavidin's bimodal outcome.

Findings, each with its evidence in the plan's Progress:

1. *The host no longer makes copies on the GPU route* (Phase 2). For a tile it sends once the rows that do not
   depend on the shift, the particle's transform, the half's weights and each map's shift phases; the device
   multiplies, mirrors, transforms and weights. Particle bytes sent a part and dense iteration fell from 754 to
   49 MB on bgal and from about 3,000 to 86 MB on strep; a part's peak resident set from 9.4 to 4.0 GB and from
   6.7 to 2.6 GB. The device's copies are within 1.05e-6 of the host's; the screen's frozen acceptance passes
   unmoved on all twelve half-cases (loss at most 1.72e-7 of 2e-6, width at most 3.3e-4 of 1e-3 pixels, the
   refinement's outcome unchanged). Decision 3's fallback was not needed.
2. *Half of a copy is summed once* (Phase 1): bit for bit the old sums, 4 s off bgal's 33 s of screen time.
3. *The device beside the searches is worth less than its ceiling, for a reason the plan did not know* (Phase
   3). A part fills its particles in batches, and on both sets a batch is one tile a half. Only the second
   tile's device work of a batch can run beside searches, so half of the device's seconds do (8 of 15 s on bgal,
   47 of 92 s on strep, slowest part). The plan's "8 tiles a pass on strep" are four batches of two. The fill
   region still fell by 4 s on bgal and by about 43 s on strep against Phase 0.
4. *Cutting a half into more tiles does not pay by the plan's rule* (decision 7): two tiles a half gain 2.1 % on
   bgal and 5 to 7 % on strep, four add nothing, eight and sixteen lose. Not adopted.
5. *MLX's memory peak depends on how busy the host is.* With every core taken, the device's buffer releases lag
   behind its evaluations: the same screen peaks at 660 MB on an idle machine and at 1,082 MB under thirty busy
   loops, above the budget's tile, and this is true of the base's code too. Phase 3 takes every core during the
   device's work by design and broke the memory rule in its first timed runs (up to 1.34 GB of 1.07). A wait on
   the device after each chunk and each product (`mlx_synchronize`) makes the peak the same idle and busy at no
   measurable cost.
6. *The screen is still most of the device's time on strep* (230 of 270 s over the parts): the sums, two
   transforms and the reduction of every copy stay. That, and the first lane of every batch running with the
   team idle, are where the next seconds are.

## 2. What changed, phase by phase

Thirteen files against the base `8d0f69a59`: ten sources (569 lines added, 277 removed), the policy page, the
index row and the plan; this report is new. No file of the CPU route, no file outside the plan's table.

| Phase | Kind | Files | What |
| --- | --- | --- | --- |
| 0 (`phase_0.diff`) | measurement | the plan | the base built and gated; key off and the GPU route's dump repeat themselves; the CPU before-profile (21 runs); the wall account's base; decision 10's numbers |
| 1 (`phase_1.diff`) | identical on the GPU route | 6 sources | the engine sums a particle's shift-independent rows once a pair and bin (a new kernel) and starts every copy's sum there; the port, the calculator's submit, the device's tile, the stand-in and the device's tester carry the shared rows apart |
| 2 (`phase_2.diff`) | rounding changes on the GPU route | 7 sources | the port carries the transform, the weights and the phases instead of copies; a new kernel and `mlx_fft` make the copies on the device; the tile uploads once a tile; the calculator makes none; the chunk count names the full-length transform; the load's one-tile check counts it |
| 3 (`phase_3.diff`) | identical on the GPU route | 5 sources | the tile fill runs the next tile's device lane on the primary thread inside the searches' region; two sets of records and row minima; the tile calls' rule is "the primary thread of every enclosing region"; the profile's line `fill device lane beside searches (s)`; the wait on the device |
| 4 (`phase_4.diff`) | measurement | the plan | the four final runs and the wall account |
| 5 | documents | 3 documents, this report | `doc/policies/mlx_backend_policy.md` (sections 1, 3, 4, 5, 6, 7, 8), the index row, the report |

`doc/policies/test_environment_policy.md` was not edited: no test changed its name, its place or what it holds.

## 3. Decisions taken under delegation

Each is recorded in the Progress entry of its phase.

1. *The GPU route's dump* (Phase 0): the third run's patch dumps the CPU fills only, so it was extended in
   scratch: a bench suite runs the tile fill on the GPU at one thread and a team and writes every array of the
   result, with the tile capacity fixed at 64 so that a half is several tiles. It proved repeatable before it
   became a gate.
2. *The shared rows are passed through the port as their own argument* (Phase 1) rather than kept from the
   rows' upload: the rows' engine packs and releases its own form.
3. *What is sent once a tile* (Phase 2): the particles' data, the weights and the maps' phases are uploaded once
   for the tile and the chunks carry labels only; a new `tile_bytes` takes them off the tile's room and joins
   the load's check.
4. *The phase notes' three steps of Phase 2 were one edit*, because the port cannot change without the tile and
   the calculator; the gates were run in the notes' order on it.
5. *The keep rules' timings are one run where the rule needs one number* (Phases 1 and 2), two where the notes
   ask for two (Phase 3); Phase 3's bgal rule was fixed before its data as "the larger of the two runs below
   Phase 2's 40.07 s less 0.53 s".
6. *The next tile is opened outside the parallel region* (Phase 3), so that the device object is still called
   outside every region and only the tile's calls moved to the primary thread.
7. *The wait on the device* (Phase 3) was put in the device's tile, which that phase may edit, after a scratch
   test; the first round of gates and timings was set aside whole (`keep/p3_round1`, `keep/real/p3_round1`) and
   every gate and timing was run again on the fixed tree.
8. *Strep's cuts*: 8 and 16 tiles a half were measured first by a misreading of its layout; 2 and 4 were added.
9. *No edit of `test_environment_policy.md`* (Phase 5), as above.

## 4. Deviations, stops and restores

- **Nothing was restored.** All three changes passed their keep rules; decision 3's fallback was not taken; no
  cut of decision 7 was adopted.
- **One stop, answered by ruling R14.** Phase 3's first GPU run stopped in mlx-fortran's guard, which refused
  every call inside a parallel region; decision 6's form asks for exactly that. The phase stopped, the maintainer
  relaxed the guard, and the phase went on against the new export. A scratch experiment begun before the ruling
  was deleted as R14c says; its patch is kept as a record and nothing of it was adopted.
- **The real-data runs were cut twice by rulings.** R12 (the testing took too long): no ten-seed GPU set in
  Phase 0, the wall account as the GPU route twice a set against the profile's CPU seed 1, no layouts. R13 (the
  ten-seed verdict is a flaky test): no verdict in Phase 4; its four runs must exit 0, run the GPU route in every
  dense record, hold the memory rule and end inside the pooled CPU range widened by one shell.
- **A gate failed once and was fixed inside the table:** the memory rule in Phase 3's first timed runs (finding
  5). No floor, tolerance or bound was moved anywhere in the run.
- **Premises corrected:** the tiles of a pass (finding 3); the plan's section 1 numbers for bgal read 0.62 GB of
  particle bytes and 7.3 GB of resident set on the third run's tree, 0.75 GB and 9.4 GB on this base.
- **Expected and not seen:** the ceiling of section 1 (all of the device's seconds beside host work: bgal 33 s,
  strep 143 to 147 s of fill region) was not reached: bgal 36 s, strep 173 s, for the reason of finding 3.
- **Left as found, outside the table:** `setup_shiftrows` (the CPU route's file) still allocates each thread's
  work for one particle's copies on the GPU route; it is never filled there.

## 5. Evidence against Phase 0's base

- *Key off, byte for byte, at every phase's exit:* the sixteen identity files of `polar_matching_bench
  suite=fills` at one thread, 16 of 16 the same as Phase 0's (which equal the third run's); `simulated_workflow
  suite=6vxx` at one thread, 187 files the same and none differing, zero library calls in its 88 part records.
- *GPU route, bit for bit:* Phase 1 against Phase 0 and Phase 3 against Phase 2, the four dump files at one
  thread and ten; Phase 3 also ten times at thirty threads. Phase 2's dump differs from Phase 0's, as its
  change type says, and repeats itself.
- *The screen's acceptance* (Phase 2 and after): suite `mlx`, twelve half-cases, every rule inside its frozen
  bound; the device's tester in `gpu_route`.
- *Tests in the three trees at every exit:* fast gate 15 of 15; `gpu_route` 156 of 156 under both keys with MLX
  (89 of 89, and 87 of 88 by design, without); `lib_polar_matching` 78, 60 and 78. `unit_pftc_align2D3D` in the
  gate on a quiet machine: 11.0 to 11.8 s in Release (bound 12 s), 34.3 to 35.2 s in Debug (bound 40 s), with
  one reading of 12.22 s said below.
- *A planted tile call from a thread that is not the primary one* stops with SIMPLE's message, on the stand-in
  and on the GPU (a scratch copy; the repository never held it).
- *The memory rule* holds in every dense record of the final tree's eight real-data runs, of the six
  instrumented cut runs, and under thirty busy loops.

Real data, seed 1, 3 parts of 10 threads, sums over the dense iterations (two runs each where two numbers are
given):

| | bgal Phase 0 | bgal final | strep Phase 0 | strep final |
| --- | --- | --- | --- | --- |
| master's wall, CPU route, s | 125.0, 123.4 | | 366.7 (43 iterations) | |
| master's wall, GPU route, s | 108.8, 108.5 | 101.5, 100.8 | 299.2, 296.8 (43) | 251.3, 251.6 (42) |
| slowest part's fill region, s | 45.28, 44.75 | 35.93, 36.01 | 217.95, 216.78 | 173.01, 173.41 |
| device's calls in the slowest part, s | 18.46, 17.63 | 14.91, 14.91 | 105.77, 103.62 | 92.42, 92.61 |
| screen's device seconds, parts summed | 33.51, 32.33 | 22.58, 22.68 | 269.35, 264.19 | 229.94, 229.88 |
| particle bytes a part and dense iteration, MB | 754, 739 | 49, 49 | 3,023, 2,743 | 86, 86 |
| a part's peak resident set, GB | 9.48, 9.35 | 4.04, 4.03 | 6.69, 6.05 | 2.62, 2.62 |
| final FSC 0.143, Å | 4.03, 3.98 | 3.89, 4.03 | 3.12, 3.12 | 3.12, 3.12 |

The keep rules: Phase 1, the screen's device seconds on bgal 29.19 s (bound 34.69); Phase 2, 20.75 s (bound
32.11) and 49 MB (bound 100); Phase 3, the slowest part's fill region 35.89 and 35.86 s on bgal (bound 39.54)
and 175.38 and 172.10 s on strep (bound 195.10).

## 6. Left open for the maintainer

*Before a commit.*

- The mlx-fortran change of R14, committed before or with SIMPLE's.
- The Linux gate (R5): the build without MLX and its fast gate on x86 Linux.

*Reported, not gated.*

- The real-data verdict was replaced (R13). Phase 0 found that this run's CPU profile of strep is narrow (3.05
  on seed 1, 3.12 on seeds 2 to 10) while the third run's had 3.61 and 3.52, and that the third run's own GPU
  set would have failed the frozen verdict against it with unchanged code. The check that replaced it is the
  four final runs against the two profiles pooled and widened by one shell (bgal 3.886 to 5.022 Å, strep 2.984
  to 3.710 Å): all four are inside. Bgal's first final run ends at shell 84 (3.89 Å), the lower edge of that
  range, a better resolution than any CPU run of either profile.
- *Streptavidin's bimodal outcome, a finding about `solve3D` that is not this run's to explain.* A strep run
  ends near 3.1 Å or at 3.5 to 3.6 Å. CPU route, seeds 1 to 10: this run 3.05, then 3.12 nine times; the third
  run 3.12 on eight seeds, 3.61 on seed 5, 3.52 on seed 9. GPU route, seeds 1 to 10, the third run's two sets:
  its base 3.12 on seven seeds, 3.05 on seed 2, 3.52 on seeds 6 and 9; its final tree 3.05 on seed 1, 3.12 on
  seven, 3.52 on seeds 6 and 9. This run's thirteen `mlx=yes` runs of seed 1 (Phases 0, 3 and 4) all end at
  3.12 Å. About two seeds in ten end low on either route, and not the same seeds on the CPU route of two
  commits.
- Bgal on the GPU route ended at 3.89, 3.98 or 4.03 Å across this run's seed-1 runs; the CPU route gave 4.03
  twice on that seed.

*Follow-up work, none of it started.*

- The first lane of every batch has the team idle, and the batches of a part do not overlap: the tandem one
  level up, in the matcher (the plan's section 4).
- The shared half on the CPU route (decision 5): a short plan for the Dell and the Mac, since it changes the
  default route's rounding.
- The Blackwell visit (decision 11): every new kernel is one text for Metal and CUDA; nothing about NVIDIA is
  claimed from the M5.
- The searches on the device (the first plan's Phase 6), held.
- `setup_shiftrows` allocating the threads' copies work on the GPU route.
- The comment at the head of `simple_pftc_device_mlx.f90` and the policy say the device object is called outside
  every region; that holds because tiles are opened outside the region. A reader changing where tiles are opened
  should know it.

## 7. For mlx-fortran

- *The thread guard* (done by the maintainer under R14): admit the initial thread inside a parallel region,
  every enclosing level tested. SIMPLE's four tile calls make the same test first.
- *Releases lag under host load* (finding 5): after `mlx_eval` and the release of every handle of a graph, MLX's
  active memory can still hold that graph's buffers when the host's cores are all busy, so a caller that sizes
  its work to a budget sees a peak that depends on the machine's load. `mlx_synchronize` after the releases
  removes it. Worth a sentence in the library's memory documentation, and perhaps a test under load.
- No defect and no missing procedure otherwise: `mlx_fft`, used by SIMPLE for the first time, gave copies within
  1e-6 of FFTW's at length 364.

## 8. The final gates

Phase 5 ran the fast gate once more on the three final trees (`keep/logs/chain_p5_gates.log`): 15 of 15 in each.
`unit_pftc_align2D3D` read 12.22 s in the Release tree with MLX, 11.37 s without MLX and 34.98 s in Debug. The
12.22 s is above the 12 s bound. It was taken nine seconds after the phase began, at a one-minute load of 1.60
but a five-minute load of 6.85 (the previous phase's runs and the driver's phase change had just ended). The same
binaries read 11.61 and 11.43 s at Phase 3's exit. The gate was therefore run twice more on that tree, each
started only when the five-minute load was also at most 3.0: 11.81 and 11.40 s. All three readings are reported;
the bound is met on a quiet machine and was not moved. The margin is thin (the plan measured 11.6 to 12.0 s at
the base), which the maintainer may want to know apart from this run.

## 9. `git status --porcelain` and `git diff --stat` against the base

```
$ git status --porcelain
 M doc/implementation_notes/README.md
 M doc/implementation_notes/planned/mlx_backend_tile_pipeline.md
 M doc/policies/mlx_backend_policy.md
 M src/main/commanders/test/simple_test_pftc_host_device_fixture.f90
 M src/main/pftc/mlx/simple_pftc_device_mlx.f90
 M src/main/pftc/mlx/simple_pftc_joint_inpl_screen_mlx.f90
 M src/main/pftc/mlx/simple_pftc_tile_mlx.f90
 M src/main/pftc/simple_pftc_device.f90
 M src/main/pftc/simple_polarft_mlx_tester.f90
 M src/main/pftc/simple_polarft_tiles.f90
 M src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90
 M src/main/strategies/search/probabilistic/simple_eul_prob_fill_tiles.f90
 M src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90
?? doc/implementation_notes/planned/mlx_backend_tile_pipeline_report.md

$ git diff --stat
 doc/implementation_notes/README.md                 |   2 +-
 .../planned/mlx_backend_tile_pipeline.md           | 756 +++++++++++++++++++++
 doc/policies/mlx_backend_policy.md                 |  95 ++-
 .../test/simple_test_pftc_host_device_fixture.f90  |  17 +-
 src/main/pftc/mlx/simple_pftc_device_mlx.f90       |   7 +-
 .../pftc/mlx/simple_pftc_joint_inpl_screen_mlx.f90 | 314 ++++++---
 src/main/pftc/mlx/simple_pftc_tile_mlx.f90         | 156 +++--
 src/main/pftc/simple_pftc_device.f90               |  27 +-
 src/main/pftc/simple_polarft_mlx_tester.f90        |  15 +-
 src/main/pftc/simple_polarft_tiles.f90             |  88 ++-
 .../search/probabilistic/simple_eul_prob_fill.f90  |  22 +-
 .../probabilistic/simple_eul_prob_fill_tiles.f90   | 198 ++++--
 .../probabilistic/simple_eul_prob_tab_utils.f90    |   2 +
 13 files changed, 1397 insertions(+), 302 deletions(-)

(the report itself is new and untracked, so `git diff --stat` does not count it)
```

## 10. A commit message

```
MLX backend: the joint in-plane screen's copies made on the GPU, the device beside the searches

The GPU route of the dense table (refine=prob, mlx=yes) no longer makes, holds or
uploads a shifted copy on the host. For a tile the calculator sends once the band
rows that do not depend on the shift, each particle's transform under its transfer
function, the half's weights and each map's shift phases; the device multiplies,
mirrors, transforms (mlx_fft) and weights, sums the shift-independent rows once a
pair and bin, and starts every copy's sum there. While the team searches a tile, the
primary thread runs the next tile's device work inside the same parallel region; the
tile calls stop on any other thread. The device is waited for after each chunk and
each product, so that MLX's peak does not depend on how busy the host's cores are.

Measured on the M5 Ultra, 3 parts of 10 threads, dense iterations of solve3D: the GPU
route takes 19 % off the wall on beta-galactosidase (13 % before) and 30 % on
streptavidin (19 %); particle bytes sent a part and iteration 754 -> 49 MB and
3,000 -> 86 MB; a part's peak resident set 9.4 -> 4.0 GB and 6.7 -> 2.6 GB.

With the key off every result is byte for byte the base's. Needs mlx-fortran with the
thread guard that admits the initial thread inside a parallel region. Not checked
here: the build without MLX on x86 Linux; anything on NVIDIA.

Plan and report: doc/implementation_notes/completed/mlx_backend_tile_pipeline.md and
its _report.md; policy: doc/policies/mlx_backend_policy.md.
```
