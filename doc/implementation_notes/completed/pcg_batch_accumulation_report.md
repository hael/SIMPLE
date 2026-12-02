# Batch-threaded PCG accumulation: report of the dell2 run `pcg_slabs`

**Status, 2026-12-01: the Mac read is done and the change is kept on the maintainer's ruling** (section 8). The read
found identical bytes and a walk that is faster than the loop in every cell, but it missed the keep rule's speed
limit: 0.70 to 0.75 of the loop's time against at most 0.50. The run on dell2 is done. The PCG reconstructor's accumulation now threads across a batch of particles
instead of within each particle, and gives the same bytes as before in every case checked. On sixteen cores a batch
takes 0.49 of the old loop's time (geometric mean over the benchmark's cells); with two smaller changes made beside it
(rulings R6 and R7), the reconstruction stage of `reconstruct3D` takes 0.42 to 0.69 of its former time. **The change
also alters the accumulation's bytes for particles with one kind of rotation** (ruling R8, section 1): before, the
per-particle loop could lose some of their contributions to rounding. That happens only when a rotation's `rot(2,3)`
element is tiny but not zero, for example an in-plane angle of exactly 180 degrees in single precision. In the data
measured no particle was affected: 0 of 1.75 billion contributions were lost, so every output there is unchanged.

dell2 is a Linux machine with 16 cores of three kinds and no hyperthreading: 4 performance cores (P cores, CPUs 0-3),
8 efficiency cores (E cores, CPUs 4-11) and 4 low-power efficiency cores (CPUs 12-15). The run's base is commit
`df7810e2f`, which already holds the gridding run `rec_slabs` and the float32 run `f32_pcg`. The plan
`pcg_batch_accumulation.md` beside this report keeps the detail in its Progress section. The run's scripts, logs and
tables are on dell2 under `/home/hael/agent_runs/pcg_slabs/scratch/keep/`, and the diffs of its phases are under
`/home/hael/agent_runs/pcg_slabs/review/` (`phase_N.diff`; `full_after_N.diff` is the whole change after phase N).

Some SIMPLE terms. PCG means preconditioned conjugate gradients. The PCG reconstructor (`reconstructor_pcg`) solves
for the map instead of dividing by a density, as the default gridding reconstructor does. Before it solves, it
accumulates every particle into two *accumulators* on a twice-padded Fourier lattice: the right-hand side `B`
(complex) and the density `D` (real). Each particle's prepared plane value is added to them through a *window* of
3 x 3 x 3 lattice points around each rotated plane sample, once per *symmetry copy*. Today's routine,
`accumulate_rhs_density` (the *per-particle loop*), threads within each particle. It cuts the lattice's third index
into *slabs* three layers thick, scatters the even slabs and then the odd slabs with one thread per slab, and then
adds the windows that wrap around the lattice's edge with one thread while the others wait. A *team* is the threads of
a parallel region. A *meeting* is a point where the whole team waits for its slowest thread. `rec3D accumulation` is
the timer of the reconstruction stage in SIMPLE's bench file. Point groups: c1 means no symmetry, c4 and d2 four
symmetry copies.

## 1. What was learned

**Where the stage's time lies** (decision 14, Phase 0, timers in scratch builds only). At sixteen threads the batch
accumulation is 0.91 of the stage on streptavidin (box 128, d2, 6,821 particles) and 0.84 on beta-galactosidase
(box 256, d2, 2,756 particles). On the small simulated 6VXX set (box 192, c3, 72 particles) it is 0.14, where the
serial zeroing of the accumulators was the largest part. Inside the per-particle loop at sixteen threads a thread
spends 32 to 53 % of its time waiting at the meetings. The loop meets 1 + 3 x symmetry copies times per particle
(13 times in d2). The `single` that adds the wrapping windows alone costs about a tenth of the batch.

**Today's loop scales on Linux, but at most five times on sixteen cores** (Phase 1; it had never been timed alone).
The benchmark `simple_test_exec test=pcg_accum_bench` accumulates 500 synthetic particles. It uses the five
orientation fixtures of the gridding run: `uniform`; `top` and `side` views; a single-axis `tilt` series; `cube`, a
third of the normals along each lattice axis. Boxes are 96, 160 and 256, point groups c1, c4 and d2, and each team is
pinned with `taskset`. The table gives the loop's speed-up over one thread, as a geometric mean over fixtures and
point groups:

| Threads (dell2 cores) | dell2, box 160 | dell2, box 256 | Apple silicon, box 160 | Apple silicon, box 256 |
| --- | --- | --- | --- | --- |
| 2 (two P cores) | 1.89 | 1.88 | 1.73 | 1.92 |
| 4 (the P cores) | 3.19 | 3.26 | 2.82 | 2.79 |
| 8 (the E cores) | 3.59 | 3.86 | not in the read | not in the read |
| 10 | not a dell2 team | not a dell2 team | 2.24 | 3.35 |
| 12 (P and E cores) | 4.46 | 4.84 | not in the read | not in the read |
| 16 (all cores) | 4.38 | 5.10 | not in the read | not in the read |
| 20 | not a dell2 team | not a dell2 team | 2.60 | 3.79 |

The Apple-silicon columns are the Mac read's (section 8): unpinned teams on a machine that another run shared, so
they are looser than dell2's.

The orientation decides the scaling: at box 256, c1, sixteen threads, side views run 7.1 times faster than at one
thread and top views 2.9 times. A top view lies across the third index, so its windows fall into a few slabs that few
threads own. The loop's bytes do not depend on the team: every round of every cell at teams 1, 2, 3, 4, 8, 12 and 16
is identical. On the M5 Ultra the plan's motivating table (`rec3D accumulation` of `reconstruct3D` on 3,000 simulated
particles) is no faster beyond four threads.

**The batch walk gives the per-particle loop's bytes everywhere and is faster in every cell** (Phase 2). In the
walk, each thread owns a contiguous range of layers of `B` and `D` along the second or third lattice index for a
whole *chunk* of the batch, and adds only the window taps inside its range. It replays the loop's order restricted to
its elements: per particle and symmetry copy, the even-slab windows, then the odd-slab windows (kept in a per-thread
buffer until the row sweep ends), then the wrapping windows. A chunk holds at most 256 MiB of prepared plane values.
The table gives the walk's time over the loop's, as a geometric mean, in the same process and with alternating
rounds:

| Threads (dell2 cores) | dell2, box 160 | dell2, box 256 | Apple silicon, box 160 | Apple silicon, box 256 |
| --- | --- | --- | --- | --- |
| 1 (one P core) | 0.920 | 0.931 | 0.890 | 0.891 |
| 2 (two P cores) | 0.899 | 0.913 | 0.896 | 0.902 |
| 4 (the P cores) | 0.836 | 0.873 | 0.801 | 0.761 |
| 8 (the E cores) | 0.693 | 0.763 | not in the read | not in the read |
| 10 | not a dell2 team | not a dell2 team | 0.603 | 0.641 |
| 12 (P and E cores) | 0.568 | 0.630 | not in the read | not in the read |
| 16 (all cores) | 0.491 | 0.559 | not in the read | not in the read |
| 20 | not a dell2 team | not a dell2 team | 0.528 | 0.674 |

Over the 45 cells of each team the ratio's geometric mean is 0.91 at one thread and 0.49 at sixteen. The walk scales
8.0 to 8.3 times on sixteen cores at boxes 160 and 256 (a batch of 500 at box 256: 8.63 s at one thread, 1.03 s at
sixteen), where the loop scales 4.4 to 5.1 times. Top views gain most (0.28 of the loop's time at sixteen threads),
because the walk owns them along the second index. The rule takes that index in about two thirds of the cells at two
and more threads (27 to 33 of 45). Decision 9 (b), the gain verdict (uniform, box 160, c1, sixteen threads, at most
0.80): **0.718, met.** Decision 9 (a), the no-loss bound in every cell: **270 of 270 met**, two of them on the median
of three invocations. So the walk lost to the loop in no cell (decision 1's retirement count is zero), and no fixture
needed a fallback. Decisions 6 (a fallback for unbalanced partitions) and 7 (a minimum team) built nothing.

**The layout protocol picked equal work with one range per thread** (decision 4; six alternating passes, teams 4, 8
and 16, boxes 96 to 256). Equal estimated work, one range per thread under a static schedule (W1), had a 0.2509 s
geometric mean. Two ranges per thread under a dynamic schedule (W2) took 1.3 % longer, and equal thickness with two
per thread (E2, the gridding entry's layout) took 5.4 % longer. W1 was lowest in every one of the six passes.

**In production the bytes are the base's** (Phase 3, decision 9 (c): **holds**). On all three sets, at 1 and 16
threads, the 13 result files that the base reproduces are identical between new and base: the maps, the FSC (Fourier
shell correlation), the noise spectrum, the support sidecar and the resolution. The distributed route (two parts of
eight threads) matches in its 16 reproducible files. A `refine3D refine=prob` iteration with the weighted insertion's
extra poses (13,981 poses for 6,821 images) matches in its 13, at 1 and 16 threads. `rec3D accumulation`, new over
base, run interleaved (decision 9 (d)), one-minute load at the starts 0.5 to 2.0:

| Case | dell2, 16 threads (three runs each, unless given) | dell2, 1 thread | Apple silicon |
| --- | --- | --- | --- |
| streptavidin, box 128, d2 | 0.576 (10.27, 10.30, 10.03 s to 5.91, 5.86, 6.06 s) | 0.886 | not in the read |
| simulated 6VXX, box 192, c3 | 0.415 (1.10 s to 0.46 s) | 0.861 | 13 files identical at ten threads; the stage is too short to time (base 0.48 and 0.63 s, new 0.53 s) |
| beta-galactosidase, box 256, d2 | 0.686 (15.66, 15.69, 15.60 s to 10.74, 10.71, 10.77 s) | 0.913 | not in the read |
| 6VXX distributed, two parts of 8 threads | 0.438 (sum of the parts; base 2.145, 2.135 s, new 0.938 s) | | not in the read |
| streptavidin, refine3D iteration with extra poses | 0.636 (medians 22.59 s to 14.36 s) | 0.883 | not in the read |

These stage times include rulings R6 and R7 (below). R6 alone saves about one second at sixteen threads on
beta-galactosidase. A chunk's prepared values occupy **256 MiB** at box 256, measured in the process (338
particles). The process's peak memory is set elsewhere and did not move (5,084 against 5,086 MiB).

**Ruling R6, parallel zeroing.** `begin_reduction` now zeroes the accumulators in one parallel loop.
`begin_accum` takes 0.143 s on beta-galactosidase at sixteen threads against 1.122 s before, and 1.116 to 1.134 s
at one thread against 1.152 s. The hunk met its frozen rule and ships.

**Ruling R7, no FFT planning in a process that only accumulates.** `prep_particles` no longer makes the work image.
Without `SIMPLE_SEED`, at sixteen threads, it took 0.006, 0.16 and 0.24 s (6VXX, streptavidin, beta-galactosidase)
against 10.95, 4.31 and 18.35 s before. A distributed worker no longer plans any fast Fourier transform (FFT). A
shared-memory `reconstruct3D` pays the measured planning once, at the master's `end_accum`. An unseeded run there took
10.8, 3.2 and 21.0 s longer than a seeded one, against 21.0, 7.1 and 39.7 s before.

### The dropped windows (ruling R8)

The run's review of the walk found that the per-particle loop's `slab_k_range` predicted each slab's k-interval of a
plane row in single precision with one sample of margin. When `rot(2,3)` is tiny but not zero (8.7e-8 for an
in-plane angle of 180 degrees) and a row's constant part lies within a few spacings of a slab boundary, the rounding
of the computed coordinate decides the slab far from where the predicted line crosses the boundary. Some windows
were then claimed by no slab and missing from both accumulators. The maintainer ruled the fix inside the run.
`slab_k_range` and the walk's `range_k_interval` now take their interval from one private rule, `row_k_interval`
(the walk's margin: widened by the rounding of the coordinate in k-steps, the whole row when the slope is lost in
it). The loop and the walk are now word for word the *complete accumulation*, every row walked whole, in the tester,
in all 45 benchmark cells at six team sizes, and in production. A constructed tester case fails on the old code
(48 of 475 checks).

How much it mattered: 0 windows were dropped of 903,616,615 over the benchmark's cells; 181,575,500 on streptavidin;
3,174,487 on 6VXX; 287,958,463 on beta-galactosidase; and 371,314,755 in the refine3D iteration, whose in-plane
angles lie on a grid that holds 180 degrees. Every set is therefore a control, and all kept their bytes. There is no
map difference or FSC change to report. The gridding reconstructor cannot drop windows this way: a probe with the
same rotations found 0 differing words in 150 cases, and the probe's control, with the PCG's old margins planted,
found 36 of 150 differing.

The fix's cost: the wider margin makes the per-particle loop 4 to 5 % slower (1.9 more samples visited per slab and
row; the loop is no longer the production path). On the fixed code the walk is within its bound in 270 of 270 cells,
and the loop within Phase 1's bound in 104. A margin one sample tighter is also a proven superset; it restored the
loop's time in a scratch test. It is not applied (section 7).

## 2. What changed, phase by phase

- **Phase 0, the base** (1 file, `phase_0.diff`): this note's Base line and Progress. The base was built, checked,
  and timed in production, with decision 14's profile.
- **Phase 1, the benchmark and today's loop's table** (6 files, `phase_1.diff`): the measure-only entry
  `pcg_accum_bench` beside `rec_insert_bench`, in `simple_commanders_test_highlevel_recbench.f90`, which now has one
  key reader for both entries and per-layer word counters. Its commander type, route and UI
  (`simple_commanders_test_highlevel.f90`, `simple_test_exec_highlevel.f90`, `simple_test_ui_highlevel.f90`); its
  row in `doc/policies/test_environment_policy.md`. The loop's table and the frozen bounds.
- **Phase 2, the batch walk** (8 files, `phase_2.diff`): in `simple_reconstructor_pcg.f90`, `accumulate_walk`,
  `range_layout`, `walk_range`, the constant `PCG_ACC_CHUNK_BYTES` and optional arguments on `accumulate_batch`
  (`nranges`, `ranges_used`, `index_used`), plus rulings R6 and R7, each its own hunk. In
  `simple_pcg_lattice.f90`, new routines only: `range_k_interval`, `scatter_window_pair_range`,
  `scatter_window_pair_nowrap_range`, with `rim_row_start` made public. A new tester submodule
  `simple_reconstructor_pcg_tester.f90` (suite `pcg_batch_accumulation` of `unit_reconstruction`) with its suite row
  and help. The benchmark's `batch` arm.
- **Phase 3, production evidence and ruling R8** (4 files, `phase_3.diff`): `row_k_interval` in
  `simple_pcg_lattice.f90`, which `slab_k_range` and `range_k_interval` call; the walk's slab filter removed from
  `walk_range`; the tester's complete reference (`accumulate_fullrow`) and its case `test_complete_accumulation`;
  ruling R8 in the plan.
- **Phase 4, documents** (7 files): `doc/policies/3D/reconstruct3D_pcg_policy.md` (the accumulation's threading in
  the present tense, the tests, R7's work image, R8's fact), two dated entries in
  `doc/implementation_notes/completed/pcg_decision_log.md`, a sentence in `pcg_backend_overview.md` (row added to the
  plan's file table first), the README row, the test policy's benchmark row (two arms), this report and the plan.

In all, 16 files: 2 new (the tester and this report), 9 of them under `src/`.
`accumulate_rhs_density` and `prepare_fused_planes` are unchanged. `slab_k_range` is the one existing lattice
routine changed, by ruling R8.

## 3. Decisions taken under delegation

- `SIMPLE_SEED=1` for every production case: the base does not reproduce its outputs without it, because of measured
  FFT plans (Phase 0).
- Timings under a foreign load were retaken and their bytes kept. The audit is a load sampler with a per-cell window
  check; one-thread cells were retaken cold after the run's own heat moved them (Phases 0, 1 and 3).
- The benchmark's keys are existing parameters only, and its columns are `rec_insert_bench`'s (Phase 1).
- The plane values are filled by `prepare_fused_planes` itself, the whole team calling it per particle, instead of a
  shared kernel (section 4).
- The walk sweeps each row once with an odd-slab buffer instead of once per parity (the plan left this open), and
  `rim_row_start` was made public rather than copied (Phase 2).
- After the review's finding the walk reproduced the loop's dropped windows, until R8 (Phase 2).
- Decision 15's refine3D iteration was run in place (`mkdir=no`) in a copy of the solve3D directory. That was the only
  way found for a first iteration to carry extra poses: a new directory has no FSC for the insertion cone (Phase 3).
- The cost rule's reference for today's loop is the mean of Phase 1's two medians, written down before the sweep. R8's
  margin was kept as ruled although a cheaper superset was found (Phase 3).
- The chunk's memory was measured inside the walk, because the process-wide peak hides it (Phase 3).
- `pcg_backend_overview.md` was added to the file table, because the decision log's header requires its paragraph to
  follow a new entry (Phase 4).

## 4. Deviations from the plan

- **Decision 3, the plane values.** The plan asked for a kernel shared with `prepare_fused_planes`, filled in
  parallel over particles. Two copies of that arithmetic could be compiled differently, and decision 9 (c)'s bytes
  are a gate no ruling may waive. So the routine itself fills the chunk, at the cost of one team meeting per
  particle in the preparation (about 500 per batch, none in the walk).
- **Contract 2 and section 4, overridden by ruling R8 for one defect.** `slab_k_range`, an existing lattice routine,
  changed, and so do the bytes of particles with the rotations above. `accumulate_rhs_density` did not need an edit.
- **Decision 15.** The iteration as first written (`mkdir=yes`) carried no extra poses. It was also run in place;
  both are reported.
- **The loop's bounds after R8.** After the fix today's loop is within Phase 1's bound in only 104 of 270 cells. This
  is the margin's cost, recorded as R8 asks and not a stop.
- **Expected effects that did not occur.** No production or benchmark particle lost a window to the old interval.
  No fixture needed decision 6's fallback, and no team needed decision 7's minimum.
- **History superseded.** Phase 2's Progress describes the walk's slab filter, which Phase 3 removed.
- **Files outside the table.** None: `pcg_backend_overview.md` got its row before its edit.

## 5. Evidence against the baseline

- **Bytes, word for word** (`transfer` to integers):
  - **Tester.** `unit_reconstruction suite=pcg_batch_accumulation`, 475 checks, in Release at 1, 4 and 16 threads and
    in Debug at 1 and 4. The planted control (the batch in reverse) differs.
  - **Benchmark.** Every round of every row: 270 judged cells in Phase 2, 270 on the fixed code, the layout
    protocol's 810, and the proof bench's 585 rows against the complete accumulation. Twenty repeats of the five
    box-256 cells at sixteen threads, before and after R8.
  - **Production.** `cmp` of the 13 reproducible files on three sets at 1 and 16 threads, the distributed route and
    the refine3D iteration.
- **Gates and suites.** The fast gate passed 15 of 15 on every final tree, the last on this phase's tree. On the
  final build: `unit_reconstruction` 25 of 25 groups (2,749 assertions, Release and Debug), `unit_heterogeneity` 5 of
  5, `pcg_recon` all stages (65 checks, as the base), `pcg_frac_update` passed, and `lib_reconstruction` 11 of 11
  (1,994 assertions). There was no base failure to carry.
- **Spreads.** Today's loop's spread between two sweeps is at most 0.7 % on two and four P cores, larger and
  scattered on the E cores and mixed sets. The frozen bounds are 1.03 to 1.16 (`scratch/keep/bounds/p1_bounds.tsv`,
  read-only). Production at sixteen threads varied 0.5 to 3.5 % within three runs of one build.
- **Load.** A sampler recorded the load every five seconds, and each cell or run was audited for foreign processes.
  Flagged cells were retaken. Two refine3D runs, reported only, saw one sample each of another process's `du`.

## 6. The losers, with their mechanisms

- **Two ranges per thread under a dynamic schedule (W2), +1.3 %.** It won 4.4 % on the four P cores and lost 2.3 %
  on the E cores and 6.3 % on all sixteen. Each range sweeps every plane row over its own k-interval and visits the
  rim per row, so twice the ranges repeat that per-row work; it pays only where cores are few and fast (inferred).
- **Equal thickness, two ranges per thread (E2, the gridding entry's layout), +5.4 %, 22.5 % on `cube`.** Its
  deposits crowd into a few layers, which equal-thickness ranges give to few threads.
- **A kernel shared with `prepare_fused_planes` (decision 3).** Not built: the same arithmetic compiled twice puts
  the production bytes at risk (section 4).
- **The first walk's interval.** It had one sample of margin, like the loop's, and dropped a different set of windows
  than the loop did. Widened in Phase 2.
- **The walk's slab filter.** It kept a window only if the loop's interval held it, so as to reproduce the loop's
  drops; it cost the walk 1 to 2 % at box 256, d2, sixteen threads. Removed with R8, after the tester showed identity
  without it.
- **The fix's margin, `m = 1 + ceiling(tol/|b|)`.** It costs the loop 4 to 5 % (+28 % samples visited). The variant
  `m = ceiling(tol/|b|)` visits as many samples as the old rule, passes the tester and takes 0.93 to 0.96 of the fixed
  loop's time. Not applied (section 7).
- **The process-wide peak as a measure of the chunk.** The peak fell 517 MiB from Phase 1's install, because R7
  removed the work image; the chunk was measured inside the walk instead.
- **refine3D with `mkdir=yes` for decision 15.** Its first iteration has no FSC, so no cone and no extra poses.

## 7. Left open for the maintainer

- **Reported, not gated.** Decision 9 (b): 0.718 on the code as judged, and 0.719 of Phase 1's loop time on the fixed
  code. Decision 9 (d) and decision 15 (section 1). Decision 1's count: in no cell would the walk have lost, so
  today's loop could be retired, but it stays as the tester's and the benchmark's reference (`nranges=0`). The loop's
  104 of 270 cells within Phase 1's bounds after R8.
- **Data-dependent.** The Mac read (section 8) missed its speed limit; the change is kept on the maintainer's ruling
  of 2026-12-01. Windows dropped by the old interval
  appeared in no data set here; other data sets, with many particles at an in-plane angle of exactly 180 degrees,
  may differ.
- **Follow-ups, not started.**
  - The tighter margin `m = ceiling(tol/|b|)` (`scratch/keep/scripts/make_tight_margin.py`): adopting it would mean
    repeating Phase 3's proofs on it.
  - The raw write packs a whole accumulator serially: 0.33 s at box 256, at any team.
  - The walk's preparation meets once per particle.
  - Flex's PCG operator, on the same lattice, keeps its own scatter.

- **Proposed skill lines (not applied).** For `simple-main-volume`, rules: "PCG `accumulate_batch` runs the batch walk
  (`accumulate_walk`), which must give `accumulate_rhs_density`'s bytes (`nranges=0`) word for word at every team.
  Both take their k-intervals from `row_k_interval` and their windows, weights and deposits from the lattice's
  routines: change the arithmetic there, and `suite=pcg_batch_accumulation` (against the complete accumulation)
  decides. Inside the walk's parallel regions: no allocation, no string, no module state." For its tests:
  "`test=unit_reconstruction suite=pcg_batch_accumulation`; `test=pcg_accum_bench` (measure-only, pin the team with
  `taskset`)."

## 8. The Mac read

**Result, 2026-12-01 (M5 Ultra, 10 performance and 20 efficiency cores), made by an interactive session on the
maintainer's "Run it now".** Base `df7810e2f` and the base with the run's full diff, as two scratch clones built in
Release; the fast gate passes on both (15 of 15). The foreign run `mlxf_kernel_k9c` held about one performance core
throughout and two to three at times (one-minute load 3 to 8 during the sweeps); a sampler logged it every ten
seconds.

- **Bytes: met.** No word of `B` or `D` differs in the 400 rows of sweeps A and B (5 fixtures, boxes 160 and 256,
  c1 and d2, teams 1, 2, 4, 10 and 20, two arms) or in the 16 retake rows. `unit_reconstruction` passes; the suite
  `pcg_batch_accumulation` passes its 475 checks. `reconstruct3D rec_backend=pcg` on the simulated 6VXX set (72
  particles, box 192, c3, ten threads, `SIMPLE_SEED=1`): the 13 files are identical between the base's two runs and
  between base and new.
- **Speed: missed.** In the keep rule's cell (uniform, box 160, c1, ten threads) the walk takes 0.728 (sweep A) and
  0.696 (sweep B) of the loop's time (loop 0.439 and 0.474 s, walk 0.320 and 0.330 s), and 0.748, 0.708, 0.749,
  0.705 and 0.699 in five retakes. The limit is 0.50.
- **No cell is slower.** The walk's time over the loop's, per cell and sweep, is at most 0.986. Its geometric mean
  over the 20 cells of a team is 0.891 at one thread, 0.899 at two, 0.781 at four, 0.622 at ten and 0.596 at
  twenty; at ten threads it runs from 0.47 (top views, box 160, c1) to 0.75 (side views, box 256, c1).
- **The no-loss bound (reported, not gated)** is met in 100 of 100 cells, but it is loose here: the loop's medians
  of the two sweeps differ by 21 % at one thread (median over cells; 107 % at most) and by 7 % at ten.
- **Not diagnosed.** In the keep rule's cell neither arm gains past four threads: the loop takes 0.42 to 0.47 s at
  four threads and 0.44 to 0.47 s at ten, the walk 0.36 to 0.42 s and 0.32 to 0.33 s (0.25 to 0.27 s at twenty).
  The 0.50 was derived from the gridding entry's 0.18, not measured on this loop.
- **Ruling, 2026-12-01: kept.** The maintainer keeps the change with the missed limit on record: it is faster in
  every cell on both machines and its bytes are the loop's.

The read's tables, logs and its judging script are outside the repository, in the session's notes
(`pcg_slabs_mac_read/`: `mac_judged.txt`, `mac_judged.tsv`, the benchmark's rows per sweep and team, the retakes
and the load sampler's log).

The commands, as the run left them. On the M5 Ultra. macOS has no `taskset`, and **the Mac is shared with other runs**: record the foreign load beside
every invocation (`uptime` and the busiest processes). The base `df7810e2f` is on dell2 as an archive
(`scratch/keep/src_base`, `git archive df7810e2f`); the whole change is the driver's last full diff.

```bash
RUN=dell2:/home/hael/agent_runs/pcg_slabs
rec() { uptime; ps -A -o %cpu=,comm= -r | head -5; }     # the load and the busiest processes, beside each invocation
# 1. The base and the base with the run's diff, built in Release
rsync -a $RUN/scratch/keep/src_base/ ~/tmp/pcg_slabs_base/
rsync -a $RUN/scratch/keep/src_base/ ~/tmp/pcg_slabs_mac/
scp $RUN/review/full_after_4.diff ~/tmp/pcg_slabs_full.diff   # the driver writes it when the run's last phase ends
cd ~/tmp/pcg_slabs_mac && git apply ~/tmp/pcg_slabs_full.diff && ./compile_clean.sh   # Release, fast gate, install
cd ~/tmp/pcg_slabs_base && ./compile_clean.sh
NEW=~/tmp/pcg_slabs_mac/build/bin; BASE=~/tmp/pcg_slabs_base/build/bin

# 2. The unit suite
rec; $NEW/simple_test_exec test=unit_reconstruction

# 3. The benchmark: every fixture (no suite= given), boxes 160 and 256, c1 and d2, at 1, 2, 4, 10 and 20 threads;
#    two sweeps (A, B), so that the no-loss bound's spread comes from this machine
for sweep in A B; do for t in 1 2 4 10 20; do for bx in 160 256; do for pg in c1 d2; do
  d=~/tmp/pcgbench_mac/$sweep/t$t; mkdir -p $d
  (cd $d && rec >> load.txt && $NEW/simple_test_exec test=pcg_accum_bench box=$bx pgrp=$pg nthr=$t)
done; done; done; done

# 4. reconstruct3D rec_backend=pcg on the simulated set, base against new: make the set once, then the base twice
#    (which outputs reproduce here) and new once, each in its own copy of the finished solve3D directory
mkdir -p ~/tmp/pcg_mac_sim && cd ~/tmp/pcg_mac_sim && SIMPLE_PATH=${BASE%/bin} PATH=$BASE:$PATH \
  simple_test_exec test=simulated_workflow suite=6vxx   # CTest's simulated_workflow_6vxx; rerun if it misses
S=$(find ~/tmp/pcg_mac_sim -type d -name 7_solve3D | head -1); mkdir -p ~/tmp/pcg_mac_rec
for run in base_a:$BASE base_b:$BASE new:$NEW; do
  tag=${run%%:*}; bin=${run#*:}; rm -rf ~/tmp/pcg_mac_rec/$tag; cp -a "$S" ~/tmp/pcg_mac_rec/$tag
  (cd ~/tmp/pcg_mac_rec/$tag && rec > load.txt && SIMPLE_SEED=1 SIMPLE_PATH=${bin%/bin} PATH=$bin:$PATH \
     simple_exec prg=reconstruct3D projfile=simulated_workflow.simple pgrp=c3 mskdiam=180 nthr=10 rec_backend=pcg mkdir=yes)
done
for f in recvol_state01.mrc recvol_state01_even.mrc recvol_state01_odd.mrc recvol_state01_even_unfil.mrc \
         recvol_state01_odd_unfil.mrc recvol_state01_lp.mrc recvol_state01_pproc.mrc recvol_state01_pproc_mirr.mrc \
         fsc_state01.bin sigma2_state.bin recvol_state01_pcg_support.txt RESOLUTION_STATE01 CALC_PSPEC_FINISHED; do
  cd ~/tmp/pcg_mac_rec
  printf '%s base a/b %s, base/new %s\n' $f "$(cmp -s base_a/1_reconstruct3D/$f base_b/1_reconstruct3D/$f && echo same || echo DIFF)" \
    "$(cmp -s base_a/1_reconstruct3D/$f new/1_reconstruct3D/$f && echo same || echo DIFF)"
done
grep -h 'rec3D accumulation' ~/tmp/pcg_mac_rec/*/1_reconstruct3D/BENCH/REC3D*
```

Each benchmark invocation appends to `pcg_accum_bench.tsv` in its directory one row per arm (`plane`, today's loop;
`batch`, the walk with its range count and lattice index). The rows hold the median, minimum and maximum seconds per
batch of 500 particles, the one-minute load, and the words of `B` and `D` that differ from today's loop at one
thread. dell2's scripts for the bounds and the judgement are `scratch/keep/scripts/p1_bounds.py` and `p2_judge.py`;
their core-set labels are dell2's.

The keep rule, as the plan fixed it before the run: "Kept if the bytes are identical in every row and the batch
takes at most 0.50 (*derived* from the gridding entry's 0.18) of today's loop's time at ten threads, box 160,
uniform, c1. The no-loss bound is reported there, not gated: the machine is shared with other runs."

The working tree at the end of the run (`git status --porcelain`):

```text
 M doc/implementation_notes/README.md
 M doc/implementation_notes/completed/pcg_backend_overview.md
 M doc/implementation_notes/completed/pcg_decision_log.md
 M doc/implementation_notes/planned/pcg_batch_accumulation.md
 M doc/policies/3D/reconstruct3D_pcg_policy.md
 M doc/policies/test_environment_policy.md
 M src/main/commanders/test/simple_commanders_test_class.f90
 M src/main/commanders/test/simple_commanders_test_highlevel.f90
 M src/main/commanders/test/simple_commanders_test_highlevel_recbench.f90
 M src/main/exec/simple_test_exec_highlevel.f90
 M src/main/ui/simple_test/simple_test_ui_class.f90
 M src/main/ui/simple_test/simple_test_ui_highlevel.f90
 M src/main/volume/simple_pcg_lattice.f90
 M src/main/volume/simple_reconstructor_pcg.f90
?? doc/implementation_notes/planned/pcg_batch_accumulation_report.md
?? src/main/volume/simple_reconstructor_pcg_tester.f90
```

## 9. Commit message

```text
reconstructor_pcg: accumulate batches with threads across the batch

accumulate_batch now runs a batch walk: each thread owns a contiguous
range of layers of the right-hand side B and the density D along the
second or third lattice index for a whole chunk of the batch (at most
256 MiB of prepared plane values), adds only the window taps inside its
range, and replays the per-particle loop's order restricted to its
elements, so B and D are accumulate_rhs_density's word for word at every
team. Ranges are placed for equal estimated work, one per thread; the
per-particle loop stays as the reference (nranges=0). begin_reduction
zeroes the accumulators in parallel, and prep_particles no longer makes
the work image, so a worker that only accumulates plans no FFT.

The k-intervals of the per-particle loop (slab_k_range) and of the walk
now come from one rule, row_k_interval, which holds every window the
exact ownership test accepts. Before, a rotation with a tiny but nonzero
rot(2,3) (an in-plane angle of 180 degrees in single precision) could
lose windows from both accumulators: this commit changes the bytes of
such particles. In the data measured on dell2 none lost a window (0 of
1.75e9 over the benchmark, three production sets and a refine3D
iteration), so every output there is unchanged.

New tester suite: unit_reconstruction suite=pcg_batch_accumulation.
New measure-only entry: simple_test_exec test=pcg_accum_bench.

On dell2 (16 cores of three kinds) a batch takes 0.91 of the per-particle
loop's time at one thread and 0.49 at sixteen; with the parallel zeroing
and the work image change, the reconstruct3D stage takes 0.42 to 0.69 of
its former time at sixteen threads with identical outputs. On the M5
Ultra a batch takes 0.89 of the loop's time at one thread and 0.62 at ten
(0.70 to 0.75 in the keep rule's cell, whose limit was 0.50; kept on the
maintainer's ruling), with identical bytes. Plan and report:
doc/implementation_notes/planned/pcg_batch_accumulation*.md
```
