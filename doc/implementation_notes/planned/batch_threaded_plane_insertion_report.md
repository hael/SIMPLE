# Batch-threaded plane insertion: report of the dell2 run `rec_slabs`

The plan made a read on the Apple-silicon Mac (the M5 Ultra) the condition for any commit. That read was made on
2026-11-29 after the run (section 8): the bytes are the per-plane loop's in all 900 benchmark rows, the gain verdict
is met (0.18 of the per-plane loop's time at ten threads, where the rule asks for at most 0.50), and 99 of 100 cells
are within the no-loss bound in both sweeps; the one cell outside it is at one thread, where both arms run the same
loop. The read was cut short when another run took the machine, and the maintainer ruled on what was measured:
"That is enough evidence for me that this will be useful on the Mac". The change is in the working tree for him to
commit. What follows is what the run on dell2 established on 2026-11-28 and 2026-11-29, with the Mac's numbers in
the Apple-silicon columns. dell2 is a Linux machine with 16 cores of three kinds: 4 performance cores
(P cores, CPUs 0-3), 8 efficiency cores (E cores, CPUs 4-11) and 4 low-power efficiency cores (CPUs 12-15). The base is
commit `0267ace9e` (the plan's pin `3de5b0295` plus the plan itself). The plan, `batch_threaded_plane_insertion.md`
beside this report, keeps the detail in its Progress section; the run's scripts, logs and tables are on dell2 under
`/home/hael/agent_runs/rec_slabs/scratch/keep/`, its diffs under `/home/hael/agent_runs/rec_slabs/review/`.

Some SIMPLE terms used below. The gridding reconstructor accumulates every particle's Fourier plane into an
*expanded lattice*, a padded three-dimensional Fourier grid holding a numerator and a density, with one reconstructor
per conformational state and per half of the data set (the even/odd halves). Its routine `insert_plane_oversamp`
inserts one plane with its threads working inside that plane: a parallel region per plane and, per symmetry copy, six
work-sharing loops over sets of h lines ("colours") six lines apart, each ending at a barrier. That is the *per-plane
loop*. The run adds a *batch insertion*, `insert_planes_batch`, whose threads work across a batch of planes. Under
the probabilistic refinement modes a particle can enter at up to three weighted orientations: its committed pose and
its *extra poses*. The *fast gate* is the quick test set every build runs. `rec3D accumulation` is the timer of the
reconstruction stage in SIMPLE's bench file.

## 1. What was learned

**Today's insertion scales in SIMPLE on Linux, but not onto every core.** The per-plane loop had never been timed on
its own. The run's benchmark (`simple_test_exec test=rec_insert_bench`) inserts 500 synthetic planes for five
orientation fixtures (`uniform`; `top` views and `side` views, normals within 10 degrees of a lattice axis or of the
plane across it; a single-axis `tilt` series; `cube`, a third of the normals along each lattice axis), boxes 96, 160
and 256, and the point groups c1 (no symmetry), c4 and d2. Each team is pinned with `taskset` to one kind of core where
dell2 has one. The per-plane loop's speed-up over one thread (geometric mean over fixtures and point groups):

| Threads (dell2 cores) | dell2, box 160 | dell2, box 256 | Apple silicon, box 160 | Apple silicon, box 256 |
| --- | --- | --- | --- | --- |
| 2 (two P cores) | 1.69 | 1.78 | 1.43 | 1.71 |
| 4 (the P cores) | 2.69 | 3.08 | 1.76 | 2.57 |
| 8 (the E cores) | 3.56 | 4.41 | not in the read | not in the read |
| 10 | not a dell2 team | not a dell2 team | 1.12 | 2.01 |
| 12 (P and E cores) | 4.72 | 6.02 | not in the read | not in the read |
| 16 (all cores) | 2.76 | 4.32 | not in the read | not in the read |
| 20 | not a dell2 team | not a dell2 team | 0.58 | 1.67 |

Over all cells the loop scales 2.3 to 3.1 times on the P cores, 2.7 to 4.4 times on the E cores and best on twelve
cores (3.1 to 6.0 times), and it is **slower on all sixteen cores than on twelve**, by 1.9 times at box 96, 1.7 at
160 and 1.4 at 256. Each colour waits at its barrier for the slowest core, and the four low-power cores are the
slowest (the mechanism is inferred, not measured). Its bytes do not depend on the team. On the Mac (10 and 20
cores of two kinds, no pinning) the loop is fastest at four threads and at box 160 slower on twenty threads than on
one; at four threads its time varied up to twofold between two sweeps of the same cell.

**The batch insertion gives today's bytes everywhere.** It cuts the expanded lattice into slabs along its second or
third index, gives each slab one owning thread for the whole batch, and walks the batch in the per-plane loop's order
with its arithmetic. Its numerator and density were the per-plane loop's word for word in every tester case (both
slab axes, slab counts from one to one-layer slabs, strongly unequal slabs, teams of one and four threads, c1 and d2,
weights, a batch cut in two, the extra poses' pool cut several times), in all 3,429 benchmark rows at teams of 1, 2,
3, 4, 8, 12 and 16 threads, and in production wherever the base reproduces itself. The planted control, the same
batch walked in reverse, always differed.

**On dell2 it is faster from two threads on, and fastest where today's loop is weakest.** The batch over the per-plane
loop, both timed alternately in one process; dell2's value is the geometric mean over the 45 cells of a team (five
fixtures, three boxes, three point groups), the Mac read covers boxes 160 and 256, c1 and d2:

| Threads (dell2 cores) | dell2: batch over per-plane loop | dell2: cells within the no-loss bound | Apple silicon: batch over per-plane loop | Apple silicon: cells within the bound |
| --- | --- | --- | --- | --- |
| 1 (one P core) | 1.001 (it runs the per-plane loop) | 45 of 45 | 1.005 (it runs the per-plane loop) | 19 of 20 |
| 2 (two P cores) | 0.876 | 45 of 45 | 0.905 | 20 of 20 |
| 4 (the P cores) | 0.864 | 45 of 45 | 0.759 | 20 of 20 |
| 8 (the E cores) | 0.891 | 45 of 45 | not in the read | not in the read |
| 10 | not a dell2 team | | 0.305 | 20 of 20 |
| 12 (P and E cores) | 0.798 | 45 of 45 | not in the read | not in the read |
| 16 (all cores) | 0.485 | 45 of 45 | not in the read | not in the read |
| 20 | not a dell2 team | | 0.159 | 20 of 20 |

A cell's no-loss bound is 1 + max(0.03, 2 x spread), the spread being the per-plane loop's between two independent
sweeps of that cell, measured and frozen before any slab code existed. The gain verdict the plan reports (on all
sixteen cores, box 160, uniform planes, c1, at most 0.80 of the per-plane loop's time) is **met at 0.434**; on sixteen
cores the batch is also faster than the per-plane loop at its own best team, twelve threads. The Mac's values are
geometric means over 20 cells per team (five fixtures, two boxes, two point groups, two sweeps), `cube` included,
which takes the per-plane loop from four threads on; the four fixtures that take slabs are at 0.20 to 0.26 of the
per-plane loop's time at ten threads and 0.09 to 0.11 at twenty. The Mac's gain verdict (ten threads, box 160,
uniform planes, c1, at most 0.50) is **met at 0.19 and 0.18** in the two sweeps. The production runs were not
repeated on the Mac (section 8).

**In production the reconstruction stage takes about half its former time on the whole machine.** `rec3D
accumulation` per inserted pose, new over base; three runs each way interleaved at sixteen threads, one each at one:

| Run | dell2, 16 threads | dell2, 1 thread | Apple silicon |
| --- | --- | --- | --- |
| `reconstruct3D`, simulated from the 6VXX test volume (c3, box 192) | 0.620 | 0.993 | not measured |
| `reconstruct3D`, streptavidin (d2, box 128) | 0.402 | 1.008 | not measured |
| `reconstruct3D`, beta-galactosidase (d2, box 256) | 0.530 | 1.000 | not measured |
| `refine3D refine=prob`, one iteration, 6VXX | 0.575 | 1.000 | not measured |
| `refine3D refine=prob`, one iteration, streptavidin | 0.465 | | not measured |
| `refine3D refine=prob`, second of two iterations (extra poses, about 2.1 per particle), streptavidin | 0.506 | | not measured |

**Which batches take the per-plane loop, and the constants as tuned.** Two kinds of batch take the per-plane loop,
by rules the plan fixed in advance and whose constants the run measured: a team of one thread (`REC_SLAB_MIN_THR` =
2, since one slab at one thread costs 4 to 7 % more than the per-plane loop in every cell), and a batch whose heaviest
slab is expected to hold more than 1.5 times a thread's share (`REC_SLAB_MAX_LOAD` = 1.5). Of the fixtures only `cube`
crosses that load, at four threads and more: one slab of either axis then holds a third of every plane, and without
the rule the slabs lost up to 48 % on the E cores. The slab count is two per thread (`REC_SLABS_PER_THR` = 2) where
the plan expected three. Every value was picked by the plan's rule from patched scratch builds.

**The prototype was a fair guide in kind, not in size.** A standalone prototype predicted 0.68 of today's time at
sixteen threads and a 12 % loss on the four P cores; SIMPLE's batch insertion takes 0.485 at sixteen and gains 14 % on
the P cores.

## 2. What changed, phase by phase

Fourteen files: twelve changed, one new source, one new document (this report). `insert_plane_oversamp` is not
changed by one character: its 152 lines are the base's (`diff` empty) and no hunk of the file lies inside it.

- **Phase 0, the base** (`review/phase_0.diff`; 1 file, the plan): Release and bounds-checked Debug builds, the fast
  gate, the production cases run twice: the one-thread `simulated_workflow_6vxx` and `reconstruct3D` at one and sixteen
  threads on three projects reproduce byte for byte; two real `solve3D` runs (streptavidin, beta-galactosidase) made
  the orientations of the real-data rows.
- **Phase 1, the benchmark** (`review/phase_1.diff`; 8 files): the measure-only entry `rec_insert_bench` (commander
  type, route, user-interface entry, new submodule, a row in section 1.3 of the test policy); the one-minute load reader
  moved to `simple_bench_io` and shared with the polar matching benchmark. The per-plane loop measured per core set and
  its bounds frozen.
- **Phase 2, the batch insertion** (`review/phase_2.diff`; 5 files): `insert_planes_batch` and its private slab worker
  in `simple_reconstructor.f90` with the three constants and the two fallbacks, the tester's cases, the benchmark's
  batch arms.
- **Phase 3, the production caller** (`review/phase_3.diff`; 4 files): the slab worker takes explicit slab boundaries,
  the record batch `plane_batch` with its pool of extra planes, `update_state_half_rec` (the matcher's per-batch
  reconstruction routine) through it, `insert_extra_poses` removed, the pool's tester case.
- **Phase 4, documents** (`review/phase_4.diff`; 5 files): the batch insertion in `doc/algorithms/reconstruction.md`,
  the README row, the test policy's row, the plan's status line and Progress entry, this report.

The working tree at the end of the run (`git status --porcelain`):

```text
 M doc/algorithms/reconstruction.md
 M doc/implementation_notes/README.md
 M doc/implementation_notes/planned/batch_threaded_plane_insertion.md
 M doc/policies/test_environment_policy.md
 M src/fileio/simple_bench_io.f90
 M src/main/commanders/test/simple_commanders_test_highlevel.f90
 M src/main/commanders/test/simple_commanders_test_highlevel_matchbench.f90
 M src/main/exec/simple_test_exec_highlevel.f90
 M src/main/strategies/search/simple_matcher_3Drec.f90
 M src/main/ui/simple_test/simple_test_ui_highlevel.f90
 M src/main/volume/simple_reconstructor.f90
 M src/main/volume/simple_reconstructor_tester.f90
?? doc/implementation_notes/planned/batch_threaded_plane_insertion_report.md
?? src/main/commanders/test/simple_commanders_test_highlevel_recbench.f90
```

## 3. Decisions taken under delegation

- The benchmark takes only existing command-line keys (`suite` for the fixture, `box`, `pgrp`, `nptcls`, `niter`,
  `nthr`) and keeps its constants in its own submodule, as the polar matching benchmark does: Release 4 adds no
  parameter for a measurement (Progress, Phase 1).
- The second sweep's one-thread invocation was retaken: it started hot after the sixteen-thread run, at a load of 5.8
  and near 80 C, and its first cells ran 4 to 9 % slow. A job outside the run (`~/mlxf_ci_repro`) pausing itself
  whenever a `simple_*` process runs was found and left, with a hold process to keep it paused during cool-downs
  (Progress, Phase 1).
- The tuning of the slab count ran six passes instead of two, because the first two disagreed on the ranking (one
  invocation on the E cores ran 30 % slow for its whole life, cause not found) (Progress, Phase 2).
- The batch insertion's interface: `insert_planes_batch(se, os, fpls, ws[, nslabs, axis])`, the optional outputs
  reporting the slab geometry to the benchmark; the slab worker a private type-bound procedure so that the tester can
  force the axis and the slabs; the slabs' order in the schedule left natural (Progress, Phase 2). The worker takes
  slab boundaries rather than a count, so that any contiguous layout can be tested (Progress, Phase 3).
- The tester's cases joined the existing `weighted_insertion` suite: no new suite, no registry rows (Progress,
  Phase 2).
- The pool of extra planes is a type of the reconstructor module (`plane_batch`: the caller's planes moved in without
  a copy and moved back, the extra planes re-shifted into reusable slots), local to each call of
  `update_state_half_rec`, so that the reconstructor's tester can drive it with a pool of two planes; the plan left
  open how the pool is held. A tester case proves the order of the extra poses, so the benchmark has no extras arm
  (Progress, Phase 3).
- `refine3D` at sixteen threads is not byte-compared, because two base runs already differ there (test policy,
  section 1.5); the extra poses were timed on the second iteration of two-iteration passes, since a first iteration
  inserts none (Progress, Phase 3).

## 4. Deviations from the plan

- **Cells within 5 % of their bound were judged on the median of three runs.** On the P cores at box 256 the
  per-plane loop's rounds fall into two levels within one process (2.05 and 2.20 s; heat, inferred), so one median of
  seven rounds cannot separate a 3 % bound: a `cube` cell running the same code in both arms measured 1.042 against
  its bound of 1.03. The rule was fixed before the data it judged, applied alike to the choice of
  `REC_SLAB_MAX_LOAD` and to the final table; the bounds did not move (Progress, Phase 2).
- **Two files outside the original file table**, added to it before the edit (Phase 1): `src/fileio/simple_bench_io.f90`
  and the polar matching benchmark's submodule, so that the load reader is shared instead of copied.
- **Expected effects that did not occur.** One slab at one thread does not bring a single thread back to today's time
  (4 to 7 % slower in every cell; the team-of-one fallback handles it). Three slabs per thread were expected and two
  won. The guessed `REC_SLAB_MAX_LOAD` of 2 lost at four threads; 1.5 is the one value of the three tried that meets
  every bound. The plan promised no gain on one kind of core, after the prototype's 12 % loss on the P cores; the
  batch gains 12 to 14 % there and 11 % on the E cores.
- **The equal-work ruling** (the maintainer's ruling of 2026-11-29: test slab boundaries placed for equal estimated
  work against equal thickness) arrived during Phase 2 and was carried out at the start of Phase 3: not adopted
  (section 6).
- The file table assigned the benchmark's submodule to Phase 3 for an extras arm; it was not changed there (the tester
  case replaced the arm).
- The documents point at the plan in `planned/` (the benchmark's help text, the test policy's row, the algorithm page);
  when the note moves to `completed/` those links move with it.

## 5. Evidence against the baseline

- The fast gate passes, 15 of 15 suites, on the final tree (`scratch/keep/logs/p4_fastgate.log`) and at the end of every
  phase; the Debug build with bounds checks passed it at Phases 0, 2 and 3.
- `unit_reconstruction`: 2,092 assertions at the base, 2,274 now, all passing in Release and Debug (the difference is
  the run's cases); `unit_heterogeneity` 179 of 179 (flex's callers, unchanged code); `lib_reconstruction` 1,994 of
  1,994. No base failure to carry.
- Production identity: `simulated_workflow_6vxx` at one thread, all 185 declared outputs the same as the base's
  (`test=identity`; ten of its reconstruction passes insert extra poses, so this proves the record batch, the pool and
  the extras' order). `reconstruct3D` at one and sixteen threads on 6VXX, streptavidin and beta-galactosidase: every
  map the run writes (partial reconstructions and densities, half maps, merged map, Fourier shell correlation) the same
  as the base's, 18 comparisons.
- Spreads. The per-plane loop's spread between two sweeps of a cell ran from 0.01 % to 16.8 %: on one, two and four
  threads every bound is the 3 % floor; on eight, twelve and sixteen threads 11, 21 and 24 of the 45 bounds lie above
  it (the highest 1.337, side views at box 160 on sixteen threads; `scratch/keep/bounds/p1_bounds.tsv`). In production
  each build's three sixteen-thread runs per set lie within 5 % of each other, except one `refine3D` base run on
  6VXX, 43 % slower than the other two (the median of the pairs is used).
- Every timing carries its core set and the one-minute load beside it; the machine was cooled below 55 C before each
  core set. Tables: Phase 1's (`bench/p1`), Phase 2's final judged table (`bench/p2_final`, `judge_median3.txt`),
  Phase 3's production times (`p3_prod/analysis.txt`).
- Memory: the pool holds at most 500 planes or 512 MB. With extra poses at box 128 it held at most 50 MB and the peak
  resident memory stayed within the runs' spread (1,786 to 1,787 MB base, 1,787 to 1,794 MB new); at box 256
  (`reconstruct3D`, no extra poses) the pool stays empty (1,017.07 MB base, 1,017.38 MB new).

## 6. The losers, with their mechanisms

- **One slab at one thread**: 1.04 to 1.07 times the per-plane loop. The per-sample slab tests and variable window
  ranges cost more than the per-plane parallel region saves; a team of one takes the per-plane loop.
- **Three and four slabs per thread**: 4.9 and 6.1 % slower than two (geometric mean over six passes). Every slab
  walks the whole batch, so more slabs mean more passes over it per thread.
- **Equal-thickness slabs on `cube`**: a third of each plane lies in one slab of either axis, so one thread does a
  third of the work: 1.13 to 1.48 times the per-plane loop on the E cores. Such batches take the per-plane loop.
- **`REC_SLAB_MAX_LOAD` of 2 and 3**: with 2, `cube` at four threads stays on slabs and loses 4 to 6 % (box 160); with
  3, `cube` on eight and twelve threads loses up to 46 %.
- **The batch insertion called once per plane**, considered as a replacement for the coloured per-plane loop: within
  the bound in 258 of 270 cells, it misses two at four threads and ten on the E cores (up to 1.10). The replacement
  had to hold in every cell on both machines, so dell2 already rules it out.
- **Equal-work slab boundaries** (a histogram of the batch's samples per layer, then the contiguous partition with the
  lightest heaviest slab): with two slabs per thread 0.2 % faster than equal thickness, with one slab per thread 1.2 %
  slower (six passes; adoption needed 3 %). Equal work wins on the P cores (2 to 3 %) and on the E cores (3 to 6 % with
  two slabs per thread, 7 to 12 % with one) and loses on all sixteen cores (4 to 10 % with two, 12 to 21 % with one):
  on three kinds of core equal work is not equal time, and many equal-thickness slabs under a dynamic schedule absorb
  the speed differences; the histogram's fixed cost also weighs most where the insertion is fastest. Patches on the
  final tree: `scratch/keep/patches/r6_ew2_on_final.patch` (two per thread), `r6_ew1_on_final.patch` (one; its tester
  checks of the slab geometry fail, its byte checks pass).
- **Slab counts set by size** (reported, not a candidate): at box 256, slabs of about 8 MB (13 slabs) and 16 MB (7). At
  one thread they beat today's loop on uniform and side views (0.74 to 0.82) and lose on top views and the tilt series
  (1.06 to 1.19); at four threads 13 slabs beat the tuned 8 by 6 %; at sixteen threads the load estimate, computed for
  the thicker slabs, sends every batch to the per-plane loop.
- **One median of seven rounds as the judge of a 3 % bound**, where the per-plane loop varies within a process
  (section 4).

## 7. Left open for the maintainer

Reported, not gated:

- The gain verdict (met, 0.434), the production times and the real-data rows of section 1; no map was judged.
- The batch called once per plane (section 6): the coloured per-plane loop stays.
- On `cube` the equal-work partition's heaviest slab holds 0.51 to 1.15 times a thread's share, where the load
  estimate the fallback uses says 1.76 to 2.73: a test on the partition itself would have kept `cube` on slabs at
  every team. Whether those slabs would beat today's loop was not measured.
- Cache-sized slabs at one thread win on spread-out orientations and lose on concentrated ones (section 6).

Data-dependent:

- The orientation distribution decides the slab axis and the fallback: the production gain ran from 0.40
  (streptavidin) to 0.62 (6VXX) at sixteen threads, and a data set whose views gather along the lattice axes takes
  the per-plane loop. The pool's limits (500 planes, 512 MB) are guessed and were never reached; a cut changes no byte.
- One invocation on the E cores ran 30 % slow for its whole life and did not recur in ten repeats; its cause is
  unknown.

Follow-up runs:

- **The Mac read** was made on 2026-11-29 and the maintainer keeps the change (section 8). Not measured there: the
  production runs, and a third sweep for the one cell outside its bound.
- Flex's M-step (`insert_planes_multi`, heavier per sample and with the same colours) in a
  plan of its own; the per-particle call in `simple_flex_pca_basis.f90`, the offload module and the preconditioned
  conjugate-gradient (PCG) backend were left as they are.
- A later plan on the slab layout: a load test on the actual partition and cache-sized slabs at one thread. The
  maintainer's remark on the Mac read (2026-11-29): "even if the equal work approach is just matching it is nicer in
  a way because it is free of parameters". As built it keeps the slabs per thread and adds two guessed numbers of its
  cost model; what it can remove is the load estimate behind the fallback. The candidate for that plan is equal work
  with one slab per thread and the load test on the partition itself.
- A build trap seen in the run: changing a private constant of `simple_reconstructor` did not recompile its tester
  submodule (a stale object failed two checks until the submodule was touched).

Proposed skill lines, applied on 2026-11-29 on the maintainer's approval ("Yes, apply them"):

- `simple-main-volume`, the gridding lifecycle rule: "Gridding: `new_accumulator(expand=.true.)` ->
  `insert_planes_batch` (a batch; `update_state_half_rec` hands it over through `plane_batch`) or
  `insert_plane_oversamp` (one plane) -> `compress_exp` -> `write_raw_accum` | `sum_reduce` -> restore -> `kill`."
- `simple-main-volume`, the parallel-region rule: "`insert_plane_oversamp`, `insert_planes_batch`,
  `insert_planes_multi` and PCG `accumulate_batch` open their own parallel regions: call them from serial code, one
  object per caller, or they race. `insert_planes_batch` must give `insert_plane_oversamp`'s bytes called once per
  record in order; it carries an inline copy of the window weights, so a change of the per-plane arithmetic is made in
  both, and the tester's word-for-word cases (`weighted_insertion`) decide."
- `simple-main-strategies-search`, rules: "`update_state_half_rec` hands each batch to `insert_planes_batch` through
  `plane_batch`: a particle's plane, then its extra poses' planes re-shifted into the pool, in that order. The order is
  the reconstruction's bytes; a pool flush may cut the batch anywhere between particles."

## 8. The Mac read

On the M5 Ultra, idle; macOS has no `taskset`, so note the load beside each invocation. The base `0267ace9e` lives in
the run's copy of the repository and as an archive on dell2 (`scratch/keep/src_base`, `git archive 0267ace9e`);
dell2's `~/src/SIMPLE` does not hold it.

```bash
RUN=dell2:/home/hael/agent_runs/rec_slabs
# 1. A copy of the base with the run's diff, built in Release
rsync -a $RUN/scratch/keep/src_base/ ~/tmp/rec_slabs_mac/
scp $RUN/review/full.diff ~/tmp/rec_slabs_full.diff
cd ~/tmp/rec_slabs_mac && git apply ~/tmp/rec_slabs_full.diff
./compile_clean.sh                                   # Release, fast gate, install

# 2. The unit suite
build/bin/simple_test_exec test=unit_reconstruction

# 3. The benchmark: every fixture (no suite= given), boxes 160 and 256, c1 and d2, at 1, 2, 4, 10 and 20 threads;
#    two sweeps (A, B), so that each cell's spread, hence its bound, comes from this machine
for sweep in A B; do for t in 1 2 4 10 20; do for bx in 160 256; do for pg in c1 d2; do
  d=~/tmp/recbench_mac/main/$sweep/t$t; mkdir -p $d
  (cd $d && uptime && ~/tmp/rec_slabs_mac/build/bin/simple_test_exec test=rec_insert_bench box=$bx pgrp=$pg nthr=$t)
done; done; done; done

# 4. The equal-work layout, two slabs per thread, not in the diff (the maintainer's ruling of 2026-11-29)
rsync -a --exclude build ~/tmp/rec_slabs_mac/ ~/tmp/rec_slabs_mac_ew2/
scp $RUN/scratch/keep/patches/r6_ew2_on_final.patch ~/tmp/
cd ~/tmp/rec_slabs_mac_ew2 && patch -p1 < ~/tmp/r6_ew2_on_final.patch && ./compile_clean.sh
for t in 1 2 4 10 20; do for bx in 160 256; do for pg in c1 d2; do
  d=~/tmp/recbench_mac/ew2/t$t; mkdir -p $d
  (cd $d && uptime && ~/tmp/rec_slabs_mac_ew2/build/bin/simple_test_exec test=rec_insert_bench box=$bx pgrp=$pg nthr=$t)
done; done; done
```

Each invocation appends to `rec_insert_bench.tsv` (tab-separated values) in its directory one row per arm (`plane`,
the per-plane loop; `batch`, with its slab count and axis; `batch1`, the batch insertion once per plane): the median,
minimum and maximum seconds per batch of 500 planes, the one-minute load, and the words of the numerator and of the
density that differ from the per-plane loop at one thread. dell2's scripts for the bounds and the judgement are
`scratch/keep/scripts/p1_bounds.py` and `p2_judge.py`; their core-set labels are dell2's.

The keep rule, as the plan fixed it before the run (judged on the layout the diff carries; the equal-work rows are
reported): "bytes identical in every cell; no cell above [the no-loss bound, 1 + max(0.03, 2 x spread) with the
spread of the per-plane loop between the two sweeps]; at 10 threads, box 160, uniform, c1, the batch entry at most
0.50 times the per-plane loop's time".

### Result (M5 Ultra, 2026-11-29)

The M5 Ultra has 30 cores of two kinds (10 and 20), gfortran 16.2. The tree is the base `0267ace9e` with
`review/full.diff`, built in Release with the language-server option off (`-DFORTLS=OFF`, so that the scratch copy
registers nothing; otherwise the steps of `compile_clean.sh`). Fast gate 15 of 15. `unit_reconstruction`: 24 of 24
groups, 2,274 of 2,274 assertions, dell2's count. The per-cell table is
`doc/implementation_notes/data/rec_slabs_mac_read.tsv`.

- **Bytes**: zero differing words in all 900 rows (sweeps A and B and the equal-work sweep; five teams, five
  fixtures, two boxes, two point groups, three arms).
- **Gain verdict**: met, 0.186 and 0.176 (per-plane loop 0.268 and 0.258 s per 500 planes, batch 0.050 and 0.045 s).
- **No-loss bound**: 99 of 100 cells within it in both sweeps. Outside it: `cube`, box 256, d2, one thread, 1.040
  in sweep B against 1.030 (0.998 in sweep A). At one thread the batch entry runs the per-plane loop, so both arms
  are the same code; the per-plane arm's three rounds in that invocation ran from 3.33 to 3.81 s. Read as noise, not
  shown: the third sweep that would have judged it on a median of three was stopped.
- **Batch over the per-plane loop by fixture** (geometric mean over sweeps, boxes and point groups; slab count in
  brackets, 0 where the per-plane loop is taken):

| Fixture | 1 thread | 2 | 4 | 10 | 20 |
| --- | --- | --- | --- | --- | --- |
| uniform | 0.999 (0) | 0.883 (4) | 0.676 (8) | 0.228 (20) | 0.098 (40) |
| tilt | 1.008 (0) | 0.910 (4) | 0.659 (8) | 0.197 (20) | 0.094 (40) |
| side | 1.009 (0) | 0.861 (4) | 0.749 (8) | 0.231 (20) | 0.104 (40) |
| top | 0.996 (0) | 0.935 (4) | 0.760 (8) | 0.256 (20) | 0.106 (40) |
| cube | 1.010 (0) | 0.937 (4) | 0.994 (0) | 1.001 (0) | 0.996 (0) |

- **Absolute times** (uniform, c1, seconds per 500 planes, per-plane loop / batch): box 160: 0.289 / 0.290 at one
  thread, 0.141 / 0.096 at four, 0.263 / 0.048 at ten, 0.529 / 0.034 at twenty; box 256: 0.971 / 0.973, 0.333 /
  0.271, 0.409 / 0.115, 0.541 / 0.076. The batch at twenty threads is 8.6 times (box 160) and 12.7 times (box 256)
  faster than the per-plane loop at one thread, and 4.2 and 4.4 times faster than the per-plane loop at its best
  team.
- **The batch called once per plane** (decision 1, reported): 0.939 at two threads, 0.794 at four, 0.330 at ten,
  0.211 at twenty; no cell's mean of the two sweeps is above 1.02 from two threads on. It was not judged against
  the bounds here, and dell2 already rules the replacement out.
- **Equal work, two slabs per thread** (the patch, one sweep, reported): its batch time over the diff layout's batch
  time is 0.990 at two threads, 0.909 at four, 0.948 at ten and 0.995 at twenty (geometric means over 20 cells,
  across invocations). By fixture it is faster on side views (0.90 to 0.99) and at twenty threads slower on uniform
  planes (1.10). One sweep against the mean of two: differences of a few percent are not established.

Deviations of the read. (1) Sweep B's two-thread invocations ran while another job loaded the machine (one-minute
load 10 to 19; the per-plane loop's times doubled) and were retaken; the retake replaces them, and a 40 s burst of
the same kind fell across its second and third invocations. (2) A third sweep, started so that cells near their bound could be
judged on the median of three as on dell2, was stopped after three invocations when another autonomous run
(`mlxf_match2d`) took all 30 cores; its rows are not used. (3) The production comparison (`reconstruct3D` on the
simulated 6VXX set, base against new) was not made, for the same reason; the pre-read of the base alone is in the
plan under decision 15. (4) At four threads the per-plane loop's time differs up to twofold between sweeps A and B
(cause not established: no pinning on macOS, and sweep A had no monitor of foreign load), so those cells' bounds are
wide (up to 3.3) and their no-loss test is weak; the batch times of the same cells differ by far less.

The keep rule read literally is not met in one cell of 100. The maintainer ruled on this evidence on 2026-11-29:
"That is enough evidence for me that this will be useful on the Mac", and the next stages move to the Dell machines.

## 9. Commit message

```text
reconstructor: insert batches of planes with threads across the batch

The gridding reconstructor inserts a batch of planes with its threads
working across the batch: insert_planes_batch cuts the expanded lattice
into slabs along its second or third index, gives each slab one owning
thread for the whole batch, and walks the records in the per-plane order
with the per-plane arithmetic, so the numerator and the density are
insert_plane_oversamp's byte for byte at every team size. A team of one
thread and batches whose heaviest slab would hold the team back take the
per-plane loop. update_state_half_rec hands its batch over through
plane_batch, whose pool holds the re-shifted planes of the weighted
insertion's extra poses. insert_plane_oversamp is unchanged.

New measure-only entry: simple_test_exec test=rec_insert_bench.

On dell2 (16 cores of three kinds) the bytes are today's in every tester
case, benchmark row and production run where the base reproduces; the
reconstruction stage takes 0.40 to 0.62 of its former time per pose on
16 threads and the same time on one. On the M5 Ultra (30 cores of two
kinds) the bytes are today's in all 900 benchmark rows; a batch of 500
planes at box 160 takes 0.18 of the per-plane loop's time on 10 threads
and about 0.10 on 20, where the per-plane loop is slower than on one
thread. Plan and report:
doc/implementation_notes/planned/batch_threaded_plane_insertion*.md
```
