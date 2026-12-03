# The accumulation on x86: the walk's speed, FLEX by range

Status, 2026-12-03: run `acc_x86` done on `fwl-c142985` (decisions ruled as recommended, the run's `rulings.md`
R2; the machine and its load rule R1; the build recipe R3); report `accumulation_x86_report.md`. Open: the
maintainer's reads (decision 7) and the Mac read (decision 13), commands in the report. Base: `bf3de7ae8`, which
adds this note and carries the port of `completed/pcg_worker_accumulation.md` onto `f2d47c6ac`; the first session
re-checks the premises of section 1 at it. Supersedes: nothing. Takes over the code tails of two finished plans:
Phases 13, 14 and 16 of `doc/refactoring_notes/completed/pcg_only_reconstruction.md` (its decision 31) and the
x86 speed question of `completed/pcg_worker_accumulation.md`. Depends on: the batch walk in one order with half
accumulators (validated: yes on dell2 and the M5 Ultra, not on the target), `rec3D_accum_bench` (validated: yes).

Written for a run on the target, `fwl-c142985` (section 9), with small measurements only: the run builds,
measures on the benchmark and the testers, and hands over. Every read on real data, the Dell read of
`completed/pcg_worker_accumulation.md` (its decision 13) among them, is the maintainer's after the run, on the
commands the report gives (decision 7).

Three trees are named throughout:

| Name | Commit | What it is |
| --- | --- | --- |
| NEW | the base | the walk in one order, accumulators over h >= 0, plane values booked as preparation |
| PRE | `f2d47c6ac` | the same master before the port: the walk replaying the per-particle loop, full accumulators |
| GRID | `2256adc8a` | the last tree with the gridding backend (`rec_backend=gridding`, `rec_insert_bench`) |

## 1. Why

On the maintainer's Dell node (PorF, 18,751 particles, box 240, ten parts of eight threads, 2026-12-01) a PCG
worker took 16.3 s per part to accumulate against the gridding backend's 6.0 s, with a peak of 2.5 GB against
0.95 GB, and the PCG assembly took 20 s against 5 s. Gridding is deleted since `f2d47c6ac`, so that difference is
now what every reconstruction pays on x86. The run `acc_walk` (dell2, 2026-12-02) brought the walk to 0.79 to 0.84
of its time at box 256 and the worker's peak from 2.76 to 1.98 GB, and showed where the rest lies; it was never
measured on the node, and it left the gap itself unexplained:

- On dell2, alone on four cores at box 256, the PCG walk took 1.63 s (c1) and 5.75 s (d2) per 500 planes against
  the gridding batch insertion's 0.62 s and 2.28 s on the same orientation fixtures (2.1 to 2.6 times at the other
  teams). On the M5 Ultra the two were level. A lead and not a like-for-like finding: the work differs (below).
- A sampled profile of the dell2 worker (beta-galactosidase, sixteen threads / one thread): the deposit
  `scatter_window_pair_nowrap_range` 50 % / 60 %, the window's factors (`apod_fast`, `apod_vecs_3d_fast`) 16 % /
  16 %, the sweep `walk_range` 10 % / 7 %, `plane_loc` 8 % / 1.5 %, libm's `lroundf` (every `nint` of a location
  is a library call) 4 % / 4.5 %, the plane-value step under 2 %.
- Workers beside workers did not explain it on dell2 (the walk slowed by 1.03 to 1.28 beside copies of itself,
  the gridding insertion by 1.10 to 1.71), but dell2 has sixteen cores of three kinds and is not the node.

Facts read in the code at `bf3de7ae8` (checked again on 2026-12-03 by a second session):

1. `walk_range` (`src/main/volume/simple_reconstructor.f90`) does, per plane sample: `plane_loc` (a `matmul` of
   a three-vector), `nint(loc)`, `win_below_fold`, `win_wraps`, the range test, `kbwin%apod_vecs_3d_fast` (which
   takes `nint(loc)` a second time, `src/main/interp/simple_kbinterpol.f90`), then one of the two range deposits
   of `src/main/volume/simple_rec_lattice.f90`: 27 taps, each into `B` (complex) and `D` (real), two arrays.
2. A range's rows take their samples from `range_k_interval`, a superset along the range's index (2 or 3) only.
   With one range (a team of one) every sample of the disk is located and rounded, and about half are then
   dropped by `win_below_fold` (the window lies in the half that is never read). `row_k_interval` takes any
   lattice index, the first included.
3. The accumulators are `(hlims(1):hlims(2), lims3(2,:), lims3(3,:))` on the lattice padded by `padf` = 2: at
   box 256 about 0.75 GiB for the pair. Consecutive samples of a row lie `padf` lattice units apart.
4. The gridding batch insertion (`insert_planes_slabs`, GRID's `src/main/volume/simple_reconstructor.f90`)
   deposits the same 27 taps with the same weight form `wx * (wy * wz)` into `cmat_exp` and `rho_exp`, whose
   bounds follow the native lattice (the `acc_walk` journal: fifteen times fewer elements than PCG's full
   accumulators). It evaluates the location per row as `hrow + k * r2`, tests range membership on one coordinate
   before computing the other two, and visits each Friedel pair once.
5. FLEX's two M-step accumulations (`accumulate`, `accumulate_rhs` of `flex_coupled_op`,
   `src/main/flex/fit/simple_flex_pca_coupled_op.f90`) thread within one particle by row colours
   (`do l = 0, stride-1` around an `omp do`) and take the wrapping rim in an `omp single`: the scheme the
   single-volume walk replaced (run `pcg_slabs`: 0.49 of the loop's time at sixteen threads on dell2).
6. `rec3D_accum_bench` (`simple_test_exec`; keys `suite`, `box`, `pgrp`, `nptcls`, `niter`, `nthr`) times the
   walk per team and compares every round's bytes with the walk at one thread; rows go to
   `./rec3D_accum_bench.tsv`. With bench on, a reconstruction worker writes the lines `rec3D particle
   preparation`, `rec3D accumulator set-up`, `rec3D accumulation` and `rec3D partial write`
   (`src/main/strategies/search/simple_matcher_3Drec.f90`), and the master `BENCH/REC_ASSEMBLE_BENCH.txt`.
7. The walk's order per element and the deposit's form are a contract since the port
   (`doc/policies/3D/reconstruct3D_policy.md`, "Scatter reproducibility"): a device reproduces them. The skill
   `simple-main-volume` says the same since 2026-12-03 (decision 12).
8. `range_layout` (same file) locates the samples of every third row and column per symmetry copy (`plane_loc`,
   `nint`, `win_below_fold`) to estimate the load, a pass that runs only with more than one range. With many
   ranges `range_k_interval`'s superset margins locate some samples in more than one range. Both fit the
   profile's `plane_loc` at 8 % on sixteen threads against 1.5 % on one.
9. `begin_reduction` zeroes the working accumulators with the team, layer by layer along the third index,
   static schedule: that first touch places the pages. The walk's ranges are cut by load and run along the
   second or the third index, so a thread's range is in general on pages another thread touched first.
10. The target (section 9) has two sockets (two NUMA nodes, distance 21), glibc 2.28 and transparent huge pages
    `enabled=always`, `defrag=madvise`. glibc's `glibc.malloc.hugetlb` tunable arrived in 2.35 and does not
    exist there; under `always` the large accumulators may already be on huge pages, granted at fault time
    when free 2 MiB pages exist (no compaction unless advised). `perf` is not installed.

Hypotheses, each with the measurement that tests it (Phase 0, before anything is built):

- **H1, address translation.** A window writes 18 row segments on up to 18 pages of 4 KiB spread over hundreds
  of MiB, where the gridding lattice was eight times denser in samples and the Mac has 16 KiB pages.
  Test (fact 10): a scratch tree that advises the two accumulators `MADV_NOHUGEPAGE` in one arm and
  `MADV_HUGEPAGE` in the other (start rounded up to a page, the length down), each arm reading `AnonHugePages`
  of the accumulators' mappings from `/proc/self/smaps` after the zeroing, timed on the benchmark. An arm the
  kernel does not honour is reported as such.
- **H2, cache lines.** `B` and `D` are two streams per row; one interleaved accumulator halves the lines a
  window touches. Test: a scratch tree whose walk deposits into one array of three reals per element
  (`re`, `im`, `d`), bytes compared after de-interleaving, timed on the benchmark (no cache counters: fact 10).
- **H3, the dropped half and the located samples.** Half of the located samples are dropped after location and
  rounding; the layout pass and the range margins locate more (fact 8). Test: a scratch tree that counts the
  samples located per window deposited, walk and layout apart, at teams 1, 8 and 16; then one with the row
  interval along the first index added (fact 2), bytes compared, timed. The counts say whether the layout pass
  is a candidate of its own (reported; building it needs a ruling).
- **H4, rounding by library call.** Test: a scratch tree with one inline rounding per sample shared by the walk
  and the factors, bytes compared, timed.
- **H5, the location's form.** Test: a scratch tree with `plane_loc` written out as two products and a sum per
  coordinate; kept only if no byte changes (it may contract differently).
- **H6, NUMA placement** (facts 9, 10). Pages first touched on the other socket, or by another thread's layers,
  cost the walk. Test, on the benchmark at eight threads: the walk pinned to the physical cores of node 0 with
  its memory on node 0 (`numactl --physcpubind=0-7 --membind=0`) against the same cores with the memory on
  node 1 (`--membind=1`), and sixteen threads on one node against eight on each node. A gap of 3 % (*guessed*)
  or more makes the placement a candidate: the zeroing in the walk's own ranges (fact 9), built only if the
  scratch tree shows it with identical bytes. How ten parts share the node in production is the maintainer's
  read (decision 7).
- **H7, FLEX.** The two accumulations of fact 5 wait on the team: the colours meet `stride` times per record
  and symmetry copy, the rim runs on one thread. Test: a scratch tree that times the two routines at teams 1,
  8 and 16 on the coupled-operator tester's box-64 fixture (`suite=flex_coupled_operator_64`), and their share
  of one M-step there. Their share of a probe-EM iteration on `flex_pca_blobs` is the maintainer's read.

## 2. Contract

- Every code phase is identical in bytes: `B` and `D` of the walk, word for word, at every team, range count
  and chunk, equal to NEW's; the files `test=rec3D_frac_update` writes equal to NEW's (`cmp`) where NEW
  reproduces them in Phase 0.
  The order per element and the deposit's form of the policy do not change. A candidate that cannot be made
  identical is restored and recorded; nothing here changes rounding.
- FLEX's accumulations by range replay today's order per element (per record and symmetry copy the colours in
  order, the rows of a colour ascending, then the wrapping windows) and are identical word for word to the
  present routines at one and at several threads.
- Single precision stays single: no double-precision operation per lattice element or per sample.
- The raw artifact's format, the bench record's lines and every command line stay as they are. No new
  parameter, no new environment variable read by SIMPLE, no per-file compile option, no new global flag.
- Off-state: where the machine offers no huge pages (macOS, a kernel set to `never`) the accumulators are
  allocated exactly as today and nothing else differs.
- The benchmark's peak resident size at box 256 (`/usr/bin/time -v`) does not rise above NEW's by more than 2 %
  (*guessed*; Phase 0 reports NEW's two-run spread and the bound becomes the larger of the two).

## 3. Decisions and rulings

Each decision states what is recommended and the alternative. Ruled on 2026-12-03 before the launch (the run's
`rulings.md`): R1, the machine is `fwl-c142985`, timed work on the physical cores of node 0 (CPUs 0-23) with its
memory on node 0 unless a hypothesis needs another placement (H6), a timing retaken when the load not of the run's
own is above 2, after waiting up to 30 minutes, the run's scratch `~/agent_runs/acc_x86/scratch`; R2, decisions 1
to 13 as recommended; R3, the build recipe of section 9 with gcc-toolset-15 first in `PATH` and
`-DSIMPLE_PYTHON3=/usr/bin/python3.12` if CMake does not find a Python >= 3.7 itself (it did).

1. **Scope: two deliverables, small measurements only.** (a) The walk's speed on x86 by identical changes,
   chosen by Phase 0's measurements on the benchmark. (b) FLEX's two accumulations by range, if H7 holds. No
   real data and no long entry (`flex_pca_blobs`, `lib_*`, `simulated_workflow`) in the run: those are the
   maintainer's after it (decision 7). Recommended (the maintainer, 2026-12-03: "I do not want big tests as
   part of this run"). Alternative: (a) only, FLEX left as it is.
2. **Identical changes only.** No candidate may change a byte of `B`, `D` or any output (section 2).
   Recommended: the order and the deposit's form were fixed two days ago as what a device reproduces.
   Alternative: allow one more rounding change under the oracle rule of the worker's plan (its rule 8 (e)); that
   opens the incremental location and a fused deposit, and costs the device contract a second revision.
3. **Keep rule, fixed before the data.** A candidate is kept if (i) its bytes are identical, (ii) on the reduced
   table (decision 6) its geometric mean over the cells at the production team is at least 3 % (*guessed*)
   below the tree before it, and (iii) no cell is above its frozen bound. Otherwise it is restored and recorded
   with its numbers and its mechanism; that is a success of the plan, not a stop.
4. **Order of the candidates.** Phase 0 ranks H1 to H6 by their measured gain at the production team; the code
   phases take them in that order, and a candidate whose scratch tree gave under 3 % is not built. The phase
   numbers of section 8 are labels, not an order: the driver's order is fixed, so a phase whose candidate is
   not built records the skip and exits.
5. **Huge pages, how.** If H1 holds: the two working accumulators of `reconstructor` are advised to the kernel
   as huge-page memory after allocation (`madvise` with `MADV_HUGEPAGE` through one `bind(C)` interface, Linux
   only, a no-op elsewhere and where the call fails; the owner is found in
   `.github/skills/simple-modern-fortran/references/library_owners.md` before the helper is written).
   Recommended. Alternative: nothing in the code, and the policy tells the user to set the machine
   (`defrag=always`, root only; glibc 2.28 has no per-job tunable, fact 10); cheaper, and every user who does
   not read the policy keeps the slow walk.
6. **Timing protocol.** The reduced table: `rec3D_accum_bench`, `suite=uniform`, boxes 240 and 256, `pgrp=c1`
   and `d2`, `nptcls=500`, at the production team (eight threads) and at sixteen, pinned with
   `numactl --physcpubind=<cores> --membind=0` to physical cores of node 0 (`0-7`, `0-15`; 48 to 71 are their
   hyperthread siblings), the tree before and the tree after interleaved, three alternating passes,
   the load beside every row. A cell's bound is (1 + max(0.03, 2 x spread)) times the earlier tree's median, the
   spread being that tree's between two sweeps, frozen in Phase 0 (0.03 *guessed*). Recommended: it is the
   trimmed timing ruled for `acc_walk` (its R8 and R9), and the maintainer reads speed and quality on real data
   himself. Alternative: the wider table (boxes 96 to 256, c1, c4, d2, every fixture, teams 1 to 16) as a gate in
   every phase, about half a day more per phase.
7. **The reads on real data are the maintainer's, after the run.** The report gives their commands, ready to
   paste: the Dell read of `completed/pcg_worker_accumulation.md` (its decision 13: `reconstruct3D` on PorF, ten
   parts of eight threads, bench on, `SIMPLE_SEED=1`, NEW, PRE, the final tree, GRID with both backends, each
   twice, alternating; per part the four bench lines and the peak resident size, per run the assembly record
   and the resolutions); the quality rule it is judged by (NEW and the final tree against PRE: the resolutions
   equal to the printed digits and the FSC between the merged maps at least 0.9999, *measured* on three sets on
   dell2 at 0.999998 or more, in every shell up to PRE's FSC 0.143 shell); the ten parts unbound against five
   bound to each node (H6); `flex_pca_blobs` with the scratch timers of H7 for FLEX's share of an iteration;
   the nightly entries the run leaves out (`lib_reconstruction`, `lib_heterogeneity`). Recommended.
   Alternative: none; PorF is not on the target.
8. **The assembly is not in this run.** It is measured only on PorF, so its record is part of the maintainer's
   read (decision 7); a plan for it waits on that. Recommended. Alternative: a build phase for the assembly
   without a measurement to judge it by.
9. **The interleaved accumulator (H2) is built only above 10 %.** It touches every reader of the working
   accumulators (the artifact's writer and adder, `end_accum`, the fold, the shell sums), so it is built only if
   its scratch tree gives at least 10 % (*guessed*) at the production team with identical bytes, and in the
   form of three reals per element, which adds no memory. A form of four reals (16 bytes, a third more memory
   for the accumulators) is timed in the scratch tree and reported, not built. Alternative: build the 16-byte
   form if it is the faster one, against the memory rule of section 2.
10. **FLEX by range** follows the superseded plan's decisions 6 and 7 as ruled on 2026-12-01
    (`rejected/shared_lattice_accumulation.md`), read with today's names, except the test of its decision 6: built
    only if, on the box-64 fixture (H7), the two routines take at least 15 % (*guessed*) of an M-step at eight
    threads and run less than 4 times (*guessed*) faster at eight threads than at one; ranges for a batch of
    records, today's order replayed in each range, the replaced routines kept in the tester as the reference, word
    for word. The partition code is shared with the reconstructor's `range_layout` only if that needs no change to
    the reconstructor's bytes; otherwise FLEX gets its own layout and the report says what kept them apart. No new
    benchmark entry: the timers live in the scratch tree.
11. **Where, and the files during the run.** The machine of section 9 under arun or an unattended Claude Code
    session, never committing. The run does not sync with master and its result is merged by hand; from the
    launch to the merge the maintainer leaves the files of the file table as they are on master. The run is
    sized for about a day (decision 6); if master has to move in that time, the run is stopped first.
12. **Skill lines.** The stale bullets of `.github/skills/simple-main-volume/SKILL.md` (the per-particle loop,
    `nranges=0`, the benchmark's two arms) are rewritten by the preparing session before the launch, as proposed
    in `completed/pcg_worker_accumulation.md` ("Stop and port"), so that the run does not read a description of
    removed code. Recommended. Alternative: left stale; the run is told that the policy decides.
    Ruled and done on 2026-12-03 (the maintainer: "Yes, update them"): the two bullets are rewritten and one on
    the half accumulators and the statistics' order is added.
13. **The Mac read precedes a commit.** After the run: the unit suites and `rec3D_accum_bench` at ten threads
    on the M5 Ultra, base against result: bytes identical, and the new time at most 1.05 times (*guessed*) the
    base's as a geometric mean. A change that helps x86 and costs the Mac more than that is put to the
    maintainer with both numbers.

Defaults taken without a question: the run's name `acc_x86`; the trees' names; the scratch trees' layout; the
fixtures and the team list; the report's name.

## 4. Not in this plan

- Any change of rounding, of the order per element, of the deposit's form, of the raw artifact's format.
- The window's factors as tables or with fewer operations (it changes last bits), the plane-value step's
  transcendental calls, an accumulation on a device: measured in `acc_walk`, each needs its own ruling.
- The master's assembly (decision 8), the solver, the priors, FSC and the maps.
- `flex_coupled_op`'s solve, projection and E-step; `wave_projector`; `simple_frozen_accum.f90`.
- Gridding: GRID is built and timed on its benchmark, never edited, and nothing of it returns.
- Real data and the long entries (decision 7): `reconstruct3D` on any set, `flex_pca_blobs`, the `lib_*`
  suites but the one of section 6, `simulated_workflow`, `multistate_workflows`.
- The incremental location (gridding's `hrow + k * r2`) and a fused deposit: they change rounding (decision 2).
- mlx-fortran. The report lists what its toy must take from the walk's order.
- `simulated_workflow suite=6vxx` (it failed on the unmodified base on dell2) and `rec3D_solve`'s
  `dot_line_partial_rel_err` floor on Apple silicon: recorded where they occur, not judged, not fixed.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 the base, the hypotheses | measurement | the exit table; nothing edited |
| 1 the accumulators' pages: huge pages (H1), placement (H6) | identical | bytes; decision 3 per item; the off-state case |
| 2 the walk's bookkeeping (H3, H4, H5) | identical | bytes at every team; decision 3 per item |
| 3 one interleaved accumulator (H2) | identical | bytes; `rec3D_frac_update`'s files `cmp`; decision 9; the memory rule |
| 4 FLEX's accumulations by range | identical | word for word against the kept routines; FLEX's entries |
| 5 final measurements, documents, report | none | fast gate on the final tree; the report |

## 6. Acceptance

- **Bytes** (every code phase): `rec3D_accum_bench` reports 0 differing words in every row; the tester's
  word-for-word cases pass at teams 1, 2, 3 and 4; a scratch comparison of `B` and `D` between the phase's tree
  and NEW (the benchmark's fixtures at boxes 96 and 160, teams 1 and 8) shows 0 differing words; the files
  `rec3D_frac_update` writes are identical to NEW's (`cmp`) where NEW reproduces them. Never judged by a
  tolerance, never rerun until it passes.
- **Time**: decision 3 on decision 6's table; bounds frozen in Phase 0 with a checksum before any edit.
- **Memory**: section 2's rule, on the benchmark's peak resident size.
- **Production entries** (every code phase in Release, Debug once in Phase 5): the fast gate,
  `unit_reconstruction`, `unit_heterogeneity`, `rec3D_solve` with NEW's count of checks, `rec3D_frac_update`;
  after Phase 4 also `lib_heterogeneity suite=flex_coupled_operator_64`. A failure NEW shows in Phase 0 is
  recorded and left.
- **FLEX** (Phase 4): the accumulators of both routines word for word against the kept routines on the
  tester's fixtures at teams 1, 2, 3 and 4, with a planted control (one colour out of order must fail).
- **Reported, not gated**: the benchmark of NEW, PRE and GRID (`rec3D_accum_bench`, GRID's `rec_insert_bench`)
  on the reduced table once; every loser with its numbers. The maintainer's reads (decision 7) are listed with
  their commands.

## 7. Common rules and stop conditions

- No floor, bound or assertion is relaxed. No new parameter. A file outside the table needs a table row and a
  line in Progress before the edit, and only for a fix the phase cannot do without.
- Scratch variants (timers, counters, prototypes) are copies of the source tree with their patch
  kept beside them; they never enter the repository's diff.
- Timings: pinned, interleaved, the load recorded with every row. On a shared machine a row taken while a load
  that is not the run's own is above the threshold of section 9 is retaken after waiting up to 30 minutes.
- Every script sets `SIMPLE_PATH`, `PATH` and `SIMPLE_QSYS=local` to the build it means.
- Inside the walk's parallel regions: no allocation, no string, no module state, no timer.
- The run never commits, never pushes, never edits the maintainer's own checkout.

Stops: the decisions are not ruled; a premise of
section 1 does not hold at the base; a byte differs in a kept change and the cause is not found within the
phase; an edit is needed outside the file table for more than a fix; the machine stays loaded by others; the
machine cannot build one of the three trees.

Not stops: a hypothesis refuted, a candidate not kept, FLEX skipped under H7, an `madvise` arm the kernel does
not honour (H1 is then reported as untested and Phase 1 skipped), a base failure recorded in Phase 0.

No ruling may waive: byte identity of every kept change; the frozen bounds; Phase 0 before the first edit.

## 8. Phases

**Phase 0, the base, the hypotheses.** Re-check the machine against section 9 (the huge-page setting, the load,
who else uses it). Build NEW in Release and Debug, PRE and GRID in Release; the fast gate and the production
entries on NEW, their failures recorded. Re-check the ten facts of section 1 at the base. The reduced table on
NEW twice and the frozen bounds; NEW, PRE and GRID on the reduced table once (reported). H1 to H7 from scratch
trees, each with its bytes compared and its numbers at the production team.
Exit: the bounds frozen with their checksum; a table of H1 to H7 (measured gain, bytes identical or not, built
or not, in which order).

**Phase 1, the accumulators' pages** (H1 and decision 5; H6; one item at a time, each kept or restored by
decision 3).
Exit: per item bytes and decision 3; the off-state case (the advice refused or absent: same bytes, no message
per call); the benchmark's peak; the entries.

**Phase 2, the walk's bookkeeping** (H3, H4, H5; one item at a time, each kept or restored by decision 3).
The row interval along the first index so that a sample whose window is never read is not located; one inline
rounding per sample, equal to `nint` for every value a location takes (a tester case over the edge values and
a sweep), shared by the walk and the factors; the location written out.
Exit: per item its bytes and its table; the tester's new cases with a planted control each; the entries.

**Phase 3, one interleaved accumulator** (H2, decision 9).
Exit: bytes; the files of `rec3D_frac_update` identical to NEW's; the memory rule; decision 9's threshold on the
built code; a base artifact adds into the new build and the reverse; the entries.

**Phase 4, FLEX's accumulations by range** (H7, decision 10).
Exit: section 6's FLEX rule; the M-step's split on the box-64 fixture before and after from the scratch
timers; the entries.

**Phase 5, final measurements, documents, report.** The reduced table once on the final tree against NEW; the
Debug build and its entries; `doc/policies/3D/reconstruct3D_policy.md` and
`doc/implementation_notes/completed/pcg_backend_overview.md` in the present tense for what was kept, a dated
entry in `completed/pcg_decision_log.md` with the losers and their mechanisms, the FLEX guide's lines proposed
and not applied; the report `accumulation_x86_report.md` beside this note in the order of
`doc/how2s/how2write_agent_plans.md` section 8, with the commands of the maintainer's reads (decision 7) and of
the Mac read (decision 13) and a commit message. The four trees (NEW, PRE, GRID, final) are left built for the
maintainer's reads, their paths in the report.
Exit: the fast gate on the final tree; no job of the run left; `git status --porcelain` in the report.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/volume/simple_reconstructor.f90` | the walk, the working accumulators and their readers | 1, 2, 3, 5 (a fix) |
| `src/main/volume/simple_rec_lattice.f90` | the range deposits, the row intervals, the location | 2, 3 |
| `src/main/volume/simple_reconstructor_tester.f90` | word-for-word cases and planted controls | 1, 2, 3, 5 (a fix) |
| `src/main/volume/simple_rec_lattice_tester.f90` | the interval and location cases | 2, 3 |
| `src/main/interp/simple_kbinterpol.f90` | the factors take the walk's rounding, if needed | 2 |
| `src/main/interp/simple_kbinterpol_tester.f90` | the factors word for word before and after | 2 |
| `src/fileio/simple_syslib.f90` | the huge-page advice, or the owner the library list names, if needed | 1 |
| `src/main/flex/fit/simple_flex_pca_coupled_op.f90` | the two accumulations by range | 4 |
| `src/main/flex/fit/simple_flex_pca_coupled_op_tester.f90` | the kept routines as reference, the cases | 4 |
| `src/main/commanders/test/simple_commanders_test_highlevel_recbench.f90` | the benchmark, if a row needs a column | 2, 3 |
| `doc/policies/3D/reconstruct3D_policy.md` | what was kept, in the present tense | 5 |
| `doc/implementation_notes/completed/pcg_decision_log.md` | the dated entry | 5 |
| `doc/implementation_notes/completed/pcg_backend_overview.md` | the affected paragraph | 5 |
| `doc/implementation_notes/planned/accumulation_x86.md` | Progress | each |
| `doc/implementation_notes/planned/accumulation_x86_report.md` | the report | 5 |
| `doc/implementation_notes/README.md` | this plan's row | 5 |

## 9. Before the launch (the maintainer, on the machine)

The machine, read on 2026-12-03 by a session on it: `fwl-c142985`, a Dell Precision 7920 with two Xeon Platinum
8268 (2 x 24 cores, two hyperthreads each: CPUs 0-23 node 0, 24-47 node 1, 48-71 and 72-95 their siblings; NUMA
distance 21), 251 GB, AVX-512, kernel 4.18 (RHEL 8), glibc 2.28, transparent huge pages `enabled=always`,
`defrag=madvise`, 4 KiB pages, `numactl` and `taskset` present, `perf` absent (`perf_event_paranoid=2`),
gfortran 15.2.1 of `/opt/rh/gcc-toolset-15`, 207 GB free on `/home`, load average 1.7 to 3.8 with the
maintainer at work on it.

The run's `rulings.md` needs, as rulings R1 onwards in the form `- R<n>.` (the run's sessions search for that
form):

- R1, the machine: the cores the run may use (decision 6 assumes node 0's physical cores), the load above which
  a timing is retaken (2 recommended; the maintainer's own work counts), where the run's scratch lives.
- R2, the ruling on decisions 1 to 13 ("as recommended", or the numbers that differ).
- R3, the build recipe if more than `cmake -S <src> -B <tree> -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON
  -DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF` and `make -j` with gcc-toolset-15 first in `PATH`.

For arun: `PLAN=doc/implementation_notes/planned/accumulation_x86.md`, `ALLOW_TABLE="### File table"`,
`PHASES="0 1 2 3 4 5"`, `PATH_BASE=src/main/` (the table writes full paths), `COMPANION=".f90:_tester"`; the
spec of `acc_walk` is the model. GRID needs the history down to `2256adc8a` in the run's copy.

## Progress

(one entry per phase, written by the run)

### Phase 0, 2026-12-03: the frozen bounds (written before any scratch tree was timed)

The reduced table (decision 6) on NEW twice, two sweeps of `rec3D_accum_bench suite=uniform nptcls=500`, pinned
`numactl --physcpubind=0-7|0-15 --membind=0`, the foreign load (busy CPUs of `/proc/stat` less the bench's own
user and system time) at most 1.17 in every row. NEW is built from `git archive bf3de7ae8` (its `src/` equal to
this working tree's). Bound = (1 + max(0.03, 2 x spread)) x median of the two sweeps; memory bound (section 2) =
the larger peak resident size x (1 + max(0.02, its two-run spread)). File
`~/agent_runs/acc_x86/scratch/keep/phase0_bounds.tsv`, sha256
`56be46b7b33b6bee2274f122c39260ea9add728cedaf071be1117ca45e2020de`, rows from
`scratch/keep/phase0_new_twice.tsv`:

| box | pgrp | team | sweep 1 s | sweep 2 s | median s | spread | time bound s | peak RSS bound kB |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 240 | c1 | 8 | 0.91133 | 0.91148 | 0.91141 | 0.0002 | 0.93875 | 3696198 |
| 240 | c1 | 16 | 0.50846 | 0.51726 | 0.51286 | 0.0172 | 0.53046 | 3696059 |
| 240 | d2 | 8 | 3.04166 | 3.04927 | 3.04547 | 0.0025 | 3.13683 | 3696190 |
| 240 | d2 | 16 | 1.66946 | 1.68169 | 1.67557 | 0.0073 | 1.72584 | 3696324 |
| 256 | c1 | 8 | 1.03910 | 1.01978 | 1.02944 | 0.0188 | 1.06808 | 4460366 |
| 256 | c1 | 16 | 0.57189 | 0.56598 | 0.56893 | 0.0104 | 0.58600 | 4459619 |
| 256 | d2 | 8 | 3.46400 | 3.43950 | 3.45175 | 0.0071 | 3.55530 | 4460578 |
| 256 | d2 | 16 | 1.90168 | 1.91941 | 1.91054 | 0.0093 | 1.96786 | 4459509 |

### Phase 0, 2026-12-03: the base and the hypotheses (DONE)

Files changed: this note only (the status line, R1 to R3 in section 3, this Progress). Evidence under
`~/agent_runs/acc_x86/`: the journal `state/journal_phase_0.md`; logs `scratch/logs/`; every table, patch, edit
script and harness in `scratch/keep/phase0/` (`*.summary.txt`, `*.tsv`, `patches/`, `mk/`, `scripts/`,
`h7_out.log`, `h3_counts.log`, the byte hashes `*.sha256`, NEW with the dump patch `simple_test_exec_H0_dump`).

Machine (section 9 re-checked): as described there; THP `always`/`madvise`, glibc 2.28, `perf` absent, 206 GB free
at the start; the maintainer's desktop session the only other user. The foreign load (busy CPUs of `/proc/stat`
less the bench's own user and system time, `scratch/scripts/bench_run.py`) stayed at most 1.47 in every timed row,
so no row was retaken (R1); `/proc/loadavg` is beside every row but counts the run's own threads.

Builds (gcc-toolset-15, gfortran 15.2.1; CMake found `/usr/bin/python3.12` itself; `-O3 -march=native`), each
about 5 minutes at `-j 48`: NEW Release `scratch/keep/build_new` and Debug (deleted after its entries), PRE
`scratch/keep/build_pre`, GRID `scratch/keep/build_grid`, each from `git archive` into `scratch/keep/src_*`.

Facts 1 to 10 of section 1 hold at the base (re-read with `rg`; fact 6's master record is
`BENCH/REC_ASSEMBLE_BENCH.txt`). Added by reading NEW's objects (`objdump`): `walk_range` calls `plane_loc`, both
window tests, `apod_vecs_3d_fast` and the deposits out of line (other modules, no inlining across them), and each
located sample costs three `lroundf` calls in the walk and three more, with three `apod_fast` calls, in the factors.

Entries on NEW: fast gate 15/15 in Release and in Debug (Debug over its 60 s budget, a warning); `unit_reconstruction`,
`unit_heterogeneity` (177/177), `rec3D_frac_update` pass in both; `rec3D_solve` passes in Release (65 checks, 39
metric rows) and fails in Debug on one floor, `dot_line_partial_rel_err` 3.615e-9 against 2.2e-9 (the floor
section 4 names for Apple silicon), recorded and left. `rec3D_frac_update`'s project file holds the working
directory, so its files are compared in one directory (`scratch/entries/frac_cmp/rec3D_frac_update`): NEW twice
there gives identical `fixture_blob_known.simple` and `rec_fractional_update_validation.txt` (`cmp`; hashes in
`scratch/keep/frac_update_new/sha256_new.txt`).

NEW, PRE, GRID once on the reduced table (reported; batch arm, `rec_insert_bench`'s batch for GRID; seconds per
500 planes, median of seven rounds; peak resident size of the whole bench at box 256: NEW 4.37 GB, PRE 5.15 GB,
GRID 0.53 GB):

| box | pgrp | team | NEW | PRE batch | PRE plane | GRID batch | GRID plane |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 240 | c1 | 8 | 0.936 | 1.084 | 1.418 | 0.417 | 0.495 |
| 240 | c1 | 16 | 0.520 | 0.615 | 0.811 | 0.233 | 0.292 |
| 240 | d2 | 8 | 3.270 | 3.636 | 5.069 | 1.524 | 1.925 |
| 240 | d2 | 16 | 1.698 | 1.976 | 2.928 | 0.845 | 1.138 |
| 256 | c1 | 8 | 1.041 | 1.197 | 1.549 | 0.498 | 0.568 |
| 256 | c1 | 16 | 0.573 | 0.654 | 0.903 | 0.274 | 0.331 |
| 256 | d2 | 8 | 3.465 | 3.922 | 5.501 | 1.786 | 2.192 |
| 256 | d2 | 16 | 1.919 | 2.163 | 3.234 | 0.974 | 1.279 |

NEW's 240/d2/8 cell took 3.270 s here, 7 % above its frozen median and above its bound (3.137), with its seven
rounds within 0.2 % of each other: a slower state of the machine for one run, not round noise. Later phases
should expect such single-run excursions; the bounds stay as frozen.

Hypotheses, each a scratch tree (a copy of this working tree with NEW's bench dump patch, `patches/H0_dump.patch`,
as H0, plus the hypothesis's patch). Bytes: the bench with `RECBENCH_DUMP` at boxes 96 and 160, every fixture and
point group, teams 1 and 8 (60 cells, 120 hashes of the last round's `B`,`D` and of the one-thread reference),
compared with H0's hashes; and the bench's own differing words, 0 in every row of every tree. Time: H0 and the
candidates interleaved, three passes, the reduced table's four cells at team 8 (CPUs 0-7, memory on node 0); the
gain is 1 minus the geometric mean over the cells of the candidate's median over H0's
(`keep/phase0/hyps.summary.txt`).

- **H3, the dropped half** (counts, `h3_counts.log`, box 256 uniform c1): team 1 locates 25.72 M samples, drops
  12.70 M below the fold (49 %), deposits 13.01 M windows; team 8 locates 30.51 M (range margins: +19 %), 15.07 M
  below the fold, 1.89 M dropped by the range test, 13.55 M deposited (a window counted in each range it reaches),
  and `range_layout` locates another 2.86 M (9 % of the walk's); team 16: 34.82 M, 17.20 M, 3.55 M, 14.07 M, 2.86 M.
  d2 is four times each. The timed tree cuts a range's row segment to the samples whose `loc(1)` can keep the
  window above the fold (`row_k_interval` along the first index, `loc(1) >= -iwinsz - 0.5`), the whole segment when
  the row also holds samples by the wrapped mate (`nint(loc(1)) <= wlims(1) + iwinsz`, which `win_below_fold`
  keeps). After it the layout pass would locate about a fifth as many samples as the walk: a candidate of its own,
  not built (it needs a ruling, section 1).
- **H4, rounding**: the tree has no `lroundf` left in the walk or the factors (`objdump`), yet no gain: the library
  rounding costs nothing measurable on this machine.
- **H5, the location's form**: written out as `padf*(h*r1 + k*r2)` every hash differs. NEW's `plane_loc` (its
  inlined `matmul`) computes `padf * fma(0, r3, fma(k, r2, h*r1))`; the written-out sum contracts the other way.
  H5b hoists the rounded row term `hr = h*rot(1,:)` per row and takes `loc = padf*(hr + k*rot(2,:))` per sample,
  which is NEW's chain (the dropped `fma(0, r3, .)` can change only the sign of a zero, which no byte of `B` or `D`
  sees): identical, and the location is no longer a call.
- **H2, one interleaved accumulator**: an array of three reals (`re`, `im`, `d`) changes every hash: NEW rounds
  `w * bval` as a complex product and then adds it, the real triple fuses the add (H2a, recorded). As an array of a
  derived type `{complex b; real d}` (12 bytes) or with a pad (16 bytes), the deposits written as NEW's, it is
  identical. The 16-byte form raises the bench's peak by 6.1 %.
- **H1, huge pages**: the arms are honoured (`/proc/self/smaps`: with `MADV_HUGEPAGE` 99 % of the accumulators'
  mappings on huge pages, with `MADV_NOHUGEPAGE` the advised part on 4 KiB pages), but without advice the
  accumulators are already 99.5 % on huge pages under `always` here; denying them costs 4.8 %.
- **H6, placement** (NEW, three passes, `h6.summary.txt`): team 8 with its memory on node 1 instead of node 0 takes
  1.25 to 1.28 times as long; team 16 split eight and eight over the nodes (first touch) 1.06 to 1.11 times as long
  as on node 0. Above 3 %, so the scratch tree zeroes each range's layers by its own thread in the first chunk's
  walk (identical bytes; the bench there times `begin_accum` with the batch): team 8 on node 0 1.0092, team 16 split
  0.9909 (d2 0.90 and 0.96, c1 1.03 and 1.08; likely because the ranges, cut by load, share the zeroing unevenly
  and change with the chunk, not measured) (`h6tree.summary.txt`).
- **H7, FLEX** (`h7_out.log`): the box-64 operator check of `flex_coupled_operator_64` never calls the two routines
  and its gather check has six records, so the timers ran one M-step composed as `flex_pca_mstep`'s (`accumulate`
  and `accumulate_rhs` per half, the folds, `finalize` and `solve` per half at `maxits_rec` 2) on 400 records of
  the gather fixture's construction, a fresh operator per team, pinned to CPUs 0-15. ncomp 1: the two routines take
  1.132, 0.213 and 0.169 s at teams 1, 8 and 16, 34.9 % of the M-step at 8, 5.32 times faster at 8 than at 1; ncomp 3:
  1.534, 0.263, 0.202 s, 32.4 %, 5.83 times. Decision 10 needs under 4 times: not built.

Exit table (gain at team 8; decision 3's 3 % and decision 9's 10 %):

| Rank | Candidate | Bytes | Gain at team 8 | Built | Phase |
| --- | --- | --- | --- | --- | --- |
| 1 | H5b, the location written out, row term hoisted | identical | 6.85 % | yes, first | 2 |
| 2 | H3, the row interval along the first index | identical | 5.43 % | yes, second | 2 |
| 3 | H2, interleaved, 16 bytes | identical | 0.09 % | no (under 10 %, +6.1 % peak) | 3 skips |
| 4 | H1, `MADV_NOHUGEPAGE` / none / `MADV_HUGEPAGE` | identical | -4.80 / -0.13 / -0.91 % | no | 1 skips H1 |
| 5 | H4, inline rounding | identical | -0.74 % | no | 2 leaves it |
| 6 | H2, interleaved, 12 bytes | identical | -0.91 % | no | 3 skips |
| 7 | H6, zeroing in the walk's ranges | identical | -0.92 % (team 16 split: 0.91 %) | no | 1 skips H6 |
| - | H5 as written in section 1, H2a | differ | - | no | - |
| - | H7, FLEX by range | - | share 34.9 %, 5.32x at 8 | no (needs < 4x) | 4 skips |

Phase 2 takes H5b, then H3; Phases 1, 3 and 4 record their skip. For the maintainer (not built, needs a ruling):
the layout pass's own location (H3), and whether to advise huge pages anyway as insurance where they are not
granted at fault time (H1: the walk is 4.8 % slower without them; here they always were).

### Phase 1, 2026-12-03: the accumulators' pages (skipped)

Not built, by decision 4: Phase 0's scratch trees gave under 3 % at the production team for both items (exit
table above; `~/agent_runs/acc_x86/scratch/keep/phase0/hyps.summary.txt`, `h6tree.summary.txt`). H1: with
`MADV_HUGEPAGE` the walk was 0.91 % slower than H0, because under THP `always` the accumulators were already 99.5 %
on huge pages without advice (the off-state of decision 5 is today's code, unchanged). H6: zeroing each range's
layers by its own thread was 0.92 % slower at team 8 on node 0 and 0.91 % faster at team 16 split over the nodes.
Files changed: this note only. No build, test or timing was run in this phase (no code changed; the entries are
NEW's of Phase 0). Evidence: `~/agent_runs/acc_x86/state/journal_phase_1.md`.

### Phase 2, 2026-12-03: the walk's bookkeeping (DONE: one item kept, one restored, one not built)

Files changed: `src/main/volume/simple_reconstructor.f90`, `src/main/volume/simple_reconstructor_tester.f90`, this
note. `simple_rec_lattice.f90` and `simple_rec_lattice_tester.f90` carried item 2 and are restored to the base.
Evidence under `~/agent_runs/acc_x86/`: `state/journal_phase_2.md`; logs `scratch/logs/p2*`; the judged tables,
sweeps, byte hashes, scripts and item 1's binary in `scratch/keep/phase2/`. Builds come from a synced copy of this
working tree (`scratch/p2/src_work` -> `scratch/p2/build_work`; a build inside the repository writes CMake's caches
into `.deps/`), the byte dumps from a second copy carrying Phase 0's dump patch.

**Item 1, kept: the location written out, its row term hoisted (H5b).** `walk_range` forms `hr = h * rot(1,:)` once
per row and takes each sample's location from the private `row_sample_loc` (`padf * (hr + k * rot(2,:))`, the words
of `plane_loc`'s inlined `matmul`, whose zero third term can change only a zero's sign). The walk inlines it (no call
of `plane_loc` or `row_sample_loc` left in `walk_range`, `objdump`); the private binding `sample_loc` reaches it
through a thin wrapper for the tester (a private function inlined everywhere has no symbol a submodule can link,
and a bound one is not inlined under `-fPIC`). Tester case `test_row_sample_loc`: on every row of a box-256 disk,
for the d2 copies of 20 random rotations and 16 rounding-critical ones, the walk's location is `plane_loc`'s in every
sample; planted control, the h term one spacing off, differs (both asserted; `batch accumulation` 1211 -> 1213 checks).
- Bytes: the bench's differing words 0 in every row; the dumps at boxes 96 and 160 (every fixture and point group,
  teams 1 and 8, 120 hashes) identical to NEW's (Phase 0's `H0.sha256`).
- `rec3D_frac_update`: the project file also holds the fixture cache's path under `SIMPLE_PATH` (resolved, so a
  symlink does not hide it), so Phase 0's comparison matched only a tree at NEW's path. Every tree now runs with
  `SIMPLE_PATH` a fixed real directory whose `bin` and `scripts` link to the tree (`scratch/scripts/frac_cmp.sh`):
  NEW twice there gives identical files, and item 1's `fixture_blob_known.simple` and
  `rec_fractional_update_validation.txt` are identical to NEW's (`cmp`).
- Decision 3 against NEW (three interleaved passes, `keep/phase2/p2_item1.judge.txt`, foreign load under 2 in every
  row, no retake): team 8 geometric mean 0.9242 (7.58 % faster), team 16 0.9163 (8.37 %); every cell inside its
  frozen bound, peak resident size inside its bound. Kept.

| box | pgrp | team | NEW s | item 1 s | ratio | bound s |
| --- | --- | --- | --- | --- | --- | --- |
| 240 | c1 | 8 | 0.91270 | 0.85111 | 0.9325 | 0.93875 |
| 240 | c1 | 16 | 0.51188 | 0.46898 | 0.9162 | 0.53046 |
| 240 | d2 | 8 | 3.03241 | 2.77838 | 0.9162 | 3.13683 |
| 240 | d2 | 16 | 1.67275 | 1.53679 | 0.9187 | 1.72584 |
| 256 | c1 | 8 | 1.02931 | 0.96600 | 0.9385 | 1.06808 |
| 256 | c1 | 16 | 0.57026 | 0.52321 | 0.9175 | 0.58600 |
| 256 | d2 | 8 | 3.42968 | 3.12113 | 0.9100 | 3.55530 |
| 256 | d2 | 16 | 1.89792 | 1.73222 | 0.9127 | 1.96786 |

**Item 2, restored: the row interval along the first index (H3).** Built as `fold_k_interval` in `rec_lattice`
(`row_k_interval` along the first index, `loc(1) >= -iwinsz - 0.5`, the whole row when the row also reaches the
wrapped Nyquist mate) with the walk's row segment cut to it, and a lattice tester case (every kept sample inside the
interval at boxes 24 and 64, random and in-plane rotations, some dropped samples left out; planted control: the
interval one sample shorter at each end misses kept samples). Bytes identical to NEW's (120 hashes), the entries and
`rec3D_frac_update`'s files as item 1's. Decision 3 against item 1 (`keep/phase2/p2_item2.judge.txt`): team 8
0.9933 (0.67 %), team 16 0.9991 (0.09 %), cells inside their bounds: under 3 %, restored. Mechanism: with the
location inlined and its row term hoisted, locating and rounding a sample that `win_below_fold` then drops is cheap;
the 5.43 % Phase 0 measured on NEW came mostly from `plane_loc` calls avoided, which item 1 already removes. The
edits are kept as `scratch/keep/phase2/item2.py`.

**H4, not built** (Phase 0: 0.74 % slower, no `lroundf` left yet no gain): recorded, nothing built.

Exit: per item its bytes and table (above); the tester's new case with its planted control for the kept item (and
for the restored one, run and passed before the restore); the entries on the phase's final tree, whose
`simple_test_exec` is byte-identical to item 1's: fast gate 15/15 (`scratch/logs/p2_final_fastgate.log`),
`unit_reconstruction` (`rec lattice` 25 checks, `batch accumulation` 1213), `unit_heterogeneity`, `rec3D_solve` with
NEW's 65 checks, `rec3D_frac_update` with NEW's files, all passed (`scratch/entries/p2i1_rel`,
`scratch/entries/frac_item1`).

### Phase 3, 2026-12-03: one interleaved accumulator (skipped)

Not built, by decision 9: Phase 0's scratch tree, identical in bytes as an array of `{complex b; real d}` with NEW's
deposit statements, gave 0.09 % at team 8 in the 16-byte form (with 6.1 % more peak memory) and -0.91 % in the
12-byte form (`~/agent_runs/acc_x86/scratch/keep/phase0/hyps.summary.txt`), far under 10 %: the two streams of `B`
and `D` are not what the walk waits on here. Files changed: this note only; no build, test or timing in this phase.
Evidence: `~/agent_runs/acc_x86/state/journal_phase_3.md`.

### Phase 4, 2026-12-03: FLEX's accumulations by range (skipped)

Not built, by decision 10: on Phase 0's box-64 harness (`~/agent_runs/acc_x86/scratch/keep/phase0/h7_out.log`) the
two routines take 34.9 % of an M-step at eight threads (ncomp 1; 32.4 % at ncomp 3), above 15 %, but they already run
5.32 times faster at eight threads than at one (5.83 times at ncomp 3), not under 4 times: the colour scheme scales
well enough at the production team, and the gain left is beyond eight threads (8 -> 16: 1.26 times). FLEX's code is
unchanged, so `lib_heterogeneity suite=flex_coupled_operator_64` is not rerun (it passed in Phase 0's scratch tree,
9 checks). Files changed: this note only. Evidence: `~/agent_runs/acc_x86/state/journal_phase_4.md`.

### Phase 5, 2026-12-03: a fix before the edit (recorded first, section 7)

The Debug build of the final tree fails `unit_reconstruction`: the walk's location differs from `plane_loc` in
2,458,908 of 4,937,568 samples of `test_row_sample_loc`, and the walk differs from `accumulate_fullrow` word for
word. At `-O0` `plane_loc` calls libgfortran's `matmul` (`objdump`), whose evaluation is not Phase 2's written-out
`padf * (hr + k * rot(2,:))`; Phase 2's identity held only for the Release build's contraction, against section 2
(bytes identical, whatever the build). Fix, in `simple_reconstructor.f90` and its tester (rows extended to Phase 5):
`row_sample_loc` evaluates `plane_loc`'s own flat-section expression, `padf * matmul([h, k, 0], rot)`, inlined in the
walk; the hoisted row term goes. The fixed change is re-judged in full: bytes in Release (dump hashes against NEW's),
the tester in Release and Debug, the entries, and decision 3 against NEW on the reduced table (three passes).

### Phase 5, 2026-12-03: final measurements, documents, report (DONE)

Files changed: `src/main/volume/simple_reconstructor.f90` and its tester (the fix above),
`doc/policies/3D/reconstruct3D_policy.md`, `doc/implementation_notes/completed/pcg_backend_overview.md`,
`doc/implementation_notes/completed/pcg_decision_log.md`, `doc/implementation_notes/README.md`, this note,
`accumulation_x86_report.md`. Evidence under `~/agent_runs/acc_x86/`: `state/journal_phase_5.md`, logs
`scratch/logs/p5_*`, `scratch/keep/phase5/` (the judged table and the sweep).

- The fix (recorded above before the edit): `row_sample_loc` is `padf * matmul([h, k, 0], rot)`, inlined in the walk
  (no location call left, `objdump`); the tester's control is now the rotation's first row one spacing off. Release
  and Debug `unit_reconstruction` pass (`batch accumulation` 1213 checks, 0 failures in both).
- Final tree `scratch/keep/build_final` (Release, source `scratch/keep/src_final`, a copy of this working tree) and
  `scratch/build_final_debug` (Debug, deleted after its entries): fast gate 15/15 in both
  (`scratch/logs/p5_rel_fastgate.log`, `p5_dbg_fastgate.log`); `unit_heterogeneity` both; `rec3D_solve` Release 65
  checks, Debug failing NEW Debug's own floor with every metric identical to NEW Debug's (Phase 0); `rec3D_frac_update`
  passes in both, its Release files `cmp`-identical to NEW's (`scratch/entries/frac_final`).
- Bytes: the bench's differing words 0 in every row; 120 dump hashes at boxes 96 and 160 identical to NEW's
  (`scratch/bytes/P5final.sha256`).
- The reduced table on the final tree against NEW, three interleaved passes (decision 3 re-applied to the fixed
  change; `keep/phase5/p5_final.judge.txt`): team 8 geometric mean 0.9320 (6.80 % faster), team 16 0.9464 (5.36 %),
  every cell inside its frozen bound, peak resident size inside its bound, no retake. Kept. The table is in the
  report, section 5.
- Documents: the policy's "Scatter reproducibility" paragraph names the location's form; the overview's cost
  paragraph and a dated decision-log entry carry the kept change and the losers with their mechanisms; the README
  row is the run's; the FLEX guide's line and a `simple-main-volume` line are proposed in the report, not applied.
- Exit: the fast gate on the final tree passed; no job of the run is left; `git status --porcelain` is in the report.
