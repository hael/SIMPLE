# The PCG worker's accumulation: less memory, one order, sums that do not depend on the team

Status, 2026-12-03: delivered and closed. Phases 0 to 4 were built on dell2 (run `acc_walk`) at `39369941b`; the
run was stopped in Phase 4 on the maintainer's request, before the remeasure of its full timing table and before
Phase 5, because master had moved to PCG-only reconstruction (`f2d47c6ac`). The code was ported onto that master
(Progress, "Stop and port") and the documents of Phase 5 were written at the port and at the close (Progress,
"Closed"); the report is `pcg_worker_accumulation_report.md` beside this note. Not delivered here: the Dell read of
decision 13 and the remeasure of the full table, which are Phase 0 and Phase 5 of
`planned/accumulation_x86.md`. Decisions 1 to 15 ruled by the maintainer ("As recommended"); rulings R8 to R10
during the run.
Base: `eef2daff1` (every premise below was read there; the launch copies the checkout and Phase 0 records the
base it got). Run base (ruling R3, applied in Phase 0): `39369941b`, the copy's HEAD, with no launch differences;
it holds `PCG_RAW_ACCUM_VERSION` 4 and no `PCG_START_STAGE`, and the premises of section 1 were re-checked there.
Supersedes: `rejected/shared_lattice_accumulation.md` (ruled 2026-12-01, never launched). Its Phase 4 is this
plan's Phase 3. Its Phase 2 (gridding's fallback rule) is closed: the maintainer's goal is to remove
`rec_backend=gridding`. Its Phases 1 and 3 (a partition module shared with gridding; flex's M-step accumulations
by range) are closed here and belong to the plan that moves flex off the gridding container, not yet written.
Depends on: the PCG batch walk, `d1354c82f` (validated: yes, dell2 and the M5 Ultra); the assembly and walk
changes of 2026-12-01, `f903ce7e2`, `3023cac9d`, `eef2daff1` (validated: by the maintainer's PorF runs and the
fast gate on the Mac; by no agent run).
Queue: the gridding reconstructor is slated for removal and flex for re-hosting, so this plan edits neither. The
maintainer edited the three PCG files of the file table on 2026-12-01 (decision 10). mlx-fortran's catch-up plan
mirrors `accumulate_batch` as of `5cab4f524` (decision 15).

Terms. An *accumulation* adds each sample of a particle's Fourier plane to a 3D lattice through a window of
3 x 3 x 3 lattice points (the Kaiser-Bessel window), once per symmetry copy: the *deposit*. The PCG reconstructor
accumulates two lattices at twice the box (the padded lattice): the complex `B` and the real `D`. A *worker* is
the process that accumulates one part of the particles and writes `B` and `D` as a *raw artifact*; the *master*
adds the artifacts and solves. A *team* is the threads of a parallel region; a *meeting* is a point where the
team waits for its slowest thread. The *walk* (`accumulate_walk`) gives each thread a contiguous *range* of
lattice layers for a *chunk* of the batch (the particles whose prepared values fit in 256 MB) and the thread adds
only the window taps inside its range. The *plane-value step* (`prepare_fused_planes`) multiplies each sample by
its CTF, shift phase and noise weight before the walk. The *fold* reads the accumulators before the inverse
transform. A *reference* is the routine whose bytes a faster routine must reproduce word for word. A *device* is
a GPU; the Mac's computes in single precision only.

## 1. Why

On PorF (18,751 particles, box 240, 10 parts x 8 threads on one Dell node) the maintainer's bench records of
2026-12-01 give the PCG worker 16.3 s of accumulation per part against gridding's 6.0 s, and a peak of 2.5 GB
against 0.95 GB (`completed/pcg_decision_log.md`, the two entries of that day). solve3D now runs PCG in every
particle stage, so this is paid in every stage. On the Mac the two kernels are level: `test=pcg_accum_bench`
1.55 s against `test=rec_insert_bench` 1.51 s (uniform, box 240, 500 planes, c1, eight threads; d2: 5.90 s
against 5.92 s; foreign load 3 to 11, so rough), and the PCG figure includes the plane-value step, which
gridding's does not. The difference on the Dell is therefore not the deposit's arithmetic.

What the code shows (read at the base):

1. The worker's bench record counts the plane-value step as `rec3D accumulation`; gridding's equivalent
   (`gen_rec_plane`) is counted as `rec3D particle preparation`. The two lines are not like for like.
2. Gridding deposits into the native half lattice (`box_crop`, h >= 0: about 0.09 GB at box 240). PCG deposits
   into the padded lattice allocated over both signs of h (481 x 480 x 480 elements of 12 bytes: 1.33 GB at box
   240). Every reader takes rows h = 0 to the last but one and one *mate row* (the wrapped Nyquist row, stored
   at the lowest h): the fold, `pack_raw_slice`, `add_raw_slice`, and the three passes over `D` in `end_accum`.
   The rows in between are zeroed, written by a few windows near h = 0, and never read.
3. The walk reads a chunk's prepared values as `wc(h,k,ib)` and `ac(h,k,ib)` with `k` innermost: two arrays, each
   read at a stride of the plane's h extent (241 elements at box 240).
4. The plane-value step runs as a work-sharing loop inside each plane, so the team meets once per plane.
5. The walk makes three passes per particle and symmetry copy (windows of even slabs, of odd slabs kept in
   per-thread buffers, wrapping windows) only to replay the order of the loop it replaced
   (`accumulate_rhs_density`, 74 lines, reached only with `nranges=0` by the tester and the benchmark).
6. `end_accum` forms three sets of shell sums of `D` (the data scale, the prior, the density floor) from
   per-thread partial sums, so their last bits depend on the team.
7. The deposit is single precision in every operation. Double precision appears in the solver's scalars (formed
   on the host from the dot products) and in sums: `dot_real_volume` (single-precision line sums added in
   double) and the shell sums of item 6.

Hypotheses, each with the measurement that tests it (none is a floor):

- H1. A measurable share of PCG's `rec3D accumulation` is the plane-value step. Test: Phase 0's timers.
- H2. With several workers on one machine the PCG walk slows down more than the gridding insertion, because its
  lattices are fifteen times larger. Test: Phase 0's runs of both benchmarks alone and beside one and two copies.
- H3. Reading a chunk in memory order and preparing it without a meeting per plane is faster. Test: Phase 1.
- H4. Accumulators over h >= 0 halve the allocation and lower the worker's peak. Test: Phase 2's count and
  peak resident size.
- H5. One order of its own makes the walk a few percent faster and lets the old loop and its helpers go.
  Test: Phase 3 against the base build.
- H6. More ranges than threads pay when workers share a machine. Test: Phase 3's layout protocol.

## 2. Contract

1. Phases 1 and 2 change no byte of any output: raw artifacts, maps and FSC files are the base's (`cmp`). In
   Phase 2 the accumulators change shape; every element a reader takes holds the base's bytes.
2. Phase 3 changes the rounding of `B` and `D` and nothing else: the set of deposited windows, their weights
   and their values are the base's; only the order in which an element receives them changes. After it the
   bytes do not depend on the team, the range count or the chunk size.
3. Phase 4 changes the last bits of the three shell statistics of `end_accum`; after it they are the same at
   every team.
4. The deposit stays single precision in every operation; transcendental functions stay in the plane-value
   step. No double-precision operation is added per lattice element or per sample.
5. The raw artifact's format is unchanged (version 4). An artifact of the base adds into the new build.
6. No gridding, flex or wave source is edited, except the slab checks of the gridding tester in Phase 3. The
   lattice routines flex and the wave operators call keep their bytes.
7. There is no switch and no fallback: the walk is the only production route before and after. No parameter,
   no command-line key. `accumulate_batch` loses its optional `nranges` in Phase 3.

## 3. Decisions and rulings

Proposed 2026-12-02, each with a recommendation and an alternative, and ruled the same day by the maintainer:
"As recommended". Every decision stands as recommended. Numbers marked *guessed* stay guesses: the run
reports what they did and does not tune them. "Carried" marks a decision the maintainer ruled on 2026-12-01 for
the superseded plan, restated here for this scope.

1. **Scope.** Four deliverables in this order: the chunk in reading order and the bench record (Phase 1),
   accumulators over h >= 0 (Phase 2), one order for the walk with the old loop's removal and the range-count
   protocol (Phase 3), the shell statistics in one order (Phase 4). Recommended as written. Alternative: stop
   after Phase 2; then no byte of any output changes in this run and the device contract waits.
2. **The chunk in reading order (Phase 1).** The plane-value step writes one record per sample (real part,
   imaginary part, `|T|^2` weight), stored so that the walk's inner loop reads consecutive memory. Each thread
   prepares whole planes of the chunk: one work-sharing loop over the chunk's planes, no meeting per plane. The
   values are the base's word for word (each is formed by the same expression from the same operands).
3. **The bench record (Phase 1).** The worker times the plane-value step apart from the layout and the
   deposit and books it under `rec3D particle preparation`, as gridding books its plane preparation;
   `rec3D accumulation` is then the layout and the deposit for both backends. No timer call inside a parallel
   region. `doc/policies/3D/refine3D_policy.md` says so in the paragraph that describes the record.
4. **Accumulators over h >= 0 (Phase 2).** `b_work` and `acc_work` keep the rows a reader takes (h = 0 to the
   last but one, and the mate row) and the few rows a deposit needs as write-only margin. Which windows reach
   the mate row (those wrapping past the highest h and those starting at or below the lowest) and which taps
   are dropped is decided by a table made once per lattice, not by a test per tap. Worker and master both
   (`begin_reduction`). The routines flex and the wave operators use (`scatter_plane`, `scatter_cube`,
   `fold_lattice_accum`, the pair scatters) are not changed; the reconstructor gets its own fold of a half
   accumulator beside them if it needs one. Applied in Phase 2, the two points the run could revise: the half
   accumulator's first index runs from -(w - 1) to N + 1 (two margin rows below h = 0 that windows across h = 0
   write, rows 0 to N - 1, the mate at N, one sink row for the dropped taps), and the table (`hrow`, made by
   `new_lattice` over the wrap table's domain) sends a tap's h to its row; windows that neither wrap nor start at
   the lowest h index h directly, the others go through the table. It needs its own fold: `fold_half_accum`,
   beside `fold_lattice_accum` in the lattice module.
5. **One order for the walk (Phase 3; carried, decision 8).** An element receives its additions in this order:
   particles in the batch's order; per particle the symmetry copies in order; per copy the rows ascending in
   `h`, the samples ascending in `k`; a wrapping window in its place in that sweep. One sweep per copy, no
   per-thread buffers, taps inside the thread's range only. `accumulate_rhs_density`, the `nranges=0` branch,
   the benchmark's `plane` arm and the lattice's slab helpers (`slab_count`, `slab_planes`, `slab_k_range`)
   are deleted after the compiler probe of skill `simple-dead-code` shows no other user. The tester's complete
   accumulation (`accumulate_fullrow`), put into the same order, becomes the reference. The policy records the
   order and the deposit's form (the weight `wx*(wy*wz)` per tap, then one multiply and one add per
   accumulator) as what a device must reproduce; the report states, from the object code on dell2, whether
   the compiler fuses the multiply and the add.
6. **The range count by protocol (Phase 3).** After decision 5 the bytes do not depend on the range count, so
   it is a layout choice. Candidates: 1 (today), 2, 4 and 8 ranges per thread (*guessed*), contiguous blocks
   per thread. Measured in patched scratch trees with `pcg_accum_bench`: boxes 96, 160 and 256, c1 and d2, the
   five fixtures, teams 4, 8 and 16, six alternating passes, and at box 256 as decision 9's process of four
   threads with its two neighbours running. Adopted: the candidate with the lowest geometric mean that meets
   the no-loss bound (decision 8 (a)) against one range per thread in every cell and is at least 3 %
   (*guessed*) below it as a geometric mean; else one range per thread stays. Ruling R10 (applied in Phase 3):
   the protocol ends after its second pass; if no candidate meets the rule on the two passes, one range per
   thread stays and passes 3 to 6 and the neighbour condition are not taken; a candidate that meets it on two
   passes is not adopted on them, and the remaining passes and the neighbour condition are then taken as written.
   Verdict (Phase 3, on two passes by ruling R10): one range per thread stays; 2, 4 and 8 ranges per thread took
   1.047, 1.169 and 1.426 times its time as geometric means over the 90 cells and none met the rule.
7. **The shell statistics in one order (Phase 4).** The three sets of shell sums of `end_accum` are formed in
   double as today, each lattice layer (third index) summed by one thread in memory order and the layers added
   in ascending order, so the result is the same at every team. They stay on the host: `D` is accumulated
   there. Recommended. Alternative: leave them, and mlx-fortran keeps its declared difference (its catch-up
   plan's decision 5).
8. **Acceptance (carried, decision 9, restated).** (a) No loss: in every benchmark cell the new time is at
   most (1 + max(0.03, 2 x spread)) times the base's, the spread being the base's between two sweeps, frozen
   in Phase 0 (0.03 *guessed*); a cell within 5 % of its bound is judged on the median of three invocations.
   Ruling R8 (applied in Phase 1): in Phases 1, 2 and 3 rule (a) is judged on a reduced table, `pcg_accum_bench`
   at box 256, c1 and d2, the uniform fixture, teams 8 and 16, three alternating passes, the base build against the
   new build interleaved, each cell against the bound Phase 0 froze for it; the full table of Phase 0 is taken once,
   after Phase 4's code is in and before Phase 5, and judged as worded here. A loss in a cell the reduced table
   does not time can go unseen until then. Ruling R9 (applied in Phase 1) replaces R8's stop on a failing cell: a
   cell of the full table that misses its bound is retaken once in a process of its own, and if it still misses it
   is reported with its numbers (base and new medians, the bound, the load) in Progress and in the report's first
   section, and the run goes on to Phase 5; the same holds for a cell of the reduced table in Phases 1 to 3 that
   misses only by a level that does not reproduce in a process of its own. The byte, memory and precision rules
   (b) to (g) stay stops.
   (b) Bytes, Phases 1 and 2: 0 differing words in every benchmark row and tester case; the raw artifacts and
   every output of the identity cases identical to the base's (`cmp`). (c) Memory, Phase 2: the two
   accumulators hold at most (N + 2 w) / (2 N + 1) of the base's elements, N the padded lattice's largest h
   and w the window's width (*derived*: 0.51 at box 240); the worker's peak resident size is reported, not
   gated. (d) Phase 3, bytes: the walk's accumulators are identical at teams 1, 2, 4, 8, 12 and 16, at every
   range count from one range to one layer per range, and at chunks of 1, 3 and all particles. (e) Phase 3,
   rounding, by `doc/policies/precision_validation_policy.md` section 2: an oracle that accumulates in double
   from the same planes; per fixture the largest error of `B` and of `D` relative to the largest magnitude is
   at most 2 times (*guessed*) the base order's, both frozen in Phase 0 before the new order exists.
   (f) Phases 3 and 4, production: `test=pcg_recon` passes every stage with the base's count of checks
   (counted in Phase 0) and `test=pcg_frac_update` passes; for `reconstruct3D rec_backend=pcg` on the three
   sets the resolution at FSC 0.143 and 0.5 is the base's to the printed digits and the FSC between the
   base's and the new merged map is at least 0.9999 (*guessed*) in every shell up to the FSC 0.143 shell; the
   outputs that differ in bytes are listed. (g) Phase 4: the data scale, the prior and the preconditioner are
   identical word for word at teams 1, 2, 4, 8, 12 and 16; each statistic differs from the base's at one
   thread by at most the base's own largest difference between two teams (*measured* in Phase 0; if the base
   shows none, one unit in the last place).
9. **Measurements (Phase 0).** `pcg_accum_bench`, and `rec_insert_bench` for context only (boxes 96, 160,
   256; c1, c4, d2; 500 planes; teams of 1, 2 and 4 on the P cores, 8 on the E cores, 12 and 16 mixed, pinned
   with `taskset`, two sweeps). Beside them, from scratch trees: the walk's time split into the plane-value
   step, the layout and the deposit (H1); both benchmarks at box 256, c1 and d2, as a process of four threads
   on cores 4 to 7, timed alone, with one copy of itself running on cores 8 to 11, and with a second copy on
   cores 0 to 3 as well (H2: each benchmark's time with neighbours over its time alone); the peak resident
   size of a worker on each set; the master's assembly record on each set. dell2 has sixteen cores of three
   kinds and is not the cluster node: H2's verdict is a lead, not a finding.
10. **Where, and the files during the run.** dell2 under arun, run name `acc_walk`, reading the kept inputs
    of `pcg_slabs` (`~/agent_runs/pcg_slabs/scratch/keep`, `/data2`; read only). The Dell is not used. The
    load is recorded with every timing; a timing taken while a load that is not the run's own is above 2 is
    retaken after waiting up to 30 minutes; a machine that stays loaded is a stop. The run does not sync with
    master and its result is merged by hand. Recommended: from the launch to the merge the maintainer leaves
    the three PCG files of the file table as they are on master. Alternative: no such pause, and the merge
    takes what it finds. Rulings R1 and R2 (applied in Phase 0): dell2 only; a timing taken while a load that is
    not the run's own is above 2 is retaken after waiting up to 30 minutes, and a machine that stays loaded is a
    stop; decision 9's neighbour copies are the run's own load. `~/agent_runs/pcg_slabs`, `~/agent_runs/rec_slabs`,
    the earlier runs' directories and `/data2` are read only; the run works on copies under its scratch.
11. **Data (carried, decision 12).** Streptavidin (d2, box 128, 6,821 particles), beta-galactosidase (d2, box
    256, 2,756 particles) and the simulated 6VXX set (c3, box 192), as in `pcg_slabs`, with `SIMPLE_SEED=1`.
12. **A Mac read precedes any commit (carried, decision 13).** The unit suites, `pcg_accum_bench` at 1, 2, 4,
    10 and 20 threads at boxes 160 and 256 in c1 and d2, two sweeps with a load sampler, and `reconstruct3D
    rec_backend=pcg` on the simulated set, base against new, read from the bench records. Kept if the bytes
    rules (b), (d) and (g) hold there and the new time is at most 1.05 times (*guessed*) the base's as a
    geometric mean at ten threads. No gain floor.
13. **The Dell read closes the plan.** After the Mac read the maintainer repeats the PorF run of 2026-12-01
    (`reconstruct3D rec_backend=pcg`, 10 parts x 8 threads, bench on) on the Dell node with the new build and
    the base; the report gives the commands and the lines to read (per part: particle preparation,
    accumulation, partial write, peak memory). The note stays in `planned/` until those numbers are in
    Progress. Alternative: close on the Mac read, and say that the gain on the target is unmeasured.
14. **Measured here, built elsewhere.** Three changes are not built by this run; Phase 0 gives each its
    number and the report says whether it is worth a plan: fewer transcendental calls in the plane-value step
    (one per sample instead of four, by tables; it changes last bits and its form should be the one a device
    uses); `B` and `D` interleaved in one accumulator; an accumulation on a device.
15. **mlx-fortran follows.** Its catch-up plan (`mlxf_toy_catchup.md`, pinned at SIMPLE `5cab4f524`,
    decision 20) mirrors `accumulate_batch` with the old loop and the walk's present order. That phase is
    taken after this plan's Phase 3 has landed, against the new order. The run edits nothing there; the report
    lists what the toy must take.

Defaults taken without a question: the run's name; the record's layout and the table's form (the run may
choose otherwise and says so); six passes; the fixtures; the team list.

## 4. Not in this plan

- The gridding reconstructor, its insertion, its fallback rule and its benchmark's code; `volassemble`; the
  frozen accumulators. Removing `rec_backend=gridding` is a programme of its own.
- flex (`insert_planes_multi`, `flex_pcg_t%accumulate`, `%accumulate_rhs`) and the wave operators.
- The plane-value step's arithmetic, an interleaved accumulator, a device route (decision 14).
- The PCG solve, the kernel, the priors, the raw artifact's format, the trailing chains, the master's order of
  work. The master's record is measured and reported only.
- A module shared with gridding for the partition arithmetic.
- Skills: the report proposes lines, the run applies none. mlx-fortran: nothing is edited there.
- Out of bounds: every file not in the file table; `~/agent_runs/pcg_slabs`, `~/agent_runs/rec_slabs`, `/data2`.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | builds, fast gate, every identity case twice on the base |
| 1 | identical | 8 (a) on ruling R8's reduced table, 8 (b); `unit_reconstruction` |
| 2 | identical (the accumulators' shape changes) | 8 (a) on R8's reduced table, 8 (b), 8 (c); `unit_reconstruction`, `lib_reconstruction`, `unit_heterogeneity` |
| 3 | rounding changes (PCG `B`, `D`) | 8 (a) on R8's reduced table, 8 (d), 8 (e), 8 (f); decision 6's rule; `simulated_workflow suite=6vxx` |
| 4 | rounding changes (three shell statistics) | 8 (f), 8 (g); then 8 (a) on Phase 0's full table (ruling R8) |
| 5 | documents | fast gate on the final tree |

## 6. Acceptance

Every number is in decision 8, tagged. Frozen in Phase 0, with a checksum in Progress, before any edit: the
no-loss bounds per benchmark cell, the base order's oracle errors of 8 (e), and the base's largest difference of
each shell statistic between two teams of 8 (g). Identity cases, each run twice on the base first:
`reconstruct3D rec_backend=pcg` on the three sets at 1 and 16 threads, raw artifacts kept; the distributed
route on 6VXX (`nparts=2`); one `refine3D refine=prob` iteration with extra poses on streptavidin with
`rec_backend=pcg`; `flex_pca_blobs` at one thread (flex shares the lattice module). An output the base does not
reproduce is excluded in Phase 0 and never later. Never rerun until it passes: in Phases 1 and 2 a difference is
a defect of the new code, and a change that cannot be made identical is restored and recorded.

Reported, not gated: the stage times from the bench records (`rec3D particle preparation`, `rec3D
accumulation`, `rec3D accumulator set-up`, `rec3D partial write`, the assembly's record), new over base, three
runs each way, interleaved; the worker's peak resident size; H2's table; the lines removed. No map is judged by
eye here.

## 7. Common rules and stop conditions

- No new parameter. No floor, tolerance or assertion relaxed. A file gets its row in the file table before it
  is edited. Timings are pinned with `taskset` and carry the load. Scratch stays under the run's directory;
  an experimental variant (timers, another range count) is a patched copy of a source tree, never the diff.
- Parallel regions follow skill `simple-modern-fortran` (OpenMP): no allocation, string or module state inside,
  work arrays sized by the team read just before the region, errors raised after it; each new or changed
  region gets a tester case that forces a team and compares with the serial result, and is stressed by hand
  at sixteen threads, twenty repeats, bit for bit.
- `reconstructor_pcg` has no module state and keeps none: the master solves both halves at once.
- Stop: a bound or floor that would have to move; a file outside the table; a base that fails its own identity
  case twice; a fixed decision the code contradicts; the machine loaded beyond ruling for 30 minutes; a rule
  of 8 (d) to 8 (g) that fails (the phase's edits stay in the tree for the ruling).
- A rule that builds nothing (decision 6 keeping one range per thread) is recorded in Progress, not a stop.
  Ruling R5 (applied in Phase 0, to H2): a hypothesis that Phase 0 refutes is recorded the same way.
- If a byte check fails because the base routine is wrong, the run reports it and stops that phase for a
  ruling, as ruling R8 of `pcg_slabs` was made.
- No ruling may waive: the word-for-word checks of Phases 1 and 2; rules 8 (d) and 8 (g); the fast gate; the
  Mac read.

## 8. Phases

- **Phase 0, the base.** Release and Debug builds, fast gate, the machine. The unit suites. Every identity
  case of section 6 twice. The benchmark tables and the frozen bounds. Decision 9's measurements. The oracle
  errors of 8 (e) on the base order and the team differences of 8 (g).
  Exit: bounds, oracle errors and team differences frozen with checksums; the exclusions listed; H1 and H2
  each with its table and a one-line verdict.
- **Phase 1, the chunk in reading order and the bench record.** Decisions 2 and 3. Exit: 8 (a) and 8 (b);
  `unit_reconstruction` passes in Release and Debug; a tester case compares the prepared records with the
  base routine's values word for word at teams 1 and 4, with a planted control; the bench record of a worker
  shows the plane-value step under particle preparation.
- **Phase 2, accumulators over h >= 0.** Decision 4. Exit: 8 (a), 8 (b), 8 (c); the raw artifacts of the
  identity cases identical to the base's; a base artifact adds into the new build with identical sums;
  `lib_reconstruction` and `unit_heterogeneity` pass; `flex_pca_blobs` identical to the base at one thread;
  the worker's peak resident size on each set beside the base's.
- **Phase 3, one order for the walk.** Decisions 5 and 6. Exit: 8 (a), 8 (d), 8 (e), 8 (f); three planted
  controls shown to fail their case (a range boundary moved without its deposits, one window in ten thousand
  dropped, the base's order kept); the compiler probe's output for each deleted entity; `rg` finds no
  `accumulate_rhs_density`, `slab_k_range`, `slab_count`, `slab_planes` or `nranges=0` in `src/`; decision
  6's table and verdict.
- **Phase 4, the shell statistics in one order.** Decision 7. Exit: 8 (f), 8 (g); a tester case that forces
  teams of 1 and 4 and compares the three statistics word for word, with a planted control (the layers added
  in thread order must fail it).
- **Phase 5, documents and report.** The PCG policy (the order and the deposit's form, the accumulators'
  shape, the statistics' order, present tense), the decision log's dated entry, the test policy, the README
  row, proposed skill lines (not applied), the report by `how2write_agent_plans.md` section 8 with the Mac
  read's and the Dell read's commands, the keep rule, what mlx-fortran must take, and a commit message.
  Exit: fast gate on the final tree; no job of the run left; `git status --porcelain` in the report.

### File table

| File | What | Phases |
| --- | --- | --- |
| `doc/implementation_notes/planned/pcg_worker_accumulation.md` | this note: Progress, rulings applied, the status line | each |
| `src/main/volume/simple_reconstructor_pcg.f90` | the chunk's records, the plane-value step across planes, the half accumulators and their readers, the one order and the deletions, the statistics' order; its tester: the reference, the team, range and chunk cases | 1, 2, 3, 4 |
| `src/main/volume/simple_pcg_lattice.f90` | the range deposits on a half accumulator and its table; the slab helpers' removal; its tester | 2, 3 |
| `src/main/strategies/parallelization/simple_rec3D_pcg_strategy.f90` | the bench record's booking; the raw density's bounds, if needed | 1, 2 |
| `src/main/volume/simple_reconstructor_tester.f90` | its slab geometry checks, which use the helpers Phase 3 deletes | 3 |
| `src/main/volume/simple_pcg_halfset_tester.f90` | its reads of the raw accumulators, if their shape matters there | 2 |
| `src/main/commanders/test/simple_commanders_test_highlevel_recbench.f90` | the PCG benchmark: the accumulators' shape, then one arm compared with the walk at one thread | 2, 3 |
| `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | the benchmark's help | 3 |
| `src/main/commanders/test/simple_commanders_test_class.f90` | suite rows | 1, 2, 3, 4 |
| `src/main/ui/simple_test/simple_test_ui_class.f90` | the suites' help | 1, 2, 3, 4 |
| `doc/policies/3D/refine3D_policy.md` | the bench record's paragraph | 1, 5 |
| `doc/policies/3D/reconstruct3D_pcg_policy.md` | the order, the deposit's form, the accumulators, the statistics | 5 |
| `doc/implementation_notes/completed/pcg_decision_log.md` | the dated entry | 5 |
| `doc/implementation_notes/completed/pcg_backend_overview.md` | the paragraph the entry affects | 5 |
| `doc/policies/test_environment_policy.md` | the benchmark's rows | 3, 5 |
| `doc/implementation_notes/README.md` | this note's row | 5 |
| `doc/implementation_notes/planned/pcg_worker_accumulation_report.md` | new: the run's report | 5 |

A listed `x.f90` also covers `x_tester.f90` (the fence's companion rule). The table's middle column names no
file in backticks: the fence reads every backticked file name of a row.

## Progress

(one entry per phase, written by the run)

### Phase 0, 2026-12-02 (dell2): the base

Files changed: this note only (rulings R1, R2, R3 and R5 recorded where they belong, at the Base line, in decision
10 and in section 7; the status line; this entry); no source. The evidence lies under `/home/hael/agent_runs/acc_walk/scratch`: `logs/` (builds, run
chains, the load sampler `load_sampler.log`), `keep/scripts/` (every script named below), `keep/patches/` (the scratch
trees' patches), `keep/units_base_release/` (the entries), `keep/ident_base/` (the identity cases, each run's
`info.txt` with its command line, core set and load, `run.log`, `time.txt` and its outputs), `keep/flex_base/`,
`keep/diag*/` (the harness runs), `keep/h1/`, `keep/h2/`, `keep/perf/`, `keep/asm_base/`, `keep/bench/` and the frozen
numbers in `keep/bounds/`. The journal is `state/journal_phase_0.md`.

**Base, machine, builds.**

- Base `39369941b` (`state/base_head`), the copy's HEAD; launch differences (`state/launch_status.txt`): none, the
  file is empty. It holds the raw artifact's version 4 (`PCG_RAW_ACCUM_VERSION = 4`) and no `PCG_START_STAGE`, so it is
  not older than the plan (ruling R3).
- dell2: Ubuntu 26.04, kernel 7.0, `GNU Fortran (Ubuntu 15.2.0-16ubuntu1) 15.2.0`, CMake 4.2.3, 61 GB, 16 CPUs. Core
  map read from the machine (`/sys/devices/cpu_core/cpus` 0-3, `/sys/devices/cpu_atom/cpus` 4-15, `cpuinfo_max_freq`):
  CPUs 0-3 performance cores at 4.8 GHz (CPU 2 at 4.9), 4-11 efficiency cores at 3.8 GHz, 12-15 low-power efficiency
  cores at 3.4 GHz, so the phase notes' core sets stand. No `OMP_*` or `GOMP_*` variable is set. Load at the start
  0.07 (00:37). The package runs at 90 to 100 degrees C with one or two performance cores at full clock (67 to 79 with
  all sixteen at their lower clocks); every timed invocation therefore starts after the wait of ruling R1 (load below 2,
  under one core busy, the package below 55 degrees C for at most 10 minutes; `keep/scripts/lib.sh`, `cool`).
- Configure line of every tree: `cmake -S <src> -B <tree> -DCMAKE_BUILD_TYPE=<Release|Debug> -DBUILD_TESTS=ON
  -DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF`, then `make -j16`, `make install` and `scripts/run_fast_gate.sh <tree>`
  (`keep/tools/build_tree.sh`). Every script takes its SIMPLE from `keep/tools/env.sh <tree>`: that tree's `bin/` and
  `scripts/` first on `PATH`, every other SIMPLE build removed, `SIMPLE_QSYS=local`; production cases set
  `SIMPLE_SEED=1`; each run's `info.txt` names the executables it used.
- Trees: the frozen base (`git archive 39369941b` in `keep/src_base`, Release in `keep/build_base`, 3 min 12 s, never
  rebuilt after this phase), the run's Release tree `repo/build` and Debug tree `repo/build_debug`, both from the
  unchanged checkout. The fast gate passed 15 of 15 on all three (11.3 s, 11.4 s and, in Debug, 43.9 s). Scratch
  trees, never in the repository: `keep/build_h1` (`keep/patches/h1_timers.patch`), `keep/build_diag` and
  `keep/build_diag2` (`keep/patches/diag_8e_8g.patch` and `flexkeep.patch`, below); `build_h1` and `build_diag` were
  deleted at the end of the phase (their sources `keep/src_h1`, `keep/src_diag` and patches stay).

**The premises at the base.** The seven facts of section 1 hold, read in the code at `39369941b`:

1. The PCG worker (`execute_rec3D_pcg_worker`, `accumulate_pcg_state_half`) times `accumulate_batch` (and the extra
   poses' second call) into `rt_accum`, which `write_rec3D_bench` writes as `rec3D accumulation`; the plane-value step
   (`prepare_fused_planes`) runs inside `accumulate_batch`. Gridding's `gen_rec_plane` runs inside `prep_imgs4rec`,
   timed into `rt_prep`, written as `rec3D particle preparation` (`simple_matcher_3Drec.f90`).
2. `begin_reduction` allocates both accumulators over `lims3`, both signs of h (481 x 480 x 480 at box 240); every
   reader takes h = 0 to the last but one and the mate row through the wrap table (item list below).
3. `walk_range` reads `wc(h,k,ib)` and `ac(h,k,ib)` with k in the inner loop.
4. `accumulate_walk` prepares a chunk by calling `prepare_fused_planes` from every thread of one region, once per plane;
   its orphaned work-sharing loop ends in a meeting per plane.
5. `walk_range` makes three passes per particle and symmetry copy (even slabs, odd slabs from per-thread buffers,
   wrapping windows) to replay `accumulate_rhs_density` (74 lines, 1623 to 1696), reached only through
   `accumulate_batch` with `nranges=0`.
6. `update_lambda_from_density`, `build_ml_prior_from_density` and the first pass of `finalize_density_accum` sum per
   thread (`collapse(2) schedule(static)` over k and m) and add the threads' sums in thread order.
7. The deposit (`apod_vecs_3d_fast`, `apod_fast`'s degree-14 polynomial, the range deposits) is single precision
   throughout; `dot_real_volume` adds single-precision line sums in double; the shell sums of item 6 are double.

The `rg` checks of the phase notes:

- `accumulate_rhs_density` has one call, in `accumulate_batch` when `nranges` is present and 0. Only the PCG tester
  (`simple_reconstructor_pcg_tester.f90`, four calls) and the benchmark (`simple_commanders_test_highlevel_recbench.f90`,
  arm `plane`) pass `nranges=0`; no caller passes a variable that can be 0. The production calls
  (`simple_rec3D_pcg_strategy.f90`) and twenty test calls pass none.
- `slab_count`, `slab_planes`, `slab_k_range`: used only in `simple_reconstructor_pcg.f90` (`accumulate_rhs_density`)
  and in the lattice itself. **Correction to the phase notes' expectation:** `simple_reconstructor_tester.f90` does not
  use them; its "slab" names are the gridding reconstructor's own (`insert_planes_slabs`, a local `slab_counts`), and it
  does not import `simple_pcg_lattice`. Not a stop: the set of users is smaller than expected, so Phase 3 needs no edit
  of that gridding tester (its file-table row becomes unused; decided under delegation).
- `scatter_window_pair_range`, `scatter_window_pair_nowrap_range`, `range_k_interval`, `rim_row_start`: no user outside
  the PCG reconstructor and the lattice (`rim_row_start` is also called by the lattice's `scatter_rim`); the private
  `row_k_interval` only by `slab_k_range` and `range_k_interval`.
- Readers of `b_work` and `acc_work`: `fold_and_ifft` (through `fold_lattice_accum`, `vol_accum(wrap(h),k,m)`, h = 0 to
  `lims3(1,2)`), `update_lambda_from_density`, `build_ml_prior_from_density` and `finalize_density_accum` (all
  `hh = wrap(h)`, h from 0), `pack_raw_slice` and `add_raw_slice` (h = 0 to the last but one and the mate row at
  `lims3(1,1)`); `get_raw_accum` (a copy of the whole array), `scale_raw_accum` (whole-array multiply),
  `regularize_finalized` (its bounds check against `lims3`, then `finalize_density_accum`); the tester's direct uses
  (element `(0,0,0)` and whole-slice word counts). Note for Phase 2, outside the file table: two more `get_raw_accum`
  callers index the copy, `simple_test_pcg_fixture.f90` (the `hlo` row and `0:`) and
  `simple_commanders_test_highlevel_pcg.f90` (every h from `lims3_crop(1,1)` inside a sphere).
- `win_below_fold` is `i0(1) + wdim - 1 < 0 .and. i0(1) > wlims(1)`: a window starting at or below the lowest h is not
  skipped and reaches the mate row.

**Entries on the base** (`build_base`, `keep/units_base_release/<entry>/run.log`, at CTest's thread counts):
`unit_reconstruction` (one thread) 25 of 25 groups, 2806 assertions, 7.8 s, and the same in reverse suite order
(`SIMPLE_UNIT_ORDER=reverse`); `unit_heterogeneity` (one thread) 5 of 5, 179 assertions, also reversed; `pcg_recon`
(eight threads) **15 stages (1, 1b, 2 to 14), 65 passing checks, 38 metrics, none failing**, 1.2 s; `pcg_frac_update`
(eight threads) passed, 2.1 s; `lib_reconstruction` (eight threads) 11 of 11, 4598 assertions, 156 s. No base failure.

**Identity cases** (`keep/scripts/p0_ident_t1.sh`, `p0_ident_t16.sh`; comparison `keep/scripts/p0_ident_cmp.py`, output
`keep/ident_base_cmp.txt`; checksums of every file `keep/ident_base_sha256.txt`). All with `SIMPLE_SEED=1` (as
`pcg_slabs` found at its base: without it the operator's work image plans its transforms by measurement and the maps
do not reproduce; not re-measured here).
Each case ran twice, a and b, on the base:

- `reconstruct3D rec_backend=pcg` in shared memory on the three sets (`keep/scripts/run_rec3d.sh`, inside a copy of the
  finished solve3D directory of `rec_slabs`: simulated 6VXX, c3, box 192, 72 particles; streptavidin, d2, box 128, 6,821;
  beta-galactosidase, d2, box 256, 2,756), at one and at sixteen threads.
- The worker alone, to keep the raw artifacts (the master deletes each artifact once it has added it): `simple_private_exec
  prg=reconstruct3D ... rec_backend=pcg nparts=1 part=1 trs=5 oritype=ptcl3D` (`keep/scripts/run_worker.sh`), the
  distributed route's worker commander (`commander_rec3D_worker`), which writes `pcg_raw_state01_{even,odd}_part1.bin`
  and no map; the same particles and keys as the shared-memory pass. At one and at sixteen threads.
- The distributed route on 6VXX (`nparts=2`, eight threads per part on CPUs 0-15, the local queue), and its two parts'
  workers alone (`nparts=2 part=1 fromp=1 top=36` and `part=2 fromp=37 top=72`, the master's partition: 36 particles each
  in its records).
- One `refine3D refine=prob` iteration with extra poses on streptavidin (`keep/scripts/run_refine3d_cone.sh`, in place
  in a copy of the solve3D directory, whose FSC opens the insertion cone: 13,981 poses for 6,821 images), at one and at
  sixteen threads.

The one-thread runs were pinned to CPU 1 without the wait (`NOCOOL=1 CPUSET=1`) beside `flex_pca_blobs` on CPU 0, and
the sixteen-thread runs to CPUs 1-15 (sixteen threads on fifteen cores) beside its second run: their bytes count, their
times are not used. What reproduces:

| Case | Within a pair, 1 thread | Within a pair, 16 threads | 1 against 16 threads |
| --- | --- | --- | --- |
| worker alone, 6VXX, streptavidin, beta-galactosidase | both raw artifacts (3 of 4 files) | the same | both raw artifacts on every set |
| worker alone, 6VXX parts 1 and 2 of 2 | both raw artifacts of each part | - | - |
| reconstruct3D 6VXX | 13 of 22 files | the same 13 | 3 (the noise spectrum `sigma2_state.bin` differs, so every map does) |
| reconstruct3D streptavidin | 13 of 22 | the same 13 | the same 13 |
| reconstruct3D beta-galactosidase | 13 of 22 | the same 13 | 10: all but `_lp`, `_pproc`, `_pproc_mirr` |
| distributed route, 6VXX | - | 16 of 28 (8 threads per part) | - |
| refine3D iteration, streptavidin | 13 of 27 | the same 13 | the same 13 |

The 13 of reconstruct3D are the maps (`recvol_state01.mrc` and its `_even`, `_odd`, `_even_unfil`, `_odd_unfil`, `_lp`,
`_pproc`, `_pproc_mirr`), the FSC (`fsc_state01.bin`), the noise spectra (`sigma2_state.bin`), the support
(`recvol_state01_pcg_support.txt`), `RESOLUTION_STATE01` and `CALC_PSPEC_FINISHED`; the distributed route adds
`CALCPSPEC_FINISHED` and the two `EXIT_CODE_JOB_<n>`. The refine3D iteration's 13: five maps (`recvol_state01` and its
even, odd and unfiltered halves), the FSC, both reprojection models, `sigma2_state.bin`, the support, the resolution,
`simple_stats.txt` and the orientation-distribution picture. **Excluded from every later comparison** (they differ in
every pair, by content that is not a result): the bench records, the five `reconstruct3D_pcg_state01_*_diagnostics.txt`
(their seconds), the provenance files (they name the run's directory), the project file, the `.job` files, and in the
refine3D iteration the FSC plot (`fsc_state01_iter001.pdf`). Across thread counts only the files of the last column
are compared. The raw artifacts reproduce everywhere: within pairs, across 1 and 16 threads and across the reruns; one
copy per set is kept (`keep/ident_base/worker_<set>/t1_a/out/`, `worker_6vxx_np2/p{1,2}_a/out/`, sha256 in
`keep/ident_base_sha256.txt`), which Phases 1 and 2 compare with `cmp`.

`flex_pca_blobs` (`keep/scripts/run_flex.sh`: `OMP_NUM_THREADS=1 taskset -c 0 simple_test_exec test=flex_pca_blobs
nthr=1`, `SIMPLE_SEED=1`), twice, passed both times (1717 s and 1819 s). The entry deletes its fixture directory when it
passes, which would leave only `metrics.tsv` to compare; the two runs therefore ran from a scratch build whose only
change to the entry keeps that directory (`keep/patches/flexkeep.patch`, one line of the test commander; no flex or
reconstruction source differs from the base). 1,170 of 1,665 files are identical (`keep/flex_base/flex_cmp_ab.txt`),
among them all 586 maps and `metrics.tsv`. Not reproducing, so excluded: the PCA embedding `flex_pca_embedding.bin`
(two files, `flex_init/1_refine3D_auto` and `states_cavgs/run/2_refine3D_states_cavgs`, 11,243 of 64,020 words differ)
and the seven `flex_pca_probe*.txt` beside them (double values in their last digits), the five state-sweep lists (they
name the run's directory), and the bench, diagnostics, provenance, plot, JSON, project and job files. Phase 2 compares
the 1,170 (`keep/flex_base/flex_reproducing_files.txt`, sha256 of run a in `flex_reproducing_sha256_a.txt`; run a kept).

**Rule 8 (e): the base order's error against an oracle.** A scratch tester case (`keep/patches/diag_8e_8g.patch`,
`ACC_DIAG=oracle`, `keep/scripts/run_diag.sh`) rebuilds the benchmark's cells statement for statement (500 planes,
seeds, CTF, shifts, weights, noise spectrum; boxes 96 and 160; c1, c4, d2; every fixture), accumulates them with the
base walk, and accumulates the same planes in double precision twice:

- *ind*, the independent oracle of the precision policy (section 2, rule 1): the plane values (CTF, shift phase, weight,
  noise whitening), the location offsets and the window weights computed in double from the inputs (the planes, the
  stored orientations, the CTF parameters, the window's float32 polynomial coefficients as data); the discrete decisions
  are the production rule's, the contract's set of deposits: which samples are deposited, the window (nint of the float32
  location), `win_below_fold`, the wrap table and which taps lie in the window's support. The last one matters: the
  Kaiser-Bessel window is not continuous at its edge (1/W at |x| = 1.5, zero beyond), and a first version that decided
  the support in double met taps where the double location lies just outside the edge and the float32 one exactly on it
  (up to 169 taps per cell, as the corrected version counts them), a weight error of 3e-3 that hid everything else (`keep/diag2/oracle`; the version with the support
  from the production rule is `keep/diag3/oracle`).
- *sum*, the production's float32 terms (weight `wx*(wy*wz)` times the value, as the deposit forms them) added in double:
  the summation's rounding alone, which is what Phase 3 changes.

Per cell the largest |X - X_oracle| over the largest |X_oracle|, over the elements the readers take (h = 0 to the last
but one and the mate row):

| Errors over the 30 cells | B, ind | D, ind | B, sum | D, sum |
| --- | --- | --- | --- | --- |
| lowest | 1.16e-6 | 5.65e-7 | 3.81e-7 | 3.64e-7 |
| highest | 8.54e-6 (tilt 160 c4) | 1.02e-5 (tilt 96 c1) | 3.40e-6 | 3.11e-6 |

Besides: the float32 plane values differ from the double ones by up to 1.0e-5 (box 96) and 8.5e-6 (box 160) of the
largest value (the CTF phase reaches about 230 radians at the Nyquist frequency, where float32's spacing is 1.5e-5), the
float32 window weights from the double ones by 2.7e-6 to 8.0e-6. The independent error of D is within 1.54 times the
summation's in every cell but the tilt series (whose planes share one axis, up to 19 times), that of B 1.5 times as a
median and up to 5.8 times (c1 cells, which have the fewest symmetry copies to sum): the oracle sees the rounding the
order controls, plus the plane values' own.
**Frozen** in `keep/bounds/oracle_8e_frozen.tsv` (sha256 `e2993050ad07b245b4a81a330556ab37ca755a2d3a93c8923223a1eb177827eb`):
per cell the base's ind errors of B and D and the bound, 2 times them (the factor *guessed*, the plan's), which is
the gate of rule 8 (e); the sum errors are frozen beside them and reported, not gated. The raw harness output and the
patch's checksum are in `keep/bounds/SHA256SUMS.txt`; the patch is kept for Phase 3.

**Rule 8 (g): the shell statistics at six teams.** The same scratch tree (`ACC_DIAG=teams`, `keep/diag2/teams`):
accumulate a fixture, then on the same raw `B` and `D` run `end_accum` (with the kernel and an ML prior from a
synthetic FSC) at teams 1, 2, 4, 8, 12 and 16 and compare the words of the data scale, the real-space diagonal, the ML
prior and the preconditioner. The frozen fixture is uniform, box 256, c1 (500 planes); fifteen more (every fixture at
box 160, c1, c4, d2) searched for a difference. **No word of any of the four statistics differs between any two teams
on any of the 16 fixtures** (67,371,008 elements each of the prior and the preconditioner at box 256). The double shell
sums behind them (the harness copies them out of the three routines) do differ between teams, on every fixture: by up
to 5.6e-15 relative (31 units in the last place of a double) for the data scale's sums, 7.8e-15 (60) for the prior's
and 3.8e-15 (20) for the density floor's; the rounding to float32 hides it. The tolerance of rule 8 (g) is therefore
**one unit in the last place** of each float32 statistic, as the plan rules when the base shows none; frozen in
`keep/bounds/teams_8g_frozen.txt` (sha256 `3cd26bf7f5e783960a2e61efa677bdcb115b06e511bf7188f0548c0243226b23`) with the
base words of the frozen fixture.


**Decision 9, H1: where the walk's time lies.** A scratch tree (`keep/patches/h1_timers.patch`, `keep/build_h1`) times
three parts of `accumulate_walk` from outside its parallel regions: the plane-value step (the region that calls
`prepare_fused_planes` per plane of a chunk), the layout (`range_layout`) and the deposit (the walk's region over the
ranges); the benchmark writes the split per timed round of the walk's arm, the worker prints it per state half. The
benchmark ran at box 256 (every fixture, c1, c4 and d2, 500 planes) on the six core sets after ruling R1's wait (loads at
the starts 1.0 to 1.8, the decay of the preceding invocation; `keep/h1/bench/table_info.txt`); the worker alone ran on each
set at sixteen and one thread (`keep/h1/worker_<set>/t<n>`). Shares of the walk's time, median over the 15 cells
[lowest, highest] (`keep/scripts/p0_h1_table.py`):

| Team (CPUs) | Walk s (median cell) | Plane values | Layout | Deposit |
| --- | --- | --- | --- | --- |
| 1 (0) | 9.659 | 0.058 [0.037, 0.213] | 0 (one range) | 0.941 [0.781, 0.962] |
| 2 (0-1) | 5.417 | 0.052 [0.037, 0.184] | 0.011 [0.009, 0.016] | 0.934 [0.800, 0.952] |
| 4 (0-3) | 3.003 | 0.059 [0.042, 0.240] | 0.010 [0.008, 0.016] | 0.926 [0.735, 0.948] |
| 8 (4-11) | 2.202 | 0.053 [0.037, 0.199] | 0.014 [0.013, 0.021] | 0.922 [0.759, 0.944] |
| 12 (0-11) | 1.416 | 0.057 [0.036, 0.203] | 0.011 [0.009, 0.015] | 0.923 [0.760, 0.950] |
| 16 (0-15) | 1.178 | 0.062 [0.043, 0.213] | 0.011 [0.010, 0.015] | 0.916 [0.752, 0.943] |

The plane-value step costs the same per particle whatever the point group (0.56 s per 500 planes at one thread, 0.28 at
two, 0.18 at four, 0.12 at eight), so its share is largest in c1 and for the fixtures whose deposit is cheapest (top
views and the tilt series in c1: 0.18 to 0.24) and smallest in c4 and d2 (0.04 to 0.08). In the workers, against the
record's `rec3D accumulation`:

| Set | Threads | rec3D accumulation s | Plane values | Layout | Deposit |
| --- | --- | --- | --- | --- | --- |
| 6VXX (c3, 72 particles) | 1 | 0.724 | 0.062 | 0 | 0.938 |
| 6VXX | 16 | 0.096 | 0.071 | 0.015 | 0.915 |
| streptavidin (d2) | 1 | 36.881 | 0.053 (1.97 s) | 0 | 0.946 |
| streptavidin | 16 | 4.758 | 0.067 (0.32 s) | 0.012 | 0.910 |
| beta-galactosidase (d2) | 1 | 74.164 | 0.042 (3.10 s) | 0 | 0.958 |
| beta-galactosidase | 16 | 8.813 | 0.048 (0.42 s) | 0.010 | 0.936 |

**H1's verdict: a measurable but small share.** The plane-value step is 4 to 7 % of the PCG worker's `rec3D
accumulation` on the three sets (point groups c3 and d2), up to about a fifth of the walk for c1 fixtures whose deposit
is cheap; booking it under particle preparation (decision 3) moves that much from one line of the record to the other.
It does not explain the Dell's 16.3 s against gridding's 6.0 s: the deposit is 91 to 96 % of the line.

**Decision 14's numbers, from a sampled profile** (`keep/scripts/p0_perf.sh`: `perf record -F 999` on the worker alone,
beta-galactosidase, base build, sixteen and one thread; `keep/perf/bgal_t<n>/perf_report.txt`, shares of all samples of
the process):

| Symbol | 16 threads | 1 thread |
| --- | --- | --- |
| `scatter_window_pair_nowrap_range` (the deposit) | 50.4 % | 59.9 % |
| `apod_fast` and `apod_vecs_3d_fast` (the window's factors) | 15.6 % | 15.6 % |
| `walk_range` (the sweep and its tests) | 9.8 % | 7.0 % |
| `plane_loc` | 8.4 % | 1.5 % |
| libm `lroundf` (with its PLT stub) | 4.1 % | 4.5 % |
| `prepare_fused_planes` | 1.7 % | 1.9 % |
| libm `sinf`, `sincosf`, `cosf` | 1.6 % | 1.5 % |

Two side findings, reported and not acted on: every `nint` of the location (once in the walk, once in the window
factors) compiles to a call of libm's `lroundf`, 4 % of the worker; and `plane_loc` takes 8.4 % at sixteen threads
against 1.5 % at one: each range evaluates the location of every sample in its rows' k-intervals, which are supersets,
and rejects the windows that miss it, so the evaluations grow with the range count (inferred from the code, not
counted; decision 6's protocol is to report such costs per candidate).

**Decision 9, memory and the master's record.** The worker alone under `/usr/bin/time -v` (its maximum resident set
size; the record's own `rec3D peak RSS` agrees), base build, from the identity runs (`keep/ident_base/worker_<set>`) and
the timer tree's clean runs (`keep/h1/worker_<set>`), `keep/scripts/p0_mem.py`:

| Set (box) | Worker peak, 16 threads | Worker peak, 1 thread | rec3D accumulator set-up, 16 threads |
| --- | --- | --- | --- |
| 6VXX (192) | 0.92 GiB | 0.91 GiB | 0.20 s |
| streptavidin (128) | 0.55 GiB | 0.54 GiB | 0.56 s |
| beta-galactosidase (256) | 2.63 GiB | 2.61 GiB | 0.69 s |

At box 256 the two accumulators alone hold 513 x 512 x 512 elements of 12 bytes, 1.50 GiB, and the walk's chunk 256 MiB.
The master's assembly record (`PCG_ASSEMBLE_BENCH.txt`) of a clean shared-memory `reconstruct3D` at sixteen threads
(`keep/asm_base/rec3d_<set>/t16`, the run's peak includes the worker before it):

| Set | Process peak | Operator set-up | Raw read and sum | Operator finalize | Base solve | ML solve | Solve finish | FSC | Maps | Total |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 6VXX | 2.18 GiB | 0.242 | 0.052 | 1.278 | 1.111 | 1.013 | 0.248 | 0.397 | 0.121 | 4.885 s |
| streptavidin | 0.80 GiB | 0.063 | 0.021 | 0.400 | 0.335 | 0.286 | 0.054 | 0.109 | 0.035 | 1.460 s |
| beta-galactosidase | 4.96 GiB | 1.000 | 0.099 | 3.232 | 2.825 | 2.569 | 0.713 | 0.922 | 0.285 | 12.815 s |

**Decision 9, H2: workers beside workers** (`keep/scripts/p0_h2.sh`, `keep/h2/`, base build). Each benchmark at box 256,
`suite=uniform`, c1 and d2, as a process of four threads on CPUs 4-7 (efficiency cores): alone; while one copy of the
same invocation runs on CPUs 8-11; while a second copy runs on CPUs 0-3 (the performance cores) as well. The copies
(`niter=400`) start first and the measured process starts once they are past their one-thread reference (50 s in c1,
110 s in d2); every copy was still running when the measured process ended (`keep/h2/h2_info.txt`), so all its timed
rounds ran beside them. Three measured invocations per condition; the median of their medians, seconds per batch of 500
planes (`keep/h2/h2_table.md`; loads at the starts 0.8 to 3.4 alone, the decay of the preceding block, and 2 to 11 with
the copies, the run's own):

| Benchmark, arm | Point group | Alone | One copy beside | Two copies beside | One / alone | Two / alone |
| --- | --- | --- | --- | --- | --- | --- |
| PCG walk (`pcg_accum_bench`, batch) | c1 | 1.635 | 1.678 | 1.790 | 1.026 | 1.095 |
| PCG walk | d2 | 5.745 | 5.919 | 7.329 | 1.030 | 1.276 |
| gridding batch insertion (`rec_insert_bench`, batch) | c1 | 0.618 | 0.680 | 1.024 | 1.101 | 1.658 |
| gridding batch insertion | d2 | 2.276 | 2.551 | 3.887 | 1.121 | 1.708 |

(The per-particle arms behave alike: PCG `plane` 1.03 and 1.06 to 1.29, gridding `plane` 1.09 and 1.55 to 1.61.)
**H2 is refuted on dell2, a lead and not a finding**: beside copies of itself the gridding insertion slows down more than
the PCG walk, not less, although the PCG lattices are fifteen times larger; the second copy, on the performance cores,
costs both far more than the first (the package then reached 86 to 90 degrees C), so power and heat may weigh as much as
memory here. dell2 has sixteen cores of three kinds and is not the cluster node. Recorded by ruling R5; the run goes on.
On these four efficiency cores and alone, the PCG walk takes 2.6 (c1) and 2.5 (d2) times the gridding batch insertion's
time at box 256, where the Mac read of 2026-12-01 found the two kernels level.

**Decision 14: the three numbers, measured here and built elsewhere.**

1. *Fewer transcendental calls in the plane-value step.* The whole plane-value step is 4 to 7 % of the worker's `rec3D
   accumulation` (H1), and libm's `sinf`, `sincosf` and `cosf` take 1.5 to 1.7 % of the worker's samples (profile). One
   call per sample instead of four would save at most about 1.5 % of the worker on dell2.
2. *`B` and `D` interleaved in one accumulator.* The deposit routine is 50 to 60 % of the worker's samples, but the walk
   is not the contention-sensitive kernel here (H2: 1.03 beside one copy); interleaving changes the deposit's memory
   traffic, not its arithmetic, so its gain is bounded by how memory-bound the deposit is on the target, which dell2
   does not show.
3. *An accumulation on a device.* The accumulation is 85 % (sixteen threads: 8.81 of 10.32 s) to 94 % (one thread: 74.2 of
   78.8 s) of the beta-galactosidase worker's wall time. Its work: 2,756 particles x 4 symmetry copies x about 51,500
   samples per plane, about half of whose windows lie below the fold and are skipped, each deposited window 27 taps into
   `B` (two floats) and `D` (one float); the device would hold `B` and `D` (1.50 GiB at box 256, half after Phase 2) and
   return the raw artifact (0.86 GB for the two halves of this part). Nothing about a device was measured.

The recommendations go to the report (Phase 5).

**The base table and the frozen bounds of rule 8 (a)** (`keep/scripts/p0_table.sh`, install `keep/build_base`, results
`keep/bench/p0/{A,B}/t<n>/pcg_accum_bench.tsv`, loads and times of every invocation in `keep/bench/p0/table_info.txt`).
Two sweeps, A (05:53 to 09:07) and B (09:08 to 12:11), each one invocation per core set: `taskset -c 0 nthr=1`, `0-1`
with 2, `0-3` with 4, `4-11` with 8, `0-11` with 12, `0-15` with 16; every fixture (uniform, top, side, tilt, cube), boxes
96, 160 and 256, c1, c4 and d2, 500 planes, 45 cells per invocation, both of the base's arms (`plane`, the per-particle
loop; `batch`, the walk), seven timed rounds after a warm one (three at one thread). Before each invocation ruling R1's
wait; the one-minute load at the starts was 0.9 to 2.0, the decay of the run's own preceding invocation. **Bytes: zero
differing words of `B` and of `D` in every round of every cell, both arms, both sweeps, every team, every retake.**

Foreign load (ruling R1). From 08:14 another session ran compilations and tests on the machine (`mlxf_test_exec`,
`f951`, `cc1plus`, `python3`) under a guard (`~/mlxf_ci_repro/guard.sh`) that stops its jobs within half a second while
any process named `simple_*` exists, so it paused during every invocation but ran during the waits between them, and
sweep A's twelve-thread invocation waited 575 s for a quiet machine. From 08:27 to the end of the phase a sleeping
`simple_bench_hold` (the `pcg_slabs` run's remedy for the same guard; `keep/tools/hold_watch.sh`) kept its jobs stopped
through the waits as well. A sampler recorded the load, the package temperature and the three busiest processes every
5 s (`scratch/logs/load_sampler.log`), and `keep/scripts/p0_check_cells.py` flagged each cell in whose window a process
that is not the run's took more than 20 % of a core (`keep/bench/p0/audit.txt`): 9 of 540 cells, each for one sampler
line: a `du` (six cells; it is the status probe of the run's own engine, `engine/remote.sh`, about every 30 minutes),
`needrestart` and `landscape-sysinfo` once each, and `python3` once, in the last second of sweep A's eight-thread cube
256 d2 window as the other session resumed. All nine were retaken alone with their invocation's core set and team
(`keep/scripts/p0_retake.sh`, `keep/bench/p0/<sweep>/t<n>_retake`); the retakes agree with the first takes within 1 %
(cube 160 c1 at sixteen threads within 2.9 %) and replace them. The retake of cube 256 c4 at four threads met the probe's
`du` again (13:08:30, 5 s); its three takes agree within 0.3 % (3.792, 3.787, 3.797 s) and its bound is at the floor
whichever is used, so it was kept (decided under delegation).

The walk (arm `batch`), seconds per batch of 500 planes, the mean of the two sweeps, geometric mean over the fixtures and
point groups (`keep/bench/p0/summary_batch.md`):

| Box | 1 (0) | 2 (0-1) | 4 (0-3) | 8 (4-11) | 12 (0-11) | 16 (0-15) |
| --- | --- | --- | --- | --- | --- | --- |
| 96 | 0.7614 | 0.3958 | 0.2286 | 0.1852 | 0.1294 | 0.1265 |
| 160 | 2.6221 | 1.3689 | 0.7581 | 0.5720 | 0.3737 | 0.3339 |
| 256 | 7.8329 | 4.1625 | 2.2738 | 1.7479 | 1.1203 | 0.9529 |

Its scaling against one thread (geometric mean [lowest, highest] cell): box 256 1.88 [1.76, 1.96] at 2, 3.44 at 4, 4.48 at
8, 6.99 at 12 and 8.22 [7.49, 9.78] at 16; box 96 6.02 at 16. The per-particle loop (arm `plane`) takes 1.28 (box 256,
one thread) to 2.04 (box 256, sixteen threads) times the walk's time (`keep/bench/p0/summary_plane.md`).

Spread of a cell: max(A, B) / min(A, B) - 1 of its two medians; bound: 1 + max(0.03, 2 x spread) (rule 8 (a); 0.03
*guessed*, the plan's):

| Team (CPUs) | Spread, median | Spread, highest | Its cell | Cells at 1.03 | Cells above | Highest bound |
| --- | --- | --- | --- | --- | --- | --- |
| 1 (0) | 0.0024 | 0.0175 | top 160 c1 | 43 | 2 | 1.035 |
| 2 (0-1) | 0.0021 | 0.0189 | top 160 c1 | 43 | 2 | 1.038 |
| 4 (0-3) | 0.0023 | 0.0175 | top 160 c4 | 44 | 1 | 1.035 |
| 8 (4-11) | 0.0037 | 0.0486 | tilt 96 c4 | 42 | 3 | 1.097 |
| 12 (0-11) | 0.0058 | 0.0357 | top 96 c1 | 36 | 9 | 1.071 |
| 16 (0-15) | 0.0058 | 0.0935 | side 160 d2 | 38 | 7 | 1.187 |

**Frozen** before any edit in `keep/bounds/p0_bounds_batch.tsv` (270 cells, read-only, sha256
`dde3f6390e86d37dfa0ac299fa8e69fd3efcd6a0aac43498aa2508b3c53c1106`; `keep/bounds/README_bounds.txt` and
`keep/bounds/SHA256SUMS.txt` list every frozen file), made by `keep/scripts/p0_bounds.py`.

**For context: `rec_insert_bench`** (the gridding insertion's benchmark, its code not this run's), once at box 256, c1 and
d2, the six core sets (`keep/bench/rec_{c1,d2}`, zero differing words). Geometric means over the fixtures, seconds per
batch of 500 planes, beside the PCG walk of the same cells (mean of A and B):

| Point group | Team | Gridding batch insertion | PCG walk | PCG over gridding |
| --- | --- | --- | --- | --- |
| c1 | 1 | 1.450 | 3.422 | 2.36 |
| c1 | 4 | 0.410 | 1.003 | 2.45 |
| c1 | 16 | 0.200 | 0.420 | 2.10 |
| d2 | 1 | 5.758 | 12.026 | 2.09 |
| d2 | 4 | 1.668 | 3.515 | 2.11 |
| d2 | 16 | 0.888 | 1.442 | 1.62 |

(2.32 to 2.57 at the other teams in c1, 1.80 to 2.36 in d2.) On dell2 the PCG walk takes 1.6 to 2.6 times the gridding
insertion's time on the same orientation fixtures, where the Mac read of 2026-12-01 found the two kernels level; the
fixtures are not identical work (gridding's planes are the k <= 0 half, PCG's the full disk with the windows below the
fold skipped), so this is a lead, not a like-for-like finding. The Dell node is an x86 machine like dell2: the kernel
itself may carry much of the Dell's 16.3 s against 6.0 s, which section 1 attributed elsewhere.

**Exit.**

| Exit item | Met by |
| --- | --- |
| Builds and gate | Release `keep/build_base` (frozen base) and `repo/build`, Debug `repo/build_debug`: fast gate 15 of 15 on each |
| The base, recorded | base, launch differences (none), compiler, core map, load, configure line, the seven facts and the `rg` checks above (one correction, not a stop) |
| The entries | all pass on the base; `pcg_recon` 15 stages, 65 checks; no failure to carry |
| What reproduces where, the exclusions | the identity table above: raw artifacts everywhere; 13 result files of reconstruct3D within each pair (and across 1 and 16 threads on streptavidin; 10 on beta-galactosidase, 3 on 6VXX); 16 of the distributed route; 13 of the refine3D iteration; 1,170 files of `flex_pca_blobs` (embedding and probe files excluded) |
| Bounds of rule 8 (a), frozen | `keep/bounds/p0_bounds_batch.tsv`, sha256 `dde3f639...c1106`, 270 cells, bounds 1.03 to 1.187 |
| Oracle errors of rule 8 (e), frozen | `keep/bounds/oracle_8e_frozen.tsv`, sha256 `e2993050...827eb`, 30 cells, B 1.2e-6 to 8.5e-6, D 5.6e-7 to 1.0e-5, bound 2 times |
| Team differences of rule 8 (g), frozen | `keep/bounds/teams_8g_frozen.txt`, sha256 `3cd26bf7...26b23`: none on 16 fixtures, so one unit in the last place |
| H1, table and verdict | the shares above; measurable but small: the plane-value step is 4 to 7 % of `rec3D accumulation` |
| H2, table and verdict | the ratios above; refuted on dell2 (a lead): the gridding insertion slows more beside copies than the PCG walk |
| The peaks | worker 0.55, 0.92 and 2.63 GiB at sixteen threads; the shared-memory process 0.80, 2.18 and 4.96 GiB; the master's records above |
| Decision 14 | its three numbers above, the recommendations for the report |

Decisions taken under delegation: `SIMPLE_SEED=1` for every production case (the base reproduces only with it); the raw
artifacts kept from the worker alone (`simple_private_exec prg=reconstruct3D ... part=1 nparts=1`, and for the
distributed route each part with the master's `fromp`/`top`); the byte-only identity runs beside `flex_pca_blobs`
(CPU 1, and sixteen threads on CPUs 1-15), their times not used; the one-line test-commander patch that keeps
`flex_pca_blobs`' outputs; the oracle's discrete decisions from the production rule, its independent version as rule 8
(e)'s gate and the summation-only one reported; the team harness extended to sixteen fixtures and the double shell sums;
the hold process against the other session's guard; all nine flagged cells retaken and the one retake that met the probe
again kept; the gridding tester's missing use of the slab helpers recorded, not a stop; clean sixteen-thread
reconstruct3D runs for the master's records.

Kept for later phases under `scratch/keep/`: `build_base` and `src_base` (never rebuilt); the raw artifacts and result
files of the identity cases (`ident_base/`, checksums `ident_base_sha256.txt`, comparison `ident_base_cmp.txt`);
`flex_base/a` with `flex_reproducing_files.txt` and its checksums; `bounds/`; the harness `patches/diag_8e_8g.patch`
(with `build_diag2`, its tree on the base) for Phases 3 and 4; `patches/h1_timers.patch`, `patches/flexkeep.patch`;
every script under `scripts/` and `tools/`.

In short: the base builds and passes its gate in Release and Debug, every entry passes, and the PCG worker's raw
artifacts are identical at every team and run, so Phases 1 and 2 can be judged with `cmp`. The walk's bounds, the base
order's error against a double-precision oracle (a few 1e-6 of the largest element) and the shell statistics' team
behaviour (no float32 word differs at any team, although the double sums do) are frozen. The plane-value step is a
small share of the worker's accumulation (4 to 7 %), so moving it in the record changes little; beside copies of
itself the PCG walk slows less than gridding's insertion, refuting H2 here; and on this x86 machine the PCG walk takes
twice gridding's insertion time, a lead on the Dell gap that the Dell read must check.

### Phase 1, 2026-12-02 (dell2): the chunk in reading order and the bench record

Files changed:

- `src/main/volume/simple_reconstructor_pcg.f90`: the plane-value step `prepare_fused_planes` (a work-sharing loop
  across one plane, called by every thread of a region once per plane, so the team met once per plane) became
  `plane_values` (serial over one whole plane, the same expressions from the same operands) and `prepare_chunk` (one
  `parallel do` over the chunk's planes, `schedule(dynamic,1)`, a plane per task: no meeting inside a plane). The chunk's
  two arrays `wc(h,k,ib)` (complex) and `ac(h,k,ib)` (real) became one array of records `pv(3,k,h,ib)`: the weighted
  value's real and imaginary parts and `|T|^2`, k fastest, so the walk's inner loop over k reads consecutive memory;
  `range_layout`, `walk_range` and the per-particle reference loop `accumulate_rhs_density` read it (the reference loop
  prepares each plane in an `omp single`, its plane-value step no longer split across the team; it is the tester's and
  the benchmark's reference until Phase 3 deletes it, and its time is not judged). A timer around `prepare_chunk`, outside
  every region, adds to a new component `t_plane_values` (reset by `begin_reduction`), read by
  `get_plane_value_seconds`.
- `src/main/volume/simple_reconstructor_pcg_tester.f90`: `accumulate_fullrow` takes the new form; a new case
  `test_plane_value_records` (below).
- `src/main/strategies/parallelization/simple_rec3D_pcg_strategy.f90`: `accumulate_pcg_state_half` moves the
  reconstructor's plane-value seconds from the record's `rec3D accumulation` (`rt_accum`) to `rec3D particle preparation`
  (`rt_prep`) (decision 3; only when the record is written).
- `doc/policies/3D/refine3D_policy.md`, section 11.1: the paragraph on `REC3D_BENCH_PARTppp.txt` says which step each line
  holds for each backend.
- this note (rulings R8 and R9 recorded in decision 8 (a) and the gates of section 5, this entry, the status line).

Not changed, recorded for Phase 5: two sentences of `doc/policies/3D/reconstruct3D_pcg_policy.md` (its "Scatter
reproducibility" paragraph says that the team meets once per particle while it prepares a chunk's plane values, and
the next paragraph names `prepare_fused_planes`) are out of date until Phase 5 rewrites that section (the file is
Phase 5's in the file table).

**Bytes in the tester** (`unit_reconstruction suite=pcg_batch_accumulation`, 545 checks against 523 before). The new
case `test_plane_value_records` runs `prepare_chunk` on the suite's particles (boxes 16 and 32; CTF on, off and flipped;
weights with one of zero; a noise spectrum) at teams of one and four and compares every record word for word (`transfer`
to integers) with the base's plane-value expression, kept in the tester as `base_plane_values` (the old routine's loop
and statements). Zero differing words in every case. Planted controls, each shown to fail the comparison and kept in the
tester as negative assertions, not in the production path: the weighted value formed in another association order
(`conjg(t) * (y * sw)`), and `|T|^2` likewise (`cval * (cval * w) * inv_sig2`), each differs in some words in every CTF
case; the flipped CTF changes the records (so the flipped case is not the unflipped one). The existing cases (the walk
against the per-particle loop at teams of one and four, every forced range layout along both indices, chunks of 1, 3, 7
and all particles, two calls, the rule's own range counts; the complete accumulation at rounding-sensitive, grid and
random rotations in c1, c4 and d2) pass on the new records. The review of the diff by an independent agent found no
byte or OpenMP defect; its points on the strategy routine's header length and on separate planted controls were applied.

**Entries** (`keep/units_p1_release/`, `keep/units_p1_debug/`): the fast gate 15 of 15 in Release (11.4 s) and Debug
(38.3 s); in Release `unit_reconstruction` 25 groups, 2828 assertions (the base's 2806 plus the 22 new), also in reverse
suite order; `unit_heterogeneity` 5 and 179, also reversed; `pcg_recon` 15 stages, 65 checks (the base's count),
`pcg_frac_update` and `lib_reconstruction` (11, 4598) pass; in Debug (bounds checks) `unit_reconstruction` 25 groups,
2828 assertions, forward and reversed.

**Bytes in production** (`keep/scripts/p1_ident.sh`, the same command lines and seeds as Phase 0; comparison
`keep/scripts/ident_vs_base.py`, result `keep/ident_p1_vs_base.txt`): every case once on the new build (one thread on CPU 1
beside `flex_pca_blobs`, sixteen threads on CPUs 1-15 beside it; their times are not used), each file compared with
`filecmp` (byte for byte) against Phase 0's run of the same thread count, over the files Phase 0 found reproducing:
**136 of 136 identical**: both raw artifacts of the worker on the three sets at one and at sixteen threads and of both
parts of the distributed route, the 13 result files of `reconstruct3D` on the three sets at one and sixteen threads,
the 13 of the `refine3D refine=prob` iteration with extra poses (13,981 poses) at one and sixteen threads, and the 16 of
the distributed route on 6VXX. The worker passes of the record comparison below gave six more identical pairs of raw
artifacts (beta-galactosidase, sixteen threads).

**The bench record** (`keep/p1_record/`): the worker alone on beta-galactosidase at sixteen threads (CPUs 0-15), the base
install and the new frozen install (`keep/frozen/p1_new`) alternating base, new, new, base, base, new, each after ruling
R1's wait (loads at the starts 1.5 to 1.8):

| Build | rec3D particle preparation | rec3D accumulation | Sum | rec3D total |
| --- | --- | --- | --- | --- |
| base | 0.314, 0.321, 0.310 | 8.698, 8.709, 8.695 | 9.012, 9.030, 9.005 | 10.149, 10.147, 10.249 |
| new | 0.632, 0.640, 0.639 | 8.525, 8.412, 8.446 | 9.157, 9.052, 9.085 | 10.282, 10.175, 10.199 |

The plane-value step now stands under particle preparation: 0.322 s moved (the mean difference of the preparation
lines), and gridding's record books its plane preparation the same way. The two lines together take 9.098 s against the
base's 9.016 s (+0.9 %), the new runs spreading 1.2 % (9.052 to 9.157) and the base's 0.3 %.

**Rule 8 (a) before ruling R8 was read: an observation for the full table after Phase 4.** Ruling R8 (the maintainer,
during Phase 0) trims rule 8 (a) in Phases 1 to 3 to a reduced table; this phase began without reading it and started a
sweep of Phase 0's full table on the frozen new install (`keep/frozen/p1_new`, `keep/bench/p1/N`, after ruling R1's wait,
loads 1.0 to 2.0 at the starts). Its one-thread and two-thread invocations ran before the run was stopped; they are
reported as measured, not judged, as R8 directs. One thread: all 45 cells within their bounds, the new walk over the
base's mean of A and B 0.9985 as a geometric mean [0.990, 1.026]. Two threads (CPUs 0-1, the two performance cores at
their thermal limit): 15 of 45 cells above their bounds (up to 1.125, tilt 160 d2) and 8 below 0.97 (down to 0.921, top
160 c1), geometric mean 1.018; both builds chose the same ranges and lattice index in every cell, and some pairs of
cells swapped levels (uniform 256 c4 and d2: the base 7.14 and 7.67 s in both of its sweeps, the new build 7.67 and
7.12 s, and Phase 0's timer tree, the base code with timers, 7.48 and 7.47 s), so at two threads a cell's time inside a
long invocation moves by about 7 % with the build, as no single build shows between its own sweeps. Run one cell per
process with the builds interleaved, two such cells did not move: tilt 160 d2 base 1.689 s, new 1.695; top 256 d2 base
4.355, new 4.330 (`keep/bench/p1_diag_t2`, stopped with the run). Zero differing words in every row of both arms. A
change made during that diagnosis (the reference loop's plane values shared by the team per row again, for the
benchmark's sake) was taken out again under the ruling: the plan's decision 2 and phase notes make the plane-value step
a routine over one whole plane, and decision 5 deletes the reference loop in Phase 3. The code judged below is the one
every identity case and record pass above ran (its Release `simple_test_exec` is byte-identical to `keep/frozen/p1_new`).

**Rule 8 (a) on ruling R8's reduced table** (`keep/scripts/r8_table.sh`, judged by `keep/scripts/r8_judge.py`, results
`keep/bench/p1_r8/judge.txt`): `pcg_accum_bench suite=uniform box=256`, c1 and d2, teams 8 (CPUs 4-11) and 16 (CPUs
0-15), one cell per process, the base install (`keep/build_base`) and the new frozen install (`keep/frozen/p1_new`)
alternating within each pass and the order flipped from pass to pass, three passes, each invocation after ruling R1's
wait (loads at the cells' starts 0.4 to 2.1, the decay of the run's own preceding invocation; the other session's guarded
jobs kept stopped by the hold). The power failed during pass 3 (16:05); passes 1 and 2 were whole and stand, pass 3's
one finished invocation was set aside (`outage_p3_partial`) and pass 3 was taken again after the restart. The cell's
ratio is the median of the new build's three over the median of the base's three, against the bound Phase 0 froze:

| Point group | Team (CPUs) | Base, s | New, s | New / base | Per pass | Bound | Met |
| --- | --- | --- | --- | --- | --- | --- | --- |
| c1 | 8 (4-11) | 0.8738, 0.8760, 0.8689 | 0.8766, 0.8777, 0.8750 | 1.0032 | 1.0032, 1.0019, 1.0070 | 1.0300 | yes |
| d2 | 8 (4-11) | 3.0749, 3.0874, 3.0801 | 3.0917, 3.0706, 3.0740 | 0.9980 | 1.0055, 0.9946, 0.9980 | 1.0300 | yes |
| c1 | 16 (0-15) | 0.4720, 0.4711, 0.4728 | 0.4648, 0.4643, 0.4615 | 0.9838 | 0.9847, 0.9857, 0.9762 | 1.0300 | yes |
| d2 | 16 (0-15) | 1.6138, 1.6280, 1.6108 | 1.6574, 1.6500, 1.6132 | 1.0224 | 1.0270, 1.0135, 1.0015 | 1.0300 | yes |

All four cells meet their bounds; zero differing words in every row of both builds and arms. On sixteen threads the
walk is 1.6 % faster in c1 and 2.2 % slower in d2, where four symmetry copies make the deposit the larger share; on
eight efficiency cores both are level. H3 (reading a chunk in memory order and preparing it without a meeting per plane
is faster) is therefore not borne out beyond the plane-value step itself, which the worker's record shows at 0.32 s
against the base's 0.42 s inside its accumulation (Phase 0's H1 tree): the gain there is small and the deposit's cost
does not drop.

**`flex_pca_blobs`** (one thread, CPU 0, `SIMPLE_SEED=1`, the one-line `flexkeep.patch` applied to a scratch copy of
the new code, `keep/build_p1_flexkeep`; `keep/flex_p1/`). The first run (1,682 s, passed, `metrics.tsv` identical)
differed from Phase 0's run in 76 of the 1,170 files the base had reproduced. 75 of them differ only in the 8 bytes
of the particle-layout digest (a header field of `sigma2_state.bin`, its `.anchor` and the `state_weights` files) or in
the lines of `state_weights.txt` that carry it and its checksums: the digest hashes each particle's stack path, and the
test's fixture lives in a cache inside the build tree (`<SIMPLE_PATH>/test_runs/fixture_cache/...`), so a run from another
tree records another path; Phase 0's two runs shared one tree. The 76th is
`flex_init/1_refine3D_auto/flex_pca_probe_merged.txt`, two double values in their last digits: that stage runs at
twice `nthr` (two threads at `nthr=1`) and its probe and embedding loops add per-thread double sums under dynamic
schedules (`simple_flex_probe_fit_estep.f90`, `simple_flex_pca_embed.f90`), whose last bits vary from run to run; the
file's three siblings and the later stage's copy already differed between Phase 0's runs, and flex calls nothing of
`reconstructor_pcg`. A third run of the base code (`keep/build_diag2`, the base with the harness and `flexkeep.patch`,
from another tree path) differs from Phase 0's run in exactly the same 76 files, so the base does not reproduce that
probe file either: Phase 0's two runs agreed on it by chance. It is added to the excluded probe files, a correction of
Phase 0's list made with this evidence (decided under delegation). The run that decides (`keep/flex_p1/new_c`): the new
code from Phase 0's tree path (the scratch tree moved to `keep/build_diag` for the run; a symlink does not serve, the
fixture code resolves it): 1,169 of the 1,170 files identical to Phase 0's run, `metrics.tsv` among them; the only difference is that probe
file. Later phases compare the 1,169 (`keep/flex_base/flex_reproducing_sha256_a_p1.txt`) from that tree path
(`keep/scripts/p1_flex_samepath.sh`).

The power failed at about 16:05 and the machine restarted at 16:07; every job of the run ended. The repository's files,
this note's draft and the journal were checked whole (no truncated file, no NUL bytes), the Release `simple_test_exec`
byte-identical to the frozen install, the Debug tree's suite passing; the reduced table's pass 3 and the flex runs were
taken again as described. After the last edit the fast gate passed 15 of 15 on the Release and the Debug tree again
(`scratch/logs/p1_fastgate_{release,debug}_final.log`).

**Exit.**

| Exit item | Met by |
| --- | --- |
| 8 (a) on ruling R8's reduced table | 4 of 4 cells within their frozen bounds (new over base 0.984 to 1.022, bounds 1.03), above |
| 8 (b), bytes | zero differing words in every tester case (545 checks, Release and Debug) and in every benchmark row; 136 of 136 identity files and every record pass's raw artifacts identical to Phase 0's; `flex_pca_blobs` as above |
| `unit_reconstruction` in Release and Debug, also reversed | 25 groups, 2828 assertions in each of the four runs |
| The records against the base expression at teams 1 and 4, with a planted control | `test_plane_value_records`: zero differing words; both planted controls and the flipped CTF differ |
| The plane-value step under particle preparation in a worker's record | the record pairs: 0.32 s moved from accumulation to particle preparation; the two lines sum to 9.10 s against the base's 9.02 s |

Decisions taken under delegation: the record layout `pv(3,k,h,ib)` (the plan left it open); the chunk's planes under
`schedule(dynamic,1)`; the reference loop's plane prepared in an `omp single` (decision 2 makes the step a routine over
one whole plane; the loop goes in Phase 3); the stale lines of the PCG policy left to Phase 5; rule 8 (a) judged as
ruling R8 directs once it was read, the earlier full-table sweep reported as an observation; pass 3 of the reduced table
taken again after the power failure; the probe file added to `flex_pca_blobs`' exclusions with the base's own third run
as the evidence.

In short: the walk now reads its chunk as records in memory order and prepares whole planes without a meeting per plane,
with every byte of every output the base's; the worker's record books the plane-value step (about 0.32 s of 9 s on
beta-galactosidase at sixteen threads) as particle preparation, as gridding does. The walk's speed is level: within
its bounds in all four cells of the reduced table, 1.6 % faster in c1 and 2.2 % slower in d2 at sixteen threads.

### Phase 2, 2026-12-02 (dell2): accumulators over h >= 0

Files changed:

- `src/main/volume/simple_pcg_lattice.f90`: two components made by `new_lattice` and released by `kill_lattice`: `hlims`,
  the half accumulator's first-index bounds -(w - 1) to N + 1 (w the window's width, 3; N = `lims3(1,2)`), and `hrow`,
  over the wrap table's domain -N - 2 to N + 1, which sends a tap's h to its row: a tap the wrap table sends to -N (the
  wrapped Nyquist mate, h = -N and h = N) to row N, a tap whose wrapped h is at least -(w - 1) to that h, every other tap
  to the sink row N + 1. A new binding `fold_half_accum` lays rows 0 to N of a half accumulator where
  `fold_lattice_accum` lays the full lattice's rows 0 to N - 1 and its row -N, then transforms and crops as it does. The
  two range deposits (`scatter_window_pair_range`, which takes its rows from `hrow`, and
  `scatter_window_pair_nowrap_range`, which indexes h directly and serves only windows starting above the lowest h)
  take half accumulators. `scatter_plane`, `scatter_cube`, `fold_lattice_accum`, `scatter_window_pair` and
  `scatter_window_pair_nowrap` are unchanged.
- `src/main/volume/simple_reconstructor_pcg.f90`: `b_work` and `acc_work` are half accumulators, allocated so by
  `begin_reduction` (worker and master). The per-particle loop and the walk send a window that neither wraps nor starts
  at the lowest h to the direct deposit and every other window to the table's, in the order and with the weights they
  had (the loop's weights now come from the separable factors the walk uses, `apod_vecs_3d_fast`, the same words). Their
  readers: `end_accum` folds through `fold_half_and_ifft` (`fold_and_ifft` stays for the full-lattice operator);
  `update_lambda_from_density`, `build_ml_prior_from_density` and `finalize_density_accum` read rows 0 to N, the mate at
  N, without the wrap table; `pack_raw_slice` writes rows 0 to n - 1 (the record and the file format are unchanged:
  the mate is still the last entry); `add_raw_slice` adds the record's mate at `hrow` of the artifact's lowest h (row N
  for the same lattice, the sink for a smaller lattice's, whose mate the base added to a row nothing read);
  `regularize_finalized` checks the half bounds; `get_raw_accum` expands to the full lattice (the margin rows, rows 0 to
  N - 1, the mate at -N), so its callers in the testers, the benchmark and the high-level PCG test are unchanged.
- `src/main/volume/simple_reconstructor_pcg_tester.f90` and `src/main/volume/simple_pcg_lattice_tester.f90`: the cases
  below.
- this note (decision 4: the layout and the fold chosen, the two points the run could revise; this entry; the status line).

Not changed: `simple_rec3D_pcg_strategy.f90` (the raw density passes through as an allocatable and reaches only the
reconstructor's readers), `simple_pcg_halfset_tester.f90` and `simple_commanders_test_highlevel_recbench.f90` (both read
the accumulators through `get_raw_accum`, whose shape is the base's). Recorded for Phase 5: `reconstruct3D_pcg_policy.md`
still says the accumulators hold the mate at `lims3(1,1)` (its section on the fold, about lines 565-567). Recorded for the
report: after this phase `scatter_window_pair` and `scatter_window_pair_nowrap` have no caller outside the reconstructor's
tester, where they build the full-lattice reference (the plan keeps them unchanged; whether they stay public is a
question for skill `simple-dead-code` and the maintainer).

**Rule 8 (c), memory** (`keep/patches/p2_roundtrip.patch`, the scratch harness's `ACC_DIAG=sizes`, `keep/p2_rt/sizes.log`):
each half accumulator against the base's full one, elements of `B` (and the same of `D`):

| Box | N | New | Base | New / base | Bound (N + 2w) / (2N + 1) | B and D, MiB new / base |
| --- | --- | --- | --- | --- | --- | --- |
| 96 | 96 | 3,686,400 | 7,114,752 | 0.5181 | 0.5285 | 42.2 / 81.4 |
| 160 | 160 | 16,793,600 | 32,870,400 | 0.5109 | 0.5171 | 192.2 / 376.2 |
| 256 | 256 | 68,157,440 | 134,479,872 | 0.5068 | 0.5107 | 780.0 / 1,539.0 |

The rows are N + 4 against 2N + 1: within the bound at every box.

**The worker's peak resident size** (`/usr/bin/time`, the identity runs, KiB, base (Phase 0, run a) against new):

| Set (box) | One thread | Sixteen threads |
| --- | --- | --- |
| 6VXX (192) | 958,820 -> 634,008 (0.661) | 968,156 -> 642,436 (0.663) |
| streptavidin (128) | 562,184 -> 474,012 (0.843) | 573,576 -> 477,376 (0.832) |
| beta-galactosidase (256) | 2,740,336 -> 1,963,084 (0.716) | 2,756,376 -> 1,979,296 (0.718) |

The two parts of the distributed route on 6VXX: 955,692 -> 629,720 and 953,804 -> 628,172 (0.658). The drops at one
thread (317, 86 and 759 MiB) are the halves the accumulators shed (319, 94 and 759 MiB by the counts). `reconstruct3D` in
one process: 6VXX 2,170,676 -> 2,005,224 at one thread, at sixteen 2,276,108 inside the base's own spread (2,244,020 and
2,270,332); streptavidin 695,960 -> 646,660 and 830,056 -> 803,988; beta-galactosidase 4,982,156 -> 4,527,292 and
5,206,216 -> 5,039,412.

**Bytes in the tester** (`unit_reconstruction`, suites `pcg_batch_accumulation` 575 checks against Phase 1's 545 and
`pcg_lattice` 25 against 19). The full-lattice reference (`accumulate_fullrow`: the base's accumulation on the full
lattice from the shared full-lattice scatters, in the base's order per element) and the comparison (`differing_words`:
every kept row, the margin rows, rows 0 to N - 1 and the mate, `transfer` to integers) were rewritten for the new shape;
every existing case (the walk against the loop at teams 1 and 4, every forced range layout, the chunk cuts, the complete
accumulation at rounding-sensitive, grid and random rotations in c1, c4 and d2) passes on half accumulators. New:

- `test_half_edges` (box 32, in-plane rotations of 0 to 38 degrees, c1 and d2): the fixture is checked to reach every edge
  (non-wrapping windows starting at the lowest h, wrapping windows below it and past the highest h, windows across h = 0);
  the per-particle loop, the walk at both lattice indices and the rule's own ranges at teams 1 and 4 against the
  reference: zero differing words. Planted control, kept as a negative assertion in the tester: the reference with the
  low end's taps on the mate row given weight zero (the mate row's contributions from the low end dropped) differs. The
  raw artifact written from the accumulators and reduced into a second operator (`write_raw_accum`, `begin_reduction`,
  `add_raw_accum`) gives the reference's words on the rows it carries (the reference's mate row checked nonzero); control:
  that operator with its mate row dropped differs.
- `test_raw_nested_mate`: a box-16 artifact added with weight 0.75 into a box-32 reduction (the same field of view) lands on
  its rows 0 to 15 word for word and its mate on no row a reader takes; control: that mate added to the larger mate row
  differs.
- the lattice's `test_half_accum`: the bounds; the table checked by its property, not its branches (every tap reaching a
  row 0 to N - 1 lands on it, the wrapped lowest h on the mate row, every other tap off rows 0 to N; control: the highest h
  sent to row N - 1 is a fault); `fold_half_accum` of a half accumulator equals `fold_lattice_accum` of the full one word
  for word at teams of 1, 11, 16 and 24, twice each (control: without the mate row it differs).

The review of the diff by an independent agent found no byte, shape, lifecycle or OpenMP defect; its points were applied
(two comments the change made false; a control that drops only the low end's mate contributions where it had dropped
whole windows; the table's property check; the two artifact cases), except the two recorded above.

**Entries** (`keep/units_p2_release/`, `keep/units_p2_debug/`): the fast gate 15 of 15 in Release and Debug; in Release
`unit_reconstruction` 25 groups, 2854 assertions, also in reverse suite order; `unit_heterogeneity` 5 and 179, also
reversed; `pcg_recon` 15 stages, 65 checks (the base's count); `pcg_frac_update` and `lib_reconstruction` (11, 4598) pass;
in Debug (bounds checks) `unit_reconstruction` 25 groups and 2854 assertions forward and reversed. These ran before the
review's tester additions; the two suites then pass with 575 and 25 checks in Release and Debug, and after the last
edit the fast gate passed 15 of 15 on the Release tree (10.4 s) and the Debug tree (39.6 s).

**Bytes in production** (`keep/scripts/p1_ident.sh` on the new build, the command lines and seeds of Phase 0; comparison
`keep/scripts/ident_vs_base.py`, `keep/ident_p2_vs_base.txt`): **136 of 136 files identical** to Phase 0's: both raw
artifacts of the worker on the three sets at one and sixteen threads and of both parts of the distributed route, the 13
result files of `reconstruct3D` on the three sets at one and sixteen threads, the 13 of the `refine3D refine=prob`
iteration with extra poses at one and sixteen threads, and the 16 of the distributed route on 6VXX (the new master
reducing the new workers' artifacts). The runs used the install made before the review's edits; the final install's
production executables (`simple_exec`, `simple_private_exec`) are byte-identical to it (the review changed comments and
the tester only). The worker passes of the record below gave six more identical pairs.

**A base artifact adds into the new build** (the scratch harness `ACC_DIAG=roundtrip`, `keep/p2_rt/`): the base's raw
artifacts of Phase 0 read by the new build (`begin_reduction`, `add_raw_accum` in part order) and written again
(`write_raw_accum`): the six single-part artifacts (the three sets, both halves) come back byte-identical (`cmp`); the two
parts of the distributed route on 6VXX, summed, equal the float32 sum of the base's records in part order word for word
(`keep/scripts/p2_rawsum.py`; 56,918,016 words of `B` and 28,459,008 of `D` per half, none differing; 702 and 970 nonzero
mate entries, and the check with the mates dropped differs).

**`flex_pca_blobs`** (one thread, CPU 0, `SIMPLE_SEED=1`, the new code with `flexkeep.patch` in a scratch copy moved to
Phase 0's tree path for the run, `keep/scripts/p2_flex_samepath.sh`; `keep/flex_p2/new`, 1,780 s, passed): **1,169 of the
1,169** files Phase 1 found the base to reproduce are identical to Phase 0's run (checksums), `metrics.tsv` among them.

**The bench record** (`keep/p2_record/`): the worker alone on beta-galactosidase at sixteen threads (CPUs 0-15), the base
install (`keep/build_base`) and the new frozen install (`keep/frozen/p2_new`) alternating base, new, new, base, base, new,
each after ruling R1's wait (loads at the starts 1.4 to 2.0); all twelve raw artifacts identical to Phase 0's. The record's
lines, s, and the peak resident size:

| Build | Particle preparation | Accumulator set-up | Accumulation | Partial write | Total | Peak resident, KiB |
| --- | --- | --- | --- | --- | --- | --- |
| base | 0.318, 0.323, 0.311 | 0.610, 0.612, 0.610 | 8.693, 8.712, 8.603 | 0.224, 0.222, 0.223 | 10.051, 10.065, 9.965 | 2,756,016 to 2,756,516 |
| new | 0.634, 0.625, 0.633 | 0.514, 0.513, 0.511 | 7.850, 7.973, 7.919 | 0.241, 0.241, 0.240 | 9.434, 9.559, 9.501 | 1,979,420 to 1,980,852 |

The plane-value step stands under particle preparation since Phase 1 (0.31 s moved). In the means: the set-up (zeroing the
accumulators) 0.611 -> 0.513 s (-16 %); the accumulation 8.669 -> 7.914 s (-8.7 %), with preparation 8.987 -> 8.545 s
(-4.9 %); the partial write 0.223 -> 0.241 s (+18 ms); the total 10.027 -> 9.498 s (-5.3 %); the peak resident size
2.82 -> 2.03 GB (-28 %).

**Rule 8 (a) on ruling R8's reduced table** (`keep/scripts/r8_table.sh`, judged by `keep/scripts/r8_judge.py`, results
`keep/bench/p2_r8/judge.txt`): `pcg_accum_bench suite=uniform box=256`, c1 and d2, teams 8 (CPUs 4-11) and 16 (CPUs
0-15), one cell per process, the base install (`keep/build_base`) and the new frozen install (`keep/frozen/p2_new`)
alternating within each pass and the order flipped from pass to pass, three passes, each invocation after ruling R1's wait
(loads at the cells' starts 1.18 to 1.97; the other session's guarded jobs kept stopped by the hold). The cell's ratio is
the median of the new build's three over the median of the base's three, against the bound Phase 0 froze:

| Point group | Team (CPUs) | Base, s | New, s | New / base | Per pass | Bound | Met |
| --- | --- | --- | --- | --- | --- | --- | --- |
| c1 | 8 (4-11) | 0.8720, 0.8681, 0.8711 | 0.8211, 0.8223, 0.8235 | 0.9440 | 0.9416, 0.9472, 0.9453 | 1.0300 | yes |
| d2 | 8 (4-11) | 3.0648, 3.0682, 3.0731 | 2.8606, 2.8521, 2.8551 | 0.9305 | 0.9334, 0.9296, 0.9290 | 1.0300 | yes |
| c1 | 16 (0-15) | 0.4682, 0.4693, 0.4663 | 0.4370, 0.4348, 0.4359 | 0.9310 | 0.9334, 0.9264, 0.9347 | 1.0300 | yes |
| d2 | 16 (0-15) | 1.6041, 1.6116, 1.5975 | 1.5205, 1.5277, 1.5287 | 0.9524 | 0.9479, 0.9479, 0.9569 | 1.0300 | yes |

All four cells meet their bounds, the walk 4.8 to 7.0 % faster than the base's; zero differing words in every row of both
builds and arms. Each invocation compares its warm and seven timed rounds of both arms with the one-thread reference, so
the parallel regions this phase changed ran 48 rounds at sixteen threads and 48 at eight, bit for bit, as section 7's
stress asks.

**Exit.**

| Exit item | Met by |
| --- | --- |
| 8 (a) on ruling R8's reduced table | 4 of 4 cells within their frozen bounds (new over base 0.931 to 0.952, bounds 1.03), above |
| 8 (b), bytes | zero differing words in every tester case (575 and 25 checks, Release and Debug) and every benchmark row; 136 of 136 identity files and the record passes' twelve raw artifacts identical to Phase 0's |
| 8 (c), memory | each accumulator 0.518, 0.511 and 0.507 of the base's elements at boxes 96, 160 and 256, within (N + 2w) / (2N + 1) = 0.529, 0.517 and 0.511 |
| The raw artifacts of the identity cases identical to the base's | the 16 raw artifacts among the 136 files (the worker on the three sets at one and sixteen threads, both parts of the distributed route) |
| A base artifact adds into the new build with identical sums | six base artifacts read and written back byte-identical; the two parts' sum the float32 sum of the base's records word for word |
| `lib_reconstruction` and `unit_heterogeneity` pass | 11 groups, 4598 assertions; 5 groups, 179 assertions, forward and reversed |
| `pcg_recon` and `pcg_frac_update` pass | 15 stages, 65 checks (the base's count); passes |
| `flex_pca_blobs` identical at one thread wherever the base reproduced | 1,169 of 1,169 files |
| The distributed identity case identical | its 16 files and both parts' raw artifacts |
| The worker's peak resident size on each set beside the base's | 0.661 and 0.663 (6VXX), 0.843 and 0.832 (streptavidin), 0.716 and 0.718 (beta-galactosidase) at one and sixteen threads, above |
| `unit_reconstruction` | 25 groups, 2854 assertions in Release and Debug, forward and reversed; the fast gate 15 of 15 on the final trees |

Decisions taken under delegation: the half layout (margin rows, mate at N, a sink row) and its table, and the lattice's
own fold of a half accumulator (decision 4's revisable points, recorded there); `get_raw_accum` kept on the full lattice so
that no caller outside the file table changes; the review's suggestion to retire the pair scatters left to the report; the
identity cases taken on the install made before the review's edits, the final install's production executables shown
byte-identical to it rather than the cases run again.

In short: the worker's two accumulators keep the rows h >= 0, the mate and four rows more instead of the whole padded
lattice, half its elements (0.507 at box 256), and every byte of every output is the base's. The worker's peak resident
size drops by 16 to 34 % (759 MiB on beta-galactosidase), the walk is 5 to 7 % faster in every cell of the reduced table, and
the worker's accumulation on beta-galactosidase at sixteen threads 8.7 % faster.

### Phase 3, 2026-12-02 (dell2): one order for the walk

Files changed:

- `src/main/volume/simple_reconstructor_pcg.f90`: `walk_range` makes one sweep per particle and symmetry copy: the rows
  ascending in h, the samples ascending in k, a wrapping window in its place (decision 5). A range visits the samples
  whose windows reach it without wrapping along its index (`range_k_interval`, as before) and, if it holds one of the
  `w - 1` layers at either end of the lattice, also the rows' rim, the only samples whose windows can wrap
  (`rim_row_start`: |k| below its value cannot wrap); the up to three k-segments of a row are visited in ascending k,
  each sample once. A wrapping window is deposited when one of its layers along the range's index, through the wrap
  table, lies in the range. Every element therefore receives its additions in the order particle, symmetry copy, h, k,
  whatever the ranges, the team and the chunk. Deleted: the per-particle loop `accumulate_rhs_density` (and with it the
  module's last use of `omp_get_num_threads`), the per-thread odd-slab buffers of `accumulate_walk`, and
  `accumulate_batch`'s optional `nranges` with its `nranges=0` branch. The range count is unchanged: one range per
  thread (decision 6 below).
- `src/main/volume/simple_pcg_lattice.f90`: the slab helpers `slab_count`, `slab_planes` and `slab_k_range` and the comment
  describing slab ownership deleted; the range-ownership comment reworded. `scatter_plane`, `scatter_rim`,
  `scatter_cube`, `fold_lattice_accum` and the pair scatters are unchanged.
- `src/main/volume/simple_reconstructor_pcg_tester.f90`: the reference and the cases below.
- `src/main/commanders/test/simple_commanders_test_highlevel_recbench.f90` and its help in
  `src/main/ui/simple_test/simple_test_ui_highlevel.f90`: `pcg_accum_bench` loses its `plane` arm; its one-thread
  reference is now the walk itself.
- `doc/policies/test_environment_policy.md`: the benchmark's row (one arm, compared with the walk at one thread).
- this note (decision 6's verdict, this entry, the status line).

Not changed: `simple_reconstructor_tester.f90` (the gridding tester; its "slab" names are the gridding reconstructor's
own, as Phase 0 found, so it needed nothing), `simple_rec3D_pcg_strategy.f90`. Stale until Phase 5:
`doc/policies/3D/reconstruct3D_pcg_policy.md` (the slab order, `nranges=0`, `slab_k_range`, about lines 515-536).
For the report (skills are not edited by the run): `.github/skills/simple-main-volume/SKILL.md` still names
`accumulate_rhs_density`, `nranges=0` and "the walk against the per-particle loop".

**The compiler probe** (skill `simple-dead-code`, `scripts/probe_entity_users.py` on a scratch copy of the code before
the deletions and its Release build with tests, both deleted afterwards; the probe's outputs in `keep/probe_p3/`): `apply`
of `reconstructor_pcg%accumulate_rhs_density`, `simple_pcg_lattice:slab_count`, `simple_pcg_lattice:slab_planes` and
`simple_pcg_lattice:slab_k_range`, accepting `simple_reconstructor_pcg.f90` (whose deleted loop was the helpers' one
user): the build passed (`classify`: no compile errors), so no other file in production or tests referenced them; then
`restore`. `rg` finds no `accumulate_rhs_density`, `slab_k_range`, `slab_planes` or `nranges=0` in `src/`, and no
`slab_count` as a word (the substring appears only in the gridding tester's own local `slab_counts`).

**Bytes in the tester** (`unit_reconstruction suite=pcg_batch_accumulation`, 1,198 checks against Phase 2's 575;
`pcg_lattice` 25). The reference is the complete accumulation on the full lattice in the new order (`accumulate_fullrow`:
serially, the shared full-lattice scatters, every row and sample ascending, wrapping windows in place); the comparison
covers every row the half accumulator keeps, word for word. Rule 8 (d) in the tester, zero differing words in every case:
every range count from one range to one layer per range (32 at box 16) along both lattice indices, the teams of one to
four and chunks of 1, 3 and all particles in turn; six forced layouts with thin ranges at the ends and in the middle
along both indices at every team (1, 2, 3, 4), boxes 16 and 32, c1 and d2, CTF on and off; the rule's own range count
and set counts of 1 and 3, the batch in two calls, the rule per chunk of three; the complete accumulation at rotations
where rounding decides a window's layer, on 90-degree grids and random, in c1, c4 and d2; the lattice's edges; the raw
artifact written and reduced. A new assertion shows that the fixtures exercise the end ranges' rim: in c1, c4 and d2 some
windows reach the first layer of each index only by wrapping. Planted controls, each shown to fail its comparison and
kept in the tester as negative assertions (none is in the code path that ships): the base's three-pass order (even
slabs, odd slabs, wrapping windows) differs from the walk in c1, c4 and d2 (the comparison sees the order); a range
boundary moved by one layer without its deposits (the walk's two ranges called one by one with layer b left out; the same
calls without the gap give the reference) differs along both indices; the batch in reverse differs. The independent
review of the diff found no defect in the visit (every sample whose window reaches a range visited once, in order) or in
the choice of deposit; its points (two comments the deletion made false, the rim coverage assertion, three comment nits)
were applied.

**Rule 8 (d) in the benchmark** (`keep/bench/p3_8d/`, checked by `keep/scripts/p3_check_8d.sh`): `pcg_accum_bench` of
the new build at teams 1, 2, 4, 8, 12 and 16 on Phase 0's core sets, every fixture, box and point group (45 cells per
team, one timed round after the warm one): every round of every cell has zero differing words of `B` and of `D` against
the walk at one thread (one range), 270 rows, with the rule's one range per thread at each team.

**Rule 8 (e): rounding against the double-precision oracle** (Phase 0's harness, `keep/patches/diag_8e_8g.patch`, ported
to the new code: the plane values from Phase 1's records, which hold the old routine's words, and the accumulators read
through `get_raw_accum`, since Phase 2 holds them as halves; the port is `keep/patches/p3_diag_8e.patch`, tree
`keep/build_p3_diag`, judge `keep/scripts/p3_judge_8e.py`). The port was validated on Phase 2's code, whose bytes are the
base's: it reproduces the frozen base errors in all 30 cells exactly (`keep/p3_diag/judge_8e_oracle_validate_p2.txt`).
The new order (`keep/p3_diag/judge_8e.txt`): **30 of 30 cells within their frozen bounds** (2 times the base's error):
the independent-oracle error of `B` at most 1.036 times the base's and of `D` at most 1.029 times (cube 96 c4 and
side 96 d2); the summation-only error 0.888 to 1.087 times the base's for `B` and 1.000 to 1.030 for `D`. The new order
rounds as well as the old. Planted control: the walk dropping one window in ten thousand (`keep/patches/
p3_control_drop_window.patch`) fails every cell, the error of `B` reaching up to 54,488 times the base's
(`keep/p3_diag/judge_8e_oracle_control_drop.txt`); it was then removed from the harness tree.

**Rule 8 (f), production.** `pcg_recon` 15 stages, 65 checks (the base's count) and `pcg_frac_update` pass
(`keep/units_p3_release/`), as do `lib_reconstruction` (11 groups, 4598 assertions), `unit_heterogeneity` (5, 179, both
orders), `unit_reconstruction` in Release and Debug, both orders, and the fast gate (15 of 15) on both trees.
`reconstruct3D rec_backend=pcg` on the three sets with `SIMPLE_SEED=1` at one and at sixteen threads (the identity
cases' command lines, on an install made before the review's comment edits, whose production code is the final one's
apart from comments; `keep/scripts/p3_fsc_8f.py`, `keep/p3_8f_rec3d.txt`): the resolutions at FSC
0.5 and 0.143 are the base's on all six runs (5.31 and 4.38 Å on 6VXX, 3.61 and 3.05 on streptavidin, 5.02 and 4.03 on
beta-galactosidase; `RESOLUTION_STATE01` is byte-identical); the FSC between the base's and the new merged map
(`simple_exec prg=fsc`, the run's mask diameter) is 1 in single precision in every shell up to the base's FSC 0.143 shell
(58, 46 and 82 shells), its lowest value over the whole curve 0.9999980 (6VXX at sixteen threads). Outputs that differ in
bytes (`keep/ident_p3_vs_base.txt`, 91 of the 136 files the identity cases compare): every raw artifact; the eight maps
and `fsc_state01.bin` of each `reconstruct3D` run (the noise spectra, the support, the resolution file and the
completion flag are identical); the same nine of the distributed route; in the `refine3D refine=prob` iteration the five
maps and the FSC (its reprojection models, noise spectra, support, resolution, statistics and picture are identical).
`simulated_workflow suite=6vxx` (solve2D and solve3D with PCG in every stage, one thread, the entry's own seed;
`keep/simwf_p3/`): the frozen base and the new build fail the same gates, the base by more: the map's correlation with
the truth 0.549 (base) and 0.594 (new), its FSC 0.143 resolution against the truth 41.6 and 31.2 Å, the median pair-pose
error 69.8 and 64.4 degrees (floor 15) with 0.2 and 0.6 % of the pairs within 5 degrees; 68 of 73 particles matched in
both, docking correlations 0.835 and 0.841 (mirrored 0.667 and 0.907). The entry is a robustness profile (one or two
misses in twenty runs are normal); here the base misses as well, so this run shows no breakage by the new order.
Two more draws of each build (`seed_offset=1` and `2`, side by side on four single cores; `keep/simwf_p3/*_s1`, `*_s2`)
fail the same way: the base in all three of its runs, so the entry fails at this base on dell2 whatever the order
(another session on this machine saw the same pose error of about 64 degrees). Seed offsets 0, 1 and 2, base against new:

| Gate (floor) | Base | New |
| --- | --- | --- |
| map's correlation with the truth (0.8) | 0.549, 0.490, 0.465 | 0.594, 0.533, 0.499 |
| FSC 0.143 resolution against the truth, Å (6) | 41.6, 62.4, 83.2 | 31.2, 49.9, 41.6 |
| median pair-pose error, degrees (15) | 69.8, 71.5, 76.0 | 64.4, 70.2, 68.3 |
| docking correlation, direct | 0.835, 0.701, 0.750 | 0.841, 0.816, 0.792 |

The new order is not worse on any draw; the entry's failure at the base is a finding for the maintainer, outside this
plan.

**The deposit's form** (decision 5; `objdump -d` of the Release object, `-O3 -march=native`, gfortran 15.2;
`keep/asm_p3/`): per tap the weight is `wx(i) * (wy(j) * wz(k))`, two single-precision multiplies; the density's update
is one fused multiply-add, `D = fma(w, d, D)` (`vfmadd213ss`), in both range deposits; the right-hand side's is not
fused: each component of `w * b` is formed as gfortran's complex product with the weight's zero imaginary part (a fused
multiply with the exact zero term, so the rounded product for finite values) and then added in a separate instruction
(`vaddss`, or `vaddps` on the two components): two roundings. A device that reproduces these bytes must fuse the density's
update and not the right-hand side's. No flag was changed.

**Decision 6, the range count by protocol** (after the order was in; ruling R10). One scratch tree holds every
candidate (`keep/patches/p3_layout_arms.patch`: the benchmark's arms `r1`, `r2`, `r4` and `r8` are the walk with 1, 2, 4
and 8 ranges per thread, contiguous blocks per thread under the static schedule, alternating within each round of one
process with their order rotated from round to round), so the candidates share each process and its heat, as decision 9
asks where one build holds both arms. `keep/scripts/p3_layout.sh`: every fixture, boxes 96, 160 and 256, c1 and d2 (one
invocation each), teams 4 (CPUs 0-3), 8 (4-11) and 16 (0-15), a warm round and three timed rounds per arm, ruling R1's
wait before each invocation (loads at the starts 1.57 to 1.91), the order of the teams and point groups rotated from pass
to pass; judged by `keep/scripts/p3_layout_judge.py` (a cell's time is the median over the passes of each invocation's
median; each cell against the bound Phase 0 froze for it). After the first pass showed every candidate slower, the
maintainer ruled (R10) that the protocol ends after its second pass; the second pass was completed (its sixteen-thread
d2 invocation, cut by the stop, was taken again) and passes 3 to 6 and the neighbour condition were not taken, because
no candidate met the rule on the two passes (`keep/bench/p3_layout/judge.txt`, `per_pass.txt`, `misses_by_team.txt`).
Geometric means over the 90 cells against one range per thread, zero differing words in every row:

| Ranges per thread | Both passes | Pass 1 | Pass 2 | Team 4 | Team 8 | Team 16 | Cells above their bound (4 / 8 / 16 threads) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 0.3741 s | 0.3746 s | 0.3735 s | 1 | 1 | 1 | - |
| 2 | 1.0469 | 1.0445 | 1.0493 | 0.9809 | 1.0362 | 1.1289 | 51 (8 / 16 / 27) |
| 4 | 1.1688 | 1.1663 | 1.1714 | 1.0074 | 1.1879 | 1.3344 | 68 (14 / 24 / 30) |
| 8 | 1.4263 | 1.4234 | 1.4292 | 1.1533 | 1.4590 | 1.7243 | 75 (15 / 30 / 30) |

By box the two-range candidate costs 1.119 (96), 1.015 (160) and 1.011 (256) times one range per thread; only at four
threads on the performance cores is it faster (0.981 as a geometric mean, single cells from 0.836 to 1.130). **One range
per thread stays**: no candidate is 3 % below it and every one loses in many cells. H6 (more ranges than threads pay
when workers share a machine) was not tested beside neighbours (R10); within one process more ranges only cost, the
more the more threads and the smaller the box, which the sweep costs below explain: the extra ranges re-evaluate the
locations of samples whose windows fall into their neighbours. Recorded by ruling R5; no code was changed for it.

**Decision 6's costs per candidate** (an instrumented scratch tree, `keep/patches/p3_layout_counts_over_arms.patch` over
the protocol's tree; the trees were deleted afterwards, their patches kept; one invocation per team at box 256, every fixture, c1 and d2, after ruling R1's wait;
`keep/bench/p3_layc/counts.txt` by `keep/scripts/p3_counts.py`). The layout (the histogram of the chunk's samples by
layer and the bisection) takes about 1 % of the walk for every candidate (medians 0.9 to 1.6 %). What grows with the
range count is each range's sweep: a range evaluates the location of every sample in its rows' k-intervals, of which
only those whose window reaches it deposit, so the samples evaluated per deposited window grow from 2.1 to 2.5 at one
range per thread to 2.9 to 4.6 at eight. Against one range per thread (medians over the cells):

| Team | 2 per thread | 4 per thread | 8 per thread |
| --- | --- | --- | --- |
| 4 | 8 ranges, 1.08 times the evaluations | 16 ranges, 1.24 | 27 to 32 ranges, 1.55 |
| 8 | 16, 1.14 | 32, 1.43 | 63 to 64, 1.98 |
| 16 | 32, 1.25 | 63 to 64, 1.74 | 67 to 128, 2.70 |

(At eight ranges per thread the layout cannot always cut as many ranges: the heaviest single layer bounds a range's
cost.)

**Rule 8 (a) on ruling R8's reduced table** (`keep/scripts/r8_table.sh`, judged by `keep/scripts/r8_judge.py`,
`keep/bench/p3_r8/judge.txt`): `pcg_accum_bench suite=uniform box=256`, c1 and d2, teams 8 (CPUs 4-11) and 16 (CPUs
0-15), one cell per process, the base install (`keep/build_base`) and the new frozen install (`keep/frozen/p3_new`)
alternating within each pass and the order flipped from pass to pass, three passes, each invocation after ruling R1's
wait (loads at the cells' starts 1.29 to 1.99, the decay of the run's own preceding invocation). The new build's
benchmark runs only the walk; the base's alternates its two arms within each round, as when Phase 0 froze the bounds.

| Point group | Team (CPUs) | Base, s | New, s | New / base | Per pass | Bound | Met |
| --- | --- | --- | --- | --- | --- | --- | --- |
| c1 | 8 (4-11) | 0.8701, 0.8732, 0.8717 | 0.7169, 0.7137, 0.7163 | 0.8217 | 0.8240, 0.8173, 0.8217 | 1.0300 | yes |
| d2 | 8 (4-11) | 3.0661, 3.0588, 3.0777 | 2.4312, 2.4327, 2.4391 | 0.7934 | 0.7929, 0.7953, 0.7925 | 1.0300 | yes |
| c1 | 16 (0-15) | 0.4696, 0.4671, 0.4675 | 0.3928, 0.3918, 0.3934 | 0.8402 | 0.8364, 0.8388, 0.8416 | 1.0300 | yes |
| d2 | 16 (0-15) | 1.5884, 1.5996, 1.6013 | 1.3385, 1.3274, 1.3250 | 0.8298 | 0.8426, 0.8298, 0.8275 | 1.0300 | yes |

All four cells meet their bounds with zero differing words in every row: against the base the walk is 18 % (c1) and
21 % (d2) faster on the eight efficiency cores and 16 % and 17 % faster on all sixteen (Phase 2's walk was 5 to 7 %
faster in the same cells, so one order of its own adds about 11 to 15 %). H5 (one order makes the walk a few percent
faster) holds with more than a few. The per-thread buffers the old order needed are gone with it: 20 bytes per plane sample
and thread, (2 R + 1)^2 samples for a native radius R, 21 MB at box 256 on sixteen threads and 9 MB at box 240 on eight
(the maintainer's PorF workers).

**Exit.**

| Exit item | Met by |
| --- | --- |
| 8 (a) on ruling R8's reduced table | 4 of 4 cells within their frozen bounds, new over base 0.79 to 0.84 (bounds 1.03), above |
| 8 (d), bytes independent of the team, the ranges and the chunk | tester: every range count from 1 to 32 along both indices, teams 1 to 4, chunks of 1, 3 and all, zero differing words (1,198 checks, Release and Debug); benchmark: teams 1, 2, 4, 8, 12 and 16, 270 rows, zero differing words |
| 8 (e), rounding against the double-precision oracle | 30 of 30 cells within 2 times the base's error (at most 1.036 times for `B`, 1.029 for `D`) |
| 8 (f), production | `pcg_recon` 15 stages, 65 checks; `pcg_frac_update`, `lib_reconstruction`, `unit_heterogeneity` pass; `reconstruct3D` on three sets at 1 and 16 threads: resolutions the base's, base-new FSC 1 in single precision up to the FSC 0.143 shell; the outputs that differ in bytes listed; `simulated_workflow` fails on three draws of each build, the base as the new |
| Three planted controls shown to fail | a range boundary moved by one layer without its deposits (tester); one window in ten thousand dropped (rule 8 (e), every cell fails); the base's three-pass order (tester) |
| The compiler probe for each deleted entity | `accumulate_rhs_density`, `slab_count`, `slab_planes`, `slab_k_range`: no reference outside their modules (`keep/probe_p3/`) |
| `rg` finds none of the deleted names in `src/` | none of `accumulate_rhs_density`, `slab_k_range`, `slab_planes`, `nranges=0`, nor `slab_count` as a word |
| Decision 6's table and verdict | above: on two passes (R10) one range per thread stays |

Decisions taken under delegation: the end ranges' rim visited as a union of up to three
k-segments in ascending k, and a wrapping window taken when one of its wrapped layers lies in the range (the plan left the
form open); the tester's teams raised to one to four everywhere (`TW_TEAMS`); the planted controls of the order and of the
range boundary kept in the tester as negative assertions (as in Phases 1 and 2), the dropped-window control in the scratch
harness only; Phase 0's harness ported to the new layouts (and validated on Phase 2's code) rather than rewritten; the
benchmark's reference taken from the walk at one thread; rule 8 (a) judged on ruling R8's reduced table, although the
phase notes name Phase 0's full table (R8 reserves that for after Phase 4); decision 6's candidates measured as four arms
of one process in one scratch tree rather than one tree each, with three timed rounds per arm; the identity cases taken on
the install before the review's comment edits, the final install's production code shown to be the same apart from
comments; `simulated_workflow` taken for both builds with two more seed offsets after the base's own run failed.

In short: the walk now adds every element's contributions in one order of its own (particle, symmetry copy, row,
sample), so `B` and `D` no longer depend on the team, the range count or the chunk, which the tester and the benchmark
show word for word at every team. The per-particle loop, its buffers, the `nranges=0` route, the benchmark's second arm
and the lattice's slab helpers are gone. The new order rounds as well as the old against a double-precision oracle
(within 1.04 times the base's error), the maps keep the base's resolutions with a base-to-new FSC of 1 up to the FSC
0.143 shell, and the walk is 16 to 21 % faster than the base on the reduced table. More ranges per thread only cost, so
one range per thread stays (judged on two passes by ruling R10). `simulated_workflow` fails at this base on dell2, the
base as much as the new build.

### Phase 4, 2026-12-02 (dell2): the shell statistics in one order

Files changed:

- `src/main/volume/simple_reconstructor_pcg.f90`: the three sets of shell sums of the density `D` that `end_accum` forms (the
  data scale's in `update_lambda_from_density`, the ML prior's in `build_ml_prior_from_density`, the density floor's in the
  first pass of `finalize_density_accum`) come from one routine, `density_shell_sums`, which forms them in double as
  before but in one order at every team (decision 7): `layer_shell_sums` sums each layer of the third index into its own
  partials, one thread per layer in memory order (a parallel loop over the layers), and the layers are then added in
  ascending order; the counts are integers. Each statistic keeps its bins, its value tests (the data scale's invalid-value
  stop, raised after the region as before; the others over positive values only) and its shell range; three sweeps, as
  before (decision 7 allowed one sweep for two of them and did not require it). The per-thread partial arrays and their
  thread-order reduction are gone.
- `src/main/volume/simple_reconstructor_pcg_tester.f90`: the case below.
- this note (this entry, the status line).

Not changed: the PCG solve, the kernel and everything downstream of the shell sums; the accumulation (Phase 4 leaves `B`
and `D` as Phase 3 made them).

**Bytes in the tester** (`unit_reconstruction suite=pcg_batch_accumulation`, 1,211 checks against Phase 3's 1,198, Release
and Debug). The new case `test_shell_statistics` (box 32, d2, the suite's particles): the three sets of double shell sums
and their counts are the same words at teams 1, 2, 3 and 4 (`transfer` to integers), and so are the four statistics
`end_accum` forms from the same raw `B` and `D` (the data scale, the real-space diagonal, the ML prior and the
preconditioner). Planted control, kept as a negative assertion: the layers' sums added per block of contiguous layers, as
a static team of four would, then the blocks in order, differ from the ascending order (3 words in Release, 2 in Debug, at
this small box; a sum of single-precision values in double is often exact). The float32 statistics alone would not show
the old order (Phase 0 found them identical at every team), so the comparison that guards the order is the one of the
double sums. The independent review of the diff found no defect; its points (the data scale's bins bounded by the shell
count passed, an unknown statistic refused before the region, a dummy no longer named like an intrinsic, the tester's
header) were applied.

**Rule 8 (g) by hand** (a scratch harness on the final code, `keep/patches/p4_diag_8g.patch` over the repository's tester,
tree `keep/build_p4_diag`; the base harness of Phase 0 extended by `keep/patches/p4_base_raw8g.patch`; comparator
`keep/scripts/p4_cmp_stats.py`; results in `keep/p4_diag/`):

- *Teams.* On the sixteen fixtures of Phase 0 (the frozen one, uniform at box 256 in c1, and every fixture at box 160 in
  c1, c4 and d2; 500 planes each, the new walk's `B` and `D`), at teams 1, 2, 4, 8, 12 and 16 on CPUs 0-15: no word of
  the data scale, the real-space diagonal, the ML prior (67,371,008 elements at box 256), the preconditioner or the
  three sets of double shell sums differs from team 1 in any of the 96 rows (`teams_summary.txt`). The planted control,
  the layers added in thread order at each team's static blocks, differs from the ascending order in 67 of the 80 rows at
  two or more threads (at four threads 236 words on the frozen fixture; none on uniform 160 in c4 and d2, whose sums are
  exact in any order).
- *Against the base at one thread.* To judge Phase 4's change apart from Phase 3's (which changed `D`), the base
  harness wrote the frozen fixture's raw artifact with the base walk and the base's four statistics at one thread; the
  new build reduced that artifact and finalized it at one and at sixteen threads (`cmp_8g_base.txt`): the data scale
  (`422DB1AE`) and the real-space diagonal (`3F84F287`) are the words Phase 0 froze, and no element of the ML prior or the
  preconditioner differs from the base's: 0 units in the last place against the frozen tolerance of one. With the new
  walk's own `D` the frozen fixture gives the same two words as well.

**Rule 8 (f), production** (`keep/units_p4_release/`, `keep/units_p4_debug/`): `pcg_recon` 15 stages, 65 checks (the base's
count), and `pcg_frac_update` pass, as do `lib_reconstruction` (11 groups, 4598 assertions), `unit_heterogeneity` (5, 179,
both orders), `unit_reconstruction` (25 groups, 3500 assertions in Release and Debug, both orders) and the fast gate (15
of 15) on both trees. `reconstruct3D rec_backend=pcg` on the three sets with `SIMPLE_SEED=1` at one and at sixteen
threads (the identity cases on `keep/frozen/p4_new`; `keep/p4_8f_rec3d.txt`, `keep/ident_p4_vs_base.txt`): the resolutions
at FSC 0.5 and 0.143 are the base's on all six runs, and the FSC between the base's and the new merged map is 1 in single
precision up to the base's FSC 0.143 shell (lowest over the whole curve 0.9999980, 6VXX at sixteen threads); against the
base the same 91 of the 136 compared files differ in bytes as after Phase 3. Against Phase 3 (the checksums of every map,
raw artifact, noise spectrum and reprojection model, `keep/ident_p3_raw_sha256.txt` and `keep/ident_p4_raw_sha256.txt`):
92 of 98 files are identical and the 6 that differ are the project files, which differ between any two runs (excluded
since Phase 0). On these data the new order of the shell sums changes no output byte: the statistics round to the same
single-precision words.

**Rule 8 (a), the full table (rulings R8 and R9), cut short.** One sweep of Phase 0's table was taken after the code
was in (the frozen base build against the new build, 270 cells, one invocation each; `keep/bench/p4_full`): 0 differing
words in every row; new over base as geometric means per team:

| Team (CPUs) | new / base: geometric mean [lowest, highest] | box 96 | box 160 | box 256 | cells within bound |
| --- | --- | --- | --- | --- | --- |
| 1 (0) | 0.881 [0.799, 0.957] | 0.895 | 0.890 | 0.857 | 45 of 45 |
| 2 (0-1) | 0.909 [0.813, 1.086] | 0.948 | 0.905 | 0.877 | 42 of 45 |
| 4 (0-3) | 0.881 [0.777, 1.055] | 0.898 | 0.893 | 0.854 | 44 of 45 |
| 8 (4-11) | 0.856 [0.777, 0.902] | 0.874 | 0.881 | 0.816 | 45 of 45 |
| 12 (0-11) | 0.878 [0.790, 1.185] | 0.913 | 0.887 | 0.836 | 40 of 45 |
| 16 (0-15) | 0.849 [0.747, 0.900] | 0.846 | 0.864 | 0.837 | 45 of 45 |

Nine cells were above their bound on that single invocation, all at box 96 or 160 and at teams 2, 4 and 12 (cube 96 c1
1.037, tilt 96 c1 1.086 and tilt 96 c4 1.075 at team 2; tilt 160 d2 1.055 at team 4; side 96 c4 1.145, side 96 d2 1.097,
top 96 c4 1.185, top 96 d2 1.182 and top 160 d2 1.139 at team 12). Rule 8 (a) judges a cell within 5 % of its bound on
the median of three invocations; that remeasure of the 18 such cells had started when the run was stopped, so these
nine are not judged. By ruling R9 a miss there is reported and is not a stop. In Phase 1 the two-thread cells showed
levels of about 7 % that depended on the build and did not reproduce one cell per process.

**Exit.**

| Exit item | Met by |
| --- | --- |
| 8 (f), production | `pcg_recon` 15 stages, 65 checks; `pcg_frac_update`, `lib_reconstruction`, `unit_heterogeneity` pass; `reconstruct3D` on three sets at 1 and 16 threads: resolutions the base's, base-new FSC 1 in single precision up to the FSC 0.143 shell; no output byte changed against Phase 3 |
| 8 (g), statistics identical at teams 1, 2, 4, 8, 12, 16 | 16 fixtures: no word of the data scale, the real-space diagonal, the prior, the preconditioner or the double shell sums differs between teams |
| 8 (g), against the base at one thread within the frozen tolerance (1 ulp) | on the base's own raw `D`: 0 ulp in every element of the four statistics |
| A tester case at teams 1 and 4 with a planted control | `test_shell_statistics`: the double shell sums and the four statistics word for word at teams 1 to 4; the layers added in thread order differ |
| 8 (a) on the full table (R8, R9) | not judged: one sweep, 261 of 270 cells within bound on a single invocation, geometric means 0.85 to 0.91 per team; the remeasure was cut by the stop |

Decisions taken under delegation: the three statistics keep one sweep of `D` each (decision 7 allowed one sweep for
two of them and did not require it).

In short: the three sets of shell sums of `D` are formed in one order at every team. On every fixture and data set
tried no output byte changed, because the statistics already rounded to the same single-precision words; what the
phase buys is that this no longer rests on that rounding.

### Stop and port, 2026-12-03 (the M5 Ultra)

**The stop.** The maintainer asked for the run to be stopped at a natural point so that the work could be synchronised
with master, which had moved to PCG as the only reconstruction (`f2d47c6ac`, "Reconstruct by PCG only; FLEX on the PCG
lattice": gridding deleted, FLEX on the PCG lattice, the PCG files and names renamed). The run was stopped at 01:03 EST
in Phase 4, with the code of Phases 1 to 4 in and through their byte and precision rules (the entries above). Not done
by the run: the remeasure of the full table's cells near their bound (Phase 4, above), Phase 5, and therefore no
report: this Progress section is the record. The run's diffs against `39369941b` are kept outside the repository
(`~/src/agent_runs/runs/acc_walk/result/`), and its directory on dell2 keeps the frozen builds and checksums.

**The port** (the preparing session, in the working tree at `f2d47c6ac`, nothing committed). Master's changes to the
run's files are names and almost nothing else, so both the run's base and the run's result were first renamed with
master's map (`reconstructor_pcg` to `reconstructor`, `pcg_lattice` to `rec_lattice`, `pcg_fft_measured`,
`PCG_RAW_*`, `PCG_ACC_CHUNK_BYTES`, `PCG_OP_*` and the like to their `REC_`/`rec_` names, `pcgop` to `recop`) and then
merged three ways:

- `src/main/volume/simple_reconstructor.f90`, `simple_reconstructor_tester.f90`, `simple_rec_lattice.f90`,
  `simple_rec_lattice_tester.f90`: after the merge each is the run's file under the name map, line for line, except
  that `PCG_RHO_SAMPLED_FRAC` (0.1) is imported from `simple_pcg_solver` as on master instead of declared locally. One
  conflict (an import line).
- `src/main/strategies/parallelization/simple_rec3D_exec.f90` (the former `simple_rec3D_pcg_strategy.f90`): the
  run's nine lines in `accumulate_rec_state_half`, which move the plane-value seconds from accumulation to
  preparation in the bench record.
- `src/main/commanders/test/simple_commanders_test_highlevel_recbench.f90` and
  `src/main/ui/simple_test/simple_test_ui_highlevel.f90`: written by hand on master's versions, which no longer hold
  `rec_insert_bench`: `rec3D_accum_bench` loses its `plane` arm and compares with the walk at one thread.
- No other user of what changed: the range deposits whose dummy bounds follow the half accumulators are called only
  by the reconstructor; `flex_coupled_op` and `wave_projector` extend `rec_lattice` with accumulators of their own
  and the unchanged `fold_lattice_accum`; `simple_frozen_accum.f90` and the master reach the accumulators through the
  raw artifact's routines, whose format is unchanged, and hold the raw density of `end_accum` only to hand it back.
- Documents (Phase 5's part, written at the port): `doc/policies/3D/reconstruct3D_policy.md` (the walk's order and
  the deposit's form as what a device reproduces, the plane-value step, the range count measured and not used, the
  half accumulators, the shell statistics in one order, the tester's cases), `doc/policies/3D/refine3D_policy.md`
  section 11.1 (the bench record), `doc/policies/test_environment_policy.md` and `doc/algorithms/reconstruction.md`
  (the benchmark's one arm), `doc/implementation_notes/README.md`, and the status line of
  `doc/refactoring_notes/completed/pcg_only_reconstruction.md`, whose Part D, Phase 15 (one order for the walk) this
  delivers. Not written: the decision log and the backend overview under `completed/` (decision 13 keeps this note
  in `planned/` until the PorF numbers are in).

**Checks on the M5 Ultra** (Release, the existing `build/`, foreign load between 4 and 32 throughout):

- `make -C build -j14`, exit 0. Fast gate: 15 of 15.
- `unit_reconstruction`: 24 groups, 3251 assertions, all pass (master has one group fewer than the run's base, the
  gridding reconstructor's). `unit_heterogeneity`: 5 groups, 177 assertions, all pass. `rec3D_frac_update` passes.
- Bytes, `rec3D_accum_bench`: every fixture at box 96 in c1 and d2 at teams 1, 2, 4, 8, 12 and 16, and uniform at
  box 256 in d2 at ten threads: 63 rows, 0 differing words of `B` and `D` against the walk at one thread.
- Time, decision 12 (new at most 1.05 times the base as a geometric mean at ten threads): uniform at boxes 160 and
  256 in c1 and d2, the base's walk (`pcg_accum_bench` of a build of `eef2daff1`) and the port alternating, three
  invocations each, medians: 0.86, 0.92, 0.89 and 1.02 of the base, geometric mean 0.92. Met, on a loaded machine:
  read the cells as rough.
- `rec3D_solve`: 62 checks pass and one fails, `dot_line_partial_rel_err` (3.6e-9 against a floor of 2.2e-9). The
  stage draws its own random vectors and does not touch the accumulation; the build of `eef2daff1` fails it on this
  machine with the same number, and dell2 passes it. Not from this work: the floor does not hold on Apple silicon.
- `lib_reconstruction`: 9 of 11 groups pass; the 12 failed assertions of the other two are all "default plot
  retained", after "rendering failed" warnings: this machine has no `gnuplot` or `gs` on the path.
- Not repeated on the Mac: the identity cases on real data and `flex_pca_blobs` (the run took them on dell2 at the
  old base; the ported code is the same code).

**Left.** The maintainer's PorF run with this tree and its base (decision 13); the skill lines below, proposed and
not applied; in `pcg_only_reconstruction.md`, Part D's Phases 13 and 14 (FLEX's accumulations by range). See "Closed" below
for where each went.

Proposed for `.github/skills/simple-main-volume/SKILL.md` (not applied): the bullet on `accumulate_batch` to say
that the walk has one order of its own (particle, symmetry copy, row, sample), that its bytes do not depend on the
team, the range count or the chunk, that the tester's `accumulate_fullrow` is its reference and that the
accumulators are half accumulators (`hlims`, `hrow`); and the `rec3D_accum_bench` bullet to say one arm, compared with
the walk at one thread.

### Closed, 2026-12-03 (the M5 Ultra)

The maintainer cannot reach the machine at work from here and asked for the documents to be closed and for what is
left to be extracted into one plan he launches there. Done by the preparing session, nothing committed by it:

- This note moved from `planned/` to `completed/` with its report (`pcg_worker_accumulation_report.md`, written at
  the close from this Progress; the run wrote none). Decision 13 kept the note in `planned/` until the PorF numbers
  were in: that read is now Phase 0 of `planned/accumulation_x86.md`, which writes its table back here.
- The decision log has the dated entry and the backend overview's cost section the present state (decision 13's
  "not written" above is thereby done, without the PorF numbers).
- `doc/refactoring_notes/completed/pcg_only_reconstruction.md` and its report moved to `completed/` as well: its
  Part D is delivered here (Phase 15) or taken over by the new plan (Phases 13, 14, 16).
- Left, with its owner: the Dell read, the walk's remaining gap on x86 (Phase 0's profile above) and FLEX's
  accumulations by range: `planned/accumulation_x86.md`. The skill lines above: applied on 2026-12-03 on the maintainer's word
  (that plan's decision 12).
  mlx-fortran's toy following the new order (decision 15): its own catch-up plan. `rec3D_solve`'s
  `dot_line_partial_rel_err` floor on Apple silicon and `simulated_workflow suite=6vxx` on the base: reported to
  the maintainer, in no plan.
