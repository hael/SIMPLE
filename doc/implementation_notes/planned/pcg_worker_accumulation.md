# The PCG worker's accumulation: less memory, one order, sums that do not depend on the team

Status, 2026-12-02: planned; decisions 1 to 15 ruled by the maintainer ("As recommended"); not launched.
Base: `eef2daff1` (every premise below was read there; the launch copies the checkout and Phase 0 records the
base it got).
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
   accumulator beside them if it needs one.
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
   (*guessed*) below it as a geometric mean; else one range per thread stays.
7. **The shell statistics in one order (Phase 4).** The three sets of shell sums of `end_accum` are formed in
   double as today, each lattice layer (third index) summed by one thread in memory order and the layers added
   in ascending order, so the result is the same at every team. They stay on the host: `D` is accumulated
   there. Recommended. Alternative: leave them, and mlx-fortran keeps its declared difference (its catch-up
   plan's decision 5).
8. **Acceptance (carried, decision 9, restated).** (a) No loss: in every benchmark cell the new time is at
   most (1 + max(0.03, 2 x spread)) times the base's, the spread being the base's between two sweeps, frozen
   in Phase 0 (0.03 *guessed*); a cell within 5 % of its bound is judged on the median of three invocations.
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
    takes what it finds.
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
| 1 | identical | 8 (a), 8 (b); `unit_reconstruction` |
| 2 | identical (the accumulators' shape changes) | 8 (a), 8 (b), 8 (c); `unit_reconstruction`, `lib_reconstruction`, `unit_heterogeneity` |
| 3 | rounding changes (PCG `B`, `D`) | 8 (a), 8 (d), 8 (e), 8 (f); decision 6's rule; `simulated_workflow suite=6vxx` |
| 4 | rounding changes (three shell statistics) | 8 (f), 8 (g) |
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
