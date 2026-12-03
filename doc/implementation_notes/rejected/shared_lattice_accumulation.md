# One walk for the lattice accumulations

Status, 2026-12-02: **superseded before launch** by `completed/pcg_worker_accumulation.md` (class: superseded). The
maintainer's goal became to remove `rec_backend=gridding` and to take the PCG to a GPU, so the phases that
invested in gridding (2) and in flex on the gridding container (1, 3) were closed, and Phase 4 went on as that
plan's Phase 3. Nothing of this note was built or run. The text below is as ruled on 2026-12-01.

Status, 2026-12-02 (`doc/refactoring_notes/completed/pcg_only_reconstruction.md`): gridding is removed and FLEX
moves onto the PCG lattice. Decisions 3, 4, 5 and 7a, Phase 2 and every gridding case below are void. That plan's
Part D (its decision 31) reads decisions 2, 6, 7 and 8 to 14 as its specification.

Status, 2026-12-01: planned. Decisions 1 to 14 ruled as recommended by the maintainer on 2026-12-01
("As recommended"); amendment 7a (a premise corrected after the ruling) ruled in the same day ("Yes, include
it"); not launched.
Base: `5cab4f524` (every premise below was checked there with `rg`; the launch commit must also hold the move of
the two batch-threading notes to `completed/`, in the working tree on 2026-12-01). The launch copies the checkout
and Phase 0 records the base it got.
Supersedes: none. Takes up the follow-ups named in section 7 of
`completed/batch_threaded_plane_insertion_report.md` (run `rec_slabs`) and of
`completed/pcg_batch_accumulation_report.md` (run `pcg_slabs`).
Depends on: the gridding batch insertion, `7c54d3599` (validated: yes); the PCG batch walk, `d1354c82f`
(validated: yes, dell2 and the M5 Ultra).

Terms. An *accumulation* adds each sample of a particle's Fourier plane to a 3D lattice through a window of
3 x 3 x 3 lattice points (the Kaiser-Bessel window), once per symmetry copy. A *team* is the threads of a parallel
region; a *meeting* is a point where the team waits for its slowest thread. *Ownership by range*: each thread owns
a contiguous range of layers of the lattice for a whole batch and adds only the window taps inside it, so no
meeting falls inside the batch. *Colouring*: the rows of one plane are swept in `stride` passes, rows of one pass
far enough apart that their windows are disjoint, with a meeting after each pass. A *reference* is the routine
whose bytes a faster routine must reproduce word for word.

## 1. Why

SIMPLE has six routines that do this accumulation, on three threading designs:

| Routine | Owner and user | Threading | Reference of |
| --- | --- | --- | --- |
| `insert_plane_oversamp` | `simple_reconstructor`; gridding, one plane | colouring within the plane | the gridding batch |
| `insert_planes_batch` (`insert_planes_slabs`) | `simple_reconstructor`; gridding, a batch | ownership by slab: equal thickness, two per thread, dynamic schedule; a batch whose heaviest slab is estimated above 1.5 thread shares, and a team of one, take the per-plane loop | |
| `insert_planes_multi` | `simple_reconstructor`; flex's M-step, every batch under both backends (the gridding sums) | colouring within each record | |
| `accumulate_walk` | `simple_reconstructor_pcg`; PCG, a batch | ownership by range: equal estimated work, one per thread, static; no fallback | |
| `accumulate_rhs_density` | `simple_reconstructor_pcg`; reached only with `nranges=0` (tester, benchmark) | slabs within each particle, 1 + 3 x symmetry copies meetings per particle | the PCG walk |
| `flex_pcg_t%accumulate`, `%accumulate_rhs` | `simple_flex_pca_pcg`; flex's PCG M-step (the default) | colouring within each record, a serial pass for the wrapping rim; four scatter routines of its own | |
| `scatter_plane`, `scatter_cube` | `simple_pcg_lattice`; the wave gradient, the matrix-free reference | colouring, serial rim | |

Measured so far. Moving from a per-plane or per-particle design to ownership across the batch gave: gridding,
0.40 to 0.62 of the stage's time at sixteen threads on dell2 and 0.18 of the loop's time at ten threads on the M5
Ultra; PCG, 0.49 of the loop's time at sixteen threads on dell2 and 0.62 at ten on the M5 Ultra, 0.42 to 0.69 of
the stage with the two changes beside it. Flex's M-step and the wave gradient still meet the team `stride` times
per plane and symmetry copy and have never been timed alone. The PCG walk carries per-thread buffers and a
second sweep per particle only to replay the old loop's order, and the old loop (74 lines) stays in the
production module as a reference that production never runs.

Hypotheses, each with the measurement that tests it (none is a floor):

- H1. Flex's PCG M-step spends a meaningful share of a probe-EM iteration in its two accumulations, and
  ownership by range removes most of the waiting there. Test: Phase 0's timers (decision 6).
- H2. With one order per element chosen for the walk itself, the PCG walk is a few percent faster and the old
  loop and its slab helpers can be deleted. Test: Phase 4's benchmark against the base build.
- H3. Gridding gains nothing on dell2 from the walk's layout. Test: already measured, see below.

### What the premise check changed

1. **Equal work was already measured for gridding, and did not pay on dell2.** `rec_slabs` (report section 6):
   with two slabs per thread 0.2 % faster than equal thickness, with one per thread 1.2 % slower; equal work wins
   on the P cores (2 to 3 %) and the E cores (3 to 12 %) and loses on all sixteen (4 to 21 %), because on three
   kinds of core equal work is not equal time and the histogram has a fixed cost. An estimate given to the
   maintainer on 2026-12-01 ("about 5 %", from the PCG protocol by analogy) is withdrawn. What is still
   unmeasured for gridding: a fallback test on the partition itself (on `cube` the equal-work partition's heaviest
   slab holds 0.51 to 1.15 thread shares where the estimate says 1.76 to 2.73), and the M5 Ultra.
2. Flex's default M-step is PCG (`rec_backend`, commander default `pcg`, `maxits_pcg=4`). Under PCG a batch
   runs six accumulations (`mstep_accumulate_batch` in `simple_flex_pca_mstep.f90`): `insert_planes_multi` for
   each half, always, then `flex_pcg_t%accumulate` and `%accumulate_rhs` for each half. (Corrected 2026-12-01
   after the ruling: the note first said `insert_planes_multi` served only `maxits_pcg <= 0`.)
3. `simple_reconstructor` imports neither `simple_pcg_lattice` nor any module shared with the PCG reconstructor:
   the two layouts and the two k-interval rules are separate code (gridding's inline in `insert_planes_slabs`,
   double precision, one sample of margin; PCG's `row_k_interval`, single precision, a margin from the rounding).
4. The wave layer is unfinished (`planned/wave_model_summary.md`: refinement coupling remains).
5. `slab_count`, `slab_planes` and `slab_k_range` of `simple_pcg_lattice` are used by
   `simple_reconstructor_pcg.f90` and the two reconstructor testers only.

## 2. Contract

1. Phases 1 to 3 change no byte: every accumulator of every routine in the table is the base's word for word, at
   every team, batch, weight, symmetry and CTF setting.
2. Phase 4 changes the rounding of the PCG accumulators `B` and `D` and nothing else: the set of deposited
   windows, their weights and their values are the base's; only the order in which an element receives them
   changes. After Phase 4 the bytes are again independent of the team and of the range count.
3. Gridding's accumulators are the base's word for word in every phase.
4. Off state: a batch that a rule sends to a reference loop runs no line of the new code.
5. No parameter, no command-line key, no change of a file format. Public signatures keep their required
   arguments; `accumulate_batch` loses its optional `nranges` only in Phase 4.

## 3. Decisions and rulings

Proposed 2026-12-01 and ruled as recommended by the maintainer the same day ("As recommended"). Numbers marked
*guessed* stay guesses; the run reports what they did and does not tune them. Amendment 7a was ruled in
the same day ("Yes, include it").

1. **Scope.** Four deliverables in this order: the shared layout module (Phase 1), the gridding fallback test
   (Phase 2), flex's M-step accumulations by range (Phase 3, only if decision 6 lets it; scope by 7 and 7a), one order for the PCG walk and
   the removal of the old loop (Phase 4). Recommended as written. Alternative: stop after Phase 3 and plan
   Phase 4 later, when the walk has aged; then no byte of any output changes in this run.
2. **The shared module** is `src/main/volume/simple_lattice_ranges.f90`, stateless free procedures: the
   contiguous partition of a per-layer load into at most `nr` ranges with the lightest heaviest range, for the
   second and the third lattice index, and the lighter index (today the second half of `range_layout`); the
   equal-thickness partition to a layer (today inline in `insert_planes_batch`); the heaviest range's load over
   a thread's share. Each owner fills its own load histogram, because the lattices differ. Not shared: the
   innermost deposits (one numerator and density on the expanded native lattice, a pair on the padded lattice,
   packed pairs for flex); a deposit behind a type-bound call is not inlined.
3. **The k-interval rules stay per lattice.** Gridding's rule already holds every window the exact test accepts
   (ruling R8's probe of `pcg_slabs`: 0 of 150 cases differ from the complete accumulation). That probe becomes a
   permanent case of `simple_reconstructor_tester.f90` beside the PCG tester's `test_complete_accumulation`.
4. **Gridding keeps equal thickness** (two slabs per thread, dynamic), on `rec_slabs`' measurement. The
   candidate is its fallback only: today's estimate (`REC_SLAB_MAX_LOAD` = 1.5 on a closed form) against a test
   on the partition's own histogram with L = 1.5, 2 and 3 (*guessed*, the values of `pcg_slabs` decision 6).
   Six alternating passes over teams 4, 8 and 16, boxes 96, 160 and 256, all five fixtures. Adopted: the
   candidate with the lowest geometric mean that meets the no-loss bound (decision 9 (a)) in every cell and is
   at least 3 % (*guessed*) below today's mean on the cells that today take the per-plane loop; else nothing
   changes in gridding but the partition arithmetic's home.
5. **The team-of-one fallback of gridding stays** (`REC_SLAB_MIN_THR` = 2): slabs at one thread were 4 to 7 %
   slower in every cell (`rec_slabs`).
6. **Premise check for flex, in Phase 0.** A scratch build with timers splits a probe-EM iteration of
   `flex_pca` into E-step, the accumulations, the solve and the rest, at sixteen threads; the three
   accumulation routines of premise 2 are timed separately. If the three together (amendment 7a) are under
   15 % (*guessed*) of the iteration, Phase 3 is skipped and the profile reported; that is a success of the
   plan, not a deviation.
7. **Flex's scope** is the PCG M-step (`flex_pcg_t%accumulate`, `%accumulate_rhs`). The walk owns ranges for a
   batch of records and replays today's order restricted to each range: per record and symmetry copy the
   colours in order, the rows of a colour ascending, then the wrapping windows. The replaced routines move
   into the tester submodule as the reference; production keeps one routine. `insert_planes_multi` is not in
   this plan.
   - **7a, ruled in 2026-12-01 ("Yes, include it").** The ruling on 7 rested on the wrong premise that
     `insert_planes_multi` does not run under PCG. It runs in every batch. `insert_planes_multi`
     joins Phase 3 on the same terms (ranges for the batch, today's coloured order replayed in each range, the
     coloured routine kept in `simple_reconstructor_tester.f90` as the reference, word for word), and decision
     6's 15 % applies to the three routines together.
8. **One order for the PCG walk (Phase 4).** Per chunk the particles in order; per particle the symmetry copies
   in order; per copy the rows ascending in `h`, the samples ascending in `k`; a wrapping window in its place in
   that sweep through the wrapping deposit; taps inside the thread's range only. One sweep per copy, no
   per-thread buffers. `accumulate_rhs_density`, the `nranges=0` branch, the benchmark's `plane` arm and the
   lattice's slab helpers are deleted after the compiler probe of skill `simple-dead-code` shows no other user.
   The tester's complete accumulation (`accumulate_fullrow`), put into the same order, becomes the reference.
9. **Acceptance.** (a) No loss, Phases 1 to 3: in every benchmark cell the new time is at most
   (1 + max(0.03, 2 x spread)) times the base's, the spread being the base's between two sweeps, frozen in
   Phase 0 (0.03 *guessed*); a cell within 5 % of its bound is judged on the median of three invocations.
   (b) Bytes, Phases 1 to 3: 0 differing words in every benchmark row and every tester case; every output of
   the production cases that the base reproduces is identical. (c) Phase 4, bytes: the walk's accumulators are
   identical at teams 1, 2, 4, 8, 12 and 16 and at every range count from one to one layer per range.
   (d) Phase 4, rounding, by `doc/policies/precision_validation_policy.md` section 2: an oracle that
   accumulates in double from the same planes; per fixture the largest error of `B` and of `D` relative to the
   largest magnitude is at most 2 times (*guessed*) the base order's error, both frozen in Phase 0 before the
   new order exists. (e) Phase 4, production: `test=pcg_recon` passes every stage with the base's count of
   checks (65 in `pcg_slabs`, recounted in Phase 0) and `test=pcg_frac_update` passes; for
   `reconstruct3D rec_backend=pcg` on the three sets the resolution at FSC 0.143 and 0.5 is the base's to the
   printed digits and the FSC between the base's and the new merged map is at least 0.9999 (*guessed*) in every
   shell up to the FSC 0.143 shell; the outputs that differ in bytes are listed. (f) Phase 4, time: no loss
   against the base walk by rule (a), judged across the two builds; the gain is reported.
10. **Benchmarks.** `rec_insert_bench` and `pcg_accum_bench` as they are (boxes 96, 160, 256; c1, c4, d2; 500
    planes; teams of 1, 2 and 4 on the P cores, 8 on the E cores, 12 and 16 mixed, pinned with `taskset`, two
    sweeps). Phase 3 adds one measure-only entry in the same file, `simple_test_exec test=flex_mstep_bench`, with
    the same fixtures and row format, arms `colour` (the tester's reference) and `range`. In Phase 4
    `pcg_accum_bench` keeps one arm and compares its words with the walk at one thread.
11. **Where.** dell2 under arun, run name `acc_walk`, on the precedent of `pcg_slabs`, whose kept inputs it
    reads (`~/agent_runs/pcg_slabs/scratch/keep`, `/data2`; both read only). The Dell is not used. The load is
    recorded with every timing; a timing taken while a load that is not the run's own is above 2 is retaken
    after waiting up to 30 minutes; a machine that stays loaded is a stop. Master is not frozen and the run
    does not sync; the result is merged by hand.
12. **Data.** Streptavidin (d2, box 128, 6,821 particles), beta-galactosidase (d2, box 256, 2,756 particles) and
    the simulated 6VXX set (c3, box 192), as in `pcg_slabs`, with `SIMPLE_SEED=1`. Flex: `test=flex_pca_blobs`
    (its fixture) at sixteen threads. A real flex set is the maintainer's to name before the launch; without
    one, decision 6's verdict is labelled a lead, not a finding.
13. **A Mac read precedes any commit**: the unit suites, the three benchmarks at 1, 2, 4, 10 and 20 threads at
    boxes 160 and 256 in c1 and d2, two sweeps with a load sampler, and `reconstruct3D` with both backends on
    the simulated set, base against new, read from the bench records. Kept if the bytes rules (b) and (c) hold
    there and the new time is at most 1.05 times (*guessed*) the base's as a geometric mean at ten threads for
    each benchmark. No gain floor: the last one, derived from another routine, was missed by a change that was
    faster in every cell.
14. **Not adopted: the tighter k-interval margin** of `pcg_slabs` (`m = ceiling(tol/|b|)`). It speeds up the
    old loop only, which Phase 4 deletes.

Defaults taken without a question: the module's and the entry's names; the run's name; six passes; the fixtures.

## 4. Not in this plan

- The wave gradient (`scatter_plane`, `scatter_cube`) and `simple_wave_projector.f90`: the layer is unfinished.
- `insert_plane_oversamp` (the reference of the gridding batch and the path of every other caller); flex's
  solve and E-step.
- Any change to gridding's order, layout or bytes beyond decision 4's fallback test.
- The 2D class sums (`stack_accumulate_fplane`), the PCG solve, the raw artifacts, the trailing chains.
- Skills: the report proposes lines, the run applies none.
- Out of bounds: every file not in the file table; `~/agent_runs/pcg_slabs`, `~/agent_runs/rec_slabs`, `/data2`.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | builds, fast gate, every case twice on the base |
| 1 | identical | 9 (a), 9 (b); `unit_reconstruction` |
| 2 | identical; a new tester case | 9 (a), 9 (b); decision 4's adoption rule; planted control for the new case |
| 3 | identical | decision 6 first; 9 (a), 9 (b); `unit_heterogeneity`, `unit_reconstruction`, `flex_pca_blobs` |
| 4 | rounding changes (PCG `B`, `D`) | 9 (c) to 9 (f); `pcg_recon`; `simulated_workflow suite=6vxx` |
| 5 | documents | fast gate on the final tree |

## 6. Acceptance

Every number is in decision 9, tagged. Frozen in Phase 0, with a checksum in Progress, before any edit: the
no-loss bounds per cell of the three benchmarks (the flex bounds in Phase 3, on its reference arm, before the
range arm is judged), and the base order's oracle errors of decision 9 (d). Identity cases, each run twice on the
base first: `reconstruct3D` with `rec_backend=gridding` and `pcg` on the three sets at 1 and 16 threads; the
distributed route on 6VXX (`nparts=2`); one `refine3D refine=prob` iteration with extra poses on streptavidin;
`flex_pca_blobs` at one thread. An output the base does not reproduce is excluded in Phase 0 and never later.
Never rerun until it passes: a change that cannot be made identical is restored and recorded.

Reported, not gated: the stage times from the bench records (`rec3D accumulation`, `rec3D accumulator set-up`,
`rec3D partial write`, the assembly's common section), new over base, three runs each way, interleaved; the
thread-seconds waited in flex's M-step before and after; the lines removed. No map is judged by eye here.

## 7. Common rules and stop conditions

- No new parameter. No floor, tolerance or assertion relaxed. A file gets its row in the file table before it
  is edited. Timings are pinned with `taskset` and carry the load. Scratch stays under the run's directory.
- Parallel regions follow skill `simple-modern-fortran` (OpenMP): no allocation, string or module state inside,
  work arrays sized by the team read just before the region, errors raised after it; each new region gets a
  tester case that forces a team and compares with the serial result, and is stressed by hand at sixteen
  threads, twenty repeats, bit for bit.
- Stop: a bound or floor that would have to move; a file outside the table; a base that fails its own identity
  case twice; a fixed decision the code contradicts; the machine loaded beyond ruling for 30 minutes.
- A decision whose rule builds nothing (4 not adopted, 6 skipping Phase 3) is recorded in Progress, not a stop.
- If a byte check fails because the base routine is wrong, the run reports it and stops that phase for a ruling,
  as ruling R8 of `pcg_slabs` was made.
- No ruling may waive: the word-for-word checks of Phases 1 to 3; rule 9 (c); the fast gate; the Mac read.

## 8. Phases

- **Phase 0, the base.** Release and Debug builds, fast gate, the machine. The three unit suites. Every
  identity case of section 6 twice. The two benchmarks' tables and the frozen bounds. The count of benchmark
  cells and production batches that take gridding's per-plane loop (`nslabs` = 0). Decision 6's profile.
  The oracle errors of decision 9 (d) on the base order.
  Exit: bounds and oracle errors frozen with checksums; the exclusions listed; decision 6's verdict written.
- **Phase 1, the shared module.** `simple_lattice_ranges.f90`; `range_layout` and `insert_planes_batch` call
  it. Exit: 9 (a) and 9 (b) on both benchmarks; `unit_reconstruction` passes in Release and Debug; `rg` finds
  the partition arithmetic in one file.
- **Phase 2, gridding's fallback test and the permanent probe.** Decision 4's protocol; decision 3's tester
  case with a planted control (the old PCG margin applied to gridding must fail it). Exit: the adoption rule's
  verdict with its table; the count of cells on the per-plane loop before and after; 9 (a), 9 (b).
- **Phase 3, flex's M-step accumulations by range** (if decision 6 lets it; the three routines of 7 and 7a). The walk, the reference moved into the
  tester submodule, the benchmark entry with its registry rows. Exit: 0 differing words in every row and in
  `suite=flex_pcg_operator`; 9 (a); `flex_pca_blobs` identical to the base at one thread; `rg` finds one
  production routine per accumulation.
- **Phase 4, one order for the PCG walk.** Decision 8. Exit: 9 (c) to 9 (f); the compiler probe's output for
  each deleted entity; `rg` finds no `accumulate_rhs_density`, `slab_k_range`, `slab_count`, `slab_planes` or
  `nranges` in `src/`.
- **Phase 5, documents and report.** The PCG policy and the decision log (present tense, with the bytes
  change of Phase 4 stated), the test policy, the README row, proposed skill lines (not applied), the report
  by `how2write_agent_plans.md` section 8 with the Mac read's commands and keep rule and a commit message.
  Exit: fast gate on the final tree; no job of the run left; `git status --porcelain` in the report.

### File table

| File | What | Phases |
| --- | --- | --- |
| `doc/implementation_notes/planned/shared_lattice_accumulation.md` | this note: Progress, rulings applied, the status line | each |
| `src/main/volume/simple_lattice_ranges.f90` | new: the partitions and the share test; its tester, if one is needed | 1, 2, 3 |
| `src/main/volume/simple_reconstructor_pcg.f90` | the layout calls the module; the one order and the deletions; its tester: the reference in the new order, team and range cases | 1, 4 |
| `src/main/volume/simple_reconstructor.f90` | the batch entry calls the module; the fallback test; its tester: the complete-accumulation case, the slab geometry checks; the multi-target insertion by range (7a) | 1, 2, 3, 4 |
| `src/main/volume/simple_pcg_lattice.f90` | a range deposit for flex if needed; the slab helpers' removal | 3, 4 |
| `src/main/flex/fit/simple_flex_pca_pcg.f90` | the two accumulations by range; its tester submodule: the reference and the word-for-word cases | 3 |
| `src/main/flex/simple_flex_pcg_tester.f90` | the named assertions of the new cases | 3 |
| `src/main/commanders/test/simple_commanders_test_highlevel_recbench.f90` | the flex benchmark entry; the PCG benchmark's one arm | 3, 4 |
| `src/main/commanders/test/simple_commanders_test_highlevel.f90` | the new entry's commander type | 3 |
| `src/main/exec/simple_test_exec_highlevel.f90` | the new entry's route | 3 |
| `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | the entries' UI and help | 3, 4 |
| `src/main/commanders/test/simple_commanders_test_class.f90` | suite rows | 1, 2, 3, 4 |
| `src/main/ui/simple_test/simple_test_ui_class.f90` | the suites' help | 1, 2, 3, 4 |
| `doc/policies/3D/reconstruct3D_pcg_policy.md` | the walk's order, the removed loop | 5 |
| `doc/implementation_notes/completed/pcg_decision_log.md` | the dated entry | 5 |
| `doc/implementation_notes/completed/pcg_backend_overview.md` | the paragraph the entry affects | 5 |
| `doc/policies/test_environment_policy.md` | the benchmark rows | 3, 4, 5 |
| `doc/algorithms/reconstruction.md` | the gridding fallback, if adopted | 5 |
| `doc/implementation_notes/README.md` | this note's row | 5 |
| `doc/implementation_notes/planned/shared_lattice_accumulation_report.md` | new: the run's report | 5 |

A listed `x.f90` also covers `x_tester.f90` (the fence's companion rule). The table's middle column names no
file in backticks: the fence reads every backticked file name of a row.

## Progress

(one entry per phase, written by the run)
