# Batch-threaded accumulation for the PCG reconstructor

Status, 2026-12-01: decisions 1 to 15 ruled as recommended by the maintainer; the autonomous run `pcg_slabs` on
dell2 was launched on 2026-11-30 at the base `df7810e2f`; run on dell2 done (Phases 0 to 4, Progress; ruling R8
applied in Phase 3); the Mac read (decision 13) of 2026-12-01 found identical bytes but missed its speed limit
(0.70 to 0.75 against 0.50), and the maintainer ruled the same day to keep the change (Progress, last entry);
committed as `d1354c82f`; report `pcg_batch_accumulation_report.md`. Moved from `planned/` to `completed/` on
2026-12-01; paths in the dated sections below are as they were.
Base: the PCG code was checked at `211c6a24d`. The run's base is a later commit that must hold the diff of
`batch_threaded_plane_insertion.md` (run `rec_slabs`, in the working tree on 2026-11-29) and, by decision 12,
the diff of `float32_kernels_and_pcg_precond.md` (run `f32_pcg`). The launch copies the checkout and Phase 0
records the base it got and re-checks the facts below there. Ruling R3 (applied in Phase 0): the base is the
copy's HEAD, `df7810e2f`, which holds both diffs (`7c54d3599` the gridding run's, `df7810e2f` itself
`f32_pcg`'s); code checks 1 to 10 hold there (Progress, Phase 0).
Supersedes: none. Depends on: the batch insertion of the gridding reconstructor (validated: yes, dell2 and the
M5 Ultra, `batch_threaded_plane_insertion_report.md`); the slab ownership of `simple_pcg_lattice.f90`
(validated: yes, in production).
Integration owner: `reconstructor_pcg` (`src/main/volume`), inside `accumulate_batch`. No layer changes and no
caller changes: the strategy that hands over the batches is not edited.
Queue: `f32_pcg` (the Dell, in its last phase on 2026-11-29) edits `simple_reconstructor_pcg.f90` in the
operator's apply path, the fold and the solve, and adds a PCG benchmark to the test entry files; its diff at
phase 7 has no hunk in the three routines this plan works in. `rec_slabs`' diff adds its benchmark to the same
test entry files. Decision 12 sequences the three.

Some terms. The PCG reconstructor accumulates every particle into two *accumulators* on a twofold padded
Fourier lattice: the right-hand side `B` (complex) and the density `D` (real). A particle's plane value is
deposited through a *window* of 3 x 3 x 3 lattice points. A *team* is the threads of a parallel region; a
*meeting* is a point where the whole team waits for its slowest thread (a barrier, the end of a work-sharing
loop, a `single`). `rec3D accumulation` is the timer of the reconstruction stage in SIMPLE's bench file.

## 1. Why

On the M5 Ultra the PCG accumulation does not scale. `reconstruct3D rec_backend=pcg` on 3,000 simulated
particles (box 192, c3, Release build of `8c4276822`, 2026-11-29, two rounds) gave for `rec3D accumulation`:

| Threads | PCG, round 1 / 2 (s) | Gridding before `rec_slabs` (s) |
| --- | --- | --- |
| 1 | 35.8 / 35.0 | 8.39 |
| 2 | 30.8 / 28.1 | 4.93 |
| 4 | 18.8 / 22.7 | 3.14 |
| 10 | 24.9 / 22.6 | 4.95 |
| 20 | 26.2 / 25.1 | 8.79 |

The gridding insertion had the same shape, and for it the cause was the team meeting several times per plane.
Its batch form, whose threads each own a slab of the lattice for a whole batch and never meet inside it, takes
0.18 of the per-plane loop's time at ten threads on the M5 and 0.49 on dell2's sixteen cores, with identical
bytes (`batch_threaded_plane_insertion_report.md`). The PCG accumulation already runs one parallel region per
batch, but inside it the team meets about ten times per particle (code check 2). This plan removes those
meetings the same way. No gain is estimated: the share of the stage's time that lies in the scatter is not
measured (the timer also covers the operator's set-up and the write of the raw accumulators), dell2 has no
PCG timing at all, and Phase 0 measures both before any edit (decision 14).

### What the code check found (2026-11-29, at `211c6a24d`)

1. `accumulate_batch` (public) detaches the accumulators and calls the private `accumulate_rhs_density`, which
   opens one parallel region for the batch of `nb` particles.
2. Inside the region every thread runs the loop over particles and symmetry copies. Per particle the team
   meets at the end of the work-sharing loop of `prepare_fused_planes` (the CTF, the shift phase and the
   weights of one plane into two shared arrays). Per symmetry copy it meets three more times: after the
   even-numbered slabs, after the odd-numbered slabs, and at a `single` that deposits the windows wrapping
   around the lattice's edge. That is 4 meetings per particle in c1, 10 in c3 and 13 in d2.
3. Slabs are cut along the third lattice index, each as thick as a window (3 planes: `KBWINSZ` 1.5,
   `OSMPL_PAD_FAC` 2); box 192 has 128 of them. A window belongs to the slab its first plane lies in and
   reaches into the next one, hence the two phases. Thread `t` owns the slabs with `mod(islab/2, nthr) = t`.
4. Every lattice element receives its windows in a fixed order whatever the team: by particle, by symmetry
   copy, then the even slab's windows, the odd slab's windows and the wrapping windows, each in the order of
   the plane's rows and columns. Within one phase the windows that reach an element all start in one slab.
   The accumulators' bytes therefore do not depend on the team (stated in the lattice's comment; Phase 0
   measures it).
5. The production caller `accumulate_pcg_state_half` (`simple_rec3D_pcg_strategy.f90`) hands over batches of
   at most `MAXIMGBATCHSZ` = 500 particles and, under the weighted insertion (`topk` > 1), each batch's extra
   poses as a second batch from copies of the same planes. The batch already exists; no pool is needed.
6. `rec3D accumulation` of the PCG worker is the time of a whole state half (operator construction,
   `prep_particles`, the batches, the write of the raw accumulators) minus reading and preparation.
7. The accumulators of box 256 take about 1.6 GB (512 cubed elements of 12 bytes); a plane's two prepared arrays
   take 0.79 MB at box 256, so 500 of them take 396 MB beside the 264 MB of the batch's planes.
8. There is no tester submodule of `simple_reconstructor_pcg`; `simple_pcg_lattice_tester.f90` exists. The
   private loop can be compared with a new one only from a submodule (test policy, section 4.3). The public
   `get_raw_accum` hands out the open accumulators, so a benchmark can compare their words without one.
9. `rec_backend` defaults to `gridding`: no default workflow runs the PCG.
10. The gridding batch entry (`insert_planes_batch`) takes optional slab count and axis for its tester and
    benchmark, runs its slabs under `schedule(dynamic,1)` and keeps the per-plane loop for a team of one and
    for batches whose heaviest slab holds more than 1.5 times a thread's share.
11. dell2's machine facts, build recipe, environment script and frozen real inputs are recorded in
    `batch_threaded_plane_insertion.md`, Progress, Phase 0, and lie under `~/agent_runs/rec_slabs/scratch/keep`
    there.

## 2. Contract

1. `B` and `D` after `accumulate_batch` are today's word for word, at every team and for every batch, weight,
   symmetry and CTF setting. Nothing downstream of them changes by a bit.
2. Today's loop stays in the file with no changed line (`accumulate_rhs_density`, `prepare_fused_planes`
   apart from decision 3's shared kernel, and the lattice's existing routines). It is the reference of every
   byte check and the fallback where the rules of decisions 6 and 7 build one. Ruling R8 overrides this item
   for the windows today's loop drops, and only for them.
3. Signatures of the public procedures of `reconstructor_pcg` keep their required arguments; optional
   arguments may be added (decision 10).
4. Off state: where a rule sends a batch to today's loop, no line of the new walk runs for it.
5. No parameter, no command-line key, no change of a file format.

## 3. Decisions and rulings

Proposed 2026-11-29 and ruled the same day by the maintainer, all fifteen as recommended ("Rule as
recommended"). The numbers marked guessed stay guesses: the run reports what they did, it does not tune them.

1. **Today's loop is kept, unchanged.** Its retirement is reported, not done: the report says in how many
   cells the batch walk would have lost against it.
2. **Ownership by element, today's order replayed.** Each thread owns a contiguous range of the accumulators
   along one lattice index for a whole chunk of the batch and adds only the window taps that fall inside its
   range. It walks the chunk's particles in order and, per symmetry copy, the windows of even slabs, then of
   odd slabs, then the wrapping windows: code check 4's order restricted to its elements. A window across a
   boundary is deposited in part by each neighbour. No meeting inside a chunk.
3. **The plane values are prepared per chunk.** Before a chunk's walk the two prepared arrays of all its
   particles are filled, in parallel over particles, by one kernel that `prepare_fused_planes` also calls. A
   chunk ends where its prepared arrays would exceed 256 MB (*guessed*) and holds at least one particle; a cut
   changes no byte. Not built: each thread evaluating the values itself (no memory, but the arithmetic twice).
4. **The layout is chosen by a frozen protocol, equal work first.** Candidates: W1, boundaries placed for equal
   estimated work with one range per thread; W2, the same with two ranges per thread under a dynamic
   schedule; E2, equal thickness with two per thread under a dynamic schedule (the gridding entry's layout).
   The estimate is ruling R6's of `rec_slabs`: a histogram of the chunk's samples per layer from every third
   row and column, a range's cost its samples plus one third of the window layers they put inside it, the
   contiguous partition whose heaviest range is lightest (the two numbers are *guessed* and shape balance only).
   Six alternating passes over teams 4, 8 and 16, boxes 96, 160 and 256 and the fixtures that take ranges;
   geometric mean of the batch times. W1 is adopted unless its mean is more than 3 % (*guessed*) above the
   lowest; else W2 by the same rule; else E2. The maintainer's reason for the order (2026-11-29): "even if the
   equal work approach is just matching it is nicer in a way because it is free of parameters".
   Ruling R4 (applied in Phase 2): the gridding run's numbers on this machine and on the M5 Ultra are context
   for the protocol, none of them a floor.
5. **The index is chosen per chunk**: the third or the second lattice index, whichever partition has the
   lighter heaviest range; the third on a tie. The first index is not used (it is the fold's).
6. **Fallback by a test on the partition itself**, built only if a judged cell misses its bound without it:
   a chunk whose heaviest range holds more than L times a thread's share takes today's loop, L the value of
   1.5, 2 and 3 with the lowest geometric mean that meets every bound.
7. **A team of one** runs the walk with one range. If a one-thread cell misses its bound, teams below
   `PCG_ACC_MIN_THR` take today's loop, the constant being the smallest team that meets its bounds.
   Ruling R5 (applied in Phase 2): a decision whose rule builds nothing (6 or 7 not triggered) is recorded in
   Progress, not a stop; in Phase 2 every judged cell met its bound, so neither 6 nor 7 was built.
8. **Bytes are proven in a new tester submodule and in every benchmark row.** Cases: both indices; one range
   to one-layer ranges; strongly unequal boundaries; teams of 1 and 4; c1 and d2; CTF on and off; weights;
   a noise spectrum; a chunk cut at several places; a batch given in two calls; a box small enough to have
   wrapping windows. Planted control: the chunk walked in reverse must differ. Debug build with bounds checks.
9. **Acceptance.** (a) No loss: in every benchmark cell the batch time is at most (1 + max(0.03, 2 x spread))
   times today's loop's, the spread being today's loop's between two sweeps, frozen in Phase 1 (0.03
   *guessed*); a cell within 5 % of its bound is judged on the median of three invocations. (b) Gain verdict,
   reported: on dell2's sixteen cores, box 160, uniform planes, c1, at most 0.80 of today's loop's time
   (*derived* from the gridding entry's 0.43 there). (c) Production bytes: every output of `reconstruct3D
   rec_backend=pcg` that the base reproduces is identical between base and new, at 1 and at 16 threads.
   (d) Production time, reported: `rec3D accumulation` new over base, three runs each way, interleaved.
10. **The benchmark** is a second measure-only entry in the gridding benchmark's file,
    `simple_test_exec test=pcg_accum_bench`, with that entry's fixtures (uniform, top, side, tilt, cube), its
    row format and its keys; boxes 96, 160 and 256; c1, c4 and d2; 500 planes; arms `plane` (today's loop) and
    `batch`. From Phase 2 on it reaches today's loop through an optional range count on `accumulate_batch`
    (zero: today's loop), as the gridding entry does, and compares the words through `get_raw_accum`. Timing protocol and core sets as `rec_slabs` decision 10: teams of 1,
    2 and 4 on the P cores, 8 on the E cores, 12 and 16 mixed, pinned with `taskset`, two sweeps.
11. **Where**: dell2 under arun, on the precedent of `rec_slabs`, whose kept builds, scripts and inputs it
    reads. Master is not frozen and the run does not sync with it. Rulings R1 and R2 (applied in Phase 0): the
    Dell is not used; the load is recorded with every timing, and a timing taken while a load that is not the
    run's own is above 2 is retaken after waiting up to 30 minutes (a machine that stays loaded is a stop).
    `~/agent_runs/rec_slabs`, the earlier runs' directories and `/data2` are read only; the run works on copies
    under its scratch.
12. **Sequencing with `rec_slabs` and `f32_pcg`.** The run launches on a commit that holds both diffs.
    Recommended, because all three add entries to the same test files and two edit the PCG reconstructor.
    Alternative if `f32_pcg`'s commit is more than a day away: launch on the commit holding `rec_slabs` alone
    and merge by hand afterwards (the shared files are the test entry tables, the test policy, the PCG policy
    and `simple_reconstructor_pcg.f90`, where the two diffs work in different routines).
13. **A Mac read precedes any commit**, shorter than `rec_slabs`': the unit suite, the benchmark at 1, 2, 4, 10
    and 20 threads at boxes 160 and 256 in c1 and d2, and `reconstruct3D rec_backend=pcg` on the simulated
    set, base against new. Kept if the bytes are identical in every row and the batch takes at most 0.50
    (*derived* from the gridding entry's 0.18) of today's loop's time at ten threads, box 160, uniform, c1. The
    no-loss bound is reported there, not gated: the machine is shared with other runs.
14. **Premise check in Phase 0.** A scratch build with timers splits `rec3D accumulation` into set-up,
    preparation of the plane values, scatter and write. If the time inside `accumulate_batch` is under 30 %
    (*guessed*) of the stage at sixteen threads on all three sets, the run stops with the profile. If today's
    loop scales well on dell2, the run goes on: the case is then the Mac's, as it was for the gridding entry.
15. **Real data, reported and not gated**: the two real sets of `rec_slabs` decision 14 (streptavidin, d2, box
    128; beta-galactosidase, d2, box 256) with `rec_backend=pcg`, and one `refine3D refine=prob` iteration
    with extra poses.

Two rulings added by the maintainer on 2026-11-30, after Phase 0's findings, applied in Phase 2. Each is its own
hunk in `simple_reconstructor_pcg.f90`, revertible without the other and without the walk, with its own heading in
Progress and in the report; the walk's gain is never stated with theirs folded in.

- **Ruling R6, parallel zeroing.** `begin_reduction` allocates the two accumulators without `source=` and zeroes
  them in one `!$omp parallel do schedule(static)` over the third lattice index, the same zero in every element, so
  the bytes are today's. Evidence: a tester case (zeros word for word after `begin_accum` at one thread and a team
  of four) and Phase 0's timer around `begin_accum` in a patched scratch tree, three sets, 1 and 16 threads. Rule,
  frozen, numbers guessed: the hunk ships if at sixteen threads on beta-galactosidase `begin_accum` takes at most
  0.70 of Phase 0's time and at one thread it is not slower than Phase 0's beyond twice the spread of two takes;
  else it is taken out and reported. Another serial pass over a whole accumulator inside the stage is reported, not
  changed.
- **Ruling R7, no FFT planning in a process that only accumulates.** `prep_particles` no longer ends with
  `ensure_wimg`; every routine that uses the work image ensures it first or is reached only through one that does.
  Evidence: a tester case (no work image after `prep_particles`, `begin_accum`, `accumulate_batch` and the raw
  write), `unit_reconstruction` and `lib_reconstruction`, and decision 9 (c)'s seeded production bytes (under a
  seed the plans are estimated). Reported: the unseeded stage at sixteen threads on the three sets against Phase
  0's (11.8, 13.8 and 33.4 s), and where the planning went. No wisdom file shared between processes.

- **Ruling R8, today's dropped windows fixed in this run** (added by the maintainer on 2026-11-30 after Phase 2's
  finding, applied in Phase 3). `slab_k_range` predicts a row's k-interval per slab in single precision with one
  sample of margin; when `rot(2,3)` is tiny but not zero (an in-plane angle of 180 degrees in single precision)
  some windows are claimed by no slab and never added. R8 overrides contract 2 and section 4 for this one defect
  and nothing else of them. Order: the fix comes only after the evidence on today's bytes (Phase 2's table and
  tester, decision 9 (c), (d), decision 15) is complete and frozen at `scratch/keep/frozen/p3_nofix`, whose
  outputs are kept; every statement about "today's bytes" refers to that install. The fix: `slab_k_range` becomes
  a guaranteed superset of the windows the caller's exact test accepts, its margin and the walk's interval from one
  rule in one place; `accumulate_rhs_density` is not edited (if the fix needs it, stop); the walk's Phase 2 slab
  filter comes out if the tester shows identity without it. The reference is the accumulation without any
  interval (every row walked whole, the exact test alone): a patched scratch tree `fullrow` and a reference in
  the tester built from the public scatter routines. Proofs word for word: (a) the fixed loop equals `fullrow` in
  the tester (degenerate, axis-aligned and random rotations; c1, c4, d2), in every benchmark row and on the three
  production sets at 1 and 16 threads; (b) the walk equals the fixed loop in the same places; (c) the tester's case
  fails on the code without the fix. Reported, not gated: the words that differ and the windows dropped per
  benchmark fixture, production set and one `refine3D refine=prob` iteration, with the largest map difference and
  the FSC before and after where windows were dropped; a set with none must give the base's bytes (the control);
  one sweep of the judged table on the fixed code against Phase 1's bounds (a miss is recorded, not a stop);
  whether the gridding reconstructor's `insert_planes_slabs` can drop a window the same way (a scratch probe; its
  files are not edited). Its own hunk and its own section in the report, whose first page and commit message say
  that the commit changes the PCG accumulation's bytes for such particles and by how much.

Defaults taken without a question: the note's and the run's names; the entry's name; the constants' names
(`PCG_ACC_*`, private to the module); the tester's file name `simple_reconstructor_pcg_tester.f90` and its
suite under `unit_reconstruction`.

## 4. Not in this plan

A change of any byte (except ruling R8's dropped windows). The solve, the preconditioner, the fold and the kernel
path (`f32_pcg`'s). The matrix-free apply and its colouring. Flex's PCG operator and the wave operators, which extend
the same lattice: its existing routines are not edited. The strategy and its batch size. The gridding reconstructor.
A retirement of today's loop. `OMP_WAIT_POLICY` or any runtime setting. The Dell while `f32_pcg` runs there.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | none | builds, fast gate, the base's production cases twice, decision 14 |
| 1 | tests-only | fast gate and registry check; today's loop's table and spreads, frozen |
| 2 | identical, new code beside the old | decision 8; Debug run; decision 9 (a), (b) |
| 3 | none (measurement) | decision 9 (c), (d); decision 15; the suites of section 6 |
| 4 | documents | fast gate; the report |

## 6. Acceptance

- Bytes (decision 8): zero differing words of `B` and `D` in every tester case and benchmark row; the planted
  control differs; today's loop's bytes do not depend on the team; 20 repeats of the largest cell at 16
  threads, bit for bit.
- `git diff` shows no changed line inside `accumulate_rhs_density` and none in an existing routine of
  `simple_pcg_lattice.f90` (contract 2).
- Decision 9 (a) in every cell with the frozen bounds; 9 (c) on every case Phase 0 found reproducible.
- `build/bin/simple_test_exec test=unit_reconstruction` (Release and Debug), `test=pcg_recon`,
  `test=pcg_frac_update`, `test=lib_reconstruction`, `test=unit_heterogeneity` (flex's operator on the same
  lattice); the fast gate. Base failures recorded in Phase 0 are left and named.
- Reported, not gated: decisions 9 (b) and (d), 15, the retirement count of decision 1, the Mac table.

## 7. Common rules and stop conditions

The run builds in its own trees, commits nothing, edits only what the file table gives its phase and adds a
row before editing a file the table lacks. No new parameter. No floor or tolerance moved. Experimental
variants (decision 4's candidates, decision 6's constants, the timers of decision 14) are patched copies of a
source tree under the run's scratch and never enter the diff. One heavy job at a time; the load is recorded
with every timing and a timing under foreign load is retaken. A missed verdict of decision 9 (b), a fixture
that takes the fallback and a failed real-data base run are results, not stops.

Stops, each with a report and a recommendation:

- A word differs and two attempts find no cause in the walk's logic. If the cause is code generation, the
  allowed remedy is to write the walk's deposit and weight statements as today's routines write them; if
  identity then needs an edit of today's loop or a compile flag, stop.
- Decision 14's premise fails.
- Decision 9 (a) cannot be met at the largest team even with decisions 6 and 7 applied.
- Decision 9 (c) fails, or the base reproduces itself in no production case.
- The base lacks `rec_slabs`' benchmark file, or a fact of the code check no longer holds at the base.
- A file outside the table, or a required argument of a public procedure, would have to change.

No ruling may waive: decision 8's byte identity; contract 2; decision 9 (c); the fast gate; the rule that no
parameter is added.

## 8. Phases

### Phase 0: the base

Record the base and re-check code checks 1 to 10 there. Build Release and Debug, run the fast gate on both,
keep the base build. Run the entries of section 6 and record failures. `reconstruct3D rec_backend=pcg` on the
simulated 6VXX project of `rec_slabs` and on the two real sets, at 1 and at 16 threads, each twice: which
outputs reproduce, `rec3D accumulation` with its spread. Decision 14's profile.

Exit: the gate passes; Progress holds the base, the reproducible outputs, the stage's times and their split;
decision 14's premise holds or the run has stopped.

### Phase 1: the benchmark and today's loop's table

Add `pcg_accum_bench` with the `plane` arm and the byte comparison of today's loop across teams. Measure
decision 10's table twice.

Exit: the entry runs from the installed build; the fast gate and its registry check pass; Progress holds
today's loop's seconds and scaling per core set and the frozen bounds of decision 9 (a).

### Phase 2: the batch walk

Write the walk (decisions 2, 3, 5), the tester submodule (decision 8) and the `batch` arm. Choose the layout
by decision 4 in scratch builds. Judge decision 9 (a); build decisions 6 and 7 only by their rules. Judge 9 (b).

Exit: section 6's bytes in full; decision 9 (a) met in every cell or a stop; Progress holds the table per core
set, the layout's protocol table, whether decisions 6 and 7 were built, and the verdict of 9 (b).

### Phase 3: production evidence

No edit is expected. Decision 9 (c) and (d) on the cases of Phase 0, decision 15, a distributed
`reconstruct3D rec_backend=pcg` over two parts, the suites of section 6, the chunk memory at box 256.

Exit: decision 9 (c) holds; Progress holds the production times base against new and the real sets' table.

### Phase 4: documents and report

The accumulation's section of the PCG policy, a dated entry in the PCG decision log, the benchmark's row in the
test policy, the README row, this note's status line. The report `pcg_batch_accumulation_report.md` by section
8 of `doc/how2s/how2write_agent_plans.md`: dell2's tables beside empty Apple-silicon columns, decision 13's
commands, the losers with their mechanisms, proposed skill lines (not applied) and a commit message.

Exit: the fast gate passes on the final tree; no job of the run is left; the report exists.

### File table

| File | What | Phases |
| --- | --- | --- |
| `doc/implementation_notes/planned/pcg_batch_accumulation.md` | this note: Progress, rulings applied, the status line | each |
| `src/main/commanders/test/simple_commanders_test_highlevel_recbench.f90` | the second benchmark entry and its arms | 1, 2 |
| `src/main/commanders/test/simple_commanders_test_highlevel.f90` | the entry's commander type and interface | 1 |
| `src/main/exec/simple_test_exec_highlevel.f90` | the entry's route | 1 |
| `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | the entry's UI and help | 1, 2 |
| `doc/policies/test_environment_policy.md` | section 1.3: the entry | 1, 4 |
| `src/main/volume/simple_reconstructor_pcg.f90` | the walk, its ranges and constants, the optional range count; rulings R6 and R7's hunks; a new tester submodule beside it; ruling R8: the walk's slab filter out, the tester's complete reference | 2, 3 |
| `src/main/volume/simple_pcg_lattice.f90` | new routines only: deposits clipped to a range, the row interval for the second index; ruling R8: `slab_k_range` and the walk's interval from one rule | 2, 3 |
| `src/main/commanders/test/simple_commanders_test_class.f90` | the tester's suite row | 2 |
| `src/main/ui/simple_test/simple_test_ui_class.f90` | the suite's help | 2 |
| `doc/policies/3D/reconstruct3D_pcg_policy.md` | the accumulation's threading | 4 |
| `doc/implementation_notes/completed/pcg_decision_log.md` | the dated entry | 4 |
| `doc/implementation_notes/completed/pcg_backend_overview.md` | section 8, the accumulation's cost (the decision log's rule: an entry rewrites the overview paragraph it affects) | 4 |
| `doc/implementation_notes/README.md` | this note's row | 4 |
| `doc/implementation_notes/planned/pcg_batch_accumulation_report.md` | new: the run's report | 4 |

A listed `x.f90` also covers `x_tester.f90` (the fence's companion rule).

## Progress

(one entry per phase, written by the run)

### Phase 0, 2026-11-30 (dell2): the base

Files changed: this note only (rulings R1, R2 and R3 recorded where they belong, at the Base line and in decision
11, and this entry); no source. The evidence lies under `/home/hael/agent_runs/pcg_slabs/scratch`: `logs/` (builds,
the run chains, the load sampler), `keep/scripts/` (`run_rec3d_v2.sh` runs one case, `cmp_dirs.sh` compares two
output directories byte for byte, `p0_collect.py` makes `keep/p0_tables.tsv`, which holds every row quoted below,
`check_foreign.py` audits each run against the load sampler), `keep/patches/` (the timer patches),
`keep/units_base_release/` (the entries) and `keep/rec3d_<set>/<run>/` (each production run: `info.txt` with the
command line, the load at its start and end and the package temperature at its start, `run.log`, `time.txt`, and
its outputs in `1_reconstruct3D/`). The journal is `state/journal_phase_0.md`.

**Base, machine, builds.**

- Base `df7810e2f` (`state/base_head`). It holds the gridding run's diff (`7c54d3599`, with the benchmark file
  `simple_commanders_test_highlevel_recbench.f90`) and the diff of `float32_kernels_and_pcg_precond.md` (`f32_pcg`;
  `df7810e2f` itself). That diff's hunks in `simple_reconstructor_pcg.f90` lie outside `accumulate_batch`,
  `accumulate_rhs_density`, `absT2_plane` and `prepare_fused_planes`; neither commit touches
  `simple_pcg_lattice.f90`. Launch differences (`state/launch_status.txt`): none, the file is empty.
- dell2: Ubuntu 26.04, kernel 7.0, `GNU Fortran (Ubuntu 15.2.0-16ubuntu1) 15.2.0`, CMake 4.2.3, 61 GB, 16 CPUs.
  Core map read from the machine (`/sys/devices/cpu_core/cpus` 0-3, `/sys/devices/cpu_atom/cpus` 4-15,
  `cpuinfo_max_freq`): CPUs 0-3 performance cores at 4.8 GHz (CPU 2 at 4.9), 4-11 efficiency cores at 3.8 GHz,
  12-15 low-power efficiency cores at 3.4 GHz, so decision 10's core sets stand. No `OMP_*` or `GOMP_*` variable is
  set. Load at the start 0.00.
- Configure line of every tree: `cmake -S <src> -B <tree> -DCMAKE_BUILD_TYPE=<Release|Debug> -DBUILD_TESTS=ON
  -DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF`, then `make -j16`, `make install` and `scripts/run_fast_gate.sh <tree>`
  (`keep/tools/build_tree.sh`). Every script takes its SIMPLE from `keep/tools/env.sh <tree>`: that tree's `bin/`
  and `scripts/` first on `PATH`, every other SIMPLE build removed, `SIMPLE_QSYS=local`, `SIMPLE_SEED` unset unless
  the script sets it; each run's `info.txt` names the `simple_exec` it used.
- Trees: the frozen base (`git archive df7810e2f` in `keep/src_base`, Release in `keep/build_base`, 3 min, never
  rebuilt after this phase), the run's Release tree `repo/build` and Debug tree `repo/build_debug`, both from the
  unchanged checkout. The fast gate passed 15 of 15 suites on all three (11.5 s, 11.5 s and, in Debug, 41.0 s,
  whose `unit_reconstruction` and `unit_heterogeneity` passed there).
- `reconstruct3D`'s keys were read in `simple_ui_reconstruct3D.f90` (`rec_backend`, `pgrp`, `mskdiam`, `nthr`;
  `nparts` optional); every command line in this entry ran as written.

**Code checks 1 to 10 at the base.** All hold; they were read in the code.

1. `accumulate_batch` detaches the accumulators (`move_alloc`) and calls the private `accumulate_rhs_density`,
   which opens one parallel region for the batch.
2. Inside it the team meets at the end of `prepare_fused_planes`' work-sharing loop (once per particle), at a
   barrier after the even slabs and one after the odd slabs, and at the end of the `single` that deposits the
   wrapping windows (three per symmetry copy): 1 + 3 x (symmetry copies), so 4 in c1, 10 in c3, 13 in d2.
3. Slabs are cut along the third index, `wdim` = 3 planes thick (`KBWINSZ` 1.5, so `iwinsz` 1; `OSMPL_PAD_FAC` 2):
   86 slabs at box 128, 128 at box 192, 171 at box 256 (the last slab of boxes 128 and 256 is thinner and holds only
   wrapping windows). Thread `t` owns the slabs with `mod(islab/2, nthr) = t`.
4. The order per element is particle, symmetry copy, even phase, odd phase, wrapping windows, each by rows then
   columns of the plane (the wrapping `single` loops rows outside columns, as the slabs do). Measured in this phase:
   on streptavidin the base's maps are byte-identical at 1 and 16 threads, and on beta-galactosidase its half maps,
   merged map and FSC are (table below), so the accumulators do not depend on the team there.
5. `accumulate_pcg_state_half` hands over batches of at most `MAXIMGBATCHSZ` = 500 particles and, with extra poses,
   a second `accumulate_batch` from copies of the batch's planes (`accumulate_pcg_extras`).
6. `rec3D accumulation` of the PCG worker is the sum over the state halves of `accumulate_worker_state_half`
   (`new`, `set_sym`, the spectrum, the orientations, `prep_particles`, `begin_accum`, the batches, the raw write,
   `kill`) minus the bench's reading and preparation. `reconstruct3D` in shared memory runs this worker and then the
   master (`assemble_pcg`) in one process.
7. The arithmetic holds: at box 256 the accumulators hold 513 x 512 x 512 elements of 12 bytes (1.61 GB), a plane's
   two prepared arrays 257 x 257 x 12 bytes (0.79 MB; 396 MB for 500), the batch's planes 264 MB.
8. No submodule of `simple_reconstructor_pcg` exists: the testers that use it are plain modules
   (`simple_pcg_lattice_tester.f90`, `simple_pcg_halfset_tester.f90`, `simple_pcg_sparse_tester.f90`) or submodules
   of other modules (`simple_pcg_atomic_prior_tester.f90`, `simple_wave_projector_tester.f90`,
   `simple_trail_chain_manifest_tester.f90`). `get_raw_accum` is public and returns copies of the open accumulators.
9. `rec_backend` defaults to `gridding` (`simple_parameters.f90` and the UI).
10. Holds, with one precision: `insert_planes_batch`'s optional slab count and axis are outputs that report the
    geometry taken; its tester forces layouts through the worker `insert_planes_slabs` (explicit first layers and
    axis), and its benchmark reaches the per-plane loop by calling `insert_plane_oversamp` directly. The slabs run
    under `schedule(dynamic,1)`; a team below `REC_SLAB_MIN_THR` = 2 and a batch whose heaviest slab holds more than
    `REC_SLAB_MAX_LOAD` = 1.5 times a thread's share take the per-plane loop. Not a stop: decision 10's optional
    range count on `accumulate_batch` is an input of the new walk (`accumulate_rhs_density` is private, so the
    benchmark has no other way to today's loop); only "as the gridding entry does" is loose.

**Entries of section 6 on the base** (`build_base`, `keep/units_base_release/<entry>/run.log`, at CTest's thread
counts): `unit_reconstruction` (one thread) 24 of 24 groups, 2274 assertions, 6.1 s; `unit_heterogeneity` (one
thread) 5 of 5, 179 assertions, 2.0 s; `pcg_recon` (eight threads) all 15 stages, 65 passing checks, 1.3 s;
`pcg_frac_update` (eight threads) passed, 2.6 s; `lib_reconstruction` (eight threads) 11 of 11, 1994 assertions,
162 s. No base failure to carry.

**Production cases on the base.** `reconstruct3D rec_backend=pcg` inside a copy of a finished `solve3D` directory
of the gridding run (read only there, ruling R2): `simple_exec prg=reconstruct3D projfile=<project> pgrp=<group>
mskdiam=<diameter> nthr=<n> rec_backend=pcg mkdir=yes`, pinned with `taskset -c 0` at one thread and `taskset -c
0-15` at sixteen, in the order 1, 16, 1, 16 (beta-galactosidase 1, 16, 16, 1, 16, below). The sets: simulated 6VXX
(`simulated_workflow.simple`, c3, `mskdiam=180`, box 192, 72 particles), streptavidin (`input.simple`, d2,
`mskdiam=85`, box 128, 6,821 particles) and beta-galactosidase (`input.simple`, d2, `mskdiam=180`, box 256, 2,756
particles). Each run waits first for a quiet machine: one-minute load below 2 and package below 55 °C, then
starting anyway after 10 minutes (`run_rec3d.sh`, the first two chains: streptavidin's runs a and b, 6vxx's,
beta-galactosidase's one-thread a and 16-thread a; its longest wait was 400 s); from the third chain on
`run_rec3d_v2.sh` also asks for under one core busy, waits up to 30 minutes and stops instead of starting on a
loaded machine (ruling R1). A pose here is one particle image at one orientation, inserted once per symmetry copy;
no set has extra poses.

Without a fixed seed the base does not reproduce itself. The first pairs, run without `SIMPLE_SEED` as the phase
notes' command line reads, matched in 4 of 21 files only (streptavidin): the maps, the FSC (Fourier shell
correlation) and the solve's diagnostics differed, the first residual in the seventh digit. The cause is in the
code: the operator's work image takes measured FFTW plans (plans timed on the machine, whose choice can change
from run to run and with it the rounding) at padded boxes from `PCG_FFT_MEASURE_MIN_BOXPD` = 200, unless
`SIMPLE_SEED` is set (`ensure_wimg`, `has_global_seed`). Every production case of the run therefore sets
`SIMPLE_SEED=1`, the plan guide's "twice with a fixed seed" (decided under delegation; Phase 3 must do the same).
`refine3D` in its probabilistic modes exports a run seed itself (`adopt_run_seed`), so those PCG passes plan by
estimate too; a pass without `SIMPLE_SEED` measures.

`rec3D accumulation` of the base, `SIMPLE_SEED=1` (s; one-minute load at the starts 0.9 to 1.9, the decay of
preceding jobs: the run's own, and for streptavidin's 16-thread b and beta-galactosidase's 16-thread a and c partly
the other session's builds, which had ended; package 51 to 56 °C):

| Set | 1 thread | Spread | 16 threads | Spread | 1 to 16 |
| --- | --- | --- | --- | --- | --- |
| 6vxx | 1.749, 1.763 | 0.8 % | 1.060, 1.052 | 0.8 % | 1.7 x |
| strep | 47.698, 48.120 | 0.9 % | 10.879, 9.876, 10.161 | 2.9 % (b, c); 10.2 % with a | 4.7 x |
| bgal | 92.200, 91.924 | 0.3 % | 15.563, 15.676, 17.714 | 0.7 % (a, b); 13.8 % with c | 5.9 x |

The spread is (largest - smallest) / smallest; the scaling compares medians. Dropped from the timing (ruling R1):
streptavidin's second one-thread run, 55.204 s, taken while another session compiled CUDA code on the machine
(06:23:55 to 06:28:53; its process used 72 s of CPU against 60 s, at 99 % of its core, so the core ran slower). Its
bytes count. A third one-thread run replaced it. Streptavidin's first 16-thread run started as that session cloned
and configured its build (06:22:48); beta-galactosidase's 16-thread run c (no foreign process in the sampler)
started 1 minute after run a ended, before the one-thread run b. Both are kept and named. The timer trees below,
which only add timers, reproduce these times: streptavidin 47.702 and 47.537 s at one thread, 9.872 and 10.179 s at
sixteen; 6vxx 1.749 and 1.717, 1.032 and 1.022; beta-galactosidase 92.099 and 92.214, 15.626 and 15.566. Without
the seed (the measured plans) the stage took 49.149 and 49.352 s (streptavidin, one thread), 13.529 and 13.757 s
(sixteen) and 8.299 s (6vxx, one thread). For context, the gridding stage of the same sets before `rec_slabs` took
17.7 and 36.3 s at one thread and 6.8 and 7.1 s at sixteen (streptavidin, beta-galactosidase).

What reproduces, with `SIMPLE_SEED=1`:

| Set | Within a pair, 1 thread | Within a pair, 16 threads | 1 against 16 threads |
| --- | --- | --- | --- |
| 6vxx | 13 of 21 files | the same 13 | 3: the noise spectra differ, so every map does |
| strep | 13 of 21 files | the same 13 | the same 13 |
| bgal | 13 of 21 files | the same 13 | 10: all but the postprocessed `_lp`, `_pproc`, `_pproc_mirr` |

The 13 are the maps (`recvol_state01.mrc` and its `_even`, `_odd`, `_even_unfil`, `_odd_unfil`, `_lp`, `_pproc`,
`_pproc_mirr`), the FSC (`fsc_state01.bin`), the noise spectra (`sigma2_state.bin`), the support
(`recvol_state01_pcg_support.txt`), `RESOLUTION_STATE01` and `CALC_PSPEC_FINISHED`. The other 8 differ in every
pair, by content that is not a result: the bench file, the project file, the five
`reconstruct3D_pcg_state01_*_diagnostics.txt` (their seconds) and `recvol_state01.mrc.provenance` (it names the
run's directory, so it matched once: beta-galactosidase's 16-thread c ran in a directory named like a's). The raw
accumulators are not among the outputs: the master consumes them. Decision 9 (c) therefore has its cases: the 13
files of every set at 1 and at 16 threads.

**Decision 14: where the stage's time lies.** Tree A (`keep/patches/t14a_outer_timers.patch`, made by
`keep/scripts/make_t14a.py`) adds wall-clock timers to the PCG worker's state half in
`simple_rec3D_pcg_strategy.f90`; tree B (`t14b_inner_timers_on_t14a.patch`) adds per-thread timers inside
`accumulate_rhs_density`, where the end of the plane preparation's work-sharing loop becomes `nowait` followed by an
explicit barrier so that its wait can be read (the same meeting). Both are scratch builds, never in the
repository. Each ran on the three sets at 1 and 16 threads with `SIMPLE_SEED=1`; tree A also without the seed.
Tree B's timers cost nothing measurable (beta-galactosidase 92.214 s against tree A's 92.099 s).

Tree A, seconds summed over the two halves (set-up: `set_sym`, the spectrum, the orientations, `begin_accum` and
the batch arrays):

| Set | Threads | Stage | Construction | Set-up | `prep_particles` | `accumulate_batch` | Raw write and `kill` | Share of `accumulate_batch` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 6vxx | 1 | 1.749 | 0.078 | 0.450 | 0.172 | 0.848 | 0.200 | 0.48 |
| 6vxx | 16 | 1.032 | 0.062 | 0.448 | 0.178 | 0.147 | 0.195 | 0.14 |
| strep | 1 | 47.702 | 0.020 | 0.475 | 0.210 | 46.917 | 0.067 | 0.98 |
| strep | 16 | 9.872 | 0.018 | 0.476 | 0.213 | 9.004 | 0.142 | 0.91 |
| bgal | 1 | 92.099 | 0.214 | 1.403 | 0.545 | 89.502 | 0.421 | 0.97 |
| bgal | 16 | 15.626 | 0.171 | 1.270 | 0.612 | 13.137 | 0.418 | 0.84 |

The rest (the batch reads beyond the bench's reading and preparation) is under 0.02 s everywhere.
`accumulate_batch` scales 5.2 times on streptavidin and 6.8 times on beta-galactosidase from one performance core to
the whole machine. On 6vxx (72 particles) set-up is the largest part at sixteen threads: `begin_accum` zeroes the
accumulators serially (its timer, which also holds the batch arrays, reads 0.44 s at box 192 and 1.12 to 1.15 s at
box 256 whatever the team).

Tree B, inside `accumulate_batch`. At one thread the preparation of the plane values takes 3.8 % (streptavidin,
1.797 of 46.705 s), 5.1 % (6vxx) and 3.1 % (beta-galactosidase); the even slabs 49, 46 and 49 %, the odd slabs 46,
48 and 47 %, the wrapping windows 1.5, 1.3 and 1.0 %. At sixteen threads, the mean thread's seconds, working /
waiting at the meeting that ends each part:

| Set | Plane values | Even slabs | Odd slabs | Wrapping windows | Waiting in all |
| --- | --- | --- | --- | --- | --- |
| 6vxx | 0.004 / 0.002 | 0.039 / 0.016 | 0.036 / 0.037 | 0.001 / 0.016 | 0.071 of 0.151 s (47 %) |
| strep | 0.157 / 0.149 | 2.162 / 2.004 | 1.921 / 1.858 | 0.054 / 0.869 | 4.88 of 9.17 s (53 %) |
| bgal | 0.254 / 0.242 | 4.499 / 1.293 | 4.050 / 1.408 | 0.079 / 1.249 | 4.19 of 13.07 s (32 %) |

At sixteen threads a thread of today's loop waits 32 to 53 % of its time at the meetings. The `single` alone
costs about 0.9 s (streptavidin) and 1.3 s (beta-galactosidase), about a tenth of the batch time, while one thread
deposits the wrapping windows and fifteen wait. The team's work adds up to 1.5 to 1.6 times the one-thread time
(68.7 against 46.7 thread-seconds on streptavidin), the slower efficiency cores and the shared memory included.

**The premise of decision 14 holds**: `accumulate_batch` is 0.91 (streptavidin) and 0.84 (beta-galactosidase) of
the stage at sixteen threads, above 30 % on two of the three sets. Today's loop scales only five to seven times on
sixteen cores here, and the team spends 32 to 53 % of its time waiting, so the case is dell2's as well as the
Mac's.

Without `SIMPLE_SEED` (tree A, the condition of a bare `reconstruct3D`), `prep_particles` takes 6.667 and 10.954 s
(6vxx, one and sixteen threads), 2.036 and 4.307 s (streptavidin) and 15.833 and 18.347 s (beta-galactosidase):
it calls `ensure_wimg`, whose measured planning of the padded work image then sits inside the stage. The stage at
sixteen threads becomes 11.8, 13.8 and 33.4 s, and the share of `accumulate_batch` 0.01, 0.65 and 0.39; the premise
holds there too.

**Foreign load (ruling R1).** Another session on the machine compiled MLX three times during the phase, twice
with CUDA (06:23 to 06:29, 06:36 to 06:42, about 07:05 to 07:11; `-j16` under `nice 19`, in `~/mlxf_env_repro`).
From 06:31:39 a sampler (`keep/tools/load_sampler.sh`, `logs/load_sampler.log`) recorded the load, the package
temperature and the busiest processes every 5 s, and `check_foreign.py` audited each run's worker phase against it.
Two timed runs overlapped a build: streptavidin's one-thread base run b (replaced, above) and tree B's one-thread
streptavidin run (07:05:06, 54.918 s, kept as `loaded_t14b_t1`, retaken at 07:30:09: 47.537 s). Every other run
with a sampler record is clean, and the runs before 06:31:39 ran before the first build (06:22:48) or after it
ended (06:28:59), streptavidin's 16-thread run a apart (above). The run script waits up to 30 minutes for a quiet
machine and stops the chain if it stays loaded; it never had to.

**Two findings outside the plan**, reported and not acted on (section 4):

- `prep_particles` ends with `ensure_wimg`, so a worker that only accumulates does make the operator's work image,
  against `ensure_wimg`'s comment ("a worker that only accumulates never makes it"). Without a seed its plans are
  measured: up to 18 s of a bare `reconstruct3D`'s stage at box 256.
- `begin_accum` zeroes the accumulators serially (an `allocate` with `source=`): 1.1 s at box 256 at any team,
  7 % of beta-galactosidase's stage at sixteen threads, and a larger share once the batch is faster.

**Exit.**

| Exit item | Met by |
| --- | --- |
| The gate passes | fast gate 15 of 15 on `build_base` and `repo/build` (Release) and `repo/build_debug` (Debug) |
| The base, recorded | base, launch differences, compiler, core map, load, configure line, code checks 1 to 10 above |
| The entries of section 6 | all pass on the base; no failure to carry |
| The reproducible outputs | with `SIMPLE_SEED=1`, the 13 result files reproduce within every pair at 1 and 16 threads on all three sets |
| The stage's times with spreads | the table of `rec3D accumulation` above |
| Their split | tree A's table and tree B's split |
| Decision 14's premise | holds: 0.91 and 0.84 of the stage at sixteen threads |

Decisions taken under delegation: `SIMPLE_SEED=1` for every production case (the base does not reproduce without
it); timings taken under a foreign build replaced, their bytes kept; tree B's preparation meeting made explicit to
read its wait, and tree B run at sixteen threads as well; tree A also run without the seed, to size the measured
planning; code check 10's precision is not a stop.

Kept for later phases under `scratch/keep/`: `build_base` and `src_base`; the base outputs
`rec3d_{6vxx,strep,bgal}/base_t{1,16}_{a,b,c}/1_reconstruct3D` (Phase 3 compares the new build's against them);
`scripts/run_rec3d_v2.sh` (one case, with the wait of ruling R1 and an optional seed), `cmp_dirs.sh`,
`check_foreign.py`, `p0_collect.py`, `tools/env.sh`, `build_tree.sh`, `load_sampler.sh`; the timer patches and the
patched sources (`src_t14a`, `src_t14b`; their build trees are deleted).

In short: the base builds and passes its gate in Release and Debug, and every entry passes. The PCG reconstruction
reproduces its results only with a fixed seed, and then reproduces every map within a team on all three sets and
across teams on streptavidin. Nearly all of the stage is `accumulate_batch` wherever there are many particles (91 %
and 84 % at sixteen threads), today's loop scales five to seven times on sixteen cores, and its threads spend 32
to 53 % of their time waiting at the meetings this plan removes.

### Phase 1, 2026-11-30 (dell2): the benchmark and today's loop's table

Files changed in this phase:

- `src/main/commanders/test/simple_commanders_test_highlevel_recbench.f90`: the body of `pcg_accum_bench`, a second
  entry beside `rec_insert_bench` (`exec_test_pcg_accum_bench`, its cell `pcg_bench_case`, the arm `run_pcg_arm`,
  the planes `make_pcg_planes`). It shares the file's fixtures (`make_poses`), the row writer and the load reading.
  The two entries now read their keys through one routine (`read_bench_keys`) instead of a second copy, the row
  writer takes the file name, and the word counters compare one layer at a time, so that a comparison at box 256
  needs no copy of the whole volume (their names no longer say numerator and density);
- `src/main/commanders/test/simple_commanders_test_highlevel.f90` (its commander type and interface),
  `src/main/exec/simple_test_exec_highlevel.f90` (its route),
  `src/main/ui/simple_test/simple_test_ui_highlevel.f90` (its program and keys),
  `doc/policies/test_environment_policy.md` (its row in section 1.3);
- this note (this entry). No production file changed.

**The entry.** `simple_test_exec test=pcg_accum_bench` builds a PCG reconstructor (`new` at the box, `set_sym` of
the point group) and synthetic planes on its plane limits (`get_lims2`, the square around the full disk of both
signs of h): random complex values, one weight per plane in [0.5, 1.5), a noise spectrum (the inverse of 1 + 0.15 r
over the native shells r), one contrast transfer function for all planes (300 kV, Cs 2.7 mm, amplitude contrast
0.1, defocus 1.5 and 1.7 microns at 30 degrees), shifts drawn in [-2, 2] pixels, and the orientation fixtures of
`rec_insert_bench` (`uniform`, `top`, `side`, `tilt`, `cube`); `prep_particles` takes the records, so the plane
values are prepared inside the accumulation as in production. A fixed seed per fixture and box. It uses the
reconstructor's public calls only (`new`, `set_sym`, `get_lims2`, `prep_particles`, `begin_accum`,
`accumulate_batch`, `get_raw_accum`, `kill`). Per cell (fixture, box, point group) it accumulates the batch once at
one thread as the reference, then a warm round and `niter` timed rounds (7; 3 at one thread) at the team `nthr`;
`begin_accum` zeroes the accumulators before each batch, outside the timed time. Every round's right-hand side `B`
and density `D` (`get_raw_accum`) are compared word for word with the reference, and a row per arm is appended to
`./pcg_accum_bench.tsv` in `rec_insert_bench`'s columns: fixture, box, planes, point group, symmetry copies, team,
processors available (which names the `taskset` core set), arm (`plane`: `accumulate_batch` with the whole batch,
today's loop), the range count and lattice index (zero until Phase 2; the columns keep their names `slabs` and
`axis`), rounds, median, minimum and maximum seconds of the batch, the most differing words of `B` (column
`diff_words_cmat`) and of `D` (`diff_words_rho`) over the rounds, and the load before the cell. Keys, all existing
parameters (none added): `suite` (the fixture; `list`), `box`, `pgrp`, `nptcls` (planes, 500), `niter`, `nthr`;
without them it runs every fixture, boxes 96, 160 and 256 and c1, c4 and d2. No registry row and no CTest entry.

Checks before the table. The fast gate passes on the build with the entry (15 of 15,
`scratch/logs/p1_fastgate1.log`); its registry check prints nothing when it passes, and run on its own
(`scripts/check_test_registry.py . --verbose`) it finds 56 test programs and 56 router cases, consistent. A smoke
run at box 32 (every fixture and point group, teams 1, 2, 3, 4, 8 and 16, two rounds; `scratch/p1_smoke`) gives
zero differing words in all 90 rows. The bounds-checked Debug build (`repo/build_debug`, rebuilt) runs the entry
clean at 1 and 4 threads and the reworked `rec_insert_bench` clean at 4 (`scratch/p1_debug`). Planted control, in a
scratch tree only (`scratch/keep/patches/p1ctl_half_swap.patch`, made by `keep/scripts/make_p1ctl.py`): the timed
arm accumulates the batch's second half before its first, the same sums in another order; every cell then differs
from the reference, by 9,766 to 158,337 words of `B` and 4,463 to 76,873 of `D` at box 32, the same at 1 and 4
threads, so the comparison sees a change of order. Memory: the largest cell (box 256, d2) peaks at 5.4 GiB resident
(`/usr/bin/time`, `scratch/p1_mem`): the accumulators, the reference copy, the round's copy and the planes; the
machine has 61 GB.

**The table** (decision 10). The install was frozen first (`scratch/keep/frozen/p1_plane`). Two sweeps, A then B,
each one invocation per core set: `taskset -c 0 nthr=1`, `0-1` with 2, `0-3` (the performance cores) with 4, `4-11`
(the efficiency cores) with 8, `0-11` with 12, `0-15` with 16; every fixture, box and point group per invocation,
45 cells per team (`scratch/keep/scripts/p1_table.sh`; results
`scratch/keep/bench/p1/{A,B}/t<n>/pcg_accum_bench.tsv`, the loads and times of every invocation in
`bench/p1/table_info.txt`). Sweep A ran from 07:48 to 09:45, sweep B from 09:45 to 11:43. Before each invocation
the script waits for a quiet machine (one-minute load below 2 and under one core busy, the package below 55 degrees
C for at most 10 minutes; ruling R1's 30 minutes, after which it would stop); the one-minute load at the
invocations' starts was 1.0 to 2.0, the decay of the run's own preceding invocation.

Load (ruling R1). A sampler recorded the load, the package temperature and the three busiest processes every 5 s
(`scratch/logs/load_sampler_p1.log`), and the script logged when each row landed (`cells.txt` per invocation), so
each cell has its window. `keep/scripts/p1_check_cells.py` flags a cell when a process that is not this run's took
over 20 % of a core inside it. Another session on the machine compiled Fortran and ran its tests from 08:03 to
08:07 (`f951`, `python3`, `mlxf_test_exec`; load up to 5.0), and three single `du` processes ran at 07:57, 10:41
and 11:11: ten cells were flagged, eight of sweep A's one-thread invocation (seven in the burst, one at the first
`du`) and one each of sweep B at 4 and 12 threads. Nine of them were retaken alone with their invocation's core set
and team (`keep/scripts/p1_retake.sh`, into `bench/p1/<sweep>/t<n>_retake`); the tenth, cube 96 d2 at one thread,
was flagged only by a later audit that counted `python3` as foreign (the run ran none then). Those first retakes
started one to six minutes after sweep B's sixteen-thread invocation, and one of them carried that heat: cube 96 c4
at one thread took 1.923 s against 1.610 s in sweep B and 1.677 s alone a little later, so a single performance
core moves by several percent with the package's temperature. The seven one-thread cells of the burst were
therefore retaken cold (`keep/scripts/p1_retake2.sh`, `bench/p1/A/t1_retake2`; six of them a second time) as the
gridding run retook its cells: after a cool-down to below 45 degrees C and a load below 1, one process per cell,
one after another. Against them the burst had made the cells run up to 32 % slow (cube 160 c4 was flagged but not
slow); they agree with sweep B within 0.2 to 1.7 % and replace the first retakes, which are kept. The cells flagged
at a `du` keep their first retakes (side 160 c4 at one thread 6.419 s, 0.2 % from sweep B). Every retaken cell is
clean in the audit. Sweep B's first three one-thread cells ran 1.3 to 2.7 % above sweep A's, right after sweep A's
sixteen-thread invocation (the run's own heat, not a foreign load); they were kept, and their spread loosens their
bounds a little (at most 1.053).

Bytes. Zero differing words of `B` and of `D`, in every round of every cell, at teams 1, 2, 4, 8, 12 and 16 in both
sweeps and in every retake; at a team of 3 (`taskset -c 0-2`, one timed round, all 45 cells, `bench/p1/bytes_t3`);
and in 20 timed rounds of each fixture's largest cells at sixteen threads (box 256, d2, `bench/p1/repeat20`):
**today's loop's bytes do not depend on the team.**

Today's loop, never timed on this machine before: seconds per batch of 500 planes, the mean of the two sweeps,
geometric mean over the five fixtures and three point groups (core set in brackets):

| Box | 1 (0) | 2 (0-1) | 4 (0-3) | 8 (4-11) | 12 (0-11) | 16 (0-15) |
| --- | --- | --- | --- | --- | --- | --- |
| 96 | 0.9896 | 0.5404 | 0.3520 | 0.3382 | 0.2819 | 0.3194 |
| 160 | 3.1981 | 1.6932 | 1.0031 | 0.8899 | 0.7166 | 0.7293 |
| 256 | 9.3152 | 4.9487 | 2.8561 | 2.4146 | 1.9229 | 1.8265 |

Scaling against one thread (the cell at one thread over the cell at the team), geometric mean over fixtures and
point groups, lowest and highest cell in brackets:

| Box | 2 (0-1) | 4 (0-3) | 8 (4-11) | 12 (0-11) | 16 (0-15) |
| --- | --- | --- | --- | --- | --- |
| 96 | 1.83 [1.66, 1.99] | 2.81 [1.97, 3.48] | 2.93 [1.53, 4.44] | 3.51 [1.55, 6.22] | 3.10 [1.39, 5.40] |
| 160 | 1.89 [1.76, 1.98] | 3.19 [2.61, 3.61] | 3.59 [2.28, 4.77] | 4.46 [2.31, 6.86] | 4.38 [2.00, 7.43] |
| 256 | 1.88 [1.80, 1.93] | 3.26 [2.85, 3.54] | 3.86 [2.65, 4.62] | 4.84 [2.95, 6.27] | 5.10 [2.74, 7.21] |

- The loop scales almost fully on two performance cores (1.8 to 1.9 times), three times on four, and at most five
  times on the whole machine. Sixteen threads are 13 % slower than twelve at box 96, 2 % slower at 160 and 5 %
  faster at 256 (geometric means; per cell 0.86 to 1.21).
- The orientation decides the scaling: at box 256, c1, sixteen threads, side views run 7.1 times faster than at one
  thread, uniform planes 6.8, cube 5.2, tilt 4.5 and top views only 2.9. A top view lies across the third lattice
  index, so its windows fall into a few slabs, which a few threads own while the others wait at each meeting
  (inferred from the ownership rule; decision 5's choice of index is meant for this case). At one thread top views
  are the fastest (0.62 of the uniform planes' time at box 256, geometric mean over the point groups), their
  deposits staying in a few layers.
- Decision 9 (b)'s cell (uniform, box 160, c1) takes 1.656 s at one thread, 0.260 s at twelve and 0.243 s at
  sixteen.
- Against the gridding reconstructor's per-plane loop on the same fixtures (that run's Phase 1), the PCG's loop
  takes 2.4 to 2.7 times as long at one thread and 1.3 to 2.2 times at sixteen.

Spread and frozen bounds (decision 9 (a)). The spread of a cell is max(A, B) / min(A, B) - 1 of its two medians;
its bound, 1 + max(0.03, 2 x spread), is the most the batch walk may take relative to today's loop in that cell in
Phase 2. Frozen before any walk exists in `scratch/keep/bounds/p1_bounds.tsv` (read-only, sha256
`5ce2bccc4df92e02...`), made by `scratch/keep/scripts/p1_bounds.py` (the gridding run's script, reading this table;
a retake replaces its cell). A first computation, before the cold retakes, is kept as `bounds/p1_bounds_first.tsv`;
it gave cube 96 c4 at one thread a bound of 1.389 from the warm first retake.

| Team (CPUs) | Spread, median | Spread, highest | Its cell | Cells at 1.03 | Cells above | Highest bound |
| --- | --- | --- | --- | --- | --- | --- |
| 1 (0) | 0.0031 | 0.0265 | uniform 96 c4 | 40 | 5 | 1.053 |
| 2 (0-1) | 0.0014 | 0.0074 | cube 96 c1 | 45 | 0 | 1.030 |
| 4 (0-3) | 0.0017 | 0.0055 | cube 96 c1 | 45 | 0 | 1.030 |
| 8 (4-11) | 0.0037 | 0.0741 | top 160 c1 | 42 | 3 | 1.148 |
| 12 (0-11) | 0.0175 | 0.0802 | top 96 c1 | 19 | 26 | 1.160 |
| 16 (0-15) | 0.0110 | 0.0735 | top 160 c1 | 26 | 19 | 1.147 |

On the performance cores the spreads are small (at most 0.7 % at two and four threads); at one thread the five
bounds above 1.03 come from the warm start of sweep B (uniform 96 c4 and d2), from cube 96 (c1 and c4, their cold
retakes against sweep B) and from tilt 96 d2 (1.2364 s in sweep B against 1.2087 s in A, mid-sweep, cause not
found); on the efficiency cores and the mixed sets the spreads are larger and scattered, the loop's own variation
on cores of different kinds. Every cell, spread in % (from the two medians) / the bound as frozen:

| Fixture, box, group | 1 | 2 | 4 | 8 | 12 | 16 |
| --- | --- | --- | --- | --- | --- | --- |
| uniform 96 c1 | 1.3 / 1.0300 | 0.1 / 1.0300 | 0.2 / 1.0300 | 1.1 / 1.0300 | 0.2 / 1.0300 | 3.9 / 1.0772 |
| uniform 96 c4 | 2.6 / 1.0529 | 0.2 / 1.0300 | 0.3 / 1.0300 | 0.8 / 1.0300 | 1.2 / 1.0300 | 1.0 / 1.0300 |
| uniform 96 d2 | 1.9 / 1.0375 | 0.0 / 1.0300 | 0.0 / 1.0300 | 0.9 / 1.0300 | 1.6 / 1.0328 | 0.6 / 1.0300 |
| uniform 160 c1 | 0.1 / 1.0300 | 0.1 / 1.0300 | 0.1 / 1.0300 | 0.4 / 1.0300 | 0.5 / 1.0300 | 2.1 / 1.0418 |
| uniform 160 c4 | 0.2 / 1.0300 | 0.2 / 1.0300 | 0.0 / 1.0300 | 0.6 / 1.0300 | 0.3 / 1.0300 | 0.0 / 1.0300 |
| uniform 160 d2 | 0.3 / 1.0300 | 0.3 / 1.0300 | 0.3 / 1.0300 | 0.2 / 1.0300 | 0.3 / 1.0300 | 1.1 / 1.0300 |
| uniform 256 c1 | 0.4 / 1.0300 | 0.1 / 1.0300 | 0.4 / 1.0300 | 0.7 / 1.0300 | 4.4 / 1.0890 | 0.7 / 1.0300 |
| uniform 256 c4 | 0.2 / 1.0300 | 0.1 / 1.0300 | 0.1 / 1.0300 | 0.5 / 1.0300 | 1.7 / 1.0335 | 0.1 / 1.0300 |
| uniform 256 d2 | 0.2 / 1.0300 | 0.0 / 1.0300 | 0.0 / 1.0300 | 0.3 / 1.0300 | 2.3 / 1.0457 | 0.3 / 1.0300 |
| top 96 c1 | 0.2 / 1.0300 | 0.2 / 1.0300 | 0.4 / 1.0300 | 0.4 / 1.0300 | 8.0 / 1.1603 | 2.1 / 1.0415 |
| top 96 c4 | 1.0 / 1.0300 | 0.0 / 1.0300 | 0.2 / 1.0300 | 1.7 / 1.0339 | 1.3 / 1.0300 | 2.4 / 1.0482 |
| top 96 d2 | 0.7 / 1.0300 | 0.1 / 1.0300 | 0.2 / 1.0300 | 0.8 / 1.0300 | 2.7 / 1.0547 | 0.6 / 1.0300 |
| top 160 c1 | 0.2 / 1.0300 | 0.1 / 1.0300 | 0.2 / 1.0300 | 7.4 / 1.1482 | 2.6 / 1.0518 | 7.3 / 1.1470 |
| top 160 c4 | 0.2 / 1.0300 | 0.2 / 1.0300 | 0.2 / 1.0300 | 0.3 / 1.0300 | 1.0 / 1.0300 | 0.1 / 1.0300 |
| top 160 d2 | 0.5 / 1.0300 | 0.4 / 1.0300 | 0.1 / 1.0300 | 0.3 / 1.0300 | 2.7 / 1.0532 | 2.6 / 1.0512 |
| top 256 c1 | 0.3 / 1.0300 | 0.0 / 1.0300 | 0.0 / 1.0300 | 0.0 / 1.0300 | 0.2 / 1.0300 | 2.6 / 1.0528 |
| top 256 c4 | 0.4 / 1.0300 | 0.1 / 1.0300 | 0.3 / 1.0300 | 0.1 / 1.0300 | 2.8 / 1.0567 | 1.9 / 1.0383 |
| top 256 d2 | 0.3 / 1.0300 | 0.0 / 1.0300 | 0.2 / 1.0300 | 0.1 / 1.0300 | 1.8 / 1.0350 | 0.4 / 1.0300 |
| side 96 c1 | 0.3 / 1.0300 | 0.2 / 1.0300 | 0.1 / 1.0300 | 0.4 / 1.0300 | 1.4 / 1.0300 | 2.0 / 1.0401 |
| side 96 c4 | 0.1 / 1.0300 | 0.2 / 1.0300 | 0.0 / 1.0300 | 1.0 / 1.0300 | 1.7 / 1.0344 | 2.6 / 1.0528 |
| side 96 d2 | 0.0 / 1.0300 | 0.2 / 1.0300 | 0.0 / 1.0300 | 0.6 / 1.0300 | 0.5 / 1.0300 | 1.3 / 1.0300 |
| side 160 c1 | 0.3 / 1.0300 | 0.2 / 1.0300 | 0.3 / 1.0300 | 0.4 / 1.0300 | 0.6 / 1.0300 | 0.7 / 1.0300 |
| side 160 c4 | 0.2 / 1.0300 | 0.0 / 1.0300 | 0.3 / 1.0300 | 0.3 / 1.0300 | 0.4 / 1.0300 | 1.7 / 1.0336 |
| side 160 d2 | 0.0 / 1.0300 | 0.2 / 1.0300 | 0.3 / 1.0300 | 0.2 / 1.0300 | 0.0 / 1.0300 | 1.0 / 1.0300 |
| side 256 c1 | 0.2 / 1.0300 | 0.1 / 1.0300 | 0.2 / 1.0300 | 0.1 / 1.0300 | 4.0 / 1.0796 | 0.1 / 1.0300 |
| side 256 c4 | 0.1 / 1.0300 | 0.1 / 1.0300 | 0.0 / 1.0300 | 0.2 / 1.0300 | 2.5 / 1.0502 | 0.1 / 1.0300 |
| side 256 d2 | 0.1 / 1.0300 | 0.2 / 1.0300 | 0.1 / 1.0300 | 0.2 / 1.0300 | 2.5 / 1.0508 | 0.2 / 1.0300 |
| tilt 96 c1 | 0.7 / 1.0300 | 0.5 / 1.0300 | 0.1 / 1.0300 | 2.9 / 1.0575 | 5.2 / 1.1042 | 4.1 / 1.0830 |
| tilt 96 c4 | 0.6 / 1.0300 | 0.2 / 1.0300 | 0.2 / 1.0300 | 0.7 / 1.0300 | 3.8 / 1.0770 | 0.5 / 1.0300 |
| tilt 96 d2 | 2.3 / 1.0460 | 0.0 / 1.0300 | 0.0 / 1.0300 | 0.4 / 1.0300 | 1.2 / 1.0300 | 5.1 / 1.1014 |
| tilt 160 c1 | 1.0 / 1.0300 | 0.2 / 1.0300 | 0.1 / 1.0300 | 0.1 / 1.0300 | 2.8 / 1.0568 | 3.8 / 1.0763 |
| tilt 160 c4 | 0.3 / 1.0300 | 0.1 / 1.0300 | 0.0 / 1.0300 | 0.4 / 1.0300 | 5.6 / 1.1122 | 1.1 / 1.0300 |
| tilt 160 d2 | 0.4 / 1.0300 | 0.1 / 1.0300 | 0.3 / 1.0300 | 0.1 / 1.0300 | 3.4 / 1.0681 | 1.5 / 1.0300 |
| tilt 256 c1 | 0.1 / 1.0300 | 0.0 / 1.0300 | 0.2 / 1.0300 | 0.4 / 1.0300 | 0.3 / 1.0300 | 5.5 / 1.1093 |
| tilt 256 c4 | 0.2 / 1.0300 | 0.1 / 1.0300 | 0.5 / 1.0300 | 0.1 / 1.0300 | 0.2 / 1.0300 | 0.2 / 1.0300 |
| tilt 256 d2 | 0.2 / 1.0300 | 0.1 / 1.0300 | 0.2 / 1.0300 | 0.1 / 1.0300 | 2.3 / 1.0454 | 1.8 / 1.0356 |
| cube 96 c1 | 1.6 / 1.0328 | 0.7 / 1.0300 | 0.6 / 1.0300 | 0.1 / 1.0300 | 0.5 / 1.0300 | 2.8 / 1.0553 |
| cube 96 c4 | 1.7 / 1.0345 | 0.2 / 1.0300 | 0.2 / 1.0300 | 0.4 / 1.0300 | 2.5 / 1.0494 | 2.4 / 1.0483 |
| cube 96 d2 | 1.2 / 1.0300 | 0.4 / 1.0300 | 0.5 / 1.0300 | 0.8 / 1.0300 | 0.5 / 1.0300 | 0.8 / 1.0300 |
| cube 160 c1 | 0.4 / 1.0300 | 0.4 / 1.0300 | 0.4 / 1.0300 | 0.6 / 1.0300 | 2.1 / 1.0419 | 2.0 / 1.0398 |
| cube 160 c4 | 0.6 / 1.0300 | 0.2 / 1.0300 | 0.1 / 1.0300 | 0.3 / 1.0300 | 4.6 / 1.0928 | 0.5 / 1.0300 |
| cube 160 d2 | 0.1 / 1.0300 | 0.1 / 1.0300 | 0.2 / 1.0300 | 0.2 / 1.0300 | 3.2 / 1.0631 | 0.1 / 1.0300 |
| cube 256 c1 | 1.1 / 1.0300 | 0.0 / 1.0300 | 0.1 / 1.0300 | 0.3 / 1.0300 | 0.7 / 1.0300 | 0.1 / 1.0300 |
| cube 256 c4 | 0.2 / 1.0300 | 0.2 / 1.0300 | 0.0 / 1.0300 | 0.1 / 1.0300 | 3.7 / 1.0739 | 1.0 / 1.0300 |
| cube 256 d2 | 0.1 / 1.0300 | 0.1 / 1.0300 | 0.1 / 1.0300 | 0.3 / 1.0300 | 5.6 / 1.1123 | 0.4 / 1.0300 |

After the table, an independent review of the diff and of this entry found no defect; its points were applied: the
unknown-fixture error names the program again, `suite=list` returns before reading the other keys (as before), an
unused ridge constant is gone, the timed arm's planes are declared `contiguous`, and the help says the per-particle
loop. Nothing the table timed changed. Rebuilt, the entry runs clean at box 32 at 1 and 4 threads (zero differing
words), `rec_insert_bench` runs, and the fast gate passes 15 of 15 (`scratch/logs/p1_fastgate_final.log`).

**Exit.**

| Exit item | Met by |
| --- | --- |
| The entry runs from the installed build | every row above came from `simple_test_exec` of the installed tree (the frozen copy) |
| The fast gate and its registry check pass | 15 of 15 before the table and after the review's edits; `check_test_registry.py` and the command-line chain check pass |
| Today's loop's seconds and scaling per core set and box | the two tables above; every cell in the TSV files |
| The spread per cell and the frozen bounds | the tables above and `scratch/keep/bounds/p1_bounds.tsv` (read-only) |
| Whether today's loop's bytes depend on the team | they do not: zero differing words at 1, 2, 3, 4, 8, 12 and 16 threads and in 20 repeats at 16 |

Decisions taken under delegation: the keys above (existing parameters only) and the columns of `rec_insert_bench`
(`slabs` and `axis` will hold the range count and the lattice index); the benchmark's constants stay in its
submodule, as `rec_insert_bench` keeps its own; one key reader for both entries and per-layer word counters; the
per-cell audit and retakes under ruling R1, and the cold second retake of the one-thread cells; the bytes-only
checks at three threads and twenty repeats.

In short: today's PCG loop gives the same bytes at every team; it scales almost fully on two performance cores but
only three to five times on the whole machine, worst for top views and small boxes, and on all sixteen cores it is
no faster than on twelve except at box 256. The bounds the batch walk must meet are frozen: 1.03 on the performance
cores, up to 1.05 at one thread and up to 1.16 on the mixed sets where today's loop itself varies.

### Phase 2, 2026-11-30 (dell2): the batch walk

(Written in steps: the layout protocol's result below went into this note before the judged table was run.)

**Decision 4's layout protocol** (`scratch/keep/scripts/p2_layout.sh`, results `scratch/keep/bench/p2/layout`,
12:58 to 14:24). Three scratch trees from one copy of this checkout (`scratch/keep/src_lay_{W1,W2,E2}`, patches
`scratch/keep/patches/layout_{W1,W2,E2}.patch`, made by `keep/scripts/make_layout.py`): W1, ranges of equal
estimated work, one per thread, static schedule (the repository's code); W2, the same with two ranges per thread
under `schedule(dynamic,1)`; E2, ranges of equal thickness, two per thread, dynamic. In each tree the benchmark
times only the `batch` arm; every round's bytes are still compared with the per-particle loop at one thread. Six
passes, the trees in an order rotating from pass to pass; per pass, teams of 4 (CPUs 0-3, the performance cores), 8
(4-11, the efficiency cores) and 16 (0-15); c1, every fixture (all of them take ranges: the walk has no fallback
yet), boxes 96, 160 and 256, three timed rounds after a warm one. Before each invocation the script waits for under
one core busy (ruling R1); the load sampler and the per-cell audit flagged two of the 810 cells, for one
five-second sample of a system process (`landscape-sysinfo`, 75 % of one core; no load above 2 that was not the
run's own), so none was retaken. Zero differing words in every cell. Seconds of the batch per batch of 500 planes,
geometric mean over the five fixtures and the six passes:

| Layout | 4 thr, box 96 | 4 thr, box 160 | 4 thr, box 256 | 8 thr, box 96 | 8 thr, box 160 | 8 thr, box 256 | 16 thr, box 96 | 16 thr, box 160 | 16 thr, box 256 | Geometric mean | Over the lowest |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| W1 | 0.1148 | 0.3703 | 1.0850 | 0.0910 | 0.2763 | 0.7902 | 0.0617 | 0.1577 | 0.4416 | 0.2509 | 1.000 |
| W2 | 0.1144 | 0.3446 | 1.0230 | 0.0993 | 0.2729 | 0.7851 | 0.0690 | 0.1684 | 0.4451 | 0.2542 | 1.013 |
| E2 | 0.1191 | 0.3573 | 1.0410 | 0.1054 | 0.2971 | 0.8505 | 0.0689 | 0.1700 | 0.4560 | 0.2643 | 1.054 |

**The rule picks W1**: its geometric mean is the lowest, in every one of the six passes (0.2499 to 0.2524 s against
0.2533 to 0.2552 for W2 and 0.2634 to 0.2649 for E2). Per team, against W1: two ranges per thread win on the four
performance cores (W2 4.4 % faster, E2 1.3 %) and lose on the eight efficiency cores (W2 2.3 %, E2 10.2 % slower)
and on all sixteen (W2 6.3 %, E2 7.5 % slower); equal thickness loses most on the `cube` fixture (22.5 % slower),
whose deposits crowd into a few layers. The repository keeps W1 and loses the constants and branches that selected
the others (`keep/scripts/apply_w1.py`). Files changed in this phase:

- `src/main/volume/simple_pcg_lattice.f90`: new routines only, after the existing ones, and one `public` line:
  `range_k_interval` (the k-interval of a plane row holding every window that reaches given layers along the second
  or the third lattice index, the twin of `slab_k_range`), `scatter_window_pair_range` and
  `scatter_window_pair_nowrap_range` (the pair deposits restricted to the taps of a range, statement for statement
  those of `scatter_window_pair` and `scatter_window_pair_nowrap`); the existing `rim_row_start` made public, its
  body unchanged.
- `src/main/volume/simple_reconstructor_pcg.f90`: the walk (`accumulate_walk`, `range_layout`, `walk_range`, the
  constant `PCG_ACC_CHUNK_BYTES`), the optional range count and the reported geometry on `accumulate_batch`, the
  tester's interface; rulings R6 and R7's two hunks (below, each under its own heading).
- new `src/main/volume/simple_reconstructor_pcg_tester.f90` (a submodule of the operator's module) and its suite
  row and `suite=` help (`src/main/commanders/test/simple_commanders_test_class.f90`,
  `src/main/ui/simple_test/simple_test_ui_class.f90`);
- `src/main/commanders/test/simple_commanders_test_highlevel_recbench.f90` and
  `src/main/ui/simple_test/simple_test_ui_highlevel.f90`: the benchmark's `batch` arm;
- this note (rulings R6 and R7 in section 3 and in the file table, this entry).

**The walk.** `accumulate_batch` now runs the batch walk unless `nranges=0` asks for today's loop
(`accumulate_rhs_density`, unchanged); the optional outputs `ranges_used` and `index_used` report the walk's
geometry of the first chunk. `accumulate_walk` cuts the batch into chunks whose prepared plane values fit in
`PCG_ACC_CHUNK_BYTES` (256 MB, decision 3; at box 256 a chunk holds 338 particles, so a batch of 500 has two) and,
per chunk:

1. fills the chunk's two prepared arrays (the CTF-weighted, shifted, noise-whitened plane value and |T|^2 of every
   sample) by `prepare_fused_planes` itself, the whole team calling it once per particle so that its work-sharing
   loop splits each plane, as today's loop does;
2. places the ranges (`range_layout`): a histogram of the chunk's deposited samples per layer by their window's
   centre, from every third row and column, for the second and the third lattice index at once (one parallel
   region, a column per thread), and for each index the contiguous partition into at most one range per thread
   whose heaviest range is lightest, a range costing the samples whose window reaches it plus a third of the window
   layers they put inside it (the gridding run's ruling R6, bisection on the bound and a greedy fill); the index
   whose heaviest range is lighter is taken, the third on a tie (decision 5);
3. walks the ranges (`walk_range`, one parallel loop over the ranges, static): each thread takes the chunk's
   particles in order and, per symmetry copy, sweeps the plane's rows once over the k-interval that can reach its
   range (`range_k_interval`), deposits the windows of even slabs at once, keeps the windows of odd slabs in row
   order in a per-thread buffer and deposits them after the sweep, then visits the rim (the two segments per row of
   `scatter_rim`) for the windows that wrap around the lattice's edge; every deposit adds only the taps inside the
   thread's range. A range away from both ends of its index visits only its own k-interval of the rim: a window
   that wraps along that index reaches only the `wdim - 1` layers at either end.

Why the bytes are today's: an element's windows of one phase all start in one slab (a window spans three layers,
slabs are three layers thick, consecutive slabs alternate in parity), so a sweep in row order filtered by the
slab's parity meets them in the order today's slab sweep does; the odd buffer keeps that order; the wrapping
windows come last in row order as in today's `single`; a window counts only where today's k-interval of its slab
holds it (the defect below); and every statement that computes a sample's window, weights and additions is today's
(`plane_loc`, `apod_mat_3d_fast`, the same deposit statements, `prepare_fused_planes` for the values, the rotation
by the same `matmul` statement).

**A defect found in review and fixed before any timing was judged.** An independent review of the walk found that
the k-intervals are not supersets when a rotation's slope along the owned index, `rot(2,idx)`, is tiny but not
zero: the computed `loc` then departs from the interval's straight line by more than its one-sample margin, so some
windows lie outside the interval while their `nint(loc)` puts them in its slab. Such rotations occur in production:
an in-plane angle of exactly 180 degrees (a discrete in-plane search stores it) gives `rot(2,3)` of about 1e-7 in
single precision. Today's `slab_k_range` has the same margin, so **today's loop drops some windows of such
rotations from both accumulators** (the reviewer's single-precision emulation: 21 windows in 2 of 4,000 rotations
with an in-plane angle of 180 degrees at box 256, c1); the first walk dropped a different set. A tester case built
for it (rows whose slab or range threshold lies far from the centre, where the rounding is coarsest, with slopes of
1e-7 and -8.7e-8, and axis-aligned rotations whose slope is zero) failed 28 of its checks on that walk. The fix, in
the new code only: `range_k_interval` widens its interval by the rounding of `loc` in k-steps (a few spacings of
the largest `|loc|`, divided by the slope; the whole row when the slope is lost in the rounding), so it holds every
window that reaches the range; and `walk_range` keeps a window only if its k lies in today's interval of its own
slab (`slab_k_range` of that slab, the same pure routine with the same arguments, cached per row), so the walk
deposits exactly the windows today's loop deposits, its drops included. The case then passes. Today's drop is left
as it is (contract 2 and section 4: fixing it changes bytes); it is reported for the maintainer. The layout
protocol above ran before the fix, which adds the same per-window test to every layout; the walk at box 256, d2,
sixteen threads took 1 to 2 % longer after it.

**The tester** (`simple_reconstructor_pcg_tester.f90`, suite `pcg_batch_accumulation` of `unit_reconstruction`, 359
checks, about 1 s; every case compares the open accumulators of a second operator word for word, through `transfer`
to integers, with today's loop on the same particles at one thread):

- the walk with forced ranges along both indices: one range, three equal ones, one layer each, one-layer ranges at
  either end around a thick middle, one-layer ranges in the dense middle, two-layer ranges at the ends where
  windows wrap; chunks of 1, 3, 7 and all 20 particles; boxes 16 and 32 (both have wrapping windows); c1 and d2;
  CTF on and off; one weight per particle, one of them zero (its samples are empty), and a noise spectrum; teams of
  one and four;
- the rule with its own range count, with one and with three ranges, and per chunk of three particles (the index
  may change from chunk to chunk); the batch given in two calls;
- degenerate rotations (above), at every layout above, both indices, c1 and d2, teams of one and four;
- the planted control: the same particles in reverse order, walked with four ranges, differ from today's loop in
  forward order, and equal today's loop in the same reverse order;
- ruling R6's zeros and ruling R7's work image (below).

The planted control is data only (the particles reversed), so nothing of it is in the shipped code path.

**Deviation from decision 3.** The decision asked for the chunk's values to be filled in parallel over particles by
a kernel that `prepare_fused_planes` also calls. They are filled by `prepare_fused_planes` itself, the whole team
calling it per particle so that its work-sharing loop splits each plane, as today's loop does. Two copies of that
loop would be two compilations of the same arithmetic (sines, cosines, products that the compiler may contract or
vectorize differently), and decision 9 (c)'s production bytes, a gate no ruling may waive, need the values word for
word; with the routine itself the values are today's by construction and `prepare_fused_planes` is not edited by
one character. The cost is one meeting of the team per particle in the preparation (none in the walk): about 500
barriers per batch.

**The benchmark's `batch` arm.** `pcg_accum_bench` now times two arms alternating within each round in one process:
`plane` (`accumulate_batch` with `nranges=0`, today's loop) and `batch` (the walk by its rule); its `slabs` and
`axis` columns hold the walk's range count and lattice index of the first chunk. Bytes as in Phase 1: every round
of both arms against today's loop at one thread.

**Bytes.** Zero differing words of `B` and `D`: in all 359 checks of the tester in Release (one and four threads)
and in the bounds-checked Debug build (`unit_reconstruction` passes there, 25 of 25 groups, no runtime error; the
only messages are array temporaries of the tester's reversed sections); in every round of every row of the judged
table (270 cells, both arms, six teams), of the layout protocol (810 cells) and of the band's re-measurements; and
in 20 timed rounds plus a warm one of each fixture's largest cells at sixteen threads (box 256, d2,
`scratch/keep/bench/p2/repeat20`), bit for bit. The planted control differs.

**The judged table** (decision 9 (a); `scratch/keep/bench/p2/table/A/t<n>/pcg_accum_bench.tsv`, the install frozen
first in `scratch/keep/frozen/p2_batch`; one sweep with `keep/scripts/p1_table.sh`, 14:56 to 17:56; judged by
`keep/scripts/p2_judge.py` against the frozen `bounds/p1_bounds.tsv`, result `bench/p2/table/judged.tsv`). Every
cell of Phase 1's table, both arms in one process, the core sets of decision 10; the same waits for a quiet machine
and the same per-cell audit (`logs/load_sampler_p2.log`): three cells overlapped one five-second sample of a single
`du` or `landscape-sysinfo` process, no load above 2 that was not the run's own, so none was retaken. Two cells
fell within 5 % of their bounds and were judged on the median of three invocations (`keep/scripts/p2_remeasure.sh`,
`bench/p2/remeasure`, 18:17 to 18:26): tilt, box 256, c1, two threads, first 1.041 against a bound of 1.030, then
0.958 and 0.959, median 0.959; tilt, box 256, d2, two threads, 0.984, 0.900 and 0.903, median 0.903. **Decision 9
(a) is met in all 270 cells**, so decisions 6 and 7 build nothing (ruling R5). The walk's batch over today's loop,
geometric mean over fixtures and point groups, lowest and highest cell in brackets:

| Box | 1 (0) | 2 (0-1) | 4 (0-3) | 8 (4-11) | 12 (0-11) | 16 (0-15) |
| --- | --- | --- | --- | --- | --- | --- |
| 96 | 0.880 [0.818, 0.946] | 0.843 [0.779, 0.906] | 0.733 [0.548, 0.867] | 0.598 [0.334, 0.835] | 0.508 [0.253, 0.793] | 0.429 [0.219, 0.684] |
| 160 | 0.920 [0.878, 0.972] | 0.899 [0.839, 0.952] | 0.836 [0.706, 0.947] | 0.693 [0.464, 0.899] | 0.568 [0.325, 0.816] | 0.491 [0.265, 0.739] |
| 256 | 0.931 [0.900, 0.977] | 0.913 [0.865, 0.966] | 0.873 [0.757, 0.926] | 0.763 [0.582, 0.905] | 0.630 [0.415, 0.801] | 0.559 [0.328, 0.801] |

Seconds of the walk per batch of 500 planes (geometric mean over fixtures and point groups), and its own scaling
against one thread:

| Box | 1 (0) | 2 (0-1) | 4 (0-3) | 8 (4-11) | 12 (0-11) | 16 (0-15) |
| --- | --- | --- | --- | --- | --- | --- |
| 96 | 0.8672 | 0.4551 (1.91) | 0.2589 (3.35) | 0.2030 (4.27) | 0.1435 (6.04) | 0.1392 (6.23) |
| 160 | 2.9254 | 1.5219 (1.92) | 0.8414 (3.48) | 0.6170 (4.74) | 0.4078 (7.17) | 0.3635 (8.05) |
| 256 | 8.6292 | 4.5762 (1.89) | 2.4974 (3.46) | 1.8486 (4.67) | 1.2084 (7.14) | 1.0349 (8.34) |

- The walk is faster than today's loop at every team, also at one thread (0.82 to 0.98: one sweep per row over the
  range's interval replaces one per slab, and the rim is visited per row segment), and its lead grows with the
  team: today's loop scales three to five times on sixteen cores, the walk six to eight. Sixteen threads are now
  faster than twelve at every box.
- The orientation matters as before but the other way round: top views, the worst case of today's loop, gain most
  (0.28 of today's time at sixteen threads, geometric mean), because the rule owns them along the second index
  (decision 5); uniform and side views gain least (0.68).
- The rule takes the second index in about two thirds of the cells at two and more threads (27 to 33 of 45), the
  third in the rest.

**Decision 9 (b)'s verdict: met.** Uniform planes, box 160, c1, sixteen threads: the walk takes 0.176 s against
today's loop's 0.245 s in the same process, 0.718 of it (the bound of the verdict is 0.80).

**Decision 1's count.** In none of the 270 judged cells does the walk lose to today's loop; one single invocation
(the tilt cell above, 1.041) did, its median of three did not.

**Ruling R6, parallel zeroing.** `begin_reduction` allocates the two accumulators without `source=` and zeroes them
in one `!$omp parallel do schedule(static)` over the third lattice index. Its callers are `begin_accum` (the
worker, from serial code) and the master's `prepare_distributed_half_job`, which prepares the even and odd jobs one
after the other outside the parallel sections that solve them, so it opens a top-level team like every other loop
of the file and no nested one. Tester: zeros word for word after `begin_accum` at one thread and at a team of four,
also after a batch (a weak check: freshly allocated pages read zero whatever the code does; the code writes the
same zero everywhere, so the bytes are today's). Timing: Phase 0's outer timers
(`keep/patches/t14a_outer_timers_on_p2.patch` on a copy of this code, `keep/scripts/p2_r6r7_runs.sh`, results
`scratch/keep/rec3d_p2`, table `scratch/keep/p2coll/tables.tsv`; `SIMPLE_SEED=1`, two takes per set and team, 17:56
to 18:17, start loads 0.9 to 2.0). The timer around `begin_accum` (it also holds the batch arrays' allocation),
seconds, against Phase 0's:

| Set | 1 thread | Phase 0 | 16 threads | Phase 0 |
| --- | --- | --- | --- | --- |
| 6vxx (box 192) | 0.431, 0.429 | 0.446 | 0.061, 0.061 | 0.441 |
| strep (box 128) | 0.137, 0.137 | 0.137 | 0.019, 0.020 | 0.138 |
| bgal (box 256) | 1.116, 1.134 | 1.152 | 0.143, 0.144 | 1.122 |

The rule, frozen in the ruling: on beta-galactosidase at sixteen threads 0.13 of Phase 0's time (at most 0.70
asked), and at one thread 1.116 and 1.134 s against 1.152 s (not slower, the two takes 1.6 % apart): **the hunk
ships.** The other serial pass over a whole accumulator inside the stage is the raw write (`write_raw_accum` packs
the h >= 0 half layer by layer): 0.33 s at box 256, 0.14 s at box 192, 0.04 to 0.05 s at box 128, at any team
(reported, not changed).

**Ruling R7, no FFT planning in a process that only accumulates.** `prep_particles` no longer ends with `call
self%ensure_wimg`. Every routine that uses the work image ensures it first or is reached only after one that does:
`embed_fft`, `fold_and_ifft`, `finalize_density_accum`, `ml_shrink_factor`, `apply_normal_matrixfree`,
`apply_normal_kernel_to`, `apply_fourier_diagonal` and `apply_precond_to` ensure it; `ifft_crop` is called only by
the last three after they ensured it; `build_ml_prior_from_density` only by `finalize_density_accum` after it
ensured it; `finalize_khat` only by `end_accum` after `finalize_density_accum`; `unshrink_by_ml_prior` starts with
`ml_shrink_factor`. So no call was added. FFTW planning in the image constructor sits in an `!$omp critical`, so a
work image made inside the master's parallel sections is safe. Tester: an operator after `prep_particles`,
`begin_accum`, `accumulate_batch` and the raw write holds no work image (the submodule reads the private component
directly; no procedure added), and `end_accum` makes it. `unit_reconstruction` (25 of 25), `lib_reconstruction` (11
of 11, 1994 assertions, eight threads, 159 s), `pcg_recon`, `pcg_frac_update` and `unit_heterogeneity` pass on the
final build (`scratch/keep/units_p2`). Decision 9 (c)'s seeded production bytes are Phase 3's. Reported: without
`SIMPLE_SEED`, at sixteen threads, `prep_particles` took 0.006, 0.16 and 0.24 s (6vxx, streptavidin,
beta-galactosidase) against Phase 0's 10.95, 4.31 and 18.35 s, and the stage 0.43, 5.85 and 10.66 s against 11.80,
13.84 and 33.43 s (the walk and R6 included; the planning's share is the `prep_particles` difference). Where the
planning went: in a shared-memory `reconstruct3D` the master's `end_accum` now makes the work image and pays the
measured planning once in the same process. A run without the seed took 10.8 s (6vxx), 3.2 s (streptavidin) and
21.0 s (beta-galactosidase) longer than with it, against 21.0, 7.1 and 39.7 s in Phase 0, where the worker planned
too; a distributed worker no longer plans at all.

**A finding for the maintainer**, from the review: today's loop drops the windows that its slab intervals miss for
rotations whose `rot(2,3)` is tiny but not zero (above). The walk reproduces the drop, so the bytes are today's;
fixing it changes bytes in `slab_k_range` (an existing routine) and needs a ruling.

**Contract 2.** `git diff -U0` of `simple_reconstructor_pcg.f90` has hunks at the base's lines 18, 29, 41, 147 and
225 (imports, the tester's export, the constant, the bindings, the interface), 720 (R7), 1113 to 1153 (R6 in
`begin_reduction`, the optional arguments of `accumulate_batch`) and an insertion after line 1656, the end of
`accumulate_rhs_density` (1583 to 1656), whose lines and those of `prepare_fused_planes` (2143 to 2208) are
untouched. `simple_pcg_lattice.f90` has the `public` line and an insertion before `end module`.

**Exit.**

| Exit item | Met by |
| --- | --- |
| Section 6's bytes in full | the tester (359 checks, Release and Debug), every benchmark row, the planted control differing, today's loop independent of the team (Phase 1), 20 repeats at 16 threads bit for bit |
| Decision 9 (a) in every cell | 270 of 270, two by the band rule's median of three |
| The table per core set | the tables above; every cell in `bench/p2/table/judged.tsv` |
| The layout protocol's table | above, before the judged table: W1 |
| Decisions 6 and 7 | not built: no judged cell missed its bound (ruling R5) |
| Decision 9 (b) | met, 0.718 |
| Rulings R6 and R7 | both hunks in, their tester cases pass, R6's rule met, R7's numbers reported |
| The gate | fast gate 15 of 15 on the final tree (`scratch/logs/p2_fastgate_final.log`) |

Decisions taken under delegation: the plane values filled by `prepare_fused_planes` itself (the deviation above);
one sweep per row with an odd-slab buffer instead of one per phase (the plan left how the sweeps find a parity's
windows to the run); the walk's test against today's slab interval and the widened row interval (the defect above);
the benchmark's batch arm only in the layout trees; no retake for single short system processes; `rim_row_start`
made public rather than copied.

Kept for later phases under `scratch/keep/`: `frozen/p2_batch` (the judged install), the bounds, the benchmark's
results under `bench/p2`, the layout and timer patches and scripts, `rec3d_p2`'s logs and bench files.

In short: the walk gives today's bytes in every case, at every team, and is faster than today's loop in every cell,
from 0.91 of its time at one thread to 0.49 at sixteen (geometric means), where today's loop scaled worst; its
layout is equal work with one range per thread; the parallel zeroing and the removal of the accumulating worker's
FFT planning are in, each with its own numbers.

### Phase 3, 2026-11-30 to 12-01 (dell2): production evidence and ruling R8

Phase 3 had two parts. Part A measured the code as Phase 2 left it: today's bytes. Part B applied ruling R8, which
the maintainer added after Phase 2's finding: fix the windows today's loop drops, inside this run, but only once
part A's evidence on today's bytes was complete and frozen.

Files changed in this phase (all by ruling R8; part A edits nothing):

- this note: ruling R8 in section 3, its exception in contract 2 and section 4, the file table's rows of the two
  volume files, this entry;
- `src/main/volume/simple_pcg_lattice.f90`: a private rule `row_k_interval` (the k-interval of a plane row holding
  every sample whose `loc` along an index lies in a band: widened by the rounding of `loc` in k-steps, the whole row
  when the slope is lost in that rounding); `slab_k_range` and `range_k_interval` now call it, so today's loop and
  the walk take their intervals from one rule (the walk's Phase 2 margin) and the old one-sample margin is gone;
- `src/main/volume/simple_reconstructor_pcg.f90`: the walk's Phase 2 slab filter removed (after the fix it kept every
  window);
- `src/main/volume/simple_reconstructor_pcg_tester.f90`: the complete accumulation as a reference
  (`accumulate_fullrow`, from the public scatter routines only) and the case `test_complete_accumulation` in place of
  Phase 2's `test_walk_degenerate_rotations`.

`accumulate_rhs_density` and `prepare_fused_planes` are still unchanged (`git diff -U0` shows no hunk in either).

**Part A: today's bytes in production** (the install of Phase 2 frozen again as `scratch/keep/frozen/p3_nofix`, its
source as `src_p3_nofix`, every output kept under `scratch/keep/p3/`). The base is `build_base`. Every case ran with
`SIMPLE_SEED=1`, pinned as in Phase 0 (`taskset -c 0` at one thread, `0-15` at sixteen), each after ruling R1's wait
for a quiet machine (`scripts/run_rec3d_p3.sh`, `scripts/p3_chainA.sh`, `scripts/p3_chainA2.sh`), with the load
sampler running throughout. The audit (`scripts/p3_check_foreign.py`) found foreign load in two runs, both refine3D
runs whose times are only reported: a `du` of another process at 108 % and at 104 % for one five-second sample each.

Decision 9 (c), production bytes: **holds.** On all three sets, at 1 and at 16 threads, the 13 result files that the
base reproduces (Phase 0) are identical between new and base: the maps (`recvol_state01` and its even, odd,
unfiltered, low-passed and postprocessed versions), `fsc_state01.bin`, `sigma2_state.bin`, the support sidecar,
`RESOLUTION_STATE01` and `CALC_PSPEC_FINISHED`. They are also identical to Phase 0's base outputs. The base reproduced
itself in all three runs at sixteen threads.

The distributed route (`reconstruct3D rec_backend=pcg nparts=2 nthr=8` on the simulated 6VXX project, base twice
and new once): the base reproduces 16 files (the 13 above, `CALCPSPEC_FINISHED` and the two jobs' exit codes), and
new equals base in all 16. The other 11 files differ between the base's own two runs (timers, diagnostics with times,
provenance, the project file).

Decision 9 (d), production time (`rec3D accumulation`, base and new interleaved, three each at 16 threads, one each at
one thread; `p3/p3_rec3d_collect.tsv`):

| Set | 16 threads, base (s) | 16 threads, new (s) | New over base | 1 thread, base / new (s) | New over base |
| --- | --- | --- | --- | --- | --- |
| streptavidin (box 128, d2, 6,821 particles) | 10.27, 10.30, 10.03 | 5.91, 5.86, 6.06 | 0.576 | 47.49 / 42.07 | 0.886 |
| 6VXX simulated (box 192, c3, 72 particles) | 1.103, 1.092, 1.098 | 0.448, 0.456, 0.456 | 0.415 | 1.794 / 1.544 | 0.861 |
| beta-galactosidase (box 256, d2, 2,756 particles) | 15.66, 15.69, 15.60 | 10.74, 10.71, 10.77 | 0.686 | 92.04 / 84.04 | 0.913 |
| 6VXX distributed, two parts of 8 threads (sum of parts) | 2.145, 2.135 | 0.938 | 0.438 | | |

These times hold all three hunks (the walk, ruling R6's zeroing and ruling R7's work image); at sixteen threads R6
alone accounts for about one second of beta-galactosidase's (Phase 2).

Decision 15, real data: the two real sets above, and one `refine3D refine=prob rec_backend=pcg` iteration on
streptavidin's finished project. Run as first written (`mkdir=yes`), the iteration starts in a new directory without
an FSC, so the weighted insertion has no cone and every particle enters at its assigned pose alone ("no FSC yet for
the insertion cone"; 6,821 poses for 6,821 images). Its bytes were checked all the same: 16 result files reproduce
in the base at 16 threads (three runs) and at one thread (two), and new equals base in all of them. The iteration the
plan asks for, with extra poses, runs in place (`mkdir=no`) in a copy of the solve3D directory, whose
`fsc_state01.bin` opens the cone (`scripts/run_refine3d_cone.sh`): 2.05 poses per particle, **13,981 poses for 6,821
images** in the `REC3D` record. Its 13 result files (the maps, the FSC, the reprojection models, `sigma2_state.bin`,
the support sidecar, the resolution and the statistics) reproduce in the base at 16 threads (three runs) and at one
thread (two), and new equals base in all 13 at both. `rec3D accumulation` at 16 threads: base 22.59, 22.87, 22.11 s,
new 14.36, 14.35, 14.62 s (0.636 of the base's median); at one thread base 93.32 and 93.19 s, new 82.32 s (0.883).

**The chunk's memory at box 256.** The walk's prepared arrays take 12 bytes per sample of the 257 x 257 plane, so a
chunk of `PCG_ACC_CHUNK_BYTES` (256 MiB) holds 338 particles and a batch of 500 is two chunks; each thread adds
buffers for its odd-slab windows (20 bytes per sample, 1.3 MB, 21 MB for sixteen threads, touched only as far as they
fill). Measured in production (beta-galactosidase, sixteen threads, the reference tree below printing the resident set
from `/proc/self/status`): 2,573,960 kB before the walk's allocations, 2,835,708 kB once the first chunk's 338
particles are prepared, **+256 MiB**, and 0.8 MB more after the walk. The process's peak lies elsewhere: in chain A
the largest resident set was 5,084 MiB for the base and 5,086 MiB for new at sixteen threads (4,865 and 4,866 MiB at
one). The benchmark's process-wide peak cannot show the chunk: at box 256, d2, uniform, sixteen threads it fell from
5,553 MiB (Phase 1's install, today's loop alone) to 5,036 MiB (the walk's install), because ruling R7 removed the
work image from processes that only accumulate.

**Part B: ruling R8, today's dropped windows fixed.** Applied once part A was complete and its install and outputs
frozen. Every statement above about today's bytes refers to `frozen/p3_nofix`.

*The defect.* `slab_k_range` gave each slab's k-interval of a plane row from the straight line `loc(3) = a + b k`
(single precision, `b = padf rot(2,3)`) with one sample of margin, and the whole row only when `b` is exactly zero.
The computed `loc` departs from that line by its rounding, up to about two spacings of `padf Rnat` (two products and
a sum of numbers at most `Rnat`). When `|rot(2,3)|` is below about one spacing (3e-5 at box 256; an in-plane angle
of 180 degrees in single precision gives 8.7e-8) and the row's constant part lies within a few spacings of a slab
boundary (a half-integer), the rounding decides `nint(loc(3))` for k far from where the line crosses the boundary.
Some windows then fall outside both neighbouring slabs' intervals and are added by neither: they are lost from both
accumulators.

*The fix* (`simple_pcg_lattice.f90`): a private rule `row_k_interval` gives the k-interval of a row for a band
`[flo, fhi]` of `loc` along an index. It is the walk's Phase 2 margin, moved, not a second copy: `tol = 4 spacing(padf
Rnat)` covers the rounding of `loc` and of `a`; the interval is widened by `m = 1 + ceiling(tol / |b|)` samples; the
whole row is taken when `|b| (2 kmax + 2) <= tol`; a row is skipped only when it misses the band by more than `tol`.
`slab_k_range` calls it for the band of its slab, and the walk's `range_k_interval` calls it for the band of its range,
so one rule in one place gives both intervals. `accumulate_rhs_density` did not need an edit. The cost: for an ordinary
slope (`|b| > tol`) the margin grows from one sample to two at either end of every (slab, row) interval, and the extra
samples are rejected by the exact test before any weight is computed.

*The walk's Phase 2 filter* (keep a window only if its k lies in today's interval of its own slab) reproduced
today's drops. With `slab_k_range` a superset it holds every window, so it was **taken out**: the tester passes
without it (475 of 475 checks at one, four and sixteen threads), as it also did with it, after the fix and before
the removal.

*The reference.* The complete accumulation has no interval: every row walked whole, with the loop's exact tests,
which keeps the loop's order per element. It was built twice. In the tester, `accumulate_fullrow` uses only the
public scatter routines, serially: per particle and symmetry copy a pass of even slabs, one of odd slabs, one of
wrapping windows. In a scratch tree (`scratch/trees/src_r8ref`, patch `scripts/make_r8ref.py`, install
`frozen/r8ref`), a copy of today's loop runs with `klo = -kmax`, `khi = kmax` (`R8_ARM=fullrow`) and counts the windows
it adds whose k lies outside the old interval. The same tree also holds a copy of the old loop (`nofix`) and of the
fixed loop (`loop`), selectable in production.

*Proof (a), the fixed loop is the complete accumulation, and (b), the walk is the fixed loop, word for word:*

- the tester: the new case `test_complete_accumulation` (rotations where rounding decides the slab or range, Euler
  angles on 90-degree grids with in-plane angles of 180 degrees, random ones; c1, c4, d2; teams of one and four):
  the loop, the walk at six forced layouts and the rule against `accumulate_fullrow`, 144 checks. The suite now has
  475 checks (Phase 2's 359, its 28 degenerate checks replaced by these 144); all pass in Release at one, four and
  sixteen threads and in Debug at one and four;
- every benchmark cell (`scripts/p3_proofbench.sh`, `p3/proofbench/r8_bench.tsv`): the 45 cells of the judged
  table, each with the complete accumulation at one thread as reference, then the fixed loop and the walk at teams
  of 1, 2, 4, 8, 12 and 16 (270 rows each) and the old loop at sixteen: zero differing words of `B` and `D` in every
  row;
- production (`scripts/p3_chainB.sh`): the three sets at 1 and at 16 threads and decision 15's refine3D iteration
  at 1 and at 16, each run with the fixed install (the walk), the fixed loop and the complete accumulation: the 13
  result files are identical across all three in every case.

*Proof (c), the case fails on the code without the fix* (`scratch/trees/src_nofix_tester`: `src_p3_nofix` with the
new tester; `p3/proof_c/run_t{1,4}.log`): **48 of 475 checks fail**, at one and at four threads. All 48 are the rounding
rotations, in c1, c4 and d2 alike: the loop against the complete accumulation (6), the walk (36) and the rule (6).
The grid and random rotations pass there too.

*How much it mattered* (reported, not gated). Counted by the complete accumulation's counter, the old interval
dropped **no window** anywhere measured:

| Where | Windows added | Dropped by the old interval |
| --- | --- | --- |
| benchmark, all 45 cells (5 fixtures incl. the tilt series, boxes 96 to 256, c1, c4, d2) | 903,616,615 | 0 |
| streptavidin, reconstruct3D (1 and 16 threads) | 181,575,500 | 0 |
| 6VXX simulated, reconstruct3D | 3,174,487 | 0 |
| beta-galactosidase, reconstruct3D | 287,958,463 | 0 |
| streptavidin, refine3D refine=prob iteration with extra poses (in-plane grid holding 180 degrees) | 371,314,755 | 0 |

Every set is therefore a control, and every one keeps the base's bytes after the fix: the fixed install's 13 result
files equal the base's on all three sets at 1 and at 16 threads and in the refine3D iteration at both, and the old
loop's copy equals the complete accumulation everywhere (no differing word between `p3_nofix` and `fullrow`, so no
map difference or FSC change to report). The defect needs a rotation with `|rot(2,3)|` below about 3e-5 and a row
whose constant part lies within a few spacings of a slab boundary; Phase 2's reviewer found 21 windows in 2 of 4,000
rotations with an in-plane angle of exactly 180 degrees at box 256 (single-precision emulation). The commit changes
the PCG accumulation's bytes only for particles with such rotations: in this run's data, none.

*The gridding reconstructor* (not edited). By reading, `insert_planes_slabs` cannot drop a window this way: its
line is in double precision, its band has a quarter layer of margin, and rows with a slope below 1e-3 are walked
whole. Probe (`scripts/make_grid_probe.py` in the reference tree; `p3/grid_probe/run.log`): constructed rotations with
a window threshold far from the centre and slopes of -8.74e-8, 1e-7, +-1e-3, 1.5e-3 and zero, on both slab axes at
2, n/6, n/3 and n slabs against one slab; Euler angles on 90-degree grids with in-plane angles of 180 degrees in c1, c4
and d2, every slab geometry and the entry against `insert_plane_oversamp`; teams of one and four: **0 differing words
in all 150 cases.** The probe can fail: with the PCG's old margins planted in a copy (`scripts/make_grid_control.py`:
half a layer, intervals for every nonzero slope), 36 of the 150 cases differ, by 171 to 2,511 words
(`p3/grid_probe_control/run.log`).

*Decision 8 again, on the fixed code* (`frozen/p3_fix`): the tester above; the planted control still differs (its
case passes); the loop's bytes do not depend on the team (proof bench, six teams); twenty rounds of the five box-256
cells at sixteen threads (`bench/p3/repeat20`), zero differing words.

*Cost* (reported, not a stop; rule fixed in the journal before the sweep): one sweep of the judged table on
`frozen/p3_fix` (`bench/p3/table`, judged by `scripts/p3_cost_judge.py` into `bench/p3/cost_judged.tsv`), the fixed
loop against Phase 1's time (the mean of its two medians) and the walk against the fixed loop, each with the cell's
frozen bound. The audit flagged four cells (another process's `du`, three times, and `unattended-upgrades`); they were
retaken alone and are clean. Zero differing words in all 270 cells.

| Team (CPUs) | Fixed loop over Phase 1: geometric mean [lowest, highest] | Walk over the fixed loop | Cells, loop within bound | Cells, walk within bound |
| --- | --- | --- | --- | --- |
| 1 (0) | 1.042 [1.017, 1.075] | 0.864 [0.746, 0.952] | 16 of 45 | 45 of 45 |
| 2 (0-1) | 1.043 [1.019, 1.077] | 0.847 [0.713, 1.005] | 15 of 45 | 45 of 45 |
| 4 (0-3) | 1.041 [1.008, 1.082] | 0.778 [0.537, 0.899] | 16 of 45 | 45 of 45 |
| 8 (4-11) | 1.048 [0.982, 1.105] | 0.649 [0.327, 0.853] | 14 of 45 | 45 of 45 |
| 12 (0-11) | 1.044 [0.947, 1.107] | 0.539 [0.240, 0.758] | 23 of 45 | 45 of 45 |
| 16 (0-15) | 1.050 [0.994, 1.134] | 0.470 [0.206, 0.738] | 20 of 45 | 45 of 45 |
| all | | | **104 of 270** | **270 of 270** |

**The walk is within its bound in every cell. Today's loop misses its bound in 166 of 270 cells**, by 4 to 5 % on
average and 13 % at most (side, box 256, d2, sixteen threads); the misses are side's 52 of its 54 cells, uniform's
51, cube's 48, tilt's 10 and top's 5. The miss is the margin rule's, not drift: Phase 2's
sweep of the old loop, on the same machine the same day, matched Phase 1 (geometric mean 0.995 to 1.016 per team);
the fixed loop takes 3.4 to 4.7 % longer than that old loop per team (side 6.8 %, uniform 5.7 %, cube 4.9 %, top
2.0 %, tilt 1.6 %), and the walk 0.4 to 0.8 % less than in Phase 2 (its filter gone). The margin rule's cost per row
(`scripts/margin_cost.py`, uniform rotations): Phase 2's margin `m = 1 + ceiling(tol / |b|)` is two samples at either
end of every (slab, row) interval where the old rule had one, **1.9 more samples visited per interval** at box 256
(1.7 at box 96); the loop visits 3.04 samples per sample of the plane instead of 2.37 (+28 %). Each extra sample costs
`plane_loc`, `nint` and the exact test, which rejects it; no weight is computed for it. The loop is no longer the
production path (the walk is; the loop runs only for `nranges = 0`, the benchmark's and the tester's reference), so
production does not pay this.

*A cheaper margin, measured and not applied* (for the maintainer; scratch only, `scripts/make_tight_margin.py`,
`trees/src_tight`). The same argument that proves the fixed interval a superset also holds for `m = ceiling(tol / |b|)`
without the `1 +`. An accepted window's k lies at least `t1 - 2 sp / |b| - 2u (kmax + 2)` (sp the spacing of
`padf Rnat`, u the unit round-off). `ceiling(4 sp / |b|)` covers that for every slope up to 2, and for slopes above
`tol` it is the old one-sample margin. The variant passes the tester (475 of 475 at one and four threads, the rounding
rotations against the complete accumulation included) and visits 2.37 samples per plane sample, as the old rule did.
Timed against the fixed install, alternating, two invocations each (`scripts/p3_tight_ab.sh`, `p3/tight`), the loop
takes 0.93 to 0.96 of the fixed loop's time (side 96 d2, uniform 160 d2, uniform 256 c1, at one and sixteen threads),
which is Phase 1's time again; the walk takes 0.98 to 1.00; zero differing words. Adopting it would need the
proofs of part B repeated on it.

**The entries of section 6 on the final tree** (`repo/build`, the fix and the filter's removal included;
`scratch/keep/units_p3/<entry>/run.log`, at CTest's thread counts, against Phase 0's record): `unit_reconstruction`
(one thread) 25 of 25 groups, 2,749 assertions (Phase 0's 24 and 2,274, plus the new suite's 475); `unit_heterogeneity`
5 of 5, 179 (as Phase 0); `pcg_recon` (eight threads) all stages, 65 passing checks, none failing (as Phase 0);
`pcg_frac_update` passed; `lib_reconstruction` (eight threads) 11 of 11, 1,994 assertions (as Phase 0), 160 s. In
Debug (`repo/build_debug`, bounds checked) `unit_reconstruction` 25 of 25, 2,749. The fast gate passed 15 of 15 on
`repo/build`, rebuilt after the last edit (a comment of the tester), whose executables are byte for byte those of
`frozen/p3_fix`: every measurement on that install is one of the final tree.

| Exit item | Met by |
| --- | --- |
| Decision 9 (c) holds | the 13 reproducible files new = base on all three sets at 1 and 16 threads; the distributed route's 16; decision 15's iteration's 13 at 1 and 16 |
| Production times base against new | decision 9 (d)'s table above (three each way at 16 threads, interleaved; one each at one thread) |
| The real sets' table | streptavidin and beta-galactosidase rows above; the refine3D iteration with 13,981 poses for 6,821 images |
| The suites of section 6 | all pass on the final tree, Release and Debug; counts as Phase 0's plus the new suite |
| The chunk memory at box 256 | +256 MiB resident for a chunk of 338 particles, measured in production; the process peak unchanged |
| Ruling R8 | the fix (one rule for both intervals), the filter out, proofs (a), (b), (c), how much (no window dropped anywhere measured; every set a control with the base's bytes), the gridding probe and its control, the cost sweep (the walk within its bound in 270 of 270 cells, today's loop in 104: the margin's cost, recorded) |

Decisions taken under delegation: decision 15's iteration run in place (`mkdir=no`) in a copy of the solve3D
directory, the only way found for a first iteration to carry extra poses; the `mkdir=yes` iterations kept as extra
byte evidence. The cost rule's reference time for today's loop is the mean of Phase 1's two medians, written in the
journal before the sweep. R8's rule kept as ruled (the walk's Phase 2 margin, unchanged for the walk) although a
cheaper superset was found; it is measured above for the maintainer. The chunk's memory measured inside the walk
(the process-wide peak hides it). Proofs on production compare the 13 result files the base reproduces, as decision
9 (c) does. Timings outside the plan's gates (the refine3D iteration, the tight variant) ran after the same quiet
wait and are reported with their audit.

Kept for Phase 4 under `scratch/keep/`: the installs `frozen/p3_nofix` (today's bytes), `frozen/p3_fix` (the final
tree's) and `frozen/r8ref` (the reference arms), the sources `src_p3_nofix` and `src_p3_fix` (and, outside `keep/`,
the scratch sources `scratch/trees/src_{nofix_tester,r8ref,gridctl,tight}`, text only, their builds deleted); every
production output under `p3/` (the no-fix runs' whole, the others' logs, records and timers, one base run and the
complete accumulation's maps per set and team); `bench/p3/` (the cost sweep, its judgement and the twenty repeats);
`p3/proofbench`, `p3/proof_c`, `p3/grid_probe*`, `p3/tight`, `p3/margin_cost`; `units_p3`; the scripts named above;
the journal `state/journal_phase_3.md`.

In short: in production the walk gives today's bytes on all three sets, at 1 and 16 threads, distributed, and in a
refine3D iteration with extra poses, and takes 0.42 to 0.69 of today's stage time at sixteen threads (0.86 to 0.91
at one); a chunk costs 256 MiB at box 256. Ruling R8's fix makes both intervals supersets through one rule; the loop
and the walk are now the complete accumulation word for word everywhere it was checked, and the old code's drop is
shown only by the tester's constructed rotations: no benchmark or production particle lost a window, so every byte
there is unchanged. The fix costs today's loop 4 to 5 % (no longer the production path); a margin one sample
tighter, also a proven superset, would remove that and is left to the maintainer.

### Phase 4, 2026-12-01 (dell2): documents and report

Files changed in this phase (documents only; no source and no build changed):

- `doc/policies/3D/reconstruct3D_pcg_policy.md`: section 4's "Scatter reproducibility" now describes the batch walk
  in the present tense: ownership by range, the order that keeps the bytes, the chunk, the equal-work layout, that
  only `nranges=0` takes the per-particle loop, and the one interval rule with ruling R8's fact (the bytes of
  particles with a tiny nonzero `rot(2,3)` changed on 2026-11-30); the colouring paragraph says which scatters keep a
  serial rim pass and that the walk needs none. Section 1's "coloured OpenMP traversal" no longer describes the
  accumulation. Section 9 names the tester suite and the benchmark. Section 12's work-image paragraph was already
  what the code now does (ruling R7): it gains the dated sentence on where the planning went.
- `doc/implementation_notes/completed/pcg_decision_log.md`: two entries dated 2026-11-30, the batch walk (with the
  layouts that lost and why, rulings R6 and R7, the Mac read still to come) and the k-intervals made supersets
  (ruling R8: what was dropped, the fix, that the bytes of such particles change, that none changed in the data).
- `doc/implementation_notes/completed/pcg_backend_overview.md`: one sentence in section 8 ("Cost"), the
  accumulation's new time. Its row was added to the file table before the edit: the decision log's header asks that
  an entry rewrite the overview paragraph it affects.
- `doc/implementation_notes/README.md`: the note's row (run done, awaiting the Mac read, the report linked).
- `doc/policies/test_environment_policy.md`: section 1.3's `pcg_accum_bench` names its two arms.
- new `doc/implementation_notes/planned/pcg_batch_accumulation_report.md`: the report, by section 8 of
  `doc/how2s/how2write_agent_plans.md`: what was learned (where the stage's time lies, the loop's and the walk's
  tables per core set beside empty Apple-silicon columns, the layout the protocol picked and by how much, that no
  fixture needed a fallback, production, R6, R7, R8 in its own section), the changes per phase, the decisions taken
  under delegation, the deviations, the evidence, the losers with their mechanisms, what is left open (with the
  proposed skill lines, not applied), the Mac read's commands with the keep rule and a commit message.
- this note: the status line and this entry.

The report and the other documents were checked claim by claim against this note's Progress, the rulings and the
code by an independent reviewer;
it found twelve discrepancies, all corrected before the gate. The walk's gain had been stated with rulings R6 and R7
folded in (the report's first paragraph, the decision log, the overview and the README), which their ruling forbids:
each place now gives the walk's own ratio and names the two changes beside the stage's. A follow-up had been attached
to the FFT planning's time, which ruling R7 forbids; it was removed. The Mac read's simulated set is made by
`simulated_workflow suite=6vxx` (the CTest name is not the program's), and its comparison now lists all 13 files.
Four labels were corrected: the distributed runs' count, a median, the teams of a geometric mean and the thread count
of R7's times. In the policy, the tester sentence now separates its two comparisons. Two older sentences that named
the reference loop as the production route, or said a window is evaluated once, now match the code.

The Mac read's command block was checked with `bash -n`. Its `reconstruct3D` case makes its own simulated set
(`test=simulated_workflow_6vxx`), because dell2's simulated project names its stacks by absolute paths on dell2.

**The gate.** The fast gate passed 15 of 15 on the final tree (`repo/build`, whose executables are byte for byte those
of `scratch/keep/frozen/p3_fix`, every Phase 3 measurement's install; log `scratch/logs/p4_fastgate.log`). No job of
the run is left running. `scratch/keep/` holds what the report points to (the installs `frozen/p3_nofix`,
`frozen/p3_fix`, `frozen/r8ref`, the sources `src_base`, `src_p3_nofix` and `src_p3_fix`, the bounds, `bench/p1` to
`bench/p3`, `p3/`, the units' logs, the scripts and patches); the scratch source trees of Phase 3 are in
`scratch/trees/` (text only, which the driver's cleanup keeps).

| Exit item | Met by |
| --- | --- |
| The fast gate passes on the final tree | 15 of 15, `scratch/logs/p4_fastgate.log` |
| No job of the run is left | `ps` shows none (journal) |
| The report exists | `pcg_batch_accumulation_report.md`, beside this note |
| The policy, the decision log, the test policy, the README, the status line | above |

Decisions taken under delegation: the overview's sentence and its file-table row; two decision-log entries rather
than one, so that R8's bytes change stands on its own; the Mac read's own simulated set; the report's tables give
dell2's numbers at the Mac read's boxes (160 and 256) only, the rest staying in this Progress.

### The Mac read, 2026-12-01 (M5 Ultra): decision 13

Made after the run by an interactive session on the maintainer's "Run it now"; the detail is the report's section 8.
Base `df7810e2f` and the base with the run's full diff, two scratch clones in Release, fast gate 15 of 15 each. The
foreign run `mlxf_kernel_k9c` held one to three performance cores throughout; a sampler logged it.

| Decision 13's item | Result |
| --- | --- |
| The unit suite | `unit_reconstruction` passes; `suite=pcg_batch_accumulation` 475 of 475 |
| Bytes identical in every benchmark row | 0 differing words in 400 rows (sweeps A and B) and 16 retake rows |
| `reconstruct3D rec_backend=pcg`, simulated set, base against new | 13 files identical (base twice, new once; ten threads) |
| The batch at most 0.50 of the loop's time (ten threads, box 160, uniform, c1) | **missed**: 0.728 and 0.696 in the sweeps; 0.748, 0.708, 0.749, 0.705, 0.699 in five retakes |
| The no-loss bound (reported) | 100 of 100 cells, with loose bounds (the loop's sweeps differ by 21 % at one thread, median); no cell slower (highest ratio 0.986) |

The walk's time over the loop's, geometric mean over the 20 cells of a team: 0.891 (1), 0.899 (2), 0.781 (4), 0.622
(10), 0.596 (20). Not diagnosed: in the keep rule's cell neither arm gains past four threads.

**Ruling, 2026-12-01 (maintainer): keep it.** The keep rule's speed half is recorded as missed, not redefined. The
diff was then applied to the checkout (master had moved; only the README's row needed a hand merge).
