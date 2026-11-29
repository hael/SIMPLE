# Batch-threaded plane insertion for the gridding reconstructor

Status, 2026-11-28: planned and ruled, for the autonomous run `rec_slabs` on dell2; not launched. Decisions 1
to 15 ruled by Hans 2026-11-28, all as recommended.
Base: `3de5b0295` (the commit that adds this plan sits on top; the launch copies the checkout at that commit
and Phase 0 records the base it got).
Supersedes: none. Depends on: nothing unvalidated in SIMPLE; the loop's form comes from a standalone
prototype (validated: bytes yes, speed on synthetic planes only, SIMPLE itself not measured).
One run, `rec_slabs`, on dell2 under arun; a Mac read after it (decision 12) before anything is committed.

## 1. Why

`reconstructor%insert_plane_oversamp` threads inside one plane: a parallel region per plane and, per
symmetry copy, one work-sharing loop per colour of h lines (6 colours), so a batch of 500 planes passes
3,000 barriers per symmetry copy. A standalone prototype of that loop (plain Fortran, synthetic planes with
uniformly random orientations, box 160, batches of 500 planes, the arithmetic of mlx-fortran's toy
reconstructor) was timed on 2026-11-28 against a loop that threads over the batch instead. Seconds per
batch, median of 5 after a warm pass, all *measured* in the prototype:

| Threads | M5 Ultra, today's loop | M5 Ultra, slab loop | dell2, today's loop | dell2, slab loop |
| --- | --- | --- | --- | --- |
| 1 | 0.215 | 0.334 | 0.416 | 0.579 |
| 4 | 0.121 | 0.089 | 0.137 | 0.153 |
| 8 | 0.225 | 0.046 | 0.115 | 0.105 |
| 10 | 0.240 | 0.039 | 0.100 | 0.093 |
| 16 | not run | not run | 0.112 | 0.076 |

- On the Mac today's loop does not scale past 4 threads and is slower at 10 than at 1; the slab loop is
  6.2 times faster there at 10 threads. The cause on macOS is inferred (the cost of the OpenMP runtime's
  barriers), not measured; `OMP_WAIT_POLICY` changes nothing.
  SIMPLE's own stage behaves the same way on the M5 (measured 2026-11-28, the table under decision 15:
  fastest at four threads, slower at thirty than at one).
- On Linux today's loop already scales (4.2 times at 10 threads of dell2). The slab loop takes 32 % less
  time at 16 threads, 7 % less at 10, 12 % more at 4 and 39 % more at 1.
- Every form gave the bytes of today's loop at one thread, for the numerator and the density, at every
  thread count on both machines; a control that walks the planes in reverse differs in about 157,000 words.

mlx-fortran's run `mlxf_insert_slabs` then put the slab loop into the toy reconstructor's batch entry on the
M5 Ultra and ended the same day (its report: `mlxf_insert_host_slabs_report.md` in that repository, read
for this plan after the first draft). In the toy's class, all *measured* there and none of it SIMPLE's time:
the stage at box 160, 6,000 planes and ten threads went from 2.888 s to 0.494 s (5.8 times); the bytes are
the plane by plane loop's at 1, 2, 3, 10 and 30 threads; the fastest fixed thickness at ten threads was 8
layers, not the prototype's 6 (2.1 slabs per thread); with that fixed thickness slabs cost 1.68 times the
plane by plane loop at one thread and 1.19 times at two, so the toy keeps the old loop under three threads.

The maintainer asked for the remedy in SIMPLE as an agent run on dell2 (2026-11-28: "I trust this will lead
to acceleration also on the SIMPLE side"). His platform priorities: CPU-only machines and the new Macs first
and equal. What is not known is the size of this plan: SIMPLE's own insertion has been timed on neither
platform, and dell2 cannot show the Mac effect at all.

The prototype (`insert_proto.f90`, loop `form_c` with `kclip`, `prep` and the deposit helper) and its logs
are outside version control: on the Mac in `~/src/mlx-fortran/build/insert_proto/`, on dell2 in
`~/tmp/mlxf_insert_proto` (source and binary). Phase 0 copies them into the run's keep folder.

## 2. Contract

1. A new entry of the gridding reconstructor inserts a batch of planes with its threads working across the
   batch: the expanded lattice is cut into slabs, each slab has one owning thread for the whole batch, and a
   thread adds only the voxels of its own slabs. No lock, no atomic, no barrier inside a batch.
2. Its bytes are today's. For the same planes in the same order, the expanded numerator (`cmat_exp`) and the
   expanded density (`rho_exp`) equal, word for word, what `insert_plane_oversamp` called once per plane
   gives, at every team size, slab count and slab axis. Every voxel receives its additions from one thread
   in today's order: plane, symmetry copy, colour of h, h ascending within the colour, k ascending.
3. `insert_plane_oversamp` is not edited, not by one character. It is the identity reference, the path of
   every other caller and the path a batch falls back to (decision 6). Off-state: a caller that does not
   call the batch entry runs no new line.
4. No new command-line parameter, environment variable, compile flag or CMake target. No public name or
   dummy list of an existing routine changes (`init_rec`, `prep_imgs4rec`, `write_state_half_partial` and
   `cleanup_rec_buffers` are imported by the OpenMP-offload module).
5. The partial reconstructions a worker writes are byte-identical to the base's wherever the base
   reproduces itself (Phase 0 decides where).
6. Nothing of this run is committed before the Mac read of decision 12.

### What the code check found (2026-11-28, at `3de5b0295`)

Read: `src/main/volume/simple_reconstructor.f90` (`insert_plane_oversamp` at lines 454-605,
`insert_planes_multi` at 1009-1190, `alloc_rho` at 161-204), `src/main/strategies/search/simple_matcher_3Drec.f90`,
`src/main/volume/simple_reconstructor_openmpoffload.f90`, the flex callers, `src/main/interp/simple_kbinterpol.f90`,
`src/utils/math/simple_math_ft.f90` (`fplane_shift`), `cmake/CompilerConfig.cmake`, and the prototype.
What the check changed against the brief this plan was asked from:

1. **The production batch already exists.** `calc_3Drec` prepares up to `MAXIMGBATCHSZ` = 500 planes of one
   (state, half) and hands them to `update_state_half_rec`, which loops over the particles and calls
   `insert_plane_oversamp` once per plane. The batch entry replaces that loop; `calc_3Drec` keeps its shape.
2. **Under the probabilistic modes a particle enters at up to three poses.** `topk` defaults to 3:
   `insert_extra_poses` re-shifts the committed plane into one scratch plane per extra pose
   (`fplane_shift`) and inserts it at once, interleaved with the committed planes. A batch therefore needs
   the extra planes kept until it is inserted, in today's order, or the bytes change (decision 3). The final
   reconstruction and `reconstruct3D` insert committed poses only.
3. **The flex callers are two different things.** `simple_flex_pca_mstep.f90` calls `insert_planes_multi`,
   not `insert_plane_oversamp`; `simple_flex_pca_basis.f90` calls `insert_plane_oversamp` once per particle
   from a re-formed scratch plane. `insert_planes_multi` is not the same loop: K targets, a packed density,
   a transfer plane, a per-plane Nyquist cap and a bounds test that `insert_plane_oversamp` does not have.
4. **The offload module shares no insertion code.** It has its own kernel (`insert_all_slices`), is compiled
   only with `USE_OPENMP_OFFLOAD` (off by default), its entry `calc_3Drec_gpu` has no caller at the base, and
   for several states it calls `calc_3Drec`.
5. **The arithmetic is not the prototype's.** SIMPLE writes `c + comp*ww` and the Horner polynomial of
   `apod_fast` as plain expressions; whether they are fused is the compiler's choice (Release is
   `-O3 -march=native` on Linux and `-O3 -mtune=generic` on Apple silicon, no fast-math). The prototype
   fixed one `ieee_fma` per addition, so its byte identity says nothing about two loop bodies compiled by
   gfortran from SIMPLE's source. Identity is therefore measured in SIMPLE, between the two loops of one
   build (decision 8), with a stop if code generation separates them.
6. **A weight of one is the unweighted insertion bit for bit** (the tester's header says so and the
   arithmetic agrees: the scale is `pf*pf*w`, the density term `w*ctfsq`). A batch can carry one weight per
   plane.
7. **The slab test must read the window the deposit uses.** The window is `nint(loc)` plus and minus one;
   a second evaluation of `loc` for a filter could round the other way at a half and drop a tap. The clip of
   a line's k range is a superset; membership is decided on the window computed once per sample.
8. **The prototype's best slab thickness moves with the team.** Its tuning log (dell2, box 160, 165 layers):
   best thickness 16 at 4 threads, 6 at 10, 4 at 16, which is 2.6 to 2.8 slabs per thread each time; at one
   thread 24 layers cost 10 % over today's loop and 6 layers 39 %. One slab for a team of one was not run.
   The toy's class agrees in kind: 8 layers best at ten threads (2.1 slabs per thread), and 1.68 times the
   old loop at one thread with 21 slabs. The one-thread loss grows with the slab count (samples prepared
   twice, and a line cut per line and slab), so a fixed thickness is its likely cause; that one slab brings
   one thread back to today's time is a hypothesis Phase 2 tests (decisions 4 and 7).
9. **The prototype's planes had uniformly random orientations.** A batch of top views with slabs along the
   last index puts every sample into the central slab: one thread does all the work. Real projects have
   preferred orientations (decisions 5 and 6).
10. **The lattice.** With `dim = maxval(abs(lims)) + 2`, `cmat_exp` and `rho_exp` are
    `(lims(1,1)-wdim : dim, -dim : dim, -dim : dim)`: the first index is the Friedel half and the fastest in
    memory, so slabs along it would share cache lines. The prototype's lattice has the same shape.
11. **The stage is already timed.** `calc_3Drec` writes `rec3D accumulation` (the time inside
    `update_state_half_rec`, the extras' re-shifts included) and `rec3D poses inserted` to the `REC3D` bench
    file of every pass (`L_BENCH_GLOB` is on).
12. **The prototype's loop bounds are SIMPLE's**: `stride = ceiling(sqrt(3)*wdim)` = 6, the integer Nyquist
    disk `nyq*(nyq+1)`, the k range per h, the `TINY` skip, the Friedel skip `win(2,1) < lims(1,1)`, the
    stored half `k <= 0` with the conjugate for `k > 0`.
13. **dell2's cores** (read over ssh): CPUs 0-3 are P cores (4.8 GHz), 4-11 E cores (3.8 GHz), 12-15
    low-power E cores (3.4 GHz). The real projects with 3D orientations under `/data2` name stacks under
    `/data`, which does not exist there; the frozen inputs of the run `nightly_triage`
    (`~/agent_runs/nightly_triage/scratch/keep/real/inputs`) are the ones that were run on dell2.

The queue: `f32_pcg` (running on the dell) adds a benchmark entry to the same three registration files as
decision 11 (`simple_commanders_test_highlevel.f90`, `simple_test_exec_highlevel.f90`,
`simple_test_ui_highlevel.f90`), may add a suite row to the two `_class` files of the table, and edits
`simple_reconstructor_pcg.f90`, which this plan does not touch. The two diffs add rows next to each other;
the one applied second has its rows placed by hand. No other run edits the files of the table. Master is
not frozen for the run and the run does not sync with it; it is expected to take under two days.

## 3. Decisions and rulings

Ruled 2026-11-28 by Hans in one sitting: decisions 1 to 15 as recommended ("Go" to the list of the fifteen
with their recommendations), each with the origin of its numbers. Never renumbered. Where a decision names an
alternative, the recommendation is what stands.

1. **Where the loop lives.** A new type-bound procedure `insert_planes_batch` of `reconstructor`, in
   `simple_reconstructor.f90`, beside `insert_plane_oversamp`, which stays as it is (contract 3).
   Alternative: make `insert_plane_oversamp` a batch of one and retire the colours. *Recommended: beside.*
   The benchmark also times the batch entry called with one plane at a time; if that is within decision 9's
   no-loss bound of the coloured loop in every cell on both machines, the report recommends the retirement
   as a later change of its own.
2. **The batch unit** is the batch `update_state_half_rec` already holds: the planes of one (state, half),
   at most 500 particles, in its order, each with its weight (one where today's call has none). Rotation
   matrices of every plane and symmetry copy are made serially before the parallel region, as
   `insert_planes_multi` does. *Recommended.*
3. **Extra poses** (`topk` > 1) enter the same batch in today's order: a particle's committed plane, then
   its extras. The re-shifted planes are kept in a pool until the batch is inserted. The pool holds at most
   500 planes and at most 512 MB (*guessed*); when it is full the records gathered so far are inserted and
   the pool is reused. Where a batch is cut changes no byte. *Recommended.* Alternative: particles with
   extras keep the per-plane path, which leaves the iterations of every probabilistic run on today's loop.
4. **Slab count follows the team.** A team of one takes one slab (the whole lattice: today's work plus the
   clip tests). A team of T takes `min(n/3, REC_SLABS_PER_THR*T)` slabs of equal thickness along the chosen
   axis of n layers, never thinner than the window (3 layers), scheduled `dynamic,1`. `REC_SLABS_PER_THR` = 3
   (*derived*: 2.6 to 2.8 in the prototype's tuning log, 2.1 in the toy's class at ten threads, code check
   8). Phase 2 times 2, 3 and 4 in scratch builds at teams of 4, 8 and 16 and boxes 96, 160 and 256 and
   keeps the value with the smallest geometric mean of the batch times. *Recommended.* Alternative:
   mlx-fortran's fixed thickness of 8 with its rule that teams under three threads keep the old loop.
5. **The slab axis is chosen per batch** between the second and the third index, never the first (code
   check 10). For each axis a the estimated share of the heaviest slab is
   `f_a = mean over planes and symmetry copies of min(1, 2*t_a / (pi*R*s))`, with `t_a` the slab thickness,
   `R` the Nyquist radius and `s = sqrt(1 - n_a**2)`, `n_a` the plane normal's component along a (the third
   row of the rotation matrix). The axis with the smaller `f_a` is taken. The choice changes no byte
   (contract 2). *Recommended.* Alternative: the prototype's fixed last index, which serialises top views.
6. **A batch the slabs cannot balance takes today's loop.** If `f_a * T > REC_SLAB_MAX_LOAD` for the chosen
   axis, the batch is inserted plane by plane with `insert_plane_oversamp`. `REC_SLAB_MAX_LOAD` = 2
   (*guessed*: the heaviest slab would hold the team to half its size). Phase 2 first measures without the
   rule; it is built only if a fixture misses decision 9's no-loss bound without it, and its value is then
   the smallest of 1.5, 2 and 3 with which every fixture meets the bound. *Recommended.*
7. **Small teams.** No team-size threshold is written in advance: with decision 4 a team of one runs one
   slab. If the batch entry misses decision 9's no-loss bound at small teams, a constant `REC_SLAB_MIN_THR`
   is added, set to the smallest team from which every larger measured team meets the bound, and smaller
   teams take today's loop. That bound is the only rule under which two paths stand. The toy's threshold
   of three threads was measured on the M5 with a fixed thickness and is not taken over: on Linux today's
   loop scales, so the crossing may lie higher, and it is measured here at 1, 2 and 4 threads. *Recommended.*
8. **What identical means.** The reference is SIMPLE's own `insert_plane_oversamp`, called once per plane
   in the same order, in the same build. Compared: every word of `cmat_exp` and of `rho_exp`. In the unit
   tester (fast gate): a team of one and a forced team of four, both axes, slab counts from one to n/3,
   symmetry c1 and d2, weights, extras, a batch cut in two. In the benchmark: teams of 1, 2, 3, 4, 8 and 16
   for every fixture, box and symmetry of decision 11, and the per-plane loop at each team against itself
   at one thread. A planted control (the batch walked in reverse) must differ. In production: decision 9's
   identity cases. No tolerance: this is a change of logic, not of code generation. *Recommended.*
9. **Acceptance on Linux.**
   (a) *No loss, gated*: in every cell of the benchmark (fixture, box, symmetry, core set of decision 10)
   the batch entry takes at most `1 + max(0.03, 2*spread)` times the per-plane loop's time, `spread` being
   the per-plane loop's A-A spread in that cell from Phase 1 (0.03 *guessed*, the spread *measured* and
   frozen in Phase 1 before Phase 2's judged runs).
   (b) *Gain, a verdict that is reported and not a stop*: on the whole machine (16 threads), box 160,
   uniform orientations, c1, the batch entry takes at most 0.80 times the per-plane loop's time
   (*derived*: the prototype's 0.68 on this machine with a fixed thickness, 0.63 at its best thickness;
   the margin *guessed* because SIMPLE's loop is not the prototype's). Missing (b) with (a) met is the
   result "no Linux gain"; the run goes on, since the case for the change is then the Mac's.
   (c) *Production identity, gated*: `simulated_workflow_6vxx` at one thread, base against new, with
   `test=identity`; the partial reconstructions of `reconstruct3D` at 1 and at 16 threads, base against
   new, wherever Phase 0 shows that the base reproduces itself.
   (d) *Production time, reported*: `rec3D accumulation` per inserted pose, base against new, three runs
   each way, interleaved, at 16 threads.
   *Recommended.* The plan promises no Linux gain beyond (b), and none on teams of one kind of core: at
   4 threads the prototype loses 12 % at a fixed thickness and gains 4 % at the best one, and its gain at 16
   threads may owe part to the dynamic schedule on unequal cores, which a node of equal cores does not have.
10. **Timing protocol.** Teams are pinned with `taskset` to sets of one kind of core where one exists:
    1 thread on CPU 0; 2 threads on CPUs 0-1; 4 threads on the P cores (0-3); 8 threads on the E cores
    (4-11); 12 threads on 0-11; 16 threads on 0-15, the machine a user gets. The 8 E cores are the nearest thing dell2 has to a node of
    equal cores and are reported as such. Both arms are timed in one process, alternating, 7 rounds after a
    warm round (3 for one thread), the median with minimum and maximum, the one-minute load beside every
    row; a row taken at a load above 2 that is not the run's own is retaken. Phase 0 reads the core map
    from the machine and stops if it is not the one of code check 13. *Recommended.*
11. **The benchmark** is a measure-only entry `rec_insert_bench` of `simple_test_exec`, registered like
    `polar_matching_bench` (no CTest entry, no thresholds, a row in section 1.3 of the test policy). It
    builds synthetic planes (random numerator, positive density term, weights) for a box, a plane count
    (500), a symmetry group and an orientation fixture, runs the arms on the same planes through the
    reconstructor's public calls, compares their bytes and appends rows to `./rec_insert_bench.tsv`.
    Fixtures: `uniform`; `top` (normals within 10 degrees of the third lattice axis); `side` (normals
    within 10 degrees of the plane across it); `tilt` (a single-axis series); `cube` (three clusters along
    the lattice axes, the worst case for decision 5). Boxes 96, 160 and 256; symmetry c1, c4 and d2; with
    and without extra poses. *Recommended.*
12. **The Mac read precedes any commit.** dell2 cannot show the effect this plan exists for. After the
    dell2 run's report, with the M5 Ultra idle (the run `mlxf_insert_slabs` ended on 2026-11-28), the run's
    diff is applied to a scratch copy of the base there, built in Release, and the unit suite and the
    benchmark are run at 1, 2, 4, 10 and 20 threads (boxes 160 and 256, every fixture, c1 and d2). Its keep
    rule is fixed now: bytes identical in every cell; no cell above decision 9 (a)'s bound; at 10 threads,
    box 160, uniform, c1, the batch entry at most 0.50 times the per-plane loop's time (*derived*: 0.16 in
    the prototype and 0.17 in the toy's class, with a threefold margin, the margin *guessed*). Decision 15's
    pre-read has shown that SIMPLE's own loop does not scale there; this read measures what the batch entry
    recovers. Proposed owner: the maintainer starts it as a one-phase arun
    run on `local` (`rec_slabs_mac`) or as a session, from the command list the dell2 report ends with.
    Until its table is in the report, the note stays in `planned/` and nothing is committed. *Recommended.*
13. **Not changed here:** `insert_planes_multi` (flex's M-step), the per-particle call of
    `simple_flex_pca_basis.f90`, the offload module, the PCG backend's `accumulate_batch`. *Recommended.*
    If the Mac read keeps the change, a plan of its own takes `insert_planes_multi`, whose loop is heavier
    per sample and has the same colours.
14. **Real data, reported and not gated.** One `solve3D` on a copy of each of two frozen inputs of
    `nightly_triage` on dell2 (strep, d2, box 128; bgal, d2), with that run's command lines, makes the
    orientations; then `reconstruct3D` on base and new, three runs each way at 16 threads and one each at
    one thread: `rec3D accumulation` per pose and, at one thread, the bytes of the partial reconstructions.
    No map is judged. A set whose base run fails is recorded and left. *Recommended:* the orientation
    distribution of a real project is the one input the fixtures guess. Alternative, on the precedent of
    `f32_pcg`'s ruling R8 of the same day: no experimental data in the run, the maintainer reads it himself.
15. **A Mac pre-read before launch** (added 2026-11-28 after the toy's report; the M5 Ultra is free). That
    SIMPLE's own loop fails to scale on macOS is inferred from the toy that mirrors it, never measured. One
    `reconstruct3D` on a simulated project with the Mac's existing Release build, at 1, 4 and 10 threads,
    reads `rec3D accumulation` per pose from the `REC3D` bench file: about ten minutes, no code. If the
    stage scales there as on Linux (more than 3 times at 10 threads), the case for this plan is Linux's
    modest one and the maintainer decides whether the run is worth its machine time. *Recommended: yes,
    before the go.* It changes no decision above.

    **Result, 2026-11-28: the premise holds in SIMPLE itself, the run goes ahead.** M5 Ultra, the Release
    build of `8c4276822` (its `simple_reconstructor.f90` is the base's; of `simple_matcher_3Drec.f90` only
    the weighted route's membership test differs). `reconstruct3D` with `pgrp=c3 mskdiam=180` on 3,000
    particles simulated from the 6VXX test volume (`simulate_particles`, box 192, `snr=0.1`, uniform
    orientations, CTF on), so 9,000 plane insertions per run; three rounds, the thread counts interleaved.
    `rec3D accumulation` in seconds:

    | Threads | Median | Lowest to highest | Against one thread |
    |---|---|---|---|
    | 1 | 8.385 | 8.338 to 8.663 | 1.00 |
    | 2 | 4.925 | 4.913 to 4.974 | 1.70 |
    | 4 | 3.138 | 3.124 to 3.139 | 2.67 |
    | 10 | 4.951 | 4.950 to 4.974 | 1.69 |
    | 20 | 8.789 | 8.760 to 8.796 | 0.95 |
    | 30 | 13.394 | 13.259 to 13.410 | 0.63 |

    The stage is fastest at four threads, 1.69 times faster at ten (under the bound of 3) and slower at
    thirty than at one; `rec3D particle preparation` in the same runs falls from 2.13 s to 0.14 s. The
    accumulation is 78 % of the pass's time at one thread and 98 % at thirty. A one-thread job of the same
    session ran on the machine during the rounds (one core of thirty). No floor and no gate rests on this
    table; decision 12's keep rule is judged on the Mac read's own alternating measurement.

Defaults taken without a question: the names `insert_planes_batch`, `rec_insert_bench`, `REC_SLABS_PER_THR`,
`REC_SLAB_MAX_LOAD`, `REC_SLAB_MIN_THR` and the run name `rec_slabs`; the constants are private parameters
of `simple_reconstructor.f90`; the team is `omp_get_max_threads()` read before the region; no switch selects
the old path; the report stays beside this note in `planned/`.

## 4. Not in this plan

A change of any byte of a reconstruction. A change of `insert_plane_oversamp`. A stored pre-pass of sample
indices and weights (the prototype's form B: slower at every thread count) and ownership by tiles in two
indices (form C2: no faster on uniform planes, and worse on one orientation because of the doubled
boundaries). The preparation of the planes (`prep_imgs4rec`), `compress_exp`, volume assembly. The 2D class
averager. GPU routes. `OMP_WAIT_POLICY` or any other runtime setting. mlx-fortran (read-only; its run
reports on its own, and none of its numbers is a floor here). The dell.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | none | builds, fast gate, the base's production cases twice, the machine and data preconditions |
| 1 | tests-only | fast gate and registry check; the per-plane loop's table and its A-A spread, frozen |
| 2 | identical, new code beside the old | decision 8 in the tester and the benchmark; Debug run; decision 9 (a), (b) |
| 3 | identical, production caller | decision 9 (c), (d); decision 14; the unit suites and workflow checks of section 6 |
| 4 | documents | fast gate; the report |

## 6. Acceptance

- Bytes (decision 8): zero differing words in every tester case and every benchmark cell; the planted
  control differs; the per-plane loop's bytes do not depend on the team. 20 repeats at 16 threads of the
  largest cell, bit for bit.
- `git diff` shows no changed line inside `insert_plane_oversamp` (contract 3).
- Decision 9 (a) in every cell on dell2, with the frozen spreads; decision 9 (b) as a verdict.
- Decision 9 (c): the identity cases Phase 0 found reproducible are byte-identical between base and new.
- `build/bin/simple_test_exec test=unit_reconstruction` (Release and Debug), `test=unit_heterogeneity`
  (flex's callers), `test=lib_reconstruction` (its fractional reconstruction goes through `calc_3Drec`);
  the fast gate. Base failures recorded in Phase 0 are left and named.
- Tagged numbers: 0.03 *guessed*; spreads *measured* in Phase 1; 0.80 *derived* (prototype, dell2);
  0.50 *derived* (prototype and toy, M5); 3 times in decision 15 *guessed*; `REC_SLABS_PER_THR` 3 *derived*, then *measured*; `REC_SLAB_MAX_LOAD` 2
  *guessed*, then *measured*; the pool's 500 planes and 512 MB *guessed*.
- Reported, not gated: decision 9 (b) and (d); decision 14; the batch of one (decision 1); the homogeneous
  core sets; the per-plane loop's scaling on dell2. The Mac table (decision 12) is the maintainer's.

## 7. Common rules and stop conditions

The run builds in its own trees, commits nothing, edits only what the file table gives its phase and adds a
row before editing a file the table lacks. No new parameter. No floor or tolerance moved. Experimental
variants (the constants of decisions 4 and 6, a diagnostic compile flag) are patched copies of a source
tree under the run's scratch and never enter the diff. One heavy job at a time. A missed verdict of
decision 9 (b), a fixture that takes the fallback and a failed real-data base run are results, not stops.

Stops, each with a report and a recommendation:

- A word differs between the batch entry and the per-plane loop and two attempts do not find a cause in
  the batch entry's logic. If the cause is code generation (the two loop bodies fused differently), the
  allowed remedy is to write the batch entry's deposit and weight statements as the per-plane loop writes
  them; if identity then needs an edit of `insert_plane_oversamp` or a compile flag, stop.
- Decision 9 (a) cannot be met at the largest team even with decisions 6 and 7 applied: the slab loop then
  never wins on this machine, and whether it goes to the Mac at all is the maintainer's call.
- Decision 9 (c) fails, or Phase 0 finds no production case in which the base reproduces itself.
- The pool of decision 3 cannot hold one particle's extras within its bounds.
- The core map is not the one of code check 13, or the machine cannot be made idle within 30 minutes.
- A file outside the table, or a signature of contract 4, would have to change.

No ruling may waive: decision 8's byte identity; contract 3; decision 9 (c); the fast gate; the rule that
no parameter is added.

## 8. Phases

### Phase 0: the base

Build Release and Debug of the base, run the fast gate on both, record the machine (compiler, core map,
load) and keep the base build. Copy the prototype into the keep folder and run it once at 1, 4, 8 and 16
threads (forms A and C) against its log of 2026-11-28. Run the unit and library entries of section 6 and
record their failures. Check every command line against the base's UI. Production cases, each twice on the
base: `simulated_workflow_6vxx` at one thread and seed offset 0, compared with `test=identity`;
`reconstruct3D` inside that run's finished directory at 1 and at 16 threads, the partial reconstructions
compared byte for byte, with `rec3D accumulation` and the poses inserted. The identity case must insert
extra poses (a `REC3D` record with more poses than particle images); if the workflow's does not, a
`refine3D` pass with `refine=prob` on its finished project at one thread, twice, is added as a second case.
Decision 14's two `solve3D` runs and their base `reconstruct3D` runs, if decision 14 is ruled in.

Exit: the gate passes; Progress holds the core map, the prototype's check, which production outputs the
base reproduces at 1 and at 16 threads, the base's `rec3D accumulation` per pose with its spread, and the
state of the two real sets.

### Phase 1: the benchmark and the per-plane loop's table

Add `rec_insert_bench` with the per-plane arm, the fixtures and the byte comparison of the per-plane loop
against itself across teams. Measure the table of decision 10 for every fixture, box and symmetry, twice
(A against A).

Exit: the entry runs from the installed build; the fast gate and its registry check pass; Progress holds
the per-plane loop's seconds and scaling per core set, the spread per cell, and the frozen bounds of
decision 9 (a).

### Phase 2: the batch entry

Write `insert_planes_batch` (decisions 1, 2, 4 and 5) and its tester cases (decision 8), add the batch arm
and the batch-of-one arm to the benchmark, run the Debug build's unit suite. Tune `REC_SLABS_PER_THR` in
scratch builds. Judge decision 9 (a); build decision 6 and decision 7 only by their rules. Judge decision
9 (b).

Exit: section 6's bytes in full; decision 9 (a) met in every cell or a stop; Progress holds the table per
core set, the tuned constants with their tables, whether decisions 6 and 7 were built, and the verdict of
decision 9 (b).

### Phase 3: the production caller

`update_state_half_rec` hands its batch to the batch entry, extras included (decision 3); the benchmark's
extras arm goes through the same pool logic or a tester case covers it. Decision 9 (c) and (d), decision
14, the unit suites and library entries of section 6.

Exit: decision 9 (c) holds; Progress holds the production times base against new, the real sets' table and
the memory of the pool at the largest box run.

### Phase 4: documents and report

The batch insertion in `doc/algorithms/reconstruction.md`, the entry in the test policy's section 1.3 if
Phase 1 left it incomplete, the README row, this note's status line. The report
`batch_threaded_plane_insertion_report.md` by section 8 of `doc/how2s/how2write_agent_plans.md`: its first
paragraph says that nothing is ready to commit before the Mac read; it carries the dell2 tables beside empty
Apple-silicon columns, the exact commands of decision 12, the losers with their mechanisms, proposed lines
for the skills `simple-main-volume` and `simple-main-strategies-search`, and a commit message.

Exit: the fast gate passes on the final tree; no job of the run is left; the report exists.

### File table

| File | What | Phases |
| --- | --- | --- |
| `doc/implementation_notes/planned/batch_threaded_plane_insertion.md` | this note: Progress, rulings applied, the status line | each |
| `src/main/commanders/test/simple_commanders_test_highlevel_recbench.f90` | new: the benchmark entry, its fixtures and arms | 1, 2, 3 |
| `src/main/commanders/test/simple_commanders_test_highlevel.f90` | the entry's commander type and interface | 1 |
| `src/main/exec/simple_test_exec_highlevel.f90` | the entry's route | 1 |
| `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | the entry's UI and help | 1, 2 |
| `doc/policies/test_environment_policy.md` | section 1.3: the entry | 1, 4 |
| `src/main/volume/simple_reconstructor.f90` | the batch entry, its slab geometry and constants; the per-plane routine untouched; the tester's cases | 2, 3 |
| `src/main/commanders/test/simple_commanders_test_class.f90` | the suite row, if the tester's cases become a suite of their own | 2 |
| `src/main/ui/simple_test/simple_test_ui_class.f90` | the suite help, if a suite is added | 2 |
| `src/main/strategies/search/simple_matcher_3Drec.f90` | the batch handed to the batch entry; the extras' pool | 3 |
| `doc/algorithms/reconstruction.md` | the batch insertion | 4 |
| `doc/implementation_notes/README.md` | this note's row | 4 |
| `doc/implementation_notes/planned/batch_threaded_plane_insertion_report.md` | new: the run's report | 4 |

A listed `x.f90` also covers `x_tester.f90` (the fence's companion rule).

## Progress

(nothing yet)
