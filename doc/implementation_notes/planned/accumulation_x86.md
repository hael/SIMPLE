# The accumulation on x86: the Dell read, the walk's speed, FLEX by range

Status, 2026-12-03: planned, not launched. The decisions of section 3 carry a recommendation each and are not
ruled; the run does not start before the maintainer's ruling is in its `rulings.md`. Base: the commit that adds
this note, which also carries the port of `completed/pcg_worker_accumulation.md` onto `f2d47c6ac`; the first
session records its hash here and re-checks the premises of section 1 at it. Supersedes: nothing. Takes over the
tails of two finished plans: the Dell read of `completed/pcg_worker_accumulation.md` (its decision 13) and
Phases 13, 14 and 16 of `doc/refactoring_notes/completed/pcg_only_reconstruction.md` (its decision 31). Depends
on: the batch walk in one order with half accumulators (validated: yes on dell2 and the M5 Ultra, not on the
target), `rec3D_accum_bench` (validated: yes), `perf` and transparent huge pages on the target (validated: no;
Phase 0 says what the machine offers).

Written for an unattended run on the maintainer's large x86 machine at work, which the preparing session could
not reach: nothing in this note was measured there. Section 9 lists what the maintainer fills in before the
launch.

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

Facts read in the code at `f2d47c6ac` plus the port (the working tree of 2026-12-03):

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

Hypotheses, each with the measurement that tests it (Phase 0, before anything is built):

- **H1, address translation.** A window writes 18 row segments on up to 18 pages of 4 KiB spread over hundreds
  of MiB, where the gridding lattice was eight times denser in samples and the Mac has 16 KiB pages.
  Test: the benchmark and one PorF worker with and without transparent huge pages for the accumulators (glibc's
  `GLIBC_TUNABLES=glibc.malloc.hugetlb=1`, no code), the machine's
  `/sys/kernel/mm/transparent_hugepage/enabled` recorded, and `perf stat` on the TLB events where `perf` runs.
- **H2, cache lines.** `B` and `D` are two streams per row; one interleaved accumulator halves the lines a
  window touches. Test: a scratch tree whose walk deposits into one array of three reals per element
  (`re`, `im`, `d`), bytes compared after de-interleaving, timed on the benchmark; `perf stat` cache events.
- **H3, the dropped half.** Half of the located samples are dropped after location and rounding. Test: a
  scratch tree with the row interval along the first index added (fact 2), bytes compared, timed.
- **H4, rounding by library call.** Test: a scratch tree with one inline rounding per sample shared by the walk
  and the factors, bytes compared, timed.
- **H5, the location's form.** Test: a scratch tree with `plane_loc` written out as two products and a sum per
  coordinate; kept only if no byte changes (it may contract differently).
- **H6, the node's arrangement.** Ten workers of eight threads compete for memory bandwidth. Test: one PorF
  worker alone at eight threads against the same worker with the other nine running.
- **H7, FLEX.** The two accumulations of fact 5 take at least 15 % of a probe-EM iteration at the production
  team. Test: a scratch tree with timers around the E-step, the two accumulations, the solve and the rest.

## 2. Contract

- Every code phase is identical in bytes: `B` and `D` of the walk, word for word, at every team, range count
  and chunk, equal to NEW's; the raw artifacts and every output of a reconstruction equal to NEW's (`cmp`).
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
- The worker's peak resident size does not rise above NEW's by more than 2 % (*guessed*; Phase 0 reports NEW's
  two-run spread and the bound becomes the larger of the two).

## 3. Decisions and rulings

Not ruled, except decision 12. Each decision states what is recommended and the alternative.

1. **Scope: three deliverables in one run.** (a) The Dell read that closes the worker's plan: PorF on NEW, PRE
   and GRID. (b) The walk's speed on x86 by identical changes, chosen by Phase 0's measurements. (c) FLEX's two
   accumulations by range, if H7 holds. Recommended. Alternative: (a) and (b) only, FLEX left as it is.
2. **Identical changes only.** No candidate may change a byte of `B`, `D` or any output (section 2).
   Recommended: the order and the deposit's form were fixed two days ago as what a device reproduces.
   Alternative: allow one more rounding change under the oracle rule of the worker's plan (its rule 8 (e)); that
   opens the incremental location and a fused deposit, and costs the device contract a second revision.
3. **Keep rule, fixed before the data.** A candidate is kept if (i) its bytes are identical, (ii) on the reduced
   table (decision 6) its geometric mean over the cells at the production team is at least 3 % (*guessed*)
   below the tree before it, and (iii) no cell is above its frozen bound. Otherwise it is restored and recorded
   with its numbers and its mechanism; that is a success of the plan, not a stop.
4. **Order of the candidates.** Phase 0 ranks H1 to H5 by their measured gain at the production team; the code
   phases take them in that order, and a candidate whose scratch tree gave under 3 % is not built. The phase
   numbers of section 8 are labels, not an order: the driver's order is fixed, so a phase whose candidate is
   not built records the skip and exits.
5. **Huge pages, how.** If H1 holds: the two working accumulators of `reconstructor` are advised to the kernel
   as huge-page memory after allocation (`madvise` with `MADV_HUGEPAGE` through one `bind(C)` interface, Linux
   only, a no-op elsewhere and where the call fails; the owner is found in
   `.github/skills/simple-modern-fortran/references/library_owners.md` before the helper is written).
   Recommended. Alternative: nothing in the code, and the policy tells the user to set the machine or the job
   (`GLIBC_TUNABLES`); cheaper, and every user who does not read the policy keeps the slow walk.
6. **Timing protocol.** The reduced table: `rec3D_accum_bench`, `suite=uniform`, boxes 240 and 256, `pgrp=c1`
   and `d2`, `nptcls=500`, at the production team (eight threads) and at sixteen, pinned with `taskset` to
   physical cores of one NUMA node, the tree before and the tree after interleaved, three alternating passes,
   the load beside every row. A cell's bound is (1 + max(0.03, 2 x spread)) times the earlier tree's median, the
   spread being that tree's between two sweeps, frozen in Phase 0 (0.03 *guessed*). Beside it, per candidate:
   one PorF worker part alone at eight threads, three alternating runs, the record's `rec3D accumulation` line.
   The full table (boxes 96, 160, 240, 256; c1, c4, d2; every fixture; teams 1, 2, 4, 8, 16 and the largest
   team one NUMA node holds) is taken once, in Phase 5, reported and not gated. Recommended: it is the trimmed
   timing ruled for `acc_walk` (its R8 and R9), since the maintainer reads speed and quality on the node
   himself. Alternative: the full table as a gate in every phase, about half a day more per phase.
7. **The Dell read (Phase 0).** `reconstruct3D` on the PorF project the maintainer names (section 9), ten parts
   of eight threads, bench on, `SIMPLE_SEED=1`: NEW, PRE, GRID with `rec_backend=pcg` and GRID with
   `rec_backend=gridding`, each twice, alternating. Read per part: particle preparation, accumulator set-up,
   accumulation, partial write, the peak resident size; per run: the assembly record's total and phases, the
   resolution at FSC 0.5 and 0.143. Quality, NEW against PRE (the rounding of `B` and `D` differs by design):
   the resolutions equal to the printed digits and the FSC between the two merged maps at least 0.9999
   (*measured* on three sets on dell2: at least 0.999998) in every shell up to PRE's FSC 0.143 shell. These
   numbers go into `completed/pcg_worker_accumulation.md`'s Progress as its decision 13.
8. **The assembly is measured, not built.** The master's record on PorF from the three trees and a sampled
   profile of NEW's assembly go into the report with a verdict on whether it is worth a plan. Recommended: what
   to change there is not known yet. Alternative: a build phase for the assembly in this run, without a
   hypothesis to judge it by.
9. **The interleaved accumulator (H2) is built only above 10 %.** It touches every reader of the working
   accumulators (the artifact's writer and adder, `end_accum`, the fold, the shell sums), so it is built only if
   its scratch tree gives at least 10 % (*guessed*) at the production team with identical bytes, and in the
   form of three reals per element, which adds no memory. A form of four reals (16 bytes, a third more memory
   for the accumulators) is timed in the scratch tree and reported, not built. Alternative: build the 16-byte
   form if it is the faster one, against the memory rule of section 2.
10. **FLEX by range** follows the superseded plan's decisions 6 and 7 as ruled on 2026-12-01
    (`rejected/shared_lattice_accumulation.md`), read with today's names: built only if H7 holds (15 %,
    *guessed*); ranges for a batch of records, today's order replayed in each range, the replaced routines kept
    in the tester as the reference, word for word. The partition code is shared with the reconstructor's
    `range_layout` only if that needs no change to the reconstructor's bytes; otherwise FLEX gets its own layout
    and the report says what kept them apart. No new benchmark entry: the timers live in the scratch tree.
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
- Gridding: GRID is built and timed, never edited, and nothing of it returns.
- mlx-fortran. The report lists what its toy must take from the walk's order.
- `simulated_workflow suite=6vxx` (it failed on the unmodified base on dell2) and `rec3D_solve`'s
  `dot_line_partial_rel_err` floor on Apple silicon: recorded where they occur, not judged, not fixed.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 the base, the Dell read, the hypotheses | measurement | the exit table; nothing edited |
| 1 huge pages for the accumulators | identical | bytes; decision 3; the off-state case |
| 2 the walk's bookkeeping (H3, H4, H5) | identical | bytes at every team; decision 3 per item |
| 3 one interleaved accumulator (H2) | identical | bytes; raw artifacts `cmp`; decision 9; the memory rule |
| 4 FLEX's accumulations by range | identical | word for word against the kept routines; FLEX's entries |
| 5 final measurements, documents, report | none | fast gate on the final tree; the report |

## 6. Acceptance

- **Bytes** (every code phase): `rec3D_accum_bench` reports 0 differing words in every row; the tester's
  word-for-word cases pass at teams 1, 2, 3 and 4; a scratch comparison of `B` and `D` between the phase's tree
  and NEW (the benchmark's fixtures at boxes 96 and 160, teams 1 and 8) shows 0 differing words; the raw
  artifacts of one PorF worker part at one and at eight threads are identical to NEW's (`cmp`). Never judged by
  a tolerance, never rerun until it passes.
- **Time**: decision 3 on decision 6's table; bounds frozen in Phase 0 with a checksum before any edit.
- **Memory**: section 2's rule, on the PorF worker's peak resident size (`/usr/bin/time -v`).
- **Production entries** (every code phase, Release; Debug once per phase): the fast gate, `unit_reconstruction`,
  `unit_heterogeneity`, `rec3D_solve` with NEW's count of checks, `rec3D_frac_update`, `lib_reconstruction`;
  after Phase 4 also `flex_pca_blobs` and `lib_heterogeneity`. A failure NEW shows in Phase 0 is recorded and
  left.
- **FLEX** (Phase 4): the accumulators of both routines word for word against the kept routines on the
  tester's fixtures at teams 1, 2, 3 and 4, with a planted control (one colour out of order must fail);
  `flex_pca_blobs` at one thread identical to NEW's files wherever NEW reproduces itself in Phase 0.
- **Reported, not gated**: the Dell read's table (decision 7); the full benchmark table; the assembly's record
  and profile; every loser with its numbers. The maintainer reads the maps.

## 7. Common rules and stop conditions

- No floor, bound or assertion is relaxed. No new parameter. A file outside the table needs a table row and a
  line in Progress before the edit, and only for a fix the phase cannot do without.
- Scratch variants (timers, counters, prototypes, `perf` builds) are copies of the source tree with their patch
  kept beside them; they never enter the repository's diff.
- Timings: pinned, interleaved, the load recorded with every row. On a shared machine a row taken while a load
  that is not the run's own is above the threshold of section 9 is retaken after waiting up to 30 minutes.
- Every script sets `SIMPLE_PATH`, `PATH` and `SIMPLE_QSYS=local` to the build it means.
- Inside the walk's parallel regions: no allocation, no string, no module state, no timer.
- The run never commits, never pushes, never edits the maintainer's own checkout.

Stops: the decisions are not ruled; the PorF project or its stack is absent or unreadable; a premise of
section 1 does not hold at the base; a byte differs in a kept change and the cause is not found within the
phase; an edit is needed outside the file table for more than a fix; the machine stays loaded by others; the
machine cannot build one of the three trees.

Not stops: a hypothesis refuted, a candidate not kept, FLEX skipped under H7, `perf` or huge pages unavailable
(the hypothesis is then reported as untested and its phase skipped), a base failure recorded in Phase 0.

No ruling may waive: byte identity of every kept change; the frozen bounds; Phase 0 before the first edit.

## 8. Phases

**Phase 0, the base, the Dell read, the hypotheses.** Record the machine (model, sockets, cores and their kinds,
NUMA nodes, memory, kernel, compiler, the huge-page setting, whether `perf` may sample, who else uses it).
Build NEW in Release and Debug, PRE and GRID in Release; the fast gate and the production entries on NEW, their
failures recorded. Re-check the seven facts of section 1 at the base. The Dell read (decision 7). The reduced
table on NEW twice and the frozen bounds. A sampled profile of one PorF worker and of the benchmark at the
production team, if `perf` runs. H1 to H7 from scratch trees, each with its bytes compared and its numbers at the
production team; H6 from the Dell read's parts against one part alone. The assembly's record and profile
(decision 8).
Exit: the Dell read's table in Progress and in `completed/pcg_worker_accumulation.md`; the bounds frozen with
their checksum; a table of H1 to H7 (measured gain, bytes identical or not, built or not, in which order).

**Phase 1, huge pages for the accumulators** (H1, decision 5).
Exit: bytes; decision 3; the off-state case (the advice refused or absent: same bytes, no message per call);
the worker's peak; the entries.

**Phase 2, the walk's bookkeeping** (H3, H4, H5; one item at a time, each kept or restored by decision 3).
The row interval along the first index so that a sample whose window is never read is not located; one inline
rounding per sample, equal to `nint` for every value a location takes (a tester case over the edge values and
a sweep), shared by the walk and the factors; the location written out.
Exit: per item its bytes and its table; the tester's new cases with a planted control each; the entries.

**Phase 3, one interleaved accumulator** (H2, decision 9).
Exit: bytes; raw artifacts identical to NEW's; the memory rule; decision 9's threshold on the built code; a
base artifact adds into the new build and the reverse; the entries.

**Phase 4, FLEX's accumulations by range** (H7, decision 10).
Exit: section 6's FLEX rule; a probe-EM iteration's split before and after from the scratch timers; the
entries, `flex_pca_blobs` and `lib_heterogeneity`.

**Phase 5, final measurements, documents, report.** The Dell read once more on the final tree against NEW; the
full table once; `doc/policies/3D/reconstruct3D_policy.md` and
`doc/implementation_notes/completed/pcg_backend_overview.md` in the present tense for what was kept, a dated
entry in `completed/pcg_decision_log.md` with the losers and their mechanisms, the FLEX guide's lines proposed
and not applied; the report `accumulation_x86_report.md` beside this note in the order of
`doc/how2s/how2write_agent_plans.md` section 8, with the Mac read's commands (decision 13) and a commit message.
Exit: the fast gate on the final tree; no job of the run left; `git status --porcelain` in the report.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/volume/simple_reconstructor.f90` | the walk, the working accumulators and their readers | 1, 2, 3 |
| `src/main/volume/simple_rec_lattice.f90` | the range deposits, the row intervals, the location | 2, 3 |
| `src/main/volume/simple_reconstructor_tester.f90` | word-for-word cases and planted controls | 1, 2, 3 |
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
| `doc/implementation_notes/completed/pcg_worker_accumulation.md` | the Dell read under its decision 13 | 0, 5 |
| `doc/implementation_notes/planned/accumulation_x86.md` | Progress | each |
| `doc/implementation_notes/planned/accumulation_x86_report.md` | the report | 5 |
| `doc/implementation_notes/README.md` | this plan's row | 5 |

## 9. Before the launch (the maintainer, on the machine)

The preparing session could not reach the machine. The run's `rulings.md` needs, as rulings R1 onwards in the
form `- R<n>.` (the run's sessions search for that form):

- R1, the machine: its name, the cores the run may use and how they are pinned, the load above which a timing
  is retaken (2 on a machine the run has to itself), where the run's scratch lives and how much disk it has.
- R2, the data: the PorF project and its stack (read only; the run works on a copy), the command line of the
  run of 2026-12-01 if it differs from decision 7, and any other set the run may read.
- R3, the ruling on decisions 1 to 13 ("as recommended", or the numbers that differ).
- R4, the build recipe if the machine needs more than `cmake -S <src> -B <tree> -DCMAKE_BUILD_TYPE=Release
  -DBUILD_TESTS=ON -DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF` and `make -j`.

For arun: `PLAN=doc/implementation_notes/planned/accumulation_x86.md`, `ALLOW_TABLE="### File table"`,
`PHASES="0 1 2 3 4 5"`, `PATH_BASE=src/main/` (the table writes full paths), `COMPANION=".f90:_tester"`; the
spec of `acc_walk` is the model. GRID needs the history down to `2256adc8a` in the run's copy.

## Progress

(one entry per phase, written by the run)
