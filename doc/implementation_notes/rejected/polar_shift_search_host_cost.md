# The host's shift search in the dense table: where a search's time goes on x86, and what can be had without changing a result

Closed, 2026-12-15 (measured out): the run measured the split and kept no change, so the note is in `rejected/`.
The measurements stand as the record of where a host shift search's time goes on x86.

Status, 2026-12-11: planned; decisions 1 to 7 ruled by Hans as proposed the same day. Base: `287e7e096`. Run
`shsrch_host` done the same day: the split measured, nothing kept (Phase 1 struck, no change of Phase 2 passed);
[report](polar_shift_search_host_cost_report.md).
Supersedes: none. Depends on: nothing. Machine: the dell (Intel Core Ultra 9 285, 24 cores, no GPU), unattended
(arun run `shsrch_host`); the read on the M5 follows the run. Hans, 2026-12-11: "If this can be done without a GPU
we should plan this on the dell and focus on the next toy implementation on the M5".

## 1. Why

The refine stage of the dense table (`eul_prob_fill%refine`, one `minimize_in_cell` a kept pair) is host work on
both routes. On the M5's GPU route it is what the fill has left on the host (*measured*, run `mlx_backend_d`, final
tree, 3 parts of 10 threads): 749 of the dense fills' 766 thread-seconds on bgal and 3,470 of 3,511 on
streptavidin, which is about 12 % and 35 % of a whole `solve3D`'s wall (*derived*: thread-seconds over ten threads
a part, with the neighbourhood fills' searches).

What a search costs (*measured*, the dell, bgal, run `shift_rows`, base `302f78766`): 240 µs, of which the
all-rotation scans 87 and the solver alone 152, at 11.2 cost-and-gradient evaluations and 4.4 scans a search. A
one-thread sample on the M5 at the benchmark's sizes (*measured*, 2026-12-11, base of this plan): scans 64 % of the
stage, cost-and-gradient evaluations 35 % (the shift matrix 13 %), the optimizer's own code under 1 %.

What is not known: how the dell's "solver alone" divides between the kernel, the shift matrix and the optimizer's
own code with the calls between them, at bgal's sizes. An evaluation costs about 14 µs there, so a call through a
procedure pointer and a `select type` cannot be a large share of it; code inside the solver or the kernel can.

Already tried on this search and not repeated here, with their numbers:

| Idea | Result | Where |
| --- | --- | --- |
| A patch of 81 shifts and a quadratic fit in place of the search | 0.14 (window) and 0.10 (disk) of the 1.30 bar; removed | `completed/polar_shift_rows_and_patch_report.md` |
| `lm` for the shift mode | 13 to 34 % more refinement thread-seconds on `prob_neigh`; L-BFGS-B stays | `planned/lm_optimizer_report.md` |
| Float32 Euclidean shift kernels | 8.8 % more evaluations a search, a tester failed; restored | `completed/float32_kernels_and_pcg_precond.md` |
| A Newton-scaled first step | within the run-to-run spread on bgal | `doc/policies/3D/refine3D_policy.md` |

## 2. Contract

- Every result stays byte for byte: tables, draws, shifts, the 6vxx identity. This run builds no result-changing
  form.
- No change of solver, of `maxits_sh`, of a tolerance, of the limits, of the number of scans or of what a scan
  covers.
- The GPU route's files are not touched (section 4).

## 3. Decisions and rulings

1. (2026-12-11, Hans, as proposed) **Machine and teams.** The dell. Six threads on performance cores
   (`taskset -c 0-5`, `nthr=6`) and one (`taskset -c 0`, `nthr=1`), as run `shift_rows` used. bgal as 4 parts of 6
   threads.
2. (2026-12-11, Hans, as proposed) **Identity.** Against the base, at one thread: the record of every search that
   `polar_matching_bench suite=shsrch` writes (`polar_matching_shsrch_t1.bin`: cost, shift, rotation, evaluations,
   alternations) the base's bytes, and `test=identity` of `simulated_workflow_6vxx`. At six threads: the suite's
   `_t6.bin` the base's bytes, and `suite=fills` with zero differing entries in every row (it holds each
   configuration of threads, batches and parts to the build's own one-thread fill, so it shows that the team
   changes nothing, not that the base is kept). A change that fails any of them is removed. The base repeated both
   record files byte for byte in run `shift_rows` (*measured*, three rounds).
3. (2026-12-11, Hans, as proposed) **The judged number.** Seconds a search from
   `polar_matching_bench suite=shsrch`, at six threads and at one, three runs of each build, builds interleaved.
   Beside it, from bgal's records, the solver's and the scans' thread-seconds a search. The suite makes one scan
   more a search than production; that is said beside every number.
4. (2026-12-11, Hans, as proposed) **Strike rule.** A target that is under 15 % of a search's seconds on bgal in
   Phase 0 gets no code (*guessed*; frozen at the ruling).
5. (2026-12-11, Hans, as proposed) **Keep rule.** A change stays if seconds a search fall by at least 10 % at six
   threads and at one (*guessed*; frozen at the ruling), by more than twice the base's own spread of Phase 0, and
   bgal's thread-seconds a search are not above the larger of the base's two runs. Otherwise the phase-start text
   is restored and the numbers kept.
6. (2026-12-11, Hans, as proposed) **The M5.** A kept change is timed on the M5 at the read (`suite=shsrch`, both
   builds); under 1.00 there it is not committed without the maintainer's word.
7. (2026-12-11, Hans, as proposed) **Result-changing ideas are reported, not built.** Phase 0 counts what a ruling
   on them would need: the callbacks that changed the rotation over all callbacks, and the scans and evaluations a
   particle's searches repeat at one reference copy. Fewer scans, or work shared across a particle's searches,
   would be a later plan.

Ruled together on 2026-12-11, after the check against the dell and the code changed decision 2's wording: "Launch as
proposed". The numbers of decisions 4 and 5 are frozen from that day.

Defaults taken without a question: the base's compiler flags; no new parameter, key or record.

Rulings of the run (Hans, 2026-12-11, at preparation; the run's `spec/rulings.md`), each first applied in Phase 0
unless said otherwise:

- R1. The dell under arun; master is not frozen. The maintainer's checkout `~/src/SIMPLE` and its `build/` are never
  used (its `.deps/` may be copied). The load is recorded with every timing; a timing taken while the load that is not
  the run's own is above 2 is retaken.
- R2. Both architectures: this run is the dell's half; the report gives the Mac's commands with empty columns
  (Phase 3). A Mac column the run cannot fill is not a stop.
- R3. bgal runs twice on the base, from fresh copies, one after the other: they say whether `solve3D` is reproducible
  at a fixed seed with several threads at this base, and they are the two runs decision 5's bgal clause names. bgal
  judges thread-seconds a search, nothing about the map.
- R4. The base is the copy's HEAD, `287e7e096` or a later commit that only adds this plan and its README row.
- R5. A phase that decision 4 strikes, or in which no change passed decisions 2 and 5, ends done with its Progress
  entry and no source edit. That is not a stop.
- R6. Earlier runs' directories and `/data` are read only; their builds are of other bases and their numbers are
  context, never floors.
- R7. The file table is the maintainer's (the run's fence reads its own copy); it is not edited by the run.
- R8. The phases run in the order 0, 1, 2, 3 whatever Phase 0's shares are; Phase 2 is judged against the build at
  its own start.
- R9. Nothing is installed on the machine: the split is made with timers in a scratch copy and with `gprof`, and its
  uncertainty is stated with it.

## 4. Not in this plan

- `src/main/pftc/mlx/`, `simple_pftc_device.f90`, `simple_polarft_tiles.f90`, `simple_eul_prob_fill_tiles.f90`: the
  GPU route, which the M5's work owns.
- `simple_eul_prob_fill.f90`: the stage's caller; which pairs are searched does not change.
- The joint and view modes, the 2D tables, the neighbourhood table's own stages.
- The rows of the table in section 1.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | builds, fast gate, the base's spread, decision 4 evaluated |
| 1 | identical | decision 2, then decision 5 |
| 2 | identical | decision 2, then decision 5 |
| 3 | tests-only and the record | fast gate (Release and Debug); bgal twice |

## 6. Acceptance

- Identity by decision 2 after every change.
- Speed by decision 5; its two numbers are *guessed* and frozen at the ruling, the spread is *measured* in Phase 0.
- Reported, not gated: streptavidin (`/data/10335-streptav/tst/3_selection/tst.simple`, on the dell on 2026-12-11),
  once on the base and once on the final tree; the split of a search by size; decision 7's counts.

## 7. Common rules and stop conditions

- No floor or bar is moved by the run. No new parameter. Code comments are self-contained and cite no document.
- A profiling build or timers live in a scratch copy of the source; none of it enters the repository.
- Every script sets `SIMPLE_PATH`, `PATH` and `SIMPLE_QSYS=local` to the build it means; the maintainer's
  `~/src/SIMPLE` on the dell is read only. The load is recorded with every timing.
- Stop: the base fails decision 2 against itself; the base's spread in `suite=shsrch` exceeds 5 %, so that decision
  5 cannot be read; a kept change needs a file outside the table.
- No ruling waives decision 2.

## 8. Phases

- **Phase 0, the base and the split.** Release and Debug builds and the fast gate. The premises re-read at the
  base. `suite=shsrch` three times at each team; bgal twice. Then, in a scratch copy at one thread on production's
  cells: a search's seconds divided into the scans, the cost-and-gradient kernel, the shift matrix, and the
  optimizer's own code with the calls between; the same at the benchmark's sizes. Decision 7's counts.
  Exit: the split and the spreads in Progress; decision 4 applied to Phases 1 and 2, each kept or struck.
- **Phase 1, the optimizer's side.** Only if its share passes decision 4; otherwise done with no edit. What the
  solver does around an evaluation for two variables, made cheaper without changing an operation on a value that
  reaches a result. Exit: decisions 2 and 5.
- **Phase 2, the kernel's side.** Only if the kernel's or the shift matrix's share passes decision 4. Work that
  does not depend on the shift moved out of the evaluation into what a search sets up once, where the bytes stay.
  Exit: decisions 2 and 5.
- **Phase 3, the read on real data and the report.** bgal twice on the final tree beside Phase 0's two; the fast
  gate on both builds; the report with the split, what was kept or removed and why, decision 7's counts, and what
  is left. If Phases 1 and 2 were struck, the report is the run's result.
  Exit: the report written; `git status` and `git diff --stat` in it; no job left running.

Phases 1 and 2 run in this order whatever Phase 0's shares are: the driver's order is fixed and the file table is
read by phase. Each is judged against the build at its own start, so the order does not decide what is kept.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/pftc/simple_pftc_shsrch_grad.f90` | the search object and its calls into the solver | 1, 2 |
| `src/main/opt/simple_opt_lbfgsb.f90` | the solver | 1 |
| `src/main/opt/simple_opt_spec.f90` | the evaluation entries | 1 |
| `src/main/pftc/simple_polarft_corr.f90` | the Euclidean cost-and-gradient kernel and the search's reference copy | 2 |
| `src/main/pftc/simple_polarft_geom.f90` | the shift matrix | 2 |
| `src/main/pftc/simple_polarft_calc.f90` | interfaces of the two files above | 2 |
| `src/main/pftc/simple_polarft_core.f90` | the kernel's per-thread work, sized at set-up, if needed | 2 |
| `doc/implementation_notes/rejected/polar_shift_search_host_cost.md` | Progress | 0, 1, 2, 3 |
| `doc/implementation_notes/rejected/polar_shift_search_host_cost_report.md` | the report, new | 3 |
| `doc/implementation_notes/README.md` | the row | 3 |

## Progress

(one entry per phase, written by the run)

### Phase 0, the base and the split (2026-12-11, dell, done)

**In short.** A shift search of the dense table (one `minimize_in_cell`: an L-BFGS-B solve over the two shift
coordinates, with an all-rotation scan at the start and at every new iterate) spends about 40 % of its time in the
scans, 39 % in the cost-and-gradient kernel, 14 % building the shift matrix and under 4 % in the optimizer's own code
with the calls between it and the kernel, on bgal's cells at one thread. Phase 1 (the optimizer's side) is struck by
decision 4; Phase 2 (the kernel's side) is kept. The base repeats every record and output byte for byte.

**Base, machine, builds.** Base `1da3e2d32`, which is `287e7e096` plus this plan and its README row (R4: no re-pin);
no launch differences. The dell: Intel Core Ultra 9 285, 24 cores without hyperthreading (CPUs 0-7 performance cores,
8-23 efficiency cores), 62 GB, Oracle Linux 8.10, GCC 15.2.1 (gcc-toolset-15), CMake 3.26.5. Configure line, every
tree: `cmake -S <src> -B <tree> -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF
-DPython3_EXECUTABLE=/usr/bin/python3.12`, then `make -j20`, `make install`, `scripts/run_fast_gate.sh <tree>`. The
base source is `git archive` of the base in `scratch/keep/src_base`, with `.deps/` (OpenBLAS 0.3.34 built for GCC
15.2.1) copied from the maintainer's checkout before the first configure, so no OpenBLAS build ran. Release
(`scratch/keep/build_base`, its install frozen as `frozen/p0_base`): fast gate 15 of 15 passed. Debug (`-O0`,
`-fcheck=all`): fast gate 15 of 15 passed. The machine was idle at the start (load 0.15). From the first timing to
the last, a logger looked every 30 s for busy processes that were not the run's own and found none (R1;
`scratch/keep/foreign_load_p0.log`). Each benchmark row records the load, which was the run's own, 1.0 to 2.6.

**Premises at the base**, each read in the code:
- `eul_prob_fill%refine` makes one `minimize_in_cell` a kept pair (the loop over the joint in-plane screen's best),
  and passes `origin_corr`, so production makes no scan at the stored shift inside the search. Holds.
- The search object's callbacks reach the kernel through `gen_corr_grad_for_rot_8_aln` (cost-and-gradient) and
  `gen_corr_for_rot_8_aln` (cost only). L-BFGS-B asks only for cost and gradient together (`eval_fdf_8` ->
  `grad_shsrch_fdfcostfun`). The kernel, `gen_euclid_grad_for_rot_8` -> `gen_euclid_residual_grad`, builds the shift
  matrix with `gen_shmat4aln_8`. Holds. The all-rotation scan (`objfun_vals` -> `gen_euclids`) also builds a shift
  matrix (the single-precision `gen_shmat4aln`, converted from `gen_shmat4aln_8`); that one belongs to the scans.
- The solver is `simple_opt_lbfgsb.f90`, its routines contained in `lbfgsb_minimize`. Holds. Its level-1 helpers
  (`ddot`, `daxpy`, `dcopy`, `dscal`) are external: OpenBLAS's, linked statically. With 15 correction pairs and two
  variables the workspace is 2,665 doubles, zeroed at every solve. In the Release binary only `mainlb`, `bmv`,
  `dcstep`, `dpofa` and `dtrsl` stay functions (`nm`): `cauchy`, `subsm`, `lnsrlb`, `dcsrch`, `formk`, `cmprlb`,
  `matupd`, `projgr`, `formt`, `freev`, `hpsolb`, `active`, `errclb`, `setulb` and `lbfgsbmin` are inlined.
- The per-thread work (`heap_vars`: the double-precision reference copy, the shift matrix, its per-rotation factors)
  is allocated in `simple_polarft_core.f90` `new`. Holds.
- The search's own counters: `get_profile` gives cost evaluations (a scan counts its rotations), gradient
  evaluations, alternations, coarse-grid points and `minimize` calls; `get_scan_profile` gives scans (all, and those
  the solver's callback asks for) and seconds (the scans, the scans inside the solver, the solver with them). The
  fill writes them as `fill search scans`, `fill scans (thread-s)` and `fill solver alone (thread-s)` (the solver
  less its scans). `shsrch_callback_profile` (tester submodule) gives the discrete-angle callbacks, the rotation
  changes and `lm`'s re-evaluations.
- Two facts the plan's text did not say. First, the fill's `fill refinement (thread-s)` holds more than the searches:
  it also adds the candidate pool, the joint in-plane screen and the keep stage (`simple_eul_prob_fill.f90`). On
  bgal, scans plus solver are 77 % of it. Decision 5's bgal clause is applied to it as defined. Second, the benchmark
  makes two all-rotation scans a search that production does not: `gen_best_objfun_val` before `minimize_in_cell`,
  and the scan at the stored shift inside `minimize_in_cell`, because the benchmark passes no `origin_corr`. It
  makes 5.47 scans a search inside the object, production 4.53 on bgal.

**The base's rounds and spreads** (`polar_matching_bench suite=shsrch nspace=2500 nstates=1`, record files under
estimated FFTW plans without `fftw_plans`; `scratch/keep/bench/p0_base_shsrch_t{6,1}_r{1,2,3}`):

| Team | `wall_s`, rounds 1 / 2 / 3 | Median | Spread | Thread-µs a search |
| --- | --- | --- | --- | --- |
| 6 (`taskset -c 0-5 nthr=6`, 2,000 particles) | 0.5117 / 0.5179 / 0.5138 | 0.5138 | 1.21 % | 385.4 |
| 3 (same invocation) | 1.0129 / 1.0166 / 1.0224 | 1.0166 | 0.93 % | 381.2 |
| 1 (`taskset -c 0 nthr=1`, 200 particles) | 0.2900 / 0.2908 / 0.2911 | 0.2908 | 0.38 % | 363.5 |

Seconds a search is `wall_s * nthr / (4 * nptcls)`; the benchmark's searches hold the two extra scans above. Both
spreads are far under the stop at 5 %.

Decision 5's arithmetic, used unchanged in Phases 1 and 2. Per team, take the median over three rounds of `wall_s`
of each build, with the builds interleaved (base, changed, base, changed, ...). The six-thread team is the
`nthr=6` row of the invocation under `taskset -c 0-5`; the one-thread team is the invocation under `taskset -c 0`.
The fall is `1 - changed/base`. The base's spread is `(max - min)/median` of the base's own three rounds above:
1.21 % at six threads and 0.38 % at one. A change is kept when all three hold:
- the fall is at least 10 % at six threads and at one;
- each fall is more than twice that team's spread (2.42 % and 0.76 %, so the 10 % binds);
- bgal's thread-µs a search are not above the larger of the base's two runs, 305.8. That number is `fill
  refinement (thread-s)` over `fill shift searches`, summed over the iterations that fill a dense table, the parts
  added.

**Identity, base against base (decision 2).**
- (a) One thread: `polar_matching_shsrch_t1.bin` is the same bytes in all three rounds (md5 `88daa2bf…`). It is the
  same in the one-thread files of the six-thread invocations and in the instrumented copies' runs.
- (b) Six threads: `polar_matching_shsrch_t6.bin` is the same bytes in all three rounds (md5 `7e03f78a…`; the
  three-thread file is the same).
- (c) `suite=fills nthr=6` twice: 96 rows each, every `diff_*` 0, no `FAIL`.
- (d) `simulated_workflow_6vxx` twice at one thread on efficiency cores 22 and 23 (2,714 and 2,706 s): `test=identity`
  passed, 187 files the same, 0 differing.

A base failure, recorded and not judged: in both 6vxx runs the workflow's own gate failed, identically. The
map-to-truth correlation was 0.601 against a floor of 0.8, and the FSC=0.143 resolution 13.9 Å against 6 Å, at seed
offset 0 and one thread. Decision 2 compares the declared outputs, which are identical.

**bgal twice and streptavidin once** (R3; `scratch/bgal/p0_base_{1,2}`, `scratch/strept/p0_base`). Dense iterations
are those whose table is `refine=prob`: solve3D stages 3 to 5.

| Run | Wall | Dense iterations | Searches | Gradient evaluations a search | Scans a search | Thread-µs a search: refinement / scans / solver alone |
| --- | --- | --- | --- | --- | --- | --- |
| bgal 1 | 12:22.8 | 33 (41-73) | 7,085,400 | 12.456 | 4.531 | 288.5 / 81.6 / 139.2 |
| bgal 2 | 12:43.6 | 33 (41-73) | 7,085,400 | 12.456 | 4.531 | 305.8 / 86.3 / 148.3 |
| streptavidin | 13:51.9 | 44 (41-84) | 15,272,208 | 19.032 | 5.118 | 525.6 / 101.4 / 161.2 |

The two bgal runs are reproducible at this base. Their per-iteration dense counts are the same, and their final
maps, `sigma2_state.bin`, FSC and all 5,513 `ptcl3D` records are byte-identical (the project files differ only
outside `ptcl3D`). The difference in thread-µs between them (6 %) is timing, not work. A third bgal run on the
instrumented copy (below) matched them through iteration 67 and then diverged at the map symmetrization after
stage 4: the iteration's refine3D log is identical, and the symmetry-axis search that follows gave FSC=0.5 at 7.59
instead of 6.94 Å. That is the defect R3 names, outside this plan. Bars for decision 5's bgal clause: 305.8 µs a
search. The bgal cells by stage: stage 3 crop 108, 22 rings, 200 rotations; stage 4 crop 120, 34 rings; stage 5
crop 130, 46 then 64 rings, 224 rotations. Streptavidin: crop 88, 14 to 43 rings, 176 rotations.

**The split.** It was made in an instrumented copy (`scratch/keep/src_timers`, patch `scratch/keep/timers.patch`).
- Mechanism: per-thread `omp_get_wtime` pairs and counters in a new scratch module, read by the fill and by the
  benchmark. A per-thread flag set in `minimize_in_cell` makes every timer count only inside a search.
- A first version counted the strategy's joint refinement too, because `minimize_joint` shares `run_optimizer`. It
  was found by a negative remainder and fixed; only the fixed copy's numbers are used.
- Outer timers (search, solver, scans) are always on. `-DSHS_INNER` adds the kernel, the shift matrix and the
  callbacks; `-DSHS_COUNTS` adds decision 7's bookkeeping.
- Its record files are the base's bytes.

The parts of a search:
- (1) the scans;
- (2) the kernel without the shift matrix;
- (3) the shift matrix inside the kernel;
- (4) the optimizer's own code with the calls between it and the kernel (the solver less its scans and less the
  kernel);
- (5) the rest of `minimize_in_cell`, the remainder. Of it, the double-precision reference copy `load_ref_aln_8` is
  1.3 to 3 µs a search.

The timers' cost, against the base, builds interleaved:
- At the benchmark's sizes (one thread, three rounds): outer timers 0.0 % (median `wall_s` 0.2913 against 0.2913);
  inner timers +0.3 %.
- At bgal's cells (the fill's own record): outer timers +0.2 to 0.3 % of the fill's refinement seconds (0 to
  0.3 µs a search in the solver's seconds); inner timers 1.0 to 2.0 µs a search in the solver's seconds (0.6 to
  1.5 % of a search, about 0.1 µs an evaluation). The inner timers' cost lands in (2) and (4). The outer build, with
  no inner timers, bounds (4) from below.

On production's cells. The benchmark's sizes are compile-time constants, so the suite cannot be set to bgal's polar
sizes without an edit; the plan's other route was used instead.
- The third bgal run copied its run directory at six dense iterations (`scratch/keep/snaps`).
- Part 1 of each copied iteration (1,266 particles) was replayed from its worker command line at `nthr=1` under
  `taskset -c 0`, on the base, the outer and the inner builds, interleaved, two rounds (`scratch/replay`). That is a
  refine3D iteration of a bgal copy at one part and one thread.
- The replays repeat production's counts: iteration 47 makes 13.29 evaluations a search, against 13.33 in the full
  run.

| Cells (iteration) | Rings / rotations | Search, µs | (1) scans | (2) kernel | (3) shift matrix | (4) optimizer + calls | (5) rest |
| --- | --- | --- | --- | --- | --- | --- | --- |
| bgal 41 (stage 3, first) | 22 / 200 | 75.4 | 37.4 % | 39.5 % | 15.8 % | 4.9 % (≥ 3.4) | 2.4 % |
| bgal 47 (stage 3) | 22 / 200 | 83.0 | 40.5 % | 37.9 % | 14.8 % | 4.8 % (≥ 3.7) | 2.1 % |
| bgal 53 (stage 4, first) | 34 / 200 | 109.3 | 38.8 % | 41.0 % | 14.6 % | 3.5 % (≥ 2.4) | 2.1 % |
| bgal 60 (stage 4) | 34 / 200 | 108.6 | 38.7 % | 41.1 % | 14.6 % | 3.5 % (≥ 2.5) | 2.2 % |
| bgal 68 (stage 5, first) | 42 / 224 | 133.7 | 45.2 % | 36.8 % | 13.3 % | 2.5 % (≥ 1.0) | 2.2 % |
| bgal 71 (stage 5) | 64 / 224 | 183.8 | 45.1 % | 38.4 % | 12.4 % | 1.8 % (≥ 1.3) | 2.3 % |
| benchmark (`suite=shsrch nthr=1`, 7,200 searches) | 61 / 364 | 353.3 | 45.8 % | 38.5 % | 12.5 % | 1.3 % (≥ 1.0) | 1.9 % |

- Bracketed: the lower bound of (4) with the outer build.
- Weighted by the base run's searches per dense stage (iterations 47, 60 and 71 for stages 3, 4 and 5), bgal's
  search costs 105.5 µs at one thread: (1) 40.7 %, (2) 39.3 %, (3) 14.2 %, (4) 3.63 %, (5) 2.18 %.
- By size, (4) is a near constant 3.3 to 4.0 µs a search on bgal's cells (4.6 at the benchmark's; about 0.3 µs an
  evaluation), so its share falls as the cells grow. An evaluation (kernel with its shift matrix) costs 3.3 µs at 22
  rings and 200 rotations, 4.9 µs at 34 and 200, 10.1 µs at 64 and 224, and 15.1 µs at the benchmark's 61 and 364.
  The scans' share grows with the rotations.
- Under production's own team (the third run, four parts of six threads on a full machine, iterations 41-67), a
  search costs 186 to 255 thread-µs: (1) 34-36 %, (2) 45-48 %, (3) 14-15 %, (4) 2.6-3.6 %, (5) 1.5 %. The kernel's
  share is larger when the cores are shared.

The optimizer's own code by routine, with `gprof`:
- Two of `gprof`'s modes failed on these binaries. Its line mode stops with an internal error (`somebody
  miscounted`). Its flat profile credits the samples of every symbol whose name holds a dot (GCC's clones
  `mainlb.17.constprop.0`, `bmv.15`, `*._omp_fn.0`) to the previous global symbol.
- The histogram was therefore read directly (`scratch/keep/tools/gmon_hist.py`). Samples go to every symbol `nm`
  lists, and the solver's inlined code goes to its source routine by `addr2line -i`, from a tree built with `-g`
  (the same code size as the base's routines) and linked with `-pg`.
- Over the six bgal replays (100 s of samples, `scratch/keep/gprof_bgal_replays_all.txt`), the kernel took 14.0 s
  and the shift matrix 6.2 s. The solver's own code took 0.56 s: `mainlb` 0.10, `dtrsl` 0.09, `lnsrlb` 0.07, `dcsrch`,
  `projgr`, `lbfgsbmin` 0.04 each, then `dcstep`, `subsm`, `formt` (0.03), `dpofa`, `bmv`, `cauchy` (0.02), `active`,
  `formk`, the driver (0.01).
- The rest of (4): OpenBLAS's level-1 helpers 0.07 s; 0.18 s saving and restoring the floating-point state; about
  0.04 s in the callbacks and `eval_fdf_8`. gfortran saves and restores that state around every procedure of a
  module that uses `ieee_arithmetic`, as the search object's module does.
- Outside the histogram (shared libraries): the zeroing of the workspace at every solve, and `cos`, `sin` and `exp`.
- At the benchmark's sizes the profile is mostly the benchmark's own set-up; there the solver's code is 0.4 % of the
  searches' time.

The kernel and the shift matrix in the machine code:
- The kernel's element arithmetic is vectorized, and its three sums are added in order, with many permutes and
  128-bit inserts around the sums.
- About 75 % of the shift matrix's samples are its ring recurrence (`shmat_8(p,k) = shmat_8(p,k-1) * shvec(p)`). It
  runs two complex numbers a 256-bit vector with strided loads and stores, because both arrays are pointer dummies of
  unknown stride.

**Decision 7's counts** (counts build, part 1 of each replayed iteration):
- The discrete-angle callback changed the rotation in 9.1 and 8.7 % of callbacks in stage 3, 6.1 and 5.9 % in
  stage 4, and 4.3 and 2.4 % in stage 5 (3.66 % at the benchmark). The production team's full iterations give the
  same: 8.7 % (stage 3) and 6.2 % (stage 4).
- About 89 % of evaluations are at the rotation of the previous evaluation.
- No particle had two searches at the same reference (25 to 55 searches a particle). So no scan and no evaluation is
  made at a reference copy another of the particle's searches already made: work shared at the reference copy would
  save nothing.
- Scans inside the solver are 3.1 to 3.7 of the 4.1 to 4.6 scans a search.

**Decision 4, written out.**
- Phase 1, the share (4) of a search's seconds on bgal: 3.63 %. It is at most 4.9 % in any replayed iteration and
  2.6 to 3.6 % under production's team. Under 15 %: **Phase 1 is struck** (R5).
- Phase 2, the shares (2) plus (3) on bgal: 53.5 % (50 to 56 % in every replayed iteration, 59 to 62 % under the
  team). At least 15 %: **Phase 2 is kept**.

What inside the kept share looks movable, as hypotheses, with what each is worth at most and the measurement that will
test it. Each is tested by decision 2's steps (a) to (d), then decision 5's interleaved rounds, then the instrumented
copy's per-evaluation kernel time.
- H1. The particle's polar transform and its CTF are single precision, converted to double for every element of
  every evaluation. Exact double copies, made once when the search is set up beside the reference copy, enter the
  same operations with the same bits. Worth at most a few percent of a search: the conversions are two of about
  thirty operations an element.
- H2. Every evaluation splits each ring's loop at the current rotation and conjugates the wrapped part. The rotation
  changes in only 2 to 9 % of callbacks, so a reference copy held in the current rotation's order could make the
  loop one contiguous pass. That holds only if the products and conjugations stay the same operations in the same
  order; decision 2 judges, and the compiler's fused multiply-adds make that uncertain. Worth at most a part of (2),
  39 %.
- H3. The shift matrix has nothing left that does not depend on the shift: its per-ring and per-rotation arguments are
  already tables. Its cost is the recurrence's strided vector code, and `cos` and `sin`. Contiguous arrays would be a
  change of code generation, not moved work, so it is outside Phase 2's target as written; it is recorded for the
  report, not built. Worth at most part of (3), 14 %.

**Evidence.** All paths are under `/home/elmlundho/agent_runs/shsrch_host`.
- Journal: `state/journal_phase_0.md`.
- Builds: `scratch/keep/build_base*.log`, `build_debug_0.*.log`.
- Rounds and identity: `scratch/keep/bench/p0_base_*`, `p0_t2*`, `p0_base_{a,b}_fills`;
  `scratch/keep/identity/cmp_p0_a_b/identity.log`. Run (a)'s outputs are kept in `scratch/keep/identity/p0_base_a`
  for later phases.
- bgal and streptavidin logs and `BENCH` records: `scratch/bgal`, `scratch/strept`.
- The split: replays `scratch/replay` (`scratch/keep/p0_replays.log`); snapshots `scratch/keep/snaps`; profiles
  `scratch/keep/gprof*`.
- Tools: `scratch/keep/tools` (`fill_records.py`, `shsrch_table.py`, `split.py`, `prod_split.py`, `decision4.py`,
  `gmon_hist.py`, `replay_part.sh`, `bgal_run_snap.sh`).
- Frozen installs: `scratch/keep/frozen/p0_base`, `p0_tim2_{outer,inner,counts}`, `p0_gprof_lineg`.

Files changed: this plan only (the rulings of the run in section 3, this entry).

Exit:
- The split and the spreads are above.
- Decision 2 passed base against base, in steps (a) to (d).
- Decision 4 is applied: Phase 1 struck, Phase 2 kept.

### Phase 1, the optimizer's side (2026-12-11, dell, done: struck)

**In short.** Phase 1 builds nothing. Decision 4 struck it in Phase 0, and ruling R5 makes a struck phase end with
this entry and no source edit.

**Why it was struck.** Its target is the optimizer's own code with the calls between it and the kernel: share (4)
of a search's seconds. On bgal's cells at one thread that share is 3.63 %, weighted by the base run's searches per
dense stage. It is at most 4.9 % in any replayed iteration, 2.6 to 3.6 % under production's own team of four parts of
six threads, and 1.3 % at the benchmark's sizes. All are under the strike rule's 15 %.

**What the share is made of.** In absolute terms it is a near constant 3.3 to 4.0 µs a search, about 0.3 µs an
evaluation. The direct read of the profile over six bgal replays (Phase 0) puts the largest part in the L-BFGS-B
routines' own code, led by `mainlb`, `dtrsl`, `lnsrlb`, `dcsrch` and `projgr`. The smaller parts are:
- saving and restoring the floating-point state, which gfortran does around every procedure of a module that uses
  `ieee_arithmetic`; the search object's module does;
- OpenBLAS's level-1 helpers;
- the dispatch through `eval_fdf_8` and the search object's callbacks;
- the zeroing of the 2,665-double workspace at every solve, which runs in the C library, outside the profile.

None of these is worth a change under the keep rule's 10 %: even removing the whole share would save under 4 % of a
search. They are recorded for the report.

**What this leaves.** Phase 2 is judged against the build at its own start (R8). Since nothing was edited here, that is
the base's build (`scratch/keep/frozen/p0_base`).

Files changed: this plan only (this entry).

Exit:
- The phase was struck by decision 4. No source edit was made, so decisions 2 and 5, the fast gates and the unit
  suites have nothing to judge (R5).
- This entry is recorded. Journal: `state/journal_phase_1.md`.

### Phase 2, the kernel's side (2026-12-11, dell, done: no change passed)

**In short.** Phase 2 leaves no source edit. The evaluation of the cost and its gradient holds only one piece of work
that does not depend on the shift and is worth moving: converting the particle and its CTF (the contrast transfer
function) from single to double precision. Moving it made the search slower and changed a few results. Ruling R5
makes a phase in which no change passed decisions 2 and 5 end with this entry and no source edit. The restructurings
outside the phase's target were measured for the report and gain at most about 4 %, far below the keep rule's 10 %.

**The phase-start build.** Phase 1 edited nothing, so the judged build is the base's (`scratch/keep/frozen/p0_base`,
R8). The phase-start text of the five files Phase 2 may edit is in `scratch/keep/phase2_start/` and equals the base.

**What in an evaluation does not depend on the shift.** One evaluation is the search object's callback, then
`gen_corr_grad_for_rot_8_aln`, then `gen_euclid_grad_for_rot_8` and `gen_euclid_residual_grad` (the kernel), which
builds the shift matrix with `gen_shmat4aln_8`. Read line by line, the work that does not depend on the shift is:
- the conversion to double precision, at every element, of the particle's polar transform (`pfts_ptcls`, complex
  single precision) and its CTF (`ctfmats`, single precision);
- the check of the loaded reference and the choice of objective, once an evaluation;
- the per-ring weight (`sigma2_wk8`), one read a ring;
- the shift prior's centre at the current rotation, four multiplications;
- in the shift matrix, the per-ring and per-rotation arguments, which are already precomputed tables.

The rotation-dependent split of each ring's loop could only move by conjugating the factors instead of their
product. That changes the operation, which this run's rules exclude.

**The one candidate (H1), built and judged.** Per-thread double-precision copies of the particle and its CTF are
made where the search loads its reference copy (`load_ref_aln_8`), with the loaded particle checked by the
evaluators. The kernel reads them through two more array arguments; its other callers are the `lm` curvature
(given the loaded copies) and `gen_raw_euclid_grad_for_rot_8` (given copies of its own). The copies hold the same
bits and enter the same operations.

It was built from the phase-start sources plus the candidate's patch (`scratch/keep/phase2_patches/x1_dp_copies.patch`),
frozen, and run against the base in three interleaved rounds of `suite=shsrch` at both teams:
- Decision 2: (a) the one-thread record file is the base's bytes. (b) The six-thread file is not: 5 of 8,000
  searches differ, in the last bits of the cost, and one search ends 0.44 pixels elsewhere after 73 instead of 46
  evaluations.
- Decision 5: it is slower, by 0.9 % at one thread (median `wall_s` 0.2939 against 0.2913) and 0.5 % at six
  (0.5213 against 0.5185).
- Mechanism: with the particle's operands already in double precision, the compiler generates the kernel
  differently: 294 fused multiply-add instructions instead of 552, in a function of 20.6 instead of 31.7 kilobytes.
  The fused multiply-adds fall elsewhere, so a few evaluations round differently. The conversions were also not what limits the loop, and the copies double the particle's bytes.
  The two disassemblies are in `scratch/keep/phase2_patches/`.
- It failed both decisions and never entered the repository. Steps (c) and (d) and the bgal run were not made for a
  change already removed.

**Outside the target, measured for the report only.** The kernel's machine code shows where its time goes. Its
element arithmetic is vectorized and its three sums are added in order. The reference copy and the shift matrix
arrive as pointer arrays of unknown stride, so they are loaded 128 bits at a time and reshuffled, about 19
instructions an element. Three restructurings that change no operation in kind or order were built in scratch
copies (patches in `scratch/keep/phase2_patches/`, records in `scratch/keep/bench/p2x*`) and timed against the base
in three interleaved rounds each:

| Variant | One thread, `wall_s` (base) | Fall | Six threads, `wall_s` (base) | Fall | Record files |
| --- | --- | --- | --- | --- | --- |
| X4: the ring loops unchanged, on contiguous explicit-shape arrays | 0.2791 (0.2914) | 4.2 % | 0.4964 (0.5194) | 4.4 % | six-thread file differs |
| X3: X4 with two rings a pass, each ring's sums separate and in order | 0.2794 (0.2914) | 4.1 % | 0.5000 (0.5194) | 3.7 % | both the base's bytes |
| X5: X3 with the shift matrix's ring recurrence also contiguous | 0.2849 (0.2910) | 2.1 % | 0.5062 (0.5184) | 2.4 % | both the base's bytes |

Contiguity is worth about 4 % of a search at the benchmark's sizes. Two rings a pass adds nothing, so the in-order
sums are not the limit. The contiguous recurrence does not help. Whether the bits survive depends on how the compiler
happens to fuse multiply-adds, not on the source arithmetic. What remains is the complex double-precision arithmetic
itself: making it cheaper would mean another precision (tried before and rejected, plan section 1) or rewriting the
complex expressions in real arithmetic, which this run's rules exclude. None of these is adopted: they are outside
Phase 2's target (work moved out of the evaluation), and all fall far short of the keep rule's 10 %.

**Decisions taken under delegation.**
- Each candidate was built and judged in a copy of the phase-start sources with its patch, never in the repository.
  Only a change that passed decisions 2 and 5 would have been applied to the repository and judged again there; none
  did.
- The restructurings outside the target were measured to say in the report what they are worth, and are not
  candidates of this phase.

Files changed: this plan only (this entry).

Exit:
- No change passed decisions 2 and 5. The only candidate in the target failed both; R5 applies.
- Nothing is kept, so the fast gates on Release and Debug and `test=unit_pftc_align2D3D` have nothing new to judge.
  The source is the base's, whose gates passed in Phase 0.
- This entry is recorded. Journal: `state/journal_phase_2.md`.

### Phase 3, the read and the report (2026-12-11, dell, done)

**In short.** Nothing was kept, so the final tree's code is the base's and Phase 0's bgal and streptavidin runs are
the record (the phase notes repeat them only after a kept change). The fast gate passed on Release and Debug builds of
the final tree. The report is written beside this plan, which stays in `planned/`.

**Gates on the final tree** (the repository, whose code is the base's):
- Release in `repo/build`, with the Linux OpenBLAS copied into the repository's ignored `.deps/` from the
  maintainer's checkout, since the copy held only the Mac's: fast gate 15 of 15 passed.
- Debug (`-O0`, `-fcheck=all`) in `scratch/keep/build_debug_3`: fast gate 15 of 15 passed.
- The gates' static checks ran over the repository with the report in place.
- Logs: `scratch/keep/p3_gates.log`, `scratch/keep/p3_logs/`, `scratch/keep/build_debug_3.*.log`.

**The record.**
- This plan's status line now gives the run's result. Its row in `doc/implementation_notes/README.md` gives the
  result and links the report.
- The report, `polar_shift_search_host_cost_report.md`, covers: the split on bgal and at the benchmark's sizes with
  the timers' cost; each change tried with its numbers and mechanism; the benchmark's base tables at six threads and
  one with their spreads; bgal's and streptavidin's table; decision 7's counts, with what each result-changing idea
  would save at most; the M5 read as a table of commands with the dell's numbers and empty Apple-silicon columns;
  proposed skill lines; the tree's status; a commit message.
- With nothing kept, decision 6's read on the M5 has no change to judge. Its commands are listed for a base read if
  the maintainer wants one.

Files changed: this plan (status line, this entry); `doc/implementation_notes/README.md` (the row);
`doc/implementation_notes/rejected/polar_shift_search_host_cost_report.md` (new).

Exit:
- The report is written, with `git status --porcelain` and `git diff --stat` in it.
- No job of the run is left running.
- `scratch/keep/` holds what the report points to: tools, patches, frozen installs, benchmark records, snapshots,
  profiles and identity outputs.
