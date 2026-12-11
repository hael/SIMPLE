# The shift screen as rows of shifted particles and the in-cell search as a patch, on the CPU: measured first

Status, 2026-12-07: run `shift_rows` done on the Dell, Phases 0 to 5 (report
[polar_shift_rows_and_patch_report.md](polar_shift_rows_and_patch_report.md)). The screen as rows of shifted
particles is adopted for both maps of the dense table; the patch was measured, failed its bar and was removed. The
6vxx profile after the adoption failed one seed more than before (5 of 20 against 4); Phase 5 stopped on it, and
ruling R7 accepted the flip as the profile's noise. The read on Apple silicon was made on 2026-12-07 (both maps
clear 1.00); not committed: the maintainer's review comes first. Planned and ruled the same day:
decisions 1 to 3 were ruled at drafting and 4 to 11 at the maintainer's read, each as recommended. Drafted on the
M5 Ultra from the mlx-fortran session on the maintainer's word, as the lift of crossings 16 and 17 of mlx-fortran's
ledger (`mlxf_simple_crossings.md` there), by the five steps of `mlx_fortran_division_of_work.md`, section 4. This
note is the only file that session wrote in SIMPLE.
Base: `31d79f680` (re-pinned 2026-12-06 from `3a4dbfd95` after a fast-forward to origin; no file of the table but
`simple_commanders_test_class.f90` and `test_environment_policy.md` changed, and no line this plan cites). Ruling R4
(applied in Phase 0): the run's base is the copy's HEAD, `302f78766`, which adds only this plan and
`mlx_backend_polar_matching.md` to `31d79f680`; no code changed, so the Base line stands and the citations were
re-checked at it. Supersedes: none.
Depends on: the block kernel `score_block_posterior` and its per-thread work (validated: yes,
`prob_table_matrix_scoring_report.md`); `memoize_shifted_ptcl` (validated: yes, the seeded path's banks);
`polar_matching_bench` with its suites `shiftmap`, `shsrch` and `block_prod` (validated: yes as measure-only
benchmarks, with the two caveats of section 2); bgal on the Dell (`/data/bgal/tst`, validated: yes, the runs of
2026-11-21 and 2026-11-28).
Integration owner: `polarft_calc` (`src/main/pftc`) and the map path of the dense table's fill
(`fill_tab_range`, `finish_particle_map`, `simple_eul_prob_tab.f90`); the layering `pftc -> probabilistic table ->
matcher` is unchanged. Queue: `polar_shift_laplace_width.md` owns what the width means and how `shsig` is recorded;
this plan changes neither. `lm_optimizer.md` owns the solver's choice. `polar_continuous_view.md` edits
`simple_polarft_cont_calc.f90`; this plan does not. At most two runs are in flight in SIMPLE (division note,
decision 4).

## 1. Why

The map path of the dense table (`l_centring`) does two things per particle after the block kernel has scored its
row. It screens a pool of references with one Fourier-Bessel shift map a pooled pair (`gen_shiftmap`, then
`shiftmap_mode` with the width under `width_cutoff`), and it refines the best few with an in-cell L-BFGS-B search
(`minimize_in_cell`). `ts_refine` times both together (`simple_eul_prob_tab.f90:621-695`).

mlx-fortran's run `mlxf_joint_search` (2026-12-06, the M5 Ultra's GPU, synthetic particles) replaced both in its
toy copy of this path by forms made of the block kernel's ingredients:

- **The screen as rows.** One copy of the particle a shift of the map's own lattice, and one row a copy and
  reference: the kernel's product over the maps' band and one inverse transform, which is the loss at every
  rotation. The mode and the width are reduced from the rows. On the GPU the screen's stage went from 13.7 to
  2.0 s on the window and from 19.6 to 4.4 s on the disk against the toy's host copy of the maps.
- **The search as a patch.** 81 shifts a quarter of the map's step apart about the cell on the full band, the
  best node and rotation, the quadratic fit of `fit_quadratic_step` and one more row. On the GPU the window's
  searches went from 11.1 to 5.9 s.

Neither form was built or timed on a CPU. Every number above is the toy's and is *derived* here: it says where to
look, and it is never a floor (division note, section 4). What the toy gives for the CPU question, all *derived*:

| Quantity (M5 Ultra, the grids of box 180) | Window (43 shifts) | Disk (351 shifts) |
| --- | --- | --- |
| Host map: construction, mode, width (thread-seconds a map, ten threads) | 2.2e-4, 3.2e-5, 1.7e-4 | 9.6e-4, 2.0e-4, 1.1e-3 |
| A row may cost at most this for 1.30 (the range: no map to every map takes a width) | 4.5e-6 to 7.6e-6 | 2.5e-6 to 5.0e-6 |
| A row on MLX's CPU device (Accelerate, about one thread; read 2026-12-06 with the small-allocation zone on) | 2.3e-6 s | 2.3e-6 s |
| A patch | at most 83 evaluations of every rotation on the full band a search | off (1.10 on the GPU) |

A row is about one pair of the block kernel without its draw, on half the shells. So the screen is open on the
window, and on the disk only just where few maps take a width (2.3e-6 against 2.5e-6). A copy of a particle read
5.3e-5 s on that device. A search of L-BFGS-B evaluates every rotation only in its scans
(`float32_kernels_and_pcg_precond.md` records about 11.8 cost-and-gradient evaluations a search, each at one
rotation), so a patch of 83 full evaluations is unlikely to win on a CPU. Both are guesses. This plan replaces
them by SIMPLE's own numbers before anything is built, and builds only what those numbers pass.

Found beside the forms, for the read: `shiftmap_draw` allocates three arrays a call when a width or a draw is
taken (`simple_polarft_shiftmap.f90:699`). In the toy the width's stage ran 3 to 5 times slower when macOS's
small-allocation zone was off (`MallocNanoZone=0`, which the shell of a desktop app sets); construction and mode
did not move. Not measured in SIMPLE.

## 2. Contract

- Nothing in production changes before a form has passed its bar in the benchmark (decision 1). Phases 0 to 2
  leave every production output byte-identical.
- The rows answer `shiftmap_mode`'s questions for a pooled pair: the mode's rotation and shift, its loss, and
  the width at the physical temperature. They take them over shifts that stay in the particle's axes, where the
  map's cells turn with the reference. At a rotation that is a whole number of direction steps a cell of the map
  is the row's loss; elsewhere the two sample the same posterior at other shifts. An adoption is therefore
  result-changing, judged by what the refinement ends with and by maps on data, never cell by cell.
- The width keeps its definition (`shiftmap_draw`: the standard deviation of the shift in the particle's axes
  at the physical temperature). Its value under the rows is taken as it is (decision 3).
- The patch answers `minimize_in_cell`'s questions: the score, the shift in the particle's axes, the rotation,
  and whether it beat the origin's best (`origin_corr`). Its limits and its disk are the search's.
- Precision: single, as the block kernel sums. The keyed draws are untouched: neither form draws.
- Thread identity holds as today: a fill at one thread and at any team gives the same rows
  (`polar_matching_bench suite=fills`).
- Off-state: there is no switch and no new parameter. The base build is the off state. `gen_shiftmap`,
  `shiftmap_mode` and `minimize_in_cell` stay for every caller a phase does not adopt, with their arithmetic
  unchanged.
- The benchmark's two caveats. `score_maps` asks every map for its width and takes a fixed stride of 16
  candidates, where production passes `width_cutoff` and takes its pool from `screen_pool_size`.
  `score_shsrch` searches a cell at the origin with the step `trs`, where production searches the map's cell
  with `step_map`. The new suites take production's shapes (decisions 6 and 8).

## 3. Decisions and rulings

1. (2026-12-06, Hans, ruled: "Measure in SIMPLE, build what clears 1.30") A form is built into production only
   where its stage gains at least 1.30 in thread-seconds against the routines it replaces, measured in SIMPLE on
   the machine of the run at bgal's team (six threads) and at one thread, on the same particles and pools,
   builds and arms interleaved. Origin of 1.30: the ruling. Frozen.
2. (2026-12-06, Hans, ruled) This plan is written from the mlx-fortran session as one new file; that session
   edits nothing else in SIMPLE, and the maintainer commits here.
3. (2026-12-06, Hans, ruled: "Use the rows' widths and count the flips") The rows' width is not forced to the
   map's. After an adoption the run counts, on bgal, the particles whose `shift_needs_disk(shsig, trs)` differs
   between the base and the adopted run at each iteration, and reports the count. Reported, not gated.
4. (ruled) A toy's number is never a floor here. The table of section 1 is context; every bar of section 6
   is measured in SIMPLE in Phase 0 or 1 and frozen before the phase it judges.
5. (ruled) Both architectures before a commit. The run's machine is the Dell; the Mac read on the M5 Ultra
   (division note, section 4, step 4) repeats the benchmark table of each adopted form. A form below 1.00 on the
   M5 is not committed without the maintainer's word. Origin of 1.00: guessed.
6. (ruled) **The screen's premise is arithmetic, before any code.** From Phase 0: `M`, production's
   thread-seconds a map (construction, selection and reduction over the maps made, from bgal's fill records),
   and `s` and `f`, the block kernel's thread-seconds a pair for its sums and its inverse transform
   (`suite=block_prod`, `us_sums` and `us_fft`). With `nsh` the lattice's distinct shifts
   (`1 + (nrho - 1) nalpha`) and `nkb/nk` the band's share of the shells, the rows cannot cost less than
   `R = nsh (s nkb/nk + f)` a pooled pair. If `M / R` is below 1.30 for a map (window, disk), its rows are not
   built: a negative result by arithmetic. Otherwise Phase 1 builds the benchmark form and measures.
7. (ruled) **The rows in the benchmark take production's shapes.** Pools of 16, 64, 256 and the pool
   nearest bgal's mean pool a particle (Phase 0 reads it: maps over particles); `width_cutoff` passed as
   `finish_particle_map` passes it; both maps; teams of six and one. A tile is the kernel's 16 copies by 32
   references on the band's rows of the memos (rows `1..nkb` and `nk+1..nk+nkb` of the `2nk`), gathered a bin
   as the kernel gathers a tile of references that are not consecutive. A copy is `memoize_shifted_ptcl`'s bank.
   The verdict is taken at bgal's pool; the pool at which the two forms cost the same is reported.
8. (ruled) **The patch's premise is arithmetic too.** From Phase 0: `S`, the thread-seconds a search (the
   solver and its scans over the searches, from bgal's fill records and from `suite=shsrch`). A patch cannot cost
   less than `P = 83 (s + f)` a search. If `S / P` is below 1.30 the patch is not built. The same ratio with 50
   in place of 83 (the toy's two-level model, never built) is reported for the read; this plan builds no
   two-level patch.
9. (ruled) `shiftmap_draw`'s three arrays move to the calculator's per-thread map work in Phase 1: an
   identical change (the maps' identity files of `suite=shiftmap` byte for byte), by the pftc guide's rule
   against a per-call allocation in a threaded loop. Its effect on `us_reduce` is reported from the Dell and
   from the Mac read. Dropped after the Mac read (Hans, 2026-12-07: "Drop decision 9"): 2 to 4 % faster on the
   Dell, 3 to 9 % slower on the M5.
10. (ruled) A form that fails its bar leaves no code in the calculator: the phase that judges it saves the
    phase-start text of every file it touches before its first edit and restores from it; the report keeps the
    numbers. A failed form's benchmark suite goes too.
11. (ruled) The curvature of the patch's fit as the Laplace width (`polar_shift_laplace_width.md`) is not
    decided here; if the patch is adopted, the report says what its fit holds and at which rotation.

Defaults taken without a question: the benchmark suites keep their own FFTW planning defaults, recorded beside
every row; identity comparisons at one thread with `fftw_plans=estimate`; timings are the benchmark's own (a
warm-up, the best of three, thread-seconds beside wall) with the load recorded; the new suites are named `rows`
and `patch`.

## 4. Not in this plan

- No GPU, no MLX, no `USE_MLX`: that is the integration plan's, written after the build decision.
- No change to what the width means, to `record_shift_state` or to `shift_needs_disk`.
- No change of solver, of `maxits_sh` or of the search's limits.
- No two-level patch, no patch shared across a particle's searches, no fused kernel (the toy's models).
- The neighbourhood table and the 2D tables: their map paths are not touched. Several states are measured in
  the benchmark (decision 7's cases at one and four states) but adopted only if the dense fill's pool split
  needs no new code.
- Nothing is copied from the toy (division note, section 4, step 3).

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | base builds kept; the table of section 6 filled before any edit |
| 1 | identical for production (a kernel without a production caller, the benchmark, decision 9) | fast gate with the new tester; `unit_pftc_align2D3D`; `test=identity` of `simulated_workflow_6vxx` at one thread; `suite=shiftmap` identity files byte for byte |
| 2 | identical for production (the patch without a production caller, the benchmark) | the same |
| 3 | result-changing (the screen, for each map that passed) | `suite=fills`; bgal twice, base and adopted: section 6's map tolerance; decision 3's count |
| 4 | result-changing (the searches, if the patch passed) | the same |
| 5 | measurement and docs | the 6vxx 20-seed profile after against before; fast gate |

## 6. Acceptance

- The bar: decision 1 (ruled; frozen).
- The premises: decisions 6 and 8, from Phase 0's numbers (measured there; the rule is frozen now).
- Agreement of the rows with the maps at the coinciding rotations: every cell within 1e-4 of the row's loss
  (*derived* from the toy's cap, where it measured 1e-6; guessed for SIMPLE; frozen now, a failure is a
  diagnosis).
- What the refinement ends with, on the benchmark's particles at bgal's pool, the same searches after either
  screen: the pairs whose final loss is worse under the rows less those where it is better, beyond 0.01 of a
  log-probability, stays within twice the root of their sum plus one (*derived* from the toy's rule; guessed for
  SIMPLE; frozen now).
- The patch against `minimize_in_cell` on the same cells (production's cell and `step_map`): the share of
  searches with another rotation and the share with a loss above the search's beyond the solver's tolerance.
  Phase 2 measures the base's own spread first (the search against itself from a start moved by a tenth of the
  step) and freezes the bars at that spread before the patch is judged.
- Thread identity: `suite=fills` and the new suites report zero differing entries, one thread against the team
  (measured on the base in Phase 0).
- bgal maps, after each adoption: the final FSC at 0.143 and at 0.5 within one Fourier shell of the base's, and
  the correlation of the final map with the base's at least 0.98, over the whole map and within the mask.
  Origin: ruling R5 of `prob_table_matrix_scoring.md` (2026-11-21), reused.
- 6vxx: the entry's gate rows inside the before-profile's spread, 20 seeds at one thread; a failure rate not
  above the before-profile's. Ruling R7 (Hans, 2026-12-07, applied in Phase 5, "Accept the flip"): the after-profile
  failed 5 of 20 seeds against 4. Seed 9 passed before and failed after, and the single flip is taken as the
  profile's noise. Seeds 4, 11, 16 and 19 fail in both, the discordant seeds are one to none, every gate row's
  median is inside the before spread, seed 9 was the weakest passing seed before, and the entry failed 5 of 20 at
  `f32_pcg`'s commit. The adoption of Phase 3 stands; no wider profile is run.
- Reported, not gated: decision 3's count by iteration; the fill records by stage before and after
  (`match3D fill ...` in `BENCH/REFINE3D_BENCH_PART*.txt`); the pool at which the forms cost the same; the
  disk's and the window's share of particles; the whole wall time of the bgal runs; decision 9's effect; the
  ratio of decision 8 with 50 rows.

## 7. Common rules and stop conditions

No new parameter. No floor or tolerance relaxed; a failed tolerance is a diagnosis. Fix as you go, with a
file-table row before the edit. New scratch lives in the calculator's per-thread buffers, sized at set-up, never
allocated in a threaded loop. One thread for every identity comparison. Builds for before and after from one
snapshot of the tree, interleaved, with the load beside every timing. The run never uses the maintainer's
checkout or its build. `/data/bgal` and earlier runs' directories are read only: the project is copied into the
run's scratch first. On a Mac every timing starts with `env -u MallocNanoZone`. The run never commits.
Ruling R1 (applied from Phase 0): the run is the Dell's, under arun; master is not frozen and the run does not sync
with it; the maintainer may run SIMPLE jobs on the machine, so a timing taken while the load that is not the run's
own is above 2 is retaken, and if the machine stays loaded the run waits and says so in Progress. Ruling R6
(applied from Phase 0): the earlier runs' directories under `/data2/agent_runs` and `/data2/agent_runs_home` and
everything under `/data` are read only.

Stops: a file outside the table; a benchmark phase (1, 2) leaving production not byte-identical after
diagnosis; thread identity failing; the agreement at the coinciding rotations failing after diagnosis; a bgal map
outside section 6's tolerance after an adoption; bgal's base run making no shift map (no `fill disk maps` or
`fill window maps` counted: the data precondition of Phase 0); a write under `/data/bgal`.
Not stops: a premise failing (decisions 6, 8) or a form failing its bar. Each is a negative result, recorded
with its numbers, and the run goes on with what is left. Ruling R5 (applied from Phase 2, whose failed patch struck
Phase 4): a phase that a failed premise or a failed bar strikes (decisions 6, 8 and 1) ends DONE with its Progress
entry and no source edit.
Gates no ruling may waive: the fast gate after every edit; `suite=fills` identity; the 6vxx identity of Phases
1 and 2; bgal twice before an adoption stands; the Mac read before a commit.

## 8. Phases

- **Phase 0, the base and the premises.** Release and Debug builds, the fast gate, the machine and its load.
  The command lines below checked against the UI. Then, on the base:
  `simple_test_exec test=polar_matching_bench suite=shiftmap` (teams of six and one: a map's thread-seconds by
  stage on both maps, every width taken), `suite=block_prod` (`s`, `f` and the draw's share), `suite=shsrch`
  (evaluations and thread-seconds a search), `suite=fills` (identity). bgal's `solve3D` from a scratch copy
  of the project, with the command of `float32_kernels_and_pcg_precond_report.md` (four parts of six threads,
  fixed seed); by ruling R3 (applied here) twice, from fresh copies, one after the other, because bgal `solve3D`
  is not reproducible at a fixed seed with several threads: the two base runs give the spread beside which
  section 6's map comparison and decision 3's count are read (the count between the two base runs is reported
  beside the count between base and adopted; neither is gated). From each run's
  `BENCH/REFINE3D_BENCH_PART*.txt`, by iteration: the fill's thread-seconds by stage
  (seed, score, refinement; map construction, cell selection, posterior reduction; scans, solver alone), the
  counts (disk and window maps, selections, widths, searches, evaluations and scans a search), the particles on
  the disk. From these: the mean pool, the share of maps that take a width, `M` a map and `S` a search in
  production, and the share of the screen and of the searches in the fill and in the iteration's wall time.
  Exit: section 6's base numbers recorded; decisions 6 and 8 evaluated and written with their inputs, for the
  window and for the disk; the phases that follow struck or kept accordingly.
- **Phase 1, the rows as a benchmark form** (each map that passed decision 6). A submodule of the calculator
  without a production caller: the lattice's distinct shifts, the copies, the tiles of decision 7, the mode and
  the width from the rows. Suite `rows` beside `shiftmap`: both forms on the same particles and pools,
  interleaved, with the agreement at the coinciding rotations, the refinement's outcome under either screen and
  thread identity. A tester in `unit_pftc_align2D3D`. Decision 9's change.
  Exit: the gain a map and pool at teams of six and one; the verdict by decision 1; a form below its bar
  removed by decision 10; production byte-identical.
- **Phase 2, the patch as a benchmark form** (only if decision 8 passed). A routine beside `minimize_in_cell`
  without a production caller; suite `patch` on production's cells; the base's spread measured and the bars
  frozen first.
  Exit: the gain a search; the agreement table; the verdict; a failed form removed; production byte-identical.
- **Phase 3, the screen adopted** (each map that passed Phase 1) in `finish_particle_map`, the fill's records
  given the new stages. bgal twice. Exit: the gates of section 5; decision 3's count; the fill's records
  before and after.
- **Phase 4, the searches adopted** (if Phase 2 passed). The same exit.
- **Phase 5, the profile and the report.** The 6vxx profile after against before; the policy page of the
  benchmark; the report, with its section "For mlx-fortran" (crossings 16 and 17: what was kept, with which
  constants) and the command list of the Mac read. Exit: the report written; the index row updated.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/commanders/test/simple_polar_matching_bench.f90` | suites `rows` and `patch`: scoring and checks | 1, 2 |
| `src/main/commanders/test/simple_commanders_test_highlevel_matchbench.f90` | their dispatch, cases and tables | 1, 2 |
| `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | the suites' help text | 1, 2 |
| `src/main/pftc/simple_polarft_shiftrows.f90` | new: the rows of shifted particles | 1, 3 |
| `src/main/pftc/simple_polarft_shiftrows_tester.f90` | new: its tester | 1, 3 |
| `src/main/pftc/simple_polarft_calc.f90` | interfaces and per-thread work | 1, 2, 3, 4 |
| `src/main/pftc/simple_polarft_memo.f90` | the work's allocation | 1, 2 |
| `src/main/pftc/simple_polarft_shiftmap.f90` | decision 9 | 1 |
| `src/main/pftc/simple_pftc_shsrch_grad.f90` | the patch | 2, 4 |
| `src/main/pftc/simple_pftc_shsrch_grad_tester.f90` | its tests | 2, 4 |
| `src/main/commanders/test/simple_commanders_test_class.f90` | the testers in `unit_pftc_align2D3D` | 1, 2 |
| `src/main/ui/simple_test/simple_test_ui_class.f90` | the new tester's name in `unit_pftc_align2D3D`'s `suite=` help (the registry check; added in Phase 1) | 1, 2 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90` | `finish_particle_map`: the screen, the searches | 3, 4 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | the fill profile's lines | 3, 4 |
| `doc/policies/test_environment_policy.md` | the benchmark's suites | 5 |
| `doc/implementation_notes/planned/polar_shift_rows_and_patch.md` | Progress | each |
| `doc/implementation_notes/planned/polar_shift_rows_and_patch_report.md` | new: the report | 5 |
| `doc/implementation_notes/README.md` | the index row | 5 |

## Progress

(one entry per phase, written by the run)

- 2026-12-06, Phase 0, the base and the premises (measurement; no source file changed). The Dell (Oracle Linux 8.10,
  Intel Core Ultra 9 285: CPUs 0-7 performance cores, 8-23 efficiency cores, no hyperthreading, 62 GB). Base: the
  copy's HEAD `302f78766`, which adds only this plan and `mlx_backend_polar_matching.md` to `31d79f680`, so the code
  is `31d79f680` and nothing was re-pinned (ruling R4); no launch differences (the tree was clean at launch). gfortran
  15.2.1 (gcc-toolset-15), CMake 3.26.5, the bundled OpenBLAS 0.3.34; every tree configured with `cmake -S <src> -B
  <tree> -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF
  -DPython3_EXECUTABLE=/usr/bin/python3.12` (`Debug` for the Debug tree), then `make -j20`, `make install`,
  `scripts/run_fast_gate.sh <tree>`; the OpenBLAS cache was copied read only from `~/src/SIMPLE/.deps` into the export
  before its first configure. Load: 0.00 at 16:43 before the first build (`../logs/build_base.log`); the run's own
  jobs were the only load throughout (the maintainer's desktop processes stayed idle); the load before and after every
  timing is in its `runs.log` or `load.log` (rulings R1 and R6, written into section 7, applied from here; ruling R3
  written into this phase's text). Files changed: this note only (rulings R1, R3, R4 and R6 where they belong; this
  entry). Paths below are under `/home/elmlundho/agent_runs/shift_rows/scratch/keep`; scripts in `tools/`.
  - Builds and fast gate: the export `src_base` (`git archive 302f78766`) built Release in `build_base`, kept for
    every later comparison and never rebuilt, and Debug (`-O0 -g -fbounds-check -fcheck=all` from its CMake cache) in
    `build_debug_0`, deleted after its gate. Fast gate 15 of 15 on both (10.3 s and 38.6 s; `build_base.gate.log`,
    `build_debug_0.gate.log`).
  - Citations re-checked at the base: `simple_eul_prob_tab.f90:621-695` is `finish_particle_map`'s timed refinement
    (the screen, `gen_shiftmap` and `shiftmap_mode` with `width_cutoff`, then `minimize_in_cell` with `step_map` and
    `origin_corr`, all under `ts_refine`); `simple_polarft_shiftmap.f90:699` is `shiftmap_draw`'s allocation of
    `row_weights`, `prefix` and `delta` whenever a width or a draw is taken; the two caveats of section 2 hold
    (`score_maps`: no `width_cutoff`, 16 candidates at a stride of `nrefs/16`; `score_shsrch`: the origin's cell with
    the box `trs` and a scan at the origin). One finding on the inputs: `suite=block_prod` writes zeros in `us_sums`,
    `us_fft` and `us_draw` (the parts come only from the layouts' own buffers, which the block kernel does not use),
    so `s` and `f` come from an instrumented copy (below).
  - Command lines checked against the base's UI and parser: the benchmark's keys (`suite`, `nspace`, `nstates`,
    `nptcls`, `fftw_plans`, `nthr`), `test=profile` and `test=identity` (`target`, `nseeds`, `nthr`, `ncunits`,
    `keep_outputs`, `dir`, `dir1`, `dir2`), and every key of the bgal line of the phase notes (all in the generated
    `simple_args.f90`; `envfsc` is gone and was dropped).
  - Experimental trees, never in the diff: `src_timers` (deleted after the phase; patch `patches/timers_block.patch`:
    per-thread timers of the block kernel's sums, its conjugate copy and inverse transform, and its draw, reported in
    `block_prod`'s parts columns) and `src_sizes`/`build_sizes` (`patches/timers_sizes.patch`: the same, with the
    benchmark's box, crop, sampling, mask and low-pass read from the environment, to time the kernel and the maps at
    bgal's sizes). The timers change no result: `block_prod`'s drawn entries under estimated plans are byte-identical
    to the base's (`ref_p0/README.txt`), and its time a pair is the base's within 0.8 % (within 0.2 % in most rows).
  - Identity references (`ref_p0/`, `identity/`): `simulated_workflow_6vxx` at one thread, seed offset 0, twice on
    `build_base` (997 s and 993 s, pinned to CPUs 22 and 23), `test=identity`: 182 declared outputs the same, 0
    differing (`identity/cmp_p0_a_b/identity.log`; run A kept in `identity/p0_base_a` for Phases 1 and 2). The
    `suite=shiftmap` identity files under `fftw_plans=estimate` (`polar_shiftmap_identity_{window,screen}.bin`) are
    byte-identical over four runs; the shift maps' team identity (64 particles by 16 candidates, one thread against
    six) found 0 differing maps in all six timed runs. `suite=fills` (six threads against one, batches, three parts,
    perturbed parts; 200 directions, one and two states, 64 particles): 96 rows, 0 differing entries
    (`bench/p0_fills`). The block kernel's drawn entries and the shift searches' records under estimated plans are
    byte-identical over three rounds.
  - The benchmark at its own sizes (box 180, crop 160, band k 2..62, so 61 shells, the coarse band to k 31, 364
    rotations; window map 4 radii by 14 directions, 43 shifts; disk map 11 by 35, 351 shifts: the toy's geometry),
    three rounds, medians, teams pinned to CPUs 0-5 (six threads) and CPU 0 (one); A-A spread (largest minus smallest
    over the median) at most 2 % for the maps, 2.1 % for the kernel, 0.3 % for the search
    (`bench/p0_bench_table.txt`). A map, every width taken, microseconds a map and thread (construction, selection,
    reduction): window 147, 16, 174 at six threads (339 in all) and 130, 16, 167 at one; disk 622, 128, 1082 (1833)
    and 577, 123, 1038; estimated plans make the construction 4 % (window) to 31 % (disk) slower. The block kernel at
    blocks of 16, a pair: 4.72 µs at six threads, of which the sums `s` 2.35, the conjugate copy and inverse transform
    `f` 0.57, the draw 1.80 (38 %); 4.27 at one thread (2.06, 0.51, 1.70). The shift search (`suite=shsrch`, 2,500
    directions, 4 references a particle): 388 µs thread-time a search at six threads, 364 at one, 11.8
    cost-and-gradient evaluations a search.
  - bgal twice on the base (ruling R3; `bgal/p0_base_{1,2}`, from fresh copies of
    `/data/bgal/tst/3_selection/tst.simple`, one after the other, the phase notes' command with
    `SIMPLE_SEED=20261120`, four parts of six threads): 12:14.6 and 12:26.6 wall, both completed. Final half-map FSC
    0.5 at 4.24 and 4.29 Å, 0.143 at 3.75 and 3.71 Å. Section 6's map comparison of the two base runs
    (`tools/bgal_maps.sh`): the FSC falls below 0.5 first at shell 78 and 77 and below 0.143 at 88 and 89, one shell
    apart (the base's own spread sits at the tolerance); the final maps correlate at 0.9986 over the box and 0.9985 in
    the mask (the postprocessed maps 0.9967 and 0.9965). The runs' per-iteration records are identical through
    iteration 63 and part at 64, where run 1 sets the band to k 2..48 and run 2 to k 2..51 (the known
    non-reproducibility). At the end, with the final stage's window (`trs` 5.96 px), no particle of either run is on
    the disk (`shift_needs_disk(shsig, trs)`); at the window of crop 120 (4.41 px) the flag would differ for 1 of
    5,061. The runs keep no per-particle width by iteration, so decision 3's count by iteration needs that record in
    Phase 3.
  - The map path in production (`tools/fill_maps.py` over `BENCH/REFINE3D_BENCH_PART*.txt`, tables in `bgal/tables/`;
    the records truncate their keys at 34 characters, which the parser matches): the dense table runs iterations 41-70
    (stages 3-5) with shift maps (disk and window maps counted: the data precondition holds; iterations 1-40 and 71-89
    are the neighbourhood table, outside this plan by section 4, whose own maps in 71-89 are not counted here: run 1,
    961,590 maps with 374 thread-seconds, and as many searches with 437). Four geometries: crop 108 with band k 2..26
    (iterations 41-48), 120 with k 2..36 (49-63), 130 with k 2..48 (64; run 2 k 2..51) and 130 with k 2..65 (65-70).
    Over the dense iterations of run 1 (run 2): mean pool 79.9 (79.7) maps a particle, exactly twice the refined count
    `projs_ns` in every iteration but the first (the posterior quantile of `screen_pool_size` never binds); a width
    taken for 59.2 % (59.2 %) of the maps; particles on the disk 3.9 % of the particle-iterations (5,061 in iteration
    41, where no particle is centred yet, then 193 falling to 1), disk maps 5.3 % of the maps. `M` = 97.8 (101.5) µs
    thread-time a map (construction 54.3, selection 5.8, reduction 37.7); `S` = 240 (246) µs a search (scans 87,
    solver alone 152; 11.2 cost-and-gradient evaluations and 4.4 scans a search). Of the fill's thread-seconds (3,746;
    3,850) the screen is 31.7 % (31.9 %), the searches 38.8 % (38.7 %), the block kernel 28 %; of the dense
    iterations' wall time (328 s; 334 s, 47 % of the iterations' wall) about 17.9 % (18.2 %) is the screen and 22.0 %
    (22.3 %) the searches (the stages' share of the fill's thread-seconds times the slowest part's fill wall). The A-A
    spread of these numbers is 4 % for `M` and 3 % for `S`.
  - Decision 6 written out (`tools/premises.py`, `premises/premises_p0.txt`). Inputs, by geometry, for the window and
    the disk: `nsh = 1 + (nrho - 1) nalpha` from the records' grid lines (`setup_shiftmaps`; the benchmark at the same
    sizes reproduces them): window 2 by 7, 8 shifts (25 at k 2..65, 3 by 12); disk 5 by 18, 73 shifts; 7 by 24, 145; 9
    by 30, 241 (10 by 35, 316, run 2); 12 by 40, 441. `nkb/nk` (the coarse band ends at `kscreen = max(kfrom + 1, kto
    / 2)`): 12/25, 17/35, 23/47 (24/50), 31/64, 0.48 to 0.49. `s` and `f` from the instrumented benchmark at each
    geometry (box 256, 1.275 Å, mask 180 Å, the crop and band above; three rounds, spread at most 1.3 % but one 4.6
    %), six threads, with estimated plans as the seeded bgal runs plan (a run with `SIMPLE_SEED` set plans its
    transforms with `FFTW_ESTIMATE`: `has_global_seed` in `simple_polarft_memo.f90` and `new_shiftmap`; an unseeded
    run measures them): 0.452 and 0.183 µs a pair at crop 108, 0.578 and 0.186 at 120, 0.924 and 0.272 at 130 with k
    2..48, 1.436 and 0.281 at 130 with k 2..65 (at these sizes the draw, 0.95-1.07 µs, is 38-60 % of the kernel).
    Hence `R`, µs a pooled pair: window 3.2, 3.7, 5.8, 24.4; disk 29.2, 67.7, 174.5, 430.7. `M` per map from the
    records (each iteration's map thread-seconds split between the maps by the benchmark's per-map cost at the same
    sizes and the record's width share; run 1, weighted by the maps): window 62, 78, 107, 210; disk 248, 468, 898,
    1697. `M/R` over the run (run 1; run 2): window 14.98 (15.44), disk 8.25 (9.26), the two maps together 13.4
    (14.0); at one thread with measured plans 16.2 and 8.4. Two like-for-like readings, since the bgal parts run 24
    threads over performance and efficiency cores while the benchmark runs on performance cores alone (bgal's own
    block kernel costs 1.95-2.6 times the benchmark's a pair at the same sizes): `R` scaled by that factor gives
    window 6.28 and disk 4.08 (the smallest geometry value, the disk at k 2..65, 1.53); the benchmark alone at bgal's
    sizes (its maps at the record's width share, weighted by production's map counts) gives window 9.5 and disk 5.5.
    At the benchmark's own sizes (box 180, the toy's geometry) with production's width share: window 3.59 at six
    threads and 3.74 at one, disk 2.29 and 2.46. Every reading is above 1.30 for both maps: **decision 6 passes for
    the window and for the disk; Phase 1 is kept for both maps.**
  - Decision 8 written out: `P = 83 (s + f)` per geometry, 52.7, 63.4, 99.3 and 142.5 µs at six threads with estimated
    plans; production's `S` 163, 247, 339 and 434 µs (335-473 by iteration) at those geometries (run 1, weighted by
    the searches). `S/P` over the run: 3.46 (3.55), with 50 rows for the read 5.75 (5.90); at one thread with measured
    plans 3.54. Like-for-like readings: with `P` scaled by the kernel's production-to-benchmark factor (1.95-2.6 by
    geometry) 1.50 (1.49), with 50 rows 2.50; the benchmark's own search at bgal's sizes (a box of `trs` about the
    origin's cell and a scan at the origin, which production does not make) 1.73; at the benchmark's own sizes 1.60 at
    six threads and 1.70 at one (2.66 and 2.83 with 50). Every run-level reading is above 1.30: **decision 8 passes;
    Phase 2 is kept.** The margin is thinnest late: in the scaled reading the last geometry falls from 1.31 (iteration
    65) to 0.91 (iteration 70), as the searches get cheaper while the pool shrinks; iterations 66-70, below 1.30, hold
    6.8 % of the searches. Phase 2's benchmark judges the patch on production's cells.
  - Section 6's base numbers: thread identity of the base (`suite=fills` and the shift maps' team identity, 0
    differing); the benchmark's A-A spreads (above); bgal's map A-A (one shell at both FSC thresholds, correlation
    0.9986 and 0.9985); the 6vxx identity A-A (182 of 182). Reported: the fill records by stage and iteration
    (`bgal/tables/p0_base_{1,2}_iters.tsv`), the disk's and the window's share (3.9 % and 96.1 % of the
    particle-iterations; 5.3 % and 94.7 % of the maps), bgal's whole wall time (12:14.6, 12:26.6), the ratios with 50
    rows. The agreement at coinciding rotations, the refinement's outcome under either screen and the patch's bars are
    measured in Phases 1 and 2.
  - Exit: section 6's base numbers recorded, with the A-A spreads of the benchmark and of bgal, met; decisions 6 and 8
    evaluated and written with their inputs, for the window and for the disk, met; the phases that follow: Phase 1
    kept for both maps, Phase 2 kept, Phases 3 and 4 depend on Phases 1 and 2's bars.
  - What it means, in short: on bgal the map path is about 70 % of the dense table's fill and 40 % of its iterations'
    wall time, split between the screen (a map costs 98 µs a pooled pair) and the in-cell searches (240 µs a search).
    At bgal's sizes the block kernel's product and transform are cheap (0.6-1.7 µs a pair) and the window map has only
    8 shifts, so the rows' least cost is a small fraction of a map's (6 to 15 times below it), and even the disk's 73
    to 441 shifts leave a factor of 4 to 8. The patch's least cost is 83 kernel pairs, a third to two thirds of a
    search depending on how production's contention is counted. Neither form is struck by arithmetic; whether either
    pays is what the benchmark forms of Phases 1 and 2 measure, against the bar of 1.30 at six threads and at one.

- 2026-12-06, Phase 1, the rows as a benchmark form (identical for production; no production caller). The Dell, the
  same machine, base and build recipe as Phase 0; load before and after every timing in its `runs.log` (0.2 to 4.3
  with the run's own six threads; no foreign job appeared). Paths below are under
  `/home/elmlundho/agent_runs/shift_rows/scratch/keep` unless they start with `src/`. Files changed: the new
  submodule `src/main/pftc/simple_polarft_shiftrows.f90` and its tester `simple_polarft_shiftrows_tester.f90`;
  `simple_polarft_calc.f90` (the rows' types, per-thread work, bindings and interfaces; decision 9's three arrays in
  the map's work), `simple_polarft_shiftmap.f90` (decision 9), `simple_polarft_memo.f90` (the memo workspace's kill
  releases the rows), the benchmark `simple_polar_matching_bench.f90` and its driver
  `simple_commanders_test_highlevel_matchbench.f90` (suite `rows`), `simple_test_ui_highlevel.f90` (the suite's help),
  `simple_commanders_test_class.f90` and `simple_test_ui_class.f90` (the tester in `unit_pftc_align2D3D`; the second
  file was added to the file table before its edit, because the fast gate's registry check requires every sub-suite
  in the `suite=` help), and this note. The phase-start text of every file is in `phase1_start/` (decision 10).
  - The rows (`simple_polarft_shiftrows.f90`): `setup_shiftrows` takes a map's lattice as copies in the particle's
    axes (the origin once, then each radius past it in every direction: 43 copies for the benchmark's window, 351
    for its disk), with each copy's cell measure as the map counts it (the origin holds the map's `nalpha` cells of
    the zero radius); `shiftrows_copies` makes the particle's copies once (`memoize_shifted_ptcl`'s bank, kept on
    the band's rows 1..nkb and nk+1..nk+nkb); `shiftrows_screen` scores a pool of references in tiles of decision 7
    (16 copies by 32 references gathered bin by bin, the block kernel's product `cgemm` and its batched inverse
    transform, in the block kernel's own per-thread work and plan) and reduces every pair's rows to `shiftmap_mode`'s
    answers: the mode of the tempered posterior (first copy of the largest mass, first rotation of the smallest
    loss), its loss, its shift in the reference's frame at its rotation, and the physical width (each row's weights
    relative to its own minimum, cut at 40 nats as the map cuts, combined over the rows with a running peak in
    double precision). The width is always reduced (rows below the running peak by 40 nats cost nothing); the
    caller applies the fill's width cutoff afterwards in the pool's order, which gives the answers of production's
    rule. Decisions taken under delegation, all revisable by the plan's terms: the rows' per-thread work is its own
    type, allocated by `setup_shiftrows` because its size depends on the map's lattice and released with the memo
    workspace; a short last tile uses half the width (16 references, a second transform plan made at set-up), so
    that a pool of 80 is 32 + 32 + 16 references rather than three tiles of 32; the row's minimum is a vectorised
    reduction. The copies stay `memoize_shifted_ptcl`'s (decision 7), at about 47 µs each on the benchmark.
  - Finding: OpenBLAS rounds a `cgemm` element by its column's place in the product (a last-bit difference of one
    width between a reference in column 32 and the same reference alone). A pair's values do not depend on its
    neighbours in its column; a pool is fixed per particle, so a fill is the same on any team. The block kernel's
    "a reference keeps its column" rests on the same fact.
  - Tester (`unit_pftc_align2D3D suite=polar_shift_rows`, 30 checks, 0.16 s): every cell of two maps at the rotations
    that are whole direction steps against its copy's row (4,512 cells, largest difference 2.4e-7); the screen
    against every (copy, rotation) loss evaluated in double precision from the polar data with the lattice derived
    independently (8 of 8 modes, loss error 9.6e-8, width error 1.8e-7 relative); a pair bit for bit in its column
    whatever its neighbours, and within rounding alone; a forced team of 24 against one thread bit for bit. Three
    planted faults were caught and removed: the mode's shift in the wrong frame, the origin's cells counted once,
    the width at the tempered temperature. An independent review of the code found no wrong result in the
    products, transforms, reductions or lifecycle; its points were fixed before the measurements (the width's
    second moment from the single-precision shifts, guards against stale copies and a rebuilt map, a heap temporary
    in the reduction's call, comments).
  - Gates: fast gate 15 of 15 on the Release tree `repo/build` and on the Debug tree `build_debug_1` (bounds
    checks), final code (`../logs/repo_gate2.log`, `build_debug_1.gate2.log`). Production byte-identical against
    Phase 0 on the frozen install `frozen/p1_rows`: `simulated_workflow_6vxx` at one thread, `test=identity` 182 of 182
    the same (`identity/cmp_p0a_p1_p1_rows/identity.log`); `suite=shiftmap`'s identity files under estimated plans
    byte-identical for both maps (`bench/p1_p1_rows_shiftmap_est_t1`); `suite=fills` identical in every
    configuration at one and two states (`bench/p1_p1_rows_fills`).
  - Decision 9 (the draw's `row_weights`, `prefix` and `delta` in the map's per-thread work instead of a per-call
    allocation): identical (the identity files above). Its effect on the reduction, every width taken, three
    interleaved rounds of base and Phase 1 (`bench/p1dec9_*`): window 175.4 to 171.6 µs a map at six threads and 167.0
    to 160.9 at one, disk 1081.8 to 1047.6 and 1039.2 to 1006.9, 2 to 4 % against an A-A spread of 1.4 to 3.6 % of a
    map's cost on the base: small, at the edge of the noise.
  - Suite `rows` (`bench/p1rows_p1_rows_t{6,1}_r{1,2}`, table `bench/p1_rows_table.txt`): the benchmark's sizes (box
    180, crop 160, 2,500 directions, one and four states, measured plans as unseeded production plans), every
    particle's pool in production's order from the block kernel's row at the stored shift, the screen with the fill's
    width cutoff (budget half the pool, as bgal's pool is twice the refined count), both forms on the same particles
    and pools, interleaved (best of three each), two rounds; six threads on CPUs 0-5 (the benchmark also times three
    and one there) and one thread on CPU 0. Gain (the maps' thread-time over the rows'), one state, six threads /
    one thread, the rounds' range in brackets:

    | pool | window | disk |
    | --- | --- | --- |
    | 16 | 1.29 (1.285-1.289) / 1.32 (1.318-1.326) | 0.87 (0.866-0.882) / 0.92 (0.917-0.922) |
    | 64 | 2.26 (2.255-2.257) / 2.50 (2.498-2.504) | 1.74 (1.711-1.772) / 1.81 (1.809-1.818) |
    | 80 | 2.36 (2.351-2.367) / 2.61 (2.608-2.609) | 1.82 (1.790-1.849) / 1.89 (1.889-1.895) |
    | 256 | 2.87 (2.853-2.876) / 3.16 (3.154-3.157) | 2.25 (2.210-2.291) / 2.33 (2.325-2.331) |

    At four states the same within 0.06 (pool 80: window 2.35 / 2.59, disk 1.79 / 1.90). A map costs 309 µs (window)
    and 1,668 µs (disk) a pooled pair at six threads with the cutoff; the rows 131 and 917, of which, per pair,
    copies 27 and 222, products 68 and 409, transforms 24 and 181, reductions 13 and 102. The rows' cost a pair
    fits a + c/pool (c the copies of one particle): the forms cost the same at a pool of about 10 for the window and
    18 to 20 for the disk. At six threads the rows' products cost about 40 % more a pair than at one (the gather of
    the references' terms), the maps' 11 %.
  - Checks at pool 80, every run, both maps, one and four states (48 of 48 passed): the agreement at whole direction
    steps 4.8e-7 against the frozen 1e-4 (25,088 window cells, 86,240 disk cells); the rows' screen at one thread
    against six, 0 differing pairs; the refinement's outcome (192 particles, the fill's maps on the harness's
    calculator, the pool's refined budget searched with `minimize_in_cell` from either screen's mode, every pooled
    pair's final table entry compared at the particle's physical temperature, 0.01 of a log-probability), worse
    under the rows less better: window 821 - 815 = 6 against the bound 81.9, disk 889 - 856 = 33 against 84.5; four
    states -7 against 63.1 and -44 against 63.0; that outcome at one thread against six, 0 differing entries. The
    interpretation of the rule's "pairs" (every pooled pair's final entry) and "log-probability" (the distance times
    the physical temperature) is this run's.
  - Context, judging nothing: under estimated plans (as the seeded bgal runs plan) the gain at pool 80 is 2.34 / 2.58
    (window) and 1.93 / 2.02 (disk) (`bench/p1read_est_t6_r1`); at bgal's own sizes (an experimental copy reading the
    benchmark's box, crop, sampling, mask and low-pass from the environment, `patches/p1_rows_sizes.patch`,
    `build_p1sizes`; the four dense geometries of Phase 0, 1,000 directions) the gain at pool 80, six threads / one
    thread, is window 5.31 / 5.48, 4.95 / 4.90, 4.49 / 4.19, 3.23 / 3.07 and disk 3.56 / 3.57, 2.55 / 2.66, 2.20 /
    2.28, 1.77 / 1.87 from crop 108 to crop 130 with band k 2..65; the disk at pool 16 and the last geometry is 0.92
    (`bench/p1read_bgal_*`); every check passed there too.
  - Exit: the gain a map and pool at teams of six and one, met (table); the pool at which the forms cost the same,
    met (window about 10, disk 18 to 20); the verdict by decision 1 at bgal's pool (80), met: **the window's rows
    pass (2.36 at six threads, 2.61 at one) and the disk's rows pass (1.82, 1.89)**; a form below its bar removed by
    decision 10, met with nothing to remove; production byte-identical against Phase 0 (6vxx identity, `suite=fills`,
    `suite=shiftmap`'s files), met. Phase 3 adopts the screen for both maps.
  - What it means, in short: on the CPU the screen as rows of shifted particles costs about 40 % of the shift maps'
    thread-time on the window and 55 % on the disk at bgal's pool, more cheaply still at bgal's own (smaller) sizes,
    and gives the maps' cells to 5e-7 where the two coincide. It loses only for very small pools (below about 10 on
    the window, 20 on the disk), where making the particle's copies dominates.

- 2026-12-06, Phase 2, the patch as a benchmark form (written in two steps: the bars below were frozen here at 21:10,
  before the patch was built into a measured install and judged).
  - The base's own spread, frozen as the patch's bars (section 6). `suite=patch` on the install
    `scratch/keep/frozen/p2_spread` (made before `patch_in_cell` existed): production's cells (the dense harness's
    calculator with the fill's maps, each of 500 synthetic particles' pool of 80 at the stored shift screened by the
    maps, the refined half of the pool as finish_particle_map selects it; 20,000 cells a map), `minimize_in_cell` from
    each cell with the map's step against the same from the cell moved by a tenth of the step (a direction turning by
    the golden angle from cell to cell), six threads (`scratch/keep/bench/p2_spread_t6/polar_patch_check.tsv`). Another
    rotation: 20.46 % of the window's searches, 20.07 % of the disk's; a final loss (the distance, minus the log of
    the score) above the first search's by more than the solver's tolerance (`ftol`, 1e-5): 12.60 % and 12.26 % (below
    it: 12.80 % and 11.73 %); the search at one thread against six: 0 differing. **Frozen bars** (measured, this
    spread; never moved): the patch against the search on the same cells may end at another rotation in at most
    20.46 % (window) and 20.07 % (disk) of the searches, and with a loss above the search's by more than 1e-5 in at
    most 12.60 % and 12.26 %. The interpretation of "the solver's tolerance" as `ftol` is this run's.
  - The patch, built as a benchmark form (no production caller) and measured, then removed by decision 10. It sat beside
    `minimize_in_cell` in `simple_pftc_shsrch_grad.f90` as `patch_in_cell` (with `init_patch`, its storage made outside
    any parallel region): every rotation's score (the search's own scan, `objfun_vals`) at 9 by 9 shifts a quarter of
    the map's step apart about the cell in the reference's frame, the nodes outside the search's limits or disk left
    out; the quadratic step of `fit_quadratic_step` at the best node's rotation from its 3 by 3 neighbours and one more
    scan there, kept when it scores more; `minimize_in_cell`'s outputs (the score, the shift in the particle's axes, the
    rotation, whether it beat the origin's best). Its tester (`unit_pftc_align2D3D suite=polar_shift_patch`, 8 checks)
    found a planted optimum (a reference rotated by 23 steps and shifted by (1.1, -0.6) px) exactly, as the search did,
    and caught a planted fault (the returned shift left in the reference's frame). The suite `patch` measured it on
    the same production cells as the spread (`scratch/keep/frozen/p2_patch`, two rounds, six threads on CPUs 0-5 and one
    thread on CPU 0, `scratch/keep/bench/p2patch_p2_patch_t{6,1}_r{1,2}`); the cost on the first 400 cells a thread,
    the two forms interleaved, best of three each.
  - The cost a search, thread-microseconds (round 1 / round 2): window, six threads, the search 430 / 432 and the
    patch 3,147 / 3,126, **gain 0.137 / 0.138**; one thread 407 / 406 against 2,982 / 2,977, 0.137 / 0.136. Disk, six
    threads 448 / 449 against 4,402 / 4,381, **gain 0.102 / 0.103**; one thread 425 / 423 against 4,188 / 4,180, 0.101 /
    0.101. The search makes 4.4 scans a search (with about 12 cost-and-gradient steps between them), the patch 58
    (window: a third of the nodes fall outside the search's limits of 3 px) and 81 (disk). A scan costs 51 to 56 µs
    on the full band.
  - The agreement on the 20,000 cells a map (the same in both rounds and at both teams): the patch ends at another
    rotation than the search in 80.15 % (window) and 79.23 % (disk) of the cells, against the frozen bars of 20.46 % and
    20.07 %: **failed**; with a loss above the search's by more than 1e-5 in 10.38 % and 4.57 %, against 12.60 % and
    12.26 %: passed; with a loss below it in 78.9 % and 78.5 %. The patch at one thread against six: 0 differing.
  - Mechanism of the loss. The premise (decision 8) priced a row of the patch as a pair of the block kernel (2.9 µs on
    the benchmark), whose particle and reference terms are memoised once and serve every pair of a fill. A node of the
    patch needs the pair's terms at its own shift, and the CPU forms them per node: the shift matrices and a transform
    of every shell, which is the search's scan at 51 to 56 µs, about 18 times the kernel's pair. With no sharing across
    a particle's searches (section 4), 58 to 81 such scans cost 7 to 10 times the search's few scans and short
    gradient steps. The patch also answers another question than the search: it scores its whole box at every
    rotation and finds lower losses at other rotations in four cells of five (on the benchmark's synthetic
    particles, whose landscapes are rugged), where the search refines the cell's rotation locally; its rotations fall
    outside the search's own spread.
  - Verdict by decision 1: **the patch fails its bar** (0.14 on the window, 0.10 on the disk, at six threads and at
    one, against 1.30), and fails the rotation bar besides. Decision 10 applied (its first use): every source file the
    phase touched was restored from its phase-start text (`scratch/keep/phase2_start/`; the plan's decision 10 rule,
    not `git show <base>`, because five of these files carry Phase 1's changes, the suite `rows` and the tester's
    registration; count corrected in Phase 5):
    `simple_pftc_shsrch_grad.f90` and its tester (now equal to the base), the benchmark, its driver, the test table and
    the two UI files (now equal to Phase 1's). The source tree equals the frozen Phase 1 diff byte for byte. The
    patch's full diff is kept for the record in `scratch/keep/patches/p2_patch_form.patch` and its install in
    `scratch/keep/frozen/p2_patch`. Ruling R5
    therefore strikes Phase 4 (the searches adopted), which ends without a source edit. Decision 11 (the fit's
    curvature as the Laplace width) does not arise.
  - Gates on the restored tree: fast gate 15 of 15 on the Release tree (`scratch/logs/p2_final_gate.log`) and on the
    Debug tree (`scratch/keep/build_debug_1.gate3.log`). Production byte-identical against Phase 0 on the frozen install
    `scratch/keep/frozen/p2_final`: `simulated_workflow_6vxx` at one thread, `test=identity` 182 of 182 the same
    (`scratch/keep/identity/cmp_p0a_p1_p2_final/identity.log`); `suite=shiftmap`'s identity files under estimated plans
    byte-identical for both maps; `suite=fills` identical in every configuration at one and two states
    (`scratch/keep/identity/p2_ident.log`).
  - Files changed by this phase in the end: this note only (this entry). The file table is unchanged.
  - Exit: the gain a search, met (0.14 window, 0.10 disk, at six threads and one); the agreement table, met (above);
    the verdict, met: the patch fails decision 1 and the frozen rotation bar; the failed form removed, met (decision
    10, the source equal to Phase 1's); production byte-identical, met. Phase 4 is struck by ruling R5.
  - What it means, in short: on the CPU an in-cell search by a patch of 81 full-band scans costs 7 to 10 times
    production's L-BFGS-B search, because every node needs its own shifted terms (one transform of every shell), which
    the block kernel's price per pair, the basis of the premise, does not include. The toy's gain lived on the GPU's
    parallel scans; on the CPU only a search that scans little can be cheap. The patch scores its whole box and so
    lands at other rotations four times in five, outside the search's own spread.
- 2026-12-06, Phase 3, the screen adopted (result-changing; both maps passed Phase 1, so the rows replace the coarse
  maps of the disk and of the window). The Dell; the run's own jobs were the only load (the load at each run's start
  is below and in its `run_info.txt` and `load.log`; light reads of tables and maps ran during base 4's first two
  minutes). Paths are under `/home/elmlundho/agent_runs/shift_rows/scratch/keep`.
  The phase-start texts are in `phase3_start/`; the adopted install is frozen with its diff as `frozen/p3_adopted`.
  - What changed in production. `finish_particle_map` no longer builds a coarse map for each reference of the pool.
    It gathers the same pool in the same order, makes the particle's shifted copies once (`shiftrows_copies`) and
    screens the whole pool in one call (`shiftrows_screen`). That call gives each pair the tempered mode (rotation,
    shift in the reference's frame, loss) and the shift's physical width. The width is kept, as before, only for a
    loss inside its state's budget of best losses so far, in the pool's order (`update_screen_best`). The refinement
    that follows is unchanged. The rows are set up after the maps for both maps, and the set-up keeps them while no
    map is built anew (a fill's next batch). The pool's per-thread arrays are allocated with the block kernel's,
    before the threaded loop. The fill's records gain the rows' stages: the pairs screened on the disk's and on the
    window's lattice, the copies made, the rows reduced, and the thread-seconds of copies, products, transforms and
    reductions. The geometry lines are written whenever a geometry was built or reused. The coarse maps' counts and
    times are no longer written, because the fill makes no coarse map. `fill coarse maps (all)` keeps its name and
    now counts the screened pairs. The rows' tester gains a check that a set-up on unchanged maps keeps the rows and
    the thread's copies (34 checks). A review by a subagent found no wrong-result bug. Three findings were fixed
    before the runs: the records' split by map and their gating, a test that could not fail, and two comments.
  - Gates of section 5. Fast gate 15 of 15 on the Release tree after every edit (last: `../logs/p3_gate3.log`) and on
    the Debug tree at the final code (`build_debug_1.gate_p3.log`). The rows' tester passes 34 of 34 on both trees.
    `suite=fills` on the frozen install (`bench/p3_fills_adopted`): 96 configurations, every row, selection and
    extra identical between one thread and the team, across batches and across parts. The benchmark `suite=rows` on
    the same install passes its 16 checks with Phase 1's values (`bench/p3_rows_check_t6`; no timing read from it).
  - bgal, section 6's map tolerance. One adopted run from a fresh copy (`bgal/p3_adopted`, 22:20 to 22:32, load 1.22
    at the start). The reading was fixed in the journal before the run: "within one shell of the base's" means
    within one Fourier shell of at least one of Phase 0's base runs, and the correlation is taken against base run 1
    with base run 2 beside it. The base runs first fall below FSC=0.5 at shells 78 (base 1) and 77 (base 2), and
    below FSC=0.143 at 88 and 89. The adopted run falls at shells 77 and 89: within. As SIMPLE reports them, the
    adopted run reaches 4.29 Å at FSC=0.5 and 3.71 Å at 0.143; base 1 reaches 4.24 Å and 3.75 Å, base 2 4.29 Å and
    3.71 Å. Correlation of the adopted final map with base 1's: 0.99813 over the whole map and 0.99798 in the mask.
    With base 2's: 0.99802 and 0.99786. Between the base runs: 0.99858 and 0.99847. **Passed** (floor 0.98).
  - Two more base runs, for decision 3 (deviation). Phase 0's base runs kept no per-iteration record of each
    particle's shift sigma, so the base was run twice more on `build_base` from fresh copies. A watcher copied the
    project after every write (`tools/bgal_run_snap.sh`): base 3 at 22:02 (load 1.68 at the start) and base 4 at
    22:32 (started two seconds after the adopted run ended; its load of 13.7 was that run's tail). Base 4's final
    map is byte for byte base 1's (same 89 iterations), so base 4 stands for base run 1. Base 3 matches base 1 at
    the same shells (78, 88) with correlation 0.99857 and 0.99845. It took another trajectory from the
    reconstruction that closed iteration 63, so its poses differ from iteration 64. Against base 3, the adopted
    map's correlation is 0.99801 over the whole map and 0.99786 in the mask.
  - Decision 3's count (reported, not gated; `bgal/tables/p3_decision3_vs_base4.txt`). The particles whose
    `shift_needs_disk(shsig, trs)` differs at the fill of each dense iteration: shsig is read from the first project
    write of the iteration, trs is the stage's window. These flags reproduce every run's `fill particles on the
    disk` (the parts summed) in all 90 iteration cells of the three runs.
    - Adopted against base 1 (through base 4): **1,066** over iterations 41 to 70. None differ at iteration 41,
      where every particle is on the disk at its first centring. Between 30 and 63 differ an iteration from 42 to
      64, and between 1 and 21 from 65 to 70, of 5,061 particles.
    - Between the base runs (3 against 4): 27. None differ through iteration 64, then 2 to 7 an iteration.
    - Adopted against base 3: 1,069.
    - Summed over iterations 42 to 70, base 3 and base 4 put 882 and 881 particle-iterations on the disk, the
      adopted run 955. About 384 of the adopted run's flags coincide with base 3's.

    The count is by iteration number. From iteration 49 the adopted run is three iterations behind in stages, so at
    iterations 49 to 51 and 64 to 66 the two runs flag the disk against different stage windows. Not every flip
    comes from the rows' widths (decision 3: the widths are not forced to the maps'). The adopted run's dense
    iterations 71 to 74 fall outside the count, which covers its iterations 41 to 70. Over iterations 42 to 70 the
    disk holds 0.6 % of the particles an iteration on average in the base runs, 0.65 % in the adopted run.
  - The fill's records before and after (`bgal/tables/p3_records_before_after.txt` shows one part's record at
    iteration 45; `bgal/tables/p3_stage_table.txt` gives them by stage, from `tools/fill_maps.py` extended for the
    rows' keys, Phase 0's numbers unchanged).
    - The screen's thread-microseconds a screened pair fall by stage:
      - nspace 1000 at kto 26: from 84.5 to 96.7 in the four base runs to 21.3;
      - nspace 1000 at kto 36: from 74.2 to 80.8 to 22.3;
      - nspace 2500 at kto 48 (51 in base 2): from 108.8 to 115.2 to 35.6;
      - nspace 2500 at kto 65: from 207.1 to 214.5 to 130.2;
      - over every dense iteration: from 93.8 to 101.8 to 32.7.
    - The screen's share of the fill's thread-seconds falls from 0.317 to 0.320 to 0.140.
    - A search costs the same: 229 to 247 µs against 220 µs.
    - The fill's thread-seconds a particle fall from 23.7 to 25.4 ms to 18.6 ms.
    - Of the rows' 32.7 µs a pair, the products take 19.6, the copies 6.3, the transforms 4.6 and the reductions
      2.3. A particle needs 13 copies on average.
    - The peak memory is unchanged: the largest process's peak resident set is 4.60 GiB, against 4.58 to 4.70 GiB
      in the base runs.
  - Wall time of the whole bgal run (reported). The adopted run took 11:50.8 for 92 iterations. The base runs took
    12:14.6, 12:26.6, 11:51.1 and 12:23.1 for 88 or 89 iterations. The dense iterations took 9.5 s each in the
    master's wall time, against 10.8 to 11.1 s in the base. Three stages differ in length.
    - The 12.55 Å stage takes three more iterations (41 to 51 against 41 to 48). Its exit needs no gain in FSC=0.5
      or FSC=0.143 over two iterations, and the poses stalled. The base's FSC=0.143 went 6.277, 6.400, 6.400 Å at
      iterations 46 to 48, and the stage ended at 48. The adopted run's went 6.400 Å at 47, then 6.277 Å from 48
      on. The gain at 48 restarted the count; the resolution condition held again at 50, and the poses' at 51.
    - The first stage at 5.02 Å takes one more (eight iterations against seven).
    - The final stage takes one fewer than base runs 1, 2 and 4 (eight against nine; base 3 also took eight).

    The other stages have the same length in every run.
  - Files changed by this phase: `simple_eul_prob_tab.f90` and `simple_eul_prob_tab_utils.f90` (the adoption and
    the records), `simple_polarft_shiftrows.f90` (the set-up's reuse, the pairs of each map),
    `simple_polarft_calc.f90` (that interface), `simple_polarft_shiftrows_tester.f90` (the reuse check), and this
    note (this entry). The file table is unchanged; every other file equals Phase 1's frozen diff.
  - Exit, by section 5's gates:
    - `suite=fills` identity: met.
    - bgal, base and adopted, within section 6's map tolerance: met.
    - Decision 3's count: reported above.
    - The fill's records before and after: reported above.
    - The fast gate after every round of edits: met (each build gated; the last on the final code).
  - What it means, in short. In production the rows screen a pooled pair about three times as cheaply as the coarse
    map: four times in the first stage, three to three and a half in the next two, and 1.6 times at the finest.
    That removes 21 to 27 % of the fill's thread-seconds for each particle and iteration (11 to 17 % over the whole
    run, which made four more dense iterations; corrected in Phase 5). The final map correlates with the base's at
    0.998, against 0.9986 between two base runs that took different trajectories. Its FSC crosses both thresholds at
    base 2's shells, one shell from base 1's. The disk's membership changes for a few dozen particles an iteration.
    Phase 4 stays struck (ruling R5, Phase 2).
- 2026-12-06, Phase 4, the searches adopted: struck by ruling R5, ended without a source edit. This phase would
  have replaced the in-cell shift search of the dense table's map path (`minimize_in_cell`, an L-BFGS-B search of
  one pair from the screen's best cell) with the patch of 81 shifts and a quadratic fit, but only if the patch had
  passed its bar in Phase 2. It did not. At six threads the patch cost 7 to 10 times the search it would replace:
  a gain of 0.14 on the window and 0.10 on the disk, against the bar of 1.30 (decision 1); the figures at one thread
  were the same. It also ended at another rotation than the search in four cells of five, against a frozen bar of
  one in five. Decision 10 removed it in Phase 2, and the production searches stay as they are.
  - What the phase checked. The tree at the phase's start equals Phase 3's end: the tracked source diff and the two
    new files of the rows are byte for byte those of the frozen adopted install
    (`/home/elmlundho/agent_runs/shift_rows/scratch/keep/frozen/p3_adopted`). HEAD is still the run's base
    `302f78766`. Nothing was built, tested or run, because no source changed. The journal is
    `/home/elmlundho/agent_runs/shift_rows/state/journal_phase_4.md`.
  - Ruling R5 is now written into section 7, beside the rule that a failed premise or bar is not a stop. Phase 2
    applied it first but recorded it only in its Progress entry.
  - Files changed by this phase: this note only (section 7 and this entry). The file table is unchanged.
  - Exit: Phase 4 has the same exit as Phase 3, and none of it applies, because nothing was adopted. Production
    stays as Phase 3 left it: the screen by rows of shifted particles, and the in-cell searches by L-BFGS-B.
- 2026-12-07, Phase 5, the profile and the report: stopped on the 6vxx profile's failure rate, then, under ruling
  R7, ended. The Dell; the run's own jobs were the only load. Paths are under
  `/home/elmlundho/agent_runs/shift_rows/scratch/keep`.
  - The 6vxx profile, after against before (section 6). `simulated_workflow_6vxx` simulates 160 particles of the
    6VXX spike protein in 16 movies and takes them through motion correction, picking, `solve2D` and `solve3D`. It
    is gated on the map's agreement with the truth, its resolution and the poses' errors. The command was
    `simple_test_exec test=profile target=simulated_workflow_6vxx nseeds=20 nthr=1 ncunits=24 keep_outputs=no`
    (`tools/profile_6vxx.sh`).
    - Before: the base install `build_base`, 23:11:38 to 23:48:10, load 0.17 at the start (`profiles/p5_before`).
    - After: the frozen adopted install `frozen/p3_adopted`, which equals the final source, 23:48:10 to 00:24:55,
      load 1.34 at the start, the before profile's tail (`profiles/p5_after`).
    - The verdict (`tools/profile_cmp.py`, `profiles/p5_profile_cmp.txt`): every gate row's median after lies inside
      the before profile's spread.
      - Map correlation with the truth: 0.8938 against 0.8960 after (spread 0.0154).
      - Resolution at FSC 0.143: 4.026 Å in both (spread 0.187).
      - Median pair pose error: 0.994° against 0.960° (spread 0.155).
      - Pairs within 5°: 0.975 against 0.972 (spread 0.037).
      - Extracted particles, classes and checks: the same.
    - **The failure rate rose from 0.20 to 0.25:** offsets 4, 11, 16 and 19 fail in both profiles; offset 9 passes
      before and fails after. Every failing execution fails the same four rows: truth correlation, resolution, pose
      error and pairs within 5°. The plan's criterion, a failure rate not above the before profile's, is not met.
  - Diagnosis. The adoption changes every seed's result, as a result-changing screen must.
    - Offset 9's two runs are identical through iteration 42 and diverge at iteration 43, the dense table's third
      iteration, where the rows' screen acts.
    - The adopted run then ends in the failure mode of the other four seeds: truth correlation 0.55, pose error 75°.
    - Before, offset 9 was the weakest passing seed: correlation 0.86 against a median of 0.89.
    - The discordant seeds are one to none. That is no evidence of a systematic loss, and no evidence against one.
    - For context, `f32_pcg`'s base profile of the same entry at its commit failed 5 of 20 (offsets 3, 4, 11, 16, 19).

    Phase 5 may change only documents, and passing would need a looser reading of a frozen criterion, which neither
    the plan nor a ruling authorizes. So the phase stopped (2026-12-07, 00:35). Offset 9's after outputs were kept
    for inspection until the ruling; every failed execution keeps its log and metrics.
  - Done before the stop:
    - `doc/policies/test_environment_policy.md`: the benchmark's suite `rows` beside `shiftmap`, and the unit suite
      `polar shift rows` in `unit_pftc_align2D3D`'s row.
    - This note's status line.
    - Two corrections in earlier entries, each marked: five files, not four, carry Phase 1's changes in Phase 2's
      restoration; the fill's 21 to 27 % is for each particle and iteration.
    - The index row in `doc/implementation_notes/README.md`.
    - The report `polar_shift_rows_and_patch_report.md`: findings, the change by phase, decisions, deviations,
      evidence, open items with this decision first, "For mlx-fortran", the Mac read, proposed skill lines, the
      working tree and a commit message. A read-only subagent fact-checked the report; its findings were corrected.
    - Fast gate 15 of 15 on the final tree (`../logs/p5_gate.log`).
    - Cleanup: the experimental build trees and their sources (their patches stay in `patches/`) and the bulky
      outputs of failed profile executions other than offset 9.
  - Files changed by this phase: this note (status line, two marked corrections, this entry), the report (new),
    `doc/policies/test_environment_policy.md` and `doc/implementation_notes/README.md`. The file table is unchanged.
  - The stop's options for the maintainer were three: accept the single flip as the profile's noise, order a wider
    profile first (offsets 0 to 39 on both builds, about 75 minutes each), or reject the adoption.
  - Ruling R7 (Hans, 2026-12-07, "Accept the flip"), applied here and written into section 6's 6vxx line. The single
    flip is taken as the profile's noise:
    - seeds 4, 11, 16 and 19 fail in both profiles;
    - the discordant seeds are one to none;
    - every gate row's median is inside the before spread;
    - seed 9 was the weakest passing seed before;
    - the entry failed 5 of 20 at `f32_pcg`'s commit.

    The adoption of Phase 3 stands, and no wider profile was run. Seed 9's kept outputs were deleted. The report's
    stop paragraph, its section 6 and the index row's next action now carry the ruling.
  - Exit:
    - The report written: met.
    - The index row updated: met.
    - Section 5's gates: the fast gate is met (once more on the final tree after the ruling:
      `../logs/p5_gate3.log`). The 6vxx profile's failure rate (0.25 against 0.20) is accepted by ruling R7; its
      gate rows are inside the before spread.
- **The read on Apple silicon, 2026-12-07** (decision 5; on the M5 Ultra, interactive, from scratch copies of the base
  and of the run's tree, Release, `env -u MallocNanoZone`). Fast gate 15 of 15 on both; the rows' tester 34 of 34;
  `suite=rows` checks 16 of 16; `suite=fills` 0 of 96 differing. Gain of the rows at bgal's pool of 80: window 2.14 at
  six threads and 2.16 at one, disk 1.43 and 1.47 (bar 1.00 on the M5: met; the Dell's 1.30 met too). Decision 9's
  change is slower there: `us_reduce` +9 % window and +5 % disk at six threads, +3 % and +6 % at one (the Dell: 2 to
  4 % faster). Numbers in the report's section 8.
- **Decision 9 dropped, 2026-12-07** (Hans: "Drop decision 9"). `simple_polarft_shiftmap.f90` restored to the base
  and the three components removed from `shiftmap_work` in `simple_polarft_calc.f90`. On the M5: `make`, the fast
  gate 15 of 15, `unit_pftc_align2D3D` 8,139 of 8,139, `suite=fills` 0 of 96 differing.
