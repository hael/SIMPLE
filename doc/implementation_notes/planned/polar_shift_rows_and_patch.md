# The shift screen as rows of shifted particles and the in-cell search as a patch, on the CPU: measured first

Status, 2026-12-06: planned and ruled. Decisions 1 to 3 were ruled at drafting and 4 to 11 at the maintainer's
read the same day, each as recommended. Drafted on the M5 Ultra from the mlx-fortran session on the maintainer's word,
as the lift of crossings 16 and 17 of mlx-fortran's ledger (`mlxf_simple_crossings.md` there), by the five steps of
`mlx_fortran_division_of_work.md`, section 4. This note is the only file that session wrote in SIMPLE.
Base: `31d79f680` (re-pinned 2026-12-06 from `3a4dbfd95` after a fast-forward to origin; no file of the table but
`simple_commanders_test_class.f90` and `test_environment_policy.md` changed, and no line this plan cites). Supersedes: none.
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
   from the Mac read.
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
  above the before-profile's.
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

Stops: a file outside the table; a benchmark phase (1, 2) leaving production not byte-identical after
diagnosis; thread identity failing; the agreement at the coinciding rotations failing after diagnosis; a bgal map
outside section 6's tolerance after an adoption; bgal's base run making no shift map (no `fill disk maps` or
`fill window maps` counted: the data precondition of Phase 0); a write under `/data/bgal`.
Not stops: a premise failing (decisions 6, 8) or a form failing its bar. Each is a negative result, recorded
with its numbers, and the run goes on with what is left.
Gates no ruling may waive: the fast gate after every edit; `suite=fills` identity; the 6vxx identity of Phases
1 and 2; bgal twice before an adoption stands; the Mac read before a commit.

## 8. Phases

- **Phase 0, the base and the premises.** Release and Debug builds, the fast gate, the machine and its load.
  The command lines below checked against the UI. Then, on the base:
  `simple_test_exec test=polar_matching_bench suite=shiftmap` (teams of six and one: a map's thread-seconds by
  stage on both maps, every width taken), `suite=block_prod` (`s`, `f` and the draw's share), `suite=shsrch`
  (evaluations and thread-seconds a search), `suite=fills` (identity). bgal's `solve3D` once from a scratch copy
  of the project, with the command of `float32_kernels_and_pcg_precond_report.md` (four parts of six threads,
  fixed seed), and from its `BENCH/REFINE3D_BENCH_PART*.txt`, by iteration: the fill's thread-seconds by stage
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
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90` | `finish_particle_map`: the screen, the searches | 3, 4 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | the fill profile's lines | 3, 4 |
| `doc/policies/test_environment_policy.md` | the benchmark's suites | 5 |
| `doc/implementation_notes/planned/polar_shift_rows_and_patch.md` | Progress | each |
| `doc/implementation_notes/planned/polar_shift_rows_and_patch_report.md` | new: the report | 5 |
| `doc/implementation_notes/README.md` | the index row | 5 |

## Progress

(one entry per phase, written by the run)
