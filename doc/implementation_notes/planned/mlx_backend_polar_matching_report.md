# MLX backend for polar matching: report of the second run (Phases 8 and 9)

Nothing here is ready to commit. The maintainer reads the diff first, and before any commit a build without MLX
(`-DUSE_MLX=OFF`) must pass the fast gate on x86 Linux, which this run could not do on the Mac (ruling R5; open).
The run `mlx_backend_b` (2026-12-08 and 09, the Apple M5 Ultra) started from SIMPLE's master at `9c8ca9ba6` with
mlx-fortran `c7f3058` (MLX 0.32.4 and mlx-c 0.8.0 from Homebrew, gfortran 16.2), ported the first run's tree onto
it (Phase 8) and did the rework the maintainer ruled at his read of the first run (Phase 9). Both phases ended
with their exits met. Everything is in the working tree; nothing is committed.

Plan: `mlx_backend_polar_matching.md` (its Progress has each phase's and each step's full entry). Diffs:
`~/agent_runs/mlx_backend_b/review/phase_8.diff` and `phase_9.diff`. Evidence:
`~/agent_runs/mlx_backend_b/scratch/keep/` (`keep/` below). The first run's directory,
`~/agent_runs/mlx_backend_a/`, is `A/`.

Terms. The *dense table* is the probability table of `refine=prob` (every reference for every particle); its
*fill* scores the rows and refines the shifts. The *block fill* is the CPU route (blocks of 16 particles on the
host's threads); the *tile fill* sends a tile of particles to the polar calculator's *device*. The *stand-in* is
a device on the host that answers with the CPU kernel, so the tile fill runs in every build. *Key off* is
`mlx=no`, the default.

## What was learned

1. **SIMPLE needs no variable for MLX.** The engine of the dense rows now sums each pair over the band in a
   custom kernel of its own instead of MLX's matrix product, which the M5's GPU computes at reduced precision
   unless `MLX_ENABLE_TF32=0` is in the environment. With the variable unset the rows agree with the CPU's block
   kernel to 1.6e-7 of a row's largest distance (3.2e-7 to 4.0e-7 with the library's product and the variable
   set), and the device takes 0.66 to 0.73 times the matrix-product form's time a pair (the bar was 2.0). The
   job-script line and the `setenv` of the first run are gone; `info_machine` says whether the library's
   products are full float32 and refuses nothing for it.
2. **The changed draws are at the host's own rate.** Under decision 44's rule (at most twice the control's count
   plus two, at most 10 in 10,000 pairs; the control is SIMPLE's per-pair kernel against its block kernel) all
   twelve half-cases pass: 33 to 414 changed draws against the control's 36 to 414, 2.5 to 4.1 in 10,000.
3. **The first run's memory overrun was the tile queueing every product at once.** With one product in
   evaluation and no concatenation copies, MLX's peak less the resident references fell from 1.7 to 2.4 GB to
   0.24 to 0.25 GB in the suite (the tile is 1.07 GB) and is 0.12 to 0.21 GB in every record of the real-data
   run; the device became about 7 % slower a pair.
4. **The fill as one object holds byte for byte and stays as fast.** The two routes as extensions of the fill,
   each `run` the first run's driver's `run` with `self` for the session, give the base's identity files, the
   base's 6vxx workflow, twenty identical team runs, and two real-data runs inside the timing rule.
5. **The fast gate's entry is back within its bound**: `unit_pftc_align2D3D` takes 11.1 s with MLX, 10.8 s
   without and 33.9 s in Debug (bounds 12 and 40 s; 25.3, 21.3 and 80.8 s with the whole matrix in it).
6. **On real data the score leaves the host.** One `solve3D mlx=yes` of beta-galactosidase ends at 4.03 Å (FSC
   0.143) like the before-profile's seed 1; the dense score's thread-seconds fall from 498 to 14 and the dense
   fill's region from 184 to 132 s; the refinement (screen and searches) is now nearly all of the fill.
7. **Master's head behaves as the first run's base did.** The before-profile at this base matches the first
   run's seed by seed in final resolution but for two seeds, and the CPU route still does not repeat a seed in
   3 parts of 10 threads.

## What changed, by phase

| Phase | What | Files | Diff |
| --- | --- | --- | --- |
| 8, the base again and the port | base builds, identity files, before-profile; the first run's 52 files ported onto master; the seam check moved into `scripts/checks/` | 29 edited, 24 new | `review/phase_8.diff` |
| 9, the rework | six steps: the fill reshaped; the gate split and the nightly entry; the draws' rule; no variable; the tile's evaluation; Phase 3's exit | 30 edited (two of them back to master's text), 2 new, 2 deleted | `review/phase_9.diff` |

*The port's account of the first run's files* (one row each in Phase 8's Progress entry): the plan is master's
(nothing of the first run's copy taken); the first run's report was taken and is rewritten here;
`scripts/check_mlx_seam.py` became the check `scripts/checks/mlx_seam.py` in the gate's list of
`scripts/simple_check.py`; `scripts/run_fast_gate.sh` keeps only the library's checker of handle lifetimes,
which now finds the library through the configure's record because master's `cmake/MLXF.cmake` no longer caches
`mlxf_DIR`; the two CMake files merged; the 24 Fortran files the first run edited merged (12 that master only
reformatted equal the formatter on the first run's text byte for byte; 12 where master also reordered
declarations equal the formatted first-run text plus exactly master's lines); two hunks by hand (`device_case`
in the matchbench, and the removal of `fill_tab_range`); the 22 new sources taken and formatted (white space
only). In Phase 9, `simple_eul_prob_block_driver.f90` and `simple_eul_prob_tile_driver.f90` were deleted
(decision 49), `simple_qsys_ctrl.f90` and its tester went back to master's text (decision 45), and
`block_kernel_row` left `simple_polarft_calc.f90` and `simple_polarft_tiles.f90` (decision 46).

## Decisions taken under delegation

This run's (recorded in the Progress entries named):
- Phase 8: the base measured from an export of HEAD while the port was written; the gate finds the library's
  checker through `CMakeFiles/Makefile.cmake`; the seam check silent when it holds and placed before
  `decl_layout`; the profile's final resolution read from the `FINAL FSC CHECK` line (the half maps' direct FSC,
  the quantity the first run's parser read from a file the finals' delivery removed; the corrected FSC beside it).
- Phase 9, step 1: the range's counters go into the cost record with `deliver`, and `kill(self)` releases (the
  port's `kill` takes no table); a second, non-overridable binding of the fill's release, `kill_fill`, which the
  routes' `kill` call (gfortran refuses a call on an abstract parent); the route's name logged by the pass where
  it gives the tile fill; the bench record's key `fill driver` is now `fill route`.
- Step 2: the GPU cases of the tile fill moved to the nightly suite with the matrix.
- Step 4: the sums kernel's form (a thread a block of four particles by four reference rows of one bin, each sum
  over the band in order with fused multiply-adds); the description table's size raised to twelve lines.
- Step 5: the tile's defined assignment refuses (the library's checker requires one for allocatable handle
  arrays, and a tile is never copied); the pass resets MLX's peak once the references are loaded and records the
  resident bytes then, so that a record's peak is the fills'.
The first run's decisions that still stand (its Phases 0, 7, 2 and 3; see its entries in the plan): the identity
files from an instrumented copy (`fill_identity_dump.patch`); the data stop read on the dense stages' row
counters; `nparts` as the count of parts sharing the device; no `TMPDIR` line; the logical `device_required`
beside the device until the load; a refused reload always stops; the library-call tally as an indicator; the CTest
entry `mlx` running the test program `gpu_route`; no graph fallback in the engine; the row minima by particle in
the session; tile capacity in multiples of 64 particles, at most 64 engine tiles; the complex inverse transform
(MLX's real one couples batch elements); the suite `mlx` runs every case before it fails.

## Deviations

- The plan's table gives the fill's `kill` "the counters to the profile, the release"; the counters moved to
  `deliver` (step 1, decision above). Section 2a's types, seams, stages and import directions are as locked.
- Step 4 found `info_machine` aborting on the first build (a twelfth description line in a table of eleven);
  fixed before any timing.
- Step 5's measurement code was built and run on the tree before the rework, so the "before" numbers come from
  the adopted code, not from an instrumented copy.
- `fills_identity.sh` needed `patch -l` on the reformatted tree (its first comparison at step 1; nothing was
  rerun to pass).
- The run's timed steps waited for a one-minute load of at most 2.0; the maintainer's own work loaded the
  machine at times (3.9 at the start), between the steps.
- findent was on the path (it was not at preparation): the formatter set the indentation of every line the port
  and the rework added; none was set by hand.

## Evidence against this run's base

| Check | Result | Where |
| --- | --- | --- |
| fast gate, Release with MLX, without, Debug (final) | 15 of 15, three times each on a quiet machine; no new warning | `keep/logs/quiet_gates_p9final.log` |
| fast gate's entry `unit_pftc_align2D3D` | 11.06 s, 10.78 s, 33.88 s at most (bounds 12, 12, 40 s; base 9.5 to 9.8 s) | same |
| key off, `suite=fills` identity files | 16 of 16 the base's (Phase 8, step 1, final) | `keep/logs/fills_identity_p9final.log` |
| key off, `simulated_workflow suite=6vxx` at one thread | 183 files the same; 85 records with zero library calls | `keep/identity/6vxx/cmp_base_p9final` |
| the team, `suite=fills` at 30 threads | 20 of 20 identical (step 1) | `keep/bench/p9s1_fills_stress/` |
| Phase 7's timing rule (bounds 2,158.73 thread-s, 250.99 s) | 1,950.46 and 2,049.88 thread-s; 222.80 and 235.63 s | `keep/real/fills.tsv` (`p9s1`) |
| stand-in's matrix (`lib_polar_matching`) | passes in the three trees (15.4, 11.3, 49.5 s) | `keep/bench/p9final_lib_*` |
| dense acceptance, suite `mlx`, variable unset | all twelve half-cases pass (rows 1.6e-7; draws at the control's rate; kinds, repeat, tiles) | `keep/bench/p9final_mlx/` |
| memory rule | suite 0.235 to 0.254 GB; real data 0.124 to 0.207 GB; tile 1.07 GB | same; `keep/p9_runs/` |
| the product's bar | largest ratio 0.73 (bar 2.0); four interleaved runs | `keep/logs/chain_p9_bar.log` |
| `solve3D mlx=yes`, bgal seed 1, 3 parts of 10 | exit 0, 291.8 s, FSC 0.143 4.03 Å, FSC 0.5 4.95 Å | `keep/real/p9final/bgal_s1_mlxyes` |
| CPU kernels' submodules | `git diff` empty | |
| no variable for MLX | `rg` finds only master's `SIMPLE_SEED` and test-dispatcher lines | Phase 9's exit entry |

Timings and their spreads. The timing rule's two base runs of seed 1 differ by 48.4 thread-seconds and 7.75 s;
the reshaped fill's two runs by 99.4 and 12.8 (both inside). The bar's four runs: each arm's two runs agree to
within 0.01 µs a pair in every case. The gate's entry: three gates a tree within 0.18 s of each other.

## The two before-profiles

Both: `solve3D` on the CPU route, 3 parts of 10 threads, seeds 1 to 10, one run at a time. This run's at
`9c8ca9ba6` (reference, ruling R9); the first run's at `b7533c070` (control). FSC 0.143 and 0.5 in Å, wall in s.

| Set, seed | FSC 0.143, this / first | FSC 0.5, this / first | Wall, this / first |
| --- | --- | --- | --- |
| bgal 1 | 4.03 / 4.03 | 5.10 / 6.40 | 332 / 310 |
| bgal 2 | 4.03 / 3.98 | 4.73 / 4.73 | 294 / 275 |
| bgal 3 | 4.03 / 4.03 | 5.02 / 5.02 | 301 / 307 |
| bgal 4 | 4.03 / 4.03 | 4.95 / 4.95 | 285 / 283 |
| bgal 5 | 4.03 / 4.03 | 4.73 / 4.73 | 291 / 287 |
| bgal 6 | 4.47 / 4.47 | 7.77 / 7.77 | 329 / 341 |
| bgal 7 | 4.03 / 4.03 | 5.10 / 5.10 | 279 / 283 |
| bgal 8 | 4.03 / 4.03 | 6.40 / 5.02 | 300 / 268 |
| bgal 9 | 4.03 / 4.03 | 5.02 / 5.02 | 277 / 281 |
| bgal 10 | 4.03 / 4.03 | 5.10 / 6.40 | 274 / 295 |
| strep 1 | 3.12 / 3.12 | 3.61 / 3.61 | 476 / 470 |
| strep 2 | 3.12 / 3.12 | 3.61 / 3.61 | 446 / 445 |
| strep 3 | 3.12 / 3.12 | 3.61 / 3.61 | 437 / 455 |
| strep 4 | 3.12 / 3.12 | 3.61 / 3.61 | 455 / 419 |
| strep 5 | 3.12 / 3.12 | 3.61 / 3.61 | 479 / 489 |
| strep 6 | 3.12 / 3.12 | 3.61 / 3.52 | 513 / 504 |
| strep 7 | 3.12 / 3.12 | 3.52 / 3.61 | 440 / 446 |
| strep 8 | 3.05 / 3.12 | 3.61 / 3.52 | 442 / 443 |
| strep 9 | 3.52 / 3.52 | 3.92 / 3.92 | 486 / 472 |
| strep 10 | 3.12 / 3.12 | 3.52 / 3.61 | 503 / 489 |

Medians of FSC 0.143: bgal 4.03 in both, strep 3.12 in both; ranges bgal 4.03 to 4.47 here, 3.98 to 4.47 there;
strep 3.05 to 3.52 here, 3.12 to 3.52 there. Seed 1's repeat here: 4.03 Å again, FSC 0.5 5.02 Å, 103 against
108 iterations. Against the frozen model's ten runs a set (`603c44490`, one process of 16 threads on dell2) both
profiles share the medians and the poor seeds and differ by at most 0.63 Å in a set's worst run.

## The architecture as built against section 2a

- *Who imports whom*: as listed. The pass imports the route, budget, traffic, factory and `eul_prob_fill_tiles`;
  the routes import the fill and the table (the tiles' route also the port's tile); the fill imports the table
  and the calculator; the calculator the port; the port kinds only; the device the port, the general GPU classes
  and mlx-fortran; the general classes mlx-fortran in their glue only. The seam check holds it with sixteen
  plants.
- *The two seams*: the table's `class(eul_prob_fill_base), allocatable :: fill` (blocks or tiles) and the
  calculator's `class(pftc_device), allocatable :: device` (MLX or the stand-in). One construction site: the pass
  (`prep_pftc_device` for the device, `begin_pipeline` for the fill, both on the one route). No `if` chooses a
  route in the table, the fill, a stage or a scoring routine.
- *The port*: `pftc_device` and `pftc_tile` in host terms, as locked; submit and collect two steps.
- *The fill*: `eul_prob_fill_base` (the only type without data) in the table's module; `eul_prob_fill`, abstract,
  with the range's data and the stages `seed`, `score`, `pool`, `screen`, `keep`, `refine`, `refine_seeded`,
  `diagnose`; `eul_prob_fill_blocks` and `eul_prob_fill_tiles` with `run` and their own state. `fill_tab_range`
  moves the fill out of the table for the call and back, so the table and its fill are never two arguments of
  one call. No contained procedure in either route; no local `type(T), allocatable` in a parallel region.
- *Where the code bent it*: the counters went to `deliver` (above); `kill_fill`, a second binding of the fill's
  release; the session's `submit_tile`, `collect_tile` and `on_map_path` (from the first run); the tile's refusing
  assignment; the traffic's `reset_peak` and the budget's `resident_bytes`, added for the memory rule.
- *Not built*: the screen through the port (Phase 4).

## For mlx-fortran

- MLX's matrix product on the M5 is reduced-precision unless `MLX_ENABLE_TF32=0` is set before MLX starts, and
  there is no setter. SIMPLE no longer needs one (its engine sums on its own), so decision 45's request B was not
  made; a library call for full-precision products is still worth having for other consumers.
- `mlx_irfft` couples batch elements (from the first run: a NaN in one reaches its neighbour).
- The checker of handle lifetimes refuses an allocatable array of handles without a defined assignment, also in a
  type that is never copied; a way to mark such a type (or a refusing-assignment idiom in its policy) would help.
- An exported library (no `.git`) names no commit to SIMPLE's configure or to `info_machine`.
- Two SIMPLE trees configured with MLX at once collide in the shared `.deps/mlx` (first run).

## What is left

For the maintainer: the read of this diff; the Linux gate of the build without MLX; the public entities of the
first run that only tests name (`gpu_budget`'s `share_bytes` and `cache_bytes`; `gpu_traffic`'s `bytes_sent`,
`bytes_fetched`, `startup_seconds`, `gpu_library_calls`: candidates by search); whether the tile's cap of 1 GiB
rises on a device with room (decision 48; the evaluation now uses a quarter of it); the comments of
`simple_polar_matching_bench.f90` that still name the fill's old place; the header of `scripts/run_fast_gate.sh`
lists the checks without the seam check (Phase 8 kept only the checker's lines there). For the third run: Phase 4
(the screen as rows on the device), Phase 5 (the ten-seed verdict against this run's before-profile, the policy
page, the docs).

## Proposed skill lines (not applied)

- `simple-main-strategies-probabilistic`, where to start: the dense fill is `simple_eul_prob_fill.f90` (the
  range's data and the stages), run by its extensions `simple_eul_prob_fill_blocks.f90` (CPU) and
  `simple_eul_prob_fill_tiles.f90` (the device); the table holds the fill (`set_fill`) and `fill_tab_range` moves it
  out for the call. Tests: `suite=fill_tiles` (fast), `test=lib_polar_matching` (the matrix).
- `simple-main-pftc`: the calculator's device is adopted before `memoize_refs` and released in `kill`; a tile of
  stale references stops; device code lives only in `src/main/pftc/mlx/` and imports no matrix product of the
  library (`scripts/simple_check.py mlx_seam`).
- `simple-modern-fortran`, OpenMP: a parallel loop of a fill reaches its data through the dummy `self`; a local
  `type(T), allocatable` is never named in a construct (decision 50, `omp_allocatable`).

## `git status --porcelain`

    M doc/implementation_notes/planned/mlx_backend_polar_matching.md
    M doc/policies/test_environment_policy.md
    M production/CMakeLists.txt
    M scripts/run_fast_gate.sh
    M scripts/simple_check.py
    M src/CMakeLists.txt
    M src/main/commanders/test/simple_commanders_test_class.f90
    M src/main/commanders/test/simple_commanders_test_highlevel_matchbench.f90
    M src/main/commanders/test/simple_polar_matching_bench.f90
    M src/main/exec/simple_test_exec_class.f90
    M src/main/mlx/simple_gpu_device.f90
    M src/main/mlx/simple_gpu_device_mlx.f90
    M src/main/params/simple_parameters.f90
    M src/main/params/simple_parameters_parse.f90
    M src/main/params/simple_parameters_phases.f90
    M src/main/pftc/simple_polarft_calc.f90
    M src/main/pftc/simple_polarft_core.f90
    M src/main/pftc/simple_polarft_memo.f90
    M src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90
    M src/main/strategies/search/probabilistic/simple_eul_prob_tab_tester.f90
    M src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90
    M src/main/strategies/search/simple_matcher_ptcl_batch.f90
    M src/main/strategies/search/simple_strategy3D_matcher.f90
    M src/main/ui/simple/simple_ui_refine3D.f90
    M src/main/ui/simple/simple_ui_solve3D.f90
    M src/main/ui/simple_test/simple_test_ui_class.f90
    M src/main/ui/simple_test/simple_test_ui_highlevel.f90
    M src/main/ui/simple_ui_params_common.f90
    ?? doc/implementation_notes/planned/mlx_backend_polar_matching_report.md
    ?? scripts/checks/mlx_seam.py
    ?? src/main/commanders/test/simple_test_pftc_host_device_fixture.f90
    ?? src/main/mlx/simple_compute_route.f90
    ?? src/main/mlx/simple_compute_route_tester.f90
    ?? src/main/mlx/simple_gpu_budget.f90
    ?? src/main/mlx/simple_gpu_budget_mlx.f90
    ?? src/main/mlx/simple_gpu_traffic.f90
    ?? src/main/mlx/simple_gpu_traffic_mlx.f90
    ?? src/main/mlx/simple_gpu_traffic_tester.f90
    ?? src/main/pftc/mlx/
    ?? src/main/pftc/simple_pftc_device.f90
    ?? src/main/pftc/simple_pftc_device_factory.f90
    ?? src/main/pftc/simple_polarft_mlx_tester.f90
    ?? src/main/pftc/simple_polarft_tiles.f90
    ?? src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90
    ?? src/main/strategies/search/probabilistic/simple_eul_prob_fill_blocks.f90
    ?? src/main/strategies/search/probabilistic/simple_eul_prob_fill_tester.f90
    ?? src/main/strategies/search/probabilistic/simple_eul_prob_fill_tiles.f90
    ?? src/main/strategies/search/probabilistic/simple_eul_prob_tab_fill.f90

## A commit message, for after the read and the Linux gate

    GPU route for the dense probability table through mlx-fortran (mlx=no|yes|auto)

    The dense fill of refine=prob is one object, eul_prob_fill, with its data and stages;
    its two routes are its extensions: blocks on the host's threads (the CPU route, the
    default) and tiles whose dense rows the polar calculator's device scores. The
    calculator holds its device behind a port (pftc_device, pftc_tile), made by one factory;
    the MLX device lives in src/main/pftc/mlx and sums with its own kernels, so SIMPLE sets
    no environment variable; a host stand-in runs the tile route in every build. The route,
    budget and traffic classes are in src/main/mlx; the seam check is in the fast gate; the
    stand-in's matrix is the nightly entry lib_polar_matching. With mlx=no every result is
    byte-identical to the CPU route's.
