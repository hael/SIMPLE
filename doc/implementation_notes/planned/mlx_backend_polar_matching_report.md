# MLX backend for polar matching: report of the third run (Phases 10, 4 and 5)

Names, 2026-12-10 (Hans: "joint_inpl_screen would be a more informative name", "candidate_pool would be better
than just "pool" which is a term also used in the stream"): the code and the living documents now say *joint
in-plane screen* for what this report calls the screen or the shift screen, and *candidate pool*, *candidates* and
*candidate pairs* for its pool, its pooled references and its pooled pairs. This report keeps the words of its day.

| In this report | In the code now |
| --- | --- |
| `submit_screen`, `collect_screen`, `submit_tile_screen`, `collect_tile_screen` | `submit_joint_inpl_screen`, `collect_joint_inpl_screen`, `submit_tile_joint_inpl_screen`, `collect_tile_joint_inpl_screen` |
| `shiftrows_screen`, `SHIFTMAP_SCREEN`, `PFTC_SCREEN_CUT`, `SCREEN_QUANTILE`, `kscreen` | `shiftrows_joint_inpl_screen`, `SHIFTMAP_JOINT_INPL_SCREEN`, `PFTC_JOINT_INPL_SCREEN_CUT`, `JOINT_INPL_SCREEN_QUANTILE`, `k_joint_inpl_screen` |
| `simple_pftc_screen_mlx.f90`, `pftc_screen_mlx`, kernels `simple_pftc_screen_sums` and `_reduce` | `simple_pftc_joint_inpl_screen_mlx.f90`, `pftc_joint_inpl_screen_mlx`, `simple_pftc_joint_inpl_screen_sums` and `_reduce` |
| `TILE_SCREEN_SUBMITTED`, `TILE_SCREEN_COLLECTED`, `GPU_FETCHED_SCREEN` | `TILE_JOINT_INPL_SCREEN_SUBMITTED`, `TILE_JOINT_INPL_SCREEN_COLLECTED`, `GPU_FETCHED_JOINT_INPL_SCREEN` |
| `eul_prob_pooled`, `screen_pool_size`, `npool`, `pool` | `eul_prob_candidates`, `candidate_pool_size`, `ncandidates`, `candidate_pool` |
| suite `polar device screen`, `polar_mlx_screen_check.tsv`, map name `screen` in the bench's tables | suite `polar device joint inpl screen`, `polar_mlx_joint_inpl_screen_check.tsv`, map name `joint_inpl_screen` |
| BENCH keys `fill screen submits (s)`, `GPU bytes fetched, screen results`, `GPU bytes sent, pooled pairs` | `fill joint screen submits (s)`, `GPU bytes fetched, joint screen results`, `GPU bytes sent, candidate pairs` |

Nothing here is ready to commit before the maintainer's read and before a build without MLX (`-DUSE_MLX=OFF`) has
passed the fast gate on x86 Linux, which this run cannot do on the Mac and the maintainer's session does on dell
(decision 56; ruling R5; open). What was learned first, the wall account's answer: on beta-galactosidase (bgal) the
GPU route takes about 17 to 19 s off the 140 s of a run's dense iterations, whether only the dense rows or the rows
and the screen are on the GPU. The 54 to 56 s the fill's parallel region loses on the GPU route is a sum over three
parts that run at the same time, so at most a third of it can leave the wall: the slowest part's fill loses 22 s, and
the GPU's start-up, paid by every part in every dense iteration, gives 4 s of it back. That gain is smaller than the
spread of a whole run's wall (258 to 322 s over bgal's ten CPU seeds), which is why one pair of runs showed nothing.
With the screen on the GPU as well, the fill's host thread-seconds fall a further 300 a bgal run but the wall does not
move (the team waits for the one thread that drives the GPU); on streptavidin (strep), where the dense iterations
screen on about ten times as many disk maps, the median run is 10 % shorter than with the rows alone (400 against 445 s). Both ten-seed
real-data verdicts pass, with the rows alone and with the screen too.

The run `mlx_backend_c` (2026-12-09 and 10, the Apple M5 Ultra) started from SIMPLE's master at `8a9cb7f03` (the plan's
update as its one launch difference) with mlx-fortran `c7f3058` (its checkout clean), MLX 0.32.4 and mlx-c 0.8.0 from
Homebrew, gfortran 16.2. Phase 10 measured the base and the GPU route as it stood; Phase 4 put the screen on the
device as decision 55 amends it; Phase 5 wrote the policy page, the docs and this report. Every exit was met.
Everything is in the working tree; nothing is committed.

Plan: `mlx_backend_polar_matching.md` (its Progress has each phase's full entry). Diffs:
`~/agent_runs/mlx_backend_c/review/phase_10.diff`, `phase_4.diff` and `phase_5.diff`. Evidence:
`~/agent_runs/mlx_backend_c/scratch/keep/` (`keep/` below). The second run's directory,
`~/agent_runs/mlx_backend_b/`, is `B/`.

Terms. The *dense table* is the probability table of `refine=prob`; its *fill* scores every particle against every
reference (the *rows*), pools each particle's likely references, *screens* each pooled pair as rows of the particle's
copies shifted over the shift map's lattice (the pair's mode and the width of its shift), and refines the best few by
searches in the map's cells. The *block fill* is the CPU route, the *tile fill* the device's; the *stand-in* is a
device on the host that answers with the CPU kernels. *Key off* is `mlx=no`, the default. A *part* is one of the
worker processes of a distributed iteration (here 3 parts of 10 threads unless said).

## What changed, by phase

| Phase | What | Files | Diff |
| --- | --- | --- | --- |
| 10, the base and the GPU route as it stands | measurement only: the three base trees and their gates, the identity files, the dense acceptance read again, the before-profile (21 runs), the GPU route's ten-seed verdict (20 runs), the wall account (4 runs), the layouts (4 runs) | the plan's Progress | `review/phase_10.diff` |
| 4, the screen as rows on the device | the port's screen calls, the calculator's tile calls, the device's screen engine, the fill's slot split and the tile route's screen on the device, the stand-in's screen, tests in `lib_polar_matching`, `gpu_route` and suite `mlx` (none in the fast gate); the host's 40-nat cut shared with the device | 19 edited, 1 new (`src/main/pftc/mlx/simple_pftc_screen_mlx.f90`), the plan | `review/phase_4.diff` |
| 5, the record | the policy page and its index row, the test policy, the installation page, the implementation notes' index row, this report, the plan's Progress | 5 edited, 1 new (`doc/policies/mlx_backend_policy.md`), this report rewritten | `review/phase_5.diff` |

## Decisions taken under delegation

Recorded in the Progress entries named.
- Phase 10: the base measured from an export of HEAD; a process observer for the account (`keep/tools/proc_watch.py`),
  corrected after the first run missed the detached parts, its first run not repeated since nothing the account
  uses depends on it; the 3-of-10 timings taken from the account's runs.
- Phase 4:
  1. *The copies are the host's, uploaded*: the calculator gathers each particle's copies with the host's own
     `shiftrows_copies` on the team; the device sums, transforms and reduces. The copies are the definition bit for
     bit; the toy's float32 phases and FFT round trip are not.
  2. *The device's width*: moments about the physical peak's copy, one cut below the final peak (decision 18's
     permitted differences).
  3. *A particle's record sized for every reference*, allocated before the tile loop.
  4. *The GPU fill's test judges an assignment's shift width by section 6's width bound* (1e-3 px); distance and
     shift keep 2e-6.
  5. *The fast gate gains no screen case*; the GPU screen's tests are a suite `polar device screen` that only
     `test=gpu_route` runs (registered in the test program's table and the test UI's suite list).
  6. *The non-finite case is tested at the port*: a process forked after the parent used Metal hangs on the GPU.
  7. *The load counts the screen at its least size* (one pair of one copy), as decision 55 says.
  8. *The screen's chunk counts the transform's own buffers* (40 bytes a rotation and copy), after the first final
     tree failed the memory rule (below).
  9. *Decision 4's count as disk counts per iteration*, not identities, which no run keeps.
- Phase 5: the policy page describes the code as it is and points at the plan and this report for the history; the
  installation page gains one section on the optional build and the key.

## Deviations

- Phase 4's reading list went to the journal before the first edit and into Progress with the phase's entry, not
  before the first edit.
- The first real-data set on Phase 4's final tree was stopped at its third run when bgal seed 2 broke the memory rule
  (1.281 GB of the 1.074 GB tile: MLX's FFT holds buffers of its own for a length that is no power of two, 240
  rotations on bgal). The runs are kept, unjudged (`keep/real/p4final_a`); the count was corrected, the exit's builds,
  identity checks and gates were run again, a diagnostic run checked the rule (0.738 GB), and the whole set was run
  once on the corrected tree, where the verdict was read once.
- Phase 4 also stopped and restarted its exit once to move the 40-nat cut into `simple_defs_pftc.f90` before the real
  data (the plan's note); nothing had been judged.
- Decision 4's count compares per-iteration counts; where two runs' stages differ in length the iterations misalign
  and the count says nothing (bgal seeds 4, 7, 9; strep 2, 6).
- The formatter realigned the two imports beside the new import in `simple_polarft_shiftrows.f90` (whitespace).

## Evidence against Phase 10's base

| Check | Result | Where |
| --- | --- | --- |
| key off, `suite=fills` identity files | 16 of 16 Phase 10's byte for byte (after steps 3, the review's fixes and the final tree); Phase 10's are the second run's base files too | `keep/logs/fills_identity_p4final.log` |
| key off, `simulated_workflow suite=6vxx` at one thread | 183 files the same, none differing; 85 part records with zero library calls | `keep/identity/6vxx/cmp_base_p4final` |
| key off, the timing rule (bounds 2,270.39 thread-s, 261.10 s, Phase 10) | 1,985.89 and 2,063.48 thread-s; 227.57 and 237.14 s; all 630 part records zero library calls | `keep/real/p4final/bgal_s1_koff*` |
| the team, `suite=fills` at 30 threads | no configuration differs | `keep/bench/p4_fills_t30` |
| the stand-in's matrix (`lib_polar_matching`) | 78 assertions with MLX (29.8 s; 101.3 s Debug), 60 without (26.4 s); the rows and the screen through the port bit for bit | `keep/bench/p4final_lib_*` |
| stress at 30 threads | the fill's gate case and `lib_polar_matching` ten times each, the same results | `keep/logs/chain_p4_stress.log` |
| dense acceptance (suite `mlx`, 12 half-cases) | rows within 1.59e-7 to 1.60e-7 (bound 2e-6); changed draws 33 to 414 against the control's 36 to 414; kinds, repeat, tiles: pass | `keep/bench/p10_mlx`, `p4final_mlx` |
| screen acceptance (suite `mlx`) | losses within 1.68e-7 to 1.72e-7 (bound 2e-6); widths 7.5e-5 to 3.3e-4 px (bound 1e-3); 0 to 2 modes changed of about 14,000 pairs; refined outcomes worse and better 0 and 0; repeat, tiles: pass; the device 40 to 51 µs a pair against the host's 29 to 30 | `keep/bench/p4final_mlx/polar_mlx_screen_check.tsv` |
| `gpu_route` | 156 assertions under both keys with MLX (134 at the base), 89 and its written failure without | `keep/bench/p4final_gpu_route_*` |
| memory rule (MLX's peak less the resident references within the 1.074 GB tile) | suite 0.235 to 0.254 GB (rows) and within (screen); real data 0.737 to 0.911 GB in all 24 GPU runs of the final tree | the runs' `gpu_summary.txt` |
| the verdicts (section 6, the ten seeds a set) | pass on both sets, rows alone (Phase 10) and rows with the screen (Phase 4); table below | `keep/notes_p10_tables.md`, `notes_p4_tables.md` |
| decision 4's count | where the iterations align, 91 to 226 particle-iterations of about 55,000 differ on bgal and 217 to 716 of about 155,000 on strep; the null (two CPU runs of seed 1) 45; the rows alone against the CPU 186 | `keep/tools/dec4_count.py` |
| CPU kernels' submodules | `simple_polarft_block.f90`, `_corr.f90`: no change; `_shiftrows.f90`: the cut's import only | |
| the fast gate's entry `unit_pftc_align2D3D`, quiet | base 11.29 and 11.29 s (Release), 11.10 and 11.02 s (without MLX), 34.29 s (Debug); Phase 4's final tree 11.51 and 11.79, 11.23 and 11.71, 34.71 s (bounds 12, 12, 40 s); Phase 5's run on the three final trees 15 of 15 each, 11.74, 11.24 and 34.63 s | `keep/logs/quiet_gates_p10.log`, `quiet_gates_p4final.log`, `gates_p5.log` |

The verdicts, final FSC 0.143 resolution (Å) of `solve3D mlx=yes`, seeds 1 to 10, against Phase 10's CPU
before-profile (bgal 3.93 to 4.53, widened by one shell 3.89 to 4.60; strep 3.12 to 3.61, widened 3.05 to 3.71):

| Set | The rows on the GPU (Phase 10) | The rows and the screen (Phase 4) | Medians |
| --- | --- | --- | --- |
| bgal | 4.03, 4.03, 4.03, 4.03, 4.03, 4.41, 4.03, 4.03, 4.03, 4.03 | 4.03, 4.03, 4.03, 4.03, 4.03, 4.47, 4.03, 4.03, 4.03, 3.98 | 4.03, 4.03 |
| strep | 3.12, 3.05, 3.12, 3.12, 3.12, 3.52, 3.12, 3.12, 3.52, 3.12 | 3.05, 3.12, 3.12, 3.12, 3.12, 3.52, 3.12, 3.12, 3.52, 3.12 | 3.12, 3.12 |

Timings (bgal seed 1, wall s; one run each unless said; a whole run's wall spreads by about 20 % over seeds and up to
12 % at one seed, so these are not a ranking):

| Layout | CPU | GPU, rows | GPU, rows and screen |
| --- | --- | --- | --- |
| 1 part of 10 threads | 454.6 | 382.9 | 419.4 |
| 3 parts of 10 (two runs each) | 322.3, 336.9 (Phase 10); 339.7, 312.3 (Phase 4) | 279.1, 300.5 | 312.3, 304.8 |
| 6 parts of 5 | 328.9 | 300.2 | 297.8 |

The wall account (dense iterations, 3 parts of 10, means of two runs a route, seconds): CPU 139.8, rows on the GPU
121.1 (-18.7); in Phase 4 CPU 140.3, rows and screen 123.3 (-17.0). The fill's thread-seconds summed over the parts:
1,679 to 1,124 and 1,171 (rows), 1,698 to 863 (rows and screen). Strep's dense fill region a run: Phase 10's GPU
route 639 to 764 s, with the screen 513 to 627 s. A part's GPU start-up 0.1 s an iteration (2 to 8 % of its dense
time). Bytes a part and dense iteration: reference terms 0.41 GB, particle terms 32 MB (rows) and 0.62 GB (with the
host's copies), fetched 10 MB. A part's resident set at 3 parts: 3.9 GB, 7.3 GB with the screen.

## The two before-profiles

Both: `solve3D` on the CPU route, 3 parts of 10 threads, seeds 1 to 10, one run at a time. This run's at `8a9cb7f03`
(reference, ruling R9); the second run's at `9c8ca9ba6` (control). FSC 0.143 in Å, wall in s.

| Seed | bgal FSC, this / second | bgal wall | strep FSC | strep wall |
| --- | --- | --- | --- | --- |
| 1 | 4.03 / 4.03 | 322 / 332 | 3.12 / 3.12 | 480 / 476 |
| 2 | 4.03 / 4.03 | 279 / 294 | 3.12 / 3.12 | 433 / 446 |
| 3 | 4.03 / 4.03 | 313 / 301 | 3.12 / 3.12 | 462 / 437 |
| 4 | 4.03 / 4.03 | 284 / 285 | 3.12 / 3.12 | 448 / 455 |
| 5 | 4.03 / 4.03 | 290 / 291 | 3.61 / 3.12 | 453 / 479 |
| 6 | 4.53 / 4.47 | 318 / 329 | 3.12 / 3.12 | 558 / 513 |
| 7 | 4.03 / 4.03 | 258 / 279 | 3.12 / 3.12 | 435 / 440 |
| 8 | 3.93 / 4.03 | 281 / 300 | 3.12 / 3.05 | 449 / 442 |
| 9 | 4.03 / 4.03 | 281 / 277 | 3.52 / 3.52 | 468 / 486 |
| 10 | 4.03 / 4.03 | 278 / 274 | 3.12 / 3.12 | 506 / 504 |

Medians the same (bgal 4.03, strep 3.12 Å); four seeds differ (bgal 6 and 8, strep 5 and 8). Seed 1's repeat: 4.03 Å
after 100 iterations against 108: the CPU route still does not repeat a seed in this layout.

## The architecture as built against section 2a

- *Who imports whom, the two seams, the one construction site*: as locked and as the second run built them; Phase 4
  added no import across the seam (the screen's engine is imported by the device and its tile only;
  `scripts/simple_check.py mlx_seam` passes). No `if` chooses a route in the table, the fill, a stage or a scoring
  routine.
- *The port*: `pftc_tile` gained `submit_screen` and `collect_screen` and their two steps. Their arguments are in host
  terms; besides the pooled pairs and the particles' parameters they carry the host's copies and each map's geometry,
  including each copy's shift in the reference's frame at every rotation, so that the device and the stand-in both
  return exactly what the host's screen returns (decision 1 above).
- *The calculator*: `submit_tile_screen` and `collect_tile_screen` in `simple_polarft_tiles.f90`, with the ownership
  check and the references' stamp (decision 55's fourth item); a returned rotation of 0 becomes the host's stop.
- *The device*: `pftc_screen_mlx` in a module of its name, made, proven at the load and counted in the load's check
  with the rows' engine (decision 55's second and third items); no reference tile is evaluated or fetched for the
  screen (each pair reads its reference in place: the fifth item); a pair without a finite loss comes back invalid
  (the sixth).
- *The fill*: the slot split into a thread's work (`eul_prob_slot`) and a particle's record (`eul_prob_pooled`), what
  section 2a calls a slot a particle of the tile for what crosses a device call and a slot a thread for the rest. The
  tile route's order is decision 55's first item: seeds, rows, pools, screen, keep and refine.
- *Where the code bent it*: the fill gained `submit_screen`, `collect_screen` and `new_pooled` beside the second run's
  `submit_tile` and `collect_tile`; the stages `pool`, `screen`, `keep` and `refine` take the record as an argument;
  three lines moved between stages (the resets of the screen's losses and the width budget from `pool` to `keep`, the
  pool's order released in `pool`, the search object chosen in `refine`); the 40-nat cut is a constant of the
  calculator's (`PFTC_SCREEN_CUT`).

## For mlx-fortran

- The ledger of transferred files: this run transferred none. `simple_pftc_screen_mlx.f90` was written from
  SIMPLE's host screen (`simple_polarft_shiftrows.f90`); the toy's `mlxf_toy_polarft_workspace_shiftrows.f90` at
  `c7f3058` was read for comparison only. The files the first two runs transferred keep the ledger of the second
  run's report.
- MLX's FFT holds work buffers of its own for a transform length that is no power of two; a consumer that budgets its
  device memory cannot ask for them (SIMPLE now allows 40 bytes a rotation and copy for the rows and their
  transform). A query, or a documented bound, would
  help.
- A process forked after its parent used Metal hangs at its first GPU call; worth a line in the library's guide.
- The toy's screen against SIMPLE's host rows (the list of seventeen differences is in Phase 4's Progress entry):
  copies by phase and FFT round trip in float32, the weights on the references' side, the loss normalised by MLX's
  transform, a float32 mode, ties by radius, rotation, direction (SIMPLE: radius, direction, rotation), one cut below
  the pair's peak, moments about the mode, widths for candidates only, no check of a pair without a finite loss, and
  the library's matrix product, which SIMPLE's device code may not use.
- Carried from the second run: no setter for full-precision matrix products (SIMPLE no longer needs one);
  `mlx_irfft` couples batch elements; the checker of handle lifetimes asks a never-copied type for a defined
  assignment; an exported library names no commit; two trees configured with MLX at once collide in `.deps/mlx`.

## What is left

For the maintainer:
- The read of the three diffs; the x86 Linux gate of the build without MLX (decision 56); then the commit.
- The work site's list (decision 26), SIMPLE's half, none of it run: the build with a CUDA MLX; the login node's stub
  directory (`MLXF_CUDA_STUB_DIR`); TF32 there; what `libmlx.so`'s BLAS calls bind to (`LD_DEBUG=bindings`); whether
  a build with MLX starts and runs its CPU route on a node without NVIDIA's driver; what an upload does when another
  process holds the card's memory. The Blackwell visit's steps cover it.
- The Blackwell visit (decision 57; the plan's section of that name). This run's code adds to its steps 4 and 6: the
  load now compiles and runs the screen's two kernels from their CUDA sources too (a refusal reads "the screen's
  kernels do not compile or run"), `test=gpu_route` holds 156 assertions with the suite `polar device screen`, and
  suite `mlx` writes `polar_mlx_screen_check.tsv` beside its rows' table; its step 5 now passes the screen through the
  port (78 assertions). None of its steps was run here; `mlx=auto` is not to be recommended on NVIDIA before its
  steps 1 to 5 pass.
- The host's copies of a whole tile are not counted by any budget (a part's resident set 7.3 GB at 3 parts, 11 GB at
  one); the load's least-size check cannot rule out a single pair too large for the tile; at one part of ten threads
  the screen on the device is slower than on the host (419 against 383 s). Each is an input to the read and to the next
  plan, not a stop.
- Whether the tile's cap of 1 GiB rises on a device with room (decision 48), and whether to keep the screen on the
  device for bgal-like sets, where it changes the wall by nothing measurable.

For Phase 6 (held): the searches in the cells are now nearly all of the fill's host thread-seconds (on bgal the refine
stage, with the screen's collect, holds about 840 of a run's 850 dense thread-seconds), and the team waits for the one
submitting thread during the device's calls; an overlap of the next tile's device work with the host's searches
(decision 37, not tried here by decision 55) is the step that can move the wall.

## Proposed skill lines (not applied)

- `simple-main-pftc`: a tile's steps are rows submitted, collected, then the screen submitted, collected
  (`submit_tile_screen`, `collect_tile_screen` gather the host's own copies); the screen's engine is
  `src/main/pftc/mlx/simple_pftc_screen_mlx.f90`; the screen's 40-nat cut is `PFTC_SCREEN_CUT`
  (`simple_defs_pftc`), shared by the host's rows and the device.
- `simple-main-strategies-probabilistic`: the fill's stages take a thread's work (`eul_prob_slot`) and a particle's
  record (`eul_prob_pooled`); the tile route keeps a record a particle of its largest tile and runs seeds, rows,
  pools, screen, keep and refine in that order. Tests: `test=gpu_route` (suite `polar device screen`) and
  `test=lib_polar_matching`.
- `simple-modern-fortran`, testers: a child process (`forked_process`) cannot use the GPU once its parent has; test
  a GPU refusal at the port, not in a child.

## `git status --porcelain`

     M doc/implementation_notes/README.md
     M doc/implementation_notes/planned/mlx_backend_polar_matching.md
     M doc/implementation_notes/planned/mlx_backend_polar_matching_report.md
     M doc/policies/README.md
     M doc/policies/test_environment_policy.md
     M docs/installation.md
     M src/defs/simple_defs_pftc.f90
     M src/main/commanders/test/simple_commanders_test_class.f90
     M src/main/commanders/test/simple_commanders_test_highlevel_matchbench.f90
     M src/main/commanders/test/simple_polar_matching_bench.f90
     M src/main/commanders/test/simple_test_pftc_host_device_fixture.f90
     M src/main/pftc/mlx/simple_pftc_device_mlx.f90
     M src/main/pftc/mlx/simple_pftc_refs_mlx.f90
     M src/main/pftc/mlx/simple_pftc_tile_mlx.f90
     M src/main/pftc/simple_pftc_device.f90
     M src/main/pftc/simple_polarft_calc.f90
     M src/main/pftc/simple_polarft_mlx_tester.f90
     M src/main/pftc/simple_polarft_shiftrows.f90
     M src/main/pftc/simple_polarft_tiles.f90
     M src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90
     M src/main/strategies/search/probabilistic/simple_eul_prob_fill_blocks.f90
     M src/main/strategies/search/probabilistic/simple_eul_prob_fill_tester.f90
     M src/main/strategies/search/probabilistic/simple_eul_prob_fill_tiles.f90
     M src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90
     M src/main/ui/simple_test/simple_test_ui_class.f90
    ?? doc/policies/mlx_backend_policy.md
    ?? src/main/pftc/mlx/simple_pftc_screen_mlx.f90

`git diff --stat` against the base (tracked files): 25 files changed, 2402 insertions(+), 544 deletions(-); the
code's share is Phase 4's (19 files), the rest documents. Untracked: the screen's engine (413 lines) and the policy
page (169 lines).

## A commit message, for after the read and the Linux gate

    The dense table's shift screen on the GPU through mlx-fortran (mlx=yes|auto)

    The tile fill's screen of each pooled pair (the rows of the particle's copies shifted
    over the shift map's lattice, reduced to the mode and the width) runs on the polar
    calculator's device: the port's tile gains submit_screen and collect_screen, the
    calculator gathers the host's own copies, and the MLX device sums, transforms and
    reduces them in kernels of its own (simple_pftc_screen_mlx), proven at the load and cut
    by the part's budget. The fill keeps a thread's work and a particle's record apart, so
    the tile route screens a whole tile on the device between its pools and its searches.
    The stand-in screens with the host's rows, so the tile route is byte for byte the block
    fill's in every build. With mlx=no every result is the CPU route's, byte for byte.
    Policy: doc/policies/mlx_backend_policy.md.
