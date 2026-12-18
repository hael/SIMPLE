# The MLX backend, first class: the polar calculator's dense fill and shift screen on the GPU through mlx-fortran

Status, 2026-12-10: the third run's work is on master (`5748397c7`). What follows it, the copies made on the
device, their shared half and the device beside the team's searches, is planned in
[`mlx_backend_tile_pipeline.md`](../completed/mlx_backend_tile_pipeline.md). Phase 6 here, held, is superseded by
[`gpu_particle_flow.md`](gpu_particle_flow.md) (2026-12-16).

Names, 2026-12-10 (Hans: "joint_inpl_screen would be a more informative name", "candidate_pool would be better
than just "pool" which is a term also used in the stream"): the code and the living documents now say *joint
in-plane screen* for what this note calls the screen or the shift screen, and *candidate pool*, *candidates* and
*candidate pairs* for its pool, its pooled references and its pooled pairs. This note keeps the words of its day.

| In this note | In the code now |
| --- | --- |
| `submit_screen`, `collect_screen`, `submit_tile_screen`, `collect_tile_screen` | `submit_joint_inpl_screen`, `collect_joint_inpl_screen`, `submit_tile_joint_inpl_screen`, `collect_tile_joint_inpl_screen` |
| `shiftrows_screen`, `SHIFTMAP_SCREEN`, `PFTC_SCREEN_CUT`, `SCREEN_QUANTILE`, `kscreen` | `shiftrows_joint_inpl_screen`, `SHIFTMAP_JOINT_INPL_SCREEN`, `PFTC_JOINT_INPL_SCREEN_CUT`, `JOINT_INPL_SCREEN_QUANTILE`, `k_joint_inpl_screen` |
| `simple_pftc_screen_mlx.f90`, `pftc_screen_mlx`, kernels `simple_pftc_screen_sums` and `_reduce` | `simple_pftc_joint_inpl_screen_mlx.f90`, `pftc_joint_inpl_screen_mlx`, `simple_pftc_joint_inpl_screen_sums` and `_reduce` |
| `TILE_SCREEN_SUBMITTED`, `TILE_SCREEN_COLLECTED`, `GPU_FETCHED_SCREEN` | `TILE_JOINT_INPL_SCREEN_SUBMITTED`, `TILE_JOINT_INPL_SCREEN_COLLECTED`, `GPU_FETCHED_JOINT_INPL_SCREEN` |
| `eul_prob_pooled`, `screen_pool_size`, `npool`, `pool` | `eul_prob_candidates`, `candidate_pool_size`, `ncandidates`, `candidate_pool` |
| suite `polar device screen`, `polar_mlx_screen_check.tsv`, map name `screen` in the bench's tables | suite `polar device joint inpl screen`, `polar_mlx_joint_inpl_screen_check.tsv`, map name `joint_inpl_screen` |
| BENCH keys `fill screen submits (s)`, `GPU bytes fetched, screen results`, `GPU bytes sent, pooled pairs` | `fill joint screen submits (s)`, `GPU bytes fetched, joint screen results`, `GPU bytes sent, candidate pairs` |

Status, 2026-12-08: the first unattended run (`mlx_backend_a`, on the M5, from SIMPLE `b7533c070` and
mlx-fortran `c7f3058`) did Phases 0, 7 and 2 and stopped in Phase 3 at a tolerance of section 6, with the phase's
code written. The maintainer read its diff the same day and ruled (decisions 44 to 50; Hans: "I rule as
recommended", and before it "accept the changed draw rule", "I do NOT want any spurious environment variables to
have to be set anywhere in the code", of the fast gate's growth "this is too much", and of the fill's drivers
"derived types with no data and a single type-bound procedure, which is not something we typically do in
SIMPLE"). Nothing of the run is committed: its code is in the run's tree (`~/agent_runs/mlx_backend_a/repo`), its
Progress entries are below. Master moved under it (17 commits, to `de354e3ec`: the whole library reformatted,
the checks of `scripts/` behind one entry point, the finals' delivery), so the first run is closed where it
stopped and the second starts from master's head (decision 51, ruled: "We should make the next development from
that starting point"): Phase 8 measures that base and ports
the first run's tree onto it, Phase 9 is the rework the read ruled and judges Phase 3's exit again, and the run
ends there for the read. Phases 4 and 5 are the third run; Phase 6 is held. Decision 53 (the nightly entry
`lib_polar_matching` for the stand-in's matrix) was ruled after the read ("Yes, new entry"); decision 52 is a
default taken at the read.
Status, 2026-12-09: the second run (`mlx_backend_b`, from SIMPLE `9c8ca9ba6` and mlx-fortran `c7f3058`) did
Phases 8 and 9 without a stop; Phase 3's exit passes. The maintainer had its diff read (Progress, "the read of the
second run") and had it applied to master's working tree with the read's five findings fixed (Hans: "Yes, apply
and fix"). Nothing is committed. Open: the Linux x86 gate of the build without MLX; then the third run, Phases 4
and 5.
Status, 2026-12-09, later: master (`8a9cb7f03`, pushed) holds the second run with the read's fixes, the
architecture rulings and the fixes of a code review of the whole change (Progress, items 1 to 8). The third run
is ruled (decisions 54 to 58; Hans: "I would go for your recommendation. I just want to get the GPU code in as
fast as possible without compromising safety, performance or architectural elegance and simplicity"): Phase 10
measures the base and the GPU route as it stands on real data, Phase 4 puts the screen on the device as decision
55 amends it, Phase 5 writes the record. The base is closed for it (Progress, "the base closed for the third
run": Debug with MLX, Release without, and the Linux gate without MLX). The Blackwell visit is the maintainer's,
from the section of that name, beside the run. Phase 6 stays held.
Earlier the same day the architecture was locked (section 2a, decisions 30 to 43) and every decision to 43 ruled
(Hans: "I rule as recommended"; of the architecture: "1. one port per class, agreed. 2. agreed. 3. ok . 4-6 all
good"). Phase 1 is done in part (Progress).
Drafted on the M5 Ultra
from the mlx-fortran session on the maintainer's word, as rank 4 of mlx-fortran's roadmap (`mlxf_roadmap.md`
there), and updated from it on 2026-12-07 (Hans: "Yes, update it") for what changed since: SIMPLE's CPU screen is
now rows of shifted particles and the CPU patch was dropped (`de5630b5b`), mlx-fortran's checked construction
exists, and the third Blackwell visit made memory per part a design input. This note is the only file that
session wrote in SIMPLE for it.
Base: none is pinned, in either repository (decision 30). The premises were last checked at SIMPLE `b7533c070`
and mlx-fortran `c7f3058` (2026-12-08); a run starts from the head of SIMPLE's `master` and of mlx-fortran's `main`
as they are when it starts, re-reads the premises there (Phase 0) and records both commits. This departs from
`AI_notes/guides/how2write_agent_plans.md`, section 2 ("Pin the base"), on the maintainer's ruling; what that rule
protects is kept by Phase 0's re-read and by the recorded commits. Supersedes: none. It
carries out the steps "Binding and memory", "Dense score in production" and "Shift screen" of
`next_release/apple_silicon_gpu_port.md` in the form the work since has taken (the binding is a library; the
screen is rows of shifted particles, not Fourier-Bessel sums on the device). That note's status and the status of
`mlx_fortran_division_of_work.md` are the maintainer's to change.
Depends on:
- the library fetched and built by a parent's build (`mlxf_fetched_build.md` there; validated: yes on the M5 by
  its `scripts/check_fetched.sh`, 2026-12-06, from an archive and from a source directory that moves and is
  refreshed at each build, decision 10; yes on Linux with a CUDA MLX on the Blackwell host, both ways, mlx-c found
  without `MLXC_ROOT` (mlx-fortran's third visit, 2026-12-07); no with SIMPLE as the parent);
- the toy's device forms of the dense rows, of the screen as rows and of the patch
  (`mlxf_joint_search_report.md` there; validated: yes on synthetic particles on the M5's GPU, and their replays
  bit for bit on CUDA on the Blackwell card (the third visit); no on real data; no in SIMPLE);
- [polar_shift_rows_and_patch.md](../completed/polar_shift_rows_and_patch.md) (run and committed as `de5630b5b`, 2026-12-07; validated: yes on bgal and the
  6vxx profile, the read on the M5 made): the rows are production's screen on the CPU route for both maps, and
  this plan's reference of the device's rows (decision 20); its patch was measured on the CPU and dropped;
- construction errors of the library as statuses (mlx-fortran's rank 2u, `mlxf_checked_construction_report.md`;
  validated: yes on the M5's GPU and on MLX's CPU device, not on NVIDIA): `mlx_from_checked` and the start recipe
  `gpu_usable`, which the second case of decision 22 under `mlx=auto` uses;
- real data on the M5 (`~/data/README.md`; the frozen inputs and ten CPU `solve3D` runs a set under
  `~/data2/agent_runs/nightly_triage/scratch/keep/real`; validated: yes at `603c44490`, not at this base);
- Homebrew's MLX 0.32.4 and mlx-c 0.8.0 on the M5 (decision 12; validated: yes, every number of mlx-fortran was
  measured on them); a CUDA build inside SIMPLE (validated: no).
Integration owner: the 3D matcher's pass (`refine3D_exec`) owns the route, the budget and the traffic and hands the
calculator its device and the table its fill; `polarft_calc` (`src/main/pftc`) owns the device from there on,
the dense table (`simple_eul_prob_tab.f90`) its fill; the build owns the library beside OpenBLAS
and gtk-fortran (`cmake/Dependencies.cmake`). The layering `pftc -> probabilistic table -> matcher` is unchanged
(section 2a).
Queue: `polar_shift_rows_and_patch.md`, which this plan's Phases 2 to 4 waited for, is committed (`de5630b5b`);
nothing in SIMPLE's queue holds them now. `polar_shift_laplace_width.md` owns what the width means and how `shsig`
is recorded; `lm_optimizer.md` owns the solver's choice. At most two runs are in flight in SIMPLE (division note,
decision 4). Phase 7 moves every line of `fill_tab_range`: no other run edits `simple_eul_prob_tab.f90` while
this one is out (section 7's sync rule). The run's machine is the M5 Ultra, the only one here with the GPU; it starts when mlx-fortran's batch
on that machine is committed.

## 1. Why

The dense probability table is the largest stage of probabilistic refinement, and most of it is not the dense
score. *Measured by SIMPLE, on another machine and an earlier commit* (one `solve3D` run, 37,502 particles, box
240, 10 parts of 8 threads, 156 iterations, as read into mlx-fortran's `mlxf_toy_fill_catchup.md`): the table
fill is 74 % of the workers' wall time; of the fill's thread-seconds the dense score takes 9.3 %, the shift maps
57.2 % and the searches in the maps' cells 33.5 %. mlx-fortran's toy copy of this path, on the M5 Ultra's GPU
with three processes of ten threads on synthetic particles (*derived* here: the toy's numbers say where to look
and are never a floor in SIMPLE), agrees on the order: the dense rows on the device alone made a pass 1.02 times
faster (25.2 to 24.8 s); the screen as rows of shifted particles on the device made it 1.78 times faster on the
window (to 13.9 s) and 2.70 times on the disk; the searches as patches made the window's pass 1.52 times faster
again (to 9.2 s) and the disk's 1.10 times. The maintainer ruled the order from those numbers: the screen first,
the patch after the screen's read on real data (decision 3). This plan puts the library into SIMPLE's build,
gives the calculator a device state, runs the dense rows and the screen of the map path on the GPU behind a key
that is off by default, and brings the first real-data comparison of the two routes to the maintainer's read.

Since those numbers, the CPU route itself screens by rows (`de5630b5b`, [polar_shift_rows_and_patch_report.md](../completed/polar_shift_rows_and_patch_report.md)):
on bgal a screened pair's thread-time fell from 94 to 102 µs to 32.7 µs, the dense fill takes 21 to 27 % fewer
thread-seconds a particle and iteration, and of its thread-seconds the screen is now 14 % and the searches in the
cells 47 % (32 % and 39 % before). The toy's gains above were against the maps on the host, so they overstate what
the device's screen gains against today's CPU route; that gain is unmeasured, and Phase 4 measures it (not a gate,
decision 7). The device's screen is now the CPU route's own rows on the GPU, float32-close to them, not another
screen (decision 20). The CPU patch was measured and dropped (0.14 and 0.10 of the L-BFGS-B search's speed: on the
CPU a node costs a scan of the full band); the toy's device patch rests on the GPU's parallel scans, and with the
searches now the largest share of the CPU fill it is the stage that remains, held behind the screen's read
(decision 3, Phase 6).

What the toy does not tell, and this plan measures in SIMPLE: real particles; a part's start-up on the GPU (a
part is a new process each iteration, section "What the code check found"); several states in the screen's
pool; the row minima (`dmins`) on the device; layouts of 3 parts of 10 threads and 6 of 5 sharing one GPU inside
`solve3D`; the bytes that cross between SIMPLE and the library per part per iteration (decision 1); the device
memory a part holds and the tiles its budget allows (decision 29).

## What the code check found (at `3a4dbfd95`; the lines re-read at `5bc720ee1` with the guard)

- `rg -i 'use_mlx|l_mlx|mlxf'` finds nothing under `src/`, `cmake/`, `production/` or `scripts/`.
- There is no table program. The fill runs inside `refine3D_exec`: `pipeline_batch` calls `fill_tab_range`
  (`simple_strategy3D_matcher.f90:669`) in the batch loop (`:272-278`) for `refine=prob|prob_neigh`. The map path
  is the default with shifts on (`l_centring`, `simple_parameters_phases.f90:1183`; `shift_sigma` defaults to 10).
- A distributed part is `simple_private_exec prg=refine3D`, started anew for each part of each iteration
  (`simple_qsys_env.f90:224`); persistent workers run the generated script with `bash`
  (`production/simple_persistent_worker.f90:411`). No process outlives an iteration, so a device state lives
  one iteration at most and every part pays MLX's start-up, the kernels' compilation and the reference tiles
  each iteration.
- The calculator is made in `read_reprojection_model` (`simple_matcher_refvol_utils.f90:163-165`) and its
  references are read from the files the master projected; `memoize_refs` runs once a `refine3D_exec`
  (`simple_strategy3D_matcher.f90:212`) and opens its own parallel region; the particles' terms are memoized a
  batch (`memoize_ptcls`), and a batch holds at most `nthr * BATCHTHRSZ` particles (50 a thread), so the batches'
  boundaries depend on the team.
- `score_block_posterior` (`simple_polarft_block.f90:73`): the Euclidean objective only, 1 to `PFTC_BLOCK_NB`
  (16) particles of one half, no parallel region of its own, keyed variates, the optional row minima `dmins`.
  The fill calls it from inside `!$omp parallel do` over blocks (`simple_eul_prob_tab.f90:385`); the blocks are
  cut by the team (`cut_blocks`, `:451-473`).
- `finish_particle_map` (`simple_eul_prob_tab.f90:611-721`; at `3a4dbfd95` one `gen_shiftmap` and
  `shiftmap_mode` a pooled reference): the pool (`screen_pool_size`, split over the states); the particle's copies
  at every shift of the map's grid (`shiftrows_copies`, `:665`) and the pool's rows reduced to each pair's mode,
  loss, shift and width (`shiftrows_screen`, `:666`), both in the submodule `simple_polarft_shiftrows.f90`, whose
  set-up (`setup_shiftrows`, called at `:365-366`) is kept while no map is rebuilt; the width budget in the pool's
  order; then `minimize_in_cell` for the best few with `origin_corr` from `dmins` (`:706-708`). The dense fill
  makes no Fourier-Bessel map; the neighbourhood and 2D tables still do. A particle whose dense row has no valid
  distance returns at once (`:620`): no pool, screen or refinement, the assignment unassigns it (`b66825d40`);
  before the guard such a particle pooled 99 % to 100 % of the bank, the worst case of a part's tile budget
  (decision 29), for a result the assignment discarded, and a prepared image that is not a number stopped the run
  in `shiftrows_screen` (`test_map_path_invalid_row` in `simple_pftc_inplane_tester.f90`).
- The build: OpenBLAS is fetched by `simple_fetch_pinned_archive` and built by `ExternalProject_Add`
  (`cmake/Dependencies.cmake:122-289`); gtk-fortran is the precedent of an optional dependency (`USE_GTK`,
  `--exclude-gtk`, a filter in `src/CMakeLists.txt:158-165`, a platform CTest entry). Sources are found by a
  recursive glob (`src/CMakeLists.txt:88`), so a new file is compiled unless a filter removes it; `-cpp` is global.
- `AI_notes/policies/blas_policy.md` forbids a second BLAS in the build ("no system BLAS, LAPACK, Accelerate, vendor
  library or second BLAS") and BLAS from a thread that is not OpenMP's; no check of what the executables' BLAS
  symbols bind to exists. `libmlx` uses Accelerate on macOS.
- The earlier GPU code, OpenMP offload for NVIDIA, is gone (2026-12-08, Hans: "we can remove the compile_gpu*
  scripts and the old GPU code leftovers in SIMPLE"): the option `USE_OPENMP_OFFLOAD` with its CUDA toolkit
  block, `compile_gpu.sh` and `compile_gpu_debug.sh`, `simple_gpu_utils`, the `openmp_offload` platform test,
  the key `device`, `gen_many_euclids_gpu`, `gen_many2many_euclids_cufft` and its kernel, the offload branch of
  `fproject_polar_batch_opt` and `apod_kb15_a2`. `simple_reconstructor_openmpoffload.f90` was deleted earlier
  by `f2d47c6ac`. The port note's paragraphs on prior art describe that code as it was.
- Not in SIMPLE, although the toy has them: `memoize_ref_bins` (SIMPLE's bins are made in `memoize_refs`) and a
  production helper that sets an environment variable (`put_env` is in a test module).

## 2. Contract

- **Two off-states.** With `USE_MLX=OFF` (the default where MLX has no GPU, decision 9) nothing of the library is fetched, compiled or linked, no
  MLX name is compiled, and the factory and the look at the node (`simple_gpu_device.f90`) compile to their `built without MLX` branch.
  With `USE_MLX=ON` and the key off (the default) no device is made and the block fill runs: no library call
  is made (a counter proves it) and the fill's identity files are the base's byte for byte at one thread.
- **Additive.** The MLX route is a second route beside the CPU route. No CPU result and no CPU timing changes
  (restated 2026-12-08 from "no CPU line is changed", decision 40): Phase 7 moves the fill's lines into a session
  with named stages, proven byte for byte and no slower before any GPU code exists, and after it no scoring
  routine of the calculator is edited for the MLX route.
- **One binary, both routes.** A build with MLX runs the CPU route wherever the key says so and, with
  `mlx=auto`, on a node without a usable GPU; it must start there (decision 15).
- **The seam** is section 2a's. Host files import no MLX name and do not test `USE_MLX`. No type is without
  data but an abstract port, whose extensions hold it (decision 49). A class with a GPU route
  holds one allocatable component of its port's abstract type; the component allocated is the GPU route, and
  there is no flag beside it. One factory a class tests `USE_MLX` (and the look at the node,
  `src/main/mlx/simple_gpu_device.f90`; the other general classes compute and record and name no library). Device modules are compiled only with `USE_MLX=ON` and import the port and the library,
  never a host class.
- **One submitting thread.** Library calls are made by one thread outside every OpenMP parallel region.
- **One GPU state a part process.** A part's references stay on the GPU across the calls of an iteration, and a
  call does a large piece of work (decision 1).
- **No platform branch** outside kernel sources and the CMake plumbing. The Metal and CUDA sources of a custom
  kernel travel together.
- **Precision.** The device's dense rows are float32-close to the host kernel's; the draws use the host's keyed
  variates, made on the host and handed in. Precision is never relaxed for speed, and it does not hang on the
  environment: SIMPLE sets no variable for MLX, in a job script or in the process (decision 45). Where MLX's
  matrix product is not full float32 by default (the M5's GPU), the device's engines do not use it.
- **The screen is the CPU route's rows on the device**, float32-close to `simple_polarft_shiftrows.f90` and with
  its definition (decision 20); its widths are the rows' (decision 4).
- **No particle is rescaled.** The screen's band is the rows' own (`kscreen = max(kfrom + 1, kto / 2)` of
  `setup_shiftrows`).
- **Memory by budget.** A part's tiles and MLX's cache are sized from the part's share of the device, never from a
  constant chosen on unified memory (decision 29), and what a tile has in evaluation is what its capacity
  counted (decision 48).
- **BLAS.** Every BLAS and LAPACK call SIMPLE makes still reaches the bundled OpenBLAS (decision 13).
- **No default route changes** before a real-data read: the key stays off. `USE_MLX` is ON by default on Apple
  silicon and on Linux with NVIDIA's driver (decision 9, ruled 2026-12-07), which builds and links the library
  and changes no route: without the key every program runs its CPU route, on a machine with a card too.

## 2a. Architecture (locked 2026-12-08; the fill's form amended at the read, decision 49)

The maintainer's bar (2026-12-08): "We need to pay close attention to architectural aspects. It needs to be an
elegant, supple, beautiful design architecturally", with the MLX code clearly apart from the CPU code (decision
39 has his words). What follows is fixed for the run: a piece the code contradicts is a stop for a ruling, not a
redesign by the run (section 7). Argument lists are the run's to write, in the terms given here, and are reported.

**Who imports whom.** Each line imports only what is below it; nothing imports upward.

1. the matcher's pass (`refine3D_exec`): the key's route, the budget, the traffic, the factory, the tile fill;
2. the fill's two routes (`eul_prob_fill_blocks`, `eul_prob_fill_tiles`): the fill and the table; the tile fill
   also the tile's type, from the port;
3. the fill (`eul_prob_fill`): the table (which declares the fill's abstract port), the calculator;
4. the calculator (`polarft_calc`): the port;
5. the port (`simple_pftc_device`): kinds only;
6. the device (`src/main/pftc/mlx/`): the port, the general GPU classes, its class's constants
   (`simple_defs_pftc`, and `simple_defs`), mlx-fortran;
7. the general GPU classes (`src/main/mlx/`): mlx-fortran only in the look at the node (`simple_gpu_device.f90`,
   under `USE_MLX`); the budget and the traffic none (Progress, 2026-12-09, the architecture after the read).

The route is carried by run-time polymorphism at two seams, each where the two routes have the same shape, and
by no test in between (decisions 43 and 49): the table's fill (blocks or tiles) and the calculator's device (MLX
or the host stand-in). The pass is the one construction site: it asks the route once and makes both.

The factory (`simple_pftc_device_factory`) imports the port and, with `USE_MLX`, the device; it is the only file
of `src/main/pftc` that tests `USE_MLX`.

**The port: two abstract types in host terms** (`src/main/pftc/simple_pftc_device.f90`; default kinds, plain
arrays, particle and reference indices as labels of the rows, no MLX name). An object a lifetime that holds state;
what lives for one call is an argument.

| Lifetime | Type | Holds | Deferred procedures |
| --- | --- | --- | --- |
| resident: the calculator's references, an iteration of a part | `pftc_device` | the references' terms of both halves and what the rows need of the sigma2 weights and of the shift rows' set-up | `load_refs` (returns a status), `tile_capacity` (the particles of one half that fit a tile at these sizes), `open_tile`, `describe` (one line for the log), `kill` |
| tile: one tile's stages | `pftc_tile` | the tile's particles' terms and its intermediate rows | `submit_rows`, `collect_rows` (the drawn distance, the drawn rotation and the row minimum of every pair), `submit_screen`, `collect_screen` (Phase 4: each pooled pair's mode, shift, loss and width), `kill` |
| call | arguments | temperatures, the host's keyed variates, pooled pairs; results | |

Submit and collect are two steps from the start (decision 37): a submit hands the work to the device and returns,
a collect waits and fetches. A resident quantity the host changes after `load_refs` is loaded again by the
calculator where it changes it, and a tile opened against references older than the calculator's stops (a
generation, as `check_ptcl_memo` does for the particles' memo). The tile is its own type because its state and
the order of its steps (opened, rows submitted, collected, screen submitted, collected) are a tile's and are
checked there, not beside the resident state, and so that the patch of Phase 6, which keeps a tile's particles on
the device while the next tile's rows run, changes no interface. Through Phase 4 one tile on the device at a time
is enough.

**The calculator** gains one component, `class(pftc_device), allocatable :: device`, and no flag: the component
allocated is the GPU route (decision 32). `adopt_device(device, required)` takes ownership (`move_alloc`) before
`memoize_refs` and stops when called after it; `on_device()` answers whether one is held; `memoize_refs` loads
it; `kill` kills it. The pass's lines that make and hand over the device (the route, the factory, the adoption)
are one routine beside `prep_sigmas_objfun` in `simple_matcher_ptcl_batch.f90`, called as that one is after
`pftc%new`, so that another matcher can call it later (decision 41).
`allocated(self%device)` is tested at those lifecycle points and nowhere in a scoring routine. The tile calls
(`tile_capacity`, `open_tile`, `submit_tile_rows`, `collect_tile_rows`, in Phase 4 the screen's two) are one new
submodule, `simple_polarft_tiles.f90`: it gathers the calculator's arrays and keyed variates for the labels it is
given and calls the port; a tile call without a device stops. The CPU kernels' submodules
(`simple_polarft_block.f90`, `simple_polarft_shiftrows.f90`, `simple_polarft_corr.f90`) are not edited in Phases 2
to 4.

**The device** (`src/main/pftc/mlx/`, compiled only with `USE_MLX=ON`) is small objects by lifetime (decision 34),
each an encapsulated class in a module of its name:

| Module, type | What it is |
| --- | --- |
| `simple_pftc_device_mlx`, `pftc_device_mlx` (extends `pftc_device`) | the resident state: owns the references and the engines, cuts tiles from the budget, counts on the traffic |
| `simple_pftc_refs_mlx`, `pftc_refs_mlx` | the references on the device (uploaded with `mlx_from_checked`) |
| `simple_pftc_tile_mlx`, `pftc_tile_mlx` (extends `pftc_tile`) | one tile's particles and intermediate rows on the device |
| `simple_pftc_rows_mlx`, `pftc_rows_mlx` | the engine of the dense rows: its kernels, compiled once a device (Phase 3); its sums over the band in a kernel of its own, not the library's matrix product (decision 45, Phase 9) |
| `simple_pftc_screen_mlx`, `pftc_screen_mlx` | the engine of the screen as rows (Phase 4) |

The budget and the traffic (`src/main/mlx/`, decision 17) are collaborators: the matcher's pass makes them and the
factory passes them to the device, which keeps pointers to them; the port does not name them. There is no common
base type of the classes' device states (decision 38).

**Decide once** (decision 35). A device is constructed in two steps: made (the factory, from the route) and loaded
(`load_refs` at `memoize_refs`). A refusal at either gives, under `mlx=auto`, a calculator without a device, with
the reason in the log, and under `mlx=yes` the stop. After the load no failure changes the route: it stops.

**The stand-in device** (decision 36; `src/main/commanders/test/simple_test_pftc_host_device_fixture.f90`, built
with the tests): `pftc_device_host` and `pftc_tile_host` implement the port on the host. They hold a pointer to
the calculator and answer each call with the CPU kernel on the labels (`score_block_posterior`,
`shiftrows_copies`, `shiftrows_screen`); the tile capacity is the test's to set. With it the tile fill runs in every build, on Linux and without a GPU, and must give the
block fill's table byte for byte (section 6): one case in the fast gate, the whole matrix at every phase's exit
and in the nightly tier (decision 47).

**The fill is one object: its data, its stages, and its route as an extension** (decisions 40 and 49). As
first locked (decision 43) the route was a driver apart from the session, and the first run built it so: two
types without a component and with one procedure, whose state (the session, the slots, the tile) was the locals
of that procedure. That is not SIMPLE's form. SIMPLE's is an abstract type whose extensions hold the state
(`pcg_operator`; `nlcg_objective` and `rec3D_wave_objective`; the `*_strategy` families), and the fill takes it:

| Type | Module | Holds | Procedures |
| --- | --- | --- | --- |
| `eul_prob_fill_base`, abstract | `simple_eul_prob_tab.f90`, with the table, as the table's port | nothing | deferred `run(self, tab, i_first, i_last)`, the route's name for the log, `kill` |
| `eul_prob_fill`, abstract, extends it | `simple_eul_prob_fill.f90` | what were the locals of `fill_tab_range`: the range and its sizes, the slots, the row minima by particle, the profile's counters (private components) | `new` (the set-up of a range), the stages, `kill` (the counters to the profile, the release) |
| `eul_prob_fill_blocks`, extends it | `simple_eul_prob_fill_blocks.f90` | the session, inherited | `run`: the CPU route, today's loop over blocks |
| `eul_prob_fill_tiles`, extends it | `simple_eul_prob_fill_tiles.f90` | the session, inherited, and its own: the open tile, the slots a particle of the tile, the capacity | `run`: the device's route |

The abstract port is in the table's module because the table holds it and the fill imports the table; it is the
one type here without data. The table holds `class(eul_prob_fill_base), allocatable :: fill`: `new_pipeline`
gives it the block fill (allocated in the submodule `simple_eul_prob_tab_fill.f90`, which may import it),
`set_fill` replaces it (`move_alloc`), the table's `kill` kills it, and `fill_tab_range` is the one dispatched
call. `run` sets the session up for its range, runs the stages in its route's order, hands the rows to the table
and releases what the range sized; the object lives as long as its table. Three rules of the form:

- The two routes reach the session through its bindings (its components are private, and an extension in
  another module cannot read them), as the first run's drivers did: the reshape moves each driver's `run` into
  its extension, `fill` becoming `self` and the driver's locals the extension's components.
- The table and its fill are never two arguments of one call while the fill is a component of the table (the
  standard's rule on dummies that overlap): `fill_tab_range` takes the fill out of the table for the call and
  puts it back (`move_alloc` both ways through a local `class(eul_prob_fill_base), allocatable`), or the run
  shows another form without the overlap. A stage takes the table as an argument, as the first run wrote it.
- In the parallel loops of `run` the session is reached through `self` and the loops call the stages directly;
  no local `type(T), allocatable` scalar is named in a parallel region (decision 50, held by the fast gate).

| Stage | Today's lines | `eul_prob_fill_blocks` (CPU) | `eul_prob_fill_tiles` (device) |
| --- | --- | --- | --- |
| `seed` | `seed_particle_map`; `seed_particle` with `estimate_shift_seed` | a thread | the host's threads |
| `score` | `score_block_posterior` into the rows | a thread, a block | the device: `submit_tile_rows`, `collect_tile_rows` |
| `pool` | the pool of `finish_particle_map` (its size, the split over the states) | a thread | the host's threads |
| `screen` | `shiftrows_copies`, `shiftrows_screen` | a thread | Phase 3: the host's threads; Phase 4: the device |
| `keep` | the width budget in the pool's order, `update_screen_best` | a thread | the host's threads |
| `refine` | the best few, `minimize_in_cell`, the rows and the refined entries | a thread | the host's threads |
| `refine_seeded`, `diagnose` | `finish_particle` with `refine_best_refs`; `posterior_diag` | a thread | not run (no device form) |

A stage reads and writes a slot (a particle's pool and its screen's records) and holds no route test; nor does
the table or a route's `run`. The block fill is today's `!$omp parallel do` over blocks with a slot a thread and
today's order, and calls the CPU kernels directly. The tile fill cuts tiles by the device's capacity and by
half, never by the team, calls the device from one thread outside every parallel region, and keeps a slot a
particle of the tile for what crosses a device call (the pool's list and the screen's results, sized by the pool)
and a slot a thread for the rest. The pass gives the table the tile fill where it gave the calculator its
device, when the path has a device form (the map path); every other table keeps the block fill it was made
with, and the fill names its route in the log.

**Why objects and not twin submodule procedures** (decision 39). In the toy every device operation is a second
module procedure of the calculator behind a flag: about twenty of them, each called through a test of the flag in
a CPU body, each with the whole calculator in scope. Here the device cannot see the calculator at all (the import
direction, held by the seam check), the calculator's surface towards it is two small types, the CPU kernels are
not touched, and a test can put another device behind the same port. Submodules stay where they are the right
tool: the calculator's tile calls. Not taken, with the reasons (2026-12-08): a `polarft_calc_mlx` that extends
the calculator and overrides its scoring (an extension in another module cannot read the parent's private
components, and the overridden methods are called from inside threaded loops, sixteen particles at a time, the
wrong shape for a GPU); the CPU route as a second implementation of the port with one driver (the CPU route
would take the tile's shape, its timing unknown, and the seeded path's per-block copies and the diagnostic have
no tile form); a null device in place of the three `allocated` tests at the calculator's lifecycle points (a
type to save three lines).

## 3. Decisions and rulings

Ruled:

1. (2026-11-27, Hans; mlx-fortran roadmap decision 20: "1. PCIe. 2. no. 3. Both, but Mac has priority") The
   integration is designed and measured on the Mac. The references a part needs stay on the GPU across the calls
   of an iteration, each call does a large piece of work, there is one GPU state a part process, and this plan
   measures on the Mac the bytes that cross between SIMPLE and the library per part per iteration.
2. (2026-12-05, Hans; roadmap decision 22: "I think we should stop with toys and oracles. Once we get this dev
   sorted it will be integrations time and we will move into SIMPLE for development of GPU code") From this plan
   on GPU code is developed in SIMPLE: the CPU form of a new device form and its read on real data are written
   here, and no toy or oracle is added in mlx-fortran. This supersedes the last bullet of section 6 of
   `mlx_fortran_division_of_work.md`.
3. (2026-12-06, Hans; roadmap decision 23: "The screen first, the patch after its read") The screen as rows goes
   to the device first; the patch waits for the maintainer's read of the screen on real data.
4. (2026-12-06, Hans; the same decision: "Use the rows' widths and count the flips") The width recorded as
   `shsig` on the MLX route is the rows'. What is counted: per iteration, the particles for which
   `shift_needs_disk(shsig, trs)` differs between the two routes' runs of one seed.
5. (2026-12-06, Hans; roadmap decision 24: "The OpenBLAS way") The library is fetched and built by SIMPLE's
   build with SIMPLE's compilers into SIMPLE's `.deps/`, behind an option. Nobody names mlx-c or exports a
   variable to build SIMPLE. The ruling's template also pins a release with its SHA-256; decision 10's ruling
   of the same day sets that aside while the two repositories are developed together.
6. (2026-12-06, Hans: "This session, as one new untracked file in SIMPLE", then "Yes, write it") This note.
7. (2026-11-28, Hans; mlx-fortran's history) Integration work targets the new Macs first, then NVIDIA Blackwell,
   never the old M2. How much faster the MLX route is than SIMPLE's CPU route is not a gate; it is at most a
   measurement for choosing a stage's default route on a machine.
8. (2026-11-24 and 25, Hans: "It is wrong to assume that this is some kind of competition between the 30 CPU
   cores and the GPU. This is not how we would ever run SIMPLE.") SIMPLE runs as parts of threads whose part
   processes share one GPU. Timings are of such runs. A part's memory is reported; memory is bought or the parts
   dialed down, and it is never a reason to reject a faster kernel.

Recommended when written; all ruled since 2026-12-08 (decision 42), some replaced by decisions 30 to 41 as marked:

9. **The option: ON by default where MLX has a GPU. Ruled** (2026-12-07, Hans, asked why the library could
   not be pulled in at every compile as OpenBLAS is: "Yes, go ahead" to ON by default on Apple silicon; then,
   wanting the Blackwell host built by "the compile_clean.sh script that I always use", "Automatic with NVIDIA",
   kept after asking how CPU code is run there: "Yes, keep it"). `option(USE_MLX ...)` in `CMakeLists.txt`
   defaults to ON on Apple silicon and on Linux where the loader finds NVIDIA's driver (`libcuda.so.1`,
   mlx-fortran's own test of a host), and to OFF elsewhere. The default follows
   the platform and its driver, never an mlx-c that was found. With it on, `add_compile_definitions(USE_MLX)`
   (global, as `USE_GTK` is; the compile-time policy allows no per-file option). A failure to fetch or build (a
   Mac without Homebrew's mlx-c, a Linux host with a card and no CUDA toolkit or cuDNN 9) stops the configure
   with a banner that names what is needed and how to build without MLX. No compile script turns it on; all
   seven take `--exclude-mlx` (`-DUSE_MLX=OFF`), as they take `--exclude-gtk`. The recipe is
   `cmake/MLXF.cmake`, included by `cmake/Dependencies.cmake`. Building with MLX never chooses a route: that is
   the key's (decision 15), whose default is the CPU route.
10. **The source follows mlx-fortran's `main`; nothing is pinned. Ruled** (2026-12-06, Hans: "The important
    thing is not to pin it to any particular commit because there will be a lot of back-and-forth development
    between mlxf and SIMPLE"; then, of the two ways to follow it, "Follow main, local override"). With nothing
    named the build clones `https://github.com/hael/mlx-fortran` into `.deps/mlx/src` and takes the head of
    `main` at every configure; without a network it warns and builds the clone it has. The cache variable
    `SIMPLE_MLXF_SOURCE_DIR`, set once on a build tree (no script flag, decision 9), builds a local checkout as it is,
    uncommitted edits included. Every `make`, and so `recompile.sh`, refreshes the library from its source
    before SIMPLE's own files compile: the library's incremental build and install, which does nothing when
    no source changed. No hash is pinned: the configure, each part's log and the BENCH record name the commit
    built and whether its tree had uncommitted edits (the package's `mlxf_SOURCE_COMMIT` and
    `mlxf_SOURCE_DIRTY` at the configure; `mlxf_build_description()`, which the library writes at each of its
    builds, in the logs and records). The refresh's two commands and what they were proved to do are in
    mlx-fortran's `doc/how2s/how2use_from_simple.md`, "A source that moves". Cache root `.deps/mlx`, keyed by
    system, processor and the Fortran compiler's id and version; the library's build tree and prefix under
    `<root>/<key>/`; its dependency directory `MLXF_DEPS_ROOT=<root>/deps`. Whether a release of SIMPLE pins a
    tag is asked at that release.
11. **Built at configure, found as a package. Ruled** (2026-12-06, Hans: "As a package is fine"). The recipe is
    the parent project of mlx-fortran's `scripts/check_fetched.sh`: `execute_process` runs the library's
    configure (`-DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=OFF -DFORTLS=OFF -DMLXF_DEPS_ROOT=<dir>
    -DCMAKE_INSTALL_PREFIX=<prefix> -DCMAKE_INSTALL_LIBDIR=lib` and SIMPLE's two compilers), its build and
    `--install ... --component mlxf`, each with a log; then `find_package(mlxf CONFIG REQUIRED PATHS <prefix>
    NO_DEFAULT_PATH)` and `mlxf::mlxf` appended to `SIMPLE_LIBRARIES`. OpenBLAS is built at the first `make` by
    `ExternalProject_Add`; the reason for the other moment is that what a program links with the library (the
    mlx-c taken, OpenMP, with a CUDA MLX the toolkit's libraries and run path) is the package's to say and does
    not exist before the library is built. This is decision 4 of `mlxf_fetched_build.md`, which the ruling
    settles. Decision 10's refresh at each `make` runs the same build and install again.
12. **Which mlx-c: Homebrew's where present. Ruled** (2026-12-06, Hans: in the walk-through "The build's own
    only", then, with what that asks for laid out, "I guess homebrew is fine, let's go with that"). The library
    searches as its checkout does: on a Mac with Homebrew's mlx-c SIMPLE links Homebrew's, and where no mlx-c
    is found the library builds its own under `.deps/mlx/deps` (decision 5 of `mlxf_fetched_build.md`). No
    Xcode Metal toolchain is needed, and the numbers of mlx-fortran, all measured on Homebrew's MLX 0.32.4,
    carry over. This is not SIMPLE's rule for BLAS, and the policy page of Phase 5 says what follows from it: a
    `brew upgrade` changes the library under SIMPLE, mlx-fortran then stops at its first call with a message
    that asks for a rebuild, and SIMPLE is rebuilt.
13. **The BLAS exception and its check; the check waits for Linux. Ruled** (2026-12-07, with decision 9: the
    check is left until MLX is turned on on Linux; on macOS each library's symbols are bound in its own
    namespace, so `libmlx`'s calls cannot reach SIMPLE's OpenBLAS nor SIMPLE's reach Accelerate). `AI_notes/policies/blas_policy.md` gains the exception: `libmlx` brings the
    BLAS it was built with (Accelerate on macOS); SIMPLE's code never calls it, and the rules for SIMPLE's own
    calls are unchanged. A new check in the fast gate, run on a `USE_MLX=ON` build, proves that the BLAS and
    LAPACK symbols SIMPLE's executables use are their own (the bundled archive's), with a planted violation
    shown to fail.
14. **The run path.** The build tree gets it from CMake; the installed executables through
    `CMAKE_INSTALL_RPATH_USE_LINK_PATH`, which `cmake/CompilerConfig.cmake` already sets, for libraries outside
    the source and build trees (Homebrew's mlx-c, the CUDA toolkit). CMake leaves out a directory inside either
    tree, and an mlx-c the library built lies in the cache under the source tree: `cmake/MLXF.cmake` names that
    directory in `CMAKE_INSTALL_RPATH` (mlx-fortran's own build does the same for its `.deps/install`). The
    installed executables then point into the checkout's `.deps/mlx`: an install moved to another machine needs
    its mlx-c there (not solved). Phase 1 proves it from an installed prefix with the build tree moved aside.
15. **The run-time key: `mlx=no|yes|auto`, default `no`. Ruled** (2026-12-06, Hans: "Ultimately we would like
    one build to support both the MLX and the standard CPU path in order to be able to run SIMPLE from one
    binary on heterogeneous architectures"; then, of three ways to choose the route, "Strict yes, plus auto").
    An input of `refine3D` and `solve3D`. `no`: the CPU route. `yes`: the MLX route where one exists, and a part
    that cannot have its GPU stops (decision 22). `auto`: each part looks at its own node when it starts and
    takes the MLX route with a usable GPU, the CPU route without one. The part sets the logical `l_mlx` from the
    key and that look; every step that has an MLX route names the route it took in the log and in its BENCH
    record. In a build without MLX `mlx=yes` is refused with a message at the parameters' consistency check, and
    `mlx=auto` runs the CPU route and says so. **Replaced in part by decision 32:** no logical `l_mlx` exists; the
    calculator holding a device is the route.
16. **The seam's layout.** **Replaced in part by decisions 31, 33 and 39:** a class has no glue submodules
    `<unit>_mlx.f90` but one factory; the device folder, the general folder and the check stand, the check with
    section 2a's rules (Phase 2). As written: Glue `<unit>_mlx.f90` beside its unit; device modules in a folder `mlx/` under the
    class's folder (`src/main/pftc/mlx/`, with its `.inf`), which a `USE_MLX=OFF` filter in
    `src/CMakeLists.txt` leaves out as the GTK folders are left out. A new check `scripts/check_mlx_seam.py` in
    the fast gate holds the contract's seam rules, each with a planted violation shown to fail: `USE_MLX` and
    `use mlxf` appear only in glue files and `mlx/` folders; every glue file has both branches; device modules
    are imported only by glue files. The library's installed checker of handle lifetimes
    (`share/mlxf/check_consumer.py`) is run on the glue and device files by the same gate in an ON build.
    **The general controllers' folder `src/main/mlx/`. Ruled** (2026-12-07, Hans: "I thought we were going to
    make an mlx folder in the src/main area with an *inf file etc. where we keep the general controllers").
    `src/main/mlx/` (its `mlx.inf`) holds the host modules every class with a GPU route uses (decision 17) and
    their glue. It is not a device folder: it compiles in both builds, its glue to stubs without `USE_MLX`, so
    the `USE_MLX=OFF` filter leaves out the classes' folders `src/main/<class>/mlx/` and never `src/main/mlx/`.
17. **The GPU domain's classes,** in `src/main/mlx/`, **named for what they are. Ruled** (2026-12-07, Hans: of
    `simple_mlx_backend` and its glue `simple_mlx_backend_mlx`, "It says nothing about what these modules do";
    then "We should create a neat domain-driven design", and "Yes, go ahead" to the model below). No module is
    named after the library or "the backend". Each concept is one encapsulated class in a module of its name
    (private components, `new` and `kill`, type-bound behaviour, getters only for what callers read); no public
    name mentions MLX; a class's glue submodule `<unit>_mlx` (decision 16) is the only code that speaks
    mlx-fortran and turns its answers into the class's own terms; commanders and strategies use the classes, the
    classes their glue, the glue the library, and never the other way. **Replaced in part by decision 38:** the
    workspace row is dropped; the domain is the device, the route, the budget and the traffic.

    | Concept | Module, type | What it answers for | Phase |
    | --- | --- | --- | --- |
    | the device | `simple_gpu_device`, `gpu_device` | what the node's GPU is (backend, name, architecture, memory, largest buffer, working set), whether this process can use it (`gpu_usable`'s four checked calls), its description for a log | 1 (written) |
    | the route | `simple_compute_route`, `compute_route` | CPU or GPU from the key (decision 15), the build and the device, with the reason; every step with two routes asks it and logs its name (decision 22) | 2 |
    | the budget | `simple_gpu_budget`, `gpu_budget` | a part's share of the device's memory, and from it the tiles and the cap of MLX's cache (decision 29) | 2 |
    | the traffic | `simple_gpu_traffic`, `gpu_traffic` | the count of library calls, the bytes sent and fetched by kind, MLX's peak memory, for the BENCH records | 2, 3, 4 |
    | the workspace | `simple_gpu_workspace`, abstract `gpu_workspace` | the base of a class's state on the device, with the deferred `kill`; the concrete ones live with their class (`src/main/pftc/mlx/`) | 2 |

    The node's processor is not of this domain: it stays `get_cpu_info` of `simple_syslib`.
18. **Transcription.** **Targets replaced by section 2a (decisions 31 and 34):** the toy's glue procedures are
    not transcribed as glue; its workspace and submodules are the source of the device's references, tile and
    engines, and of the calculator's gathering in `simple_polarft_tiles.f90`; the screen's device form goes to
    `simple_pftc_screen_mlx.f90`. The rules on definition stand. As written: The glue, the device modules, the kernel sources and the tests come from
    `src/test/toys/polar/` of the mlx-fortran commit Phase 0 records, under SIMPLE's names and rules:
    `mlxf_toy_polarft_core_mlx`, `_memo_mlx`, `_block_mlx`, `_shiftmap_mlx`; `mlxf_toy_polarft_workspace` with
    `_lifecycle`, `_score`, `_tail` and `_shiftrows`; `mlxf_toy_device_work`. Not transcribed: the device's
    Fourier-Bessel maps, the neighbourhood lists, the classic reductions, the continuous evaluations, the
    projector's bank. After the transfer the code is SIMPLE's (decision 2); the report records the toy commit
    and file of each SIMPLE file. The toy's `_shiftmap_mlx` becomes `simple_polarft_shiftrows_mlx.f90`, the glue
    of the submodule that holds the CPU rows. Where the toy's rows differ from `simple_polarft_shiftrows.f90` in
    definition (the copies' grid, the band, the 40-nat cuts of points and rows, the running peak, the origin's
    weight, the width budget in the pool's order), SIMPLE's CPU form is the definition, and each difference is
    listed in Phase 0 and written under "For mlx-fortran". mlx-fortran's
    `doc/implementation_notes/completed/mlxf_toys_vs_simple_check.md` (section 2) has the list as read on
    2026-12-07: the same grid, band, origin weight, width budget and frame turn; the mode's order among exact ties
    differs (SIMPLE: the lowest direction of the radius first, then the rotation), which the transcription takes
    from SIMPLE; the device's single 40-nat cut against the pair's peak and its moments about the mode stay as
    permitted differences (below e^-40 of the peak, and the better conditioned form in float32). Phase 0 confirms
    the list at the base.
19. **Replaced in form by decision 40** (the tile driver of the fill session; what a tile is and what crosses stand).
    As written: **The fill's MLX branch is a pipeline of tiles**, beside the OpenMP loop over blocks, chosen once a call by
    `l_mlx`. A tile is a run of one half's particles of the batch whose rows fit the part's tile budget (decision
    29; the toy's constant was 1 GiB), cut by bytes and by half and never by the team. For a tile: the seeds on the
    host's threads; the dense rows on the device, which returns the drawn distance, the drawn rotation and the row
    minimum, 12 bytes a pair; the pools on the host's threads (`screen_pool_size`, the split over the states); the
    screen as rows on the device for the tile's pooled pairs, which returns each pair's mode, rotation, loss and
    width; then on the host's threads the running `width_cutoff` replayed in the pool's order, `update_screen_best`
    and `minimize_in_cell` as today. Phase 3 stops after the dense rows and runs `finish_particle_map` as it is.
20. **The reference of the device's rows** is the CPU route's rows, production's screen since `de5630b5b`:
    `shiftrows_copies` and `shiftrows_screen` of `simple_polarft_shiftrows.f90` on the same pooled pairs, with
    its tester (`unit_pftc_align2D3D suite=polar_shift_rows`) and the benchmark's `suite=rows` as the CPU side of
    every comparison. No reference is written here.
21. **Replaced by decision 45** (no variable is set by SIMPLE). As written: **Full float32 products.** The part's job script exports `MLX_ENABLE_TF32=0` when the key is on, written as
    `write_seed_export` writes the seed's line (`simple_qsys_ctrl.f90:1306`); the part logs the runtime's
    description. On the Mac the variable has no effect; whether MLX honours it when set inside the process
    before the first library call (for runs that have no script) is on the work site's list.
22. **When the GPU cannot be used. Ruled** with decision 15 (2026-12-06, Hans, asked what such a part should do:
    "You need to look at my previous response", the one binary on heterogeneous architectures). Under
    `mlx=yes` the part stops with the library's message. Under `mlx=auto`: a node without a usable GPU, which
    the part learns from the library's inquiries when it starts, gives the CPU route for that part, named in its
    log and BENCH record; a GPU that is there but whose device state cannot be built (memory, a kernel the
    driver refuses) gives the CPU route for that part, with the library's message in its log. Both use
    mlx-fortran's checked construction (rank 2u there): the part's look is the four checked calls of `gpu_usable`
    (its `doc/how2s/how2use_from_simple.md`, "Whether a part can use the GPU"), and the calculator's device `new`
    uploads its reference tiles with `mlx_from_checked` and compiles and evaluates the tail with checked calls,
    returning a status in place of a stop. The uploads and submissions of a started block still stop. A failure in the
    middle of a step is a stop under either value: no step mixes routes. With `auto` the parts of one iteration
    may run different routes, and the routes differ in the screen, so `auto` is for production only after the
    real-data read; this plan's acceptance runs use `yes`.
23. **A platform CTest entry `mlx`. Ruled** (2026-12-06, Hans: "Yes, only with USE_MLX=ON"). Registered only
    with `USE_MLX=ON`, as `gtk` is with its capability, counted on top of `SIMPLE_CTEST_BUDGET`. Where a GPU is
    visible it runs the two new testers on it; where none is, it checks that the same binary takes the CPU
    route under `mlx=auto` and says so. Its require-GPU mode, which fails without a GPU, is the one this plan's
    run and a release use.
24. **The tolerances are section 6's**, frozen with this plan.
25. **The real-data sets** are beta-galactosidase and streptavidin from the frozen inputs, ten seeds a route.
    TRPV1 is left out because its CPU profile is bimodal (three runs at 4.15 Å, seven at 6.9 to 7.6 Å); RAG has
    no CPU result.
26. **Linux and NVIDIA** are not run here. The report carries the list for the work site, to be done on a
    branch: the build with a CUDA MLX, which the library builds itself there; the login node's stub directory
    (`MLXF_CUDA_STUB_DIR`); TF32; what `libmlx.so`'s BLAS calls bind to (`LD_DEBUG=bindings`); and whether a
    build with MLX starts and runs its CPU route on a node without NVIDIA's driver, which decision 15's one
    binary needs; what an upload does when another process holds the card's memory (whether
    `mlx_from_checked` returns a status there). mlx-fortran's third visit answered the library's half on the
    Blackwell host (its own fetched build with a CUDA MLX, TF32 set off by its session script); the list is
    SIMPLE's half: the same with SIMPLE as the parent.
27. **The patch's bar** (Phase 6): kept only if the table step's elapsed time on real data is at least 1.30
    times shorter than with the screen alone (*derived* from mlx-fortran's rule for a second form; frozen now).
28. **Release 4. Ruled** (2026-12-06, Hans: "Phase by phase, after each read"). Master takes each phase once the
    maintainer has read and committed it. With the key off by default (and `USE_MLX` off where MLX has no GPU), and both off-states gated, a release
    cut at any point is a CPU release that behaves as today.
29. **A part's device budget sizes its tiles and caps MLX's cache; SIMPLE's calculator owns the budget. Owner
    ruled** (Hans, 2026-12-07, at mlx-fortran's third
    Blackwell visit: "we need to deal with the memory management correctly otherwise we will lose performance on
    the NVIDIA chips"). What the card showed (*measured*, the toy at `size=bench`, 2,500 references a half, box
    160): under the rows' forms a part held 11 to 17 GB of a 48 GB card, MLX's cache 8 to 13 GB of it where the
    form did not release it, so the card took two parts on the window and three on the disk and the host's
    searches ran on 16 or 24 of its 96 cores; the toy's tiles (1 GiB of rows, 64 searches a patch) were chosen on
    the Mac's unified memory and know nothing of the parts. Recommended:
    - *The budget.* At its start a part on the MLX route takes the device's memory as MLX reports it
      (`mlx_device_info_size`, `memory_size`; on a Mac the recommended working set), less a reserve for the
      runtime (a part's share of the card stood 0.5 to 3.7 GB above MLX's peak), divided by the parts that
      share the device, and logs it with its BENCH record. Phase 2 finds how a part learns how many parts share
      its device without a new key (on one machine `nparts`); if it cannot, the stop names what is missing.
    - *The tiles.* Decision 19's tile of rows and the screen's tile of pooled pairs are cut from the budget (at
      most half of it for the tile's arrays, the rest for the reference tiles and the cache) and capped at the
      toy's measured sizes, with a few fixed shapes (the last tile padded) so that MLX's cache stays bounded.
    - *The cache.* `mlx_set_cache_limit` to the budget's remainder at the part's start, and the cache released
      between the dense rows and the screen when their tiles share no shape (`mlx_synchronize`, then
      `mlx_clear_cache`), as the toy's joint search does.
    - On the M5 the rule gives the toy's tiles (the cap binds); the run records the budget, the tiles it
      gave and each part's peak, cache and footprint at 1, 3 and 6 parts (section 6). Memory stays no reason to
      reject a faster kernel (decision 8): the budget changes the tiles, never the route.

    **Who owns the budget: SIMPLE's calculator. Ruled** (2026-12-07, Hans, of the two ways laid out: "SIMPLE's
    calculator"). The calculator computes a part's budget from the library's inquiries and limits as they are
    (`mlx_device_info_size`, `mlx_set_cache_limit`, `mlx_clear_cache`): a budget is the application's policy, and
    the library grows only with a demonstrated need. Not taken: a procedure in mlx-fortran that returns a
    process's share of a device. A library call the budget turns out to lack is written under "For mlx-fortran".
    In section 2a's terms: the class `gpu_budget` computes the part's share, the calculator's device cuts its tiles
    from it (`tile_capacity`); both are SIMPLE's.

The architecture and the run (2026-12-08):

30. **Nothing is pinned, in either repository. Ruled** (Hans: "I do not think we should be doing any pinning. We
    develop both libraries. This can be a dynamic thing"). A run starts from the two heads as they are and records
    them; at a phase's start it may take a newer head of mlx-fortran's `main` when a fix it needs has landed there,
    recorded, with the phase's identity gates run again. It does not edit mlx-fortran (section 4).
31. **One port a class. Ruled** (Hans: "1. one port per class, agreed"). The calculator holds
    `class(pftc_device), allocatable`, an abstract type in host terms whose deferred procedures are the few large
    operations; one factory is the only place of the class that tests `USE_MLX`.
32. **The state is the route. Ruled** ("2. agreed"). The component allocated is the GPU route. No `l_mlx`, in the
    calculator or in `parameters`; the key stays the string `params%mlx`, read once by the route.
33. **The device knows arrays, not the calculator. Ruled** ("3. ok"). Device modules import the port and the
    library, never `simple_polarft_calc`, the builder or `parameters`. Three lifetimes: resident, tile, call;
    the first two are objects, the third is arguments.
34. **Small objects by lifetime. Ruled** ("4-6 all good"). The references are one object, each stage has one
    engine (the dense rows, the screen, later the patch); no object holds everything.
35. **Decide once. Ruled** (the same). Construction (made, then loaded) is the only point where a refusal becomes
    the CPU route; it carries decision 22's two cases.
36. **A stand-in device on the host. Ruled** (the same). It implements the port with the CPU kernel, runs the
    tile driver in the fast gate anywhere, and must reproduce the block driver's table byte for byte. **Amended
    by decision 47:** one case in the fast gate, the matrix in the nightly tier.
37. **Submit and collect. Ruled** (Hans: "Submit and collect (Recommended)"). Two steps in the port from the
    start. Phase 3's driver collects right after it submits. Evaluating the next tile's rows while the host refines
    the current one changes no interface and no result; it is tried in Phase 4 and kept only if the table step is
    measured faster with it. One tile on the device is enough for it: the current tile is killed once its screen
    is collected.
38. **No common base of device states. Ruled** (Hans: "Drop it (Recommended)"). `gpu_workspace` is not written.
39. **MLX code apart from CPU code, by objects. Ruled** (Hans: "I want a design hat clearly separates the MLX code
    from the CPU code. I had submodules in mind but if you think an object-oriented approach is cleaner and more
    elegant, let's do that"). The CPU route calls its kernels directly, as today; only the GPU route goes through
    the port. All MLX code of the calculator is in `src/main/pftc/mlx/` and the factory. Checked: after Phase 4,
    `git diff` of the CPU kernels' submodules against the run's start is empty, and the seam check's rules hold.
40. **The fill is reshaped first. Ruled** (Hans: "Reshape the fill first"). Phase 7 turns `fill_tab_range` into
    the session of section 2a with the block driver only, byte-identical and no slower on the CPU (section 6),
    before any GPU code; the tile driver is added in Phase 3 over the same stages. Lines are moved, not rewritten:
    a stage's body is today's lines with the session's components for the host's locals.
41. **The matcher hands the device to the calculator; the tile is a second abstract type. Ruled** (Hans,
    2026-12-08, after the walk-through he asked for, "Walk me through 41 and what would be the alternatives": "I
    rule as recommended"). The matcher's pass asks the route, calls the factory and gives the device to the
    calculator (`adopt_device`), in one routine beside `prep_sigmas_objfun`; `adopt_device` after `memoize_refs`
    stops. The calculator module then imports nothing but the port, and the stand-in enters by the same door as
    the real device, so no entity is public for a test alone. Not taken: the calculator making its device in
    `new` (the stand-in would need an entry of its own); the fill making it (it runs once a batch, the references
    are resident an iteration). The tile is a type of the port, not a slot number of the device and not the
    device's one open tile, for section 2a's reasons; the reason first written here, that two tiles are alive
    under decision 37, was wrong through Phase 4 and is corrected there.
42. **Every decision recommended above is ruled as recommended** (Hans, 2026-12-08: "I rule as recommended"):
    14, 16 to 21, 24 to 27 and 29's budget, tiles and cache, in the form decisions 30 to 41 leave them.
43. **Replaced in part by decision 49** (the drivers become the fill's two extensions; the polymorphism at the
    two seams stands). As written: **The route is carried by run-time polymorphism, at the driver and at the
    device. Ruled** (Hans, 2026-12-08:
    "Run-time polymorphism would be the object-oriented way to do this", then "I rule as recommended"). The
    fill's two drivers are two extensions of one abstract type and the table calls the one it holds; the
    calculator's device is an extension of the port. No `if` chooses a route in the table, a driver, a stage or a
    scoring routine; the pass, which constructs both objects, is the one place that asks the route. The CPU keeps
    its block driver and its direct kernel calls (decision 39 stands). The three `allocated` tests at the
    calculator's lifecycle points stay.

The read of the first run (2026-12-08). Hans read the stop report, asked for a review of the run's full diff
("Pay attention to architecture, please and give me a proper basis for decision making"), and of what the review
recommended on his five points and on the fill: "I rule as recommended".

44. **Changed draws are judged by their rate against the host's own two kernels. Ruled** (Hans: "accept the
    changed draw rule", then the ruling above). Section 6's bound on a changed draw's distance from a boundary of
    the host's cumulative distribution (1e-5, guessed) is withdrawn. The host breaks it too: its per-pair kernel
    (`gen_posterior_val`) against its block kernel on the same pairs and keys lies up to 1.38e-5 from a boundary
    (the device 1.76e-5), and two single-precision rows that agree to 4e-7 of the row's largest distance cannot
    hold 1e-5. In its place, on each case and half: the device's changed draws against the block kernel are at
    most twice the control's plus two, and at most 10 in 10,000 pairs; the control is the per-pair kernel
    against the block kernel on the same pairs, keys and temperatures. *Measured* on the first run's twelve
    half-cases: the device 40 to 440 changed draws, the control 36 to 414, their ratio 0.83 to 1.22, the
    device's rate 2.9 to 3.8 in 10,000. The factor two and the cap (2.6 times the largest rate found) are
    *guessed* from those; the "plus two" is for the tester's small cases, where the control can be zero
    (*guessed*). Frozen now, before the run it judges. The rows' bound (2e-6) and every other rule of the dense
    acceptance stand.
45. **SIMPLE sets no environment variable for MLX, in a script or in the process. Ruled** (Hans: "I do NOT want
    any spurious environment variables to have to be set anywhere in the code"). Replaces decision 21. The
    facts: on a GPU with matrix units (the M5's) MLX 0.32.4 computes single-precision matrix products at reduced
    precision unless `MLX_ENABLE_TF32=0` is in the environment before its first call (*measured* by the first
    run: errors of 4e-4 where the rows need 4e-7); MLX reads the variable once (`enable_tf32` of `mlx/utils.h`)
    and has no setter, and mlx-c exposes none (question 9 of mlx-fortran's
    `doc/collaboration/apple_questions.md`). The first run's tree sets it twice: a line in every job script whose
    key is not `no` (`write_gpu_exports`, decision 21) and a `setenv` in the glue of `gpu_device`. Both are
    removed, and in their place, in this order:
    - *A, the engine's own product.* The rows' engine computes its sums over the band in a kernel of its own
      (Metal and CUDA sources together) in place of the library's matrix product (one call in the first run's
      tree, `matmul` in `simple_pftc_rows_mlx.f90`). The device folders then call no matrix product of the
      library, and the seam check holds that with a plant (the run lists from mlx-fortran's sources the
      procedures built on it). A is kept when section 6's dense acceptance passes with the variable unset and
      the suite's device time a pair is at most 2.0 times the matrix-product form's, both timed in one session
      (*guessed*; frozen now; the matrix-product arm is timed with the variable set in the run's own shell,
      never by code).
    - *B, the library owns it.* If A is outside its bar its code leaves the tree, its numbers are kept, and the
      run stops with the request written under "For mlx-fortran": one call that gives full-precision products
      before the library's first use of MLX, for as long as MLX has no setter. SIMPLE then makes that call and
      names no variable. Not taken: the user sets the variable and SIMPLE refuses the GPU without it.
    - The node's look keeps its product check (a 2 by 2 product that is exact in float32 and in nothing
      shorter); it sets nothing. With A it is a line of the device's description (`info_machine`, the part's
      log) and refuses nothing; with B it refuses a GPU whose products are not exact. Until A or B is in the
      tree it refuses the M5's GPU: `mlx=auto` takes the CPU route there and `mlx=yes` stops with the reason.
    - Every gate and run of this plan on the MLX route is started with `env -u MLX_ENABLE_TF32`.
46. **`block_kernel_row` is deleted. Ruled.** The calculator's public binding that rescored one pair for the
    boundary's measure has no caller under decision 44. The rule it broke stands: no entity is public for a test
    alone.
47. **The fast gate keeps the device's unit suite and one case of the stand-in; the matrix is the nightly
    tier's. Ruled** (Hans: "this is too much for the fast gate, what should we do?", then the ruling). Amends
    decision 36. *Measured* by the first run on the M5: `unit_pftc_align2D3D`, the gate's longest entry, went
    from 9.6 s to 25.4 s (Release with MLX) and 21.2 s (without), and from 31 s to 80.5 s in Debug, past the
    policy's 60 s for the whole gate; the suite `fill_tiles` alone took 11 to 15 s, `polar_device` 0.8 s. The
    cause is this plan's: it put the stand-in's whole matrix in the fast gate. In the fast gate now:
    `polar_device`, and of `fill_tiles` one comparison (tile capacity 7, two states, the tile fill at a team of
    four against the block fill at one thread) and the stale-tile stop. Bound: `unit_pftc_align2D3D` takes at
    most 12 s in the Release trees and 40 s in Debug on the M5 (*derived*: the base's 9.6 s and 31 s plus a
    quarter, rounded; frozen now). The matrix of section 6 runs at every phase's exit and in the nightly tier, in
    every build (decision 53 says where).
48. **What a tile takes on the device is what the budget counted. Ruled.** Done before Phase 4. *Measured* by the
    first run (beta-galactosidase, 3 parts): the budget's tile was 1.0 GiB and MLX's peak a part 3.1 GB on
    average and 7.7 GB at most. That is inside a part's share of 21.9 GiB on the M5, so nothing failed there; on
    a card that several parts share it is an overrun. Two causes in the code: `submit_rows` queues every product
    of an engine tile with a reference tile at once while `tile_capacity` counts one in evaluation, and
    `transient_bytes` leaves out the full-length complex transform. The rework: a tile keeps in evaluation at
    most the products its capacity counted; the count names every array alive during an evaluation; the suite
    `mlx` and the real-data run assert that MLX's peak memory less the resident references is at most the
    budget's tile (*derived* from decision 29: that is what the tile is). The suite's time a pair before and
    after is reported. A slower engine is not a stop (decisions 8 and 29: the budget changes the tiles, never the
    route); whether the tile's cap of 1 GiB rises on a device with room is the maintainer's, after the numbers.
49. **The fill is one object with its data, and its two routes are its extensions. Ruled** (Hans: "I saw some
    strange things in the code like derived types with no data and a single type-bound procedure, which is not
    something we typically do in SIMPLE", then the ruling). Replaces the drivers of decisions 40 and 43; the
    run-time polymorphism at the two seams stands. From decision 43 the first run built `eul_prob_block_driver`
    and `eul_prob_tile_driver` with no component and one procedure. The form is now section 2a's: the abstract
    `eul_prob_fill_base` in the table's module; `eul_prob_fill`, which extends it with the session's data and the
    stages; `eul_prob_fill_blocks` and `eul_prob_fill_tiles`, which extend that with `run` and their route's
    state. The two driver modules are deleted, and so are the contained procedures the first run wrote around the
    compiler's defect (decision 50). The reshape is of kind identical and is proven by Phase 7's gates again
    (section 6).
50. **A local `type(T), allocatable` scalar is not named in an OpenMP parallel or task construct. Ruled** (Hans,
    of the audit: "Do this task here"; of the gate's check: "Yes, add it"). The first run's finding A is a defect
    of gfortran (14.4, 15.3 and 16.2 checked on the Mac): the variable is copied for every thread, as if it were
    firstprivate, and what the construct writes to it is lost, at one thread too, whatever the `default` clause.
    `class(T), allocatable`, a component reached through another variable, a dummy, a pointer and a local with
    `target` or `save` are shared. `src/` and `production/` hold no such site at `b7533c070` (971 files, 46 local
    `type(T), allocatable` scalars, none named in a construct), nor does the first run's final tree. The fast
    gate's check `omp_allocatable` fails on one (`scripts/checks/omp_allocatable.py`, master `39093a283`), and
    `AI_notes/policies/test_environment_policy.md`, section 4.6, has the trap.

Taken at the read as defaults (decision 51 ruled since; decision 52 is the maintainer's to overturn before the
second run's launch):

51. **The first run is closed where it stopped; the second starts from master's head and ports the first run's
    tree. Ruled** (taken as a default at the read, from decisions 28 and 30; then Hans, 2026-12-08, after
    updating master: "I have just update the code in the main repo in ~/src/SIMPLE. We should make the next
    development from that starting point"). Section 7's rule was that master would leave
    `simple_eul_prob_tab.f90` alone until the read. Between the first run's launch and the second's preparation
    master took 17 commits (to `de354e3ec`): the whole library reformatted (`4112529e6`: indentation,
    declarations, imports and trailing comments by `scripts/align_fortran_decls.py`, held by the gate's check
    `decl_layout` and the formatter's own tests), the checks of `scripts/` moved behind
    `scripts/simple_check.py`, and the delivery of the particle finals. 1,007 files changed, all 28 of the first
    run's edited files among them, and its diff no longer applies (`git apply --check` of
    `review/full_after_3.diff` fails in 16 files). Of the 24 Fortran files the first run edited, the formatter
    applied to the base's text gives master's text for 3, master's text up to indentation for 9, and for 12
    master changed more than the format. Resuming the first run in its tree would gate the rework without
    master's checks and leave the whole merge for after it. So Phase 8 measures master's head (the base builds,
    the identity files, and the before-profile again, since the finals' delivery changed) and ports the first
    run's final tree onto it; the first run's directory is read only for the second (its tree, its diffs, its
    `scratch/keep`). The second run is Phases 8 and 9 and ends for the read (decision 28); the third is Phases 4
    and 5.
52. **The file table is the maintainer's. Default.** The first run added a row to its own table
    (`src/main/exec/simple_test_exec_class.f90`, five lines that route the test program `gpu_route`; the need
    was real) and widened two. A run adds and widens no row: a file its phase's rows do not name is a stop with
    the file and the reason (section 7). The rows for registration and routing files are written generously
    here. The run's fence reads the table from the maintainer's copy in the run's specification
    (`file_table.md`, made from this section at preparation), not from this note, so a row a session adds
    here allows nothing; a cell of the table names a file in backticks only where the row allows it.

Ruled after the read:

53. **The nightly tier runs the stand-in's matrix in a new library entry, `lib_polar_matching`. Ruled** (Hans,
    2026-12-08, asked whether to add the entry and raise the budget from 46 to 47: "Yes, new entry"). A test
    program of that name, wired as `lib_cart_align3D` is (its commander and suite table in
    `simple_commanders_test_class.f90`, its UI program, its route in `simple_test_exec_class.f90`), registered
    in `production/CMakeLists.txt` with the label `library`, 8 threads, `RUN_SERIAL` and a timeout of 3600 s;
    `SIMPLE_CTEST_BUDGET` goes from 46 to 47 (8 library entries), and
    `AI_notes/policies/test_environment_policy.md` gets the number, the tier's count and the entry's row. Its first
    suite is the matrix of section 6, `fill_tiles_matrix`, written in the fill's tester beside the fast gate's
    one case; it runs in every build, with or without MLX. It is the home also of later polar-matching tests
    too heavy for the fast gate. Not taken: a suite of an existing nightly entry (`lib_cart_align3D` is the
    nearest and is not about the polar route).

Defaults taken without a question (2026-12-08): the names of section 2a's modules, types, stages and drivers (at
the read: `eul_prob_fill_base`, `eul_prob_fill_blocks`, `eul_prob_fill_tiles`, the component `fill`, `set_fill`,
the suite `fill_tiles_matrix`);
`adopt_device`'s second argument; `set_fill_driver`; the abstract driver declared in the table's module. Earlier: the names `USE_MLX`, `--exclude-mlx`,
`SIMPLE_MLXF_SOURCE_DIR`, `.deps/mlx`, the repository's address and its branch `main`, the key's spelling `mlx`
and its three values,
`src/main/pftc/mlx/`, `scripts/check_mlx_seam.py`, `scripts/check_blas_binding.py`; the benchmark suite `mlx`;
the testers' names; the BENCH lines' wording; decision 29's split of a budget (half for a tile's arrays).

54. **The third run: measure, then the screen, then the record. Ruled** (Hans, 2026-12-09: "I would go for your
    recommendation"). Phase 10, then Phase 4, then Phase 5, in one unattended run on the M5 (`mlx_backend_c`),
    from the heads of both repositories as they are at its start (decision 30). Phase 10 comes first because the
    one real-data run of the GPU route (beta-galactosidase, seed 1) took 26 % off the fill's thread-seconds and
    nothing measurable off the wall time (272 and 292 s against 277 to 332 s): before more of the fill moves, the
    run says where a part's wall time goes on each route. Decision 3 stands: the screen first, the patch held.
    The read after Phase 4 is told what the screen can give: on the CPU route it is 14 % of the fill's
    thread-seconds and the searches 47 % (*measured*, `polar_shift_rows_and_patch_report.md`), so about 290 of
    the GPU route's 1,545 thread-seconds on that run (*derived* from those shares). A wall-time gain is not
    Phase 4's exit (decision 7).
55. **Phase 4 as the read and the review left it. Ruled with decision 54** (the first four); the last two are
    **defaults**.
    1. *No overlap.* A tile's submit evaluates what it submits (decision 48, the read's finding 4). Decision 37's
       trial of the next tile's rows during the host's refinement is not made in this run. A tile's order is:
       seeds on the host's threads; the rows submitted and collected; the pools on the host's threads; the
       screen submitted and collected; `keep` and `refine` on the host's threads.
    2. *Every kernel proven at the load.* The trial at the references' load (`pftc_rows_mlx%prove`) is joined by
       one of the screen's engine on a tile of zero particles, evaluated with a status. A refusal is a refused
       load: the CPU route under `mlx=auto`, a stop under `mlx=yes`. The route asks for custom kernels as it
       does now.
    3. *The budget before the upload.* The one-tile check of the load counts the larger of a rows tile and a
       screen tile at their least sizes. The screen's tile of pooled pairs is cut from the budget's tile
       (decision 29) and the capacity counts what the screen has in evaluation (decision 48's memory rule holds
       for both engines).
    4. *Ownership.* `submit_screen` and `collect_screen` go through the calculator's check that the device
       opened the tile against the references it holds now (`pftc_device%owns`, the tile's stamp).
    5. *Nothing for nothing.* A reference tile none of the tile's pooled pairs names is neither evaluated nor
       fetched, as for the rows.
    6. *Kinds agree.* A pair whose losses are not finite on the device is invalid as the host's rows make it;
       the screen's tester has such a pair.
    Where its tests run: the stand-in's screen through the port joins the matrix of `lib_polar_matching`; the
    device's screen joins `gpu_route` and suite `mlx`. The fast gate's entry `unit_pftc_align2D3D` gains a
    screen case only if it stays inside its bound (it is at 11.0 of 12 s); otherwise none.
56. **The Linux gate is run on the Dells from the maintainer's session. Ruled** (Hans, 2026-12-09: "You can use
    the dell and dell2 as you see fit"). An export of master's head, a Release build with `USE_MLX=OFF` and the
    fast gate, on dell, at each read before a commit. The run on the M5 still records it as open.
57. **The Blackwell visit is the maintainer's, from this note, beside the run. Ruled** (Hans, 2026-12-09:
    "Please, instruct me what you want me to run on the Blackwell"). It gates no phase of the third run. What
    it gates: `mlx=auto` taking the GPU on an NVIDIA node is not recommended to a user before the visit's
    steps 1 to 5 pass there, and the policy page of Phase 5 says which of them have.
58. **Repository rules the third run meets that the first two did not. Default.** Comments cite no document
    (`simple_check.py comment_refs`, in the gate); the declaration layout as the formatter has it since
    `8a9cb7f03`; no module variable; no type without data. The file table's rows are widened for Phase 4 by
    this session (decision 52 stands for the run).

## 4. Not in this plan

- The projector's gather, the reconstructor and the PCG solve, the Cartesian and continuous refinements, the 2D
  and neighbourhood tables, the classic strategies, the students' fills (they call `fill_tab_range` and stay on
  the CPU route: the key is not theirs).
- The seeded path (`shift_sigma = 0`, the banks), `prob_post_diag`, the device's Fourier-Bessel maps, the patch
  on the disk (1.10 in the toy, below 1.30).
- A device state that outlives an iteration (a persistent GPU worker). Phase 2 measures what a part's start-up
  costs; what to do about it is a later plan.
- Loading MLX lazily, so that a build with MLX starts on a Linux node without NVIDIA's driver. Whether it
  starts there is on the work site's list (decision 26); what to do if it does not is a later plan.
- A fall-back in the middle of a step (decision 22): a failure after a block has started stops the part.
- A CPU patch: measured and dropped by `polar_shift_rows_and_patch.md`.
- A CPU and GPU overlap beyond the tile pipeline of decision 19.
- Any change to the CPU route's results or to its kernels. Phase 7 moves the fill's lines and changes neither.
- The neighbourhood and 2D tables' fills: they keep their shape.
- Any toy or oracle; any edit in mlx-fortran. A library defect or a missing procedure is written under "For
  mlx-fortran" in the report.
- NVIDIA runs, a CI job with MLX, any default.
- Resuming the first run in its tree, or fetching its diff into master as it is (decision 51).
- A variable in the environment as the way to full-precision products (decision 45).
- Out of bounds: `~/data`, the triage's `keep/` folders, the maintainer's checkouts of both repositories and
  their builds.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | builds kept; section 6's base numbers and the before-profile recorded before any edit |
| 7 | identical (the fill's lines moved into a session) | fast gate; `unit_pftc_align2D3D`; `suite=fills` identity files byte for byte against Phase 0's; `test=identity` of `simulated_workflow_6vxx` at one thread; the team's stress and the timing rule of section 6 |
| 1 | identical (build only) | fast gate on an OFF and an ON build, Debug and Release, no new warning; the OFF build links nothing of MLX; the BLAS check with its plant; the installed prefix runs |
| 2 | identical with the key off; no route yet with it on | fast gate, both builds; `unit_pftc_align2D3D`; `suite=fills` identity files byte for byte against the base's; `test=identity` of `simulated_workflow_6vxx` at one thread; zero library calls with the key off |
| 3 | result-changing with the key on (float32-close rows; draws that change at the rate of the host's own two kernels) | the same with the key off; the stand-in's identity (section 6); section 6's dense acceptance, repeatability and thread identity with the key on. Stopped in the first run; judged at Phase 9's end |
| 8 | measurement, then identical (the first run's tree ported to master's head) | the base's builds, identity files and before-profile recorded before the port; after it the fast gate in the three trees with master's checks (`decl_layout`, `omp_allocatable`) and the seam check as a check of `scripts/checks/`; with the key off the `suite=fills` files and the 6vxx identity against this base, and zero library calls |
| 9 | identical with the key off (the fill reshaped, the gate split); result-changing with the key on (the engine's own product, what a tile has in evaluation) | Phase 7's three items against Phase 8's base; the stand-in's matrix; the key-off identity; the fast gate's entry within its bound; section 6's dense acceptance with decision 44's rule, the memory rule and the product's bar; Phase 3's exit |
| 10 | measurement | the three trees and their gates on the base; the before-profile at this base; the ten `mlx=yes` runs a set under section 6's verdict; the wall account written |
| 4 | result-changing with the key on (the screen) | the same with the key off; section 6's screen acceptance; the real-data profile |
| 5 | docs | fast gate |
| 6 (held) | result-changing with the key on (the window's searches) | Phase 4's gates; decision 27 |

## 6. Acceptance

The fill reshaped (Phase 7 against Phase 0's base build from the same tree; again in Phase 9, for decision 49,
against Phase 8's base and the two numbers Phase 8 writes):

- Identity: the `suite=fills` identity files byte for byte, every route of the suite, and `test=identity` of
  `simulated_workflow_6vxx` at one thread. An item that cannot be made identical is restored and recorded; never
  rerun until it passes.
- The team: `suite=fills` twenty times at the machine's full team, every run's entries the one-thread entries
  (the suite's own comparison), since the parallel region moves.
- No slower. The rule is frozen now, its number at Phase 0: on beta-galactosidase, seed 1, 3 parts of 10
  threads, the fill's thread-seconds (seed, score, refine) and its region's wall time, summed over the run from
  `BENCH/REFINE3D_BENCH_PART*.txt`, are each at most the larger of the base's two runs plus the difference of
  those two runs (*measured* spread; the form of the rule is guessed). Two runs of the reshaped build,
  interleaved with nothing else on the machine; both must pass.

The tile fill on the stand-in (from Phase 3 on; every build): the dense table of the map path from the tile fill
with the stand-in device equals the block fill's byte for byte, at tile capacities of 1, 7 and a whole half, at
one, two and four states, at one thread and at a team of four. A tile opened against stale references stops. In
Phase 4 the same with the screen through the port. Where it runs (decision 47): one case in the fast gate
(capacity 7, two states, the tile fill at a team of four against the block fill at one thread) with the
stale-tile stop; the whole matrix in the nightly entry `lib_polar_matching` (decision 53), which the run starts
at every phase's exit in each of its trees. The fast gate's
entry `unit_pftc_align2D3D` takes at most 12 s in the Release trees and 40 s in Debug on the M5 (*derived*: the
base's 9.6 s and 31 s plus a quarter; frozen 2026-12-08).

Dense rows, the device against `score_block_posterior` on the same blocks (the benchmark's cases of 1,000 and
2,500 directions, one, two and four states; both halves):

- The row minima, and the drawn distances where the drawn rotation is the same: the largest difference of a
  particle's row, relative to the row's largest distance, at most 2e-6. *Derived*: the toy measured 6.16e-7 for
  the device against a double-precision oracle on 64,000 pairs at SIMPLE's sizes (its bound 1.45e-6), and here
  two single-precision routes are compared; guessed for SIMPLE; frozen now; a failure is a diagnosis. Reported
  beside it: the cells outside the port note's proposed `abs(dev - host) <= 1e-6 + 1e-6*abs(host)`.
- Changed draws (decision 44; the bound of 1e-5 on a changed draw's distance from a boundary of the host's
  distribution is withdrawn: the host's own two kernels break it). On each case and half the pairs whose drawn
  rotation differs from the block kernel's are at most twice the control's count plus two, and at most 10 in
  10,000 pairs; the control is the per-pair kernel (`gen_posterior_val`) against the block kernel on the same
  pairs, keys and temperatures. (*Measured* in the first run: the ratio 0.83 to 1.22, the rate 2.9 to 3.8 in
  10,000; the factor, the cap and the two *guessed*; frozen 2026-12-08.)
- Invalid rows and entries agree in kind.
- Repeatability: two runs on fixed inputs, seed and tiles give the same bytes.
- Thread identity: the MLX route's table at one thread and at the team is the same, byte for byte. Whether a
  pair's row depends on the tile it is in is measured on its own (the same pairs in tiles of two sizes); a
  dependence stops the run for a ruling.
- No variable (decision 45): every item here is run with `MLX_ENABLE_TF32` unset. The engine's own product is
  kept when these items pass so and the suite's device time a pair is at most 2.0 times the matrix-product
  form's, both timed in one session (*guessed*; frozen 2026-12-08; the first run's matrix-product form took 0.19
  to 0.25 µs a pair, the block kernel 0.85 to 0.88).
- Memory (decision 48): over the suite's cases, and over the real-data run's parts, MLX's peak memory less the
  resident references is at most the budget's tile (*derived* from decision 29; frozen 2026-12-08; the first
  run's peak was 3.1 GB on average and 7.7 GB at most against a tile of 1.0 GiB).

The screen, the device's rows on the benchmark's particles at the real data's pool:

- Against the reference of decision 20: every cell within 2e-6 in the measure above (guessed; frozen now), and
  the widths within 1e-3 px (guessed; frozen now).
- Against the maps at the rotations the two forms share: every cell within 1e-4 of the row's loss (as
  `polar_shift_rows_and_patch.md` froze it; the toy measured 1e-6, SIMPLE's CPU rows 4.8e-7).
- What the refinement ends with, the same searches after either route's screen: the pairs whose final loss is
  worse under the device's rows less those where it is better than under the CPU route's rows, beyond 0.01 of a
  log-probability, stays within twice the root of their sum plus one (the toy's rule, as that plan froze it; the
  reference was the maps when this was frozen, and is the CPU rows since they became production's screen).
- One, two and four states.

Real data (beta-galactosidase and streptavidin, 3 parts of 10 threads, seeds 1 to 10 and the commands of the
frozen set's `scripts/run_real.sh`, changed only in the executables' path and the layout):

- The before-profile: the ten seeds of `solve3D` at the base on the CPU route, and seed 1 once more (does the
  CPU route repeat at a fixed seed in this layout?). The control: that profile against the set's ten runs at
  `603c44490` (`runs.tsv`), which says how far two CPU profiles lie apart. A run that starts from another base
  makes the profile again at its base (Phase 8, decision 51) and is judged against its own; the distance of the
  two profiles is reported.
- The verdict, pre-registered: the median final FSC resolution (0.143) of the ten `mlx=yes` runs lies inside the
  before-profile's range, and at most one of the ten lies outside that range widened by one Fourier shell on
  either side (guessed; frozen now).
- Reported, not gated (the maintainer's read): the final maps of both routes, their correlation over the whole
  map and within the mask, and the FSC at 0.5; decision 4's count by iteration, with the count between the two
  CPU runs of seed 1 as the null; the pool, the maps' kinds and the searches a particle by iteration.

Reported, not gated (decisions 7 and 8), on the M5 with nothing else on the GPU, every timing started with `env
-u MallocNanoZone`, the two routes interleaved, with an A-A pair for the spread:

- the table step's elapsed and thread-seconds by stage and iteration from `BENCH/REFINE3D_BENCH_PART*.txt`, and
  the whole wall time from go to the last part's exit, at 1 part of 10 threads, 3 of 10 and 6 of 5;
- a part's start-up on the GPU (MLX's start, the kernels' compilation, the reference tiles) in seconds, and its
  share of the part's wall time;
- the bytes sent and fetched per part per iteration by kind (reference terms, particle terms, pooled pairs,
  variates; dense results, screen results);
- MLX's peak memory and the process's footprint per part, and their sum over the parts;
- decision 29's budget a part, the tiles it gave, and MLX's cache at each stage's end.

The wall account (Phase 10; reported, not gated). On beta-galactosidase, seed 1, 3 parts of 10 threads, each
route twice, the routes interleaved: for every iteration the wall time from the master's go to the last part's
exit and to the iteration's end, and inside a part, from its bench record, its start (the process to the first
particle read, with the GPU's start-up of section 6 apart), the particles' read and memo, the fill's region by
stage (seed, score, pool, screen, keep, refine), the partial reconstruction, and the rest. Beside it the master's
own steps an iteration. One table a route, summed over the run, and one paragraph that answers: of the 52 s the
fill's region lost on the GPU route in the second run, how many seconds left the iteration's wall time, and what
holds the rest. No number here is a floor.

## 7. Common rules and stop conditions

No new parameter beyond decision 15's, and that one only when ruled. No floor or tolerance relaxed; a failed
tolerance is a diagnosis. Fix as you go inside the phase's rows; the file table is the maintainer's, and a run
adds and widens no row (decision 52). No library call from inside a
parallel region; no allocation in a threaded loop. One thread for every identity comparison. Before and after
builds from one snapshot of the tree. The run exports both repositories by `git archive` into its scratch and
never uses the maintainer's checkouts or builds; real data is copied into the scratch and remapped with
`~/data/mac_project.sh` first. A phase that may remove what it builds (Phase 6) saves the phase-start text of
every file it touches before its first edit. Never more than five PCG iterations. The run never commits.
Sync: the run does not follow SIMPLE's `master` after its start; the maintainer merges at the read, and
`simple_eul_prob_tab.f90` is not edited on `master` meanwhile (if it is, Phase 7's identity gates are run again
on the merge before a commit). Master did move under the first run (2026-12-08; decision 51, Phase 8). The second
run reads the first run's directory (`~/agent_runs/mlx_backend_a`) and writes nothing there. Every run of the MLX
route is started with `env -u MLX_ENABLE_TF32`; no code of SIMPLE sets a variable for MLX (decision 45).

Stops: a file outside the table; a piece of section 2a the code contradicts (a device module that needs a host
class, a scoring routine that needs the route, a stage, a fill or the table that needs a route test, the
fill and its two routes not buildable beside the table with the abstract port in the table's module, a type
of the fill without data other than that port, the table and its fill as two arguments of one call): stop for
a ruling, with what was found; a file the phase's rows do not name (decision 52); in the port, a file where
master's change and the first run's cannot both be kept (the file and both texts reported), or the ported tree
not identical to its base with the key off after diagnosis; the engine's own product outside its bar (decision
45: the request for mlx-fortran written, the GPU refused on the M5 meanwhile); the memory rule failing after the
rework; the fast gate's entry over its bound after diagnosis; the reshaped fill not identical or
not within the timing rule after diagnosis (the fill restored, the numbers kept); the OFF build fetching,
compiling or linking anything of MLX; the key off not byte-identical to the base after diagnosis; a library
call counted with the key off; thread identity failing on the MLX route, or a row that depends on its tile; a
section 6 tolerance failing after diagnosis; the real-data verdict failing (reported with its numbers for the
read); a part that cannot open the GPU on the M5; a need to edit mlx-fortran for which the seam's files have no
workaround; a kernel of the screen's engine refused at the load on the M5 (decision 55); the dense rows'
verdict of Phase 10 failing (reported with its numbers; Phase 4 does not start); a real-data base run making no shift map (no `fill disk maps` or `fill window maps` counted); a write
under `~/data` or a `keep/` folder; another job on the GPU during a timing.
Not stops: the MLX route slower than the CPU route in a layout; a part's start-up or memory larger than hoped
(inside decision 48's rule); the engine slower once a tile's evaluation is bounded;
the patch below its bar. Each is recorded with its numbers.
Gates no ruling may waive: the fast gate after every edit; the OFF build and its gate at every phase's exit; the
key-off identity of Phases 7 to 9 and 2 to 4; the stand-in's identity from Phase 3 on (the matrix at every
phase's exit); the seam check from Phase 2 on; master's checks `decl_layout` and `omp_allocatable` from Phase 8
on, and `comment_refs` from Phase 10 on; the MLX route run with `MLX_ENABLE_TF32` unset; thread identity on the MLX route; the before-profile before any
result-changing phase is judged; an OFF build with its fast gate on x86 Linux before a commit (the run on the M5
records it as open).

## 8. Phases

Order: the first run was Phases 0, 7, 2 and 3, in that order, and stopped in Phase 3; the second is Phases 8 and
9 and ends for the read; the third is 10, 4 and 5 (decision 54). Phases 7, 2 and 3 are written below as the first run carried them
out: where they say driver, Phase 9 makes it the fill's route (decision 49), and where they name a check script
of `scripts/`, Phase 8 makes it a check of `scripts/checks/`.

- **Phase 0, the base and the premises.** Release and Debug builds of the base and the fast gate, twice;
  `unit_pftc_align2D3D`; `polar_matching_bench` with `suite=fills`, `suite=rows` and `suite=block_prod`;
  `test=identity` of `simulated_workflow_6vxx`. mlx-fortran exported at the head of its `main`: its
  `scripts/check_fetched.sh` passes on this machine with Homebrew's mlx-c. The section "What the code check
  found" re-read at the commit the run starts from, each line confirmed or corrected in Progress. The toy's
  device rows (`mlxf_toy_polarft_workspace_shiftrows` and its glue) read against `simple_polarft_shiftrows.f90`,
  every difference of definition listed (decision 18) before any transcription. The real data
  copied and remapped; the before-profile of section 6, with the fill's records by stage and iteration and the
  whole wall times.
  Exit: the commits built from recorded (SIMPLE's, mlx-fortran's), with MLX's and mlx-c's versions and the
  compilers; the before-profile and its control written; both sets' base runs count shift maps; the base's
  `suite=fills` identity files kept; the two numbers of Phase 7's timing rule written from the two runs of seed 1.
- **Phase 7, the fill as a session** (run second: numbered 7 because phases are not renumbered and the run's
  controller takes whole numbers)**.** Decisions 40 and 43 and section 2a's table of stages: the module
  `simple_eul_prob_fill.f90` with `eul_prob_fill` (`new`, the stages, `kill`); the abstract driver and the
  table's component with `set_fill_driver` in `simple_eul_prob_tab.f90`; the block driver in its module; the
  default driver's allocation in the submodule `simple_eul_prob_tab_fill.f90`; `fill_tab_range` the one
  dispatched call; the contained procedures gone from `simple_eul_prob_tab.f90`. No GPU name, no device, no
  tile driver, no new key. The session is declared allocatable where it is
  used (compile-time policy). The `simple-main-strategies-probabilistic` guide's lines that name the fill's
  place are listed for the maintainer, not edited.
  Exit: section 6's three items for the reshaped fill; `fill_tab_range` has no contained procedure and
  `simple_eul_prob_tab.f90` none of the fill's; every stage of the table exists under its name; a table made by
  `new_pipeline` holds the block driver; Release and Debug
  build without a new warning; the fast gate.
- **Phase 1, the build.** Decisions 9 to 14: the option, the clone that follows `main` and the local source,
  the configure-time build, the refresh at each `make`, the summary's line,
  the source filter (nothing to filter yet), the BLAS exception and its check, the run path.
  Exit: with the option off, a build from scratch leaves no `.deps/mlx`, and `otool -L` of
  `simple_private_exec` names no `libmlx`; with it on, the library is built once with SIMPLE's compilers and
  found in its prefix alone, `otool -L` names Homebrew's `libmlxc`, and a second build tree builds nothing of
  the library; the configure names the commit built and the mlx-c taken; with `SIMPLE_MLXF_SOURCE_DIR`, `recompile.sh`
  after an edit of one library source rebuilds the library and what depends on it in SIMPLE, and after no edit
  rebuilds nothing; without a network a clone that exists is built with a warning, and with neither the
  configure stops with the banner; the BLAS check passes on the ON build and fails on its plant; an installed
  prefix runs with the build tree moved aside; the library's configure, build and install times recorded.
- **Phase 2, the key, the route and the port.** The key with its three values through the chain
  (`simple_parameters.f90`, the parse, the consistency check, the UI of `refine3D` and `solve3D`), with no
  logical beside it (decision 32); how `solve3D`'s key reaches its stages and the parts' scripts, checked;
  decision 21's line, and beside it where a part's `TMPDIR` goes when MLX compiles a graph for its CPU device
  (Progress, 2026-12-08: a host whose `/tmp` refuses shared objects). The general classes of decision 17 without
  the workspace: the route as a function of the
  key, the build and whether a GPU is usable (`gpu_usable`'s four checked calls, decision 22); decision 29's
  budget, logged; the traffic. The port (`simple_pftc_device.f90`), the factory, and in `polarft_calc` the
  component, `adopt_device`, `on_device`, the load at `memoize_refs` and the release in `kill`; `adopt_device` after `memoize_refs` stops. In
  `src/main/pftc/mlx/` the device and its resident references (uploaded with `mlx_from_checked`); `open_tile`
  and the engines wait for Phase 3. In the matcher's pass: the part's look at its node, the route, the factory
  and the adoption (one routine beside `prep_sigmas_objfun`, decision 41), the route's line in the log and in the
  BENCH record. The stand-in fixture with its resident half.
  `scripts/check_mlx_seam.py` with section 2a's rules, each with a planted violation shown to fail: `USE_MLX`
  only in factories and in `src/main/mlx/`'s glue; `use mlxf` only in `mlx/` folders and that glue; a device
  folder imported only by its class's factory and its own testers; a device module importing no host class; the
  port importing kinds only; no name ending in `_mlx` in a host file. The library's installed checker of handle
  lifetimes (`share/mlxf/check_consumer.py`) on the device files in an ON build. The CTest entry of decision 23.
  Testers: the route's table for every key, build and node; `mlx=auto` taking the CPU route and saying so when
  the look is made to find no GPU; adopt, load and kill twice with MLX's active memory back at its start; a
  refused upload (a memory limit below the tiles, or tiles beyond the allocator's maximum buffer) leaving the
  calculator without a device under `auto` and stopping under `yes`; the same lifecycle on the stand-in.
  Exit: section 5's gates; in an OFF build `mlx=yes` refused with its message and `mlx=auto` on the CPU route
  with the base's bytes; a part's start-up measured on beta-galactosidase's references at the three layouts;
  the bytes of the reference tiles counted.
- **Phase 3, the tile driver and the dense rows on the device.** In this order. First the host's side: the
  calculator's tile calls (`simple_polarft_tiles.f90`), the stand-in's tile, and the tile driver
  (`eul_prob_tile_driver`) with the screen still a host stage, given to the table by the pass where the
  calculator holds a device; exit of this half: the stand-in's identity of section 6. Then the device's
  side: `pftc_tile_mlx` and the rows' engine (`score_block_posterior`'s device form with the row minima); the
  route and the driver named in the log and in the fill's BENCH lines; suite `mlx` of `polar_matching_bench`
  and a tester in `unit_pftc_align2D3D`.
  Exit: the stand-in's identity; section 6's dense acceptance; one `solve3D` of beta-galactosidase with the key
  on runs to its end at 3 parts of 10 threads; the bytes per part per iteration recorded; `git diff` of the CPU
  kernels' submodules against the run's start is empty. The toy gained 2 % here: the phase proves the seam and
  is not judged by its speed. The first run ends here with a short report for the read (what was learned, the
  deviations, the open items, the commits built from); the full report is Phase 5's.
- **Phase 8, the base again and the port** (the second run's first phase; decision 51). The run's copy is
  master's head, mlx-fortran its `main`'s head, both recorded. On the base, before any edit: Release with MLX,
  Release without and Debug, the fast gate on each (twice on the Release trees) with the time of
  `unit_pftc_align2D3D` in it; `suite=fills` at one thread for the sixteen identity files, from an instrumented
  copy with the first run's patch (`scratch/keep/patches/fill_identity_dump.patch` there), as Phase 0 did;
  `test=identity` of `simulated_workflow_6vxx` at one thread, base against base; the before-profile of section 6
  again (both sets, seeds 1 to 10, beta-galactosidase's seed 1 twice), its distance from the first run's
  profile, and from its two runs of seed 1 the two numbers of the timing rule. The routines the first run's
  diff touches are re-read at this base; "What the code check found" is not. Then the port of the first run's
  final tree (`~/agent_runs/mlx_backend_a/repo` and `review/full_after_3.diff`, read only). Master changed every
  file the first run edited, most of them only in format (decision 51 has the counts), so no file is taken as
  it is. For each edited file the first run's own change (the base `b7533c070` against its text) is applied to
  master's file with white space ignored, then master's formatter is run on the result
  (`scripts/align_fortran_decls.py`, with `--indent` where findent is on the path); where master changed more
  than the format, both changes are read and kept. A new file of the first run is copied and formatted. What
  the formatter cannot do without findent (the indentation of the lines the first run added) follows the lines
  around them and is listed in the report. The seam check
  becomes `scripts/checks/mlx_seam.py`, a check of the gate's list in `scripts/simple_check.py` that tests its
  own plants at every run, as `omp_allocatable` does; the library's checker of handle lifetimes keeps its lines
  in `scripts/run_fast_gate.sh`, since it reads the build tree. This note is master's, not the run's copy; the
  short report comes over as it is. The port changes no behaviour: decisions 44 to 49 are Phase 9's, the first
  run's `setenv` and job-script line included.
  Exit: both commits, MLX's and mlx-c's versions and the compilers recorded; the base's identity files,
  before-profile and timing numbers kept; every file the first run changed or added (52) accounted for in
  Progress as taken, merged or dropped with the reason; Release, Release without MLX and Debug build without a
  new warning and pass the fast gate, `decl_layout` and `omp_allocatable` included, and the formatter in check
  mode passes on every Fortran file the port added (the gate's check reads tracked files only); with the key off the
  `suite=fills` files and the 6vxx identity are this base's byte for byte and every part record says zero
  library calls; the stand-in's matrix passes as the first run left it; `git diff` of the CPU kernels'
  submodules against this base is empty.
- **Phase 9, the rework after the read** (decisions 44 to 50). Six steps in this order, each gated before the
  next.
  1. *The fill reshaped* (decision 49, section 2a). `eul_prob_fill_base` in the table's module with the
     component `fill` and `set_fill`; `eul_prob_fill` extends it and keeps the stages; `eul_prob_fill_blocks` and
     `eul_prob_fill_tiles`, in modules of their names, take the two drivers' `run`, the driver's locals becoming
     components; the two driver modules deleted; the loops call the stages on `self`; `fill_tab_range` without
     the overlap. Lines are moved, not rewritten. Gate: Phase 7's three items against Phase 8's base and numbers
     (the identity files, the team's twenty runs, the timing rule in two runs); the 6vxx identity; the
     stand-in's matrix.
  2. *The gate split* (decisions 47 and 53). `fill_tiles` keeps the one case and the stale-tile stop; the matrix
     becomes the suite `fill_tiles_matrix` of the new library entry `lib_polar_matching` (the test program, its
     UI program and route, the CTest entry, the budget at 47, the policy's number and row). Gate: the fast
     gate's entry within its bound in the three trees; `test=lib_polar_matching` passes in the three trees and
     its time is recorded; the registry check and the budget's count pass.
  3. *The draws' rule* (decisions 44 and 46). The tester `polar_device` and the suite `mlx` assert the rate rule
     against the control and no longer the boundary's distance; `block_kernel_row` is deleted with its
     interface.
  4. *No variable* (decision 45). `write_gpu_exports`, its call and its tester's case removed; the `setenv`
     interface and call removed; the product check a line of the device's description. The engine's own product
     (A), the seam check's rule against the library's matrix product in device folders with its plant, and A
     timed against the matrix-product form in one session of the suite. Outside its bar: decision 45's B, a stop.
  5. *What a tile has in evaluation* (decision 48). The products in evaluation bounded by what the capacity
     counted; `transient_bytes` corrected; the memory rule asserted in the suite and in the real-data run's
     summary; the suite's time a pair before and after.
  6. *Phase 3's exit, again.* Section 6's dense acceptance on the suite's twelve half-cases; one `solve3D
     mlx=yes` of beta-galactosidase, seed 1, 3 parts of 10 threads, run to its end; the bytes and the memory a
     part an iteration; the short report rewritten for the read.
  Exit: each step's gate, and section 5's; no line of `src`, `production` or `scripts` sets a variable in the
  environment for MLX (`rg -i 'MLX_ENABLE_TF32|setenv|putenv'` read, every hit explained); no type of the fill
  without a component but `eul_prob_fill_base`, and no module of the two drivers; `block_kernel_row` gone, and
  nothing the phase made public is public for a test alone (the probe of skill `simple-dead-code`); `git diff`
  of the CPU kernels' submodules against Phase 8's base empty; the three trees build without a new warning and
  pass the fast gate. The second run ends here for the read; the Linux gate of the build without MLX is still
  open and is named in the report's first paragraph.
- **Phase 10, the base and the GPU route as it stands** (the third run's first phase; decision 54). No edit of
  `src`, `production`, `scripts` or `cmake`. The run's copy is master's head, mlx-fortran its `main`'s head, both
  recorded with MLX's and mlx-c's versions and the compilers. On it: Release with MLX, Release without and
  Debug, the fast gate on each (twice on the Release trees), `test=gpu_route` under `mlx=auto` and `mlx=yes`
  and `test=lib_polar_matching` in the three trees (in the tree without MLX the first says the CPU route and
  the second refuses); suite `mlx` of `polar_matching_bench` at its twelve half-cases with section 6's dense
  acceptance read again; `suite=fills` at one thread for the identity files, from an instrumented copy as Phase
  8 made them; `test=identity` of `simulated_workflow_6vxx` at one thread, base against base. The
  before-profile of section 6 at this base (both sets, seeds 1 to 10 on the CPU route, beta-galactosidase's
  seed 1 twice), its distance from the second run's, and the timing rule's two numbers. Then the GPU route as it
  is: the ten seeds a set with `mlx=yes`, judged by section 6's verdict as the dense rows' verdict; decision 4's
  count is not read yet (the widths are the host's until Phase 4). Then section 6's wall account, and its
  reported timings at 1 part of 10 threads, 3 of 10 and 6 of 5 for the route as it stands.
  Exit: both commits and the versions recorded; the three trees build without a warning and pass their gates
  and the two test programs; the identity files, the before-profile and the timing numbers kept under
  `scratch/keep`; the dense rows' verdict written with its twenty runs' resolutions (a failure is a stop); the
  wall account's two tables and its paragraph in Progress.
- **Phase 4, the screen as rows on the device** (the third run, after Phase 9's read)**.** The screen's engine (`simple_pftc_screen_mlx.f90`) with SIMPLE's
  definition (decision 18), the tile's `submit_screen` and `collect_screen`, the calculator's two tile calls and
  the stand-in's; in the tile fill the screen moves from the host's threads to the device: the pooled pairs of a
  tile sent, the modes and widths fetched, the cutoff replayed on the host by the stage `keep`; decision 37's
  overlap tried; the screen's tiles and the cache by decision 29; the
  benchmark's and the tester's screen cases with the reference of decision 20.
  Amended by decision 55 (2026-12-09), which this text yields to: no overlap is tried; the screen's engine is
  proven at the load and counted in the load's one-tile check; the two screen calls pass the ownership check;
  a reference tile no pooled pair names is skipped; a pair without a finite loss is invalid. The engine is a
  device file of the class (`src/main/pftc/mlx/`), imported by the device alone; the fill's tile route calls
  the calculator's two screen calls and no device name; the host's stage `screen` stays the block route's and
  the stand-in's reference. The comparison base is Phase 10's.
  Exit: the stand-in's identity with the screen through the port; section 6's screen acceptance; the ten
  `mlx=yes` runs a set and the verdict against Phase 10's before-profile; decision 4's count; the
  timings, start-up, bytes and memory of section 6, and the wall account again with the screen on the device;
  with the key off the `suite=fills` files and the 6vxx identity are Phase 10's byte for byte, every part
  record says zero library calls and the fill is within the timing rule's two numbers of Phase 10; `git diff` of the CPU kernels' submodules against Phase 10's base shows at
  most a constant that left `simple_polarft_shiftrows.f90` for the calculator's constants;
  the three trees build without a new warning and pass the fast gate, `gpu_route` and `lib_polar_matching`.
- **Phase 5, the record for the read.** `AI_notes/policies/mlx_backend_policy.md` (the contract as the living
  description, the build, the key, the seam's rules and checks); the test policy's and the installation page's
  additions; the report, in the how-to's order, with "For mlx-fortran" (the ledger of transferred files, library
  findings) and the work site's list of decision 26.
  Exit: the report written; the index row updated. The run ends here, and the read is the maintainer's.
- **Phase 6, the patch on the window** (held: on the maintainer's word after the read). The resident rings and
  the rows about a cell from the toy (`_grad`, `_cellrows`, `mlxf_toy_polarft_grad_mlx`) as a third engine and
  two more tile calls, the stage `refine` on the device for the window's searches of a tile, in patches of 64;
  the disk's searches on the host as today. Its files are named when the phase is released.
  Exit: Phase 4's gates; decision 27's verdict from real data; below the bar, the phase-start text restored and
  the numbers kept.

### File table

| File | What | Phases |
| --- | --- | --- |
| `CMakeLists.txt` | the option and its default, the summary's line | 1 |
| `compile_*.sh` (the seven) | `--exclude-mlx` | 1 |
| `README.md`, `docs/installation.md` | the requirement and the option (the rest of the page in 5) | 1, 5 |
| `cmake/MLXF.cmake` (new), `cmake/Dependencies.cmake` | the clone or the local source, the configure-time build, the refresh at each `make`, the package, the banners | 1 |
| `cmake/CompilerConfig.cmake` | the run path, if needed | 1 |
| `src/CMakeLists.txt` | the classes' device folders (mlx under a class's folder) left out with the option off; the general folder of src/main is not | 1, 2, 8, 9 |
| `production/CMakeLists.txt` | the CTest entry `mlx` and the budget (decision 23); the library entry `lib_polar_matching` and the budget at 47 (9, decision 53) | 2, 8, 9 |
| `scripts/run_fast_gate.sh` | the library's checker of handle lifetimes on the device files (it reads the build tree); the checks themselves are the check entry point's (simple_check.py) since master `c0f46361f` | 1, 2, 8 |
| `scripts/checks/blas_binding.py` | new: decision 13's check, a check of the entry point run on a build (planned as a script check_blas_binding of scripts; waits for Linux) | 1 |
| `scripts/check_mlx_seam.py` | new in the first run: decision 16's check; a check of the checks folder from Phase 8 on (the next row) | 2 |
| `scripts/checks/mlx_seam.py`, `scripts/simple_check.py` | the seam check as a check of the gate's list (the first run wrote it as the script of the row above, which the port does not take); decision 45's rule against the library's matrix product in device folders; the screen's engine among the device files and its plant, if the check names files (4) | 8, 9, 4 |
| `AI_notes/policies/blas_policy.md` | the exception | 1 |
| `src/main/params/simple_parameters.f90`, `simple_parameters_parse.f90`, `simple_parameters_phases.f90` | the key's three values, the refusal | 2, 8 |
| `src/main/ui/simple_ui_params_common.f90`, `src/main/ui/simple/simple_ui_refine3D.f90`, `simple_ui_solve3D.f90` | the key's UI | 2, 8 |
| `scripts/simple_args_generator.pl` | the accepted keys, if needed | 2 |
| `src/utils/qsys/simple_qsys_ctrl.f90` | decision 21's line (2), ported (8) and removed with its tester's case by decision 45 (9) | 2, 8, 9 |
| `src/main/mlx/mlx.inf` | new: the general controllers' folder (decision 16) | 1 |
| `src/main/mlx/simple_gpu_device.f90` | new: the look at the node, its calls into the library folded in under `USE_MLX` (decision 17; Progress 2026-12-09); used by `info_machine` in 1 and by a part's look at its node in 2; the product check in 3; the `setenv` removed and the check a line of the description in 9 (decision 45) | 1, 2, 3, 8, 9 |
| `src/main/mlx/simple_compute_route.f90` | new: the route (decision 17); what it reads of the node's look once the product check refuses nothing (9, decision 45) | 2, 8, 9 |
| `src/main/mlx/simple_gpu_budget.f90` | new: the budget; it computes and has no glue (the device sets the cache's cap, Progress 2026-12-09) (decisions 17 and 29) | 2, 3, 4, 8, 9 |
| `src/main/mlx/simple_gpu_traffic.f90` | new: the traffic; it stores and reports and has no glue (the device and its tiles record the library's memory figures in it, Progress 2026-12-09) (decision 17) | 2, 3, 4, 8, 9 |
| `src/defs/simple_defs_pftc.f90` | new: the calculator's constants that host and device code share (the references' halves, the invalid distance, the bound below which a distance is valid, the distances' ceiling); `EXP_NEG_XCUT` and `GIB` are in the core definitions module (Progress 2026-12-09); a constant of the host's screen rows that the device's screen shares (4, if needed) | after 9, 4 |
| `src/utils/text/simple_string_utils.f90` | `bytes2str`, a byte count in GiB for the logs | 1 |
| `src/fileio/simple_posix.c`, `src/fileio/simple_syslib.f90` | the node's processor (`simple_cpu_info`, `get_cpu_info`) for `info_machine` | 1 |
| `src/main/ui/simple/simple_ui_print.f90`, `src/main/exec/simple_exec_print.f90`, `src/main/commanders/simple/simple_commanders_checks.f90` | the program `info_machine` | 1 |
| `src/main/mlx/simple_compute_route_tester.f90`, `simple_gpu_traffic_tester.f90` | new: the testers of the route's table and of the counters | 2, 8, 9 |
| `src/main/pftc/simple_pftc_device.f90` | new: the port (section 2a) | 2, 3, 4, 8, 9 |
| `src/main/pftc/simple_pftc_device_factory.f90` | new: the factory, the class's only test of the build option | 2, 8 |
| `src/main/pftc/simple_polarft_calc.f90` | the component and the interfaces of the lifecycle and tile calls; `block_kernel_row` removed in 9 (decision 46) | 2, 3, 4, 8, 9 |
| `src/main/pftc/simple_polarft_core.f90`, `simple_polarft_memo.f90` | the lifecycle points: adoption and release; the load at the references' memo | 2, 8 |
| `src/main/pftc/simple_polarft_tiles.f90` | new: the calculator's tile calls | 3, 4, 8, 9 |
| `src/main/pftc/mlx/` | new folder: its inf file, the device and the references (2), the tile and the rows' engine (3), the engine's own product and the tile's evaluation (9), the screen's engine (4) | 2, 3, 4, 8, 9 |
| `src/main/commanders/test/simple_test_pftc_host_device_fixture.f90` | new: the stand-in device | 2, 3, 4, 8, 9 |
| `src/main/pftc/simple_polarft_mlx_tester.f90` | new: the tester of the device forms | 2, 3, 4, 8, 9 |
| `src/main/pftc/simple_polarft_shiftrows.f90` | the host's screen rows, the definition (decision 20): only a constant the device shares may leave for the calculator's constants, if needed; no line of arithmetic changes | 4 |
| `src/main/pftc/simple_polarft_shiftrows_tester.f90` | read only: the CPU side of decision 20's comparison | 4 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90` | new: the fill (`eul_prob_fill`: the session's data and the stages); its tester beside it (`fill_tiles`: the tile fill on the stand-in against the block fill, one case in the fast gate from 9) | 7, 3, 4, 8, 9 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_block_driver.f90` | the first run's block driver: ported in 8, deleted in 9 (decision 49) | 7, 3, 8, 9 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tile_driver.f90` | the first run's tile driver: ported in 8, deleted in 9 (decision 49) | 3, 8, 9 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill_blocks.f90`, `simple_eul_prob_fill_tiles.f90` | new in 9: the fill's two routes (decision 49) | 9, 4 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_fill.f90` | new: the table's default fill and the fill binding's body | 7, 8, 9 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90` | the fill's contained procedures leave; the abstract port (`eul_prob_fill_base` from 9), the table's component and its setter | 7, 8, 9 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | the fill profile's lines: the route, the device stages, the bytes | 3, 4, 8, 9 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90` | the part's look, the route, the budget and the traffic; the tile fill given to the table (3; `set_fill` in 9); the BENCH record's route and start-up lines | 2, 3, 4, 8, 9 |
| `src/main/strategies/search/simple_matcher_ptcl_batch.f90` | the routine that makes the device and hands it to the calculator | 2, 8, 9 |
| `src/main/commanders/test/simple_commanders_test_class.f90`, `src/main/ui/simple_test/simple_test_ui_class.f90` | the testers' registration; the test program `lib_polar_matching` with its suite table and UI program (9, decision 53) | 2, 3, 4, 8, 9 |
| `src/main/exec/simple_test_exec_class.f90` | the route of the test program `gpu_route`, which decision 23's CTest entry `mlx` runs (added by the first run in Phase 2; decision 52); the route of `lib_polar_matching` (9) | 2, 8, 9 |
| `src/main/commanders/test/simple_polar_matching_bench.f90`, `simple_commanders_test_highlevel_matchbench.f90`, `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | suite `mlx` | 3, 4, 6, 8, 9 |
| `AI_notes/policies/mlx_backend_policy.md`, `AI_notes/policies/README.md` | new: the policy page; its row | 5 |
| `AI_notes/policies/test_environment_policy.md` | the checks, the entry, the suite; the budget's number, the library tier's count and the row of `lib_polar_matching` (9, decision 53) | 5, 9 |
| `docs/installation.md` | the optional build | 5 |
| `AI_notes/notes/planned/mlx_backend_polar_matching.md` | Progress | each |
| `AI_notes/notes/planned/mlx_backend_polar_matching_report.md` | new: the report (the first run's short form in 3, ported in 8, rewritten for the read in 9) | 3, 5, 6, 8, 9 |
| `AI_notes/notes/README.md` | the index row | 5 |

## Progress

(one entry per phase, written by the run)

- 2026-12-07, Phase 1 in part, run interactively on the M5 Ultra at Hans's word ("get mlx-fortran compiling
  jointly with SIMPLE and then implement an info_machine query"): decisions 9 and 13 ruled as written there; the
  option, the clone of `main` and the local source, the configure-time build, the refresh at each `make`, the
  package and the summary's line in `cmake/MLXF.cmake`. Brought forward from Phase 2: the glue's GPU inquiries
  and `gpu_usable` in the class `gpu_device` (decision 17's model), used by the new program `simple_exec prg=info_machine`, which prints
  the node's processor (model, packages, cores, core types, memory, OpenMP) and its GPU (backend, device, memory,
  largest buffer, working set, whether this process can use it); the module and its glue in the new folder
  `src/main/mlx/` (decision 16's ruling of the same day). A program without inputs now runs from `prg=`
  alone (`ui_program%takes_no_inputs`, `simple_cmdline`). Checked on the M5 at SIMPLE `9c9a2b583` plus these
  edits, mlx-fortran `c7f3058` (Homebrew's MLX 0.32.4, mlx-c 0.8.0, gfortran 16.2.0): the ON build (the clone,
  configured in 6 s, SIMPLE rebuilt in 66 s) links `libmlxc`, `info_machine` reports Metal, `applegpu_g17d`,
  96.0 GiB, usable with custom kernels, and a second `make` builds and installs nothing; an OFF build links
  nothing of MLX and reports "built without MLX"; a tree with `SIMPLE_MLXF_SOURCE_DIR=~/src/mlx-fortran`
  builds the checkout as it is and leaves it clean; the fast gate passes on the ON and the OFF build. Not done:
  the seam check (decision 16), the run path's proof from a moved build tree (decision 14), the no-network
  case, the BLAS check (decision 13, waits for Linux), Debug builds.
- 2026-12-07, the OFF build on Linux, by Hans on dell2 (x86, gfortran 15.2.0, CMake 4.2.3) from a copy of the
  working tree: it compiles and installs, and `info_machine` prints the processor from `/proc/cpuinfo` (Intel
  Core Ultra 7 366H, 1 package, 16 physical and 16 logical cores, 61.1 GiB) and "built without MLX". Linux
  reports no core types, although this processor has three kinds. Not run there: `-DUSE_MLX=ON` (decision 26).

- 2026-12-07, the default on Linux (decision 9's second ruling): ON where the loader finds NVIDIA's driver,
  `--exclude-mlx` on the nine compile scripts, the banner's Linux lines, the requirement in `README.md` and
  `docs/installation.md`. On the M5 the configure gives ON by default and OFF with `-DUSE_MLX=OFF`. Not run on
  Linux: the driver's test, a CUDA MLX built by SIMPLE's build.
- 2026-12-08, the OpenMP-offload code removed (Hans; the list is under "What the code check found"): two compile
  scripts (seven remain), the option and its CUDA toolkit block, two source files, the `openmp_offload` test
  program, the key `device`, three routines of `simple_polarft_corr.f90`, the offload branches of the batch
  projector and of the KB kernel, `apod_kb15_a2` (its only caller was its tester). On the M5: the build with
  tests passes with nothing left that names them, the fast gate passes (15 of 15), `simulate_particles` runs,
  `info_machine` is unchanged, and `test=openmp_offload` and `device=` are refused. No Linux build was run.
  The three skill lines that named the removed routines are corrected (`simple-main-pftc`,
  `simple-main-image`'s `fourier-and-memos.md`, `simple-main-interp`).
- 2026-12-08, the first compile on the Blackwell host (Hans, plain `./compile_clean.sh` at `ce2ef0c65`): the
  default turned MLX on, the clone and the toolkit's search passed, and the CUDA MLX's build stopped in the
  library's configure step with "error writing to /tmp/ccaDWznq.s: No space left on device" (g++ compiling fmt
  and MLX's `utils.cpp`): that host's `/tmp` does not hold the compilers' temporary files of an MLX build at
  full width. mlx-fortran's own sessions there ran with `TMPDIR` outside `/tmp` (its plan's decision 25).
  Fix in `cmake/MLXF.cmake`: off macOS the library's steps, the refresh at each `make` included, run with
  `TMPDIR=<SIMPLE_MLX_CACHE_ROOT>/tmp` unless the shell sets `TMPDIR`, and a step whose log ends in "No space
  left on device" stops with a banner that names the two directories. Checked on the M5 only: the two
  functions in a scratch script with `APPLE` off (the step sees the cache's `tmp`, a shell's `TMPDIR` is kept,
  the banner), and the Mac's configure and build unchanged. Not yet built on the host.
  Still open there, from the same decision 25: MLX keeps the CPU kernels of compiled graphs under `TMPDIR` and
  loads them as shared objects, which that host's `/tmp` refuses. SIMPLE's programs set no `TMPDIR`; nothing
  of SIMPLE compiles an MLX graph on the CPU device yet (Phase 2 decides where the run's `TMPDIR` goes).
- 2026-12-08, the second compile on the Blackwell host (Hans): the CUDA MLX and SIMPLE build and install, and
  every installed program stops at start with "libmlxc.so: cannot open shared object file" (`simple_exec
  prg=list`): decision 14's assumption was wrong for an mlx-c in the cache (see there). Fix in
  `cmake/MLXF.cmake`: the directory of the `mlxc` target's library goes into `CMAKE_INSTALL_RPATH` when it
  lies inside the source or build tree. Checked on the M5: a scratch project with an imported shared library
  inside its source tree fails after install without the lines and runs with them; SIMPLE's own installed
  run path is unchanged there (Homebrew's mlx-c lies outside). Not yet run on the host.

- 2026-12-08, the architecture locked with the maintainer before the first unattended run (no code): section
  2a and decisions 30 to 42; the contract's seam and additive bullets restated; decisions 15 to 19 marked where
  replaced; Phase 7 added before Phase 2; Phases 2 to 4, section 6 and the file table rewritten for the port,
  the stand-in and the fill session. Decision 41 ruled after a walk-through of its alternatives, and with it
  decision 43: the fill's drivers are types and the table dispatches to the one it holds (the layout of table,
  abstract driver, session, two drivers and the submodule's default driver compiled and run as a five-file
  model with gfortran 16.2 on the M5; not tried with the Linux hosts' gfortran 15). The plan's
  two CPU kernel submodules (`simple_polarft_block.f90`, `simple_polarft_shiftrows.f90`) left the file table:
  no phase edits them.

- 2026-12-08, **Phase 0, the base and the premises** (the first unattended run, `mlx_backend_a`, on the M5 Ultra;
  no source file edited, this entry is the phase's only change in the repository). Paths below are under the
  run's directory `~/agent_runs/mlx_backend_a/`; `keep/` is `scratch/keep/`.

  *Rulings applied here for the first time* (`spec/rulings.md`): R1 (the run works on a copy and never uses the
  maintainer's checkout or build; only its `.deps/` was copied, without `mlx/`); R2 (every timed step waited for a
  one-minute load of at most 2.0 and records the load before and after); R3 (nothing pinned: the base is the
  copy's HEAD, which is `b7533c070` itself, so no citation needed a re-check beyond this phase's re-read); R6 (the
  data, the frozen set and `~/src/mlx-fortran` were read only, the last through `git archive`).

  *The commits and the machine.* SIMPLE `b7533c070a780ee62e4d724c93e59161e9dc9963`; the only launch difference
  is this note. mlx-fortran `c7f3058bc7f3f06939d660983eff64b207eec831` (its checkout clean), exported to
  `keep/src_mlxf` and given to every build with MLX as `SIMPLE_MLXF_SOURCE_DIR`. Homebrew's MLX 0.32.4 and mlx-c
  0.8.0; gfortran, gcc and g++ 16.2.0 (Homebrew; chosen by `cmake/AutoDetectGCC.cmake` as in the maintainer's
  build), CMake 4.5.1, Python 3.15.2; macOS 27.2.1 on the Apple M5 Ultra, 30 cores (10 super, 20 performance),
  96 GB; load at the start 3.6. The run's configure line differs from the maintainer's
  `build/CMakeCache.txt` only in `-DFORTLS=OFF`, the install prefix and the library's source directory. An export
  has no `.git`, so the configure prints "mlx-fortran: commit ," and `info_machine` "no commit recorded": the
  commit of an exported library is known only from the run's record (noted for the report).

  *Builds and gates* (`keep/build_base*.logs/`): from one base tree (`keep/src_base`, `git archive HEAD` plus this
  note), Release with MLX (`keep/build_base`; 69 s of `make -j24`), Release with `-DUSE_MLX=OFF`
  (`keep/build_base_off`) and Debug with MLX (`keep/build_base_debug`). The fast gate passes 15 of 15 on each,
  twice on the two Release trees. No compiler warning; the linker warns twice a tree that Homebrew's harfbuzz
  (GTK) was built for a newer macOS. The OFF build links no `libmlx` and reports "built without MLX".
  `simple_exec prg=info_machine` of the base build (`keep/logs/info/info_machine_base.log`): Metal,
  `applegpu_g17d`, 96.0 GiB, largest buffer 58.3 GiB, working set 77.8 GiB, "usable: yes, custom kernels
  included". mlx-fortran's `scripts/check_fetched.sh` in the export passes with Homebrew's mlx-c
  (`keep/logs/check_fetched.log`).

  *On the base build.* `unit_pftc_align2D3D`: 16 groups, 8,146 assertions, all pass (`keep/bench/p0_unit/`).
  `polar_matching_bench suite=fills` at one thread and at 30: every configuration gives the reference's entries
  (`keep/identity/base/fills_t1/`, `keep/bench/p0_fills_t30/`). `suite=rows` (`keep/bench/p0_rows/`, load 1.93
  before): its 16 checks pass, the rows agree with the maps within 4.8e-7 to 6.0e-7 of a row's loss (bound 1e-4),
  team identity exact. `suite=block_prod` (`keep/bench/p0_block_prod/`, load 1.88 before; and once at one thread
  under `fftw_plans=estimate`, `keep/bench/p0_block_prod_est_t1/`, which keeps the kernel's drawn distances).
  `simulated_workflow suite=6vxx` at one thread, base against base: `test=identity` finds 190 files the same,
  none differing (`keep/identity/6vxx/cmp_base_a_b/`). The two compared run
  directories were deleted with the phase's clean-up by the session's mistake (their logs and the report are
  kept); the base run later phases compare against was made again from the same build
  (`keep/identity/6vxx/base_a`, exit 0) and was not itself compared with the deleted pair.

  *Two premises of the gates corrected* (decisions taken under delegation):
  1. `suite=fills` writes no file that holds the table's entries. Its `polar_fill_identity.tsv` holds, per
     configuration, the count of entries that differ from the suite's own one-thread reference, and a wall time;
     and the suite refuses `fftw_plans=` (it always plans by estimate). So "the `suite=fills` identity files byte
     for byte against Phase 0's" (sections 5 and 6) had nothing to compare. Decision: an instrumented copy of the
     base tree (`keep/src_base_dump`, built as `keep/build_base_dump`, fast gate 15 of 15) with a 15-line patch
     beside it (`keep/patches/fill_identity_dump.patch`, in `simple_commanders_test_highlevel_matchbench.f90`):
     after each route's reference fill it writes the result's arrays (distances, in-plane indices, refined shifts,
     temperatures, seeds, assignments, extras) to `polar_fill_identity_<route>_n<nspace>_s<nstates>.bin`. The
     base's sixteen files (the suite's eight routes at one and at two states; first written here as nine, corrected
     in Phase 7) are in `keep/identity/base/fills_t1/`.
     Phases 7, 2 and 3 apply the same patch to a copy of their tree and compare with `cmp`; the repository never
     holds the patch. Whether the benchmark should write these files itself is the maintainer's (report).
  2. The data stop names `fill disk maps` and `fill window maps`. Those keys count Fourier-Bessel maps, which the
     dense fill stopped making at `de5630b5b`: in a dense iteration they are absent, and its screens are counted
     as `fill coarse maps (all)`, `fill particles on the disk`, `fill rows disk pairs` and `fill rows window
     pairs`. In a whole `solve3D` both kinds appear, because stages 1, 2 and 6 to 8 run `refine=prob_neigh` (whose
     table still makes maps) and stages 3 to 5 the dense `refine=prob`. Every base run of both sets counts shift
     maps under the stop's own keys (bgal 20 to 901 disk maps and 242,970 to 440,070 window maps a run; strep
     2,452 to 5,589 and 748,060 to 898,290) and screens by rows in its dense stages (bgal 5.5 to 7.0 million
     screened pairs a run, strep 38 to 54 million). The stop is not met under either reading; the tables below
     carry the rows' counts, which are the ones that say the dense fill took the map path.

  *"What the code check found", re-read at the base* (`keep/notes/phase0_premises_reread.md` has every line
  number). Confirmed: no table program, `pipeline_batch` calling `fill_tab_range` in `refine3D_exec`'s batch
  loop; a part is a new `simple_private_exec` each iteration; the calculator made in `read_reprojection_model`,
  `memoize_refs` once a pass, `memoize_ptcls` a batch of at most `nthr * BATCHTHRSZ`; `score_block_posterior`
  as described (it also takes the seed banks); `finish_particle_map` line for line (`simple_eul_prob_tab.f90`
  has not changed since those numbers were read); the build's OpenBLAS and gtk-fortran precedents; the BLAS
  policy; the offload code gone (one classifier pattern is left in `scripts/test_review_dossier.py`);
  `memoize_ref_bins` absent and `put_env` only in a test module. Corrected: the first line is stale since Phase 1
  (`USE_MLX` and `mlxf` now appear in `CMakeLists.txt`, `cmake/MLXF.cmake`, `cmake/Dependencies.cmake`, the
  compile scripts and `src/main/mlx/simple_gpu_device*.f90`; `l_mlx` nowhere); `l_centring` is set at
  `simple_parameters_phases.f90:1181`, not `:1183`; OpenBLAS's block starts at `cmake/Dependencies.cmake:217`.
  Not in the plan: the dense fill has a second production caller, the pose student
  (`simple_strategy_pose_student.f90`, through `new_pipeline` and `fill_tab_range`), which keeps the block driver.

  *Section 2a's premises at the base: none fails.* What Phases 7, 2 and 3 must respect: (a) the table's
  components are public, and the fill needs exactly two private bindings from outside the module,
  `keep_batch_rows` and `write_posterior_diag`, whose accessibility Phase 7 changes in the table's file;
  (b) the table has no submodule yet and `new_pipeline` is a plain module procedure, so the default driver's
  allocation in the new submodule needs a separate module procedure's interface in the parent; no import of
  the table imports it back, so the session, the drivers and the submodule make no cycle; (c) the
  neighbourhood table extends the dense one, overrides `fill_tab_range` and inherits `new_pipeline`: it holds a
  block driver it never dispatches to; (d) the pass makes the table (`begin_pipeline`) after `memoize_refs`, so
  the device is adopted between `prep_sigmas_objfun` and `memoize_refs` and the tile driver is given later in
  the same pass; the adoption must not run on the empty-partition return, which calls `prep_sigmas_objfun`
  without a calculator, nor under Cartesian refinement; (e) the calculator has generations for the particles'
  memo and the sigma2 weights and none for the references: the tile's stale-reference stop needs a new counter;
  (f) `score_block_posterior`, `shiftrows_copies`, `shiftrows_screen` and `setup_shiftrows` are public bindings,
  so the stand-in reaches them; `shiftrows_screen` stops unless the calling thread holds that particle's copies,
  and the block kernel takes at most 16 particles of one half, so the stand-in cuts a tile into such blocks;
  (g) today's per-thread arrays are sized partly by `nthr_glob` (the search objects, timers, counters, the
  screen's arrays) and partly by the team (the block kernel's outputs, the seed bank), and six of them and both
  search-object arrays are automatic: in the session they become allocatable components, sized as today;
  (h) the shift maps' and rows' set-up and the search objects are rebuilt at every call of the fill, that is
  once a batch; a session whose `new` is today's set-up keeps that cost unchanged.

  *The toy's device rows against `simple_polarft_shiftrows.f90`* (decision 18; Phase 4's input;
  `keep/notes/phase0_toy_rows_vs_simple.md` has the table with both sides' lines). The same on both sides: the
  lattice, the band, the loss, the origin's weight, the frame turn and the phase's sign, the width budget for
  one state, the weights and halves. Differences of definition, SIMPLE's form being the definition: the order
  among exact ties of the mode (SIMPLE: radius, direction, rotation; the toy: radius, rotation, direction); the
  quantity ties are taken on (SIMPLE rounds each row's best loss to float32 as `1 + omin*rnorm` before
  comparing in double, the toy compares raw float32 differences, so near-ties, not only exact ones, can choose
  another cell: not in mlx-fortran's list); the 40-nat cuts and the running peak (permitted); the moments about
  the origin in double against about the mode in float32 (permitted), with SIMPLE's zero width on zero mass
  missing in the toy; a copy's shift in single precision in SIMPLE and double in the toy, and the origin's copy
  the memo itself in SIMPLE (rounding only; not in the list); SIMPLE's stops on a first radius above zero and
  on a pair without a finite loss; the pool's order among equal distances (SIMPLE's `minnloc` is not stable;
  the pool stays a host stage); several states (SIMPLE only). One difference is not of the rows but decides
  Phase 3: **the toy's device keeps no row minima** and its device fill lets the refinement scan the origin
  itself, while SIMPLE hands the block kernel's minimum to `minimize_in_cell` as `origin_corr`; both of the toy's
  tails compute the minimum and neither returns it, so the rows' engine adds that output (section 2a's
  `collect_rows` already names it). mlx-fortran's `mlxf_toys_vs_simple_check.md`, section 2, lacks the rows
  marked "not in the list" (for "For mlx-fortran").

  *The before-profile* (section 6): `solve3D` at the base on the CPU route, 3 parts of 10 threads, one run at a
  time, each started at a one-minute load between 1.0 and 2.0 after a wait of 0 to 330 s; every run exits 0.
  Rows of the frozen set's columns in `keep/real/runs.tsv`, the fill's sums in `keep/real/fills.tsv`, each
  run's directory `keep/real/build_base/<set>_s<seed>[_rep]/` with its logs, `time.txt`, `BENCH/`, final maps
  and `fill_by_iteration.tsv` (stage, iteration, mode, the fill's records summed over the three parts). Tools:
  `keep/tools/run_real.sh`, `record_run.sh`, `parse_real.py`, `fill_summary.py`. The frozen set's parser names
  an older wording of the log's stage lines; the run's copy reads this base's (`>>> STAGE n WITH ...`).
  Thread-seconds are the fill's seed, score and refinement summed over parts and iterations; "region" is the
  fill's parallel region's wall time summed the same way (three parts run at once, so it exceeds a run's wall
  time on strep).

  | Set, seed | Wall s | FSC 0.143 Å | FSC 0.5 Å | Iterations (dense) | Fill thread-s, run | Fill region s, run | Thread-s, dense | Region s, dense | Screened pairs | Particles on the disk |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | bgal 1 | 310.1 | 4.03 | 6.40 | 105 (41) | 2049.75 | 235.76 | 1647.12 | 185.01 | 6,753,813 | 6,263 |
  | bgal 1 rep | 331.0 | 4.03 | 5.10 | 108 (40) | 2096.08 | 241.52 | 1623.03 | 181.95 | 6,790,088 | 6,312 |
  | bgal 2 | 274.5 | 3.98 | 4.73 | 94 (37) | 1966.05 | 226.30 | 1652.79 | 186.14 | 6,539,061 | 6,234 |
  | bgal 3 | 306.9 | 4.03 | 5.02 | 102 (36) | 1986.29 | 228.75 | 1554.94 | 174.55 | 5,918,919 | 5,568 |
  | bgal 4 | 282.9 | 4.03 | 4.95 | 98 (35) | 1823.92 | 210.03 | 1441.10 | 162.03 | 5,718,634 | 5,767 |
  | bgal 5 | 287.3 | 4.03 | 4.73 | 98 (35) | 1931.71 | 222.08 | 1548.14 | 173.98 | 5,668,167 | 5,425 |
  | bgal 6 | 340.9 | 4.47 | 7.77 | 108 (39) | 2279.17 | 262.76 | 1804.62 | 202.49 | 7,041,142 | 6,878 |
  | bgal 7 | 282.7 | 4.03 | 5.10 | 98 (32) | 1817.33 | 209.77 | 1408.45 | 158.67 | 5,630,438 | 5,823 |
  | bgal 8 | 268.3 | 4.03 | 5.02 | 94 (38) | 1913.07 | 218.85 | 1613.82 | 180.82 | 6,326,536 | 5,727 |
  | bgal 9 | 280.9 | 4.03 | 5.02 | 96 (35) | 1869.27 | 215.50 | 1513.63 | 169.88 | 5,667,696 | 5,352 |
  | bgal 10 | 294.7 | 4.03 | 6.40 | 100 (33) | 1808.08 | 208.74 | 1367.06 | 153.53 | 5,535,020 | 5,490 |
  | strep 1 | 470.1 | 3.12 | 3.61 | 88 (31) | 8006.80 | 924.25 | 7330.24 | 831.72 | 44,127,086 | 20,841 |
  | strep 2 | 445.4 | 3.12 | 3.61 | 87 (31) | 7436.96 | 858.85 | 6797.24 | 772.12 | 39,240,881 | 20,113 |
  | strep 3 | 454.6 | 3.12 | 3.61 | 88 (31) | 7624.43 | 881.91 | 6945.66 | 790.78 | 40,749,766 | 20,320 |
  | strep 4 | 419.1 | 3.12 | 3.61 | 84 (29) | 6973.17 | 805.87 | 6364.96 | 723.21 | 38,578,688 | 20,441 |
  | strep 5 | 488.8 | 3.12 | 3.61 | 89 (31) | 8404.59 | 974.15 | 7688.97 | 876.59 | 46,929,749 | 20,951 |
  | strep 6 | 504.2 | 3.12 | 3.52 | 98 (42) | 8591.98 | 992.96 | 7944.16 | 903.96 | 53,652,973 | 25,971 |
  | strep 7 | 445.6 | 3.12 | 3.61 | 88 (31) | 7413.82 | 854.32 | 6738.20 | 763.08 | 38,343,039 | 19,971 |
  | strep 8 | 442.8 | 3.12 | 3.52 | 87 (31) | 7419.69 | 855.46 | 6779.05 | 768.55 | 39,473,751 | 20,215 |
  | strep 9 | 471.7 | 3.52 | 3.92 | 89 (31) | 8062.84 | 934.28 | 7396.71 | 843.69 | 46,205,809 | 20,130 |
  | strep 10 | 489.2 | 3.12 | 3.61 | 97 (41) | 8224.27 | 953.81 | 7582.37 | 866.73 | 50,887,661 | 24,296 |

  By stage, bgal seed 1 (the other runs' tables are beside them): stages 1 and 2 (`prob_neigh`, 20 iterations
  each) 13.6 and 49.3 thread-s; stages 3, 4 and 5 (dense, 14, 15 and 12 iterations) 259.0, 232.0 and 1,156.2
  thread-s with 29.0, 26.3 and 129.8 s of region; stages 6, 7 and 8 (`prob_neigh`) 81.1, 44.5 and 214.1. The dense
  fill is 80 % of the run's fill thread-seconds on bgal and 92 % on strep, and of a dense stage's thread-seconds
  the score is a quarter to a third and the refinement the rest (stage 3: 60.2 and 198.7; stage 5: 394.6 and 761.5).

  The before-profile's ranges, which Phase 4's verdict reads: bgal's final FSC 0.143 resolution 3.98 to 4.47 Å
  (median 4.03; nine of ten at 3.98 or 4.03, seed 6 at 4.47), strep's 3.12 to 3.52 Å (median 3.12; nine at 3.12,
  seed 9 at 3.52).

  *Does the CPU route repeat at a fixed seed in this layout? No.* bgal seed 1 and its repeat end at the same
  FSC 0.143 (4.03 Å) but at FSC 0.5 of 6.40 and 5.10 Å, after 105 and 108 iterations, with different stage
  lengths. (At 16 threads in one process on dell2 the same pair was byte-identical.) Consequences: decision
  4's null count between the two CPU runs of seed 1 will not be zero, and Phase 7's timing rule compares runs
  whose trajectories differ, which its spread term absorbs only as far as two runs show it.

  *The control* (this profile against the frozen set's ten runs a set at `603c44490`, 16 threads in one process
  on dell2): bgal's FSC 0.143 there 3.98 to 5.10 Å, median 4.03, with seeds 2 and 6 the poor ones (4.66, 5.10);
  here seed 6 alone (4.47). Strep there nine at 3.12 and seed 9 at 3.35; here nine at 3.12 and seed 9 at 3.52.
  FSC 0.5: bgal 4.73 to 7.96 there, 4.73 to 7.77 here; strep 3.52 to 3.81 there, 3.52 to 3.92 here. Two CPU
  profiles, a base and a layout apart, share their medians and their poor seeds and differ by at most 0.6 Å
  in a set's worst run. Wall time: bgal 848 to 1,024 s there, 268 to 341 s here (median 287); strep 1,738 to
  2,134 s there, 419 to 504 s here (median 462). The whole profile took 3 h 33 min with the waits.

  *Phase 7's timing rule, its two numbers* (section 6, written before any edit): from bgal seed 1 and its repeat
  the fill's thread-seconds over the run are 2,049.75 and 2,096.08 and its region's wall time 235.76 and
  241.52 s. The bounds, the larger plus the difference: **2,142.41 thread-seconds and 247.28 s**. Beside them,
  for the diagnosis only, the dense stages alone: 1,647.12 and 1,623.03 thread-seconds, 185.01 and 181.95 s.

  *Exit.* The commits, versions and compilers: recorded above. The before-profile and its control: written.
  Both sets' base runs count shift maps: yes, every run, under the stop's keys and as rows. The base's
  `suite=fills` identity files: kept in `keep/identity/base/fills_t1/` (from the instrumented base build, point 1
  above). The two numbers of Phase 7's rule: written. Files changed in the repository: this note.

  *In short:* the base builds and passes everywhere, the GPU is usable, no premise of the architecture fails,
  and the before-profile is in hand; the fills' identity gate needed files the benchmark does not write (made
  by a patch outside the repository), and on this machine the CPU route does not repeat a seed across parts.

- 2026-12-08, **Phase 7, the fill as a session: the reading, before any line moved.** `fill_tab_range`
  (`simple_eul_prob_tab.f90`, 814 lines with its fourteen contained procedures) read whole; who owns what in
  the session's layout:

  | Today's local | Owner | Per thread today? |
  | --- | --- | --- |
  | `rows_batch`, `refined_batch`, `nrefined_batch`, `post_batch` | the session (the batch's results; handed to the table at the end) | shared, written per particle |
  | `projs_ns`, `nper`, `ncap`, `l_sh_first`, `l_grid`, `l_map`, `l_post`, `sigma2_prior`, `prior_w`, `sigma_px`, `radius_disk`, `kscreen`, `step_map`, `lims`, `lims_init`, `lims_disk`, `kfromto_loc`, `nteam`, `irefs_tab` | the session (set in `new`, read by the stages) | shared, read only |
  | `porder` (the batch's particles by half) | the session | shared, read only |
  | `blocks`, `nblocks`, `ib` | the block driver (its cut of the halves by the team) | shared, read only |
  | `grad_shsrch_obj`, `grad_shsrch_disk` | the session (`nthr_glob` each) | per thread |
  | `seed_bank`, `dists_blk`, `irots_blk`, `dmins_blk` | the session (the block kernel's work, by the team) | per thread |
  | `locn`; `scr_xy`, `scr_loss`, `scr_sdev`, `scr_dist`, `scr_pdist`, `scr_irot`; `rw_ref`, `rw_ri`, `rw_irot`, `rw_xy`, `rw_loss`, `rw_sdev` | a slot (the driver keeps one a thread) | per thread (a column each) |
  | the locals of `finish_particle_map` that cross its steps: `pool`, `imap`, `prior_w_map`, `gso`, `temp_i`, `temp_s`, `npool`, `nblk`, `nrw`, `width_best` | a slot | per call |
  | `post_w` ... `post_indsx` (twelve arrays) | the session (the diagnostic's work, `nthr_glob`) | per thread |
  | `ts_seed`, `ts_score`, `ts_refine`, `rank_ithr`, `ndisk_thr`, `nscreens_thr` | the session (summed into the profile by `kill`) | per thread |
  | `seed_builds` | the session | shared, under `!$omp atomic` |
  | `t_region` | the block driver (its region's wall time) | - |
  | `bank_ithr`, `fit_ithr`, `obj_ithr` ... `min_ithr` | locals of the session's `kill` | - |
  | the locals of `process_block` (`shift_seed_b`, `temps_b`, `iptcls_b`, `l_bank_b`, `l_disk_b`, `l_prior_b`) | the block driver | per call |

  | Contained procedure | Becomes |
  | --- | --- |
  | the set-up (the body before the region) | the session's `new` |
  | `cut_blocks` | its ordering by half: `new`; its cut: the block driver |
  | `process_block` | the block driver's order of the stages |
  | `seed_particle_map`, `seed_particle`, `estimate_shift_seed`, `get_particle_context` | stage `seed` and its helpers |
  | the three `score_block_posterior` calls and the rows' copy | stage `score` |
  | `finish_particle_map` | stages `pool` (to the pooled pairs' list), `screen` (`shiftrows_copies`, `shiftrows_screen`), `keep` (the width budget, `update_screen_best`), `refine` (the best few, `minimize_in_cell`) |
  | `finish_particle`, `refine_best_refs` | stage `refine_seeded` |
  | `posterior_diag`, `deterministic_best`, `rank_in_row`, `spread_about` | stage `diagnose` and its helpers |
  | the path without shifts (one temperature line) | a small binding beside the stages (`temper`) |
  | the body after the region, `add_counters` | the session's `kill`; the hand-over of the rows (`keep_batch_rows`, the diagnostic's file) a binding the driver calls before it |

  The parallel region shares everything by default and makes only the block index and the thread number
  private; a thread writes its own columns and the rows of its block's particles. Sizes stay as today: the
  search objects, timers, counters and the screen's arrays by `nthr_glob`, the block kernel's outputs and the
  seed bank by the team.

- 2026-12-08, **Phase 7, the fill as a session: done** (run `mlx_backend_a`, the M5 Ultra; base `b7533c070`;
  paths under `~/agent_runs/mlx_backend_a/`, `keep/` is `scratch/keep/`). No GPU name, no device, no key.

  *Files changed* (all in `src/main/strategies/search/probabilistic/`): `simple_eul_prob_tab.f90` (the fill and
  its fourteen contained procedures leave, 814 lines; the abstract `eul_prob_fill_driver` with its deferred
  `run(self, tab, i_first, i_last)`; the table's component `fill_driver` and `set_fill_driver`; `fill_tab_range`
  and the private `set_default_fill_driver` as separate module procedures; the two bindings the session needs,
  `keep_batch_rows` and `write_posterior_diag`, made public; the imports only the fill used removed);
  `simple_eul_prob_fill.f90` (new: the session `eul_prob_fill` and the slot `eul_prob_slot`);
  `simple_eul_prob_block_driver.f90` (new: `eul_prob_block_driver`); `simple_eul_prob_tab_fill.f90` (new: the
  submodule with the dispatched call and the default driver's allocation); `simple_eul_prob_tab_tester.f90`
  (the table's companion tester: one new test). The phase-start texts are in `keep/phase7_start/`.

  *As built, against section 2a.* The table holds `class(eul_prob_fill_driver), allocatable`; `new_pipeline`
  ends with `set_default_fill_driver`, whose body in the submodule allocates the block driver; `fill_tab_range`
  is `call self%fill_driver%run(self, i_first, i_last)` and nothing else; `kill` releases the driver. The block
  driver makes the session (an allocatable local), cuts each half into blocks by the team, runs today's
  `!$omp parallel do` over the blocks with one slot a thread, calls `deliver` (the rows move into the table through
  `keep_batch_rows`; the diagnostic's lines go to its file) and kills the session, which adds its counters to
  the table's cost record. The session's `new` is the old set-up, its stages are bindings: `seed`, `score`,
  `pool`, `screen`, `keep`, `refine`, `refine_seeded`, `diagnose`. No stage, driver or table line tests a
  route (there is no route yet); the tests that remain are the old ones of the path (shifts on or off, the map
  path or the seeded one), and they sit in the block driver's order and in `seed` and `score`.

  *Choices that were the run's to make* (argument lists, helpers, the slot; for the report's deviations):
  1. The table is an argument `tab` of `new`, of every stage and of `kill`; the session holds no pointer to it.
     The moved lines then read `tab%` where they read `self%`, with the aliasing the compiler saw before.
  2. The slot (`eul_prob_slot`, a public type of the session's module with private components, kept by the
     driver) holds what `finish_particle_map` passed from one of its steps to the next (the pool, the pooled
     pairs' two reference lists, the screen's four records a pair, the map, the temperatures, the search object
     of the disk or the window) and the thread's screen arrays, which were columns of `(nrefs, nthr_glob)`
     arrays and are now a slot's own arrays. A slot's flag `l_live` carries the old early return for a particle
     whose row has no valid distance through the four stages.
  3. The session orders the batch by half (`porder`); the block driver cuts the blocks from `half_range`.
  4. The search objects are pointer arrays of the session, so that a slot can point at one without the session
     being a target.
  5. Two bindings beside the eight stages: `temper` (the one temperature line of the path without shifts) and
     `deliver`. `diagnose` returns at once without `prob_post_diag`, where the callers tested it before.
  6. The fill's timer of the map path's work after the scores was one interval and is four, one a stage, summed
     into the same record (`fill refinement (thread-s)`); the instants between the stages are no longer in it.
  7. The session imports the modules it uses and no umbrella (compile-time policy), unlike the table it left.
  8. Not taken: a stop in `fill_tab_range` for a table that holds no driver (a table not made by
     `new_pipeline`); the exit asks for one dispatched call, and such a table could not be filled before either.

  *Exit items.*
  - Identity, `suite=fills`: an instrumented copy of the final tree (Phase 0's patch) gives sixteen files, each
    byte for byte the base's, on the first comparison and again on the final tree after the review's fixes
    (`keep/logs/p7a_fills_identity.log`, `keep/logs/p7f_fills_identity.log`; files in `keep/identity/p7f/fills_t1/`).
    Nothing was rerun to pass: each run was of a new text of the tree.
  - Identity, `simulated_workflow suite=6vxx` at one thread on the frozen install (`keep/frozen/p7_final2`)
    against the base's run: 190 files the same, none differing (`keep/identity/6vxx/cmp_base_p7f/`). The
    fill's counters in the workflow's 85 BENCH records (1,542 lines that are not times) are the base's
    (`keep/identity/6vxx/cmp_base_p7/fill_counters_*.txt`, from the first frozen install).
  - Beyond the plan's gates, because no suite runs the stage `diagnose`: one `refine3D` iteration of the
    seeded dense table with `prob_post_diag=yes` on beta-galactosidase at one thread writes the same
    `prob_posterior_iter001_part1.txt` on the base and on the reshaped build, 2,756 particles with refined and
    banked modes and the real halves loaded (`keep/identity/diag/`).
  - The team: `suite=fills` twenty times at 30 threads on the frozen final install: 20 of 20 runs report every
    configuration identical to its one-thread reference, 1,920 rows of the suite's table with no differing entry
    (`keep/bench/p7_fills_stress/`); `unit_pftc_align2D3D` at 30 threads passes (16 groups, 8,153 assertions,
    seven of them the new test's).
  - No slower (Phase 0's bounds: 2,142.41 thread-seconds and 247.28 s of region): two runs of beta-galactosidase
    seed 1 at 3 parts of 10 threads on `keep/frozen/p7_final2`, one after the other with nothing else of the run
    on the machine, started at loads of 1.72 and 1.65: 2,037.84 thread-seconds and 233.91 s; 1,984.83 and
    227.51 s. Both pass both bounds (`keep/real/p7_final2/bgal_s1_t1`, `_t2`; rows in `keep/real/runs.tsv`). The
    dense stages alone: 1,662.05 and 1,598.28 thread-seconds, 186.66 and 178.99 s of region, against the base's
    1,647.12 and 1,623.03, 185.01 and 181.95. Whole wall times 301.8 and 298.5 s (base 310.1 and 331.0). The
    four runs end at FSC 0.143 of 4.03, 4.03, 4.03 and 3.98 Å after 105, 108, 103 and 103 iterations: the
    reshaped build's runs differ from each other as the base's two do.
  - `fill_tab_range` has no contained procedure and `simple_eul_prob_tab.f90` none of the fill's (`rg` for the
    fourteen names finds only `write_posterior_diag`, which is the table's); every stage exists under its name.
  - A table made by `new_pipeline` holds the block driver: `test_fill_driver` in the table's tester
    (`unit_pftc_align2D3D suite=3d_probability_table`) checks it, and that `set_fill_driver` takes the driver
    given, that the fill is one call of the driver held with the range given, and that `kill` releases it. Its
    negative control, a copy of the tree whose `set_default_fill_driver` allocates nothing
    (`keep/patches/p7_plant_no_default_driver.patch`), fails three of its assertions (`keep/logs/p7_plant.log`).
  - Builds: Release with MLX (`repo/build`), Release with `-DUSE_MLX=OFF` (`repo/build_off`, links no
    `libmlx`) and Debug (`repo/build_debug`) build with no warning beyond the base's two linker lines, and the
    fast gate passes 15 of 15 on each (`repo/build*.logs/`). `unit_pftc_align2D3D`: 16 groups pass on Debug
    (bounds checked), on Release and on Release at 30 threads (`keep/bench/p7_unit/`).

  *A read of the diff by a second reader* (a subagent, the moved text against the phase-start text, both sides
  normalised and compared): no difference of meaning. Taken from it: the seeded path's list of references to
  refine is a per-thread array of the session again (it had become an automatic array in the threaded loop),
  and two comments. Left for the maintainer, in files this phase may not edit: the comments of
  `simple_polar_matching_bench.f90` that name `finish_particle_map` and "fill_tab_range's loop" (lines 823,
  1309, 1389, 1417, 1457), and the guide `simple-main-strategies-probabilistic`, whose "Where to start" places
  the fill in `simple_eul_prob_tab.f90`: it is now `simple_eul_prob_fill.f90` (set-up, stages, counters) and
  `simple_eul_prob_block_driver.f90` (the loop), with the table holding the driver.

  *What Phase 3 inherits.* The stage `refine` still reads the block kernel's row minima by the particle's
  place in its block, and the slot is one type for a particle's pool and a thread's work; the tile driver
  needs the minima by particle and the two parts of the slot apart. Both are changes of this phase's files
  under Phase 3's identity gates.

  *In short:* the fill is a session with named stages behind a driver the table holds, the bytes and the
  counters are the base's on every path including the diagnostic, and the fill is not slower.

- 2026-12-08, **Phase 2, the key, the route and the port: done** (run `mlx_backend_a`, the M5 Ultra; base
  `b7533c070`, mlx-fortran `c7f3058`; paths under `~/agent_runs/mlx_backend_a/`, `keep/` is `scratch/keep/`).
  With the key on, a part now looks at its node, takes its share of the GPU, makes the calculator's device and
  loads the references on it; nothing is scored there yet, so every result is still the CPU route's.

  *Files.* New: `scripts/check_mlx_seam.py`; in `src/main/mlx/` `simple_compute_route.f90`,
  `simple_gpu_budget.f90` and `simple_gpu_traffic.f90` with their glue (`..._mlx.f90`, the only files of the
  three that name the library) and the testers `simple_compute_route_tester.f90` and
  `simple_gpu_traffic_tester.f90`; in `src/main/pftc/` the port `simple_pftc_device.f90`, the factory
  `simple_pftc_device_factory.f90`, the tester `simple_polarft_mlx_tester.f90` and the device folder `mlx/`
  (`mlx.inf`, `simple_pftc_device_mlx.f90`, `simple_pftc_refs_mlx.f90`); the stand-in
  `src/main/commanders/test/simple_test_pftc_host_device_fixture.f90`. Changed: `scripts/run_fast_gate.sh`,
  `src/CMakeLists.txt`, `production/CMakeLists.txt`, the three parameter files, three UI files,
  `simple_gpu_device.f90` and its glue, `simple_polarft_calc.f90`, `_core.f90`, `_memo.f90`,
  `simple_matcher_ptcl_batch.f90`, `simple_strategy3D_matcher.f90`, `simple_qsys_ctrl.f90` and its tester, the
  tests' table and UI, and `src/main/exec/simple_test_exec_class.f90`. That last file was outside the table: its
  row was added before the edit (the route of the test program `gpu_route`).

  *The seam check* (`scripts/check_mlx_seam.py`, in the fast gate, written before the code it guards). Six
  rules: `USE_MLX` only in factories and in the general classes' glue, each with both branches; `use mlxf` only
  in device folders and that glue; a device folder's modules imported only inside it and by its class's
  factory; a device file importing only intrinsic modules, the library, its class's port, the general GPU
  classes, its own folder, the kinds and the error routine, and never a submodule of a host class; the port
  importing kinds only; no name ending in `_mlx` in a host file or a port. `--selftest` plants fourteen
  violations in a scratch tree and each is reported under its rule; the gate runs the self-test, then the tree,
  then, in a build with MLX, the library's installed `check_consumer.py` on the device and glue files (no
  finding). The check refused four of the run's own names on its first real use (`commander_test_mlx`,
  `new_mlx`, ...): the test program is therefore `gpu_route`, and decision 23's CTest entry keeps the name `mlx`.

  *The key* `mlx=no|yes|auto`, default `no`: a field of `parameters` (eight characters, so that a longer value
  is refused and not cut to `auto`), bound in the parse, checked in the consistency phase, an input of
  `refine3D` and `solve3D`. In a build without MLX `mlx=yes` stops there with "mlx=yes needs a build with MLX
  (USE_MLX=ON); this build has none: use mlx=no or mlx=auto" (seen on `refine3D` and on `solve3D`). There is no
  logical beside it: the string is read once, by the route. *Its path, checked by a run* (`solve3D mlx=yes`,
  beta-galactosidase, 3 parts of 10 threads, `keep/real/p2_final/bgal_s1_mlxyes/`): `solve3D`'s command line is
  copied into each stage's `refine3D` (`cline_refine3D = cline`), the distributed master turns its command line
  into the parts' job description, and all 309 part records name a route: the 123 of the dense stages "GPU
  (mlx=yes)", the 186 of the neighbourhood stages "CPU (mlx=yes: this pass has no GPU route)". The run ends at
  4.03 Å, inside the before-profile.

  *The general classes* (decision 17 without the workspace). `compute_route`: `new(key, built)` decides what
  the key and the build decide; `needs_look()` says whether the node must be looked at; `look(usable, kernels,
  why)` takes the answer of `gpu_device`'s four checked calls; `no_gpu_form` and `fall_back` are the two ways
  back to the CPU; `refused()` is the stop of `mlx=yes`; `describe()` is the line every log and record prints,
  for instance "CPU (mlx=auto: no GPU device opens in this session)". With `mlx=no` the node is not looked at.
  `gpu_budget`: a part's share is the device's memory (on a Mac the recommended working set) over the parts
  that share it, less 4 GiB for the runtime; a tile's arrays are half the share, between 1/16 and 1 GiB; the
  cap of MLX's cache is what the tile and the resident bytes leave, never under 1/4 GiB, set through the glue
  whenever the resident bytes change. `gpu_traffic`: the calls into the library, the bytes sent and fetched by
  kind, the start-up's seconds by step, MLX's peak and active memory, and the lines of the bench record; beside
  it a tally of the process's calls that every call site reports to.

  *The port, the factory and the calculator.* `pftc_device` is an abstract type with `load_refs` (the memoised
  reference terms of both halves as one plain array, a status and a message back), `describe` and `kill`; it
  imports nothing. The tile and its calls come with Phase 3. The factory is the one file of `src/main/pftc` that
  tests the build option. The calculator gained the component `class(pftc_device), allocatable :: device`,
  `adopt_device(device, required)` (ownership by `move_alloc`; it stops before `new`, after `memoize_refs` and
  when a device is held), `on_device()`, `describe_device()`, the load at the end of `memoize_refs` and the
  release in `kill`.

  *The device* (`src/main/pftc/mlx/`, compiled only with MLX). `pftc_refs_mlx` packs each half's reference
  terms on the host into real tiles of 250 references and uploads them with `mlx_from_checked`, then evaluates
  them with a status; `pftc_device_mlx` takes the GPU as MLX's default device, owns the references, and counts
  on the pass's budget and traffic through pointers. Under decision 18, from the toy: the tiles' packing and the
  checked upload are `polarft_workspace_new` and `finish_tiles` of
  `mlxf_toy_polarft_workspace_lifecycle.f90` (mlx-fortran `c7f3058`), the Euclidean branch only; the tile
  width is the toy's `POLAR_CANON_RT`. SIMPLE's memo is conjugated in the tile as the toy's is, which is what
  the CPU block kernel's product does (`score_block_posterior` sums the particles' terms with the conjugated
  reference terms).

  *The pass.* `prep_pftc_device` in `simple_matcher_ptcl_batch.f90`, called after `prep_sigmas_objfun`: the
  route from the key; where the pass has a step with a GPU form (the dense table on the map path, the Euclidean
  objective) and the key asks, the look, the budget, the factory, the adoption; the stop of `mlx=yes`; the
  route's line in the log. After `memoize_refs` the pass prints the device's line, or, where the calculator
  dropped a device the load refused, the CPU route with its reason. The route, the budget and the traffic are
  locals of `refine3D_exec`; the calculator is killed before they go out of scope on every path.

  *Decisions taken under delegation.*
  1. **How a part learns how many parts share its device: `nparts`.** Every part's command line carries it. On
     one machine it is exact. On a queue over several nodes it counts parts that are not on this card, so the
     share is smaller than it could be: safe, and not optimal there. No new key was needed; what a cluster
     should do is for the work site's list.
  2. **The budget never chooses the route.** A share that the reserve uses up still gets the smallest tile
     (decision 29: memory changes the tiles, never the route). The reserve is read as per part, since it was
     measured as a part's share above MLX's peak.
  3. **One logical beside the device: `device_required`,** the adoption's second argument kept until the load,
     which section 2a's own text needs (the refusal of a load stops under `mlx=yes`). It is not a route flag;
     the route is the allocated component. A counter of `memoize_refs` (`ref_gen`) tells adoption that it comes
     too late, and is the generation Phase 3's tiles check.
  4. **A reload that is refused always stops,** whatever the key: the route does not change once taken.
  5. **Zero library calls with the key off is shown by a tally that the call sites report to,** printed in
     every part's bench record. It is an indicator, not a proof by the library: a call site that forgot to
     report would not be seen. The seam check bounds where such a site can be (two glue files and the device
     folder). The node's look is tallied as one call.
  6. **No `TMPDIR` line in the job script.** Phase 2 was to decide where a part's `TMPDIR` goes for the graphs
     MLX compiles for its CPU device. Nothing on SIMPLE's GPU route compiles a graph for the CPU device, and a
     `TMPDIR` exported for the whole job would move every scratch file of a part, also of parts that take the
     CPU route under `mlx=auto`. Decision: the script exports `MLX_ENABLE_TF32=0` when the key is `yes` or `auto`
     (decision 21) and nothing else. On the Blackwell host a session sets `TMPDIR` itself, as mlx-fortran's do;
     this is on the work site's list.
  7. **The route's line is in the log only where the pass has a GPU form;** the bench record names the route
     in every pass.
  8. **A real refusal for the testers: the largest buffer the budget knows of.** The device refuses a half's
     tiles that exceed it before any upload, which is the allocator's own rule made visible. On this Mac a
     memory limit refuses nothing and the real limit is 58 GiB, so the library's own status from
     `mlx_from_checked` is not reached by any test here.

  *Exit items.*
  - Fast gate: 15 of 15 on the build with MLX, without MLX and Debug, no warning beyond the base's two linker
    lines (`repo/build*.logs/`). CTest entries: 48 with MLX, 47 without; the new platform entry `mlx` passes.
  - `unit_pftc_align2D3D` (16 groups and the new "polar device", 8,195 assertions), `unit_parallel` (with the
    route, the traffic and the budget), `unit_core`, `unit_ui` pass; `test=gpu_route` passes under `mlx=auto`
    and under `mlx=yes`, its require-GPU mode ("this node: GPU (mlx=yes)") (`keep/bench/p2_unit_final/`).
  - Key off, `suite=fills`: sixteen identity files byte for byte the base's, from the instrumented copy of the
    final tree (`keep/logs/p2f_fills_identity.log`; also on the tree before the review's fixes,
    `keep/logs/p2_fills_identity.log`).
  - Key off, `simulated_workflow suite=6vxx` at one thread on the frozen install (`keep/frozen/p2_final2`): 190
    files the same as the base's, none differing (`keep/identity/6vxx/cmp_base_p2f/`).
  - Zero library calls with the key off: all 85 part records of that workflow say "GPU library calls (process):
    0" and "compute route: CPU (mlx=no)".
  - The build without MLX: `mlx=yes` refused with its message; `mlx=auto` runs "CPU (mlx=auto: built without
    MLX)" with zero calls, and one `refine3D` iteration of the dense table on beta-galactosidase at one thread
    gives the base's bytes (eight files: the maps, the halves, the FSC and the resolution record;
    `keep/identity/refine_t1b/`). The same iteration on the build with MLX gives the base's bytes with the key
    off and also with `mlx=yes`, where the device is made and loaded and nothing is scored on it yet.
  - The testers the phase names: the route's table for every key, build and node, and `mlx=auto` taking the
    CPU route and saying so when the look finds no GPU (`test_route_table`); adopt, load and kill twice on the
    GPU with MLX's active memory back at its start (`test_gpu_lifecycle`; 30 of 30 repeated runs pass); a
    refused upload leaving the calculator without a device under `auto` (`test_gpu_refusal`) and stopping under
    `yes` (on the stand-in, in a forked process, beside the stop of a late adoption: `test_stops`); the same
    lifecycle on the stand-in. The stop of `mlx=yes` is not run on the GPU device itself: a forked child of a
    process that has started Metal is not safe, and the stop is the calculator's line, the same for both devices.
  - A part's start-up on the GPU, on beta-galactosidase's references (2,500 directions, the band of an 8 Å
    limit; one `refine3D` iteration of the dense table, 1,500 particles, each started at a load of 1.8;
    `keep/p2_runs/startup_*`, `keep/logs/chain_p2_startup.log`):

    | Layout | Look at the GPU s | Device s | References s | Bytes uploaded a part | A part's total s | Start-up's share |
    | --- | --- | --- | --- | --- | --- | --- |
    | 1 part of 10 threads | 0.024 | below 0.0001 | 0.146 | 1,414,400,000 | 20.2 | 0.8 % |
    | 3 parts of 10 | 0.028 to 0.029 | below 0.0001 | 0.239 to 0.241 | 1,414,400,000 | 8.8 to 8.9 | 3.0 % |
    | 6 parts of 5 | 0.032 to 0.62 | below 0.0001 | 0.258 to 0.288 | 1,414,400,000 | 8.1 to 8.9 | 3.6 to 10 % |

    Over the 41 dense iterations of the `solve3D` run at 3 parts of 10: the look 0.029 s a part on average, the
    references 0.059 s (0.17 at most), 0.41 GB uploaded on average and 1.16 GB at most (the band grows with
    the stages). No kernel is compiled yet (Phase 3's engines), so "device" is only the selection of the GPU.
    MLX's peak memory a part is the tiles' bytes. Six library calls a pass, eleven a process with the look.
    The budget's lines: share 73.8 GiB of 77.8 over 1 part, 21.9 over 3, 9.0 over 6; the tile 1.0 GiB in all
    three (the cap binds, as decision 29 expected on this machine).

  *A second reader* (a subagent, the diff against section 2a and the contract) found no import upward, no host
  file naming MLX, no route test in a scoring routine and no leak on the device's error paths. Taken from it:
  decisions 4 and 7 above, the tile's floor and a test of the budget, the route alone reading the key, a longer
  field for the key, a word boundary in the seam check's `use` pattern, its rule against a device file that is
  a submodule of a host class and four more plants, the gate's test of the build option instead of a cached
  path, and decision 6. Left as it is, for the maintainer: `parameters`' consistency phase now imports
  `simple_compute_route` (in the submodule) to ask whether the build has a GPU route; the three inherited
  command lines of `solve3D` (symmetry map, reconstruction, reprojection) carry the key and so their scripts
  the export, without effect.

  *Findings for the report.* Two build trees with MLX configured at the same moment collide in the shared
  `.deps/mlx` (one configure fails; run alone it passes). MLX reports 32 active bytes for a moment after the
  node's look returns, although every handle of the look is released (they were not before this phase: fixed
  in the glue), so a memory baseline is taken before the look. `info_machine` and the configure cannot name the
  commit of an exported library.

  *In short:* the key, the route, the budget, the traffic, the port, the factory, the device with its resident
  references and the stand-in's resident half exist and are tested; with the key off the bytes are the base's
  and the library is not called; a part's start-up on the GPU is a quarter of a second.

- 2026-12-08, **Phase 3, the tile driver and the dense rows on the device: STOPPED at a section 6 tolerance**
  (run `mlx_backend_a`, the M5 Ultra; base `b7533c070`, mlx-fortran `c7f3058`). The code of the phase is
  written, builds in the three trees and passes the fast gate (15 of 15 each); the stop is the rule on changed
  draws, which fails on the benchmark's cases after diagnosis and was not relaxed. Nothing is committed.

  *The stop.* Bench suite `mlx` on the frozen final install (`keep/bench/p3_mlx_final/polar_mlx_check.tsv`;
  1,000 and 2,500 directions, one, two and four states, both halves, 256 particles, the device against
  `score_block_posterior` on the same blocks):

  | Rule of section 6 | Bound | Found | |
  | --- | --- | --- | --- |
  | largest difference of a particle's row, relative to its largest distance | 2e-6 | 3.2e-7 to 4.0e-7 | passes |
  | cells outside `1e-6 + 1e-6*abs(host)` (reported) | | 0 | |
  | a changed draw's variate from a boundary of the host's distribution | 1e-5 | up to 1.76e-5: 15 of 2,056 changed draws beyond the bound, in 8 of the 12 half-cases | **fails** |
  | changed draws per 10,000 pairs (reported) | | 2.9 to 3.8 | |
  | invalid rows and entries agree in kind | 0 | 0 | passes |
  | repeatability, same bytes | | yes | passes |
  | a pair's row in tiles of two sizes (the capacity and 7) | same bytes | same bytes | passes |
  | thread identity of the MLX route's table (tester, 1 and 4 threads) | same bytes | same bytes | passes |

  The diagnosis. The control in the same table compares the host with itself: the calculator's per-pair kernel
  against its block kernel on the same pairs changes draws at the same rate (2,024 against the device's
  2,056) and 21 of those lie beyond 1e-5 too (1.38e-5 at most). Two single-precision rows that agree to 4e-7
  of the row's largest distance move a boundary of the cumulative distribution by up to the temperature times
  the difference times p(1-p), a few 1e-5 at the benchmark's temperatures; no single-precision route can hold
  1e-5 there, and the device is no further from the block kernel than SIMPLE's other CPU kernel is. The bound
  was guessed (the port note's proposal). The tester (`polar_device`) and the suite still assert 1e-5: the
  tester's small cases pass, the suite exits non-zero. The maintainer decides: a new bound for the changed
  draw's distance (the control suggests a rule relative to the host's own two kernels, or about 5e-5), or
  another measure (the changed draws' rate against the control's).

  *What exists.*
  - The port (`simple_pftc_device.f90`): `tile_capacity`, `open_tile`, and the abstract `pftc_tile` with its
    generation, half and step (`submit_rows`, `collect_rows`, `kill`); a tile of stale references, a wrong
    step or the wrong half stops (tested in a forked process on the stand-in).
  - The calculator's tile calls in the new submodule `simple_polarft_tiles.f90` (`tile_capacity`, `open_tile`,
    `submit_tile_rows`, `collect_tile_rows`, and `block_kernel_row` for the comparison's boundary measure).
    The CPU kernels' submodules are not edited (`git diff` of `simple_polarft_block.f90`,
    `simple_polarft_shiftrows.f90`, `simple_polarft_corr.f90`: empty).
  - The stand-in's tile (fixture): `score_block_posterior` in blocks on the labels, a capacity set by the test.
  - The session: the row minima by particle, `submit_tile`, `collect_tile`, `on_map_path`; the tile driver
    `simple_eul_prob_tile_driver.f90` (tiles by capacity and half; seeds, pool, screen, keep and refine on the
    team; open, submit, collect and kill on one thread; stops off the map path). No route test in the table,
    the session, a stage or a driver.
  - The device half in `src/main/pftc/mlx/`: `simple_pftc_rows_mlx.f90` (the engine: the products with each
    particle a batch element, the weighted half spectrum through the complex inverse transform, one custom
    kernel, Metal and CUDA sources, for the distances, the compensated draw and the row minimum),
    `simple_pftc_tile_mlx.f90` (the tile: packing, variates, asynchronous evaluation, the fetch).
  - The pass (`begin_pipeline`) gives the dense table the tile driver where the route is on the GPU; the log
    says `>>> FILL DRIVER      tile (the dense rows on the GPU)`; the BENCH record says `fill driver` (tile or
    block), `fill tiles`, `fill tile submits (s)`, `fill tile collects (s)`.
  - Suite `mlx` of `polar_matching_bench` and the tester suites `fill_tiles` (new file
    `simple_eul_prob_fill_tester.f90`) and `polar_device`.

  *Gates and evidence* (final tree; installs frozen as `keep/frozen/p3_final`, `p3_final_off`;
  `keep/logs/chain_p3_stop.log`).
  - Fast gate 15 of 15 on `build` (Release, MLX), `build_off` (Release, no MLX) and `build_debug`; no compiler
    warning (the two linker lines about harfbuzz are the base's). The seam check passes.
  - The stand-in's identity: the tile driver's dense table equals the block driver's byte for byte at
    capacities 1, 7 and the whole half, at one, two and four states, at one thread and a team of four, in all
    three trees (suite `fill_tiles`, in the fast gate through `unit_pftc_align2D3D`).
  - Key off: `suite=fills` sixteen identity files the base's (`keep/logs/fills_identity_p3.log`);
    `simulated_workflow suite=6vxx` at one thread 190 files the same as the base's
    (`keep/identity/6vxx/cmp_base_p3f/`); all 85 part records say zero library calls.
  - One `solve3D mlx=yes`, beta-galactosidase, seed 1, 3 parts of 10 threads
    (`keep/real/p3_final/bgal_s1_mlxyes3`, GPU lines summed in `keep/p3_runs/bgal_s1_mlxyes3_gpu_summary.txt`):
    exit 0 in 294.4 s; FSC 0.143 at 4.03 Å, 0.5 at 5.10 Å (the base's seed 1: 4.03 and 6.40 or 5.10); 101
    iterations, 36 of them dense. One run; the verdict is Phase 5's ten.

    | Dense iterations, per particle | CPU rows (`p2_final`, 41 iterations) | `mlx=yes` (36 iterations) |
    | --- | --- | --- |
    | score stage, thread-seconds | 0.0084 | 0.0003 |
    | refine stage, thread-seconds | 0.0183 | 0.0198 |
    | the fill's region, wall seconds | 0.00300 | 0.00241 |

    All 108 dense part records: route "GPU (mlx=yes)", fill driver "tile", 2 to 4 tiles a pass; submits 0.018 s
    and collects 0.157 s a pass on average (0.40 s at most). Bytes a part an iteration, mean (largest):
    reference terms 455 MB (1.16 GB), particle terms 35 MB (89 MB), variates 3.7 MB (7.7 MB), dense results
    fetched 11 MB (23 MB), pooled pairs and screen results 0 (Phase 4). MLX's peak memory a part 3.1 GB on
    average, 7.7 GB at most; active memory 0 after each pass. The process's peak footprint (master) 7.65 GB.
    The budget: share 21.9 GiB of 77.8 over 3 parts, tile 1.0 GiB, cache cap 20.9 GiB. The engine's peak is
    above the tile's 1.0 GiB (its transients are not all inside the budget's tile): for the maintainer.
    Start-up a pass: the look 0.029 s, the references 0.066 s.
  - The suite's timing at 30 threads: the device 0.20 to 0.25 µs a pair, the block kernel 0.85 µs; tile
    capacities 2,816 to 4,096 particles.

  *Decisions under delegation.*
  1. No graph fallback in the engine: a refused kernel is a refused construction (decision 22's reading).
  2. The row minima are kept by particle in the session (the tile driver's collect and the block driver's score
     write the same array), so `refine` reads them the same way under both drivers.
  3. The tile driver's parallel loops call contained procedures (finding A below).
  4. The tile's capacity is the budget's tile in multiples of the engine's 64 particles, at most 64 engine
     tiles.
  5. The glue of `gpu_device` sets `MLX_ENABLE_TF32=0` in the process before MLX's first call, and the node's
     look refuses a GPU whose single-precision product is not exact (finding B). This is not a knob SIMPLE
     reads: it is written for the library, as decision 21's job-script line is.
  6. The inverse transform is the real part of the complex one (finding C).
  7. `block_kernel_row` is a public binding of the calculator used only by the comparison in the test
     fixture and the bench: against the rule "no entity public only for its tester"; the alternative was to
     measure the boundary on a row the block kernel does not make. For the maintainer.
  8. The suite `mlx` runs every case and fails at the end, writing the control's columns beside the rule's.
  9. Files edited in this phase whose table rows named other phases: `simple_gpu_device_mlx.f90` (decision 5)
     and `simple_eul_prob_block_driver.f90` (the call of `refine`); the rows now say so.

  *Findings.*
  - A (gfortran 16.2, OpenMP): type-bound calls on the allocatable session made directly in the body of a
    `parallel do` lost their writes; the same calls through a contained procedure work. Not understood.
  - B (the plan's decision 21 is wrong on this machine): on the M5's GPU MLX computes single-precision matrix
    products at reduced precision (errors of 4e-4) unless `MLX_ENABLE_TF32=0` is set before MLX starts. Setting
    it in the process before the first call is honoured by MLX 0.32.4.
  - C (for mlx-fortran or MLX): `mlx_irfft` computes two batch elements together: a NaN in one spreads to its
    neighbour and a row's last bits depend on the neighbour.
  - The suite `fill_tiles` adds about 14 s to `unit_pftc_align2D3D` in the fast gate (9.6 s at the base, 31 s in its Debug build; now 21 s
    without MLX, 25 s with, 80 s in Debug).

  *Not done:* the short report's real-data part is one run; Phases 4 to 6 are not started.

- 2026-12-08, **the read of the first run, and the rulings** (Hans with the session that wrote this plan, on
  the Mac; nothing of SIMPLE's library changed, nothing of the run's tree built or run again).

  *What was read.* The stop report and every file the run changed or added (28 edited and 24 new, the device folder's
  five among the new), against section 2a.
  - As locked: the port holds host terms only; the calculator has the one component, `adopt_device`, the load at
    `memoize_refs`, the release in `kill` and the tile calls in their own submodule; the factory is the only
    file of `src/main/pftc` that tests `USE_MLX`; the device, the references, the tile and the rows' engine are
    each a type with its state, `new` and `kill`; the CPU kernels' submodules are untouched.
  - Not SIMPLE's form: the fill's two drivers, types with no component and one procedure. The cause is this
    plan's decision 43, not the run (decision 49).
  - The run's finding A is a compiler defect, reproduced apart from SIMPLE on gfortran 14.4, 15.3 and 16.2 and
    narrowed to the local `type(T), allocatable` scalar (decision 50). The audit of `src/` and `production/`
    found no site; the fast gate's check and the policy's text are on master (`39093a283`).
  - The run's finding B: MLX has no setter for the precision of its matrix products, only the variable read once
    at its start (decision 45).
  - The control of the changed draws is convincing: in all twelve half-cases the device changes draws at the
    rate SIMPLE's two CPU kernels do against each other (decision 44).
  - The fast gate's entry grew by the stand-in's matrix this plan asked for (decision 47); MLX's peak memory is
    above the budget's tile for two reasons in the code (decision 48).

  *Rulings.* Decisions 44 to 50, in section 3 with the maintainer's words. Of the run's decisions under
  delegation in Phase 3: the third (contained procedures around the defect) goes with decision 49, the fifth (the
  `setenv`) with decision 45, the seventh (`block_kernel_row`) with decision 46; the eighth changes with decision
  44 (the suite asserts the rate rule); the ninth (rows of the file table changed by the run) is decision 52.
  The others, and those of Phases 0, 7 and 2, were not ruled on one by one and stand until the next read.

  *Master.* 15 commits since the run's base at the read, to `c1c3ed3d6` (the two of this session among them: the
  gate's check, and this plan as the run was launched with it); two more the same evening, to `de354e3ec` (the
  whole library reformatted, and the formatter's tests). The run's diff does not apply to it. Decision 51, taken
  as a default at the read and ruled when master was updated ("We should make the next development from that
  starting point"): the first run is closed where it stopped, its tree is not fetched into master, and the
  second run starts from master's head with Phase 8.

  *After the read.* Decision 53, asked at the end of the read and ruled the same day ("Yes, new entry"): the
  stand-in's matrix runs in a new nightly entry, `lib_polar_matching`, and the CTest budget goes to 47.

  *Open.* The Linux gate of the build without MLX. The lines proposed for the skills (the run's three in its report, and one for
  the OpenMP rule in `simple-modern-fortran`) are not applied: skill edits wait for the maintainer's word. The
  second run's specification is not written. `~/SIMPLE_in_progress` is a copy of the run's tree as it was at
  19:42, before its last edits.

- 2026-12-09, **Phase 8, the base again and the port: done** (the second unattended run, `mlx_backend_b`, on the
  M5 Ultra; paths below are under the run's directory `~/agent_runs/mlx_backend_b/`, `keep/` is `scratch/keep/`,
  and `A/` is the first run's directory `~/agent_runs/mlx_backend_a/`, read only). The first run's final tree now
  stands on master's head, merged with master's changes and with nothing of its behaviour changed; the base was
  measured again first.

  *Rulings applied here for the first time* (`spec/rulings.md`): R1 (the run worked on its copy; the
  maintainer's checkout was only read, its `.deps/` copied without `mlx/`); R2 (every timed step waited for a
  one-minute load of at most 2.0 and records the load before and after); R3 (nothing pinned: the base is the
  copy's HEAD, mlx-fortran the export of its checkout's head; the routines the first run touched were re-read at
  this base, below); R6 (`~/data`, `~/data2`, `~/src/mlx-fortran` and the first run's directory were only read,
  mlx-fortran through `git archive`); R7 (the file table was not edited; before the phase ended its rows were
  compared with the maintainer's copy, `spec/file_table.md`: the same); R8 (no run of the MLX route in this phase
  but `info_machine` and the testers, each started without `MLX_ENABLE_TF32`, which this session's environment
  does not hold); R9 (the before-profile below is this run's reference; the first run's is its control).

  *The commits and the machine.* SIMPLE `9c8ca9ba69ccd1379088faccbdbe595439cb83ac`, with no launch difference
  (the plan's update of the read is in that commit). mlx-fortran `c7f3058bc7f3f06939d660983eff64b207eec831`,
  its checkout clean: the commit the first run built. Exported to `keep/src_mlxf` and given to every build with
  MLX as `SIMPLE_MLXF_SOURCE_DIR`. Homebrew's MLX 0.32.4 and mlx-c 0.8.0; gfortran, gcc and g++ 16.2.0 (Homebrew),
  CMake 4.5.1, Python 3.15.2, findent 4.4.3 (on the path now, so the formatter ran with `--indent`); macOS
  27.2.1 on the Apple M5 Ultra, 30 cores, 96 GB. Load at the start 3.93 (the maintainer was working); the
  machine's load at each timed step is in the logs named below.

  *The base builds and gates* (`keep/build_base*.logs/`): from one base tree (`keep/src_base`, `git archive
  HEAD`), Release with MLX (`keep/build_base`, 69 s of `make -j24`), Release without MLX (`keep/build_base_off`)
  and Debug with MLX (`keep/build_base_debug`). The fast gate passes 15 of 15 in each, twice in the Release trees;
  `unit_pftc_align2D3D` took 9.34 and 9.79 s in the two gates of the Release tree with MLX (under the builds'
  load), and on a quiet machine (load at most 2.0) 9.70 and 9.46 s with MLX and 9.46 s without
  (`keep/logs/chain_p8_final_gates.log`). No compiler warning; the linker's two lines about Homebrew's harfbuzz
  (GTK) in each tree, as at the first run's base. `simple_exec prg=info_machine` of the base build
  (`keep/logs/info/info_machine_base.log`): Metal, `applegpu_g17d`, 96.0 GiB, largest buffer 58.3 GiB, working
  set 77.8 GiB, "usable: yes, custom kernels included". The configure and `info_machine` name no commit of the
  exported library, as in the first run.

  *On the base build* (`keep/logs/chain_p8_base_checks.log`). `unit_pftc_align2D3D` passes (16 groups, 8,146
  assertions; `keep/bench/p8_unit_base`). `suite=fills` at one thread from the instrumented copy
  (`keep/src_base_dump`, the first run's 15-line patch `keep/patches/fill_identity_dump.patch` applied, built as
  `keep/build_base_dump`, its gate 15 of 15; both deleted after use, the build's logs kept in
  `keep/build_base_dump.logs`): sixteen identity files in `keep/identity/base/fills_t1/`, and at 30 threads every
  configuration gives the one-thread entries (`keep/bench/p8_fills_t30`). `suite=rows` at 30 threads: its 16 checks
  pass, the rows agree with the maps within 4.8e-7 of a row's loss (bound 1e-4), team identity exact
  (`keep/bench/p8_rows`). `suite=block_prod` at 30 threads and at one thread under `fftw_plans=estimate`
  (`keep/bench/p8_block_prod`, `p8_block_prod_est_t1`). `simulated_workflow suite=6vxx` at one thread, base against
  base: `test=identity` finds 183 files the same and none differing (`keep/identity/6vxx/cmp_base_a_b`; the workflow
  declares 183 outputs at this base, 190 at the first run's). Run `keep/identity/6vxx/base_a` is the base later
  comparisons use.

  *The before-profile* (section 6, ruling R9): `solve3D` on the base build on the CPU route, 3 parts of 10
  threads, the commands of the frozen set's `scripts/run_real.sh` on remapped copies of its inputs, one run at a
  time, each started at a one-minute load between 1.31 and 1.98 after a wait of 0 to 300 s; all 21 runs exit 0,
  3 h 35 min with the waits (`keep/logs/chain_p8_profile.log`). The first run's tools, copied to `keep/tools/`;
  rows in `keep/real/runs.tsv` and `fills.tsv`, each run's logs, `BENCH/`, `fill_by_iteration.tsv`, readout and
  final maps in `keep/real/build_base/<set>_s<seed>[_rep]/`; tables by `keep/tools/profile_tables.py`. The
  finals' delivery (`cbc8ea711`) removed the file and the log line the first run's parser took the final
  resolution from; the FSC columns are now the final half maps' direct FSC of the line `>>> FINAL FSC CHECK`,
  the quantity the first run's columns hold, with the corrected FSC of the same line in brackets (decision 4
  below). Thread-seconds are the fill's seed, score and refinement summed over parts and iterations; "region" is
  the fill's parallel region's wall time summed the same way.

  | Set, seed | Wall s | FSC 0.143 Å (corrected) | FSC 0.5 Å | Iterations (dense) | Fill thread-s, run | Fill region s, run | Thread-s, dense | Region s, dense | Screened pairs | Particles on the disk | Disk maps | Window maps |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | bgal 1 | 331.6 | 4.03 (3.75) | 5.10 | 108 (40) | 2110.33 | 243.24 | 1637.15 | 183.57 | 6,790,088 | 6,312 | 320 | 425,160 |
  | bgal 1 rep | 301.7 | 4.03 (3.75) | 5.02 | 103 (41) | 2061.93 | 235.49 | 1694.43 | 189.20 | 6,904,299 | 6,320 | 180 | 334,090 |
  | bgal 2 | 294.0 | 4.03 (3.75) | 4.73 | 99 (37) | 2015.91 | 232.25 | 1644.53 | 185.50 | 6,436,936 | 6,215 | 280 | 334,040 |
  | bgal 3 | 301.1 | 4.03 (3.75) | 5.02 | 100 (36) | 1986.27 | 229.49 | 1577.84 | 177.43 | 5,952,917 | 5,557 | 260 | 364,430 |
  | bgal 4 | 285.2 | 4.03 (3.75) | 4.95 | 98 (35) | 1837.74 | 211.50 | 1451.76 | 163.22 | 5,718,634 | 5,767 | 540 | 349,100 |
  | bgal 5 | 290.7 | 4.03 (3.75) | 4.73 | 98 (35) | 1948.69 | 223.94 | 1562.19 | 175.62 | 5,668,167 | 5,425 | 180 | 349,280 |
  | bgal 6 | 328.7 | 4.47 (4.08) | 7.77 | 105 (39) | 2215.55 | 254.51 | 1782.18 | 199.66 | 6,686,907 | 6,898 | 260 | 394,810 |
  | bgal 7 | 279.0 | 4.03 (3.80) | 5.10 | 97 (32) | 1810.63 | 208.92 | 1416.68 | 159.44 | 5,624,446 | 5,813 | 320 | 379,590 |
  | bgal 8 | 300.1 | 4.03 (3.75) | 6.40 | 101 (37) | 1968.27 | 226.81 | 1564.70 | 175.47 | 6,211,172 | 5,711 | 400 | 364,360 |
  | bgal 9 | 276.9 | 4.03 (3.75) | 5.02 | 95 (35) | 1864.46 | 215.10 | 1523.10 | 171.36 | 5,655,267 | 5,343 | 800 | 303,400 |
  | bgal 10 | 274.1 | 4.03 (3.75) | 5.10 | 95 (35) | 1852.06 | 213.27 | 1510.58 | 169.69 | 5,762,648 | 5,522 | 720 | 303,440 |
  | strep 1 | 475.6 | 3.12 (2.74) | 3.61 | 88 (31) | 8137.51 | 937.13 | 7454.89 | 844.09 | 43,833,909 | 20,908 | 6293 | 847,610 |
  | strep 2 | 446.3 | 3.12 (2.86) | 3.61 | 88 (30) | 7323.40 | 847.32 | 6615.00 | 751.55 | 38,541,838 | 20,079 | 3499 | 899,010 |
  | strep 3 | 437.3 | 3.12 (2.69) | 3.61 | 86 (29) | 7257.58 | 841.65 | 6575.55 | 748.82 | 39,535,551 | 20,222 | 6125 | 847,720 |
  | strep 4 | 455.2 | 3.12 (2.8) | 3.61 | 88 (31) | 7546.07 | 871.29 | 6871.05 | 780.02 | 39,641,437 | 20,427 | 3348 | 849,020 |
  | strep 5 | 478.7 | 3.12 (2.8) | 3.61 | 86 (31) | 8313.12 | 962.42 | 7703.85 | 878.86 | 45,935,630 | 20,963 | 5742 | 747,790 |
  | strep 6 | 512.9 | 3.12 (2.86) | 3.61 | 98 (43) | 8825.24 | 1018.47 | 8225.78 | 936.77 | 53,998,167 | 25,955 | 2378 | 749,490 |
  | strep 7 | 439.5 | 3.12 (2.8) | 3.52 | 86 (31) | 7399.38 | 850.18 | 6797.74 | 768.21 | 38,100,744 | 19,919 | 3135 | 749,100 |
  | strep 8 | 442.3 | 3.05 (2.74) | 3.61 | 86 (31) | 7436.97 | 853.01 | 6835.35 | 770.85 | 39,051,863 | 20,155 | 3329 | 749,060 |
  | strep 9 | 486.1 | 3.52 (3.19) | 3.92 | 91 (31) | 8208.73 | 950.28 | 7467.78 | 849.84 | 46,169,756 | 20,117 | 5104 | 998,530 |
  | strep 10 | 503.5 | 3.12 (2.86) | 3.52 | 98 (41) | 8393.47 | 972.88 | 7716.35 | 880.05 | 50,803,012 | 24,366 | 3368 | 849,070 |

  The data stop is not met: every run counts shift maps under the stop's own keys (`fill disk maps` 180 to 800 a
  run on bgal, 2,378 to 6,293 on strep; `fill window maps` 303,400 to 425,160 and 747,790 to 998,530), made by
  the `prob_neigh` stages, and screens by rows in its dense stages (the table's screened pairs).

  The profile's ranges, which Phase 4's verdict reads: bgal's final FSC 0.143 resolution 4.03 to 4.47 Å (median
  4.03; nine of ten at 4.03, seed 6 at 4.47), strep's 3.05 to 3.52 Å (median 3.12; eight at 3.12, seed 8 at
  3.05, seed 9 at 3.52).

  *Against the first run's profile* (`A/scratch/keep/real`, at `b7533c070`; reported, not a gate). The FSC 0.143
  medians are the same (bgal 4.03, strep 3.12 Å) and seed by seed the resolutions are the same but for two
  seeds: bgal seed 2 (4.03 here, 3.98 there) and strep seed 8 (3.05 here, 3.12 there); the poor seeds are the
  same (bgal 6 at 4.47, strep 9 at 3.52). FSC 0.5: bgal median 5.06 here and 5.02 there, both 4.73 to 7.77;
  strep median 3.61 in both, 3.52 to 3.92 in both. Wall time: bgal median 292 s here (274 to 332), 285 there
  (268 to 341); strep 465 s here (437 to 513), 462 there (419 to 504). Some runs repeat the first run's
  trajectory in every count: bgal seeds 4 and 5 screen the same pairs and put the same particles on the disk as
  there, and seed 1 here has the counts of the first run's repeat of seed 1. The finals' delivery and the
  reformatting changed nothing that the dense fill's counts or the final resolutions show.

  *Against the model's ten runs a set* (the frozen set's `runs.tsv` at `603c44490`, 16 threads in one process on
  dell2; reported, not a gate). bgal there 3.98 to 5.10 Å at FSC 0.143, median 4.03, with seeds 2 and 6 the
  poor ones (4.66, 5.10); here seed 6 alone (4.47). Strep there nine at 3.12 and seed 9 at 3.35; here eight at
  3.12, seed 8 at 3.05 and seed 9 at 3.52. FSC 0.5: bgal 4.73 to 7.96 there, 4.73 to 7.77 here; strep 3.52 to
  3.81 there, 3.52 to 3.92 here. As in the first run, two CPU profiles a base and a layout apart share their
  medians and their poor seeds and differ by at most 0.63 Å in a set's worst run.

  *Does the CPU route repeat at a fixed seed in this layout? No, as in the first run.* bgal seed 1 and its repeat
  end at the same FSC 0.143 (4.03 Å, corrected 3.75) but at FSC 0.5 of 5.10 and 5.02 Å, after 108 and 103
  iterations (40 and 41 dense).

  *Phase 7's timing rule, its two numbers at this base* (section 6; written before any reshaped build exists, for
  Phase 9): from bgal seed 1 and its repeat the fill's thread-seconds over the run are 2,110.33 and 2,061.93 and
  its region's wall time 243.24 and 235.49 s. The bounds, the larger plus the difference: **2,158.73
  thread-seconds and 250.99 s**. Beside them, for the diagnosis only, the dense stages alone: 1,637.15 and
  1,694.43 thread-seconds, 183.57 and 189.20 s.

  *The routines the first run's diff touches, re-read at this base.* `git diff -w b7533c070 HEAD` of every file
  that holds or calls them (`fill_tab_range` and its callers, among them the pose student and the neighbourhood
  table; `new_pipeline` and `begin_pipeline`; `memoize_refs`; `prep_sigmas_objfun` and the pass around it in
  `refine3D_exec`; `read_reprojection_model`; the key's chain through the parameters and the UI;
  `write_seed_export`) shows only the reformatting and the order of declarations: no premise of the first run
  changed. What master changed in the 28 files the first run edited, white space ignored: the plan (master's
  update, not ported); `production/CMakeLists.txt` and `src/CMakeLists.txt` (the checks' new names in comments,
  `scripts/fsrc.py` in two lists); `scripts/run_fast_gate.sh` (the checks behind `simple_check.py all`, the
  formatter's tests); of the 24 Fortran files, 12 in format only (the formatter with `--indent` on the base's
  text gives master's text byte for byte; at preparation, without findent, 3 of them byte for byte and 9 up to
  indentation) and 12 in format and the order of declarations, with one comment in
  `simple_commanders_test_class.f90` that names `simple_check.py test_registry` (lines beyond the format: 4, 8,
  26, 2, 2, 2, 14, 46, 6, 2, 8 and 40 in the order of the plan's list).

  *The port.* Each file the first run edited: in `keep/port/<path>/`, `base` (`A/scratch/keep/src_base`'s text),
  `theirs` (`A/repo`'s), `cur` (this base's), `change.diff` (`diff -u base theirs`), `out` (`cur` with `patch -l`
  of the change, then `scripts/align_fortran_decls.py --indent`); tool `keep/tools/port_file.sh`. Two hunks did
  not apply and were done by hand: in `simple_commanders_test_highlevel_matchbench.f90` the new `device_case`
  after `identity_case` (the context's indentation had changed; the result equals `out` plus exactly the 56
  rejected lines), and in `simple_eul_prob_tab.f90` the removal of `fill_tab_range` with its contained procedures
  (815 lines; master's block holds the same lines as the base's up to format and the order of its declarations,
  checked as sorted line sets, and was removed whole). The proofs: where master changed the format only, the port
  equals the formatter on the first run's text byte for byte; where it changed more, master's own change applied
  the other way (to the formatted first-run text) gives the port with white space ignored, and the port differs
  from the formatted first-run text by exactly master's lines beyond the format (in `simple_eul_prob_tab.f90` 4 of
  its 14, the other 10 lay inside the removed routine). The indentation of the lines the first run added is the
  formatter's (findent), not set by hand. Every file of the first run (`git -C A/repo status --porcelain`, 28
  edited and 24 new):

  | # | File of the first run | Account | Proof |
  | --- | --- | --- | --- |
  | 1 | `AI_notes/notes/planned/mlx_backend_polar_matching.md` | dropped: the note is master's (decision 51) | nothing of the first run's copy taken |
  | 2 | `production/CMakeLists.txt` | merged | patch whole; master's change is elsewhere in the file |
  | 3 | `scripts/run_fast_gate.sh` | converted: only the checker of handle lifetimes kept, after `simple_check.py all`; the library's prefix read from `CMakeFiles/Makefile.cmake` | by hand (the hunk did not apply); the checker runs in the MLX build, 13 files, no finding |
  | 4 | `src/CMakeLists.txt` | merged | patch whole; master's change is elsewhere in the file |
  | 5 | `src/main/commanders/test/simple_commanders_test_class.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored |
  | 6 | `src/main/commanders/test/simple_commanders_test_highlevel_matchbench.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored; one hunk (`device_case`) by hand |
  | 7 | `src/main/commanders/test/simple_polar_matching_bench.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored |
  | 8 | `src/main/exec/simple_test_exec_class.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 9 | `src/main/mlx/simple_gpu_device.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 10 | `src/main/mlx/simple_gpu_device_mlx.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored |
  | 11 | `src/main/params/simple_parameters.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 12 | `src/main/params/simple_parameters_parse.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 13 | `src/main/params/simple_parameters_phases.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored |
  | 14 | `src/main/pftc/simple_polarft_calc.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 15 | `src/main/pftc/simple_polarft_core.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 16 | `src/main/pftc/simple_polarft_memo.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored |
  | 17 | `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored; the removal of `fill_tab_range` (815 lines) by hand, master's lines shown to be the base's up to format |
  | 18 | `src/main/strategies/search/probabilistic/simple_eul_prob_tab_tester.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored |
  | 19 | `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored |
  | 20 | `src/main/strategies/search/simple_matcher_ptcl_batch.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored |
  | 21 | `src/main/strategies/search/simple_strategy3D_matcher.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored |
  | 22 | `src/main/ui/simple/simple_ui_refine3D.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 23 | `src/main/ui/simple/simple_ui_solve3D.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 24 | `src/main/ui/simple_test/simple_test_ui_class.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 25 | `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 26 | `src/main/ui/simple_ui_params_common.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 27 | `src/utils/qsys/simple_qsys_ctrl.f90` | merged (master: format only) | port == formatter on the first run's text, byte for byte |
  | 28 | `src/utils/qsys/simple_qsys_ctrl_tester.f90` | merged (master: format and the order of declarations) | port == first run's formatted text plus master's lines, white space ignored |
  | 29 | `AI_notes/notes/planned/mlx_backend_polar_matching_report.md` | taken as it is (rewritten in Phase 9) | identical |
  | 30 | `scripts/check_mlx_seam.py` | converted to `scripts/checks/mlx_seam.py`, a check of the gate's list | rules and plants unchanged; header, messages and entry point changed |
  | 31 | `src/main/commanders/test/simple_test_pftc_host_device_fixture.f90` | taken (new) | formatted with `--indent`: white space only |
  | 32 | `src/main/mlx/simple_compute_route.f90` | taken (new) | formatted with `--indent`: white space only |
  | 33 | `src/main/mlx/simple_compute_route_tester.f90` | taken (new) | formatted with `--indent`: white space only |
  | 34 | `src/main/mlx/simple_gpu_budget.f90` | taken (new) | formatted with `--indent`: white space only |
  | 35 | `src/main/mlx/simple_gpu_budget_mlx.f90` | taken (new) | formatted with `--indent`: white space only |
  | 36 | `src/main/mlx/simple_gpu_traffic.f90` | taken (new) | formatted with `--indent`: white space only |
  | 37 | `src/main/mlx/simple_gpu_traffic_mlx.f90` | taken (new) | formatted with `--indent`: white space only |
  | 38 | `src/main/mlx/simple_gpu_traffic_tester.f90` | taken (new) | formatted with `--indent`: white space only |
  | 39 | `src/main/pftc/mlx/mlx.inf` | taken (new) | identical |
  | 40 | `src/main/pftc/mlx/simple_pftc_device_mlx.f90` | taken (new) | formatted with `--indent`: white space only |
  | 41 | `src/main/pftc/mlx/simple_pftc_refs_mlx.f90` | taken (new) | formatted with `--indent`: white space only |
  | 42 | `src/main/pftc/mlx/simple_pftc_rows_mlx.f90` | taken (new) | formatted with `--indent`: white space only |
  | 43 | `src/main/pftc/mlx/simple_pftc_tile_mlx.f90` | taken (new) | formatted with `--indent`: white space only |
  | 44 | `src/main/pftc/simple_pftc_device.f90` | taken (new) | formatted with `--indent`: white space only |
  | 45 | `src/main/pftc/simple_pftc_device_factory.f90` | taken (new) | formatted with `--indent`: white space only |
  | 46 | `src/main/pftc/simple_polarft_mlx_tester.f90` | taken (new) | formatted with `--indent`: white space only |
  | 47 | `src/main/pftc/simple_polarft_tiles.f90` | taken (new) | formatted with `--indent`: white space only |
  | 48 | `src/main/strategies/search/probabilistic/simple_eul_prob_block_driver.f90` | taken (new) | formatted with `--indent`: white space only |
  | 49 | `src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90` | taken (new) | formatted with `--indent`: white space only |
  | 50 | `src/main/strategies/search/probabilistic/simple_eul_prob_fill_tester.f90` | taken (new) | formatted with `--indent`: white space only |
  | 51 | `src/main/strategies/search/probabilistic/simple_eul_prob_tab_fill.f90` | taken (new) | formatted with `--indent`: white space only |
  | 52 | `src/main/strategies/search/probabilistic/simple_eul_prob_tile_driver.f90` | taken (new) | formatted with `--indent`: white space only |

  *After the port* (`keep/logs/chain_p8_port_builds.log`, `chain_p8_port_identity.log`, `chain_p8_final_gates.log`).
  - Builds: Release with MLX (`repo/build`), Release without MLX (`repo/build_off`, links no `libmlx`) and Debug
    (`repo/build_debug`), each with the linker's two harfbuzz lines and no other warning. The fast gate passes 15 of
    15 in each, with `decl_layout`, `omp_allocatable` and the new `mlx_seam` among the checks (`unit_pftc_align2D3D`
    on a quiet machine: 25.1 and 25.0 s with MLX, 21.1 s without, against the base's 9.5 to 9.7 s; 82.8 s in Debug
    under load: the stand-in's matrix, decision 47's cause, which Phase 9 removes). The first gate of `repo/build`
    failed (below, decision 1) and passes since the fix.
  - `align_fortran_decls.py --indent --check` on the 45 Fortran files the port added or edited: no difference.
  - Key off, `suite=fills`: the instrumented copy of the ported tree (`keep/src_p8_dump`, `keep/build_p8_dump`,
    deleted after use, logs in `keep/build_p8_dump.logs`) writes sixteen identity files, each byte for byte the
    base's (`keep/identity/p8/fills_t1/`).
  - Key off, `simulated_workflow suite=6vxx` at one thread on the frozen install `keep/frozen/p8_port`: 183 files
    the same as the base's, none differing (`keep/identity/6vxx/cmp_base_p8`); all 85 part records of its
    `refine3D` passes say "GPU library calls (process): 0" and "compute route: CPU (mlx=no)".
  - `unit_pftc_align2D3D` in the three trees: 18 groups pass, among them the first run's "polar device" (69
    assertions with MLX, 32 without) and "fill tiles", the stand-in's matrix as the first run left it (50 and 42
    assertions; 16.4 s, 11.7 s and 51.7 s in Release, Release without MLX and Debug, under a load of 8 to 12).
  - `git diff` of `simple_polarft_block.f90`, `simple_polarft_shiftrows.f90` and `simple_polarft_corr.f90`
    against this base: empty. The benchmark's suite `mlx` was not run: it fails on the old boundary rule, which is
    Phase 9's (decision 44).

  *Decisions taken under delegation.*
  1. **The gate finds the library's checker through the configure's record.** The first run's lines read
     `mlxf_DIR` from `CMakeCache.txt`; master's `cmake/MLXF.cmake` (`e99b5e034`) sets it as a plain variable, so
     the cache holds none and the gate stopped with "no check_consumer.py in the mlx-fortran prefix". The prefix
     is now taken from `CMakeFiles/Makefile.cmake`, which lists the package's `mlxfConfig.cmake` the configure read.
     `cmake/MLXF.cmake` is not a file of this phase. The checker then reads 13 files and finds nothing.
  2. **The seam check as a check of the entry point** keeps the first run's six rules and fourteen plants; it
     prints nothing when its plants are caught and the tree holds (as `omp_allocatable`), and runs before
     `decl_layout`. The header of `run_fast_gate.sh`, which lists the checks by name, is left as master wrote it
     (the port keeps only the checker's lines there); `simple_check.py --list` names the new one.
  3. **The base was measured from an export of HEAD** (`keep/src_base`) while the port was being written in the
     repository, so no edit reached a base build or run.
  4. **The final resolution at this base.** The finals' delivery (`cbc8ea711`) removed the file and the log line
     the first run's parser read. The profile's FSC columns are the final half maps' direct FSC of the line
     `>>> FINAL FSC CHECK` (the quantity the first run's columns hold); the corrected FSC of the same line is
     given beside it. The parser is the run's tool, `keep/tools/parse_real.py`.

  *For Phase 9 and the report* (found, not fixed here). The Debug gate's `unit_pftc_align2D3D` takes 82.8 s with
  the stand-in's matrix in it (decision 47's cause, measured again); the suite `mlx` still asserts the boundary
  rule (decision 44); the job-script line and the `setenv` of decision 45 are in place; `scripts/run_fast_gate.sh`
  names its checks in its header without the seam check.

  *Exit.* Both commits, MLX's and mlx-c's versions and the compilers: above. The base's identity files
  (`keep/identity/base/fills_t1/`), before-profile and the timing rule's numbers: kept and written. Every file the
  first run changed or added: the 52 rows above. The three trees build without a new warning and pass the fast
  gate with `decl_layout`, `omp_allocatable` and `mlx_seam`, and the formatter's check passes on the files the
  port added. Key off: the `suite=fills` files and the 6vxx identity are this base's byte for byte, and every
  part record says zero library calls. The stand-in's matrix passes as the first run left it. `git diff` of the
  CPU kernels' submodules against this base: empty. Files changed in the repository: 29 edited (the first run's 27
  other than this note, `scripts/simple_check.py`, and this note) and 24 new (the first run's 22 new sources, its
  report, and `scripts/checks/mlx_seam.py`).

  *In short:* master's head measures as the first run's base did; the first run's code stands on it unchanged
  in behaviour, every file accounted for, and the gate now holds the seam among master's own checks.

- 2026-12-09, **Phase 9, step 1: the fill reshaped** (decision 49; run `mlx_backend_b`, the M5 Ultra; base
  `9c8ca9ba6` with Phase 8's port; paths under `~/agent_runs/mlx_backend_b/`, `keep/` is `scratch/keep/`). The
  phase-start text of every file of the phase is in `keep/phase9_start/`; Phase 8's installs are frozen as
  `keep/frozen/p8_final` and `p8_final_off`.

  *The reading, before the first edit.* Where each local of the two drivers' `run` went:

  | Local of `run` | Driver | Goes to |
  | --- | --- | --- |
  | `fill` (the session, an allocatable local) | both | `self`: the route is an extension of the fill |
  | `slots(:)` | both | a component of the route (`slots`, a slot a thread) |
  | `blocks(:,:)`, `nblocks` | blocks | components (`blocks`, `nblocks`), cut by the private binding `cut_blocks` (it was a contained procedure outside the region) |
  | `tile` | tiles | a component (`tile`, the open tile) |
  | `l_disk(:)`, `l_prior(:)` | tiles | components (a particle of the tile) |
  | `capacity` | tiles | a component |
  | `t_region` | both | stays a local: a scalar of one call |
  | `l_doshift`, `l_map` | blocks | stay locals: scalars of one call, read in the loop |
  | `ib`, `ithr`, `ih`, `j0`, `j1`, `t0`, `t1`, `j` | both | stay locals: loop variables |
  | the locals of `process_block` (`shift_seed_b`, `temps_b`, `iptcls_b`, `i_b`, `l_bank_b`, `l_disk_b`, `l_prior_b`, `nb_loc`, `b`) and of `seed_particle` (`no_seed`, `no_bank`, `i_loc`) | both | locals of `run`, private in the parallel loop: work of one iteration |

  The contained procedures `process_block`, `seed_particle` and `finish_particle` are gone: their bodies are the
  loops' bodies, which call the stages on `self`. The bindings of `eul_prob_fill` the routes call: `new`,
  `half_range`, `particle_at`, `on_map_path`, `new_slot`, the stages `seed`, `score`, `pool`, `screen`, `keep`,
  `refine`, `refine_seeded`, `diagnose`, `temper`, the tile's `submit_tile` and `collect_tile`, then `deliver` and
  `kill_fill`. `fill_tab_range` moves the fill out of the table into a local `class(eul_prob_fill_base),
  allocatable`, calls its `run` with the table, and moves it back; while `run` runs the table holds no fill. A
  fill that stops stops the program (a `THROW_HARD`), as before; nothing recovers the table's fill.

  *As built.* `simple_eul_prob_tab.f90`: the abstract `eul_prob_fill_base` (deferred `run(self, tab, i_first,
  i_last)`, `route_name()`, `kill()`) in place of `eul_prob_fill_driver`; the component `fill`; `set_fill` (the
  table takes the fill, killing the one it held) and the private `set_default_fill` in place of the driver's
  names. `simple_eul_prob_tab_fill.f90`: `fill_tab_range` as above and the default allocation of
  `eul_prob_fill_blocks`. `simple_eul_prob_fill.f90`: `eul_prob_fill` is abstract and extends the port; its data
  and stages are unchanged. `simple_eul_prob_fill_blocks.f90` and `simple_eul_prob_fill_tiles.f90` (new): the two
  routes, each `run` the driver's `run` with `self` for the session; `route_name` gives "blocks (the CPU route)" and
  "tiles (the dense rows on the GPU)"; each `kill` releases its own components and then the fill's. The two driver
  modules are deleted. The pass (`simple_strategy3D_matcher.f90`) gives the table `eul_prob_fill_tiles` through
  `set_fill` and logs `>>> FILL ROUTE       tiles (the dense rows on the GPU)`; the benchmark's harness does the
  same (`give_tile_fill`). The bench record's key `fill driver` (tile or block) is now `fill route` (tiles or
  blocks). The table's tester (`test_fill_object`, was `test_fill_driver`) records the call in a fill with
  components (`calls`, `range`), read back from the table after the call. The other callers of what was renamed
  (the neighbourhood table, the students, the 2D tables) need no edit: they keep `new_pipeline`'s default fill.

  *Choices that were the run's to make* (argument lists and helpers; for the report's deviations):
  1. The range's counters go into the table's cost record in `deliver` (with the rows and the diagnostic), and
     `kill(self)` releases: the port's `kill` takes no table, and the table cannot be an argument beside its
     fill (section 2a); the plan's table gave `kill` both. The order of the work is unchanged: the counters are
     read before the search objects are killed.
  2. `eul_prob_fill` has a second binding of its release, `kill_fill` (non-overridable), which a route's `kill`
     calls after its own: gfortran refuses `self%eul_prob_fill%kill` on an abstract parent.
  3. The route's name is logged by the pass where it gives the tile fill (as the driver's line was), not by the
     block fill, which would log once a batch.

  *The gate* (`keep/logs/chain_p9_gate_p9s1.log`, `fills_identity_p9s1.log`, `chain_p9_timing_p9s1.log`).
  - The three trees build with no warning beyond the linker's two harfbuzz lines and pass the fast gate
    (`unit_pftc_align2D3D` 25.3 s with MLX, 21.3 s without, 80.8 s in Debug: step 2's to bring down). The install
    is frozen as `keep/frozen/p9s1`.
  - The identity files: the instrumented copy of the reshaped tree writes sixteen `suite=fills` files, each byte for
    byte the base's (`keep/identity/base/fills_t1/`). The run's identity script needed `patch -l` for the
    reformatted tree; that was its first run on this tree, not a rerun of a failed comparison.
  - `simulated_workflow suite=6vxx` at one thread on the frozen install: 183 files the same as the base's, none
    differing (`keep/identity/6vxx/cmp_base_p9s1`); its 85 part records say zero library calls.
  - The team: `suite=fills` twenty times at 30 threads, 20 of 20 identical to the one-thread entries in every
    configuration (`keep/bench/p9s1_fills_stress/`); `unit_pftc_align2D3D` at 30 threads, 18 groups, 8,273
    assertions, all pass (`keep/bench/p9s1_unit_t30/`).
  - The stand-in's matrix (`fill tiles`, still whole in the fast gate's entry at this step) passes in the three
    trees.
  - No slower (Phase 8's bounds 2,158.73 thread-seconds and 250.99 s of region): two runs of beta-galactosidase
    seed 1, 3 parts of 10 threads, the key off, on the frozen install, one after the other, started at loads of
    1.28 and 1.93: 1,950.46 thread-seconds and 222.80 s; 2,049.88 and 235.63 s. Both pass both bounds. The dense
    stages alone: 1,648.38 and 1,585.01 thread-seconds, 184.76 and 177.70 s (the base's 1,637.15 and 1,694.43,
    183.57 and 189.20). FSC 0.143 at 4.03 and 3.93 Å after 97 and 108 iterations (`keep/real/runs.tsv`, rows
    `p9s1`).
  - No type of the fill without a component but `eul_prob_fill_base`; no module of the two drivers; no
    contained procedure in either route.

- 2026-12-09, **Phase 9, step 2: the gate split and the nightly entry** (decisions 47 and 53). The fill's tester
  keeps for the fast gate one comparison, `run_all_eul_prob_fill_tests` (two states, tile capacity 7, the tile
  fill at a team of four against the block fill at one thread); the stale-tile stop stays where it was, in the
  suite `polar device` of the same entry. The matrix (one, two and four states, capacities 1, 7 and a whole half,
  one thread and a team of four), with the tile fill on the GPU where the process can use one, is
  `run_all_eul_prob_fill_matrix_tests`, the suite `fill tiles matrix` (`suite=fill_tiles_matrix`) of the new test
  program `lib_polar_matching`, wired as `lib_cart_align3D` is: the commander `commander_test_lib_polar_matching`
  with its suite table and `exec` (`simple_commanders_test_class.f90`), its UI program
  (`simple_test_ui_class.f90`), its route (`simple_test_exec_class.f90`), and the CTest entry
  `simple_add_test(lib_polar_matching library 3600 8 RUN_SERIAL ...)` with `SIMPLE_CTEST_BUDGET` at 47 (15 fast,
  1 platform, 23 highlevel, 8 library) in `production/CMakeLists.txt`. `AI_notes/policies/test_environment_policy.md`:
  the budget's number (47, 48 with GTK), the library tier's count (six `lib_<area>` suites) and the entry's row.
  Placing the GPU cases in the nightly suite is the run's choice: the fast gate keeps only the stand-in's case
  and the device's unit suite (decision 47's list).

  *The gate* (`keep/logs/chain_p9_gate_p9s2.log`, `quiet_gates_p9s2.log`). The three trees configure (the count:
  49 entries with MLX, that is 47 and the platform entries `gtk` and `mlx`; 48 without MLX) and build with no new
  warning; `scripts/simple_check.py all` (the registry among its checks) passes. The fast gate's entry
  `unit_pftc_align2D3D`, three gates a tree, each started at a one-minute load at most 2.0: 10.99, 10.93 and
  10.98 s with MLX, 10.84, 10.86 and 10.89 s without, 33.80, 33.67 and 33.81 s in Debug; the largest against the
  bounds of 12 s and 40 s: within (at step 1 it was 25.3, 21.3 and 80.8 s). Of the entry, `fill tiles` now takes
  0.9 s and `polar device` 0.7 s. `test=lib_polar_matching` passes in the three trees: the suite 15.2 s with MLX
  (50 assertions, the GPU cases run), 11.4 s without (42, the GPU cases skipped and saying so), 49.3 s in Debug
  (`keep/bench/p9s2_lib_build*/`). Installs frozen as `keep/frozen/p9s2`, `p9s2_off`.

- 2026-12-09, **Phase 9, step 3: the draws' rule** (decisions 44 and 46). The fixture's comparison
  (`compare_device_rows`, `simple_test_pftc_host_device_fixture.f90`) counts the device's changed draws and, with
  the control asked for, the host's per-pair kernel's (`gen_posterior_val`) against the block kernel on the same
  pairs, keys and temperatures; the boundary's measure, its counters and the check that a changed draw's row is
  the block kernel's own (which needed the rescored row) are gone. The rule is a binding of the comparison's
  record, `draws_within_rate`: the device's changed draws at most twice the control's plus two, and at most 10 in
  10,000 pairs. The tester `polar device` (`test_gpu_rows`) asserts it on each half and prints both counts; the
  benchmark's suite `mlx` asserts it on each case and half and writes both counts and the rule's verdict
  (`polar_mlx_check.tsv`, columns `control_changed` and `rate_rule` in place of the boundary's four).
  `block_kernel_row` is deleted with its binding and interface in `simple_polarft_calc.f90` and its body in
  `simple_polarft_tiles.f90`; `rg block_kernel_row src` finds nothing.

  *The gate* (`keep/logs/chain_p9_gate_p9s3.log`). The three trees build with no new warning and pass the fast
  gate (the tester's GPU case: 27,000 pairs a half, 0 changed draws, control 0). The suite `mlx` at 30 threads on
  the frozen install `keep/frozen/p9s3`, started at a load of 1.87, exits 0: all twelve half-cases pass every rule
  (`keep/bench/p9s3_mlx/polar_mlx_check.tsv`). Changed draws 40 to 440 against the control's 36 to 414 (their
  ratio 0.83 to 1.22, the largest at 2,500 directions, one state, even half: 123 against 101), 2.9 to 3.8 in
  10,000 pairs; rows within 3.2e-7 to
  4.0e-7 of the row's largest distance. At this step the engine still uses the library's matrix product, with the
  variable the glue still set (step 4 removes both).

- 2026-12-09, **Phase 9, step 4: no variable** (decision 45). In this order, each built and run before the next:
  - *A, the engine's own product.* The rows' engine (`simple_pftc_rows_mlx.f90`) sums each pair over the band in
    a custom kernel of its own, `simple_pftc_rows_sums` (Metal and CUDA sources of one text, the fused
    multiply-add spelled for each): a thread sums a block of four particles by four reference rows of one angular
    bin, each sum over the packed band in order, so a pair's sums depend neither on the other pairs nor on the
    GPU's matrix units. It takes the place of the one call of the library's matrix product; the rest of the
    engine (the complex bins, the full-length inverse transform, the drawing kernel) is unchanged. The device
    folder imports no matrix product of the library.
  - *The variable's two setters removed.* The job-script line (`write_gpu_exports`, its five calls and its
    tester's case) goes by restoring `simple_qsys_ctrl.f90` and `simple_qsys_ctrl_tester.f90` to this base's
    text, since the first run's change to them was only that; the `setenv` interface and its call leave the glue
    of `gpu_device`.
  - *The product check a line of the description.* The node's look keeps its 2 by 2 product, exact in float32 and
    in nothing shorter, and refuses nothing for it: `gpu_device` holds whether the library's products are full
    float32 and its description says it (`matrix products : full float32`, or `reduced precision (the device's
    engines sum on their own)`, which is what `info_machine` prints on the M5 with the variable unset). The route
    (`simple_compute_route.f90`) reads the look's usable and kernels as before and needed no edit. The
    description's table had room for eleven lines and the twelfth aborted `info_machine` on the first build of
    the step: its size is twelve now (found by running `info_machine` on the frozen install, before any timing).
  - *The seam check's rule 7* (`scripts/checks/mlx_seam.py`): a device file imports `mlxf` with an only-list, and
    the list names none of the library's procedures built on MLX's matrix product. The list, read from this
    run's export of mlx-fortran (`src/core/linalg/mlxf_linalg.f90`, `mlxf_conv.f90`, `src/core/fast/mlxf_fast.f90`):
    `matmul`, `mlx_gather_mm`, `mlx_block_masked_mm`, `mlx_segmented_mm`, `mlx_addmm`, `mlx_inner`,
    `mlx_tensordot`, `mlx_einsum`, `mlx_vecdot`, `mlx_scaled_dot_product_attention` and the seven convolutions
    (`mlx_conv1d` to `mlx_conv_transpose3d`); `mlx_vecdot` and the convolutions are listed to be safe, not because
    their MLX source was read. Two plants (a device file importing `matmul` across a continuation line, and one
    importing `mlxf` without an only-list) are caught at every run with the other fourteen.

  *The gate* (`keep/logs/chain_p9_gate_p9s4.log`, `chain_p9_bar.log`). One new warning on the first build (an
  integer division of constants in the sums kernel's grid) was removed in the code before the gate's builds; the
  three trees then build with no new warning and pass the fast gate (the tester `polar device` runs its GPU
  cases with the variable unset: 27,000 pairs a half, rows within 2e-6, no changed draw). The suite `mlx` at 30
  threads on the frozen install `keep/frozen/p9s4`, the variable unset: all twelve half-cases pass, the rows
  within 1.59e-7 to 1.60e-7 of the row's largest distance (3.2e-7 to 4.0e-7 with the library's product), changed
  draws 33 to 414 against the control's 36 to 414, the rate rule held in every half-case
  (`keep/bench/p9s4_mlx/`). `rg -i 'MLX_ENABLE_TF32|setenv|putenv' src production scripts`: no hit for MLX; the
  hits are master's own (`simple_rnd.f90` sets and unsets `SIMPLE_SEED`, the test dispatcher sets the variables a
  test program asks for, `scripts/add2.tcshrc.template` is a shell template for users).

  *The bar*: the suite at 30 threads, four runs interleaved, each started at a one-minute load at most 2.0 (1.26
  to 1.98) with nothing else of the run on the machine: the matrix-product form (the frozen install of step 3's
  end, `keep/frozen/p9s3`, started by the run's script with `MLX_ENABLE_TF32=0`, ruling R8) and the engine's own
  product (`keep/frozen/p9s4`, the variable unset). The device's time a pair in microseconds:

  | Directions, states | matrix product, runs 1 and 2 | own product, runs 1 and 2 | ratio of the means |
  | --- | --- | --- | --- |
  | 1000, 1 | 0.2434, 0.2443 | 0.1821, 0.1748 | 0.732 |
  | 1000, 2 | 0.2077, 0.2106 | 0.1461, 0.1480 | 0.703 |
  | 1000, 4 | 0.1911, 0.1913 | 0.1320, 0.1303 | 0.686 |
  | 2500, 1 | 0.2016, 0.2016 | 0.1414, 0.1389 | 0.695 |
  | 2500, 2 | 0.1868, 0.1867 | 0.1266, 0.1246 | 0.673 |
  | 2500, 4 | 0.1795, 0.1791 | 0.1190, 0.1191 | 0.664 |

  The largest ratio is 0.73 against the bar of 2.0: A is kept, and it is faster (the library's product went
  through a batched product of one particle a batch element). Decision 45's B is not needed; nothing is asked of
  mlx-fortran for it (`keep/bench/bar_mm1`, `bar_own1`, `bar_mm2`, `bar_own2`).

- 2026-12-09, **Phase 9, step 5: what a tile has in evaluation** (decision 48). First the measure, built and run
  on the code as it was: the traffic's `reset_peak` (its glue calls `mlx_reset_peak_memory`), the budget's
  `resident_bytes`, the suite `mlx` reading MLX's peak over its device checks less the resident references and
  writing it beside the budget's tile (`peak_less_refs`, `tile_bytes`, `memory_rule`) and failing a case above
  it, and the pass's bench record writing the tile and the resident bytes for the real-data summary
  (`keep/tools/gpu_summary.py` prints the rule). Before the rework (frozen `keep/frozen/p9s5pre`, the suite at
  30 threads at a load of 1.88): MLX's peak less the references 1.71 to 2.38 GB against a tile of 1.07 GB, every
  case above it (`keep/bench/p9s5_before/`). Then the rework:
  - `submit_rows` (`simple_pftc_tile_mlx.f90`) evaluates each engine tile against each reference tile and waits
    for it before the next (`mlx_eval` in place of `mlx_async_eval`), so one product is in evaluation, which is
    what `tile_capacity` counts; each product's results stay on the device as they are (an array of handles by
    reference tile and engine tile), and `collect_rows` fetches them piece by piece, so the two concatenations
    and their copies are gone.
  - `transient_bytes` (`simple_pftc_rows_mlx.f90`) counts every array of an evaluation as if all were alive at
    once: a pair's sums, complex bins, their contiguous copy and the weighted ones (8 bytes a bin each), the
    full-length complex transform (8 a rotation, which the count left out) and its real part (4 a rotation), the
    variates' contiguous copy (4) and the results (12), and the engine tile's particle terms.
  - The tile holds allocatable arrays of the library's handles, which the library's checker of handle lifetimes
    refuses without a defined assignment (its binding contract); a tile is never copied, so its defined
    assignment stops (`assign_tile`).
  - The pass resets MLX's peak once the references are loaded, so the bench record's peak is the fills' (the
    references are the resident bytes the rule subtracts); this is the production caller of `reset_peak`.
  After it (frozen `keep/frozen/p9s5post`, load 1.92): MLX's peak less the references 0.235 to 0.254 GB in the
  twelve half-cases, all within the tile; the rows and the changed draws are the same numbers as before the rework
  (the same pairs in the same order); the device's time a pair 0.13 to 0.19 µs against 0.12 to 0.18 µs before
  (about 7 % slower; a slower engine is not a stop, decisions 8 and 29). The tile's capacity is smaller where the
  larger count binds (3,648, 3,456 and 2,624 particles against 3,968, 3,712 and 2,816 in the three largest
  cases). The step's gate is the three trees built and gated and the suite on the frozen install `p9s5`,
  reported with step 6.

- 2026-12-09, **Phase 9, step 6: Phase 3's exit, again; and the phase's exit.** Two last edits came from the
  first real-data run of the step (on the install `keep/frozen/p9s5`): the pass's bench record wrote the resident
  bytes when it was written, after the calculator had released its device, so it said 0; the pass now keeps the
  resident bytes it reads when the references are loaded (`gpu_resident` in `simple_strategy3D_matcher.f90`).
  The final tree was then built in the three configurations, gated and frozen as `keep/frozen/p9final` and
  `p9final_off`, and everything below ran on it (`keep/logs/chain_p9_final.log`).

  *The dense acceptance* (section 6, with decision 44's rule and decision 48's memory rule; the suite `mlx` at 30
  threads on the frozen final install, the variable unset, started at a load of 1.99;
  `keep/bench/p9final_mlx/polar_mlx_check.tsv`), the twelve half-cases (1,000 and 2,500 directions, one, two and
  four states, both halves, 256 particles), beside the first run's stop (`A/scratch/keep/bench/p3_mlx_final/`):

  | Rule of section 6 | Bound | This run | First run |
  | --- | --- | --- | --- |
  | largest difference of a particle's row, relative to its largest distance | 2e-6 | 1.59e-7 to 1.60e-7, passes | 3.2e-7 to 4.0e-7 |
  | cells outside `1e-6 + 1e-6*abs(host)` (reported) | | 0 | 0 |
  | changed draws, at most twice the control's plus two (decision 44) | | 33 to 414 against 36 to 414 (ratio 0.80 to 1.36; the closest case 27 below its bound), passes | 40 to 440 against 36 to 414 (not then the rule) |
  | changed draws, at most 10 in 10,000 pairs | 10 | 2.5 to 4.1, passes | 2.9 to 3.8 |
  | a changed draw's distance from a boundary | withdrawn (decision 44) | not measured | fails, up to 1.76e-5 |
  | invalid rows and entries agree in kind | 0 | 0, passes | 0 |
  | repeatability, same bytes | | yes, passes | yes |
  | a pair's row in tiles of two sizes (the capacity and 7) | same bytes | same bytes, passes | same bytes |
  | thread identity of the GPU route's table (the matrix's GPU cases, one thread and a team of four) | same bytes | same bytes, passes (`lib_polar_matching`) | same bytes |
  | no variable: every item with `MLX_ENABLE_TF32` unset | | yes | the glue set it |
  | memory: MLX's peak less the resident references, at most the budget's tile | 1.07 GB | 0.235 to 0.254 GB, passes | 3.1 GB on average, 7.7 GB at most, in the real-data run |
  | the engine's own product against the matrix product (step 4) | 2.0 | 0.66 to 0.73 | |

  The device's time a pair 0.13 to 0.20 µs, the block kernel's at the full team 0.86 to 0.88 µs; tile capacities
  2,624 to 4,096 particles.

  *One `solve3D mlx=yes`* of beta-galactosidase, seed 1, 3 parts of 10 threads, the commands of the frozen set,
  the variable unset, started at a load of 1.63 (`keep/real/p9final/bgal_s1_mlxyes/`, the bench records in
  `keep/p9_runs/p9final_bgal_s1_mlxyes_BENCH/`, their summary `p9final_bgal_s1_mlxyes_gpu_summary.txt`): exit 0 in
  291.8 s; final FSC 0.143 at 4.03 Å (corrected 3.67 Å), FSC 0.5 at 4.95 Å, after 104 iterations, 40 of them
  dense; this run's before-profile has bgal at 4.03 to 4.47 Å (median 4.03) and its seed 1 at 4.03 Å in both
  runs. One run; the verdict is Phase 5's ten. All 120 dense part records: route "GPU (mlx=yes)", fill route
  "tiles", 2 to 4 tiles a pass. The fill by stage against the base's seed 1 (the dense stages 3, 4 and 5):

  | Dense stage | score thread-s, base / GPU | refinement thread-s, base / GPU | region s, base / GPU |
  | --- | --- | --- | --- |
  | 3 (14 iterations) | 62.6 / 2.4 | 199.4 / 199.0 | 29.4 / 23.0 |
  | 4 (15 iterations) | 71.3 / 2.8 | 164.5 / 168.2 | 26.7 / 20.1 |
  | 5 (11 and 11 iterations) | 364.0 / 8.7 | 775.3 / 752.9 | 127.5 / 88.8 |
  | dense, all | 497.9 / 13.9 (the host's share of the device calls) | 1,139.2 / 1,120.1 | 183.6 / 131.9 |

  The score leaves the host; the refinement (the screen and the searches, Phase 4's and 6's subjects) is the
  fill now. The bytes a part an iteration, mean (largest): reference terms 394 MB (1.16 GB), particle terms 32 MB
  (89 MB), variates 3.4 MB (7.7 MB), dense results fetched 10 MB (23 MB), pooled pairs and screen results 0. The
  budget: a share of 21.9 GiB of 77.8 GiB over 3 parts, the tile 1.0 GiB, the cache's cap 20.9 GiB. Memory
  (decision 48): MLX's peak a pass, taken from the references' load on, less the resident references, 0.124 to
  0.207 GB (mean 0.146) against the tile of 1.07 GB in all 120 records: passes. The resident references 0.11 to
  1.16 GB. The `solve3D` process's peak resident set 7.40 GB (`time.txt`); the parts' own resident sets are in
  their bench records. Start-up a pass: the look 0.030 s, the references 0.06 s on average.

  *The exit.*
  Each step's gate passed (the entries above). On the final tree:
  - The three trees build with no warning beyond the linker's two harfbuzz lines and pass the fast gate, three
    times each on a quiet machine (each gate started at a one-minute load of 1.60 to 1.99): `unit_pftc_align2D3D`
    11.06, 10.99 and 11.01 s with MLX, 10.77, 10.78 and 10.78 s without, 33.83, 33.70 and 33.88 s in Debug: the
    largest within the bounds of 12 s and 40 s (`keep/logs/quiet_gates_p9final.log`). `decl_layout`,
    `omp_allocatable` and `mlx_seam` pass among the gate's checks; `align_fortran_decls.py --indent --check` on
    the 43 Fortran files the run's diff adds or edits: no difference.
  - `test=lib_polar_matching` (the stand-in's matrix and the GPU route's table at one thread and at a team)
    passes in the three trees: 15.4 s with MLX, 11.3 s without, 49.5 s in Debug (`keep/bench/p9final_lib_*`).
  - Key off: the sixteen `suite=fills` identity files of the instrumented copy of the final tree are the base's
    byte for byte (`keep/logs/fills_identity_p9final.log`); `simulated_workflow suite=6vxx` at one thread on the
    frozen final install, 183 files the same as the base's, none differing (`keep/identity/6vxx/cmp_base_p9final`),
    and its 85 part records say zero library calls. Phase 7's three items for the reshaped fill passed at step 1.
  - `rg -i 'MLX_ENABLE_TF32|setenv|putenv' src production scripts`: no line sets a variable for MLX; the hits are
    master's (`SIMPLE_SEED` in `simple_rnd.f90`, the test dispatcher's variables of a test program, the users'
    shell template `scripts/add2.tcshrc.template`).
  - No type of the fill without a component but `eul_prob_fill_base`; no module of the two drivers;
    `block_kernel_row` gone.
  - The probe of skill `simple-dead-code` on what this phase made public (`gpu_traffic%reset_peak`,
    `gpu_budget%resident_bytes`, `eul_prob_fill%kill_fill`, `eul_prob_tab%set_fill`, the module entity
    `eul_prob_fill_tiles`), on a copy of the tree built without MLX (`keep/probe/probe.log`, two runs: the first
    stopped at the two routes, which were then accepted): each has a production user (the pass in
    `simple_strategy3D_matcher.f90`, the two routes); none is public for a test alone. The fixture's
    `draws_within_rate` and the tester's `run_all_eul_prob_fill_matrix_tests` are test code. Public entities of
    the first run that only test code names (candidates by search, not probed, for the maintainer):
    `gpu_budget`'s `share_bytes` and `cache_bytes`, `gpu_traffic`'s `bytes_sent`, `bytes_fetched`,
    `startup_seconds` and `gpu_library_calls`.
  - `git diff` of `simple_polarft_block.f90`, `simple_polarft_shiftrows.f90` and `simple_polarft_corr.f90` against
    this base: empty.
  - The rows of this note's file table and of the maintainer's copy (`spec/file_table.md`): the same.

  Files changed in Phase 9 (the plan's rows): the fill (`simple_eul_prob_tab.f90`, `simple_eul_prob_tab_fill.f90`,
  `simple_eul_prob_fill.f90`, new `simple_eul_prob_fill_blocks.f90` and `simple_eul_prob_fill_tiles.f90`,
  deleted `simple_eul_prob_block_driver.f90` and `simple_eul_prob_tile_driver.f90`, `simple_eul_prob_tab_utils.f90`,
  the testers `simple_eul_prob_tab_tester.f90` and `simple_eul_prob_fill_tester.f90`); the pass
  (`simple_strategy3D_matcher.f90`); the calculator (`simple_polarft_calc.f90`, `simple_polarft_tiles.f90`); the
  device (`src/main/pftc/mlx/simple_pftc_rows_mlx.f90`, `simple_pftc_tile_mlx.f90`); the general classes
  (`simple_gpu_device.f90` and its glue, `simple_gpu_budget.f90`, `simple_gpu_traffic.f90` and its glue); the
  job scripts (`simple_qsys_ctrl.f90` and its tester, back to this base's text); the tests
  (`simple_test_pftc_host_device_fixture.f90`, `simple_polarft_mlx_tester.f90`, `simple_polar_matching_bench.f90`,
  `simple_commanders_test_highlevel_matchbench.f90`, `simple_commanders_test_class.f90`,
  `simple_test_ui_class.f90`, `simple_test_exec_class.f90`); `production/CMakeLists.txt`;
  `scripts/checks/mlx_seam.py`; `AI_notes/policies/test_environment_policy.md`; this note and the report.
  No job of the run is left running; `keep/` holds the frozen installs `p8_final`, `p9s3` (the matrix-product
  arm) and `p9final`, the base's identity files and 6vxx run (`identity/base`, `identity/6vxx/base_a`), the
  before-profile's runs and tables (`real/`), the suites' tables (`bench/`), the tools and the logs.

  *In short:* the fill is one object with its data and two routes as its extensions; the fast gate is back within
  its bound with the matrix in a nightly entry; the changed draws are judged against the host's own kernels and
  pass; SIMPLE sets no variable for MLX, and its own product is more accurate than the library's and faster;
  what a tile holds in evaluation is what its capacity counts; Phase 3's exit passes on the final tree, and the
  key off is still byte for byte the base.

### 2026-12-09, the read of the second run, and what was fixed in master's working tree

Not a phase: the maintainer's read of `mlx_backend_b` (its `review/full.diff`, 52 files), done with Claude in the
maintainer's session, and the fixes made after it. Nothing committed.

- *Against the rulings.* Decisions 44 to 50 and 53 are in the code as ruled: the fill is one object held by the
  table (the port in the table's module, `eul_prob_fill` with the data and the stages, the two routes as
  extensions with their own state, `fill_tab_range` moving the fill out for the call); no variable is set and the
  seam check refuses the library's matrix products in device code; the gate keeps one fill case and the matrix is
  the nightly entry; `block_kernel_row` is gone; the tile's evaluation memory is inside its capacity's count.
- *The run's numbers against its logs.* The suite's twelve half-cases (agreement 1.6e-7, changed draws 33 to 414
  against the control's 36 to 414, at most 4.1 per 10,000), the bar's four runs (the engine's own sums at 0.66
  to 0.73 of the `matmul` form's time), the memory rule (0.24 GB against the 1.07 GB tile in the suite, 0.12 to
  0.21 GB in the run), the gates' entry times (11.0 s Release, 33.9 s Debug) and the real-data rows were read in
  `scratch/keep` and are as the Progress entries say. bgal seed 1 with `mlx=yes`: fill thread-seconds 1,545
  against the base's 2,062 and 2,110, the dense region 132 s against 184 and 189 s, wall 272 and 292 s against
  277 to 332 s (inside the run-to-run spread), final resolution 4.03 A on both routes.
- *Findings, all fixed in the working tree.*
  1. The gate found mlx-fortran's checker by reading `CMakeFiles/Makefile.cmake`, which only the Makefile
     generator writes. `cmake/MLXF.cmake` now records the install in the cache (`SIMPLE_MLXF_PREFIX`) and
     `scripts/run_fast_gate.sh` reads it there. `cmake/MLXF.cmake` was outside the run's file table; the
     maintainer's session edited it.
  2. The node's look no longer refused a GPU that evaluates the small product wrongly (it only recorded whether
     the product is exact). A product further than a hundredth from the host's is refused again; a reduced
     mantissa (a thousandth) is not, and is described.
  3. The nightly GPU test accepted in-plane indices differing in up to 2 % of the entries, a number without an
     origin. It is now decision 44's cap, 10 per 10,000 entries, and two more for a table this small (measured
     on the M5: none of 480, one of 960).
  4. The tile port said a submit returns and a collect waits. Since step 5 the MLX tile evaluates every product
     inside the submit; the comments say so, and that a caller plans no host work between the two calls. Phase 4
     must not assume an overlap there.
  5. `pftc_tile_mlx`'s defined assignment (asked for by mlx-fortran's checker of a type with allocatable
     handles) refused behind a condition that was always true; it refuses plainly.
  Also: the policy's tier table and budget paragraph name the capability-gated entry `mlx`.
- *Built and run in master's tree* (the existing Debug build with MLX, mlx-fortran `c7f3058`): the build without a
  warning; the fast gate 15 of 15 (`unit_pftc_align2D3D` 34.8 s), the static checks and the library's consumer
  check (13 files, no finding) with it; `test=gpu_route` 4 groups, 109 assertions; `test=lib_polar_matching` 50
  assertions, the GPU against the CPU with no in-plane index of 480 differing and one of 960. Not run there: a
  Release build, the real-data runs, the build without MLX.
- *Left as they are.* Both routes allocate and release their slots in the same lines (the parent could hold
  them); `eul_prob_fill%new` does not release first and two of its messages still name `fill_tab_range`;
  `fill_tab_range` does not check that the table holds a fill. The fast gate's entry is at 11.0 s of its 12 s.
- *Master.* The diff applied to `9c8ca9ba6` without a reject. `origin/master` was three commits ahead at the
  time (`8796c9c8f`): they touch `cmake/MLXF.cmake` and `simple_eul_prob_tab_utils.f90` in other lines than
  this change does.

### 2026-12-09, the architecture after the read: the maintainer's questions

Asked of the code in master's working tree before its commit; each answered with the options and ruled.

1. *"simple_gpu_budget_mlx # why is this small module needed?"* It held one line, `mlx_set_cache_limit`, behind
   the seam's rule that a host module names no library; the budget was otherwise arithmetic. Ruled ("Yes, make
   change B"): the budget computes and speaks to no library, and the device that counts on it sets the cache's
   cap after every change of what is resident (`pftc_device_mlx%hold`: the budget's count, then the cap). The
   submodule and its stub are deleted. The cap is first set when the device is made, not when the budget is;
   a budget made beside the host stand-in no longer touches MLX's cache. A later device class sets the cap the
   same way.
2. *"simple_gpu_traffic_mlx # same question, why is this needed?"* It held three calls (MLX's peak memory, its
   active memory and the peak's reset) that host code made through the traffic object: the matcher's reset once
   the references were loaded, the bench record's two lines, the harness's reset and read around a device check,
   the device tester's leak checks. Ruled ("Yes, option B"): the traffic stores and reports and speaks to no
   library (`note_memory`, `peak_bytes`, `active_bytes`; -1 when no device noted a figure, as in a build without
   MLX or on the CPU route), and device code records. `pftc_device_mlx` notes MLX's active memory when it is
   made, after a load and after its release; `pftc_tile_mlx` resets MLX's peak at its submit and notes the peak
   and the active memory at its collect, so the pass's peak is the largest of any one tile, which is the figure
   decision 48's memory rule judges against the budget's tile (before: the peak since the references' load).
   The submodule and its stubs are deleted and the matcher's reset line with them; the harness starts a check
   from a new record; the tester's baseline is what the device recorded when it was made. The bench record's
   two keys are unchanged. A host caller can no longer ask for a figure at a moment of its own: it reads what
   the device last recorded. About three more library calls a tile and three a device.
3. *"simple_gpu_device_mlx # why can this not be folded into simple_gpu_device?"* Nothing but the seam's rule
   of this plan kept them apart (a host module names no library, so the calls sat in a glue submodule). Ruled
   ("Yes, fold it"): one module, `simple_gpu_device`, with its imports from mlx-fortran and the bodies that call
   it under `USE_MLX` and the branch without the library beside them; the submodule is deleted. It is the one
   file outside a class's device folder and its factory that names the library, because the look at the node
   happens before any device exists. The seam check knows it by its path (kind `look`): `USE_MLX` only in
   factories and the look, `use mlxf` only in device folders and the look, and a file named `*_mlx` or a name
   ending in `_mlx` outside a device folder is a violation, in `src/main/mlx/` too; the look may import the
   library's matrix product, which it describes. No glue submodule is left: decision 16's and 17's glue of the
   general classes is replaced by this. Cost taken: a change of the look recompiles the modules that import it
   (the matcher's batch module, `info_machine`'s commander, the testers).

4. *"what parameter constants are re-used across modules and should be put in a defs module?"* Five were
   written in more than one module, four of them once in host code and again in the device, so that a change
   on one side would have moved the GPU route away from the CPU route without a compile error. Ruled ("Yes,
   both"): each has one home, with its value unchanged.
   A new `src/defs/simple_defs_pftc.f90` holds the calculator's: the references' halves (`REF_EVEN`, `REF_ODD`,
   `N_REF_PARITIES`, out of `simple_polarft_calc`; the device's `NHALVES` and its bare `merge(1, 2, l_even)`
   use them), the invalid distance `PFTC_DIST_INVALID` (the largest real), the bound below which a distance is
   valid `PFTC_DIST_VALID_BELOW` (a tenth of it; it was written in the table, the fill, the fixture, six
   routines of the table's utilities and the device) and the distances' ceiling `PFTC_DIST_CEILING`
   (`-log(TINY)`; the calculator's `euclid_dists_from_crvec` and the device's kernel, which spelled `TINY` as a
   literal).
   `simple_defs.f90` holds two that are not the calculator's. `EXP_NEG_XCUT` (80) is the argument bound of
   `exp_neg_array`, whose owner is the general routine in `simple_math`: from there on a weight is exactly 0.
   It replaces that routine's local, the shift rows' `SR_ARGMAX`, the literals of the table's utilities and the
   device's `ARG_CUTOFF`; the testers keep their own 80, which states the rule independently. `GIB` is a unit:
   it replaces the budget's constant, two testers' locals and the literal on five lines of the 2D and 3D
   matchers and the refine3D strategy.
   The seam's rule 4 lets a device file import its own class's constants (`simple_defs_<class>`) and no other
   class's; the check has a plant for the other class's. Left as they were: `posterior_weights` keeps its
   `invalid` argument (its callers pass the constant), and the sizes written with a real `1024` are other kinds.
   The same threshold was written at eight more sites outside the MLX work (the 2D table, the marginal, the
   class and pose student strategies, the pose and polar students); ruled ("Yes, those too"): they use
   `PFTC_DIST_VALID_BELOW` as well, so no host module outside the testers spells the threshold. The testers
   that state a rule on their own keep their literals.
5. *"simple_polarft_mlx_tester: what is going on with all the extensions of forked_process?"* Each was one
   scenario of the device's contract that has to run in a process of its own, since four of the five must stop
   it; the run wrote a data-free type with one bound procedure for each, and their bodies repeated one frame.
   Ruled ("Yes, one type"): one `pftc_contract_child` that holds its scenario, one `execute` with a case a
   scenario (each scenario's calls and order unchanged), and `test_stops` as a loop over a table of scenario,
   process name, expected status and message. The five cases and their five assertions are the same; the
   tester is 50 lines shorter.
6. After the commit, three module variables the run had added, on the maintainer's word (the first "inserted in
   the middle of a long list of parameter constants", then "fix those too"). None is left:
   the bench's `device_failures` is a local of its entry, passed to `device_case`; the node test's key comes
   through its entry (`run_all_gpu_node_tests` for `auto`, `run_all_gpu_node_required_tests` for `yes`, both
   on one private `test_gpu_node(key)`) and `set_gpu_node_key` is gone; the traffic's process-wide tally of
   library calls is gone with `gpu_library_calls` and `tally_library_calls`. The look counts its own calls
   (`gpu_device%library_calls`), the pass hands them to its traffic (`called_by_look`), and the bench record's
   first line is "GPU library calls (look and pass)", the device's calls with the look's, where it was
   "GPU library calls (process)". A pass with the key off still writes 0 there. In a process that runs
   several passes the line is now each pass's count and no longer a running total. `simple_gpu_device` no
   longer imports the traffic.
7. The maintainer's style edits in `simple_polar_matching_bench.f90` (2026-12-09), and "comments should be short
   and self-contained, not refer to other docs. This is a rule that should apply to the whole library", with
   "this should be extended rather than you layering something else on top of what already exists". Done in the
   existing machinery: `scripts/align_fortran_decls.py` aligns a type's components by type, attributes and
   `::`, also across a group comment; neighbouring trailing comments share a column while their code lengths
   lie within 12 columns; a continued declaration is a run of its own; an OpenMP-guarded import joins the
   imports. Its fixtures follow (19), and the library was formatted with it: whitespace only in 407 sources.
   The skills `simple-fortran-style` and `simple-modern-fortran` state the rules, the second the comment rule,
   and `AI_notes/guides/how2write_agent_plans.md` tells a plan to keep its numbers out of the code. The bench module
   and the MLX work's own files cite no document any more. Not done: the 500 or so other comment lines of the
   library that cite a document, and a gate check for the rule.
8. The Codex review of `de354e3ec..794c03e63` (2026-12-09, ten findings), each checked against the code; all ten
   held, the CMake one at the source level only.
   1. Kernels and `mlx=auto`: the route takes no GPU without custom kernels where the step needs them
      (`compute_route%look`, `needs_kernels`); the device compiles and runs both kernels once at the load
      (`pftc_rows_mlx%prove`), where a refusal is a refused load and the CPU route under `auto`; a tile that fails
      later stops with the library's message. No test forces a driver's refusal of the real kernels.
   2. A CUDA card's memory is read from `total_memory`. Not run on NVIDIA.
   3. A budget too small for one engine tile is a refused load, checked before anything is uploaded; the tile's
      inner sizes do not shrink. Tested at the least budget (64 MiB): the fixture scores within it, and rows of
      96 bins are refused.
   4. A distance that is not finite is invalid on the device, drawn and least; the host's row minimum now takes
      its finite distances as its draw does.
   5. The CUDA host compiler's C++ runtime is taken only when it is the newer of the two. The version comparison
      was run alone; no CUDA configure was.
   6. A tile is submitted and collected only by the device that opened it (`pftc_device%owns`), against a stamp
      that survives the calculator's kill (`ref_life`).
   7. Reference tiles that hold no requested reference are neither scored nor fetched.
   8. The fill's routes own their work of the dense rows (`eul_prob_fill%new_work`): the block route keeps no
      references-by-particles array of minima and copies none, the tile route allocates no block buffers.
   9. The GPU fill's test asserts the refined entries, assigned poses and extras (the same but for two of each)
      and their values (within 2e-6; measured 8.2e-8 on the M5).
   10. The seam check reads a renamed import's exported name.
   Beside the findings: the device reads MLX's active memory after `mlx_synchronize`, since evaluated work gives
   its buffers back when its queue has run (the lifecycle test failed in five of six runs without it).

With these: `scripts/fsrc.py` lists a tracked Fortran file only while it is in the working tree, so the
layout check does not stop on a file deleted and not yet staged.

### 2026-12-09, the base closed for the third run

Not a phase: the maintainer's session, on master `8a9cb7f03` (pushed), mlx-fortran `c7f3058`, MLX 0.32.4 and
mlx-c 0.8.0 on the M5. Until this entry every build named in items 6 to 8 above was the Release tree with MLX
(two commit messages and item 8's entry called it Debug in error).

| Tree | Build | Fast gate | `gpu_route`, `mlx=auto` | `gpu_route`, `mlx=yes` | `lib_polar_matching` |
| --- | --- | --- | --- | --- | --- |
| M5, Release with MLX | no warning | 15 of 15 | 134 assertions pass | 134 pass | 58 pass |
| M5, Debug with MLX | no warning | 15 of 15 | 134 pass | 134 pass | 58 pass |
| M5, Release without MLX | no warning | 15 of 15 | 89 pass (the CPU route) | fails its node test, as written: one of 88 | 42 pass, the GPU fill skipped |
| dell (x86 Linux, GCC 15.2), Release without MLX | no warning | 15 of 15 | not run | not run | not run |

The Linux tree was an export of master's head built under `~/agent_runs/mlx_linux_gate` on dell at load 0.00
(decision 56). This closes the gate "an OFF build with its fast gate on x86 Linux before a commit" for
`8a9cb7f03`. Not run: any NVIDIA host (the next section), real data at this commit (Phase 10).

### 2026-12-09, Phase 10, the base and the GPU route as it stands: done

The third unattended run (`mlx_backend_c`), on the M5 Ultra. Paths below are under the run's directory
`~/agent_runs/mlx_backend_c/`; `keep/` is its `scratch/keep/`, and `B/` the second run's directory
`~/agent_runs/mlx_backend_b/` (read only). The phase measured and changed no code: the only file it edited is this
note. Words used below: a *part* is one of the worker processes a distributed `solve3D` iteration starts (here 3
parts of 10 threads unless said); the *dense table* is the probability table of `refine=prob`, whose *fill* scores
every particle against every reference direction (the *score*, the stage the GPU route moves to the GPU) and then
screens and refines the best few (the *screen* and the *searches*, still on the host's threads); *thread-seconds*
add the time of every thread; the fill's *region* is the wall time of its parallel region; *bgal* is
beta-galactosidase, *strep* streptavidin; *FSC 0.143* is the resolution, in Ångström, where the Fourier shell
correlation of the two half maps falls to 0.143 (smaller is better).

*In short:* master's head builds, passes its gates and repeats the second run's base; the GPU route as it stands
passes the dense rows' verdict on both sets (bgal median 4.03 Å, strep 3.12 Å, no run outside the widened
range); and the wall account answers the question of decision 54: on the dense iterations of bgal seed 1 the GPU
route took 18.7 s off about 140 s of the iterations' wall time (13 %). The 52 to 55 s the fill's region loses is
a sum over three parts that run at the same time, so at most a third of it can leave the wall; the slowest part
loses 21.8 s of fill, gives back 4.0 s to the GPU's start-up, and the iteration's wall follows it. On a whole run
that gain is smaller than the run-to-run spread of the stages the GPU route does not touch, which is why one run
showed nothing.

*Rulings applied here for the first time* (`spec/rulings.md`): R1 (the maintainer's checkout was only read, its
`.deps/` copied without `mlx/`; the load recorded with every timing); R2 (every timed step waited for a one-minute
load of at most 2.0, recorded in `run_info.txt` of each run and in the logs); R3 (the heads are the ones the
entry "the base closed for the third run" names, so there was no log between them to read); R6 (`~/data`,
`~/data2`, `~/src/mlx-fortran` and `B/` only read; mlx-fortran through `git archive`); R7 (this note's Progress is
the only edit; its file table was compared with `spec/file_table.md`: the same rows); R8 (every run started with
`env -u MLX_ENABLE_TF32`); R9 (the before-profile below is this run's reference, B's its control); R10 (the
twenty `mlx=yes` runs were run once each, in seed order, interleaved with nothing; none failed).

*The commits and the machine.* SIMPLE `8a9cb7f031435f46d3c85176290ba096773033ae`; the launch difference is this
note only (the maintainer's update of decisions 54 to 58), so the base's code is the commit's. mlx-fortran
`c7f3058bc7f3f06939d660983eff64b207eec831`, its checkout clean, exported to `keep/src_mlxf` and given to every
build with MLX as `SIMPLE_MLXF_SOURCE_DIR`. Homebrew's MLX 0.32.4 and mlx-c 0.8.0; gfortran 16.2.0 (Homebrew
GCC), CMake 4.5.1, Python 3.15.2, findent on the path; macOS 27.2.1 on the Apple M5 Ultra (30 cores, 96 GB).
Load at the start 2.53; the maintainer's own processes were light throughout (the run's parts were the load).

*The base builds and gates* (`keep/build_base*.logs/`, `keep/logs/quiet_gates_p10.log`), from one export of HEAD
(`keep/src_base`): Release with MLX (`keep/build_base`), Release without MLX (`keep/build_base_off`) and Debug with
MLX (`keep/build_base_debug`). No compiler warning in any; the linker's two lines about Homebrew's harfbuzz (GTK)
in each, as at the earlier bases. The tree without MLX links no `libmlx`; the trees with it link Homebrew's
`libmlxc`. The configure names no commit of the exported library (an export has no `.git`), as before.

| Tree | Fast gate | `unit_pftc_align2D3D` in the gates (bound) | `gpu_route mlx=auto` | `gpu_route mlx=yes` | `lib_polar_matching` |
| --- | --- | --- | --- | --- | --- |
| Release with MLX | 15 of 15, four times | 11.29 and 11.29 s on a quiet machine; 11.97 and 11.57 s under the builds' load (12 s) | 134 assertions pass | 134 pass | 58 pass, 15.2 s |
| Release without MLX | 15 of 15, four times | 11.10 and 11.02 s quiet; 11.75 and 11.34 s under load (12 s) | 89 pass, the CPU route | fails one of 88, the node test, as written | 42 pass, 11.3 s, the GPU fill skipped |
| Debug with MLX | 15 of 15, twice | 34.29 s quiet; 36.06 s under load (40 s) | 134 pass | 134 pass | 58 pass, 49.4 s |

The counts are the maintainer's of the same commit. `scripts/simple_check.py all` in the repository (the gates ran
from the export, which has no `.git`): every check passes, `comment_refs` among them. `simple_exec
prg=info_machine` of the base build (`keep/logs/info/info_machine_base.log`): Metal, `applegpu_g17d`, 96.0 GiB,
largest buffer 58.3 GiB, working set 77.8 GiB, "usable: yes, custom kernels included", matrix products "reduced
precision (the device's engines sum on their own)".

*On the base build* (`keep/logs/chain_p10_checks.log`). `unit_pftc_align2D3D`: 18 groups, 8,237 assertions pass
(`keep/bench/p10_unit_base`). `suite=fills` at one thread from the instrumented copy (`keep/src_base_dump`, B's
15-line `keep/patches/fill_identity_dump.patch`, built as `keep/build_base_dump`): sixteen identity files in
`keep/identity/base/fills_t1/`, each byte for byte the second run's base file (the commits between changed no
result of the CPU fill); at 30 threads all 96 configurations give the one-thread entries (`keep/bench/p10_fills_t30`).
`simulated_workflow suite=6vxx` at one thread, base against base: 183 files the same, none differing
(`keep/identity/6vxx/cmp_base_a_b`); its 85 part records say "GPU library calls (look and pass): 0". Run
`keep/identity/6vxx/base_a` is the base Phase 4 compares with.

*The dense acceptance, read again* (section 6; suite `mlx` at 30 threads on the base build, the variable unset,
started at a load of 1.27; `keep/bench/p10_mlx/polar_mlx_check.tsv`), beside the second run's final tree
(`B/scratch/keep/bench/p9final_mlx`):

| Rule of section 6 | Bound | This base | Second run |
| --- | --- | --- | --- |
| largest difference of a particle's row, relative to its largest distance | 2e-6 | 1.59e-7 to 1.60e-7 | the same values |
| cells outside `1e-6 + 1e-6*abs(host)` (reported) | | 0 | 0 |
| changed draws, at most twice the control's plus two | | 33 to 414 against 36 to 414 | the same counts |
| changed draws, at most 10 in 10,000 pairs | 10 | 2.5 to 4.1 | the same |
| invalid rows and entries agree in kind | 0 | 0 | 0 |
| repeatability; a pair's row in tiles of two sizes | same bytes | same bytes | same bytes |
| memory: MLX's peak less the resident references, at most the budget's tile | 1.07 GB | 0.235 to 0.254 GB | the same, 4 bytes less |

All twelve half-cases pass. The block kernel 0.82 to 0.85 µs a pair at 30 threads, the device 0.13 to 0.19 µs;
tile capacities 2,624 to 4,096 particles.

*The before-profile* (section 6, ruling R9): `solve3D` on the base build on the CPU route, 3 parts of 10
threads, the frozen set's commands on remapped copies of its inputs, one run at a time; all 21 runs exit 0
(`keep/logs/chain_p10_real.log`, 11:47 to 15:25). Tools: B's, copied to `keep/tools/` with this run's paths
(`run_real.sh` now takes the layout and an observer of the processes, `p10_tables.py` writes the tables below);
each run's logs, `BENCH/`, `fill_by_iteration.tsv`, readout and final maps in
`keep/real/build_base/<set>_s<seed>[_<tag>]/`; rows in `keep/real/runs.tsv` and `fills.tsv`; the tables in
`keep/notes_p10_tables.md`. Columns as in Phase 8's table (the FSC columns the final half maps' direct FSC,
the corrected one in brackets; thread-seconds the fill's seed, score and refinement over parts and iterations).

| Set, seed | Wall s | FSC 0.143 Å (corrected) | FSC 0.5 Å | Iterations (dense) | Fill thread-s, run | Fill region s, run | Thread-s, dense | Region s, dense | Disk maps | Window maps | Second run: FSC 0.143, wall s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| bgal 1 | 322.3 | 4.03 (3.75) | 5.10 | 108 (41) | 2108.10 | 242.33 | 1666.70 | 186.76 | 800 | 409,730 | 4.03, 331.6 |
| bgal 1 rep | 285.2 | 4.03 (3.75) | 5.10 | 100 (40) | 1945.81 | 223.56 | 1604.64 | 180.24 | 340 | 303,630 | 4.03, 301.7 |
| bgal 2 | 278.8 | 4.03 (3.75) | 5.10 | 96 (37) | 1939.03 | 223.07 | 1612.49 | 181.55 | 200 | 288,510 | 4.03, 294.0 |
| bgal 3 | 312.8 | 4.03 (3.75) | 5.02 | 103 (36) | 2005.71 | 231.17 | 1557.09 | 174.99 | 360 | 409,950 | 4.03, 301.1 |
| bgal 4 | 283.6 | 4.03 (3.75) | 4.95 | 98 (35) | 1818.04 | 209.36 | 1434.25 | 161.37 | 540 | 349,100 | 4.03, 285.2 |
| bgal 5 | 290.0 | 4.03 (3.75) | 4.73 | 98 (35) | 1923.50 | 221.22 | 1539.06 | 173.14 | 180 | 349,280 | 4.03, 290.7 |
| bgal 6 | 318.0 | 4.53 (4.29) | 7.77 | 103 (39) | 2120.02 | 244.43 | 1713.94 | 192.49 | 443 | 364,340 | 4.47, 328.7 |
| bgal 7 | 257.7 | 4.03 (3.75) | 5.10 | 91 (32) | 1728.67 | 198.75 | 1397.56 | 157.07 | 700 | 288,260 | 4.03, 279.0 |
| bgal 8 | 281.4 | 3.93 (3.75) | 5.10 | 98 (38) | 1919.23 | 219.77 | 1578.38 | 177.14 | 300 | 303,650 | 4.03, 300.1 |
| bgal 9 | 281.4 | 4.03 (3.71) | 4.95 | 97 (35) | 1877.16 | 215.75 | 1518.95 | 170.64 | 180 | 334,090 | 4.03, 276.9 |
| bgal 10 | 278.4 | 4.03 (3.75) | 6.40 | 95 (36) | 1878.35 | 215.93 | 1532.95 | 172.43 | 140 | 288,540 | 4.03, 274.1 |
| strep 1 | 479.8 | 3.12 (2.74) | 3.52 | 91 (31) | 7939.17 | 920.29 | 7155.92 | 812.63 | 6508 | 997,660 | 3.12, 475.6 |
| strep 2 | 433.2 | 3.12 (2.86) | 3.52 | 86 (30) | 7114.36 | 825.48 | 6477.56 | 737.96 | 5081 | 798,250 | 3.12, 446.3 |
| strep 3 | 461.9 | 3.12 (2.74) | 3.52 | 90 (31) | 7582.33 | 879.57 | 6839.97 | 779.14 | 4641 | 948,540 | 3.12, 437.3 |
| strep 4 | 447.9 | 3.12 (2.8) | 3.61 | 88 (31) | 7348.07 | 850.67 | 6678.12 | 759.86 | 3348 | 849,020 | 3.12, 455.2 |
| strep 5 | 453.2 | 3.61 (3.19) | 4.04 | 88 (31) | 7653.24 | 883.09 | 7033.07 | 797.55 | 5163 | 848,400 | 3.12, 478.7 |
| strep 6 | 558.1 | 3.12 (2.8) | 3.52 | 109 (43) | 9006.46 | 1045.40 | 7990.51 | 908.79 | 6597 | 1,297,880 | 3.12, 512.9 |
| strep 7 | 434.9 | 3.12 (2.8) | 3.52 | 86 (31) | 7249.08 | 834.26 | 6652.34 | 752.59 | 3135 | 749,100 | 3.12, 439.5 |
| strep 8 | 448.8 | 3.12 (2.8) | 3.61 | 88 (31) | 7347.66 | 848.72 | 6676.74 | 756.34 | 4687 | 848,370 | 3.05, 442.3 |
| strep 9 | 467.9 | 3.52 (3.27) | 3.92 | 89 (31) | 7932.12 | 916.26 | 7274.05 | 827.01 | 4423 | 898,650 | 3.52, 486.1 |
| strep 10 | 505.7 | 3.12 (2.8) | 3.52 | 100 (41) | 8277.40 | 959.95 | 7533.22 | 858.31 | 4437 | 948,740 | 3.12, 503.5 |

The data stop is not met: every run counts disk and window maps (the `prob_neigh` stages make them) and screens
by rows in its dense stages. The profile's ranges, which this phase's verdict and Phase 4's read: bgal 3.93 to
4.53 Å (median 4.03; eight at 4.03, seed 8 at 3.93, seed 6 at 4.53), strep 3.12 to 3.61 Å (median 3.12; eight at
3.12, seed 9 at 3.52, seed 5 at 3.61).

*Against the second run's profile* (R9: listed, not judged). The medians are the same (4.03 and 3.12 Å). Seed by
seed the resolutions are the same but for four: bgal 6 (4.53 here, 4.47 there) and 8 (3.93, 4.03); strep 5 (3.61,
3.12) and 8 (3.12, 3.05). The poor seeds move: bgal 6 is poor in both; strep 9 is poor in both, strep 5 here only.
Wall time: bgal median 282.5 s here (257.7 to 322.3), 292.4 there (274.1 to 331.6); strep 457.6 s here (433.2 to
558.1), 465.4 there (437.3 to 512.9). As between the first two runs, two CPU profiles share their medians and
differ in which seed is poor.

*Does the CPU route repeat at a fixed seed in this layout? No, as before*: bgal seed 1 and its repeat end at the
same FSC 0.143 (4.03 Å) after 108 and 100 iterations (41 and 40 dense).

*The timing rule's two numbers at this base* (section 6, for Phase 4's key-off timing; written before any build
of Phase 4 exists): from bgal seed 1 and its repeat the fill's thread-seconds over the run are 2,108.10 and
1,945.81, its region's wall time 242.33 and 223.56 s. The bounds, the larger plus the difference: **2,270.39
thread-seconds and 261.10 s**.

*The GPU route as it stands* (`mlx=yes`, the same build, bgal then strep, seeds 1 to 10 in order, one at a time,
nothing else of the run's on the machine, each started at a load of at most 2.0; 15:25 to 18:57). All twenty exit
0. In every run every dense part record names the GPU route (`compute route: GPU (mlx=yes)`) and the tile fill,
and the records are three a dense iteration: no part fell back to the CPU route. The memory rule (decision 48)
passes in all twenty (each run's `gpu_summary.txt`).

| Set, seed | Wall s | FSC 0.143 Å | FSC 0.5 Å | Iterations (dense) | Dense records, all GPU | Fill thread-s, run | Fill region s, run | Thread-s, dense | Region s, dense | MLX's peak less the references, largest GB |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| bgal 1 | 300.8 | 4.03 | 4.73 | 107 (41) | 123 | 1548.77 | 184.69 | 1137.16 | 133.19 | 0.207 |
| bgal 2 | 258.2 | 4.03 | 5.02 | 93 (37) | 111 | 1436.04 | 170.29 | 1137.63 | 132.13 | 0.188 |
| bgal 3 | 279.3 | 4.03 | 5.10 | 98 (35) | 105 | 1439.60 | 171.34 | 1049.83 | 122.47 | 0.191 |
| bgal 4 | 289.9 | 4.03 | 5.10 | 103 (40) | 120 | 1486.53 | 177.37 | 1096.04 | 128.40 | 0.270 |
| bgal 5 | 272.5 | 4.03 | 5.02 | 98 (35) | 105 | 1425.59 | 170.34 | 1058.21 | 124.32 | 0.280 |
| bgal 6 | 330.4 | 4.41 | 7.77 | 108 (39) | 117 | 1765.46 | 207.99 | 1293.67 | 148.80 | 0.263 |
| bgal 7 | 290.0 | 4.03 | 5.10 | 103 (40) | 120 | 1498.89 | 178.31 | 1113.63 | 130.19 | 0.267 |
| bgal 8 | 329.9 | 4.03 | 4.95 | 108 (38) | 114 | 1633.13 | 195.57 | 1123.46 | 130.74 | 0.203 |
| bgal 9 | 305.0 | 4.03 | 5.10 | 105 (38) | 114 | 1517.20 | 181.47 | 1067.20 | 125.33 | 0.186 |
| bgal 10 | 269.8 | 4.03 | 5.10 | 97 (34) | 102 | 1378.39 | 163.82 | 1002.95 | 116.84 | 0.194 |
| strep 1 | 437.6 | 3.12 | 3.61 | 87 (31) | 93 | 7389.12 | 821.58 | 6751.42 | 734.94 | 0.228 |
| strep 2 | 467.3 | 3.05 | 3.52 | 101 (44) | 132 | 7550.56 | 844.30 | 6869.83 | 751.45 | 0.230 |
| strep 3 | 475.0 | 3.12 | 3.61 | 102 (44) | 132 | 7699.61 | 861.57 | 6986.32 | 764.31 | 0.230 |
| strep 4 | 414.3 | 3.12 | 3.61 | 88 (30) | 90 | 6577.67 | 736.70 | 5867.15 | 638.85 | 0.229 |
| strep 5 | 452.6 | 3.12 | 3.61 | 89 (31) | 93 | 7548.34 | 843.82 | 6834.89 | 747.25 | 0.229 |
| strep 6 | 431.3 | 3.52 | 3.92 | 88 (31) | 93 | 7188.61 | 800.51 | 6568.23 | 715.12 | 0.229 |
| strep 7 | 454.8 | 3.12 | 3.52 | 100 (43) | 129 | 7329.52 | 820.09 | 6659.42 | 729.43 | 0.229 |
| strep 8 | 410.5 | 3.12 | 3.61 | 87 (31) | 93 | 6620.67 | 740.09 | 5984.65 | 653.27 | 0.229 |
| strep 9 | 435.1 | 3.52 | 3.92 | 90 (31) | 93 | 7099.30 | 795.08 | 6401.10 | 699.51 | 0.228 |
| strep 10 | 477.6 | 3.12 | 3.52 | 103 (44) | 132 | 7614.21 | 855.94 | 6865.42 | 753.54 | 0.229 |

**The dense rows' verdict** (section 6, pre-registered; read once): one Fourier shell is the box's length in
Ångström over the shell's index, the length taken from the runs' final FSC line (shell times resolution: 326.4 Å
for bgal, 137.3 Å for strep).

| Set | Before-profile range (shells) | Widened by one shell | GPU runs' FSC 0.143, seeds 1 to 10 | Median, inside the range? | Outside the widened range (at most one) | Verdict |
| --- | --- | --- | --- | --- | --- | --- |
| bgal | 3.93 to 4.53 Å (83 to 72) | 3.89 to 4.60 Å | 4.03, 4.03, 4.03, 4.03, 4.03, 4.41, 4.03, 4.03, 4.03, 4.03 | 4.03, yes | none | passes |
| strep | 3.12 to 3.61 Å (44 to 38) | 3.05 to 3.71 Å | 3.12, 3.05, 3.12, 3.12, 3.12, 3.52, 3.12, 3.12, 3.52, 3.12 | 3.12, yes | none (seed 2 at 3.05 lies outside the range, inside the widened one) | passes |

Decision 4's count is not read in this phase (the widths are the host's until Phase 4). The fill by dense stage,
seed 1, CPU / its repeat / GPU (thread-seconds; region in seconds; `fill_by_iteration.tsv` of each run): bgal
stage 3 (14 iterations) score 58.8 / 59.5 / 2.4, refinement 197.9 / 197.9 / 198.6, region 28.8 / 28.9 / 22.8;
stage 4 (15) score 67.4 / 67.7 / 3.0, refinement 162.8 / 163.3 / 167.4, region 26.1 / 26.2 / 20.3; stage 5 (12, 11
in the repeat) score 393.4 / 358.3 / 10.4, refinement 786.3 / 757.9 / 755.4, region 131.9 / 125.2 / 90.0. strep
seed 1, CPU / GPU: stage 3 (4) score 45.6 / 2.0, refinement 1,087.7 / 1,099.5, region 128.9 / 116.1; stage 4 (15)
177.0 / 6.8, 986.5 / 985.4, 134.4 / 111.5; stage 5 (12) 477.0 / 16.5, 4,382.1 / 4,641.2, 549.3 / 507.4. The score
leaves the host on both sets; on strep the refinement (the screen and the searches) is 90 % of the CPU fill, so
the GPU route's fill thread-seconds there are 7,300 against 7,600 on the CPU route.

*The wall account* (section 6, its last paragraph). Four runs of bgal seed 1 at 3 parts of 10 threads, CPU, GPU,
CPU, GPU, each in a fresh folder after the load had fallen to 2.0 (tags `acct_cpu1`, `acct_gpu1`, `acct_cpu2`,
`acct_gpu2`; 18:57 to 19:35). Every number is taken from what a run leaves, nothing was instrumented: the whole
wall from `time.txt`; the stages, the final reconstruction and the rest from `BENCH/SOLVE3D_BENCH.txt`; an
iteration's wall and the master's own steps from `BENCH/REFINE3D_STRATEGY_BENCH.txt` (its total, and its
`matcher/scheduler`, which is the time from the master's go to its seeing the last part's exit); inside the parts
from `BENCH/REFINE3D_BENCH_PART*.txt` (the slowest part of each iteration, by its own total). The three GPU
start-up items are the part record's own lines and lie inside its "reference preparation". A process observer
(`keep/tools/proc_watch.py`, a `ps` of the machine every 0.1 s) gave the parts' process spans in three of the four
runs (the first missed them; below): they agree with the parts' own records within the observer's 0.1 to 0.2 s, so
the part's start-up before its record and its exit are below that resolution, and the item "outside the part's
record" below (submission, process start and exit, the scheduler's 0.1 s poll) is measured as the difference of
the master's wait and the slowest record. Tables: `keep/notes_p10_account.md` (`keep/tools/acct_tables.py`, on
`keep/tools/wall_account.py`), the layouts' `keep/notes_p10_layouts.md`.

The dense iterations (`refine=prob`; 41, 41, 40 and 41 of them), summed over the run, seconds:

| Item | CPU 1 | CPU 2 | GPU 1 | GPU 2 | GPU less CPU, means |
| --- | --- | --- | --- | --- | --- |
| the iterations' wall (the master's total) | 139.87 | 139.69 | 118.63 | 123.63 | -18.65 |
| the master's own steps (set-up and reprojection, sigma2 commit, assembly) | 39.14 | 39.11 | 37.50 | 39.03 | -0.86 |
| the master waiting for the parts | 100.73 | 100.58 | 81.13 | 84.60 | -17.79 |
| of it, outside the slowest part's record (submission, start, exit, poll) | 8.71 | 8.95 | 9.28 | 9.00 | +0.31 |
| of it, the slowest part's record | 92.02 | 91.63 | 71.85 | 75.60 | -18.10 |
| in that part: the particles' read and preparation | 3.86 | 3.70 | 3.55 | 3.66 | -0.17 |
| in that part: the references' preparation | 1.62 | 1.54 | 5.39 | 5.73 | +3.98 |
| of which the GPU's start-up: the look, the device, the references | 0 | 0 | 1.07, 0.37, 2.59 | 1.09, 0.42, 2.76 | +4.15 |
| in that part: the fill (the table) | 70.89 | 70.62 | 47.80 | 50.09 | -21.81 |
| in that part: assignment and search | 4.72 | 4.73 | 4.48 | 4.74 | -0.11 |
| in that part: the partial reconstruction | 10.83 | 10.89 | 10.36 | 11.14 | -0.11 |
| in that part: the rest of its record | 0.10 | 0.15 | 0.27 | 0.24 | +0.13 |
| the fill's region, summed over the three parts | 188.38 | 187.84 | 130.53 | 136.63 | -54.53 |
| the fill's thread-seconds, summed over the parts | 1,683.39 | 1,674.75 | 1,124.01 | 1,170.71 | -531.71 |
| the parts' waiting for the slowest, summed over the parts | 24.86 | 24.85 | 13.99 | 14.91 | -10.41 |

The whole run, seconds:

| Item | CPU 1 | CPU 2 | GPU 1 | GPU 2 | GPU less CPU, means |
| --- | --- | --- | --- | --- | --- |
| the whole wall (`time.txt`) | 322.28 | 336.90 | 279.13 | 300.49 | -39.78 |
| the dense iterations (above) | 139.87 | 139.69 | 118.63 | 123.63 | -18.65 |
| the `prob_neigh` iterations (64, 65, 60, 64; no GPU route there) | 152.77 | 167.20 | 130.98 | 147.02 | -20.99 |
| the stages' starts between iterations | 12.20 | 12.19 | 12.02 | 12.45 | +0.04 |
| the final reconstruction | 16.79 | 17.18 | 16.85 | 16.75 | -0.18 |
| the rest of `solve3D` | 0.55 | 0.55 | 0.55 | 0.55 | 0 |
| final FSC 0.143 Å | 4.03 | 4.03 | 3.98 | 4.03 | |

The items sum to the wall: an iteration's wall is the master's own steps plus its wait, the wait is the slowest
part's record plus what lies outside it, and the record's items are the record's own (they cover 99.6 to 99.9 %
of its total); the whole run's rows add to `time.txt` within 0.1 s. Nothing is left unaccounted beyond the 5 %
the plan allows; the one item had by difference (outside the record, 0.21 to 0.23 s an iteration) is bounded by
the observer as said above.

The answer. Of the 54.5 s the fill's region lost on the GPU route on the dense iterations here (52 s in the second
run's one pair), **18.7 s left the iterations' wall** (139.8 to 121.1 s, 13 %). The rest is held by
arithmetic: the region's seconds are a sum over three parts that run at the same time, so a part's own loss is
about 18 s, and the iteration waits for the slowest part, whose fill lost 21.8 s; the GPU's start-up, paid by
every part in every dense iteration (the look at the node 0.03 s, the device 0.01 s, the references' upload 0.06
to 0.07 s), gives back 4.2 s of it; the master's own steps, the particles' read and the reconstruction do not
change (within 1 s); and the other two parts' fill savings shorten only their waiting for the slowest part (10.4 s
less waiting, summed). On the whole run the GPU route was 39.8 s faster here, but 21.0 s of that fell in the
`prob_neigh` iterations, which run on the CPU route under either key and differ by trajectory (60 to 65 of them)
and run to run (the two CPU runs differ by 14.4 s there): the route's own gain, about 18.7 s a run, is smaller
than the spread of a whole run's wall (bgal's ten CPU runs 258 to 322 s), which is why the second run's single
pair showed nothing. The share left to the screen and the searches: in the GPU runs' slowest part the fill is 48
to 50 s of a 72 to 76 s record, and its score is gone from it.

*The reported timings at the three layouts* (section 6, numbers and not gates; bgal seed 1, one run a route at 1
part of 10 threads and 6 of 5, the account's four runs at 3 of 10; `keep/notes_p10_layouts.md`). Start-up is the
three GPU start-up lines summed over the dense part records, and its share is of those records' total time;
bytes are means a part and dense iteration; the resident sets are the parts' peaks from their records.

| Layout, route | Wall s | FSC 0.143 Å | Dense: fill thread-s | Dense: region s, summed over parts | GPU start-up s (share) | Sent a part-iteration: references, particles, variates MB | Fetched MB | MLX's peak, largest GB | A part's resident set, largest GB; summed over the parts | Budget a part, tile, cache cap |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 of 10, CPU | 454.6 | 4.03 | 1,220.8 | 138.6 | | | | | 4.22; 4.22 | |
| 1 of 10, GPU | 382.9 | 4.03 | 838.1 | 95.9 | 2.71 (2.0 %) | 422, 97, 10.2 | 30.6 | 1.34 | 4.31; 4.31 | 73.8 GiB, 1.0 GiB, 72.8 GiB |
| 3 of 10, CPU (two) | 322.3, 336.9 | 4.03, 4.03 | 1,683.4, 1,674.8 | 188.4, 187.8 | | | | | 3.91; 11.54 | |
| 3 of 10, GPU (two) | 279.1, 300.5 | 3.98, 4.03 | 1,124.0, 1,170.7 | 130.5, 136.6 | 12.27, 12.94 (6.1 %) | 394 to 412, 32 to 33, 3.4 to 3.5 | 10.2 to 10.4 | 1.34 to 1.36 | 3.95; 11.74 | 21.9 GiB, 1.0 GiB, 20.9 GiB |
| 6 of 5, CPU | 328.9 | 4.03 | 1,640.9 | 356.9 | | | | | 3.51; 20.87 | |
| 6 of 5, GPU | 300.2 | 4.03 | 1,114.7 | 248.6 | 30.29 (7.8 %) | 428, 20, 2.1 | 6.2 | 1.42 | 3.51; 20.84 | 9.0 GiB, 1.0 GiB, 8.0 GiB |

The bytes fetched for the screen and the pooled pairs sent are 0 on this route (the screen is on the host until
Phase 4). MLX's cache at each stage's end is not in the records: they give the cap and MLX's active memory after
the device's release (0 in every record). The memory rule passes at every layout. Every run here is one run, and
a whole run's wall spreads by 20 % between seeds and by 5 % at one seed: the layouts' wall times are not a ranking.

*Decisions taken under delegation.*
1. **The base measured from an export.** The builds and runs are of `keep/src_base` (`git archive HEAD` plus the
   maintainer's `.deps/` without `mlx/`), so nothing of the repository's working tree reached a base build; the
   gates ran from the export, and the gate's static checks were run once more in the repository, which has the
   `.git` some of them read.
2. **The observer of the processes, and no fifth account run.** The parts of an iteration run detached from the
   master (their parent is the system's), so the observer first watched only the master's descendants and saw no
   part in `acct_cpu1`. It was corrected (it also takes a process whose command names the run's folder) before
   `acct_gpu1` started. Since its spans agree with the part records within its resolution, nothing the account
   uses depends on it, and `acct_cpu1` was not repeated.
3. **The 3-of-10 timings are the account's four runs**, not two more runs.

*Found, not fixed* (for the maintainer and Phase 4). The fast gate's entry `unit_pftc_align2D3D` is at 11.3 s
of its 12 s bound on a quiet machine and near 12 s while builds run: Phase 4 adds a screen case only if it stays
inside (decision 55). A part record's "startup/setup" reads 0.00 at this base: the GPU's start-up is timed inside
"reference preparation". The exported library's commit is named nowhere (the configure and `info_machine` say
"no commit recorded"), as at the earlier bases.

*Exit.* Both commits, MLX's and mlx-c's versions and the compilers: above. The three trees build without a warning
beyond the linker's two harfbuzz lines and pass their fast gates, `gpu_route` under both keys and
`lib_polar_matching` with the maintainer's counts. The identity files (`keep/identity/base/fills_t1/`), the 6vxx
base run (`keep/identity/6vxx/base_a`), the before-profile (`keep/real/`) and the timing rule's numbers (above) are
kept under `keep/`. The dense rows' verdict is written with its twenty resolutions and passes on both sets. The
wall account's tables and its paragraph: above. The rows of this note's file table and of `spec/file_table.md`:
the same. File changed: this note (Progress) only. No job of the run is left running.

### 2026-12-10, Phase 4, the screen as rows on the device: done

The third run (`mlx_backend_c`), on the M5 Ultra, from Phase 10's base (SIMPLE `8a9cb7f03`, mlx-fortran `c7f3058`).
Paths below are under `~/agent_runs/mlx_backend_c/`, `keep/` its `scratch/keep/`. The *screen* is the dense fill's
stage that, for each pooled pair (a particle and one of the references its row at the stored shift ranks best),
scores the particle's copies shifted to every point of the shift map's lattice against the reference at every
in-plane rotation, and reduces those rows to the pair's mode (rotation, shift, loss) and the physical width of its
shift; the stages after it (*keep*, the width budget in the pool's order, and *refine*, the searches in the cells)
read those records. Until now the GPU route ran the screen on the host's threads; it now runs on the GPU.

*In short:* the screen runs on the device behind the port's two new calls, with the host's rows as its definition;
the key off is byte for byte Phase 10's base; the stand-in gives the block fill's table bit for bit with the screen
through the port; the device's screen meets section 6's screen acceptance in every case; both real-data verdicts
pass (bgal median 4.03 Å, strep 3.12 Å). On bgal the screen leaves the host's threads (the dense fill's
thread-seconds fall from about 1,100 to about 820 a run) but the wall time does not move further than the dense rows
moved it; on streptavidin, whose particles take the disk ten times as often, the dense fill's region falls by 16 to 27 %
a seed and the runs' median wall by 10 % (400 against 445 s) against Phase 10's GPU route.

*Rulings applied here for the first time:* none beyond Phase 10's; R10 is read below (the verdict's set was run
once on the final tree; an earlier set on a tree with a memory-count defect was stopped at its third run, kept and
not judged); R11 did not arise (the device's screen reproduces the host's rows inside the acceptance).

*Read before the first edit* (written in the journal before the first edit; it enters Progress with this entry).
- The host's screen, the definition (`simple_polarft_shiftrows.f90`). The copies: the origin's memoised terms, then
  each radius past it in every direction of the map's lattice (nsh = 1 + (nrho-1) nalpha, in the particle's axes),
  kept on the band's memo rows 1..nkb and nk+1..nk+nkb (kscreen = max(kfrom+1, kto/2)). A row: the conjugated sums
  over the band of a copy with a reference (cgemm per bin), FFTW's inverse real transform, the loss 1 + out rnorm,
  rnorm = 1/(the particle's weighted power over the band x 2 nrots), all single precision. A pair's reduction: the
  mode is the largest of a copy's log measure less the prior times its squared radius less the temperature times its
  row's least loss, the first copy and the first rotation of it; the physical mass with a running peak (a row 40 nats
  below it adds nothing, a point 40 nats below its row's best weighs nothing; weights in single precision, sums in
  double, the origin's row counted nalpha times); the width the spread of the copies' shifts, moments about the
  origin in double. A pair returns its rotation, its shift in the reference's frame (the copy's shift turned by the
  rotation), the mode's loss and the width; a pair with no finite loss in any row stops the run.
- The toy's screen (mlx-fortran's `mlxf_toy_polarft_workspace_shiftrows.f90` and its glue) against the host's; the
  host's form is the definition in each, and each is listed for the report's "For mlx-fortran": (1) copies made on
  the device from the memo's bins by a float32 phase and an FFT round trip; (2) a lattice whose first radius may be
  above zero; (3) the shells' weights on the references' side; (4) the loss as 1 - d/power with MLX's normalised
  transform; (5) the mode in float32; (6) ties broken by radius, then rotation, then direction (host: radius,
  direction, rotation); (7) one cut 40 nats below the pair's physical peak (host: a running peak per row and a cut
  per point); (8) no dependence on the order of the rows; (9) the origin's weight as a multiplicity (the same);
  (10) moments about the physical mode in float32 (the same variance); (11) widths for candidate pairs only, under a
  cutoff computed beforehand; (12) no guard for a zero mass; (13) the frame turn in closed form in double; (14) a
  temperature a pair; (15) no check of a pair without a finite loss; (16) outputs radius and direction; (17) one
  parity a block. And the toy's rows use the library's matrix product, which SIMPLE's device code may not.
- The rows' paths the screen follows: the calculator's tile calls with the ownership check (`pftc_device%owns`) and
  the references' stamp; the trial at the load (`pftc_rows_mlx%prove`); the load's one-tile check and the capacity
  counted from the budget; MLX's peak reset at a submit and recorded at its collect.
- What `keep` replays after the device returns: each pooled pair's loss, rotation, shift and width in the pool's
  order, with each state's budget of best losses.

*What was built*, in the order of the phase's notes, each step gated before the next.
1. *The port, the stand-in and the calculator.* `pftc_tile` gains `submit_screen` and `collect_screen` and two steps
   after its rows (`simple_pftc_device.f90`). In host terms: the tile's particles (labels, maps, normalisations, the
   mode's temperature, the map's prior weight, the physical temperature), the pooled pairs grouped by particle, the
   host's own copies of each particle and the maps' geometry (each copy's log measure, log multiplicity, squared
   radius and shift, and its shift in the reference's frame at every rotation); returned per pair: the rotation (0
   for a pair without a finite loss), the shift, the loss, the width: what `shiftrows_screen` returns. The
   calculator's `submit_tile_screen` and `collect_tile_screen` (`simple_polarft_tiles.f90`) check the device, the
   tile's owner, its stamp, its step and the maps' set-up, gather the copies on the team with the host's own
   `shiftrows_copies`, and turn a returned rotation of 0 into the host's stop. The stand-in's tile screens each
   particle's pairs with the host's rows on the team. Gate: the stand-in's screen through the port equals the host's
   rows bit for bit at one, two and four states, again and in tiles of one particle (`lib_polar_matching`, 18 new
   assertions); the fast gate in the three trees.
2. *The device's engine* `simple_pftc_screen_mlx.f90` (imported by the device and its tile only): a custom kernel
   of the sums (a thread a block of 4 copies by 4 pairs of one particle and one bin, each sum over the band in a fixed
   order with fused multiply-adds, the half spectrum's bins weighted 1, 2, ..., 2, 1), MLX's complex inverse transform
   of the padded half spectrum, and a reduction kernel with a threadgroup of 64 threads a pair (the copies shared out,
   then combined in a fixed order: the larger value, the first copy on a tie; compensated sums; the width's moments
   about the physical peak's copy). Metal and CUDA sources of one text; no library matrix product. The tile cuts the
   pairs a map at a time into chunks that fit the budget's tile and evaluates one chunk at a time; the device makes
   the engine with the rows', counts the larger of a rows tile and the screen's least chunk in the load's check, and
   proves both engines' kernels at the load. Gate: section 6's screen acceptance in `gpu_route` (a new suite `polar
   device screen`, run by `test=gpu_route` only) and in suite `mlx`.
3. *The fill.* The slot is split: `eul_prob_slot` is a thread's work (the pool's order, the screen's records by
   reference, the width budget, the references to refine) and `eul_prob_pooled` what crosses a device call for one
   particle (its pool's labels and its screen's records). The block route keeps one of each a thread and runs the
   stages as before; the tile route keeps a record a particle of its largest tile and runs: seeds on the team, rows
   submitted and collected, pools on the team, the screen submitted and collected (`eul_prob_fill%submit_screen`,
   `collect_screen`, one thread), keep and refine on the team. Lines moved, not rewritten: the resets of the screen's
   losses and the width budget moved from `pool` to `keep`, the pool's order is released at the end of `pool`, and
   the search object is chosen in `refine` by the same flag `pool` used. The fill's profile gains the screen's
   submits and collects (`simple_eul_prob_tab_utils.f90`).
4. *The host's cut shared:* `SR_WCUT` (40) moved to `simple_defs_pftc.f90` as `PFTC_SCREEN_CUT`; the host's rows import
   it under its old name (the formatter realigned the two imports beside it); no line of arithmetic changed.

*Decisions taken under delegation.*
1. **The copies are the host's, uploaded.** The calculator gathers each particle's copies with the host's own
   `shiftrows_copies` on the team and the device does the sums, the transforms and the reduction. Reason: the copies
   are the definition bit for bit, without the toy's float32 phases and FFT round trip; they were a small share of
   the host's screen. Cost: the bytes (below) and the host's memory of a tile's copies.
2. **The device's width takes its moments about the physical peak's copy and cuts once below the final peak**, the
   permitted differences of decision 18 (the better conditioned form in float32; below e^-40 of the peak).
3. **A record a particle is sized for every reference** (a pool is at most every reference), allocated before the
   tile loop, never in it.
4. **The GPU fill's test judges an assignment's shift width by section 6's width bound** (1e-3 px): the width is now
   the device's; the distance and the shift keep 2e-6 (`fill_results_closeness` gains `width`).
5. **The fast gate gains no screen case** (decision 55: it would leave its bound); the stand-in's screen is screened
   in parallel over a tile's particles, which keeps the gate's fill case at 1.04 s (0.89 s at the base).
6. **The non-finite case is tested at the port**, not in a child process: a process forked after the parent used
   Metal hangs on the GPU. `test_gpu_screen_kinds` screens three pairs through the tile: the finite one has a mode, the
   two of a particle whose copies are not finite come back without a rotation, which the calculator turns into the
   host's stop; the fetched bytes are the pairs' results whatever the reference tiles.
7. **The load counts the screen at its least size** (one pair of one copy on the whole band), as decision 55 says.
8. **The screen's chunk counts the transform's own buffers.** The first final tree counted the padded input and the
   output of MLX's transform only; on bgal (240 rotations, no power of two) its own buffers took a fifth more, and run
   bgal seed 2 went over the budget's tile (1.281 of 1.074 GB, one pass of 1,000 directions). The set was stopped at
   its third run, its runs kept under `keep/real/p4final_a` (not judged), the count corrected (32 bytes a rotation and
   copy for the transform), the exit's builds, identity checks and gates run again, and the whole real-data set run
   once on the corrected tree.
9. **Decision 4's count is had per iteration as counts, not identities**: no run keeps a particle's width per
   iteration. The count is, per dense iteration, the particles each run's fill put on the disk, and their difference
   (a lower bound on the particles whose choice differs), against the CPU route's run of the same seed (Phase 10's;
   the key-off route is byte-identical).

*Evidence* (logs `keep/logs/chain_p4_s1.log`, `chain_p4_s2.log`, `chain_p4_s3.log`, `chain_p4_stress.log`,
`chain_p4_final.log`, `quiet_gates_p4final.log`, `chain_p4_real.log`; tables `keep/notes_p4_tables.md`,
`notes_p4_account.md`, `notes_p4_layouts.md`).
- *Key off, against Phase 10's base:* the sixteen `suite=fills` identity files of the instrumented final tree are
  Phase 10's byte for byte (`keep/logs/fills_identity_p4final.log`, as after steps 3 and the review's fixes);
  `simulated_workflow suite=6vxx` at one thread on the frozen final install: 183 files the same, none differing, its 85
  part records "GPU library calls (look and pass): 0" (`keep/identity/6vxx/cmp_base_p4final`); `suite=fills` at 30
  threads: no configuration differs. The timing rule (bgal seed 1, key off, two runs on the final install): fill
  thread-seconds 1,985.89 and 2,063.48, region 227.57 and 237.14 s, against Phase 10's bounds 2,270.39 and 261.10 s:
  passes; all 306 and 324 part records of the two runs: zero library calls.
- *The stand-in's identity with the screen through the port:* `lib_polar_matching` 78 assertions in the trees with
  MLX (29.8 s; 101.3 s Debug) and 60 without (26.4 s): the tile fill on the stand-in gives the block fill's table, its
  selections and extras bit for bit at capacities 1, 7 and a half, at one, two and four states, at one thread and a
  team; the port's screen on the stand-in is the host's rows bit for bit. Stress: the fill's fast-gate case and
  `lib_polar_matching` at 30 threads ten times each, the same results every time; the GPU fill at one thread and at a
  team the same bytes.
- *The screen acceptance* (section 6; suite `mlx` on the final install at 30 threads, started at a load of 1.49;
  `keep/bench/p4final_mlx/polar_mlx_screen_check.tsv`; 1,000 and 2,500 directions, one, two and four states, both
  halves, a pool of 110, the odd particles on the disk and the even on the window): a mode's loss within 1.68e-7 to
  1.72e-7 of the host's rows' (bound 2e-6), widths within 7.5e-5 to 3.3e-4 px (bound 1e-3), modes changed 0 to 2 of
  14,080 to 14,336 pairs, the same bytes again and in tiles of 7 particles, MLX's peak within the budget's tile; what
  the refinement ends with after either screen, on each map: no pair worse and none better beyond 0.01 of a
  log-probability (bound 1). Against the maps: the host's rows agree with the maps within 4.8e-7 (Phase 8's suite
  `rows`) and the device's modes with the rows within 1.7e-7, so within 1e-4 of the maps at the rotations they share.
  In `gpu_route` (156 assertions, 22 new): at one and two states the same rules hold (losses within 1.7e-7, widths
  within 1.4e-4 px, no mode changed), and the kinds' test above passes. The device 40 to 51 µs a pair, the host's rows
  29 to 30 µs at 30 threads (reported, not judged).
- *Memory* (decision 48's rule for both engines): every dense record of the twenty-four GPU runs on the final install
  holds MLX's peak less the resident references within the budget's tile: largest 0.737 to 0.911 GB against 1.074 GB.
- *The real-data verdict* (ruling R10: twenty `mlx=yes` runs on the final install, seed order, one at a time, each
  after the load fell to 2.0; all exit 0; every dense record on the GPU route and the tile fill):

| Set | Before-profile range (Phase 10) | Widened by one shell | GPU runs' FSC 0.143, seeds 1 to 10 | Median, inside? | Outside the widened range | Verdict |
| --- | --- | --- | --- | --- | --- | --- |
| bgal | 3.93 to 4.53 Å | 3.89 to 4.60 Å | 4.03, 4.03, 4.03, 4.03, 4.03, 4.47, 4.03, 4.03, 4.03, 3.98 | 4.03, yes | none | passes |
| strep | 3.12 to 3.61 Å | 3.05 to 3.71 Å | 3.05, 3.12, 3.12, 3.12, 3.12, 3.52, 3.12, 3.12, 3.52, 3.12 | 3.12, yes | none | passes |

  Runs a seed (wall s; FSC 0.5 Å; iterations, dense; dense fill thread-seconds and region s, this phase against
  Phase 10's GPU route): bgal 295.0, 280.0, 306.5, 292.6, 274.9, 349.3, 279.8, 277.3, 290.6, 262.1 s; dense thread-s
  714 to 1,036 (Phase 10: 1,003 to 1,294), dense region 111 to 150 s (117 to 149). Strep 405.0, 408.2, 395.8, 363.7,
  425.7, 386.7, 413.5, 383.1, 389.9, 413.1 s (Phase 10's GPU route 411 to 478, the CPU profile 433 to 558); dense
  thread-s 2,821 to 3,499 (5,867 to 6,986), dense region 513 to 627 s (639 to 764).
- *Decision 4's count* (`keep/tools/dec4_count.py`): where both runs have the same dense iterations, the particles put on
  the disk differ by 91 to 226 particle-iterations of 50,127 to 62,279 on bgal (seeds 1, 2, 3, 5, 6, 8, 10) and by 217
  to 716 of 155,124 to 195,156 on strep (seeds 1, 3, 4, 5, 7, 8, 9, 10); the null, the CPU route's seed 1 and its
  repeat, 45 of 60,760; Phase 10's GPU route (host widths) against the CPU, 186 of 62,279. Where a stage's length
  differs the iterations misalign and the count (3,007 to 6,504) says nothing (bgal 4, 7, 9; strep 2, 6).
- *The wall account again* (bgal seed 1, 3 parts of 10 threads, CPU, GPU, CPU, GPU on the final install; the dense
  iterations, seconds, the means): the iterations' wall 140.25 on the CPU route and 123.29 on the GPU route (-16.97;
  Phase 10's dense rows alone: -18.65); the slowest part's fill 71.24 and 49.44 (-21.80, the same as Phase 10); the
  slowest part's references' preparation +4.32 (the GPU's start-up); the fill's thread-seconds summed over the parts
  1,697.8 and 863.3 (-834.5; Phase 10: -531.7); the region summed over the parts 190.1 and 134.1 (-56.0). Whole runs:
  339.7 and 312.3 s (CPU), 312.3 and 304.8 s (GPU). The screen's device time sits on the submitting thread, which the
  team waits for: on bgal it about equals what the host's team spent on the screen, so the wall is where the dense
  rows put it. Bytes a part and dense iteration (mean): reference terms 412 MB, particle terms 623 MB (the host's copies;
  32 MB before), pooled pairs 1.2 MB, variates 3.5 MB; fetched: dense results 10.4 MB, screen results 0.9 MB.
- *The reported timings* (bgal seed 1; CPU from Phase 10, whose key-off route is byte-identical; GPU this phase,
  Phase 10's GPU in brackets; wall s): 1 part of 10 threads, CPU 454.6, GPU 419.4 (382.9); 3 of 10, CPU 339.7 and 312.3
  (this phase), GPU 312.3 and 304.8 (279.1, 300.5); 6 of 5, CPU 328.9, GPU 297.8 (300.2). GPU start-up 2.2 %, 6.2 % and
  8.0 % of the parts' dense time. A part's resident set: 10.96 GB at 1 of 10 (4.31 before), 7.27 GB at 3 of 10 (3.94),
  5.88 GB at 6 of 5 (3.51): the host's copies of a tile. MLX's peak a part 1.89 GB at most.
- *Gates:* the three trees build with no warning beyond the linker's two harfbuzz lines; the fast gate 15 of 15 in
  each; `unit_pftc_align2D3D` on a quiet machine 11.51 and 11.79 s with MLX, 11.23 and 11.71 s without (bound 12 s),
  34.71 s in Debug (bound 40 s); `gpu_route` 156 assertions under both keys with MLX (6.3 s; Debug 18.1 s), 89 without
  under `mlx=auto` and its one written failure of 88 under `mlx=yes`. `align_fortran_decls.py --indent --check` on the
  20 Fortran files the phase added or edited: no difference; `simple_check.py all`: passes; `git diff` of
  `simple_polarft_block.f90` and `simple_polarft_corr.f90` against Phase 10's base: empty; of
  `simple_polarft_shiftrows.f90`: the constant's import and its two neighbours' alignment, one line removed.
- *The probe* (skill `simple-dead-code`, `keep/logs/probe_p4.log`, `probe_p4_host.log`): each entity the phase made
  public has a production user: `PFTC_SCREEN_CUT` (the engine), `pftc_screen_mlx%chunk_bytes` and `%prove` (the tile,
  the device), `pftc_refs_mlx%half` (the tile, the device), `polarft_calc%submit_tile_screen` and
  `%collect_tile_screen` (the fill), `eul_prob_fill%submit_screen`, `%collect_screen` (the tile route) and
  `%new_pooled` (both routes). None is public for a test alone.
- *A review of the diff* (a separate reader): no correctness defect; the block route's arithmetic and order
  unchanged. Applied from it: the chunk's count of the small arrays and of earlier chunks' results, the tile's own
  checks of its pairs, the calculator checking only the maps its particles take.

*For the maintainer* (found, not fixed here). The host's copies of a whole tile are gathered at once and are not
counted by any budget: on bgal a disk particle's copies take about 8.5 MB and a part's resident set rose to 7.3 GB at 3
parts and 11 GB at 1 part. The load counts the screen at its least size, so a pair whose copies alone exceed the
budget's tile would stop after the route is taken (on bgal one pair takes at most a few MB of the 1 GiB tile). At one
part of ten threads the GPU route with the screen is slower than without it (419 against 383 s): the team waits for
the submitting thread. These are inputs to the read and to Phase 6, not stops.

*Exit.* The stand-in's identity with the screen through the port: passes. Section 6's screen acceptance: passes. The
ten `mlx=yes` runs a set: both verdicts pass against Phase 10's before-profile. Decision 4's count: above. The timings,
start-up, bytes and memory, and the wall account with the screen on the device: above. Key off: the `suite=fills` files
and the 6vxx identity are Phase 10's byte for byte, every part record says zero library calls, and the fill is within
the timing rule's two numbers. `git diff` of the CPU kernels' submodules against Phase 10's base: only the constant
that left `simple_polarft_shiftrows.f90`. The three trees build without a new warning and pass the fast gate,
`gpu_route` and `lib_polar_matching`. The rows of this note's file table and of `spec/file_table.md`: the same.

Files changed in Phase 4 (19 and one new): the port `simple_pftc_device.f90`; the calculator
`simple_polarft_calc.f90`, `simple_polarft_tiles.f90`; the device `src/main/pftc/mlx/simple_pftc_device_mlx.f90`,
`simple_pftc_refs_mlx.f90`, `simple_pftc_tile_mlx.f90`, new `simple_pftc_screen_mlx.f90`; the constants
`src/defs/simple_defs_pftc.f90` and their import in `simple_polarft_shiftrows.f90`; the fill
`simple_eul_prob_fill.f90`, `simple_eul_prob_fill_blocks.f90`, `simple_eul_prob_fill_tiles.f90`,
`simple_eul_prob_tab_utils.f90`; the tests `simple_eul_prob_fill_tester.f90`, `simple_polarft_mlx_tester.f90`,
`simple_test_pftc_host_device_fixture.f90`, `simple_polar_matching_bench.f90`,
`simple_commanders_test_highlevel_matchbench.f90`, `simple_commanders_test_class.f90`, `simple_test_ui_class.f90`;
and this note. No job of the run is left running; `keep/` holds the frozen final installs (`frozen/p4final`,
`p4final_off`), the real-data runs (`real/p4final`, the stopped set `real/p4final_a`, the diagnostic run
`real/build/bgal_s2_diag`), the suites' tables, the tools and the logs.

### 2026-12-10, Phase 5, the record for the read: done

The third run (`mlx_backend_c`), on the M5 Ultra, on Phase 4's tree. Documents only; no code changed.

- *The policy page* `AI_notes/policies/mlx_backend_policy.md` (new): what the route is and is not (only the map path of
  the dense 3D table has a device form), the build, the key's three values and what each does without a usable GPU
  or its custom kernels, the seam's rules as `simple_check.py mlx_seam` and the handle-lifetime checker hold them,
  the budget's arithmetic as the code does it and what a part logs, the tests and where each runs, what was measured
  on the M5 (by reference to the report), the known limits, and what is not validated: NVIDIA by the Blackwell
  visit's step numbers, none of them run, with no recommendation of `mlx=auto` there before its steps 1 to 5 pass;
  the x86 Linux gate without MLX; Phase 6. Its row in `AI_notes/policies/README.md`.
- *The test policy*: the fast gate's static checks (with `mlx_seam`) and the handle-lifetime checker; `mlx_seam` in
  section 4.5; `gpu_route` with its suite `polar device screen`; `lib_polar_matching` with the screen through the
  port; suite `mlx` with its two tables.
- *The installation page* `docs/installation.md`: a section on the optional build (`USE_MLX`, `.deps/mlx`,
  `info_machine`, the key, `--exclude-mlx`, `SIMPLE_MLXF_SOURCE_DIR`), links to `doc/` as absolute URLs;
  `check_docs_site.py`: 0 problems.
- *The index row* in `AI_notes/notes/README.md`, with the plan, the report and the policy page.
- *The report* `mlx_backend_polar_matching_report.md`, rewritten from the second run's: the wall account's answer
  first; the changes by phase; the decisions under delegation and the deviations; the evidence against Phase 10's
  base; the two before-profiles side by side; the architecture as built against section 2a; "For mlx-fortran" with
  the ledger (this run transferred no file); what is left, with decision 26's list and the Blackwell visit's steps
  4 and 6 this run's code added to; the proposed skill lines; `git status` and `git diff --stat`; a commit message.
  Its figures were checked against `keep/notes_*` and the runs' summaries before the exit.
- *Gates* on the three final trees (`keep/logs/gates_p5.log`): the fast gate 15 of 15 in each;
  `unit_pftc_align2D3D` 11.74 s with MLX, 11.24 s without (bound 12 s), 34.63 s in Debug (bound 40 s). `simple_check.py all`: passes. The rows of this note's file table and of
  `spec/file_table.md`: the same.

*Exit.* The report written; the index row updated. The run ends here; the read is the maintainer's.

Files changed in Phase 5 (5 and one new): `AI_notes/policies/mlx_backend_policy.md` (new), `AI_notes/policies/README.md`,
`AI_notes/policies/test_environment_policy.md`, `docs/installation.md`, `AI_notes/notes/README.md`, the report
and this note. No job of the run is left running.

### 2026-12-10, the read of the third run, and its work brought onto master's working tree

Not a phase: the maintainer's read of `mlx_backend_c`, done with Claude in the maintainer's session. Nothing
committed.

- *Read.* The port, the calculator's tile calls, the screen's engine, the MLX tile and device, the fill and its two
  routes, the stand-in, the testers and the policy page, in full. Not read: the bench and matchbench diffs, the
  report past its head and its list of what is left, the Progress entries above.
- *What holds.* The split of the fill's slot into a thread's work and a particle's record changes no arithmetic and
  no order on the CPU route. The device's screen is the host's definition: the same sums, the first copy and the
  first rotation on a tie, the shift from the host's own table. Two differences, both far inside the bounds: the cut
  is taken against the final physical peak (the host's against the running one: at most e^-40 of the mass), and the
  moments are float32, compensated, about the peak's copy.
- *Findings.*
  1. A tile none of whose particles has a valid distance submitted a screen of no pair, and the MLX tile stopped the
     part ("the copies' band is not the references'"); one such particle alone in a half's last tile was enough.
     Fixed: the calculator's `submit_tile_screen` and `collect_tile_screen` take the tile's step and ask nothing of
     the device for no pair. The fixture's `device_empty_screen` submits one in each half of `check_device_screen`
     (so in `test=gpu_route` on the GPU and in `test=lib_polar_matching` on the stand-in); with the two lines taken
     out, `test=gpu_route` stops with that message.
  2. On bgal the screen on the device takes about 290 thread-seconds off the fill and nothing off the wall; on strep
     the median run is 10 % shorter. The report's "slower at one part" (419 against 383 s) compares runs of 96 and
     89 iterations: the dense regions are 94.9 and 95.9 s.
  3. The host's copies of a whole tile cross the port at once: the particle bytes sent a part-iteration rise from 32
     to 624 MB at 3 parts (97 to 2,162 MB at one), a part's resident set from 4 to 7 GB (11 GB at one), and no
     budget counts them.
  4. Half of every copy does not depend on its shift: `memoize_shifted_ptcl` copies the memo's first `nk` rows
     unchanged into each copy. Sent once a particle, the upload, the host's copies and the sums' work halve; the
     host's own screen forms the same product once a copy as well.
  5. The load proves the screen at its least size (decision 55): a pair whose copies exceed the budget's tile stops
     the part after the route is taken (a lattice about sixty times bgal's).
  6. The fast gate's entry `unit_pftc_align2D3D` is at 11.6 to 12.0 s of its 12 s on the merged tree.
  7. The screen's CUDA text has never been compiled; the Blackwell visit's step 4 is its first compile.
  Findings 2 to 5 are for the next plan, with the overlap of the device's work and the host's searches (decision
  37), which is what can move the wall; 6 is the maintainer's.
- *Master.* Master was twelve commits past the run's base (`50e4d9f9c`), with a declaration-layout commit over 388
  files. The run's diff applied but for four files: the plan (the run's copy is master's with its Progress added,
  taken whole), the test policy (merged without a conflict), `simple_polar_matching_bench.f90` and
  `simple_pftc_tile_mlx.f90` (conflicts of layout only; the run's side taken and the formatter run). The Blackwell
  visit's steps 4 to 6 below say what the screen adds.
- *Built and run on the merged tree* (`50e4d9f9c` with this work, mlx-fortran as the build tree holds it, the M5):
  the three trees build without a warning (Release with MLX, Release without, Debug with MLX); the fast gate 15 of
  15 in each (`unit_pftc_align2D3D` 11.61 and 11.96 s, 11.69 s, 35.61 s); `test=gpu_route` 156 of 156 under both
  keys with MLX (89, and 87 of 88 as written, without); `test=lib_polar_matching` 78 with MLX, 60 without;
  `simple_check.py all` exit 0. On dell (x86 Linux, GCC 15.2, Release without MLX, a clean build from an export of
  the working tree): no warning, the fast gate 15 of 15 (decision 56). Not run again here: the identity files with
  the key off, suite `mlx`, the real-data runs; those are the run's, on its own tree.

### The Blackwell visit (the maintainer's; not run)

Decision 57, and decision 26's list with SIMPLE as the parent. It answers what the Mac cannot: whether SIMPLE
builds with a CUDA MLX, whether the device's kernels (the rows' two and, since the third run, the joint in-plane screen's two)
compile and agree there, what a card's memory reads as, and whether one binary serves nodes with and without the
driver. From a checkout of SIMPLE at `origin/master`, at the commit that holds the third run's work or later (the
counts below are that code's; at `8a9cb7f03` they are 134 and 58 and there is no screen), in the shell mlx-fortran's sessions use on that host (the toolkit and
cuDNN on its paths, `TMPDIR` outside `/tmp`). Every step's output goes to one folder to bring back:

```sh
V=$HOME/blackwell_visit; mkdir -p $V; cd <SIMPLE>
git rev-parse HEAD > $V/0_commit.txt; nvidia-smi > $V/0_nvidia_smi.txt; gfortran --version | head -1 >> $V/0_commit.txt
./compile_clean.sh 2>&1 | tee $V/1_build.log
B=$PWD/build/bin; export PATH=$B:$PATH SIMPLE_PATH=$PWD/build
ldd $B/simple_exec | grep -i -E 'mlx|stdc|blas|lapack|cuda|cudnn|gfortran|gomp' > $V/2_ldd.txt
mkdir -p $V/work; cd $V/work
env -u MLX_ENABLE_TF32 simple_exec prg=info_machine                 2>&1 | tee $V/3_info_machine.log
env -u MLX_ENABLE_TF32 simple_test_exec test=gpu_route              2>&1 | tee $V/4_gpu_route_auto.log
env -u MLX_ENABLE_TF32 simple_test_exec test=gpu_route mlx=yes      2>&1 | tee $V/4_gpu_route_yes.log
env -u MLX_ENABLE_TF32 simple_test_exec test=lib_polar_matching     2>&1 | tee $V/5_lib_polar_matching.log
env -u MLX_ENABLE_TF32 simple_test_exec test=polar_matching_bench suite=mlx nthr=8 2>&1 | tee $V/6_bench_mlx.log
```

What each should show, and what to do when it does not (in every case: stop there and bring the folder).

1. *The build.* The summary's line "MLX (mlx-fortran): ON" (OFF means the driver's test failed), the commit of
   the library and the mlx-c taken, and one of two lines about the C++ runtime: the host compiler's is taken,
   or it "is not newer than SIMPLE's". The library's configure is the first step that can fail; its banner
   shows the end of its log under `.deps/mlx/<key>/<source>/logs/`. It builds a CUDA MLX into `.deps/mlx/deps`
   (about ten minutes, once); `MLXC_ROOT=<mlx-fortran>/.deps/install-cuda ./compile_clean.sh` reuses the one
   mlx-fortran's checkout built there. The script ends with the fast gate (15 entries, `mlx` among them) and
   the install.
2. *What is linked.* `libmlx` and `libmlxc`, the toolkit's libraries, one `libstdc++`, and no BLAS or LAPACK
   but SIMPLE's own archive (decision 13).
3. *The node.* GPU support yes; backend CUDA; the card's name; **its memory a number of GiB, not 0 or unknown**
   (it is read from `total_memory` there, untested until now); usable yes; custom kernels yes; and whether the
   library's products are full float32. Metal's two keys (`max_buffer_length`,
   `max_recommended_working_set_size`) may read unknown.
4. *The device.* 156 assertions pass under both keys. Under them: the rows' and the joint in-plane screen's kernels compiled from
   their CUDA sources and run at the load; the load, the kill and the memory back at its start; a refused load on
   the CPU route under `auto`; the least budget; a row that is not finite; a tile of another device stopped; the
   suite `polar device joint inpl screen` (four lines "GPU joint in-plane screen, pairs 144, modes changed 0", on the M5 losses within
   1.7e-7 and widths within 1.7e-4 px; a tile without a candidate pair returns). A kernel that does not compile shows
   here as "the dense rows' kernels do not compile or run:" or "the joint in-plane screen's kernels do not compile or run:" with
   the driver's message. The screen's reduction shares memory among a threadgroup's threads; its CUDA text has
   never been compiled.
5. *The fill.* 78 assertions pass; the lines "GPU against CPU" (on the M5: 113 to 261 distances differing in the
   last bits, at most one in-plane index, largest difference 8.2e-8, widths within 1.8e-5 px).
6. *The rows at size.* For each of twelve half-cases the line with the largest relative difference (M5:
   1.6e-7; the bound is 2e-6), the changed draws against the control, "kind mismatches 0", "repeatable T",
   "independent of the tile T", and the memory line "within T"; the microseconds a pair. Then the joint in-plane screen's table
   (`polar_mlx_joint_inpl_screen_check.tsv` beside the rows'): per half-case the modes changed (M5: 0 to 2 of about 14,000),
   the largest loss difference (1.7e-7; bound 2e-6) and width difference (3.3e-4 px; bound 1e-3), repeat and tile
   T, and the device's microseconds a pair beside the host's. `nthr=8` is the host threads of one part; use the
   site's.
7. *A node without the driver* (decision 15), with the same install: `simple_exec prg=info_machine` starts and
   says the GPU is not usable; `simple_test_exec test=gpu_route` passes on the CPU route. If the binary does not
   start there, keep the loader's message: that is the finding.
8. *If real data is at hand there:* one `solve3D` with `mlx=yes` and one without, same seed, at the site's
   parts and threads, with their `BENCH/REFINE3D_BENCH_PART*.txt` and `nvidia-smi --query-compute-apps=pid,used_memory --format=csv -l 5`
   logged beside the GPU run. It shows what several parts on one card hold against the budget each was given.
   Not needed for steps 1 to 7.

To record beside the folder: the host, the card and its memory, the driver and toolkit versions, how many parts
share a card at the site, and anything the shell needed that this list does not say.
