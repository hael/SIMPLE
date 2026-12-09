# The MLX backend, first class: the polar calculator's dense fill and shift screen on the GPU through mlx-fortran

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
`doc/how2s/how2write_agent_plans.md`, section 2 ("Pin the base"), on the maintainer's ruling; what that rule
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
- `polar_shift_rows_and_patch.md` (run and committed as `de5630b5b`, 2026-12-07; validated: yes on bgal and the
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

Since those numbers, the CPU route itself screens by rows (`de5630b5b`, `polar_shift_rows_and_patch_report.md`):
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
- `doc/policies/blas_policy.md` forbids a second BLAS in the build ("no system BLAS, LAPACK, Accelerate, vendor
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
  MLX name is compiled, and the factory and the general classes' glue compile to their `built without MLX` branch.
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
  there is no flag beside it. One factory a class tests `USE_MLX` (and the glue submodules of the general classes
  in `src/main/mlx/`). Device modules are compiled only with `USE_MLX=ON` and import the port and the library,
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
6. the device (`src/main/pftc/mlx/`): the port, the general GPU classes, mlx-fortran;
7. the general GPU classes (`src/main/mlx/`): mlx-fortran, in their glue.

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
    namespace, so `libmlx`'s calls cannot reach SIMPLE's OpenBLAS nor SIMPLE's reach Accelerate). `doc/policies/blas_policy.md` gains the exception: `libmlx` brings the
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
    `doc/policies/test_environment_policy.md`, section 4.6, has the trap.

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
    `doc/policies/test_environment_policy.md` gets the number, the tier's count and the entry's row. Its first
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
workaround; a real-data base run making no shift map (no `fill disk maps` or `fill window maps` counted); a write
under `~/data` or a `keep/` folder; another job on the GPU during a timing.
Not stops: the MLX route slower than the CPU route in a layout; a part's start-up or memory larger than hoped
(inside decision 48's rule); the engine slower once a tile's evaluation is bounded;
the patch below its bar. Each is recorded with its numbers.
Gates no ruling may waive: the fast gate after every edit; the OFF build and its gate at every phase's exit; the
key-off identity of Phases 7 to 9 and 2 to 4; the stand-in's identity from Phase 3 on (the matrix at every
phase's exit); the seam check from Phase 2 on; master's checks `decl_layout` and `omp_allocatable` from Phase 8
on; the MLX route run with `MLX_ENABLE_TF32` unset; thread identity on the MLX route; the before-profile before any
result-changing phase is judged; an OFF build with its fast gate on x86 Linux before a commit (the run on the M5
records it as open).

## 8. Phases

Order: the first run was Phases 0, 7, 2 and 3, in that order, and stopped in Phase 3; the second is Phases 8 and
9 and ends for the read; the third is 4 and 5. Phases 7, 2 and 3 are written below as the first run carried them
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
- **Phase 4, the screen as rows on the device** (the third run, after Phase 9's read)**.** The screen's engine (`simple_pftc_screen_mlx.f90`) with SIMPLE's
  definition (decision 18), the tile's `submit_screen` and `collect_screen`, the calculator's two tile calls and
  the stand-in's; in the tile fill the screen moves from the host's threads to the device: the pooled pairs of a
  tile sent, the modes and widths fetched, the cutoff replayed on the host by the stage `keep`; decision 37's
  overlap tried; the screen's tiles and the cache by decision 29; the
  benchmark's and the tester's screen cases with the reference of decision 20.
  Exit: the stand-in's identity with the screen through the port; section 6's screen acceptance; the ten
  `mlx=yes` runs a set and the verdict; decision 4's count; the
  timings, start-up, bytes and memory of section 6.
- **Phase 5, the record for the read.** `doc/policies/mlx_backend_policy.md` (the contract as the living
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
| `scripts/checks/mlx_seam.py`, `scripts/simple_check.py` | the seam check as a check of the gate's list (the first run wrote it as the script of the row above, which the port does not take); decision 45's rule against the library's matrix product in device folders | 8, 9 |
| `doc/policies/blas_policy.md` | the exception | 1 |
| `src/main/params/simple_parameters.f90`, `simple_parameters_parse.f90`, `simple_parameters_phases.f90` | the key's three values, the refusal | 2, 8 |
| `src/main/ui/simple_ui_params_common.f90`, `src/main/ui/simple/simple_ui_refine3D.f90`, `simple_ui_solve3D.f90` | the key's UI | 2, 8 |
| `scripts/simple_args_generator.pl` | the accepted keys, if needed | 2 |
| `src/utils/qsys/simple_qsys_ctrl.f90` | decision 21's line (2), ported (8) and removed with its tester's case by decision 45 (9) | 2, 8, 9 |
| `src/main/mlx/mlx.inf` | new: the general controllers' folder (decision 16) | 1 |
| `src/main/mlx/simple_gpu_device.f90`, `simple_gpu_device_mlx.f90` | new: the device and its glue (decision 17); used by `info_machine` in 1 and by a part's look at its node in 2; the product check in 3; the `setenv` removed and the check a line of the description in 9 (decision 45) | 1, 2, 3, 8, 9 |
| `src/main/mlx/simple_compute_route.f90` | new: the route (decision 17); what it reads of the node's look once the product check refuses nothing (9, decision 45) | 2, 8, 9 |
| `src/main/mlx/simple_gpu_budget.f90`, `simple_gpu_budget_mlx.f90` | new: the budget and its glue (decisions 17 and 29) | 2, 3, 8, 9 |
| `src/main/mlx/simple_gpu_traffic.f90`, `simple_gpu_traffic_mlx.f90` | new: the traffic and its glue (decision 17) | 2, 3, 4, 8, 9 |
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
| `src/main/pftc/simple_polarft_shiftrows_tester.f90` | read only: the CPU side of decision 20's comparison | 4 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90` | new: the fill (`eul_prob_fill`: the session's data and the stages); its tester beside it (`fill_tiles`: the tile fill on the stand-in against the block fill, one case in the fast gate from 9) | 7, 3, 4, 8, 9 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_block_driver.f90` | the first run's block driver: ported in 8, deleted in 9 (decision 49) | 7, 3, 8, 9 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tile_driver.f90` | the first run's tile driver: ported in 8, deleted in 9 (decision 49) | 3, 8, 9 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill_blocks.f90`, `simple_eul_prob_fill_tiles.f90` | new in 9: the fill's two routes (decision 49) | 9, 4 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_fill.f90` | new: the table's default fill and the fill binding's body | 7, 8, 9 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90` | the fill's contained procedures leave; the abstract port (`eul_prob_fill_base` from 9), the table's component and its setter | 7, 8, 9 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | the fill profile's lines: the route, the device stages, the bytes | 3, 4, 8, 9 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90` | the part's look, the route, the budget and the traffic; the tile fill given to the table (3; `set_fill` in 9); the BENCH record's route and start-up lines | 2, 3, 8, 9 |
| `src/main/strategies/search/simple_matcher_ptcl_batch.f90` | the routine that makes the device and hands it to the calculator | 2, 8, 9 |
| `src/main/commanders/test/simple_commanders_test_class.f90`, `src/main/ui/simple_test/simple_test_ui_class.f90` | the testers' registration; the test program `lib_polar_matching` with its suite table and UI program (9, decision 53) | 2, 3, 4, 8, 9 |
| `src/main/exec/simple_test_exec_class.f90` | the route of the test program `gpu_route`, which decision 23's CTest entry `mlx` runs (added by the first run in Phase 2; decision 52); the route of `lib_polar_matching` (9) | 2, 8, 9 |
| `src/main/commanders/test/simple_polar_matching_bench.f90`, `simple_commanders_test_highlevel_matchbench.f90`, `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | suite `mlx` | 3, 4, 6, 8, 9 |
| `doc/policies/mlx_backend_policy.md`, `doc/policies/README.md` | new: the policy page; its row | 5 |
| `doc/policies/test_environment_policy.md` | the checks, the entry, the suite; the budget's number, the library tier's count and the row of `lib_polar_matching` (9, decision 53) | 5, 9 |
| `docs/installation.md` | the optional build | 5 |
| `doc/implementation_notes/planned/mlx_backend_polar_matching.md` | Progress | each |
| `doc/implementation_notes/planned/mlx_backend_polar_matching_report.md` | new: the report (the first run's short form in 3, ported in 8, rewritten for the read in 9) | 3, 5, 6, 8, 9 |
| `doc/implementation_notes/README.md` | the index row | 5 |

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

### The first check on a Blackwell host (not run)

Part of decision 26's list, with SIMPLE as the parent: the build with a CUDA MLX and `info_machine` on the
card. From a checkout of SIMPLE at the commit that holds this entry, in the shell mlx-fortran's sessions use
there (the toolkit and cuDNN as its `scripts/cuda_session.sh` finds them):

1. `./compile_clean.sh`. With NVIDIA's driver on the host MLX is ON by default; the summary's line
   "MLX (mlx-fortran): ON" says so, and OFF there means the driver's test failed (record it). The library's
   configure is the first step that can fail: its banner shows the end of the log under
   `.deps/mlx/<key>/<source>/logs/`. It builds a CUDA MLX of its own into `.deps/mlx/deps` (about ten minutes,
   once; later compiles reuse it). To reuse the one mlx-fortran's checkout built there instead (seconds):
   `MLXC_ROOT=<mlx-fortran>/.deps/install-cuda ./compile_clean.sh`. The script runs the fast gate and installs.
2. `build/bin/simple_exec prg=info_machine`. Expected: GPU support yes; backend CUDA; one device or more with
   its name and memory; usable yes, custom kernels included. The keys `max_buffer_length` and
   `max_recommended_working_set_size` are Metal's; on CUDA they may read "unknown".
3. To record: the configure's line of the commit built and the mlx-c taken; `info_machine`'s output; `ldd` of
   `simple_exec` for `libmlx`, the toolkit's libraries and any BLAS or LAPACK that is not SIMPLE's own archive
   (decision 13); whether the fast gate passes; and, on a node without NVIDIA's driver, whether the same binary
   starts and `info_machine` says the GPU is not usable instead of stopping (decision 15).
