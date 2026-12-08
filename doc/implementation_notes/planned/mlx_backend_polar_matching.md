# The MLX backend, first class: the polar calculator's dense fill and shift screen on the GPU through mlx-fortran

Status, 2026-12-07: planned, updated, awaiting the maintainer's read. Decisions 1 to 8 are ruled, and so are 10,
11, 12, 15, 22, 23 and 28 since the maintainer's walk-through of the reserved ones on 2026-12-06, and so is decision
29's owner of the budget (2026-12-07); the others are recommended and open to that read. Drafted on the M5 Ultra
from the mlx-fortran session on the maintainer's word, as rank 4 of mlx-fortran's roadmap (`mlxf_roadmap.md`
there), and updated from it on 2026-12-07 (Hans: "Yes, update it") for what changed since: SIMPLE's CPU screen is
now rows of shifted particles and the CPU patch was dropped (`de5630b5b`), mlx-fortran's checked construction
exists, and the third Blackwell visit made memory per part a design input. This note is the only file that
session wrote in SIMPLE for it.
Base: SIMPLE `5bc720ee1` (written as `df6812bd8`, the same commit before a rebase) with the map path's guard of a
row without a valid distance (below; uncommitted when added on 2026-12-07); mlx-fortran `main` at `ac804e4` (the checked construction, the third visit's read; four
commits ahead of GitHub's `main` when written, so the default clone of decision 10 has them only once they are
pushed, and a build with `SIMPLE_MLXF_SOURCE_DIR` has them as they are). Nothing of mlx-fortran is pinned (decision 10): Phase 0
records the commit the run builds from. Supersedes: none. It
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
Integration owner: `polarft_calc` (`src/main/pftc`) owns its device state; the dense table's fill
(`fill_tab_range`, `simple_eul_prob_tab.f90`) owns the choice of route; the build owns the library beside OpenBLAS
and gtk-fortran (`cmake/Dependencies.cmake`). The layering `pftc -> probabilistic table -> matcher` is unchanged.
Queue: `polar_shift_rows_and_patch.md`, which this plan's Phases 2 to 4 waited for, is committed (`de5630b5b`);
nothing in SIMPLE's queue holds them now. `polar_shift_laplace_width.md` owns what the width means and how `shsig`
is recorded; `lm_optimizer.md` owns the solver's choice. At most two runs are in flight in SIMPLE (division note,
decision 4). The run's machine is the M5 Ultra, the only one here with the GPU; it starts when mlx-fortran's batch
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
  MLX name is compiled, and the glue files compile to stubs. With `USE_MLX=ON` and the key off (the default) the
  lines of today run: no library call is made (a counter proves it) and the fill's identity files are the
  base's byte for byte at one thread.
- **Additive.** The MLX route is a second route beside the CPU route. It does not restructure or slow the CPU
  route, and no CPU line is changed to suit it.
- **One binary, both routes.** A build with MLX runs the CPU route wherever the key says so and, with
  `mlx=auto`, on a node without a usable GPU; it must start there (decision 15).
- **The seam.** Host files import no MLX name and do not test `USE_MLX`. Only glue submodules `<unit>_mlx.f90`
  test it: their body under `#ifdef USE_MLX`, stubs under `#else` that report `built without MLX`. Device modules
  are compiled only with `USE_MLX=ON`. A class holds its device state in one allocatable component of the
  abstract type `gpu_workspace` (decision 17), made in `new`, released in `kill`; a guarded call is
  `if( self%l_mlx ) call <name>_mlx(self, ...)`.
- **One submitting thread.** Library calls are made by one thread outside every OpenMP parallel region.
- **One GPU state a part process.** A part's references stay on the GPU across the calls of an iteration, and a
  call does a large piece of work (decision 1).
- **No platform branch** outside kernel sources and the CMake plumbing. The Metal and CUDA sources of a custom
  kernel travel together.
- **Precision.** The device's dense rows are float32-close to the host kernel's; the draws use the host's keyed
  variates, made on the host and handed in. Matrix products are full float32 (`MLX_ENABLE_TF32=0` where the
  variable has a meaning); precision is never relaxed for speed.
- **The screen is the CPU route's rows on the device**, float32-close to `simple_polarft_shiftrows.f90` and with
  its definition (decision 20); its widths are the rows' (decision 4).
- **No particle is rescaled.** The screen's band is the rows' own (`kscreen = max(kfrom + 1, kto / 2)` of
  `setup_shiftrows`).
- **Memory by budget.** A part's tiles and MLX's cache are sized from the part's share of the device, never from a
  constant chosen on unified memory (decision 29).
- **BLAS.** Every BLAS and LAPACK call SIMPLE makes still reaches the bundled OpenBLAS (decision 13).
- **No default route changes** before a real-data read: the key stays off. `USE_MLX` is ON by default on Apple
  silicon and on Linux with NVIDIA's driver (decision 9, ruled 2026-12-07), which builds and links the library
  and changes no route: without the key every program runs its CPU route, on a machine with a card too.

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

Recommended and open to the read, except where marked ruled:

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
    `mlx=auto` runs the CPU route and says so.
16. **The seam's layout.** Glue `<unit>_mlx.f90` beside its unit; device modules in a folder `mlx/` under the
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
    classes their glue, the glue the library, and never the other way.

    | Concept | Module, type | What it answers for | Phase |
    | --- | --- | --- | --- |
    | the device | `simple_gpu_device`, `gpu_device` | what the node's GPU is (backend, name, architecture, memory, largest buffer, working set), whether this process can use it (`gpu_usable`'s four checked calls), its description for a log | 1 (written) |
    | the route | `simple_compute_route`, `compute_route` | CPU or GPU from the key (decision 15), the build and the device, with the reason; every step with two routes asks it and logs its name (decision 22) | 2 |
    | the budget | `simple_gpu_budget`, `gpu_budget` | a part's share of the device's memory, and from it the tiles and the cap of MLX's cache (decision 29) | 2 |
    | the traffic | `simple_gpu_traffic`, `gpu_traffic` | the count of library calls, the bytes sent and fetched by kind, MLX's peak memory, for the BENCH records | 2, 3, 4 |
    | the workspace | `simple_gpu_workspace`, abstract `gpu_workspace` | the base of a class's state on the device, with the deferred `kill`; the concrete ones live with their class (`src/main/pftc/mlx/`) | 2 |

    The node's processor is not of this domain: it stays `get_cpu_info` of `simple_syslib`.
18. **Transcription.** The glue, the device modules, the kernel sources and the tests come from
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
19. **The fill's MLX branch is a pipeline of tiles**, beside the OpenMP loop over blocks, chosen once a call by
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
21. **Full float32 products.** The part's job script exports `MLX_ENABLE_TF32=0` when the key is on, written as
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

Defaults taken without a question: the names `USE_MLX`, `--exclude-mlx`,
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
- Any change to the CPU route's code or results: that is `polar_shift_rows_and_patch.md`'s.
- Any toy or oracle; any edit in mlx-fortran. A library defect or a missing procedure is written under "For
  mlx-fortran" in the report.
- NVIDIA runs, a CI job with MLX, any default.
- Out of bounds: `~/data`, the triage's `keep/` folders, the maintainer's checkouts of both repositories and
  their builds.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | builds kept; section 6's base numbers and the before-profile recorded before any edit |
| 1 | identical (build only) | fast gate on an OFF and an ON build, Debug and Release, no new warning; the OFF build links nothing of MLX; the BLAS check with its plant; the installed prefix runs |
| 2 | identical with the key off; no route yet with it on | fast gate, both builds; `unit_pftc_align2D3D`; `suite=fills` identity files byte for byte against the base's; `test=identity` of `simulated_workflow_6vxx` at one thread; zero library calls with the key off |
| 3 | result-changing with the key on (float32-close rows; draws at CDF boundaries) | the same with the key off; section 6's dense acceptance, repeatability and thread identity with the key on |
| 4 | result-changing with the key on (the screen) | the same with the key off; section 6's screen acceptance; the real-data profile |
| 5 | docs | fast gate |
| 6 (held) | result-changing with the key on (the window's searches) | Phase 4's gates; decision 27 |

## 6. Acceptance

Dense rows, the device against `score_block_posterior` on the same blocks (the benchmark's cases of 1,000 and
2,500 directions, one, two and four states; both halves):

- The row minima, and the drawn distances where the drawn rotation is the same: the largest difference of a
  particle's row, relative to the row's largest distance, at most 2e-6. *Derived*: the toy measured 6.16e-7 for
  the device against a double-precision oracle on 64,000 pairs at SIMPLE's sizes (its bound 1.45e-6), and here
  two single-precision routes are compared; guessed for SIMPLE; frozen now; a failure is a diagnosis. Reported
  beside it: the cells outside the port note's proposed `abs(dev - host) <= 1e-6 + 1e-6*abs(host)`.
- Every pair whose drawn rotation differs has the host's variate within 1e-5 of a boundary of the host's
  cumulative distribution (the port note's proposed target; guessed; frozen now). The changed draws are counted
  per 10,000 pairs.
- Invalid rows and entries agree in kind.
- Repeatability: two runs on fixed inputs, seed and tiles give the same bytes.
- Thread identity: the MLX route's table at one thread and at the team is the same, byte for byte. Whether a
  pair's row depends on the tile it is in is measured on its own (the same pairs in tiles of two sizes); a
  dependence stops the run for a ruling.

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
  `603c44490` (`runs.tsv`), which says how far two CPU profiles lie apart.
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
tolerance is a diagnosis. Fix as you go, with a file-table row before the edit. No library call from inside a
parallel region; no allocation in a threaded loop. One thread for every identity comparison. Before and after
builds from one snapshot of the tree. The run exports both repositories by `git archive` into its scratch and
never uses the maintainer's checkouts or builds; real data is copied into the scratch and remapped with
`~/data/mac_project.sh` first. A phase that may remove what it builds (Phase 6) saves the phase-start text of
every file it touches before its first edit. Never more than five PCG iterations. The run never commits.

Stops: a file outside the table; the OFF build fetching,
compiling or linking anything of MLX; the key off not byte-identical to the base after diagnosis; a library
call counted with the key off; thread identity failing on the MLX route, or a row that depends on its tile; a
section 6 tolerance failing after diagnosis; the real-data verdict failing (reported with its numbers for the
read); a part that cannot open the GPU on the M5; a need to edit mlx-fortran for which the seam's files have no
workaround; a real-data base run making no shift map (no `fill disk maps` or `fill window maps` counted); a write
under `~/data` or a `keep/` folder; another job on the GPU during a timing.
Not stops: the MLX route slower than the CPU route in a layout; a part's start-up or memory larger than hoped;
the patch below its bar. Each is recorded with its numbers.
Gates no ruling may waive: the fast gate after every edit; the OFF build and its gate at every phase's exit; the
key-off identity of Phases 2 to 4; thread identity on the MLX route; the before-profile before any
result-changing phase is judged; an OFF build with its fast gate on x86 Linux before a commit (the run on the M5
records it as open).

## 8. Phases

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
  compilers; the before-profile and its control written; both sets' base runs count shift maps.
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
- **Phase 2, the key and the calculator's device state.** The key with its three values through the chain
  (`simple_parameters.f90`, the parse, the consistency check, the UI of `refine3D` and `solve3D`); how
  `solve3D`'s key reaches its stages and the parts' scripts, checked; decision 21's line. The host modules
  of decision 17 and their glue, with the part's look at its node (`gpu_usable`'s four checked calls, decision 22): the
  route as a function of the key, the build and whether a GPU is usable; decision 29's budget, logged. In
  `polarft_calc`: the component, `l_mlx`, guarded calls in `new`, `kill` and `memoize_refs` (the resident
  reference tiles, uploaded with `mlx_from_checked`; a refusal under `mlx=auto` gives the CPU route, under `yes`
  the stop). `scripts/check_mlx_seam.py` with its plants. The CTest entry
  of decision 23. A tester of the backend and of the lifecycle: the route's table for every key, build and
  node; `mlx=auto` taking the CPU route and saying so when the look is made to find no GPU; `new` and `kill`
  twice with MLX's active memory back at its start; a refused upload (a memory limit below the tiles, or tiles
  beyond the allocator's maximum buffer) giving the CPU route under `auto` and the stop under `yes`.
  Exit: section 5's gates; in an OFF build `mlx=yes` refused with its message and `mlx=auto` on the CPU route
  with the base's bytes; a part's start-up measured on beta-galactosidase's references at the three layouts;
  the bytes of the reference tiles counted.
- **Phase 3, the dense rows on the device.** The device form of `score_block_posterior` with the row minima;
  the fill's tile pipeline up to the dense rows, `finish_particle_map` unchanged after it; the route named in
  the log and in the fill's BENCH lines; suite `mlx` of `polar_matching_bench` and a tester in
  `unit_pftc_align2D3D`.
  Exit: section 6's dense acceptance; one `solve3D` of beta-galactosidase with the key on runs to its end at 3
  parts of 10 threads; the bytes per part per iteration recorded. The toy gained 2 % here: the phase proves the
  seam and is not judged by its speed.
- **Phase 4, the screen as rows on the device.** The device's rows and reductions with SIMPLE's definition
  (decision 18) and their glue beside `simple_polarft_shiftrows.f90`; the pooled pairs of a tile sent, the modes
  and widths fetched, the cutoff replayed on the host; the screen's tiles and the cache by decision 29; the
  benchmark's and the tester's screen cases with the reference of decision 20.
  Exit: section 6's screen acceptance; the ten `mlx=yes` runs a set and the verdict; decision 4's count; the
  timings, start-up, bytes and memory of section 6.
- **Phase 5, the record for the read.** `doc/policies/mlx_backend_policy.md` (the contract as the living
  description, the build, the key, the seam's rules and checks); the test policy's and the installation page's
  additions; the report, in the how-to's order, with "For mlx-fortran" (the ledger of transferred files, library
  findings) and the work site's list of decision 26.
  Exit: the report written; the index row updated. The run ends here, and the read is the maintainer's.
- **Phase 6, the patch on the window** (held: on the maintainer's word after the read). The resident rings and
  the rows about a cell from the toy (`_grad`, `_cellrows`, `mlxf_toy_polarft_grad_mlx`), the window's searches
  of a tile as patches in tiles of 64, the disk's searches on the host as today.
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
| `src/CMakeLists.txt` | the classes' `mlx/` folders left out with the option off (not `src/main/mlx/`) | 1, 2 |
| `production/CMakeLists.txt` | the CTest entry `mlx` and the budget (decision 23) | 2 |
| `scripts/run_fast_gate.sh` | the two new checks | 1, 2 |
| `scripts/check_blas_binding.py` | new: decision 13's check | 1 |
| `scripts/check_mlx_seam.py` | new: decision 16's check | 2 |
| `doc/policies/blas_policy.md` | the exception | 1 |
| `src/main/params/simple_parameters.f90`, `simple_parameters_parse.f90`, `simple_parameters_phases.f90` | the key's three values, `l_mlx`, the refusal | 2 |
| `src/main/ui/simple_ui_params_common.f90`, `src/main/ui/simple/simple_ui_refine3D.f90`, `simple_ui_solve3D.f90` | the key's UI | 2 |
| `scripts/simple_args_generator.pl` | the accepted keys, if needed | 2 |
| `src/utils/qsys/simple_qsys_ctrl.f90` | decision 21's line | 2 |
| `src/main/mlx/mlx.inf` | new: the general controllers' folder (decision 16) | 1 |
| `src/main/mlx/simple_gpu_device.f90`, `simple_gpu_device_mlx.f90` | new: the device and its glue (decision 17); used by `info_machine` in 1 and by a part's look at its node in 2 | 1, 2 |
| `src/main/mlx/simple_compute_route.f90` | new: the route (decision 17) | 2 |
| `src/main/mlx/simple_gpu_budget.f90`, `simple_gpu_budget_mlx.f90` | new: the budget and its glue (decisions 17 and 29) | 2 |
| `src/main/mlx/simple_gpu_traffic.f90`, `simple_gpu_traffic_mlx.f90` | new: the traffic and its glue (decision 17) | 2, 3, 4 |
| `src/main/mlx/simple_gpu_workspace.f90` | new: the abstract workspace (decision 17) | 2 |
| `src/utils/text/simple_string_utils.f90` | `bytes2str`, a byte count in GiB for the logs | 1 |
| `src/fileio/simple_posix.c`, `src/fileio/simple_syslib.f90` | the node's processor (`simple_cpu_info`, `get_cpu_info`) for `info_machine` | 1 |
| `src/main/ui/simple/simple_ui_print.f90`, `src/main/exec/simple_exec_print.f90`, `src/main/commanders/simple/simple_commanders_checks.f90` | the program `info_machine` | 1 |
| `src/main/mlx/simple_compute_route_tester.f90`, `simple_gpu_traffic_tester.f90` | new: the testers of the route's table and of the counters | 2 |
| `src/main/pftc/simple_polarft_calc.f90` | the component, `l_mlx`, the MLX interface block | 2, 3, 4, 6 |
| `src/main/pftc/simple_polarft_core.f90`, `simple_polarft_memo.f90` | guarded calls | 2 |
| `src/main/pftc/simple_polarft_block.f90` | guarded calls | 3 |
| `src/main/pftc/simple_polarft_shiftrows.f90` | guarded calls (the copies and the screen) | 4 |
| `src/main/pftc/simple_polarft_core_mlx.f90`, `simple_polarft_memo_mlx.f90` | new: glue | 2 |
| `src/main/pftc/simple_polarft_block_mlx.f90` | new: glue | 3 |
| `src/main/pftc/simple_polarft_shiftrows_mlx.f90` | new: glue | 4 |
| `src/main/pftc/mlx/` | new folder: its `.inf`, the workspace and its submodules (lifecycle, score, tail; shift rows in Phase 4; the rings and cell rows in Phase 6) | 2, 3, 4, 6 |
| `src/main/pftc/simple_polarft_mlx_tester.f90` | new: the tester of the device forms | 3, 4, 6 |
| `src/main/pftc/simple_polarft_shiftrows_tester.f90` | read only: the CPU side of decision 20's comparison | 4 |
| `src/main/pftc/simple_pftc_shsrch_grad.f90`, `simple_pftc_shsrch_grad_mlx.f90` (new) | the patch's guarded call and glue | 6 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90` | the fill's MLX branch | 3, 4, 6 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | the fill profile's lines: the route, the device stages, the bytes | 3, 4 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90` | the BENCH record's route and start-up lines, if needed | 2, 3 |
| `src/main/commanders/test/simple_commanders_test_class.f90`, `src/main/ui/simple_test/simple_test_ui_class.f90` | the testers' registration | 2, 3 |
| `src/main/commanders/test/simple_polar_matching_bench.f90`, `simple_commanders_test_highlevel_matchbench.f90`, `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | suite `mlx` | 3, 4, 6 |
| `doc/policies/mlx_backend_policy.md`, `doc/policies/README.md` | new: the policy page; its row | 5 |
| `doc/policies/test_environment_policy.md`, `docs/installation.md` | the checks, the entry, the suite; the optional build | 5 |
| `doc/implementation_notes/planned/mlx_backend_polar_matching.md` | Progress | each |
| `doc/implementation_notes/planned/mlx_backend_polar_matching_report.md` | new: the report | 5, 6 |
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
