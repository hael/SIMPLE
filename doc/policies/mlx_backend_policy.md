# MLX backend policy: the GPU route of the polar calculator

Scope: the GPU route that SIMPLE's polar Fourier calculator (`polarft_calc`, `src/main/pftc`) takes through
mlx-fortran for the dense probability table of `refine=prob`; the build option that brings the library in, the
run-time key that chooses the route, the seam between host and device code, the budget, and the tests. Status:
workflow timings on Apple silicon (the M5 Ultra). Section 9 records the scope of the Blackwell run.
The plans and their records are `doc/implementation_notes/planned/mlx_backend_polar_matching.md`
(contract, architecture, decisions) with its report, and `mlx_backend_tile_pipeline.md` beside it (the copies made
on the device, the device beside the team's searches) with its report (the measurements of section 7).

## 1. What the route is

The dense table's fill (`eul_prob_fill`) scores every particle of a batch against every reference (the *rows*:
each pair's loss at every in-plane rotation and a keyed draw from it), keeps each particle's likely references (its *candidate pool*),
runs the *joint in-plane screen* on each candidate pair, the rows of the particle's copies shifted to every point
of the shift map's lattice (each pair's mode over shift and rotation jointly, and the physical width of its shift), keeps the widths under each state's budget, and refines
the best few by searches in the map's cells. The fill has two routes, extensions of one object:

| Route | Type | Rows | Joint in-plane screen | Seeds, candidate pools, budget, searches |
| --- | --- | --- | --- | --- |
| CPU (the default) | `eul_prob_fill_blocks` | `score_block_posterior`, blocks of 16 particles on the host's threads | `shiftrows_copies`, `shiftrows_joint_inpl_screen` on the host's threads | host's threads |
| GPU | `eul_prob_fill_tiles` | the calculator's device, a tile of one half's particles at a time | the calculator's device, the tile's candidate pairs, their copies made there | host's threads, the next tile's device work beside the searches |

Two matching steps have a GPU form: the map path of the dense 3D table (shifts on, `shift_sigma > 0`), which this
note describes up to section 9, and the cost of the neighbourhood table's continuous view solves (`prob_neigh`
with `cont_view`, section 10). Other matching paths stay on the CPU route under any key: the seeded path
(`shift_sigma = 0`), the neighbourhood table's own fill, the 2D tables, the students' fills, `prob_post_diag`, and
the classic strategies. A pass has one GPU form (`GPU_FORM_*`) and a matching step never mixes routes.
The separate [MLX reconstruction policy](mlx_reconstruction_policy.md) describes the GPU route of the PCG master.
The [MLX reprojection policy](mlx_reprojection_policy.md) describes the GPU route of the model's polar projection.

The CPU route is the definition: the device's rows are float32-close to `score_block_posterior`'s, its draws use the
host's keyed variates, and its joint in-plane screen reproduces `simple_polarft_shiftrows.f90` within the
tolerances of section 6 (ties take the first copy and the first rotation, as on the host).

*Who makes the copies.* On the GPU route the host makes, holds and uploads no shifted copy. For a tile it sends
once what the shifted memo (`memoize_shifted_ptcl`) makes a copy from: each particle's band rows that do not depend
on the shift (half of a copy), its polar transform under its transfer function on the band, the half's `-2 sigma2`
weights, and each map's shift phases as `gen_shmat4aln` gives them. The device multiplies the transform by the
conjugate of a copy's phases, mirrors it over the rotations, transforms along the rotations (`mlx_fft`) and
weights; it sums the shift-independent rows with a reference once a pair and bin and starts every copy's sum
there. That is the form a card with its own memory needs: what a tile needs is sent once and the rows, the copies
and the screen are computed on the device. The device's copies are within 1e-6 of the host's (float32 rounding of
another transform), not their bits.

*The first centring.* A particle not yet centred is screened twice on either route (`joint_inpl_screen_tile`,
[refine3D policy](3D/refine3D_policy.md)): on the centring disk, then on the window about its optimum. On the GPU
route the tile takes the screen stage twice. For the second the host moves each such particle's transform to its
centre before the upload (`gen_shmat4aln`), the reduction takes the prior at the pair's centre plus the copy's
shift, and the shifts collected are the copies', to which the fill adds the centre on both routes.

*The thread that drives the device.* A pass's tiles are one sequence over both halves of a batch. A tile's device
work (its seeds, its rows, its candidate pools, its screen) is its *device lane*. The first tile's lane runs alone;
after that, while the team searches a tile, the primary thread runs the next tile's lane inside the same parallel
region and joins the searches when it is done. The library is called from that thread only, the device holds one
tile at a time, and every draw is keyed on the particle and the reference, so the results are the same bits at one
thread and at any team.

## 2. The build

- `USE_MLX` (CMake option): `ON` by default on Apple silicon and on Linux where the loader finds NVIDIA's driver,
  `OFF` elsewhere. The default follows the platform, never a library that happens to be found. `OFF` fetches,
  compiles and links nothing of mlx-fortran; the classes' device folders (`src/main/<class>/mlx/`) are left out
  of the sources and the factory compiles to its "built without MLX" branch. Every compile helper takes
  `--exclude-mlx`.
- With `ON`, `cmake/MLXF.cmake` clones mlx-fortran's `main` into `.deps/mlx/src` (or builds a local checkout named
  once on the tree by `SIMPLE_MLXF_SOURCE_DIR`, uncommitted edits included), builds and installs it at configure
  time with SIMPLE's compilers under `.deps/mlx/<system-processor-compiler>/`, and finds it as a package. Every
  `make` refreshes the library from its source first (nothing is rebuilt when nothing changed). Nothing is pinned;
  the configure and each part's log name the commit built.
- On macOS SIMPLE links Homebrew's `mlx-c`; a `brew upgrade` of MLX changes the library under SIMPLE, and the
  library stops at its first call asking for a rebuild: rebuild SIMPLE. On Linux the library builds its own CUDA
  MLX (the CUDA toolkit and cuDNN 9 are needed).
- BLAS: `libmlx` brings the BLAS it was built with (Accelerate on macOS); SIMPLE's own BLAS and LAPACK calls still
  reach the bundled OpenBLAS (`blas_policy.md`, its exception).
- Two build trees of one source with MLX must not be configured at the same time (they share `.deps/mlx`).

## 3. The key `mlx`

An input of `refine3D` and `solve3D`, read once by the pass's route (`compute_route`):

| `mlx=` | Build without MLX | Node without a usable GPU, or without custom kernels | GPU usable, device refused at its construction or load | GPU usable, device loaded |
| --- | --- | --- | --- | --- |
| `no` (default) | CPU route | CPU route | not tried | not tried |
| `yes` | refused at the parameters' check | the part stops with the reason | the part stops with the library's message | GPU route |
| `auto` | CPU route, said in the log | CPU route, said in the log | CPU route, the library's message in the log | GPU route |

Each part decides once, when it makes the calculator's device: the look at its node (`gpu_device`: four checked
calls of the library, and whether custom kernels compile and run), then the device made and its references
loaded. A device is refused at the load when the budget's tile cannot hold one tile of the rows or the least chunk
of the joint in-plane screen, when an upload fails, or when either engine's kernels do not compile or run on a trial at the load.
After the load nothing changes the route: a later failure stops the part. Under `auto` the parts of one iteration
may run different routes. The load's trial compiles and runs every kernel of both engines, the one that makes the
copies included, and its one-tile check counts one pair of one copy made on the whole band beside its particle.

SIMPLE sets no environment variable for MLX, in a job script or in the process; the look names the kernel cache's
directory through the library. The device's engines sum over the
band with kernels of their own and use none of the library's matrix products, which on a GPU with matrix units
are not full float32 unless the environment says so. `info_machine` reports whether the library's products are
full float32; it refuses nothing for it.

**The kernel cache (CUDA).** On CUDA every process compiles the source of each kernel it evaluates, a second or
more a kernel, unless MLX is given a directory to keep the compiled kernels in. The look gives it one, as its
first call of the library (`mlx_set_kernel_cache_dir`; the library takes a directory only before its first other
call in a process): `<SIMPLE_PATH>/mlx_kernels`, where `<SIMPLE_PATH>` is the environment's `SIMPLE_PATH` when it
is an absolute path and the installation compiled in otherwise (the build folder of a default build), so every
node that can start the program reaches it. The rules:

- The library makes the directory for the user alone (mode 0700) and takes it only as that user's own: a link, a
  path that is not a directory, another user's directory and one its group or others can write are refused. An
  entry is code the GPU runs.
- A directory `MLX_PTX_CACHE_DIR` names in the environment is the user's and is kept: it moves the cache (a node's
  local disk, a directory of one's own beside a shared installation). There is no key and no SIMPLE variable, and
  no switch that turns the cache off.
- A cache never stops a run, under `mlx=yes` and `mlx=auto` alike: without a directory the process compiles as it
  did before the cache and goes on. `info_machine` reads `kernel cache: <directory>`, or `kernel cache: none:` with
  the library's reason, and a part on the GPU route logs the same (section 5); the line is absent on Metal and in
  a CPU-only MLX, which keep no cache.
- On an installation several users run, the first user on a GPU owns the directory and has the cache; the others
  run without one unless they name their own with MLX's variable.
- Results are the same bytes with an empty and a filled cache. An entry that fails the library's check is
  removed and compiled again. A clean build removes the directory with the build folder; nothing evicts entries.
- A process that looks more than once names the directory at its first look; a later look reads the directory in
  effect. Where the first look had none, a later one says that and not the reason, which it cannot ask for again
  (`info_machine` looks once and has it).

## 4. The seam

The MLX code is apart from the CPU code, by objects:

- *The port* (`src/main/pftc/simple_pftc_device.f90`): two abstract types in host terms. `pftc_device` is the
  resident state of an iteration of a part (the references of both halves): `load_refs`, `tile_capacity`,
  `open_tile`, `owns`, `describe`, `kill`. `pftc_tile` is one tile: `submit_rows`, `collect_rows`,
  `submit_joint_inpl_screen`, `collect_joint_inpl_screen`, `kill`, its steps checked in that order.
- *The calculator* holds `class(pftc_device), allocatable :: device`; allocated, it is the GPU route (no flag
  beside it). `adopt_device` before `memoize_refs`, the load at `memoize_refs`, the release at `kill`. Its tile
  calls (`simple_polarft_tiles.f90`) gather the calculator's arrays for a tile's labels, check that the device
  opened the tile against the references it holds now, and call the port, from one thread: outside every parallel
  region, or the primary thread of every region that encloses the call (any other thread stops with
  `a tile is submitted from the primary thread`). The library makes the same test, so the route needs an
  mlx-fortran whose guard admits the initial thread inside a parallel region (in the library since 2026-12-10).
  The parallel loops inside a tile call gather and pack only: no call of the library is made inside one.
- *The factory* (`simple_pftc_device_factory.f90`) makes the device; it and the look at the node
  (`src/main/mlx/simple_gpu_device.f90`) are where the polar route tests `USE_MLX`.
- *The device* (`src/main/pftc/mlx/`, compiled only with MLX): the resident state (`simple_pftc_device_mlx.f90`),
  the references (`_refs_mlx`), a tile (`_tile_mlx`), the rows' engine (`_rows_mlx`) and the joint in-plane screen's engine
  (`_joint_inpl_screen_mlx`). Device code imports the port, the general GPU classes, its class's constants and mlx-fortran,
  never a host class.
- *The general GPU classes* (`src/main/mlx/`): the route, the budget and the traffic compute and record and name no
  library; the look is the one that speaks to it.
- *The construction site*: the matcher's pass (`refine3D_exec`, `prep_pftc_device` in
  `simple_matcher_ptcl_batch.f90`) asks the route once and makes the objects that carry it: for the dense table
  the calculator's device and the table's fill (`set_fill`), for the view solves the view calculator's device. No `if` chooses a route in the table, the fill, a stage or a scoring
  routine.
- *The stand-in* (`src/main/commanders/test/simple_test_pftc_host_device_fixture.f90`, test code): the port
  implemented on the host with the CPU kernels, so the tile route runs in every build.

`scripts/simple_check.py mlx_seam` (in the fast gate) holds the seam with planted violations shown to fail:
`USE_MLX` only in factories and the look, each with both branches; `use mlxf` only in device folders and the look;
a device folder imported only inside it and by its class's factory; a device file importing only intrinsic modules,
mlx-fortran, its class's port, the general GPU classes, its own folder, kinds and the error routine, and its own
class's constants. A port may import intrinsic modules or use an `only` list from `simple_defs` or another checked port.
Host sources, ports and the node probe may neither use names ending in `_mlx` nor be named `*_mlx.f90`.
Device code imports `mlxf` with an `only` list that excludes the library's matrix products. In a build with MLX
the fast gate also runs mlx-fortran's checker of handle lifetimes (`share/mlxf/check_consumer.py`) on the device files.

## 5. The budget and what a part logs

A part on the GPU route takes the device's memory as the library reports it (on a Mac the recommended working
set) divided by the parts sharing the device (`nparts` on one machine), less a reserve of 4 GiB for the runtime:
its share. Half of the share, at least 64 MiB and at most 1 GiB, is the tile's; MLX's cache is capped at what the
tile and the resident references leave of the share (at least 256 MiB).
The rows' tile capacity (particles of one half, in whole engine tiles of 64) and the joint in-plane screen's chunks (candidate pairs of
one map) are cut so that what is alive during one evaluation fits the tile; a chunk counts every array alive while
its copies are made, the full-length transform included, and what the tile holds for all its chunks (the
particles' rows and transforms, the weights, the maps' phases) is taken off the tile first. The memory rule (MLX's
peak less the resident references within the budget's tile) is asserted by the device tests and read from the
records of every GPU run. The device is waited for (`mlx_synchronize`) after each product of the rows and each
chunk of the screen: when every core of the host is busy, as it is while the team searches beside the device, the
device's releases lag behind its evaluations and two chunks would be alive at once (measured: 660 MB idle,
1,082 MB under thirty busy loops without the wait; 660 MB in both with it).
Every chunk of a map in a submit holds the same number of pairs (the last takes the rest): the largest count,
of at most four leading bits so that it recurs from tile to tile, whose chunks all fit (`chunks_fit`,
`recurring_count`). MLX reuses a cached buffer only for an array within two pages of its size and allocates any
other afresh, so chunks cut greedily to the bytes, each of another pair count, had their two largest arrays
(about 140 MB each) allocated for almost every chunk. Measured on FlhB (2026-12-13, solve3D, three parts of ten
threads): the screen's submits 335 s to 174 s a part and stage 5 344 s to 196 s, the run's records unchanged.

A part logs `>>> COMPUTE ROUTE <route and reason>` and, on the GPU route, `>>> GPU BUDGET <share, tile, resident,
cache cap>` and, on CUDA, `>>> GPU KERNEL CACHE <directory>` (`none:` and the reason where no directory is in
effect). Its BENCH record (`BENCH/REFINE3D_BENCH_PART<n>.txt`) holds the route, the budget, the tile and the
resident bytes, the library calls (zero on the CPU route), the GPU's start-up (the look, the device, the
references), the bytes sent (reference terms, particle terms, candidate pairs, variates) and fetched (dense results,
joint screen results), MLX's peak and active memory, and the fill's route, tiles and the device calls' seconds (rows'
submits and collects, joint in-plane screen's submits and collects) with the seconds of the device lanes that ran
beside the team's searches (`fill device lane beside searches (s)`). `GPU device wait (s)` is the seconds the
part's thread spent inside the library's evaluations (the device at work for this part, or queued behind another
part's work), and `GPU device busy fraction` is that over the table fill's wall (the searches' wall in a pass
without a table); it does not hold the host's packing or the copies back. The parts' waits summed over one fill
say how full the device is: near 1 or above, it is the limit. The particles' transforms and shared rows
count as particle terms, the maps' phases as reference terms. The kernel cache adds no line to the record:
the start-up's look and device seconds show a filled cache, and `info_machine` the directory.

## 6. Tests and where they run

| What | Where | Holds |
| --- | --- | --- |
| `unit_pftc_align2D3D`, suites `polar device` and `fill tiles` | fast gate, every build | the device's lifecycle and contract on the stand-in (and the GPU where usable); one case of the tile fill on the stand-in against the block fill, byte for byte |
| `mlx_seam` check; the checker of handle lifetimes | fast gate (the checker in builds with MLX) | section 4's rules |
| `test=gpu_route mlx=auto` or `mlx=yes` | CTest platform entry `mlx`, registered only with `USE_MLX=ON` | route selection, traffic, dense rows, joint in-plane screen, projector, continuous view, PCG reconstruction and node capability |
| `test=lib_polar_matching` | nightly library entry, every build | the stand-in's matrix (one, two, four states; capacities 1, 7, a half; one thread and a team) with the rows and the joint in-plane screen through the port, byte for byte; with a usable GPU the tile fill on it: repeatable, the same at one thread and a team, within the changed-draw rule and the width bound of the CPU fill |
| `scripts/run_mlx_qualification.sh cuda`, steps `kernel-cache-*` | by hand, CUDA | `test=gpu_route mlx=yes` on an empty cache named by MLX's variable and again on the cache it left: entries written, the same counts, nothing written by the second; the look's directory under the environment's `SIMPLE_PATH`, under the installation compiled in when it is unset or relative, and `none` with the reason where `mlx_kernels` is a file |
| `test=polar_matching_bench suite=mlx` | by hand | the dense and joint in-plane screen acceptance at the benchmark's sizes (1,000 and 2,500 directions, one, two and four states) |
| `solve3D mlx=yes` on the real-data sets | by hand | every dense record on the GPU route, the memory rule in every record, the final resolution inside the CPU route's range (streptavidin's outcome is bimodal on both routes: a ten-seed range does not judge a rounding change) |

The tolerances the tests hold (frozen with the plan): a dense row within 2e-6 of the row's largest distance of the
block kernel's; changed draws at most twice the host's own per-pair kernel's count plus two and at most 10 in 10,000
pairs; a mode's loss of the joint in-plane screen within 2e-6 of the host's rows' and its width within 1e-3 pixels; what the refinement
ends with after either joint in-plane screen, the pairs worse less those better beyond 0.01 of a log-probability within twice the
root of their sum plus one; with the key off every result byte for byte the CPU route's.

## 7. What was measured

On the M5 Ultra (MLX 0.32.4, mlx-c 0.8.0), beta-galactosidase (bgal) and streptavidin (strep), seed 1, 3 parts of
10 threads, summed over the dense iterations of a run (the fourth run, 2026-12-10 and 11; the tables and spreads
are in `mlx_backend_tile_pipeline_report.md`):

| | bgal CPU route | bgal GPU route | strep CPU route | strep GPU route |
| --- | --- | --- | --- | --- |
| master's wall of a dense iteration, s | 3.55 | 2.89 | 8.53 | 5.99 |
| slowest part's table fill, s a run | 66 | 36 | 292 | 173 |
| the device's calls in the slowest part, s a run (of which beside the searches) | | 14.9 (8.0) | | 92.5 (46.7) |
| particle bytes sent a part and dense iteration, MB | | 49 | | 86 |
| a part's peak resident set, GB | | 4.0 | | 2.6 |

The GPU route takes 19 % off the dense iterations' wall on bgal and 30 % on strep. Before the copies were made on
the device and the device worked beside the searches it took 13 and 19 %, sent 754 MB and 3 GB of particle bytes a
part and dense iteration and held 9.4 and 6.7 GB a part. The GPU's start-up in every part and iteration is about
4 s of a run's slowest part. The third run's ten seeds a set with `mlx=yes` passed the real-data verdict against
its CPU profile; the fourth run's four final runs end inside the CPU route's range (bgal 3.89 and 4.03 Å, strep
3.12 Å twice).

On CUDA (RTX PRO 5000 Blackwell 48 GB, CUDA 13.0, MLX 0.32.4; 2 Xeon Gold 6258R), strep with `nsample=5000`,
seed 1, 3 parts of 10 threads, medians of one run a column, 2026-12-14 (the tables are in
`mlx_kernel_disk_cache_report.md`). The kernel cache of section 3 is what the last two columns add:

| | CPU route | GPU route, no cache (two runs) | GPU route, cache emptied before the run | GPU route, cache filled |
| --- | --- | --- | --- | --- |
| run's wall, s | 818.7 | 912.7, 934.0 | 599.2 | 572.6 |
| iterations (dense) | 100 (43) | 88 (31), 90 (31) | 91 (31) | 89 (31) |
| dense iteration, 1,000 directions, the stage at `kto` 17 (15 iterations in every run), s | 6.97 | 15.56, 15.87 | 5.98 | 5.98 |
| dense iteration, 2,500 directions, the stage at `kto` 35 (one iteration in every run), s | 28.93 | 28.44, 28.46 | 19.14 | 19.41 |
| a part's table fill in those two stages, s | 4.34, 22.47 | 2.68 and 2.79, 12.12 and 12.38 | 2.82, 12.93 | 2.80, 12.63 |
| a dense part's device step, s (range) | | 8.54 and 8.68 (8.23 to 9.27) | 0.27 (0.25 to 9.27) | 0.26 (0.25 to 0.30) |
| a part's look, s | | 1.80, 1.82 | 0.37 | 0.37 |
| late neighbourhood iteration (`kto` 42 to 44, with the continuous view pass), s | 6.56 | 8.88, 8.99 | 6.13 | 6.10 |
| its view pass in a part, s | 0.93 | 0.18, 0.16 | 0.19 | 0.21 |
| FSC 0.143, Å | 2.74 | 2.86, 2.86 | 2.92 | 2.92 |

Without the cache every part compiled its device's kernels in every iteration: a dense part's start-up (look,
device, references) was 10.4 s and the GPU route lost to the CPU route. With it the start-up is 0.7 s, a dense
iteration is 14 % shorter than the CPU route's at 1,000 directions and a third shorter at 2,500, and a late
neighbourhood iteration 7 % shorter (its fill runs on the threads on both routes; the view pass is the
device's). A run on an empty cache compiles each kernel once (nine entries, 2.8 MB). Iterations are compared
within a stage, at one `kto`: a median over all iterations of one mode and number of directions mixes stages of
different cost. The runs do not repeat iteration for iteration (88 to 91 iterations at one seed), and the CPU run
made 43 dense iterations against 31 (17 against 4 in the stage at `kto` 15): the walls compare the routes only
roughly. One run a column: no spread, and the resolutions judge nothing (section 9).

## 8. Known limits

- A part fills its particles in batches, and a batch is one tile a half on both sets measured: only the second
  tile's device work of a batch runs beside searches, so half of the device's seconds do, not all. The first lane
  of every batch has the team idle. Cutting a half into two tiles gains 2 % on bgal and 5 to 7 % on strep and was
  not adopted; overlapping across batches is the matcher's level and is not done.
- The joint in-plane screen is most of the device's time on strep (230 s of 270 s over the parts): the sums, the
  two transforms and the reduction of every copy stay.
- Inside the fill's region the tile calls' gathering and packing loops run on the primary thread alone (the rows'
  device seconds rose by about a tenth for it).
- The CPU route's `setup_shiftrows` still allocates each thread's work for one particle's copies on the GPU route;
  it is never filled there.
- The load counts the joint in-plane screen at its least size (one pair of one copy); a pair whose copies alone exceed the budget's
  tile would stop the part after the route is taken.
- On a cluster queue a part is a new process each iteration and pays the GPU's start-up every iteration (0.1 s a
  part on the M5; on the Blackwell card 0.7 s a dense part with a filled kernel cache and 10.4 s without a
  directory). On the local queue the parts run on resident lanes: a lane pays the start-up at its first part of a
  run (a `solve3D` stage is one) and its later parts start in under 0.5 s (6vxx `solve3D` on two GPU lanes, 2026-12-15: 12 of 132 parts paid
  it), and after every part a lane gives the library's buffer cache back, so the next part starts from the
  device memory the last one left (none, in that run).
- The kernel cache is one user's. On an installation several users run, the first on a GPU owns `mlx_kernels`
  and the others compile in every process until they name a directory of their own with `MLX_PTX_CACHE_DIR`.
  Nothing evicts an entry and there is no size limit (nine kernels, 2.8 MB, after the tests and a strep run).
- A process that looks at the GPU twice (a shared-memory run: the reprojection model, then the matcher) learns
  the reason for a missing directory at its first look only; the part's line then names `info_machine`.
- Inside the fill's region the device lane's loops that use a thread's work (the seeds, the candidate pools, the
  shift phases, and the stand-in's screen) carry `if(omp_get_level() == 0)`: they stay on the primary thread
  whatever nesting OpenMP allows. A second team there would take the thread slots of the searches and change the
  table without a message; `test_tile_fill_nested` (suite `fill tiles matrix`) holds this. The packing loops use
  locals only and may take a team.

## 9. Not validated

- On CUDA the synthetic suites alone have run: the [qualification guide](../for_developers/guides/blackwell_test_handoff.md)
  records the pass of `test=gpu_route mlx=yes` (the dense rows, the joint in-plane screen, reprojection, the view
  cost's kernel of section 10 and the PCG phantom, also under `mlx=auto`) on the RTX PRO 5000 Blackwell and on
  Metal. Real data on CUDA is section 7's strep runs alone: one seed, one or two runs a configuration, no CPU
  profile of ten seeds on that host. Their final resolutions (2.86 and 2.92 Å on the GPU route with three parts,
  2.74 Å on the CPU route and on the GPU route with one part on the card at a time) are reported, not judged.
  Quality on CUDA, bgal, `mlx=auto` on real data, the kernel cache on an installation two users share and
  loading the same binary on a node without a driver are not validated.
- The build without MLX on x86 Linux is checked by the maintainer's session before a commit.
- The searches in the cells on the device (the plan's held Phase 6).

## 10. The continuous view cost

The second GPU form: the cost, gradient and Gauss-Newton matrix of the continuous view solves of `prob_neigh`
(`cont_view=lm`, `objfun=euclid`), which `polarft_cont_calc` (`build%pcont`) evaluates on the host by cutting one
section of the reference transform an evaluation (`refine3D_policy.md`, continuous solves).

- *The port* (`src/main/pftc/simple_pftc_view_device.f90`): `load_refs` (every state's two half references of an
  iteration, as the Hermitian half of `cartft_calc`'s padded lattice inside the band, `cartft_calc%ref_window`),
  `load_ptcls` (a batch's polar transforms and transfer functions), `eval` (entries of particle slot, reference
  and 19 geometry numbers: the frame, the two tilt directions, the in-plane angle, the shift; 21 sums a shell
  back), `capacity`, `describe`, `kill`. The factory is `simple_pftc_view_device_factory.f90`, the device
  `src/main/pftc/mlx/simple_pftc_view_device_mlx.f90`: one custom kernel, a thread a shell and entry, which gathers
  the section with the host's 27-tap B-spline, turns the particle's sample by the shift and sums over the ring
  in float32. The host weights the shells by sigma2 and reduces in double.
- *The calculator* holds `class(pftc_view_device), allocatable :: device`. `adopt_device` loads the references
  (after the reference volumes are read), `load_device_ptcls` a batch's particles, `eval_many` evaluates a set of
  poses on the device or, without one, on the team. A refusal after the route is taken falls back to the host
  with a warning under `mlx=auto` and stops under `mlx=yes`.
- *The lanes.* A device evaluates many poses a call, so the batch's solves advance together:
  `pftc_view_lane` holds one solve's box, Levenberg-Marquardt state and seed; `fill_batch_views` begins the lanes on
  the team, `solve_view_lanes` evaluates every waiting lane's point in one `eval_many` a round, and the team ends
  them. The library is called from the primary thread outside parallel regions. Solves do not interact: a lane's
  result depends on no other lane, batch, thread or part.
- *Tests.* `test=gpu_route suite=continuous_view mlx=yes` requires a device with custom kernels. The fast suite
  `unit_pftc_align2D3D` also runs these comparisons where the device is available. The device's cost, gradient and
  matrix are within 1e-4 of the host's under the fixture's relative-error checks
  (measured 3e-7, 4e-6, 3e-7); a lane evaluated point by point by the host is the blocking solve bit for bit;
  the batch pipeline on the device commits the host's poses within 0.05 degrees, 0.01 pixels and 1e-3 of the
  score (measured 1.5e-5 degrees, 2e-7 pixels, 0).
- *Budget and records.* The device checks the bank's dimensions, largest buffer and remaining budget before the
  calculator packs the host copy. The host allocation and device uploads return refusal through the route.
  The references are resident (281 MB a part on bgal at box 162, padding 2); a batch's
  particles are the tile's. The BENCH record adds the evaluations on the GPU, the rounds, the evaluation calls'
  wall seconds and the bytes of the fetched sums.

Measured on the M5 Ultra (2026-12-12, seed 1, 3 parts of 10 threads, `mlx=yes` against the host):

| | bgal host | bgal GPU | strep host | strep GPU |
| --- | --- | --- | --- | --- |
| view pass, slowest part, s a run | 26.6 | 4.1 | 20.0 | 4.4 |
| of which the evaluation calls, s | | 3.4 | | 3.2 |
| `solve3D` wall, s | 244 | 235 | 317 | 298 |
| resolution at FSC 0.143, Å | 3.98 | 4.03 | 3.12 | 3.12 |

A second bgal run, after the fetch was cut to a call's entries (a part's last pass fetches 49 MB of sums
instead of 420 MB): 236 s, the view pass 3.9 s, 3.89 Å, MLX's peak 354 MB a part.

At bgal's size (81 shells, 182 samples a ring) the device evaluates about 290,000 poses a second, the host
13,100 on 30 threads and 5,100 on 10. In a run the rounds are small (about 70 poses on bgal, 120 on strep), so
the device's call overhead, not its kernel, is what is left of the view pass.
